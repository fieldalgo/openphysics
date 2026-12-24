# 주파수에서의 2D 와전류(`em.eddy_current2d`)

[English](../../../../../packages/simcase/em_eddy_current2d.md) | **한국어**

[문서 홈](../../index.md)

처음이라면 [따라 하는 안내](em_eddy_current_tutorial.md)부터 보세요.

`em.eddy_current2d`는 버전 1 `2d` 구성 요소 하나의 재료 영역에서 긴 고체 도체의 시간 조화 와전류를 깊이 1 m당으로
풉니다. 주파수마다 문서에 적은 전류와 외부장에 대한 장과 손실, 그리고 도체들의 직렬 임피던스 행렬을 냅니다. 열 문서의 영역
메시에서 [`galerkin.eddy_current`](../galerkin/eddy_current.md)(`solve_eddy_current`, `impedance_matrix`)를 부릅니다. Studio의
[2D 자기](workspace.md#2d-자기) 페이지가 이 종류를 열고 값을 고쳐 실행합니다.

**전류와 장은 모두 최댓값(peak)이며 실효값(rms)이 아닙니다.** 문서의 1 A는 1 m당 R′/2를 잃습니다. 실효값 1 A라면
1.414 A로 적으십시오. `em.eddy_current3d`와 `em.induction_heating3d`도 같은 규칙입니다.

**0 Hz는 느린 사인의 극한입니다.** 손실과 에너지는 여전히 그 진폭의 사인에 대한 평균인 R′I²/2이고, 위상이 전류의 크기를 바꾸지 않습니다.
값이 같은 직류의 손실과 에너지는 그 두 배입니다. 요약과 로그에도 적습니다. 0 Hz의 행렬은 직류 R′와 L′입니다.

```python
from simcase import Document, run

bars = run(Document.load("examples/simcase/eddy_current_busbar_pair.json"))
bars.frequency                         # (F,) Hz
bars.joule_power_per_depth             # (F,) W/m, 시간 평균
bars.magnetic_flux_density             # (F, 삼각형, 2) T, 최댓값 기준 복소 위상자
bars.impedance.resistance_per_length   # (F, n, n) Ohm/m
```

[`eddy_current_busbar_pair.json`](../../../../../../examples/simcase/eddy_current_busbar_pair.json)은 40 mm 자속 벽 상자 속의
4 × 4 mm 구리 막대 둘에 1 A가 갔다가 돌아오는 예제이며, 50 Hz와 2 kHz에서 풉니다.

## 키

| 키 | 뜻 |
|---|---|
| `physics.<n>.frequency` | 값 하나 또는 `{"unit": "Hz", "values": [...]}`, 0 Hz 이상, 200개까지 |
| `physics.<n>.conductors` | `{이름: {"region": r, "current": I}}`, 필수. `current`가 없으면 알짜 전류가 0입니다. 전기가 통하는 영역은 모두 이름을 적습니다 |
| `physics.<n>.prescribed_magnetic_vector_potential` | `{경계: "0 Wb/m"}`, 자속 벽 |
| `physics.<n>.return_conductor` | 벽 대신: 다른 전류의 합에 음의 부호를 붙인 전류가 흐르는 도체의 이름 |
| `physics.<n>.applied_magnetic_flux_density` | `{"x": B, "y": B}` 또는 둘 중 하나: 밖에서 가한 균일 자기장. 벽이 나릅니다 |
| `physics.<n>.element_order` | 1(기본) 또는 2(곧은 변) |
| `physics.<n>.core_loss` | 선택: 철심 영역마다의 손실 법칙. [철손](#철손)을 보십시오 |

**위상.** 전류나 장은 값 하나(위상 0)이거나 `{"amplitude": "1 A", "phase": "90 deg"}`입니다. 시간으로는
amplitude · cos(2πft + phase)이고, exp(−iωt) 규약의 위상자 amplitude · exp(−i phase)입니다. `em.transient_eddy2d`의 사인 구동은
amplitude · **sin**(2πft + phase)입니다. 두 종류에서 위상차는 같고, 절대 위상까지 맞추려면 그쪽에 90°를 더합니다.

**외부장.** 벽은 먼 경계를 뜻합니다. 도체와 자성 재료에서 충분히 떨어뜨리십시오. 벽이 아닌 변은 자기장에 수직이어야
합니다. 결과는 외부장을 포함한 전체 값입니다. [균일 외부 자기장](../galerkin/eddy_current.md#균일-외부-자기장)을 보십시오.

재료는 `electrical_conductivity`(기본 0 S/m)와 실수 `relative_permeability`(기본 1)를 줍니다. study는
`{"type": "single"}`입니다.

## 결과

`fields.npz`는 메시와, 주파수를 첫 축으로 절점별 `magnetic_vector_potential`, 삼각형별 `magnetic_flux_density`와
`current_density`, 도체별 `electric_field`와 `current`, 1 m당 평균 손실과 에너지, 1 m당 임피던스·저항·인덕턴스 행렬을 담습니다.
임피던스 원소 (i, j)는 도체 j에 1 A가 흐를 때 도체 i의 1 m당 전압이고 Z′ = R′ − iωL′입니다. 귀환 도체는 행렬에서
빠집니다. 구성 요소에 `depth`가 있으면 `summary.json`이 `joule_power`(W)와 `magnetic_energy`(J)도 냅니다.

**메시와 표피 깊이.** 요약과 로그는 도체마다 가장 높은 주파수의 표피 깊이와 표면의 표피 깊이당 요소 수를 적습니다. 표피
깊이를 표면 삼각형의 가장 긴 변으로 나눈 값입니다. 1보다 작으면 `W-SKIN-DEPTH`로 경고합니다(`mesh.element_size`에서 `accept`할 수 있고, `--strict`는 3으로 끝납니다). 2 이상을 목표로 하고, 더 촘촘한
메시와 비교하십시오. 여기서 표면은 도체가 다른 영역과 만나는 곳입니다. 모델의 바깥 경계에 놓인 변은 세지 않으므로, 도체가 바깥 경계에 닿으면 그쪽
메시가 거칠어도 경고가 없습니다.

`W-SATURATION`은 투자율이 상수인 철에서 한 주기의 가장 큰 |B|가 2 T를 넘으면 알립니다([한계](em_magnetostatics2d.md#포화를-넘은-철)).

## 철손

선택 블록 `core_loss`는 풀이가 끝난 뒤 [`galerkin.core_loss`](../galerkin/core_loss.md)로 이름을 적은 영역의 자기 손실을 더해 줍니다. 장은
바뀌지 않습니다. 이 종류와 [`em.transient_eddy2d`](em_transient_eddy2d.md#철손)가 받습니다. 예제는
[`eddy_current_core_loss.json`](../../../../../../examples/simcase/eddy_current_core_loss.json)입니다.

```json
"core_loss": {"regions": {"core": {"law": "steinmetz",
  "reference_core_loss_density": "1e4 W/m^3", "reference_frequency": "50 Hz", "reference_magnetic_flux_density": "1 T",
  "frequency_exponent": 1.4, "flux_density_exponent": 2.0}}}
```

| 법칙 | 계수 |
|---|---|
| `steinmetz` | `reference_core_loss_density`, `reference_frequency`, `reference_magnetic_flux_density`(최댓값), `frequency_exponent`, `flux_density_exponent` |
| `bertotti` | `reference_hysteresis_loss_density`, `reference_excess_loss_density`, `reference_frequency`, `reference_magnetic_flux_density`(최댓값), `flux_density_exponent`, 그리고 강판 한 장의 `electrical_conductivity`와 `thickness` |

- 계수는 직접 잰 값이나 데이터시트에서 가져오십시오. 패키지에는 들어 있지 않습니다. W/kg 값에는 질량 밀도를 곱합니다.
- **강판은 표피 깊이보다 얇아야 합니다.** `bertotti`의 고전 성분은 강판 안의 자속 밀도가 고르다고 가정합니다. 실행은 가장 높은 주파수에서
  `thickness`를 표피 깊이와 견줍니다. 표피 깊이는 강판의 `electrical_conductivity`와 재료의 `relative_permeability`로 셈합니다. 표피 깊이의 1배를 넘으면
  `W-LAMINATION-THICK`이 고전 성분이 얼마나 큰지와 법칙이 맞는 주파수의 한계를 알립니다. 1배에서 0.16 %, 3.1배에서 14 %, 9.8배에서 3.3배 큽니다. 손실은 고치지
  않습니다. 이력 성분과 초과 성분도 고르지 않은 자속을 고려하지 않기 때문입니다. 재료에는 강판의 투자율을 적으십시오. 기본값 1이면 표피 깊이가 훨씬 길게
  나와 경고하지 않습니다. 이때는 로그와 요약에 투자율이 1이었다고 적습니다. `core_loss.regions.<영역>.thickness`에서 `accept`할 수 있습니다.
- 강판이 영역의 폭(영역을 감싸는 상자의 짧은 변)보다 두꺼워도 같은 경고를 냅니다. 대개 두께의 단위를 잘못 적은 것입니다. 좁은 영역에 깊이 방향으로 쌓은
  강판은 실제로 그럴 수 있습니다. 그때는 넓은 강판의 식인 고전 성분이 너무 크게 나옵니다.
- 투자율이 일정하므로 철심은 포화하지 않습니다. 로그와 `summary.json`에 철심 영역의 가장 큰 자속 밀도를 적습니다. 전기강판은 2 T, 페라이트는 0.4 T
  부근에서 포화하므로, 그보다 큰 값은 결과로 쓸 수 없습니다.
- 철심 재료의 `electrical_conductivity`는 0입니다. 전기가 통하는 영역은 거부합니다. 그 와전류 손실은 이미 줄 손실에 들어 있고, 두 법칙도
  와전류 손실을 포함하기 때문입니다.
- 철손은 `joule_power` 옆에 따로 내며 더하지 않습니다. 점적률은 곱하지 않습니다.
- `fields.npz`에 `core_loss_density`(삼각형별 W/m³), 모든 법칙이 `bertotti`일 때의 세 성분, `core_loss_per_depth`가 더해지고,
  `summary.json`에 전체와 영역별 값을 담은 `core_loss`가 더해집니다.

## 검증

[공개된 문제를 문서로 풀기](verification_documents.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

`tests/simcase/test_em_eddy2d.py`에 코드보다 먼저 2026-12-23에 등록한 검사가 있습니다. P1과 P2의 기준은 기존 엔진이 이 메시에서
내는 값을 알고 정했습니다. Linux에서 잰 값:

| 검사 | 기준 | 잰 값 |
|---|---|---|
| D1 모든 배열과 SI로 직접 부른 엔진: 벽, 귀환 도체, 위상 있는 외부장, 세 주파수의 P2 | SHA-256 같음 | 같음 |
| D2 다른 단위로 쓴 같은 문서 | SHA-256 같음 | 같음 |
| D3 저장한 파일과 실행 결과 | 같음 | 같음 |
| P1 둥근 도선의 R′와 Bessel 식, δ/a = 1과 0.5, 반지름 1 mm에 0.2 mm 요소 | ≤ 5e-3; 반으로 줄일 때마다 3배 이상 감소 | 2.7e-3, 3.7e-3; 3.4~4.2배 |
| P2 평행 외부장 속 판의 손실과 닫힌 식 | ≤ 3e-3; 반으로 줄일 때마다 3배 이상 감소 | 2.0e-3; 4.0배 |
| P7 90° 떨어진 두 도체와 `em.transient_eddy2d` | 손실과 도체 전기장 ≤ 1e-2 | 1.7e-4, 1.1e-3 (위상 부호를 뒤집으면 1.6) |
| A1 최댓값 1 A의 손실과 R′/2 | ≤ 1e-9 | 충족 |
| A3 표피 깊이당 요소가 1보다 적을 때의 경고 | 그때만 냄 | 충족 |
| R 거부 23가지 | 코드와 경로 | 모두 |

철손, `tests/simcase/test_em_core_loss_document.py`:

| 검사 | 기준 | 잰 값 |
|---|---|---|
| D1 손실 배열과 직접 부른 엔진: 여기서 두 법칙, 시간 영역에서 평면과 축대칭 | SHA-256 같음 | 같음 |
| D5 블록이 있을 때와 없을 때의 장 배열 | SHA-256 같음 | 같음 |
| P5 균일 외부장의 철손과 법칙에 면적을 곱한 값, 두 법칙 | ≤ 1e-9 | 6.7e-16 |
| P6 `em.transient_eddy2d`에서 정착한 사인(주기당 100걸음)과 이 종류 | ≤ 1e-2 | 2.6e-4 |

두꺼운 강판, `tests/simcase/test_em_core_loss_lamination.py`, 코드보다 먼저 2026-12-23에 등록:

| 검사 | 기준 | 잰 값 |
|---|---|---|
| L1 경고가 적는 배수와 메시로 직접 푼 강판, 두께가 표피 깊이의 1, 3.11, 9.8배 | ≤ 1e-2 | 6.9e-8, 5.0e-6, 5.0e-5 |
| L2 한 주파수의 경고: 표피 깊이의 0.99배에서 조용하고 1.01배에서 냄 | 그대로 | 충족 |
| L3 정착한 사인의 시간 영역 경고: 0.95배에서 조용하고 1.05배에서 냄. 3.11배의 배수와 L2의 배수 | ≤ 1e-2 | 적은 자리까지 같음 |
| L4 삼각파 자속 밀도의 배수와 급수, 주기당 200걸음, 표피 깊이의 1배와 3배 | ≤ 1e-2 | 2.1e-3, 4.2e-3 |
| L5 영역보다 두꺼운 강판: 거부로 등록, 독립 검토 뒤 경고로 바꿈 | 알림 | 충족 |
| L6 손실 배열과 직접 부른 엔진 | SHA-256 같음 | 같음 |

A5, 같은 δ/a에서 반지름 1 µm와 1 m 도선을 1 mm와 1e-9까지 비교: 등록, 미충족. R′a²가 최대 9e-4 다릅니다. 이 크기에서는 메셔의
반올림 때문에 메시가 달라집니다. 이 결과를 본 뒤 더한 검사: 두 크기 모두 Bessel 식과의 차이가 P1의 5e-3 안이고(4.6e-3, 3.7e-3),
메시가 같은 1/512배와 1024배에서는 1e-9까지 맞습니다.

## 한계

- 선형 재료만 쓰며 B-H 곡선은 없습니다. 권선 코일도 없습니다(축대칭: [`em.eddy_current_axisymmetric`](em_axisymmetric.md)).
- 전압 구동이 없습니다. 임피던스 행렬을 쓰십시오.
- 2차 요소도 변이 곧아서 둥근 도체는 다각형으로 남습니다.
