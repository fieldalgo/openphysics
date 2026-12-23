# 주파수에서의 2D 와전류(`em.eddy_current2d`)

[English](../../../../../packages/simcase/em_eddy_current2d.md) | **한국어**

[문서 홈](../../index.md)

`em.eddy_current2d`는 버전 1 `2d` 구성 요소 하나의 재료 영역에서 긴 고체 도체의 시간 조화 와전류를 깊이 1 m당으로
풉니다. 주파수마다 문서에 적은 전류와 외부장에 대한 장과 손실, 그리고 도체들의 직렬 임피던스 행렬을 냅니다. 열 문서의 영역
메시에서 [`galerkin.eddy_current`](../galerkin/eddy_current.md)(`solve_eddy_current`, `impedance_matrix`)를 부릅니다. 명령줄과
Python에서 쓰며, Studio는 실행하지 않습니다.

**전류와 장은 모두 최댓값(peak)이며 실효값(rms)이 아닙니다.** 문서의 1 A는 1 m당 R′/2를 잃습니다. 실효값 1 A라면
1.414 A로 적으십시오. `em.eddy_current3d`와 `em.induction_heating3d`도 같은 규칙입니다.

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
깊이를 표면 삼각형의 가장 긴 변으로 나눈 값입니다. 1보다 작으면 `W-SKIN-DEPTH`로 경고합니다. 2 이상을 목표로 하고, 더 촘촘한
메시와 비교하십시오.

## 검증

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

A5, 같은 δ/a에서 반지름 1 µm와 1 m 도선을 1 mm와 1e-9까지 비교: 등록, 미충족. R′a²가 최대 9e-4 다릅니다. 이 크기에서는 메셔의
반올림 때문에 메시가 달라집니다. 이 결과를 본 뒤 더한 검사: 두 크기 모두 Bessel 식과의 차이가 P1의 5e-3 안이고(4.6e-3, 3.7e-3),
메시가 같은 1/512배와 1024배에서는 1e-9까지 맞습니다.

## 한계

- 선형 재료만 쓰며 B-H 곡선은 없습니다. 권선 코일도 없습니다(축대칭: [`em.eddy_current_axisymmetric`](em_axisymmetric.md)).
- 전압 구동이 없습니다. 임피던스 행렬을 쓰십시오.
- 2차 요소도 변이 곧아서 둥근 도체는 다각형으로 남습니다.
