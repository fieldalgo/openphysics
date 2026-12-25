# 회전체의 유도 가열(`em.induction_heating_axisymmetric`)

[English](../../../../../packages/simcase/em_induction_heating_axisymmetric.md) | **한국어**

[문서 홈](../../index.md)

`em.induction_heating_axisymmetric`는 동축 코일이나 균일한 축방향 자기장의 와전류로 가열되는 회전체의 정상 온도를 구합니다.
**결합은 한 방향입니다. 온도는 전기전도도나 다른 물성을 바꾸지 않습니다.** 온도 범위에서 전도도가 크게 변하는 재료라면 손실은
문서에 적은 값에서의 손실입니다. 온도 표나 온도 모델을 주면 거부합니다.

두 단계 모두 버전 1 `axisymmetric` 구성 요소의 메시 하나를 씁니다. 먼저 한 주파수에서
[`solve_axisymmetric_eddy_current`](../galerkin/eddy_current_axisymmetric.md)를 풀고, 삼각형마다의 유도 손실을 열원으로
[`solve_steady_induction_heat`](../galerkin/induction_heating.md)를 풉니다. Studio의 [2D 자기](workspace.md#2d-자기) 페이지도 이 종류를 실행합니다. `3d` 구성 요소는
[`em.induction_heating3d`](em_induction_heating3d.md)를 보십시오.

**전류와 장은 최댓값(peak)이며 실효값(rms)이 아닙니다.** 실효값 10 A라면 14.14 A로 적으십시오. 최댓값을 실효값으로 잘못 읽으면 발열이
두 배가 됩니다.

```python
from simcase import Document, run

rod = run(Document.load("examples/simcase/induction_rod_axisymmetric.json"))
rod.joule_power              # W, 유도 손실
rod.region_power             # 영역별 W
rod.temperature              # (N,) K
rod.eddy_current, rod.thermal    # galerkin의 두 결과
```

[`induction_rod_axisymmetric.json`](../../../../../../examples/simcase/induction_rod_axisymmetric.json)은 긴 솔레노이드 속 반지름 1 mm 구리 막대의
0.5 mm 조각입니다. 17.5 kHz에서 최댓값 10 A가 흐르고 바깥은 300 K입니다.

## 키

| 키 | 뜻 |
|---|---|
| `physics.<n>.frequency` | 값 하나, 0 Hz 초과 |
| `physics.<n>.coils` | `{이름: {"region": r, "turn_count": N, "current": I}}`, 다발 코일. 코일 재료에는 전도도가 없습니다 |
| `physics.<n>.applied_magnetic_flux_density` | `{"z": B}`: 균일한 축방향 자기장. 코일과 함께 또는 코일 대신 쓰며, 벽이 필요합니다 |
| `physics.<n>.prescribed_magnetic_vector_potential` | `{경계: "0 Wb/m"}`, 자속 벽. 외부장이 없으면 생략할 수 있습니다 |
| `physics.<n>.prescribed_temperature` | `{경계: 온도}` |
| `physics.<n>.inward_heat_flux` | `{경계: W/m²}`, 물체로 들어가는 쪽이 양수 |
| `physics.<n>.convection` | `{경계: {"heat_transfer_coefficient": h, "ambient_temperature": T}}` |

온도나 양의 대류 계수가 적어도 하나 필요합니다. 조건이 없는 변은 단열이고, 자기장으로는 자연 경계(접선 H가 0)입니다. `I`와 `B`는
값 하나이거나 [`em.eddy_current2d`](em_eddy_current2d.md#키)와 같은 `{"amplitude", "phase"}`입니다. 코일과 도전체는 구성 요소의
영역입니다. 전기가 통하는 영역은 이름을 적지 않아도 유도 전류가 흐릅니다.

열을 메시 전체에서 풀므로 공기를 포함한 모든 재료가 일정한 `thermal_conductivity`를 줍니다. 물체와 코일 사이의
공기에서는 열이 전도로 지나갑니다. 빈 형상(`material: null`)을 두면 물체에 대류를 줄 표면이 생기지만, 그 경계는 접선 H도 0입니다. 코일과 물체
사이를 빈 형상으로 막으면 자기장이 닿지 않으며, 아무것도 가열되지 않는 실행은 거부합니다. `electrical_conductivity`의 기본은
0 S/m, 실수 `relative_permeability`의 기본은 1입니다.

## 결과

`fields.npz`는 메시, 최댓값 기준 복소 위상자인 퍼텐셜·자속 밀도·전류 밀도, 삼각형별 `joule_power_density`, 절점별 `temperature`,
삼각형별 `heat_flux`, 한 바퀴 전체의 절점 열류(W)를 담습니다. `summary.json`은 전체와 영역별 `joule_power`, 생긴 열과 나간
열(정상 상태에서 같음), 최저·최고 온도, 그리고 전기가 통하는 영역마다 표피 깊이와 표면의 표피 깊이당 요소 수를 냅니다. 요소가 하나보다
적으면 `W-SKIN-DEPTH`로 경고합니다([세는 방법](em_eddy_current2d.md#결과)). `W-SATURATION`은 투자율이 상수인 철이 2 T를 넘으면 알립니다([한계](em_magnetostatics2d.md#포화를-넘은-철)).

## 검증

[공개된 문제를 문서로 풀기](verification_documents.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

`tests/simcase/test_em_induction_heating_axisymmetric.py`에 코드보다 먼저 2026-12-23에 등록한 검사가 있습니다. P3의 기준은 기존
엔진이 이 메시에서 내는 값을 알고 정했습니다. Linux에서 잰 값:

| 검사 | 기준 | 잰 값 |
|---|---|---|
| D1 모든 배열과 SI로 직접 부른 엔진: 코일; 대류와 열유속이 있는 외부장 | SHA-256 같음 | 같음 |
| D2, D3 다른 단위; 저장한 파일 | 같음 | 같음 |
| P3 긴 솔레노이드 속 막대: 줄 손실(Bessel)과 중심 온도 상승(구적) | ≤ 1.2e-2, 한 번 반으로 줄이면 ≤ 3e-3; 반으로 줄일 때마다 3배 이상 감소 | 8.3e-3, 7.0e-3; 1.9e-3, 1.6e-3; 4.0~4.4배 |
| P4 나간 열과 생긴 열 | ≤ 1e-9 | 1.3e-12 |
| A3 표피 깊이당 요소가 1보다 적을 때의 경고 | 냄 | 충족 |
| R 거부 24가지, 온도 의존 물성 포함 | 코드와 경로 | 모두 |

A5, 같은 δ/a에서 반지름 1 µm와 1 m 막대를 1 mm와 1e-9까지 비교: 등록, 미충족. 손실과 온도 상승이 최대 1.1e-3 다릅니다. 이 크기에서는
메셔의 반올림 때문에 메시가 달라집니다. 이 결과를 본 뒤 더한 검사: 두 크기 모두 닫힌 식과의 차이가 P3의 1.2e-2 안이고(최대 7.8e-3),
메시가 같은 1/64배와 1024배에서는 1e-9까지 맞습니다.

## 한계

- 한 방향 결합, 일정한 물성, 정상 상태이고, 녹지 않습니다. 전류가 너무 크면 어떤 고체도 견디지 못할 온도가 나옵니다. 로그와 `summary.json`이 온도와 함께 이를 알리니 최고 온도를 녹는점과 견주십시오. 3D의 온도 의존 전도도: [3D 유도 가열](../galerkin/induction_heating_3d.md)(Python).
- 코일은 다발이라 손실이 없고 권선 저항도 모델에 없습니다.
- 복사가 없고, 유도 손실 말고 다른 열원도 없습니다. 선형 자성 재료와 P1 삼각형만 씁니다.
