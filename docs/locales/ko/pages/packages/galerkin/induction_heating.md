# 유도 가열: 와전류 손실 밀도에서 정상 열로

[English](../../../../../packages/galerkin/induction_heating.md) | **한국어**

처음이라면 따라 하기 예제부터 보세요: [첫 유도 가열 해석: 코일 속의 금속 봉](induction_heating_tutorial.md).

[축대칭 와전류 풀이](eddy_current_axisymmetric.md)는 요소마다 시간 평균 유도 손실을
`joule_power_density`(W/m³)로 돌려줍니다. `galerkin.induction_heating`은 이 손실을 같은 메시의
정상 축대칭 열 풀이에 요소 열원으로 넘깁니다. 동축 코일로 회전체를 단방향으로 유도 가열하는
경우입니다. 여기서는 와전류 풀이의 전기전도도가 온도에 의존하지 않으며, 반복하지 않습니다.

```python
import numpy as np
from galerkin import Mesh, rectangle_mesh
from galerkin.eddy_current_axisymmetric import solve_axisymmetric_eddy_current
from galerkin.induction_heating import solve_steady_induction_heat

base = rectangle_mesh(0.04, 0.04, 40, 40)                  # (r, z) 반평면, 단위 m
r, z = base.nodes[base.triangles].mean(axis=1).T
regions = np.select([r < 0.01, (r > 0.014) & (r < 0.018) & (np.abs(z - 0.02) < 0.01)], [0, 1], default=2)
top = base.boundary_edges["top"]
edges = {**base.boundary_edges, "surface": top[base.nodes[top, 0].max(axis=1) < 0.0101]}   # 빌릿의 끝면
mesh = Mesh(base.nodes, base.triangles, base.boundary, edges, regions, ["billet", "coil", "air"])
f, h = 1000.0, 20.0
sigma = {"billet": 5.8e7, "coil": 0.0, "air": 0.0}
k = {"billet": 50.0, "coil": 1.0, "air": 0.03}
wall = {int(n): 293.15 for n in mesh.boundary["right"]}

eddy = solve_axisymmetric_eddy_current(mesh, frequency=f, electrical_conductivity=sigma,
                                       coils={"coil": ("coil", 20)}, current={"coil": 50.0},
                                       prescribed_magnetic_vector_potential={"right": 0.0})
heat = solve_steady_induction_heat(mesh, eddy_current_result=eddy, thermal_conductivity=k,
                                   prescribed_temperature=wall, convection={"surface": (h, 293.15)})
heat.thermal.temperature        # (N,) K
```

## 손실 밀도

요소 `e`마다

```text
q_e = 1/2 omega^2 sigma_e int_e |A_phi|^2 2 pi r dS / int_e 2 pi r dS
```

즉 요소의 고리에서 `1/2 sigma |E_phi|^2`(`E_phi = -i omega A_phi`)의 체적 평균이며, 풀이가 조립하는
전도도 질량의 정확한 3차 모멘트로 계산합니다. 체적 적분 `sum_e q_e V_e`는 반올림 수준에서
`joule_power`와 같습니다. `sigma = 0`인 곳과 0 Hz에서는 0입니다. `joule_power`처럼 유도 손실만
담습니다. 감은 선 코일에는 와전류가 없고 권선 저항은 모델링하지 않으며, 인가한 `current_density`는
자기 손실을 더하지 않습니다. 조각별 상수장이므로 점별 손실 밀도에는 L2에서 1차로 수렴하고,
요소 평균은 2차로 수렴합니다(아래 검증).

`joule_power_density`를 더해도 와전류 풀이의 다른 출력은 바뀌지 않았습니다.
`solve_axisymmetric_eddy_current`와 `coil_impedance_matrix`의 모든 배열과 수를 Linux에서 이전 버전과
바이트 단위로 비교했고(네 사례: `mu_r` 1과 100의 원통, 판 위 코일, 콜백을 쓴 제조해, 영역 표로 준 인가
전류) 모두 같았습니다.

## 연성

`solve_steady_induction_heat(mesh, *, eddy_current_result, thermal_conductivity,
prescribed_temperature, inward_heat_flux=None, convection=None)`

| 인수 | 뜻 |
|---|---|
| `mesh` | 와전류 풀이의 메시 또는 그 정확한 복사본. 좌표·연결·영역이 다르면 거부하며, 보간하지 않습니다. |
| `eddy_current_result` | `AxisymmetricEddyCurrentResult`. 그 `joule_power_density`가 `ElementHeatSource`가 됩니다. |
| `thermal_conductivity` | W/(m K) 단위 `k > 0`: 스칼라 또는 모든 영역의 영역 표. 열 방정식은 공기와 코일을 포함한 메시 전체에서 풉니다. 모델에 맞는 전도도를 주십시오. |
| `prescribed_temperature` | `{노드: K}`. |
| `inward_heat_flux`, `convection` | `{변 꼬리표: W/m², 안쪽이 양수}`와 `{변 꼬리표: (h, 주위 K)}`. `coordinate_system="axisymmetric"`인 `galerkin.thermal.solve_steady_heat`와 같습니다. 꼬리표가 없는 축 밖의 변은 단열이고, 축은 대칭선입니다. |

반환값은 고정된 `SteadyInductionHeatResult`입니다: `eddy_current`(와전류 결과의 소유 복사본),
`thermal`(`AxisymmetricSteadyHeatResult`), `generated_heat_rate`와 `outward_heat_rate`(전체 회전의 W).
풀이는 받은 열이 `joule_power`와 같은지, 경계로 나가는 열이 그와 같은지를 각각 상대 `1e-10`으로
확인합니다. 열 결과는 `ElementHeatSource(mesh, eddy.joule_power_density)`로 부른 `solve_steady_heat`의
결과와 비트 단위로 같습니다.

`ValueError`(문자열은 `TypeError`): 다른 형의 결과, 다른 메시, 매핑이 아닌 `inward_heat_flux`, 그리고
정상 열 풀이의 모든 거부.

## 검증

사례와 기준은 결과 전에 등록했습니다(2026-12-16 사전 등록). 시험:
`tests/galerkin/test_induction_heating.py`(기준 값은 `tests/galerkin/induction_heating_cases.py`),
`test_crosscheck_skfem_induction_heating.py`. 다섯 단계 수렴 시험은 slow로 표시했습니다(사례마다
약 3–5초).

사례는 [와전류 검증](eddy_current_axisymmetric.md#검증)의 X-E1입니다: 긴 권선의 균일한 축 방향 장 안의
반지름 `a = 1 mm` 원통(`sigma = 5.8e7 S/m`), 0.5 mm마다 1회 감은 선에 10 A. `exp(-i omega t)`,
`k^2 = i omega mu sigma`에서 `J_phi = H0 k J1(kr)/J0(ka)`이고 손실 밀도는 `p(r) = |J_phi|^2/(2 sigma)`입니다.
`J_phi`는 `refsol.eddy_current_axisymmetric.coil_on_cylinder_fields`에서 가져옵니다. 반지름 `s` 안의
단위 길이당 손실은 Lommel 적분(`k`와 그 켤레에서의 `J1`)으로 닫힌 꼴입니다:
`W(s) = pi |H0|^2 |k|^2 I(s)/(sigma |J0(ka)|^2)`, `I(s) = -s Im(k J1'(ks) conj J1(ks))/(omega mu sigma)`.
원통 안 `k_th = 50 W/(m K)`, 밖 `0.5`, 바깥 벽 `r = 3 mm`를 300 K로, 두 끝을 단열로 두면 정상 반지름
방향 온도는 `T(r) = T_wall + W(a)/(2 pi k_o) ln(R_o/max(r, a)) + [r < a] int_r^a W(s)/(2 pi k_c s) ds`입니다.
마지막 적분은 적응 구적으로 계산합니다. 닫힌 꼴끼리 서로 맞습니다: `W(a)`는 refsol 임피던스 손실,
`p`의 구적과 `1e-10` 안에서 같고, `T`는 미분 방정식을 만족합니다.

다섯 단계이며 단계마다 모든 메시 크기를 절반으로 줄입니다. 가장 성긴 단계에서 원통 표면의 요소
길이는 `delta/2`입니다(`delta/h = 2`–`32`). 가장 고운 단계의 오차와 마지막 관측 차수:

| 기준 | `mu_r` 1, `delta/a` 0.3 | 1, 1 | 100, 0.3 | 등록 |
|---|---|---|---|---|
| I1 요소 평균 손실 밀도, 상대 L2 | `5.835e-5`, 2.006 | `1.038e-5`, 2.004 | `1.713e-4`, 1.999 | `<= 5e-3`, `>= 1.8`: 충족 |
| I2 손실 밀도 대 `p(r)`, 상대 L2 | `1.312e-2`, 0.999 | `9.189e-3`, 1.000 | `1.312e-2`, 0.999 | `<= 3e-2`, `>= 0.9`: 충족 |
| I4 총 손실 대 refsol | `7.252e-5`, 2.006 | `1.110e-5`, 2.003 | `1.330e-4`, 1.996 | `<= 2e-3`, `>= 1.8`: 충족 |
| H1(a) 온도, 메시 전체, 상대 L2 | `7.352e-5`, 2.006 | `1.545e-5`, 2.005 | `1.322e-4`, 1.996 | `<= 1e-3`, `>= 1.8`: 충족 |
| H1(b) 원통 안 온도 / `(T(0) - T(a))` | `4.512e-2`, 2.006 | `2.206e-3`, 2.005 | `8.727e-2`, 1.996 | `<= 2e-3`, `>= 1.8`: **미충족**(차수는 충족) |
| H1(c) 노드 최대 / `(T(0) - T_wall)` | `7.555e-5` | `1.548e-5` | `1.408e-4` | `<= 1e-3`: 충족 |

H1(b)는 등록했으나 충족하지 못했습니다(registered, not met). `delta/a = 0.3`에서 원통은 거의 등온이며
(21.4 K 상승 가운데 원통 안 차이는 0.033 K), 오차의 대부분은 총 손실 오차(I4)가 전도도가 낮은 틈을
지나며 만든 치우침입니다: 21.4 K의 `7e-5`는 1.6 mK로 원통 안 폭의 5 %입니다. 이 척도를 생각하지 않고
등록한 한계이며, 그대로 둡니다.

| 확인 | 기준 | 측정 |
|---|---|---|
| I3: `sum q_e V_e` 대 `joule_power`, 모든 사례·단계, 판 위 코일과 제조해 메시; `sigma = 0`에서 `q = 0`; `q >= 0` | `<= 1e-12` | `<= 3.4e-16`; 예; 예 |
| H2: 생성 열 대 `joule_power`; 나가는 열 대 생성 열(벽; 안쪽 열유속이 있는 대류) | `1e-12`; 경계 척도의 `1e-10` | `<= 3.4e-16`; `<= 2.6e-11` |
| H3: 연성 열 결과 대 요소 열원을 준 `solve_steady_heat` | 비트 동일 | 동일 |
| X: scikit-fem 12.0.2(BSD-3-Clause)가 같은 메시(`mu_r` 1, `delta/a` 0.3, 단계 1)에서 와전류 형식, 손실 밀도, 열 형식을 따로 조립 | `1e-10` | `4.9e-14`(손실 밀도), `6.4e-12`(온도) |
| B: 와전류 풀이의 기존 출력 전부, 바이트 단위 | 동일 | 동일(Linux) |

scikit-fem 비교는 양쪽을 같은 저자가 쓴 코드 대 코드 근거이며, 수렴 근거가 아닙니다. 참조의 자기 확인
하나는 첫 실행 뒤에 바꿨습니다: 등록은 온도의 미분 방정식을 중심 차분으로 확인했는데, `T ~ 300 K`의
반올림이 쓸 만한 모든 간격에서 차분을 덮습니다. 시험은 이제 Chebyshev 보간의 정확한 도함수를 씁니다
(엔진 기준은 그대로입니다).

## 한계

- 단방향·정상: `sigma`와 `mu_r`은 온도에 의존하지 않고, 과도 연성은 아직 없습니다
  (`galerkin.transient_heat`은 요소 열원을 받지 않습니다).
- 축대칭만 됩니다. 3D 와전류 손실로 3D 열을 푸는 것은 [3D 유도 가열](induction_heating_3d.md)입니다.
- 열원은 유도 손실뿐입니다: 권선 저항, 히스테리시스, 인가한 `current_density`의 손실은 들어가지 않습니다.
- 같은 메시만 됩니다. 손실을 위해 표피 깊이를(가장 성긴 검증 단계에서 표면 `delta/h >= 2`), 온도를
  위해 열 기울기를 해상하십시오.
