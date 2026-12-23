# 3D 유도 가열: 와전류 손실 밀도를 3D 열로

[English](../../../../../packages/galerkin/induction_heating_3d.md) | **한국어**

[3D 와전류 풀이](eddy_current_3d.md)는 여기마다 전기장의 변 자유도를 낸다. `galerkin.induction_heating3d`는 이를
사면체마다 시간 평균 유도 손실로 바꾸어 같은 사면체의 [3D 정상 열](thermal3d.md)에 넘긴다.
[축대칭 유도 가열](induction_heating.md)의 3D판이며, 선택적인 `sigma(T)` 반복을 더한다.

```python
import numpy as np
from galerkin.eddy_current3d import StrandedCoil, region_conductivity, solve_eddy_current_3d
from galerkin.induction_heating3d import solve_steady_induction_heat_3d
from galerkin.magnetostatics3d import curl_current_density
from galerkin.mesh3d import Mesh3D, box_mesh

base = box_mesh(0.04, 0.04, 0.02, 10, 10, 5)               # 공기 속 사각 코일 안에 z 방향으로 놓인 사각 빌릿, 단위 m


def from_axis(points):
    return np.max(np.abs(points[:, :2] - 0.02), axis=1)


def winding_potential(points):                             # 이 벡터의 회전이 1 A당 권선 전류 밀도(A/m^2). 1000 회/m
    tau = 1000.0 * np.clip((0.016 - from_axis(points)) / 0.004, 0.0, 1.0)
    return np.stack([0 * tau, 0 * tau, tau], axis=1)


billet = from_axis(base.nodes[base.tets].mean(axis=1)) < 0.008
ends = np.vstack([base.tagged_faces["z0"], base.tagged_faces["z1"]])
surface = ends[from_axis(base.nodes[ends].mean(axis=1)) < 0.008]                # 빌릿의 두 끝면
mesh = Mesh3D(base.nodes, base.tets, regions=np.where(billet, 0, 1), region_names=["billet", "air"],
              tagged_faces={**base.tagged_faces, "surface": surface})
winding = curl_current_density(mesh, winding_potential)
omega = 2 * np.pi * 1000.0
wall = {int(n): 293.15 for tag in ("x0", "x1", "y0", "y1") for n in mesh.boundary[tag]}

sigma = region_conductivity(mesh, {"billet": 5.8e7})
eddy = solve_eddy_current_3d(mesh, angular_frequency=omega, electrical_conductivity=sigma,
                             stranded_coils=[StrandedCoil(winding, 0.0)])
heat = solve_steady_induction_heat_3d(mesh, eddy_current_result=eddy, electrical_conductivity=sigma,
                                      current=[10.0], thermal_conductivity={"billet": 50.0, "air": 0.03},
                                      prescribed_temperature=wall, convection={"surface": (20.0, 293.15)})
heat.thermal.temperature     # (N,) K
heat.region_power            # {영역: W}
```

## 손실 밀도

`induction_loss_density_3d(eddy_current_result, *, electrical_conductivity, current=None,
electric_potential=None)`는 (T,) 손실 밀도(W/m³, 읽기 전용)를 낸다. 포트 위상자(`current`(A) 또는 포트 전압
`electric_potential`(V); 포트마다 하나, 고체 도체 먼저, 공개 규약 `exp(-i omega t)`)가 `port_coefficients`로 겹친 장
`e`를 고른다. 둘 다 없으면 결과의 여기 열이 정확히 하나여야 한다(예: 벽 자기장). 사면체 `t`에서

```text
q_t = 1/2 sigma_t (Re e_t^T M_t Re e_t + Im e_t^T M_t Im e_t) / V_t
```

`M_t`는 풀이가 조립하는 정확한 국소 Whitney 질량이므로 `q_t`는 `1/2 sigma |E_h|^2`의 체적 평균이다. 구적이 없고,
`sum_t q_t V_t`는 `1/2 Re(e^H M_sigma e)`와 반올림 수준에서 같다. `sigma = 0`이면 `q = 0`이다. 손실과 `q`는 위상 규약에
무관하다. 전기 전도도는 그 풀이의 것이다(스칼라, 사면체마다 하나, 또는 모든 영역의 표). 풀이의 전도도 질량과 일치하는지
확인한다. 권선 코일의 저항 손실은 메시 밖이라 들어가지 않는다.

## 자속 밀도와 포트 임피던스

`induction_flux_density_3d(eddy_current_result, *, current=None, electric_potential=None)`는 (T, 3)
복소 자속 밀도(T)를 읽기 전용으로 돌려줍니다. 풀이의 열마다 있는 `magnetic_flux_density`(사면체마다
상수)를 `induction_loss_density_3d`와 같은 포트 구동으로 겹치고, 공개 규약 `exp(-i omega t)`로 한 번
바꾼 값입니다. `induction_port_impedance_3d(eddy_current_result)`는 (p, p) 복소 포트 임피던스(ohm)를
같은 규약으로 읽기 전용으로 돌려줍니다: `R - i omega L`, 고체 도체가 먼저입니다. 둘 다
`galerkin.eddy_current3d.EddyCurrent3DResult`가 아닌 입력은 거부합니다.
`induction_current_density_3d(eddy_current_result, *, electrical_conductivity, current=None,
electric_potential=None)`는 같은 포트 구동에서 사면체 무게중심(`electric_field_at_centroids`)의 (T, 3) 복소
전류 밀도 σE(A/m²)를 같은 규약으로 읽기 전용으로 돌려줍니다. 전도도는 손실과 같이 확인하며, 다발 코일 자신의
전류는 넣지 않습니다.

## 결합

`solve_steady_induction_heat_3d(mesh, *, eddy_current_result, electrical_conductivity, thermal_conductivity,
prescribed_temperature, current=None, electric_potential=None, inward_heat_flux=None, convection=None,
thermal_contact_conductance=None)`

| 인수 | 뜻 |
|---|---|
| `mesh` | 열 메시: 와전류 메시와 노드·사면체·영역이 같고 면 태그만 자기 것. 다르면 거부하며 보간하지 않는다. |
| `eddy_current_result`, `electrical_conductivity`, `current`, `electric_potential` | 손실 밀도와 같다. |
| `thermal_conductivity`, `prescribed_temperature`, `inward_heat_flux`, `convection`, `thermal_contact_conductance` | `solve_steady_heat_3d`의 것. `thermal_conductivity`는 `ThermalConductivityModel`(`k(T)`, 열 풀이 안의 Newton)이어도 된다. 열 방정식은 공기와 코일을 포함한 메시 전체에서 푼다. |

결과는 고정된 `SteadyInductionHeat3DResult`이고 다음을 담는다.

- `eddy_current`: 넘겨받은 결과(복사하지 않음);
- `thermal`: `SteadyHeat3DResult`;
- `loss_density`;
- `induced_power`(W)와 영역별 몫 `region_power`;
- `generated_heat_rate`와 `outward_heat_rate`(W).

풀이는 받은 열이 `induced_power`와 같은지, Dirichlet·플럭스·대류 경계로 나가는 열이 그와 같은지를 각각 상대 `1e-10`으로
확인한다. 열 장은 같은 손실 밀도로 `solve_steady_heat_3d`를 부른 결과와 비트 단위로 같다.

**과도 가열.** 손실은 시간 평균이라 일정한 열원이다. `induction_loss_density_3d(...)`를
`galerkin.transient_heat3d.solve_transient_heat_3d`의 `heat_source_density`로 넘긴다.

### 온도 의존 전도도

`solve_steady_temperature_induction_heat_3d(mesh, *, frequency, electrical_conductivity, thermal_conductivity,
prescribed_temperature, initial_temperature, temperature_tolerance, relative_permeability=1.0, flux_walls=(),
conductors=(), stranded_coils=(), current=None, electric_potential=None, relative_tolerance=1e-10,
iteration_limit=100, relaxation_factor=0.5, inward_heat_flux=None, convection=None, heat_mesh=None,
solver="direct")`

[sigma(T)가 있는 3D 줄 가열](steady_joule_heat3d.md)의 Picard 계약을 포트 위상자를 고정한 채 따른다.
`electrical_conductivity`는 상수(공기는 0 허용), `ConductivityModel`, 또는 둘 중 하나의 영역표다. 반복마다 세 가지를 한다.

1. 사면체마다 평균 노드 온도에서 `sigma`를 평가한다.
2. 와전류를 푼다(`2 pi frequency`에서 `solve_eddy_current_3d`).
3. 그 손실 밀도로 열 `H(T_i)`를 푼다.

`max |H - T_i| <= temperature_tolerance + relative_tolerance max(|T_i|, |H|)`이고, 전도 사면체의 가장 큰 상대 전도도 변화가
`relative_tolerance` 이하이면 멈춘다. 아니면 `T_(i+1) = T_i + relaxation_factor (H - T_i)`. 모델이 없으면 첫 번째 결과를
돌려주며, 이는 단방향 결합과 비트 단위로 같다.

결과 `SteadyTemperatureInductionHeat3DResult`는 `eddy_current`, `thermal`, `loss_density`, `induced_power`,
`region_power`, `evaluation_temperature`, `history`(`SteadyInductionIteration3D` 기록)를 담는다. 반복 중 실패나
`iteration_limit` 도달은 기록과 마지막 상태를 담은 `InductionConvergenceError`(`JouleConvergenceError`)를 낸다.

거부: `ValueError`는 다음 경우다.

- 다른 타입의 결과, 또는 다른 메시;
- 구동을 둘 다 줌, 길이가 틀린 구동, 열이 여럿인 결과에 구동 없음;
- 풀이와 다른 전도도, 또는 음수 전도도;
- 열 풀이의 모든 거부.

`TypeError`는 문자열, 또는 `Mesh3D`가 아닌 메시다.

## 검증

사례와 기준은 코드 전에 등록했다(2026-12-19 사전 등록). 측정은 모두 Linux 컨테이너 하나(4코어, CPython 3.12,
BLAS 한 스레드)에서 했다. level 0–3이며, level마다 반지름·방위각 간격과 층 높이를 절반으로 줄인다.

시험:

- `tests/galerkin/test_induction_heating3d.py`: 구조 기준과 level 0 기록;
- `tests/galerkin/test_induction_heating3d_convergence.py`(slow): level 0–2의 기록과 차수;
- `tests/galerkin/test_reference_induction_heating3d.py`: scikit-fem 저장값.

**메시.** 메시는 메셔 없이 만든 결정적 한 층 고리 슬래브라 모든 플랫폼에서 같다.

- 중심 노드 하나와 `48 * 2**level` 노드짜리 고리들, 반지름은 축대칭 X-E1 격자;
- 높이가 가장 작은 반지름 간격인 한 층;
- 프리즘마다 정점 번호 규칙으로 사면체 셋.

**사례.**

- **X-E1 3D.** 축대칭 X-E1 원통의 3D판: `a = 1 mm`, `sigma = 5.8e7 S/m`, 미터당 2000회·10 A의 권선 안.
  세 변형 `(mu_r, delta/a) = (1, 0.3), (1, 1), (100, 0.3)`. 닫힌 꼴은 [축대칭 페이지](induction_heating.md#검증)의 것이다:
  손실 밀도, Lommel 단위 길이 손실, 반지름 온도(원통 `k = 50`, 바깥 `0.5`, `r = 3 mm`에서 300 K).
- **W.** 3 mm 귀환 원통 안의 도선 `a = 1 mm`, 자속 벽 단자 사이를 10 A로 구동, `a/delta = 2`. 새 닫힌 꼴
  (`exp(-i omega t)`, `k^2 = i omega mu0 sigma`):
  - `J_z = I k J0(kr)/(2 pi a J1(ka))`;
  - `W(s) = |I|^2 |k|^2 I0(s)/(4 pi a^2 sigma |J1(ka)|^2)`,
    `I0(s) = int_0^s t |J0(kt)|^2 dt = s Im(k J1(ks) conj J0(ks))/(omega mu0 sigma)`(Lommel).

  `W(a)`는 `1/2 Re(Z_int) |I|^2`와 구적에 `7e-16`까지 맞는다.

level 3 오차와 마지막 관측 차수:

| 기준 | X-E1 `mu_r` 1, `delta/a` 0.3 | 1, 1 | 100, 0.3 | W | 등록 |
|---|---|---|---|---|---|
| L1 요소 평균 손실 밀도, 상대 L2 | `1.197e-2`, 1.007 | `3.296e-4`, 1.087 | `1.197e-2`, 1.007 | `1.357e-2`, 1.008 | `<= 5e-3`, `>= 1.8`: **미충족**(값은 `delta/a` 1만 충족, 차수는 모든 사례 미충족) |
| L2 손실 밀도 대 `p(r)`, 상대 L2 | `2.568e-2`, 0.999 | `1.592e-2`, 0.999 | `2.568e-2`, 0.999 | `2.070e-2`, 1.001 | `<= 3e-2`, `>= 0.9`: 충족 |
| L3 총 손실 대 `W(a) h` | `5.395e-4`, 1.996 | `-2.199e-5`, 2.003 | `5.398e-4`, 1.997 | `4.838e-4`, 1.998 | `<= 2e-3`, `>= 1.8`: 충족 |
| H1(a) 온도, 메시 전체 | `4.999e-4`, 1.996 | `6.906e-5`, 2.000 | `5.002e-4`, 1.997 | `4.480e-4`, 1.997 | `<= 1e-3`, `>= 1.8`: 충족 |
| H1(b) 도체 안 온도 / `(T(0) - T_D)` | `5.031e-4` | `7.419e-5` | `5.034e-4` | `4.274e-4` | `<= 1e-3`: 충족 |
| H1(c) 노드 최대 / `(T(0) - T_D)` | `5.043e-4` | `7.434e-5` | `5.046e-4` | `4.324e-4` | `<= 1e-3`: 충족 |
| A(a) 같은 반지름 격자의 축대칭 엔진 대비 단위 길이 손실 | `2.481e-4`, 1.978 | `6.651e-5`, 2.005 | `1.071e-3`, 1.996 | — | `<= 2e-3`, `>= 1.8`: 충족 |
| A(b) 축대칭 엔진 대비 고리 평균 온도 / `(T(0) - T_D)` | `2.225e-4` | `9.411e-5` | `1.044e-3` | — | `<= 1e-3`: `mu_r` 100에서 **미충족**(나머지 충족) |

축대칭 페이지처럼 `(T(0) - T(a))`로 나눈 H1(b)는 보고만 한다: `0.324`, `0.033`, `0.324`, `0.130`. 도체가 거의 등온이라,
이 정규화는 손실 오차가 실어 오는 오프셋을 잰다.

**L1은 registered, not met.** 모든 사례에서 차수가 2가 아니라 1이다. 사후 진단은 풀이와 결합을 배제한다. 풀이 없이 정확한 장의
Nédélec 보간만으로도 X-E1(`1, 0.3`)에서 같은 1차 요소 평균이 나온다: level 0–2에서 `9.50e-2`, `4.77e-2`, `2.39e-2`(풀이:
`1.04e-1`, `4.90e-2`, `2.41e-2`). 최저차 Whitney 장은 사면체 안에서 일정하지 않고, `|E|^2`의 요소 평균에는 요소마다 상쇄되지
않는 `O(h)` 오차가 있다. 적분량(L3, H1, A)은 2차로 수렴한다. 등록은 P1 퍼텐셜의 요소 평균이 2차로 수렴하는 축대칭의 상한을
그대로 가져왔다. 상한은 바꾸지 않는다.

**`mu_r = 100`의 A(b)는 registered, not met**이다. `4.4 %` 차이다: `1.044e-3 > 1e-3`, 차수 1.99. 그 사례에서 두 엔진의 손실
오차는 부호가 반대라(3D `+5.4e-4`, 축대칭 `-5.3e-4`) 차이가 둘의 합 정도다. 상한은 바꾸지 않는다.

| 검사 | 기준 | 측정 |
|---|---|---|
| P1: 모든 사례·level에서 `sum q V` 대 `1/2 Re(e^H M_sigma e)` | `<= 1e-12` | `<= 2.9e-15` |
| P1: 포트 대수 `1/2 Re(I^H Z I)` 대비 | `<= 1e-10` | `<= 6.1e-14` |
| P1: `sigma = 0`에서 `q = 0`, `q >= 0`, 읽기 전용; 전압 구동 = 전류 구동 | 정확; `<= 1e-10` | 예; `<= 1.4e-15` |
| H2: 생성 대 유도; 외향 대 생성; 대류·플럭스가 있고 Dirichlet 노드가 없을 때도 | `1e-12`; 경계 척도의 `1e-10` | `<= 2.2e-16`; `<= 6.4e-13` |
| H3: 결합 열 배열 대 같은 `q`의 `solve_steady_heat_3d`, `k(T)` 모델로도 | 비트 동일 | 동일 |
| X: scikit-fem 12.0.2(BSD-3-Clause) 저장값, X-E1 (1, 0.3) level 0: 자체 N0 조립(공기에 `eps M`), 권선 하중, `q` 구적, P1 열 | `<= 1e-6` | `4.2e-11`(q), `3.7e-11`(T), `2.9e-11`(총) |
| B: 기존 모듈 무변경(diff 없음); 두 사례에서 `solve_eddy_current_3d`·`solve_steady_heat_3d`의 모든 출력 배열이 main과 가지에서 같음; 기존 시험 통과 | 동일 | 동일(Linux) |
| T: `q`로 `1e6` s까지 푼 `solve_transient_heat_3d` 대 정상 결합 상태(X-E1 (1, 0.3) level 1) | 상승의 `<= 1e-6` | `5.3e-14` |
| 기준 자기 검사: 요소 평균의 세분; 도선 닫힌 꼴; `alpha = 0`과 두 배 해상도의 sigma(T) 기준 | `<= 1e-8`; `<= 1e-10`; `<= 1e-9` | `3.5e-10`; `7e-16`; `4e-14`, `8e-12` |

scikit-fem 비교는 양쪽 저자가 같은 코드 대 코드 증거이며, 수렴 증거가 아니다. 등록한 결함 주입 다섯 가지를 모듈에 하나씩 넣었고,
바꾸지 않은 시험이 모두 잡았다. 주입한 결함은 `1/2` 누락, 무게중심 한 점 규칙, 사면체 하나만큼 밀린 손실 밀도, 고정된
`sigma(T)`, 허수부 누락이다.

**sigma(T)(사례 C).** X-E1 3D, `mu_r = 1`, `sigma = 5.8e7/(1 + 3.9e-3 (T - 300 K))`, 300 K에서 `delta/a = 0.3`, 30 A.
독립 기준은 반지름 문제 `-(1/r)(r H'/sigma(T))' = i omega mu0 H`와 반지름 열 방정식을 Chebyshev 배치와 완화 고정점으로 푼다.
galerkin을 쓰지 않는다.

| 기준 | level 0 | 1 | 2 | 3 | 마지막 차수 | 등록 |
|---|---|---|---|---|---|---|
| C1 단위 길이 총 손실 대 기준(`730.99 W/m`) | `1.95e-2` | `4.97e-3` | `1.25e-3` | `3.13e-4` | 1.998 | `<= 3e-3`: 충족 |
| C1 중심 상승 대 기준(`256.13 K`) | `1.72e-2` | `4.41e-3` | `1.11e-3` | `2.78e-4` | 1.997 | `<= 3e-3`: 충족 |
| C1 온도, 메시 전체(H1(a)와 같은 정의) | `1.70e-2` | `4.35e-3` | `1.09e-3` | `2.74e-4` | 1.997 | `<= 2e-3`, `>= 1.8`: 충족 |
| C2 `sigma(300 K)` 단방향 대 반복, 총 손실 | `0.237` | `0.245` | `0.247` | `0.247` | — | C1 손실 오차의 `>= 10`배(`790`배): 충족 |

반복은 모든 level에서 완화 단계 43–44번이었다(마지막 온도 변화 `<= 5e-8 K`, 전도도 변화 `<= 1e-10`). level 3은 2,552 s,
3.9 GB(한 스레드). C3(계약: 모델이 없으면 한 번 풀고 단방향과 비트 동일; 반복 한계; 온도 범위)는 충족이다.

## 한계

- 최저차 Nédélec 사면체에서 요소 손실 밀도는 1차로 수렴한다(위 L1). 총 손실과 온도는 2차로 수렴한다.
- `sigma(T)`를 반복하지 않으면 단방향이다. `mu_r`는 온도에 무관하다. 유도 반복의 Newton 단계는 제공하지 않는다.
- 같은 메시만 된다. 권선 저항 손실과 히스테리시스 손실은 들어가지 않는다.
- 정상 결합만 있다. 과도는 손실 밀도를 일정한 열원으로 넘기는 경로다.
- 검증 사례는 z 방향으로 변하지 않는 한 층 슬래브다. 결합 자체에는 그런 제약이 없다.
