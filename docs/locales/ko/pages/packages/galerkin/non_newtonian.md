# 2D 비뉴턴(일반화 뉴턴) 유동

[English](../../../../../packages/galerkin/non_newtonian.md) | **한국어**

`galerkin.non_newtonian`은 점성이 전단율에 따라 달라지는 유체의 정상 비압축성 유동을 2D, 깊이 1 m당, SI 단위로
풉니다. 요소는 [`galerkin.stokes`](stokes.md), [`galerkin.navier_stokes`](navier_stokes.md)의 Taylor–Hood
삼각형(2차 P2 속도, 1차 P1 압력)입니다.

```text
rho (u . grad) u - div(2 mu(gamma, T) eps(u)) + grad p = f,     div u = 0
eps(u) = (grad u + grad u^T) / 2,     gamma = sqrt(2 eps(u):eps(u))     (전단율, 1/s)
```

`rho = 0`은 크리핑(Stokes) 유동입니다. 경계 조건, 압력 게이지, 요소, 입력 검사의 거부, 요약값의 뜻은
[`galerkin.stokes`](stokes.md)와 같습니다. 점성은 삼각형마다 6x6 Gauss–Duffy 규칙의 36점에서 계산합니다.
Stokes 해석기가 모든 요소 적분에 쓰는 규칙입니다.

```python
from galerkin.mesh import rectangle_mesh
from galerkin.non_newtonian import Carreau, solve_non_newtonian_flow

mesh = rectangle_mesh(3.0, 1.0, 12, 6)                    # 높이 1 m, 길이 3 m 채널
law = Carreau(zero_shear_viscosity=1.0, infinite_shear_viscosity=0.01, time_constant=1.0, flow_behavior_index=0.4)
result = solve_non_newtonian_flow(mesh, viscosity_model=law, mass_density=0.0,
                                  prescribed_velocity={"bottom": (0.0, 0.0), "top": (0.0, 0.0)},
                                  traction={"left": (1.0, 0.0)})
result.shear_rate, result.dynamic_viscosity, result.volumetric_flow_rate_per_depth
```

## 점성 법칙

법칙은 키워드 전용 SI 매개변수를 가진 고정 레코드이며, 자기 매개변수를 스스로 검사합니다. `viscosity_model`은
법칙 하나이거나, 메시의 영역 이름과 정확히 같은 `{영역 이름: 법칙}` 표입니다(영역마다 법칙이 달라도 됩니다).

| 법칙 | `mu(gamma)` | 매개변수 |
|---|---|---|
| `Newtonian` | `mu` | `dynamic_viscosity`(Pa s) |
| `PowerLaw` | `clip(mu_r (gamma/gamma_r)^(n-1), mu_min, mu_max)` | `reference_dynamic_viscosity` `mu_r`(Pa s), `reference_shear_rate` `gamma_r`(1/s), `flow_behavior_index` `n > 0`, `minimum_dynamic_viscosity`, `maximum_dynamic_viscosity`(Pa s, 둘 다 필수) |
| `Carreau` | `mu_inf + (mu_0 - mu_inf) (1 + (lambda gamma)^2)^((n-1)/2)` | `zero_shear_viscosity` `mu_0`, `infinite_shear_viscosity` `mu_inf`(Pa s, `0 <= mu_inf <= mu_0`), `time_constant` `lambda`(s), `flow_behavior_index` `n`, 선택 `arrhenius` |
| `CarreauYasuda` | `mu_inf + (mu_0 - mu_inf) (1 + (lambda gamma)^a)^((n-1)/a)` | `Carreau`와 같고 `transition_exponent` `a > 0`이 더해짐 |
| `Cross` | `mu_inf + (mu_0 - mu_inf) / (1 + (lambda gamma)^m)` | `zero_shear_viscosity`, `infinite_shear_viscosity`, `time_constant`, `rate_exponent` `m > 0`, 선택 `arrhenius` |
| `Bingham` | `mu_p + tau_y (1 - exp(-m_r gamma)) / gamma`(Papanastasiou) | `plastic_viscosity` `mu_p`(Pa s), `yield_stress` `tau_y`(Pa), `regularization_time` `m_r`(s) |
| `HerschelBulkley` | 상·하한 있는 멱법칙 `+ tau_y (1 - exp(-m_r gamma)) / gamma` | `PowerLaw`의 매개변수와 `yield_stress`, `regularization_time` |

`gamma = 0`에서는 법칙마다 극한값을 씁니다(`Bingham`: `mu_p + tau_y m_r`). `PowerLaw`와 `HerschelBulkley`의
상·하한은 다른 유동 해석기처럼 단순한 최솟값·최댓값입니다. 한계에 닿은 곳에서는 점성이 전단율에 따라 변하지 않습니다.

**점조도 지수.** `tau = K gamma^n`의 `K`는 단위가 Pa sⁿ이라 `n`에 따라 바뀝니다. 그래서 고정 단위 인자에도,
단위 레지스트리에도 맞지 않습니다. 멱법칙은 대신 정한 전단율 `gamma_r`에서의 점성 `mu_r`를 받습니다:
`K = mu_r gamma_r^(1-n)`. `reference_shear_rate=1.0`(1/s)이면 `reference_dynamic_viscosity`가 수치상 `K`와
같습니다.

**온도.** `Carreau`, `CarreauYasuda`, `Cross`는
`arrhenius=ArrheniusShift(activation_temperature=E/R(K), reference_temperature=T_ref(K))`를 받습니다.
시간–온도 중첩 `mu(gamma, T) = a_T mu(a_T gamma)`, `a_T = exp(E/R (1/T - 1/T_ref))`입니다. 이때 `temperature`(K)가
필요합니다. 양의 상수이거나, 적분점과 벽 모서리 중점에서 계산하는 콜백 `(x, y) -> (...,)`입니다. 값 배열은 풀기 전에
거부합니다. 온도는 주어지는 값이며 풀지 않습니다.

## 입력

| 인자 | 뜻 |
|---|---|
| `viscosity_model` | 법칙 하나 또는 법칙의 영역 표 |
| `mass_density` | `rho`, kg/m³. `>= 0`인 실수 스칼라 또는 정확한 영역 표(`0`: 크리핑 유동). 필수 |
| `prescribed_velocity`, `traction`, `body_force_density`, `element_order` | [`solve_stokes`](stokes.md)와 같음 |
| `temperature` | K. 법칙에 `ArrheniusShift`가 있을 때, 그때만 필요 |
| `initial_velocity` | `None` 또는 P2 자유도 위치의 `(N + E, 2)` 배열(예: 가까운 매개변수의 해) |
| `coordinate_system` | `"cartesian"`만. 이 판에서 축대칭 형식은 거부합니다 |

## 풀이

법칙이 모두 `Newtonian`이면 [`solve_stokes`](stokes.md)(`rho = 0`, 초기 속도 없음) 또는
[`solve_navier_stokes`](navier_stokes.md)를 그대로 부릅니다. 속도와 압력은 그 결과와 비트 단위로 같습니다.

그 밖에는 속도와 압력을 함께 Newton 방법으로 풉니다. 점성의 정확한 도함수

```text
d/du [int 2 mu eps(u):eps(v)] [w] = int 2 mu eps(w):eps(v) + int (4 mu'(gamma)/gamma) (eps(u):eps(w)) (eps(u):eps(v))
```

와 대류의 Newton 부분을 씁니다. 시작은 법칙마다 정한 시작 점성(`mu_0`, `mu_r`, `1000 mu_p`로 상한을 둔
`mu_p + tau_y m_r`; 이동이 있으면 `a_T`를 곱함)으로 푼 뉴턴 유동입니다. 정규화 잔차가 `1 - 1e-4 s` 배로 줄지 않는
동안 단계를 반으로 줄입니다(최대 10번). Newton이 멈추면(30단계, 느린 단계 5번 연속, 또는 선탐색 소진) 단계별로
이어 풉니다. 유동 거동 지수는 1에서 목표값까지 8등분하고, Papanastasiou 시간은 `1/gamma_scale`에서 10배씩
키웁니다(`gamma_scale`은 시작 해의 최대 전단율). 각 단계는 정규화 잔차가 `1e-10` 이하이고
[속도도 수렴](navier_stokes.md#속도의-수렴)하면 끝납니다.
자유 속도 자유도의 운동량 잔차, 연속 방정식 잔차, 압력 게이지를 각각 자기 척도(절댓값 항의 합)로 나누고, 그중
가장 큰 비를 씁니다. 척도 하나를 함께 쓰면 N/m와 m²/s가 섞입니다. 1 m 공동에서 `mu_0 = 1e-7` Pa s일 때 한 단계 일찍
멈춰, 다른 단위 척도에서 푼 같은 무차원 문제의 해와 `1.0e-7`(상대 속도) 차이가 났습니다. 지금은 `1.3e-15`까지 같습니다.
닿지 못하면 `NonNewtonianConvergenceError`(`RuntimeError`)가 잔차 `history`와 시도한 `stages`를 담아 나옵니다.
부분 결과는 돌려주지 않습니다.

잔차 허용 오차는 해의 오차가 아닙니다. 시험의 Carreau 채널에서 마지막 잔차 `9.0e-11`일 때 속도는 수렴한 이산해와
`2.2e-8`(상대) 차이가 나며, Newton 한 단계 거리입니다(다음 단계는 `2e-16`). 그래서 시작점이 다른 두 풀이는 그
수준에서 다를 수 있고, 허용 오차를 줄이면 반올림 수준까지 같아집니다.

## 결과

`NonNewtonianFlowResult`(고정, 읽기 전용 배열, `.units`):

| 필드 | 모양 | 단위 / 뜻 |
|---|---|---|
| `velocity`, `edges`, `pressure` | `StokesResult`와 같음 | m/s, 절점 쌍, Pa |
| `quadrature_points` | `(T, 36, 2)` | m. 다음 네 값이 주어지는 점 |
| `shear_rate` | `(T, 36)` | 1/s |
| `dynamic_viscosity` | `(T, 36)` | Pa s, `mu(gamma, T)` |
| `equivalent_stress` | `(T, 36)` | Pa, `mu gamma`. 점성 응력의 크기 |
| `yielded` | `(T, 36)` bool 또는 `None` | 법칙에 항복 응력이 있으면 `equivalent_stress > tau_y`, 없는 곳은 `True`. 항복 응력이 있는 법칙이 없으면 `None` |
| `volumetric_flow_rate_per_depth`, `wall_shear_stress` | dict | `StokesResult`와 같음. 벽 점성은 그 변을 가진 삼각형에서 변 중점 값으로 계산 |
| `viscous_dissipation_per_depth` | float | W/m, `int mu gamma^2` |
| `pressure_error_estimate` | (N,) | Pa, `pressure`의 추정 오차([압력의 오차](stokes.md#압력의-오차)). `initial_velocity`가 이미 답이면 `None` |
| `newton_residuals`, `iteration_count`, `continuation` | | Newton 단계마다의 잔차, 그 수, 푼 단계(이어 풀기가 없으면 `("target",)`) |

항복 지도는 정칙화에 따라 달라집니다. Papanastasiou 법칙에서 유체는 결코 강체가 되지 않고, 지도는 응력이 `tau_y`를
넘는 곳을 표시합니다. 평판 Poiseuille 유동에서는 `mu gamma = G |y|`가 정확히 성립해 지도의 경계가 `m_r`에 따라
움직이지 않습니다. 일반 유동에서는 움직이므로, 미항복 영역은 `m_r`를 바꿔 본 결과와 함께 읽어야 합니다.

## 검증

사전 등록(2026-12-22, 풀이 전 개정 하나)했고, 기준은 나중에 완화하지 않습니다. Linux, Python 3.12.3.

| 관문 | 확인 | 결과 |
|---|---|---|
| G1 | Newtonian 법칙이 `solve_stokes`, `solve_navier_stokes`(공동 Re 100)와 같음 | 비트 동일, 충족 |
| G2 | 상수 점성으로 돌린 적분점 경로, ≤ 1e-12 | 9.4e-16 … 7.5e-15, 충족 |
| G3 | 닫힌 꼴과 1D 근 풀이에 대한 평판 Poiseuille, ny = 32: ≤ 1e-4(Carreau, Carreau–Yasuda, Cross, 멱법칙 n = 1.5), ≤ 1e-3(멱법칙 n = 0.5, Bingham, Herschel–Bulkley); 벽 전단 ≤ 1e-3; 플러그 반폭 H/32 안 | 멱법칙 n = 1.5의 속도만 1.78e-4 > 1e-4로 **registered, not met**(유량과 벽 전단은 충족; 오차는 중심선에 있고, 중심선 쪽으로 모은 메시에서 2.9e-5로 줄어듦), 나머지 충족 |
| G4 | 제조해, 8–64의 마지막 두 쌍 차수: 속도 L2 ≥ 2.8, H1 ≥ 1.8, 압력 ≥ 1.8 | ≈ 3.0, 2.0, 2.0(Carreau, 멱법칙 n = 1.5, rho = 10인 Carreau), 충족 |
| G5 (a) | Newton 행렬 대 중심 차분, ≤ 1e-6 | 모든 법칙에서 ≤ 1e-9, 충족 |
| G5 (b) | 2차 수렴, 마지막 두 비 ≥ 1.8 | 1.743, 1.935로 **registered, not met**(전체 Newton 단계; 허용 오차를 줄여 재면 반올림 전까지 비가 1.35, 1.74, 1.93으로 커짐: 점근 수렴에 들어가는 중) |
| G6 | 같은 메시·같은 적분 규칙의 독립 scikit-fem 구현, ≤ 1e-9 | Carreau 원기둥 4.9e-15, 멱법칙 공동 8.0e-16, Bingham 채널 2.1e-13, 충족 |
| G7 | Re 100 덮개 구동 공동 대 Ghia 외(1982), 0.02 U 안 | n = 1 충족(−0.2140, −0.2091 대 −0.2109, −0.2058). n = 0.5, 1.5는 **registered, not met: no source**(닿는 출판 표 없음) |
| G8 | Bingham 채널, 정확한 Bingham 유체에 대한 유량 오차의 `m_r` 기울기가 [−1.2, −0.8] | ny = 32, `m_r gamma_s` = 1e2–1e3에서 −0.976, 충족 |
| G9 | Arrhenius: 균일 온도가 다시 맞춘 법칙과 ≤ 1e-14; 채널을 가로지르는 온도 ≤ 1e-4 | Linux에서 3.49e-14로 **registered, not met**(반올림, 추정); 9.996e-5, 충족 |

시험은 `tests/galerkin/test_non_newtonian_*.py`와 `test_crosscheck_skfem_non_newtonian.py`입니다. 충족하지 못한
관문은 시험이 "registered, not met"을 기록하고 측정값을 고정합니다(post hoc 표시).

## 한계

- **움직이는 시작값에서 정지한 흐름.** 해가 정지해 있는데(모든 지정 속도 0, 견인력과 체적력 없음)
  `initial_velocity`가 0이 아니면 `NonNewtonianConvergenceError`로 끝납니다. 반복값이 자기 척도와 함께 0으로 가므로
  정규화 잔차가 0.2 근처에 머뭅니다(Carreau 공동에서 측정). `None`에서 시작하면 같은 흐름이 곧바로 속도 0으로 끝납니다.
- **평면만.** 축대칭(r, z) 형식은 거부합니다. hoop 항은 자기 적분 규칙을 쓰는데, 그 규칙에서도 점성과 그 도함수를
  따로 검증해야 하기 때문입니다. 3D와 과도 유동은 없습니다.
- **일반화 뉴턴만.** 점탄성, 요변성, 벽 미끄럼, 압력 의존 점성은 없습니다. 온도는 주어지는 값이며 풀지 않습니다.
- **정칙화한 항복 응력.** Bingham과 Herschel–Bulkley는 Papanastasiou 정칙화를 씁니다. 정칙화하지 않은 정확한
  문제는 풀지 않습니다. 고정 메시에서 정확한 항복 응력 유체에 대한 오차는 이산화 오차가 더 작은 동안에만
  `1/m_r`처럼 줄고, `m_r`가 크면 다시 커집니다(등록한 Bingham 채널에서 ny = 32일 때 `m_r gamma_s ≈ 1e3` 너머).
  `m_r`와 함께 메시를 세분하세요.
- **낮은 정칙성.** 전단 농화 멱법칙(`n > 1`)은 전단율이 0인 곳에서 속도가 `xi^(1 + 1/n)`처럼 변해 P2 수렴이
  느립니다(`n = 1.5`의 채널 중심선에서 약 1차).
- 높은 레이놀즈 수를 위한 **안정화는 없습니다**(`solve_navier_stokes`와 같음).
- **여기서 검증하지 않음:** macOS, Windows(플랫폼 실행에 맡김).
