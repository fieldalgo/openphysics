# 2D 과도 부력 유동: 시간에 따른 층류 자연 대류(Boussinesq)

[English](../../../../../packages/galerkin/transient_buoyant_flow.md) | **한국어**

[문서 홈](../../index.md)

`galerkin.transient_buoyant_flow.solve_transient_buoyant_flow`는 자연 대류를 시간에 따라 풉니다: 온도가 무게를 바꾸어
움직이는 유체와 고체 영역의 열전도를 초기 상태에서부터 풉니다. 같은 이산화 위에서 시간 미분을 더한
[`galerkin.buoyant_flow`](buoyant_flow.md)입니다.

깊이 1 m당, 미터 단위의 적합한 삼각형 메시 하나 위에서:

    rho du/dt + rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g + f,   div u = 0   (유체)
    rho_c dT/dt + rho_c u . grad T - div(k grad T) = Q                                                 (모든 영역)

고체 안과 유체–고체 경계면에서 u = 0(점착)이고 T는 경계면에서 연속입니다. 고체의 rho_c는 0이어도 됩니다: 그
영역은 열을 저장하지 않습니다(준정적 전도).

```python
import numpy as np
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.transient_buoyant_flow import solve_transient_buoyant_flow

side = 0.02                                           # 20 mm 공기 공동, 삼각형 둘씩인 8 x 8 칸
grid = rectangle_mesh(side, side, 8, 8)
nodes, triangles = grid.nodes, []
for tri in grid.triangles.tolist():                   # 모서리 삼각형(세 꼭짓점이 점착 벽 위)은
    xy = grid.nodes[tri]                              # 자유 속도가 없으므로 무게중심에서 나눕니다
    if np.all(np.any(np.isclose(xy, 0.0) | np.isclose(xy, side), axis=1)):
        nodes = np.vstack([nodes, xy.mean(axis=0)])
        m = len(nodes) - 1
        triangles += [[tri[0], tri[1], m], [tri[1], tri[2], m], [tri[2], tri[0], m]]
    else:
        triangles.append(tri)
mesh = Mesh(nodes, np.array(triangles), grid.boundary, grid.boundary_edges,
            np.zeros(len(triangles), dtype=int), ["air"])

result = solve_transient_buoyant_flow(
    mesh, fluid_regions="air",
    mass_density=1.2, dynamic_viscosity=1.8e-5, isobaric_expansion_coefficient=1 / 300,
    thermal_conductivity=0.026, volumetric_heat_capacity=1200.0,
    reference_temperature=300.0, gravitational_acceleration=(0.0, -9.81),
    prescribed_velocity={"left": (0, 0), "right": (0, 0), "bottom": (0, 0), "top": (0, 0)},
    prescribed_temperature={"left": lambda x, y, t: 300.0 + 10.0 * np.minimum(t / 30.0, 1.0), "right": 300.0},
    time=np.linspace(0.0, 60.0, 31), initial_temperature=300.0,
    probes={"centre": (0.01, 0.01)}, field_interval=10)
result.time, result.field_steps           # (S+1,) s; 저장한 시간 수준(10번째마다와 마지막 둘)
result.velocity, result.temperature       # 저장한 수준에서, BuoyantFlowResult의 필드와 같은 배치
result.reaction_heat_rate_per_depth       # {태그: (S,)} W/m, 단계마다의 일관 반력
result.probe_temperature["centre"]        # (S+1,) K
points = np.array([[0.005, 0.01], [0.015, 0.01]])
result.fields_at(points, level=-1)        # 저장한 필드를 점 (P, 2) m에서 계산
```

## 이산화와 풀이

- **공간.** `galerkin.buoyant_flow`의 것 그대로입니다: 유체 부분 메시의 Taylor–Hood P2/P1(경계면 태그
  `"interface"`, 점착), 전체 메시의 P2 온도, tau를 지연시킨 SUPG(`stabilization="supg"`가 기본, 또는 `"none"`),
  유체 부분마다 유동 블록과 압력 기준 하나. 정상 엔진의 연성 계를 훅으로 다시 쓰며, 훅을 쓰지 않으면 계산이
  그대로입니다(결과의 해시가 바꾸기 전과 비트 단위로 같습니다). 두 엔진 모두 이 계를 입력 검사, 경고와 함께 패키지
  비공개 모듈 `galerkin._buoyant_flow_common`에서 가져옵니다.
- **질량.** 유체 부분마다의 운동량 질량 `M`은 rho로 가중합니다(`galerkin.transient_navier_stokes`의 것). 열 질량
  `M_T = int rho_c phi_i phi_j`는 전체 메시에서 조립합니다(영역마다 rho_c).
- **시간.** 균일한 격자: 시간 간격이 1e-12 상대까지, 또는 그 수준에서 시각의 반올림인 4 eps max|t|와 간격의
  1e-9까지 같아야 합니다(`np.linspace(600, 660, 601)`의 간격은 상대 1.1e-12, 곧 0.78 eps 660 s만큼 다릅니다). 첫 단계는 후진 Euler, 그 뒤 모든 단계는 BDF2
  `(3 x^{n+1} - 4 x^n + x^{n-1}) / (2 dt)`이며 속도와 온도에 같이 씁니다. 경계값, 체적력, 열원은 새 시간 수준에서
  계산합니다.
- **단계마다 Newton.** 정상 Jacobian에 속도 블록의 `(alpha_0/dt) M`과 온도 블록의 `(alpha_0/dt) M_T`를 더합니다
  (첫 단계 alpha_0 = 1, 그 뒤 3/2). 연성 블록은 정상 것 그대로입니다. 단계마다 `2 x^n - x^{n-1}`(첫 단계는 `x^0`)에
  새 수준의 지정값과 마지막 압력을 넣어 시작하고, Newton 풀이를 적어도 한 번, 많아야 10번 하며(하한을 둔 잔차가 허용 오차에 있고
  행 자신의 척도로 잰 잔차가 풀이마다 절반 넘게 줄고 있으면 5번까지 더), 정규화 잔차가
  `newton_tolerance`(기본 1e-10)에 이르면 멈춥니다. 분해는 정상 엔진의 것(COLAMD를 쓰는 SuperLU, 개선 한 번)입니다.
  `stabilization="none"`이면 Jacobian이 정확합니다(확인 T5).
- **잔차 척도와 그 하한.** 행 묶음(유체 부분의 운동량 행, 연속 행, 자유 온도 행)마다 max|r|를 가장 큰 행 척도, 곧
  반복값에서 그 행 항들의 합 |A||x| + |b|로 나눕니다. 열 행은 지정 온도의 평균, 없으면 대류 주위 온도의 평균, 그것도 없으면
  0에서 잽니다(정상 엔진의 기준점이며 시간 항에도 씁니다). 켈빈 온도는 절대 수준에 저장되므로, 평형 가까이나 등온
  시작에서는 행 자신의 척도가 차이와 함께 줄지만 그 행의 반올림은 eps T에 머뭅니다. 20 mm 공기 정사각형에서 이것은
  반올림을 반올림과 견주었습니다: 모든 벽을 300 K에서 310 K로 데우면 14단계에서, 한 벽만 데우면 79단계에서, 310 K나
  293.15 K의 등온 시작은 처음 단계에서 오류를 냈습니다. 그래서 정상 엔진처럼 열 행과 운동량 행의 척도는 절대 수준에서 같은
  항의 `100 eps / newton_tolerance`배(많아야 1배) 이상입니다: 열 행은 |A_T||T| + |b|에 단계의 시간 항
  |M_T|(|h| + c |anchor|)를 더한 것, 운동량 행은 |T| + |T_ref|로 셈한 부력입니다. 운동량 행과 연속 행에는 풀이의 속도
  척도 U에서의 두 번째 하한 (|A| + c|M|) U와 |B| U가 있습니다. U는 초기 속도, 그 단계의 지정 속도, 자유 낙하 속도
  (|g| beta dT L)^(1/2) 가운데 가장 큰 것입니다(dT는 초기 온도와 지정 온도의 가장 큰 |T − T_ref|, L은 g 방향의 유체
  길이). 셋이 모두 0이면(유체를 움직이는 것이 없음: g = 0, beta = 0 또는 온도 차이 없음, 정지) U는 유체의 가장 긴
  길이 L에 대한 점성 속도 max nu / L입니다. 이 하한이 없으면 beta = 0에서 감쇠하는 소용돌이가 8 × 8에서 65단계에 이르러
  5e-31 m/s로 멈췄고, 데운 두 고체 판 사이에 정지한 액체 층(g = 0 또는 beta = 0)은 결합 풀이가 항이 0인 행에 1e-34 m/s를
  남겨 6단계에서 거부되었습니다; 이제 수렴합니다(8단계 동안 단계마다 한 번, 200단계 동안 많아야 4번). 허용 오차와 관계없이 하한은
  절대 항의 100 eps만큼의 잔차를 허용합니다: 수준 T0에서 차이 dT는 단계마다 대략 100 eps T0 / dT까지 풀리고(310 K에서
  1e-3 K 경사는 0 K의 같은 풀이와 T가 1.1e-8, u가 7.6e-9까지 일치), 속도는 대략 100 eps U까지 풀립니다. 300 K 옮긴 같은
  풀이는 u와 T − 300 K가 4 × 4에서 2.2e-15와 3.7e-15까지 같습니다(±10 K의 벽, 그리고 대류만). 모든 잔차가 그 항들의 반올림 수준에
  머문 채 멈춘 단계는 오류가 그렇게 알립니다. 정상 엔진처럼 하한은 멈춘 반복만 받아들이고 떨어지는 반복을 끝내지
  않습니다: 단계는 행 자신의 척도로 잰 잔차가 `newton_tolerance`에 이르면 수렴하고, 하한을 둔 잔차가 거기 있고, 자신의
  척도로 아직 `newton_tolerance` 위인 묶음이 모두 그 항들의 절대 크기의 1 eps 안이며(하한을 둔 잔차만으로는 100 eps까지
  받아들임; 멈춘 잔차는 0.1~0.3 eps), 자신의 잔차가 멈췄으면 반올림에서 멈춥니다(단계마다 `stopped_at_rounding`). 4 eps이면
  벽으로 열유속 k dT / L을 받는 공기 정사각형(dT 3e-12 K, Ra 1e5, dt 100 s, 6 × 6)이 1단계를 그 항들의 2.7 eps에서 멈춰 0 K
  풀이와 1.0 달랐습니다; 1 eps이면 5번 풀고 5.4e-2 다릅니다. 물, 오일, 공기, 열유속·옆 가열, Ra 1e3과 1e5, 1e-8, 1e-10,
  3e-12 K, dt 1, 10, 100 s(6단계)에서 1 eps 위의 반올림 멈춤은 3e-12 K에서만 있었습니다. 10번째 풀이 뒤 하한을 둔 잔차는 허용
  오차에 있으나 자신의 잔차가 아직 뚜렷이 떨어지는 단계는 5번까지 더 풉니다; 그래도 떨어지고 있으면 0 K에서처럼 수렴하지
  않은 것으로 거부합니다. 전에는 "풀이가 남지 않음"이 반올림 멈춤이 되어, SUPG 없는 Ra 1e5, 300 K의 2e-7 K, dt 10 s,
  6 × 6에서 1단계가 경고 없이 0 K 풀이와 2.6e-4 달랐습니다; 이제 12번 풀고 1.2e-7 다릅니다. 300 K의 1e-6 K(Ra 1e5,
  4 × 4, 4단계)에서 u는 0 K 풀이와 4.1e-8 다르며, 하한이 떨어지는 단계를 끝낼 수 있던 때는 4.9e-5였습니다. 열 행의 하한이 그 자신의 척도의 1e6배를 넘고(300 K에서 대략 1e-7 K부터,
  기본 허용 오차로 판단) 입력에 온도 차이가 있으면, 초과가 가장 큰 단계에서 결과가 경고합니다(정상 엔진처럼 "rounding
  limits the resolution"): 4 × 4, Ra 1e5에서 300 K의 1e-8 K는 경고되고(속도가 0 K의 같은 풀이와 1.0e-5 다름; 하한이 떨어지는 반복을 끝낼 수 있던 때는 5.2e-4), 그
  풀이, 300 K의 1e-4 K, 등온 시작은 경고하지 않습니다. 경고는 속도가 적어도 대략 eps T0 / dT만큼(그 항들의 x > 1 eps에서
  멈춘 뒤에는 적어도 대략 10 x eps T0 / dT만큼) 틀릴 수 있다고 알립니다. 두 수는 정상 엔진의 옆에서 데운 공기 정사각형에서
  잰 것이며 상한이 아닙니다: 여기의 1e-8 K 풀이는 밝힌 6.7e-6에 대해 1.0e-5 다르고, 정상 엔진에서 벽 열유속이나 체적
  열원으로 열이 들어오면 밝힌 값의 2~12배였습니다. T1a, T2, T3b(i), T8의 풀이는 하한이 있으나 없으나 비트 단위로
  같습니다.
- **시간 속의 SUPG.** 강한 잔차에 단계의 이산 시간 미분이 들어가
  `rho_c (D_t T + u . grad T) - k lap T - Q`가 되므로 기법이 일관성을 유지합니다. 이는
  `(alpha_0/dt) tau rho_c (u . grad phi_i) phi_j`와 그 u 미분을 더합니다. tau는 1/dt 항이 없는 정상 공식입니다.
- **단계 안의 이어 풀기는 없음.** 수렴하지 않은 단계는 단계 번호(`time_index`), 그 시각(`time`), 잔차(`history`)를
  담은 `TransientBuoyantFlowConvergenceError`를 내고 더 작은 시간 간격을 권합니다. 그 `partial`은 그 단계 앞까지 계산한
  수준의 결과(`time[:time_index]`, `field_interval`대로의 필드와 마지막 두 수준; 거기서 멈춘 같은 풀이와 비트 단위로
  같음)이므로, 같은 시간 간격이면 `initial=`로, 더 작은 간격이면 그 마지막 수준에서 `initial_temperature`와
  `initial_velocity`로 이어 갈 수 있습니다.
- **초기 상태.** `initial_temperature`(스칼라, 메시 P2 자유도의 (N + E,) 배열, 또는 호출 가능 객체 (x, y))와
  `initial_velocity`(기본은 정지; 유체 부분 메시 P2 자유도의 (n_f + e_f, 2) 배열, 또는 호출 가능 객체 (x, y))를
  지정 자유도까지 주어진 그대로 씁니다(사영하지 않으므로 초기 압력층이 생길 수 있습니다). 값은 실수여야 합니다: 복소수를 돌려주는 호출 가능 객체(여기나
  `prescribed_temperature`의 것)는 거부합니다. 또는 `initial=`에
  `BuoyantFlowResult`(한 수준: 첫 단계가 후진 Euler)나 `TransientBuoyantFlowResult`를 줍니다. 후자는 마지막 두 수준으로
  BDF2를 이어 가며, `time[0]`은 그 마지막 시각이어야 하고 시간 간격은 그 `time_step`입니다. 그래서 결과에서 이어 간
  풀이는 끊지 않은 풀이와 비트 단위로 같습니다(확인 T7). 그 결과는 같은 메시, 같은 유체의 것이어야 합니다:
  `fluid_nodes`와 유체 부분(영역과 절점)을 견주므로, 개수가 같아도 다른 유체 영역의 결과는 거부합니다.
- **시간에 따른 입력.** `prescribed_velocity`, `traction`, `body_force_density`의 호출 가능 객체는 (x, y, t)를 받고,
  `prescribed_temperature`는 태그마다 상수나 호출 가능 객체 (x, y, t)를 받으며(자유도 번호에는 상수),
  `heat_source_density`는 호출 가능 객체 (점 (Q, 2), t)를 받습니다. (x, y, t)가 필요한 곳의 (x, y) 호출 가능 객체는
  인수 이름을 알리며 거부합니다. 상수는 상수로 남습니다. `inward_heat_flux`, `convection`, 물성은 시간에 따라 바뀌지
  않습니다. 닫힌 유체 부분의 지정 속도는 단계마다 알짜 유량이 0인지 확인합니다. 지정 온도도 대류도 없는 성분은 열을 저장하면(어딘가
  rho_c > 0) 받아들입니다: 정상 문제와 달리 시간 단계의 열 질량이 그 수준을 정합니다. 균일한 열원이 있는 단열 공기
  정사각형은 300 K + Q t / rho_c로 3.8e-12 K까지 데워지고, 처음 온도 기울기가 있으면 저장 열을 7.2e-14까지 지킵니다. 모서리를 함께 쓰는 두 경계 태그는, 조건이 두 번
  적용되거나(`inward_heat_flux`, `convection`, `traction` 태그 둘) 무시되는(지정 온도 아래의 열유속이나 대류, 지정 속도
  아래의 견인력) 경우 두 태그 이름을 알리며 거부합니다. 이름만이 아니라 모서리 집합을 견줍니다.

## 결과

`TransientBuoyantFlowResult`(배열은 읽기 전용):

- `time` (S+1,) s와 `time_step`; `field_steps`(`field_interval`번째 수준마다와 마지막 둘)의 필드: `velocity`
  (F, n_f + e_f, 2), `pressure` (F, n_f)(닫힌 부분마다 평균 0; `initial`이 압력을 주지 않으면 수준 0은 NaN),
  `temperature` (F, N + E). 메모리: 48 × 192의 8:1 공동은 수준 하나에 약 0.9 MB이므로 20,000단계를 모두 저장하면
  18 GB가 듭니다.
- 시각마다 (S+1,): `stored_heat_per_depth` int rho_c T, `kinetic_energy_per_depth` 1/2 u^T M u.
- 단계마다 (S,), 그 단계 자신의 계에서: `heat_storage_rate_per_depth`(1^T M_T D_t T),
  `generated_heat_rate_per_depth`, `prescribed_heat_rate_per_depth`(질량 항을 포함한, 모든 지정 온도 자유도의 일관
  반력 합), `reaction_heat_rate_per_depth` {태그: (S,)}(태그마다의 같은 합; 두 태그에 걸친 자유도는 둘 다에 셈),
  `outward_prescribed_heat_rate_per_depth`, `outward_convective_heat_rate_per_depth`,
  `advective_heat_rate_per_depth`(int rho_c u . grad T. 이것은 `enthalpy_outflow_per_depth`(경계에서의
  int rho_c T u . n, 바깥 방향)와 `divergence_heat_defect_per_depth`(−int rho_c T div u: Taylor–Hood 속도는 P1에
  대해서만 발산이 없으므로 이 가짜 열원은 0이 아님)의 합),
  `residual_heat_rate_per_depth`(자유 온도 행 잔차의 합, Newton이 남긴 것), `heat_rate_imbalance_per_depth`와
  `relative_energy_balance`(저장에서 다른 항을 뺀 것을 가장 큰 항이나 총 반력·총 저장·총 대류 열로 나눈 값. 알짜 항이
  사라지는 대칭 문제를 그 반올림에 대어 재지 않으려는 것). 자유 행 잔차와 발산 결함이 모두 항에 들어 있으므로, 이
  항등식은 Newton이 어디서 멈추든, 발산 결함이 얼마든 반올림까지 성립하며 어느 것도 보여 주지 못합니다.
  `relative_heat_defect`가 보여 줍니다: 저장 열을 경계를 지나는 열(발생, 반력, 열유속, 대류, 엔탈피 유출)과 견준 것,
  곧 결함과 자유 행 잔차를 합친 것을 가장 큰 항으로 나눈 값입니다. 이 값이 1e-3을 넘는 단계는 둘을 함께 알리는
  "heat balance" 경고를, 자유 행이 가장 큰 항의 1e-3을 넘는 총 잔차(|잔차| 합의 절반)를 남긴 단계는 "Newton's
  residual" 경고를 냅니다(대칭 공동에서는 알짜 합이 상쇄됨). SUPG 없는 8 × 8, Ra 1e6의 닫힌 공동을 T = 0에서 시작하면
  결함이 저장 열의 8.5 %입니다(relative_heat_defect 0.17, relative_energy_balance 7.7e-15).
  `newton_tolerance=0.5`, dt 0.01이면 한 번씩 푼 5단계 뒤 속도가 478 % 틀리는데 수지는 1.5e-14입니다. 둘 다 경고되고,
  T1a, T3b(i), 이 문서의 예제는 경고되지 않습니다(1e-14). 1e-3이라는 수준은 이 측정 뒤에 골랐습니다.
  두 경고 모두 가장 큰 항을 적어도 열 행의 반올림을 1e-3으로 나눈 값(절대 온도 수준의 행 항들에 eps를 곱해 모든 행에
  걸쳐 더한 것)으로 봅니다: 열률이 대략 1e-30 W/m(그 반올림의 1e-16)인 300 K의 등온 방은 수지가 가장 큰 항의 1을 놓치고
  Newton 잔차가 그 0.04를 남긴다고 경고했으나 이제 조용합니다; 300 K의 1e-8 K(가장 큰 항이 반올림의 350배, 4 × 4에서
  수지가 그 4.8e-2를 놓침, 0 K에서와 같음)는 여전히 경고됩니다.
- `probe_points`, `probe_velocity` (S+1, 2), `probe_temperature` (S+1,), `probe_pressure` (S,)(time[1:]에서)를
  P2/P1 필드에서 계산합니다(유체 밖의 탐침은 속도 0, 압력 NaN). `fields_at(points, level)`은 저장한 수준을 같은
  방식으로 계산합니다(상태를 다른 메시로 넘길 때 씀).
- 단계마다의 `newton_residuals`(시작에서, 그리고 풀이마다), `newton_solves` (S,), 정상 결과와 같은 `rayleigh_number`,
  `warnings`. Rayleigh 추정값과 온도 경고(비-Boussinesq, 난류 가능성)는 단계들 가운데 가장 큰 것이며 그 시각을 메시지에
  적습니다: 20 mm 공기 정사각형의 벽을 10 s 동안 40 K 올리면 40 s에 공동이 300 K로 돌아와도 t = 5 s(0.133)에서
  경고되고, Ra는 마지막 수준의 5e-6이 아니라 3.22e4입니다. 정지 경고는 마지막 수준의 것이고, 도약·열 수지·Newton 잔차
  경고가 뒤따릅니다.

## 검증

`tests/galerkin/test_transient_buoyant_flow.py`(T1–T7, 결함 주입)와
`tests/galerkin/test_crosscheck_skfem_transient_buoyant_flow.py`(T8)에 확인이 있으며, 구현 전에 등록했습니다
(2026-12-23, 같은 날 수정 하나). 정사각 문제는 정상 등록의 척도(L = 1, rho = k = rho_c = 1, mu = Pr = 0.71,
beta = 1e-3, |g| = Ra Pr / beta, T_ref = 1/2; 시간 단위 L²/alpha)로, 유체의 모서리 삼각형을 나눈 `rectangle_mesh`
위에서 풉니다. "범위"는 필드의 최댓값 − 최솟값입니다. Linux에서 2026-12-23에 측정했습니다. T1b의 참고값은
[정상 문서](buoyant_flow.md#검증)의 것입니다.

| 확인 | 문제 | 기준 | 측정 |
|---|---|---|---|
| T1a | 정사각 공동 Ra 1e4, 16 × 16, none; 정지 상태, 안쪽 T = 1/2(벽 1과 0), dt 0.02, t = 5까지 250단계 | 마지막 단계의 변화 ≤ 범위의 1e-9; 그 뒤 u, p(평균 제거), T와 두 벽의 Nu가 정상 엔진과 1e-8 안 | 변화 8.9e-16; u 3.4e-11, p 9.0e-11, T 1.0e-11, Nu 5.5e-12(Newton 풀이 278번) |
| T1b | Ra 1e3, 32 × 32 (slow) | T1a와 같음; 뜨거운 벽 Nu가 1.118과 1e-2 안 | 변화 4.0e-15; u 3.9e-12, p 1.1e-11, T 6.5e-13, Nu 5.5e-13; Nu 1.1178(1.9e-4) |
| T1b | Ra 1e5, 32 × 32 (slow) | T1a와 같음; 4.522와 5e-3 안 | 변화 1.4e-15; u 3.7e-12, p 3.4e-12, T 3.0e-12, Nu 3.4e-13; Nu 4.5214(1.4e-4) |
| T1b | Ra 1e6, 32 × 32, dt 0.005, 1000단계 (slow) | T1a와 같음; 8.825와 5e-3 안 | 변화 7.8e-16; u, p, T 1.0e-14, Nu 5.1e-15; Nu 8.8217(3.7e-4) |
| T1b | Ra 1e4, 32 × 32, SUPG (slow) | T1a와 같음 | 변화 1.0e-15; u 3.2e-11, p 8.4e-11, T 9.4e-12, Nu 5.2e-12 |
| T1c | 이중 유리(공기층 둘과 유리판), Ra 1e4, 정지 상태에서 (slow) | 정상 부분 해에 대해 T1a와 같음; 단계마다 공기층마다 압력 평균 ≤ 그 범위의 1e-12 | 변화 1.0e-15; u 1.2e-10, p 6.3e-11, T 1.8e-11; 가장 큰 공기층 압력 평균 4.4e-17 |
| T2 | 정상 Ra 1e4 해를 `initial=`로, 0.01씩 10단계, `newton_tolerance` 1e-13 | 1e-9 안에 머묾(u, T) | u 3.5e-11, T 1.1e-11 |
| T3a | 정사각 Ra 1e5, 16 × 16, none, 정지 상태와 T = 1 − x에서 0.02까지, dt = T/16 … T/128 (slow, 아래 참고) | 자기 세분 차이(u, p, T의 L2)의 마지막 쌍의 차수 ≥ 1.8 | u 1.97, 2.06; p 2.13, 2.03; T 1.88, 1.91 |
| T3b(i) | 공간에서 정확한 필드(u = a(t)(x² + y, −2xy − x), p = b(t)(x − y), T = c(t)(x² + xy) + 1/2; a, b, c는 t의 1차), 4 × 4, rho 2, rho_c 3; y < 1/4 고체층이 있는 경우(rho_c 1.5)도; none과 SUPG; 0.1씩 6단계, `newton_tolerance` 1e-13 | 모든 수준이 정확한 값과 1e-9 안 | 네 경우 모두 u ≤ 8.2e-16, p ≤ 2.3e-13, T ≤ 4.2e-16 |
| T3b(ii) | 같은 문제에 a = sin 2πt, b = cos 2πt, c = 1 + sin 2πt, dt = 1/8 … 1/64로 t = 1까지 | 마지막 쌍의 L2 차수 ≥ 1.8 | 유체: u 1.95, p 1.99, T 1.85; 고체층: u 1.97, p 1.99, T 1.83(SUPG도 두 자리까지 같음) |
| T4 | (a) 단계마다 열 수지, (b) 합한(망원) 수지, (c) 독립적으로 계산한 1/2 int rho \|u\|²에 대한 운동 에너지 | (a), (b) ≤ 1e-10; (c) ≤ 1e-12 | T1a: (a) 7.5e-15, (b) ≤ 1e-15, (c) 4.5e-16; T3b(i): (a) ≤ 4.3e-15, (b) ≤ 7.3e-16 |
| T5 | T3a의 BDF2 한 단계: 단계 Jacobian 대 중심 차분(none); 정지 상태의 Ra 1e5 첫 단계 Newton, dt 1e-3 | 상대 차이 ≤ 1e-6; 마지막 세 잔차의 차수 ≥ 1.8 | 1.3e-13; 잔차 1.0, 1.1e-3, 3.4e-7, 2.5e-14(그 뒤 반올림 바닥의 1.9e-16), 차수 2.03 |
| T6 | 시간에 따른 체적력과 beta = 0, 고체층, 8 × 8, 10단계: 유체 부분 메시의 `solve_transient_navier_stokes`에 대해 | u, p가 1e-8 상대 안 | u 1.7e-15, p 5.2e-16 |
| T7 | T3a 문제(dt T/16) 20단계 대 10단계와 그 결과에서 이어 간 10단계 | 모든 필드와 계열이 1e-12 상대 안 | 0(비트 단위로 같음) |
| T8 | scikit-fem 12.0.2, 같은 이산화, 이 엔진이 계산하기 전에 작성·저장: 공동 Ra 1e4, 16 × 16, 정지 상태, dt 0.01, 20단계 | 10번째와 20번째 단계의 u, p(평균 제거), T가 범위의 1e-9 안 | 10번째 ≤ 1.9e-14, 20번째 ≤ 8.8e-13 |
| T9–T12 | 8:1 공동(아래) | 아래 참고 | 실행 안 함(연구 참고) |
| T13 | 비용 | 기본 모음에 더한 시간 합계 ≤ 60 s, 기본 시험마다 ≤ 30 s, 그보다 긴 것은 `slow` | T7과 주입 (h)를 slow로 옮긴 뒤 이 문서의 기본 시험과 T8을 합쳐 pytest 벽시계 시간 41–50 s, 함께 쓰는 기계에서 두 번 잼(그 둘을 넣으면 같은 부하에서 52–61 s여서 옮김: 측정 뒤에 정한 배치; 그 전에는 47 s, 함께 쓰는 기계에서 두 번 잼(켈빈 수준, 열 수지, 도약, 입력 검사 시험을 더하기 전의 같은 시험은 같은 때 거기서 31 s, 조용한 기계에서 33 s; T1a가 기본 모음에 있을 때는 54–62 s); slow: T7과 주입 (h) 12 s, 도약의 차수 8 s, T1a와 그 위의 T4 27 s, T1b 2.8(Ra 1e3), 2.6(1e5), 10.3(1e6), 3.7분(SUPG), T1c 18 s, T3a 40–52 s, 주입 (k) 18 s |

T3a는 약 40 s(풀이 넷, 240단계)로 기본 시험이 쓸 수 있는 30 s(T13)를 넘으므로 `slow`입니다(측정 뒤에 정한 배치;
등록은 기본으로 적었습니다). 차수는 등록대로 잽니다.

T1a와 T1a 위의 T4도 같은 이유로 `slow`입니다(측정 뒤에 정한 배치): T1a의 풀이는 23–28 s이고, 이를 넣으면 기본 시험이
T13의 60 s에 대해 54–62 s였습니다. T4는 T3b(i)에서 기본 모음에 남고, T2가 그곳에서 고정점을 확인합니다. 둘 다 main에서
등록대로, 같은 문턱으로 실행합니다.

T5의 차수는 1e-15보다 큰 잔차로 잽니다. 허용치를 1e-14로 두면 단계의 마지막 잔차가 반올림 바닥에 있어 그 비가 아무것도
말하지 않습니다.

**결함 주입**(각각 적은 확인이 잡아야 함):

| 주입 | 잡는 확인 | 측정 |
|---|---|---|
| (a) 에너지 행에서 rho_c dT/dt를 뺌 | T3b(i), T4a | T 5.7e-2; T4a 1.0 |
| (b) 속도 질량을 가중하지 않거나 rho 대신 rho_c | T3b(i) | u 4.8e-3; 4.2e-3 |
| (c) 모든 단계에서 후진 Euler | T3b(ii)(T3a는 slow라 함께 돌리지 않음) | 차수 1.09, 1.32, 0.97 |
| (d) T^n의 부력(명시적 연성) | T3b(i) | 3.3e-2 |
| (e) D_t T가 없는 SUPG 강한 잔차 | SUPG의 T3b(i) | T 1.9e-4 |
| (f) 온도 Jacobian 블록에 질량 항이 없음 | T5 | 첫 단계에서 Newton이 더는 수렴하지 않음(잔차 1.0, 8.5e-2, 0.12, …) |
| (g) 경계값을 t^n에서 계산 | T3b(i) | T 4.8e-2 |
| (h) 한 수준에서 다시 시작(다시 후진 Euler) | T7 | 2.6e-2 |
| (i) 고체의 rho_c를 무시 | 고체층이 있는 T3b(i) | T 5.4e-3 |
| (j) 질량 항이 없는 반력 | T3b(i)의 T4a(정지 상태에서 시작한 공동은 점대칭이라 알짜 열을 저장하지 않음) | 0.56 |
| (k) 두 공기층에 압력 기준(평균 0) 하나 | T1c (slow) | 공기층의 압력 평균이 그 범위의 0.38 |
| (l) 비대칭 구적이나 자유도 순서 | T11 | 실행 안 함(연구) |

### 8:1 공동(T9–T12): 연구

Christon, Gresho, Sutton(2002), Int. J. Numer. Meth. Fluids 40, 953–980(Xin과 Le Quéré의 벤치마크 해, 그 Table III
No. 31): W = 1, H = 8, 점착, 옆벽 θ = ±1/2, 단열된 위아래, Pr 0.71, Ra 3.4e5; 엔진 단위로 rho = rho_c = 1,
beta = 1e-3, |g| = 1e3, mu = (Pr/Ra)^(1/2), k = (Ra Pr)^(−1/2). 메시는 x = (W/2)(1 + tanh(γ(2ξ − 1))/tanh γ),
γ = 1.5로(H 방향도 같게) 등급을 준 `rectangle_mesh(1, 8, n, 4n)`이며 모서리를 나눕니다. 판정 메시는 등급 32 × 128,
그 아래 수준은 등급 24 × 96이고, 균일 48 × 192는 시간 안에 들면 보고합니다. 등급 24 × 96에서 정지 상태부터
dt = τ_ref/100(τ_ref = 3.41150)으로 예열하고, 각 수준은 더 성긴 상태를 자기 자유도에서 계산해(`fields_at`) 시작하여
τ_ref/200으로 정상 주기에 이를 때까지(연속한 세 주기의 길이가 1e-5, 진폭이 1e-4 안에서 같음) 돌린 뒤 세 주기를
잽니다. Table III No. 31에 대한 기준: 주기 ≤ 1e-3, 평균 Nu ≤ 1e-3, 평균 u1 ≤ 5e-3, 평균 θ1 ≤ 2e-3, u1, θ1, Nu의
최고–최저 진폭 ≤ 3e-2(T9); τ/50, /100, /200에서 주기 차이의 차수 ≥ 1.8(T10); 잰 주기 동안 비대칭 θ1 + θ2 ≤ 1e-6과
Nu_hot = Nu_cold가 1e-6 안(T11); 수준마다 v1, ΔP14, û 보고(T12).

구동 스크립트는 `tests/galerkin/transient_buoyant_study.py`이며 `OPENPHYSICS_BUOYANT_TRANSIENT_GATES=1`일 때만
돌아갑니다(단계 `spinup`, `level --n N`, `dt --per-period M`, `timing`, `report`). 마지막 두 수준에서 BDF2를 이어 가는
묶음 단위로 진행하고, 적어도 25분마다 재시작 파일(마지막 두 수준, 단계 번호, 시각, 계열을 담은 `.npz`, 임시 이름으로
쓴 뒤 이름을 바꿈)을 쓰며, 시작할 때 그 파일에서 이어 갑니다.

**상태: 연구는 아직 실행하지 않았습니다.** T9–T12는 등록했으며 아직 측정하지 않았습니다. 구동 스크립트를 등급
24 × 96에서 몇 단계만 돌렸습니다(여섯 단계 뒤 멈추고 재시작 파일에서 아홉 단계까지 이어 감: 비대칭은 반올림 수준
1e-16, 수지는 ≤ 1.5e-15에 머묾). 메시마다 한 단계, 스레드 하나:

| 메시 | 미지수 | 정지 상태의 첫 단계 | BDF2 한 단계 | 단계마다 Newton 풀이 |
|---|---|---|---|---|
| 등급 24 × 96 | 29,475 | 2.5 s | 3.5 s(여러 단계를 잇는 풀이 안에서 2.2 s) | 2 |
| 등급 32 × 128 | 52,603 | 6.8 s | 5.0 s | 2 |
| 균일 48 × 192 | 118,827 | 19.1 s | 17.6 s | 2 |

(계의 준비 포함; 셋을 통틀어 최대 상주 메모리 2.0 GB).

구동 스크립트는 T12의 ψ1, ω1, ω̂를 아직 계산하지 않으므로 보고하지 않습니다.

## 한계

- **균일한 시간 간격만.** 적응도 시간 오차 추정도 없습니다. 결과에서 이어 간 풀이는 그 시간 간격을 지킵니다.
- **시간 속 도약은 차수를 잃게 합니다.** 풀이 도중 불연속으로 바뀌는 지정값이나 하중이 있으면 BDF2는 그 뒤로 1차가
  됩니다: Ra 1e3 공동(4 × 4)의 뜨거운 벽을 t = 0.05 뒤에 1에서 1.5로 올리면, t = 0.1의 T 오차는 dt 0.01, 0.005,
  0.0025에서 2.5e-2, 1.06e-2, 4.9e-3입니다. 도약에서 다시 시작하면(0.05까지 푼 뒤, 그 마지막 수준에서
  `initial_temperature=result.temperature[-1]`, `initial_velocity=result.velocity[-1]`로 새 풀이를 시작: 후진 Euler 뒤
  BDF2) 7.9e-3, 1.9e-3, 4.6e-4입니다(차수 2.0, 2.1). 엔진은 주어진 시간 의존 입력에서 이런 도약을 찾습니다: 입력
  변화가 앞 단계의 4배를 넘는(또는 처음 바뀌는) 단계를 30번 이분하고, dt/2^30까지 그 단계 변화의 절반 이상이 남으면
  도약입니다. 그 시각과 이 권고를 경고로 알립니다. 꺾임(시작하거나 멈추는 경사)은 경고하지 않습니다. 한 수준에서 시작한
  풀이의 첫 단계에서 바뀌는 것은 경고하지 않습니다: 그 풀이가 거기서 시작하기 때문입니다.
- **단계마다 직접 분해로 하는 완전한 Newton 한 줄.** 비용은 대략 미지수^1.5–1.7로 자랍니다(8:1 계의 풀이 한 번:
  16 × 64에서 0.3 s, 24 × 96에서 1.1 s, 32 × 128에서 3.4 s, 48 × 192에서 14.5 s, 64 × 256에서 46 s). 고정
  Jacobian(chord) 선택지, 사영, 분할은 없습니다.
- **SUPG의 tau에 1/dt 항이 없습니다.** 판정용 8:1 풀이는 `stabilization="none"`을 씁니다.
- **층류이며 Boussinesq**이고, 정상 엔진의 다른 한계(열린 경계, 아래에서 데울 때의 정지 상태, 정지 상태의 가짜
  유동)도 그대로입니다.
- **초기 상태는 사영하지 않습니다.** 이산적으로 발산이 0이 아닌 초기 속도는 초기 압력층을 만들며, 수준 0의 지정값은
  주어진 그대로 씁니다.
- **필드는 `field_interval`단계마다**(와 마지막 두 수준에) 저장합니다. 계열은 모든 단계에 남깁니다.
- **시간에 따라 바뀌지 않는 입력:** 물성, `inward_heat_flux`, `convection`.
- **dt를 고르는 규칙**(주기당 N단계일 때 약한 진동의 BDF2 감쇠, 8:1 주기에서 시간 단위당, 그리고 주기 오차; 수정 1):

  | 주기당 단계 | 시간 단위당 감쇠 | 주기 오차 |
  |---|---|---|
  | 34 | 2.7e-3 | +1.1e-2 |
  | 50 | 8.8e-4 | +5.2e-3 |
  | 100 | 1.1e-4 | +1.3e-3 |
  | 200 | 1.4e-5 | +3.3e-4 |

  약하게 자라는 진동에는 주기당 적어도 100단계(그러면 감쇠가 성장률 1e-2의 2 % 아래), 진폭이 중요하면 200단계를
  쓰십시오.
