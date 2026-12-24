# 2D 저마하 부력 유동: 밀도가 변하는 기체의 자연 대류

[English](../../../../../packages/galerkin/low_mach_buoyant_flow.md) | **한국어**

[문서 홈](../../index.md)

`galerkin.low_mach_buoyant_flow.solve_low_mach_buoyant_flow`는 온도에 따라 밀도가 Boussinesq 모형이 허용하는
것보다 훨씬 크게 바뀌는 이상기체의 정상 자연 대류를 풉니다: 50 K 이상 차이 나는 벽 사이의 공기, 수백 켈빈 차이의
밀봉된 공간 같은 경우입니다. 밀도는 이상기체 rho = P/(R T)를 따르며, 열역학적 압력 P는 닫힌 유체 부분마다 균일하고
그 부분의 질량으로 정해집니다. 고체 영역은 [`galerkin.buoyant_flow`](buoyant_flow.md)처럼 열을 전도합니다.
Boussinesq 엔진은 beta · max|T − T_ref|가 0.1을 넘으면 경고(non-Boussinesq)하고, 기체라면 이 모듈을 가리킵니다. 문서
종류는 [`thermal.low_mach_buoyant2d`](../simcase/low_mach_buoyant_flow.md)입니다.

깊이 1 m당, 미터 단위의 한 정합 삼각형 메시에서, 닫힌 유체 부분 k마다:

    rho = P_k / (R T)                                                                   (상태 방정식)
    div(rho u) = 0                                                                      (질량)
    rho (u . grad) u - div tau + grad p = (rho - rho_ref) g + f,
        tau = mu(T) (grad u + grad u^T - (2/3)(div u) I),   rho_ref = P_k / (R T_ref)   (운동량)
    rho c_p u . grad T - div(k(T) grad T) = Q        (유체);    -div(k grad T) = Q     (고체)
    부분 k에 대한 rho dA의 적분 = m_k,   m_k = P_fill |Omega_k| / (R T_fill)          (부분의 질량)

유체 부분마다 경계 전체(벽, 움직이는 덮개, 유체–고체 경계면)에서 u = 0이고, 경계면을 가로질러 T는 연속입니다. p는
유체역학적 압력으로 부분마다 평균이 0이며, 전체 압력은 P_k + p + rho_ref g · x입니다(그 기울기는 rho g). Le Quéré 외(2005)의 저마하
형식입니다: 상태 방정식에서 유체역학적 압력을 뺍니다(그 상대 크기는 Ma²과 rho g H / P_k이며 둘 다 경고). 점성 소산,
체적 점성(Stokes 가정), dP_k/dt(정상 유동)도 뺍니다. 닫힌 부분에서 rho_ref는 p만 옮깁니다.

```python
import numpy as np
from galerkin.low_mach_buoyant_flow import solve_low_mach_buoyant_flow
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.property_laws import SutherlandLaw

grid = rectangle_mesh(0.022, 0.02, 22, 20)                # 20 mm of air and a 2 mm wall on its right
row, column = np.divmod(np.arange(22 * 20), 22)
a = row * 23 + column                                     # the corners of each cell: a, b below, d, c above
b, c, d = a + 1, a + 24, a + 23
out = (row < 10) == (column < 10)                         # diagonals that leave all four corners of the air
triangles = np.vstack([np.where(out, [a, b, c], [a, b, d]).T, np.where(out, [a, c, d], [b, c, d]).T])
wall = grid.nodes[triangles].mean(axis=1)[:, 0] > 0.02
mesh = Mesh(grid.nodes, triangles, grid.boundary, grid.boundary_edges, wall.astype(int), ("air", "wall"))

air_mu = SutherlandLaw(reference_value=1.716e-5, reference_temperature=273.15, sutherland_temperature=110.4,
                       temperature_range=(200.0, 1000.0))       # user input: galerkin holds no material data
result = solve_low_mach_buoyant_flow(
    mesh, fluid_regions="air",
    dynamic_viscosity=air_mu, prandtl_number=0.71,    # k(T) = mu(T) c_p / Pr
    thermal_conductivity={"wall": 1.0},               # the solid regions (prandtl_number gives the fluid's k)
    specific_heat_capacity=1004.5, specific_gas_constant=287.0,
    fill_absolute_pressure=101325.0, fill_temperature=293.15,   # sealed at this state: it fixes the mass
    reference_temperature=293.15, gravitational_acceleration=(0.0, -9.81),
    prescribed_velocity={"left": (0, 0), "bottom": (0, 0), "top": (0, 0)},     # the wall stops the air by itself
    prescribed_temperature={"left": 373.15, "right": 293.15},
    stabilization="none")
result.thermodynamic_pressure     # P_k per fluid part (Pa)
result.heat_rate_per_depth        # {tag: inward heat rate (W/m)}
```

## 입력

| 인자 | 뜻 |
|---|---|
| `fluid_regions` | 유체 영역 이름. 변으로 이어진 유체 부분마다 닫혀 있어야 함: 경계 전체에 `prescribed_velocity`(벽은 (0, 0), 덮개는 접선 방향). 유체–고체 경계면은 미끄럼 없음 |
| `dynamic_viscosity` | mu (Pa s): 상수, `galerkin.property_laws.SutherlandLaw`나 `TemperatureLaw`(또는 `galerkin.thermal.ThermalConductivityModel`), 혼자 또는 `{유체 영역: ...}` |
| `thermal_conductivity`, `prandtl_number` | 같은 형식의 k (W/(m K)), 혼자 또는 `{영역: ...}`; 또는 유체의 k(T) = mu(T) c_p / Pr을 주는 `prandtl_number` Pr > 0. 이때 `thermal_conductivity`는 고체 영역만 지정 |
| `specific_heat_capacity`, `specific_gas_constant` | c_p와 R (J/(kg K)), 상수(혼자 또는 유체 영역마다), c_p > R. gamma = c_p/(c_p − R)는 마하 수에만 쓰임 |
| `fill_absolute_pressure`, `fill_temperature` | 부분을 밀봉한 상태(Pa, K): 그 질량 m_k = P_fill \|Omega_k\| / (R T_fill). 스칼라는 환기되지 않은 모든 부분에, `{유체 영역: 값}`은 그 영역을 담은 부분에 적용 |
| `thermodynamic_pressure` | 환기된 부분에 주는 P_k (Pa) (`{유체 영역: 값}`, 또는 모든 부분에 스칼라): 그 질량 행은 빠지고 질량은 결과가 됨 |
| `reference_temperature` | rho_ref = P_k/(R T_ref)의 T_ref (K) |
| `gravitational_acceleration` | g (m/s², 2-벡터) |
| `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density`, `stabilization` | `element_order=2`인 `galerkin.conjugate_heat`와 같음. 온도는 0보다 큰 K. `"supg"`(기본) 또는 `"none"` |
| `body_force_density` | 유체에 더하는 힘(N/m³), `galerkin.buoyant_flow`와 같음 |
| `initial`, `continuation_steps`, `newton_iterations` | 같은 메시의 이전 결과에서 시작; 중력 단계의 최대 수(기본 8)와 단계마다 Newton 반복의 최대 수(기본 30) |

위의 공기 상수(1.716e-5 Pa s, 273.15 K, 110.4 K, 흔히 White의 *Viscous Fluid Flow*에 귀속)는 physmat의 NBS Circular
564 점성 표와 200–1000 K의 65점에서 6.6e-4까지 같으며, 이 범위에서 쓰십시오
([부력 유동, 온도 법칙](buoyant_flow.md#온도에-따른-점성과-열전도율)). physmat에 받아들인 공기 열전도율이 없으므로
공기의 열전도율로는 일정한 Prandtl 수를 권합니다.

## 이산화와 풀이

- 유체 부분마다의 부분 메시에서 Taylor–Hood P2/P1 속도와 압력, 전체 메시에서 P2 온도로 `galerkin.buoyant_flow`와
  같습니다. 세 꼭짓점이 모두 속도 지정 변 위에 있는 유체 삼각형은 거부합니다(나누십시오).
- 연속 방정식은 약형입니다: 모든 P1 q에 대해 −∫ rho u · grad q dA = 0(부분이 닫혀 있으므로 경계 항 없음). 에너지
  이류는 비보존형 rho c_p u · grad T입니다.
- mu(T), k(T), rho = P_k/(R T)는 P2 온도로 구적점마다(엔진의 6 × 6 Gauss–Duffy 규칙) 계산하며, 질량 적분
  ∫ P_k/(R T_h) dA도 같습니다.
- (u, p, T, P_k)에 대한 전체 Jacobian의 Newton 방법: 관성, 부력, 연속, 에너지 이류, 질량 행에 rho의 T 도함수(−rho/T)와
  P_k 도함수(rho/P_k), 점성 항의 mu'(T)(−(2/3) mu div u 부분 포함), 전도의 k'(T). P_k 미지수는 마지막에 둡니다.
  각각의 열과 질량 행은 그 부분에서 조밀합니다. 이를 테두리 계로 두고
  나머지와 함께 [부력 유동](buoyant_flow.md)처럼 분해합니다. 큰 계는 대각 피벗의 중첩 분할 순서로, 작은 계는 COLAMD 순서로 풉니다.
  `factor_fill`이 마지막 분해의 nnz(L + U)/nnz(J)를 줍니다. `stabilization="none"`이면 Jacobian이 정확하고,
  SUPG(강형 잔차에 rho c_p)에서는 tau를 늦춰 씁니다.
- 수렴은 `galerkin.buoyant_flow`의 정규화 잔차(부분과 행 묶음마다, 반올림 바닥 포함)와 m_k에 대한 질량 행으로,
  1e-10입니다. 시험 단계의 온도가 유체나 법칙 삼각형의 자유도나 구적점에서 법칙의 범위를 벗어나거나 0 K에 닿거나, P_k가
  0에 닿으면 단계를 최대 30번 반으로 줄입니다. 그 뒤에는 법칙(또는 이상기체)과 값을 밝힌 수렴 오류를 냅니다. Newton이
  허용 오차에 닿지 않으면 `galerkin.buoyant_flow`처럼 중력을 올립니다(g/2^(n−1), …, g). g → 0에서 문제는 k(T)와
  균일한 P_k의 전도입니다. g = 0이고 부분을 움직이는 다른 것이 없으면(체적력 없음, 지정 속도가 모두 0) 그 부분의 u와 p를
  단계마다 정확히 0으로 두므로 전도 상태가 수렴합니다(전에는 u에 남은 반올림, 약 1e-35 m/s 때문에 Newton이 허용 오차에
  닿지 못했음; `galerkin.buoyant_flow`도 같은 수정을 씀). 시작점은 지정 속도, p = 0, 연결 성분마다 지정 온도의 평균, P_k = P_fill입니다.

## 결과

`LowMachBuoyantFlowResult`는 `BuoyantFlowResult`의 필드(`velocity`, `pressure`, `temperature`, `fluid_parts`,
`relative_energy_balance`, `newton_residuals`, `continuation`, `rayleigh_number`, `peclet_number`, `warnings`,
`stopped_at_rounding`, `dynamic_viscosity`와 `thermal_conductivity` 범위)를 유지하고 다음을 더합니다:

- `thermodynamic_pressure`: 유체 부분마다 P_k (Pa); `mass`: 해에서 부분마다 ∫ rho dA (깊이 1 m당 kg);
  `fill_mass`: 지정한 m_k (환기된 부분은 None);
- `density`: 유체의 P2 자유도(속도의 것)에서 P_k/(R T);
- `mach_number`: 부분마다 가장 큰 |u|/sqrt(gamma R T); `hydrostatic_ratio`: 부분마다 rho_mean |g| H / P_k (H는 g
  방향 부분의 크기);
- `heat`: k와 rho c_p를 수렴한 상태에 고정한 연성 계의 열 행을 T에 대해 한 번 더 푼 것(`galerkin.conjugate_heat`의
  `ConjugateHeatResult`), `heat_rate_per_depth`: 그 일관된 반력을 지정 온도 태그마다 더한 것(W/m, 들어가는 쪽이 양,
  두 태그에 걸친 자유도는 앞의 태그로 셈). 벤치마크의 Nu = Q / (k(T_0) ΔT)는 뜨거운 벽 태그가 "left"이면
  `heat_rate_per_depth["left"] / (k(T_0) ΔT)`입니다. 열 유량은 `galerkin.conjugate_heat` 호출의 것이 아닙니다: 그
  풀이기는 영역마다 상수 rho_c를 받는데 여기서 rho c_p는 상수가 아닙니다.
- `factor_fill`.

`heat`의 엔탈피 항은 ∫ rho c_p u · grad T를 외부, 내부 도약, −∫ T div(rho c_p u)로 구적점에서 정확히 나눕니다:
rho c_p T = c_p P_k/R가 부분에서 상수이기 때문입니다. 마지막 항은 Taylor–Hood 결손입니다: 이산 연속 방정식은 P1 함수에
대해서만 성립하므로 `relative_energy_balance`는 0이 아닙니다(그 크기와 메시 차수는 검증에 있음). 그 크기는 [buoyant_flow](buoyant_flow.md)처럼 적어도 열 행의 eps · sum(|A| |T|) / 1e-3이라서, 한 온도의 공동을 반올림에 견주지 않습니다.

## 거부와 경고

- 풀기 전의 `ValueError`: 0 K 이하인 지정 온도(태그를 밝힘), 법칙을 쓰는 삼각형에서 그 법칙의 범위 밖인 지정
  온도(태그와 법칙을 밝힘), 속도 지정이 없는 변을 가진 유체 부분("open boundaries are not supported by the low-Mach
  solver yet", 부분을 밝힘), 어느 형식에서든 유체 변에서 법선 성분이 있는 지정 속도, 곧 유입구나 유출구(태그를 밝힘:
  약형 연속 방정식에 경계 항이 없어 관통 유동이 질량 유량 0으로 강제됨; 제자리에서 미끄러지는 덮개는 받음),
  `specific_gas_constant` ≤ 0, `specific_heat_capacity` ≤ `specific_gas_constant`,
  `prandtl_number` ≤ 0, `prandtl_number`와 유체 열전도율을 함께 줌, `thermodynamic_pressure`에 이름이 있으면서 채움
  자료도 있는 부분, 양이 아닌 압력, 채움 자료도 주어진 압력도 없는 부분, 자리와 다른 단위나 다른 물성의 표 법칙.
- `TypeError`: `mass_density`나 `isobaric_expansion_coefficient`(이상기체가 둘 다 정함), 그리고 서명에 없는 다른
  이름(`traction` 포함).
- `BuoyantFlowConvergenceError`(`galerkin.buoyant_flow`의 것): 전체 중력에서 1e-10에 닿는 경로가 없음, 법칙이 반복값을
  거부함(법칙의 `ValueError`가 `__cause__`), 30번 반으로 줄인 뒤에도 단계가 허용 상태 밖에 있음(법칙과 값을 밝힘).
- 경고: 부분의 가장 큰 마하 수가 0.1을 넘으면 "low-Mach assumption", rho g H / P_k가 1e-2를 넘으면 "hydrostatic
  compressibility", 부분에서 (T_max − T_min)/(T_max + T_min)가 0.6을 넘으면 "beyond the validated range"(풀되 거부하지
  않음), `galerkin.buoyant_flow`처럼 "turbulence likely"와 "at rest above onset"(nu와 alpha는 부분의 평균 온도와 밀도,
  beta = 1/T_mean에서), `relative_energy_balance`가 1e-3을 넘으면 "heat balance"(W-LOW-MACH-HEAT-BALANCE), 곧 유동에 비해
  너무 거친 메시(정지한 층, 정확한 u = 0, 4행과 8행에서: 가짜 속력 0.086과 0.026 m/s, P/P_fill 0.7911과 0.8944, 16행은
  0.9093), 부분의 채움 상태 또는 `reference_temperature`에서 주어진 압력의 P/(R T)가 0.01–100 kg/m³ 밖이면 "gas density"
  (W-LOW-MACH-GAS-DENSITY)(kPa나 bar의 압력, 잘못된 기체 상수, 액체), `galerkin.buoyant_flow`처럼 온도가 열원 없이
  지정·주변 온도의 범위를 그 1 % 넘게 벗어나면 "temperature outside its data"(얇은 층을 풀지 못함, 열 균형은 그래도
  맞을 수 있음). non-Boussinesq 경고는 없습니다.

## 검증

`tests/galerkin/test_low_mach_buoyant_flow.py`와 `tests/galerkin/test_crosscheck_skfem_low_mach_buoyant_flow.py`가
확인을 담고, `tests/galerkin/low_mach_buoyant_study.py`가 연구 묶음(V7)이며 `OPENPHYSICS_BUOYANT_LOW_MACH_GATES=1`일
때만 돕니다. 확인과 그 임계값은 코드보다 먼저 등록했습니다(2026-12-23). 벤치마크는 Le Quéré 외(2005, Part 1, ESAIM:
M2AN 39(3), 609–616)의 옆면 가열 정사각형입니다: 왼쪽 벽 T_h = T_0 (1 + ε), 오른쪽 T_c = T_0 (1 − ε), 위아래 단열,
모든 곳 미끄럼 없음; P_0 = 101325 Pa, T_0 = 600 K, R = 287 J/(kg K), c_p = 1004.5 J/(kg K) (γ 1.4), Pr = 0.71,
g = 9.81 m/s² 아래, ε = 0.6, (P_0, T_0)에서 밀봉; T1은 mu = mu* = 1.68e-5 Pa s, T2와 T3는 T* = 273 K, S = 110.5 K,
mu*의 Sutherland 법칙; k = mu c_p / Pr. L은 Ra = Pr g rho_0² (T_h − T_c) L³/(T_0 mu_0²)에서, mu_0 = mu*(T1) 또는
mu(T_0)(T2, T3). Nu = Q/(k(T_0) ΔT)는 벽마다 일관된 벽 반력에서. 참값(Part 1, Table 1, 약 1e-5까지): T1 Nu 8.85978,
P/P_0 0.856338; T2 8.6866, 0.924487; T3 16.2410, 0.92263. 메시는 모서리 삼각형을 나눈 균일 `rectangle_mesh` n × n.
"상대"는 |값/참값 − 1|. Linux, 단일 스레드, 2026-12-23 측정.

| 확인 | 사례 | 임계값 | 측정 |
|---|---|---|---|
| V2 | (a) 무작위 20 방향에서 중심 차분에 대한 J d, 행 묶음(운동량, 연속, 열, 질량)마다 P_k 열 포함, Ra 1e4의 T2, 8 × 8, none; (b) 마지막 세 Newton 잔차의 차수: Ra 1e4의 8 × 8과 16 × 16, 32 × 32에서 Ra 1e5의 T2(느림) | (a) 1e-6; (b) ≥ 1.8; SUPG는 보고 | (a) 6.2e-11, 1.2e-10, 1.7e-10, 1.0e-9; (b) 마지막 잔차 앞의 세 개로(사후, 주 참고) 1.70과 1.51, 등록했으나 미충족(마지막 세 개는 1.97과 2.25); 32 × 32: 1.47, 등록했으나 미충족; SUPG 0.87과 1.15; C564 표 법칙 2.01(보고) |
| V3 | 단위 정사각형의 제조해: T = 1.5 + 0.4 sin(πx) cos(πy/2), rho = P/(R T)로 rho u = curl ψ, P = 2, R 0.4, c_p 1.4, p = cos(πx) sin(πy); Sutherland mu (0.7, 1, 0.4)와 k (0.5, 1, 0.9); 질량은 ∫ P/(R T) dA에서; 유체만과 고체층 y < 1/4; h = 1/8, 1/16, 1/32, none과 SUPG | 마지막 쌍의 L2 차수: u, T ≥ 2.8; p ≥ 1.8; H1 ≥ 1.8; P_k ≥ 2.8 (기본: 1/8, 1/16에서 u, T ≥ 2.6, p ≥ 1.6) | u 3.00, T 3.00, p 2.01, H1 1.99–2.00, P_k 4.08 (고체층 4.48; SUPG 4.09, 4.52); 기본 쌍 u 3.02, T 2.99, p 2.04 |
| V4b | 300 K에서 Ra 1e5, ε 0.2, 32 × 32, none: physmat의 C564 공기 표의 mu(`TemperatureLaw.from_table`), Pr 0.71의 k, 공기 Sutherland 법칙과 비교 | 단계마다 30번 안에 수렴(1e-10)하고 Sutherland 실행보다 이어 풀기가 많지 않음; 평균 Nu 2e-3 안 | 둘 다 전체 중력에서 11번(마지막 잔차 1.2e-5, 1.4e-8, 9.8e-15); Nu 4.51513 대 4.51603 (−1.98e-4) |
| V5 | 작은 ε, Ra 1e4, 16 × 16, none: ε 0.02, 0.01, 0.005의 Sutherland를 같은 메시에서 rho_0, mu(T_0), k(T_0), beta = 1/T_0, T_ref = T_0의 `galerkin.buoyant_flow`와 비교 | (a) 장의 차이(u는 alpha_0/L, T는 ΔT로): ε에 대한 차수 0.9–1.1; (b) 평균 Nu와 P_k/P_fill − 1의 벗어남: 차수 1.8–2.2 | (a) 0.999, 0.990; (b) P_k 2.000, 2.000; Nu −0.78, −0.15, 등록했으나 미충족(주 참고); 상수 물성 대 상수 법칙(보고): 차수 0.987 |
| V6 | T1과 T2, Ra 1e6, 1/16, 1/32, 1/64(느림) | 1/64에서: Nu(뜨거운 쪽과 찬 쪽)가 참값의 5e-4 안; P_k/P_0가 5e-5 안; Nu의 연속 차이가 줄어듦(비 ≥ 2) | 아래 표. T1: Nu 충족(−1.23e-4, −7.9e-5), P/P_0 +7.9e-5, 등록했으나 미충족; T2: Nu −1.03e-3과 −7.4e-4, P/P_0 +6.6e-4, 등록했으나 미충족; 비 13.7, 18.6 (T1)과 4.15, 4.18 (T2), 충족 |
| V6, 등급 메시(사후) | T1과 T2, Ra 1e6, 모든 벽 쪽으로 등급을 둔 32 × 32, x = (L/2)(1 + tanh(2 (2ξ − 1))/tanh 2), y도 같음(느림) | 사후에 적용한 V6의 임계값 | T1 Nu −4.00e-5, −1.88e-5, P/P_0 +3.28e-6; T2 Nu −9.75e-5, −1.32e-5, P/P_0 +3.74e-5: 그 안, 각각 약 35 s와 0.45 GB (γ 1.5가 T2 −3.25e-4, −1.78e-4, +1.76e-4를 준 뒤 γ 2를 고름) |
| V7 | T3, Ra 1e7, 1/32, 1/64, 1/128(연구 묶음) | 1/128에서: Nu 1e-3 안, P_k/P_0 5e-5 안; 비 ≥ 2 | 판정하지 않음: 1/32과 1/64는 실행, 1/128은 실행하지 않음(주 참고) |
| V8 | T2의 자료로 Ra 1e3, 1e4, 1e5, 1/16, 1/32, 1/64(느림) | 뜨거운 쪽과 찬 쪽 Nu가 그 실행의 수지 안에서 같음; 비 ≥ 2. 보고: Nu, P/P_0, 극값, 외삽값 | 충족: 비 13.8과 13.0 (1e3), 10.5와 9.6 (1e4), 8.8과 6.7 (1e5); 주 참고 |
| V9 | (a) V3, V5, V6, V12 실행의 질량; (b) y = c 아래에서 1인 P1 함수 q_c의 띠 유량 ∫ rho u · grad q_c (c = L/4, L/2, 3L/4), V3, V5, V6에서 | (a) 상대 1e-12; (b) ∫ rho \|u · grad q_c\|의 1e-10 안 | (a) ≤ 8.0e-13; (b) 출력한 곳(V3, V6)에서 ≤ 1.5e-15, V5에서 1e-10 안 |
| V10 | 모든 실행 | 열 유량 항등식 ≤ 1e-10; V6의 1/64에서 상대 에너지 수지 ≤ 1e-3; 뜨거운 쪽과 찬 쪽이 수지 안 | 항등식 ≤ 1.6e-11; 수지는 1/64에서 4.47e-5 (T1)와 2.88e-4 (T2), 1/32에서 9.9e-4와 4.8e-3, 1/16에서 1.0e-2와 2.4e-2; 그 안에서 뜨거운 쪽 = 찬 쪽 |
| V11 | T2, Ra 1e4, 16 × 16: (a) mu* × c와 L × c^(2/3), c = 0.1, 10; (b) P_0과 P_fill × c와 L × c^(−2/3); (c) 모든 온도 × c와 R, c_p / c, c = 2, 1/2 | Nu, P_k/P_fill, alpha_0/L, T/T_0, L로 잰 장이 1e-9까지 같음 | (a) 2.9e-15, 3.9e-15; (b) 1.1e-14, 1.9e-15; (c) 0, 0 |
| V12 | scikit-fem 12.0.2, 같은 이산화(Taylor–Hood, P2 T, 같은 규칙의 구적점에서 mu, k, rho, 질량 행이 있는 테두리 P_k, 안정화 없음, 전체 Newton), 이 엔진이 사례를 계산하기 전에 쓰고 저장: Ra 1e4의 T2, 16 × 16; V3의 고체층 사례, 8 × 8 | u, p (평균 0), T: max\|차이\| / 범위 ≤ 1e-9; P_k 상대 ≤ 1e-11 | T2: u 1.5e-15, p 2.1e-15, T 4.4e-15, P_k 1.2e-15; 고체층: 6.8e-16, 3.8e-15, 2.2e-15, 2.2e-16 |
| V13 | [위 목록](#거부와-경고)의 거부와 경고: 1 cm 공동 위 최대 50 m/s의 덮개(mu 1 Pa s), 100 m 공기 기둥(rho g H / P 1.17e-2), ε 0.7, Rayleigh 추정 2e8의 안정 성층 | 목록대로 오류나 경고; V6에서는 경고 없음 | 요구대로; V6의 1/64와 ε 0.6에서 경고 없음; 사후: V13 뒤에 더한 열 수지 경고가 수지가 1e-3을 넘는 V6의 1/16과 T2의 1/32에서 남 |
| V14 | 보고: Ra 1e5와 1e6, 1/32에서 ε 0.083, 0.2, 0.33, 0.6(느림) | 없음 | 주의 표, [부력 유동](buoyant_flow.md#온도에-따른-물성)의 Boussinesq 열과 함께 |
| V15 | 비용 | 기본 추가 ≤ 60 s, 각각 ≤ 30 s; 더 긴 시험은 slow; 연구 ≤ 6 h, 합 15 GB | 45개 시험 단독 37 s (가장 긴 것 5.4 s, V5); 느린 시험 19개 약 1800 s, 등급 V6 72 s 포함 (V6 T2 453 s, T1 362 s, Ra 1e5의 V8 278 s, V6 주입 203 s, V14 229 s, V16 95 s) |
| V16 | Ra 1e6의 T1, 1/32, 환기: (a) 질량 제약 실행의 P_k를 지정; (b) P_k = 0.856338 P_0 (느림) | (a) u, p, T가 질량 제약 실행과 범위의 1e-10 안, 돌려준 질량이 m_k의 1e-12 안; (b) 같은 것이 2e-5 안 | (a) 3.1e-15, 질량 8.9e-16; (b) 장 9.5e-4, 질량 1.29e-3, 등록했으나 미충족(주 참고) |
| 주입 | (a) 지수 3/2 → 1/2; (b) S를 °C로; (c) k를 k(T_ref)에 고정; (d) Jacobian에서 dmu/dT 뺌; (e) dk/dT 뺌; (f) Jacobian의 연속, 관성, 에너지 행에서 drho/dT 뺌; (g) P_k를 P_fill에 고정; (h) div(rho u) = 0 대신 div u = 0; (i) −(2/3) mu div u 항 뺌; (l) rho_ref = rho_0; (m) Nu를 k(T_wall)로; (n) 에너지 이류에 rho_0; (o) Boussinesq 부력; (p) 닫힌 두 부분에 P_k 하나; (q) 표 법칙의 도함수 0 | 각각 그 확인이 잡음; (l)은 잡히지 않을 것으로 예상 | (a) V3 (차수 0), V6 T2 (Nu +2.2e-2); (b) V11c (1.0e-1; c = 1/2에서 법칙이 거부됨)와 V6 (+4.7e-2); (c) V3 (T 차수 0), V6 (+4.0e-2); (d) V2a (5.2e-2), V2b (0.90); (e) V2a (2.5e-2), V2b (1.04); (f) V2a (1.1), V2b (0.95); (g) V9a (8.5e-2), V6 T1 (P/P_0 +1.7e-1); (h) V3 (u 0.01), V9b (6.9e-6); (i) V3 (p 0.74); (l) 잡히지 않음: u, T, P_k ≤ 3.6e-15, p 0.13; (m) V6 (뜨거운 쪽 −2.6e-1, 찬 쪽 +9.5e-1); (n) V3 (T 0.78), V6 (+1.3e-2); (o) V3 (u 0.75), V6 T1 (−1.6e-2); (p) 두 간극 유리창에서 V9a (2.3e-1, 3.8e-1); (q) 표 법칙의 V2b (1.04 대 2.01), V4b의 수렴으로는 아님 |

메시마다의 V6 (Nu, P/P_0와 참값에 대한 상대 차이; Richardson 값은 사례마다 관측한 비를 쓰며 보고만 함):

| 사례 | 메시 | Nu 뜨거운 쪽 | Nu 찬 쪽 | P/P_0 | 수지 |
|---|---|---|---|---|---|
| T1 | 1/16 | 8.631923 (−2.57e-2) | 8.721349 (−1.56e-2) | 0.8638752 (+8.8e-3) | 1.03e-2 |
| T1 | 1/32 | 8.843283 (−1.86e-3) | 8.852066 (−8.71e-4) | 0.8574457 (+1.29e-3) | 9.93e-4 |
| T1 | 1/64 | 8.858689 (−1.23e-4) | 8.859085 (−7.85e-5) | 0.8564055 (+7.88e-5) | 4.47e-5 |
| T1 | Richardson | 8.859900 | 8.859483 | 0.8562047 | |
| T2 | 1/16 | 8.285847 (−4.61e-2) | 8.486750 (−2.30e-2) | 0.9437663 (+2.09e-2) | 2.40e-2 |
| T2 | 1/32 | 8.601534 (−9.79e-3) | 8.642837 (−5.04e-3) | 0.9299064 (+5.86e-3) | 4.79e-3 |
| T2 | 1/64 | 8.677667 (−1.03e-3) | 8.680168 (−7.40e-4) | 0.9250989 (+6.62e-4) | 2.88e-4 |
| T2 | Richardson | 8.701863 | 8.691903 | 0.9225457 | |

1/64에서 Part 2(Paillère 외 2005, Table 1과 2)의 Vierendeels 열과 비교(보고): T1 Nu(y = 0.5) 뜨거운 쪽 7.8163
(−3.9e-4), 찬 쪽 8.7837 (−1.4e-3), Numax 19.6308 (+1.8e-3)과 16.3446 (−1.1e-3), Numin 1.0723 (−1.1e-3)과 0.8532
(−2.3e-3); T2 Nu(y = 0.5) 7.4497 (−1.3e-3)과 8.7057 (+7.9e-3), Numax 20.2718 (+6.8e-5)과 15.5130 (−4.1e-4), Numin
1.0644 (−2.1e-3)과 0.7604 (+3.8e-3). 국소 Nu는 벽 자유도마다의 반력을 그 몫의 벽 길이(변마다 1/6, 2/3, 1/6)로 나눈
것입니다. 중앙선 위 가장 큰 속력, alpha_0/L로(참값을 찾지 못함): T1 x = L/2 위 u 89.767 (y = 0.852 L), y = L/2 위
v 253.336 (x = 0.047 L); T2 84.570 (0.852 L)과 227.078 (0.055 L). 공동의 질량은 모든 메시에서 ≤ 8.0e-13으로
지켜집니다. 1/64의 분해 채움은 6.9 (T1)이며, 1/64 실행은 이어 풀기를 포함해 1.5–2분과 0.8 GB가
듭니다(COLAMD 순서로는 19.6, 4–6분, 2.1–2.4 GB).

주:

- **V6, 등록했으나 미충족.** 1/64에서 T1의 P/P_0는 참값에서 7.9e-5 떨어져 있고(5e-5) Nu는 1.3e-4 안입니다. T2의 Nu는
  참값에서 1.03e-3(뜨거운 쪽)과 7.4e-4(찬 쪽), P/P_0는 6.6e-4 떨어져 있습니다. 연속 차이는 T1에서 13.7에서 18.6배로
  줄지만 T2에서는 약 4배로만 줄어, 이 균일 메시의 T2는 점근 범위에 있지 않습니다: 두 벽의 Richardson 값(8.7019와
  8.6919)이 1e-3 다르고, 찬 벽의 가장 작은 국소 Nu는 1/16에서 0.238로 0.7575와 대비됩니다. 240 K의 찬 층이 가장
  얇습니다(nu가 600 K보다 약 5배 작음). P는 임계값이 가정한 훨씬 작은 오차가 아닙니다: 1/T의 평균을 따르며 그 오차는
  메시마다 에너지 수지와 같은 크기입니다(T2: 2.1e-2, 5.9e-3, 6.6e-4 대 수지 2.4e-2, 4.8e-3, 2.9e-4). 이산화는 등록한
  그대로이므로(V12가 따로 쓴 조립과 4e-15까지 같고, V3가 요소 차수로 수렴함) 모자란 것은 해상도입니다: 균일 1/64
  사다리가 닿지 않는 더 촘촘하거나 등급을 둔 메시입니다.
- **V5, 등록했으나 미충족.** Boussinesq 엔진에 대한 평균 Nu의 벗어남이 ε²로 줄지 않습니다: ε 0.02, 0.01, 0.005에서
  1.25e-5, 2.14e-5, 2.38e-5 (차수 −0.78, −0.15). 장(차수 0.99)과 P_k (2.000)는 줄어듭니다. 사후: −(2/3) mu div u div v
  항이 이산 Taylor–Hood 속도에 작용하는데 그 발산은 P1 함수에 대해서만 0이므로, 한 메시에서 ε → 0 극한이 Boussinesq
  엔진의 이산 계가 아닙니다. 그 항을 빼면(진단이며 모형이 아님) 벗어남은 1.24e-5, 3.48e-6, 1.05e-6입니다. 등록한
  "같은 메시가 이산화 오차를 지운다"는 이 항에는 성립하지 않으며, 2.4e-5의 차이는 이산화의 크기입니다. 가장 작은
  ε 0.005에서 두 메시로 사후 측정: 벗어남은 1/16의 2.38e-5에서 1/32의 1.45e-6으로 줄어 h에 대한 관측 차수가 4.0이며,
  ε로는 줄지 않습니다(ε에 대해 차수 0): 모형의 벗어남이 아니라 이산화의 바닥입니다. 그 항을 빼면 1.05e-6과
  6.9e-7입니다. 1/32에서 ε 사다리는 8.58e-6, 5.6e-7, 1.45e-6으로 단조롭지 않습니다: 거기서도 바닥이 가장 작은 ε의
  ε² 벗어남과 같은 크기이며 부호가 반대입니다. V5를 닫으려면 바닥이 ε² 벗어남보다 충분히 아래여야 합니다: 이 ε에서
  1/32보다 촘촘한 메시, 또는 더 큰 ε.
- **32 × 32의 V2b, 등록했으나 미충족.** 마지막 세 잔차 4.2e-6, 3.2e-10, 2.7e-16이 1.47을 줍니다: 마지막 것은 행의
  반올림 수준이며, 3.2e-10에서의 2차 단계라면 그보다 아래로 갔을 것입니다. 그 앞의 세 개는 1.70을 줍니다. Jacobian은
  V2a의 1e-9까지 정확합니다. 사후: 기본 8 × 8과 16 × 16 확인은 마지막 잔차(2.2e-16, 2.6e-16)가 반올림 수준이라 BLAS
  커널에 따라 움직이므로 그 앞의 세 개를 씁니다: 4.5e-3, 2.8e-5, 5.2e-9가 1.70, 3.1e-3, 1.9e-5, 8.5e-9가 1.51을 주어 1.8
  아래이므로 거기서도 V2b는 미충족입니다. Newton은 마지막 단계에서야 2차 구간에 들어가며, 마지막 세 개는 1.97과 2.25를
  줍니다.
- **V16 (b), 등록했으나 미충족.** P_k = 0.856338 P_0이면 장은 범위의 9.5e-4, 질량은 1.29e-3만큼 질량 제약 1/32
  실행에서 움직입니다. 임계값은 그 실행의 P가 참값에서 V6의 5e-5 띠 안에 있다고 가정했으나 1.29e-3 떨어져
  있으므로(0.8574457), 지정한 참값 압력은 그만큼 다른 상태입니다. (a)는 두 형식이 같은 이산 계임을 보입니다: 3.1e-15와
  질량 8.9e-16.
- **V7, 판정 불가.** 1/32과 1/64는 돌렸고, 임계값이 판정하는 메시인 1/128은 돌리지 않았습니다. 1/64 실행은 미지수 약
  54,000에서 최대 3.95 GB였고, 1/32 (0.60 GB)에서의 증가로 보면 1/128은 여기서 연구 과정 하나가 쓸 수 있는 8 GB를 크게
  넘으므로 판정을 내리지 않습니다. 측정(참값에 대한 상대): 1/32 Nu 뜨거운 쪽 15.61499 (−3.85e-2), 찬 쪽 15.99291
  (−1.53e-2), P/P_0 0.9407646 (+1.97e-2), 119 s; 1/64 Nu 16.12347 (−7.24e-3)과 16.18859 (−3.23e-3), P/P_0 0.9271295
  (+4.88e-3), 수지 4.0e-3, 1216 s, 분해 채움 29.0; 질량은 6.2e-14까지 지켜짐. 1/64에서 Part 2의 Vierendeels 열과 비교
  (보고): Nu(y = 0.5) 13.100 (−6.7e-3)과 15.745 (+1.5e-2), Numax 45.783 (−1.3e-2)과 34.214 (−1.7e-3), Numin 1.441
  (−8.8e-3)과 1.131 (+3.8e-2); x = L/2 위 가장 큰 u는 y = 0.828 L에서 167.006 alpha_0/L, y = L/2 위 가장 큰 v는
  x = 0.031 L에서 720.716. 경로는 1/64에서 풀이기의 이어 풀기만으로는 g/4와 g/2 사이에서 멈춘 뒤(시험 온도가 법칙의
  범위를 벗어남) 고른 것입니다: g/4까지 12 중력 단계, 그 뒤 직전 해에서 풀 때마다 g × √2 (사후). 메모리는 대부분
  36개 구적점에서의 조립이며 분해가 아닙니다(따로 재지 않은 추정). 1/128 실행에는 메모리가 더 큰 기계나 삼각형 묶음별
  조립이 필요합니다.
- **사후 선택.** V3의 채움 압력 P_fill = T_fill P ∫(1/T) dA/\|Omega_f\|는 닫힌 형식의 sympy가 아니라 64 × 64
  Gauss–Legendre 규칙으로 적분합니다(반올림까지 수렴). 주입 (b)는 c = 1/2에서 크기를 바꾼 Sutherland 법칙을 음으로
  만들며, 그 거부를 잡은 것으로 칩니다. 주입 (q)는 8 × 8의 표 법칙 V2b로 판정합니다(Boussinesq 수준의 형식). V4b의
  수렴은 그것을 보지 못합니다(13번). 주입 (j)와 (k)는 Boussinesq 수준의 확인이며 여기서 되풀이하지 않았습니다.
- **V8, 보고.** 1/64에서(괄호는 외삽): Ra 1e3 Nu 1.107740 (1.107741), P/P_0 0.9380468 (0.9380465); Ra 1e4 2.217923
  (2.217963), 0.9146341 (0.9146286); Ra 1e5 4.479470 (4.480221), 0.9220278 (0.9219452). 1/64의 가장 큰 속력,
  alpha_0/L로: u 3.905, 17.034, 45.961과 v 4.339, 20.638, 73.524.
- **V14, 보고.** Boussinesq 쪽 V14 표의 저마하 열(1/32, Sutherland; 평균 Nu 뜨거운 쪽과 찬 쪽, P/P_0, alpha_0/L로 잰
  가장 큰 u와 v와 L로 잰 그 위치, 두 벽에서 가장 큰 국소 Nu):

  | Ra | ε | Nu 뜨거운 쪽 | Nu 찬 쪽 | P/P_0 | 최대 u | 최대 v | 최대 국소 Nu |
  |---|---|---|---|---|---|---|---|
  | 1e5 | 0.083 | 4.52083 | 4.52089 | 0.998583 | 43.960, (0.312, 0.875) | 68.758, (0.062, 0.469) | 7.843 |
  | 1e5 | 0.2 | 4.51807 | 4.51824 | 0.991740 | 44.395, (0.328, 0.875) | 69.556, (0.078, 0.484) | 8.008 |
  | 1e5 | 0.33 | 4.51151 | 4.51184 | 0.977317 | 44.760, (0.344, 0.859) | 70.798, (0.078, 0.453) | 8.202 |
  | 1e5 | 0.6 | 4.47365 | 4.47509 | 0.922644 | 45.911, (0.391, 0.844) | 73.425, (0.078, 0.391) | 8.638 |
  | 1e6 | 0.083 | 8.81782 | 8.82016 | 0.998657 | 128.936, (0.812, 0.062) | 218.330, (0.031, 0.422) | 17.841 |
  | 1e6 | 0.2 | 8.80162 | 8.80760 | 0.992181 | 129.371, (0.844, 0.047) | 221.414, (0.047, 0.484) | 18.313 |
  | 1e6 | 0.33 | 8.76703 | 8.77843 | 0.978632 | 131.448, (0.844, 0.047) | 226.295, (0.047, 0.453) | 18.858 |
  | 1e6 | 0.6 | 8.60153 | 8.64284 | 0.929906 | 140.015, (0.875, 0.031) | 236.323, (0.047, 0.375) | 19.988 |

  속력은 크기입니다. 가변 밀도가 Boussinesq 장의 점대칭을 깨므로 위치가 그 표와 다릅니다. ε 0.083 (300 K에서
  ΔT 50 K), Ra 1e6에서 저마하 평균 Nu(8.8178)는 Sutherland 법칙의 Boussinesq 엔진(8.81663)보다 1.3e-4 높고 상수 물성
  엔진(8.82175)보다 4.5e-4 낮습니다. ε 0.2에서 저마하 Nu는 8.8016 대 8.7942와 8.8218, ε 0.6에서 8.6015 대 8.5569와
  8.8218입니다(1/32; T2의 1/64 값은 8.6777).

## 한계

- **닫힌 부분만.** 유체 부분의 모든 변에 법선 성분이 없는 속도 지정이 필요하며, 열린 경계(유입, 유출, 열린 위면)와 지정한 관통 유동은 거부합니다. 부분마다
  채움 상태에서 정해지거나 주어진(환기) P_k가 하나 있습니다. 유체역학적 p는 부분마다 평균이 0이며, 부분 사이의 p는
  서로 관계가 없습니다.
- **이상기체, 저마하.** 상수 c_p와 R로 rho = P_k/(R T); Ma ≪ 1이고 rho g H ≪ P_k이며(둘 다 경고) 기체가 이상기체인
  동안 모형이 성립합니다. c_p(T), 실제 기체, 과도 저마하 항(dP_k/dt)은 모형화하지 않습니다.
- **온도 범위.** 절대 온도: 0 K 이하는 거부합니다. 법칙은 그 범위 안에서만 답하며(외삽 없음), 위의 공기 Sutherland
  상수는 200–1000 K에서만 C564 표와 확인했습니다. ε = 0.6까지 검증했고(V6), 정확도는 거기 적은 대로입니다: Ra 1e6의
  균일 1/64 메시에서 Nu는 1.3e-4 (상수 물성)와 1.03e-3 (Sutherland) 안, P/P_0는 7.9e-5와 6.6e-4 안; 벽 쪽으로 등급을 둔 32 × 32
  메시(사후)에서 9.8e-5와 3.7e-5 안. ε 0.6을 넘는 부분은 풀고 경고합니다.
- **메시를 벽 쪽으로 등급을 두십시오.** 얇은 벽 층, 무엇보다 240 K의 찬 층이 오차를 정합니다: V6의 등급 32 × 32 메시는
  T2에서 균일 1/64보다 Nu가 10배, P/P_0가 18배 정확하며, 시간은 12분의 1, 메모리는 5분의 1입니다. 열 수지 경고가 유동을
  풀지 못하는 메시를 알립니다.
- **정상, 층류.** `galerkin.buoyant_flow`처럼 수렴한 결과가 유동이 정상임을 보이지는 않습니다. 난류 경고는 유지합니다.
- **Taylor–Hood.** 이산 연속 방정식은 P1 함수에 대해서만 성립합니다. 에너지 수지는 0이 아니며(V10: T2 1/64에서
  2.9e-4), −(2/3) mu div u 항이 그 발산에 작용합니다(V5).
- **비용.** 테두리 P_k 열과 질량 행은 그 부분에서 조밀하며 나머지와 함께 분해합니다. 1/64 공동(미지수 약 54,000)은
  이어 풀기를 포함해 1.5–2분과 0.8 GB가 듭니다. 연구 묶음의 1/128은 V7에 있습니다.
- **표 법칙**은 조각별 선형입니다: 꺾인 점에서 Newton이 2차가 아닙니다(V4b는 거기서 Sutherland 법칙처럼 수렴함).
