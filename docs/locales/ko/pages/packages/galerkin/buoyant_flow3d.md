# 3D 부력 유동: 정상 층류 자연 대류(Boussinesq)

[English](../../../../../packages/galerkin/buoyant_flow3d.md) | **한국어**

[문서 홈](../../index.md)

`galerkin.buoyant_flow3d.solve_buoyant_flow_3d`는 사면체에서 정상 자연 대류를 풉니다: 온도가 무게를 바꾸어 움직이는
유체와 고체 영역의 열전도를 함께 풉니다. [`galerkin.buoyant_flow`](buoyant_flow.md)(2D)의 3D 판이며 이름, 기본값,
시작점, 멈춤 규칙, 이어 풀기가 같습니다. 유동과 온도를 함께 풀므로(양방향 연성), 유동이 주어지는
[`galerkin.conjugate_heat3d`](conjugate_heat3d.md)와 다릅니다.

미터 단위의 맞물린 곧은 변 사면체 메시 하나에서:

    rho (u . grad) u - div(2 mu eps(u)) + grad p = -rho beta (T - T_ref) g + f,   div u = 0    (유체 영역)
    rho_c u . grad T - div(k grad T) = Q                                                       (모든 영역)

고체 안과 유체–고체 경계면에서 u = 0(미끄럼 없음)이고 T는 경계면을 가로질러 연속입니다. rho, mu, 등압 팽창 계수 beta는
유체 영역마다 상수, k와 rho_c는 영역마다 상수입니다. Boussinesq 모형입니다: 밀도는 부력 항에서만 바뀌고, p는 동압입니다
(T_ref에서의 정수압 rho g . x는 들어 있지 않습니다).

```python
from galerkin.buoyant_flow3d import solve_buoyant_flow_3d

walls = {t: (0.0, 0.0, 0.0) for t in ("x0", "x1", "y0", "y1", "z0", "z1")}
result = solve_buoyant_flow_3d(
    mesh, fluid_regions="air",                        # mesh: 이름 붙은 영역이 있는 galerkin.Mesh3D
    mass_density=1.2, dynamic_viscosity=1.8e-5, isobaric_expansion_coefficient=1 / 300,
    thermal_conductivity=0.026, volumetric_heat_capacity=1.2 * 1005.0,
    reference_temperature=300.0, gravitational_acceleration=(0.0, 0.0, -9.81),
    prescribed_velocity=walls, prescribed_temperature={"x0": 301.0, "x1": 299.0},
    solver="direct")                                  # 또는 "gmres"(galerkin[amg] 필요)
result.velocity            # (n_f + e_f, 3) m/s, QuadraticMesh3D(result.fluid_mesh)의 P2 절점에서
result.temperature         # (N + E,) K, QuadraticMesh3D(mesh)의 P2 절점에서
result.heat                # galerkin.conjugate_heat3d 결과: 수렴한 연성 잔차의 열률
result.relative_energy_balance, result.plain_energy_balance, result.continuation, result.warnings
```

## 입력과 출력

| 입력 | 뜻 |
|---|---|
| `mesh`, `fluid_regions` | 이름 붙은 영역이 있는 미터 단위 `galerkin.Mesh3D`; 유체 영역 이름(하나 또는 여럿) |
| `mass_density`, `dynamic_viscosity`, `isobaric_expansion_coefficient` | rho > 0 kg/m³, mu > 0 Pa s, beta ≥ 0 1/K: 스칼라 또는 {유체 영역: 값} |
| `thermal_conductivity`, `volumetric_heat_capacity` | 모든 영역의 k > 0 W/(m K), rho_c J/(m³ K): 유체에서 rho_c > 0, 고체에서 ≥ 0 |
| `reference_temperature`, `gravitational_acceleration` | T_ref(K)와 g, (0, 0, −9.81) 같은 m/s² 단위 3-벡터 |
| `prescribed_velocity`, `traction` | `galerkin.navier_stokes3d`와 같이 유체 부분 메시의 면 태그에; 둘 다 없는 유체 면은 열린 경계(견인력 0); 태그 `"interface"`는 미끄럼 없는 유체–고체 경계면용으로 예약됨 |
| `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | `element_order=2`인 `galerkin.conjugate_heat3d`와 같이 메시 전체에; `prescribed_temperature`는 {면 태그: K}와 {P2 자유도 번호: K}, `convection`은 {태그: (h, T_ambient)} |
| `body_force_density` | 부력 말고 유체에 더하는 힘 N/m³: 상수 3-벡터 또는 (n, 3) 점의 호출 가능 객체 |
| `stabilization` | 온도에 대한 `"supg"`(기본) 또는 `"none"` |
| `initial` | 같은 메시·유체 영역의 이전 `BuoyantFlow3DResult`에서 시작 |
| `continuation_steps`, `newton_iterations` | 중력 단계의 최대 수(기본 8)와 단계당 Newton 반복(기본 30) |
| `solver` | `"direct"`(희소 LU) 또는 `"gmres"`(블록 전처리 유연 GMRES; PyAMG, `galerkin[amg]` 필요) |

| 결과 필드 | 뜻 |
|---|---|
| `fluid_mesh`, `fluid_nodes` | 유체 영역의 부분 메시(`region_submesh_3d`, 경계면 태그 `"interface"`)와 그 각 꼭짓점의 `mesh` 안 번호 |
| `velocity`, `velocity_edges` | 유체 부분 메시 P2 절점의 (n_f + e_f, 3) m/s: 꼭짓점, 그다음 `velocity_edges`의 중점 |
| `pressure` | 유체 꼭짓점의 (n_f,) Pa, 동압 |
| `fluid_parts` | 면으로 이어진 유체 부분마다 매핑 하나: `regions`, `nodes`(유체 꼭짓점 번호), `enclosed` |
| `temperature`, `edges` | 메시 전체 P2 절점의 (N + E,) K, Newton 해 자체 |
| `heat` | 그 온도와 수렴한 연성 잔차의 열률(W)을 담은 `galerkin.conjugate_heat3d.ConjugateHeat3DResult` |
| `temperature_agreement` | max\|T − T_block\| / range(T), T_block은 수렴한 속도에서의 온도 블록 풀이 |
| `relative_energy_balance`, `plain_energy_balance` | 두 에너지 수지([에너지 수지](#에너지-수지) 참고) |
| `newton_residuals` | 마지막 이어 풀기 단계의 Newton 단계마다의 정규화 잔차, 행 자체의 척도로 |
| `continuation`, `continuation_requested` | 시도한 단계마다 하나(g의 비율, Newton 반복, 마지막 잔차, 수렴 여부, 멈춘 선형 풀이 수); 요청한 단계 한도 |
| `rayleigh_number` | 유체 영역마다의 추정 g beta dT L³ / (nu alpha)(dT는 그 온도 범위, L은 g 방향의 크기) |
| `peclet_number` | 사면체마다의 셀 Péclet 수 |
| `warnings` | 문자열([경고와 거부](#경고와-거부) 참고) |
| `stopped_at_rounding` | 마지막 Newton이 허용오차가 아니라 항들의 반올림 수준에서 멈췄는지 |

배열은 읽기 전용입니다. 단위는 `result.units`에 있습니다.

## 이산화와 풀이

- **공간.** 유체 부분 메시에서 속도 P2와 압력 P1(Taylor–Hood), 메시 전체에서 온도 P2. 유동 항은
  `galerkin.navier_stokes3d`의 것이고, 열 항과 그 SUPG 안정화, 경계 조건은 `element_order=2`인
  `galerkin.conjugate_heat3d`의 것입니다. P1/P1 쌍은 제공하지 않습니다.
- **부력.** Boussinesq 체적력 −rho beta (T − T_ref) g가 유체의 운동량 행에 작용합니다. 닫혔거나 유량이 정해진 영역에서
  T_ref는 동압만 바꿉니다.
- **SUPG.** `stabilization="supg"`에서는 SUPG 매개변수 tau를 현재 반복값에서 계산하고 미분하지 않습니다. `"none"`이면
  Newton 행렬이 정확합니다.
- **Newton.** 모든 유체 부분과 메시 전체의 온도를 담은 (u, p, T)의 단일 계 하나를 전체 야코비안의 Newton으로 풉니다:
  대류, 부력의 T 의존성, 열 이류의 u 의존성.
- **시작점.** Newton은 정지한 지정 속도, 압력 0, 그리고 연결 성분마다 그 지정 온도의 평균인 자유 온도에서 시작합니다
  (지정 온도가 없는 성분은 대류 조건의 주변 온도 평균). `initial=`이면 이전 결과에서 시작합니다.
- **멈춤 규칙.** 2D 엔진의 규칙이며 `galerkin._rounding_floor.rounding_stop`으로 공유합니다. 행 묶음(유체 부분의 운동량 행,
  연속 행, 자유 온도 행)마다 max\|r\|를 가장 큰 행 척도, 곧 그 행 항들의 크기로 나눕니다. 행 자체의 척도에서 이 잔차가
  1e-10에 닿으면 Newton이 수렴합니다. 바닥을 둔 둘째 척도는 절대 온도 수준(켈빈 온도가 놓인 수준)에서 같은 항의 최소
  100 eps / 1e-10배입니다. Newton이 반올림에서 멈추는 것은 바닥 둔 잔차가 1e-10이고, 자체 척도로 아직 1e-10을 넘는 모든
  묶음이 항의 절대 크기의 1 eps 안이며, 자체 잔차가 정체했을 때(한 반복에서 절반도 줄지 않음)뿐입니다.
  `newton_iterations`를 다 쓰면 마지막 상태에도 같은 정체가 필요합니다: 잔차가 아직 줄고 있는 상태는 반올림 멈춤이 아니며
  그 시도는 수렴하지 않은 것입니다. 어느 멈춤인지는 `stopped_at_rounding`이 알려 줍니다. 10회 반복 뒤에도 잔차가 1000분의
  1로 줄지 않은 단계는 일찍 멈춥니다.
- **속도와 온도의 수렴.** 전체 중력에서 멈춤 규칙을 만족한 상태는 2D 엔진처럼(`galerkin._buoyant_flow_stop`) 한 번 더
  판정합니다: 마지막 풀이의 분해로 어림한 오차가 유체 부분마다 가장 큰 속력의 1e-8과 온도 폭의 1e-8 아래여야 하고,
  아니면 Newton을 계속합니다. 어림이 그보다 크면 더는 절반으로 줄지 않으면서 행의 반올림이 해를 옮기는 크기 안이거나,
  속력이나 온도 폭 자체가 반올림뿐일 때만 받아들입니다. 반복이 다하거나 세 상태 이어서 어림이 작아지지 않으면 어림이
  1e-4 이하인 가장 나은 상태를 돌려주고, 아니면 결과 없이 속도나 온도가 수렴하지 않았다는 오류를 냅니다. 중력을 올리는
  중간 단계는 판정하지 않고, 이미 규칙을 만족하는 `initial=` 시작은 판정합니다. 행의 반올림은 만들어지는 그대로의 항
  (부력은 T − T_ref에서, 열 행은 T에서 지정 온도나 주변 온도의 평균을 뺀 값에서)과 저장된 미지수에서 얻습니다: 절대 온도 수준은
  저장된 온도로만 들어오며, 그 반올림은 풀이가 그대로 돌려줍니다. 이를 행의 반올림으로 보면(2D 엔진의 항) 그 수준이
  [반올림](#반올림)의 공기 정육면체, Ra 2.8e5에서 속력의 2.05와 온도 폭의 0.27로 읽혔는데, Newton은 1.3e-5까지 내려갔고
  온도의 어림은 3.7e-4에 머물렀습니다. `solver="gmres"`에서는 어림이 마지막 Newton 행렬로 그 풀이의 허용오차까지 푼
  FGMRES 풀이입니다. 어림 자체의 풀이가 정체하면 그 상태는 판정하지 않고 Newton을 계속합니다. 반올림이 해를 옮기는 크기를
  구하는 풀이만 정체하면 어림은 그대로 쓰되 그 상태를 받아들이지는 않습니다. Newton 선형 풀이가 정체한 뒤에는 어림이 1e-4
  이하인 판정된 가장 나은 상태를 돌려줍니다. 판정된 상태가 없으면 오류가 정체한 어림을 밝히고 `solver="direct"`나 더 낮은
  Rayleigh 수에서의 시작을 권합니다. 어림 풀이를 모두 정체시키면, 정체를 수렴으로 보던 때에는 Ra 2.7e5, 1e-9 K의 공기
  정육면체를 경고가 밝힌 8.6e-5 대신 4.7e-3 어긋난 채 받아들였고, 이제는 거부합니다. 잰 경우:

  | 경우 (gmres, n = 2, 300 K) | 강제 없음 | 어림 풀이 정체 | 어림 1 / 5회 뒤 정체 | 반올림 풀이 정체 |
  |---|---|---|---|---|
  | 공기, 벽 열유속, Ra 2.7e5, 1e-9 K | 3.8e-6 어긋남 (밝힌 값 8.6e-5) | 거부, 어림을 밝힘 | 거부 | 3.8e-6 어긋남 |
  | 물, 벽 열유속, Ra 1.5e5, 1e-9 K | 1.2e-7 어긋남 (밝힌 값 8.9e-5) | 거부, 어림을 밝힘 | 7.4e-6 / 2.2e-8 어긋남 | 1.4e-7 어긋남 |
  | 공기, 옆면 가열, Ra 2e5, 1e-9 K | 거부 (선형 풀이) | 거부 (선형 풀이) | 거부 (선형 풀이) | 거부 (선형 풀이) |

  마지막 경우는 Newton 선형 풀이가 먼저 정체해 어림에 이르지 않습니다. 이미 규칙을 만족하는 `initial=` 시작도 어림 풀이를
  정체시키면 같은 방식으로 거부합니다.
- **이어 풀기.** 전체 중력에서 Newton이 수렴하지 않으면 중력을 g/2^(n−1), …, g/2, g로 올리며 각 단계를 앞 단계에서
  시작합니다(`continuation_steps=n`, 기본 8).
- **실패.** 어떤 경로도 전체 중력에서 수렴하지 않으면 `BuoyantFlow3DConvergenceError`를 냅니다. 메시지와 `fraction`,
  `residual`, `path`가 중력을 어디까지 올렸는지 알려 줍니다. 유체 부분이 여럿이면 잔차가 가장 큰 부분을 밝힙니다.
  잔차는 만족했지만 속도나 온도가 수렴하지 않았으면 그 어림과 함께 그렇게 알립니다. 결과는 돌려주지 않습니다.
- **선형 풀이.**
  - `solver="direct"`: Newton 행렬마다 희소 LU(COLAMD)와 개선 단계 한 번.
  - `solver="gmres"`: 유연 GMRES(재시작 50, 최대 1,000회, 0에서 시작)를 비선형 잔차 r 다음
    max(1e-12, min(1e-4, 1e-2 r))인 `galerkin.navier_stokes3d`의 부정확 Newton 허용오차까지. 전처리는 (u, p) 다음 T 순서의
    하삼각 블록 Gauss–Seidel입니다(Kirby와 Mitchell, arXiv:1706.01346). 유체 부분마다 `navier_stokes3d`의 블록 상삼각
    전처리를 한 번 적용합니다: 압력에는 최소제곱 교환자, 속도에는 `velocity_block="two_level"`의 2단계 사이클(블록
    Gauss–Seidel 스윕과 smoothed-aggregation V-cycle 한 번의 P1 꼭짓점 거친 보정). 그다음 온도 블록(전도, 이류, SUPG)에
    모든 수준에서 앞뒤로 대칭 Gauss–Seidel 스윕 두 번씩인 smoothed-aggregation V-cycle 한 번을, T–u 연성으로 고친 우변에
    적용합니다. 대각선 위의 운동량–T 연성은 쓰지 않습니다. 연속 행은 `navier_stokes3d`처럼, 열 행은 max\|F\| / max\|A_T\|로
    가중합니다. 비선형 멈춤 규칙은 `"direct"`와 같습니다. 반복 한도에 닿은 선형 풀이는 그 Newton 시도를 수렴하지 않은
    것으로 끝냅니다. 그러면 중력 이어 풀기가 계속되고 멈춤은 `continuation`에 세어지며, 받아들인 마지막 단계는 선형 풀이가
    멈춘 단계가 결코 아닙니다. 모든 경로가 실패하면 오류가 그 멈춤을 밝히고 `solver="direct"`나 더 낮은 Rayleigh 수에서의
    시작을 권하며, 늘어진 셀이 있으면 그것을 밝힙니다. PyAMG가 없으면 `AMGUnavailableError`.
- **열률.** `heat`는 따로 열을 풀지 않고 수렴한 연성 잔차로 만듭니다. `temperature_agreement`는 Newton 온도를 수렴한
  속도에서의 온도 블록 풀이(`"gmres"`에서는 온도 V-cycle의 FGMRES로 1e-12까지)와 비교합니다.
- **떨어진 유체 부분.** 면으로 이어진 유체 부분마다 유동 블록, 압력 기준, 잔차 척도가 따로 있고 온도는 하나의 장입니다.
  닫힌 부분(경계 전체에 속도 지정)은 풀이 중 압력 절점 하나를 고정하고, 그 뒤 압력을 그 부분에서 평균 0으로 옮깁니다.
  닫힌 두 부분의 압력은 서로 비교할 수 없습니다. 닫힌 부분의 지정 속도는 순유량이 0이어야 합니다.

## 에너지 수지

Taylor–Hood 속도는 P1 함수에 대해서만 발산이 없으므로, P2 온도의 이류에는 점마다 0이 아닌 항 −∫ rho_c T div u가
있습니다. 결과는 이 항을 넣은 수지와 뺀 수지를 함께 줍니다. 둘 다 같은 총열로 나눕니다: 자유도마다의 발생, 반력,
지정 열유속, 대류 열률과 바깥 면을 지나는 엔탈피 유량의 절댓값 합의 절반, 더하기 \|∫ rho_c T div u\|. 총열 속의
엔탈피 유량과 발산 항은 해 자신의 범위 안에 있는 수준, 곧 들어오는 유체의 혼합 평균 온도(들어오는 유체가 없으면 유체의
평균 온도)에서부터 잽니다. 0 K에서부터 재면 온도의 영점에 따라 커져서, 300 K의 관통 유동은 어긋남을 숨깁니다. 두 수지는
온도의 영점과 상관없이 같습니다(아래의 약한 유입 정육면체: 0 K와 300 K에서 모두 0.1698).

- `relative_energy_balance` = \|들어온 열 − 나간 엔탈피 − (−∫ rho_c T div u)\| / 총열. 푼 방정식의 이산 항등식이며 어떤
  메시에서도 Newton 허용오차 정도로 닫히지만(등록한 기준은 1e-8), −∫ rho_c T div u를 셀 때만 그렇습니다. 메시가 아니라
  풀이를 확인합니다.
- `plain_energy_balance` = \|들어온 열 − 나간 엔탈피\| / 총열, 발산 항 없이. 벽 열률을 읽는 사람이 보는 값입니다: 여기서
  어긋나면 벽 열률이 대략 그 몫만큼 틀립니다. 메시를 세분하면 줄어듭니다. 1e-2(`PLAIN_BALANCE_WARN`)를 넘으면 경고합니다.

사례: 20 mm 공기 정육면체, 벽 x0을 열유속 k · 10 K / L로 데우고 벽 x1을 300 K = T_ref로 고정, Ra 1e5, SUPG. 나간
열(반력)이 들어온 열(지정 열유속)보다 다음만큼 큽니다:

| n | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| 나간 열 / 들어온 열 − 1 | 68 % | 10.9 % | 3.1 % | 1.2 % | 0.66 % |
| `plain_energy_balance` | 0.33 | 9.2e-2 | 2.9e-2 | 1.2e-2 | 6.5e-3 |

그동안 `relative_energy_balance`는 3e-10 이하에 머뭅니다. 약한 관통 유동이 있으면(같은 정육면체, z0은 T_ref로 고정한
유입구이며 최고 0.01 m/s의 분포, z1은 열림) `plain_energy_balance`는 n = 2에서 0.1698, n = 4에서 0.0239이고, 0 K와
300 K에서 같으며 경고합니다. SUPG 없이도 거의 같습니다(n = 2에서 74 %). 온도를 고정한 두
벽의 문제가 중심에 대해 대칭이면 T_ref가 무엇이든 발산 항이 상쇄되므로(1e-15까지) 옆면을 데운 공동에서는 이것이 보이지
않습니다.

`heat.velocity_divergence_heat_rate`가 그 항 자체(W), `heat.exterior_enthalpy_outflow`가 바깥 면으로 나가는 엔탈피,
`heat.outward_enthalpy_flow`가 면 태그마다의 같은 값입니다.

## 경고와 거부

경고(`result.warnings`의 문자열; 각각 아래 접두어로 시작):

| 접두어 | 나는 조건 |
|---|---|
| `plain energy balance:` | `plain_energy_balance`가 1e-2(`PLAIN_BALANCE_WARN`)를 넘을 때: 벽 열률이 대략 그 몫만큼 틀림; 메시지는 메시 세분을 권함 |
| `hydrostatic load:` | 운동량 행의 척도가 유동 자체의 점성·대류 항의 1e4배(`HYDROSTATIC_RATIO`)를 넘을 때. 압력이 맞서는 하중(rho g 같은 균일 체적력)이 척도를 채울 때입니다. 메시지는 가능한 속도 오차, 그 비의 약 1e-10배를 밝힙니다 |
| `inflow without temperature:` | `prescribed_temperature`가 없는 유체 경계 태그로 유체가 들어올 때(가장 큰 경계 통과량의 1e-9 초과); 메시지는 유입량(m³/s)과 그 태그를 지나는 유량 및 들어오는 모든 유체 중의 몫을 밝힘 |
| `open boundary:` | `prescribed_velocity`도 `traction`도 없는 유체 경계 면이 있을 때; 메시지는 그 수와 태그를 밝힘 |
| `non-Boussinesq:` | 유체에서 beta · max\|T − T_ref\|가 0.1을 넘을 때 |
| `rounding limits the resolution:` | 열 행의 반올림 바닥이 자체 척도의 1e6배를 넘고 입력에 온도 차(서로 다른 지정·주변 온도, 열유속, 열원)가 있을 때; 속도가 적어도 약 eps T0 / dT, 또는 항의 0.5 eps를 넘는 x eps에서 멈춘 뒤에는 10 x eps T0 / dT만큼 틀릴 수 있다고 밝힘(T0는 가장 큰 \|T\|, dT는 온도 범위) |
| `turbulence likely:` | 유체 영역의 Rayleigh 추정이 1e8을 넘을 때 |
| `at rest above onset:` | 아래에서 데운(grad T · g의 체적 평균이 양수인) 유체 영역의 Rayleigh 추정이 1708을 넘고, max\|u\| L / alpha < 1이거나 벽 열이 beta = 0 전도 풀이의 열의 1 % 안일 때; 메시지는 걷어차기 방법(rho beta dT \|g\| 크기의 소용돌이 하나 `body_force_density`로 푼 뒤 그 결과를 `initial=`로)을 줌 |
| `thermal layer under-resolved:` | Rayleigh 추정값이 1e3을 넘는 유체 영역에 c δ보다 두꺼운 벽 셀이 있을 때. δ = L Ra^(-1/4), c = 2.6674(`THERMAL_LAYER_FACTOR`, G13으로 보정). 벽 셀의 두께는 지정 온도나 대류가 있는 벽에 면(넓이 A)이 닿은 유체 사면체마다의 h_n = 3V/A이고, 메시지가 δ와 가장 큰 h_n을 줍니다. 벽 열이 벗어난 메시를 모두 잡지는 못합니다: G13 시험 집합에서 2.4 %와 3.0 % 낮은 두 메시가 경고 없이 지나갔습니다([검증](#검증) 참고) |

반올림 경고 수준 아래의 반올림 멈춤은 경고 없이 `stopped_at_rounding`에만 남습니다.

거부(따로 적지 않으면 `ValueError`), 각각 그 입력을 밝힙니다:

- 이름 붙은 영역이 있는 `galerkin.Mesh3D`가 아닌 메시(메시지가 2D 엔진을 가리킴); `"direct"`나 `"gmres"`가 아닌
  `solver`; `"supg"`나 `"none"`이 아닌 `stabilization`;
- 메시의 면 태그 `"interface"`, 또는 `prescribed_velocity`나 `traction` 안의 `"interface"`; `prescribed_velocity`와
  `traction` 양쪽에 있는 태그; 메시나 유체 경계의 면 태그가 아닌 태그; 매핑이 아닌 조건;
- 1 이상의 int가 아닌 `continuation_steps`나 `newton_iterations`; 유한한 실수 3-벡터가 아닌 중력; 텍스트 물리량
  (`TypeError`, SI 숫자만);
- 유체 영역의 rho ≤ 0이나 mu ≤ 0, beta < 0, rho_c < 0, 유체 영역의 rho_c = 0; (h, T_ambient) 쌍이 아니거나 h < 0인 대류
  항목;
- 지정 온도로 고정한 면 위의 `inward_heat_flux`나 `convection`(태그 이름이 아니라 면으로 확인);
- 지정 온도가 서로 다른 두 벽이 한 변에서 만날 때: 거기 자유도가 두 온도를 받습니다. 메시지는 세 가지 길을 밝힙니다:
  같은 온도를 주거나, 둘 중 하나를 `inward_heat_flux`나 `convection`으로 데우거나, 두 온도가 변을 공유하지 않도록 경계에
  태그를 다시 붙이기;
- 중점 자유도 없이 바깥 변의 양 끝을 자유도 번호로 지정한 온도;
- 지정 온도도 양의 대류 계수도 없는 연결 성분;
- 면 없이 꼭짓점이나 변만 공유하는 유체 부분(메시지가 그 점을 밝힘); 닫힌 유체 부분을 지나는 순유량; 네 꼭짓점이 모두
  완전히 지정된 속도 경계에 있는 유체 사면체(나누십시오);
- 같은 메시·유체 영역의 결과가 아닌 `initial`;
- 풀이기 한도를 넘는 미지수: `"direct"`는 68,981(`MAX_DIRECT_UNKNOWNS`), `"gmres"`는 154,457(`MAX_ITERATIVE_UNKNOWNS`), G10으로 정함;
- "rounding refuses this solve": 반올림 경고가 날 상황에서 eps T0 / dT가 1e-3(`RESOLUTION_LIMIT`)을 넘을 때
  ([반올림](#반올림) 참고).

## 검증

`tests/galerkin/test_buoyant_flow3d.py`, `tests/galerkin/test_buoyant_flow3d_gmres.py`,
`tests/galerkin/test_crosscheck_skfem_buoyant_flow3d.py`가 테스트 모음에서 도는 검사를 담고, 긴 행은
`studies/buoyant_flow3d.py`에 있습니다. 기준은 코드보다 먼저 등록했고 등록한 그대로 둡니다. 따로 적지 않으면 사례는
무차원입니다: 단위 정육면체, L = 1, k = rho_c = rho = 1, mu = Pr = 0.71, beta = 1e-3, −z 방향 \|g\| = Ra Pr / beta,
T_ref = 1/2, 변마다 셀 n개인 `box_mesh`에서 유체의 모서리 사면체를 나눔. 옆면을 데운 정육면체는 x = 0에서 T = 1,
x = 1에서 T = 0이고 나머지 벽은 단열이며 모두 미끄럼 없음입니다. 연성 계의 미지수는 약 4(2n + 1)³ + (n + 1)³개입니다
(n = 8에서 약 20,000, n = 12에서 65,000, n = 16에서 149,000). 측정한 행은 모두 작은 메시입니다.

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| 독립 값 | 이 엔진보다 먼저 써서 저장한 같은 이산화의 scikit-fem: 기운 중력의 제조해 n = 4, 옆면을 데운 정육면체 Ra 1e4, n = 4, 순수 Galerkin과 SUPG | u, p, T와 뜨거운·찬 벽 열률의 max\|차이\| / 범위 ≤ 1e-9 | ≤ 1.2e-11 |
| G1 차수, 유체만 | 부력 연성이 있는 제조해 (u, p, T), n = 2, 4, 8 | 마지막 쌍: u, T의 L2 ≥ 2.8; u, T의 H1 ≥ 1.8; p의 L2 ≥ 1.8 | u L2 3.04, u H1 1.90, T L2 2.98, T H1 1.83, p L2 2.89 |
| G1 차수, 유체 + 고체층 | z = 1/2 위에 고체(k_s 4, rho_c 0), 두 안정화 모두 | 위와 같음 | u L2 2.68, u H1 1.60(기준 2.8, 1.8): 등록했으나 미충족; T 3.08과 1.91, p 3.01은 충족 |
| G2 전도 극한 | beta = 0과 g = 0; 판 하나와 유체–고체 두 층 판을 닫힌 꼴과 비교, n = 2 | T 1e-10 안; max\|u\| ≤ 1e-12 alpha/L; `temperature_agreement` ≤ 1e-8 | T ≤ 5.1e-15 |
| G3 유동 극한 | beta = 0, 움직이는 뚜껑, n = 3, `solve_navier_stokes_3d`와 비교 | u, p가 그 척도의 1e-9 안 | u 1.25e-10, p 1.99e-10 |
| G9 단위 | 옆면을 데운 정육면체 Ra 1e4, n = 2, SI(공기)와 무차원 | u, T, p, Nu 1e-9 안 | ≤ 5e-14 |
| G11 `"gmres"`와 `"direct"` | G1 사례, 옆면을 데운 정육면체 Ra 1e3, 1e4, 1e5, n = 4; 두 공기층 사례(유체층 둘과 고체 벽, 셀 3 × 3 × 3) | 마지막 잔차 ≤ 1e-10; 장 1e-7 안 | ≤ 4.3e-13(반복 수는 아래) |
| G12 Newton | 옆면을 데운 정육면체 Ra 1e4, `"none"`, n = 2 | r_k ≤ 1e-2에서 r_k+1 ≤ 100 r_k²(r_k+1 ≥ 1e-14인 쌍) | 2차; 부력 블록을 야코비안에서 빼면 규칙이 깨지거나 Newton이 수렴하지 않음 |
| G14 (a) | 온도 V-cycle을 항등으로 바꿈, 옆면을 데운 정육면체 Ra 1e4 | n = 8에서 작동하는 전처리의 평균 반복의 3배 이상 | n = 4: 비 3.40; n = 8: 아직 돌리지 않음 |
| G14 (b) | (u, p) 블록 전처리를 항등으로 바꿈, n = 2, Ra 1e4 | 반복 한도 1,000에 닿음 | 닿음 |
| G18 (a)–(d) | 293.15 K 벽과 293.15 K로의 대류; 300 K에서 1e-6 K를 척도 맞춘 무차원 사례와 비교; 310 K와 290 K 대류만; 모든 온도 + 300 K | (a) 바닥 둔 잔차 ≤ 1e-10, max\|u\| L / alpha ≤ 1e-10; (b) 1e-6 안; (c) `relative_energy_balance` ≤ 1e-8; (d) u, T − T_ref, p, 열률 1e-9 안 | 넷 모두 충족 |
| G7 임계값 | 옆면이 단단하고 단열인, 아래에서 데운 정육면체: 전도 상태에서 J x = λ M x의 가장 작은 실수 고유값의 부호가 바뀌는 Rayleigh 수 | n = 12에서 Ra_c = 3389(Puigjaner 외)의 1 % 안 | n = 2, 3, 4: 5263, 3852, 3569.5, 위에서 수렴; n = 12: 아직 돌리지 않음 |
| G4 옆면을 데운 정육면체 | Ra 1e3, 1e4, 1e5, n = 8~24 | n = 24에서 뜨거운 벽 Nu가 Lo 외~Tric 외 범위의 0.3 % 안; 마지막 차이가 그 앞 차이의 절반 이하 | 아직 돌리지 않음 |
| G5 열 항등식 | 고체 블록이 있는 비대칭 정육면체 | 이산 항등식이 총열의 1e-8 안 | 아직 돌리지 않음 |
| G6 3D와 2D | 앞뒤 벽이 미끄러지는 정육면체 Ra 1e4를 h = 1/64의 2D 엔진과 비교 | Nu 0.5 % 안 | 아직 돌리지 않음 |
| G10 크기 | 옆면을 데운 정육면체 Ra 1e4, n = 12~24 | 보고: 메모리, 시간; 크기 한도를 정함 | 아직 돌리지 않음 |
| G13 열 경계층 경고 | 옆면을 데운 정육면체 Ra 1e5에서 보정 | 시험 집합에서 조용한 나쁜 메시 없음 | 보정을 아직 돌리지 않음; 경고는 비활성 |
| 경고 | 임계값 위의 정지(아래에서 데운 Ra 1e4는 경고, 아래에서 데운 Ra 1e3과 위에서 데운 Ra 1e4는 아님), 열린 면, 유입, 반올림, 거부 | 적은 곳에서만 남 | 요구대로 |

선형 풀이당 FGMRES 반복(G11; 정육면체와 G1 사례는 n = 4):

| 사례 | 선형 풀이당 반복 |
|---|---|
| G1 사례 | 평균 33~36 |
| 옆면을 데운 정육면체, Ra 1e3 | 평균 63.8 |
| 옆면을 데운 정육면체, Ra 1e4 | 평균 74.6 |
| 두 공기층 사례 | 평균 85.4 |
| 옆면을 데운 정육면체, Ra 1e5 | 최대 569 |

전처리 진단에서 평균 반복은 두 블록을 정확히 풀면 11, 유동 블록만 정확하면 35, 온도 블록만 정확하면 53, 만든
그대로면 144였습니다. 등록한 증가 기준(Ra 1e4에서 n = 16 대 n = 8, n = 12에서 Ra 1e5 대 Ra 1e3)은 긴 행이며 아직 돌리지
않았습니다.

참고:

- **고체층이 있는 G1, 등록했으나 미충족.** n = 4 → 8의 속도 차수는 두 안정화 모두 u L2 2.68, u H1 1.60으로 기준 2.8과
  1.8에 못 미칩니다. 온도와 압력 차수는 충족합니다. 유체층이 높이의 절반이고 u ∝ sin²(2πz)여서 n = 8에서 아직 점근
  영역 앞입니다. 느린 테스트는 못 미친 각 차수를 기록값의 0.05 안에 묶어 두어 어느 쪽으로 바뀌어도 드러납니다. n = 8 → 12의
  사후 행은 study에 있으며 아직 돌리지 않았습니다.
- **물리의 독립 확인**(테스트 모음 밖, 확인한 쪽의 메시에서): z 방향으로 늘인 2D 공동이 Ra 1e3~1e5에서 2D 엔진과 0.1 % 안에서
  맞습니다. 옆면을 데운 정육면체 Ra 1e4는 Nu 2.0519로, 2.0542(Tric, Labrosse, Betrouni, 2000)와 2.0537(Lo 외, 2007)에
  견줍니다. 둘 다 Ravnik 외, Int. J. Heat Mass Transfer 51 (2008), Table 1에서 인용했습니다. 기운 중력은 2D 엔진과 같고,
  단위를 바꾸어도 4e-13까지 맞습니다.
- **임계값 기준.** 옆면이 단단하고 단열인 정육면체의 Ra_c = 3389는 Puigjaner, Herrero, Simó, Giralt, Phys. Fluids 16
  (2004) 3639에서 왔습니다.

### 반올림

켈빈 온도는 절대 수준 T0에 놓이므로 그 사이의 차이 dT는 약 eps T0 / dT까지만 분해됩니다. 사례: 20 mm 정육면체, n = 2,
300 K를 0 K의 같은 사례와 비교.

| 사례 | eps T0 / dT | 0 K 사례에서 벗어난 속도 | 결과 |
|---|---|---|---|
| 공기, 옆면 가열, Ra 1e4, 1e-6 K | 6.7e-8 | 1.4e-9 | 받아들임, 경고 없음 |
| 공기, 옆면 가열, Ra 1e4, 1e-10 K | 6.7e-4 | 6.9e-5 | 받아들임, 경고 |
| 물, 벽 열유속, Ra 1e5, 1e-10 K, 반복 30 | 6.7e-4 | 9.1e-9(반복 10회 뒤 반올림 멈춤; 수렴 판정 전에는 반복 7회 뒤 1.8e-4) | 받아들임, "at least about" 경고 |
| 물, 벽 열유속, Ra 1e5, 1e-11 K | 6.7e-3 | — | 거부 |
| 공기, 옆면 가열, Ra 1e5, 3e-12 K | 2.2e-2 | 거부가 생기기 전 0.17 | 거부 |

분해 한도 eps T0 / dT의 1e-3(`RESOLUTION_LIMIT`)은 벽 온도, 벽 열유속, 체적 열원, 대류로 데운 300 K의 물·공기·수은
정육면체, Ra 1e3과 1e5, 1e-8~1e-12 K에서 왔습니다: eps T0 / dT = 3e-3까지는 속도가 밝힌 eps T0 / dT의 2.2배 안(최대
7e-4)이었고, 5.8e-3부터는 3~24배 벗어났습니다. 한도를 넘으면 풀이를 거부합니다. 300 K에서는 약 7e-11 K보다 작은 차이입니다.
경고의 숫자는 상한이 아니므로 "at least about"(적어도 약)이라고 씁니다.

잔차가 아직 줄고 있는데 `newton_iterations`를 다 쓴 경우는 수렴하지 않은 것으로 거부합니다. 이 규칙 전에는 시험 상태
264개 중 14개가 5 max(eps T0 / dT, 1e-9)보다 더 벗어난 채 받아들여졌고, 지금은 하나도 없습니다. 예를 들어 Ra 1e5,
1e-10 K에서 열유속으로 데운 물은 반복 5회로 8.8e-2 벗어난 채(밝힌 값 6.7e-4) 받아들여졌으나 지금은 거부됩니다.

정상 분기의 끝 가까이에서 SUPG Newton은 선형으로만 줄어들고(반복마다 약 0.6: tau를 늦춰 씀) 멈춤 규칙만으로는 이를
반올림에서의 정체로 읽었습니다. 독립 검사에서 공기 정육면체(rho 1.18 kg/m³, mu 1.85e-5 Pa s, k 0.026 W/(m K),
cp 1006 J/(kg K), beta 1/300 1/K; x0을 k dT / L로 데우고 x1을 300 K로 고정, T_ref 300 K)가 Ra 2.8e5, 1e-10 K에서
5.5e-2 벗어난 채 받아들여졌고, 경고는 8.6e-4를 밝혔습니다. 수렴 판정([이산화와 풀이](#이산화와-풀이) 참고)은 재기 전에
이 기준과 함께 등록했습니다: 속도가 경고가 밝힌 오차의 3배 이하이거나 풀이를 거부할 것. 사례는 공기와 물, 벽 열유속과
옆면 가열, Ra 1.5e5~3e5, 1e-8~1e-10 K, n = 2와 3이며, 각각 0 K와 10 K에서 `initial=`로 Ra를 올려 푼 같은 사례와
비교했습니다(그런 기준이 있는 사례 89개; n = 2, Ra 2.5e5~3e5의 12개는 올려 풀기가 수렴하지 않아 기준이 없음). 충족:

| | 판정 전 | 판정 후 |
|---|---|---|
| 밝힌 오차의 3배 초과 | 89개 중 12개(3.1~93배) | 없음(최대 0.53배) |
| Ra 2.8e5, 1e-10 K | 5.5e-2(밝힌 값 8.6e-4), 반복 4회 | 1.3e-5, 반복 30회 |
| Ra 2.7e5, 1e-10, 3e-10, 1e-9, 1e-8 K | 1.4e-2, 2.7e-2, 4.7e-3, 9.0e-4 | 2.0e-8, 1.1e-8, 8.5e-9, 7.5e-9 |
| 거부(속도나 온도가 수렴하지 않음) | 없음 | 2개: 옆면 가열, n = 2, 1e-10 K, Ra 1.5e5와 2e5(판정 전 2.7e-3과 6.0e-3 벗어남) |
| 거부(분해 한도) | 8개(n = 3, 1e-10 K, 벽 열유속) | 같은 8개 |

판정은 반복을 더 씁니다: 이 사례들은 3~14회 걸리던 것이 6~30회 걸렸습니다.

## 한계

- **지정 온도 없이 들어오는 유체.** 지정 온도가 없는 경계로 들어오는 유체는 자연 조건(전도 열유속 0)이 주는 온도를
  가져옵니다. T_ref도, 정한 값도 아닙니다. 열린 끝으로의 자연 유입은 흔하므로 거부하지 않고 경고합니다("inflow without
  temperature:", 그 몫과 함께). 아는 곳에서는 들어오는 온도를 지정하십시오. 10 × 10 × 40 mm 공기 굴뚝(셀 2 × 2 × 8, 공기는 rho 1.2 kg/m³,
  mu 1.8e-5 Pa s, k 0.026 W/(m K), cp 1005 J/(kg K), beta 1/300 1/K, 한 벽을 26 W/m²로 데우고 맞은편 벽은 300 K, 양 끝 열림)에서 최대 속력은 입구에 온도가 없으면 0.060 m/s, 거기 300 K를
  지정하면 0.036 m/s입니다.
- **절대 온도 수준에서의 분해능.** eps T0 / dT의 1e-3을 넘는 경우는 거부하고, 반올림 경고가 밝히는 차이는 약
  eps T0 / dT까지만 분해됩니다([반올림](#반올림) 참고). 입력이 허락하면 가까운 수준에서 잰 온도로 푸십시오.
- **다 쓴 반복.** 잔차가 아직 줄고 있는데 `newton_iterations`를 다 쓴 Newton은 수렴하지 않은 것입니다: 그 단계를 버리고,
  수렴하는 경로가 없으면 `BuoyantFlow3DConvergenceError`를 냅니다. 그런 상태를 받아들이지 말고 `newton_iterations`를
  늘리십시오.
- **정수압 하중.** 운동량 행의 수렴 척도에는 압력과 하중을 포함한 그 행의 모든 항이 들어갑니다. 온도가 균일하고 압력이
  맞서는 하중(무게 rho g를 `body_force_density`로 줌)이 있으면 그 척도가 유동 자체의 항보다 훨씬 커서 느린 유동을 너무
  일찍 받아들일 수 있습니다. 이 알려진 한계는 경고합니다("hydrostatic load:"). 뚜껑이 움직이는 수은 정육면체, 0.2 m,
  n = 3, 뚜껑 4e-5 m/s, rho g를 체적력으로: 비 1.3e9; 경고는 1.3e-1을 밝힙니다. 수렴 판정 전에는 Newton이 4회 대신 1회 뒤에
  멈춰 속도가 6.3 % 벗어났고, 판정이 반복 5회까지 이어 하중 없는 사례에서 1.5e-6 벗어납니다. 하중이 채운 행의 반올림입니다.
  하중을 뺀 척도에 등록한 목표는 하중 없는 사례의 1e-6 이내입니다: 1.5e-6은 그보다 크며, 척도 자체가 하중을 빼기 전까지
  그 목표는 판정할 수 없습니다. 테스트의 1e-5는 증거가 아니라 사후에 둔 회귀 한계입니다.
  척도 자체는 그대로이므로 경고는 남습니다.
  보통 사례(공동, 공기 정육면체, 굴뚝, 제조해)의 비는 1.0~4.3입니다. 정수압 부분은 `body_force_density`에서 빼십시오:
  `gravitational_acceleration`은 beta (T − T_ref)로만 작용합니다.
- **한 변에서 만나는 두 벽 온도.** 지정 온도가 다른 두 벽이 한 변에서 만나면 거부합니다. 메시지가 길을 밝힙니다(같은 온도,
  하나를 열유속이나 대류로 데우기, 변을 공유하지 않도록 태그 다시 붙이기).
- **대류 쌍.** 대류 항목은 (h, T_ambient)입니다. 둘 다 유효한 숫자이면 바꾸어 쓴 값(주변 온도를 h로, h를 온도로)도 말없이
  받아들이므로 순서를 확인하십시오.
- **작은 수지가 메시를 증명하지는 않습니다.** 크기가 같고 방향이 반대인 벽 열유속에서는(20 mm 공기 정육면체, x0을
  k · 10 K / L로 데우고 x1을 같은 크기로 식힘, y0 위 온도 자유도 하나를 300 K로 고정, Ra 1e5, SUPG) 두 수지가 어떤
  메시에서도 닫힙니다(n = 2에서 5까지 `plain_energy_balance` 2.2e-12, 2e-14, 7.9e-13, 3.1e-13, 경고 없음). 그런데 두 벽의
  면적 가중 평균 온도 차이는 4.044, 3.669, 3.384, 3.242 K로, n = 2에서 n = 5보다 25 % 크고, n = 5도 n = 4에서 4 % 바뀝니다.
  메시는 세분해서 판단하십시오.
- **벽 열.** `heat.heat_flux`는 각 사면체 무게중심에서의 −k grad T입니다. 거친 메시에서는 이것으로 읽은 벽 열이 수지가
  쓰는 반력 기반 열률(`heat.reaction_heat_rate`, `heat.outward_convective_heat_rate`,
  `heat.outward_prescribed_heat_rate`)과 다릅니다. 벽에서 -k dT/dn의 적분은 메시에 따라 수렴합니다. 수지에는 반력
  열률(reaction_heat_rate, 경계별 열률)을 쓰십시오.
- **정상과 층류.** Ra가 크면 유동이 비정상이거나 정상해가 여럿일 수 있습니다. 그러면 Newton이 실패하거나 시작점과 이어 풀기
  경로에 따라 그중 하나로 수렴합니다. 난류 모형이 없습니다(Rayleigh 추정 1e8 초과는 경고).
- **Boussinesq.** T_ref에서 정한 일정한 물성; 밀도는 부력에서만 바뀝니다. 큰 온도 차는 경고만 하고(beta dT > 0.1)
  모형화하지 않습니다.
- **아래에서 데운 유체.** 움직이지 않는 전도 상태는 어떤 Rayleigh 수에서도 방정식의 해이며, 정지 상태에서 시작한 Newton은
  임계값 위에서도 그 해로 수렴할 수 있습니다. 그때 결과에 경고("at rest above onset:")가 붙고 메시지가 걷어차기 방법을
  줍니다.
- **요소.** Taylor–Hood P2/P1만; P1/P1은 제공하지 않습니다.
- **크기.** 한도는 G10이 13 GiB와 60분 안에서 측정한 Ra 1e4 옆면 가열 정육면체 가운데 가장 큰 것입니다: `"direct"`는
  미지수 68,981개(n = 12), `"gmres"`는 154,457개(n = 16). n = 20에서 `"gmres"` 풀이는 113분 뒤에도 수렴하지 않았습니다(선형
  풀이가 반복 한도 1,000에 닿음). 전처리의 반복 수가 n과 함께 늘어나므로([검증](#검증) 참고) n = 16보다 고운 메시는 제공하지
  않습니다.
- **열 경계층.** 열 경계층 경고는 벽 셀의 두께만 L Ra^(-1/4)와 비교합니다. 벽 셀이 이를 통과한 메시도 벽 열이 몇 퍼센트
  벗어날 수 있습니다: Ra 1e5에서 옆면을 데운 정육면체는 n = 8에서 3.0 %, 가로 8개·벽을 따라 16개 셀에서 2.4 % 낮았고, 둘
  다 경고가 없었습니다(G13, 등록했으나 미충족).
- **SUPG.** tau를 늦추므로 SUPG에서는 수렴 근처에서 Newton이 2차가 아닙니다. 그래도 허용오차까지 수렴합니다.
