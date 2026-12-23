# 2D 전기화학 전류 분포

[English](../../../../../packages/galerkin/electrochemistry.md) | **한국어**

`galerkin.electrochemistry`는 희석 전해질에서 1차, 2차, 3차 전류 분포를 계산합니다. 희석 화학종 수송(전기중성을
둔 Nernst–Planck, 또는 지지 전해질에서의 확산)과 Butler–Volmer 전극 반응을 P1 삼각형에서 풉니다. 전극은 경계
변에 두거나 메시 영역의 다공성 전극으로 두며, 주어진 속도에 의한 대류도 다룹니다. 입력은 SI이고, 평면 결과는 깊이 1 m당 값입니다.

```python
from galerkin import electrochemistry as ec
```

전지 셀(고체상 확산, P2D), 유동 풀이(유동은 주어짐), 농후 용액, 이중층(Poisson–Nernst–Planck), 균일 반응, 온도 의존성, 한 전극에서의 여러
반응, 축대칭 모형과 3D는 이 모듈 밖입니다.

## 정식화

**상수.** F = 96485.33212 C/mol, R = 8.314462618 J/(mol K)이며 2019 SI에서 정확한 값입니다. 풀이는
f = F/(R T)를 쓰고, T는 `temperature`입니다.

**수송**(`solve_tertiary_current_distribution`):
- **플럭스.** 화학종 i는 전하수 z_i, 확산 계수 D_i, 농도 c_i를 가집니다. 플럭스는
  N_i = −D_i (∇c_i + z_i c_i f ∇φ)이고, Nernst–Einstein 이동도는 D_i/(R T)입니다.
- **수지.** 화학종마다 ∂c_i/∂t + ∇·N_i = s_i, 정상 상태에서는 ∇·N_i = s_i입니다. 원천 s_i는
  `species_source_density`이며 주지 않으면 0입니다.
- **전기중성.** `transport="nernst-planck"`이면 Σ z_i c_i = 0이 `species`의 마지막 화학종을 소거합니다.
  미지수는 나머지 농도와 φ입니다. 식은 그 화학종들의 수지와 전하 보존 Σ z_i ∇·N_i = Σ z_i s_i입니다. 전류 밀도는
  i = F Σ z_i N_i이고, 전도도는 농도에서 정해집니다.
- **지지 전해질 모드.** `transport="supporting-electrolyte"`이면 모든 화학종이 확산하고(N_i = −D_i ∇c_i), 전위는
  ∇·(−κ ∇φ) = 0을 따릅니다. κ는 `electrical_conductivity`입니다.

**대류**(`advection_velocity`, 3차 분포 전용):
- **플럭스.** 모든 화학종이 주어진 속도 u로 실려 갑니다: N_i = −D_i (∇c_i + z_i c_i f ∇φ) + c_i u. 약형식은
  보존형(−∫ c_i u·∇v와 유출 항)이므로, 잔차에서 얻는 경계 유량에 이송 플럭스가 들어갑니다.
- **속도.** u는 절점에서 계산하는 점의 콜백이거나 절점 값 (N, 2)입니다. 어느 쪽이든 P1 보간을 씁니다. 유동 결과는
  메시 절점의 값으로 넘깁니다. galerkin의 Taylor–Hood 유동에서는 `velocity`의 처음 N행입니다. ∇·u = 0을 강제하지
  않으며, 결과가 이산 ∫∇·u를 보고합니다.
- **유출**(`outflow_boundaries`): 그곳에서 확산·이동 플럭스는 0이고 c u·n이 나갑니다. 유입은 `bulk`나 지정 농도
  경계입니다.
- **안정화 없음.** 평범한 P1 Galerkin입니다. 해가 변하는 곳에서는 셀 Péclet 수 Pe_K = |u_K| h_K/(2 D_min) ≤ 1에서만
  정확도를 주장합니다.
  - h_K는 삼각형의 가장 긴 변, |u_K|는 가장 큰 절점 속력, D_min은 가장 작은 유효 확산 계수입니다;
  - 결과가 가장 큰 Pe_K를 보고합니다;
  - 등급 메시는 c가 평평한 곳에서 성길 수 있으므로, 풀이는 더 큰 값을 거절하지 않습니다.
  범위 위에서는 해가 진동합니다(CV6).
- **다공성 영역.** u를 주어진 대로 씁니다. 겉보기 속도를 넘기세요.

**옴 전해질**(`solve_secondary_current_distribution`): 농도가 균일한 ∇·(−κ ∇φ) = 0입니다. κ는 스칼라이거나 메시
영역마다 값 하나(`{영역 이름: S/m}`)이며, 다공성 영역의 유효 전도도는 이렇게 들어갑니다.

**다공성 전극**(`porous_regions={영역 이름: PorousElectrode(...)}`):
- **상.** 영역은 전해질 전위 φ와 함께 전위 φ₁(결과의 `electrode_potential`)인 고체상을 가집니다. φ₁은 그 영역의
  절점에만 있는 P1 필드입니다. 자유 전해질 영역에는 φ만 있습니다. 다공성/자유 경계면에서 φ와 전해질 전류는
  연속이고, 고체는 그곳에서 절연입니다.
- **식.** a는 `specific_interfacial_area`, σ는 고체의 유효 `electrical_conductivity`입니다.
  - 고체: ∇·(−σ ∇φ₁) = −a i_n + s₁;
  - 전해질, 옴: ∇·(−κ ∇φ) = a i_n + s₂;
  - 수송이 있으면 화학종마다 ε ∂c_i/∂t + ∇·N_i = a ν_i i_n/(n F) + s_i이고, D_i 대신 (ε/τ) D_i를 씁니다.
- **반응.** i_n은 영역의 `reaction`, 곧 `electrode_potential` 없는 `ElectrodeReaction`이며 η = φ₁ − φ − U입니다.
- **수송 계수.** ε는 `porosity`로 저장 항에 곱해집니다(자유 전해질에서는 ε = 1). ε/τ는
  `effective_transport_factor`로, (0, 1]의 수로 직접 주므로 Bruggeman 지수를 내장하지 않습니다.
- **원천.** s₁, s₂는 `current_source_density`(`{"electrode": …, "electrolyte": …}`, A/m³, div i = s)이며 주지
  않으면 0입니다. 제조해를 위한 것입니다.
- **불활성 다공성 영역.** `PorousMedium(porosity, effective_transport_factor)`은 고체상 없이 분리막 기질의 수송만
  조정합니다.

**전극 반응**(외부 변 태그의 `ElectrodeReaction`). 전류 밀도 i_n은 양극 기준이며, 전류가 전극에서 전해질로 나갈
때 양수입니다.
- **Butler–Volmer**(`kinetics="butler-volmer"`):
  i_n = i_0 [Π_j (c_j/c_j,ref)^{p_j} exp(α_a f η) − Π_j (c_j/c_j,ref)^{q_j} exp(−α_c f η)].
- **선형화**(`kinetics="linear"`): i_n = i_0 (α_a + α_c) f η.
- **과전압.** η = V_e − φ − U입니다. V_e는 `electrode_potential`, U는 기준 농도에서의
  `equilibrium_potential`(기본 0 V)입니다.
- **차수와 화학량.** p_j와 q_j는 `anodic_orders`와 `cathodic_orders`, c_j,ref는 `reference_concentration`입니다.
  화학종 j는 ν_j i_n/(n F)로 전해질에 들어갑니다. ν_j는 그 `stoichiometry`(양극 반응 n = `electrons`개 전자당)입니다.
  Nernst–Planck 수송에서는 Σ z_j ν_j가 n과 같아야 합니다.
- **Nernst 일관성.** 반응 화학종의 차수가 1이면 전류 0인 전위는 f η = ln(c/c_ref)/(α_a + α_c)입니다. 이는
  α_a + α_c = n일 때만 n전자 단계의 Nernst 식과 맞습니다. 다른 계수에서는 실제 n전자 반응의 농도 과전압이 그 비율만큼
  틀립니다. 검증 사례는 구현한 관계를 확인하려고 n = 2에 α_a = α_c = 0.5를 쓰며, 실제 반응을 모형화하는 것은
  아닙니다.

**경계.** 데이터가 없는 외부 변은 절연입니다. 그 밖의 변 태그는 다음 중 하나를 가집니다.
- 전극(`electrodes`). 변마다 하나입니다. 같은 변을 가진 두 태그에 전극, 전류 밀도, 한 화학종의 플럭스, 지정 전위, bulk를 함께 줄 수 없습니다. bulk로든 아니든
  전해질 전위를 지정한 변에서는 전극과 전류 밀도가 효과가 없으므로 거부하고, bulk 변의 화학종 플럭스도 거부합니다;
- bulk 경계(`bulk`: 모든 화학종의 농도와 선택적으로 전위를 가진 `ElectrolyteBulk`. 값은 수 또는 점의 콜백).
  Nernst–Planck에서는 값이 1e-12까지 전기중성이어야 합니다;
- 지정 농도(`prescribed_concentration`, 지지 전해질 모드 전용);
- 지정 전위(`prescribed_electric_potential`). 1차 분포 전극이나 기준이 됩니다;
- 지정 화학종 플럭스(`inward_species_flux`, 전해질로 들어가면 양수);
- 전해질로 들어가는 지정 전류 밀도(`inward_current_density`, 옴 모드에서);
- 다공성 전극의 집전체(`prescribed_electrode_potential`: 영역 절점 위 태그의 고체 전위). 다른 변에서 고체는
  절연입니다;
- 유출(`outflow_boundaries`, `advection_velocity`와 함께).

지정 전위와 전류 밀도는 수이거나 점의 콜백입니다(전류 밀도는 바깥 법선도 받습니다).

**이산화.**
- **필드:** 모든 미지수가 P1입니다. 전극 항은 변마다 3점 Gauss 구적을 씁니다. 원천과 다공성 반응 a i_n은 삼각형마다
  변 중점 규칙(2차)을 쓰고, Jacobian에는 그 정확한 도함수가 들어갑니다.
- **Newton:** 정확한 Jacobian과 희소 LU로 단일 Newton을 한 번 풉니다. 역추적 선 탐색은 잔차 노름이 줄 때까지 걸음을
  반으로 줄이며, 최대 30번입니다. 시작은 bulk 상태이고 시간에서는 이전 단계 상태입니다. 가한 전위에서 연속법은
  쓰지 않습니다. 정상 풀이에서 다공성 전극마다 고체 전위는 집전체에 정한 전위(집전체 위의 평균)에서, 그것이 없는 고체(전류로
  정하거나 떠 있는 것)는 제 U에 전해질의 시작 전위를 더한 값에서 시작하므로, 과전압 0에서 시작합니다. 0 V에서 시작하면 U가
  0 V에서 먼 전극은 해에서 멀리 시작했습니다. U = 3.9 V, 집전체 3.6 V에서는 분해가 특이했고, U = 0.5–2 V는 12–41회 걸렸는데
  이제 8회입니다. 시간에 따른 실행은 주어진 초기 상태(다공 고체는 0 V)에서
  시작합니다. 첫 단계가 거기서 멈출 때만(Newton의 오류나 특이한 분해) 그 단계를 정상 풀이의 시작에서 한 번 더 풀며, 농도는 초기 상태
  그대로입니다. 전위는 대수 변수이므로 시작은 Newton이 그 단계에 닿는지만 정합니다. 결과의 `first_step_restarted`가 이를 알리고,
  두 번째로 멈추면 오류에 `first_step_restarted = True`를 달아 그대로 냅니다. 이후 단계는 앞 단계에서 시작하며, 0 V에서 수렴하던
  실행은 비트까지 그대로입니다. `first_attempt`는 첫 시도가 멈춘 까닭을 줍니다. 선 탐색의 시험 상태에서 다공 반응
  속도가 유한하지 않으면(Butler-Volmer 지수 α f η가 exp의 가장 큰 인수 709.8을 넘거나, 차수 때문에 전류가 유한하지 않게 되는 0 아래
  농도), 잔차를 모으지 않고 그 시험 상태를 버립니다. 전에 유한하지 않은 merit가 그랬듯 걸음을 반으로 줄이므로 반복 상태는
  같습니다. 유한하지 않은 값을 더하지 않으므로 numpy 경고가 나지 않습니다. 뒤따르는 멈춤은 마지막 그런 시험 상태를 밝힙니다
  ("...; the last trial ..." 또는 "...; a trial ...").
- **수렴:** 식 블록마다 잔차가 상쇄 전 항 크기(|K||c|, 이동·저장 항)에 대해 1e-10 이하이면 풀이를 받아들입니다.
  전위와 고체 전위 행은 요소 안의 차이로 K φ를 계산합니다(행 합이 정확히 0인 요소 행렬). 그래서 항 크기는
  |K||Δφ|이고, φ의 오프셋이 잔차를 반올림 속에 숨기지 않습니다. 두 전류 행 중 하나에 아직 항이 없으면(0에서 시작한
  고체), 다른 행의 크기를 씁니다. 0 V에서 먼 전위는 그 자체가 eps |φ|까지만 담기고, 전도가 이를 어떤 반복도 밑돌 수 없는
  약 eps |K| |φ|의 잔차로 바꿉니다. 그래서 이 두 크기는 같은 항의 절대 수준 반올림 바닥, 100 eps / 1e-10 곱하기 |K| |φ|(공유
  `_rounding_floor` 규칙)보다 작지 않으며, 반올림만으로는 많아야 1e-12로 읽힙니다. 두 다공성 전극을 모두 전류로 정하고 고체가
  1 V나 3.9 V 근처이면 그 바닥이 |K||Δφ|의 8.4e-10과 3e-9였고, 풀이는 받아들임 바로 위에서 멈췄습니다. 전에 수렴하던
  사례는 바뀌지 않습니다(시험의 정상·시간 호출: 비트까지 같음, 하나는 1.7e-13).
  50번 반복 안에서, 반복마다 10배씩 줄어드는 동안은 1e-13까지 더 반복합니다. 그렇지 못하면 잔차 이력과 함께
  `ElectrochemistryConvergenceError`를 냅니다.
- **시간:** 후진 Euler이며, 전위는 대수 변수입니다.
- **경계 전류와 화학종 유량:** 구속 절점의 잔차에서 얻습니다(일관 플럭스). 그래서 풀이 허용 오차까지 영역과
  균형을 이룹니다.
  - **공유 절점.** 태그가 만나는 절점에서 각 행의 잔차는 그 행을 지정하는 태그끼리만, 집중 변 길이에 따라 나눕니다.
    전류는 전위를 지정하는 태그끼리, 각 화학종의 유량은 그 화학종을 지정하는 태그끼리 나눕니다.
  - **0인 항목.** 전위를 지정하지 않는 bulk·농도 태그는 전류 0을 보고합니다(그 자연 조건). 태그는 지정하지 않는
    화학종의 유량을 0으로 보고합니다.
  - **소거한 화학종.** Nernst–Planck에서는 자기 행이 없습니다. bulk 태그와 지정 전위 태그가 지정하는 것으로 보며,
    지정 전위 태그로는 그 화학종이 전류를 나릅니다.

## API

| 이름 | 내용 |
|---|---|
| `solve_secondary_current_distribution(mesh, *, electrical_conductivity, temperature, electrodes=None, prescribed_electric_potential=None, porous_regions=None, prescribed_electrode_potential=None, inward_current_density=None, current_source_density=None)` | 1차, 2차 분포 |
| `solve_tertiary_current_distribution(mesh, *, species, temperature, bulk, electrodes=None, transport="nernst-planck", electrical_conductivity=None, prescribed_concentration=None, prescribed_electric_potential=None, inward_species_flux=None, species_source_density=None, initial_concentration=None, time=None, porous_regions=None, prescribed_electrode_potential=None, inward_current_density=None, current_source_density=None, advection_velocity=None, outflow_boundaries=None)` | 3차 분포. 정상 상태, 또는 `time`에 걸친 후진 Euler(`inward_current_density`와 `"electrolyte"` 원천은 지지 전해질 모드에서만) |
| `Species(name, charge_number, diffusion_coefficient)` | 용존 화학종(키워드 전용) |
| `ElectrodeReaction(exchange_current_density, electrode_potential=None, anodic_transfer_coefficient=0.5, cathodic_transfer_coefficient=0.5, equilibrium_potential=None, electrons=1, stoichiometry, anodic_orders, cathodic_orders, reference_concentration, kinetics="butler-volmer")` | 전극 반응 하나(키워드 전용). `electrode_potential`은 변 태그에서는 필수이고 다공성 전극에서는 주지 않음 |
| `PorousElectrode(specific_interfacial_area, electrical_conductivity, reaction, porosity=1.0, effective_transport_factor=1.0)` | 다공성 전극 영역(키워드 전용) |
| `PorousMedium(porosity=1.0, effective_transport_factor=1.0)` | 불활성 다공성 영역, 수송만(키워드 전용) |
| `ElectrolyteBulk(concentration, electric_potential=None)` | bulk 경계(키워드 전용) |
| `CurrentDistributionResult` | 아래 필드 |
| `TransientCurrentDistributionResult` | `time`과 `states`에 시각마다 `CurrentDistributionResult` 하나. 0번은 초기 상태 |

`CurrentDistributionResult` 필드:
- `electric_potential`: (N,) V.
- `electrode_potential`: (N,) V, 고체 전위 φ₁. 다공성 전극 밖에서는 NaN, 다공성 전극이 없으면 `None`.
- `concentration`: 화학종 이름 → (N,) mol/m³, 소거한 화학종 포함.
- `inward_current_per_depth`: 변 태그 → 영역으로 들어가는 A/m. 전해질 전류에 집전체의 고체 전류를 더한 값이며,
  `inward_current_density` 태그에서는 지정한 합계입니다.
- `inward_species_rate_per_depth`: 변 태그 → {화학종 이름 → 전해질로 들어가는 mol/(m s)}.
- `inward_current_density`: 변 태그 → (절점 번호, A/m²). 반응 전극에서는 절점의 i_n, 지정 전위 태그에서는 잔차를
  집중 변 길이로 나눈 값입니다.
- `faradaic_current_per_depth`: 다공성 전극 영역 → A/m, a i_n의 적분(양극 기준 양수: 고체에서 전해질로).
- `maximum_cell_peclet_number`와 `volumetric_flow_rate_per_depth`(이산 ∫∇·u, m²/s): 속도가 있을 때, 아니면
  `None`. 유출 태그에서 `inward_species_rate_per_depth`는 −∫ c_i u·n입니다.
- `iteration_count`와 `relative_residual`.
- `rounding_floor_excess`: 전류 행 묶음마다(`electric_potential`, 전해질의 행; `electrode_potential`, 다공성 고체의 행) 해에서
  절대 수준 항의 반올림 바닥을 그 행들 자신의 크기로 나눈 값. 1보다 크면 바닥이 크기를 정했습니다. `warnings`:
  `_rounding_floor.WARN_EXCESS`(1e6, 부력 엔진과 같은 문턱)를 넘으면 "rounding limits the resolution: ..." 메시지가 전위 차이와
  다공성 전극을 밝히며, 차이는 대략 eps |φ| / Δφ까지 풀립니다. 두 전극을 전류로 정하고 U = 3.9 V이면 3055이고 경고가 없으며,
  같은 전지에 고체가 1e6 S/m이면 3.05e7이고 경고가 납니다.

배열은 읽기 전용이고 `.units`가 필드마다 단위를 줍니다. 물리량에 `str`을 주면 `TypeError`입니다.

**1D 문제**는 높이 한 요소의 띠(`rectangle_mesh(L, h, nx, 1)`)에서 풉니다. 위아래가 절연이면 해가 y에 의존하지
않으므로 띠의 오차가 곧 1D 이산화 오차입니다. 별도 1D 풀이기는 없습니다. 부피 반응이 있으면 셀을 정사각형으로
둡니다(h = L/nx). 높이를 고정한 띠에서는 nx가 커질수록 셀이 폭보다 높아집니다. 그러면 대각선 때문에 아래와 위
절점 값이 달라졌고, EP1에서 η 오차가 1차로 수렴했습니다.

## 검증

사례, 기준, 문턱값은 코드보다 먼저 등록했습니다. 기준은 닫힌 꼴이거나, 닫힌 꼴 관계의 스칼라
근(`scipy.optimize.brentq`)입니다. `tests/galerkin/electrochemistry_cases.py`에 다음 문헌의 식으로 직접 썼습니다.
- J. Newman, K. E. Thomas-Alyea, *Electrochemical Systems*, 3판(Wiley, 2004): 이원 전해질, Wagner 수와 전류 분포,
  Nernst 확산층의 한계 전류;
- A. J. Bard, L. R. Faulkner, *Electrochemical Methods*, 2판(Wiley, 2001): Cottrell 식과 Butler–Volmer 식;
- 편심 원통에는 쌍극 좌표.

참조 도구나 재료 데이터는 쓰지 않습니다. 매개변수는 척도 없는 값이고 검사는 무차원 묶음을 비교합니다.

`tests/galerkin/test_electrochemistry.py`가 모든 문턱값을 확인하며, EC6은 slow입니다. 아래 결과는 2026-12-22에
이 페이지를 더하는 코드로 쟀습니다(Linux x86-64, Python 3.12, `OPENBLAS_CORETYPE=Haswell`). 같은 시험이
`SkylakeX`에서도 통과합니다. 차수는 마지막 두 단계의 오차 비의 log2이며, 단계마다 h가 절반입니다.

| Id | 사례 | 기준 | 측정 |
|---|---|---|---|
| EC1 | 편심 원통 사이 1차 분포(쌍극 닫힌 꼴, 사상한 원환, 64 × 512까지 4단계) | 전체 전류 ≤ 1e-3, 차수 ≥ 1.8; 전위 L2 ≤ 1e-3, 차수 ≥ 1.8; 전극 전류 밀도 L2 ≤ 2e-2, 차수 ≥ 1.0; 최대/최소 비 1e-2 이내 | 8.5e-5, 차수 2.00; 4.7e-5, 차수 2.00; 9.2e-5, 차수 2.00; 5.0e-5: 충족 |
| EC2 | 선형 반응 2차 분포, 동심 원환, Wa = 0.1, 1, 10(닫힌 꼴) | 전체 전류 ≤ 1e-3, 차수 ≥ 1.8 | 2.0e-5, 5.9e-6, 4.3e-6, 차수 2.00: 충족 |
| EC3 | 원환의 Butler–Volmer, α_a = 0.3, α_c = 0.7, f V = ±0.1, ±1, ±10(스칼라 근) | 전체 전류 ≤ 1e-3, 차수 ≥ 1.8; Newton ≤ 50 | 최대 1.9e-5, 차수 2.00; 3–9회: 충족 |
| EC4 | 1D 띠의 Butler–Volmer(스칼라 근) | f V ∈ [−20, 20]의 40개 전위 ≤ 1e-8, f V = 0에서 \|i\|/i_0 ≤ 1e-8; 선형 극한 ≤ 2e-3; Tafel 기울기 α_a, α_c 1e-3 이내 | 8.6e-12, 0; 1.0e-4; 0.30001, 0.70001: 충족 |
| EC5a | Nernst 층 한계 전류, 지지 전해질(스칼라 근) | 29개 전위 ≤ 1e-4, f V = 0에서 \|i\|/\|i_lim\| ≤ 1e-4; f V = −40에서 0.999 ≤ i/i_lim ≤ 1 + 1e-6; 농도 분포 ≤ 1e-4 | 4.4e-11, 0; 0.99999997; 1.5e-14: 충족 |
| EC5b | 한계 전류, 이동이 있는 이원 전해질(z₊ = 2, z₋ = −1) | EC5a와 같음; f V = −2에서 차수 ≥ 1.8; 전위 분포 f\|Δφ\| ≤ 1e-3 | 7.5e-5, 0; 0.999999; 3.3e-9; 차수 2.00; 1.3e-6: 충족 |
| EC6 | Cottrell 과도(dt ∝ h²) | T와 T/4에서 결합 차수 ≥ 1.8; T에서 ≤ 1e-3, T/4에서 ≤ 2e-3; 시간 차수 ≥ 0.9 | 2.00, 2.00; 9.1e-5, 3.6e-4; 1.00: 충족 |
| EC7 | 보존 | 단계마다 물질 ≤ 1e-10; 전하 균형 ≤ 1e-9(EC1, EC3, EC9); 전기중성 ≤ 1e-12 | 1.2e-12; 2.6e-13; 0: 충족 |
| EC8 | 2D 제조해, 전기중성 이원 Nernst–Planck, 128²까지 | c, φ L2 ≤ 1e-3, 차수 ≥ 1.8; H1 차수 ≥ 0.9 | 2.4e-5, 1.5e-4, 차수 2.00; 1.00, 1.00: 충족 |

**결함 주입.** 모두 풀이기의 임시 사본에서 했습니다.
- 등록한 검사가 잡은 것: 이동 항 제거(EC5b), 양극 부호 반전(EC4a), α_a·α_c 교환(EC4c), 명시적 화학종 플럭스(EC6),
  잔차 대신 요소 기울기로 얻은 전극 전류(EC7a, EC6의 보존 검사), 음극 항의 농도 인자 제거(EC5a).
- 등록하지 않은 추가 주입: 저장 항 없는 정상 잔차로 얻은 경계 유량. 등록한 기울기 꼴 대신 먼저 돌렸고, 그 뒤 등록한
  꼴을 등록대로 돌렸습니다. EC7a가 잡습니다.

| Id | 사례 | 기준 | 측정 |
|---|---|---|---|
| j6 | \|z_i\|로 쓴 전기중성 | EC5b 또는 EC7c가 실패 | **둘 다 통과: 등록, 미충족.** 이온이 둘인 전해질에서는 \|z_i\|/\|z_S\|가 −z_i/z_S와 같고, 등록한 사례는 모두 이온이 둘입니다. |

등록한 주입 실행 뒤의 사후 분석: 음이온이 둘인 사례(z = 2, −1, −1)에서는 이 결함이 바로 드러납니다. 전기중성
잔차가 최대 농도의 0.4입니다. 이제 `test_electroneutrality_with_two_anions`가 이를 지키지만, j6을 다시 판정하지는
않습니다.

사후 분석: 이온 셋(z = +2 반응, +1과 −2 불활성)의 Nernst 층을 닫힌 꼴과 비교합니다. 닫힌 꼴은 불활성 이온의 Boltzmann
분포와 φ로 적분한 반응 플럭스로 얻습니다. f V = −4, −1, 1에서 nx = 128의 전류 오차는 2.1e-8, 2.4e-10, 2.0e-10이고
차수는 2.00입니다(`test_three_ion_nernst_layer`).

**EC9(보고).** 1 × 0.5 mm 셀에 EC5b와 같은 이원 전해질이 있습니다.
- **구성:**
  - 음극은 바닥의 x ∈ [0.25, 0.75] mm, 양극은 윗면이며 둘 다 Butler–Volmer입니다;
  - 닫힌 셀은 염의 양을 고정하지 않으면 정상해가 없으므로 왼쪽 벽에 bulk 농도를 둡니다. 나머지 벽은 절연입니다.
- **음극 전류**(f V = −2, −5, −10, nx = 32, 64, 128):
  - −7.333, −7.331, −7.330 mA/m;
  - −21.44, −21.42, −21.42 mA/m;
  - −59.99, −59.87, −59.84 mA/m.
- **Newton:** 4, 5, 7회.
- **전류 밀도**는 음극 양 끝에서 가장 크며, 세 전위에서 끝/중앙 비는 1.06, 1.14, 1.53입니다.

### 다공성 전극(EP1–EP6)

사례, 기준, 문턱값은 다공성 전극 코드보다 먼저 등록했습니다.

**기준.** 이 검증을 위해 유도했고 `tests/galerkin/porous_electrode_cases.py`에 썼습니다. 코드보다 먼저 각각을
`scipy.integrate.solve_bvp`와 대조했습니다. 선형 사례는 고전적인 Newman–Tobias 다공성 전극이고, Tafel 사례는 tan
꼴 분포입니다.

**1D 전극**은 x ∈ [0, L]입니다.
- x = 0은 분리막 쪽입니다. 전해질이 전류 I를 받아들이고, 고체는 절연입니다;
- x = L은 집전체입니다. φ₁ = 0이고, 전해질은 절연입니다.

**실행.** `tests/galerkin/test_porous_electrode.py`가 모든 문턱값을 확인하며, slow로 표시한 것은 없습니다. 결과는
2026-12-22에 이를 더하는 코드로 쟀습니다(Linux x86-64, Python 3.12, `OPENBLAS_CORETYPE=Haswell`과 `SkylakeX`). 두
설정 모두에서 모든 기준이 성립하며, 아래 수치는 Haswell 것입니다. 1D 사례는 정사각형 셀 한 줄에서 nx = 16 … 256,
2D 사례는 단위 정사각형에서 8² … 128²로 풉니다.

| Id | 사례 | 기준 | 측정 |
|---|---|---|---|
| EP1 | 선형 반응, η = A cosh(νx/L) + B sinh(νx/L); ν = 0.5, 2, 10 × σ/κ = 0.1, 1, 10 | η 최대 ≤ max\|η\|의 1e-3, 차수 ≥ 1.8; φ₂(0) ≤ 1e-4, 차수 ≥ 1.8; ∫ a i_n = −I, 1e-9까지 | 최대 1.5e-4, 차수 ≥ 1.97; 최대 3.2e-5, 차수 ≥ 1.98; 3.7e-12: 충족 |
| EP2 | Tafel 극한(σ/κ = 1e8, f η ≤ −20.9), i₂ = K tan(βK(L − x)); δ = 1, 10 | f max\|η_h − η\| ≤ 1e-3, 차수 ≥ 1.8; i₂ ≤ I의 1e-3 | 5.1e-6, 1.6e-4, 차수 2.00, 1.97; 8.6e-7, 3.3e-5: 충족 |
| EP3 | 분리막(κ_s = 3κ, L_s = L)과 ν = 2, σ/κ = 1인 EP1 전극 | EP1과 같음; 경계면의 φ₂ ≤ 1e-4 | 6.2e-6, 차수 2.00; 1.7e-6, 차수 2.00; 2.2e-6: 충족 |
| EP4 | 전류 분배와 보존(EP1–EP3, EP5) | 잔차로 얻은 집전체 전류와 ∫ a i_n이 각각 1e-9까지 I와 같음; EP5의 두 상 수지 1e-9까지 | 1.4e-11; 2.3e-16: 충족 |
| EP5 | 2D 제조해, 2차, Butler–Volmer(α_a = 0.4, α_c = 0.6, f\|η\| 약 4까지) | φ₁, φ₂ L2 ≤ 1e-3, 차수 ≥ 1.8; H1 차수 ≥ 0.9 | 5.1e-5, 8.5e-6, 차수 2.00; 1.00, 1.00: 충족 |
| EP6a | 자유층과 다공층을 직렬로 지나는 확산, ε/τ = 0.1, 0.5 | 플럭스 ≤ 1e-9 | 9.1e-13, 2.7e-13: 충족 |
| EP6b | 2D 제조해 Nernst–Planck, 이온 셋(z = +2 반응, −1, −1 소거), ε = 0.4, ε/τ = 0.25, φ₁과 결합한 Butler–Volmer | 모든 미지수 L2 ≤ 1e-3, 차수 ≥ 1.8; H1 차수 ≥ 0.9 | 최대 1.4e-4(φ₂), 차수 2.00; 1.00: 충족 |
| EP6c | EP6b 이온의 과도 다공성 전극, 집전체를 −50 mV로 계단 변화, 128단계 | 단계마다 Δ∫ε c_i − dt (유입 + 반응 원천) ≤ ∫ε c_i의 1e-10 | 4.6e-16(c_M 10 % 감소): 충족 |
| EP6d | 모든 EP6 실행의 전기중성 | max\|Σ z c\| ≤ 1e-12 max c | 0: 충족 |

**EP5, EP6b 구성.** φ₁은 고체가 절연인 두 변에서 법선 도함수가 0이 되도록 골랐습니다. 그래서 그곳의 제조
플럭스는 0이고, 나머지 두 변은 φ₁을 지정합니다. 전해질은 두 변에 Dirichlet 값, 나머지 두 변에 제조 플럭스를
둡니다. EP5의 EP4는 주어진 원천을 풀이기가 문서로 밝힌 규칙(삼각형마다 변 중점 규칙, 변마다 3점 Gauss)으로
적분합니다.

**결함 주입.** 모두 풀이기의 임시 사본에서 했고, 모두 등록한 검사가 잡았습니다.
- 고체 식의 반응 원천 부호 반전(EP4; 수지가 I의 2.0만큼 어긋남);
- 1/σ 제거, σ가 유한한데 고체를 등전위로 취급(σ/κ = 0.1의 EP1; η 오차 0.07–0.97);
- 확산 계수에 ε/τ 미적용(EP6a);
- 저장 항에서 ε 누락(EP6c);
- 고체 필드를 모든 절점에 두고 분리막에서도 고체 식과 반응을 조립(EP3; η 오차 0.94);
- \|z_i\|로 쓴 전기중성(EP6b, EP6d). 소거한 이온이 다른 이온과 부호가 같아서 여기서는 실패합니다.

### 대류(CV1–CV6)

사례, 기준, 문턱값은 대류 코드보다 먼저 등록했습니다. 역시 코드보다 먼저 쓴 개정 1이 두 가지를 바꿨습니다.
- CV1은 농도 분포를 기준으로 삼고, 플럭스 차수 조건은 하한 위에서만 적용합니다;
- CV3는 Pe_L = 1e4로 옮기고 상류에 절연 벽을 둡니다. 등록한 유입 모서리에서는 평균 플럭스가 발산하기 때문입니다.

**기준**(`tests/galerkin/convection_cases.py`에 씀):
- 1D 관통 흐름 분포 c = c_b (1 − e^{−Ux/D})/(1 − e^{−Pe})와 그 플럭스 U c_b/(1 − e^{−Pe});
- Lévêque 평균 플럭스 (3/2) D c_b (γ/(9DL))^{1/3}/Γ(4/3)(Pe_L → ∞의 점근해);
- 제조해 하나.

**실행.** `tests/galerkin/test_electrochemistry_convection.py`가 모든 문턱값을 확인하며, CV3(가장 촘촘한 단계 110만
절점, 약 2분, 8 GB)는 slow입니다. 결과는 2026-12-22에 이를 더하는 코드로 쟀습니다(Linux x86-64, Python 3.12,
`OPENBLAS_CORETYPE=Haswell`과 `SkylakeX`). 두 설정의 판정이 같습니다.

| Id | 사례 | 기준 | 측정 |
|---|---|---|---|
| CV1 | 전극으로 가는 1D 관통 흐름, Pe = 1, 10, 50; nx = n₀·{1, 2, 4, 8}, n₀ = max(8, Pe), 최대 Pe_K ≤ 0.71 | 분포 ≤ 1e-3, 차수 ≥ 1.8; 플럭스 ≤ 1e-4, 둘째로 촘촘한 단계 오차가 1e-10을 넘으면 차수 ≥ 1.8 | 2.6e-6, 5.1e-4, 5.1e-4, 차수 2.09; 1.2e-5, 5.9e-7, 차수 2.00, 1.99; Pe = 50의 플럭스 오차는 2.0e-13(반올림)이라 차수 없음: 충족 |
| CV1 | 단조성, 모든 절점에서 0 ≤ c_h ≤ c_b | 정확히 | **등록, 미충족**: Pe = 50, nx = 400에서 한 절점이 c_b + 1.20e-13. Pe = 1, 10의 모든 단계와 Pe = 50의 nx = 50–200은 정확히 단조입니다. |
| CV2 | 2D 제조해 Nernst–Planck, 이온 셋(z = +2, −1, −1 소거), 가장 성긴 단계(U₁)와 가장 촘촘한 단계(U₂)에서 최대 Pe_K = 1인 발산 없는 소용돌이 | 모든 미지수 L2 ≤ 1e-3, 차수 ≥ 1.8; H1 차수 ≥ 0.9 | U₁: 최대 1.6e-4, 차수 2.00; H1 1.00. U₂: 최대 2.7e-4, 차수 2.00; H1 ≥ 1.00: 충족 |
| CV3 | Lévêque, Pe_L = 1e4, 상류 L/2의 절연 벽, H = 10 δ; 세 단계 모두 y ≤ 3δ 안에서 Pe_K ≤ 0.96 | 평균 플럭스가 Lévêque의 3e-2 이내; 마지막 두 단계 변화 ≤ 1e-2 | +4.05e-3(단계별 4.06e-3, 4.05e-3, 4.05e-3); 4.7e-6: 충족 |
| CV4 | 대류가 있는 보존, 128단계: Pe = 10의 과도 CV1과, 유출이 있는 CV3 수로(Pe_L = 1e3) | 단계마다 양의 1e-10 이하 | 1.8e-15, 2.3e-16: 충족 |
| CV5 | galerkin 정상 Navier–Stokes(Taylor–Hood, P1 절점 값)의 Poiseuille 속도 대 콜백으로 준 포물선, Pe_L = 1e3의 CV3 형상 | 전극 전류 1e-9 이내 | 1.4e-13(속도 1.6e-12 이내): 충족 |

**CV1 단조성.**
- **원인.** 조립한 행렬 성분의 반올림입니다. 사후 검사의 결과입니다.
  - 같은 문제를 다른 단위 척도(L, D) 넷으로 풀면 정확히 단조입니다;
  - 다른 열 순서로 다시 풀어도 같은 초과가 나옵니다;
  - 잔차를 long double로 다듬어도 같은 초과(4.5e-13, 반올림된 행렬의 정확한 해)가 나옵니다.
- **다음 조치.** 계획 없음: 기준은 정확한 채로 둡니다.
- **시험.** 기준이 성립하는 곳에서는 정확한 기준을 그대로 확인합니다. 그 한 단계에서는 잰 초과를 출력하고, 사후에 정한
  c_b의 1e-12 상한만 확인합니다. 이 상한은 등록 기준이 아니며, 다른 플랫폼의 반올림은 초과를 바꿀 수 있습니다.
- **여유.** Pe = 50의 nx = 50, 100, 200은 c_b의 0, 4.4e-16, 5.6e-16(ulp 수준) 차이로 정확한 기준을 지킵니다. Pe = 1, 10은
  적어도 6.0e-6 차이로 지킵니다.

**CV3 국소 플럭스(보고).** 첫 줄의 국소 플럭스 D c_h(x, y₁)/y₁은 y₁에서 1차입니다. Lévêque x^{−1/3} 법칙에 대한
비는 x/L = 0.01, 0.1, 0.5, 1에서 1.007, 0.990, 0.997, 1.001입니다.

**CV6(보고).** Pe = 200√2의 CV1에서 최대 Pe_K는 2, 5, 20입니다(nx = 100, 40, 10). Galerkin 진동은 넘침으로 나타납니다:
max c_h/c_b = 1.25, 1.82, 2.49. 최솟값은 전극에서 0으로 남으므로, 등록에서 예상한 min c_h < 0은 이 사례에서
나타나지 않습니다.

**결함 주입.** 모두 풀이기의 임시 사본에서 했고, 모두 등록한 검사가 잡았습니다.
- 이송 플럭스 부호 반전(CV1; 분포 오차 0.24–1.0);
- 유출 항 제거(CV4; 수로가 단계마다 3.7e-2 어긋남);
- 절점 값으로 준 속도의 x, y 성분 교환(CV5; 전류가 1.0만큼 다름);
- 비보존형 이송: 부피에 ∫(u·∇c) v, 유출 항 없음(CV4; 띠가 4.3e-2 어긋남). CV4의 속도는 요소마다 발산이 0이라 두 꼴이
  모든 자유 절점에서 같은 식을 주고, 필드는 반올림만큼만 움직입니다(c_b의 1.9e-15, 6.7e-15). 결함은 Dirichlet 태그의
  유량을 통한 회계 결함으로 잡힙니다. 사후 보고: 이산 발산이 0이 아닌 u = (γy(1 + 0.5(x + L/2)/L), 0)의 CV4 수로에서는
  결함이 필드를 0.11 c_b 움직이고 수지를 깨뜨립니다(단계마다 9.2e-4, 결함이 없으면 3.5e-16);
- 이송이 있을 때 이동 항 제거(CV2). 이동 항이 없으면 φ가 전하 식에서 빠져, Jacobian이 정확히 특이해 풀이가
  멈춥니다.

## 한계

- **희석 용액만:** 활동도 계수, 농후 용액 수송, 이중층이 없습니다.
- **전극마다 반응 하나**이며, 주어진 원천 말고는 균일 반응이 없습니다.
- **이산화:** 상류화 없는 P1 Galerkin입니다. 요소당 전위 강하가 f⁻¹보다 크게 이동이 지배하는 경우는 촘촘한 메시가
  필요할 수 있습니다.
- **닫힌 셀:** bulk 경계가 없는 셀은 여기서 정상해가 없습니다. bulk 경계나 과도 실행을 쓰세요.
- **다공성 전극:**
  - 영역마다 반응 하나;
  - 입자 안의 고체상 확산 없음(P2D 전지 모형 없음);
  - 유효 전도도와 ε/τ는 주어지며, 미세구조에서 유도하지 않음;
  - 집전체를 지정하지 않은 곳에서 고체는 절연.
- **대류:**
  - 안정화가 없으므로 Pe_K ≤ 1이고 해가 변하는 곳에서만 정확합니다;
  - 속도는 주어지며, 풀거나 되먹이지 않습니다;
  - 전단 흐름 속 전극의 앞전 근처에서 Lévêque 플럭스는 적분 가능하지만 x^{−1/3}로 특이합니다. 메시를 그 변 쪽으로
    촘촘히 하세요. 전극이 bulk 농도를 가진 경계에서 바로 시작하면 모서리에서 농도가 뛰고, 전체 플럭스가 세분할수록
    로그로 발산합니다. CV3처럼 상류에 절연 벽을 두세요.
- **평면 2D만.**
