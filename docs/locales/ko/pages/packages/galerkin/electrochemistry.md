# 2D 전기화학 전류 분포

[English](../../../../../packages/galerkin/electrochemistry.md) | **한국어**

`galerkin.electrochemistry`는 희석 전해질에서 1차, 2차, 3차 전류 분포를 계산합니다. 희석 화학종 수송(전기중성을
둔 Nernst–Planck, 또는 지지 전해질에서의 확산)과 Butler–Volmer 전극 반응을 P1 삼각형에서 풉니다. 입력은 SI이고,
평면 결과는 깊이 1 m당 값입니다.

```python
from galerkin import electrochemistry as ec
```

전지 셀, 다공성 전극, 유동, 농후 용액, 이중층(Poisson–Nernst–Planck), 균일 반응, 온도 의존성, 한 전극에서의 여러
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

**옴 전해질**(`solve_secondary_current_distribution`): 농도가 균일한 ∇·(−κ ∇φ) = 0입니다.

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
- 전극(`electrodes`);
- bulk 경계(`bulk`: 모든 화학종의 농도와 선택적으로 전위를 가진 `ElectrolyteBulk`. 값은 수 또는 점의 콜백).
  Nernst–Planck에서는 값이 1e-12까지 전기중성이어야 합니다;
- 지정 농도(`prescribed_concentration`, 지지 전해질 모드 전용);
- 지정 전위(`prescribed_electric_potential`). 1차 분포 전극이나 기준이 됩니다;
- 지정 화학종 플럭스(`inward_species_flux`, 전해질로 들어가면 양수).

**이산화.**
- **필드:** 모든 미지수가 P1입니다. 전극 항은 변마다 3점 Gauss 구적, 원천은 변 중점 규칙을 씁니다.
- **Newton:** 정확한 Jacobian과 희소 LU로 단일 Newton을 한 번 풉니다. 역추적 선 탐색은 잔차 노름이 줄 때까지 걸음을
  반으로 줄이며, 최대 30번입니다. 시작은 bulk 상태이고 시간에서는 이전 단계 상태입니다. 가한 전위에서 연속법은
  쓰지 않습니다.
- **수렴:** 식 블록마다 잔차가 상쇄 전 항 크기(|K||c|, 이동·저장 항)에 대해 1e-10 이하이면 풀이를 받아들입니다.
  50번 반복 안에서, 반복마다 10배씩 줄어드는 동안은 1e-13까지 더 반복합니다. 그렇지 못하면 잔차 이력과 함께
  `ElectrochemistryConvergenceError`를 냅니다.
- **시간:** 후진 Euler이며, 전위는 대수 변수입니다.
- **경계 전류와 화학종 유량:** 구속 절점의 잔차에서 얻습니다(일관 플럭스). 그래서 풀이 허용 오차까지 영역과
  균형을 이룹니다.

## API

| 이름 | 내용 |
|---|---|
| `solve_secondary_current_distribution(mesh, *, electrical_conductivity, temperature, electrodes=None, prescribed_electric_potential=None)` | 1차, 2차 분포 |
| `solve_tertiary_current_distribution(mesh, *, species, temperature, bulk, electrodes=None, transport="nernst-planck", electrical_conductivity=None, prescribed_concentration=None, prescribed_electric_potential=None, inward_species_flux=None, species_source_density=None, initial_concentration=None, time=None)` | 3차 분포. 정상 상태, 또는 `time`에 걸친 후진 Euler |
| `Species(name, charge_number, diffusion_coefficient)` | 용존 화학종(키워드 전용) |
| `ElectrodeReaction(electrode_potential, exchange_current_density, anodic_transfer_coefficient=0.5, cathodic_transfer_coefficient=0.5, equilibrium_potential=None, electrons=1, stoichiometry, anodic_orders, cathodic_orders, reference_concentration, kinetics="butler-volmer")` | 전극 반응 하나(키워드 전용) |
| `ElectrolyteBulk(concentration, electric_potential=None)` | bulk 경계(키워드 전용) |
| `CurrentDistributionResult` | 아래 필드 |
| `TransientCurrentDistributionResult` | `time`과 `states`에 시각마다 `CurrentDistributionResult` 하나. 0번은 초기 상태 |

`CurrentDistributionResult` 필드:
- `electric_potential`: (N,) V.
- `concentration`: 화학종 이름 → (N,) mol/m³, 소거한 화학종 포함.
- `inward_current_per_depth`: 변 태그 → 전해질로 들어가는 A/m.
- `inward_species_rate_per_depth`: 변 태그 → {화학종 이름 → 전해질로 들어가는 mol/(m s)}.
- `inward_current_density`: 변 태그 → (절점 번호, A/m²). 반응 전극에서는 절점의 i_n, 지정 전위 태그에서는 잔차를
  집중 변 길이로 나눈 값입니다.
- `iteration_count`와 `relative_residual`.

배열은 읽기 전용이고 `.units`가 필드마다 단위를 줍니다. 물리량에 `str`을 주면 `TypeError`입니다.

**1D 문제**는 높이 한 요소의 띠(`rectangle_mesh(L, h, nx, 1)`)에서 풉니다. 위아래가 절연이면 해가 y에 의존하지
않으므로 띠의 오차가 곧 1D 이산화 오차입니다. 별도 1D 풀이기는 없습니다.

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

## 한계

- **희석 용액만:** 활동도 계수, 농후 용액 수송, 이중층이 없습니다.
- **전극마다 반응 하나**이며, 주어진 원천 말고는 균일 반응이 없습니다.
- **이산화:** 상류화 없는 P1 Galerkin입니다. 요소당 전위 강하가 f⁻¹보다 크게 이동이 지배하는 경우는 촘촘한 메시가
  필요할 수 있습니다.
- **닫힌 셀:** bulk 경계가 없는 셀은 여기서 정상해가 없습니다. bulk 경계나 과도 실행을 쓰세요.
- **평면 2D만.**
