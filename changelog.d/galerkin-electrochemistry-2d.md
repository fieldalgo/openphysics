# Added

## English

- `galerkin`: **2D electrochemical current distributions** in dilute electrolytes, galerkin's first electrochemistry.
  - **The module.** `galerkin.electrochemistry` solves:
    - primary and secondary distributions in an Ohmic electrolyte, with Butler–Volmer or linearised electrode kinetics (`solve_secondary_current_distribution`);
    - tertiary distributions with Nernst–Planck transport and electroneutrality, or diffusion with a supporting electrolyte (`solve_tertiary_current_distribution`). They take reaction orders, bulk, concentration, potential and flux boundaries and volumetric sources, steady or backward Euler.
  - **Method.** P1 for every unknown and one Newton solve with the exact Jacobian and a line search from the bulk state. Boundary currents and species rates come from the residual. 1D problems run on one-element-high strips.
  - **Validation.** Nine cases were registered before the code, with closed forms and scalar roots as references and no material data. All their criteria are met, with orders 2.00 in h and 1.00 in t:
    - the primary distribution between eccentric cylinders;
    - the secondary distribution on an annulus (linear and Butler–Volmer);
    - the Butler–Volmer curve with its linear and Tafel limits;
    - the limiting current with supporting and with binary electrolyte (migration);
    - the Cottrell transient;
    - conservation;
    - a 2D manufactured solution.
  - **Registered, not met.** Injection j6, electroneutrality written with |z|: it equals the correct form for every two-ion electrolyte. A two-anion test, added afterwards, now catches it.

  `physmat` adds `concentration`, `diffusion_coefficient`, `species_flux`, `species_rate_per_depth`, `species_source_density`, `exchange_current_density`, the anodic and cathodic transfer coefficients, `charge_number` and `equilibrium_potential`, and an api place for `electrode_potential`. [2D electrochemical current distributions](docs/packages/galerkin/electrochemistry.md).

## 한국어

- `galerkin`: 희석 전해질의 **2D 전기화학 전류 분포**. galerkin의 첫 전기화학 기능입니다.
  - **모듈.** `galerkin.electrochemistry`가 푸는 것:
    - 옴 전해질의 1차·2차 분포. Butler–Volmer 또는 선형화 전극 반응을 씁니다(`solve_secondary_current_distribution`);
    - 전기중성 Nernst–Planck 수송, 또는 지지 전해질 확산의 3차 분포(`solve_tertiary_current_distribution`). 반응 차수, bulk·농도·전위·플럭스 경계와 부피 원천을 받고 정상 상태 또는 후진 Euler로 풉니다.
  - **방법.** 모든 미지수가 P1이고, 정확한 Jacobian과 선 탐색을 쓰는 Newton을 bulk 상태에서 한 번 풉니다. 경계 전류와 화학종 유량은 잔차에서 얻습니다. 1D 문제는 높이 한 요소의 띠에서 풉니다.
  - **검증.** 아홉 사례를 코드보다 먼저 등록했습니다. 기준은 닫힌 꼴과 스칼라 근이고 재료 데이터는 쓰지 않습니다. 모든 기준을 충족했고, 차수는 h에서 2.00, t에서 1.00입니다:
    - 편심 원통 사이 1차 분포;
    - 원환의 2차 분포(선형, Butler–Volmer);
    - Butler–Volmer 곡선과 선형·Tafel 극한;
    - 지지 전해질과 이원 전해질(이동)의 한계 전류;
    - Cottrell 과도;
    - 보존;
    - 2D 제조해.
  - **등록, 미충족.** 주입 j6(|z|로 쓴 전기중성)입니다. 이온이 둘인 모든 전해질에서 올바른 식과 같습니다. 나중에 더한 음이온 두 개 시험이 이제 이를 잡습니다.

  `physmat`에 `concentration`, `diffusion_coefficient`, `species_flux`, `species_rate_per_depth`, `species_source_density`, `exchange_current_density`, 양극·음극 전달 계수, `charge_number`, `equilibrium_potential`를 더하고 `electrode_potential`에 api 자리를 더합니다. [2D 전기화학 전류 분포](packages/galerkin/electrochemistry.md).
