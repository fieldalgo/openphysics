# refsol.piezoelectric — 선형 압전 정역학 닫힌 꼴

[English](../../../../../packages/galerkin-refsol/piezoelectric.md) | **한국어**

[galerkin-refsol 개요](overview.md)

선형 압전 솔버를 판정할 기준해입니다. 다루는 사례는 옆이 구속된 두께 모드 판, 균일 평면 변형률 조각, 제조해
평면 변형률입니다. 두께 모드 공진은 보고용 값으로 돌려줍니다. 솔버와 독립으로 유도했습니다.

**구성 법칙(e 꼴).** `sigma = c^E S − e^T E`, `D = e S + epsilon^S E`.

- S는 공학 전단(gamma = 2 eps_ij)을 쓰는 Voigt 변형률이며, 재료 축 기준 xx, yy, zz, yz, xz, xy 순서입니다. 분극
  축은 재료 축 3입니다.
- 입력: `elasticity_tensor` c^E(6 × 6, Pa), `piezoelectric_stress_coefficient` e(3 × 6, C/m^2),
  `relative_permittivity` epsilon^S/epsilon_0(3 × 3).
- `strain_charge_to_e_form`은 데이터시트 꼴(`elastic_compliance` s^E, `piezoelectric_strain_coefficient` d,
  `relative_permittivity` epsilon^T/epsilon_0)을 바꿉니다: `c^E = (s^E)^−1`, `e = d c^E`,
  `epsilon^S = epsilon^T − d c^E d^T`.

**전극 전하.** `surface_charge_density = −D·n`, n은 압전체의 바깥 법선입니다. 전극이 양전하를 띠면 양수입니다.

## 함수

`points` 다음 인자는 모두 키워드 전용이며 SI입니다.

| 함수 | 사례 | 결과 |
|---|---|---|
| `strain_charge_to_e_form` | 데이터시트 상수 | `PiezoelectricMaterial` |
| `thickness_mode` | z 방향 분극, 두께(`thickness`) t인 판, z = 0에서 u = 0, phi = 0; `kind`는 `traction`과 함께 "open"·"short", 또는 `electric_potential`과 함께 "voltage"; points는 z | `ThicknessModeFields`: `displacement`, `electric_potential`, `strain`, `stress`, `electric_field`, `electric_flux_density`, 윗면 `surface_charge_density`, `electromechanical_coupling_squared` |
| `thickness_mode_resonance` | 자유면, `thickness`, `mass_density` | `ThicknessModeResonance`: `antiresonant_frequency`, `resonant_frequency`, `electromechanical_coupling_squared`(보고용) |
| `uniform_plane_strain` | `displacement_gradient` G, `electric_field` E | `PlaneStrainFields`: `displacement`, `electric_potential`, `strain`, `stress`(3 × 3), `electric_field`, `electric_flux_density`, `body_force_density`, `free_charge_density` |
| `uniform_plane_strain_boundary` | 상자 `lower_corner_position`, `upper_corner_position`의 변 위 점 | `PlaneStrainBoundary`: `traction` sigma·n, `surface_charge_density` −D·n |
| `manufactured_plane_strain` | 직사각형 [0, Lx] × [0, Ly], `length = (Lx, Ly)` | 장을 정확한 해로 만드는 체적력과 자유 전하를 담은 `PlaneStrainFields` |
| `manufactured_plane_strain_boundary` | 그 변 위 점 | `PlaneStrainBoundary` |

경계 함수는 꼭짓점을 거부합니다.

**재료 데이터.** `PZT_5H`와 `PZT_4`는 eFunda 압전 재료 페이지의 변형률-전하 상수입니다(2026-12-07 열람, 원
출처를 밝히지 않은 2차 편집물, 유효숫자 세 자리). `PZT_DENSITY`는 7500 kg/m^3입니다. e 꼴은
`strain_charge_to_e_form(**PZT_5H)`로 얻습니다.

## 해

- **두께 모드.** 판은 옆이 구속됩니다(S1 = S2 = 0). 체적력과 자유 전하가 없으면 sigma_3과 D_3이 상수라서 모든
  장이 균일합니다.
  - "open": D_3 = 0, 윗면 견인력 T(인장 양수). `S = T/c33^D`, `c33^D = c33^E + e33^2/eps33^S`,
    `E = −(e33/eps33^S) S`, 윗면 전위 `−E t`.
  - "short": 윗면 전위 0. `S = T/c33^E`, `D_3 = e33 S`, 윗면 전하 `−D_3`.
  - "voltage": 윗면 전위 V, 견인력 없음. `E = −V/t`, `S = (e33/c33^E) E`,
    `D_3 = (e33^2/c33^E + eps33^S) E`, 윗면 전하 `−D_3`.
  - 결합: `k_t^2 = e33^2/(c33^D eps33^S) = 1 − c33^E/c33^D`. 같은 견인력에서 단락 일 `T u(t)/2`는 개방 일보다
    k_t^2 비율만큼 큽니다. 다른 흔한 값 `k^2/(1 − k^2)`는 돌려주지 않습니다.
- **공진(보고용).** 반공진 `f_a = sqrt(c33^D/rho)/(2 t)`. 공진 f_r은 (0, f_a)에서
  `k_t^2 = (pi f_r/(2 f_a)) tan(pi (f_a − f_r)/(2 f_a))`의 근입니다.
  - PZT-5H, t = 1 mm: f_a = 2.309304 MHz, f_r = 2.029491 MHz, k_t^2 = 0.265963.
  - PZT-4, t = 1 mm: f_a = 2.266713 MHz, f_r = 2.009075 MHz, k_t^2 = 0.251248.
- **평면 변형률.** 평면 (x, y)는 재료 평면 (1, 3)이고 y가 분극 방향입니다. 면외 축 z는 재료 축 2이며 S2 = 0,
  E2 = 0입니다.
  - 장은 이 두 제약을 둔 3D e 꼴 전체에서 나옵니다.
  - 면내 응력과 D는 c11, c13, c33, c55, e15, e31, e33, eps11^S, eps33^S만 씁니다.
  - `sigma_zz = c12 S1 + c13 S3 − e31 E3`는 응력 텐서에 담아 돌려줍니다.
- **균일 조각.** `u = G x`, `phi = −E·x`. 체적력과 자유 전하 없이 평형과 Gauss 법칙이 성립합니다.
- **제조해.** `a = pi/Lx`, `b = pi/Ly`로:
  - `u_x = U0 sin(a x + 0.3) cos(b y + 0.2)`, `u_y = U0 cos(a x + 0.5) sin(b y + 0.1)`;
  - `phi = PHI0 sin(a x + 0.4) cos(b y + 0.7)`, U0 = 1e-9 m, PHI0 = 10 V;
  - 체적력 `f = −div sigma`와 자유 전하 `rho_f = div D`를 닫힌 꼴로 돌려줍니다.

## 자체 검사

`tests/refsol/test_piezoelectric.py`, PZT-5H와 PZT-4로 실행합니다. 기준은 결과보다 먼저 정했습니다.

- **지배 방정식.** 테스트가 장을 mpmath(50자리)로 다시 쓰고 4차 중심 차분(h = 길이 척도의 1e-3)으로 미분합니다.
  - 균일 사례(두께 모드, 조각): 잔차가 가장 큰 항의 1e-12 이하.
  - 제조해: 다시 계산한 체적력과 자유 전하가 가장 큰 항의 1e-10 이내. 측정: 각각 최대 5.6e-12, 5.1e-12.
  - 구성 법칙을 다시 대입해 1e-13 이내.
- **경계 값.** 경계 조건, 변의 견인력과 전하가 1e-13 이내.
- **결합.** k_t^2 세 가지 계산(상수, c^E/c^D, 일 차이), 변형률-전하 왕복 변환, 양의 정부호가 모두 1e-13 이내.
- **축약.** 평면 변형률 장을 S2 = E2 = 0인 3D 법칙 전체와 비교해 1e-13 이내.
- **공진.** 보고용이며, 근을 mpmath와 비교해 1e-13 이내.
- **거부:**
  - 모양이 틀리거나 대칭이 아니거나 양의 정부호가 아닌 행렬;
  - 알 수 없는 `kind`, 빠졌거나 `kind`에 맞지 않는 하중;
  - 양수가 아닌 두께, 밀도, 길이;
  - 뒤집힌 상자, 영역 밖 점, 경계 함수의 꼭짓점;
  - 유한하지 않은 수, 불리언, 문자열.

## 한계

선형, 정적, 무손실. 분극은 재료 축 3이며 평면 변형률에서는 면내 y 방향입니다. 다루지 않는 것: 면내에서 기운
분극, 면외 분극, 2D 동역학, 비선형. 공진은 자유 판의 보고용 값이며 판정 기준이 아닙니다.
