# refsol.acoustics — 시간 조화 선형 음향 닫힌 꼴

[English](../../../../../packages/galerkin-refsol/acoustics.md) | **한국어**

[galerkin-refsol 개요](overview.md)

시간 조화 음향 솔버를 판정하고 오차를 진단할 기준해입니다. 다루는 사례는 다음과 같습니다.

- 강체 직육면체의 모드
- 한쪽 끝에 속도원, 다른 끝에 임피던스가 있는 관
- 자유 공간과 절단된 구각 안의 맥동 구
- 균일 1D 격자에서 P1·P2 요소의 분산

솔버와 독립으로 유도했습니다.

**규약.** 시간 인자 exp(−iωt). 따라서 `grad p = i omega rho v`, 경계에서는 `dp/dn = i omega rho v_n`입니다.
`k = omega/c`, `omega = 2 pi frequency`. 유체는 무손실이며 `speed_of_sound` c와 `mass_density` rho는 양의
실수입니다. `acoustic_pressure`와 `particle_velocity`는 복소 진폭입니다.

**음원.** `outward_normal_velocity`는 진동 경계의 법선 속도이며, 유체 영역의 바깥 법선 방향이 양수입니다(등록부
부호: 유체를 떠나면 양수). 아래 식은 유체 쪽으로 들어가는 속도 `v0 = −outward_normal_velocity`를 씁니다. 관의 구동
끝 x = 0에서는 +x, 구 r = a에서는 +r입니다. 따라서 팽창하는 구의 `outward_normal_velocity`는 음수입니다.

**임피던스.** `specific_acoustic_impedance` Z = p/v_n은 먼 쪽 경계 값이며, n은 유체 밖을 향합니다(x = L에서 +x,
r = b에서 +r). 복소수이고 Re Z ≥ 0(수동)입니다. 음원에서 돌려주는 `specific_acoustic_impedance`도 같은 등록부 꼴
p/`outward_normal_velocity` = −p/v0입니다. 흔히 쓰는 관의 입력 임피던스와 구의 방사 임피던스(p/v0, 실수부 0 이상)는
그 음수입니다.

## 함수

첫 인자는 `points`이고, 나머지는 모두 키워드 전용이며 SI입니다.

| 함수 | 사례 | 결과 |
|---|---|---|
| `rigid_box_modes` | 상자 `length = (Lx, Ly, Lz)`, 강체 벽, `frequency_limit`까지 모든 모드 | `RigidBoxModes`: `resonant_frequency`(오름차순), `mode_index`(l, m, n) |
| `tube` | 0 ≤ x ≤ `length`, x = 0에서 v0, x = L에서 Z, points는 x | `TubeFields`: `acoustic_pressure`, `particle_velocity`(x 방향), x = L의 `reflection_coefficient`, x = 0의 `specific_acoustic_impedance` p/`outward_normal_velocity`(입력 임피던스의 음수) |
| `pulsating_sphere` | 자유 공간의 반지름(`radius`) a, points (N, 3), r ≥ a | `SphereFields`: `acoustic_pressure`, `particle_velocity`(N, 3), r = a의 `specific_acoustic_impedance` p/`outward_normal_velocity`(방사 임피던스의 음수) |
| `spherical_shell` | `radius = (a, b)`, r = a에서 v0, r = b에서 Z | r = a의 p/`outward_normal_velocity`를 담은 `SphereFields` |
| `discrete_dispersion` | `element_order` 1 또는 2, `element_size` h, `frequency`, `speed_of_sound`, `length` L | `DiscreteDispersion`: `acoustic_wavenumber` k, `discrete_wavenumber` k_h, `relative_phase_error` (k_h − k)/k, `accumulated_phase_error` abs(k_h − k) L |
| `leading_phase_error` | 같은 인자 | 선행 항 예측을 담은 `DiscreteDispersion`(k_h는 NaN) |

## 해

- **강체 상자.** `p = cos(l pi x/Lx) cos(m pi y/Ly) cos(n pi z/Lz)`,
  `f = (c/2) sqrt((l/Lx)^2 + (m/Ly)^2 + (n/Lz)^2)`.
  - 상수 모드 (0, 0, 0)을 포함합니다.
  - 주파수, 그다음 (l, m, n) 순으로 정렬합니다. 겹친 주파수는 지수 조합마다 한 번씩 나옵니다.
  - 모드가 100000개를 넘으면 거부합니다.
- **관.** `p = A e^(ikx) + B e^(−ikx)`, `v_x = (A e^(ikx) − B e^(−ikx))/(rho c)`.
  - 반사 계수: `R = (Z − rho c)/(Z + rho c)`.
  - 진폭: `A = rho c v0/(1 − R e^(2ikL))`.
  - 입력 임피던스: `rho c (Z − i rho c tan kL)/(rho c − i Z tan kL)`.
  - 관 자체의 공진에서 구동하면 거부합니다.
- **맥동 구.** `p = A e^(ikr)/r`, `A = i omega rho a^2 v0 e^(−ika)/(ika − 1)`.
  - 방사 임피던스: `rho c ika/(ika − 1)`.
- **구각.** `p = (A e^(ikr) + B e^(−ikr))/r`. A와 B는 두 경계 조건(2 × 2 연립)에서 구합니다.
  - Z = rho c는 평면파 절단입니다. 자유 공간 해와 다르며, `pulsating_sphere`와의 차이가 절단 오차입니다.
  - Z를 r = b의 자유 공간 임피던스 `rho c ikb/(ikb − 1)`로 두면 B = 0이 되어 자유 공간 해가 나옵니다.
- **분산.** 균일 격자에서 `K − k^2 M`을 Bloch 해석합니다. 일관 질량을 쓰고 P2의 내부 절점은 응축합니다. x = kh로:
  - P1: `cos(k_h h) = (1 − x^2/3)/(1 + x^2/6)`.
  - P2: `cos(k_h h) = (1200 − 520 x^2 + 15 x^4)/(1200 + 80 x^2 + 5 x^4)`.
  - 첫 Bloch 띠만 다룹니다(P1은 x < 2√3, P2는 x < √10). 더 큰 x는 거부합니다.
  - 위상 오차는 상쇄 없이 계산합니다.
- **선행 항.** `(k_h − k)/k ≈ −C_p (kh)^(2p)`, `C_p = (1/2) [p!/(2p)!]^2/(2p + 1)`. C_1 = 1/24,
  C_2 = 1/1440(Ainsworth 2004).
  - 길이 L에 쌓이는 위상 표류는 `C_p kL (kh)^(2p)`입니다. Ihlenburg–Babuška 오염 항의 꼴이지만 상수가 있는
    상계가 아니라 추정치입니다.
  - 보고용 예측이며 솔버의 합격 기준이 아닙니다.

## 자체 검사

`tests/refsol/test_acoustics.py`. 기준은 결과보다 먼저 정했습니다.

- **지배 방정식.** 테스트가 모든 장을 mpmath(50자리)로 다시 쓰고, 경계 조건에서 상수를 다시 구하고, 4차 중심
  차분(h = 길이 척도의 1e-5)으로 미분합니다.
  - 구는 직교 좌표 3D 라플라시안으로 차분합니다.
  - Helmholtz 잔차와 운동량 균형이 가장 큰 항의 1e-12 이하. 측정: 최대 1.4e-15.
  - refsol의 double 값이 mpmath 장과 1e-13 이내.
- **경계 조건.** 1e-13 이내.
- **독립 재계산**(1e-13 이내):
  - 상자 주파수를 별도 무차별 열거와 대조(개수·중복도 포함);
  - 각 모드의 Rayleigh 몫이 k^2;
  - 장에서 직접 뽑은 반사 계수와 입력 임피던스;
  - 무손실 관의 세기 보존, |R| ≤ 1;
  - 자유 공간 임피던스를 준 구각이 자유 공간 해를 재현.
- **분산.**
  - 이산 파수와 위상 오차를 조립한 3절점 셀의 Bloch 고유값(mpmath)과 1e-13 이내로 대조.
  - kh = 1e-2에서 선행 항 비가 1에서 1e-3 이내, kh를 반으로 줄이면 3.5–4.5배 줄어듦. 측정: 비 − 1 = 1.1e-5(P1),
    5.2e-6(P2), 배율 4.0.
- **거부:**
  - 양수가 아닌 음속, 밀도, 주파수, 길이, 반지름, 요소 크기;
  - 안쪽 반지름이 바깥 반지름보다 작지 않음;
  - 능동 임피던스(Re Z < 0);
  - 영역 밖 점;
  - 구동 공진;
  - 알 수 없는 요소 차수, 첫 Bloch 띠를 넘는 kh;
  - 너무 많은 상자 모드;
  - 유한하지 않은 수, 불리언, 문자열.

## 한계

선형, 무손실, 평균 유동 없음. 점성·열 손실, 비선형, PML은 다루지 않습니다.

분산은 1D 균일 격자 결과입니다. 3D 사면체 격자에서는 위상 오차가 방향과 격자에 따라 달라지므로 여기서 다루지
않습니다. 이 예측으로 3D 솔버를 진단하려면 나중에 1D 예측과 3D 실측 오차를 비교한 표가 필요합니다.
