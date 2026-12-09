# refsol.permanent_magnet_3d — 3D 영구 자석 장·힘·토크 닫힌 꼴

[English](../../../../../packages/galerkin-refsol/permanent_magnet_3d.md) | **한국어**

[galerkin-refsol 개요](overview.md)

영구 자석이 있는 3D 정자기 해석기를 판정하기 위한 기준입니다. 다루는 배치는 다음과 같습니다.
- 균일하게 자화된 구 하나
- 균일한 외부장 속의 구
- 구 두 개
- 투자율이 무한한 평면 위의 구
- 구형 자속벽 안의 구

어떤 해석기와도 독립으로 유도했습니다.

**자석 모델.**
- 자석 안: `B = mu0 mu_rec H + B_r`. `remanent_flux_density` B_r은 임의 방향으로 균일하고, `recoil_relative_permeability` mu_rec > 0입니다.
- 자석 밖: `B = mu0 H`.
- 전류는 없고, mu0은 `scipy.constants.mu_0`입니다.
- c에 있는 쌍극자 m의 장은 `B = mu0 (3 (m.u) u - m)/(4 pi |x - c|^3)`, `u = (x - c)/|x - c|`입니다.

## 함수

첫 인자가 있으면 `points`(N, 3)이고, 나머지 인자는 모두 키워드 전용이며 SI 단위입니다.

| 함수 | 경우 | 결과 |
|---|---|---|
| `sphere` | `radius` a, `position` c, B_r, mu_rec, 선택적으로 균일 외부장 `magnetic_flux_density` B0 | `SphereMagnet`: `magnetic_flux_density`, `magnetic_field`, `magnetic_moment` |
| `sphere_energy` | 홀로 있는 구(B0 = 0) | 에너지 W(J) |
| `sphere_in_flux_wall` | `radius = (a, R)`: r = R에서 B.n = 0인 구형 벽 중심의 자석 | `FluxWallSphere`: B, H(\|x − c\| ≤ R인 점), `magnetic_energy` |
| `two_spheres` | `radius`, `position`(2, 3), `remanent_flux_density`(2, 3), mu_rec = 1, 선택적 `moment_origin` | `TwoSpheres`: 각 구의 `force`와 `moment`, `magnetic_moment` |
| `two_spheres_fields` | 같은 자석 | `MagnetFields`: 모든 곳의 B와 H 중첩 |
| `sphere_above_iron` | mu = ∞인 반공간 z < 0 위, 높이 `position[2]` > a의 mu_rec = 1 구 | `SphereAboveIron`: z ≥ 0의 B와 H, `force`, 중심 기준 `moment`, `magnetic_moment` |
| `sphere_in_uniform_field` | 균일 B0 속의 구 | `UniformFieldTorque`: `force`(0), `moment`, `magnetic_moment` |
| `cuboid` | 축 정렬 직육면체: `box_size`(전체 변 a, b, c), `position`(중심), B_r, mu_rec = 1 | `CuboidMagnet`: `magnetic_flux_density`, `magnetic_field`, `magnetic_moment`(M V) |
| `two_cuboids` | 직육면체 둘: `box_size`, `position`, `remanent_flux_density`(2, 3), mu_rec = 1 | `TwoCuboids`: 각 직육면체의 `force`, 각 직육면체 중심 기준 `torque`, `magnetic_moment` |
| `two_cuboids_fields` | 같은 직육면체 | `MagnetFields`: B와 H 중첩 |
| `cylinder` | z축 위 원통: `radius`, `length`(전체 길이), `position`(중심), 축 방향 B_r, mu_rec = 1 | `CylinderMagnet`: `magnetic_flux_density`, `magnetic_field`, `magnetic_moment`(M V) |

## 해

- **균일장 속의 구.**
  - 자석 안: `H_in = (3 H0 − B_r/mu0)/(mu_rec + 2)`로 균일합니다(H0 = B0/mu0). `B_in = mu0 mu_rec H_in + B_r`입니다.
  - 자석 밖: B0에 `m = 4 pi a^3 (H0 − H_in)`의 쌍극자 장을 더한 것입니다.
  - B0 = 0이면 `m = 4 pi a^3 B_r/(mu0 (2 + mu_rec))`입니다.
  - 쿨롱 게이지 퍼텐셜은 안에서 `B_in × (x − c)/2`, 밖에서 `B0 × (x − c)/2 + mu0 m × (x − c)/(4 pi |x − c|^3)`입니다. r = a에서 연속이고 발산이 0입니다.
  - 이 퍼텐셜은 패키지 내부 함수(`_vector_potential`)입니다. 등록부의 `magnetic_vector_potential`은 평면 스칼라 A_z라서, 3D 벡터에는 아직 등록부 이름이 없습니다.
- **에너지.** 전 공간에서 `W = 1/2 ∫ nu |B − B_r|^2 dV`이고, `W = 1/2 mu0 mu_rec |H_in|^2 (4 pi a^3/3) + mu0 |m|^2/(12 pi a^3)`입니다.
  - 홀로 있는 자석의 공에너지 `∫ (∫_0^H B dH') dV`는 −W입니다. 전류가 없으면 ∫ B·H dV = 0이기 때문입니다.
  - 등록부의 `magnetic_coenergy`는 음수가 아니어서 공에너지는 내부 함수로 둡니다.
- **자속벽.** a와 R 사이의 스칼라 퍼텐셜은 `phi = (C r + D/r^2) cos(theta)`이고, theta는 B_r에서 잰 각입니다.
  - `C = 2 D/R^3`, `D = |B_r|/(mu0 (2/a^3 − 2/R^3 + mu_rec (2/R^3 + 1/a^3)))`
  - B_r 방향으로 `H_in = −D (2/R^3 + 1/a^3)`
  - `W = 1/2 mu0 mu_rec H_in^2 (4 pi a^3/3) + (2 pi mu0/3)(C^2 (R^3 − a^3) + 2 D^2 (1/a^3 − 1/R^3))`

  R → ∞이면 자유 공간의 구가 됩니다. 자속벽 상자의 경우, 상자와 부피가 같은 반경 R에서 이 경우와 자유 구의 차이로 벽 영향의 크기를 가늠합니다. 이는 추정이며 정확한 결과가 아닙니다.
- **두 구(mu_rec = 1).** 각 구의 바깥 장은 정확히 그 쌍극자 장이고, 다른 구 안에서 조화 함수입니다. 평균값 정리에 따라 구 2가 받는 힘과 c2 기준 토크는 정확히 `F2 = grad(m2.B1)(c2)`, `tau2 = m2 × B1(c2)`입니다.
  - `F2 = 3 mu0/(4 pi d^4) [(m1.u) m2 + (m2.u) m1 + (m1.m2) u − 5 (m1.u)(m2.u) u]`, `u = (c2 − c1)/d`
- **투자율 무한 평면 위(mu_rec = 1).** 영상 쌍극자는 `(c_x, c_y, −h)`에 놓인 `(−m_x, −m_y, m_z)`입니다.
  - `F = grad(m.B_img)(c)`, `tau = m × B_img(c)`
  - m이 z 방향이면 `F_z = −3 mu0 m^2/(2 pi (2h)^4)`
- **균일장 토크.** `tau = m × B0`입니다. m의 유도 성분은 B0와 평행해 토크에 기여하지 않고, 알짜 힘은 0입니다.

두 구와 평면 위 경우는 mu_rec ≠ 1을 거부합니다. 그때는 각 자석이 상대 자석(또는 영상)에 의해 다시 자화되는 무한 급수가 되는데, refsol은 이를 잘라 쓰지 않습니다.

## 직육면체

자화 M = B_r/mu0(mu_rec = 1)가 균일한 축 정렬 직육면체는 면에 면전하 sigma = M.n을 띱니다. 직육면체 안에서는 H = B/mu0 − M입니다. 닫힌 꼴은 이 모듈을 위해 유도했고, 쓰기 전에 각 부정적분을 기호 미분으로 확인했습니다.

- **장.** 축 k에 수직이고 위치 z에 있으며 축 (p, q)에 걸친 면을 생각합니다. `a = x_p − p'`, `b = x_q − q'`, `c = x_k − z`, `R = |(a, b, c)|`로 두면:
  - `H_p = −sigma/(4 pi) S[ln(b + R)]`
  - `H_q = −sigma/(4 pi) S[ln(a + R)]`
  - `H_k = sigma/(4 pi) S[atan(a b/(c R))]`

  S는 면의 네 모서리에 대한 합이고, 각 아래 경계에서 +1, 위 경계에서 −1입니다.
- **상호작용.** 두 면의 에너지는 `U = mu0 sigma1 sigma2/(4 pi) ∫∫ 1/|x − x'|`이고, 차분 좌표에 대한 부호 있는 16모서리 합입니다.
  - 평행한 면: `Psi_par = a (b^2 − c^2)/2 ln(a + R) + b (a^2 − c^2)/2 ln(b + R) − a b c atan(a b/(c R)) + (2 c^2 − a^2 − b^2) R/6`, `d2/da2 d2/db2 Psi_par = 1/R`
  - 수직인 면: `Psi_perp(s1, b, s2)`, `d/ds1 d/ds2 d2/db2 Psi_perp = 1/R`(식은 모듈 설명문에 있음)

  직육면체 2가 받는 힘은 직육면체 2의 위치에 대한 `−grad U`이고, Psi의 닫힌 꼴 도함수로 구합니다. 그 도함수 중 하나는 Nagy 프리즘 핵입니다.
- **토크.** 직육면체 2의 면 위 힘 밀도의 모멘트는 면이 걸친 각 축 방향으로 Psi를 한 번 더 적분한 부정적분(`d Psi^{+j}/dj = Psi`; 셋은 새로 유도, 나머지 둘은 대칭으로 얻음, 식은 모듈 본문)으로 부분 적분해 구합니다.
  `∫∫ (x_j − c_j) f_k dS = w Σ s [−(x_j − c_j) dPsi/dk + dPsi^{+j}/dk]`, `w = mu0 sigma1 sigma2/(4 pi)`.
  이 항등식에는 유리식 항을 포함한 정확한 도함수가 필요합니다. 컴퓨터 대수로 생성하고 50자리 수치 미분과 대조했습니다(2.1e-50). 정확히 0인 모서리 좌표는 가장 긴 변의 1e-40에서 계산하고(함수가 그곳에서 연속), 이 합은 120자리로 계산합니다.
  면전하는 중심력으로 상호작용하므로 직육면체 1의 토크는 공통 기준점에 대한 `tau1 + tau2 = 0`에서 얻습니다. 각 토크는 그 직육면체 중심 기준입니다.
- **정밀도.** 모서리 항 하나의 크기는 대략 d³ ln d인데 그 합은 몇 자릿수나 작아서, 배정밀도에서는 합이 자릿수의 약 (d/L)³을 잃습니다. 그래서 모서리 합을 mpmath 32자리에서 계산하고 결과만 배정밀도로 돌려줍니다.
  - mpmath는 선택 의존성이며 `refsol.bent_slab`처럼 늦게 import합니다.
  - 장 한 점에 약 1.5 ms가 듭니다.
- **거부:**
  - mu_rec ≠ 1: 직육면체의 자화가 균일하지 않게 되어 닫힌 꼴이 없음
  - 닿거나 겹치는 직육면체
  - 표면에서 가장 긴 변의 1e-12 안에 있는 점

## 원통

반지름 a, 길이 2h인 z축 위 원통이 축 방향으로 균일하게 자화되면(M = B_r/mu0, mu_rec = 1) 옆면에 면전류 M이 흐릅니다. 옆면에서 고리 장을 적분하면 다음과 같습니다(N. Derby, S. Olbert, Am. J. Phys. 78, 229 (2010)). 여기서 `z± = z ± h`, `q± = sqrt(z±² + (a + rho)²)`, `kc± = sqrt(z±² + (a − rho)²)/q±`, `gamma = (a − rho)/(a + rho)`입니다.

- `B_rho = (B_r/pi) [a/q+ C(kc+, 1, 1, −1) − a/q− C(kc−, 1, 1, −1)]`
- `B_z = (B_r/pi) a/(a + rho) [z+/q+ C(kc+, gamma², 1, gamma) − z−/q− C(kc−, gamma², 1, gamma)]`

C는 Bulirsch의 일반화 완전 타원 적분이고, 축 근처에서 상쇄가 없는 그의 반복법으로 계산합니다. 자석 안에서는 H = B/mu0 − M입니다. 별도 진단 점 집합에서 배정밀도 결과가 50자리 값과 최대 3.4e-13 달랐으므로 mpmath 32자리로 계산합니다(그 점들에서 50자리와 같음).

거부:
- mu_rec ≠ 1
- 축 방향이 아닌 잔류 자속 밀도(가로 자화는 범위 밖)
- 표면이나 모서리 원에서 가장 긴 치수의 1e-12 안에 있는 점

## 자기 검사

`tests/refsol/test_permanent_magnet_3d.py`는 위의 모든 식을 mpmath(50자리)로 다시 씁니다. 기준은 결과 전에 정했고, 표의 값은 측정값입니다.

| 검사 | 측정 | 기준 |
|---|---|---|
| 배정밀도 값 대 mpmath 재작성(B, H, A 150점, 자속벽 50점) | 1.2e-15 | 1e-13 |
| J1: 4차 차분(h = 1e-10 m)으로 div B, 바깥 curl H, curl A − B, div A. 국소 장을 r로 나눈 값 대비 | ≤ 1.8e-30 | 1e-12 |
| J2: r = a에서 B.n과 H × n 연속, 자속벽에서 B.n = 0 | 1.7e-50 | 1e-12 |
| J3: 힘은 공에너지의 위치 미분, 토크는 회전각 미분(두 구, 평면 위, 균일장 각 20 배치) | 2.7e-15 | 1e-10 |
| J4: 자석을 감싼 구면의 맥스웰 응력으로 구한 힘과 토크(48 × 96 Gauss–Legendre × 사다리꼴) | 5.3e-13 | 1e-10 |
| J5: W와 공에너지 −W 대 재작성한 장의 체적 적분(자유 구 mu_rec = 1, 1.05, 3.5, 자속벽) | 5.8e-16 | 1e-12 |
| J6: mu_rec = 1은 단단한 구, 먼 자속벽(R = 1e4 m)은 자유 구, B_r과 B0의 중첩 | 2.7e-16 | 1e-12 |

같은 파일에서 다음 거부를 시험합니다.
- 글자 물리량
- 비유한하거나 양수가 아닌 반경·mu_rec
- 겹치는 구
- 평면에 닿는 구
- 두 구·평면 위 경우의 mu_rec ≠ 1
- 평면 아래나 벽 밖의 점

### 직육면체 검사

`tests/refsol/test_permanent_magnet_3d_cuboid.py`는 면전하 식을 mpmath(50자리)로 다시 씁니다. 기준은 결과 전에 정했습니다.

모서리를 배정밀도로 더한 첫 구현은 K1과 K5(a)(b)가 미달이었고(1.07e-11, 1.9e-12, 2.2e-12, 기준 1e-13), K3는 그 구적 규칙으로 판정 불가였습니다. 그 기록은 그대로 둡니다.

고친 구현에서는 먼저 mpmath 판으로 식 자체가 대칭임을 확인했습니다(뉴턴 2.1e-47, 거울 2.5e-47). 그다음 모서리 합을 mpmath 32자리로 옮겼고, 기준은 바꾸지 않았습니다.

| 검사 | 측정 | 기준 |
|---|---|---|
| K1: 배정밀도 대 재작성, 표면에서 0.05 L 이상이고 10 L 안인 200점 | 1.9e-16 | 1e-13 |
| K2: div B, curl H(200점), 모서리에서 0.05 L 이상인 면 위 100점의 B.n·H × n 연속 | 1.2e-30, 8.8e-31, 2.2e-29 | 1e-12 |
| K3: 면전하 쿨롱 적분(mpmath 20·30자리 구적) 대 장, 50점 | 50 통과, 판정 불가 0, 배정밀도 값 동일 | 1e-12 |
| K4: 1 : 0.6 : 0.3 직육면체 대 쌍극자, 10·20·40 L | 차수 2.00, 2.00(정육면체 보고: 4.00, 4.00) | ≥ 1.9 |
| K5(a), (b): 뉴턴 3법칙, 거울 대칭(20 배치, 자화 축 쌍마다 둘) | 0.0, 0.0 | 1e-13 |
| K5(c): 힘 대 공에너지 위치 미분(mpmath, 4차, h = 1e-8 L) | 9.1e-17 | 1e-10 |
| K5(d): 힘 대 직육면체 2 면 위 sigma2 mu0 H1 구적(24 대 48 패널 1.3e-13) | 9.9e-14 | 1e-10 |
| K5(e): 원거리 힘 대 쌍극자–쌍극자, 10·20·40 L | 차수 2.02, 2.00 | ≥ 1.9 |
| 32자리 대 50자리(보고): K1 장, K5 힘 | 배정밀도 값 동일 | — |
| K6(a): 두 직육면체 중심 각각에 대한 토크 대 직육면체 2 면 위 (r − o) × sigma2 mu0 H1 구적(K5(d) 규칙, 24 대 48 패널 2.1e-13) | 1.3e-13, 통과 40, 판정 불가 0 | 1e-10 |
| K6(b): 기준점 이동 tau(c2) = tau(c1) + (c1 − c2) × F | 8.8e-17 | 1e-13 |
| K6(c): tau1 + tau2 = 0에서 얻은 직육면체 1 토크 대 두 직육면체를 바꾼 닫힌 꼴 | 7.9e-17 | 1e-13 |

K6는 첫 실행에서 통과했습니다.

### 원통 검사

`tests/refsol/test_permanent_magnet_3d_cylinder.py`의 문턱은 결과 전에 정했고, 점 집합은 해시로 고정했습니다.
- 원통 셋: a = 5 mm, h = 1, 5, 20 mm
- 점: 바깥과 안쪽 점, 축, 작은 rho(1e-3–1e-12 a), 모서리 원에서 1e-2–1e-6 L 떨어진 점

게이트 전에 일부러 넣은 오류 셋은 각각 축 또는 작은 rho 검사를 깼습니다(gamma 항 부호, 앞 계수 × 1.001, K/E 비중 변경).

| 검사 | 측정 | 문턱 |
|---|---|---|
| M1: 축 대 `B_z = (B_r/2)[(z + h)/sqrt((z + h)² + a²) − (z − h)/sqrt((z − h)² + a²)]`; B_x, B_y; H_z | 9.5e-17; 0.0; 1.5e-15 | 1e-13 |
| M2: rho ≤ 1e-3 a에서 축 급수(B_z는 rho², B_rho는 rho³까지) | B_z 5.7e-13, B_rho 1.9e-12: 미달(보고) | 1e-13, 1e-12 |
| M4: 바깥·안쪽 점의 div B, curl H; 면 점에서 B.n 연속 | 7.2e-29, 1.6e-28; 2.1e-29 | 1e-12 |
| M4: 면 점에서 H × n 연속 | 36.2: 미달(보고) | 1e-12 |
| M5: 10, 20, 40 L에서 원거리 장 대 쌍극자 | 차수 2.0000–2.0001(길이/지름 √3/2 보고: 4.00) | ≥ 1.9 |
| M6: 시험 자체의 50자리 Carlson 적분 전사, 모든 점 집합(1e-6 L까지의 모서리 점: 1.5e-16) | 4.6e-15 | 1e-13 |
| M8: 저장한 magpylib 6.3.0 값과 맹검 대조, 판정 점 569개(바깥, 안쪽, 축); 문턱은 두 반올림 바닥 합의 10배 | B 5.2e-13, H 5.2e-13(작은 rho 3.2e-13, 모서리 9.0e-12, 보고) | 2.0e-12 |

미달 둘은 등록한 그대로 둡니다.
- M2는 rho = 1e-3 a에서만 미달입니다. 그곳에서는 검사가 버린 급수 첫 항이 같은 크기(5.0e-13)이고, rho ≤ 1e-4 a에서는 차가 약 1e-16입니다.
- H × n 미달은 시험에서 생겼습니다. 배정밀도로 만든 옆면 점은 면에서 약 7e-21 m 떨어져 있는데, 두 쪽을 1e-32 m 간격으로 계산했습니다. 50자리로 옆면 바로 위에서 계산한 B_z의 점프는 10자리까지 B_r입니다.

두 검사는 등록한 재시도를 한 번 했습니다. 어떤 코드도 계산한 적 없는 새 점 집합 둘(`tests/refsol/test_permanent_magnet_3d_cylinder_retry.py`; a = 3 mm, h = 0.6, 4, 15 mm와 a = 4.5 mm, h = 2, 9, 27 mm)에서 같은 문턱으로 실행했습니다.

| 검사(재시도) | 측정 | 문턱 |
|---|---|---|
| M2′: 축 급수를 한 차수 더(B_z는 rho⁴, B_rho는 rho⁵까지); 중앙면 B_rho | B_z 9.4e-17, B_rho 3.8e-16; 0.0 | 1e-13, 1e-12; 1e-18 B_r |
| M4′: 옆면 점을 50자리로 면 위에 정확히 만든 H × n | 2.3e-29 | 1e-12 |

## 한계

- 비선형 B-H와 비균일 자화는 범위 밖입니다.
- 회전된 직육면체, mu_rec ≠ 1인 직육면체, 가로로 자화된 원통, 원통 사이 힘은 범위 밖입니다.
- 두 구와 평면 위 경우는 mu_rec = 1이어야 합니다.
- 상자 벽 영향은 구형 벽으로 한 추정이며 보고만 합니다.
- 다른 브랜치의 2D 자석 기준(`refsol.magnetostatics_magnets`)과 구 공식이 겹칩니다. 둘이 모두 들어오면 겹치는 닫힌 꼴을 대조하는 시험을 더합니다.
