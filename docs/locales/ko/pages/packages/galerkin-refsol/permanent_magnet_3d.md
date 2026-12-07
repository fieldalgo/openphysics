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

## 한계

- 비선형 B-H와 비균일 자화는 범위 밖입니다.
- 원통·직육면체 자석도 범위 밖입니다. 직육면체의 닫힌 꼴(Akoun–Yonnet 힘)은 별도 조각 후보입니다.
- 두 구와 평면 위 경우는 mu_rec = 1이어야 합니다.
- 상자 벽 영향은 구형 벽으로 한 추정이며 보고만 합니다.
- 다른 브랜치의 2D 자석 기준(`refsol.magnetostatics_magnets`)과 구 공식이 겹칩니다. 둘이 모두 들어오면 겹치는 닫힌 꼴을 대조하는 시험을 더합니다.
