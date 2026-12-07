# refsol.magnetostatics_magnets — 정자기 힘·토크 닫힌 해

[English](../../../../../packages/galerkin-refsol/magnetostatics_magnets.md) | **한국어**

[galerkin-refsol 개요](overview.md) · [refsol.magnetostatics](magnetostatics.md)

정자기 힘과 토크를 판정할 기준해입니다. 영상을 쓰는 선전류, 선형 회복선의 영구자석, 무한 투자율 평면 위
자석을 다룹니다. 솔버와 독립으로 유도했고, 사례 형상만 맞췄습니다.

**자석 모델.** 자석 안에서 `B = mu0 mu_rec H + B_r`(`remanent_flux_density` B_r 방향 고정,
`recoil_relative_permeability` mu_rec), 밖에서 `B = mu0 H`. 에너지는 `W = 1/2 integral nu |B - B_r|^2`입니다.
평면 결과는 깊이 미터당입니다.

## 함수

| 함수 | 사례 | 결과 |
|---|---|---|
| `wire_fields`, `wire_forces` | A = 0 원 안의 균일 전류 둥근 도체(`position` (S,2), `current` (S,)), `radius = (r0, R)` | A_z, B; 도체별 미터당 힘 |
| `wire_near_cylinder_fields`, `wire_near_cylinder_force` | 반지름 `radius` a, 비투자율 `relative_permeability` mu_r 원통 밖의 선전류 | A_z, B; 미터당 힘 |
| `magnet_cylinder_fields`, `magnet_cylinder_response`, `magnet_cylinder_energy` | 평면 안 B_r의 자석 원통, 선택 균일 인가장 `magnetic_flux_density` B0 | 장; 미터당 쌍극자 모멘트와 미터당 토크(`moment_per_depth`); R 안 에너지 |
| `magnet_cylinder_above_iron_fields`, `magnet_cylinder_above_iron_force` | mu = 무한대 평면 y = 0 위 높이 `position` h의 강체(mu_rec = 1) 자석 원통 | y >= 0의 장; 미터당 힘 |
| `magnet_sphere_fields`, `magnet_sphere_energy`, `magnet_sphere_above_iron_force` | z 방향 B_r의 자석 구; 평면 z = 0 위(mu_rec = 1) | (r, z)의 장; R 안 에너지; F_z |

## 유도 요약

- **선전류.** `A = -(mu0 I/2 pi) ln|r - q|`. q의 전류 I′는 p의 전류 I에 미터당 `-(mu0 I I'/2 pi)(p - q)/|p - q|^2`를
  가합니다. 균일 전류 둥근 도체가 받는 힘은 정확히 `I z × B_ext(중심)`입니다(외부장이 원판에서 조화 함수 — 평균값 성질).
- **자속 벽 원(r = R에서 A = 0).** p의 전류 I는 `p* = R^2 p/|p|^2`의 −I 영상과 상수 `(mu0 I/2 pi) ln(|p|/R)`를 가집니다.
- **투자 원통.** 밖의 영상은 `p* = a^2 p/|p|^2`의 `kappa I`와 중심의 `−kappa I`, `kappa = (mu_r − 1)/(mu_r + 1)`입니다.
  안의 장은 p의 `(1 + kappa) I`가 만드는 장입니다. r = a에서 `|r − p*| = (a/|p|)|r − p|`이므로 A가 연속이고,
  `d ln|r − p|/dr + d ln|r − p*|/dr = 1/a`이므로 H_t가 연속입니다.
- **자석 원통.**
  - 안은 `H = -grad phi`, φ가 일차라 H가 균일하고, 밖의 φ는 균일장과 2D 쌍극자 `phi = (m·r^)/(2 pi r)`의 합입니다.
  - r = a에서 φ·`B_n` 연속으로 `H_in = (2 mu0 H0 − B_r)/(mu0 (1 + mu_rec))`, 미터당 `m = 2 pi a^2 (H0 − H_in)`,
    밖 `B = B0 + mu0 (2 (m·r^) r^ − m)/(2 pi r^2)`를 얻습니다.
  - 미터당 토크는 `(m × B0)_z`이며, 유도된 등방 부분은 토크를 더하지 않습니다.
- **자석 구.** 3D 쌍극자로 같은 방법: `H_in = −B_r/(mu0 (2 + mu_rec))`, `m = 4 pi a^3 B_r/(mu0 (2 + mu_rec))`.
- **무한 투자율 평면.** 평면은 `H_t = 0`을 요구하므로, 쌍극자 영상은 거울 위치의 `(−m_x, m_y)`(2D; 구는 같은 m z)입니다.
  - 강체 자석의 힘은 중심의 `grad(m·B_img)`(평균값)입니다. B_r가 y 방향이면 미터당 `F_y = −mu0 m^2/(pi (2h)^3)`,
    구는 `F_z = −3 mu0 m^2/(2 pi (2h)^4)`입니다.
  - 반공간 에너지는 `W(h) = const − 1/2 m·B_img`입니다. 거울 체계의 두 자기 항이 상수가 되고, 교차항은 전체 거울 쌍의 절반입니다.
  - mu_rec ≠ 1이면 영상이 자석을 다시 자화하므로(무한 급수) 이 호출은 `ValueError`로 거부합니다. refsol은 정확한 결과만 둡니다.
- **R 안의 에너지.** 자석 밖의 장은 cos θ 모드 `phi = (−C rho + D rho^(1−n)) cos theta`(n = 2 또는 3)이고 a에서 맞춥니다.
  R에서의 경계 `kind`는 다음 중 하나입니다:
  - `"open"`(C = 0, 자유 공간 장을 R에서 자름);
  - `"flux_wall"`(A = 0, 즉 R에서 B_n = 0);
  - `"natural"`(R에서 H_t = 0).

## 자체 검사

`tests/refsol/test_magnetostatics_magnets.py`. 한계는 결과 전에 정했습니다.
- **힘·토크, 각각 두 경로:**
  - 서로 다른 두 곡선(구면) 위 진공 맥스웰 응력이 닫힌 꼴과 1e-8 이내로 맞습니다. 측정값 4e-16–2e-15, 추정 반올림 1e-15–1e-14.
  - 일정 전류 공에너지나 일정 B_r 에너지의 4차 차분으로 구한 가상 일이 1e-6 이내로 맞습니다.
  - 반공간 에너지의 h 의존성은 교차항 `integral_{y > 0} mu0 H_self·H_img`를 직접 적분해 확인했습니다(1e-8).
- **장:** 유한차분으로 `B = curl A`, `div B = 0`, `curl H = J`가 성립합니다(1e-6–1e-7). 자석·도체·원통 표면에서
  A·B_n·H_t가 연속이고, 자속 벽에서 A = 0, 철 위에서 `H_t = 0`입니다.
- **에너지:** `1/2 nu |B − B_r|^2`의 `scipy.integrate` 적분과 맞습니다(1e-9). 경계 종류마다 자기 조건을 만족하고,
  R → 무한대에서 모두 "open"으로 갑니다.
- **극한:** mu_r → 1이면 힘 없음, mu_r → 무한대면 완전 영상, 먼 도선은 1/d^3, B_r → 0이면 장 없음.
- **거부:** 철 위 mu_rec ≠ 1 포함.

## 한계

선형 회복, B_r 방향 강체, 등방 mu. 무한 투자율 평면, 이상적 자속 벽. 균일 전류 도체(근접 효과 없음).
