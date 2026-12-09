# refsol.eddy_current_3d — 3D 와전류 닫힌 해

[English](../../../../../packages/galerkin-refsol/eddy_current_3d.md) | **한국어**

[galerkin-refsol 개요](overview.md)

3D 와전류 솔버를 판정할 준정적 3D 기준해입니다. 균일 시간 조화 자기장 속 도체 구와 무한 원통, 원형 고리의 직류
인덕턴스를 다룹니다. 평가 대상 솔버와 독립으로 유도했습니다.

**규약.** 공개 복소값은 `exp(-i omega t)`이며 그대로 적었습니다: `E = i omega A`(쿨롱 게이지, 이 사례들에는 스칼라
퍼텐셜 없음), 도체 안 `Laplacian A + k^2 A = 0`, `k^2 = i omega mu sigma`, `k = (1 + i)/delta`,
`delta = sqrt(2/(omega mu sigma))`. 변위 전류는 무시합니다. 인가장은 z 방향 균일 `magnetic_flux_density`
B0 = mu0 H0(실수 또는 복소)입니다. 수동 물체의 흡수 전력은 `P = (omega/2) Im(m . B0*) >= 0`입니다.

## 함수

| 함수 | 사례 | 결과 |
|---|---|---|
| `sphere_fields`, `sphere_response` | `radius` a 구(중심 원점), `electrical_conductivity`, `relative_permeability` | (Q, 3) 직교 좌표 점의 A, B, H, E, J; 쌍극자 모멘트 m, 흡수 전력, 표피 깊이 |
| `cylinder_fields`, `cylinder_response` | z 축 무한 원통, 축 방향 인가장 | A, B, H, E, J; 미터당 흡수 전력, 유효 비투자율, 표면 임피던스 |
| `coaxial_loop_mutual_inductance` | 반지름 `position = (r1, r2)`, 축 거리 `length`인 동축 필라멘트 | M(H), 타원 적분 |
| `loop_inductance` | 고리 `position = (R, rho)`: 고리 반지름 R, 둥근 도선 반지름 rho, 균일 직류 | 수치 적분 L(H) |

## 유도 요약

- **구.** 안 `A_phi = C j1(kr) sin(theta)`, 밖 `A_phi = (B0 r/2 + mu0 m/(4 pi r^2)) sin(theta)`.
  `A_phi = f(r) sin(theta)`이면 `B_r = (2f/r) cos(theta)`, `B_theta = -(1/r)(r f)' sin(theta)`이고
  `d(x j1(x))/dx = x j0(x) - j1(x)`입니다. r = a에서 `B_r`, `H_theta` 연속으로, x = ka,
  `g = mu_r j1(x)/(x j0(x) - j1(x))`, `M = mu0 m/(4 pi a^3)`일 때
  `M = B0 (2g - 1)/(2(1 + g))`, 따라서 `m = 2 pi a^3 H0 (2g - 1)/(1 + g)`입니다.
- **구, 출처 대조.** mu_r = 1에서 `-2 pi a^3 H0 [1 - 3/x^2 + (3/x) cot x]`입니다.
  - Landau & Lifshitz, *Electrodynamics of Continuous Media* §59 문제 1은 (가우스, `exp(-i omega t)`)
    `m_G = V alpha H`, `V = 4 pi a^3/3`, `alpha = -(3/8 pi)[1 - 3/(ak)^2 + (3/(ak)) cot(ak)]`를 줍니다.
  - 쌍극자장과 인가장의 비는 가우스에서 `m_G/(r^3 H)`, SI에서 `m_SI/(4 pi r^3 H0)`이므로 `m_SI = 4 pi V alpha H0`입니다.
- **구, 극한.** 저주파: `m -> 4 pi a^3 H0 (mu_r - 1)/(mu_r + 2)`,
  `P -> (pi/15) sigma omega^2 a^5 B0^2 (3 mu_r/(mu_r + 2))^2`. 표피 극한(`eps = mu_r delta/a`):
  `m = -2 pi a^3 H0 [1 - (3/2) eps (1 + i) + O(eps^2)]`, `P = 3 pi a^2 H0^2 R_s (1 - eps + O(eps^2))`,
  `R_s = 1/(sigma delta)`.
- **원통.** 안 `H_z = H0 J0(kr)/J0(ka)`. `E_phi = -H_z'/sigma = H0 k J1(kr)/(sigma J0(ka)) = i omega A_phi`.
  미터당 전력 `-pi a |H0|^2 Re(k J1(ka)/(sigma J0(ka)))`, 유효 `mu_r`는 `mu_r 2 J1(ka)/(ka J0(ka))`.
  극한: 저주파 `P' -> pi sigma omega^2 (mu_r B0)^2 a^4/16`; 표피 극한에서 표면 임피던스는 반공간 값
  `-(1 - i) R_s`로, `P' -> pi a H0^2 R_s`.
- **고리.** `M = mu0 sqrt(r1 r2)[(2/k - k) K(k^2) - (2/k) E(k^2)]`, `k^2 = 4 r1 r2/((r1 + r2)^2 + d^2)`
  (Maxwell; Grover, *Inductance Calculations*, 1946).
  - 균일 전류 둥근 도선의 자기 인덕턴스는 도선 단면에 대한 `L = (1/S^2) integral integral M dS dS'`입니다.
  - 각 점 둘레 극좌표로 적분해 로그 특이점이 `s ln s`가 됩니다: `s = s_max t^2`, t는 Gauss-Legendre, 각도는 사다리꼴.
  - 가는 도선: `L ~ mu0 R [ln(8R/rho) - 7/4]`, 차이는 `O((rho/R)^2 ln)`.
- **수치.** 구면 Bessel은 `e^{iz} j1`, `e^{iz}(z j0 - j1)`로, 원통 Bessel은 `jve`로 써서 `a/delta = 1e4`에서도 유한합니다.

## 자체 검사

`tests/refsol/test_eddy_current_3d.py`:
- **구:**
  - 쌍극자 모멘트가 Landau–Lifshitz와 맞습니다(1e-12).
  - 4차 차분으로 `B = curl A`, `curl E = i omega B`, `curl H = J`를 만족합니다.
  - r = a에서 법선 B·접선 H가 연속이고, 먼 곳 장은 균일장 + 쌍극자입니다.
  - 흡수 전력이 `|J|^2/(2 sigma)`의 `scipy.integrate` 적분, 표면 포인팅 유입과 같습니다(1e-9).
  - 저주파(1e-5)·표피 극한이 맞고, `a/delta = 1e4`에서 유한하며 중심에서 정칙입니다.
- **원통:**
  - 같은 맥스웰 검사를 통과합니다.
  - 적분한 전력(1e-9)과 평균 B(1e-9)가 맞습니다.
  - 저주파·표피 극한이 맞습니다.
- **고리:**
  - 타원 M이 Neumann 선적분과 맞습니다(1e-10).
  - 자기 인덕턴스가 두 번째 적분(s·각도 모두 일반 Gauss-Legendre)과 1e-8, 더 고운 적분과 1e-10까지 일치합니다.
  - `(rho/R)^2 ln` 한계로 가는 도선 꼴에 다가가고 크기에 비례합니다.
- **거부.**

## 한계

준정적만, 실수 `mu_r`. 무한 원통(끝 없음). 고리는 직류만(도선 표피 효과 없음). 구 밖 E는 원점 기준 쿨롱 게이지의
`i omega A`이며, 인가장의 원천이 더해질 정전 부분을 정합니다.
