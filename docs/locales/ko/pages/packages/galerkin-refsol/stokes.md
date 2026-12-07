# refsol.stokes — 정상 Stokes 유동 닫힌 꼴

[English](../../../../../packages/galerkin-refsol/stokes.md) | **한국어**

[galerkin-refsol 개요](overview.md)

정상 비압축 Stokes 솔버를 판정할 기준해입니다. 다루는 사례는 채널(Couette–Poiseuille), 원관(Hagen–Poiseuille),
회전 원통 사이 유동(Taylor–Couette), Kovasznay 유동입니다. 솔버와 독립으로 유도했습니다.

**방정식.** `-mu Laplacian u + grad p = f`, `div u = 0`(관성 없음). mu는 `dynamic_viscosity`입니다.

**압력 상수.** 압력은 각 사례 영역에서 평균이 0입니다. 원관과 환형은 둘레 2πr로 가중합니다.

**벽 전단 응력.** 유체가 벽에 주는 단위 면적당 접선 힘(벽이 받는 끌림)이고, 사례마다 밝힌 방향으로 부호를 붙입니다.

## 함수

첫 인자는 `points` (N, 2)이고, 나머지는 keyword-only SI입니다.

| 함수 | 사례 | 결과 |
|---|---|---|
| `channel_flow` | 벽 y = 0(정지)과 y = h(x 방향 `wall_velocity` U), `length = (L, h)`, `pressure_gradient` G = −dp/dx | `ChannelFlow`: `velocity`, `pressure`, `volumetric_flow_rate_per_depth`, `wall_shear_stress`(y = 0과 y = h에서 x 방향) |
| `pipe_flow` | `radius` R, z 방향 `length` L. points는 (r, z) | `PipeFlow`: `velocity`(u_r, u_z), `pressure`, `volumetric_flow_rate`, `wall_shear_stress` |
| `taylor_couette` | `radius = (a, b)`, `angular_velocity = (Ω1, Ω2)`(반시계 양수), 선택 `mass_density` | `TaylorCouetteFlow`: 직교좌표 `velocity`, `pressure`, 안쪽·바깥 원통의 `moment_per_depth` |
| `kovasznay` | `length` ℓ, `characteristic_velocity` U, `mass_density`, 상자 `lower_corner_position`·`upper_corner_position` | `KovasznayFlow`: `velocity`, `pressure`, `body_force_density`(Stokes 꼴) |

## 해

- **채널.**
  - 속도: `u = U y/h + G y (h − y)/(2 mu)`, v = 0
  - 압력: `p = −G (x − L/2)`
  - 깊이당 유량: `q = U h/2 + G h^3/(12 mu)`
  - x 방향 벽 전단: `tau(0) = mu U/h + G h/2`, `tau(h) = −(mu U/h − G h/2)`
- **원관.**
  - 속도: `u_z = G (R^2 − r^2)/(4 mu)`
  - 압력: `p = −G (z − L/2)`
  - 유량: `Q = pi G R^4/(8 mu)`
  - z 방향 벽 전단: `tau = G R/2`
- **Taylor–Couette.**
  - 속도: `u_theta = A r + B/r`, `A = (Ω2 b^2 − Ω1 a^2)/(b^2 − a^2)`, `B = (Ω1 − Ω2) a^2 b^2/(b^2 − a^2)`
  - 전단 응력: `tau_r_theta = −2 mu B/r^2`
  - 유체가 안쪽 원통에 주는 미터당 모멘트: `4 pi mu a^2 b^2 (Ω2 − Ω1)/(b^2 − a^2)`. 바깥 원통에는 그 음수입니다.
  - **압력.**
    - Stokes 압력은 0입니다.
    - 같은 속도는 Navier–Stokes도 풀지만, 그때는 원심 압력 `dp/dr = rho u_theta^2/r`이 생깁니다.
    - `mass_density`를 주면 그 압력 `rho (A^2 r^2/2 + 2 A B ln r − B^2/(2 r^2))`을 평균 0으로 옮겨 대신
      돌려줍니다. 보고용입니다.
- **Kovasznay.**
  - 상수: `Re = rho U ℓ/mu`. `lambda = Re/2 − sqrt(Re^2/4 + 4 pi^2)`는 큰 Re에서 상쇄가 없도록
    `−4 pi^2/(Re/2 + sqrt(Re^2/4 + 4 pi^2))`로 계산합니다.
  - 속도: `u = U (1 − e^(lambda x/ℓ) cos(2 pi y/ℓ))`, `v = U (lambda/(2 pi)) e^(lambda x/ℓ) sin(2 pi y/ℓ)`
  - 압력: `p = −(rho U^2/2) e^(2 lambda x/ℓ)`를 상자 평균 0으로 옮긴 값
  - 이 장은 Navier–Stokes `rho (u·grad) u = −grad p + mu Laplacian u`를 풉니다. 돌려주는 힘 `f = −rho (u·grad) u`를
    쓰면 같은 장이 정확한 Stokes 해가 됩니다.
  - 흔히 쓰는 상자는 [−ℓ/2, ℓ] × [−ℓ/2, 3ℓ/2]입니다.

## 자체 점검

`tests/refsol/test_stokes.py`. 한계값은 결과 전에 정했습니다.

- **지배 방정식.** 시험은 모든 장을 mpmath(50자리)로 다시 쓰고, 4차 중앙차분(h = 길이 척도의 1e-3)으로 미분합니다.
  - 운동량 잔차(원관은 원통 연산자, Kovasznay는 Navier–Stokes와 Stokes 꼴, Taylor–Couette는 Navier–Stokes 압력의
    반경 균형)와 연속식 잔차는 가장 큰 항의 1e-9 이하이고, 실측 최대 3.2e-11입니다.
  - refsol의 double 값은 1e-13 안에서 맞습니다.
- **벽.** 점착, 움직이는 벽, 회전 벽이 속도 척도의 1e-15 안에서 성립합니다. Kovasznay는 상자 경계에서 1e-13 안에서
  맞습니다.
- **고전 값.** 유량, 벽 전단, 모멘트를 mpmath 적분·미분으로, λ를 mpmath 근으로 다시 계산합니다. 모두 1e-13 안에서
  맞습니다.
- **압력 평균.** 압력 척도의 1e-13 안에서 0입니다.
- **거부:**
  - 0 이하의 점성·밀도·길이·속도 척도
  - 바깥 반지름보다 작지 않은 안쪽 반지름
  - 뒤집힌 상자
  - 영역 밖 points
  - 유한하지 않은 수, 부울, 문자열

## 한계

정상, 비압축, 뉴턴 유동입니다. Stokes 유동(관성 없음)이며, 예외는 Taylor–Couette의 보고용 Navier–Stokes 압력과
Kovasznay 유동의 Navier–Stokes 해석입니다. 채널·관·원통은 무한하고, 밝힌 길이는 압력 상수만 정합니다.
