# refsol.stokes3d — 정상 3D Stokes 유동 닫힌 꼴

[English](../../../../../packages/galerkin-refsol/stokes3d.md) | **한국어**

[galerkin-refsol 개요](overview.md)

정상 3D Stokes 솔버를 판정할 기준해입니다. 다루는 사례는 직사각 덕트와 타원관의 완전 발달 유동, 그리고 Stokes 제조해로
쓰는 Ethier–Steinman Beltrami 장입니다. 솔버와 독립으로 유도했습니다.

**방정식.** `-mu Laplacian u + grad p = f`, `div u = 0`. mu는 `dynamic_viscosity`입니다. 덕트와 관 유동은 x 방향으로 흐르고,
균일한 `pressure_gradient` G = −dp/dx를 받으며 체적력은 없습니다. 단면 중심이 원점입니다.

## 함수

첫 인자는 `points`이고, 나머지는 모두 키워드 전용이며 SI입니다.

| 함수 | 사례 | 결과 |
|---|---|---|
| `rectangular_duct` | 단면 −Ly/2 ≤ y ≤ Ly/2, −Lz/2 ≤ z ≤ Lz/2, `length = (Ly, Lz)`(전체 변), points (y, z) | `RectangularDuctFlow`: `velocity`(x 방향), `volumetric_flow_rate`, 점별 `term_count`·`truncation_bound`, `flow_rate_truncation_bound`, `flow_rate_term_count` |
| `rectangular_duct_wall_shear` | 한 벽 위의 점(꼭짓점 거부) | `WallShear`: `wall_shear_stress`, `term_count`, `truncation_bound` |
| `elliptic_pipe` | 단면 x²/A² + y²/B² ≤ 1, `length = (2A, 2B)`(전체 축), points (x, y) | `EllipticPipeFlow`: `velocity`, `volumetric_flow_rate` |
| `elliptic_pipe_wall_shear` | 타원 위의 점 | `WallShear` |
| `beltrami_flow` | `length` ℓ, `characteristic_velocity` U, `dynamic_viscosity`, `mass_density`, points (N, 3) | `BeltramiFlow`: `velocity`, `pressure`, `body_force_density` |

벽 전단은 유체가 벽에 주는 단위 면적당 끌힘이며, 방향은 흐름 방향입니다.

예: `rectangular_duct([[0.0, 0.0]], length=(0.004, 0.0025), pressure_gradient=120.0, dynamic_viscosity=2e-3)`는
4 mm × 2.5 mm 덕트의 중심 속도입니다.

## 해

- **직사각 덕트.** 반폭은 a = Ly/2, b = Lz/2입니다. i는 홀수, s_i = iπ/(2a)일 때:
  - 속도: `u = (G/(2 mu))(a^2 − y^2) − (16 a^2 G/(mu pi^3)) sum (−1)^((i−1)/2) cosh(s_i z)/cosh(s_i b)
    cos(s_i y)/i^3`.
    - 포물선은 자기 Fourier 급수의 닫힌 꼴 합입니다. 그래서 잘린 합도 모두 `Laplacian u = −G/mu`를 정확히 만족합니다.
    - 점마다 이 y 전개와 y·z를 바꾼 전개 가운데 항이 더 빨리 줄어드는 쪽을 씁니다.
    - 꼬리 상계가 1e-15 G min(a, b)²/mu 아래가 될 때까지 항을 더합니다(최대 2e6항). 도달한 상계를 점마다 돌려줍니다.
    - 벽 위에서 속도는 정확히 0입니다.
  - 유량: `Q = (4 b a^3 G/(3 mu))[1 − (192 a/(pi^5 b)) sum tanh(s_i b)/i^5]`. 합은
    `(31/32) zeta(5) − sum (1 − tanh(s_i b))/i^5`로 계산하며, 그 꼬리는 지수적으로 줄어듭니다. 급수는
    a를 작은 반폭으로 잡아 계산합니다. Q는 a, b에 대칭이고, 반대로 잡으면 괄호 안에서 상쇄가 일어납니다.
  - z = ±b 벽의 전단: `tau = G b − (8 b G/pi^2) sum_j cosh(t_j y)/cosh(t_j a)/j^2`, t_j = jπ/(2b).
    - sum 1/j² = π²/8이므로 꼭짓점에서 전단은 0입니다.
    - y = ±a 벽은 y와 z를 바꾼 같은 식입니다.
- **타원관.** `u = (G/(2 mu)) A^2 B^2/(A^2 + B^2)(1 − x^2/A^2 − y^2/B^2)`, `Q = pi G A^3 B^3/(4 mu (A^2 + B^2))`. 벽 전단은
  `mu |grad u|`입니다.
- **Ethier–Steinman Beltrami 장.**
  - t = 0에서, x/ℓ 좌표로 a = π/4, d = π/2를 씁니다:
    - `u_x/U = −a[e^{a x} sin(a y + d z) + e^{a z} cos(a x + d y)]`이고, u_y와 u_z는 순환입니다;
    - p/(ρU²)는 Ethier–Steinman 압력입니다.
  - 원래 e^{−ν d² t}로 감쇠하는 비정상 Navier–Stokes 해입니다. 대류항이 압력과 균형을 이룹니다:
    `(u . grad) u = −grad p/rho`.
  - 여기서는 체적력 `f = −mu Laplacian u + grad p = mu (d/ℓ)^2 u + grad p`를 곁들인 정상 Stokes 해로 씁니다. Beltrami 장은
    Laplacian u = −(d/ℓ)² u를 만족합니다.

**출처.** 원문과 식 번호를 아직 대조하지 않아 절만 인용합니다.
- F. M. White, *Viscous Fluid Flow*, 3판, McGraw-Hill (2006), 3-3절: 완전 발달 덕트 유동, 직사각·타원 단면.
- C. R. Ethier and D. A. Steinman, "Exact fully 3D Navier–Stokes solutions for benchmarking", *Int. J. Numer. Methods
  Fluids* 19 (1994) 369–375.

급수와 닫힌 꼴은 여기서 직접 유도했습니다.

## 자체 검사

`tests/refsol/test_stokes3d_reference.py`. 기준은 결과보다 먼저 정했습니다.

- **지배 방정식.** 장을 mpmath(50자리)로 다시 쓰고 4차 차분(h = 길이 척도의 1e-5)으로 미분합니다.
  - 운동량·연속 잔차: 가장 큰 항의 1e-12 이하.
  - Beltrami 장: Navier–Stokes 균형과 `−mu Laplacian u = mu (d/ℓ)^2 u`가 1e-12 이내.
  - 덕트 급수: `Laplacian u = −G/mu`가 G/mu의 1e-12 이내.
  - refsol의 double 값이 mpmath 장과 1e-13 이내로 일치.
- **절단 상계.**
  - 돌려준 상계가 N항에서 4N항으로 늘릴 때의 실제 변화를 덮습니다(속도 50점, 유량, 벽 전단).
  - y 전개와 z 전개가 두 상계 안에서 일치합니다.
- **유량.** 적분과 비교해 덕트는 1e-12, 타원은 1e-13 이내.
- **힘 균형.** 둘레를 따라 적분한 벽 전단이 G × 면적과 1e-12 이내로 같습니다(덕트·타원).
- **극한.**
  - 원관이 `refsol.stokes.pipe_flow`와 1e-14 이내로 일치합니다.
  - 정사각 덕트: D_h = 4 면적/둘레로 Darcy f Re = 56.908, 문헌값은 56.91입니다.
  - 종횡비 40인 덕트는 중심에서 평판 Poiseuille 유동에 이릅니다.
- **거부:**
  - 양수가 아닌 길이, 점성, 밀도, 속도 척도;
  - 단면 밖 점, 벽에 없는 벽 점, 꼭짓점;
  - 유한하지 않은 수, 불리언, 문자열.

덕트 급수 식은 앞선 3D Stokes 대조의 정의서에서 이미 본 적이 있습니다. 솔버 코드와 솔버 시험은 읽지 않았습니다.

## 한계

정상, 비압축, 뉴턴 유체이며 관성은 없습니다. 덕트는 무한히 긴 완전 발달 유동입니다. Beltrami 장은 체적력을 곁들인 제조해이며
자유 유동이 아닙니다.
