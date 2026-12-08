# refsol.stokes3d — closed-form steady 3D Stokes flows

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/stokes3d.md)

[galerkin-refsol overview](overview.md)

References for grading 3D steady Stokes solvers. The cases are fully developed flow in a rectangular duct and in an
elliptic pipe, and the Ethier–Steinman Beltrami field used as a manufactured Stokes solution. They were derived
independently of the solver.

**Equations.** `-mu Laplacian u + grad p = f`, `div u = 0`; mu is the `dynamic_viscosity`. Duct and pipe flows run
along x with the uniform `pressure_gradient` G = −dp/dx and no body force. Their cross-section is centred at the
origin.

## Functions

The first argument is `points`; every other argument is keyword-only and SI.

| function | case | result |
|---|---|---|
| `rectangular_duct` | section −Ly/2 ≤ y ≤ Ly/2, −Lz/2 ≤ z ≤ Lz/2, `length = (Ly, Lz)` (full sides); points (y, z) | `RectangularDuctFlow`: `velocity` (along x), `volumetric_flow_rate`, per-point `term_count` and `truncation_bound`, `flow_rate_truncation_bound`, `flow_rate_term_count` |
| `rectangular_duct_wall_shear` | points on one wall (corners refused) | `WallShear`: `wall_shear_stress`, `term_count`, `truncation_bound` |
| `elliptic_pipe` | section x²/A² + y²/B² ≤ 1, `length = (2A, 2B)` (full axes); points (x, y) | `EllipticPipeFlow`: `velocity`, `volumetric_flow_rate` |
| `elliptic_pipe_wall_shear` | points on the ellipse | `WallShear` |
| `beltrami_flow` | `length` ℓ, `characteristic_velocity` U, `dynamic_viscosity`, `mass_density`; points (N, 3) | `BeltramiFlow`: `velocity`, `pressure`, `body_force_density` |

The wall shear stress is the drag per area that the fluid exerts on the wall, along the flow.

Example: `rectangular_duct([[0.0, 0.0]], length=(0.004, 0.0025), pressure_gradient=120.0,
dynamic_viscosity=2e-3)` gives the centreline velocity of a 4 mm × 2.5 mm duct.

## Solutions

- **Rectangular duct.** Half-widths a = Ly/2 and b = Lz/2. With i odd and s_i = iπ/(2a):
  - Velocity: `u = (G/(2 mu))(a^2 − y^2) − (16 a^2 G/(mu pi^3)) sum (−1)^((i−1)/2) cosh(s_i z)/cosh(s_i b)
    cos(s_i y)/i^3`.
    - The parabola is the closed-form sum of its own Fourier series. Every truncated sum therefore satisfies
      `Laplacian u = −G/mu` exactly.
    - Each point uses this y-expansion or the same with y and z exchanged, whichever has faster-decaying terms.
    - Terms are added until the tail bound falls below 1e-15 G min(a, b)²/mu, with at most 2e6 terms. The bound
      reached is returned for each point.
    - On the walls the velocity is exactly 0.
  - Flow rate: `Q = (4 b a^3 G/(3 mu))[1 − (192 a/(pi^5 b)) sum tanh(s_i b)/i^5]`. The sum is evaluated as
    `(31/32) zeta(5) − sum (1 − tanh(s_i b))/i^5`, whose tail decays exponentially. The series is
    taken with a the smaller half-width: Q is symmetric in a and b, and the other way round the bracket cancels.
  - Wall shear on z = ±b: `tau = G b − (8 b G/pi^2) sum_j cosh(t_j y)/cosh(t_j a)/j^2`, with t_j = jπ/(2b).
    - Since sum 1/j² = π²/8, the shear is 0 at the corners.
    - On y = ±a the formula is the same with y and z exchanged.
- **Elliptic pipe.** `u = (G/(2 mu)) A^2 B^2/(A^2 + B^2)(1 − x^2/A^2 − y^2/B^2)`, with
  `Q = pi G A^3 B^3/(4 mu (A^2 + B^2))`. The wall shear is `mu |grad u|`.
- **Ethier–Steinman Beltrami field.**
  - It is taken at t = 0, with a = π/4 and d = π/2 in the coordinates x/ℓ:
    - `u_x/U = −a[e^{a x} sin(a y + d z) + e^{a z} cos(a x + d y)]`, with u_y and u_z cyclic;
    - p/(ρU²) is the Ethier–Steinman pressure.
  - It is originally an unsteady Navier–Stokes solution that decays as e^{−ν d² t}: its convective term balances
    the pressure, `(u . grad) u = −grad p/rho`.
  - Here it is a steady Stokes solution with the body force `f = −mu Laplacian u + grad p = mu (d/ℓ)^2 u + grad p`.
    A Beltrami field satisfies Laplacian u = −(d/ℓ)² u.

**Sources.** Only sections are cited; equation numbers have not yet been checked against the originals.
- F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill (2006), section 3-3: fully developed duct flow,
  rectangular and elliptical sections.
- C. R. Ethier and D. A. Steinman, "Exact fully 3D Navier–Stokes solutions for benchmarking", *Int. J. Numer.
  Methods Fluids* 19 (1994) 369–375.

The series and closed forms were derived here directly.

## Self-checks

`tests/refsol/test_stokes3d_reference.py`. The bounds were fixed before the results.

- **Governing equations.** The fields are written again in mpmath (50 digits) and differenced with fourth-order
  stencils (h = 1e-5 of the length scale).
  - Momentum and continuity residuals: at most 1e-12 of the largest term.
  - Beltrami field: the Navier–Stokes balance and `−mu Laplacian u = mu (d/ℓ)^2 u` hold within 1e-12.
  - Duct series: `Laplacian u = −G/mu` within 1e-12 of G/mu.
  - refsol's double values match the mpmath fields within 1e-13.
- **Truncation bounds.**
  - The returned bounds cover the actual change from N to 4N terms (velocity at 50 points, flow rate, wall shear).
  - The y- and z-expansions agree within their bounds.
- **Flow rates.** Against quadrature: duct within 1e-12, ellipse within 1e-13.
- **Force balance.** The wall shear integrated around the perimeter equals G × area within 1e-12 (duct and ellipse).
- **Limits.**
  - A circular pipe matches `refsol.stokes.pipe_flow` within 1e-14.
  - Square duct: Darcy f Re = 56.908 with D_h = 4 Area/Perimeter; the literature value is 56.91.
  - A duct of aspect ratio 40 reaches plane Poiseuille flow at the centre.
- **Refusals:**
  - non-positive lengths, viscosity, density or velocity scale;
  - points outside the section, wall points off the wall, and corners;
  - non-finite numbers, booleans and text.

The duct-series formula had already been seen in the definitions of an earlier 3D Stokes cross-check. No solver
code or solver test was read.

## Limits

Steady, incompressible, Newtonian flow with no inertia. The ducts are infinitely long, fully developed flows. The
Beltrami field is a manufactured solution with its body force, not a free flow.
