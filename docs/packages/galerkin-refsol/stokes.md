# refsol.stokes — closed-form steady Stokes flows

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/stokes.md)

[galerkin-refsol overview](overview.md)

References for grading steady incompressible Stokes solvers. The cases are channel (Couette–Poiseuille), pipe
(Hagen–Poiseuille), the flow between rotating cylinders (Taylor–Couette) and Kovasznay's flow. They were derived
independently of the solver.

**Equations.** `-mu Laplacian u + grad p = f`, `div u = 0`, with no inertia; mu is the `dynamic_viscosity`.

**Pressure constant.** The pressure has zero mean over each case's domain. For the pipe and the annulus the mean
is weighted by the circumference 2πr.

**Wall shear stress.** The tangential force per area that the fluid exerts on a wall (the drag on the wall),
along the direction stated for each case.

## Functions

The first argument is `points` (N, 2); every other argument is keyword-only and SI.

| function | case | result |
|---|---|---|
| `channel_flow` | walls y = 0 (at rest) and y = h (`wall_velocity` U along x); `length = (L, h)`; `pressure_gradient` G = −dp/dx | `ChannelFlow`: `velocity`, `pressure`, `volumetric_flow_rate_per_depth`, `wall_shear_stress` (along x on y = 0 and y = h) |
| `pipe_flow` | `radius` R, `length` L along z; points are (r, z) | `PipeFlow`: `velocity` (u_r, u_z), `pressure`, `volumetric_flow_rate`, `wall_shear_stress` |
| `taylor_couette` | `radius = (a, b)`, `angular_velocity = (Ω1, Ω2)` (counterclockwise positive); optional `mass_density` | `TaylorCouetteFlow`: Cartesian `velocity`, `pressure`, `moment_per_depth` on the inner and outer cylinders |
| `kovasznay` | `length` ℓ, `characteristic_velocity` U, `mass_density`, the box `lower_corner_position` and `upper_corner_position` | `KovasznayFlow`: `velocity`, `pressure`, `body_force_density` (the Stokes form) |

## Solutions

- **Channel.**
  - Velocity: `u = U y/h + G y (h − y)/(2 mu)`, v = 0.
  - Pressure: `p = −G (x − L/2)`.
  - Flow per depth: `q = U h/2 + G h^3/(12 mu)`.
  - Wall shear along x: `tau(0) = mu U/h + G h/2` and `tau(h) = −(mu U/h − G h/2)`.
- **Pipe.**
  - Velocity: `u_z = G (R^2 − r^2)/(4 mu)`.
  - Pressure: `p = −G (z − L/2)`.
  - Flow rate: `Q = pi G R^4/(8 mu)`.
  - Wall shear along z: `tau = G R/2`.
- **Taylor–Couette.**
  - Velocity: `u_theta = A r + B/r`, with `A = (Ω2 b^2 − Ω1 a^2)/(b^2 − a^2)` and
    `B = (Ω1 − Ω2) a^2 b^2/(b^2 − a^2)`.
  - Shear stress: `tau_r_theta = −2 mu B/r^2`.
  - Moment per metre that the fluid exerts on the inner cylinder: `4 pi mu a^2 b^2 (Ω2 − Ω1)/(b^2 − a^2)`. On the
    outer cylinder it is the negative of this.
  - **Pressure.**
    - The Stokes pressure is zero.
    - The same velocity also solves Navier–Stokes, but there the centrifugal pressure `dp/dr = rho u_theta^2/r`
      appears.
    - With `mass_density` the function returns that pressure instead, `rho (A^2 r^2/2 + 2 A B ln r − B^2/(2 r^2))`
      shifted to zero mean, as a report-only quantity.
- **Kovasznay.**
  - Constants: `Re = rho U ℓ/mu`, and `lambda = Re/2 − sqrt(Re^2/4 + 4 pi^2)`, computed as
    `−4 pi^2/(Re/2 + sqrt(Re^2/4 + 4 pi^2))` so that it does not cancel at large Re.
  - Velocity: `u = U (1 − e^(lambda x/ℓ) cos(2 pi y/ℓ))` and `v = U (lambda/(2 pi)) e^(lambda x/ℓ) sin(2 pi y/ℓ)`.
  - Pressure: `p = −(rho U^2/2) e^(2 lambda x/ℓ)`, shifted to zero mean over the box.
  - These fields solve Navier–Stokes, `rho (u·grad) u = −grad p + mu Laplacian u`. With the returned force
    `f = −rho (u·grad) u` the same fields are an exact Stokes solution.
  - The usual box is [−ℓ/2, ℓ] × [−ℓ/2, 3ℓ/2].

## Self-checks

`tests/refsol/test_stokes.py`. The bounds were fixed before the results.

- **Governing equations.** The test writes every field again in mpmath (50 digits) and differences it with
  fourth-order central stencils (h = 1e-3 of the length scale).
  - The momentum residual (cylindrical operators for the pipe; Navier–Stokes and the Stokes form for Kovasznay;
    the radial balance of the Navier–Stokes pressure for Taylor–Couette) and the continuity residual are at most
    1e-9 of the largest term. Measured: at most 3.2e-11.
  - refsol's double values match within 1e-13.
- **Walls.** The no-slip, moving and rotating walls hold within 1e-15 of the velocity scale. Kovasznay matches on
  the box boundary within 1e-13.
- **Classic values.** Flow rates, wall shear stresses and moments are recomputed by mpmath quadrature and
  differentiation, and λ by mpmath's root. All agree within 1e-13.
- **Pressure mean.** Zero within 1e-13 of the pressure scale.
- **Refusals:**
  - non-positive viscosity, density, lengths or velocity scale;
  - inner radius not below outer radius;
  - an inverted box;
  - points outside the domain;
  - non-finite numbers, booleans and text.

## Limits

Steady, incompressible, Newtonian flow. Stokes flow (no inertia) except for the report-only Navier–Stokes pressure
of Taylor–Couette and the Navier–Stokes reading of Kovasznay's flow. Infinite channels, pipes and cylinders; the
stated length only fixes the pressure constant.
