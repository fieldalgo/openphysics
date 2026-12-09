# refsol.eddy_current_3d — closed-form 3D eddy currents

**English** | [한국어](../../locales/ko/pages/packages/galerkin-refsol/eddy_current_3d.md)

[galerkin-refsol overview](overview.md)

Quasi-static 3D references for grading a 3D eddy-current solver: a conducting sphere and an infinite
cylinder in a uniform time-harmonic field, and the DC inductance of a circular loop. Derived without the
solver they grade.

**Convention.** Public complex values follow `exp(-i omega t)`, written directly: `E = i omega A` (Coulomb
gauge, no scalar potential in these cases), `Laplacian A + k^2 A = 0` in a conductor with
`k^2 = i omega mu sigma`, `k = (1 + i)/delta`, `delta = sqrt(2/(omega mu sigma))`. Displacement current is
neglected. The applied field is the uniform `magnetic_flux_density` B0 = mu0 H0 along z (real or complex).
A passive body absorbs `P = (omega/2) Im(m . B0*) >= 0`.

## Functions

| function | case | result |
|---|---|---|
| `sphere_fields`, `sphere_response` | sphere of `radius` a (centre at the origin), `electrical_conductivity`, `relative_permeability` | A, B, H, E, J at (Q, 3) Cartesian points; dipole moment m, absorbed power, skin depth |
| `cylinder_fields`, `cylinder_response` | infinite cylinder, axis z, axial applied field | A, B, H, E, J; absorbed power per metre, effective relative permeability, surface impedance |
| `coaxial_loop_mutual_inductance` | coaxial filaments of radii `position = (r1, r2)` at axial distance `length` | M (H), elliptic integrals |
| `loop_inductance` | loop `position = (R, rho)`: loop radius R, round wire radius rho, uniform DC current | L (H) by quadrature |

## Derivations

- **Sphere.** Inside `A_phi = C j1(kr) sin(theta)`; outside `A_phi = (B0 r/2 + mu0 m/(4 pi r^2)) sin(theta)`.
  For `A_phi = f(r) sin(theta)`: `B_r = (2f/r) cos(theta)` and `B_theta = -(1/r)(r f)' sin(theta)`, with
  `d(x j1(x))/dx = x j0(x) - j1(x)`. Continuity of `B_r` and `H_theta` at r = a gives, with x = ka,
  `g = mu_r j1(x)/(x j0(x) - j1(x))` and `M = mu0 m/(4 pi a^3)`:
  `M = B0 (2g - 1)/(2(1 + g))`, so `m = 2 pi a^3 H0 (2g - 1)/(1 + g)`.
- **Sphere, source check.** For mu_r = 1 this is `-2 pi a^3 H0 [1 - 3/x^2 + (3/x) cot x]`.
  - Landau & Lifshitz, *Electrodynamics of Continuous Media*, §59, problem 1, gives (Gaussian, `exp(-i omega t)`)
    `m_G = V alpha H` with `V = 4 pi a^3/3` and `alpha = -(3/8 pi)[1 - 3/(ak)^2 + (3/(ak)) cot(ak)]`.
  - The dipole-to-applied field ratio is `m_G/(r^3 H)` in Gaussian units and `m_SI/(4 pi r^3 H0)` in SI,
    so `m_SI = 4 pi V alpha H0`.
- **Sphere, limits.** Low frequency: `m -> 4 pi a^3 H0 (mu_r - 1)/(mu_r + 2)` and
  `P -> (pi/15) sigma omega^2 a^5 B0^2 (3 mu_r/(mu_r + 2))^2`. Skin limit, with `eps = mu_r delta/a`:
  `m = -2 pi a^3 H0 [1 - (3/2) eps (1 + i) + O(eps^2)]` and `P = 3 pi a^2 H0^2 R_s (1 - eps + O(eps^2))`,
  with `R_s = 1/(sigma delta)`.
- **Cylinder.** `H_z = H0 J0(kr)/J0(ka)` inside. `E_phi = -H_z'/sigma = H0 k J1(kr)/(sigma J0(ka)) = i omega A_phi`.
  The power per metre is `-pi a |H0|^2 Re(k J1(ka)/(sigma J0(ka)))`; the effective `mu_r` is
  `mu_r 2 J1(ka)/(ka J0(ka))`. Limits: `P' -> pi sigma omega^2 (mu_r B0)^2 a^4/16` at low frequency; in the
  skin limit the surface impedance tends to the half-space value `-(1 - i) R_s` and `P' -> pi a H0^2 R_s`.
- **Loop.** `M = mu0 sqrt(r1 r2)[(2/k - k) K(k^2) - (2/k) E(k^2)]` with `k^2 = 4 r1 r2/((r1 + r2)^2 + d^2)`
  (Maxwell; Grover, *Inductance Calculations*, 1946).
  - The self-inductance of a uniform-current round wire is `L = (1/S^2) integral integral M dS dS'` over the
    wire cross-section.
  - It is integrated in polar coordinates around each point, where the logarithmic singularity becomes
    `s ln s`: `s = s_max t^2` with Gauss-Legendre in t and a trapezoid in angle.
  - Thin wire: `L ~ mu0 R [ln(8R/rho) - 7/4]` up to `O((rho/R)^2 ln)`.
- **Numerics.** Spherical Bessel functions are used through `e^{iz} j1` and `e^{iz}(z j0 - j1)`,
  cylindrical ones through `jve`, so `a/delta = 1e4` stays finite.

## Self-checks

`tests/refsol/test_eddy_current_3d.py`:
- **Sphere:**
  - The dipole moment matches Landau–Lifshitz (1e-12).
  - The fields satisfy `B = curl A`, `curl E = i omega B` and `curl H = J` by fourth-order differences.
  - Normal B and tangential H are continuous at r = a, and the far field is the uniform field plus the dipole.
  - The absorbed power equals `scipy.integrate` of `|J|^2/(2 sigma)` and the surface Poynting inflow (1e-9).
  - Low-frequency (1e-5) and skin limits hold, as do finiteness at `a/delta = 1e4` and regularity at the centre.
- **Cylinder:**
  - The same Maxwell checks hold.
  - The power by quadrature (1e-9) and the mean B (1e-9) match.
  - The low-frequency and skin limits hold.
- **Loop:**
  - The elliptic M matches Neumann's line integral (1e-10).
  - The self-inductance agrees between a second quadrature (plain Gauss-Legendre in s and angle) to 1e-8 and a
    refined one to 1e-10.
  - It approaches the thin-wire form with a `(rho/R)^2 ln` bound and scales with size.
- **Refusals.**

## Limits

Quasi-static only; real `mu_r`. Infinite cylinder (no ends). The loop is DC only (no skin effect in the wire).
The outside E of the sphere is `i omega A` in the origin-centred Coulomb gauge; the source of the applied
field fixes any added electrostatic part.
