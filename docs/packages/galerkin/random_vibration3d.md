# Random base vibration of a supported 3D solid

[한국어](../../locales/ko/pages/packages/galerkin/random_vibration3d.md)

Use `galerkin.random_vibration3d.solve_random_vibration_3d` when the supports of a solid are shaken by a random acceleration, as on a shaker table. You give a one-sided base-acceleration power spectral density (PSD). The function returns response PSDs of displacement, acceleration and stress at chosen points, RMS values over the band for the whole mesh, and the participation factors and effective masses of the modes. The mesh is a `Mesh3D` (linear tetrahedra, which are too stiff in bending) or a straight-sided `QuadraticMesh3D` (ten-node tetrahedra, whose stresses are the volume means of each element).

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.random_vibration3d import solve_random_vibration_3d

g = 9.80665
mesh = box_mesh(.12, .018, .012, 32, 4, 4, diagonals="alternating")
clamp = {(n, a): 0.0 for n in mesh.boundary["x0"] for a in range(3)}
response = solve_random_vibration_3d(
    mesh, youngs_modulus=70e9, poisson_ratio=.33, mass_density=2700., prescribed_displacement=clamp,
    excitation_direction=(0., 0., 1.), frequency=[20., 80., 350., 2000.],
    base_acceleration_spectral_density=g**2 * np.array([.01, .04, .04, .007]),
    mode_count=6, modal_damping_ratio=.02, response_nodes=mesh.boundary["x1"],
)
tip = mesh.boundary["x1"]
print(response.rms_displacement[tip, 2].mean(), response.effective_mass / response.total_mass)
```

Four-node tetrahedra are too stiff for a slender or thin solid: with fewer than 6 across the thickness, deflections come out
too small and frequencies too high, and the solver [warns](slender_solid3d.md).

## Model

Lengths are in metres. Young's modulus (Pa), Poisson ratio and density (kg/m³) are scalars or region mappings, as for [structural modes](structural_modes3d.md). Every supported (node, component) pair moves with one rigid base translation along `excitation_direction`, which is normalized. Prescribed displacements must be zero: they are measured relative to the base. Remaining surfaces are traction-free.

With $r$ the base direction repeated at every node, the free components satisfy $M\ddot u + C\dot u + Ku = -(Mr)\,a_b(t)$. Here $u$ is the displacement relative to the base and $(Mr)$ keeps the consistent-mass coupling to the supported nodes. The lowest `mode_count` mass-normalized modes $\phi_i$ are superposed. The participation factor is $\Gamma_i=\phi_i^T(Mr)$ in kg^1/2 and the effective mass $\Gamma_i^2$ in kg. Give either `modal_damping_ratio` $\zeta$ (one value, or one per mode, each above 0; it is a fraction, 2 % is 0.02, and 1 or more is solved with a warning) or the Rayleigh coefficients `mass_proportional_damping_coefficient` $\alpha$ (1/s) and `stiffness_proportional_damping_coefficient` $\beta$ (s). Rayleigh damping gives $\zeta_i=\alpha/(2\omega_i)+\beta\omega_i/2$. Damping acts on the motion relative to the base.

Per unit base acceleration, mode $i$ responds with $H_i=-\Gamma_i/(\omega_i^2-\omega^2-2i\zeta_i\omega_i\omega)$. The relative displacement is $\sum\phi_iH_i$, the absolute acceleration is $r-\omega^2\sum\phi_iH_i$, and the elastic stress is $\sum\sigma(\phi_i)H_i$. The input is a single coherent source, so every response PSD is $|H(f)|^2S(f)$ with all modal cross terms. This is not an SRSS or CQC estimate.

## Input spectrum and frequency grid

`frequency` lists breakpoints in Hz, positive and strictly increasing. `base_acceleration_spectral_density` gives the PSD at each breakpoint in (m/s²)²/Hz, which is the canonical unit m²/s³. Multiply g²/Hz by 9.80665² to convert. Between breakpoints the PSD is a straight line on log-log axes, so a ±3 dB/octave ramp is two breakpoints. Outside the band the PSD is zero.

RMS values are $\sqrt{\int S_y\,df}$ by the trapezoid rule in $f$. By default the rule uses a geometric grid from the first to the last breakpoint, with `points_per_half_power_bandwidth` points (default 8) across $2\zeta f$ of the least damped mode, plus the breakpoints, and more points between two breakpoints where the density would change by more than a factor of $e^{0.2}$ from one point to the next (a narrow, high peak); $\zeta$ counts as at most 0.1 here, so that a strongly damped response is resolved too (RMS of one mode within 1e−4 of its closed form up to $\zeta=50$). With `points_per_half_power_bandwidth=None`, the breakpoints themselves are the grid. Use that form to supply your own grid, giving the PSD value at each point. A grid that would need more than two million points is refused.

## Results

| Result | Shape | Meaning |
|---|---|---|
| `frequency` | (F,) | Integration grid in Hz |
| `base_acceleration_spectral_density` | (F,) | Input PSD on the grid, (m/s²)²/Hz |
| `natural_frequency`, `modal_damping_ratio` | (M,) | Hz and damping ratio of each mode |
| `participation_factor` | (M,) | $\Gamma_i$ in kg^1/2; the sign follows the arbitrary mode sign |
| `effective_mass` | (M,) | $\Gamma_i^2$ in kg |
| `total_mass` | scalar | $r^TMr$, the body mass in kg |
| `all_mode_effective_mass` | scalar | $(Mr)_f^TM_{ff}^{-1}(Mr)_f$, the sum over all modes, in kg |
| `response_nodes`, `response_elements` | (P,), (E,) | The requested indices |
| `displacement_spectral_density` | (F,P,3) | Relative displacement PSD, m²/Hz |
| `acceleration_spectral_density` | (F,P,3) | Absolute acceleration PSD, (m/s²)²/Hz |
| `stress_spectral_density` | (F,E,3,3) | PSD of each elastic stress component, Pa²/Hz |
| `rms_displacement`, `rms_acceleration` | (N,3) | RMS over the band at every node, m and m/s² |
| `rms_stress` | (T,3,3) | RMS of each stress component over the band, Pa |
| `input_rms_acceleration` | scalar | RMS of the input over the grid, m/s² |
| `missing_mode_change` | scalar | Estimated relative change of the largest RMS displacement or stress if the modes left out followed the base statically |

Compare `effective_mass.sum()` with `all_mode_effective_mass` to see how much of the inertia the retained modes carry. `all_mode_effective_mass` is less than `total_mass`, because the mass of the supported nodes never participates. The difference vanishes linearly with mesh size.

## Validation

`tests/galerkin/test_random_vibration3d.py` and `tests/galerkin/test_crosscheck_skfem_random_vibration3d.py` hold the checks, which were registered before the first measurement. All criteria are met.

| Check | Reference | Measured | Criterion |
|---|---|---|---|
| R1 first mode of a cantilever (3,072 tetrahedra), flat PSD over [f₁/100, 100 f₁] | Miles: $\sigma_u=\lvert\phi\Gamma\rvert\sqrt{W/(64\pi^3f_1^3\zeta)}$ | 1.25e−4 (band truncation) | ≤ 1e−3 |
| | Adaptive quadrature of the single-mode integral over the band | 2.1e−6 | ≤ 1e−5 |
| R1c one tetrahedron with one free component | Closed-form element matrices and quadrature, displacement and absolute acceleration | 4.7e−6, 4.1e−6 | ≤ 1e−5 |
| R2 one tetrahedron with two free components, Rayleigh damping | Direct 2 × 2 complex solve from closed-form matrices | PSD ≤ 1.1e−14, RMS ≤ 9.4e−16 | ≤ 1e−10 |
| R3 full modal basis (96 modes) | `solve_structural_harmonic_3d` with body force $-\rho d$ | PSD ≤ 5.9e−11, RMS ≤ 3.4e−12 | ≤ 1e−8 |
| R4a sum of all effective masses, x, y and z | Independent sparse solve $(Mr)^TM^{-1}(Mr)$ | ≤ 6.1e−16 | ≤ 1e−10 |
| R4b all-mode effective mass, 48 to 24,576 tetrahedra | Body mass $\rho V$ | Deficit 3.18 %, 1.71 %, 0.88 %, 0.45 %; order 0.98 | Decreasing, order ≥ 0.9 |
| R4c first-mode mass fraction and tip factor $\bar\phi_{tip}\Gamma$ | Euler–Bernoulli 0.6131 and 1.5660 | 0.6126 and 1.5589 at 34,992 tetrahedra | Within 3 % |
| R5 RMS tip displacement, 1 mode, 384 to 34,992 tetrahedra | Euler–Bernoulli Miles, 13.85 µm | 8.12, 11.67, 12.80, 13.39 µm; finest −3.3 % | Differences decrease; within 5 % |
| R6 points per half-power bandwidth 1, 2, 4, 8, 16 | R1 quadrature | 3.4e−2, 1.6e−3, 9.5e−6, 2.1e−6, 5.2e−7 | Non-increasing; ≤ 1e−2 at 2, ≤ 1e−5 at 8 |
| R7 NAVMAT-type profile, 20–2000 Hz | Closed-form power-law integral, 6.058 g | 1.4e−6 | ≤ 1e−4 |
| R8 two-material skewed solid, full basis | scikit-fem 12.0.2 (BSD-3-Clause) assembly with a direct dense frequency solve | PSD ≤ 5.2e−12, RMS ≤ 3.4e−13, first five effective masses 1.5e−11 | ≤ 1e−9 |

R3 also reports, without a gate, what ten modes miss on a 3,072-tetrahedron cantilever below half the tenth frequency. The tip displacement PSD differs by 2.1 % from the full harmonic response, and the ten modes carry 90.4 % of the all-mode effective mass. The R4c and R5 meshes take about 7 s together, so that test is marked `slow`. The R5 solid sits 3.3 % below beam theory. The 3D first frequency is still above the beam value at that mesh, and the solid includes shear deformation.

The [example](../../../examples/galerkin/cantilever_random_vibration_3d.py) shakes the 120 × 18 × 12 mm aluminium beam vertically with a 6.06 g RMS NAVMAT-type profile. It uses 384 ten-node tetrahedra, six modes and 2 % damping. The first mode at 688 Hz carries 61.0 % of the mass (686.8 Hz on 1,296 of them; 3,072 linear ones give 752 Hz and a tip motion 16 % smaller). The mean tip moves 19.4 µm RMS relative to the base, and the six modes carry 81 % of the all-mode effective mass.

## Limitations

- One uniform translational base input in one direction. Rotational, multi-axis correlated and multi-point inputs are not modelled.
- Damping acts on the relative motion. Mass-proportional damping of the absolute motion, and nonproportional damping, are not modelled.
- Only the retained modes respond. No residual-mass or static correction is applied; `missing_mode_change` estimates what it would change, with the static response amplified as a mode at the highest frequency found would be. Absolute acceleration and stress near the supports converge slowly with `mode_count`; the effective-mass sum does not show it.
- **What it misses in a part of the body.** `missing_mode_change` looks at the largest displacement and stress of the whole body. 1080 random small bodies
  with a light or slender part were solved with all the modes of their mesh and with fewer (2026-12-24, linear tetrahedra). Among the runs
  it does not flag (at most 4 %, with the highest mode above the band):

  | Modes up to | runs | an acceleration off by more than 10 % | the largest stress of a part off by more than 10 % |
  |---|---|---|---|
  | the end of the band | 970 | 56, up to 40 %, most near the supports | 12, up to 32 % |
  | 1.5 times it | 993 | 1, 11 % | 16, up to 80 % |
  | 2 times it | 1005 | 0, none above 5 % | 13, up to 38 % |

  The largest stress of the whole body was off by at most 12 %. **For an acceleration ask modes up to 1.5 times the end of the band.** For the stress in a
  light part compare two mode counts there; such a part counts here when its stress is at least 5 % of the largest.
- With the consistent mass, the nodes next to the supports keep an absolute acceleration $-(M_{ff}^{-1}M_{fc}r_c)$ at high frequency, even with every mode. This P1 artifact shrinks under mesh refinement. For the same reason, Miles' acceleration form $\sqrt{\pi f_nQW/2}$ is not used as a check of a finite element node.
- Stress PSDs are given per component. A von Mises RMS is not a linear response and is not given. Peak factors, zero-crossing rates and fatigue are not provided.
- The model is linear, small-strain elasticity about an unstressed configuration. Gaussian statistics are assumed only when you interpret RMS values as standard deviations.

[Natural frequencies and mode shapes](structural_modes3d.md) · [Harmonic response](structural_harmonic3d.md) · [As a simcase document](../simcase/mechanics_random_vibration3d.md)
