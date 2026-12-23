# Thermal radiation in participating media (2D)

[한국어](../../locales/ko/pages/packages/galerkin/participating_radiation.md)

`galerkin.participating_radiation` solves grey thermal radiation in a medium that absorbs, emits and
scatters it, alone or together with steady heat conduction. The medium does not vary along the third
axis; its directions are three-dimensional.

> **The refractive index is 1.** Emission grows with its square: glass, with an index near 1.5, emits about
> 2.25 times as much as this module computes. Do not use it for glass or other dense media.

Radiation between surfaces across an empty gap is [enclosure radiation](enclosure_radiation.md), and
radiation to the surroundings is [surface radiation](thermal_radiation.md).

## API and units

```python
from galerkin.mesh import rectangle_mesh
from galerkin.participating_radiation import (AngularQuadrature, solve_conduction_radiation,
                                              solve_radiative_transfer)

mesh = rectangle_mesh(1.0, 0.2, 20, 4)      # 1 m between the hot and the cold wall
field = solve_radiative_transfer(
    mesh, absorption_coefficient=1.0, scattering_coefficient=0.5,    # 1/m
    radiative_heat_source_density=0.0,                                # radiative equilibrium
    wall_radiation={"left": (0.8, 1000.0), "right": (1.0, 300.0)},             # (emissivity, K)
    symmetry=("top", "bottom"), method="discrete-ordinates",
    quadrature=AngularQuadrature(polar=4, azimuthal=16))
field.temperature, field.incident_radiation, field.wall_rate("left")

heat = solve_conduction_radiation(
    mesh, thermal_conductivity=0.5, absorption_coefficient=1.0,
    prescribed_temperature={"left": 1000.0, "right": 300.0},
    wall_radiation={"left": 0.8, "right": 1.0}, symmetry=("top", "bottom"), method="p1")
```

| Input | Contract |
| --- | --- |
| absorption_coefficient, scattering_coefficient (default: none) | Thermal (total, grey) coefficients in 1/m, `>= 0`, scalars or per region. Not the optical coefficients at one wavelength. Scattering is isotropic |
| temperature or radiative_heat_source_density | Exactly one, in `solve_radiative_transfer`: the medium's temperature in K (`> 0`, a scalar or nodal values), or the heat in W/m³ that the medium receives from elsewhere and gives to the radiation (0 is radiative equilibrium; the temperature is then the unknown and absorption must be `> 0`) |
| wall_radiation | `{tag: (emissivity, temperature)}`, or `{tag: emissivity}` with conduction, where a wall has the temperature of its nodes. Diffuse, grey, opaque |
| symmetry | Tags of symmetry lines; horizontal or vertical for discrete ordinates, any direction for P1. No heat crosses them: a thermal condition on one of their edges is refused, also under another tag |
| Exterior edges | Each must be a wall or a symmetry line; otherwise the refusal names the tags that are missing |
| method | `"p1"` or `"discrete-ordinates"`, no default |
| quadrature | `AngularQuadrature(polar=, azimuthal=)` for discrete ordinates: a Gauss–Legendre rule of `2 polar` points in the third direction cosine, folded onto one half, times `azimuthal` equal angles (a multiple of 4) |
| thermal_conductivity, prescribed_temperature, heat_source_density, inward_heat_flux, convection | As in [steady heat conduction](thermal_steady2d.md); constant conductivity per region |

Two adjacent walls share a corner node, which has one temperature: with conduction, prescribed temperatures that differ
there are refused, so prescribe one of the two walls by its nodes without the corner, or hold it by convection.

`wall_radiative_heat_rate_per_depth` is **positive into the wall**. `outward_radiative_heat_rate_per_depth` of
`solve_steady_heat` has the opposite sign: positive when heat leaves the body.

Nothing is clipped. Discontinuous elements can undershoot at sharp fronts; the result then carries
`minimum_incident_radiation` and `negative_node_count` and a `ParticipatingRadiationWarning` is given. In
radiative equilibrium a node with a negative emissive power has temperature NaN. The same warning is given
when P1 is used in a thin medium (mean extinction times the mean beam length 4A/P below 1) and when the
cells are coarse for the radiation's boundary layers (`sqrt(3 kappa beta) h > 0.3`). That warning concerns values near
walls and corners: at κL = 10 the flux at a square's corner is 7.1% off at 0.77 and 3.4% at 0.38, while the mean wall
flux is within 5e-4.

## Which method

- **P1** solves one diffusion equation. It is cheap and approaches the exact solution in thick media. In thin
  media and near walls it is an approximation that no mesh improves: against the exact slab its wall flux is
  7 to 15% high for an isothermal medium and 0.8 to 3.3% high in equilibrium (table below, A6).
- **Discrete ordinates** solves the transfer equation along each direction. Its error falls with the mesh and
  with the number of directions, and both must be refined.

**Ray effects** are the limit of discrete ordinates. In a transparent square with one hot black wall, the
irradiation of the opposite wall is off locally by 15% of the hot wall's emission with 4 × 16 directions, 6.9%
with 8 × 32 and 2.4% with 8 × 64 (32 × 32 cells). Refining the mesh does not remove this; the total over the
wall is much better, because the errors alternate.

## Formulation

With E = sigma T⁴, absorption kappa, scattering sigma_s, extinction beta = kappa + sigma_s and incident
radiation G (the intensity over all directions):

- transfer along s: `s·grad I + beta I = kappa E/pi + sigma_s G/(4 pi)`; the medium loses `kappa (4 E − G)`;
- wall: outgoing intensity `eps E_w/pi + (1 − eps) G_w/D`, G_w the irradiation;
- P1: `−div(grad G/(3 beta)) + kappa G = 4 kappa E`, Marshak walls
  `q·n = eps/(2 (2 − eps)) (G − 4 E_w)`;
- conduction: `−div(k grad T) + kappa (4 E − G) = Q`; what a wall absorbs less what it emits enters its nodes.

P1 uses continuous linear elements. Discrete ordinates uses linear discontinuous elements with upwind edge
fluxes and one sparse factorization per direction, solved in the order the direction crosses the triangles.
E is the linear interpolant of the nodal sigma T⁴. D is the directions' own sum of `w s·n` over a half
range instead of pi, so an isothermal enclosure is an exact solution and every edge conserves energy; the
emitted flux is `eps D E_w/pi`, off by D/pi − 1 (2.5e-3 with 4 × 32, 5.2e-4 with 8 × 64).

Scattering and reflection are solved by GMRES (relative residual 1e-12) preconditioned with the P1 operator.
Conduction adds Newton's method on the exact tangent. There the unknown is the deviation from local equilibrium,
G − 4E, solved again at every temperature: the medium loses `−kappa (G − 4E)`, and no large numbers are subtracted. In a connected part of the medium where nothing emits
or absorbs (kappa = 0 and every wall's emissivity 0) any constant intensity is a solution; it is taken as zero.

Memory grows with cells times directions: 32 × 32 × 2 triangles with 8 × 64 directions needed 0.43 GB at its
peak and 3 to 4 s a solve on one core (Linux). With conduction, strong scattering in thick media costs most: 387 sweeps
at optical thickness 1e3 and albedo 0.99.

## Limits

Planar 2D and steady; grey; refractive index 1; isotropic scattering; opaque diffuse walls; no opaque solid
inside the mesh; constant k; NumPy values only; no Studio screen. The document kind is
[`thermal.participating_radiation2d`](../simcase/participating_radiation2d.md).

- **Very thick cells:** at optical thickness 1e5 on 16 cells (`beta h` = 6e3) the coupled discrete-ordinates solve stops
  with `HeatNewtonError`, because GMRES stalls. P1 solves the case.
- **The mesh warning is not given in radiative equilibrium**, where the medium temperature is the unknown.
- **P1's thin-medium warning uses the mean over the mesh**, so a transparent region beside a thick one is not caught.
- **A radiating wall cooled by convection:** its nodal temperatures zigzag with the diagonals of the mesh. The zigzag
  falls with refinement.
- **Temperatures are in K.** Values typed in Celsius are not detected.

## Validation

`tests/galerkin/test_participating_radiation.py` holds gates that were registered before the solver was written.
Exact solutions are in `refsol.participating_radiation`. **No published table of a square enclosure was
opened**: the original papers were not accessible and open ones show curves only. The square is judged by an
exact chord integral, an exact symmetry identity and a Monte Carlo solution. S_N sets are polar × azimuthal.

| Gate | Case and reference | Measured | Gate value |
| --- | --- | --- | --- |
| A1 | S_N 8 × 32, isothermal slab, cold black walls, optical thickness 0.1, 1, 10, against 1 − 2 E₃ | 1.1e-2, 2.2e-3, 1.7e-3 | 1.5e-2, 4e-3, 4e-3 |
| A2 | The same against the same directions integrated exactly in space | finest ≤ 7.7e-9; order 2.99 | 1e-3; ≥ 1.8 |
| A3 | S_N 8 × 32, radiative equilibrium slab: flux against the exact integral equation | 8.5e-4, 4.0e-4, 1.0e-4 | 3e-3 |
| A4 | The same, emissive power at the interior points and at the walls | ≤ 1.0e-3; ≤ 1.6e-3 | 2e-3; 5e-3 |
| A5 | P1 against its closed forms, emissivities (1, 1) and (0.8, 0.3) | finest ≤ 3.0e-4; orders 1.99–2.00 | 1e-3; [1.8, 2.2] |
| A6 | P1 against the exact fluxes, isothermal and equilibrium | +8.4, +14.5, +7.2%; +1.6, +3.3, +0.8% | recorded |
| B1 | S_N 8 × 64, isothermal square, κL 0.1, 1, 10: mean wall flux against the chord integral | 7.4e-4, 3.1e-4, 4.8e-4 | 5e-3 |
| B2 | The same, largest error along the wall, κL 0.1 and 1, at 8 × 16, 8 × 32, 8 × 64 | 3.5e-2 → 1.7e-2 → 6.6e-3; 2.6e-2 → 1.1e-2 → 8.2e-3 | falling; 2e-2 |
| B2 | The same at κL = 10, 32 × 32 cells | **7.5e-2, NOT MET**: the corner's boundary layer is thinner than the cells (1.4e-1 on 16 × 16) | 2e-2 |
| B3 | Square in radiative equilibrium: the centre has the walls' mean emissive power | ≤ 8.2e-14 | 1e-10 |
| B4 | The same, optical side 1, S_N 8 × 64: hot-wall flux against Monte Carlo (0.796332, standard error 3.7e-5) | 3.9e-4 | 5e-3 |
| B5 | Isothermal enclosure, slanted irregular mesh, emissivity 0.2–1, albedo 0–0.9, both methods | 8.3e-14 | 1e-10 |
| C1 | Thin square, κL 1e-3 → 1e-4: 1 − emission/(4 κ E A) falls ten times | 10.00 (P1), 9.99 (S_N) | 10 ± 1 |
| C2 | Conduction and radiation at βL 1e2, 1e3, 1e4 on 16 cells, radiation carrying half the flux, albedo 0 and 0.99, against k + 16 sigma T³/(3 beta) | S_N ≤ 6.0e-3, 5.3e-4, 3.9e-5; P1 ≤ 5.7e-3, 4.5e-4, 1.4e-5 | 5e-2, 1e-2, 5e-3 |
| C3 | Transparent square, four grey walls, S_N 8 × 64, against the [view factors](enclosure_radiation.md) | 3.8e-4 | 1e-2 |
| C5 | Radiative equilibrium at optical thickness 1e2 and 1e3 on 16 cells, albedo 0 and 0.99 | S_N 4.2e-5, 5.3e-6 (34 and 78 GMRES iterations); P1 8.6e-4, 8.7e-5 | 2e-3, 1e-3 |
| D1, D2 | Conduction and radiation, N = 1, 0.1, 0.01, black, and emissivity 0.5 with albedo 0.5: flux and mid temperature | ≤ 2.2e-4; ≤ 8.8e-4 | 5e-3 |
| D3 | No absorption, scattering or emission: temperature of `solve_steady_heat` | 1.1e-15 | 1e-12 |
| D4 | Newton on D1 and D2: black walls at N = 0.1, 0.01 and grey walls at N = 0.01 | ≤ 5 steps; orders 2.03, 2.03, 2.02 | ≤ 15; ≥ 1.8 |
| D4 | The other three: both at N = 1, and grey walls at N = 0.1 | ≤ 3 steps, but **no order to observe at N = 1 and order 1.76 at N = 0.1, NOT MET**: the start is within 1e-4 and the solve reaches rounding in two or three steps | ≥ 1.8 |
| E1 | Medium loss + wall gains, and reactions + sources, over the sum of magnitudes, every case; at βL = 1e4 met post hoc, see below | ≤ 2.5e-11 | 1e-10 |
| E2 | Moments 0, 1, 2 of the directions, seven sets (seen before the registration was approved) | < 1e-14 | 1e-14 |
| X1–X8 | Injected faults: scattering over 2 pi, no reflection, reflection over pi, downwind traces, 1/beta diffusion, wall gain left out, a quarter of the emission, a wrong tangent | each caught | ten times its gate |

**E1 at βL = 1e4 is a post hoc result.** The first version of the engine solved for G and missed the gate there, with 7.8e-9
(S_N) and 1.3e-9 (P1), because κ (4E − G) is a small difference of large numbers. A change registered after that takes
G − 4E as the unknown and gives at most 7.2e-14. The other gate values stayed the same to the digits printed, except D4: the first
version showed an order in five of the six cases. A coupled slab takes 1.1 to 2 times as long as before, and up to 3.3
times with albedo 0.99 in a thick medium.

The exact slab solution converges to the ten-figure table of Rutily, Chevallier and Pelkowski ("K.
Schwarzschild's problem in radiation transfer theory", arXiv astro-ph/0601340) with 2.5e-9 to 6.7e-7 at 400
intervals. The textbook's rounded fluxes (Howell et al., 7th ed., on-line Table C.1) are up to 2.1e-4 lower.

[`test_crosscheck_skfem_participating_radiation.py`](../../reference-comparisons.md) assembles both methods
again with scikit-fem and eliminates the radiation by dense solves: temperatures, incident radiation and wall
rates agree within the gate of 1e-9.

All values are the same to the digits shown with the default and the Haswell kernels (AVX-512 off), Linux.
Other operating systems were not run.
