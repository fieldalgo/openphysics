# 3D induction heating: eddy-current loss density to 3D heat

**English** | [한국어](../../locales/ko/pages/packages/galerkin/induction_heating_3d.md)

A [3D eddy-current solve](eddy_current_3d.md) gives the edge degrees of freedom of the electric field for
each excitation. `galerkin.induction_heating3d` turns them into the time-averaged induced loss of every
tetrahedron and hands that loss to [3D steady heat](thermal3d.md) on the same tetrahedra. It is the 3D
counterpart of [axisymmetric induction heating](induction_heating.md) and adds an optional `sigma(T)`
iteration.

```python
import numpy as np
from galerkin.eddy_current3d import StrandedCoil, region_conductivity, solve_eddy_current_3d
from galerkin.induction_heating3d import solve_steady_induction_heat_3d
from galerkin.magnetostatics3d import curl_current_density
from galerkin.mesh3d import Mesh3D, box_mesh

# a square billet along z inside a square coil, in air, metres
base = box_mesh(0.04, 0.04, 0.02, 10, 10, 5)


def from_axis(points):
    return np.max(np.abs(points[:, :2] - 0.02), axis=1)


# curl of this is the winding's A/m^2 per ampere: 1000 turns/m
def winding_potential(points):
    tau = 1000.0 * np.clip((0.016 - from_axis(points)) / 0.004, 0.0, 1.0)
    return np.stack([0 * tau, 0 * tau, tau], axis=1)


billet = from_axis(base.nodes[base.tets].mean(axis=1)) < 0.008
ends = np.vstack([base.tagged_faces["z0"], base.tagged_faces["z1"]])
surface = ends[from_axis(base.nodes[ends].mean(axis=1)) < 0.008]                # the billet's two end faces
mesh = Mesh3D(base.nodes, base.tets, regions=np.where(billet, 0, 1), region_names=["billet", "air"],
              tagged_faces={**base.tagged_faces, "surface": surface})
winding = curl_current_density(mesh, winding_potential)
omega = 2 * np.pi * 1000.0
wall = {int(n): 293.15 for tag in ("x0", "x1", "y0", "y1") for n in mesh.boundary[tag]}

sigma = region_conductivity(mesh, {"billet": 5.8e7})
eddy = solve_eddy_current_3d(mesh, angular_frequency=omega, electrical_conductivity=sigma,
                             stranded_coils=[StrandedCoil(winding, 0.0)])
heat = solve_steady_induction_heat_3d(mesh, eddy_current_result=eddy, electrical_conductivity=sigma,
                                      current=[10.0], thermal_conductivity={"billet": 50.0, "air": 0.03},
                                      prescribed_temperature=wall, convection={"surface": (20.0, 293.15)})
heat.thermal.temperature     # (N,) K
heat.region_power            # {region: W}
```

## Loss density

`induction_loss_density_3d(eddy_current_result, *, electrical_conductivity, current=None,
electric_potential=None)` returns the (T,) loss density in W/m³, read-only. The port phasors (`current`
in A, or `electric_potential`, the port voltages in V; one per port, solid conductors first, public
`exp(-i omega t)`) select the superposed field `e` through `port_coefficients`. With neither, the result
must have exactly one excitation column, for example a wall field. On tetrahedron `t`:

```text
q_t = 1/2 sigma_t (Re e_t^T M_t Re e_t + Im e_t^T M_t Im e_t) / V_t
```

`M_t` is the exact local Whitney mass that the solve assembles, so `q_t` is the volume mean of
`1/2 sigma |E_h|^2`. No quadrature is involved, and `sum_t q_t V_t` equals `1/2 Re(e^H M_sigma e)` to
rounding. `q` is 0 where `sigma = 0`. The loss and `q` do not depend on the phase convention. The
electrical conductivity is the solve's own (a scalar, one value per tetrahedron, or a table over every
region); it is checked against the solve's conductivity mass. Stranded-coil resistance losses are outside
the mesh and are not included.

## Flux density and port impedance

`induction_flux_density_3d(eddy_current_result, *, current=None, electric_potential=None)` returns the
(T, 3) complex magnetic flux density in T, read-only: the solve's per-column `magnetic_flux_density`
(constant on each tetrahedron) under the same port drive as `induction_loss_density_3d`, converted once
to the public `exp(-i omega t)`. `induction_port_impedance_3d(eddy_current_result)` returns the (p, p)
complex port impedance in ohm, read-only, in the same convention: `R - i omega L`, solid conductors first.
Both refuse anything that is not a `galerkin.eddy_current3d.EddyCurrent3DResult`.
`induction_current_density_3d(eddy_current_result, *, electrical_conductivity, current=None,
electric_potential=None)` returns the (T, 3) complex current density σE in A/m², read-only, at the
tetrahedron centroids (`electric_field_at_centroids`) under the same port drive, in the same convention;
the conductivity is checked as for the loss, and a stranded coil's own current is not included.

## Coupling

`solve_steady_induction_heat_3d(mesh, *, eddy_current_result, electrical_conductivity, thermal_conductivity,
prescribed_temperature, current=None, electric_potential=None, inward_heat_flux=None, convection=None,
thermal_contact_conductance=None)`

| Argument | Meaning |
|---|---|
| `mesh` | The heat mesh: the nodes, tetrahedra and regions of the eddy-current mesh, with its own face tags. Anything else is refused; nothing is interpolated. |
| `eddy_current_result`, `electrical_conductivity`, `current`, `electric_potential` | As for the loss density. |
| `thermal_conductivity`, `prescribed_temperature`, `inward_heat_flux`, `convection`, `thermal_contact_conductance` | Those of `solve_steady_heat_3d`. `thermal_conductivity` may be a `ThermalConductivityModel` (`k(T)`, Newton inside the heat solve). The heat equation is solved on the whole mesh, air and coils included. |

The result, a frozen `SteadyInductionHeat3DResult`, holds:

- `eddy_current`: the result passed in, not copied;
- `thermal`: the `SteadyHeat3DResult`;
- `loss_density`;
- `induced_power` (W), with `region_power` its part in each region;
- `generated_heat_rate` and `outward_heat_rate` (W).

The solve checks that the heat received equals `induced_power`, and that the heat leaving through Dirichlet,
flux and convection boundaries equals it, each to `1e-10` relative. Its thermal fields equal those of
`solve_steady_heat_3d` called with the same loss density, bit for bit.

**Transient heating.** The loss is time-averaged, so it is a constant source. Pass
`induction_loss_density_3d(...)` as `heat_source_density` of `galerkin.transient_heat3d.solve_transient_heat_3d`.

### Temperature-dependent conductivity

`solve_steady_temperature_induction_heat_3d(mesh, *, frequency, electrical_conductivity, thermal_conductivity,
prescribed_temperature, initial_temperature, temperature_tolerance, relative_permeability=1.0, flux_walls=(),
conductors=(), stranded_coils=(), current=None, electric_potential=None, relative_tolerance=1e-10,
iteration_limit=100, relaxation_factor=0.5, inward_heat_flux=None, convection=None, heat_mesh=None,
solver="direct")`

This follows the Picard contract of [3D Joule heating with sigma(T)](steady_joule_heat3d.md), at fixed port
phasors. `electrical_conductivity` is a constant (0 allowed, for air), a `ConductivityModel`, or a region table
of either. Each iteration does three things:

1. It evaluates `sigma` at each tetrahedron's mean nodal temperature.
2. It solves the eddy currents (`solve_eddy_current_3d` at `2 pi frequency`).
3. It solves the heat `H(T_i)` heated by the resulting loss density.

The iteration stops when `max |H - T_i| <= temperature_tolerance + relative_tolerance max(|T_i|, |H|)` and
the largest relative conductivity change over the conducting tetrahedra is at most `relative_tolerance`.
Otherwise `T_(i+1) = T_i + relaxation_factor (H - T_i)`. Without a model it returns the first pass, which
equals the one-way coupling bit for bit.

The result `SteadyTemperatureInductionHeat3DResult` holds `eddy_current`, `thermal`, `loss_density`,
`induced_power`, `region_power`, `evaluation_temperature` and `history` (`SteadyInductionIteration3D`
records). A failure during an iteration, or reaching `iteration_limit`, raises `InductionConvergenceError`
(a `JouleConvergenceError`) with the records and the last state.

Refused: `ValueError` for:

- a result of another type, or another mesh;
- both drives given, a drive of the wrong length, or no drive when the result has several columns;
- a conductivity that differs from the solve's, or is negative;
- every refusal of the heat solve.

`TypeError` for text or a mesh that is not a `Mesh3D`.

## Validation

The cases and criteria were registered before any code (pre-registration of 2026-12-19). All measurements
were on one Linux container (4 cores, CPython 3.12, one BLAS thread), on levels 0–3, each halving the radial
and azimuthal spacing and the layer height.

Tests:

- `tests/galerkin/test_induction_heating3d.py`: structural criteria, and level-0 records;
- `tests/galerkin/test_induction_heating3d_convergence.py` (slow): levels 0–2 against the record, and their
  orders;
- `tests/galerkin/test_reference_induction_heating3d.py`: stored scikit-fem values.

**Meshes.** The meshes are deterministic one-layer ring slabs, built without a mesher, so they are the same
on every platform:

- a centre node and rings of `48 * 2**level` nodes, at the radii of the axisymmetric X-E1 grid;
- one layer, as high as the smallest radial spacing;
- each prism split into three tetrahedra by the vertex-order rule.

**Cases.**

- **X-E1 3D.** The axisymmetric X-E1 cylinder in 3D: `a = 1 mm`, `sigma = 5.8e7 S/m`, inside a stranded
  winding of 2000 turns per metre at 10 A. Three variants, `(mu_r, delta/a) = (1, 0.3), (1, 1), (100, 0.3)`.
  Its closed forms are those of the [axisymmetric page](induction_heating.md#validation): the loss density,
  the Lommel loss per length, and the radial temperature with `k = 50` in the cylinder and `0.5` outside,
  300 K at `r = 3 mm`.
- **W.** A wire `a = 1 mm` inside a return cylinder at 3 mm, driven between flux-wall terminals at 10 A,
  `a/delta = 2`. Its new closed form, in `exp(-i omega t)` with `k^2 = i omega mu0 sigma`:
  - `J_z = I k J0(kr)/(2 pi a J1(ka))`;
  - `W(s) = |I|^2 |k|^2 I0(s)/(4 pi a^2 sigma |J1(ka)|^2)`, with
    `I0(s) = int_0^s t |J0(kt)|^2 dt = s Im(k J1(ks) conj J0(ks))/(omega mu0 sigma)` (Lommel).

  `W(a)` agrees with `1/2 Re(Z_int) |I|^2` and with quadrature to `7e-16`.

Errors at level 3, with the last observed order:

| Criterion | X-E1 `mu_r` 1, `delta/a` 0.3 | 1, 1 | 100, 0.3 | W | Registered |
|---|---|---|---|---|---|
| L1 element-mean loss density, relative L2 | `1.197e-2`, 1.007 | `3.296e-4`, 1.087 | `1.197e-2`, 1.007 | `1.357e-2`, 1.008 | `<= 5e-3`, `>= 1.8`: **not met** (value met for `delta/a` 1 only; order not met in any case) |
| L2 loss density vs `p(r)`, relative L2 | `2.568e-2`, 0.999 | `1.592e-2`, 0.999 | `2.568e-2`, 0.999 | `2.070e-2`, 1.001 | `<= 3e-2`, `>= 0.9`: met |
| L3 total loss vs `W(a) h` | `5.395e-4`, 1.996 | `-2.199e-5`, 2.003 | `5.398e-4`, 1.997 | `4.838e-4`, 1.998 | `<= 2e-3`, `>= 1.8`: met |
| H1(a) temperature, whole mesh | `4.999e-4`, 1.996 | `6.906e-5`, 2.000 | `5.002e-4`, 1.997 | `4.480e-4`, 1.997 | `<= 1e-3`, `>= 1.8`: met |
| H1(b) temperature in the conductor / `(T(0) - T_D)` | `5.031e-4` | `7.419e-5` | `5.034e-4` | `4.274e-4` | `<= 1e-3`: met |
| H1(c) nodal max / `(T(0) - T_D)` | `5.043e-4` | `7.434e-5` | `5.046e-4` | `4.324e-4` | `<= 1e-3`: met |
| A(a) loss per length vs the axisymmetric engine on the same radial grid | `2.481e-4`, 1.978 | `6.651e-5`, 2.005 | `1.071e-3`, 1.996 | — | `<= 2e-3`, `>= 1.8`: met |
| A(b) ring-mean temperature vs the axisymmetric engine / `(T(0) - T_D)` | `2.225e-4` | `9.411e-5` | `1.044e-3` | — | `<= 1e-3`: **not met** for `mu_r` 100 (met for the others) |

H1(b) normalised by `(T(0) - T(a))` instead, as on the axisymmetric page, is reported only: `0.324`, `0.033`,
`0.324` and `0.130`. The conductors are nearly isothermal, and that normalisation measures the offset the
loss error carries.

**L1 is registered, not met.** Its order is 1, not 2, in every case. A post hoc diagnosis rules out the solve
and the coupling: the Nédélec interpolant of the exact field, with no solve at all, gives the same first-order
element means on X-E1 (`1, 0.3`): `9.50e-2`, `4.77e-2` and `2.39e-2` on levels 0–2, against `1.04e-1`,
`4.90e-2` and `2.41e-2` from the solve. Lowest-order Whitney fields are not constant on a tetrahedron, and
their element means of `|E|^2` carry an `O(h)` error that does not cancel element by element. Integrated
quantities (L3, H1, A) converge at second order. The registration carried over the axisymmetric bound, where
the P1 potential's element means converge at second order. The bound is unchanged.

**A(b) for `mu_r = 100` is registered, not met** by `4.4 %`: `1.044e-3 > 1e-3`, at order 1.99. The two
engines' loss errors have opposite signs there (3D `+5.4e-4`, axisymmetric `-5.3e-4`), so their difference is
about the sum of the two. The bound is unchanged.

| Check | Criterion | Measured |
|---|---|---|
| P1: `sum q V` vs `1/2 Re(e^H M_sigma e)`, every case and level | `<= 1e-12` | `<= 2.9e-15` |
| P1: vs the port algebra `1/2 Re(I^H Z I)` | `<= 1e-10` | `<= 6.1e-14` |
| P1: `q = 0` where `sigma = 0`, `q >= 0`, read-only; voltage drive = current drive | exact; `<= 1e-10` | yes; `<= 1.4e-15` |
| H2: generated vs induced; outward vs generated; also with convection, a flux and no Dirichlet node | `1e-12`; `1e-10` of the boundary scale | `<= 2.2e-16`; `<= 6.4e-13` |
| H3: coupled thermal arrays vs `solve_steady_heat_3d` with the same `q`, also with a `k(T)` model | bit-identical | identical |
| X: scikit-fem 12.0.2 (BSD-3-Clause) stored values, X-E1 (1, 0.3) level 0: its own N0 assembly with `eps M` on the air, winding load, quadrature of `q` and P1 heat | `<= 1e-6` | `4.2e-11` (q), `3.7e-11` (T), `2.9e-11` (total) |
| B: existing modules unchanged (no diff); every output array of `solve_eddy_current_3d` and `solve_steady_heat_3d` on two cases equal on main and the branch; their tests pass | identical | identical (Linux) |
| T: `solve_transient_heat_3d` with `q`, run to `1e6` s, vs the steady coupled state (X-E1 (1, 0.3) level 1) | `<= 1e-6` of the rise | `5.3e-14` |
| Reference self-checks: subdivision of the element means; the wire closed form; the sigma(T) reference at `alpha = 0` and at double resolution | `<= 1e-8`; `<= 1e-10`; `<= 1e-9` | `3.5e-10`; `7e-16`; `4e-14`, `8e-12` |

The scikit-fem comparison is code-to-code evidence with the same author on both sides, not convergence
evidence. Fault injection (registered): five faults patched into the module were each caught by the
unchanged tests. These were a missing `1/2`, a centroid one-point rule, a loss density shifted by one
tetrahedron, a frozen `sigma(T)`, and the imaginary part dropped.

**sigma(T) (case C).** X-E1 3D at `mu_r = 1`, `sigma = 5.8e7/(1 + 3.9e-3 (T - 300 K))`, `delta/a = 0.3` at
300 K and 30 A. The independent reference solves the radial problem
`-(1/r)(r H'/sigma(T))' = i omega mu0 H` and the radial heat equation by Chebyshev collocation, with a
relaxed fixed point. It does not use galerkin.

| Criterion | Level 0 | 1 | 2 | 3 | Last order | Registered |
|---|---|---|---|---|---|---|
| C1 total loss per length vs the reference (`730.99 W/m`) | `1.95e-2` | `4.97e-3` | `1.25e-3` | `3.13e-4` | 1.998 | `<= 3e-3`: met |
| C1 centre rise vs the reference (`256.13 K`) | `1.72e-2` | `4.41e-3` | `1.11e-3` | `2.78e-4` | 1.997 | `<= 3e-3`: met |
| C1 temperature, whole mesh (as H1(a)) | `1.70e-2` | `4.35e-3` | `1.09e-3` | `2.74e-4` | 1.997 | `<= 2e-3`, `>= 1.8`: met |
| C2 one-way at `sigma(300 K)` vs the iteration, total loss | `0.237` | `0.245` | `0.247` | `0.247` | — | `>= 10 x` the C1 loss error (`790 x`): met |

The iteration took 43 or 44 relaxed steps on every level (last temperature change `<= 5e-8 K`, conductivity
change `<= 1e-10`). Level 3 took 2,552 s and 3.9 GB (one thread). C3 (the contract: one pass without a model,
equal to the one-way solve bit for bit; the iteration limit; the temperature range) is met.

## Limitations

- The element loss density converges at first order on lowest-order Nédélec tetrahedra (L1 above); the
  total loss and the temperature converge at second order.
- One way unless `sigma(T)` is iterated; `mu_r` does not depend on temperature. Newton steps are not
  offered for the induction iteration.
- Same mesh only, and stranded-coil resistance and hysteresis losses are not included.
- Steady coupling only. The transient route is the loss density as a constant source.
- The validated cases are z-invariant one-layer slabs. The coupling itself has no such restriction.
