# Electroquasistatics: charge relaxation and lossy dielectrics

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electroquasistatic.md)

`galerkin.electroquasistatic` (2D, planar per metre of depth or axisymmetric over the full revolution) and
`galerkin.electroquasistatic3d` solve conduction and polarization together, in SI units, on P1 triangles and
tetrahedra. They give the potential after a voltage step, the charge that gathers on interfaces, and the
admittance and loss of a lossy dielectric at one frequency. Metal and insulator may be in the same model.

For a loss-free dielectric use [electrostatics](electrostatics.md) ([3D](electrostatics_3d.md)); for a steady
current, [electric conduction](electric_steady2d.md).

**When electrostatics refuses a lossy model.** The electrostatic solvers also take a complex permittivity. With a
strongly conducting part, such as a floating metal written as `eps' + i sigma/(omega eps0)`, they stop with
"electrostatic solve failed component charge balance". Use the solvers on this page in that case, with the metal's
`electrical_conductivity`.

## Formulation

```text
div(sigma grad V + d/dt(eps0 eps_r grad V)) = 0,    E = -grad V
```

- **One frequency**, `exp(-i omega t)` as in galerkin's other public complex values:
  `div(kappa grad V) = 0` with `kappa = sigma - i omega eps0 eps_r`. The admittance is `Y = G - i omega C`, so a
  capacitor has `Im Y < 0`. (In the `exp(+j omega t)` convention of circuit texts, take the complex conjugate.)
- **In time**, the nodal charge `q = int eps0 eps_r grad V . grad phi_i` obeys
  `dq/dt = -int sigma grad V . grad phi_i` at every node that no conductor holds.
- Conductors are node sets held at a potential. The rest of the boundary carries no current.
- Magnetic induction is neglected (`curl E = 0`).

### The state at the first instant

Index 0 of a transient result is the state just after `time[0]`. Free charge cannot move in zero time. The solver
therefore keeps every nodal free charge of the state before, puts the conductors at their potentials of `time[0]`,
and lets only the polarization follow. The charge that jump delivers is in `charge` at index 0.

The state before is `initial_electric_potential` (0 V everywhere by default) plus `initial_free_charge_density`.
For a jump at a later time, end the run there and start another with `initial_electric_potential` set to the last
potential. A jump inside a step is not resolved: a function of time that jumps during the run loses the order of the
scheme, and nothing in the result shows it.

**Energy of a jump.** With the free charge fixed, the charge `dQ` a conductor delivers grows in proportion to its
voltage, so the stored energy grows by exactly `1/2 sum (V_before + V_after) dQ`. An ideal source that is already at the
new potential does the work `sum V_after dQ`. The difference, `1/2 sum (V_after - V_before) dQ`, is lost in the source
and its leads. It is outside this model and not in `joule_power`: from rest it is half of the source's work, the
known loss of charging a capacitor. After the jump,

```text
stored_energy(t) + int joule_power dt = stored_energy(0+) + sum int V dQ
```

**Metal at the first instants.** At index 0 metal is only polarized, as if it were a dielectric; its charge moves in the
first step. Two outputs are therefore not usable at the start, with either scheme and at any practical step:

- `joule_power` at index 0, in any model that holds metal, floating metal included. Sum the loss, and the balance above,
  from index 1.
- `current` at indices 0 and 1, for a conductor that touches metal. Take the total current from the differences of
  `charge`.

For 0.5 mm of copper on 0.5 mm of a dielectric with `sigma = 1e-11 S/m`, 100 V and steps of 0.05 s, the conduction
current of the plate on the copper is 4.5e18 times the steady value at index 0, -256 times it at index 1 (54 times with
backward Euler) and right from index 2 on. The loss is 3.4e18 times the steady value at index 0 and right from index 1.
Potential and `charge` are right at every index. Nothing warns.

### Time integration

`time_integration="sdirk2"` (default) is the two-stage diagonally implicit scheme with `gamma = 1 - 1/sqrt(2)`:
second order, L-stable, one step, so the grid may be non-uniform and a restart needs no special start.
`"backward_euler"` is first order. The scheme advances the nodal charge, so it conserves charge. Each run of equal
steps is factorized once. Steps count as equal when they differ by no more than the rounding of their own instants, and
never by more than 1e-8 of the step; far from `t = 0`, where that rounding is larger, each different step is factorized. Give
`time` from 0 when the steps are short.

**Long steps.** L-stable does not mean monotone. One SDIRK2 step of length `dt` leaves the fraction `R` of a charge that
relaxes with `tau = eps/sigma`:

| dt/tau | 1 | 2.41 | 4 | 8.24 | 50 | 500 |
|---|---|---|---|---|---|---|
| `R` (SDIRK2) | 0.350 | 0 | -0.139 | **-0.207** | -0.081 | -0.0095 |
| `R` (backward Euler) | 0.500 | 0.293 | 0.200 | 0.108 | 0.020 | 0.002 |

Above 2.41 relaxation times SDIRK2 reverses the sign of the charge at each step while it decays. Models whose
materials relax at very different rates meet this easily. When a step reverses the charge of some material by more than
1 %, the solver gives a `RuntimeWarning` with the step and the relaxation time. Then take steps below 2.4 relaxation
times of that material, or `time_integration="backward_euler"`, which never reverses a charge but is first order.
Metal gives no warning: at `dt/tau` near 1e19 it settles within the step. The check looks at each material by itself; a
thin layer beside a different material can relax at a rate of its own, which it does not see.

### Metal beside an insulator

At 50 Hz copper has `sigma = 6e7 S/m` against `omega eps` near `1e-8 S/m` in a dielectric, a ratio near 1e16. In a
matrix of nodal potentials the dielectric's part of a row at the metal's surface is then rounded away, and with it
the net current balance of a metal that touches no conductor. The result can be wrong by tens of percent while the
residual stays at rounding level (measured below). These solvers use other unknowns:

- Thresholds are set every factor 1e3 below the largest `|kappa|`. The connected groups of cells above each one are
  clusters, which nest.
- A cluster has a common potential as one unknown; its nodes carry their differences from it.
- A cell inside a cluster has no entry in the cluster's column, by construction. The cluster's row is its net
  current through the material around it.
- Fields, charges and currents are computed from these unknowns, not from differences of nodal volts.

The solve is accepted when `|r_i| <= 1e-10 (|K| |u| + |f|)_i` holds in **every row** of this system, so the balance
of a floating conductor is checked on its own scale. Otherwise it raises `ValueError`.

## API

```python
from galerkin.electroquasistatic import (solve_harmonic_electroquasistatic, admittance_matrix,
                                         solve_transient_electroquasistatic)
from galerkin.electroquasistatic3d import (solve_harmonic_electroquasistatic_3d, admittance_matrix_3d,
                                           solve_transient_electroquasistatic_3d)
```

Quantities are keyword-only SI registry names. NumPy only: a JAX or PyTorch value raises `TypeError`.

| Argument | Meaning |
|---|---|
| `frequency` | Hz, > 0 (harmonic and admittance) |
| `time` | `(S,)` instants in s, increasing, any spacing (transient) |
| `relative_permittivity` | a scalar, a `{region name: value}` table or one value per cell; real > 0, or at one frequency complex with `Im >= 0` (`eps' (1 + i tan d)`) |
| `electrical_conductivity` | S/m, >= 0, in the same three forms |
| `conductors` | `{name: (node ids, volts)}`; volts is a scalar or one value per listed node, complex at one frequency, or in time also a function of `t` returning either. For the admittance `{name: node ids}` |
| `ground` | node ids at 0 V, reported as `"ground"`; required for the admittance |
| `initial_electric_potential`, `initial_free_charge_density` | the state before `time[0]`: `(N,)` V, and C/m³ as a scalar, table or one value per cell |
| `time_integration` | `"sdirk2"` or `"backward_euler"` |
| `coordinate_system` | 2D only: `"cartesian"` or `"axisymmetric"` ((r, z) nodes) |

Every connected part of the mesh needs a conductor. Result fields (planar rates end in `_per_depth`; arrays are
read-only; `.units` gives each field's unit):

| Field | Harmonic | Transient |
|---|---|---|
| `electric_potential`, `electric_field` | `(N,)` V, `(T, d)` V/m, complex peak values | `(S, N)`, `(S, T, d)` |
| `current_density` | `kappa E`, conduction plus displacement, A/m² | — |
| `current` (in time, with metal: not at indices 0 and 1) | total current each conductor feeds into the body, A | **conduction** current only, `(S,)` per conductor |
| `charge` | — | charge each conductor has delivered since before `time[0]`, C |
| `free_charge` | — | `(S, N)` C, zero at conductor nodes; sum it over an interface's nodes for the interface charge |
| `joule_power` (in time, with metal: not at index 0) | time average, `1/2 int (sigma + omega eps0 Im eps_r) \|E\|²`, W | `int sigma \|E\|²`, `(S,)` |
| `stored_energy` | — | `1/2 int eps0 eps_r \|E\|²`, J |

The mean total current of a conductor over a step is the difference of `charge` divided by the step. The delivered
charges of all conductors sum to minus the integral of `initial_free_charge_density`, zero without one.

`admittance_matrix` returns `Y` in S (S/m for planar): entry (i, j) is the current of conductor i with conductor j at
1 V and the others at 0 V. The complex capacitance is `Y / (-i omega)`.

## Example

A two-layer capacitor (Maxwell-Wagner): the interface starts at the capacitive divider and ends at the resistive one.

```python
import numpy as np
from galerkin.electroquasistatic import admittance_matrix, solve_transient_electroquasistatic
from galerkin.mesh import layered_rectangle_mesh

mesh = layered_rectangle_mesh([0.5e-3, 1.0e-3], 1.0e-3, 4, 4, region_names=["left", "right"])  # metres
x = mesh.nodes[:, 0]
materials = dict(relative_permittivity={"left": 2.0, "right": 5.0},
                 electrical_conductivity={"left": 1e-10, "right": 3e-11})
driven, grounded = np.flatnonzero(x == 0), np.flatnonzero(x == x.max())
middle = np.flatnonzero(np.isclose(x, 0.5e-3))

tau = 8.8541878188e-12 * (2.0 + 5.0) / (1e-10 + 3e-11)                              # 0.477 s
step = solve_transient_electroquasistatic(mesh, time=np.linspace(0, 10 * tau, 201), ground=grounded,
                                          conductors={"driven": (driven, 100.0)}, **materials)
print(step.electric_potential[0, middle[0]], step.electric_potential[-1, middle[0]])  # 28.571 V, 76.921 V
print(step.free_charge_per_depth[-1, middle].sum())                                  # interface charge, C/m

Y = admittance_matrix(mesh, frequency=1.0, conductors={"driven": driven}, ground=grounded, **materials)
print(Y[0, 0] / (-2j * np.pi))                                                       # complex capacitance, F/m
```

## Validation

The criteria were registered before the code, and no threshold was changed. Measured 2026-12-23 on Linux, Python
3.12, NumPy 2.5.4, SciPy 1.18.1.

```sh
python -m pytest -q -s tests/galerkin/test_electroquasistatic.py tests/galerkin/test_crosscheck_skfem_electroquasistatic.py tests/refsol/test_electroquasistatic_reference.py
OPENPHYSICS_ELECTROQUASISTATIC_GATES=1 python -m pytest -q -s tests/galerkin/test_electroquasistatic.py -k two_shells_3d
```

The closed forms are in `refsol.electroquasistatic`, which never imports the engine; its own tests rebuild them by
integrating the interface charge equation to 1e-10. "60 digits" is an mpmath elimination of the same element
matrices, with every diagonal formed as minus its row's sum.

| Criterion | Bound | Measured |
|---|---|---|
| C1 layered plate admittance, 2D and 3D, 1 mHz to 1 MHz, with copper between or touching the plates | 1e-12 | 3.6e-15 |
| C2a two-layer step: capacitive start; resistive end after 60 tau | 1e-12; 1e-10 | 2.8e-16; 1.1e-16 |
| C2b interface and delivered charge at tau, tau/20 to tau/160 | order 1.9 (SDIRK2), 0.95 (Euler); finest 1e-5 | 2.00, 0.996; 9.2e-7 |
| C2c sinusoidal voltage; geometrically growing steps | order 1.9 | 2.00; 2.01 |
| C2d, post hoc: 341 instants from 1e-13 to 1e4 s, six instants ending at 1e6 s, and steps 100 s from zero, against the scheme's own factors; the first against the closed form | 1e-12; 1e-3 | 2.3e-15; 1.2e-4 |
| C3 uniform charge at every node no conductor holds decays by the scheme's own factor | 1e-11 | 2.8e-15 |
| C3, post hoc: steps of 8.24 tau reverse the charge by -0.207 and warn; backward Euler keeps its sign | 1e-11 | 1.2e-15 |
| C4b sphere in a ball held at `-E0 z`, axisymmetric, conductivity ratio 1e-3, 1e3, copper, and a step | order 1.8; finest 1e-3 | 1.91 to 1.94; 5.0e-5 |
| C5 floating block, `sigma` 1e-8 to 1e12 S/m, 50 Hz and 1 MHz, 2D and 3D, against 60 digits | 1e-12 | 1.3e-14 (V), 2.0e-14 (I) |
| C5 five materials, each 500 times less conducting than the last, floating and held | 1e-12 | 3.3e-16 (V), 6.7e-16 (I) |
| C5 one time step of 1 ns, 1 ms and 1 s with floating copper | 1e-12 | 1.3e-14 |
| C6 one dielectric cell wrong by 1e-6 in the factor | refused | refused; its residual relative to the largest row is 1.1e-16 |
| C7 delivered charges sum to zero; floating copper's net charge after 1,000 steps | 1e-12 | 8.0e-15; 3.0e-15 |
| C7 loss against `1/2 Re sum V conj(I)`; energy balance in time | 1e-10; order 1.9 | 2.6e-14; 2.00 |
| C7d, post hoc: energy of a jump, from rest and from 1 V to 3 V; balance from before the first jump | 1e-12; order 1.9 | 4.3e-16; 2.00 |
| C8 capacitance matrix at `sigma = 0`; conductance at `omega tau = 1e-7` | 1e-12; 1e-10 | 7.3e-16; 7.3e-15 |
| C9 scikit-fem, same mesh: harmonic V and Y; one Euler step; 320 steps against Radau | 1e-9; 1e-10; 1e-5 | 9.8e-15; 2.4e-15; 4.0e-8 |
| C10 lengths from 1 nm to 1 km; conductivity times 1e±9 with time over it | 1e-12 | 6.8e-15; 2.2e-16 |
| C11 symmetry of Y; restart against the whole run | 1e-12 | 7.9e-17; 2.8e-16 |

**The control of C5.** The same floating copper block at 50 Hz, solved with nodal potentials, is wrong by 0.28 V (2D)
and 0.40 V (3D) for a 1 V drive, with residuals at rounding level.

The rows C3 and C7d marked post hoc were added after an independent review of the criteria, when the other results were
known. C2d was added after an independent review of the code, which found that a grid ending late solved its early, short
steps with the wrong length, without a warning: by 0.26 V of a 1 V step on the six instants. The code was corrected.
C7's energy balance in time counts from the state just after the first jump.

Two checks were strengthened after a first result, neither by moving a bound. An irregular mesh and the current
density inside the metal were added to C5 (5.8e-15), because removing the rule that leaves a cell out of its own
cluster's column passed every regular-grid case. The materials of C9's long run were changed, because the first
choice had already settled at the compared instant.

### Spheres under refinement (C4a)

Two concentric lossy shells, radii 0.5, 0.75 and 1 m, `eps_r` 2 and 5, `sigma` 1e-10 and 3e-11 S/m. Relative errors
of the admittance at three frequencies and of the charge delivered at `t = tau`:

| Mesh | h (m) | omega tau = 0.1 | 1 | 10 | charge at tau |
|---|---|---|---|---|---|
| axisymmetric | 0.05 | 1.60e-3 | 1.88e-3 | 2.13e-3 | 1.89e-3 |
| axisymmetric | 0.035 | 8.15e-4 | 9.63e-4 | 1.091e-3 | 9.66e-4 |
| axisymmetric, post hoc | 0.025 | 4.00e-4 | 4.72e-4 | 5.35e-4 | 4.74e-4 |
| 3D, 25,895 nodes | 0.05 | 1.41e-3 | 1.72e-3 | 1.99e-3 | 1.73e-3 |
| 3D, 71,771 nodes | 0.035 | 7.24e-4 | 8.91e-4 | 1.033e-3 | 8.96e-4 |

- Axisymmetric order over 0.05 to 0.035 m: 1.88 (bound 1.8).
- C4a, axisymmetric finest error at h = 0.035 m: 1.091e-3 at `omega tau = 10` against the bound 1e-3: **registered, not met**. The mesh sets this error: `galerkin.electrostatics` is off by 1.093e-3 on the same mesh. A post hoc mesh of h = 0.025 m gives 5.35e-4, and the test applies the unchanged bound there.
- 3D order over 0.05 to 0.035 m: 1.84 to 1.88 (bound 1.8); finest error 1.033e-3 against the registered 2e-3. This run
  takes 13 minutes on a shared machine, so it is defined only with the environment variable above and is run by hand.

## Limits

- **No magnetic induction.** There is no wave propagation, skin effect or eddy current. The model needs a size far
  below the wavelength `2 pi / (omega sqrt(mu eps))` and, where the current distribution inside a conductor matters,
  far below its skin depth `sqrt(2 / (omega mu sigma))`. Nothing in the result warns when this fails.
- **No breakdown.** The solvers give fields and charges. They do not predict electrostatic-discharge damage,
  dielectric breakdown or arcing.
- Materials are linear, isotropic and constant in time. A complex permittivity belongs to one frequency; in time give
  the loss as a conductivity.
- P1 only, no open boundary, no floating-conductor output: read a floating metal's potential at any of its nodes.
- Contrast that comes from very thin cells instead of materials is not treated by the clusters.
- A transient result holds every instant: `S (N + d T + N)` numbers.
- **Model size in 3D.** The solve is a sparse direct one, and its cost grows much faster than the node count. One
  harmonic solve of a cube (four cores, 2026-12-23), homogeneous and with one floating copper block that fills most of it:

| Nodes | Homogeneous: time, factor entries | Copper block: time, factor entries | Peak memory |
|---|---|---|---|
| 9,261 | 0.7 s, 2.5e6 | 1.0 s, 2.9e6 | 0.3 GiB |
| 29,791 | 4.4 s, 1.7e7 | 8.0 s, 1.8e7 | 1.0 GiB |
| 68,921 | 20 s, 5.6e7 | 38 s, 6.6e7 | 3.0 GiB |

The block's common potential couples every node of its surface, which adds 10 to 18 % to the factor and up to
doubles the time. Plan for about 70,000 nodes; larger models were not measured, and there is no iterative solver
here. `solve_electrostatics_3d` with a complex permittivity takes 12.0 s on the 29,791-node homogeneous mesh.
