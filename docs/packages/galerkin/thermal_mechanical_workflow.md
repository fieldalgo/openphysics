# Explicit steady heat → thermoelastic mechanics

[한국어](../../locales/ko/pages/packages/galerkin/thermal_mechanical_workflow.md)

This Python workflow (its JSON/CLI counterpart is [`mechanics.thermoelastic2d`](../simcase/mechanics2d.md)) calls the existing heat solver, freezes its nodal
Kelvin field, then calls the existing prescribed-temperature mechanical stage
on one isolated reference mesh. It is steady, one-way and small-strain; it is
not a thermodynamically coupled or transient solver. Import the submodule
explicitly. No top-level export, model schema, CLI, Studio, persistence, Robin,
flux, mechanical traction, remeshing, temperature-dependent material or 3D
feature is added. k, E, nu, alpha and a constant heat source may each be one
scalar or a `{region name: value}` mapping; the per-region contract, manifest
record (`{'kind': 'per_region', ...}` for the source, sorted dictionaries for
materials) and its coupled composite-cylinder validation are in
[multimaterial](multimaterial.md). For mechanics that feeds back into heat
through a gas gap, see [two-way gap coupling](#two-way-gap-coupling) below.

## API and SI boundary

```python
from galerkin.mesh import rectangle_mesh
from galerkin.thermal_mechanical import solve_steady_thermoelasticity

n = 8
mesh = rectangle_mesh(1., 1., n, n)
thermal = {int(i): 303.15 for i in mesh.boundary['left']}
thermal.update({int(i): 323.15 for i in mesh.boundary['right']})
result = solve_steady_thermoelasticity(
    mesh, thermal_conductivity=10., prescribed_temperature=thermal,
    heat_source_density=0., youngs_modulus=70e9, poisson_ratio=.3, plane='strain',
    linear_expansion_coefficient=12e-6, stress_free_temperature=293.15,
    prescribed_displacement={(0, 0): 0., (0, 1): 0., (n, 1): 0.},
    body_force_density=(0., 0.))
```

Full signature:

```python
solve_steady_thermoelasticity(
    mesh, *, thermal_conductivity, prescribed_temperature,
    heat_source_density=None, youngs_modulus, poisson_ratio, plane,
    linear_expansion_coefficient, stress_free_temperature,
    prescribed_displacement, body_force_density=None, motion=None)
```

| Input | Meaning and validation |
| --- | --- |
| mesh | galerkin Mesh, nodes (N,2) m, integer triangles (M,3); reference geometry |
| thermal_conductivity | finite constant k>0, W/(m K), or `{region name: k}` over `mesh.region_names` |
| prescribed_temperature | exterior integer node → finite absolute K; remainder insulated |
| heat_source_density | `None` (no source), finite signed scalar, `{region name: Q}`, or callback (Q,2) metre points → (Q,) W/m³ |
| youngs_modulus / poisson_ratio | finite E>0 Pa / -1<nu<0.5; each a scalar or `{region name: value}` |
| plane | explicitly `stress` or `strain` |
| linear_expansion_coefficient | finite signed **linear** alpha, 1/K; zero/negative allowed; scalar or `{region name: alpha}` |
| stress_free_temperature | required finite nonnegative absolute K, no implicit reference |
| prescribed_displacement | exterior (node,component) → displacement m; component0=x,1=y |
| body_force_density | `None` (none), finite (2,) or callback (Q,2) metre points → (Q,2) N/m³ |
| motion | `None`, or a `galerkin.shape.MeshMotion` ([shape derivatives](shape_derivative.md)) |

Every quantity is a number in SI units: there is no `units=` argument and no
conversion, and a `str` value (such as `"10 W/(m K)"`) raises `TypeError`.

Each heat component needs a Dirichlet anchor; each mechanical component needs
three independent rigid-mode constraints. Remaining mechanical components have
zero **total thermoelastic natural traction**, not zero elastic-only traction.
Thermal tags do not imply mechanical fixing. No springs or fallback supports
are added. Existing geometry, material, residual and constraint checks remain.
Near-incompressible plane-strain P1 locking remains a limitation.

The caller converts mm/um descriptions to metres before entry, including body
force coordinates and displacement supports. Other numeric inputs retain the
fixed SI units above. False metre/K labels cannot be detected from arrays:
a supplied20 is20K, not automatically Celsius. A caller-side Mesh constructor
may already have cast fractional indices or repaired orientation; lost history
cannot be recovered. The workflow checks its copied raw arrays before its own
constructor can cast indices or flip triangles: fractional/boolean connectivity,
nonfinite coordinates and nonpositive orientation are rejected, not repaired.
Existing component validators then reject nonconformity, overlap and bad supports.

## Isolation, transfer and lifetime

Nodes, connectivity, boundary arrays, region metadata, constant materials,
constant body force and support maps are copied. Both stages use the **same
private Mesh object**, preserving node/element order and undeformed coordinates.
Detected private mesh/boundary/region mutation during execution fails the stage.
Changing the caller's original arrays from a callback cannot alter those copies.
Callbacks themselves remain external mutable code; their behavior and side
effects are not authenticated, copied, made pure or made thread safe.

After heat succeeds, its temperature must be a finite real (N,) array. Negative
Kelvin is an explicit `transfer` error reporting minimum/node. Nonfinite entries
report a node; shape/type errors identify the expected contract. The heat solver
mathematically permits negative temperatures, but this workflow's snapshot domain
does not. There is no clamp, absolute value, hidden offset, Tref shift or tolerance
exemption. Mechanics is not called after a heat/transfer failure.

The snapshot is an exact nodal-P1 copy with canonical little-endian float64/int64,
immutable bytes backing, schema1, m/K and reproducible framed FNV-1a64 checksums.
It binds exact coordinates/connectivity/node and element order; equivalent
copied mesh arrays work, reordered/scaled/remeshed arrays do not. No interpolation
or automatic permutation is performed. Boundary/configuration data are separately
recorded in the manifest rather than certified by the snapshot mesh checksum.

`heat.temperature` can be changed after return without changing the already
frozen snapshot. Re-freezing is an explicit new transfer. Component result arrays
and the owned reference Mesh retain their existing mutability. The aggregate does
not revalidate them whenever a property is read; a completed execution manifest
is **not post-return integrity certification**. The immutable snapshot survives
its original inputs. Passing a subsequently changed mesh to the mechanical API
is checked by that API, but merely editing the returned Mesh does not retroactively
change or recertify the completed run.

## Aggregate and canonical manifest

`SteadyThermoelasticResult` has:

| Member | Contract |
| --- | --- |
| reference_mesh | isolated owned Mesh; SI reference nodes, mutable after return |
| heat | the steady heat result, a `PlanarSteadyHeatResult`: temperature, heat_flux and the generated, reaction and residual heat rates per depth (`*_heat_rate_per_depth`) |
| temperature_snapshot | immutable TemperatureSnapshot actually passed to mechanics |
| mechanics | existing ThermoelasticResult; fields, separate loads, reactions, physical energy |
| manifest_json | immutable canonical JSON string |
| manifest | freshly decoded dictionary on every access |

```python
metadata = result.manifest
metadata['units']['node_coordinates'] = 'mm'
assert result.manifest['units']['node_coordinates'] == 'm'
assert result.mechanics.temperature_snapshot is result.temperature_snapshot
```

JSON uses sorted keys, compact separators and finite numbers. Schema is
`galerkin-steady-thermoelasticity-v2`; every key is a registry name. `units`
maps each input quantity (`node_coordinates`, `thermal_conductivity`,
`youngs_modulus`, `poisson_ratio`, `linear_expansion_coefficient`,
`stress_free_temperature`, `prescribed_temperature`, `prescribed_displacement`,
`heat_source_density`, `body_force_density`) and each field of `heat` and
`mechanics` (their `.units`) to its SI unit. `inputs` records the materials
(`thermal_conductivity`, `youngs_modulus`, `poisson_ratio`,
`linear_expansion_coefficient`, each a float or a `{region name: float}`
dictionary with sorted keys, `stress_free_temperature` and `plane`), the sorted
`prescribed_temperature` and `prescribed_displacement`, and
`heat_source_density`/`body_force_density` (`{'kind': 'constant', 'value': ...}`,
`{'kind': 'per_region', 'value': {...}}` for a region source, or callable
labels). The manifest also records mesh counts/boundary/region metadata,
mesh/temperature/snapshot hashes, the exact-copy transfer policy and the
completed stage statuses. Schema v1 (unit-suffixed keys, a `units` argument and
`quantity_units`) is no longer written.
No moving Git revision is asserted as the whole runtime version; exact source
manifests belong in external validation evidence.

Origin is `workflow_owned_heat_call`: this invocation called the heat component.
Authentication is `not_certified`. Callable inputs are `caller_provided`,
`fingerprinted: false`; no repr/address or fabricated code fingerprint is used.
Checksums are reproducibility identifiers, not signatures or proof of physical
units, external source or callback purity. The workflow does not accept a manual
heat-result shortcut and never upgrades an externally supplied field to certified
heat origin. Post-return mutable arrays may no longer match recorded hashes.

## Stage errors and failure boundary

`WorkflowStageError` is a ValueError with `.stage` and the original exception in
`.__cause__`. Stages are `input`, `heat`, `transfer`, `mechanics`, `manifest`.
Input checks/copies precede heat. Component heat validation/solve failure is heat;
freeze/domain failure is transfer; component mechanical validation/solve failure
is mechanics; canonical serialization failure is manifest. Detected private mesh
mutation is labelled at the component boundary where it was observed.
The stages run as a `OneWayChain` of the [coupling layer](coupling.md); the
manifest's completed stage statuses are the chain's completed stages after
`input`. The checked nodal Kelvin array becomes a node `Field` in K and passes
the same-mesh identity transfer before it is frozen.

```python
from galerkin.thermal_mechanical import WorkflowStageError
try:
    solve_steady_thermoelasticity(mesh, **parameters)
except WorkflowStageError as error:
    print(error.stage, str(error), type(error.__cause__).__name__)
```

Here `parameters` denotes a complete argument dictionary from the signature.
No successful aggregate is returned after any stage fails. This API introduces
no partial-result, save, cleanup or persistence contract. Ordinary Python call
binding errors (missing/unknown arguments) occur before pipeline execution;
KeyboardInterrupt/SystemExit are not converted into workflow failures.

## Physics and separate accounting

Heat solves `-div(k grad T)=Q`; q=-k grad T. With heat reaction rT on fixed
nodes, `sum(load)+sum(reaction)=0`, signed net outward heat=-sum(reaction).
Heat nodal load/reaction/residual are W/m of depth; flux is W/m².

For mechanics let a=alpha(T-Tref), e=(exx,eyy,gamma_xy), gamma_xy=2epsilon_xy,
m=(1,1,0), mu=E/[2(1+nu)], lambda=E nu/[(1+nu)(1-2nu)]. The parent3D law is
sigma=2mu(epsilon-aI)+lambda tr(epsilon-aI)I. In-plane stress is D e-q m,
with q=E a/(1-nu) PS and E a/(1-2nu) PE. PS sigma_zz=0 and
`epsilon_zz=((1+nu)a-nu(exx+eyy))/(1-nu)`; PE epsilon_zz=0 and
`sigma_zz=lambda(exx+eyy)-E a/(1-2nu)`.

Thermal weak load is positive `g=integral B^T q m dA`, and is not a physical
external body force. A body-force-only replacement loses boundary terms and
uniform free expansion. Physical thermal strain remains aI in3D, including z;
PE effective (1+nu)a is only a reduced load representation.

Total strain (`strain`) is cell-constant; thermal/elastic strain, stress,
`stress_zz` and `strain_zz` are centroid samples. Stress generally varies linearly in a cell
because T is P1. Use the snapshot's P1 T and cell displacement strain to recover
pointwise stress; do not interpret centroid samples as the complete constant
field. Plane stress is a local reduction, not reconstructed3D warping.

Mechanical external load (`applied_force_per_depth`), thermal-equivalent load
(`thermal_equivalent_force_per_depth`), reaction (`reaction_force_per_depth`) and
residual (`residual_force_per_depth`) are separate N/m of depth; the total load
is external+thermal (there is no field for it). Reaction equals
Ku-f-g on fixed components, zero on free; full residual retains all components.
Physical elastic energy U (`strain_energy_per_depth`) is J/m, from original3D elastic energy:

```text
PS: psi=.5(e-a m)^T Dps(e-a m)
PE: psi=.5(e-(1+nu)a m)^T Dpe(e-(1+nu)a m)+.5 E a²
U=.5 u^T K u-u^T g+CT
u^T K u=u^T(f+g+r)
2U=u^T f+u_D^T r_D-u^T g+2CT
```

CT is integral E a²/(1-nu) dA PS or1.5 E a²/(1-2nu) dA PE.
P1 temperature requires degree-two exact energy quadrature, not squared centroid
T. Nonzero prescribed displacement requires support work. These are endpoint
mechanical identities at fixed T, not total thermodynamic balance or heating-path
work. `T^T KT T` is W K/m, not elastic energy or stored heat. Multiply per-depth
forces/energy by physical thickness only in an explicit external operation.

## Reproduction and predeclared numerical gates

From an exact source checkout root with existing dependencies:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
PYTHONPATH=packages/galerkin/src \
python examples/galerkin/thermal_mechanical_workflow.py

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
python -m pytest -q tests/galerkin/test_thermal_mechanical_workflow.py \
  tests/galerkin/test_thermal_mechanical_workflow_physics.py
```

The example uses linear conduction T=Tref+10+20x, Q=0, k=10 on a1m square.
Compatible continuum free expansion has
vx=alpha10x+.5alpha20(x²-y²), vy=alpha10y+alpha20xy;
PS u=v, PE u=(1+nu)v. Quadratic displacement has FE error; linear heat is P1-exact.
Uniform20K heating gives PS u=a(x,y), zero stress/U; PE u=(1+nu)a(x,y),
sigma_zz=-Ea and U=.5 E a² area. Full exterior fixing instead gives -24MPa PS
or -42MPa PE normal stress for E70GPa, nu.3, alpha12e-6/K.

Producer numerical tests use these cases and sine MMS T=Tref+20sin(pi x)sin(pi y),
u=(1e-4,.6e-4)sin(pi x)sin(pi y), k10/E70GPa/nu.3/alpha12e-6 on a1m square.
Heat source comes from -k Laplacian(T); mechanical body force comes from
-div(total analytic stress), with both displacement components fixed on the
exterior for the sine case. Original3D tensor law and independent quadrature are
used, without production constitutive/assembly helpers or refsol imports.

Fixed n=8/16/32/64, **all three adjacent intervals**, both planes:

- L2 temperature/displacement order>=1.8; gradient/strain/full3D stress including
  sigma_zz/mechanical energy-norm order>=.9. Exact-zero linear heat/transfer uses
  exactness checks, not fabricated slopes.
- Separately compare numerical heat T_h, analytic nodal I_h T, u_h[T_h] and
  u_h[I_h T] to analytic fields. Snapshot nodal transfer is exact array equality.
  Heat-induced mechanical change obeys its elastic dual-norm bound; norm errors
  do not add as scalar magnitudes even when vector errors decompose.
- Uniform normalized fields/side reactions/physical U<=1e-10; independent weak
  loads, original3D stress/U and support-work audit<=1e-10; heat balance<=1e-10,
  mechanical force/moment<=1e-9. Correctly converted units agree<=1e-9.
- Norm quadrature8x8/10x10 differs<1% of measured error; analytic physical U
 12x12/16x16 differs<=1e-8 fixed energy scale. Physical U error decreases
  monotonically to<=.02 normalized; no invented raw-energy order2 gate.

Smooth convex-square P1 theory motivates first-order gradients and second-order
L2 convergence; thresholds are not fitted after observations. Tests preserve
component gates and include copy/stale/invalid/component supports, cooling,
negative/zero alpha, common reference shift, side reactions, nonzero support work
and actual direct-math wrong-PE/centroid-energy negative controls. These producer
checks are separate from independent acceptance and release/installed evidence.
No Windows, Actions or performance success is implied by the guide or by an
example. The guide and examples are not shipped in the distributions.

## Two-way gap coupling

`solve_gap_coupled_thermoelasticity` couples the two stages both ways: the
body faces a rigid wall at a fixed temperature across a gas gap, and its
thermal expansion narrows the gap, which changes how much heat crosses it.

```python
from galerkin.thermal_mechanical import solve_gap_coupled_thermoelasticity

result = solve_gap_coupled_thermoelasticity(
    mesh, thermal_conductivity=20.0, prescribed_temperature={},
    heat_source_density=1.25e7, youngs_modulus=200e9, poisson_ratio=0.0,
    plane="stress", linear_expansion_coefficient=1.2e-5,
    stress_free_temperature=300.0, prescribed_displacement=supports,
    gap_conductance={"right": (0.03, 50e-6, 300.0)})   # W/(m K), m, K
result.gap, result.iterations, result.heat, result.mechanics
```

- `gap_conductance` maps `boundary_edges` tags to (gas thermal conductivity
  k_gas W/(m K) ≥ 0, initial gap g0 m > 0, wall temperature K ≥ 0). On those
  edges the gap at each edge end is g = g0 − u·n, with u the nodal
  displacement and n the edge's outward unit normal. The body loses
  q·n = h (T − T_wall), where h = k_gas / ḡ is constant on each edge and ḡ is
  the mean of the edge's two end gaps. The wall does not move. Every other
  keyword is that of `solve_steady_thermoelasticity` (without `motion`). No
  gap edge node may have a prescribed temperature.
- The iteration works on the gap at both ends of every gap edge, starting
  from g0. Each iteration solves heat with h(g), then mechanics with that
  temperature, and forms the unrelaxed gap g̃ = g0 − u·n and its increment
  d = g̃ − g. It has converged when max|d| ≤ `relative_tolerance` · max g0 and
  the gap heat residual is at most `relative_tolerance` times the largest
  nodal gap heat. That residual is the heat of T through the gap edges with
  h(g̃) less that with h(g), integrated with two Gauss points per edge; it is
  the only part of the heat equation that changes with the gap. Otherwise
  g ← g + ω d with `relaxation_factor` ω, 0 < ω ≤ 1 (default 1). The test
  uses the unrelaxed increment, so a small ω cannot fake convergence.
- `GapCouplingError` (a `RuntimeError`) is raised instead of a result.
  Its `reason` is `"gap_closed"` when a relaxed gap is ≤ 0 (contact is not
  modelled), `"nonfinite"`, or `"iteration_limit"` after `iteration_limit`
  (default 100) heat and mechanics solves. It carries the `history` (per
  iteration: `max_increment` m, `relative_residual`, `min_gap` m) and the
  `last_heat` and `last_mechanics` results. A stage failure raises
  `WorkflowStageError` naming the stage and the iteration.
- The result holds the converged iteration's `heat`, `temperature_snapshot`
  and `mechanics`. `gap_nodes` (E × 2) holds the gap edges, and `gap` and
  `heat_transfer_coefficient` hold the values for the converged mechanics:
  the gap at each edge's ends (E × 2) and h on each edge (E). `iterations`, `gap_increments` and
  `relative_residuals` complete it. There is no manifest.
- With `gap_conductance=None` the result is that of
  `solve_steady_thermoelasticity`. With no expansion (α = 0) the iteration
  converges at once, and with k_gas = 0 within two iterations. In both cases
  the result equals the one-way chain bit for bit: heat with convection
  h = k_gas / g0, or with the gap edges insulated.

### Validation

`tests/galerkin/test_thermal_mechanical_gap_coupling.py` checks criteria fixed
before the code was written. The setup is a strip 10 mm × 2 mm with k = 20 W/(m K),
E = 200 GPa, ν = 0, plane stress, α = 1.2e-5 1/K, T_wall = stress-free
temperature = 300 K, k_gas = 0.03 W/(m K) and g0 = 50 µm. u_x = 0 holds on the
side away from the gap and u_y = 0 on top and bottom, so the exact
displacement is u_x = α ∫θ. The gap error is that of g0 − u·n at the mean
displacement of the gap side's nodes.

- Case A has a uniform source Q = 1.25e7 W/m³ and the far side insulated. The
  tip gap obeys g ↦ g0 − a − b g with a = αQL³/(3k) and b = αQL²/k_gas = 0.5,
  so g* = (g0 − a)/(1 + b) = 31.667 µm.
- Case B has no source and holds the far side at T_wall + 300 K. The gap is the
  positive root of k g² + (k_gas L − k g0 + 2ck) g + (c − g0) k_gas L = 0,
  with c = αLθ0/2, which gives 21.415 µm.

| Check | Criterion | Result |
|---|---|---|
| A gap error, mesh 80 × 16 | ≤ 1e-5 | 2.03e-6, met |
| A gap order, 40 × 8 → 80 × 16 | ≥ 1.8 | 1.98, met |
| A temperature error / max θ, 80 × 16 | ≤ 1e-4 | 1.42e-5, met |
| A temperature order | ≥ 1.5 | 1.76, met |
| A increment ratios against −b, 40 × 8 | relative difference ≤ 1e-6 | 2.1e-7 and 2.2e-9, met |
| A mirrored, gap on the left, 40 × 8 and 80 × 16 | ≤ 5e-5 and ≤ 1e-5 | 8.02e-6 and 2.03e-6, met |
| A first residual against an independent Gauss integral | relative difference ≤ 1e-10 | 3.6e-16, met |
| B gap error on single-row meshes 5 × 1, 20 × 1 and 80 × 1 | ≤ 1e-11 | 1.1e-14, 1.6e-14 and 6.7e-14, met (since the edge-mean h; before it 1.58e-6, 1.57e-7 and 1.02e-8) |
| B gap error, 80 × 16 | ≤ 1e-6 | 8.02e-8, met |
| B gap order, 40 × 8 → 80 × 16 | ≥ 1.8 | 2.82, met |
| No gap, no expansion, no gas conduction | equal to the one-way chain bit for bit | met; one iteration, then at most two |
| b = 0.9 with `iteration_limit=5` | refused, exactly 5 heat and 5 mechanics solves | met |
| b = 1.2 with ω = 1 | refused, `gap_closed` at iteration 1 | met |
| b = 1.2 with ω = 0.5, 40 × 8 | gap error ≤ 5e-5; increment ratios against 1 − ω(1 + b) = −0.1 within 1e-6 | gap 2.06e-5, met; ratios 1.3e-6 and 6.4e-6: registered, not met |
| ω = 1e-6 with `iteration_limit=20` | refused | met |
| k_gas = 0, ω = 1e-6, `iteration_limit=5`: the residual is 0, so the increment test alone decides | refused | met |
| Invalid inputs, text | `ValueError` before any solve, `TypeError` | met |
| h on a tilted edge, linear u | k_gas / (g0 − u(midpoint)·n) at every quadrature point to 1e-14 | met |

The registered criterion marked above is measured and reported here, not
asserted. The nodal displacements of P1 triangles differ between the two ends
of an edge at the element scale, where the exact gap is uniform. With h taken
at the gap interpolated linearly along the edge (the first version), the
single-row meshes were second order instead of exact. With h from the edge's
mean gap they are exact to rounding.

The relaxed case's increment ratios are a separate matter: the edge mean
leaves them unchanged. The discrete map is affine only to about 2e-7 relative
on 40 × 8 (the first ratio of case A). The relaxed factor −0.1 magnifies that
about six times, so the deviations are 1.3e-6 and 6.4e-6. They fall with the
mesh: 7.0e-6 and 3.5e-5 on 20 × 4, 1.8e-7 and 9.3e-7 on 80 × 16. On one row of
40 elements they are 8.7e-8 and 2.1e-7, so the variation across the edges is
not all of it. The criterion stays as registered; changing it, for example to
a finer mesh, is left to a decision of the user.

The relaxed case also changed the refusal rule after the first run. As
registered, a gap closure was any unrelaxed g̃ ≤ 0. That refused the
b = 1.2, ω = 0.5 case at iteration 1, where its first unrelaxed gap is
negative, before relaxation could act. The rule now applies to the relaxed
gap, at which h is evaluated; with ω = 1 the two rules agree.

### Limits

Planar and steady only, P1 triangles. The wall is rigid and isothermal. There
is no contact after the gap closes, no radiation across the gap, and no
temperature-dependent material. The coupling is a fixed point with constant
relaxation, not Newton. The nodal gap at an edge's ends carries the
element-scale variation of the P1 displacement: in case B its largest
endpoint error converges about first order (4.4e-5 at 80 × 16), while the
mean gap converges second order. h is taken constant on each edge for that
reason, so a gap that varies along an edge is resolved by the mesh only. Uniqueness is not claimed: the solver
reports the fixed point it reaches or refuses.
