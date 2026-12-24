# Transient heat on a fixed P1 mesh

[전체 한국어판](../../locales/ko/pages/packages/galerkin/transient_heat.md) · [Validation](transient_heat_validation.md)

**At a glance**

- **What it does:** `galerkin.transient_heat.solve_transient_heat` advances 2D heat conduction, c·dT/dt − div(k·grad T) = Q, on a fixed conforming P1 triangle mesh with consistent mass and backward Euler. Inputs are constant isotropic k [W/(m K)] and c [J/(m³ K)], a source Q [W/m³], explicit times [s], an initial field [K], fixed Dirichlet nodes with time-dependent temperatures and, on tagged exterior edges, a prescribed inward heat flux q_in [W/m²] (positive enters; g = −q_in below) or convection h·(T − T_amb) with the steady solver's input forms, each constant, spatially varying or time-dependent; other boundaries are insulated.
- **Axisymmetric:** `coordinate_system="axisymmetric"` reads the mesh as (r, z) and integrates the full revolution with the measure of [axisymmetric steady heat](thermal_axisymmetric.md); see [Axisymmetric transient heat](#axisymmetric-transient-heat).
- **Limits:** no radiation or temperature-dependent h; time-dependent boundary data are an engine feature only (the simcase document adapter takes constants); a time-dependent h is refused with JAX or PyTorch inputs; no restart or automatic heat-to-mechanics coupling. Finite negative Kelvin is not clamped, and no discrete maximum principle is promised.
- **Validation:** the [validation contract](transient_heat_validation.md) and [independent acceptance](transient_heat_independent_validation.md) fix backward-Euler order 0.9–1.1 against the exact discrete eigenmode product, and temperature L2 order ≥ 1.8 and flux L2 order ≥ 0.9 on a manufactured sine solution; the [flux and convection gates](transient_heat_validation.md#outward-flux-and-convection-gates) compare convective and constant-flux slabs with independent series, the steady solver and the per-step heat balance, and the [time-dependent gates](transient_heat_validation.md#time-dependent-flux-and-convection-gates) compare a sinusoidal ambient temperature and a ramped flux with closed forms. For the result of a specific commit, see its CI run.

## Evidence

This page defines the API contract. Results for a specific commit are that
commit's CI exits, logs and artifacts; the fixed gates and reproduction
commands are in the [validation guide](transient_heat_validation.md).

## Explicit submodule and minimal use

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.transient_heat import solve_transient_heat

mesh = rectangle_mesh(1., 1., 4, 4)  # metres
result = solve_transient_heat(
    mesh, thermal_conductivity=2.5, volumetric_heat_capacity=4.0,
    time=np.array([0., .1, .3]),
    initial_temperature=np.full(mesh.num_nodes, 300.),
    prescribed_temperature={}, heat_source_density=8.0)
outward_dirichlet_per_depth = -result.reaction_heat_rate_per_depth.sum(axis=1)   # W/m
```

The mathematical target in this insulated constant-source example is
T=300+(8/4)*t K, with zero flux and no thermostat reaction. This is an exact
reference expectation, **not an observed execution result**.

The exact keyword-only API is:

```text
solve_transient_heat(
    mesh, *, thermal_conductivity, volumetric_heat_capacity,
    time, initial_temperature, prescribed_temperature, heat_source_density=None,
    inward_heat_flux=None, convection=None, checkpoint_every=None,
    coordinate_system="cartesian", motion=None)
```

Import this submodule explicitly; no automatic top-level export is added.
The model is c*dT/dt-div(k*grad T)=Q, constant isotropic k>0, c>0 (one
material, or piecewise constant on named regions as described in
[multimaterial](multimaterial.md); the gates on this page use one material), fixed conforming CCW scalar P1 triangles, consistent mass and backward
Euler. Unselected natural boundaries are insulated. A fully insulated or
disconnected component needs no Dirichlet anchor: M/dt+K is positive definite
on valid used-node geometry. Do not copy a steady mandatory-anchor rule.

## Inputs and units

| Input | Contract |
|---|---|
| mesh | galerkin Mesh, finite coordinates in m; used-node, conforming, nonoverlapping manifold CCW triangles |
| thermal_conductivity | finite positive scalar k, W/(m K), or `{region name: k}`; or a `ThermalConductivityModel` k(T), alone or in the table ([k(T)](thermal_nonlinear_conductivity.md#transient-2d)) |
| volumetric_heat_capacity | finite positive scalar c, J/(m³ K), or `{region name: c}` |
| time | finite real 1D seconds, at least two, nonnegative, strictly increasing with finite positive differences |
| initial_temperature | finite real exactly (N,) K at time[0] |
| prescribed_temperature | fixed integer node (exterior or interior, as in [steady heat](thermal_steady2d.md)) -> scalar K or callback(time)->scalar K |
| heat_source_density | `None` (no source, the default), finite scalar W/m³, `{region name: Q}`, or callback(position,time)->exactly (Q,) W/m³ |
| inward_heat_flux | `None` or `{boundary_edges tag: q_in}`, q_in in W/m² (positive injects heat; the solver uses g = 0.0 − q_in, exactly); scalar, callback(position, outward_normal)->exactly (Q,), callback(time)->scalar or callback(position, outward_normal, time)->exactly (Q,) |
| convection | `None` or `{boundary_edges tag: (h, T_amb)}`, h ≥ 0 in W/(m² K), T_amb in K; each a scalar or any of the same callback forms |

A source callback receives (Q,2) metre coordinates and one scalar second value.
Flux and convection follow [steady outward flux and convection](thermal_flux_robin.md)
exactly: q·n = g + h·(T − T_amb) on the selected edges, the same 4-point edge
quadrature, the same edge validation (nonempty tagged exterior edges with one
incident triangle, no duplicate or fully Dirichlet edge, h ≥ 0) and the same
unit-length outward normals. Each of g, h and T_amb takes one of four forms,
told apart by the number of required positional parameters of a callback: a
scalar or a `callback(points_m, outward_normals)` is **static** and sampled once
before stepping, exactly as before; a `callback(time)` returning a scalar or a
`callback(position, outward_normal, time)` returning exactly (Q,) is
**time-dependent**. Time-dependent values are sampled at `time[0]` for
validation and then at the **end of every step, t_{n+1}**, the same instant at
which Dirichlet and source callbacks are evaluated (backward Euler uses the
right-endpoint data). Any other signature (no parameter, more than three,
variadic positionals, or a two-parameter callback whose parameter is named
`time_s`/`time`) is refused with ValueError before any sampling. Edge geometry
and validation run once; sampling and assembly failures at `time[0]` are
chained at time index 0, later ones at their step. The Robin matrix H is
assembled once unless h itself is time-dependent, in which case it is
reassembled at every step; G and B are re-evaluated at every step whenever any
value is time-dependent (an edge-local cost, small next to the per-step
factorization). A natural edge does not anchor anything that a Dirichlet node
would: a Robin-only component is well posed because M/dt + K + H_n is positive
definite.
There is no scalar broadcasting for callback outputs. Reject bool, complex,
nonfinite values, malformed shapes and bool/noninteger/interior/out-of-range
Dirichlet IDs. Mixed Python sequences are checked for booleans before dtype
coercion. Already converted floating arrays do not reveal their construction
history. There is no coordinate, time, Celsius or material-unit inference.

Finite negative K is permitted by this constant-capacity **linear mathematical
API**, as in standalone steady heat. This is not physical temperature/material
validity certification. Signed sources/sinks are allowed. Consistent-mass
evolution need not preserve nonnegative nodes; no clamping, mass lumping or
discrete maximum principle is promised. The separate heat-to-mechanics snapshot
policy still rejects negative K; this module does not alter that transfer API.

No temperature-dependent h, temperature-dependent capacity (k(T) is [separate](thermal_nonlinear_conductivity.md#transient-2d)) or continuously varying material, changing mesh,
adaptive time step, Crank–Nicolson, mechanics, schema/CLI/Studio, persistence or
restart API is included. Unexpected keywords are not silently ignored.

## Initial agreement and callback lifecycle

At each prescribed node, initial and sampled t0 boundary data must agree within:

```text
32*eps*max(1 K, abs(initial_i), abs(d_i))
```

No initial projection or overwrite is performed, even within the accepted
roundoff bound. The first old-state mass term uses the actual initial field.
Nonzero start time is allowed: initial data belong to the first supplied time.

Source and boundary callbacks must be pure and deterministic. Source is sampled
at t0 for validation and retained f0 diagnostics. It is then sampled once at
each requested time and BE uses the **right-endpoint** load. Each prescribed
boundary callback is also sampled once per time, and so is each time-dependent
flux or convection callback (static ones once, before stepping). No point-batch
or node evaluation-order guarantee is made. No initial rate or reaction is invented.

Geometry/connectivity, time, initial data, scalar inputs and the fixed
Dirichlet selection are copied/captured before callbacks. No concurrent caller
mutation during capture/solve is supported. Callback coordinates are copies;
later caller changes do not change returned histories or captured geometry.

The solve is eager and all-or-error. Structural input errors raise ValueError.
Preparation, sampling, solve, derived-history and final-copy failures are
chained as TransientHeatStepError, a ValueError subclass with time_index and
time; __cause__ preserves the original exception. Preparation is index0;
final-copy failure uses the last index/time. No successful partial result is
returned, and the accepted previous internal state is not replaced by a failed
trial. External callback side effects are not rolled back.

## Discretization and moving temperatures

```text
M_e = c*A/12 * [[2,1,1],[1,2,1],[1,1,2]]
K_ij = integral k*grad(N_i).grad(N_j)
H_n,ij = integral_Gamma h(t_n)*N_i*N_j ds        (convection edges)
G_n,i  = integral_Gamma g(t_n)*N_i ds            (inward_heat_flux edges, g = -q_in)
B_n,i  = integral_Gamma h(t_n)*T_amb(t_n)*N_i ds
f_i(t) = integral N_i*Q(x,t)
A_n = M/h_n + K + H_n
r_n = M*(T_n-T_n-1)/h_n + K*T_n + H_n*T_n - B_n + G_n - f_n

(A_FF)*T_F,n =
    f_F,n + B_n,F - G_n,F + M_FF*T_F,n-1/h_n
    - A_FC*d_n + M_FC*d_n-1/h_n
```

Both old and new M_FC terms are required. The implementation includes the full
old M*T and subtracts the full new A_FC*d; it does not solve a sequence of
steady problems. H_n, G_n and B_n are the steady solver's 4-point edge
integrals on edge geometry computed once: for static data they are assembled
once (H, G, B), for time-dependent data G_n and B_n are re-evaluated at every
step and H_n only when h varies; without flux or convection data they are
absent and the system and loads are exactly the Dirichlet-only ones. Spatial
source integration uses the existing 6x6 Duffy rule.

Each geometric component uses one **time-independent** initial offset for
subtractions/derivatives. Its stiffness image is mathematically zero and its
mass derivative is zero. H does not annihilate the offset: as in steady heat
the solve uses the increment u = T − offset with the shifted ambient load that
integrates h·(T_amb − offset of the component), and the convective rate is
C_n = H_n·u_n − shifted B_n = H_n·T_n − B_n. The offset is never reset at each time. Sparse
factorization is recomputed for each requested dt; no dt-independent reuse or
performance claim is made. Derived floating overflow or failed residual/balance
checks raises rather than returning a successful invalid history.

## Result arrays, lifetime and memory

A Cartesian solve returns a `PlanarTransientHeatResult` (frozen; a
`TransientHeatResult`) with the following owned read-only copied arrays, named
by the registry, and `.units` mapping each to its SI unit. N is nodes, M
triangles, Nt requested times and D unique sorted prescribed nodes.

| Field | Shape | Meaning / units |
|---|---|---|
| time | (Nt,) | requested seconds |
| temperature | (Nt,N) | nodal K, including exact copied initial field |
| heat_flux | (Nt,M,2) | element q=-k*grad(P1 T), W/m², including t0 |
| generated_heat_rate_per_depth | (Nt,N) | nodal f, W/m; f0 is diagnostic only |
| reaction_heat_rate_per_depth | (Nt-1,N) | original residual at fixed nodes, zero at free, W/m |
| residual_heat_rate_per_depth | (Nt-1,N) | full original BE residual at all nodes, W/m |
| heat_storage_rate_per_depth | (Nt-1,N) | M*(T_n-T_n-1)/h_n, W/m |
| stored_heat_per_depth | (Nt,) | H=1ᵀ M T, J/m |
| thermal_energy_functional_per_depth | (Nt,) | V=.5 Tᵀ M T, J K/m |
| prescribed_node_ids | (D,) | sorted unique fixed node indices |
| prescribed_temperature | (Nt,D) | sampled prescribed K |
| node_coordinates / triangles | (N,2) / (M,3) | copied SI geometry/connectivity/order |
| outward_prescribed_heat_rate_per_depth | (Nt-1,N) or None | G_n per step, W/m; None without inward_heat_flux/convection |
| outward_convective_heat_rate_per_depth | (Nt-1,N) or None | C_n = H_n*T_n-B_n, W/m; None without inward_heat_flux/convection |

The two boundary rates are positive outward. They are `None`, not zero arrays,
when neither `inward_heat_flux` nor `convection` is given, so a Dirichlet-only
result keeps its fields and memory unchanged. `residual_heat_rate_per_depth` and
`reaction_heat_rate_per_depth` include the H, G and B terms when they exist.

The two metadata fields thermal_conductivity and
volumetric_heat_capacity record the supplied constants (a float, or a
`{region name: float}` copy for per-region input). No unit,
provenance, hash or source-origin authentication is claimed. Read-only arrays
and a frozen container are not cryptographic protection against hostile code.

Histories alone use O(Nt*(N+M)) memory; sparse systems/factors and temporary
copies add memory, including at final result construction. No hidden
downsampling, streaming or restart is implemented. A large request may fail
allocation; no partial successful history is returned.

JAX or PyTorch inputs give histories in that library, not read-only, with
reverse-mode derivatives; their memory and the `checkpoint_every` option are in
[Derivatives with JAX and PyTorch](differentiation.md). With such inputs a
time-dependent g or T_amb is supported; a time-dependent h is refused with
ValueError (H would have to be reassembled inside the differentiated steps).

## Heat accounting and quadratic functional

All nodal rates are per unit out-of-plane depth W/m, not total W. Multiply
rates and H by explicit physical thickness in m to obtain W and J. Do not
multiply temperatures or fluxes. Mechanical N/m is not a thermal rate.

```text
H_n = 1^T*M*T_n                         [J/m]
V_n = .5*T_n^T*M*T_n                   [J K/m]
storage_n = M*(T_n-T_n-1)/h_n           [W/m]
reaction_n = residual_n on fixed DOFs  [W/m]
outward_D,n = -sum(reaction_n)
(H_n-H_n-1)/h_n = sum(f_n)+sum(reaction_n)-sum(G_n)-sum(C_n)
outward_D,n = sum(f_n)-sum(storage_n)-sum(G_n)-sum(C_n)
```

With flux or convection data, G_n and C_n are the two boundary result fields and
the identity holds on every connected component separately; without them the
G and C terms are absent. The free residual must stay within 1e-10 of the
absolute term scale (now including |H|·|u|, |shifted B| and |G|) and each
component's imbalance within 1e-10 of the sum of its absolute storage, source,
reaction, prescribed and convective rates plus the rounding floor of the sum, 4 eps times the
component's sum of |M| |rate| + |K| |centered T| + |load| (with the convective and radiative terms;
[steady 3D heat](thermal3d.md)), else the step raises. The floor counts at most 1e-6 of those rates; an imbalance
within 4 eps of the convection term's own summands (|H| |u|, |shifted B| and |G| of the component) is accepted
beyond that cap, as in [phase change](phase_change.md). A body cooled to its ambient has net rates of rounding
size while those summands stay at h A |T_start - T_a|. The rule adds an acceptance only at net rates below about
1e-9 of the summands, and an imbalance just above the earlier limit is still refused while heat flows. The step's
refinement keeps the candidate of the smallest score and, among equal scores, of the smallest free residual:
near the ambient a first solve with a uniform error (cond x eps x |T - T_start|) and its refinement can both
score 1, and the first solve was kept. With both, bodies of steel, aluminium, copper (5 mm to 50 um), silicon
and a casting (h L/k 1.3e-6 to 0.17) cooled for 60 to 200 time constants run through; before, they were refused
after some 30 to 50 time constants. Other bodies, meshes and step counts are not covered by these cases. What the
rule lets pass unseen: a lost heat within 4 eps of the convective summands, which are about 2 h A |T_start - T_a|,
so at most about 8 eps |T_start - T_a| of body temperature per step (9e-14 K for a body started 50 K above its
ambient). A larger loss is refused as before.
Positive reaction injects heat. H is the linear constant-capacity sensible
content with a chosen zero at0K, not a universal absolute enthalpy model.
V is a quadratic functional, **not stored heat**. For homogeneous zero
Dirichlet or fully insulated unforced evolution, the BE quadratic identity
implies non-growing V. With sources or nonzero/moving boundary temperatures,
do not assert monotonic H/V or a maximum principle. Recovered cell flux is not
H(div)-conforming: its direct boundary normal integral is generally different
from a finite-mesh weak thermostat reaction and must be reported separately.

See the [validation guide](transient_heat_validation.md) for the fixed
gates, independent algebra/reference boundaries and reproduction.

## Axisymmetric transient heat

`coordinate_system="axisymmetric"` solves the same backward-Euler system on a
body of revolution: the mesh coordinates are (r, z) in metres with r ≥ 0 and
every integral carries the measure `2πr` of [axisymmetric steady
heat](thermal_axisymmetric.md) (`core.measure.ScalarMeasure`). The stiffness
carries the exact cell factor `2π r_centroid` of its constant integrand, the
consistent mass is the **exact cubic moment of the linear radius**,
`∫ c N_i N_j 2πr = 2π|T| c Σ_m r_m ∫ N_i N_j N_m` (`core.kernels.p1_mass_axisymmetric`,
no quadrature; `∫ N_i N_j N_m = |T| a!b!c!/60` for the vertex multiplicities),
the source and the flux and convection samples are weighted at the existing
Gauss points, and the element flux stays `(q_r, q_z)` in W/m². Nodal rates
(generated, reaction, residual and storage rates, the boundary rates) are
then **W over the full revolution**, the stored heat is J and the energy
functional J K: the solve returns an `AxisymmetricTransientHeatResult` whose rate
and heat fields carry the plain registry names (`generated_heat_rate`,
`reaction_heat_rate`, `residual_heat_rate`, `heat_storage_rate`, `stored_heat`,
`thermal_energy_functional`, `outward_prescribed_heat_rate`,
`outward_convective_heat_rate`), `.units` gives W, J and J K, and asking it for a
`_per_depth` name raises an `AttributeError` that says why (the
[simcase region adapter](../simcase/thermal_regions2d.md#axisymmetric-documents)
reads them by these names). The axis rules of the steady page apply: Dirichlet data on
nodes lying only on the axis, and a nonzero flux or h on an axis edge, are
refused (the boundary refusal is chained to the time index at which the
offending value is first sampled: index 0 for static data, later for a
callback that becomes nonzero on the axis); the axis itself needs no condition. The default is bit for bit
the Cartesian solve. JAX and PyTorch inputs are supported as in the Cartesian
case; the measure is static geometry.

Checks G7-1 to G7-4 (`tests/galerkin/test_transient_heat_axisymmetric.py`,
pre-registered in the HQ work record on 2026-11-08 and measured the same day
on Linux, Python 3.12, pinned environment): a uniform cylinder (R 3 mm) cooling
from 350 K with its surface held at 293.15 K against the Bessel series, radial
subdivisions 8/16/32 with the step count scaled as the square of the
subdivision, nodal maximum-norm error relative to the initial drop: order ≥ 0.9
on each interval and ≤ 2e-2 at the finest (observed 1.4e-2, 2.7e-3, 8.6e-4);
every step balances `storage = source + reaction − prescribed − convective`
within 1e-10 of the summed rates, with and without flux and convection, and a
prescribed end-face flux integrates to `g πR²`; a uniform insulated cylinder
starts at `H = c T0 πR²L` within 1e-12 and warms by `Q/c` per second within
1e-10 K; geometrically growing steps reach the axisymmetric steady solve with
source, Dirichlet, convection and flux within 1e-8 of its rise (rates within
1e-6); the Cartesian default equals the explicit `"cartesian"` call array for
array; the weighted mass kernel equals a 36-point quadrature to 1e-13; the
capacity and source derivatives of the heat content on JAX and PyTorch equal
`T0 πR²L` and `t πR²L` (run where those libraries are installed).

## Separate headless document adapter

Rectangular `thermal.transient2d` JSON/API/CLI and saved histories are provided by a separate simcase adapter. Its [input, result and save contract](../simcase/thermal_transient2d.md) is in the simcase documentation. This engine function's arbitrary callbacks/mesh support are not the serialized document scope. Documents use uniform/affine initial fields and side-constant/requested-time samples while retaining initial agreement, no projection and finite K/no clamp. The document adapter exposes constant outward flux and convection sides only; the engine's time-dependent boundary callbacks are not part of the document scope. No Studio, restart or automatic coupling is added. Engine acceptance is distinct from headless source/installed/save/CI acceptance.

## Bounded spatial-residual refinement

The initial component state offset remains fixed for the entire solve. Only
stiffness and gradient evaluation subtract each component's current representative
value. This does not redefine temperature, its history or the mass derivative.
For component constants E, K E=0 in exact arithmetic, so the original
backward-Euler equation and both old/new boundary mass terms are preserved.
A rounded assembled K need not satisfy K E=0 bit-for-bit; this is not a claim
that the rounded pencil is unchanged.

Each step with free degrees of freedom retains its original matrix and LU, evaluates six physical residuals
and performs five free-DOF corrections using that same LU. Prescribed-node
corrections are zero. The best physical-residual iterate is selected before the
original free-residual and component-balance guards, with unchanged tolerances.
This is not an analytic mean replacement, projection or new acceptance gate.
A failed final guard still raises. The bounded loop adds up to five triangular
solves and additional matrix-vector evaluations per step, without an additional
factorization; it guarantees neither convergence nor performance.

Producer tests in `test_transient_heat_tiny_domain.py` and
`test_transient_heat_general_state.py` cover tiny uniform/ramp controls and
nonuniform, moving-boundary, all-fixed and disconnected/reordered states with
independent dense consistent-mass reconstruction. All fixed numerical gates
of the validation guide still apply.

## Strong convection on coarse meshes

On coarse meshes near an edge where the surface temperature jumps, the heat through a convective or radiating face is
the larger error: +8.6 % at h dx/k = 1 and above +100 % at 50 in every engine measured, with or without a
temperature out of bounds. This solve issues `galerkin.TemperatureBoundWarning` after the solve and records
`temperature_bounds` on its result; no number changes. The measured table, the advice (h dx/k of about 1 or less
near an edge where the surface temperature jumps), the causes and the limits are in
[Steady 2D boundary heat flux and convection](thermal_flux_robin.md).
