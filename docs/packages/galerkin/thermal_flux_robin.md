# Steady 2D boundary heat flux and convection

[한국어](../../locales/ko/pages/packages/galerkin/thermal_flux_robin.md)

Import `galerkin.thermal.solve_steady_heat` explicitly. The homogeneous,
isotropic constant-conductivity P1 triangular model solves
`-div(k grad T)=Q` in SI coordinates with unit out-of-plane depth.
The independent references are in `refsol.thermal_boundary`.

## API and units

```python
from galerkin.mesh import rectangle_mesh
from galerkin.thermal import solve_steady_heat

mesh = rectangle_mesh(0.1, 0.02, 20, 4)
prescribed_node_temperatures = {int(n): 350.0 for n in mesh.boundary["left"]}
result = solve_steady_heat(
    mesh, thermal_conductivity=2.5, prescribed_temperature=prescribed_node_temperatures,
    heat_source_density=5.0,
    inward_heat_flux={"right": -0.7},
    convection={"right": (10.0, 300.0)},
)
```

The two optional keywords default to `None`. The prescribed flux is given
**inward** (positive enters the body, the sign convention of the galerkin step);
the solver negates it once, exactly, into the outward g_out = 0.0 - q_in of the
equations below (a callback's result likewise). Every unselected natural
edge remains insulated. The above right boundary is intentionally additive:

`q.n = g_out + h*(T-T_amb)`, with `q=-k grad T` and `g_out = -q_in`.

| Input | Contract |
| --- | --- |
| inward_heat_flux | Mapping exterior edge tag to q_in in W/m²; positive injects heat |
| convection | Mapping tag to pair (h, T_amb), h in W/(m² K), ambient K |
| Boundary scalar | Finite real scalar, not bool/complex; h>=0 |
| Boundary callback | `(points_m, outward_normals)->values`, both arguments `(Q,2)`, result exactly `(Q,)`; finite real values, no scalar/column/vector broadcasting |

All three boundary quantities may be callbacks. The outward normals have unit
length and are computed from the actual incident triangle, independently of tag
orientation; on a hole they point into the hole. Callback batches are quadrature
points, not nodes; callbacks must not mutate the mesh and should be deterministic.
Negative q_in (positive g_out) removes heat. Negative convection when T<T_amb is
ambient heating. h=0 is allowed but does not anchor absolute temperature;
provided ambient values are still validated. h<0 or any nonfinite data rejects.

Dirichlet and ambient retain the low-level finite-real mathematical Kelvin
policy: no conversion or clamping, including no ambient-only positivity rule.
Negative absolute K is outside physical validity claims. Separate document or
thermoelastic interfaces may enforce stricter physical ranges.

## Boundary validation and uniqueness

Only nonempty selected `mesh.boundary_edges` tags are accepted. Each selected
integer node pair must be an actual edge with exactly one incident triangle.
Unknown/empty tags, malformed shapes/types/indices, zero-length, orphan,
interior and nonmanifold edges reject. Canonical node-pair identity catches
reversed duplicates, both within and across tags of the same condition kind.
Each of these refusals names the selected tag, as in `(convection tag 'seam')`,
and a duplicate also names the tag that already holds the edge; so does the
axisymmetric refusal of a nonzero flux or heat transfer coefficient on the
symmetry axis.
One flux and one convection condition may share an edge and are additive.
A declared natural-condition edge with **both** endpoints Dirichlet rejects,
even for zero-valued data. A single fixed endpoint at a mixed corner is valid;
its shape-function load is not discarded or renormalized.

Each connected component requires Dirichlet data or positive discrete integrated
Robin support. h=0 is not an anchor. Pure Neumann compatibility (source equals
prescribed outward rate) does not remove the constant nullspace: compatible and
incompatible unanchored components both reject. There is no hidden pin, gauge,
pseudoinverse or unit-dependent h cutoff. A sampled positive h is discrete
evidence, not a guarantee about unsampled callback behavior. Very small h can
be ill-conditioned. A nodal Dirichlet anchor fixes the discrete system; an
isolated point constraint alone is not a continuum positive-measure claim.

`Mesh` casts connectivity on construction. The solver validates actual arrays
at call time, not the provenance of already-truncated indices. Geometry retains
the conforming/nonoverlap requirements in [the original guide](thermal_steady2d.md).

## Weak signs, results and heat balance

For P1 scalar shape functions,

```text
K_ij = integral_Omega k grad(N_i).grad(N_j) dA
H_ij = integral_Gamma h N_i N_j ds
fQ_i = integral_Omega Q N_i dA
G_i  = integral_Gamma g_out N_i ds
B_i  = integral_Gamma h T_amb N_i ds
A = K+H; system_rhs = fQ+B-G
r = A*T-system_rhs
reaction = r at fixed nodes, zero at free nodes
C = H*T-B
sum(fQ+reaction) = sum(G+C)   (also separately on every component)
```

| Result field (`PlanarSteadyHeatResult`) | Shape | Meaning/unit |
| --- | --- | --- |
| temperature | `(N,)` | Nodal T, K |
| heat_flux | `(M,2)` | Elementwise -k grad T, W/m² |
| generated_heat_rate_per_depth | `(N,)` | Original volumetric fQ, W/m |
| reaction_heat_rate_per_depth | `(N,)` | Fixed-node heat injection, W/m |
| residual_heat_rate_per_depth | `(N,)` | All rows of r, W/m |
| outward_prescribed_heat_rate_per_depth | `(N,)` | G, W/m |
| ambient_convective_heat_rate_per_depth | `(N,)` | B, W/m |
| outward_convective_heat_rate_per_depth | `(N,)` | C, W/m |
| applied_heat_rate_per_depth | `(N,)` | fQ+B-G, W/m |

The thermostat's outward rate is **minus reaction**. Total outward rate is
G+C-reaction. Nodal integrated quantities are W/m of depth, not W; explicitly
multiply by a physical depth in metres outside this API to obtain W (the
`_per_depth` names say so; `.units` gives W/m). The generated heat rate never
silently becomes a combined boundary/system load. Direct five-positional-argument
`PlanarSteadyHeatResult` construction remains possible: the four appended fields
default to `None`; actual solve results populate all nine arrays.

Four-point line Gauss integrates the consistent boundary matrix and the product
h*T_amb. For constant h on length ell, `H=h*ell/6*[[2,1],[1,2]]`.
The matrix is not lumped, and ambient load is not product-of-means quadrature.
Highly oscillatory/discontinuous callbacks require a separate quadrature and
resolution study. Volumetric callbacks retain the original 6x6 Duffy rule.

For stability use T=offset+increment per component. K annihilates the constant
but H does not: the shifted ambient load integrates **h*(T_amb-offset)**.
Convection/residual/flux are evaluated before restoring the large absolute
Kelvin offset. Joint shifts of Dirichlet and ambient preserve flux, but shifting
T at fixed ambient is not a null mode. Absolute reported RHS/ambient fields
may have larger cancellation than the internally shifted solve.

The infinity-norm free residual must be <=1e-10 of
`max(norm(abs(A)@abs(increment)+abs(shifted_rhs), inf), tiny)`.
Each component's heat imbalance must be <=1e-10 of the sum of absolute
volumetric/reaction/prescribed/convective rates (or tiny) plus 4 eps times the component's sum of the
nodal residual scales `abs(K+H)*abs(increment)+abs(shifted_rhs)`, the rounding floor of the sum
([steady 2D heat](thermal_steady2d.md)). Nonfinite assembly,
solution or quality failure raises `ValueError`. These checks do not estimate
FEM discretization error. Element gradients are not an H(div) flux recovery;
raw pointwise boundary gradients need not equal the weak Robin trace exactly.

The stationary functional is
`0.5 integral k|grad T|² + 0.5 integral h(T-T_amb)² - integral QT + integral g_out T`.
Its unit is W K/m; it is not stored thermal energy. Work identities use admissible
test functions vanishing on prescribed nodes.

## Independent validation and reproduction

From the repository root, with existing dependencies and packages installed:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python examples/galerkin/thermal_flux_robin.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -c pyproject.toml -q -s \
 tests/galerkin/test_thermal_boundary.py \
 tests/galerkin/test_thermal_boundary_convergence.py \
 tests/refsol/test_thermal_boundary_reference.py
```

The example compares a constant-Q slab directly to an independent polynomial:
`T=a+b*x-Q*x²/(2*k)`, outward endpoints k*b and Q*L-k*b. References cover
left Dirichlet/right flux or Robin and both ends Robin (including one h=0).
They import no FEM engine, assembly or solver. Direct differentiation and
endpoint equations check source and boundary signs independently.

Frozen gates retain all original Dirichlet tests and add:

- Linear patch temperature/flux, side rates and normalized residual/balance
  <=1e-10; positive-temperature cooling and ambient heating.
- Constant-Q slabs (flux/mixed/Robin-only) and sine MMS (all-Robin/mixed),
  n8/16/32/64: last two temperature L2 orders >=1.8 and flux orders >=0.9.
  Independent interior 8/10-point Duffy and boundary 8/10-point norm integrals
  differ by <1% of measured error. For nonzero quadratic boundary flux traces,
  convergence and finest relative error <=2%; integrated convection can already
  be exact to roundoff and is checked independently at 1e-10 instead of assigning
  a convergence order to numerical noise.
- Sine MMS differentiates T=300+sin(pi*x)sin(pi*y) directly. Side-normal oracle
  is explicit rectangle geometry. Ambient is T-(q.n-g)/h; no production normal
  helper constructs the expected values.
- SI length s=1e-3/1/1e3 and coefficient c=.1/1/10: k'=c*k,
  Q'=c*Q/s², g'=c*g/s, h'=c*h/s. T unchanged, flux c/s, unit-depth rates c;
  normalized agreement <=1e-9. Joint Kelvin offset 1e8 and h0 invariance.
- Independent consistent affine line moments and actual runtime mutations:
  wrong prescribed sign, negative H, omitted ambient/offset correction,
  lumped mass, separated product averaging and reversed normal must fail.
- Invalid values/shapes/topology/overlaps, holes, disconnected components and
  pure Neumann compatibility versus uniqueness. No gate reduction is intended.

The same `inward_heat_flux`/`convection` inputs, signs and edge validation are
available, time-independent and sampled once, in
[`solve_transient_heat`](transient_heat.md); its H, G and B enter M/dt+K+H and
the per-step heat balance. No radiation, variable/anisotropic k,
temperature-dependent h, 3D, new coupling workflow, simcase/Studio or export
integration is added here.
Existing NumPy/SciPy only; no new runtime dependency or third-party solver source.
Documents and examples are not shipped in the distributions.

## Strong convection on coarse meshes

On coarse meshes near an edge where the surface temperature jumps, the heat through a convective or radiating face is
the larger error: +8.6 % at h dx/k = 1 and above +100 % at 50 in every engine measured, with or without a
temperature out of bounds.

**What was measured.** A square (cube) of side 0.1 m with k = 1 W/(m K) and 4 cells a side. x0 is held at 400 K and
the top (y1) convects to 300 K with h = c k / dx; the other sides are insulated and there is no source. The heat is
each engine's own reported convective heat, compared with an exact series solution (the 3D box has the 2D solution).
The axisymmetric rows are compared with the same engine at 64 cells.

| Engine | below ambient (K) at c = 1 / 5 / 50 | heat error at c = 1 / 5 / 50 |
|---|---|---|
| 2D P1 steady (and transient, at its end) | 0 / 0 / 22.3 | +8.6 % / +39.8 % / +339 % |
| 2D P2 steady | 0 / 0 / 0 | +1.6 % / +11.1 % / +124 % |
| 2D P1 axisymmetric | 0 / 0.18 / 22.9 | +9.3 % / +44.4 % / +320 % |
| 2D P2 axisymmetric | 0 / 0 / 0 | +1.8 % / +12.9 % / +132 % |
| 3D P1 steady (and transient, at its end) | 0 / 0.91 / 36.2 | +8.6 % / +39.6 % / +336 % |
| 3D P2 steady | 0 / 0 / 0 | +1.5 % / +10.9 % / +122 % |
| 3D 8-node hexahedra | 0 / 1.75 / 23.4 | +6.0 % / +34.0 % / +332 % |
| 3D 27-node hexahedra | 0 / 0 / 9.7 | +0.8 % / +7.9 % / +118 % |
| 2D and 3D P1 radiation (held 2400 K, ambient 2300 K, c = 4 eps sigma T^3 dx/k) | 0 / 0 / 22.7 (2D); 0 / 0.15 / 36.8 (3D) | not measured |

Two faults appear. The consistent face mass h A/12 (1 + delta_ij) outweighs conduction when h dx/k is large, so a face
node beside a held edge goes past the ambient temperature; the overshoot depends on c alone and ends near c = 3 (3D)
and 5 (2D). The larger fault is the heat: the boundary layer of thickness k/h beside the held edge is not resolved,
and the error falls slowly with refinement (observed order 1.69, 1.55 and 1.28 at h L/k = 4, 20 and 200). A lumped
face mass removes the overshoot but doubles the heat error, so it is not used.

**Advice.** Near an edge where the surface temperature jumps (a held side, the end of a convective face), use h dx/k
of about 1 or less along the face. Above that, the heat through the face can be wrong by a multiple, even where no
temperature leaves its bounds. On P2 and 27-node elements the heat through the face can be wrong by a factor of two
or more with every temperature inside its bounds.

**The warning.** After the solve, `solve_steady_heat` (P1 and P2, cartesian and axisymmetric), `solve_transient_heat`,
`solve_steady_heat_3d` (P1 and P2), `solve_transient_heat_3d` and `solve_steady_heat_hex_3d` read their solution and
issue `galerkin.TemperatureBoundWarning`; no number changes. Its text says first what happened in this solve, then the
causes and the advice, and ends with the finding above.

- **Bounds (kind "bounds").** With constant prescribed and ambient temperatures and a constant or regional
  conductivity, the solved temperatures are judged against the prescribed, ambient and (transient) start
  temperatures at every stored time, on the side that holds: both sides without a heat source or an inward flux, the
  lower side (no temperature below the coldest given one) where heat is only added, the upper side where it is only
  removed. An excursion beyond tau = max(1e-6 (hi - lo), 1e-9 max(|lo|, |hi|)) is kept in the record; the warning
  speaks for one above 1e-4 of the range, the given one (hi - lo) or the solved one where that is larger (a single
  given temperature has no range of its own); the level was set after a user review. The check judges extreme temperatures only, not the total heat.
  Where heat is both added and removed no bound holds: the record then notes that the solve may overshoot where the
  convection or radiation cause applies, and nothing is warned. Inputs at the ends of a double (temperatures or cell
  numbers past the square root of the largest double) are not judged.
- **Causes** named in the text, in the words of the 3D phase-change solve's bound warning: `"obtuse"` (a positive
  off-diagonal entry of the P1 stiffness of the elements' corner nodes), `"convection"` (h dx/k > 1, dx the face's
  longest edge), `"radiation"` (4 eps sigma T^3 dx/k > 1 at the face's highest temperature) and `"consistent mass"`
  (every transient solve here uses the consistent mass matrix).
- **Heat (kind "heat").** On P1 faces (2D, axisymmetric, 3D) the bending of the surface temperature,
  E = sum h |A| d J / 12 over sum h integral |T - T_a| dA, J the largest jump of the surface gradient to a
  neighbouring boundary element whose normal is within 30 degrees, warns above 0.0243 (fixed on 61 calibration runs
  before any held-out case), naming the face element to refine from. On 26 held-out cases it warned on all 17
  above 5 % heat error, on none of the 3 below 1 % and on 4 of the 6 between; their reference heats are Richardson
  extrapolations of the same engine at 2N and 4N, not independent solutions. A face whose mean |T - T_a| over its nodes is within tau
  carries no heat to judge: its E is recorded as None, with the reason. A transient is judged at its last time
  only, so a body whose heat was wrong early and which ends near its ambient gives no heat warning.
- **The record.** The result's `temperature_bounds` (on the galerkin result; simcase's `summary.json` does not carry it)
  holds the bounds, the extremes and where they occur, the causes,
  the excess, the largest h dx/k of each convective (radiating) tag with its sentence, whether or not anything warns,
  and E per convective tag. The obtuse cause is computed only when a bound warning is due (`obtuse_checked`); when
  `obtuse_checked` is False, an empty cause list does not mean that the mesh has no obtuse angle.
  The sentence says the cell number is about 1 or less where it is, and warns only above 1.
- **On shipped content.** Run over the `examples/` documents and scripts with convection, the heat warning gave 2
  warnings, both on the coarse levels of the NAFEMS T4 benchmark (5.7 % and 2.3 % change on refinement), and no false
  alarm: a small set.
- **In simcase documents** the warning is `W-HEAT-BOUNDS`, left out where simcase's own check warned about the same
  finding: `W-CONVECTION-CORNER` on that tag, `W-TRANSIENT-OVERSHOOT` on a transient document. Where they disagree on
  the stored cases, the heat warning was right on all 4 judged held-out cases and the corner check on none, so a
  silent corner check does not stand in for it.
  `W-TRANSIENT-OVERSHOOT` speaks above 1 % of the run's span, this warning above 1e-4: on a transient document with
  a smaller excursion the reader gets `W-HEAT-BOUNDS` alone, by intent (in a transient a dip far below 1 % goes with
  nodal errors of 5 to 6 % in the early steps).

**Limits.** The check is not applied (`applied` False, with the reason) with motion, natural convection, enclosure
radiation, thermal contact, a conductivity model, callbacks or JAX/PyTorch values. E is not defined on P2 or
hexahedral faces. The P2 bound check reads the vertex temperatures.
