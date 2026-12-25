# 3D variably saturated flow (Richards equation)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/richards3d.md)

`galerkin.richards3d` solves water flow through a variably saturated soil on a 3D mesh of linear tetrahedra, in SI
units, with totals (m³/s, m³) instead of the per-depth values of the 2D engine:

```text
dW(h)/dt + div q = 0,      q = -K(h) (grad h - g_hat),      W(h) = theta(h) + S_s max(h, 0),      g_hat in R^3
```

It is the equation, the soils and the rules of the 2D engine [`galerkin.richards`](richards.md) on a
`galerkin.Mesh3D`. Read that page for the soil laws, the air-entry form, the stopping rule, the step halving and
the seepage switching: they are the same, and so are their constants. This page gives what changes in 3D and the
validation of the 3D engine.

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.richards3d import ExponentialGardner, solve_steady_richards_3d

mesh = box_mesh(0.5, 0.5, 2.0, 2, 2, 8)                       # tags x0, x1, y0, y1, z0, z1
soil = ExponentialGardner(residual_water_content=0.06, saturated_water_content=0.40, gardner_alpha=1.0,
                          saturated_hydraulic_conductivity=1e-5)
r = solve_steady_richards_3d(mesh, soil=soil, gravity_direction=(0.0, 0.0, -1.0),
                             inward_volumetric_flux={"z1": 0.5e-5}, free_drainage=("z0",))
print(np.ptp(r.pressure_head), r.outward_flow_rate["z0"])     # uniform h = ln 0.5; 1.25e-6 m^3/s out
```

## API

```python
from galerkin.richards3d import (ExponentialGardner, VanGenuchtenMualem, RichardsConvergenceError, Richards3DResult,
                                 SteadyRichards3DResult, solve_richards_3d, solve_steady_richards_3d)
r = solve_richards_3d(mesh, *, soil, gravity_direction, time, initial_pressure_head, prescribed_pressure_head=None,
                      inward_volumetric_flux=None, free_drainage=(), seepage_face=(), specific_storage=None,
                      mass="lumped", nonlinear_solver="newton", head_tolerance=None, residual_tolerance=1e-10,
                      iteration_limit=100, step_halvings=8, seepage_passes=20, element_order=None,
                      time_integration=None, atmospheric_boundary=None, water_level_elevation=None)
```

- `mesh`: a `galerkin.Mesh3D` of linear tetrahedra in metres with `tagged_faces` (`box_mesh`, `from_mesher`,
  `read_msh`). Tags are its face tags; untagged exterior faces carry no flow. Soil tables match
  `mesh.region_names` exactly.
- `gravity_direction`: `(3,)`, unit to 1e-12, or `(0, 0, 0)`. Callbacks receive `(Q, 3)` points and outward unit
  normals, in the forms of the 2D engine.
- `solve_steady_richards_3d` takes the boundary arguments, `initial_pressure_head` (the guess), `head_tolerance`,
  `residual_tolerance`, `iteration_limit`, `continuation_steps=4`, `seepage_passes`, `element_order` and the two
  deferred keywords.
- **The soil classes and `RichardsConvergenceError` are the 2D module's own objects**, re-exported: one soil serves
  both engines and one `except` catches both engines' convergence refusals.
- **Not offered yet:** `atmospheric_boundary` and `water_level_elevation` exist and are refused by name unless
  `None`, so that 2D code ported to 3D fails with the reason. They have their own registration, after this engine.
  Hold a pool with `prescribed_pressure_head` (`h = z_w − z`) beside a `seepage_face`.
- Iterations, the linear solver (`scipy.sparse.linalg.splu`) and the nonlinear iteration are those of the 2D
  engine: its code, handed over as `galerkin.richards.ENGINE_INTERNALS` (not an API), runs on this module's
  tetrahedral assembly.

| Field | Meaning |
|---|---|
| `time`, `pressure_head`, `water_content`, `saturation` | as 2D; `(S+1, N)`; an interface node's theta is the volume-weighted mean over its soils |
| `darcy_flux` | `(S+1, T, 3)` m/s at the tetrahedron centroids |
| `outward_flow_rate` | `{tag: (S+1,)}` m³/s (2D: `outward_flow_rate_per_depth`, m²/s) |
| `cumulative_inflow`, `stored_water` | `{tag: (S+1,)}` m³ and `(S+1,)` m³ |
| `mass_balance_residual`, `mass_balance_step_residual` | as 2D, with the same scale and floor |
| `iterations`, `substeps`, `seepage_passes`, `seepage_active`, `seepage_nodes` | as 2D |
| `max_flux_tag_head`, `infiltration_head`, `front_resolution`, `front_conductivity_ratio`, `warnings` | as 2D (faces facing up: `n · (−ĝ) > 0`; the ratio over four nodes) |

`SteadyRichards3DResult` is the steady counterpart, with `balance_residual` and `iterations`. Results have
`BASIS = "3d"`: asking for a `*_per_depth` name raises `AttributeError` naming the total field and its unit.
Above `LARGE_MESH_NODES` = 4e4 nodes `warnings` adds a sentence on the cost: each Newton iteration factors the
Jacobian by a direct LU, about 8.5 s at 35937 nodes on one thread (the registration's cost table), growing faster
than the node count. No iterative solver is offered.

## Refusals

The refusals of the 2D engine, adapted to faces (a steady body without a level-setting condition among them), plus:

- a mesh that is not a `Mesh3D` (a 2D `Mesh` is told to use `galerkin.richards`; a `QuadraticMesh3D` is refused as
  P2); a mesh with a node in no tetrahedron, or a tetrahedron of zero volume;
- `gravity_direction` not of shape `(3,)`, not unit and not zero;
- a tag that is not in `mesh.tagged_faces`, or a face of a tag that is not exterior;
- two tags holding one face under flux, drainage or seepage data (possible only on a mesh built without
  `Mesh3D.check`), a flux tag on a face of a prescribed head, a free-drainage face with `ĝ·n < −1e-12`;
- `atmospheric_boundary` or `water_level_elevation` not `None`; `element_order=2`, any `time_integration`;
- where only free drainage sets the level, more inflow than the drains let out by gravity, `Σ K_s (ĝ·n) A` over
  the drainage faces with the soil of each face's tetrahedron (`RichardsConvergenceError`, `no steady state exists:
  more water enters …`): the 2D rule as amended after its review (`b6468d3609`, E1), with areas for lengths. Where
  Newton fails from the unit-gradient start, `h = 0` is tried once, and the refusal names both starts (E2).

A step that fails after its halvings raises `RichardsConvergenceError` naming the time, with the 2D hints (Picard
names Newton; a steep van Genuchten soil names `air_entry_head`; a closed body says how full it is).

## Numerics (what changes from 2D)

- **Storage.** Lumped: `m_i W_i` is the sum over the tetrahedra at node `i` of `vol/4` times that tetrahedron's own
  soil at `h_i`. `mass="consistent"`: `vol (1 + δ_ab)/20`, as `assemble_mass_3d`.
- **Conductivity.** `K_T` is the mean of the tetrahedron's four nodal `K`, with its soil; the flux term is
  `K_T vol_T ∇λ_i · (∇h − ĝ)` with constant gradients. Newton's Jacobian adds `e_i dK_j/4`.
- **Inward flux.** On each face a symmetric 7-point triangle rule exact for degree 5 (Dunavant). In time the step
  mean, as 2D (exact through `integral`, else 3-point Gauss–Legendre).
- **Free drainage.** Outflow `K(h) ĝ·n` with the nodal `K` interpolant: `area/12 (2K_i + K_j + K_k)` per face and
  node, with its Jacobian, in both solvers.
- **Prescribed heads and seepage.** At the nodes of the tag's faces, as 2D; a held row's rate is minus its
  residual, shared equally among the tags that prescribe the node.
- **Stopping rule, floor, halving, seepage switching, continuation, the free-drainage default guess:** the 2D
  engine's, with `A` summed over tetrahedra and the same constants. They are the 2D module's code.
- **The near-saturation step** (registered, see [below](#the-near-saturation-step)): the 2D engine's map of Newton's
  step, by its rule on the tetrahedra. In a van Genuchten-Mualem soil with `n < 2` and no air entry, a steady solve
  takes it first and then the step in `h`, from each start. A time step takes it only where it has failed in `h` at
  the last halving, so a run that completed before is unchanged bit for bit. A run that would be refused halves its
  failing step to the last depth first, and `iterations` counts the attempt that converged. After a rescue, later
  step attempts take the map first, as 2D ([after a rescue](richards.md#after-a-rescue-the-map-first); gate RS4).
- **Monotonicity.** On `box_mesh` (Kuhn) meshes the stiffness is a 7-point M-matrix for any spacings. With lumped
  storage the 2D argument holds for the interior and storage terms; the free-drainage face term puts a neighbour's
  `K` into a row with a positive derivative and is outside the argument (gate MON2).

## Validation

Registered before any engine code (the study `openphysics-galerkin-richards3d`, with amendment 1 from its review
and one addition of the reviewer for MON2). Tests: `tests/galerkin/test_richards3d.py`,
`test_richards3d_references.py` (REF) and `test_richards3d_injections.py` (the fault injections), together 31 to 65 s on
one thread as the machine is loaded, so PH is marked `slow` too (section 9's order is SP1, N1, PH; N1 shares its column with SY, ROT and M1 and stays); `test_richards3d_convergence.py` (`slow`, 702 s: PHs 230 s, TRSs 216 s, SP3s 144 + 8 s, TRTs 79 s, SP1
16 s, the 2 × 2 column 8 s). The references are in
`tests/galerkin/richards3d_references.py` (the Tracy-type 3D series and Philip's point source, derived in the
study and checked by REF) and the 2D suite's `richards_references.py`. `box_mesh` uniform, `ĝ = (0, 0, −1)`,
Newton, lumped mass unless stated; a column is one cubic cell across, a layer `box_mesh(a, a/n, L, n, 1, n)`
against `rectangle_mesh(a, L, n, n)`. L2 is the trapezoid-weighted nodal RMS on the grid. Iteration counts are
reported, not gated.

| Gate | Check | Bound | Measured | Verdict |
|---|---|---|---|---|
| EX1 | closed 1 m box 4³, 24 × 1 h from `h = −0.5 + ĝ·x`: Celia, clay `n` 1.09 with `h_s` −0.02 m, two regions; `ĝ` vertical and tilted; Newton and Picard | 1 substep; `max |h − h0|` ≤ 1e-12 m | 1 substep everywhere; ≤ 1.1e-16 m (12 runs) | met |
| EX2 | unit gradient, 0.5 × 0.5 × 2 m at 2 × 2 × 8, 0.5 Ks on `z1`, free drainage on `z0`; the run from −1 m decides | ≤ 1e-10 m; outflow/inflow − 1 ≤ 1e-12 | 2.0e-15 m; 8.9e-16 (default guess the same) | met |
| EX2T | EX2 from −2 m, dt 0.2 units, 600 steps | ≤ 1e-6 m; ≤ 1e-6 | 5.1e-15 m; 4.1e-15 | met |
| EX2R | EX2 with `ĝ` 30° in x–z, flux on `z1`, `x0`, drainage on `z0`, `x1` | ≤ 1e-10 m | 1.8e-15 m (`K/Ks − 0.5` 8.3e-16) | met |
| EX3 | water table, 1 m box 4 × 4 × 8, Celia, `h = 0` on `z0`, from −0.5 m | `max |h + z|` ≤ 1e-10 m | 4.4e-16 m | met |
| FX | (a) a degree-5 flux on the top of a box with moved nodes; (b) a degree-5 flux in t, 10 steps | (a) ≤ 1e-13; (b) ≤ 1e-12 relative | 1.8e-15; 1.8e-15 | met |
| SAT1 | saturated unit box 8³, two regions, y-varying head on `x0`, against `solve_steady_heat_3d` | ≤ 1e-10 of the span; rates ≤ 1e-10 | 2.0e-15; 8.5e-15 | met |
| SAT2 | SAT1 transient, `S_s` 1e-4, consistent mass, 10 × 100 s, against `solve_transient_heat_3d` | ≤ 1e-10; rates ≤ 1e-10 | 2.0e-15; 1.0e-14 | met |
| PD | `*_per_depth` names | `AttributeError` naming `outward_flow_rate`, m³/s | as registered | met |
| TRS | Tracy-type steady 3D, n = 8, 16 | L2(16) ≤ 6e-3; max ≤ 1.9e-2 m; orders L2 ≥ 1.7, max ≥ 1.5; `z1` inflow ≤ 2.5e-3 relative at 16, order ≥ 1.7 | 1.99e-3, 6.32e-3 m; 1.86, 1.86; 1.02e-3, 1.87 | met |
| TRSj | TRS with every interior node moved by its own draw of up to 0.2 cell (see below) | L2 order (8 → 16) ≥ 1.5 | L2 7.86e-3, 2.35e-3 m, max 3.33e-2, 1.17e-2 m; order 1.74 (max 1.51) | met |
| TRSs | TRS at n = 32 (slow) | L2(32) ≤ 1.6e-3; orders L2 ≥ 1.85, max ≥ 1.6 | 5.12e-4 m; 1.96, 1.78 | met |
| TRT | Tracy transient, n = 8, dt τ/100 | L2 ≤ 4.8e-2 (0.2 τ), 2.7e-2 m (τ) | 1.41e-2, 1.05e-2 m | met |
| TRTt | dt τ/25, τ/50, τ/100; successive differences at τ | order ≥ 0.9 | 0.97 | met |
| TRTs | n = 12 and 16 (slow) | 12: ≤ 2.6e-2, 1.4e-2; 16: ≤ 1.85e-2, 9e-3 m; L2 at τ falls | 7.90e-3, 5.28e-3; 5.53e-3, 3.34e-3 m; falls | met |
| PH | Philip point source above the unit cube, n = 8, 16 (moved to slow, section 9) | L2(16) ≤ 3.2e-4, max ≤ 1.5e-3 m; orders ≥ 1.8, 1.7; inflow at 8 ≤ 1e-8 | 1.73e-4, 1.39e-3 m; 2.01, 1.87; 2.6e-9 | met |
| PHs | PH at n = 32 (slow) | orders L2 ≥ 1.9, max ≥ 1.8 | 4.32e-5, 3.62e-4 m; 2.00, 1.94 | met |
| REF | the 3D references | PDE residual ≤ 1e-8; boundary ≤ 1e-14; x-only = 2D `Tracy2D` ≤ 1e-14 | Tracy ≤ 1.5e-10, Philip 2.9e-10; met; met | met |
| EQS | saturated layer n = 8 against the 2D engine | ≤ 1e-10 of the span; rates = `dy` × 2D ≤ 1e-10 | 4.7e-16; 3.8e-15 | met |
| EQL | x-only Tracy on layers 8, 16, 32 against 2D; the order decides | ≤ 8.2e-2, 2.25e-2, 5.8e-3 m; order ≥ 1.5; L2(32) ≤ 1.6e-3 m | 2.43e-2, 9.51e-3, 2.99e-3 m; 1.67; 5.9e-4 m | met |
| EQT | x-only transient on the layer n = 16 against 2D | ≤ 8.5e-2 m; L2 ≤ 1.85e-2, 9e-3 m | 3.06e-2 m; 9.2e-3, 4.5e-3 m | met |
| CEL | Celia column (nz = 200, dt = 600 s) against the 2D strip | front within 0.1 cm of 50.3352 cm; inflow within 0.2 % of 4.09395 cm; ratio − 1 ≤ 1e-8 | 50.3351 cm; 4.09388 cm (−1.7e-5); −6.2e-13 | met |
| MON | the CEL run | within [−10, −0.75] m to 1e-9 m | min −10 − 7.1e-15 m | met |
| MON2 | 0.5 Ks onto the corner quarter of the top, free drainage, 4³ and 2³ | within [−2, 0] m to 1e-9 m | min −2 exactly; max −0.213, −0.169 m | met |
| N1 | SY nz = 25 to 1 unit, Picard against Newton | ≤ 1e-6 m; 1 substep | 2.1e-11 m; 1 substep | met |
| SY | Srivastava–Yeh column, nz = 25, 50 | nz = 50: 1.5e-2, 6e-3, 1.5e-3 m; orders ≥ 1.8 | 1.16e-2, 4.64e-3, 1.17e-3 m; 2.24, 2.01, 2.04 | met |
| LAY | two Gardner layers, nz = 20, 40, 80 | ≤ 1e-4 m at 80; order ≥ 1.9 | 6.63e-5 m; 2.00 | met |
| LAYW | stored water at nz = 80 | ≤ 1e-4 relative | 3.7e-5 | met |
| SP1 | lysimeter nz = 100 to 80 units (moved to slow, section 9) | (a)–(d) of 2D SP1, (d) ≤ 4e-4 m; first activation 8.88 ± 0.1 units; all four bottom nodes active | held (first active at 8.88 units, all four at the end); outflow/inflow − 1 = 8.4e-11; 2.13e-4 m | met |
| SPX | the dam as a layer 40 × 1 × 24 against 2D 40 × 24 | (a), (d); identity defect ≤ 8e-4; `|Q/(dy Q2D) − 1|` ≤ 1e-3 | held; 3.8e-4; −3.3e-5 | met |
| SP3 | a partial pool, 20 × 10 × 12 | (a), (d); defect ≤ 3.1e-3 (a miss of the value would be recorded; SP3s's order decides); BAL | held; 1.47e-3; Q 2.660e-6 m³/s, 11 active nodes, 0.919 of the full pool's Q | met |
| SP3s | 40 × 20 × 24, and α = 10, 20 at 20 × 10 × 12 (slow) | defect falls, order ≥ 1; (a), (d) | defect 1.47e-3 → 4.17e-4, order 1.82; held at all three (α = 10, 20: defects 1.56e-3, 2.31e-3) | met |
| M1, M2 | every transient gate run | ≤ 1e-9 | M1 ≤ 4.2e-13, M2 ≤ 6.2e-13 (SP1 and TRTs in the slow file: ≤ 1.1e-13); EX1 closed: M1 0 | met |
| BAL | every steady gate run | ≤ 1e-9 | ≤ 1.2e-14 on every run but EX3 | met |
| BAL (EX3) | the water table at rest | ≤ 1e-9 | **not decidable**: the one tag's rate is rounding (6.6e-21 m³/s, 7e-17 of `K_s` × area), so the ratio is that rounding over itself, ±1 | **not decidable** |
| ROT | TRS n = 8 and SY nz = 25 turned by Euler angles (30°, 20°, 45°) | ≤ 1e-9 of the span; rates ≤ 1e-9 | 8.9e-16, 4.1e-16; 2.7e-15, 1.5e-14 | met |
| G1 | CEL and TRS n = 8, twice in process and in a fresh process | bit-identical | identical | met |
| G2 | the refusals above, the air-entry hint, the Picard sentence | named errors and hints | all | met |
| NR | the 2D suite and simcase's Richards tests; hashes of every array of TR1 (n = 16), C1, SP2 (α = 5), AE7 | unchanged; identical | `richards.py`'s code unchanged (one namespace, `ENGINE_INTERNALS`, appended); the four hashes identical on the base before and after, at `043989b16d` and again at `b6468d3609` | met |

EX3's balance at rest is the one item not decided: a body that exchanges no water has no balance ratio (the 2D
page's RED records the same for M1 and M2). The water table itself meets EX3 at 4.4e-16 m. Next action: judge the
balance only where the rates are above the rounding of `K_s` × area (the review's suggestion; not registered yet).

**TRSj's draw.** Every interior node moves by its own 3-vector, uniform in ±0.2 of the cell size, drawn from
`numpy.random.default_rng(20261224)` at each n. "The same draw for every node at both n" in amendment 1 is read as
the same seed and rule (post hoc: a first reading, one vector for all nodes, sheared only the cells next to the faces
and gave order 1.82; it does not judge a mesh away from Kuhn).

**MON2's free parameters.** The registration names `α` = 4 1/m and 0.5 `K_s`; `θ` 0.06–0.40 and `K_s` = 1e-5 m/s
are EX2's. The reviewer's addition: the same case with the bottom closed, for the steps before water reaches the
bottom, reported only. With 1 h steps every bottom node rises by 0.69 m (4³) and 0.72 m (2³) in the first step, so
no step precedes it. Over the first step both runs stay within [−2, 0] (closed max −0.3742, −0.3776 m; drained
−0.3742, −0.3776 m); the closed box, which has no outlet, then fills (max +0.42 m by 48 h), and its lowest head
stays −2 m exactly at every step. Neither the body's gravity term nor the drainage face undershoots on this case.

**Moved for time.** The registration estimated 46 s for the default suite. Measured, it was 71 s with SP1 in it; SP1
(16.5 s) moved to the slow file as section 9 orders, and with it the reported 2 × 2 column beside CEL (8.6 s, no
gate). N1 and PH at n = 16 did not need to move.

**The 2 × 2 column** (amendment 1, reported, no gate): front 50.3351 cm, top inflow 4.09389 cm, M1
7.1e-14.

### The near-saturation step

Registered before the code, with one amendment (40 bodies on irregular tetrahedra, and the time to a refusal
reported). Before the change, the 3D engine stepped in `h` only, and the G2 columns of 2D stalled in 3D as well:
clay, clay loam, silt loam and loam on a 1 × 1 × 20 Kuhn column at 0.9 `K_s` were refused (head updates of 189 m to
2e3 m). Measured on the default, Haswell and Sandybridge kernels (`tests/galerkin/test_richards3d_near_saturation.py`).

| Gate | Check | Bound | Measured | Verdict |
|---|---|---|---|---|
| N1 | clay, clay loam and silt loam columns at 0.9 `K_s`; loam | `h*` within 1e-10 m; loam refused with the advice | 1.1e-14, 3.6e-16 and 1.9e-15 m in 17, 20 and 22 iterations; loam refused | met |
| N2 | those three under 200 flux changes of 6e-16 k m/s | every run solves; largest iteration count ≤ smallest + 5; heads within 1e-12 m | all solve in 17, 20 and 22 iterations each; head spread 1.4e-19, 2.0e-10 and 8.6e-10 m | **registered, not met** (the head clause) |
| N3 | 280 seeded steady bodies (240 on Kuhn meshes, 40 with interior nodes moved by up to 0.2 h), with and without the map | none lost; heads within 1e-9 m; refusal texts identical | 252 solve against 234–235; none lost; at most 1.2e-13 m; identical | met |
| N4 | the 94 earlier 3D gates; 60 seeded transient bodies, 6 steps, 5 halvings | unchanged; bit for bit where they completed | 94 pass; 53 complete, all bit for bit; 7 refused by both, none at another time; the largest time ratio to a refusal 1.25–1.84 (reported) | met |
| N5 | the 2D G13 cases under 20 flux changes each | still solve | 6 iterations each | met |
| NI | (a) the 3D map off; (b) the plain fallback removed; (c) the 3D retry at the last halving removed | (a) N1 fails; (b) N3 loses a body; (c) a probe transient that the retry completes is refused | (a) 3 of 4 N1 tests fail; (b) body 201 lost, two refusal texts differ; (c) clay from −3 m on 1 × 1 × 40 and × 80 with 200 steps: refused (they complete with it, 274 and 221 substeps) | met |

N2's head clause compared heads at fluxes up to 1.2e-13 m/s apart, and the exact head moves with the flux: `h*` itself
moves by 1.99287e-10 and 8.55231e-10 m over the clay loam and silt loam changes, the solved spreads by 1.99286e-10 and
8.55232e-10 m. The clause is registered, not met. Post hoc, every head is within 3.8e-15 m of its own `h*`, and the
test asserts that within N1's 1e-10 m. Next action: not registered; N2's iteration clause carries the rounding
question.

### Fault injections

Each fault is put into a scratch copy of the engine (`richards3d_cases.injected`, a text replacement of the module
source run as a separate module; the product file is not changed), or into the case where it is a caller's
choice (I7, I8). I9 is a fault of the reference. `tests/galerkin/test_richards3d_injections.py` asserts each factor.

| Id | Fault | Gate | Result |
|---|---|---|---|
| I1 | head form storage `m_i C (h^{n+1} − h^n)/dt` | M1 on CEL ≥ 1e6× | M1 0.745 (7.4e8×); Celia's ratio − 1 = 0.30 |
| I2 | gravity term from `(0, 0, g_z)` only | EX2R ≥ 1e6×; ROT | 0.199 m (2.0e9×); ROT on TRS n = 8 1.23 of the span |
| I3 | `K_T` from three of the four nodes | LAY order and value | order 1.11; 8.2e-4 m (8.2× the bound) |
| I4 | face areas doubled in the flux load | EX2 ≥ 1e6× | 0.693 m (6.9e9×) |
| I5 | outward normals reversed | EX2 | refused: free drainage on `z0` faces against gravity |
| I6 | lumped mass `vol/3` | LAYW ≥ 1e3× | 0.333 (3.3e3×) |
| I7 | consistent mass in CEL | MON ≥ 1e6× | undershoot 0.302 m (3.0e8×) |
| I8 | seepage face held at `h = 0`, no switching (first 2 units) | SP1 (b) ≥ 1e6× | 4.7e8×; the first step takes in 14.2 times the top flux |
| I9 | the reference's xy-mode decay rate without `(2π/b)²` | REF ≥ 1e6× | PDE residual 5.1e-2 (5.1e6×) |
| I10 | the y component of the element gradients dropped | SAT1 ≥ 1e6× | 5.6e-2 of the span (5.6e8×) |
| I11 | an interface node takes its first tetrahedron's soil | LAYW ≥ 10× | 1.4e-3 (14×) |

### Cost

Measured on one thread (one other process sharing the machine): TRS n = 16 2.2 s (18 iterations), TRSs n = 32
216 s (20 iterations, about 10.8 s each, the LU most of it), PHs 230 s, TRTs 79 s, SP3s at
40 × 20 × 24 144 s, SP1 16 s. A 33³-node mesh is near the size where `warnings` names the cost.

## Limits

- Everything the 2D page lists for the soils and the scheme: arithmetic-mean `K` (dry fronts run fast on coarse
  meshes), backward Euler only, for `n < 2` `dK/dh` unbounded at saturation (`air_entry_head` is the remedy), front
  resolution not judged, forced fluxes (no ponding).
- The near-saturation step is gated on columns and boxes of Kuhn meshes and on 40 perturbed ones, steady and
  transient with fluxes, heads and seepage; the loam column at 0.9 `K_s` stays refused, as in 2D.
- Monotonicity is argued on Kuhn meshes and gated by MON and MON2; mesher meshes with obtuse dihedral angles can
  overshoot. TRSj (every interior node moved by up to 0.2 cell) converges at order 1.74; meshes far from Kuhn are not gated.
- Box-edge nodes of a Kuhn mesh have 2 : 1 lumped masses and face weights: a column is not exactly 1D and a layer
  not exactly 2D outside the saturated limit (EQL, EQT and CEL bound the difference; EQS is exact).
- The seepage rule is node by node: the 3D exit line is mesh dependent (SP3s). At a node shared by a seepage tag
  and a prescribed-head tag only the total is accurate.
- Direct LU only (`splu`): about 8.5 s per Newton iteration at 33³ nodes, so meshes beyond some 4e4 nodes are slow;
  that is stated in `warnings`, not refused.
- No atmospheric boundary, water level, ponding, anisotropy, hysteresis or internal sources; no simcase document
  type yet.
- Tracy's own 3D data and Philip's paper were not read: both closed forms are derived in the study and checked by
  REF.
