# 2D variably saturated flow (Richards equation)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/richards.md)

`galerkin.richards` solves water flow through a variably saturated soil in 2D, per metre of depth, in SI units:

```text
dW(h)/dt + div q = 0,      q = -K(h) (grad h - g_hat),      W(h) = theta(h) + S_s max(h, 0)
```

`h` is the pressure head (m, negative where the soil is unsaturated), `theta` the volumetric water content, `K` the
hydraulic conductivity, `g_hat` the unit gravity direction and `S_s` an optional specific storage that acts only
where `h > 0`. The head lives on P1 triangles. For fully saturated flow with a pressure in Pa, see
[`galerkin.porous_flow`](porous_flow.md); in the saturated limit the two solve the same discrete equations (SAT1,
SAT2 below).

As a JSON document, the same engine is the type [`flow.richards2d`](../simcase/richards2d.md).

```python
from galerkin.richards import (ExponentialGardner, VanGenuchtenMualem, solve_richards,
                               solve_steady_richards)
```

## Soils

| Class | Law (`h < 0`; saturated for `h >= 0`) |
|---|---|
| `VanGenuchtenMualem(residual_water_content, saturated_water_content, van_genuchten_alpha, van_genuchten_exponent, saturated_hydraulic_conductivity, pore_connectivity=0.5)` | `Se = [1 + (alpha |h|)^n]^(-m)`, `m = 1 - 1/n`; `theta = theta_r + (theta_s - theta_r) Se`; `K = Ks Se^l [1 - (1 - Se^(1/m))^m]^2` (van Genuchten 1980, Mualem 1976), with `1 - Se^(1/m)` evaluated as `a^n/(1 + a^n)`, `a = alpha |h|` (exact; amendment 3) |
| `ExponentialGardner(residual_water_content, saturated_water_content, gardner_alpha, saturated_hydraulic_conductivity)` | `K = Ks e^(alpha h)`, `theta = theta_r + (theta_s - theta_r) e^(alpha h)`: theta linear in K, the form of Srivastava and Yeh (1991) and Tracy (2006) |

All arguments are keyword-only. They need `0 <= theta_r < theta_s <= 1`, `alpha > 0`, `Ks > 0` (m/s), `n > 1` and a
finite `l`.

**Air entry (optional).** `VanGenuchtenMualem(..., air_entry_head=h_s)` takes the air-entry form of Vogel,
van Genuchten and Cislerova (2001) and Ippisch, Vogel and Bastian (2006).
- `h_s` is in m, with −0.1 ≤ `h_s` ≤ 0. `None` or 0 is the law above, bit for bit.
- With `G = [1 + (alpha |h|)^n]^(-m)` and `S_c = G(h_s)`, for `h < h_s`:
  `Se = G / S_c` and `K = Ks Se^l [N(G) / N(S_c)]^2`, where `N(x) = 1 − (1 − x^(1/m))^m`.
- For `h >= h_s` the soil is saturated: `theta_s`, `Ks`, `C = 0`, with no elastic storage on `[h_s, 0)`.
- It removes the unbounded `dK/dh` at saturation for `n < 2`.
- **It changes the soil, not only the numerics.** On `h < h_s`, K is the law above times `S_c^(-l) N(S_c)^(-2)`:
  10.3 for the clay with `n = 1.09` at `h_s` = −2 cm, and 1.15 for the Celia soil.
- **It is meant for `n` near 1, not as a general cure** (post hoc, review 5): at `h_s` = −2 cm the infiltration of
  the review's silt from −3 m grows by 23 % (77.0 to 94.9 mm), and that of the clay by 15 %.
- **Sources:** the two source papers were not read (paywalled). The law is taken from four open papers and a manual
  that restate it; the registration lists them and what each confirms.
- **Refusals:** a value below −0.1 m is refused, since larger air-entry heads are a different soil model, not a
  regularisation. A positive or non-finite value is refused too.
- **Hint:** a convergence refusal on a soil with `n < 1.2` and no `air_entry_head` names it as the way out
  (example −0.02 m). Each class has `water_content(pressure_head=...)`, `conductivity(pressure_head=...)` and
`capacity(pressure_head=...)` (`C = d theta/dh`, 1/m).

## Inputs

| Argument | Meaning |
|---|---|
| `soil` | One soil, or `{region name: soil}` matching `mesh.region_names` exactly. A node on a soil interface stores each side's water with that side's law. |
| `gravity_direction` | Required: a `(2,)` unit vector (to 1e-12), for example `(0, -1)` when y is up, or `(0, 0)` for no gravity. |
| `time` | `solve_richards` only: increasing instants in s (at least two). Each interval is one backward-Euler step. |
| `initial_pressure_head` | m: a scalar, `(N,)` at the nodes, or a callback `(points)`. For `solve_steady_richards` it is the guess (default: the mean prescribed head, 0 without one). |
| `prescribed_pressure_head` | `{tag of mesh.boundary_edges: m or callback (points[, t])}`, held at the tag's nodes at the end of every step. |
| `inward_volumetric_flux` | `{tag: m/s, a callback (points, outward_normals[, t]), or an object with integral(points, outward_normals, t0, t1)}`, positive into the body. An outward flux that drives a node of its edges below `EVAPORATION_HEAD_LIMIT` = −150 m raises `RichardsConvergenceError` (the soil cannot supply it; amendment 3). Each step takes the flux's **mean over the step**: exact through `integral` when the object has it, else 3-point Gauss–Legendre in time for a callback of `t` (exact for polynomials of degree 5 or less within a step); a constant or a callback without `t` is taken as it is. It is applied whatever `h` becomes: ponding is not modelled (the infiltration warning below). `max_flux_tag_head` reports the largest head on each such tag. |
| `free_drainage` | Tags with `grad h . n = 0`: the outward flux is `K(h) g_hat . n`, integrated with the nodal `K`. A tag with an edge facing against gravity is refused. |
| `seepage_face` | Tags whose nodes are held at `h = 0` while they seep and carry no flow otherwise (the rule below). A node that is also on a prescribed-head tag keeps the prescribed head. |
| `specific_storage` | `S_s` in 1/m, `>= 0`, scalar or region table; `None` is 0. |
| `mass` | `"lumped"` (row sums, the default) or `"consistent"` (not monotone; for the saturated equality with `porous_flow`). |
| `nonlinear_solver` | `"newton"` (the exact Jacobian of the same residual, with backtracking; the default from amendment 3) or `"picard"` (modified Picard). `dK/dh` is taken as 0 where it is not finite. The steady solver always uses Newton. |
| `head_tolerance`, `residual_tolerance` | The stopping rule (below); `None` is 1e-8 m, and the default residual tolerance is 1e-10. |
| `iteration_limit`, `step_halvings`, `seepage_passes` | 100, 8 and 20 by default: a step that does not converge, or whose seepage faces do not settle, is solved again as two half steps, recursively, at most `step_halvings` times; then the solve is refused with the time and the last residual. Each substep takes the flux mean over its own interval. |
| `continuation_steps` | Steady only, 4 by default: equal fractions of the fluxes and of `(h_data - h_guess)`, each solved by Newton from the last. |

A tag takes one kind of condition, and two tags may not hold one mesh edge under flux, drainage or seepage data,
nor a flux an edge of a prescribed head (it would add up there, or have no effect). Prescribed heads stay at the end
of each step (backward Euler). Untagged exterior edges carry no flow. Shared corners follow the
[`porous_flow`](porous_flow.md) rule: two prescribed values at a node must agree, and a row's residual is shared
equally among the tags that prescribe it.

## Results

`RichardsResult` (index 0 is the initial state; arrays are read-only):

| Field | Meaning |
|---|---|
| `time`, `pressure_head` | `(S+1,)` s; `(S+1, N)` m |
| `water_content`, `saturation` | `(S+1, N)`: `theta` and `theta/theta_s`; at an interface node, the area-weighted mean over its soils |
| `darcy_flux` | `(S+1, M, 2)` m/s at each triangle's centroid, `-K_e (grad h - g_hat)` |
| `outward_flow_rate_per_depth` | `{tag: (S+1,)}` m²/s. A prescribed-head or active seepage row gives minus its residual; flux and drainage tags give their integrals, a flux tag its mean over the step. A halved interval gives the dt-weighted mean of its substeps. At a node shared by a seepage tag and a prescribed-head tag, the head tag takes the node's whole reaction: the split between the two is mesh dependent and only their total is accurate (below). |
| `cumulative_inflow_per_depth` | `{tag: (S+1,)}` m², the sum of `dt × (−rate)`: for a flux with an exact `integral`, the water delivered |
| `stored_water_per_depth` | `(S+1,)` m², `sum_i m_i W_i(h_i)` |
| `mass_balance_residual` | `(ΔW − dt × net inflow)` of each step over the largest `|ΔW| + dt × sum of |tag rates|` of the run, that scale at least `BALANCE_SCALE_FLOOR` = 1e-6 of the run's largest stored water (post hoc: a body at rest otherwise read its round-off over a round-off scale as −1.0) |
| `mass_balance_step_residual` | the same over the step's own sum, with the same floor; reported only |
| `iterations`, `substeps`, `seepage_passes` | `(S+1,)` int, per interval; reported, never gated |
| `seepage_active`, `seepage_nodes` | `{tag: (S+1, n)}` bool at `{tag: (n,)}` nodes |
| `max_flux_tag_head` | `{tag: (S+1,)}` m |
| `infiltration_head` | `{tag: (S+1,)}` m: the largest head on the tag's edges that face upwards (`n · (−g_hat) > 0`) and take an infiltration (> 0) at that step; NaN at index 0 and at steps without one |
| `front_resolution` | the largest range of an element's nodal `theta` over `theta_s − theta_r` of its soil, over the elements and the steps (reported) |
| `front_conductivity_ratio` | the largest `max K / min K` over an element's three nodes, over the elements and the steps (reported) |
| `warnings` | a tuple of plain sentences (below) |

`SteadyRichardsResult` has the same fields without the time axis, plus `balance_residual` (the sum of the tag
rates over the sum of their absolute values) and the total Newton `iterations`; its `infiltration_head` is a float
per tag.

**Warnings.** `warnings` holds two kinds of sentence. *Infiltration*: on an inward-flux tag whose upward-facing
edges take an infiltration, the head there exceeds `10 × head_tolerance`; the sentence names the tag and the head
and says that the flux is still forced in, so the head there is not physical (ponding is not modelled). It does not
estimate the water that could not enter, which needs a second solve with a head condition: in the review's example,
rain at 2 Ks put in 0.2496 m with a top head of 0.91 m, while `h = 0` on the top takes 0.139 m. An injection from
below or through a well wall can have `h > 0` physically and is not warned. There is no front warning. Neither
`front_resolution` nor `front_conductivity_ratio` judged the infiltration's error reliably (amendment 3, WF3 and
"No front warning" below). A mesh too coarse across a wetting front can overestimate the infiltration by tens of
percent with no warning: compare with a run on a mesh refined across the front, with the time steps halved.

**Seepage face and pool.** At a node shared by a seepage tag and a prescribed-head tag, the porous-flow sharing rule
gives the node's whole reaction to the head tag, so the per-tag split is mesh dependent and only the total is
accurate. In the review's dam with `alpha` 5 1/m the seepage-face rate is 5.45e-7, 7.24e-7 and 8.28e-7 m²/s at
40 × 24, 80 × 48 and 160 × 96 against 9.60e-7, while the total agrees to 0.1 %. SP2 gates only the total.

## Refusals

Text, units strings and non-NumPy values are refused (`TypeError`). `ValueError` is raised for: a mesh that is not
a `galerkin.mesh.Mesh`; region tables that do not match; soil parameters out of range (a soil of another type is a
`TypeError`); a gravity direction that is not unit or zero; unknown tags, a tag under two kinds, shared corners with
different heads and a free-drainage tag facing up; `element_order` other than 1 and any `time_integration`; an unknown
`mass` or `nonlinear_solver`; a time grid that is not increasing or has fewer than two instants; a non-finite initial
head; a steady solve with no prescribed-head, seepage or free-drainage tag; a transient solve that starts saturated
with `S_s = 0` and no head or seepage data; two tags that hold one edge under flux, drainage or seepage data, and a
flux on an edge of a prescribed head (the message names both tags).

A solve that does not converge raises `galerkin.richards.RichardsConvergenceError`, a subclass of `ValueError`, so
code that catches the refusals above still catches it: a transient step that still fails after `step_halvings`
halvings (`solve_richards: the step to t = … s failed after … halvings: …`, with the time and the last reason), and a
steady continuation step with no converged solution (`solve_steady_richards: no converged solution at continuation
step … of …: …`), and an outward flux that drives its edges below −150 m (`… the soil cannot supply that
evaporation …`; the error's `evaporation_tag` names the tag, and the step is not halved for it). Under Picard the transient message adds that `nonlinear_solver="newton"` may converge; the solver
is not switched automatically. When the body has no outlet (no prescribed-head, seepage or free-drainage tag) and a
flux tag, the transient message adds how full the body is at the start of the failing step against its water at
saturation (`h = 0` everywhere): from `CLOSED_FULL_FRACTION` = 99 % on it says `the body is full and has no outlet`
(post hoc: rain above `K_s` into a closed column failed with only the iteration count). A steady refusal with a flux
tag that takes water out adds that the soil may not be able to supply that evaporation (post hoc, review 6: 3 mm/day
out of a 1 m silt column over a water table, above the 1D limit of 1 to 1.5 mm/day, read like a solver setting).
Every other refusal is a plain `ValueError`.

## Numerics

- **Mixed form, backward Euler** (Celia, Bouloutas and Zarba 1990):
  `m_i (W_i(h^{n+1}) − W_i(h^n))/dt + sum_e K_e int grad w_i . (grad h^{n+1} − g_hat) − boundary terms = 0`.
  Summing the rows gives the stored-water change equal to the net boundary inflow, to the nonlinear residual.
- **Lumped storage.** `m_i W_i` is the sum over the triangles at node `i` of `area/3` times that triangle's own
  soil at `h_i`. Consistent mass oscillates at sharp dry fronts (fault injection I4 below).
- **Conductivity.** `K_e` is the mean of the element's three nodal `K`, with the element's soil. Arithmetic means
  advance a dry front too fast on coarse grids (Szymkiewicz 2009).
- **Newton** (the default). The exact Jacobian of the same residual with a backtracking line search; `dK/dh` is 0
  where it is not finite.
- **Modified Picard.** `K` lagged at the iterate, the storage linearized with `C = dW/dh`, the full mixed residual.
  The free-drainage term carries its derivative in both solvers.
- **Stopping rule** (amendment 2). Both must hold: the largest head update is at most `head_tolerance`, and
  `dt × sum |R_i|` over the free rows is at most `max(residual_tolerance × S, FACTOR × eps × A)`. `S = |ΔW| + dt ×
  sum over tags of |tag rate|` is the scale of the mass balance, so `mass_balance_residual` is at most about
  `residual_tolerance`. `A = sum_i (dt × sum_e |K_e k_ij^e| |h_j| + dt × |g_i| + m_i |W_i|)` is the absolute size of
  the free rows' terms (`g_i` the gravity load) and `FACTOR` = 100 the shared value of `galerkin._rounding_floor`:
  the floor is the rows' own rounding and is not multiplied by the tolerance, so a step at or near rest stops. The
  steady solver uses the same rule without `dt` and the storage. (The first rule's floor, `64 eps × stored water`,
  was multiplied by the tolerance and sat far below rounding: steps at rest were refused.)
- **Flux step mean.** The flux of a step `[t0, t1]` is `(1/dt) ∫ q dt`: exact through the flux object's `integral`,
  else 3-point Gauss–Legendre in time on the step. (The first rule sampled the end of the step: a pulse inside one
  step was missed.)
- **Seepage switching**, iterated within each step: a node active at the end of a step stays active (initially:
  `h >= 0`); after every iterate an inactive node with `h > 10 × head_tolerance` becomes active at `h = 0`; after
  convergence an active node whose outflow is below −10 times the residual clause's bound (as a rate) becomes
  inactive and the step is solved again from there. The rule is node by node (Scudeler et al. 2017 discuss the
  alternatives); the exit point depends on the mesh.

## Validation

`tests/galerkin/test_richards.py` (default, 43 s on one thread) and
`tests/galerkin/test_richards_convergence.py` (`slow`, 160 s: TR3s 107 s, TR4 14 s, SYs 13 s, SP2s 7 to 8 s per
alpha, DRNs 3.3 s), with the gates of amendment 2 in `tests/galerkin/test_richards_amendment2.py` (default, 2.4 s).
The gates were registered before any engine code, with one amendment (strips one element across and `dz` wide; the
stopping rule on the mass-balance scale; seepage tolerances; LAY-W, M2 and VG2D), and amendment 2 after the
independent review (below). Every gate was run again on the engine after amendment 2 (the stopping floor and the
flux step mean touch every transient run); the values below are from that run, and the bounds did not change. Where
a value differs from the first run, the row says so. The references are in `tests/galerkin/richards_references.py`, checked on their own in
`tests/galerkin/test_richards_references.py`. Strips are columns one element across with no-flow sides; `g_hat =
(0, −1)`; errors are nodal heads unless stated.

| Gate | Check | Bound | Measured | Verdict |
|---|---|---|---|---|
| VG | `theta`, `K`, `C` of the Celia soil at 4 heads and Gardner at 3, against the closed forms; `C` against central differences | 1e-12 relative; `C` 1e-7 | met; theta(−0.75 m) = 0.2003657839 | met |
| FD | free drainage, Gardner, 2 m strip, inflow 0.5 Ks, steady, nz = 10, 40 | `h = ln 0.5` ≤ 1e-10 m; outflow = inflow ≤ 1e-12 | 2.8e-14 m; 2.2e-14 | met |
| FDT | the same from h = −2 m, dt = 0.05 units, to 60 units (nz = 40) | ≤ 1e-6 m; outflow/inflow − 1 ≤ 1e-6 | 2.4e-14 m; 1.7e-14 | met |
| LAY | two Gardner layers, steady, nz = 20, 40, 80 | max ≤ 1e-4 m at 80; order (40 → 80) ≥ 1.9 | 4.72e-5 m; 1.98 | met |
| LAY-W | LAY at nz = 80: stored water against `width × ∫ theta(h_exact) dz` | ≤ 1e-4 relative | 3.7e-5 | met |
| SY | Srivastava–Yeh type column, nz = 25, 50, dt = (25/nz)²/100 units, T = 0.25, 1, 4 | nz = 50: 1.5e-2, 6e-3, 1.5e-3 m; order ≥ 1.8 | 1.07e-2, 4.49e-3, 1.15e-3 m; 2.14, 1.97, 2.00 | met |
| SYs | SY at nz = 100 (slow) | 3.5e-3, 1.5e-3, 4e-4 m; order (50 → 100) ≥ 1.85 | 2.59e-3, 1.12e-3, 2.86e-4 m; 2.05, 2.00, 2.01 | met |
| SYt | nz = 200, dt = 1/40, 1/80, 1/160 units | order ≥ 0.85 per pair and T | 0.91 to 1.01 | met |
| ROT | SY at nz = 25 with the mesh and `g_hat` turned by 30° | ≤ 1e-9 of the head span; rates 1e-9 | 3.3e-15; 2.1e-14 | met |
| TR1 | Tracy (2006) steady, h_r = −2 m, n = 16, 32, 64 | L2 ≤ 2e-4 m at 64; L2 and max orders ≥ 1.9 | 1.40e-4 m; 1.99, 1.98 | met |
| TR2 | Tracy steady, h_r = −10 m | L2(K/Ks) ≤ 4e-3, order ≥ 1.2; L2(h) ≤ 8e-2 m | 3.10e-3, 1.42; 5.8e-2 m | met |
| TR3 | Tracy transient, n = 32, dt = tau/400, at 0.2 tau and tau | L2 ≤ 3.5e-3 and 1.6e-3 m | 2.47e-3, 1.13e-3 m | met |
| TR3s | n = 64, dt = tau/1600 (slow) | ≤ 1.2e-3 and 6e-4 m | 6.40e-4, 2.81e-4 m | met |
| TR4 | n = 32, dt = tau/100, /200, /400; successive differences at tau (slow, moved for the time budget) | order ≥ 0.9 | 0.99 | met |
| C1 | Celia, cumulative inflow over stored-water change at 1 day | ≤ 1e-8 | 1.7e-12 | met |
| C2 | front, infiltration and profile against the stored profile | front ≤ 0.3 cm; infiltration within 1 % of 4.1080 cm; profile ≤ 2 % | 50.335 against 50.382 cm; 4.0940 cm (−0.34 %); 0.25 % | met |
| MON | the Celia run, every node and step | within [−10, −0.75] m to 1e-9 m | min −10 − 7e-15 m | met |
| N1 | the Celia run with Newton, both without substeps | ≤ 1e-6 m | 4.7e-9 m (first run 2.7e-9 m) | met |
| M1, M2 | every transient run (18: the 14 of the default file, SYs, TR3s and the TR4 runs at dt = tau/100 and tau/200) | ≤ 1e-9 | M1 ≤ 2.0e-11 (TR4 at tau/200; TR3s 1.4e-11; ≤ 7.5e-12 on the default runs), M2 ≤ 4.1e-12 (TR4 at tau/100; ≤ 2.5e-12 on the default runs); no step residual above 1e-6. The first run's page gave M1 ≤ 7.5e-12 and M2 ≤ 2.5e-12 over 16 runs: those were the default runs only, and its own record had the TR4 runs at the same 2.0e-11 and 4.1e-12 | met |
| SAT1 | saturated steady box against `solve_darcy` | 1e-10 of the span; rates 1e-10 | 8.9e-16; 1.2e-15 | met |
| SAT2 | saturated transient, consistent mass, against `solve_transient_darcy` (BE) | 1e-10; rates 1e-10 | 1.5e-13; 4.3e-13 | met |
| SP1 | lysimeter with a seepage base, nz = 100, to 80 units | complementarity; outflow/inflow − 1 ≤ 1e-6; h ≤ 4e-4 m from the exact steady state | held (first active at 8.88 units); 8.1e-11; 1.98e-4 m | met |
| SP2 | rectangular dam, 80 × 48, alpha = 5, 10, 20 1/m | complementarity and state; Kirchhoff identity ≤ 5e-4; `Q > Q_D`, excess falling | held; 9.8e-5, 1.05e-4, 1.45e-4; excess 4.9e-7, 3.0e-7, 1.7e-7 m²/s | met |
| SP2s | the identity on 40 × 24, 80 × 48, 160 × 96 (slow) | order ≥ 1 (last pair) | 1.91, 1.85, 1.90 | met |
| G1 | SY nz = 25 and C1, twice in process and in a fresh process | bit-identical | identical | met |
| G2 | the refusals above | named errors | all | met |
| VG2D | 2D Celia-soil box with a flux patch and free drainage, Newton against Picard, both without substeps | ≤ 1e-6 m | Picard needed 4 substeps; 0.095 m | **registered, not met** |

The Celia case (1.00 m column, initial and bottom head −10 m, top −0.75 m, one day, nz = 200, dt = 600 s) is
restated by later sources; its column length and end time are not confirmed against the paper. Its reference,
`tests/galerkin/reference_values/richards/celia1990_vg_1d.json`, is the same scheme in 1D at nz = 800 and dt = 10 s
with a self-convergence ladder, written by the generator beside it: code-to-code evidence by the same author, not a
published value. A comparison with Celia's figure is not registered.

### VG2D

VG2D is **registered, not met.** On its first step (dt = 300 s, a flux of 0.1 Ks into soil at −2 m) modified
Picard alternates between two states, with the patch nodes near +8 m and near −2 m, and does not converge in any
number of iterations; the step is halved into 4 substeps, so the two runs no longer solve the same discrete
equations, and their heads differ by up to 0.095 m. Newton converges in 5 to 8 iterations per step without substeps.
The test prints the verdict and asserts only Newton's substeps; both runs keep M1 and M2 (≤ 1.7e-14). Run again on
the engine after amendment 2, the numbers are those of the first run: Picard's first step alternates with the
largest patch head at 7.99 m and −2.03 m, and is refused at an iteration limit of 100, 400 and 2000 alike; 4
substeps; 0.0954 m; Newton 5 to 8 iterations; M1 and M2 ≤ 1.7e-14 (first run 1.8e-14). VG2D stays registered, not
met. Next action: not registered; the Picard default stays, and Newton is the option for strong flux into dry soil.

### Amendment 2 (after the independent review)

The review confirmed the physics and found defects at rest, in time-varying fluxes, in overlapping tags and in the
Picard refusal text. The gates were registered before the code changes; none of the bounds above changed.

| Gate | Check | Bound | Measured | Verdict |
|---|---|---|---|---|
| REST1 | closed Celia column, nz = 50, `h0 = −1 − z`, 24 steps of 1 h, Picard and Newton | every step with 1 substep; `max |h − h0| ≤ 1e-12` m | 1 substep everywhere; 3.9e-14 m (Picard), 1.5e-14 m (Newton) | met |
| REST2 | the same with bottom head 0 and `h0 = −z` | as REST1 | 1 substep everywhere; 4.9e-14 m (Picard), 1.5e-14 m (Newton) | met |
| RED | closed redistribution, loam, `h0 = −1` m, 240 steps of 1 h | completes; M1, M2 ≤ 1e-9 (post hoc: the stored water to 1e-12 of itself) | completes, 1 substep everywhere; stored water drift 8.1e-15 of itself | met (post hoc measure) |
| DRN | Celia, bottom head 0, `h0 = −0.01` m, nz = 50, dt = 600 s, 5 days | completes; `max |h + z| ≤ 1e-6` m; M1, M2 ≤ 1e-9 | completes, no step halved; 2.2e-8 m; M1 3.5e-13, M2 1.2e-12 | met |
| DRNs | the loam, dt = 1 h, 100 days (slow) | completes; M1, M2 ≤ 1e-9 | completes (one of the 2400 steps halved, into 6 substeps); M1 7.7e-13, M2 1.2e-14 | met |
| STR | steady Gardner recharge 1e-8 and 1e-9 m/s; LAY with the upper Ks / 1e6 (inflow 1e-12 m/s, chosen); the n = 1.09 clay under 2e-7 m/s | outflow/inflow − 1 ≤ 1e-6 | −8.1e-14, −3.7e-13; −3.4e-8; −7.8e-16 | met |
| FT1 | a pulse 1e-6 m/s for 0.2 < t < 0.6 day with an exact `integral`, one 1-day step | inflow 0.03456 m ≤ 1e-12 relative; M1 ≤ 1e-9 | 0.03456 m, 2.2e-16 relative; M1 2.8e-14 | met |
| FT2 | a flux polynomial of degree 5 in time, plain callback, SY column nz = 25 | applied water = `∫ q dt` per step ≤ 1e-12 relative | 4.0e-15 | met |
| WP | rain 2 Ks on the Celia column (flat top), nz = 50; an upward flux through the bottom of a column holding a water table | the warning fires and names the tag; silent for the bottom flux and on every other transient gate | fires once and names `top` (head 0.46 m); silent for the bottom flux (head on the tag 0.34 m) and on every other transient gate run | met |
| WF | the Celia sand from `h0 = −100` m, top head 0, nz = 10 and 100, 15 steps of 60 s (post hoc case) | fires at nz = 10; silent at nz = 100 | fires: `front_resolution` 0.572 at nz = 10; silent: 0.181 at nz = 100 | met |
| WF (silence) | the front warning on every other transient gate run | silent (a miss is recorded with `front_resolution`; the threshold 0.5 stays) | silent on the 13 other runs of the default file (largest 0.297, SY and ROT at nz = 25), SYs, the TR4 runs at dt = tau/100 and tau/200 (0.424, 0.493), DRN, DRNs, REST1, REST2, RED and FT1; it fires on the Tracy transient runs TR3 (0.546), TR3s (0.549) and TR4 at dt = tau/400 (the TR3 run) | **registered, not met** |
| G2 | tags that hold one edge; the Picard refusal text on the review's case, which Newton completes | named errors | the six overlaps (drainage twice, flux twice, flux on drainage, flux on a head, seepage on a head, drainage on seepage) refused with both tags named; the Picard refusal names `nonlinear_solver="newton"` and Newton's does not; the review's case refused under Picard and completed by Newton with 1 substep | met |

Two cases changed after their first run, labelled post hoc in the tests; no bound or threshold changed. **WF:** over
24 hourly steps with `h = 0` on the top, the 1 m sand column fills within the first hour and leaves no front
(`front_resolution` 0); the case became 15 minutes in 60 s steps. **RED:** M1 and M2 are not defined for a closed
run (nothing is exchanged, so M2 is 0/0 and M1 divides a rounding-sized change by a rounding-sized scale, reading
1.0); the stored water is gated instead, to 1e-12 of itself.

**The front measure under a suction.** Under a given suction (a prescribed top head below 0) the front measure cannot
exceed `(theta(h_top) − theta_r)/(theta_s − theta_r)`. For the Celia soil under −0.75 m that is about 0.37, so a
silent front warning there is no proof that the front is resolved.

**WF on the Tracy runs.** The front warning fires on the Tracy transient runs (TR3, TR3s and the TR4 run at
dt = tau/400): WF's silence clause is **registered, not met**, with `front_resolution` 0.546 (TR3) and 0.549 (TR3s).
The cause is the first step:
the initial state holds the top nodes at their boundary head over soil at `h_r`, so the top elements already span
0.632 of the water-content range at index 0, and 0.546 after the first step of tau/400; from the second step on the
measure is below 0.5 (0.481, and 0.262 after ten steps). These runs meet TR3 and TR3s. Next action: none
registered; the threshold 0.5 stays (amendment 2, 14.9).

### Amendment 3 (after the second independent review)

The review confirmed rest states, layers against its own finite-volume solver, the balances and the kind's equality
with the engine. It found four defects. The probes ran before the amendment, and the cases marked held out ran after
it.

| Gate | Check | Bound | Measured | Verdict |
|---|---|---|---|---|
| 15.1 | the review's infiltration: 2 m column, `h = 0` on top, free drainage, 12 h, Carsel–Parrish loam from −10, −3 and −1 m, silt from −1 m, clay from −3 m, at 20/20, 40/20 and 40/200 cells/steps, default solver | completes; M1 ≤ 1e-9; no NumPy message | 14 of 15 complete, M1 ≤ 1e-9 each; clay at 40/200 refused at t = 12521 s (residual 4.2e-9 against 7.7e-16) | **registered, not met** (clay 40/200) |
| 15.2 WF2 | the front warning on the probe table (silt from −5 m, 10–640 cells; loam from −1 m, 5–320 cells; 480 steps) | fires exactly on the runs more than 5 % off the reference | fires on all 7 runs above 5 % (ratios ≥ 448), silent on all 7 at or below (ratios ≤ 255) | met (calibration) |
| 15.2 WF3 | held out: loam from −10 m, silt from −1 m, clay from −3 m, 5–160 cells | fires exactly above 5 % | 9 of 18 wrong under the first rule of 15.1: silt from −1 m missed at +57, +29, +14 and +7 % (its ratio cannot pass about 99); fires within 5 % on loam at 80 and 160 cells and clay at 10–40 cells. Under the exact K: 7 of the 14 completed runs wrong (the same silt and loam runs, and clay at 10 cells); clay at 20–160 cells refused | **registered, not met** |
| WF (silence at nz = 100) | amendment 2's WF case under the new measure | silent | fires: ratio 4.3e4 (3.9e6 at nz = 10) | **registered, not met** |
| 15.3 EV | silt column 0.5 m from −1 m, 5 mm/day out of the top for 5 days; 0.1 mm/day for 1 day | refused before day 5, naming the tag; the small one runs | refused, naming `top`; the small one runs above −150 m | met |
| 15.5 | Newton as the default; Picard on the review's cases | Picard stays available and its refusal names Newton | Picard refused on 12 of 15 (no convergence in 100 iterations at the full step) | met |

**The floor, then exact K (post hoc).** The registered fix added the rounding of K, over one rounding of `Se`, to the
stopping floor. Under it every review case completed, but clay's M1 was 3.2e-6 against 1e-9, so it was replaced.
The cause was in the evaluation: `1 − Se^(1/m)` cancelled near saturation, so for `n < 2` the computed K stayed at
`Ks` and then jumped by about `eps^m` (5 % for clay). It is now evaluated exactly as `a^n/(1 + a^n)`, and the
floor of amendment 2 is unchanged. Under the exact K the clay with `n = 1.09` is refused at some resolutions, because
K falls by about 13 % between `h = 0` and −1e-10 m. Every refusal is loud. At 480 steps clay completes at 5, 10,
320 and 640 cells and is refused at 20 to 160. The front measure of amendment 2 (`front_resolution` above 0.5) is
reported, no longer warned on. On the runs of the default file the new measure is at most 22.6 (VG2D), and the
Tracy runs that amendment 2 recorded as not met are now silent. On the sand from −100 m of WF, K spans many decades, so the ratio stays high even at
nz = 100. For WF3 and WF the next action is an opt-in check on
a refined mesh, registered as amendment 4; the front warning is withdrawn. For the clay it is an air-entry form of
the law (Vogel et al. 2001), with its own registration.

**No front warning (amendment 3, 15.10).** A second candidate was probed: the element's overestimate of conductance,
`o_e = (mean nodal K) / K_h − 1` with `K_h` the harmonic mean of K over the element's head range, weighted by the
element's share of the flux (`F`). It is not in the unit of the error, and no single threshold separates the runs:

| Case (480 steps, 12 h) | Cells: infiltration error → F |
|---|---|
| silt from −5 m | 80: +10.5 % → 49.6; 160: +4.3 % → 9.7; 320: +1.6 % → 2.9 |
| loam from −1 m | 20: +6.0 % → 61; 40: +3.5 % → 27; 80: +1.7 % → 7.0; 320: +0.3 % → 0.54 |
| loam from −10 m | 40: +8.6 % → 362; 80: +4.3 % → 64; 160: +2.0 % → 12.9 |
| silt from −1 m | 40: +7.0 % → 12.0; 80: +3.1 % → 6.5; 320: +0.5 % → 0.77 |

The independent review measured, on a silt column from −5 m with the earlier warning silent, infiltration too high
by +78 % (10 cells, 4 steps), +37 % (20 cells, 4 steps), +44 % (20 cells, 20 steps) and +19 % (40 cells, 20 steps):
few time steps hide the front as well. So no front warning is raised. `front_resolution` and
`front_conductivity_ratio` stay as reported numbers, and the document summary of a run that takes water into
unsaturated soil says that front resolution is not judged. The recommended check is the same run on a mesh refined
once across the front with the steps halved.

### Air entry (`air_entry_head`)

The gates were registered before the code (`tests/galerkin/test_richards_air_entry.py`; the clay is Carsel–Parrish's,
the Celia soil is C1's).

| Gate | Check | Bound | Measured | Verdict |
|---|---|---|---|---|
| AE1 | θ, K and C at 11 heads straddling `h_s`, for the clay at −2 cm and the Celia soil at −2 and −0.1 cm, against a 50-digit evaluation of the printed form | 1e-12 relative; exact θs, Ks, 0 at `h >= h_s` | within 1e-12 at every head | met |
| AE2 | C and dK/dh against central differences | 1e-7 | within 1e-7 | met |
| AE3 | continuity one ulp below `h_s` | 1e-14 of Ks and θs | within | met |
| AE4 | dK/dh bounded below `h_s` (clay) | finite, at most the left limit 19.7107244 Ks/m | holds | met |
| AE5 | `h_s → 0⁻`: `K_air/K − 1` against `S_c^(-l) N(S_c)^(-2) − 1`, decreasing | 1e-12 relative | clay within 7e-16 at every `h_s`; Celia within 2.3e-13 at −1e-4 m but 2.2e-11, 1.5e-9, 8.2e-8 and 3.9e-6 at −1e-6 to −1e-12 m | **registered, not met** (Celia, `h_s` ≤ −1e-6 m) |
| AE6 | the default: absent, None, 0.0 and −0.0 | bit-identical | bit-identical | met |
| AE7 | the review's clay from −3 m with `h_s` = −2 cm at 20/20, 40/20 and 40/200 cells/steps, and at 5–640 cells with 480 steps | completes; M1 ≤ 1e-9; no NumPy message | completes everywhere (31.1, 30.6, 30.9 mm; 34.6 to 30.47 mm on the series) | met |
| AE8 | mesh convergence of AE7 | differences fall from N = 40 to 320; `|I(320) − I(640)|` ≤ 1 % | they fall; 0.04 %; observed order 1.82 | met |
| AE9 | Picard, and `h_s` = −1 and −4 cm | reported | Picard completes (30.95 mm, M1 1.6e-11); 29.3 and 33.3 mm | reported |
| AE11, AE12 | rotation by 30°; determinism | 1e-9; bit-identical | within; bit-identical | met |
| AE13, AE14 | the document route with `"-2 cm"` and `"-0.02 m"` | bit-identical to the engine | bit-identical | met |
| AE15–AE17 | refusals; the hint; the saturated start at `h_s` | as registered | as registered | met |

AE5's bound is not attainable in double precision once the excess is small: `K_air/K − 1` (6.7e-6 and less for the
Celia soil at −1e-6 m and below) carries the rounding of two doubles, about eps over the excess. The gate on printed
numbers of the two papers (AE10) is not registered, because neither was read.

**The dry end (post hoc).** AE1 found that amendment 3's exact evaluation of `1 − Se^(1/m)`, as
`n log a − log1p(a^n)`, cancels for a dry soil (`a >> 1`): 1.3e-10 relative in K at h = −100 m for the Celia soil.
It is now `−log1p(a^(−n))` for `a > 1`, within 4e-16 of a 50-digit K from h = −0.01 to −1e4 m.

### Fault injections

Each fault was applied in a scratch copy of the engine and the gate it targets was run. These results are from the
engine after amendment 2 and replace the first run's; every factor is the first run's, apart from I6 on SP1, whose
refusal is now the named one.

| Id | Fault | Gate | Result |
|---|---|---|---|
| I1 | head form `C(h)(h^{n+1} − h^n)` | M1 ≥ 1e6×; C1 ≥ 1e6× | M1 0.74 (7e8×); C1 0.27 (3e7×) |
| I2 | Mualem square → 1 | C2 front ≥ 10×; VG | front 80.75 cm (101×); K off by 2.2e3 |
| I3 | gravity sign reversed | SY ≥ 10×; FD; C2 | SY 35×; FD 3.1 m; front 28.61 cm (73×) |
| I4 | consistent mass in the Celia run | MON ≥ 1e6× | undershoot 0.216 m (2e8×) |
| I5 | seepage held at h = 0 | SP1 (b) ≥ 1e6×; SP2 (d) | first step takes in 14.2 times the top flux, inflow on 198 steps (5e8×); SP2: 24 active nodes take water in |
| I6 | seepage face always no flow | SP1 (c); SP2 (d) | SP1: caught, by a refusal; no factor (once the column saturates the step has no outflow and is singular: `RichardsConvergenceError` at t = 675420.6 s, about 19.9 units, after 8 halvings); SP2: 6 inactive nodes above 1e-7 m (up to 0.047 m) |
| I7 | one Picard iteration per step | M1 ≥ 1e3× | M1 0.93 (9e8×) |
| I8 | Gardner `theta` with `e^(alpha h/2)` | TR3 ≥ 10× | 21× |
| I9 | `gamma_2` without `lambda_k²` as the TR3 reference | TR3 ≥ 10× | that series has no real head at 480 of 1089 nodes at 0.2 tau (382 at tau), so TR3 has no finite value; in K/Ks its L2 gap is 17.6 against 5.5e-4 |
| I10 | element `K` from one corner node | LAY ≥ 10× and order | 3.41e-3 m (34×); order 1.01 |
| I11 | one soil per interface node | LAY-W ≥ 10× | 4.0e-3 (40×) |

### Departures from the registered text

- The soil classes take keyword-only registry names (`van_genuchten_alpha`, `van_genuchten_exponent`,
  `gardner_alpha`, `saturated_hydraulic_conductivity`) and their functions a keyword `pressure_head`; the flux
  argument is `inward_volumetric_flux`. The units convention of the public API needs registry names, keyword-only.
- `specific_storage` and `head_tolerance` default to `None` (0 and 1e-8 m): a dimensional default is refused by the
  same convention.
- A steady solve with a free-drainage tag and no head or seepage tag is accepted: free drainage fixes the level
  through `K(h)`, and FD needs it.

## Limits

- 2D planar, isotropic scalar `K`, no hysteresis and no air entry. For `n < 2`, `dK/dh` is unbounded as `h → 0−`
  (Ippisch et al. 2006). For the clay with `n = 1.09`, Newton is refused at some resolutions (amendment 3:
  registered, not met); an air-entry form of the law is the proposed remedy and is not offered.
- Elastic storage only where `h > 0`.
- Arithmetic-mean element `K`: dry fronts on coarse grids run fast.
- Monotonicity holds on non-obtuse meshes in the tested regime; where `alpha h_e` is large the gravity term can
  break it, and that is not tested.
- Ponding is not modelled: flux tags force the given flux, and the infiltration warning says so where a head rises
  above `10 × head_tolerance` on an upward-facing infiltrating edge.
- Front resolution is not judged: a mesh or a time step too coarse across a wetting front can overestimate the
  infiltration by tens of percent with no warning (amendment 3). Compare with a refined run.
- An outward flux is refused where it drives its edges below −150 m: there is no switching atmospheric boundary.
- At a node shared by a seepage tag and a prescribed-head tag only the total of the two rates is accurate.
- The seepage rule is node by node and the exit point is mesh dependent (SP2s).
- Backward Euler only, first order in time (SYt, TR4). Modified Picard can fail to converge for a strong flux into
  dry soil (VG2D) and for ordinary infiltration into loam, silt and clay (amendment 3); the step is then halved.
- The Celia comparison is code-to-code (C2). Its record is labelled different-discretization, which is usually
  report-only; C2 is gated because its bounds were registered before the run.
