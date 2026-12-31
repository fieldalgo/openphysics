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

As a JSON document, the same engine is the type [`flow.richards2d`](../simcase/richards2d.md). On a 3D tetrahedral mesh,
with the same soils and rules, see [`galerkin.richards3d`](richards3d.md).

```python
from galerkin.richards import (AtmosphericBoundary, ExponentialGardner, VanGenuchtenMualem, solve_richards,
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
  (example −0.02 m). Registered before its code: a refusal also names it where Newton stalled (the last head update
  below 1e-6 m) with a free node within 0.05 m of saturation in a soil with `n < 2` and no air entry. Loam beside clay
  loam under rain on 0.1 m elements (`n` 1.56 and 1.31) stopped so with the residual 6e9 times its rounding, and
  converged with −0.02 m; a refusal cut off by the iteration limit while Newton still moves gets no such hint. Each class has `water_content(pressure_head=...)`, `conductivity(pressure_head=...)` and
`capacity(pressure_head=...)` (`C = d theta/dh`, 1/m).

## Inputs

| Argument | Meaning |
|---|---|
| `soil` | One soil, or `{region name: soil}` matching `mesh.region_names` exactly. A node on a soil interface stores each side's water with that side's law. |
| `gravity_direction` | Required: a `(2,)` unit vector (to 1e-12), for example `(0, -1)` when y is up, or `(0, 0)` for no gravity. |
| `time` | `solve_richards` only: increasing instants in s (at least two). Each interval is one backward-Euler step. |
| `initial_pressure_head` | m: a scalar, `(N,)` at the nodes, or a callback `(points)`. For `solve_steady_richards` it is the guess (default: the mean prescribed and held head; where only free drainage sets the level, the unit-gradient state, [below](#free-drainage-default-guess); else 0). |
| `prescribed_pressure_head` | `{tag of mesh.boundary_edges: m or callback (points[, t])}`, held at the tag's nodes at the end of every step. |
| `inward_volumetric_flux` | `{tag: m/s, a callback (points, outward_normals[, t]), or an object with integral(points, outward_normals, t0, t1)}`, positive into the body. An outward flux that drives a node of its edges below `EVAPORATION_HEAD_LIMIT` = −150 m raises `RichardsConvergenceError` (the soil cannot supply it; amendment 3). Each step takes the flux's **mean over the step**: exact through `integral` when the object has it, else 3-point Gauss–Legendre in time for a callback of `t` (exact for polynomials of degree 5 or less within a step); a constant or a callback without `t` is taken as it is. It is applied whatever `h` becomes: ponding is not modelled (the infiltration warning below). `max_flux_tag_head` reports the largest head on each such tag. |
| `free_drainage` | Tags with `grad h . n = 0`: the outward flux is `K(h) g_hat . n`, integrated with the nodal `K`. A tag with an edge facing against gravity is refused. |
| `seepage_face` | Tags whose nodes are held at `h = 0` while they seep and carry no flow otherwise (the rule below). A node that is also on a prescribed-head tag keeps the prescribed head. |
| `atmospheric_boundary` | `{tag: AtmosphericBoundary(...)}`: a potential flux (rain or evaporation) applied while the soil can take or give it, with a ponding and a critical pressure head ([below](#atmospheric-boundary-and-water-level)). |
| `water_level_elevation` | `{tag: z_w in m, or a callback (t)}`: a free water surface at the elevation `z_w` along `−g_hat` from the coordinate origin (signed: negative below it); the tag's nodes below it are held at `h = z_w − z`, the others follow the seepage rule ([below](#atmospheric-boundary-and-water-level)). |
| `specific_storage` | `S_s` in 1/m, `>= 0`, scalar or region table; `None` is 0. |
| `mass` | `"lumped"` (row sums, the default) or `"consistent"` (not monotone; for the saturated equality with `porous_flow`). |
| `nonlinear_solver` | `"newton"` (the exact Jacobian of the same residual, with backtracking; the default from amendment 3) or `"picard"` (modified Picard). `dK/dh` is taken as 0 where it is not finite. The steady solver always uses Newton. |
| `head_tolerance`, `residual_tolerance` | The stopping rule (below); `None` is 1e-8 m, and the default residual tolerance is 1e-10. |
| `iteration_limit`, `step_halvings`, `seepage_passes` | 100, 8 and 20 by default: a step that does not converge, or whose seepage and atmospheric nodes do not settle (they share `seepage_passes`), is solved again as two half steps, recursively, at most `step_halvings` times; then the solve is refused with the time and the last residual. Each substep takes the flux mean over its own interval. |
| `step_check` | `solve_richards` only, `False` by default: `True` solves the run again with every step halved, returns that run and estimates its time-step error ([step check](#step-check-step_check)). |
| `continuation_steps` | Steady only, 4 by default: equal fractions of the fluxes and atmospheric potentials (not their limits) and of `(h_data - h_guess)` at the prescribed heads and held water-level nodes, each solved by Newton from the last. |

A tag takes one kind of condition, and two tags may not hold one mesh edge under flux, drainage or seepage data,
nor a flux an edge of a prescribed head (it would add up there, or have no effect). Prescribed heads stay at the end
of each step (backward Euler). Untagged exterior edges carry no flow. Shared corners follow the
[`porous_flow`](porous_flow.md) rule: two prescribed values at a node must agree, and a row's residual is shared
equally among the tags that prescribe it.

## Atmospheric boundary and water level

Registered before any code (the atmospheric registration of the engine, sections 1 to 15, with its amendment 1 after
the probes, section 16); its gates are in [Validation](#the-atmospheric-boundary-and-the-water-level).

```python
top = AtmosphericBoundary(potential_inward_volumetric_flux=q,      # m/s, rain > 0, evaporation < 0
                          critical_pressure_head=None,             # m; None is -150
                          ponding_pressure_head=None)              # m; None is 0
r = solve_richards(mesh, ..., atmospheric_boundary={"top": top},
                   water_level_elevation={"left": 1.0, "right": 0.2})
```

**The atmospheric condition.** `AtmosphericBoundary` is keyword-only and frozen. The potential takes the forms of
`inward_volumetric_flux` (a constant, a callback `(points, outward_normals[, t])` or an object with `integral`; a
steady solve takes the forms without `t`), per unit length of the boundary and normal to it, and each step takes its
step mean. The limits are `−1e4 ≤ critical_pressure_head < 0` (default `CRITICAL_PRESSURE_HEAD` = −150 m, a document
value; by the Kelvin relation about 0.989 relative humidity at 20 °C) and `0 ≤ ponding_pressure_head ≤ 0.1` m
(default 0). With `b_i` the step mean of the potential load at node `i` and `R_i` the full residual row, the water
that enters there is `a_i = b_i + R_i`, and each node of the tag (but its prescribed-head nodes) is in one of three
states:

| State | Head | Flow |
|---|---|---|
| flux (0) | `h_crit ≤ h_i ≤ h_pond` (the lower limit only where `b_i < 0`) | `a_i = b_i` (a free row) |
| ponded (1) | `h_i = h_pond` | runoff `−R_i ≥ 0`: the water that does not enter, removed at once |
| limited (−1) | `h_i = h_crit`, `b_i < 0` | `0 ≤ R_i ≤ −b_i`: the evaporation the soil cannot supply (the evaporation deficit), with no water drawn into the soil |
| limited, dry (−1) | free, `h_i < h_crit`, `b_i < 0` | no flow; the deficit is the whole potential `−b_i` (post hoc, review) |

- Initially a node is ponded where `h ≥ h_pond`, else limited where `h ≤ h_crit`, else flux. States carry over from
  step to step; at the start of each step and substep (and each steady continuation step) a limited node whose
  potential no longer takes water out (`b_i ≥ 0`) becomes flux.
- After every iterate a flux node above `h_pond + 10 × head_tolerance` becomes ponded at `h_pond`, and one below
  `h_crit − 10 × head_tolerance` where `b_i < 0` becomes limited at `h_crit`; an iterate that switches a node is not
  tested for convergence. A dry node rises back to `h_crit` (held) once its head is above `h_crit + 10 × head_tolerance`.
- Post hoc (review): holding a node at `h_crit` where the soil is drier than `h_crit` would draw water into the soil
  from an evaporating surface (6.3e-10 m²/s on the review's case, the deficit larger than the potential). Such a node
  is dry: free, its potential load taken off its row, so the surface gives nothing and the whole potential is the deficit.
  It is reported as limited (−1). Gate AE6.
- After convergence, a ponded node with `R_i > 10 rb` and a limited node with `R_i < −10 rb` are released to flux,
  and a limited node with `R_i > −b_i + 10 rb` becomes dry, together with the seepage releases, and the step is solved again (`rb` the residual clause's bound as a rate,
  below). A pass that releases no node ends the step; seepage, water-level and atmospheric nodes share
  `seepage_passes`, and the refusal says `the seepage and atmospheric nodes did not settle in N passes`.
- With `q = 0` and `h_pond = 0` the condition is the seepage face (AS1). A surface that takes rain where it is
  unsaturated and seeps where it is saturated is one atmospheric tag: its exfiltration is runoff.
- The step scale `S` of the stopping rule and of the mass balances adds `|runoff| + |evaporation deficit|` of each
  atmospheric tag. Neither the infiltration warning nor the −150 m evaporation refusal applies to an atmospheric tag.
- **No surface storage and no run-on:** water above the surface is not stored (`h_pond` is a head limit, not a
  depth) and runoff leaves at once; it is not routed to the nodes downslope.

**The water level.** `water_level_elevation={tag: z_w}` holds the tag's nodes whose elevation `z = −g_hat · x` is at
most `z_w + WATER_LEVEL_TOLERANCE × max(the mesh's height range, its largest |coordinate|)` (`WATER_LEVEL_TOLERANCE`
= 1e-12: rounding of rotated coordinates must not move a node at the level between the sets; amendment 1) at
`h = z_w − z`, as prescribed-head rows with the porous-flow sharing rule. Its other nodes follow the seepage rule
under the same tag. A level is a constant or, transient, a callback `(t)` read at the end of each step; a node that
leaves the held set starts its step active if its head is `≥ 0`. A face wholly below the level is a hydrostatic head;
a face that rises above it has its seepage face above the level, and above a pool its nodes stay inactive (no flow)
while `h < 0`. A level outside the body's height range (the smallest and largest node elevation, inclusive) is
refused and the message names the range.

**Corners.** A prescribed-head node or a held water-level node keeps its held value and is not in the atmospheric
set. At a node shared with a seepage face or a water-level tag the atmospheric rule governs, and it is refused unless
`h_pond = 0`. Two atmospheric tags at one node must have equal limits. A flux or free-drainage tag may meet an
atmospheric tag at a node; an atmospheric tag shares no edge with another condition, and a water level no edge with
a flux, drainage, seepage or atmospheric tag. A held water-level node on a prescribed-head tag must be given the
same head.

**Steady solves.** The rule runs within each continuation step. When a step fails while an atmospheric node whose
potential takes water out is still flux, the refusal adds that the evaporation potential may exceed what the soil can
supply above `critical_pressure_head`, with the head it had reached and the `iteration_limit`, and that Newton then
lowers the surface head slowly towards it; a larger `iteration_limit` or a transient run to the steady state may
converge (the AE3 columns need up to 825 iterations; AE3 passes `iteration_limit=1000`).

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
| `step_check` | `None`, or with `step_check=True` the report of the [step check](#step-check-step_check) (read-only) |
| `potential_inflow_rate_per_depth`, `runoff_rate_per_depth`, `unmet_evaporation_rate_per_depth` | `{atmospheric tag: (S+1,)}` m²/s: the step mean of the potential over the tag's edges, the sum of `−R_i` over its ponded nodes, of `R_i` over its held limited nodes and of `−b_i` over its dry ones (shared equally at a node of two atmospheric tags). The tag's `outward_flow_rate_per_depth` is `−(potential − runoff + deficit)`, the water that crosses the soil boundary |
| `cumulative_runoff_per_depth` | `{atmospheric tag: (S+1,)}` m², the sum of `dt × runoff` (transient only) |
| `atmospheric_nodes`, `atmospheric_state` | `{tag: (n,)}` nodes (the tag's but its prescribed-head nodes) and `{tag: (S+1, n)}` int8: 0 flux, 1 ponded, −1 limited (0 while a water level holds the node) |
| `seepage_outflow_rate_per_depth` | `{water-level tag: (S+1,)}` m²/s: the part of the tag's outward rate through its active seepage nodes; its seepage nodes are in `seepage_nodes` and `seepage_active` |
| `water_level_nodes`, `water_level_held` | `{tag: (n,)}` the tag's nodes and `{tag: (S+1, n)}` bool, true where the level holds the node |

`SteadyRichardsResult` has the same fields without the time axis, plus `balance_residual` (the sum of the tag
rates over the sum of their absolute values) and the total Newton `iterations` (those of the attempt that converged:
a failed attempt with the near-saturation step, or from another start, is not counted); its `infiltration_head` is a
float per tag.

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

## Step check (`step_check`)

Backward Euler is first order in time, and a run on too few steps can be wrong by tens of percent while its water
balance closes to rounding. `solve_richards(..., step_check=True)` estimates that error. It solves the run at the
asked-for steps and again with every interval halved (the midpoints inserted), returns the halved run (its `time`
holds the midpoints, and its iterations, substeps and warnings are its own), and attaches a report in
`RichardsResult.step_check` (`None` when the check is off). Off, the engine is unchanged bit for bit (SC4 below).
The check costs about three times the work of the run (the run, and a run on twice the steps).

The estimate of a quantity is the largest, over the asked-for instants, of `|Q_dt − Q_dt/2|`, divided by the halved
run's largest change of `Q` over those instants. The quantities are:

- the stored water of each region (`stored water [name]`);
- the cumulative inflow of each tag that takes or gives water (`cumulative inflow [tag]`);
- the depth, along `g_hat`, of the centroid of the water added since the start (`added water's depth`); 0 at an instant
  whose added water is at most `STEP_CHECK_ROUNDING` = 1e-10 of the stored water, which is rounding.

A quantity whose change is below `STEP_CHECK_FLOOR` = 0.01 of the run's largest water change has no verdict. The
depth needs a stored change of at least 1 % and a change of its own of at least `STEP_CHECK_DEPTH_FLOOR` = 0.01 m.
When the largest estimate exceeds `STEP_CHECK_LIMIT` = 0.03, `warnings` gains a sentence that starts with
`STEP_CHECK_SENTENCE`. It names the quantity and the estimate, and advises `ceil(n × estimate / 0.015)` steps of the
run asked for (`STEP_CHECK_ADVICE` = 0.015). The check then halves those steps again. The sentence also says that the
estimate is not a bound: where drainage offsets the added water, the error of the added water's depth can be several
times its estimate. The sentence says "estimated
error", never "wrong": on the development runs it fired on 13 of 80 good runs (16 %).

| Report key | Content |
|---|---|
| `steps_asked`, `steps_solved` | `n` and `2n` |
| `limit`, `advice_target` | 0.03 and 0.015 |
| `estimates` | `{quantity: estimate}`, or the reason it has no verdict |
| `largest_estimate`, `advised_steps` | the largest estimate (or `None`), and the advice when it exceeds the limit (else `None`) |
| `intervals_halved_as_far_by_the_run` | how many intervals the run at `n` steps halved itself at least as far as the check does |
| `same_step_shares` | `{quantity: share}`: the share of the quantity's change (the sum over the asked-for intervals of its change's size) in those intervals |
| `not_judged` | `None`, or why there is no estimate |

Every quantity above its floor is estimated, and one estimated above 3 % is judged and warns whatever else holds:
two runs that far apart are evidence (the warning first, second amendment after review, below). A quantity estimated
at or below 3 % has no verdict, and its estimate is the reason, when more than `STEP_CHECK_SAME_SHARE` = 0.05 of its
change falls in intervals that the run at the asked-for steps halved itself as far as the check (there the two runs
take the same steps and compare nothing), or when fewer than 4 steps are asked for; a quantity under its floor has
none either.
`warnings` then gains one sentence that starts with `STEP_CHECK_NOT_JUDGED`: the names of those quantities, the most
common reason, and one advice (compare with a run on smaller fixed steps), beside the warning if one is raised; each
quantity's own reason is in `estimates`. The largest estimate and the warning are taken over the other
quantities only.

There is no estimate at all, and the sentence says why, when:

- the run at the asked-for steps is refused: the halved run is returned, with the refusal in the sentence;
- fewer than `STEP_CHECK_MIN_STEPS` = 4 steps are asked for and nothing warns: on so few steps both runs can give
  the same steady flow, and their difference says nothing (after review; 3 at first, then 4, set after seeing a
  three-step run whose bottom outflow was about 13 % off with an estimate of 0);
- every quantity is below its floor (a body at rest, for example), or has no verdict;
- the run at the asked-for steps halved every interval itself at least as far as the check (its substeps are at
  least those of the two halved intervals together): the two runs then solve the same steps, and their difference
  says nothing about the error. This rule and a floor of `1e-10` of the stored water for rounding were added while
  writing the code (post hoc, after the registration): without them a body at rest and a run halved everywhere gave
  an estimate of 0.

If the halved run is refused, the call raises `RichardsConvergenceError`. The heads are not judged: only the three
kinds of water quantity above. `solve_richards_3d` and `solve_richards_solute` refuse `step_check` with a
`ValueError`: the check is registered and gated for the 2D engine only, and the transport would need its own
quantities and gates.

The thresholds were chosen on development data before the held-out run and are frozen: 0.03 missed no bad run and
no bad quantity there (bad: error above 5 %; 11 bad runs), with false alarms on 13 of 80 good runs and 21 of 528
good quantities; 0.04 and 0.05 gave 7 and 4 false runs. The estimate's effectivity (estimate over error) on the bad
quantities was 1.01 to 2.14; on a sweep at 6 steps the minimum was 0.37, the 10th percentile 0.62 and the median
0.98, and at 24 steps 0.59, 0.81 and 1.07. The held-out results are in [Validation](#the-step-check).

## Refusals

Text, units strings and non-NumPy values are refused (`TypeError`). `ValueError` is raised for: a mesh that is not
a `galerkin.mesh.Mesh`; region tables that do not match; soil parameters out of range (a soil of another type is a
`TypeError`); a gravity direction that is not unit or zero; unknown tags, a tag under two kinds, shared corners with
different heads and a free-drainage tag facing up; `element_order` other than 1 and any `time_integration`; an unknown
`mass` or `nonlinear_solver`; a time grid that is not increasing or has fewer than two instants; a non-finite initial
head; a steady solve with no prescribed-head, seepage, free-drainage, atmospheric or water-level tag; a transient solve that starts saturated
with `S_s = 0` and no head or seepage data; two tags that hold one edge under flux, drainage or seepage data, and a
flux on an edge of a prescribed head (the message names both tags). The atmospheric boundary and the water level
add (`TypeError` for a value of the wrong type or text): an `atmospheric_boundary` value that is not an
`AtmosphericBoundary`; a potential that is not a finite number, a callback or an object with `integral`; limits out of
range or not finite; an atmospheric or water-level tag under two kinds or sharing an edge as above; two atmospheric
tags with different limits at a node; an atmospheric node shared with a seepage or water-level node with
`h_pond ≠ 0`; a held water-level node and a prescribed head with different values, or two levels that hold a node at
different heads; `mass="consistent"` with an atmospheric tag (the rule and the comparison with a held head rest on
lumped storage); a water level with `gravity_direction (0, 0)`, a level that is not finite, outside the body's height
range, or a callback that does not return a finite scalar; a steady solve with a time-dependent potential or level.

A solve that does not converge raises `galerkin.richards.RichardsConvergenceError`, a subclass of `ValueError`, so
code that catches the refusals above still catches it: a transient step that still fails after `step_halvings`
halvings (`solve_richards: the step to t = … s failed after … halvings: …`, with the time and the last reason), and a
steady continuation step with no converged solution (`solve_steady_richards: no converged solution at continuation
step … of …: …`), and an outward flux that drives its edges below −150 m (`… the soil cannot supply that
evaporation …`; the error's `evaporation_tag` names the tag, the step is not halved for it, and the message
suggests `atmospheric_boundary`, which holds the surface at `critical_pressure_head` instead). Under Picard the transient message adds that `nonlinear_solver="newton"` may converge; the solver
is not switched automatically. When the body has no outlet (no prescribed-head, seepage or free-drainage tag) and a
flux tag, the transient message adds how full the body is at the start of the failing step against its water at
saturation (`h = 0` everywhere): from `CLOSED_FULL_FRACTION` = 99 % on it says `the body is full and has no outlet`
(post hoc: rain above `K_s` into a closed column failed with only the iteration count). A steady refusal with a flux
tag that takes water out adds that the soil may not be able to supply that evaporation (post hoc, review 6: 3 mm/day
out of a 1 m silt column over a water table, above the 1D limit of 1 to 1.5 mm/day, read like a solver setting).
Where only free drainage sets the level and more water enters than the drains can let out by gravity (the net
inflow above `Σ K_s (ĝ·n) L` over the free-drainage edges, each with the soil of its element; no atmospheric tag), no
steady state exists: `solve_steady_richards: no steady state exists: more water enters … than the free-drainage edges
can let out by gravity …`, before Newton, saying that no start or other setting changes that (post hoc, review E1: it
compared with the largest `K_s` in the body, so a drain in a less conductive layer was refused after Newton with advice
that cannot help). When Newton fails from the free-drainage default guess, the solve tries the old default `h = 0`
once before refusing, and the refusal names both starts and suggests an `initial_pressure_head` such as −1 m (post hoc,
review E2: rain near or above `K_s` that `h = 0` solved was lost). A steady refusal from the free-drainage default
guess whose state lies within 0.05 m of saturation in a soil with `n < 2` and no air entry says so and advises
`air_entry_head` or `solve_richards` from a drier state.
A steady solve on a mesh of separate bodies refuses a body that no prescribed head, seepage face, free drainage,
atmospheric boundary or water level touches, naming a node of it (post hoc, review of the 3D engine: any level solves
such a body, and the solve returned the level of Newton's path there with balance 0). When a steady solve with the
default guess fails on several bodies, its refusal says so and advises an `initial_pressure_head` such as −1 m (the
guess is made for the whole mesh). `galerkin.richards3d` does the same.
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
  where it is not finite. In a van Genuchten-Mualem soil with `n < 2` and no air entry, the step can be taken in `u`,
  with `h = −h0 (|u|/h0)^(1/(n−1))` for `−h0 < u < 0`, `h0 = 0.01/alpha` (`NEAR_SATURATION_SCALE`); below `−h0` the
  map is linear with the same slope, which does not change Newton's step, and `h = u` for `u ≥ 0`. K falls like
  `|h|^(n−1)` below saturation, about `|h|^0.09` for a clay. A step in `h` overshoots across `h = 0` about `1/(n−1)`
  times, and the line search then halves without end; in `u`, K falls about linearly. Only the step's map changes:
  the residual, the stopping rule and the converged heads are those of the law. A steady solve takes the step in `u`
  first and then in `h`, from each start, and a refusal reports the attempts in `h`. A time step takes it only where
  it has failed in `h` at the last halving, once before the refusal, so a run that completed before is unchanged bit
  for bit (post hoc, see [the near-saturation step](#the-near-saturation-step)). A run that would be refused now
  halves its failing step to the last depth before the refusal or the retry, so it can take far longer to end: in a
  review's 120 transient cases one refusal went from 6 s to 113 s, still refused, at a later time.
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
  inactive and the step is solved again from there. That bound is the one of the stopping rule above, its floor
  included: the threshold is `10 × max(residual_tolerance × S, FACTOR × eps × A) / dt` (the engine
  registration's 12.3 named only `residual_tolerance` times the rate scale; this is what runs). The atmospheric and
  water-level nodes join the same pass loop ([above](#atmospheric-boundary-and-water-level)). The rule is node by node (Scudeler et al. 2017 discuss the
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
| 15.1 | the review's infiltration: 2 m column, `h = 0` on top, free drainage, 12 h, Carsel–Parrish loam from −10, −3 and −1 m, silt from −1 m, clay from −3 m, at 20/20, 40/20 and 40/200 cells/steps, default solver | completes; M1 ≤ 1e-9; no NumPy message | 14 of 15 complete, M1 ≤ 1e-9 each; clay at 40/200 refused at t = 12521 s (residual 4.2e-9 against 7.7e-16). Since [the near-saturation step](#the-near-saturation-step) (post hoc): 15 of 15, clay at 40/200 23.72 mm, M1 7.6e-14 | **registered, not met** (clay 40/200); met post hoc |
| 15.2 WF2 | the front warning on the probe table (silt from −5 m, 10–640 cells; loam from −1 m, 5–320 cells; 480 steps) | fires exactly on the runs more than 5 % off the reference | fires on all 7 runs above 5 % (ratios ≥ 448), silent on all 7 at or below (ratios ≤ 255) | met (calibration) |
| 15.2 WF3 | held out: loam from −10 m, silt from −1 m, clay from −3 m, 5–160 cells | fires exactly above 5 % | 9 of 18 wrong under the first rule of 15.1: silt from −1 m missed at +57, +29, +14 and +7 % (its ratio cannot pass about 99); fires within 5 % on loam at 80 and 160 cells and clay at 10–40 cells. Under the exact K: 7 of the 14 completed runs wrong (the same silt and loam runs, and clay at 10 cells); clay at 20–160 cells refused. Since the near-saturation step (post hoc) clay completes at 5–160 cells (+18.9, +2.2, −2.0, −2.0, −1.6, −1.0 %; ratios 1443, 1308, 937, 422, 130, 44): 9 of the 18 runs wrong (the same silt and loam runs, and clay at 10, 20 and 40 cells), none refused | **registered, not met** |
| WF (silence at nz = 100) | amendment 2's WF case under the new measure | silent | fires: ratio 4.3e4 (3.9e6 at nz = 10) | **registered, not met** |
| 15.3 EV | silt column 0.5 m from −1 m, 5 mm/day out of the top for 5 days; 0.1 mm/day for 1 day | refused before day 5, naming the tag; the small one runs | refused, naming `top`; the small one runs above −150 m | met |
| 15.5 | Newton as the default; Picard on the review's cases | Picard stays available and its refusal names Newton | Picard refused on 12 of 15 (no convergence in 100 iterations at the full step) | met |

**The floor, then exact K (post hoc).** The registered fix added the rounding of K, over one rounding of `Se`, to the
stopping floor. Under it every review case completed, but clay's M1 was 3.2e-6 against 1e-9, so it was replaced.
The cause was in the evaluation: `1 − Se^(1/m)` cancelled near saturation, so for `n < 2` the computed K stayed at
`Ks` and then jumped by about `eps^m` (5 % for clay). It is now evaluated exactly as `a^n/(1 + a^n)`, and the
floor of amendment 2 is unchanged. Under the exact K the clay with `n = 1.09` is refused at some resolutions, because
K falls by about 13 % between `h = 0` and −1e-10 m. Every refusal is loud. At 480 steps clay completes at 5, 10,
320 and 640 cells and is refused at 20 to 160. Since [the near-saturation step](#the-near-saturation-step) (post hoc)
it completes at all of them. The front measure of amendment 2 (`front_resolution` above 0.5) is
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

### Free-drainage default guess

Registered before the code, with the review's amendment (`tests/galerkin/test_richards_drainage_guess.py`, 3 s on one
thread). Before it, `solve_steady_richards` started at `h = 0` where only free drainage sets the level, where a
saturated soil gives Newton no derivative of `K`: 25 of 25 columns of five Carsel–Parrish soils under 0.001 to 0.9
`K_s` were refused. The default now applies with a free-drainage tag and no prescribed head, seepage face or water
level. Let `Q` be the net prescribed inflow, outward fluxes included, plus the positive part of each atmospheric
potential, and `D = Σ (ĝ·n) L` over the free-drainage edges. If `Q > 0` and `D > 0`, each node starts at the head
where `K = q̄ = Q/D` in its soil: the unit-gradient state, exact for a uniform column. A soil that `q̄` reaches starts
at `K = DRAINAGE_GUESS_CAP K_s` (0.99), never at 0. Where soils meet, the node takes the smaller head. Otherwise the
old default stays.

| Gate | Check | Bound | Measured | Verdict |
|---|---|---|---|---|
| G1 | 21 columns (every soil at 0.001–0.5 `K_s`, sand at 0.9) against `K(h*) = q` by the test's own inversion | ≤ 1e-10 m | ≤ 6.8e-14 m (20–26 iterations) | met |
| G2, G2b | the 4 columns at 0.9 `K_s` with `n < 2`; `solve_richards` from −1 m as advised (loam) | refused with the advice; ≤ 1e-9 m | refused with the advice; 2.7e-16 m | met; since the near-saturation step the silt loam, clay loam and clay columns reach `h*` (≤ 1e-10 m, as G1) and loam stays refused |
| G3–G5, G10, G11 | tilted gravity, layered columns, atmospheric rain, rain on 20 % of the top, a clay loam block below `q̄` | ≤ 1e-9 m of the run from −1 m; balance ≤ 1e-12 | ≤ 7.8e-16 m; ≤ 5.7e-14 | met |
| G6, G7, G7b | a seepage face; `Q = 0` and `Q < 0`; drainage on side faces only (`D = 0`) | the old default, bit for bit | bit for bit | met |
| G12 | `q̄` above every `K_s`, no atmospheric tag | refused before Newton | refused | met |
| G13 (post hoc, review E2) | rain over free drainage near and above `K_s` (clay loam 6 and 8, clay 5 and 10, loam 0.95 `K_s`) | whatever `h = 0` solves, the default solves | the four review cases solve; loam refused from both starts, as from `h = 0` | met |
| G14 (post hoc, review E1) | sand over clay loam drained under the clay loam, inflow twice its `K_s` | refused before Newton, without advice | refused | met |

The four near-saturated columns were refused from every guess. Since the near-saturation step (post hoc) silt loam,
clay loam and clay reach `h*` to 1.9e-15, 3.6e-16 and 1.1e-14 m in 22, 20 and 17 iterations, on both kernels. Loam
stays refused, with head updates that grow to 7.9e3 m, as before the change: that is not the stall the step removes. As
the refusal advises, `air_entry_head = −0.02 m` or a transient run reaches them. In a probe made before the code,
`solve_richards` reached three of the four as given and all four with −0.02 m.

### The near-saturation step

Post hoc, after a CI run on the Haswell kernel refused G13's clay at 5 `K_s` on 6 × 40 cells (no convergence in 100
iterations, last head update 2.79e-9 m, residual 3.64e-7 against its bound 1.25e-16). Rain changes of 6e-16 m/s
moved the count between 4 and 228 iterations. The cause was in Newton, not in the rounding. The front passed through
nodes whose head is 0 to rounding, and on the two sides of 0 `dK/dh` is 0 or about 1e14, so the residual is nearly a
jump there. Newton overshot across `h = 0`, and the line search then either halved 30 times or gained one bit per
iteration. A Jacobian change (dK/dh set to 0 or to a chord within `0.001/alpha` or `1e-6/alpha` of saturation) was
tried first and left counts up to 89; the step map of [Numerics](#numerics) replaced it. Its first form had a kink in
the map at `u = −h0`, and from the start of every transient step it refused silt from −1 m at 640 cells. The form
here is smooth at `−h0`; a time step uses it only at the last halving, and a steady solve that fails with it is solved
again in `h` (the loam row below lost 9 and 11 runs without that).

| Check | Cases | Bound | Measured | Verdict |
|---|---|---|---|---|
| Rounding | the four review cases of G13 (clay loam 6 and 8 `K_s` on 4 × 30, clay 5 `K_s` on 6 × 40 and 10 `K_s` on 4 × 20), rain + 6e-16 k m/s for k = 0–199, OpenBLAS Haswell and Sandybridge | every run solves, in a similar number of iterations | 1600 of 1600 solve in 6 iterations each (before: 4–228, and 53 of 200 refused for the clay on 6 × 40 under Sandybridge) | met |
| Same heads | the same runs, where the code before solves | the heads of the law | at most 2.8e-12 m apart; across the two kernels at most 2.2e-16 m apart | met |
| Rounding | G13's loam at 0.95 `K_s` on 4 × 20, as above | no run that solved before is lost | none lost; 11 and 7 of 200 refused on the two kernels (before: 106 and 85), from 26 to 190 iterations (before: 29 to 293); heads at most 3.7e-14 m apart | met; not every run solves |
| Transient | the review's silt from −1 m, 40–640 cells, 480 steps | unchanged where it completed | the same infiltration, iterations and substeps | met |

Clay with `n = 1.09` and no air entry now completes where it was refused: 15.1's 40 cells and 200 steps (23.72 mm,
M1 7.6e-14, 335 substeps) and WF3's 20–160 cells at 480 steps. The G2 columns of silt loam, clay loam and clay reach `h*`.
The steady loam column of G2 stays refused: its head updates grow to 7.9e3 m, with or without the map, and that is
not the stall the map removes.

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

### The atmospheric boundary and the water level

`tests/galerkin/test_richards_atmospheric.py` (default, 46 to 52 s on one thread, of which about 8 s are the SP1
and SP2 engine runs it shares with `test_richards.py`) and slow cases in `tests/galerkin/test_richards_convergence.py`
(`slow`: AE4s 17.5 s, AS3 3.3 s, AW5 1.7 s, AW2s 5.7 s, AW3 3.3 s at 90 × 60 and 22.5 s at 180 × 120; and, moved
after the first run for the time budget of the default suite (post hoc, no bound changed), AP1s 13.5 s and AE4 and AP1
under Picard 4.2 and 6.9 s). The gates were registered before any probe and any code; amendment 1 (section 16)
reported the probes and set every bound left "to be probed" before the product code, and changed some gates openly
(listed there and below). The column G is Gardner, `alpha` 1 1/m, `Ks` 1e-5 m/s, `theta` 0.06–0.40, bottom `h = 0`,
top one atmospheric tag, a strip one element across; its time unit is 34000 s and `E*_max(L) = 1/(e^L − 1)` (G3).
The dam D is 2 × 1 m with levels 1.0 and 0.2 m (`Q_D` = 2.4e-6 m²/s), Gardner `theta` 0.05–0.40, 80 × 40. AM2 and
AM3 assemble the residual in the test (`tests/galerkin/richards_atmospheric_cases.py`), not through the engine.
Iteration counts are reported, not gated.

| Gate | Check | Bound | Measured | Verdict |
|---|---|---|---|---|
| AE1 | steady G, L = 2 m, `q = −E_max/2`, nz = 20, 40, 80, 160 | (a) every top node flux; (b) bottom inflow = evaporation ≤ 1e-10; (c) order of the max error against (G2), 80 → 160, ≥ 1.9; (d) max error at nz = 80 ≤ 2.2e-4 m | flux; ≤ 5.3e-12; 1.904; 1.703e-4 m | met |
| AE1 (c), registered rung | the order 40 → 80 | ≥ 1.9 | 1.896 (errors 6.339e-4 and 1.703e-4 m) | **registered, not met** |
| AE2 | steady G, `q = −2 E_max`, `h_crit` −5 m, nz = 20, 40, 50, 80 | (a) top limited at −5 m exactly; (b) AM3; (c) actual + deficit = potential ≤ 1e-12; (d) error against (G4) falling, order ≥ 0.9; (e) at nz = 80 ≤ 2.0e-3 | held; margins ≥ 5.3e8 rb; 0; +2.09e-2, +5.87e-3, +1.54e-3, orders 1.83, 1.93 (above (G4)); 1.538e-3 | met |
| AE3 | the flux limit (G3), `q = −2 E_max(L)`, L = 1, 2, 3 m, dz = 2.5 and 1.25 cm, `iteration_limit=1000` | `E/E_max − 1 ≥ 0`, order ≥ 0.9, at dz = 1.25 cm ≤ 0.041, 0.030, 0.027 | +3.260e-2, +2.362e-2, +2.144e-2; orders 1.035, 1.022, 1.020; slides 0.58, 0.16, 0.05 against 0.582, 0.157, 0.052 | met |
| AE4 | transient G from `h = −z`, `q = −2 E_max`, `h_crit` −5 m; nz = 50 (dt 1/100 unit, to 20 units) and nz = 100 (dt 1/400, to 0.25 units) | (a) max error against the Srivastava–Yeh series over T = 0.01 … 0.10 ≤ 6.0e-2 and 1.5e-2 m, order ≥ 1.8; (b) the first node switches in the step holding its forced crossing `t_d`, `|t_d − t*|` falls, others within 0.03 units; (c) one change per node, `h = −5` m from it; (d) at T = 20 within 1e-9 of AE2; (e), (f) released in the first step after rain 0.1 Ks or `−0.1 E_max`; (g) M1, M2 ≤ 1e-9 | `t*` = 0.1973585818; 4.694e-2, 1.221e-2 m, order 1.943; steps 21 and 80, `|t_d − t*|` 6.613e-3 → 1.665e-3, lags 0.02 and 0.01; held; 5.4e-14; released; M1 ≤ 7.9e-13 | met |
| AE4s | AE4 at nz = 100 to 20 units, with (c)–(g) (slow) | as AE4 | (d) 2.6e-13; M1 7.9e-13, M2 8.7e-13 | met |
| AE4 Picard | AE4 at nz = 50 under Picard (slow, post hoc) | as AE4; a refusal would be reported | same switching steps; M1 4.4e-11 | met |
| AE5 | Celia column from `h = −200` m (below `h_crit`), rain 0.1 Ks, 24 × 600 s | (a) no node limited from step 1; (b) `h` equal to the forced run ≤ 1e-12 m | released at step 1; within 1e-12 m | met |
| AE5b | post hoc (F-A7 passed AE5): the same column under rain 1e-6 Ks, whose surface stays below −150 m for 15 steps | as AE5 | flux; within 1e-12 m | met |
| AE6 | post hoc (review): the Celia column from `h = −200` m under evaporation 6 mm/day, 24 × 1 h | every top node limited; deficit = −potential and outward rate 0 to 1e-15 relative; `h` equal to a closed top ≤ 1e-12 × 200 m; M1, M2 ≤ 1e-9 | before the fix 7.4e-12 m²/s drawn in at step 1; after it 0 | met |
| AP1 | G from `h = −z`, rain 2 Ks; nz = 50 to 0.3 units and nz = 100 to 0.25 units; the nz = 50 run to 40 units with (c) is AP1s (slow, post hoc); and steady | (a) ponded in the step holding `t_d`, `|t_d − t_p|` falls; (b) `h_top = 0` exactly, runoff ≥ −10 rb; (c) at 40 units `max |h|` ≤ 1e-9 m, runoff = Ks w ≤ 1e-8; (d) steady ≤ 1e-10 | `t_p` = 0.2244915312; steps 23 and 91, 3.51e-3 → 8.85e-4; held, margins ≥ 2.8e7 rb; 3.9e-15 m, −3.9e-15; 2.3e-17 m, −1.1e-16 | met |
| AP1 Picard | AP1 at nz = 50 under Picard (slow, post hoc) | as AP1 | same steps; M1 7.9e-12 | met |
| AP2 | steady, `h_pond` 0.05 m | `h = 0.05 z/L`, infiltration `Ks (1 + 0.05/L) w`, both ≤ 1e-10 | 2.1e-15 m; 4.9e-15 | met |
| AP3 | the Celia column (WP case) atmospheric against `h = 0` held on the top | (a) `I_atm ≤ I_dir (1 + 1e-9)` every step; (b) `I_atm ≤ R t w`; (c) max `h` ≤ 1e-7 m; (d) no warning | −0.371 … −0.040; held; 0; none | met |
| AS1 | SP1 and SP2 (alpha 5, 10, 20) with the seepage tag atmospheric, `q = 0` | `h` ≤ 1e-12 m; ponded ⇔ active; rates ≤ 1e-12 | 0 m; identical; 0 | met |
| AS2 | D, alpha 10, steady, rain 0.05 Ks on the top | (a) AM3 and SP2 (d); (b) out − in = R L ≤ 1e-9; (c) Kirchhoff identity ≤ 5e-4, every top node flux; (d) exit point not lower than without rain | held; −1.1e-13; 1.77e-4; 0.325 against 0.300 m | met |
| AS3 | D under a pulse of 0.5 Ks for 2 h from the steady state without rain, 48 × 300 s (slow) | M1, M2, AM2 ≤ 1e-9; potential against the exact integral ≤ 1e-12; AM3; runoff 0 where none is ponded | 2.3e-14, 1.0e-14, 7.4e-14; 1.7e-16; held; 24 ponded steps | met |
| AW1 | SP2's dam with `water_level_elevation` left 1.0 and right 0.2 against the pool callbacks and a seepage tag | `h` ≤ 1e-12 m; discharge ≤ 1e-12; no left node above the pool active | ≤ 8.9e-16 m; ≤ 1.8e-15; none | met |
| AW2 | Charnyi's bracket on D, alpha 5, 10, 20 (80 × 40), and 40 (160 × 80, slow) | `Q ≥ Q_D (1 − 5e-4)`; `Q ≤ Q_D + Ks (H1 − H2)/(alpha L) + 5e-4 Q`; `Q − Q_D` falling in alpha | (Q − Q_D)/Q_D 0.165, 0.110, 0.065, 0.035 | met |
| AW3 | L 9, height 6, h1 6, h2 1.2 m, Ks 1e-6 m/s, alpha 4 and 10, 90 × 60 and 180 × 120 (slow), `Q_D` = 1.920e-6 m²/s (printed) | the bracket of AW2 | (Q − Q_D)/Q_D 0.0503, 0.0222 (90 × 60), 0.0503, 0.0223 (180 × 120); exit heights 2.0 and 1.9 m against the chart reading 1.8 m (reported) | met |
| AW5 | D with the right level rising 0.2 → 0.6 m over 10 × 600 s, then held 10 steps (slow) | AM3; M1, M2; every node below the level at `z_w − z` exactly | held; 2.1e-14; exact | met |
| AW6 (post hoc, review) | AW1's dam moved down by 1.5 m, levels −0.5 and −1.3 m (a level below the origin, as with y = 0 at the ground surface) | `h` and discharge as AW1 to 1e-12 | 2.1e-15 m; 7.7e-15 | met |
| AR | AE4 (nz = 25, 100 steps) and AS2 with mesh and `g_hat` turned by 30° | `h` ≤ 1e-9 of the span; states identical; rates ≤ 1e-9 | 4.1e-14, 1.0e-14; identical; met | met |
| AG1 | AR's AE4 case and AS2, twice in process and in a fresh process | bit-identical | identical | met |
| AG2 | the refusals above, and the steady AE3 case (L = 1 m, dz = 2.5 cm) at `iteration_limit` 100 | named errors; the message names the limit, the head reached and the evaporation | all; refused at continuation step 3 at −34.01 m | met |
| AG3 | AE3 at `h_crit` −500 m, and gate EV's column with an atmospheric top | no −150 m refusal and no ponding warning; EV still refuses its forced flux and suggests `atmospheric_boundary` | top at −500 m exactly; the atmospheric column limited from step 52 | met |
| AM1–AM3 | M1, M2, the surface balance from the test's assembly and the complementarity of every state, inside the runs above | ≤ 1e-9; each inequality | M1 ≤ 4.4e-11 (AE4 under Picard), ≤ 7.9e-13 under Newton; M2 ≤ 1.2e-12; AM2 ≤ 4.4e-11 | met |
| AX | every existing gate of `tests/galerkin/test_richards*.py` | the same bytes as before the change | 14 builders hashed against the previous engine: identical; the existing files pass | met |

AE1 (c) is **registered, not met** on its registered rung: the order of the largest error against (G2) between
nz = 40 and 80 is 1.896, below the bound 1.9 (errors 6.339e-4 and 1.703e-4 m). The order approaches 2 slowly from
below (1.795, 1.896, 1.904). Amendment 1 kept the threshold 1.9 and moved the gate to the rung 80 → 160 (1.904).

Changes of amendment 1 that the table follows: AE4 (a) is measured at the marks T = 0.01 … 0.10 units (at the last
flux step the error is 0.339 and 0.106 m, order 1.68, where `h = ln(Kr)/alpha` is steep near −5 m); AE4 (b) applies
to the first node to switch (the strip's two top nodes are not exactly symmetric), (c) per node; AE3 and AG3 pass
`iteration_limit=1000`; AE2's error is second order at `h_crit` −5 m, not first order as section 13 predicted; AW4
was withdrawn; a node within `delta` above a water level is held (AR found a node 1 ulp above the level after
rotation).

**Fault injections** (section 9; each in a scratch copy of the engine, against the gate named):

| Id | Fault | Gate | Result |
|---|---|---|---|
| F-A1 | the ponded release with its sign reversed | AP1 | caught: refused, the nodes do not settle in 20 passes |
| F-A2 | no limited state | AE2 (a) | caught: the steady solve is refused, the surface at −296 m |
| F-A3 | no ponded state | AP1 (a), (b) | caught: no node switches |
| F-A4 | the end-of-step potential instead of the step mean | AS3, AM2 | caught: 1.1e-7 against 1e-9 |
| F-A5 | no start-of-step release of limited nodes | AE4 (e), AE5 (a) | **registered, not met**: AE4 (e) and AE5 (a) pass with the fault. In both the limited node gives water at its held head (`R_i < 0`), so the release after convergence frees it in the step's first pass, not kept at `h_crit` as section 9 predicted; only AE5 (b) fails, by 2.9e-11 m against 1e-12 |
| F-A6 | the tag rate reported as the potential | M1 on AP1 | caught: M1 0.25 |
| F-A7 | the lower limit without `b_i < 0` | AE5 (a) | **registered, not met**: AE5 passes with the fault (the rain lifts the surface above −150 m in its first iterate); the post-hoc AE5b fails with it (a node limited under rain) |
| F-A8 | the level held at every node of its tag | AW1, AW2 | caught: AW1 0.32 m; AW2 has no active seepage node |
| F-A9 | the level's elevation from y instead of `−g_hat · x` | AR | caught: 0.155 of the span |

**Departures from the registered text.** The water level is the keyword `water_level_elevation` (the registry name: the
role `water_level_` of the signed base `elevation`, m or cm, measured along −gravity from the coordinate origin and
negative below it; the registration wrote `prescribed_water_level`; post hoc, review: a first build named it after
`height`, whose domain refused a level at or below the origin, such as any groundwater level when y = 0 is the ground
surface), and its range check takes the same
`delta` as the held set, so that a level at the crest of a rotated mesh is accepted. The result adds
`water_level_nodes` and `water_level_held`. The physmat registry adds role and direction words on existing bases
(`critical_` and `ponding_pressure_head`, `potential_inward_volumetric_flux`, `water_level_elevation`) and one new
base, `elevation`.

### The step check

`tests/galerkin/test_richards_step_check.py` (default, about 4 s): the check off is the run without it bit for bit
(SC4); the returned run is the halved one and its estimates are recomputed from the two runs; a 20-cell silt column on
2 steps over 4 h warns and advises more steps, on 24 steps it does not; a refused run at the asked-for steps, a run
that halves every step itself as far as the check, and a body at rest are not judged, each in words; 3D, solutes
and a value that is not a boolean are refused (SC6); and the estimate taken against the halved run itself (always 0)
misses the warning (SCI).

The held-out run (`tests/galerkin/test_richards_step_check_heldout.py`): the cases and the bounds were registered
before the code, drawn at the registered seeds, and run once after the code was frozen, in four processes on one
thread each. The records are stored with the test: the default test scores them (under 1 s). CI reruns the check
on only 14 representative cases (bad, good, false-alarm and refused runs, the effectivity cases, the rain table and
the evaporation) and compares their reports with the stored ones under the amendment below (slow tests, under a
minute); `python tests/galerkin/richards_step_heldout.py check` does so for all 98. The classes: bad above 5 % error, good below 2 %, the error being that
of the returned (halved) run against 16 times the asked-for steps, admitted by 8 times at a fifth of the class
limit. Of the 92 held-out cases, 8 were refused by the halved run (seven two-soil cases with the clay of `n` = 1.09 and
one ponding clay loam; the call raises) and one by the run at the asked-for steps only (not judged, said in words).

| Gate | Bound | Measured | Verdict |
|---|---|---|---|
| SC1 misses | no bad run unwarned and no bad quantity under 3 %; with fewer than 10 bad quantities the same cases on half the steps join | 0 of 5 bad quantities (5 runs) on 6 steps; 5 bad quantities was under 10, so with the cases on 3 steps 0 of 11 (10 runs) | met |
| SC2 false alarms | at most 20 % of good runs and 5 % of good quantities | 8 of 47 good runs (17.0 %); 15 of 288 good quantities (5.2 %); below 1 % error, 9 of 233 | registered, not met (by one quantity: the bound allows 14) |
| SC3 advice | every warned run rerun with the check on the advised steps (rounded up to a multiple of the asked-for steps), against 384 steps admitted by 192: every quantity below 5 % | 31 warned runs, all judged, 138 quantities, none at 5 % or more | met |
| SC4 off | the Richards suites unchanged; 30 held-out cases bit for bit equal to the engine before the check, key absent | all pass; 30 of 30 equal (4 of them refused with the same sentence) | met |
| SC5 cost | wall time with the check over without, median at most 3.5 | median 2.63 over 83 runs; largest 22.2 (a two-soil case with the clay, 0.29 s without the check and 6.3 s with it) | met |
| SC6 refusals | 3D and solutes refused in words, each with its test | as stated | met |
| SC7 six other cases | estimates or a reason, never silence | all six give estimates; no miss; 2 false alarms (the rain table: estimates 3.8 % and 3.7 % against errors 1.4 %) | met |
| SCI injection | the estimate against itself fails SC1 | the warning is missed | met |

The false alarms on good quantities came mostly from two runs: a seepage box (5 quantities, estimates 3.2 to 7.8 %
against errors 0.2 to 1.2 %) and a column (3 quantities, about 4 % against 0.9 to 1.2 %). The warning says "estimated
error" for this reason. The thresholds are not changed after the held-out run.

Effectivity (estimate over error, quantities with error above 0.5 % against 384 steps), on every ninth held-out case:
at 6 steps 13 quantities, min 0.46, 10th percentile 0.51, median 0.82, max 2.74; at 24 steps 4 quantities, min 0.75,
median 0.94, max 2.97. An effectivity below 1 means the error is larger than the estimate: at 6 steps the error was up
to about twice the estimate.

The shipped examples with the check on (the example files are unchanged; post hoc, the errors against the same document
on 16 times the steps, admitted by 8 times):

| Example | Steps | Largest estimate | Advised | Time without, with | Measured error of that quantity |
|---|---|---|---|---|---|
| [richards_rain_ditch](../../../examples/simcase/richards_rain_ditch.json) | 72 | 7.6 % (the added water's depth), `W-RICHARDS-STEP-ERROR` | 367 | 0.7 s, 1.7 s | 7.4 % (the reference moves 1.05 % between 8 and 16 times) |
| [richards_dam_rain](../../../examples/simcase/richards_dam_rain.json) | 49 | 17.8 % (the added water's depth), `W-RICHARDS-STEP-ERROR` | 582 | 3.7 s, 9.5 s | 132 % of its change: the dam drains, the added water is small and its centroid moves far; the stored water and the inflows are within 2 % |
| [richards_column_salt](../../../examples/simcase/richards_column_salt.json) | — | refused: a solute block | — | — | — |

The other quantities of the two examples are estimated below 2 %.

#### Amendment after review: steps solved alike

A review found runs in which the run at the asked-for steps halved only some intervals as far as the check, those in
which the water entered: the two runs were then alike where the change was, and the estimate was about 0 though the
error was not (2 m of sand with a closed bottom and a head of 0.0382 m, 12 steps, 2 intervals alike: estimate 0.0 %,
stored water 5.8 % off against 64 times the steps; clay over sand, 6 steps, 3 alike: estimates at most 0.24 %, the
clay's stored water 7.1 % off). The amendment, registered before its code: the share rule and the rule for one or two
steps above, and the not-judged sentence naming each quantity.

`STEP_CHECK_SAME_SHARE` was first chosen on the data seen before the amendment (the stored held-out run and the
review's two cases) by the registered rule: the largest of 0.05, 0.1, 0.2, 0.3 and 0.5 that leaves no quantity with an
error above 5 % and an estimate of at most 3 % at or below it. That gave 0.05 (held-out case 20's bottom outflow,
against an unsettled reference, has a share of 0.063), and on SN1 below it left 90 of 94 good quantities without a
verdict. It was then registered again, after that result, as 0.4 by arithmetic rather than from data: with a share s
of the change in steps solved alike the estimate would be about (1 − s) of the error, and the 3 % warning would still
catch a 5 % error while 1 − s ≥ 3/5. That reasoning was wrong: in the reviewer's sand under clay, a share of 0.127
went with an estimate of 0.01 % against an error of 6.5 %, far below (1 − s) of it. The gate was run on runs not used before (SN1b).

| Gate | Bound | Measured | Verdict |
|---|---|---|---|
| SN1 new runs, share 0.05 | 40 runs drawn in order (seed 20261233, the registered two families) whose run halves some, not all, intervals as far as the check: no quantity more than 5 % off left with neither the warning nor "not judged" | 300 candidates scanned, 77 such runs, the first 40 judged: 4 bad quantities, all not judged; none silent; 90 of 94 good quantities not judged | met; replaced by SN1b |
| SN1b new runs, share 0.4 (replaced) | the next 40 such runs (the 37 left of the 77 and 3 from candidates 300 to 399): no quantity more than 5 % off against a settled reference (8 and 16 times the steps within 1 %) left with neither | 3 bad quantities, all warned; none silent; 43 of 94 good quantities not judged, 3 warned; apart: 1 quantity 8.1 % off against an unsettled reference, silent (candidate 309) | met |
| SN2 the stored run, share 0.4 | the verdicts that change; SC1 and SC3 still met; good runs now not judged | 22 runs change (at 6 and 3 steps); bad quantities: 10 warned, 1 not judged, 0 missed (SC1 met); the advice of 1 warned run withdrawn (case 70, now not judged), the other advised reruns unchanged (SC3 met); 3 good runs and 47 of 570 good quantities now not judged; SC2 on what is still judged: 7 of 45 good runs, 12 of 264 good quantities | met; reported |
| The review's two cases, share 0.4 | no quantity more than 5 % off silent | sand: every quantity not judged (shares 1.0); clay over sand: the clay's stored water (7.1 % off) not judged, the sand's (3.6 %, between the classes) estimated 0.03 % | met |
| SNI injection | the share rule left out fails | the review's sand case: estimate 0, nothing said; 2 of SN1's 4 bad quantities silent | met |
| Returned run | the halved run unchanged | the stored errors hold; a test compares the arrays | met |

A second review found that the share rule also took away warnings: of 24 of its runs with some intervals alike and
a quantity more than 5 % off, 14 had warned under the first rule and 1 did under the share 0.05 (the rest said only
"not judged", which `--strict` does not stop). It also found a quantity silent at 0.4: sand under 1 m of clay, 2 m,
24 h in 3 or 6 steps, the sand's stored water 6.5 % off (settled reference, 0.45 %) with a share of 0.127 and an
estimate of 0.01 % (confirmed here). The second amendment, registered before its code: the warning first (an estimate
above 3 % warns whatever its share and however few the steps; the share and step rules apply only at or below 3 %),
and the share chosen by a rule fixed beforehand: 0.4 if no quantity more than 5 % off against a settled reference is
left silent at 0.4 on new runs (SN1c) nor on the reviewer's, else 0.05. The reviewer's case is silent at 0.4, so the
share is **0.05**.

| Gate | Bound | Measured | Verdict |
|---|---|---|---|
| SN1c new runs (seed 20261234, the first 40 of 81 runs with some, not all, intervals alike among 300 candidates) | no quantity more than 5 % off (settled) silent | at both 0.4 and 0.05: 2 bad quantities, one not judged and one in a warned run, none silent; 7 good quantities warned; of 15 runs with every quantity within 1 %, 2 warned. Good quantities not judged: 38 of 100 at 0.4, 85 of 100 at 0.05. Apart: one quantity 5.3 % off against an unsettled reference silent at 0.4 (candidate 41), none at 0.05 | met at both; 0.4 falls on the reviewer's case |
| The reviewer's cases, at 0.05 | none silent | sand with a closed bottom, clay over sand, sand under clay at 3 and 6 steps: every quantity above its floor not judged (shares 0.13 to 1.0, estimates below 3 %) | met |
| Warnings kept | every run the first rule (no share rule) warned still warns | the stored run at 6 and 3 steps: none lost; SN1, SN1b and SN1c: 39 of 39 | met |
| SN2 the stored run, final (with fewer than 4 steps not judged) | SC1 and SC3 still met | 73 runs change (at 6 and 3 steps); bad quantities: 11 warned, 0 not judged, 0 missed (SC1 met); no advice withdrawn (SC3 met); 37 good runs not judged; 132 of 570 good quantities not judged by the share, and with the 3-step runs 324; SC2 on what is still judged at 6 steps: 8 of 39 good runs, 15 of 212 good quantities | met; reported |
| Strict | a run estimated above 3 % with a share above 0.05 warns and `--strict` exits 3 | silt loam over sand, the sand's share 0.44, estimate 4.4 % | met |

The two quantities the reviewer found silent at the limit (estimates 2.9 %, errors 5.0 % and 5.6 %, no interval
alike) are outside the share rule: the 3 % threshold, not the steps shared, leaves them.

The final shape adds, after seeing results: fewer than 4 steps are not judged unless they warn (a three-step run,
loam over clay, 1 m, five days, had its bottom outflow about 13 % off with an estimate of 0, by the reviewer), and the not-judged info is
one sentence per run (the names, the most common reason, one advice). Every stored set recounted under it (the
reviewer's sets regenerated from the reviewer's generator: set A, seeds 8801 and 8802, every case at 1, 2, 4 or 3, 6,
12 steps; set B, seeds 6601 and 6602, the first 60 cases each, where the reviewer's ran on a clock; reference 384 steps,
checked by 192 within 1 %; a run over 240 s was stopped and is not counted):

| Set | Runs | Quantities more than 5 % off (settled) silent | Runs the first rule warned with such a quantity, still warned | False alarms on runs within 1 % | Good quantities not judged |
|---|---|---|---|---|---|
| Stored held-out run, 6 and 3 steps | 173 | 0 | 10 of 10 | 8 of 53 | 324 of 570 |
| SN1 and SN1b (raw estimates, the check rerun) | 80 | 0 | 4 of 4 | 1 of 13 | 158 of 188 |
| SN1c | 40 | 0 | 1 of 1 | 2 of 15 | 85 of 100 |
| SN1d (new, seed 20261235, run once) | 40 | 0 (no quantity more than 5 % off) | none | 1 of 6 | 86 of 98 |
| Reviewer's set A | 456 (18 refused, 6 stopped) | 2, both at the limit: one run, 6 steps, estimates 2.92 % against errors 5.03 % | 117 of 117 | 8 of 89 | 543 of 874 |
| Reviewer's set B | 116 (4 refused) | 0 | 7 of 7 | 0 of 20 | 112 of 245 |

Of the 92 stored three-step runs, 45 that were judged are now not judged; none of them had warned or held a
quantity more than 5 % off. What stays silent is at the threshold (estimates between 1.8 and 3 %), as the warning's 3 % allows; the info is
frequent, and most good quantities in runs that halve some steps, or that ask for fewer than 4, are not judged.

`tests/galerkin/test_richards_step_check.py` adds ST6 (the review's sand case and a clay case with partial shares),
ST7 (two steps not judged, the returned run bit for bit) and SNI. The stored reports under the amendment are in
`richards_step_heldout_amended.json` and the SN1 records in `richards_step_sn1_records.json`; the default tests score
them, and CI reruns the check on the 14 representative cases and on 3 SN1c runs (the two with a bad quantity and
candidate 41).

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
  (Ippisch et al. 2006). For the clay with `n = 1.09`, Newton was refused at some resolutions (amendment 3:
  registered, not met); an air-entry form of the law is the proposed remedy and is not offered. Since the
  near-saturation step those runs complete; the steady loam column at 0.9 `K_s` stays refused (G2).
- Elastic storage only where `h > 0`.
- Arithmetic-mean element `K`: dry fronts on coarse grids run fast.
- Monotonicity holds on non-obtuse meshes in the tested regime; where `alpha h_e` is large the gravity term can
  break it, and that is not tested.
- `inward_volumetric_flux` tags force the given flux (no ponding), and the infiltration warning says so where a head
  rises above `10 × head_tolerance` on an upward-facing infiltrating edge; `atmospheric_boundary` switches to a head
  instead.
- Atmospheric tags: no surface storage and no run-on (runoff leaves at once and is not routed downslope; `h_pond` is
  a head limit, not a stored depth); evaporation is a potential with a fixed limiting head (no vapour flow, heat,
  humidity-driven `h_crit`, root uptake or transpiration); lumped mass only; ponding, limiting and exit points are
  node by node and mesh dependent, and the per-tag split at a shared node is mesh dependent: only totals are gated. A
  potential that changes sign within a step is seen only through its mean.
- The arithmetic-mean element `K` overestimates the evaporation at a dry limit: first order in `dz` where `h_crit`
  is far below the heads of the column (AE3: +3.3 %, +2.4 %, +2.1 % at dz = 1.25 cm for L = 1, 2, 3 m), second order
  at `h_crit` = −5 m above a 2 m water table (AE2), and it keeps growing as `h_crit` falls (+5.2 % at −500 m against
  +4.8 % at −150 m, L = 2 m, dz = 2.5 cm): the discrete column's capacity has no bound as the surface dries. No
  other surface-element `K` is offered.
- Front resolution is not judged: a mesh or a time step too coarse across a wetting front can overestimate the
  infiltration by tens of percent with no warning (amendment 3). Compare with a refined run.
- An outward `inward_volumetric_flux` is refused where it drives its edges below −150 m; `atmospheric_boundary` is
  the switching form.
- At a node shared by a seepage tag and a prescribed-head tag only the total of the two rates is accurate.
- The seepage rule is node by node and the exit point is mesh dependent (SP2s).
- `step_check` compares two runs. Where one step is longer than the whole transient (a run of more than two steps
  whose wetting is over within one of them), both runs can give the same steady flow and the estimate can be near 0
  while the error is large (loam over silt, 1 m, five days in one step: the review measured the bottom outflow 26 % off, a
  similar column here 16 % against 64 times the steps, both estimated 0; fewer than 4 steps are now not judged, longer runs are not caught). An estimate just under 3 % is not a
  warning even when the error is larger: clay loam over sand, 12 steps, its error 7.9 % with an estimate of 2.0 %
  (the reviewer's case). A quantity whose change falls in
  intervals both runs solved alike has no verdict unless it warns; in runs that halve some steps this takes most good
  quantities (SN1c: 85 of 100). Held-out case 20's bottom outflow is 16 % off against a reference that is not settled
  (8 and 16 times the steps differ by more than 1 %) with an estimate of 0.4 % and a share of 0.063: neither warned nor
  not judged; such a quantity is not caught.
- Backward Euler only, first order in time (SYt, TR4). Its error is estimated only with `step_check`, for the
  water quantities and not the heads; the estimate is not a bound. Where drainage offsets the added water, so that
  little is added, the error of the added water's depth can be several times its estimate (the dam example: 17.8 %
  estimated, 132 % measured; the warning fired). Modified Picard can fail to converge for a strong flux into
  dry soil (VG2D) and for ordinary infiltration into loam, silt and clay (amendment 3); the step is then halved.
- The Celia comparison is code-to-code (C2). Its record is labelled different-discretization, which is usually
  report-only; C2 is gated because its bounds were registered before the run.

## Solutes

Dissolved solutes carried by this flow (rain, evaporation, drainage, sorption and decay) are transported by
`galerkin.richards_solute` on the flow's own steps: see [Solutes in variably saturated flow](richards_solute.md).
