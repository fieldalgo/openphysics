# 2D transport of diluted species with reactions

**English** | [한국어](../../locales/ko/pages/packages/galerkin/species_transport.md)

`galerkin.species_transport` solves the transport of N diluted species with mass-action reactions on 2D triangle
meshes. It covers diffusion (scalar, tensor or region-wise), advection by a given velocity, homogeneous and surface
reactions with Arrhenius rate constants, mass transfer, steady states and transient runs. Inputs are SI, and planar
results are per metre of depth.

```python
from galerkin import species_transport as st
```

## Formulation

Each species `c_i` (mol/m³) obeys, in the advective form,

```
∂c_i/∂t + u·∇c_i − ∇·(D_i ∇c_i) = R_i(c, T) + s_i,      R_i = Σ_j ν_ij r_j,
r_j = k_f,j Π_i c_i^a_ij − k_r,j Π_i c_i^b_ij.
```

- **Elements:** every unknown is P1. Volume terms use the edge-midpoint rule (exact for quadratics, so the mass
  matrix is the consistent one); edges use 3-point Gauss.
- **Orders:** `a_ij` and `b_ij` default to the |ν| of the reactants and of the products. Explicit orders may name any
  species of the system, catalysts and products included. Integer orders use plain powers; non-integer orders must
  be at least 1 and use `c|c|^(a−1)`, which is C¹ through zero. Orders below 1 are refused.
- **Rate constants:** a number, or `ArrheniusRateConstant`: `k = A T^β exp(−E_a/(R T))`, with
  R = `electrochemistry.MOLAR_GAS_CONSTANT`. The SI unit of a constant is `(mol/m³)^(1−n)/s` for a volume reaction
  and `(mol/m³)^(1−n) m/s` for a surface reaction, with n the sum of that direction's orders.
- **Elements (optional):** a species may carry an element composition. Every reaction, volume or surface, must then conserve every
  element, or it is refused by name, and the balance is also given per element.
- **Boundary conditions,** per boundary tag:
  - `prescribed_concentration`;
  - `inward_species_flux` N (mol/(m² s));
  - `mass_transfer`, `MassTransfer(k_m, c_b)`: the inward flux `k_m (c_b − c)`;
  - `surface_reactions`, mass-action records whose rates are per area;
  - no condition: zero diffusive flux (outflow, or symmetry).

  `inward_species_flux` and `mass_transfer` are **diffusive** fluxes, `n·D∇c` (n the outward normal), positive into the body. The equation is
  advective, so a Danckwerts inlet, whose total flux is `u c_in`, takes `mass_transfer` with `k_m = u` and
  `c_b = c_in`: the diffusive flux `u (c_in − c)` plus the advective `u c` gives `u c_in`.
- **Tags that meet with different prescribed concentrations.** The shared node takes the value of the tag through
  which the most fluid enters beside it, `∫ max(0, −u·n) φ ds` over the tag's edges at the node, whatever the order of
  the tags. An inlet beside a wall therefore carries `∫ c max(0, −u·n) ds` of its own concentration, to rounding.
  - With a velocity callback in time, the inflow is integrated over the output times (trapezoidal rule), and one tag
    is chosen for the whole run. Give output times that resolve the velocity.
  - Equal inflows take the larger concentration. Without inflow at the node, the tag given last sets the value.
  - Two inlets that meet cannot both be kept: one node holds one value, and the one with the smaller inflow is off by
    `|Δc| |u·n| h/2` for an end edge of length h. A result's `prescribed_inflow` gives the requested and the actual
    `∫ c max(0, −u·n) ds` of every inlet (what leaves through the same tag is not subtracted), and `shared_nodes` counts these nodes.
- **Velocity** (`advection_velocity`): a constant vector, a callback `(x, y)` or `(x, y, t)`, a nodal `(N, 2)` array,
  or a `StokesResult` or `NavierStokesResult` on the same mesh, whose P2 velocity is evaluated at the quadrature
  points with the P2 basis.
- **Temperature:** a scalar or a nodal field (K), used by Arrhenius constants only.
- **Heat of reaction (one way):** with `reaction_enthalpy` ΔH_j (J/mol), a result carries
  `reaction_heat_source_density = −Σ_j ΔH_j r_j` (W/m³) at the nodes, for a heat solver to use. Temperature does not
  feed back. Volume reactions only: a surface reaction with `reaction_enthalpy` is refused, since its heat would be
  a boundary heat flux, which the solver does not report.

### Stabilisation

`stabilization="supg"` adds the streamline-upwind Petrov–Galerkin test functions `τ_K u·∇w`, applied to the time
derivative, advection, reaction and source (the P1 element diffusion term is zero). Per element and species:

```
τ_K = (τ_adv^(−2) + σ_K²)^(−1/2),   τ_adv = h_K/(2|u_K|) (coth Pe_K − 1/Pe_K),   Pe_K = |u_K| h_K/(2 D_u),
```

with `u_K` the centroid velocity, `h_K = 2|u_K| / Σ_a |u_K·∇λ_a|` the streamline length, `D_u = u_Kᵀ D u_K/|u_K|²`
and `σ_K = |∂R_i/∂c_i|` at the centroid. τ is held fixed within a Newton iteration, so the Jacobian is exact for it. In
a transient run τ is held for a whole step, from the state at the start of the step; that choice was made after the
registration and is reported as post hoc. The weighting velocity u_K of the SUPG test function is held with it for
both stages and the mass matrix, and both take the velocity at the middle of the step. Before 2026-12-23 it followed each stage's time, so
with a velocity that varies in time TR-BDF2 with SUPG was first order and the step balance closed only to about 1e-5
to 7e-4 (independent review). Holding the weight closes the balance to round-off. Held at the step's start
it gave order 2 only for a velocity that varies slowly: u = (0.6 + 0.5 sin 6t, 0.2 cos 5t) gave orders 1.33 to 1.48
with SUPG (the second review; 0.73 to 1.6 on a 16 × 16 unit square here), against 2.00 without SUPG. Taken at the
middle of the step, the same case gives 1.97 to 2.04 at D = 1e-4 to 1e-2 (1.90 and 2.06 in the test on a 12 × 12
square), and the balance still closes to about 1e-14. The middle-of-step choice was made after the review (post
hoc). Nothing is clipped: each result reports each species' minimum and the count
of nodes below zero.

### Solution

- **Newton:** full Newton with the analytic Jacobian of every term, `splu` on the free unknowns and an Armijo line
  search. Each species has its own residual scale, `max(|J| |c| + |G(0)|)` over its rows, fixed for the iteration.
  The solve stops when every species' scaled residual is at most 1e-10, and raises `SpeciesTransportConvergenceError`
  with the history after 50 iterations. **A steady solve must also balance** (since 2026-12-24): the residuals of a species' free rows,
  summed without their signs, may be at most `STEADY_UNBALANCED` (1e-5) of the largest of its inflow, production and source, or what rounding does to
  them; otherwise further Newton steps are taken, until `BALANCE_PATIENCE` (8) in a row have not halved it (4 was the most that any of 2,570
  strips needed; ended at the first, solves that start far off were refused). The rows of a very flat element are so large that they alone set the scale: on
  a strip 2e-4 wide whose first column is 5e-10 long, the start itself met 1e-10 and came back with an inflow of 1e-13 where the reaction
  consumed 4.5e-4. On 2,000 random strips, 70 % of them with an element 1e-9 to 1e-4 long, the returned inflow and production are within 7e-6 of
  the same system solved on, and none is refused (registered: 1e-4); before, 118 were off by more than 1e-4, 11 by more than 5 % and 4 were
  refused. 842 documents on meshes made by simcase keep their bits, in the same time. Where the
  balance of such a solve is still open by more than 1e-10 of its largest term, and by more than the rounding of its rows, one Newton step more is taken, and kept if it meets both tests too and
  closes the balance better: on 1,500 random strips, 1,086 of them with cells under 1e-3 of their length, the concentrations moved by up to 1.8e-4
  of the largest, and their distance from the solve taken on to its rounding fell from at most 1.8e-4 to 5.9e-7; none is refused. Because each species is divided by its own scale, a change of concentration
  unit gives the same iterates (tested to 3e-16 for a factor 1e6). A steady solve starts from each species at the mean
  of its prescribed values, otherwise its bulk value, otherwise, for a species that constant fluxes reach, at the
  diffusion level q l / D (l the square root of the area). A species fed only by a source or by the volume reactions
  starts at its well-mixed level, the positive root of R_i + s_i = 0 with the other species at their start values (a
  callback source by its mean at t = 0); otherwise it starts at zero. From zero, a second-order consumption has a
  singular Jacobian: 2A → 0 with a source, and A → B, 2B → 0, were refused with "the line search found no decrease"
  (independent review, 2026-12-23); they now match SciPy's `solve_bvp` within 2e-4 at 32 cells.
- **Roots below zero:** a nonlinear steady problem can have several roots. When the root found has a species whose
  minimum is below −`NEGATIVE_CONCENTRATION_TOLERANCE` (1e-3) of that species' largest |c|, Newton is restarted from
  a uniform state: the composition that the volume reactions reach in a closed, well-mixed batch from the start
  values (SciPy's BDF at the mean temperature, run to its steady state: from 1e6 s the horizon doubles until two
  ends agree to 1e-8; a fixed 1e6 s stopped slow chemistry, k = 5e-7 m³/(mol s), before it converted). It stops after
  `BATCH_EVALUATIONS` (20,000) of the rates and starts from the composition reached: near the equilibrium of a fast
  reversible reaction round-off can hold the integrator's steps, and such a solve did not end. The root whose most negative species is the smaller share
  of its own size is returned. For A + B → 2B (k = 50, D = 1, inlet A = 1, B = 0.01, 1 m bar) the first root had B
  between −0.014 and 0.014; the restart gives B from 0.01 to 1.007, within 7e-4 of SciPy's `solve_bvp` at 32 cells
  (independent review, 2026-12-23). The restart is a heuristic: it does not prove that a root is unique.
- **TR-BDF2** (γ = 2 − √2): a trapezoidal stage to t + γh, then BDF2 to t + h; L-stable and second order.
  - `time_stepping="fixed"` steps exactly through `time`.
  - `"adaptive"` (the default) estimates each step's error from the quadratic interpolant of the right-hand side on
    the three stage times, filtered by `(M + βJ)⁻¹`, in the weighted RMS norm with `concentration_tolerance` (default
    1e-12 mol/m³) and `relative_tolerance` (default 1e-6) times the largest |c|. A step is accepted when the norm is
    at most 1; the next step is `h · min(5, max(0.2, 0.9 err^(−1/3)))`, a failed Newton solve halves it, and every
    output time is hit exactly. No step is longer than `time_step_limit` (s), by default `MAX_STEP_SHARE` (1/8, read at
    call time) of the output interval it lies in. Before this bound the controller grew its steps from the initial
    state's small error to 5.1 s over outputs [0, 10], and a uniform source of 1 for 5 ≤ t ≤ 6 s added nothing
    (independent review, 2026-12-23); with the bound alone it adds 1.0000024, and with the time-data probe below
    1.000000015.
  - **Held steps.** A step that changes a species by less than Newton's 1e-10 of its largest value is returned unsolved, while its error estimate, judged
    where the species is nearly absent, grows with the step. Where a source switched on, without a breakpoint, the two held the steps at 6e-12 s for good (independent review, 2026-12-24).
    After `HELD_STEPS` (20) such steps in a row, with `HELD_SHARE` (100,000) more of them to the next output or breakpoint, every later step takes at least one Newton iteration. In 800 random runs whose sources or fluxes
    switched on or off, 89 had been held; all of them now finish, within 1.8e-6 of the largest concentration of a run given the times. The 630 that finished before kept every bit.
    `breakpoint_times` is still the better input: it lands a step on the switch.
  - With `"fixed"`, `time_step_limit` splits each interval into equal steps of at most `time_step_limit`.
  - `breakpoint_times` (s): no step crosses one; a step ends exactly at each breakpoint inside the run, and the data
    of a step that starts or ends there are evaluated 1e-9 of the step inside it (the one-sided limit of a load
    switched there). The pulse above with breakpoints [5, 6] adds 1 to 1e-12, adaptive or fixed.
  - The steps count the time from the start of the run, so a run may start late: 1e-10 s from 1 s, or 1 s from 1e8 s, gives
    the run that starts at 0 up to the rounding of the output times. Your functions of time still receive the time itself.
  - A breakpoint at an output time is one-sided on both sides. When the time-data probe names an adaptive step that
    starts or ends at an output time and the step is resolved with that stage 1e-9 of the step inside it, the output
    time is a breakpoint from then on: a switch exactly at an output time is taken as at a given breakpoint.
  - **Time-data probe.** The data given as callables of time (sources and fluxes as callbacks, a velocity
    callback) are sampled at 8 fixed irregular points of every candidate step, t + s h with
    s = (0.0965, 0.1404, 0.2842, 0.4281, 0.5719, 0.7158, 0.8596, 0.9035). The samples' own integral (each held over
    its Voronoi cell of the step) is compared with the step's quadrature of the datum at its three stage times, in
    the max-norm over the datum's points. If they differ by more than `DATA_TOLERANCE` (1e-2) times the datum's scale
    (the largest |value| seen in the run so far, per mesh region for a source or a velocity callback, per tag for a
    flux) times h, the probe halves the step itself, up to 10 levels. If at some level at most a quarter of the
    sub-steps stay unresolved (a smooth curve, jumps or the edges of pulses, up to about 256 in the step), an
    adaptive step is rejected and halved, down to the step floor (1e-14 of the time), where it is accepted with a
    `LoadResolutionWarning` naming the datum. A datum that does not settle under those halvings (noise, or more than
    about 256 switches in the step) is not cut for: the run warns once if its unresolved part over a step exceeded
    its tolerance (`concentration_tolerance` for a source; for a flux that divided by the largest 1.5 L/A of its
    edges; a velocity callback has none and is always warned), and it is taken as such for the next 32 steps without
    the localization test, unless a step's difference in some region (or the flux's tag) exceeds 100 times the largest
    the window has seen there: such a step is a real change and is judged as usual (added post hoc, after a review
    found pulses inside the window lost silently). A change over a window counts only above 100 times the noise's own
    range within a step, and changes are given in one warning per datum, with their count and the first interval. A datum whose whole
    contribution over a step is at most 8 ulps of its tolerance is resolved. A datum that is not finite at a time the
    probe reads is refused with `ValueError` naming it and the time. 1,000 probe cuts of one datum within one output
    interval warn at once that it switches often (the run goes on). A fixed run is judged at its end, against each
    datum's largest value over the whole run, and warns once with the count of flagged steps and the first time.
    Numbers, arrays, a flow result and prescribed concentrations do not depend on time and are not probed: a run
    without callables of time is the same to the bit. The result reports `probe_cut_steps` (also counted in
    `rejected_steps`) and `time_step_limit` (the bound of each output interval).
  - **Measured (closed unit box, uniform source, amount added per unit area).** The pulse above, by the probe alone:
    1.000000015 (86 steps cut); with breakpoints [5, 6]: 1 to 1e-15 and no cut, adaptive or fixed. With
    `time_step_limit=2`, which added 0 before the probe: 1.00000003. A source of 1 for 30 ≤ t ≤ 40 s in outputs
    [0, 100]: 9.9999995. Square waves of period h/8 and h/4 (h = `time_step_limit` = 0.125 s, mean 1/2) over [0, 2h]: the
    mean within 1.6e-7 and 4.7e-7 of it. sin² t over [0, 10] s at `time_step_limit` from 0.05 s to 10 s: no warning, and
    with both tolerances 1e-3 the amount within 6.5e-4 of exact (9.9e-4 without the probe). At the default
    tolerances the amount is 1.3e-6 to 1.0e-5 of exact, with the probe or without it: within the scheme's tolerance
    (`relative_tolerance` 1e-6) is **registered, not met** there; the step control bounds the local error of each
    step, not the run's accumulated one. 200 seeded pulses of
    0.2-0.5 h at a uniform phase in a step of h = `time_step_limit` = 1 s: all 200 cut, the amount within 4.8e-7 of
    exact; of 200 pulses of 0.05-0.2 h, 176 were detected. The registered cost check on shipped transient examples
    has no case: every shipped species.transport2d example is steady. Measured instead (CPU time, minimum of 6 runs):
    constant data +0.4 % (median +1.0 %), a smooth callable source and flux ×1.075 (median ×1.066). A fixed run of 34 steps over the pulse above adds 0.88
    and warns once.
  - **Measured for the probe's amendment (same box, 4 × 4 cells unless said, outputs [0, 10] s).** Data that are zero
    up to rounding (`sin(t)**2 + cos(t)**2 - 1` and `exp(-t)*exp(t) - 1`, values 0 and a few 1e-16) never resolved
    against their own scale, so every step was halved to the floor (t = 5.7e-7 s after 20 s of wall time); now
    0.1 s, no cut, no warning, adaptive or fixed. As the source of a species A beside 1 + 0.5 sin(0.5 t) on a species
    B: 0.6 s, B within 4.4e-6 of exact, no warning. For `sin(t)**2 + cos(t)**2 - 1` no warning there was first
    **registered, not met**: its sparse rounding spikes localize in one re-test after its 32-step window (4 cuts),
    which warned that it changed within [2.14, 5.47] s. It is met after addendum 3 (post hoc): such a re-test warns
    only when the step's unresolved part also exceeds the datum's tolerance; the P6 pulses, 1e-18 sin² t and the
    registered amounts are unchanged by it. Since the noise-window change above, such a re-test does not warn at all. 1e-18 sin² t (1 × 1 cell): no warning,
    −4.65e-4 of exact (−3.1e-3 without the probe). Square waves of 10 Hz and 1000 Hz warn that they switch often
    after 3.4 s and 3.9 s of wall time; the 10 Hz run goes on to its end in 18 s (11.8 s before), 1.96e-6 off. A
    pulse of 9 for 0.05 s in one region beside 1000 in the other: 34 cuts, the pulse's amount within 2.5e-5 (missed,
    −1, against one scale for the body). A flux pulse and a velocity pulse of 0.3 s (the latter in a 2 × 1 channel of 8 × 4 cells, c = 1 at
    its inlet): within 2.0e-7 and 2.3e-8 (73 and 49 cuts). Hourly outputs and a heater on from 9:00 (2 × 2 cells): the
    same amount to the bit with the breakpoint or
    without, 5e-15 of exact (both stopped at the floor before). Rounding noise and then 1 from t = 5 s, inside the
    noise's window: 3.4e-14, the jump's step leaving the window and the probe cutting for it (50 cuts), no warning
    (before that change: −4.6e-13 by the error control and one warning naming [0, 5.00001] s).
  - **Measured after the noise-window change (post hoc).** Rounding noise `sin(t)**2 + cos(t)**2 - 1` with a pulse
    of 1 for 2, 3 or 5 s at 12 positions from 20.3 s to 85.1 s, outputs [0, 100] s (4 × 4 cells): as one source,
    every pulse within 3.5e-7 (it was lost in 35 of 36 runs, without a warning), at most 103 cuts; with the noise in
    one region and the pulse in the other region of one source, within 1.7e-6, at most 163 cuts; noise alone: no
    cut, no warning. The only warnings are the step-floor ones that the same runs without the noise give too. As an
    inward flux of 1 on a tag the case is **registered, not met**: 33 of the 36 runs stop at the step floor with the
    probe's sentence, with the noise or without it (the flux into the boundary cells jumps by more than the error
    control accepts at the floor), and the other 3 are within 1.3e-8; a flux pulse of 1e-3 is within 8.4e-8 in all
    36. What to do at that stop: declare the jump. With the pulse's two switching times as `breakpoint_times`, all
    36 runs finish, within 1.2e-13 of exact; a ramp of 0.1 s in place of the jump, without breakpoints, also
    finishes all 36, within 6.4e-7. Rounding noise scaled to 1e-10 beside a pulse of 1 for 30-33 s: the pulse within 1.3e-7, no warning (it gave
    one "changed" warning per window, 31 and 53 in one run). The same noise of 1e-3 alone: one warning that it does
    not settle, none that it changed. The deterministic n(t) = A (frac(1e4 sin(12345.678 t)) − 0.5) is smooth below
    about 1e-9 s: beside the pulse (A = 1e-10) the pulse is within 1.3e-10 with one "does not settle" warning; alone
    with A = 1e-3 the error control drives the steps down to where the probe follows it, and after 60 s of wall time
    the run is at t = 3.8e-5 s with a "switches often" warning.
  - **What the probe asks of a callable.** It calls the data about 2.4 times as often as the steps alone do (sin² t at
    the default tolerances, 1 × 1 cell: 13,598 calls against 5,697; 7.4 times at tolerances 1e-3), and not in
    increasing time within a step (2,051 calls are earlier than the one before): a callable that keeps a history
    gets its calls out of order. A callable that returns random values cannot converge: with 1 + 0.01 N(0, 1) per
    call the first Newton solve fails (the line search finds no decrease) and the error names the datum. Where the
    line search finds no decrease but every free residual is within 16 eps of its own summands (|M| (|c| + |c_ref|),
    |beta F| and the stage's carried part), the stage has converged: data zero up to rounding leave such a residual
    at states near 1e-32, where a Newton step changes M c by less than that rounding. A fixed
    run is judged strictly: sin² t at fixed steps of 0.5 s (0.20 % off) warns (14 steps; 0.4 s, 0.13 % off, warns
    too), at 0.3 s (0.068 % off) and 0.02 s it does not.
  - **What can still be missed:** an excursion shorter than the gap between two samples that falls between them.
    The stated limit is 0.193 h (across a step edge; 0.144 h inside a step), about 1/41 of the output interval
    with the default `time_step_limit`, and breakpoints remove it for timed data: give the switching times as
    `breakpoint_times`. A jump at a time that is not a breakpoint is located by halving down to the step floor. A
    strong one (from 0 to 1e2 at t = 5 s at the default tolerances, or to 1 at 9:00 of a day, the floor being 1e-14
    of the time) is then rejected there by the error control, and the run stops with
    `SpeciesTransportConvergenceError` naming the datum, the time and `breakpoint_times`. Within the 32-step window
    of a datum taken as noise, a step whose difference in a region or tag is more than `WINDOW_EXIT_RATIO` (100)
    times the largest the window has seen there leaves the window and is judged as usual. A smaller change is not:
    a pulse below about 100 times the noise is lost without a word while the noise itself stays below the datum's
    tolerance, which can be up to some tens of tolerances (with `concentration_tolerance` 1e-3 and noise of 1e-4, a
    pulse of 0.005 for 5 s, 25 tolerances, was lost at 4 of 5 positions; with the default tolerance the bound is
    2.5e-12). The scale is per region: a small pulse beside a large steady value in the same region is judged against
    the large one.
- **Balances** (`balance`), per species, in mol/s per metre of depth (steady) or mol per metre of depth (per step,
  and summed over a run):
  - `diffusive_inflow` per tag, read from the residual at prescribed nodes and from the conditions elsewhere; a node
    of several tags counts at the one that set its value, and where they agree it is divided between them by the length
    of their edges there;
  - `advective_inflow` per tag, `−∫ c u·n ds`, and `divergence_term`, `∫ c ∇·u_h dA`;
  - `production`, `source` and `accumulation`;
  - `first_instant_inflow` per tag, only in the balance of a whole run: what the nodes with a prescribed concentration take up
    at the first time because the given initial concentration differs there. It is part of `diffusive_inflow`, and it halves
    with the element size. Before 2026-12-24 it was left out of both `diffusive_inflow` and `accumulation`, so a slab whose end
    is held from time 0 reported up to 71 % too little inflow on coarse meshes while `closure` stayed at rounding. The
    concentrations are unchanged. `accumulation` of a run is now the content of the last state minus that of the given initial
    one, a count apart from the steps, so that `closure` would show such a loss;
  - `closure`, the sum of the reported terms: diffusive inflow − assembled advection `∫ (u·∇c) w dA` + production +
    source − accumulation. It measures the solve and the table together;
  - `integration_by_parts_defect`, the boundary form minus the assembled advection. It is non-zero for a velocity
    that is not exactly solenoidal and from quadrature, and has no bound.

  With element compositions the same table is given per element (`balance["element X"]`).

## API

```
solve_species_transport(mesh, *, species, reactions=(), advection_velocity=None, temperature=None,
    prescribed_concentration=None, inward_species_flux=None, mass_transfer=None, surface_reactions=None,
    species_source_density=None, initial_concentration=None, time=None, time_stepping="adaptive",
    relative_tolerance=None, concentration_tolerance=None, stabilization="none", time_step_limit=None,
    breakpoint_times=None, progress=None)
```

- Records: `DilutedSpecies(name, diffusion_coefficient, elements=None)`, `MassActionReaction(stoichiometry,
  forward_rate_constant, reverse_rate_constant=None, forward_orders=None, reverse_orders=None,
  reaction_enthalpy=None)`, `ArrheniusRateConstant(pre_exponential_factor, activation_energy,
  temperature_exponent=0)`, `MassTransfer(mass_transfer_coefficient, bulk_concentration)`. Every record refuses text
  when it is made, and the solver refuses other invalid values by name.
- Boundary inputs are `{tag: {species: value}}`; `surface_reactions` is `{tag: [MassActionReaction]}`;
  `species_source_density` is `{species: value or callback(points, time)}`.
- `time=None` gives a `SpeciesTransportResult`: `concentration`, `reaction_rate` (reactions × nodes),
  `reaction_heat_source_density`, `balance`, `minimum_concentration`, `negative_node_count`,
  `maximum_cell_peclet_number`, `iteration_count`, `relative_residual`, `prescribed_inflow`
  (`{species: {tag: {"requested", "actual"}}}`, mol/(m s)) and `shared_nodes` (`{species: {tag: {other tag: nodes}}}`).
- A `time` sequence gives a `TransientSpeciesTransportResult`: `time`, `states` (one steady-type result per output
  time), `step_sizes`, `accepted_steps`, `rejected_steps`, `probe_cut_steps`, `time_step_limit` (s, per output interval),
  `step_error_estimates` (steps × species, mol/m³: the largest error over the nodes that TR-BDF2 estimates for each step; `"adaptive"` controls it, `"fixed"` only
  records it) and `balance` over the run.
- `progress` (a run in time, optional): `progress(t, accepted, rejected)` is called after each accepted step with the
  time reached (s) and the run's accepted and rejected step counts so far. It only reads them: the result's arrays are
  the same with or without it (tested by SHA-256). A value that is not callable is a `ValueError`.
- `InflowWithoutInletValueWarning` (a `UserWarning`) names inflow boundaries without an inlet value; see Limits.
- `LoadResolutionWarning` (a `UserWarning`) names time-dependent data that the steps do not resolve; see the
  time-data probe above.
- **A steady level that nothing fixes is refused.** Before a steady solve, `undetermined_levels` looks for a species
  with no sink and for a conserved combination that no boundary holds. A species has no sink when it has no
  prescribed concentration, no mass transfer with k_m > 0 and no reaction that consumes it (A → B with only A
  prescribed: B). A consumption of order 0 in the species is no sink: it runs at a fixed rate whatever the level, so
  balanced against a source or a flux every level is a root (the solve returned its start, 0.84 to 0.88 minimum on
  three meshes for an inward flux 1 against A → ∅ of order 0, k = 1; independent review, 2026-12-23). An advective
  outflow does not hold a level: with zero diffusive flux where no condition is given,
  a constant solves the homogeneous problem at any velocity, since the entering fluid brings the unknown level with
  it (independent re-check). A conserved combination is one that every reaction leaves unchanged while no boundary holds
  any of its species (closed A ⇌ B: A + B). Either is a `ValueError` naming the species. After the solve, a species
  whose balance closure exceeds `STEADY_CLOSURE_LIMIT` (1e-2; a converged closure is the sum of the residual rows, 1.2e-6 on a 405-node strip) of the largest balance term is refused
  (`SpeciesTransportConvergenceError`). The comparison uses the largest production, source or diffusive inflow of any
  species (not the advective terms, which grow with a drifted level), but at least what rounding does to the rows for concentrations up to those of the
  data (until 2026-12-24 a hundredth of D c, far above any flow of a thin strip). Before this check, such a solve reported convergence at about 1e14 mol/m^3 (independent review,
  2026-12-23). A transient solve is not affected: its initial state sets the levels.
- **Tags that share edges.** Two tags on the same mesh edges (a side and a selection that lies on it) may not both
  give one species a condition, nor both carry surface reactions (`ValueError`). Advective inflows and the inflow
  warning count each boundary edge once. Tags with a condition claim their edges first, then the others, fewer edges
  first; a tag left with no edge of its own is not listed in `advective_inflow`.
- **A held boundary takes no other condition.** A prescribed concentration holds its nodes, so an
  `inward_species_flux` or a `mass_transfer` of the same species on its edges, or a surface reaction there that
  changes that species, would be ignored; each is a `ValueError` naming both tags, the species and the two
  conditions, the same tag included (before, a flux 5 on a prescribed side left the field unchanged to the bit;
  independent review, 2026-12-23). A surface reaction there that changes only other species is taken. So the way
  out of the refusal of a reaction that consumes the held species is to write only its other species and keep the
  held one in the orders: A -> C on a side where A is held becomes stoichiometry `{C: 1}` with
  `forward_orders: {A: 1}`, which the refusal names.
- `species_transport_residual(mesh, *, concentration, ...)` returns the steady residual, its Jacobian and the free
  unknowns for a given state, for checks and for polishing a solution.

## Validation

The cases, references and bounds were registered before the code, with two amendments before judging: explicit
orders and the separate balance terms (amendment 1), and strip meshes refined in both directions (amendment 2). The
closed forms are in [`refsol.reacting_species`](../galerkin-refsol/reacting_species.md), each checked there against an
independent SciPy solution. The tests are `tests/galerkin/test_species_transport_*.py` and
`tests/galerkin/test_crosscheck_skfem_species_transport.py`; V4 is marked slow. V6, V7's temporal series and V8 take
from minutes to hours on one core, so they are judged by hand with `studies/species_transport_long_cases.py`, outside
required CI, and their rows below give the values measured there. The tests keep one short case of each as a
regression check, marked slow: V6 on 600 × 12 cells (1.55%, against the registered 3%), V8 for a quarter revolution on
nx = 64 (L2 0.0355 ≤ 0.05, minimum ≥ −1% of the peak) and V7's temporal order on nx = 16 against T/256 (2.03 and 2.08,
in the registered band). Their bounds are for regression and are not the judgment; the study runs are.

The results below were measured on 2026-12-22 on the code that adds this page, Linux x86-64, CPython 3.13, under
`OPENBLAS_CORETYPE=Haswell`; the same tests pass under `SkylakeX`. Orders are log2 of the error ratio over the last
two pairs of levels, and each level halves h.

| Id | Case | Gate | Measured |
|---|---|---|---|
| V1 | Danckwerts reactor, first order, Da = 1, Pe = 1 and 10; strip meshes (32, 2) to (256, 16) | L2 order in [1.85, 2.15], H1 order in [0.9, 1.1]; finest L2 ≤ 1e-3; exit ratio ≤ 1e-3 | L2 orders 1.99, 2.00 (Pe 1) and 1.98, 1.99 (Pe 10); H1 ≈ 1.00; finest L2 5.2e-7 and 1.6e-6: met |
| V2 | Thiele effectiveness, slab and disk, φ = 0.5, 2, 5 | slab ≤ 1e-4, order in [1.8, 2.2]; disk ≤ 2e-3, order in [1.7, 2.3] | slab finest 2.9e-7, 2.9e-6, 1.6e-5, orders 2.00; disk 5.7e-6, 6.2e-5, 2.5e-4, orders ≈ 2.0: met |
| V3 | Series A → B → C and reversible A ⇌ B in a slab | L2 order in [1.85, 2.15]; finest L2 ≤ 1e-3 | orders 2.00; finest B 3.8e-6: met |
| V4 | Fisher–KPP front, D = 1e-4 m²/s, k = 1 1/s | least-squares speed over 20–40 s within 1.5% of 2√(Dk) of the three-term reference's; min ≥ −1e-6 | 0.0194704 against 0.0196569 m/s, 0.93%; min 0: met |
| V5 | Robertson kinetics, well mixed, against Radau | A, C ≤ 1e-4, B ≤ 1e-3; spread ≤ 1e-12; ≤ 2000 steps; element closure ≤ 1e-12 | 6.9e-5, 6.9e-5, 2.0e-5; 9.3e-15; 653 accepted, 2 rejected; 1.1e-13: met |
| V6 | Taylor–Aris dispersion, Pe = 20, 1600 × 16 cells | D_eff within 3% | measured in studies: 2.879e-6 against 2.905e-6 m²/s, 0.89%: met |
| V7 | Manufactured, three species, anisotropic and region-wise D, non-solenoidal velocity, A + B ⇌ C with Arrhenius rates, every boundary type | L2 order in [1.85, 2.15], H1 in [0.9, 1.1], with and without SUPG; temporal order in [1.85, 2.15] | 2.000 and 1.000 for A, B and C, both: met; temporal, measured in studies: errors 0.393, 0.0967, 0.0240, 0.00595 (Δt = T/8 to T/64 against T/1024), orders 2.012 and 2.011: met (88 min) |
| V8 | Rotating Gaussian, one revolution, SUPG | L2 at nx = 128 ≤ 0.10; order over 64, 128, 256 ≥ 1.4; min ≥ −1% of the peak | measured in studies: L2 0.0883, 0.0152, 0.00268, order 2.50; minimum −0.32% (nx = 64): met (85 min). Without SUPG, reported only: L2 3.6e-3 at nx = 128, minimum −2.8e-7, cell Péclet up to 244 |
| V8b | Outflow layer, cell Péclet 10, 50 × 1 strip of square cells | SUPG: nodal values within [0, 1] by 1e-3, nodal error ≤ 1e-2; Galerkin: a node below 0 is the expected observation | SUPG: min −0.1375, max nodal error 0.1925: **registered, not met**; Galerkin min −1.392: observed as expected |
| V9 | scikit-fem, same discretization, A + B ⇌ C, mass transfer and a surface reaction, with and without SUPG | max \|Δc\|/max\|c\| ≤ 1e-9 | 9.6e-16 and 3.6e-12: met |
| V10 | Balances | closure ≤ 1e-10 of the largest term; element ≤ 1e-12; heat integral ≤ 1e-12 | at most 5.3e-13; 1.1e-13; equal: met |
| V11 | Jacobian against central differences; Newton iterations | ≤ 1e-6; ≤ 8 iterations | 1.9e-8 and 1.7e-8; ≤ 8 in V1–V3, V7, V10: met |
| V12 | Refusals by name | each refused | met |

V8b cause: the nodal exactness of SUPG is a 1D property. On the triangulated strip the discrete solution of the layer
is not uniform across the strip: at x = 0.98 the bottom node is −0.1375 and the top node +0.1925, against the exact
2e-9. With four elements across, the nodes are −0.1707 and +0.1664. τ in the run equals the registered formula,
9.0e-3, and the same τ on a 1D line of linear elements gives nodal values exact to 1.8e-16
(`species_transport_long_cases.py v8b-1d`), so the parameter is the nodally exact one and the miss is the 2D effect:
the error sits in the outflow layer, in the last column of nodes before the outflow boundary, with opposite signs at
the two edges of the strip. Next action: a crosswind or element-diagonal-aware τ, registered as a stage-2 case, without changing this
bound.

Amendment 2 withdrew the registered V1 check that the profile is uniform across the strip to 1e-12: on triangulated
strips that spread is a discretization effect, not a defect. The measured spread, relative to max c on the finest
level, is reported here as information: 3.5e-6 (Pe 1) and 1.8e-5 (Pe 10), falling by a factor of about 3 per halving of h. One run
on the original ny = 2 meshes is also kept as information: its L2 orders were 1.95, 1.83, 1.56 (Pe 1) and 1.89, 1.67,
1.34 (Pe 10), against 1.99 to 2.00 with the element aspect held fixed.

The injections were each run once, and each made its named check fail: I1 (reaction sign, V2 slab η error 1.27), I2
(a dropped Jacobian cross-term, V11 1.0), I3 (τ = 0 under SUPG: V8b's minimum falls from −0.1375 to −1.392, the
Galerkin value; V8b misses its bound without the injection as well), I4 (Arrhenius exponent sign, V7 orders), I5 (error
estimate × 0.01, V5 error 1.4e-3), I6 (mass-transfer sign, V1 orders), I7 (surface reaction left out of the balance,
V10 closure 2.1e-2), I8 (a stoichiometric coefficient off by one, refused by the element check) and I9 (Robertson with
default orders, V5 off by 100%). The first run of I7 passed: `closure` was then the sum of the residual rows, which
does not see a term missing from the table. It was changed to the sum of the reported terms, as registered, before
the judged runs; that change is post hoc and is reported here.

## Limits

- Solutes in a variably saturated soil, where the water content changes, are transported by
  [`galerkin.richards_solute`](richards_solute.md) in conservative form on the Richards flow; this engine has no
  water content or retardation in its storage.
- **Diluted species only:** no migration (use `electrochemistry`), no Maxwell–Stefan, no porous retardation.
- **A seed far below `concentration_tolerance` that a reaction multiplies** can be lost without a word: the step control
  takes it for nothing and the long steps damp what should grow. A + B → 2B with k = 40 m³/(mol s), A = 1 mol/m³ and one
  output at 3 s ends at B = 1 for a start of 1e-14, but at 6e-15 for 1e-16 (default tolerance 1e-12). Give a tolerance
  below the seed (1e-20 gives 1 for the start of 1e-16; 1e-25 stays lost at it), or start from a larger seed.
- **Advective form:** at an inflow boundary, give the concentration or a Danckwerts mass-transfer condition. A natural
  (zero diffusive flux) or flux condition at an inflow boundary is not coercive in this form, and Newton can stall
  there. Before solving, `solve_species_transport` warns with `InflowWithoutInletValueWarning`, naming each tagged
  boundary where the velocity enters (u·n < 0) and the species that have neither a prescribed concentration nor a
  mass transfer there.
- **SUPG:** nodal exactness for outflow layers holds in 1D only. With SUPG on, negative concentrations can remain in
  an outflow layer: in V8b the minimum is −14% of the maximum. Resolve the layer with the mesh, or check
  `minimum_concentration` and `negative_node_count`. At cell Péclet above 1 without SUPG, the solution oscillates;
  the solve then warns with `CellPecletWarning`, giving the largest cell Péclet number.
- **No clipping of consumption:** a zero-order consumption (forward order 0 in a reactant) proceeds at its full rate
  at any concentration, so the concentration can go far below 0 (c = −49 mol/m^3 in the review's case). Nothing
  stops it at 0. Give the reactant order 1 or more where it can run out, and check `minimum_concentration`.
- **Rates below zero:** a power `c^a` is continued oddly, `c |c|^(a-1)` (odd integer orders are `c^a` already), so a
  negative concentration is not consumed further. With `c^2`, 2A → 0 from c = −0.1 in a closed box fell to −0.125 at
  t = 1 instead of −0.083 (independent review, 2026-12-23). A result whose concentration falls below
  −`NEGATIVE_CONCENTRATION_TOLERANCE` (1e-3) of that species' own largest |c| (and beyond round-off of the largest
  |c| of any species) warns with `NegativeConcentrationWarning`, naming the species and its minimum (over every output
  state of a transient run), where it is (the output time, the node) and the cell Peclet number there, and the likely
  cause by that number (a front the mesh does not resolve above 1; below it, in a transient run, a diffusion layer
  √(D t) thinner than two cells, t from the run's start; a second, negative root of a nonlinear rate); nothing is clipped. Each species is judged on its own scale: one scale for all let an
  inert species at 1000 mol/m³ hide another's undershoot of −0.18.
- **Values are not checked for sign:** a negative prescribed, bulk or initial concentration is accepted (for
  manufactured solutions and deviation variables).
- **Orders:** `forward_orders` (and `reverse_orders`) replace all the default orders of that direction. A species
  the mapping does not name has order 0, even if it is a reactant.
- **Initial state:** in a transient solve a species that `initial_concentration` leaves out starts at 0; the solve
  warns with `MissingInitialConcentrationWarning`, naming it.
- **Reactions act in every region;** there are no per-region reactions or rates.
- **Heat:** one way only; there is no two-way thermal coupling or thermal runaway in stage 1.
- **P1, planar 2D only;** no axisymmetric form.
