# Parameter fitting

**English** | [한국어](../../locales/ko/pages/packages/simcase/fit.md)

[simcase overview](overview.md)

`simcase.fit` fits values of a model document to measured data by weighted least squares, and says how
well the data determine them. A parameter is a physics value or a material value of the document,
with bounds. A data row is a value of the run's `summary.json` with its measurement. Each run is an
ordinary run of an ordinary document: a [sweep point](sweep_point.md) with each parameter's leaf
replaced, as [`optimize`](optimization.md) runs its points. The document format does not change: the
fit is described by a separate spec.

```python
from simcase import fit

result = fit({
    "model": "slab.json",
    "parameters": [
        {"name": "k", "path": "materials.wall.thermal_conductivity",
         "lower": "0.5 W/(m K)", "upper": "10 W/(m K)", "start": "1 W/(m K)"},
        {"name": "q", "path": "physics.heat.inward_heat_flux.right",
         "lower": "0 W/m^2", "upper": "1e5 W/m^2", "start": "5e4 W/m^2"}],
    "data": [{"name": "T1", "result": "derived.T[0]", "value": 312.31, "unit": "K", "sigma": 0.05},
             {"name": "T2", "result": "derived.T[1]", "value": 330.95, "unit": "K", "sigma": 0.05}],
})
result.status                        # "converged"
result.parameters[0]["value"]        # k, in W/(m K)
result.parameters[0]["interval"]     # its 95 % interval
result.jacobian["step"]              # the finite-difference step used
print(result.report())
result.save("out")                   # fit.json and the fitted document as model.json
```

A model may instead be a Python callable, `fit(spec, model=f)`: `f({name: SI float})` returns
`{result: number or list}`, the parameters' bounds are numbers in SI and the rows have no unit.

## The spec

| Key | Value |
|---|---|
| `model` | the model document: a path (relative to the spec file when the spec is a file), or, from Python, a document dict, a `Document` or a callable passed as `fit(spec, model=...)` |
| `parameters` | a list of `{"name", "path", "lower", "upper", "start"}` |
| `data` | a list of rows `{"name", "result", "value", "unit", "sigma"}`, or `{"csv": path, "result": list path}` |
| `level` | the level of the intervals (default 0.95) |
| `absolute_sigma` | `true` (the default when every row has `sigma`): the covariance uses the σ as given; `false`: it is scaled by s² estimated from the residuals |
| `jacobian` | optional: `{"scheme": "forward" or "central", "output_noise": ε, "step": h}`; see [The step](#the-finite-difference-step) |
| `starts` | optional: `{"count": k, "seed": s}`, k searches as [`optimize` draws them](optimization.md#multi-start) |
| `max_evaluations` | the most runs of each start (default 100 (n + 1) for n parameters) |
| `tolerance` | `ftol`, `xtol` and `gtol` of `least_squares` (default 1e-8) |
| `max_nodes` | the node limit each run of a region model meshes under (default 50,000; `null` for none) |
| `curves` | in place of `model` and `data`: several measured curves; see [Several curves](#several-curves) |
| `left_out` | points left out of `data`, each with its reason; see [Points left out](#points-left-out) |
| `accept` | the fit's own warnings acknowledged for `strict`, for every curve, in the form of a physics entry's `accept`: `{"W-FIT-CORRELATED": reason, "W-FIT-REPEATED-ROWS": reason}`; see [Residuals correlated in row order](#residuals-correlated-in-row-order) |

- **A parameter's `path`** is a physics value or a material value that [`sweep_point`](sweep_point.md)
  takes: one quantity of a physics entry (`physics.heat.inward_heat_flux.right`) or a scalar property
  of a local material record (`materials.wall.thermal_conductivity`). One component of a vector
  (`physics.solid.traction.right[0]`) and a value of a convection or a radiation at a face
  (`physics.heat.convection.top.heat_transfer_coefficient`) are taken too. What the sweep refuses is refused in its words.
- **A geometry parameter is refused** (`FitError` at `parameters[i].path`, code `E-CONTRACT`).
  Changing a geometry value remeshes the model, so the residual jumps between neighbouring values and a
  finite-difference Jacobian is not meaningful.
- **Bounds and `start`** are quantity texts in one unit of the leaf's quantity, as for `optimize`.
  `start` defaults to the document's value (the bounds' midpoint for a callable). Each run writes
  each parameter as the shortest text in the bounds' unit that the reader reads back as the exact value.
  A dimensionless leaf (`poisson_ratio`) takes its bounds and `start` as bare numbers or numeric strings (`0.1` or
  `"0.1"`, read as the same number; not `"0.1 1"`, and not a number with an underscore), and each run writes it as a
  bare number.
- **A row's `result`** is a dotted path of `summary.json` to one scalar `{"value", "unit"}` (or a bare
  number), or one entry of a list: `path[i]`, `path[i][j]`. A list may be written as a list or as
  `{"value": [...], "unit"}`, as a document's `results.derived` probes are (`derived.T[2]`).
- **A row's `value`** is a number in `unit`, and `sigma`, its standard deviation, is a number in the same
  unit (a difference: 0.05 degC is 0.05 K). Without `unit`, the value is in the unit the result is
  recorded in. Give `sigma` on every row or on none: without it every row has weight 1 and the noise
  scale is estimated.
- **A CSV file** has the columns `name,value,unit,sigma` (an empty `sigma` for none) and either a `result`
  column or the spec's `data.result`, a list path whose entries the rows are, in order. It must be UTF-8
  text (a leading byte-order mark is taken); another encoding is refused with `FitError` at `data.csv`. Any other
  column (`units`, ` unit`, `Sigma`, `std`) is refused there too, as an unknown key of a JSON row is, so a
  misspelt unit or σ column is never read as absent. A column given twice is refused too. A number is written with a
  decimal point: a decimal comma (0,5) splits the field in two, and a number with an underscore (3_339, which
  Python would read as 3339) is refused. A split field is not always refused: under the header `name,value,sigma`
  the row `T0,338,99` (meant as 338,99) reads as 338 with σ 99; the fit then flags a χ² probability above 0.9999
  (`goodness_of_fit.sigma_check`, below). A row with fewer fields than the header is refused at
  `data.csv[i]`, and every refusal of a CSV row carries the row's line in the file (`FitError.line`, blank lines
  counted).

## How it fits

- **Residuals and cost.** r_i = (y_model,i − y_i) / σ_i in SI. Without σ the search divides every residual by one
  data scale, the spread √(mean (y_i − ȳ)²) of the data in SI (their rms when they do not spread), so neither a fit
  of small outputs (displacements in m) nor one under a large offset (101325 Pa) is stopped by an absolute tolerance; the covariance does not change with that scale, and residuals, cost, s² and s are reported
  in the data's units. The cost is ½ Σ r_i².
- **The search.** `scipy.optimize.least_squares`, trust-region reflective, with the bounds, on the
  parameters scaled to [0, 1] between their bounds, exactly in SI, so a model written in GPa and the
  same model written in Pa fit identically. `x_scale` is 1.
- **A point runs once.** The fit remembers every point it ran.
- **Several starts.** Start 0 is the parameters' `start`; the others are the points of a scrambled Latin
  hypercube drawn from the seed. Each start is a whole search with its own budget. The lowest cost wins
  (a tie goes to the lower start), and `starts` lists every start's point, status, cost and runs.

### The finite-difference step

Solver tolerances make a run's outputs noisy, and a step far below that noise differences the noise, not
the model. The step therefore comes from a stated relative output noise level ε:

- **ε, the output noise:** `jacobian.output_noise` when given. Otherwise, for a document, the largest
  `relative_tolerance` of its physics entries: the value written in the document, else the default of
  its kind's slot table (1e-6 for a slot that states none). A physics entry with no such tolerance
  takes 1e-12 ("a direct solve") only when its kind is in `DIRECT_KINDS`: `electric.steady2d`,
  `joule.steady2d`, `mechanics.elasticity2d`, `mechanics.thermoelastic2d`, `thermal.steady2d`,
  `thermal.transient2d`, `em.electrostatics2d`, `flow.stokes2d`, `mechanics.frame3d` and `mechanics.plate2d`,
  each one direct linear solve (or one per time step) for constant properties. Every other kind is in
  `ASSUMED_KINDS` and takes 1e-6 with the words "an iterative or nonlinear solve with no stated tolerance
  (assumed 1e-6)". The tests check that each kind of the registry is in exactly one of the two, and that each
  direct kind's shipped example reaches no SciPy iterative or eigen solver, root finder, or function named for
  Newton or Picard iteration. A Newton loop written inline is not seen by that check, and a direct kind with
  temperature-dependent properties (a `thermal.steady2d` conductivity table) iterates all the same: state
  `jacobian.output_noise` for such a document. For a callable, ε is the machine epsilon, 2.22e-16.
- **The step h,** in the scaled coordinates (a fraction of each parameter's range): forward h = √ε,
  central h = ε^(1/3), clipped to [√eps, 0.1] or [eps^(1/3), 0.1]. With a callable's default this is
  SciPy's own default step of `2-point` and `3-point` on the scaled box. `jacobian.step` sets h directly.
- **At the optimum the step follows the value, not the bounds.** The Jacobian the covariance is taken from uses,
  for parameter j, the step h × max(|θ̂_j|, 1e-3 × range_j) in SI (`jacobian.covariance_steps`, scaled). With a
  wide range the search's step h × range is coarse against a value much smaller than the range: y = exp(b t) with
  b ∈ [0, 300], σ 0.5 and a stated noise of 1e-6 gave standard errors 0.75 of the true ones and 84 % coverage of
  the 95 % intervals; with the value step they are 0.998 and 94.5 % (200 draws). The cost: one more Jacobian, n
  runs (forward) or 2n (central). Several curves scale each curve's central step by the same factor; a secant
  column of a linear curve is exact and stays.
- **A large offset.** With the default rounding noise (a callable's machine epsilon or a document's direct solve),
  data whose mean is more than 10 spreads from zero take ε × rms / spread of the data for the step: the rounding is
  relative to the output's size (y = 1e6 + a x), not to its variation. A stated noise or tolerance is kept.
- **At a bound** the steps follow SciPy's finite-difference rule: a forward step that would leave the box
  turns round, and a central difference that does not fit becomes one-sided.
- **The step is reported:** `result.jacobian` holds the scheme, the step, ε and where ε came from, and
  `report()` prints a line with them.
- **All the runs of one Jacobian go together** to the worker pool, so a fit with n parameters and w
  workers costs about ⌈(n + 1)/w⌉ runs of wall time per Jacobian.

For a solve iterated to a relative tolerance of 1e-6, a step of 1e-8 differences the iteration's noise:
see F9 under [Validation](#validation). State the noise of such a model, or raise its solver's tolerance.

## The uncertainty at the optimum

With J the Jacobian of r in SI parameters at the optimum, m rows and n parameters:

- **σ given** (`absolute_sigma`): C = (JᵀJ)⁻¹, and each interval is θ ± z √C_ii, z the normal quantile
  (1.960 at 95 %).
- **σ not given:** s² = 2 cost / (m − n), C = s² (JᵀJ)⁻¹, and the intervals use the Student t quantile of
  m − n degrees of freedom (3.182 at 95 % for 3).
- **Correlations:** ρ_ij = C_ij / √(C_ii C_jj).
- **What the data cannot determine.** The fit judges J with each column scaled to unit length. Its
  singular values do not change with the bounds, the units or a parameter's size; they are reported, and
  `identifiability` holds the smallest ratio s_min / s_max and the threshold it is judged against.
  - **The threshold** is τ = max(1e-6, ε / h), ε the output noise and h the step. A forward difference of
    an output with relative noise ε carries an error of about ε / h in each column, so a fixed threshold
    would let that noise hide a direction. With a callable's defaults τ = 1e-6; for a solve iterated to
    1e-6 (h = 1e-3), τ = 1e-3. A larger factor than 1 would withhold well-determined pairs: at ε = 1e-4 an
    exponential with ratio 0.085 keeps its intervals with τ = 1e-2 (F15).
  - A direction whose singular value is below τ times the largest is reported as not determined. It is
    given as a combination of parameters (unit-column and in SI). The parameters whose weight in it is
    above 1e-3 are flagged `not determined` and get no standard error and no interval. A parameter the data
    do not see at all (a zero column) is not determined alone.
  - **The noise of a column.** A difference column carries the output noise of every row, ε |y_i / σ_i| / h in
    the scaled coordinates, whatever the parameter does; under a large output (300 K) that noise can look like
    a determined column. A parameter whose column norm is at most 3 ε ‖y / σ‖ / h (two runs per difference, and
    the scatter of a norm) is not determined alone; `identifiability.column_noise` holds ε ‖y / σ‖ / h.
  - **A small weight in an undetermined direction.** A parameter outside such a direction can still move with it.
    When moving along the direction across the box (as far as every parameter stays within its bounds) shifts the
    parameter by more than its standard error, it is flagged `not determined` and gets no interval.
  - **A column not seen is checked with larger steps.** Such a column is taken again with the step ×10, ×100, … up
    to 0.1 of the range. If the data then see the parameter, the fit is `not_converged` ("the data see b with a
    step of h′ but not at h; fit again with jacobian.step h′ or other starts"). If they never do and no parameter
    moved from its start (a flat start: y = a exp(−b (x + 0.1)) from b = 500), the fit is `not_converged` ("a, b
    are not visible at this point; try other starts"); it is never `converged` there.
  - A parameter whose interval is wider than its bounds is flagged `not determined within the bounds`.
  - A pair with |ρ| > 0.99 is reported as strongly correlated.
  - These flags do not change the optimum.
- **A parameter at a bound** is one whose bound is active, judged at its nearer bound from its position and the
  cost's gradient alone: the gradient g_j = (Jᵀr)_j points out of the box there, and the one-parameter Newton move
  |g_j| / ‖J_j‖² (the other parameters held) is at least its distance to the bound. A parameter correlated with
  one held at a bound is therefore not carried to its own bound. At an interior optimum the move is about 0, so a
  near or a far bound alone decides nothing. And it must be there: within 1e-6 of its range from the bound; a
  Newton move that would reach a bound the parameter is not at leaves it free, and the convergence check then applies
  to it. It is flagged
  `at the lower bound` or `at the upper bound` and gets no standard error and no interval, because the
  linearized covariance holds only at an interior optimum. How wide the bounds are does not matter.
- **An interval that reaches past a bound** (the parameter not at it) keeps the full covariance; its entry gets
  the flag `interval reaches the lower bound` (or `upper`) and `interval_reaches` lists the sides.
- **Beside undetermined parameters, only the undetermined directions are held.** The covariance of the visible
  parameters not at a bound is the inverse of their unit-column normal matrix truncated to the singular directions
  that are kept (the dropped ones are the not-determined directions above). s² and the t quantile use m − rank. A
  parameter gets an interval only when its component in every dropped direction is at most 1e-3; the members of a
  dropped direction are `not determined`. In y = exp(−a b t) + d the data determine a b and d, not a and b: d's
  interval is d's marginal one (half-width 0.00140 at σ 1e-3, 57 of 60 draws covered), not the one with a and b both
  held (0.000438, 27 of 60), and it is not called conditional on a and b. The drift rule above still withholds a
  parameter that a dropped direction moves by more than its standard error with the members held. With nothing
  dropped the covariance is the plain inverse.
- **Conditional intervals.** A parameter at a bound is held at its fitted value (or a flat-column parameter, which no
  direction contains); the others' covariance is taken with it held, and m − n_free degrees of freedom for s². Each
  of their entries says so: `conditional_on` lists those parameters and the flag reads `conditional on a, b`. The
  top-level `conditional_on` lists them too.
- **Near a point where the model's sensitivity vanishes** (y = b² t with b near 0), the linearized interval is not
  reliable: in such a case 15 of 40 draws got an interval and only 8 of those covered the truth.
- **An estimate at a bound** makes the other intervals approximate: they are conditional on that value, and
  for a strongly curved model they cover the truth less often than the level says (see [Limits](#limits)).
  Whenever a parameter is at a bound, `report()` prints "with an estimate at a bound the interval is not a
  95 % one" (with the fit's level), the result's `interval_warning` holds that sentence, and so does the
  `interval_warning` of each parameter entry that has an interval (`None` otherwise).
- **Goodness of fit** (`goodness_of_fit`, also in `as_dict()`), with dof = m − n_free:
  - σ given: `chi_square` = Σ r_i² (2 cost), `reduced_chi_square` = chi_square / dof and `probability`, the
    chi-square survival function at chi_square with dof degrees of freedom (`scipy.stats.chi2.sf`). Below a
    probability of 0.01 the report adds "the residuals are larger than sigma explains; the intervals assume
    that the model is right". Above 0.9999, `sigma_check` and the report say "the residuals are far smaller than
    sigma says (probability …): check sigma; a decimal comma in a CSV field splits a number into value and sigma"
    (else `sigma_check` is `None`).
  - σ not given: `residual_standard_deviation` s = √(Σ r_i² / dof), the s the intervals use.
  - With σ or without, two checks of a misfit that s alone cannot show (rows in their order; for several curves,
    each curve's own in `curves[c].goodness_of_fit`). `runs` is the runs test on the residual signs, with at least
    10 rows and both signs (two-sided, normal approximation: `runs`, `expected`, `probability`). `explained` is
    R² = 1 − Σ w r² / Σ w (y − ȳ_w)², with w = 1/σ² or 1 and at least 3 rows. A runs probability below 0.01, or
    R² ≤ 0 (the model at the fitted values is no closer to the data than their mean), puts a sentence ending "a
    local minimum or a wrong model; try other starts" in the report and in `misfit`. A frequency fitted to
    sin(15 t) from a start of 5 ends at a local minimum, w = 5.10 [4.58, 5.62]: its signs look random (runs p =
    0.65), but R² = −0.81. Neither check can prove a fit right.
  - `correlation`: the test of correlation in row order, below.
- **The polish.** Trust-region reflective stops short of a bound it approaches, so after the search up to three
  Gauss–Newton steps are taken from its end, the parameters at a bound set on it and held; a step is kept only when
  it lowers the cost (for a linear model the first reaches the constrained optimum). `starts` keeps each search's own
  cost.
- **Converged means at the optimum.** At the end the Gauss–Newton step (parameters at a bound held) is compared
  with the standard errors; when it is more than 0.1 standard error of a parameter and more than the difference
  step (the step at the optimum above, the output-noise level: with exact data every standard error is about 0),
  the status is
  `not_converged` ("the search stopped before the optimum: …").
- **The χ² probe** checks what an interval claims. Take the free parameters that are determined and not at a
  bound, and the eigen-directions of their correlation, weakest first. Along each, move by 2 predicted standard
  deviations each way (shortened to the box) and compare χ²'s rise with the linear prediction ‖J δ‖².
  - A move whose predicted rise is below 100 × the output's noise floor (100 (ε ‖ŷ / w‖)²) is lengthened until
    it reaches 100 × that floor; this covers exact data.
  - A rise below the prediction / 4 on a tested side, or a direction that cannot move either way, makes the
    direction's parameters `not determined`, with the words "chi^2 rises by … instead of … along …". Probing then
    goes on to the next direction, and stops at the first direction that passes.
  - χ² *falling* by more than the prediction / 4 means the search stopped early: the fit is `not_converged`, and
    the message names the better point the probe found, to fit again from.
  - Each direction costs two runs, so at most 2n runs (`identifiability.probe`, `probe_runs`, `timings.probe`).
  - In the review's cases the step at the optimum (above) already withholds the ratio, product and k/c intervals.
    In the far-bound limit case (b ≤ 1e10) only the probe sees that the search stopped short: a = 1.64,
    b = 3.85 lowers χ² by 149.
- **A fit that did not converge** gets no uncertainty and no goodness of fit.

## The result

| Field | Meaning |
|---|---|
| `status` | `converged`; `not_converged` (the run budget was spent, or SciPy reported none of its tolerances met); `run_failed` (a run raised; the fit stopped there) |
| `message` | why: SciPy's message, the budget, or the failed run and its error |
| `parameters` | for each: `name`, `path`, `unit`, `value` (in `unit`), `value_si`, `text` (as written into the document), `standard_error` and `interval` (in `unit`, and `_si`), `at_bound`, `conditional_on`, `flags` |
| `covariance`, `correlation` | n × n, in SI; `None` where a parameter has no standard error |
| `singular_values`, `not_determined`, `strongly_correlated` | the identifiability block |
| `residuals` | per row: `name`, `result`, `unit` (SI), `data`, `sigma`, `model`, `residual` |
| `cost`, `sigma`, `dof`, `scale`, `quantile`, `level`, `conditional_on` | as above (`scale` is s², `None` with σ given) |
| `jacobian` | `scheme`, `step`, `output_noise`, `noise_source`, `rule` |
| `identifiability` | `ratio` (s_min / s_max of the unit-column Jacobian), `threshold`, `output_noise`, `step`, `factor`, `floor` |
| `interval_warning` | the sentence above when a parameter is at a bound, else `None` (also in each entry with an interval) |
| `interval_note` | for a document model: "the interval counts the data's noise only; mesh and time-step error are not in it; fit again on a finer mesh (and with a smaller time step) and compare"; `None` for a callable |
| `run_warnings` | each warning of the document runs, once per code and path: `code`, `path`, `message`, `acknowledged` (the document's `accept` reason, or `None`), `runs` (how many runs gave it), `last_run` (whether the run at the reported optimum gave it); sorted by code, then path |
| `goodness_of_fit` | `dof`, `chi_square`, `reduced_chi_square`, `probability` (σ given) or `residual_standard_deviation` (σ not given) |
| `starts`, `evaluations`, `history`, `timings` | every start; the run count; every run (scaled point, SI values, cost, status); seconds |

`result.save(out)` writes `fit.json` and, for a document model, the fitted document as `model.json`.

**Warnings of the runs.** A document run's warnings (a value outside its plausibility band, `W-MAGNITUDE`; P1
radiation in an optically thin medium, `W-RADIATION-THIN`; and every other `W-` code) are not dropped. Each one is
in `run_warnings`. The report lists them after the finite-difference line, and each parameter's line names the last
run's unacknowledged codes after its interval: "(unacknowledged in the last run: W-MAGNITUDE)". A warning the
document acknowledges with `accept` is listed with its reason and is not named beside the interval.
`fit(..., strict=True)` follows the [strict rule](document_format.md#diagnostics) of `run --strict`: finish, then
refuse. The fit runs as it would without strict. At its end, an unacknowledged warning raises `FitError` (code
`E-FIT-STRICT`, at the first such warning's path). That covers a model document (each curve's, with its `case`)
with an unacknowledged warning or an assumed library datum, a run's warning and the fit's own. The message names
each code with its path and the number of runs that gave it. The error carries the finished result as
`FitError.result`, which can be saved as a plain fit's would be. The ν 0.495 cantilever's `W-MAGNITUDE` is the
document's own, so a strict fit of it finishes and then refuses that code. With that value accepted, its P1 runs
still raise `W-P1-LOCKING`, which is refused at the end with its run count unless the physics entry's `accept`
names it. There is no fit command line, so nothing exits with code 3.

**What the interval leaves out.** An interval is the data's noise carried through the linearized model at the
optimum. A document model's discretization error is not in it: a plane-strain cantilever of ν 0.495 on a 1 mm P1
mesh fits E = 7.06 [6.99, 7.13] MPa against a true 10 MPa (the element locks). The result's `interval_note` says
so, and fitting again on a finer mesh shows how far the value moves.

**Failures and refusals.** A run that raises, or returns a result that is not finite, ends the fit with
`run_failed` and the run's words; no penalty value replaces it. `FitError` (a `DocumentError`) refuses,
at its path in the spec: a parameter without both bounds, `lower` not below `upper`, `start` outside the
bounds, bounds in two units or of another quantity, a geometry path, a path the sweep refuses, two
parameters on one value, a repeated name, an unknown key, `sigma` on some rows only, σ ≤ 0, a `level`
outside (0, 1), a step or noise level out of range, fewer rows than parameters (or not more, without σ),
`workers` with a callable. At the first run it refuses a row whose result is not one scalar of
`summary.json`, or whose unit is not one of that result's quantity, and a CSV whose rows are the entries of
`data.result` by their place when its row count (rows left out included) is not that list's length: one row lost
would shift every row after it (`E-CONTRACT` at `data.csv`, with both counts).

## Residuals correlated in row order

The intervals assume independent residuals. A finely sampled time series or profile breaks that: neighbouring
residuals are positively correlated, and the intervals are too narrow. For the line y = a + b t on 200 evenly spaced
points with AR(1) noise of lag-1 correlation 0.8, the 95 % interval of b covers the truth in about half the draws
(0.501 in closed form). So each curve's residuals are tested, in row order, and a curve that fails is flagged. No
corrected interval is given.

- **The statistic.** Durbin–Watson d = Σ (e_i − e_{i−1})² / Σ e_i² over the curve's fitted rows, where e_i is the
  weighted residual (r_i / σ_i, or the residual over the curve's scale without σ). `phi` = 1 − d / 2 estimates the
  lag-1 correlation. The order is the data order: the JSON list's, or the CSV's rows. Rows left out are removed and
  the rest keep their order, and no difference crosses from one curve to the next. The spec has no time or position
  column.
- **The probability.** p = P(d ≤ d observed) under the fit's own linearized null: the residuals are the noise
  projected off the columns the fit moves at the optimum. Those are the visible parameters not at a bound, with
  amendment 5e's dropped directions truncated. With two curves or more each curve is judged on its own Jacobian:
  its weighted residuals are first projected off its own columns (on that support), d is taken over what remains,
  and the null is the complement of that projection, exact for white noise of any scale. Without it, another
  curve's error in a shared parameter put a smooth trend into a quiet curve's residuals: with A: y = a + b t at
  noise 0.05 beside B: y = b + c t² at 1.5 and no σ, A was flagged in 9.2 % of right fits. The price: a smooth misfit
  that a shared parameter could absorb is not seen by this test; the disagreement test covers it. One curve is
  computed as before. p is exact by Imhof's integral up to 2,000 rows in all (5,000 rows took 31 s for a line).
  Above that it comes from the first two moments of d (a beta law on [0, 4]), which at 2,000–5,000 rows agrees with
  the exact p within 10 % (gate C13). `method` says which was used. When the integral does not converge the curve is
  not tested (`reason` says so), and strict does not refuse it.
- **When a curve is tested.** It needs at least 10 rows and 5 effective degrees of freedom, and residuals above the
  model's output noise: their RMS must be more than 10 × that of ε |ŷ_i|. Exact data would otherwise be judged on
  solver rounding. `tested` and `reason` say why a curve is not tested.
- **The decision.** Only the lower tail is used, so only positive correlation is tested: negative correlation would
  make the intervals too wide, not too narrow. A curve is flagged when p < 0.01; with several curves, by Holm's
  step-down over the tested curves.
- **What a flag does.** The curve's `goodness_of_fit.correlation` (`order`, `d`, `phi`, `probability`, `method`,
  `tested`, `reason`, `flagged`) records it. The fit's `warnings` get `{"code": "W-FIT-CORRELATED", "path": "data"
  or "curves[c].data", "message", "acknowledged"}`. The message reads:

  "the residuals [of curve B] are correlated in row order (Durbin–Watson d = …, lag-1 correlation about …, p = …):
  either the noise is correlated or the model misses a smooth trend in the data; the intervals assume independent
  residuals and a right model, and are too narrow then"

  A wrong model gives correlated residuals too, and so do coarsely rounded data, whose rounding errors follow the
  trend; the message does not say which cause it is. For a quadratic
  truth fitted by a line (white noise, gate C14) this warning, the runs test, and the χ² misfit sentence all fire,
  while R² stays near 1. Every interval is marked "too narrow if the residuals are correlated (W-FIT-CORRELATED)" in
  `interval_warning`, after the bound sentence when there is one ("; " between them). The status stays `converged`,
  and the estimates and intervals are unchanged. The report adds, whenever a curve was tested, "only positive
  correlation is tested; negative correlation would make the intervals too wide, not too narrow".
- **Strict and accept.** `fit(..., strict=True)` refuses a fit with an unacknowledged `W-FIT-CORRELATED` with
  `FitError` (code `E-FIT-STRICT`, path `data` or `curves[c]`) after the fit, as every strict refusal is (see
  above), with the finished result on the error.
  `accept` acknowledges it with a reason, in the shared form of a physics entry's `accept`: the spec's
  `"accept": {"W-FIT-CORRELATED": "the bench drifts"}` for every curve, a curve's own `accept` for that curve.
  `W-FIT-REPEATED-ROWS` is acknowledged the same way. `accept` takes no other code (refused at `accept.<code>`); a document run's warnings are acknowledged in the
  document.

## Checks and differences without a fit

For a front end (Studio's [fit page](studio_fit.md) uses only these and `fit`):

- `fit_check(spec, model)`: the fit's own checks without a run; `{"rows", "parameters"}` (each with `name`, `path`,
  `unit`, `quantity`, bounds, `range` and the maps `si(u)`, `scaled(si)`, `text(si)`), or `FitError` at its path.
- `fit_parameter(tree, path)`: one leaf's verdict, `{"value", "quantity", "refusal"}`, or `None` without a value.
- `fit_difference_points(x0, step, scheme)`: the points of one Jacobian at a scaled point, by the fit's rule, with
  `combine(f0, values)` and the one-sided mask.
- `fit_read(summary, result)`: a data row's `(value, unit)` in a run's summary.
- `fit(..., on_run=f)`: `f(point, summary)` after each document run (`summary` `None` for a failed run).
- `fit(..., strict=True)`: finish the fit, then refuse a warning nobody acknowledged (a model document's, a run's, or
  the fit's own: `W-FIT-CORRELATED` and `W-FIT-REPEATED-ROWS` unless the spec's `accept` acknowledges them), with the
  result on the error (above).

## Several curves

One parameter set can be fitted to several measured curves at once: curves from several documents, or from
several load cases of one document. The spec then gives `curves` in place of `data` (both are refused at
`curves`), and `model` is optional: the document a load case starts from.

```python
result = fit({
    "model": "slab.json",
    "parameters": [{"name": "k", "path": "materials.wall.thermal_conductivity",
                    "lower": "0.5 W/(m K)", "upper": "10 W/(m K)", "start": "1 W/(m K)"},
                   {"name": "Q", "path": "physics.heat.heat_source_density",
                    "lower": "1e5 W/m^3", "upper": "1e7 W/m^3", "start": "5e5 W/m^3"}],
    "curves": [
        {"name": "source", "case": {"physics.heat.inward_heat_flux.right": "0 W/m^2"},
         "data": {"csv": "source.csv"}, "sigma": "0.05 K"},
        {"name": "flux", "case": {"physics.heat.heat_source_density": "0 W/m^3"}, "parameters": ["k"],
         "data": {"csv": "flux.csv"}, "sigma": "0.05 K", "weight": 2}]})
```

| Curve key | Value |
|---|---|
| `name` | required, 1–64 characters, unique |
| `model` | the curve's own document (a path, a dict, a `Document`) or callable; without it the spec's `model` |
| `case` | `{leaf path: value}` applied once with `sweep_point` to the curve's document (a load case; any leaf the sweep takes, geometry included, since it does not change during the fit) |
| `data` | the rows, in the format of the spec's `data` (a list or `{"csv", "result"}`) |
| `sigma` | the σ of every row of the curve (a quantity text in the rows' unit, or a number in SI for a callable) |
| `weight` | a number above 0 (default 1) |
| `parameters` | the names of the spec's parameters the curve's model takes (each at its `path`), or `{name: path}` for a document that names the value elsewhere; without it every parameter |
| `left_out` | points left out (see [Points left out](#points-left-out)) |
| `accept` | `{"W-FIT-CORRELATED": reason, "W-FIT-REPEATED-ROWS": reason}` for this curve alone (see [Residuals correlated in row order](#residuals-correlated-in-row-order)) |

- **Residuals.** Row i of curve c: r_i = √w_c (ŷ_i − y_i) / s_i, with s_i the row's σ, the curve's `sigma`, or,
  without σ, the curve's own data scale d_c (its spread, else its rms, else 1). The cost is ½ Σ r_i² over every curve.
- **What a weight means.** With σ given (and `absolute_sigma` true) σ is the noise and a weight is emphasis: the
  covariance is the sandwich (J_σᵀ W J_σ)⁻¹ (J_σᵀ W² J_σ) (J_σᵀ W J_σ)⁻¹, which is (J_σᵀ J_σ)⁻¹ when every weight is
  equal; a weight never makes the intervals tighter than σ allows. Without σ a weight states the curve's relative
  noise, and each curve gets its own noise scale: ŝ_c² = Σ e_i² / dof_c over its rows (e_i the unweighted scaled
  residual), dof_c its effective degrees of freedom from the hat matrix; the covariance is the sandwich with those
  scales, and each interval uses t with the Welch–Satterthwaite degrees of freedom of its parameter (`dof` in its
  entry). A curve with fewer than 3 effective degrees of freedom takes the pooled scale, and the report says so.
  Weights raise the false alarms of the misfit test: with weight 100 on the longer of two curves, 32 of 300 correct
  fits said "a local minimum or a wrong model", against 5 of 300 with every weight 1. Test a model with σ only
  (every weight 1), and add weights after it fits.
- **Runs.** Each curve runs at its own parameters, and a column of a parameter a curve does not take is exactly 0 in its
  rows. All runs of a Jacobian go to the workers together.
- **The Jacobian with two curves or more.** At the first Jacobian each curve is run twice more per parameter, at 0.1
  and 0.2 of the range; when every second difference is within the rounding of its outputs, the curve is linear in
  that parameter and its column is the secant over 0.1 of the range (exact up to that rounding, about 1e-15 relative
  for the test models and below 1e-9 for outputs near 1e6). Otherwise the column is a central difference with the
  curve's own step, (ε_c ρ_c)^(1/3), ρ_c its rms over its spread (relative accuracy about (ε_c ρ_c)^(2/3)). The
  search keeps the first decision; the polish and the uncertainty test linearity again at the fitted point, so a
  parameter linear only near the start gets a central difference there (`jacobian.linear` lists, per curve, the
  parameters the final Jacobian took as linear). One curve keeps the step of
  [The step](#the-finite-difference-step); τ and the convergence check keep that step in all cases.
- **Output noise.** The largest of the curves' (each by the rule of [The step](#the-finite-difference-step));
  `noise_source` names the curve.
- **Identifiability.** The rules above run on all rows together. Each curve's own rows are also judged
  (`curves[c].not_determined`): a parameter that the curves together determine and no curve alone does is flagged
  `determined only by the curves together`; a parameter taken but seen by no curve is `not determined`, with
  `seen_by: []`.
- **Only one curve checks it.** Among the curves that determine a parameter j by themselves, c is the one with the
  smallest standard error from its own rows, SE_c(j). Each curve uses its own noise scale, and amendment 5e's
  truncation applies.
  - **SE_add(j)** is the other curves' standard error of j. It comes from the fit restated with c's rows on their
    own copy of j, every other curve's rows on j, and every other parameter shared. It is infinite when j is then
    not determined.
  - **F = SE_add / SE_c.** F measures the check with the shared parameters taken from all curves.
  - **When F > 10**, the parameter's `flags`, its line in the report and its `one_curve` entry ({curve, factor},
    factor `null` when infinite) name c. The words are `only curve 'flux' determines k; nothing else in these
    data checks it` when F is infinite, and `only curve 'A' determines a well; the other curves check it only to a
    standard error 24 times larger` when it is finite.
  - For two curves of one design whose parameters do not correlate, F is σ_B/σ_A.
  - An error of the named curve alone (a wrong load, a calibration) then moves the parameter with no warning. In the slab of M5, the curve `flux` written
  with an inward flux of 1000 W/m² where its data were made with 1200 gives k = 1.665 [1.655, 1.676] W/(m K)
  against a truth of 2, a chi-square of 4.09 with 8 degrees of freedom (probability 0.85), and only `not testable`
  from the disagreement test below; the flag is the line that says no other row checks k.
- **Goodness of fit per curve** (`curves[c].goodness_of_fit`): its effective `dof` (Σ over its rows of the diagonal
  of (I − P)(I − P)ᵀ, P the hat matrix), with σ its chi-square and probability, without σ its residual standard
  deviation and `noise_scale` (`own` or `pooled`).
- **A curve that disagrees** (`curves[c].disagreement`, two curves or more), linearized at the optimum (exact for a
  linear model): the curve's residuals at the fit of the other curves, in the directions those curves determine,
  against their covariance and the curve's own noise. Only the difference between the curves is tested, in the
  directions the curve's own fit determines (`k_removed` says how many it does not). With σ a chi-square test with
  k degrees of freedom; the curve's own misfit is reported on its own (`own`: its chi-square at its own fit, dof and
  probability; below 0.01 the report says "curve c: the model does not fit this curve by itself"), and when every
  curve's own probability is below 0.01 the report says "the model fits none of the curves by itself … the model is
  wrong for all of them, or sigma is understated" instead of any disagreement (`misfit_all`). Without σ a Welch-type
  F test, with the curve's own scale from its own fit and the others' from theirs, and degrees of freedom by
  Welch–Satterthwaite on the trace; a curve on the pooled scale takes the pooled extra sum of squares, Σ RSS_j /
  Σ (n_j − r_j) over every curve at its own fit, with that many degrees of freedom (none left: not judged). `shift_without` gives the change of each estimate, in standard errors, if the
  curve were dropped. **Holm step-down:** the curve with the smallest probability is flagged when it is below
  0.01 / K (K curves), then leaves the reference set, and the remaining curves are tested again against 0.01 / (K − 1),
  and so on; so one biased curve does not flag the rest, and an unbiased fit flags a curve with a chance of at most
  0.01. Flagged curves are in `disagreeing`, in order, with a sentence each in the report; `holm` in a curve's entry
  gives the round and threshold. `disagreeing` means "these curves do not agree with each other", not "drop these":
  with two curves the data cannot tell which one is wrong, so both are listed and the report says "curves A and B
  disagree (probability p): with two curves the data cannot tell which one is wrong" (which curve the step-down
  picks can change with the BLAS kernel). Nothing here changes an estimate or an interval.
- **An error shared by all the points of a curve** (a calibration error per curve: every point of the curve shifted
  by the same amount) is not in σ, and the intervals do not count it. With such a shift of 0.5, 1 and 2 σ, the 95 %
  interval of the shared parameter covered its truth in 73, 49 and 25 % of the draws, and 42, 52 and 38 of 200
  misses came with no warning at all. The remedy is an offset parameter per curve. A callable curve takes one
  today; each offset then carries the flag above, since only its own curve sees it:

  ```python
  t = np.linspace(0.0, 4.0, 12)

  def decay(offset):
      return lambda v: {"y": v["a"] * np.exp(-v["b"] * t) + v[offset]}

  result = fit({
      "parameters": [{"name": "a", "lower": 0.1, "upper": 10, "start": 1.5},
                     {"name": "b", "lower": 0.01, "upper": 5, "start": 0.5},
                     {"name": "off_A", "lower": -1, "upper": 1, "start": 0},
                     {"name": "off_B", "lower": -1, "upper": 1, "start": 0}],
      "curves": [{"name": "A", "model": decay("off_A"), "parameters": ["a", "b", "off_A"],
                  "data": rows_a, "sigma": 0.02},
                 {"name": "B", "model": decay("off_B"), "parameters": ["a", "b", "off_B"],
                  "data": rows_b, "sigma": 0.02}]})
  ```

  On two curves of 2 exp(−0.8 t) with σ 0.02, each shifted by one draw of N(0, σ), b's 95 % interval covered 0.8
  in 120 of 200 draws without offsets and in 190 of 200 with an offset per curve. A document curve cannot declare
  an offset today: a parameter is a leaf of the document, and a document has no leaf that adds a constant to a
  result (see [Limits](#limits)).
- **A model without an offset the data have.** A decay fitted without the offset its data carry: at 1 σ 112 of 150
  reports were clean and the amplitude's interval covered its truth in 6 % of the draws; at 2 σ 14 of 150 reports
  were clean, at 5 σ none. A clean report does not show that the model is complete.
- **Refused** (`FitError`, `E-CONTRACT`, before any run): a repeated curve name; one CSV file (the same path or the
  same bytes) in two curves; a curve equal to another (the same model and the same rows: a copy); a weight that is 0,
  negative, not finite or not a number; a curve without rows or with every row left out; a parameter no curve takes;
  a curve naming an unknown parameter; σ on some curves only; a curve `sigma` beside row σ; documents and callables
  mixed; a `case` on a callable or on a value a parameter of the curve fits; one value of a curve's model named twice, by two
  parameters or two keys of its `case`, however the paths are written; no `start` when the documents hold
  different values.
- **A warning, not a refusal:** a row that two curves of the same model hold with the same result, value, unit and
  σ is kept (repeated measurements can agree) and reported as `W-FIT-REPEATED-ROWS` in `warnings` and the report. The spec's `"accept": {"W-FIT-REPEATED-ROWS": "<reason>"}` (or the row's own curve's `accept`) acknowledges it, in the same form as `W-FIT-CORRELATED`'s: the warning then carries the reason (`acknowledged`, and "(acknowledged: …)" in the report), and strict does not refuse it. The reason has 1 to 200 characters.
- **The result** is `simcase-fit-v2`: every field above, with `curves`, `left_out`, `disagreeing`, `warnings`,
  `documents` (each curve's fitted document; `save` writes them as `curve-<k>.json`), a `curve` in each `residuals`
  and `history` entry, and `dof` and `quantile` in each parameter entry. Without σ and with several curves, `cost`
  adds each curve's cost in its own data units, and `scale` is `None` (each curve's scale is in its block). The spec
  in the current form (`model` and `data`, no `left_out`) gives `simcase-fit-v1` exactly as before, and one curve
  in the `curves` form gives the same numbers bit for bit.

## Points left out

A point can be left out of a fit without editing its file: `left_out` (in a curve, or at the top of the spec in the
current form) is a list of `{"row": name, "reason": text}`. The reason is required: 1–200 characters on one line,
kept as written. The row is still read at every run (its result must exist), but it is in no residual, count, degree
of freedom or goodness of fit: the fit equals the fit of the data without it, bit for bit. The result's `left_out`
lists each with its curve, name, CSV line, result, value, unit, σ, reason and, at the optimum, the model's value and
the residual. The report adds one line after the goodness of fit:

    left out: 2 of 12 points (not in the fit): T3 (line 5): the probe came loose; T7 (line 9): outlier

or `left out: none of 12 points`; 12 counts every row given. Refused at its path: an unknown row, a row named twice,
a missing, empty, too long or multi-line reason, every row of a curve left out.

## Worker processes

`fit(spec, workers=N)` runs every run of a document model in N worker processes, those of
[`run_points`](sweep_point.md#running-points-run_pointspoints--workersnone-max_nodes50_000-on_resultnone):
spawned on every OS, one BLAS thread each, and a script needs the `if __name__ == "__main__":` guard. The
points of one Jacobian run together. Each result is taken by its point's index, not in the order the
workers finish, so the fit is the same bit for bit with any number of workers and against a serial run
at one BLAS thread (set `OPENBLAS_NUM_THREADS=1` for that). One pool serves the whole fit. A callable model
is evaluated in this process and takes no workers.

## Limits

- **Linearized intervals.** The intervals come from the Jacobian at the optimum. They can mislead for a
  strongly nonlinear model, an optimum on or near a bound, or data that determine a direction poorly.
  There are no profile-likelihood intervals.
- **No priors or regularization.**
- **Data are summary scalars and list entries.** A probe at a point is a document's `results.derived`
  probe; time histories are not data.
- **No geometry parameters** in this version (they remesh).
- **The output noise** is read from `relative_tolerance` slots only; a kind whose iteration stops by
  another tolerance (`temperature_tolerance`, for one) needs `jacobian.output_noise` stated.
- **The step is a fraction of each parameter's range.** For a parameter with very wide bounds the absolute
  step is large; a nonlinear parameter then gets a coarse difference. Keep the bounds of a nonlinear
  parameter within a few orders of magnitude of its value, or state `jacobian.step`.
- **Strongly curved models.** For y = θ² at five points with θ = 0.1 and σ = 0.05 (400 draws, no gate), the
  fit put θ at the lower bound in 31 % of the draws and gave no interval there; the linearized intervals given
  covered the truth in 88 % of their draws, not 95 %.
- **A small weight in a direction that is not determined.** A parameter whose weight in such a direction is below
  1e-3 keeps its interval only while moving along the direction across the box shifts it by less than its standard
  error; otherwise it is `not determined` (a review found a = 1.003574 ± 4.2e-6 with the truth 1 before that rule).
- **A nonlinear parameter with a very far bound.** y = exp(−b x) with an upper bound of 1e10 on b gets a coarse step
  and can end far from the truth (b = 0.61 against 2, misfit probability 0, in a review's case). The convergence check
  reports such a search `not_converged` in the test case; a misfit probability below 0.01 also says so.
- **Several curves.** The disagreement test is linearized at the optimum, and its F test without σ uses an
  approximate (Welch–Satterthwaite) number of degrees of freedom. Correlated errors within or across curves, a noise
  scale per curve with σ given, and refits without each curve are not in this version. An offset per curve can be
  declared for a callable curve only; for a document curve it is the next piece: a curve key that adds a fitted
  constant to each of its rows.
- **Two exponentials.** y = a1 exp(−b1 t) + a2 exp(−b2 t) started the other way round converges with the pairs
  swapped (a1, b1 come out as the other term's a2, b2): the fit is the same, the names are not. Read the terms by
  their values, or give the two rates bounds that do not overlap.
- **Studio:** the [parameter-fit page](studio_fit.md) at `/fit` runs a fit of a `thermal.steady2d` or
  `mechanics.elasticity2d` document; there is no command-line command and no MCP tool yet.

## Validation

Tested in [`tests/simcase/test_fit.py`](../../../tests/simcase/test_fit.py) (callables) and
[`tests/simcase/test_fit_documents.py`](../../../tests/simcase/test_fit_documents.py) (documents). The
gates were registered with their thresholds before the code.

| Gate | Check | Threshold | Measured |
|---|---|---|---|
| F1 | y = a exp(−b t), 20 points t ∈ [0, 2], σ = 0.02, truth (1, 2), a ∈ [0, 10], b ∈ [0.5, 4], 400 seeded draws: coverage of each 95 % interval, σ known and unknown | 91.7 % to 98.3 % | known: a 97.25 %, b 94.75 %; unknown: a 96.0 %, b 94.75 % |
| F1 | mean of the 400 estimates against the truth | within 3 standard errors of the mean | −0.30 (a) and −0.06 (b) standard errors; no flag in any draw |
| F1-doc | slab, 300 K on the left, a source of 1e6 W/m³, an inward flux on the right; the material conductivity (2 W/(m K)) and the flux (2e4 W/m²) from five probes with 0.05 K noise | truth in each 95 % interval; within 1 % | k = 1.99744 (−0.13 %), q = 19958 W/m² (−0.21 %); both inside |
| F2 | y = A θ, A 20 × 3, σ per row: the normal equations and (AᵀWA)⁻¹; σ unknown with s² | 1e-9 (θ), 1e-6 (C) relative | θ 2.4e-15; C 1.1e-9 (σ known), 3.0e-9 (σ unknown) |
| F3 | y = a b x: one direction not determined, along (a, −b) | ratio < 1e-6; angle ≤ 1e-3 | ratio 8.7e-10; angle 0 |
| F3 | y = a b x + 0.1 a x²: ρ against the closed form | 1e-6 | ρ = −0.9999558, error 3.5e-12, flagged |
| F3-doc | both faces at 300 K with a source: fitting the source and k | not determined, or ρ beyond ±0.99 with intervals wider than the bounds | not determined (ratio 1.0e-10 against τ = 1e-5) |
| F3-doc | k alone with the source known | truth inside; within 1 % | k = 1.99944 (−0.03 %), inside |
| F3-doc | a Joule heated rectangle iterated to a relative tolerance of 1e-6: the reference electrical conductivity and the thermal conductivity, which only show as a ratio | not determined, or ρ beyond ±0.99 with intervals wider than the bounds | not determined: ratio 1.4e-5 against τ = 1e-3, a margin of 71 (ε = 1e-6 read from the tolerance, h = 1e-3) |
| F4 | against `least_squares` called directly (forward and central); this checks the wiring, not that the optimum is right | θ 1e-8, cost 1e-12 relative | θ 1.8e-10 / 1.6e-13, cost 4.4e-16 |
| F5 | a bump at 2 and a lower one at −2: one start from −2.5; eight starts | the local and the global minimum | p = −1.84 and 1.95; eight starts listed |
| F6 | an optimum on a bound; a modulus in GPa against Pa; a failed run; refusals | flagged, no interval; 1e-12 | flagged `at the lower bound`, no interval; the other flagged `conditional on a`; equal; `run_failed` with the words |
| F7 | workers 1 and 2 against a serial run (two at most on the test machine); a stand-in pool that returns each batch in reverse order | bit for bit | identical, 33 runs each; reversed order identical |
| F8 | what this piece adds to the default pytest run; any test over 30 s | at most 60 s; marked slow | as first measured on a freshly started machine at one thread, `pgrep` 0 before and after: the four files of the single-curve tests 155.92 s (SkylakeX) and 152.30 s (Haswell), the four files of several curves 49.20 s and 48.54 s, with `-m "not slow"` 72.85 s and 40.87 s; no test over 30 s (longest 8.6 s): **registered, not met**. Post hoc: the fast tier of pull requests leaves out only the tests listed in the shard tables, not those marked slow (the marker is read by the workflows that run `-m "not slow"`); the tables list a test from 45 s, and none of the 447 slow tests takes 9 s, so none is listed and pull requests run them all: the eight files' 782 tests take 213.1 s (SkylakeX) and 209.9 s (Haswell) in the fast tier at one thread, the times in `tools/shards/added/simcase-parameter-fit-multi-p8.json` |
| F14 | the bound case against the F1 model on one draw | the interval warning in the report and the result for the bound case; neither for F1 | shown (and in b's entry; "90 %" at level 0.9); none for F1 |
| F9 | the F1 model solved by an iteration warm-started and stopped at 1e-6, three data seeds: a 1e-8 step against the step from ε = 1e-6 | naive: error ≥ 0.3 or withheld; chosen ≤ 0.03 | naive: not converged in 300 runs, withheld, each seed; chosen (h = 1e-3): 2.66e-3, 2.65e-3, 2.68e-3 |
| F10 | m − n = 3, σ unknown: interval half-width / standard error; the standard errors against the closed form | 3.182 ± 5e-4 (NIST/SEMATECH e-Handbook, 1.3.6.7.2); 1e-9 | 3.18245; σ given 1.95996 (1.960); standard errors **2.02e-8, registered, not met** since the step at the optimum follows the value (round 5): a forward difference at √ε rounds to about 1.5e-8 relative at a value-sized step |
| F11 | y = a b x with relative output noise ε = 0, 1e-8, 1e-6, 1e-4 (stated) | the direction reported, no interval, each time | reported each time: ratio 8.7e-10, 3.6e-5, 3.6e-4, 3.7e-3 against τ = 1e-6, 1e-4, 1e-3, 1e-2 (margins τ / ratio 1146, 2.78, 2.78, 2.74) |
| F15 | y = a exp(−b t) on t ∈ [1, 2] (unit-column ratio 0.085) at output noise 1e-4 | both intervals given; standard errors within 10 % of the exact model's | given; τ = 1e-2; standard errors 2.8 % and 5.0 % from the exact ones |
| F16 | y = a + b x, a ≥ 0 near its bound (truth 0.02), σ = 0.05, 200 draws | b covered in at least 92 %; at the bound exactly when active; the reaches flag where it applies | **91.5 % (183 of 200), registered, not met**: a at its bound in 57 draws, where b covered 47 (the conditional interval is narrow); the bound and flag rules hold in every draw (126 flagged) |
| F13 | the F1-doc data fitted by the slab without its source; and F1-doc | the misfit's report says the residuals are larger than sigma explains; F1-doc's does not | misfit: reduced chi-square 4.6e4, probability 0, sentence shown (k and q also not determined: without a source only q/k shows); F1-doc: reduced chi-square 0.118, probability 0.949, no sentence |
| F17 | y = a + b x, a ∈ [0, 10], b ∈ [0, 3], truth (−0.05, 2.98), σ = 0.05, 30 seeds | the optimum equal to `lsq_linear`'s within 1e-6; a at its lower bound; b, interior there, not at a bound and with an interval | each of the 30 seeds (before the fix b was called `at the upper bound` in 13) |
| F19 | y = 300 + a x with an unused b, σ = 0.05, output noise 1e-5 stated | b not determined, no interval; a's interval holds the truth | as required (before the fix: b got a standard error and the fit ended `not_converged`) |
| F18 | the bar, 20 readings of its largest displacement in mm with 0.2 % noise and no σ, start 150 GPa; and the F1 model with `tolerance` 0.5 | converged, within 0.5 %, truth inside; the early stop `not_converged` | E = 200.07 GPa (+0.04 %), interval [199.91, 200.24], 12 runs (before the fix: E = 150 GPa after 2 runs, `converged`); the early stop: **converged within 0.1 standard error of the full fit, registered, not met** since the polish of amendment 4 finishes the search |
| F20 | y = 101325 + a x, a ∈ [1, 3], start 1.5, no σ | a = 1 at the bound and converged, or not_converged; never the start | a = 1.0 at the lower bound, converged (before the fix: a = 1.5, converged after 2 runs) |
| F21 | y = a exp(−b (x + 0.1)) from b = 500; with eight starts; and y = 300 + a x + 0.1 b x (ε 1e-5) | not_converged with "try other starts"; converged with b within 3 SE of 3.03; not_converged naming a larger step | as required: b = 2.997 ± 0.027 from eight starts (before the fix: the start returned `converged`) |
| F22 | y = (a + 1e-4 b) x + (b − c) x², the direction (b, c) not determined | a has no interval | as required (before the fix: a = 1.00075, interval [1.00034, 1.00115], truth 1, "conditional on b, c") |
| R1 | 200 random linear fits, offsets 0, 300, 1e6, random bounds, σ or none (seeds 0–19 by default, 20–199 slow) | each at the brute-force constrained optimum (cost within 1e-6) or not_converged | 200 of 200 (before the fix: 30 failed) |
| F26 | a host and an inclusion with only their temperatures prescribed (only k_i / k_h is seen), central, bounds 0.01–400: six starts × exact data without σ, exact with σ 0.05 K, noisy; the review's 20 × 20 mm case through the Studio routes, data rounded to 0.01 K, no σ, seven starts | no interval for either conductivity, and no band on the page | as required on both kernels (before the fix the review's case gave k_h 0.501 [0.431, 0.571] with a band from (0.1, 0.1), and exact data without σ an interval of zero width) |
| F27 | y = exp(−a b t), σ 1e-6, six starts × four seeds × two schemes; the review's 24 draws in 24 configurations of upper bound, stated noise and scheme | no interval for a or b | as required on both kernels (before: up to 24 of 24 tight) |
| F28 | a transient slab whose data see only k / c, three starts, exact and noisy | no interval for k or c | as required on both kernels |
| F29 | the probe on well-determined fits: every coverage gate above, R1, the several-curves gates; a document fit of one parameter | verdicts unchanged; the interval kept; at most 2n probe runs | as required; the cantilever's E keeps its interval with 2 probe runs |
| F36 | beside undetermined parameters (post hoc, amendment 5e): y = exp(−a b t) + d and exp(−a b c t) + d (σ 1e-3, truth d = 0.1), and a1 + a2 + b t (σ 0.1), 200 draws each (60 by default) | the determined parameter covered in 184–197 of 200 (52–60 of 60); the members without an interval in every draw | as required on both kernels: 57, 57 and 56 of 60 (before the fix: 27, 27 and 46 of 60; 92, 92 and 140 of 200) |
| F37 | the first case as two curves of ten points | as F36 | as required (before: 27 of 60, 92 of 200) |
| F30 | y = a exp(−b t), σ 1e-6, a ∈ [0, 300], b ∈ [0, 100], forward and central, 100 draws (400 slow); the review's y = exp(b t), σ 0.5, start 1.5, in six configurations of scheme, stated noise and upper bound, 200 draws (central at 1e-6 and upper 100: 100 draws by default) | covering draws 89–100 of 100, 367–393 of 400, 181–199 of 200; the review's median standard error / closed form within [0.9, 1.1] | as required on both kernels: the review's 189–190 of 200 and 0.998–1.000 in all six (before the fix: 168 of 200 and 0.746 forward at upper 300, 154 and 0.588 central at upper 100) |
| F12 | the F1 model with a's upper bound at 10, 1e3, 1e6 and 1e8 | estimates, intervals and flags agree within 1 % | largest deviation 2.5e-9 (estimates and standard errors), 3.7e-10 (interval ends); no flag in any |

F10, why its standard errors miss 1e-9: at the optimum the step follows the value, and a forward difference at h = √ε rounds to about 1.5e-8 relative there; the range step met 1e-9 only because the range is wider than the value.

F8, why the default run takes more than 60 s: the tests that prove the review's fixes (the probe, the runs' warnings, the intervals beside undetermined parameters, the page) solve documents and fit many draws, and they stay in the default run; only their registered slow supersets leave it.

F16, why b's coverage stays below 92 %: with a at its bound b's interval is conditional on a = 0 and too narrow: it covered 47 of 57 such draws, the other draws 136 of 143.

The Jacobian's steps equal SciPy's `approx_derivative` bit for bit inside the box and at its bounds, for
both schemes. The tests run under OpenBLAS's SkylakeX and Haswell kernels at one thread.

### Several curves and points left out

Tested in [`tests/simcase/test_fit_curves.py`](../../../tests/simcase/test_fit_curves.py) (callables) and
[`tests/simcase/test_fit_curves_documents.py`](../../../tests/simcase/test_fit_curves_documents.py) (documents),
gates registered with their thresholds before the code. Numbers under SkylakeX (Haswell where it differs).

| Gate | Check | Threshold | Measured |
|---|---|---|---|
| M1 | the existing fit tests' 1292 fits in the current form, against the code before this change; the slab and y = a exp(−b t) as one curve in the `curves` form | byte for byte (`as_dict()` without timings, `report()`); bit for bit | identical; identical |
| M2 | three linear curves sharing four parameters, σ 0.01, 0.05, 0.2, weights (1, 4, 0.25): the weighted normal equations and the sandwich; equal weights | 1e-9 (θ), 1e-6 (C) | θ 1.8e-15; C 3.4e-15; equal weights 2.3e-15 |
| M2 | without σ: each curve's scale from its effective dof (7.14, 8.02, 5.00), the sandwich, Welch–Satterthwaite ν (13.7, 8.1, 8.1, 6.0); a curve of 3 rows (dof 2.00) pooled | 1e-6 (C), 1e-9 (ν and t) | C 1.5e-14, ν 7.5e-15; pooled C 2.1e-14, reported |
| M2 | replication: without σ a weight 2 against the curve's rows twice; with σ a weight 4 against σ / 2 | 1e-10 | with σ 0; without σ 1.0e-15 (both kernels) |
| M4 | y = (a + b) x and y = (a − b) x²: covariance; the flag; each curve's own direction | 1e-6; flagged; 1e-3 rad | 1.4e-9; both flagged; 0 and 1.5e-8 rad; a third parameter no curve sees: not determined, `seen_by` [] |
| M5 | the slab's two load cases (Q / k and k): k and Q from five probes each, 0.05 K | truth inside, within 1 %; Q flagged, k not | k = 1.99989, Q = 9.99948e5, both inside; Q flagged; 73 runs (Haswell 61), none repeated |
| M6 | per-curve effective dof against the closed form; mean chi-square over 400 draws, weights (1, 1) and (1, 9) | 1e-9; within 3 standard errors | equal; A 10.58 vs 10.41 (SE 0.23), B 6.44 vs 6.59 (0.18); with (1, 9) A 11.81 vs 11.80, B 5.95 vs 6.03 |
| M6 | two noise levels a factor 10 apart, no σ, 400 draws: coverage of the 95 % intervals | 91.7 % to 98.3 % | 95.75 %, 96.5 %, 93.75 % |
| M7 | the leave-one-out test against brute force: with σ the rise in the minimum chi-square (`lstsq`), without σ the Welch-type T, ν and probability from exact refits; a curve that alone fixes its two parameters | 1e-9; not testable | with σ within 1e-9; without σ 2.6e-14; not testable |
| M7 | `shift_without` against brute-force refits | 1e-9 (in standard errors, at least) | 5.1e-14 (Haswell 3.5e-14) |
| M7 | calibration over 400 draws: share of probabilities below 0.05, with σ and without | 1.73 % to 8.27 % | with σ 5.5 % and 3.75 %; without σ 4.25 % and 4.25 % |
| M17 | two curves that see only a b, 12 draws, upper 10, 30, 100, 1000 × stated noise 1e-6, 1e-8, 1e-12 | no interval for a or b | as required (on 9f6238c8: 5, 12 and 11 of 12 tight at 1e-6 and upper 30, 100, 1000) |
| M18 | the ν 0.495 cantilever as two curves (traction 1e3 and 2e3 Pa) | W-MAGNITUDE carried and named beside the interval; strict refuses after the first batch | as required: since the general strict rule it refuses before the first batch (0 runs), the documents' own W-MAGNITUDE being checked before any run |
| M19 | the review's two curves of one truth, σ given: b capped at 0.8, an offset of 0.2 missing, σ understated 3 times; two disagreeing curves; three curves | no curve blamed; the model fits none of the curves when each misfits; both named for two; Holm for three | as required, except the offset case: curve B alone fits (own probability 0.049; curve A 3.3e-4), so "fits none" is not said: **registered, not met** for that clause |
| M20 | 2000 points (b 1) against n = 3, 4, 5, 8, 20 points (b 1.3), no σ | flagged below 0.01 | as required: n = 3 at 6.6e-12 (0.147 before) |
| M21 | held out (`default_rng(1141)`): two agreeing curves y = 2 exp(−t), 20 points, noise 0.02, 150 draws with σ and 150 without | false alarms at most 5 of 150; b covered in 135–150 of 150 | false alarms 0 (σ) and 1 (no σ); b covered 142 and 142 |
| M22 | held out (`default_rng(1142)`): the constructions of M19 (a)–(c), (e) and M20 (n = 3) | the rules of M19 and M20 | as required, except the offset case: curve A alone fits (own probability 0.0145; curve B 0.0015), so "fits none" is not said: **registered, not met** for that clause; no curve blamed, `disagreeing` empty |
| M7 | three exponential curves, the third offset by 3 σ, on held-out seeds (60–62, 63–65); the control without | its probability below 1e-3 and largest, `disagreeing` ["c3"]; the control at least 0.01 | 9.8e-12 and 7.5e-18, largest; `disagreeing` ["c3"] for both; controls 0.090 or more |
| M7 | fits without a bias that flag any curve (Holm): 2 curves with σ and without (400 draws each); without σ also 3 and 5 curves (400 draws each) | each at most 2.49 %; the 1200 without σ at most 1.86 % | with σ 1.0 %; without σ 0.0 % (2), 1.25 % (3), 0.75 % (5), 0.67 % together |
| M16 | a saturating term linear at the start and past its knee at the optimum (a = 7.0006), and a linear second curve | not taken as linear at the end; covariance against the analytic Jacobian within 1e-6 | `jacobian.linear` A: none, B: b; 2.9e-12 |
| M5c | the M5 slab with `flux` written at 1000 W/m², its data made at 1200 (added after the code) | k's interval misses 2; no misfit; the flag at k in `flags` and the report, not at Q | k = 1.665 [1.655, 1.676], probability 0.85, flagged; and in M5 itself |
| M4c | one curve alone determines a parameter (added after the code): M4 with a curve of a alone and a curve of a and d; M2; a curve of a and b beside a curve of a + b | named only when no direction shared with the other curves reaches it | d named (D), a and b not; t3 (B) and t4 (C) named, t2 not; **t1 now named at A (F = 24, fit amendment 6), registered, not met**; a and b not |
| O1 | two lines y = a + b x on 20 points of [0, 1], A at σ 0.1 and B at σ 1000; then B at σ 0.1 (fit amendments 6 and 6a) | a and b named at A; then neither | F 5189 and 5189, named; F 0.797, not named: met |
| O2 | the same on 20 points of [−1, 1], σ_B/σ_A 9 and 11 | 9 not named, 11 named; F = σ_B/σ_A within 1e-9 | met |
| O3 | A a line (σ 0.1), B y = a + b (20 rows, σ 0.1 and 100) | F as the split information in the test within 1e-9; named iff F > 10 | s 0.1: F 1.787 and 0.659, not named; s 100: 518.9 and 303.5, named: met |
| O4 | an offset only its own curve sees | named with the F = ∞ words | met |
| O6 | A y = j u + k v with uᵀv = 0.9, B y = k at σ 1e-3 | j named at A with F = ∞; k's factor at B as the split value within 1e-9 | j: ∞; k: F 1026, named at B: met |
| C1 | every csv writer of simcase | listed, with the names it writes checked | the seven writers of the list, Studio's heat3d face names (from CAD feature and part names) included since fit amendment 6c: met |
| C2 | names =1+1, @sum, a tab, a CR: response points (harmonic, transient), ports (em.driven3d, em.tm0_axisymmetric), coils, contacts | `E-NAME-FORMULA` at the name's path, at validation | met |
| C3 | +x, -z, -x face, x, '=a; the fit reading a CSV with names starting "-" | accepted; read back as written | met |
| C4 | the existing CSV tests | byte-identical | met |
| C5 | the seven CSV pages, EN and KO (the finite-plasticity page since fit amendment 6c) | the import-as-text sentence; no claim of safety | met |
| S1 | strict on the ν 0.495 cantilever with W-P1-LOCKING unaccepted | as many runs as without strict; `E-FIT-STRICT` with each code, path and run count; the result equal apart from timings; its files as a plain fit's | met |
| S2 | the same with `accept` | no error; the result as without strict | met |
| S3 | the Studio page with strict ticked | the record holds the result and the refusal; the page shows both | met |
| S4 | F23, F24, F23d, F24c, M18 and the page's strict test | rewritten to finish, then refuse | met |
| A1–A4 | W-FIT-REPEATED-ROWS without and with the spec's or the curve's `accept`; an accept without a reason or of another code; every fit warning code (fit amendment 6c) | strict refuses after the fit; accepted: no refusal, the reason carried; refused at `accept.<code>` before a run; all acceptable | met |
| R1 | two lines without σ, A at noise 0.01, B at 1.0, 0.3, 0.1, 0.03; 150 draws each (fit amendment 6c) | a named at A at least 140 and 120 times, at most 15 and 3 | 150, 143, 0, 0 (median F 51.0 and 15.4 where named): met |
| C1c, C1d | a finite-plasticity support named "=1+1", a prescribed displacement named "@x"; the CSV text written by hand | `E-NAME-FORMULA` at the name's path; every producer listed | met |
| S5 | the fit's command line with `--strict` | files written before exit code 3 | **registered, not decidable**: simcase has no fit command line |
| M23 | two curves of 2 exp(−0.8 t), 12 points, σ 0.02, each shifted by one draw of N(0, σ), seeds 0–199 (added after the code): b's 95 % interval without and with an offset per curve | at most 160 and at least 182 of 200 | 120 and 190 of 200 |
| M8 | rows left out of a CSV and of three curves against the data without them; their model value against a run of the fitted document | bit for bit; 1e-12 | identical; equal |
| R2 | 200 random linear fits of 2–4 curves: cost against the brute-force constrained optimum; left out against deleted; covariance against the closed form | 1e-6; bit for bit; 1e-6 | every converged cost; identical; covariance compared for the 198 seeds without a parameter not determined (144 with a parameter at a bound, whose row and column are `None`; the others against the closed form on the free columns, the bound parameters held): largest 7.1e-8 over the 165 with a free parameter |

M19 (b), why the model is not said to fit none of the curves: curve B alone fits within its own noise (own probability 0.049), since a and b of one curve absorb much of the missing offset; only curve A does not (3.3e-4).

M22, the same clause on held-out draws: curve A alone fits within its own noise (own probability 0.0145, above the 0.01 of `MISFIT_PROBABILITY`); curve B does not (0.0015).

### Residuals correlated in row order

Tested in [`tests/simcase/test_fit_correlated.py`](../../../tests/simcase/test_fit_correlated.py). The gates were
registered with their thresholds before the code; the default draw counts were reduced post hoc to fit the 20 s
budget, and every registered count runs in the slow set. Each reference is computed in the test: d from the result's
residuals, and p from a Monte Carlo of the same ratio under a projection built from the model's analytic Jacobian.

| Gate | Check | Threshold | Measured (SkylakeX and Haswell alike) |
|---|---|---|---|
| C1a | d and φ̂ against the direct formula on 12 configurations (1–4 linear parameters, an exponential, a parameter at its bound, a product, heteroscedastic σ, no σ, two curves with weights, two curves with their own scales, rows left out) | 1e-12 relative | met in all 12 |
| C1b | p against a Monte Carlo of the same ratio (10⁵ draws) on the 12 configurations | 3 binomial SD + 1e-4 | met in all 12 |
| C2 | reference: y = a + b t, n = 200, AR(1) φ = 0.8, σ 0.05 given: coverage of b's 95 % interval; SD of b̂ / reported SE; without σ; white-noise control | closed form 0.501 ± 3 SD and below 0.70; 2.90 ± 10 %; below 0.70; 0.95 ± 3 SD | 501 of 1000 (100 of 200; 27 of 50); 2.928 (2.917 at 200 draws); 519 of 1000; control 944 of 1000 |
| C3 | false alarms on white noise: the line (n = 50, 200), y = a exp(−b t), y = a b x + 0.1 a x² (n = 100), with σ and without | at most 19 of 1000 each (line also at least 1), 58 of 4000 together | line 10, 5, 14, 15; exponential 11, 6; product model 10 and 10 of 999 converged; together 42 of 3999 |
| C4 | detection: φ = 0.5, n = 100 (line, exponential); φ = 0.6, n = 200; φ = 0.3 reported | at least 380 of 400; 396 of 400 | 398 and 395 of 400; 400 of 400; φ = 0.3: 289 of 400 (0.72) |
| C5 | 200 seeded random linear problems (1–4 parameters, 1–3 curves, σ or not, rows left out) | d 1e-12; p within 3 SE + 1e-4 of a 2·10⁴-draw Monte Carlo; `tested` by the rule | met in all 200 |
| C6 | JSON against CSV; left out against deleted; reversed order | bit for bit; bit for bit; d within 1e-12 | met |
| C7 | two curves, A AR(1) φ = 0.6, B white; Holm on white noise for 2, 3, 5 curves with and without σ; no difference across a boundary | A at least 396 of 400, B at most 9; each at most 19 of 1000; d per curve within 1e-12 | A 400, B 5; 8, 15, 6, 8, 11, 11 of 1000; met |
| C8 | strict and accept: a callable, two curves, a slab document | `E-FIT-STRICT` with curve, d and p; accepted with its reason; refusals of `accept` at their paths | met |
| C9 | exact data, a document's solver noise, too few rows or degrees of freedom | not tested, with the reason; no warning | met |
| C13 | the moment approximation against the exact p at 2,000, 2,500, 4,000 and 5,000 rows (line, exponential, two curves) | within 10 % for p in [1e-4, 0.1] | largest deviation about 1.7 % at 2,000 rows (two curves), about 1 % at 4,000–5,000; about 1e-5 for one curve |
| C14 | a quadratic truth fitted by a line, white noise σ 0.02, n = 100 | the warning, naming both causes | fired (d 0.428); the runs test fired (p 2.3e-10), the χ² misfit fired (p 9.4e-48), R² = 0.9966 did not |
| C12 | the time the default run of `test_fit_correlated.py` adds, one thread, measured alone on an idle machine | at most 20 s per kernel | **registered, not met**: 30.55 s (SkylakeX) and 21.51 s (Haswell) with the defaults of amendment 4 (14.08 s and 14.28 s before them) |
| C15 | amendment 4: A y = a + b t (noise 0.05) beside B y = b + c t² (noise 0.05, 0.5, 1.5), 40 rows each, white, without σ and with σ: the family rate | at most 33 of 2000 each (100 draws: at most 3) | without σ 18, 24, 25 of 2000; with σ 23, 22, 12 (before the repair, review: A alone 5.0 % and 9.2 % at 0.5 and 1.5 without σ); default 0 and 2 of 100 |
| C16 | B's noise 0.5 AR(1) φ = 0.6, A white, without σ | B at least 1546 of 2000, A at most 33 | B 1667, A 16 of 2000 (default: B 85, A 0 of 100) |
| C17 | A AR(1) φ = 0.6, B white 0.5, without σ | A at least 1546 of 2000, B at most 33 | A 1635, B 21 of 2000 (default: A 73, B 1 of 100) |
| K59 | an injected fault: a parameter's column kept in the null's projection while it sits at its bound | caught by C1b | **registered, not met**: C1b's bound configuration moves p by less than the Monte Carlo tolerance, so the fault is not caught |

C12, why the default run takes more than 20 s: the default checks of several curves with unequal noise (C15–C17), added for the review's blocker, take 10.5–12.1 s; they stay in the default run because they prove the fix.

K59, why C1b does not catch the fault: in C1b's configuration with a parameter at its bound, keeping that parameter's column in the projection moves p by less than the Monte Carlo tolerance of the comparison.
