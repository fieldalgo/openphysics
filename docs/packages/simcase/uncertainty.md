# Uncertainty and sensitivity analysis

**English** | [한국어](../../locales/ko/pages/packages/simcase/uncertainty.md)

[simcase overview](overview.md)

`simcase.uncertainty` gives some inputs of a model document a probability distribution. It returns the
statistics of the run's summary values and how much of their variance each input explains: the mean,
the standard deviation, quantiles, exceedance probabilities, and first-order and total Sobol indices.
It can also run Morris screening.

Each sample is an ordinary run of an ordinary document. It is a [sweep point](sweep_point.md) with
each input's leaf replaced, read by the public reader and run as the [optimizer](optimization.md) runs
a point. The document format does not change; the analysis is described by a separate spec.

```python
from simcase import uncertainty, uncertainty_plan
spec = {"model": "slab.json",
        "inputs": [{"name": "q", "path": "physics.heat1.inward_heat_flux.right",
                    "distribution": {"type": "lognormal", "median": "1e5 W/m^2", "sigma_log": 0.1}},
                   {"name": "k", "path": "materials.steel.thermal_conductivity",
                    "distribution": {"type": "uniform", "lower": "40 W/(m K)", "upper": "60 W/(m K)"}}],
        "outputs": [{"name": "T_max", "result": "maximum_temperature"}],
        "design": {"method": "sobol", "samples": 256, "replicates": 8, "seed": 1},
        "analysis": {"sobol_indices": True, "quantiles": [0.05, 0.5, 0.95],
                     "exceedance": {"T_max": "350 K"}}}
uncertainty_plan(spec)                       # the run budget, before anything runs
result = uncertainty(spec, out="uq")         # uq/samples.jsonl as it runs, then uq/uncertainty.json
result.statistics["T_max"]["mean"]           # {"value": ..., "interval": [lo, hi], "replicates": [...]}
result.sobol_indices["T_max"]["k"]["total"]
```

```sh
python -m simcase uncertainty spec.json --plan             # the budget only
python -m simcase uncertainty spec.json -o uq [--json]     # prints the budget, then runs
python -m simcase uncertainty spec.json -o uq --resume     # continues an interrupted run
```

The command exits with:

- 0 when every sample ran;
- 3 when some samples failed (they are listed), or, with `--strict`, when the model or a run has an
  unacknowledged warning ([the rule](document_format.md#diagnostics)); the report's `warnings` counts the samples
  per code, and a sample that raised any lists its codes;
- 2 for a refused spec.

## The spec

- **`model`.** A document (a path relative to the spec, a dict or a `Document`), or a Python
  callable that maps `{input: SI array}` to `{output: array}`. The callable is used for analytic
  models. Everything except the evaluation is the same code for both.
- **`inputs`.** Each input has a `name`, a `path` and a `distribution`.
  - The path is a leaf `sweep_point` takes: `geometry.parameters.<name>.value`, one quantity of a
    physics entry, or a scalar property of a local material record (`materials.<m>.<key>`).
  - A library material (`physmat:…`), a table, a model and an annotated value are refused by name.
  - Inputs are independent: a `correlation` is refused.
  - Two inputs that name one value of the model are refused by both names. The path is resolved by
    the sweep's rule, so `physics.heat1.prescribed_temperature.left` and its quoted spelling
    `physics.heat1.prescribed_temperature["left"]` are one value.
- **`outputs`.** Each output has a `name` and a `result`: a dotted path to one scalar of the run's
  `summary.json`, read as the optimizer reads it. A callable names its own outputs.
- **`design`.**
  - `method` is `latin_hypercube` or `sobol` (scrambled; `samples` must be a power of 2).
  - `samples` is N per replicate.
  - `replicates` is R ≥ 2, default 8.
  - `seed` is a non-negative integer.
- **`analysis`.**
  - `sobol_indices` (true or false);
  - `morris` (`{"trajectories": r, "levels": p}`, bounded inputs only);
  - `quantiles` (default 0.05, 0.5, 0.95);
  - `exceedance` (`{output: threshold}`). A document's output gets its unit from the first
    successful run, so a threshold in another unit is refused then, before the other runs.
  - `confidence` (default 0.95).
- **`failures`.** `report` (default) or `exclude`; see [Failed samples](#failed-samples).
- **`max_runs`.** Default 20,000: a larger plan is refused before any run.
- **`max_nodes`.** The node limit per run, as the optimizer's.

| `type` | parameters |
|---|---|
| `normal` | `mean`, `std` |
| `lognormal` | `median`, `sigma_log` (the standard deviation of ln X, a number) |
| `uniform` | `lower`, `upper` |
| `triangular` | `lower`, `mode`, `upper` |
| `truncated_normal` | `mean`, `std`, `lower`, `upper` (keeping at least 1e-6 of the probability) |

Parameter values:

- **Units.** For a document, every parameter of an input is a quantity text in one unit. For a
  callable, it is a number.
- **Spreads in offset units.** A spread (`std`) in an offset unit is a difference: `{"mean":
  "26.85 degC", "std": "2 degC"}` is 300 K and 2 K. A lognormal temperature in degC or degF is refused;
  write it in K.

## How it samples

- **The design.** R independent replicate designs are drawn, their seeds spawned from `seed` with
  `numpy.random.SeedSequence(seed).spawn(R)`. A replicate is a Latin hypercube or a scrambled Sobol
  sequence (`scipy.stats.qmc`) of N points in (0, 1)^d.
- **Sample values.** Each point becomes SI values through each distribution's inverse CDF (`ppf`),
  with the parameters converted exactly to SI first. The value is then written as the shortest decimal
  text in the input's unit that the reader reads back as the same SI float. A model written in mm and
  one in m therefore get bit-identical samples.
- **Sobol indices.** A replicate draws N points in 2d dimensions. Its first d columns are matrix A and
  its last d are matrix B. AB_i is A with column i from B. That makes N (d + 2) runs per replicate
  (Saltelli 2010).
- **Morris.** r trajectories on a p-level grid, d + 1 runs each, step Δ = p / (2 (p − 1)) in the
  design's coordinates.

## What it reports

Every statistic is estimated in each replicate. The report gives:

- the mean of the replicate estimates;
- a Student t interval over the R replicates at `confidence`;
- the replicate estimates themselves.

The estimates, per replicate:

- **Mean.** The sample mean.
- **Standard deviation.** `ddof = 0`. In a stratified or QMC sample, `ddof = 1` would overestimate the
  variance by nearly V/N.
- **Quantile.** `numpy.quantile(method="hazen")`, the plotting position (k − 0.5)/n, which is the centre
  of each equal-probability cell of a stratified sample. The positions run from 1/(2N) to 1 − 1/(2N), N the
  smallest replicate's count of samples; a q outside them would return the smallest or largest sample with a
  narrow interval that is wrong (q 0.9999 at N × R = 256 × 8 of a standard normal: 2.97 against 3.72, 0 of 40
  intervals covering). Such a quantile is withheld: `value`, `interval` and `replicates` are `null`, and
  `withheld` says that it needs at least ⌈1/(2 min(q, 1 − q))⌉ samples per replicate (q 0.999: 500; q 0.9999:
  5000), in exact rationals of q as written. The report adds a line for it. The ends themselves are kept. Next to the
  ends, for 1/(2N) ≤ min(q, 1 − q) < 3/(2N), the estimate still interpolates with the outermost sample and is biased,
  and more replicates only narrow the interval around it (coverage 35 % at (1 − q) N = 1 with 64 × 16; a lognormal's
  value 16–22 % high). There the value and the replicates are kept, `interval` is `null`, and `interval_withheld`
  says that an interval needs at least ⌈3/(2 min(q, 1 − q))⌉ samples per replicate (q 0.99 at N = 64: 150).
  `--strict` exits 0 with a withheld quantile or interval, as with withheld Sobol indices.
- **Exceedance P(Y > t).** The fraction of samples above t. When no sample exceeds t, the upper limit
  3/(N R) is reported as a conservative figure from the rule of three. The rule assumes independent
  samples, so this is not an exact bound for these designs. When every sample exceeds t the interval mirrors it,
  [1 − 3/(N R), 1], with the same note. When every replicate counts the same number of samples above t, between
  none and all, the replicates give no spread and the t interval would have zero width (at N = 64, R = 4: 19 of 100
  seeds at P = 0.0234, each missing the truth). The interval is then the wider of p ± 1/N and the Clopper–Pearson
  interval of all N R samples at the stated confidence, clipped to [0, 1]: conservative, and computed as if the
  samples were independent, which its `note` says. p ± 1/N alone covered only half of such seeds with six inputs at
  R = 2. The report gives each exceedance with its interval and note.
- **First-order index S_i.** mean(y(B) (y(AB_i) − y(A))) / V (Saltelli 2010). y is the output centred
  by its replicate mean over every row (A, B and all AB_i), and V is the variance (`ddof = 0`) of the A
  and B rows.
- **Total index S_Ti.** mean((y(A) − y(AB_i))²) / (2V) (Jansen).

  This is SALib 1.6.0's computation: on the same outputs the two agree to 2.2e-16.
- **Morris.** μ, μ* (the mean of |EE|) and σ (`ddof = 1`) of the elementary effects
  EE = (y at the higher level − y at the lower) / Δ.

What the intervals cover, measured over 400 seeds (Sobol, R = 8):

- the mean 0.953 and the standard deviation 0.950 (the linear model, N = 512);
- the 0.05, 0.5 and 0.95 quantiles 0.935, 0.958 and 0.938;
- P(Y > 7) 0.953;
- Ishigami's S_1 0.968, S_2 0.973, S_T1 0.953 and S_T3 0.960 (N = 1024).

A t interval over few replicates of scrambled Sobol can undercover a little, because the replicate
errors are not normal. Another probe of the mean found 0.905, so expect about 0.90 to 0.96 for a
nominal 0.95. A Latin hypercube's standard deviation keeps an O(1/N) downward bias from the
interaction part of the variance. G1 measured 0.0036 relative at N = 4096.

## Failed samples

A sample whose document the reader refuses, or whose run raises, is a failed sample. It is never
dropped silently: `failures` lists it by index, part, replicate and row, with the reader's or the
run's words.

- **`report`** (default). The statistics and indices of every output are withheld:
  `{"withheld": "<k> samples failed"}`.
- **`exclude`.** The moments, quantiles and exceedance use the successful samples. A Sobol block (a
  base row's A, B and AB_i runs) or a Morris trajectory with a failed run is excluded whole. Every
  such statistic carries `"conditional_on_success": true` and the words "conditional on the run
  succeeding: k of n samples failed and are excluded". It describes the runs that succeeded, not the
  input distribution.
  - **Counts.** `samples_per_replicate` gives the samples each replicate's estimate used, and
    `blocks_per_replicate` the Sobol blocks.
  - **Unequal replicates.** Replicates of unequal size enter the t interval with equal weight, as
    the estimates of a full design do.
  - **Too few left.** A replicate needs at least 2 successful samples, blocks or (in all) Morris
    trajectories. With fewer, that statistic is withheld with the counts.

A Sobol index is not defined when the output does not vary in a replicate (a constant output). The
indices are then withheld with that reason; the moments are still given.

- **Round-off only.** An output can vary at round-off and nowhere else: a solve whose inputs do not
  change it, with relative noise of 1e-16 to 1e-13. Its indices would mean nothing, and all S_T would
  come out near 1. They are withheld when a replicate's standard deviation is at most 1024 ε max|y|
  (ε = 2.2e-16, so 2.3e-13 max|y|), with max|y| over that replicate's rows.
- **Why max|y|.** The bound uses max|y|, not the mean, so an output centred on zero that does vary
  is not caught. Such an output changes sign, so its spread is of the order of max|y|.

## Worker processes

`uncertainty(spec, workers=N)` (`--workers N`) runs a document's samples in N worker processes through
[`run_points`](sweep_point.md#running-points-run_pointspoints--workersnone-max_nodes50_000-on_resultnone).

- **The same report.** `uncertainty.json` is the same byte for byte as without workers.
- **Not a spec key.** `workers` is not part of the spec, so a run stopped with 4 workers resumes with
  1, or with none.
- **The log.** `samples.jsonl` gets each sample as it finishes, so with workers its lines come in
  the order the samples finish. Resume reads them by index.
- **A callable model** is evaluated in this process in one call, so `workers` with a callable is
  refused.
- **Requirements.** A script needs the main guard, as described there.

`uncertainty.json` is written whole: first to `uncertainty.json.tmp`, then renamed. An interrupt leaves
the previous file or none, never half of one.

## Resume and the report

- **`samples.jsonl`.** With `out`, each finished sample is appended to `out/samples.jsonl` and flushed.
  Its first line holds the SHA-256 of the spec and the model, and the numpy and scipy versions.
- **A folder that holds samples.** Without resume, such a folder is refused, not overwritten: resume
  it, or start again in another folder (or after deleting the file).
- **Resume.** `resume=True` (`--resume`) checks the digest and runs only the samples that are not
  recorded. The final `uncertainty.json` is then byte-identical to an uninterrupted run's.
  - **Another spec.** Samples of another spec in the folder are refused.
  - **Each recorded row is checked** against the present design: its place (part, replicate and
    row, or trajectory and step) and its inputs' SI values. A row that differs is refused by its line
    number, with the versions recorded and present, because another SciPy can draw another design
    from the same seed.
  - **A killed run.** A last line without its newline is dropped, and that sample runs again. A
    broken line before the last is refused by its number.
  - **A callable's digest** is its qualified name, not its code. Resume cannot see that a function
    of the same name now computes something else.
- **`uncertainty.json`.** Format `simcase-uncertainty-v1`. It holds:
  - the spec, its digest and the model's digest;
  - the plan, the inputs with their SI parameters and the outputs with their units;
  - every statistic and index with its interval and replicate estimates;
  - the failures;
  - every sample (its inputs as SI value and text, and its outputs or error);
  - the versions of numpy and scipy.
- **Reproducibility.** The same spec and seed give a byte-identical report. Across OpenBLAS kernels
  the design is identical, and an analytic model's statistics are identical too. A document's
  statistics follow its solve's rounding, within 1e-12 here. Bit reproducibility across SciPy versions
  is not claimed, because `scipy.stats.qmc`'s streams may change. On another operating system, or on an x86-64
  processor without AVX-512, the last digits of the samples can differ, because the C library's or NumPy's exp and
  log enter the inverse distribution functions (without AVX-512: lognormal and truncated normal samples, by at most
  8.3e-16 in the test's design); the tests hold them within 1e-12 there.

## Validation

Pre-registered thresholds, measured on Linux with OpenBLAS's SkylakeX and Haswell kernels (one
thread). The analytic models are Python callables through `uncertainty()`.

| check | threshold | measured |
|---|---|---|
| G1 linear model, five distributions, Sobol N = 4096, R = 8 | mean ≤ 1e-3 σ, std ≤ 5e-3, S and S_T ≤ 0.01 | 2.0e-5 σ, 3.7e-5, 1.3e-4, 1.6e-4 |
| G1 the same, Latin hypercube | twice those | 1.8e-6 σ, 3.6e-3, 4.5e-3, 1.3e-3 |
| G2 Ishigami, Sobol N = 16384, R = 4 | S, S_T ≤ 0.015 | ≤ 2.7e-4 |
| G3 g-function (d = 6), Sobol N = 16384, R = 4 | S, S_T ≤ 0.015; Morris μ* ranking | ≤ 1.8e-4; ranking met |
| G4 convergence of the Ishigami mean, N = 2^8 to 2^14 | slope: Latin hypercube ≤ −0.40, Sobol ≤ −0.85 | −0.495, −2.03 |
| G5 coverage of 95 % intervals, 400 seeds | 0.92 to 0.98 (quantiles and exceedance 0.90 to 0.99) | 0.935 to 0.973 |
| G6 heat slab, T_max = T0 + qL/k exactly (P1) | every sample ≤ 1e-9 | 3.8e-12 |
| G6 Latin hypercube N = 256, R = 4 | mean ≤ 0.01 σ, std ≤ 0.02, P(T > 322 K) ≤ 0.02 | 1.6e-3 σ; **0.0204, registered, not met**; 3.8e-3 |
| G6 Sobol indices N = 128, R = 4 | S, S_T ≤ 0.05 | ≤ 5.4e-3 |
| G7 same seed twice; across kernels | identical; analytic ≤ 1e-12 relative, document ≤ 1e-9 relative | identical; 0; about 1e-13 |
| G8 stopped after sample 37, resumed | identical report, each sample run once | identical, 64 runs for 64 samples |
| G9 reader refusals (k ≤ 0) and a raising callable | listed by index and words, statistics withheld or conditional | met |
| G10 mm and m, W/m² and kW/m², degC and K | bit-identical samples and statistics | identical |
| G11 SALib 1.6.0 on the same outputs | S, S_T ≤ 1e-12; Morris ≤ 1e-12 relative | 2.2e-16; 2.5e-16 |
| G12 k ~ uniform(40, 60) W/(m K) in the material record | G6's thresholds | 3.8e-12; 2.3e-3 σ, 3.4e-3, 6.6e-4; S and S_T ≤ 4.8e-3 |
| T1 q 0.999 and 0.9999 at 64 × 4, q 0.9999 at 256 × 8, standard normal, Sobol, 40 seeds | withheld in 40 of 40; 500, 5000, 5000 samples named | 40 of 40 in each; as named |
| T2 N = 64: q = 1/(2N), 1 − 1/(2N), 0.99, 0.01 kept (value; interval withheld beside the ends); 0.0078, 0.9922 withheld; N the smallest replicate (63) | exactly | met |
| T3 P = 0.0234 and 0.01 at 64 × 4, seeds 0–99: coverage of the 95 % interval | at least 89 of 100 each (0.95 − 3 binomial SD) | 100 and 100 (equal fractions in 19 and 21); main 81 and 79 |
| T4 equal fractions; all above; none above | the wider of p ± 1/N and Clopper–Pearson with the note; [1 − 3/(N R), 1]; the rule of three | met |
| T7 standard normal, Sobol, 100 seeds, 64 × 4, 64 × 16, 256 × 8, (1 − q) N = 0.5, 0.75, 1, 1.5, 2.5, 5 | below 1.5 interval withheld in 100 of 100, the count named; from 1.5 coverage at least 89 of 100 | withheld 100 of 100; coverage 90, 97, 95 (1.5), 93, 93, 93 (2.5), 99, 92, 91 (5) |
| T8 lognormal (s = 1), 64 × 4 and 64 × 16, (1 − q) N = 1 | interval withheld in 100 of 100 | 100 of 100 |
| T9 sum of six standard normals, 64 × 2: Sobol P 0.3 and 0.95, LHS P 0.05 and 0.3, 100 seeds | coverage at least 89 of 100; of the seeds with equal fractions at least 0.95 − 3 binomial SD | 100 of 100 each; equal 12, 29, 19, 17, all covered |
| T10 all above at 64 × 2 and 64 × 4 | [1 − 3/(N R), 1] with its note, the mirror of none above | met |
| T11 the report's exceedance line | present, with interval and note | met |
| T5 200 seeded configurations inside the range | bit for bit against numpy's Hazen quantile and the t interval | identical |

G6's standard deviation is 0.0204 against the registered 0.02: registered, not met. The exact σ_Y was
checked against 2e7 Monte Carlo samples, and the registered seed is kept. The miss is the estimate's
random error at N = 256, R = 4, not a bias: `studies/uncertainty_g6_attribution.py` ran the slab's
exact output as a callable with G6's design over 400 seeds. Seed 31 reproduces −0.0204. The estimate's
bias is −0.0016 ± 0.0009 and its spread is 0.018 (one replicate's: 0.036), so 31.5 % of seeds miss
0.02. This was measured after the registration; the verdict does not change, and the threshold stays.

Tests: `tests/simcase/test_uncertainty.py`, `test_uncertainty_documents.py`,
`test_uncertainty_salib.py`, `test_uncertainty_edges.py` (the cases above found in review), `test_uncertainty_tails.py`
(T1–T11, registered with their thresholds before the code, T7–T11 at review; SkylakeX and Haswell alike), and the material cases of `test_sweep_point.py`. SALib is not a
dependency: `studies/uncertainty_salib_reference.py` ran it once and stored its values.

## Limits

- **Inputs.** Inputs are independent. Inputs are scalar: no tables, models, library materials or
  categorical inputs.
- **Methods.** No second-order Sobol indices, no surrogate models, no adaptive sampling.
- **Running.** Samples run one at a time in this process, or in worker processes on one machine with
  `workers`. There are no remote or cluster workers.
- **Statistics.** Statistics are of the summary values only, not of fields.
- **Studio.** Studio does not run these specs yet.
