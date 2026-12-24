# Parameter fit in Studio

**English** | [한국어](../../locales/ko/pages/packages/simcase/studio_fit.md)

[Documentation home](../../README.md) · [simcase overview](overview.md) · [Parameter fitting](fit.md)

The parameter-fit page is a separate Studio page at `/fit`. It fits physics and material values of a
`thermal.steady2d` or `mechanics.elasticity2d` document with one physics entry to the rows of a CSV file with
[`simcase.fit`](fit.md), shows the fit as the record holds it, and draws the data, the model, its band and the
residuals. It adds no fitting arithmetic of its own: every number shown is the fit's, except the residual
data − model of each row and the band of the model curve (below).

```sh
python -m simcase.studio            # then open http://127.0.0.1:8765/fit
```

## Using the page

1. **Open** an example (a heated slab; an elastic bar), a document (`.json`) or a saved session.
2. **Parameters.** The page lists the document's physics quantities and the scalar properties of its local
   materials, each checked by the fit itself as a parameter path. Geometry values are listed greyed with the fit's
   refusal (a geometry value remeshes the model); a nested value the sweep refuses is shown with the sweep's words.
   Tick at most four, and give `lower`, `upper` and optionally `start` as quantity texts in one unit of the value
   (start defaults to the document's value). The texts reach the fit as typed.
3. **Data.** The CSV is the fit's format: `name,value,unit,sigma` and either a `result` column or a summary list in
   **Summary list (data.result)**, such as `derived.T`, whose entries the rows are, in order. `sigma` is on every row
   or on none.
4. **Settings:** the level, forward or central differences, the number of starts (at most 4) and the most runs per
   start (at most 400; by default the fit's 100 (n + 1), at most 400). **Strict** finishes the fit, then refuses a
   warning that nobody acknowledged (`fit(..., strict=True)`, `E-FIT-STRICT`). The record keeps the finished
   result with the refusal as `strict_refusal`. Whenever that record is selected (after the fit, from the list of
   fits, or in a reopened session), the page shows the refusal beside the result, and the list marks it
   ("1: converged, refused by strict"). The spec the page
   sends then carries `"strict": true`, which the page takes out before the fit.
5. **Fit.** Every edit is checked by the fit's own checks before a run; a refusal names the fit's path, its words
   and, for a CSV row, the CSV line (the row's line in the file, blank lines counted). One fit runs at a time, in a child process, serially;
   **Cancel** ends it and nothing is kept: the server creates the run's temp folder and deletes it when the child
   has ended, after a result, a failure or a Cancel. A page reloaded during a fit finds it (`GET /api/fit/running`),
   opens its document and inputs, and follows it to its record. A fit that finishes after another document was
   opened is not added to that document's runs, nor to its saved session; the status line says so. A Cancel
   pressed before the fit's id has arrived is sent as soon as it arrives, and a fit that finishes clears a refusal
   shown before it.

The page refuses, before the fit reads the CSV, at `data.csv`: more than 262,144 bytes or more than 2,000 data rows
(`E-DOMAIN`), and bytes that are not UTF-8 (`E-CONTRACT`; a leading byte order mark is accepted). Over a cap
(`parameters`, `max_evaluations`, `starts.count`, a `max_nodes` above 50,000 or `null`) is `E-DOMAIN` at its path;
another document type is `E-CONTRACT` at `physics`.

## What it shows

- **Status:** converged, not converged or run failed, and the fit's message verbatim, in English, labelled as the
  fit's message (or the run's error). A fit that did not converge shows no interval and no band; a fit whose run
  failed shows no curve.
- **Data and model.** Each row's value with an error bar of ± σ, in the result's SI unit (the record's
  `fit.residuals[i].data` and `.sigma`: a row in degC or mK is drawn in K). For a `thermal.steady2d` fit whose rows
  are entries of one probe list whose points lie on one segment, the x axis is the distance along that segment from
  its first end, and the model is a curve of 101 points: one extra `results.derived` probe on a copy of the document
  at the fitted values (the mesh does not change). Otherwise the rows are shown by index with the model at the rows.
- **The band** is the linearized confidence band of the model curve, not a prediction band: with g the derivatives
  of the curve with respect to the free SI parameters, its half-width is q √(g C gᵀ) with the fit's C, q (z or t)
  and level. g is taken by the fit's scheme and step: n + 1 runs (forward) or 2n + 1 (central) of the curve
  document, the first the curve itself; in the rows view from the runs the fit made for its own Jacobian, at no
  extra run. A parameter at a bound enters as fixed, and the band says it is conditional on it. No band is drawn
  when the fit did not converge, or when any parameter is `not determined` or `not determined within the bounds`;
  the page says why.
- **Residuals.** Below the plot, on the same x axis, each row's data − model with ± σ and a line at zero. A wrong
  model with narrow error bars shows here as residuals on one side, several σ off, even when the curve looks right.
- **Parameters:** each value with its standard error and its interval at the level, or the fit's flag in its place
  (`at the lower bound`, `at the upper bound`, `not determined`, `not determined within the bounds`). A value with a
  standard error is shown rounded one digit beyond the first two significant digits of that standard error (with
  p = floor(log10 SE), at the place 10^(p − 2)); its standard error and interval at the same place; a value without
  one to 6 significant digits. The full value is each number's tooltip, and **Full precision** shows it in place.
  Each parameter's unit can be switched between the unit of its bounds and SI. When the fit holds a parameter
  fixed (at a bound by [the fit's rule](fit.md#the-uncertainty-at-the-optimum): the bound active, judged from the
  parameter's position and the cost's gradient), each other parameter's entry carries the fit's
  `conditional on <names>`, shown beside the interval it qualifies; parameters that are only not determined are
  not held (only their undetermined direction is), so no interval is conditional on them. Near a point where the
  model's sensitivity vanishes (y = b² t with b near 0) an interval shown is not reliable: in the fit's study only 8
  of 15 such intervals covered the truth. Beside an interval the page also shows,
  verbatim, the fit's `interval_warning` ("with an estimate at a bound the interval is not a 95 % one") and the flags
  `interval reaches the lower bound` and `interval reaches the upper bound` when the record carries them. When a
  parameter's flags say it ended at a bound, every other interval carries "<name> ended at its bound; the other
  intervals hold only if that bound is right." (in the fit's study of such cases the intervals covered the truth in
  82.5 % of draws, not 95 %). When the last run gave a warning the document does not acknowledge, every interval
  carries "unacknowledged in the last run: <codes>", and a section **Warnings of the runs** lists each entry of the
  fit's `run_warnings` (its code, path, acknowledgement, how many runs gave it, and its message verbatim). The fit's
  `interval_note` (mesh and time-step error are not in the interval) is shown verbatim under the result.
- **Goodness of fit** as the fit gives it (`goodness_of_fit`): with σ given, χ², its degrees of freedom, the reduced
  χ² and the probability; without σ, the residual standard deviation. When the fit's report says "the residuals are
  larger than sigma explains; the intervals assume that the model is right", the page shows that sentence. The page
  computes none of these.
- **Also:** the correlation matrix with the fit's strongly correlated pairs marked; what the data determine as the
  fit reports it (its `identifiability` block: the singular value ratio and its threshold, in the record's own
  spelling, and each direction not determined, with its ratio); the Jacobian line
  (scheme, step, output noise and its source); cost, rows, σ, degrees of freedom, s² when σ is estimated; runs and
  seconds; every start.
- **Points left out.** Under the CSV, **Points left out** lists its rows: tick one to leave it out of the fit and
  give the reason (required, one line of at most 200 characters; **Fit** stays disabled, with "Give a reason for each
  point left out.", until every ticked row has one). The page sends them as the spec's `left_out`; the CSV is kept and
  sent as it is. The results show one line, from the record's `fit.left_out` alone: "Points left out (not in the
  fit): 2 of 5 — T1 (line 3): the probe came loose; T3 (line 5): outlier", or "Points left out: none of 5" (also for
  a record saved before this version). The reasons are shown as written, not translated. The plot draws each point
  left out as a hollow marker titled "left out: <reason>"; the residual panel holds the fitted rows only. A spec with
  `curves` is refused at `curves` (`E-CONTRACT`): the page fits one document and one CSV.
- **Words.** The page is in English and Korean. The fixed flags and the statuses are translated; the fit's free
  messages (SciPy's, a run's error) stay in English, verbatim, labelled.

## Records and sessions

A finished fit is a `studio-fit-run-v1` record: `{result, run, kind, document, document_sha256, spec, csv_text,
csv_sha256, fit, report, fitted_document, curve, seconds}`. `fit` is `FitResult.as_dict()` unchanged (format
`simcase-fit-v1`), `report` the text of `FitResult.report()`, `fitted_document` what `FitResult.save` writes as `model.json`, `spec` the spec the fit was given
(its CSV written as `data.csv`), `csv_sha256` the SHA-256 of the CSV bytes as sent. `curve` holds the view, the x
values (and, for a segment, its start in metres and its direction), the model values, the curve at the rows, the band
or the reason there is none, and the SI unit of each parameter. A record is at most 8,000,000 bytes; the last four
finished and four failed fits are kept on the server. With points left out, `spec` holds `left_out`, `fit` is
`simcase-fit-v2` with its `left_out` list, and `curve.left_out` places each point on the x axis (its distance along
the segment, or its row number in the CSV in the rows view, where the rows then keep their CSV numbers).

**Save session** writes an `openphysics-studio-session` with application `fit`, version 1: the document, the spec,
the CSV text and up to four records. **Open session** reopens it with the records unchanged.

## Routes

`GET /fit`; `POST /api/fit/check` (`{doc}`: the listed values; `{doc, spec, csv}`: the fit's checks without a run);
`POST /api/fit/run`; `GET /api/fit/runs/{id}`; `GET /api/fit/runs/{id}/record`; `POST /api/fit/runs/{id}/cancel`.
A request is `{"doc": document, "spec": the spec without model and rows, "csv": base64 of the CSV bytes}`, read
with the exact-number reader of every Studio route (`E-JSON`, `E-KEY-DUPLICATE`).

## Limits

- Two document types, one physics entry; at most four parameters; one fit at a time, serially (no workers).
- The band is linearized and conditional on the parameters at a bound; it is not a prediction band, and the fit's
  intervals assume that the model is right.

## Checks

Gates registered before the code, with fixed thresholds and injected faults:
[`tests/simcase/test_studio_fit.py`](../../../tests/simcase/test_studio_fit.py) (the record against `simcase.fit`
bit for bit; the band against an independent finite difference within 1e-9 and against the slab's closed form
within 2 % at 1 mm and 0.5 mm, measured 0.28 % and 0.13 %; the curve at the rows within 1e-12; the CSV and spec
refusals; Cancel within 2 s; a session round trip; the statuses; the residuals and error bars in SI; the
conditional flags, the goodness of fit and the misfit sentence as the fit gives them),
[`tests/simcase/studio_fit.cjs`](../../../tests/simcase/studio_fit.cjs) (English and Korean words, the number
formatter's exact strings, the band rules) and the browser check
`tools/studio_browser/fit_browser.mjs` (1440 × 900 and 390 × 844, a refusal, Cancel, no console error or CSP
violation, redraw within 100 ms; and the points left out: Fit disabled until each has a reason, the line, two
hollow markers, at both sizes). The points left out are checked in
[`tests/simcase/test_studio_fit_left_out.py`](../../../tests/simcase/test_studio_fit_left_out.py) (the record against
`simcase.fit` bit for bit, the CSV kept, the line in English and Korean, the markers, a saved file reopened, the
refusals) and [`tests/simcase/studio_fit_left_out.cjs`](../../../tests/simcase/studio_fit_left_out.cjs).
