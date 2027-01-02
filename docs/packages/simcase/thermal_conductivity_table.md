# Temperature-dependent conductivity in heat documents (`temperature_table`)

A material's `thermal_conductivity` can be a table of k against temperature instead of one
value. `thermal.steady2d` and `thermal.transient2d` region documents (planar and axisymmetric),
`thermal.steady3d` and `thermal.transient3d` documents read it; the solve then runs galerkin's
[k(T) Newton iteration](../galerkin/thermal_nonlinear_conductivity.md).

```json
"materials": {
  "steel": {"thermal_conductivity": {
    "model": "temperature_table",
    "temperature": {"unit": "K", "values": [250, 400, 900]},
    "values": {"unit": "W/(m K)", "values": [45, 42, 30]}}}
}
```

## physmat's tables

A steady heat document (`thermal.steady2d` region documents, `thermal.steady3d`) can name one of
physmat's [temperature tables](../physmat/overview.md#temperature-tables-sourced-linear-not-extrapolated)
instead of writing the points:

```json
"shapes": [{"name": "spreader", "type": "rect", "x": 0, "y": 0, "w": 10, "h": 5,
            "material": "physmat:copper_vs_temperature"}]
```

The reader takes the table's points in SI as the `temperature_table` record of that material,
so the checks, the model, the refusals and the results below are those of a local table with the
same points (equal to relative 1e-12; bit for bit on Linux). The summary names the source:
*material physmat:copper_vs_temperature: thermal_conductivity temperature table, 31 points, 150
to 1357.6 K, linear, not extrapolated (physmat, relative uncertainty 4.0%; Ho, C.Y., Powell, R.W.
& Liley, P.E., …)*. A temperature outside the table is refused as for a local table, with
*"physmat:copper_vs_temperature" is physmat's sourced table and is not extended; give a local
temperature_table that covers these temperatures, with your own source* in place of *extend the
table*. Transient heat, Joule, mechanics and multiphysics documents read no library material and
refuse such a reference by name (`E-CONTRACT`); no kind replaces a table by a constant.

## One property from physmat

A local record can take one property from a physmat table and give the rest itself. This is how
transient heat uses physmat's tables: no table gives a volumetric heat capacity as one number, so
the record states it.

```json
"materials": {
  "al": {"thermal_conductivity": "physmat:aluminum_vs_temperature",
         "volumetric_heat_capacity": "2.4e6 J/(m^3 K)"}
}
```

- **Where.** In heat documents `thermal_conductivity` only (the Joule kinds take
  `electrical_conductivity` the same way: [Joule heating](electric_joule.md)), wherever a table of it is read: `thermal.steady2d` and
  `thermal.transient2d` region documents, `thermal.steady3d` and `thermal.transient3d`. In a steady
  document the form means what the whole-record reference means (equal results, relative 1e-12).
  Any other kind refuses it by name with the list of kinds that read the table. A property that
  takes no reference (such as `volumetric_heat_capacity`) refuses it too.
- **What.** The record's own printed points in SI, linear, not extrapolated: the same table as the
  whole-record reference. The record is named in the summary. `thermal_conductivity_model` gains
  `record`, `relative_uncertainty` and `source`, and a 2D region summary prints the table note.
- **Refused, with the reason (`E-CONTRACT`).**
  - A record that gives the property as one constant (*"physmat:copper" gives thermal_conductivity
    as one constant (396.9 W/(m K) at 293.15 K), not a temperature table*).
  - A record that gives it as its source's printed equation, such as the Inconel 718 record: an
    equation is never sampled into a table here.
  - A record that gives no such property.
  - An unknown record is `E-LIBRARY-UNKNOWN`, with the "did you mean" hints.
- **Ranges as entered, before the solve.** With a named table, the inputs are checked before the
  engine is called: the initial temperature at the nodes of the table's regions, a prescribed
  temperature there (each study-time sample in 2D), and every constant ambient temperature of
  convection or radiation. A temperature outside the table is `E-DOMAIN` at
  `materials.<m>.thermal_conductivity`: *the temperature table (physmat:aluminum_vs_temperature, as
  entered) covers 150 to 933.52 K and is not extrapolated; the ambient_temperature of convection on
  'right' is 1200 K; …*.
- **Ranges during the solve.** A temperature that leaves the table is refused as below. In a
  transient document the words also name the time step: *… (the last accepted iterate is 300 to
  933.52 K in region 'slab', …) during the time step from 0 s to 0.5 s; …*. A local table's
  refusal names the step the same way.
- A whole-record reference in a transient document stays refused (*library properties for this
  physics are not supported*). Its words now point to the property-level form.

## Model

- k is linear between the points (`numpy.interp`); dk/dT is the slope of the interval (at a
  point the interval to its right, at the last point the last interval).
- The valid range is the first to the last temperature. **Nothing is extrapolated**: a
  temperature outside the range is refused (below), never clamped.
- Each region of the material gets one `galerkin.thermal.ThermalConductivityModel` with that
  range. A material with one constant value still passes a constant.
- The constant forms (`"45 W/(m K)"`, an annotated value) are unchanged, and a document without a
  table gives the same result, bit for bit, as before.

## Input checks (before the solve)

| Input | Refusal |
|---|---|
| fewer than 2 or more than 200 points | `E-DOMAIN` at `materials.<m>.thermal_conductivity.temperature` |
| temperatures not strictly increasing | `E-DOMAIN` at `...temperature.values[i]` |
| `temperature` and `values` of different lengths | `E-VALUE-FORM` at `...values` |
| a temperature below 0 K, a k ≤ 0, a value that is not finite | the registry's own `E-DOMAIN` at that value |

## Where a table is read

Read by `thermal.steady2d` and `thermal.transient2d` (region documents), `thermal.steady3d` and
`thermal.transient3d`, and by the [thermoelectric documents](thermoelectric3d.md#temperature-tables), which refuse a
temperature outside the table in their own words (`E-OUTSIDE-VALID`). Refused by name, before any solve:

- `joule.*`, `mechanics.thermoelastic*` and any other kind that reads `thermal_conductivity`:
  `E-CONTRACT` at `materials.<m>.thermal_conductivity` ("a temperature table of
  thermal_conductivity is read by thermal.steady2d, thermal.steady3d, thermal.transient2d,
  thermal.transient3d, thermoelectric.steady3d and thermoelectric.transient3d (in 2D, region documents); give one constant value such as "2 W/(m K)"").
- A rectangle document's `physics.<n>.thermal_conductivity`: a table is not a value there.
- A multiphysics document: `E-CONTRACT` at `materials.<m>.thermal_conductivity`.
- `simcase.shape_derivative.shape_problem`: `DocumentError` (the moving-mesh solve takes a
  constant k per material).
- Studio's heat routes (below).

## Refusals during the solve

- **A temperature outside a table's range** (the engine's material check, during Newton or before
  it for a prescribed temperature): `E-DOMAIN` at `materials.<m>.thermal_conductivity`, for example
  *materials.steel.thermal_conductivity: the temperature table covers 290 to 305 K and is not
  extrapolated; the solve reached 300 to 312.055 K in region 'slab'; extend the table*. A prescribed
  temperature outside the range says *a prescribed_temperature of 500 K lies* in place of the
  reached range.
- **A Newton step that no halving keeps inside a table**: galerkin does not name the model then,
  so the table material whose range the last accepted iterate is nearest to leaving is named,
  `E-DOMAIN` at its `thermal_conductivity`: *…; a Newton step leaves it (the last accepted iterate
  is 300 to 302 K in region 'background', the table region nearest to its range's end); extend the
  table*. The 2D transient engine wraps a step's error in its own step error; the refusal reads its
  cause.
- **Newton not converging**: the nonlinear heat refusal radiation and natural convection already
  use, `E-DOMAIN` at `physics.<n>`, with the iteration count; the words then name the conductivity
  tables too. The code is kept for consistency with that refusal.

## Tables that change steeply

A conductivity that changes tenfold or more within a few kelvin was often refused with *extend the table* although the solution
lay inside the table. The steady kinds now [try again by way of milder tables](../galerkin/thermal_nonlinear_conductivity.md#solve);
a solve that worked before is the same bit for bit. Where the second try fails too, the refusal says that *the conductivity changes too
steeply with the temperature for these elements*. *Extend the table* is said only when the temperatures reach its end. Where a Newton step
leaves the table but the exact solution cannot reach its end, the refusal says so at `physics.<name>` instead: with no heat source,
inward heat flux or coupled source, the temperature stays between the prescribed, ambient (of convection, radiation and the openings of
an enclosure) and initial temperatures it is given, and when those lie inside every table (by 1 % of its range), the refusal names them
and asks for smaller elements or a less steep table. The rule reads only the physics keys known to bring no other heat in; with any
other key, or an initial temperature that varies in space, it claims no bound. A
prescribed temperature outside a table, or a document with a source or flux, keeps *extend the table*.

An element has one conductivity, that of its mean temperature. Where the table changes much between an element's lowest and highest
temperature, the solve converges to a wrong heat rate: −64 % in one 2D case. **`W-CONDUCTIVITY-RESOLUTION`** says so at
`materials.<m>.thermal_conductivity`. It compares each element's conductivity with the mean over its temperatures, weighted by k |∇T|², and warns
above 0.25. The message names the region and the temperatures of the worst element. Use a smaller `element_size` there and compare the heat
rates. The result is returned as it is. The transient documents (`thermal.transient2d` region documents and
`thermal.transient3d`) take the second try in every step that needs it, and the warning on the last stored time: a steep change
that elements span only during the run is not judged. **In transient documents about one wrong run in five has no warning**: 12 of 58
runs more than 5 % off (95 % interval 12 to 33 %) in the validation below.

The gates were registered before the code (2026-12-24). Each case is a 10 mm bar between 300 and 400 K whose conductivity changes 10 to 300
times within 1 to 50 K, against the exact heat rate (Kirchhoff's integral of the table). The limit 0.25 was chosen after 238 such solves and judged on 104 new cases:

| Gate | Measured |
|---|---|
| Documents that solved before keep every bit | 34 of 34 random cases, and the examples: met |
| No refusal blames the table when the solution is inside it | 0 of 104 (68 other cases: 13 before, 0 now): met |
| At least 90 % solve | 70 of 104: registered, not met |
| Within 5 % of the exact heat rate at the smallest elements, for changes over 30 K or more | at most 0.1 % off at 0.05 mm for ratios of 10 to 100; a ratio of 100 within 30 K does not solve at 0.25 mm or 0.1 mm: registered, not met |
| Every heat rate more than 5 % off warns | 43 of 43: met |
| No warning where the heat rate is less than 1 % off | 1 of 13 warned: registered, not met |
| At most 200 corrections in the second try | 200 allowed: met |

- The share that solves is **registered, not met.** Smaller elements did not help: in 2D 4, 8 and 16 of 24 cases were refused at 1, 0.5 and
  0.25 mm. The likely cause, not proved, is that an element's single conductivity jumps from one correction to the next.
  A conductivity averaged over each element's temperatures would remove the jump; it changes every result and is not done here.
- An independent sample found two more misses. In 13 of 145 refusals the message still said *extend the table* although the solution lay inside it.
  And 11 of 166 heat rates more than 5 % off, at most 9.4 %, had no warning. With the bound on the temperatures (above), a new steady
  sample of 160 runs says *extend the table* in 0 of 62 refusals, 1 before; the same 98 solve.
- The false warning is **registered, not met.** Errors of single elements can cancel in the total heat rate, which the measure does not see.
  The limit is kept low so that no large error is missed.

The transient documents were judged the same way, registered before the judging runs (2027-01-02). The same bar starts at 300 K; in 2D its
end is held at 400 K from the first step, in 3D a heat flux enters one face. The yardstick is a 1D solve on 1,600 elements at the run's
own times: the heat rate (2D) or the rise of the heated face (3D), and the stored heat. A run is wrong when either is more than 5 % off,
right when both are within 1 %. 2D elements of 1, 0.5 and 0.25 mm (and 0.125 mm for milder tables), 3D of 2 and 1 mm; 288 runs, 144 ending at
steady state and 144 while the temperature still moves, and 12 more whose table the exact solution leaves:

| Gate | Measured |
|---|---|
| Documents that solved before keep every bit | 135 of 135: met |
| Refusals before that now solve: at least 19.8 %, the share of the registered dry run's lower bound | 32 of 153 (20.9 %), none lost: met |
| No refusal says *extend the table* where the exact solution stays inside it | 53 before, 7 now, all 3D with a heat flux: registered, not met |
| Tables the exact solution leaves still say *extend the table* | 12 of 12: met |
| At most 5 % of wrong runs without the warning | 12 of 58 (20.7 %; 95 % interval 12.3 to 32.8 %): registered, not met |
| At most 10 % of right runs with the warning | 1 of 60 (1.7 %): met |
| Runs the second try solves stop at the usual residual | largest 8.6e-15: met |

- The silent wrong runs are **registered, not met.** The warning reads the last stored time: 5 of 33 wrong runs at steady state and 7 of
  25 still moving were silent. A steep change that the elements span only during the run is not judged. Reading the measure over every
  stored time silenced 5 of 51 wrong runs of the registered dry run against 6 of 51, and is not done here. Found after the judging
  (post hoc): the 7 moving ones are as far off with a constant conductivity, so their error is that of the mesh or the time steps, which
  this warning does not measure. The 5 at steady state are 3D runs driven by a heat flux and judged by the heated face's temperature
  (measures 0.012 to 0.20, errors −48 % to +24 %). The limit was set on solves with prescribed temperatures, judged by the heat rate;
  a given flux puts the same error into the temperature, which the measure weighs differently (likely cause, not proved). Neither a
  lower limit nor the sums over the stored times closes the gap: at limits 0.10 to 0.25, 7 to 12 of the 58 stay silent. A measure of
  the temperature's error for documents driven by a flux would need a registration of its own.
- A smaller time step can lose a solve: with every step cut in ten, 3 of the first 10 runs that the second try solved were refused
  (2D, 0.25 and 0.5 mm). The cause is not known.
- A document with a heat flux or a source has no bound on its temperature, so a Newton step that leaves a table keeps *extend the table*,
  even where the exact solution stays inside it. A bound for such documents would need a rule of its own and is not done here.

## Results

Result formats, layouts and array names are those of the constant-k document. The summary adds
`thermal_conductivity_model` (per material with a table: `model`, `points`, `temperature_range`
and the minimum and maximum k of the table, each `{value, unit}`) and `newton_residuals` (the
normalized free residual of each iterate, the first that of the initial field; in the transient
kinds one such list per interval). In the steady kinds the minimum and maximum conductivity in the
summary are those of the solved field. galerkin's history of k on the elements is not saved.

`thermal.transient3d` checks each interval's energy balance against the heat rate that raises
every free node by 1 K; that scale takes a constant k, and a region with a table uses the table's
smallest k (the smallest conduction to fixed nodes, so the strictest check).

## Studio

Studio's screens have no k(T) payload yet. The server refuses a material with a table by name
before any job starts:

- the 2D region routes (`/api/thermal/validate`, `/api/thermal/run` and the transient ones):
  `invalid_document` with `path` `materials.<m>.thermal_conductivity`;
- the 3D run route (`/api/model3d/run`): 400 `E-CONTRACT` at that path; the builder's check
  (`/api/model3d/check`) reports the same refusal under Run.

The words are *materials.<m>.thermal_conductivity: Studio has no payload for a temperature table
of thermal_conductivity yet; give one constant value such as "2 W/(m K)", or run the document
with simcase*. The screens are unchanged.

## Validation (2026-12-15)

Registered before the implementation; `tests/simcase/test_thermal_conductivity_table.py`,
`tests/simcase/test_thermal_conductivity_table_transient.py` and
`tests/simcase/test_studio_thermal_conductivity_table.py`. The steady kinds:

| Check | Result |
|---|---|
| K1: `run` against a direct engine call with the test's own model (same mesh and arguments), SHA-256 of the temperature | equal: 2D region example, 3D slab |
| K2: a two-point table with one k against the constant document | ≤ 1e-10 relative (2D region example, 3D slab) |
| K3: a 10 mm slab, 300 K and 500 K at the ends, k = 10 (1 + 0.004 (T − 300)) W/(m K), against the Kirchhoff closed form | h/2 error gate met; order gate **registered, not met** (below) |
| K4: each refusal above, before the solve | met |
| K5: a narrow table (real input) → `E-DOMAIN` at the material; a stand-in Newton failure → the nonlinear refusal at `physics.<n>` | met; the registration named `E-CONTRACT` for the Newton refusal, the existing nonlinear heat code `E-DOMAIN` is kept for consistency (**registered, not met** for the code) |
| S1: Studio refusals | met |

K3, the closed form T(x) = T0 + (√(1 + b (2 + b ΔT) ΔT x / L) − 1) / b was computed without the
engine before the comparison. Nodal maximum error:

| | h = 1 mm | h = 0.5 mm | order | 0.25 mm (post hoc) | order 0.5 → 0.25 (post hoc) |
|---|---|---|---|---|---|
| 2D (62 → 193 → 660 nodes) | 5.5188e-2 K | 2.6236e-2 K (1.31e-4 ΔT) | 1.073 | 7.7932e-3 K | 1.75 |
| 3D (186 → 960 → 5985 nodes) | 9.2154e-2 K | 6.1142e-2 K (3.06e-4 ΔT) | 0.592 | 1.6096e-2 K | 1.93 |

The registered gate was error ≤ 1e-3 ΔT at h/2 (met) and order ≥ 1.8 between h and h/2 (not met:
1.07 and 0.59). The largest error is near the cold end; the order approaches 2 only below
0.5 mm (post hoc), so at these sizes the unstructured meshes are still pre-asymptotic. K1 shows
that the document passes the model the engine is validated with.

Recorded (not asserted): the Newton iteration of the K1 documents converged to a residual of
2.1e-16 (2D region example, 5 residual entries) and 1.3e-16 (3D slab, 6 entries).

The transient kinds (K3 is registered for the steady kinds only):

| Check | Result |
|---|---|
| K1: temperature history of `run` against the direct call with the test's own model, SHA-256 | equal: the transient region example with tables, a 3D slab heated by an inward flux |
| K2: a two-point table with one k against the constant document, whole history | ≤ 1e-10 relative (both) |
| K5: a table the solve leaves (real input: the 2D example's insulation table stopping at 302 K; the 3D slab table stopping at 500 K) → `E-DOMAIN` at that material; a stand-in Newton failure, raised directly and inside the 2D step error → `E-DOMAIN` at `physics.<n>` | met; code as in the steady kinds (**registered, not met** for the code) |

Recorded: 2D example 8 intervals, at most 6 residual entries, last residuals ≤ 1.6e-16; 3D slab 4
intervals, at most 7 entries, last residuals ≤ 1.3e-16.

Post hoc (not registered): the refusal of a Newton step that leaves a table names the material in the
steady kinds too; a real steady run leaves a table through the named-model path, so a stand-in engine
raises galerkin's step message there (2D and 3D).

## Validation: one property from physmat (2026-12-22)

Registered before the implementation (amendment 2 before any run; amendment 3 post hoc, after the
2D kind refused a flux before any solve); `tests/simcase/test_physmat_property_reference.py`.

| Check | Result |
|---|---|
| T1: transient 2D and 3D slabs, written once in mm and degC, with the reference against an inline table of the same SI points, every saved time | ≤ 1e-12 relative (met) |
| T2: the 10 mm aluminum slab from 300 K to 20 s against the pinned Kirchhoff values, gate 0.3 K at h = 0.5 mm | met, table below |
| R1: the refusals above, before the solve where the inputs allow it (engine not called); the step named during a transient solve | met |
| R1: a whole-record reference in transient heat becomes `E-PROPERTY-MISSING` | **registered, not met**: it stays the existing `E-CONTRACT`, now with a hint, so the existing tests run unchanged |
| R2: the summary names the record, points, range, uncertainty and source | met |
| A6: steady 2D and 3D with the reference against the whole-record document | ≤ 1e-12 relative (met) |
| A7: save and load, slot table, Studio's headless validation | met |

T2's steady state is the Kirchhoff profile U(T(x)) = (x / L) U(600 K). In 3D, 300 K is held at
x = 0 and the inward flux q = U(600 K) / L = 7111960 W/m² (computed from the data alone) enters at
x = L. In 2D, 300 K is held at both ends at t = 0, and x = L is held at 600 K at every later time.
The volumetric heat capacity is 2.4e6 J/(m³ K), and 5 L² c / k_min = 5.77 s. Nodal maximum error of
the 20 s field:

| | h = 1 mm | h = 0.5 mm | last step's largest change |
|---|---|---|---|
| 2D | 6.19e-3 K | 3.31e-3 K | 1.1e-4 K |
| 3D | 2.19e-2 K | 1.30e-2 K | 0.106 K |

The 3D errors at 20 s (2.19e-2 K at h = 1 mm, 1.30e-2 K at 0.5 mm) still include part of the
transient, left by backward Euler's large final steps, so no order of convergence can be read from
them: run to 80 s as a diagnostic, the error at h = 1 mm is 1.75e-2 K. The gate (0.3 K) does not
depend on this.

## Limits

- An axisymmetric region document runs with a table (the same engine call with
  `coordinate_system="axisymmetric"`), but none of the checks above is axisymmetric.
- Linear interpolation between the points: give enough points where k bends.
- No extrapolation: the table must cover every temperature the solve reaches, including
  intermediate Newton iterates.
- Not in multiphysics documents, the shape derivative, Studio, or the physics-level k of a
  rectangle document.
- A transient document takes one constant volumetric heat capacity: physmat's c_p(T) tables are
  not read.
- With a named physmat table, any constant ambient temperature outside the table is refused before
  the solve. This holds even where the solved temperatures might have stayed inside it: radiation to a
  cold sky, or convection to a hot gas, whose ambient lies outside the table is refused although the
  solid stays inside. A `linear_resistivity` model refuses an ambient outside its range the same way.
