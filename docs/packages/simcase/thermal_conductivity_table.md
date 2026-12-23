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
table*. Transient heat, Joule, mechanics and multiphysics documents read no library property and
refuse the reference by name (`E-CONTRACT`); no kind replaces a table by a constant.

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

## Limits

- An axisymmetric region document runs with a table (the same engine call with
  `coordinate_system="axisymmetric"`), but none of the checks above is axisymmetric.
- Linear interpolation between the points: give enough points where k bends.
- No extrapolation: the table must cover every temperature the solve reaches, including
  intermediate Newton iterates.
- Not in multiphysics documents, the shape derivative, Studio, or the physics-level k of a
  rectangle document.
