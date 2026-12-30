# Fatigue life from a document's stress history (`results.fatigue`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/fatigue_life.md)

[Documentation home](../../README.md)

`results.fatigue` asks a run how many times a part survives the stress history the run has just computed. It
is post-processing, not a physics type. Two 3D types store the stress at every study time and take it:

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

- [`mechanics.transient_thermoelastic3d`](mechanics_transient_thermoelastic3d.md): thermal cycles, such as a
  heater that switches on and off;
- [`mechanics.transient3d`](mechanics_transient3d.md): vibration after a step load.

For each tetrahedron the stress tensors become one signed scalar per time. Rainflow counting turns that series
into cycles, and Miner's rule sums their damage over the material's Basquin curve. The functions are
[`galerkin.fatigue.equivalent_stress` and `basquin_damage`](../galerkin/fatigue.md), which hold the method.

```json
{
  "openphysics": "0.3",
  "name": "Bar between rigid walls, one power cycle",
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
    "background": {"material": "copper"}}}},
  "materials": {"copper": {
    "thermal_conductivity": "400 W/(m K)", "volumetric_heat_capacity": "3.4e6 J/(m^3 K)",
    "youngs_modulus": "120 GPa", "poisson_ratio": 0.34, "linear_expansion_coefficient": "17e-6 1/K",
    "fatigue_strength_coefficient": "500 MPa", "fatigue_strength_exponent": -0.12}},
  "physics": {"cycle": {
    "type": "mechanics.transient_thermoelastic3d",
    "initial_temperature": "300 K", "stress_free_temperature": "300 K",
    "heat_source_density": "2e7 W/m^3", "heat_source_window": ["0 s", "10 s"],
    "convection": {"z1": {"heat_transfer_coefficient": "2000 W/(m^2 K)", "ambient_temperature": "300 K"}},
    "supports": {"x0": "roller", "x1": "roller", "y0": "roller", "z0": "roller"}}},
  "study": {"type": "transient", "time": {"unit": "s", "values": [
    0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6, 6.5, 7, 7.5, 8, 8.5, 9, 9.5,
    10, 10.5, 11, 11.5, 12, 12.5, 13, 13.5, 14, 14.5, 15, 15.5, 16, 16.5, 17, 17.5, 18, 18.5, 19, 19.5,
    20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39,
    40, 42.5, 45, 47.5, 50, 52.5, 55, 57.5, 60, 62.5, 65, 67.5, 70, 72.5, 75, 77.5, 80, 82.5, 85, 87.5,
    90]}},
  "results": {"fatigue": {
    "periodic": true, "equivalent_stress_measure": "signed_von_mises", "mean_stress_correction": "none"}},
  "mesh": {"element_size": "5 mm"}
}
```

The box above needs `meshloom`, the 3D mesher that `pip install "openphysics[cad]"` adds. A plain box also runs without it, written as
[one `layers` feature](../../capabilities.md#3d-shapes-that-need-meshloom); `x0`, `x1` and `y0` are then named `left`, `right` and `bottom`.

```sh
python -m simcase example fatigue_power_cycle -o cycle.json
python -m simcase run cycle.json
```

The run ends with `fatigue: largest Miner sum 4.24171e-09 per period, 2.35754e+08 repeats to failure,
tetrahedron 206`. The fatigue constants are for illustration only: physmat has no fatigue data, so take them
from a source for your material and its condition.

## Keys

| Key | Meaning |
|---|---|
| `results.fatigue.periodic` | required: `true` when the study is one period of a repeating history, `false` when it happens once |
| `results.fatigue.equivalent_stress_measure` | required: `"signed_von_mises"` (the von Mises stress with the sign of the trace) or `"maximum_principal"` |
| `results.fatigue.mean_stress_correction` | required: `"none"`, `"goodman"`, `"gerber"` or `"swt"` (Smith–Watson–Topper) |
| `materials.<m>.fatigue_strength_coefficient` | σ_f′ > 0 of S_a = σ_f′ (2 N_f)^b, such as `"900 MPa"`, for every material of the mesh |
| `materials.<m>.fatigue_strength_exponent` | b < 0, a bare number |
| `materials.<m>.ultimate_tensile_strength` | S_u > 0: needed by `"goodman"` and `"gerber"`, refused with the other two |

Each region takes its own material's curve. The three choices have no default because each changes the life
much. The keys are checked before any solve: a missing constant is `E-PROPERTY-MISSING` at its material, a
constant no one asked for is refused, and so is `results.fatigue` on a type that stores no stress history. The
Coffin–Manson constants `fatigue_ductility_*` are refused by name: they need a plastic strain history. At most
20,000,000 stress values (tetrahedra × study times) are counted.

## Results

Two arrays join the run's own in `fields.npz`, at the end: `miner_sum` (T,), the damage of one pass of the
history, and `repeats_to_failure` (T,), its inverse, infinite where nothing damages. The result format and
layout do not change, and a document without `results.fatigue` saves exactly what it saved before.

`summary.json` gets `fatigue`: the choices, `maximum_miner_sum` and `minimum_repeats_to_failure` with their
tetrahedron, region and centroid, the same two per region (`by_region`), and the worst tetrahedron's cycles:
`counted_cycles`, and in `largest_cycles` up to 20 of them, the most damaging first, each with its stress
range, mean stress, count (1 or 0.5), damage and the two study times that bound it.

With Goodman or Gerber, a cycle whose mean stress reaches S_u has infinite damage: that is a static failure,
not fatigue. A sum beyond the largest floating-point number is infinite too, with any correction: the stress is then
far above the S-N curve. The run finishes, warns with `W-FATIGUE-UNBOUNDED` and the cause, and gives the number of such tetrahedra and
the largest finite sum. The arrays hold the infinity; the summary writes `null`. With `--strict` the exit code
is 3.

**A part of the range that the measure misses.** `maximum_principal` reads compression as 0, so a stress that swings between tension and
compression counts with half its range. `signed_von_mises` reads both senses of a shear as positive. A constant stress across the
one that swings, such as a clamping pressure, hides a part of the range from both. The run counts the same history a second
time along the largest change of the stress
([`galerkin.fatigue.reference_stress`](../galerkin/fatigue.md#equivalent-stress)). It warns with `W-FATIGUE-SIGN` when that damages as a stress more than 5 %
higher would, and gives both sums. The arrays and the summary keep the measure asked for. `physics.<name>.accept` with
`{"W-FATIGUE-SIGN": "reason"}` acknowledges it, for example when only opening stress is meant. A bar between walls at ±81.6 MPa
came out with 323 times its life, without a word, before this check (2026-12-24).

## Study times far apart

The life goes with a high power of the stress, so study times that look close enough for the temperature can put it off by a large
factor. Two errors add up: the temperature lags behind (backward Euler), and a stress can peak between two study times. In 219 random
documents of a bar cooled on one face the life came out up to 23 times too long, and nothing said so.

A `mechanics.transient_thermoelastic3d` run with `results.fatigue` therefore estimates the shortest life that closer study times would
give, and warns with `W-TIME-STEP` at `results.fatigue` when its own is off by more than a factor of 1.17:

```text
W-TIME-STEP at results.fatigue: the shortest life, 5.85e+07 repeats, is about 2.9 times too long because the study times
  are far apart: solves with every step cut into 4 and more put it near 2e+07 repeats. Cut every step of study.time into 16
```

- The run solves the heat again with every step cut into quarters, and again with these halved. The first quarter of a step after a
  sudden change (the start, a source that switches) is cut down to 1/64 of the step. The stress is solved only at the times that begin and
  end the damaging cycles, usually 8 to 20. The two lives are extrapolated. The stored result does not change.
- **The estimate is not a substitute for the run it asks for.** Where more than 200 study times would be needed, the warning names the
  steps to cut first; cut the slow ones little.
- To keep the study times, accept the code in the physics entry: `"accept": {"W-TIME-STEP": "<reason>"}`. This also accepts the
  `W-TIME-STEP` of the temperature in the same document. `simcase run --strict` stops at a warning that is not accepted.
- It costs time: two heat solves with 4 and 8 times the steps and the extra stresses. A run took 1.8 to 3 times as long, on
  small meshes up to 4.7 times.
- `"signed_von_mises"` jumps where the trace of the stress changes sign, so there the life itself depends on where the times fall.

## Validation

`tests/simcase/test_fatigue_life.py` holds the checks fixed before implementation (2026-12-23). Measured on
Linux, Python 3.12, one OpenBLAS thread, with the Haswell and SkylakeX kernels; both give the same verdicts.
All are met.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| B1–B3 | Both types, both measures, periodic and not, against the two engine functions called on the stored stress; on an existing mesh, on its read-back and as saved | identical | identical |
| B4 | Both types without `results.fatigue`: arrays, names, order and summary | identical | identical, also against `main` before this change |
| F1 | The bar without convection: σ_xx = −E α (T − T₀) and nothing else, so D = 1/N_f per period, half of it once | 1e-9, every tetrahedron | 1.4e-13 |
| F2 | F1 with two materials that differ in their Basquin constants only | 1e-9 | 1.6e-13 |
| F3 | F1 in tension with each of the four corrections, against the corrected amplitude's closed form | 1e-9 | 1.4e-13 |
| F4 | The vibration after a step load, 16 to 68 cycles per tetrahedron, against another definition of rainflow written in the test | 1e-12 | 2.4e-15 |
| U1 | The example in m, Pa, GPa and ms | 1e-9 | identical |

**The warning for study times** (2026-12-24), judged with criteria registered first on 380 random documents that were not used to choose
the rule: 260 bars that warm evenly, against the closed form, and 120 bodies with uneven temperatures (Biot number 0.05 to 5, a heated
face, a wall at a fixed temperature, one or both ends held), against the same document with every step cut into 8 and 16, extrapolated.
All four mean stress corrections, 1/b from −6.7 to −20. "Wrong" is off by more than a factor of 1.25, "right" within 1.1.

| Criterion | Measured |
|---|---|
| no wrong life without the warning | **registered, not met**: 1 of 224 missed, at a factor of 1.254 |
| at most 5 % of the right lives warned | 2 of 107 |
| the life it names within a factor of 2 for 90 % | 241 of 250 |
| the steps it names give a life within 1.25 | **registered, not met**: 184 of 186, the other two 1.48 and 1.65 off; for 64 of 250 warnings they exceed 200 study times |
| added time at most that of the run's elastic solves | **registered, not met**: 0.9 times with 36 study times and 18,432 tetrahedra, 1.7 to 2.2 times with 7 to 11, about 6 times on small meshes |
| no warning without cooling | none in 60 bars |
| arrays and summary unchanged | bit for bit in 20 documents |

An independent review of 244 other documents (layers of five materials, radiation, held temperatures) found 152 lives more than 1.25 times off. One had no
warning, at 1e48 repeats. None of 37 within 1.1 was warned. The named steps left 3 of 76 more than 1.25 times off (1.26, 1.60 and 3.8), all below one repeat or above 1e30.

Seven deliberate mistakes each make the test file fail: the first time dropped, `periodic` flipped, one
material's constants for every region, the correction or the measure ignored, tetrahedra mixed up, and fatigue
computed without a request.

**How the example's life moves with its times and mesh** (recorded, not a criterion): the repeats to failure
of the worst tetrahedron.

| Study times | 5 mm | 2.5 mm |
|---|---|---|
| 12, the example's until 2026-12-24 | 3.04e8 | 3.00e8 |
| the example's 81 | 2.36e8 | 2.33e8 |
| each interval halved, 161 | 2.26e8 | 2.23e8 |

Halving the example's intervals changes the stress range by 0.5 % and the life by 4 %, because the life goes with the
stress to the power 1/b = −8.3. With the 12 times the bar was 1.6 K too cool at its peak and the life 35 % too long; a run with them warns
`W-TIME-STEP` ([long steps](thermal_transient2d.md#time-error-of-long-steps)). No warning does not mean that a life is right: check it this way before using it.

## Limitations

- **Only the stored study times count**, and the temperature is stepped from one to the next. With `mechanics.transient_thermoelastic3d`
  the run [estimates what that does to the life](#study-times-far-apart) and warns; with `mechanics.transient3d` nothing does. Put study
  times at the expected peaks, such as the moment a source switches off.
- **Linear tetrahedra hold one stress each**, so the peak at a notch or a corner is underestimated and the life
  there can be far too long. Refine at the notch and compare. There is no notch (Neuber) correction.
- **The signed von Mises stress is one number for a whole tensor.** Its sign jumps where the trace changes
  sign, which can invent or hide a range, and it does not suit loads whose components vary out of step
  (nonproportional loading). There is no critical-plane criterion.
- Stress–life only: no endurance limit, surface, size or reliability factor, and no plastic strain–life.
- One period is repeated as it is. For a thermal cycle that does not return to its first temperature, the
  jump back to the start counts as part of the cycle.
- No static load with a separate load history, and no life from a [random vibration](mechanics_random_vibration3d.md)
  density.
- The engine's own [limits and validation](../galerkin/fatigue.md#validation) apply.
- Not available in Studio. Verified on Linux.
