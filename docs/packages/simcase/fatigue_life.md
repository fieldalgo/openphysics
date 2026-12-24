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
  "study": {"type": "transient", "time": {"unit": "s", "values": [0, 2, 4, 6, 8, 10, 15, 20, 30, 45, 60, 90]}},
  "results": {"fatigue": {
    "periodic": true, "equivalent_stress_measure": "signed_von_mises", "mean_stress_correction": "none"}},
  "mesh": {"element_size": "5 mm"}
}
```

The box above needs `meshloom`, the 3D mesher that is built from source. A plain box also runs without it, written as
[one `layers` feature](../../capabilities.md#3d-shapes-that-need-meshloom); `x0`, `x1` and `y0` are then named `left`, `right` and `bottom`.

```sh
python -m simcase example fatigue_power_cycle > cycle.json
python -m simcase run cycle.json
```

The run ends with `fatigue: largest Miner sum 3.28725e-09 per period, 3.04206e+08 repeats to failure,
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

**A reversal the measure misses.** `maximum_principal` reads compression as 0, so a stress that swings between tension and
compression counts with half its range. `signed_von_mises` reads both senses of a shear as positive. The run counts the
same history a second time with its sign taken from the largest stress of the history
([`galerkin.fatigue.reference_stress`](../galerkin/fatigue.md#equivalent-stress)). It warns with `W-FATIGUE-SIGN` when that damages as a stress more than 5 %
higher would, and gives both sums. The arrays and the summary keep the measure asked for. `physics.<name>.accept` with
`{"W-FATIGUE-SIGN": "reason"}` acknowledges it, for example when only opening stress is meant. A bar between walls at ±81.6 MPa
came out with 323 times its life, without a word, before this check (2026-12-24).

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

Seven deliberate mistakes each make the test file fail: the first time dropped, `periodic` flipped, one
material's constants for every region, the correction or the measure ignored, tetrahedra mixed up, and fatigue
computed without a request.

**How the example's life moves with its times and mesh** (recorded, not a criterion): the repeats to failure
of the worst tetrahedron.

| Study times | 5 mm | 2.5 mm |
|---|---|---|
| the example's 12 | 3.04e8 | 3.00e8 |
| each interval halved, 23 | 2.57e8 | 2.54e8 |

Halving the time intervals changes the peak stress by 2 % and the life by 16 %, because the life goes with the
stress to the power 1/b = −8.3. Check a life this way before using it.

## Limitations

- **Only the stored study times count.** A peak between two of them is not seen, and the life comes out too
  long. Put study times at the expected peaks, such as the moment a source switches off.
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
