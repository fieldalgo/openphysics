# 2D electroquasistatics documents (`em.transient_electroquasistatic2d`, `em.electroquasistatic2d`)

[한국어](../../locales/ko/pages/packages/simcase/em_electroquasistatic2d.md)

New to this? Start with the [guided example](em_electroquasistatic_tutorial.md).

Conduction and polarization together, on the material regions of one version 1 component: `2d` (per metre of depth, with
totals for its `depth`) or `axisymmetric` ((r, z), totals over the full revolution).

| Type | Gives |
|---|---|
| `em.transient_electroquasistatic2d` | after voltages are applied: the potential, the charge that gathers where materials meet, the charge each conductor delivers, conduction currents, loss and stored energy at every instant |
| `em.electroquasistatic2d` | at one or more frequencies: currents, loss, the impedance between two conductors with its parallel R and C and tan δ, and the conductance and capacitance matrices of several |

The solve is galerkin's [electroquasistatics](../galerkin/electroquasistatic.md) on linear (P1) triangles:
`div(σ grad V + d/dt(ε0 εr grad V)) = 0`. **There is no magnetic induction**: no skin effect, no inductance, no wave
propagation. Breakdown and discharges are not in the model either.

```json
{
  "openphysics": "0.3",
  "name": "Charge gathering between two insulation layers after a voltage step",
  "geometry": {"version": 1, "components": {"insulation": {
    "dimension": "2d", "length_unit": "mm", "depth": "100 mm",
    "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 2},
    "background": {"material": "oil"},
    "features": [{"name": "board", "type": "rect", "x": 0, "y": 0, "w": 4, "h": 1, "material": "pressboard"}]}}},
  "materials": {
    "oil": {"relative_permittivity": 2.2, "electrical_conductivity": "3e-9 S/m"},
    "pressboard": {"relative_permittivity": 4.4, "electrical_conductivity": "1e-10 S/m"}},
  "physics": {"field": {
    "type": "em.transient_electroquasistatic2d",
    "prescribed_electric_potential": {"bottom": "0 V", "top": "1 kV"}}},
  "mesh": {"element_size": "0.25 mm"},
  "study": {"type": "transient", "time": {"unit": "ms", "values": [0, 1, 2, 4, 6, 8, 10, 15, 20, 30]}}
}
```

`examples/simcase/em_charging_two_layer_insulation.json` is this document to 120 ms, in 27 steps: the layers relax with
18.9 ms, and 14.8 nC gather on their common face. `examples/simcase/em_lossy_bead_axisymmetric.json` is a weakly
conducting bead in an insulating liquid between plates, at 50 Hz to 1 MHz: its tan δ is largest near 1 kHz of the five
frequencies.

## Input

- **Geometry and mesh**: as in [`em.electrostatics2d`](em_electrostatics2d.md#input), background material included. An
  electrode inside the body is a void feature, named by a selection of its sides or as `outer`.
- **Materials**: local records or `"physmat:vacuum"`. `electrical_conductivity` ≥ 0, default 0 S/m;
  `relative_permittivity` > 0, default 1. At a frequency it may be complex, with an imaginary part ≥ 0 as loss
  (`exp(-iωt)`). A run in time refuses a complex value: give the loss as a conductivity.
- **`prescribed_electric_potential`**: `{boundary: potential}`, at least one. Each name is one conductor, and shared nodes
  go to the name written first ([the rule](em_electrostatics2d.md#shared-nodes-the-order-of-prescribed_electric_potential-decides)).
  A boundary without a name carries no current (`I-DEFAULT-BOUNDARY`). Every connected part of the body needs a conductor.
- **In time**, a potential is a value, or a waveform as in [`em.transient_eddy2d`](em_transient_eddy2d.md):
  `{"waveform": "sine", "amplitude", "frequency", "phase"}`, amplitude · **sin**(2πft + phase), or
  `{"waveform": "table", "time", "values"}`. `study` is `{"type": "transient", "time": ...}` with any spacing, at most
  20,001 instants. `time_integration` is `"sdirk2"` (default, second order) or `"backward_euler"` (first order).
  Backward Euler never reverses a charge but needs far shorter steps: one step of a relaxation time leaves 50 % of a charge
  where 37 % is right.
- **At a frequency**, a potential is a peak value or `{"amplitude", "phase"}`, amplitude · **cos**(2πft + phase).
  `frequency` is one value above 0 Hz or a tagged array. `admittance_matrix: {"ground": [names]}` also gives the matrix of
  the other conductors against those names.

**A run in time starts uncharged**, and the voltages act at its first instant. Index 0 is the state just after, before any
conduction: potentials divide as between capacitors, and **the charge of a metal has not moved yet**. A floating metal is one
potential from the first step on, and the loss and the conduction currents at index 0 mean nothing. **Where metal touches an
electrode**, that electrode's `current` means nothing at index 1 either, and with a poorer conductor (graphite, salt water) or very short steps at a few more, which the warning counts: in a strip 1 mm wide, 100 V on 1 mm of copper over 1 mm of a dielectric gave
3.7e11 W/m and 4.6e9 A/m at index 0, and the steady current is 1.0e-9 A/m. `charge` and `stored_energy` at index 0 are those of
a body with an insulator in place of the metal: in random plates of a dielectric and copper that charge was 62 to 95 % too small. From index 1 on `charge` is right, and its change over
a step gives the total current. `W-METAL-START` names those values. A table or a sine that starts from 0 V has no such peak: index 0
is then zero throughout, and the current of an electrode on metal is read from index 1 on.
Where a table **jumps later on**, the current of such an electrode is the charge of the jump over the length of that step: it grows as the step shrinks, and
`W-CHARGE-TIME-STEP` stays whatever the steps. Read `charge` there.

Not taken, and refused by name: `free_charge_density`, `initial_electric_potential`, `reference_electric_potential`,
`element_order`, `open_boundary`, library materials other than vacuum, tensors, conductivities that depend on temperature,
0 Hz (use `electric.steady2d`), plots. A run whose arrays would pass 2 GiB is refused after meshing. Studio does not open
these documents.

## Results

The summary gives the values of each conductor, region and interface; `fields.npz` holds the series. On a planar component
the charges, currents, powers, energies and admittances are per metre, their names end in `_per_depth`
(`charge_per_depth`), and the summary gives totals beside them when there is a `depth`.

| Array, in time | Shape | Meaning |
|---|---|---|
| `electric_potential`, `electric_field` | (S, N), (S, M, 2) | V at the nodes, V/m per triangle |
| `free_charge` | (S, N) | charge gathered at each node; zero at the conductors' nodes |
| `interface_free_charge` | (S, interfaces) | its sum over the nodes the same regions share, the conductors' left out. **On a body with two faces the opposite charges cancel in it** |
| `interface_positive_free_charge`, `interface_negative_free_charge` | (S, interfaces) | the sums over the nodes with a positive and with a negative charge: read the charge of each face here |
| `charge` | (S, conductors) | charge each conductor has delivered since before the first instant |
| `current` | (S, conductors) | **conduction current alone** into the body |
| `joule_power`, `region_joule_power`, `stored_energy` | (S,), (S, regions), (S,) | loss and stored energy |
| `minimum_electric_potential`, `maximum_electric_potential` | (S, regions) | of each region: read a floating metal's potential here |

The mean total current of a conductor over a step, displacement current included, is the difference of `charge` over the
step's length.

| Array, at frequencies | Shape | Meaning |
|---|---|---|
| `electric_potential`, `electric_field`, `current_density` | (F, N), (F, M, 2), (F, M, 2) | complex peak phasors, `exp(-iωt)`; the density with its displacement part |
| `current` | (F, conductors) | total current, complex |
| `joule_power`, `region_joule_power` | (F,), (F, regions) | time-averaged loss |
| `admittance` | (F, K, K) | with `admittance_matrix`: Y = G − iωC, complex; G and C are in the summary |

The summary also gives each region's mean potential, a complex number, and the largest distance from it: read a floating
metal there.

With conductors at two different potentials the summary has `two_terminal`, between the names at one and those at the other: tan δ, and the impedance, parallel resistance
and capacitance (a planar component without a `depth` gives the parallel conductance and capacitance per metre). With one potential, or three and more,
`two_terminal_note` says why there is none. Mesh
arrays and `time` or `frequency` are saved too.

**The largest field** of an element is a mean over it, and converges slower than everything above: beside a round electrode in
a coarse mesh it was up to 45 % low while the admittance was right to 5 %. At a sharp edge it has no limit. **The energy lost** in
a run in time is not the trapezoid of `joule_power`: with few steps that was up to 2.8 times the right value. Between two instants
at constant potentials it is the sum of V × the change of `charge` over the conductors, less the change of `stored_energy`.

## Warnings

`--strict` ends with 3 for each of them. Once you have judged one, give its reason in the physics entry:
`"accept": {"W-CHARGE-REVERSAL": "only the end counts"}`.

- **`W-CHARGE-REVERSAL`** (`study.time`): a step is so long against a material's relaxation time ε/σ that `sdirk2`
  reverses the sign of a relaxing charge there. The message names the step and the region. Take steps below 2.4 relaxation
  times, or `"backward_euler"`.
- **`W-WAVEFORM-SAMPLING`** (`study.time`, before the solve): the longest step leaves fewer than 20 steps in a period of a
  sine. How far off such steps are depends on the material and the frequency: the charge of one two-layer plate was 0.06 % off at 20 steps, 0.3 % at 10
  and 1.3 % at 5; that of another was 0.12, 0.51 and 2.6 % off.
- **`W-METAL-START`** (`study.time`): a region relaxes in less than 1/1000 of the first step and its loss at index 0 is above 5 % of the
  largest later one. The message names the region and the electrodes that touch it: see [Input](#input). The two estimates below leave those values out.
- **`W-CHARGE-TIME-STEP`** (`study.time`): the steps are too long. Where a step changes a charge or a conduction current by
  more than 20 % of its largest value (`sdirk2`; 4 % with `backward_euler`), the run is repeated with every step halved,
  which takes two to three times as long again. The warning comes above an estimated error of 3 % of the largest value, and
  says how many times shorter the steps should be. The summary has the estimate as `estimated_time_error`.
- **`W-FIELD-RESOLUTION`** (`mesh.element_size`): the mesh is too coarse. The errors of each conductor's current and charge, of the
  loss, in all and in each region, and of each entry of `admittance_matrix` are estimated one by one. The warning comes above
  2 %, says which of them are off by how much, and names an element size. **Shapes, a background or `mesh.controls` with sizes of their
  own** do not follow `mesh.element_size`: the message then names each size, all smaller by the same factor, and the region that makes the
  largest part of the error. The summary has the largest as
  `estimated_mesh_error` and what it belongs to as `estimated_mesh_error_of`.
  - Each error is the product of the solution's error and that of a second solution, such as one conductor alone at 1 V. This takes
    about half as long again as the solve in 2D, and about as long as the solve in 3D.
  - It is judged at the lowest, the middle and the highest frequency; in time at the first and last instants and at those
    of the largest energy and loss. The loss is often the largest at the first instant, before charge has gathered.
  - It is an estimate, not a bound: some errors were twice as large, and with one or two elements across a gap more. In time the
    loss of a small body whose charge has almost relaxed was up to four times as far off: one 6.2 % off was estimated at 1.9 %.
- Neither warning looks at **what is small**: a charge, a current, a region's loss or an entry below 0.5 % of the largest of its
  kind. Nor do they judge the field at a point. `W-FIELD-RESOLUTION` does not see an interface's charge split by sign: in 14 of a review's 300
  documents such a charge, 0.1 to 6 % of the conductors', was 6 to 33 % off because of the mesh.
- **`W-CONTACT-WITHOUT-AREA`** (`prescribed_electric_potential`): two conductors, or two strong dielectrics, meet at a point only, and what passes there depends
  on the mesh. Smaller elements do not help, even where `W-FIELD-RESOLUTION` advises them: [change the drawing](contact_without_area_currents.md).
- **`W-QUASISTATIC`** (`frequency`): what this model leaves out matters for a region, for any of the reasons below.
- **`W-POTENTIAL-JUMP`**: two conductors at different potentials, at any instant or phase, meet without a gap. Near the
  corner their charge grows by the same amount at every halving of the elements, so it is a value of the mesh: leave a gap. At
  `admittance_matrix` it names conductors that meet whatever their written potentials: the matrix holds them 1 V apart. Two
  names that share whole edges and give them different potentials are refused.

| `W-QUASISTATIC` when | Error of closed solutions at the threshold |
|---|---|
| in a region with σ > ωε (σ includes ωε″), the shortest side is longer than the skin depth δ | resistance: 0.13 % for a round wire of diameter δ, 0.55 % for a strip of thickness δ |
| the reactance of the solved currents' magnetic field, ωμ0 ∫\|H\|², is over 5 % of the terminals' impedance | that part itself, to first order: a layer between electrodes, fed at one end, agrees with the line's \|γL\|²/3 |
| in a region with σ > ωε, (w/2δ)²(¼ + ln(2L/w)) × its share of the terminals' power is over 5 % (w its shortest side, L the model's longest) | an estimate for a wire whose return is outside the model |
| in any other region, the model's longest side is over 1/20 of the wavelength | input impedance of an open line of that length: 3.4 % |

The current density of the solve has no divergence, so its stream function is the magnetic field H in the plane. It is zero
on the axis of a revolution, else outside one of the insulated sides, the one of the smallest energy. With `admittance_matrix` each of its
columns is judged too, at the highest frequency. A material's `relative_permeability` is read for this warning alone, and the
field solved is the same without it. The shortest side is that of the bounding box, so a thin ring is warned about as if it were
a disc. These thresholds are conventions. **No warning is not a proof** that induction is negligible: the field of leads outside the model is not in it, and
between electrodes that lie wholly inside the body it is underestimated: in fourteen pairs of sheets it was 0.54 to 0.85 of
the right value, and a missing 7 % went unreported. A run in time
has no frequency and gives no such warning: compare its fastest change with the same lengths yourself.

## Validation (2026-12-24)

Registered before the implementation; `tests/simcase/test_em_electroquasistatic2d.py`.

| Check | Bound | Result |
|---|---|---|
| K1: arrays of three documents of each type against a direct galerkin call | same SHA-256 | same |
| K2: Maxwell–Wagner relaxation of two layers, τ/80 steps to 5τ: interface potential; interface charge; delivered charge | 1e-5 | 1.4e-6; 2.3e-6; 1.1e-6 |
| K2: the same on a grid from 1e-13 s to 1e4 s, 20 points a decade: interface potential | 5e-4 | 1.5e-4 |
| K3: capacitive divider at index 0; resistive one after 60 τ, of 10 V | 1e-12; 1e-10 | 2.7e-16; 5.3e-16 |
| K4: impedance, parallel R and C and tan δ of three lossy capacitors at 1e-3, 50 and 1e6 Hz | 1e-12 | met |
| K5: two concentric shells at 0.2, 0.1, 0.05 mm: orders; finest error | ≥ 1.8; 2e-3 | 1.93, 1.91; 2.4e-4 |
| K6: phases 0°, 90°, −45° at a frequency against the same voltages in time: delivered charge; conduction current | 1e-3 | 3.7e-6; 2.4e-7 |
| K7: floating copper: one potential from the first step on; net charge; sum of the terminals' charges | 1e-12 | met |
| K8: without conductivity, against `em.electrostatics2d`: charge and capacitance | 1e-12 | met |
| K9: one shape in nm, um, mm and m, planar and axisymmetric | 1e-9 | met |

- K7, one potential at index 0: 0.56 V apart at 1 V of drive against the bound 1e-12: **registered, not met**. No conduction
  has happened yet at index 0, so this is what the model says, and the registration was wrong to include it. The test checks
  from the first step on (post hoc).

After an independent review (post hoc): two joined copper sheets 0.1 mm thick and 4 mm apart have a missing reactance of 89 %
of the impedance at 10 kHz by the estimate and 83 % by the review's own calculation, two tubes 85 % and 82 %; the charges of
both faces of a board between oil layers agree with the closed form within 1e-4.

**A search for wrong answers without a warning**, on random documents. Its first round, against closed forms, found errors over 5 %
in 87 of 250 voltage steps on two layers (up to 23 % without a warning), in 32 of 100 round sections on coarse meshes, and in 22 of 37
strip electrodes. A review of the first form of the two warnings then found small electrodes, small lossy bodies and matrix
entries that passed. The present rule was judged on new documents, with criteria registered first, against 4 to 8 times finer meshes and
16 times shorter steps:

| New documents | Off by more than 5 % | Passed without a warning | Warned within 1 % |
|---|---|---|---|
| 400 with 2 to 4 layers, five waveforms, 3 to 24 steps | 293 | 0 | 0 of 43 |
| 262 of them with 20 to 119 steps | 147 | 0 | 1 of 71 |
| 114 with a small electrode or lossy body, planar and axisymmetric, at up to four frequencies or in time | 29 | 0 | 1 of 49 |
| 579 more of these, before the last change of the rule | 130 | 1, 17.8 % off | 15 of 228 |

- The one that passed had a loss far below the terminals' power, which the rule took for rounding; it does so no longer. The limits, too,
  were changed between the rounds after their results were seen (post hoc), and each time new documents were judged.
- Warnings within 1 %, at most 5 % of them: **registered, not met** in the 579 documents, 6.6 %. In 9 of the 15 the
  warning names something smaller than 1 % of the largest that is 2.5 to 48 % off; the count leaves such small things out.
- The named mesh and steps leave at most 5 %: **registered, not met**: 3 of 344 element sizes left 5.2 to 6.2 %, and 2 of 335 divisions of
  the steps 5.3 and 5.6 %. Look at the warning again after the change.
- The estimate takes at most as long as the solve: met in 2D; **registered, not met** in 3D, 1.1 times.

**After a second review** of `W-FIELD-RESOLUTION` (post hoc) the loss at the first instant is judged too, sizes of their own are named, and the
named sizes aim at 1.5 % instead of 2 %. The review had found losses at that instant 18.7 and 12.3 % off without a word. New documents, criteria first:

| New documents | Off by more than 5 % because of the mesh | Passed without the warning | Warned within 1 % |
|---|---|---|---|
| 200 with one to four dielectrics, weak conductors, floating copper and hollow electrodes | 14 | 0 | 5 of 122 |
| 30 in 3D | 17 | 0 | 0 of 4 |
| 120 whose shapes, background or controls have sizes of their own | 7 | 0 | 6 of 81 |

- With all the named sizes no document was more than 5 % off (101 followed), and 4 were still warned about. With `mesh.element_size` alone 10 of 34
  with sizes of their own were.
- Warnings within 1 %, at most 5 % of them, with sizes of their own: **registered, not met**, 7.4 %. In 4 of the 6 the warning names a loss below 1 %
  of the largest that is 3 to 4 % off; in the other two the estimate is too large, once 9 % for 0.1 %.

The thresholds of the warnings, 21 refusals before meshing, saving and reading back, and six injected faults (rad/s for Hz, a
flipped phase, a forgotten depth, the conduction current passed off as the total, electrode nodes in the interface charge,
materials in the wrong order) are tested as well. Real materials with field-dependent or
non-ohmic conduction were not compared with measurements.
