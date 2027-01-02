# Laminates: named stacks, strengths and failure

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_laminate.md)

[Documentation home](../../README.md)

[Plate and shell documents](mechanics_shell.md) (`mechanics.plate2d`, `mechanics.shell3d`) take a laminate by name,
the strengths of its plies and a failure criterion. The result then says, for every triangle, by what factor the loads
could grow before a ply reaches the criterion, and which ply, height and mode that is. On a shell, a study follows the
load past the first failed ply by discounting the stiffness of failed plies. The mechanics is
[`galerkin.laminate_failure`](../galerkin/laminate_failure.md).

```json
{
  "openphysics": "0.3",
  "name": "Clamped [0/90] sheet under pressure: first ply to collapse",
  "geometry": {"length_unit": "mm", "depth": null, "domain": {"xmin": 0, "xmax": 50, "ymin": 0, "ymax": 50}},
  "materials": {
    "graphite_epoxy": {
      "orthotropic": {"youngs_modulus": ["181 GPa", "10.3 GPa"], "poisson_ratio": 0.28,
                      "shear_modulus": ["7.17 GPa", "7.17 GPa", "3 GPa"]},
      "strength": {"longitudinal_tensile_strength": "1500 MPa", "longitudinal_compressive_strength": "1500 MPa",
                   "transverse_tensile_strength": "40 MPa", "transverse_compressive_strength": "246 MPa",
                   "in_plane_shear_strength": "68 MPa"}},
    "sheet": {"laminate": {"symmetry": "symmetric", "plies": [
      {"material": "graphite_epoxy", "thickness": "0.5 mm", "rotation": "0 deg"},
      {"material": "graphite_epoxy", "thickness": "0.5 mm", "rotation": "90 deg"}]}}},
  "mesh": {"subdivision_count": [8, 8]},
  "physics": {"sheet": {"type": "mechanics.shell3d", "surface": {"type": "plane"},
    "laminate": "sheet", "material_axis": [1, 0, 0], "failure": {"criterion": "maximum_stress"},
    "gauge_pressure": "1 MPa",
    "held": {"left": ["clamped"], "right": ["clamped"], "bottom": ["clamped"], "top": ["clamped"]}}},
  "study": {"type": "ply_discount", "matrix_stiffness_retention": 0.3, "fiber_stiffness_retention": 0.001,
            "load_factor_window": 0.02}
}
```

This is `examples/simcase/shell_ply_discount_panel.json` (without its expansion coefficients, which change nothing
here). The other two examples run without a study: `plate_laminate_reserve.json`, a [0/45/−45/90]s plate cooled by
100 K and then loaded, and `shell_laminate_cylinder.json`, a pressurised [0/90]s cylinder panel. The strengths in the
examples are illustrative. OpenPhysics ships no strengths: give those measured for your material. **A reserve factor at a clamped edge comes out too high**,
because it is read at the middle of the triangles: 1.757 in the plate example, 1.631 and 1.570 on 2 and 4 times the cells, about 1.51 at size 0; 10.77 in the
cylinder example, 9.59 on 2.5 times the cells. Solve on two meshes and continue the line to size 0. [`W-EDGE-STRESS`](mechanics_shell.md#the-stress-at-a-side-or-a-corner) says it and
estimates the factor at the edge: 1.51 and 9.02 in these two.

```python
from simcase import Document, run
r = run(Document.load("shell_ply_discount_panel.json"))
r.arrays()["mechanical_reserve_factor"]       # per triangle, at the document's loads
r.summary()["failure"]["lowest"]              # factor, triangle, position, ply, material, angle, height, mode
r.summary()["failure"]["ply_discount"]        # first_ply_load_factor, ultimate_load_factor, end, steps
r.failure.points, r.failure.path              # galerkin's PlyFailure and ProgressiveShellFailure
```

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.laminate.plies` | `[{"material": m, "thickness": t, "rotation": θ}]`, bottom to top; θ (absent 0) needs a unit such as `"45 deg"`; a bare number is refused |
| `materials.<m>.laminate.symmetry` | `"none"` (default): the plies are the whole stack; `"symmetric"`: the plies are the bottom half and are mirrored; `"symmetric_middle_ply"`: mirrored about the last ply, which is not repeated |
| `physics.<p>.laminate` | the name of such a material. `layers`, the same list written in place, still works; give one of the two |
| `materials.<m>.strength` | the strengths of a ply material: the five in the example above, always positive. `transverse_shear_strength` is needed by `hashin`, `shear_inclination_tension` and `shear_inclination_compression` by `puck`; `tsai_wu_interaction` is optional (absent −1/2) |
| `physics.<p>.failure.criterion` | `"maximum_stress"`, `"tsai_hill"`, `"tsai_wu"`, `"hashin"` or `"puck"` |
| `study` | `{"type": "single"}` (default) or, on a shell, `{"type": "ply_discount", ...}` |
| `study.matrix_stiffness_retention`, `study.fiber_stiffness_retention` | the fraction of its stiffness that a ply keeps after a matrix or a fibre failure, in (0, 1]; no default, because no value fits every material |
| `study.discount` | `"mode"` (default): by the kind of failure; `"ply"`: any failure discounts the whole ply by `fiber_stiffness_retention` |
| `study.load_factor_window` | in [0, 1), default 0: failures within this fraction above the present load are taken in one step |
| `study.step_limit` | the largest number of steps, default 1000 |

`simcase explain` lists every ply, strength and retention in SI units.

Refused before any solve, each by name and path: a laminate that is not in `materials`, or a ply material used as one;
`laminate` together with `layers`; a ply made of a laminate; a laminate with other properties of its own; strengths
that no ply uses; a missing strength, with the criterion that needs it; one Puck inclination without the other;
`failure` without a laminate; `ply_discount` on a plate, without `failure`, without a retention or without a load. A
plate's sheet can run the study as a `mechanics.shell3d` whose surface is `{"type": "plane"}`.

On a cylinder or sphere that closes on itself, `bottom` and `top` are the same edge. Holding both with different
components is refused, naming both. At a corner, two sides simply add their held components.

## Results

With `failure`, the result has these arrays per triangle beside those of the [plate or shell](mechanics_shell.md#results):

| Array | Meaning |
|---|---|
| `mechanical_reserve_factor` | the factor on the pressure, traction, point forces and values of held sides at which the first ply reaches the criterion. The temperatures and the reactions to them are held. Infinite where no load factor reaches it, as everywhere with temperatures alone; the summary gives `null` for it |
| `failure_index` | the criterion's value at the document's loads, at the governing point; 1 is failure |
| `governing_ply`, `governing_height` | the ply, counted from 0 at the bottom of the full stack, and 0 bottom, 1 middle, 2 top of it |
| `failure_mode` | a number; `summary()["failure"]["failure_mode_numbers"]` names them |
| `matrix_failed`, `fiber_failed` | (triangles, plies), 1 where failed at the end of the path; the study only |

Stresses are those at each triangle's centroid. With a temperature, the loads and the temperature are solved apart:
supports that restrain expansion react to it, and those reactions must not grow with the loads
([why](../galerkin/laminate_failure.md#reserve-factor-with-restrained-thermal-expansion)). `summary()["failure"]` gives the lowest factor with its place (among equal
factors, as with temperatures alone, the place with the highest index) and, for
the study, the path: the first-ply load factor, every step and how the path ended. If it ended at the step limit, the
last load is called `last_load_factor`, not `ultimate_load_factor`: it is not a failure load.

Every warning of the engine becomes a diagnostic in the summary, the saved files and the printed text:

| Code | When |
|---|---|
| `W-ULTIMATE-LOAD-MESH` | every `ply_discount` run in which a ply fails: the ultimate load depends on the mesh |
| `W-DEFLECTION-LARGE` | the displacement at the last load factor exceeds the laminate's thickness; [`mechanics.shell_large_displacement3d`](shell_large_displacement3d.md) follows it, without ply failure |
| `W-STRENGTH-LOW` | a strength is so low that its unit is probably wrong |
| `W-LAMINATE-ENGINE` | any other engine warning, in its own words, such as a strength above the ply's modulus |

`simcase run --strict` stops with exit code 3 on each of them; the results are written. To accept one, give its code and your
reason under `accept` in the physics entry: `"accept": {"W-ULTIMATE-LOAD-MESH": "three meshes compared"}`.

**The ultimate load is not a converged number.** Discounting has no length scale, so failure gathers in one row of
triangles and the load falls as the mesh is refined. For the example above:

| Cells | First-ply load factor | Ultimate load factor |
|---|---|---|
| 4 × 4 | 2.736 | 8.781 |
| 8 × 8 (as shipped) | 1.644 | 5.934 |
| 16 × 16 | 1.387 | 4.929 |

On a similar plate the engine's ultimate load still fell by 9 % between 16 and 32 cells per side
([measured](../galerkin/laminate_failure.md#a-whole-shell)). Use the study to compare designs on equal meshes and to
see how failure spreads, not to predict a strength. The first-ply factor also falls here, because the bending stress
is largest at the clamped edge and is read at centroids, which approach the edge as the triangles shrink.

## Soft cores: the shear stiffness of the layers

Without a `shear_correction_factor` a document of layers takes its shear stiffness from the
[equilibrium of the layers](../galerkin/laminated_plate.md#shear-stiffness-from-the-equilibrium-of-the-plies): static, frequencies, buckling, large displacements and ply discount. **This default
changed after version 0.0.2, and answers of layered documents with it.** It was 5/6 of the layers' summed stiffness. In a sandwich the stiff skins make up that sum and the soft core takes the
shear, so a panel of 1 m × 1 m with 1 mm of aluminium on each side of 30 mm of foam (70 MPa), simply supported under 1 kPa, sagged by 0.109 mm in place of 0.192 mm. One material through the
thickness keeps 5/6 and its answers to the bit. For the earlier answer write `"shear_correction_factor": 0.8333333333333334`.

| Shipped example | 5/6, as before | Now |
|---|---|---|
| `plate_angle_ply_clamped`, deflection | 6.991 µm | 6.941 µm (−0.7 %) |
| `plate_laminate_reserve`, deflection; reserve factor | 407.2 µm; 1.7586 | 408.2 µm (+0.3 %); 1.7573 (−0.1 %) |
| `shell_cross_ply_panel`, deflection | 11.476 µm | 11.475 µm (−0.01 %) |
| `shell_laminate_cylinder`, deflection; reserve factor | 35.629 µm; 10.744 | 35.630 µm (+0.003 %); 10.765 (+0.2 %) |
| `shell_ply_discount_panel`, deflection at 1 MPa; first ply; ultimate | 224.3 µm; 1.689; 5.859 | 234.8 µm (+4.7 %); 1.644 (−2.6 %); 5.934 (+1.3 %) |
| `plate_shear_buckling`, load factor | 11.092 | 11.078 (−0.1 %) |
| `shell_modes_panel`, first frequency | 1164.49 Hz | 1164.46 Hz (−0.003 %) |

- **How good it is**, on 1200 random stacks not used before (sandwiches with cores down to 1e-5 of the skins, unsymmetric stacks, cross-ply and angle-ply carbon, honeycomb), simply
  supported, up to 0.2 of the span thick, against 3D elasticity: half of the deflections were within 0.2 % and nine in ten within 4 %. With 5/6 half were within 0.9 %, and one in ten was below a seventh of the true one.
  On 60 sandwich and cross-ply plates with clamped, supported and free sides none answered worse than with 5/6, once the mesh was fine enough.
- **Registered, not met: no document answered worse than with 5/6.** 25 of the 1200 are. 19 are thick plates, 0.09 to 0.19 of the span and mostly angle-ply, whose value is up to 4.9 % off where
  5/6 was within 1.7 %. In the other 6 the core is so soft that plate theory fails with either: the deflection comes out 1.35 to 49 times too large where 5/6 gave 0.02 to 0.82 of it.
  `W-LAYER-SHEAR` sends all 6 to a 3D document, and all 93 of the soft cored ones whose deflection is more than 10 % off.
- **With other supports than simple ones the warning can stay silent.** In an independent review with clamped, supported and free sides mixed, it did not tell 4 of 22 plates and 1 of 5 shells whose
  deflection was more than 10 % off (the shell by 30 %), and 2 of 19 buckling loads that were 10 % and 18 % too high. For a soft core with such supports compare with a 3D document.

`W-LAYER-SHEAR` is raised after the solve of a static, frequency or buckling document. The answer does not change.

- **"Plate theory is off by ..., solve it as a body":** the core is so soft that the skins bend each on their own. No factor
  mends that. Solve it with [`mechanics.elasticity3d`](mechanics_elasticity3d.md), `mechanics.modes3d` or `mechanics.buckling3d`.
- **"Plate theory gives too low a load":** the core shears so easily that the theory's buckling load comes down to the shear
  stiffness, in waves ever shorter, where a real plate keeps longer ones and carries more, by a little or by tens of percent. It is told when the
  in-plane force reaches 95 % of the shear stiffness. The error is on the safe side.
  The loads crowd together there, and finding the lowest can take more than a minute from about 28 cells per side.
- **How well that does:** on 120 soft cored plates with free, clamped and supported sides, against 3D elasticity (the sample of an independent review, 60 of
  them new to the rule), all 51 whose load was more than 10 % too low were told.
- **Registered, not met:** at most 5 % of the plates whose load is at most 2.5 % too low were to be told so. It was 4 of 54, 7.4 %: their load
  is at the shear stiffness too, and there the plates that lose little cannot be told from those that lose much.
- **"With the shear_correction_factor ... of the document":** a factor is kept as given, 5/6 too. Where it may matter the document is solved once more without it, and a largest deflection, a
  frequency or a load factor that differs by more than 5 % is told. Leave the factor out, or keep it if it was measured for these layers.
  A frequency document whose lowest modes all move in the plane is not solved again, so there a wrong factor stays unsaid.
- **Not checked:** large displacements and the damage path of [`mechanics.laminate_damage2d`](mechanics_laminate_damage2d.md); in a ply-discount study only the undamaged shell is.
- **When plies fail** in a ply-discount study the shear stiffness is that of the intact layers' equilibrium, each ply lowering it by the shear energy it held
  ([why](../galerkin/laminate_failure.md#the-shear-stiffness-of-damaged-layers)).

## Skins that wrinkle

Thin stiff skins on a soft core can buckle on their own, in waves of a few to some tens of skin thicknesses. Plate theory has no such
wave: its buckling load can be far above what the panel carries, and its static answer says nothing. `W-FACE-WRINKLING` is raised

- by a **buckling** document when the skins buckle below 95 % of plate theory's load, with the load factor at which they do;
- by a **static** plate or shell when its load is above 55 % of the one at which the most compressed skins buckle. Real skins are not
  quite flat, and design rules take about that part of the theoretical stress (0.5 for 0.91 in Hoff and Mautner's formula).

The load is that of a short wave in the whole stack, by 3D elasticity through the thickness, under the stresses of the plate's answer
(in-plane force, bending and temperature), over all wave lengths and directions. For a thin skin on a deep core of one material each it is a
stress of 0.855 (E_f E_c G_c)^(1/3) in the skin. Solve the panel with `mechanics.buckling3d` to be sure, with cells that resolve the wave length in the message; a
piece of it a few waves long is enough, since the whole panel can take millions of them.

- **What the document does not give:** the modulus across an orthotropic ply. 2 (1 + ν₁₂) times the smaller of G₁₃ and G₂₃ is taken, and
  the message names it. Where the true modulus is larger, as in most honeycomb, the load named is too low and the warning comes early; where
  it is smaller, the load is too high and a warning can be missed.
- **How well it does**, on 460 random plates in compression, simply supported, against 3D elasticity: 121 of the 122 whose load is more than 10 % below
  plate theory's were told, and none of 60 solid laminates. The one missed was 10.4 % below. The load named was within 1 % for isotropic layers and 0.66 to 1.11 of the true
  one for carbon skins on honeycomb, whose modulus across was between 2 and 6 G₂₃.
- **Registered, not met:** at most 5 % of the plates that agree with plate theory within 2.5 % were to be told. It was 1 of 96 with
  isotropic layers and 11 of 104 on honeycomb, because of the modulus assumed. The check was to add at most 1 s
  or half of the run in 95 % of the documents: 111 and 117 of 120 in two measurements, the longest 1.6 s.
- **Read at the centres of the triangles.** The peak at a clamped side is lower there on a coarse mesh: 17 % on 12 × 12 cells and 2 % on 48 × 48,
  against 72 × 72.
- **Not checked:** natural frequencies, damage and ply discount after the first load, and any stack of one material.

## Validation

Criteria were registered before the first run (2026-12-23) and are unchanged. Tests:
`tests/simcase/test_mechanics_laminate.py` (57 tests, about 45 s at one thread); all pass with the Haswell and
SkylakeX OpenBLAS kernels.

| | Check | Criterion | Measured |
|---|---|---|---|
| D1 | the three examples against engine calls written out in the test | arrays and path equal, bit for bit | equal |
| D2 | each symmetry shorthand against its full stack | equal | equal |
| D3 | documents without the new keys | nothing added | met |
| D4 | the same document in m, Pa, rad and in mm, MPa, deg | factors within 1e-10; same plies, modes, steps | met |
| D5 | published first-ply loads (below) | 0.5 % | within 0.04 % |
| D5 | the same case's Ex, Ey, Gxy, νxy | one unit of the fourth printed digit | **registered, not met**: Ex 4.156 against 4.157 Msi, νxy 0.4985 against 0.4989 |
| D6 | hoop stress far from the ends of a pressurised closed cylinder, reserve factor against N = pR | 1 %, falling with refinement | 0.076 %, then 0.038 % |
| D7 | the refusals above | code and path | met |
| D8 | the warnings | in the summary, the files and the text | met |
| D9 | `explain`; arrays after saving | SI values; equal | met |
| post hoc | two ply materials of different strengths (added after an injected mix-up of strengths went uncaught) | arrays equal the engine's | equal |
| post hoc | the example's sheet heated by 60 K: reserve factor against the study's first-ply load factor (added after the review of the engine: one solve also scales the reactions to the temperature) | 1e-9 | met; the plate example's lowest factor changed from 1.640 to 1.759 |

D5 is A. K. Kaw, *Mechanics of Composite Materials* (2nd ed., 2006), answers to problem 5.15: glass/epoxy, three plies
of 0.005 in, loads in lb/in. The source does not name its failure theory. It was therefore chosen on one number, the
first in the table, as the nearest of the three theories that need only the printed strengths, and then judged on the
other seven:

| Laminate, direction | Printed | Tsai–Wu (chosen) | Maximum stress | Tsai–Hill |
|---|---|---|---|---|
| [0/90̄]s, x (used to choose) | 235.2 | 235.22 | 237.51 | 237.39 |
| [0/90̄]s, y | 151.1 | 151.07 | 151.54 | 151.52 |
| [0/90̄]s, ±xy | 156.6 | 156.64 | 156.64 | 156.64 |
| [45/−45̄]s, x and y | 198.3 | 198.37 | 277.01 | 207.29 |
| [45/−45̄]s, +xy | 235.1 | 235.11 | 336.90 | 291.21 |
| [45/−45̄]s, −xy | 148.9 | 148.93 | 167.28 | 164.03 |

The two elastic misses vanish when the moduli are entered as rounded in the book (5.60, 1.20 and 0.60 Msi). This was
found after judging, so the entry in the table stands.

## Limitations

- Small displacements: a bent sheet that starts to stretch becomes stiffer, and that is left out.
  `W-DEFLECTION-LARGE` says when it matters.
- The ultimate load depends on the mesh (above). There is no delamination and no transverse-shear failure.
- `ply_discount` is for `mechanics.shell3d`, with one stack for the whole shell. Temperatures stay at full value while
  the loads grow.
- Studio does not show named laminates or failure yet: its Plates and shells page refuses such a document by name and
  leaves the file as it is.
- The engine's [limits](../galerkin/laminate_failure.md#limits) apply.
