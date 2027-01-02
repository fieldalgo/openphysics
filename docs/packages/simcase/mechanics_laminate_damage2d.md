# Experimental: a laminate pulled until it breaks (`mechanics.laminate_damage2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_laminate_damage2d.md)

[Documentation home](../../README.md)

`mechanics.laminate_damage2d` pulls, pushes or shears a flat laminate in its plane by moving one side. The part may have
any outline and holes. The result gives the largest force, the first damage and the path after it. The mechanics is
[`galerkin.laminate_crack_band`](../galerkin/laminate_crack_band.md): every ply softens so that a crack costs its fracture
energy.

> **Experimental. Do not use the largest force for allowables.** Against tests of [90/0/±45]3s IM7/8552 coupons the engine
> with 10 teeth was 5 to 10 % too high with a 2 mm hole, 16 to 29 % with a 6 mm hole and 27 to 28 % with a 10 mm hole.
> **More teeth make it worse: 18 % with 80 teeth and the 2 mm hole, about 20 % in the end.** It has not been compared
> with tests of any other laminate. Every result with damage repeats this beside the force.

```json
{
  "openphysics": "0.3",
  "name": "Half of a cross-ply coupon with a hole, cooled and pulled: the first 60 steps",
  "geometry": {"version": 1, "components": {"coupon": {
    "dimension": "2d", "length_unit": "mm", "depth": null,
    "domain": {"xmin": 0, "xmax": 6, "ymin": -6, "ymax": 6},
    "background": {"material": "laminate"},
    "features": [{"name": "hole", "type": "circle", "cx": 0, "cy": 0, "r": 1, "material": null}]}}},
  "materials": {
    "carbon": {
      "orthotropic": {"youngs_modulus": ["171.42 GPa", "9.08 GPa"], "poisson_ratio": 0.32,
                      "shear_modulus": ["5.29 GPa", "5.29 GPa", "3 GPa"],
                      "linear_expansion_coefficient": ["-5.5 ppm/K", "25.8 ppm/K"]},
      "strength": {"longitudinal_tensile_strength": "2326.2 MPa", "longitudinal_compressive_strength": "1200.1 MPa",
                   "transverse_tensile_strength": "62.3 MPa", "transverse_compressive_strength": "199.8 MPa",
                   "in_plane_shear_strength": "92.3 MPa"},
      "fracture_energy": {"fiber_tension_fracture_energy": "81.5 kJ/m^2",
                          "fiber_compression_fracture_energy": "106.3 kJ/m^2",
                          "matrix_tension_fracture_energy": "277.4 N/m",
                          "matrix_compression_fracture_energy": "1309.2 N/m", "shear_fracture_energy": "787.9 N/m"},
      "source": "IM7/8552, NASA 20070035071; the matrix compression energy is an assumption"},
    "laminate": {"laminate": {"symmetry": "symmetric", "plies": [
      {"material": "carbon", "thickness": "0.131 mm", "rotation": "0 deg"},
      {"material": "carbon", "thickness": "0.131 mm", "rotation": "90 deg"}]}}},
  "physics": {"pull": {"type": "mechanics.laminate_damage2d", "material_axis": [0, 1],
    "failure": {"criterion": "hashin_rotem"}, "tooth_count": 10, "step_limit": 60,
    "symmetry": ["left"], "held": {"bottom": ["x", "y"]},
    "prescribed_displacement": {"top": ["0 mm", "0.01 mm"]}, "temperature_change": "-155 K"}},
  "mesh": {"element_size": "0.5 mm"}
}
```

This is `examples/simcase/laminate_damage_open_hole.json`; it stops after 60 steps to be quick. Without `step_limit` and
with `"load_factor_window": 0.02` it runs to its largest force in 3 minutes. The other example,
`laminate_damage_strip.json`, splits a small strip in 3 s. OpenPhysics ships no strengths or fracture energies: give those of
your material.

```python
from simcase import Document, run
r = run(Document.load("laminate_damage_open_hole.json"))
r.force, r.grip_displacement          # N and m, one value per step
r.summary()["first_damage"]           # force, place, ply, mode, and the grip it touches
r.solved                              # galerkin's CrackBandFailure
```

## Keys

| Key | Meaning |
|---|---|
| `geometry...background.material` | the name of a [laminate](mechanics_laminate.md#keys) in `materials`. A hole is a feature with material `null`; `depth` is `null`, because the plies give the thickness |
| `materials.<m>.fracture_energy` | the five fracture energies of a ply material; all are required |
| `material_axis` | `[x, y]`: the direction of the fibre angle zero |
| `failure.criterion` | `"hashin_rotem"` or `"maximum_stress"`; the others name no mode that one stress drives |
| `tooth_count` | required, at least 10, and at least 28 for a largest force: in how many drops a ply softens. Fewer give [too low a force](#teeth). There is no default because of the cost: the time grows with the count |
| `prescribed_displacement` | `{side: [x, y]}` or `{side: {"y": "0.01 mm"}}`: the **one** side that moves, and by how much at load factor 1. The object leaves a component it does not name free, and the side's rotation too |
| `held` | `{side: ["x"], ["y"] or ["x", "y"]}`: sides that stay. `["x", "y"]` holds the in-plane rotation too; the object `{"x": "0 mm", "y": "0 mm"}` leaves it free, as hinges do |
| `symmetry` | sides along x or y in which the part is mirrored |
| `temperature_change` | uniform, held while the side moves; negative after cooling from the cure. Every ply material then needs its `linear_expansion_coefficient` |
| `oversized_facets` | `"refuse"` (default), or `"lower_strength"`: lower the strengths of triangles above the [size limit](#element-size) |
| `load_factor_window`, `end_load_ratio`, `step_limit` | as in the [engine](../galerkin/laminate_crack_band.md#reading-the-result); defaults 0, 0.5 and 10,000 |

**A side held or moved in x and y is a clamped grip.** It stops the part from getting narrower, so the first damage may be at
its corner. `first_damage.at_grip` says so.

**Plain tension** needs a part that can get narrower: move one side along the pull only, hold the opposite side along it, and
hold or mirror one long side across it, so that nothing slides:

```json
"prescribed_displacement": {"top": {"y": "0.01 mm"}}, "held": {"bottom": ["y"], "left": ["x"]}
```

The example strip then breaks at its strength, 32.65 N; between clamped grips it starts at 31.92 N. `moving_side_free` in the
summary names the free component.

**The force** is the one along the displacement of the moving side. It contains the force of the held temperature, given
alone as `force_of_the_temperature`. With `symmetry` it is that of the modelled part.

Bending is held. Plies of the same material and angle therefore have the same strain and are solved as one; the summary
lists the plies as written and as solved.

Refused before the solve, by code and path: a stack that is not symmetric about its middle, because it would bend; a
`symmetry` side across which the laminate is not its own mirror image, such as a +45° ply without its −45°; more than one
moving side; a part that nothing holds against the moving side; a side that touches the moving one and holds the
component in which it moves; a missing strength or energy; a second material region; tractions, pressures and point forces.

## Element size

A triangle must not store more energy than its crack may dissipate
([why](../galerkin/laminate_crack_band.md#how-small-must-a-triangle-be)). After meshing, a document with a larger one is refused.
The message names the worst triangle, its ply and its mode, and **the largest `mesh.element_size` that fits everywhere**; that
size has been meshed and checked. Put it into the document.

If only distant triangles are too large, refine by `mesh.controls` where the part breaks and set `"oversized_facets"` to
`"lower_strength"`. Damage then starts too early in the large ones.

## Results

`fields.npz` has, per step, the load factor, `displacement` and `force` of the moving side, the external work and the
strain, dissipated and released energy; per triangle and solved ply, `fiber_damage` and `matrix_damage` at the end (0 to 1); and the
list of damage events (step, triangle, ply, mode number). The summary has the first damage, `largest_force`, how the path
ended, `parallel_cracks` and `size_ratio`. If the path ended before the force had passed its largest value, the number is called
`largest_force_so_far`.

| Code | When |
|---|---|
| `W-LAMINATE-DAMAGE-EXPERIMENTAL` | every run with damage: the record against tests |
| `W-ULTIMATE-LOAD-MESH` | every run with damage: repeat it with smaller elements and twice the teeth |
| `W-CRACK-MESH-LINES` | plies cracked along their fibres. The mesh follows no fibre direction, so shear cracks can cost too much |
| `W-CRACKS-SIDE-BY-SIDE` | in some ply more than 1.5 cracks lie side by side: how many, and that ply's share of the dissipated energy. [What it means](#damage-wider-than-one-crack) |
| `W-STRENGTH-LOWERED` | `lower_strength` changed strengths: the share of the triangles and the lowest strengths |
| `W-ULTIMATE-NOT-REACHED` | the path ended before the largest force was passed, and why |
| `W-TOOTH-COUNT` | fewer than 28 teeth: how much too low the largest force of a coupon was |
| `W-WINDOW-ENERGY` | a window above 0: `dissipated_energy` may count many cracks |
| `I-FIRST-DAMAGE-AT-HOLE` | the first damage is at the edge of a hole and depends on the triangle there: the edge length and, for a circle, its ratio to the radius |
| `W-EDGE-STRESS` | the first damage comes more than 6 % earlier at a hole, a notch or a grip than the value says, and at about which force. [How it is found](#the-first-damage-beside-an-edge) |
| `W-LAMINATE-ENGINE` | every warning of the engine, in its own words |

`simcase run --strict` stops with exit code 3 on each of these warnings; the results are written. To accept one, give its code and
your reason: `"accept": {"W-CRACK-MESH-LINES": "one fibre angle, lines drawn along it"}` in the physics entry.

### The first damage beside an edge

A triangle is damaged when the stress of the whole triangle reaches the strength. Beside a hole, a notch or the end of a grip the stress falls off within the triangle, so the first damage comes out at **too high** a force: 247 N
in `laminate_damage_open_hole`, 180 N with elements of a third of the size. `W-EDGE-STRESS` names the force at which the vertices reach the strength, here 176 N, from the stresses of the path's first step. Nothing is solved
again, and the path is what it was.

- **How well it does**, on 90 random coupons not used to choose the rule (plain, one or two holes, a slot; full grips, sides that may turn, shear; with and without cooling), against elements of a quarter of the size: the first
  damage was half the time more than 24 % too high, at worst 2.2 times. Of the 69 more than 10 % too high 68 were told, and none of the 10 within 3 %.
- **Registered, not met:** away from corners the force named is within 10 % of that of the fine mesh for 80 % of those told. It was 36 of 50: 12 were more than 10 % too high still, on coarse meshes, and 2 too low.
- **At a corner** of a slot or the end of a grip the stress often has no limit. The message says so; take no strength from there.
- It says nothing of `largest_force`.

### Damage wider than one crack

`parallel_cracks` in the summary counts, for each solved ply, how many cracks lie side by side in touching damaged triangles:
the crack length that the lost teeth stand for, over the length of the damaged zone along the crack. One crack through one row
of triangles gives 1, damage that has only begun gives less.

A split that slips along the fibres is a straight line. On a mesh that does not follow the fibres its row of triangles is a
zigzag, and slipping along it stretches the fibres, which a matrix crack does not soften. The load then passes to the next
row, which cracks too. Each row costs the full fracture energy, so **the part can hold too long and the force be too high**. A
larger difference in strength does not help, and neither did a smaller element size.

How much this matters depends on the part. At a 6 mm hole it is [not the main cause](../galerkin/laminate_crack_band.md#open-holes-against-tests)
of the excess strength: with less of it in the ±45° plies the coupon was no weaker.

Many cracks side by side can also be real, as in a 90° ply before it breaks. The count cannot tell the two apart.

**With one fibre angle in the laminate, draw lines along the fibres.** The mesh has no key for fibre directions, but its lines
follow every `segment` of the geometry. Draw parallel segments from side to side, closer together than `mesh.element_size`: at
0.8 of it no other node lay between them, at an equal distance some did. For fibres along x and an `element_size` of 0.5 mm:

```json
"features": [
  {"name": "fibre1", "type": "segment", "points": [[0, 0.4], [12, 0.4]]},
  {"name": "fibre2", "type": "segment", "points": [[0, 0.8], [12, 0.8]]}
]
```

and so on up to the other side. What this gave with 0.5 mm elements (post hoc):

| Strip of one ply | Without lines | Lines 0.4 mm apart |
|---|---|---|
| pure shear along the fibres, weak row: D over G times the straight crack's area | 11.8 to 12.0 | **1.000** (1.95 with lines 0.5 mm apart) |
| pulled at 30° to the fibres: cracks side by side; strength | 0.98; 83.0 MPa | 0.96; 83.5 MPa |
| pulled at 15° to the fibres: cracks side by side; strength | 2.9; 316 MPa | **2.9**; 293 MPa |

- It is for unidirectional strips; those tried were sheared or pulled at 15°, 30° and 90°. It is not a guarantee: at 15° the
  damage stayed wider than one crack. Look at `parallel_cracks` after the run.
- It does not cover a laminate with several fibre angles, such as a cross-ply or [0/±45/90]: one mesh can follow one of them.

## Validation

The criteria were registered before the first run; "registered, not met" marks one that was measured and is reported, not
asserted. Tests: `tests/simcase/test_mechanics_laminate_damage2d.py`.

| | Check | Criterion | Measured |
|---|---|---|---|
| D1 | both examples against engine calls written out in the test | equal, bit for bit | equal |
| D2 | the engine's size limit against the size at which it starts to refuse | 1e-11 on both sides | met |
| D3 | force of a uniformly strained sheet, [0] with ν₁₂ = 0 and [30/−30]s, with and without cooling, against Σ t Q̄ (ε − α ΔT) | 1e-9 | met |
| D4 | the strip in m and Pa against mm, MPa and kJ/m² | 1e-9, the same events | met |
| D5 | plies solved as one against each on its own | 1e-9, the same events | met |
| D6 | refusals | 39 cases, code and path | met |
| D7 | the `element_size` that a refusal names, put into the document | accepted, three outlines | met |
| D8 | every warning, and one of a class the document does not know, in the summary, the log and the printed text | present | met |
| D9 | half a coupon by `symmetry` against the whole one: force at the first damage, five meshes | 2 % | **registered, not met: −7 to +6 %** |
| D9 | half a coupon by `symmetry` against the whole one: largest force | 5 % | **registered, not met: 8.7 %** (2 × 2346 N against 5100 N) |
| D10 | saved, repeated, and repeated in a new process | equal but for the times | equal |
| D11 | strip with a weak row, D over G times the straight crack's area, 0.5 and 0.25 mm: matrix tension | reported | 1.100, 1.061 |
| D11 | the same, fibre tension | reported | 1.010, 1.006 |
| D11 | the same, pure shear along the fibres | reported | **11.8, 11.8** |
| D12 | coupon with a 2 mm hole as a document, 0.4 mm at the hole, against its test, 555.7 MPa | 15 % | met with the registered 10 teeth: 592.4 MPa, +6.6 %. **Not met when converged (post hoc): 645 MPa, +16.0 %, with 40 teeth; 656 MPa, +18.1 %, with 80** |
| D12 | the same, 6 mm hole, 438.7 MPa | 15 % | **registered, not met: 510.1 MPa, +16.3 %**, as predicted, with 10 teeth; 525.3 MPa, +19.7 %, with 20 (post hoc) |
| D12 | the same, 10 mm hole, 373.7 MPa | 15 % | **registered, not met: 475.5 MPa, +27.2 %**, as predicted, with 10 teeth; 494.1 MPa, +32.2 %, with 20 (post hoc) |
| D13 | the strip free to narrow: first and largest force against Y_t w t | 1e-9 | met: 3e-14 |
| D14 | [0/90]s and [0/45/−45/90]s in plain tension, with and without cooling by 155 K: force and displacement at the first damage against laminate theory written out in the test | 1e-9 | met |
| D15, D16 | the list form against the version before; the object against an engine call written out | equal, bit for bit | equal |
| D17 | a part that can still slide | refused, the motion named | met |
| D18 | a strip sheared between two sides that may turn, ν₁₂ = 0 and 0.32, 0.5 and 0.25 mm: first damage against S/(G₁₂ γ), force against S w t | 1e-9 | met: 5e-13 |
| D19 | the same between clamped grips | reported; below 0.95 of it | 0.91 and 0.92 |
| W4 | `parallel_cracks` of the two coupons: ±45° plies, 90° plies, fibre cracks in the 0° plies | reported | 2 mm: 8, 44, 2.2; 6 mm: 17, 73, 1.7 |
| W1 | `parallel_cracks` against D over G times the straight crack's area, the six strips of D11 | 20 % | met: −8 and −5 % in tension on the matrix, +1 % on the fibres, −16 and −18 % in shear |
| W2 | `W-CRACKS-SIDE-BY-SIDE` for the loaded family of the six strips | in shear only | met |
| W3 | `parallel_cracks` of made-up rows: one, two apart, two touching, one half broken | 1, 1, 2, 0.5 within 1e-12 | met |

### Teeth

The largest force of the 2 mm coupon of D12, run post hoc with more teeth (`load_factor_window` 0.02):

| Teeth | 2 | 3 | 4 | 5 | 7 | 10 | 14 | 20 | 28 | 40 | 80 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| against 80 teeth | −42 % | −37 % | −21 % | −15 % | −8.3 % | −9.7 % | −8.6 % | −5.5 % | −4.0 % | −1.8 % | 0 |
| strength, MPa (test 555.7) | 380 | 413 | 517 | 558 | 602 | 592 | 600 | 620 | 630 | 645 | 656 |

- The rule was fixed before the runs: the limit is the smallest count from which all larger ones are within 5 % of the largest one
  run. It gives **28**. Fewer than 10 are refused, fewer than 28 warn `W-TOOTH-COUNT`.
- 80 teeth are not the end. From 20 on the error falls about as one over the count (80 teeth had been predicted within 0.1 %),
  which puts the end at about 668 MPa, **+20 % against the test**. Run two counts from 20 up, n and 2n: F(2n) + (F(2n) − F(n)) is the estimate.
- **Few teeth give too low a force here, which brings it closer to the test. That is an error of the method hiding another one, not
  a better result.**
- The 6 mm coupon carries 3.0 % more with 20 teeth than with 10 (2 mm: 4.7 %). With 20 teeth it keeps 0.85 of the 2 mm strength, where
  the tests keep 0.79. The 10 mm coupon carries 3.9 % more, 494.1 MPa, **+32 % against
  the test**, and keeps 0.80 of the 2 mm strength where the tests keep 0.67: the size effect stays too weak.
- It depends on the case. The example with a hole, a cross-ply, run to its load drop, has no trend: 2346, 2281 and 2240 N with 10, 20
  and 40 teeth, so 10 teeth are 4.7 % too high there.
- The window is not the reason. With 0.005 instead of 0.02 the force changed by +0.1, +0.8 and −0.7 % at 10, 20 and 40 teeth, and
  with 0.001 by +1.3 % at 10.

W1 to W3 were registered after D11 was known, before `parallel_cracks` was first computed. In shear a row 20 % and 50 % weaker
still gave 12.0 and 9.7, and 7.0 with E₁ = E₂ instead of 19 times it, so the fibres' stiffness is a large part of the cause.
At 0.25 mm the strip in shear broke beside a grip and not in the weak row, for the reason given under [Limits](#limits).

The misses of D12 are the engine's, and their [cause is not established](../galerkin/laminate_crack_band.md#open-holes-against-tests).

The misses of D9 come from the mesh, not from the symmetry: stiffness and thermal force agree within 2e-4 on the same meshes.
The first damage is that of whichever triangle lies at the edge of the hole.

## Limits

- **The largest force is too high for larger holes, and it changes by several per cent from one mesh to another** (D9). Run more
  than one mesh.
- No bending, no delamination, small displacements. A closed crack stays soft.
- The mesh does not follow the fibres, and no key makes it: [a split can cost about 12 times its energy](#damage-wider-than-one-crack).
- **A clamped grip that moves sideways starts damage about 8 % too early** in the triangles beside it, at every mesh size tried
  (0.5, 0.25, 0.125 mm), because `[x, y]` also holds the elements' in-plane rotation. The force before damage was 1.4 %, 0.7 % and
  0.3 % too high. `at_grip` of the first damage says when it began there. Shear a part between sides that may turn:
  `"prescribed_displacement": {"top": {"x": "0.01 mm", "y": "0 mm"}}` and `"held": {"bottom": {"x": "0 mm", "y": "0 mm"}}` (D18).
- One laminate and one moving side. No edge traction: the grips load the part.
- At most 60,000 triangles. Every drop is a step: a coupon of 1,000 triangles took 3 minutes, one of 2,100 took 6 minutes. The
  10 mm coupon with 11,600 took 4 hours beside other runs, and 5.9 hours with 20 teeth.
- No Studio page and no plot. The engine's [limits](../galerkin/laminate_crack_band.md#limits) apply.
