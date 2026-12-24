# Is the mesh fine enough? Heat and elasticity documents (`results.mesh_check`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mesh_check.md)

[Documentation home](../../README.md)

`"results": {"mesh_check": true}` solves the document a second time on another mesh and reports how much the temperature or the
displacement **changed**, and whether a finer mesh would settle the largest stress and heat flux. It is off by default. Three
document types take it, as rectangles (`mesh.subdivision_count`) and as [region documents](thermal_regions2d.md) (`mesh.element_size`):
`thermal.steady2d`, `mechanics.elasticity2d` and `mechanics.thermoelastic2d`. [3D documents](#3d-documents) have a section of their own. Plates and shells have
[their own page](mechanics_shell.md#is-the-mesh-fine-enough).

```json
"results": {"mesh_check": true}
```

> between 16 x 16 and 32 x 32 cells the displacement changed by 5.9 % of its largest value after the closest rigid motion is taken
> out, and by 2.04 % with it left in (the 5 % limit is for the largest change): the 16 x 16 grid is not shown to be right, and the
> change is mostly its own error; next, try mesh.subdivision_count [32, 32] (its solve took under 1 s here); the largest von Mises
> stress, 7.73 MPa, is at the end of the support (0 m, 0 m), where the exact stress has no upper limit. It rose by 14.9 % on the
> finer mesh and will rise on every finer one. Do not refine the mesh for this number and do not quote it. Read the stress at a
> stated distance from it

- **The second grid of a rectangle** has twice the cells each way, up to 200,000 triangles, so the change is mostly the error of your own grid. A
  larger document is compared with half its cells instead, and the change is then mostly the half grid's error. That needs even
  counts, at least 2 cells left along a side and an [edge crack](mechanics2d.md) that lies on the half grid. When neither is possible the document is
  refused at `results.mesh_check`.
- **The second mesh of a region document** is its own mesh with every triangle split in four. A new node on a circle or an arc goes
  onto it; every other boundary stays as meshed. Meshing again with half the size would not do: a small circle keeps its
  [least number of sides](thermal_regions2d.md#mesh-and-solve), so the triangles at its peak stay, and the peak looks settled when it is not. Above
  `mesh.element_count_limit`, or a caller's own mesh limits, the mesh is not checked: the document keeps its result and `W-MESH-CHANGE` says why.
- **The results do not change.** They are those of the document's own mesh, to the bit.
- **Temperature**: the largest change at the vertices both grids share, over the temperature range of the problem: from the lowest to
  the highest of the solution, the prescribed temperatures and the ambient temperatures that exchange heat. Kelvin values are never
  the scale.
- **Displacement**: the largest change over the largest displacement, once after the closest rigid motion is taken out and once with
  it left in. The limit is for the larger of the two.

| `verdict` | When | What it means |
|---|---|---|
| `speaks_for_temperature`, `speaks_for_displacement`, `speaks_for_temperature_and_displacement` | every change is at most 5 % | it speaks for these fields on the document's grid, and for nothing else |
| `not_shown` | a change above 5 %, up to 15 % | the grid is *not shown to be right*, with `W-MESH-CHANGE` |
| `too_coarse` | a change above 15 % | the same warning; the grids are too coarse to judge: refine and check again |
| `rounding` | the field is rounding beside the loads or the temperatures | nothing to compare, for example one temperature everywhere; no warning |

- **The verdict is for the fields only.** The largest stress and heat flux have [their own rule](#the-largest-stress-and-heat-flux). A
  settled displacement says nothing about them.
- **Reported, not judged** (`not_judged`): the change of the held sides' summed heat rate and reaction force, and of J, K_I and K_II on
  each annulus of an edge crack. With one held side the sum is fixed by the loads and says nothing about the mesh; a note says so.
- **The change is not the error.** For a solution that settles slowly it is smaller: beside a fixed face that meets an insulated one at
  270°, the change was 4.1 % and the error 10.8 %.
- **Cost:** with twice the cells the run takes 5 to 7 times as long and up to 3.6 times the memory (50,000 triangles: 0.9 → 4.5 s for heat, 2.6 → 18 s
  and 0.4 → 1.3 GB for elasticity). With half the cells it adds about a quarter. A region run, meshing included, takes 2.6 to 3.8 times
  as long (22,886 triangles: 1.4 → 3.6 s for heat, 1.7 → 6.5 s for elasticity; 98,434 triangles: 6.5 → 17 s and 9.7 → 32 s, up to
  2.3 GB). Finding the listed points takes milliseconds: 0.9 % of the run of the largest shipped region example.
- **Not taken**, and refused by name: axisymmetric components, `enclosure_radiation`, every other document type, and Studio's heat pages.

## The largest stress and heat flux

At a sharp corner, at the end of a support, or where materials meet, the exact stress or heat flux can have **no upper limit**. Every
finer mesh then gives a larger number, and none of them is right. Beside such a point a field goes as r^L with L below 1, and its
stress or flux as r^(L−1). At a small round hole the peak also grows from mesh to mesh, but it does settle. **The place tells the two
apart, not the growth**, so the check first lists the points of the document without an upper limit and then looks where the peak is.

| `rule` | When | What it means |
|---|---|---|
| `unbounded` | the peak is at a listed point on both meshes and grows as its L says, with `W-PEAK-UNBOUNDED` | do not refine the mesh for this number and do not quote it: give the corner its real rounding, or read the value at a stated distance |
| `at_point` | it is at a listed point, but the two meshes do not show that growth, L is not certain, or 1 − L is below 0.10 | a finer mesh does not settle it |
| `elsewhere` | it is at no listed point | it is judged by its change: up to 5 % is `settled`, above it `W-MESH-CHANGE` names the next mesh. The error may be twice the change |
| `rounding` | the stress or flux is rounding beside the loads | nothing to compare |

Under the first two rules the check never proposes a finer mesh for the peak. "At" a point means within two longest edges of the
peak's triangle. The growth is ln(P₂/P₁) / ln(d₁/d₂), with the peaks P and their distances d on the two meshes; it has to reach
half of 1 − L and at least 0.05.

**Listed points** (`listed_points`) come from the finished region map, not from the result. Neighbouring regions of equal material are
one, so a disc drawn on a plate of the same material leaves its two real corners and nothing else. Listed are

- corners of more than 180° of material, also those between two shapes, and the tip of an edge crack;
- the ends of a support or of a prescribed temperature, where L is below 1 or the exact field has a logarithm; the ends of a shear
  load or of a heat flux on a straight side (a logarithm);
- the corners of a material interface, and its ends at a side or at another interface.

L is computed from the angles, the moduli or conductivities and the conditions of the two faces (clamped, free, held along or
across; fixed temperature or not). The mesh's own corners along a circle or an arc are not listed. Those of a polygon are: 24 straight sides in
place of a fillet are 25 corners with 1 − L = 0.04 or less, and a peak there gets `at_point`. Draw the fillet as an arc (`path`
with `arc`) to have it judged by its change.

| Example | L |
|---|---|
| free faces at 270° / a crack | 0.545 / 0.5 |
| clamped beside free at 90°, ν = 0.3, plane strain / plane stress | 0.711 / 0.758 |
| two faces that slide along their walls, at 270° | 1/3 |
| 90° corner of an inclusion with 10 times / a tenth of the modulus, plane strain | 0.786 / 0.660 |
| insulated faces, or both at fixed temperatures, at 270° | 2/3 |

**The next mesh.** Where the triangles at an `elsewhere` peak are smaller than `mesh.element_size`, halving that size would not
change them, and the message gives half of their own size instead, for the feature there. For a hole of 1 mm radius in a 20 mm
square with 1 mm elements the peak changed by 15.1 %; following the advice twice brought it to 3.6 % with 2373 triangles for 1550.
With `mesh.element_size` alone it still changed by 6.1 % at 24,862.

**What it cannot see**

- A corner drawn sharp that is round in the real part. The check calls a peak finite only because the document draws the rounding.
- A sharp but finite peak grows like a sharp corner until the mesh resolves it, and the change is then much less than the error.
- The peak can be elsewhere today and move to a listed point on a finer mesh. A clamped strip of two layers pulled at its end has its
  peak about 1.2 heights away from the support on these meshes. Read the list as well.
- Where L is below 0.5 the temperature or displacement near the point can be wrong by more than twice the change; the statement says so.
- A load can leave a listed point without a growing part. Then the caution of `at_point` was not needed.
- The outline is checked as meshed, and a wrong load, support or material changes nothing between the two meshes.

## 3D documents

`thermal.steady3d` and `mechanics.elasticity3d` take the same key. The document is solved again on its own mesh with **every
tetrahedron split in eight**; a new node on a cylinder or sphere face goes onto that surface. The results stay those of the
document's own mesh, to the bit.

**In 3D the change of the temperature or the displacement is a number, not a verdict** (`verdict` is `not_judged`, or `rounding`).
There is no "speaks for" and no `W-MESH-CHANGE` for it, because such a verdict did not pass its [registered test](#validation).
Where the solution is smooth, the change is most of the error of your own mesh. Near an edge with a small exponent it can be less than half
of it. Linear tetrahedra are stiff in bending: a clamped bar five times as long as high changes by 35 % with two elements over its height and by 15 % with four.

**The largest stress and heat flux keep their rules.** Along an edge or a border the exact value can have no upper limit, so the
check lists lines in place of points (`listed_lines`, with two `ends` and a `length`; a closed line has the same end twice): sharp
edges, the borders of supports and loads, the edges and borders of material interfaces. The exponent L is the smaller of that of
the plane field and that of the field along the line. A cylinder or a sphere has no edges of its own.

**Size, memory and time.** The finer mesh has eight times the tetrahedra, so its size is counted and its memory estimated before a
node of it is made. The finer mesh is not solved, and the document keeps its own result, when the
estimate is above 4,096 MB, or above 80 % of the memory the system has left (Linux; elsewhere the summary says that this was not
checked), or when an elastic document would exceed 1,500,000 displacement unknowns. `mesh.element_count_limit` holds for the
document's own mesh and **not** for the finer one. Then the `verdict` is `not_compared` and `W-MESH-CHANGE` says why, with the size of mesh that would pass. The same holds in 2D and 3D when the second solve is made and fails, whatever the reason: the document keeps its result and the warning says what failed. The log announces the second solve with its size and estimates.

- The second solve iterates. If the iteration is not accepted, it is factorised only where that fits in the same limits, and
  not compared otherwise. Radiation, natural convection and a conductivity table are factorised at every step: up to about 100,000 nodes in
  the finer mesh, 15,000 in yours.
- An elastic body that reaches more than 3.5 thicknesses from its supports is factorised at once where that fits. Above 7
  thicknesses it is not compared where it does not fit, because the iteration does not solve it.

| Own mesh (a 10 mm cube) | Heat, without → with the check | Elasticity, without → with |
|---|---|---|
| 4,979 tetrahedra | 1.0 → 2.0 s, 164 MB | 1.0 → 3.8 s, 351 MB |
| 20,510 | 3.9 → 6.3 s, 212 MB | 4.8 → 23 s, 767 MB |
| **60,419** | **11 → 21 s, 317 MB** | **15 → 88 s, 925 MB** |

One thread, Linux, meshing included. **Not taken**, and refused by name: `enclosure_radiation`, `mechanics.thermoelastic3d` and every
other 3D kind, and Studio's 3D runs.

**What it cannot see**, besides [the list above](#the-largest-stress-and-heat-flux): a corner point where no listed line ends, and
locking near ν = 0.5. At ν = 0.499 the change was 6 % while the error was 25 to 28 %.

### On hexahedra

`mechanics.elasticity3d` with [`mesh.element_type: "hexahedron"`](mechanics_elasticity3d.md#hexahedra) takes the key at both orders of the
elements. The document is solved again on its own grid with **every cell halved each way**. The rules are those above, and so is the list
of lines. What differs:

- **Two largest stresses.** `corner_von_mises_stress_peak` is the largest von Mises stress at the corners of the cells (`corner_stress`). It is
  the one that is judged, and the one to read. `von_mises_stress_peak` is that of the cell means. It is told beside it and never warns: a mean leaves
  out how the stress varies inside a cell, so it still rises by 14 to 100 % in bars in pure bending whose corner value is already exact.
- A corner of a cell can lie on the listed line itself, so its growth (`slope`) is log2 of the factor by which the largest corner value beside the
  line rose when the cells were halved. Along the edges with an exact field it was 1 − L within 0.02 on all but the coarsest grids.
- **Size.** The finer grid is held to the bounds of the type (520,000 displacement unknowns at `element_order` 1, 310,000 at 2) and to the memory
  limits above. A grid of your own of about 65,000 and 39,000 unknowns can be checked, but only about 20,000 and 19,000 in a bar ten times as long
  as thick: a body that reaches more than 7 thicknesses from its supports must be factorised on the finer grid. Where the estimate by size does not fit the limit
  for such a body, the entries of the factors are counted first, from a grid with one unknown per node, in a few seconds.

| Own grid (a steel cube clamped on one side) | Order | Finer grid, unknowns | With the check |
|---|---|---|---|
| 1,000 cells | 1 | 27,783 | 2.7 s, 459 MB |
| 8,000 | 1 | 206,763 | 45 s, 1,249 MB |
| 125 | 2 | 27,783 | 7.8 s, 536 MB |
| 1,000 | 2 | 206,763 | 112 s, 2,400 MB |

**Two things to know on a coarse grid**, from 60 random boxes (bars, plates, two materials, both orders, ν to 0.49) against much finer grids:

- With one cell through the thickness the change can be a third of the error. Two first-order bars held at both ends at ν = 0.45 changed by 2.7 and 2.6 % and were
  8.8 and 8.0 % off. Of the 40 boxes that changed by at most 5 %, the largest error was 9.5 %.
- Along a border where the stress has no limit, one or two cells may not show that it grows. The rule is then `at_point`, which says that the value may have no limit but is no
  warning: a bar held at both ends at ν = 0.45 changed its largest stress by 1 %, and the finer grid gave 1.5 times as much. This was so in 24 of the 60, whose largest
  stress was 23 % too low in the middle case. The same rule holds on tetrahedra.

`mechanics.thermoelastic3d` and `mechanics.modes3d` are refused, as on tetrahedra. No cylinder or sphere is meshed on hexahedra, so a hole there is a
square one with sharp edges, and its largest stress has no upper limit.

## Summary

`mesh_check` holds `checked`, `cells`, `second_cells`, `second_grid` (`"twice"` or `"half"`, then with a `reason`), `verdict`,
`temperature_range` (K), `temperature_change`, `displacement_change`, `displacement_change_with_rigid_motion` (fractions),
`change_limit` (0.05), `too_coarse_limit` (0.15), `not_judged`, `statement`, `solve_seconds` and, above the limit, `next_step`: the
next `cells` with the `seconds` they took here, or the `triangle_limit` they exceed. A region document has `triangles`,
`second_triangles` and `second_mesh` in place of the cells, and `next_step` gives `element_size` and, for a peak in small triangles,
`element_size_at_peak`. `von_mises_stress_peak` and `heat_flux_peak` hold `value`, `position`, `second_value`, `second_position`,
`rule` and `change`, with `settled` under `elsewhere` and `point` and `slope` at a listed point. `listed_points` gives each
`position`, `place`, `strength` (`strong`, `weak` for 1 − L below 0.10, `unknown` where L is not certain) and `exponent` (L) or `logarithm`.
A 3D document whose finer mesh was not solved has only `checked` (false), `verdict` (`not_compared`) and `statement`. Otherwise it has `tetrahedra`, `second_tetrahedra`, `second_nodes` and `second_memory_estimate`, and `listed_lines` in place of the
points. On hexahedra `hexahedra` and `second_hexahedra` stand for the tetrahedra, and `corner_von_mises_stress_peak` is there too. A thermoelastic document lists the points of the heat flux first, then those of the stress. A displacement that is rounding has
`largest_displacement` (m) in place of its changes.

## Validation

The gates, cases and limits were registered before the code (2026-12-23). The error e is that of the document's grid against an exact
field, measured as the change is. 104 pairs of a grid and its refinement: sine fields for heat, elasticity and thermoelasticity,
composite cylinders, cantilevers under end shear up to 20 times as long as high, also at ν = 0.49 and 0.499 (56 pairs), and the
singular fields r^L at corners of 90° to 315° and at an inclusion (48 pairs; no rectangle has them, they test slow convergence).

| | Gate | Result |
|---|---|---|
| G1 | of the pairs with e > 15 %, at least 95 % change by more than 5 %; all with e > 30 % | 27 of 27; 23 of 23 |
| G2 | of the pairs with e < 5 %, at most 10 % change by more than 5 % | 0 of 59 |
| G3 | of the pairs that change by at most 5 %, none has e > 15 % and at least 95 % have e < 10 % | none; 71 of 73, the largest e 11.3 % |
| G7 | the corner exponents against their own closed equations | within 1e-10 |
| G8, G9 | a rigid motion 1000 times the deformation, 1000 K more everywhere, a rectangle 1000 sizes away: the change agrees to 1e-6; mm for m: the same bits | met |
| G10 | arrays of the ten shipped examples of these types against the version before, SHA-256, with the check on and off; the summaries without it | equal |
| G11 | the reported change against that of two documents run separately | within 1e-12 |
| G13, G14 | choice of the second grid and its refusals; other document types refuse the key | met |

The peaks and the region documents were registered the same way, with one amendment before their code: L computed for the document
instead of a table, and corners read from the region map.

| | Gate | Result |
|---|---|---|
| G4 | 80 pairs of meshes with a corner field r^L, 20 cases of angle, supports and materials on four meshes each: at least 95 % are `unbounded`, none is sent to a finer mesh for the peak | 78 of 80; none |
| G5 | elliptic holes with half axes 1:1 to 8:1 in tension and in a heat flow (24 pairs), clamped ends with ν = 0, an inclusion of equal material: none is `unbounded` | none |
| | of the 24, those that change by at most 5 %: at least 95 % have an error below 15 % | 23 of 23, the largest 5.8 % |
| | of the 24, those with an error above 20 %: at least 95 % change by more than 5 % | **not judged**: there is no such pair |
| G6 | whole documents: heat beside a fixed side, L brackets, edge cracks, a disc on a plate, overlapping discs, an L part on two sliding faces | 11 of 11 `unbounded`, at the expected point |
| | a clamped strip of two layers, bent, heated and pulled: `unbounded` or `at_point` | 2 of 3; pulled, the peak is `elsewhere` and settled |
| | fillets of 1 and 3 mm: `elsewhere` | as arcs 2 of 2. **As 24 straight sides, as registered, not met**: `at_point`, since the amendment lists every such corner |
| G7 | L against closed equations, published angles and, for the inclusion corner, finite elements over the angle | within 1e-4 |
| G9 | a region document in m and in mm | the same bits |
| G10 | arrays of the ten shipped examples against the version before, with the key absent, `false` and `true`; the summaries without it | equal |
| G11 | the reported change and peaks against galerkin on a mesh split by the test's own code | within 1e-12 |
| G12 | areas of the regions, lengths of boundaries and selections after the split; new nodes on their circle | within 1e-12 |
| G16 | the listed points of 14 documents against a list written by hand, positions and angles | equal |

Two pairs of G4 were `at_point`: a clamped side beside a free one at ν = 0.499 on the two coarsest meshes.

With the displacement error taken with its rigid motion, three cantilevers with an error of 1.5 to 2.0 % change by 7 %: a warning at a grid that
is good enough is possible, and the words allow for it. No pair with e < 5 % changed by more than 15 %.

The 3D check was registered in the same way, with e the error of the document's own mesh. 66 pairs with an exact field: sine fields, bars in
pure bending and under end shear up to 20 times as long as high, spherical shells (39 pairs); fields r^L along the edge of a
prism in heat, in the plane and along the edge (27). 12 pairs with a finite peak: cavities and holes.

| | Gate | Result |
|---|---|---|
| 3D G1 | of the pairs with e > 15 %, at least 95 % change by more than 5 %; all with e > 30 % | 27 of 27; 22 of 22 |
| 3D G2 | of the pairs with e < 5 %, at most 10 % change by more than 5 % | 0 of 21 |
| 3D G3 | of the pairs that change by at most 5 %, none has e > 15 % and at least 95 % have e < 10 % | none; **registered, not met**: 29 of 31 (93.5 %), the largest e 12.0 %. As registered for this case, the changes are numbers only |
| 3D G4 | at least 90 % of the edge fields are `unbounded` (95 % in 2D; lowered in the registration, before any run, because the peak wanders along the edge), none is sent to a finer mesh | 27 of 27; none |
| 3D G5 | no finite peak is `unbounded`; of those that change by at most 5 %, at least 95 % have an error below 15 % | none of 12, and none of a clamped bar with ν = 0 on three meshes and an inclusion of equal material; 3 of 3, at most 3.7 % |
| 3D G6 | ten whole documents get the rule written by hand | **registered, not met**: 8 of 10. A thin L prism and a clamped bar are at the right line, but their peak grew too little: `at_point` for `unbounded`, so they too are not sent to a finer mesh |
| 3D G7, G16 | L against closed equations; the listed lines of the documents against a list written by hand | within 1e-4; equal |
| 3D G8, G9, G11, G12 | rigid motion and 1000 K more, 1e-6; m for mm, the same bits; the change against galerkin on a mesh split by the test's own code, 1e-10; volumes and areas of the split mesh, 1e-12 | met |
| 3D G10 | arrays of 44 documents of the tests against the version before, with the key absent, `false` and `true` | equal |
| 3D G13, G18 | refusals before the finer mesh exists; no factorisation that was not estimated | met |
| 3D G17 | the peak memory of 14 runs in processes of their own that the estimate was not fitted to: never above it, and above 500 MB at most 2.5 times below | met; 1.1 to 1.8 times below |

- Both misses of G3 are heat at a 270° edge with one face held and one insulated (L = 1/3): changes of 4.3 and 4.8 %, errors of 10.2 and
  12.0 %. In four of the 31 pairs every node of the coarser mesh is prescribed, so e is 0; without them it is 25 of 27.
- Deviations from the registration: the second solve iterates first and factorises only where that fits; the sine field of
  elasticity is a harmonic one without a body force; the memory is measured from the start of the second solve. Added after the
  runs: the rule for bodies far from their supports.

The check on hexahedra was registered in the same way (2026-12-24): 84 pairs of a grid and its halved cells with an exact field, at both orders
(sine fields to ν = 0.499, bars in bending and under end shear, edges r^L), and 12 with a finite peak (boxes that touch a hole or a cavity from outside).

| | Gate | Result |
|---|---|---|
| HM1 | of the pairs with e > 15 %, at least 95 % change by more than 5 %; all with e > 30 % | 3 of 3; 2 of 2. **Fewer than the 15 registered for a verdict**: these cells are too accurate for more. As registered for this case, the change is a number only |
| HM2 | of the pairs with e < 5 %, at most 10 % change by more than 5 % | 0 of 74 |
| HM3 | of the pairs that change by at most 5 %, none has e > 15 % and at least 95 % have e < 10 % | 78 of 78, the largest e 9.4 %; 22 of them are exact |
| HM4 | at least 90 % of the edge fields are `unbounded`, none is sent to a finer mesh | 30 of 30, corners and means |
| HM5 | no finite peak is `unbounded`; of those that change by at most 5 %, at least 95 % have an error below 15 % | none of 12; corners 3 of 3, at most 6.9 %. No mean changed by at most 5 % (12 to 22 %), so for the means the second half is **not judged** |
| HM6 | six documents of boxes, from the tetrahedral list: the listed lines and the rule written by hand | equal; 12 of 12 |
| HM7 | arrays with the key on and off; the change against a run of the document with half the element size; m for mm | equal; 1e-10; 1e-6 |
| HM8 | refusals before the finer grid exists; no factorisation that was not estimated; the memory of 10 processes that the estimate was not fitted to | met; at first **not met**: three of 10 were above it (the worst 2,268 MB for 1,615), because the fill of a factorisation depends on the grid and not on its size alone. With new constants, on 10 new points: never above it, 1.1 to 2.1 times below. After the stiffness of large grids kept its zeros (which halved the factors of first-order grids), on 10 further points: never above it, 1.1 to 1.7 times below, and with the entries of the factor counted on the grid 1.05 to 1.2 times |

Tests: `tests/simcase/test_rectangle_mesh_check.py`, about 15 s, `test_region_mesh_check.py`, about 40 s, and `test_solid_mesh_check.py`, about
50 s, and 35 s more marked slow; on hexahedra `test_hexahedra_mesh_check.py`, about 20 s,
and 90 s more marked slow. The cases are in `rectangle_mesh_check_cases.py`, `mesh_check_documents.py`, `solid_mesh_check_cases.py` and
`solid_mesh_check_documents.py`; the memory points are in `tests/simcase/solid_mesh_check_memory.py` and `hexahedra_mesh_check_memory.py`.
