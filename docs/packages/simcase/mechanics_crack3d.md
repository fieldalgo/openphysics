# Stress intensity factors of a crack in a box (`mechanics.crack3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_crack3d.md)

[Documentation home](../../README.md)

`mechanics.crack3d` computes the J-integral and the stress intensity factors K_I, K_II and K_III along the front of one planar crack in a box of one isotropic material. You give the box, the crack's shape and size, the supports and the loads. The run makes the mesh, so you need no mesher and no slit mesh of your own. It solves linear elasticity on ten-node tetrahedra and evaluates [`galerkin.fracture3d.crack_front_integrals`](../galerkin/fracture3d.md). It runs from Python and the command line; Studio does not open it.

The example [`surface_crack_plate.json`](../../../examples/simcase/surface_crack_plate.json) is half of a steel plate, 60 × 10 × 60 mm, with a surface crack 3 mm deep and 10 mm long under 100 MPa tension. The largest K_I is 8.44 MPa·m^(1/2), at the deepest point, within 2.1 % of a published equation. It takes about 25 s on one thread.

```sh
python -m simcase run examples/simcase/surface_crack_plate.json
```

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/surface_crack_plate.json"))
result.front.position                                # (P, 3) m, the vertices of the crack front in order
result.front.opening_stress_intensity_factor[0]      # (P,) N/m^(3/2), the first integration tube; nan at a free surface
```

## The crack

The geometry is one `3d` component with a `domain`, a `background` material and no features. The crack is `physics.<n>.crack`. Its plane is normal to `normal` (`"x"`, `"y"` or `"z"`) and must lie inside the box.

| `shape` | Keys | The crack |
|---|---|---|
| `"elliptical"` | `position` (the centre), `semi_axes` (a length for each of the two axes of the crack plane) | **embedded** when the centre is inside the box, **a surface crack** when it is on a side |
| `"through"` | `mouth_face`, `mouth_position` (a point of the crack on that side), `length` | from one side inwards with a straight front, across the whole width |

**Symmetry planes.** A `"roller"` on a side makes it a symmetry plane. Put the centre of an elliptical crack on such a side to model half of it, or on the edge of two to model a quarter. The example does this with `x0`. A centre on an edge without a roller would be a corner crack, which is refused.

`integration_annulus_radii` is optional: pairs [inner, outer] of tube radii around the front. By default there are two tubes. The larger one has the outer radius r = min(0.6 of the smaller semi-axis or of the length, 0.85 of the front's smallest radius of curvature, 0.9 of the distance to the nearest side). They are (r/2, r) and (r/2, 0.75 r). If you give one pair only, the run compares it with a tube of half its thickness. In both cases it warns when K differs by more than 0.5 %. Take that warning seriously. Where the elements around the default tubes reach the front's centre of curvature, as at the ends of a flat ellipse on a coarse mesh, and K differs between the tubes for it, the run takes smaller tubes, down to 0.6 of the default. The two may then hold the same elements, and their agreement says nothing: halve `element_size` to check. It refuses the document with an element size to try when none is small enough. A tube of your own is used as given, with a warning. Until 2026-12-24 such ends gave a K_II up to 2.4 times too large in shear, told only by this warning.

## Mesh, supports and loads

- **`mesh.element_size`** (required) is the size at the crack front. Elements grow away from it. The first layer must fit inside the tubes, so the size may be at most about r/2.9. A larger one is refused with the largest size that works.
- **`supports`**: `{side: "fixed" | "roller"}` on the sides `x0` to `z1`. You may leave motions of the box free if the loads balance along them. The run then holds the box at corners, where the reaction is zero. That is the right model of a plate pulled at both ends: a fixed end keeps the plate from narrowing and changes K (by 5 % for a crack 5 radii away).
- **`traction`** and **`gauge_pressure`** by side. Other sides and the crack's faces are free. Body forces, loads on the crack's faces, prescribed motion and heat are refused.

The limit is 360,000 displacement unknowns. Above 140,000 the system is solved by iteration alone, and a thin box may then be refused (`E-MESH-COUNT`). In a nearly cubic box 350,000 took 13 minutes and 1.4 GB; 760,000 was not solved. Where little of the thickness is left ahead of the crack the iteration can fail much earlier: 237,000 at 0.8 of the thickness.

**No load on the side a surface crack opens into**: it is refused, because K cannot be evaluated at the ends of the front then. A crack across the whole width may have a load on such sides.

## Results

`fields.npz` holds the mesh, `displacement`, `stress` and the nodal forces, and along the front:

| Array | Meaning |
|---|---|
| `front_position`, `front_arc_length`, `front_node_ids` | the P vertices of the front, in order |
| `opening_`, `sliding_`, `tearing_stress_intensity_factor` | K_I, K_II, K_III, one row for each tube |
| `j_integral`, `energy_release_rate` | J, and the same from K |
| `front_end_condition` | 0 no end, 1 `symmetry_plane`, 2 `free_surface`, 3 `loaded_face`, 4 `unevenly_held_face` |

`summary.json` gives the largest value of each with its position, `front_ends` with the condition of each end, `published_comparison` and `warnings`.

**At a free surface K has no meaning.** Where the front meets a free side the singularity is not the square-root one. The values at that vertex are nan, the end is marked `free_surface`, and the log and the summary say that the largest K leaves it out. The vertices next to it still have values, but they depend on the element size more than the others. The same holds for an end on a loaded side.

**These are values at single vertices**, not the averages that `galerkin.fracture3d` returns by default. The elements here repeat along the front, so neighbouring vertices do not scatter (by 0.55 % at most in the surface cracks below), and an average would blur a K that varies along the front (by 4.3 % for a circular crack in shear with 16 vertices).

**Comparison with a published equation.** For a surface crack, `published_comparison` gives K_I of Newman and Raju's equation (NASA TM-83200, 1981) at every vertex and the largest difference from it. The authors state about 5 % against their own finite-element results. It is given only within the equation's range:

- equal tension on the two sides parallel to the crack, no other load, no support but the symmetry plane
- the crack in the middle of the width, a ≤ c, a/c > 0.2, c/b < 0.5, and at least b from the loaded sides (a depth, c half length on the surface, b half width)

Otherwise `available` is false and `reason` says why. The authors' range is wider: it includes a > c and a/c ≤ 0.2, which are not built in.

**Bending: do not judge a deep crack by the published equation.** The same authors give an equation for bending (NASA TP-1578, 1979, equation (2)), which is not built in. For a/t of 0.6 and 0.8 and a/c of 0.2 to 0.6 it reads low, away from the
surface, against their own finite-element results in the same report (table I): by up to 6.5 % of the largest K of the case, which is up to 16 % of the K at the place (a/c = 0.4, a/t = 0.8) and more where K is nearly 0. The 5 % that they state is of that largest K.
It is not low everywhere: at the surface itself it is 5.8 to 7.4 % of the largest K high (a/t = 0.8), for a/c = 0.2, a/t = 0.8 also at the deepest point (5.2 %, 13 % of the K there), and for a/c = 1, a/t = 0.8 up to 3.6 % high.

This solver agrees with their finite elements in bending within 3.6 % of the largest K, for 2φ/π from 0.25 to 1 (φ from the surface to the deepest point), a/c 0.4 and 0.6, a/t 0.6 and 0.8, c/b = 0.2; a/c 0.4 with a/t 0.8 on one mesh only.

- 3.6 % is not a bound: at a/c 0.4, a/t 0.6 the difference grows as the elements shrink, 2.9, 3.2 and 3.6 %.
- **Of the K at the place the difference is much larger near the deepest point at a/t = 0.8**, where bending leaves little K. At 2φ/π of 0.75, 0.875 and 1 this solver is 8, 14 and 22 % below the table for a/c = 0.4. For a/c = 0.6 it is 13 and 48 % below
  at the first two, and at the deepest point the table has 0.015 where this solver has −0.007. Do not take growth in depth under bending from there. At a/t = 0.6 it is within 4 % of the K at the place.
- At a/t = 0.74, a/c = 0.36 it lies up to 17 % of the K at the place above the equation, more on finer meshes (14, 16, 17 %), and more in a narrower plate: 8, 14 and 21 % at c/b = 0.1, 0.2 and 0.4.
- A plate held at one end and bent by a load across the other has a K 2 to 3 % of the largest K below that of pure bending. Of the K at the place it is up to 3.9 % below for c/b = 0.2 and a half length equal to the half width, up to 6.5 % when the half length is half of that, and up to 7 % at c/b = 0.4.
- Not compared: a/c = 0.2.

**Warnings.** Each of these is a diagnostic of the document, in the log and in the summary. `simcase run --strict` stops at it with exit code 3, and a reason under
`accept` in the physics entry acknowledges it.

| Code | What it says |
|---|---|
| `W-CRACK-FACES-OVERLAP` | the faces [pass through each other](#overlapping-faces), at the front or behind it, and the values do not describe a closed crack |
| `W-CRACK-TUBES` | K differs by more than 0.5 % between the integration tubes, the only tube could not be compared, or the elements around a tube you gave reach the front's centre of curvature, where K_II and K_III are wrong |
| `W-CRACK-END` | the front ends on a face that is loaded or held unevenly there: no K at that end |
| `W-CRACK-GROWTH-SCALE`, `W-CRACK-LENGTHS` | of a [fatigue life](crack_life.md): values that look like another unit; too few crack lengths |

That the largest K leaves out an end at a free surface is a line of the log only: it is so for every surface crack.

## Overlapping faces

A linear solution lets the crack's faces pass through each other. The run warns with `W-CRACK-FACES-OVERLAP` at `physics.<n>.crack` when

- K_I is below −2 % of the front's largest |K| at a vertex of the front, or
- the front is open, but two facing vertices behind it overlap by more than 2 % of the largest relative displacement of the faces. This happens near
  the mouth of a crack across the width when bending closes a crack that a pull opens.

The values are not changed, and they do not describe a closed crack. `crack_faces_overlap` in the summary is true in both cases.

## Validation

[Published problems as documents](verification_documents.md) compares this page's documents with published values.

Registered on 2026-12-23, before the implementation. Tests: `tests/simcase/test_mechanics_crack3d.py`; ν = 0.3, h is `element_size`, Linux, Python 3.12.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| C1 | the run against `solve_elasticity_3d` and `crack_front_integrals` called by the test | identical | identical |
| C2 | surface cracks against Newman and Raju, h = a/10, π/8 to π/2 from the surface: a/c, a/t = 1, 0.2; 0.6, 0.4; 0.4, 0.6 | 5 % | 1.05, 2.05, 4.04 % |
| C3 | circular crack, quarter model, tension, box of 16 radii, against the closed form, h = a/5 and a/10 | 2 % at a/10 | 0.45, 0.47 % |
| C3 | the same, and falling with h | falls | **registered, not met**: 0.45 % then 0.47 % |
| C4 | crack across the width, a/b = 0.5, plane strain, against Tada's equation, h = a/20 | 1.5 % | 1.41 % |
| C5 | a quarter against the whole circular crack, the whole mesh made of the quarter's mirror images | 3e-4 | 1.3e-4 |
| C6 | lengths from 1e-9 to 1e3 m; the box turned to face x and y | 1e-9 | holds |
| C7 | refusals by code and path | all | all |
| C8 | K of the two default tubes | 0.5 % | holds; a larger difference warns |
| C9 | the equation answers just inside its range and not just outside | all | all |
| C10 | ends marked as free surface and as symmetry plane | all | all |

**Mixed loads and overlap** (2026-12-24, criteria registered first). Under a pull, shears and side tractions together, each of K_I, K_II and K_III was within 1.3 % of the front's largest |K| of a run with elements 1.6 times smaller, in 28 random cracks across the width and 9 surface cracks (ν up to 0.499; the ends of a front and the vertices next to them left out). The overlap was judged on 24,000 sums of five unit loads on 8 cracks across the width, against elements 1.5 times smaller: 3 of 10,948 overlaps pass without the warning (at most 2 % were allowed), and 9 of 13,052 open cracks are warned (at most 2 %). Of the 609 that overlap behind the front only, all are told; the check of K_I alone told 1.

**The limit of K_I** (2026-12-24, post hoc). The counts above are with the first limit, −1 %. It was raised to −2 % the same day, after a review had found cracks in pure shear warned because the mesh alone gave K_I = −1.1 %. On new cracks, criteria registered before they were run: on 60,000 sums of unit loads on 20 surface cracks, 12 of 28,907 overlaps are silent and 16 of 31,093 others warned (at most 2 % each). 15 ellipses, squeezed until K_I should be below −2 %, are all told.

**Ellipses in pure shear: registered, not met.** Of 15 (ν 0 to 0.49) none should be warned; 1 is, and with the limit of −1 % 3 were. It is at ν = 0.49, where the mesh alone gives an overlap of 2.2 % close behind the front, and 1.7 % with elements 1.25 times smaller. In a nearly incompressible material, repeat such a run with smaller elements before you believe the warning.

**Flat ellipses in shear** (2026-12-24, criterion registered first: 2 %). In 24 random ellipses inside the box, axes 0.45 to 1, pulled and sheared along either axis, with 0.7 to 1 of the largest `element_size` that the run takes, every K was within 1.2 % of the front's largest |K| of a run with elements 1.6 times smaller. With the default tubes kept as before, 7 of the 24 are 9 to 176 % off. In 8 circular cracks under a random uniform stress, in boxes of 3 to 4 radii, K was within 2.4 % of the closed form of an infinite body.

**C3.** The error does not fall with h, and the cause is only partly known. The comparison is with an infinite body, so a check was fixed afterwards: in a box twice as large the error at h = a/10 should drop below half if the finite box were the cause. It dropped from 0.47 to 0.29 %, not below half, so the box explains only a part. In that larger box the error does fall with h, from 0.50 to 0.29 %. The largest differences are at the ends of the front, on the symmetry planes. The mesh that the run makes for a whole crack has no symmetry planes and jumps too, in a small box: 5.29 to 5.51 % at the vertex where the numbering of the front starts and ends and at its two neighbours, 5.38 to 5.41 % at all others. The verdict stays as it is.

**C5** was registered again after the first run, whose two meshes were not mirror images. The meshes that the run itself makes for a quarter and for the whole crack give K within 0.58 % of each other.

Each of these faults, put in on purpose, fails a test: the crack's face tags swapped, the semi-axes swapped, the size check dropped, the mark of symmetry planes dropped, rollers left free, the equation used outside its range, the sign of the pressure, an unbalanced load accepted.

## Limits

- One planar crack in a plain box, one isotropic linear elastic material. No corner crack, no holes or fillets, no contact between the crack's faces ([an overlap is warned about](#overlapping-faces)).
- A [fatigue life](crack_life.md) on request (`results.crack_growth`) for a crack across the whole width, a circular one inside the box and a surface crack. For other cracks use K from several runs with [`galerkin.crack_growth`](../galerkin/crack_growth.md).
- Not compared with an independent code. Not run on macOS or Windows.

```sh
python -m pytest -q -m "not slow" tests/simcase/test_mechanics_crack3d.py     # about a minute
python -m pytest -q -s -m slow tests/simcase/test_mechanics_crack3d.py        # about 7 minutes
```
