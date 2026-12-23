# Registration: is the mesh fine enough? 2D steady heat and 2D elasticity documents

2026-12-23. Base: 776685c5. No code of this check exists, and no case listed under "Cases" has been run.

Kinds: `thermal.steady2d`, `mechanics.elasticity2d`, `mechanics.thermoelastic2d`. A rectangle has `mesh.subdivision_count` (structured, one diagonal
direction); a region document has `mesh.element_size` (meshine). All use linear triangles with constant flux and stress.

## Known before, so not blind
Probes on the base, none of them a case below:
- **Meshing again with half the size hides peak errors.** Hole r = 1 mm in a 20 mm square: from 2 to 1 mm the peak stress changed by 0.9 %
  though it was about 16 % too low. The hole is a 16-gon at both sizes, so the triangles at the peak do not shrink. A polygon fillet did the same.
  Splitting every triangle of the 1 mm mesh in four changed the peak by 15 %.
- Two meshine meshes shared 20 to 55 % of their vertices; interpolating between them added 0.05 to 0.5 % of the range.
- L bracket: by splitting, the peak grew 36 to 44 %, slope 0.45 to 0.52 (theory 0.456); by meshing again the slope was 0.29 to 1.34.
- Cantilever 4 x 1 and square in tension, clamped at one end: slope 0.19 to 0.30 (theory 0.242).
- Square, a side at fixed temperature beside a convecting side: the peak flux rises by a constant step, +32 to +18 % per halving. With a heat source and
  all sides fixed the peak is finite: +11, +5, +2.4 %, so the change is about the error left.
- Also run: an L region with T ~ r^(2/3), fillets r = 0.5 and 2 mm, the heat sink of the docs (1.2 K spread in the body, 28.7 K above ambient).
- One thread: 50,000 triangles take 2.2 s (elasticity) and 1.0 s (heat); 200,000 take 14 s and 5 s, about 1.3 GB.

## The key
`results.mesh_check: true`; false by default; no other option. Results are always those of the document's own mesh. Without the key nothing is added.

## The second mesh
1. **Rectangle:** twice the cells each way, if that is at most 200,000 triangles. Otherwise half the cells, if both counts are even, at least 2 remain
   along each side, and an edge crack is still valid there (mouth and tip on grid lines, r_in above the cell diagonal). Otherwise refused at `results.mesh_check` with both reasons.
2. **Region document:** every triangle of the document's own mesh is split in four. A new node on the edge of a document circle that meshine meshed as a true circle
   goes onto the circle; every other boundary stays as meshed. Tags, regions and selections pass to the halves. The limit is
   `mesh.element_count_limit` (600,000 by default) and a caller's own mesh limits. Above it the document is refused; there is no coarser fallback.

The meshes always share vertices, so nothing is interpolated (the 2 against 1 mm hole above is why meshing again is rejected). Unlike the shells the finer mesh comes first: 2D solves are cheap, and the change is then
mostly the error of the user's own mesh (3/4 of an error that falls as h^2, about 1/2 of a peak's). With the half grid it is mostly the coarser grid's.

Refused by name in this version: axisymmetric components and `enclosure_radiation` (no cases here), and Studio runs. A coupled (multiphysics) document already refuses the key.

## What is reported
- `temperature_change`: largest change at shared vertices over the **temperature range** of the problem: highest minus lowest of the finer solution, the prescribed
  temperatures, and the ambient temperatures that act (h or emissivity above 0). Never over kelvin values; the range is printed. Range 0: change 0.
- `displacement_change`: largest change over the largest displacement, after the closest plane rigid motion of the finer solution is taken from both (area weights).
- `reaction_change`: summed reaction force or heat rate of each boundary with prescribed values, over the largest of them. Not judged. With one held
  boundary and no convection or radiation the entry says "fixed by the loads; says nothing about the mesh". A corner node counts for both its boundaries.
- `peak_change`: largest von Mises stress, or largest |heat flux|, over the triangles, with value and place on both meshes. Plane strain uses the out-of-plane
  stress, nu (sxx + syy) for elasticity. Thermoelastic documents have both peaks.
- Edge crack: the change of J, K_I and K_II per annulus. Not judged.
- `W-MESH-CHANGE` when a field changes by more than 5 %, or a peak that rule 3 below leaves to its size changes by more than 5 %. The limit is fixed here.

## The rule for peaks
**Listed points** come from the document, not from the result: corners of the outline and of voids, ends of a boundary condition or load, the crack tip,
corners of material interfaces, and points where an interface meets the outline or another interface. Near such a point stress or flux goes as
r^(L-1). A point is listed when 1 - L >= 0.10, or when a logarithm is known. Vertices of a circle or arc feature are not listed; polygon corners are.

| Point (angle w of material) | L |
|---|---|
| Heat: both faces fixed, or both insulated / flux / convection | pi/w: 0.667 at 270 degrees |
| Heat: one fixed, one not | pi/(2w): 0.5 at 180, 0.333 at 270; at 90 a logarithm if the other face carries heat |
| Heat: step of flux on a straight side | logarithm |
| Heat: sectors of several materials | smallest root of the sector equations: 0.732 for a 90 degree inclusion at ratio 10; (4/pi) atan(sqrt(k1/k2)) for a checkerboard |
| Elasticity: free-free | sin(Lw) = +-L sin w: 0.545 at 270, 0.5 at a crack |
| Elasticity: clamped-clamped | K sin(Lw) = +-L sin w: 0.595 at 270 (plane strain, nu 0.3) |
| Elasticity: clamped-free | sin^2(Lw) = ((K+1)^2 - 4 L^2 sin^2 w)/(4K), real part of the root: at 90 degrees 0.711 plane strain, 0.758 plane stress (nu 0.3); 0.5 at 180; 0.34 at 270 |
| Elasticity: symmetry side against free | free-free with 2w |
| Elasticity: step of shear traction on a straight side, or shear beside a symmetry side at 90 degrees | logarithm |
| Elasticity: several materials, or one component held on a slanted side | listed, L not computed. Not listed: an interface that meets a symmetry side at a right angle |

K = 3 - 4 nu in plane strain, (3 - nu)/(1 + nu) in plane stress.

The peak is **at** a listed point when its triangle's centroid is within two of that triangle's longest edges. The slope is
s = ln(P2/P1) / ln(d1/d2), with P the peak and d its distance to the point on the coarser (1) and the finer (2) mesh.
1. At the same listed point on both meshes and s >= max((1 - L)/2, 0.05): **unbounded**, code `W-PEAK-UNBOUNDED` (0.05 for a logarithm or an L not computed).
2. At a listed point on either mesh, but not rule 1: **at such a point, not shown to grow**. No code.
3. Elsewhere: judged by its change.

Under rules 1 and 2 the check never proposes a finer mesh for the peak. The place decides that, not the growth: the hole's finite peak grew by
17 % too. A third mesh would cost 16 times the triangles and say nothing about the place, so there is none.

## Wording
- Small: "the displacement changed by 1.2 % of its largest value between 1550 and 6200 triangles; that speaks for the mesh of 1550 triangles"
- Large: "the temperature changed by 9 % of the temperature range (41.2 K) between 8 x 8 and 16 x 16 cells: the 8 x 8 grid is not shown to be right, and the change is mostly its own error; next, try mesh.subdivision_count [16, 16]". With the half grid, as for shells: "... mostly the error of the 200 x 200 grid, so 400 x 400 may still be good enough"
- Peak, rule 3, large: "the largest von Mises stress, 2.56 MPa at (-0.22 mm, 1.10 mm), rose by 14.7 %: it has not settled, and its error may be twice this change. It is at no corner or support end of the document, so a finer mesh there helps"
- Rule 1: "the largest von Mises stress, 20.9 MPa, is at the re-entrant corner (0 mm, 0 mm), where the exact stress has no upper limit. It rose by 36 % on the finer mesh and will rise on every finer one. Do not refine the mesh for this number and do not quote it. Give the corner its real rounding, or read the stress at a stated distance from it"
- Rule 2: "the largest von Mises stress, 20.9 MPa, is at the re-entrant corner (0 mm, 0 mm), where the exact value can be unlimited; these two meshes do not show that it grows. A finer mesh does not settle it"
- Other places: "the end of the support", "the end of the load", "the corner of the material interface", "the crack tip" (there the last sentence of rule 1 is "Use K_I and K_II in crack_tip"). For heat: "heat flux".
- Never "the error is x %".

## Cases
Engine level, with the functions the documents call. Exact boundary data are callbacks, since documents take constants per side only. A pair is the
user's mesh and its finer mesh; e and ep are the user's errors of the field and of the peak, against a closed form.

| Class | Cases | Pairs |
|---|---|---|
| S smooth | S1 `refsol.thermal.sine_manufactured`, aspect 1 and 4, n = 2, 4, 8, 16 (8); S2 `thermal_multilayer.composite_cylinder`, quarter, k ratio 1 and 20, three sizes (6); S3 `elasticity.sine_manufactured`, both planes, same n (8); S4 beam under end shear, exact polynomial field, exact tractions all round and three held values (so no support end is listed), length/height 5, 10, 20, n = 2, 4, 8, 16 across (12); S5 `elasticity_multilayer.composite_cylinder`, E ratio 1 and 10, three sizes (6); S6 `thermoelasticity.sine_manufactured`, same n (4); S7 S4 in plane strain, nu 0.49 and 0.499, ratio 5 and 10, n = 2, 4, 8 (12) | 56 |
| U unbounded | exact r^L fields, four sizes each. Heat: insulated 270; fixed-insulated 180 and 270; fixed-fixed 315; 90 degree inclusion, ratio 0.1 and 10 (24). Elasticity: free-free 225, 270, 315; clamped-free 90 in both planes; clamped-clamped 270 (24) | 48 |
| F finite, sharp | insulated hole in a heat flow, peak q(1 + a/b), and hole under tension, peak S(1 + 2a/b): a/b = 1, 2, 4, 8, three sizes each, exact far field; a/b > 1 drawn as a polygon with 5 degrees of turn per corner | 24 |
| D documents, whole path | heat rectangle with a logarithm corner (4), L bracket of other proportions (2), edge crack left and bottom (2), bimetal strip (2), fillets r = 1 and 3 mm with 24 segments (2). Expected: rule 1 for the first three, rule 1 or 2 for the strip, rule 3 for the fillets | 12 |

S4, S7 and the fields of U and F are derived in the test and checked against the field equations by finite differences before any solve. The gates' classes
are formed from e and ep before any change is looked at. If "e > 15 %" or "e < 5 %" has fewer than 20 pairs, S4 is added once at ratio 30 and 40 (8 pairs). A class still below 20 is "not judged".

## Gates
G1 to G3 use the S and U pairs.
- G1: of the pairs with e > 15 %, at least 95 % change by more than 5 %; all with e > 30 %.
- G2: of the pairs with e < 5 %, at most 10 % change by more than 5 %.
- G3: of the pairs with a field change of at most 5 %, none has e > 15 % and at least 95 % have e < 10 %.
- G4 (U): at least 95 % get rule 1; **none** gets advice to refine for the peak.
- G5 (F): **none** gets rule 1 or 2. Of those with ep > 20 %, at least 95 % change by more than 5 %; of those that change by at most 5 %, at least 95 % have ep < 15 %.
- G6: no S case gets rule 1. The D cases give the expected rule and sentence, 12 of 12.
- G7: each L in the table within 1e-4 of an independent evaluation (determinant of the boundary conditions).
- G8: a rigid motion 1000 times the deformation, or 1000 K added to every temperature (constant k): changes agree to 1e-6.
- G9: a document in mm and in m gives the same check, bit for bit in SI. The same mesh moved by 1000 times its size: changes to 1e-6, same rule.
- G10: every array of all shipped examples of the three kinds has the same SHA-256 as on 776685c5, with the key absent, false and true. Absent or false, the summary is equal too, timings aside.
- G11: a rectangle's changes equal those of two documents run separately, to 1e-12; a region document's equal a solve on a mesh split by the test's own code, to 1e-12.
- G12: the split mesh: region areas and the length of every boundary and selection equal to 1e-12 (circles: equal to the finer inscribed polygon); no inverted triangle.
- G13: choice of mesh and refusals: odd counts, above 200,000 triangles with even and odd counts, a crack that leaves the half grid, above `element_count_limit`, a caller's limit, axisymmetric, enclosure radiation, both Studio heat routes.
- G14: the key is refused by name on `em.modes2d`, `thermal.steady3d`, `mechanics.elasticity3d`, `thermal.transient2d`, `joule.steady2d` and a multiphysics document; plate and shell documents behave as before.
- G15, reported: time and memory of the second solve over the first, at 2,000, 12,000 and 50,000 triangles. Expected 4 to 7 times; near 1/4 for a half grid.
- Reported: slope against 1 - L for every U pair; how often a field change above 5 % has e < 5 %.

## Blind sides, for the page
- **A sharp but finite peak at a small fillet grows like a sharp corner until the mesh resolves it.** The check calls it finite only because the document draws
  the fillet. It cannot know that a corner drawn sharp is round in the real part.
- The outline is checked as meshed: a 128-gon stays one. An arc drawn with more than 10 degrees of turn per corner is a chain of listed corners.
- The peak can be elsewhere today and move to a listed point on a finer mesh. The summary lists all listed points with L.
- Where L is small the change is much less than the error: about 5 % of it for L = 0.04 (checkerboard, ratio 1000).
- A load can leave a listed point without a singular part; then the caution of rule 2 is not needed.
- Wrong loads, supports or materials change nothing between the two meshes.

## If a gate fails
Limits, rules and cases do not move after the first run. An unmet gate is recorded as "registered, not met" with its numbers.
- G4 (advice), G5 (rule 1 or 2), G8 to G14: the check is not merged until it is fixed, and the fix and the rerun are recorded.
- G1 to G3: the changes are reported as numbers only, without "speaks for" and without a warning. Another limit needs a new registration with new cases.
- G5 (sizes): the peak keeps its rules and its number, but has no warning for size.
- G7: that row of the table becomes "L not computed".
