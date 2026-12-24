# Study: meshing two bodies that touch on independent free-form faces

Not product documentation and not for merging. Measured on main `f09397885f`, with a scratch worker in which one
condition was switched off. Lengths are in mm.

## Answer

Two bodies that touch on independent B-spline faces already mesh correctly when today's refusal is switched off. The
triangles, the areas and the heat flow were exact in every case tried. The refusal is a rule, not a missing part: it was
kept because nobody had shown that the two faces are the same surface.

The smallest feature is to replace the rule by a measurement: mesh the pair, and check that every point of the contact
lies on both faces. **It helps only where the two files agree to about 2e-8 mm.** Rounding one part's coordinates to 6
decimals already made the kernel call the pair an overlap. For cylinders the kernel forgives 1e-5. Whether customers'
files agree that well is the main open question, and I have no such files.

## (a) How a contact is meshed today, and why a spline pair is refused

The steps are the same for every kind of surface:

1. Each body is imprinted with the other, which cuts its faces at the contact's outline (`plc.rs`, `pieces`).
2. An interior point of each piece is classified against the other body. A piece on its boundary, with opposite normals,
   is a contact piece. Its area comes from the exact surface.
3. Before meshing, the cut faces are sampled (`sample.rs`). A contact piece is kept once, on the body that comes first.
   Both bodies use its triangles, so nothing has to match afterwards.
4. Edges that coincide exchange their samples, so that the faces round the contact close on both sides (`share`).

Only step 3's projection onto the surface depends on the kind. Planes are triangulated as facets. Cylinders, cones,
spheres and tori are projected in closed form. A free-form face is projected by the kernel's closest point. Free-form faces
that are not in a contact are meshed this way today.

The refusal stands apart from these steps, in two places:

- `features.rs`, after the contacts are found: a contact with a `bspline` or `other` face is refused
  `CAD_MESH_UNSUPPORTED`, `contact`, unless one body is a region cut from the other (version 16 section 6.3);
- `placement.rs`, for assemblies: the same condition, without the exception for regions.

Version 6 section 8 made the rule. Version 16 lifted it for regions, whose two faces come from one kernel operation.

For the analytic kinds nothing measures how far the kept triangles lie from the *other* body's face. The kernel's
touching band bounds it, 1e-5 for a cylinder (below). Assemblies do measure it, for planes and cylinders only
(`separation`, limit 1e-9 of the largest body).

## What was measured with the condition off

A 20 x 20 x 4 block with a hole of a spline outline (four cubic arcs, no circle), and a separately imported part standing
2 mm deep in it. The hole is cut with a second import, so the two walls are independent faces.

| Case | Result | Contact points off part / off hole |
|---|---|---|
| same patches, h 2 | meshes, area 56.593542 | 1.6e-15 / 1.6e-15 |
| part written in degree 4, the same shape | meshes, same area | 9.9e-16 / 1.6e-15 |
| part split into 8 patches, hole 4 | meshes, same area | 1.1e-15 / 9.9e-16 |
| hole split into 8 patches, part 4 | meshes, same area | 9.9e-16 / 1.2e-15 |
| two solids on one doubly curved bicubic face, h 4, 2, 1 | meshes, area 403.247936 | 3.6e-15 off the patch's height |

Heat, solved by the product's own route, 10 K across the block:

| Case | Flow | Exact |
|---|---|---|
| spline hole filled flush, one conductivity, h 2 and h 1 | 0.400000000000008 W, 0.400000000000003 W | 0.4 W |
| the same with the degree 4 part, and with the 8-patch part | 0.400000000000007 W, 0.399999999999995 W | 0.4 W |
| the doubly curved face, one conductivity, h 2 and h 1 | 3.99999999999998 W, twice | 4 W |

The two bodies' volumes on the doubly curved face add up to 4000 mm3, the block's.

**The two faces a little apart.** The part's outline is made larger (+) or smaller (-) by the amount given. The cylinder
rows are today's product, a pin of radius 3 in a hole of radius 3:

| Difference | Spline pair | Cylinder pair |
|---|---|---|
| 0, +-1e-8, +2e-8 | meshes | meshes (0, +1e-8) |
| +-3e-8, +-5e-8 | refused `surface` | not measured |
| +1e-7 to +1e-3 | refused `overlap` | meshes up to 9e-6; `overlap` at 2e-5 |
| -1e-7, -2e-7 | refused `surface` | meshes (-1e-7) |
| -1e-6 to -1e-2 | refused `gap` by the server | meshes to -9e-6; `gap` at -2e-5 and -1e-3 |

The part's coordinates rounded as a file with fewer digits would have them: 12, 9 and 7 decimals mesh, 6 decimals are
refused `overlap`, 4 decimals leave the wall out of the contact (a gap in the worker's reply; the server's gap check was
not run on that one).

So no difference tried gave a wrong mesh silently. From 3e-8 up each was refused, though not always by a helpful name.

## (b) The smallest rule

A contact with a free-form face is meshed when all of these hold. Otherwise it is refused as today (`contact`, with the two
bodies), plus `params.cause`:

1. **The same area on both sides.** The pieces found on each body add up to the same area to 1e-6 of it. Cause `area`.
2. **Every contact point on both faces.** Each vertex of the contact's triangles lies within a limit of the other body's
   face, measured by the kernel's closest point on that face. Cause `distance`, with the largest distance and the face.
   Proposed limit: 1e-6 of the larger body, at least 1e-6 mm, the tolerance the worker already uses to say which face a
   point lies on. Assemblies keep their own, tighter limit.

The triangles stay those of the first body, as for every other kind. Two exact surfaces that agree at the vertices can still
differ between them, so the second check should also take each triangle's centre, moved onto the first face.

An assembly needs the same change in `placement.rs`, where `separation` gives nothing for free-form faces today.

## (c) What must stay refused

- two free-form faces that differ by more than the limit, or that the kernel reads as overlapping or apart;
- a free-form face against an analytic one (a spline that imitates a cylinder in a true cylindrical hole): not tried here;
  it should stay refused until it is;
- a contact whose imprint fails, or whose two sides have different areas;
- everything refused today for another reason (`overlap`, `gap`, `surface`).

Closing a gap of 1e-6 or more by moving one face onto the other changes the customer's geometry. That is another feature and
is not proposed.

## (d) Tests with answers known without our code

1. The spline outline's area and perimeter by integrating its cubics: the foot 22.3476 exactly, the wall the perimeter
   17.122971225 times the depth 2, together 56.593542451. The worker's figure above is this one to the 6 decimals shown.
2. Hole filled flush, one conductivity: 0.4 W to 1e-12, at two sizes, for equal patches, a raised degree and split patches.
3. The doubly curved face, one conductivity: 4 W to 1e-12, and the volumes adding up to 4000 mm3.
4. The same two models under uniform strain: the stress is uniform and known. Not run yet.
5. Two conductivities on a surface with a closed answer: a spline that is exactly a cylinder (rational quadratic arcs), against
   the analytic cylinder's series solution. Not run yet.
6. Every contact vertex on both outlines, by Newton's method in the test, to 1e-12.
7. The part larger or smaller by 3e-8, 1e-6, 1e-4 and 1e-2: refused, each by its name.
8. The two bodies in the other order, and the pair turned by an odd angle: the same areas and the same flow.
9. The same as an assembly of two parts, in place and moved by a placement.
10. Second-order curved elements on the contact (version 16 section 17): not tried, and may need its own rule.

## (e) Work and risk

**Work.** The rule in `features.rs`, the check in `sample.rs`, the assembly's side in `placement.rs`, the texts in both
languages, and the tests above. For me this is about 2 to 4 hours, most of it waiting for the full CAD test runs (about an
hour each on this machine). The contract needs a decision first: the two causes and the limit.

**Risk to today's meshes: none expected, and easy to show.** The new code runs only for contacts that are refused today, so
the recorded requests must stay the same to the byte. A few recorded refusals of this kind may turn into meshes; they have
to be listed one by one.

**Other risks.**

- Customers may see little of it if their files do not agree to 2e-8. Two or three real assemblies with a potted or pressed
  free-form part would settle that before any code is written.
- `overlap` or `surface` for faces 1e-7 apart sends the user the wrong way. A clearer text could help more people than
  the feature itself.
- Time: 72 such parts in one board took 42 s to replay before any mesh. Many free-form contacts can run into the time limit.

## Not covered

Assemblies, second-order elements, structural and coupled solves, partly overlapping free-form faces other than in depth,
closed (periodic) spline faces, and real customer files.
