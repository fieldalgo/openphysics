# Contact on matched faces, bodies held by supports and contacts

**English** | [한국어](../../locales/ko/pages/packages/galerkin/matched_contact3d.md)

`galerkin.matched_contact3d.solve_matched_contact_3d` solves small-strain contact without friction between
tetrahedral elastic bodies whose contact faces match node for node, with four-node or ten-node elements. A CAD mesh of touching parts, split along their
contact, has such faces. A body needs no supports of its own where its contacts hold it: a block resting on a held
floor needs only what stops it sliding and turning. The solver checks before the solve that the supports and contacts
together hold the bodies and that pressures can balance the load, and after the solve that the final contact leaves
no body loose. A failed check raises `ContactHoldingError`, naming the motion left free.

For meshes that do not match, or a rigid surface, use [contact3d](contact3d.md). There every body must be held by its
own supports.

```python
import numpy as np
from galerkin.contact3d import ContactPair3D, ElasticBody3D
from galerkin.matched_contact3d import solve_matched_contact_3d
from galerkin.mesh3d import Mesh3D, box_mesh

def block(z, cells):
    m = box_mesh(1.0, 1.0, 1.0, 3, 3, cells)
    return Mesh3D(m.nodes + (0.0, 0.0, z), m.tets, tagged_faces=m.tagged_faces)

def held(mesh, *pairs):
    return {(int(node), axis): 0.0 for tag, axis in pairs for node in np.unique(mesh.tagged_faces[tag])}

floor, top = block(0.0, 2), block(1.0, 3)
bodies = [ElasticBody3D(floor, youngs_modulus=2e11, poisson_ratio=0.3,
                        prescribed_displacement=held(floor, ("x0", 0), ("y0", 1), ("z0", 2))),
          # held only at its sides: the contact holds it along z
          ElasticBody3D(top, youngs_modulus=2e11, poisson_ratio=0.3,
                        prescribed_displacement=held(top, ("x0", 0), ("y0", 1)),
                        traction={"z1": (0.0, 0.0, -1e6)})]
result = solve_matched_contact_3d(bodies, [ContactPair3D((1, "z0"), (0, "z1"))])
result.contact[0].contact_pressure      # Pa at the slave vertices: 1e6 at every vertex
result.contact[0].normal_force          # N
```

## Inputs

- `bodies`: `ElasticBody3D` records, as for [contact3d](contact3d.md). The body's mesh sets the element order: a
  `Mesh3D` is solved with four-node tetrahedra, a `QuadraticMesh3D` or a `CurvedMesh3D` (edge nodes on the curved
  faces) with ten-node ones; a body in no pair has its supports checked on its vertices, as `solve_elasticity_3d`
  does. At both orders the pressure lies on the slave's vertices, linear between them. A body in a contact pair may have few or no
  prescribed displacements; a body in no pair must be held by its own. Every body in a pair must be one connected
  piece.
- `contact_pairs`: `ContactPair3D(slave=(body, tag), master=(body, tag))` with `tagged_faces` tags of two different
  bodies. The two tags must hold the same faces: each slave face node (edge nodes included at second order) within
  `MATCH` (1e-9) of the bodies' size of a master face node, face for face. Otherwise the call is refused. The slave's faces must be wound outward, as
  `tagged_faces` are.
- `before_factorization`: `None` or `callable(unknowns)`, asked when some body has ten-node elements, right before
  the contact's matrix would be factored, for a caller that must know its memory first, as `solve_elasticity_3d` asks
  it. `False`: nothing is factored. Each active set's displacement and pressures are then found together by MINRES on
  the saddle system of the set (the stiffness with only the set's rows added, and their gaps), preconditioned by the
  two-level cycle of the second-order structural solve built for the set (optional dependency `galerkin[amg]`) and by
  W/r on the pressures; the last set's answer is corrected on its true residuals until equilibrium and gaps are within
  1e-11. On the CAD plates at 301,635 unknowns (both plates held, part of the face open) and 314,309 (the upper plate
  held along z by the contact alone) it gave the sets of the solve by factor or nested iteration, the pressures within
  1.5e-10 and 1.7e-9 of theirs, in 121 s (8 sets, 252 MINRES steps) and 447 s (20 sets, 1,019 steps) on one thread and
  at most 3.0 GB, where the factor took 11.0 GB and, on the first, 309 s. Any other answer factors, to the same bits as without it. With four-node elements only it is not asked.
- `duration`: `None` (no limit) or the seconds from the call after which the solve stops itself, between the solves
  with the contact's matrix and between their MINRES steps; a factorization under way runs to its
  end. It raises `ContactTimeLimitError` with `duration` (the seconds used), `sets` (the active sets begun),
  `inner_solves`, `inner_iterations`, `set_size` (the contact vertices of the set being solved) and `history` (the
  sets tried). A solve that ends in time is the same, to the bit, as without it.
- `normals`: `None` or one entry per pair, `None` or `callable(points (Q, 3), facet_normals (Q, 3)) -> (Q, 3)`. It
  gives the outward unit normal of the slave's surface, for instance a CAD face's own, at the quadrature points of the
  contact triangles. `None` takes the facet's normal. Each normal must be a unit vector within 1e-6 and point out of the
  slave body on the whole: for each pair, the normals times the faces' normals weighed by the area must sum to more
  than 0, else the call is refused. It is not checked at each point: a sliver triangle turned past a right angle from
  the surface, as near a cone's apex, keeps the surface's normal, which is right there. A callable with a true `takes_faces` attribute is also given `faces=` (Q,): each
  point's slave face, an index into the slave tag's `tagged_faces` rows, so that a caller whose contact spans several
  surfaces gives each point the normal of the surface its face lies on, without finding the point again.

## Equations

With `n` the slave's outward normal, `ψ_i` the hat of slave vertex `i` and `G` the matrix of the weighted gaps:

```text
g_i = ∫ ψ_i (u_master − u_slave) · n dA,   K u = f + Gᵀ p,   g ≥ 0,  p ≥ 0,  p_i g_i = 0
```

The pressure `p` is linear on the slave faces, at their vertices, compressive positive; `u` is linear or quadratic
with the elements, and the faces' geometry follows their nodes (isoparametric), so a `CurvedMesh3D`'s faces are
curved. A `CurvedMesh3D` body is integrated with a conical product rule of 27 points exact to degree 5
(`VOLUME_RULE_N` 3) for its stiffness, loads, stresses and forces, where `galerkin.elasticity3d` takes 8 points exact to
degree 3: on coarse curved elements under a contact, det J times a product of gradients is more than a cubic. The gap
starts at zero, and
the pairs and normals are those of the unloaded shape (small sliding). Over a curved face the gap is weighed with the
caller's normal at each quadrature point, so a round pin turning in its hole is found free. With the facet normal it
would look held: on an uneven mesh its smallest singular value in the holding check was 0.0025 to 0.046 of the largest.

## Holding the bodies

The check takes the rigid motions of all the bodies in contact pairs at once, six per body, less those that its own
supports stop. A set of motions is left free when it moves no supported component and no contact vertex along its
normal relative to the other side.

| When | Check | `ContactHoldingError.reason` |
|---|---|---|
| before the solve | every contact vertex counts as pressing; a free motion is one whose singular value is at most `FREE` (1e-9) of the largest | `"free"` |
| before the solve | pressures `p ≥ 0` that balance the load over the motions the supports leave free, a linear programme | `"lifts"` |
| after the solve | pressing vertices hold both ways, touching vertices hold one way (closing), open vertices hold nothing | `"unfixed"` |

A vertex presses when its pressure is above `PRESS` (1e-9) of the largest, and touches when its gap is at most
`TOUCH` (1e-9) of the largest displacement. So a block that fits between two walls, pressed down only, is held even
when neither wall presses: moving it toward a wall closes that wall's gap. A block beside one wall, with no sideways
load, is not held (`"unfixed"`, `one_way` true).

`ContactHoldingError.free` (k, bodies, 6) is a basis of the motions left free: per body a translation (per unit) and a
rotation (rad) about its volume centroid (`centroids`, m), the rows in reduced row echelon form in body order. The
elimination compares rotations times the body's size with translations, and takes a component below `ROUND` (1e-6)
of its row's largest as zero: a pin that turns about its axis, a hair off its mesh's centroid, gives one rotation. For
`"lifts"` it is the motion along which the load does positive work and which closes no contact vertex (the relative
normal motion at each vertex is not negative), the programme's certificate, with its sense kept (its first nonzero
component positive in size, not in sign).
For `"unfixed"` with `one_way` true it is
likewise the one motion that is free one way, in that sense: it closes no contact vertex and opens one. `bodies` lists the bodies that move in any row. Two blocks held only at their sides give one row, both moving along z;
a block on a plate with no supports gives three rows, its translations along x and y and its turn about z.

## Solution

The primal-dual active set, started from every vertex pressed. One Cholesky factor of `K + r Gᵀ W⁻¹ G` serves every
set (`W` the vertices' areas, `r` the mean diagonal of the stiffness at the touched components over the median area).
The pressures of a set are found by GMRES, one solve with that factor per step: passing sets to `ROUGH` (1e-4), the
last to `TOLERANCE` (1e-11). Off the set the variable is the scaled gap, so a vertex enters the set when its gap turns
negative and leaves when its pressure does. The matrix is positive definite whenever the supports and every contact
pressed hold the bodies, which the check before the solve ensures. Where the sets would not settle (a set that repeats,
a set whose pressures GMRES does not converge, or `SET_LIMIT` (200) sets passed), `K` is regular on the free
components (bodies held by their supports) and the contact has at most `finish_rows` rows (`FINISH_ROWS`, 2,000, or
fewer where the caller says so), the set of the least energy is taken once: the contact rows' own matrix
`A = G S⁻¹ Gᵀ` (one solve with the factor per row), from it `M = G K⁻¹ Gᵀ` and the pressures `λ ≥ 0` of the least
`½ λᵀ M λ + qᵀ λ` by Lawson and Hanson's active-set method, started from the positive part of the last set's own
pressures. Where every sign of that set is right to the same tolerance as a set's, it is the answer, without GMRES;
otherwise it is solved as the others, with `FINISH_SETS` (20) more sets. Otherwise, or where the dense algebra fails,
it raises `ContactConvergenceError` with the sets tried. Before that point nothing of it runs, so a solve that settles
runs as it did. Its dense arrays take about `40 n²` bytes; on a held pair of blocks it took 0.4, 1.9, 10.1 and 15.0 s
at 441, 961, 1,681 and 1,936 rows. After the least-energy set only, a vertex whose own normal components and its
twin's are prescribed, with its own gap below `-TOUCH` of the largest displacement (the supports hold the two sides
into each other), raises `ContactConvergenceError` with the pair's index as `pair` and the overlap (m) as `depth`. The MINRES route (where `before_factorization` answered `False`) does not take it. Measured on CAD meshes of
two plates: held by their supports they settled in 6 or 7 sets up to 14,117 contact vertices; with the upper plate held
along z by the contact alone, pressed off its middle, in 15 sets at 1,347 vertices, 19 at 4,115 and 61 at 14,117 (about
45 minutes on one thread), each with the right answer. A large contact that alone holds a body can take tens of sets.

The weight `r` is multiplied by `CONTACT_HELD_WEIGHT` (0.1) when the holding check finds a rigid motion that only the
contact holds, and left as it is otherwise, so the solves of bodies held by their supports do not change. The measured
reason: the open vertices' rows of the pressures' operator have their smallest eigenvalue near 7e-4 / r (relative),
the pressing rows near 0.1 r. On the plate held along z by the contact alone, r times 0.1 took 29 GMRES solves per set
at 4,115 contact vertices against 69 (99 s against 258 s), and 2,120 solves in 1,461 s at 14,117 against 4,842 in about
45 minutes, with the same sets; the answer at 14,117 holds equilibrium, the signs and the gaps to 1e-11. On the same
plates held by their supports r times 0.1 would take 231 solves against 122. Each set's GMRES starts from the last
set's pressures: started cold from the final set at r times 1, it did not converge in 600 steps on 14,117 vertices.

## Results

`MatchedContact3DResult` holds, per body, the displacement (N, 3) m, the strain and stress (T, 3, 3), the applied
load, the reaction at the prescribed components and the nodal contact force, (N, 3) N. It also holds `contact`, one
`MatchedContactSurface3DResult` per pair, `iterations` and `complementarity_residual`, max |p_i g_i| in N m;
`factorized` tells whether the contact's matrix was factored (`False` after `before_factorization` answered `False`)
and `inner_iterations` counts the MINRES steps of its solves over all sets (0 when factored).

| Field | Unit | Meaning |
|---|---|---|
| `nodes`, `coordinates` | —, m | the slave vertices of the pair's faces |
| `contact_pressure` | Pa | at each slave vertex, compressive positive |
| `weighted_gap`, `gap` | m³, m | g_i and g_i / ∫ψ_i, after deformation |
| `pressing`, `touching` | — | per vertex, as above |
| `contact_force` | N | (3,), the force on the slave body, −∫ p n dA |
| `normal_force` | N | ∫ p dA |
| `contact_area`, `paired_area` | m² | the slave area where the linear pressure is positive; the area of the pair's faces |

## Normals of CAD faces

A pair's `normals` entry is best given in closed form from the CAD surface a face lies on (the CAD server does so
from its kernel's values). For a free-form face, one function gives it from what a CAD mesh holds:

- `patch_normals(nodes)` takes per contact triangle (F, 6, 3) its three vertices and the points of its edges 01, 12
  and 20, and gives at each point the normal of the quadratic triangle that holds it. It is second order, not exact:
  2.0e-3 rad at a size of 1 mm and 5.0e-4 rad at 0.5 mm on a CAD mesh.

**Limit.** A face whose normals are only approximate, such as a free-form face fitted by `patch_normals`, can make a
motion that it leaves free look held: the holding check sees a singular value of the order of the normals' error, far
above `FREE`. Measured on the round pin of the tests with normals turned by up to 1e-6, 1e-4 and 1e-3 rad: the check
passed; at 1e-6 the pressures' GMRES did not converge (`ContactConvergenceError`); at 1e-4 and 1e-3 the solve ended
with the pin turned by 0.05 and 0.005 rad though no load turned it, and by 18.7 rad under a load that did. Neither is a
clean refusal. A free-form surface of revolution held only by its contact is such a case.

## Warnings

`CoarseContactWarning` and `ContactPressureWarning` (of `galerkin.contact3d`): a pressing patch judged by the rules of
`galerkin.contact3d`, on the pressing vertices after the solve: fewer than 3 slave vertices across, fewer than 3
elements from its middle to its edge, or less than 1 element below it to half its width, and its force can be off
(`CoarseContactWarning`); 3 to 6 elements to its edge, fewer than 2 below it, or a largest pressure more than 12 %
above the mean around its vertex, and its largest pressure is not right (`ContactPressureWarning`). The rules are one
function, `patch_warnings` in `galerkin._contact_patch`, that `galerkin.contact3d` and `galerkin.contact2d` use too. A
patch that covers the whole face gives neither. No contact can be missed here, since the pairs coincide vertex for
vertex from the start, so there is no `MissedContactWarning`.

`CurvedContactWarning`: a pair whose normals differ from its facets' by more than `CURVED` (1e-6 rad) lies on a curved
face. Solved with first-order elements, its vertex pressures are rough there. On a core in a ring under outside
pressure they were 19 to 21 % off Lamé's pressure with 32 segments round the circle, where second-order elements were
within 1.4 to 1.7 % with straight edges. The total force and the contact area can be trusted.

## Validation

`tests/galerkin/test_matched_contact3d.py`, against closed values (1e-9 relative):

- a uniform compression of two stacked blocks: every vertex pressure, the displacement and the stress exact, with
  either side as the slave;
- two blocks pulled apart: no force, the gap the imposed displacement, no stress;
- two materials in series with ν = 0: the approach `p (H₁/E₁ + H₂/E₂)`;
- holding: two blocks held only at their sides (one free motion, both along z), three on a held floor (each contact
  carries the load), a block on a plate (free to slide and turn; held by two symmetry planes), a block pulled off
  (`"lifts"`);
- a block between two walls (held at ν = 0 with the walls touching and not pressing, and at ν = 0.3 with both
  pressing), beside one wall (`"unfixed"`, one way), with a sideways load away from it (`"lifts"`) and toward it (the
  wall's force equal to the load);
- a round pin in a ring, with the true normal of the cylinder: free to turn about its axis (`"free"`, one rotation
  of the pin); held against turning and pushed sideways, solved with `CurvedContactWarning`, part of the contact
  open and the contact force across equal to the push;
- a block resting on part of its base, pressed inside it (the total contact force equal to the load and its centre at
  the load's) and outside it (`"lifts"`, turning);
- what a CAD structural study passes: a body made of two bonded regions of different moduli (three layers in series),
  weight given per tetrahedron with two densities (the contact force equal to the weight), a block in a corner on
  two pairs whose common edge lies on both contact areas (every pressure equal to the load, the stress uniform), one
  pair on two separate faces, and a body in no pair held by its own supports (the answer of `solve_elasticity_3d`);
- second order: the uniform compression exact with ten-node elements (pressures at the vertices), two materials in
  series, the free motion of two blocks held at their sides, and a curved core in a ring (`CurvedMesh3D`, the
  cylinder's true normal, 32 edges round the circle) within 5 % of Lamé's pressure at every vertex (0.29 % measured),
  with no warning; `solve_frictionless_contact_3d` still refuses ten-node bodies;
- bodies held by their own supports, part of the contact open: the pressures and displacements of
  `solve_frictionless_contact_3d` on the same mesh within 1e-8.

## Limits

At second order the factor takes much memory (11 GB at 301,635 unknowns); `before_factorization` turns to the
saddle solve by MINRES, which fits in a fifth of it and takes longer. No friction, large sliding, thermal strain, self contact, or faces that do
not touch at the start. A body whose pieces meet only along a line is taken as one rigid piece by the holding check.
