# CAD studies listing bodies: bodies joined through a left-out body (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_listed_split_acceptance.md)

[CAD document version 16](cad_document_v16.md) · [Validation](../../validation/index.md)

## Status and scope

A study that lists its bodies (version 16 section 18) solves on those bodies only. Where two listed bodies that are
not bonded to each other are each bonded to a body the study leaves out, and meet it along an edge or at a point
where they also meet each other, today's server solves them joined there: the node split is the whole model's
(version 6 section 8), so the mesh keeps the nodes they share with the left-out body, and the two are solved as if
tied at that edge or point. The user asked for this to be fixed on 2027-01-02. The cases below were registered before
the fix, against main `60abc01fa7`, with the worker built from that commit. All six are wired: they passed on the fix,
the listed re-split (claude/cad24-listed-split `52acc03815`), on 2027-01-02, LS6 within 1e-10 in every check, and with
`OPENPHYSICS_LISTED_SPLIT_DIGEST=1` LS4's six records were bit for bit main's. LS7 to LS9, [the wrapped pair](#the-wrapped-pair-ls7-to-ls9),
were registered before their own fix and are wired: they passed on it (claude/cad24-listed-split-3 `195acdf84b`).
LS10, [a listed thermo-structural study on a coarse mesh](#a-listed-thermo-structural-study-on-a-coarse-mesh-ls10),
was registered before its fix and is wired: it passed on the fix.

The corpus is [`tests/simcase/cad_listed_split_cases.json`](../../../tests/simcase/cad_listed_split_cases.json),
written by [`cad_listed_split_values.py`](../../../tests/simcase/cad_listed_split_values.py).
[`test_cad_listed_split_corpus.py`](../../../tests/simcase/test_cad_listed_split_corpus.py) checks that the file is
what its builder writes and that the gates follow from the stored measurements. The runner
[`test_cad_listed_split_runner.py`](../../../tests/simcase/test_cad_listed_split_runner.py) has one `test_case[<ID>]`
per case, runs the studies through Studio's study runs and prints every value it judges. Like the other CAD runners it
is skipped without the pinned CAD worker and the compiled mesher, and a skip is not a pass; registered cases run only
with `OPENPHYSICS_LISTED_SPLIT_RUN_REGISTERED=1`.

## References

- **Closed forms.** A held body that carries no load and is not joined to a loaded one does not move (LS3, LS5); two
  like bodies not joined have each natural frequency twice (LS2).
- **One block alone.** The same block, held and loaded the same way, run in the same case at the same size and order:
  a listed block whose neighbours are not joined to it must behave as it does (LS1, LS2). Its own change from h 2.5 to
  1.25 mm gives the gate: twice it, at least 1 %.
- **An independent solver.** [`cad_structure_reference.py`](../../../tests/simcase/cad_structure_reference.py) on the
  block alone, structured meshes of 4k x 4k x 2k hexahedra split in six, k = 1, 2, 4 (and 8 at order 1): strain energy
  1.01715e-5, 1.39008e-5, 1.59686e-5 and 1.67399e-5 J at order 1, 1.64869e-5, 1.69081e-5 and 1.70395e-5 J at order 2.
  The gate against the converged order 2 value is twice the solver's change from k = 1 to 2 at the run's order.
- **Each body listed alone.** On the same model the mesh is the same, so a study listing bodies not joined to each
  other must give, body by body, what the study listing that body alone gives, at rounding (LS6): it does not depend on
  the mesh size or the order, and it is the sharpest check of the fix.
- **Main's records.** For the studies the defect does not touch (LS4), each listed body's strain energy and the
  largest displacement within 1e-10, and with `OPENPHYSICS_LISTED_SPLIT_DIGEST=1` the record's field and values bit for
  bit (sha256 of their canonical JSON; two runs on main gave the same digests).

## Cases

| Case | Status | Title | Expected | On main 60abc01fa7 (before the fix) |
|---|---|---|---|---|
| LS1 | wired | Two blocks side by side on a plate, not bonded to each other, the plate left out: each as one block alone | A steel plate S (body3, 20 x 10 x 5 mm) with two steel blocks side by side on it, P (body8, x 0 to 10 mm) and Q (body12, x 10 to 20 mm), 10 x 10 x 5 mm each; P and Q separated, each bonded to S; a structural study of P and Q only (bodies), the plate left out; P's face at x = 0 and Q's at x = 20 mm held, 1 MPa on both tops; order 1, 2 and 2 curved at h 2.5 mm. Left out, S holds nothing, so each block is one block held at one end and loaded on its top: each block's strain energy within the gate of one block alone run at the same h and order (twice that run's own change from h 2.5 to 1.25 mm: 33.4 %, 3.25 %, 3.25 %), and within the gate of the independent solver's converged value 1.70395e-5 J (order 2 at 8 x 8 x 4 hexahedra; twice its change from h 2.5 to 1.25 mm at the run's order: 53.7 % at order 1, 4.99 % at order 2). The block alone's two sizes are run first, in the case, so the basis of the gate is printed with it. | Fails at order 2: each block's energy 21.9 % under the block alone's (gate 3.25 %) and 23.5 % under the reference (gate 4.99 %), the same with curved elements; order 1 passes its wide gates (24.3 % and 44.3 %, gates 33.4 % and 53.7 %). |
| LS2 | wired | The same two blocks' natural frequencies: each of one block's, twice | LS1's pair and supports without the load: a modes study of P and Q only, six modes, order 1 and 2 at h 2.5 mm; the block alone held at one end, three modes, at h 2.5 and 1.25 mm. Two like blocks not joined: modes 1 and 2 are the block's first, 3 and 4 its second, 5 and 6 its third, each within twice the block alone's own change from h 2.5 to 1.25 mm over its three modes (27.6 % at order 1, 1.75 % at order 2). | Fails 11 of 12: at order 2 the pair's six frequencies 42430, 56107, 64640, 79663, 90722 and 112613 Hz against the block's 35988, 53584 and 63777 Hz (pairs split by 18 % to 77 %); at order 1 all but mode 1. |
| LS3 | wired | Only one of the two blocks loaded: the other, held and unloaded, does not move | LS1's pair with the load on P's top only: Q, held at x = 20 mm, unloaded and not joined to P, does not move: the largest \|u\| on Q's vertices at most 1e-9 of the model's and Q's strain energy at most 1e-15 of the total (rounding), order 1, 2 and 2 curved at h 2.5 mm. | Fails at every order: Q moves up to 1.71e-7 m of the model's 2.18e-7 m (order 1) and 2.40e-7 of 3.17e-7 m (order 2), and carries 24 % and 22 % of the strain energy. |
| LS4 | wired | What must not change: a stack that shares no edge, every body listed, two bonded blocks | Studies the defect does not touch, which must keep main's records: three blocks stacked (body3 at the bottom, left out; body8 held on its side, 1 MPa on body12's top), no two listed bodies meeting where they meet the left-out one; LS1's pair with every body listed (the plate's bottom held); and LS1's pair bonded to each other, the plate left out; order 1 and 2 at h 2.5 mm. Each listed body's strain energy and the largest \|u\| equal main 60abc01fa7's within 1e-10 (what separates BLAS kernels); with OPENPHYSICS_LISTED_SPLIT_DIGEST=1, on the machine and kernel the digests were taken on, the record's field and values are bit for bit main's (sha256 of their canonical JSON). | Passes on main (its digests are main's; two runs gave the same digests). |
| LS5 | wired | Two blocks that meet at one point, each bonded to the left-out plate: the unloaded one does not move | A steel plate S (body3, 20 x 20 x 5 mm), P (body8) on its top at x 10 to 20, y 10 to 20 mm, and Q (body12) beside it at x 20 to 30, y 0 to 10 mm, z 0 to 5 mm: P and Q meet at one point, (20, 10, 5) mm, each bonded to S; a structural study of P and Q only; P held at x = 10 mm and loaded by 1 MPa on its top, Q held at x = 30 mm and unloaded: Q does not move (as LS3), order 1, 2 and 2 curved at h 2.5 mm. | Fails at every order: Q moves up to 2.55e-7 m of 4.54e-7 m (order 1) and 3.63e-7 of 6.83e-7 m (order 2), carrying 12 % and 8 % of the strain energy. |
| LS6 | wired | The listed bodies against each listed alone on the same model: equal at rounding | On the same model, so on the same mesh, a study listing bodies not joined to each other must give, body by body, what the study listing that body alone gives: each body's displacement at every node (vertices and, at order 2, edge nodes, matched by place), its von Mises stress in every tetrahedron, its strain energy and the reaction of each support on it, within 1e-10 of the largest (rounding); neither the mesh size nor the order enters. Each block is held at its outer face and loaded by 1 MPa on its top, each with a condition of its own (a condition on listed and left-out bodies is refused, version 16 section 18.4); order 1, 2 and 2 curved at h 2.5 mm. Three layouts: LS1's pair; LS5's blocks meeting at one point; and four blocks on a 20 x 20 mm plate, neighbours separated, all four meeting along one vertical edge and at one point on the plate, the plate left out. And LS1's pair's natural frequencies at order 1 and 2: the six of the pair are the three of P alone and the three of Q alone together, each within 1e-10, or 100 times the records' relative_rounding where that is larger. | Fails 108 checks, at every order and layout; every body's tetrahedra, vertices and edge nodes match those of the study listing it alone. LS1's pair, order 2: displacement off by 3.2e-7 of 7.5e-7 m, energy 21.6 % under, the held face's reaction (-37.7, 0.0, 100.0) N against (0, 0, 100) N; LS5's point, order 1: 1.4e-8 of 5.3e-7 m; the four blocks, order 1: 2.1e-7 of 5.3e-7 m; the frequencies 17.5 % to 77.6 % off. |

## The wrapped pair (LS7 to LS9)

Two blocks separated from each other and both bonded to a third body that wraps them on two sides, so that the face
the pair share meets the third body along two of its edges. The study lists no bodies. On main `bceb81a425` the split
leaves a triangle in the corner of that face whose three nodes are all the third body's, and heat, structural and
modes runs end with `CAD_HEAT` "tetrahedral mesh contract violated" at most mesh sizes. The coordinator asked for these
cases on 2027-01-02; they were registered before the fix, against main `bceb81a425` with the worker built from
`60abc01fa7` (its worker sources are unchanged since), and wired once the fix, claude/cad24-listed-split-3
`195acdf84b`, passed all three: every run within its gates, the temperature difference 4.2 % (h 4 mm), 1.4 % and
0.31 % off, the opening 37.4 % and 5.8 % under, the energy 29.7 % and 4.1 % under, the frequencies at most 22.0 % and
2.0 % off, and every mesh holding the corner triangle.

**Reference.** [`cad_separated_reference.py`](../../../tests/simcase/cad_separated_reference.py) solves the same layout
independently: the three bodies fill a box 15 x 10 x 10 mm, meshed as structured 3k x 2k x 2k hexahedra split in six
(h = 5 / k mm, k = 1, 2, 4, 6), at order 1 and 2. Separated, the nodes of the pair's shared face are doubled except on
its two edges on the third body, so the pair meet only through it; bonded, no node is doubled. The cases judge the
volume mean temperature of one block minus the other's, the mean opening of their shared face, the model's strain
energy and the six lowest natural frequencies against its finest mesh (order 2, k = 6). Each gate is twice the
reference's own relative change from h 2.5 to 1.25 mm (from 5 to 2.5 mm for the run at h 4 mm) at the run's order, at
least 1 %. The opening and the energy converge slowly, the edges where the split face ends being singular, so their
gates are wide at order 1; the corpus test checks that the separated and bonded gates stay apart for the temperature
difference, the opening and the energy at both orders and for the pair's modes 4 and 5 at order 2, so a run that solves
the pair as bonded cannot pass. Whether the corner triangle forms depends on how the mesh cuts the corner, not on the
size alone, so every run checks that its own mesh holds one: a triangle of the shared face, on each block, whose three
nodes are all nodes of the third body (`corner_triangle`).

| Case | Status | Title | Expected | On main bceb81a425 (before the fix) |
|---|---|---|---|---|
| LS7 | wired | Two separated blocks wrapped by a third on two sides: steady heat through the third only | A steel block P (body3, x 0 to 10, y 0 to 5, z 0 to 5 mm) and a steel block Q (body8, y 5 to 10 mm) side by side, separated from each other (the interface listed as (Q, P)), and a steel body E (body12) that wraps both: a slab z 5 to 10 mm over x 0 to 15 mm and a block x 10 to 15 mm under it, bonded to both, so P and Q meet E along the two edges x = 10 mm and z = 5 mm of their shared face. No body list: every body is solved. On main bceb81a425 the split leaves a triangle in the corner of that face whose three nodes are all E's, and the run ends with CAD_HEAT (tetrahedral mesh contract violated): a heat run at h 20, 10, 7, 6, 4, 3, 2 and 1.5 mm (it solves at 5, 2.5 and 1.25 mm), and heat, structural and modes runs alike at h 2 mm. Whether that triangle forms depends on how the mesh cuts the corner, so every run first checks that its mesh holds it: on each block at least one triangle of the shared face whose three nodes are all nodes of E (main's mesh holds one on each side, 6.6 % of the face's area at h 4 mm and 1.0 % at h 2 mm). Steady heat, conductivity 10 W/m/K, P's face y = 0 at 400 K and Q's face y = 10 mm at 300 K, the rest insulated: order 1 at h 4 and 2 mm and order 2 at h 2 mm. Separated, heat passes from P to Q through E only: the volume mean temperature of P minus Q's within its gate of the independent solver's 64.2553 K (P and Q's shared face split but on its edges; order 2 at h 0.83 mm); each gate is twice the solver's own change at the run's order from h 2.5 to 1.25 mm (from 5 to 2.5 mm for the run at h 4 mm), at least 1 %: 3.3 % at order 1 (10.4 % at h 4 mm), 1 % at order 2. Bonded, the same runs give the solver's bonded 45.6533 K within 5.8 % (7.6 % at h 4 mm) and 2.3 %: the two answers' gates are far apart. | Every separated run refused, CAD_HEAT (tetrahedral mesh contract violated); the bonded runs pass: 48.790 K at h 4 mm (6.9 %, gate 7.6 %), 47.001 K (2.9 %, gate 5.8 %) and 45.869 K at order 2 (0.47 %, gate 2.3 %). At h 2.5 mm, a size main solves and not a run of the case, the separated difference is 63.265 K at order 1 (-1.5 %) and 64.140 K at order 2 (-0.18 %). |
| LS8 | wired | Two separated blocks wrapped by a third on two sides: pulled apart, they open | A steel block P (body3, x 0 to 10, y 0 to 5, z 0 to 5 mm) and a steel block Q (body8, y 5 to 10 mm) side by side, separated from each other (the interface listed as (Q, P)), and a steel body E (body12) that wraps both: a slab z 5 to 10 mm over x 0 to 15 mm and a block x 10 to 15 mm under it, bonded to both, so P and Q meet E along the two edges x = 10 mm and z = 5 mm of their shared face. No body list: every body is solved. On main bceb81a425 the split leaves a triangle in the corner of that face whose three nodes are all E's, and the run ends with CAD_HEAT (tetrahedral mesh contract violated): a heat run at h 20, 10, 7, 6, 4, 3, 2 and 1.5 mm (it solves at 5, 2.5 and 1.25 mm), and heat, structural and modes runs alike at h 2 mm. Whether that triangle forms depends on how the mesh cuts the corner, so every run first checks that its mesh holds it: on each block at least one triangle of the shared face whose three nodes are all nodes of E (main's mesh holds one on each side, 6.6 % of the face's area at h 4 mm and 1.0 % at h 2 mm). Linear statics, E's top (z = 10 mm) held, P's face y = 0 and Q's face y = 10 mm pulled outward by 1 MPa (a pressure of -1 MPa), order 1 and 2 at h 2 mm. Separated, the pair opens: the mean y displacement of Q's face y = 5 mm minus P's within its gate of the solver's 1.41246e-7 m, and the model's strain energy of its 4.35219e-6 J; gates as LS7's (the opening's edges are singular, so they are wide at order 1: opening 64.1 % and 16.9 %, energy 52.1 % and 12.4 %). Bonded, the opening is zero (at most 1e-9 of the largest \|u\|, the two faces being one) and the energy the solver's bonded 1.06594e-6 J within 20.5 % and 2.2 %. | Every separated run refused, CAD_HEAT; the bonded runs pass: opening 0.0 m (44 and 44 faces), energy 7.1 % under (gate 20.5 %) at order 1 and 0.38 % under (gate 2.2 %) at order 2. At h 2.5 mm (not a run of the case) separated: opening 42.7 % and 8.8 % under, energy 34.6 % and 6.3 % under. |
| LS9 | wired | Two separated blocks wrapped by a third on two sides: their natural frequencies | A steel block P (body3, x 0 to 10, y 0 to 5, z 0 to 5 mm) and a steel block Q (body8, y 5 to 10 mm) side by side, separated from each other (the interface listed as (Q, P)), and a steel body E (body12) that wraps both: a slab z 5 to 10 mm over x 0 to 15 mm and a block x 10 to 15 mm under it, bonded to both, so P and Q meet E along the two edges x = 10 mm and z = 5 mm of their shared face. No body list: every body is solved. On main bceb81a425 the split leaves a triangle in the corner of that face whose three nodes are all E's, and the run ends with CAD_HEAT (tetrahedral mesh contract violated): a heat run at h 20, 10, 7, 6, 4, 3, 2 and 1.5 mm (it solves at 5, 2.5 and 1.25 mm), and heat, structural and modes runs alike at h 2 mm. Whether that triangle forms depends on how the mesh cuts the corner, so every run first checks that its mesh holds it: on each block at least one triangle of the shared face whose three nodes are all nodes of E (main's mesh holds one on each side, 6.6 % of the face's area at h 4 mm and 1.0 % at h 2 mm). Natural frequencies, E's top held, six modes, order 1 and 2 at h 2 mm. Separated, each within its gate of the solver's 52245.4, 61962.4, 68519.5, 75219.1, 105231 and 128041 Hz (gates as LS7's, the largest over the six modes: 40.1 % at order 1, 6.5 % at order 2). Bonded, the solver's bonded 53895.0, 62009.4, 70049.9, 128011, 135679 and 138748 Hz within 18.3 % and 1.1 %: at order 2 modes 4 and 5, the pair's, lie far outside the other state's gates. | Every separated run refused, CAD_HEAT; the bonded runs pass, at most 7.8 % off at order 1 (gate 18.3 %) and 0.25 % at order 2 (gate 1.1 %). At h 2.5 mm (not a run of the case) separated: at most 27.0 % (mode 4) and 3.3 % off. |

## A listed thermo-structural study on a coarse mesh (LS10)

A thermo_structural study that lists its bodies solves its heat on the whole model's mesh and its structure on the
listed bodies' mesh. Where the heat's mesh is too coarse to part a separated pair (version 17 section 16), the heat run
warns with `W-SEPARATED-COARSE`, and the listed study must give the same warning. An independent review found it
missing; the case was registered before the fix, on claude/cad25-listed-split-cases `8f7fcdec8d`, and wired once the
fix passed it: the listed study then warns at h 12 mm at both orders with params.share 1.0, the share measured, and
not at h 1.25 mm. The threshold is
measured in the case, not taken from the server: the share of the pair's face on triangles the heat's mesh leaves
whole, by area, on the mesh of a steady heat run of the whole model at the same size.

| Case | Status | Title | Expected | On claude/cad25-listed-split-cases 8f7fcdec8d (before the fix) |
|---|---|---|---|---|
| LS10 | wired | A listed thermo-structural study whose heat the coarse mesh joins across a separated pair: the warning its heat run gives | Steel blocks P (body3, x 0 to 10, y 0 to 5 mm) and Q (body8, y 5 to 10 mm), z 0 to 5 mm, separated from each other, with a steel block at each end of their shared face bonded to both, R (body12, x -5 to 0 mm) and T (body16, x 10 to 15 mm), each y 0 to 10 mm: the face's edges x = 0 and 10 mm lie on R and T. P's face y = 0 at 400 K, Q's face y = 10 mm at 300 K, P's and Q's bottoms (z = 0) held; a thermo_structural study of P and Q only (bodies), reference 300 K, whose heat is solved on the whole model's mesh; order 1 and 2 at h 12 mm and order 1 at h 1.25 mm, each beside a steady heat run of the whole model at the same size (the same mesh). The share of the pair's face on triangles the heat's mesh leaves whole (all three nodes held to both blocks through R or T) is measured on the heat run's own mesh: on P's faces on y = 5 mm, those whose three nodes are also Q's, by area. At h 12 mm it must be above 10 % (the face's only nodes are its corners, on R and T) and at h 1.25 mm at most 10 %. Each run, the heat run's and the listed one's, must give W-SEPARATED-COARSE for ~body3|body8 exactly when that share is above 10 % (version 17 section 16), once, with params.share the measured share within 1e-9; and the listed study's heat must be the heat run's, each condition's heat rate within 1e-10. On claude/cad25-listed-split-cases 8f7fcdec8d the listed study gives no warning at h 12 mm, where its heat (8.75 W, against 5.10 W at h 1.25 mm) crosses the pair as if it were bonded; the heat run, and the study listing no bodies, give it. | Fails 2 checks: the listed study gives no W-SEPARATED-COARSE at h 12 mm at order 1 or 2, where the share is 100 % (2 of 2 faces); its heat equals the heat run's (8.75 W and 7.630 W, within 1e-10), the heat runs give the warning with params.share 1.0, and at h 1.25 mm the share is 0 (0 of 92 faces) and no run warns. |

## The contact corpus after this fix

Two contact cases were registered expecting a refusal that came from this defect: CT29 (a wall and a block in contact,
both bonded to the left-out floor along the edge they share) and CT33 (P in contact with S, Q bonded to S, a left-out
bridge across P and Q) expected `CAD_STRUCTURE` reason `contact_shared_edge`. With the fix the node split no longer
joins listed bodies through a left-out one, and their expectations were changed in a commit of their own, with the
old values: CT29 now solves (the fixed faces' reactions equal the load; the wall and the block are each held, so the
contact's own force is not gated), and CT33 is refused before the solve with `CAD_STRUCTURE_ANCHOR` reason
`contact_free`, naming body8 and its three free motions (translation along x and y and rotation about z through (5, 5,
7.5) mm): with the bridge's tie gone, P rests only on its frictionless contact with S. CT33b, registered with them,
holds P on its sides so that the same contact solves, its force equal to the load. All three are wired in the contact
corpus.
