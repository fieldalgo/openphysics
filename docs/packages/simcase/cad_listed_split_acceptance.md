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
`OPENPHYSICS_LISTED_SPLIT_DIGEST=1` LS4's six records were bit for bit main's.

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

## The contact corpus after this fix

Two registered contact cases expect a refusal because of this defect: CT29 (a wall and a block in contact, both bonded
to the left-out floor along the edge they share) and CT33 (P in contact with S, Q bonded to S, a left-out bridge across
P and Q) expect `CAD_STRUCTURE` reason `contact_shared_edge`. They stay as they are in the contact corpus. Once this
fix lands, the node split no longer joins listed bodies through a left-out one, and both must solve instead: CT29's
contact then holds the wall and the block apart as any pair in contact, and CT33's P and S are no longer one mesh.
Their expectations change then, in a separate commit with the old value.
