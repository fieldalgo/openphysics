# Registration 3: an optional second solve in the plate and shell documents

2026-12-23. Follows the coordinator's decision D after registration 2 stopped at calibration. When this text was committed no
code of it existed and none of its new cases had been run. Base: 70b127c8.

## Known before, so not blind
60 pairs with n and 2n cells (C1, C2 with both cuts, H2, H3). The change between the two was at least 8.1 % whenever the error
at n was above 10 %, and at most 3.1 % whenever it was below 5 %. The limit below comes from this gap.

## The key
- `results.mesh_check: true` in `mechanics.plate2d` and `mechanics.shell3d`; false by default. Other types refuse it.
- A document of a curved shell (cylinder, sphere) that runs without it has one line in the summary and the log: the mesh was not
  checked, and how to ask. It is no warning and has no code. Plates and plane shells have no such line.

## Which second grid
1. Half the cells, when both counts are even, every point force stays on a vertex, and at least 2 cells remain along each side
   (at least 4 around a closed cylinder or sphere).
2. Otherwise twice the cells, when that is at most the documents' limit of 200,000 triangles.
3. Otherwise the document is refused at `results.mesh_check`, with both reasons. The check is never left out silently.
The summary names the grid and why it was taken. The results are always those of the document's own grid. With `failure` or a
ply-discount study only the first, linear solve is repeated, and the summary says so.

## What is reported
- `displacement_change`: the largest change over the vertices the two grids share, over the largest displacement, after the best
  rigid motion of the finer solution has been removed from both (area weights). An isotropic plate has only the deflection; its
  rigid motions are a + b x + c y.
- `stress_change`, reported only: the relative change of the largest von Mises stress over the two faces, from N and M at the
  facet centroids. Isotropic sections only; for a laminate the entry says that it is not formed.
- `W-MESH-CHANGE` when displacement_change is above 5 %. The limit is fixed here and does not move.

## Wording
"The largest displacement change between 16 x 16 and 32 x 32 cells is x %." Never "the error is x %". The page gives the run in
which the change was 8 % and the error 102 %.

## What a change can say
With the half grid the change is mostly the error of the COARSER grid. A small change then speaks for the document's grid; a large
one does not say that the document's grid is wrong, only that it has not been shown to be right. With twice the cells the change
is mostly the error of the document's grid. The gates below keep the two apart.

## Cases
Engine level, with the comparison function the documents call. Pairs (8, 16) and (16, 32) cells a side, R/h = 25, 100, 400 unless
stated; nu = 0.3, alternating diagonals. K1 to K8 as in REGISTRATION-2.md:
- K1 clamped cylinder, K2 pinched hemisphere, K3 pressure on one half, K4 line load on a free edge, K7 deep hyperbolic paraboloid:
  6 pairs each. K8 roof: 2 thicknesses, 4 pairs. K6 clamped flat plate: 2 pairs. K5 rigid motion: 2 runs, for G4 only.
- New: P1 simply supported Mindlin plate, h/a = 0.01 and 0.1 (4 pairs, Navier series); L1 [0/90] clamped cylinder panel under
  pressure, R/h = 25, 100, 400 (6 pairs); L2 [45/-45] clamped plate held in plane (2 pairs).
- Judged set: 30 + 4 + 2 + 4 + 6 + 2 = 48 pairs. References: closed form, else 48 and 64 cells that agree within 0.5 %; otherwise
  dropped and recorded.
- Blind side, reported and not judged: the cylinder and the sphere part with one-direction diagonals at (12, 24) cells,
  R/h = 100, 400, 1600 (6 pairs). The documents cannot build such shells; a mesh given to the engine may be one.
K3, K4, K7 and the supports of K2 and K5 are not possible in documents (uniform loads; plane, cylinder and sphere; held sides), so
they test the comparison and not the key.

## Gates
e1, e2: error of the coarser and the finer grid, as in registration 2. Classes below 20 pairs are reported only.
- G1: every pair with e1 > 10 % gives a change above 5 % for at least 95 % of them, and for all with e1 > 20 %.
- G2: of the pairs with e1 < 5 % at most 10 % give a change above 5 %.
- G3, the half grid's promise: of the pairs with a change of at most 5 %, none has e2 > 10 % and at least 95 % have e2 < 5 %.
- Reported: how often the change is above 5 % though e2 < 5 %. I expect this to be frequent; it is the price of the half grid.
- G4: with a rigid motion 1000 times the deformation the change agrees to 1e-6 relative.
- G5: rotation, shift and mm: 1e-6 relative.
- G6: with the key absent or false every result array is bit-identical to 70b127c8 (all shipped plate and shell examples), and the
  summary differs only by the line for curved shells. With the key true the arrays are the same bits too.
- G7: a document's change equals the one a test computes from two documents run separately, to 1e-12.
- G8: the grid choice: even counts, odd counts, a point force that leaves the half grid, too few cells, a closed cylinder, above the
  triangle limit; each gives the grid or the refusal stated above.
- G9, reported: time of the second solve over the first, half grid, n = 16, 32, 64.
Unmet gates are recorded as "registered, not met" with numbers.
