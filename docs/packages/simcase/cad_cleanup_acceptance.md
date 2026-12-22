# CAD clean-up and region acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_cleanup_acceptance.md)

[CAD document version 16](cad_document_v16.md) · [Validation](../../validation/index.md)

## Status and scope

This page fixes the case corpus for Studio CAD's stage 8c (`repair`, `defeature`) and 8d (`enclosure`, `cavity`), with
the open-shell listing of version 16 section 4.4 that `repair` builds on. The RA cases cover the planned enclosure around an
assembly (section 6.1's last paragraph), registered on 2026-12-22 against its text at `claude/cad8-prep-grammar`
`096093fc3`, before readers or worker know the `regions` key. Assembly import (IA) and IGES are out of scope here.

The corpus was registered on 2026-12-22 against `claude/cad8-batch-3` at `66b7e552d`
(cad_document_v16.md sections 4.4, 5, 6, 7, 9 and 12), before any implementation of those sections. Every expected
value comes from the construction: the hand-made STEP files, the documents' dimensions, or a closed form. No value is
fitted or read from an implementation. Gaps found in the contract text are listed below and in the corpus; a case
that depends on one says so.

The corpus is [`tests/simcase/cad_cleanup_cases.json`](../../../tests/simcase/cad_cleanup_cases.json) with
44 cases: IO1 to IO6, CR1 to CR11, CD1 to CD11, RE1 to RE9, RC1 to RC3, and RA1, RA1b, RA2 and RA2b.
[`test_cad_cleanup_corpus.py`](../../../tests/simcase/test_cad_cleanup_corpus.py) checks, without any implementation,
each case's shape, that the STEP files are the generator's bytes, the files' free edges, loops, gaps and sewing
estimates from their own vertices, and every volume, area and heat flow by a route of its own. A runner is written when
the implementation lands.

## Files

[`cad_cleanup_steps.py`](../../../tests/simcase/cad_cleanup_steps.py) writes ten files of a 10 mm cube or one of its faces with planar faces
into `tests/simcase/data/cad_step/stage8/`. Two faces share an edge only where they use the same two vertices, so a face
given its own vertices leaves its edges free:

- `s8_box_closed.step`: the closed cube;
- `s8_box_shift_0p01.step`, `s8_box_shift_0p5.step`: the top face on its own vertices, lifted 0.01 and 0.5 mm;
- `s8_box_tilt.step`: the top face at z = 10.02 + 0.003 y mm, a gap from 0.02 to 0.05 mm;
- `s8_box_open_top.step`: the top face missing, the shell still declared closed in a `MANIFOLD_SOLID_BREP`;
- `s8_box_surface.step`: the same five faces as an `OPEN_SHELL` of a `SHELL_BASED_SURFACE_MODEL`;
- `s8_box_shift_0p2.step`, `s8_box_shift_0p3.step`: the top face lifted 0.2 and 0.3 mm;
- `s8_square_open_solid.step`, `s8_square_surface.step`: one 10 mm square, declared as a solid and as a surface model.

## Tolerances

Version 7's volume and area of bodies bounded by planes and analytic surfaces are exact up to rounding (stage 5a's
basis, `cad_part_cases.json` `tolerances`), so exact values are judged at 1e-9 relative. A sewn shell keeps its files'
faces, so its solid is only known to lie between the cube and the cube with the gap added: those cases give bounds.

## References

- Construction: exact volumes, areas, counts and gaps from each case's dimensions; the plate CD1 to CD10 use has
  V₀ = 11642.4972603 mm³.
- Files: free edges, loops and gaps recomputed from the STEP files' own vertices.
- Closed forms: one-dimensional conduction (CR8, CD9, RE9), recomputed as a small linear solve.

## Contract gaps

- **G1.** Section 4.4 does not say how the distance between two free edges is measured for 'the free edge nearest to it'. By the smallest distance, the lifted top's side edge at x = 0 is as near the top face's edge y = 0 (at the corner, 0.01 mm) as its partner, so repairable_at_mm could be null. Registered under the reading 'the largest distance from a point of the edge to the other edge' (along its length), which gives the partner and the values here.
- **G2.** largest_gap_mm for a missing face (every free edge meets its neighbours at vertices) depends on G1; IO4 records it and does not judge it.
- **G3.** Section 5.1's patch is 'planar where its neighbours are that plane, else meeting them tangent'. The open cube's loop is planar but its neighbours are perpendicular to it. Registered: a planar patch in the loop's plane (section 12: 'patch_holes on a missing planar face (exact volume)').
- **G4.** Section 5.2's reply lists the groups 'found, removed and kept': registered as the groups within the sizes given; whether a group larger than the sizes is also listed is left open.

The coordinator decided all four on 2026-12-22, pending track A's contract text: G1, the largest distance along the
edge (to be judged again if the implementation differs); G2, the contract states what follows from that; G3, a loop on
one plane is patched by a plane (track F checks the kernel); G4, the reply lists only the groups within the sizes given,
removed or kept. Each matches the registered reading, so no expected value changed; CD1's wording now says the groups
outside its sizes are not in the reply.

**Amended against `cac40af20`** (track A's review, 2026-12-22): the reply keys moved to the contract's places
(`bodies[i].repairs[j]` with `nothing`, `method`, `repaired.patched`, `tolerance_excused`, `largest_tolerance_mm`;
`bodies[i].defeatures[j].groups` with `kept`, and `params` `{"tangent_deg": 0.5, "axis_point": 0.5}`; `measured_on` in
a repair's `open`). IO4 and CR5 now judge the hole's span, 10 mm (G2). No registered value changed.

## Cases

| Case | Status | Title | References | Systems | Expected | Contract gaps |
|---|---|---|---|---|---|---|
| IO1 | registered | A closed cube lists the five open-shell keys as null | files | Linux, macOS, Windows | one closed solid; `open_kind`, `free_edges`, `largest_gap_mm`, `loops`, `repairable_at_mm` all null | — |
| IO2 | registered | A top face lifted 0.01 mm: eight free edges, two planar loops, a 0.01 mm gap | files | Linux, macOS, Windows | `open_solid`; 8 free edges; 2 loops of 4 edges, 40 mm, planar; largest gap 0.01 mm (1e-6 mm), estimate in [0.01, 0.010001] mm (rounded up); import refused `CAD_IMPORT` `open` with the same keys; import with a `repair` at the listed estimate closes: 6 faces, 1000 ≤ V ≤ 1001 mm³, 600 ≤ A ≤ 600.4 mm² | G1 |
| IO3 | registered | A tilted top face, gap 0.02 to 0.05 mm: the largest gap is 0.05 mm | files | Linux, macOS, Windows | 8 free edges; loops of 40 and 40.00009 mm, planar; largest gap 0.05 mm, estimate in [0.05, 0.050001] mm (rounded up); a `repair` there closes, 1000 ≤ V ≤ 1005 mm³ | G1 |
| IO4 | registered | A missing top face: four free edges in one planar loop, no sewing estimate | files | Linux, macOS, Windows | `open_solid`; 4 free edges in one planar 40 mm loop; `repairable_at_mm` null; `largest_gap_mm` 10 mm, the hole's span (G2, v16 4.4); import refused `open` | G2 |
| IO5 | registered | Five faces declared as a surface model list as surface_model, free-edge keys null | files | Linux, macOS, Windows | `surface_model`; the four other keys null | — |
| IO6 | registered | A top face lifted 0.5 mm: the estimate is 0.5 mm and a repair there closes | files | Linux, macOS, Windows | 8 free edges; largest gap 0.5 mm, estimate in [0.5, 0.500001] mm (rounded up); a `repair` there closes: 1000 ≤ V ≤ 1050 mm³, 600 ≤ A ≤ 620 mm² | G1 |
| CR1 | registered | Repair at 0.02 mm sews a 0.01 mm gap; every face keeps its file source | files, construction | Linux, macOS, Windows | closed and valid, 6 faces each keeping its file source, 1000 ≤ V ≤ 1001 mm³, 600 ≤ A ≤ 600.4 mm²; `repaired` in the reply; two replays identical | — |
| CR2 | registered | Repair at 0.005 mm leaves the 0.01 mm gap open: refused with the listing's keys | files, construction | Linux, macOS, Windows | `CAD_REPAIR` `open` at the repair's command, `params` free edges 8, gap 0.01 mm, estimate in [0.01, 0.010001] mm; model editable | G1 |
| CR3 | registered | gap_mm limits: 1 mm accepted and closes 0.5 mm; 0, above 1 mm refused | files, construction | Linux, macOS, Windows | `gap_mm` 1 closes the 0.5 mm file; 0, 1.0000001 and 1.5 refused `CAD_RANGE` | — |
| CR4 | registered | patch_holes closes a missing planar face: volume and area exact, one patch face | files, construction | Linux, macOS, Windows | closed and valid, V 1000 mm³ and A 600 mm² (1e-9), box exact, `patched` 1; the patch's source `<repair>/patch/0`, reference `<body>/<repair>/patch/0`, plane z = 10 mm, 100 mm² | G3 |
| CR5 | registered | Without patch_holes a missing face is refused open, with no sewing estimate | files, construction | Linux, macOS, Windows | `CAD_REPAIR` `open`, free edges 4, largest gap 10 mm, estimate null, `measured_on` given | — |
| CR6 | registered | A closed cube needs nothing: kept, unchanged, nothing true | files, construction | Linux, macOS, Windows | kept, `nothing` true, V 1000 mm³ (1e-12), sources unchanged; also with short edge and sliver 0 | — |
| CR7 | registered | short_edge_mm and sliver_mm above the body's tolerance are refused unsupported | files, construction | Linux, macOS, Windows | each `CAD_REPAIR` `unsupported`, `params` key, value 1, the body's tolerance | — |
| CR8 | registered | Heat through a patched face: 10 W across the cube, exact | files, construction, closed form | Linux, macOS, Windows | the patch held at 400 K, the bottom at 300 K, k 10 W/(m K): 10 W (1e-9); T = 300 + 10 z/mm K | — |
| CR9 | registered | A repair that closes a single square encloses no volume: refused invalid, checks volume | files | Linux, macOS, Windows | the square lists as `open_solid`, 4 free edges, one planar 40 mm loop, no estimate; `repair` with `patch_holes`: `CAD_REPAIR` `invalid`, `checks` holds `"volume"`, `volume_mm3` null or at most 1e-9 × (10√2)³ = 2.83e-6 mm³ (registered against `228bedd6a`) | — |
| CR10 | registered | A surface model is not handed to a repair: its import stays refused open | files | Linux, macOS, Windows | one square and the five-face set, each as a surface model, imported then repaired: `CAD_IMPORT` `open` at the import, the repair not reached (`228bedd6a`) | — |
| CR11 | registered | Lids lifted 0.2 and 0.3 mm close by extension: exact volume and area, nothing excused | files | Linux, macOS, Windows | repair at the listed estimate (the lift within 1e-6 mm): closed and valid, 6 faces, V = 1000 + 100 g (1020, 1030 mm³) and A = 600 + 40 g (608, 612 mm²) at 1e-9, `method` `extend`, `tolerance_excused` false, `largest_tolerance_mm` null or ≤ 1e-3 mm (registered against `c7ed82cef`) | — |
| CD1 | registered | holes_mm 5 removes the holes of diameter 2, 3 (blind, with its bottom) and 4, not 8 | construction | Linux, macOS, Windows | holes of 2, 4 and 3 mm (blind, with its bottom) removed; V = V₀ + their volumes (1e-9) | G4 |
| CD2 | registered | fillets_mm 1 removes the fillets of radius 0.5 and 1, not 3 | construction | Linux, macOS, Windows | fillets of 1 and 0.5 mm removed; V = V₀ + 5(1 − π/4)(1 + 0.25) mm³ | G4 |
| CD3 | registered | chamfers_mm 1.5 removes the 1.414 mm chamfer; 1.4 removes nothing and is not refused | construction | Linux, macOS, Windows | 1.5: the √2 mm chamfer removed, V₀ + 2.5 mm³; 1.4: `groups` [], V₀ | — |
| CD4 | registered | Everything removed gives the 60 x 40 x 5 box: volume, area and six faces exact | construction | Linux, macOS, Windows | 4 holes, 3 fillets, 1 chamfer removed; 6 faces; V 12000 mm³, A 5800 mm², box exact | — |
| CD5 | registered | keep holds the 4 mm hole whole while everything else goes | construction | Linux, macOS, Windows | the 4 mm hole's group `kept` true; V = 12000 − 20π mm³ | — |
| CD6 | registered | A boss of diameter 3 is not a hole: holes_mm 5 removes only the 2 mm hole | construction | Linux, macOS, Windows | only the 2 mm hole removed; the boss kept; V = 2000 + 4.5π mm³ | — |
| CD7 | registered | Sizes below every feature find nothing: groups [], unchanged, not refused | construction | Linux, macOS, Windows | `groups` [], V₀, not refused | — |
| CD8 | registered | Refusals: no size, a size of 0, a size above the diagonal | construction | Linux, macOS, Windows | {} `CAD_SCHEMA`; 0 and 80 mm `CAD_RANGE`; 72 mm accepted (diagonal 72.284 mm) | — |
| CD9 | registered | Steady heat of the defeatured plate is the box's closed form; the full plate conducts less | construction, closed form | Linux, macOS, Windows | both held faces resolve; defeatured: 10 × 200e-6 × 100 / 0.06 = 3.3333 W (1e-9); the full plate above 0 and below it | — |
| CD10 | registered | Defeature is deterministic | construction | Linux, macOS, Windows | the same groups, faces and order on two replays | — |
| CD11 | registered | A removable hole beside a countersunk one the kernel cannot close: failed lists only that group; keeping it succeeds | construction | Linux, macOS, Windows | a 20 × 20 × 5 mm plate, a 2 mm hole and a 4 mm hole countersunk 45° to 6 mm over its top 1 mm (the cone is no chamfer, being no plane); `holes_mm` 5: `CAD_DEFEATURE` `kernel`, `failed` exactly the 4 mm bore's group, `complete` true, the body unchanged; with that group's faces in `keep`: the 2 mm hole removed, the 4 mm kept, V = 2000 − 20π − 7π/3 mm³ (1e-9) (registered against `c062ae46a`; whether the kernel can close the bore is the kernel's property: a different outcome is reported, not re-registered) | — |
| RE1 | registered | A box enclosure with a 5 mm margin: the region is 8000 mm3 | construction | Linux, macOS, Windows | region 8000 mm³; box [−5, 25] × [−5, 15] × [−5, 10]; six outer references, 2700 mm²; total area 3400 mm² | — |
| RE2 | registered | Per-axis box margins, z low 0: the enclosure's floor is the plate's | construction | Linux, macOS, Windows | 2910 mm³; box [−1, 22] × [−3, 14] × [0, 10] | — |
| RE3 | registered | A cylinder about z, radial 2 and axial 1 each side | construction | Linux, macOS, Windows | R = √125 + 2 mm about (10, 5), z −1 to 6; V = 7πR² − 1000 mm³; `side`, `low`, `high` | — |
| RE4 | registered | A cylinder about x with margin 0 leaves the region in four pieces: refused pieces | construction | Linux, macOS, Windows | R = √31.25 mm, length 20 mm; the cut leaves four segments touching along the plate's long edges: `CAD_ENCLOSURE` `pieces`, `count` 4, `bodies` the plate's (amended 2026-12-22 from a region of 20πR² − 1000 mm³, after section 6.1 refused pieces) | — |
| RE5 | registered | A sphere about the box's centre through its corners, margin 1 | construction | Linux, macOS, Windows | R = √131.25 + 1 mm about (10, 5, 2.5); V = 4πR³/3 − 1000 mm³; `surface` | — |
| RE6 | registered | subtract false keeps the overlap; meshing refuses it as overlap | construction | Linux, macOS, Windows | 9000 mm³; meshing refused as version 6's overlap | — |
| RE7 | registered | around all: the box of a plate and a 5 mm cube apart | construction | Linux, macOS, Windows | 3789 mm³; box [−2, 37] × [−2, 12] × [−2, 7] | — |
| RE8 | registered | Refusals: around empty, a negative margin, a margin above 1e6 mm | construction | Linux, macOS, Windows | `CAD_ENCLOSURE` `empty`; `CAD_RANGE` for −1 and 2e6 (limit 1e6 mm) | — |
| RE9 | registered | Heat in series through a bonded region: exact flow and interface temperature | construction, closed form | Linux, macOS, Windows | region 1000 mm³; 1 bonded contact; 3.636364 W (1e-9); interface 390.9091 K (4e-7 K) | — |
| RC1 | registered | The cavity of a hollow sphere is the inner ball: 288 pi mm3 | construction | Linux, macOS, Windows | 288π mm³; from unchanged, 4π(1000 − 216)/3 mm³; walls `<cavity>/wall/<n>`; 1 bonded contact | — |
| RC2 | registered | A box with two voids: void 0 and void 1 are the two, a third is refused | construction | Linux, macOS, Windows | void 0 and 1: 64 and 96 mm³ in the kernel's order, 6 walls each, sum 160; void 2 `CAD_CAVITY` `void` (count 2) | — |
| RC3 | registered | A solid body has no void: refused none | construction | Linux, macOS, Windows | `CAD_CAVITY` `none` | — |
| RA1 | registered | An air box around two instances placed apart: volume and contact areas exact | construction | Linux, macOS, Windows | the region `<id>:<body>`; box [−5, 55] × [−5, 15] × [−5, 10]; 16000 mm³; two bonded contacts of 700 mm² each | — |
| RA1b | registered | Two instances touching face to face: the region touches 650 mm² of each, they share 50 mm² | construction | Linux, macOS, Windows | box [−5, 45] × [−5, 15] × [−5, 10]; 13000 mm³; contacts 50, 650 and 650 mm² | — |
| RA2 | registered | A turned rod: the region's box is the placed cylinder's exact box, not the turned box's box | construction | Linux, macOS, Windows | a rod r 5, L 20 mm turned 90° about (1, 1, 1): per axis centre ± (L/2 \|aᵢ\| + r √(1 − aᵢ²)) + 2 mm (1e-9 mm); the turned local box's box, recorded, is larger by over 0.5 mm per side; volume minus 500π mm³; contact 250π mm² | — |
| RA2b | registered | A plate turned 45 degrees about z: the region's box from the placed corners | construction | Linux, macOS, Windows | box [−10/√2 − 2, 20/√2 + 2] × [−2, 30/√2 + 2] × [−2, 7]; (30/√2 + 4)² × 9 − 1000 mm³; contact 700 mm² | — |
