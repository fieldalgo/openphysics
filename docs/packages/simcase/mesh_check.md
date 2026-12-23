# Is the mesh fine enough? Heat and elasticity rectangles (`results.mesh_check`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mesh_check.md)

[Documentation home](../../README.md)

`"results": {"mesh_check": true}` solves the document a second time on another grid and reports how much the temperature or the
displacement **changed**. It is off by default. Three document types take it, on a rectangle with `mesh.subdivision_count`:
`thermal.steady2d`, `mechanics.elasticity2d` and `mechanics.thermoelastic2d`. Plates and shells have
[their own page](mechanics_shell.md#is-the-mesh-fine-enough).

```json
"results": {"mesh_check": true}
```

> between 16 x 16 and 32 x 32 cells the displacement changed by 5.9 % of its largest value after the closest rigid motion is taken
> out, and by 2.04 % with it left in (the 5 % limit is for the largest change): the 16 x 16 grid is not shown to be right, and the
> change is mostly its own error; stresses are not judged; next, try mesh.subdivision_count [32, 32] (its solve took under 1 s here)

- **The second grid** has twice the cells each way, up to 200,000 triangles, so the change is mostly the error of your own grid. A
  larger document is compared with half its cells instead, and the change is then mostly the half grid's error. That needs even
  counts, at least 2 cells left along a side and an [edge crack](mechanics2d.md) that lies on the half grid. When neither is possible the document is
  refused at `results.mesh_check`.
- **The results do not change.** They are those of the document's own grid, to the bit.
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

- **Stresses and heat fluxes are not judged.** Where a held side ends at a corner of the rectangle, or at a crack tip, the exact stress
  or flux can have no upper limit, and then every finer grid gives a larger number. A settled displacement says nothing about it.
- **Reported, not judged** (`not_judged`): the change of the held sides' summed heat rate and reaction force, and of J, K_I and K_II on
  each annulus of an edge crack. With one held side the sum is fixed by the loads and says nothing about the mesh; a note says so.
- **The change is not the error.** For a solution that settles slowly it is smaller: beside a fixed face that meets an insulated one at
  270°, the change was 4.1 % and the error 10.8 %.
- **Cost:** with twice the cells the run takes 5 to 7 times as long and up to 3.6 times the memory (50,000 triangles: 0.9 → 4.5 s for heat, 2.6 → 18 s
  and 0.4 → 1.3 GB for elasticity). With half the cells it adds about a quarter.
- **Not taken**, and refused by name: region documents (`mesh.element_size`), every other document type, and Studio's heat page.

## Summary

`mesh_check` holds `checked`, `cells`, `second_cells`, `second_grid` (`"twice"` or `"half"`, then with a `reason`), `verdict`,
`temperature_range` (K), `temperature_change`, `displacement_change`, `displacement_change_with_rigid_motion` (fractions),
`change_limit` (0.05), `too_coarse_limit` (0.15), `not_judged`, `statement`, `solve_seconds` and, above the limit, `next_step`: the
next `cells` with the `seconds` they took here, or the `triangle_limit` they exceed. A displacement that is rounding has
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

With the displacement error taken with its rigid motion, three cantilevers with an error of 1.5 to 2.0 % change by 7 %: a warning at a grid that
is good enough is possible, and the words allow for it. No pair with e < 5 % changed by more than 15 %.

Tests: `tests/simcase/test_rectangle_mesh_check.py`, about 15 s; the cases are in `rectangle_mesh_check_cases.py`.
