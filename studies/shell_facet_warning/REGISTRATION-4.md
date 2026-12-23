# Registration 4: Studio shows results.mesh_check (2026-12-23, before any code)

Base 776685c5. Studio's "Plates and shells" page refuses a document with `results.mesh_check`. It will show the check.

## What the user gets
- A switch "Check the mesh on a second grid" in the grid-cells form of every plate and shell. It writes
  `results.mesh_check: true`; switching it off removes the key (and `results` when nothing else is in it).
- After a run with the check, a section "Is the mesh fine enough?": the two grids, the change of the displacement in %, the
  change of the largest von Mises stress in %, a verdict and the next step.
- Verdict above 5 %: "not shown to be right", with the reason (the change is mostly the error of the coarser grid). Never "error"
  for the change, never "converged" or "correct" for a small one.
- Next step: the next grid, its estimated time and memory. Above Studio's 8,192 triangles it says so and sends the user to simcase.
- A ply stack: no stress number, and why (each ply has its own stiffness, so forces per width give no single von Mises stress; the
  check does not compute ply stresses).
- A curved shell without the check, and a record from before this feature: one line that the mesh was not checked.

## Changes of the engine's summary
`mesh_check` gains `displacement_change_limit` (0.05) and, above the limit, `next_step` (`cells`, `seconds`, `megabytes`, or
`cells` and `triangle_limit`), so that a page need not read the English sentence. No other value changes.

## Gates
- M1 The record's `mesh_check` equals the summary's of a direct `simcase.run` (all but `solve_seconds`), for an isotropic plate, a
  ply-stack plate, an isotropic shell above the limit, a shell below it, and a twice-the-cells case. Every number shown equals the
  record's to the 3 digits shown and occurs in the engine's own sentence where that sentence has it.
- M2 The refusal is gone: check and run accept the switch. The engine's own refusal (no second grid) is shown at the switch. A
  second grid above 8,192 triangles is refused before solving, in Studio's words, at the switch.
- M3 The drawn arrays are the same bits with the check on and off.
- M4 The five stored records (written before the feature, not regenerated) open, show their values, and save and open again with
  equal digests.
- M5 The switch and its inverse give the document back byte for byte. Changing the cells keeps the switch.
- M6 The estimate shown before the run counts both solves and names both triangle counts.
- M7 English and Korean words have equal keys; both languages contain the numbers of the next step and the "not shown to be right"
  sentence. (The page shows English today; Korean is tested as text only.)
- M8 In a real browser at 1440 and 390 px: switch, run, section visible, no console error, no horizontal scroll.
- Added test time at most 60 s.
