# CAD partial recompute of large models acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_partial_acceptance.md)

[CAD document version 15](cad_document_v15.md) · [Validation](../../validation/index.md)

## Status and scope

This page fixes the acceptance criteria and the case corpus for Studio CAD's stage 7d-2, partial recompute of large models, which the user chose as the next slice on 2026-12-17. The corpus was registered before any implementation, on main at `8ab8c24b0`, against the contract (`cad_stage7d2.md` at `43a1fe94a`, with the user's answers to questions Q1 to Q6 of 2026-12-17, as recommended); it was first registered against the draft `237ba385d`.

PR1 to PR11 are the contract's table (section 7). Each runs the document, makes the edit, runs again with the kept entries, then runs the edited document again with nothing kept: the two edited records must be equal byte for byte apart from run and measured (section 4), and measured.reuse must list exactly the stages below as reused and recomputed (section 5). PX1 to PX6 are independent checks: closed forms after an edit, a geometry edit recomputing everything, a material edit reusing the mesh, and a no-op edit reusing every stage. Every reuse of this stage is exact, so no field tolerance is registered; times are recorded, never judged. Closed forms and bounds are fixed here before any implementation and are not weakened afterwards. What the contract does not yet write is listed per case under *Contract gaps*.

The corpus is [`tests/simcase/cad_partial_cases.json`](../../../tests/simcase/cad_partial_cases.json) with 17 cases (PR1 to PR11, PX1 to PX6). [`test_cad_partial_corpus.py`](../../../tests/simcase/test_cad_partial_corpus.py) checks, without any implementation, each case's shape and recomputes the closed forms apart. A runner is written once the contract is settled.

Geometry stage: the geometry entries in each case's reused and recomputed lists apply once `measured.reuse.keys` has `geometry` (contract section 5: the replay keeping part definitions' geometry, track B). Until then `keys.geometry` is absent, no stage is `geometry`, and the rest of each list is judged unchanged.

## References

- Closed forms: written in the corpus and recomputed by its test (series thermal resistance, a bar's current, free expansion).
- Full recompute: the edited document run again with nothing kept, the record a reusing run must reproduce byte for byte apart from run and measured.
- The run before the edit, and the contract's table of what an edit makes stale (sections 2 and 7).

## Cases

| Case | Status | Title | References | Systems | Expected | Contract gaps |
|---|---|---|---|---|---|---|
| PR1 | registered | A heat study on one part; the body's k changed | full recompute, contract's table | Linux | Reused: geometry, mesh. Recomputed: heat (`no_entry`). | — |
| PR2 | registered | A thermo_structural study over a transient heat study; a traction changed | full recompute, contract's table | Linux | Reused: geometry, mesh, heat. Recomputed: structure (`no_entry`). | — |
| PR3 | registered | PR2 with the structure on its own mesh (version 15 section 5); a support changed | full recompute, contract's table | Linux | Reused: geometry, both meshes, heat, the transfer of temperature. Recomputed: structure with its factorization. | — |
| PR4 | registered | PR2; a heat condition changed | full recompute, contract's table | Linux | Reused: geometry, mesh. Recomputed: heat, then structure (its key holds the heat key). | which reason a stage records when its own key changed because an upstream key it holds changed: no_entry (section 5: an input changed) or upstream (a stage it depends on was recomputed); section 7 writes no_entry for such stages (PR4's structure, PR5's solves), section 5 defines upstream; the precedence is not written |
| PR5 | registered | An assembly of two instances of one part definition and one of another; a parameter of the second definition changed | full recompute, contract's table | Linux | Reused: the first definition's geometry. Recomputed: every mesh and solve. | which reason a stage records when its own key changed because an upstream key it holds changed: no_entry (section 5: an input changed) or upstream (a stage it depends on was recomputed); section 7 writes no_entry for such stages (PR4's structure, PR5's solves), section 5 defines upstream; the precedence is not written |
| PR6 | registered | PR5; an instance's placement changed | full recompute, contract's table | Linux | Reused: both definitions' geometry. Recomputed: every mesh and solve. | which reason a stage records when its own key changed because an upstream key it holds changed: no_entry (section 5: an input changed) or upstream (a stage it depends on was recomputed); section 7 writes no_entry for such stages (PR4's structure, PR5's solves), section 5 defines upstream; the precedence is not written |
| PR7 | registered | A one-way joule study (no table); a convection coefficient changed | full recompute, contract's table | Linux | Reused: geometry, mesh, electric. Recomputed: heat, then structure if any. | — |
| PR8 | registered | A coupled thermo-elastic study; E changed | full recompute, contract's table | Linux | Reused: geometry, mesh, and the heat study only if it is outside the loop. Recomputed: the loop. | — |
| PR9 | registered | A sweep over a structural load; the second point and later | full recompute, contract's table | Linux | Second point on: reused geometry, mesh, upstream heat; structure recomputed per point. | — |
| PR10 | registered | PR1 with the kept entry altered (its stored key changed) before the second run | full recompute, contract's table | Linux | Reused: geometry, mesh. Recomputed: heat (`check_failed`); the record still equal to the full one. | — |
| PR11 | registered | PR1's document run at h_mm 2, 3, 4, 5 and 6 in that order, each once, then at h_mm 2 again: five distinct meshes past the four the server keeps (section 6, Q5) | full recompute, contract's table | Linux | Five distinct meshes past the four kept: the h_mm 2 mesh, the least recently used, is recomputed (`no_entry`); the record still equal to the full one. | whether the h_mm 2 heat solve, under 1 GB and so still kept, is reused once its recomputed mesh gives the same mesh key, or is recomputed with upstream; which reason a stage records when its own key changed because an upstream key it holds changed: no_entry (section 5: an input changed) or upstream (a stage it depends on was recomputed); section 7 writes no_entry for such stages (PR4's structure, PR5's solves), section 5 defines upstream; the precedence is not written |
| PX1 | registered | The series bar after a geometry edit: everything recomputed, k A dT / L exactly | closed form, full recompute | Linux, macOS, Windows | R1 = 2.5 K/W, R2 = 0.625 → 1.0 K/W, Q = 32 → 100/3.5 = 28.5714 W, the interface 320 → 328.571 K; the held faces' and the bonded interface's rates and the interface temperature within 1e-9 relative, balance_w within 1e-9 of Q. Reused: partdef1's geometry only. | — |
| PX2 | registered | A material-only edit in the series bar: geometry and mesh reused, the heat recomputed exactly | closed form, full recompute | Linux | Q = 100/3.75 = 26.667 W, the interface 333.333 K, within 1e-9 relative. Reused: geometry, the mesh (`mesh_key` unchanged); heat recomputed. | — |
| PX3 | registered | Two bars side by side, one narrowed: everything recomputed, the currents exact | closed form, full recompute | Linux | inst1 25 A unchanged, inst2 25 → 15 A, within 1e-9 relative (a uniform field, EJ1's bound). Reused: partdef1's geometry only. | — |
| PX4 | registered | Two bars side by side, one's sigma halved: mesh reused, the currents exact | closed form, full recompute | Linux | inst1 25 A, inst2 25 → 12.5 A, within 1e-9 relative. Reused: geometry, the mesh; electric recomputed. | — |
| PX5 | registered | A no-op edit reuses every stage and reproduces the record | run before the edit, full recompute | Linux | Every key unchanged, every stage reused, nothing recomputed; the record byte-identical to the run before the edit apart from run and measured. | — |
| PX6 | registered | A free expansion bar with alpha doubled: heat reused, the structure recomputed exactly | closed form, full recompute | Linux | The free end's mean x displacement 0.024 → 0.048 mm within 1e-9 relative. Reused: geometry, mesh, heat; structure recomputed, its factorization `not_kept`. | — |
