# CAD partial recompute of large models acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_partial_acceptance.md)

[CAD document version 15](cad_document_v15.md) · [Validation](../../validation/index.md)

## Status and scope

This page fixes the acceptance criteria and the case corpus for Studio CAD's stage 7d-2, partial recompute of large models, which the user chose as the next slice on 2026-12-17. The corpus was registered before any implementation, on main at `8ab8c24b0`, against the contract (`cad_stage7d2.md` at `38a9e618c`, with the user's answers to questions Q1 to Q6 of 2026-12-17, as recommended, its section 7 citing these cases) and the coordinator's ruling of 2026-12-17 that only units another unit reads are kept; it was first registered against the draft `237ba385d`.

PR1 to PR11 are the contract's table (section 7); PR12 is section 6's request for a full recompute (`"reuse": false`). Each runs the document, makes the edit, runs again with the kept entries, then runs the edited document again with nothing kept: the two edited records must be equal byte for byte apart from run and measured (section 4), and measured.reuse must list exactly the stages below as reused and recomputed (section 5). PX1 to PX6 are independent checks: closed forms after an edit, a geometry edit recomputing everything, a material edit reusing the mesh, and a no-op edit reusing every stage. Every reuse of this stage is exact, so no field tolerance is registered; times are recorded, never judged. Closed forms and bounds are fixed here before any implementation and are not weakened afterwards. What the contract does not yet write is listed per case under *Contract gaps*.

The corpus is [`tests/simcase/cad_partial_cases.json`](../../../tests/simcase/cad_partial_cases.json) with 18 cases (PR1 to PR12, PX1 to PX6). [`test_cad_partial_corpus.py`](../../../tests/simcase/test_cad_partial_corpus.py) checks, without any implementation, each case's shape and recomputes the closed forms apart. The runner [`test_cad_partial_runner.py`](../../../tests/simcase/test_cad_partial_runner.py) has one `test_case[<ID>]` per case: it runs the document, makes the edit, runs again with the kept entries, runs the edited document once more with `"reuse": false`, compares the two records byte for byte apart from run and measured, and judges the lists and reasons of `measured.reuse`. Like the other CAD runners it is skipped without the pinned CAD worker and the compiled mesher, and a skip is not a pass. Times are printed as measured, never judged.

Geometry stage: the geometry entries in each case's reused and recomputed lists apply once `measured.reuse.keys` has `geometry` (contract section 5: the replay keeping part definitions' geometry, track B). Until then `keys.geometry` is absent, no stage is `geometry`, and the rest of each list is judged unchanged.

## References

- Closed forms: written in the corpus and recomputed by its test (series thermal resistance, a bar's current, free expansion).
- Full recompute: the edited document run again with nothing kept, the record a reusing run must reproduce byte for byte apart from run and measured.
- The run before the edit, and the contract's table of what an edit makes stale (sections 2 and 7).

## Cases

| Case | Status | Title | References | Systems | Expected | Contract gaps |
|---|---|---|---|---|---|---|
| PR1 | registered | A heat study on one part; the body's k changed | full recompute, contract's table | Linux | Reused: mesh. Recomputed: heat (`not_kept`: it feeds no other unit). | — |
| PR2 | registered | A thermo_structural study over a transient heat study; a traction changed | full recompute, contract's table | Linux | Reused: mesh, heat. Recomputed: structure (`not_kept`: it feeds no other unit). | — |
| PR3 | registered | PR2 with the structure on its own mesh (version 15 section 5); a support changed | full recompute, contract's table | Linux | Reused: both meshes, heat, the transfer of temperature. Recomputed: structure (`not_kept`: it feeds no other unit). | — |
| PR4 | registered | PR2; a heat condition changed | full recompute, contract's table | Linux | Reused: mesh. Recomputed: heat (`no_entry`), structure (`not_kept`, first before `upstream`). | — |
| PR5 | registered | An assembly of two instances of one part definition and one of another; a parameter of the second definition changed | full recompute, contract's table | Linux | Reused: nothing. Recomputed: the mesh (`no_entry`), heat (`not_kept`: it feeds no other unit). | — |
| PR6 | registered | PR5; an instance's placement changed | full recompute, contract's table | Linux | Reused: nothing. Recomputed: the mesh (`no_entry`), heat (`not_kept`: it feeds no other unit). | — |
| PR7 | registered | A one-way joule study (no table); a convection coefficient changed | full recompute, contract's table | Linux | Reused: mesh, electric. Recomputed: heat (`not_kept`: it feeds no other unit; the document has no structure). | — |
| PR8 | registered | A thermo_structural study with coupling.thermoelastic, its heat inside the loop (one unit, section 2); E changed | full recompute, contract's table | Linux | Reused: geometry, mesh. Recomputed: the loop, heat and structure together (`not_kept`: this batch keeps no coupled loop). | — |
| PR9 | registered | A sweep over a structural load; the second point and later | full recompute, contract's table | Linux | Per point, in `measured.points[i].reuse`: from the second point on, mesh and heat reused; the structure recomputed at every point (`not_kept`). The `"reuse": false` sweep: every point's every stage `disabled`. | — |
| PR10 | registered | PR2's document with the kept heat entry altered (its stored key changed) before the second run | full recompute, contract's table | Linux | Reused: mesh. Recomputed: heat (`check_failed`), structure (`not_kept`); the record still equal to the full one. | — |
| PR11 | registered | PR1's document run at h_mm 2, 3, 4, 5 and 6 in that order, each once, then at h_mm 2 again: five distinct meshes past the four the server keeps (section 6, Q5) | full recompute, contract's table | Linux | Five distinct meshes past the four kept: the h_mm 2 mesh, the least recently used, is recomputed (`no_entry`), the heat with `not_kept`; the record still equal to the full one. | — |
| PR12 | registered | PR1's document run, then run again unedited with "reuse": false beside the request's settings (section 6, Q6), then once more without it | full recompute, contract's table | Linux | The `"reuse": false` run reuses nothing and records every stage as recomputed with `disabled`; its record equal to the first run's apart from run and measured; the run after it reuses the mesh and recomputes the heat (`not_kept`). | — |
| PX1 | registered | The series bar after a geometry edit: everything recomputed, k A dT / L exactly | closed form, full recompute | Linux, macOS, Windows | R1 = 2.5 K/W, R2 = 0.625 → 1.0 K/W, Q = 32 → 100/3.5 = 28.5714 W, the interface 320 → 328.571 K; the held faces' and the bonded interface's rates and the interface temperature within 1e-9 relative, balance_w within 1e-9 of Q. Reused: nothing; the mesh `no_entry`, heat `not_kept`. | — |
| PX2 | registered | A material-only edit in the series bar: geometry and mesh reused, the heat recomputed exactly | closed form, full recompute | Linux | Q = 100/3.75 = 26.667 W, the interface 333.333 K, within 1e-9 relative. Reused: the mesh (`mesh_key` unchanged); heat recomputed (`not_kept`). | — |
| PX3 | registered | Two bars side by side, one narrowed: everything recomputed, the currents exact | closed form, full recompute | Linux | inst1 25 A unchanged, inst2 25 → 15 A, within 1e-9 relative (a uniform field, EJ1's bound). Reused: nothing; the mesh `no_entry`, electric `not_kept`. | — |
| PX4 | registered | Two bars side by side, one's sigma halved: mesh reused, the currents exact | closed form, full recompute | Linux | inst1 25 A, inst2 25 → 12.5 A, within 1e-9 relative. Reused: the mesh; electric recomputed (`not_kept`). | — |
| PX5 | registered | A no-op edit reuses every stage and reproduces the record | run before the edit, full recompute | Linux | Every key unchanged; the mesh reused, the heat recomputed (`not_kept`); the record byte-identical to the run before the edit apart from run and measured. | — |
| PX6 | registered | A free expansion bar with alpha doubled: heat reused, the structure recomputed exactly | closed form, full recompute | Linux | The free end's mean x displacement 0.024 → 0.048 mm within 1e-9 relative. Reused: geometry, mesh, heat; structure recomputed, its factorization `not_kept`. | — |
