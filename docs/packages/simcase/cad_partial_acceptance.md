# CAD partial recompute of large models acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_partial_acceptance.md)

[CAD document version 15](cad_document_v15.md) · [Validation](../../validation/index.md)

## Status and scope

This page fixes the acceptance criteria and the case corpus for Studio CAD's stage 7d-2, partial recompute of large models, which the user chose as the next slice on 2026-12-17. The 7d-2 contract is not written yet: the corpus was registered before the contract and any implementation, against main at `8ab8c24b0` (contract versions 13 to 15).

There are three kinds of case: a partial recompute equal to a full one, results after the edit judged by closed forms, and the record of what was reused and what was recomputed, with the fallback to a full recompute. Closed forms and bounds are fixed here before any implementation and are not weakened afterwards. What the contract must still decide is listed per case under *Contract gaps*; when the contract settles a gap, each case is amended in a commit of its own.

The corpus is [`tests/simcase/cad_partial_cases.json`](../../../tests/simcase/cad_partial_cases.json) with 8 cases (PR1 to PR8). [`test_cad_partial_corpus.py`](../../../tests/simcase/test_cad_partial_corpus.py) checks, without any implementation, each case's shape and recomputes the closed forms apart. A runner is written once the contract is settled.

## References

- Closed forms: written in the corpus and recomputed by its test (series thermal resistance, a bar's current).
- Full recompute: the same edited document recomputed in full in the same run, the reference a partial recompute must reproduce.
- The run before the edit, the contract's dependency table, and measurements.

## Cases

| Case | Status | Title | References | Systems | Expected | Contract gaps |
|---|---|---|---|---|---|---|
| PR1 | registered | A partial recompute after one part's edit gives the full recompute's record | full recompute | Linux | AS4's stack with two part definitions; partdef2's extrude depth 5 → 8 mm; the partial recompute against a full recompute of the same edited document: with the mesh reused, `mesh_key` equal and the mesh and the record byte-identical apart from run, measured and the reuse record; with the solve reused, every field within the contract's tolerance. | whether any mesh of an assembly can be reused after a part changes: version 13 section 9 meshes the placed bodies as one PLC and one mesh, so an edit to any part changes the assembly's mesh key; the 7d-2 contract has to say what is reused; the tolerance between a partial and a full recompute when the solve is reused rather than repeated is not in a contract yet; the record's keys for what was reused and what was recomputed (per part, per mesh or per study) are not in a contract yet |
| PR2 | registered | The series bar after its edit: k A dT / L exactly | closed form | Linux, macOS, Windows | The same edit judged by the closed form: R1 = 2.5 K/W, R2 = 0.625 → 1.0 K/W, Q = 32 → 100/3.5 = 28.5714 W, the interface 320 → 328.571 K; the held faces' rates, the bonded interface's rate and the interface temperature within 1e-9 relative, balance_w within 1e-9 of Q (P1 holds the piecewise linear field, AS4's bounds). | — |
| PR3 | registered | Two bars side by side: the edited bar's current changes, the other's does not | closed form | Linux | Two plates 10 mm apart, 0.1 V along each (σ 1e5 S/m, 20 mm): partdef2's width 10 → 6 mm; inst1 25 A unchanged, inst2 25 → 15 A, within 1e-9 relative (a uniform field, EJ1's bound). | — |
| PR4 | registered | The reuse record follows the dependency table | contract's table | Linux | After PR3's edit inst1 is recorded as reused and inst2 as recomputed; after PR1's edit inst2 as recomputed and inst1 as the contract's dependency table says for a bonded contact. Nothing outside the table is recomputed. | the record's keys for what was reused and what was recomputed (per part, per mesh or per study) are not in a contract yet; the dependency table (which parts or studies depend on an edited part: a bonded contact, a coupled study, a field transfer of version 15) is not in a contract yet |
| PR5 | registered | An edit that cannot be partial falls back to a full recompute and says why | full recompute | Linux | partdef1's width 10 → 8 mm changes the bonded contact's shape: a full recompute with its reason recorded, the record byte-identical to a full recompute apart from run, measured and the reuse record, the contact 160 mm² within 1e-9 relative, balance_w within 1e-9 of the held faces' rate; no rate value (the field is three-dimensional). | the edits that cannot be partial and the reason recorded for a full recompute are not in a contract yet; the record's keys for what was reused and what was recomputed (per part, per mesh or per study) are not in a contract yet |
| PR6 | registered | A no-op edit reuses everything and reproduces the record | run before the edit | Linux | partdef2's depth set to its current 5 mm: every part reused, the record byte-identical to the run before the edit apart from run, measured and the reuse record. | the record's keys for what was reused and what was recomputed (per part, per mesh or per study) are not in a contract yet |
| PR7 | registered | A material-only edit keeps the mesh and recomputes the solve | closed form, run before the edit | Linux | inst2's k 40 → 20 W/(m K), no geometry change: `mesh_key` and the mesh unchanged (materials are not in the key, version 6 section 8), the solve recomputed; Q = 100/3.75 = 26.667 W, the interface 333.333 K, within 1e-9 relative. | the record's keys for what was reused and what was recomputed (per part, per mesh or per study) are not in a contract yet |
| PR8 | registered | A large assembly's partial recompute time, recorded | measured | Linux | A large assembly chosen with the contract: the partial and full recompute's wall time and peak memory recorded as measured, not judged, unless the contract sets a bound. | the model and any time bound are not in a contract yet |
