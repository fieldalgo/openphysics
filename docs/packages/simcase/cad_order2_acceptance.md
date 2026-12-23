# CAD second-order element acceptance (pre-registration)

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_order2_acceptance.md)

[CAD document version 16](cad_document_v16.md) · [Validation](../../validation/index.md)

## Status and scope

This page fixes the cases for second-order elements on the CAD path (`element_order` 2, version 16 section 15). They
were registered on 2026-12-22 against `claude/cad8-prep-grammar` at `9eb6d7d8b`, before any implementation.

The corpus is [`tests/simcase/cad_order2_cases.json`](../../../tests/simcase/cad_order2_cases.json) with 11 cases,
EO1 to EO11. They build on the stage 6b structural corpus ([`cad_structure_cases.json`](../../../tests/simcase/cad_structure_cases.json)): its fixtures, its closed forms,
its registered P1 errors and its quadratic limits. [`test_cad_order2_corpus.py`](../../../tests/simcase/test_cad_order2_corpus.py)
recomputes every bound from 6b's numbers by the rule each case states, and the closed forms, without an implementation.

## Bounds and their reasons

- **Exact (EO1, EO2, EO3, EO7):** linear displacement fields and uniform temperatures are in the P2 space, so 6b's 1e-9
  tolerances hold, edge nodes included.
- **Bending (EO4, EO5):** the engine's registered rules for its own bending cases (`mechanics_thermoelastic3d.md`,
  TQ2 and TQ3: e(P2) ≤ e(P1) / 5; TQ8 for the strip: at most half) applied to 6b's registered P1 errors at the same
  meshes. The targets are 6b's quadratic limits, uncertain by 4.3e-4 and 1.3e-3 relative, below every bound; no
  decrease is required, since a P2 error can fall below that uncertainty.
- **Curved faces (EO6):** section 15.2 keeps straight edges, so the faceted inner face's O(h²) error stays. The bound
  is the linear run's own registered error, with order ≥ 1.5 and EL5's finest bound; a fivefold gain is not expected.
- No bound is set from an order 2 run, and none is changed after one.

## Cases

| Case | Status | Title | Based on | Expected |
|---|---|---|---|---|
| EO1 | registered | A bar in tension at order 2: every node exact, as at order 1 | EL1 | every EL1 expectation (1e-9); end-face mean 0.02 mm; edge nodes on the bar field; `mesh.element_order` 2 and `quadratic_nodes` = the mesh's edges; the work identities |
| EO2 | registered | The patch test at order 2: the linear field with shear and an offset, exact | EL2 | every EL2 expectation, edge nodes included |
| EO3 | registered | Heated bars at order 2: free expansion and a held bar, exact | TE1, TE2 | every TE1 and TE2 expectation; every node's temperature the held one |
| EO4 | registered | A cantilever at order 2: within a fifth of the linear run's error at every mesh | EL3 | target 6b's quadratic limit −0.20019 mm; P2 error ≤ EL3's P1 error / 5 = 0.0407, 0.0164, 0.00473 (h 4, 2, 1); no decrease required |
| EO5 | registered | The bimetal strip at order 2: within half the linear run's error at every mesh | TE4 | target 6b's limit −0.69214 mm; P2 error ≤ TE4's P1 error / 2 = 0.157, 0.0510, 0.0132 (h 2, 1, 0.5) |
| EO6 | registered | Lame at order 2: straight edges keep the faceted geometry's h^2 error | EL5 | target 0.0145 mm; P2 error ≤ EL5's P1 error (0.0236, 0.0060, 0.0015); order ≥ 1.5; finest ≤ 0.003012 |
| EO7 | registered | One bonded and one separated contact at order 2: the pulled pair exact, the separated block still | new (stacked_bond's material) | B's end-face mean F × 40 mm / (E w t) = 0.04 mm (1e-9); C's displacement 0; ~A|B bonded (shared nodes), ~B|C separated (own nodes); reactions −F and 0 |
| EO8 | registered (amended 2026-12-23) | Order 1 written or absent: the record identical to the bit | EL1, TE4, EL5 | for EL1, TE4 and EL5, the key absent and 1 written give fields, values, mesh and key equal to the bit; only the summary echoes the key. Exception (the user's decision of 2026-12-23): in a record a bonded contact splits (`analysis_adapter` 3), `surface` and `analysis_adapter` may differ; every surface vertex off the contact's rim keeps its values to the bit. |
| EO9 | registered | The key's reader refusals | EL1 | 0 and 3 `CAD_RANGE`; 1.5, "2" and true `CAD_SCHEMA`; on a heat study, a version 15 document or out of order `CAD_SCHEMA`; path `/studies/<i>/element_order` |
| EO10 | registered | CAD_ELEMENT_ORDER: heat_study, tables, meshes, and the first that applies | TE4, the 7b and 7d studies | `CAD_ELEMENT_ORDER` with each reason's params; heat_study when two apply; before meshing |
| EO11 | registered again 2026-12-23 | CAD_MESH_LIMIT unknowns: refused at 2 before meshing where 1 is accepted, and the estimate an upper bound | EL1 (its plate); EO4–EO6's meshes | estimate 2.5 e + 91.81 e^(2/3) (section 15.6); 0.002 mm below the crossing with the current limit (820 000, provisional) `CAD_MESH_LIMIT` `unknowns` at 2 with `estimate`, `limit`, `tetrahedra`, `volume_tetrahedra`, accepted at 1; 0.002 mm above it not refused; on every run of the plate (h 2, 1, 0.7) and EO4–EO6, counted unknowns 3 (N + E) ≤ the estimate. Before: the estimate 3 (N + (N + T)), changed after registration |
