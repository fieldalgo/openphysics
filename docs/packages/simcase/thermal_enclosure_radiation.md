# Radiation exchange between surfaces in heat documents (`enclosure_radiation`)

`thermal.steady2d` planar region documents and `thermal.steady3d` documents take
`enclosure_radiation`: boundaries that exchange grey diffuse radiation with each other across the
empty space of the geometry (a cavity, the gap between two bodies) and with the surroundings
through whatever they do not see of each other. The solve is galerkin's
[2D](../galerkin/enclosure_radiation.md) or [3D](../galerkin/enclosure_radiation_3d.md) enclosure
exchange, with the view factors it computes; its physics is validated there.

```json
"physics": {"heat": {
  "type": "thermal.steady2d",
  "prescribed_temperature": {"bottom": "1000 K", "top": "500 K"},
  "enclosure_radiation": {"outer": {"emissivity": 0.8, "ambient_temperature": "300 K"}}
}}
```

## Input

- `enclosure_radiation`: `{boundary name: {"emissivity": <number in [0, 1]>, "ambient_temperature":
  "<K>"}}`, the same form as `radiation`. A name is a boundary name as `radiation` takes it: in 2D
  a side, a boundary tag (the boundary of a void feature, such as `outer`) or an exterior selection;
  in 3D a tag, a named boundary selection, a provenance name or a feature id. Every listed face
  exchanges with every other listed face it sees, and with the surroundings at its own ambient
  temperature through the rest of its view.
- The emissivity is a bare JSON number; an emissivity outside [0, 1] and an ambient temperature at
  or below 0 K are refused at their own paths (`E-DOMAIN`). An empty object is the same as an
  absent key.
- Every exterior face, listed or not, is opaque. A listed face may also carry `convection`,
  `natural_convection` or an `inward_heat_flux`, but not `radiation`: a boundary takes one radiation
  model, also where two names share mesh edges or faces.
- The exchange does not count as an anchor: a document still needs a prescribed temperature, or a
  `convection`, `natural_convection` or `radiation` that holds the temperature.

## Refusals (before the solve)

| Document | Refusal |
|---|---|
| an axisymmetric component | `E-CONTRACT` at `physics.<n>.enclosure_radiation` (no view factors between surfaces of revolution) |
| `thermal.transient2d`, `thermal.transient3d` | `E-CONTRACT` at `physics.<n>.enclosure_radiation` (the transient solves do not take it) |
| a rectangle document | `E-CONTRACT` at `physics.<n>.enclosure_radiation` |
| one name in both `radiation` and `enclosure_radiation` | `E-CONTRACT` at `physics.<n>.enclosure_radiation.<name>` |
| a 3D document listing more than 3000 mesh faces | `E-DOMAIN` at `physics.<n>.enclosure_radiation`, with the count (galerkin's limit; the view factors grow as the square of the count) |
| an unknown name | `E-SELECTION-UNKNOWN` at `physics.<n>.enclosure_radiation.<name>` |
| a name on a fully prescribed-temperature face | as for `radiation` |

The words of the kind refusals are *physics.<n>.enclosure_radiation: radiation exchange between
surfaces is read by thermal.steady2d (planar region documents) and thermal.steady3d; <reason>*.
simcase's 3D documents have no thermal contact key, so that combination does not arise.

## Results

The result format, the layout and the saved arrays do not change. The summary adds the
`enclosure_radiation` inputs and the total outward exchange,
`outward_enclosure_radiative_heat_rate_per_depth` (W/m, 2D, with the depth total in W) or
`outward_enclosure_radiative_heat_rate` (W, 3D), the sum of galerkin's nodal rate (positive leaves
the body); `outward_heat_rate` and the heat balance count it. galerkin gives the rate per node, not
per face, so a total per boundary name is not reported. The saved nodal arrays do not hold the
exchange: their nodal balance closes only with it, which the summary holds as a total.

A 3D run adds the diagnostic `W-ENCLOSURE-BALANCE` at `physics.<n>.enclosure_radiation` when galerkin gives its
`EnclosureBalanceWarning`: surfaces that enclose a cavity, or close on themselves but for at most 2 % of their view, exchange with the ambient
temperature more than 3 % of the heat they exchange with each other. If they do not enclose the cavity it asks whether
there is a real opening that small; otherwise the heat is an error of the view factors. Running `result.doc` again
takes the entry back first
([rule and measured errors](../galerkin/enclosure_radiation_3d.md#balance-of-a-closed-enclosure)).

## Studio

Studio's screens have no payload for the exchange yet. The server refuses a nonempty
`enclosure_radiation` by name before any job starts: on the 2D region routes (steady and transient)
`invalid_document` with `path` `physics.<n>.enclosure_radiation`; on the 3D run route 400 `E-CONTRACT`
at that path, which the builder's check reports under Run. The words are
*physics.<n>.enclosure_radiation: Studio has no payload for radiation exchange between surfaces yet;
run the document with simcase*. The screens are unchanged.

## Validation (2026-12-15)

Registered before the implementation; `tests/simcase/test_enclosure_radiation_documents.py` and
`tests/simcase/test_studio_enclosure_radiation.py`. The documents: two 2 mm strips, 100 mm wide,
facing across a 10 mm gap (2D), and a 10 mm cube with a 4 mm cavity (3D).

| Check | Result |
|---|---|
| E1: `run` against a direct engine call with the test's own `enclosure_radiation` argument (same mesh and other arguments), SHA-256 of the temperature | equal, 2D and 3D |
| E2: every emissivity 0 against the document without the key | bit for bit, 2D and 3D |
| E4: each refusal above, the engine not called; the 3D face limit lowered to 10 in the test | met |
| S1: Studio refusals | met |
| Per-boundary outward rate in the summary (the registered result) | **registered, not met**: the total only, since galerkin's rate is nodal and a node may border two listed names |

Recorded (expectation written before the run): R1, two black strips (emissivity 1, surroundings 1 K,
k = 1e5 W/(m K) so each face is nearly isothermal) at d/w = 0.1:
F21 = (T2⁴ − q2/(w σ)) / T1⁴ = 0.904988 against Hottel's crossed-strings value √(1 + (d/w)²) − d/w =
0.904988, a relative difference of 2.2e-9 (expected within 1 %). Post hoc (not registered): the
heat balance of both test documents closes to ≤ 1e-12 relative with the exchange counted; the closed
3D cavity's net outward exchange is −8.9e-9 W, as a closed enclosure exchanges no net heat.

## Limits

- Steady planar 2D and steady 3D only; not axisymmetric, not transient, not in Joule or thermoelastic
  documents, not in Studio. In a multiphysics document the `thermal.steady3d` entry takes it.
- One total per document, not per boundary name.
- At most 3000 listed faces in 3D; in 2D galerkin's cost grows as the square of the listed edges.
- A closed 3D enclosure in which one surface hides part of another loses heat to the ambient temperature through the
  error of the view factors; `W-ENCLOSURE-BALANCE` says when that is large (Results).
- Grey, diffuse, opaque surfaces; no participating medium.
