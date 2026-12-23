# 2D electrochemistry (`electrochemistry.secondary2d`, `electrochemistry.tertiary2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/electrochemistry2d.md)

[Documentation home](../../README.md)

The two types solve current distributions in a planar electrochemical cell through
[`galerkin.electrochemistry`](../galerkin/electrochemistry.md), on P1 triangles, per metre of depth:

- `electrochemistry.secondary2d` is an Ohmic electrolyte of uniform composition. With every electrode a prescribed
  potential it is the **primary** distribution. With Butler–Volmer or linear electrodes, or a porous electrode, it
  is the **secondary** one.
- `electrochemistry.tertiary2d` transports dilute species, steady or in time (the **tertiary** distribution).
  Transport is either Nernst–Planck with electroneutrality, or diffusion in a supporting electrolyte with an Ohmic
  potential.

The geometry is a version 1 block with one `2d` component, meshed by `mesh.element_size` on the region route of
[`em.electrostatics2d`](em_electrostatics2d.md). A void feature is an insulating hole, and its border is the
boundary `outer`.

```python
from simcase import Document, run

cell = run(Document.load("examples/simcase/electrochemistry_secondary_cell.json"))
cell.inward_current_per_depth()   # {"left": 2.88e-3, "right": -2.88e-3} A/m, positive entering the electrolyte
layer = run(Document.load("examples/simcase/electrochemistry_binary_layer.json"))
layer.concentration["M"]          # (N,) mol/m^3 at the nodes
layer.summary()["relative_species_balance"]
```

Shipped examples:
- [`electrochemistry_secondary_cell.json`](../../../examples/simcase/electrochemistry_secondary_cell.json):
  - a 2 mm × 1 mm cell with an insulating rod;
  - a Butler–Volmer anode (α_a = 0.3, α_c = 0.7) at 0.1 V on the left, against a counter electrode held at 0 V.
- [`electrochemistry_binary_layer.json`](../../../examples/simcase/electrochemistry_binary_layer.json): a binary
  electrolyte (z₊ = 2, z₋ = −1) depositing its cation through a 1 mm Nernst layer.
- [`electrochemistry_porous_transient.json`](../../../examples/simcase/electrochemistry_porous_transient.json):
  - a porous electrode behind a porous separator, with the binary electrolyte held at the separator's outer face;
  - its collector is stepped to −50 mV for 1 s.

## Materials

A region's material is a local record. Its `electrical_conductivity` (S/m) is the electrolyte's, and in a porous
region the effective conductivity there.

- **When it is read:** by `electrochemistry.secondary2d`, and by `electrochemistry.tertiary2d` with
  `"transport": "supporting-electrolyte"`.
- **Nernst–Planck:** the conductivity follows from the concentrations. A given value is reported as
  `I-UNUSED-PROPERTY`.
- **No library records:** physmat's library has no electrolyte records.

## Physics keys

**Both types:**
- `temperature`: required (it sets f = F/(R T)).
- `electrodes: {boundary: reaction}`: one reaction per boundary. Boundaries that share mesh edges, such as a side and a selection on it, may not both have one, nor one an electrode and the other a prescribed potential. A reaction takes:
  - `exchange_current_density`: required;
  - `electrode_potential`: required on a boundary;
  - `kinetics`: `"butler-volmer"` or `"linear"`, required;
  - `anodic_transfer_coefficient` and `cathodic_transfer_coefficient`: default 0.5;
  - `equilibrium_potential`: default 0 V.
- `prescribed_electric_potential: {boundary: V}`: a primary electrode or a reference.
- `inward_current_density: {boundary: A/m^2}`: secondary, and tertiary's supporting mode.
- `porous_electrodes: {region: {...}}`:
  - `specific_interfacial_area`;
  - `electrical_conductivity`, the solid's effective conductivity;
  - `porosity` and `effective_transport_factor`, default 1;
  - `reaction`: the electrode keys without `electrode_potential`.
- `prescribed_electrode_potential: {boundary: V}`: a porous electrode's current collector.

**`electrochemistry.tertiary2d` adds:**
- `transport`: `"nernst-planck"` or `"supporting-electrolyte"`, required.
- `species: {name: {charge_number, diffusion_coefficient}}`.
- `eliminated_species`: required with Nernst–Planck. Electroneutrality solves for this species, and the engine is
  given it last whatever its written place (the engine eliminates its last species, and the order of JSON keys
  carries no physics here).
- In each reaction: `electrons` (default 1), `stoichiometry`, `anodic_orders`, `cathodic_orders` and
  `reference_concentration`, keyed by species. With Nernst–Planck, Σ z ν must equal `electrons`.
- `bulk: {boundary: {"concentration": {species: c}, "electric_potential": V}}`: every species. With Nernst–Planck
  it must be electroneutral to 1e-12.
- `prescribed_concentration` (supporting mode only) and `inward_species_flux`.
- `initial_concentration: {species: c}`: required for a transient run. Without it the engine would start from the
  first bulk boundary's values, which depends on key order.
- `porous_media: {region: {porosity, effective_transport_factor}}`: an inert porous region (a separator).

**Boundaries.** A boundary takes at most one condition. A boundary that no key names is insulated (no current and
no species flux), reported as `I-DEFAULT-BOUNDARY`. The note compares curves, not names: a side whose curves all lie
under a named boundary selection has no note, and a side partly under one says "part of boundary … has no
condition".

**Study.**
- Secondary: `{"type": "single"}`.
- Tertiary: `{"type": "single"}` (steady), or `{"type": "transient", "time": ...}` (backward Euler at those times,
  from `initial_concentration`). A steady tertiary run needs a bulk boundary: a closed cell has no steady solution.

**Units.**
- **Concentration:** mol/m^3 or `mmol/cm^3`. `mmol/cm^3` equals mol/L; physmat has no litre symbol.
- **Diffusion coefficient:** m^2/s or cm^2/s.
- **Species flux:** mol/(m^2 s) or mol/(cm^2 s).
- **Electrode potential:** V or mV.
- **Interfacial area:** 1/m or 1/cm.
- **Exchange current density:** A/m^2, mA/cm^2 or A/cm^2.

**Not taken here.** Each is refused by name:
- convection with a given flow (the engine's convective transport is being added separately);
- volume sources (galerkin-only, for manufactured solutions);
- homogeneous reactions;
- `element_order`;
- more than one reaction per electrode;
- an axisymmetric or 3D component;
- a format 0.2 document;
- `results.plots`.

## Results

`Electrochemistry2DRunResult` (steady) and `Electrochemistry2DTransientRunResult` (the fields are those of the last
time; `solved.states` holds every time) give:
- `electric_potential`;
- `electrode_potential` (porous electrodes only);
- `concentration` per species;
- `inward_current_per_depth()`;
- `units`, the unit of each field and number.

`fields.npz` holds the mesh, `electric_potential`, `electrode_potential` (porous electrodes) and `concentration`
(species × nodes, in the summary's `species` order). A transient run adds `time`, and each field gains a leading
time axis (state 0 is the initial state).

**The summary gives, per boundary and region:**
- **Currents.** The inward current per depth and its total over `depth`, positive entering the electrolyte: an
  electrode's anodic current is positive. The Faradaic current of each porous region.
- **Charge balance.** `relative_charge_balance` = |Σ inward currents| / the largest of them.
- **Species balance.** `relative_species_balance` per species:
  - steady: |Σ inward and reaction rates| / the largest rate of any species;
  - transient: |Δ∫ε c − Δt Σ rates| / ∫ε c over the last step, and in `steps` over each step.
- **Overpotential.** `maximum_overpotential`, the largest |η| at the nodes of each kinetic electrode
  (η = V_e − φ − U) and of each porous electrode (η = φ₁ − φ − U). This is the engine's activation overpotential at
  the reference concentrations, not a concentration overpotential.
- **Concentrations.** The minimum and maximum of each species. `W-NEGATIVE-CONCENTRATION` is added when one falls
  below zero: P1 transport without upwinding can undershoot. `simcase run --strict` then exits 3 (the results are
  written) unless the physics block acknowledges it with `"accept": {"W-NEGATIVE-CONCENTRATION": "<reason>"}`.
- **Nodes of two boundaries.** Where two boundaries fix a potential or a species' concentration at different values and
  share a node, **the node keeps the value set last**: `bulk`, then `prescribed_concentration`, then
  `prescribed_electric_potential`, each in the order written. This is the reverse of
  [`em.electrostatics2d`](em_electrostatics2d.md#shared-nodes-the-order-of-prescribed_electric_potential-decides).
  `corner_nodes_taken_from` counts these nodes, `{field: {boundary: {the boundary whose value it holds: nodes}}}`,
  with a level per species under `concentration`. It is empty when there are none. The currents and rates at the node
  are shared between the boundaries by edge length, whichever value it holds.
- **Potentials that meet.** `W-POTENTIAL-JUMP` is added where two boundaries fix the potential at different values
  (`prescribed_electric_potential`, a `bulk` potential, or two current collectors) and share a node. The current
  density there goes as κ V/(θ r), so the current through each grows by (κ V/θ) ln 2 at every halving of the element
  and is a value of the mesh. Leave an insulating gap, or use the current of a boundary away from the corner.
- **Concentrations that meet.** `W-CONCENTRATION-JUMP` is added where two boundaries (`bulk`, `prescribed_concentration`)
  fix a species at different concentrations and share a node: the rate through each changes by (D Δc/θ) ln 2 at every
  halving of the element, with opposite signs, and is a value of the mesh. Their sum is not affected.
- **The distribution:** primary, secondary or tertiary with its transport.
- **The solve:** Newton iterations and the final relative residual.

**A solve that does not converge.** When the engine's Newton iteration does not reach its tolerance, or its line
search finds no decrease, the run is refused with `E-SOLVE-STOPPED` at `physics.<entry>`, keeping the engine's words
(its iteration and relative residual). No result is returned. The refusal gives one next step: run with the electrode
potentials nearer equilibrium (or smaller exchange current densities) and approach the wanted value over several runs. For a transient run the refusal says only that one of the study times failed: the engine
does not name the step.

The engine starts each porous electrode's solid potential at 0 V away from its collector (and the electrolyte at the
first bulk potential, else 0 V), so an electrode with a large equilibrium potential starts far from its solution: in
a cell of two porous electrodes at 0.1 V and 3.9 V, 0.5 V and more did not converge and 3 V and more ended in an
exactly singular factorisation, which the engine raises as a bare `RuntimeError`. Both are refused with
`E-SOLVE-STOPPED`, and when a porous electrode starts more than 0.3 V from equilibrium the refusal names it and its
start overpotential and gives this next step: write that electrode's equilibrium potential as 0 V and lower its
collector potential by the same amount. For an electrode whose solid touches no other, the overpotentials, currents
and concentrations do not change (the same cell shifted to 0 V and to 0.05 V gives the same currents to 1e-9); its
electrode potential is then measured from its equilibrium potential.

The currents, rates and Faradaic currents are the engine's own numbers, so the balances check what the engine
reports. A `prescribed_concentration` boundary that meets a bulk boundary at a corner is one of the checked cases
(`test_a_concentration_tag_meeting_the_bulk_at_a_corner_balances`).

## Validation

`tests/simcase/test_electrochemistry2d.py` holds the checks registered before implementation (2026-12-22, with one
amendment that fixed which check must catch a swapped transfer coefficient and asked for the slot-by-slot input
check). Measured on Linux x86-64, Python 3.12, 2026-12-22, under `OPENBLAS_CORETYPE=Haswell`. Every gate also holds under `SkylakeX`, where T1 gives 6.9e-16 and 7.1e-16, the T4 collector 3.4e-14 and T5 1.3e-15; the other numbers agree to the digits shown.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| K1 | `simcase.run` against the engine called on simcase's mesh with arguments the test builds from the document's JSON with its own unit table. Cases: primary; Butler–Volmer (0.3/0.7); linear; porous with a separator, collector and inward current; binary Nernst–Planck; three ions with the eliminated species written first; supporting mode; transient Nernst–Planck with a porous electrode and a porous separator (5 times); and the three examples | every field and per-boundary number bit-identical; the summary's totals, balances and maximum \|η\| equal to the test's own | identical, all 11 |
| K2 | a document in canonical units against one with every unit-bearing value in a second unit (secondary, steady and transient tertiary) | SI inputs equal slot by slot, then results bit-identical; every unit-bearing slot of both types written in two units | equal; identical; all covered |
| T1 | Nernst layer, supporting electrolyte, f V = −40, against the closed form | 0.999 ≤ i/i_lim ≤ 1 + 1e-6; profile ≤ 1e-4 of c_b | 0.9999999998 (3.5e-16 from the root); 5.3e-16 |
| T2 | binary electrolyte (z₊ = 2 reacting, z₋ = −1) at f V = −2 against Newman's binary layer, h = 0.1, 0.05, 0.025 mm | ≤ 1e-3 at the finest, order ≥ 1.8 | 2.8e-6, 7.4e-7, 1.8e-7; order 2.01 |
| T3 | Cottrell (a concentration step), dt ∝ h² | ≤ 1e-3 at T on the finer level, order ≥ 1.8 at T and T/4 | **at the levels first chosen (h = 0.02, 0.01 mm), 1.19e-3: registered, not met**; orders 2.13 and 2.09. Post hoc, h = 0.005 mm: 3.0e-4, orders 1.99 and 2.00 |
| T4 | Newman–Tobias porous electrode, linear kinetics, ν = 2, σ/κ = 1, h = 0.1, 0.05, 0.025 mm | η ≤ 1e-3 of max\|η\|, order ≥ 1.8; collector current = I to 1e-9 | 1.5e-3, 4.2e-4, 1.1e-4; order 1.94; 3.0e-14 |
| T5 | parallel plates with linear kinetics | ≤ 1e-9 | 2.9e-15 |
| K4 | the registered refusals by code, path and message; `I-DEFAULT-BOUNDARY`, `I-UNUSED-PROPERTY`; an engine refusal after meshing | all | all 23 |
| K7 | the three examples in two processes with PYTHONHASHSEED 0 and 1 | identical summaries | identical |

There is no 2D closed form through the document path. The region route meshes a rectangle with features, and the
engine's 2D references (eccentric cylinders, an annulus) need a circular outer boundary. The 2D behaviour rests on
K1, bit equality with the engine, whose own [validation](../galerkin/electrochemistry.md#validation) covers 2D.

Injected faults, each on a scratch copy of the checkout, with the new module and the name-list pins run:
each is caught by its registered check except G6.
- **Caught:**
  - G1, inward currents with the opposite sign: K1 and T1, T2, T4, T5;
  - G2, `mmol/cm^3` with factor 1: K2 and the physmat unit tests;
  - G3, a unit-bearing slot left out of the second-unit document: the coverage gate;
  - G4, the eliminated species left in its written place: K1;
  - G5, totals not multiplied by the depth: K1;
  - G7, the transient species balance without storage: K1's transient case;
  - G8, anodic and cathodic transfer coefficients swapped: K1's Butler–Volmer case (T1, at the limiting current,
    is not expected to catch it);
  - G9, every region given the background's conductivity: K1's porous case;
  - G10, a boundary named in two maps accepted: K4.
- **G6, the overpotential written as φ − V_e + U: registered, not met.** The summary gives the largest |η|, so the
  sign changes no output and K1's check cannot see it. Post hoc, a test of the per-node η of `overpotentials` was
  added; it catches G6.

## Limitations

- **Engine limits:** planar 2D, P1, dilute solutions, one reaction per electrode, the engine's limits.
- **Constants only:** values are constants. Position callbacks and volume sources are galerkin-only.
- **No convection** with a given flow.
- **Studio:** no page.
- **Multiphysics:** no coupling.
