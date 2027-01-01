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
  `reference_concentration`, keyed by species. With Nernst–Planck, Σ z ν must equal `electrons`. The summary's
  `reactions` gives each reaction as the engine takes it, with `electrons_defaulted` true where `electrons` was left
  out (and `simcase summary` prints "n = 1 (default)").

**The sign of `stoichiometry`.** ν_j is the number of moles of species j **produced per n electrons of the anodic
(oxidation) reaction**, and the flux of j into the electrolyte is ν_j i_n/(n F), with i_n positive anodic. A species
that the cathodic reaction consumes therefore has ν > 0, and one that it produces has ν < 0. For copper deposition,
Cu²⁺ + 2e⁻ → Cu, written in the anodic direction Cu → Cu²⁺ + 2e⁻:

```json
"left": {"kinetics": "butler-volmer", "exchange_current_density": "10 A/m^2", "electrode_potential": "-0.03 V",
         "electrons": 2, "stoichiometry": {"Cu": 1}, "cathodic_orders": {"Cu": 1},
         "reference_concentration": {"Cu": "100 mol/m^3"}}
```

At this cathode i_n < 0, so Cu leaves the electrolyte (ν i_n/(n F) < 0) and is depleted there. Written with
`"Cu": -1`, the cathode makes the copper it consumes. In a 2 mm cell (100 mol/m³, D 7.2e-10 m²/s) Cu then rose to
126 mol/m³ where it should fall to 82, and the current was 64 % too large.

**Reactions that run but are probably not the ones meant.** These are warnings at the reaction's path
(`physics.<entry>.electrodes.<boundary>` or `physics.<entry>.porous_electrodes.<region>.reaction`), taken by
`"accept"`. `simcase validate --strict` refuses them otherwise.
- `W-STOICHIOMETRY-SIGN` (supporting-electrolyte mode). A species with a positive cathodic order has ν ≤ 0, or one
  with a positive anodic order has ν ≥ 0. It is a warning, not a refusal: a product that speeds up its own
  reaction has these signs on purpose. With Nernst–Planck, Σ z ν = n already refuses a wrong sign of a single
  charged species.
- `W-REACTION-NO-SPECIES`. The reaction names no species in `stoichiometry`, or every ν is 0. Its current moves no
  species, so nothing depletes and no limit is reached. In the cell above that gave 0.0222 A/m instead of 0.0176.
- `W-REACTION-CONCENTRATION-INDEPENDENT`. The reaction has no `anodic_orders` or `cathodic_orders`, or linear
  kinetics. Its current depends on no concentration and has no limiting current. In the cell above that gave
  0.0222 A/m.
- `W-ELECTRONS-MISMATCH` (supporting-electrolyte mode). Σ z ν over the listed species differs from `electrons`.
  With `electrons` left at its default of 1 for Cu²⁺ (z = 2, ν = 1), a mole reacted carries half the charge.
  At fixed concentrations the current is exactly half; in the steady deposition cell of the tests it fell to
  0.58 times. ν = 2 with
  n = 2 is the same fault from the other side. A reaction whose other ions are not listed as species is the
  honest exception: acknowledge it with `accept`.

Signs are checked only for species with a reaction order, and through Σ z ν for charged species. A neutral product
written with the wrong sign is not seen. A `reference_concentration` given in the wrong unit is not checked either.
1000 times too small, it made the current 6.5 times too high in one measured case.
- `bulk: {boundary: {"concentration": {species: c}, "electric_potential": V}}`: every species. With Nernst–Planck
  it must be electroneutral to 1e-12.
- `prescribed_concentration` (supporting mode only) and `inward_species_flux`. On shared mesh edges a species takes one concentration, and no
  flux where its concentration is prescribed.
- `initial_concentration: {species: c}`: required for a transient run. Without it the engine would start from the
  first bulk boundary's values, which depends on key order.
- `porous_media: {region: {porosity, effective_transport_factor}}`: an inert porous region (a separator).

**Boundaries.** A boundary takes at most one condition. A boundary that no key names is insulated (no current and
no species flux), reported as `I-DEFAULT-BOUNDARY`. The note compares curves, not names: a side whose curves all lie
under a named boundary selection has no note, and a side partly under one says "part of boundary … has no
condition". Two names on the same mesh edges, such as a side and a selection on it, may not be an electrode and a
`bulk`, or an electrode and a `prescribed_concentration` of a species in its `stoichiometry`: what the reaction makes or uses would have no
effect where the concentration is held.

**Study.**
- Secondary: `{"type": "single"}`.
- Tertiary: `{"type": "single"}` (steady), or `{"type": "transient", "time": ...}` (backward Euler at those times,
  from `initial_concentration`). A transient run is a study of `electrochemistry.tertiary2d`, not a type of its own.
  A steady tertiary run needs a bulk boundary: a closed cell has no steady solution.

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

`fields.npz` is written only with `"results": {"save_fields": true}`. It holds the mesh, `electric_potential`,
`electrode_potential` (porous electrodes) and `concentration` (species × nodes, in the summary's `species` order). A
transient run adds `time`, and each field gains a leading time axis (state 0 is the initial state).

The current against time is in `summary.json` whatever `save_fields` says. `steps` holds one entry per study time
after the first, each with its `time` and that state's currents, balances and concentrations; the top-level numbers
are those of the last time:

```python
steps = result.summary()["steps"]
[(s["time"]["value"], s["inward_current_per_depth"]["left"]["value"]) for s in steps]
```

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
  below zero, and names both possible causes:
  - P1 transport without upwinding can undershoot: refine the mesh;
  - a stoichiometric number has the opposite sign, so a reaction consumes a species it should produce: check the
    sign. The warning names `W-STOICHIOMETRY-SIGN`'s path where that was raised.

  In a transient run that falls clearly below zero (below −1e-3 times the largest initial concentration), the time
  step may also have several solutions, and the warning adds: take smaller steps. The engine then also raises a
  `UserWarning`. The refusal of a restarted first step at a clearly negative concentration says to check the signs
  first, then to take smaller steps. `simcase run --strict` exits 3 on the warning
  (the results are written) unless the physics block acknowledges it with
  `"accept": {"W-NEGATIVE-CONCENTRATION": "<reason>"}`.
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
- **The solve:** Newton iterations and the final relative residual, and `rounding_floor_excess` per current row group
  (the engine's: above 1 the rounding floor of the terms at their absolute level set the row's scale; the run log
  prints it then). `W-ROUNDING-RESOLUTION` (at `porous_electrodes`, or at the entry for the electrolyte) when that floor
  is above 1e6 times the rows' own scale: a potential difference there is resolved only to about eps |φ| / Δφ, and the
  message gives that number when it is finite and names the electrode whose own rows have the largest excess. Its
  currents may be wrong or zero: between 1e6 and 1e10 the review measured errors of 1e-4 at an excess of 5.6e7 and up to
  1 % at 1.3e10. Measure potentials from a nearby level where the inputs allow it. Above 1e10 the run is refused (next
  section).

**A solve that does not converge.** When the engine's Newton iteration does not reach its tolerance, or its line
search finds no decrease, the run is refused with `E-SOLVE-STOPPED` at `physics.<entry>`, keeping the engine's words
(its iteration and relative residual). No result is returned. The refusal gives one next step: run with the electrode
potentials nearer equilibrium (or smaller exchange current densities) and approach the wanted value over several runs. For a transient run the refusal says only that one of the study times failed: the engine
does not name the step. Two of the engine's stops have their own next step:
- an accepted state whose porous electrode's current rows have a rounding floor above 1e10 times their own scale
  ("...: its currents may be wrong or zero"), in a document that drives a current. A current density or source, or
  collectors whose potentials minus U differ, drive one; a cell with none is accepted at zero current with
  `W-ROUNDING-RESOLUTION`. The next step: measure the potentials from a nearby level (an equilibrium potential and
  its collector lowered together), or ask for a larger current;
- a restarted first step that reached a clearly negative concentration (next section), or one whose currents and
  those of the same interval in two half steps have opposite signs or differ by a factor of two (the step is too
  coarse, or has more than one solution): take smaller steps throughout the study, or refine the steps where the
  current changes. A small first step alone does not help when the next step is long.

**Is a time step fine enough?** The engine judges some steps by taking the same interval again as two half steps
from the same start:
- which steps: the first step always; a later step when it is longer than twice the last judged one, when a
  species falls by more than half of its start of step, or when the last judged step was doubtful (an estimate
  above 1 %, half the threshold below, or a disagreement), until a judged step is quiet again;
- what is compared: each electrode's current (a porous electrode whose current is set: its mean solid potential).
  Electrodes at rest, whose currents are within 1e-9 of the largest or of their own scale, are skipped.

A judged step gets one of two warnings, one per porous electrode (or at the entry for a boundary electrode), with
the first such step's words and the number of judged steps concerned:
- `W-STEP-HALVES-DISAGREE`: the currents have opposite signs or differ by a factor of two (on a restarted first step,
  the refusal above);
- `W-STEP-ERROR-ESTIMATE`: otherwise, when the step-doubling estimate of the current's error,
  2 |I − I_half| / |I_half| (backward Euler is first order), is above 2 %. Its words give the number of judged
  steps above 2 % and name each by its time and estimate. When there are more than 10, they name the 10 largest
  (in time order) and say how many more are counted but not named. The summary gives every judged
  step's estimate in `step_error_estimates`.

The threshold was chosen on development cases for a 5 % limit on the true error. The estimate is local: a later
step also carries error from earlier steps, and unjudged steps are not estimated at all. The
[validation](#a-time-step-against-two-half-steps) gives the measured rates.

**A first step after a jump is wrong by nature.** A potential or concentration step at the start makes the current
change faster than any one backward-Euler step resolves. At the limiting current (a Cottrell step) the first step's
current is about 75 to 81 % too large whatever its length, and later steps carry that error until it decays:
- with [0, 20] s, 0.1155 A/m against 0.0653;
- with [0, 5, 10, 15, 20] s, +77 % at 5 s and +11 % at 20 s;
- with 0.5 s steps, 81 % at the first step and still 5 % at 4 s, against fine steps on the same mesh.

The warning says so on a first step. It does not hide the error: grade the times, and do not read the first steps'
currents.
- **Growth.** Let the steps grow by at most a factor of 1.2. Measured post hoc on the defect's cell at the limiting
  current (0.02 mm mesh, first step 0.5 s, to 60 s; against fine steps on the same mesh), the error the later steps
  settle at is:

  | step growth | 2 | 1.5 | 1.3 | 1.2 | 1.1 |
  |---|---|---|---|---|---|
  | error from 5 s on | 13 % | 7.5 to 7.9 % | 4.9 to 5.2 % | 3.4 to 3.7 % | 1.8 to 2.1 % |

  With a factor of 2, no step falls below 5 %. With 1.2, every step from 2.6 s on is below it.
- **A lower bound on the first step.** The cells at the electrode must be smaller than sqrt(D dt) of the first
  step. A first step much shorter than h²/D, for cells of size h, gives a current that the mesh, not the step,
  makes wrong. Its halves see the same error, so the step-doubling estimate does not show it.

**Cells too large for the diffusion layer: `W-LAYER-UNRESOLVED`.** At each study time t (from the start), an
electrode is unresolved when both hold:
- its cells are larger than sqrt(D_min t). The cells are measured normal to a boundary electrode (a porous
  electrode: the largest sqrt(2 area) of its triangles), and D_min is the smallest diffusion coefficient of the
  species its reaction names, times the effective-transport factor;
- a species of the reaction has changed there by more than 3 % of its largest initial concentration.

The warning names the electrode, the last unresolved time and t* = h²/D_min, with one significant digit. The
currents before t* are made wrong by the mesh. The currents after it are resolved by the mesh: a run that starts
with small steps is spoiled only in its early currents. The time steps can still leave an error after t*: with
steps growing by a factor of 2, the currents stay 12 to 13 % off, so the step warning stays relevant there. Read the currents from t* on, or refine the mesh at the electrode.
It needs no extra solve. A run that ends before the surface concentration has moved by 3 % is not judged; its
current can still be wrong.

`simcase run --strict` exits 3 on either code (the results are written) unless the physics block acknowledges it
with `"accept": {"<code>": "<reason>"}`. The same `accept` takes `W-NEGATIVE-CONCENTRATION`, and each code is
acknowledged on its own (galerkin's electrochemistry page: which steps are judged, and what it costs).

**Regions that meet at a point only.** Where two regions of the electrolyte, or of the porous solid, that conduct well touch at a point among ones over 20 times
poorer, the current there depends on the mesh, and the run warns with `W-CONTACT-WITHOUT-AREA`: see [what is looked at](contact_without_area_currents.md).

**A porous solid far from 0 V.** A steady solve starts from zero overpotential: each porous electrode's solid at its
collector's potential, or at U plus the electrolyte's start where it has none, and, where no electrolyte potential is
given, the electrolyte at the mean over the held electrodes of collector potential minus U (galerkin's electrochemistry
page). A transient run starts from the initial state, each porous solid at 0 V. If its first step stops there, the step
is solved once more from the zero-overpotential start; the concentrations stay at their initial state. In a cell of two
porous electrodes at 0.1 V and 3.9 V (collectors 0 and 3.6 V), the first step from 0 V ended in an exactly singular
factorisation; it now converges from the restart, with the currents of the same cell shifted to 0 V to 1e-9. Only a
stopped first step is retried. Measured on the electrochemistry tests and the shipped examples, without the engine's porous electrode tests: the converged calls that give an electrolyte potential are bit-identical (265 steady, 29 transient). Without one, steady calls changed by at most 7.1e-10 (21 of 103), in no more iterations; restarted transient runs changed by at most 9.3e-12, and runs that converge from 0 V are bit-identical. In the review's random cells, 23 of 50 transient and 17 of 17 steady cells changed, by at most 1.3e-10. In the engine's porous electrode tests some steady calls take more iterations (see the engine's page, [Formulation](../galerkin/electrochemistry.md#formulation)).

The potentials are algebraic (no double-layer capacitance), so where the step has a single solution the start does not
choose it. A product that speeds up its own reaction can give a step a second solution, with a concentration below zero
and a current of the wrong sign. A restarted first step that reaches a clearly negative concentration is refused;
any other step that does gets the `W-NEGATIVE-CONCENTRATION` advice to take smaller steps. The rule does not catch a
second solution whose concentration is only slightly negative.

The summary gives `first_step_restarted`, `first_attempt` (why the first attempt stopped, in the engine's words; empty
when the step was not restarted), `first_step_halved` (whether the first step was also taken as two half steps to
judge it; true since the first step is always judged), `halved_steps` (the indices of the steps taken again as two
half steps to judge them, a list of ints, as the engine's `halved_steps`), `step_error_estimates` (per judged step,
by its index as a string, each compared electrode's step-doubling estimate) and the info note `I-FIRST-STEP-RESTARTED` at `physics.<entry>`. The note
states why the first attempt stopped, for example the Butler-Volmer exponent overflowing at an overpotential the Newton
step reached. A first step
that stops from both starts is refused with `E-SOLVE-STOPPED`, saying it stopped from both. A singular factorisation, which the engine raises as a bare `RuntimeError`, is refused the same way. Shifting an
electrode's equilibrium potential and its collector potential by one amount keeps its overpotentials, currents and
concentrations (for an electrode whose solid touches no other); its electrode potential is then measured from its
equilibrium potential.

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

### A time step against two half steps

`tests/simcase/test_electrochemistry_step_estimate.py` holds the checks of the step-doubling estimate, registered
before implementation (2026-12-24, with one amendment that added four accurate held-out cases). Measured on Linux
x86-64, Python 3.12, 2026-12-24.

- **The limit and the threshold.** The limit L on the true relative error of a current is 5 %. The threshold τ on
  the estimate 2 |I − I_half| / |I_half| was registered as the largest of {5, 4, 3, 2.5, 2, 1.5, 1} % that, on the
  development cases alone, (a) exceeds the estimate of every judged step whose true error is above L and (b) makes
  no run below L/2 warn. That rule gave τ = 2 %. At 2.5 %, one step (true error 7.2 %, estimate 2.50 %) is missed.
- **The true error** is taken against the same document on the same mesh in 32 and 64 substeps per interval,
  Richardson-extrapolated (uncertainty at most 7.4e-4). Spatial error is not part of it.
- **The cases.** The development cases are copper deposition at the limiting and at a mixed-controlled current, in
  one to 55 steps. Then 14 held-out cases were run once:
  - Cottrell steps at other D and cell lengths;
  - porous transients;
  - Nernst–Planck deposition, coarse and graded;
  - two galvanostatic steps;
  - mixed control.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| P1 | held-out runs whose largest true error exceeds L | every one warns | 4 of 4 (true errors 0.73 to 0.77) |
| P2 | held-out runs whose largest true error is below L/2 | at most 1 warns (at least 3 such runs) | 0 of 10 |
| P3 | judged held-out steps whose true error exceeds L | reported | 3 of 3 above τ |
| P4 | the shipped examples | none warns | none (the porous transient: estimate 1.4e-6) |

The estimate against the true error at judged steps:
- 1.07 to 1.23 at a first step at the limiting current;
- 0.7 to 0.85 at a first step too short for the mesh to resolve;
- 0.3 to 0.7 at later judged steps of a geometric grading, which carry error from unjudged steps.

**A limit: unjudged steps can hide errors.** In a graded run at ratio 1.3 (geometric times from 0.01 s), steps 3
to 6 were wrong by 10 to 73 % and none of them was judged. The growth rule never fires there: steps 2 to 9 are
shorter than the first step (0.01 s), which stays the reference until a step exceeds 0.02 s. The run warned only
through its first step (estimate 3.5 %).

**Judging the steps after a doubtful one** (a second amendment, before its runs). A judged step above 1 % (τ/2), or
one that disagrees, now makes the next step judged. Its gates were run once:
- three new graded runs at ratios 1.2, 1.3 and 1.6, with other D and cell lengths. Each run named the step with the
  largest true error (273, 30 and 73 %). Of the steps above 10 %, 0, 0 and 1 were left unnamed. The unnamed one
  (15 %, estimate 4.2 %) warned, but 19 judged steps of that run were above τ and only the 10 largest are named; the
  warning now says that 9 more are counted and not named;
- the shipped porous transient kept its 6 solves;
- the ten quiet held-out runs stayed silent;
- a porous case meant to have a 2 to 10 % error came out at 5e-4 (estimate 3e-4, silent), and was reported as it is.

A run whose first step is quiet and whose next steps are shorter than it is still not judged there.

**Cells too large for the diffusion layer** (amendments 4 to 6, registered before their runs).
- **Calibration.** c and F were calibrated on development cases against the pure mesh error, with the reference
  on h/8 and h/16 at the run's own times. No c in {4, 2, 1, 0.5, 0.25, 0.125} met the rule with F = 10 %: four
  early times whose change was below 10 % had errors of 6 to 67 %. The registered fallback was empty, and c = 1
  was then chosen, after seeing the calibration: the largest c whose only misses were those. With F = 3 % (one
  candidate) there was no miss and no false warning. The margin is thin: a quiet mixed-control run changed by
  2.5 %. In one development run the mesh error fell below 5 % once h / sqrt(D t) was about 1.6.
- **Held-out runs, run once** (two first summaries were seen before a restart, and those cases were replaced):
  - three short Cottrell runs on 0.02 to 0.05 mm meshes, with errors up to 148 % against a fine-mesh reference,
    all warn;
  - a 2.5 mm cell up to 93 % warns;
  - two further short runs warn, but no time there could be judged (the reference uncertainty was above 1 %);
  - a porous cell (largest error 0.3 %) is silent;
  - the ten quiet held-out runs and the shipped examples are silent.
- **G-a, every held-out run above 5 % warns: registered, not met (1 of 7).** A Nernst–Planck binary cell is
  silent, with an error of 11 % against the registered reference. That reference cuts the cell to 20 sqrt(D T) =
  0.4 mm, which also cuts the electrolyte's ohmic resistance. Post hoc, against the uncut cell, its mesh error is
  0.01 to 0.12 %: the run is right, and its silence is right.
- **The 3 to 10 % band was not reached.** The run meant to end in it changed by 14 % (error 35 %, not judged:
  reference uncertainty 6.7 %), so F = 3 % has no held-out confirmation at its boundary.

The porous and galvanostatic held-out cases have true errors below 1e-9 on these time scales, so they test false
warnings only weakly.

## Limitations

- **Engine limits:** planar 2D, P1, dilute solutions, one reaction per electrode, the engine's limits.
- **Time steps:** backward Euler. The step check is local, and judges the first step and only some later ones:
  before the steps after a doubtful one were judged, a graded run at ratio 1.3 had steps wrong by 10 to 73 % that
  were not judged. Steps shorter than a quiet first step are still not judged
  ([above](#a-time-step-against-two-half-steps)).
- **A second solution, by computer:** whether a step reaches a second solution depends on the last bits of its
  Newton iterations, so the same document can be refused on one computer and answered with a warning on another. The
  accelerating cell's 10 s step from 0 V is refused with `E-SOLVE-STOPPED` on Linux; on macOS its first attempt
  converges and the run ends with `W-NEGATIVE-CONCENTRATION`
  ([macOS and Windows test results](../../validation/platform-tests.md#decisions-pending)). Both mean: take smaller
  steps.
- **Constants only:** values are constants. Position callbacks and volume sources are galerkin-only.
- **No convection** with a given flow.
- **Studio:** the [2D physics page](workspace.md#electrochemistry-on-the-2d-page) runs both types, with φ, φ₁ and the concentrations, the boundary currents and, in time, a slider and the current history.
- **Multiphysics:** no coupling.
