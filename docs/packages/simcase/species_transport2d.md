# Species transport documents (`species.transport2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/species_transport2d.md)

[Documentation home](../../README.md) · [simcase overview](overview.md) · [Document format 0.3](document_format.md)

The type solves the transport of diluted species with mass-action reactions on material regions through
[`galerkin.species_transport`](../galerkin/species_transport.md), on P1 triangles, per metre of depth, steady or in
time. Its key rule: **a rate constant's unit must match its reaction's order**, and a document whose unit does not is
refused before anything is meshed.

```python
from simcase import Document, run, examples

reactor = run(Document.from_dict(examples.EXAMPLES["species_tubular_reactor"]))
reactor.concentration["C"]                     # (N,) mol/m^3 at the nodes
reactor.summary()["balance"]["A"]["closure"]   # the species balance, per metre of depth
```

Shipped example: [`species_tubular_reactor.json`](../../../examples/simcase/species_tubular_reactor.json), the series
reactions A → B → C in a 100 mm × 5 mm tube at 1 mm/s, with a Danckwerts inlet (a mass transfer with k_m = u and the
feed's bulk concentrations) and a natural outlet.

## Geometry and mesh

A version 1 block with one `2d` component, meshed by `mesh.element_size` on the region route of
[`flow.stokes2d`](flow2d.md). The background needs a material: a local record that only names the medium (it may hold
just its `source`). A void feature is a hole, and its border is the boundary `outer`. An axisymmetric component is
refused by name: the engine has no axisymmetric form.

## Physics keys

- `species: {name: {...}}`, each with `diffusion_coefficient` (one value) or `diffusion_coefficient_per_region`
  (`{region: value}`, every material region), and optional `elements: {element: count}`. With elements given for
  every species, a reaction that does not conserve them is refused.
- `reactions: [ ... ]` and `surface_reactions: {boundary: [ ... ]}`, each reaction with:
  - `stoichiometry: {species: ν}`, ν < 0 for reactants;
  - `forward_rate_constant`, or `forward_arrhenius: {pre_exponential_factor, activation_energy}`;
  - optional `reverse_rate_constant` or `reverse_arrhenius`;
  - optional `forward_orders` and `reverse_orders` (`{species: whole number}`); they may name any species,
    catalysts and products included;
  - optional `reaction_enthalpy` (the result then carries the reaction heat `heat_source_density`).
- `advection_velocity: [x, y]`, a constant vector; without it the transport is diffusion only.
- `temperature`: required by an Arrhenius rate, otherwise reported as unused (`I-UNUSED-PROPERTY`).
- Boundary maps, each keyed `{boundary: {species: ...}}`; a species–boundary pair is in at most one:
  - `prescribed_concentration`;
  - `inward_species_flux` (the diffusive flux −n·D∇c, positive inward);
  - `mass_transfer`, `{mass_transfer_coefficient, bulk_concentration}`: the inward flux k_m (c_b − c).

  A boundary no map names has zero diffusive flux (outflow or symmetry; `I-DEFAULT-BOUNDARY`).
- `stabilization`: `"none"` (the default) or `"supg"`.
- In a transient study (`{"type": "transient", "time": ...}`): `initial_concentration` for every species,
  `time_stepping` (`"adaptive"`, the default, or `"fixed"`), `relative_tolerance` and `concentration_tolerance`.

## Rate constants and reaction orders

For each direction of a reaction, n is the sum of its orders: the orders the document gives, or the default |ν| of
the reactants (forward) or products (reverse). The constant is then read as the registry quantity of that n and place:

| n | Volume reaction | Surface reaction |
|---|---|---|
| 0 | `zeroth_order_rate_constant`, mol/(m^3 s), mmol/(cm^3 s) | `surface_zeroth_order_rate_constant`, mol/(m^2 s), mol/(cm^2 s) |
| 1 | `first_order_rate_constant`, 1/s, 1/min | `surface_first_order_rate_constant`, m/s, cm/s |
| 2 | `second_order_rate_constant`, m^3/(mol s), cm^3/(mol s) | `surface_second_order_rate_constant`, m^4/(mol s), cm^4/(mol s) |
| 3 | `third_order_rate_constant`, m^6/(mol^2 s), cm^6/(mol^2 s) | `surface_third_order_rate_constant`, m^7/(mol^2 s), cm^7/(mol^2 s) |

A unit of another dimension is refused before meshing, at the constant's path, with physmat's code. For 2A → B with
an m^3/(mol s) constant and `forward_orders: {"A": 1}` (so n = 1), the refusal reads:

```text
physics.s.reactions[0].forward_rate_constant: the forward rate of reactions[0] has total order n = 1 (its orders as given), so its constant is a first_order_rate_constant in 1/s (volume reaction); '3 m^3/(mol s)' does not read as one (E-UNIT-DIMENSION). With n = 1 the constant's SI unit is 1/s (E-UNIT-DIMENSION)
```

Without the orders, n is the default 2 and the same constant is accepted. An Arrhenius `pre_exponential_factor`
follows the same rule. Orders above 3 in total, non-integer orders and an Arrhenius `temperature_exponent` other than
0 are refused in documents; the Python API keeps them.

## Results

`species.transport2d-result-v1`, field layout `species-transport2d-p1-v1`. `fields.npz` holds the mesh,
`concentration` (species × nodes; in a transient run, times × species × nodes, the first the initial state),
`reaction_rate_density` (reactions × nodes, mol/(m^3 s), of the last state) and, with an enthalpy,
`heat_source_density` (W/m^3). The summary gives, per species, the engine's balance (diffusive and advective inflow
per boundary, production, accumulation and the closure, per metre of depth), the minimum concentration and the count
of negative nodes, the largest cell Péclet number, and the Newton iterations or the accepted and rejected steps.

**`W-INFLOW-NO-INLET`.** Where the velocity enters a boundary (u·n < 0) and a species has neither a prescribed
concentration nor a mass transfer there, the document gets this warning at the boundary's
`prescribed_concentration` path: in `simcase validate` for the domain sides, and in `simcase run` for every tagged
boundary. The advective form needs an inlet value there, or Newton can stall.

## Validation

The criteria were registered before the code ([engine validation](../galerkin/species_transport.md#validation) for
the solver). The tests are `tests/simcase/test_species_transport2d.py`. Measured on 2026-12-22:

| Id | Case | Gate | Measured |
|---|---|---|---|
| K1 | For n = 0 to 3, volume and surface, given and default orders, both directions: every (n, unit of order m) pair | m = n runs, the constant reaches the engine in SI; m ≠ n refused before meshing with the expected unit | 120 cases: met; Arrhenius A, the 2A → B case above: met |
| K2 | The document run against a direct engine call on the kind's mesh: (a) Danckwerts, (b) Robertson transient, (c) mass transfer and a surface reaction, with and without SUPG | bitwise equal concentrations, rates and balances | equal: met |
| K3 | The Robertson document in mmol/cm^3, cm^2/s, 1/min, cm^3/(mol s) and minutes; an Arrhenius case in kJ/mol | the same SI results to 1e-12 | met |
| K4 | The Danckwerts reactor (Pe = 1, Da = 1) at element sizes 2, 1, 0.5 mm, against `refsol.reacting_species` | exit ratio ≤ 1e-3; L2 order in [1.85, 2.15] | 2.1e-7; 1.92: met |
| K5 | Unknown species, element imbalance, a temperature exponent, Arrhenius without temperature, an unknown boundary, a pair in two maps, volume sources, transient keys in a steady study, axisymmetric | refused by name | met |
| K6 | An inflow side without an inlet value | `W-INFLOW-NO-INLET` in validate and run; none with inlet values | met |

## Limits

- Constant values only: no position or time callbacks, no volume sources.
- Integer orders up to 3 in total; Arrhenius with exponent 0.
- A constant velocity only in this version.
- One component, planar 2D. Headless (Python and the command line; Studio does not run it).
