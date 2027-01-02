# Multiphysics documents: several physics on one geometry, and couplings

**English** | [한국어](../../locales/ko/pages/packages/simcase/multiphysics_document.md)

[Documentation home](../../README.md) · [simcase overview](overview.md) ·
[Document format 0.3](document_format.md) · [Physics providers](providers.md)

A *multiphysics document* holds several physics entries on one geometry, the couplings
between them and the accepted iteration settings. One document runs them all: `simcase
validate` checks every entry and every coupling before anything runs, and `simcase run`
solves the physics in the order the couplings give and writes one result folder per physics.
The implementation is [`simcase.multiphysics`](../../../packages/simcase/src/simcase/multiphysics.py).

The first coupling in this release carries a steady temperature into the optical modes:
`thermal.steady2d` → n(T) → `em.modes2d`.

```json
{
  "openphysics": "0.3/multiphysics.1",
  "name": "Heated slab waveguide",
  "geometry": {"version": 1, "components": {"xs": {"dimension": "2d", "length_unit": "um", "depth": null,
    "domain": {"xmin": -0.5, "xmax": 0.5, "ymin": -1.2, "ymax": 1.2},
    "background": {"material": "clad"},
    "features": [{"name": "core", "type": "rect", "x": -0.5, "y": 0.0, "w": 1.0, "h": 0.22, "material": "core"}]}}},
  "materials": {
    "core": {"refractive_index": 3.48, "thermal_conductivity": "148 W/(m K)",
             "thermo_optic_coefficient": "1.8e-4 1/K", "reference_temperature": "300 K"},
    "clad": {"refractive_index": 1.444, "thermal_conductivity": "1.38 W/(m K)",
             "thermo_optic_coefficient": "1.0e-5 1/K", "reference_temperature": "300 K"}},
  "physics": {
    "heat1": {"type": "thermal.steady2d", "prescribed_temperature": {"bottom": "300 K", "top": "330 K"}},
    "modes1": {"type": "em.modes2d", "formulation": "scalar", "vacuum_wavelength": "1.55 um", "mode_count": 1,
               "boundary": {"left": "pmc", "right": "pmc", "top": "pec", "bottom": "pec"}}},
  "couplings": {
    "heat_to_optics": {"from": "heat1.temperature", "to": "modes1.temperature", "transfer": "same_mesh"}},
  "mesh": {"element_size": "0.02 um"}
}
```

The shipped example is [`multiphysics_heated_slab.json`](../../../examples/simcase/multiphysics_heated_slab.json):

```sh
python -m simcase validate examples/simcase/multiphysics_heated_slab.json
python -m simcase run examples/simcase/multiphysics_heated_slab.json -o heated_slab_results
```

## The envelope

A document declares the multiphysics envelope, `"openphysics": "0.3/multiphysics.1"`, when
it has `couplings` or physics entries of more than one kind. The envelope sits on top of
format 0.3: every value follows the [format 0.3 rules](document_format.md) (units with every
dimensioned value, registry key names, no `units` block). A reader that does not know the
envelope refuses the document at its format check (`E-FORMAT` at `openphysics`), so a
coupling is never dropped silently.

- A `"0.3"` document with `couplings`, or with entries of two kinds, is `E-FORMAT` at
  `openphysics`, naming the envelope to write.
- An envelope document with entries of one kind and no couplings is `E-FORMAT` too: it is
  written in the single-physics form, `"0.3"`. Every document has one spelling.
- Single-physics documents are unchanged: they stay `"0.3"`, with the same reader, slot
  table, validation and results.

The envelope names its base format and its own version. A later change of the multiphysics
envelope would be `"0.3/multiphysics.2"`, and the envelope on a later base format
`"0.4/multiphysics.1"`.

Top-level keys: `openphysics name display_units geometry materials physics mesh study
results couplings`. The geometry is a version 1 block ([geometry documents](geometry_document.md));
the physics share its regions and its one mesh. `results` takes `save_fields` (default true)
and `plots` (default false); `study.type` is `"single"` (the default), `"sweep"` or [`"transient"`](#a-current-switched-on-and-off).

## Each physics entry is validated by its own kind

Each `physics.<name>` entry is read by the kind that claims its type, exactly as that kind
reads a single-physics document. The reader builds the entry's *view*: a `"0.3"` document with
the shared `geometry`, `mesh` and `results`, that one entry, a single `study` (each point of a
[sweep](#sweeps-one-value-several-points) is a document of its own; the heat of a [transient study](#a-current-switched-on-and-off) has its times), and the material records cut down to what that kind reads. A
property another physics reads is left out of a view (it is that physics' to check); a
property no physics reads stays, so its value is checked and reported unused
(`I-UNUSED-PROPERTY`). Diagnostics keep their document paths, and a diagnostic two views give
for a shared block is reported once.

A view that keeps one property of a material cannot see a pair that two physics read, one property each. So the
document's materials, as written, are checked once more for properties that no ordinary uniform material has together
(`W-MATERIAL-PAIR`), with the code, path and words of a single-physics document that reads both: a chain of a metal's
electrical conductivity and a plastic's thermal conductivity warns as its `joule.steady2d` document does.
[Tests](../../../tests/simcase/test_multiphysics_material_pair.py).

Nor can a view see that one of its temperatures does not fit those of the others. So the temperatures of the whole document
are compared once more (`W-CELSIUS-AS-KELVIN`, by the [rule of a single-physics document](document_format.md#cross-checks-and-the-extent-line)):
a stress-free temperature of `27 K` beside walls at 300 K warns at its path, once. A part assembled at
293 K and cooled to 77 K warns too, although it is right: say so with an `accept` beside the value, or `--strict` stops the run.

A heat entry whose solids pass 4000 K leaves the note `I-VERY-HOT`, as the heat document of its own does, with the key of the entry
whose current heats it (`physics.dc.prescribed_electric_potential`). It comes once, at the heat entry and not again at the structure,
in a loop, a transient study and a sweep too. `thermal.conjugate2d` and `thermal.conjugate3d` give none, here as alone: check the
temperature of a cooled part yourself. [Tests](../../../tests/simcase/test_multiphysics_missing_warnings.py).

Physics names are identifiers (letters, digits and `_`). The coupled types are
`electric.steady2d`, `thermal.steady2d`, `thermal.conjugate2d`, `mechanics.thermoelastic2d` and `em.modes2d` on 2D
regions, and `electric.steady3d`, `thermal.steady3d`, `thermal.transient3d`, `thermal.conjugate3d` and `mechanics.thermoelastic3d` on one
`3d` component ([the chain on a 3D component](#the-same-chain-on-a-3d-component),
[a part that a fluid cools](#a-part-that-a-fluid-cools),
[heated by a current](#a-part-that-a-current-heats-and-a-fluid-cools),
[a current switched on and off](#a-current-switched-on-and-off)).
Other types give `E-CONTRACT` at `physics.<name>.type`. A document couples physics of 2D
regions or physics of one 3D component, not both (`E-CONTRACT` at `physics`). The dedicated
`joule.steady2d`, `joule.temperature2d` and `joule.steady3d` workflows use single-physics
documents.

## Couplings

```json
"couplings": {"heat_to_optics": {"from": "heat1.temperature", "to": "modes1.temperature", "transfer": "same_mesh"}}
```

- `from` is `<physics name>.<output port>` and `to` is `<physics name>.<input port>`, ports
  of the kinds' [manifests](providers.md#the-built-in-kinds-and-their-ports). One coupling
  carries one quantity in one direction; a two-way exchange is two couplings.
- The two ports have the same `quantity` and the same `unit` string. A coupling converts no
  unit (`E-COUPLING-PAIR` otherwise).
- A node output may feed a node or an element input; an element output feeds an element
  input. For a node field into an element input, the receiving kind takes the mean of the
  three node values of each triangle (the P1 mean).
- `transfer` is `"same_mesh"`: the identity on one mesh (`galerkin.coupling.transfer`), with
  exact `MeshSignature` equality of nodes and elements (triangles, or the four-node tetrahedra
  of a 3D component) and the same region on every element. Of a temperature that a fluid's flow
  gave, both ends take the solid part of their mesh, and of the heat of a current that goes to such an entry, the conductors. Projection between different meshes
  is a later, separately approved transfer.
- An input with `combine: "single"` takes at most one coupling; `"sum"` adds the fields of
  every coupling into it.
- A physics does not couple to itself.

### Validation before running

`simcase validate` reports each of these before anything runs, naming the coupling or the
physics and what to change:

| Problem | Code and path |
|---|---|
| a physics or port name the document does not have | `E-CONTRACT` at `couplings.<name>.from` / `.to`, listing the physics or ports there are |
| an input named in `from`, an output in `to` | `E-CONTRACT` at `couplings.<name>.from` / `.to` |
| an output the kind saves but does not couple in this release (`thermal.steady2d` couples `temperature`, not `heat_flux`) | `E-CONTRACT` at `couplings.<name>.from` |
| a quantity, unit or location mismatch | `E-COUPLING-PAIR` at `couplings.<name>` |
| a second coupling into a `single` input | `E-CONTRACT` at `couplings.<name>.to`, naming the coupling already there |
| a self-coupling | `E-CONTRACT` at `couplings.<name>` |
| a transfer other than `same_mesh` | `E-CONTRACT` at `couplings.<name>.transfer` |
| a `same_mesh` coupling whose physics would build different meshes | `E-CONTRACT` at `couplings.<name>.transfer`, naming the `mesh` key one physics does not read |
| the temperature of a `thermal.conjugate2d` or `thermal.conjugate3d` entry into a kind that solves every region | `E-CONTRACT` at `couplings.<name>` |
| the `interface_force` of a `thermal.conjugate3d` entry without the temperature of the same entry | `E-CONTRACT` at `couplings.<name>` |
| an `electric.steady3d` entry whose heat goes to a `thermal.conjugate3d` entry and also to another entry, or that takes a temperature back | `E-CONTRACT` at `couplings.<name>` |
| a cycle without an accepted loop | `E-COUPLING-CYCLE` at `study.loops`, with the proposed loop entry |
| an optical material without a thermo-optic model when its `temperature` input is coupled | `E-PROPERTY-MISSING` at `materials.<name>` (or `physics.<name>` for a library material) |

The two meshes are compared once more when they exist: `simcase run` refuses a coupling
whose meshes differ (`couplings.<name>: same_mesh needs one mesh, …`) and never interpolates.
Today `thermal.steady2d` and `em.modes2d` build the identical mesh from the same geometry
and `mesh` block, except that `mesh.grading` (the radial grading of `em.modes2d`) is not read
by the heat kind; a `same_mesh` coupling between them refuses `mesh.grading`, and
`mesh.controls`, which both read, grades the mesh instead.

## DC conduction → Joule heating → thermal expansion

[The Joule-heated strip](../../../examples/simcase/multiphysics_joule_thermoelastic_strip.json)
uses one planar 2D component with named material regions and temperature-independent
conductivities. Its two connections run in this order:

| From | To | Field |
|---|---|---|
| `dc.joule_power_density` (`electric.steady2d`) | `heat.heat_source_density` (`thermal.steady2d`) | Joule power density in W/m³, constant on each triangle |
| `heat.temperature` (`thermal.steady2d`) | `structure.temperature` (`mechanics.thermoelastic2d`) | Absolute temperature in K, one value per node |

Both inputs take a single `same_mesh` connection. The heat solver integrates the original
element values directly as its volumetric load. Give the heat boundary conditions on the heat
entry and omit its authored `heat_source_density` when using this connection. The mechanics
entry takes the nodal temperature and its own `stress_free_temperature`, mechanical
constraints and material expansion coefficients. It freezes the received field for the static
solve and saves it with displacement and stress. With this connection, put thermal boundary
conditions and sources on the heat entry. The standalone thermoelastic document still solves its own heat stage.

```sh
simcase validate examples/simcase/multiphysics_joule_thermoelastic_strip.json
simcase run examples/simcase/multiphysics_joule_thermoelastic_strip.json -o joule-strip
```

The analytical reference uses strip length L, electrical bias V, conductivity σ and
thermal conductivity k. Power density is q = σ(V/L)² and the temperature rise is
ΔT(x) = q x(L − x)/(2k). The restrained plane-strain solution has
u_y = σ_xx = σ_xy = 0, du_x/dx = α(1 + ν)ΔT/(1 − ν) and
σ_yy = σ_zz = −EαΔT/(1 − ν).
At element sizes 0.1, 0.05 and 0.025 mm the maximum nodal temperature errors were
0.00503, 0.00146 and 0.000316 K, and maximum displacement errors were
1.54e-10, 4.17e-11 and 1.01e-11 m. Maximum in-plane centroid stress errors were
23.1, 11.4 and 6.31 kPa. The electrical power, assembled source and boundary heat
loss each gave 20 W/m (4 mW at the example depth). A separate two-material case checks
the per-element source, nodal heat load, temperature, displacement and stress against
the existing dedicated Joule and prescribed-temperature mechanics solvers.
[Validation tests](../../../tests/simcase/test_multiphysics_joule_thermoelastic.py).
A separate scikit-fem 12.0.2 assembly on the 0.1 mm mesh gave maximum differences of
5.7e-14 K in temperature, 7.3e-23 m in displacement and 4.8e-9 Pa in in-plane stress.

Conductors that touch at a point only warn at the electric entry, `W-CONTACT-WITHOUT-AREA`, as in
[an electric document of its own](electric_joule.md#conductors-that-meet-at-a-point). So does a current that turns faster than the elements can
follow, `W-CURRENT-RESOLUTION` ([when](electric_steady3d.md#a-mesh-too-coarse-for-the-current)), in 2D and 3D.

In 3D a heat entry warns with `W-CONTACT-WITHOUT-AREA` too, where bodies pass heat along an edge or at a point only
([when](thermal_steady3d.md#bodies-that-meet-along-an-edge-or-at-a-point)).

A mesh too coarse for the heat of the current warns at the heat entry, as
[`joule.steady2d`](thermal_regions2d.md#heat-generated-in-a-thin-layer) warns for its own heat:
`W-SOURCE-RESOLUTION` at `physics.<heat>.heat_source_density` (`the coupled heat source in region …
bends the temperature by …`), with the numbers and the advised element size of the `joule.steady2d`
document of the same problem. `physics.<heat>.accept` acknowledges it. The strip at 1 mm, one element
across, is 11 % too hot at its middle and warns; the example's 0.1 mm does not. In a loop the warning is
of the last solve. The check knows convection and a heat flux: the edges on a side with `radiation`,
`natural_convection` or `enclosure_radiation` are left out of it, as the sides of given temperature
are, and it is not made with a conductivity that depends on the temperature or in an axisymmetric
solve. [Tests](../../../tests/simcase/test_multiphysics_chain2d_source_resolution.py).

## The same chain on a 3D component

[The bar held between two walls](../../../examples/simcase/multiphysics_joule_thermoelastic_bar3d.json)
is the chain above on one `3d` component, on four-node tetrahedra:

| From | To | Field |
|---|---|---|
| `dc.joule_power_density` ([`electric.steady3d`](electric_steady3d.md)) | `heat.heat_source_density` ([`thermal.steady3d`](thermal_steady3d.md)) | Joule power density in W/m³, constant on each tetrahedron |
| `heat.temperature` (`thermal.steady3d`) | `structure.temperature` ([`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md)) | Absolute temperature in K, one value per node |

Each member is solved by its own kind, on the mesh that kind builds for the shared geometry and
`mesh` block, with the checks, notes and limits of its single-physics document. The three
meshes are compared exactly before a field is carried, nodes, tetrahedra and the region of
every tetrahedron; nothing is interpolated.

- The heat entry takes the watts of each tetrahedron where an authored `heat_source_density`
  would go. Give its boundary conditions as in a `thermal.steady3d` document and write no
  `heat_source_density` of its own (`E-CONTRACT`).
- The structure entry takes the node temperature and solves no heat: its keys of a heat solve
  (`prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density`) are
  refused (`give heat inputs on the coupled thermal.steady3d entry`). Its result is `mechanics.thermoelastic3d-coupled-result-v1`, layout
  `thermoelastic3d-coupled-p1-node-tet-regions-v1`: the arrays of the kind's own result that no
  heat solve makes, with the temperature it was given. Without a coupling into it, the entry
  solves its own heat and gives the kind's usual result. A material's `orthotropic` record is read by
  the structure entry alone. `element_order` 2 solves it [on ten-node tetrahedra](#the-structure-on-ten-node-tetrahedra);
  `W-P1-LOCKING`, which advises that to a document of its own, names only smaller elements here.
- Without a link back from the heat, the heat of the current is one way and the conductivities are constants. The
  electrical conductivity may follow the temperature when the temperature is linked back
  ([below](#a-conductivity-that-follows-the-temperature)). A model or a temperature table of `thermal_conductivity` is
  refused, as on 2D regions, and so is a table named by reference (`"thermal_conductivity": "physmat:…"`).
- A mesh too coarse for the heat of the current warns at the heat entry, as
  [`joule.steady3d`](joule_steady3d.md#limits) warns for its own heat: `W-SOURCE-RESOLUTION`
  at `physics.<heat>.heat_source_density` (`the coupled heat source in region … bends the
  temperature by …`). `physics.<heat>.accept` acknowledges it. The check knows what `joule.steady3d`
  has, convection and a heat flux: the edges on a face with `radiation`, `natural_convection` or
  `enclosure_radiation` are left out of it, and it is not made where `thermal_conductivity` has a
  value for each direction.
- Where that check says nothing, the heat entry is solved once more on quadratic elements, as a `thermal.steady3d` document is:
  `W-HEAT-RESOLUTION` at `physics.<heat>` where the highest or lowest temperature, of the body or of a region, is more than 3.5 % off, as under a
  small chip on a board that conducts badly. It gives the numbers of the document with the same heat written out. Its
  [limits](thermal_steady3d.md#mesh-check) are the same: no check with radiation, natural convection or a conductivity by direction
  (`I-HEAT-RESOLUTION-SKIPPED`), nor above 90,000 tetrahedra (`W-CHECK-FAILED`). `check_resolution: false` in the heat entry turns it
  off. A loop is checked once, on its last solve. The heat of a [transient study](#a-current-switched-on-and-off) and of a
  part that a fluid cools are not checked, as alone.

```sh
simcase validate examples/simcase/multiphysics_joule_thermoelastic_bar3d.json
simcase run examples/simcase/multiphysics_joule_thermoelastic_bar3d.json -o joule-bar
```

The example is a bar 20 × 10 × 5 mm with 0.1 V along its length, both ends at 300 K, and rollers
on both ends and on two sides (σ = 1e5 S/m, k = 10 W/(m K), E = 200 GPa, ν = 0, α = 1.2e-5 1/K).
Its current is 25 A and its Joule power 2.5 W. The temperature rise is σV²x(L − x)/(2kL²),
12.5 K at the middle, and each wall pushes back with EαA·σV²/(12k) = 1000 N. At its element size
of 1.25 mm the example gives 997.7 N.

Checks MC1 to MC7, fixed before the chain was written
([`tests/simcase/test_multiphysics_chain3d.py`](../../../tests/simcase/test_multiphysics_chain3d.py);
measured on Linux x86-64, 2026-12-30; the measured column is an observation, the gate is the
threshold). The bar is that of the example, along z, at h = 2.5, 1.25 and 0.625 mm, on the
extrude route (768, 6,144 and 49,152 tetrahedra) and on the meshloom route (637, 3,690 and
23,832):

| Check | Case | Threshold | Measured |
|---|---|---|---|
| MC1 the bundled Joule type | the electric and heat members against a `joule.steady3d` document with the same geometry, materials, conditions and mesh block; both routes, three sizes, and the bar in two layers of two materials (6,528 tetrahedra) | potential, Joule power density and temperature have the same SHA-256; the same node and tetrahedron counts and terminal currents | the same in all six, and with two materials |
| MC2 the bundled thermal-stress type | the heat and structure members against a `mechanics.thermoelastic3d` document that gives the same watts as one uniform `heat_source_density`; both routes, three sizes, the two materials, and an `orthotropic` record on both routes at 2.5 mm | temperature ≤ 1e-12 K; displacement ≤ 1e-12 of the largest; stress ≤ 1e-9 of the largest (two materials, with one source per region: 1e-10 K, 1e-10, 1e-9) | 1.1e-13 K; 5.4e-15; 1.6e-14 (two materials: 5.7e-14 K; 2.0e-15; 6.7e-15; orthotropic: 5.7e-14 K; 3.3e-15; 5.0e-15). Not bit for bit: the bundled type hands the solver one number, the chain one value per tetrahedron |
| MC3 exact on a uniform bar | both routes, three sizes | potential within 1e-12 V₀ of the line; Joule power density within 1e-10; 25 A within 1e-9 and 2.5 W within 1e-11; generated and outward heat within 1e-10 of the power | passed in all six |
| MC3 the reaction between two walls | EαAσV²/(12k) = 1000 N; both routes | the error decreases; order on the last pair ≥ 1.5 | extrude 15.6, 3.91, 0.977 N (order 2.00); meshloom 10.5, 3.53, 1.04 N (order 1.77) |
| MC3 one end convecting, six rollers | z = 0 at 300 K, z = L convecting to 300 K with hL/k = 1, ν = 0.3, a roller on every face (uniaxial strain: σ_zz = −Eα·mean(θ)/(1 − 2ν) = −125 MPa everywhere); extrude route | errors decrease; order on the last pair: temperature ≥ 1.5, displacement ≥ 1.5, stress ≥ 0.9; the volume mean of σ_zz within 1e-3 at 0.625 mm | temperature 6.1e-3, 1.3e-3, 3.8e-4 of the largest rise (order 1.76); displacement 1.4e-2, 1.2e-3, 2.5e-4 (2.32); stress 0.109, 0.056, 0.028 (0.99); mean σ_zz 6.2e-3, 1.6e-3, 3.9e-4 |
| MC4 the shared layer | the three-member document | two calls of `galerkin.coupling.transfer`: W/m³ per tetrahedron, then K per node; each record `mesh_signature` `match` and `max_abs_difference` 0; `conservation_residual` 0 for the watts and null for the temperature | as stated |
| MC5 refusals | 23 documents, and a member that builds another mesh or names its regions otherwise | code, path and words, before any mesh is built | 23/23, and both |
| MC6 warnings | a coarse bar on both routes, ν = 0 and 0.49: the chain against the two bundled types | the chain's document carries the warning codes of both (`W-SOURCE-RESOLUTION`, `W-P1-LOCKING`); at 0.625 mm it carries none that they do not. Added after review: no `W-SOURCE-RESOLUTION` for heat that leaves through a radiating face or with a conductivity by direction, and `W-P1-LOCKING` names no key the coupled entry refuses | the same codes in all four; none at 0.625 mm; the three added checks pass |
| MC7 limit, files and the hook | `mesh.element_count_limit` on the chain and on a member's own document; the saved result; the same document run twice; a temperature below 0 K handed to the structure entry; a structure entry that no coupling feeds | the same code, path and words; the folders, identifiers and arrays; the same notes in both runs and the views unchanged; `E-DOMAIN` at the entry; the kind's own result, bit for bit | as stated |

With both ends at a fixed temperature the node temperatures of this bar on the extrude route are P1's
interpolant of the parabola, so the temperature order is measured with one end convecting.

## A conductivity that follows the temperature

The 3D chain can also run both ways between the current and the heat: a second link takes the temperature back to
the conduction, where it sets the electrical conductivity.

| From | To | Field |
|---|---|---|
| `heat.temperature` (`thermal.steady3d`) | `dc.temperature` (`electric.steady3d`) | Absolute temperature in K, one value per node; σ of a tetrahedron is taken at the mean of its four nodes |

`dc` and `heat` then form a cycle and need an [accepted loop](#solve-order-and-loops). The structure is not part of it:
it is solved once, with the temperature the loop ended at. In the document of the bar above, these change:

```json
"materials": {"alloy": {"electrical_conductivity": {
    "model": "linear_resistivity", "reference_conductivity": "1e5 S/m", "reference_temperature": "300 K",
    "resistivity_temperature_coefficient": "0.004 1/K", "valid": {"temperature": ["200 K", "600 K"]}}, "…": "…"}},
"physics": {"dc": {"type": "electric.steady3d", "initial_temperature": "300 K",
                   "prescribed_electric_potential": {"left": "0.2 V", "right": "0 V"}}, "…": "…"},
"couplings": {"feedback": {"from": "heat.temperature", "to": "dc.temperature", "transfer": "same_mesh"}, "…": "…"},
"study": {"type": "single", "loops": [
  {"physics": ["dc", "heat"], "method": "fixed_point",
   "tolerance": {"port": "heat.temperature", "norm": "max_abs", "value": "1e-6 K"},
   "max_iterations": 30, "relaxation": 0.5}]}
```

- **The conductivity** is the `linear_resistivity` model, σ(T) = σ₀ / (1 + α (T − T₀)), or a physmat table by its name
  (`"physmat:copper_vs_temperature"`), both as [`joule.steady3d`](joule_steady3d.md#temperature-dependent-conductivity)
  reads them. Other materials of the document may keep a constant. A table is read with 1/σ linear between its points.
  A CAD study's table is read with σ linear instead. Between two points the two differ: for
  `physmat:copper_vs_temperature` by 1.6 % at most, at 450 K between its points at 400 K and 500 K. Neither rule is
  changed here.
- **`initial_temperature`** of the electric entry is required when the entry is in a loop, and refused without this link.
  The first electric solve takes its conductivity there. Where a voltage has more than one steady state it decides which one the loop
  goes to; the temperature of the cold body is the usual choice.
  When the heat entry takes nothing back from the electric one there is no loop: the heat is solved first, no start is
  needed, and one that is written is checked and reported unused (`I-UNUSED-PROPERTY`). Until the review of this link it was
  required there too; that was changed after the checks below were registered.
- **The electric result** adds `evaluation_temperature` (K, per node), the temperature its conductivity was taken at. It
  differs from the heat result's temperature by at most the loop's tolerance.
- **Warnings** are those of the entries' own kinds and, each of the last solve, those a `joule.steady3d` document of the
  same problem gives for its current and heat together: `W-SOURCE-RESOLUTION`, `W-CONDUCTIVITY-RESOLUTION` and `W-THERMAL-RUNAWAY` (at
  `physics.<dc>.prescribed_electric_potential`). The heat entry adds `W-HEAT-RESOLUTION`, once. The runaway is checked once, when the loop has converged. It is not
  made with `radiation`, `natural_convection` or `enclosure_radiation`, or with a thermal conductivity by direction.

### No steady state (thermal runaway)

Where the conductivity rises with the temperature (α < 0), more heat drives more current, and beyond some voltage no
steady state exists. Such a run ends without a result and without files, by one of two names:

- `E-OUTSIDE-VALID` at `materials.<m>.electrical_conductivity.valid.temperature` (`E-DOMAIN` at the conductivity for a
  physmat table): an iteration left the temperatures the model holds for;
- `E-LOOP-DIVERGED` at `study.loops`: the loop reached `max_iterations`. Its words say whether the change of the
  temperature was still falling (raise `max_iterations`, with an estimate) or growing (the loop started too warm, or the
  voltage may have no steady state).

**The first of them does not prove a runaway.** One iteration can overshoot an answer that lies inside the range. The bar
below at 1 V with α > 0 and a model that holds to 900 K settles at 880 K, but with relaxation 0.5 an iteration reaches
925 K and the run is refused; with relaxation 0.3 it converges. With α < 0 at 0.9 of its limit voltage, a start at 450 K
and relaxation 1 is refused; relaxation 0.5, or a start at 300 K, converges. So first lower `relaxation`, or start at the
temperature of the cold body. A conductivity that only falls with the temperature has no runaway under a given voltage, and
the words then name none.

Close to that voltage a loop needs many iterations, and a coarse mesh moves the end. For the bar below at 0.99 of the
voltage where its steady states end, the mesh of 2.5 mm finds none, the mesh of 1.25 mm finds a rise of 227.5 K
and the mesh of 0.625 mm one of 216.8 K. The closed form gives 214.7 K. No warning is a promise there: at 0.98 of
that voltage the mesh of 1.25 mm gives a rise 2.2 % and a current 3.2 % too high and says nothing. `W-SOURCE-RESOLUTION` is also
too mild there: at 0.99 it tells of 1.8 %, and the rise is 5.9 % and the current 15 % too high.

**The tolerance is not the error.** One pass of the two solves gives back a share G′ of a change of the temperature, and G′
is 1 where the steady states end. A loop that stops at a change r is about r·G′/(1 − G′) away from its steady state: 0.8 r
at 0.9 of the limit voltage of the bar, 3.9 r at 0.98. With a loose tolerance a loop can even stop where the mesh has no
steady state: at 0.992 and 1.25 mm a tolerance of 1 K ends at 524.8 K, and with 0.3 K no answer is found. The run reads G′
from the last two changes, and where that leaves more than three tolerances, and more than a thousandth of the rise, to go, it
says so with the number (`W-THERMAL-RUNAWAY` at `physics.<dc>.prescribed_electric_potential`). A loop that stops at its first
measured change has no such estimate, and a conductivity that only falls with the temperature needs none: it has less than r to go. Use a tolerance far below the accuracy you want, such as the offered 1e-6 K.

### Refused

Each before any mesh is built:

| Problem | Code and path |
|---|---|
| a conductivity model or table without the link | `E-CONTRACT` at `materials.<m>.electrical_conductivity`, as before |
| `initial_temperature` without the link / a loop without it | `E-CONTRACT` / `E-KEY-MISSING` at `physics.<dc>.initial_temperature` |
| the link, and every conductivity a constant | `E-CONTRACT` at `couplings.<name>.to` |
| the link without an accepted loop | `E-COUPLING-CYCLE` at `study.loops`, with an entry to add |
| a loop judged on `dc.joule_power_density` | `E-CONTRACT` at `study.loops[i].tolerance.port`: this field is not relaxed and has no residual |
| the temperature of a `thermal.conjugate3d` entry, which is that of the solids only, where the heat of this current does not go to it ([where it does](#a-cooled-conductor-whose-conductivity-follows-the-temperature)) | `E-CONTRACT` at `couplings.<name>` |
| an initial, fixed or ambient temperature outside a model's range | `E-OUTSIDE-VALID` at that value (`E-DOMAIN` for a physmat table) |

The link exists on 3D components only: `electric.steady2d` has no temperature input. Studio's multiphysics page runs
such a document ([a 3D chain with a loop](workspace.md#a-3d-chain-with-a-loop)).

### Checks

Fixed before the code was written
([`tests/simcase/test_multiphysics_chain3d_feedback.py`](../../../tests/simcase/test_multiphysics_chain3d_feedback.py);
measured on Linux x86-64, 2027-01-01). The bar is 20 × 10 × 5 mm along z with its ends at 300 K and its sides
insulated, σ₀ = 1e5 S/m, k = 10 W/(m K), 0.2 V, α = ±0.004 1/K, at h = 2.5, 1.25 and 0.625 mm. With θ = T − 300 K and
one current density j along the bar, k θ″ = −j²(1 + αθ)/σ₀. So (k/σ₀)(θ + αθ²/2) = φ(V − φ)/2 at every point. For
α > 0, with p = atan((V/2)√(ασ₀/k)): j = (2p/L)√(kσ₀/α) and the mean of θ is (tan p/p − 1)/α. For α < 0 atanh and tanh
take their place, and the steady states end at V\*² = 4k/(σ₀|α|), 0.3162 V.

| Check | Threshold | Measured |
|---|---|---|
| TF1 temperature at every node, extrude route, over the largest rise | ≤ 1e-3 at 0.625 mm; last order ≥ 1.8 | α > 0: 6.5e-4, 1.6e-4, 3.9e-5 (order 2.01); α < 0: 2.0e-3, 5.1e-4, 1.3e-4 (2.00) |
| TF2 current, extrude route | ≤ 1e-3; last order ≥ 1.8 | 1.8e-3, 4.6e-4, 1.1e-4 (2.00); 2.3e-3, 5.7e-4, 1.4e-4 (2.00) |
| TF3 push of two walls on the structure, extrude route | ≤ 5e-3; last order ≥ 1.5 | 1.6e-2, 4.0e-3, 1.0e-3 (2.00); 1.4e-2, 3.5e-3, 8.8e-4 (2.00) |
| TF4 the same three on the meshloom route | falling; last order ≥ 1.5; ≤ 5e-3 | largest at 0.625 mm 1.3e-3; orders 1.62, 1.76, 1.77 and 1.87, 1.79, 1.78 |
| TF5 a body cooled by convection on four sides (h = 20 W/(m² K), k = 400 W/(m K), α < 0): θ(1 − \|α\|θ) = c, at 0.9 and 0.99 of its limit voltage | ≤ 2e-3, ≤ 1e-2 | 1.5e-4, 2.8e-4 |
| TF6 against a `joule.steady3d` document, both routes, one and two materials | temperature 1e-7 K; potential 1e-9 V₀; heat 1e-8 | 8.4e-10 K; 8.3e-12; 7.1e-11 |
| TF7 against the CAD study's `solve_joule3d_coupled` on the same mesh, the model written as a table every 0.05 K | 1e-5 K; current 1e-7 | 5.9e-7 K; 1.2e-8 |
| TF8 electric power, Joule power, heat received and heat leaving, at relaxation 1 and 0.5 | 1e-10 | 5.1e-15 |
| TF9 relaxation 0.3, 0.5 and 1 | 1e-7 K apart | 4.6e-11 K |
| TF10 α = 0 against the one-way chain | 1e-12 | equal exactly |
| TF11 documents without the link; the structure | bit for bit; solved once | the same saved arrays and summaries on 11 shipped examples, also with the Haswell kernels; once |
| TF12 the shared layer | one call of `relaxed_sweeps`, every link by `transfer` | as stated |
| TF13 two materials in series, one constant, against a one-dimensional integration: temperature | ≤ 1e-3; last order ≥ 1.8 | 1.4e-3, 2.7e-4, 8.1e-5; orders 2.33, 1.73: **registered, not met: 1.73 < 1.8** (not asserted; the error is within its threshold) |
| TF13 the current of the same bar | ≤ 1e-3; last order ≥ 1.8 | 1.1e-3, 2.7e-4, 6.8e-5 (2.00) |
| TF14 the offered loop (1e-6 K, 30 iterations, 0.5) at 0.9 V\* and 0.99 V\* | the advice fits, and more iterations end it | 56 and 589 iterations at 1.25 mm; at 30 the run says "still falling" with an estimate (70; 305, which is too few), and ends when given more. At first this held at relaxation 0.5 only: at 0.01 a sound voltage was said to be near the end. Since the review the relaxation is taken out of that judgement: with 0.01 at 0.3 V\* the estimates are 1,941 (α = 0) and 1,986 (α < 0), and the loops end in 1,617 and 1,657 |
| No steady state: the bar and the cooled body at 1.05 of the limit | no result, by name, on every mesh | `E-OUTSIDE-VALID` in all six |
| Recorded, not a gate: the bar at 1.01 V\* | | no answer on any of the three meshes |

TF13 was measured once more at 0.3125 mm after its result was seen, as an observation: 2.0e-5, order 2.04 from
0.625 mm. Its largest error is on the plane where the two materials meet.

Limits: steady states only, on one mesh; the loop is judged by the temperature alone, so σ is settled to
|dσ/dT| times the error above, not times the tolerance; each member builds its own mesh.

## A part that a fluid cools

`thermal.conjugate3d` → `mechanics.thermoelastic3d` carries the temperature of the solids that a flowing fluid cools
([conjugate heat](conjugate_heat.md)) to their thermal stress, on one `3d` component and one way:

```json
"couplings": {"expansion": {"from": "cooling.temperature", "to": "structure.temperature", "transfer": "same_mesh"}}
```

[The cold plate](../../../examples/simcase/multiphysics_cold_plate3d.json) is an aluminium plate 10 × 4 × 1 mm with
1000 W/m² through its floor and air at 0.2 m/s over it, held along its length:

```sh
simcase validate examples/simcase/multiphysics_cold_plate3d.json
simcase run examples/simcase/multiphysics_cold_plate3d.json -o cold-plate
```

It takes about 20 s. Its plate is 38.2 K above the air's 300 K on the mean, and each end pushes with 248.6 N. By hand,
Eα·(mean rise)·A = 69 GPa × 23.6e-6 1/K × 38.16 K × 4 mm² = 248.6 N. That holds on every mesh; the mean rise itself is
37.5 K at 0.4 mm.

- **The structure is the solid regions only.** A region is a fluid when its material gives `dynamic_viscosity`, the rule
  of the heat entry. Each end cuts the solid part out of the mesh it has (`galerkin.conjugate_heat3d.region_submesh_3d`),
  and `same_mesh` compares the two parts exactly, nodes, tetrahedra and regions. Nothing is interpolated. The coupling's
  record names the solids under `regions`.
- **Materials.** A solid gives E, ν and α as in every thermal-stress document. A fluid needs none of them; its E and ν are
  noted as unused (`I-UNUSED-PROPERTY`), and its `linear_expansion_coefficient` is refused, as in a conjugate heat
  document: there is no buoyancy.
- **Supports** go on outer faces, by the names of the single-physics kind. A name that holds faces of fluid and solid takes
  the solid's. A name with faces of the fluid only is refused (`E-SELECTION-UNKNOWN`), and so are a face between solid and
  fluid and the reserved name `interface` (`E-CONTRACT`). Solids that do not touch each other each need supports of their own.
  A solid that the fluid surrounds has no outer face, so no support can hold it: it is refused before meshing.
  In a component that a shape builder meshes (a pipe, for example) both of these are found out on the mesh, after
  the heat solve; so is a surrounded solid whose bounding box meets another solid's, or a surrounded solid beside another one in a
  component with curved faces.
- **The temperature alone carries no pressure.** Without [the coupling of the force](#the-force-of-the-fluid-on-the-part) the faces
  that touch the fluid are traction free, and the document says so
  (`I-DEFAULT-BOUNDARY` at `physics.<structure>.supports.interface`). To see whether that matters, take the pressures of the
  heat entry's summary (`mean_pressure`, `pressure_drop`) together with any pressure of the real system above the surroundings,
  which the flow solve does not know. Do not only compare that pressure with the thermal stress: **a thin plate that the
  pressure bends carries a stress of the order of (width / thickness)² times the pressure**, 10,000 times for a plate 100 times
  wider than thick. Where that is not small, couple the force too, or solve the pressure load with
  [`mechanics.elasticity3d`](mechanics_elasticity3d.md).
- **The vertices carry the temperature.** With the heat entry's default `element_order` 2, the values at the edge midpoints are
  not used by a structure of four-node tetrahedra; one [of ten-node tetrahedra](#the-structure-on-ten-node-tetrahedra) takes them. Recorded, without a threshold, in the solids of two cases below on
  coarse meshes: the mean of the P2 temperature over a tetrahedron differs from the mean of its four vertices by up to 0.92 K
  and by 0.30 K on the volume mean (block in a duct, 0.8 mm elements on a 0.6 mm block, 6.7 K across the block), and by up
  to 0.22 K and 0.10 K (plate, 0.5 mm elements, 7.3 K across the plate). Smaller elements reduce it.
- The heat entry is solved as its own document is, with its warnings. A temperature that `W-TEMPERATURE-OUTSIDE-DATA` or
  `W-ENERGY-BALANCE` doubts gives a stress to doubt.
- Only `mechanics.thermoelastic3d` takes this temperature. The heat entry itself takes [the heat of a
  current](#a-part-that-a-current-heats-and-a-fluid-cools), and gives the temperature of the conductors back to
  [that current](#a-cooled-conductor-whose-conductivity-follows-the-temperature). An `electric.steady3d` whose heat goes elsewhere is
  solved on every region, so the link is refused (`E-CONTRACT` at `couplings.<name>`). In 2D
  [`thermal.conjugate2d` gives its temperature](#a-cooled-part-in-2d) to `mechanics.thermoelastic2d`, and Studio's multiphysics page refuses the document: run it with `simcase run` or Python.

Checks H1 to H11, fixed before the code
([`tests/simcase/test_multiphysics_cooled_solid3d.py`](../../../tests/simcase/test_multiphysics_cooled_solid3d.py); measured
on Linux x86-64, 2027-01-01). E = 110 GPa, ν = 0.34, α = 17e-6 1/K, θ = T − 300 K; a plate 4 × 4 × 1 mm under 1 mm of water
unless said, at 0.5 mm:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| H1 the plate's own document | still water, 400 K under the plate and 300 K over the water; the twin is a `mechanics.thermoelastic3d` document of the plate alone, its top at the temperature of two thermal resistances in series | temperature 1e-8 K; displacement 1e-8 and stress 1e-7 of the largest | 5.7e-14 K; 6.2e-16; 2.1e-15 |
| H2 a uniform temperature | moving water at 350 K. Three rollers: u = αθx and no stress. Five rollers: σ_xx = σ_yy = −Eαθ/(1 − ν), σ_zz = 0. A second solid away from the water on six: −Eαθ/(1 − 2ν) along every axis. Both routes (the second solid: meshloom) | temperature 1e-8 K; displacement 1e-8 of the largest; stress 1e-7 of Eαθ | 0 K; 1.4e-14; 3.4e-14 (the second solid passes) |
| H3 a linear temperature, temperature and reaction | H1's temperature on five rollers, σ_xx = σ_yy = −Eαθ(z)/(1 − ν); both routes at 1, 0.5 and 0.25 mm | nodes 1e-8 K; the side reaction 1e-3 at 0.25 mm | 1.0e-12 K; 4.5e-15 |
| H3 displacement | the same plate against u_z = α(1 + ν)/(1 − ν)·∫θ dz; largest nodal error at 1, 0.5 and 0.25 mm | order ≥ 1.5 on the last pair | extrude 5.8e-3, 2.0e-3, 5.5e-4 (1.83); meshloom 5.0e-3, 1.2e-3, 3.8e-4 (1.63) |
| H3 stress, meshloom | a plate with a linear temperature (400 K below, 397.1 K above) on five rollers against σ_xx = σ_yy = −Eαθ(z)/(1 − ν); root mean square over the volume at 1, 0.5 and 0.25 mm | order ≥ 0.9 on the last pair | 1.01e-2, 6.5e-3, 2.8e-3 (1.21) |
| H3 stress, extrude | a plate with a linear temperature (400 K below, 397.1 K above) on five rollers against σ_xx = σ_yy = −Eαθ(z)/(1 − ν); root mean square over the volume at 1, 0.5 and 0.25 mm | order ≥ 0.9 on the last pair | 1.10e-2, 6.5e-3, 3.5e-3 (**0.88: registered, not met**) |
| H4 several solids | two layers of two materials under the water (both routes); two plates with the water between them | as H2 | passed |
| H5 the Python route | a real flow and 1e8 W/m³: the plate (extrude) and a block on the floor of a duct (meshloom), P1 and P2, with 71 and 126 fluid corners split; against `region_submesh_3d` and `solve_thermoelasticity_3d` called by the test | the same SHA-256 of the solid mesh, temperature, displacement and stress | the same in all four |
| H5 the heat entry | the same runs (P2) against the entry as its own document | the same SHA-256 of temperature, velocity and pressure; the same summary but for name, time and notes | the same |
| H6 the mean strain | the heated plate on three rollers: whatever the temperature, the volume mean of ε_xx, ε_yy and ε_zz is α·(mean θ), and that of σ_xx, σ_yy and σ_zz is 0 | 1e-7 | 6.0e-15; 5.0e-15 |
| H7 the mesh, with a real flow | the heated plate, 1 mm wide, on five rollers at 0.5, 0.25 and 0.125 mm: the reaction on the outlet side (no independent value) | successive differences shrink by ≥ 2 | 157.27, 139.25, 131.79 N (ratio 2.42) |
| H8 the heat balance | the four runs of H5: source, outer faces and heat to the water | 1e-9 | ≤ 9.9e-14 |
| H9 refusals and notes | 21 documents refused before any mesh, the two 2D kinds, a kind that solves every region, a loose solid, the notes and each warning once | code, path and words | all |
| H11 damaged on purpose | the temperature in another node order, the fluid kept, a node moved by one unit in the last place, a region renamed, faces of fluid tetrahedra taken into a support | caught | 5/5 |

**Cause of the H3 miss:** the mesh, not the coupling. The plate's own document, with no water, has the same errors, and
its next pair (0.125 mm, run afterwards) has order 0.95: the order rises to 1 slowly on these linear tetrahedra. The
temperature of H1 and H3 falls by 2.9 K across the plate, so they test a small gradient on a large rise.

At 0.125 mm the reaction of H7 still changes by 5.7 % from 0.25 mm: judge such a result with a second mesh.

### The force of the fluid on the part

A second coupling carries the force of the fluid, its pressure and its friction, to the same structure:

```json
"couplings": {"expansion": {"from": "cooling.temperature", "to": "structure.temperature", "transfer": "same_mesh"},
              "push": {"from": "cooling.interface_force", "to": "structure.interface_force", "transfer": "same_mesh"}}
```

```json
"structure": {"type": "mechanics.thermoelastic3d", "system_gauge_pressure": "2 bar"}
```

[The cover of a water channel](../../../examples/simcase/multiphysics_coolant_pressure3d.json) is 8 mm wide and 1 mm thick,
clamped along both sides, over water at 2 bar:

```sh
simcase run examples/simcase/multiphysics_coolant_pressure3d.json -o coolant-pressure
```

It takes about 20 s. The water pushes with 1.6 N, which is 2 bar × 8 mm², and lifts the middle by 0.33 µm. Beam theory with its
shear gives 0.40 µm: four linear tetrahedra through the cover are 19 % too stiff, and `W-P1-LOCKING` says so.

- **`system_gauge_pressure`** is how far the pressure of the real system is above the surroundings where the flow's pressure is
  zero (the outlet, unless a traction there says otherwise). A flow solve knows pressure only up to such a constant, and the
  constant is often the larger load. Without the key it is 0 Pa, and the document says so (`I-DEFAULT-BOUNDARY` at
  `physics.<structure>.system_gauge_pressure`). A negative value is suction. An absolute unit (`bara`, `psia`) is refused
  (`E-ABSOLUTE-AS-LOAD`), and a value near one atmosphere is asked about (`W-GAUGE-ATMOSPHERIC`). Outer faces carry no pressure.
- **What is carried** is a force in N at each vertex of the faces between solid and fluid. It is read from the momentum
  equations of the solved flow, as [`galerkin.fsi3d_transient`](../galerkin/fsi3d_transient.md) reads it, and already integrated
  with the structure's linear shape functions: its sum is the force of the flow, with nothing lost between the two meshes.
- **The temperature comes along.** The force is taken only together with the temperature of the same entry; alone, or with
  another entry's temperature, it is refused (`E-CONTRACT` at `couplings.<name>`). So is `system_gauge_pressure` without the
  force.
- **One way, small deformation.** The flow is that of the undeformed passage. Where the part changes the width of a passage by
  more than 3 % on over 1 % of the interface, `W-CHANNEL-DEFORMED` names the place: between plates the pressure drop goes as the
  width to the power −3, so 3 % is about 10 %. The width is measured along the normal of each interface face, and an outer wall of
  the fluid is taken to stand still. Where the walls would meet, it says that the passage closes. The warning does not correct
  anything, and it can come late: with two linear elements through a wall, a bending and its change of the width come out 44 % too
  small (P4).
- **Bending needs cells.** The structure takes four-node tetrahedra unless told otherwise, which are too stiff in bending: in check P4 a strip with 2, 4
  and 8 cells through its thickness deflects by 56, 82 and 93 % of beam theory. `W-P1-LOCKING` estimates the error. For a thin wall
  give the structure [`element_order` 2](#the-structure-on-ten-node-tetrahedra).
- The structure's summary has `fluid_load`: the force (the sum over every solid, so that opposite walls cancel), its parts from
  the flow's pressure, friction and `system_gauge_pressure`, and the largest change of a passage's width.
- **A thin wall can buckle** when it is warmed between supports that cannot move. `W-THERMAL-BUCKLING` gives the temperature change at
  which it does with the fluid's force as it is ([Buckling of a thin part](mechanics_thermoelastic3d.md#buckling-of-a-thin-part)).

Checks P1 to P12, fixed before the code
([`tests/simcase/test_multiphysics_fluid_force3d.py`](../../../tests/simcase/test_multiphysics_fluid_force3d.py),
[`tests/galerkin/test_fluid_load3d.py`](../../../tests/galerkin/test_fluid_load3d.py); measured on Linux x86-64, 2027-01-01):

| Check | Case | Threshold | Measured |
|---|---|---|---|
| P1 a constant pressure | still water at 2 bar on a plate, one temperature, against the `mechanics.elasticity3d` document of the plate alone with that `gauge_pressure` | displacement and stress 1e-9 of the largest | 3.9e-16; 2.0e-15 |
| P2 the weight of water | water at rest under gravity on a floor and on a side wall; p = ρg(h − z) as a surface load in the engine | force and displacement 1e-9 | 2.1e-15; passed |
| P3 plane Poiseuille flow | developed flow between plates, Stokes and Navier–Stokes: pressure and friction on each plate against the closed form | 1e-9 | 2.2e-16 |
| P4 a thin strip, its limit | clamped ends, length / thickness 10, 2 bar, at 0.2, 0.1 and 0.05 mm: the extrapolated deflection of the middle against beam theory with shear | 3 % | +1.4 % |
| P4 a thin strip, its order | clamped ends, length / thickness 10, 2 bar, at 0.2, 0.1 and 0.05 mm (0.562, 0.817 and 0.928 of beam theory) | order ≥ 1.5 on the last pair | **1.20: registered, not met** |
| P5a momentum, as equations | a block on the floor of a duct, Reynolds number 25: the force on all walls against the applied loads less the momentum carried, by another quadrature | 1e-9 | 7.9e-16 |
| P5b momentum, by stresses | the same flow at 2, 3 and 4 cells to 1 mm: the force on the block against the stresses integrated over every other face | falling; 2 % on the finest | 1.30, 0.96, 0.52 % |
| P6 the reactions | the supports of P1 and of two plates with moving water between them, against the load | 1e-8 | 4.4e-15; 3.8e-15 |
| P7 the sign | two plates with water between them at +50 and −50 bar | open; close | +0.73 %; −0.73 % |
| P8 documents without the coupling | six shipped examples run before and after the change: 45 files | the same bytes but for times and versions | the same |
| P9 heat and force together | heated plates under 50 bar against the sum of the two alone | 1e-9 | 3.1e-15 |
| P10 refusals and notes | seven refused couplings and levels, a single-physics document, the note of a missing level | code, path and words | all |
| P11 the warning | a passage that changes by 2.9 and by 3.1 % | silent; told | as registered |
| P12 damaged on purpose | the sign turned, friction left out, the inlet's share left in, midpoint forces dropped, the level twice | caught | 5/5 |

**Cause of the P4 miss:** the mesh, not the force. The same strip on the same meshes without water, under the pressure as its own
load, gives the same deflections to the four digits above, and order 1.61 on the next pair (0.025 mm, run afterwards: 0.964 of beam
theory): linear tetrahedra reach their order in bending late. Hexahedra of 27 nodes give 0.977, so beam theory is 2.3 % above
the solid's own deflection, and the extrapolation of these meshes, which passes its threshold, is 3.7 % above it.

### The structure on ten-node tetrahedra

The structure of a coupled chain takes four-node tetrahedra unless its entry says otherwise:

```json
"structure": {"type": "mechanics.thermoelastic3d", "element_order": 2}
```

The same mesh then has a node on every edge, and the displacement is quadratic in each tetrahedron. That is what a wall that bends
needs: one such element through its thickness does better than eight linear ones. It works with every coupling into the entry on
this page, the temperature of `thermal.steady3d` and of `thermal.conjugate3d` and the force of a fluid. With `element_order` 2 the
cover of the water channel above lifts by 0.40 µm in place of 0.33 µm, as beam theory says, in the same 20 s.

- **The temperature** of a `thermal.conjugate3d` entry, quadratic by default, comes with its values at the edge midpoints. That of
  a `thermal.steady3d` entry or of `element_order` 1 is linear between the vertices. The summary says which
  (`temperature_between_vertices`). A linear temperature keeps the order of the stress but not its accuracy: in check T4 the error is
  seven times as large at the same size.
- **The force of a fluid** is given at the corners and the midpoints of the faces, as the flow's own quadratic velocity has it.
- **Cost.** A ten-node mesh has six to eight times the unknowns of its vertices. The limit is 820,000 displacement unknowns, as in
  the kind's own documents ([size](mechanics_thermoelastic3d.md#limitations)); a larger mesh is refused (`E-MESH-COUNT`) as soon as it is
  made, [before the heat and the flow are solved](#solve-order-and-loops). Time and peak memory of whole runs of the strip of T5 (one thread):

| Mesh | Structure | Unknowns | Whole run | Of it the structure | Peak memory | Deflection, of 27-node hexahedra |
|---|---|---|---|---|---|---|
| 0.2 mm | linear | 1,062 | 0.8 s | 0.1 s | 348 MiB | 57.5 % |
| 0.2 mm | ten-node | 5,985 | 1.0 s | 0.2 s | 348 MiB | 99.0 % |
| 0.1 mm | linear | 5,460 | 2.7 s | 0.3 s | 551 MiB | 83.6 % |
| 0.1 mm | ten-node | 35,451 | 4.4 s | 2.0 s | 554 MiB | 99.8 % |
| 0.05 mm | linear | 35,235 | 28 s | 2.4 s | 1,832 MiB | 94.9 % |

- The result has the layout `thermoelastic3d-coupled-p2-node-tet-regions-v1`: its node arrays hold every ten-node dof, the mesh's
  nodes first, and `tetrahedra` has ten columns. The summary adds `element_order` and `mesh.quadratic_nodes`.
- Edges are straight, hexahedra are refused (`E-CONTRACT` at `mesh.element_type`), and Studio's multiphysics page refuses the
  document: run it with `simcase run` or Python. `W-P1-LOCKING` of a linear structure does not name this option yet.

Checks T1 to T13, fixed before the code
([`tests/simcase/test_multiphysics_structure_p2.py`](../../../tests/simcase/test_multiphysics_structure_p2.py), T8 in
[`tests/galerkin/test_fluid_load3d.py`](../../../tests/galerkin/test_fluid_load3d.py); measured on Linux x86-64, 2027-01-02):

| Check | Case | Threshold | Measured |
|---|---|---|---|
| T1 the default | eight shipped examples with such a structure or its heat entry, before and after the change: 66 files; `element_order` 1 against none | the same bytes but for times and versions | the same |
| T2 the Python route | a plate with a source under moving water at 3 bar, against `solve_thermoelasticity_3d` called by the test on the `QuadraticMesh3D` | displacement, strain, stress and reactions bit for bit | the same |
| T3 a linear temperature | H1's plate on five rollers, which quadratic displacements hold; both routes | displacement 1e-8, stress 1e-7 | passed |
| T4 a parabolic temperature | a plate with a uniform source on five rollers, at 1, 0.5 and 0.25 mm: the root mean square error of the stress | order ≥ 1.8 on the last pair | 3.4e-2, 8.0e-3, 1.9e-3 (2.06) |
| T4 the temperature at the vertices alone | the same plate in the engine, 1, 2 and 4 elements through it | an error ≤ 2 times that with the midpoints, or the midpoints are carried | 6.2, 4.9 and 4.4 times: carried |
| T5 the strip of P4 | length / thickness 10, 2 bar, at 0.2 and 0.1 mm, against 27-node hexahedra | 2 %; 0.5 % | 1.0 %; 0.2 % |
| T6 a thinner strip | length / thickness 40, one element through it, against beam theory with shear | 2 % | 1.2 % (the linear one is 65 % too small) |
| T7 a constant pressure | still water at 2 bar against the same as a traction in the engine | 1e-9 | passed |
| T8 a force that varies | the weight of water and plane Poiseuille flow: the force at each corner and midpoint against the load of the same traction | 1e-9 | passed |
| T9 the force and the reactions | T2's run: the sum and the moment of the force at both orders, and the reactions | 1e-8 | passed |
| T10 the size | a mesh over the limit; the peak memory of a cube of 646,425 unknowns heated by a current | refused before the structure's solve; within what the kind's own documents need, 2,037 MiB at 515,775 and 3,194 MiB at 821,868 unknowns | passed; 2,211 MiB (the structure took 527 s on one thread) |
| T11 refusals and words | hexahedra, other orders, the summary, the log and the layout | code, path and words | all |
| T12 damaged on purpose | vertex forces on ten-node faces, the pressure shared as on a linear face, midpoint forces dropped, supports at vertices only, the mean temperature everywhere, the temperature without its midpoints | caught | 6/6 |

## A cooled part in 2D

`thermal.conjugate2d` → `mechanics.thermoelastic2d` does in 2D, on one planar `2d` component, what [the 3D link](#a-part-that-a-fluid-cools) does: the
temperature of the solids that a flowing fluid cools goes to their thermal stress. The coupling is written the same way.

[The chip in a channel](../../../examples/simcase/multiphysics_cooled_chip2d.json) is a silicon chip 3 × 1 mm with 1e7 W/m³ on the floor of a
3 mm channel, in water at 5 mm/s. Its underside is held on a rigid floor:

```sh
simcase run examples/simcase/multiphysics_cooled_chip2d.json -o cooled-chip
```

It takes about 2 s. The chip is 4.59 K above the water's 300 K on the mean, and its mean stress through the plane is −2.14 MPa. If the floor let it
slide, that would be −Eαθ = −160 GPa × 2.6e-6 1/K × 4.59 K = −1.91 MPa. The two ends of the held underside are corners where the stress has no limit: the
largest one grows from 3.4 to 5.3 and 7.8 MPa at 0.25, 0.125 and 0.0625 mm, so read the stress away from them.

- **The structure is the solid regions only**, cut exactly as in 3D (`galerkin.conjugate_heat.region_submesh`), and the materials, the notes and
  the vertex temperatures of a P2 heat entry are as there.
- **`plane`** is the structure's own key and has no default here either: `"stress"` for a thin sheet free to grow through its thickness, `"strain"` for a long
  part held along it. It changes the stress of the same temperature by up to 1/(1 − ν). The heat and the flow are those of a section without ends, per metre of depth.
- **Supports and loads** (`prescribed_displacement`, `traction`, `gauge_pressure`) go on outer sides, tags or selections. A name that holds sides of fluid and solid
  takes the solid's. One with sides of the fluid only is refused (`E-SELECTION-UNKNOWN`), and so are an edge between solid and fluid and the reserved name
  `interface` (`E-CONTRACT`). A solid that the fluid surrounds is refused before meshing; solids that do not touch each need supports of their own.
- **The fluid's pressure and friction are not carried in 2D**: there is no `interface_force`, and the document says so (`I-DEFAULT-BOUNDARY` at
  `physics.<structure>.traction.interface`). Where they matter, use [the 3D link](#the-force-of-the-fluid-on-the-part).
- **In a [sweep](#sweeps-one-value-several-points)** the flow is solved again only where something that it reads has changed.
- `thermal.transient_conjugate2d` is not coupled, and Studio's multiphysics page refuses the document.

Checks T1 to T13, fixed before the code ([`tests/simcase/test_multiphysics_cooled_solid2d.py`](../../../tests/simcase/test_multiphysics_cooled_solid2d.py); measured on
Linux x86-64, 2027-01-02). E = 110 GPa, ν = 0.34, α = 17e-6 1/K, θ = T − 300 K; a plate 4 × 1 mm under 1 mm of water unless said, at 0.5 mm; both
values of `plane`, plane stress first:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| T1 the plate's own document | still water, 400 K under the plate and 300 K over the water; the twin is a `mechanics.thermoelastic2d` document of the plate alone, its top at the temperature of two thermal resistances in series | temperature 1e-8 K; displacement 1e-8 and stress 1e-7 of the largest | 5.7e-14 K; 2e-15; 2e-15 |
| T2 a uniform temperature | moving water at 350 K. Free: u = αθx (plane stress), (1 + ν)αθx (plane strain) and no stress in the plane, σ_zz = −Eαθ in plane strain. Held along x: σ_xx = −Eαθ; −Eαθ/(1 − ν) with σ_zz the same. A second solid away from the water held along x and y: −Eαθ/(1 − ν); −Eαθ/(1 − 2ν) | temperature 1e-8 K; displacement 1e-8 of the largest; stress 1e-7 of Eαθ | 0 K; 8e-15; 8e-15 |
| T3 a linear temperature, temperature and reaction | T1's temperature, held along x: σ_xx = −Eαθ(y), over (1 − ν) in plane strain; 1, 0.5 and 0.25 mm | nodes 1e-8 K; side reaction 1e-3 at 0.25 mm | 1.2e-13 K; 1.1e-15 |
| T3 displacement | the same against v = (1 + ν)α·∫θ dy, over (1 − ν) in plane strain; largest nodal error | order ≥ 1.5 on the last pair | 8.0e-4, 2.3e-4, 7.1e-5 (1.72); 9.0e-4, 2.6e-4, 7.6e-5 (1.77) |
| T3 stress | the same, root mean square over the area | order ≥ 0.9 on the last pair | 3.33e-3, 1.70e-3, 9.2e-4 (**0.88: registered, not met**); 4.54e-3, 2.15e-3, 1.16e-3 (**0.89**) |
| T4 a bent strip, its order | a free strip 10 × 1 mm with a uniform heat source, insulated below, still water above: the temperature is a parabola across it, and away from the ends σ_xx = Eα(mean θ + bending part − θ), over (1 − ν) in plane strain; the middle 2 mm at 0.25, 0.125 and 0.0625 mm, root mean square against the largest | order ≥ 0.9 on the last pair | 0.92; 0.93 |
| T4 a bent strip, its error | the same at 0.0625 mm | 2 % | **9.0 %; 8.6 %: registered, not met** |
| T5 several solids | two layers of two materials under the water, held along x; two plates with the water between them | as T2 | 4e-15; 4e-15 (two plates: plane stress) |
| T6 the Python route | a real flow and 1e8 W/m³: the plate and a block on the floor of a duct (one fluid corner split), P1 in plane stress and P2 in plane strain; against `region_submesh` and `solve_thermoelasticity` called by the test | the same SHA-256 of the solid mesh, temperature, displacement and stress | the same in all four |
| T7 the heat entry | the same runs against the entry as its own document | the same SHA-256 of temperature, velocity and pressure; the same summary but for name, time and notes | the same |
| T8 the mean strain | the heated plate, free: the area mean of ε_xx and ε_yy is α·(mean θ), times (1 + ν) in plane strain, and that of σ_xx and σ_yy is 0 | 1e-7 | 9.3e-15; 1.3e-14 |
| T9 the same part in 3D | water drawn along by a moving lid over a heated block that fills the floor (this flow is exact in both), against the 3D chain of the same shape 0.25 mm deep: rollers on both faces for plane strain, one face free for plane stress; 0.25 and 0.125 mm | mean rise and side reaction within 1 % at 0.125 mm in plane strain, 2 % in plane stress, and closer than at 0.25 mm | **4.2 %, in both: registered, not met**; closer than at 0.25 mm (5.1 %) |
| T9, without heat at the inlet's edge (post hoc) | the same with the first 1 mm of the plate in foam, which conducts 1/100 as well and has no source | as T9 | 0.04 % in both (0.12 % at 0.25 mm) |
| T10 the mesh, with a real flow | the heated plate held along x at 0.25, 0.125 and 0.0625 mm, plane stress: the reaction on the outlet side | successive differences shrink by ≥ 2 | −93.98, −88.59, −85.74 kN/m (**1.88: registered, not met**) |
| T10, without heat at the inlet's edge (post hoc) | the same with the foam of T9 | as T10 | −69.38, −69.25, −69.22 kN/m (3.8) |
| T11 the heat balance | the runs of T6: source, outer sides and heat to the water | 1e-9 | ≤ 6.3e-14 |
| T12 a sweep | the heat source, the stress-free temperature and a displacement swept over three values each: the flow is solved once, and every point has the bytes of the single document; an inlet velocity swept: solved at every point | as stated | as stated |
| T13 refusals, notes and damage | 18 documents refused before any mesh, the transient kind, a kind that solves every region, a loose solid, a surrounded one, the notes, each warning once; the five faults of H11 | code, path and words; caught | all; 5/5 |

- **T1:** the mesher gives the plate another mesh alone than beside the water, which was not seen when the check was written. The plate's own document is
  solved on the mesh of the plate here.
- **Cause of the T3 miss:** the mesh. The order rises on the next pairs, to 0.96 and 0.99 in plane stress, and 0.90 and 0.99 in plane strain.
- **Cause of the T4 miss:** the registered 2 % was too tight for linear triangles. The stress is one value in a triangle, while the whole stress here comes from a
  change of 2.5 K across 16 of them. The means over eighths of the thickness (post hoc) are 0.9 % off at 0.0625 mm.
- **Cause of the T9 and T10 misses:** in these cases the heated plate reaches the edge where the water enters at 300 K. **Start the heated part behind the inlet.** At such an edge the
  water is held at 300 K and the plate is not, and the temperature there goes as r^λ with λ = (2/π)·atan √(k_fluid/k_solid), 0.11 for water on this metal. The mean
  rise then comes closer by only a factor of 0.86 with each halving of the elements. With the foam λ is 2/3, and the meshes settle.
- **How far off such a document is:** far more than two meshes show. In T9 the plate's mean rise is 62.7, 60.4, 58.5 and 56.8 K from 0.25 to 0.031 mm, steps of 3 to 4 %, and its limit is
  about 46.6 K (these values extrapolated with that factor, and, measured by the review, a solve by another method with cells graded to the edge): 35 % too high at 0.25 mm and still 22 % at 0.031 mm, and the
  stress with it. The 4.2 % of T9 is the difference between the 2D and the 3D mesh, not their error. The heat entry warns of such an inlet in T10
  (`W-INLET-TEMPERATURE`), and a second mesh is no reason to accept that. **In T9, whose water enters through a `traction`, it says nothing at 0.25 mm**, and
  `W-INLET-CONDUCTION` comes from 0.125 mm on.
- **Which value to want:** the 46.6 K is the limit of the problem as written, not the rise of a real part, whose water does not meet the heated plate at a fixed
  300 K. The part of T9 in 3D with 3 mm of empty channel before the plate rises by 63.5 and 63.6 K at 0.25 and 0.125 mm, and it settles. A finer mesh of the document as written moves away from that.

Documents without this link keep every byte: eleven shipped examples of conjugate heat, flow, species transport, the 2D and 3D chains and heat to optical modes,
44 files before and after.

## A part that a current heats and a fluid cools

`electric.steady3d` → `thermal.conjugate3d` carries the heat of a current to the conjugate heat entry that cools the conductor,
and [the link above](#a-part-that-a-fluid-cools) carries its temperature on to the thermal stress. One `3d` component, one way:

```json
"couplings": {
  "heating": {"from": "current.joule_power_density", "to": "cooling.heat_source_density", "transfer": "same_mesh"},
  "expansion": {"from": "cooling.temperature", "to": "structure.temperature", "transfer": "same_mesh"}}
```

[The busbar](../../../examples/simcase/multiphysics_cooled_busbar3d.json) is a copper bar 10 × 4 × 1 mm with 1.5 mV along it
and air at 0.5 m/s over it, held along its length:

```sh
simcase validate examples/simcase/multiphysics_cooled_busbar3d.json
simcase run examples/simcase/multiphysics_cooled_busbar3d.json -o cooled-busbar
```

It takes about 20 s. By hand: the resistance L/(σA) = 10 mm / (5.8e7 S/m × 4 mm²) = 43.1 µΩ gives 34.8 A and 52.2 mW, as the run
does. The air leaves P/(ρcQ) = 11.0 K warmer, so its mean is about 5.5 K up, and the wall is P/(hA) = 32 K above it with
h = Nu k/D ≈ 4.1 × 0.026 / 2.67 mm = 40 W/(m² K) of a long duct: about 38 K. The run gives a mean rise of 35.8 K
(35.1 K at 0.4 mm), a little less because the flow is still developing. Each end pushes with EαA × 35.8 K = 284.9 N.

- **The current is solved on the conductors only**, the regions whose material gives `electrical_conductivity`. Each end
  cuts them out of its own mesh, `same_mesh` compares the two parts exactly, and the heat entry takes the watts of each
  conducting tetrahedron and none elsewhere. Nothing is interpolated. The coupling's record names the conductors under `regions`.
- **A fluid carries no current.** Give it no `electrical_conductivity`; one that is written is refused, not ignored.
- **A solid without `electrical_conductivity` is an insulator** here, such as a thermal pad, and every document that has
  one says so (`I-NO-CURRENT` at `materials.<m>.electrical_conductivity`). In every other document `electric.steady3d` still
  refuses such a material. Leave the key out: a conductivity of 0 S/m is refused.
- **Terminals** go on outer faces. A name that holds faces of a conductor and of other regions takes the conductor's. A
  name without a face of a conductor is refused (`E-SELECTION-UNKNOWN`), and so are a face inside the component and the
  name `interface` (`E-CONTRACT`). In a component of `layers` alone, a side such as `left` is one terminal of every conductor.
- **Each separate conductor needs a potential.** One that only takes up heat, such as a metal plate behind a pad, gets
  0 V, or a material without `electrical_conductivity`; both give the same answer. A conductor that other regions surround has no
  outer face and is refused.
- **Conductors touch by faces or not at all.** Two that meet only along an edge or at a point, or one that comes back and meets itself so, are refused
  (`E-CONTRACT` at `physics.<name>.prescribed_electric_potential`): such a contact has no area, and the current through it would depend on the
  mesh and has no limit. Most are found before any mesh; one that only the mesh shows, with curved faces for example, before the
  current is solved. Let them overlap or share a face, or leave a gap. An `electric.steady3d` document of its own
  [warns](electric_steady3d.md#conductors-that-meet-along-an-edge-or-at-a-point) instead.
- **One heat source.** The coupled heat takes the place of an authored `heat_source_density`, and both together are refused
  (`E-CONTRACT`), as for `thermal.steady3d`. `inward_heat_flux` and `convection` may stand beside it.
- **Constant conductivities, or a loop.** In this chain a conductivity is the value at the expected temperature, and a
  conductivity model is refused. Copper gains about 0.4 % of resistance per kelvin: where that matters, take the temperature back
  to the current ([below](#a-cooled-conductor-whose-conductivity-follows-the-temperature)).
- **What the warnings see.** With `element_order` 1, `W-SOURCE-RESOLUTION` tells of elements too long for the coupled heat in the
  solids, as in [the chain on a 3D component](#the-same-chain-on-a-3d-component); ten-node temperatures bend by themselves. **No
  warning judges the current itself.** It is solved on four-node tetrahedra, and where it turns a corner its power comes
  out too high: in the neck of J5, 2 mm wide, by about 3.2 %, 1.4 % and 0.6 % with elements of 0.8, 0.4 and 0.2 mm
  (estimated from the three). **Nor does the absence of `W-ENERGY-BALANCE` make the temperature right**: under moving water the
  mean rise of that neck is about 5 % too high at 0.2 mm without it. Solve such a part on two meshes.
- A [sweep](#sweeps-one-value-several-points) may take the voltage or a component of the inlet velocity. The flow is solved
  once for all voltages. Studio's workspace opens and checks the document and does not run it; its [sweep page](studio_sweep.md)
  solves the sweep.

Checks J1 to J11, fixed before the code
([`tests/simcase/test_multiphysics_current_cooled3d.py`](../../../tests/simcase/test_multiphysics_current_cooled3d.py);
measured on Linux x86-64, 2027-01-01). Unless said, a plate 4 × 4 × 1 mm with σ = 5e6 S/m and 5 mV under 1 mm of water, at 1 mm:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| J1 a uniform current under still water | T = 300 K + q″H/k_f + q‴(t² − z²)/(2k) with q‴ = σ(V/L)²; also with an insulating pad of 0.5 mm in between; both routes, P2 temperature | nodes 1e-8 K; power 1e-10 | 2.6e-12 K; 2.2e-16 |
| J2 the heat written by hand | moving water: the same q‴ as `heat_source_density`; both routes | the same SHA-256 of velocity and pressure; temperature 1e-9 of the largest rise | the same; 1.3e-14 |
| J3 two conductors, σ and 4σ | in series; apart with a pad between them, in parallel | current and the power of each, I²R: 1e-9 | 1.3e-15 |
| J4 the balance of the current | every run here: V·I, the heat carried and the heat generated; the balance of each solid and of the discrete heat equation; the coupling's `conservation_residual` | 1e-9; 1e-12 | 2.0e-15; 5.1e-12; 0 |
| J4 the heat the air takes away | the busbar at its 0.5 mm with 0.2, 0.5 and 1 m/s: generated heat − net enthalpy outflow − heat through outer faces | 1e-3 of the heat | 1.9e-3, 4.2e-3, 6.9e-3 (**registered, not met**) |
| J4 the outlet, 0.2 and 0.5 m/s | the busbar at its 0.5 mm: mixing-cup rise over P/(ρcQ), Q the inlet speed times the section | 5 % | −3.0 %, +2.2 % |
| J4 the outlet, 1 m/s | the busbar at its 0.5 mm: mixing-cup rise over P/(ρcQ), Q the inlet speed times the section | 5 % | +5.4 % (**registered, not met**) |
| J5 a neck, power (slow) | two blocks joined by a neck half as wide, 6 × 4 × 1 mm, under water at 10 mm/s; 0.8, 0.4 and 0.2 mm (no independent value) | successive differences shrink by ≥ 2 | 57.39, 56.38, 55.94 mW (ratio 2.28) |
| J5 a neck, mean rise (slow) | two blocks joined by a neck half as wide, 6 × 4 × 1 mm, under water at 10 mm/s; 0.8, 0.4 and 0.2 mm (no independent value) | successive differences shrink by ≥ 2 | 1.495, 1.457, 1.366 K (ratio 0.41: **registered, not met**) |
| J5 a neck, push on the wall (slow) | two blocks joined by a neck half as wide, 6 × 4 × 1 mm, under water at 10 mm/s; 0.8, 0.4 and 0.2 mm (no independent value) | successive differences shrink by ≥ 2 | 7.453, 7.080, 6.560 N (ratio 0.72: **registered, not met**) |
| J6 the Python route | moving water: the plate (extrude) and a block on the floor of a duct (meshloom), P1 and P2; against `solve_steady_electric_3d`, `solve_conjugate_heat_3d` and `solve_thermoelasticity_3d` called in turn by the test | the same SHA-256 of potential, power density, temperature, displacement and stress | the same in all four |
| J7 sweeps | the busbar at 1 mm: three voltages, three inlet speeds; against documents written by hand | every array byte for byte, every summary but the times; the rise goes with V² within 1e-9 | the same; 1.0e-15 |
| J8 refusals and notes | 11 documents before any mesh, a conductor without a potential and its two ways out, the notes, conductors that meet along an edge only (added after review), an insulator beside `thermal.steady3d` | code, path and words | all |
| J9 the evidence and Studio | `simcase evidence` on a saved result; the page's refusal to run | shows these checks and every shortfall; the reason as it was | as stated |
| J10 documents without this link | eight examples of conjugate heat, conduction, Joule heat and the 3D chains, against the version before | the same SHA-256 of every array and of the summaries without the times | the same |
| J11 damaged on purpose | the heat in another order, in the water, a conductor left out, a node moved by one unit in the last place, a terminal that takes faces of the water | caught | 5/5 |

**Cause of the J4 misses:** the mesh of the flow, not the coupling. The missing heat equals the `velocity_divergence` of the heat
entry's `energy_balance`: linear pressures hold the volume flow only in the mean over neighbouring elements, and where the temperature
differs between them the error does not cancel. A uniform temperature has no part in it: with the inlet at 30 K in place of 300 K
the balance is the same. `W-ENERGY-BALANCE` starts at 1 %, so none of the three speeds has it. The solid's own balance, and so the heat that
enters the air, is exact.

**Cause of the J5 misses:** the heat into the moving water, not the current. The same neck with its heat written as a source,
without a current, misses them too (ratios 0.18 and 0.56), and under still water the whole chain meets the criterion (power 2.28,
mean rise 2.18, push 2.02; added afterwards). The review of this work solved the neck with a finite-volume program of its own, on
staggered cells of 1/12 to 1/20 mm: mean rise 1.302, 1.301 and 1.298 K, power 55.42, 55.47 and 55.50 mW. So the mean rise here is
about 5 % too high at 0.2 mm, and 3.5 % at 0.15 mm (1.345 K): the differences start to shrink only below 0.2 mm, where the mesh
begins to hold the thin warm layer beside the wall. **`W-ENERGY-BALANCE` does not tell of this error**: it appears at 0.8 and
0.4 mm and not at 0.2 mm. Refine the mesh beside the wall, and judge such a result with a second mesh.

## A cooled conductor whose conductivity follows the temperature

The temperature that the fluid leaves the conductors at can go back to the current that heats them, where it sets the electrical
conductivity:

```json
"materials": {"copper": {"electrical_conductivity": "physmat:copper_vs_temperature", "…": "…"}, "…": "…"},
"physics": {"current": {"type": "electric.steady3d", "initial_temperature": "300 K",
                        "prescribed_electric_potential": {"left": "2.5 mV", "right": "0 V"}}, "…": "…"},
"couplings": {
  "heating": {"from": "current.joule_power_density", "to": "cooling.heat_source_density", "transfer": "same_mesh"},
  "resistance": {"from": "cooling.temperature", "to": "current.temperature", "transfer": "same_mesh"}, "…": "…"},
"study": {"type": "single", "loops": [
  {"physics": ["current", "cooling"], "method": "fixed_point",
   "tolerance": {"port": "cooling.temperature", "norm": "max_abs", "value": "1e-3 K"},
   "max_iterations": 30, "relaxation": 1}]}
```

[The same busbar with this link](../../../examples/simcase/multiphysics_cooled_busbar_feedback3d.json) takes about 40 s:

```sh
simcase run examples/simcase/multiphysics_cooled_busbar_feedback3d.json -o cooled-busbar-feedback
```

At 2.5 mV the copper ends 76.5 K above the air's 300 K and carries 44.6 A, 111 mW. With its conductivity held at the value at 300 K it
would be 99.4 K, 58.0 A and 145 mW. By hand: at 376.5 K the table gives 4.46e7 S/m, 0.769 of the value at 300 K, and the rise goes with the
power: 0.769 × 99.4 K = 76.5 K.

What [a conductivity that follows the temperature](#a-conductivity-that-follows-the-temperature) says of the model, the table,
`initial_temperature`, `evaluation_temperature`, the loop and its tolerance holds here too. What differs:

- **The flow is solved once.** The fluid's properties do not depend on the temperature, so only the current and the heat are
  solved again. Nor does the heat matrix change, so it is factored once: the loop holds the factor, if it is of at most 2 GiB, and lets go
  of it when it ends. The answer is the same byte for byte. In the busbar with elements of 0.35 mm (52,613 unknowns in the heat) the whole
  run takes 186 s, and each further pass 3.8 s in place of 7.6 s with a factorization in every pass.
- **Only the conductors' temperature goes back**, cut exactly out of that of all solids; a pad beside them gives none. The coupling's
  record names the conductors under `regions`. The conductivity of a tetrahedron is taken at the mean of its four vertices, also of a
  ten-node temperature.
- **The heat must go to the same entry.** An `electric.steady3d` whose own heat does not go to this `thermal.conjugate3d` is refused, and
  so is a temperature from another entry (`E-CONTRACT` at `couplings.<name>`).
- **Fixed temperatures** are compared with the conductivity's range before the run only where they hold a face of a conductor. The
  fluid's inlet and the ambient of a `convection` may lie outside it; a conductor that leaves the range ends the run (`E-OUTSIDE-VALID`, `E-DOMAIN` for a table).
- **Metals under a given voltage do not run away.** Their conductivity falls as they warm, so the heat falls too, and there is always a
  steady state. `electric.steady3d` takes potentials only: a given current, under which a metal can run away, cannot be written in this chain.
- **A conductivity that rises with the temperature can** ([no steady state](#no-steady-state-thermal-runaway)): beyond the last voltage
  the run ends without a result. Near it `W-THERMAL-RUNAWAY` tells of an answer where one pass of the two solves gives back 0.9 or more
  of a change of the temperature, read from the last two changes of the loop; in the bar below that is the last 0.2 % of the voltage before the mesh's own end; further off nothing is said. It is
  a weaker check than that of `thermal.steady3d`, which solves again with quadratic elements: here a coarse mesh can hold a
  state that the part does not have without a word. Compare two meshes.
- A [sweep](#sweeps-one-value-several-points) may take the voltage. The flow is solved once for all voltages.

Checks K1 to K14, fixed before the code
([`tests/simcase/test_multiphysics_cooled_conductor_feedback.py`](../../../tests/simcase/test_multiphysics_cooled_conductor_feedback.py);
measured on Linux x86-64, 2027-01-01). σ(T) = σ₀/(1 + αθ), θ = T − 300 K.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| K1 no dependence | α = 0 in the loop against the one-way chain, a plate under moving water | 1e-12 of the largest temperature, potential, current density, power density, displacement and stress | passed |
| K2 a bar, errors | 2 × 2 × 20 mm between walls at 300 K beside a still gas that takes no heat, σ₀ = 1e5 S/m, k = 10 W/(m K), 0.2 V, α = ±0.004 1/K: the closed form of [the bar above](#checks); highest rise and current at 2, 1 and 0.5 mm | 5e-3 at 0.5 mm | 1.0e-5 and 3.6e-5; 3.4e-5 and 4.7e-5 |
| K2 a bar, current | the same bar: how the error of the current falls from 1 to 0.5 mm | order ≥ 1.5 | 1.63; 1.69 |
| K2 a bar, highest rise | the same bar: how the error of the highest rise falls from 1 to 0.5 mm | order ≥ 1.5 | 1.01; 1.27 (**registered, not met**) |
| K3 σ varies through the thickness | a plate of 1 mm, k = 1 W/(m K), under still water, α = 0.004, and with a pad, α = −0.002: a 1D solve by shooting; highest rise and current at 1, 0.5 and 0.25 mm | 1e-3 at 0.25 mm; order ≥ 1.5 | 6.5e-4, 5.5e-4 (2.02, 2.01); 9.4e-4, 9.0e-4 (1.99, 1.99) |
| K4 the balance of the current | every run here: V·I, the heat carried and the heat generated; the balance of each solid | 1e-9 | passed |
| K4 the heat the air takes away | the busbar at 1.5 mV and 0.5 mm with 0.2, 0.5 and 1 m/s: generated heat − net enthalpy outflow − heat through outer faces | 1e-3 of the heat | 1.9e-3, 4.2e-3, 6.9e-3 (**registered, not met**) |
| K5 moving water, the power | a plate 4 × 4 × 1 mm, 12 mV, under water at 10 mm/s, against a finite-volume program written for this check alone, for flow, heat and current (1/12 mm): the power over that of a constant conductivity, at 0.25 mm | 1e-2 | 0.9237 against 0.9298 (6.6e-3) |
| K5 moving water, the mean rise | the same plate at 0.5, 0.35 and 0.25 mm against 18.87 K of the finite volumes | 5e-2 at 0.25 mm | 22.89, 21.36, 20.67 K, 9.6e-2 (**registered, not met**) |
| K6 the end of the steady states | the bar with α = −0.004, whose steady states end at V\* = √(4k/(σ₀\|α\|)) = 0.316 V | an answer at 0.97 V\* and none at 1.03 V\*; the mesh's own end within 2 % | passed at 2, 1 and 0.5 mm; the ends are 0.3 to 0.6 % below V\* |
| K6 the end, mesh by mesh | the same bar at 2, 1 and 0.5 mm | each end nearer to V\* than the one before | between 0.9953 and 0.9963, 0.9944 and 0.9963, 0.9953 and 0.9972 of V\*: not shown (**registered, not met**) |
| K6 the warning | the same bar at 0.9 V\* and at 0.998 of the mesh's own end, at 2 and 1 mm | none; `W-THERMAL-RUNAWAY` | none; none (**registered, not met**): it comes at 0.994 V\*, 0.2 % below the mesh's own end |
| K6 a metal | α = +0.004 at five times the voltage | the closed form within 2 %, no warning | 1.4e-4, none |
| K7 how the loop is set | relaxation 0.3, 0.5 and 1, tolerance 1e-4 to 1e-8 K, start at 300 and 340 K; the entries in the other order | within 2 tolerances; the same bits | 0.16 of a tolerance; the same |
| K8 the flow | solves in one run; velocity and pressure against the one-way chain | one; the same SHA-256 | one; the same |
| K9 documents without the link | eight examples and the loop of `thermal.steady3d`, against the version before | the same SHA-256 of every array and of the summaries without the times | the same |
| K10 the Python route | the last pass of the plate (extrude) and of a block in a duct (meshloom), P1 and P2, through to the stress, against the galerkin solvers called in turn by the test | the same SHA-256 | the same in all four |
| K11 refusals and notes | eight documents before any mesh, a loop cut short, an inlet outside the model's range, each warning once | code, path and words | all |
| K12 a sweep and a table | two voltages against documents written by hand; copper by physmat's table against V²A/(Lρ) | byte for byte but the times; 1e-2 | the same; passed |
| K13 damaged on purpose | the temperature of all solids, a node moved by one unit in the last place, other nodes, σ left at the start, the heat of the pass before | caught | 5/5 |
| K14 a neck, power (slow) | the neck of J5 at 5 mV, α = 0.004, at 0.8, 0.4 and 0.2 mm (no independent value) | successive differences shrink by ≥ 2 | 57.04, 56.05, 55.63 mW (ratio 2.37) |
| K14 a neck, mean rise (slow) | the neck of J5 at 5 mV, α = 0.004, at 0.8, 0.4 and 0.2 mm (no independent value) | successive differences shrink by ≥ 2 | 1.631, 1.594, 1.510 K (ratio 0.43: **registered, not met**) |

**Cause of the K4, K5 and K14 misses:** the mesh of the flow, not the loop. The one-way chain, with a constant conductivity, misses the same criteria by as much:

- the heat the air takes away, at 0.2, 0.5 and 1 m/s: 1.9e-3, 4.2e-3 and 6.9e-3 with the loop, and 1.9e-3, 4.2e-3 and 6.9e-3 without it (J4);
- the mean rise of the plate under water at 0.25 mm: 9.6 % too high with the loop (20.67 K against 18.87 K), and 10.3 % without it (22.38 K against
  20.29 K of the same finite volumes);
- the ratio by which the differences of the neck's mean rise shrink, 2 asked: 0.43 with the loop, and 0.41 without it (J5).

The water's thin warm layer beside the wall is not held by these meshes. A temperature that is too high makes the
conductivity too low, so an error of the cooling enters the power too: here by 0.7 %. **Where the conductivity rises
with the temperature the error grows**: the neck at 30 mV and 0.4 mm with α = −0.004 takes 2.99 W and is 77.6 K warm on the mean, against 64.0 K of a
finite-volume program written for the review, 21 % too high, where a constant conductivity is 10 % off. Refine the mesh beside the wall, and compare two meshes.

**Cause of the K2 miss:** the coarse meshes are better than their size. The error of the highest rise is 1e-4 of the rise at 2 mm already
and falls to 1e-5 without a steady order, with a change of sign; the threshold of its size is met 500 times over.

**Cause of the K6 miss:** at V\* this conductivity has no limit in the middle of the bar, and elements lose such a peak first. The three ends
lie within 0.3 % of each other, closer than the search for them (0.2 %) can order.

**Cause of the miss of the warning:** its limit, 0.9 of a change given back, was fixed from the closed form, in which it is 0.5 % below the end. On a
mesh, whose end comes earlier, the share rises later and faster: at 0.998 of that end it is still below 0.9. The limit was not changed afterwards.
Do not take a run without this warning as far from the end. The error of the mesh grows there without a word: in the review's check, a plate under
still water with 1 mm elements at 0.995, 0.998 and 0.9995 of its last voltage had a highest rise 1.1, 1.6 and 2.6 % too low and no warning.

Limits: steady only, one mesh; the loop is judged on the temperature. Studio opens and checks the document and does not run it.

## A current switched on and off

A transient study follows the 3D chain in time: a current that is switched on and off, the temperature it makes and the thermal
stress at the times you choose. The heat entry is then `thermal.transient3d` in place of `thermal.steady3d`.

```json
"physics": {
  "current": {"type": "electric.steady3d", "prescribed_electric_potential": {"left": "60 mV", "right": "0 V"},
              "electric_potential_window": ["0 s", "2 s"]},
  "heat": {"type": "thermal.transient3d", "initial_temperature": "300 K",
           "prescribed_temperature": {"left": "300 K", "right": "300 K"}},
  "structure": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                "supports": {"left": "roller", "right": "roller", "bottom": "roller", "z0": "roller"}}},
"couplings": {
  "heating": {"from": "current.joule_power_density", "to": "heat.heat_source_density", "transfer": "same_mesh"},
  "resistance": {"from": "heat.temperature", "to": "current.temperature", "transfer": "same_mesh"},
  "expansion": {"from": "heat.temperature", "to": "structure.temperature", "transfer": "same_mesh"}},
"study": {"type": "transient",
          "time": {"unit": "s", "values": [0, 0.5, 1, 1.5, 2, 2.5, 3]},
          "structure_time": {"unit": "s", "values": [1, 2, 3]},
          "loops": [{"physics": ["current", "heat"], "method": "fixed_point",
                     "tolerance": {"port": "heat.temperature", "norm": "max_abs", "value": "1e-4 K"},
                     "max_iterations": 20, "relaxation": 1}]}
```

[A copper strap between two walls](../../../examples/simcase/multiphysics_current_pulse3d.json) takes 60 mV for 2 s:

```sh
simcase run examples/simcase/multiphysics_current_pulse3d.json -o current-pulse
```

It runs in about 3 s. The strap's middle reaches 328.3 K when the voltage goes off, the current falls from 1156 A to 1076 A as the copper warms, and the strap pushes on
the walls with 781 N. By hand: the strap is 19.7 K warmer on the mean, and E α 19.7 K times its section of 20 mm² is 781 N.

What is solved when:

- **The current is steady in every interval** of `study.time`, with the voltage on or off. `electric_potential_window` `[on, off]` has the
  meaning it has in [`joule.transient3d`](joule_transient3d.md): an interval is on when its midpoint lies inside, and both ends are study times. Without it the
  voltage is always on. It is read in a transient study only.
- **The heat is that of [`thermal.transient3d`](thermal_transient3d.md)**, backward Euler from one study time to the next, with its
  warnings of a step that is too long or too short.
- **The structure is quasi-static**: one elastic solve at the temperature of each time of `study.structure_time`, every study time when the key
  is absent. Inertia is left out. Its times are study times.
- **A conductivity that follows the temperature** ([the model or the table](#a-conductivity-that-follows-the-temperature)) needs the link back and an
  entry of `study.loops`. Each interval is then iterated until the temperature at its end changes by less than the tolerance, and the
  conductivity is that at its end. An interval that does not converge ends the run (`E-LOOP-DIVERGED`) and is named, as is one in which the temperature
  leaves the range. The start is the heat entry's `initial_temperature`; one in the electric entry is not read.

### The largest stress, and the times that miss it

The structure's summary has the largest displacement and von Mises stress at each of its times, the force on each support, and under `peak_von_mises_stress`
the largest stress of all with its time and place. Its fields are kept at the times of `structure_time` only. If the largest
stress may come at another time, the run looks for it, and says so when it finds one or cannot exclude one:

- **At a study time without the structure.** The thermal stress is linear in the temperature, so at such a time it is at most that on the straight
  line between the neighbouring solved times plus the stress of the temperature's departure from that line. E α / (1 − 2ν) times the largest
  departure of each part stands for the second, an estimate that a sharp corner or a stiff part beside a hot one can exceed. While such a bound is above the largest stress found, the structure is solved at the time of the largest bound, at no more than three times, and beside the
  largest of all at its two neighbours. What these give is under `peak_search.checked`. The times whose bound is then still more than 1 % above the largest stress found
  are under `peak_search.not_excluded`, and `finished` is false.
- **Between study times.** A parabola through the largest stress of each tetrahedron and its two neighbouring study times gives an estimate,
  `peak_search.between_study_times`. At the time the voltage is switched the stress has a corner, and no estimate is made.

Where either is more than 1 % above the largest stress of the result, `W-PEAK-BETWEEN-TIMES` names the time to add. It also comes when the search did not finish, with the words that a larger
stress *may* have been missed; often there is none, and only a run without `structure_time` can tell. The parabola sees only what the
study times hold: an error of long steps is told by `W-TIME-STEP`, and a peak above the estimate of the bound is not told.
To be sure, leave `structure_time` out.

A thin part that buckles at some study time, kept or not, is told of by `W-THERMAL-BUCKLING` with the time
([Buckling of a thin part](mechanics_thermoelastic3d.md#buckling-of-a-thin-part)).

How often that fails was measured after a review had found silent misses in the first version: 48 models of three parts with random materials, 21 to 61 times and 200 random choices of 1 to 5
`structure_time` each ([the model](../../../tests/simcase/transient_chain3d_cases.py)). Of these 9,600 searches the first version missed more than 1 % without a word in 85, this one in none. It
said in 600 that a larger stress may have been missed; in 547 of them there was none. The stress reached at most 1.3 times the estimate of the bound.

### Results of a transient study

`summary.json` of the run adds `study` with `time` and `structure_time`. A loop's record has `iterations_per_interval`, the largest of them as
`iterations`, and as `residuals` the last change of each interval. A coupling's record holds the largest `max_abs_difference` and
`conservation_residual` of all its `transfers`. The folders:

- the electric entry, `electric.steady3d-history-v1`: potential, current density, conductivity and heat of every interval, the current and the
  power of each, `electric_on`, and the energy over the study;
- the heat entry: a `thermal.transient3d` result as it is;
- the structure, `mechanics.thermoelastic3d-history-v1`: temperature, displacement, strain, stress and reaction at each of its times.

The sizes are bounded before anything is solved, as those of the single documents: 2e6 (intervals × nodes) for the current and 5e7 stored values for the
structure. Fewer times in `structure_time` keep a fine mesh below the second. In Python, `result.results["structure"]` has
`time`, `displacement`, `stress` and `von_mises_stress` with the time first.

### Refused in a transient study

| Problem | Code and path |
|---|---|
| `time` or `structure_time` in a single study or a sweep, `parameter` or `values` in a transient one | `E-CONTRACT` at `study.<key>` |
| a transient study without `time` | `E-KEY-MISSING` at `study.time` |
| `thermal.transient3d` without a transient study, or any other type beside it in one (`thermal.steady3d`, a fluid) | `E-CONTRACT` at `physics.<name>.type` |
| a transient study without `thermal.transient3d` | `E-CONTRACT` at `study.type` |
| a time of `structure_time`, or an end of the window, that is not a study time | `E-CONTRACT` at that key |
| a structure with `element_order` 2 | `E-CONTRACT` at `physics.<name>.element_order` |
| radiation on a heat entry in a loop | `E-CONTRACT` at `physics.<name>.radiation` |
| an authored `heat_source_density` beside the coupled one | `E-CONTRACT` at `physics.<name>.heat_source_density` |
| a history above the bounds | `E-MESH-ESTIMATE` at `study.time`, `E-MESH-COUNT` at `mesh.element_size` |

### Checks of the transient study

T1 to T14 were fixed before the code
([`tests/simcase/test_multiphysics_transient_chain3d.py`](../../../tests/simcase/test_multiphysics_transient_chain3d.py); measured on Linux x86-64,
2027-01-02). The bar is 20 mm long with σ₀ = 1e5 S/m, k = 10 W/(m K), 0.2 V and C = 3e6 J/(m³ K); τ is the time in which its heat leaves.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| T1 current and heat, σ constant | the same problem as a `joule.transient3d` document: temperature, potential and power | 1e-10 | 0; 0; 0 |
| T1 current and heat, σ(T) | the same problem as a `joule.transient3d` document: temperature; power | 1e-6 K; 1e-7 | 2.4e-11 K; 2.6e-12 |
| T2 heat and stress | the same heat written as `heat_source_density` with a window in a `mechanics.transient_thermoelastic3d` document: displacement, stress, force | 1e-9 | 2.8e-15; 6.6e-15; 5.8e-15 |
| T3 a plate, held at z0, off at 0.3 τ | series solution, 0.25 mm, steps of τ/160: temperature; displacement; stress; force | 2e-2; 2e-2; 5e-2; 2e-2 | 3.1e-3; 5.7e-3; 1.6e-2; 2.8e-3 |
| T4 an insulated bar, order | θ + αθ²/2 = σ₀E²t/C and the stress −Eβθ/(1 − 2ν) with 49, 99 and 199 steps | order ≥ 0.9 | 0.995; 0.997 |
| T4 an insulated bar, error | the same, at 199 steps | 1e-3 | 9.7e-4 |
| T5 a bar between walls, σ(T), on and off | a 1D program written for this check: highest rise; current; push on the wall, at 0.625 mm and 192 steps | 1e-2 | 2.8e-3; 2.6e-4; 3.6e-3 |
| T5 the same, as mesh and step shrink | the same at 2.5, 1.25 and 0.625 mm with 48, 96 and 192 steps | each error falls | 5.5e-3, 4.6e-3, 2.8e-3; 1.6e-3, 6.1e-4, 2.6e-4; 2.2e-2, 8.5e-3, 3.6e-3 |
| T6 energy | ∫V·I dt, the Joule heat, and the heat stored and let out | 1e-9 | 2.6e-15; 1.8e-15 |
| T7 a long time | the steady chain with its loop, α = ±0.004 1/K: temperature, current, stress | 1e-6 | 3.2e-12 |
| T8 the solvers called in turn | each interval's current and each time's stress by galerkin, called by the test | the same SHA-256 | the same |
| T9 a missed largest stress | 25 study times, the structure at 4 that leave out the switch-off: the warning, and the value against a run with all | a warning; 1e-9 | a warning, 61.4 % more; 0 |
| T9 no false warning | the structure at every time; at 3 times with the switch-off | none | none; none |
| T10 a peak between study times | a plate that the heat reaches after the switch-off: estimate at 10, 20 and 40 steps against 160 | 2e-2 or a warning | −3.1e-2 with `W-TIME-STEP`; −1.5e-2; −6.7e-3 |
| T11 documents without a transient study | ten examples and the loop of `thermal.steady3d`, against the version before | the same SHA-256 of every array and of the summaries without the times | the same |
| T12 refusals and notes | the table above, a loop cut short, a temperature out of range, each told once | code, path and words | all |
| T13 damaged on purpose | the voltage off one interval late, the temperature of the time before for the stress, σ left at the start, the kept current of the first pass, a temperature moved by one unit in the last place, no search for a larger stress | caught | 6/6 |
| T14 cost, σ constant | 56,832 tetrahedra, 41 times: time and peak memory over the sum of a `joule.transient3d` and a `mechanics.transient_thermoelastic3d` run | 1.2; 1.5 | 0.73 (58.5 s, 80.3 s); 0.47 (701 MiB, 1486 MiB) |
| T14 cost, σ(T) | 56,832 tetrahedra, 41 times: time and peak memory over the sum of a `joule.transient3d` and a `mechanics.transient_thermoelastic3d` run | 1.2; 1.5 | 1.06 (141.2 s, 132.8 s); 0.56 (841 MiB, 1496 MiB) |
| T14 cost, σ constant | 122,880 tetrahedra, 20 times: time and peak memory over the sum of a `joule.transient3d` and a `mechanics.transient_thermoelastic3d` run | 1.2; 1.5 | 0.96 (102.5 s, 106.6 s); 0.54 (939 MiB, 1743 MiB) |
| T14 cost, σ(T) | 122,880 tetrahedra, 20 times: time and peak memory over the sum of a `joule.transient3d` and a `mechanics.transient_thermoelastic3d` run | 1.2; 1.5 | 1.02 (181.8 s, 178.5 s); 0.65 (1138 MiB, 1759 MiB) |

T14 was registered for about 100,000 tetrahedra at 41 times. The bound on the stored stress allows about 57,000 at 41 times and 20 times at 122,880, so both were measured,
on four cores. `mechanics.transient_thermoelastic3d` has the heat of a constant conductivity in both comparisons.

Limits of this study: one window of one voltage, steps as written (no adaptive steps), the one-way link from the temperature to the stress, one mesh of four-node tetrahedra. Studio opens and
checks the document and does not run it. No fluid and no inertia take part.

## Heat → n(T) → optical modes

The `em.modes2d` input `temperature` (K, element, `single`) takes the node temperature of a
`thermal.steady2d` entry (its output `temperature`, K, node). For each triangle the modes kind
takes the P1 mean T of its three node temperatures and uses

n = n₀(λ) + (dn/dT) (T − T_ref)

where n₀(λ) is the material's refractive index (a constant, n + i k, or the Sellmeier model).
Only the real part changes; the extinction coefficient k is unchanged. A triangle whose index
change is exactly zero keeps its material's permittivity bit for bit.

Every optical material of a coupled entry needs a thermo-optic model:

- a local record gives both `thermo_optic_coefficient` (dn/dT, for example `"1.8e-4 1/K"`)
  and `reference_temperature` (T_ref, for example `"300 K"`); one without the other is
  `E-KEY-MISSING`;
- `physmat:Si` and `physmat:SiO2` carry the model: dn/dT is physmat's `thermo_optic_dn_dT`
  (1.8e-4 and 1.0e-5 1/K) and T_ref is 300 K. Another library material has none.

The two keys are material keys of multiphysics documents only: in a single-physics document
they stay unknown keys (`E-KEY-UNKNOWN`). Without a coupled temperature input they are checked
and reported unused.

Limitations of this coupling:

- A heat → modes document may use `physmat:Si` and `physmat:SiO2`: steady heat reads their
  constant 300 K handbook `thermal_conductivity` (148 and 1.38 W/(m K);
  [heat regions](thermal_regions2d.md)), and the modes kind their thermo-optic model. The
  conductivity does not follow the temperature; where the rise is large, write local records.
- physmat's Sellmeier data are given at 293.15 K (SiO2) and 299.15 K (Si); the thermo-optic
  shift is taken from 300 K, and n₀ is the Sellmeier value at the run's wavelength.
- The thermo-optic model is linear in T; there is no thermal expansion or stress-optic effect.

## Solve order and loops

The solve order is derived, not stored. The runner orders the physics by the coupling graph:
its strongly connected groups, then topological order; among groups that are ready, the one
whose first physics comes first in the `physics` block goes first, and the members of a group
keep that order. A group of two or more physics is a cycle.

**What the mesh alone decides is refused before anything is solved.** The entries are meshed first and asked what their
solve would refuse, and each is solved on that mesh when its turn comes:

- a structure with more displacement unknowns than its limit, or whose supports leave it free to move, in 3D and in 2D;
- a body of `thermal.steady3d` that nothing holds at a temperature, and a conductor without a potential;
- a flow or a temperature of `thermal.conjugate3d` above its limit, where a current heats it;
- a history above its bound in a [transient study](#a-current-switched-on-and-off).

Every point of a sweep does so for itself, and a sweep does not change the mesh, so what one point refuses for its mesh all do.
Before
each mesh the run says whose it is, on the command line and with a `physics_preparing` [event](#python); Studio's page for 3D chains can be stopped
[while they are made](workspace.md#the-3d-chain-electric-conduction--heat--thermal-stress).
`simcase validate` makes no mesh and cannot tell of these. What only a solve shows still comes in its turn, such as a system above
the factoring limit that the iteration does not solve.

A cycle runs only with an accepted loop: an entry of `study.loops` for exactly that group.

```json
"study": {"type": "single", "loops": [
  {"physics": ["a", "b"], "method": "fixed_point",
   "tolerance": {"port": "a.y", "norm": "max_abs", "value": "1e-6 K"},
   "max_iterations": 30, "relaxation": 0.5}]}
```

A cycle without one is `E-COUPLING-CYCLE` at `study.loops`; its message names the group and
its couplings and gives the entry above as a suggestion (the defaults: `fixed_point`, the
first member's first output in the cycle with `max_abs` and `1e-6` in that port's unit, 30
iterations, relaxation 0.5). A loop entry is checked: its physics are exactly one cycle, one
entry per cycle, `method` `"fixed_point"`, a tolerance port that is an output of the loop with
a positive value in that port's unit, `norm` `"max_abs"`, `max_iterations` a whole number of at
least 2 and `relaxation` in (0, 1]. The tolerance port is the source of a coupling inside the
loop, and its value is a change: a temperature tolerance is a temperature difference (`"1e-6 K"`
or mK; `degC` is refused as ambiguous).

An accepted loop runs as an under-relaxed fixed point, x ← (1 − w) x + w G(x), on the fields of
the couplings inside the cycle. Each iteration solves the members in their order; the field of
a coupling inside the loop enters the next solve relaxed by w (the first iteration takes it as
sent). The residual of an iteration is the fixed-point residual |G(x) − x| of the field the
tolerance port sends: the largest difference (`max_abs`, in that port's unit) between what the
port sends now and the relaxed field the loop carried into this iteration. It does not shrink
with a small relaxation, so a small w cannot end the loop early. The first residual is
measured at the second iteration. The loop has converged when the residual is at most the
tolerance; the result then records each residual. A loop that reaches
`max_iterations` fails with `E-LOOP-DIVERGED` at `study.loops` and its residual history; it
never returns the last iterate as a result, and nothing is written.

Two pairs of built-in types form a cycle: `electric.steady3d` with `thermal.steady3d`
([a conductivity that follows the temperature](#a-conductivity-that-follows-the-temperature)) or with `thermal.conjugate3d`
([a cooled conductor](#a-cooled-conductor-whose-conductivity-follows-the-temperature)). In both the heat of the current
is not relaxed: the heat solve always takes the heat of the electric solve just made, and only the temperature is relaxed,
as in the loop of a CAD study. Were both relaxed, two things would go wrong for w below 1. The saved heat would be a mix of
the last currents' and not the last one's, so the electric power and the heat would not balance. And the residual of the second
iteration would be about w times the real one, because the heat had only moved by w. A kind names such an input in its
hook (`as_sent`); no other kind does, and every other loop relaxes all its fields. A field that is not relaxed has no
residual, so the tolerance cannot be on it, and the offered entry is on `heat.temperature`. This loop also has a start, the
electric entry's `initial_temperature`, so the electric entry is solved first in every iteration, whatever the order of the
`physics` block, and the first residual is measured at the first iteration.

## Sweeps: one value, several points

A sweep runs the whole document once per value of one quantity: for example the voltage of a chain, with
the temperature and the stress of every voltage. Studio does the same on its [sweep page](studio_sweep.md).

```json
"study": {"type": "sweep", "parameter": "physics.dc.prescribed_electric_potential.right",
          "values": {"unit": "V", "values": [0.05, 0.1, 0.2]}}
```

- **The value.** `parameter` names one quantity of a physics entry, or one property of a material written in the document, by the path rule of
  [`sweep_point`](sweep_point.md#which-leaf-the-path-rule), whatever the entry's type. A choice (an enum), a
  geometry or mesh value is refused (`E-CONTRACT` at `study.parameter`). `values` is a tagged
  array with one unit for all (`"200 mV"` in the list is refused), or a plain list for a quantity without a unit: 1 to
  1,000 values, none twice, in any order. A value written with its `accept` is swept as `<path>.value` where it stands directly
  under its key. Under a name, such as the potential of one side, write the value alone and the `accept` in the physics entry.
- **One component of a vector** is a value too. In a list such as `["0.2 m/s", "0 m/s", "0 m/s"]` it is named by its number
  from 0, in the spelling that the reader's messages use; in an object such as `{"x": "0 mm"}` by its name:
  `physics.structure.traction.right[0]`, `physics.structure.prescribed_displacement.left.x`. The other components stay
  as written. A whole vector is refused, and the message gives the paths of its components.
- **A material** is swept by one constant: `materials.copper.thermal_conductivity`. It holds wherever the material is, in every physics that
  reads it, and those physics and all that follows from them are solved again. The flow over a part is solved again for the viscosity and the density of
  the fluid, and not for the conductivity of the part. A table, a model, a value of the library and the values that carry the
  temperature to the modes (`thermo_optic_coefficient`, `reference_temperature`) are refused, and so is a property that no physics of the document reads.
- **A convection and a radiation** are swept by the values at one face: `physics.heat.convection.top.heat_transfer_coefficient`,
  `physics.heat.radiation.top.emissivity`, and the `ambient_temperature` of either. A face with dots in its name can be written in quotes.
- **A point is a document**: the one written here with that value in place of the swept one and a `single`
  study. Its result files hold that document's arrays, bit for bit, and its summaries but for the times, whatever the other points and their
  order. Only `log.txt` can differ: it says which physics were used again. `study.loops` holds for every point.
- **Reading.** `simcase validate` reads the document of every point (about 0.015 s each). A value that a
  physics refuses is an error at `study.values[k]`, and nothing is solved.
- **A point that fails in its solve** (a refusal, a loop that does not converge, an error of the solver) is
  recorded as `refused` with its `code`, `path` and `message`, and the next point runs. `simcase run` then writes the results,
  names each refused point and ends with exit code 2. An interrupt, a lack of memory, a full disk or a
  defect of the program ends the sweep with that error (with workers, a lack of memory refuses the point only): the finished points stay on disk and the others
  are `cancelled`.
- **Nothing is solved twice without need.** The physics that the swept value does not reach through the couplings are solved at
  the first point and used again; each point lists them under `reused`. Sweeping the first physics
  of a chain, such as its voltage, changes them all. Inside a physics that is solved again, its mesh and the flow of a
  [part that a fluid cools](#a-part-that-a-fluid-cools) are used again when everything they are made from is the same, byte for
  byte, as at the last point: for the mesh the whole text of that physics' entry, geometry, materials and mesh; for the flow its mesh,
  model, viscosity, density, boundary velocities, tractions, body force and the solver's settings. So a voltage or an inlet temperature
  solves the flow once, and an inlet speed solves it at every point. The factor of that part's heat matrix is used again too, where the matrix, which holds
  the conductivities, the heat capacity, the velocity and the heat transfer coefficients, is the same byte for byte: a voltage or an inlet temperature changes its
  right-hand side only. One factor is held, of at most 2 GiB, and it is let go before a flow is solved again. With elements of 0.3 mm in the busbar (81,963 unknowns
  in the heat) a further point took 17 to 18 s in place of 28 s, its saving included. The swept path itself decides nothing, and what cannot be compared is
  solved again. The warnings of a flow used again are told at every point; its time in the point's `timing` is then near zero.
- **Several points at once.** `simcase run model.json --workers 2` solves the points in two processes of one BLAS thread each.
  Without it they run one after another, which needs less memory and for a flow that is used again can be as fast, because each process solves
  the flow for itself. The first point runs alone: its peak memory tells how many workers the available memory holds, and
  a smaller number is said in `log.txt` (where the memory cannot be read the number is as asked). A process that ends
  without an answer, or has no memory for its point (`MemoryError`), has it solved once more; if that fails too, the point is `refused` with the words that
  the memory may have been too small and that fewer workers can help.
  The points' arrays and the order in every file do not depend on the number of workers. The `reused` lists and `log.txt` can: which
  physics a process had solved before depends on the points it got. That changes no other file.
  On macOS the last bits of the arrays can differ: seen there in the temperature of a sweep with a loop, solved with two workers and without.
- **A sweep that was ended.** `simcase run model.json -o volts --resume` goes on in the folder `volts` of a run that was interrupted, killed or
  ended by an error: it keeps the points that are there and solves the others, and those refused for lack of memory. It takes `--workers` too, whatever the
  first run had. The folder is then that of a run in one go but for the times, the `reused` lists and the log of the first point after the break, which
  solves what the others use again. While points are left the folder has `unfinished.json`, which names the version of simcase that solves it. The command
  refuses, with the reason and without a change to the folder: a document that is not the folder's `model.json` byte for byte; another version of simcase;
  a folder without that file, such as one that Python or Studio wrote, or an older version; and one that a process is still solving. Where nothing is left
  it says so. A folder that does not exist is a new run.
- **Threads.** The command line and every worker use one BLAS thread. Python without `workers` uses the threads of its
  environment, and some results, such as optical modes, then differ in their last digits from those of one
  thread. For equal bits set `OPENBLAS_NUM_THREADS=1` before Python starts.
- **Memory and disk.** `simcase run` saves each point as it ends and keeps none of its fields, so memory does not
  grow with the number of points. The disk does: each point has its `fields.npz` files. With
  `results.save_fields` false it has none, and `sweep.csv` still has the numbers.
- **Modes are not matched between points** (`I-MODES-NOT-MATCHED`): each point lists its modes in its own
  order, so the same place in the list can be another mode at another point. There is no group index, and
  `study.tracking` is refused. A single-physics [`em.modes2d`](document_format.md) sweep matches its modes.

For example, the speed of the air over [the cold plate](#a-part-that-a-fluid-cools):

```json
"study": {"type": "sweep",
          "parameter": "physics.cooling.flow.prescribed_velocity[\"stack.air.domain.x0\"][0]",
          "values": {"unit": "m/s", "values": [0.1, 0.2, 0.4]}}
```

The name of the inlet has dots and stands under a nested key (`flow`), so it is written in quotes. With elements of 1 mm the
mean rise of the plate is 54.6, 40.6 and 32.1 K, and the plate pushes on its walls with 356, 265 and 209 N, which is
EαA times the mean rise. Two things to look at in such a sweep:

- **The mesh.** Faster air has a thinner boundary layer, and one mesh serves every point. With elements of 0.5 mm the push is
  248.6 N at 0.2 m/s and 193.3 N at 0.4 m/s: the mesh of 1 mm is 6.4 % too high at the first speed and 8.3 % at the
  second, against the finer mesh. Repeat the fastest point on a finer mesh.
- **Accepted warnings.** An `accept` of the document holds at every point, with the reason as written, even where the
  reason gives the numbers of another speed. Each point's own `summary.json` and `simcase evidence` give the warning with
  that point's numbers, and these can be far from the reason's. The reason for `W-INLET-TEMPERATURE` gives 3.4 %; at 1 mm the
  share is 8.4 % at 0.2 m/s, 13 % at 0.4 m/s, 26 % at 1 m/s and 92 % at 5 m/s, and it stays accepted. Read the warnings of the
  fastest and the slowest point. A warning of another code stays open: at 0.1 m/s this plate adds `W-INLET-CONDUCTION`, and at 5 m/s
  `W-ENERGY-BALANCE`. At 50 m/s the flow has no answer on this mesh and the point is refused.

```
<out>/
  summary.json    result "multiphysics-run-v1", format, name, diagnostics, defaults_applied,
                  solve_order, complete, study, timing
  sweep.csv       one row per point: value, status, code, then every number of the physics' summaries
  model.json      the document as read
  log.txt
  point_0000/     the first point: the folder of a single run, as in the next section
  point_0001/     ...; a refused or cancelled point has no folder
```

The `summary.json` of a sweep has **no** `physics`, `couplings` and `loops`: they are in the `summary.json` of each
point. Its `study` has the `parameter`, the `values` in SI and the `points`, in the order of the values:

- `authored`, `value` (SI), `unit` and `status` (`done`, `refused` or `cancelled`);
- for `done`: `folder`, `reused` and `summary`, a list of `[name, value, unit]` such as
  `["heat/maximum_temperature", 302.5, "K"]`. These are the numbers of each physics' own summary without its
  inputs, times and lists of more than 16 numbers;
- for `refused`: `code` (null for an error without one), `path` and `message`.

`complete` is false when a point is `cancelled`. `summary.json` and `sweep.csv` are replaced whole after every point, and a folder
`point_<k>` is always a whole result. What a point is told
is added to the sweep's `diagnostics` as `point k (value): …`, once per code and path; each
point's own `summary.json` has all of it. The warnings are not given as Python warnings. The output folder must not exist yet, so no point of an
earlier sweep can be taken for one of this; only `--resume` and [`resume=True`](#python) go on in one. A point that could not be saved whole is left as
`point_<k>.partial`. With workers it is removed, unless the sweep's own process was killed.

Checks S1 to S11, fixed before the sweep was written
([`tests/simcase/test_multiphysics_sweep.py`](../../../tests/simcase/test_multiphysics_sweep.py);
measured on Linux x86-64, 2027-01-01). The bar and the strip are those of the examples, at 0.05, 0.1 and
0.2 V; the rise is θ = σV²x(L − x)/(2kL²), at most σV²/(8k):

| Check | Reference | Threshold | Measured |
|---|---|---|---|
| S1 every point: the 2D chain, the 3D chain on both mesh routes, heat → modes | the single document with the value written by hand | every array byte for byte, every summary and `model.json` but the times | the same |
| S2 the bar's temperature at 1.25 mm | θ(x); the rise divided by V² is the same at every point | 1e-2 of the largest rise; 1e-9 | 3.4e-3; 9e-15 |
| S3 the force of the walls | EαAσV²/(12k) = 250, 1000, 4000 N | 1e-2 at 1.25 mm; the error decreases over 2.5, 1.25, 0.625 mm, order ≥ 1.5 on the last pair; force / V² 1e-8 | 249.4, 997.7, 3990.9 N; order 2.04; 2e-16 |
| S4 the strip at 0.1, 0.05, 0.025 mm | θ(x); the mean of σ_zz = −EασV²/(12k(1 − ν)) | errors decrease, order ≥ 1.5 on the last pair; at 0.025 mm 5e-3 and 1e-2; rise / V² 1e-9 | 1.3e-4 (order 2.19) and 2.2e-4 (order 2.00); 2e-13 |
| S5 the slab at a uniform 310 K, 1.50, 1.55 and 1.60 µm | the dispersion between PEC walls | 3e-3 at 0.04 µm, 1e-3 at 0.02 µm; order 1.8 to 2.2 down to 0.01 µm | 1.3e-3, 3.5e-4, 8.7e-5; orders 1.90 and 2.01 |
| S6 the values in reverse order | the same points | byte for byte | the same |
| S7 a physics the value does not reach | the calls counted; S1 | one solve; byte for byte | one; the same |
| S8 a loop whose middle point diverges (test-local kinds) | the closed fixed point | within the bound of the tolerance; `E-LOOP-DIVERGED`, and the next point solved | as stated |
| S9 refused points, an interrupt, a defect, a failing save, an existing folder | the rules above | status, words, exit code and files | as stated |
| S10 `simcase run`, `run(doc).save(out)` and `outdir` | each other | the same files and arrays | the same |
| S11 2 and 12 points with `outdir` | the results alive, counted | at most one, none at the end | as stated |

Checks of a swept component, fixed before it was written
([`tests/simcase/test_sweep_components.py`](../../../tests/simcase/test_sweep_components.py); the plate at 1 mm):

| Check | Reference | Threshold | Measured |
|---|---|---|---|
| C1 the plate at 0.1, 0.2, 0.4 m/s; the strip with a traction or a held side of three values | the document written by hand | every array byte for byte, every summary but the times | the same |
| C3 the heat of the plate | net enthalpy outflow = the heat that enters; over ρcQ it is qA/(ρcUHW) at 0.2 and 0.4 m/s | 1e-3; 5 % | 3.5e-4; 2.6 % and 0.7 % |
| C4 the push on the walls | EαA × the volume mean of the plate's rise; both fall with the speed | 1e-8 | 2e-15 at 0.2 m/s; they fall |
| C5 the strip's free end under 1 and 2 MPa | u grows by tL(1 + ν)(1 − 2ν)/(E(1 − ν)) | 1e-8 | passed |
| C11 a speed of 50 m/s among the others | refused, and the others as C1 | as stated | as stated |

Checks of the answers used again and of the workers, fixed before they were written
([`tests/simcase/test_multiphysics_sweep_reuse.py`](../../../tests/simcase/test_multiphysics_sweep_reuse.py), smaller; measured on
Linux x86-64 with 4 cores, 2027-01-01). The busbar is [the one a current heats](#a-part-that-a-current-heats-and-a-fluid-cools):

| Check | Reference | Threshold | Measured |
|---|---|---|---|
| P1 three points of the busbar at 0.8 mm, the strip, heat → modes; no workers, 1, 2 and 3; the values reversed | the document written by hand | every array byte for byte, every summary and `model.json` but the times | the same |
| P2 the same with the threads left to the environment, in Python | the document solved alone in the same way | the same for the busbar and the strip; the modes are measured | the same, the modes too at 0.04 µm; at 0.02 µm the modes with one thread and with more differ in their last digits |
| P3 one change at a time: inlet speed, outlet traction, body force, viscosity, density, flow model, mesh size, geometry; voltage, inlet temperature, conductivity of the air, stress-free temperature, the settings of a loop | flow solves counted; the document solved alone | solved again for the first eight, not for the last five; byte for byte | as stated; the same |
| P3 a setting of the flow's solver, given or filled in | flow solves counted | solved again | as stated |
| P4 the kept flow after the later points; its warnings | its bytes at the first point; every point | the same; told at each | as stated |
| P5 a refused point, a worker killed once and twice, a callback that raises, the sweep's process killed | the rules above; P1 for the other points | as stated, and no process left | as stated |
| P6 the busbar at 0.5 mm, 10 voltages, `simcase run` | the version before | at least 3 times as fast | 67.4 and 67.8 s against 256.7 and 246.8 s: 3.6 times at the least |
| P7 the peak memory of that run | the version before | at most 10 % more | 879 and 866 MB against 891 and 897 MB |
| P8 the five examples of this page, each a single run | the version before | every array byte for byte, every summary but the times | the same |

With two workers the sweep of P6 took 54.0 s and its processes together up to 1,609 MB; with three, 49.6 s and 2,121 MB (one process: 67.6 s and 845 MB).
Each worker solves the flow once for itself, so more workers gain little here.

Checks of a swept material value and of a swept convection or radiation, fixed before they were written
([`tests/simcase/test_sweep_more_values.py`](../../../tests/simcase/test_sweep_more_values.py); measured on Linux x86-64, 2027-01-02). The bar and the strip are those above; "by hand" is the single document with that value written by hand:

| Check | Reference | Threshold | Measured |
|---|---|---|---|
| M1 the strip: k, σ, E, α, ν; the bar: k; the slab with modes: k of its core; the busbar at 1 mm: k of the copper, viscosity of the air; the heat transfer coefficient, emissivity and both ambient temperatures at a face of the strip and of the bar | the document by hand | every array byte for byte, every summary and `model.json` but the times | the same |
| M2 the bar at 1.25 mm over two values of k, σ, E, α | rise × k, rise / σ, the force on the walls / E and / α are the same at both values; the largest rise is σV²/(8k) | 1e-8; 1e-2 | 5e-15; 2.3e-3 |
| M3 the bar with its right end at h to T∞, or at ε to T_a, both swept | θ(L) = (qL²/2 + hL(T∞ − 300 K))/(k + hL) with q = σ(V/L)²; the root of kθ/L = qL/2 − εσ_SB(T⁴ − T_a⁴) | 1e-2 of the rise | 1.6e-4 at the most |
| M4 which physics is solved again: k → heat and stress; σ → all; E, α, ν → stress only; h, T∞, ε, T_a → heat and stress | solves counted | exactly these | as stated |
| M5 the flow over the busbar: k, σ and E of the copper and k of the air; viscosity and density of the air | flow solves counted; the document by hand | not solved again for the first four, solved again for the last two; byte for byte | as stated; the same |
| M6 a physics that the program would wrongly take as not reached | its view's text is compared at every point | solved again, the points as by hand | as stated |
| M7 a table, a model, a library reference, a list, a whole record, a property that no physics of the document reads, another key under `convection` | `E-CONTRACT` at `study.parameter`, in words that say why | as stated | as stated |
| M8 a swept material value with two workers | without workers | byte for byte | the same |
| M9 the sweeps that were taken before | S1 to S11, C1 to C11, P1 to P8 | their tests, unchanged | passed; one row that said that a material value is refused was changed |

Checks of `simcase run --resume`, fixed before it was written
([`tests/simcase/test_run_resume.py`](../../../tests/simcase/test_run_resume.py); measured on Linux x86-64, 2027-01-02). "In one go" is `simcase run` of the same document
in a new folder:

| Check | Reference | Threshold | Measured |
|---|---|---|---|
| R1 a run that was killed or interrupted in the middle, without workers and with two, then `--resume` | the folder in one go | every array byte for byte, every other file the same but for the times, the `reused` lists and the log of the first point after the break | the same |
| R2 the points that had ended | their files before | not one written again | as stated |
| R3 the folder of another document, of another version of simcase, of a version it does not name, one that a process is solving, one of no sweep; a document without a sweep | refused with the reason, exit code 1 (2 for the document) | no file changed | as stated |
| R4 a folder with nothing left | says so; the exit code of the run in one go | no file changed | as stated |
| R5 a folder that does not exist | the run without `--resume` | the same | the same |
| R6 `simcase run` without `--resume` | the version before | the same files when it ends by itself with no point left, the same refusals | the same; one that ended with points left has `unfinished.json` too |
| R7 a point refused for lack of memory | the folder in one go | solved again; as R1 | as stated |

## Results: `multiphysics-run-v1`

A sweep's folder has one folder of this kind per point
([above](#sweeps-one-value-several-points)).

```
<out>/
  summary.json    result "multiphysics-run-v1", format, name, diagnostics, defaults_applied,
                  solve_order, physics, couplings, loops, timing
  model.json      the document as read
  log.txt
  heat1/          the heat result, with its own identifier (summary.json, fields.npz, log.txt;
                  results.png when results.plots is true and the kind plots)
  modes1/         the modes result, with its own identifier
```

- `solve_order` is the order used, a list of groups (`[["heat1"], ["modes1"]]`).
- `physics.<name>` gives the type, the result identifier of that physics' own result and its
  folder. Each folder holds that kind's usual result files, computed with the coupled inputs;
  a single-physics result keeps its identifier. There is no `model.json` per physics: the
  view a physics was solved as is not a document the user wrote, and without its coupled
  inputs it would not give that result.
- `couplings.<name>` records `from`, `to`, `quantity`, `unit`, `transfer`, the field
  `location`, `mesh_signature` (`"match"`) and `max_abs_difference` (the largest change the
  transfer made, `{"value": 0.0, "unit": "K"}` for `same_mesh`; a nonzero value fails the run).
  `conservation_residual` is |Σ sent − Σ received| / |Σ sent| for a power quantity (W, W/m,
  W/m², W/m³: an element field integrated as value × area, a node field as its lumped P1
  integral; on a 3D component as value × volume of each tetrahedron, a node field with a
  quarter of each tetrahedron's volume at each of its nodes); it is null for any other quantity,
  temperature included.
- `loops` lists each loop that ran: `physics`, `method`, `tolerance`, `relaxation`,
  `iterations`, `converged` and `residuals` (one `{"value", "unit"}` per iteration after the
  first). It is empty for a document without cycles.
- The modes folder's `fields.npz` adds the coupled input: `temperature` (K, one value per
  triangle, the P1 mean used) and `refractive_index` (one row per study point, one value per
  triangle, n + i k under exp(−iωt) when lossy).

## Python

```python
from simcase import Document, multiphysics, run

doc = Document.load("examples/simcase/multiphysics_heated_slab.json")
doc.views["modes1"]                       # the single-physics view of one entry
result = run(doc, verbose=False)          # a multiphysics.MultiphysicsRunResult
result.solve_order                        # [['heat1'], ['modes1']]
result.results["modes1"].effective_index  # the modes result, computed with the coupled temperature
result.couplings["heat_to_optics"]        # the coupling record
result.save("heated_slab_results")
```

`run(doc)` of a sweep gives a `multiphysics_sweep.MultiphysicsSweepResult`: `points` (the entries above) and
`results[k]`, the result of point `k`, all held in memory until `save`. `multiphysics.run(doc, outdir="volts")`
saves each point as it ends and holds none, as `simcase run` does; the files are the same. Without it, points that use a mesh or a flow again share that
object, so do not change its arrays. With `outdir`, `workers=2` solves the
points in two processes; a script then does its work under `if __name__ == "__main__":`, because every process imports it.
`resume=True` goes on in the folder of a sweep that was ended: `multiphysics.run(doc, outdir="volts", resume=True)` keeps the points that are
`done` or `refused` there and solves the others, and again those refused for lack of memory. The folder is then that of a sweep in one go but for the times and the `reused` lists; the log
of a point can differ as it does with workers. Another document than the folder's `model.json` is refused and nothing there is changed.
Whether the folder is of the same version of simcase is for you to know: points of two versions can differ.
`multiphysics_sweep.swept_quantity(tree, parameter)` gives the written value and the name of its quantity when a sweep can vary
`parameter`, else None.

`multiphysics.run(doc, on_event=callback)` calls `callback` with one JSON-data dict per step,
in order, for a progress display: `physics_preparing` before the mesh of an entry is made ahead of the solves, `physics_started` and `physics_finished` (with `seconds`)
for each physics, and for an accepted loop `loop_started`, one `loop_iteration` per measured
residual (`iteration`, `residual`, `unit`) and `loop_finished` (`iterations`). A sweep adds `point` to these and puts `point_started`
(`point`, `points`, `authored`) and `point_finished` (also `status`, `seconds` and `entry`, the point's entry in
`summary.json`, which is written by then) around the events of each point. With `workers` the points' own events do not come;
`points_running` gives the `points` at work about every second, and `workers_reduced` (`asked`, `workers`, `peak_bytes`, `available_bytes`) says
that the memory holds fewer. An exception raised in the callback ends the sweep and its processes: the finished points stay in `outdir`, the
others are `cancelled`.

`multiphysics.run(doc, on_result=keep)` calls `keep(name, result)` as soon as a physics is solved, before its
`physics_finished` event, with the object that `results[name]` of the returned result holds. The members of an
accepted loop are handed over once each when the loop has converged, before `loop_finished`. A caller that ends
the run from a callback so keeps what was solved before it; Studio's stop of a 3D chain does this. An exception
raised in either callback ends the run with that exception. Without `on_result` the run, its events and its
result are the same.

## The coupling hook is internal

A kind takes part in a multiphysics document through its coupling hook
(`PhysicsKind.coupling`, a `multiphysics.CouplingHook`). The hook is internal to simcase in
this release: it is not part of the [provider protocol](providers.md), so the kinds of other
providers cannot take part in couplings yet. Their manifests may already declare input ports.

## Validation

[Five coupled problems with published answers](coupled_problems.md) are documents that you can run and change.

Pre-registered before implementation, on the geometry of the example (a 0.22 µm core of n₀
3.48 and dn/dT 1.8e-4 1/K across the whole 1.0 µm width of a 2.4 µm window of cladding n₀
1.444 and dn/dT 1.0e-5 1/K, T_ref 300 K, λ 1.55 µm, scalar formulation, PMC left and right,
PEC top and bottom). With PMC sides the mode does not depend on x, so the 2D problem is the 1D
TE slab between PEC walls. The tests are
[`tests/simcase/test_multiphysics_heat_optics.py`](../../../tests/simcase/test_multiphysics_heat_optics.py)
and [`tests/simcase/test_multiphysics_document.py`](../../../tests/simcase/test_multiphysics_document.py).

| Check | Independent reference | Threshold |
|---|---|---|
| V1 uniform ΔT = 10 K (310 K top and bottom, insulated sides) | exact PEC-bounded slab dispersion kd = atan(γ coth(γ t_s)/κ) + atan(γ coth(γ t_c)/κ): n_eff 2.851738985 → 2.853529512, shift 1.79053e-3 | h = 0.04 µm: n_eff 3e-3, shift 5e-3 relative; h = 0.02 µm: 1e-3 and 2e-3 |
| V1 consistency (scalar and vector) | not independent: a run with the raised indices written in | \|Δn_eff\| ≤ 1e-12 |
| V2a 300 K / 400 K, insulated sides | closed-form series-layer conduction (piecewise linear in y) | every node within 1e-8 K (h = 0.02 µm) |
| V2b coupled n_eff, h = 0.04, 0.02, 0.01 µm | 1D P1 FEM of the TE equation with the exact n(y), 48 000 elements: 2.86159710 | observed order in [1.8, 2.2]; the finest error within 0.5–2 × the Richardson estimate; the extrapolation within 1e-5 relative; the finest mesh within 2.5e-4 |
| V3a dn/dT = 0 with the V2a heat (scalar and vector) | the uncoupled single-physics document | bit for bit: n_eff, fields, mesh arrays, postprocessing, summary values |
| V3b 300 K on every side, no source | the uncoupled single-physics document | bit for bit, as V3a |
| V4 single physics unchanged | every shipped example before and after | validate output, fields.npz arrays, summary and metadata without timing, model.json, results.png identical |

## Not in this release

- In a [sweep](#sweeps-one-value-several-points): a geometry or mesh value, a material's table or model, a whole vector or its direction, several values at
  once, one mesh for several points, modes matched between points.
- Transfers other than `same_mesh`.
- On a 3D component: anything but the chain above, one way or with an electrical conductivity that follows the temperature, and the cooled part, heated by a current or not. Ten-node tetrahedra on a structure entry that
  takes a coupled temperature, hexahedra, a thermal conductivity that follows the temperature, transient types but `thermal.transient3d` in a [transient study](#a-current-switched-on-and-off), the bundled `joule.steady3d` as a
  member and members on different meshes are refused. Each member builds its own mesh: a chain
  of three members meshes the geometry three times. Studio's multiphysics page runs the 3D chain, one way or with the loop, edits its
  three types and shows its results ([the 3D chain in the workspace](workspace.md#the-3d-chain-electric-conduction--heat--thermal-stress));
  a chain above the size that page runs is run with `simcase run`.
- In a [transient study](#a-current-switched-on-and-off): a fluid, inertia, several pulses or a voltage that follows a table, steps chosen by the run, a sweep of its values.
- Other providers' kinds in couplings (the hook is internal).
- Conjugate heat in 2D in time: a `thermal.transient_conjugate2d` entry takes no part in a multiphysics document. In 2D, the force of the
  fluid on the part, and the heat of a current in it. In 3D, the fluid's pressure on the solid, and fluid properties that follow the temperature.
