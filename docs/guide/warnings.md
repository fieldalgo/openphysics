# When a run gives a warning

**English** | [한국어](../locales/ko/pages/guide/warnings.md)

[Documentation home](../README.md)

A warning means that the run finished, but a number in it may be wrong. This page tells you what to do next. The
[index of codes](#find-your-code) lists every warning code with its remedy.

## 1. Read the three parts

Every warning has a **code**, a **place** in your document and a **sentence**. This one comes from a plate that is held at
its left side and pushed sideways at the right:

```text
warnings raised by the run:
warning W-P1-LOCKING at mesh.subdivision_count
  the stress jumps between neighbouring linear triangles are large: they are too stiff for this load. Deflections come out
  about 18 % too small, [...] Use second-order triangles in Python (galerkin, element_order=2), or a smaller element size,
  at least 8 cells through a wall that bends
```

- The code starts with `W`. Codes that start with `I` are notes, and codes that start with `E` stop the run.
- The place is the key to change, here `mesh.subdivision_count`.
- The sentence gives sizes from your own run. Where it differs from this page, follow the sentence.

The same list is in `summary.json` under `diagnostics`, and on most Studio pages above the result.

## 2. Change one thing and compare

1. Change what the sentence names, and nothing else.
2. Run again into a new folder.
3. Compare the number you care about, not only whether the warning is gone.

A missing warning does not prove that a result is right. Each check looks for one kind of error, and most have a limit
below which they stay silent. The table shows this in five runs of shipped documents:

| Warning | What was run | With the warning | After the change |
|---|---|---|---|
| `W-P1-LOCKING` | `elastic_plate.json`, held at the left side, `traction` on the right `["0 MPa", "1 MPa"]` | 20 × 4 cells: 42.7 µm deflection | 40 × 8: 49.2 µm, no warning. 160 × 32: 51.8 µm |
| `W-TIME-STEP` | `transient_thermal_boundary.json` with one step of 80 s | cooled side at 373.1 K | the shipped steps of 5 s: 370.5 K |
| `W-SKIN-DEPTH` | `eddy_current_busbar_pair.json` at 100 kHz | 0.5 mm elements: 9.42 mW/m loss | `element_size` 0.1 mm on both bars: 8.71 mW/m; 0.05 mm: 8.66 mW/m |
| `W-PEAK-UNBOUNDED` | `elastic_plate.json`, held at the left side, with `"mesh_check": true` in `results` | largest stress 1.083 MPa | twice the cells: 1.181 MPa, and it keeps growing |
| `W-CONTACT-LARGE-SLIDING` | `sliding_cylinder_on_block.json`, slid by 2 mm, with `"sliding": "small"` | contact at −0.05 mm, largest pressure 5.49 MPa | the shipped `"large"`: contact at 1.95 mm, 5.50 MPa |

In the first row the warning is gone at 40 × 8, and the deflection is still 5 % below that of 160 × 32. So compare two
meshes even without a warning. For
`W-PEAK-UNBOUNDED` no mesh helps: read the stress at a stated distance from the corner instead. The last row shows why to read
a warning even when the number looks right: the pressures agree, and the contact is 2 mm away from its place.

## 3. Accept a warning that you have judged

Sometimes the warning is right and does not matter to you. Write the code and your reason into the document. The reason
is saved with the result, so a reader can judge it too.

| Warning about | Where `accept` goes |
|---|---|
| a run: mesh, steps, solve or result | in the physics entry |
| the size of one value (`W-MAGNITUDE`) | beside that value |
| the geometry (`W-GEOMETRY-SCALE` and others at `geometry`) | in the `geometry` block or its component |

```json
"physics": {"plate": {
  "type": "mechanics.elasticity2d",
  "accept": {"W-P1-LOCKING": "only the direction of the deflection is used"}
}}
```

```json
"volumetric_heat_capacity": {"value": "4 J/(m^3 K)", "accept": {"W-MAGNITUDE": "manufactured solution"}}
```

- **It covers later runs too.** An `accept` in the physics entry covers every warning of that code from that entry. Remove it
  when you change the model.
- **A wrong place leaves the warning open.** The note `I-ACCEPT-UNUSED` then says where it belongs.
- **Scripts can stop on warnings.** `simcase run --strict` ends with exit code 3 when a run raises a warning that nobody
  accepted, and writes the results. If the document has such a warning before the solve, nothing is run.

[Diagnostics](../packages/simcase/document_format.md#diagnostics) has the full rules, also for `W-ENGINE`.

**When to accept**

- A second run, with a finer mesh or shorter steps, gave the same number for your purpose. Write that number into the reason.
- You do not use the number that the warning is about, such as a deflection when you only need the temperature.

**When not to accept**

- The number goes into a decision and you have not compared a second run.
- The answer is not one of your model: `W-FORCE-BALANCE`, `W-ENERGY-BALANCE`, `W-CONTACT-MISSED`, and `W-PIECE-DROPPED` for a part you
  need. Follow the remedy in the list below.
- You want to quote the largest stress of `W-PEAK-UNBOUNDED`. The rest of that result can be used.

## Find your code

Search this page for the code. The second column is the register's own sentence. The third says what to do first; the
sentence of your run is more exact. The last goes to the section that explains the check, with its limits.

### Input values and geometry

| Code | What it means | What to do | More |
|---|---|---|---|
| `W-MAGNITUDE` | The value is outside the quantity's plausibility band. | Check the unit and the power of ten. If the value is meant, accept it beside the value | [document_format › Value forms](../packages/simcase/document_format.md#value-forms) |
| `W-CELSIUS-AS-KELVIN` | A temperature written in K looks like a Celsius value. | Write the temperature in `degC`, or confirm that it really is that cold | [document_format › Cross-checks and the extent line](../packages/simcase/document_format.md#cross-checks-and-the-extent-line) |
| `W-GAUGE-ATMOSPHERIC` | A gauge pressure is close to atmospheric pressure. | Give the pressure above the surroundings; 101 kPa as a load is usually an absolute pressure | [mechanics2d › Material regions and named boundaries](../packages/simcase/mechanics2d.md#material-regions-and-named-boundaries) |
| `W-GEOMETRY-SCALE` | The geometry scale looks wrong. | Check `length_unit`; millimetres are often written as metres | [document_format › Cross-checks and the extent line](../packages/simcase/document_format.md#cross-checks-and-the-extent-line) |
| `W-DEPTH-RATIO` | Depth over in-plane size is outside the usual range. | Check the unit of `depth` | [document_format › Cross-checks and the extent line](../packages/simcase/document_format.md#cross-checks-and-the-extent-line) |
| `W-CAVITY-SCALE` | The cavity size and frequency do not fit. | Check `length_unit` and the target frequency | [document_format › Cross-checks and the extent line](../packages/simcase/document_format.md#cross-checks-and-the-extent-line) |
| `W-LENGTH-SCALE` | The length scale of a phase-field fracture is large against the body; check its unit. | Check the unit of `length_scale` | [document_format › Cross-checks and the extent line](../packages/simcase/document_format.md#cross-checks-and-the-extent-line) |
| `W-STRENGTH-LOW` | A ply strength is implausibly small beside the ply's modulus, as when it was typed in MPa instead of Pa. | Check whether the strength was typed in MPa where Pa was meant | [mechanics_laminate › Results](../packages/simcase/mechanics_laminate.md#results) |
| `W-DEGENERATE` | Doping at or above 1e25 m^-3, where Boltzmann statistics are not valid in silicon near 300 K. | The model does not hold at this doping. Do not use the result for that region's own properties | [semiconductor2d › Physics keys](../packages/simcase/semiconductor2d.md#physics-keys) |
| `W-PM-ROUNDING` | A geometry value moved by 1e-3 pm or more onto the pm grid. | Compare the moved value with yours; the document stores lengths on a grid of whole picometres | [geometry_reader › In a document](../packages/simcase/geometry_reader.md#in-a-document) |
| `W-SHAPE-DROPPED` | A sliver shape is dropped before meshing. | Remove the sliver from the drawing, or make it thick enough to mesh | [geometry_engine › The meshine hand-off](../packages/simcase/geometry_engine.md#the-meshine-hand-off) |
| `W-PIECE-DROPPED` | A piece under the sliver limit is left out of the mesh. | Check in the picture of the mesh that the missing piece does not matter; else change the shapes that cut it off | [geometry_engine › The meshine hand-off](../packages/simcase/geometry_engine.md#the-meshine-hand-off) |
| `W-NODE-ON-MEMBER` | A frame node lies on a member that it is not an end of: the member does not connect to it. | End the member at the node and start another there, if they are joined | [frame3d › The physics entry](../packages/simcase/frame3d.md#the-physics-entry) |
| `W-MESHER-MISSING` | A 3D component needs meshloom to be meshed, and it is not installed. | Install `meshloom` before you run the 3D document | [document_format › Cross-checks and the extent line](../packages/simcase/document_format.md#cross-checks-and-the-extent-line) |
| `W-MESH-INPUT-UNUSED` | The document gives a mesh input that has no effect: a mesh.grading that no physics reads, or an element_size on a segment or on a void that no meshed region touches. | Delete the key; to refine, use `mesh.controls` or a smaller `element_size`. This one cannot be accepted | [thermal_regions2d › Input](../packages/simcase/thermal_regions2d.md#input) |
| `W-NO-EFFECT` | An input of a reduced model changes nothing, or an output cannot change, because supports or prescribed temperatures hold every node that it acts on. | Move the input or output to a point that is free to move or change temperature | [state_space3d › Vibrating parts](../packages/simcase/state_space3d.md#vibrating-parts) |

### The mesh is too coarse

| Code | What it means | What to do | More |
|---|---|---|---|
| `W-P1-LOCKING` | Linear triangles or tetrahedra lock, in large isochoric plastic flow, in bending or in a nearly incompressible material; the result can be far too stiff. | Use `element_order` 2 where the type takes it, or smaller elements: at least 8 through a wall that bends | [plastic_locking › In documents](../packages/galerkin/plastic_locking.md#in-documents) |
| `W-MESH-CHANGE` | The result changed much between two meshes: the mesh is not shown to be right. | Run the next mesh that the message names, and compare again | [mechanics_shell › Is the mesh fine enough?](../packages/simcase/mechanics_shell.md#is-the-mesh-fine-enough) |
| `W-PEAK-UNBOUNDED` | The largest stress or heat flux is at a point where the exact value has no upper limit, and it grows with the mesh: not a number to quote. | Do not refine for this number and do not quote it. Give the corner its real rounding, or read the value at a stated distance | [mesh_check › The largest stress and heat flux](../packages/simcase/mesh_check.md#the-largest-stress-and-heat-flux) |
| `W-MESH-SLIVERS` | Tetrahedra next to cylinder sides sampled with aligned rings have a smallest dihedral angle below 15 degrees (meshloom left them): the solution near them is less accurate. | Try another `mesh.element_size`; use the default rings when nothing moves along a cylinder's axis | [em_moving_conductor3d › Keys](../packages/simcase/em_moving_conductor3d.md#keys) |
| `W-CONVECTION-CORNER` | The elements are too coarse for the convection beside a fixed temperature, and let out too much heat. | Use the element size that the message gives, at the corner it names | [thermal_regions2d › Convection beside a fixed temperature](../packages/simcase/thermal_regions2d.md#convection-beside-a-fixed-temperature) |
| `W-CONDUCTIVITY-RESOLUTION` | The temperature table of a conductivity changes too much within single elements, which take the conductivity of their mean temperature: the heat rate can be off by several percent or far more. | Use smaller elements in the region that the message names | [thermal_conductivity_table › Tables that change steeply](../packages/simcase/thermal_conductivity_table.md#tables-that-change-steeply) |
| `W-SOURCE-RESOLUTION` | The heat generated in a layer about one element thick bends the temperature by more than 1.5 % of its span within the element, which a linear element cannot hold: the temperatures are off by about as much. | Give the heated layer the element size in the message | [thermal_regions2d › Heat generated in a thin layer](../packages/simcase/thermal_regions2d.md#heat-generated-in-a-thin-layer) |
| `W-CELLS-ACROSS` | The mesh of a 3D flow blocks a passage or has too few cells or free velocity nodes across it: its flow rate or pressure drop can be far off. | Use a smaller `mesh.element_size`, at least 3 cells across the passage | [flow3d › Limits](../packages/simcase/flow3d.md#limits) |
| `W-WAVELENGTH-MESH` | The elements are too long for the wavelength of the wave or the mode: the result may be off by more than 5 %. | Use the element size or order that the message suggests, and compare | [em_driven3d › Is the mesh fine enough?](../packages/simcase/em_driven3d.md#is-the-mesh-fine-enough) |
| `W-BOUNDARY-LAYER-MESH` | The mesh does not resolve the acoustic boundary layers or the wavelength. | Use the wall element size in the message, about half the thinner layer | [acoustics_thermoviscous2d › Which wall model](../packages/simcase/acoustics_thermoviscous2d.md#which-wall-model) |
| `W-SKIN-DEPTH` | The elements at the surface of a conductor are longer than the skin depth. | Give the conductor the `element_size` in the message, at least 2 elements per skin depth | [em_eddy_current2d › Results](../packages/simcase/em_eddy_current2d.md#results) |
| `W-AXISYMMETRIC-FLUX` | An axisymmetric magnetic mesh is too coarse for the flux beside material of a large permeability: inductance, reactance and energy are too low by about the share the message gives. | Make the elements beside the iron smaller by the factor in the message | [em_magnetostatics2d › Results](../packages/simcase/em_magnetostatics2d.md#results) |
| `W-COIL-RESOLUTION` | A coil's magnetic moment on the mesh differs from the exact one by more than 2 %: the mesh does not resolve the winding's cross-section, and forces and fields scale with the moment. | Mesh the winding finer than its width | [em_induction_heating3d › Coils](../packages/simcase/em_induction_heating3d.md#coils) |
| `W-SECTOR-ODD-CELLS` | A sector of a machine, or a gap between sectors, spans an odd number of cells: a symmetric machine then has a false torque. | Double `angular_divisions` as the message says, and `radial_divisions` with it | [em_rotating_machine2d › Cell diagonals](../packages/simcase/em_rotating_machine2d.md#cell-diagonals) |
| `W-DEBYE-MESH` | A semiconductor region's largest cell spacing exceeds the extrinsic Debye length of its doping, or, after the solve, the cells across an inversion or accumulation layer exceed a quarter of the local Debye length of the solved carrier density: the potential and the currents are not resolved. | Give the region or the layer the element size in the message | [semiconductor2d › Physics keys](../packages/simcase/semiconductor2d.md#physics-keys) |
| `W-RESOLUTION` | A phase-field mesh has triangles longer than half the length scale (before the solve), or a load step leaves a damaged triangle that long; the damage band is not resolved there. | Use triangles of at most half the `length_scale` wherever a crack may run | [mechanics_phase_field_fracture2d › Mesh resolution](../packages/simcase/mechanics_phase_field_fracture2d.md#mesh-resolution) |
| `W-CRACK-GRID` | The grid of an edge crack is too coarse for the stress intensity factor at its tip; K_I and J are off, nearly always too low. | Use the grid in the message for K_I and J | [mechanics2d › Grids too coarse for the crack](../packages/simcase/mechanics2d.md#grids-too-coarse-for-the-crack) |
| `W-FRAME-SUBDIVISION` | A frame's frequency or load factor is too high because its members have too few parts. | Use the `subdivision_count` in the message | [frame3d › What a run says about its own answer](../packages/simcase/frame3d.md#what-a-run-says-about-its-own-answer) |
| `W-COARSE-COMPRESSED-MEMBER` | A beam in compression has fewer elements than the frame engine needs for a buckling or limit load within 1 %. | Use the `subdivision_count` in the message for the compressed members | [frame_large_displacement3d › The physics entry](../packages/simcase/frame_large_displacement3d.md#the-physics-entry) |
| `W-FILTER-RADIUS` | The density filter of a topology optimization reaches almost no neighbouring element. | Set `filter_radius` to at least two element sizes | [mechanics_topology3d › Keys](../packages/simcase/mechanics_topology3d.md#keys) |

### The time step or the sampling is too coarse

| Code | What it means | What to do | More |
|---|---|---|---|
| `W-TIME-STEP` | The steps of a transient are too long: the time error estimated from the change of the rate between neighbouring steps exceeds 2.5 % of the range of the result. | Use the step in the message, then compare with half of it | [thermal_transient2d › Time error of long steps](../packages/simcase/thermal_transient2d.md#time-error-of-long-steps) |
| `W-TRANSIENT-OVERSHOOT` | A transient temperature lies below every initial, prescribed and ambient temperature without a heat sink, or above them all without a heat source: the time step is too short for the elements. | The step is too short for the elements: use smaller elements, or a longer first step | [thermal_transient2d › Boundary samples and initial agreement](../packages/simcase/thermal_transient2d.md#boundary-samples-and-initial-agreement) |
| `W-STEP-UNBOUNDED` | A transient study gives no maximum time step, so its stored times are the solver's time steps. | Set `study.time.maximum_step` to the value in the message or less | [moisture3d › Keys](../packages/simcase/moisture3d.md#keys) |
| `W-FEW-TIME-STEPS` | A structural motion has fewer than 10 time steps per period: its period comes out too long and the times can miss its peaks. | Take at least 10 steps per period of the motion | [mechanics_transient3d › Limitations](../packages/simcase/mechanics_transient3d.md#limitations) |
| `W-PHASE-STEP` | Many nodes melted or froze completely within one time step. | Take smaller steps, so that the front crosses fewer nodes in each | [thermal_phase_change2d › Results](../packages/simcase/thermal_phase_change2d.md#results) |
| `W-INPUT-JUMP` | A time-dependent input jumps during the run: BDF2 is first order in time from there on; the message names the instant. | Put a study time at the jump and take small steps after it, or ramp the input | [transient_buoyant_flow › Diagnostics and errors](../packages/simcase/transient_buoyant_flow.md#diagnostics-and-errors) |
| `W-CURRENT-STEP` | A current step from rest under BDF2 started after one backward-Euler step: the voltage after the step undershoots. | Set `backward_euler_steps` to 2, or ramp the current | [em_transient_eddy3d › Saturable iron](../packages/simcase/em_transient_eddy3d.md#saturable-iron) |
| `W-CHARGE-REVERSAL` | A time step is long against the relaxation time of a material, and the solve reverses the sign of a relaxing charge there. | Keep steps below 2.4 relaxation times ε/σ of the named region, or use `backward_euler` | [em_electroquasistatic2d › Warnings](../packages/simcase/em_electroquasistatic2d.md#warnings) |
| `W-WAVEFORM-SAMPLING` | The time steps do not follow the waveform of a drive. | Take as many steps in a period as the message asks, and put steps on the corners of a table | [em_electroquasistatic2d › Warnings](../packages/simcase/em_electroquasistatic2d.md#warnings) |
| `W-PERIODIC-STATE` | The window taken as one period may not be a settled periodic state. | Run more periods and compare the last two | [em_transient_eddy2d › Core loss](../packages/simcase/em_transient_eddy2d.md#core-loss) |
| `W-ROTOR-STEP` | The rotor turns by unequal steps on the sliding circle: induced voltages and currents can be wrong. | Use equal steps of the rotor angle | [document_format › Cross-checks and the extent line](../packages/simcase/document_format.md#cross-checks-and-the-extent-line) |
| `W-CIRCUIT-IMPULSE` | A capacitor's voltage or a coil's flux jumps within one time step, so the current or voltage there follows the step and not the circuit. | Ramp the source, add the resistance that the real circuit has, or take steps below the time constant | [em_transient_eddy2d › Circuit](../packages/simcase/em_transient_eddy2d.md#circuit) |
| `W-DIODE-CHATTER` | A diode changes state in every time step, so its state follows the step and not the circuit. | Do not read the diode's state there; take shorter steps, and check the circuit around it | [em_transient_eddy2d › Circuit](../packages/simcase/em_transient_eddy2d.md#circuit) |
| `W-STEP-HALVES-DISAGREE` | A transient run's time step and the same interval in two half steps give an electrode currents of opposite sign or a factor of two apart (for an electrode whose current is set, mean solid potentials more than ln 2/(α f) apart): the step does not resolve the current; it may be too coarse, or have more than one solution. Take smaller steps throughout, or refine the steps where the current changes. | Take smaller steps throughout, or where the current changes | [electrochemistry2d › Results](../packages/simcase/electrochemistry2d.md#results) |
| `W-TRACE-LIMITED` | A particle or ray trace ended paths at one of its limits, left the range where its model holds, or took steps too coarse for its paths; the message says which. | Follow the message: a higher limit, or more `steps_per_interval`; then compare with a finer run | [tracing3d › Results](../packages/simcase/tracing3d.md#results) |

### Mechanics: the theory or the load

| Code | What it means | What to do | More |
|---|---|---|---|
| `W-SMALL-STRAIN` | A small-strain solution turns or strains so much, or is loaded so near buckling, that this theory no longer holds. | Use a large-deformation type, such as `mechanics.hyperelasticity3d` or `mechanics.frame_large_displacement3d` | [frame3d › What a run says about its own answer](../packages/simcase/frame3d.md#what-a-run-says-about-its-own-answer) |
| `W-DEFLECTION-LARGE` | A displacement exceeds the thickness, beyond the small displacements the solver assumes. | Do not use the load factors beyond a deflection of about one thickness | [mechanics_laminate › Results](../packages/simcase/mechanics_laminate.md#results) |
| `W-YIELD-EXCEEDED` | A fibre stress of an elastic frame exceeds its material's yield stress; the path past that state is not physical for that material. | Use only the states before the one that the message names | [frame_large_displacement3d › What it does and does not do](../packages/simcase/frame_large_displacement3d.md#what-it-does-and-does-not-do) |
| `W-FORCE-BALANCE` | The supports' force and the loads disagree by more than round-off: do not use the forces of this run. | Do not use the forces of this run; check whether the plate or shell is extremely thin for its width | [mechanics_shell › Results](../packages/simcase/mechanics_shell.md#results) |
| `W-MODES-INCOMPLETE` | The modes taken leave out a notable part of a modal superposition: mass, or the upper end of the excitation band. | Ask for more modes, until the missing mass or band no longer matters | [mechanics_response_spectrum3d › Keys](../packages/simcase/mechanics_response_spectrum3d.md#keys) |
| `W-FREQUENCY-ROUNDING` | Rounding may move a natural frequency of a slender body by more than 1 %. | Do not rely on the lowest frequencies of this body; compare with a beam formula | [state_space3d › Vibrating parts](../packages/simcase/state_space3d.md#vibrating-parts) |
| `W-MODEL-ERROR` | The estimated error of a reduced model is above 1 % for a pair of input and output. | Raise `frequency_limit` to keep more modes; if the number stays, compare the lowest frequency with a measured or hand-calculated one | [state_space3d › Vibrating parts](../packages/simcase/state_space3d.md#vibrating-parts) |
| `W-LARGE-STATIC-DEFORMATION` | The static deformation of a spinning body is larger than the chosen form assumes. | Set `"static_deformation": "large"`; above a strain of 0.05 the linear material law ends too | [mechanics_rotating_modes3d › Small or large static deformation](../packages/simcase/mechanics_rotating_modes3d.md#small-or-large-static-deformation) |
| `W-PRESTRESS-UNSTABLE` | The static loads of a prestress already buckle the body on the supports of the static solution; the linear static stress is not a state it can keep. | Lower the static loads, or support the body as it really is; a `mechanics.buckling3d` run gives the load where this starts | [mechanics_rotating_modes3d › A static state of its own supports](../packages/simcase/mechanics_rotating_modes3d.md#a-static-state-of-its-own-supports) |
| `W-PRESTRESS-SUPPORT-RELEASED` | The static solution of a prestress holds a component that the buckling or vibrating structure does not; its reaction is taken to stay on as a constant load. | Accept it only if something really keeps pushing with that reaction; else use the same supports in both | [mechanics_rotating_modes3d › A static state of its own supports](../packages/simcase/mechanics_rotating_modes3d.md#a-static-state-of-its-own-supports) |
| `W-FATIGUE-UNBOUNDED` | The fatigue damage is infinite somewhere: the mean stress of a counted cycle reaches the ultimate tensile strength, or the sum exceeds the largest number. | Lower the stress, or check its unit and the S-N curve; the stress is beyond what the curve covers | [fatigue_life › Results](../packages/simcase/fatigue_life.md#results) |
| `W-CRACK-FACES-OVERLAP` | The faces of a 2D crack overlap, at the tip (K_I is negative) or behind it, because contact between them is not modelled. | Do not use this K_I; the closed crack needs contact, which this type does not model | [mechanics2d › Grids too coarse for the crack](../packages/simcase/mechanics2d.md#grids-too-coarse-for-the-crack) |
| `W-LOAD-ABOVE-LIMIT` | The load path reaches a limit point below the full load (load factor < 1): the frame does not carry the load it was given. | The frame collapses before your load. Lower the load or stiffen the frame | [frame_large_displacement3d › Results](../packages/simcase/frame_large_displacement3d.md#results) |
| `W-BIFURCATION-BELOW-LOAD` | The load path passes a bifurcation below the full load (0 < load factor < 1): the perfect frame carries the load only on its unbuckled branch, unstable past it; an imperfect frame buckles there. | Add a small imperfection, such as a sideways load of 1e-3 of the load, and follow that path | [frame_large_displacement3d › What it does and does not do](../packages/simcase/frame_large_displacement3d.md#what-it-does-and-does-not-do) |
| `W-PATH-JUMP` | A load-controlled step may have jumped to another branch of the path, past a limit point; follow the path by arc length. | Run again with `"control": "arc_length"` | [frame_large_displacement3d › Results](../packages/simcase/frame_large_displacement3d.md#results) |
| `W-CRITICAL-POINT-PASSED` | Under load control the critical-point indicators changed between two load factors: a limit point or a bifurcation lies between them that load control neither places nor classifies. | Follow the path with `"control": "arc_length"`, which places the point | [frame_large_displacement3d › Results](../packages/simcase/frame_large_displacement3d.md#results) |
| `W-CRITICAL-POINT-UNPLACED` | A critical point on an arc-length path could not be placed to the engine's tolerance; its bracket is reported, and an arc-length step may have crossed to another branch. | Use the bracket in the summary, and run again with a smaller arc length | [frame_large_displacement3d › Results](../packages/simcase/frame_large_displacement3d.md#results) |
| `W-PATH-BRANCH-UNSURE` | An arc-length step at the minimum arc length failed the branch-continuity test: no state lies near the middle of its chord, so the step may have changed branch. | Run again with smaller `path.arc_length.minimum` and `maximum`, and compare with load control below the first limit point | [frame_large_displacement3d › Results](../packages/simcase/frame_large_displacement3d.md#results) |
| `W-PATH-END-UNSTABLE` | The final state is unstable: a real structure held by this load would not stay there; the path may also have changed branch. Where its negative-eigenvalue count was not determined, the warning says that the final state's stability was not determined. | Do not treat the last state as one that holds; read the path below the first limit point | [frame_large_displacement3d › What it does and does not do](../packages/simcase/frame_large_displacement3d.md#what-it-does-and-does-not-do) |
| `W-FRAME-ENGINE` | Another warning of the large-displacement frame engine; its text is in the message, word for word. | Read the text of the message; it is the engine's own | [frame_large_displacement3d › Results](../packages/simcase/frame_large_displacement3d.md#results) |

### Contact and explicit dynamics

| Code | What it means | What to do | More |
|---|---|---|---|
| `W-CONTACT-MISSED` | The surfaces of a contact pair overlap between the slave nodes with no or too little force, or never face each other. | Give both contact boundaries a smaller element size, and check that the surfaces face each other | [mechanics_contact3d › Run](../packages/simcase/mechanics_contact3d.md#run) |
| `W-CONTACT-COARSE` | A contact patch of fewer than three slave nodes across, or a force that the flat facets of a hollow surface may have made. | Give both contact boundaries a smaller element size, at least 3 nodes across the patch | [mechanics_contact3d › Run](../packages/simcase/mechanics_contact3d.md#run) |
| `W-CONTACT-RESOLUTION` | A curved contact patch with fewer than 20 formed nodes at its largest force, from the engine: far stiffer than the continuum; refine the faces where they touch. | Refine the faces where they touch, until at least 20 nodes carry the force | [mechanics_explicit3d › After the run](../packages/simcase/mechanics_explicit3d.md#after-the-run) |
| `W-CONTACT-SPHERE-SIZE` | A rigid sphere whose radius is below twice the median edge of its contact faces: it can sit between face nodes, and its force on so coarse a face is far too large. | Give that boundary the element size in the message | [mechanics_explicit3d › After the run](../packages/simcase/mechanics_explicit3d.md#after-the-run) |
| `W-CONTACT-FACING` | A contact boundary none of whose faces turns toward its rigid surface within 60 degrees at the start: only its edge can touch, and the rest of the body passes through the surface unseen. | Name the face that meets the surface | [mechanics_explicit3d › After the run](../packages/simcase/mechanics_explicit3d.md#after-the-run) |
| `W-CONTACT-OUTSIDE-FACE` | Nodes of the body outside the named contact boundary passed behind its rigid surface during the run: the body went through the surface there, which the contact boundary's gap does not show. | Name the faces that reach the surface, or add a contact entry for them | [mechanics_explicit3d › After the run](../packages/simcase/mechanics_explicit3d.md#after-the-run) |
| `W-CONTACT-STEP` | A contact setting the step does not resolve: a penalty factor far above its default, or a rigid surface moving farther in one step than the shortest edge of its contact faces. | Lower `contact_penalty_factor` towards its default, or move the rigid surface more slowly | [mechanics_explicit3d › After the run](../packages/simcase/mechanics_explicit3d.md#after-the-run) |
| `W-CONTACT-LARGE-SLIDING` | A small-sliding 2D contact whose slave node moved tangentially by more than its master edge: the surfaces are paired once, in the reference configuration; use sliding: large. | Set `"sliding": "large"` | [mechanics_contact2d › Sliding and friction](../packages/simcase/mechanics_contact2d.md#sliding-and-friction) |
| `W-CONTACT-NO-PAIRED` | A 2D contact pair with no slave node paired with its master at any step: the master never faces or overlaps the slave, so the pair carries no force. | Check which boundary is the master and that the two meet; the pair carries no force | [mechanics_contact2d › Run and the load path](../packages/simcase/mechanics_contact2d.md#run-and-the-load-path) |
| `W-CONTACT-CIRCLE-SIDES` | A curved 2D contact slave drawn with straight facets longer than a quarter of the contact width: the pressure follows the facets; give the circle more sides (circle_segment_count). | Raise `circle_segment_count` in `mesh.controls` | [mechanics_contact2d › Sliding and friction](../packages/simcase/mechanics_contact2d.md#sliding-and-friction) |
| `W-PENETRATION` | A penalty contact penetrated by more than the stated fraction of the contact faces' size. | Double `contact_penalty_factor` and compare | [mechanics_explicit3d › After the run](../packages/simcase/mechanics_explicit3d.md#after-the-run) |
| `W-EXPLICIT-ENERGY-BALANCE` | An explicit run's energy balance error exceeds 1e-3 of its energy scale. | Lower the step; with contact, set `contact_step_limit` to 0.35 or 0.25 | [mechanics_explicit3d › After the run](../packages/simcase/mechanics_explicit3d.md#after-the-run) |
| `W-EXPLICIT-PLASTIC-SHOCK` | A plastic explicit run with a velocity step above the Hugoniot elastic limit's particle velocity: without artificial viscosity the ringing behind the shock is locked into the plastic strain. | Ramp the velocity instead of a jump; do not read the plastic strain behind the shock | [mechanics_explicit3d › After the run](../packages/simcase/mechanics_explicit3d.md#after-the-run) |
| `W-EXPLICIT-COST` | An explicit run whose estimated work is large (above 1e9 element-steps; for flow.compressible2d above 2e8 cell-steps or 2e5 steps). | Expect a long run. Shorten the end time or use larger elements if you can | [mechanics_explicit3d › The cost, before the run](../packages/simcase/mechanics_explicit3d.md#the-cost-before-the-run) |

### Laminates and electrostatic actuation

| Code | What it means | What to do | More |
|---|---|---|---|
| `W-ULTIMATE-LOAD-MESH` | The ultimate load of a laminate's damage path depends on the mesh; repeat it on a finer mesh. | Repeat with a smaller `element_size` and twice the teeth | [mechanics_laminate › Results](../packages/simcase/mechanics_laminate.md#results) |
| `W-TOOTH-COUNT` | Few teeth make the largest force of a laminate too low; run two counts and extrapolate. | Run two counts of 20 teeth or more and extrapolate | [mechanics_laminate_damage2d › Results](../packages/simcase/mechanics_laminate_damage2d.md#results) |
| `W-STRENGTH-LOWERED` | Triangles too large for the fracture energies have lower strengths, so damage starts too early there. | Use smaller triangles, until no strength is lowered | [mechanics_laminate_damage2d › Results](../packages/simcase/mechanics_laminate_damage2d.md#results) |
| `W-CRACK-MESH-LINES` | Plies cracked along their fibres on a mesh whose lines do not follow them; such cracks can cost too much energy. | Use a mesh whose lines follow the fibres of the cracked plies | [mechanics_laminate_damage2d › Results](../packages/simcase/mechanics_laminate_damage2d.md#results) |
| `W-CRACKS-SIDE-BY-SIDE` | A ply's damage is wider than one crack: dense cracking, or a crack that cannot follow the mesh lines and costs too much energy. | Treat the force as possibly too high, the more so the larger the named share of the energy | [mechanics_laminate_damage2d › Results](../packages/simcase/mechanics_laminate_damage2d.md#results) |
| `W-ULTIMATE-NOT-REACHED` | The path ended before the force had passed its largest value, so no largest force is given. | Follow the path further, until the force has fallen | [mechanics_laminate_damage2d › Results](../packages/simcase/mechanics_laminate_damage2d.md#results) |
| `W-WINDOW-ENERGY` | With a load factor window triangles lose stiffness together, so the dissipated energy may count many cracks. | Do not use `dissipated_energy` of this run; set `load_factor_window` to 0 to get it | [mechanics_laminate_damage2d › Results](../packages/simcase/mechanics_laminate_damage2d.md#results) |
| `W-LAMINATE-DAMAGE-EXPERIMENTAL` | The calculation of a laminate's largest force is experimental; the message gives its measured error against tests. | Use the result only with the error against tests that the message gives | [mechanics_laminate_damage2d › Results](../packages/simcase/mechanics_laminate_damage2d.md#results) |
| `W-LAMINATE-ENGINE` | The laminate failure engine warned about this run; its text is in the message. | Read the text of the message; it is the engine's own | [mechanics_laminate_damage2d › Results](../packages/simcase/mechanics_laminate_damage2d.md#results) |
| `W-ACTUATION-EARLY-INSTABILITY` | An actuated solid loses its stability before the voltage has its maximum; the maximum is not a safe limit. | Use the stability limit, not the voltage maximum | [em_electrostatic_actuation2d › Read the limit first](../packages/simcase/em_electrostatic_actuation2d.md#read-the-limit-first) |
| `W-ACTUATION-CORNERS` | The surface of a soft actuated solid has corners, where the field is singular; the limit may not converge with the mesh. | The limit may be too high: halve the element size and compare | [em_electrostatic_actuation2d › How exact the limit is](../packages/simcase/em_electrostatic_actuation2d.md#how-exact-the-limit-is) |
| `W-ACTUATION-ABOVE-LIMIT` | A requested voltage has no stable state on the curve; no displacement is given. | Ask for a lower voltage; if the curve ended too early, raise `maximum_travel` | [em_electrostatic_actuation2d › Read the limit first](../packages/simcase/em_electrostatic_actuation2d.md#read-the-limit-first) |
| `W-ACTUATION-NEAR-LIMIT` | A requested voltage is so near the limit that small errors of it are strongly amplified in the displacement. | Keep a margin to the limit; do not trust the displacement to more digits than the message allows | [em_electrostatic_actuation2d › How exact the limit is](../packages/simcase/em_electrostatic_actuation2d.md#how-exact-the-limit-is) |
| `W-ACTUATION-MESH-MODES` | Natural frequencies of an actuated solid at a voltage would be, or are, motions of single elements of the mesh. | Do not use the named mode; refine the surface of the solid | [em_electrostatic_actuation2d › Natural frequencies](../packages/simcase/em_electrostatic_actuation2d.md#natural-frequencies) |
| `W-ACTUATION-UNJUDGED-MOTION` | An actuated solid is called stable although a motion has lost its stiffness that the mesh resolves too poorly to judge; the limit may be too high. | Give each overhang at least two elements, shorten long elements beside the solid, and compare the limit | [em_electrostatic_actuation2d › Read the limit first](../packages/simcase/em_electrostatic_actuation2d.md#read-the-limit-first) |

### Flow

| Code | What it means | What to do | More |
|---|---|---|---|
| `W-PRESCRIBED-FLOW` | The solved flow rate through a boundary is off that of its prescribed velocity. | Write the walls before the inlet, and refine the mesh near the walls | [flow2d › Shared corners: the order of prescribed_velocity decides](../packages/simcase/flow2d.md#shared-corners-the-order-of-prescribed_velocity-decides) |
| `W-LAMINAR-LIMIT` | The Reynolds number of a pipe or channel is above the laminar range, so the laminar solution may not be the real pressure loss. | Real flow is usually turbulent here; use a turbulence model or data for the pressure loss | [flow2d › Reynolds number of a pipe or channel](../packages/simcase/flow2d.md#reynolds-number-of-a-pipe-or-channel) |
| `W-PRESSURE-UNCERTAIN` | The computed pressure of a flow, or a force from it, is uncertain by rounding, as with a very thin channel or viscosities far apart. | Use the pressure only to the size in the message; thicken the thin part, or bring the viscosities closer | [flow3d › Results](../packages/simcase/flow3d.md#results) |
| `W-ITERATIVE-VISCOSITY-CONTRAST` | The regions' viscosities differ so much that the iterative flow solver's velocity error was measured above 1e-4 of the direct solve's. | Set the `solver` to `"direct"` | [flow3d › Warnings](../packages/simcase/flow3d.md#warnings) |
| `W-ITERATIVE-STRETCHED-CELLS` | The mesh has cells stretched beyond what the iterative flow solver is validated for; it may stop without converging. | Set the `solver` to `"direct"`, or use cells of more equal sides | [flow3d › Warnings](../packages/simcase/flow3d.md#warnings) |
| `W-DIRECT-SOLVE-COST` | The direct solve of this size is estimated to take long or need much memory; an iterative solver may finish it. | Use an iterative `solver`, or a coarser mesh, if memory or time runs out | [flow3d › Warnings](../packages/simcase/flow3d.md#warnings) |
| `W-THIN-FILM` | A thin-film solve is outside a limit of its model or its mesh; the message names which. | Compare the number that the message names with its limit, in `validity` of the summary | [document_format › Cross-checks and the extent line](../packages/simcase/document_format.md#cross-checks-and-the-extent-line) |
| `W-FSI-INTERFACE-POWER` | The work the fluid and the solid exchange across the interface parts: the coupled energy may not be conserved. | Compare with a tighter `relative_tolerance`, another time step and `spectral_radius` 0.8 before you use the result | [fsi2d › The interface-power check](../packages/simcase/fsi2d.md#the-interface-power-check) |
| `W-LOW-MACH` | The flow is at low Mach number (below 0.2), where the pressure error of this scheme, which has no low-Mach correction, grows as the Mach number falls. | Use an incompressible flow type for such slow flow | [compressible_flow2d › Misuse of the in- and outflow conditions](../packages/simcase/compressible_flow2d.md#misuse-of-the-in--and-outflow-conditions) |
| `W-SHORT-END-TIME` | A steady run's end time is shorter than one transit of the domain at the inflow speed: the last state may not be steady. | Raise `end_time` to several transits of the domain | [compressible_flow2d › Misuse of the in- and outflow conditions](../packages/simcase/compressible_flow2d.md#misuse-of-the-in--and-outflow-conditions) |
| `W-WEAK-SHOCK-LIMITER` | The default (Venkatakrishnan) limiter with a weak shock in the initial or boundary data (a pressure ratio below 1.3 between two initial regions, or across the normal shock an inflow drives into the gas next to it): weak shocks over- and undershoot with it. | Set the `limiter` to `"barth_jespersen"` | [compressible_flow2d › Misuse of the in- and outflow conditions](../packages/simcase/compressible_flow2d.md#misuse-of-the-in--and-outflow-conditions) |
| `W-INFLOW-SUBSONIC-EDGES` | A supersonic inflow state enters some edges of its boundary at a normal speed below the sound speed: every variable is fixed where a subsonic inlet takes fewer. | Use `subsonic_inflow` on that boundary | [compressible_flow2d › Misuse of the in- and outflow conditions](../packages/simcase/compressible_flow2d.md#misuse-of-the-in--and-outflow-conditions) |
| `W-EXTRAPOLATED-INFLOW` | Gas enters through a supersonic outflow (an extrapolated boundary), which is not exact on triangles. | Use `subsonic_outflow` there, or give the inflow state | [compressible_flow2d › Misuse of the in- and outflow conditions](../packages/simcase/compressible_flow2d.md#misuse-of-the-in--and-outflow-conditions) |
| `W-OUTFLOW-PRESSURE-IGNORED` | A subsonic outflow is left supersonically and its pressure is not above the normal-shock pressure, so the pressure has no effect there; or, with the carbuncle remedy on, it is within about 1.03 times that pressure, where the shock is held at the exit. | Use `supersonic_outflow` for a supersonic exit, or a pressure above the value in the message | [compressible_flow2d › Misuse of the in- and outflow conditions](../packages/simcase/compressible_flow2d.md#misuse-of-the-in--and-outflow-conditions) |
| `W-OUTFLOW-BACKFLOW` | Gas enters through a subsonic outflow. | Move the outflow farther away, so that gas only leaves there | [compressible_flow2d › Misuse of the in- and outflow conditions](../packages/simcase/compressible_flow2d.md#misuse-of-the-in--and-outflow-conditions) |
| `W-OUTFLOW-SHOCK-HELD` | A shock driven by a subsonic outflow's pressure may be held at the exit by the mesh. | Do not read the shock's place; move the exit away or change the pressure | [compressible_flow2d › Misuse of the in- and outflow conditions](../packages/simcase/compressible_flow2d.md#misuse-of-the-in--and-outflow-conditions) |
| `W-INFLOW-CLIPPED` | A subsonic inflow's speed was clipped at zero at some edge-stages: the gas inside pushed outward. | Check the total pressure of the inflow against the pressure inside | [compressible_flow2d › Misuse of the in- and outflow conditions](../packages/simcase/compressible_flow2d.md#misuse-of-the-in--and-outflow-conditions) |
| `W-MHD-HARTMANN-LAYER` | The mesh has less than one cell across a Hartmann layer of a liquid metal; the message gives a mesh.controls entry that resolves it. | Add the `mesh.controls` entry that the message gives | [mhd2d › Diagnostics](../packages/simcase/mhd2d.md#diagnostics) |
| `W-MHD-SIDE-LAYER` | The mesh has fewer than two cells across a side layer of a liquid metal; the message gives a mesh.controls entry that resolves it. | Add the `mesh.controls` entry that the message gives | [mhd2d › Diagnostics](../packages/simcase/mhd2d.md#diagnostics) |
| `W-MHD-TURBULENT` | Laminar flow in the duct is not certain at this Reynolds number, or at this ratio of the Reynolds number to the Hartmann number. | Do not take the laminar pressure loss as certain at this Reynolds number | [mhd2d › Diagnostics](../packages/simcase/mhd2d.md#diagnostics) |
| `W-MHD-WALL` | A thin wall that joins electrodes conducts so well that rounding spoils its current; make the wall and the electrodes one floating conductor. | Make the wall and its electrodes one floating conductor | [mhd2d › Diagnostics](../packages/simcase/mhd2d.md#diagnostics) |
| `W-MHD-ENGINE` | Another warning of the solver for liquid metals in a magnetic field. | Read the text of the message; it is the engine's own | [mhd2d › Diagnostics](../packages/simcase/mhd2d.md#diagnostics) |
| `W-RICHARDS-PONDING` | An infiltration raises the pressure head above zero on an upward-facing surface: the soil cannot take the water there and would pond, but ponding is not modelled and the flux is still forced in, so the head there is not physical. | Do not read the head there as a water depth. Lower the rate, or hold a head on that surface | [richards2d › Diagnostics](../packages/simcase/richards2d.md#diagnostics) |
| `W-RICHARDS-HEAD-NOT-LEVEL` | One pressure head is held along a side that is not level: water standing against it would hold a head that varies with height, so the condition is not a pool or a water table. | Split the side into level parts, or give a head that fits the condition you mean | [richards2d › Diagnostics](../packages/simcase/richards2d.md#diagnostics) |
| `W-RICHARDS-RESOLUTION` | The infiltrated or evaporated amount, the runoff of an atmospheric name, or the pressure head of a steady run, changes by more than 5 % on the same document with the mesh refined once and the time steps halved; the run on this mesh may be off by about 2 to 3 times that change. | Refine the mesh at the front or the drying surface, and take smaller steps | [richards2d › Diagnostics](../packages/simcase/richards2d.md#diagnostics) |
| `W-RICHARDS-EVAPORATION-RESOLUTION` | An atmospheric boundary dried to its critical head on surface elements too thick for it: the evaporated amount is estimated to be more than 10 % too high. | Use thinner elements at the drying surface, or set `resolution_check` | [richards2d › Diagnostics](../packages/simcase/richards2d.md#diagnostics) |
| `W-RICHARDS-RUNOFF-NOT-JUDGED` | An atmospheric boundary ran off and the runoff is not judged without resolution_check: on a mesh coarse at the surface the runoff comes out too low, by tens of percent with surface elements of 0.05 m or more on the measured columns, and the water balance does not reveal it. | Set `resolution_check`, or refine the surface before you use the runoff | [richards2d › Diagnostics](../packages/simcase/richards2d.md#diagnostics) |
| `W-RICHARDS-STEP-PEAK` | A time table peaks inside a study step well above what the step takes (a rate's mean over the step, or a level or head read at the step's end), so the peak is not seen; put study times at the table's times there. | Put study times at the times of the table | [richards2d › Diagnostics](../packages/simcase/richards2d.md#diagnostics) |
| `W-RICHARDS-SIGN-CHANGE` | Rain minus evaporation of an atmospheric boundary changes sign inside a study step, and the step takes only their net mean. | Put study times where rain and evaporation change over | [richards2d › Diagnostics](../packages/simcase/richards2d.md#diagnostics) |

### Heat, buoyancy and radiation

| Code | What it means | What to do | More |
|---|---|---|---|
| `W-CELL-PECLET-UNSTABILIZED` | A cell Peclet number above 1 without stabilization: the solution may oscillate. | Set `"stabilization": "supg"`, or use smaller elements | [species_transport2d › Limits](../packages/simcase/species_transport2d.md#limits) |
| `W-CELL-PECLET-P1-SUPG` | A cell Peclet number above 1 with P1 and SUPG: accuracy is lost where the temperature has curvature. | Use `element_order` 2 or smaller elements | [conjugate_heat › Results](../packages/simcase/conjugate_heat.md#results) |
| `W-TEMPERATURE-OUTSIDE-DATA` | The solved temperature leaves the range of the prescribed and ambient temperatures although no source allows it: the mesh does not resolve a layer. | Use smaller elements where the temperature changes fast | [buoyant_flow › Diagnostics and errors](../packages/simcase/buoyant_flow.md#diagnostics-and-errors) |
| `W-ENERGY-BALANCE` | The heat entering and leaving disagree by more than 1e-2 of the largest term: solve again on a finer mesh and compare. | Solve again with a smaller `element_size` and compare the temperatures | [buoyant_flow › Diagnostics and errors](../packages/simcase/buoyant_flow.md#diagnostics-and-errors) |
| `W-HEAT-DEFECT` | At some step the heat crossing the boundary and stored misses more than 1e-3 of the largest heat term (the divergence heat defect and Newton's residual); the message names the step. | Use a smaller `element_size` and compare the heat rates | [transient_buoyant_flow › Diagnostics and errors](../packages/simcase/transient_buoyant_flow.md#diagnostics-and-errors) |
| `W-NEWTON-RESIDUAL` | At some step the free temperature rows leave a residual above 1e-3 of the largest heat term: the step stopped far from its solution. | Take smaller time steps, and do not use the named step | [transient_buoyant_flow › Diagnostics and errors](../packages/simcase/transient_buoyant_flow.md#diagnostics-and-errors) |
| `W-NON-BOUSSINESQ` | beta times the largest \|T - T_ref\| in the fluid exceeds 0.1: the density changes too much for the Boussinesq model. | Use smaller temperature differences, or treat density changes with a low-Mach solve in Python | [transient_buoyant_flow › Diagnostics and errors](../packages/simcase/transient_buoyant_flow.md#diagnostics-and-errors) |
| `W-TURBULENCE-LIKELY` | A fluid region's Rayleigh estimate exceeds 1e8: the steady laminar model may not hold there. | Do not take the steady laminar heat rate as the real one | [transient_buoyant_flow › Diagnostics and errors](../packages/simcase/transient_buoyant_flow.md#diagnostics-and-errors) |
| `W-REST-ABOVE-ONSET` | A fluid region heated from below is at rest although its Rayleigh estimate is above onset (1708): Newton found the usually unstable rest state. | The fluid would really move; the message names the Python route to that state | [buoyant_flow › Diagnostics and errors](../packages/simcase/buoyant_flow.md#diagnostics-and-errors) |
| `W-ROUNDING-RESOLUTION` | The differences of a field are below the rounding of that field at its absolute level (temperatures in buoyant flow: the velocity can be wrong by at least about eps T0 / dT, with or without convection, measured on a side-heated air square, more with a wall heat flux or a volume source; potentials in electrochemistry: resolved to about eps \|phi\| / dphi). | Do not use the velocity or current; the differences you gave are too small for the numbers' precision | [transient_buoyant_flow › Diagnostics and errors](../packages/simcase/transient_buoyant_flow.md#diagnostics-and-errors) |
| `W-BACKFLOW-TEMPERATURE` | Fluid enters through a boundary without a prescribed temperature. | Give the boundary a `prescribed_temperature`, or move it away | [buoyant_flow › Diagnostics and errors](../packages/simcase/buoyant_flow.md#diagnostics-and-errors) |
| `W-BUOYANT-ENGINE` | Another warning of the buoyant flow engine; its text is in the message. | Read the text of the message; it is the engine's own | [buoyant_flow › Diagnostics and errors](../packages/simcase/buoyant_flow.md#diagnostics-and-errors) |
| `W-RADIATION-THIN` | The P1 approximation is used in an optically thin medium. | Set `"method": "discrete-ordinates"` | [participating_radiation2d › Refusals and warnings](../packages/simcase/participating_radiation2d.md#refusals-and-warnings) |
| `W-RADIATION-LAYER` | The cells are coarse for the boundary layers of the radiation in a medium. | Use finer cells at the walls and corners | [participating_radiation2d › Refusals and warnings](../packages/simcase/participating_radiation2d.md#refusals-and-warnings) |
| `W-RADIATION-NEGATIVE` | A solved incident radiation or emissive power is negative. | Refine the mesh; do not use the negative values | [participating_radiation2d › Refusals and warnings](../packages/simcase/participating_radiation2d.md#refusals-and-warnings) |
| `W-RADIATION-ENGINE` | Another warning of the radiation solver. | Read the text of the message; it is the engine's own | [participating_radiation2d › Refusals and warnings](../packages/simcase/participating_radiation2d.md#refusals-and-warnings) |
| `W-ENCLOSURE-BALANCE` | A closed or almost closed radiating enclosure loses heat to, or takes heat from, its ambient temperature that is large beside what its surfaces exchange: a real small opening, or view factors of a coarse mesh. | Check for a real opening; if there is none, use a finer mesh for the view factors | [thermal_enclosure_radiation › Results](../packages/simcase/thermal_enclosure_radiation.md#results) |

### Species and electrochemistry

| Code | What it means | What to do | More |
|---|---|---|---|
| `W-NEGATIVE-CONCENTRATION` | A solved species concentration falls below zero somewhere (P1 transport without upwinding can undershoot); refine the mesh where the potential or concentration changes fast. In a transient run whose step falls clearly below zero (below -1e-3 times the largest initial concentration) the time step may have several solutions: take smaller steps. | Refine where the potential or concentration changes fast; in time, take smaller steps | [species_transport2d › Results](../packages/simcase/species_transport2d.md#results) |
| `W-CONCENTRATION-OVERSHOOT` | A solved concentration lies outside the range of the values given for the species. | Use a smaller `element_size` where the concentration changes fast | [species_transport2d › Results](../packages/simcase/species_transport2d.md#results) |
| `W-CONCENTRATION-JUMP` | Two boundaries at different concentrations meet without a gap, so the diffusive flux there depends on the mesh. | Leave a gap between the two boundaries, or use only the sum of their fluxes | [species_transport2d › Results](../packages/simcase/species_transport2d.md#results) |
| `W-PRESCRIBED-INFLOW` | The species carried in through a boundary is off that of its prescribed concentration. | Use a smaller `element_size`, or give both inlets one concentration at the shared corner | [species_transport2d › Results](../packages/simcase/species_transport2d.md#results) |
| `W-INFLOW-NO-INLET` | The velocity enters a boundary where a species has no inlet value. | Give the boundary a `prescribed_concentration` or a `mass_transfer` | [species_transport2d › Results](../packages/simcase/species_transport2d.md#results) |

### Fields, waves and sound

| Code | What it means | What to do | More |
|---|---|---|---|
| `W-POTENTIAL-JUMP` | Two boundaries at different potentials meet without a gap, so the charge or current there depends on the mesh. | Leave a gap between the conductors, or make them one | [em_electroquasistatic2d › Warnings](../packages/simcase/em_electroquasistatic2d.md#warnings) |
| `W-QUASISTATIC` | At this frequency and size the magnetic induction or the wave propagation that the model leaves out matters. | Use an eddy-current or a full-wave type, or a lower frequency | [em_electroquasistatic2d › Warnings](../packages/simcase/em_electroquasistatic2d.md#warnings) |
| `W-PORT-NEAR` | A port is too near a discontinuity: higher modes reach it, and the scattering parameters may be off however fine the mesh is. | Lengthen the empty guide or line at the port by the amount in the message | [em_driven3d › Is a port far enough from the dielectric?](../packages/simcase/em_driven3d.md#is-a-port-far-enough-from-the-dielectric) |
| `W-STATIC-MODES` | The wavelength is at a cutoff of the box, so static solutions can appear among the modes. | Change the size of the box a little, so that the wavelength is off its cutoff | [document_format › Cross-checks and the extent line](../packages/simcase/document_format.md#cross-checks-and-the-extent-line) |
| `W-MOVING-PECLET` | A moving conductor runs with an element magnetic Peclet number above 1 (accept_peclet): the Galerkin solution may oscillate or be wrong in some quantities. | Use smaller elements along the motion until the number is below 1 | [em_moving_conductor3d › Rules for μr ≠ 1 and for rotating bodies](../packages/simcase/em_moving_conductor3d.md#rules-for-μr--1-and-for-rotating-bodies) |
| `W-MOVING-RESOLUTION` | The motion is not resolved on this mesh (element Peclet number above 0.25 or fewer than 4 cells across the motional skin layer): the drag may be too high (measured +10.8 % at Peclet 0.38 and +21.5 % at 0.70). | Refine the mesh along the motion before you use the drag | [em_moving_conductor3d › Limitations](../packages/simcase/em_moving_conductor3d.md#limitations) |
| `W-MOVING-SKIN-CELLS` | A moving conductor's estimated skin layer has fewer than two cells. | Put at least two cells across the skin layer | [em_moving_conductor3d › Rules for μr ≠ 1 and for rotating bodies](../packages/simcase/em_moving_conductor3d.md#rules-for-μr--1-and-for-rotating-bodies) |
| `W-MOVING-FLUX-WALL-EXIT` | A moving conductor leaves the domain through a flux wall: a thin layer forms there; leave those faces natural. | Leave the faces where the body leaves the domain natural | [em_moving_conductor3d › Rules for μr ≠ 1 and for rotating bodies](../packages/simcase/em_moving_conductor3d.md#rules-for-μr--1-and-for-rotating-bodies) |
| `W-MOVING-WALL-IMAGE` | A moving permeable body is close to the flux walls: their image may change its magnetisation. | Move the flux walls farther from the body | [em_moving_conductor3d › Rules for μr ≠ 1 and for rotating bodies](../packages/simcase/em_moving_conductor3d.md#rules-for-μr--1-and-for-rotating-bodies) |
| `W-MOVING-LORENTZ-ONLY` | A moving body has relative permeability other than 1: its force and torque are the Lorentz part J x B only, without the force on the magnetisation. | Do not use the force of a permeable body as its total force | [em_moving_conductor3d › Rules for μr ≠ 1 and for rotating bodies](../packages/simcase/em_moving_conductor3d.md#rules-for-μr--1-and-for-rotating-bodies) |
| `W-MOVING-COINCIDENT-FACES` | Boundary faces lie on other boundary faces without sharing their nodes: the solve sees a gap with n x H = 0 there; merge the nodes if the bodies touch. | Merge the nodes if the bodies touch | [em_moving_conductor3d › Rules for μr ≠ 1 and for rotating bodies](../packages/simcase/em_moving_conductor3d.md#rules-for-μr--1-and-for-rotating-bodies) |
| `W-MOVING-AXIAL-FIELD` | The part of the applied field along the axis of a rotating body gives a loss that comes from the mesh: more than 5 % of the rest. | Leave the part along the axis out of `applied_flux_density` | [em_moving_conductor3d › Limitations](../packages/simcase/em_moving_conductor3d.md#limitations) |
| `W-MOVING-BODIES` | A motion entry's region is several separate bodies, all moved with one motion; name a layer or give each body its own region. | Name one layer, or give each body its own region | [em_moving_conductor3d › Keys](../packages/simcase/em_moving_conductor3d.md#keys) |
| `W-MOVING-ENGINE` | The moving-conductor engine warned in words this kind has no code for; the engine's text is kept. | Read the text of the message; it is the engine's own | [em_moving_conductor3d › Rules for μr ≠ 1 and for rotating bodies](../packages/simcase/em_moving_conductor3d.md#rules-for-μr--1-and-for-rotating-bodies) |
| `W-BOUNDARY-LAYER-RANGE` | A wall is close to the limits of the acoustic boundary-layer wall condition. | Resolve the layers with the mesh instead of the `boundary_layer` wall model | [acoustics_thermoviscous2d › Which wall model](../packages/simcase/acoustics_thermoviscous2d.md#which-wall-model) |
| `W-TRANSMISSION-END` | A sound transmission loss is not the usual one: its end reflects, or more power leaves there than arrives. | Give the far end the impedance ρc of the gas, and leave no other source there | [acoustics_thermoviscous2d › Results](../packages/simcase/acoustics_thermoviscous2d.md#results) |

### Any solver

| Code | What it means | What to do | More |
|---|---|---|---|
| `W-ENGINE` | A solver or a library under it gave a warning that has no code of its own; the message is the warning. | Read the text of the message. To accept it, name the warning's class or part of its text | [document_format › Diagnostics](../packages/simcase/document_format.md#diagnostics) |

### Reserved codes

These codes are registered, but no document run gives them yet. Do not read their absence as a passed check.

`W-TIME-SCALE`, `W-WIEDEMANN-FRANZ`, `W-SOUND-SPEED`, `W-DATUM-FAR`, `W-LIBRARY-RATIO`, `W-ANISOTROPY-MISSING`, `W-STRAIN-LARGE`, `W-TEMPERATURE-RANGE`, `W-EFFECTIVE-INDEX-RANGE`, `W-LOW-MACH-HEAT-BALANCE`, `W-LOW-MACH-GAS-DENSITY`.
