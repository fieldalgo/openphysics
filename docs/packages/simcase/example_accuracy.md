# How close the values of the examples are

**English** | [한국어](../../locales/ko/pages/packages/simcase/example_accuracy.md)

[Documentation home](../../README.md) · [All examples by document type](overview.md)

The documents of [`examples/simcase`](../../../examples/simcase) run on meshes chosen for a short run. On 2027-01-02 they were solved again with
elements half as long (two thirds in 3D), with half the time step and, where the type offers it, with second-order elements. The values a run
prints, and its largest and smallest values, were then compared. **Most examples stay within 5 %.** This page lists the values that were found
to be further off. Either the value has no limit, or a mesh that gets it right takes more than twice the time.

The search has limits. A value that closes in only in step with the element size, such as a stress read at the middle of a triangle, moves by 4 % when
it is still 8 % off; such values were solved on a third mesh. The fields of the result files were not compared, only what the run prints and the
summary: the largest stress in the files of `transient_plate` and `harmonic_plate`, for example, rises by half at the clamped edge. Another value can
be off without standing here. Before you rely on one, solve on two meshes.

Not solved finer, because the finer model needs more memory or time than the test machine had (15 GB, 25 minutes):
`moving_conductor3d_falling_magnet`, `moving_conductor3d_rotating_sphere`, `moving_conductor3d_plate_under_coil`, `published_taylor_cylinder`,
`published_square_cylinder_shedding` and `verification_peeled_beam`. Above the size limit of their type on finer elements: `sliding_cylinder_on_block`,
`published_pressed_cylinders` and `published_roller_on_block`. The `published_*` and `verification_*` ones are compared with published values:
[heat to frames](published_problems.md), [the other documents](verification_documents.md).

## Values that grow with every refinement

At a sharp edge, a corner or the rim of a clamped face the exact value has no limit. The largest value of the summary is then that of the last element:
it says how small the elements are, not how strong the part is. Read the value of the last column instead.

| Example | Value | On the example's mesh, then finer ones | Read instead |
|---|---|---|---|
| `flow_lid_cavity` | largest pressure | 43, 81, 156 Pa | the pressure away from the lid's ends, the flow |
| `flow_channel_post`, `flow_pipe_axisymmetric`, `flow_pipe_pressure_loss` | largest pressure | 60, 75, 126; 6.3, 9.0; 10.2, 10.8 Pa | the flow rate, the force on the post, the pressure loss |
| `flow_duct_stokes3d`, `flow_duct_navier_stokes3d` (also `_gmres`) | largest pressure | 0.25, 0.42; 3.1, 4.9 Pa | `pressure_loss` between the two ends |
| `mhd_channel_brake2d`, `species_channel_stokes_reactor`, `tracing_settling_duct` | largest pressure | 0.22, 0.37; 0.086, 0.107, 0.182; 0.38, 0.73 Pa | the pressure loss; the concentrations; the paths and arrivals |
| `transient_channel_startup`, `transient_duct_startup3d`, `published_duct_startup` | largest or smallest pressure | 0.90, 1.28, 1.69; 1.2, 2.1; −0.26, −0.30 Pa | the velocity, the flow rate, the drag of the walls |
| `em_electrostatics_board_trace`, `published_microstrip` | largest field, at the corners of the trace | 5.6, 8.7, 12.0 kV/m; 0.98, 1.49, 2.00 kV/m | the charges (capacitance), the energy |
| `elastic_arm3d` | largest stress, at the held end | 51, 63 MPa | the deflection, the stress at half length |
| `circuit_board_cooling` | largest stress of the board and the processor | 12.4, 14.2, 15.9; 35.8, 41.1, 45.0 MPa | the temperatures, the warping, the stress away from the edges |
| `coupled_heated_tube` | largest stress, at the held end | 41, 49, 52 MPa | the stress away from the ends, [read by a fit](coupled_problems.md) |
| `cyclic_fan_blade_force` | largest stress, at the foot of the blade | 30, 42, 43, 52 MPa | the displacement (below), the stress along the blade |
| `bolted_plates` | largest stress; largest normal stress of a joint | 726, 819, 789 MPa; under the head −9, −27, −45 MPa | the bolt force and the forces of the joints |
| `multiphysics_cold_plate3d`, `multiphysics_cooled_busbar3d`, `multiphysics_cooled_busbar_feedback3d` | rise of the metal, which is warm right up to the inlet | 38.2, 37.1; 35.8, 34.7; 76.5, 74.6 K | with an empty channel before the plate the rise has a limit, within 3 % of the first value where it was computed |
| `hygrothermal_strip3d` | largest stress, at the edge of the interface | 42, 52 MPa | the bending |
| `random_vibration_cantilever` | largest RMS stress, at the clamped edge | 2.06, 2.27 MPa | the RMS displacement and acceleration |
| `response_spectrum_cantilever` | largest stress across the beam, at the clamped edge | yy 0.64, 0.70; xy 0.31, 0.40 MPa on four fifths of the size | the displacement, the base shear |
| `published_absorbing_channel` | largest pressure | 0.45, 0.63 Pa | the concentrations, the flow rate |
| `plasticity_load_cases` | largest equivalent plastic strain, at the clamped edge | 0.0039, 0.0045, 0.0053 | the displacement, the force |
| `two_blocks_sliding` | largest stress of the lower block, at the edge of the upper one | 9.9, 12.3, 14.7 MPa | the force (below) |
| `verification_plate_lens` | largest field, at the edges of the plates | 0.44, 0.45, 0.61 MV/m | the focus and the paths, which are compared with a published value |
| `sliding_block_on_plane` | largest contact pressure and stress, at the edge of the block | 3.0, 4.0, 5.4 and 1.6, 1.9, 2.1 MPa | the force, the pressure under the middle |
| `explicit_bar_impact`, `explicit_taylor_bar` | peaks of the velocity and of the contact force | 2.2, 2.9, 3.7 m/s; 32, 52 kN with half the output step | the averaged force, the duration, the final shape |

The flow runs with such an inlet or lid say so themselves (`I-CORNER-MAXIMA`, [why](flow2d.md#results)); `transient_channel_startup` and `published_duct_startup`, whose largest pressure stands at an open end, do not. So do the 3D runs
of linear elastic parts whose largest stress stands at such an edge (`I-STRESS-UNBOUNDED`, [why](mesh_check.md#what-a-3d-run-says-by-itself)). The other types give no note: contact, plasticity, plates and shells, electric fields. No example gives `W-HEAT-RESOLUTION` or `W-CURRENT-RESOLUTION`, the warnings about steady heat and current on coarse 3D meshes.

The first instants after a step of a voltage, a current or a temperature have no limit in the time step either: the largest voltage
and the largest loss of `transient_eddy3d_rod_step`, `transient_eddy3d_coaxial_line_sine`, `transient_eddy_busbar_pair` and
`transient_eddy_coil_over_plate` grow as the step gets smaller. Those four acknowledge the warning `W-CURRENT-STEP`. The heat or moisture
that enters in the first step of `joule_strip_warmup3d`, `moisture_compound3d` and `hygrothermal_strip3d` behaves in the same way; the
totals do not. So do the flow rates of the first steps of `porous_terzaghi_column`, `published_strip_load_consolidation`,
`published_water_table_recharge` and the `richards_*` documents.

## Values that settle, but are off on the example's mesh

| Example | Value | The example | True value, and where it comes from | Why it stays |
|---|---|---|---|---|
| `motor_bracket_modes` | first four frequencies | 464.8, 924.5, 2769, 3877 Hz | 410, 802, 2426, 3702 Hz: [ten-node tetrahedra](mechanics_connections3d.md#a-motor-on-a-bracket) | links and springs take linear tetrahedra only. The run warns |
| `plate_laminate_reserve` | lowest reserve factor | 1.757 | about 1.51: 1.631 and 1.570 on 48 and 96 cells a side, continued to size 0 | it is read at the middle of triangles beside the clamped edge, and comes closer only in step with their size |
| `shell_laminate_cylinder` | lowest reserve factor | 10.77 | about 8.9: 10.10, 9.81 and 9.59 on 1.5, 2 and 2.5 times the cells | the same |
| `shell_ply_discount_panel` | first ply; ultimate load factor | 1.644; 5.93 | below 1.32; below 4.74 (24 cells a side) | the same. The document accepts the warnings with the amount |
| `cyclic_fan_blade_force` | largest displacement | 51.1 µm | about 54 µm: 52.1, 53.0 and 54.1 µm with elements of 7, 5 and 2.8 mm | the mesh that gets within 4 % takes 2.3 times as long |
| `cyclic_fan_modes` | `coriolis_shift` of the third modes | up to 2.23 rad/s | 1.66 rad/s: half the element size | the 10 mm mesh is chosen for a short run; the frequencies themselves are within 3.1 % |
| `topology_cantilever2d` | largest displacement of the design | 0.709 mm | 0.664 mm on half the size, another design | the design is not finished after 60 updates (`W-ITERATION-LIMIT`); the compliance changes by 1.7 % |
| `joule_strip_warmup3d` | heat still stored at 60 s | 2.89 J | about 2.3 J: 2.59 and 2.49 J with a half and a third of the time step | the strip has almost cooled down. The difference is 0.2 % of the 278 J that went in |
| `multiphysics_cooled_busbar3d` | pressure drop | 0.557 Pa | 0.594 Pa on two thirds of the size | the document accepts the warning about it; the temperature rise of the copper changes by 3 % |
| `fsi_flap_startup` | shear force on the floor at the last time | 0.115 N/m | 0.125 N/m on half the size | the tip moves the same way within 5 % |
| `finite_plasticity_cavity_block` | largest equivalent plastic strain, at the cavity | 0.075 | 0.082 on two thirds of the size | a mesh that gets closer takes several times as long; the displacement is right |
| `compressible_conical_nozzle` | lowest pressure and density | 37.9 kPa; 0.92 kg/m³ | 34.6 kPa; 0.86 kg/m³ on half the size | the finer mesh takes several times as long; the highest pressure and Mach number are right |
| `richards_dam_rain` | rain taken in by the slope | 2.11 L/m | 1.99 L/m with half the time step | the run says that it does not judge its steps and mesh; the outflow changes by 0.2 % |
| `plate_mindlin_square` | largest von Mises stress | 25.1 MPa | about 27.4 MPa: 26.2 and 26.8 MPa on 2 and 4 times the cells | read at the middle of the triangles beside the clamped edge |
| `shell_scordelis_lo_roof` | largest von Mises stress | 344 kPa | about 365 kPa: 351 and 357 kPa on 1.5 and 2.5 times the cells | the same |
| `shell_cross_ply_panel` | moments of the supports | 4.02 N m | about 3.8 N m: 3.94 and 3.87 N m on 1.5 and 2.5 times the cells | the deflection is right |
| `em_electrostatics3d_spherical_capacitor` | largest field | 365 V/m | 400 V/m, closed form; 377 and 382 V/m on 2/3 and half the size | the field is constant in a tetrahedron, and the largest one stands at the inner sphere. The capacitance is right |
| `two_blocks_sliding` | contact force | 1196 N | below 1112 N: 1136 and 1112 N on 2/3 and half the size | a finer mesh takes several times as long |
| `thin_film_journal_bearing` | flow out at `right` | 0.67 cm³/s | below 0.60 cm³/s: 0.65 and 0.60 on half and a quarter of the size, still falling | the load and the pressure are right |
| `published_journal_bearing` | flow out at the ends | 2.50 cm³/s | about 2.65 cm³/s: 2.57 and 2.61 on half and a quarter of the size | the pressure, the force and the friction are right on this mesh |
| `cohesive3d_end_loaded_split` | growth of the crack along one side | 3.68 mm | 3.50 to 3.58 mm on finer meshes | it moves by whole elements |
| `buoyant_cube3d` | Nusselt number | 1.96 | about 2.1: 2.04 and 2.05 on finer meshes | the page on the type says that 6 mm is coarse; the run warns |
| `conjugate_block_duct3d` | mean rise of the block; its heat transfer coefficient | 16.1 K; 2440 W/(m² K) | above 16.9 K; below 2330: 16.6 and 16.9 K, 2370 and 2330 on 2/3 and half the size, still moving | a finer mesh takes several times as long. The document accepts the warnings about its mesh |
| `published_felix_brick` | largest voltage of the coil | 0.430 V | about 0.46 V: 0.442 and 0.448 V on 2/3 and half the size | the peak of the current, which is compared, is right; the run warns about the coil's mesh |
| `thermoviscous_resonator` | heat lost to conduction at the seventh frequency | 25 µW/m | 23 µW/m on a quarter of the size | the layers at the walls; the total loss is within 5 % |
| `contact_sphere_on_block` | force; largest contact pressure | 10 % above Hertz; 1.8 times Hertz's | [Hertz's formula](mechanics_contact3d.md) | 2.8 elements to the edge of the contact. The document accepts the warning with these amounts |
| `multiphysics_coolant_pressure3d` | lift of the cover | 0.328 µm | 0.40 µm by beam theory; 0.366 µm on two thirds of the size | linear tetrahedra, four through the cover. The document accepts the warning with the amount |
| `buoyant_double_glazing3d` | largest speed | 31.2 mm/s | 33.1 mm/s on two thirds of the size, still rising | the run warns that the layers at the walls are coarse (`W-THERMAL-LAYER`) |
| `thermoviscous_microphone_gap` | pressure and impedance at `right` | 0.24 Pa; 9.5 Pa s/m | 0.05 Pa; 2.0 Pa s/m on half the size, still falling | both are small remainders beside the values in the gap |
| `em_driven3d_matched_layer` | estimate of what the layer sends back | 0.00035 | 0.00015 on two thirds of the size | an estimate of an error; the scattering parameters themselves are right |
| `published_tesla_cell` | imaginary part of S beside the resonance | 0.040 at 1300.84 MHz | 0.094 on half the size, with \|S\| = 1 | the resonance moves a little. The document accepts `W-WAVELENGTH-MESH` |
| `explicit_sphere_indentation` | energy in the contact; lost to friction | 0.32; 0.0016 mJ | 0.27; 0.0001 mJ on two thirds of the size | at most 2 % of the 17 mJ in the run; the force changes by 5 % |
| `laminate_damage_strip` | strain energy; energy lost to damage | 0.052; 0.118 mJ | 0.093; 0.094 mJ on half the size | where the strip cracks depends on the mesh. The document accepts the warnings about it |
| `laminate_damage_open_hole` | first damage; largest force so far | 247; 580 N | 201; 453 N on half the size | the document accepts the warnings about it |

Near the surface of the body the shear parts K_II and K_III of `surface_crack_plate`, `verification_surface_crack_half_circle` and
`verification_surface_crack_semi_ellipse` also depend on the mesh. They are below 0.5 % of K_I there, which is within 5 % of the published equation.

## Examples of Studio

Nine examples of [Studio](workspace.md) are not in the folder. All nine stay within 5 %. The others are the documents above.

## Python examples

The scripts of [`examples/galerkin`](../../../examples/galerkin) either refine the mesh themselves or compare with an exact or published value, with one
exception: `substructured_frame_3d.py` shows how modes settle with the number of kept modes. Its arms are two linear elements thick, and its first elastic mode, 2462 Hz, falls to
about 1945 Hz on fine meshes. `bonded_heater_3d.py` and `elastic_interface_heater_3d.py` say that their default mesh is coarse, and take `--refined`.

## Examples changed on 2027-01-02

| Example | Value | Before | Now | True value | Time before, now |
|---|---|---|---|---|---|
| `motor_bracket_modes` | first frequency | 593.8 Hz | 464.8 Hz | 410 Hz | 0.69, 1.3 s |
| `piezoelectric_bimorph` | largest displacement | 4.54 µm | 6.87 µm | 6.9 µm: 0.5 mm ten-node tetrahedra | 0.6, 0.9 s |
| `transient_eddy_capacitor_discharge` | largest loss | 202 W | 191 W | 187 W: 0.17 mm in the plate, 0.4 mm in the coil and the air | 3.7, 2.4 s |
| `prestressed_harmonic_tension_bar` | amplitude at the two frequencies beside the resonance | 69.3 and 56.4 µm at 1300 and 1350 Hz (76.5 and 52.3 µm on 2.5 mm elements) | 22.7 and 20.1 µm at 1250 and 1400 Hz | 23.4 and 19.6 µm: 2.5 mm elements, and the same from an independent solution | 2.7, 2.7 s |
| `cohesive_double_cantilever_beam` | growth of the crack | 2.97 mm | 2.73 mm | 2.70 mm: 0.125 mm elements | 1.7, 2.9 s |
| `cantilever_frequency_response_3d.py` | static amplitude; first mode | 2.86 µm; 719.9 Hz | 3.19 µm; 681.1 Hz | 3.19 µm; 681.0 Hz: 1,296 ten-node tetrahedra | 4.8, 1.0 s |
| `cantilever_random_vibration_3d.py` | tip motion; first mode | 16.2 µm; 752 Hz | 19.4 µm; 688 Hz | 686.8 Hz: 1,296 ten-node tetrahedra | 0.6, 0.6 s |
| `structural_transient_3d.py` | first mode; largest tip motion | 764.0 Hz; 2.58 µm | 682.1 Hz; 2.98 µm | 681.0 Hz; 2.99 µm: [an independent solution](../galerkin/structural_transient3d.md#pulse-and-release-of-a-cantilever) | 2.9, 1.8 s |
