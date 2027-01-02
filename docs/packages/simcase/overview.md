# simcase — the model document and its headless runner

**English** | [한국어](../../locales/ko/pages/packages/simcase/overview.md)

[Suite documentation](https://github.com/fieldalgo/openphysics/blob/main/docs/README.md)

`simcase` defines a JSON model document and the engine that runs it. A document
holds geometry, materials, physics, mesh settings and the study; one command runs
it through meshine (mesh), physmat (materials) and galerkin (FEM) and writes
results. The browser UI that edits the document is
[an optional subpackage](#the-browser-ui) of the same install; the engine never
depends on it.

```bash
# From the repository root; installs the local runtime packages together.
python -m pip install -e packages/meshine -e packages/physmat -e packages/galerkin -e packages/simcase
python -m simcase example soi_strip -o model.json
python -m simcase validate model.json
python -m simcase run model.json                          # -> model_results/
python -m simcase geometry model.json                     # the region complex of a version 1 geometry block
python -m simcase derive model_results requests.json      # derived values of a saved result
python -m simcase evidence model_results                  # how far the result can be trusted (../../results/evidence.md)
python -m simcase state-space model_results --format fmu   # a saved state-space model as npz, mat or fmu
python -m simcase material cell_results                   # a 3D cell as a material (homogenization.md)
python -m simcase optimize spec.json                      # a design optimization (optimization.md)
python -m simcase uncertainty spec.json -o uq             # uncertainty and sensitivity (uncertainty.md)
```

The package and CLI are named `simcase`. The JSON version field is `"openphysics": "0.3"`; it is
not an import or distribution name. Format `"0.3"` (values with units, registry
quantity names, a `length_unit` per geometry component, coded diagnostics) is read for heat
(`thermal.steady2d` and `thermal.transient2d`: rectangles, material regions, version 1 blocks and
the axisymmetric forms) and for electric conduction and Joule heating (`electric.steady2d`,
`joule.steady2d` and `joule.temperature2d`: rectangles and material regions)
and for mechanics (`mechanics.elasticity2d` and `mechanics.thermoelastic2d`: rectangles and
material regions) and for waveguide modes (`em.modes2d`: flat shapes and version 1 blocks, scalar,
vector, PML, bends, tracked and subspace sweeps) and for rectangular cavities (`em.cavity3d`: the
vacuum PEC box, box materials and conducting walls). No kind reads format 0.2 any more: a 0.2
document is refused by name (`E-FORMAT`) with what to write instead: [document format 0.3](document_format.md). The separate
`openphysics` distribution is the complete product from 0.0.2: it installs the
OpenPhysics packages with Studio and provides the `openphysics` command. Version 0.0.1 of every name
was an empty name reservation. See the
[repository setup](https://github.com/fieldalgo/openphysics/blob/main/README.md)
for the full development install. The editable paths above require a monorepo
checkout; an individual sdist does not contain sibling packages or the repository
root. When installing downloaded artifacts, pass their paths to pip together with
local artifacts for the sibling dependencies.

`model_results/` contains `summary.json` (SI values with their units: the vacuum wavelength and
effective index per study point, group index, mesh statistics, timings, diagnostics),
`fields.npz` (node coordinates in metres and the mode fields), `results.png` (mesh, mode, sweep),
`log.txt`, and the document as written (`model.json`).

## Supported documents

The runner accepts one physics entry per document. `python -m simcase example <name>`
prints a supplied example, `-o model.json` writes it to a file as UTF-8 (`>` in Windows PowerShell 5.1 writes
UTF-16, which is refused), and `python -m simcase example --list` lists them. An example marked † needs `meshloom`, the 3D mesher that `pip install "openphysics[cad]"`
adds ([which shapes need it](../../capabilities.md#3d-shapes-that-need-meshloom)).

Examples with several physics are [multiphysics documents](multiphysics_document.md). Most of them need nothing more; the five [coupled problems with published answers](coupled_problems.md) do:
`coupled_necked_conductor` †, `coupled_current_heated_rod` †, `coupled_heated_tube` †, `coupled_pressure_tube` †, `coupled_water_cooled_conductor` †.

| Physics type | What it solves | Examples | Contract |
|---|---|---|---|
| `em.modes2d` | 2D waveguide modes with passive absorption, scalar or full vector; single points and wavelength sweeps with mode tracking | `soi_strip`, `slab_te_check`, `fiber`, `hadley_rib`, `hadley_rib_vector`, `vector_slab`, `vector_fiber`, `vector_slab_sweep`, `vector_fiber_subspace_sweep`, `geometry_v1_imprint_rib`, `geometry_v1_soi_strip`, `pml_bent_slab`, `pml_leaky_slab` | This page; [subspace tracking](vector_subspace_tracking.md) |
| `em.cavity3d` | Rectangular-box eigenmodes: vacuum PEC, or lossy box materials and conducting walls with complex frequencies and Q; SI JSON/NPZ output | `cavity_box`, `cavity_lossy_slab`, `gallery_box_cavity` | [Cavity document](cavity3d.md) |
| `em.driven3d` | Driven 3D guide with rectangular TE10 ports on a `3d` component meshed by `mesh.element_size`: the port scattering matrix (exp(−iωt)), element order 1 or 2 | `em_driven3d_dielectric_slab` †, `em_driven3d_inductive_window` †, `em_driven3d_matched_layer` † | [Driven guide document](em_driven3d.md) |
| `em.eddy_current_axisymmetric` | Impedance matrix Z = R − iωL of stranded coils over conducting bodies of revolution on an `axisymmetric` component, at one or several frequencies (exp(−iωt)) | `coil_cylinder_impedance` | [Axisymmetric EM documents](em_axisymmetric.md) |
| `em.tm0_axisymmetric` | TM0 scattering parameters of coaxial and radial ports on an `axisymmetric` component, perfect conductors as voids, an optional open sphere (exp(−iωt)) | `tm0_coax_slab`, `published_tesla_cell` | [Axisymmetric EM documents](em_axisymmetric.md) |
| `em.electrostatics2d` | Electrostatics on the material regions of a `2d` or `axisymmetric` component: conductors at prescribed potentials (key order decides shared corners) in linear dielectrics; the charge on each conductor and the stored energy; P1 | `em_electrostatics_two_layer_capacitor`, `em_electrostatics_coax_axisymmetric`, `published_microstrip`, `em_electrostatics_board_trace` | [2D electrostatics documents](em_electrostatics2d.md) |
| `em.magnetostatics2d` | Linear magnetostatics on the material regions of a `2d` (A_z) or `axisymmetric` (A_phi) component: conductors with total currents, prescribed potentials (flux walls; key order decides shared corners); the energy and each conductor's flux linkage; P1 | `em_magnetostatics_busbar_pair`, `em_magnetostatics_solenoid_axisymmetric`, `published_flat_bars` | [2D magnetostatics documents](em_magnetostatics2d.md) |
| `em.transient_eddy2d` | Linear eddy currents in the time domain from rest on the material regions of a `2d` (A_z, solid conductors driven by current or field) or `axisymmetric` (A_phi, stranded coils driven by current or voltage) component: constant, sine or table drives or a lumped circuit, flux walls, BDF2 or backward Euler; potentials, B, J, currents, drives, loss and energy per instant; P1; in Studio | `transient_eddy_busbar_pair`, `transient_eddy_capacitor_discharge`, `transient_eddy_coil_over_plate`, `published_slot_conductor` | [2D transient eddy currents](em_transient_eddy2d.md) |
| `em.eddy_current2d` | Time-harmonic eddy currents in long conductors of a `2d` component at one or more frequencies: peak currents with phases, flux walls or a return conductor, a uniform applied field; fields, loss and energy per metre and the impedance matrix; P1 or P2; in Studio | `eddy_current_busbar_pair`, `eddy_current_core_loss`, `verification_slot_conductor` | [2D eddy currents at a frequency](em_eddy_current2d.md) |
| `em.induction_heating_axisymmetric` | Steady induction heating of an `axisymmetric` component, one way at constant properties: stranded coils with peak currents or a uniform axial field, flux walls; prescribed temperatures, inward heat flux, convection; loss per region, temperature, heat balance over the full revolution; P1; in Studio | `induction_rod_axisymmetric`, `verification_graphite_crucible` | [Induction heating of a body of revolution](em_induction_heating_axisymmetric.md) |
| `em.rotating_machine2d` | A 2D machine with a turning rotor over an axial length: a machine geometry block (a rotor disk and a stator annulus of layers split by angle into sectors, meeting on a sliding circle), linear iron and magnets, windings driven by current or voltage or joined to a lumped circuit, solid conductors, the rotor speed on the pitch grid; torque (Arkkio), flux linkages, voltages, loss and energy per instant; P1 | `machine_slotless_4pole` | [2D rotating machines](em_rotating_machine2d.md) |
| `em.rotating_machine_static2d` | The same machine swept magnetostatically over rotor angles with constant winding currents: cogging torque, flux linkages, energy and co-energy per angle; P1 | `machine_cogging_12s8p` | [2D rotating machines](em_rotating_machine2d.md) |
| `electrochemistry.secondary2d` | The primary or secondary current distribution on the material regions of a `2d` component: an Ohmic electrolyte, Butler–Volmer or linear electrodes and porous electrodes; current per electrode, charge balance, maximum overpotential; P1 | `electrochemistry_secondary_cell` | [2D electrochemistry](electrochemistry2d.md) |
| `electrochemistry.tertiary2d` | The tertiary distribution: dilute species by Nernst–Planck (electroneutrality) or in a supporting electrolyte, steady or transient, with porous electrodes and separators; species balances; P1 | `electrochemistry_binary_layer`, `electrochemistry_porous_transient` | [2D electrochemistry](electrochemistry2d.md) |
| `em.electrostatics3d` | Electrostatics on a `3d` component: conductors at prescribed potentials (exterior faces; key order decides shared nodes) in linear dielectrics; the charge on each conductor, the stored energy and an optional Maxwell capacitance matrix; P1 | `em_electrostatics3d_layered_plate`, `em_electrostatics3d_spherical_capacitor` † | [3D electrostatics documents](em_electrostatics3d.md) |
| `em.electrostatic_actuation2d` | An elastic electrode pulled to a grounded one in one `2d` component: the voltage it survives, whether pull-in or surface ripples end it, and per voltage the displacement, the electric force and the charge; P2 | `em_actuated_beam`, `em_rippling_layer` | [Electrostatic actuation documents](em_electrostatic_actuation2d.md) |
| `em.transient_electroquasistatic2d` | Conduction and polarization together on the material regions of a `2d` or `axisymmetric` component after voltages are applied: the charge where materials meet, the charge each conductor delivers, conduction currents, loss and energy at every instant; P1 | `em_charging_two_layer_insulation` | [2D electroquasistatics documents](em_electroquasistatic2d.md) |
| `em.electroquasistatic2d` | The same at one or more frequencies: currents, loss, the impedance between two conductors with parallel R and C and tan δ, the admittance matrix; no magnetic induction; P1 | `em_lossy_bead_axisymmetric` | [2D electroquasistatics documents](em_electroquasistatic2d.md) |
| `em.transient_electroquasistatic3d` | `em.transient_electroquasistatic2d` on a `3d` component, conductors as in `em.electrostatics3d`: interface charge, delivered charge, conduction currents, loss and energy at every instant; P1, at most 75,000 nodes | `em_charging_layered_plate3d` | [3D electroquasistatics documents](em_electroquasistatic3d.md) |
| `em.electroquasistatic3d` | The same at one or more frequencies: currents, loss, impedance, conductance and capacitance of several conductors; P1, at most 75,000 nodes | `em_electrode_pair3d` † | [3D electroquasistatics documents](em_electroquasistatic3d.md) |
| `em.charged_particles3d` | Charged particles through one `3d` component: an electrostatic field solved from prescribed potentials in the same document, or a uniform one, and a uniform magnetic field; walls stop, reflect or release; paths, arrival counts, times and speeds per boundary; opened and run in Studio, not edited | `tracing_electron_gap`, `tracing_proton_cyclotron`, `verification_plate_lens` † | [3D particle and ray tracing](tracing3d.md) |
| `flow.particles3d` | Small spheres with drag through one `3d` component: a Stokes or Navier–Stokes flow solved in the same document, or a uniform one, with gravity, buoyancy and a uniform electric force; walls stop, reflect or release; paths, arrival counts, times and speeds per boundary; opened and run in Studio, not edited | `tracing_settling_duct`, `verification_settling_spheres` | [3D particle and ray tracing](tracing3d.md) |
| `em.rays3d` | Light rays of geometrical optics through one `3d` component of regions with a constant real refractive index: refraction, total reflection, mirrors; facet or smoothed surface normals; ray paths, end points and optical path length per boundary; opened and run in Studio, not edited | `tracing_glass_ball_rays` †, `verification_ball_lens` † | [3D particle and ray tracing](tracing3d.md) |
| `flow.stokes2d` | Steady creeping (Stokes) flow on the material regions of a `2d` or `axisymmetric` component: prescribed velocities (key order decides shared corners), tractions, a body force; Taylor–Hood P2–P1 | `flow_channel_post`, `flow_pipe_axisymmetric` | [2D flow documents](flow2d.md) |
| `flow.navier_stokes2d` | Steady Navier–Stokes flow on the same documents with `mass_density`: Picard then Newton from the Stokes flow | `flow_lid_cavity`, `flow_pipe_pressure_loss` | [2D flow documents](flow2d.md) |
| `mechanics.plasticity3d` | Small-strain plasticity of one `3d` component along a path of load factors (loading, unloading, reversal), one path for all loads or one for each: J2 (von Mises) with linear hardening, Chaboche or Drucker–Prager, supports, prescribed displacements, traction, gauge pressure and a body force; P1 or ten-node tetrahedra | `plasticity_bar_cycle`, `plasticity_chaboche_cycle`, `plasticity_soil_triaxial`, `plasticity_load_cases` | [3D J2 plasticity documents](mechanics_plasticity3d.md) |
| `mechanics.hyperelasticity3d` | Static large deformation of one `3d` component of compressible Neo-Hookean, Mooney–Rivlin or Ogden material under dead loads, in load steps: supports, prescribed displacements, nominal traction and a body force; P1 or ten-node tetrahedra | `hyperelastic_block_stretch` | [3D hyperelastic documents](mechanics_hyperelasticity3d.md) |
| `mechanics.contact3d` | Frictionless or Coulomb frictional (along a load path) small-strain contact between the separate bodies of one `3d` component, or of a body and a rigid plane or sphere moved by a translation, with small or large sliding: supports, prescribed displacements, traction, gauge pressure and a body force; mortar, active set or semismooth Newton; P1 | `contact_sphere_on_block`, `sliding_block_on_plane`, `two_blocks_sliding` † | [3D contact documents](mechanics_contact3d.md) |
| `mechanics.finite_strain_plasticity3d` | Finite-strain J2 (von Mises) plasticity of one `3d` component along a path of load factors (F = Fe Fp, logarithmic elastic strain): yield stress and linear isotropic hardening per material, supports, prescribed displacements, dead nominal traction and a body force; ten-node tetrahedra with the mean dilatation by default, curved spherical cavities | `finite_plasticity_bar_stretch`, `finite_plasticity_cavity_block` † | [3D finite-strain plasticity documents](mechanics_finite_plasticity3d.md) |
| `semiconductor.steady2d` | Steady 2D drift–diffusion of one `2d` component (Poisson with electron and hole continuity, Boltzmann statistics, constant mobility per region, SRH and Auger): rect regions of semiconductor and insulator materials (ni, mobilities in cm^2/(V s) or m^2/(V s)), doping per region in 1/cm^3 or 1/m^3 or an erf junction profile, ohmic and gate contacts on sides or side segments, voltage lists for an I–V sweep; meshed by a tensor grid (the engine's box method needs a Delaunay mesh) | `semiconductor_pn_diode`, `semiconductor_mos_capacitor`, `published_silicon_diode` | [2D semiconductor documents](semiconductor2d.md) |
| `mechanics.contact2d` | Frictionless or Coulomb frictional contact of planar elastic bodies (plane stress or strain) on one `2d` component, between separate bodies or against a rigid line or cylinder, with small or large sliding along a load path (load factors and rigid translations): prescribed displacements, traction and a body force; mortar, active set; P1 | `contact_cylinder_on_block`, `sliding_cylinder_on_block`, `published_pressed_cylinders`, `published_roller_on_block` | [2D contact documents](mechanics_contact2d.md) |
| `mechanics.explicit_dynamics3d` | Explicit finite-strain dynamics of one `3d` component (central difference, lumped mass, P1 tetrahedra; Neo-Hookean, Mooney–Rivlin, Ogden or J2 plasticity with linear, Voce or table hardening): E, ν and ρ per material, initial velocity and displacement by region, supports, prescribed displacement and velocity with constant, sine or table drives, tractions and body force scaled by a drive, mass-proportional damping, rigid planes and spheres with friction that can move; the stable step, step count and cost are estimated before the run, and the energy balance and penetration are checked after it | `explicit_bar_impact`, `explicit_sphere_indentation`, `explicit_taylor_bar` †, `published_taylor_cylinder` † | [3D explicit dynamics documents](mechanics_explicit3d.md) |
| `mechanics.phase_field_fracture2d` | Quasi-static phase-field brittle fracture of one `2d` component along a path of load factors: AT1 or AT2, a tension–compression split, the length scale and the toughness with no default, prescribed displacements and traction, straight initial cracks; damage, displacement, reactions per boundary and energies at every step | `phase_field_edge_crack` | [Phase-field fracture documents](mechanics_phase_field_fracture2d.md) |
| `mechanics.laminate_damage2d` | Experimental: a flat laminate with any outline and holes, pulled in its plane by one side until it breaks; a fracture energy per failure mode, cooling, symmetry; force along the path, first damage, damage per ply | `laminate_damage_strip`, `laminate_damage_open_hole` | [Laminate damage](mechanics_laminate_damage2d.md) |
| `mechanics.phase_field_fracture3d` | Quasi-static phase-field brittle fracture of one `3d` component along a path of load factors: AT1 or AT2, a tension–compression split, the length scale and the toughness with no default, supports, prescribed displacements and traction, planar polygon initial cracks; the saved size and the run cost are estimated before the solve; damage, displacement, reactions per boundary and energies at every step | `phase_field_edge_crack3d` | [3D phase-field fracture documents](mechanics_phase_field_fracture3d.md) |
| `flow.stokes3d` | Steady creeping (Stokes) flow in one `3d` component: prescribed velocities (key order decides shared edges), tractions, a body force; Taylor–Hood P2–P1 tetrahedra, direct solve | `flow_duct_stokes3d` | [3D flow documents](flow3d.md) |
| `flow.navier_stokes3d` | Steady Navier–Stokes flow on the same documents with `mass_density`: Picard then Newton from the Stokes flow | `flow_duct_navier_stokes3d`, `flow_duct_navier_stokes3d_gmres` | [3D flow documents](flow3d.md) |
| `thermal.conjugate2d` | Steady conjugate heat on 2D material regions: the flow of the fluid regions (Stokes or Navier–Stokes, in the same document), then the temperature of fluid and solids, one way; constant properties, laminar, no buoyancy | `conjugate_chip_channel`, `published_conjugate_channel` | [Conjugate heat documents](conjugate_heat.md) |
| `thermal.transient_conjugate2d` | 2D conjugate heat in time: the flow of the fluid regions once, steady, then the temperature of fluid and solids from an initial temperature at the given times; constant properties, laminar, no buoyancy | `transient_conjugate_channel` | [Transient conjugate heat](transient_conjugate_heat.md) |
| `thermal.conjugate3d` | The same in one `3d` component (Taylor–Hood flow, P1 or P2 temperature, direct solves) | `conjugate_block_duct3d` †, `published_conjugate_square_duct` † | [Conjugate heat documents](conjugate_heat.md) |
| `thermal.buoyant2d` | Steady laminar natural convection (Boussinesq) on 2D material regions: the flow of the fluid regions and the temperature of fluid and solids solved together, with gravity continuation; separate fluid parts (double glazing) each keep their own pressure level | `buoyant_cavity`, `buoyant_double_glazing`, `published_thick_wall_cavity` | [Buoyant flow documents](buoyant_flow.md) |
| `thermal.buoyant3d` | The same in one `3d` component (the route of `thermal.conjugate3d`), heat rates in W; the solver chosen by size (sparse LU up to the engine's 68,981 unknowns, GMRES with PyAMG above it up to 154,457) | `buoyant_cube3d`, `buoyant_double_glazing3d` | [Natural convection in 3D documents](buoyant_flow3d.md) |
| `thermal.transient_buoyant2d` | Laminar natural convection (Boussinesq) in time on 2D material regions: the start-up from rest with uniform BDF2 steps, temperature and source tables per study time, fields at chosen instants, series and probes at every step | `transient_buoyant_cavity`, `transient_buoyant_glazing_warmup` | [Transient buoyant flow documents](transient_buoyant_flow.md) |
| `thermal.low_mach_buoyant2d` | Steady laminar natural convection of an ideal gas with large temperature differences in closed 2D regions: density P/(R T), the pressure a sealed gas reaches, solids conduct | `low_mach_hot_wall_gap` | [Gas with large temperature differences](low_mach_buoyant_flow.md) |
| `thermal.state_space3d` | A small state-space model of heat conduction in a `3d` component, with named inputs and outputs: a NumPy archive, a MATLAB file or an FMU instead of a field | `state_space_chip_plate` | [State-space models from documents](state_space3d.md) |
| `mechanics.state_space3d` | A small state-space model of the vibrations of a `3d` component, with rigid interfaces, named inputs and outputs and the frequency you need | `state_space_arm` | [State-space models from documents](state_space3d.md) |
| `flow.transient_navier_stokes2d` | Transient Navier–Stokes flow on the documents of `flow.navier_stokes2d` (planar): a transient study, an initial velocity, boundary values as time tables; BDF2 with Newton steps; per-boundary flow rate and wall force histories | `transient_channel_startup`, `published_square_cylinder_shedding` | [Transient flow documents](transient_flow.md) |
| `flow.transient_navier_stokes3d` | The same in a `3d` component, on the documents of `flow.navier_stokes3d` | `transient_duct_startup3d`, `published_duct_startup` | [Transient flow documents](transient_flow.md) |
| `fsi.steady2d` | Steady fluid–structure interaction of one `2d` component: the solid regions named, a St. Venant–Kirchhoff solid in plane strain and Navier–Stokes on a moving fluid mesh, prescribed velocities and displacements, displacement probes, fluid forces, coupling counts | `fsi_flap_steady` | [Fluid–structure documents](fsi2d.md) |
| `fsi.transient2d` | The same documents in time: started at rest, prescribed velocities as time tables, the solid's density and body force, energy and interface-power histories, the interface-power check | `fsi_flap_startup` | [Fluid–structure documents](fsi2d.md) |
| `flow.richards2d` | 2D variably saturated flow in soils (Richards equation), steady or transient, per metre of depth: van Genuchten–Mualem and Gardner soils per region, gravity_direction, prescribed heads, inward fluxes and rain (mm/h along gravity), free drainage and seepage faces, a switching atmospheric boundary (rain and evaporation with ponding and evaporation limits) and water levels, an initial head or water table, dissolved solutes (a `solute` block); the water balance per step, infiltration and front warnings; not in Studio | `richards_rain_ditch`, `richards_dam_rain`, `richards_column_salt`, `published_water_table_recharge` | [Variably saturated flow](richards2d.md) |
| `flow.compressible2d` | Compressible inviscid flow (Euler) of one ideal gas on 2D material regions: cell averages per triangle, every boundary in one of supersonic or subsonic inflow and outflow, slip wall or periodic; misused in- and outflow conditions refused or warned by name; marched to an end time or transient; the predicted cost before the first step (headless) | `compressible_wedge_oblique_shock`, `compressible_cone_taylor_maccoll`, `compressible_conical_nozzle` | [Compressible flow](compressible_flow2d.md) |
| `flow.mhd_duct2d` | Fully developed flow of a liquid metal along a duct whose section is one `2d` component, in a uniform magnetic field: pressure gradient or flow rate, thin, solid or perfectly conducting walls, symmetry sides; Hartmann number, powers, cells across the layers | `mhd_duct_lithium_hunt`, `mhd_duct_thick_walls` | [Liquid-metal documents](mhd2d.md) |
| `flow.mhd2d` | Steady plane flow of a liquid metal, with or without inertia, in a uniform magnetic field in the plane or normal to it: electrodes, thin conducting walls, spanwise electric field | `mhd_channel_brake2d`, `mhd_pump2d` | [Liquid-metal documents](mhd2d.md) |
| `flow.mhd3d` | Steady 3D flow of a liquid metal through a box-shaped duct, in a uniform field or through the end of a magnet, with or without inertia: pressure drop with its developed and its 3D part, thin conducting walls, electrodes, half and quarter models; makes its own grid from the Hartmann number | `mhd_magnet_exit3d`, `mhd_magnet_entry3d` | [3D liquid-metal duct](mhd3d.md) |
| `thermal.mhd_duct2d` | Temperature of a liquid metal along a duct in a uniform magnetic field: far from the inlet, from the inlet on, or with buoyancy in a vertical duct; wall heat fluxes, walls of one or of given temperature, sources and the flow's own heat; Nusselt numbers, developed length, critical heating | `mhd_duct_heat_side_wall`, `mhd_duct_heat_entry`, `mhd_duct_heat_upward` | [Heat in liquid-metal ducts](mhd_duct_heat2d.md) |
| `mechanics.elastohydrodynamic_contact` | The oil film of a ball, roller or gear contact: two bodies by their radii, load, surface speeds and an oil from its data sheet at a temperature; film, pressure, smallest film over roughness; with heat, the friction and temperatures of a line contact | `ehl_ball_on_race`, `ehl_roller_on_flat`, `ehl_sliding_rollers` | [Lubricated contact documents](elastohydrodynamic_contact.md) |
| `electric.steady2d` | Steady conduction: a homogeneous rectangle, or material regions of a geometry block | `electric_rectangle` | [JSON/CLI](electric_joule.md) |
| `joule.steady2d` | Constant-property steady Joule heating: a homogeneous rectangle, or material regions | `joule_rectangle` | [JSON/CLI](electric_joule.md) |
| `joule.temperature2d` | Temperature-dependent steady Joule heating | `joule_temperature` | [JSON/CLI](electric_joule.md) |
| `joule.temperature2d` with regions | Temperature-dependent steady Joule heating with named material regions (a constant or `linear_resistivity` electrical conductivity per material) | `joule_temperature_regions` | [Region documents](electric_joule.md#material-regions-temperature-dependent-joule-heating) |
| `electric.steady3d` | Steady DC conduction on one `3d` component, the conduction of `joule.steady3d` without its heat solve: one constant σ per material, fixed potentials; terminal currents, resistance and Joule power density | `electric_strip3d` | [3D electric conduction](electric_steady3d.md) |
| `joule.steady3d` | Steady DC conduction, then steady heat from J·E on the same mesh of one `3d` component: one-way coupling, one constant σ per material, fixed potentials and temperatures, inward flux and convection | `joule_strip3d`, `published_current_heated_wire` † | [3D Joule heating](joule_steady3d.md) |
| `joule.transient3d` | The same in time (backward Euler), heated while the voltage is on, with a conductivity that may depend on the temperature | `joule_strip_warmup3d` | [Transient 3D Joule heating](joule_transient3d.md) |
| `thermoelectric.steady3d` | DC conduction and heat conduction solved together on one `3d` component, with the Seebeck, Peltier and Thomson effects: σ, k and S as constants or temperature tables, fixed potentials, terminal currents, one external resistor and contact resistance between regions | `thermoelectric_contact_cooling`, `thermoelectric_couple_cooler` †, `thermoelectric_generator_leg`, `verification_thermoelectric_generator` † | [Thermoelectric devices](thermoelectric3d.md) |
| `thermoelectric.transient3d` | The same in time (backward Euler), with stepped currents (pulsed cooling) | `thermoelectric_pulse_cooling`, `verification_peltier_pulse` | [Thermoelectric devices](thermoelectric3d.md) |
| `em.induction_heating3d` | Steady induction heating of one `3d` component: stranded solenoid coils drive 3D eddy currents (lowest-order Nédélec), whose time-averaged loss heats the same mesh, one way; constant σ, μr and k per material, fixed temperatures, inward flux and convection | `induction_rod_in_solenoid` † | [3D induction heating](em_induction_heating3d.md) |
| `em.magnetostatics3d` | 3D magnetostatics of one `3d` component (lowest-order Nédélec): stranded solenoid coils and solid conductors between flux-wall terminals at DC currents; linear μr, Frohlich or tabulated B-H curves (one port) or linear permanent magnets; B, H, energy, flux linkage and the inductance matrix | `magnetostatics_iron_rod_in_solenoid` † | [3D magnetostatics and eddy currents](em_magnetic3d.md) |
| `em.eddy_current3d` | Time-harmonic 3D eddy currents of one `3d` component at one frequency: the same coils and conductors at real current amplitudes, constant σ and μr per material; σE, B, the loss density and the port impedance R − iωL | `eddy_current_coaxial_line` † | [3D magnetostatics and eddy currents](em_magnetic3d.md) |
| `em.transient_eddy3d` | 3D eddy currents in the time domain from rest on one `3d` component: the same coils and conductors, each driven by a current or a voltage (coils through a resistance) with constant, sine or table drives, or joined to a lumped circuit; BDF2 or backward Euler; B, σE, port currents and voltages, loss and energy per instant; not in Studio | `published_felix_brick` †, `transient_eddy3d_coaxial_line_sine` †, `transient_eddy3d_rod_step` †, `transient_eddy3d_saturable_rod_inrush` † | [3D transient eddy currents](em_transient_eddy3d.md) |
| `em.moving_conductor3d` | steady motion of conductors through a static field on one `3d` component: translations and rotations of conducting regions under DC coils or a uniform applied field, J = σ(E + v × B); the Lorentz force, torque and loss per moving body, B, J, the velocity and the element Péclet number; the engine's Péclet, flux-wall, skin-layer and wall-image diagnostics in the result; not in Studio | `moving_conductor3d_plate_under_coil`, `moving_conductor3d_rotating_sphere` †, `moving_conductor3d_falling_magnet` † | [3D steady moving conductors](em_moving_conductor3d.md) |
| `mechanics.elasticity2d` | Static linear elasticity of a homogeneous rectangle: plane stress or strain, side displacement components, Cartesian side tractions, constant body force | `elastic_plate` | [JSON/CLI](mechanics2d.md) |
| `mechanics.thermoelastic2d` | Steady heat with side-constant boundary data, then thermal stress on the same mesh with total side tractions | `thermoelastic_bar` | [JSON/CLI](mechanics2d.md) |
| `mechanics.elasticity2d` with regions | Static linear elasticity with named material regions (E and ν from the materials table) and the boundary names of region heat: displacements, Cartesian tractions and gauge pressures | `elastic_regions` | [Region documents](mechanics2d.md#material-regions-and-named-boundaries) |
| `mechanics.thermoelastic2d` with regions | Region heat, then thermal stress with per-material E, ν and α on the same mesh | `thermoelastic_regions` | [Region documents](mechanics2d.md#material-regions-and-named-boundaries) |
| `mechanics.modes3d` | The lowest natural frequencies and mass-normalized mode shapes of one supported `3d` component: E, ν and density per material, `"fixed"` and `"roller"` supports, [links, springs and point masses](mechanics_connections3d.md), 1 to 100 modes, P1 tetrahedra | `motor_bracket_modes` †, `modes_arm3d` | [3D natural frequencies](mechanics_modes3d.md) |
| `mechanics.buckling3d` | The lowest positive linear buckling load factors and mode shapes of one supported `3d` component under the prestress of its loads: E and ν per material, `"fixed"` and `"roller"` supports, traction, gauge pressure and a body force, 1 to 100 modes, P1 tetrahedra | `buckling_column` | [3D linear buckling](mechanics_buckling3d.md) |
| `mechanics.topology3d` | Minimum-compliance topology optimization of one solid material in one supported `3d` component: SIMP, a density filter of physical radius and the optimality-criteria update, fixed supports, traction and a body force, a volume fraction; the final density, displacement and the compliance history, P1 tetrahedra | `topology_cantilever3d` | [3D topology optimization](mechanics_topology3d.md) |
| `mechanics.topology2d` | Minimum-compliance topology optimization of one solid material in one `2d` component, plane stress or strain, with void features: SIMP, a density filter of physical radius and the optimality-criteria update, supports by component, traction and a body force, a volume fraction; per metre of depth, P1 | `topology_cantilever2d` | [2D topology optimization](mechanics_topology2d.md) |
| `mechanics.cohesive2d` | Cohesive-zone delamination of the interface between two regions of one `2d` component, plane stress or strain: a bilinear mixed-mode law (strengths, G_Ic, G_IIc), initial cracks along the interface, supports by component, load and control patterns on boundaries, a path of controlled displacements with unloading; force, damage and energies per step, per metre of depth, P1 | `cohesive_double_cantilever_beam` | [2D delamination](mechanics_cohesive2d.md) |
| `mechanics.cohesive3d` | Cohesive-zone delamination of the interface between two layers of one `3d` component: the same law, initial cracks as pairs of regions, `fixed` and `roller` supports, load and control patterns on boundaries, a path of controlled displacements with unloading; force, damage, areas and energies per step, the delaminated length in strips across the width; ten-node tetrahedra | `cohesive3d_double_cantilever_beam` †, `cohesive3d_end_loaded_split` †, `verification_peeled_beam` † | [3D delamination](mechanics_cohesive3d.md) |
| `mechanics.crack3d` | J, K_I, K_II and K_III along the front of one planar crack in a box of one isotropic material: a surface or embedded ellipse (also half or a quarter of it by symmetry planes) or a crack across the whole width; the mesh is made by the run, `"fixed"` and `"roller"` supports, traction and gauge pressure; Newman and Raju's equation beside K_I within its range; the [fatigue life](crack_life.md) of a full-width, circular or surface crack on request; P2 tetrahedra | `surface_crack_plate`, `verification_surface_crack_half_circle`, `verification_surface_crack_semi_ellipse` | [Crack in a box](mechanics_crack3d.md) |
| `mechanics.homogenization2d` | Effective plane stiffness (3 × 3) of a periodic unit cell drawn as a `2d` component of material regions, plane strain or stress: the whole cell or its mirrored quarter; P1 | `homogenization_fiber_composite` | [Homogenization documents](homogenization.md) |
| `mechanics.homogenization3d` | Effective stiffness (6 × 6) of a periodic `3d` cell or its mirrored octant; P1 tetrahedra | `homogenization_layer_stack` | [Homogenization documents](homogenization.md) |
| `thermal.homogenization2d` | Effective in-plane conductivity (2 × 2) of the same `2d` cells, one constant k per material | `homogenization_via_sheet` | [Homogenization documents](homogenization.md) |
| `thermal.homogenization3d` | Effective conductivity (3 × 3) of the same `3d` cells | `homogenization_copper_via3d` † | [Homogenization documents](homogenization.md) |
| `flow.darcy2d` | Steady Darcy flow through a porous medium, per metre of depth: a rectangle or a version 1 `2d` component (regions, impermeable holes, tagged parts of sides); isotropic or tensor permeability per region, gravity, prescribed pressures and inward fluxes; P1 or P2; per-tag flow rates and the balance; not in Studio | `porous_sheet_pile_seepage` | [Porous media](porous2d.md) |
| `flow.darcy_transient2d` | Transient Darcy flow with storage on the same geometries: constant or time-table boundary values, BDF2 or backward Euler; pressure and velocity per instant, flow-rate and stored-volume histories; not in Studio | `porous_drained_layer`, `porous_drained_layer_step` | [Porous media](porous2d.md) |
| `mechanics.poroelasticity2d` | Quasi-static Biot consolidation in plane strain, fully coupled (Taylor–Hood): supports and tractions per side, drained faces, constant or time-table values, gravity; displacement, stresses, pore pressure per instant, reaction, mean-displacement (settlement) and outflow histories; not in Studio | `porous_terzaghi_column`, `published_strip_load_consolidation` | [Porous media](porous2d.md) |
| `mechanics.plate2d` | Static plate on a rectangle document: an isotropic Reissner–Mindlin plate, or a laminate of isotropic and orthotropic plies (stretching–bending coupling, uniform temperatures); clamped or simply supported sides, uniform pressure, point forces at grid vertices; failure criteria for the plies | `plate_mindlin_square`, `plate_angle_ply_clamped`, `plate_laminate_reserve`, `plate_shelf_two_supports` | [Plates and shells](mechanics_shell.md), [laminates](mechanics_laminate.md) |
| `mechanics.shell3d` | Static shell whose mid-surface is a rectangle mapped onto a plane, a cylinder or a sphere (flat facets): isotropic, or laminated with a material axis; held components per side, uniform pressure and traction, point forces; failure criteria for the plies and a ply-discount study | `shell_scordelis_lo_roof`, `shell_cross_ply_panel`, `shell_laminate_cylinder`, `shell_ply_discount_panel` | [Plates and shells](mechanics_shell.md), [laminates](mechanics_laminate.md) |
| `mechanics.shell_large_displacement3d` | The path of the same shells under large displacements and rotations, through buckling and snap-through: loads or held values that grow, by arc length or at given load factors, with an optional imperfection; limit points, bifurcations and stability of every state (elastic material) | `shell_roof_snap_through` | [Shells with large deflection](shell_large_displacement3d.md) |
| `mechanics.plate_modes2d` | Lowest natural frequencies of the same plates; a density for every ply | `plate_modes_square` | [Frequencies and buckling](mechanics_shell_modes.md) |
| `mechanics.plate_buckling2d` | Linear buckling load factors of the same plates under a uniform in-plane force, and whether the reversed force buckles them earlier | `plate_shear_buckling`, `verification_plate_shear_buckling` | [Frequencies and buckling](mechanics_shell_modes.md) |
| `mechanics.shell_modes3d` | Lowest natural frequencies of the same shells | `shell_modes_panel` | [Frequencies and buckling](mechanics_shell_modes.md) |
| `mechanics.shell_buckling3d` | Linear buckling load factors of the same shells about the static state of their loads (pressure of fixed direction, traction, point and edge forces) | `shell_cylinder_buckling`, `verification_long_cylinder_buckling` | [Frequencies and buckling](mechanics_shell_modes.md) |
| `mechanics.frame3d` | Linear static 3D frame of straight members (a frame geometry block of named nodes, sections and members): Timoshenko beams and truss bars, end releases, held and prescribed components, nodal forces and moments, line loads in local or global axes, gravity, temperature loads; deflection along members, section forces, exact largest bending stress, reactions | `frame_cantilever_tip_load`, `frame_portal_lateral_load`, `published_portal_frame` | [3D frames](frame3d.md) |
| `mechanics.frame_modes3d` | Natural frequencies of the same frames (consistent mass) | `frame_beam_modes` | [3D frames](frame3d.md) |
| `mechanics.frame_buckling3d` | Linear buckling load factors of the same frames about the static state of their loads | `frame_column_buckling`, `published_hinged_column`, `published_l_frame`, `published_sway_frame` | [3D frames](frame3d.md) |
| `mechanics.frame_large_displacement3d` | The static path of the same frames under large displacements and rotations (dead nodal forces, fixed-axis moments in planar frames), by load control or arc length; limit points and bifurcations, a stopped path kept with E-PATH-STOPPED, the largest fibre stress (elastic material) | `frame_lee_large_displacement` | [Large-displacement frames](frame_large_displacement3d.md) |
| `mechanics.response_spectrum3d` | Peak displacement, stress, reaction and base shear of one supported `3d` component shaken at its supports, from a design response spectrum: the lowest modes combined by SRSS or CQC, with an optional missing-mass correction; P1 tetrahedra | `response_spectrum_cantilever` † | [Response spectrum](mechanics_response_spectrum3d.md) |
| `mechanics.random_vibration3d` | RMS displacement, acceleration and stress of one supported `3d` component shaken at its supports by a random acceleration density, and the response densities at named nodes; modal superposition, P1 tetrahedra | `random_vibration_cantilever` † | [Random vibration](mechanics_random_vibration3d.md) |
| `mechanics.prestressed_modes3d` | Lowest natural frequencies of one supported `3d` component under the stress of static loads or a steady temperature field; its own supports for the static solve, P1 or P2 tetrahedra | `prestressed_modes_tension_bar`, `verification_tensioned_microbeam` | [Frequencies under static load](mechanics_prestressed_modes3d.md) |
| `mechanics.prestressed_harmonic3d` | Harmonic response of one supported `3d` component under the stress of static loads or a steady temperature field: a constant and a harmonic set of loads, Rayleigh damping, P1 or P2 tetrahedra | `prestressed_harmonic_tension_bar` | [Harmonic response under static load](mechanics_prestressed_harmonic3d.md) |
| `mechanics.rotating_modes3d` | Frequencies, growth rates and whirl of one supported `3d` component that spins at 1 to 100 speeds, its critical speeds, and mode shapes at one speed; the static shape at small or large displacements, P1 or P2 tetrahedra | `rotating_overhung_rotor`, `rotating_blade_oblique`, `verification_rotating_blade_edgewise`, `verification_rotating_blade_flapwise` | [Spinning components](mechanics_rotating_modes3d.md) |
| `mechanics.cyclic_modes3d` | Natural frequencies of a wheel of N equal sectors from the mesh of one, by harmonic index, at rest and at 1 to 100 speeds, under loads and a temperature rise that repeat in every sector; the sector is extruded in layers, P1 or P2 tetrahedra | `cyclic_fan_modes`, `cyclic_heated_ring_modes` | [A wheel from one sector](mechanics_cyclic3d.md) |
| `mechanics.cyclic_elasticity3d` | Static displacement and stress of a wheel of N equal sectors from the mesh of one: centrifugal force, loads alike in every sector and loads that differ between them, such as a force on one blade or the weight across the axis; P1 or P2 tetrahedra | `cyclic_fan_blade_force` | [A wheel from one sector](mechanics_cyclic3d.md#static-loads) |
| `mechanics.harmonic3d` | The steady harmonic response of one supported `3d` component to in-phase loads at 1 to 100 frequencies: E, ν and density per material, `"fixed"` and `"roller"` supports, traction, gauge pressure and a body force, Rayleigh damping, complex displacement, stress and reactions, P1 tetrahedra | `harmonic_plate` | [3D harmonic response](mechanics_harmonic3d.md) |
| `mechanics.vibroacoustic3d` | The coupled harmonic response of one `3d` component whose regions are an elastic solid and an acoustic fluid, at 1 to 100 frequencies: solid or fluid by material, supports and loads on the solid, pressure, normal velocity and impedance on the fluid, Rayleigh damping, complex displacement and pressure, P1 tetrahedra | `vibroacoustic_plate_cavity` | [3D vibro-acoustic response](mechanics_vibroacoustic3d.md) |
| `mechanics.vibroacoustic_exterior3d` | The vibration of one solid `3d` component in an unbounded fluid and the sound it radiates or scatters, at 1 to 100 frequencies: only the solid is meshed, loads and an incident plane wave, optional supports, surface and field pressure, radiated power and sound power level, P1 or P2 tetrahedra | `vibrating_block_in_water` | [Solid in an unbounded fluid](mechanics_vibroacoustic_exterior3d.md) |
| `acoustics.pressure3d` | The steady acoustic pressure of one `3d` component whose regions are all fluid (density and speed of sound per material), at 1 to 100 frequencies: prescribed pressure, outward normal velocity and specific acoustic impedance per boundary, other faces rigid, narrow tubes and slits with viscous and thermal losses in named regions, complex pressure, P1 tetrahedra | `acoustic_duct`, `acoustic_narrow_slit_duct`, `perforated_tube_3d`, `porous_impedance_tube` | [3D acoustics](acoustics3d.md) |
| `acoustics.modes3d` | The lowest natural frequencies and pressure shapes of the same fluid cavity, rigid or pressure-released faces, 1 to 100 modes, each shape scaled to a largest \|p\| of 1 Pa | `acoustic_box_modes` | [3D acoustics](acoustics3d.md) |
| `mechanics.transient3d` | The transient response of one supported `3d` component from rest under step loads, average-acceleration Newmark over 2 to 2001 study times: E, ν and density per material, `"fixed"` and `"roller"` supports, traction, gauge pressure and a body force, Rayleigh damping, displacement, velocity, acceleration, stress, reactions and energies at every time, P1 tetrahedra | `transient_plate` | [3D transient response](mechanics_transient3d.md) |
| `piezoelectric.static3d` | Static piezoelectricity of one supported `3d` component: full `c^E`, `e` and `eps^S` tensors per material in the mesh axes, `"fixed"` and `"roller"` supports, electrodes at a voltage or floating, traction, gauge pressure, surface charge and a body force; displacement, potential, stress, field, flux density and electrode charges, P1 or ten-node tetrahedra | `piezoelectric_bimorph`, `published_piezoelectric_strip` † | [3D piezoelectricity](piezoelectric_static3d.md) |
| `piezoelectric.modes3d` | Resonance and antiresonance of one `3d` piezoelectric component: the natural frequencies with a terminal electrode shorted (`f_r`) and open (`f_a`), paired by index and checked by the MAC of their shapes, with the effective coupling `k_eff` of each pair; lossless, P1 or P2 tetrahedra | `piezo_thickness_resonator` | [Piezoelectric modes](piezoelectric_modes3d.md) |
| `piezoelectric.harmonic3d` | Lossless harmonic response of one `3d` piezoelectric component at 1 to 1000 frequencies: complex displacement, potential and reaction amplitudes, electrode charges, and the admittance and impedance of one driven electrode; the engine's refusal at an undamped resonance is reported at the frequency; P1 or P2 tetrahedra | `piezo_thickness_admittance` | [Piezoelectric harmonic response](piezoelectric_harmonic3d.md) |
| `mechanics.elasticity3d` | Static stress under loads on one `3d` component, no heat: `"fixed"` and `"roller"` supports, traction, gauge pressure on plane faces, a uniform body force, [bolts, joints, links and springs](mechanics_connections3d.md), P1 tetrahedra | `bolted_plates` †, `elastic_arm3d` | [3D stress under loads](mechanics_elasticity3d.md) |
| `mechanics.thermoelastic3d` | Steady heat on one `3d` component, then linear thermal stress on the same mesh: `"fixed"` and `"roller"` supports, no loads, P1 or ten-node (`element_order: 2`) tetrahedra, size-limited direct solve | `thermoelastic_bimetal3d`, `circuit_board_cooling` | [3D thermal stress](mechanics_thermoelastic3d.md) |
| `moisture.transient3d` | Moisture taken up by one `3d` component (Fick's law): a uniform initial and held outer relative humidity, impermeable materials, stored times apart from the solver's `maximum_step`, P1 tetrahedra | `verification_moisture_plate`, `moisture_compound3d` | [3D moisture and swelling](moisture3d.md) |
| `mechanics.hygrothermal3d` | The same diffusion, then the swelling stress at every stored time, alone or with a uniform temperature change: isotropic or orthotropic materials, `"fixed"` and `"roller"` supports, no loads, P1 or ten-node tetrahedra | `hygrothermal_strip3d` | [3D moisture and swelling](moisture3d.md) |
| `mechanics.transient_thermoelastic3d` | Transient heat on one `3d` component (the keys of `thermal.transient3d`), then quasi-static thermal stress at every study time on the same mesh, one factorization: `"fixed"` and `"roller"` supports, no loads, P1 tetrahedra; the [fatigue life](fatigue_life.md) of the cycle on request | `fatigue_power_cycle` † | [3D transient thermal stress](mechanics_transient_thermoelastic3d.md) |
| `thermal.steady2d` | Steady homogeneous rectangular heat: side Dirichlet, insulation, constant outward flux and convection | `thermal_slab`, `thermal_mixed`, `thermal_boundary`, `verification_radiating_bar`, `layered_wall` | [Steady heat](thermal_steady2d.md), [boundaries](thermal_steady_boundary2d.md) |
| `thermal.steady2d` with regions | Steady heat with named material regions: shapes over a background, a materials table, a mesh that follows region boundaries | `thermal_regions` | [Region documents](thermal_regions2d.md) |
| `thermal.transient2d` | Transient homogeneous rectangular heat: backward Euler, explicit times, constant or sampled side Dirichlet, insulation, constant outward flux and convection | `transient_thermal_uniform`, `transient_thermal_boundary`, `gallery_heated_plate` | [Transient heat](thermal_transient2d.md) |
| `thermal.transient2d` with regions | Transient heat with named material regions, per-material conductivity and heat capacity | `transient_thermal_regions` | [Region documents](thermal_regions2d.md) |
| `species.transport2d` | Diluted species with mass-action reactions on material regions: diffusion per species, a constant velocity or a Stokes/Navier–Stokes flow the document solves first (one way), rate constants whose units are checked against each reaction's order, surface reactions, mass transfer and fluxes; steady or TR-BDF2; balances per species (headless) | `species_tubular_reactor`, `species_channel_stokes_reactor`, `published_absorbing_channel`, `published_hires`, `published_pollu` | [Species transport](species_transport2d.md) |
| `flow.thin_film2d` | A thin film by the Reynolds equation: oil with cavitation (mass-conserving by default), steady gas with slip, or the gas squeezed under a vibrating plate; uniform, stepped, linear or journal gap; load, friction, side flow, attitude angle and Sommerfeld number, stiffness and damping of a squeezed film (headless) | `thin_film_journal_bearing`, `thin_film_thrust_pad`, `thin_film_squeezed_plate`, `published_journal_bearing` |
| `thermal.participating_radiation2d` | Steady conduction with grey radiation in an absorbing, emitting and scattering medium on material regions: P1 or discrete ordinates, an emissivity per wall, symmetry lines; net radiation per wall and energy balances (headless) | `participating_gas_slab`, `participating_furnace_square`, `participating_fibrous_insulation` | [Conduction and radiation in a medium](participating_radiation2d.md) |
| `acoustics.thermoviscous2d` | Sound in one gas with viscous and thermal wall losses, `2d` or `axisymmetric`: the full linearised equations or a boundary-layer wall condition per frequency; losses, impedance and transmission loss, with a warning when the walls are not resolved; porous absorbers in regions and perforated plates (headless) | `thermoviscous_slit`, `thermoviscous_microphone_gap`, `thermoviscous_resonator`, `porous_lined_duct`, `perforated_absorber`, `perforated_lined_duct`, `screen_absorber`, `bonded_film_absorber`, `thermoviscous_muffler` | [Thermoviscous acoustics](acoustics_thermoviscous2d.md) |
| `thermal.phase_change2d` | Melting and freezing by the enthalpy method: one material on a rectangle, or material regions where melting materials sit beside inert solids; solid and liquid k and c, latent heat, a melting temperature or a mushy range; liquid fraction, latent and sensible heat per region (headless) | `phase_change_neumann_strip`, `phase_change_paraffin_in_aluminium`, `published_freezing_square` | [Phase change](thermal_phase_change2d.md) |
| `thermal.phase_change3d` | Melting and freezing by the enthalpy method on one `3d` component: melting and inert regions, the geometry and boundaries of `thermal.transient3d`, a wall temperature per study time, constant flux, convection, radiation and source; liquid fraction, latent and sensible heat and melted volume per region (headless) | — | [3D phase change](thermal_phase_change3d.md) |
| `thermal.steady3d` | Steady heat on one `3d` component of a version 1 geometry block: fixed temperatures and volumetric sources, other outer faces insulated | `thermal_chip_stack3d` | [3D steady heat](thermal_steady3d.md) |
| `thermal.transient3d` | Transient heat on one `3d` component: P1 tetrahedra, backward Euler, explicit times, constant fixed temperatures equal to the uniform initial temperature, inward flux, convection, a volumetric source with an optional on/off window | `thermal_chip_warmup3d` | [3D transient heat](thermal_transient3d.md) |

Studio edits and runs 2D optical models and has dedicated views for steady and
transient heat documents, rectangular or with material regions (the latter
within Studio's region limits), and runs `joule.steady2d` and `joule.temperature2d` documents with
material regions on its Joule routes ([Studio](electric_joule.md#studio-region-documents), and the workspace's
[Joule heating application](workspace.md#joule-heating-on-named-regions)); its 2D routes reject cavity and mechanics documents and have no geometry, mesh or
material sweeps. The workspace's multiphysics models couple steady heat to optical modes. The same page runs the 3D chain of electric conduction, heat and thermal stress ([the 3D chain](workspace.md#the-3d-chain-electric-conduction--heat--thermal-stress)).
Its 3D view runs `thermal.steady3d`, `thermal.transient3d`, `moisture.transient3d`, `mechanics.hygrothermal3d`,
`mechanics.rotating_modes3d`, `joule.steady3d`, `mechanics.prestressed_modes3d` and
`mechanics.thermoelastic3d` documents and, among others, `mechanics.topology3d`, `acoustics.pressure3d` with narrow ducts and both thermoelectric kinds ([Studio 3D](studio_3d.md)), and the workspace's CAD
documents carry their own heat, electric, Joule and structural studies and parameter sweeps
([Studio CAD](cad_support.md)). `em.cavity3d` accepts lossy box materials.

For complex indices, attenuation units and selection, see [absorbing modes](lossy_modes.md).

## The document

```json
{
  "openphysics": "0.3",
  "name": "SOI strip waveguide 500 x 220 nm",
  "geometry": {
    "length_unit": "um", "depth": null,
    "domain": {"xmin": -1.5, "xmax": 1.5, "ymin": -1.2, "ymax": 1.2},
    "background": {"material": "physmat:SiO2"},
    "shapes": [
      {"name": "core", "type": "rect", "x": -0.25, "y": 0.0, "w": 0.5, "h": 0.22, "material": "physmat:Si",
       "element_size": "0.02 um"}
    ]
  },
  "materials": {"myglass": {"refractive_index": 1.5}},
  "physics": {
    "em1": {"type": "em.modes2d", "formulation": "vector", "vacuum_wavelength": "1.55 um", "mode_count": 2,
            "effective_index_threshold": 1.45,
            "boundary": {"left": "pec", "right": "pec", "top": "pec", "bottom": "pec"}}
  },
  "mesh": {"element_size": "0.25 um",
           "grading": {"position": ["0 um", "0.11 um"], "near": "0.02 um", "far": "0.16 um",
                       "refinement_distance": "1 um"}},
  "study": {"type": "sweep", "parameter": "physics.em1.vacuum_wavelength",
            "values": {"unit": "um", "values": [1.4, 1.45, 1.5, 1.55, 1.6, 1.65, 1.7]}}
}
```

`geometry.length_unit` says what the shape and domain numbers mean; every other length carries
its own unit (`"1.55 um"`, `"1550 nm"`, `"1.55e-6 m"`; the vacuum wavelength takes nm, um or m),
and a dimensional value without its unit is refused (`E-UNIT-MISSING`). `depth` is `null` (a
cross-section). Library materials are written with their exact physmat name
(`"physmat:Si"`); a bare name is a local record in `materials`, whose `refractive_index` is a
number, `{"n": .., "k": ..}` (n + i k under exp(−iωt): k ≥ 0 is absorption, a negative k is
refused with `E-GAIN`) or a dispersion model. `physics` is a map of named physics, and a sweep
parameter names one of them. Results are SI under exp(−iωt): node coordinates and vacuum
wavelengths in metres, the propagation loss in dB/m.
CLI summaries, saved plots and Studio geometry/mesh/result labels use the component's
length unit (or `display_units.length`); this changes labels, not the stored numbers.
Built-in material previews take and return vacuum wavelengths in metres.
For `em.modes2d`, geometry, meshing and the mode solve run in micrometres whatever the
document declares (the kernel frame, under exp(+iωt)): every length goes to micrometres once
from its exact value (`float(exact × 10⁶)`), and results come back in SI as the micrometre
values times 1e-6, with every complex value conjugated once. The same device written in `nm`,
`um` or `m` therefore gives bit-identical meshes and results (P2-5) whenever its numbers are
the same decimals (such as 1550 nm, 1.55 um and 1.55e-6 m); a hand-back value is the kernel's
micrometre double times 1e-6 (2.2e-07 written as `"0.22 um"` comes back as 2.2e-07 in
`resolved_inputs` but as 2.1999999999999998e-07 in a result computed from the kernel value).
The schema can represent multiple entries, but the current runner requires
exactly one and rejects coupled or multiple-physics runs.

Shapes are `rect`, `circle` or `polygon`; later
shapes cut earlier ones and the background fills what is left (the boolean
work is done with shapely). A circle that nothing overlaps is meshed as an
exact circle. A material is a local record in `materials`, or a physmat built-in written with
its exact name (`"physmat:Si"`, `"physmat:SiO2"`, `"physmat:Au"`, ...), whose dispersion is
applied automatically at every wavelength of a sweep. `study.parameter` must be an
existing dotted path under `physics.`; the wavelength is `physics.<name>.vacuum_wavelength`,
whose values are a tagged array (`{"unit": "um", "values": [...]}`). Geometry, mesh and material sweeps are
rejected because the mesh is built once. Sweeping a wavelength also yields the
group index; a single study yields it with `results.group_index`, three solves on
the same mesh ([group index of a single study](group_index.md)).

For optical modes the physics is `em.modes2d`, either `scalar` (exact for TE slab modes,
an approximation for 2D high-contrast cores) or full `vector` for single points
and tracked wavelength sweeps. The supplied `soi_strip` uses `vector`. The scalar
approximation is far off for such a core: the same document solved as `scalar`
gives n_eff 2.611 at 1.55 um instead of 2.444. On the low-contrast Hadley rib,
`hadley_rib` (scalar) lands 4e-5 from the published value on its mesh, but
refining the mesh moves it away (1.4e-4 at 0.65x); `hadley_rib_vector` is 2.0e-4
below it and approaches it on refinement (1.1e-4 at 0.65x). Both paths accept passive absorption; see the lossy-mode contract for signs and complex output. Scalar boundaries are
`pec` (field = 0) or `pmc` (natural). Vector PEC fixes tangential electric field
and Ez; PMC is natural. These are different field conditions: changing only the
formulation of a scalar slab can select a different polarization.

### Vector fields and single-point studies

```bash
python -m simcase example vector_slab -o vector.json
python -m simcase run vector.json -o vector_results
```

`vector_slab` is a 220 nm dielectric slab with electric side walls, selecting
the TE family. Change its left/right boundaries to `pmc` for the TM family.
`vector_fiber` requests six fields, including degenerate partners.

The physics entry requires `"formulation": "vector"` and a finite positive
`effective_index_threshold`. This dimensionless number is the user-specified lower bound of
the guided-mode search interval at the selected wavelength. For a simple
asymmetric slab use the larger substrate/cover index; for a fiber use the
exterior cladding index. More general structures can have slab/radiation
channels with a higher effective index and need a correspondingly chosen bound.
The upper bound is the largest material index in the mesh. There is no automatic
inference from the smallest material index.

Only isotropic, nonmagnetic dielectrics with real, finite, positive permittivity
are supported. Modes are searched near the maximum index, filtered to the open
interval `(effective_index_threshold, n_max)` and sorted by descending n_eff. If fewer than
`mode_count` are found, the result contains that actual count and a log warning;
zero modes is an error. This is a bounded search, not proof that all guided
modes were found. A finite PEC/PMC computational wall is not an open boundary:
check domain padding as well as mesh convergence for your geometry.

Use `"study": {"type": "single"}` for an independent point. Wavelength sweeps
require the resolved-mode tracking contract below; other vector sweeps are rejected.

`RunResult.mode_fields` holds the nodal scalar fields of scalar results
and is empty for vector results. Vector data is in `RunResult.vector_fields`,
one public `VectorField` object per study point (SI, exp(−iωt)):

| Attribute | Shape | Meaning |
|---|---|---|
| `edges` | `(edges, 2)` | Node pairs, oriented from lower to higher node index |
| `transverse` | `(edges, modes)` | Transverse electric-field line integrals in metres |
| `longitudinal` | `(nodes, modes)` | Complex Ez, including its phase relative to Ex/Ey |
| `electric` | `(triangles, modes, 3)` | Complex Ex/Ey/Ez at triangle centroids |

Each mode has one common scale: maximum centroid `|E| = 1`. Amplitudes are
relative, not V/m or normalized power. All components share this scale; Ez is
in quadrature with the transverse field for these lossless modes. Centroid
values stay per element, preserving interface discontinuities. Raw edge/nodal
coefficients retain the finite-element field for reconstruction elsewhere.

Vector `fields.npz` contains `edges`, `unnormalized_electric_field_line_integral` (m),
`unnormalized_electric_field_z` and `unnormalized_electric_field` (x, y, z; unit 1); the
three field arrays have an extra leading study-point axis. They load with
`numpy.load(..., allow_pickle=False)`. The scalar `unnormalized_mode_field` is absent for
vector data. `field_representation="vector-edge-nodal-v2"` in the archive and summary
identifies this layout. Summary metadata includes `mode_count`, `returned_mode_count`,
the normalization and `field_units` (every array's unit; `node_coordinates` in m). Every
`em.modes2d` result, scalar or vector, records the saved file layout
`field_layout="em-modes2d-p1-node-centroid-v2"` (P1 nodal fields; vector results add the
centroid electric field), `node_coordinates` in metres, `vacuum_wavelength` (m, one per study
point), `effective_index` (complex when lossy or with PML, Im n_eff ≥ 0 being loss) and
`study_parameter` (the swept path, `""` for a single point); a sweep of another slot adds
`study_values`. A subspace sweep records `field_layout="em-modes2d-subspace-raw-v2"` instead.
Results saved before the units batch (layout `-v1`) are refused by name by the exporters.

### Mode post-processing

Every scalar or vector `em.modes2d` result without PML also saves, per study
point `p` and mode `m`, three additional arrays computed with
[`galerkin.mode_overlap`](../galerkin/mode_overlap.md) in the kernel frame (the micrometre
mesh, exp(+iωt)) and then converted once to SI under exp(−iωt): areas times 1e-12, complex
values conjugated (`simcase.mode_postprocessing` states the exact recipe, and
`tests/simcase/test_modes_postprocessing.py` checks that the saved values are those calls,
converted once):

| Key | Shape | Meaning |
|---|---|---|
| `unnormalized_mode_power` (vector, W) or `unnormalized_mode_field_square_integral` (scalar, m^2) | `(points, modes)` | vector: the complex Poynting integral `P = 1/2 int (E x H*) . z dA` of the saved field read as V/m (`vector_power`, `k0 = 2 pi / wavelength`, `mu_r = 1`); scalar: `int |phi|^2 dA` (`scalar_power`, real) |
| `confinement_factor` | `(points, modes, regions)` | energy fraction per region in `region_names` order: `int_R Re(eps_r) |E|^2 / int Re(eps_r) |E|^2` (`confinement_factor`); scalar: `int_R |phi|^2 / int |phi|^2`. Rows sum to 1 |
| `unnormalized_field_overlap` | `(points, modes, modes)` | `<E_a, E_b> = int conj(E_a) . E_b dA` in m^2 (`overlap_matrix(..., "field")`, Hermitian; scalar: `scalar_overlap`); the diagonal is `int |E|^2 dA`, which for scalar results equals the square integral |
| `coupling_efficiency` | `(points, modes)` | only with `results.mode_overlap.gaussian`: `|<E_mode, E_in>|^2 / (<E_mode, E_mode> <E_in, E_in>)` of a Gaussian input (`coupling_efficiency` after `interpolate_vector_field`; scalar: `scalar_coupling_efficiency` at the nodes) |
| `te_polarization_fraction` | `(points, modes)` | vector results only: `f_TE = Σ_T A_T |E_x,T|² / Σ_T A_T (|E_x,T|² + |E_y,T|²)` on the saved centroid field `unnormalized_electric_field`, summed over every triangle of the window (all regions), `A_T` the triangle area from `node_coordinates`, `x` the document's horizontal axis and `E_z` left out; `f_TM = 1 − f_TE`. Unit 1 (registry quantity `te_polarization_fraction`, a fraction). It needs no kernel call: any reader of the saved samples reproduces it |
| `effective_area` (m^2) | `(points, modes)` | vector: `A_eff = (Σ_T A_T |E_T|²)² / Σ_T A_T |E_T|⁴` on the same saved centroid field and triangle areas, summed over every triangle of the window (all regions), with all three components, `|E|² = |E_x|² + |E_y|² + |E_z|²`; any reader of the saved samples reproduces it. Scalar: `scalar_effective_area` (`(int |phi|^2 dA)^2 / int |phi|^4 dA` with the P1 mass and the degree-4 triangle rule) in the kernel frame, times 1e-12. Registry quantity `effective_area` |

The saved amplitudes are relative, hence "unnormalized": read the vector amplitudes as V/m;
`unnormalized_mode_power` is then the power of that field in watts, `Re` the time-averaged
power carried in +z. Dividing a saved mode by `sqrt(Re unnormalized_mode_power)` gives a field
that carries 1 W. For a lossless mode the imaginary part is roundoff; for a lossy mode
(complex `effective_index`) it is the reactive part and the modes are not power-orthogonal.
Two modes of one run whose `Re n_eff` differ by at most 1e-3 are a degenerate pair (for example
the two lowest modes of a square core): any rotation within the pair is a solution, so each
member's `te_polarization_fraction` is arbitrary and only the pair's sum is defined. Both values
are still saved, and the summary's description says so. The threshold is 1e-3 because the mesh splits a symmetric pair: the two lowest modes of a
400 × 400 nm silicon square differ by 1.2e-4 to 6.2e-4 at core element sizes of 40 to 10 nm, not
converging monotonically, which is below the n_eff discretization error at the same meshes (the
slab TE error is 5.5e-3 to 7.8e-4). Two modes closer than that cannot be told apart by the solver.
Limitation: a mesh split above 1e-3, possible on very coarse meshes, is not recognised as a pair,
and a member's fraction is then a rotation chosen by the mesh. The words TE-like, TM-like and hybrid
are Studio's, not the engine's. The key is additive: `field_layout` stays
`em-modes2d-p1-node-centroid-v2` and no other array or key changes.
`effective_area` is the common form behind commercial mode solvers' "effective area"; it is not
the vectorial nonlinear effective area of Afshar and Monro (Opt. Express 17, 2298 (2009)), which
weights by the Poynting vector and `E · E`. The centroid rule converges to the same limit as the
Whitney/P1 kernel `galerkin.kernels.effective_area(..., include_longitudinal=True)`: on the
500 × 220 nm SOI strip with every mesh length scaled with the core element size, the two differ
by 7.7e-4, 2.5e-4 and 5.2e-5 (TE-like mode) and 1.5e-4, 6.7e-5 and 1.3e-5 (TM-like mode) relative
at 40, 20 and 10 nm, and an x-polarised Gaussian sampled at the centroids of a disk mesh gives
π w0² to 1.7e-6 at a ring spacing of w0/32 (`tests/simcase/test_mode_effective_area.py`). Each
member of a degenerate pair has its own value, which depends on the rotation within the pair;
both are saved. `E_z` is part of the sum: for the 500 × 220 nm strip's TE-like mode at 20 nm,
V12 prints a kernel A_eff of 0.191 µm² with `E_z` and 0.150 µm² without it (an observation, not
a gate).
`confinement_factor`, `coupling_efficiency` and `te_polarization_fraction` are dimensionless. `summary.json` repeats the
values under `mode_postprocessing` as value objects with a `unit` and `description` per key
(complex values as `re`/`im` with `time_convention`, `confinement_factor` with its region names).

The optional document block

```json
"results": {"mode_overlap": {"gaussian": {"beam_waist_radius": "0.22 um", "position": ["0 um", "0.11 um"]}}}
```

adds `coupling_efficiency` for the input field
`exp(-((x - x0)^2 + (y - y0)^2) / w^2)`, with `w = beam_waist_radius` the 1/e field radius
and `position = [x0, y0]`, each a length with its unit. For vector results the input is
x-polarised and compared with the transverse mode field alone; for scalar
results it is a scalar amplitude. The waist must be positive, the centre must
lie inside the geometry window and no other key is accepted under
`mode_overlap` or `gaussian`. Scalar results have no `te_polarization_fraction`. A vector PML
result without a bend gains only `te_polarization_fraction` and `effective_area`, computed over its
physical window (the triangles whose centroid lies inside `physical_bounds`), with
`integration_region: "physical_window"` in `mode_postprocessing`. Other PML results (bends,
scalar) and subspace sweeps gain none of
these keys: PML coefficients are covariant integrals in stretched coordinates,
so the lossless Poynting formula over the window is not the physical power, and
subspace frames are not modes ([PML modes](pml_modes.md),
[subspace tracking](vector_subspace_tracking.md)). The VTU export is unchanged
and writes the fields only; read the post-processing from `fields.npz` or
`summary.json`.

Studio receives `vector_fields` (`name="unnormalized_electric_field"`,
`location="triangle_centroids"`, components `x`, `y`, `z`, unit `1`, `time_convention`) with
separate `real`/`imag` arrays shaped `(modes, triangles, 3)` per point, and node coordinates
in metres. Scalar results arrive as `unnormalized_mode_field` (real and, when complex,
imaginary parts per point); for vectors it is empty.
Select `|E|`, `|Ex|`, `|Ey|` or `|Ez|` to display magnitudes on a common |E|
color scale. The saved PNG displays |E|; the archive preserves complex components.
`VectorField.to_dict()` produces the same JSON-safe display samples.

### Tracked vector wavelength sweeps

```bash
python -m simcase example vector_slab_sweep -o sweep.json
python -m simcase run sweep.json -o sweep_results
```

For vector physics, the sweep parameter must be exactly
`physics.<name>.vacuum_wavelength`. Supply at least three finite positive values in
strictly increasing or decreasing order (a tagged array, such as
`{"unit": "nm", "values": [1450, 1500, 1550]}`); unequal spacing is supported. The
mesh, materials, boundary conditions, `mode_count` and `effective_index_threshold`
remain fixed. Material dispersion is evaluated at each wavelength. The fixed
`effective_index_threshold` must bound the exterior/slab radiation channels over the **whole
interval**, including dispersive claddings. A conservative upper envelope may
exclude weakly guided modes; the starting wavelength's cladding value alone
may admit unwanted exterior modes later.

The first point seeds `mode_count` branches in descending n_eff order. Subsequent
points search extra guided candidates and match those branches by a global
one-to-one assignment that maximizes the sum of squared normalized overlaps:

```text
<E_a,E_b> = transverse_a^H M_edge transverse_b + Ez_a^H M_node Ez_b
score(a,b) = |<E_a,E_b>|^2 / (<E_a,E_a> <E_b,E_b>)
```

The mass matrices use the original fixed mesh and the physical raw field
coefficients. This is an electric L2 continuity metric, not a power or energy
overlap. One common complex phase aligns each matched field with its predecessor;
all raw coefficients and centroid components receive that phase. Distinct
eigenfields are not mixed. Result columns retain the initial branch identities,
so later rows need not be sorted by n_eff.

Optional settings live under `study.tracking`:

| Setting | Default | Meaning |
|---|---|---|
| `search_mode_count` | `max(2*mode_count, mode_count+4)` | Guided candidate budget; integer greater than `mode_count` |
| `mode_tracking_threshold` | `0.8` | Minimum selected squared normalized overlap, in `(0,1]` |
| `mode_tracking_margin_threshold` | `0.1` | Minimum full-assignment score gap, in `(0,1]` |
| `degeneracy_tolerance` | `1e-5` | Non-negative absolute n_eff separation tolerance |

Defaults applied are echoed in `summary.json` `defaults_applied` with their reasons.

For each selected match, the margin compares the best total assignment score
with the best complete assignment that excludes that match. If no alternative
exists, the margin is `null`. Settings are numerical diagnostics, not error
bounds. In particular, the degeneracy tolerance should reflect the mesh's index
accuracy; reducing it does not resolve a physically degenerate pair.

A sweep raises `ModeTrackingError` when it cannot retain the requested count,
overlap is weak, assignment is ambiguous, or a selected candidate has a
near-degenerate partner (including an unselected candidate). A selected mode at
the last rank of a saturated candidate search also fails: increase `search_mode_count`
to check for an unseen partner. The search is bounded, not an exhaustive spectral
proof. Continuation through cutoff is not implemented. The fiber's two HE11
partners are intentionally rejected by the default tracker even when only one
is requested; inspect them with independent single studies, or track their
span with the opt-in [subspace method](vector_subspace_tracking.md).

Tracking failures identify the wavelength, reason and a next action. Numerical
solver failures retain the wavelength and underlying reason. The CLI exits
nonzero without writing a new result; Studio reports a failed job with no result
and clears previous displayed fields. No partial group-index array, padded
missing mode or arbitrary branch through a degeneracy is returned.

After every point succeeds, `group_index()` computes
`n_g = n_eff - wavelength * d(n_eff)/d(wavelength)` on each tracked column,
using second-order finite differences including the endpoints (computed on the kernel's
micrometre wavelengths, so the same in any length unit). The existing
scalar derivative behavior is unchanged, except at a cut-off scalar mode: there β² ≤ 0 and the
solve reports n_eff = 0 (a fill value, the clipped square root), so n_g is null (NaN) at every
point whose difference uses it, and `log.txt` says *n_g undefined at …: n_eff^2 <= 0 (cut off)*;
before, the sweep reported n_g = 0. **Check both mesh/domain and wavelength
spacing convergence.** High endpoint overlap cannot rule out an avoided crossing
or cutoff between sparse samples and does not certify a derivative's accuracy.

`RunResult.mode_tracking` and `summary.json.mode_tracking` contain
`method="electric-l2-assignment-v1"`, resolved settings and a record per point:
candidate count, selected one-based candidate ranks, overlaps and assignment
margins. At the seed point overlaps/margins are `null`. Candidate ranks are not
branch identities. Studio receives this metadata in `summary`, shows branch
labels and overlap, and displays n_g for every tracked branch.

The vector field layout is `vector-edge-nodal-v2`, with one entry per
sweep point and a constant tracked mode count. NPZ adds `group_index` and a
Unicode scalar `mode_tracking_json` (parse with `json.loads(str(array))`; its settings
use the names above, and `minimum_principal_squared` is the one renamed evidence key). Raw
complex fields, samples and `effective_index` all share the tracked column order. These
tracking additions are absent from scalar and vector-single results.

### Custom optical materials

A custom material's `refractive_index` is a constant (`1.5`), a complex constant
`{"n": 1.5, "k": 0.01}` (n + i k under exp(−iωt): finite positive n, k ≥ 0 is absorption, a
negative k is gain and refused with `E-GAIN`), or a Sellmeier model:

```json
{"glass": {"source": "coefficient reference", "refractive_index": {
  "model": "sellmeier", "constant": 1.0,
  "terms": [{"strength": 0.7, "resonance_wavelength_squared": "0.01 um^2"},
            {"strength": 0.4, "resonance_wavelength_squared": "0.04 um^2"}],
  "valid": {"vacuum_wavelength": ["0.5 um", "2 um"]},
  "reference_medium": "vacuum"
}}}
```

The formula is `n² = constant + sum(strength[i] * wavelength² / (wavelength² - C[i]))` with
`C[i]` the `resonance_wavelength_squared` (or the square of `resonance_wavelength`; a term
takes exactly one of the two). `constant` (default 1, echoed in `defaults_applied`) and the
strengths are dimensionless; every length carries its unit, so the same model in nm writes
`"10000 nm^2"` and `["500 nm", "2000 nm"]`. The resolver converts each to the micrometres of
physmat's internal model kernels (`physmat.kernels`) once, from its exact value. `valid.vacuum_wavelength` is `[lo, hi]` with lo > 0, or
`[null, hi]` for an open lower bound; omitting `valid` leaves the range unbounded.
`reference_medium` is required and only `"vacuum"` is read in this release; the `rii_formula`
model is refused by name. A model needs at least one term. The format 0.2 keys (`n`, `k`,
`sellmeier`, `A`, `B`, `C`, `range`) are refused with the new name. Malformed models fail
during document validation, before meshing or running.

## From Python

```python
from simcase import Document, run
doc = Document.load("model.json")
res = run(doc)
res.effective_index      # (study points, modes); Im >= 0 is loss under exp(-i omega t)
res.vacuum_wavelength    # (study points,), metres
res.group_index()        # when sweeping the wavelength, or with results.group_index
res.propagation_loss()   # dB/m: (40 pi / ln 10) Im(n_eff) / lambda0
res.save("out/")
```

`run` is a composition of stages that are public in their own right, so a front
end can mesh without solving and a caching layer can redo only what changed. The
stage API speaks SI:

```python
from simcase import build_mesh, solve_point, study_points
model = build_mesh(doc)                  # geometry -> mesh -> materials; model.tri.nodes in metres
eps = model.relative_permittivity(1.55e-6)   # per triangle, exp(-i omega t), at a vacuum wavelength in m
parameter, values = study_points(doc)    # ("physics.em1.vacuum_wavelength", [SI values]) for a sweep
point = doc if parameter is None else doc.with_value(parameter, values[0])
result = solve_point(model, point.si["physics"]["em1"])   # effective_index, vector_field or
                                                           # unnormalized_mode_field, in SI
```

`build_domain(doc)` reads a format 0.3 document of a kind that meshine meshes (material
regions of heat, electric conduction, steady Joule heating and mechanics, and every
`em.modes2d` form) and returns `(Domain, namer, materials)` exactly as `run` hands them to
`meshine.generate`: in the micrometre meshing frame, whatever `length_unit` the document
declares. A rectangle or cavity box document, which galerkin meshes on its structured
grid, is refused by name (`E-CONTRACT`), and so is a document of another format
(`E-FORMAT`). `MeshedModel.solver_mesh` is the micrometre kernel mesh (internal). `run` and
`solve_point` hand the mode kernel the same doubles (a test asserts it on `soi_strip`); a
tracked sweep searches `search_mode_count` candidates where `solve_point` asks for
`mode_count`. `simcase.physics_em_modes2d.solve` and `simcase.mode_postprocessing` are
kernel-frame internals (micrometres, exp(+iωt)), not public API.

`preview_mesh2d(doc)` returns `(mesh, {region: material})`, in metres: the mesh a 2D document is solved on, before the solve. It takes the
flow, homogenization, topology, electrostatic actuation, electrostatics, magnetostatics and eddy-current types of a version 1 `2d` or
`axisymmetric` component (`simcase.preview.TYPES`); any other type is refused by name (`E-CONTRACT`). A homogenization document gives the full
cell, also when the document draws a quarter of it. A flow document is solved on this mesh after its corner split. Studio's 2D physics page
checks the size of a run with it.

`prescribed_velocity_vectors(value)` lists the velocities, in m/s, that one `prescribed_velocity` of `Document.si` names: a constant vector
itself, the mean of a developed flow, those of a table, each at the times it gives. Studio estimates the Reynolds number from them.

`solve_with_warnings(solver, doc, …)` calls a kind's solve on a mesh you already have, such as `solve_modes3d(doc, mesh)`, and records the
warnings that the solver raises as diagnostics of the document, as `run` does. A direct call of the solve leaves them as Python warnings.

For heat region documents, region electric conduction and steady Joule heating documents and mechanics region documents, `run` also takes optional mesh limits
(`max_input_vertices`, `max_nodes`, `max_triangles`), and `check_mesh_limits`
counts the loop vertices a document passes to the mesher without meshing it.
Both raise `MeshLimitError`. `region_complexity` counts shapes, circles,
polygon points and boundary crossings on the raw JSON, before
`Document.from_dict`. See [mesh limits for callers](thermal_regions2d.md#mesh-limits-for-callers).

`run(doc, on_event=callback)` reports the progress of an optical modes run: `callback` gets one
JSON-data dict right before each eigensolve search,

```python
{"event": "search_started", "point": 1, "points": 1, "solve": 2, "solves": 3,
 "solve_kind": "group_index", "search": 1, "searches": 2}
```

that is study point 1 of 1, solve 2 of 3 at that point (with `results.group_index` the point is
solved at λ0, `solve_kind` `"study_point"`, and at λ0 ∓ step, `"group_index"`), and search 1 of
the 2 searches of that solve (an open boundary searches once near its target and once per
additional search; a closed window searches once). The totals are known before the first solve;
an open run with the group index and a second search sends 6 events. The callback is called
synchronously, in the calling thread, with a new dict each time; its return value is ignored (except by a frame path, below), and
an exception it raises ends the run with that exception. The events report progress only: a
result is the same with or without them, bit for bit. Only kinds whose
`PhysicsKind.accepts_on_event` is true take a callback (in this release `em.modes2d` and
`mechanics.frame_large_displacement3d` and `mechanics.shell_large_displacement3d`); every other kind runs as without one and never calls it
(see [providers](providers.md)). A value that is not callable is a `TypeError`.

A large-displacement frame or shell run sends `{"event": "state_converged", "state": k, "load_factor": λ}`
after each converged state of its path (k = 1, 2, ...; state 0 is the undeformed structure). For this
event alone the return value counts: a non-empty string ends the path after that state, and the
run raises `DocumentError` `E-PATH-STOPPED` with the converged part in `error.partial` and the
string as the reason (`summary()["stopped"]["reason"]`), as for any stopped path. On the last
state of a path the return value is ignored. `None` or any other value goes on. The list of events can grow in later releases; the meaning of an
event never changes. `multiphysics.run` has its own `on_event` (see the
[multiphysics document](multiphysics_document.md)).

## Heat and cavity documents

Named-region steady and transient heat documents also mesh in canonical
micrometres. Equivalent length inputs give identical SI meshes and fields in
the same numerical environment; heat results retain metre coordinates and
the saved model retains its original units. See the
[region heat contract](thermal_regions2d.md#mesh-and-solve).

The [cavity document contract](cavity3d.md) covers the `em.cavity3d` input (format 0.3:
`"250 MHz"`, `"58 MS/m"`, complex materials under exp(−iωt)), search limitations and the SI
JSON/NPZ result layouts `cavity3d-edge-v2` and `cavity3d-edge-complex-v2`.

The [thermal.steady2d contract](thermal_steady2d.md) describes homogeneous
rectangular steady heat documents (format 0.3: a geometry `length_unit` and a unit on every
value). Numeric SI NPZ arrays under registry names use a dedicated result version/layout and
load with `allow_pickle=False`; the constraint reaction is the heat it injects, and its
negative is the outward contribution. The
[steady boundary contract](thermal_steady_boundary2d.md) adds side-constant
inward heat flux and convection and the boundary identifiers and arrays; documents that use
neither key keep the plain pair. Empty prescribed temperatures require positive Robin
anchoring. Input temperatures are above 0 K; a negative computed temperature is not clamped.

The [`thermal.transient2d` contract](thermal_transient2d.md) defines a fixed
rectangle/P1, consistent mass/backward Euler, constant k/c/Q, explicit times,
uniform/affine initial temperatures, side-constant/sampled prescribed temperatures and
insulation. `run(Document)` returns `TransientThermalRunResult`. Results save
JSON/non-object NPZ histories with Nt frames, Nt-1 rates, SI units and version
metadata. Initial values are not projected and a negative computed temperature is not clamped.
Constant inward heat flux and convection sides (the steady contract's keys) save the
`thermal.transient2d-result-v4` / `thermal2d-transient-p1-node-cell-boundary-v2`
pair with two per-step heat rate arrays; time-dependent flux/Robin, restart and
automatic coupling are not supported.

### Saved output

Each saved run needs a fresh output directory, including no dangling symlink.
Keep exclusive control of it until save and cleanup finish: protection against
replacements observed before cleanup is tested, but a foreign replacement
between an ownership check and unlink is not guaranteed safe. Hostile
filesystem races and atomic rollback are outside acceptance. CI runs the heat
save and I/O robustness checks on Linux, macOS and Windows; see each contract
for its save and platform limits.

### Viewing in ParaView

With the optional extra `pip install "simcase[export]"` (meshio, MIT),
`simcase.export.export_fields("out/fields.npz", "out/view.vtu")` writes a VTU
copy of saved rectangular steady heat (prescribed and insulated sides, or the
`boundary-v3` layout with flux/convection sides and its nodal
`outward_prescribed_`, `ambient_convective_`, `outward_convective_` and
`applied_heat_rate_per_depth` arrays), rectangular transient heat (one stored time,
`time_index`, default the last; the `transient-p1-node-cell-boundary-v2` layout with
flux/convection sides adds its per-step `outward_prescribed_` and `outward_convective_` heat
rates) and
vacuum PEC cavity fields. Steady/transient material-region layouts (`-regions-v2`,
axisymmetric ones with (r, z) points) are also supported, with the same arrays,
integer cell data `triangle_regions` and the saved steady flux/convection arrays. See [region export](thermal_regions2d.md#vtu-and-pvd-export)
for units, the region-name mapping and an example. Electric conduction and Joule
results (`electric-joule2d-p1-v2`, the layout of `electric.steady2d`,
`joule.steady2d` and `joule.temperature2d`; the region layouts
`electric2d-p1-node-cell-regions-v2`, `electric-joule2d-p1-node-cell-regions-v2` and
`electric-joule2d-temperature-p1-node-cell-regions-v2` add `triangle_regions`) export point data `electric_potential` with the nodal
`joule_power_per_depth`, `reaction_current_per_depth`,
`outward_prescribed_current_per_depth` and `residual_current_per_depth` arrays, and cell
data `electric_field`, `current_density`, `electrical_conductivity` and
`joule_power_density`, all SI, with the FieldData `units` and `conventions` blocks; a Joule
result adds `temperature`, its nodal heat arrays and cell `heat_flux`, and
`joule.temperature2d` adds `evaluation_temperature`. The format 0.2 electric layouts
(`electric-joule2d-p1-v1` and the two `-regions-v1`) are refused by name. Elasticity results (`mechanics2d-p1-v2`, the layout of
`mechanics.elasticity2d`) export point data `displacement` and the nodal
`applied_force_per_depth`, `reaction_force_per_depth` and `residual_force_per_depth` vectors,
and the saved strain and stress components as scalar cell data under their component names
(`strain_xx`, `strain_yy`, `engineering_shear_strain_xy`, `stress_xx`, `stress_yy`,
`stress_xy`); thermoelastic results (`thermoelastic2d-p1-v2`) add `temperature`, the nodal
heat rates, the thermal-equivalent, body and traction force arrays, cell `heat_flux`,
`stress_zz`, `strain_zz` and the `thermal_strain_…` and `elastic_strain_…` components; both
carry the FieldData `units` and `conventions` blocks. The format 0.2 mechanics layouts
(`mechanics2d-p1-v1`, `thermoelastic2d-p1-v1`) are refused by name; region mechanics results
are not exported yet. A vacuum PEC cavity (`cavity3d-edge-v2`) exports its
`node_coordinates` in metres and each mode as the cell data
`mass_normalized_electric_field_mode_<k>` (1/m^(3/2), at tetrahedron centroids); Dirichlet
node lists and the summary are not copied. The cavity with materials
and lossy walls (`cavity3d-edge-complex-v2`) exports each complex mode as the
cell data `mass_normalized_electric_field_mode_<k>_real` and `..._imag`
(the saved normalization under exp(−iωt); VTK has no
complex arrays) and the materials as `relative_permittivity_real`/`_imag`
and `relative_permeability_real`/`_imag`; frequencies, quality factors and
wall conductivities stay in `fields.npz` and `summary.json`. Both carry the FieldData `units`
and `conventions` blocks. The format 0.2 cavity layouts (`cavity3d-edge-v1`,
`cavity3d-edge-complex-v1`) are refused by name. A single-point
waveguide mode result (`em-modes2d-p1-node-centroid-v2`, from `em.modes2d`; SI under
exp(−iωt)) is exported on its `node_coordinates` in metres. Each array is named by its
`fields.npz` name with the per-mode suffix `_mode_<k>` (zero-based) and, when complex, the
parts `_real`/`_imag`: a scalar result gives point data `unnormalized_mode_field_mode_<k>`
(complex when lossy or with PML); a vector result gives cell data
`unnormalized_electric_field_mode_<k>_real`/`_imag` (x, y, z at centroids, the saved
relative normalization with the largest centroid |E| = 1) and point data
`unnormalized_electric_field_z_mode_<k>_real`/`_imag` (nodal Ez). Every mode VTU adds the
integer cell data `regions` (indices into the summary's `regions`) and the FieldData `units`
and `conventions` blocks (with `time_convention` for complex parts). PML results use
the same layout; the mesh and so the arrays cover the absorbing layer, where the
fields are artificial. `effective_index`, `edges`, the edge line integrals,
tracking and open-boundary diagnostics stay in `fields.npz`. A result with
several study points is refused here and goes through `export_sweep`; the
subspace layout `em-modes2d-subspace-raw-v2` (raw eigenpair columns, not
tracked modes) is refused by both, and so is a `fields.npz` without a
`field_layout` array. Results saved before the units batch (`em-modes2d-p1-node-centroid-v1`,
`em-modes2d-subspace-raw-v1`) are refused by name: run their document again in format 0.3. 2D meshes get
z = 0, and 2D vectors a zero z component. `fields.npz` stays
the reference result; times, frequencies and units remain in it and in
`summary.json`. An existing VTU is never overwritten. The same arrays can go to one XDMF
file instead ([XDMF](#xdmf-and-abaqus-and-nastran-meshes)).

`export_fields` also writes the 3D results of `em.electrostatics3d`, `em.electroquasistatic3d`,
`em.transient_electroquasistatic3d`, `em.magnetostatics3d`, `em.eddy_current3d`,
`em.transient_eddy3d`, `em.moving_conductor3d`, `em.induction_heating3d`, `acoustics.pressure3d`
and `acoustics.modes3d`. Every saved array at the nodes becomes point data and every one at the
tetrahedra cell data, under its saved name and with its saved unit, beside the integer cell data
`tetrahedron_regions` (indices into `region_names`, which the `conventions` block holds). An array
with one field per frequency or mode is written as `<name>_frequency_<k>` or `<name>_mode_<k>`
(zero-based), and a complex one as two, `_real` and `_imag`: peak values under exp(−iωt), so that
X(t) = `_real` cos ωt + `_imag` sin ωt. `conventions` says so and lists the frequencies in Hz, also
for a run at one frequency. A transient result gives one stored time, `time_index`, default the last.
Values of ports, conductors, coils and regions, such as an impedance matrix or a power, are not
fields on the mesh and stay in `fields.npz` and `summary.json`. The paths of
`em.charged_particles3d`, `flow.particles3d` and `em.rays3d` are lines and are refused with that reason. The files were
checked by reading them back with meshio and comparing every array with `fields.npz`, not in ParaView.

For a transient heat result, `em.transient_eddy3d` or `em.transient_electroquasistatic3d`,
`simcase.export.export_time_series("out/fields.npz", "out/paraview")` writes
every stored time: `fields_00000.vtu`, `fields_00001.vtu`, … and the ParaView
collection `fields.pvd`, which records each stored time (seconds) as its
timestep. Open `fields.pvd` in ParaView to step through time with the time
controls or play an animation. Each VTU holds the arrays stored at its time, so
the per-step rates (`reaction_heat_rate_per_depth`, `residual_heat_rate_per_depth`,
`heat_storage_rate_per_depth`, for rectangle and region results alike) appear from the
second time on. The heat VTU files also carry FieldData `units` and `conventions`
(UTF-8 JSON in a UInt8 array) with each array's SI unit and the sign sentences. The output directory must be new or empty and nothing is
overwritten; the collection refers to its VTU files by relative paths, so the
directory can be moved as a whole. `name="heat"` changes the file stem. No
dependency beyond meshio is needed: the `.pvd` is plain XML.

For a waveguide mode sweep,
`simcase.export.export_sweep("out/fields.npz", "out/paraview")` writes one VTU
per study point (`fields_00000.vtu`, …, with the arrays `export_fields` writes
for a single point) and the collection `fields.pvd`. Its timestep is the vacuum
wavelength in metres when the saved `study_parameter` is the wavelength and the values
are strictly monotone, which
every vector and PML sweep is; for a scalar sweep of another parameter, or one
whose values repeat or reverse, it is the point index. The values themselves
stay in `fields.npz`. The same directory, name and rollback rules apply.

### XDMF and Abaqus and Nastran meshes

`simcase.export.export_xdmf("out/fields.npz", "out/view.xdmf")` writes every layout
`export_fields` writes to one XDMF 3 file: a temporal collection over one mesh grid, with the
arrays and names of the VTU export. A transient result holds every stored time (the time in
seconds), a waveguide mode result every study point (the `.pvd` timestep of `export_sweep`: the
vacuum wavelength in metres, or the point index), and every other result one step at time 0.
`simcase.export.export_cad_xdmf(record, "out/run.xdmf")` does the same for a Studio CAD run record,
with every saved time of a transient record. A natural-frequency record (`cad-modes-v1`) is one step with every mode as a
point vector `mode_<n>` (dimensionless, scaled to 1) and the frequencies as `frequency_hz` beside `units` and
`conventions`; its VTU (`export_cad_record`) holds the same. The data are inline XML (meshio's time-series writer;
float64 with 17 significant digits, so exact), so the file is self-contained and needs no h5py and
no HDF5 file; large meshes give large text files. The `units` and `conventions` are two
`Information` elements of the `Domain`, which `simcase.export.read_field_data` reads as it reads
a VTU's FieldData. Both need `simcase[export]` and never overwrite a file. Opening the files in
ParaView has not been checked here: they are read back with meshio and an XML parse.

`simcase.mesh_formats` writes and reads a `meshine.TetMesh` (linear tetrahedra) as an Abaqus input
file or Nastran bulk data, keeping its regions and boundary tags, with the standard library and
NumPy only (no extra):

```python
from simcase.mesh_formats import read_abaqus, read_nastran, write_abaqus, write_nastran

write_abaqus(mesh, "part.inp")      # *NODE, C3D4, an *ELSET per region, an *NSET and *SURFACE per tag
write_nastran(mesh, "part.bdf")     # GRID*, CTETRA (PID = region), CTRIA3 boundary faces (PID per tag)
mesh = read_abaqus("part.inp")      # a TetMesh with outward-wound faces and its interfaces
```

Abaqus coordinates are written exactly; a Nastran 16-character field keeps at least 9 significant
digits (relative error at most 5e-9), and reading and writing the file again gives the same bytes.
The Nastran names are in `$ REGION <pid> <name>` and `$ BOUNDARY <pid> <name>` comment lines;
without them a region or tag is named `pid<n>`. The Abaqus reader also takes sparse numbers,
`GENERATE` sets, `*SURFACE` lines that name an element set and triangle surface elements (`S3`,
`CPS3`, ...) in an element set; `read_abaqus(path, regions=[...])` picks the region sets when sets
overlap. The Nastran reader takes small, large and free field with continuation lines and reals
such as `1.5-3`. A negatively oriented tetrahedron is reordered; other element types (`C3D10`,
`C3D8R`, `CHEXA`, 10-node `CTETRA`, ...), `*INCLUDE`, `*PART`, `*INSTANCE` and Nastran `INCLUDE`
are refused by name. Names must match `[A-Za-z][A-Za-z0-9_]{0,79}` and differ ignoring case.
The files are meshes, not analysis decks: no materials, properties, loads or boundary conditions.
A document can use such a file as its geometry: [`geometry.mesh_file`](mesh_file.md).
The readers warn when flat faces that may stand for a round surface cut off over 2 % of a region
([round surfaces in a mesh file](../galerkin/mesh3d_format.md#round-surfaces-in-a-mesh-file)). MED and CGNS are not offered: meshio needs h5py for them. Exodus II is below.

### Exodus II meshes and reading VTU back

`simcase.mesh_formats.write_exodus(mesh, "part.exo", times=..., point_data=..., cell_data=...)` writes a
`meshine.TetMesh` as Exodus II, with optional scalar nodal and element variables over time, and
`read_exodus(path)` and `read_exodus_variables(path)` read it back. Each region is a `TETRA` element block
(named in `eb_names`). `elem_num_map` keeps the mesh's tetrahedron order, and each boundary tag is a side set
(Exodus TETRA side numbering) and a node set. The file is netCDF-3 (64-bit offset), written and read through
`scipy.io`, so no extra is needed. A netCDF-4/HDF5 or CDF-5 Exodus file is refused by name; convert it first,
e.g. with `nccopy -k 64-bit-offset`. The reader also takes classic netCDF-3, combined `coord` coordinates,
unnamed blocks and side sets (named `block<ID>` and `sideset<ID>`) and `TETRA4`/`TET4` blocks. It reorders a
negatively oriented tetrahedron and refuses other element types (`HEX8`, `TETRA10`, `WEDGE6`, `TRI3`, ...) and
2D files by name. Variables are scalars: write a vector as `name_x`, `name_y`, `name_z`. Write → read → write
gives the same bytes.

The checks against other readers are stored values from VTK 9.5.2's Exodus reader and meshio 5.3.5 with
netCDF4. VTK reads our files as we do (its coordinates are float32, so they match ours rounded to float32).
meshio 5.3 pairs node-set names, and the blocks of element variables, with variables in the order they
appear in the file, not by their number. Our files order variables by size, so meshio gives some node sets
the wrong names and can attach element values to the wrong block; its node-set contents and coordinates match.

`simcase.export.read_vtu(path)` reads a VTU file with the standard library and NumPy (no extra): the points,
the cell blocks (the linear types vertex, line, triangle, quad, tetra, hexahedron, wedge and pyramid), the point
and cell arrays in their stored types, and our `units` and `conventions` FieldData as JSON. It takes ascii,
inline binary and appended (raw or base64) data, UInt32 or UInt64 headers, zlib compression and either byte
order, as VTK and ParaView write them. Other `VTKFile` types, several pieces, LZ4 and LZMA compression,
polygon, polyhedron and quadratic cells, and damaged data are refused by name. Wedges keep VTK's node order;
meshio's own reader reorders them. The VTU fixtures VTK wrote are checked against VTK's stored readings and meshio 5.3.5's. meshio is also read live on the fixtures without an AppendedData section: from CPython 3.13.13 and 3.14.4 (gh-145264) meshio 5.3.5 cannot read appended data, so its readings of every fixture are stored values made on CPython 3.12 (`tests/simcase/reference_values/meshio/`). `simcase.export.write_vtu(data, path)` writes what `read_vtu` read as
`export_fields` writes (meshio, zlib, the FieldData block; needs `simcase[export]`), so an export read and
written again has the same bytes.

### Fatigue life

`results.fatigue` on a `mechanics.transient_thermoelastic3d` or `mechanics.transient3d` document counts the cycles
of the stored stress history in every tetrahedron and gives its Miner sum and the repeats to failure:
[fatigue life](fatigue_life.md).

### Derived values: probes, integrals, fluxes and sections

A document can ask for derived values of its result under `results.derived`: a list of named requests, each
with a `type` of `probe`, `integral`, `average`, `maximum`, `minimum`, `flux` or `section`. Lengths are
quantity strings in any length unit, or numbers in metres.

```json
"results": {
  "save_fields": true,
  "derived": [
    {"name": "T_heater", "type": "probe", "field": "temperature", "points": [["20 mm", "8 mm"]]},
    {"name": "T_plate", "type": "average", "field": "temperature", "regions": ["plate"]},
    {"name": "heater_out", "type": "flux", "field": "heat_flux", "region_boundary": "heater"},
    {"name": "mid", "type": "flux", "field": "heat_flux", "plane": {"point": ["0 m", "4 mm"], "normal": [0, -1]}}
  ]
}
```

After saving, the run evaluates the requests on the saved `fields.npz` and `summary.json`. It writes each
value with its SI unit into `summary.json` under `derived` (an integral's unit is the field's times m^d,
with `/m` cancelled, so the integral of `W/m^3` over a volume is `W`). The `run` command prints them too.
`simcase derive RESULTS requests.json [--json]` evaluates a JSON list of the same requests on a saved
results folder. The MCP server's `simcase_derive` tool runs that command. `simcase.derived.evaluate(path,
requests)` is the Python API: requests in SI, as `simcase.derived.resolve_requests` gives them.

The requests work on every saved layout whose `fields.npz` has `node_coordinates` with `triangles` (3 or 6
nodes) or `tetrahedra` (4 or 10 nodes). A field is a nodal P1/P2 array or a cell array (constant per
element). Regions are the saved `triangle_regions` / `tetrahedron_regions`.

- `probe` (`points`): a nodal field interpolated in the element holding the point (P1 linear, P2 the 6- or
  10-node basis); a cell field gives that element's value. The answer lists the element of each point.
  Tetrahedra are located by galerkin's `coupling.transfer3d.locate`: of the elements holding a point
  (barycentric coordinates ≥ −1e-12), the one the point lies deepest in, then the lowest index. Triangles
  follow the same rule. A point outside the mesh is refused.
- `integral` and `average` over the domain or `regions`: exact for the field as stored. P1 uses the
  element mean; P2 uses the vertex weight −1/20 and edge weight 1/5 on tetrahedra, and the edge weight 1/3
  on triangles; cells use the value times the measure. Field `"1"` gives the measure. A planar 2D result is
  per unit depth (`"per_depth": true`). An axisymmetric result ((r, z) points) is integrated over the full
  revolution with the weight 2πr, using a 7-point degree-5 rule that is exact for P2 times r.
- `maximum` and `minimum`: over the nodal or cell values of the selection, with where (`at`). A P2 field's
  extremum between nodes is not searched.
- `flux` of a vector field. Pick exactly one target:
  - `region_boundary` (outward);
  - `interface` `[a, b]` (from a to b);
  - `exterior` (outward). It can be limited to `regions`, and to the connected exterior surfaces nearest to
    `points`, such as one conductor's surface;
  - `plane` `{point, normal}` (optionally within `regions`).

  Each flat face is integrated exactly. A face lying in a cutting plane counts once: from the element on the
  side the normal points to, or from the only selected element that has it.
- `section` (3D, `plane` and `output`): the plane's cut through the elements, written as VTU next to the
  results (needs `simcase[export]`). P1 fields are cut exactly. A P2 field is cut on the 8 linear
  sub-tetrahedra of each 10-node tetrahedron, so it is exact at the P2 nodes and linear between them.

A vector field needs a `component` (`x`, `y`, `z`, its component names, or `magnitude`) for integrals,
averages and extrema. The magnitude of a nodal vector field is offered only for maxima and minima, because it
is not a polynomial. A transient result's fields are taken at `time_index` (default: the last stored time).

Refused by name: a point outside the mesh, an unknown field, region or interface, a field that is not at the
nodes or cells, complex fields, a scalar field for a flux, a plane that cuts nothing, a `time_index` outside the
stored times, a section of a 2D result, a duplicate request name, and the edge-element and centroid layouts
(cavity, driven guide, modes, eddy current, TM0). Multiphysics documents and documents with
`results.save_fields` false refuse `results.derived`.

Saved results hold no named boundary faces, so a flux through a named side is taken through a region boundary,
an interface, the exterior or a plane. The flux of a cell field such as P1 `heat_flux` or
`electric_flux_density` converges with the mesh but does not equal the summary's nodal-reaction rates on a
given mesh. In the shipped tests, the flux out of a spherical capacitor's core is 20% below the summary
charge at 1 mm elements and 11% below at 0.5 mm.

## The browser UI

`simcase.studio` is the program part of the stack, and it is optional: a model
tree on the left, geometry / mesh / results views in the middle, a properties
panel on the right, a log at the bottom. It edits the same document a script
edits and asks a local server to mesh and run it with the same engine.

```bash
python -m pip install -e "packages/simcase[studio]"  # from the repository root, after the runtime install
                              # (also installs PyAMG through galerkin[amg], except on Linux aarch64, Windows ARM64 and Python 3.15)
simcase-studio                # http://127.0.0.1:8765, opens the browser
simcase-studio --workspace    # experimental model workspace at /workspace
python -m simcase.studio --port 9000 --no-browser
```

Open Studio at `http://127.0.0.1:<port>` or `http://localhost:<port>`: the
server refuses other host names and state-changing requests from other web
pages, and warns when `--host` is not a loopback address. Details are in the
[security notes](../../security.md#browser-studio).

Studio and the `simcase` command start with [one BLAS thread](../../guide/execution-paths.md#blas-threads);
that page says when more help and how to set the number.

The base install stays headless — `fastapi` and `uvicorn` arrive only with the
`studio` extra, so a batch or an HPC user never pulls a web stack to run a
document.

![geometry](geometry.png)
![results](results.png)

- Load an example, open a `.json` from disk, download the edited document.
- Model tree: Domain (with the geometry `length_unit`), Background, shapes (rect / circle /
  polygon, add, reorder, delete), custom materials, Physics, Mesh, Study, Results. Selecting a
  node shows an editable form; lengths are edited as quantity strings with their unit
  (`"1.55 um"`); every edit updates the geometry view and the JSON tab immediately, and the
  validator's coded diagnostics (such as `W-GEOMETRY-SCALE`) show up in the log.
- Materials: physmat's built-ins under their exact names (`physmat:Si`) with their source and
  validity range, plus document-level constant materials (n and k ≥ 0 under exp(−iωt)). Custom
  Sellmeier models can be entered in the JSON tab; their tree/property entries identify the
  model and direct coefficient edits to JSON.
- Generate mesh: meshine through the server, drawn by region, with node and
  triangle counts, minimum angle and mean quality.
- Run (optical models): a background job, then the mode field (selectable study point and mode),
  an n_eff-vs-parameter chart and a group-index table for wavelength sweeps.
  Vector results add a component selector and relative amplitudes; tracked
  sweeps identify branches and display their overlap and group indices. Lossy results show
  Im n_eff (positive is attenuation under exp(−iωt)) and the propagation loss in dB/m.
- JSON tab: edit the document by hand and apply.
- Heat: dedicated views for `thermal.steady2d` and `thermal.transient2d`
  documents. Steady heat shows the result mesh, nodal
  Kelvin and cell heat flux; transient heat adds requested-time selection and
  paged heat-content (H) and quadratic-functional (V) histories. Documents with
  material regions also show region colours and boundaries, a legend, a region
  table and the region under the cursor. See the [steady](thermal_studio.md) and
  [transient](thermal_transient_studio.md) Studio guides.

The original editor is a single HTML file with no build step and no external libraries
(canvas drawing only); a framework can come in when the UI grows. Web rather
than desktop so that any front end shares one UI over the same document format,
runs the same on a laptop or a server, and can reach other services over HTTP.

Not supported: mouse sketching and boolean CAD, a 3D viewer, mechanics forms,
geometry sweeps that regenerate the mesh, user accounts and projects saved on
the server. Studio is a local tool, not an authenticated multi-user service;
keep it off untrusted networks.

### The HTTP API

Used by the page, usable by anything else.

| method | path | purpose |
|---|---|---|
| GET | `/api/examples`, `/api/examples/{name}` | example documents |
| GET | `/api/quantities` | every registry quantity a document writes, with its canonical unit and its unit menu (from `simcase.quantities`), and the length units |
| GET | `/api/providers` | the installed physics providers (`simcase.providers.providers()`): name, version, distribution, protocol, status, error and kind names |
| GET | `/api/materials` | physmat built-ins under their exact `physmat:` names: valid vacuum wavelengths (m), source |
| POST | `/api/materials/preview` | n, k of a `physmat:` material over a vacuum wavelength interval in m, at `point_count` wavelengths (2 to 10,000; default 100; others 422). Its numbers are read from the body's text: NaN or Infinity is 422 *not readable JSON*, and a number longer than 64 characters or with a power of ten outside -300 to 300 is 422 *out of range*, as on the 3D routes. A wavelength written as a string that is not finite (`"inf"`, `"NaN"`, `"1e400"`) is 422 *Input should be a finite number* |
| POST | `/api/validate` | `{doc}` -> `{ok: true, summary, doc, diagnostics}` or `{ok: false, error, diagnostics}` (a headless kind's refusal too: one `E-CONTRACT` at `physics.<name>.type`); `doc` is the document as sent, every number with its written digits |
| POST | `/api/mesh` | `{doc}` -> `node_coordinates` (m) with `field_units`, `display`, triangles, regions, boundary edges, stats, `diagnostics` |
| POST | `/api/run` | `{doc}` -> `{job}`; runs in a background thread. A document whose physics kind returns no optical result (`RunResult` not among `simcase.result_types(doc)`) gets 400 `{detail, code: "E-CONTRACT", path: "physics.<name>.type"}` before a job starts; a kind the Studio 3D run takes is sent to the 3D model page |
| GET | `/api/jobs/{id}` | status, log lines and `step`: the latest progress event of `run(doc, on_event=...)` while an optical job runs (`search_started`, see [From Python](#from-python)), `null` before the first event and once the job is done or failed |
| GET | `/api/jobs/{id}/result` | `effective_index`, `group_index`, `propagation_loss` (the summary's series), `vacuum_wavelength`, fields, `node_coordinates` (m), timings, summary |

Every route that takes a document reads the request's raw bytes with `simcase.reader`:
a duplicate key, `NaN`, `Infinity`, malformed JSON, text that is not UTF-8 and a string with an
escaped unpaired surrogate (`"\ud800"`) are refused with their code (`E-KEY-DUPLICATE`, `E-JSON`;
status 400, and a duplicate key inside the document is a diagnostic of `/api/validate`), a leading
UTF-8 byte order mark is accepted, and a number keeps its written digits, so an unchanged document
comes back byte for byte apart from whitespace and the spelling of string escapes (`"\u00b5"`
comes back as `"µ"`).

The steady and transient heat views use their own capability, validation, run and
result routes; see the [steady](thermal_studio.md) and
[transient](thermal_transient_studio.md) Studio guides.

`simcase.studio` may use only simcase's public API — the names in
`simcase.__all__`, never a module underneath it. A test enforces that. It keeps
the UI a consumer of the engine rather than a part of it, so it can be lifted
back out into its own distribution as a move rather than a rewrite; when the UI
needs something the engine does not export, the engine exports it on purpose.

The [experimental model workspace](workspace.md) is available at `/workspace` on the same server. It uses native JavaScript modules and a separate capability contract; the original optical and heat editors remain available.

The [parameter-fit page](studio_fit.md) at `/fit` fits values of a `thermal.steady2d` or `mechanics.elasticity2d` document to the rows of a CSV file with `simcase.fit` and draws the data, the model, its band and the residuals.

The [sweep page](studio_sweep.md) at `/sweep` solves a multiphysics document at several values of one quantity, as `simcase run` does.

The experimental [geometry lab](geometry_lab.md) at `/geometry-lab` edits the parameters of a version 1 geometry document and draws the exact engine's region complex; it is a separate page and runs no physics. Its experimental [3D view](studio_3d.md) shows a `3d` component of boxes and slab layers, with picking, a faces list and sections.

The read-only [uncertainty page](uncertainty.md#studio) at `/uncertainty` opens an `uncertainty.json` and shows its statistics, the delta method's estimates and the ranking of the inputs, in English or Korean; it runs nothing.

## Self-checks

```bash
# From the repository root after the development install in the repository README.md
python -m pytest -q tests/simcase
node --test tests/simcase/*.cjs   # Studio JavaScript checks
```

Documents round-trip through JSON; malformed documents are rejected with
specific messages; boolean geometry tiles the domain exactly (areas checked);
untouched circles keep their nodes on the true circle; and three documents
run end to end against references: a 220 nm Si slab reproduces refsol's TE0
to 1.5e-3 (P1 discretisation), a step-index fiber reproduces the LP01/LP11
scalar modes to 2e-4, and the scalar Hadley rib comes within 5e-4 of the published
quasi-TE value (the remaining gap is the scalar approximation; the vector rib is
checked to 2e-4 relative and to improve on refinement). Sweeps give
falling n_eff and n_g > n_eff. The heat documents have their own independent
validation reports, linked below.

The studio's endpoints are tested with FastAPI's test client, including a full
run job whose n_eff matches the slab reference; those tests skip when the
`studio` extra is not installed. CI also runs a small model in a real browser
against the installed packages.

## Where this sits

```
simcase.studio ->  edits the document     (optional simcase[studio] extra)
script / CLI  ->  runs the document      simcase.run
                     |-- meshine   geometry -> mesh
                     |-- physmat   material names -> eps(lambda)
                     |-- galerkin  assembly + eigenproblem
                     '-- refsol    references (tests)
```

## Documentation

| Topic | English | 한국어 |
|---|---|---|
| Package overview | [Overview](overview.md) | [한국어](../../locales/ko/pages/packages/simcase/overview.md) |
| Physics providers | [Contract](providers.md) | [한국어](../../locales/ko/pages/packages/simcase/providers.md) |
| MCP server for AI agents | [Guide](mcp_server.md) | [한국어](../../locales/ko/pages/packages/simcase/mcp_server.md) |
| Comparing two meshes | [Guide](comparing_two_meshes.md) | [한국어](../../locales/ko/pages/packages/simcase/comparing_two_meshes.md) |
| Design optimization | [Guide](optimization.md) | [한국어](../../locales/ko/pages/packages/simcase/optimization.md) |
| Uncertainty and sensitivity analysis | [Guide](uncertainty.md) | [한국어](../../locales/ko/pages/packages/simcase/uncertainty.md) |
| Fitting parameters to measured data | [Guide](fit.md) | [한국어](../../locales/ko/pages/packages/simcase/fit.md) |
| Multiphysics documents | [Contract](multiphysics_document.md) | [한국어](../../locales/ko/pages/packages/simcase/multiphysics_document.md) |
| Layer stack and material values for other programs | [Contract](stack.md) | [한국어](../../locales/ko/pages/packages/simcase/stack.md) |
| Contacts without an area in other currents | [Contract](contact_without_area_currents.md) | [한국어](../../locales/ko/pages/packages/simcase/contact_without_area_currents.md) |
| One point of a parametric sweep | [Contract](sweep_point.md) | [한국어](../../locales/ko/pages/packages/simcase/sweep_point.md) |
| Waveguide tutorial | [Analyse your own waveguide](waveguide_tutorial.md) | [한국어](../../locales/ko/pages/packages/simcase/waveguide_tutorial.md) |
| Vector subspace tracking | [Guide](vector_subspace_tracking.md) | [한국어](../../locales/ko/pages/packages/simcase/vector_subspace_tracking.md) |
| Group index of a single study | [Contract](group_index.md) | [한국어](../../locales/ko/pages/packages/simcase/group_index.md) |
| Cavity documents | [Contract](cavity3d.md) | [한국어](../../locales/ko/pages/packages/simcase/cavity3d.md) |
| Driven guide documents | [Contract](em_driven3d.md) | [한국어](../../locales/ko/pages/packages/simcase/em_driven3d.md) |
| Axisymmetric EM documents | [Contract](em_axisymmetric.md) | [한국어](../../locales/ko/pages/packages/simcase/em_axisymmetric.md) |
| 3D induction heating documents | [Contract](em_induction_heating3d.md) | [한국어](../../locales/ko/pages/packages/simcase/em_induction_heating3d.md) |
| 3D magnetostatics and eddy-current documents | [Contract](em_magnetic3d.md) | [한국어](../../locales/ko/pages/packages/simcase/em_magnetic3d.md) |
| 3D transient eddy-current documents | [Contract](em_transient_eddy3d.md) | [한국어](../../locales/ko/pages/packages/simcase/em_transient_eddy3d.md) |
| 3D steady moving-conductor documents | [Contract](em_moving_conductor3d.md) | [한국어](../../locales/ko/pages/packages/simcase/em_moving_conductor3d.md) |
| Porous-media documents | [Contract](porous2d.md) | [한국어](../../locales/ko/pages/packages/simcase/porous2d.md) |
| Thermoelectric documents | [Contract](thermoelectric3d.md) | [한국어](../../locales/ko/pages/packages/simcase/thermoelectric3d.md) |
| Variably saturated flow documents (Richards) | [Contract](richards2d.md) | [한국어](../../locales/ko/pages/packages/simcase/richards2d.md) |
| Mesh check of heat and elasticity documents | [Contract](mesh_check.md) | [한국어](../../locales/ko/pages/packages/simcase/mesh_check.md) |
| Plate and shell documents | [Contract](mechanics_shell.md) | [한국어](../../locales/ko/pages/packages/simcase/mechanics_shell.md) |
| Laminate and failure documents | [Contract](mechanics_laminate.md) | [한국어](../../locales/ko/pages/packages/simcase/mechanics_laminate.md) |
| Plate and shell frequencies and buckling | [Contract](mechanics_shell_modes.md) | [한국어](../../locales/ko/pages/packages/simcase/mechanics_shell_modes.md) |
| Frame documents | [Contract](frame3d.md) | [한국어](../../locales/ko/pages/packages/simcase/frame3d.md) |
| Published problems as documents | [Comparison](verification_documents.md) | [한국어](../../locales/ko/pages/packages/simcase/verification_documents.md) |
| Tracing documents | [Contract](tracing3d.md) | [한국어](../../locales/ko/pages/packages/simcase/tracing3d.md) |
| Large-displacement frame documents | [Contract](frame_large_displacement3d.md) | [한국어](../../locales/ko/pages/packages/simcase/frame_large_displacement3d.md) |
| Large-deflection shell documents | [Contract](shell_large_displacement3d.md) | [한국어](../../locales/ko/pages/packages/simcase/shell_large_displacement3d.md) |
| How close the values of the examples are; values that grow with the mesh | [Comparison](example_accuracy.md) | [한국어](../../locales/ko/pages/packages/simcase/example_accuracy.md) |
| Coupled problems with published answers: current, heat, flow, stress | [Comparison](coupled_problems.md) | [한국어](../../locales/ko/pages/packages/simcase/coupled_problems.md) |
| Published problems: heat, flow, soils, species, contact, impact, fields, devices, frames | [Comparison](published_problems.md) | [한국어](../../locales/ko/pages/packages/simcase/published_problems.md) |
| Steady heat documents | [Contract](thermal_steady2d.md) | [한국어](../../locales/ko/pages/packages/simcase/thermal_steady2d.md) |
| Steady heat validation | [Report](thermal_simcase_independent_validation.md) | [한국어](../../locales/ko/pages/packages/simcase/thermal_simcase_independent_validation.md) |
| Steady boundaries | [Contract](thermal_steady_boundary2d.md) | [한국어](../../locales/ko/pages/packages/simcase/thermal_steady_boundary2d.md) |
| Steady boundary validation | [Report](steady_boundary_independent_validation.md) | [한국어](../../locales/ko/pages/packages/simcase/steady_boundary_independent_validation.md) |
| Heat region documents | [Contract](thermal_regions2d.md) | [한국어](../../locales/ko/pages/packages/simcase/thermal_regions2d.md) |
| Transient heat documents | [Contract](thermal_transient2d.md) | [한국어](../../locales/ko/pages/packages/simcase/thermal_transient2d.md) |
| Phase change documents | [Contract](thermal_phase_change2d.md) | [한국어](../../locales/ko/pages/packages/simcase/thermal_phase_change2d.md) |
| 3D phase change documents | [Contract](thermal_phase_change3d.md) | [한국어](../../locales/ko/pages/packages/simcase/thermal_phase_change3d.md) |
| Species transport documents | [Contract](species_transport2d.md) | [한국어](../../locales/ko/pages/packages/simcase/species_transport2d.md) |
| Thin film documents | [Contract](thin_film2d.md) | [한국어](../../locales/ko/pages/packages/simcase/thin_film2d.md) |
| Compressible flow documents | [Contract](compressible_flow2d.md) | [한국어](../../locales/ko/pages/packages/simcase/compressible_flow2d.md) |
| Conduction and radiation in a medium | [Contract](participating_radiation2d.md) | [한국어](../../locales/ko/pages/packages/simcase/participating_radiation2d.md) |
| Thermoviscous acoustics documents | [Contract](acoustics_thermoviscous2d.md) | [한국어](../../locales/ko/pages/packages/simcase/acoustics_thermoviscous2d.md) |
| Porous absorbers in acoustic documents | [Contract](acoustics_porous_regions.md) | [한국어](../../locales/ko/pages/packages/simcase/acoustics_porous_regions.md) |
| Perforated plates in acoustic documents | [Contract](acoustics_perforated_plates.md) | [한국어](../../locales/ko/pages/packages/simcase/acoustics_perforated_plates.md) |
| Thin screens in acoustic documents | [Contract](acoustic_screens.md) | [한국어](../../locales/ko/pages/packages/simcase/acoustic_screens.md) |
| Acoustic results per one-third octave band | [Contract](acoustic_bands.md) | [한국어](../../locales/ko/pages/packages/simcase/acoustic_bands.md) |
| Steady heat Studio | [Guide](thermal_studio.md) | [한국어](../../locales/ko/pages/packages/simcase/thermal_studio.md) |
| Steady Studio validation | [Report](studio_thermal_independent_validation.md) | [한국어](../../locales/ko/pages/packages/simcase/studio_thermal_independent_validation.md) |
| Transient heat Studio | [Guide](thermal_transient_studio.md) | [한국어](../../locales/ko/pages/packages/simcase/thermal_transient_studio.md) |
| Transient Studio validation | [Report](studio_transient_thermal_independent_validation.md) | [한국어](../../locales/ko/pages/packages/simcase/studio_transient_thermal_independent_validation.md) |

## License

Apache License 2.0 - see [LICENSE](../../../packages/simcase/LICENSE) and [NOTICE](../../../packages/simcase/NOTICE).

Copyright 2026 Yongha Kim (FieldAlgo)
