# simcase — the model document and its headless runner

[Documentation](../../docs/packages/simcase/overview.md)

[Suite documentation](https://github.com/fieldalgo/openphysics/blob/main/docs/README.md)

`simcase` defines a JSON model document and the engine that runs it. A document
holds geometry, materials, physics, mesh settings and the study; one command runs
it through meshine (mesh), physmat (materials) and galerkin (FEM) and writes
results. The browser UI that edits the document is
[an optional subpackage](#the-browser-ui) of the same install; the engine never
depends on it.

```bash
pip install simcase                    # Python 3.12 or later; brings galerkin, meshine and physmat
python -m simcase example soi_strip -o model.json
python -m simcase validate model.json
python -m simcase run model.json                          # -> model_results/
```

The package and CLI are named `simcase`. The JSON version field is `"openphysics": "0.3"`; it is
not an import or distribution name. Format `"0.3"` (values with units, registry
quantity names, a `length_unit` per geometry component, coded diagnostics) is read for heat,
electric conduction and Joule heating, mechanics, waveguide modes (`em.modes2d`) and rectangular
cavities (`em.cavity3d`). No kind reads format 0.2 any more: a 0.2 document is refused by name
(`E-FORMAT`): [document format 0.3](../../docs/packages/simcase/document_format.md). The separate
`openphysics` distribution is the complete product from 0.0.2: it installs the
OpenPhysics packages with Studio and provides the `openphysics` command. Version 0.0.1 of every name was an empty name
reservation. To work on the code, see the
[repository setup](https://github.com/fieldalgo/openphysics/blob/main/README.md). When
installing downloaded files instead, pass their paths to pip together with those of
galerkin, meshine and physmat.

`model_results/` contains `summary.json` (SI values with their units: the vacuum wavelength
and effective index per study point, group index, mesh statistics, timings, diagnostics),
`fields.npz` (node coordinates in metres and mode fields), `results.png` (mesh, mode, sweep),
`log.txt`, and the document as written (`model.json`).

## Supported documents

A document has one physics entry, or several joined by couplings (a
[multiphysics document](../../docs/packages/simcase/multiphysics_document.md)). `python -m simcase example <name>`
prints a supplied example, `-o model.json` writes it to a file as UTF-8 (`>` in Windows PowerShell 5.1 writes
UTF-16, which is refused), and `python -m simcase example --list` lists them. An example marked † needs `meshloom`, the 3D mesher that is built from
source ([which shapes need it](../../docs/capabilities.md#3d-shapes-that-need-meshloom)).

Examples with several physics are [multiphysics documents](../../docs/packages/simcase/multiphysics_document.md). Most of them need nothing more; the five [coupled problems with published answers](../../docs/packages/simcase/coupled_problems.md) do:
`coupled_necked_conductor` †, `coupled_current_heated_rod` †, `coupled_heated_tube` †, `coupled_pressure_tube` †, `coupled_water_cooled_conductor` †.

| Physics type | What it solves | Examples | Contract |
|---|---|---|---|
| `em.modes2d` | 2D waveguide modes with passive absorption, scalar or full vector; single points and wavelength sweeps with mode tracking | `soi_strip`, `slab_te_check`, `fiber`, `hadley_rib`, `hadley_rib_vector`, `vector_slab`, `vector_fiber`, `vector_slab_sweep`, `vector_fiber_subspace_sweep`, `geometry_v1_imprint_rib`, `geometry_v1_soi_strip`, `pml_bent_slab`, `pml_leaky_slab` | This page; [subspace tracking](../../docs/packages/simcase/vector_subspace_tracking.md) |
| `em.cavity3d` | Rectangular-box eigenmodes: vacuum PEC, or lossy box materials and conducting walls with complex frequencies and Q; SI JSON/NPZ output | `cavity_box`, `cavity_lossy_slab`, `gallery_box_cavity` | [Cavity document](../../docs/packages/simcase/cavity3d.md) |
| `em.driven3d` | Driven 3D guide with rectangular TE10 ports on a `3d` component meshed by `mesh.element_size`: the port scattering matrix (exp(−iωt)), element order 1 or 2 | `em_driven3d_dielectric_slab` †, `em_driven3d_inductive_window` †, `em_driven3d_matched_layer` † | [Driven guide document](../../docs/packages/simcase/em_driven3d.md) |
| `em.eddy_current_axisymmetric` | Impedance matrix Z = R − iωL of stranded coils over conducting bodies of revolution on an `axisymmetric` component, at one or several frequencies (exp(−iωt)) | `coil_cylinder_impedance` | [Axisymmetric EM documents](../../docs/packages/simcase/em_axisymmetric.md) |
| `em.tm0_axisymmetric` | TM0 scattering parameters of coaxial and radial ports on an `axisymmetric` component, perfect conductors as voids, an optional open sphere (exp(−iωt)) | `tm0_coax_slab`, `published_tesla_cell` | [Axisymmetric EM documents](../../docs/packages/simcase/em_axisymmetric.md) |
| `em.electrostatics2d` | Electrostatics on the material regions of a `2d` or `axisymmetric` component: conductors at prescribed potentials (key order decides shared corners) in linear dielectrics; the charge on each conductor and the stored energy; P1 | `em_electrostatics_two_layer_capacitor`, `em_electrostatics_coax_axisymmetric`, `published_microstrip`, `em_electrostatics_board_trace` | [2D electrostatics documents](../../docs/packages/simcase/em_electrostatics2d.md) |
| `em.magnetostatics2d` | Linear magnetostatics on the material regions of a `2d` (A_z) or `axisymmetric` (A_phi) component: conductors with total currents, prescribed potentials (flux walls; key order decides shared corners); the energy and each conductor's flux linkage; P1 | `em_magnetostatics_busbar_pair`, `em_magnetostatics_solenoid_axisymmetric`, `published_flat_bars` | [2D magnetostatics documents](../../docs/packages/simcase/em_magnetostatics2d.md) |
| `em.electrostatics3d` | Electrostatics on a `3d` component: conductors at prescribed potentials (exterior faces; key order decides shared nodes) in linear dielectrics; the charge on each conductor, the stored energy and an optional Maxwell capacitance matrix; P1 | `em_electrostatics3d_layered_plate`, `em_electrostatics3d_spherical_capacitor` † | [3D electrostatics documents](../../docs/packages/simcase/em_electrostatics3d.md) |
| `em.electrostatic_actuation2d` | An elastic electrode pulled to a grounded one in one `2d` component: the voltage it survives, whether pull-in or surface ripples end it, and per voltage the displacement, the electric force and the charge; P2 | `em_actuated_beam`, `em_rippling_layer` | [Electrostatic actuation documents](../../docs/packages/simcase/em_electrostatic_actuation2d.md) |
| `em.transient_electroquasistatic2d` | Conduction and polarization together on the material regions of a `2d` or `axisymmetric` component after voltages are applied: the charge where materials meet, the charge each conductor delivers, conduction currents, loss and energy at every instant; P1 | `em_charging_two_layer_insulation` | [2D electroquasistatics documents](../../docs/packages/simcase/em_electroquasistatic2d.md) |
| `em.electroquasistatic2d` | The same at one or more frequencies: currents, loss, the impedance between two conductors with parallel R and C and tan δ, the admittance matrix; no magnetic induction; P1 | `em_lossy_bead_axisymmetric` | [2D electroquasistatics documents](../../docs/packages/simcase/em_electroquasistatic2d.md) |
| `em.transient_electroquasistatic3d` | `em.transient_electroquasistatic2d` on a `3d` component, conductors as in `em.electrostatics3d`: interface charge, delivered charge, conduction currents, loss and energy at every instant; P1, at most 75,000 nodes | `em_charging_layered_plate3d` | [3D electroquasistatics documents](../../docs/packages/simcase/em_electroquasistatic3d.md) |
| `em.electroquasistatic3d` | The same at one or more frequencies: currents, loss, impedance, conductance and capacitance of several conductors; P1, at most 75,000 nodes | `em_electrode_pair3d` † | [3D electroquasistatics documents](../../docs/packages/simcase/em_electroquasistatic3d.md) |
| `em.charged_particles3d` | Charged particles through one `3d` component: an electrostatic field solved from prescribed potentials in the same document, or a uniform one, and a uniform magnetic field; walls stop, reflect or release; paths, arrival counts, times and speeds per boundary; not in Studio | `tracing_electron_gap`, `tracing_proton_cyclotron`, `verification_plate_lens` † | [3D particle and ray tracing](../../docs/packages/simcase/tracing3d.md) |
| `flow.particles3d` | Small spheres with drag through one `3d` component: a Stokes or Navier–Stokes flow solved in the same document, or a uniform one, with gravity, buoyancy and a uniform electric force; walls stop, reflect or release; paths, arrival counts, times and speeds per boundary; not in Studio | `tracing_settling_duct`, `verification_settling_spheres` | [3D particle and ray tracing](../../docs/packages/simcase/tracing3d.md) |
| `em.rays3d` | Light rays of geometrical optics through one `3d` component of regions with a constant real refractive index: refraction, total reflection, mirrors; facet or smoothed surface normals; ray paths, end points and optical path length per boundary; not in Studio | `tracing_glass_ball_rays` †, `verification_ball_lens` † | [3D particle and ray tracing](../../docs/packages/simcase/tracing3d.md) |
| `flow.stokes2d` | Steady creeping (Stokes) flow on the material regions of a `2d` or `axisymmetric` component: prescribed velocities (key order decides shared corners), tractions, a body force; Taylor–Hood P2–P1 | `flow_channel_post`, `flow_pipe_axisymmetric` | [2D flow documents](../../docs/packages/simcase/flow2d.md) |
| `flow.navier_stokes2d` | Steady Navier–Stokes flow on the same documents with `mass_density`: Picard then Newton from the Stokes flow | `flow_lid_cavity`, `flow_pipe_pressure_loss` | [2D flow documents](../../docs/packages/simcase/flow2d.md) |
| `mechanics.plasticity3d` | Small-strain plasticity of one `3d` component along a path of load factors (loading, unloading, reversal), one path for all loads or one for each: J2 (von Mises) with linear hardening, Chaboche or Drucker–Prager, supports, prescribed displacements, traction, gauge pressure and a body force; P1 or ten-node tetrahedra | `plasticity_bar_cycle`, `plasticity_chaboche_cycle`, `plasticity_soil_triaxial`, `plasticity_load_cases` | [3D J2 plasticity documents](../../docs/packages/simcase/mechanics_plasticity3d.md) |
| `mechanics.elasticity3d` | Static stress under loads on one `3d` component, no heat: `"fixed"` and `"roller"` supports, traction, gauge pressure on plane faces, a uniform body force, [bolts, joints, links and springs](../../docs/packages/simcase/mechanics_connections3d.md), P1 tetrahedra | `bolted_plates` †, `elastic_arm3d` | [3D stress under loads](../../docs/packages/simcase/mechanics_elasticity3d.md) |
| `mechanics.hyperelasticity3d` | Static large deformation of one `3d` component of compressible Neo-Hookean, Mooney–Rivlin or Ogden material under dead loads, in load steps: supports, prescribed displacements, nominal traction and a body force; P1 or ten-node tetrahedra | `hyperelastic_block_stretch` | [3D hyperelastic documents](../../docs/packages/simcase/mechanics_hyperelasticity3d.md) |
| `mechanics.contact3d` | Frictionless or Coulomb frictional (along a load path) small-strain contact between the separate bodies of one `3d` component, or of a body and a rigid plane or sphere moved by a translation, with small or large sliding: supports, prescribed displacements, traction, gauge pressure and a body force; mortar, active set or semismooth Newton; P1 | `contact_sphere_on_block`, `sliding_block_on_plane`, `two_blocks_sliding` † | [3D contact documents](../../docs/packages/simcase/mechanics_contact3d.md) |
| `mechanics.finite_strain_plasticity3d` | Finite-strain J2 (von Mises) plasticity of one `3d` component along a path of load factors (F = Fe Fp, logarithmic elastic strain): yield stress and linear isotropic hardening per material, supports, prescribed displacements, dead nominal traction and a body force; ten-node tetrahedra with the mean dilatation by default, curved spherical cavities | `finite_plasticity_bar_stretch`, `finite_plasticity_cavity_block` † | [3D finite-strain plasticity documents](../../docs/packages/simcase/mechanics_finite_plasticity3d.md) |
| `semiconductor.steady2d` | Steady 2D drift–diffusion of one `2d` component (Poisson with electron and hole continuity, Boltzmann statistics, constant mobility per region, SRH and Auger): rect regions of semiconductor and insulator materials (ni, mobilities in cm^2/(V s) or m^2/(V s)), doping per region in 1/cm^3 or 1/m^3 or an erf junction profile, ohmic and gate contacts on sides or side segments, voltage lists for an I–V sweep; meshed by a tensor grid (the engine's box method needs a Delaunay mesh) | `semiconductor_pn_diode`, `semiconductor_mos_capacitor`, `published_silicon_diode` | [2D semiconductor documents](../../docs/packages/simcase/semiconductor2d.md) |
| `mechanics.contact2d` | Frictionless or Coulomb frictional contact of planar elastic bodies (plane stress or strain) on one `2d` component, between separate bodies or against a rigid line or cylinder, with small or large sliding along a load path (load factors and rigid translations): prescribed displacements, traction and a body force; mortar, active set; P1 | `contact_cylinder_on_block`, `sliding_cylinder_on_block`, `published_pressed_cylinders`, `published_roller_on_block` | [2D contact documents](../../docs/packages/simcase/mechanics_contact2d.md) |
| `mechanics.explicit_dynamics3d` | Explicit finite-strain dynamics of one `3d` component (central difference, lumped mass, P1 tetrahedra; Neo-Hookean, Mooney–Rivlin or Ogden): E, ν and ρ per material, initial velocity and displacement by region, supports, prescribed displacement and velocity with constant, sine or table drives, tractions and body force scaled by a drive, mass-proportional damping, rigid planes and spheres with friction that can move; the stable step, step count and cost are estimated before the run, and the energy balance and penetration are checked after it | `explicit_bar_impact`, `explicit_sphere_indentation`, `explicit_taylor_bar` †, `published_taylor_cylinder` † | [3D explicit dynamics documents](../../docs/packages/simcase/mechanics_explicit3d.md) |
| `mechanics.phase_field_fracture2d` | Quasi-static phase-field brittle fracture of one `2d` component along a path of load factors: AT1 or AT2, a tension–compression split, the length scale and the toughness with no default, prescribed displacements and traction, straight initial cracks; damage, displacement, reactions per boundary and energies at every step | `phase_field_edge_crack` | [Phase-field fracture documents](../../docs/packages/simcase/mechanics_phase_field_fracture2d.md) |
| `mechanics.laminate_damage2d` | Experimental: a flat laminate with any outline and holes, pulled in its plane by one side until it breaks; a fracture energy per failure mode, cooling, symmetry; force along the path, first damage, damage per ply | `laminate_damage_strip`, `laminate_damage_open_hole` | [Laminate damage](../../docs/packages/simcase/mechanics_laminate_damage2d.md) |
| `mechanics.phase_field_fracture3d` | Quasi-static phase-field brittle fracture of one `3d` component along a path of load factors: AT1 or AT2, a tension–compression split, the length scale and the toughness with no default, supports, prescribed displacements and traction, planar polygon initial cracks; the saved size and the run cost are estimated before the solve; damage, displacement, reactions per boundary and energies at every step | `phase_field_edge_crack3d` | [3D phase-field fracture documents](../../docs/packages/simcase/mechanics_phase_field_fracture3d.md) |
| `mechanics.plate2d` | Static plate on a rectangle document: an isotropic Reissner–Mindlin plate, or a laminate of isotropic and orthotropic plies (stretching–bending coupling, uniform temperatures); clamped or simply supported sides, uniform pressure, point forces at grid vertices; failure criteria for the plies | `plate_mindlin_square`, `plate_angle_ply_clamped`, `plate_laminate_reserve`, `plate_shelf_two_supports` | [Plates and shells](../../docs/packages/simcase/mechanics_shell.md), [laminates](../../docs/packages/simcase/mechanics_laminate.md) |
| `mechanics.shell3d` | Static shell whose mid-surface is a rectangle mapped onto a plane, a cylinder or a sphere (flat facets): isotropic, or laminated with a material axis; held components per side, uniform pressure and traction, point forces; failure criteria for the plies and a ply-discount study | `shell_scordelis_lo_roof`, `shell_cross_ply_panel`, `shell_laminate_cylinder`, `shell_ply_discount_panel` | [Plates and shells](../../docs/packages/simcase/mechanics_shell.md), [laminates](../../docs/packages/simcase/mechanics_laminate.md) |
| `mechanics.shell_large_displacement3d` | The path of the same shells under large displacements and rotations, through buckling and snap-through: loads or held values that grow, by arc length or at given load factors, with an optional imperfection; limit points, bifurcations and stability of every state (elastic material) | `shell_roof_snap_through` | [Shells with large deflection](../../docs/packages/simcase/shell_large_displacement3d.md) |
| `mechanics.plate_modes2d` | Lowest natural frequencies of the same plates; a density for every ply | `plate_modes_square` | [Frequencies and buckling](../../docs/packages/simcase/mechanics_shell_modes.md) |
| `mechanics.plate_buckling2d` | Linear buckling load factors of the same plates under a uniform in-plane force, and whether the reversed force buckles them earlier | `plate_shear_buckling`, `verification_plate_shear_buckling` | [Frequencies and buckling](../../docs/packages/simcase/mechanics_shell_modes.md) |
| `mechanics.shell_modes3d` | Lowest natural frequencies of the same shells | `shell_modes_panel` | [Frequencies and buckling](../../docs/packages/simcase/mechanics_shell_modes.md) |
| `mechanics.shell_buckling3d` | Linear buckling load factors of the same shells about the static state of their loads (pressure of fixed direction, traction, point and edge forces) | `shell_cylinder_buckling`, `verification_long_cylinder_buckling` | [Frequencies and buckling](../../docs/packages/simcase/mechanics_shell_modes.md) |
| `mechanics.frame3d` | Linear static 3D frame of straight members (a frame geometry block of named nodes, sections and members): Timoshenko beams and truss bars, end releases, held and prescribed components, nodal forces and moments, line loads in local or global axes, gravity, temperature loads; deflection along members, section forces, exact largest bending stress, reactions | `frame_cantilever_tip_load`, `frame_portal_lateral_load`, `published_portal_frame` | [3D frames](../../docs/packages/simcase/frame3d.md) |
| `mechanics.frame_modes3d` | Natural frequencies of the same frames (consistent mass) | `frame_beam_modes` | [3D frames](../../docs/packages/simcase/frame3d.md) |
| `mechanics.frame_buckling3d` | Linear buckling load factors of the same frames about the static state of their loads | `frame_column_buckling`, `published_hinged_column`, `published_l_frame`, `published_sway_frame` | [3D frames](../../docs/packages/simcase/frame3d.md) |
| `mechanics.frame_large_displacement3d` | The static path of the same frames under large displacements and rotations (dead nodal forces, fixed-axis moments in planar frames), by load control or arc length; limit points and bifurcations, a stopped path kept with E-PATH-STOPPED, the largest fibre stress (elastic material) | `frame_lee_large_displacement` | [Large-displacement frames](../../docs/packages/simcase/frame_large_displacement3d.md) |
| `mechanics.response_spectrum3d` | Peak displacement, stress, reaction and base shear of one supported `3d` component shaken at its supports, from a design response spectrum: the lowest modes combined by SRSS or CQC, with an optional missing-mass correction; P1 tetrahedra | `response_spectrum_cantilever` † | [Response spectrum](../../docs/packages/simcase/mechanics_response_spectrum3d.md) |
| `mechanics.random_vibration3d` | RMS displacement, acceleration and stress of one supported `3d` component shaken at its supports by a random acceleration density, and the response densities at named nodes; modal superposition, P1 tetrahedra | `random_vibration_cantilever` † | [Random vibration](../../docs/packages/simcase/mechanics_random_vibration3d.md) |
| `mechanics.vibroacoustic_exterior3d` | The vibration of one solid `3d` component in an unbounded fluid and the sound it radiates or scatters, at 1 to 100 frequencies: only the solid is meshed, loads and an incident plane wave, optional supports, surface and field pressure, radiated power and sound power level, P1 or P2 tetrahedra | `vibrating_block_in_water` | [Solid in an unbounded fluid](../../docs/packages/simcase/mechanics_vibroacoustic_exterior3d.md) |
| `mechanics.modes3d` | The lowest natural frequencies and mass-normalized mode shapes of one supported `3d` component: E, ν and density per material, `"fixed"` and `"roller"` supports, [links, springs and point masses](../../docs/packages/simcase/mechanics_connections3d.md), 1 to 100 modes, P1 tetrahedra | `motor_bracket_modes` †, `modes_arm3d` | [3D natural frequencies](../../docs/packages/simcase/mechanics_modes3d.md) |
| `mechanics.prestressed_modes3d` | Lowest natural frequencies of one supported `3d` component under the stress of static loads or a steady temperature field; its own supports for the static solve, P1 or P2 tetrahedra | `prestressed_modes_tension_bar`, `verification_tensioned_microbeam` | [Frequencies under static load](../../docs/packages/simcase/mechanics_prestressed_modes3d.md) |
| `mechanics.prestressed_harmonic3d` | Harmonic response of one supported `3d` component under the stress of static loads or a steady temperature field: a constant and a harmonic set of loads, Rayleigh damping, P1 or P2 tetrahedra | `prestressed_harmonic_tension_bar` | [Harmonic response under static load](../../docs/packages/simcase/mechanics_prestressed_harmonic3d.md) |
| `mechanics.rotating_modes3d` | Frequencies, growth rates and whirl of one supported `3d` component that spins at 1 to 100 speeds, its critical speeds, and mode shapes at one speed; the static shape at small or large displacements, P1 or P2 tetrahedra | `rotating_overhung_rotor`, `rotating_blade_oblique`, `verification_rotating_blade_edgewise`, `verification_rotating_blade_flapwise` | [Spinning components](../../docs/packages/simcase/mechanics_rotating_modes3d.md) |
| `mechanics.cyclic_modes3d` | Natural frequencies of a wheel of N equal sectors from the mesh of one, by harmonic index, at rest and at 1 to 100 speeds, under loads and a temperature rise that repeat in every sector; the sector is extruded in layers, P1 or P2 tetrahedra | `cyclic_fan_modes`, `cyclic_heated_ring_modes` | [A wheel from one sector](../../docs/packages/simcase/mechanics_cyclic3d.md) |
| `mechanics.cyclic_elasticity3d` | Static displacement and stress of a wheel of N equal sectors from the mesh of one: centrifugal force, loads alike in every sector and loads that differ between them, such as a force on one blade or the weight across the axis; P1 or P2 tetrahedra | `cyclic_fan_blade_force` | [A wheel from one sector](../../docs/packages/simcase/mechanics_cyclic3d.md#static-loads) |
| `mechanics.transient_thermoelastic3d` | Transient heat on one `3d` component (the keys of `thermal.transient3d`), then quasi-static thermal stress at every study time on the same mesh, one factorization: `"fixed"` and `"roller"` supports, no loads, P1 tetrahedra; the [fatigue life](../../docs/packages/simcase/fatigue_life.md) of the cycle on request | `fatigue_power_cycle` † | [3D transient thermal stress](../../docs/packages/simcase/mechanics_transient_thermoelastic3d.md) |
| `mechanics.topology2d` | Minimum-compliance topology optimization of one solid material in one `2d` component, plane stress or strain, with void features: SIMP, a density filter of physical radius and the optimality-criteria update, supports by component, traction and a body force, a volume fraction; per metre of depth, P1 | `topology_cantilever2d` | [2D topology optimization](../../docs/packages/simcase/mechanics_topology2d.md) |
| `mechanics.cohesive2d` | Cohesive-zone delamination of the interface between two regions of one `2d` component, plane stress or strain: a bilinear mixed-mode law (strengths, G_Ic, G_IIc), initial cracks along the interface, supports by component, load and control patterns on boundaries, a path of controlled displacements with unloading; force, damage and energies per step, per metre of depth, P1 | `cohesive_double_cantilever_beam` | [2D delamination](../../docs/packages/simcase/mechanics_cohesive2d.md) |
| `mechanics.cohesive3d` | Cohesive-zone delamination of the interface between two layers of one `3d` component: the same law, initial cracks as pairs of regions, `fixed` and `roller` supports, load and control patterns on boundaries, a path of controlled displacements with unloading; force, damage, areas and energies per step, the delaminated length in strips across the width; ten-node tetrahedra | `cohesive3d_double_cantilever_beam` †, `cohesive3d_end_loaded_split` †, `verification_peeled_beam` † | [3D delamination](../../docs/packages/simcase/mechanics_cohesive3d.md) |
| `mechanics.crack3d` | J, K_I, K_II and K_III along the front of one planar crack in a box of one isotropic material: a surface or embedded ellipse (also half or a quarter of it by symmetry planes) or a crack across the whole width; the mesh is made by the run, `"fixed"` and `"roller"` supports, traction and gauge pressure; Newman and Raju's equation beside K_I within its range; P2 tetrahedra | `surface_crack_plate`, `verification_surface_crack_half_circle`, `verification_surface_crack_semi_ellipse` | [Crack in a box](../../docs/packages/simcase/mechanics_crack3d.md) |
| `mechanics.homogenization2d` | Effective plane stiffness (3 × 3) of a periodic unit cell drawn as a `2d` component of material regions, plane strain or stress: the whole cell or its mirrored quarter; P1 | `homogenization_fiber_composite` | [Homogenization documents](../../docs/packages/simcase/homogenization.md) |
| `mechanics.homogenization3d` | Effective stiffness (6 × 6) of a periodic `3d` cell or its mirrored octant; P1 tetrahedra | `homogenization_layer_stack` | [Homogenization documents](../../docs/packages/simcase/homogenization.md) |
| `thermal.homogenization2d` | Effective in-plane conductivity (2 × 2) of the same `2d` cells, one constant k per material | `homogenization_via_sheet` | [Homogenization documents](../../docs/packages/simcase/homogenization.md) |
| `thermal.homogenization3d` | Effective conductivity (3 × 3) of the same `3d` cells | `homogenization_copper_via3d` † | [Homogenization documents](../../docs/packages/simcase/homogenization.md) |
| `flow.stokes3d` | Steady creeping (Stokes) flow in one `3d` component: prescribed velocities (key order decides shared edges), tractions, a body force; Taylor–Hood P2–P1 tetrahedra, direct solve | `flow_duct_stokes3d` | [3D flow documents](../../docs/packages/simcase/flow3d.md) |
| `flow.navier_stokes3d` | Steady Navier–Stokes flow on the same documents with `mass_density`: Picard then Newton from the Stokes flow | `flow_duct_navier_stokes3d`, `flow_duct_navier_stokes3d_gmres` | [3D flow documents](../../docs/packages/simcase/flow3d.md) |
| `thermal.conjugate2d` | Steady conjugate heat on 2D material regions: the flow of the fluid regions (Stokes or Navier–Stokes, in the same document), then the temperature of fluid and solids, one way; constant properties, laminar, no buoyancy | `conjugate_chip_channel`, `published_conjugate_channel` | [Conjugate heat documents](../../docs/packages/simcase/conjugate_heat.md) |
| `thermal.transient_conjugate2d` | 2D conjugate heat in time: the flow of the fluid regions once, steady, then the temperature of fluid and solids from an initial temperature at the given times; constant properties, laminar, no buoyancy | `transient_conjugate_channel` | [Transient conjugate heat](../../docs/packages/simcase/transient_conjugate_heat.md) |
| `thermal.conjugate3d` | The same in one `3d` component (Taylor–Hood flow, P1 or P2 temperature, direct solves) | `conjugate_block_duct3d` †, `published_conjugate_square_duct` † | [Conjugate heat documents](../../docs/packages/simcase/conjugate_heat.md) |
| `thermal.buoyant2d` | Steady laminar natural convection (Boussinesq) on 2D material regions: the flow of the fluid regions and the temperature of fluid and solids solved together, with gravity continuation; separate fluid parts (double glazing) each keep their own pressure level | `buoyant_cavity`, `buoyant_double_glazing`, `published_thick_wall_cavity` | [Buoyant flow documents](../../docs/packages/simcase/buoyant_flow.md) |
| `thermal.buoyant3d` | The same in one `3d` component (the route of `thermal.conjugate3d`), heat rates in W; the solver chosen by size (sparse LU up to the engine's 68,981 unknowns, GMRES with PyAMG above it up to 154,457) | `buoyant_cube3d`, `buoyant_double_glazing3d` | [Natural convection in 3D documents](../../docs/packages/simcase/buoyant_flow3d.md) |
| `thermal.transient_buoyant2d` | Laminar natural convection (Boussinesq) in time on 2D material regions: the start-up from rest with uniform BDF2 steps, temperature and source tables per study time, fields at chosen instants, series and probes at every step | `transient_buoyant_cavity`, `transient_buoyant_glazing_warmup` | [Transient buoyant flow documents](../../docs/packages/simcase/transient_buoyant_flow.md) |
| `thermal.low_mach_buoyant2d` | Steady laminar natural convection of an ideal gas with large temperature differences in closed 2D regions: density P/(R T), the pressure a sealed gas reaches, solids conduct | `low_mach_hot_wall_gap` | [Gas with large temperature differences](../../docs/packages/simcase/low_mach_buoyant_flow.md) |
| `thermal.state_space3d` | A small state-space model of heat conduction in a `3d` component, with named inputs and outputs: a NumPy archive, a MATLAB file or an FMU instead of a field | `state_space_chip_plate` | [State-space models from documents](../../docs/packages/simcase/state_space3d.md) |
| `mechanics.state_space3d` | A small state-space model of the vibrations of a `3d` component, with rigid interfaces, named inputs and outputs and the frequency you need | `state_space_arm` | [State-space models from documents](../../docs/packages/simcase/state_space3d.md) |
| `flow.transient_navier_stokes2d` | Transient Navier–Stokes flow on the documents of `flow.navier_stokes2d` (planar): a transient study, an initial velocity, boundary values as time tables; BDF2 with Newton steps; per-boundary flow rate and wall force histories | `transient_channel_startup`, `published_square_cylinder_shedding` | [Transient flow documents](../../docs/packages/simcase/transient_flow.md) |
| `flow.transient_navier_stokes3d` | The same in a `3d` component, on the documents of `flow.navier_stokes3d` | `transient_duct_startup3d`, `published_duct_startup` | [Transient flow documents](../../docs/packages/simcase/transient_flow.md) |
| `fsi.steady2d` | Steady fluid–structure interaction of one `2d` component: the solid regions named, a St. Venant–Kirchhoff solid in plane strain and Navier–Stokes on a moving fluid mesh, prescribed velocities and displacements, displacement probes, fluid forces, coupling counts | `fsi_flap_steady` | [Fluid–structure documents](../../docs/packages/simcase/fsi2d.md) |
| `fsi.transient2d` | The same documents in time: started at rest, prescribed velocities as time tables, the solid's density and body force, energy and interface-power histories, the interface-power check | `fsi_flap_startup` | [Fluid–structure documents](../../docs/packages/simcase/fsi2d.md) |
| `flow.richards2d` | 2D variably saturated flow in soils (Richards equation), steady or transient, per metre of depth: van Genuchten–Mualem and Gardner soils per region, gravity_direction, prescribed heads, inward fluxes and rain (mm/h along gravity), free drainage and seepage faces, a switching atmospheric boundary (rain and evaporation with ponding and evaporation limits) and water levels, an initial head or water table, dissolved solutes (a `solute` block); the water balance per step, infiltration and front warnings; not in Studio | `richards_rain_ditch`, `richards_dam_rain`, `richards_column_salt`, `published_water_table_recharge` | [Variably saturated flow](../../docs/packages/simcase/richards2d.md) |
| `flow.compressible2d` | Compressible inviscid flow (Euler) of one ideal gas on 2D material regions: cell averages per triangle, every boundary in one of supersonic or subsonic inflow and outflow, slip wall or periodic; misused in- and outflow conditions refused or warned by name; marched to an end time or transient; the predicted cost before the first step (headless) | `compressible_wedge_oblique_shock`, `compressible_cone_taylor_maccoll`, `compressible_conical_nozzle` | [Compressible flow](../../docs/packages/simcase/compressible_flow2d.md) |
| `flow.mhd_duct2d` | Fully developed flow of a liquid metal along a duct whose section is one `2d` component, in a uniform magnetic field: pressure gradient or flow rate, thin, solid or perfectly conducting walls, symmetry sides; Hartmann number, powers, cells across the layers | `mhd_duct_lithium_hunt`, `mhd_duct_thick_walls` | [Liquid-metal documents](../../docs/packages/simcase/mhd2d.md) |
| `flow.mhd2d` | Steady plane flow of a liquid metal, with or without inertia, in a uniform magnetic field in the plane or normal to it: electrodes, thin conducting walls, spanwise electric field | `mhd_channel_brake2d`, `mhd_pump2d` | [Liquid-metal documents](../../docs/packages/simcase/mhd2d.md) |
| `flow.mhd3d` | Steady 3D flow of a liquid metal through a box-shaped duct, in a uniform field or through the end of a magnet, with or without inertia: pressure drop with its developed and its 3D part, thin conducting walls, electrodes, half and quarter models; makes its own grid from the Hartmann number | `mhd_magnet_exit3d`, `mhd_magnet_entry3d` | [3D liquid-metal duct](../../docs/packages/simcase/mhd3d.md) |
| `thermal.mhd_duct2d` | Temperature of a liquid metal along a duct in a uniform magnetic field: far from the inlet, from the inlet on, or with buoyancy in a vertical duct; wall heat fluxes, walls of one or of given temperature, sources and the flow's own heat; Nusselt numbers, developed length, critical heating | `mhd_duct_heat_side_wall`, `mhd_duct_heat_entry`, `mhd_duct_heat_upward` | [Heat in liquid-metal ducts](../../docs/packages/simcase/mhd_duct_heat2d.md) |
| `mechanics.elastohydrodynamic_contact` | The oil film of a ball, roller or gear contact: two bodies by their radii, load, surface speeds and an oil from its data sheet at a temperature; film, pressure, smallest film over roughness; with heat, the friction and temperatures of a line contact | `ehl_ball_on_race`, `ehl_roller_on_flat`, `ehl_sliding_rollers` | [Lubricated contact documents](../../docs/packages/simcase/elastohydrodynamic_contact.md) |
| `electric.steady2d` | Homogeneous rectangle steady conduction | `electric_rectangle` | [JSON/CLI](../../docs/packages/simcase/electric_joule.md) |
| `joule.steady2d` | Constant-property steady Joule heating | `joule_rectangle` | [JSON/CLI](../../docs/packages/simcase/electric_joule.md) |
| `joule.temperature2d` | Temperature-dependent steady Joule heating | `joule_temperature` | [JSON/CLI](../../docs/packages/simcase/electric_joule.md) |
| `joule.temperature2d` with regions | Temperature-dependent steady Joule heating with named material regions (a constant or `linear_resistivity` electrical conductivity per material) | `joule_temperature_regions` | [Region documents](../../docs/packages/simcase/electric_joule.md#material-regions-temperature-dependent-joule-heating) |
| `electric.steady3d` | Steady DC conduction on one `3d` component, the conduction of `joule.steady3d` without its heat solve: one constant σ per material, fixed potentials; terminal currents, resistance and Joule power density | `electric_strip3d` | [3D electric conduction](../../docs/packages/simcase/electric_steady3d.md) |
| `joule.steady3d` | Steady DC conduction, then steady heat from J·E on the same mesh of one `3d` component: one-way coupling, one constant σ per material, fixed potentials and temperatures, inward flux and convection | `joule_strip3d`, `published_current_heated_wire` † | [3D Joule heating](../../docs/packages/simcase/joule_steady3d.md) |
| `joule.transient3d` | The same in time (backward Euler), heated while the voltage is on, with a conductivity that may depend on the temperature | `joule_strip_warmup3d` | [Transient 3D Joule heating](../../docs/packages/simcase/joule_transient3d.md) |
| `thermoelectric.steady3d` | DC conduction and heat conduction solved together on one `3d` component, with the Seebeck, Peltier and Thomson effects: σ, k and S as constants or temperature tables, fixed potentials, terminal currents, one external resistor and contact resistance between regions | `thermoelectric_contact_cooling`, `thermoelectric_couple_cooler` †, `thermoelectric_generator_leg`, `verification_thermoelectric_generator` † | [Thermoelectric devices](../../docs/packages/simcase/thermoelectric3d.md) |
| `thermoelectric.transient3d` | The same in time (backward Euler), with stepped currents (pulsed cooling) | `thermoelectric_pulse_cooling`, `verification_peltier_pulse` | [Thermoelectric devices](../../docs/packages/simcase/thermoelectric3d.md) |
| `em.induction_heating3d` | Steady induction heating of one `3d` component: stranded solenoid coils drive 3D eddy currents (lowest-order Nédélec), whose time-averaged loss heats the same mesh, one way; constant σ, μr and k per material, fixed temperatures, inward flux and convection | `induction_rod_in_solenoid` † | [3D induction heating](../../docs/packages/simcase/em_induction_heating3d.md) |
| `piezoelectric.modes3d` | Resonance and antiresonance of one `3d` piezoelectric component: the natural frequencies with a terminal electrode shorted (`f_r`) and open (`f_a`), paired by index and checked by the MAC of their shapes, with the effective coupling `k_eff` of each pair; lossless, P1 or P2 tetrahedra | `piezo_thickness_resonator` | [Piezoelectric modes](../../docs/packages/simcase/piezoelectric_modes3d.md) |
| `piezoelectric.harmonic3d` | Lossless harmonic response of one `3d` piezoelectric component at 1 to 1000 frequencies: complex displacement, potential and reaction amplitudes, electrode charges, and the admittance and impedance of one driven electrode; the engine's refusal at an undamped resonance is reported at the frequency; P1 or P2 tetrahedra | `piezo_thickness_admittance` | [Piezoelectric harmonic response](../../docs/packages/simcase/piezoelectric_harmonic3d.md) |
| `em.magnetostatics3d` | 3D magnetostatics of one `3d` component (lowest-order Nédélec): stranded solenoid coils and solid conductors between flux-wall terminals at DC currents; linear μr, Frohlich or tabulated B-H curves (one port) or linear permanent magnets; B, H, energy, flux linkage and the inductance matrix | `magnetostatics_iron_rod_in_solenoid` † | [3D magnetostatics and eddy currents](../../docs/packages/simcase/em_magnetic3d.md) |
| `em.eddy_current3d` | Time-harmonic 3D eddy currents of one `3d` component at one frequency: the same coils and conductors at real current amplitudes, constant σ and μr per material; σE, B, the loss density and the port impedance R − iωL | `eddy_current_coaxial_line` † | [3D magnetostatics and eddy currents](../../docs/packages/simcase/em_magnetic3d.md) |
| `mechanics.elasticity2d` | Static linear elasticity of a homogeneous rectangle: plane stress or strain, side displacement components, Cartesian side tractions, constant body force | `elastic_plate` | [JSON/CLI](../../docs/packages/simcase/mechanics2d.md) |
| `mechanics.thermoelastic2d` | Steady heat with side-constant boundary data, then thermal stress on the same mesh with total side tractions | `thermoelastic_bar` | [JSON/CLI](../../docs/packages/simcase/mechanics2d.md) |
| `mechanics.elasticity2d` with regions | Static linear elasticity with named material regions (E and ν from the materials table) and the boundary names of region heat: displacements, Cartesian tractions and gauge pressures | `elastic_regions` | [Region documents](../../docs/packages/simcase/mechanics2d.md#material-regions-and-named-boundaries) |
| `mechanics.thermoelastic2d` with regions | Region heat, then thermal stress with per-material E, ν and α on the same mesh | `thermoelastic_regions` | [Region documents](../../docs/packages/simcase/mechanics2d.md#material-regions-and-named-boundaries) |
| `mechanics.thermoelastic3d` | Steady heat on one `3d` component, then linear thermal stress on the same mesh: `"fixed"` and `"roller"` supports, no loads, P1 tetrahedra, size-limited direct solve | `thermoelastic_bimetal3d`, `circuit_board_cooling` | [3D thermal stress](../../docs/packages/simcase/mechanics_thermoelastic3d.md) |
| `thermal.steady2d` | Steady homogeneous rectangular heat: side Dirichlet, insulation, constant outward flux and convection | `thermal_slab`, `thermal_mixed`, `thermal_boundary`, `verification_radiating_bar`, `layered_wall` | [Steady heat](../../docs/packages/simcase/thermal_steady2d.md), [boundaries](../../docs/packages/simcase/thermal_steady_boundary2d.md) |
| `thermal.steady2d` with regions | Steady heat with named material regions: shapes over a background, a materials table, a mesh that follows region boundaries | `thermal_regions` | [Region documents](../../docs/packages/simcase/thermal_regions2d.md) |
| `thermal.transient2d` | Transient homogeneous rectangular heat: backward Euler, explicit times, constant or sampled side Dirichlet, insulation, constant outward flux and convection | `transient_thermal_uniform`, `transient_thermal_boundary`, `gallery_heated_plate` | [Transient heat](../../docs/packages/simcase/thermal_transient2d.md) |
| `thermal.transient2d` with regions | Transient heat with named material regions, per-material conductivity and heat capacity | `transient_thermal_regions` | [Region documents](../../docs/packages/simcase/thermal_regions2d.md) |
| `species.transport2d` | Diluted species with mass-action reactions on material regions: diffusion per species, a constant velocity or a Stokes/Navier–Stokes flow the document solves first (one way), rate constants whose units are checked against each reaction's order, surface reactions, mass transfer and fluxes; steady or TR-BDF2; balances per species (headless) | `species_tubular_reactor`, `species_channel_stokes_reactor`, `published_absorbing_channel`, `published_hires`, `published_pollu` | [Species transport](../../docs/packages/simcase/species_transport2d.md) |
| `flow.thin_film2d` | A thin film by the Reynolds equation: oil with cavitation (mass-conserving by default), steady gas with slip, or the gas squeezed under a vibrating plate; uniform, stepped, linear or journal gap; load, friction, side flow, attitude angle and Sommerfeld number, stiffness and damping of a squeezed film (headless) | `thin_film_journal_bearing`, `thin_film_thrust_pad`, `thin_film_squeezed_plate`, `published_journal_bearing` |
| `thermal.participating_radiation2d` | Steady conduction with grey radiation in an absorbing, emitting and scattering medium on material regions: P1 or discrete ordinates, an emissivity per wall, symmetry lines; net radiation per wall and energy balances (headless) | `participating_gas_slab`, `participating_furnace_square`, `participating_fibrous_insulation` | [Conduction and radiation in a medium](../../docs/packages/simcase/participating_radiation2d.md) |
| `acoustics.thermoviscous2d` | Sound in one gas with viscous and thermal wall losses, `2d` or `axisymmetric`: the full linearised equations or a boundary-layer wall condition per frequency; losses, impedance and transmission loss, with a warning when the walls are not resolved; porous absorbers in regions and perforated plates (headless) | `thermoviscous_slit`, `thermoviscous_microphone_gap`, `thermoviscous_resonator`, `porous_lined_duct`, `perforated_absorber`, `perforated_lined_duct`, `screen_absorber`, `bonded_film_absorber`, `thermoviscous_muffler` | [Thermoviscous acoustics](../../docs/packages/simcase/acoustics_thermoviscous2d.md) |
| `thermal.phase_change2d` | Melting and freezing by the enthalpy method: one material on a rectangle, or material regions where melting materials sit beside inert solids; solid and liquid k and c, latent heat, a melting temperature or a mushy range; liquid fraction, latent and sensible heat per region (headless) | `phase_change_neumann_strip`, `phase_change_paraffin_in_aluminium`, `published_freezing_square` | [Phase change](../../docs/packages/simcase/thermal_phase_change2d.md) |
| `thermal.phase_change3d` | Melting and freezing by the enthalpy method on one `3d` component: melting and inert regions, the geometry and boundaries of `thermal.transient3d`, a wall temperature per study time, constant flux, convection, radiation and source; liquid fraction, latent and sensible heat and melted volume per region (headless) | — | [3D phase change](../../docs/packages/simcase/thermal_phase_change3d.md) |
| `thermal.steady3d` | Steady heat on one `3d` component of a version 1 geometry block: fixed temperatures and volumetric sources, other outer faces insulated | `thermal_chip_stack3d` | [3D steady heat](../../docs/packages/simcase/thermal_steady3d.md) |
| `thermal.transient3d` | Transient heat on one `3d` component: P1 tetrahedra, backward Euler, explicit times, constant fixed temperatures equal to the uniform initial temperature, inward flux, convection, a volumetric source with an optional on/off window | `thermal_chip_warmup3d` | [3D transient heat](../../docs/packages/simcase/thermal_transient3d.md) |
| `em.transient_eddy2d` | Linear eddy currents in the time domain from rest on the material regions of a `2d` (A_z, solid conductors driven by current or field) or `axisymmetric` (A_phi, stranded coils driven by current or voltage) component: constant, sine or table drives, flux walls, BDF2 or backward Euler; potentials, B, J, currents, drives, loss and energy per instant; P1; not in Studio | `transient_eddy_busbar_pair`, `transient_eddy_coil_over_plate`, `transient_eddy_capacitor_discharge`, `published_slot_conductor` | [2D transient eddy currents](../../docs/packages/simcase/em_transient_eddy2d.md) |
| `em.rotating_machine2d` | A 2D machine with a turning rotor over an axial length: a machine geometry block (a rotor disk and a stator annulus of layers split by angle into sectors, meeting on a sliding circle), linear iron and magnets, windings driven by current or voltage, solid conductors, the rotor speed on the pitch grid; torque (Arkkio), flux linkages, voltages, loss and energy per instant; P1 | `machine_slotless_4pole` | [2D rotating machines](../../docs/packages/simcase/em_rotating_machine2d.md) |
| `em.rotating_machine_static2d` | The same machine swept magnetostatically over rotor angles with constant winding currents: cogging torque, flux linkages, energy and co-energy per angle; P1 | `machine_cogging_12s8p` | [2D rotating machines](../../docs/packages/simcase/em_rotating_machine2d.md) |
| `electrochemistry.secondary2d` | The primary or secondary current distribution on the material regions of a `2d` component: an Ohmic electrolyte, Butler–Volmer or linear electrodes and porous electrodes; current per electrode, charge balance, maximum overpotential; P1 | `electrochemistry_secondary_cell` | [2D electrochemistry](../../docs/packages/simcase/electrochemistry2d.md) |
| `electrochemistry.tertiary2d` | The tertiary distribution: dilute species by Nernst–Planck (electroneutrality) or in a supporting electrolyte, steady or transient, with porous electrodes and separators; species balances; P1 | `electrochemistry_binary_layer`, `electrochemistry_porous_transient` | [2D electrochemistry](../../docs/packages/simcase/electrochemistry2d.md) |
| `em.transient_eddy3d` | 3D eddy currents in the time domain from rest on one `3d` component: the same coils and conductors, each driven by a current or a voltage (coils through a resistance) with constant, sine or table drives; BDF2 or backward Euler; B, σE, port currents and voltages, loss and energy per instant; not in Studio | `transient_eddy3d_coaxial_line_sine` †, `transient_eddy3d_rod_step` †, `published_felix_brick` †, `transient_eddy3d_saturable_rod_inrush` † | [3D transient eddy currents](../../docs/packages/simcase/em_transient_eddy3d.md) |
| `mechanics.buckling3d` | The lowest positive linear buckling load factors and mode shapes of one supported `3d` component under the prestress of its loads: E and ν per material, `"fixed"` and `"roller"` supports, traction, gauge pressure and a body force, 1 to 100 modes, P1 tetrahedra | `buckling_column` | [3D linear buckling](../../docs/packages/simcase/mechanics_buckling3d.md) |
| `mechanics.topology3d` | Minimum-compliance topology optimization of one solid material in one supported `3d` component: SIMP, a density filter of physical radius and the optimality-criteria update, fixed supports, traction and a body force, a volume fraction; the final density, displacement and the compliance history, P1 tetrahedra | `topology_cantilever3d` | [3D topology optimization](../../docs/packages/simcase/mechanics_topology3d.md) |
| `flow.darcy2d` | Steady Darcy flow through a porous medium, per metre of depth: a rectangle or a version 1 `2d` component (regions, impermeable holes, tagged parts of sides); isotropic or tensor permeability per region, gravity, prescribed pressures and inward fluxes; P1 or P2; per-tag flow rates and the balance; not in Studio | `porous_sheet_pile_seepage` | [Porous media](../../docs/packages/simcase/porous2d.md) |
| `flow.darcy_transient2d` | Transient Darcy flow with storage on the same geometries: constant or time-table boundary values, BDF2 or backward Euler; pressure and velocity per instant, flow-rate and stored-volume histories; not in Studio | `porous_drained_layer`, `porous_drained_layer_step` | [Porous media](../../docs/packages/simcase/porous2d.md) |
| `mechanics.poroelasticity2d` | Quasi-static Biot consolidation in plane strain, fully coupled (Taylor–Hood): supports and tractions per side, drained faces, constant or time-table values, gravity; displacement, stresses, pore pressure per instant, reaction, mean-displacement (settlement) and outflow histories; not in Studio | `porous_terzaghi_column`, `published_strip_load_consolidation` | [Porous media](../../docs/packages/simcase/porous2d.md) |
| `mechanics.harmonic3d` | The steady harmonic response of one supported `3d` component to in-phase loads at 1 to 100 frequencies: E, ν and density per material, `"fixed"` and `"roller"` supports, traction, gauge pressure and a body force, Rayleigh damping, complex displacement, stress and reactions, P1 tetrahedra | `harmonic_plate` | [3D harmonic response](../../docs/packages/simcase/mechanics_harmonic3d.md) |
| `mechanics.vibroacoustic3d` | The coupled harmonic response of one `3d` component whose regions are an elastic solid and an acoustic fluid, at 1 to 100 frequencies: solid or fluid by material, supports and loads on the solid, pressure, normal velocity and impedance on the fluid, Rayleigh damping, complex displacement and pressure, P1 tetrahedra | `vibroacoustic_plate_cavity` | [3D vibro-acoustic response](../../docs/packages/simcase/mechanics_vibroacoustic3d.md) |
| `acoustics.pressure3d` | The steady acoustic pressure of one `3d` component whose regions are all fluid (density and speed of sound per material), at 1 to 100 frequencies: prescribed pressure, outward normal velocity and specific acoustic impedance per boundary, other faces rigid, narrow tubes and slits with viscous and thermal losses in named regions, complex pressure, P1 tetrahedra | `acoustic_duct`, `acoustic_narrow_slit_duct`, `perforated_tube_3d`, `porous_impedance_tube` | [3D acoustics](../../docs/packages/simcase/acoustics3d.md) |
| `acoustics.modes3d` | The lowest natural frequencies and pressure shapes of the same fluid cavity, rigid or pressure-released faces, 1 to 100 modes, each shape scaled to a largest \|p\| of 1 Pa | `acoustic_box_modes` | [3D acoustics](../../docs/packages/simcase/acoustics3d.md) |
| `mechanics.transient3d` | The transient response of one supported `3d` component from rest under step loads, average-acceleration Newmark over 2 to 2001 study times: E, ν and density per material, `"fixed"` and `"roller"` supports, traction, gauge pressure and a body force, Rayleigh damping, displacement, velocity, acceleration, stress, reactions and energies at every time, P1 tetrahedra | `transient_plate` | [3D transient response](../../docs/packages/simcase/mechanics_transient3d.md) |
| `piezoelectric.static3d` | Static piezoelectricity of one supported `3d` component: full `c^E`, `e` and `eps^S` tensors per material in the mesh axes, `"fixed"` and `"roller"` supports, electrodes at a voltage or floating, traction, gauge pressure, surface charge and a body force; displacement, potential, stress, field, flux density and electrode charges, P1 or ten-node tetrahedra | `piezoelectric_bimorph`, `published_piezoelectric_strip` † | [3D piezoelectricity](../../docs/packages/simcase/piezoelectric_static3d.md) |
| `em.eddy_current2d` | Time-harmonic eddy currents in long conductors of a `2d` component at one or more frequencies: peak currents with phases, flux walls or a return conductor, a uniform applied field; fields, loss and energy per metre and the impedance matrix; P1 or P2; in Studio | `eddy_current_busbar_pair`, `eddy_current_core_loss`, `verification_slot_conductor` | [2D eddy currents at a frequency](../../docs/packages/simcase/em_eddy_current2d.md) |
| `em.moving_conductor3d` | steady motion of conductors through a static field on one `3d` component: translations and rotations of conducting regions under DC coils or a uniform applied field, J = σ(E + v × B); the Lorentz force, torque and loss per moving body, B, J, the velocity and the element Péclet number; the engine's Péclet, flux-wall, skin-layer and wall-image diagnostics in the result; not in Studio | `moving_conductor3d_plate_under_coil`, `moving_conductor3d_rotating_sphere` †, `moving_conductor3d_falling_magnet` † | [3D steady moving conductors](../../docs/packages/simcase/em_moving_conductor3d.md) |
| `em.induction_heating_axisymmetric` | Steady induction heating of an `axisymmetric` component, one way at constant properties: stranded coils with peak currents or a uniform axial field, flux walls; prescribed temperatures, inward heat flux, convection; loss per region, temperature, heat balance over the full revolution; P1; in Studio | `induction_rod_axisymmetric`, `verification_graphite_crucible` | [Induction heating of a body of revolution](../../docs/packages/simcase/em_induction_heating_axisymmetric.md) |
| `moisture.transient3d` | Moisture taken up by one `3d` component (Fick's law): a uniform initial and held outer relative humidity, impermeable materials, stored times apart from the solver's `maximum_step`, P1 tetrahedra | `verification_moisture_plate`, `moisture_compound3d` | [3D moisture and swelling](../../docs/packages/simcase/moisture3d.md) |
| `mechanics.hygrothermal3d` | The same diffusion, then the swelling stress at every stored time, alone or with a uniform temperature change: isotropic or orthotropic materials, `"fixed"` and `"roller"` supports, no loads, P1 or ten-node tetrahedra | `hygrothermal_strip3d` | [3D moisture and swelling](../../docs/packages/simcase/moisture3d.md) |

Studio edits and runs 2D optical models and has dedicated views for steady and
transient heat documents, rectangular or with material regions (the latter
within Studio's region limits), and runs `joule.steady2d` and `joule.temperature2d` documents with
material regions on its Joule routes; its 2D routes reject cavity and mechanics documents and have no geometry, mesh or
material sweeps. The workspace's multiphysics models couple steady heat to optical modes. The same page runs the 3D chain of electric conduction, heat and thermal stress ([the 3D chain](../../docs/packages/simcase/workspace.md#the-3d-chain-electric-conduction--heat--thermal-stress)).
Its 3D view runs `thermal.steady3d`, `thermal.transient3d`, `joule.steady3d` and
`mechanics.thermoelastic3d` documents ([Studio 3D](../../docs/packages/simcase/studio_3d.md)), and the workspace's CAD
documents carry their own heat, electric, Joule and structural studies and parameter sweeps
([Studio CAD](../../docs/packages/simcase/cad_support.md)). `em.cavity3d` accepts lossy box materials.

For complex indices, attenuation units and selection, see [absorbing modes](../../docs/packages/simcase/lossy_modes.md).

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
Several entries need the envelope of a
[multiphysics document](../../docs/packages/simcase/multiphysics_document.md); otherwise a document has exactly one.

Shapes are `rect`, `circle` or `polygon`; later
shapes cut earlier ones and the background fills what is left (the boolean
work is done with shapely). A circle that nothing overlaps is meshed as an
exact circle. A material is a local record in `materials`, or a physmat built-in written with
its exact name (`"physmat:Si"`, `"physmat:SiO2"`, `"physmat:Au"`, ...), whose dispersion is
applied automatically at every wavelength of a sweep. `study.parameter` must be an
existing dotted path under `physics.`; the wavelength is `physics.<name>.vacuum_wavelength`,
whose values are a tagged array (`{"unit": "um", "values": [...]}`). Geometry, mesh and material sweeps are
rejected because the mesh is built once. Sweeping a wavelength also yields the
group index.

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

Only isotropic, nonmagnetic materials are supported, transparent or with passive absorption. Modes are searched near the maximum index, filtered to the open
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
[`galerkin.mode_overlap`](../../docs/packages/galerkin/mode_overlap.md) in the kernel frame (the micrometre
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

The saved amplitudes are relative, hence "unnormalized": read the vector amplitudes as V/m;
`unnormalized_mode_power` is then the power of that field in watts, `Re` the time-averaged
power carried in +z. Dividing a saved mode by `sqrt(Re unnormalized_mode_power)` gives a field
that carries 1 W. For a lossless mode the imaginary part is roundoff; for a lossy mode
(complex `effective_index`) it is the reactive part and the modes are not power-orthogonal.
`confinement_factor` and `coupling_efficiency` are dimensionless. `summary.json` repeats the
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
`mode_overlap` or `gaussian`. PML results and subspace sweeps gain none of
these keys: PML coefficients are covariant integrals in stretched coordinates,
so the lossless Poynting formula over the window is not the physical power, and
subspace frames are not modes ([PML modes](../../docs/packages/simcase/pml_modes.md),
[subspace tracking](../../docs/packages/simcase/vector_subspace_tracking.md)). The VTU export is unchanged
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
span with the opt-in [subspace method](../../docs/packages/simcase/vector_subspace_tracking.md).

Tracking failures identify the wavelength, reason and a next action. Numerical
solver failures retain the wavelength and underlying reason. The CLI exits
nonzero without writing a new result; Studio reports a failed job with no result
and clears previous displayed fields. No partial group-index array, padded
missing mode or arbitrary branch through a degeneracy is returned.

After every point succeeds, `group_index()` computes
`n_g = n_eff - wavelength * d(n_eff)/d(wavelength)` on each tracked column,
using second-order finite differences including the endpoints (computed on the kernel's
micrometre wavelengths, so the same in any length unit). The existing
scalar derivative behavior is unchanged. **Check both mesh/domain and wavelength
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
`"10000 nm^2"` and `["500 nm", "2000 nm"]`. The resolver converts each to physmat's
micrometres once, from its exact value. `valid.vacuum_wavelength` is `[lo, hi]` with lo > 0, or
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
res.group_index()        # when sweeping the wavelength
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

For heat, electric, Joule and mechanics region documents, `run` also takes optional mesh limits
(`max_input_vertices`, `max_nodes`, `max_triangles`), and `check_mesh_limits`
counts the loop vertices a document passes to the mesher without meshing it.
Both raise `MeshLimitError`. `region_complexity` counts shapes, circles,
polygon points and boundary crossings on the raw JSON, before
`Document.from_dict`. See [mesh limits for callers](../../docs/packages/simcase/thermal_regions2d.md#mesh-limits-for-callers).

## Heat and cavity documents

The [cavity document contract](../../docs/packages/simcase/cavity3d.md) covers the `em.cavity3d` input,
unit conversion, search limitations and the SI JSON/NPZ result layout.

The [thermal.steady2d contract](../../docs/packages/simcase/thermal_steady2d.md) describes homogeneous
rectangular steady heat documents with explicit geometry length units and
absolute Kelvin. Numeric SI NPZ arrays use a dedicated result version/layout and
load with `allow_pickle=False`; support heat reaction is inward, and its negative
is the thermostat outward contribution. The
[steady boundary contract](../../docs/packages/simcase/thermal_steady_boundary2d.md) adds side-constant
outward flux and convection, v2 metadata and raw arrays; documents that use
neither key keep v1. Empty Dirichlet requires positive Robin anchoring. Input
Kelvin is nonnegative; finite negative computed temperature is not clamped.

The [`thermal.transient2d` contract](../../docs/packages/simcase/thermal_transient2d.md) defines a fixed
rectangle/P1, consistent mass/backward Euler, constant k/c/Q, explicit times,
uniform/affine initial Kelvin, side-constant/sampled Dirichlet values and
insulation. `run(Document)` returns `TransientThermalRunResult`. Results save
JSON/non-object NPZ histories with Nt frames, Nt-1 rates, SI units and version
metadata. Initial values are not projected and negative K is not clamped.
Constant outward flux and convection sides (the steady contract's keys) save the
`thermal.transient2d-result-v2` / `thermal2d-transient-p1-node-cell-boundary-v1`
pair with two per-step load arrays; time-dependent flux/Robin, restart and
automatic coupling are not supported.

### Saved output

Each saved run needs a fresh output directory, including no dangling symlink.
Keep exclusive control of it until save and cleanup finish: protection against
replacements observed before cleanup is tested, but a foreign replacement
between an ownership check and unlink is not guaranteed safe. Hostile
filesystem races and atomic rollback are outside acceptance. CI runs the heat
save and I/O robustness checks on Linux, macOS and Windows; see each contract
for its save and platform limits.

With the optional `simcase[export]` extra, `simcase.export` writes saved
rectangular/region heat, electric/Joule, cavity (vacuum PEC, or materials and lossy
walls) and single-point waveguide mode fields as VTU files for ParaView, a
transient heat result as a `.pvd` time series and a mode sweep as one VTU per
study point with a `.pvd` collection (`export_sweep`); see
[Viewing in ParaView](../../docs/packages/simcase/overview.md#viewing-in-paraview)
for the supported layouts.

## The browser UI

`simcase.studio` is the program part of the stack, and it is optional: a model
tree on the left, geometry / mesh / results views in the middle, a properties
panel on the right, a log at the bottom. It edits the same document a script
edits and asks a local server to mesh and run it with the same engine.

```bash
pip install "simcase[studio]"
simcase-studio                # http://127.0.0.1:8765, opens the browser
simcase-studio --workspace    # experimental model workspace at /workspace
python -m simcase.studio --port 9000 --no-browser
```

The base install stays headless — `fastapi` and `uvicorn` arrive only with the
`studio` extra, so a batch or an HPC user never pulls a web stack to run a
document.

![geometry](../../docs/packages/simcase/geometry.png)
![results](../../docs/packages/simcase/results.png)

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
  table and the region under the cursor. See the [steady](../../docs/packages/simcase/thermal_studio.md) and
  [transient](../../docs/packages/simcase/thermal_transient_studio.md) Studio guides.

The pages are plain HTML and JavaScript modules without a build step or a framework. Web rather
than desktop so that any front end shares one UI over the same document format,
runs the same on a laptop or a server, and can reach other services over HTTP.

The page at `/` has no CAD, 3D viewer or mechanics forms; the
[workspace](../../docs/packages/simcase/workspace.md) has them. Not supported: user accounts and projects saved on the server. Studio is a local tool, not an authenticated multi-user service;
keep it off untrusted networks.

### The HTTP API

Used by the page, usable by anything else.

| method | path | purpose |
|---|---|---|
| GET | `/api/examples`, `/api/examples/{name}` | example documents |
| GET | `/api/quantities` | every registry quantity a document writes, with its canonical unit and its unit menu (from `simcase.quantities`), and the length units |
| GET | `/api/providers` | the installed physics providers (`simcase.providers.providers()`): name, version, distribution, protocol, status, error and kind names |
| GET | `/api/materials` | physmat built-ins under their exact `physmat:` names: valid vacuum wavelengths (m), source |
| POST | `/api/materials/preview` | n, k of a `physmat:` material over a vacuum wavelength interval in m |
| POST | `/api/validate` | `{doc}` -> `{ok: true, summary, doc, diagnostics}` or `{ok: false, error, diagnostics}`; `doc` is the document as sent, every number with its written digits |
| POST | `/api/mesh` | `{doc}` -> `node_coordinates` (m) with `field_units`, `display`, triangles, regions, boundary edges, stats, `diagnostics` |
| POST | `/api/run` | `{doc}` -> `{job}`; runs in a background thread |
| GET | `/api/jobs/{id}` | status and log lines |
| GET | `/api/jobs/{id}/result` | `effective_index`, `group_index`, `propagation_loss` (the summary's series), `vacuum_wavelength`, fields, `node_coordinates` (m), timings, summary |

Every route that takes a document reads the request's raw bytes with `simcase.reader`:
a duplicate key, `NaN`, `Infinity`, malformed JSON, text that is not UTF-8 and a string with an
escaped unpaired surrogate (`"\ud800"`) are refused with their code (`E-KEY-DUPLICATE`, `E-JSON`;
status 400, and a duplicate key inside the document is a diagnostic of `/api/validate`), a leading
UTF-8 byte order mark is accepted, and a number keeps its written digits, so an unchanged document
comes back byte for byte apart from whitespace and the spelling of string escapes (`"\u00b5"`
comes back as `"µ"`).

The steady and transient heat views use their own capability, validation, run and
result routes; see the [steady](../../docs/packages/simcase/thermal_studio.md) and
[transient](../../docs/packages/simcase/thermal_transient_studio.md) Studio guides.

`simcase.studio` may use only simcase's public API — the names in
`simcase.__all__`, never a module underneath it. A test enforces that. It keeps
the UI a consumer of the engine rather than a part of it, so it can be lifted
back out into its own distribution as a move rather than a rewrite; when the UI
needs something the engine does not export, the engine exports it on purpose.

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
| Package overview | [Overview](../../docs/packages/simcase/overview.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/overview.md) |
| Physics providers | [Contract](../../docs/packages/simcase/providers.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/providers.md) |
| MCP server for AI agents | [Guide](../../docs/packages/simcase/mcp_server.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/mcp_server.md) |
| Design optimization | [Guide](../../docs/packages/simcase/optimization.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/optimization.md) |
| Waveguide tutorial | [Analyse your own waveguide](../../docs/packages/simcase/waveguide_tutorial.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/waveguide_tutorial.md) |
| Vector subspace tracking | [Guide](../../docs/packages/simcase/vector_subspace_tracking.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/vector_subspace_tracking.md) |
| Cavity documents | [Contract](../../docs/packages/simcase/cavity3d.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/cavity3d.md) |
| Elasticity and thermoelastic documents | [Contract](../../docs/packages/simcase/mechanics2d.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/mechanics2d.md) |
| Steady heat documents | [Contract](../../docs/packages/simcase/thermal_steady2d.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/thermal_steady2d.md) |
| Steady heat validation | [Report](../../docs/packages/simcase/thermal_simcase_independent_validation.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/thermal_simcase_independent_validation.md) |
| Steady boundaries | [Contract](../../docs/packages/simcase/thermal_steady_boundary2d.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/thermal_steady_boundary2d.md) |
| Steady boundary validation | [Report](../../docs/packages/simcase/steady_boundary_independent_validation.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/steady_boundary_independent_validation.md) |
| Heat region documents | [Contract](../../docs/packages/simcase/thermal_regions2d.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/thermal_regions2d.md) |
| Transient heat documents | [Contract](../../docs/packages/simcase/thermal_transient2d.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/thermal_transient2d.md) |
| Steady heat Studio | [Guide](../../docs/packages/simcase/thermal_studio.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/thermal_studio.md) |
| Steady Studio validation | [Report](../../docs/packages/simcase/studio_thermal_independent_validation.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/studio_thermal_independent_validation.md) |
| Transient heat Studio | [Guide](../../docs/packages/simcase/thermal_transient_studio.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/thermal_transient_studio.md) |
| Transient Studio validation | [Report](../../docs/packages/simcase/studio_transient_thermal_independent_validation.md) | [한국어](../../docs/locales/ko/pages/packages/simcase/studio_transient_thermal_independent_validation.md) |

## License

Apache License 2.0 - see [LICENSE](LICENSE) and [NOTICE](NOTICE).

Copyright 2026 Yongha Kim (FieldAlgo)
