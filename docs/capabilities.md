# What OpenPhysics can solve

**English** | [한국어](locales/ko/pages/capabilities.md)

[Documentation home](README.md)

One row per capability: a physics in one dimension, with the Python engine modules of
`galerkin` that solve it, the `simcase` JSON document types that run it, and whether
Studio runs those documents. The last column links the page that holds its validation.

| Column | Meaning |
|---|---|
| Dimension | 2D (plane, per unit depth), axisymmetric or 3D; "2D plate, 3D shell" for the structural plate and shell models |
| Time | steady; transient (time stepping); modal (eigenvalues: modes, natural frequencies, buckling); frequency (time-harmonic response). "steady (load steps)" is a quasistatic nonlinear solve in increments |
| Linearity | linear, nonlinear, or "linear; nonlinear X": linear by default, nonlinear only when X is used, for example k(T), σ(T), radiation or a B-H curve |
| Python engine | modules of `galerkin`; "(private)" marks modules whose names start with an underscore and may change without notice |
| JSON document | document types for `python -m simcase run` and `simcase.run`; "Python only" means no document runs it |
| Studio | "yes" when Studio runs every document type of the row, "partly" when it runs some, "no" otherwise |

<!-- capability-table:begin -->
| Physics | Dimension | Time | Linearity | Python engine | JSON document | Studio | Validation |
|---|---|---|---|---|---|---|---|
| **Heat** | | | | | | | |
| Steady heat conduction | 2D | steady | linear; nonlinear k(T) | `thermal` | `thermal.steady2d` | yes | [page](packages/galerkin/thermal_independent_validation.md) |
| Transient heat conduction | 2D | transient | linear; nonlinear k(T) | `transient_heat` | `thermal.transient2d` | yes | [page](packages/galerkin/transient_heat_validation.md) |
| Steady heat conduction | 3D | steady | linear; nonlinear k(T), radiation, natural convection | `thermal3d` | `thermal.steady3d` | yes | [page](packages/galerkin/thermal3d.md#validation) |
| Transient heat conduction | 3D | transient | linear; nonlinear k(T), radiation | `transient_heat3d` | `thermal.transient3d` | yes | [page](packages/simcase/thermal_transient3d.md#validation) |
| Radiation in participating media | 2D | steady | nonlinear | `participating_radiation` | `thermal.participating_radiation2d` | no | [page](packages/galerkin/participating_radiation.md#validation) |
| Phase change (enthalpy method) | 2D | transient | nonlinear | `phase_change` | `thermal.phase_change2d` | no | [page](packages/galerkin/phase_change.md#validation) |
| Phase change (enthalpy method) | 3D | transient | nonlinear | `phase_change3d` | `thermal.phase_change3d` | no | [page](packages/galerkin/phase_change3d.md#validation) |
| Conjugate heat transfer in a given flow | 2D | steady | linear | `conjugate_heat` | `thermal.conjugate2d` | yes | [page](packages/simcase/conjugate_heat.md#validation) |
| Conjugate heat transfer in a given flow | 3D | steady | linear | `conjugate_heat3d` | `thermal.conjugate3d` | yes | [page](packages/simcase/conjugate_heat.md#validation) |
| Turbulent forced convection in a given RANS flow (experimental) | 2D | steady | linear | `turbulent_heat` | Python only | no | [page](packages/galerkin/turbulent_heat.md#validation) |
| Conjugate heat transfer in a given flow | 2D | transient | linear | `transient_conjugate_heat` | `thermal.transient_conjugate2d` | no | [page](packages/simcase/transient_conjugate_heat.md#validation) |
| Adaptive mesh refinement for steady heat | 2D | steady | linear | `adaptive` | Python only | no | [page](packages/galerkin/adaptive2d.md#validation) |
| Adaptive mesh refinement for steady heat | 3D | steady | linear | `adaptive3d` | Python only | no | [page](packages/galerkin/adaptive3d.md#validation) |
| State-space model with named inputs and outputs | 3D | transient, frequency | linear | `state_space3d` | `thermal.state_space3d` | no | [page](packages/simcase/state_space3d.md#validation) |
| Reduced-basis sweeps of region conductivity | 2D | steady | linear | `reduced_basis` | Python only | no | [page](packages/galerkin/reduced_basis.md#validation) |
| Periodic unit cells: effective conductivity and stiffness | 2D, 3D | steady | linear | `homogenization` | `mechanics.homogenization2d`, `mechanics.homogenization3d`, `thermal.homogenization2d`, `thermal.homogenization3d` | yes | [page](packages/simcase/homogenization.md#validation) |
| **Electric conduction and Joule heating** | | | | | | | |
| Steady electric conduction | 2D | steady | linear | `electric` | `electric.steady2d` | no | [page](packages/galerkin/electric_steady2d.md#validation-and-limits) |
| Steady Joule heating | 2D | steady | linear; nonlinear σ(T) | `joule_heating`, `temperature_joule_heating` | `joule.steady2d`, `joule.temperature2d` | yes | [page](packages/galerkin/temperature_joule_heating.md#validation) |
| Steady electric conduction | 3D | steady | linear | `electric3d` | `electric.steady3d` | no | [page](packages/simcase/electric_steady3d.md#validation) |
| Steady Joule heating | 3D | steady | linear; nonlinear σ(T) | `steady_joule_heat3d` | `joule.steady3d` | yes | [page](packages/galerkin/steady_joule_heat3d.md#validation) |
| Thermoelectric cooling and generation | 3D | steady | nonlinear | `thermoelectric3d` | `thermoelectric.steady3d` | yes | [page](packages/galerkin/thermoelectric3d.md#validation) |
| Thermoelectric cooling and generation | 3D | transient | nonlinear | `transient_thermoelectric3d` | `thermoelectric.transient3d` | yes | [page](packages/galerkin/thermoelectric3d.md#transients) |
| Transient Joule heating | 3D | transient | linear; nonlinear σ(T) | `transient_joule_heat3d` | `joule.transient3d` | no | [page](packages/simcase/joule_transient3d.md#validation) |
| **Electromagnetics** | | | | | | | |
| Waveguide modes and wavelength sweeps | 2D | modal | linear | `waveguide` | `em.modes2d` | yes | [page](packages/galerkin/waveguide_formulation.md#8-validation-pointers-and-limitations) |
| Stress-optic waveguide modes | 2D | modal | linear | `stress_optic` | Python only | no | [page](packages/galerkin/stress_optic_modes.md#validation-registered-criteria-and-measured-values) |
| Electrostatics and capacitance | 2D, axisymmetric | steady | linear | `electrostatics` | `em.electrostatics2d` | no | [page](packages/galerkin/electrostatics.md#validation) |
| Electrostatics and capacitance | 3D | steady | linear | `electrostatics3d`, `electrostatics3d_open` | `em.electrostatics3d` | no | [page](packages/galerkin/electrostatics_3d.md#validation) |
| Electrostatic force on conductors and dielectric bodies | 2D, axisymmetric, 3D | steady | linear | `electrostatic_force` | Python only | no | [page](packages/galerkin/electrostatic_force.md#validation) |
| Electrostatic actuation, pull-in and natural frequencies of an elastic electrode | 2D | steady, modal | nonlinear | `electrostatic_actuation`, `_actuation_vibration` (private) | `em.electrostatic_actuation2d` | yes | [page](packages/simcase/em_electrostatic_actuation2d.md#validation) |
| Electroquasistatics: charge relaxation, lossy dielectrics | 2D, axisymmetric | transient, frequency | linear | `electroquasistatic` | `em.transient_electroquasistatic2d`, `em.electroquasistatic2d` | no | [page](packages/simcase/em_electroquasistatic2d.md#validation-2026-12-24) |
| Electroquasistatics: charge relaxation, lossy dielectrics | 3D | transient, frequency | linear | `electroquasistatic3d` | `em.transient_electroquasistatic3d`, `em.electroquasistatic3d` | no | [page](packages/simcase/em_electroquasistatic3d.md#validation-2026-12-24) |
| Electrostatic actuation, pull-in and natural frequencies of a stiff 3D structure with an initial stress | 3D | steady | nonlinear | `electrostatic_actuation3d`, `_actuation3d`, `_actuation_vibration3d` (private) | Python only | no | [page](packages/galerkin/electrostatic_actuation3d.md#validation) |
| Boundary-element (panel) electrostatics | 3D | steady | linear | `panel_electrostatics` | Python only | no | [page](packages/galerkin/panel_electrostatics.md#validation) |
| Semiconductor drift-diffusion | 2D | steady | nonlinear | `semiconductor`, `_drift_diffusion` (private) | `semiconductor.steady2d` | yes | [page](packages/galerkin/semiconductor.md#validation) |
| Charged particles and small spheres with drag in given fields | 3D | transient | nonlinear | `particle_tracing` | `em.charged_particles3d`, `flow.particles3d` | yes | [page](packages/galerkin/particle_tracing.md#validation) |
| Rays of geometrical optics in regions of given index | 3D | — | nonlinear | `ray_tracing` | `em.rays3d` | yes | [page](packages/galerkin/ray_tracing.md#validation) |
| Magnetostatics | 2D, axisymmetric | steady | linear; nonlinear B-H | `magnetostatics` | `em.magnetostatics2d` | no | [page](packages/galerkin/magnetostatics.md#validation) |
| Magnetostatics and eddy currents | 3D | steady, frequency | linear; nonlinear B-H (static) | `magnetostatics3d`, `eddy_current3d` | `em.magnetostatics3d`, `em.eddy_current3d`, `em.moving_conductor3d` | yes | [page](packages/simcase/em_magnetic3d.md#validation) |
| Eddy currents and series impedance | 2D | frequency | linear | `eddy_current` | `em.eddy_current2d` | yes | [page](packages/galerkin/eddy_current.md#validation) |
| Coil impedance over bodies of revolution | axisymmetric | frequency | linear | `eddy_current_axisymmetric` | `em.eddy_current_axisymmetric` | no | [page](packages/galerkin/eddy_current_axisymmetric.md#validation) |
| Inductance of a loop current | axisymmetric | steady | linear | `axisymmetric_inductance` | Python only | no | [page](packages/galerkin/axisymmetric_inductance.md#validation) |
| Core loss of a computed magnetic field | 2D, axisymmetric | post-processing | — | `core_loss` | Python only | no | [page](packages/galerkin/core_loss.md#validation) |
| Transient eddy currents | 2D | transient | linear | `transient_eddy_current` | `em.transient_eddy2d` | yes | [page](packages/galerkin/transient_eddy_current.md#validation) |
| Transient eddy currents | 3D | transient | linear; nonlinear B-H | `transient_eddy_current3d` | `em.transient_eddy3d` | no | [page](packages/simcase/em_transient_eddy3d.md#validation) |
| Transient eddy currents with an electric circuit | 2D, axisymmetric | transient | linear | `circuit_eddy_current` | Python only | no | [page](packages/galerkin/circuit_eddy_current.md#validation) |
| Transient eddy currents with an electric circuit | 3D | transient | linear | `circuit_eddy_current3d` | Python only | no | [page](packages/galerkin/circuit_eddy_current_3d.md#validation) |
| Rotating machine with a prescribed angle | 2D | steady, transient | linear | `rotating_machine` | `em.rotating_machine2d`, `em.rotating_machine_static2d` | yes | [page](packages/galerkin/rotating_machine.md#validation) |
| Rotating machine with an electric circuit | 2D | transient | linear | `circuit_rotating_machine` | Python only | no | [page](packages/galerkin/circuit_rotating_machine.md#validation) |
| Induction heating | axisymmetric | frequency, steady | linear | `induction_heating` | `em.induction_heating_axisymmetric` | yes | [page](packages/galerkin/induction_heating.md#validation) |
| Induction heating | 3D | frequency, steady | linear; nonlinear k(T) | `induction_heating3d` | `em.induction_heating3d` | yes | [page](packages/galerkin/induction_heating_3d.md#validation) |
| Driven 3D fields with ports and far field | 3D | frequency | linear | `maxwell3d`, `radiation3d` | `em.driven3d` | yes | [page](packages/galerkin/maxwell3d.md#validation) |
| Cavity eigenmodes, vacuum or lossy | 3D | modal | linear | `cavity`, `material_cavity` | `em.cavity3d` | no | [page](packages/galerkin/cavity3d_validation.md) |
| TM0 ports on bodies of revolution | axisymmetric | frequency | linear | `axisymmetric_tm0` | `em.tm0_axisymmetric` | no | [page](packages/galerkin/axisymmetric_tm0.md#validation) |
| **Structures** | | | | | | | |
| Linear elasticity | 2D | steady | linear | `elasticity` | `mechanics.elasticity2d` | no | [page](packages/galerkin/elasticity2d_independent_validation.md) |
| Adaptive mesh refinement for linear elasticity | 2D | steady | linear | `adaptive_elasticity` | Python only | no | [page](packages/galerkin/adaptive_elasticity.md#validation) |
| Adaptive mesh refinement for linear elasticity | 3D | steady | linear | `adaptive_elasticity3d` | Python only | no | [page](packages/galerkin/adaptive_elasticity3d.md#validation) |
| Steady heat then thermal stress | 2D | steady | linear | `thermal_mechanical`, `thermoelasticity` | `mechanics.thermoelastic2d` | no | [page](packages/galerkin/thermal_mechanical_independent_validation.md) |
| Transient heat then quasistatic stress | 2D | transient | linear | `transient_thermal_mechanical` | Python only | no | [page](packages/galerkin/transient_thermal_mechanical.md#independent-validation-and-reproduction) |
| Linear elasticity, isotropic or orthotropic | 3D | steady | linear | `elasticity3d` | `mechanics.elasticity3d` | yes | [page](packages/simcase/mechanics_elasticity3d.md#validation) |
| Steady heat, linear elasticity, thermal stress and natural frequencies on hexahedra | 3D | steady, modal | linear | `hexahedra` | Python only | no | [page](packages/galerkin/hexahedra.md#validation) |
| Steady heat then thermal stress, isotropic or orthotropic | 3D | steady | linear | `thermoelasticity3d` | `mechanics.thermoelastic3d` | yes | [page](packages/simcase/mechanics_thermoelastic3d.md#validation) |
| Fully anisotropic solids with thermal expansion | 3D | steady | linear | `anisotropic_material` | Python only | no | [page](packages/galerkin/anisotropic_elasticity3d.md#validation) |
| Moisture diffusion and hygroscopic swelling stress | 3D | steady, transient | linear | `moisture3d` | `moisture.transient3d`, `mechanics.hygrothermal3d` | yes | [page](packages/simcase/moisture3d.md#validation) |
| Transient heat then quasistatic stress | 3D | transient | linear | `transient_thermoelasticity3d` | `mechanics.transient_thermoelastic3d` | no | [page](packages/simcase/mechanics_transient_thermoelastic3d.md#validation) |
| Natural frequencies and mode shapes | 3D | modal | linear | `structural_modes3d` | `mechanics.modes3d` | yes | [page](packages/simcase/mechanics_modes3d.md#validation) |
| Natural frequencies under static load | 3D | modal | linear | `prestressed_modes3d` | `mechanics.prestressed_modes3d` | yes | [page](packages/simcase/mechanics_prestressed_modes3d.md#validation) |
| Harmonic response under static load | 3D | harmonic | linear | `prestressed_harmonic3d` | `mechanics.prestressed_harmonic3d` | no | [page](packages/simcase/mechanics_prestressed_harmonic3d.md#validation) |
| Spinning solids: modes, Campbell diagram, critical speeds | 3D | modal | linear | `rotating_modes3d` | `mechanics.rotating_modes3d` | yes | [page](packages/simcase/mechanics_rotating_modes3d.md#validation) |
| Cyclic symmetry: a wheel from one sector | 3D | steady, static, modal | linear | `cyclic_symmetry3d` | `mechanics.cyclic_elasticity3d`, `mechanics.cyclic_modes3d` | no | [page](packages/galerkin/cyclic_symmetry3d.md#validation) |
| Submodelling: a fine piece of a coarse model | 3D | steady, static | linear | `submodel3d` | Python only | no | [page](packages/galerkin/submodel3d.md#validation) |
| Forced harmonic vibration | 3D | frequency | linear | `structural_harmonic3d` | `mechanics.harmonic3d` | no | [page](packages/simcase/mechanics_harmonic3d.md#validation) |
| Transient structural dynamics | 3D | transient | linear | `structural_transient3d` | `mechanics.transient3d` | no | [page](packages/simcase/mechanics_transient3d.md#validation) |
| Response spectrum analysis | 3D | modal | linear | `response_spectrum3d` | `mechanics.response_spectrum3d` | no | [page](packages/simcase/mechanics_response_spectrum3d.md#validation) |
| Assembly modes from reduced parts (Craig–Bampton) | 3D | modal | linear | `substructuring3d` | Python only | no | [page](packages/galerkin/substructuring3d.md#validation) |
| Bolt preload, rigid and distributing links, point springs and masses | 3D | steady, modal | linear | `structural_connections3d` | `connections` | no | [page](packages/simcase/mechanics_connections3d.md#validation) |
| Random base vibration | 3D | frequency | linear | `random_vibration3d` | `mechanics.random_vibration3d` | no | [page](packages/simcase/mechanics_random_vibration3d.md#validation) |
| State-space model of a vibrating part, and joining of parts | 3D | transient, frequency | linear | `structural_state_space3d` | `mechanics.state_space3d` | no | [page](packages/simcase/state_space3d.md#validation) |
| Linear buckling | 3D | modal | linear | `buckling3d` | `mechanics.buckling3d` | no | [page](packages/simcase/mechanics_buckling3d.md#validation) |
| Plasticity | 3D | steady (load steps) | nonlinear | `plasticity3d` | `mechanics.plasticity3d` | yes | [page](packages/simcase/mechanics_plasticity3d.md#validation) |
| Cyclic plasticity of metals (Chaboche) | 3D | steady (load steps) | nonlinear | `chaboche_plasticity3d` | `materials.*.back_stresses` | no | [page](packages/galerkin/chaboche_plasticity3d.md#validation) |
| Soil, rock and concrete plasticity (Drucker–Prager) | 3D | steady (load steps) | nonlinear | `drucker_prager3d` | `materials.*.cohesion` | no | [page](packages/galerkin/drucker_prager3d.md#validation) |
| Finite-strain plasticity (J2) | 3D | steady (load steps) | nonlinear | `finite_strain_plasticity3d` | `mechanics.finite_strain_plasticity3d` | yes | [page](packages/simcase/mechanics_finite_plasticity3d.md#validation) |
| Hyperelasticity, large deformation | 3D | steady (load steps) | nonlinear | `hyperelasticity3d` | `mechanics.hyperelasticity3d` | yes | [page](packages/simcase/mechanics_hyperelasticity3d.md#validation) |
| Contact, frictionless or with friction | 3D | steady (load steps) | nonlinear | `contact3d`, `matched_contact3d` | `mechanics.contact3d` | yes | [page](packages/simcase/mechanics_contact3d.md#validation) |
| Contact, frictionless or with friction, large sliding | 2D | steady (load steps) | nonlinear | `contact2d` | `mechanics.contact2d` | yes | [page](packages/galerkin/contact2d.md#validation) |
| Creep and viscoplasticity (private API) | 3D | transient | nonlinear | `_creep`, `_creep3d`, `_anand` (private) | Python only | no | [page](packages/galerkin/creep.md#validation) |
| Linear viscoelasticity (private API) | 3D | transient | linear | `_viscoelastic3d` (private) | Python only | no | [page](packages/galerkin/viscoelastic.md#validation) |
| Cohesive-zone delamination | 2D | steady (load steps) | nonlinear | `cohesive_zone2d` | `mechanics.cohesive2d` | no | [page](packages/simcase/mechanics_cohesive2d.md#validation) |
| Phase-field brittle fracture (crack path not given) | 2D | steady (load steps) | nonlinear | `phase_field_fracture2d` | `mechanics.phase_field_fracture2d` | no | [page](packages/galerkin/phase_field_fracture2d.md#validation) |
| Phase-field brittle fracture of 3D bodies (crack path not given) | 3D | steady (load steps) | nonlinear | `phase_field_fracture3d` | `mechanics.phase_field_fracture3d` | no | [page](packages/simcase/mechanics_phase_field_fracture3d.md#validation) |
| Phase-field brittle-ductile fracture with J2 plasticity, plane strain | 2D | steady (load steps) | nonlinear | `phase_field_ductile2d` | Python only | no | [page](packages/galerkin/phase_field_ductile2d.md#validation) |
| Cohesive-zone delamination | 3D | steady (load steps) | nonlinear | `cohesive_zone3d` | `mechanics.cohesive3d` | no | [page](packages/simcase/mechanics_cohesive3d.md#validation) |
| Crack-tip J-integral and stress intensity | 2D | steady | linear | `fracture` | `edge_crack` | no | [page](packages/galerkin/fracture2d.md#validation) |
| J-integral and stress intensity along a 3D crack front | 3D | steady | linear | `fracture3d` | `mechanics.crack3d` | no | [page](packages/simcase/mechanics_crack3d.md#validation) |
| Fatigue crack growth life | post-processing | — | — | `crack_growth` | `results.crack_growth` | no | [page](packages/simcase/crack_life.md#validation) |
| Fatigue life from a load history | post-processing | — | — | `fatigue` | `results.fatigue` | no | [page](packages/simcase/fatigue_life.md#validation) |
| Plates and shells | 2D plate, 3D shell | steady | linear | `mindlin_plate`, `laminated_plate`, `shell` | `mechanics.plate2d`, `mechanics.shell3d` | yes | [page](packages/simcase/mechanics_shell.md#validation) |
| Failure of composite laminates: ply stresses, criteria, ply discount | laminate section, 3D shell | steady | nonlinear (ply discount) | `laminate_failure` | `failure` | no | [page](packages/galerkin/laminate_failure.md#validation) |
| Natural frequencies of plates and shells | 2D plate, 3D shell | modal | linear | `plate_shell_modes` | `mechanics.plate_modes2d`, `mechanics.shell_modes3d` | no | [page](packages/simcase/mechanics_shell_modes.md#validation) |
| Linear buckling of plates and shells | 2D plate, 3D shell | modal | linear | `plate_shell_buckling` | `mechanics.plate_buckling2d`, `mechanics.shell_buckling3d` | no | [page](packages/simcase/mechanics_shell_modes.md#validation) |
| Shells with large deflection, through buckling | 3D shell | steady | nonlinear (geometry) | `shell_path` | `mechanics.shell_large_displacement3d` | yes | [page](packages/galerkin/shell_path.md#validation) |
| Damage of composite laminates with a fracture energy per mode (crack band) | 3D shell, 2D laminate | steady | nonlinear (damage) | `laminate_crack_band` | `mechanics.laminate_damage2d` | no | [page](packages/galerkin/laminate_crack_band.md#validation) |
| Frames and trusses: forces, modes and buckling | 3D beams | steady, modal | linear | `frame3d` | `mechanics.frame3d`, `mechanics.frame_modes3d`, `mechanics.frame_buckling3d` | yes | [page](packages/simcase/frame3d.md#validation) |
| Frames and trusses: large displacements, limit points and bifurcations | 3D beams | steady | nonlinear (geometric) | `_frame3d_nonlinear` (private) | `mechanics.frame_large_displacement3d` | yes | [page](packages/simcase/frame_large_displacement3d.md#validation) |
| Topology optimization (minimum compliance) | 2D | steady | linear state | `topology_optimization` | `mechanics.topology2d` | yes | [page](packages/simcase/mechanics_topology2d.md#validation) |
| Topology optimization (minimum compliance) | 3D | steady | linear state | `topology_optimization3d` | `mechanics.topology3d` | yes | [page](packages/simcase/mechanics_topology3d.md#validation) |
| Explicit dynamics, finite strain | 3D | transient | nonlinear | `explicit_dynamics3d` | `mechanics.explicit_dynamics3d` | yes | [page](packages/galerkin/explicit_dynamics3d.md#validation) |
| Poroelasticity (Biot), quasistatic | 2D | transient | linear | `poroelasticity` | `mechanics.poroelasticity2d` | yes | [page](packages/simcase/porous2d.md#validation) |
| Shape derivatives | 2D, 3D | steady | linear | `shape` | Python only | no | [page](packages/galerkin/shape_derivative.md#validation) |
| **Acoustics** | | | | | | | |
| Acoustic pressure and modes | 3D | frequency, modal | linear | `acoustics3d` | `acoustics.pressure3d`, `acoustics.modes3d` | yes | [page](packages/simcase/acoustics3d.md#validation) |
| Exterior radiation and scattering (boundary elements) | 3D | frequency | linear | `acoustics3d_boundary` | Python only | no | [page](packages/galerkin/acoustics3d_boundary.md#validation) |
| Thermoviscous acoustics (viscous and thermal wall losses) | 2D, axisymmetric | frequency | linear | `thermoviscous_acoustics` | `acoustics.thermoviscous2d` | yes | [page](packages/galerkin/thermoviscous_acoustics.md#validation) |
| Porous sound absorbers (equivalent fluids; also a moving frame, Biot) | 2D, axisymmetric, 3D | frequency | linear | `porous_acoustics` | `acoustics.pressure3d`, `acoustics.thermoviscous2d` | partly | [page](packages/galerkin/porous_acoustics.md#validation) |
| Perforated and microperforated plates | 2D, axisymmetric, 3D | frequency | linear | `perforated_plates` | `acoustics.pressure3d`, `acoustics.thermoviscous2d` | partly | [page](packages/galerkin/perforated_plates.md#validation) |
| Silencers and duct parts: ports with duct modes, scattering matrix, transmission loss | 3D | frequency | linear | `acoustic_ports` | Python only | no | [page](packages/galerkin/acoustic_ports.md#validation) |
| Layered absorbers and walls: angles, diffuse field, finite sample (closed forms) | layers; strip or rectangle | frequency | linear | `layered_acoustics` | Python only | no | [page](packages/galerkin/layered_acoustics.md#validation) |
| Vibroacoustics (structure and air) | 3D | frequency | linear | `vibroacoustics3d` | `mechanics.vibroacoustic3d` | no | [page](packages/simcase/mechanics_vibroacoustic3d.md#validation) |
| Solid vibrating in an unbounded fluid | 3D | frequency | linear | `vibroacoustics3d_exterior` | `mechanics.vibroacoustic_exterior3d` | no | [page](packages/simcase/mechanics_vibroacoustic_exterior3d.md#validation) |
| **Piezoelectricity** | | | | | | | |
| Piezoelectricity | 2D | steady | linear | `piezoelectric` | Python only | no | [page](packages/galerkin/piezoelectric.md#validation) |
| Piezoelectricity | 3D | steady, modal, frequency | linear | `piezoelectric3d` | `piezoelectric.static3d`, `piezoelectric.modes3d`, `piezoelectric.harmonic3d` | partly | [page](packages/galerkin/piezoelectric3d.md#validation) |
| **Fluids** | | | | | | | |
| Stokes and Navier-Stokes flow | 2D | steady | linear (Stokes); nonlinear (Navier-Stokes) | `stokes`, `navier_stokes` | `flow.stokes2d`, `flow.navier_stokes2d` | yes | [page](packages/simcase/flow2d.md#validation-2026-12-15) |
| Stokes and Navier-Stokes flow | 3D | steady | linear (Stokes); nonlinear (Navier-Stokes) | `stokes3d`, `navier_stokes3d` | `flow.stokes3d`, `flow.navier_stokes3d` | yes | [page](packages/simcase/flow3d.md#verification-2026-12-16) |
| Transient Navier-Stokes flow | 2D | transient | nonlinear | `transient_navier_stokes` | `flow.transient_navier_stokes2d` | yes | [page](packages/simcase/transient_flow.md#validation) |
| Transient Navier-Stokes flow | 3D | transient | nonlinear | `transient_navier_stokes3d` | `flow.transient_navier_stokes3d` | no | [page](packages/simcase/transient_flow.md#validation) |
| Liquid-metal duct flow in a magnetic field | 2D | steady | linear | `mhd_duct` | `flow.mhd_duct2d` | no | [page](packages/galerkin/mhd_duct.md#validation) |
| Temperature in a liquid-metal duct, with buoyancy in a vertical one | 2D | steady | linear | `duct_heat`, `duct_buoyancy` | `thermal.mhd_duct2d` | no | [page](packages/simcase/mhd_duct_heat2d.md#validation) |
| Liquid-metal flow in a magnetic field | 2D | steady | nonlinear | `mhd` | `flow.mhd2d` | no | [page](packages/galerkin/mhd.md#validation) |
| Liquid-metal flow in a magnetic field | 3D | steady | nonlinear | `mhd3d` | `flow.mhd3d` | no | [page](packages/galerkin/mhd.md#validation) |
| Non-Newtonian flow | 2D | steady | nonlinear | `non_newtonian` | Python only | no | [page](packages/galerkin/non_newtonian.md#validation) |
| Viscoelastic flow (Oldroyd-B, Giesekus) | 2D | steady | nonlinear | `viscoelastic_flow2d` | Python only | no | [page](packages/galerkin/viscoelastic_flow2d.md#validation) |
| Turbulence (RANS, Spalart-Allmaras) (experimental) | 2D | steady | nonlinear | `rans` | Python only | no | [page](packages/galerkin/rans.md#validation) |
| Turbulence (RANS, k-omega SST) (experimental) | 2D | steady | nonlinear | `rans_sst` | Python only | no | [page](packages/galerkin/rans_sst.md#validation) |
| Two-phase flow with surface tension (level set) | 2D | transient | nonlinear | `level_set` | Python only | no | [page](packages/galerkin/level_set.md#validation) |
| Darcy flow in porous media | 2D | steady, transient | linear | `porous_flow` | `flow.darcy2d`, `flow.darcy_transient2d` | yes | [page](packages/simcase/porous2d.md#validation) |
| Variably saturated flow in soils (Richards equation) | 2D | steady, transient | nonlinear | `richards` | `flow.richards2d` | no | [page](packages/galerkin/richards.md#validation) |
| Solutes in variably saturated soils: advection, dispersion, sorption, decay | 2D | transient | linear | `richards_solute` | Python only | no | [page](packages/galerkin/richards_solute.md#validation) |
| Variably saturated flow in soils (Richards equation) | 3D | steady, transient | nonlinear | `richards3d` | Python only | no | [page](packages/galerkin/richards3d.md#validation) |
| Thin-film flow (Reynolds): bearings, gas films, squeeze films | 2D | steady, transient, frequency | linear; nonlinear | `thin_film` | `flow.thin_film2d` | no | [page](packages/galerkin/thin_film.md#validation) |
| Elastohydrodynamic lubrication: line contacts, also with heat, and point contacts | 2D, 3D | steady | nonlinear | `elastohydrodynamic` | `mechanics.elastohydrodynamic_contact` | no | [page](packages/galerkin/elastohydrodynamic.md#validation) |
| Fluid-structure interaction | 2D | steady | nonlinear | `fsi` | `fsi.steady2d`, `fsi.transient2d` | no | [page](packages/galerkin/fsi.md#validation) |
| Fluid-structure interaction | 3D | steady | nonlinear | `fsi3d` | Python only | no | [page](packages/galerkin/fsi3d.md#validation) |
| Fluid-structure interaction | 3D | transient | nonlinear | `fsi3d_transient` | Python only | no | [page](packages/galerkin/fsi3d_transient.md#validation) |
| Compressible inviscid flow (Euler equations) | 2D | transient | nonlinear | `compressible_flow` | `flow.compressible2d` | no | [page](packages/galerkin/compressible_flow.md#validation) |
| Natural convection (Boussinesq, laminar) | 2D | steady | nonlinear | `buoyant_flow` | `thermal.buoyant2d` | no | [page](packages/simcase/buoyant_flow.md#validation) |
| Natural convection (Boussinesq, laminar) | 2D | transient | nonlinear | `transient_buoyant_flow` | `thermal.transient_buoyant2d` | no | [page](packages/simcase/transient_buoyant_flow.md#validation) |
| Natural convection of a gas (low Mach, variable density, laminar) | 2D | steady | nonlinear | `low_mach_buoyant_flow` | `thermal.low_mach_buoyant2d` | no | [page](packages/simcase/low_mach_buoyant_flow.md#validation) |
| Natural convection (Boussinesq, laminar) | 3D | steady | nonlinear | `buoyant_flow3d` | `thermal.buoyant3d` | no | [page](packages/simcase/buoyant_flow3d.md#validation) |
| **Chemistry** | | | | | | | |
| Transport of diluted species with reactions | 2D | steady, transient | nonlinear | `species_transport` | `species.transport2d` | yes | [page](packages/galerkin/species_transport.md#validation) |
| Transport of diluted species with reactions | 3D | steady, transient | nonlinear | `species_transport3d` | Python only | no | [page](packages/galerkin/species_transport3d.md#validation) |
| Current distribution (dilute transport, Butler-Volmer) | 2D | steady, transient | nonlinear | `electrochemistry` | `electrochemistry.secondary2d`, `electrochemistry.tertiary2d` | yes | [page](packages/galerkin/electrochemistry.md#validation) |
| Lithium-ion cell, porous electrodes (P2D, constant-current discharge) | 1D | transient | nonlinear | `lithium_ion` | Python only | no | [page](packages/galerkin/lithium_ion.md#validation) |
| **General** | | | | | | | |
| User-defined PDEs as weak forms | 2D, 3D | steady | linear | `weak_form` | Python only | no | [page](packages/galerkin/weak_form.md#validation) |
<!-- capability-table:end -->

## What the table does not show

- The studies of the Studio CAD workspace (steady and transient heat, electric, Joule
  heating, structural and thermo-structural, and parameter sweeps on dimensioned parts
  and assemblies) are listed in [CAD support](packages/simcase/cad_support.md), not here:
  the Studio column counts only the routes that run JSON documents.
- Each capability has further limits (boundary conditions, materials, mesh sizes). Read
  the page linked in its row and, for a document type, its entry in
  [simcase's supported documents](packages/simcase/overview.md#supported-documents).
- Export formats are listed in [Viewing in ParaView](packages/simcase/overview.md#viewing-in-paraview).

## 3D shapes that need meshloom

The Python engines solve on the 3D mesh you give them. A JSON document or a Studio model is
meshed first, by a route its shape decides ([mesh routes](packages/simcase/thermal_steady3d.md#mesh-routes)):

- **One stack of flat slab layers** (the component's only feature is `layers`): no extra mesher.
- **Everything else in 3D**: boxes, extrudes, cylinders, spheres, and a plain box given only by its
  domain and background. These need `meshloom`: `pip install "openphysics[cad]"` adds it, as a wheel for
  Linux x86_64 and aarch64, macOS arm64 and x86_64, Windows x86_64 ([platforms and build](packages/meshloom/overview.md#platforms-and-build)).
  Without it `run` refuses the document, and `python -m simcase validate` refuses it (cylinders and
  spheres) or warns (`W-MESHER-MISSING`, the other shapes).

A body of boxes and slab layers also runs without it on a grid of hexahedra, in the types that take
[`mesh.element_type`](packages/simcase/mechanics_elasticity3d.md), also for its temperatures alone: see [the circuit board](packages/simcase/circuit_board_tutorial.md).

A plain box can be written as one layer instead:

```json
"background": {"material": null},
"features": [{"name": "stack", "type": "layers", "z0": 0,
              "layers": [{"name": "body", "thickness": 10, "material": "steel"}]}]
```

Its sides are then named `left`, `right`, `bottom` and `top` instead of `x0`, `x1`, `y0` and `y1`;
`z0` and `z1` keep their names.

Ten documents in `examples/simcase` need meshloom: `eddy_current_coaxial_line`, `em_driven3d_dielectric_slab`, `em_driven3d_inductive_window`, `em_driven3d_matched_layer`, `em_electrostatics3d_spherical_capacitor`, `finite_plasticity_cavity_block`, `induction_rod_in_solenoid`, `magnetostatics_iron_rod_in_solenoid`, `transient_eddy3d_coaxial_line_sine`
and `transient_eddy3d_rod_step`. So do both 3D heat cards of Studio's Library (*Via in a layer stack* and
*Copper via through a slab*). Frames, plates, shells and the box cavity (`cavity_box`,
`cavity_lossy_slab`) do not.

## How the table is kept current

`tools/capability_table.py` holds the rows. The dimension, time and linearity columns
are written by hand; everything else is checked against the code:

- every document type registered in `simcase.registry` is in exactly one row;
- every public module of `galerkin` is in one row or in a list of infrastructure modules
  (meshes, assembly, solvers), each with a reason;
- the Studio column is computed from the run tables Studio dispatches on, and a registered
  document type named in Studio's source but in none of those tables is reported;
- every validation link points to an existing page and heading.

```sh
python tools/capability_table.py --check   # list every disagreement; exit 1 if any
python tools/capability_table.py --write   # regenerate this table and the summaries
```

CI runs the check. Each message names the document type or module and the line of
`tools/capability_table.py` to change.
