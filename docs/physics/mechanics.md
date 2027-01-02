# Mechanics and thermal coupling

**English** | [한국어](../locales/ko/pages/physics/mechanics.md)

[Documentation home](../README.md)

Choose plane stress or plane strain and define displacement constraints and loads. Prescribed-temperature mechanics, steady heat-to-mechanics and selected transient-heat snapshots are distinct explicit workflows on the same mesh.

## First Python calculations

- [Tutorial: stress in a bracket from a STEP file](../packages/galerkin/step_stress_tutorial.md)
- [First 3D stress document: a loaded steel arm](../packages/simcase/mechanics_elasticity3d_tutorial.md)
- [First 3D thermal stress document: a strip of two metals](../packages/simcase/mechanics_thermoelastic3d_tutorial.md)
- [First moisture documents: plastic on copper in damp air](../packages/simcase/moisture3d_tutorial.md)
- [First 3D vibration document: how a steel arm rings](../packages/simcase/mechanics_modes3d_tutorial.md)
- [Tutorial: effective properties of one cell, against laminate theory](../packages/galerkin/unit_cell_tutorial.md)
- [3D loads and displacement constraints](../packages/galerkin/elasticity3d.md)
- [Natural frequencies and mode shapes of a supported solid](../packages/galerkin/structural_modes3d.md)
- [Modes of an assembly of reduced parts (Craig–Bampton)](../packages/galerkin/substructuring3d.md)
- [Cyclic symmetry: a wheel from one sector](../packages/galerkin/cyclic_symmetry3d.md)
- [Submodelling: a fine piece of a coarse model](../packages/galerkin/submodel3d.md)
- [State-space models of vibrating parts, and joining them](../packages/galerkin/structural_state_space3d.md)
- [State-space models from documents (`mechanics.state_space3d`)](../packages/simcase/state_space3d.md)
- [Natural frequencies of a solid under static load](../packages/galerkin/prestressed_modes3d.md)
- [Harmonic response of a solid under static load](../packages/galerkin/prestressed_harmonic3d.md)
- [Modes, Campbell diagram and critical speeds of a spinning solid](../packages/galerkin/rotating_modes3d.md)
- [Bolt preload, rigid and distributing links, point springs](../packages/galerkin/structural_connections3d.md)
- [Displacement and stress under harmonic loading](../packages/galerkin/structural_harmonic3d.md)
- [Response PSD and RMS under random base acceleration](../packages/galerkin/random_vibration3d.md)
- [Peak response to a seismic or shock design spectrum (SRSS, CQC)](../packages/galerkin/response_spectrum3d.md)
- [Compute 3D thermal stress in a powered conductor](../packages/galerkin/electrothermomechanical_3d.md)
- [Track thermal stress as a 3D heater switches on and off](../packages/galerkin/transient_heater_3d.md)
- [Fatigue life from a stress history: rainflow counting and Miner damage](../packages/galerkin/fatigue.md)
- [Stress intensity factors along a 3D crack front](../packages/galerkin/fracture3d.md)
- [Fatigue crack growth life by the Paris law](../packages/galerkin/crack_growth.md)

- [First thermal expansion calculation: heat then mechanics](../packages/galerkin/thermoelastic_tutorial.md)
- [First layout optimization: a stiff cantilever](../packages/galerkin/topology_optimization_tutorial.md)
- [First contact calculation: a roller on a block](../packages/galerkin/contact2d_tutorial.md)
- [First large deformation: a soft strip bent far](../packages/galerkin/hyperelasticity3d_tutorial.md)
- [First vibration under load: a strip that changes pitch](../packages/galerkin/prestressed_modes3d_tutorial.md)
- [First spinning part: when does a blade resonate?](../packages/galerkin/rotating_modes3d_tutorial.md)

## Execution routes and limits

Static linear elasticity of one homogeneous rectangle or of named material regions, and steady
heat followed by thermal stress on the same mesh, also run headless from JSON/CLI
([linear elasticity and thermoelastic documents](../packages/simcase/mechanics2d.md), format
0.3, every value with its unit: plane stress or strain, prescribed displacement components,
Cartesian tractions, gauge pressures on named region boundaries, constant body force, heat data
per side or boundary); prescribed-temperature and transient 2D heat-to-mechanics stay
Python-only. Studio builds and runs most 3D structural document types in its
[3D model](../packages/simcase/studio_3d.md#structure-and-natural-frequencies); it has no 2D elasticity form.
These 2D documents are linear and small-strain; their heat-to-mechanics is one-way, with no mechanical feedback to heat. The steady coupled workflow does not inherit the separate flux/Robin/traction extensions. Transient snapshots are quasistatic, not structural dynamics.

## JSON/CLI documents

- [Linear elasticity and thermoelastic documents](../packages/simcase/mechanics2d.md)
- [Natural frequencies of a supported 3D component (`mechanics.modes3d`)](../packages/simcase/mechanics_modes3d.md):
  one `3d` component, per-material E, ν and density, fixed and roller supports, the lowest modes
- [Peak response of a 3D component to a design spectrum (`mechanics.response_spectrum3d`)](../packages/simcase/mechanics_response_spectrum3d.md):
  one supported `3d` component shaken at its base, the lowest modes combined by SRSS or CQC
- [RMS response of a 3D component to random base vibration (`mechanics.random_vibration3d`)](../packages/simcase/mechanics_random_vibration3d.md):
  one supported `3d` component shaken at its base, a one-sided acceleration density, response densities at named nodes
- [Natural frequencies of a 3D component under static load (`mechanics.prestressed_modes3d`)](../packages/simcase/mechanics_prestressed_modes3d.md):
  tractions, pressures, a body force or a thermal prestress, four- or ten-node tetrahedra
- [A mesh file as the geometry of a document (`geometry.mesh_file`)](../packages/simcase/mesh_file.md):
  static stress, natural frequencies and wheels on a mesh from Gmsh, Abaqus, Nastran or Exodus
- [Natural frequencies of a wheel from one sector (`mechanics.cyclic_modes3d`)](../packages/simcase/mechanics_cyclic3d.md):
  a bladed disc at rest, spinning or hot, by harmonic index
- [Static stress of a wheel from one sector (`mechanics.cyclic_elasticity3d`)](../packages/simcase/mechanics_cyclic3d.md#static-loads):
  its own spin, and loads that differ between the sectors
- [Harmonic response of a 3D component under static load (`mechanics.prestressed_harmonic3d`)](../packages/simcase/mechanics_prestressed_harmonic3d.md):
  a constant set of loads that gives the stress and a harmonic one that shakes the body, Rayleigh damping
- [Vibration of a spinning 3D component (`mechanics.rotating_modes3d`)](../packages/simcase/mechanics_rotating_modes3d.md):
  Campbell diagram, whirl in both frames, stability and critical speeds
- [Linear buckling of a supported 3D component (`mechanics.buckling3d`)](../packages/simcase/mechanics_buckling3d.md):
  one `3d` component, per-material E and ν, fixed and roller supports, the lowest positive load factors of its loads
- [Topology optimization of a 3D component (`mechanics.topology3d`)](../packages/simcase/mechanics_topology3d.md):
  one solid material in one `3d` component, fixed supports, the stiffest layout at a volume fraction
- [Topology optimization of a 2D component (`mechanics.topology2d`)](../packages/simcase/mechanics_topology2d.md):
  one solid material in one `2d` component, plane stress or strain, supports by component, the stiffest layout at a volume fraction
- [Delamination of a 2D interface (`mechanics.cohesive2d`)](../packages/simcase/mechanics_cohesive2d.md):
  a mixed-mode cohesive law between two regions of one `2d` component, initial cracks, a path of controlled displacements
- [Delamination of a 3D interface (`mechanics.cohesive3d`)](../packages/simcase/mechanics_cohesive3d.md):
  the same law between two layers of one `3d` component, cracks drawn as regions, the front in strips across the width
- [Stress intensity factors of a crack in a box (`mechanics.crack3d`)](../packages/simcase/mechanics_crack3d.md):
  a surface, embedded or full-width crack in a box; the run makes the mesh
- [Fatigue life of a crack in a box (`results.crack_growth`)](../packages/simcase/crack_life.md):
  Paris law over K solved at several sizes of a full-width, circular or surface crack
- [Effective properties of periodic unit cells (`mechanics.homogenization2d`, `mechanics.homogenization3d`, `thermal.homogenization2d`, `thermal.homogenization3d`)](../packages/simcase/homogenization.md):
  effective stiffness or conductivity of one `2d` or `3d` cell of material regions, whole or mirrored from its quarter or octant
- [Harmonic response of a supported 3D component (`mechanics.harmonic3d`)](../packages/simcase/mechanics_harmonic3d.md):
  one `3d` component, per-material E, ν and density, fixed and roller supports, in-phase loads at given frequencies, Rayleigh damping
- [Vibro-acoustic response of a 3D component (`mechanics.vibroacoustic3d`)](../packages/simcase/mechanics_vibroacoustic3d.md):
  one `3d` component of solid and fluid regions, supports and loads on the solid, acoustic conditions on the fluid, in-phase drives at given frequencies
- [A solid vibrating in an unbounded fluid, and its sound (`mechanics.vibroacoustic_exterior3d`)](../packages/simcase/mechanics_vibroacoustic_exterior3d.md):
  one solid `3d` component in air or water, loads or an incident wave, radiated power and pressure at points in the fluid
- [Sound with viscous and thermal wall losses (`acoustics.thermoviscous2d`)](../packages/simcase/acoustics_thermoviscous2d.md):
  one gas in a `2d` or `axisymmetric` component, drives and impedances at given frequencies, losses and transmission
- [Acoustic pressure and modes of a 3D fluid (`acoustics.pressure3d`, `acoustics.modes3d`)](../packages/simcase/acoustics3d.md):
  one `3d` component of fluid regions, pressure, normal velocity and impedance per boundary, driven response at given frequencies or cavity modes
- [Transient response of a supported 3D component (`mechanics.transient3d`)](../packages/simcase/mechanics_transient3d.md):
  one `3d` component, per-material E, ν and density, fixed and roller supports, step loads from rest, Rayleigh damping
- [Fatigue life from a document's stress history (`results.fatigue`)](../packages/simcase/fatigue_life.md):
  rainflow counting and Miner's sum over the thermal cycle or the vibration a 3D transient document stores
- [Static piezoelectricity of a supported 3D component (`piezoelectric.static3d`)](../packages/simcase/piezoelectric_static3d.md):
  one `3d` component, full piezoelectric tensors per material, fixed and roller supports, voltage and floating electrodes
- [Resonance and antiresonance of a piezoelectric 3D component (`piezoelectric.modes3d`)](../packages/simcase/piezoelectric_modes3d.md):
  a terminal electrode shorted and open, pairs checked by MAC, the effective coupling of each pair, lossless
- [Harmonic response and admittance of a piezoelectric 3D component (`piezoelectric.harmonic3d`)](../packages/simcase/piezoelectric_harmonic3d.md):
  response at a list of frequencies, lossless or with material losses, admittance and impedance of a driven electrode
- [Static stress under loads on a 3D component (`mechanics.elasticity3d`)](../packages/simcase/mechanics_elasticity3d.md):
  one `3d` component, per-material E and ν, fixed and roller supports, traction, gauge pressure and a body force
- [Bolts, joints, links and springs of a 3D component](../packages/simcase/mechanics_connections3d.md):
  bolt preload and how it changes under load, a warning where a joint opens, rigid and distributing links, springs, point masses
- [J2 plasticity of a 3D component along a load path (`mechanics.plasticity3d`)](../packages/simcase/mechanics_plasticity3d.md):
  one `3d` component, per-material E, ν, yield stress and linear hardening, supports and prescribed displacements, loading, unloading and reversal
- [Finite-strain J2 plasticity of a 3D component (`mechanics.finite_strain_plasticity3d`)](../packages/simcase/mechanics_finite_plasticity3d.md):
  one `3d` component, F = Fe Fp with logarithmic elastic strain, per-material E, ν, yield stress and linear isotropic hardening, dead nominal traction, ten-node mean-dilatation tetrahedra, curved spherical cavities, a stopped path kept as a partial result
- [Cyclic plasticity of a 3D metal part (Chaboche)](../packages/galerkin/chaboche_plasticity3d.md):
  hysteresis loops, cyclic hardening or softening and ratcheting along a load path, small strain
- [Plasticity of 3D soil, rock and concrete (Drucker–Prager)](../packages/galerkin/drucker_prager3d.md):
  Mohr–Coulomb constants, a separate dilation angle and cohesion hardening along a load path, small strain
- [Large deformation of a hyperelastic 3D component (`mechanics.hyperelasticity3d`)](../packages/simcase/mechanics_hyperelasticity3d.md):
  one `3d` component, Neo-Hookean, Mooney–Rivlin or Ogden, per-material E and ν, supports and prescribed displacements, dead nominal traction and body force, load steps
- [Contact of 3D bodies, frictionless or with Coulomb friction (`mechanics.contact3d`)](../packages/simcase/mechanics_contact3d.md):
  the separate bodies of one `3d` component, or a body and a rigid plane or sphere, per-material E and ν, small strain, Coulomb friction along a load path
- [Contact of planar bodies, small or large sliding (`mechanics.contact2d`)](../packages/simcase/mechanics_contact2d.md):
  the separate bodies of one `2d` component, or a body and a rigid line or cylinder, per-material E and ν, plane stress or strain, small or large sliding, Coulomb friction along a load path of load factors and rigid translations
- [Steady heat, then thermal stress, on a 3D component (`mechanics.thermoelastic3d`)](../packages/simcase/mechanics_thermoelastic3d.md):
  one `3d` component, per-material E, ν and α, fixed and roller supports, no loads yet
- [Plates and shells on a rectangle document (`mechanics.plate2d`, `mechanics.shell3d`)](../packages/simcase/mechanics_shell.md):
  isotropic Mindlin and laminated plates; isotropic and laminated shells on a plane, cylinder or sphere
- [Named laminates, ply strengths and failure on plates and shells](../packages/simcase/mechanics_laminate.md):
  reserve factors by five criteria, and a ply-discount study on shells
- [Frequencies and buckling of plates and shells (`mechanics.plate_modes2d`, `mechanics.plate_buckling2d`, `mechanics.shell_modes3d`, `mechanics.shell_buckling3d`)](../packages/simcase/mechanics_shell_modes.md):
  the lowest frequencies, or how many times the loads can grow before the perfect shape buckles
- [2D porous media (`flow.darcy2d`, `flow.darcy_transient2d`, `mechanics.poroelasticity2d`)](../packages/simcase/porous2d.md):
  steady and transient Darcy flow and quasi-static Biot consolidation on a rectangle or a 2d component, with time tables
- [Phase-field brittle fracture of a 2D component (`mechanics.phase_field_fracture2d`)](../packages/simcase/mechanics_phase_field_fracture2d.md):
  one `2d` component, AT1 or AT2, a tension–compression split, the length scale and Gc with no default, straight initial cracks, a load path; damage, reactions and energies per step
- [Experimental: a laminate pulled until it breaks (`mechanics.laminate_damage2d`)](../packages/simcase/mechanics_laminate_damage2d.md)
- [Phase-field brittle fracture of a 3D component (`mechanics.phase_field_fracture3d`)](../packages/simcase/mechanics_phase_field_fracture3d.md):
  one `3d` component, AT1 or AT2, a tension–compression split, the length scale and Gc with no default, planar polygon initial cracks, a load path; the saved size and run cost estimated before the solve; damage, reactions and energies per step
- [3D frames (`mechanics.frame3d`, `mechanics.frame_modes3d`, `mechanics.frame_buckling3d`)](../packages/simcase/frame3d.md):
  frames of named nodes and members, written as JSON: statics, natural frequencies and linear buckling
- [Large-displacement 3D frames (`mechanics.frame_large_displacement3d`)](../packages/simcase/frame_large_displacement3d.md):
  the static path of the same frames under large displacements and rotations, by load control or arc length; limit points, bifurcations and stopped paths
- [Shells with large deflection, through buckling (`mechanics.shell_large_displacement3d`)](../packages/simcase/shell_large_displacement3d.md):
  the document of a shell followed while its load grows, past buckling and snap-through

## Python contracts and formulations

- [Natural frequencies of plates and shells](../packages/galerkin/plate_shell_modes.md)
- [Linear buckling of plates and shells](../packages/galerkin/plate_shell_buckling.md)
- [Shells with large deflection, through buckling](../packages/galerkin/shell_path.md)
- [Two-dimensional small-strain elasticity](../packages/galerkin/elasticity2d.md)
- [Cartesian boundary traction for 2D elasticity](../packages/galerkin/elasticity_traction.md)
- [Prescribed-temperature thermoelasticity (2D mechanical stage)](../packages/galerkin/prescribed_temperature_thermoelasticity.md)
- [Prescribed-temperature thermoelasticity with total mechanical traction](../packages/galerkin/thermoelastic_traction.md)
- [Explicit steady heat → thermoelastic mechanics](../packages/galerkin/thermal_mechanical_workflow.md)
- [Transient heat to quasistatic mechanics](../packages/galerkin/transient_thermal_mechanical.md)
- [Piecewise-constant materials on named regions](../packages/galerkin/multimaterial.md)
- [Two-dimensional steady Stokes (creeping) flow](../packages/galerkin/stokes.md); as a document: [2D flow documents (`flow.stokes2d`)](../packages/simcase/flow2d.md)
- [Two-dimensional variably saturated flow in soils (Richards equation)](../packages/galerkin/richards.md) (van Genuchten and Gardner soils, seepage faces; as a document: [`flow.richards2d`](../packages/simcase/richards2d.md))
- [Three-dimensional variably saturated flow (Richards equation)](../packages/galerkin/richards3d.md) (the 2D engine's soils and rules on tetrahedra, totals; no atmospheric boundary yet)
- [Two-dimensional steady Navier–Stokes flow](../packages/galerkin/navier_stokes.md); as a document: [`flow.navier_stokes2d`](../packages/simcase/flow2d.md#navierstokes-flownavier_stokes2d)
- [Two-dimensional RANS with the Spalart–Allmaras model](../packages/galerkin/rans.md) (experimental: the turbulent flat plate converges, but its c_f is not yet grid-converged within the registered 2 %)
- [Two-dimensional RANS with Menter's k-omega SST model](../packages/galerkin/rans_sst.md) (experimental)
- [Two-dimensional steady natural convection (Boussinesq)](../packages/galerkin/buoyant_flow.md) (laminar; flow and heat solved together in fluid and solid regions)
- [Two-dimensional transient natural convection (Boussinesq)](../packages/galerkin/transient_buoyant_flow.md) (laminar; BDF2 in time, restarts that continue BDF2)
- [Three-dimensional steady natural convection (Boussinesq)](../packages/galerkin/buoyant_flow3d.md) (laminar; flow and heat solved together in fluid and solid regions on tetrahedra)
- [Steady two-dimensional fluid–structure interaction](../packages/galerkin/fsi.md) (a St. Venant–Kirchhoff solid in a laminar flow; steady only)
- [Electrostatic actuation and pull-in in 2D](../packages/galerkin/electrostatic_actuation.md)
- [Steady three-dimensional fluid–structure interaction](../packages/galerkin/fsi3d.md) (a hyperelastic solid in a laminar flow; steady only)
- [Transient three-dimensional fluid–structure interaction](../packages/galerkin/fsi3d_transient.md) (a dynamic St. Venant–Kirchhoff solid in a laminar flow on a moving mesh)
- [Electrostatic actuation, pull-in and natural frequencies in 3D, with an initial stress](../packages/galerkin/electrostatic_actuation3d.md)
- [Three-dimensional steady Stokes flow](../packages/galerkin/stokes3d.md); as a document: [3D flow documents (`flow.stokes3d`)](../packages/simcase/flow3d.md)
- [Three-dimensional steady Navier–Stokes flow](../packages/galerkin/navier_stokes3d.md); as a document: [`flow.navier_stokes3d`](../packages/simcase/flow3d.md#navierstokes-flownavier_stokes3d)
- Transient Navier–Stokes flow as a document, 2D and 3D: [transient flow documents (`flow.transient_navier_stokes2d`, `flow.transient_navier_stokes3d`)](../packages/simcase/transient_flow.md)
- Fluid–structure interaction as a document, 2D steady and transient: [fluid–structure documents (`fsi.steady2d`, `fsi.transient2d`)](../packages/simcase/fsi2d.md)
- Liquid metal in a magnetic field as a document: [liquid-metal documents (`flow.mhd_duct2d`, `flow.mhd2d`)](../packages/simcase/mhd2d.md)
- Liquid metal through the end of a magnet in 3D, as a document: [3D liquid-metal duct (`flow.mhd3d`)](../packages/simcase/mhd3d.md)
- Heat in a liquid-metal duct, as a document: [heat in liquid-metal ducts (`thermal.mhd_duct2d`)](../packages/simcase/mhd_duct_heat2d.md)
- The oil film of a ball or roller contact as a document: [lubricated contact documents (`mechanics.elastohydrodynamic_contact`)](../packages/simcase/elastohydrodynamic_contact.md)
- [Three-dimensional transient Navier–Stokes flow](../packages/galerkin/transient_navier_stokes3d.md)
- [Small particles carried by a given flow](../packages/galerkin/particle_tracing.md); as a document: [3D particle and ray tracing documents (`flow.particles3d`)](../packages/simcase/tracing3d.md)
- [Two-dimensional plane-strain piezoelectricity](../packages/galerkin/piezoelectric.md)
- [Three-dimensional piezoelectricity](../packages/galerkin/piezoelectric3d.md)
- [Two-dimensional transient Navier–Stokes flow](../packages/galerkin/transient_navier_stokes.md)
- [Two-dimensional flow on a moving mesh and solid dynamics](../packages/galerkin/ale_navier_stokes.md) (arbitrary Lagrangian–Eulerian flow, St. Venant–Kirchhoff elastodynamics)


## Validation records

- [Independent acceptance of 2D elasticity](../packages/galerkin/elasticity2d_independent_validation.md)
- [Independent acceptance of boundary traction](../packages/galerkin/elasticity_traction_independent_validation.md)
- [Independent prescribed-temperature mechanical-stage acceptance](../packages/galerkin/prescribed_temperature_thermoelasticity_independent_validation.md)
- [Independent prescribed-temperature thermoelastic traction acceptance](../packages/galerkin/thermoelastic_traction_independent_validation.md)
- [Independent steady heat → mechanical workflow acceptance](../packages/galerkin/thermal_mechanical_independent_validation.md)
- [Verification collection: published problems to run yourself, by field](../packages/galerkin/verification_collection.md)
- [Public-reference benchmarks: bimetal strip, NAFEMS T4, LE1, LE10, Schäfer–Turek 2D-1 and a measured warpage](../packages/galerkin/public_benchmarks.md)


[Build a model](../modeling/index.md) · [Results and trust](../results/index.md) · [All physics](index.md)
