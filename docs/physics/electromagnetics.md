# Electromagnetics

**English** | [한국어](../locales/ko/pages/physics/electromagnetics.md)

[Documentation home](../README.md)

Start with a waveguide cross-section, then choose scalar/vector modes, a wavelength sweep or a rectangular cavity. 2D scattering uses the Python engine only; electrostatics, magnetostatics, axisymmetric and driven 3D documents are listed in the [capability table](../capabilities.md). PML/leaky modes are candidates requiring independent mesh and PML checks, not certified physical poles.

## Execution routes and limits

Waveguide documents and sweeps have JSON/CLI and Studio routes; 3D cavities have JSON/CLI but no Studio route. Read the mode contracts for the limits of each optical study.

## Model documents and workflows

- [Tutorial: analyse your own waveguide](../packages/simcase/waveguide_tutorial.md)
- [Multiphysics documents: a steady temperature into the optical modes, n(T)](../packages/simcase/multiphysics_document.md)
- [Absorbing waveguide modes](../packages/simcase/lossy_modes.md)
- [PML, leaky and constant-radius modes](../packages/simcase/pml_modes.md)
- [Opt-in subspace tracking for vector wavelength sweeps](../packages/simcase/vector_subspace_tracking.md)
- [Rectangular cavity document and results](../packages/simcase/cavity3d.md)


## PCB transmission lines (signal and power integrity)

[Polygon and mask cross-sections](../packages/sipi/polygon_sections.md) share actual material boundaries across quasi-static, dispersive and surface/volume conductor extraction.

[Causal roughness](../packages/sipi/roughness.md) adds constitutive resistance and reactance to the surface model.

- [sipi — quasi-static PCB cross-sections: C, L, G, impedance and coupled-line modes](../packages/sipi/overview.md). Python API and [versioned cross-section JSON with impedance design](../packages/sipi/design.md); [uniform-line networks](../packages/sipi/network.md) accept explicit RLGC for S and Touchstone output. [Frequency-line input models](../packages/sipi/line_model.md) share one mesh for dispersive dielectrics, high-frequency conductor surface loss and RLGC/S. [Finite-metal current diffusion](../packages/sipi/conductor_diffusion.md) extracts series R/L with an explicit magnetic boundary. 3D structures remain unsupported.

## Python contracts and formulations

- [Correlated tolerance studies and fixed-pitch sampling](../packages/sipi/study.md)

- [Vacuum rectangular PEC cavity solver](../packages/galerkin/cavity_solver.md)
- [Material-loaded rectangular cavity solver](../packages/galerkin/material_cavity.md)
- [Tetrahedral mesh format shared by the 3D solvers](../packages/galerkin/mesh3d_format.md)
- [Vector eigenspace reliability](../packages/galerkin/eigenspace_reliability.md)
- [Modal complex coordinates](../packages/galerkin/modal_coordinates.md)
- [Waveguide formulation: modes, derivatives, coupling and the SI/PI path](../packages/galerkin/waveguide_formulation.md)
- [Mode power, overlap and coupling](../packages/galerkin/mode_overlap.md)
- [Stress-optic waveguide modes](../packages/galerkin/stress_optic_modes.md)
- [galerkin — the OpenPhysics finite-element engine](../packages/galerkin/overview.md)


## Validation records

- [galerkin milestone validation (2026-09-05)](../packages/galerkin/milestone_validation.md)
- [Independent validation plan: vacuum PEC rectangular cavities](../packages/galerkin/cavity3d_validation.md)
- [Independent validation of the alternating Kuhn cavity mesh](../packages/galerkin/cavity3d_alternating_validation.md)
- [Rectangular PEC 111 doublet: signed-mean convergence diagnosis](../packages/galerkin/cavity3d_convergence_diagnosis.md)


[Build a model](../modeling/index.md) · [Results and trust](../results/index.md) · [All physics](index.md)

[SIPI DC/AC conductor current diffusion](../packages/sipi/conductor_diffusion.md) uses explicit finite metal volumes and magnetic boundaries; dielectric matching is a separate contract.

[Matched finite-metal/dielectric DC/AC RLGC and versioned JSON](../packages/sipi/volume_line.md).

[Touchstone input and explicit network comparison](../packages/sipi/touchstone.md).

[Terminated network V/I and frequency crosstalk](../packages/sipi/termination.md) use named Thevenin sources and passive impedances; Python only.

- [Saved circuit inputs: extraction/network, sources, loads and crosstalk](../packages/sipi/circuit_document.md)

- [Axisymmetric inductance of a loop current (H_phi): via barrel, plates and coaxial return](../packages/galerkin/axisymmetric_inductance.md)

- [Axisymmetric TM0 in the frequency domain: coaxial and radial ports, open space, S parameters](../packages/galerkin/axisymmetric_tm0.md)

- [Panel electrostatics: the public SI API of the boundary-panel solvers](../packages/galerkin/panel_electrostatics.md)

- [First electrostatics calculation: two traces on a circuit board](../packages/galerkin/electrostatics_tutorial.md)
- [First insulation calculation: a direct voltage on oil and pressboard](../packages/simcase/em_electroquasistatic_tutorial.md)
- [First busbar calculation: alternating current in two copper bars](../packages/simcase/em_eddy_current_tutorial.md)

- [2D electrostatics: conductors at fixed potentials in linear dielectrics](../packages/galerkin/electrostatics.md); as a document: [2D electrostatics documents (`em.electrostatics2d`)](../packages/simcase/em_electrostatics2d.md)
- [Electroquasistatics: charge relaxation and lossy dielectrics, 2D and 3D](../packages/galerkin/electroquasistatic.md); as a document: [2D electroquasistatics documents (`em.transient_electroquasistatic2d`, `em.electroquasistatic2d`)](../packages/simcase/em_electroquasistatic2d.md) and [3D (`em.transient_electroquasistatic3d`, `em.electroquasistatic3d`)](../packages/simcase/em_electroquasistatic3d.md)
- [2D semiconductor drift–diffusion: steady pn junctions, diodes and MOS capacitors](../packages/galerkin/semiconductor.md)

- [2D magnetostatics: planar A_z and axisymmetric A_phi, the inductance matrix](../packages/galerkin/magnetostatics.md); as a document: [2D magnetostatics documents (`em.magnetostatics2d`)](../packages/simcase/em_magnetostatics2d.md)

- [2D transient eddy currents](../packages/galerkin/transient_eddy_current.md); as a document: [2D transient eddy currents (`em.transient_eddy2d`)](../packages/simcase/em_transient_eddy2d.md)
- [Circuits coupled to 2D transient eddy currents](../packages/galerkin/circuit_eddy_current.md)
- [Circuits coupled to a 2D rotating machine: rectifiers and drives](../packages/galerkin/circuit_rotating_machine.md)
- [Circuits coupled to 3D transient eddy currents](../packages/galerkin/circuit_eddy_current_3d.md)

- [First motor calculation: flux lines and torque](../packages/galerkin/rotating_machine_tutorial.md)

- [2D rotating machines: a turning rotor, torque, back-EMF and cogging](../packages/galerkin/rotating_machine.md); as a document: [2D rotating machines (`em.rotating_machine2d`, `em.rotating_machine_static2d`)](../packages/simcase/em_rotating_machine2d.md)

- [3D electrostatics and the capacitance matrix](../packages/galerkin/electrostatics_3d.md); as a document: [3D electrostatics documents (`em.electrostatics3d`)](../packages/simcase/em_electrostatics3d.md)
- [Electrostatic force on conductors and dielectric bodies](../packages/galerkin/electrostatic_force.md)
- [First electrostatic actuator: a beam that snaps down](../packages/galerkin/electrostatic_actuation_tutorial.md)

- [Electrostatic actuation and pull-in in 2D](../packages/galerkin/electrostatic_actuation.md); as a document: [`em.electrostatic_actuation2d`](../packages/simcase/em_electrostatic_actuation2d.md)
- [Electrostatic actuation, pull-in and natural frequencies in 3D, with an initial stress](../packages/galerkin/electrostatic_actuation3d.md)

- [3D magnetostatics](../packages/galerkin/magnetostatics_3d.md), [3D eddy currents](../packages/galerkin/eddy_current_3d.md) and [3D transient eddy currents](../packages/galerkin/transient_eddy_current_3d.md); as documents: [3D magnetostatics and eddy-current documents (`em.magnetostatics3d`, `em.eddy_current3d`)](../packages/simcase/em_magnetic3d.md) [3D transient eddy currents (`em.transient_eddy3d`)](../packages/simcase/em_transient_eddy3d.md) and [3D steady moving conductors (`em.moving_conductor3d`)](../packages/simcase/em_moving_conductor3d.md)
- [Charged particles in given electric and magnetic fields](../packages/galerkin/particle_tracing.md); as a document: [3D particle and ray tracing documents (`em.charged_particles3d`)](../packages/simcase/tracing3d.md)
- [First ray tracing: a flat rod that focuses light](../packages/galerkin/ray_tracing_tutorial.md)
- [Rays of geometrical optics through lenses and graded media](../packages/galerkin/ray_tracing.md);
as a document: [3D particle and ray tracing documents (`em.rays3d`)](../packages/simcase/tracing3d.md)

- [2D eddy currents: the series impedance matrix of long conductors, skin and proximity effects](../packages/galerkin/eddy_current.md); as a document: [2D eddy currents at a frequency (`em.eddy_current2d`)](../packages/simcase/em_eddy_current2d.md)

- [Axisymmetric eddy currents: coil impedance over conducting plates and cylinders](../packages/galerkin/eddy_current_axisymmetric.md)

- [Core loss of a computed magnetic field: Steinmetz, iGSE and Bertotti separation](../packages/galerkin/core_loss.md)

- [Homogeneous Laplace boundary panels: contract and validation](../packages/galerkin/laplace_boundary.md)

- [Two-ground homogeneous Laplace panels](../packages/galerkin/two-ground.md)

- [Homogeneous Laplace panels with no grounded wall (unbacked lines)](../packages/galerkin/open-box.md)
