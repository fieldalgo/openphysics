# galerkin — the OpenPhysics finite-element engine

**English** | [한국어](../../locales/ko/pages/packages/galerkin/overview.md)

[Suite documentation](https://github.com/fieldalgo/openphysics/blob/main/docs/README.md)

A finite-element solver engine written in pure Python (numpy + scipy.sparse),
built with an analytical-validation-first approach. It covers 2D
electromagnetics, 3D cavity eigenmodes, steady and transient 2D heat
conduction, static 2D elasticity and one-way heat-to-mechanics workflows. Its
only runtime dependencies are numpy and scipy.

## What it solves

Each standalone submodule is imported explicitly. Its contract defines units,
inputs, results and limits; its validation report records the independent
references and fixed thresholds.

| Problem | Entry point | Contract and validation | Example |
|---|---|---|---|
| 2D electrostatics and frequency-domain waves with absorbing boundaries or a cylindrical PML | the internal `galerkin.kernels` (`radial_pml_coeffs`, `assemble_stiffness`, `solve_dirichlet`) | [Milestone validation](milestone_validation.md) | `examples/galerkin/coax_convergence.py`, `examples/galerkin/cylinder_scattering_pml.py` |
| 2D electrostatics with conductors as node sets, free charge and insulated exterior; Maxwell capacitance matrix checked by the energy and charge routes, real or lossy complex permittivity | `solve_electrostatics`, `capacitance_matrix` | [Contract and gates](electrostatics.md) | — |
| Axisymmetric electrostatics on (r, z) meshes: charges in C, energy in J and the capacitance matrix in F over the full revolution; no condition on the axis | `solve_electrostatics(..., coordinate_system="axisymmetric")` → `AxisymmetricElectrostaticsResult`, `capacitance_matrix(..., coordinate_system="axisymmetric")` | [Contract and validation](electrostatics_axisymmetric.md) | — |
| Axisymmetric electrostatics in open space: the exact Dirichlet-to-Neumann map on a sphere or hemisphere (insulated or grounded plane), `V -> 0` at infinity | `solve_electrostatics(..., open_boundary=tag)`, `capacitance_matrix(..., open_boundary=tag)` | [Contract and validation](electrostatics_open_boundary.md) | — |
| Axisymmetric inductance of a current in the (r, z) plane (via barrel, plates, coaxial return): `H_phi = psi/r`, exact in current-free regions, P1 `H_phi` in conductors at direct current or perfect conductors; inductance in H and DC resistance in Ohm | `galerkin.axisymmetric_inductance.solve_axisymmetric_inductance` → `AxisymmetricInductanceResult` | [Contract and validation](axisymmetric_inductance.md) | — |
| Axisymmetric TM0 fields in the frequency domain: S parameters of coaxial and radial ports and an open sphere (exact multipole boundary), lossy regions, exp(−iωt); E on edge elements with the 2 pi r measure | `galerkin.axisymmetric_tm0.solve_axisymmetric_tm0` → `AxisymmetricTM0Result` | [Contract and validation](axisymmetric_tm0.md) | — |
| Quadratic (P2) electrostatics, planar, axisymmetric and in open space: capacitance at order 4 where boundaries are straight | `solve_electrostatics(..., element_order=2)`, `capacitance_matrix(..., element_order=2)` | [Contract and observed orders](electrostatics_p2.md) | — |
| Quadratic (P2) steady heat, planar and axisymmetric, straight-sided or curved (isoparametric) along circles: L2 order 3 and H1 order 2 on curved boundaries | `solve_steady_heat(..., element_order=2, curved_edges=...)` | [Contract and validation](thermal_p2.md) | — |
| Quadratic (P2) plane elasticity, plane strain or stress, straight-sided or curved (isoparametric) along circles: L2 order 3 and H1 order 2 on curved boundaries (Lamé, Kirsch, manufactured) | `solve_elasticity(..., element_order=2, curved_edges=...)` | [Contract and validation](elasticity_p2.md) | — |
| User-defined linear PDEs as weak forms: P1/P2 scalar or vector fields on triangles and tetrahedra, mass, tensor diffusion, advection, reaction, Neumann/Robin and Dirichlet data; direct or AMG solve | `galerkin.weak_form.FunctionSpace`, `solve`, `assemble_matrix`, `assemble_vector` | [Contract and validation](weak_form.md) | — |
| 3D electrostatics on P1 tetrahedra: conductors as node sets, charges in C, energy in J and the Maxwell capacitance matrix in F checked by the energy and charge routes, real or lossy complex permittivity | `galerkin.electrostatics3d.solve_electrostatics_3d`, `capacitance_matrix_3d` | [Contract and validation](electrostatics_3d.md) | — |
| 3D electrostatics in open space: the mesh ends on a sphere and a Kelvin-transformed image ball carries the exterior exactly, `V -> 0` at infinity, charge at infinity reported | `galerkin.electrostatics3d_open.solve_electrostatics_3d_open`, `capacitance_matrix_3d_open`, `kelvin_image_mesh` | [Contract and validation](electrostatics_3d_open.md) | — |
| Electrostatic force on conductors and rigid dielectric bodies by virtual work: force per body and per node; planar, axisymmetric (P1, P2, curved P2) and 3D (P1) | `galerkin.electrostatic_force.solve_electrostatic_force`, `solve_electrostatic_force_3d` | [Contract and validation](electrostatic_force.md) | — |
| Electrostatic actuation in 2D: an elastic electrode coupled with the field in its gap, the voltage–displacement curve through pull-in, stability and natural frequencies at a fixed voltage | `galerkin.electrostatic_actuation.solve_electrostatic_actuation_2d`, `electrostatic_actuation_path_2d`, `solve_electrostatic_actuation_modes_2d` | [Contract and validation](electrostatic_actuation.md) | — |
| Electroquasistatics, 2D (planar, axisymmetric) and 3D: conduction and polarization together; the potential, interface charge and delivered charge after a voltage step, or the admittance matrix and loss at one frequency; metal and insulator at any ratio of conductivities | `galerkin.electroquasistatic.solve_transient_electroquasistatic`, `solve_harmonic_electroquasistatic`, `admittance_matrix`; the same with `_3d` in `galerkin.electroquasistatic3d` | [Contract and validation](electroquasistatic.md) | — |
| Electrostatic actuation of stiff structures in 3D, with a uniform initial stress: the voltage–displacement curve through pull-in, the usable limit and natural frequencies at a fixed voltage; surface ripples are not judged | `galerkin.electrostatic_actuation3d.solve_electrostatic_actuation_3d`, `electrostatic_actuation_path_3d`, `solve_electrostatic_actuation_modes_3d` | [Contract and validation](electrostatic_actuation3d.md) | — |
| 2D linear magnetostatics, planar `A_z` (per metre of depth) and axisymmetric `A_phi` (full revolution): `B`, `H`, energy and the inductance matrix checked by the energy and flux-linkage routes; flux walls, magnetic walls and region `mu_r`; nonlinear B-H curves by Newton with the incremental inductance | `galerkin.magnetostatics.solve_magnetostatics`, `inductance_matrix`, `incremental_inductance_matrix` | [Contract and validation](magnetostatics.md) | — |
| 2D steady Stokes flow on Taylor–Hood (P2–P1) triangles, per metre of depth: velocity, pressure, flow rates, wall shear and viscous dissipation; prescribed velocity, traction (stress-free, pressure outlet) and region viscosity | `galerkin.stokes.solve_stokes` | [Contract and validation](stokes.md) | — |
| 3D steady Stokes flow on Taylor–Hood (P2–P1) tetrahedra: velocity, pressure, flow rates, wall shear and viscous dissipation; per-component prescribed velocity (slip walls), traction and region viscosity | `galerkin.stokes3d.solve_stokes_3d` | [Contract and validation](stokes3d.md) | — |
| 2D steady incompressible Navier–Stokes flow on Taylor–Hood (P2–P1) triangles, per metre of depth: Picard then Newton with the exact Jacobian, the Stokes boundary conditions and results, residual history; continuation through an initial velocity | `galerkin.navier_stokes.solve_navier_stokes` | [Contract and validation](navier_stokes.md) | — |
| 2D steady non-Newtonian (generalized Newtonian) flow on Taylor–Hood (P2–P1) triangles, per metre of depth: power law, Carreau, Carreau–Yasuda, Cross, regularized Bingham and Herschel–Bulkley laws per region, an Arrhenius shift for a given temperature; Newton with the exact viscosity derivative, line search and continuation; shear rate, viscosity, yielded map | `galerkin.non_newtonian.solve_non_newtonian_flow` | [Contract and validation](non_newtonian.md) | — |
| 2D steady viscoelastic flow (Oldroyd-B, Giesekus) on Taylor–Hood (P2–P1) triangles, per metre of depth: log-conformation stress (P1 with SUPG), DEVSS-G, exact Newton with line search and continuation in the relaxation time, a refusal naming the high-Weissenberg-number problem; conformation, polymer stress, first normal stress difference, drag | `galerkin.viscoelastic_flow2d.solve_viscoelastic_flow` | [Contract and validation](viscoelastic_flow2d.md) | — |
| 2D steady incompressible RANS with the Spalart–Allmaras model (SA-neg, noft2) on Taylor–Hood (P2–P1) triangles with P2 ν̃, per metre of depth: metric-tensor SUPG and a gradient-jump penalty, Newton with pseudo-transient continuation, exact wall distance, wall shear and c_f. Experimental: the turbulent flat plate converges but c_f is not yet grid-converged within the registered 2 % | `galerkin.rans.solve_rans_spalart_allmaras_2d` | [Contract and validation](rans.md) | — |
| 2D steady incompressible RANS with Menter's k-omega SST model (SSTm, 1994) on the same elements, with g = ω^(−1/2) as unknown, per metre of depth. Experimental: a flat plate agrees with the published c_f within 0.6 %, from a suitable start; no separated flow | `galerkin.rans_sst.solve_rans_k_omega_sst_2d` | [Contract and validation](rans_sst.md) | — |
| 2D fluid–structure interaction, per metre of depth: Taylor–Hood flow on the deformed fluid region coupled to a plane-strain St. Venant–Kirchhoff solid (P2, total Lagrangian) by partitioned Dirichlet–Neumann iteration; steady with Aitken relaxation (the Turek–Hron FSI1 benchmark), transient with BDF2 ALE flow, Newmark solid and IQN-ILS (FSI3 on the coarsest mesh) | `galerkin.fsi.solve_fsi_steady_2d`, `solve_transient_fsi_2d`, `solve_st_venant_kirchhoff_2d` | [Contract and validation](fsi.md) | — |
| 2D steady laminar natural convection (Boussinesq), per metre of depth: Taylor–Hood flow in the fluid regions and P2 temperature in fluid and solid regions, solved together by Newton's method with gravity continuation; the side-heated square cavity at Ra 1e3–1e6; temperature-dependent viscosity and conductivity as laws (`galerkin.property_laws`: Sutherland, a general law, a physmat table) | `galerkin.buoyant_flow.solve_buoyant_flow` | [Contract and validation](buoyant_flow.md) | — |
| 2D transient laminar natural convection (Boussinesq), per metre of depth: the steady engine's discretization with backward Euler then BDF2 in time, Newton with the exact Jacobian in every step, time-dependent boundary data and sources, restarts that continue BDF2, probes and heat rates per step | `galerkin.transient_buoyant_flow.solve_transient_buoyant_flow` | [Contract and validation](transient_buoyant_flow.md) | — |
| 2D steady laminar natural convection of an ideal gas with variable density (low Mach), per metre of depth: rho = P/(R T) with one thermodynamic pressure per enclosed fluid part, fixed by its mass or given (vented), Taylor–Hood flow and P2 temperature with conducting solids, full Newton with the bordered pressure unknowns and gravity continuation; the Le Quéré et al. (2005) cavity at ε 0.6 | `galerkin.low_mach_buoyant_flow.solve_low_mach_buoyant_flow` | [Contract and validation](low_mach_buoyant_flow.md) | — |
| 3D steady incompressible Navier–Stokes flow on Taylor–Hood (P2–P1) tetrahedra: Picard then Newton with the exact Jacobian, the 3D Stokes boundary conditions and results, residual history; continuation through an initial velocity | `galerkin.navier_stokes3d.solve_navier_stokes_3d` | [Contract and validation](navier_stokes3d.md) | — |
| Fully developed laminar flow of a liquid metal along a duct of any section in a transverse magnetic field at low magnetic Reynolds number: velocity, potential and current; insulating, thin conducting and perfectly conducting walls; graded mesh and a warning for the Hartmann and side layers | `galerkin.mhd_duct.solve_mhd_duct` | [Contract and validation](mhd_duct.md) | — |
| Temperature in a liquid-metal duct, fully developed or from the inlet on, with the flow's own Joule and viscous heat and solid walls: wall temperature above the bulk, Nusselt numbers, rise along the duct; the same heat as a source for conjugate heat transfer | `galerkin.duct_heat.solve_duct_heat`, `solve_duct_heat_entry` | [Contract and validation](duct_heat.md) | — |
| Fully developed liquid-metal flow in a heated vertical duct in a transverse magnetic field, velocity, potential and temperature together; the heating at which flow held back by it stops being unique, of the whole duct also from a half or a quarter | `galerkin.duct_buoyancy.solve_buoyant_mhd_duct` | [Contract and validation](duct_buoyancy.md) | — |
| Steady laminar liquid-metal flow in a given magnetic field at low magnetic Reynolds number, 2D and 3D: Taylor–Hood velocity and pressure solved together with a current that is conserved in every cell; insulating, thin conducting and perfectly conducting walls; direct solves, Hartmann numbers of some tens in 3D | `galerkin.mhd.solve_mhd_flow`, `galerkin.mhd3d.solve_mhd_flow_3d` | [Contract and validation](mhd.md) | — |
| 3D steady laminar natural convection (Boussinesq): Taylor–Hood flow in the fluid regions and P2 temperature in fluid and solid regions on tetrahedra, solved together by Newton's method with gravity continuation; sparse LU or FGMRES with a block Gauss–Seidel preconditioner | `galerkin.buoyant_flow3d.solve_buoyant_flow_3d` | [Contract and validation](buoyant_flow3d.md) | — |
| 3D transient incompressible Navier–Stokes flow on Taylor–Hood (P2–P1) tetrahedra: BDF2 after one backward Euler step, Newton with the exact Jacobian in every step, time-dependent boundary data and loads, wall forces from consistent reactions | `galerkin.transient_navier_stokes3d.solve_transient_navier_stokes_3d` | [Contract and validation](transient_navier_stokes3d.md) | — |
| 3D steady fluid–structure interaction: Taylor–Hood flow on the deformed fluid region coupled to a hyperelastic solid (St. Venant–Kirchhoff by default; P2, total Lagrangian) by partitioned Dirichlet–Neumann iteration with IQN-ILS or Aitken; the transfer is the linear interpolation of the interface vertices and its transpose; the extruded Turek–Hron FSI1 slab and Richter's plate in a duct | `galerkin.fsi3d.solve_fsi_steady_3d`, `fluid_boundary_force_3d` | [Contract and validation](fsi3d.md) | — |
| 3D transient fluid–structure interaction: BDF2 Taylor–Hood flow on the moving fluid mesh (arbitrary Lagrangian–Eulerian) coupled to a dynamic St. Venant–Kirchhoff solid (P2; Newmark or generalized-α) by partitioned Dirichlet–Neumann iteration with IQN-ILS or Aitken and restarts; node-to-node transfer or the straight interface tie; the plug column against its closed form | `galerkin.fsi3d_transient.solve_transient_fsi_3d`, `solve_st_venant_kirchhoff_dynamic_3d` | [Contract and validation](fsi3d_transient.md) | — |
| Particles in given 3D fields (one-way): charges in electric and magnetic fields (Boris steps), and small spheres in a flow with Stokes or Schiller–Naumann drag, gravity, buoyancy and an electric force; walls stop, reflect or release them | `galerkin.particle_tracing.trace_charged_particles_3d`, `trace_drag_particles_3d` | [Contract, validation and limits](particle_tracing.md) | — |
| Rays of geometrical optics through 3D regions of given refractive index: straight, or curved in a graded index; refraction, total reflection, mirrors; facet, smooth or exact surface normals; optical path length (no intensities, no diffraction) | `galerkin.ray_tracing.trace_rays_3d` | [Contract, validation and limits](ray_tracing.md) | — |
| 3D steady conjugate heat transfer: advection–diffusion of heat through solid and fluid regions together on P1 or P2 tetrahedra, a given velocity (a 3D Navier–Stokes or Stokes result on the fluid sub-mesh, an array or a callable), SUPG or the plain Galerkin form, enthalpy flows and the heat-rate identities | `galerkin.conjugate_heat3d.solve_conjugate_heat_3d` | [Contract and validation](conjugate_heat3d.md) | — |
| 2D plane-strain linear static piezoelectricity on P1 or P2 triangles, per metre of depth: displacement, potential, stress (with the out-of-plane `sigma_zz`), electric field and flux density, electrode charges and floating-electrode potentials; full Voigt `c^E`, `e`, `eps^S` inputs in the material (1, 3) plane | `galerkin.piezoelectric.solve_piezoelectric` | [Contract and validation](piezoelectric.md) | — |
| 3D linear static piezoelectricity on P1 or P2 tetrahedra: displacement, potential, stress, electric field and flux density, electrode charges and floating-electrode potentials; fully anisotropic Voigt `c^E`, `e`, `eps^S` in the mesh axes; natural frequencies with shorted or open electrodes and the lossless harmonic response | `galerkin.piezoelectric3d.solve_piezoelectric_3d`, `solve_piezoelectric_modes_3d`, `solve_piezoelectric_harmonic_3d` | [Contract and validation](piezoelectric3d.md) | — |
| 2D transient incompressible Navier–Stokes flow on Taylor–Hood (P2–P1) triangles, per metre of depth: BDF2 after one backward Euler step, Newton with the exact Jacobian in every step, time-dependent boundary data and loads | `galerkin.transient_navier_stokes.solve_transient_navier_stokes` | [Contract and validation](transient_navier_stokes.md) | — |
| 2D transient Navier–Stokes flow on a moving mesh (arbitrary Lagrangian–Eulerian, non-conservative form), per metre of depth: BDF2 of nodal values and node positions, matrices on the new configuration; transient wall forces from the discrete residual; plane-strain St. Venant–Kirchhoff elastodynamics (Newmark average acceleration) | `galerkin.transient_navier_stokes.solve_transient_navier_stokes(mesh_displacement=...)`, `galerkin.fsi.fluid_boundary_force_history`, `galerkin.fsi.solve_st_venant_kirchhoff_dynamic_2d` | [Contract and validation](ale_navier_stokes.md) | — |
| 2D level sets and two-phase flow with surface tension: P2 level-set advection (SUPG, Crank–Nicolson), geometric redistancing with optional area correction, Taylor–Hood flow with phase-dependent density and viscosity, smoothed-delta Laplace–Beltrami surface tension, gravity and free-slip walls; bubble area, centroid, rise velocity and circularity | `galerkin.level_set.advect_level_set`, `redistance_level_set`, `solve_two_phase_flow` | [Contract and validation](level_set.md) | — |
| 2D electrochemical current distributions in dilute electrolytes, per metre of depth: primary and secondary (Ohmic electrolyte, Butler–Volmer or linearised kinetics) and tertiary (Nernst–Planck with electroneutrality, or diffusion with a supporting electrolyte; reaction orders, bulk, concentration and flux boundaries, steady or backward Euler); porous electrodes (a solid phase with a volumetric reaction, porosity and effective transport); convection by a given velocity (cell Péclet ≤ 1, no stabilisation); P1 with Newton, currents from the residual | `galerkin.electrochemistry.solve_secondary_current_distribution`, `solve_tertiary_current_distribution` | [Contract and validation](electrochemistry.md) | — |
| Lithium-ion cell in the porous-electrode (P2D, Doyle–Fuller–Newman) model, per electrode area: P1 in x and in every spherical particle, concentrated-solution electrolyte (κ(c), D_e(c), the thermodynamic factor), symmetric Butler–Volmer on the particle surface, constant-current discharge or rest with a located voltage cut-off, backward Euler with a voltage step estimate; a made-up test parameter set only | `galerkin.lithium_ion.solve_constant_current_discharge` | [Contract and validation](lithium_ion.md) | — |
| 2D steady semiconductor drift–diffusion on P1 triangles, per metre of depth: Poisson with electron and hole continuity, box method with Scharfetter–Gummel fluxes, Boltzmann statistics, SRH and Auger recombination, ohmic contacts and gates on an insulator, equilibrium then a bias ramp with Newton or Gummel; potential, carriers, quasi-Fermi potentials and contact currents. Strong inversion needs interface cells of about 0.1 nm for 1e-3 V, and small reverse currents are rounding-limited | `galerkin.semiconductor.solve_drift_diffusion` | [Contract and validation](semiconductor.md) | — |
| 2D transport of diluted species with mass-action reactions, per metre of depth: scalar, tensor or region-wise diffusion; advection by a given velocity or a Stokes or Navier–Stokes result; Arrhenius rate constants, explicit orders, surface reactions, mass transfer, element balances and a one-way heat of reaction; steady (Newton) or transient (TR-BDF2, fixed or error-controlled steps); optional SUPG; P1, balances from the residual | `galerkin.species_transport.solve_species_transport` | [Contract and validation](species_transport.md) | — |
| 3D transport of diluted species with mass-action reactions on tetrahedra: the 2D engine's records, kinetics, Newton, TR-BDF2, SUPG and balances; scalar, tensor or region-wise diffusion; advection by a given velocity or a Stokes3D or Navier–Stokes3D result; direct or GMRES-ILU linear solves; P1, totals | `galerkin.species_transport3d.solve_species_transport_3d` | [Contract and validation](species_transport3d.md) | — |
| 2D compressible flow of an ideal gas on triangles, inviscid (Euler) or laminar (Navier–Stokes), per metre of depth or axisymmetric: cell-centred finite volumes (DG0) with HLLC/HLLE fluxes and a carbuncle remedy, limited least-squares reconstruction, SSP-RK3; supersonic and subsonic inflow and outflow, slip walls and periodic pairs; refusal instead of clipping on loss of positivity | `galerkin.compressible_flow.solve_compressible_flow_2d` | [Contract and validation](compressible_flow.md) | — |
| 2D steady conjugate heat transfer, per metre of depth: advection–diffusion of heat through solid and fluid regions together on P1 or P2 triangles, a given velocity (a Navier–Stokes or Stokes result on the fluid sub-mesh, an array or a callable), SUPG or the plain Galerkin form, enthalpy flows and the heat-rate identities | `galerkin.conjugate_heat.solve_conjugate_heat` | [Contract and validation](conjugate_heat.md) | — |
| 2D transient conjugate heat transfer, per metre of depth: the same solid and fluid regions in time, P1 or P2, SUPG with a consistent mass term; TR-BDF2 (fixed or error-controlled steps) or backward Euler; a steady flow result, a transient Navier–Stokes result (interpolated in time), a velocity callable of time, or one per region; loads that vary in time; step and run heat balances | `galerkin.transient_conjugate_heat.solve_transient_conjugate_heat` | [Contract and validation](transient_conjugate_heat.md) | — |
| 2D steady turbulent forced convection in a given RANS flow, per metre of depth: the conjugate heat equation with the added conductivity c_p μ_t / Pr_t (constant Pr_t), P1 or P2, SUPG with the conductivity-gradient term, wall heat flux and y⁺ check. Experimental: on the validation flat plate the Stanton number and the analogy factor fall outside the registered bands (3–7 % high on the finest mesh) | `galerkin.turbulent_heat.solve_turbulent_heat_2d` | [Contract and validation](turbulent_heat.md) | — |
| 2D Darcy flow in porous media, per metre of depth: steady and transient (BE, BDF2) pore pressure on P1 or P2 triangles, anisotropic permeability per region, gravity, per-tag flow rates and the fluid balance | `galerkin.porous_flow.solve_darcy`, `solve_transient_darcy` | [Contract and validation](porous_flow.md) | — |
| 2D variably saturated flow (Richards equation), per metre of depth: transient (backward Euler, mixed form) and steady pressure head on P1 triangles, van Genuchten–Mualem and Gardner soils per region, prescribed heads, fluxes, free drainage, seepage faces, the mass balance | `galerkin.richards.solve_richards`, `solve_steady_richards` | [Contract and validation](richards.md) | — |
| 3D variably saturated flow (Richards equation), in totals: transient and steady pressure head on P1 tetrahedra, the 2D engine's soils, boundary conditions and rules; no atmospheric boundary or water level yet | `galerkin.richards3d.solve_richards_3d`, `solve_steady_richards_3d` | [Contract and validation](richards3d.md) | — |
| Thin films by the Reynolds equation: liquid bearings with mass-conserving (JFO) or Swift–Stieber cavitation, steady and transient; gas films with slip; harmonic squeeze films (stiffness and damping of MEMS plates); warnings where the thin-film assumption fails | `galerkin.thin_film.solve_liquid_film`, `solve_transient_liquid_film`, `solve_gas_film`, `solve_squeeze_film` | [Contract and validation](thin_film.md) | — |
| Elastohydrodynamic lubrication of a line contact, per metre of depth: film, pressure with its spike, outlet and friction between two elastic cylinders under a prescribed load; Barus or Roelands viscosity, Dowson–Higginson density; steady, isothermal, smooth surfaces | `galerkin.elastohydrodynamic.solve_line_contact` | [Contract and validation](elastohydrodynamic.md) | — |
| Elastohydrodynamic lubrication of a line contact with heat, per metre of depth: the temperature of the oil film and of both walls by shear and compression, its effect on viscosity, film and friction; steady, Newtonian, smooth surfaces | `galerkin.elastohydrodynamic.solve_thermal_line_contact` | [Contract and validation](thermal_elastohydrodynamic.md) | — |
| Elastohydrodynamic lubrication of a circular or elliptic point contact: film, pressure and friction between two elastic bodies under a prescribed force; the same oils; steady, isothermal, smooth surfaces | `galerkin.elastohydrodynamic.solve_point_contact` | [Contract and validation](elastohydrodynamic_point.md) | — |
| 2D quasi-static poroelasticity (Biot), plane strain: Taylor–Hood P2/P1, fully coupled BE or BDF2 steps, reactions, effective and total stress, fluid and force balances; Terzaghi, Mandel–Cryer and the undrained limit | `galerkin.poroelasticity.solve_poroelasticity` | [Contract and validation](poroelasticity.md) | — |
| 2D planar time-harmonic eddy currents (magnetoquasistatic `A_z`, per metre of depth): the series impedance matrix `Z' = R' - i omega L'` of long conductors at each frequency (skin and proximity effects), conductor current density, loss and energy; flux walls or a return conductor; an optional uniform applied field | `galerkin.eddy_current.impedance_matrix`, `solve_eddy_current` | [Contract and validation](eddy_current.md) | — |
| 3D linear magnetostatics on lowest-order Nédélec tetrahedra (internal module until its public SI surface lands): tree–cotree gauge, flux and magnetic walls, region `mu_r`, divergence-free sources from DC conduction (terminals or a loop cut) or `curl(Pi T)`, and the inductance matrix in H by the linkage and energy routes | `galerkin.magnetostatics3d.solve_magnetostatics_3d`, `inductance_matrix_3d` | [Contract and validation](magnetostatics_3d.md) | — |
| 3D time-harmonic eddy currents (A*–V) on lowest-order Nédélec tetrahedra (internal module, `exp(+j omega t)`): voltage-driven solid conductors or an applied wall field, the impedance matrix `Z = R + j omega L`, loss and B; the gauge tree runs through air only | `galerkin.eddy_current3d.solve_eddy_current_3d` | [Contract and validation](eddy_current_3d.md) | — |
| 3D transient (time-domain) eddy currents (A*) on lowest-order Nédélec tetrahedra (internal module): BDF2 or backward Euler from rest, voltage- or current-driven solid conductors, current- or voltage-driven stranded coils with a resistance, time-dependent wall fields; fields, currents, voltages, loss and energy as time series | `galerkin.transient_eddy_current3d.solve_transient_eddy_current_3d` | [Contract and validation](transient_eddy_current_3d.md) | — |
| Axisymmetric time-harmonic eddy currents (`A_phi`, full revolution): the impedance matrix `Z = R - i omega L` of stranded coaxial coils over conducting plates, cylinders and rings, induced current density, loss and energy; an optional uniform axial applied field | `galerkin.eddy_current_axisymmetric.coil_impedance_matrix`, `solve_axisymmetric_eddy_current` | [Contract and validation](eddy_current_axisymmetric.md) | — |
| Lumped circuits (R, L, C, sources, diodes, timed switches) solved together with 3D transient eddy currents (internal module): stranded coils and solid conductors of the Nédélec engine | `galerkin.circuit_eddy_current3d.solve_circuit_eddy_current_3d` | [Contract and validation](circuit_eddy_current_3d.md) | — |
| 2D transient (time-domain) eddy currents, planar `A_z` and axisymmetric `A_phi`: BDF2 or backward Euler from rest, current- or voltage-driven planar conductors with time-varying flux walls, current- or voltage-driven stranded coils with a winding resistance; fields, currents, voltages, loss and energy as time series | `galerkin.transient_eddy_current.solve_transient_eddy_current`, `solve_transient_axisymmetric_eddy_current` | [Contract and validation](transient_eddy_current.md) | — |
| Lumped circuits (R, L, C, voltage and current sources) solved together with 2D transient eddy currents: planar windings and solid conductors over a length, axisymmetric coils; currents, voltages, powers and energies per element as time series | `galerkin.circuit_eddy_current.Circuit`, `solve_circuit_eddy_current`, `solve_circuit_axisymmetric_eddy_current` | [Contract and validation](circuit_eddy_current.md) | — |
| 2D rotating machines: rotor and stator meshes on a sliding circle (locked-step rotation), linear iron, permanent magnets, current- or voltage-driven windings and solid conductors; Arkkio torque, flux linkage, back-EMF and cogging sweeps | `galerkin.rotating_machine.solve_rotating_machine`, `solve_rotating_machine_static` | [Contract and validation](rotating_machine.md) | — |
| Lumped circuits (R, L, C, sources, diodes, timed switches) solved together with a 2D rotating machine: rectifiers, block-commutated drives, cages with end rings; torque and all circuit quantities as time series | `galerkin.circuit_rotating_machine.solve_circuit_rotating_machine` | [Contract and validation](circuit_rotating_machine.md) | — |
| Axisymmetric induction heating (one way, steady): the eddy-current loss density as an element heat source of axisymmetric steady heat on the same mesh | `galerkin.induction_heating.solve_steady_induction_heat` | [Contract and validation](induction_heating.md) | — |
| 3D induction heating (one way, or with sigma(T) by Picard): the exact element loss density of a 3D eddy-current solve as the heat source of 3D steady heat on the same tetrahedra; total and per-region loss | `galerkin.induction_heating3d.solve_steady_induction_heat_3d`, `solve_steady_temperature_induction_heat_3d`, `induction_loss_density_3d`, `induction_flux_density_3d`, `induction_port_impedance_3d` | [Contract and validation](induction_heating_3d.md) | — |
| Waveguide cutoffs and dielectric waveguide modes: scalar P1 and full-vector mixed Nédélec/nodal | `solve_waveguide_modes` (SI, exp(−iωt); `ModalPML`, `Bend`) → `WaveguideModes`; the kernel `galerkin.kernels.solve_modes` | [Waveguide formulation](waveguide_formulation.md), [eigenspace reliability](eigenspace_reliability.md), [milestone validation](milestone_validation.md) | `examples/galerkin/fiber_modes.py`, `examples/galerkin/waveguide_modes.py` |
| Mode power (Faraday-route Poynting integral), field overlaps, normalisation, coupling efficiency, confinement factor and effective area of vector and scalar modes | `mode_power`, `cross_power`, `field_overlap`, `mode_coupling_efficiency`, `mode_confinement_factor`, `mode_effective_area` (SI, exp(−iωt)); the kernels of `galerkin.mode_overlap` in `galerkin.kernels` (`vector_power`, `normalize_vector`, scalar twins) | [Contract and validation](mode_overlap.md) | — |
| Stress-optic (photoelastic) modes of a strained cross-section: isotropic p11, p12 from an element strain field | `galerkin.stress_optic.solve_stress_optic_modes`, `photoelastic_permittivity` (SI, exp(−iωt)) → `WaveguideModes` with a (T, 3, 3) permittivity | [Contract and validation](stress_optic_modes.md) | — |
| 3D vacuum rectangular PEC cavity eigenmodes, SI frequencies and raw edge fields | `solve_cavity_box` | [Cavity API](cavity_solver.md) | `examples/galerkin/cavity_modes.py` |
| 3D vacuum PEC cavity on an external tetrahedral mesh (meshine, gmshio), PEC on chosen face tags | `solve_cavity` | [Cavity API, external meshes](cavity_solver.md#external-meshes), [mesh format](mesh3d_format.md) | — |
| 3D rectangular cavity with lossy box-shaped dielectric/magnetic regions and finite-conductivity walls: complex frequencies and Q | `solve_material_cavity_box` | [Material cavity](material_cavity.md) | — |
| 3D cavity on an external mesh with lossy materials per region and PEC or impedance walls per face tag | `solve_material_cavity` | [Material cavity, external meshes](material_cavity.md#external-meshes) | — |
| Driven 3D time-harmonic electric field on Nédélec tetrahedra of order 1 or 2: rectangular TE10 ports with S-parameters, first-order absorbing faces, lossy permittivity per region | `galerkin.maxwell3d.solve_time_harmonic_electric_field_3d`, `scattering_matrix_3d` | [Contract and validation](maxwell3d.md) | — |
| Radiated fields of a 3D Whitney field from equivalent currents on a closed surface: far-field pattern E_θ, E_φ, radiated power, directivity, free-space field at a distance; impressed edge-current drive | `galerkin.radiation3d.far_field_pattern_3d`, `radiated_electric_field_3d`, `solve_edge_current_3d` | [Contract and validation](radiation3d.md) | — |
| Steady 3D heat conduction on tetrahedral meshes, regional conductivity, external flux, convection and finite thermal contact | `galerkin.thermal3d.solve_steady_heat_3d` | [Contract and validation](thermal3d.md) | — |
| Transient 3D heat conduction with interval loads and finite thermal contact | `galerkin.transient_heat3d.solve_transient_heat_3d` | [Contract and heat balance](transient_heat3d.md) | — |
| Factorization counts of a transient 3D heat solve on a time grid, before any mesh exists | `galerkin.transient_heat3d.transient_heat_3d_factorization_plan` | [Step-size factorizations](transient_heat3d.md) | — |
| Steady 3D thermoelectric cooling and generation: Seebeck, Peltier and Thomson effects, temperature-dependent conductivities and Seebeck coefficient, voltage and current terminals and an external resistor | `galerkin.thermoelectric3d.solve_steady_thermoelectric_3d` | [Contract and validation](thermoelectric3d.md) | — |
| Transient 3D thermoelectric conduction (pulsed supercooling): backward Euler, current and voltage histories, contact resistance | `galerkin.transient_thermoelectric3d.solve_transient_thermoelectric_3d` | [Transients](thermoelectric3d.md#transients) | — |
| Voltage-driven transient 3D Joule heating with temperature-dependent conductivity | `galerkin.transient_joule_heat3d.solve_transient_joule_heat_3d` | [Inputs and energy balance](transient_joule_heat3d.md) | — |
| Steady 3D Joule heating with temperature-dependent conductivity, relaxed Picard | `galerkin.steady_joule_heat3d.solve_steady_temperature_joule_heat_3d` | [Contract](steady_joule_heat3d.md) | — |
| Steady 2D heat conduction, isotropic, Dirichlet and insulated boundaries | `galerkin.thermal.solve_steady_heat` | [Contract](thermal_steady2d.md), [validation](thermal_independent_validation.md) | [thermal_steady2d.py](../../../examples/galerkin/thermal_steady2d.py) |
| Steady 2D electric conduction, isotropic region conductivity, voltage/current/insulation sides and explicit Neumann gauges: V, E, J and elementwise Joule heat | `galerkin.electric.solve_steady_electric` | [Contract and validation](electric_steady2d.md) | [electric_steady2d.py](../../../examples/galerkin/electric_steady2d.py) |
| Steady 3D DC conduction with tagged voltage terminals, insulation and elementwise Joule heat | `galerkin.electric3d.solve_steady_electric_3d` | [Contract and validation](electric_steady3d.md) | [3D DC → heat → thermoelasticity](electrothermomechanical_3d.md) |
| Same-mesh steady electric to heat (one-way) | `galerkin.joule_heating.solve_steady_joule_heat` | [API, units and validation](joule_heating.md) | [joule_heating.py](../../../examples/galerkin/joule_heating.py) |
| Temperature-dependent steady Joule heating, bounded isotropic sigma(T) by relaxed Picard or Newton | `galerkin.temperature_joule_heating.solve_temperature_joule_heat`, `ConductivityModel` | [Contract and validation](temperature_joule_heating.md) | [temperature_joule_heating.py](../../../examples/galerkin/temperature_joule_heating.py) |
| Prescribed boundary heat flux (inward) and Robin convection for steady heat | `galerkin.thermal.solve_steady_heat` | [Contract](thermal_flux_robin.md), [validation](thermal_flux_robin_independent_validation.md) | [thermal_flux_robin.py](../../../examples/galerkin/thermal_flux_robin.py) |
| Surface radiation to the surroundings, emissivity sigma (T^4 - T_amb^4), for steady and transient 2D heat (planar and axisymmetric) and steady and transient 3D heat, with convection on the same edges or faces; Newton on the exact tangent | `solve_steady_heat(..., radiation=)`, `solve_transient_heat(..., radiation=)`, `solve_steady_heat_3d(..., radiation=)`, `solve_transient_heat_3d(..., radiation=)` | [Contract and validation](thermal_radiation.md) | — |
| Natural convection with a temperature-dependent coefficient h0 \|T − T_amb\|^n (default n = 1/4) for steady 2D heat (planar and axisymmetric) and steady 3D heat, alone or with radiation and convection on the same edges or faces; Newton on the exact tangent | `solve_steady_heat(..., natural_convection=)`, `solve_steady_heat_3d(..., natural_convection=)` | [Contract and validation](thermal_radiation.md#natural-convection-ht-steady-2d) | — |
| Radiation exchange between grey diffuse surfaces of a 2D planar steady heat solve: view factors with occlusion (crossed strings, piecewise Gauss), radiosity, open enclosures closed by the surroundings; Newton on the exact tangent | `solve_steady_heat(..., enclosure_radiation=)`, `enclosure_view_factors` | [Contract and validation](enclosure_radiation.md) | — |
| Thermal radiation in absorbing, emitting and scattering grey media, planar 2D and steady: P1 approximation or discrete ordinates (linear discontinuous elements), grey walls, radiative equilibrium or a given temperature, coupled to conduction by Newton; refractive index 1 | `galerkin.participating_radiation.solve_radiative_transfer`, `solve_conduction_radiation` | [Contract and validation](participating_radiation.md) | — |
| Radiation exchange between grey diffuse surfaces of a 3D steady heat solve: view factors by exact point-to-polygon factors with ray occlusion, radiosity, open enclosures closed by the surroundings; Newton on the exact tangent | `solve_steady_heat_3d(..., enclosure_radiation=)`, `enclosure_view_factors_3d` | [Contract and validation](enclosure_radiation_3d.md) | — |
| Temperature-dependent thermal conductivity k(T) in steady 2D heat (planar and axisymmetric) and steady 3D heat, with radiation and natural convection too; Newton on the exact tangent | `solve_steady_heat(..., thermal_conductivity=ThermalConductivityModel(...))` | [Contract and validation](thermal_nonlinear_conductivity.md) | — |
| Derivatives with respect to materials, sources and boundary values on JAX or PyTorch: steady and transient heat, steady electric conduction, elasticity, thermoelasticity, and waveguide eigenvalues and fields, PEC box resonances with respect to the lengths | `solve_steady_heat`, `solve_steady_electric`, `solve_transient_heat`, `solve_elasticity`, `solve_thermoelasticity`, `solve_waveguide_modes` (its kernel `galerkin.kernels.solve_modes`, fields through `eval_edge_field`), `solve_cavity_box` with JAX or PyTorch inputs | [Contract and validation](differentiation.md) | — |
| Shape derivatives of steady heat, steady electric conduction, linear elasticity, thermoelasticity, transient heat (Cartesian and axisymmetric), 3D steady heat and waveguide modes: a design parameter moves the mesh (X₀ + t·W), harmonic extension of boundary velocities, exact element-inversion interval | `galerkin.shape.MeshMotion` with `solve_steady_heat(..., motion=)`, `solve_steady_electric(..., motion=)`, `solve_elasticity(..., motion=)`, `solve_thermoelasticity(..., motion=)`, `solve_steady_thermoelasticity(..., motion=)`, `solve_transient_heat(..., motion=)` and `solve_waveguide_modes(..., motion=)` (degenerate modes: `galerkin.waveguide.degenerate_branch_derivatives`), `extend_velocity`, `admissible_interval` | [Contract and validation](shape_derivative.md) | — |
| Transient 2D heat: fixed P1, consistent mass, backward Euler, time-dependent Dirichlet, insulation and time-independent boundary heat flux/convection | `galerkin.transient_heat.solve_transient_heat` | [Contract](transient_heat.md), [validation](transient_heat_validation.md), [independent validation](transient_heat_independent_validation.md) | [transient_heat_convergence.py](../../../examples/galerkin/transient_heat_convergence.py) |
| Transient 2D heat with solid–liquid phase change (enthalpy method, latent heat at a melting temperature or over a mushy range; 1D on a one-cell strip); several material regions, inert or melting, with k(T) tables by phase | `galerkin.phase_change.solve_phase_change_heat`, `solve_phase_change_heat_regions` | [Contract and validation](phase_change.md) | — |
| Transient 3D heat with solid–liquid phase change on P1 tetrahedra (enthalpy method, material regions with k(T) tables, flux, convection and surface radiation; iterative Newton directions above 10,000 free nodes) | `galerkin.phase_change3d.solve_phase_change_heat_3d` | [Contract and validation](phase_change3d.md) | — |
| Static 2D linear elasticity, plane stress or plane strain | `galerkin.elasticity.solve_elasticity` | [Contract](elasticity2d.md), [validation](elasticity2d_independent_validation.md) | [elasticity2d.py](../../../examples/galerkin/elasticity2d.py) |
| Static 3D linear elasticity | `galerkin.elasticity3d.solve_elasticity_3d` | [Contract and validation](elasticity3d.md) | |
| Time-harmonic 3D acoustics: pressure response (pressure, normal velocity, impedance faces, optional Cartesian PML box) and cavity modes, P1 or P2 tetrahedra | `galerkin.acoustics3d.solve_acoustic_pressure_3d` (`PMLBox`), `solve_acoustic_modes_3d` | [Contract and validation](acoustics3d.md) | |
| Exterior 3D acoustics in unbounded space from a closed surface mesh alone: radiation and plane-wave scattering, surface and field pressure, far-field amplitude, radiated power (P1 Galerkin boundary elements, dense) | `galerkin.acoustics3d_boundary.solve_acoustic_exterior_3d` (`ClosedSurface3D`, `PlaneWave`) | [Contract and validation](acoustics3d_boundary.md) | |
| Time-harmonic sound in a gas with viscous and thermal wall losses, planar or axisymmetric: the linearised Navier–Stokes, continuity and energy equations, or the Helmholtz equation with a boundary-layer wall condition | `galerkin.thermoviscous_acoustics.solve_thermoviscous_acoustics`, `solve_boundary_layer_acoustics` | [Contract and validation](thermoviscous_acoustics.md) | |
| Porous sound absorbers as equivalent fluids in mesh regions of the 3D, planar and axisymmetric acoustic solvers: Delany–Bazley–Miki, Johnson–Champoux–Allard, Lafarge, limp frame | `galerkin.porous_acoustics.JohnsonChampouxAllard`, `DelanyBazleyMiki` | [Contract and validation](porous_acoustics.md) | |
| Porous sound absorbers whose frame moves (Biot) in the planar acoustic solver: stiff foams that ring, films bonded to an absorber, vibrating walls | `galerkin.porous_acoustics.MovingFrame`, `solve_boundary_layer_acoustics(..., bonded_walls=, sliding_walls=, surface_mass_density=)` | [Contract and validation](moving_frame.md) | |
| Perforated and microperforated plates, or any thin layer with a given impedance, inside the gas of the planar, axisymmetric and 3D pressure solvers, with the friction and the mass of the hole ends | `galerkin.perforated_plates.PerforatedPlate` | [Contract and validation](perforated_plates.md) | |
| Scattering matrix and transmission loss of silencers and duct parts, with ports that let every shape of sound out, also above the cut-on and right at a change of section | `galerkin.acoustic_ports.solve_acoustic_ports_3d` | [Contract and validation](acoustic_ports.md) | |
| Flat stacks of porous layers, gas gaps, cloths and plates without a mesh: absorption and transmission loss at an angle and in a diffuse field, absorption of a finite sample | `galerkin.layered_acoustics` | [Contract and validation](layered_acoustics.md) | |
| A sample of an absorber of any shape in or on a hard floor, under plane waves and in a diffuse field, on a 3D mesh | `galerkin.acoustics3d.solve_acoustic_sample_3d` | [Contract and validation](acoustic_sample3d.md) | |
| An elastic 3D solid vibrating in an unbounded fluid, both ways coupled, from the solid's mesh alone: displacement, wet pressure, sound around it, power balance; P1 or P2 tetrahedra | `galerkin.vibroacoustics3d_exterior.solve_vibroacoustic_exterior_3d` | [Contract and validation](vibroacoustics3d_exterior.md) | |
| Time-harmonic 3D vibro-acoustics: an elastic solid and an acoustic fluid coupled on one conforming mesh (displacement and pressure, interface coupling, Rayleigh damping, structural and acoustic face conditions) and coupled modes, P1 or P2 tetrahedra | `galerkin.vibroacoustics3d.solve_vibroacoustic_3d`, `solve_vibroacoustic_modes_3d` | [Contract and validation](vibroacoustics3d.md) | |
| Linear elastic interface between 3D solids | `interface_normal_stiffness`, `interface_tangential_stiffness` | [Stiffness and loads](elastic_interface3d.md) | [Heater with an elastic bond](../../../examples/galerkin/elastic_interface_heater_3d.py) |
| Hexahedral meshes, 8 or 27 nodes a cell: steady heat, isotropic linear elasticity, thermal stress and natural frequencies, bending and nearly incompressible materials included | `galerkin.hexahedra.solve_elasticity_hex_3d`, `solve_steady_heat_hex_3d`, `solve_thermoelasticity_hex_3d`, `solve_structural_modes_hex_3d` | [Mesh format, elements and validation](hexahedra.md) | — |
| Ten-node tetrahedral solids | `QuadraticMesh3D.from_mesh` | [Displacements and joint moments](quadratic_elasticity3d.md) | [Heater switch-off](../../../examples/galerkin/elastic_interface_heater_3d.py) |
| Internal planar cuts through 3D solids | `section_resultant` | [Axial force, shear, bending and torsion](solid_section3d.md) | [Heater free-body loads](../../../examples/galerkin/elastic_interface_heater_3d.py) |
| Whether tetrahedra are too few or too long for a slender or thin 3D solid to bend | `galerkin.slender_solid3d.slender_solids` | [Rule, measurements and what it misses](slender_solid3d.md) | |
| 3D structural modes | `galerkin.structural_modes3d.solve_structural_modes_3d` | [Contract and cantilever verification](structural_modes3d.md) | |
| 3D Craig–Bampton substructuring: parts reduced to an interface and a few modes, placed and joined, with rigid motions and hinges | `galerkin.substructuring3d.reduce_substructure_3d`, `solve_assembled_modes_3d` | [Contract, validation and limits](substructuring3d.md) | |
| 3D cyclic symmetry: statics, modes and steady heat of a wheel from one sector | `galerkin.cyclic_symmetry3d.solve_cyclic_elasticity_3d`, `solve_cyclic_modes_3d`, `solve_cyclic_steady_heat_3d` | [Contract and limits](cyclic_symmetry3d.md) | |
| 3D submodelling: a fine piece driven by a coarse global solution, elasticity and steady heat | `galerkin.submodel3d.solve_submodel_elasticity_3d`, `solve_submodel_steady_heat_3d` | [Contract and limits](submodel3d.md) | |
| 3D structures as state-space models with named forces and motions, and joining of parts | `galerkin.structural_state_space3d.reduce_structure_3d`, `join_state_space` | [Contract, validation and limits](structural_state_space3d.md) | — |
| State-space models as NumPy and MATLAB files and as FMI 3.0 or 2.0 units (FMU) | `galerkin.state_space_export.save_state_space`, `load_state_space`, `export_fmu` | [Contract, validation and limits](state_space_export.md) | — |
| 3D natural frequencies under static load | `galerkin.prestressed_modes3d.solve_prestressed_modes_3d` | [Contract and verification](prestressed_modes3d.md) | |
| 3D harmonic response under static load | `galerkin.prestressed_harmonic3d.solve_prestressed_harmonic_3d` | [Contract and verification](prestressed_harmonic3d.md) | |
| 3D spinning solids: modes, Campbell diagram, critical speeds (rotating frame) | `galerkin.rotating_modes3d.solve_rotating_modes_3d`, `campbell_diagram_3d`, `critical_speeds_3d` | [Contract and verification](rotating_modes3d.md) | |
| Bolt preload, rigid (RBE2) and distributing (RBE3) links, point springs and point masses of 3D solids | `galerkin.structural_connections3d.solve_connected_elasticity_3d`, `solve_connected_modes_3d` | [Contract, validation and limits](structural_connections3d.md) | [Bolted joint](../../../examples/galerkin/bolted_joint_3d.py) |
| 3D harmonic structural response | `galerkin.structural_harmonic3d.solve_structural_harmonic_3d` | [Contract and verification](structural_harmonic3d.md) | |
| 3D random base vibration | `galerkin.random_vibration3d.solve_random_vibration_3d` | [Contract and verification](random_vibration3d.md) | [Beam on a shaker](../../../examples/galerkin/cantilever_random_vibration_3d.py) |
| 3D response spectrum analysis (seismic or shock design spectrum): peak modal displacement, stress, support reaction and base shear combined by SRSS or CQC (Der Kiureghian correlation), effective-mass ratios and mass captured, optional missing-mass correction | `galerkin.response_spectrum3d.solve_response_spectrum_3d`, `DesignSpectrum`, `cqc_correlation`, `combine_modal_responses` | [Contract, validation and limits](response_spectrum3d.md) | — |
| Magnetic core loss of a computed 2D or axisymmetric field (post-processing): Steinmetz for sinusoidal fields, iGSE with minor loops for periodic waveforms, Bertotti separation into hysteresis, classical and excess parts, totals per region; no feedback on the field | `galerkin.core_loss.sinusoidal_core_loss`, `waveform_core_loss`, `core_loss_total`, `SteinmetzLoss`, `BertottiLoss` | [Contract, validation and limits](core_loss.md) | — |
| Fatigue life from a stress or plastic-strain history (post-processing): rainflow counting (ASTM E1049 3-point), Basquin S–N or Coffin–Manson low-cycle damage with Miner's sum, Goodman, Gerber or SWT mean stress correction, signed scalar reductions of stress tensors | `galerkin.fatigue.rainflow_count`, `basquin_damage`, `coffin_manson_damage`, `equivalent_stress` | [Contract, validation and limits](fatigue.md) | — |
| J-integral and K_I, K_II, K_III along the front of a planar 3D crack given as a slit in the mesh, P1 and P2 tetrahedra | `galerkin.fracture3d.crack_front_integrals` | [Contract, validation and limits](fracture3d.md) | — |
| Fatigue crack growth life by the Paris law from a K table and a load history: rainflow cycles, threshold, fracture toughness, Walker correction | `galerkin.crack_growth.crack_growth_life` | [Contract, validation and limits](crack_growth.md) | — |
| 3D transient structural response | `galerkin.structural_transient3d.solve_structural_transient_3d` | [Time histories and energy balance](structural_transient3d.md) | [Cantilever pulse and release](../../../examples/galerkin/structural_transient_3d.py) |
| Global Cartesian boundary traction for elasticity | `galerkin.elasticity.solve_elasticity` | [Contract](elasticity_traction.md), [validation](elasticity_traction_independent_validation.md) | [elasticity_traction.py](../../../examples/galerkin/elasticity_traction.py) |
| 2D topology optimization: minimum compliance of a plane solid with SIMP, a density filter of physical radius and the optimality-criteria update | `galerkin.topology_optimization.optimize_compliance`, `evaluate_compliance` | [Contract, validation and limits](topology_optimization.md) | — |
| 3D topology optimization: minimum compliance of a solid on P1 tetrahedra with SIMP, a density filter of physical radius and the optimality-criteria update | `galerkin.topology_optimization3d.optimize_compliance_3d`, `evaluate_compliance_3d` | [Contract, validation and limits](topology_optimization3d.md) | — |
| Periodic unit cells in 2D and 3D: effective conductivity tensor and stiffness, and in 3D the thermal expansion, from tied opposite edges or faces (homogenization), with quarter- and octant-cell mirroring helpers | `galerkin.homogenization.homogenize_conductivity`, `homogenize_elasticity`, `homogenize_thermal_expansion` | [Contract, validation and limits](homogenization.md) | — |
| Mechanics under a prescribed same-mesh nodal Kelvin field | `galerkin.thermoelasticity.solve_thermoelasticity` | [Contract](prescribed_temperature_thermoelasticity.md), [validation](prescribed_temperature_thermoelasticity_independent_validation.md) | [prescribed_temperature_thermoelasticity.py](../../../examples/galerkin/prescribed_temperature_thermoelasticity.py) |
| 3D thermoelasticity from same-mesh nodal temperatures | `galerkin.thermoelasticity3d.solve_thermoelasticity_3d` | [Contract and validation](thermoelasticity3d.md) | — |
| 3D elasticity and thermoelasticity of orthotropic and fully anisotropic solids (stiffness and expansion by region or tetrahedron, material-axis rotation) | `elasticity_tensor` of the 3D solves above; `galerkin.anisotropic_material` | [Conventions, refusals, validation and limits](anisotropic_elasticity3d.md) | — |
| 3D moisture diffusion (Fick, humidity continuous between materials, impermeable regions) and hygroscopic swelling stresses, with or without temperature | `galerkin.moisture3d.solve_transient_moisture_3d`, `solve_steady_moisture_3d`, `solve_hygrothermal_elasticity_3d` | [Model, limits and validation](moisture3d.md) | — |
| Linear buckling of 3D solids under a mechanical or thermal prestress | `galerkin.buckling3d.solve_linear_buckling_3d` | [Contract, validation and limits](buckling3d.md) | — |
| Small-strain contact of planar P1 elastic bodies (nonmatching meshes) or of a body and a rigid polyline, frictionless or with Coulomb friction over load steps, and large sliding (current-configuration pairing), frictionless or with Coulomb friction: mortar multipliers, active set / semismooth Newton | `galerkin.contact2d.solve_frictionless_contact_2d`, `solve_frictional_contact_2d`, `solve_large_sliding_contact_2d`, `solve_large_sliding_frictional_contact_2d` | [Contract, validation and limits](contact2d.md) | — |
| Quasi-static delamination of a planar P1 interface: zero-thickness cohesive elements, bilinear mixed-mode law with irreversible damage, load-point or indirect displacement control with a dissipation-controlled fallback | `galerkin.cohesive_zone2d.solve_cohesive_zone_2d`, `split_mesh_at_interface` | [Contract, validation and limits](cohesive_zone2d.md) | — |
| Quasi-static brittle fracture of a planar P1 body along a crack path not given in advance: phase-field (AT1, AT2) damage with volumetric–deviatoric or spectral tension–compression split, irreversible by a bound, alternate minimisation over load factors, energy outputs | `galerkin.phase_field_fracture2d.solve_phase_field_fracture_2d` | [Contract, validation and limits](phase_field_fracture2d.md) | — |
| Quasi-static brittle fracture of a 3D P1 tetrahedral body along a crack path not given in advance: the planar phase-field method in 3D (AT1, AT2; volumetric–deviatoric or 3×3 spectral split), SuperLU or AMG-CG displacement solves; about 50,000 tetrahedra is a practical size on one thread | `galerkin.phase_field_fracture3d.solve_phase_field_fracture_3d` | [Contract, validation and limits](phase_field_fracture3d.md) | — |
| Quasi-static brittle–ductile fracture of a planar P1 body in plane strain: the phase-field damage of the brittle engine coupled variationally to J2 plasticity with linear isotropic hardening (the plastic dissipation degraded with the damage), irreversible damage and plastic strain | `galerkin.phase_field_ductile2d.solve_phase_field_ductile_2d` | [Contract, validation and limits](phase_field_ductile2d.md) | — |
| Quasi-static delamination of 3D bodies of ten-node tetrahedra along a matching interface surface, with the same mixed-mode law and load control | `galerkin.cohesive_zone3d.solve_cohesive_zone_3d` | [Contract, validation and limits](cohesive_zone3d.md) | — |
| Small-strain contact of P1 tetrahedral elastic bodies (nonmatching meshes) or of a body and a rigid triangulated surface, frictionless or with Coulomb friction over load steps, and large sliding (current-configuration pairing, exact linearisation), frictionless or with Coulomb friction: mortar multipliers, active set / semismooth Newton, direct or AMG solves | `galerkin.contact3d.solve_frictionless_contact_3d`, `solve_frictional_contact_3d`, `solve_large_sliding_contact_3d`, `solve_large_sliding_frictional_contact_3d` | [Contract, validation and limits](contact3d.md) | — |
| Frictionless small-strain contact of P1 tetrahedral bodies whose contact faces match node for node, the bodies held by their supports and contacts together: holding checks before and after the solve, vertex pressures, one factor for every active set | `galerkin.matched_contact3d.solve_matched_contact_3d` | [Contract, validation and limits](matched_contact3d.md) | — |
| Reissner–Mindlin plate bending on a mid-surface triangle mesh, without shear locking: clamped, hard and soft simple supports, pressure and point forces | `galerkin.mindlin_plate.solve_mindlin_plate` | [Contract, validation and limits](mindlin_plate.md) | — |
| Laminated plates (isotropic and orthotropic plies at any angle, extension–bending coupling) under pressure, point forces and temperature changes, with in-plane supports | `galerkin.laminated_plate.solve_laminated_plate`, `laminate_stiffness` | [Contract, validation and limits](laminated_plate.md) | — |
| Failure of composite laminates: ply stresses, five criteria with reserve factors, ply discount from first to last ply | `galerkin.laminate_failure.ply_failure`, `progressive_failure`, `solve_progressive_shell`, `recover_ply_stresses` | [Contract, validation and limits](laminate_failure.md) | — |
| Damage of laminated shells and plates with a fracture energy per failure mode (crack band): softening to the ultimate load and beyond, independent of the element size once it is small enough | `galerkin.laminate_crack_band.solve_crack_band_shell`, `PlyFractureEnergy` | [Contract, validation and limits](laminate_crack_band.md) | — |
| Shells in space (flat-facet Reissner–Mindlin triangles on curved surfaces: cylinders, spheres, roofs), isotropic or laminated, under pressure, traction, point forces and temperature changes | `galerkin.shell.solve_shell`, `solve_laminated_shell`, `planar_shell_mesh`, `galerkin.mesh.parametric_shell_mesh` | [Contract, validation and limits](shell.md) | — |
| Natural frequencies and mode shapes of plates, laminated plates and shells | `galerkin.plate_shell_modes.solve_plate_modes`, `solve_laminated_plate_modes`, `solve_shell_modes`, `solve_laminated_shell_modes` | [Contract, validation and limits](plate_shell_modes.md) | — |
| Linear buckling of plates, laminated plates and shells under a membrane force or, for shells, loads (perfect shape, loads of fixed direction) | `galerkin.plate_shell_buckling.solve_plate_buckling`, `solve_laminated_plate_buckling`, `solve_shell_buckling`, `solve_laminated_shell_buckling` | [Contract, validation and limits](plate_shell_buckling.md) | — |
| Shells with large displacements and rotations: load paths through limit points and buckling, with the stability of every state (elastic, small strain) | `galerkin.shell_path.solve_laminated_shell_path`, `imperfect_mesh` | [Contract, validation and limits](shell_path.md) | — |
| 3D frames of straight Timoshenko beams and truss bars: sections (rectangle, circle, tube, I, general), end releases, nodal and line loads, temperature; statics, natural frequencies and linear buckling, with section forces and fibre stress | `galerkin.frame3d.solve_frame_3d`, `solve_frame_modes_3d`, `solve_frame_buckling_3d`, `Member`, the section constructors | [Contract, validation and limits](frame3d.md) | — |
| Large-deformation 3D statics of a compressible Neo-Hookean, Mooney–Rivlin or Ogden solid (total Lagrangian, P1 and straight P2 tetrahedra, dead loads, Newton with line search and load steps) | `galerkin.hyperelasticity3d.solve_neo_hookean_3d`, `solve_hyperelastic_3d` | [Contract, validation and limits](hyperelasticity3d.md) | — |
| Explicit 3D finite-strain dynamics of a hyperelastic solid (total Lagrangian P1 tetrahedra, lumped mass, central difference with an element-wise stable step, rollback, energy and momentum records; penalty contact with rigid planes and spheres, Coulomb friction) | `galerkin.explicit_dynamics3d.solve_explicit_dynamics_3d` | [Contract, validation and limits](explicit_dynamics3d.md) | — |
| Small-strain J2 (von Mises) plasticity of 3D solids along a load path (linear isotropic and kinematic hardening, unloading and reversed loading, P1 and straight P2 tetrahedra) | `galerkin.plasticity3d.solve_j2_plasticity_3d` | [Contract, validation and limits](plasticity3d.md) | — |
| Finite-strain J2 (von Mises) plasticity of 3D solids (F = Fe Fp, logarithmic elastic strain, linear isotropic hardening, mean dilatation on ten-node tetrahedra) | `galerkin.finite_strain_plasticity3d.solve_finite_strain_j2_plasticity_3d` | [Contract, validation and limits](finite_strain_plasticity3d.md) | — |
| 3D Chaboche cyclic plasticity: several Armstrong–Frederick back stresses, saturating isotropic hardening or softening, ratcheting (small strain) | `galerkin.chaboche_plasticity3d.solve_chaboche_plasticity_3d` | [Contract, validation and limits](chaboche_plasticity3d.md) | — |
| 3D Drucker–Prager plasticity of soil, rock and concrete: Mohr–Coulomb match, separate dilation angle, apex return (small strain) | `galerkin.drucker_prager3d.solve_drucker_prager_3d` | [Contract, validation and limits](drucker_prager3d.md) | — |
| Adaptive steady heat in 2D (P1 and P2; residual error estimate, Dörfler marking, remeshing through the caller's mesher) | `galerkin.adaptive.solve_steady_heat_adaptive` | [Contract, validation and limits](adaptive2d.md) | — |
| Adaptive linear elasticity in 2D (P1, plane stress and strain; residual error estimate, Dörfler marking, remeshing through the caller's mesher) | `galerkin.adaptive_elasticity.solve_elasticity_adaptive` | [Contract, validation and limits](adaptive_elasticity.md) | — |
| Adaptive linear elasticity in 3D (P1 tetrahedra; residual error estimate, Dörfler marking, newest-vertex bisection of Kuhn meshes) | `galerkin.adaptive_elasticity3d.solve_elasticity_adaptive_3d` | [Contract, validation and limits](adaptive_elasticity3d.md) | — |
| Adaptive steady heat in 3D (P1 tetrahedra; residual error estimate, Dörfler marking, newest-vertex bisection of Kuhn meshes) | `galerkin.adaptive3d.solve_steady_heat_adaptive_3d`, `kuhn_mesh` | [Contract, validation and limits](adaptive3d.md) | — |
| How much too stiff linear triangles or tetrahedra are, from the stress of a solution (bending, near-incompressibility) | `galerkin.stress_recovery.linear_cell_stiffness` | [Estimate, validation and limits](stress_recovery.md) | — |
| The same for a design of varying stiffness, and an effective tensor without the estimated error of its linear cells | `galerkin.stress_recovery.design_stiffness`, `recovered_cell_tensor`, `recovered_cell_expansion` | [Designs](stress_recovery.md#a-design-of-varying-stiffness), [cells](stress_recovery.md#a-periodic-cell) | — |
| How much linear tetrahedra lock along a plastic load path | `galerkin.plastic_locking.estimate_plastic_locking` | [Method, validation and limits](plastic_locking.md) | — |
| How far a plastic solution is off because its load factors are few | `galerkin.plastic_steps.estimate_load_step_error` | [Method, validation and limits](plastic_steps.md) | — |
| How far large-deformation theory moves the deflection of a linear solution (stretching, arches, snap-through) | `galerkin.large_deflection.estimate_large_deflection` | [Method, validation and limits](large_deflection.md) | — |
| 3D transient heat as a small state-space model with named inputs and outputs | `galerkin.state_space3d.reduce_heat_3d` | [Contract, validation and limits](state_space3d.md) | — |
| Reduced-basis steady heat for sweeps over region conductivity (planar and 3D P1; greedy or POD, rigorous error bound) | `galerkin.reduced_basis.AffineSteadyHeat`, `reduce_steady_heat` | [Contract, validation and limits](reduced_basis.md) | — |
| Quasistatic 3D thermoelasticity with optional perfect bonds, patch forces and moments | `galerkin.transient_thermoelasticity3d.solve_thermoelasticity_history_3d` | [Inputs and sample selection](transient_thermoelasticity3d.md) | [Heater pulse, bending and bond forces](../../../examples/galerkin/bonded_heater_3d.py) |
| Total traction on the prescribed-temperature mechanical stage | `galerkin.thermoelasticity.solve_thermoelasticity` | [Contract](thermoelastic_traction.md), [validation](thermoelastic_traction_independent_validation.md) | [thermoelastic_traction.py](../../../examples/galerkin/thermoelastic_traction.py) |
| Steady heat, then mechanics on the same mesh (one-way) | `galerkin.thermal_mechanical.solve_steady_thermoelasticity` | [Contract](thermal_mechanical_workflow.md), [validation](thermal_mechanical_independent_validation.md) | [thermal_mechanical_workflow.py](../../../examples/galerkin/thermal_mechanical_workflow.py) |
| Steady heat and mechanics coupled both ways through a gas gap to a rigid wall (fixed point) | `galerkin.thermal_mechanical.solve_gap_coupled_thermoelasticity` | [Contract and validation](thermal_mechanical_workflow.md#two-way-gap-coupling) | — |
| Quasistatic mechanics at selected stored transient-heat times (one-way) | `galerkin.transient_thermal_mechanical.solve_transient_thermoelasticity` | [Contract](transient_thermal_mechanical.md) | [transient_thermal_mechanical.py](../../../examples/galerkin/transient_thermal_mechanical.py) |
| Node and element fields on one mesh, same-mesh transfer and one-way chains between physics (kernel interface) | `galerkin.coupling.Field`, `transfer`, `OneWayChain` | [Contract](coupling.md) | — |
| Piecewise-constant materials on named mesh regions for steady and transient heat, elasticity, thermoelasticity and both heat-to-mechanics workflows | `{region name: value}` in place of a scalar k, c, Q, E, nu or alpha | [Contract and validation](multimaterial.md) | — |
| Published problems by field, one script each | the public solvers; scripts `examples/galerkin/verification_*.py` | [Verification collection](verification_collection.md) | [verification_common.py](../../../examples/galerkin/verification_common.py) lists them |
| Public-reference benchmarks: Timoshenko (1925) bimetal strip and NAFEMS T4 | existing heat and mechanical stages; references `refsol.bimetal`, `refsol.thermal_convection` | [Validation](public_benchmarks.md) | [public_benchmarks.py](../../../examples/galerkin/public_benchmarks.py) |
| Published values: NAFEMS LE1, LE10, Schäfer–Turek 2D-1, and a measured Si/Cu strip warpage (Calabretta et al. 2021) | existing P2 plane elasticity, ten-node 3D elasticity and thermoelasticity, Taylor–Hood Navier–Stokes; cases in `tests/galerkin/published_benchmark_cases.py` | [Validation](public_benchmarks.md#published-values-nafems-le1-nafems-le10-schäferturek-2d-1-and-a-measured-warpage) | — |

A private first step of material nonlinearity, Garofalo creep at a material point with its
consistent tangent, is documented in [creep](creep.md); no public solver uses it yet.
Private 3D linear viscoelasticity (Prony series, WLF or Arrhenius time–temperature shift) is
documented in [viscoelasticity](viscoelastic.md); no public solver uses it yet.

Units follow each contract: SI metres, seconds and Kelvin for heat and
mechanics; heat flow per depth W/m, mechanical force per depth N/m and physical
elastic energy per depth J/m. Vector modes retain complex transverse and
longitudinal coefficients, including degenerate eigenspace directions; read the
eigenspace reliability contract before converting fields to real values.

The [simcase](https://github.com/fieldalgo/openphysics/blob/main/packages/simcase/README.md)
package runs most of these solvers from JSON documents; the
[capability table](../../capabilities.md) says which are Python only.

## Limits

- Heat-to-mechanics coupling is one-way and explicit, except the
  [gap coupling](thermal_mechanical_workflow.md#two-way-gap-coupling), which feeds the deformation back to the heat.
  The steady workflow accepts Dirichlet/insulated heat only; it does not take
  the separate flux/Robin or traction extensions.
- Transient heat has no restart or automatic coupling.
  Finite negative Kelvin is not clamped by the linear API.
- In 2D, heat and elastic materials are isotropic and constant within each named mesh
  region ([multimaterial](multimaterial.md)); only the conductivity
  can [follow the temperature](thermal_nonlinear_conductivity.md). In 3D, heat and elasticity also take
  [anisotropic tensors](anisotropic_elasticity3d.md).
  The separate [Joule workflow](temperature_joule_heating.md)
  supports bounded temperature-dependent isotropic electrical conductivity. Mechanics is linear and small-strain. The traction
  APIs take global Cartesian loads; there is no dedicated scalar-pressure,
  local-frame or follower-load API.
- `solve_cavity_box` handles a vacuum rectangular PEC box;
  `solve_material_cavity_box` adds box-shaped lossy regions and
  finite-conductivity walls. `solve_cavity` and `solve_material_cavity` take an
  external tetrahedral mesh ([format](mesh3d_format.md)) with no derivative path.
  Read their contracts for near-target search limitations.
- The 3D sparse direct factorization is comfortable to about 25k edge degrees
  of freedom on four cores; larger problems need iterative solvers.
- Worker threads (`OPENPHYSICS_GALERKIN_THREADS`, default one) reach large 3D P1 assembly, the
  conjugate-gradient products of the 3D heat and elasticity solves and the panel corner solves only, with
  the same results bit for bit ([worker threads](threads.md)).

## Layout

```
src/galerkin/
  mesh.py         # Mesh data structure (boundary nodes + edges) + structured mesh generators
  assembly.py     # Stiffness K (scalar/tensor coefficients), mass M, boundary B, load vector
  solver.py       # Dirichlet reduction + scipy sparse direct solve (real/complex)
  kernels.py      # Internal: re-exports the assembly kernels, the Dirichlet solve, the physics helpers and the em kernels (consistent units)
  postprocess.py  # E = -grad V, L2 error (complex-aware)
  pml.py          # Cylindrical PML coefficients (Collino-Monk complex stretching)
  edge.py         # Lowest-order Nédélec (Whitney) edge elements: curl-curl, mass, edge-nodal coupling
  waveguide.py    # Public modes in SI and exp(-i omega t): solve_waveguide_modes, WaveguideModes, ModalPML, Bend, mode power and overlaps, degenerate_branch_derivatives
  _waveguide_kernels.py # Mixed edge/nodal vector mode solver, A x = -beta^2 B x (package-private; galerkin.kernels re-exports it)
  mode_overlap.py # Mode power, overlaps, normalisation, coupling efficiency, confinement (vector and scalar)
  stress_optic.py # Stress-optic (photoelastic) permittivity tensor and modes of a strained cross-section
  response_spectrum3d.py # Design spectra, SRSS and CQC combination, and the 3D response spectrum solve
  core_loss.py    # Magnetic core loss of computed fields (Steinmetz, iGSE, Bertotti), post-processing
  substructuring3d.py # Craig-Bampton reduction of 3D parts and the modes of their assembly
  structural_connections3d.py # Bolt preload, rigid and distributing links, point springs of 3D solids
  fatigue.py      # Rainflow counting and Miner damage (Basquin, Coffin-Manson, mean stress corrections) of load histories
  fracture3d.py   # J, K_I, K_II, K_III along a planar 3D crack front (domain and interaction integrals)
  crack_growth.py # Paris-law crack growth life from a K table and a load history
  mesh3d.py       # Mesh3D (tagged outward faces, region checks) + box_mesh (Kuhn subdivision, six tets per cube)
  assembly3d.py   # P1 tetrahedron stiffness (scalar/tensor) and mass, closed form
  edge3d.py       # Whitney edge elements on tetrahedra, all matrices closed form
  cavity.py       # Public vacuum PEC cavity in SI, box or external mesh: CavityResult, projected gradient kernel
  material_cavity.py # Public cavity with lossy materials and impedance walls in SI and exp(-i omega t): complex resonances and Q
  _cavity_common.py  # Box mesh, mesh normalization, gradient kernel count, impedance-wall mass and limits the cavity solvers share (package-private)
  mode_coordinates.py # Cartesian modal PML and constant-radius bend coordinates
  thermal.py      # Steady heat: Dirichlet, insulation, prescribed flux, Robin
  hexahedra.py    # Hexahedral meshes, 8 and 27 nodes, with steady heat, linear elasticity, thermal stress and natural frequencies
  thermal3d.py    # Steady heat on tetrahedral meshes: P1, Dirichlet faces, insulation
  electric.py     # Steady electric conduction
  electrostatics.py # Electrostatics with node-set conductors and the capacitance matrix
  magnetostatics.py # 2D magnetostatics (A_z, A_phi) and the inductance matrix
  _magnetostatics_common.py # Permeability, conductor and flux-wall inputs and the P1/P2 space shared with eddy_current (package-private)
  _applied_field.py # Uniform applied magnetic field of eddy_current and eddy_current_axisymmetric (package-private)
  _p2_geometry.py # The P2 space and its straight-sided or curved (isoparametric) triangle geometry, shared by the 2D P2 solves (package-private)
  _p2_boundary.py # The P2 edge rule along quadratic edges and the essential data (node and tag keys) of the P2 heat and elasticity solves (package-private)
  _heat_p2.py     # The element_order=2 body of solve_steady_heat (package-private)
  _elasticity_p2.py # The element_order=2 body of solve_elasticity (package-private)
  weak_form.py    # User-defined linear PDEs as weak forms: Lagrange P1/P2 spaces, terms, assembly and solve
  _lagrange.py    # Lagrange P1/P2 bases, quadrature rules, DOF tables and boundary facets behind weak_form (package-private)
  _bh_laws.py       # The nonlinear B-H laws behind FrohlichBH and BHCurve, read by the 2D and 3D solves (package-private)
  stokes.py         # 2D steady Stokes flow (Taylor–Hood P2–P1)
  _stokes_common.py # The Taylor–Hood system (planar and axisymmetric), input checks and boundary flow and shear summaries behind stokes and navier_stokes (package-private)
  _flow_coordinates.py # The coordinate_system argument (cartesian or axisymmetric) of stokes and navier_stokes (package-private)
  navier_stokes.py  # 2D steady Navier–Stokes flow (Taylor–Hood, Picard then Newton)
  _navier_stokes_common.py # The Navier–Stokes system (mass density, convection and its Newton part, residual) on the Taylor–Hood system (package-private)
  transient_navier_stokes.py # 2D transient Navier–Stokes flow (BDF2, Newton per step)
  level_set.py # 2D level sets, redistancing and two-phase flow with surface tension
  electrochemistry.py # 2D current distributions: Nernst–Planck with electroneutrality, Butler–Volmer
  lithium_ion.py # lithium-ion cell, P2D (Doyle-Fuller-Newman), constant-current discharge
  semiconductor.py # 2D steady drift-diffusion (box method, Scharfetter-Gummel)
  _drift_diffusion.py # its box geometry, residuals, Newton and Gummel
  species_transport.py # 2D transport of diluted species with mass-action reactions (Newton, TR-BDF2, SUPG)
  species_transport3d.py # 3D transport of diluted species with mass-action reactions (direct or GMRES-ILU)
  _species_core.py # the dimension-free species core shared by the 2D and 3D engines (package-private)
  _p1_transport.py # P1 triangle geometry, midpoint and edge rules, streamline length and SUPG tau behind species_transport (package-private)
  compressible_flow.py # 2D compressible inviscid flow (Euler equations, cell-centred finite volumes, HLLC)
  conjugate_heat.py # 2D steady conjugate heat transfer (advection–diffusion through solid and fluid, SUPG)
  property_laws.py # temperature laws of a material property (Sutherland, a general callback, a temperature table)
  transient_conjugate_heat.py # 2D transient conjugate heat transfer (TR-BDF2 or backward Euler, SUPG, a flow that may vary in time)
  porous_flow.py # 2D steady and transient Darcy flow (P1, P2)
  thin_film.py  # Thin-film flow by the Reynolds equation: liquid with cavitation, gas with slip, squeeze film
  elastohydrodynamic.py  # Elastohydrodynamic lubrication: the line and the point contact of two elastic bodies
  poroelasticity.py # 2D quasi-static Biot poroelasticity, plane strain (Taylor–Hood)
  participating_radiation.py # 2D radiation in absorbing, emitting and scattering media (P1, discrete ordinates), alone or with conduction
  _participating_inputs.py # its directions and input checks (package-private)
  _participating_transfer.py # its P1 and discontinuous transport operators, GMRES and preconditioner (package-private)
  _porous_common.py # Spaces, assembly, boundary data and the equilibrated, refined solve behind porous_flow and poroelasticity (package-private)
  _stokes3d_common.py # The 3D Taylor–Hood Stokes system (quadrature, viscous and divergence matrices, loads, prescribed velocities, input checks, flow and shear summaries) behind stokes3d (package-private)
  navier_stokes3d.py # 3D steady Navier–Stokes flow (Taylor–Hood tetrahedra, Picard then Newton)
  _navier_stokes3d_common.py # The 3D Navier–Stokes system (convection and its Newton part, linear solves, residual, mass density) on the 3D Taylor–Hood system (package-private)
  transient_navier_stokes3d.py # 3D transient Navier–Stokes flow (Taylor–Hood tetrahedra, BDF2, Newton per step)
  mhd_duct.py # fully developed liquid-metal duct flow in a magnetic field (P2 velocity and potential), graded mesh
  _mhd_duct_common.py # its boundary conditions and element integrals (package-private)
  duct_heat.py # fully developed temperature in a liquid-metal duct (P2), Nusselt numbers
  duct_buoyancy.py # fully developed flow and temperature of a heated vertical liquid-metal duct, critical heating
  _buoyant_flow_field.py # the magnetic force on the liquid of buoyant_flow (package-private)
  _mhd_heat.py # the Joule and viscous heat of the liquid-metal results at quadrature points (package-private)
  _mhd_layers.py # cells through the Hartmann and side layers, and the warning for too few (package-private)
  mhd.py # steady 2D liquid-metal flow with its current in a given magnetic field
  mhd3d.py # the same in 3D on tetrahedra
  _mhd_common.py # their electric part (BDM1 current, potential trace) and the coupled Newton solve (package-private)
  particle_tracing.py # Charged and drag particles through given 3D fields, with walls
  ray_tracing.py      # Rays through 3D regions of given refractive index: refraction, total reflection, graded index
  _mesh_walk.py       # Straight segments through a tetrahedral mesh, face by face, to their first wall (package-private)
  conjugate_heat3d.py # 3D steady conjugate heat transfer (advection–diffusion through solid and fluid, SUPG)
  piezoelectric.py  # 2D plane-strain linear static piezoelectricity (P1, P2)
  piezoelectric3d.py  # 3D linear static piezoelectricity (P1, P2 tetrahedra)
  eddy_current.py   # 2D time-harmonic eddy currents and the series impedance matrix
  magnetostatics3d.py # 3D magnetostatics on Nedelec tetrahedra, tree-cotree gauge, inductance (internal)
  eddy_current3d.py # 3D eddy currents (A*-V) on Nedelec tetrahedra and the impedance matrix (internal)
  _magnetostatics3d_common.py # Whitney integrals and curls, flux walls, tree-cotree gauge, permeability and current load shared by magnetostatics3d and eddy_current3d (package-private)
  eddy_current_axisymmetric.py # axisymmetric eddy currents and coil impedance
  transient_eddy_current.py # 2D transient (time-domain) eddy currents, planar and axisymmetric
  circuit_eddy_current.py # lumped circuits (R, L, C, sources) coupled to 2D transient eddy currents
  rotating_machine.py # 2D rotating machines: sliding circle, magnets, windings, torque
  circuit_rotating_machine.py # lumped circuits coupled to a 2D rotating machine
  circuit_eddy_current3d.py # lumped circuits coupled to 3D transient eddy currents (internal)
  induction_heating.py       # axisymmetric eddy-current loss -> steady heat, one way
  electrostatics3d.py # 3D electrostatics on tetrahedra and the capacitance matrix in F
  _electrostatics_common.py # Conductor, gauge and permittivity inputs the 2D and 3D electrostatics share (package-private)
  materials.py    # Scalar or {region name: value} material lookup
  heat_source.py  # Elementwise volumetric heat sources bound to one mesh
  joule_heating.py, temperature_joule_heating.py # Electric -> heat, constant and temperature-dependent
  transient_heat.py               # Transient heat, backward Euler
  _heat_kernels.py                # Boundary system, 3D source load and face map the heat solvers share (package-private)
  _public.py                      # Text refusal, inward-to-outward data and result surfaces of the public galerkin APIs (package-private)
  _conventions.py                 # to_kernel/to_public: the one place a complex value changes time convention (package-private)
  elasticity.py                   # Static plane stress/strain elasticity and traction
  thermoelasticity.py             # Mechanics under a prescribed temperature field
  thermal_mechanical.py           # Steady heat -> mechanics workflow
  transient_thermal_mechanical.py # Stored transient heat -> quasistatic mechanics
  _thermal_mechanical_common.py   # Input isolation the two heat-to-mechanics workflows share (package-private)
  _gap_coupling.py                # Gap edges, local gap and gap heat of the two-way gap coupling (package-private)
  _mechanics_kernels.py           # Elasticity/thermoelasticity helpers and the temperature-snapshot hashes (package-private)
  _moving.py                      # The moving-mesh solves behind motion= (package-private)
  core/           # Shared layer: checks, edge numbering and signs, element kernels, assembly, sparse solve and eigen adjoints, array backends
  coupling/       # Fields on one mesh, same-mesh transfer, one-way chains
  gmsh.py         # Read/write Gmsh .msh (ASCII 2.2 and 4.1) — Gmsh never linked
  round_surfaces.py  # Warn of volume that a mesh file's flat faces cut off a round shape
  interop.py      # from_mesher: adapt a mesh built elsewhere (meshine, gmshio, ...)
```

The modules sit in layers: physics modules over coupling and the public assembly
modules, both over core, and core over the mesh types. [Architecture](../../architecture.md#inside-galerkin-core-physics-and-coupling)
describes them and the steps for [adding a physics](../../architecture.md#adding-a-physics).

The public assembly functions (`assemble_stiffness`, `assemble_mass`,
`assemble_boundary_mass`, `assemble_curlcurl`, `assemble_edge_mass`,
`assemble_edge_grad`, their `_3d` forms and `assemble_mode_system`) return SciPy
sparse arrays (`csr_array`), not sparse matrices: `@` is the matrix product and `*`
the entrywise product, and `sum(axis=...)` returns a 1-D array. Their index arrays
are 32-bit whenever they fit, as the earlier `csr_matrix` stored them, so they can
go straight to `scipy.sparse.csgraph` on every supported SciPy.

The analytical, convergence and independent-validation tests, the examples
and the documentation are outside the package, at the repository root:
`tests/galerkin/`, `examples/galerkin/` and `docs/packages/galerkin/`.

`galerkin.from_mesher` adapts any object exposing `nodes`, `triangles` or
`tetrahedra`, `regions`, `region_names` and boundary edges or faces, and
`Mesh.by_region({"core": ..., "clad": ...})` turns region names into a
per-element material array. It is verified against meshine and gmshio; neither
is a dependency of the engine. The 3D shape, its rules and the wall-naming
schemes are in the [tetrahedral mesh format](mesh3d_format.md).
A 2D `Mesh` holds every region name once, as the 3D meshes do, and refuses a repeated one: parts with one name are
one region, so give their triangles the same number in `regions`. `layered_rectangle_mesh`, `layered_annulus_mesh`
and `disk_mesh` do that themselves for layers given one name.
`by_region` also takes a list by region number, with exactly one value per region: three layers of two names take two.
A triangle in no region, number -1 as `read_msh` gives it for a surface outside every physical group, has no value: `by_region` and every
solver input given per region refuse such a mesh. Data given as one number, and conductors chosen by name, still work on it.

Two readers exist for Gmsh `.msh` files, with different roles. `gmshio` is the
canonical one for new code: it reads MSH 4.1 with the full Gmsh element set and
can run the Gmsh executable itself. `galerkin.read_msh` is the dependency-free
parser for an ASCII 2.2 or 4.1 file that already exists; for a planar mesh it
returns the same `Mesh` as `from_mesher(gmshio.to_fem2d(gmshio.read_msh(path)))`
— regions and their names from the physical surfaces, boundary edges and nodes
from the physical curves, unused nodes dropped — and `write_msh` writes those
back in format 2.2, with LF line ends on every OS (`read_msh` reads a CRLF file the
same). For a tetrahedral mesh it returns a `Mesh3D` with the physical
volumes as regions (when every tetrahedron lies in one), the physical surfaces as
`tagged_faces` and their node sets as `boundary`, and surface groups inside the
mesh as `interfaces` (below). A named physical group without elements, which Gmsh
writes for an empty group of a `.geo` (`Physical Curve("x") = {};`), is kept as gmshio
keeps it: an empty boundary group (`boundary_edges` of shape (0, 2) or `tagged_faces`
of shape (0, 3), with an empty `boundary` node set) or a region name with no cells,
in tag order among the others. It used to vanish, so the two readers disagreed on
such a file and a condition naming the group failed later with a `KeyError`. A
region without cells is still a region: a material map must give it a value. One
whose name a group with elements already has adds nothing. `write_msh` still
refuses to write a group without elements, which a Gmsh re-save would drop.

Physical names follow the rule of meshine's `write_msh`, gmshio's `.geo` names and
simcase's boundary tags, measured with Gmsh 4.15.2. `write_msh` refuses, before it
opens the file, a name that is not a `str` (`TypeError`) and one that would not
come back from Gmsh (`ValueError`): empty, with a double quote, NUL, a line break
(any character `str.splitlines` breaks at) or a lone surrogate, or over
`galerkin.gmsh.MAX_NAME_BYTES` (128) bytes in UTF-8. It also refuses two equal
region names, which used to become one group, and a `physical` tag that is not an
`int`, is 0 or is shared by two names. `read_msh` reads UTF-8 and ends lines at
`\n` (CRLF reads the same), so a name keeps the characters Gmsh keeps inside it,
such as `\x0b` and U+2028; a file with CR-only line ends, which Gmsh reads as an
empty mesh, is refused. A file that is not UTF-8 raises `GmshFormatError` naming
the path, line, column and byte. Two physical groups of the boundary dimension
with one name, which kept only the last, are refused: Gmsh itself keeps one group
per name and dimension. So are two physical volumes with one name, which failed in
`Mesh3D` without naming the file; the `GmshFormatError` names the path and both tags.
So are two physical surfaces of a planar mesh with one name, which read as two
regions of that name: Gmsh re-saving such a file keeps the name on the first group
only, and gmshio puts the second group's triangles in region -1.

A negative `physical` tag is kept: `read_msh` reads it back, and so does a file Gmsh
4.15.2 saves as `msh41`. Saving as `msh22`, Gmsh keeps the negative tag and the name
in `$PhysicalNames` but writes the positive tag on each element and reverses its
nodes, so the group used to come back named by its number (`"1"`) and wound the
other way. `read_msh` now refuses such a file, naming the path and both tags: save
it as `msh41` or use positive tags.

`write_msh` also refuses, before it opens the file, a boundary name or region that
would not come back because `read_msh` (like gmshio) builds groups from elements:
with `physical` given, it must hold exactly the names of `mesh.boundary` (and of
`mesh.boundary_edges` for a planar mesh), and a boundary with no edges, a solid
boundary whose node set covers no exterior face, and a region without cells raise
`ValueError`. Each of these used to be written as nothing or as an empty group and
vanished on reading. A solid boundary gets the exterior faces whose three nodes lie
in its node set, and an exterior face that lies in the node sets of two names raises
`ValueError` naming both and the number of shared faces: a face is written under one
group, so the other name used to come back smaller without a word (with `x0` and a
`wall` of every boundary node, `wall` read back 40 of its 48 faces). Writing the face
under both names is no way out: `Mesh3D` tags each exterior face once, so `check()`
fails on such a file, and Gmsh 4.15.2 re-saving it duplicates or drops faces.

Each physical group is written in its own elementary entity, so a file that Gmsh
reads and saves again (as `msh22` or `msh41`) keeps every boundary group and region
apart for `read_msh` and gmshio alike. Gmsh does not save a triangle outside every
region (region -1), so after such a re-save the boundary edges next to it refer to
nodes no triangle uses and `read_msh` refuses the file; give every triangle a region
before handing the file to Gmsh.

For a tetrahedral mesh, `write_msh` winds every boundary triangle so that its normal
points out of the mesh, the order `Mesh3D.outward_boundary_faces()` gives, so the mesh
`read_msh` returns passes `Mesh3D.check()`, also after Gmsh 4.15.2 saves the file as
`msh41` or `msh22`, and gmshio's `to_fem3d` reads the same outward faces. It used to
write sorted node triples, so about half of the faces pointed inward (24 of 48 on
`box_mesh(1, 1, 1, 2, 2, 2)`) and `check()` refused the read-back mesh. For a planar
mesh, `write_msh` writes the boundary edges as `mesh.boundary_edges` holds them; a
planar `Mesh` has no edge-direction rule, and the edges come back in the same
direction from `read_msh` and after a Gmsh re-save.

A surface group of a tetrahedral file whose faces all lie between two tetrahedra,
such as the `"die|mold"` groups of meshine's `write_msh(interfaces=True)`, is not a
boundary: `read_msh` stores it as `Mesh3D.interfaces[(a, b)]`, keyed by the regions
on either side, as `from_mesher` does with gmshio's `interior_faces` (see the
[tetrahedral mesh format](mesh3d_format.md)). Such a group used to land in
`tagged_faces`, so `check()` failed and `kernels.dirichlet_from_faces` fixed nodes
inside the mesh. A group between no single pair of regions is refused with
`GmshFormatError`; one with both exterior and interior faces stays in
`tagged_faces`, where `check()` reports it. The group's own name (a Gmsh name such as
`"seam"`, or meshine's `"die|mold"`) is kept as `Mesh3D.interface_names[(a, b)]`, keyed
like `interfaces`, by `read_msh` and `from_mesher` alike; it used to be dropped.
`QuadraticMesh3D` and the cavity and moving-mesh solvers carry it into their copies
of the mesh. A mesh whose interfaces came without names has `interface_names == {}`.

## Mesh validation cache

Every 2D solver checks its mesh with `galerkin.core.triangles.triangle_geometry`
(conforming manifold, no overlapping triangles, hanging nodes or hinges). The
validated result is cached under the content of `mesh.nodes` and
`mesh.triangles` (a SHA-256 of their dtype, shape and bytes, together with the
orientation flag), so one mesh is checked once however many solver calls, Joule
iterations or document stages it enters. The cache keeps at most
`GEOMETRY_CACHE_ENTRIES` (8) meshes, drops the least recently used one, and
hands every caller its own copies; a mesh changed in place is a new content and
is validated again, and a rejected mesh is never cached.
`clear_geometry_cache()` empties it.

## Tests

The engine is graded against [galerkin-refsol](https://github.com/fieldalgo/openphysics/blob/main/packages/galerkin-refsol/README.md),
a separate package holding the closed-form and published reference solutions. It
shares this repository but stays an independent implementation: the reference
package does not import the solver it grades. `tests/galerkin/test_independence.py` enforces
that the engine never imports it, and that the engine's only dependencies stay
numpy and scipy.

```bash
# From the repository root
python -m pip install -e packages/galerkin   # engine only: numpy and scipy
# Install the full local test stack using the repository README.md, then:
python -m pytest -q tests/galerkin
python -m pytest -q tests/galerkin -m "not slow"
```

Run all commands from the repository root. An editable install puts `galerkin`
on the path, so the tests and examples run without setting `PYTHONPATH`.

The examples keep their own analytical solutions so they run without the test
extra; two tests check those independent implementations against refsol so the
pair cannot drift apart. The measurements recorded while the electromagnetic and
cavity solvers were built are in the [milestone validation](milestone_validation.md)
page.

## Run

```bash
python examples/galerkin/coax_convergence.py        # electrostatics convergence
python examples/galerkin/waveguide_convergence.py   # Helmholtz convergence
python examples/galerkin/cylinder_scattering.py     # cylinder scattering
python examples/galerkin/cylinder_scattering_pml.py # ABC vs PML
python examples/galerkin/waveguide_modes.py         # waveguide cutoff eigenmodes
python examples/galerkin/fiber_modes.py             # step-index fibre vector modes
python examples/galerkin/cavity_modes.py            # 3D PEC cavity
python examples/galerkin/mesh_io.py                 # Gmsh reader
python examples/galerkin/thermal_steady2d.py        # steady heat
python examples/galerkin/electric_steady2d.py       # steady electric conduction
python examples/galerkin/joule_heating.py           # electric -> heat, one way
python examples/galerkin/temperature_joule_heating.py # temperature-dependent Joule heating
python examples/galerkin/elasticity_traction.py     # elasticity with traction
python examples/galerkin/thermoelastic_traction.py  # prescribed-temperature mechanics
python examples/galerkin/visualize.py               # figures
```

## License

Apache License 2.0 - see [LICENSE](../../../packages/galerkin/LICENSE) and [NOTICE](../../../packages/galerkin/NOTICE).

Copyright 2026 Yongha Kim (FieldAlgo)

Gmsh is a separate program under GPL-2.0-or-later. It is neither distributed
with this engine nor linked into it: `galerkin.gmsh` is an independent parser
for the published MSH ASCII formats, and Gmsh itself, when used at all, is run
as a separate executable. The GPL therefore does not extend to `galerkin` or to
code that uses it.

This project is not affiliated with, endorsed by, or supported by the Gmsh
project.

[Steady electric conduction: Python API, Joule heat and Neumann gauges](electric_steady2d.md).

[2D electrostatics and the capacitance matrix: conductors as node sets, charges and gates](electrostatics.md).

[Axisymmetric electrostatics: (r, z) meshes, the axis, capacitance in F and its validation](electrostatics_axisymmetric.md).

[Axisymmetric electrostatics in open space: the exact Dirichlet-to-Neumann boundary](electrostatics_open_boundary.md).

[2D magnetostatics: planar A_z and axisymmetric A_phi, inductance and validation](magnetostatics.md).

[2D Stokes flow: Taylor–Hood, stability, validation](stokes.md).

[2D steady Navier–Stokes flow: solver, continuation, validation](navier_stokes.md).

[2D RANS with the Spalart–Allmaras model: SUPG, Newton, validation and the flat-plate limit](rans.md).
[2D RANS with Menter's k-omega SST model: equations, boundary conditions, validation and limits](rans_sst.md).

[2D fluid–structure interaction: St. Venant–Kirchhoff solid, steady and transient partitioned coupling, Turek–Hron FSI1 and FSI3](fsi.md).
[2D steady natural convection (Boussinesq): coupled Newton, continuation, the heated cavity](buoyant_flow.md).

[2D transient natural convection (Boussinesq): BDF2, Newton per step, restarts, the 8:1 cavity study](transient_buoyant_flow.md).

[2D low-Mach natural convection of a gas: variable density, the thermodynamic pressure per enclosed part, the non-Boussinesq cavity](low_mach_buoyant_flow.md).
[3D steady natural convection (Boussinesq): coupled Newton, direct and iterative solves, energy balances, rounding](buoyant_flow3d.md).
[3D steady Navier–Stokes flow: Taylor–Hood tetrahedra, Newton, validation](navier_stokes3d.md).

[3D steady fluid–structure interaction: hyperelastic solid, partitioned coupling with the transposed interface transfer, the FSI1 slab and Richter's plate](fsi3d.md).

[3D transient fluid–structure interaction: moving-mesh flow, dynamic St. Venant–Kirchhoff solid, partitioned coupling with restarts, the plug column](fsi3d_transient.md).

[3D transient Navier–Stokes flow: BDF2, Newton per step, wall forces, validation](transient_navier_stokes3d.md).

[Liquid-metal duct flow in a magnetic field: walls, layers, validation](mhd_duct.md).

[Heat in liquid-metal flow: wall temperatures, Nusselt numbers, validation](duct_heat.md).

[Liquid-metal flow in a heated vertical duct: critical heating, validation](duct_buoyancy.md).

[Liquid-metal flow in a magnetic field, 2D and 3D: coupling, charge conservation, validation](mhd.md).

[Particle tracing in given 3D fields: charges, drag, walls, validation](particle_tracing.md).

[Ray tracing through 3D regions of given index: lenses, graded index, normals, validation](ray_tracing.md).

[3D steady conjugate heat transfer: advection–diffusion, SUPG, validation](conjugate_heat3d.md).
[2D plane-strain piezoelectricity: conventions, electrodes, validation](piezoelectric.md).
[3D piezoelectricity: conventions, electrodes, validation](piezoelectric3d.md).

[2D transient Navier–Stokes flow: BDF2, Newton per step, validation](transient_navier_stokes.md).
[2D flow on a moving mesh (ALE) and solid dynamics: geometric conservation, time orders, CFD3 and CSM3](ale_navier_stokes.md).

[2D level sets and two-phase flow: advection, redistancing, surface tension, rising bubble, validation](level_set.md).

[2D electrochemical current distributions: transport, kinetics, porous electrodes, convection, limiting current, Cottrell, validation](electrochemistry.md).
[Lithium-ion cell, porous-electrode (P2D) model: formulation, input checks, step estimate, PyBaMM reference, validation](lithium_ion.md).
[2D semiconductor drift–diffusion: box method, Scharfetter–Gummel, contacts, bias ramp, limits and validation](semiconductor.md).
[2D compressible flow: Euler equations, HLLC, boundary conditions, shocks and expansions, validation](compressible_flow.md).

[2D transport of diluted species with reactions: kinetics, boundary conditions, SUPG, TR-BDF2, balances, validation](species_transport.md).
[3D transport of diluted species with reactions: tetrahedra, quadrature, GMRES, validation](species_transport3d.md).

[2D steady conjugate heat transfer: advection–diffusion, SUPG, validation](conjugate_heat.md).

[2D transient conjugate heat transfer: TR-BDF2, SUPG in time, balances, validation](transient_conjugate_heat.md).

[2D turbulent forced convection in a RANS flow: added conductivity, SUPG, validation](turbulent_heat.md).

[2D Darcy flow: steady and transient, anisotropic, gravity, validation](porous_flow.md).

[2D variably saturated flow (Richards equation): soils, seepage faces, mass balance, validation](richards.md);
[3D variably saturated flow (Richards equation): tetrahedra, totals, validation](richards3d.md).
[Thin-film flow: bearings with cavitation, gas films with slip, squeeze films, validation](thin_film.md).
[Elastohydrodynamic lubrication: the line contact, validation](elastohydrodynamic.md),
[the line contact with heat, validation](thermal_elastohydrodynamic.md),
[the point contact, validation](elastohydrodynamic_point.md).

[2D radiation in participating media: P1, discrete ordinates, conduction, validation](participating_radiation.md).

[2D poroelasticity (Biot): Terzaghi, Mandel, undrained limit, validation](poroelasticity.md).

[2D eddy currents: series impedance per metre, skin effect and validation](eddy_current.md).

[Axisymmetric inductance of a loop current: H_phi, direct current and perfect conductors](axisymmetric_inductance.md).

[Electroquasistatics: charge relaxation, lossy dielectrics, validation](electroquasistatic.md).

[3D magnetostatics: Nédélec tetrahedra, tree–cotree gauge, inductance and validation](magnetostatics_3d.md).

[3D eddy currents: A*–V on Nédélec tetrahedra, impedance and validation](eddy_current_3d.md).

[Cells for waves and for the skin depth: what the 3D acoustic, eddy-current and Maxwell solvers warn about](wave_cells.md).

[3D transient eddy currents: time-domain A* on Nédélec tetrahedra, validation](transient_eddy_current_3d.md).

[Axisymmetric TM0 in the frequency domain: ports, open boundary, S parameters and validation](axisymmetric_tm0.md).

[Axisymmetric eddy currents: coil impedance over plates and cylinders, validation](eddy_current_axisymmetric.md).

[2D transient eddy currents: planar and axisymmetric time-domain solves, validation](transient_eddy_current.md).

[Circuits coupled to 2D transient eddy currents: elements, signs, limits and validation](circuit_eddy_current.md).

[2D rotating machines: torque, back-EMF and cogging with a turning rotor, validation](rotating_machine.md).

[Circuits coupled to a 2D rotating machine: signs, the step and the pitch, validation](circuit_rotating_machine.md).

[Circuits coupled to 3D transient eddy currents: branches, cost, validation](circuit_eddy_current_3d.md).

[Induction heating: the axisymmetric eddy-current loss density as a steady heat source, validation](induction_heating.md).

[3D induction heating: the 3D eddy-current loss density as a steady heat source, sigma(T) iteration, validation](induction_heating_3d.md).

[Quadratic (P2) electrostatics: unknowns, results and observed orders](electrostatics_p2.md).

[Quadratic (P2) steady heat, straight-sided or curved: scope, prescribed temperatures and validation](thermal_p2.md).

[Quadratic (P2) plane elasticity, straight-sided or curved: Lamé, Kirsch and validation](elasticity_p2.md).

[User-defined PDEs as weak forms: spaces, terms, solve and validation](weak_form.md).

[3D electrostatics: conductors as node sets on tetrahedra, the capacitance matrix in F and faceted spheres under refinement](electrostatics_3d.md).

[3D electrostatics in open space: the Kelvin-transformed exterior](electrostatics_3d_open.md).

[Electrostatic force: virtual work, corners and validation](electrostatic_force.md).

[Electrostatic actuation in 2D: pull-in and validation](electrostatic_actuation.md).

[Electrostatic actuation in 3D: pull-in, initial stress, natural frequencies and validation](electrostatic_actuation3d.md).
