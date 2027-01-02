# Validation and benchmarks

**English** | [한국어](../locales/ko/pages/validation/index.md)

[Documentation home](../README.md)

Validation records describe independent references, fixed thresholds and measured
scope. Check the exact commit’s CI logs and artifacts for its pass status. Historical
records and plans do not establish a current pass; resource observations are not performance guarantees.

[Registered criteria not met or not decidable](registered-not-met.md) lists every such item of
the package pages in one place, with links to their sections.

[macOS and Windows test results](platform-tests.md) lists the tests that hold on Linux and not in the weekly macOS and
Windows run, with their numbers.

## galerkin acceptance and references

- [Independent acceptance of 2D elasticity](../packages/galerkin/elasticity2d_independent_validation.md)
- [Independent acceptance of boundary traction](../packages/galerkin/elasticity_traction_independent_validation.md)
- [Independent prescribed-temperature mechanical-stage acceptance](../packages/galerkin/prescribed_temperature_thermoelasticity_independent_validation.md)
- [Verification collection: published problems to run yourself, by field](../packages/galerkin/verification_collection.md)
- [Public-reference benchmarks: bimetal strip, NAFEMS T4, LE1, LE10, Schäfer–Turek 2D-1 and a measured warpage](../packages/galerkin/public_benchmarks.md)
- [Independent outward-flux and Robin thermal acceptance](../packages/galerkin/thermal_flux_robin_independent_validation.md)
- [Independent acceptance: steady heat conduction](../packages/galerkin/thermal_independent_validation.md)
- [Independent steady heat → mechanical workflow acceptance](../packages/galerkin/thermal_mechanical_independent_validation.md)
- [Independent prescribed-temperature thermoelastic traction acceptance](../packages/galerkin/thermoelastic_traction_independent_validation.md)
- [Transient heat independent acceptance](../packages/galerkin/transient_heat_independent_validation.md)
- [Transient heat validation contract](../packages/galerkin/transient_heat_validation.md)

## simcase acceptance and references

- [CAD face tracking acceptance (pre-registration)](../packages/simcase/cad_face_tracking_acceptance.md)
- [CAD parametric modelling acceptance (pre-registration)](../packages/simcase/cad_parametric_acceptance.md)
- [CAD analysis meshes and steady heat acceptance (pre-registration)](../packages/simcase/cad_analysis_acceptance.md)
- [CAD part modelling and STEP acceptance (pre-registration)](../packages/simcase/cad_part_acceptance.md)
- [CAD transient heat and Joule heating acceptance (pre-registration)](../packages/simcase/cad_physics_acceptance.md)
- [CAD linear structures and thermal stress acceptance (pre-registration)](../packages/simcase/cad_structure_acceptance.md)
- [CAD coupled physics acceptance (pre-registration)](../packages/simcase/cad_coupling_acceptance.md)
- [CAD natural frequency acceptance (pre-registration)](../packages/simcase/cad_modes_acceptance.md)
- [CAD contact acceptance (pre-registration)](../packages/simcase/cad_contact_acceptance.md)
- [CAD parameter sweeps, comparison and export acceptance (pre-registration)](../packages/simcase/cad_sweep_acceptance.md)
- [CAD assembly acceptance (pre-registration)](../packages/simcase/cad_assembly_acceptance.md)
- [CAD studies on different meshes and field transfer acceptance (pre-registration)](../packages/simcase/cad_transfer_acceptance.md)
- [CAD clean-up and region acceptance (pre-registration)](../packages/simcase/cad_cleanup_acceptance.md)
- [CAD second-order element acceptance (pre-registration)](../packages/simcase/cad_order2_acceptance.md)
- [CAD warned import and joint stress acceptance (pre-registration)](../packages/simcase/cad_warning_joint_acceptance.md)
- [CAD partial recompute of large models acceptance (pre-registration)](../packages/simcase/cad_partial_acceptance.md)
- [CAD studies listing bodies: bodies joined through a left-out body (pre-registration)](../packages/simcase/cad_listed_split_acceptance.md)
- [CAD linear buckling acceptance (pre-registration)](../packages/simcase/cad_buckling_acceptance.md)
- [Independent steady boundary headless acceptance](../packages/simcase/steady_boundary_independent_validation.md)
- [Independent steady thermal Studio validation](../packages/simcase/studio_thermal_independent_validation.md)
- [Transient Studio independent acceptance](../packages/simcase/studio_transient_thermal_independent_validation.md)
- [Independent headless thermal document validation](../packages/simcase/thermal_simcase_independent_validation.md)

## Evidence included in newer contracts

- [Steady 2D electric conduction](../packages/galerkin/electric_steady2d.md)
- [Steady Joule heating](../packages/galerkin/joule_heating.md)
- [Temperature-dependent steady Joule heating](../packages/galerkin/temperature_joule_heating.md)
- [Modal complex coordinates](../packages/galerkin/modal_coordinates.md)
- [Absorbing waveguide modes](../packages/simcase/lossy_modes.md)
- [PML, leaky and constant-radius modes](../packages/simcase/pml_modes.md)

## Mesh generation plans

- [Pre-registered validation plan: 3D tetrahedral meshing](../packages/meshine/validation3d.md)
- [meshloom acceptance record](../packages/meshloom/acceptance.md): the plan graded row by row

## Historical cavity and milestone records

- [Independent validation plan: vacuum PEC rectangular cavities](../packages/galerkin/cavity3d_validation.md)
- [Independent validation of the alternating Kuhn cavity mesh](../packages/galerkin/cavity3d_alternating_validation.md)
- [Rectangular PEC 111 doublet: signed-mean convergence diagnosis](../packages/galerkin/cavity3d_convergence_diagnosis.md)
- [galerkin milestone validation (2026-09-05)](../packages/galerkin/milestone_validation.md)

## Comparisons with measurements

These cases compare a computed result with a value measured in a laboratory. They are single cases, not a
systematic validation against experiments, and the measured values are taken from publications: none was measured here.

| Case | Measured by | Difference |
|---|---|---|
| [Warpage of a silicon strip with a copper film](../packages/galerkin/public_benchmarks.md#measured-case-warpage-of-a-silicon-strip-with-a-20-µm-copper-film) | Calabretta et al. (2021) | −3.1 % |
| [Six frequencies of an air cavity with a half-height wall](../packages/galerkin/verification_collection.md#a-rigid-cavity-with-a-half-height-wall) | Petyt et al. (1977), as quoted by another source | −0.27 to +0.90 % |
| [Four frequencies of a piezoelectric cube](../packages/galerkin/verification_collection.md#resonance-of-a-piezoelectric-cube) | Boucher et al. (1981), as quoted by another source | −2.25 to +0.21 % |
| [Strength of laminates with a 2, 6 or 10 mm hole](../packages/galerkin/laminate_crack_band.md#open-holes-against-tests) (experimental method) | NASA 20070035071 | +4.7 to +27.6 % with 10 teeth, more when converged: too strong, so do not use it for allowables |
| [Failure loads of seven glass/epoxy tests](../packages/galerkin/laminate_failure.md#validation), which test the failure criteria rather than the code | World-Wide Failure Exercise, as quoted by another source | mean error 8.7 % (Puck) to 18.2 % (Tsai–Hill) |
| [Absorption of two foams in an impedance tube](../packages/galerkin/porous_acoustics.md#validation); the model's parameters were identified from the same spectra, so this predicts nothing | FOAM 02 data set, Caiazzo et al. (2025) | rms 0.007 to 0.040 in the absorption coefficient, against a scatter of 0.015 to 0.042 between specimens |

## External references and stored values

- [Reference-tool comparisons](../reference-comparisons.md)
- [Stored reference values](../stored-reference-values.md)

## Benchmarks and resource observations

- [Measuring vector mode performance](../benchmark_vector.md)
- [Measuring 3D PEC cavity time and memory](../benchmark_cavity.md)
- [Measuring steady and transient heat conduction time](../benchmark_thermal.md)
- [Measuring elasticity and thermoelastic workflow time](../benchmark_elasticity.md)
- [Measuring electric conduction and Joule heating time](../benchmark_electric.md)
- [Measuring the cost of derivatives](../benchmark_derivatives.md)
- [Transient Studio resource observer](../transient_resource_probe.md)
- [Region Studio resource observation](../region_resource_probe.md)

## Apply this to your model

- [Causal roughness: independent spectral quadrature and R/L convergence](../packages/sipi/roughness.md#validation-and-limits)

- [Check convergence of your calculation](convergence.md)

- [Verify a waveguide against the slab solution](slab-tutorial.md)

- [Line-network analytical and independent-tool checks](../packages/sipi/network_validation.md)
- [Correlated tolerance studies and fixed-pitch sampling](../packages/sipi/study.md)
- [Tapered conductors and planar coating: contract and validation](../packages/sipi/manufacturing_sections.md)
- [Dispersive dielectrics: analytical, independent-tool and mesh checks](../packages/sipi/dielectrics.md#validation-and-reproduction)

- [Conductor diffusion: Bessel/DC references, mesh/domain convergence and independent assembly](../packages/sipi/conductor_diffusion.md#validation-and-limits)

[Matched finite-metal/dielectric DC/AC RLGC and versioned JSON](../packages/sipi/volume_line.md).

[Touchstone input and explicit network comparison](../packages/sipi/touchstone.md).

- [Terminated networks: independent circuit and modal checks](../packages/sipi/termination.md)

- [Saved circuit inputs: extraction/network, sources, loads and crosstalk](../packages/sipi/circuit_document.md)
