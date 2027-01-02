# galerkin — the OpenPhysics finite-element engine

[Documentation](../../docs/packages/galerkin/overview.md)

[Suite documentation](https://github.com/fieldalgo/openphysics/blob/main/docs/README.md)

```bash
pip install galerkin          # Python 3.12 or later; numpy and scipy
```

A finite-element solver engine written in pure Python (numpy + scipy.sparse),
built with an analytical-validation-first approach. It covers 2D
electromagnetics, 3D cavity eigenmodes, steady and transient 2D heat
conduction, steady 2D electric conduction and Joule heating, static 2D
elasticity and one-way heat-to-mechanics workflows. Its only runtime
dependencies are numpy and scipy; JAX or PyTorch are optional extras for
derivatives.

## What it solves

Each standalone submodule is imported explicitly. Its contract defines units,
inputs, results and limits; its validation report records the independent
references and fixed thresholds.

| Problem | Entry point | Contract and validation | Example |
|---|---|---|---|
| 2D electrostatics and frequency-domain waves with absorbing boundaries or a cylindrical PML | the internal `galerkin.kernels` (`radial_pml_coeffs`, `assemble_stiffness`, `solve_dirichlet`) | [Milestone validation](../../docs/packages/galerkin/milestone_validation.md) | `examples/galerkin/coax_convergence.py`, `examples/galerkin/cylinder_scattering_pml.py` |
| 2D electrostatics with conductors as node sets, free charge and insulated exterior; Maxwell capacitance matrix checked by the energy and charge routes, real or lossy complex permittivity | `solve_electrostatics`, `capacitance_matrix` | [Contract and gates](../../docs/packages/galerkin/electrostatics.md) | — |
| 2D linear magnetostatics, planar `A_z` (per metre of depth) and axisymmetric `A_phi` (full revolution): `B`, `H`, energy and the inductance matrix checked by the energy and flux-linkage routes; flux walls, magnetic walls and region `mu_r`; nonlinear B-H curves by Newton with the incremental inductance | `galerkin.magnetostatics.solve_magnetostatics`, `inductance_matrix`, `incremental_inductance_matrix` | [Contract and validation](../../docs/packages/galerkin/magnetostatics.md) | — |
| 2D steady Stokes flow on Taylor–Hood (P2–P1) triangles, per metre of depth: velocity, pressure, flow rates, wall shear and viscous dissipation; prescribed velocity, traction (stress-free, pressure outlet) and region viscosity | `galerkin.stokes.solve_stokes` | [Contract and validation](../../docs/packages/galerkin/stokes.md) | — |
| 2D steady incompressible Navier–Stokes flow on Taylor–Hood (P2–P1) triangles, per metre of depth: Picard then Newton with the exact Jacobian, the Stokes boundary conditions and results, residual history; continuation through an initial velocity | `galerkin.navier_stokes.solve_navier_stokes` | [Contract and validation](../../docs/packages/galerkin/navier_stokes.md) | — |
| 3D steady incompressible Navier–Stokes flow on Taylor–Hood (P2–P1) tetrahedra: Picard then Newton with the exact Jacobian, the 3D Stokes boundary conditions and results, residual history; continuation through an initial velocity | `galerkin.navier_stokes3d.solve_navier_stokes_3d` | [Contract and validation](../../docs/packages/galerkin/navier_stokes3d.md) | — |
| 3D transient incompressible Navier–Stokes flow on Taylor–Hood (P2–P1) tetrahedra: BDF2 after one backward Euler step, Newton with the exact Jacobian in every step, time-dependent boundary data and loads, wall forces from consistent reactions | `galerkin.transient_navier_stokes3d.solve_transient_navier_stokes_3d` | [Contract and validation](../../docs/packages/galerkin/transient_navier_stokes3d.md) | — |
| 2D plane-strain linear static piezoelectricity on P1 or P2 triangles, per metre of depth: displacement, potential, stress (with the out-of-plane `sigma_zz`), electric field and flux density, electrode charges and floating-electrode potentials; full Voigt `c^E`, `e`, `eps^S` inputs in the material (1, 3) plane | `galerkin.piezoelectric.solve_piezoelectric` | [Contract and validation](../../docs/packages/galerkin/piezoelectric.md) | — |
| 2D transient incompressible Navier–Stokes flow on Taylor–Hood (P2–P1) triangles, per metre of depth: BDF2 after one backward Euler step, Newton with the exact Jacobian in every step, time-dependent boundary data and loads | `galerkin.transient_navier_stokes.solve_transient_navier_stokes` | [Contract and validation](../../docs/packages/galerkin/transient_navier_stokes.md) | — |
| 2D planar time-harmonic eddy currents (magnetoquasistatic `A_z`, per metre of depth): the series impedance matrix `Z' = R' - i omega L'` of long conductors at each frequency (skin and proximity effects), conductor current density, loss and energy; flux walls or a return conductor; an optional uniform applied field | `galerkin.eddy_current.impedance_matrix`, `solve_eddy_current` | [Contract and validation](../../docs/packages/galerkin/eddy_current.md) | — |
| Axisymmetric time-harmonic eddy currents (`A_phi`, full revolution): the impedance matrix `Z = R - i omega L` of stranded coaxial coils over conducting plates, cylinders and rings, induced current density, loss and energy; an optional uniform axial applied field | `galerkin.eddy_current_axisymmetric.coil_impedance_matrix`, `solve_axisymmetric_eddy_current` | [Contract and validation](../../docs/packages/galerkin/eddy_current_axisymmetric.md) | — |
| Axisymmetric induction heating (one way, steady): the eddy-current loss density as an element heat source of axisymmetric steady heat on the same mesh | `galerkin.induction_heating.solve_steady_induction_heat` | [Contract and validation](../../docs/packages/galerkin/induction_heating.md) | — |
| Waveguide cutoffs and dielectric waveguide modes: scalar P1 and full-vector mixed Nédélec/nodal | `solve_waveguide_modes` (SI, exp(−iωt); `ModalPML`, `Bend`) → `WaveguideModes`; the kernel `galerkin.kernels.solve_modes`; branch slopes of degenerate modes under a shape motion: `degenerate_branch_derivatives` | [Eigenspace reliability](../../docs/packages/galerkin/eigenspace_reliability.md), [milestone validation](../../docs/packages/galerkin/milestone_validation.md) | `examples/galerkin/fiber_modes.py`, `examples/galerkin/waveguide_modes.py` |
| Mode power (Faraday-route Poynting integral), field overlaps, normalisation, coupling efficiency, confinement factor and effective area of vector and scalar modes | `mode_power`, `cross_power`, `field_overlap`, `mode_coupling_efficiency`, `mode_confinement_factor`, `mode_effective_area` (SI, exp(−iωt)); the kernels of `galerkin.mode_overlap` in `galerkin.kernels` (`vector_power`, `normalize_vector`, scalar twins) | [Contract and validation](../../docs/packages/galerkin/mode_overlap.md) | — |
| 3D vacuum rectangular PEC cavity eigenmodes, SI frequencies and raw edge fields | `solve_cavity_box` | [Cavity API](../../docs/packages/galerkin/cavity_solver.md) | `examples/galerkin/cavity_modes.py` |
| 3D vacuum PEC cavity on an external tetrahedral mesh (meshine, gmshio), PEC on chosen face tags | `solve_cavity` | [Cavity API, external meshes](../../docs/packages/galerkin/cavity_solver.md#external-meshes), [mesh format](../../docs/packages/galerkin/mesh3d_format.md) | — |
| 3D rectangular cavity with lossy box-shaped dielectric/magnetic regions and finite-conductivity walls: complex frequencies and Q | `solve_material_cavity_box` | [Material cavity](../../docs/packages/galerkin/material_cavity.md) | — |
| 3D cavity on an external mesh with lossy materials per region and PEC or impedance walls per face tag | `solve_material_cavity` | [Material cavity, external meshes](../../docs/packages/galerkin/material_cavity.md#external-meshes) | — |
| Steady 3D heat conduction on tetrahedral meshes, isotropic per region, Dirichlet faces and insulation | `galerkin.thermal3d.solve_steady_heat_3d` | [Contract and validation](../../docs/packages/galerkin/thermal3d.md) | — |
| Steady 2D heat conduction, isotropic, Dirichlet and insulated boundaries | `galerkin.thermal.solve_steady_heat` | [Contract](../../docs/packages/galerkin/thermal_steady2d.md), [validation](../../docs/packages/galerkin/thermal_independent_validation.md) | [thermal_steady2d.py](../../examples/galerkin/thermal_steady2d.py) |
| Steady 2D electric conduction, isotropic region conductivity, voltage/current/insulation sides and explicit Neumann gauges: V, E, J and elementwise Joule heat | `galerkin.electric.solve_steady_electric` | [Contract and validation](../../docs/packages/galerkin/electric_steady2d.md) | [electric_steady2d.py](../../examples/galerkin/electric_steady2d.py) |
| Same-mesh steady electric to heat (one-way) | `galerkin.joule_heating.solve_steady_joule_heat` | [API, units and validation](../../docs/packages/galerkin/joule_heating.md) | [joule_heating.py](../../examples/galerkin/joule_heating.py) |
| Temperature-dependent steady Joule heating, bounded isotropic sigma(T) by relaxed Picard or Newton | `galerkin.temperature_joule_heating.solve_temperature_joule_heat`, `ConductivityModel` | [Contract and validation](../../docs/packages/galerkin/temperature_joule_heating.md) | [temperature_joule_heating.py](../../examples/galerkin/temperature_joule_heating.py) |
| Prescribed boundary heat flux (inward) and Robin convection for steady heat | `galerkin.thermal.solve_steady_heat` | [Contract](../../docs/packages/galerkin/thermal_flux_robin.md), [validation](../../docs/packages/galerkin/thermal_flux_robin_independent_validation.md) | [thermal_flux_robin.py](../../examples/galerkin/thermal_flux_robin.py) |
| Derivatives with respect to materials, sources and boundary values on JAX or PyTorch: steady and transient heat, steady electric conduction, elasticity, thermoelasticity, and waveguide eigenvalues and fields, PEC box resonances with respect to the lengths | `solve_steady_heat`, `solve_steady_electric`, `solve_transient_heat`, `solve_elasticity`, `solve_thermoelasticity`, `solve_waveguide_modes` (its kernel `galerkin.kernels.solve_modes`, fields through `eval_edge_field`), `solve_cavity_box` with JAX or PyTorch inputs | [Contract and validation](../../docs/packages/galerkin/differentiation.md) | — |
| Transient 2D heat: fixed P1, consistent mass, backward Euler, time-dependent Dirichlet and insulation | `galerkin.transient_heat.solve_transient_heat` | [Contract](../../docs/packages/galerkin/transient_heat.md), [validation](../../docs/packages/galerkin/transient_heat_validation.md), [independent validation](../../docs/packages/galerkin/transient_heat_independent_validation.md) | [transient_heat_convergence.py](../../examples/galerkin/transient_heat_convergence.py) |
| Static 2D linear elasticity, plane stress or plane strain | `galerkin.elasticity.solve_elasticity` | [Contract](../../docs/packages/galerkin/elasticity2d.md), [validation](../../docs/packages/galerkin/elasticity2d_independent_validation.md) | [elasticity2d.py](../../examples/galerkin/elasticity2d.py) |
| Global Cartesian boundary traction for elasticity | `galerkin.elasticity.solve_elasticity` | [Contract](../../docs/packages/galerkin/elasticity_traction.md), [validation](../../docs/packages/galerkin/elasticity_traction_independent_validation.md) | [elasticity_traction.py](../../examples/galerkin/elasticity_traction.py) |
| Mechanics under a prescribed same-mesh nodal Kelvin field | `galerkin.thermoelasticity.solve_thermoelasticity` | [Contract](../../docs/packages/galerkin/prescribed_temperature_thermoelasticity.md), [validation](../../docs/packages/galerkin/prescribed_temperature_thermoelasticity_independent_validation.md) | [prescribed_temperature_thermoelasticity.py](../../examples/galerkin/prescribed_temperature_thermoelasticity.py) |
| Total traction on the prescribed-temperature mechanical stage | `galerkin.thermoelasticity.solve_thermoelasticity` | [Contract](../../docs/packages/galerkin/thermoelastic_traction.md), [validation](../../docs/packages/galerkin/thermoelastic_traction_independent_validation.md) | [thermoelastic_traction.py](../../examples/galerkin/thermoelastic_traction.py) |
| Steady heat, then mechanics on the same mesh (one-way) | `galerkin.thermal_mechanical.solve_steady_thermoelasticity` | [Contract](../../docs/packages/galerkin/thermal_mechanical_workflow.md), [validation](../../docs/packages/galerkin/thermal_mechanical_independent_validation.md) | [thermal_mechanical_workflow.py](../../examples/galerkin/thermal_mechanical_workflow.py) |
| Quasistatic mechanics at selected stored transient-heat times (one-way) | `galerkin.transient_thermal_mechanical.solve_transient_thermoelasticity` | [Contract](../../docs/packages/galerkin/transient_thermal_mechanical.md) | [transient_thermal_mechanical.py](../../examples/galerkin/transient_thermal_mechanical.py) |
| Node and element fields on one mesh, same-mesh transfer and one-way chains between physics (kernel interface) | `galerkin.coupling.Field`, `transfer`, `OneWayChain` | [Contract](../../docs/packages/galerkin/coupling.md) | — |
| Piecewise-constant materials on named mesh regions for steady and transient heat, elasticity, thermoelasticity and both heat-to-mechanics workflows | `{region name: value}` in place of a scalar k, c, Q, E, nu or alpha | [Contract and validation](../../docs/packages/galerkin/multimaterial.md) | — |
| Public-reference benchmarks: Timoshenko (1925) bimetal strip and NAFEMS T4 | existing heat and mechanical stages; references `refsol.bimetal`, `refsol.thermal_convection` | [Validation](../../docs/packages/galerkin/public_benchmarks.md) | [public_benchmarks.py](../../examples/galerkin/public_benchmarks.py) |

Units follow each contract: SI metres, seconds and Kelvin for heat and
mechanics; heat flow per depth W/m, mechanical force per depth N/m and physical
elastic energy per depth J/m. Vector modes retain complex transverse and
longitudinal coefficients, including degenerate eigenspace directions; read the
eigenspace reliability contract before converting fields to real values.

The [simcase](https://github.com/fieldalgo/openphysics/blob/main/packages/simcase/README.md)
package runs most of these solvers from JSON documents; the
[capability table](../../docs/capabilities.md) says which are Python only.

## Limits

- Heat-to-mechanics coupling is one-way and explicit, except the
  [gap coupling](../../docs/packages/galerkin/thermal_mechanical_workflow.md#two-way-gap-coupling), which feeds the deformation back to the heat.
  The steady workflow accepts Dirichlet/insulated heat only; it does not take
  the separate flux/Robin or traction extensions.
- Transient heat has no restart or automatic coupling.
  Finite negative Kelvin is not clamped by the linear API.
- In 2D, heat and elastic materials are isotropic and constant within each named mesh
  region ([multimaterial](../../docs/packages/galerkin/multimaterial.md)); only the conductivity
  can [follow the temperature](../../docs/packages/galerkin/thermal_nonlinear_conductivity.md). In 3D, heat and elasticity also take
  [anisotropic tensors](../../docs/packages/galerkin/anisotropic_elasticity3d.md).
  The separate [Joule workflow](../../docs/packages/galerkin/temperature_joule_heating.md)
  supports bounded temperature-dependent isotropic electrical conductivity. Mechanics is linear and small-strain. The traction
  APIs take global Cartesian loads; there is no dedicated scalar-pressure,
  local-frame or follower-load API.
- `solve_cavity_box` handles a vacuum rectangular PEC box;
  `solve_material_cavity_box` adds box-shaped lossy regions and
  finite-conductivity walls. `solve_cavity` and `solve_material_cavity` take an
  external tetrahedral mesh ([format](../../docs/packages/galerkin/mesh3d_format.md)) with no derivative path.
  Read their contracts for near-target search limitations.
- The 3D sparse direct factorization is comfortable to about 25k edge degrees
  of freedom on four cores; larger problems need iterative solvers.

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
  waveguide.py    # Public modes in SI and exp(-i omega t): solve_waveguide_modes, WaveguideModes, ModalPML, Bend, mode power and overlaps
  _waveguide_kernels.py # Mixed edge/nodal vector mode solver, A x = -beta^2 B x (package-private; galerkin.kernels re-exports it)
  mode_overlap.py # Mode power, overlaps, normalisation, coupling efficiency, confinement (vector and scalar)
  mesh3d.py       # Mesh3D (tagged outward faces, region checks) + box_mesh (Kuhn subdivision, six tets per cube)
  assembly3d.py   # P1 tetrahedron stiffness (scalar/tensor) and mass, closed form
  edge3d.py       # Whitney edge elements on tetrahedra, all matrices closed form
  cavity.py       # Public vacuum PEC cavity in SI, box or external mesh: CavityResult, projected gradient kernel
  material_cavity.py # Public cavity with lossy materials and impedance walls in SI and exp(-i omega t): complex resonances and Q
  _cavity_common.py  # Box mesh and numerical limits the two cavity solvers share (package-private)
  mode_coordinates.py # Cartesian modal PML and constant-radius bend coordinates
  thermal.py      # Steady heat: Dirichlet, insulation, prescribed flux, Robin
  electric.py     # Steady electric conduction
  materials.py    # Scalar or {region name: value} material lookup
  heat_source.py  # Elementwise volumetric heat sources bound to one mesh
  joule_heating.py, temperature_joule_heating.py # Electric -> heat, constant and temperature-dependent
  thermal3d.py    # Steady heat on tetrahedral meshes: P1, Dirichlet faces, insulation
  _heat_kernels.py # Boundary system, 3D source load and face map the heat solvers share (package-private)
  _public.py      # Text refusal, inward-to-outward data and result surfaces of the public galerkin APIs (package-private)
  transient_heat.py               # Transient heat, backward Euler
  elasticity.py                   # Static plane stress/strain elasticity and traction
  thermoelasticity.py             # Mechanics under a prescribed temperature field
  thermal_mechanical.py           # Steady heat -> mechanics workflow
  transient_thermal_mechanical.py # Stored transient heat -> quasistatic mechanics
  _thermal_mechanical_common.py   # Input isolation the two heat-to-mechanics workflows share (package-private)
  _mechanics_kernels.py           # Elasticity/thermoelasticity helpers and the temperature-snapshot hashes (package-private)
  _moving.py                      # The moving-mesh solves behind motion= (package-private)
  core/           # Shared layer: checks, edge numbering and signs, element kernels, assembly, sparse solve and eigen adjoints, array backends
  coupling/       # Fields on one mesh, same-mesh transfer, one-way chains
  gmsh.py         # Read/write Gmsh .msh (ASCII 2.2 and 4.1) — Gmsh never linked
  interop.py      # from_mesher: adapt a mesh built elsewhere (meshine, gmshio, ...)
```

The analytical, convergence and independent-validation tests, the examples
and the documentation are outside the package, at the repository root:
`tests/galerkin/`, `examples/galerkin/` and `docs/packages/galerkin/`.

`galerkin.from_mesher` adapts any object exposing `nodes`, `triangles` or
`tetrahedra`, `regions`, `region_names` and boundary edges or faces, and
`Mesh.by_region({"core": ..., "clad": ...})` turns region names into a
per-element material array. It is verified against meshine and gmshio; neither
is a dependency of the engine. The 3D shape, its rules and the wall-naming
schemes are in the [tetrahedral mesh format](../../docs/packages/galerkin/mesh3d_format.md).

Two readers exist for Gmsh `.msh` files, with different roles. `gmshio` is the
canonical one for new code: it reads MSH 4.1 with the full Gmsh element set and
can run the Gmsh executable itself. `galerkin.read_msh` is the dependency-free
parser for an ASCII 2.2 or 4.1 file that already exists; for a planar mesh it
returns the same `Mesh` as `from_mesher(gmshio.to_fem2d(gmshio.read_msh(path)))`
— regions and their names from the physical surfaces, boundary edges and nodes
from the physical curves, unused nodes dropped — and `write_msh` writes those
back in format 2.2. For a tetrahedral mesh it still returns only the boundary
node sets; regions and tagged faces on `Mesh3D` are follow-up work.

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
cavity solvers were built are in the [milestone validation](../../docs/packages/galerkin/milestone_validation.md)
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

Apache License 2.0 - see [LICENSE](LICENSE) and [NOTICE](NOTICE).

Copyright 2026 Yongha Kim (FieldAlgo)

Gmsh is a separate program under GPL-2.0-or-later. It is neither distributed
with this engine nor linked into it: `galerkin.gmsh` is an independent parser
for the published MSH ASCII formats, and Gmsh itself, when used at all, is run
as a separate executable. The GPL therefore does not extend to `galerkin` or to
code that uses it.

This project is not affiliated with, endorsed by, or supported by the Gmsh
project.
