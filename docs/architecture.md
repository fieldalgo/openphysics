# OpenPhysics architecture

**English** | [한국어](locales/ko/pages/architecture.md)

OpenPhysics is the repository and toolkit. **`galerkin` is its finite-element
engine**, one of eight implementation packages under `packages/`. The packages
have separate distributions and can be used independently where their
dependencies permit. See the [installation guide](overview.md).

## Package map

```mermaid
flowchart TB
    Input["JSON / CLI / Studio"]
    Python["Direct Python API"]

    subgraph OP["OpenPhysics — public repository"]
        Sim["simcase<br/>Model documents · Run control · Results<br/>Optional Studio"]
        Gal["galerkin<br/>FEM engine<br/>Electromagnetics · Heat · Solid mechanics"]
        Mesh["meshine<br/>2D triangle meshing"]
        Mat["physmat<br/>Material properties · Optical dispersion"]
        GIO["gmshio<br/>Gmsh integration · Mesh reader"]
        Ref["galerkin-refsol<br/>Independent analytical references"]
        SIPI["sipi<br/>SI/PI · Transmission-line cross-sections"]

        Sim -->|uses| Gal
        Sim -->|uses| Mesh
        Sim -->|uses| Mat
        Mesh -.->|from_mesher adapter| Gal
        GIO -.->|from_mesher adapter| Gal
        Ref -.->|expected solutions in tests| Gal
        SIPI -->|uses| Gal
        SIPI -->|uses| Mesh
    end

    Input --> Sim
    Python --> Gal
    GIO -.->|optional subprocess| Gmsh["External Gmsh executable"]
```

Solid arrows show entry points and orchestration dependencies. Dashed arrows
show optional mesh interoperability, independent validation or an external
executable. This is a package relationship map, not one mandatory sequence of
calls: each study uses the components it needs. Direct Python use is also
available for the other packages; the diagram highlights the solver entry point.

| Package | Responsibility |
|---|---|
| [simcase](packages/simcase/overview.md) | JSON model schema, study dispatch, results and saved output; optional browser Studio. |
| [galerkin](packages/galerkin/overview.md) | Finite-element assembly, solvers and field postprocessing for implemented electromagnetic, thermal and mechanical models. |
| [meshine](packages/meshine/overview.md) | 2D triangular meshes for material regions. |
| [physmat](packages/physmat/overview.md) | Material models and properties, optical dispersion, refractiveindex.info access and fitting. |
| [gmshio](packages/gmshio/overview.md) | Optional Gmsh executable integration and mesh-file reading. Existing mesh files can be read without running Gmsh. |
| [sipi](packages/sipi/overview.md) | Signal and power integrity: layered PCB cross-sections, quasi-static C/L/G matrices, impedance and coupled-line modes, built on galerkin and meshine. |
| [galerkin-refsol](packages/galerkin-refsol/overview.md) | Independent analytical solutions and published benchmarks, imported as `refsol`. Tests compare solver results with these references; the reference package does not import the solver it grades. |

`galerkin.from_mesher` adapts supported mesh objects or array dictionaries into
the engine's mesh types. It does not make either mesher a mandatory solver
runtime dependency. Gmsh is installed separately and retains its own license;
see [NOTICE](../NOTICE).

The ninth distribution, [`openphysics`](packages/openphysics/overview.md),
is a meta distribution with no code that requires six of the implementation
packages, Studio's web server, VTU export, the refractiveindex.info reader and `sipi`, and gives the `openphysics` command that opens Studio. Install it with
**`pip install openphysics`**; version 0.0.1 of the name was an empty reservation. The eight implementation packages already live in this public
repository; separate historical package repositories are not needed to use them.

## Entry points and current scope

- **Python:** the broadest API surface, including standalone electromagnetic,
  steady and transient thermal, elasticity and prescribed-temperature thermoelastic models,
  plus the documented steady heat-to-mechanics workflow and transient heat-to-mechanics call.
- **JSON / CLI through `simcase`:** passive absorbing `em.modes2d`, `em.cavity3d` and the
  documented `thermal.steady2d` and `thermal.transient2d` subsets, including
  [material-region heat documents](packages/simcase/thermal_regions2d.md).
  [Electric/Joule documents](packages/simcase/electric_joule.md) add homogeneous
  rectangles for `electric.steady2d`, `joule.steady2d` and `joule.temperature2d`, and
  material regions for `electric.steady2d` and `joule.steady2d`;
  [mechanics documents](packages/simcase/mechanics2d.md) add `mechanics.elasticity2d` and
  `mechanics.thermoelastic2d` (steady heat then thermal stress).
  Python-only extensions do not
  automatically become document features. The [steady boundary contract](packages/simcase/thermal_steady_boundary2d.md)
  adds side-constant outward flux/convection and v2 raw fields; documents omitting
  both new keys retain v1.
- **Studio:** a local browser interface for 2D optical models and dedicated
  steady and transient heat views for rectangular documents and documents with
  material regions (within Studio's region limits). Generic optical
  routes keep their heat/3D guards. Structural forms, 3D models and a general
  thermal form editor are outside its scope. See the
  [steady](packages/simcase/thermal_studio.md) and
  [transient](packages/simcase/thermal_transient_studio.md) Studio guides.

These layers do not imply a general-purpose, fully coupled multiphysics solver.
The [overview](overview.md#current-limits) lists current limits; exact contracts
and validation limits are linked from the [documentation index](README.md).

## Inside galerkin: core, physics and coupling

galerkin is one distribution with layers inside it. Imports point downward:
physics modules use coupling, core and the public assembly modules; coupling
uses core; the public assembly modules (`assembly`, `assembly3d`, `edge`,
`edge3d`, `solver`) keep their names for callers and sit on core; core uses only
the mesh types (`mesh`, `mesh3d`), which import nothing else from galerkin. No module
uses another module's private (underscore) names, imported or read as
attributes, and only a class's own methods read its underscore members. What a family of modules
shares lives in core, in the package-private `_thermal_mechanical_common` (the
heat-to-mechanics workflows), `_cavity_common` (the two box cavities), `_electrostatics_common`
(the 2D and 3D electrostatic solvers' conductor, gauge and permittivity inputs), `_p2_geometry` (the P2
triangle space and its straight-sided or curved geometry, shared by every 2D P2 solve), `_electrostatics_p2` (the P2
basis and element integrals of the 2D electrostatic, magnetostatic, eddy-current and Stokes solvers), `_p2_boundary`
(the edge rule and essential data of the 2D P2 heat and elasticity solves), `_heat_p2` (the P2 steady heat body), `_elasticity_p2` (the P2 plane elasticity body),
`_magnetostatics_common` (the 2D magnetostatic and eddy-current solvers' permeability, conductor and flux-wall
inputs), `_applied_field` (the uniform applied field of the 2D and axisymmetric time-harmonic eddy-current solvers), `_bh_laws` (the B-H laws of `FrohlichBH` and `BHCurve`, which
the 2D and 3D magnetostatic solves read), `_magnetostatics3d_common` (the Whitney integrals and curls,
flux walls, tree-cotree gauge, permeability and current load of the 3D magnetostatic and eddy-current solvers), `_stokes_common` (the Taylor–Hood Stokes
system, planar and axisymmetric, its input checks and boundary summaries, shared by the Stokes and Navier–Stokes
solvers), `_navier_stokes_common` (the Navier–Stokes system on top of it: mass density, convection, its
Newton part and the residual), `_stokes3d_common` (the 3D Taylor–Hood Stokes system, its input checks and
boundary summaries, behind `stokes3d`), `_navier_stokes3d_common` (the 3D Navier–Stokes system on top of it:
convection, its Newton part, the linear solves, the residual and the mass-density input), `_flow_coordinates` (the `coordinate_system` argument of those two solvers), `_buoyant_flow_common` (the 2D buoyant flow inputs, fluid parts, coupled (u, p, T) system with its time-step hooks, and warnings, shared by the steady and transient engines), `_heat_kernels`
(the heat solvers' boundary system, 3D source load and face map), `_mechanics_kernels`
(the elasticity and thermoelasticity helpers and the temperature-snapshot hashes),
`_moving` (the moving-mesh solves behind `motion=`), `_public` (the public APIs'
text refusal, inward data and result surfaces), `_conventions` (`to_kernel` and
`to_public`, the one place a complex value changes between the public exp(−iωt) and
a kernel's exp(+iωt)) and `_waveguide_kernels` (the mode solve `solve_modes` and its pencil
`assemble_mode_system`, which `galerkin.kernels` re-exports), `_creep` (the Garofalo creep material point, whose checks,
constants, return map and batch update `_anand` and `_creep3d` reuse), `_history3d` (the strain operator and
constraint numbering of the 3D creep and viscoelastic history solvers),
or in public names of the module that owns it (thermoelasticity builds on elasticity's;
joule heating and the workflows call `galerkin.thermal.solve_steady_heat_outward`, and
the temperature-dependent Joule iteration `galerkin.electric.solve_steady_electric_outward`
and `galerkin.joule_heating.solve_steady_joule_heat_outward`: the internal outward-form
bodies outside `__all__`;
the steady 3D temperature-dependent Joule solve takes the Newton pieces `COMPLEX_STEP`,
`HALVINGS`, `conductivity_difference` and `merit_norm` of `galerkin.temperature_joule_heating`,
also outside `__all__`;
the axisymmetric eddy-current solve builds on the P1 operator of `galerkin.magnetostatics`
(`MagnetostaticSystem`, `triangle_gradients`, `assemble_local`, `current_load` and
`mesh_snapshot`, outside `__all__`)). The cavity functions are thin public layers over private bodies
in their own modules (`galerkin.cavity._solve_cavity_box`, `_solve_cavity`,
`galerkin.material_cavity._solve_material_cavity_box`, `_solve_material_cavity`), which
`galerkin.kernels` does not export. Material lookup lives in
core (`galerkin.materials` keeps its public names), and a physics module hands
core its mesh-bound containers as plain checked values (`core.loads.ElementSource`).
`tests/galerkin/test_layers.py` fails if the mesh types, core, the public
assembly modules or coupling import a module above them, or if a module uses
another's private names.

```mermaid
flowchart TB
    Sim["simcase<br/>physics registry"]
    subgraph G["galerkin"]
        Phys["physics modules<br/>thermal · electric · transient_heat · elasticity · thermoelasticity<br/>waveguide · cavity · material_cavity<br/>Joule and heat-to-mechanics workflows"]
        Coup["coupling<br/>Field · MeshSignature · transfer · OneWayChain"]
        Core["core<br/>checks · triangles · spaces · boundary · loads · constraints · quadrature<br/>backend · kernels · forms · sparse · solve · eigen"]
        Pub["public assembly<br/>assembly · assembly3d · edge · edge3d · solver"]
        Base["mesh types<br/>mesh · mesh3d"]
    end
    Sim -->|dispatches to| Phys
    Phys --> Coup
    Phys --> Core
    Phys --> Pub
    Coup --> Core
    Pub --> Core
    Core --> Base
```

| Layer | Package path | Holds |
|---|---|---|
| core | [`galerkin.core`](../packages/galerkin/src/galerkin/core/__init__.py) | Input checks, mesh and element data, edge numbering for the Nédélec spaces (`spaces`), boundary sampling, loads, constraints and quadrature. Element kernels (`kernels`), assembly into a sparse matrix (`forms`, `sparse`), and the sparse solve and eigenpair refinement with hand-written adjoints (`solve`, `eigen`). It dispatches on NumPy, JAX and PyTorch in one place (`backend`). |
| physics | `galerkin.thermal`, `electric`, `transient_heat`, `elasticity`, `thermoelasticity`, `waveguide`, `cavity`, … | One formulation each: inputs and units, the checks of its contract, assembly (from core kernels, directly or through the public functions), the solve and the result dataclass. |
| coupling | [`galerkin.coupling`](../packages/galerkin/src/galerkin/coupling/__init__.py) | Node and element `Field`s on one mesh with an SI unit, same-mesh `transfer` and the `OneWayChain` driver, which runs stages handed to it and imports no physics. The Joule and heat-to-mechanics workflows run on it. The [kernel interface](packages/galerkin/coupling.md) states what a solver must expose for another solver to consume its result. |

Each element formula lives once, as a closed-form kernel in `core.kernels`. The
assembly functions (`assemble_stiffness`, `assemble_curlcurl_3d`, …)
assemble those kernels with `core.forms` and return SciPy matrices; they take
NumPy values and refuse JAX or PyTorch ones. They, the Dirichlet solve, the physics
modules' helpers and the electromagnetic kernels (the mode solve and coordinates, the
mode overlaps and the radial PML) are reached through `galerkin.kernels`, an internal
namespace (consistent units, not part of the public API) above every layer that only
re-exports them for galerkin's modules, simcase and sipi. Physics modules that differentiate
assemble the same kernels in the input's array library, and through that route
seven solvers differentiate on JAX and PyTorch
([derivatives](packages/galerkin/differentiation.md)). The kernels are checked
against exact integrals for every coefficient form
([element definitions](reference-comparisons.md#element-definitions)).

Not differentiable yet: `material_cavity` and `mode_coordinates` assemble through
the public functions only and refuse JAX and PyTorch values (`pml` computes coefficients and assembles nothing). The public API of the coupling layer passes fields one way; the loops that run inside it are
internal modules moved from their callers ([the execution line](#the-execution-line)). A general
fixed-point driver waits for a third coupled pair, and
grid-to-mesh projection waits for a second engine
([limits](packages/galerkin/coupling.md#limits)).

### The execution line

Coupled physics is meant to run through one layer, `galerkin.coupling`. Four loops run there
today: the loop of the
[multiphysics document](packages/simcase/multiphysics_document.md#solve-order-and-loops)
(`galerkin.coupling.fixed_point`) and the three loops of Studio's CAD studies, steady and transient
conduction and heat, and heat and structure
([CAD document version 14](packages/simcase/cad_document_v14.md), `galerkin.coupling.picard`). Each
was moved as it was written: they are separate algorithms, not one (the two conduction-and-heat
loops share a stopping test; the other two have their own), and their callers still hand in every
solve and report non-convergence with their own errors. The multiphysics document
and the CAD studies do not yet solve one problem through the same loop. galerkin's own pair
workflows, such as
[temperature-dependent Joule heating](packages/galerkin/temperature_joule_heating.md), still run
their own iteration. They are being brought into the shared layer, starting with the 3D chain of
electric conduction, heat and structure. Both now solve that chain one way through the layer: the multiphysics
document ([the chain on a 3D component](packages/simcase/multiphysics_document.md#the-same-chain-on-a-3d-component)),
and the CAD studies, where two consecutive solves of a one-way run on one mesh of first-order elements hand their
field over through `simcase.carry_field3d`: the Joule heat from the electric solve of a joule study to its heat
solve, and the temperature from the heat solve of a thermo-structural study to its elastic solve (a study on
listed bodies reads the temperature at its own nodes without it). The same chain with feedback, a conductivity that
follows the temperature, runs in the loops above: the multiphysics document's in `fixed_point`, a CAD study's in
`picard`. On one mesh the two give the same state
([checked](packages/simcase/multiphysics_document.md#checks)). Until it is decided otherwise,
[`tests/simcase/test_execution_line.py`](../tests/simcase/test_execution_line.py) keeps holding these at
today's numbers:

- the built-in kinds and document types, and the types that solve two physics in one type;
- Studio's HTML pages and the pages a document opens on;
- the names of run-record formats;
- the CAD document's study kinds, the keys of a study's `coupling` and the document version;
- the functions outside `galerkin.coupling` that relax an iterate themselves.

Its lists only shrink. A change that must add an entry edits the list and says why, and a new
pair of physics is a coupling between two document types, not a new type. A maintainer decision of
2026-12-31 opens natural frequencies, contact, buckling and plasticity of CAD parts, and nothing
else; under it the CAD study kinds `modes` and `buckling` and their records `cad-modes-v1` and
`cad-buckling-v1` were added, each one physics with no coupling and no coupled loop
([CAD document version 17](packages/simcase/cad_document_v17.md)).

The last count is a stand-in for "a coupled loop of its own". It sees a function that multiplies
by a value named `relaxation` or `relaxation_factor`, or that updates `x = x + w (y - x)` inside
a loop. It does not see an alternation without relaxation, a factor under another name, several
fields solved in one Newton system, or JavaScript.

## Adding a physics

1. **Formulation in galerkin.** Add one module. Build element matrices with
   `core.kernels`, or write a kernel of the same shape (`(T, i, j)` arrays, no
   loop over cells). Assemble with `core.forms`, which checks only shapes, with
   the DOF tables of each kernel's mesh or space
   ([table](packages/galerkin/differentiation.md#assembling-core-kernels-yourself)),
   and solve with `core.solve`.
   Validate inputs with `core.checks`, and do not copy helpers from another
   physics module. [Contributing](../CONTRIBUTING.md#making-a-change) sets the
   validation evidence: independent analytical references and mesh-convergence
   checks. Record them in a contract and a validation page under
   `docs/packages/galerkin/`.
2. **Results for other physics.** Return node or element values that a
   `galerkin.coupling.Field` can carry, on the solved mesh with SI units, per
   the [kernel interface](packages/galerkin/coupling.md). A one-way workflow is
   a `OneWayChain` of existing stages.
3. **Derivatives (optional).** Keep values live from input to solve: use
   `core.backend` and kernels whose coefficients may be JAX or PyTorch arrays.
   Keep one body for NumPy and live inputs: solve the linear system once with
   `core.solve`, whose adjoint gives the derivative, and run every check on a
   snapshot of the numbers, as the steady heat, electric and elasticity solvers
   do (eigenpairs: `core.eigen`). Until then,
   refuse live values with `core.checks.refuse_live` rather than cut the
   derivative silently ([pattern and limits](packages/galerkin/differentiation.md)).
   A solver that finds its solution by iteration attaches the implicit
   derivative of its residual, never the derivative of one more pass of the
   iteration ([iterative solvers](packages/galerkin/differentiation.md#iterative-solvers)).
4. **Documents (optional).** Register a `PhysicsKind` in
   [`simcase.registry`](../packages/simcase/src/simcase/registry.py) with its
   contract validation, runner, summary and result types. The runner and schema
   dispatch on the registry and need no change. The command line handles two
   cases by name, the output check of `em.modes2d` subspace sweeps and the
   failure evidence of the temperature-dependent Joule workflow
   ([`simcase/cli.py`](../packages/simcase/src/simcase/cli.py)); a kind whose
   failures carry structured evidence adds it there. Python-only physics stays
   out of documents until it is registered. A kind from another distribution
   comes through a provider: an entry point in the group `openphysics.providers`
   whose provider returns the kinds and a data-only manifest
   ([physics providers](packages/simcase/providers.md), unstable in 0.x).

Keep English and Korean pages together, and keep numerical thresholds as
validated ([contributing](../CONTRIBUTING.md)).

## Connections in the code

The map follows the [`simcase` dependencies](../packages/simcase/pyproject.toml),
[runner](../packages/simcase/src/simcase/runner.py),
[material bridge](../packages/simcase/src/simcase/materials.py),
[mesh adapter](../packages/galerkin/src/galerkin/interop.py) and
[Gmsh integration notes](../packages/galerkin/src/galerkin/gmsh.py).
`simcase` dispatches each document by its physics type through the
[physics registry](../packages/simcase/src/simcase/registry.py): each physics family
registers its contract validation, runner, summary and result types there, so a new
physics does not edit the runner or the schema ([adding a physics](#adding-a-physics)).
The registry's kinds come from [providers](packages/simcase/providers.md): simcase's
own kinds are the built-in provider `openphysics-fem`, loaded first.
This architecture page adds no new implementation or numerical validation claim.
