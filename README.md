# OpenPhysics

OpenPhysics is a Python simulation toolkit for electromagnetic fields, heat
conduction and solid mechanics. It brings finite-element solvers, meshing,
material models and independent reference solutions into one repository.
Use the Python APIs directly, run supported models from JSON, or use the local
browser Studio: 2D optical, heat and Joule documents, 3D models whose heat, Joule
heating or thermal stress it runs, and dimensioned CAD parts and assemblies with heat,
electric, Joule and structural studies.

The project is under active development. Each feature has an explicit contract
and validation scope; the name does not imply a general-purpose coupled
multiphysics solver.

## Start here: analyse your own waveguide

The [waveguide tutorial](docs/packages/simcase/waveguide_tutorial.md)
([한국어](docs/locales/ko/pages/packages/simcase/waveguide_tutorial.md)) takes a
silicon strip from the supplied example to your own strip, rib or polygon
cross-section: effective index, mode fields and group index, with the window,
mesh and slab-mode checks that tell you whether to trust them.

For an interactive first study, the experimental [Studio workspace](docs/packages/simcase/workspace.md)
([한국어](docs/locales/ko/pages/packages/simcase/workspace.md)) lets you edit an
optical cross-section from rectangles, circles and polygons of ten lossless
materials, inspect its mesh, run modes, compare designs and save or recover a
session; its steady heat application solves one homogeneous rectangular plate
with a condition per side, and it also holds Joule heating on named regions, 3D models
and dimensioned CAD documents. After installing `simcase[studio]` in the configured
runtime, launch it with `simcase-studio --workspace`. The `openphysics` command does
the same; it comes with the `openphysics` distribution, which the workspace quick
start installs and the source installation below does not. Its Heated silicon waveguide
card opens a coupled model, steady heat feeding the optical modes through n(T) on one mesh;
electrical heating and mechanical deformation do not run in this workspace's coupled models yet.

## What you can solve

| Area | Implemented scope | Guide |
|---|---|---|
| Electromagnetics | 2D scalar and full-vector waveguide modes; resolved-mode wavelength sweeps with complex fields and mode tracking | [Model runner](packages/simcase/README.md), [vector reliability](docs/packages/galerkin/eigenspace_reliability.md) |
| Electrostatics and scattering | 2D electrostatic potential and frequency-domain Helmholtz scattering with a first-order absorbing boundary or a cylindrical PML, through the Python API | [galerkin](packages/galerkin/README.md), [milestone validation](docs/packages/galerkin/milestone_validation.md) |
| 3D cavities | Rectangular-box eigenmodes, vacuum PEC or with lossy box materials and conducting walls (complex frequencies and Q), through a Python API or a single JSON study | [Cavity API](docs/packages/galerkin/cavity_solver.md), [material cavity](docs/packages/galerkin/material_cavity.md), [JSON contract](docs/packages/simcase/cavity3d.md) |
| Electric conduction | Steady isotropic 2D Python API; region conductivity, voltage/current/insulation, explicit Neumann gauges, V/E/J and Joule heat | [Electric API and coupling contract](docs/packages/galerkin/electric_steady2d.md) |
| Heat conduction | Steady isotropic 2D conduction; Dirichlet, prescribed-flux and Robin boundaries; rectangular headless JSON with side-constant boundary data and a dedicated Studio view | [Heat API](docs/packages/galerkin/thermal_steady2d.md), [flux/Robin](docs/packages/galerkin/thermal_flux_robin.md), [thermal JSON](docs/packages/simcase/thermal_steady2d.md), [boundary JSON](docs/packages/simcase/thermal_steady_boundary2d.md), [Studio](docs/packages/simcase/thermal_studio.md) |
| Transient heat | 2D Python engine and rectangular headless JSON/API/CLI/save; fixed P1, consistent mass/backward Euler, constant isotropic properties, explicit times and sampled Dirichlet/insulation; dedicated Studio time/field/history views | [Transient heat](docs/packages/galerkin/transient_heat.md), [document](docs/packages/simcase/thermal_transient2d.md), [validation](docs/packages/galerkin/transient_heat_validation.md), [Studio](docs/packages/simcase/thermal_transient_studio.md) |
| Material regions | Piecewise-constant isotropic materials on named 2D mesh regions for steady and transient heat, elasticity, thermal expansion and both heat→mechanics workflows in Python; steady and transient heat JSON documents with shapes over a background | [Region materials](docs/packages/galerkin/multimaterial.md), [region documents](docs/packages/simcase/thermal_regions2d.md) |
| Solid mechanics | Static 2D linear elasticity, plane stress/strain and global Cartesian boundary traction; a headless rectangular JSON document with side displacement components, side tractions and a constant body force | [Elasticity](docs/packages/galerkin/elasticity2d.md), [traction](docs/packages/galerkin/elasticity_traction.md), [JSON contract](docs/packages/simcase/mechanics2d.md) |
| Thermal expansion | Prescribed nodal-temperature mechanics, optional total traction, and an explicit same-mesh steady heat→mechanics workflow; a headless rectangular JSON document that solves steady heat and then thermal stress | [Prescribed temperature](docs/packages/galerkin/prescribed_temperature_thermoelasticity.md), [total traction](docs/packages/galerkin/thermoelastic_traction.md), [workflow](docs/packages/galerkin/thermal_mechanical_workflow.md), [JSON contract](docs/packages/simcase/mechanics2d.md) |
| Joule heating | Same-mesh steady electric/heat Python workflows; constant or temperature-dependent conductivity, elementwise power transfer and thermal energy balance | [Joule workflow](docs/packages/galerkin/joule_heating.md) |
| Transient thermal stress | Quasistatic linear small-strain mechanics at selected stored transient-heat times on the same fixed mesh, through an explicit second Python call | [Transient heat→mechanics](docs/packages/galerkin/transient_thermal_mechanical.md) |

### Where each feature is available

| Feature | Python API | JSON / CLI | Studio |
|---|---|---|---|
| 2D waveguide modes and sweeps | Yes | `em.modes2d` (passive absorption supported) | Yes |
| 2D electrostatics and scattering | Yes | Electrostatics: `em.electrostatics2d` on a `2d` or `axisymmetric` component; scattering: no | No |
| 3D cavity: vacuum PEC, lossy materials and walls | Yes | `em.cavity3d` | No |
| Steady electric conduction | Yes | `electric.steady2d`: homogeneous rectangle or material regions | No |
| Steady heat | Yes | Rectangular `thermal.steady2d` | Dedicated view; workspace heat plate |
| Transient heat | Yes | Rectangular `thermal.transient2d` | Dedicated views |
| Heat with material regions | Yes | `thermal.steady2d`, `thermal.transient2d` with shapes | Dedicated views, within region limits |
| 3D steady heat | Yes | `thermal.steady3d` on a `3d` component | Experimental 3D view; workspace 3D models |
| 3D transient heat | Yes | `thermal.transient3d` on a `3d` component | Experimental 3D view |
| 3D steady Joule heating | Yes | `joule.steady3d` on a `3d` component, constant σ | Experimental 3D view |
| 3D steady heat→thermal stress | `simcase.run`, `simcase.solve_thermoelastic3d`; solver [`galerkin.solve_thermoelasticity_3d`](docs/packages/galerkin/thermoelasticity3d.md) | `mechanics.thermoelastic3d` on a `3d` component: fixed and roller supports, no loads, size-limited direct solve | Experimental 3D view |
| 3D static elasticity and prescribed-temperature thermoelasticity with optional perfect bonds | [Tetrahedral solids](docs/packages/galerkin/elasticity3d.md) and [thermal stress](docs/packages/galerkin/thermoelasticity3d.md) | [`mechanics.elasticity3d`](docs/packages/simcase/mechanics_elasticity3d.md): supports and loads, no heat | No |
| 3D structural modes of a supported solid | [Frequencies and mode shapes](docs/packages/galerkin/structural_modes3d.md) | [`mechanics.modes3d`](docs/packages/simcase/mechanics_modes3d.md) | No |
| Modes of an assembly of reduced 3D parts (Craig–Bampton) | [Part reduction, assembly and limits](docs/packages/galerkin/substructuring3d.md) | No | No |
| Heat transfer through imperfect contact between 3D solids | [Steady state](docs/packages/galerkin/thermal3d.md#finite-thermal-contact-between-solids) · [Heater pulse](docs/packages/galerkin/transient_heat3d.md#finite-thermal-contact-during-a-pulse) | No | No |
| Forced vibration of a supported 3D solid | [Complex displacement and stress](docs/packages/galerkin/structural_harmonic3d.md) | [`mechanics.harmonic3d`](docs/packages/simcase/mechanics_harmonic3d.md) | No |
| Random base vibration of a supported 3D solid | [Response PSD, RMS and effective mass](docs/packages/galerkin/random_vibration3d.md) | No | No |
| 3D transient heat and quasistatic thermal stress | [Switched heater](docs/packages/galerkin/transient_heater_3d.md) | [`mechanics.transient_thermoelastic3d`](docs/packages/simcase/mechanics_transient_thermoelastic3d.md) | No |
| Voltage-driven 3D heater with temperature-dependent resistivity | [Coupled transient example](docs/packages/galerkin/temperature_dependent_heater_3d.md) | [`joule.transient3d`](docs/packages/simcase/joule_transient3d.md) | No |
| Linear elasticity | Yes | `mechanics.elasticity2d`: homogeneous rectangle or material regions | No |
| Steady heat→thermal stress | Yes | `mechanics.thermoelastic2d`: homogeneous rectangle or material regions | No |
| Prescribed-temperature and transient heat→mechanics | Yes | No | No |
| Steady Joule heating | Yes | `joule.steady2d`, `joule.temperature2d`: homogeneous rectangle or material regions, constant or σ(T) | Region documents on the Joule routes; workspace Joule application |
| 3D electrostatics and capacitance | `simcase.run` | [`em.electrostatics3d`](docs/packages/simcase/em_electrostatics3d.md) | No |
| 2D and axisymmetric magnetostatics | `simcase.run` | [`em.magnetostatics2d`](docs/packages/simcase/em_magnetostatics2d.md) | No |
| Axisymmetric eddy currents and TM0 ports | `simcase.run` | [`em.eddy_current_axisymmetric`, `em.tm0_axisymmetric`](docs/packages/simcase/em_axisymmetric.md) | No |
| Driven 3D guide with TE10 ports | `simcase.run` | [`em.driven3d`](docs/packages/simcase/em_driven3d.md) | No |
| Stokes and Navier–Stokes flow | `simcase.run` | [`flow.stokes2d`, `flow.navier_stokes2d`](docs/packages/simcase/flow2d.md); [`flow.stokes3d`, `flow.navier_stokes3d`](docs/packages/simcase/flow3d.md) | No |
| 3D acoustics and vibroacoustics | `simcase.run` | [`acoustics.pressure3d`, `acoustics.modes3d`](docs/packages/simcase/acoustics3d.md); [`mechanics.vibroacoustic3d`](docs/packages/simcase/mechanics_vibroacoustic3d.md) | No |
| 3D linear buckling and transient structural response | `simcase.run` | [`mechanics.buckling3d`](docs/packages/simcase/mechanics_buckling3d.md); [`mechanics.transient3d`](docs/packages/simcase/mechanics_transient3d.md) | No |
| 3D piezoelectricity: static, natural frequencies, harmonic response | [Static, modes and harmonic](docs/packages/galerkin/piezoelectric3d.md) | Static only: [`piezoelectric.static3d`](docs/packages/simcase/piezoelectric_static3d.md) | No |
| Dimensioned CAD parts and assemblies | No | No | [Workspace CAD](docs/packages/simcase/cad_support.md): steady and transient heat, electric, Joule, structural and thermo-structural studies, parameter sweeps |

Python-only capabilities do not automatically appear in JSON or Studio. Every JSON physics
type, with its examples, is listed in [simcase's supported documents](docs/packages/simcase/overview.md#supported-documents).

With the optional `simcase[export]` extra, saved results can be written as VTU
files for ParaView: rectangular steady heat, including flux and convection sides,
rectangular transient heat, steady/transient heat with material regions,
electric conduction and Joule heating, linear elasticity and thermal stress, and the cavities (vacuum PEC,
or materials and lossy walls). Transient heat supports one time or every stored
time as a `.pvd` series. See [Viewing in ParaView](docs/packages/simcase/overview.md#viewing-in-paraview).

### Current limits

- Heat→mechanics coupling is one-way: an explicit second Python call with no
  feedback to heat. Fully coupled thermal feedback is not supported.
- 2D transient heat has no restart, time-dependent flux or convection, or automatic coupling.
- The steady heat→mechanics workflow does not yet accept the separate
  Robin/flux/traction extensions.
- 2D prescribed-temperature and transient heat→mechanics and 2D scattering are
  Python-only. The 2D mechanics documents cover a homogeneous rectangle with
  side-constant data or material regions with named boundaries (isothermal
  elasticity, or steady heat then thermal stress).
- 2D heat and mechanics are plane models per unit depth. Rectangular JSON heat
  documents set boundary conditions on the four outer sides; region documents may
  also name boundaries of their geometry block.
- `em.modes2d` supports passive absorption and [PML/leaky/constant-radius modes](docs/packages/simcase/pml_modes.md);
  candidates require independent PML/mesh convergence checks. Variable curvature, nonlinear
  mechanics and geometry sweeps are not supported.
- Studio's 3D view runs `thermal.steady3d`, `thermal.transient3d`, `joule.steady3d` and
  `mechanics.thermoelastic3d` documents and refuses the other 3D kinds. Its 2D routes refuse
  mechanics, cavity and axisymmetric documents, and take heat documents with material regions
  only within its region limits. CAD studies run only in the workspace.
- The VTU export rejects waveguide modes. Steady heat and Joule documents
  include their flux/Robin load arrays; complex cavity fields are written as
  `_real`/`_imag` pairs; elasticity and thermoelastic strain and stress become
  named scalar components.

## Packages

All implementation sources and their documentation are available here. Each
package has its own distribution, version, dependencies and license notices.

| Package | Purpose |
|---|---|
| [galerkin](packages/galerkin/README.md) | Finite-element engines and field postprocessing |
| [galerkin-refsol](packages/galerkin-refsol/README.md) | Independent analytical references and published benchmarks; import as `refsol` |
| [meshine](packages/meshine/README.md) | 2D triangle meshes for material regions, and layered tetrahedral meshes |
| [meshloom](packages/meshloom/README.md) | Tetrahedral mesher with a compiled exact-arithmetic kernel: polyhedral inputs and its builder's curved primitives, not yet accepted; closed triangle surface (STL-like) import is experimental |
| [gmshio](packages/gmshio/README.md) | Optional Gmsh executable integration, MSH reader and mesh adapters |
| [physmat](packages/physmat/README.md) | Material properties, optical dispersion and Drude–Lorentz fitting |
| [simcase](packages/simcase/README.md) | JSON documents, headless runner and optional local Studio |
| [sipi](packages/sipi/README.md) | Signal and power integrity: quasi-static PCB transmission-line cross-sections |

The ninth distribution, [openphysics](packages/openphysics/README.md)
is the complete product from 0.0.2: it installs these packages with Studio and
provides the `openphysics` command, which opens Studio. 0.0.2 is not on PyPI yet;
PyPI holds only an empty `0.0.1` name reservation, so `pip install openphysics` from
PyPI does not install the toolkit. The repository root is not an installable
distribution. **Use the checkout installation below, or install 0.0.2 from a
wheelhouse as in the [workspace quick start](docs/packages/simcase/workspace_quickstart.md).**

## Install from source

CI runs the full regression on CPython 3.12 and Ubuntu 24.04. For a Linux checkout:

```bash
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
python -m venv .venv
source .venv/bin/activate
python -m pip install -e packages/galerkin -e packages/galerkin-refsol -e packages/meshine -e packages/gmshio -e "packages/physmat[rii]" -e "packages/simcase[studio,test]" -e packages/sipi
```

`meshloom` builds a compiled Rust kernel: install it with a Rust toolchain on the
path (`rustup`; the version is pinned in `packages/meshloom/rust-toolchain.toml`)
and `maturin`, for example `python -m pip install maturin -e packages/meshloom`.

Run commands from the repository root. Running Python inside `packages/` can
shadow installed modules with the directories of the same name.

Gmsh is optional and separately installed: mesh generation needs `gmsh` on PATH
or `GMSH_EXECUTABLE`; reading existing MSH files does not. Built-in optical
materials work without downloading the full refractiveindex.info database.
For pinned dependency and database versions, use the [development guide](docs/development.md).

## Run an example

Validate and run the supplied slab-waveguide document:

```bash
python -m simcase validate examples/simcase/slab_te_check.json
python -m simcase run examples/simcase/slab_te_check.json -o slab_results
```

Explore 2D optical models and heat documents in Studio:

```bash
python -m simcase.studio --no-browser
```

Open `http://127.0.0.1:8765`. Studio is a local tool, not an authenticated
multi-user service. Keep it off untrusted networks. CLI entry points are
`simcase`, `simcase-run` and `simcase-studio`; documents are format
`"openphysics": "0.3"` ([document format 0.3](docs/packages/simcase/document_format.md)), and a format 0.2 document is refused
by name.

Try a headless heat document or standalone Python examples:

```bash
python -m simcase run examples/simcase/thermal_slab.json -o thermal_results
python examples/galerkin/thermal_steady2d.py
python examples/galerkin/elasticity_traction.py
python examples/galerkin/thermoelastic_traction.py
```

More documents are in [`examples/simcase`](examples/simcase) and
more scripts in [`examples/galerkin`](examples/galerkin).

Use a fresh output directory for each saved run and retain exclusive control
until saving and cleanup finish. Hostile filesystem races and atomic rollback
are outside acceptance. Read each contract for units: thermal APIs use Kelvin,
heat flow per depth is W/m, mechanical force per depth is N/m and physical
elastic energy per depth is J/m.

## Validation and platform support

Physics features are checked against independent analytical references,
conservation identities, negative controls and mesh-convergence studies. Each
feature's criteria and limits are in its contract and validation documents,
linked from the [documentation index](docs/README.md). Run the full source suite
from the repository root:

```bash
python -m pytest -q
```

| Scope | Platforms | What it covers |
|---|---|---|
| Full source regression | Linux, Python 3.12 | Full source suite, Studio JavaScript checks, all nine distributions built and installed, numerically sensitive tests under two forced BLAS kernels |
| Installed-package acceptance | Linux, macOS, Windows, Python 3.12 | Linux: every Python test against all nine wheels, built from sdists and installed with their extras outside the checkout. Each OS: eight implementation sdists built into wheels and tested in a fresh environment for package bytes, bundled assets, public API/CLI/save behavior and heat save/I-O robustness |

Installed acceptance is not a full macOS or Windows regression. Package metadata
requires Python 3.12 or later, and the required CI tests only Python 3.12 (a weekly
report-only run covers the non-slow suite on 3.13 and 3.14); `OS Independent` classifiers
and `py3-none-any` wheels describe metadata, not a tested platform matrix. meshloom's compiled
wheels are built for manylinux 2.17 x86_64 and aarch64, macOS 11 x86_64 and arm64, and
Windows x64; CI installs and tests the ones for its own runners only. A
commit's results are in its required `tests` check on GitHub Actions. The
[development guide](docs/development.md) lists the checks and commands.

## Documentation

| Page | Content |
|---|---|
| [Documentation home](docs/README.md) | Choose a reading route, in English or Korean |
| [Getting started](docs/getting-started/index.md) | Installation, first model and examples |
| [Build a model](docs/modeling/index.md) | Geometry, materials, mesh and package composition |
| [Physics problems](docs/physics/index.md) | Electromagnetics, heat, electric/Joule and mechanics/coupling |
| [Execution guide](docs/guide/index.md) | Python, JSON/CLI and Studio routes |
| [Results and trust](docs/results/index.md) | Saved fields, export, conservation and convergence |
| [API and document contracts](docs/reference/index.md) | Package inputs, outputs, units and limits |
| [Theory and numerical methods](docs/theory/index.md) | Formulations behind the implemented solvers |
| [Validation and benchmarks](docs/validation/index.md) | Independent references, measured scope and historical records |
| [Developer guide](docs/development/index.md) | Environment, CI, contribution and documentation maintenance |

Usage and validation guides under `docs/` have complete Korean counterparts;
start from the [Korean index](docs/locales/ko/pages/index.md).

## Contributing and security

See [CONTRIBUTING.md](CONTRIBUTING.md) for changes, bug reports and questions, and
[SECURITY.md](SECURITY.md) for private vulnerability reporting. The default
branch, `main`, contains reviewed changes; feature branches may contain
unvalidated work.

## License

Original code and documentation are licensed under **[Apache-2.0](LICENSE)**.
[NOTICE](NOTICE) and package notices preserve third-party terms: embedded
refractiveindex.info optical data is CC0 1.0, Gmsh is separately installed under
its own license, and dependency licenses are not replaced by this repository's
license.

Every dependency, external program, dataset and published reference, with its
license and how it is used, is listed in
[third-party software](docs/third-party.md).

Temperature-dependent two-way coupling: [Python API](docs/packages/galerkin/temperature_joule_heating.md).

Electric conduction and constant/temperature-dependent Joule heating: [JSON/CLI contract and examples](docs/packages/simcase/electric_joule.md).
