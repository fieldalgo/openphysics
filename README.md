# OpenPhysics

OpenPhysics is a Python finite-element toolkit for heat, electric conduction and
Joule heating, electromagnetics, structures, acoustics, piezoelectricity, fluids and
electrochemistry, in 2D, axisymmetric and 3D. It brings solvers, meshing, material
data and independent reference solutions into one repository. Use the Python APIs
directly, run JSON documents from the command line, or use the local browser Studio,
which runs a subset of the documents and dimensioned CAD parts and assemblies with heat,
electric, Joule and structural studies. [What you can solve](#what-you-can-solve) says
which capability is available where.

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
the workspace also runs electric conduction, its heat and the thermal stress on one 3D component.

## What you can solve

<!-- capability-summary:begin -->
- **152 capabilities** in the [capability table](docs/capabilities.md): heat, electric conduction and Joule heating, electromagnetics, structures, acoustics, piezoelectricity, fluids and chemistry, plus user-defined weak forms.
- **128 JSON document types**, run from Python or the command line, cover 118 of them; the other 34 are Python engines only.
- **Studio** runs 69 of the 128 document types (50 capabilities fully), besides the studies of its CAD workspace.
- Every row names its dimension, time behaviour and linearity and links the page with its validation.
- **3D shapes and meshloom.** A 3D document whose component is one stack of flat slab layers (a single `layers` feature) needs no extra mesher. Every other 3D shape, including a plain box written without `layers`, needs [meshloom](docs/packages/meshloom/overview.md), which `pip install "openphysics[cad]"` adds. [Examples that need it](docs/capabilities.md#3d-shapes-that-need-meshloom).
<!-- capability-summary:end -->

The table is generated from the code: `python tools/capability_table.py --check`
fails in CI when a registered document type, a public galerkin module or a Studio
route is missing from it, or when a validation link breaks. To install from the
repository and run a first heat model, use [the first 15 minutes](docs/getting-started/first-15-minutes.md).

### What works well

- **Units and input checks.** Quantities in a document are written with their units
  (lengths through `geometry.length_unit`) and converted to SI by one [unit registry](docs/packages/physmat/units.md); a document is
  checked before it is solved, and each refusal names the [path and a code](docs/packages/simcase/overview.md#the-document).
- **Validation for each feature.** Each row of the table links its checks: closed-form
  solutions, mesh-refinement studies, and, for selected 3D cases, the same discrete
  solution from an independent solver on the same mesh to a relative difference of
  1e-9 ([reference-tool comparisons](docs/reference-comparisons.md)). Criteria that a
  feature missed are kept with their numbers in a [register](docs/validation/registered-not-met.md).
- **Heat and Joule heating in 2D and 3D**, steady and transient, with k(T), σ(T),
  convection and surface radiation ([3D steady heat validation](docs/packages/simcase/thermal_steady3d.md#validation)).
- **Optical waveguide modes**: scalar and full-vector modes, PML and leaky modes, and
  wavelength sweeps with mode tracking ([waveguide tutorial](docs/packages/simcase/waveguide_tutorial.md)).
- **Three entry points to the same engines**: Python, JSON documents run from the
  command line, and the local browser Studio. The [table](docs/capabilities.md) shows
  which capability is available where.

Saved results can be written as VTU files for ParaView with the optional
`simcase[export]` extra ([Viewing in ParaView](docs/packages/simcase/overview.md#viewing-in-paraview)).

### Current limits

Compared with commercial finite-element tools:

- **Problem size.** Solves run in one Python process on one machine, with SciPy sparse
  factorizations and Krylov iterations ([3D linear solve](docs/packages/galerkin/elasticity3d.md#linear-solve);
  [optional AMG preconditioner](docs/packages/galerkin/elasticity3d.md#optional-amg-preconditioner)).
  Documents refuse models above fixed bounds, for example 1,500,000 displacement unknowns
  for 3D thermal stress ([limitations](docs/packages/simcase/mechanics_thermoelastic3d.md#limitations)).
- **Elements.** Triangles and tetrahedra of order 1 or 2, with straight sides but for curved faces in some Python solvers
  and types, and hexahedra on grids of boxes; linear
  tetrahedra are stiff in bending and in thin layers ([limitations](docs/packages/simcase/mechanics_thermoelastic3d.md#limitations)).
- **CAD and meshing.** STEP import repairs gaps up to 0.001 mm and refuses other invalid
  solids ([STEP files](docs/packages/simcase/cad_support.md#step-files)); some sketch, loft
  and sweep cases fail ([known not to work](docs/packages/simcase/cad_support.md#known-not-to-work)).
  Version 1 of the built-in tetrahedral mesher is accepted as graded on main `42233693`; later changes
  are not graded, and importing closed triangle surfaces is not evaluated ([record](docs/packages/meshloom/acceptance.md)).
  Mesh generation otherwise uses a separately installed Gmsh.
- **Material data.** physmat ships a small set of sourced records: [optical](docs/packages/physmat/overview.md#built-in-materials),
  [thermal and mechanical at 293.15 K](docs/packages/physmat/overview.md#thermal-and-mechanical-records-sourced-29315-k),
  a few [temperature tables](docs/packages/physmat/overview.md#temperature-tables-sourced-linear-not-extrapolated)
  and [electrical records](docs/packages/physmat/overview.md#electrical-and-dielectric-records-sourced-room-temperature).
  Other materials are entered by value.
- **Coupling.** Specific pairs are solved together, such as Joule heating with σ(T),
  piezoelectricity, vibroacoustics and poroelasticity. In the document types, heat to mechanics is
  one-way and sequential ([transient heat to mechanics](docs/packages/galerkin/transient_thermal_mechanical.md)).
  Two paths feed the deformation back into the heat solve: the
  [gap coupling](docs/packages/galerkin/thermal_mechanical_workflow.md#two-way-gap-coupling) of the Python
  workflow and the coupled thermo-elasticity of Studio's CAD studies
  ([CAD document version 14](docs/packages/simcase/cad_document_v14.md)). A
  [multiphysics document](docs/packages/simcase/multiphysics_document.md) connects five 2D document types, or
  five types on one 3D component, on one mesh. There is no general coupled multiphysics solver.
- **Coverage.** Many capabilities exist only as Python engines, without a JSON document
  or a Studio view; the [table](docs/capabilities.md) marks them "Python only".
- **Evidence.** Verification is against closed-form solutions, other solvers and mesh
  convergence ([validation index](docs/validation/index.md)). The exceptions are
  [a few comparisons with measurements](docs/validation/index.md#comparisons-with-measurements), such as the
  [warpage of a silicon strip](docs/packages/galerkin/public_benchmarks.md#measured-case-warpage-of-a-silicon-strip-with-a-20-µm-copper-film);
  they are single cases, not a systematic validation against experiments.
- **Maturity.** The packages are version 0.0.2 and classified Alpha
  ([galerkin metadata](packages/galerkin/pyproject.toml)); install them from PyPI
  (`pip install openphysics`) or [from source](#install-from-source).

## Packages

All implementation sources and their documentation are available here. Each
package has its own distribution, version, dependencies and license notices.

| Package | Purpose |
|---|---|
| [galerkin](packages/galerkin/README.md) | Finite-element engines and field postprocessing |
| [galerkin-refsol](packages/galerkin-refsol/README.md) | Independent analytical references and published benchmarks; import as `refsol` |
| [meshine](packages/meshine/README.md) | 2D triangle meshes for material regions, and layered tetrahedral meshes |
| [meshloom](packages/meshloom/README.md) | Tetrahedral mesher with a compiled exact-arithmetic kernel: polyhedral inputs and its builder's curved primitives, accepted as graded on main `42233693` (later changes not graded); closed triangle surface (STL-like) import is experimental |
| [gmshio](packages/gmshio/README.md) | Optional Gmsh executable integration, MSH reader and mesh adapters |
| [physmat](packages/physmat/README.md) | Material properties, optical dispersion and Drude–Lorentz fitting |
| [simcase](packages/simcase/README.md) | JSON documents, headless runner and optional local Studio |
| [sipi](packages/sipi/README.md) | Signal and power integrity: quasi-static PCB transmission-line cross-sections |

The ninth distribution, [openphysics](packages/openphysics/README.md)
is the complete product from 0.0.2: it installs these packages with Studio and
provides the `openphysics` command, which opens Studio. Install it with
`pip install openphysics`; the [workspace quick start](docs/packages/simcase/workspace_quickstart.md) shows it step by step.
Version `0.0.1` of every name was an empty name reservation. The repository root is not an installable
distribution. **To work on the code or run the examples of these pages, use the checkout installation below.**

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
by name. The commands and Studio start with [one BLAS thread](docs/guide/execution-paths.md#blas-threads).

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
report-only run covers the non-slow suite on 3.13 and 3.14, and the full suite passed once on both on Linux
x86_64; macOS and Windows are not tested on them); `OS Independent` classifiers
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
