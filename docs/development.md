# Development and validation

**English** | [한국어](locales/ko/pages/development.md)

How to set up a development environment, run the checks CI runs, and read CI
results. Branch, review and release flow is in [contributing](contributing.md).
Each feature's acceptance criteria and evidence are in its own contract and
validation documents, listed in the [documentation index](README.md).

## Environment

CI pins Python 3.12.14 and Node.js 24.19.0 on Ubuntu 24.04. From the repository
root, in a Python 3.12 virtual environment:

```bash
rustup toolchain install 1.97.0 --profile minimal --component rust-src
python -m pip install -r tools/requirements-py312-linux.txt
python -m pip install --no-deps --no-build-isolation \
  -e packages/galerkin -e packages/galerkin-refsol -e packages/meshine \
  -e packages/meshloom \
  -e packages/gmshio -e packages/physmat -e packages/simcase -e packages/sipi
python -m pip check
```

`meshloom` is the one package with compiled code. Its editable install builds the
Rust kernel with maturin (pinned in the requirements) and the toolchain of
`packages/meshloom/rust-toolchain.toml`, and places the extension next to its
sources, where the tests import it. Without a build, `tests/meshloom` skips. That
extension stays there until the next editable build: tests run in-process from the
repository root import it even when a newer wheel is installed, so rebuild it after
changing `rust/` (`python -I` scripts use the installed one). The `tests/meshloom` tests that
mesh in a child process put the test run's meshloom first on the child's `PYTHONPATH`, and fail,
naming both, if the child still loads another meshloom (another package folder, kernel file or
kernel SHA-256): such a failure is not a mesher defect. After
changing `Cargo.lock` or the toolchain, regenerate the license notices with
`python tools/build_meshloom_notices.py`; CI checks them with `--check`.

`tools/requirements-py312-linux.txt` pins the validation tools and their transitive
dependencies, not the packages' runtime requirements. Update pins deliberately
in a reviewed change and rerun the source and distribution checks. Package
metadata declares Python >=3.12 and lists the 3.12, 3.13 and 3.14 classifiers. The required CI tests
Python 3.12; a weekly report-only workflow runs the non-slow suite on 3.13 and 3.14
([Newer Python versions](#newer-python-versions-report-only)), and the whole suite passed once on both on
Linux x86_64 ([Full suite on newer Pythons](#full-suite-on-newer-pythons-manual)). macOS and Windows are not
tested on 3.13 and 3.14. The lower bounds
numpy 1.26, scipy 1.11.2, shapely 2.0.2 and matplotlib 3.8 are the first
releases with Python 3.12 wheels. The non-slow suite passed on exactly those
versions once, by hand (2026-10-21, Linux, Python 3.12); CI tests only the pins.
On SciPy 1.17 and later, galerkin and simcase pass ARPACK a fixed generator
(`rng=np.random.default_rng(0)`, checked once by signature) for its restart vector; below 1.17
eigs and eigsh have no `rng`, so a search that reaches a degenerate cluster can differ from run
to run there.

The optional array libraries for `galerkin[jax]` and `galerkin[torch]` are pinned
separately. CI installs the CPU build of torch first, because the PyPI Linux
wheel pulls CUDA packages:

```bash
python -m pip install --index-url https://download.pytorch.org/whl/cpu torch==2.14.1+cpu
python -m pip install -r tools/requirements-py312-linux-backends.txt
```

Without them the JAX and PyTorch cases of the backend tests skip; the Linux CI
job checks that both import before it runs the suite, and the installed-wheel
run fails on any skip. The array-api-compat floor 1.15 was checked once by hand
with `tests/galerkin/test_core_backend.py` (2026-10-26, Linux, NumPy and JAX).

Always run from the repository root: running Python inside `packages/` or
`tests/` can shadow installed modules with directories of the same name.

Optional tools and data:

- **Gmsh**: mesh generation needs Gmsh: `GMSH_EXECUTABLE`, `gmsh` on PATH, or the
  `gmsh` wheel of the requirements in the running Python, which gmshio runs with that
  interpreter even when the environment's `bin`/`Scripts` is not on PATH (Linux also
  needs the system libraries the workflow installs). It is a separate process and is
  not bundled. The tests that start Gmsh themselves, in `tests/meshine` and
  `tests/galerkin`, and `studies/geometry3d_slice6_reference_values.py` run
  `gmshio.gmsh_command()` too, so the wheel needs no PATH entry there either. A `gmsh` on PATH comes before the wheel; when it
  is a wheel's launcher, gmshio runs it with the Python beside it (or, with none
  there, the running Python's wheel) rather than PATH's `python`; see
  [gmshio](packages/gmshio/overview.md#install).
- **refractiveindex.info database**: `tools/rii-revision.txt` pins a full commit of
  [polyanskiy/refractiveindex.info-database](https://github.com/polyanskiy/refractiveindex.info-database).
  `python tools/fetch_rii.py <dir>` fetches exactly that commit and rejects a dirty
  or different cache. Set `PHYSMAT_RII_PATH=<dir>/database`; an explicitly set
  but invalid path fails the two database tests instead of skipping them. The
  data is CC0 1.0, stays outside the source tree and is not shipped. Citation:
  M. N. Polyanskiy, *Refractiveindex.info database of optical constants*,
  Scientific Data **11**, 94 (2024), https://doi.org/10.1038/s41597-023-02898-2.
- **Chrome or Chromium**: the installed Studio browser check uses an already
  installed browser. If none is found, the check fails; it is never skipped. The workspace,
  multiphysics, multiphysics session and project scripts start it through
  `tools/studio_browser/browser_launch.mjs`: they wait up to 60 s for its DevTools endpoint to list
  a page, then up to 60 s for that blank page to answer its first commands, and when either does not
  happen, stop it and start it once more on a new port with a new profile
  directory. Every failed attempt is recorded in `report.json` (`browserLaunch`: the command line,
  the exit code or signal and the last 4000 characters of stderr), and a second failure fails the
  check. Only the launch is retried, never a Studio stage; `tests/simcase/studio_browser_launch.cjs`
  checks this with a fake browser. At the end, each of the four scripts stops the processes it
  started (SIGTERM, then SIGKILL after 10 s), prints its last line and exits with its status, so a
  browser process that outlives it, or holds its output pipe, cannot keep a finished check running
  (on 2026-11-24 the project script passed on macOS and then ran until the job's limit); the same
  test checks this with a child that ignores SIGTERM and one that leaves a pipe open.
  Each of the four first prints the checkout it serves (`[served] <python>: simcase from <path> (git
  <revision>)`, from `tools/studio_browser/served_origin.mjs`): the scripts start Python with `-I`, which ignores
  `PYTHONPATH`, so the interpreter's own site-packages decide the code under test; give `--python` an environment
  whose simcase is the checkout you mean to check.

The source Studio Node step runs every `tests/simcase/*.cjs` contract, including
the experimental workspace. Distribution validation additionally copies the
`studio_workspace_*.cjs` tests and checks them against verified installed static bytes.

## Repository layout

`packages/<name>/` holds what the distribution `<name>` ships and nothing else:
`pyproject.toml`, `setup.py`, `README.md`, `LICENSE`, `NOTICE` and the import
package in a src layout, `packages/<name>/src/<import name>/`. Tests, examples,
package docs and tools live at the repository root, so nothing they use can
enter a distribution:

| Package | Code | Tests | Examples |
|---|---|---|---|
| `packages/galerkin` | `src/galerkin/` | `tests/galerkin/` | `examples/galerkin/` |
| `packages/galerkin-refsol` | `src/refsol/` | `tests/refsol/` | `examples/galerkin-refsol/` |
| `packages/meshine` | `src/meshine/` | `tests/meshine/` | `examples/meshine/` |
| `packages/meshloom` | `src/meshloom/` (Python), `rust/` (kernel) | `tests/meshloom/` | — |
| `packages/gmshio` | `src/gmshio/` | `tests/gmshio/`, with its `.geo`/`.msh` fixtures in `tests/gmshio/data/` | `examples/gmshio/` |
| `packages/physmat` | `src/physmat/` | `tests/physmat/` | `examples/physmat/` |
| `packages/sipi` | `src/sipi/` | `tests/sipi/` | `examples/sipi/` |
| `packages/simcase` | `src/simcase/`, with the Studio static files in `src/simcase/studio/static/` | `tests/simcase/`, including the Studio JavaScript checks (`*.cjs`) | `examples/simcase/` (JSON documents, and `gallery.py`, which draws `docs/gallery/`) |

Each package's pages (contracts and validation reports) are in
`docs/packages/<name>/`, with the Korean pages in
`docs/locales/ko/pages/packages/<name>/`. `tools/` holds the repository checks,
the pinned validation environments, the reviewed license inventory and
maintainer scripts such as `tools/build_physmat_tables.py`, which regenerates
physmat's embedded tables; [tools/README.md](../tools/README.md) says which of
them required CI runs. `physmat/unit_tables.json` is generated from
`physmat/quantities.json` by `python -m physmat.units --write` (`--check`
compares); the generator ships in the package, so that
`tests/physmat/test_units.py` (R3) checks it against installed wheels too. [benchmarks/](../benchmarks/README.md) holds timing benchmarks and
[studies/](../studies/README.md) diagnostic scripts; people run them and
required CI does not. The `openphysics` meta distribution has no code, tests or examples; it requires seven packages (`simcase` with its `studio` and `export` extras, `physmat` with `rii`) and provides the `openphysics` command, which opens Studio.
From the root, `python -m pytest` collects `tests/` and `tools/tests/`, the tests
of the tools (`testpaths` in the root
`pyproject.toml`, which also declares the `slow` marker). The root `conftest.py`
puts each package's `src/` folder first on the import path, so the tests use
this checkout's code.

To run one package's tests, from the repository root:

```bash
python -m pytest -q tests/galerkin                 # one package
python -m pytest -q tests/galerkin -m "not slow"   # without convergence studies
python -m pytest -q tests/gmshio/test_msh.py       # one file
node --test tests/simcase/*.cjs                    # Studio JavaScript checks
```

**API units scan.** `tests/galerkin`, `tests/refsol` and `tests/physmat` each run
`test_api_units_scan_<package>.py`, which checks every parameter of the public API (the
`__all__` of the public modules) against the units convention. A parameter is either a
`physmat.units` registry name with an `api` place, keyword-only and without a dimensional
default, or a structural name, and no name ends in a unit token. Public methods include
`__call__`; the constructors of the result classes that solvers return are not scanned.
The shared logic and its data are in `tests/_support/`: `api_scan.py`, the public and
internal module lists, the closed lists of structural names and result classes, and the
removed names. Every other module is internal and says "Internal module, consistent
units" in its docstring. Each package's `api_units_allowlist.json` is empty and may
not grow: a new violation fails. So every public module is clean: every name
of the removed-name list is asserted absent, and a `str` given to any public quantity
parameter must raise `TypeError`. A removed name with a scope (and a note that
says why) is asserted absent only in those modules: `refsol.bent_slab` no longer takes
`radius` (now `bend_radius`), while `refsol.fiber` takes the registry name `radius`.
`galerkin.kernels` and `physmat.kernels` are
internal namespaces that re-export kernels in consistent units for simcase and sipi: no
public name equals one of their names, and no public name is one of their objects. A structural name added after the list was frozen
carries a reviewer note; the category "deferred to the materials step" (physmat's record
arguments, such as `datum_temperature`) also names the condition that ends it.
`galerkin.panel_electrostatics` is the public SI face of the internal boundary- and
corner-panel modules (`galerkin.laplace_*`), which stay internal and unchanged; its
results equal theirs bit for bit ([panel electrostatics](packages/galerkin/panel_electrostatics.md)).

**Complex conventions.** Public complex values of galerkin and refsol follow
exp(−iωt); a kernel that computes in exp(+iωt) is converted only by `to_kernel` and
`to_public` of the package's private `_conventions` module.
`tests/galerkin/test_conventions.py` reads the package code of galerkin, refsol and
simcase (not sipi, not the tests) and allows a conjugation (`conj`, `conjugate`, or
`0.0 - x.imag` and `-x.imag`) only there, in simcase's boundary functions, and on the
closed list `tests/galerkin/conventions_allowlist.json` of mathematical conjugations,
each with its function, source line and reason; an entry that no longer matches fails.
It also checks the passive signs of each converted output (electrostatics so far) and
that a JAX and a PyTorch gradient pass through the conversions.

## Running the checks

```bash
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m pytest -q -ra                    # full source suite
node --test tests/simcase/*.cjs            # Studio JavaScript checks
python tools/check_distributions.py        # build, inspect and install all packages
python tools/run_installed_tests.py        # every Python test in tests/ against installed wheels
python tools/check_rules.py                # the repository's own rules, about half a minute; run it before a push
python tools/preflight_tests.py origin/main..HEAD   # quick checks of the test files a range adds
python tools/check_licenses.py             # installed licenses vs. the reviewed inventory
python tools/check_markdown_links.py       # relative links and #anchors in all Markdown files
python tools/check_release_version.py      # one version across the nine distributions
python tools/changelog.py --check          # changelog fragments in changelog.d/
(cd tools/pyodide_smoke && npm ci && node run.mjs)   # meshine and galerkin under Pyodide (32-bit index type)
```

For a quick loop, run the tests related to your change and leave the full suite
to CI. Tests marked `slow` (mesh-convergence studies) are included in the full
run; `-m "not slow"` skips them locally. A subset pass does not replace CI. The
corner-field panel convergence studies (harmonic and linear) are the exception: each is longer than a
CI test partition, so they also need `OPENPHYSICS_PANEL_STUDIES=1` and run in the
dispatch-only job `panel-studies` of validate.yml (input `panel_studies=true`), while
the regular suite checks their
recorded values at the resolution their other tests solve (`tests/_support/panel_studies.py`).

Before pushing a branch that adds or renames test files, `tools/preflight_tests.py BASE..HEAD`
checks in about a minute what the installed and source parts would otherwise find after a full
run. For each `test_*.py` the range adds, copies or renames it checks that its basename is unique
among the tracked test files, that the default run (no `OPENPHYSICS_*` variable) collects at least
one test from it, that no `skipif` depends on an environment variable (an opt-in row is defined
only when its variable is set, since the installed run fails on any skip), and that it reads
package files through the imported package (`importlib.resources.files(pkg)`,
`Path(pkg.__file__)`), not through `packages/<name>/src`. It then collects `tests` and
`tools/tests` (no collection error) and runs `tests/galerkin/test_layers.py` and
`tests/galerkin/test_conventions.py`; `--no-run` keeps only the file checks. A range that does
not end at the clean `HEAD` is checked in a temporary worktree of its last commit. It replaces
neither the installed run nor CI: on the head of PR #714 it found the five problems that run's CI
reported, and on the replacement head (PR #715) none.

Output directories of the CI scripts must be new or empty, so results from an
earlier run cannot mix in. `check_distributions.py` writes to `.validation/dist/`
and `run_installed_tests.py` to `.validation/installed/`, unless `--output` names
another directory.

The installed-package check runs on any OS from a clean Python 3.12 environment:

```bash
python -m pip install -r tools/requirements-py312-windows-thermal.txt
python -X utf8 tools/check_platform_install.py
```

The requirements file's historical name does not limit it to Windows. `--shard`
runs part of the checks after the shared setup (builds, install and audits, which always
run). The `workspace` job exercises the session through a server restart, recovery,
optical and Joule solves, file operations, and the open-boundary study. The `optical-contexts` job exercises
the remaining optical scenarios, each in its own fresh browser context. The `consumers`
job runs the other installed checks. The default `all` runs every check. Its Studio browser
checks, the workspace check among them, need Node 22 or newer on `PATH` and a
preinstalled Chrome, Chromium or Edge (found in the usual places, or named by
`CHROME_PATH`); without them the check fails rather than skips.

## What CI runs

The `Validate packages` workflow (`.github/workflows/validate.yml`) runs on main
pushes, Ready pull requests and manual dispatch. Branch pushes and draft PRs do
not run it. Its jobs run in parallel:

| Job | Platform | What it checks |
|---|---|---|
| `repository-rules` | Ubuntu 24.04 | The repository's own rules, first and in a minute or two (`python tools/check_rules.py`, below) |
| `linux-py312` | Ubuntu 24.04, three jobs: `checks`, `distributions`, `studio` | License, release-version, changelog fragment, meshloom kernel and Markdown link checks; fast preflight groups; all nine distributions; Studio Node checks; one steady, transient and region Studio resource observation each |
| `linux-py312-tests` | Ubuntu 24.04, thirty-six jobs, thirty on pull requests | The source suite with the pinned RII database, but for the test files that run the CAD worker, in as many time-balanced parts run at the same time: every test on main pushes and manual dispatch; on pull requests without the tests that take 30 s or longer (the fast tier, below) |
| `linux-py312-cad-tests` | Ubuntu 24.04, four jobs, six on pull requests | The other test files of the source suite, those that run the CAD worker, in the same way; these jobs wait for `cad-worker` |
| `installed-tests` | Ubuntu 24.04, sixteen jobs; main pushes and manual dispatch only | The Python tests in `tests/`, without the slow ones (`tools/shards/slow_tests.json`), against all nine wheels, built from sdists and installed with all their extras (but `openphysics[cad]`, which needs the CAD worker) outside the checkout, in sixteen time-balanced parts run at the same time |
| `blas-kernels` | Ubuntu 24.04, two jobs | Numerically sensitive tracking, eigenspace, material-cavity (complex dense and sparse eigensolves), acoustics independent-assembly, fiber-reference, length-unit independence and semiconductor drift-diffusion tests under two forced OpenBLAS kernels; on a pull request the Haswell job also runs the fast tests nearest to the change |
| `installed-platforms` | Ubuntu 24.04, macOS 15, Windows 2022, three jobs each; main pushes and manual dispatch only | Eight packages built from sdists into wheels and tested in a fresh environment outside the checkout. Each OS runs the workspace session, the independent optical browser scenarios, and the other consumer checks in parallel. The Windows and macOS consumer jobs then install the pinned `gmsh` wheel (`--gmsh`, check `installed-gmsh`), audit the licenses again and run gmshio's Gmsh cases with real Gmsh, with the wheel not on PATH and the temporary folder (`%TEMP%`, `TMPDIR`) under a folder name that is not ASCII; each fails on any skip |
| `pyodide-smoke` | Ubuntu 24.04; not needed by `tests` | One small meshine and galerkin case under Pyodide (CPython on wasm32, where NumPy's index type is 32-bit) in Node, compared with the same case under the job's Python (browser-runtime smoke check, below) |
| `studio-3d-faces-browser` | Ubuntu 24.04 | The faces of fixed temperatures and named selections on the Studio 3D page, in Chromium through the pinned Playwright against a local Studio (`tools/studio_browser/model3d_faces_browser.mjs`), then the 3D model builder, heat and browser recovery checks (`model3d_builder_browser.mjs`, `model3d_heat_browser.mjs`, `model3d_recovery_browser.mjs`), each against its own Studio (Studio 3D faces browser check, below) |
| `meshloom-v26-wheel`, `meshloom-v26`, `meshloom-v26-compare` | Ubuntu 24.04, four jobs; main pushes and manual dispatch only | meshloom's V26 in full: C1–C9 at h = 0.1, C3 included, with one abi3 wheel on Python 3.12 and 3.15, and the two Pythons' digests compared |
| `geometry3d-full-*` (fifteen jobs in `main-only.yml`: `g1-boxes`, `g1p-prisms-1`, `g1p-prisms-2`, `footprint`, `curved-builders`, `g1c-curved`, `rings-gaps`, `rings-reproduction`, `surface-spheres`, `surface-hold-out`, `surface-rest`, `cavity`, `estimate`, `grading`, `count-transient`) | Ubuntu 24.04, fifteen jobs at the same time; main pushes and manual dispatch only | The stage 5 geometry checks G1 and G1-P in full: `tests/simcase/test_geometry_engine3d.py` and `tests/simcase/test_geometry_engine3d_extrude.py` with `OPENPHYSICS_GEOMETRY3D_FULL=1` (all 200 seeded box sets and all 200 seeded prism sets, the prism sets split by seed between `g1p-prisms-1` and `-2`; pull requests run 25 of each in the source parts), the cavity studies P4 and P5 of `tests/simcase/test_geometry_cavity3d.py` (pull requests skip them) and QE3, QE4 and QE-M of `tests/simcase/test_cavity3d_mesh_route_main.py` ([cavities meshed by element size](packages/simcase/cavity3d.md#3d-component-with-meshelement_size); defined only in this job), the count refusal A1 of `tests/simcase/test_mesh3d_count_limit.py` (pull requests skip it) the transient 3D heat checks TH3 and TH3t of `tests/simcase/test_thermal_transient3d_main.py` ([transient heat on a 3D component](packages/simcase/thermal_transient3d.md#validation)), Q4 of the quadratic 3D heat solve on the pair 8 to 16 of `tests/galerkin/test_thermal3d_p2_order.py` (in `count-transient`; pull requests run the rest of the file), the curved features' G1c on all 200 sets with P6 and X1 of `tests/simcase/test_geometry_curved3d.py` (`g1c-curved`), D1′ of `tests/simcase/test_studio_model3d_curved_agreement.py` on its seven documents (in `curved-builders`), the footprint layers' G1-L on all 200 sets of `tests/simcase/test_geometry_engine3d_footprint.py` (`footprint`; pull requests run 25 of each), the nested sampled surfaces of `tests/simcase/test_geometry_curved3d_rings.py` in two jobs and the surface estimate's band of `tests/simcase/test_geometry_curved3d_surface_estimate.py` in three (its longest row alone), the display fixes N1, N2 and the far documents of `tests/simcase/test_geometry_display3d_fixes.py` in full (in `curved-builders`), the distance grading's `tests/simcase/test_mesh3d_estimate_grading.py`, `test_mesh3d_estimate_work.py` and `test_mesh3d_grading_visibility.py` and X3 of `tests/simcase/test_crosscheck_skfem_thermal_steady3d.py` against scikit-fem (`grading`) and slice 6's stored-reference ladder of `tests/simcase/test_reference_geometry3d_slice6.py` (in `curved-builders`; pull requests run its h = 0.2 m tier only), against the abi3 wheel of `meshloom-v26-wheel` ([3D boxes and slab layers](packages/simcase/geometry_engine3d.md#validation)) |
| `heat3d-solver-gates`, `heat3d-solver-hard` | Ubuntu 24.04, two jobs at the same time; main pushes and manual dispatch only | The iterative solve of `thermal.steady3d` above 10,000 free unknowns: `tests/simcase/test_thermal_steady3d_solver_gates.py` with `OPENPHYSICS_HEAT3D_SOLVER_GATES=1`, the nine cases against G1–G5 in `heat3d-solver-gates` and the hard cases H1–H5 in `heat3d-solver-hard` (970.5 s in one process locally, 2026-12-02, so split in two), against the abi3 wheel of `meshloom-v26-wheel` ([3D heat](packages/galerkin/thermal3d.md)) |
| `elastic3d-solver-gates` | Ubuntu 24.04; main pushes and manual dispatch only | The iterative solve of 3D elasticity on larger systems: the five large cases (26,460 to 79,380 unknowns) and T11's other two loads of `tests/galerkin/test_elasticity3d_iterative_solve.py` with `OPENPHYSICS_ELASTIC3D_SOLVER_GATES=1` (`-k "large or other_loads"`; 250.5 s and a peak of 3.0 GiB locally); pull requests run the file's other tests ([3D elasticity](packages/galerkin/elasticity3d.md)) |
| `elastic3d-amg-gates` | Ubuntu 24.04; main pushes and manual dispatch only | The AMG preconditioner of the 3D elastic iteration on larger systems: the main tier of `tests/galerkin/test_elasticity3d_amg.py` with `OPENPHYSICS_ELASTIC3D_AMG_GATES=1` (`-k test_main_`: the weak-scaling cube at 16^3 to 48^3 cells, up to 345,744 unknowns, Kelvin at 24^3 and the Lamé cylinder's order; 749 s locally); pull requests run the file's other tests ([3D elasticity](packages/galerkin/elasticity3d.md#optional-amg-preconditioner)) |
| `electrostatics3d-gates` | Ubuntu 24.04; main pushes and manual dispatch only | 3D electrostatics on faceted spheres under refinement: EC3 and EC4(b) of `tests/galerkin/test_electrostatics3d_main.py` with `OPENPHYSICS_ELECTROSTATICS3D_GATES=1`, meshloom's nested spheres at h = 0.1 to 0.035 m (up to 72,258 nodes; 207 s single-threaded and a peak of 1.91 GiB locally); pull requests run `tests/galerkin/test_electrostatics3d.py` ([3D electrostatics](packages/galerkin/electrostatics_3d.md#validation)) |
| `studio-mesh3d-w8` | Ubuntu 24.04; main pushes and manual dispatch only | Check W8 of the Studio 3D mesh job: `tests/simcase/test_studio_mesh3d_job.py` with `OPENPHYSICS_STUDIO_W8=1` against a real Studio server (a job estimated at about 73 s, 272,109 tetrahedra, cancelled 3 s after it starts; the child gone 2 s after Cancel, nothing kept, server RSS within 50 MB), W8-run, and T1's TH7 (`tests/simcase/test_studio_heat3d_transient_cancel.py`: a 3D transient run cancelled 3 s into its solve), against the abi3 wheel of `meshloom-v26-wheel` ([3D view, checks](packages/simcase/studio_3d.md#checks)) |
| `studio-stress3d-caps` | Ubuntu 24.04; main pushes and manual dispatch only | The absolute caps S1 on a Studio thermal stress run under the engine's bound: `tests/simcase/test_studio_stress3d_caps.py` with `OPENPHYSICS_STUDIO_STRESS_CAPS=1` through `POST /api/model3d/run` in one fresh process per case (card 1 at 9.5 µm and the bound's cube on the meshloom route at 0.32 mm and the extrude route at 0.37 mm, each as Studio runs it and with the iteration off; each must peak at 4,096 MiB or less and finish within 1,800 s, registered 2026-12-06 before measuring; pull requests check only the list of cases), against the abi3 wheel of `meshloom-v26-wheel` ([3D view, solid mechanics](packages/simcase/studio_3d.md#solid-mechanics-thermal-stress)) |
| `galerkin-order-gates` | Ubuntu 24.04; main pushes and manual dispatch only; 180-minute limit | Registered galerkin order tests too long for a pull request part, each defined only when its switch is set: the spatial orders of 2D transient Navier–Stokes, `test_spatial_orders_with_dt_tied_to_h` of `tests/galerkin/test_transient_navier_stokes_solver.py` with `OPENPHYSICS_NAVIER_STOKES_ORDER_GATES=1` (`n = 8 ... 64`, 8 to 181 steps; about 7 min on one core locally, `n = 64` almost all of it); and the all-levels row of the registered B2′ retry of transient 3D heat with `k(T)` and radiation, `test_b2_prime_uniform_refinement_all_levels` of `tests/galerkin/test_thermal_radiation3d_transient_conductivity_model.py` with `OPENPHYSICS_RADIATION3D_KT_GATES=1` (finest level about 460 s on one core locally); and the spatial and wall-force orders of 3D transient Navier–Stokes on the pair `4 → 8`, `test_w1_w7_orders_on_the_pair_4_to_8` of `tests/galerkin/test_transient_navier_stokes3d.py` with `OPENPHYSICS_NAVIER_STOKES3D_ORDER_GATES=1` (264 s on one core locally); and the registered rates of adaptive 2D elasticity, the six heavy rows of `tests/galerkin/test_adaptive_elasticity_rates.py` with `OPENPHYSICS_GALERKIN_ADAPTIVE_HEAVY=1` (10 min together). Four run at once. Run from the checkout, without meshloom; the step lists its node ids in `NODES` and checks that exactly those ran. Pull requests run the files' other tests in the source and installed parts ([2D transient Navier–Stokes](packages/galerkin/transient_navier_stokes.md#validation), [thermal radiation](packages/galerkin/thermal_radiation.md#transient-3d-with-a-conductivity-model)) |
| `Validate main-only` (`validate-main-only.yml`) | Ubuntu 24.04; manual dispatch only | The jobs of `main-only.yml` for a branch, without the rest of `validate.yml`, and the gate `main-only-gate`; evidence only together with a green pull request run on the same head SHA (see below) |

The single required check is **`tests`**. It passes only when all six parts
succeed (all jobs of each split part, all nine installed-platform jobs and the Studio 3D faces browser check among them); a failed, cancelled or skipped part fails it. On main
pushes and manual dispatch it also needs the job `main-only` to succeed: it calls
`.github/workflows/main-only.yml` (the three meshloom V26 jobs, the fifteen `geometry3d-full-*` jobs, the five solver-gate jobs
`heat3d-solver-gates`, `heat3d-solver-hard`, `elastic3d-solver-gates`, `elastic3d-amg-gates` and `electrostatics3d-gates`, `studio-mesh3d-w8`, `studio-stress3d-caps` and `galerkin-order-gates`), whose own gate job fails unless every one of them succeeded. On pull requests
`main-only`, `installed-tests` and `installed-platforms` do not run, and `tests` needs all three skipped. Every change, including documentation, needs it.
`pyodide-smoke` is not among the jobs `tests` needs: its result shows on the pull request and does
not block it.

**The parts that wait for the CAD worker.** Only the test files listed in
`tools/shards/cad_worker_files.json` run the worker, so only the parts of `linux-py312-cad-tests` wait for
its build. Many of those tests skip without a worker, so the other parts must not simply lack it: there
`--cad-worker=without` puts a stand-in in its place, which tests find like the worker and which records
every call and fails, and a part with a call fails and names the test's file. A test also requires every
test file that can reach the worker, through the modules it imports, to be listed as running it or as only
naming it. To classify a new file:

```bash
PYTHONPATH=tools/shards python -m pytest -q -p openphysics_shard --cad-worker=without tests/simcase/test_new.py
```

**Caches filled on `main`.** `warm-caches.yml` builds the CAD worker, its SolidCraft build and meshloom's
kernel as soon as a push to `main` changes their sources (or their cache keys), outside the queue of the
full runs. A pull request reads only the caches `main` wrote and its own, and while a full run waited for
the one before it, every new pull request compiled the worker again. The keys and paths are written once,
in the actions under `.github/actions/`, which that workflow and `validate.yml` share. It is not a required
check: when it fails or a cache was evicted, `validate.yml` builds what is missing.

**Studio 3D faces browser check** (`studio-3d-faces-browser`). The job runs
`tools/studio_browser/model3d_faces_browser.mjs` in Chromium against a Studio server it starts. It is
the only guard of six call sites of the Studio 3D page: six mutations there pass every other check
and fail only in this script. Playwright is pinned in `tools/studio_browser/package-lock.json`
(1.63.0, Apache-2.0; a CI tool, never part of a distribution), and the job downloads the Chromium
that version drives. `tests` has needed it since its pull request and the next five main pushes were
all green (2026-12-02); during that window it was outside the gate. Since 2026-12-03 the job also
runs `tools/studio_browser/model3d_builder_browser.mjs` (the 3D model in the workspace: 15 checks,
30 to 31 s in a cloud container) and `model3d_heat_browser.mjs` (its heat, Run and Results: 11 checks
and the recorded W14 times, 34 to 35 s), after the faces check whatever its result: no job ran them
before, and the server's answers had changed under both unseen. Since 2026-12-04 it also runs
`model3d_recovery_browser.mjs` (the 3D model in browser recovery: RC6, RC7, RC9, RC10; 22 to 23 s).
Since 2026-12-23 it also runs `open_document_browser.mjs` (bare JSON documents opened with File › Open and run;
every kind of file from every page; 15 checks, 52 s). Since 2026-12-24 it also runs `typing_browser.mjs` (a field typed in while the server answers at
once, late or with an error, or when a run is done, and values typed but not applied, on every page; 37 checks), `page_files_browser.mjs` (Save and Export on the pages of their own;
15 checks, 20 s) and `unsaved_browser.mjs` (on those pages nothing typed or changed goes without a word: other rows and tabs,
another document, a reload; 20 checks). The last step then runs `open_asks_browser.mjs` against the same server (the same for the
models of a project, and what comes back after a reload, and text typed on the 3D model page and not applied; 34 checks, 75 s).
Each of the eight steps starts its own Studio server on its own port (8765 to 8772), fails if
that port already answers before it starts the server or if the server exits while it waits, and stops
and waits for its server when it ends, so no server can answer for another step; the job's artifact
keeps the eight output folders. To run them
locally, from the repository root:
`(cd tools/studio_browser && npm ci && npx playwright install chromium)`, then
`python -m simcase.studio --no-browser --port 8765 &` and
`node tools/studio_browser/model3d_faces_browser.mjs http://127.0.0.1:8765 out-dir` (or
`model3d_builder_browser.mjs`, `model3d_heat_browser.mjs`, `model3d_recovery_browser.mjs`, `open_document_browser.mjs`, `typing_browser.mjs`, `page_files_browser.mjs` or `unsaved_browser.mjs` against a fresh server).

Not in CI: `leave_page_browser.mjs` (leaving a page for another model loses nothing; 1 min) and `apply_browser.mjs` with
`apply_documents.py` (every kind of document in other units and with accepted values: each form applied unchanged, each
number changed once; 363 documents), and `workspace_inputs_browser.mjs` (the same for the optical, heat plate and Joule
workspace; 1 min), and `evidence_browser.mjs` (the fold "How far can I trust this answer?" on the 3D results; 1 min).
Run them after a change to a page's fields or to how a page is opened or left.

**Main-only jobs, one definition.** The jobs main pushes and manual dispatch run and pull requests
do not are written only in `.github/workflows/main-only.yml` (`on: workflow_call`). `validate.yml`
calls it as the job `main-only`; their checks show as `main-only / <job>`. Until 2026-11-29 the
geometry checks were one job, `geometry3d-full` (the name the package pages and test files still
use), which outgrew its 30-minute limit (a manual dispatch, run 46246819995: the G1 and G1-P step alone took
22 min 21 s, and the job was cancelled at 30 min). They are now fifteen jobs, one per family of checks,
run at the same time, each with `OPENPHYSICS_GEOMETRY3D_FULL=1`, the same pytest lines and its own
share of the "check that it ran" JUnit assertions, and its own artifact `geometry3d-full-<family>`.
GitHub does not document the result of a calling job when a called job is skipped, so the file's
own `gate` job (`if: always()`) needs every other job and fails unless each one succeeded.
G1-P is split by seed between `geometry3d-full-g1p-prisms-1` and `-2` (2026-12-01): as one job it
reached 18:08 on a main push (run 46667367153; 10:40 to 18:08 over thirteen main runs, the runner's CPU
deciding), close to the 20-minute rule. `OPENPHYSICS_GEOMETRY3D_G1P_PART=k/n` (read only with
`OPENPHYSICS_GEOMETRY3D_FULL=1`) keeps the seeds with seed % n == k % n: part 1 runs the 100 odd seeds
and the rest of `tests/simcase/test_geometry_engine3d_extrude.py` (563 s of that run's 1027.6 s of
tests), part 2 only the 100 even seeds (`-k`, 464 s). Each part's JUnit check names its exact seeds,
and the test checks that the two seed sets are disjoint and together every seed. Part 2 also
runs the pinched-cell regression on 400 slab sets, 300 nearest-apex sets and 300 lattice sets.
The JUnit report records how many seeds each of those three tests exercised.
`tools/tests/test_main_only_split.py` checks that the families together run exactly what
`geometry3d-full` ran (each test file once, with the same flags; each assertion line in one family),
that the gate needs every other job, that one skipped, cancelled or failed job fails the required
`tests` (the gates run with bash), and that `validate.yml` defines none of these jobs itself.

**Adding a check to a main-only family.** A check that pull requests skip and main runs in full
goes into a job of `main-only.yml`, never into `validate.yml`, as its own commit:

1. **Family.** Put it in the family whose test files it imports or whose subject it shares;
   otherwise start a new family (step 5).
2. **The pytest line.** It goes in a run step with `env: OPENPHYSICS_GEOMETRY3D_FULL: "1"` (and the
   check's own switch, if it has one). The step copies each file it runs into `$RUNNER_TEMP/g3d`,
   changes to that directory, names the files explicitly (never a directory, so no helper is
   collected) and writes `--junitxml="$RUNNER_TEMP/g3d-out/<name>.xml"`. The tests run outside the
   checkout because the root `conftest.py` would import meshloom's source without its compiled
   kernel and skip them.
3. **The check that it ran.** The same step then reads that JUnit report. Its first assertion is the
   counts line, `assert counts == {"skipped": 0, "failures": 0, "errors": 0}, counts`; the next
   names the new tests, by exact name or exact count, and the step prints `<n> tests; <what> ran`. A
   test that skips counts as passing for pytest, so without these lines a skipped check reads green.
4. **The prepare step.** The family's "Prepare the copy outside the checkout" step copies every
   module and data file the run files import or read but do not run, such as
   `test_geometry_engine3d.py` or a stored-reference JSON, before any run step.
5. **A new family.** Copy `geometry3d-full-cavity` under a new id `geometry3d-full-<family>`, with
   the artifact name equal to the id, `needs: meshloom-v26-wheel` and `timeout-minutes: 30`. List the
   id in the gate's `needs`, in its `RESULTS` and in its job count. A family must take at most 20
   minutes, job start to end, on the slowest runner seen; one that passes 20 minutes on a real run is
   split by seed with an explicit k/n partition and a test that every seed runs exactly once.
6. **The test.** In `tools/tests/test_main_only_split.py`, add each run file with its pytest flags to
   `BEFORE_FILES`, each new assertion line to `BEFORE_ASSERTIONS`, the copied-only files to the
   family's `HELPERS`, a new family to `FAMILIES`, and a file split by seed between families (as
   G1-P is) to `PARTITIONS`. These lists pin what the families run
   together; removing an entry needs its reason in the commit message. The test applies these rules
   to the job-id prefixes in `FAMILY_SWITCH` (`geometry3d-full-`, `heat3d-solver-`, `elastic3d-solver-`),
   each with the switch its pytest steps set to 1; a job under a new prefix adds its prefix and switch
   there in the same commit.
7. **Before merge.** Dispatch the branch once:
   `gh workflow run validate-main-only.yml --ref <branch>`. Record the run id, the green `main-only-gate`, the green pull request run on the same
   head SHA and the new check's job minutes in the pull request. After a rebase, dispatch again.

**Validate main-only.** `.github/workflows/validate-main-only.yml` runs the same file for a branch
on manual dispatch only (`gh workflow run validate-main-only.yml --ref <branch>`), without the rest
of `validate.yml`; its jobs show as `dispatch-main-only / <job>` and its gate is `main-only-gate`,
never `tests`. A green `main-only-gate` means only that the main-only jobs passed on that SHA; it
counts as evidence for main-only steps only together with a green pull request run on the same head
SHA. Checks of a `workflow_dispatch` run never count for a pull request's required checks: GitHub
does not evaluate them there ([troubleshooting required status checks](https://docs.github.com/en/pull-requests/collaborating-with-pull-requests/collaborating-on-repositories-with-code-quality-features/troubleshooting-required-status-checks)).
A full dispatch of `validate.yml` on a pull request's head SHA posts a `tests` check too, but it
neither satisfies nor delays the pull request's required `tests` (PR #463: the dispatch's `tests`
passed at 06:58 UTC; the PR merged at 08:42, 3 s after its pull request run's `tests`).

**The gate never skips.** A job skipped by its `if` counts as passing for a required check, and
GitHub evaluates only the newest check suite of a workflow on the head commit. So `tests` runs on
every event (`if: always()`). On a pull request event whose payload is a draft, every other job is
skipped and `tests` fails at once with "This run was triggered while the pull request was a draft;
mark it ready for review to validate." A red `tests` on a draft is expected; marking the pull
request ready for review starts the real run. A draft-payload run has its own concurrency group
(suffix `-draft`), so it cannot cancel a real run; for pushes, manual dispatch and non-draft pull
requests the group is unchanged. One case remains: if GitHub creates the draft-payload run after
the ready run of the same head (on 2026-11-29 the `opened` event of #490 created its run 84 s after
the `ready_for_review` run), that red run is the newest suite and the pull request stays blocked on
it, even when the real run passes, until it is returned to draft and marked ready again. Before
this, that order cancelled the real run and left `tests` skipped, which counted as passing.
`tools/tests/test_validate_gate.py` pins the gate's `if`, the draft step, the gate's verdicts for
each event (run with bash), the other jobs' draft skip and the concurrency group.

**meshloom V26 jobs.** The source test parts run V26 (validation3d.md) on every pull request without C3 at
h = 0.1 and on one Python. C3 at h = 0.1 has about 1.27 million tetrahedra (513 s and 2.1 GiB per run on one
core), so the test's five runs do not fit a part. `meshloom-v26-wheel` builds the abi3 wheel with the pinned
maturin; `meshloom-v26` installs it on Python 3.12 and on 3.15 and runs the test with `MESHLOOM_V26_FULL=1` from a
copy of `tests/meshloom` outside the checkout (the root `conftest.py` would import meshloom's source without its
kernel and skip the test), then checks in the JUnit report that the test ran and passed; `meshloom-v26-compare`
requires the same SHA-256 per case on both Pythons. Pull requests allocate no runner for these jobs.

**Linux job.** After the license check, `tools/check_release_version.py` checks that
the nine distributions share one version (see [Publishing](#publishing)) and
`tools/changelog.py --check` checks the [changelog fragments](#changelog-fragments), then a
Markdown link check runs: every relative link and
`#anchor` in the repository's tracked Markdown files must resolve (external URLs
are not fetched; fragment links are resolved by the fragment check). Preflight groups (steady boundary, transient documents, steady
and transient Studio, transient thermomechanics) run next so a broken
contract fails within minutes. The distribution checks, the Studio Node checks
and the resource observations follow. Without the source suite the job took 8 to
11 minutes on 2026-11-20; its 45-minute limit only stops hung runs, since hosted
runner speed varies.

**The repository's rules first** (`repository-rules`). Layers and private names inside and between the
packages, the one entry to SciPy's SuperLU (`galerkin.core.solve`), sign and unit conventions, stored reference values, Markdown links, registers, changelog fragments,
release versions and the workflows are checked from the repository's files by `tools/check_rules.py`. The job
waits for no other and needs neither the CAD worker nor meshloom's kernel, so a broken rule shows in a minute or
two, not at the end of a source part. It is an early answer, not a replacement: the source parts and the `checks`
part run the same checks again. A new test that only reads the repository's files belongs in the list in that tool.

**Source tests** (`linux-py312-tests`). The whole suite, `python -m pytest` with
the root configuration (every test in `tests/` and `tools/tests/`), runs in forty
jobs at once, four of them `linux-py312-cad-tests`. Each job runs the test files that
`tools/shards/openphysics_shard.py` assigns to its part: whole files (large ones by test, below), largest
first, each to the part with the least time so far, by the per-file seconds in
`tools/shards/durations.json` (a file missing from the table counts as the
median). Every part computes the same assignment from the same files, found by name, and imports only
its own (reading all of them took each part about a minute), so together the parts run every collected test exactly once; no test is
selected by name. The end of each log names the part's files, tests and
estimated time. On one job the suite took 44 to 70 minutes on 2026-11-20,
depending on the runner CPU, and its four parts 10 to 21 minutes on 2026-11-21;
by the table of PR #349's run 45409971229 (2026-11-24, every collected file listed)
a part of eight was about 21.5 minutes of tests plus about 3 minutes of setup. With the
boundary- and corner-panel tests (2026-11-25) the table sums to about 378 minutes; twelve
balanced parts still ran 21 to 42 minutes of tests because runner speed varies, so CI runs
sixteen parts of about 24 minutes by the table, and from 2026-12-02 eighteen parts of 21.7 minutes
by the table (below) for the source and installed tests. On an EPYC 7763 runner the corner-harmonic
solves run about 2.3 times slower, so the test jobs' limit was 60 minutes, and since 2026-12-10 it is 90 minutes: the registered MINRES iteration and memory test (`tests/galerkin/test_stokes3d_minres.py`) took 40 minutes on one thread locally, and the installed part that ran it did not finish within 60 minutes on a runner (run 48649842429, part 7). The limit only stops hung runs. A job stopped there can lose its log, so an installed part stops its tests after 75 minutes itself and prints the test each process was in and where it stood. A file missing from the table is counted as the
median, a few seconds, however long it runs: rebuild the table from a complete run's
`source-tests-*.xml` when files are added (part 5 of main's run 45415835896 reached the
limit after the 3-minute `test_studio_closed_target.py` was added, unlisted, on a slow
runner). Since 2026-12-03 the table keeps each file's slowest time over eight complete main runs
of 2026-12-01 to 03 and, for the files the last five of them first contain or change, one pull request run each
(`--slowest`, below; each run's source parts and installed parts, sixteen of each before 2026-12-03
and eighteen after, with the tests
moved by the split below mapped to their new file from the same JUnit times): 616 test files, 393.8
minutes, 21.9 minutes per part of eighteen by the table. On 2026-12-10 the files of the batch in run
48649842429 (the files it adds or changes) were added from that run's JUnit times, each keeping its longest time; the
other files keep their times (786 test files, 670.9 minutes, 37.3 per part); `tests/galerkin/test_stokes3d_minres.py`, which no part finished there, is
its local one-thread time until a complete run measures it. On 2026-12-14 the 58 test files that PR #715's batch adds or changes (45 not listed
before) were added from its run 49256841755 the same way, each at its longest of the table, the source parts
and the installed parts (849 test files, 743.8 minutes, 41.3 per part of eighteen); with those files at the
median, that run's parts had taken 21.7 to 61.3 minutes. On 2026-12-15 the table took, from PR #719's run
49319240089, the 12 test files it adds or changes and every other test file it measured that the table did not
list, 92 files (83 new), the same way (932 test files, 815.2 minutes, 45.3 per part of eighteen): its source
part 10 had taken 79.8 minutes (76.2 of tests), 20.8 of them in `tests/simcase/test_em_tm0_axisymmetric_document.py`,
which the table counted as the median, 3 seconds. Replaying that run's per-file source times, the parts the old
table assigns take 19.5 to 78.7 minutes and those of the new table 30.3 to 59.9. The test files that run did not
collect (CAD files added to main after it) are still counted as the median. The batch of 2026-12-15 adds the
ten test files it brings that the table did not list from local one-thread times (942 test files, 832.7 minutes),
`tests/galerkin/test_magnetostatics3d_derivatives.py` the longest at 720 seconds (about 12 minutes with JAX and
PyTorch, which the source parts install), until a CI run measures them. The planar contact test files (six, each under a second) enter the same way (1002 test files). The three axisymmetric TM0 sweep test files enter the
same way at their local one-thread times on an otherwise idle machine (27.3, 46.9 and 79.8 seconds; 1011 test
files, 856.7 minutes). The 18 other test files the batch of 2026-12-15h adds enter the same way (0.5 to 70.5 seconds;
1035 test files, 865.1 minutes).
`tests/galerkin/test_transient_heat3d_factorizations.py` is taken only from the four runs after its
fixture stopped collecting garbage after every factorization (30.8 s; 1464.8 s in the two runs
before, when the collections grew with the objects of the tests before it in its part). Before it, the files of two series were missing and
counted as the median, and a source part took 30.7 minutes on main
(`tests/galerkin/test_transient_heat3d_factorizations.py` alone 485.6 s), then 26.6 minutes
(`tests/simcase/test_geometry_curved3d_region_points.py`, 282.1 s). In the first three runs the earlier table (eleven
sets of 2026-11-27/28, about 398 minutes) missed 100 of the collected files, and its longest part
took 25.4 to 26.1 minutes. The corner-harmonic files ran about five times faster in those runs than
in the earlier table with their test files unchanged
(`tests/galerkin/test_laplace_corner_harmonic_guard_field.py`: 1280.0 s then, 167.9 to 236.6 s now);
whether the runner or the library made the difference is not determined, and with the earlier
times a part could take about 52 minutes, inside the 60-minute limit. Since files are assigned whole, the largest file is a part's floor
(`tests/galerkin/test_laplace_corner_linear_field.py` was 23.4 minutes on the slowest runner
seen, and 23.3 minutes, more than a sixteenth of the suite, in the three main runs of 2026-12-01, so
its geometry-1 tests, 18.3 of those minutes, moved to
`tests/galerkin/test_laplace_corner_linear_field_unequal_pair.py`); the 5.5-minute M3 slab refinement study has its own file
(`tests/galerkin/test_cavity_mesh_slab_refinement.py`) for this reason. The corner-field
modules share each dense solve between their tests through a cache, so they are split by
the cached solve their tests share, never test by test, which would repeat those solves in
other parts. To run a part locally:

```bash
PYTHONPATH=tools/shards python -m pytest -q -p openphysics_shard --shard 2/28
```

The parts reuse meshloom's compiled kernel from a cache whose key hashes every file of
`packages/meshloom/`; when one changed, each part compiles it (about a minute).

**The installed parts leave out the slow tests** since 2026-12-24, and the source parts have their runners. Almost every
installed test also runs in the source parts, and 582 slow ones were 70 % of the installed time. In run 51516920760 each
test's opened files were recorded: the other 41,000 tests opened all 923 files of the wheels, and no slow test opened a file,
an entry point or another distribution that they had not. What is given up is the slow tests' answers with the installed
packages; the files that `node` opens by itself were not recorded. The repository variable `INSTALLED_SLOW_TESTS=run` brings
those tests back on every run, and the input `installed_slow_tests` on a manual one, with the numbers of parts from before:
25 source, 3 CAD and 28 installed.

From 2026-12-23 to 2026-12-24 both suites ran in twenty-eight parts on main (the source tests in 25 and 3 CAD parts): with eighteen, two full runs took 79 and 87
minutes, almost all of it the longest parts, and a release waits for that run. The number stops there because
in two days of runs no more than 180 jobs of the repository ran at once: those that started then had waited
two minutes in the median and up to ten, against two seconds in the median below 180. A main run now has at
most about 90 jobs at once, which leaves room for two pull request runs of 44.

**Ubuntu packages.** The jobs that load Gmsh take its system libraries through
`.github/actions/gmsh-libraries`, which calls `.github/actions/apt-packages`. Runners usually lack two small packages (185 kB), for which every job used to
fetch 15 MB of package lists; on 2026-12-23 a slow mirror did not finish that in 150 seconds and failed a run.
The action installs the package files from the Actions cache, keyed by the runner image. Without them it asks
apt with the lists already on the image, then with those of `noble` main alone from the runner's mirror, then
from Ubuntu's own server. Each attempt has a time limit, and a job that still lacks a package fails and names it.
The browser check installs the packages Playwright's dry run reports missing, mostly fonts, the same way. A
workflow does not call `apt-get` itself.

**The fast tier of pull requests.** On a pull request the source tests run in thirty-six parts, on the
runners the installed parts leave free, and with `--fast`, which leaves out the tests listed in `tools/shards/slow_tests.json`: those whose mean time over three main
runs, or whose time in a run of the fast tier itself, was 30 seconds or longer, and the tests that share a
slow solve with them (434 of about 32,000 tests). Nothing is
skipped for good: the main push run after landing runs every test of the suite, the installed parts on Linux (without these tests),
the installed-package checks on Linux, macOS and Windows and the `main-only` jobs. A test that is not in the list runs, so a new test always does. So does every
test of a test file that the pull request changes (`--changed-files=PATH`); a change to package code alone,
or to a file several tests share (`*_cases.py`, `conftest.py`, stored reference values),
does not bring its slow tests back, so run those that cover it locally and name them in the pull
request. A failure that only a slow test or an installed package shows appears on `main`: fix or revert
it before releasing that state. The `Release` workflow uploads only a commit on which a full run (main
push or manual dispatch) passed. To run the fast tier locally, or every test on a branch in CI:

```bash
PYTHONPATH=tools/shards python -m pytest -q -p openphysics_shard --fast
gh workflow run validate.yml --ref <branch>
```

**Large files are split by test.** A test file that takes more than five minutes in a run no longer goes to
one part as a whole: each of its tests listed in `slow_tests.json` is assigned on its own, and the rest of
the file together, so a pull request that changes such a file does not wait for one part to run all of it. Every
test still runs in exactly one part. The installed parts split the same files since 2026-12-24: whole, the longest took 29 minutes
by the table, where a part has 24. There a part also checks that exactly its own tests of a split file gave results. A file whose tests share work (a module or session fixture that several
tests use, a cache, or a module-level container that functions fill, also in the test modules it imports)
stays whole, because each part would repeat the work. `tools/shards/split_files.json` records the files
somebody has looked at: whether to split them, which tests, or single cases of a test, to keep together, and why. An entry may also divide the tests
that are not listed, `"rest": 3`: each goes to one of three pieces by its name, as for `test_cad_part_runner.py`, whose
150 short cases add up to eight minutes. The plugin looks for such
sharing itself: a new fixture or cache that no entry names under `shares` keeps the file whole, and the end of
every log names it (`kept whole, … min`). A test fails when a file of twelve minutes or more shares work that
nobody has reviewed.

**Files that share a solve run in one process.** Some files solve the same case, and the engine keeps that solve within a
process: the three comparisons with circles take the corner-harmonic assembly of the same polygons, 627 s in the first and 21 s
in each of the others when one process runs them (locally, 2026-12-24). `same_process` in `split_files.json`, or in a change's piece, names such
groups with the reason. A group is assigned as one file with the time of all; a file that is split or that needs 3 GB or more
follows its own rule instead.

**Two processes per part.** A runner has four virtual CPUs and most tests use one, so each source, CAD and
installed part runs two pytest processes at once (`.github/actions/source-tests/run.sh`,
`tools/run_installed_tests.py --processes 2`). A runner has 16 GB of memory and some files need most of it, so
its tests are three shares: the first runs alone, then the other two at the same time. `tools/shards/memory_files.json`
lists the files that need 3 GB or more, with the peak measured. Files from 7 GB run in first shares; the others
run in second shares, so no two of them ever run at once, also when one pull request changes several of them. A
listed file that did not change runs only its fast tests and does not need to be alone. The
assignment is still fixed before any test starts, and every test runs once. Each source part writes the peak of every
test to `source-tests-memory-of-<share>.jsonl` in its artifact. When a new test needs 3 GB or more, measure its file by itself,
since a process keeps memory of the tests before, and add the peak to the list, in your change's own piece of the tables (`memory_files`, `peak_mb`; below):

```bash
PYTHONPATH=tools/shards python -m pytest -p openphysics_shard --memory-record=peak.jsonl tests/galerkin/test_x.py
```

On 2026-12-23, before the heavy files had a place of their own, two such runs took 8.2 and 10.7 minutes against 12.8 to 13.8 with
one process; a test took as long as before in the median, and at least 6.8 GB of memory stayed free
(`source-tests-memory-<k>.txt` in each part's artifact).

Rebuild the list from complete main runs, each run's source JUnit files in its own folder, and from
runs of the fast tier:

```bash
python tools/shards/openphysics_shard.py --slow-tests run-1 run-2 run-3 --fast-runs fast-1 fast-2 --limit 30 --source "<runs>"
```

Fast-tier runs are needed because leaving out a test can make another one slow: tests that share a solve
(a module fixture or a cache) leave its whole time to the first of them that runs. In the first pull
request run a left-out plate solve took 583 s in the next test, and 1,075 s in the one after once that was
left out too. So the file records three groups: `tests` with their times, `slow_only_in_the_fast_tier` for
those slow only there, and `sharing_a_fixture_with_those` for the quick tests that ask for the same module or
session fixture as a test now at least ten times as slow; they are left out as one group, since the solve
would otherwise move to them one by one. A solve shared through a cache moves by one test per run: run
the changed files again with `--fast` until no test in them takes 30 seconds.

**A change adds a piece, not lines of the tables.** Changes that each added lines to `durations.json` or `slow_tests.json`
conflicted every time `main` moved. A change that adds, renames or removes tests writes one file of its own instead,
`tools/shards/added/<topic>.json`, named after its branch, with the entries it needs of any table:

```json
{"durations": {"seconds": {"tests/x/test_new.py": 40.0}},
 "slow_tests": {"tests": {"tests/x/test_new.py::test_long": 90.0},
                "other_tests_seconds": {"tests/x/test_new.py": 5.0},
                "removed": {"tests": ["tests/x/test_new.py::test_old_name"]}}}
```

The parts read the tables with all pieces: a piece goes before the table, and of two pieces the larger time or memory
counts. Two pieces that say otherwise how to split one file, an unknown key or a value that is no time stop the run with the name of
the piece; an entry of a test file that is gone is ignored. When a pull request that adds tests has run, write what its run shows to the piece, from a checkout that has
those tests, then read it and commit it:

```bash
python tools/shards/refresh_from_runs.py <run id> --piece <topic>
```

A time guessed before the first run hides slow tests: 38,000 seconds of a new solver's tests once ran on every pull
request because its piece gave the files' times and named no test. The repository's rules therefore fail
for a file to which a piece gives more than 30 seconds while none of its tests is listed. The command above settles it from
the run: it lists the slow tests, or records the longest one under `longest_test`, beside `seconds`, when all
are short (below 45 seconds).

Without `--piece` the script moves all pieces into the tables and writes there. That is maintenance, in a commit of its
own on the newest `main`, whose message says which runs the numbers came from.

A test that shares a module or session fixture or a cache with a listed test, but still runs on pull requests,
does that work itself there: a new one that was alone in this solved its file's columns again and took 198 s.
`slow_tests.json` therefore records these tests with their times (`left_sharing_work`), and
`tools/tests/test_slow_list_sharing.py`, among the repository's rules, fails when one is missing. Run the same
command without a run id, `python tools/shards/refresh_from_runs.py --piece <topic>`: a test that would do the shared work
alone joins the list, any other is recorded and gets its time from the next refresh. No time is typed by hand.

The parts stay even only while the times are right. From time to time, or when one part of a pull request runs much
longer than the others, set them from the newest runs, five or more because the runners' processors differ:

```bash
python tools/shards/refresh_from_runs.py --times <run id> <run id> <run id> <run id> <run id>
```

The listed tests run on `main` only, so full runs of `main` correct their times and those of whole files. Every test runs
there in a source part, and most also in an installed one, on runners that differ by up to 1.7 times. The script estimates how
slow each was from the tests they have in common and takes that out. Give it several runs: it averages them, and of a test whose time
changed by more than half it counts only the runs since. It replaces a value that is missing or off by more than 10 %:

```bash
python tools/shards/refresh_from_runs.py --main <run ids of main>
```

Do not give such a run without `--main`: there the listed tests do the work the others of their file share.

A test below the limit can be kept off pull requests too, for instance one of several in a file that add up:
give its time in `tests` and the reason in `listed_below_the_limit` of the piece. Rebuilding the list keeps these entries.

It adds tests of 45 seconds or more (half again the limit, since one run may have used slow runners), and
tests that share a solve as one group only when it takes 300 seconds or more. Until then a new test runs on
every pull request, however slow it is; a part that ran such a test names it in the run's summary, with the
command to run after that run ends. This fails the check only when such tests of one file take ten minutes or more together. The pull request that brings the test is told too: list it
before merging, or every other pull request runs it from then on.

On 2026-12-04 the weights were extended with all 18 source and 18 installed parts from each
of main runs 47311713729 and 47315648180. Of the 680 files in the latter source run, 64 had
previously received the median fallback, including a mechanics study that took 7.6 minutes
in the former run. Replaying the latter run's test-case times with weights learned only
through the former reduced the longest source part from 21.0 to 19.1 minutes and the
longest installed part from 22.2 to 20.4 minutes. Setup and runner waits are excluded.

When the suite's balance drifts, rebuild the table from the JUnit files of one
complete run (its `source-tests-*` artifacts, unpacked in one
folder), from the repository root:

```bash
python tools/shards/openphysics_shard.py --update source-tests-*.xml --source "Validate packages run <id> (main <sha>)"
```

A part runs on one runner, and the times of one run come from a mix of fast and slow
runners, so a part balanced by them can take far longer than planned on a slow runner.
`--slowest` instead keeps each file's longest time over several complete sets of
parts, each unpacked in its own folder (the `source-tests-*` artifacts of one run,
or its `installed-test-results-<k>-of-28`; `-of-18` before 2026-12-23); the parts are then balanced for the slowest
runner seen:

```bash
python tools/shards/openphysics_shard.py --slowest run-1-source run-1-installed run-2-source --source "<runs>"
```

**Distribution checks** (`tools/check_distributions.py`). Builds all nine packages
(including the `openphysics` meta distribution), each wheel from its sdist,
with pinned build tools, and checks metadata with `twine check --strict`.
Distributions ship package code only. Each sdist holds exactly its import
package under `src/`, `README.md`, `LICENSE`, `NOTICE` and build files
(`pyproject.toml`, `setup.py`, and the generated `PKG-INFO`, `setup.cfg` and
egg-info); each wheel holds exactly its import package, at the top level, and
dist-info, with `LICENSE` and `NOTICE` under `.dist-info/licenses/`. Tests,
docs, examples and tools are outside `packages/`, so no package needs a
`MANIFEST.in`. The expected contents come from the Git-tracked files of
`packages/<name>/`, not from a hand-written list: every tracked file under
`src/` (in the sdist at `src/<import name>/…`, in the wheel at
`<import name>/…`), and in the sdist each tracked top-level file above, must be
present and byte-identical to the checkout, `LICENSE` and `NOTICE` included.
Any other file in an archive fails the check, as does any other tracked file or
folder in `packages/<name>/` (only `.gitignore` is allowed besides the files
above and `src/`), such as a `tests/` or `docs/` folder, or anything in `src/`
that is not an import package.

Wheels are then installed into a fresh environment outside the checkout. Every
shipped module (except `__main__`) and Studio static file must load from that
environment with the checked-out bytes. This check does not run the pytest
suites in `tests/`; `installed-tests` runs them. It runs the wheel-specific
consumers (`tools/wheel_consumers/test_*_wheel.py`), selected galerkin and
simcase examples and the independent acceptance consumers, which exercise the
public API, CLI and saved files. They are copied from the checkout's tracked files to a temporary
directory outside it (their hashes are recorded in `consumer-file-hashes.json`)
and run with `python -I` against the installed wheels, so the checkout cannot
leak in. The installed environment must pass `tools/check_licenses.py`. The
Studio Node checks run against the installed Studio files, and the Studio browser check
runs small real models in Chrome: a steady and a transient rectangle document,
then the shipped steady and transient region examples (region colours, legend,
region table and hover). Finally
`tools/audit_distribution_artifacts.py` re-checks the retained archives'
checksums and their exact sdist and wheel contents.

**Installed tests** (`tools/run_installed_tests.py`). Builds every package, each
wheel from its sdist, and checks the archives with the same rules as the
distribution check. All nine wheels are installed, each with every extra its
metadata declares but one that requires a distribution of ours the run does not build (only
`openphysics[cad]`, for the CAD worker, whose install the release's full install checks; the log names
it, and a tool test fails if another extra is left out), into a fresh environment in a temporary directory outside the
checkout, together with the distributions that only tests need and no package
declares (`TEST_ONLY` in the script, at their pins). Next to it, the script copies the tracked files under `tests/`,
`examples/` and `docs/`, the units batch's fixture documents
(`tools/units_batch/fixtures/`, JSON data the tests read) and the root
`pyproject.toml`, but nothing under `packages/` and no other file under `tools/`;
their hashes are recorded in `suite-file-hashes.json`. Every
Python test in `tests/` then runs with `python -I -m pytest`; no test is
selected by name. Besides any failing test, the run fails if a first-party
module does not load from the installed environment, if any test is skipped or
xfailed, or if a test file (`test_*.py`, `*_test.py`) produced no results. The installed environment must
also pass `tools/check_licenses.py`. The job uses the pinned requirements, Gmsh,
the pinned RII database and required reference cross-checks
(`OPENPHYSICS_REQUIRE_CROSSCHECK=1`). Running it locally needs Gmsh
and `PHYSMAT_RII_PATH`, because tests that need them skip otherwise and a skip
fails the run. It is verified on Linux only. The source suite runs in
`linux-py312-tests`.

In CI the job runs as sixteen parts, `installed-tests (1/16)` to `(16/16)`, with
`--shard K/16 --without-slow-tests`. Each part builds and installs its own wheels (meshloom's, a minute of compiling, from the Actions cache while its files
and the build tools stay the same)
and passes pytest the test files `tools/shards/openphysics_shard.py` assigns to
it from every copied test file, by the same table as the source tests; the
result check then requires results from each of those files. The parts
together run every test file once, and each writes `shard.json` with its files
and estimated time. In one job the run took 39 to 71 minutes on 2026-11-20,
depending on the runner CPU; the eight parts of a 63-minute run would be 7.1 to
10.9 minutes each, the longest being the M3 slab refinement study alone, and
the 90-minute limit (as for the source parts, since 2026-12-10) only stops hung runs. Without `--shard`,
as locally, the script runs every test file.

**Licenses** (`tools/check_licenses.py`). Before the tests, the pinned validation
environment, and later each fresh installed environment, is compared with the
reviewed inventory in `tools/third_party_licenses.json`: declared licenses, and
every shared library a third-party wheel installs, file by file, on each OS.
Policy and the full list are in [third-party software](third-party.md).

**Installed platforms** (`tools/check_platform_install.py`). On each OS:
installed licenses, package bytes, installed module origins, bundled assets, public API/CLI/save
smoke tests, the heat save/I-O robustness tests (partial-failure cleanup,
simultaneous writers, existing targets) and two source target-protection
fixtures, plus region VTU/PVD export consumers (the export extra is installed).
The wheel consumers it copies and runs are `test_thermal_simcase_wheel.py`,
`test_electric_joule_wheel.py`, `test_transient_thermomechanical_wheel.py`,
`test_cavity_wheel.py` (without its Studio check, which runs in
`check_distributions.py`), `test_sipi_wheel.py` (stripline, microstrip, JSON
document and DC plane against Cohn, Hammerstad–Jensen and exact resistances on
coarse meshes with stated bounds) and `test_vector_modes_wheel.py` (full-vector
slab modes against `refsol.slab`, a PML leaky slab against its outgoing-root
dispersion equation, and the `vector_slab` example with and without PML through
the `simcase` CLI). The other `test_*_wheel.py` consumers run on Linux only, in
the distribution check. The three consumers added on 2026-11-02 were verified
on Linux; their first macOS and Windows runs are the CI jobs themselves.
This is installed acceptance, not a full macOS or Windows regression.
On 2026-11-24 each platform's job took 28 to 30 minutes on main; its 60-minute limit only stops
hung runs, since hosted runner speed varies.
It also installs the Studio extra's pins (`tools/requirements-py312-studio.txt`, the
Linux versions) and runs the installed workspace in the runner's browser
(`tools/studio_browser/studio_workspace_browser.mjs`): two designs, Compare, Save
session, a server restart with the page open and recovery from the start page, Compare's
mode matching on two more designs (500 → 450 nm: both modes matched with overlap ≥ 0.95, the
picker listing matched pairs), the number of modes (Modes to find refusing 0, 9 and 2.5 and holding
Run, accepting 1 and 8, in Optical modes and Study; the template asking for 8 reads *Found 3 of 8
modes above n = 1.45* with three rows; two 2000 × 400 nm cores of 8 modes matched pair by pair, the
template against one reading *no match*, the picker listing every pair and fitting at 1440 × 900 and
390 × 844; a version 9 session saved and opened with the engine's values; seven 8-mode runs (about
26 MB with every field) keeping their fields within 16.8 MB, File › Export and File › Save writing at
once with no question and the file opening a run without fields by its values), then the Joule heating application: the default strip by Picard and by Newton (iteration counts,
balances, temperature and potential ranges, the two methods agreeing within 1e-6 K; the region
mesh differs between macOS arm64 and the other platforms, so mesh-dependent values are
checked within the discretization error), a
non-converging Newton run whose refusal is shown with its text, and constant materials
(`joule.steady2d`, 20 W/m, the uniform strip's exact power). Uncaught page exceptions and
`console.error` calls fail the check (other browser log entries are not collected).
It also checks the model builder as an ARIA tree with the keyboard alone (Tab to its one tab
stop, Up, Down, Home, End, Enter, Space, Left and Right) and finds every node of the optical and
Joule heating trees by role and accessible name in the browser's accessibility tree, and it checks
Compare's loss columns (*Loss (dB/cm)* over *absorption only (closed window)* since round 24), plots framed on the core with the probe line under them at
1440 × 900 and 1280 × 800, a run clicked on Compare staying on Compare with **Open in Results**,
one selected run card, the session file still named after a page, run or mode is chosen and after
a restore, and a restore opening the page that was shown. Since round 11 it also checks no
tree node selected on Results or Compare and a node under the pointer keeping the plain fill,
the title's short *(other inputs)* only on Results and Compare, **Use this run's inputs** without a question
and Undo taking it back, the Study settings naming the next run's inputs and editing the
wavelength (1300 nm refused there as in Optical modes), and a restore card naming the file's
save time. It also checks the study settings saved with the model: Undo and Redo over a Modes to
find change, a group index box change and **Use this run's inputs** of a run with another count
and box; **File › Export › Model file…** (`optical-waveguide.json`) writing version 7 with 2 modes and the box off (the same bytes as the
version 8 file without its settings key; `tests/simcase/studio_project_study.cjs` checks the
template's file against `tests/simcase/studio_session_fixtures/inputs-v7-optical.json`), version 8 with
`modeCount` 4 or `groupIndex` true, each reopening with its settings; and a session of version 8
inputs saved as version 9 (version 12 since stable run numbers, as the tab's runs were numbered past
their places by the drops before it). Since round 12 it also checks the page tabs as a tab list named
*Pages* (Library first, one selected tab and one Tab stop, Left, Right, Home and End opening the
next, previous, first and last page; since round 13 one `role=tabpanel` page panel that every tab
controls, named by the selected tab after each key); the Compare table at 1440 × 900 and 390 × 844 with two
header rows (short labels, then A | B), the run names in the line above it, *1 ↔ 1* row headers
whose accessible names are the full pairs, the first column frozen while the others scroll inside
the table's box, every column reachable there and headers and row headers on one line; the group
index box's plain note, the same box in Physics › Optical modes, synced with Study both ways and
through Undo, a Messages line each way, *· group index on* in the next run's inputs, and the
*Off · turn on in Study or Optical modes* hint when no run shown computed n_g (since round 15 on the
line above the modes table, whose n_g header reads just *n_g*, as on Compare).
Since round 13 the Compare table fits at 1440 × 900 (pre-registered): on the 500 → 450 nm table and
the two 8-mode tables, with the Settings pane open (Compare hides the model tree), the box's
clientWidth exceeds the table's width by at least 24 px (42 to 44 px measured on Linux) and its
scrollWidth by none, no header or cell text is clipped or outside its cell, every cell is inside
the box, the Polarization cells have two lines and the n_g hint is on the line above the table; at
390 × 844 the table scrolls in its box with the line *Scroll sideways for all 14 columns ›* and a
right-edge shadow that goes at the right end.
Since slice P2 it checks the optical open boundary in a browser context of its own (stage OB):
the Outer boundary radios, Search near n_eff, the PML check box and the *Close this edge* switch
by role and name, the PML bands of the drawing, the template run all open with the PML check
(found line, *< 0.01 dB/cm* cells, 30 other candidates, both modes *no leakage resolved*; since
round 25, A6, while it computes at 1440 × 900 and 390 × 844: the job text announced by Messages
alone, one live node each for the three footer status lines, no text in two live nodes, and
**Stop waiting** by name; since round 25, A5, the job panel naming *solve 1 of 3 · search 1 of 2* and
later a group-index solve, fully visible with no horizontal scroll at both sizes, with screenshots
`job-progress-*.png`, and Messages written at most once per start, step, silence and end, never
with the time), a project file whose workspace session is version 10, Compare with a
closed run (matching off, per-side loss headers and note, 24 px to spare at 1440 × 900), and the
leakage case built in Geometry, whose document is P1's strip over a substrate (*29.15 dB/cm* and
*1006 dB/cm*, both PML-independent with the per-mode check, a loss change under 2 %; since round 25,
A4, pre-registered, mode 1's note reading *Mode 1 is the core mode: N % of |E|² in the window (PML
excluded) is in Core, which does not touch the window edge.* with N ≥ 51 and every note row equal to
the notes the page's module computes from the run as the saved file holds it; its project file
saved, opened and saved again following V-P1 (a) and (b), the run reading the same; and the mode near the cladding index at Search near n_eff 1.600), with no
horizontal overflow at 1440 × 900 and 390 × 844
([open boundary](packages/simcase/workspace.md#open-boundary-in-the-optical-workspace)).
Since the File menu it checks the menus by role and name in the accessibility tree and by keyboard
(Enter, Up, Down, Home, End, Right and Left through the Export and Browser copy submenus and the
Edit menu, Escape closing one level and returning focus), the shortcuts shown and in
`aria-keyshortcuts`, the open menus inside the page at 1440 × 900 and 390 × 844, and the one
**Open session file…** at the top of the Library at both sizes, with and without a resume offer.
The browser's real save dialog cannot be answered in a headless run, so the scripts remove
`window.showSaveFilePicker` at document start and Save goes through Studio's name dialog (Download
keeps the suggested name, so file names and bytes are checked as before); then a stub at that
boundary, whose file changes only on close as in Chromium, checks Save As (the picker options:
the suggested name, one JSON type and `id` `openphysics-project`, with no `startIn` until a file
is chosen and then the current file), the written bytes equal to the download of the same state, Save writing the same
file with no second picker call, a cancel writing nothing, a failed write aborted with the old
content whole, and a picker that throws `NotAllowedError` falling back to the name dialog. The
headless browser reports `navigator.webdriver`, where Studio never calls the picker (a stub that
would throw is not called and Save As downloads under the typed name); the picker checks set
`navigator.webdriver` to false at that boundary. The
name dialog's typed name is sanitised (`my run/<x>?` downloads as `my runx.json`). Since round 13
it checks the model's current file name on the download path: Save As *design-a-ng*, a Width edit,
then Save and Ctrl+S downloading under `design-a-ng.json` again with no name dialog (the bytes
holding the new width, Messages saying *Downloaded design-a-ng.json again* with the “ (1)” note;
since round 25, A2, pre-registered, each first asks *Download design-a-ng.json again? This browser
cannot replace the earlier file and may name the new one design-a-ng (1).json.* with **Download
again**, **Save As…** and **Cancel**: Cancel downloads nothing and reads *Save cancelled; nothing was
written.*, Download again downloads one file, and Save As… opens the Save As name dialog prefilled
with `design-a-ng.json`),
the header naming the file (since round 14 *design-a-ng.json · downloaded …* and *· changed since
downloaded*, with the title text *Your browser may have added “ (1)” to the file name.*, which the
picker path does not have, and the Save As dialog's line *Later saves download again under this
name; your browser may add “ (1)”.*),
Save As prefilled with it, **File › Open…** of that file setting it (*Opened design-a-ng.json*,
then *· changed since opened*, and Save keeping the name), **Reset design** dropping it so Save asks
with the model-based name, and a model file over 64 KiB opened through **File › Open…** refused
with *Model file exceeds 64 KiB*. Saves after an opened file keep its name in the other flows too. The real save
dialog of desktop Chrome is not driven by any check.
Since round 14 it checks the dock heading and the status bar naming both geometries (*Run 1 · design A
600 × 300 nm · current inputs 700 × 300 nm*), the change list of **Use this run's inputs** staying in
the run panel where the button was (the same text as Messages, still there after a page change, gone
after the next input edit), and the save notice saying *Current inputs (650 × 400 nm) have no run
yet.* when no run has them (and not when one does). It checks the run banner on the 500 and 450 nm
runs (pre-registered): at 1440 × 900 and 390 × 844 the tree, the settings pane and the workspace keep
their boxes exactly before the banner, while it shows (running and *Optical run complete…*) and after
an edit removes it; while it shows, every tab, ribbon button, the File menu button and the tree's
first item is the element at its centre, no visible control outside it intersects it and its own
buttons are clickable. On Compare the run list's *Compare A* and *Compare B* are bordered badges
after the label, and the buttons' accessible names still end in *· Compare A* and *· Compare B*.
Since round 15 (pre-registered) the banner is part of the view's title row: with it scrolled into
view while running and complete, at both sizes, it intersects no panel heading (the view title and
detail, the pane titles, and the headings and captions of the view and the settings), each of them
is the element at its centre, the view title is visible, and the title row, the view title and the
view keep their boxes with it and without it. With no input the complete banner leaves 5.9 to 6.6 s
after it appears (1440 × 900, measured in the page); a real mouse press leaves it within 300 ms
(390 × 844).
Since round 15 it also checks the hybrid Polarization words (*hybrid · x % TE / y % TM*).
Since round 15 it also checks the group index note on material dispersion and *Material data* in
Optical modes.
Since round 15 it also checks the step bar's wavelength as a button named *Wavelength 1550 nm,
edit* in the accessibility tree; the multiphysics check names the tree's warning badge as an image
*Modes 1: Temperature input has no source: …*, and the session check reads each Library card's
*Open model* (round 16; *Open (runs stay in this tab)* before), its description ending in *Runs
stay in this tab when you switch models; this browser can bring completed runs back after you close
it.* (round 28, G4; *Runs stay in this tab until you close it.* before) with each card whole at
1440 × 900 and 390 × 844, and (since the Library recovery change after rounds 26–30) a card's
*Kept in this browser · N runs · Restore at the top of the page* line where it had *Start new (no runs)*.
Since round 16 it checks the Save As note *This browser cannot write to the file, so later saves
download again under this name and may add “ (1)”.* (round 15 checked *Chrome and Edge save to the
same file.*, now in the user guide only), a project name taken from a file name following Save As
(*chosen*, then *design-a-ng*), and the leakage case's substrate typed key by key in T16's order
(Left x −1500, Bottom y −1200, Width 3000, Height 700) giving a 3000 × 700 nm rectangle at (−1500,
−1200) with *Width set to 3000 nm. Left x kept at −1500 nm: centred, the shape would leave the
window.*
Since round 17 (pre-registered) it ends with a stage in a browser context of its own: the workspace
note and the closed Study panel saying the outer boundary is chosen in *Physics › Optical modes*;
the group index named beside Run study while the option is ticked (*Closed window · group index on
(3 solves) · …*, round 18 words), not once cleared; seven
template runs (core mesh 30 to 42 nm) listed as Run 7 to Run 2 with *Run 1 (500 × 220 nm · 2 modes)
was dropped: up to 20 runs are kept; pin a run to keep it.* and the status line on Run 7; Run 5
and Run 6 named and compared, an eighth run dropping Run 2 and reading *Run 8 is newer than this
pair · Compare Run 8 with B*; the Compare pickers named *Run A* and *Run B* in the accessibility
tree, titled with the full label, the run number and name fitting the visible width at 1440 × 900
and 390 × 844 (since round 31, K3, their visible labels read *Run A* and *Run B* on one line inside
the page at both sizes); the T18 substrate (3000 × 700 nm at (−1500, −1200)) in a closed window with a note
row under modes 1 and 2 (*Mode 1 is mostly in Substrate (… % of |E|²), which touches the window
edge; …*, more than 50 %); after a wavelength edit the status line *Run 9 · Core 500 × 220 +
Substrate 3000 × 700 nm …*; and the template core against the substrate run on Compare with the
note for B, each unmatched row's *best x (< 0.8, not matched)* and O2's 24 px at 1440 × 900.
Since round 18 (pre-registered) a further stage in its own browser context checks the box beside
Run study: *Closed window · 2 modes* (round 28 words, G2; *Closed window* from round 20; *no timed run in this tab yet* in round 19, *no earlier run* before) before any run, *… · group index on (3 solves)* and
*Open boundary · 2 modes · 2 searches · group index on (3 solves)*, with the warning *Group
index is on: open-boundary runs with it take about three times as long.* in Messages in its own
colours, and *last such run m:ss* after a run; the Compute group's height, Run study's box and the
box's size equal within 0.5 px at 1440 × 900 and 390 × 844 with every text and with the drop line;
the Search near n_eff help ending in *(n_core + 1.444)/2.*; Run 1's inputs restored by edits giving
*No need to run: Run 1 already has these results. …* with **Show Run 1** (Run study still enabled)
and the run list's *Run 1 · closed · 500 × 220 nm …*; Run 1 viewed after Run 2 giving the status line
*… · current inputs from Run 2*; six runs giving *If you run: drops Run 1 (500 × 220 nm · 2 modes) · pin
it to keep it* (round 20 words) and **Pin Run 1**, which pins it and moves the line to Run 2 (since round 22 Messages
then reads *Run 1 pinned. If you run: drops Run 2 (500 × 220 nm · 2 modes) · pin it to keep it*); the substrate run's note
with **Use Open boundary** and **Set search near 2.46 · 4 modes** (round 22; *Search near 2.46 · 4 modes* in slice C2, *Set Modes to find to 4* in C0, *Find 4 modes* before), each setting its input and running nothing; and on
Compare the pickers and headings carrying *closed*, with O2's 24 px; no horizontal overflow at
either size.
Since round 19 (pre-registered) a further stage in its own browser context checks the shape
inspector's *Name* and *Material* fields, each with one label of that word (`for`, not wrapping);
six runs, then (since round 21, pre-registered; rounds 19 and 20 checked the drop question it
replaced) the drop line hidden while the inputs equal Run 6's (Messages *No need to run: Run 6 already
has these results.*) and back as *If you run: drops Run 1 (500 × 220 nm · 2 modes) · pin it to keep it*
when they differ; Run study starting at once (no dialog) and, with the job's status replies held in
the page until released, the line *When this run finishes, Run 1 (500 × 220 nm · 2 modes) is dropped*
with **Pin Run 1**, no horizontal overflow at 1440 × 900 or 390 × 844; Pin during the run moving the
line to Run 2; the result Run 7 dropping Run 2, Messages *… Run 2 (500 × 220 nm · 2 modes) was dropped*
with **Keep Run 2, drop Run 3 (500 × 220 nm · 2 modes) instead**, which brings Run 2 back and drops
Run 3 (*Run 2 (…) is back; Run 3 (…) was dropped instead.*, no further button, *Runs · 20 of 20 · 15
pinned* since run retention); a swap button kept from an earlier result and pressed after the next run changing nothing;
and, after a second session of one run, the Library's box leading with *Restore
newest from this browser: Optical waveguide · 1 run · Run 1* with *Kept in this browser … · not saved
to a file* under it (the record the card line counts), and the older session folded under the closed
*Earlier copies in this browser (N)* with *Older copy · kept in this browser … · not saved to a file*
(*… · older · kept …* in round 29, L2; *saved* before); restoring that older one hides the box, the
newer session stays offered as the last session at once and in Workspace tools' earlier sessions
once this tab's record is written, and the restored one is not listed again. The Library check of
the first viewport now reads the box's newest offer, which sits above the cards; since round 21 the
stages that make runs past six no longer answer a dialog. Since round 20 (pre-registered) a further stage in its own browser context checks *Closed window*
before any run, the scope note's *3 × 2.4 µm window, closed (PEC edges) or with an open boundary (PML
1 µm outside the open edges, PEC on the closed ones)* with either boundary, and, after two runs
(Modes to find 2 and 3), a reload and the restore, Modes to find set to 2 and then 3 reading *Modes to
find set to 3. No need to run: Run 2 already has these results. Run study adds a copy with the same
values.* with **Show Run 2** and the status bar *Run 2 · recovered from this browser, not recomputed
· has the results of the current inputs*, while 4, which no run has, keeps *… Run explicitly to
compute new results.*; no horizontal overflow at 1440 × 900 or 390 × 844.
Since slice C2 (pre-registered) a further stage in its own browser context (CW) checks Search near
n_eff in a closed window: since round 22 the radios *Highest n_eff above 1.45* (checked) and *Nearest
to n_eff* and the enabled field *n_eff to search near* by role and name (the box *Search near n_eff*
and its disabled field before), its help, *Closed window · near n_eff 2.46* once Nearest is chosen; the template with 4 modes reading *Found 3 of 4
modes near n_eff 2.46, above n = 1.45.* with three rows, *1 mode at or below n = 1.45 was left out.*
and the tag *closed near 2.46*, saved as a project whose workspace session is version 11
(`optical-shapes-v10`, `search_target` 2.46, 3 modes of 4); the strip over a substrate's edge note
with **Use Open boundary** and **Set search near 2.46 · 4 modes**, the shortcut setting both inputs and
running nothing (*… Press Run study to compute.*); the core-mode note on mode 3 with 4 modes and on mode 2 with 2 (*Mode 2 is the core
mode: 64 % of |E|² is in Core, which does not touch the window edge.*); a changed target (2.47)
offering no run and the equal one *No need to run: Run 4 already has these results.* with **Show Run
4**; and **Use this run's inputs** on Run 4 selecting Nearest to n_eff with 2.460 (*Modes to return
highest n_eff → nearest to 2.46*, ending *Modes to return is set and is not part of Undo.* since round
22); no horizontal overflow at 1440 × 900 or 390 × 844.
Since round 22 (pre-registered P1 to P6) a further stage in its own browser context (R22) checks:
Modes to return's two radios and field by role and name, the field enabled, and typing 2.5 checking
*Nearest to n_eff* before the field is left (*Modes to return: nearest to n_eff 2.500 in the closed
window. …*, plan *Closed window · near n_eff 2.5*); no slab warning for the core-only template or a
silica slab across the window; on T18's geometry (Core 500 × 220 nm over a 3000 × 700 nm silicon
Substrate) before any run, *Substrate touches the window edge and its index is as high as Core's: in
a closed window its slab modes come first.* in the plan line's row and in Optical modes, each with
**Set search near 2.46 · 4 modes** and **Use Open boundary**, gone with Nearest to n_eff or Open
boundary and back with Highest or Closed window; the warning's shortcut setting Nearest 2.46 and
Modes to find 4 with *… Press Run study to compute.* and starting no run; T18 closed (Highest)
against T18 open on Compare reading *No matched modes* and *… A · Run 1: its modes are mostly in
Substrate, which touches the window edge; the core mode was not found. Open Run 1 in Results.*, the
link showing Run 1 under Results; two template runs matched with no such line; six runs, **Pin Run
1** to **Pin Run 5** on the drop line each reading *Run N pinned. If you run: drops Run N+1 (…) · pin
it to keep it* and Pin hidden for the last unpinned run; and the next result dropping Run 6 with *…
Run 6 (500 × 220 nm · 2 modes) was dropped; every other earlier run is pinned, so no other run can be
dropped instead* and no swap button; no horizontal overflow at 1440 × 900 or 390 × 844. Since round
23 the R22 stage expects the slab warning's short row (*Substrate touches the window edge: in a closed
window its slab modes come first.*, the full sentence in Optical modes) and the drop words with the
run list's parts (*Run 6 (closed · 500 × 220 nm) was dropped; …*).
Since round 23 (pre-registered P1 to P4 and P6; P5 is the project script's K5 stage) a further stage
in its own browser context (R23) checks, on T18's geometry: the plan line's row reading the whole
short sentence with both buttons inside the box beside Run study and on screen, no ellipsis, no line
clamp and nothing cut, at 1440 × 900 and 390 × 844, and the full sentence in Optical modes (P1); with
the group index on before any run *Closed window · group index on (3 solves)* with **Turn off group
index**, after a closed 4-mode run without it *… · about N s* (3 × its time), the button turning the
option off (*Closed window · last such run m:ss*, the box unchecked, *Group index off: …*), and after
a closed n_g run its own time (P3); five runs of 4 or 2 modes (about 19 MB with every field as text)
giving, since compact fields, no field let go and no Messages sentence (round 27, D1; it was the
let-go line *… Run 1 (…) keeps its values; its fields were not kept
(16.8 MB limit).* under run retention), Messages wrapped with no overflow, no size line and no
*MiB*, the header *… · kept for recovery in this browser* with nothing after it, and the record in
IndexedDB (version 14) within 16.8 MB holding every run's field, as the run list shows; after the fourteen
values-only runs and a sixth real run (Run 20) the record again within the budget with Run 20's
field and equal to the tab (P2); with 20 runs the
drop line, **Pin Run 1** to **Pin Run 3**, the dropped words and the swap button naming a closed n_g
run (*Run 2 (closed · 4 modes · n_g · Core 500 × 220 + Substrate 3000 × 700 nm)*), an open run
(*Run 3 (open (PML 1 µm) · …)*) and a closed-near run (*Run 4 (closed near 2.46 · 4 modes · …)*), each
equal to its run-list label up to the material (P4); and the line under an open run and an n_g run
naming the boundary, the search, Modes to find and n_g with *unchanged:* for the rest (P6); no
horizontal overflow at 1440 × 900 or 390 × 844.
Since round 24 (pre-registered P3 and P4; P1 is the project script's R24 stage, P2 the R23 stage's
message, P5 the loss headers above) a stage in its own browser context (R24) checks, with the
optical template: Run 1 and Run 2 named and two newer runs giving *Run 4 is newer than this pair ·
Compare the two newest: Run 3 and Run 4*, whose button shows Run 3 against Run 4, then Run 1 and
Run 2 picked by hand staying after a fifth run with *Run 5 is newer than this pair · Compare Run 5
with B* (P3); and the plan line before an open run with group index: none (*Open boundary · … ·
group index on (3 solves)*) when the only open runs were opened from a session file (P2's
`optical-v10-open-f8ece10.json`), *… · about N s* (or *min*) after an open run in the tab, the same
words after a newer open run is added from `optical-v10-open-full-083e151.json` (it has no wall
time and is skipped; that file's untitled project reads *Untitled project · changed since
optical-v10-open-f8ece10.json, not saved · …* once changed, P1), and the same *about* words again after a reload, **Restore newest from this browser** and the
group index turned on (P4: since optical session version 16 the record keeps the measured open run's
time; it read none before). T18-G1 (design *Session versions 16 and 17*, S1) then opens
`optical-v16-times.json`, whose Run 5 is open without group index and keeps its time d5, and reads
*Open boundary · 2 modes · 2 searches · group index on (3 solves) · about N min* with N from
`aboutText(3·d5)` (*about 3 min* for the fixture's 61.6 s), and *… · last such run 1:02* with the
option off, both after File › Open and after Restore. No horizontal overflow at 1440 × 900 or 390 × 844.
Since round 31 (K2) a stage in its own browser context (R31 K2) runs the optical template: Run 1
closed with group index (not asked: no run before it); then Open boundary asks *Group index is still
on* (one modal dialog by that name, described by its text, focus on **Run with group index**, the
slab question closed, *… about three times as long (3 solves).* with no timed open run, no overflow
at 1440 × 900 or 390 × 844); Escape and Cancel leave the run list, the box, the plan line and the
next-run line as they were and send nothing; **Turn off group index and run** gives Run 2 (open, no
n_g, the box off); Run 3 closed with the box ticked again is not asked; open again asks with the
plan line's *about N*, and Cancel; unticking the box and Run study gives Run 4 without asking. Run 2
and Run 4 send the same document to `/api/run` and keep the same record but for job, number, completion time,
digest and measured times (`duration`, `timings`).
Earlier stages that run open with group index carried over answer **Run with group index**, which
runs as before, and the report lists each such question (`groupCarryQuestions`), as for the slab
question; the project and session scripts do the same.
Since run retention (design *Keeping more runs*) the optical model keeps 20 runs, so every stage
that reached the six-run limit (U2, X3, R21, R22 P4, R23 P4 and the project script's K4) adds
`tests/simcase/studio_session_fixtures/optical-values-only-14.json` by Add runs from file right
before the run that reaches the limit: fourteen pinned runs without fields, of a design no stage
computes (written by `values_only_sessions.mjs`). Every older run is the stage's own, so the 20-run
drop, Pin and the swap pick the same real runs as before; the stage's later runs are numbered 14
higher than the numbers above (Run 7 is Run 21), and the words read *up to 20 runs*. A further
stage in its own browser context (RT, run retention, pre-registered K10) runs eight template runs and four T18
runs (closed 2 and 4 modes, closed near 2.46, open with n_g): after each result the IndexedDB record
is within 16 MiB and is File › Export's text byte for byte (no question), and its fields are exactly
the runs the list does not mark *values only*. Since compact fields (design *Compact field encoding*)
the twelve fields fit: the conversion sentence appears once, at the result whose fields would not
all fit as text, the files are version 14 from there on, no run is *values only*, and Results shows
*Field at single precision (float32). The values above are the engine's.* (whole at both sizes) and
the run-list note its extra sentence. The same stage measures F7 and F12: the field view of the three
closed T18 runs (every component, mode 1 and the last mode at 1440 × 900, mode 1's magnitude at 390 ×
844), their line profile and an Export field PNG, before and after the conversion, differ by at most
one level per channel on at most 0.1 % of the pixels; and in the page, the encode and decode of a field
of T19's size and the conversion of the tab's own session (read back from the record before the
conversion) are timed, the conversion within 500 ms. M4-e (the wide 8-mode runs of the 1550 nm
template) is the browser home of a field let go in the tab: wide runs are added past the conversion
until a field goes (nine wide runs), with the let-go words, the *values only* marks, a version 14 file
whose run without fields shows its Results block (whole and wrapped at 1440 × 900 and 390 × 844, the
field export waiting with *Recompute Run N's fields first*; since round 25, A1, the block and the run
list's note read *… When a result or a recompute arrives, Studio keeps the selected run's fields first,
then pinned runs', then the newest. Selecting a run does not bring its fields back; Recompute does.*,
the note followed by the compact sentence), the 4.1 line once opened and Compare by
number; then **Recompute Run N's fields** (moved from RT) shows *Recomputing Run N's fields* in the
job panel, matches, attaches the field to the same run at single precision (no run added) and the
field view draws again. The K1 (sizes at 20 runs of the T18 mix)
and K5 (a recomputed field equals the original) measurements are `tools/studio_run_retention.mjs`
(`engine`, then `k1` and `k5`), which solve the T18 and T16 documents with the server's own job.
The optical tree's Results group (pre-registered) is checked by role and name with two runs
(*Results · run 1* at level 1, *Runs · 2 of 20* selected at level 2, *Compare* at level 2, the tab
stop on Runs), by keyboard (Up to the group, End to Compare, Enter opening Compare, Enter on Runs
opening Results on the run shown), and the round-11 marks now expect exactly Runs selected on
Results and Compare on Compare.
A second script (`tools/studio_browser/studio_multiphysics_browser.mjs`) then drives the
multiphysics model: the Heated silicon waveguide template, a coupling removed and added back
through the port pickers, a material problem and its one-click fix, a Run whose coupled n_eff
must equal the engine's run of the same document exactly, the coupling check, the heater-off
column solved with the run and its Δn_eff equal to the difference of the engine's two runs, the
run marked out of date by an edit and current again for the same content (the column staying
valid on a second run), only the optical step out of date when the coupling alone is removed, the template's two modes (TE-like, then a TM-like cell that names its TM share), the warning and Undo of a removed coupling, no horizontal overflow at 1440 × 900 and 390 px wide,
the multiphysics model tree with the keyboard alone and by role and name, and the results page
marked in the tree on Results. Since round 11 it also checks *New model · not saved* for a
fresh template, the From list of a coupling added for the temperature input holding only
the temperature, and *No need to run: Run 1 already has these results*.
A third script (`tools/studio_browser/studio_multiphysics_session_browser.mjs`) checks
multiphysics session files (version 8): one Save session and one Open session in every model,
the template, a 0.12 µm mesh and a two-run session saved, opened and saved again (the second
file byte-identical, every stored array equal to the server's separately fetched reply as
Float64 bits), six runs of a 0.08 µm mesh against the 16.8 MB budget of run retention (since H1,
pre-registered HK10, its expected values re-registered after the result: about 3.7 MB of maps a
run, so four fit; the fifth result lets Run 1's maps go and the sixth Run 2's, each said with
**Recompute Run N's maps**; the count is also derived from the measured map bytes; the file is
written without a question; and Recompute Run 1's maps brings them back and lets Run 3's go; before
H1, the 16 MiB question and the refusal; since compact maps, design *Session versions 16 and 17*,
re-registered by design, HQ decision 2026-11-26-openphysics-studio-hk10-compact: the maps become
compact at the result whose maps would not all fit as text, about 1.3 MB a run, so the stage runs
until the first map is let go and one result more, the result that converts, the runs the first
let-go result and the next one let go and the runs the recompute lets go derived from the file's own
records by the arrival's order rule (no run named in the script: the sizes differ by platform,
coordinator ruling 2026-11-26), each named exactly in Messages with one **Recompute Run N's maps**
each, written by
the script's own encoder of `f32-offset-base64-v1`, and every compact array compared as HQ1, in Node
and in Python; in the same sequence, HQ: no Messages sentence at the conversion, both notes, Run 1's
heat, core temperature and index maps before and after it read at each triangle's centroid pixel,
within one colour level on at most 0.1 % of triangles, 5 % for the core temperature, and the
selected run's canvases bit-identical after Save, Open, Save again and Restore), 20 runs and the 21st run's drop (six
and the seventh before H1), the refusals of damaged and newer files, browser recovery after a reload, three
earlier sessions, the conflict of two tabs, and a restart: two optical runs, the heated session
file opened over them, a reload and the same file opened again. After it, the title keeps
*Opened …* through tab clicks, the recovery lists show each session once, and the box offers the
optical runs (the Optical waveguide card says it keeps them), which come back with the same n_eff. It also checks a
named run in the dock and the footer (*Run 1 · Heater 2e14 · …*) and the heated session's save
message naming the optical runs that are not in its file. Since round 11 the heated model's
newest record is restored after a reload (until round 30 by its card; now by the box's newest
offer, whose line reads *Kept in this browser … · same as …json, saved …*), the restored title reads *same as file …*, and the
Workspace tools say *Restore earlier session from this browser*. Since round 13 it checks Save after a Save As
name downloading under it again with no name dialog, after **Download again** since round 25 (*Downloaded heated-design.json again*, the footer
*heated-design.json · downloaded …* with the “ (1)” title text), and Save after an opened model or
session file keeping that file's name. Since round 14 both scripts check that a restore whose title
reads *same as file X* makes X the current file: Save As suggests X (the workspace script then
reads *X · changed since restored* after an input edit and after a run is renamed), and the session
script checks a run opened from a file reading *Loaded from file, not recomputed. Results match the
file's checksum.* with the provenance caveat as that sentence's title text.
A fourth script (`tools/studio_browser/studio_project_browser.mjs`) checks [project
files](packages/simcase/workspace.md#project-files): at 1440 × 900 and at 390 × 844, by role and
accessible name and with no horizontal overflow at any step, two optical runs (one with Modes to
find 4) and a heated run with its without-heater result, the project named *Heater study* and saved as its suggested `heater-study.json`, Save again
under the remembered name (since round 25, A2: the question *Download heater-study.json again? …*,
Cancel downloading nothing, then **Download again**), then the server restarted and a new browser profile, File › Open, and
both models reading back the same value strings with no run started; save, open and save again
(equal but for the save time and the optical runs' provenance, then byte-identical but for the save
time); damaged and newer files refused with the tab unchanged; and Save As, Save, a cancel and a
failed write through `window.showSaveFilePicker` stubbed at its boundary. With `--old-python <python>`
it also opens the file in an older Studio (by hand; CI does not pass it).
Since round 16 (pre-registered) it then opens the file in a new profile at 1440 × 900: Library ›
Heated silicon waveguide lands on its Results and Library › Optical waveguide on Results with the
run last viewed; Run 1 and Run 2 named *Design A* and *Design B* stay on Compare when a third run
comes (*Run 3 is newer than this pair · Compare the two newest: Run 2 and Run 3* since round 24: the
pair is named, not picked by hand); Save As `design-ab.json` keeps the
name *Heater study* and the pair; after a reload both cards' offers name *same as file
design-ab.json* (the heated model was not shown when it was saved); restoring the optical one gives
the header *Heater study · design-ab.json · saved …* and Save As suggests `design-ab.json`; and the
file opened again shows Design A against Design B. Since round 17 (pre-registered) the optical
model left on Compare comes back on Results with a run pressed, and each model switched to starts at
the top of its page (scrollTop 0 after it was scrolled), and since round 25 (A3, pre-registered) one
more run after the file was opened reads *Run 4 is newer than this pair · Compare the two newest: Run
3 and Run 4* (a named pair from a file is kept because it is named, not picked by hand); and in a new profile a project saved by
download with the optical model alone, then given the heated model, makes **Save** open the Save
As dialog prefilled with `u8-optical.json` and *This project now holds Optical waveguide and Heated
silicon waveguide; u8-optical.json holds Optical waveguide. Save under this name or another.*;
Cancel downloads nothing; saved with both models, the next Save downloads (after **Download again** since round 25).
Since round 18 (pre-registered) the same profile checks the Save As line *The file will hold Optical
waveguide (no runs).* and, when Save asks, *… and Heated silicon waveguide (no runs).*; the heated
model's status bar *Heated silicon waveguide · in project u8-optical.json · not saved since it joined
· …* after it joined and *… · downloaded …* once saved with both, beside the header's words; and
both cards reading *Return to Optical waveguide* and *Return to Heated silicon waveguide* (round 20 words). In the round-16 reload stage the box offers both models of design-ab.json as one button, with
*same as design-ab.json, saved …* under it (until round 30 both cards' offers named the other model,
*· also in this project: … (restored separately)*).
Since round 19 (pre-registered) a further profile opens `heater-study.json`, runs the optical model
again and restores it after a reload: the header reads *Heater study · recovered from this browser
· not saved to a file · …* (since session version 12 the record keeps the project's name; round 19
read *Untitled project · recovered from a copy of heater-study.json · …*, which a record without a
name still gives) beside *Recovered from this browser (opened from heater-study.json; changed
since)*; saved as `r19-saved.json`, run again and restored, it reads *Heater study · r19-saved.json
· changed since saved …* (the restored name is the user's, so the save keeps it; round 19 read
*r19-saved · …*). The session script then clicks the heater-off
label with mouse events (on its text, then on *(about 1 s more)*), unticking and ticking the box, and
makes six heated runs. Since round 21 (pre-registered) the heated line beside Run study is hidden while
the model equals the runs' and reads *If you run: drops Run 1 (run at …) · pin it to keep it* after an
edit; Run study starts at once and, with the job's replies held, reads *When this run finishes, Run 1
(run at …) is dropped* with **Pin Run 1** (no overflow at either size); Pin moves it to Run 2; Run 7
drops Run 2 and Messages offers **Keep Run 2, drop Run 3 (run at …) instead**, which leaves Run 7, 6,
5, 4, 2 and 1. Since round 22 (pre-registered P4) an edit then shows *If you run: drops Run 2 (run at
…)*; **Pin Run 2**, 4, 5 and 6 each read *Run N pinned. If you run: drops Run M (run at …) · pin it to
keep it* in Messages, Pin is hidden for Run 7, and Run 8 drops Run 7 with *… was dropped; every other
earlier run is pinned, so no other run can be dropped instead* and no swap button, leaving Run 8, 6,
5, 4, 2 and 1. Since run retention of the heated model (H1, pre-registered HK10 c) these stages make
20 heated runs: the same words with the run numbers 14 higher (Run 21 drops Run 2, the swap leaves
Runs 21 to 4, 2 and 1; the pins run from Run 2 and 4 to 20, and Run 22 drops Run 21).
Since round 20 (pre-registered) the project script opens `heater-study.json` in a new profile,
shows both models, saves `r20-both.json` a minute after the heated record was written, and reloads:
the box leads with *Restore newest from this browser: Optical waveguide (2 runs) and Heated silicon
waveguide (1 run)*, with *Kept in this browser … · same as r20-both.json, saved …* under it (until round 30 the label held the file and the time, and the heated card named
the same time); one click restores both, with *Restored Optical
waveguide (2 runs) and Heated silicon waveguide (1 run) from this browser, not recomputed. …*, the
header *Heater study · r20-both.json · saved …* and the optical model's Results, and the Library
then offers no restore and reads *Return to Optical waveguide (2 runs)* and *Return to Heated silicon
waveguide (1 run)*; no horizontal overflow at 1440 × 900 or 390 × 844. The server's model check
answers that restore after 2 s (DevTools Fetch interception, as on a slower machine), and an edit
after it (Modes to find 3) is written, *Browser recovery updated …*, with no *changed in another
tab* in the header or footer, and comes back after a reload. Since round 21 (pre-registered)
the box lists no heated entry beside that offer (since rounds 26–30 neither as a second button nor
as an earlier copy), and after the restore and that edit the run of Modes to find 4 reads *· closed ·
4 modes ·* in the run list and in the Compare pickers, whose tags fit the picker at 1440 and 390 px.
Since [session version 12](packages/simcase/workspace.md#optical-session-files-version-12)
(stable run numbers, pre-registered K4 and K5) a further profile opens `heater-study.json`, renames
the project *both-models*, runs the optical model four more times, adds the fourteen values-only
runs and runs once more (21 runs, so Run 1 is dropped)
and saves `both-models.json`; the browser is closed and started again on the same profile, and
after Open project the run list, the drop line and **Pin Run 2**, *No need to run: Run 5* and the
Compare picker read the same numbers as before, no numbering sentence is said, and the next run is
Run 22. The browser is closed again and **Restore newest from this browser** restores both models:
the same optical and heated numbers, *Restored Optical waveguide (20 runs) and Heated silicon
waveguide (1 run) from this browser, not recomputed. Optical waveguide: current inputs are Run 5's.*
(round 33, M1: the sentence naming the current inputs; the inputs are Run 5's, 560 nm; round 34, M2:
the two-model line names the optical model first) and the header *both-models · recovered from
this browser · changed since both-models.json, not saved · kept for recovery in this browser*
(round 23, E5; *… · not saved to a file · …* before, read once recovery has kept the restored
session). After the next change it reads *both-models · changed since both-models.json, not saved ·
kept for recovery in this browser* (round 24, B2; *both-models · not saved to a file · …* before).
Then (R24, pre-registered P1) finer runs fill the field budget until a result's fields would not all
fit as text (the selected run's field then compact, with no Messages sentence: round 27, D1; since
compact fields, where run retention let other runs' fields go), Results shows *Field at single precision (float32). The
values above are the engine's.*, only the fourteen values-only imports are *values only*, and the
header reads *both-models · changed since both-models.json, not saved · kept for
recovery in this browser* (it read *… without the fields of Run N* before run retention). The opened project, changed before its next run, reads *both-models ·
both-models.json · changed since opened · kept for recovery in this browser*. There is no
horizontal overflow at 1440 × 900 or 390 × 844. The round-19 restore of the file opened now names the
project (*Heater study · recovered from this browser · changed since heater-study.json, not saved ·
…* since round 23), the workspace script's 20-run session after a drop is version 13 (version 12 before
run retention), and its round-19 restore keeps the run numbers and says nothing about numbering. The format's fixtures are
`tests/simcase/studio_session_fixtures/optical-v12-numbers.json` (written by this Studio with
`numbered_sessions.mjs write`) and `refusals-v12-fc654fe.json` (what main fc654fe reads, written
with `numbered_sessions.mjs read` from that commit's static folder in a temporary worktree).
The session script's opened
run's status bar reads *… · has the results of the current model* and its card *Return to Heated
silicon waveguide (2 runs)*.
Since P3 the workspace and session scripts save sessions through **File › Export › Model with runs
(session file)…**, as **File › Save** writes the project file.
Since the Library recovery change after rounds 26–30, the workspace, session and project scripts
read the Library through `tools/studio_browser/library_restore_checks.mjs`. A restore button counts
only when `checkVisibility()` is true, because the content of a closed `<details>` still has a box
in Chromium; the Workspace tools footer is left out. In every state the scripts check that there is
no card restore button (`#resume-optical`, `#resume-heated-waveguide` and their *Start new*), one
**Open file…**, no *(restored separately)*, and card lines exactly for the models with a kept
record that is not in the tab. The states are:

- no records: 0 buttons;
- one record: 1 button with its detail line;
- both models with records the same as the project file: 1 button, *same as …, saved …*;
- the browser copy changed since the file: 1 button, *newer than …*, with the earlier copies
  closed;
- the tab holds runs: 0 buttons.

At 1280 × 800 and 390 × 844 the bottoms of `#resume-newest` and `#resume-newest-detail` must be at
or above both the visible bottom of the Library pane (`#canvas`) and the viewport's bottom. The
accessible description of `#resume-newest` (from `Accessibility.getPartialAXTree`) must equal its
detail line. **Not now** must close the box to its heading, which stays in the first screen, with
no restore button visible; opening the heading must show the same buttons again.

**Resource observations.** After a green Linux run, the steady and transient
Studio servers, and Studio with heat region documents, are measured once with
fixed workloads. These are observations, not performance gates: the region
observation fails only when a workload's outcome code differs from the fixed one
or a stage fails. The observers are in `tools/studio_resources/`; the
[transient resource observer guide](transient_resource_probe.md) describes the
transient ones and the [region resource observation](region_resource_probe.md)
the region one.
Timing and profiling commands for the solvers are in the
[vector](benchmark_vector.md), [cavity](benchmark_cavity.md),
[heat](benchmark_thermal.md), [elasticity](benchmark_elasticity.md),
[electric](benchmark_electric.md) and [derivative](benchmark_derivatives.md)
benchmark guides.

**Units-batch equivalence (manual dispatch only).** The `units-batch-equivalence`
job runs `tests/simcase/test_units_batch_equivalence.py` with
`OPENPHYSICS_BATCH_BASELINE` set to the merge base with `main` and
`OPENPHYSICS_BATCH_PHASE=3`, on Ubuntu 24.04, macOS 15 and Windows 2022, one
platform at a time. It records every `examples/simcase` document and frozen
fixture, the same documents, on the baseline and on the dispatched commit and
requires the same saved bytes and the same solver and mesher inputs, compared by
parameter name under the rule entries of the
[units-batch harness](../tools/units_batch/README.md#phase-3-the-galerkin-step)
(check P3-1 of the galerkin step). Phase 2 of the harness, the units batch's own
check, needs that batch's baseline and runs locally. Only a manual dispatch runs
the job (`gh workflow run validate.yml --ref <branch>`); pushes and pull requests
skip it. It is not part of `tests`, so each platform's result is read on its own,
from the run of the commit it is claimed for.

**Browser-runtime smoke check** (`pyodide-smoke`, `tools/pyodide_smoke/`). The packages also run in
the browser, under Pyodide (CPython compiled to wasm32), where NumPy's index type `intp` is 32-bit.
Every other job runs where `intp` is `int64`, so none of them can see a call that refuses a 64-bit
array there: meshine's `refine` passed `int64` repeat counts to `np.repeat` and stopped in the
browser with "Cannot cast array data from dtype('int64') to dtype('int32') according to the rule
'safe'" while every check here passed, and the first run of this check found the same call twice in
galerkin's mesh validation (`galerkin.core.triangles`). The job runs one case,
`tools/pyodide_smoke/smoke_case.py`, under Pyodide in Node and under the job's Python, and compares
the two outputs:

- `meshine.generate` on a strip over a ground plane (a thin conductor on a substrate; refinement
  splits segments in 10 rounds, 118 splits, to 539 nodes and 982 triangles) and `meshine.extrude` of
  that footprint through two layers with one and two sub-layers (8838 tetrahedra, checked by
  `meshine.check`);
- `galerkin.capacitance_matrix` and `solve_electrostatics` on that mesh, and
  `galerkin.kernels.assemble_stiffness` with SciPy's `connected_components` and `spsolve` on its
  free block;
- `galerkin.core.triangles.edge_table`, the edge table of the mesh check, on three triangles whose
  node numbers are near 50,000. Its key `low*nodes+high` passes 2^31 above 46,340 nodes, which a
  mesh of the case's own size never reaches; a 32-bit key wraps there without a warning. With the
  64-bit key put back to the triangles' own type in the working tree, the Pyodide run returns edges
  such as (-35903, 32702) and the check fails;
- the Pyodide run must report a 32-bit `intp`, and the case must split at least one segment.

Counts, the SHA-256 of the triangle, region and tetrahedron arrays and the number of matrix entries
must be equal; areas, volumes, coordinate sums, the capacitance, the stored energy and the strip
charge must agree to a relative 1e-11. The two sides do not run the same NumPy and SciPy builds, so
bit equality is not required of the solved values. The bound follows the solve: the free block of
the stiffness has condition number 916, so rounding can move the solution by about 916 x 2.2e-16 =
2e-13 relative, and 1e-11 is fifty times that. Measured on 2026-11-30 (Pyodide 314.0.8 with Python
3.14.2, NumPy 2.4.6 and SciPy 1.18.0 against Python 3.12 with NumPy 2.5.4 and SciPy 1.18.1), the
node coordinates were bit-identical and the largest difference was 9.5e-16 (the energy). With the
`refine` or the `extrude` repeat counts put back to `int64` in the working tree, the check fails
with the cast error above at that `np.repeat` call.

The runtime is the npm package `pyodide`, pinned with its integrity hash in
`tools/pyodide_smoke/package-lock.json` (314.0.8, MPL-2.0; a CI tool, never part of a
distribution, see [third-party software](third-party.md#external-programs)). `run.mjs` fetches
Pyodide's NumPy and SciPy builds from `cdn.jsdelivr.net` (the files and SHA-256 values that the
package's own `pyodide-lock.json` names) and the pure-Python `array-api-compat` wheel pinned in
`tools/pyodide_smoke/pins.json` from `files.pythonhosted.org`, checks each SHA-256 before use and
keeps the files in `tools/pyodide_smoke/.cache/` (17 MB), so a later run needs no network. In CI the
job also reaches `registry.npmjs.org` (`npm ci`) and PyPI (`pip`), and caches the npm download and
that folder, keyed by the lock file and `pins.json`. meshine and galerkin are copied from the
checkout's `src/` trees into the runtime's in-memory file system. No wheel is built: both are pure
Python and their wheels hold the same files, and the wheels themselves are checked by the
distribution and installed-test jobs. To run it locally, with Node 22 or newer and a Python that has
numpy, scipy and array-api-compat:

```bash
cd tools/pyodide_smoke
npm ci
node run.mjs                 # --python <exe> names the native Python (default: python, or $PYTHON)
```

In a cloud container on 2026-11-30 (4 cores) the run took 8.2 to 8.5 s with the files cached (4.6 s
to start the runtime and load NumPy and SciPy, 3.1 s for the case under Pyodide, 0.6 s natively) and
9.0 s with an empty cache (0.8 s to fetch); `npm ci` took 0.4 to 0.6 s and the `pip` step 2.8 s. It
has not yet run on a hosted runner. `tools/tests/test_pyodide_smoke.py` runs the case natively in the
source suite and checks the pins and the job definition. This is a smoke check of one path per
package, not a validation of the browser runtime: simcase, the 3D solvers and the eigenvalue
solvers do not run in it. A 32-bit default integer also overflows silently in index arithmetic
(an `int32` array times a size wraps with no warning), and only on meshes far larger than this
case: such an expression needs its own small probe here, as the edge table has. To move to another Pyodide release,
change the version in `package.json`, run `npm install` there, and read the new NumPy and SciPy
versions from the run's first lines.

**Queueing.** Main runs share one concurrency group. A newer push never cancels the run in
progress, and it replaces the one still waiting (`queue: single`), so full validation runs back
to back on the newest commit and does not fall behind when `main` moves often. A commit whose
run was replaced shows a cancelled run: the next complete run covers it. When that one fails,
the cause is among the commits since the last complete run. To validate one commit in full, for
a release above all, dispatch the workflow on its tag or branch
(`gh workflow run validate.yml --ref <tag>`), which has its own group. On other refs a new push
cancels the older run.

### Latest dependencies canary

The `Latest dependencies` workflow (`.github/workflows/latest-deps.yml`) runs
once a day (21:47 UTC) and on manual dispatch. It is **not** part of the
required `tests` check and never gates a PR or `main`. It installs the eight
packages editable with the extras the pinned environment provides
(`galerkin[test,figures,jax,torch,amg,crosscheck]`, `galerkin-refsol[test]`,
`meshine[test,plot]`, `meshloom[test]`, `gmshio[test,gmsh,plot]`,
`physmat[test,rii,plot]`, `simcase[test,studio,export,mcp]`, `sipi[test]`) without
the pinned requirements and without `--no-deps`, so pip resolves the newest
versions the `pyproject.toml` bounds allow. The PyTorch CPU index is an extra
index without a version pin, and the step checks that the installed torch is the
`+cpu` build; meshloom builds with the newest maturin its pyproject allows while
its Rust crates stay at `Cargo.lock` (`--locked`). It then runs
`python -m pip check`, the license check (a new transitive distribution without
a reviewed inventory entry fails it, which is part of the point), the same
preflight groups as the Linux job, the non-slow suite with the pinned RII
database and required reference-tool comparisons, and the `blas-kernels` file
list under both forced OpenBLAS kernels. It runs in eight parts at once: each part
installs the same way and runs its share of the non-slow files, assigned by
`tools/shards/openphysics_shard.py` as for the source tests (`-m "not slow"
--shard k/8`), and part 1 also runs the license check, the preflight groups and
the forced-kernel files. One job ran everything until the boundary-panel tests
(2026-11-26) more than tripled the non-slow suite; the scheduled runs of
2026-11-27 to 2026-11-29 then stopped at the 90-minute limit with 10 to 19 % of
it done. Each part stops at 90 minutes, like the Validate test parts: at 60
minutes, part 7 of the first run with `galerkin[amg]` installed (2026-12-18, on
an AMD EPYC 7763) stopped with 80 % of its tests done. Once the install has succeeded, each
check runs even if an earlier one failed, so one failure does not hide the
others. `pip freeze` goes to the step summary and, with the JUnit files (and in
part 1 the license report), to the `latest-deps-results-<k>-of-8` artifacts. Left out: the Node
Studio checks (Node is pinned by the workflow and not resolved by pip, so it
cannot drift here), the distribution builds, meshloom's Cargo tests and notices,
and the slow studies.

A failed scheduled or manual run opens the issue **Latest dependencies canary
failed**, or comments on it when it is already open, with the run URL and the
resolved versions of the key packages next to their pins; a passing run closes
it. A cancelled run, including one in which a part stopped at its 90-minute
limit, is not reported; it shows only in the Actions list. The canary is a heads-up, not a verdict on the commit: the pins in
`tools/requirements-py312-linux*.txt` are still updated deliberately, in a
reviewed change that reruns the source and distribution checks.

### Platform tests (report only)

The `Platform tests (report only)` workflow (`.github/workflows/platform-tests.yml`)
runs the non-slow source suite (`-m "not slow"`) on `macos-15` and
`windows-2022` once a week (Saturday 18:23 UTC) and on manual dispatch. It is
**not** part of the required `tests` check: pushes and pull requests do not
trigger it, it never gates a PR or `main`, and its own concurrency group
(`platform-tests`, no cancellation) neither cancels nor waits for the main
validation. It installs the same pins as the Linux source jobs
(`tools/requirements-py312-linux.txt`, the backend pins, torch as the CPU build:
from the PyTorch CPU index on Windows, from PyPI on macOS) with Python 3.12.10,
the version `platform-install.yml` uses there, builds meshloom's kernel with the
pinned Rust toolchain, fetches the pinned RII database and requires the
reference-tool comparisons. Each platform runs eight parts at once, assigned by
`tools/shards/openphysics_shard.py` as for the canary (`--shard k/8`), each
stopped at 150 minutes (finished parts took up to 74 minutes of tests on Windows); the JUnit file of each part goes to the
`platform-tests-<os>-<k>-of-8` artifact and `pip freeze` to the step summary. It
opens no issue. A failure is a report to read, not a verdict on the commit.
After the parts, the job `summary` (`tools/platform_known_failures.py`) writes to its step summary, per platform,
"new failures n / already recorded m" with the names, against the tests recorded in
[macOS and Windows test results](validation/platform-tests.md), the recorded tests that passed, and the parts with
no JUnit file, whose tests are not counted. It only sorts: a recorded failure still fails its part, and the job fails
when a failure is new or a part has no result.
A manual dispatch may give `tests`, pytest arguments split at spaces (node ids, `-k`, `-s`): each platform then runs
one job with those tests only (non-slow), without the shard and the two steps below, and its JUnit file is
`platform-tests-dispatched.xml`. This checks a fix of a platform failure without the whole suite.

Part 1 of each platform adds two report-only steps (a failure marks the step, not the job). The
first runs the simcase MCP server's tests (`tests/simcase/test_mcp_server.py`) on their own, with
their JUnit file in `mcp-server.xml`; the pins hold the MCP SDK, and on Windows `pywin32` and
`pywin32-ctypes` (pinned with `sys_platform == "win32"`, so Linux and macOS install exactly what they
did before). The second runs `tools/check_licenses.py` on this environment, the only audit of
`pywin32` and `pywin32-ctypes`, and `tools/license_report_summary.py` writes its errors to the step
summary in two groups: the native files of torch, jaxlib, ml-dtypes and pandas, which have not been
reviewed for macOS and Windows, appear as "known, not reviewed off Linux (pending decision)"; any
other error is new.

Until a run of it has been read, the full suite on macOS and Windows stays
**unverified**: what is verified there is the installed acceptance of
`platform-install.yml` only. The slow studies, the preflight groups, the
distribution builds and the Studio Node checks do not run in this workflow.

The `meshloom wheels` workflow (`.github/workflows/meshloom-wheels.yml`) grades V30 of the
[3D plan](packages/meshine/validation3d.md). It runs only on manual dispatch. It builds the release files with
`release.yml`'s `build` job, copied unchanged except that it does not wait for the gate job, and its own `kernel` and
`assemble` jobs: they build meshloom's wheel from its sdist on each platform (manylinux 2.17 x86_64 and aarch64, macOS
11 x86_64 and arm64, Windows x64), and `check_distributions.py --assemble` replaces the local wheel by them and rewrites
`SHA256SUMS`. `release.yml` runs the same `kernel` job and these `assemble` steps (with the CAD worker's wheels and
the release selection added). `tools/tests/test_meshloom_wheels_workflow.py` fails if `build` or `kernel` drifts
from `release.yml` and if the workflow gains a way to publish. Then `tools/check_meshloom_wheels.py` checks the meshloom files on the platforms they are built for:
- each of the five platform wheels on a runner of its platform (`ubuntu-24.04`, `ubuntu-24.04-arm`,
  `macos-15-intel`, `macos-15`, `windows-2022`), with Python 3.12 and 3.15;
- meshloom built from its sdist on Linux, macOS and Windows.

Each install goes into a fresh venv outside the checkout with `--only-binary=:all:` (the sdist job builds meshloom
itself). The meshloom file must match `SHA256SUMS`. meshloom and meshine must import from the venv, with the kernel
built as the package's version. `tests/meshloom` and `tests/meshine` (`-m "not slow"`) must pass with no skip under
`tests/meshloom`. A second install with the kernel file removed must keep `meshine`'s 2D mesher and extruder working,
and `generate3d` must raise `KernelUnavailable`. It uploads, tags and releases nothing, and it is not a required check.
It installs on 3.12, the oldest supported version, and 3.15, the newest CPython the dependencies publish wheels for; it
does not install on 3.13 and 3.14.

The `CAD worker wheels` workflow (`.github/workflows/cad-worker-wheels.yml`) checks the CAD worker's
platform wheels. It runs only on manual dispatch, publishes nothing and is not a required check.
- `build` runs `tools/studio_cad/build_wheel.py` from SolidCraft at the pinned revision, one
  `openphysics-cad-worker` wheel per platform. The Linux wheels (`manylinux_2_17` x86_64 and aarch64) build
  inside the manylinux2014 image with `docker run`, so the actions themselves run on the host. The others are
  `macosx_11_0` arm64 and x86_64 and `win_amd64`.
- `sums` checks every wheel with `check_distributions.check_cad_worker_wheel` and writes `SHA256SUMS`. The
  check requires exactly the package, the executable, the notices and the SBOM, byte-identical to the
  checkout, one release platform tag, and no glibc newer than the tag; the SBOM must list exactly the notices'
  components under the same licenses (`check_cad_worker_sbom`).
- `install` runs `tools/check_cad_worker_wheels.py` on a runner of each platform with Python 3.12 and 3.15.
  It installs the platform's wheel from the built files only into a fresh venv outside the checkout, and the
  other packages from this commit's sources (meshloom's kernel is compiled, so the job installs meshloom's
  Rust toolchain first and writes how long that took to the step summary). With `OPENPHYSICS_CAD_WORKER`
  unset and no other worker on PATH, simcase must find the wheel's executable, and the CAD worker wheel and
  Studio CAD tests (`TEST_FILES`) must pass from a copy of the tracked tests with no skip.
- `distributions`, `kernel` and `assemble` are the jobs of the `meshloom wheels` workflow, copied unchanged
  (a tool test keeps them equal): the eight release distributions from this commit, meshloom's platform
  wheels, and the release set with those wheels in place of the local one.
- `full-install` runs `tools/check_cad_wheel_install.py` on a runner of each platform with Python 3.12 and
  3.15. It is the path of a user who builds nothing: a fresh venv outside the checkout gets every
  OpenPhysics distribution from the wheels of this one run only (`pip install --only-binary=:all:` by file
  URL), and the third-party dependencies from PyPI; `pip check` must pass and each distribution must report
  the built file's version and URL. With `OPENPHYSICS_CAD_WORKER` unset and no other worker on PATH,
  `tools/wheel_consumers/cad_studio_run.py` starts the installed `openphysics` command and goes through
  Studio's HTTP routes with `tests/simcase/data/cad_step/box_mm.step` (20 × 10 × 5 mm): the worker found
  from the wheel, the STEP listing and replay (1000 mm³, six faces), a mesh at h 2 mm (volume 1000 mm³), a
  conduction solve (k 10 W/(m·K), 300 K and 320 K on the 5 mm apart faces: 8 W through each, relative
  1e-8, with the stored energy-balance check), and a structural run (a 10 kN axial force on the 10 × 5 mm
  face with three symmetry planes, compared with the uniform-bar field at the corpus tolerances: mean
  end displacement 0.02 mm, von Mises 200 MPa, reaction −10 kN, load work 0.2 J). It then takes
  `truck_quarter_tube.step`, whose walls another kernel wrote as surfaces of revolution, through the listing,
  replay and a mesh at h 0.5 mm to a 100 MPa bore pressure run, checked against Lamé with the bounds of its
  repository test (bore mean within 0.301 % of 0.0145 mm, every node within 0.623 %). All sixteen steps must
  pass; a skipped or missing step fails. The report and Studio's log are uploaded as artifacts.

`tools/check_licenses.py` treats the installed wheel as the one first-party distribution with an executable,
`tools/check_release_version.py` keeps its version in lockstep, and `check_distributions.py --assemble` and
`tools/audit_distribution_artifacts.py` accept its wheels beside the others (all five platforms when any is
present); `release.yml` builds it with this workflow's `build` job (as its `worker` job) and runs the same
full install, through `openphysics[cad]`. The full-install path takes this workflow's artifacts; after a release, `verify`
runs it from PyPI. On Python 3.15 the install has no PyAMG, which `simcase[studio]` leaves out
there ([third-party](third-party.md)), so the same steps also check that install. Run 52547971433 of the
workflow, on commit b4aefb94eb, passed every job: `full-install` with all sixteen steps (the curved tube
included, from wheels that carry the worker SBOM) on Linux x86_64 and aarch64, macOS arm64 and x86_64 and
Windows x86_64, each with Python 3.12.10 and 3.15, and `install` on the same ten. The check opens only the
box and the quarter tube (about 46,000 tetrahedra): no large part or assembly has been solved from a wheel
install yet.

#### Tests pinned by a Linux hash

Some tests pin a mesh or a drawing by the SHA-256 of its arrays as Linux makes them. On Linux
(`sys.platform == "linux"`) every such pin stays as registered. On macOS and Windows the same builder may
give another mesh (Gmsh) or the same mesh with other last bits (libm, NumPy SIMD loops), so there those
tests replace only the pin, by a comparison fixed before any platform result; every value gate after it
keeps its threshold, and nothing is skipped (`tests/_support/platform_values.py`):

- **Stored mesh.** A same-discretization comparison, or a solver-against-solver gate judged on one mesh,
  needs the registered mesh itself. The registered Gmsh meshes are stored in
  `tests/galerkin/platform_values/*.npz`, written by `generate_platform_meshes.py` there on Linux only after
  each reproduced the SHA-256 its test pins. On macOS and Windows the tests assert that the stored file
  hashes to the same pin and solve on it: they exercise the solver on the Linux mesh there, **not** that
  platform's Gmsh path. The platform's own mesh is still built and its node and tetrahedron counts are
  recorded in the JUnit properties, not asserted. On Linux the tests also assert that the generated mesh
  equals the stored file. Tests: the scikit-fem cross-checks of the nonlinear toroid core and the magnet
  sphere, `test_eddy_current3d_hx_judged::test_wire_three_skin_depths`,
  `test_magnetostatics3d_hx_floor::test_h2_solenoid_without_walls_s1` and
  `test_eddy_current3d_stranded::test_registered_meshes` (its written heights stay asserted on the
  platform's own meshes).

- **Fingerprint.** Where the builder is deterministic and only floating point can differ (libm circles,
  NumPy SIMD loops, the canonical meshine order), the test checks that the platform object is the
  registered one to rounding and then runs its unchanged gates on it. The stored fingerprint holds every
  integer array and name exactly (SHA-256) and each float array as four weighted sums, each the correctly
  rounded exact sum (two-product splitting and `math.fsum`, so summation order and fused multiply-add
  cannot differ by platform); they must agree within sum(|w|)·δ + ulp, δ = 1e-12 of the object's scale
  (its diagonal for coordinates). Rounding differences are estimated at about 1e-14 of the diagonal; a
  different mesh moves nodes by about the element size. Files: `tests/galerkin/platform_values/*.json`
  (written by `generate_platform_fingerprints.py` there) and `tests/simcase/geometry3d_display_fingerprints.json`
  (written by `tests/simcase/platform_values/generate_display_fingerprints.py`), each only after its object
  reproduced the recorded hash on Linux. Tests: the scikit-fem fracture and curved P2 cross-checks,
  `test_eddy_current_p2::test_holdout_h1`, and the display tests D6 and N2(i).

- **Two pins that need no new file.** The axisymmetric Stokes A4 cross-check compares its mesh's
  (r, z) keys with the ones already in its record, within 1e-12, one step of the record's own rounding grid.
  `test_mesh_controls_empty_select::test_a_select_that_names_something_is_graded_as_before` claims that a
  select grades its own target; there it asserts that the node count over the count with no control (both
  meshed on that platform) lies nearer, in log, to its Linux ratio than to the outcomes the test excludes
  (the control ignored, or the other target graded), since a Delaunay refinement's exact node count is not
  a cross-platform property.

### Newer Python versions (report only)

The `Newer Python versions (report only)` workflow
(`.github/workflows/python-versions.yml`) runs the non-slow source suite
(`-m "not slow"`) on Ubuntu 24.04 with CPython 3.13.18 and 3.14.6 once a week
(Wednesday 19:41 UTC) and on manual dispatch. It is **not** part of the required
`tests` check: pushes and pull requests do not trigger it, it never gates a PR or
`main`, and its own concurrency group (`python-versions`, no cancellation) neither
cancels nor waits for the main validation. It installs the same pins as the Linux
source parts (`tools/requirements-py312-linux.txt`, torch 2.14.1+cpu, the backend
pins and the eight editable packages; every pin has wheels for both versions),
builds meshloom's kernel with the pinned Rust toolchain, fetches the pinned RII
database and requires the reference-tool comparisons. The CAD worker is not
built, so the tests that need it skip. Each version runs eight parts at once,
assigned by `tools/shards/openphysics_shard.py` as for the canary (`--shard k/8`),
each stopped at 90 minutes; the JUnit file of each part goes to the
`python-versions-<python>-<k>-of-8` artifact and `pip freeze` to the step summary.
A failed run opens the issue **Newer Python versions failed**, or comments on it
when it is already open; a passing run closes it; a cancelled run is not
reported. The slow studies are left out to halve the cost.

The whole suite, slow studies included, was run by hand from 2026-12-19 to
2026-12-21 at commit `00e6ab9b6` on Linux x86_64 (4 CPUs, 15 GB of memory), with
the pins and environment of the required Linux parts, as the 18 CI parts one at a
time: on CPython 3.13.18 (a build already on the machine) and 3.14.6 (a
python-build-standalone build installed with uv), with 3.12.13 (the same source)
as the control. No test failed for a reason tied to the Python version, and no
product code changed. Of 27,741 tests, 26,932 passed on 3.13 and 26,934 on 3.14,
and 801 skipped on both: 798 need the CAD worker, and 3 units-batch comparisons need
a baseline commit and skip on 3.12 too. The rest did not complete on that machine:
a part's process grew to about 14 GB and was killed (exit -9). Three tests on 3.13
and one on 3.14 failed that way, and five more were left out of the reruns of the
parts that were killed. Each of them then ran alone on all three versions (peak
resident memory from GNU time, in GB = 10^6 kB):

| Test | Alone on 3.12 / 3.13 / 3.14 | Peak memory (GB) |
|---|---|---|
| `galerkin/test_stokes3d_minres.py::test_large_agreement` | passes on all three | 9.00 / 9.00 / 9.01 |
| `galerkin/test_stokes3d_minres_exact.py::test_exact_scalar_factor` | passes on all three | 3.36 / 3.36 / 3.37 |
| `galerkin/test_elasticity3d_refsol_mixed.py::test_mixed_slow[2-B1]` | passes on all three | 6.61 / 6.61 / 6.61 |
| `simcase/test_open_boundary_mode_identity.py::test_v9_film_te_fraction_converges_to_one` | passes on all three | 12.57 / 12.55 / 12.57 |
| `simcase/test_open_boundary_group_index.py::test_v11_group_index_of_the_leaky_film` | passes on all three | 12.89 / 13.01 / 12.87 |
| `simcase/test_open_boundary_slab.py::test_v1_v2_leaky_slab_converges_to_the_analytic_pole[TE-2.85]` | passes on all three | 12.53 / 12.54 / 12.56 |
| `simcase/test_open_boundary_slab.py::test_v1_v2_leaky_slab_converges_to_the_analytic_pole[TM-2.06]` | passes on all three | 12.59 / 12.56 / 12.60 |
| `simcase/test_flow3d.py::test_f3_stokes_duct_converges_at_h_eighth_mm` | killed on all three, 3.12 included | 13.94 when killed |

So the full suite on 3.13 and 3.14 is not recorded as passing: one slow study did
not complete on a 15 GB machine on any version. No product code raised a
DeprecationWarning on either version. The classifiers stayed at 3.12 until the full
suite passed on both ([below](#full-suite-on-newer-pythons-manual)). The first releases with cp313 / cp314 wheels on Linux, macOS
and Windows are numpy 2.1.0 / 2.3.2, scipy 1.14.1 / 1.16.1, shapely 2.0.6 / 2.1.2,
matplotlib 3.9.2 / 3.10.5, pyamg 5.2.1 / 5.4.0 and PyYAML 6.0.2 / 6.0.3; every pin
in the Linux set has both, torch 2.14.1+cpu from the PyTorch CPU index included,
and meshloom's kernel is one abi3 wheel for 3.12 and later.

### Full suite on newer Pythons (manual)

The `Full suite on newer Pythons (manual)` workflow
(`.github/workflows/python-full-suite.yml`) runs the whole source suite, slow
studies included, on CPython 3.13.18 and 3.14.6 the way the required job runs it
on 3.12. It uses eighteen parts (`--shard k/18`), one part per standard
`ubuntu-24.04` runner, with the same pins, the pinned RII database and the
reference-tool comparisons required. The required 3.12 job runs the same parts
on the same runner type, so each part's memory need fits there; the container
above did not have that memory.

It runs on manual dispatch only: no schedule, no push or pull-request trigger,
and its own concurrency group (`python-full-suite`, no cancellation). It is not
part of the required `tests` check. The `control` input (default on) also runs
Python 3.12.14, the required job's version, so that a failure on 3.13 or 3.14
can be told apart from one the runner or the commit causes on 3.12 too. The CAD
worker is not built, so the tests that need it skip; no test is selected or left
out by name. Each part stops at 120 minutes.

Per part, the `python-full-<python>-<k>-of-18` artifact holds:
- the JUnit file;
- the full log, unbuffered, so a killed part's log ends at the running test;
- the machine facts (`lscpu`, `nproc --all`, `/proc/meminfo`, `uname -a` and
  `tools/report_numeric_runtime.py`);
- `pip freeze`.

The step summary shows the CPU, the memory and the pytest tally.

Recorded runs, both at the full selection (slow studies included), with the 3.12 control:

| Run | Commit | 3.12.14 | 3.13.18 | 3.14.6 | Verdict |
|---|---|---|---|---|---|
| 50966776324 | `6d1eb8ba3` | 28,575 passed, 0 failed, 814 skipped | 28,571 passed, 4 failed, 814 skipped | 28,571 passed, 4 failed, 814 skipped | **registered, not met** on 3.13 and 3.14 |
| 51015263265 (2026-12-22) | `3884e2ac4` | 29,004 passed, 0 failed, 814 skipped | 29,004 passed, 0 failed, 814 skipped | 29,004 passed, 0 failed, 814 skipped | met on both |

In the first run the four failures on each newer version were meshio's live readings of VTU files with an
AppendedData section, which meshio 5.3.5 cannot read from CPython 3.13.13 and 3.14.4 (gh-145264); they pass on
3.12. Those readings became stored values made on CPython 3.12 (see the
[simcase overview](packages/simcase/overview.md)), and the second run passed. In both runs the 814 skips are the
same tests for the same reasons on all three versions, among them the tests that need the CAD worker. No part was
killed or stopped by its limit; the longest part took 82 minutes, on standard `ubuntu-24.04` runners with 4 CPUs
and 16 GB of memory. The only DeprecationWarnings came from scikit-fem, on 3.12 as well. On this record the nine
distributions list the 3.13 and 3.14 classifiers. What was checked is the full test suite on Linux x86_64;
3.13 and 3.14 on macOS and Windows are not tested.

### CAD on macOS and Windows

The `CAD on macOS and Windows` workflow (`.github/workflows/cad-platforms.yml`)
builds the optional Studio CAD worker with `tools/studio_cad/build.py` from the
pinned SolidCraft commit on `macos-15` (arm64) and `windows-2022`, then runs
227 CAD tests there, among them a steady heat run and a save and reopen
(stage 4, `H2`, `B4`), a steady Joule heat run (stage 6a, `EJ2`), an elastic and
a thermoelastic run (stage 6b, `EL1`, `TE2`), a STEP round trip and a document
save (stage 5a, `R2`, `V2`), an electric sweep and an MSH export (stage 6c,
`SW8`, `EX1`), the replay-time cases `X3t` (NIST CTC-05 replayed for meshing at h 8 mm within an
absolute 16.75 s, stage 7c) and `LM5` (the F = 400 model), the stage 7c contact cases of
`test_cad_stage7c_contacts.py` (RC1 to RC13b, 21 tests), the removal of flat tetrahedra
(`test_studio_cad_flat.py`, 18 tests, one of them to the last bit), the stage 7d transfer cases `TR1`, `TR3a`, `TR6`,
`TR7` and `TR8` of `test_cad_transfer_runner.py` (an interpolation, a conservative projection, nodes outside the
source mesh within the limit, the `CAD_TRANSFER` refusal, version 14 records to the bit), the 172 broken STEP and
IGES files of `test_studio_cad_broken_files.py` (4 tests, against the answers recorded on Linux), the unit and size
tests of the import (`test_studio_cad_step_units.py`, 18; `test_studio_cad_import_extent.py`, 5), CAD runs and
their cancel (`test_studio_cad_runs.py`, 33: the mesher and each solve end at once and the next run starts), the pruned
distance to sized faces (`test_studio_cad_near.py`, 16, to the last bit), a run's `stiff_cells`
(`test_studio_cad_stiff_cells.py`, 7), and `studio_cad_worker_v8.cjs`. A skipped or
missing case fails the job. It runs on manual dispatch and on `main` pushes that
change the worker, the Studio server, meshloom or the CAD cases. Like the canary
it is **not** part of the required `tests` check and has no concurrency group,
so the main validation queue is unchanged. `validate.yml` still builds the worker
and runs the CAD cases on Ubuntu only. Both workflows also build and run the worker's Rust unit tests
(`build.py --test`) right after the worker; in `validate.yml` only when the worker is rebuilt, since the
cache key covers the same sources. A rebuild there reuses the pinned SolidCraft checkout with its build from a second
cache, keyed by the cargo command that `tools/studio_cad/build.py` runs (revision, lockfile, flags, toolchain), so it
compiles only the worker's own sources unless that command changed.

## Reading results

Each job uploads its artifacts, even after a failure:

- Linux: `distributions-and-test-results-<part>` for the parts `checks`, `distributions` and `studio`, the `.validation/` directory with
  JUnit XML per preflight group, distribution checksums and reports, and
  `numeric-runtime.json`.
- Source tests: `source-tests-<k>-of-25` and `source-tests-cad-<k>-of-3` (`-of-30` and `-of-6` on pull requests) for each part, the `.validation/`
  directory with `source-tests-<k>.xml` (two on pull requests, numbered up to 60 and 12), the least free memory, the cross-check records and
  `numeric-runtime.json`.
- Installed tests: `installed-test-results-<k>-of-28` for each part, the
  `.validation/` directory with the built distributions, `installed-tests.xml`,
  `shard.json`, `installed-origins.json`, `suite-file-hashes.json`, the license
  report and the cross-check records.
- Installed platforms: `installed-packages-<os>-<shard>-<run_id>` for each OS and
  shard (`workspace`, `optical-contexts`, `consumers`), with every command's
  exit and log, environment details, checksums, installed origins, JUnit XML and
  `numeric-runtime.json`.
- Units-batch equivalence (manual dispatch only):
  `units-batch-equivalence-<os>-<run_id>` with the comparison report (a SHA-256
  table per document and array, and the rule entries applied), the document list
  and both recording manifests.

Some stages store the stdout of passing tests in JUnit `system-out`
(`-o junit_logging=all -o junit_log_passing_tests=true`). This keeps numerical
diagnostics printed by passing tests.

Configured checks are not evidence. Before stating that a commit passed,
check that commit's own runs, counts, skips and artifacts. A result on one OS
says nothing about another.

## Numerical reproducibility

Hosted runners are fresh virtual machines whose CPU model changes between runs.
numpy's bundled OpenBLAS picks its kernel from the CPU, so last-bit results can
differ for the same commit, pins and seeds, even with one thread.

- `tools/report_numeric_runtime.py` records the CPU model, the OpenBLAS kernel
  and `numpy.show_runtime()` in each job (`numeric-runtime.json`). macOS arm64
  uses Accelerate, so no OpenBLAS kernel is reported there.
- `blas-kernels` forces `OPENBLAS_CORETYPE=Haswell` (AVX2, also the kernel used
  on AMD Zen) and `Sandybridge` (AVX). It first confirms the forced kernel is
  active, so a fallback cannot pass silently. The job also sets
  `OPENBLAS_L2_SIZE=2048`: OpenBLAS 0.3.34 otherwise enlarges GEMM blocking on
  AVX-512 AMD runners (Zen 4/5) even under a forced kernel, which crashes the
  Haswell kernel
  ([OpenMathLib/OpenBLAS#6021](https://github.com/OpenMathLib/OpenBLAS/issues/6021)).
  On a pull request the Haswell job then runs about four minutes of fast tests more, chosen by
  `tools/shards/kernel_tests.py`: the changed test files, then the files named after a changed
  module or importing it, the quickest first. New test files are in no table of times and can take
  longer than the choice assumed, so no test starts there after seven minutes (`--stop-after`); the
  log names the files left out, which the source parts run in full. In eight runs of 2026-12-23, 26 % of the test jobs
  got the Haswell kernel and the others SkylakeX, so which of the two a test meets is chance.
  Remove the L2 setting once the pinned numpy bundles a fixed OpenBLAS
  ([#78](https://github.com/fieldalgo/openphysics/issues/78)). To reproduce locally:

  ```bash
  OPENBLAS_CORETYPE=Sandybridge python -m pytest -q -m "not slow" <test files>
  ```

Write tests that do not depend on last-bit rounding: compare with explicit
tolerances well clear of roundoff, never exactly at a boundary roundoff can reach.
An exact comparison is sound only when it follows from identical inputs to the
same code on one machine, as in `tests/simcase/test_length_canonical.py` (the
same mesher input in nm, um and m); say why in the test.

## Publishing

The `Release` workflow (`.github/workflows/release.yml`) uploads the ten distributions to PyPI when a GitHub
release is published: the nine under `packages/` and the Studio CAD worker (`openphysics-cad-worker`, wheels
only). `pip install openphysics` installs eight of them; `pip install "openphysics[cad]"` adds the 3D mesher
`meshloom` and the CAD worker. Pushing a tag alone uploads nothing, and validation never starts it. Its jobs run
in order:

1. **gate**: `validate.yml` has already passed on the release commit, in a main push or
   manual run (a pull request run leaves tests out and does not count); the suite
   is not run again. A release published before that fails here and uploads
   nothing; re-run the workflow once validation has passed.
2. **build**: `tools/check_release_version.py --tag <tag>`, then
   `tools/check_distributions.py --build-only` with `OPENPHYSICS_DOCS_REF` set to
   the tag (the workflow sets it for every job, so the CAD worker's `Repository` URL names the tag too).
   **kernel** and **worker**: meshloom's five platform wheels from its sdist and the CAD worker's five from
   SolidCraft at the revision `tools/studio_cad/build.py` pins: manylinux 2.17 x86_64 and aarch64, macOS 11
   arm64 and x86_64, Windows x64. They are the `kernel` job of `meshloom-wheels.yml` and the `build` job of
   `cad-worker-wheels.yml`, unchanged (`tools/tests/test_release_selection.py` fails if they drift).
   **assemble**: `check_distributions.py --assemble` replaces the local meshloom wheel by the platform wheels.
   Every meshloom wheel passes `check_wheel` and every worker wheel `check_cad_worker_wheel`: notices,
   licenses and SBOM byte-identical to the checkout, the SBOM listing exactly the notices' components under
   the same licenses (the Rust standard library included). twine checks them, and `--select-release`
   requires exactly one release: 9 sdists, 8 pure wheels and 5 platform wheels each of meshloom and the
   worker, 27 files in `SHA256SUMS`. These are the files uploaded.
3. **install**: on Linux x86_64 and aarch64, macOS arm64 and x86_64 and Windows x86_64, with Python 3.12 and
   3.15, third-party requirements resolved from PyPI and taken only as wheels, as on a computer without a
   compiler:
   - `tools/check_release_install.py --wheels`: `pip install openphysics` from the built wheels. It is a smoke
     check of the installed packages, not the test suite, and requires that neither `meshloom` nor the worker
     is installed and that simcase names meshloom when a mesh needs it;
   - `tools/check_cad_wheel_install.py --wheels`: `pip install "openphysics[cad]"`, the extra bringing both
     programs from the built wheels, then Studio from a STEP file to a heat and a structural result in
     sixteen steps (see the CAD worker wheels workflow above).
4. **publish**: PyPI trusted publishing (OIDC; no token is stored) from the
   `pypi` GitHub environment, which accepts only `v*` tags; only this job may ask for the token.
   The CAD worker goes first and alone: PyPI refuses it while its project lists no publisher, and then
   nothing has been uploaded. Then dependencies before the packages that require them: galerkin,
   galerkin-refsol, meshine, gmshio, physmat and meshloom (only `openphysics[cad]` requires it), then
   simcase and sipi, and `openphysics` last, once PyPI serves every file uploaded before it with the built
   SHA-256. Each PyPI project lists the publisher: owner `fieldalgo`, repository `openphysics`, workflow
   `release.yml`, environment `pypi`.
5. **verify**: PyPI must list the 27 files, with the build's SHA-256, and no other, and installing
   `openphysics` and `openphysics[cad]` from PyPI passes step 3 again on the same platforms.
   A dry run does not reach this step. To check a published release again, run the workflow by hand with
   `verify_run` set to the run ID of its Release run: only `verify` runs, on that run's files, and nothing is
   built or uploaded. The run's artifact must still exist (GitHub keeps it 90 days by default).

**Before the first release with the CAD worker**, the `openphysics-cad-worker` project does not exist on PyPI:
its owner adds a pending publisher for it (owner `fieldalgo`, repository `openphysics`, workflow `release.yml`,
environment `pypi`), so that the first upload creates the project. The other nine projects already list the
publisher.

**A release stopped part-way** (an upload failed after some files reached PyPI) is finished by re-running the
failed jobs of the same run (Actions → the run → Re-run failed jobs). That run's `release-distributions`
artifact holds the same bytes, and the uploads skip what PyPI already has: the log says "Skipping
<file> because it appears to already exist". If a file PyPI has differs from the build, the check before
`openphysics` stops the upload, and `verify` fails. A new run builds the files again and may not give the
same bytes, so it is not used to finish a release.

On a platform without wheels of the two programs (musllinux, Windows ARM64, Linux on other architectures) or with
Python below 3.12, `pip install openphysics` still works where its dependencies have wheels, and
`openphysics[cad]` fails: the worker has no sdist ("No matching distribution found"), and meshloom's sdist
needs a Rust toolchain.

Running it by hand (Actions → Release → Run workflow) is a dry run: steps 1–3 on
the chosen branch's commit, descriptions linked to that commit, no upload. To
release: land the version change, wait for validation of that `main` commit,
dry-run the workflow on `main`, then tag the commit `vX.Y.Z` and publish a GitHub
release from the tag.

Each package builds from `packages/<name>`; the repository root is not a
distribution, and `packages/openphysics` is the meta distribution that requires
seven of the other eight (with the Studio, export and RII extras) and provides the
`openphysics` command; its `cad` extra adds `meshloom` (in the same minor series) and the CAD worker, and pins the
worker and simcase to the exact version (`openphysics-cad-worker==0.0.2`, `simcase==0.0.2`), because Studio refuses
every CAD request of a worker that answers another protocol (`CAD_VERSION`) and the protocol changes between
releases; `tools/check_release_version.py` requires both pins. A build-only check for one
package:

```bash
python -m build --no-isolation --outdir .validation/simcase packages/simcase
python -m twine check --strict .validation/simcase/*
```

All nine distributions and the CAD worker share one version. A version change
sets it in every `packages/<name>/pyproject.toml` and in each import package's
`__version__`, and meshloom's `Cargo.toml`, keeps the requirements between our own distributions inside that
minor series (`>=0.0.2,<0.1` for 0.0.2; `>=0.1.0,<0.2` for 0.1.x), except that `simcase` pins
`physmat` and `galerkin`, and `sipi` pins `galerkin`, to the exact version (`physmat==0.0.2`,
`galerkin==0.0.2`) because they call the internal `physmat.kernels` and `galerkin.kernels`, runs
`python tools/changelog.py --assemble` to merge the [changelog fragments](#changelog-fragments), and renames the
[changelog](../CHANGELOG.md)'s `[Unreleased]` section to `[X.Y.Z] - YYYY-MM-DD`.
`python tools/check_release_version.py --tag vX.Y.Z` checks all of that for a
release (it refuses a tag while `changelog.d/` still holds a fragment), and also refuses the root README, package READMEs and documentation pages (other than
changelogs) that still say the release has yet to reach PyPI, because a package README
becomes its PyPI description; without `--tag`, as required CI runs it, it accepts an
`[Unreleased]` section and that wording.
In the version-change PR, run `python tools/first_release_numbers.py` and correct the numbers of the
[introduction](first-release.md) it names; no check in CI compares them. The changelog also says what 0.x keeps stable.

The README is also the PyPI description, but its links are relative to the
package directory and would break there. Each package's `setup.py` therefore
stores a copy of the README with the links rewritten to GitHub URLs pinned to
one revision (links to `blob/<ref>/…`, images to raw files); `README.md` itself
is unchanged. The revision is `OPENPHYSICS_DOCS_REF` if set, otherwise the
checkout's commit. For a release, build with the tag that will be pushed, so the
description points at the released files:

```bash
OPENPHYSICS_DOCS_REF=v0.2.0 python -m build --no-isolation --outdir .validation/simcase packages/simcase
```

A wheel built from an unpacked sdist reuses the sdist's description.
`tools/tests/test_readme_links.py` checks that the eight `setup.py` files are identical
and that no relative link is left in any package description. `meshloom` is built by
maturin, which does not run `setup.py`, so its README uses absolute links only; the
same test checks that.

### Changelog fragments

A change does not edit `CHANGELOG.md`: each commit carries its changelog entry as
one fragment, `changelog.d/<slug>.md`, so concurrent PRs do not conflict at the top
of `[Unreleased]`. The slug is a short name in lowercase letters, digits and hyphens
(no PR number is needed). The `#` heading is one Keep a Changelog category (`Added`,
`Changed`, `Deprecated`, `Removed`, `Fixed`, `Security`), and the two sections hold
the English and Korean bullets exactly as they will appear in the
[changelog](../CHANGELOG.md) and its [Korean page](locales/ko/pages/changelog.md),
with links relative to that page:

```markdown
# Fixed

## English

- `galerkin`: what changed and why, with the checks. [Shape derivatives](docs/packages/galerkin/shape_derivative.md).

## 한국어

- `galerkin`: 바뀐 내용과 이유, 검사. [형상 미분](packages/galerkin/shape_derivative.md).
```

`python tools/changelog.py --check` (run in CI) checks the name, the category, both
sections and the links. The version-change PR runs `python tools/changelog.py --assemble`:
it inserts each category's bullets, in slug order, at the top of that `###`
subsection of `[Unreleased]` in both pages (adding the subsection when it is missing)
and deletes the fragments. Lines already in `[Unreleased]` stay where they are,
including the bullets above its first `###` subsection, which have no category.
`changelog.d/` holds only fragments.

## Stored-value test support

`tests/_support/` contains unshipped modules only (no subdirectories). Root pytest `pythonpath`
makes the [stored-value loader](stored-reference-values.md) available without a `tests/conftest.py`.
The installed suite copies that configuration and the support modules, validating without a reference-tool install.

<a id="reference-import-checks"></a>

## Reference import checks

`tools/check_reference_zones.py` checks only `git ls-files -z` paths. Stage new
files before checking. Untracked environments do not participate. Every tracked
`.py` must belong to packages, examples, tools, tests, studies or benchmarks;
all conftest files are always-loaded. Test helpers are always-loaded; only
`test_*.py`/`*_test.py` are test modules. Stored generators are
`tests/<import>/reference_values/<tool>/generate_*.py`.

The checker recognizes import statements, literal `__import__`,
`importlib.import_module`, `pytest.importorskip`, `require_tool`, and import aliases.
A module-level try/if/class is still eager. Function defaults and decorators are
also eager; function bodies and the exact `if __name__ == "__main__":` body are not.
A default-loaded module cannot eagerly import a helper with eager non-permissive
imports (one level, resolved from the repository root and caller directory).
Each reference importer must match its inventory `reference.imported_by` globs.

For example, a listed test can call `require_tool("scikit-fem")` inside its fixture.
A future restricted tool must follow that same lazy pattern; placing its import
in a shared fixture module or module-level `try` fails. No new tool is installed
by this checker. It checks literal syntax, not arbitrary generated names, alias
reassignment, function-call execution or indirect chains beyond one import edge;
manual review still covers those cases. It never reads installed solver source.

Published non-test dependencies and extras cannot reach a test extra or any
reference tool through first-party dependency edges. Non-permissive references
cannot occur in any published dependency, including test extras. Environment
markers are conservatively treated as reachable on some supported environment.
Third-party transitive dependency licenses remain checked from installed metadata.
The meta distribution cannot reach Gmsh. The scan is required in Linux source CI;
installed-platform jobs keep their existing license-scan trigger.

This is a source-policy API, not a physical solver API: there are no physical
units or boundary conditions. Stored numerical units and comparison boundaries
remain in [stored reference values](stored-reference-values.md).
