# What is in the first release

**English** | [한국어](locales/ko/pages/first-release.md)

[Documentation home](README.md)

**Version:** … · **Date:** …

OpenPhysics solves physics problems with the finite-element method, in Python. You describe a model in a JSON file or in Python
and run it on your own computer. This is an alpha release: interfaces may still change.

## What it can solve

The [capability table](capabilities.md) has 125 entries. Each names its dimension, how you can use it, and its validation.

| Field | Entries | For example |
|---|---|---|
| Structures | 49 | stress, vibration, buckling, contact, plasticity, fatigue, frames and shells |
| Electromagnetics | 27 | capacitance, magnets, eddy currents, motors, waveguides, cavities |
| Fluids | 21 | laminar flow, natural convection, soils, bearings, fluid–structure interaction |
| Heat | 13 | steady and transient conduction, radiation, cooling by a flow, melting |
| Electric conduction and Joule heating | 6 | current, self-heating, thermoelectric devices |
| Acoustics | 4 | sound pressure, resonances, sound and structure |
| Piezoelectricity, chemistry, own equations | 5 | sensors, diffusion with reactions, weak forms |

Of these, 83 can be run from JSON documents, and the other 42 from Python only. Studio, a local page in your browser, runs 49 of the 102 document types.

## How to start

You need Git and Python 3.12 or later. On Linux or macOS:

```sh
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
python -m simcase run examples/simcase/thermal_slab.json -o first_run
```

[The first 15 minutes](getting-started/first-15-minutes.md) explains this step by step, also for Windows, and opens the same model in Studio.
Then pick one of the 19 [guided examples](getting-started/index.md).

## How the answers were checked

- **Against exact solutions and finer meshes.** Every entry of the capability table links the page with its checks.
- **Against published problems.** The [verification collection](packages/galerkin/verification_collection.md) lists 52, from NAFEMS, TEAM and others. You can run 44 of them with one script each.
- **Against other programs.** 145 test files hold cross-checks, most against [an independent tool](reference-comparisons.md) on the same mesh. That checks the code, not the accuracy of a mesh.
- **Missed limits stay visible.** Validation pages write their limits down before the results. A missed one stays on the page with its number.

Comparison with **measurements** is rare. One case is the [warpage of a silicon strip with copper](packages/galerkin/public_benchmarks.md#measured-case-warpage-of-a-silicon-strip-with-a-20-µm-copper-film), 3.1 % below the measured value.

## Known limits

- **[693 recorded items](validation/registered-not-met.md)** did not meet their limit, or could not be decided. Look up your topic there first.
- **Size.** Everything runs on one computer. 3D stress documents stop at [1,500,000 unknowns](packages/simcase/mechanics_thermoelastic3d.md#limitations).
- **3D shapes.** Anything but a stack of flat layers needs a separate mesher: Gmsh, or our own [`meshloom`](packages/meshloom/overview.md), which you build from source with Rust and which is not yet accepted.
- **Coupling.** Only certain pairs of physics are solved together. In heat–stress models, heat acts on stress but not the other way round.
- **Materials.** The library is small. You enter most properties yourself.
- **Your own check still counts.** Run a second, finer mesh before you use a result.

## License

The code and documentation are under [Apache-2.0](../LICENSE). Some data and one bundled browser library, three.js, keep their own terms: see [NOTICE](../NOTICE) and [third-party software](third-party.md).

## How the numbers were counted

From the repository root. Count again at the commit that is released.

| Number | Command |
|---|---|
| 125, 102, 83, 42, 49 | `python tools/capability_table.py --check`, then read the summary in [`README.md`](../README.md); the table itself has the entries of each field |
| 19 guided examples | `grep -o "[a-z0-9_]*tutorial[a-z0-9_]*\.md" docs/getting-started/index.md \| sort -u \| wc -l` |
| 52 published problems | `sed -n '/^## All problems/,/^## NAFEMS/p' docs/packages/galerkin/verification_collection.md \| grep -c '^\| .*\['` |
| 44 with a script | `ls examples/galerkin/verification_*.py \| grep -vc common` |
| 145 test files | `ls tests/*/test_crosscheck_*.py \| wc -l` |
| 693 recorded items | `grep -c '^- \*\*Item\*\*' docs/validation/registered-not-met.md` |
