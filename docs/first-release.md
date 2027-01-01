# What is in the first release

**English** | [한국어](locales/ko/pages/first-release.md)

[Documentation home](README.md)

**Version:** 0.0.2 · **Date:** 2026-12-31

OpenPhysics solves physics problems with the finite-element method, in Python. You describe a model in a JSON file or in Python
and run it on your own computer. This is an alpha release: interfaces may still change.

## What it can solve

The [capability table](capabilities.md) has 149 entries. Each names its dimension, how you can use it, and its validation.

| Field | Entries | For example |
|---|---|---|
| Structures | 56 | stress, vibration, buckling, contact, plasticity, fatigue, frames and shells |
| Electromagnetics | 30 | capacitance, magnets, eddy currents, motors, waveguides, cavities |
| Fluids | 26 | laminar flow, natural convection, soils, bearings, fluid–structure interaction |
| Heat | 15 | steady and transient conduction, radiation, cooling by a flow, melting |
| Electric conduction and Joule heating | 6 | current, self-heating, thermoelectric devices |
| Acoustics | 9 | sound pressure, resonances, sound and structure |
| Piezoelectricity, chemistry, own equations | 7 | sensors, diffusion with reactions, weak forms |

Of these, 109 can be run from JSON documents, and the other 40 from Python only. Studio, a local page in your browser, runs 68 of the 125 document types.

## How to start

`pip install openphysics` installs everything but the 3D mesher `meshloom` and the CAD worker, and the command `openphysics` opens Studio. To mesh general 3D shapes and open CAD files too, use `pip install "openphysics[cad]"`. To run the examples, take the repository. You need Git and Python 3.12 or later. On Linux or macOS:

```sh
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -e packages/galerkin -e packages/meshine -e packages/physmat -e packages/simcase
python -m simcase run examples/simcase/thermal_slab.json -o first_run
```

[The first 15 minutes](getting-started/first-15-minutes.md) explains this step by step, also for Windows, and opens the same model in Studio.
Then pick one of the 34 [guided examples](getting-started/index.md).

## How the answers were checked

- **Against exact solutions and finer meshes.** Every entry of the capability table links the page with its checks.
- **Against published problems.** The [verification collection](packages/galerkin/verification_collection.md) lists 64, from NAFEMS, TEAM and others. You can run 56 of them with one script each.
- **Against other programs.** 153 test files hold cross-checks, most against [an independent tool](reference-comparisons.md) on the same mesh. That checks the code, not the accuracy of a mesh.
- **Missed limits stay visible.** Validation pages write their limits down before the results. A missed one stays on the page with its number.

Comparison with **measurements** is rare. There are [6 cases](validation/index.md#comparisons-with-measurements), and they are not a systematic validation against experiments. In one, the [warpage of a silicon strip with copper](packages/galerkin/public_benchmarks.md#measured-case-warpage-of-a-silicon-strip-with-a-20-µm-copper-film) comes out 3.1 % below the measured value.

## Known limits

- **[1136 recorded items](validation/registered-not-met.md)** did not meet their limit, or could not be decided. Look up your topic there first.
- **Size.** Everything runs on one computer. 3D stress documents stop at [1,500,000 unknowns](packages/simcase/mechanics_thermoelastic3d.md#limitations).
- **3D shapes.** Anything but a stack of flat layers needs a separate mesher: Gmsh, or our own [`meshloom`](packages/meshloom/overview.md), which comes with `openphysics[cad]`. Its version 1 is accepted as graded on main `42233693`; later changes are not graded ([acceptance record](packages/meshloom/acceptance.md)).
- **CAD files.** Studio opens STEP files only with its [CAD worker](packages/simcase/workspace.md#dimensioned-cad-documents), a separate program that also comes with `openphysics[cad]`. It is released only for Linux (x86-64 and ARM), macOS and Windows (x86-64).
- **macOS and Windows.** Every change must pass the full tests on Linux; on macOS and Windows it must pass installation and Studio checks. Some 40 of about 40,000 quick tests failed on each of the two in the run of 2026-12-26, which did not finish every part. Most failures are last-digit rounding, a slightly different mesh or a test written for Linux.
- **Python 3.15.** PyAMG, which speeds up large 3D models, has no install file for it yet, so it is left out there. Large models take longer, and Studio refuses some large second-order CAD models. Python 3.12 to 3.14 install it on most computers.
- **Coupling.** Only certain pairs of physics are solved together. In heat–stress models, heat acts on stress but not the other way round.
- **Materials.** The library is small. You enter most properties yourself.
- **Your own check still counts.** Run a second, finer mesh before you use a result.

## License

The code and documentation are under [Apache-2.0](../LICENSE). Some data and one bundled browser library, three.js, keep their own terms: see [NOTICE](../NOTICE) and [third-party software](third-party.md).

## How the numbers were counted

`python tools/first_release_numbers.py`, from the repository root, counts every number of this page again and names each sentence that no longer agrees. It needs the `simcase[studio]` extra. The numbers change with the code, so they are counted again for the commit that is released.
