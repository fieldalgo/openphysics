# Choose Python, JSON/CLI or Studio

**English** | [한국어](../locales/ko/pages/guide/execution-paths.md)

[Documentation home](../README.md)

Start with the physical problem and required controls. OpenPhysics shares engines
across interfaces, but the interfaces do not expose identical capabilities.

| Route | Choose it when | Boundary |
|---|---|---|
| Direct Python package APIs | You need mechanics, explicit heat → mechanics coupling or low-level numerical control | Assemble the supported mesh, coefficient and boundary objects yourself |
| Python `Document` + `run` | You want to automate supported simcase models in Python | Uses the same document contract as JSON/CLI |
| JSON/CLI | You need repeatable model validation, batch execution and saved results | One supported physics entry per document, or several joined by the couplings of a [multiphysics document](../packages/simcase/multiphysics_document.md); not an arbitrary multiphysics graph |
| Original Studio at `/` | You want browser editing of 2D optical or steady/transient heat models, rectangular or with material regions | No cavity, electric/Joule or mechanics editor; heat documents with material regions only within Studio's region limits |
| Experimental workspace at `/workspace` | You want the bounded optical workflow with its session notebook, a steady heat plate, 3D and CAD models, or one of the coupled models without JSON | Fixed optical adapter; one homogeneous rectangular heat plate whose results stay in the tab; the coupled models are heat → optical modes and electric conduction → heat → thermal stress in 3D |

## Find the route for a physical problem

[The supported-document table](../packages/simcase/overview.md#supported-documents)
is the JSON/CLI entry point: waveguides, rectangular cavities, rectangular
steady/transient heat including named material regions, and the supported
electric/Joule models. Model-specific contracts define boundaries, studies and
coefficient restrictions. A Python engine feature does not automatically add a
JSON field or a Studio control.

Use [direct Python mechanics](../packages/galerkin/thermal_mechanical_workflow.md)
for heat → thermoelasticity. Follow the
[temperature-dependent Joule tutorial](../packages/galerkin/temperature_joule_tutorial.md)
for explicit nonlinear control. For headless multi-material heat, start with the
[two-material wall](../packages/simcase/layered_wall_tutorial.md).

## Validate and run a document

After the [simcase installation](../packages/simcase/overview.md), run from the
repository root with the supplied wall model:

```sh
python -m simcase validate examples/simcase/layered_wall.json
python -m simcase run examples/simcase/layered_wall.json -o out/wall-cli
```

Use a new or empty output directory. Validation checks document rules; it does not
prove mesh convergence, conservation or physical validity. Inspect the
[saved results](../results/saved-results.md) and perform the relevant
[convergence checks](../validation/convergence.md).

## BLAS threads

The `simcase` and `simcase-run` commands, `python -m simcase` and Studio
(`simcase-studio`, `python -m simcase.studio`, `openphysics`) start with one BLAS
thread, and so do the processes they start, including the runs of the MCP server.
On a computer busy with other work, the threads of a sparse direct solve wait for
each other.

**Your own Python programs are not changed.** A script that calls `run(document)`
uses every core, and on a busy computer it can take several times as long as the
command. To start it with one thread too, put this at the very top:

```python
import simcase
simcase.limit_blas_threads()   # before NumPy, SciPy and anything that imports them

import numpy as np
from simcase import Document, run
```

It returns `True` when it set the number. After NumPy or SciPy is imported it is too
late: it warns, changes nothing and returns `False`. In a notebook, restart the kernel
and call it in the first cell, or set `OPENBLAS_NUM_THREADS=1` before you start it.

Measured on one 4-core Linux computer, three runs each, idle and next to three other
calculations. Other systems and computers with more cores were not measured.

| Problem | Idle, 1 thread | Idle, 4 threads | Busy, 1 thread | Busy, 4 threads |
|---|---|---|---|---|
| Driven electromagnetics, direct solve | 13–17 s | 17–18 s | 20–46 s | over 300 s (one run) |
| Elasticity of two plates, direct solve | 7–8 s | 10 s | 24–26 s | 161–215 s |
| 3D duct flow, direct solves | 54–58 s | 59–61 s | 120–158 s | 112–152 s |
| Vibration modes of a bracket | 4–5 s | 5 s | 10–12 s | 12–13 s |
| Cavity modes | 10–11 s | 11 s | 12–25 s | 28–39 s |

**What it costs.** On this computer, when idle, a direct solve near the size limit was
20–40 % slower with one thread: a driven electromagnetic model took 61–63 s, against
44–52 s with two threads and 49–52 s with four. On a second 4-core Linux computer the
same model showed no clear difference (43–50, 45–48 and 45–55 s). To try more threads,
set the number yourself:

```sh
OPENBLAS_NUM_THREADS=4 python -m simcase run model.json -o out/model
```

In PowerShell, run `$env:OPENBLAS_NUM_THREADS = "4"` first. When the environment has
`OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS` or
`VECLIB_MAXIMUM_THREADS`, OpenPhysics changes none of them. Only the variable that your
BLAS reads has an effect: NumPy and SciPy installed with pip on Linux read
`OPENBLAS_NUM_THREADS`, or `OMP_NUM_THREADS` without it. With `MKL_NUM_THREADS=1` alone
they use every core.

These are the threads of the linear algebra library. galerkin's own
[worker threads](../packages/galerkin/threads.md) have a variable of their own. Results can differ in
the last digits between thread counts. Modes that share one frequency can come out
as another combination of the same modes.

## Choose the browser workflow deliberately

The original Studio and experimental workspace are served by `simcase-studio`,
but their saved files have different contracts. Original editors use supported
simcase model documents. Workspace input/session JSON is its own format; a
session may contain results, and is not a headless solver document. Follow the
[workspace guide](../packages/simcase/workspace.md) for its fixed window, wavelength
and material ranges, heat plate, exports and restoration limits.

The workspace's multiphysics page runs steady heat → optical modes, and electric conduction → heat → thermal stress on a
3D component; other couplings are not run there. Sweeps of a multiphysics document have
[a page of their own](../packages/simcase/studio_sweep.md). Switch to a supported document or Python workflow when you need controls
outside that adapter. Keep the model and run settings with exported images:
an image alone does not preserve the calculation.
