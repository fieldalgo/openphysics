# openphysics

**English** | [한국어](../../locales/ko/pages/packages/openphysics/overview.md)

[English / 한국어 documentation and translation status](https://github.com/fieldalgo/openphysics/blob/main/docs/README.md)

The complete OpenPhysics product in one install: the six packages with the browser
Studio, VTU export for ParaView, the refractiveindex.info reader and `sipi`. This
distribution has no code of its own; it requires those packages, which release together
with it, and gives the `openphysics` command, which opens Studio's model workspace.

| package | what it is |
|---|---|
| `galerkin` | finite-element engine |
| `galerkin-refsol` | analytic reference solutions used to validate the engine |
| `meshine` | 2D quality mesher |
| `gmshio` | Gmsh runner and MSH reader |
| `physmat` | materials and optical dispersion, with the refractiveindex.info reader (PyYAML) |
| `simcase` | model document, headless runner, the browser Studio (FastAPI, Uvicorn) and VTU export (meshio) |
| `sipi` | signal and power integrity of PCB cross-sections |

You need Python 3.12 or later.

```bash
pip install openphysics        # the complete product
openphysics                    # open Studio's model workspace in the browser (Ctrl+C stops it)
```

`openphysics --classic` opens the classic optical and thermal editor; `--port`,
`--host` and `--no-browser` work as for `simcase-studio`. The earlier extras
(`studio`, `export`, `rii`, `sipi`) still work and add nothing. To use a library
without Studio, install that package on its own (for example `pip install simcase`).

Nothing installs Gmsh. `gmshio` runs Gmsh as a separate program; install it on its
own (for example `pip install "gmsh<5"`) if you need it, under Gmsh's own license.
`meshloom`, the compiled 3D mesher, is not part of 0.0.2 on PyPI, where its name holds only the
empty `0.0.1` reservation. 3D models that mesh through it need it [built from source](../meshloom/overview.md#platforms-and-build).
Studio opens CAD files (STEP) only with its CAD worker, which is not on PyPI either: build it, and `meshloom`,
[from source](../simcase/workspace.md#dimensioned-cad-documents).

Every package can also be installed on its own. Version `0.0.1` of every name was an
empty name reservation and installs nothing.

Version 0.x is an alpha: the Python API may change between minor versions. The
[changelog](../../../CHANGELOG.md) records each release and what stays stable.

Source: https://github.com/fieldalgo/openphysics
