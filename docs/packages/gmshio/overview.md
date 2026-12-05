# gmshio — Gmsh meshes for the galerkin engine, without linking to Gmsh

**English** | [한국어](../../locales/ko/pages/packages/gmshio/overview.md)

[English / 한국어 documentation and translation status](https://github.com/fieldalgo/openphysics/blob/main/docs/README.md)

Writes `.geo` scripts, runs the `gmsh` command-line program as a separate
process, and reads the resulting MSH 4.1 file into numpy arrays that a
finite-element code can use directly: node coordinates, consistently oriented
elements, one region id per element, and boundary facets grouped by name.

Gmsh is GPL. This package never imports Gmsh's Python API or links against
its library — it only executes the program and parses its output — so the
solver that depends on `gmshio` keeps its own license. `gmshio` itself
depends on numpy alone.

## Install

```bash
# From the repository root
python -m pip install -e packages/gmshio
# plus Gmsh, one of:
pip install gmsh            # PyPI wheel, run with this Python (see below)
# or a system package / download from https://gmsh.info, or set GMSH_EXECUTABLE
```

Gmsh is found from, in order: `GMSH_EXECUTABLE` (a path that exists), `gmsh` on
PATH, and the `gmsh` PyPI wheel installed in the running Python. The wheel ships
no Gmsh program (gmsh 4.15.2 on Linux, macOS and Windows): only the `gmsh`
module, its shared library and a launcher script, `gmsh` (plus `gmsh.bat` on
Windows), that starts whichever `python` PATH gives. `generate` and
`gmsh_version` therefore run the wheel with the running interpreter,
`[sys.executable, "-P", "-c", "import sys, gmsh; gmsh.initialize(sys.argv, run=True); gmsh.finalize()"]`
(the launcher's own code; `-I` when Python runs isolated), still as a separate
process. `gmsh_command()` returns that command, or `[path]` for the first two;
`find_gmsh()` returns the path, or for the wheel its launcher (`gmsh.bat` on
Windows, which CreateProcess can start) or module file, so run Gmsh with
`gmsh_command()`. `gmsh_version()` raises `RuntimeError` with Gmsh's output when
`-version` fails.

A `gmsh` on PATH may be a wheel's launcher: another environment's `bin`/`Scripts`
on PATH, or this one's behind a `python` that lacks the module. Run as it is, it
would start whichever `python` PATH gives. gmshio recognises the launcher by its
text (`#!/usr/bin/env python` with `import gmsh` and
`gmsh.initialize(sys.argv, run=True)`, or `gmsh.bat` running the `gmsh` beside it,
LF or CRLF) and runs it with the Python installed beside it: `gmsh_command()`
returns `[<bin>/python, <bin>/gmsh]` (Windows: `Scripts\python.exe`, or the
`python.exe` above `Scripts`, which bypasses `gmsh.bat`). With no Python beside it,
as for a `pip install --user` launcher, the running Python's wheel runs if it has
one; otherwise the launcher runs as it is. Anything else on PATH, and
`GMSH_EXECUTABLE` even when it names a launcher, runs as it is, and `find_gmsh()`
still returns the path PATH gives. Measured on Linux with gmsh 4.15.2: a launcher
behind a `python` without the module made `gmsh_version` fail with
`ModuleNotFoundError: No module named 'gmsh'` and now returns `4.15.2`; Windows is
checked only by CI. If a Python started this way still lacks the module, the
`RuntimeError` from `generate` and `gmsh_version` adds what to do: put the
environment that has the wheel first on PATH, install the wheel in the running
Python, or set `GMSH_EXECUTABLE` to a Gmsh program.

## Usage

```python
from gmshio import geo, generate, to_fem2d, to_fem3d, read_msh

# 1. a ready-made benchmark geometry -> .geo text -> gmsh -> Mesh -> FEM arrays
mesh = generate(geo.rib_waveguide(slab_thickness=0.3, lc_core=0.1), dim=2)
fem = to_fem2d(mesh)
fem.nodes            # (N, 2)
fem.triangles        # (T, 3) counter-clockwise
fem.regions          # (T,) index into fem.region_names == ["core", "box", "clad"]
fem.boundary_edges   # {"left": (E, 2), "right": ..., "top": ..., "bottom": ...}
fem.region_area("core")   # 7.5 exactly (polygonal regions are reproduced exactly)

# 2. your own planar geometry: list material regions as polygons that tile the domain
g = geo.Geo()
g.add_region("core", [(-1, 0), (1, 0), (1, 0.5), (-1, 0.5)], lc=0.05)
g.add_region("clad", [(-3, -2), (3, -2), (3, 0.5), (1, 0.5), (1, 0), (-1, 0), (-1, 0.5), (-3, 0.5)], lc=0.3)
g.add_region("clad", [(-3, 0.5), (3, 0.5), (3, 2), (-3, 2)], lc=0.3)
fem = to_fem2d(generate(g.render(geo.box_sides(-3, 3, -2, 2)), dim=2))
# shared edges and T-junctions between polygons are resolved automatically

# 3. 3D
fem3 = to_fem3d(generate(geo.box_cavity(1.0, 0.5, 0.75, lc=0.1), dim=3))
fem3.tetrahedra, fem3.boundary_faces["pec"]

# 4. read a .msh you produced yourself (MSH 4.1 ASCII)
mesh = read_msh("model.msh")
mesh.cells("triangle"), mesh.physical_tags("triangle"), mesh.cells_in("pec", "line")
```

`gmshio` is the canonical reader for new code: MSH 4.1, the full Gmsh element
set, and it runs Gmsh for you. `galerkin.read_msh` is the engine's
dependency-free parser for an ASCII 2.2 or 4.1 file that already exists; for a
planar mesh it returns the same regions, region names and named boundary edges
as `galerkin.from_mesher(to_fem2d(read_msh(path)))`, and the two are checked
against each other on files Gmsh wrote.

`Mesh.physical_tag(name, dim=None)` and everything built on it (`cells_in`,
`to_fem2d`, `to_fem3d`) look a physical group up by its whole name. A name used
once in each of several dimensions raises `KeyError` naming the dimensions; pass
`dim=`. A name given to two or more groups of the same dimension cannot be told
apart by any argument and raises `ValueError` naming the dimension and the tags,
so rename all but one group in the file. Before, both cases said the name was
used in several dimensions.
`physical_tag` and `cells_in` raise `TypeError` for a `name` that is not a `str`,
and `physical_tag` for a `dim` that is neither an integer (NumPy integers count,
booleans do not) nor `None`. Before, `physical_tag(1)` said there was no group
named 1, and `dim=1.0` or `dim=True` matched dimension 1.

`to_fem3d` sorts the physical surfaces by where they lie. A group whose every
triangle is shared by two tetrahedra lies inside the mesh, such as an interface
between two volumes or the `"a|b"` groups of `meshine.write_msh(..., interfaces=True)`,
and goes to `FemMesh3D.interior_faces`; every other group, including one with a
single exterior triangle, goes to `boundary_faces` and `boundary_nodes` as before.
The boundary then holds only groups that touch the outside, which is what
`galerkin.from_mesher` checks; it does not read `interior_faces`. Interior
triangles keep the order and winding of the file. A group mixing interior and
exterior triangles is not split, and `from_mesher` still refuses it, naming how
many tagged faces are not exterior: splitting it would quietly drop the nodes of
its interior triangles from `boundary_nodes`, so a value prescribed on the whole
group would hold on part of it only. Define such a group as two groups in the
geometry instead, one outside and one inside. Before, every
surface group was boundary, so such a file failed `from_mesher`'s exterior-face
check. A mesh without interior groups converts exactly as before, with an empty
`interior_faces`. Classifying the faces costs about 0.1 s for 384,000 tetrahedra.

`to_fem2d` has no interior field. A physical curve inside the mesh, whose every
segment is shared by two triangles (an interface between two surfaces), stays in
`boundary_edges` and `boundary_nodes`, as in galerkin's own `.msh` reader, and
`galerkin.from_mesher` keeps it. Its nodes can hold a prescribed value, such as
an internal electrode in `solve_electrostatics` or a prescribed temperature.
Natural conditions on it (heat flux, convection, traction) are refused by the
solvers, which take them on edges with exactly one triangle.

A `.geo` script is written in whatever unit its author chose, so `gmshio` holds no
absolute length constant. Point merging and T-junction splitting in `Geo` are a
dimensionless fraction of the geometry's own bounding-box diagonal, and `to_fem2d`
judges planarity against the mesh's own in-plane extent, so the same geometry
resolves to the same topology whether it is written in micrometres or kilometres.

`Geo(merge_eps=…, param_eps=…)` takes `merge_eps` finite and non-negative and
`param_eps` finite and in [0, 0.5): at 0.5 or above no T-junction is split, and a
tiling meshes with a crack along each shared edge that is tagged as outer boundary.
Zero means exact matching. `add_region` takes an (n ≥ 3, 2) array of finite real
coordinates and an `lc` that is `None` or a finite positive number. `render` checks
`default_lc` the same way when a region without its own `lc` uses it. Numbers are
Python or NumPy integers or floats: text raises `TypeError`; booleans, complex
numbers, NaN and infinities raise `ValueError`, naming the argument. Valid input
renders the same script as before these checks, byte for byte.

`box_sides(xmin, xmax, ymin, ymax, eps=MERGE_EPS)` names an outer edge by its
midpoint: `left`, `right`, `bottom` or `top` when the midpoint is within `eps`
times the box's diagonal of that side, `outer` elsewhere. The bounds are finite
real numbers with `xmin < xmax` and `ymin < ymax`, and the box's width, height and
diagonal must be finite. `eps` is finite and non-negative (zero means exact
matching), and `eps` times the diagonal must be less than half the shorter side,
so that no point is within the tolerance of two opposite sides. Text raises
`TypeError`; booleans, complex numbers, NaN, infinities, `None` and values out of
range raise `ValueError`, naming the argument. Without these checks swapped bounds
swapped `left` and `right`, and a NaN bound or a negative `eps` named every side
`outer`. Bounds are compared as Python floats, like the vertices they name, so
NumPy float32 bounds no longer round the comparison to float32; every other valid
box names its edges as before. `meshine.box_sides` is a twin with the same checks.

Ready-made geometries in `gmshio.geo`:

| function | what | regions / boundaries |
|---|---|---|
| `rib_waveguide(...)` | Hadley (2002) rib waveguide cross-section: 3 µm × 1 µm rib, slab 0–0.7 µm, 18 µm wide domain, 10 µm substrate, 3 µm cladding | `core`, `box`, `clad` / `left right top bottom` |
| `circular_fiber(a, R, lc_core)` | step-index fiber: circular core in circular cladding, exact arcs | `core`, `clad` / `outer` |
| `box_cavity(a, b, d, lc)` | rectangular resonator | `cavity` / `pec` |

`box_cavity(a, b, d, lc, volume_name="cavity", boundary_name="pec")` is the box
[0, a] × [0, b] × [0, d] with mesh size `lc` at its corners, in the script's unit.
In `rib_waveguide` the rib is `core_width` × `core_thickness` on y = 0 and the
domain spans `domain_width` in x, from y = −`substrate_thickness` to
y = `cladding_thickness`: `cladding_thickness` is the height of the top boundary
above y = 0, not the cladding above the rib. In `circular_fiber`, `lc_clad=None`
means `4 * lc_core`.

Every length and mesh size of the three builders must be a finite, strictly
positive real number (`0 < value < inf`), except `slab_thickness`, which may be
zero. Each is a Python `int` or `float` or a NumPy integer or floating scalar,
as in `galerkin.solve_cavity_box`. The parts must fit: `slab_thickness <
core_thickness`, `core_width < domain_width`, `core_thickness <
cladding_thickness` and `core_radius < domain_radius`. A call raises before it
writes any text: `TypeError` for text such as `"1"`, `ValueError` for any other
value out of range, NaN, an infinity, a boolean, a complex number, an array or
`None` (other than `lc_clad`). The message names the argument and its range. A
valid call writes the same script as before these checks, byte for byte.

Region and boundary names — the `name` of `Geo.add_region`, the `boundary_names` of
`Geo.render` (the string, or each name its function returns), `volume_name` and
`boundary_name` of `box_cavity`, and `core_name`, `clad_name` and `boundary_name`
of `circular_fiber` — are written between double quotes, as in
`Physical Surface("core")`, and must come back unchanged from Gmsh through the
`.msh` `$PhysicalNames` section and `read_msh`. Measured with Gmsh 4.15.2, a name
is therefore a `str` without a double quote (it ends the name early), NUL (Gmsh
ends the name there), a line break (any character `str.splitlines` breaks at:
`\n`, `\r`, `\x0b`, `\x0c`, `\x1c`–`\x1e`, `\x85`, U+2028, U+2029, which split the
`$PhysicalNames` line) or a lone surrogate, and at most `MAX_NAME_BYTES` = 128
bytes in UTF-8 (Gmsh keeps the first 128 and can cut a character in two). The
empty name, spaces at either end, backslashes, tabs and other control characters
and non-ASCII text came back unchanged and are accepted. `generate` writes the
script as UTF-8 and `read_msh` reads the `.msh` as UTF-8, whatever the locale's
encoding (on Windows usually a code page such as cp1252): Gmsh 4.15.2 copies the
bytes of each name from the script into the `.msh` unchanged, measured under UTF-8,
ASCII and cp1252 locales on Linux, and meshine's `write_msh` writes UTF-8 too. A
`.geo` passed to `generate` by path goes to Gmsh as it is, so save it as UTF-8. A
`.msh` that is not UTF-8 (from a `.geo` saved in another encoding) raises
`MshFormatError` naming the path, the line, the column and the byte that does not
decode. Gmsh's messages are decoded as UTF-8 with `errors="backslashreplace"`: after
a syntax error Gmsh quotes the byte it stopped at, which can be the first byte of a
character (`syntax error (\xc3)` for `é`), and the `RuntimeError` keeps Gmsh's
message with such a byte shown as `\xNN`. A name that is not a `str` raises `TypeError`; one that
breaks the rule raises `ValueError` before any text is written. Both messages name
the argument and give the value's `repr`, and for a name returned by the
`boundary_names` function, the midpoint of its edge. `render` also refuses a
`boundary_names` that is neither a `str` nor callable with `TypeError`.
`circular_fiber` refuses the same `core_name` and `clad_name`: Gmsh 4.15.2 reports
that the physical surface already exists, still exits 0, and leaves the cladding
without a group. A region and a boundary may share a name, which Gmsh keeps apart
by dimension. The default and other valid names write the same script as before
these checks, byte for byte.

## Self-checks

```bash
# From the repository root
python -m pip install pytest -e packages/gmshio
python -m pytest -q tests/gmshio
```

The tests check what a solver relies on rather than the reader against
itself: polygonal region areas and box volumes are reproduced exactly, every
element is positively oriented, the tagged boundary coincides with the set of
edges (faces) used by exactly one element, interface nodes of the fiber lie
on the true circle to 1e-9, and the circle's polygonal area error decreases
at second order. Tests that need the executable are skipped when it is
missing.

## Scope and limits

- MSH 4.1 ASCII only (`gmsh -format msh41`). Binary and older versions are rejected with a clear message.
- Text encoding: `.geo` and `.msh` are UTF-8 under any locale. The locale cases run on Linux (ASCII and cp1252 locales, with and without Gmsh) and, without Gmsh, in the Windows installed-package check under the runner's code page; Gmsh itself on Windows, and non-ASCII file paths there, are not checked.
- `to_fem2d` / `to_fem3d` accept first-order triangles / tetrahedra; the raw `Mesh` keeps any element type Gmsh produced.
- `Geo` handles straight-sided polygons; curved geometry is written by hand (see `circular_fiber`) or with Gmsh's OpenCASCADE kernel via `Geo.raw` / your own `.geo`.

## License

Apache License 2.0 - see [LICENSE](../../../packages/gmshio/LICENSE) and [NOTICE](../../../packages/gmshio/NOTICE).

Copyright 2026 Yongha Kim (FieldAlgo)

Gmsh is a separate program under GPL-2.0-or-later. It is neither distributed
with nor linked into this package: `gmshio` writes a `.geo` script, runs the
`gmsh` executable as a child process, and reads back the `.msh` file. The GPL
therefore does not extend to `gmshio` or to code that uses it. Install Gmsh
yourself under its own license.

This project is not affiliated with, endorsed by, or supported by the Gmsh
project.
