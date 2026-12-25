# Frequencies and buckling of plates and shells (`mechanics.plate_modes2d`, `mechanics.plate_buckling2d`, `mechanics.shell_modes3d`, `mechanics.shell_buckling3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_shell_modes.md)

[Documentation home](../../README.md)

Four document types on the rectangle of the [static plates and shells](mechanics_shell.md). The section, the plies, the
surface, the supports and the loads are written and checked as there.

| Type | Answers | Engine |
|---|---|---|
| `mechanics.plate_modes2d`, `mechanics.shell_modes3d` | the lowest natural frequencies of the unloaded structure | [`galerkin.plate_shell_modes`](../galerkin/plate_shell_modes.md) |
| `mechanics.plate_buckling2d` | how many times a uniform in-plane force can grow before the plate buckles | [`galerkin.plate_shell_buckling`](../galerkin/plate_shell_buckling.md) |
| `mechanics.shell_buckling3d` | how many times the loads can grow before the shell buckles | the same |

They run headless (`simcase run`, `simcase.run`); Studio has no page for them.

**Buckling here is that of the perfect shape. Nothing after the first buckling is solved**, and imperfections can make a real
shell buckle at a much lower load. Use the factors with the knock-down factors that your design rules prescribe.

```json
{
  "openphysics": "0.3",
  "name": "Axial buckling of a closed aluminium cylinder",
  "geometry": {"length_unit": "mm", "depth": null,
               "domain": {"xmin": 0, "xmax": 200, "ymin": -314.159265359, "ymax": 314.159265359}},
  "materials": {},
  "mesh": {"subdivision_count": [8, 32]},
  "physics": {"tube": {"type": "mechanics.shell_buckling3d", "surface": {"type": "cylinder", "radius": "100 mm"},
    "youngs_modulus": "70 GPa", "poisson_ratio": 0.3, "thickness": "5 mm",
    "held": {"left": ["ux", "uy", "uz"], "right": ["uy", "uz"]},
    "line_force_density": {"right": ["-1000 kN/m", "0 kN/m", "0 kN/m"]},
    "mode_count": 3}}
}
```

This is `examples/simcase/shell_cylinder_buckling.json`, on a grid that runs in seconds: its
critical load factor, 9.25, is 1.7 % below the 9.41 of 16 × 64 cells and 3.4 % below that of 32 × 128. The other examples are
`plate_modes_square.json` (an aluminium plate), `plate_shear_buckling.json` (a carbon plate in shear, which buckles three
times earlier when the shear is reversed) and `shell_modes_panel.json` (a clamped cross-ply panel).

```python
from simcase import Document, run
tube = run(Document.load("shell_cylinder_buckling.json"))
tube.summary()["critical_load_factor"]     # {"value": ..., "unit": "1"}: times the loads of the document
tube.arrays()["buckling_displacement"]     # (mode, N + E, 3), largest component 1
```

## Keys

The keys of [`mechanics.plate2d`](mechanics_shell.md#keys) for the plates (`supports`, `membrane_supports`) and of
`mechanics.shell3d` for the shells (`surface`, `material_axis`, `held`), and:

| Key | Types | Meaning |
|---|---|---|
| `mode_count` | all, required | 1 to 100 |
| `mass_density` | modes, required | on the physics entry for an isotropic section; in `materials.<m>` for every ply of a laminate, each ply with its own |
| `membrane_force_per_width` | plate buckling, required | [N_xx, N_yy, N_xy], N/m, **tension positive**, uniform. It is not checked for equilibrium |
| `gauge_pressure`, `traction`, `point_forces` | shell buckling | as in `mechanics.shell3d` |
| `line_force_density` | shell buckling | `{side: [x, y, z]}`, N per metre of that side, global axes: an axial compression |
| `pressure_load` | shell buckling, required with a `gauge_pressure` | only `"fixed_direction"`: the pressure keeps its direction. A pressure that follows the surface can buckle a shell earlier, a long cylinder at 3/4 of the factor found here |
| `prestress_held` | shell buckling | the supports of the static solution that gives the membrane force, as `held`; absent, the same as `held`. Give it when the buckling supports would hold back the prestress, such as ends that may still expand |
| `accept` | shell buckling | `{"W-PRESTRESS-SUPPORT-RELEASED": "reason"}` or `W-LOAD-ON-SUPPORT`: acknowledges a warning below |

A shell buckling document needs at least one load.

Two warnings of shell buckling documents, also given by `simcase validate` (`bottom` and `top` of a closed surface count
as one side, the seam):

- `W-PRESTRESS-SUPPORT-RELEASED`: `prestress_held` holds a component that `held` does not. The static solution then has a
  reaction there, and the answer holds only if that reaction stays on as a constant load when the hold is let go.
- `W-LOAD-ON-SUPPORT`: a `line_force_density` acts on a component that the static solution holds. It goes straight into the
  support and loads nothing. To load a side that is held while buckling, give `prestress_held` without that component. A
  point force at a held vertex goes the same way, and is not reported.

Refused before any solve, each with one error at its path: a load on a modes document (the frequencies are those of the
unloaded structure), a pressure or point forces on a plate buckling document, a density on a buckling document, temperatures,
`membrane_force_per_width` on a shell, and the other refusals of the static types. A prestress that is zero or nowhere
compressive, too many modes, and supports that leave a rigid motion free are refused by the engine; its words come back at
the key they concern.

**The grid.** Plates alternate their cell diagonals, unlike `mechanics.plate2d`, whose grid has them all in one direction; so
the two signs of a shear give the same factor for an isotropic plate. The two types therefore have different triangles for
the same cell count. A closed cylinder is written as for the [static type](mechanics_shell.md#keys), with
`"closed": true` on the surface.

**Size.** The whole structure is factored, so the limits are lower than for the static types: 65,000 triangles for
plates and 20,000 for shells. On one thread the frequencies of a plate of 64,800 triangles took 143 s and 3.9 GB, those of a
shell of 18,432 triangles 227 s and 5.2 GB, and the buckling
of the same shell 469 s and 6.5 GB.

## The summary

Modes: `frequency` (Hz, ascending), `modal_mass` (kg, for a largest displacement component of 1).

Buckling, here of `plate_shear_buckling.json`:

```json
"critical_load_factor": {"value": 11.092, "unit": "1"},
"load_factor": {"unit": "1", "values": [11.092, 12.311]},
"load_factor_scope": "each load factor multiplies every load of the document together",
"reversed_load_factor": {"value": -3.701, "unit": "1"},
"reversed_load_note": "the same loads reversed buckle the structure at 3.70097 times their size, ...",
"buckling_scope": "linear buckling of the perfect shape: nothing after the first buckling is solved, ..."
```

- `critical_load_factor` is the first of `load_factor`. Below 1, the loads as given already exceed the buckling load; the
  log says so.
- **`reversed_load_factor`** is negative, and given only when the same loads reversed buckle the structure no later than the
  given ones. If the load can act in either direction, use the smaller magnitude. `null` means that the reversed loads do
  not buckle the structure before the critical load factor. Their own factor was not computed, so `null` does not mean
  that they never buckle it. `reversed_load_note` says which case it is.
- **A higher load factor is not a later event.** It is another solution of the same linear problem, about the unbuckled
  shape. `buckling_scope` says this in every summary and log.
- With a pressure, `pressure_load` and `pressure_load_note` repeat that it keeps its direction.

Every summary has `rounding_error_estimate`, the largest relative error that rounding leaves in a squared frequency or a load
factor (not the mesh's), `maximum_relative_residual`, the largest eigen-residual, which can be large for a
[very thin structure](../galerkin/plate_shell_modes.md#very-thin-structures) whose values are right, and the mesh counts; for a closed cylinder or sphere
`mesh.closed: true`; for a laminate its plies and stiffness.

## Results

`<type>-result-v1`, with the layouts `plate-modes2d-p2-tri-v1`, `plate-buckling2d-p2-tri-v1`, `shell-modes3d-p2-facet-v1`
and `shell-buckling3d-p2-facet-v1`, saved as `summary.json`, `fields.npz`, `model.json` and `log.txt`.

| Array | Shape | Unit | |
|---|---|---|---|
| `node_coordinates`, `triangles`, `edges` | (N, 2 or 3), (T, 3), (E, 2) | m | the mesh; `edges` orders the midpoints |
| `frequency`, `modal_mass` | (mode,) | Hz, kg | modes |
| `load_factor` | (mode,) | 1 | buckling |
| `mode_displacement`, `buckling_displacement` | (mode, N + E, 3) | — | [u_x, u_y, w] or global axes, largest component +1; its size has no meaning |
| `mode_rotation`, `buckling_rotation` | (mode, N + E, 2 or 3) | 1/m | on that scale |
| `membrane_force_per_width` | (T, 3) | N/m | buckling: the prestress at a load factor of 1; shells in each facet's `frame_transform` |
| `relative_residual` | (mode,) | 1 | |

## Validation

[Published problems as documents](verification_documents.md) compares this page's documents with published values.

Criteria were registered before the implementation (2026-12-23); *seen* marks a case whose value a prototype had shown.
Tests: `tests/simcase/test_mechanics_shell_modes.py`, about 30 s on one thread; the 32 × 32 rows of V5 run only with
`OPENPHYSICS_PLATE_SHELL_FULL=1` (not in CI; last run by hand on Linux, 2026-12-23). The Navier solutions are those of the
engine's tests, written without its code. The engine's physics has its own [validation](../galerkin/plate_shell_buckling.md#validation).

| | Check | Criterion | Measured |
|---|---|---|---|
| I1 | all eight engine functions (four types, isotropic and laminated) against direct calls with inputs written in the test, one with every load and `prestress_held` | SHA-256 of every array equal | equal |
| I2 | the examples written in other units (mm and m, GPa and Pa, g/cm³, N/mm) | ≤ 1e-10 | met |
| I3 | two plies of different density, turned over | the same frequency, 1e-10; differs from one density | met |
| V1 (first frequency seen) | simply supported plate, h/a = 0.01, 32 × 32, first three frequencies, Mindlin Navier solution | ≤ 5e-3 | 8.2e-5, 2.4e-4, 2.4e-4 |
| V2 | [0/90/90/0] plate, h/a = 0.1, 32 × 32, first frequency, first-order shear Navier solution | ≤ 1.2e-2 | −2.9e-3 |
| V3 (seen) | the V1 plate compressed along x | ≤ 5e-3 | −2.2e-3 |
| V4 | shear of either sign, 16 × 16: equal factors, and `reversed_load_factor` = −(the first) | ≤ 1e-9 | 1e-12 |
| V5 | one eighth of a cylinder with diaphragm ends, L/R = 2, h/R = 0.05, Navier solution: frequency; axial buckling by `line_force_density` with `prestress_held` | 4e-2 at 16 × 16, 1e-2 at 32 × 32 | 7.3e-3, 1.7e-3; −1.8e-2, −4.9e-3 |
| V6 | V1 and V3 at 16, 32, 64 | order ≥ 1.8 | ≥ 1.97 |
| C1 | the closed cylinder: vertex count and `mesh.closed`; 314.159 mm instead of 314.159265359 mm | joined; refused | met |
| S1 | the summary's sentences for a factor given, `null`, below 1 and a pressure; the saved JSON has no NaN | exact | met |
| U | a plate and a closed tube, 1 nm and 1 km against 1 m | ≤ 1e-9 | met |
| R | the refusals, with code and path | exact | met |
| post hoc | the two warnings, after an independent review solved a tube whose clamped end was let go and got 43.24 without a word | given, once, and acknowledged by `accept` | met |

Injected faults (the first ply's density for all, `prestress_held` ignored, the sign of the membrane force, a reversed factor
always `null`, point forces dropped, one-direction diagonals) each fail at least one test.

## Limitations

- No imperfections, no path after buckling, no plasticity, no large deflection before buckling.
- **A model of a part with symmetry supports leaves out the modes that break the symmetry** and can overstate the buckling load
  or miss the lowest frequency. V5's eighth is a check against a reference with the same symmetry, not a design model.
- Pressure of fixed direction only; no thermal buckling; no frequencies of a loaded structure; no damping.
- A plate's in-plane force is uniform; a plate whose in-plane force varies can be a `plane` shell with loads on its sides.
- No holds at single points. `held` on a side also holds it in vibration; it is a list of components, and the values that
  `mechanics.shell3d` can give an edge are refused.
- Refine until the answer settles: about 11 cells per wave give 1 %, and thin shells come out too stiff on coarse grids. `W-SHELL-MESH` [tells that](mechanics_shell.md#curved-shells-solved-again-where-the-cells-are-long) of a curved shell, by a second solve
  ([mesh advice](../galerkin/plate_shell_modes.md#choosing-the-mesh)).
- Rectangles only, one section, as for the [static types](mechanics_shell.md#limitations).
