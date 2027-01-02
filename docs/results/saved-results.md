# Read saved fields and export them to ParaView

**English** | [한국어](../locales/ko/pages/results/saved-results.md)

[Documentation home](../README.md)

Use the [two-layer wall](../packages/simcase/layered_wall_tutorial.md) to produce
`out/wall-base/`. This guide concerns saved simcase results, not the experimental
workspace's input/session format. Exporting a picture is not saving a reproducible calculation.

## Keep the original result bundle

| File | Keep it for |
|---|---|
| `model.json` | The model document saved with this solve |
| `summary.json` | Result/layout versions, units, locations, shapes and region mapping |
| `fields.npz` | Numeric fields and layout metadata; requires `save_fields: true` |
| `log.txt` | Run diagnostics |
| `view.vtu` | Optional viewing copy; does not replace the files above |

Use a distinct new or empty directory per run. For this wall, existing result
files are protected rather than overwritten. Do not edit a result's document
or mesh after solving and then save it as if the edited model had been solved;
rerun from the changed input. The bundle does not by itself establish a complete
Git/dependency provenance record: record the code revision, environment and
external data versions alongside it when reproducing a numerical claim.

## Read arrays with their association and units

Run this block from the repository root after the wall example:

```python
import json
from pathlib import Path
import numpy as np

folder = Path("out/wall-base")
summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
print(summary["field_layout"])
print(summary["regions"])
with np.load(folder / "fields.npz", allow_pickle=False) as fields:
    print(summary["field_units"]["temperature"])           # K
    print("Temperature (K):", fields["temperature"].min(), fields["temperature"].max())
    print("Thermostat input (W/m):", fields["reaction_heat_rate_per_depth"].sum())
    print("Convection out (W/m):", fields["outward_convective_heat_rate_per_depth"].sum())
```

Array names carry no unit: `summary["field_units"]` gives each array's unit
(`temperature` in K, `heat_flux` in W/m^2, the `_per_depth` rates in W/m).
`temperature` is nodal; `heat_flux` is a cell vector. `triangle_regions`
is a cell ID into `summary["region_names"]` (no unit), not a material ID or a temperature.
The region entry then names its material. Two regions may share a material.
Read `field_units`, `field_locations`, `field_shapes` and `field_layout` before
writing a general consumer; not every physics produces the same arrays.

## Open the viewing copy

The example's `--export` already creates `view.vtu`. To export an existing saved
result without solving again, choose a different, nonexistent filename:

```python
from simcase.export import export_fields
export_fields("out/wall-base/fields.npz", "out/wall-base/second-view.vtu")
```

In ParaView, open the VTU and Apply. Color by point data `temperature`, then by
cell data `triangle_regions` to inspect interfaces. Show mesh edges if necessary.
For flux choose cell data `heat_flux`, its x component or magnitude. The VTU's
FieldData `units` and `conventions` record each array's unit and sign sentence.
Changing cell data to point data smooths a derived display; it does not improve
solver accuracy. Compare runs using the same color range. Region names, properties
and boundary tags are not all copied into VTU; keep the NPZ and summary.

## Time histories

For a saved supported transient heat layout, `export_time_series` writes a VTU
per stored time and a PVD collection. It does not interpolate or rerun the solver.
Open the PVD in ParaView and use its time controls. Move the collection and its
VTU files together. Time is in seconds, not the frame number. The initial frame
has temperature/flux but no completed-step reaction, residual or storage-rate arrays,
nor the boundary layout's per-step load arrays.
See the complete [transient export commands](../packages/simcase/overview.md#viewing-in-paraview).

## Studio CAD run records

A Studio CAD run record (`cad-steady-heat-v3`, `cad-transient-heat-v1`, `cad-electric-v1`,
`cad-joule-v1` or `cad-structural-v1`) carries its own mesh and fields, so it is exported from the
record rather than from a `fields.npz`.

`simcase.export` writes, from a record loaded as a dict (`record`):

- `export_cad_record(record, "run.vtu")`: one VTU, for a record without saved times;
- `export_cad_record(record, "run.vtu", time_index=2)`: for a transient record, the VTU of saved time 2;
- `export_cad_record(record, "series.zip")`: for a transient record, every saved time in one ZIP;
- `export_cad_time_series(record, "series", name="heat")`: for a transient record, `heat_<k>.vtu` per
  saved time and `heat.pvd`;
- `write_cad_msh(record, "run.msh")`: the mesh as Gmsh MSH 4.1 (`meshine.write_msh`).
- `export_cad_xdmf(record, "run.xdmf")`: every saved time (or one step) in one XDMF file; Studio's
  server does not serve it ([XDMF](../packages/simcase/overview.md#xdmf-and-abaqus-and-nastran-meshes)).

These write the bytes Studio's server exports answer. A transient record takes `time_index` 0 to its
number of saved times minus 1 and, without one, writes the ZIP of `fields_<k>.vtu` and `fields.pvd`
(the files `export_cad_time_series` writes with `name="fields"`); a record without saved times takes
only -1. Another index raises `export.Refused` with `code` `CAD_SCHEMA`.

The VTU holds tetrahedra on the record's nodes in metres, the integer cell data `regions` (each
tetrahedron's index into the record's `field.region_names`) and, as the record holds them, the point
data `temperature` (K), `electric_potential` (V; NaN at nodes only an insulator holds) and
`displacement` (m) and the cell data `current_density` (A/m^2), `von_mises_stress` (Pa) and
`principal_stress_1`, `_2` and `_3` (Pa, the principal stresses in decreasing order), with the
same FieldData `units` and `conventions` as the other layouts. The MSH has one volume physical group
per body, named by its ID, and one surface physical group per exposed face the record shows, named by
its face reference; `gmshio.read_msh` and Gmsh read it. The mesh is the record's split mesh: a
separated contact keeps two nodes at one point. Nothing is overwritten.

## Check export support before choosing the viewer

| Saved layout family | VTU / PVD |
|---|---|
| Rectangular steady heat, Dirichlet/insulated | VTU |
| Rectangular steady heat with flux/convection (`thermal2d-p1-node-cell-boundary-v3`), including its load arrays | VTU |
| Steady material-region heat (`thermal2d-p1-node-cell-regions-v2`, axisymmetric `thermal-axisymmetric-p1-node-cell-regions-v2`), including its flux/convection fields | VTU |
| Rectangular or region transient heat | VTU for one time, PVD for all stored times |
| Rectangular transient heat with flux/convection (`thermal2d-transient-p1-node-cell-boundary-v2`), including its two per-step load arrays | VTU for one time, PVD for all stored times |
| Heat, electric, Joule, mechanics, waveguide-mode and cavity layouts saved before format 0.3 (`RETIRED_LAYOUTS`, such as `thermal2d-p1-node-cell-regions-v1`, `electric-joule2d-p1-v1`, `mechanics2d-p1-v1`, `em-modes2d-p1-node-centroid-v1` or `cavity3d-edge-v1`) | Refused by name; re-create the document in format 0.3 and run it again |
| Vacuum PEC cavity (`cavity3d-edge-v2`) | VTU, `node_coordinates` in metres |
| Electric conduction and Joule heating (`electric-joule2d-p1-v2`; regions `electric2d-p1-node-cell-regions-v2`, `electric-joule2d-p1-node-cell-regions-v2`, `electric-joule2d-temperature-p1-node-cell-regions-v2`) | VTU |
| Rectangular elasticity and thermoelasticity (`mechanics2d-p1-v2`, `thermoelastic2d-p1-v2`), strain and stress as named component scalars | VTU |
| Region elasticity and thermoelasticity (`mechanics2d-p1-regions-v2`, `thermoelastic2d-p1-regions-v2`) | Not exported yet (refused as an unsupported layout); read `fields.npz` |
| Steady heat on a 3D component (`thermal.steady3d`, `thermal3d-p1-node-tet-regions-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/thermal_steady3d.md#results)) |
| Steady electric conduction on a 3D component (`electric.steady3d`, `electric3d-p1-node-tet-regions-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/electric_steady3d.md#results)) |
| Steady Joule heating on a 3D component (`joule.steady3d`, `joule3d-p1-node-tet-regions-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/joule_steady3d.md#results)) |
| Transient heat on a 3D component (`thermal.transient3d`, `thermal3d-transient-p1-node-tet-regions-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/thermal_transient3d.md#results)) |
| Natural frequencies of a supported 3D component (`mechanics.modes3d`, `modes3d-p1-node-regions-v1`, `modes3d-p2-node-regions-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/mechanics_modes3d.md#results)) |
| Linear buckling of a supported 3D component (`mechanics.buckling3d`, `buckling3d-p1-node-regions-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/mechanics_buckling3d.md#results)) |
| Harmonic response of a supported 3D component (`mechanics.harmonic3d`, `harmonic3d-p1-node-tet-regions-v1`, `harmonic3d-p2-node-tet-regions-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/mechanics_harmonic3d.md#results)) |
| Vibro-acoustic response of a 3D component (`mechanics.vibroacoustic3d`, `vibroacoustic3d-p1-node-tet-regions-v1`, `vibroacoustic3d-p2-node-tet-regions-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/mechanics_vibroacoustic3d.md#results)) |
| Solid in an unbounded fluid (`mechanics.vibroacoustic_exterior3d`, `vibroacoustic-exterior3d-p1-node-tet-regions-v1`, `vibroacoustic-exterior3d-p2-node-tet-regions-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/mechanics_vibroacoustic_exterior3d.md#results)) |
| Acoustic pressure of a 3D fluid (`acoustics.pressure3d`, `acoustics-pressure3d-p1-node-tet-regions-v1`) | [ParaView](../packages/simcase/overview.md#viewing-in-paraview), or read `fields.npz` ([its arrays](../packages/simcase/acoustics3d.md#results)) |
| Acoustic modes of a 3D fluid (`acoustics.modes3d`, `acoustics-modes3d-p1-node-tet-regions-v1`) | [ParaView](../packages/simcase/overview.md#viewing-in-paraview), or read `fields.npz` ([its arrays](../packages/simcase/acoustics3d.md#results)) |
| Transient response of a supported 3D component (`mechanics.transient3d`, `transient3d-p1-node-tet-regions-v1`, `transient3d-p2-node-tet-regions-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/mechanics_transient3d.md#results)) |
| Static piezoelectricity of a supported 3D component (`piezoelectric.static3d`, `piezoelectric3d-p1-node-tet-regions-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/piezoelectric_static3d.md#results)) |
| Static stress under loads on a 3D component (`mechanics.elasticity3d`, `elasticity3d-p1-node-tet-regions-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/mechanics_elasticity3d.md#results)) |
| Steady heat, then thermal stress, on a 3D component (`mechanics.thermoelastic3d`, `thermoelastic3d-p1-node-tet-regions-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/mechanics_thermoelastic3d.md#results)) |
| Thermal stress at a coupled temperature, in a multiphysics document (`mechanics.thermoelastic3d`, `thermoelastic3d-coupled-p1-node-tet-regions-v1`, or `thermoelastic3d-coupled-p2-node-tet-regions-v1` at `element_order` 2) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([the chain on a 3D component](../packages/simcase/multiphysics_document.md#the-same-chain-on-a-3d-component)) |
| Transient Joule heating on a 3D component (`joule.transient3d`, `joule3d-p1-node-tet-regions-history-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/joule_transient3d.md#results)) |
| Thermoelectric device on a 3D component (`thermoelectric.steady3d`, `thermoelectric3d-p1-node-tet-regions-v1`; `thermoelectric.transient3d`, `thermoelectric3d-p1-node-tet-regions-history-v1`) | Not exported yet (refused as an unsupported layout); read `fields.npz` ([its arrays](../packages/simcase/thermoelectric3d.md#results)) |
| Cavity with materials and lossy walls (`cavity3d-edge-complex-v2`) | VTU, complex fields as `_real`/`_imag` pairs under exp(−iωt) |
| Waveguide modes (`em.modes2d`, `em-modes2d-p1-node-centroid-v2`) | VTU for a single point, PVD for a sweep (`export_sweep`); `node_coordinates` in metres, complex modes as `_real`/`_imag` pairs under exp(−iωt); subspace sweeps (`em-modes2d-subspace-raw-v2`) and results saved without `field_layout` refused |

The region path and rectangle boundary-v3 path have different layouts despite
similar physical conditions. Unsupported export does not mean the solver failed.
See [region export](../packages/simcase/thermal_regions2d.md#vtu-and-pvd-export)
and [result reliability](index.md) for exact scope and interpretation.
