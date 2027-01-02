# A wheel from one sector (`mechanics.cyclic_modes3d`, `mechanics.cyclic_elasticity3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_cyclic3d.md)

[Documentation home](../../README.md)

`mechanics.cyclic_modes3d` finds the natural frequencies of a body made of N equal sectors around an axis, such as a bladed
disc, from the mesh of one sector: at rest or at a list of speeds, under loads and a temperature rise that repeat in every
sector. [`mechanics.cyclic_elasticity3d`](#static-loads) finds the static displacement and stress of such a body, also under loads that differ between the
sectors. The symmetry costs no accuracy: the result is that of the whole wheel meshed with N copies of the sector.
[`galerkin.cyclic_symmetry3d`](../galerkin/cyclic_symmetry3d.md) holds the method and its limits. Studio does not open these
types.

The example [`cyclic_fan_modes.json`](../../../examples/simcase/cyclic_fan_modes.json) is one ninth of a fan, a hub with a
blade on it that starts 4 mm above the lower face:

```json
{
  "openphysics": "0.3",
  "name": "Fan of nine blades from one sector, at rest and spinning",
  "geometry": {"version": 1, "components": {
    "plan": {
      "dimension": "2d", "depth": null, "length_unit": "mm",
      "domain": {"xmin": -10, "xmax": 110, "ymin": -10, "ymax": 110},
      "background": {"material": null},
      "features": [
        {"name": "hub", "type": "polygon", "material": "steel",
         "points": [[15.320889, 12.855752], [18.793852, 6.840403], [20.0, 0.0], [50.0, 0.0], [46.984631, 17.101007], [38.302222, 32.13938]],
         "edges": ["bore1", "bore2", "start", "rim1", "rim2", "end"]},
        {"name": "blade", "type": "polygon", "material": "steel",
         "points": [[43.312228, 12.571829], [94.995323, 31.382936], [92.943202, 37.021092], [41.260108, 18.209984]]}],
      "boundary_tags": [{"tag": "bore", "select": {"boundary": {"any": ["hub.bore1", "hub.bore2"]}}}]},
    "sector": {
      "dimension": "3d", "length_unit": "mm",
      "domain": {"xmin": -10, "xmax": 110, "ymin": -10, "ymax": 110, "zmin": 0, "zmax": 14},
      "background": {"material": null},
      "features": [{"name": "sector", "type": "layers", "z0": 0, "layers": [
        {"name": "foot", "thickness": 4, "footprint": "plan", "map": {"hub": "steel", "blade": null}},
        {"name": "blades", "thickness": 10, "footprint": "plan", "map": {"hub": "steel", "blade": "steel"}}]}]}}},
  "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
  "physics": {"fan": {
    "type": "mechanics.cyclic_modes3d",
    "sector_count": 9,
    "rotation_axis": [0, 0, 1],
    "position": ["0 mm", "0 mm", "0 mm"],
    "supports": {"bore": "fixed"},
    "angular_velocity": {"unit": "rpm", "values": [0, 6000, 12000]},
    "mode_shape_speed": "12000 rpm",
    "mode_count": 3,
    "element_order": 2}},
  "mesh": {"element_size": "10 mm"}
}
```

```sh
python -m simcase run examples/simcase/cyclic_fan_modes.json -o fan
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/cyclic_fan_modes.json"))
result.frequency[2, 1]        # Hz at 12000 rpm in harmonic index 1: 1825.0, 2538.1, 9319.2
wheel = result.wheel()        # the merged mesh of all nine sectors and its real modes
```

The run warns `W-CORIOLIS-LEFT-OUT`: at 12000 rpm the Coriolis force, which is not in these frequencies, may change them by
about 5 % ([below](#speed-and-the-coriolis-force)). Its 10 mm mesh is chosen for a short run.
[`cyclic_heated_ring_modes.json`](../../../examples/simcase/cyclic_heated_ring_modes.json) is a 3 mm ring held at its rim; a
rise of 30 K lowers its lowest frequency from 846 Hz to 700 Hz, and between 80 K and 100 K it buckles, which the run refuses.

## The sector

The geometry block has two components: a `2d` footprint of the sector, seen along the axis, and a `3d` component with one
`layers` feature that names the footprint in every layer. The `map` of a layer says which regions are solid at that height
and of what, so a thick hub, a thin web, a rim and blades of other heights and materials are possible.

**You do not name the cut faces.** Seen from the axis the solid must fill 360/`sector_count` degrees between two planes through
the axis. The run finds them: `cut_low` is where the solid starts in the sense of `rotation_axis`, `cut_high` where it ends. It
meshes both alike. `cut` in the summary gives the angle of the start, the joined area and the number of nodes on it; compare
the area with what you expect. The run refuses, with the measured values,

- another angle. The message gives the coordinates that would fit. The angle must agree to 0.00006 degrees, so give coordinates
  with at least seven digits;
- a solid that reaches over a cut plane, or touches one only at points;
- two cut faces that differ in outline, layers or material;
- supports and loads on a cut face.

| Face | Name |
|---|---|
| lower and upper level | `z0`, `z1` |
| levels in between that lie open, as under the blade of the example | `void` |
| sides | the `boundary_tags` of the footprint, or `outer` without one |

**What cannot be built this way:** curved cut faces, so also blades that lean or curve over the plane between two sectors; twisted
or tapered blades and any other shape that is not made of upright layers; sectors from a CAD file. Round sides become polygons: a
`circle` in the footprint is divided by the mesher, but an arc of a `path` cannot end on a cut plane unless it lies along x or y, so
draw the bore and the rim as polygons. For all other sectors use a mesh of your own: [from a file, in the document](mesh_file.md#a-sector-of-a-wheel), or from Python.

### A mesh of your own, from Python

`solve_cyclic_modes_3d` takes any tetrahedral mesh of a sector whose two cut faces have the same nodes and triangles, turned by
360/N degrees. They may be curved. A document can read the same file: [`geometry.mesh_file`](mesh_file.md#a-sector-of-a-wheel). A mesher has to be told so; Gmsh does it with `setPeriodic`. This sector is twisted by 20 degrees:

```python
import math
import gmsh
from galerkin import read_msh
from galerkin.cyclic_symmetry3d import solve_cyclic_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D

count, height, twist = 12, 0.04, math.radians(20)
angle = 2 * math.pi / count
c, s = math.cos(angle), math.sin(angle)
gmsh.initialize()
geo, mesh = gmsh.model.geo, gmsh.model.mesh
centre = geo.addPoint(0, 0, 0)
a, b, d, e = (geo.addPoint(r * math.cos(t), r * math.sin(t), 0, 0.012) for r, t in ((0.05, 0), (0.1, 0), (0.1, angle), (0.05, angle)))
loop = [geo.addLine(a, b), geo.addCircleArc(b, centre, d), geo.addLine(d, e), geo.addCircleArc(e, centre, a)]
foot = geo.addPlaneSurface([geo.addCurveLoop(loop)])
top, body, low, rim, high, bore = (tag for _dim, tag in geo.twist([(2, foot)], 0, 0, 0, 0, 0, height, 0, 0, 1, twist))
geo.synchronize()
mesh.setPeriodic(2, [high], [low], [c, -s, 0, 0, s, c, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1])    # low turned by 360/N gives high
for name, faces in {"low": [low], "high": [high], "bore": [bore], "rest": [foot, top, rim]}.items():
    gmsh.model.addPhysicalGroup(2, faces, name=name)                                     # every outer face needs a name
gmsh.model.addPhysicalGroup(3, [body], name="steel")
mesh.generate(3)
mesh.setOutwardOrientation(body)
gmsh.write("sector.msh")
gmsh.finalize()

sector = QuadraticMesh3D(read_msh("sector.msh"))                                         # metres
modes = solve_cyclic_modes_3d(
    sector, cut_faces=("low", "high"), sector_count=count, rotation_axis=(0, 0, 1), position=(0, 0, 0),
    youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7850.0, mode_count=2,
    prescribed_displacement={(int(n), axis): 0.0 for n in sector.boundary["bore"] for axis in range(3)})
print(modes.frequency)                                                                   # Hz (harmonic index, mode)
```

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | as in [`mechanics.modes3d`](mechanics_modes3d.md); `.linear_expansion_coefficient` with a temperature rise |
| `physics.<name>.sector_count` | required: N, 2 to 2000 |
| `physics.<name>.rotation_axis` | required: `[0, 0, 1]` or `[0, 0, -1]`, the sense of the rotation by the right-hand rule; with a [mesh file](mesh_file.md), any direction |
| `physics.<name>.position` | required: one point on the axis, with units |
| `physics.<name>.supports` | `{face: "fixed" \| "roller"}`, alike in every sector; absent, the wheel is free. A roller needs a face normal to x, y or z |
| `physics.<name>.angular_velocity` | one speed, or `{"unit": "rpm", "values": [...]}` with 1 to 100 different speeds, each at least 0; absent, at rest |
| `physics.<name>.temperature_rise` | one uniform rise in K above the temperature at which the wheel is free of stress |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | static loads as in [`mechanics.prestressed_modes3d`](mechanics_prestressed_modes3d.md). They are given on the drawn sector and **turn with every other**, so a force density across the axis is not gravity |
| `physics.<name>.prestress_supports` | other supports for the static state |
| `physics.<name>.harmonic_indices` | a list of indices from 0 to N/2; absent, all |
| `physics.<name>.mode_count` | required: modes of lowest frequency in each harmonic index, 1 to 100. Rigid motions count and have frequency 0 |
| `physics.<name>.mode_shape_speed` | one of the speeds: the shapes are saved there. With one speed they always are |
| `physics.<name>.element_order` | required: `1` or `2`. Linear tetrahedra lock in bending; use `2` for blades and discs |
| `mesh.element_size` | required. Each layer has at least one cell through its height |

## Harmonic index and nodal diameters

The modes come by harmonic index n, 0 to N/2: neighbouring sectors move alike with a phase of 360·n/N degrees between them. Every index
except 0 and N/2 stands for two modes of the wheel (`multiplicity` 2).

**The index is not the number of nodal diameters.** Index n holds n, N − n, N + n, … diameters
(`possible_nodal_diameters`): in a disc of 3 sectors, modes with 1, 2, 4 and 5 diameters are all in index 1. `nodal_diameters` is the number that
dominates the shape, from the radial, circumferential and axial motion on rings about the axis, with its
`nodal_diameter_share`. Below a share of 0.8 it is `null`. That is the rule for modes of separate blades, as in the fan
of the example, where every blade moves by itself and all numbers are present alike.

## Speed and the Coriolis force

The frequencies are those in the frame that turns with the wheel. They contain the centrifugal stress and the spin softening, **not
the Coriolis force**. For each mode the summary says how much that matters:

- `coriolis_shift`: the change to first order in the speed, for the two waves of a pair. `with_rotation` is the wave whose
  nodal diameters run around the wheel in the sense of the rotation. A mode without one number of diameters has
  `phase_with_rotation` instead: the wave in which each sector follows the one behind it. The saved array always has this order by
  phase; N − n diameters run against it.
- `relative_coriolis_size`: the scale of the terms of second order, neither their value nor a bound.

`W-CORIOLIS-LEFT-OUT` comes when either passes 1 %. Motion along the axis, as in a flat disc, is not affected; motion across it is.
Then use [`mechanics.rotating_modes3d`](mechanics_rotating_modes3d.md) on the whole wheel. That kind also finds critical speeds.

Loads that buckle the wheel in any index have no result; neither has a speed above a critical speed of an index asked for. In a list,
such a speed has `null` rows with the reason, and `W-SPEED-REFUSED` names it; the other speeds keep their results. If no speed has a
result the run is refused. `W-NEAR-BUCKLING` comes when a preload leaves less than 10 % of a mode's elastic stiffness.

## Results

The result format is `mechanics.cyclic_modes3d-result-v1`. `summary.json` has a table `speeds`, in it `harmonic_indices` and in each `modes`.
Each speed is sorted on its own, so **the same place at two speeds need not be the same mode**. `fields.npz` holds the mesh of the
sector and

- `angular_velocity` (speeds,), `harmonic_index` and `multiplicity` (indices,);
- `frequency`, `relative_coriolis_size`, `nodal_diameters`, `nodal_diameter_share` (speeds, indices, modes) and `coriolis_shift`
  (…, 2), nan where there is no value;
- at `mode_shape_speed` the complex `mass_normalized_displacement` (indices, modes, nodes, 3) of the sector, `relative_residual`, and
  the static `displacement` (nodes, 3).

`build_cyclic_sector(document)` gives the mesh, and `solve_cyclic_modes3d(document, mesh)` solves on it with the same bits as `run`.
A mesh of another sector is refused ([what is compared](thermal_steady3d.md#what-is-compared-with-the-document)).

## Static loads

`mechanics.cyclic_elasticity3d` takes the same geometry, `sector_count`, `rotation_axis`, `position`, `traction`, `gauge_pressure`,
`body_force_density`, `element_order` and `mesh`. `angular_velocity` is one speed and adds the centrifugal force; only then is `mass_density` needed.
`supports` is required and must hold the wheel, also against turning about its axis: rollers alone do not. There is no thermal strain.
Two more keys load the sectors differently:

| Key | Meaning |
|---|---|
| `physics.<name>.wheel_traction.<face>` | `{"all": [x, y, z]}`, the same vector on that face of every sector, or `{"0": [x, y, z], "4": …}` by the number of the sector; the others carry nothing |
| `physics.<name>.wheel_body_force_density` | the same for a force density. The weight across the axis is `{"all": ["0 N/m^3", "-77 kN/m^3", "0 N/m^3"]}` for steel |

These vectors are in the fixed axes of the document, while `traction` and `body_force_density` turn from sector to sector. Sector 0 is the one that is drawn, and
the numbers run in the sense of `rotation_axis`. **With `angular_velocity` the wheel loads turn with the wheel.** A force that is fixed in space, such as
the weight, makes a spinning wheel vibrate, which this static result does not cover; the summary says so.

[`cyclic_fan_blade_force.json`](../../../examples/simcase/cyclic_fan_blade_force.json) is the fan at 6000 rpm with a pressure of 200 kPa on one blade:

```json
"physics": {"fan": {
  "type": "mechanics.cyclic_elasticity3d",
  "sector_count": 9,
  "rotation_axis": [0, 0, 1],
  "position": ["0 mm", "0 mm", "0 mm"],
  "supports": {"bore": "fixed"},
  "angular_velocity": "6000 rpm",
  "wheel_traction": {"face": {"0": ["-68 kPa", "188 kPa", "0 kPa"]}},
  "element_order": 2}}
```

The largest displacement, 0.051 mm (0.054 mm on 2.8 mm elements), and the largest von Mises stress, 29.9 MPa, are in sector 0. **That stress has no limit**: it
stands in the sharp corner at the foot of the blade and is 42, 43 and 52 MPa on elements of 5, 3.5 and 2.8 mm. Round the corner, or read the stress along the blade. The stress of ten-node tetrahedra is the mean over the element.

The result format is `mechanics.cyclic_elasticity3d-result-v1`. The arrays have the sector as first axis and are in the axes of the document: `displacement`,
`applied_force`, `reaction_force` (sectors, nodes, 3), `stress` (sectors, tetrahedra, 3, 3) and `von_mises_stress` (sectors, tetrahedra). At a node on the cut both
sectors report the force of the whole wheel, so do not add sectors up; the summary has the sums for the wheel and their moment about the axis. The run refuses more than 50 million
values in these arrays. `simcase.solve_cyclic_elasticity3d(document, mesh)` solves on a mesh of `build_cyclic_sector`.

## Accuracy and cost

Frequencies fall towards the exact ones as the mesh is refined. The cells matter most along the radius: with ten-node tetrahedra, clamped
discs with a radius of 10 to 50 thicknesses and cells of 5 to 20 mm on a radius of 100 mm were 0.2 to 3.5 % too stiff in frequency and up to
6 % off in the buckling temperature. With only three or four cells along the radius the errors were 9 to 22 % and 18 to 46 %, and
**no warning tells**; `cut.cells_along_radius` in the summary counts them. With `element_order: 1` such discs were 2 to 78 times too stiff; `W-P1-LOCKING` came each time.

The example fan with all five indices at one speed, ten-node tetrahedra, one BLAS thread, Linux container; memory is the peak of the process:

| `element_size` | Nodes of the sector | Time | Memory | Lowest frequency, index 0 |
|---|---|---|---|---|
| 10 mm | 590 | 1.1 s | 0.17 GB | 1800 Hz |
| 6 mm | 2,357 | 8.6 s | 0.42 GB | 1770 Hz |
| 4 mm | 4,579 | 43 s | 1.1 GB | 1761 Hz |
| 3 mm | 12,467 | 307 s | 4.4 GB | 1752 Hz |

Without a load the smallest case took 0.7 s instead of 1.1 s. A preload is checked for buckling in every index of the wheel at each speed, also in those not asked for: index 1
alone took 20 s of the 43 s. `harmonic_indices` therefore saves most at rest.

The run refuses more than 15,000 nodes, and combinations of speeds, indices and nodes that would take more than about an hour, before
any solve and with the size that would pass.

## Validation

Criteria fixed on 2026-12-24 before the code; tests in `tests/simcase/test_mechanics_cyclic3d.py` and `test_cyclic_sector.py`. Linux,
Python 3.12.

| Check | Threshold | Measured |
|---|---|---|
| Both examples and three more documents against the direct engine calls | identical arrays | identical |
| 200 random sectors of 2 to 40, with voids, holes, two materials and one to three layers: meshes with matching cut faces | at most 4 refused | none refused |
| Volume of those meshes against the polygons | 1e-9 | 6.4e-11 |
| Three wheels solved whole by `solve_prestressed_modes_3d`, at rest and hot: lowest 12 frequencies | 1e-8 | 1.3e-14 |
| Ring in plane strain, orders 0 to 4, closed form | 1e-2, falling with the mesh | 1.3e-4, falling |
| `nodal_diameters` of a ring in plane strain and of a thin plate, 3, 5 and 48 sectors, against the order whose closed form has that frequency | every mode, share ≥ 0.95 | every mode, share ≥ 0.99 |
| Other units; the sector's mesh turned and moved | 1e-9 | 2.3e-12 |
| `W-CORIOLIS-LEFT-OUT` on 40 random wheels against `solve_rotating_modes_3d` on the whole wheel: silent though a frequency changes by more than 2 % / warned though none changes by 0.3 % | 0 / at most 2 | 0 / 1 |
| `W-NEAR-BUCKLING` on 20 heated discs against a buckling solve of the whole wheel | silent below 0.8 and warned above 0.95 of the critical temperature | silent up to 0.88, warned from 0.92 |
| Held out, run once: 11 sectors with hub, web, rim and titanium blades of three heights, hot: lowest 12 against the whole wheel | 1e-8 | 3.1e-11 |

Static loads (`tests/simcase/test_mechanics_cyclic_static3d.py`):

| Check | Threshold | Measured |
|---|---|---|
| The example and two more documents against the direct engine calls | identical arrays | identical |
| Ring held at its bore under its own spin, plane strain, closed form: displacement of the rim | 1e-2, falling with the mesh | 1.3e-5, falling |
| Weight across the axis: the reaction | 1e-9 of the weight | below it |
| A force on one blade of five against the whole wheel solved by `solve_elasticity_3d`, both element orders | 1e-8 | 5.3e-13 |

- A document that is turned or moved is meshed anew and then differs by its mesh error, up to a few per cent on coarse meshes.
- The registered text said that `coriolis_shift` changes places when `rotation_axis` is reversed. The two values are named by the rotation, so they stay;
  this is what the test checks, to 1e-6.
- On the held-out wheel every mode belonged to separate blades and had no number of nodal diameters, so that part of the check judged nothing. The
  same wheel without blades, tried afterwards, agreed in all 24 modes with the sign changes along its rim.
- Not checked: other platforms, and a measurement on a real wheel.
