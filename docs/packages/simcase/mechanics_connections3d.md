# Bolts, joints, links and springs of a 3D component

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_connections3d.md)

[Documentation home](../../README.md)

Three keys of the physics entry model how parts are held together:

- **`bolts`** tighten a bolt to a force, lock it, and report how its force changes under load.
- **`joints`** report the force between two parts that touch, and warn where they would come apart.
- **`connections`** attach a point to a face with a rigid or distributing **link**, and put forces, **springs** and **point
  masses** on that point: a motor, a rubber mount, a rope.

| | `bolts`, `joints` | `connections` |
|---|---|---|
| [`mechanics.elasticity3d`](mechanics_elasticity3d.md) | yes | links with forces and moments, springs |
| [`mechanics.modes3d`](mechanics_modes3d.md) | refused: preload does not change these frequencies | links, springs, point masses |

Bolts and connections are solved by [`galerkin.structural_connections3d`](../galerkin/structural_connections3d.md).

> **There is no contact.** Regions that touch are bonded and stay bonded, also where real parts would separate. Give a
> `joints` entry for every face that the bolts clamp. The run warns (`W-JOINT-OPENS`) as soon as any point of such a face is in
> tension, and says whether tightening or the loads cause it ([below](#what-the-warning-means)).

## A bolted joint

[`bolted_plates.json`](../../../examples/simcase/bolted_plates.json): two 12 mm steel plates, one bolt tightened to 25 kN, and a
rope that pulls 500 N on a lug. The physics entry:

```json
"load": {
  "type": "mechanics.elasticity3d",
  "accept": {"W-P1-LOCKING": "a coarse mesh that runs in seconds; the page says how far off it is",
             "W-CURVED-VOLUME": "the same coarse mesh: the shank has 1.9 % less section and axial stiffness; its force is prescribed"},
  "supports": {"nut.bottom": "fixed"},
  "bolts": {"m10": {"between": ["shank_low", "shank_high"], "axial_force": "25 kN"}},
  "joints": {"flange": {"between": ["lower", "upper"]}, "head": {"between": ["upper", "head"]},
             "nut": {"between": ["nut", "lower"]}},
  "connections": {"links": {"rope": {
    "type": "distributing", "boundaries": ["lug.x1"], "position": ["30 mm", "0 mm", "20 mm"],
    "force": ["0 N", "0 N", "500 N"]}}}
}
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/bolted_plates.json"))
summary = result.summary()
summary["bolts"]["m10"]["axial_force"]        # {"value": 25044.26..., "unit": "N"}
summary["joints"]["flange"]["opens"]          # False
```

The same document with other forces on the rope:

| Rope | Bolt force | Force between the plates | Largest normal stress there | Warning |
|---:|---:|---:|---:|---|
| 0 N | 25,000 N | −25,000 N | −12.2 MPa | none |
| 500 N | 25,044 N | −24,544 N | −7.5 MPa | none |
| 2,000 N | 25,177 N | −23,177 N | **+62.0 MPa** | `W-JOINT-OPENS`, 10 % of the area; also at the nut, 3 % |

At 2,000 N the plates are still pressed together with 23 kN in total, but one edge would lift. The total alone does not
show it.

### What the warning means

**Where the run warns, the bolt force can be too small.**

- It is nearly right while the loads are small against the tightening.
- When a load pulls on one side, the bolt force itself can be far too small.
- Do not rely on its increase under the loads (`axial_force_change`) in any of these cases.

- **Tightening causes it.** Plates that reach far past the bolt are pulled a little there, even without a load, because they
  are bonded. With plates 36 mm wide instead of 24 mm, 21–32 % of the face is in tension from the 25 kN alone. Real plates
  lift off there.
- **The loads cause it.** Real parts would separate where the loads open the face, and the bolt would take more of the load
  than the run says. Reduce the load, tighten more, or solve the contact.
- **Both.** The message gives the two parts of the area. The one the loads open counts.

How much too small? One joint was compared with a contact solution without friction: two 12 mm plates and an M10 bolt
tightened to 25 kN. This is one joint, not a general limit.

| Load / tightening force | Pulled on both sides | Pulled on one side |
|---:|---:|---:|
| up to 0.1 (plates 36 and 50 mm wide) | up to 0.15 % | up to 0.15 % |
| 0.4 | up to about 1 % | 5.6–13 % |
| 1.0 | 7–10 % | 49–53 % |

The last row on one side is less certain: from 0.6 on, seven of those cases still changed by 1.0–2.6 % of the tightening
force from mesh to mesh. The increase goes wrong much earlier. With 36 mm plates pulled on one side with 0.2 of the tightening
force, the bonded run gives −6 N and contact gives +276 N. Before anything opens the two agree.

Loads near the point of opening can warn on one mesh and not on the next: at 700 N the example warned with 6 and 4 mm
elements and did not with 3 and 2.2 mm. The same holds for a small face such as the nut's: with 4 mm elements 5 % of it is in
tension from tightening alone, with 3 and 2.2 mm none. Try a second mesh before you rely on either.

A bolt that ends up pushing (a negative `axial_force` under the loads) gets the warning `W-BOLT-PUSHES`. A real bolt cannot
push; it would be loose. A bolt with an `axial_force` of 0 gets it as soon as anything presses the parts together, even
their own weight; the message then says that the bolt is not tightened.

### Will the joint slip?

A bonded joint also carries any force along its face; a real one carries it by friction, and beyond that by the shank of the
bolt. The summary gives that force as `shear_force` and its ratio to the force that presses the parts as
`shear_to_normal_ratio`. Loads can also twist the parts against each other: such forces cancel in `shear_force`, and
`twisting_moment` gives their moment about the normal. `required_friction_coefficient` counts both. It is the smallest coefficient
with which friction, at most that times the pressure at each place, can hold the force and the moment together. Without a moment
it is the ratio.

In a document with bolts the run warns with `W-JOINT-SLIPS` when the required coefficient is above the joint's
`friction_coefficient`, or when nothing presses the joint. Without a `friction_coefficient` the limit is 0.2, a usual value of dry
steel that was chosen, not measured; oil or paint can halve it.

The key changes nothing in the solution: friction is not solved. The warning is of the whole face sliding or turning. Part of a face can slip earlier,
where it is pressed less. The pressure is that of the bonded solution; where that pulls, the pressure elsewhere is reduced to the
same total. For two bolts of 10 kN, 60 mm apart, and 100 N m the run gives 0.159; two points give 0.167.

When a link, a support or a third region at the edge of the face leaves the force along the joint unknown, the note
`I-JOINT-UNCHECKED` at that joint says that the slip is not judged, and why.

All three warnings can be acknowledged with `accept`, for example `{"W-JOINT-OPENS": "wide plates, tightening only"}`. That covers
every joint of the document, so read `opened_area_fraction` in the summary afterwards.

### Drawing the bolt

- **Split the shank into two regions** that meet in a plane: here `shank_low` and `shank_high`. The bolt is tightened in that
  plane. Its position along the shank does not matter in a uniform shank.
- **Leave a gap around the shank**: a hole a little wider than the bolt, drawn as a feature with `"material": null` before the
  shank. A region bonded to both halves at the plane would hold them together, and is refused.
- Head, nut and washers touch the plates and are bonded to them.
- Give each part its own region: use box and cylinder features, or two material names. Layers of one material are one
  region.

## Keys

### `bolts`

| Key | Meaning |
|---|---|
| `bolts.<b>.between` | the two regions of the shank; their whole common face is the section |
| `bolts.<b>.axial_force` | the tension the bolt is tightened to, not negative (N) |
| `bolts.<b>.adjustment` | instead of `axial_force`: the length the bolt is shortened by, from an earlier run (m). It can be negative: next to a tight bolt, one with little or no force may need to be lengthened |

With an `axial_force` the run solves twice. **First** it tightens all such bolts together without any load. **Then** it
locks each at the adjustment that took and applies the loads. The fields and the summary are those of the second solve;
`result.tightened` is the first. Without loads one solve is enough. Bolts given by their `adjustment` are locked in both.

The problem is linear, so the order in which bolts are tightened changes nothing. A key for the order (`order`,
`tightening_sequence`) is refused with that sentence.

### `joints`

`joints.<j>.between` names two regions that share a plane face, and `joints.<j>.friction_coefficient` (optional, positive) the friction
that the [warning of a slip](#will-the-joint-slip) is held to. A joint changes no bit of the solution. It works with or
without bolts, and with orthotropic materials when the document has neither bolts nor connections. A document with bolts and
no joints gets the note `I-JOINT-UNCHECKED`, and so does a joint whose [slip cannot be judged](#will-the-joint-slip).

**Faces you did not name.** The run also watches the faces that a bolt clamps and no joint names: those across the bolt's axis
on the way from the parts bonded to one end of its shank to those bonded to the other, such as under the head and the nut.
It warns with `W-JOINT-OPENS` at the bolt and names the two regions, but gives no numbers in the summary. It does not find
conical seats, or a clamped part that no face joins to the rest. Name those faces in `joints`.

### `connections`

| Key | Meaning |
|---|---|
| `links.<l>.type` | `"rigid"`: the faces move as one rigid body with the point. `"distributing"`: the faces stay free to deform and the point follows their average motion |
| `links.<l>.boundaries` | the outer faces, by the names that supports take |
| `links.<l>.position` | the point, `[x, y, z]`; it may lie outside the part |
| `links.<l>.force`, `.moment` | on the point, `[x, y, z]` in N and N m (`mechanics.elasticity3d`) |
| `links.<l>.held` | of a rigid link: the components of the point held at zero, any of `ux`, `uy`, `uz`, `rx`, `ry`, `rz` |
| `springs.<s>.between` | two links, or a link and `"ground"` |
| `springs.<s>.translational_spring_stiffness`, `.rotational_spring_stiffness` | `[x, y, z]` in N/m and N m per radian; 0 leaves a direction free |
| `springs.<s>.position` | where the spring sits; default: midway between the two points, or the link's point for a spring to ground |
| `point_masses.<l>.mass`, `.rotational_inertia` | a rigid body on the point of link `<l>` (`mechanics.modes3d`): kg, and the inertia tensor `{"unit": "kg m^2", "values": [[…], […], […]]}` about the point. Put the point at the centre of mass |

Held points and springs to ground count as supports. When the document has one, `supports` may be empty (`{}`), and
`mechanics.modes3d` needs none. For frequencies, the warning of
[too few elements in bending](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending) measures from them too.

**Which link?** A rigid link stiffens the part where it is attached, a distributing link does not. Use the rigid one for a
stout flange, the distributing one for a load that a soft or unknown part passes on. The galerkin page has the
[definitions](../galerkin/structural_connections3d.md#model).

### The force in the bolts of a bracket

**The reaction of a hole given `"fixed"` is not the force of its bolt.** A fixed hole cannot turn, so its wall takes part of the
moment that real bolts take as a pair of pull and push. The force can come out too small, as below, or too large: an arm
of another shape gave 1.3 times the hand value. Hold each hole by a rigid link at its centre, which leaves the
rotations free, and read `reaction_force` of the link:

```json
"supports": {},
"connections": {"links": {
  "low":  {"type": "rigid", "boundaries": ["low.side"],  "position": ["20 mm", "30 mm", "2 mm"], "held": ["ux", "uy", "uz", "ry"]},
  "high": {"type": "rigid", "boundaries": ["high.side"], "position": ["20 mm", "80 mm", "2 mm"], "held": ["ux", "uy", "uz"]}}}
```

One link also holds the rotation about the line through the two holes, which nothing else stops. A steel plate of 40 × 100 × 4 mm
with these two 6 mm holes along z, and an arm that carries 200 N at 148 mm from the plate's mid-plane, gives:

| | Pull along the bolts | Moment about each hole's centre |
|---|---:|---:|
| both holes `"fixed"` | ±185 N | 23.4 and 3.1 N m |
| rigid links | ±592 N | 0 |
| by hand, 200 N × 148 mm / 50 mm | ±592 N | |

The same holds for `reaction_force_by_support` of the harmonic, transient and plasticity documents. They take no links, so solve
the load as a static one in `mechanics.elasticity3d` for the share of each bolt. Near a resonance the shares differ from the static ones.

`reaction_moment_by_support` in the summary shows what a fixed face takes besides its force
([results](mechanics_elasticity3d.md#results)). Neither run knows that the plate also presses on the wall, which adds to the pull
of a real bolt: see [a bolted joint](#a-bolted-joint).

## A motor on a bracket

[`motor_bracket_modes.json`](../../../examples/simcase/motor_bracket_modes.json) finds the frequencies of a bracket that carries
a 0.8 kg motor, without meshing the motor:

```json
"vibration": {
  "type": "mechanics.modes3d", "supports": {"foot.z0": "fixed"}, "mode_count": 4,
  "accept": {"W-P1-LOCKING": "linear tetrahedra: the first frequency is 13 % above the 410 Hz of ten-node tetrahedra, which element_order 2 gives"},
  "connections": {
    "links": {"motor": {"type": "rigid", "boundaries": ["pad.x1"], "position": ["30 mm", "20 mm", "30 mm"]}},
    "springs": {"stay": {"between": ["motor", "ground"], "position": ["60 mm", "20 mm", "30 mm"],
                         "translational_spring_stiffness": ["0 N/mm", "200 N/mm", "0 N/mm"]}},
    "point_masses": {"motor": {"mass": "0.8 kg", "rotational_inertia": {"unit": "kg m^2",
                               "values": [[0.0002, 0, 0], [0, 0.0003, 0], [0, 0, 0.0003]]}}}}
}
```

It gives 464.8, 924.5, 2769 and 3877 Hz. **These are too high: the first is about 410 Hz.** The linear tetrahedra are too stiff
in the bending of the 6 mm wall, and the run warns with `W-P1-LOCKING`, which the example acknowledges. The wall bends most between the foot and the
pad, so the example draws that part as a box of its own, `root`, and `mesh.controls` gives it 2 mm elements, the rest of the wall 5 mm and the foot 10 mm.
A separate calculation with ten-node tetrahedra (scikit-fem, the same link, mass and spring) gives:

| Element size | This document, first four modes (Hz) | Ten-node tetrahedra (Hz) | The first is too high by |
|---:|---|---|---:|
| **2, 5 and 10 mm (the example)** | 464.8, 924.5, 2769, 3877 | 410.6, 803.2, 2426, 3711 | 13 % |
| 5 mm | 593.8, 1097, 3173, 3989 | 415.9, 821.1, 2498, 3727 | 45 % |
| 2.5 mm | 484.3, 929.5, 2764, 3827 | 410.4, 802.2, 2426, 3702 | 18 % |
| 2 mm | 457.0, 888.9, 2673, 3796 | 409.8, 800.1, 2417, 3699 | 12 % |
| 1.5 mm | 441.2, 858.8, 2593, 3761 | not run | 8 % |

The last column compares with 409.8 Hz. The example takes 1.3 s, the 5 mm run 0.7 s and the 1.5 mm run 14 s. Until 2027-01-02 the example had 5 mm everywhere. **Give `"element_order": 2` instead of a finer mesh.**
On ten-node tetrahedra the same document gives:

| Element size | `element_order: 2`, first four modes (Hz) | Largest distance from 410, 802, 2426, 3702 Hz | Time |
|---:|---|---:|---:|
| 10 mm | 422.7, 838.1, 2574, 3749 | 6.1 % | 0.8 s |
| 5 mm | 415.4, 818.0, 2494, 3726 | 2.8 % | 1.6 s |
| 3 mm | 412.3, 807.5, 2451, 3711 | 1.0 % | 5.6 s |
| 2.5 mm | 410.5, 801.8, 2427, 3702 | 0.1 % | 11 s |

| Kind | Connections | `element_order: 2` with them |
|---|---|---|
| `mechanics.modes3d` | links, springs, point masses | yes |
| `mechanics.elasticity3d` | bolts, joints, links, springs | no: the document refuses it (`E-CONTRACT`). In Python, `galerkin.structural_connections3d.solve_connected_elasticity_3d` takes a `QuadraticMesh3D` |
| every other kind | none: the key is refused | |

At order 2 a rigid link and a support hold every vertex and edge node of their faces. A distributing link that carries a spring or a point mass takes at most
1,000 of these nodes (`E-MESH-COUNT`), a quarter as many triangles as at order 1.

## Results

`fields.npz` gets one more array, `bond_force`: the force of links and bolt sections on each node. With bolts the nodes of a
section are stored twice, once per side, and `result.bonded_mesh` is the mesh without the cut. The summary of
`mechanics.elasticity3d` gets:

| Summary key | Meaning |
|---|---|
| `bolts.<b>.tightened_axial_force` | the bolt force before the loads; null when the document gives the `adjustment` |
| `bolts.<b>.adjustment` | how much the bolt was shortened (positive) |
| `bolts.<b>.axial_force`, `.axial_force_change` | the bolt force under the loads, positive in tension, and its change |
| `joints.<j>.normal_force` | the force between the two regions along the normal, negative when they press on each other |
| `joints.<j>.shear_force`, `.shear_to_normal_ratio` | the size of the force along the face, and its ratio to the pressing force; the ratio is null when nothing presses |
| `joints.<j>.twisting_moment` | the size of the moment of those forces about the normal, through the centre of pressure |
| `joints.<j>.required_friction_coefficient` | the friction coefficient that holds the force and the moment together; null when nothing presses |
| `joints.<j>.maximum_normal_stress` | the largest normal stress of the tetrahedra on either side |
| `joints.<j>.tensile_area_fraction`, `.opens` | the part of the area in tension on either side; `opens` is true when there is any |
| `joints.<j>.tightened_tensile_area_fraction` | the same with the bolts tightened and no load; null without a bolt that gives its `axial_force` |
| `joints.<j>.opened_area_fraction` | the part in tension under the loads that was not in tension before them; null likewise |
| `connections.links.<l>` | `displacement`, `rotation`, the `force` and `moment` the link passes to its faces, and `reaction_force` and `reaction_moment` of the held components; moments are about the point |
| `connections.springs.<s>` | `force` and `moment` on the first of `between`, the moment about the spring's position |

`joints.<j>.normal_force` and `shear_force` are null when a link or a third region acts on a node of the joint's edge, or when supports
reach that edge from both regions (for `normal_force`, supports along the normal): the two sides then share a force that nothing
divides between them. A support that reaches it from one region only leaves both defined, from the other region. The moment and the
required coefficient are null with `shear_force`. The stress and `W-JOINT-OPENS` are still given.
`force_imbalance` counts the forces of links and springs to ground too.

For `mechanics.modes3d` the summary lists the links, springs and masses. `mass_total` is that of the mesh alone.

## Refusals

Everything below is refused before the solve, with the path of the key.

| Refused | Code |
|---|---|
| an unknown region, face or link | `E-SELECTION-UNKNOWN` |
| twice the same region; regions that do not touch, or not in one plane; two bolts or joints between the same regions | `E-CONTRACT` |
| a third region bonded to both halves of a bolt at its section | `E-CONTRACT` |
| both or neither of `axial_force` and `adjustment` | `E-CONTRACT` |
| a negative `axial_force` or stiffness, an inertia no rigid body has | `E-DOMAIN` |
| a support that holds both sides of a section along the bolt | `E-CONTRACT` |
| a rigid link that shares nodes with a support, another rigid link or a bolt section | `E-CONTRACT` |
| `held` on a distributing link; a load on a held component | `E-CONTRACT` |
| anything free to move, with the number of free motions. While a bolt is tightened, a part that only the bolt holds is free to slide along it | `E-CONTRACT` at `supports` |
| orthotropic materials with bolts or connections | `E-CONTRACT` |
| hexahedra (`mesh.element_type`) with any of the three keys | `E-CONTRACT` |
| more than 100,000 displacement unknowns; a spring on a distributing link with more than 1,000 face nodes | `E-MESH-COUNT` |

`simcase.check_elasticity3d` and `check_modes3d` make the same checks except the count of free motions with connections or
during tightening, which only the run makes.

## How accurate is a bolted joint?

**The mesh.** Linear tetrahedra are too stiff in bending, so the plates come out too stiff and the bolt takes too little of the
load. Measured on the published joint below, against ten-node tetrahedra on the same mesh:

| Element size | Tetrahedra | Stiffness of the clamped parts, linear | Ten-node | Linear is too stiff by | Adjustment too small by |
|---:|---:|---:|---:|---:|---:|
| 8 mm | 5,071 | 3.00e7 | 1.93e7 | +55 % | −8.7 % |
| 6 mm | 7,268 | 2.82e7 | 1.90e7 | +48 % | −8.1 % |
| 5 mm | 9,787 | 2.50e7 | 1.84e7 | +35 % | −6.9 % |
| 4 mm | 16,440 | 2.35e7 | 1.83e7 | +28 % | −5.9 % |
| 3 mm | 35,067 | 2.19e7 | not run | | |
| 2.5 mm | 57,007 | 2.08e7 | not run | | |

Stiffnesses are in lbf/in, with the stretch of the shank as meshed taken off. The ten-node values approach the published
1.829e7. A bolt force is set by `axial_force` and is not affected by the mesh; the adjustment and the share of a load that goes
into the bolt are. At 4 mm that share, k_b/(k_b + k_m), comes out as 0.22 instead of 0.27. Refine until it stops changing, or
use `galerkin.structural_connections3d` with ten-node tetrahedra.

**The run says so.** After the solve, documents with bolts or connections get `W-P1-LOCKING` when the stress jumps between
neighbouring tetrahedra ([how](../galerkin/stress_recovery.md)) put the adjustment of the bolts more than 5 % too low, or what the loads
move more than 5 % too low. The message gives both percentages. The two are judged apart, because a bolt's stress is far larger
than that of the loads: judged together, a plate that bent 70 % too little went unnoticed. The energy in springs counts too.

**Frequencies.** `mechanics.modes3d` with `connections` gets the same warning at `mesh.element_size`, from the shape of the body or, when that shows
nothing, from the stress jumps of its modes: when they hold more than 15 % of the energy of a mode, springs included, which is a frequency
about 8 % too high. A body that moves on soft springs without bending does not trigger the second. On 36 documents made to test it
(brackets, blocks, posts, tubes, bodies on springs) against ten-node tetrahedra on the same mesh, all 22 with a frequency more than 10 % too high
warned; 20 of them had not before. Frequencies up to 8 % too high went without a warning, and the stated error can be too small: 14 % for 32 % in a portal frame.
Two bars on springs that do not bend were warned of by their shape, as before. The message advises `element_order` 2, and there the
warning does not come.

- **Registered, not met.** The second judgement was to add at most 10 % to the time of galerkin's solve. It adds 11 % at 5 mm and 15 % at 2 mm on the
  example, about 3 % of the whole 2 mm run.

The bolted example above warns as well: on its 3 mm elements the adjustment is about 6 % and the motion under the rope 21 % too small, and at
1.5 mm the motion is still 9 % too small. It keeps the coarse mesh, which runs in seconds, and acknowledges the warning.

On two sets of 125 random documents, the second not used to choose the limits (thin plates, coarse joint faces, bolts near an edge, remote loads, springs),
against ten-node tetrahedra in CalculiX on one thread:

| | Threshold | First limits (5 and 10 %) | These limits (5 and 5 %), new documents |
|---|---|---|---|
| adjustment more than 5 % too small, silent | 5 % of them, and none above 10 % | 2 of 43, none | 2 of 45, none: met |
| a loaded point moves more than 10 % wrong, silent | 5 % of them, and none above 20 % | 9 of 52, 1 | **registered, not met**: 5 of 59, 3 |
| the percentage named against the true one, median | within 0.3 of it | 0.09 and 0.11 | 0.07 and 0.10: met |
| time of the check over that of the solve, largest | 5 % | 18.5 % | **registered, not met**: 14.9 % (median 1.7 %; at most 0.8 s) |

The limit for the loads was tightened after the first 125. The five that stayed silent move the right amount along the force, within 9 %, and up
to 46 % too little across it: a plate pulled in its plane also bends a little, and the check, which weighs energy, does not see that. Whether good
meshes are left alone could not be judged: only four of the 250 documents were within 2 %.

**The model.** How the bolt's thread is drawn matters more than the mesh. Gluing the end of the shank to the bottom of a hole, instead of drawing a nut or
the engaged thread, made the published joint half as stiff (V1 below): the load enters the iron through a disc as small as the
shank.

## Validation

Criteria were registered before the code. `tests/simcase/test_mechanics_connections3d.py` and
`tests/simcase/test_mechanics_connections3d_published.py` hold them.

| | Check | Threshold | Result |
|---|---|---|---|
| C1 | a bolted document through `simcase.run`, the command line and `solve_elasticity3d`, and one with every connection through `mechanics.modes3d`, against direct engine calls | every array bit for bit | met |
| C2 | documents without these keys: every array of 7 documents before and after | bit for bit | met |
| C3 | the tightened force; the locked state without a load | 1e-9 | met |
| C4 | force and moment balance with a traction, a body force, two links and two springs | 1e-8 | met |
| C5 | bolt and member as parallel springs, ν = 0: adjustment, bolt force and joint force under load | 1e-9 | met |
| C6 | axial frequency of a rod with a tip mass and a spring to ground, three meshes, closed form | order ≥ 1.8, last error ≤ 2e-3 | orders 2.22 and 1.95, last 1.2e-5 |
| C7 | every refusal above | code and path | met |
| C8 | a joint's force against the balance of its part and against galerkin's bonded pair; the warning with and without tension | 1e-8; exact | met |
| Q6 | the bracket at `element_order: 2` against the independent 410, 802, 2426, 3702 Hz (registered 2027-01-02, before the code) | 2 % each | 0.9, 1.1, 1.5, 0.5 % on elements of 3, 4 and 10 mm; 0.1 % at 2.5 mm |
| Q7 | C1 at `element_order: 2`, also on the mesh read back | bit for bit | met |
| Q8 | frequencies and shapes on linear tetrahedra, before and after: three documents, four engine models | bit for bit | met |
| Q10 | no `W-P1-LOCKING` at order 2; `W-P2-THIN-PLATE` as without connections | exact | met |
| Q11 | the bound on a distributing link counts ten-node dofs and refuses before the solve | code and path | met |
| C9 | one document in millimetres and in metres | 1e-9 | met |

**V1, a published joint.** [Sandia report SAND2008-0371](https://www.osti.gov/servlets/purl/929124), Appendix C (example 8-5 of
Shigley's textbook): a 5/8 in-11 bolt clamps a 1/16 in washer and a 5/8 in steel cover to cast iron with 14,400 lbf. The report's
hand calculation gives 6.78e6 lbf/in for the bolt and 1.741e7 (pressure cones) or 1.829e7 lbf/in (fitted to finite elements)
for the clamped parts; the adjustment that follows is 2.951e-3 in.

- **Registered, not met.** With the shank glued to the bottom of a hole 5/16 in deep in the iron, at 6, 4 and 3 mm: the adjustment is
  23.1, 23.5 and 26.4 % too large (limit 10 %), its change grows from mesh to mesh (required: shrinks), and the clamped parts are 45, 46
  and 49 % softer than the nearer published value (limit 25 %).
- **Cause.** The glued end pulls on a disc of the shank's size; the cone formula has the load enter over 1.5 bolt diameters.
  An independent review confirmed it by changing nothing but that end: with a stiff disc of 1.5 diameters, 0.05 in deep, the
  difference from the cone formula goes from −46 % to −4 % (4 mm elements). The depth of the disc matters as much as its
  size: 0.15 in deep gives +46 % (5 mm elements).
- **After that result**, not registered: a through bolt with a rigid nut of 1.5 diameters under a 5/16 in base, the arrangement the
  formula describes. At 6, 4, 3 and 2.5 mm the adjustment is 4.9, 5.8, 4.4 and 3.9 % too small, and the clamped parts are 15, 20, 13
  and 11 % stiffer than the nearer published value. Both are inside the same limits, and the test asserts them for this arrangement.

C6 uses the extrude route, whose meshes are halved exactly. On meshloom's irregular meshes, where halving the element size
multiplies the tetrahedra by about 6 instead of 8, the same case gives 1.42 and 1.60 with a last error of 4.5e-6.

## Limits

- No contact, separation, friction or thread. No stress stiffening: preload does not change a stiffness or a frequency.
- Displacements are small. The run estimates how far large-deformation theory would take the deflection and warns `W-SMALL-STRAIN` above about 10 %, for
  the tightening of the bolts and for what the loads add to the tightened body: a tight bolt can hold a thin part much straighter than linear theory says. Springs are taken as
  linear, along fixed directions ([method and accuracy](../galerkin/large_deflection.md#links-springs-and-bolts)). Frequencies are not judged.
- A bolt keeps its adjustment. Loosening, creep and the preload that heat adds or takes are not modelled.
- Linear tetrahedra only.
- Springs act along x, y and z. A link's point cannot be moved by a given amount.
- Studio's 3D model does not run documents with `bolts` or `connections`. It runs documents with `joints` alone; how it shows
  their results has not been checked. The summary has them.
