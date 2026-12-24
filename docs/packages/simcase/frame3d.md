# 3D frames (`mechanics.frame3d`, `mechanics.frame_modes3d`, `mechanics.frame_buckling3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/frame3d.md)

[Documentation home](../../README.md)

Three document types write a 3D frame of straight members as JSON and solve it with
[galerkin.frame3d](../galerkin/frame3d.md), without Python:

| Type | Engine | Study |
|---|---|---|
| `mechanics.frame3d` | `solve_frame_3d` | linear statics |
| `mechanics.frame_modes3d` | `solve_frame_modes_3d` | natural frequencies |
| `mechanics.frame_buckling3d` | `solve_frame_buckling_3d` | linear buckling about the static state of the loads |

A frame has no meshed regions. Its geometry is a `geometry.frame` block of named nodes, named cross-sections and
named members; the other geometry forms (a rectangle, regions, version 1 components, a machine block) are not read
by these types, and the other types refuse a frame block (`E-CONTRACT` at `geometry.frame`), except
[large-displacement frames](frame_large_displacement3d.md) (`mechanics.frame_large_displacement3d`), which read the
same block. Studio's **3D frames**
page opens, edits and runs them ([3D frames in the workspace](workspace.md#3d-frames)); `simcase.run` and the
command line run them without it.

```json
{
  "openphysics": "0.3",
  "name": "frame_portal_lateral_load",
  "geometry": {
    "frame": {
      "version": 1,
      "length_unit": "m",
      "nodes": {"A": [0, 0, 0], "B": [0, 0, 4], "C": [6, 0, 4], "D": [6, 0, 0]},
      "sections": {
        "column": {"shape": "i", "height": "300 mm", "flange_width": "150 mm",
                   "flange_thickness": "10.7 mm", "web_thickness": "7.1 mm"},
        "beam": {"shape": "rectangle", "width": "200 mm", "height": "400 mm"}
      },
      "members": {
        "left": {"start": "A", "end": "B", "section": "column", "material": "physmat:structural_steel",
                 "orientation": [0, 1, 0]},
        "top": {"start": "B", "end": "C", "section": "beam", "material": "physmat:structural_steel",
                "orientation": [0, 1, 0]},
        "right": {"start": "D", "end": "C", "section": "column", "material": "physmat:structural_steel",
                  "orientation": [0, 1, 0]}
      }
    }
  },
  "physics": {
    "frame": {
      "type": "mechanics.frame3d",
      "held": {"A": ["ux", "uy", "uz", "rx", "rz"], "D": ["ux", "uy", "uz", "rx", "rz"]},
      "nodal_loads": [{"node": "B", "force": ["10 kN", "0 kN", "0 kN"]},
                      {"node": "C", "force": ["10 kN", "0 kN", "0 kN"]}]
    }
  }
}
```

This is `examples/simcase/frame_portal_lateral_load.json`, a portal in the x–z plane with hinged bases under a
lateral load H = 20 kN, split as H/2 at each top corner.

**What `held` holds.** Each node lists what it holds at zero:
- `["clamped"]` holds all six components: ux, uy, uz, rx, ry and rz;
- `["pinned"]` holds the three translations ux, uy and uz, so the node can still turn about every axis;
- a list of components holds exactly those.

The portal's bases hold `["ux", "uy", "uz", "rx", "rz"]`, a hinge about y only. With `["pinned"]` alone the whole
plane frame would turn about the line A–D (a mechanism, refused by the engine with the free motions named).

The other examples:
- `frame_cantilever_tip_load.json`: a cantilever with a tip load;
- `frame_column_buckling.json`: a pinned column in 32 parts, Euler's load with Engesser's shear correction;
- `frame_beam_modes.json`: the natural frequencies of a pinned–pinned beam of `physmat:structural_steel`.

```python
from simcase import Document, run
portal = run(Document.load("frame_portal_lateral_load.json"))
portal.solved                       # galerkin's FrameResult
portal.arrays()["bending_moment"]   # (M, S, 2) N m, (My, Mz) in each member's local axes
portal.summary()["end_forces"]["left"]["end"]
```

## The frame block

| Key | Meaning |
|---|---|
| `version` | 1 |
| `length_unit` | the unit of the node coordinates, as in every geometry block |
| `nodes` | `{name: [x, y, z]}`, bare numbers in `length_unit`; at least two, no two at one position, every one used by a member; a name may not contain `#`. Each number is stored on the picometre grid; when numbers move by 1e-3 pm or more, a frame document gives one `W-PM-ROUNDING`, with their count and the largest move at its path (one warning per number buried the others) |
| `sections` | `{name: {"shape": ..., ...}}`, see below |
| `members` | `{name: {...}}`, see below |
| `subdivision_count` | each member is split into this many equal galerkin members (absent 1); required for modes and buckling, which converge with it |

**Sections.** Every dimension is a quantity with its unit; `shape` chooses the galerkin constructor:

| `shape` | Keys |
|---|---|
| `rectangle` | `width` (along local y), `height` (along local z) |
| `circle` | `radius` |
| `tube` | `tube_outer_radius`, `tube_inner_radius` |
| `i` | `height`, `flange_width`, `flange_thickness`, `web_thickness` |
| `general` | `cross_section_area`, `second_moment_of_area` [Iy, Iz], `torsion_constant`, `shear_correction_factor` [κy, κz], optional `section_points` [[y, z], ...] |

A key of another shape is refused naming the shape that takes it (`E-KEY-UNKNOWN`), and a missing key is
`E-KEY-MISSING`. The non-general shapes compute κ from the member material's `poisson_ratio`.

**Members.**

| Key | Meaning |
|---|---|
| `start`, `end` | node names; the local x̂ points from start to end |
| `section` | a section name |
| `material` | a local `materials` record or `physmat:<name>` |
| `orientation` | [x, y, z], dimensionless: its part across the member is the local ŷ; required for a beam, refused for a truss bar |
| `released` | `{"start": [...], "end": [...]}` of `ux`, `rx`, `ry`, `rz` in local axes: a hinge or a sliding end |
| `kind` | `beam` (absent) or `truss` |
| `subdivision_count` | this member's own split |

A split member's interior nodes are named `<member>#1` … `<member>#(n−1)` and follow the document nodes in the
result arrays; its releases go on its first part's start and its last part's end. A node that lies on a member it
is not an end of is reported, not refused: `W-NODE-ON-MEMBER` names the node and the member (the member does not
connect to it and passes it no force). A node counts as on a member within a tenth of the cross-section's smallest
dimension (at most a thousandth of the member's length), so rounded coordinates are caught. To join them, end the member at the node and start another there; where two
members only cross, accept the warning.

## Materials

The types read `youngs_modulus`, `poisson_ratio`, `shear_modulus`, `mass_density` and
`linear_expansion_coefficient`, from a local record or from physmat by name (`physmat:structural_steel`,
`physmat:aluminum_6061_t6`, ...: physmat's constants for E, ν, the density and the thermal expansion).
- G is `shear_modulus` when the record gives it, else E/(2(1 + ν)).
- A beam needs G or ν; a non-general section needs ν; a truss bar needs E only.
- `mass_density` is needed by modes and by gravity, `linear_expansion_coefficient` by a temperature load.
- A missing property is refused at the member's `material` path (`E-PROPERTY-MISSING`), and a property given as a
  model or table is refused (a member takes one constant).
- `shear_modulus` is read by these three types only; other types refuse it by name.

## The physics entry

| Key | Types | Meaning |
|---|---|---|
| `accept` | all | `{"W-NODE-ON-MEMBER": "reason"}`: acknowledges a warning of [this page](#what-a-run-says-about-its-own-answer): `W-NODE-ON-MEMBER`, `W-FRAME-SUBDIVISION` or `W-SMALL-STRAIN` |
| `held` | all | `{node: ["clamped"] or ["pinned"] or components}`, held at zero |
| `springs` | all | `{node: {"uz": "5 kN/mm", "ry": "2 kN m"}}`: elastic supports in global axes (translational N/m, rotational N m per radian); refused on a held or prescribed component |
| `prescribed` | static, buckling | `{node: {"uz": "2 mm", "ry": "0.01 rad"}}` |
| `nodal_loads` | static, buckling | `[{"node": n, "force": [..], "moment": [..]}]` in global axes; one entry per node |
| `member_loads` | static, buckling | a list of loads on members, each in `axes` `"global"` (absent) or `"local"`: a line or temperature load `{"member": m, "line_force_density": [..], "temperature_change": ΔT, "temperature_gradient": [dT/dy, dT/dz]}`; a linear or partial line load `{"member": m, "from": d₁, "to": d₂, "line_force_density": [..], "line_force_density_end": [..]}` (without `from` and `to` along the whole member; without `line_force_density_end` uniform); a point load `{"member": m, "distance": d, "force": [..], "moment": [..]}` with 0 < d < L. Distances are lengths from the member's start. Loads on one member add up |
| `gravitational_acceleration` | static, buckling | [x, y, z]: ρ A g per member in global axes |
| `station_count` | static | the points along each galerkin member where results are reported (absent 11) |
| `mode_count` | modes, buckling | required |
| `torsional_buckling` | buckling | the axial-force torsion term (absent `true`) |
| `accept` | buckling | `{"W-BENDING-BUCKLING": "reason"}`: acknowledges the warning below |

Vectors are lists of quantity strings (`["10 kN", "0 kN", "0 kN"]`) or tagged arrays
(`{"values": [10, 0, 0], "unit": "kN"}`).
- A local line load is turned into global axes with the member's own axes (`galerkin.frame3d.member_axes`), so
  local loads, global loads and gravity may act on one member together.
- A truss bar takes no transverse line force, so its own weight is put at its two end nodes, ρ A g L/2 each.
- On a member split into parts, a point load goes into the part it falls in, or onto the interior node it falls on,
  and a partial or linear load is cut at the parts' ends with its values interpolated there.
- Natural frequencies take no loads.
- A buckling document needs at least one load, and the engine refuses loads that put no member in compression.
- **Buckling follows the axial forces only.** A frame that its loads bend or twist can buckle sideways with twist at a
  much lower load, and the solve leaves that out
  ([what is left out](../galerkin/frame3d.md#model)). An L-shaped strip of a published problem buckles at 0.680 N where this document
  gives 1.648 N. Where the moments could change the load factor by more than about 1 %, the run warns
  `W-BENDING-BUCKLING` (acknowledge it with `"accept": {"W-BENDING-BUCKLING": "reason"}` in the physics entry), and a
  refusal such as "nothing to buckle" says that the loads need not be safe. For such a frame use
  [`mechanics.buckling3d`](mechanics_buckling3d.md) on the solid shape, which has these terms.

## Results

The result formats are `mechanics.frame3d-result-v1`, `mechanics.frame_modes3d-result-v1` and
`mechanics.frame_buckling3d-result-v1`, all with the layout `frame3d-member-v1`. A run saves `summary.json`,
`fields.npz`, `model.json` and `log.txt`. N counts the nodes (document nodes first), M the galerkin members and S
the stations.

| Array | Shape | Meaning |
|---|---|---|
| `node_coordinates` | (N, 3) | m |
| `member_connectivity`, `member_of_element` | (M, 2), (M,) | node indices; the document member of each galerkin member |
| `frame_transform` | (M, 3, 3) | rows x̂, ŷ, ẑ of each member |
| `displacement`, `rotation` | (N, 3) | global axes |
| `position` | (M, S) | the stations' distance from the galerkin member's start |
| `station_displacement`, `station_rotation` | (M, S, 3) | the element's exact field at the stations, global axes |
| `normal_force`, `shear_force`, `torsional_moment`, `bending_moment` | (M, S), (M, S, 2), (M, S), (M, S, 2) | local axes, on the +x̂ face |
| `normal_stress`, `section_point_offsets` | (ΣP, S), (M + 1,) | σ at the section points of each member (rows `offsets[m]:offsets[m+1]`) |
| `reaction_force`, `reaction_moment`, `applied_force`, `applied_moment`, `spring_force`, `spring_moment` | (N, 3) | global axes |

Modes save `frequency`, `mode_displacement`, `mode_rotation`, `modal_mass` and `torsion_energy_fraction`. Buckling
saves `load_factor`, `buckling_displacement`, `buckling_rotation`, `torsion_energy_fraction` and the prestress
`normal_force`.

**The summary** of a static run holds:
- `strain_energy`;
- `maximum_displacement`, the largest |u| at the nodes **and stations**, with where it is. Displacements at the
  nodes alone miss the deflection inside a member: a simply supported member under a uniform load has zero nodal
  deflection;
- `end_forces`: N, Vy, Vz, T, My and Mz at the start and end of every document member, local axes;
- `maximum_normal_stress` per member whose section has section points: the exact largest |σ| along the member (at
  its ends or at the vertex of σ's quadratic, not only at the stations), with its position and section point.
  `maximum_normal_stress_not_available` lists the members without points (a general section without
  `section_points`);
- `reactions` at the held and prescribed nodes, and `springs`, the spring forces and moments, by node name;
- `equilibrium_residual`: |Σ applied + Σ reactions + Σ springs + Σ member loads| over the sum of their magnitudes,
  for forces and for moments about the origin.

Modes and buckling list the frequencies, modal masses or load factors and `torsion_energy_fraction`.

**Refusals of the engine** are passed on with galerkin's reason, as `E-CONTRACT` at the document path of the
member or node they name. Every member and node index in the text is followed by its document name, for example
"member 0 (m): orientation is parallel to the member" or "node 1 (tip)". A mechanism lists its free motions.

## What a run says about its own answer

Two warnings are raised after the solve. Neither changes a result; `--strict` stops at them and `accept` lets them
through.

**`W-FRAME-SUBDIVISION`** (modes, buckling): a frequency or load factor that falls by more than 2 % when every beam
is split in two again. The message names the modes and gives a `subdivision_count` that is enough (further halving
changes no value by 1 % or more). Without `subdivision_count` high enough the values are too high, never too low.
A closed-form estimate on each member skips the second solve where the split is clearly enough. In 200 random single
members, 200 frames and 100 buckling documents no value more than 5 % off went unnamed, no document within 1 % was
warned about, and the largest error without a warning was 2.6 %; in a lattice of thick posts and thin rails a review found
3.6 %. Truss bars are not split, and their own bending is
not part of the model.

**`W-SMALL-STRAIN`** (static): the code that every linear mechanics document uses when its
[theory does not hold](mechanics_elasticity3d.md#small-strain-theory), with a test of its own for frames. The solve is linear, so it is right only while the deflections are small.
After it a cheap test looks at the rotations, the work of the axial forces on them and the margin to buckling, sideways
buckling of a member bent about its stronger axis included; if that does not settle it, the frame is solved again with
8 or more parts per member and equilibrium on the deformed members (large rotations, small strains, loads that keep
their directions). Reported are:

- a largest displacement that this changes by more than 2.5 %;
- a displacement that this changes, in any direction, by more than 10 % of the largest one: a bent or turned member draws
  its ends in, which the linear answer leaves out (a limit chosen after a review; an end moment that turns a cantilever by
  0.3 rad reaches it while the deflection is still right within 1 %);
- a force or moment that moves a support (`prescribed`) changed by more than 2.5 %;
- a member whose own deflection, across it or its bow from the line between its ends, is more than 5 % off, however far the
  rest of the frame moves;
- a member whose largest bending moment is more than 10 % too small, when the stress that it lacks is more than 5 % of the
  member's largest normal stress ([below](#moments-of-members-in-compression));
- no equilibrium near the linear answer, an unstable one, or loads above the linear buckling load. From 0.9 of that load on, a warning says that buckling is near.

Linear errors for scale:

| Case | 1 % off | 5 % off |
|---|---|---|
| cantilever, end force P | P L²/(E I) = 0.3 | 0.7 |
| beam or column with an axial force of r times its buckling load | r = 0.01 | 0.05 |
| beam between ends that cannot pull in | deflection 0.2 times the radius of gyration | 0.5 times |

Against an elastica solved apart, 600 random cantilevers, beams and columns gave no miss above 5 %.

- **Registered criterion not met:** at most 1 % of the documents whose deflection is right within 1 % were to be warned about; 2 of 114 (1.8 %) are. One is
  the limit on a drawn-in end, added after a review, and one a column above the buckling load of its weak axis, which the plane reference does not see.

What it leaves out:

- torsional buckling, plasticity and warping: without warping, sideways buckling of an open section (I) comes at a lower
  load than it really does, so such a warning may be early;
- a member's deflection below a thousandth of the largest displacement (its bow between the ends: a hundredth) or, unless it
  is the frame's largest or the member carries more than 0.3 of its own buckling load π² E I/L², below 1/1000 of the member's length. This limit and the 5 % for one member were chosen after the
  check had been seen to warn about single columns of ordinary buildings, and the 0.3 after a review;
- a moment that the axial forces make smaller (tension), so that the linear one is on the safe side;
- reactions of supports that do not move, and the static state of a buckling document.

The second solve takes longer than the linear one: 2.2 s against 0.2 s for 576 members, about 10 s against 0.6 s for 2,250
heavily loaded ones. A frame of more than 10,000 unknowns above its buckling load is warned about after the first attempt. The summary gives its time as `timing.wall_time.checks`. A frame whose finer split would pass
20,000 galerkin members is checked with its own split; one that has more itself only gets a notice.

### Moments of members in compression

An axial force N times the deflection adds to a column's moment, by about 1/(1 − N/P) for a load N of a buckling load P. A slender
column can hardly bow, so that no deflection is reported, and still have a moment a third too small. The check takes the axial forces of
the linear answer, lets the nodes move under their stiffness (the sway of a frame), and adds N times the distance from the line between a
member's ends. It is one more solve, and none for a frame that is stable under 20 times its loads.

- **How well it does:** against exact beam-columns solved apart, in 900 random documents with a slender column beside a much softer
  cantilever, none of the 121 whose moment was more than 15 % too small was passed over and none of the 443 within 5 % was reported; the
  number in the message was within 0.9 percentage points of the exact one. The deflection rules alone had passed over 7 of 37.
- **Registered criterion not met:** no miss at all was asked for in 600 single beams and columns as well; 4 of 261 were missed. In all four the linear moment of
  a part of the beam is exactly zero and the right one is below 1 % of the moment next to it.
- **What it is not:** a design check. Codes ask for the imperfection of the member too, which is not in the model.

## Validation

`tests/simcase/test_mechanics_frame.py` holds the gates registered before the implementation:

| Gate | Check | Bound | Measured |
|---|---|---|---|
| I1 | every array of each example against a direct `galerkin.frame3d` call built in the test | SHA-256 equal | equal (4 examples) |
| I1b | a local line load against the engine's own local-axes call | 1e-12 | 2.5e-13 |
| I2 | the portal in mm, kN and GPa against SI | 1e-12 | 0 (bitwise) |
| I3 | `physmat:structural_steel` against a local record of its numbers | bitwise | equal |
| E1 | cantilever tip deflection PL³/3EI + PL/κGA, tip rotation, root moment, reaction; both planes, 1 and 4 parts | 1e-10 | met |
| E2 | portal: base reactions H/2 and ±Hh/L, corner moments Hh/2, sway against the unit-load integral with bending, axial and shear terms | 1e-10 | met |
| E3 | self weight wL⁴/8EI + wL²/2κGA | 1e-10 | met |
| E4 | equilibrium residual of the examples and of a document mixing nodal, local, global and gravity loads and a truss bar | 1e-10 | ≤ 5.4e-14 |
| E5 | column at 32 parts against Engesser's P_E/(1 + P_E/κGA) | 1e-5 | met |
| E6 | pinned–pinned frequencies at 32 parts against `refsol.beams` | 1e-5 | met |
| D1, D4 | the summary's largest displacement 5wL⁴/384EI + wL²/8κGA and largest stress (wL²/8) c/I | 1e-10, 1e-12 | met |

The refusals (`R`) and the node-on-member item (`R2`) are tested with their codes and paths.
`tests/simcase/test_mechanics_frame_loads.py` checks the loads inside members and the springs: the document equals
the engine call (SHA-256 of every array), the same frame in mm and kN (1e-12), a split member with a load on an
interior node against one member (1e-10), the equilibrium residual (1e-10), modes with springs, and 12 refusals.
