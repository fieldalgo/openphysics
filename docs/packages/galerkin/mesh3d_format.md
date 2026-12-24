# Tetrahedral mesh format shared by the 3D solvers

**English** | [한국어](../../locales/ko/pages/packages/galerkin/mesh3d_format.md)

[galerkin overview](overview.md)

The 3D solvers of `galerkin` (`solve_cavity`, `solve_material_cavity`,
`thermal3d.solve_steady_heat_3d`, the P1 and Nédélec assemblies) read one mesh
type, `galerkin.Mesh3D`. Meshes built elsewhere reach it through
`galerkin.from_mesher`, which accepts any object or dict with the fields below.
`gmshio.FemMesh3D` (Gmsh, run as a separate process) and `meshine.TetMesh`
(`meshine.extrude`, pure NumPy) carry exactly these fields; this page is the
normative description of the shape they share. Index arrays are 0-based.

## Fields

| Field | Shape and type | Meaning |
|---|---|---|
| `nodes` | `(N, 3)` float | Coordinates. Units are the caller's; the solvers state theirs (the cavity and heat solvers take metres). |
| `tetrahedra` | `(T, 4)` int | Node ids of each tetrahedron. `Mesh3D` stores them as `tets` and swaps two vertices of any negatively oriented tetrahedron so that every volume is positive; the mesher may already hand over positive orientation (meshine checks it exactly). |
| `regions` | `(T,)` int | Region id of each tetrahedron, an index into `region_names`. |
| `region_names` | `list[str]` | Unique names, one per region id. |
| `boundary_faces` | `{name: (F, 3) int}` | Tagged exterior faces. `Mesh3D` stores them as `tagged_faces`; the method `Mesh3D.boundary_faces()` keeps its older meaning, every exterior face as a sorted, untagged node triple. |
| `boundary_nodes` | `{name: (n,) int}`, optional | Node set of each tag. Derived from the faces when absent; when present it must equal `unique(boundary_faces[name])`. `Mesh3D` stores it as `boundary`, which the 2D-style node-set APIs (`solve_dirichlet`) read. |
| `interfaces` | `{(a, b): (F, 3) int}`, optional | Faces between regions `a < b`, wound from `a` to `b`. Stored on `Mesh3D.interfaces`; not verified by galerkin (meshine's `check` does). `Mesh3D(..., interface_names={(a, b): name})` names the group each came from; every key must be a key of `interfaces`. |
| `interior_faces` | `{name: (F, 3) int}`, optional | gmshio's surface groups whose faces all lie between two tetrahedra. `from_mesher` stores each as `Mesh3D.interfaces[(a, b)]`, with `a` and `b` the names (sorted) of the regions on either side of its faces, wound from `a` to `b`; the group name is kept as `Mesh3D.interface_names[(a, b)]`. A group with one region on both sides, with faces between several pairs, or sharing its pair with another group is refused. |

A `Mesh3D` may also carry node sets alone (`boundary`), as `box_mesh` did before
faces were added and as `galerkin.read_msh` does for a file without surface
physical groups. Everything that selects walls by tag (`solve_cavity`,
`solve_material_cavity`, `galerkin.kernels.dirichlet_from_faces`) needs the faces.

## Rules

`Mesh3D.check()` raises `MeshCheckError` listing every violation; `validate()`
returns the list. `from_mesher` runs the same check on every mesh that arrives with
faces; when tagged faces are not exterior faces, its refusal also names the
`boundary_faces` tags that hold them (sorted, the first five and a count of the rest).
The rules are those of meshine's `TetMesh` contract
([meshine overview](../meshine/overview.md#tetrahedral-mesh-contract)):

1. **Regions.** `regions` has one id per tetrahedron and every id lies in
   `[0, len(region_names))`. A negative id is refused with the count: gmshio
   gives `-1` to tetrahedra outside every physical volume, so tag every volume
   in the geometry or drop those tetrahedra. `Mesh3D.by_region` refuses negative
   ids too (a negative index would otherwise silently pick the last region).
2. **Every exterior face is tagged exactly once.** An exterior face is a face of
   exactly one tetrahedron. Untagged exterior faces, faces tagged under two
   names and tagged faces that are not exterior are all reported.
3. **Outward winding.** A tagged face `(a, b, c)` has `(b - a) x (c - a)`
   pointing out of the domain. Equivalently, it is an even permutation of the face
   that `OUTWARD_FACES` reads from its positively oriented tetrahedron.
4. **Node sets agree with faces.** `boundary` has the same tags as the faces and
   each set is the unique node list of its faces.
5. **Named interior faces** ([below](#named-faces-inside-the-mesh)) lie between two tetrahedra each, are
   named once, and their names are not exterior tags. This holds with or without tagged exterior faces.

Edges on a wall are derived from the faces, never from node membership: an edge
joining two wall nodes can cross the interior.

## Named faces inside the mesh

`Mesh3D(..., interior_faces={name: (F, 3)})` names faces inside the mesh, for example a thin plate. The two
tetrahedra of a face may be of one region or of two, which `interfaces` cannot hold: it has one face set per pair of
different regions. The winding is free. A face points out of its side 1; `mesh.faces()` gives faces whose windings are mixed, so side 1 changes from
one to the next.

- `QuadraticMesh3D` has them as `(F, 6)`, corners then edge midpoints. Adaptive refinement, `mirror_octant_cell`,
  `region_submesh_3d` (the faces with a kept region on both sides) and the copies that solvers put in their results keep them.
- `write_msh` refuses a mesh with `interior_faces`, since `read_msh` does not read a surface inside one region and the
  names would be lost.
- This is not the `interior_faces` of gmshio's meshes in the table above, which `from_mesher` stores as `interfaces`.

## Exterior faces on large meshes

`boundary_faces()`, `outward_boundary_faces()` and the checks that use them find the faces of exactly
one tetrahedron without listing all 4T faces as rows: they take the faces whose smallest node lies in
one range at a time and sort one int64 key `((a - start) N + b) N + c` per face, a chunk of 65,536
tetrahedra at a time. A range is narrow enough for that key to fit an int64 at any node count, so a
mesh above 2,097,151 nodes (where `N**3` no longer fits) does not fall back to sorting (4T, 3) rows.
`box_mesh` fills its tetrahedra in place, and the orientation, the volumes and the P1 gradients are
computed a chunk at a time. The arrays are those of before, value and dtype
(`tests/galerkin/test_mesh3d_exterior_by_ranges.py`). `faces()`, every face with its count, still lists
all faces; `boundary_faces()` no longer goes through it. `tets` stays an int64 array.

## Smallest element volume

The solvers that assemble on these tetrahedra refuse, before they assemble, a mesh with a
tetrahedron whose volume is positive but below the smallest normal floating-point number,
`np.finfo(float).tiny` = 2.2250738585072014e-308 m³, with a `ValueError`:

> n of T tetrahedron volumes are below the smallest normal floating-point number,
> 2.2250738585072014e-308 m^3 (the smallest is v m^3), and have lost precision; the mesh is too
> small to solve in metres

They are `thermal3d.solve_steady_heat_3d` (on its direct and its iterative path),
`solve_transient_heat_3d`, `solve_steady_electric_3d`, `solve_transient_joule_heat_3d`,
`solve_elasticity_3d` and `solve_thermoelasticity_3d` on linear and ten-node tetrahedra,
`solve_thermoelasticity_history_3d`, `solve_structural_modes_3d`, `solve_structural_harmonic_3d`
and `solve_structural_transient_3d`. Below that number a volume keeps fewer significant digits, and
every entry of one element is scaled by the same rounded volume, so no residual or balance check
sees the error. Before this refusal, a box of 756 tetrahedra (1 × 0.8 × 0.6 with element size 0.2,
from `meshine.extrude`, all scaled by L) was solved 4.2e-10 K from the same model at L = 1 m at
L = 1e-104 m, 6.1e-7 K at 1e-105 m and 5.3e-4 K at 1e-106 m (amplitude 1 K), on both paths, and
accepted; its elastic displacement was 7.4e-8 of the largest from L = 1 m at 1e-105 m.

The volume, a cube of lengths, is the first quantity of a tetrahedron to lose precision: areas,
gradients and coordinates stay normal down to lengths of about 1e-154 m. The limit is the same for
linear and ten-node tetrahedra, whose volume is that of their straight corner tetrahedron: a
regular tetrahedron is refused below an edge of 5.7e-103 m, the box above below L = 4.2e-102 m.
Just above it, at L = 5.2e-102 m (smallest volume 4.3e-308 m³), the box's temperature is 5.7e-14 K
from L = 1 m on both paths and its displacement 1.8e-15 (linear) and 1.4e-15 (ten-node) of the
largest. A volume rounded to zero, or a negative one, keeps each solver's own refusal.

Not checked: the product of a normal volume with a small material value (k V, ρc V/20, Q V) can
still be subnormal; that is data, not geometry. The 2D solvers are not covered; their areas lose
precision only below lengths of about 1e-154 m. No simcase document reaches the limit, since its
geometry lies on a 1 pm grid. Tests: `tests/galerkin/test_subnormal_volumes.py`.

## Producers

| Producer | Regions | Face tags |
|---|---|---|
| `galerkin.box_mesh`, the alternating box of the cavity solvers | `domain` | `x0`, `x1`, `y0`, `y1`, `z0`, `z1` |
| `meshine.extrude(footprint, z, materials)` | the material names given per layer | `z0`, `z1` (bottom, top), the footprint's side names (`left`, `right`, `bottom`, `top` from `box_sides`, or any namer), `void` against left-out cells |
| `gmshio.to_fem3d(generate(geo))` | physical volume names, `-1` outside them (refused) | physical surface names, e.g. `pec` from `geo.box_cavity`; a group whose every face lies between two tetrahedra goes to `interior_faces`, which `from_mesher` stores as `interfaces` |
| `galerkin.read_msh` (3D) | physical volume names when every tetrahedron has one | physical surface names, kept as written; a group whose every face lies between two tetrahedra goes to `interfaces`, as in `from_mesher` |

`galerkin.write_msh` writes a `Mesh3D` or a planar `Mesh` as a Gmsh 2.2 file that `read_msh` gives back: nodes, cells, a volume (planar:
surface) per region name, a surface per face tag, and the `interfaces` of a `Mesh3D` under their `interface_names`, or `"a|b"`. The pair of an
interface comes back in sorted order, its faces wound from the first region to the second. A mesh without regions is one volume
`domain`. Until 2026-12-24 every `Mesh3D` was written as one volume `domain`: **write the files of meshes with several materials
again.** Second-order meshes and hexahedra are refused by name.

## Round surfaces in a mesh file

A mesh file holds flat faces, not the surface that they were made from. `galerkin.read_msh` (3D) and
`simcase.mesh_formats.read_abaqus`, `read_nastran` and `read_exodus` warn (`galerkin.RoundSurfaceWarning`) when the faces cut off
over 2 % of the volume of a region, **if they stand for a round surface**. The mesh is not changed. Two cases are worded apart:

- all nodes of the smoothly joined faces lie on one sphere, cylinder or cone (within 1e-5 of its size): the warning names it and
  gives the share of the volume from that surface;
- otherwise the share is estimated from the angles between the faces, and the warning says so.

A round region inside a body is judged by its own volume. A round hole makes the body around it larger; it is reported when that is
over 2 % of the body, so a small hole in a large block is not. Faces that turn by more than 39° meet at a drawn edge.
Where such edges turn by up to 75° and would act the other way, as in a coarse hole of 5 to 9 sides in a round bar, the warning says that they were not
counted: the body can then even be larger where it names a smaller one.

**A polygon with many sides is a false alarm.** A bar meant as a regular polygon of 10 or more sides, with one element per side, has
the same nodes as a coarse cylinder: 16 sides are reported as 2.6 % smaller. Ignore the warning there
(`warnings.simplefilter("ignore", galerkin.RoundSurfaceWarning)`). Prisms of 3 to 9 sides and boxes are quiet.

Measured on 20 meshes that Gmsh 5.0 made of a cylinder, sphere, cone, torus and ellipsoid at four sizes, and on 72 faceted ones:

| Check | Bound | Result |
|---|---|---|
| warned exactly where the volume lost is over 2 % | 20 of 20 | 20 of 20 (17 warned, the largest loss 53 %) |
| the share where the sphere, cylinder or cone is recognized (11 meshes) | 0.1 percentage points | met |
| the estimate from the angles, true loss 0.5 to 13 % (15 meshes) | within 25 % | 14 of 15 within 19 %; **registered, not met** on the coarsest cone: 5.8 % for 11.2 % |
| boxes, their unions and differences, prisms of 3 to 9 sides (69 meshes) | quiet | quiet |
| extra time on 201,159 tetrahedra | 25 % of reading | 18 to 22 % |

Where neighbouring faces of a coarse mesh turn by more than 39° the estimate takes the bend for an edge, so it is too small on very
coarse meshes (7 % for a ball of 20 tetrahedra that lost 39 %). The coarsest cone is recognized by its nodes, so the warning gives
its 11 %. Planar meshes and `gmshio.to_fem3d` are not checked. Tests: `tests/galerkin/test_round_surfaces.py`,
`tests/simcase/test_mesh_formats.py`.

## Naming the walls

Three schemes coexist in the repository:

- **Role names**, one tag for a whole electromagnetic role: `geo.box_cavity`
  tags all six walls `pec` and the volume `cavity`.
- **`x0 x1 y0 y1 z0 z1`**: `box_mesh`, the box cavity solvers' `WALLS`, and
  `extrude`'s `z0`/`z1`.
- **`xmin xmax ymin ymax zmin zmax`**: the simcase JSON cavity document, which
  maps them onto `x0..z1` before calling the solver.

The mesh-accepting solvers do not enforce a scheme: a tag is any string, and a
problem names its walls by the tags its mesh carries. For meshes you build
yourself, the proposal is `x0..z1` for axis-aligned walls (it is what the box
solvers accept directly and what `extrude` produces for the top and bottom) and a
role or part name (`pec`, `port`, `die_top`) for everything else; `xmin..zmax`
stays a JSON spelling. This is a proposal, not a check.

## Example

```python
from meshine import Domain, box_sides, extrude, generate, rectangle
from galerkin import from_mesher

d = Domain(size=0.1)
d.add_region("cavity", rectangle(0, 0, 1.0, 0.8))
tet = extrude(generate(d, box_sides(0, 1.0, 0, 0.8)), [0.0, 0.3, 0.6],
              {"cavity": ["slab", "air"]}, size=0.1)
mesh = from_mesher(tet)           # runs mesh.check()
mesh.tagged_faces.keys()          # z0, z1, left, right, bottom, top
mesh.by_region({"slab": 2.1, "air": 1.0})
```

The consumers are documented in the [cavity solver](cavity_solver.md#external-meshes),
[material cavity](material_cavity.md#external-meshes) and
[3D steady heat](thermal3d.md) pages.
