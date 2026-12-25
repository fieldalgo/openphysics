# A mesh file as the geometry of a document (`geometry.mesh_file`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mesh_file.md)

A document can take a tetrahedral mesh from a file instead of describing its geometry: a body from CAD that Gmsh has meshed, a sector of
a wheel with twisted blades, a mesh that another program has already used. The file lies beside the document. Five types read one:

| Type | |
|---|---|
| [`thermal.steady3d`](thermal_steady3d.md) | steady heat |
| [`mechanics.elasticity3d`](mechanics_elasticity3d.md) | static stress |
| [`mechanics.modes3d`](mechanics_modes3d.md) | natural frequencies |
| [`mechanics.cyclic_modes3d`, `mechanics.cyclic_elasticity3d`](mechanics_cyclic3d.md) | a wheel from one sector |

Every other type refuses the block by name. For those, read the mesh in Python (`galerkin.read_msh`, `simcase.mesh_formats`) and call the solver.

## Example

Two blocks of 10 mm in a row, steel and aluminium. The cold end is held at 300 K, the hot end faces air at 400 K. With Gmsh, make `blocks.msh`:

```python
import gmsh

gmsh.initialize()
model, occ = gmsh.model, gmsh.model.occ
left, right = occ.addBox(0, 0, 0, 10, 10, 10), occ.addBox(10, 0, 0, 10, 10, 10)
occ.fragment([(3, left)], [(3, right)])                      # so that both share the nodes between them
occ.synchronize()
centre = {(d, t): occ.getCenterOfMass(d, t)[0] for d, t in model.getEntities(2) + model.getEntities(3)}
groups = {(3, "left"): lambda x: x < 10, (3, "right"): lambda x: x > 10,
          (2, "cold"): lambda x: x < 0.1, (2, "hot"): lambda x: x > 19.9}
for (dim, name), inside in groups.items():
    model.addPhysicalGroup(dim, [t for (d, t), x in centre.items() if d == dim and inside(x)], name=name)
gmsh.option.setNumber("Mesh.MeshSizeMax", 6)
model.mesh.generate(3)
gmsh.write("blocks.msh")
```

and beside it `model.json`:

```json
{
  "openphysics": "0.3",
  "name": "Two blocks in a row",
  "geometry": {
    "mesh_file": {
      "path": "blocks.msh",
      "format": "gmsh",
      "length_unit": "mm",
      "regions": {"left": "steel", "right": "aluminium"}
    }
  },
  "materials": {
    "steel": {"thermal_conductivity": "50 W/(m K)"},
    "aluminium": {"thermal_conductivity": "160 W/(m K)"}
  },
  "physics": {
    "heat": {
      "type": "thermal.steady3d",
      "prescribed_temperature": {"cold": "300 K"},
      "convection": {"hot": {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "400 K"}}
    }
  }
}
```

`simcase validate model.json` reads the file, checks it and prints what it found, among it the size of the model in the unit you gave.
**Look at that size first:** a file holds no unit, and nothing warns when `mm` should have been `m`.

```text
mesh file blocks.msh (gmsh, 53,829 bytes, SHA-256 6ee3a20d4341fce9...): 430 nodes, 1,453 tetrahedra, 20 x 10 x 10 mm, worst quality 0.134
```

`simcase run model.json` gives 301.295 K at the hot end, the value of the two layers in series with the air film.

## Keys

| Key of `geometry.mesh_file` | Meaning |
|---|---|
| `path` | required: the file, below the document's folder, written with `/` |
| `format` | required: `gmsh`, `abaqus`, `nastran` or `exodus` |
| `length_unit` | required: the unit of the file's coordinates, one of `pm nm Angstrom um mm cm m in mil` |
| `regions` | required: `{region: material}` with every region of the file, spelled as in the file |
| `sha256` | the SHA-256 of the file; another file is then refused. The summary always holds the hash of the bytes that were used |
| `cut_faces` | the cyclic types only, and required there: `[low, high]`, the two cut faces; the rotation by 360/N degrees about `rotation_axis` takes the first to the second |
| `unjoined` | `"intended"` if bodies that touch without common nodes are meant to be apart ([below](#bodies-that-touch-or-overlap)) |

There is no `mesh` block, and `results.mesh_check`, which needs a finer mesh, is refused.

| Format | What is read | Region | Face |
|---|---|---|---|
| Gmsh | versions 2.2 and 4.1, ASCII; binary files are refused by name | physical volume | physical surface |
| Abaqus | a flat input file: `*NODE`, `*ELEMENT` `C3D4`, sets with `GENERATE` and sets of sets, `*SURFACE`; no parts or instances | the element sets that `regions` names | `*SURFACE`, or a set of triangles |
| Nastran | bulk data in small, large or free field, in the basic coordinate system, ended by `ENDDATA` | `CTETRA` property | `CTRIA3` property |
| Exodus II | netCDF-3; files in HDF5 form are refused by name | element block | side set |

Supports, loads and temperatures are given on the names of the faces in the file. Surface triangles without a name get the name `outer`; if the file has a
face of that name itself, it is refused. Each triangle may have one name, so faces that overlap are refused. Gmsh's own Abaqus and Nastran
export runs into this or into numbers used twice: write Gmsh meshes as `.msh`.

## A sector of a wheel

A sector from a file may have curved cut faces, so a blade may twist or lean over them, and `rotation_axis` may point anywhere. Both cut faces need the same nodes and
triangles, turned by 360/N degrees. [This Gmsh script](mechanics_cyclic3d.md#a-mesh-of-your-own-from-python) writes such a file. Its document has

```json
"geometry": {"mesh_file": {"path": "sector.msh", "format": "gmsh", "length_unit": "m", "regions": {"steel": "steel"}, "cut_faces": ["low", "high"]}}
```

## What is checked

Nothing is left out, joined or repaired in silence. Refused, with the number of cases:

- elements other than linear (4-node) tetrahedra, also second-order ones;
- tetrahedra in no region or in two, in the file twice, or without volume; coordinates that are not finite;
- triangles in more than two tetrahedra, and named faces that do not lie on the surface;
- regions without a material, materials for regions that the file does not have, and names that differ only in capitals;
- files that name other files (`*INCLUDE`, `INPUT=`, `INCLUDE`);
- Abaqus keywords and Nastran cards that could move, make, join or remove nodes and elements, such as `*SYSTEM`, `*NODE, SYSTEM=C`, `*NCOPY`, `*TIE`, `GRDSET` with
  another system, `RBE2` or `CONM2`, and every one that is not known to be harmless. Materials, sections, supports, loads, steps and output are read past: the
  document gives those itself.

Counted in the summary: inverted tetrahedra, whose nodes are reordered, and nodes that no tetrahedron uses, which are dropped. The summary also gives the
worst quality: 1 for a regular tetrahedron, 0 for a flat one.

An Abaqus file has no end mark. If one is cut off in its last sets, it still reads and the missing triangles become `outer`: give `sha256`.

### Bodies that touch or overlap

Two bodies that lie on each other but share no nodes are not joined: heat, force and displacement do not pass. That gives a plausible wrong answer, so such a file is
**refused** with `E-MESH-UNJOINED`, the names, the area and the largest gap. Join the meshes at common nodes; in Gmsh, use `fragment`. If the gap is
meant, give `"unjoined": "intended"`; `W-MESH-UNJOINED` then says so in the result.

Faces count as touching when they face each other and are nearer than a tenth of the longer edge of the two triangles. That covers a shaft in a bore, both drawn
with 12 sides or more. A real gap smaller than that is refused too, and a larger one passes in silence.

Two bodies that lie **inside each other**, such as a rod drawn through a block and not cut out, hold their material twice. They are always refused, also with `"unjoined":
"intended"`. Cut one out of the other; Gmsh's `fragment` does that too. An overlap of less than a tenth of an edge counts as touching, so `"intended"` lets it
through, and that thin layer is there twice.

Not found: contact over a small part of a triangle, below about a hundredth; and anything within one body, such as a crack of double nodes that does not cut it in two, or a body that
overlaps itself.

## Which files are opened

A document may come from somebody else, so it cannot reach other files:

- the path is relative, without `..`, and the file is a regular file below the document's folder;
- links are refused, wherever they point, in every folder on the way. A hard link cannot be told from the file itself and is read;
- the file is read once, up to 200 MB, and everything comes from those bytes. A `Document` keeps them: later changes of the file do not enter it.

**Windows:** a mesh file is refused, because the check that it lies below the folder has not been run there. **Studio and the MCP server** refuse the block without
looking at the path. From Python, `Document.load(path)` knows the folder; `Document.from_dict(data, base_directory=folder)` is told. Fits and optimizations do not take
a document with a mesh file.

## Size

At most 200 MB and 2,000,000 tetrahedra. Reading and checking 1,999,620 tetrahedra, on one core of a cloud machine:

| Format | File | Time | Peak memory |
|---|---|---|---|
| Exodus II | 49 MB | 21 s | 1.6 GB |
| Gmsh | 107 MB | 31 s | 1.9 GB |
| Abaqus | 98 MB | 50 s | 2.6 GB |
| Nastran | 104 MB | 46 s | 3.4 GB |

The solve has a smaller limit of its own in most types; its refusal then names the file.

## Checks

Registered before the code was written; `tests/simcase/test_mesh_file.py` holds the cases.

- **Same numbers:** a bar and a twisted sector of two materials in four formats, against the solver called on the same mesh in Python, in all five types: identical
  to the bit (Nastran compared with the coordinates in its columns). A twisted sector meshed by Gmsh, run once after the code was finished: identical.
- **Units:** the same body written in m, mm and um: coordinates to 1e-12, results to 1e-9. *Not met* by `nodal_diameter_share` of the cyclic modes, which
  follows the mode shapes of an iterative solver: 6e-7.
- **Damaged files:** 200 files of random bytes, 100 with a true beginning, 40 with 20 spoiled bytes and 20 cuts of a 1 MB file, per format: refused in at most 0.4 s.
  *Not met* by one cut of 20 in Abaqus, at 99 % of the file: the format has no end mark.
- **Paths:** 40 hostile paths refused with no file outside opened, and 4,000 tries while a second process exchanged the file and its folder for links.
- **Touching bodies:** 20 pairs of blocks with other divisions, joined, coinciding, with a gap of 1e-3 and of 0.12 edges; a shaft of 12 or 17 sides in a bore of 12; a body split by
  double nodes: no miss, no false alarm.
- **Overlap:** 400 random pairs of blocks against 200,000 random points: 297 overlap, of which 278 are refused as inside each other and 19, in by less than the touching
  distance, as touching; none passes in silence, and none of the 103 others is called an overlap. 90 shafts of 12 to 48 sides in bores of 12 to 48 are called touching, not overlapping.
- **Contact over a part of a face:** 1,491 random positions of two blocks of one cell each: 2 missed, both below 1 % of a triangle.

Not run: Windows and macOS, files from Abaqus, Nastran or Cubit themselves.
