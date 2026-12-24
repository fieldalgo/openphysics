# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Read and write Gmsh .msh meshes — ASCII formats 2.2 and 4.1.

Why a reader rather than a binding
----------------------------------
Gmsh is separately licensed under the GPL. This engine does not link or bundle
its library: when used, Gmsh runs as a separate executable and this module reads
the file it writes. The reader implements the published ASCII file formats;
see the package NOTICE for the integration boundary and upstream attribution.

    gmsh -3 cavity.geo -o cavity.msh -format msh2     # or the default 4.1
    mesh = read_msh("cavity.msh")

What is supported
-----------------
ASCII only (binary files are rejected with a clear message rather than
mis-parsed), tetrahedra for 3D and triangles for 2D, plus the surface elements
that carry the physical groups used as boundary tags. Node tags need not be
contiguous or start at one; they are remapped. Higher-order elements are not
read: this engine is lowest-order, and silently dropping the mid-side nodes of a
second-order mesh would be worse than refusing it.

A planar mesh keeps everything `galerkin.Mesh` can hold: the physical surfaces
become `regions`/`region_names` (names in physical-tag order, a triangle outside
every physical surface gets region -1), the physical curves become
`boundary_edges` and `boundary` node sets, and nodes no triangle uses are
dropped. That is the same contract `galerkin.from_mesher(gmshio.to_fem2d(...))`
produces from the same file, so the two readers agree array for array. A
volumetric mesh keeps its physical volumes as `regions`/`region_names` (when
every tetrahedron lies in one), its physical surfaces as `tagged_faces` and
`boundary` node sets, and surface groups inside the mesh as `interfaces`, as
`galerkin.from_mesher(gmshio.to_fem3d(...))` does (see `read_msh`). A named group
without elements is kept too, as an empty boundary group or a region without cells,
as gmshio keeps it.

Element type codes used here: 1 = 2-node line, 2 = 3-node triangle,
4 = 4-node tetrahedron, 15 = 1-node point.

When to use this rather than `gmshio`
------------------------------------
This module is the dependency-free path: it parses a file someone already has.
The companion package `gmshio` goes further — it writes the .geo, runs Gmsh, and
returns arrays — and `galerkin.from_mesher` adapts its output. Use `gmshio` to
generate; use this to read a file that arrived some other way, or to stay free of
any dependency at all.

Gating
------
Hand-written fixtures transcribed from the format documentation, a round trip
through the writer below that ends in a physics check, and — since a Gmsh
executable became available — files that Gmsh itself wrote in both formats,
cross-checked against gmshio's independent parser for identical nodes,
connectivity, regions and named boundary edges.
"""

from __future__ import annotations

from collections import Counter

import numpy as np

from .mesh import Mesh
from .round_surfaces import check_round_surfaces
from .mesh3d import Mesh3D, split_interfaces

__all__ = ["GmshFormatError", "MAX_NAME_BYTES", "read_msh", "write_msh"]

_LINE, _TRI, _TET, _POINT = 1, 2, 4, 15
_NODES_PER_TYPE = {_LINE: 2, _TRI: 3, _TET: 4, _POINT: 1}


class GmshFormatError(ValueError):
    pass


#: the largest physical name, in UTF-8 bytes, that Gmsh 4.15.2 keeps whole. The same
#: value as meshine's and gmshio's ``MAX_NAME_BYTES`` and simcase's ``MAX_TAG_BYTES``;
#: galerkin imports none of them, so a test pins the four together.
MAX_NAME_BYTES = 128
# every character str.splitlines breaks a line at
_LINE_BREAKS = frozenset("\n\r\x0b\x0c\x1c\x1d\x1e\x85\u2028\u2029")


def _check_name(where: str, value) -> str:
    """``value`` when ``write_msh`` can write it as a physical name, else raise.

    The name is written between double quotes on a ``$PhysicalNames`` line, in UTF-8,
    and must come back unchanged from ``read_msh``, from Gmsh 4.15.2 reading and saving
    the file, and from ``gmshio.read_msh`` reading what Gmsh saved. So it is a non-empty
    ``str`` without a double quote, NUL, a line break (any character ``str.splitlines``
    breaks at) or a lone surrogate, of at most ``MAX_NAME_BYTES`` bytes in UTF-8: Gmsh
    drops an empty name, ends one at a quote or NUL, changes CR and LF and keeps only the
    first 128 bytes. Spaces at either end, backslashes, tabs, other control characters and
    non-ASCII text come back unchanged. This is the rule of meshine's ``write_msh``,
    gmshio's ``.geo`` names and simcase's boundary tags.

    Anything other than a ``str`` raises ``TypeError``, a ``str`` that breaks the rule
    ``ValueError``; both messages start ``write_msh: <where>`` and end with the ``repr``.
    """
    if not isinstance(value, str):
        raise TypeError(f"write_msh: {where} must be a str, not {type(value).__name__}; got {value!r}")
    problem = "is empty, and Gmsh drops an empty name" if not value else None
    for index, ch in enumerate(value):
        if ch == '"':
            problem = f'contains a double quote (") at index {index}, which ends the name early'
        elif ch == "\x00":
            problem = f"contains NUL at index {index}, at which Gmsh ends the name"
        elif ch in _LINE_BREAKS:
            problem = (f"contains the line break {ch!r} at index {index}, which splits the "
                       f"$PhysicalNames line of the .msh")
        elif "\ud800" <= ch <= "\udfff":
            problem = f"contains the lone surrogate {ch!r} at index {index}, which UTF-8 cannot encode"
        if problem:
            break
    else:
        size = len(value.encode("utf-8"))
        if size > MAX_NAME_BYTES:
            problem = f"is {size} bytes in UTF-8; Gmsh keeps only the first {MAX_NAME_BYTES}"
    if problem:
        raise ValueError(f"write_msh: {where} must be a name that comes back from Gmsh unchanged, "
                         f"but it {problem}; got {value!r}")
    return value


def _check_tags(physical: dict) -> None:
    """Refuse a ``physical`` tag that would lose or merge a boundary name.

    Element lines carry the tag as an integer and 0 means "in no physical group", so a
    tag must be an ``int`` (``bool`` is not one here), not 0, and used by one name only;
    two names on one tag read back as one group, a 0 as none. Negative tags are kept:
    ``read_msh`` reads them back, and so does Gmsh 4.15.2 saving the file in format 4.1.
    Saving it in format 2.2, Gmsh writes the positive tag on the elements and reverses
    them, and ``read_msh`` refuses that file.
    """
    owner = {}
    for name, tag in physical.items():
        where = f"physical[{name!r}]"
        if isinstance(tag, (bool, np.bool_)) or not isinstance(tag, (int, np.integer)):
            raise TypeError(f"write_msh: {where} must be an int physical tag, "
                            f"not {type(tag).__name__}; got {tag!r}")
        if tag == 0:
            raise ValueError(f"write_msh: {where} must not be 0: in a .msh file the tag 0 marks an "
                             f"element outside every group, so the name would be lost; got {tag!r}")
        if int(tag) in owner:
            raise ValueError(f"write_msh: {where} is also physical[{owner[int(tag)]!r}]; two names on "
                             f"one tag read back as one group, so one name would be lost; got {tag!r}")
        owner[int(tag)] = name


def _tokens(text: str):
    """Stream of whitespace-separated tokens, so a block's layout can be read
    without caring where Gmsh chose to break lines."""
    return iter(text.split())


def _decode(path, data: bytes) -> str:
    """``data`` as UTF-8 text, or ``GmshFormatError`` saying where it is not UTF-8."""
    try:
        return data.decode("utf-8")
    except UnicodeDecodeError as exc:
        head = data[:200].split(b"\n", 2)
        if (len(head) > 1 and head[0].strip() == b"$MeshFormat"
                and head[1].split()[1:2] == [b"1"]):
            # a binary .msh is not text; say that rather than which byte fails
            raise GmshFormatError(
                f"{path}: binary .msh is not supported; re-export as ASCII") from None
        start = exc.start
        line_start = data.rfind(b"\n", 0, start) + 1
        line_end = data.find(b"\n", start)
        line = data[line_start:line_end if line_end >= 0 else len(data)].rstrip(b"\r")
        shown = line if len(line) <= 120 else line[:120] + b"..."
        line_number = data.count(b"\n", 0, start) + 1
        raise GmshFormatError(
            f"read_msh: path {str(path)!r} is not UTF-8 text: the byte 0x{data[start]:02x} at "
            f"line {line_number}, column {start - line_start + 1} (byte offset "
            f"{start}) does not decode ({exc.reason}); the line is {shown!r}. galerkin reads .msh "
            f"files as UTF-8. Gmsh copies the bytes of each name from the .geo script unchanged and "
            f"keeps only the first {MAX_NAME_BYTES} bytes of a name, so a .geo saved in another "
            f"encoding (for example cp1252), or a longer name cut inside a character, gives such a "
            f"file: save the .geo as UTF-8, shorten the name and mesh it again") from exc


def _read_sections(path):
    """{section name: raw text} for a $Name ... $EndName file.

    Lines end at LF (a CRLF file reads the same): Gmsh 4.15.2 keeps VT, FF, FS, GS, RS,
    NEL, LS and PS inside a physical name, which ``str.splitlines`` would break at.
    """
    held = getattr(path, "data", None)              # bytes in memory, from simcase.mesh_file
    if isinstance(held, bytes):
        text = _decode(path, held)
    else:
        with open(path, "rb") as fh:
            text = _decode(path, fh.read())
    sections, name, buf = {}, None, []
    for line in text.split("\n"):
        s = line.strip()
        if s.startswith("$End"):
            if name is not None:
                sections[name] = "\n".join(buf)
            name, buf = None, []
        elif s.startswith("$"):
            name, buf = s[1:], []
        elif name is not None:
            buf.append(s)
    return sections


def _parse_physical_names(text):
    """{(dim, tag): name}."""
    if not text:
        return {}
    lines = [l for l in text.split("\n") if l.strip()]
    out = {}
    for line in lines[1:]:
        parts = line.split(None, 2)
        if len(parts) < 3:
            continue
        out[(int(parts[0]), int(parts[1]))] = parts[2].strip().strip('"')
    return out


def _parse_entities_41(text):
    """{(dim, entity tag): [physical tags]} from a format 4.1 $Entities block."""
    if not text:
        return {}
    t = _tokens(text)
    counts = [int(next(t)) for _ in range(4)]          # points, curves, surfaces, volumes
    out = {}
    for dim, n in enumerate(counts):
        for _ in range(n):
            tag = int(float(next(t)))
            for _ in range(3 if dim == 0 else 6):      # a point has no bounding box
                next(t)
            phys = [int(float(next(t))) for _ in range(int(float(next(t))))]
            if dim > 0:                                # then the bounding entities
                for _ in range(int(float(next(t)))):
                    next(t)
            out[(dim, tag)] = phys
    return out


def _parse_nodes_22(text):
    t = _tokens(text)
    n = int(next(t))
    tags = np.empty(n, dtype=np.int64)
    xyz = np.empty((n, 3))
    for i in range(n):
        tags[i] = int(float(next(t)))
        xyz[i] = [float(next(t)) for _ in range(3)]
    return tags, xyz


def _parse_nodes_41(text):
    t = _tokens(text)
    n_blocks, n_nodes = int(next(t)), int(next(t))
    next(t); next(t)                                   # min and max node tag
    tags = np.empty(n_nodes, dtype=np.int64)
    xyz = np.empty((n_nodes, 3))
    at = 0
    for _ in range(n_blocks):
        next(t); next(t)                               # entity dim, entity tag
        parametric, count = int(next(t)), int(next(t))
        if parametric:
            raise GmshFormatError("parametric nodes are not supported")
        for i in range(count):
            tags[at + i] = int(float(next(t)))
        for i in range(count):
            xyz[at + i] = [float(next(t)) for _ in range(3)]
        at += count
    return tags[:at], xyz[:at]


def _parse_elements_22(text, names):
    """[(type, physical tag, node tags)] from a format 2.2 $Elements block."""
    t = _tokens(text)
    n = int(next(t))
    out = []
    for _ in range(n):
        next(t)                                        # element tag
        etype, n_tags = int(next(t)), int(next(t))
        tags = [int(float(next(t))) for _ in range(n_tags)]
        k = _NODES_PER_TYPE.get(etype)
        if k is None:
            raise GmshFormatError(
                f"element type {etype} is not supported (lowest-order meshes only)")
        nodes = [int(float(next(t))) for _ in range(k)]
        out.append((etype, tags[0] if tags else 0, nodes))
    return out


def _parse_elements_41(text, entities):
    t = _tokens(text)
    n_blocks = int(next(t))
    next(t); next(t); next(t)                          # count, min tag, max tag
    out = []
    for _ in range(n_blocks):
        dim, entity = int(next(t)), int(next(t))
        etype, count = int(next(t)), int(next(t))
        k = _NODES_PER_TYPE.get(etype)
        if k is None:
            raise GmshFormatError(
                f"element type {etype} is not supported (lowest-order meshes only)")
        phys = entities.get((dim, entity), [])
        for _ in range(count):
            next(t)                                    # element tag
            nodes = [int(float(next(t))) for _ in range(k)]
            out.append((etype, phys[0] if phys else 0, nodes))
    return out


def _tag_names(tags, names, dim):
    """Physical tags of one dimension in tag order -> their names.

    Named from $PhysicalNames when the file provides a name, otherwise the tag
    number as a string, so an unnamed group is still addressable.
    """
    return {int(t): names.get((dim, int(t)), str(int(t)))
            for t in sorted(set(int(t) for t in tags) - {0})}


def _groups(tags, names, dim):
    """``_tag_names`` plus the named groups of ``dim`` that have no elements, in tag order.

    Gmsh 4.15.2 writes such a group when a ``.geo`` declares an empty one
    (``Physical Curve("x") = {};``), and ``gmshio.to_fem2d``/``to_fem3d`` keep it as an
    empty boundary group or a region without cells, so ``read_msh`` keeps it too. An
    empty group whose name a group with elements already has (or an earlier empty group
    has) adds nothing: the name is there already.
    """
    out = _tag_names(tags, names, dim)
    taken = set(out.values())
    for (d, tag), name in sorted(names.items()):
        if d == dim and tag not in out and tag != 0 and name not in taken:
            out[tag] = name
            taken.add(name)
    return dict(sorted(out.items()))


_GROUP_KIND = {1: "curves", 2: "surfaces", 3: "volumes"}
_LOOKED_UP = {1: "boundary tags", 2: "boundary tags", 3: "regions"}


def _refuse_lost_negative_names(path, tags, names, dim):
    """Raise when a group of ``dim`` reads back unnamed because its tag lost its sign.

    Gmsh 4.15.2 saving a group with a negative tag in format 2.2 keeps ``-t "name"`` in
    $PhysicalNames but writes ``t`` on each element line and reverses the element's
    nodes; reading that file and saving it again, Gmsh puts the elements in group ``t``.
    Read as written, the group would be called ``"t"`` and its faces wound the other
    way, so a file whose group ``t`` has no name while ``-t`` has one is refused.
    """
    kind = _GROUP_KIND[dim][:-1]
    for tag in sorted({int(t) for t in tags} - {0}):
        if (dim, tag) not in names and (dim, -tag) in names:
            raise GmshFormatError(
                f"read_msh: path {str(path)!r}: physical {kind} {tag} has no name, but "
                f"physical {kind} {-tag} is named {names[(dim, -tag)]!r}. Gmsh "
                f"saves a group with a negative tag in format 2.2 under the positive tag with "
                f"its elements reversed, so the name and the orientation of its elements are "
                f"lost. Save the file in format 4.1 (-format msh41), which keeps both, or give "
                f"the group a positive tag")


def _refuse_shared_names(path, tags, names, dim, looked_up=None):
    """Raise when two physical groups of ``dim`` with elements read back under one name.

    Boundary tags are a dict keyed by name, so the second group would replace the first;
    volume names, and surface names of a planar mesh, become ``region_names``, which
    must be unique.
    Gmsh 4.15.2 keeps one group per name and dimension (a ``.geo`` refuses a second tag
    for a name, the API blanks the second name, a re-save drops it), so there is no
    agreed way to merge them. An unnamed group is called by its tag number, which can
    clash with a group named that number.
    """
    seen = {}
    for tag, name in _tag_names(tags, names, dim).items():
        if name in seen:
            first = seen[name]
            unnamed = [t for t in (first, tag) if (dim, t) not in names]
            note = (f" (tag {unnamed[0]} has no name, so it is called by its number)"
                    if unnamed else "")
            raise GmshFormatError(
                f"read_msh: path {str(path)!r}: physical {_GROUP_KIND[dim]} {first} and {tag} "
                f"are both named {name!r}{note}; {looked_up or _LOOKED_UP[dim]} are looked up "
                f"by name, so one group would be lost. Give each group its own name, or put both in one "
                f"physical group")
        seen[name] = tag


def _planar_mesh(xyz, lookup, tris, tri_phys, lines, line_phys, names):
    """Triangles plus their physical surfaces and curves -> ``Mesh``.

    Nodes no triangle uses are dropped and the rest renumbered, exactly as
    ``gmshio.to_fem2d`` does; a dangling node would give a singular system.
    """
    tris = lookup[tris]
    used = np.unique(tris)
    remap = np.full(len(xyz), -1, dtype=np.int64)
    remap[used] = np.arange(len(used))
    nodes = xyz[used, :2]
    tris = remap[tris]

    surfaces = _groups(tri_phys, names, 2)
    regions = region_names = None
    if surfaces:
        region_names = list(surfaces.values())
        index = {tag: i for i, tag in enumerate(surfaces)}
        regions = np.array([index.get(int(t), -1) for t in tri_phys], dtype=np.int64)

    boundary_edges = {}
    for tag, name in _groups(line_phys, names, 1).items():
        edges = remap[lookup[lines[line_phys == tag]]].reshape(-1, 2)
        if (edges < 0).any():
            raise GmshFormatError(
                f"boundary curve {name!r} references nodes not in any triangle")
        boundary_edges[name] = edges
    boundary = {name: np.unique(e) for name, e in boundary_edges.items()}
    return Mesh(nodes, tris, boundary, boundary_edges, regions, region_names)


def read_msh(path):
    """Read a Gmsh ASCII mesh; returns a Mesh3D if it has tetrahedra, else a Mesh.

    Physical groups one dimension below the cells become boundary tags, named
    from $PhysicalNames when the file provides them. A planar mesh also carries
    its physical surfaces as ``regions``/``region_names`` and its physical
    curves as ``boundary_edges`` (see the module docstring).

    Groups are looked up by name, so ``GmshFormatError`` naming the file is raised when
    two physical groups of one dimension with elements read back under one name (an
    unnamed group is called by its tag number): for a planar mesh that includes two
    physical surfaces, which would become two regions of one name. It is raised too when a
    group ``t`` has no name while ``-t`` of the same dimension has one: that is what
    Gmsh 4.15.2 writes when it saves a group with a negative tag in format 2.2, with
    the elements reversed, so the name and the orientation would both be lost.

    A named physical group without elements, which Gmsh writes for an empty group of a
    ``.geo``, is kept as gmshio keeps it: an empty boundary group (``boundary_edges``
    of shape (0, 2) or ``tagged_faces`` of shape (0, 3), and an empty ``boundary`` node
    set) or a region name with no cells, in tag order among the others. One whose name a
    group with elements already has adds nothing.

    A tetrahedral mesh carries its physical volumes as ``regions``/``region_names``
    when every tetrahedron lies in one, and its physical surfaces as
    ``tagged_faces`` and ``boundary`` node sets. A surface group whose faces all lie
    between two tetrahedra is an interface instead: it is stored as
    ``interfaces[(a, b)]``, with ``a`` and ``b`` the sorted names of the regions on
    either side and the faces wound from ``a`` to ``b``, and its own name kept as
    ``interface_names[(a, b)]``. ``GmshFormatError`` is raised when it lies between no
    single pair of regions or shares its pair with another group. A group with both exterior and interior
    faces stays in ``tagged_faces``, where ``Mesh3D.check`` reports it.

    A tetrahedral mesh whose flat faces cut off over 2 % of a region, if they stand for a round surface, raises
    ``RoundSurfaceWarning``; the mesh is not changed.
    """
    sections = _read_sections(path)
    if "MeshFormat" not in sections:
        raise GmshFormatError(f"{path}: no $MeshFormat section — not a .msh file")
    fields = sections["MeshFormat"].split()
    version, file_type = float(fields[0]), int(fields[1])
    if file_type != 0:
        raise GmshFormatError(
            f"{path}: binary .msh is not supported; re-export as ASCII")

    names = _parse_physical_names(sections.get("PhysicalNames", ""))
    if version < 4.0:
        tags, xyz = _parse_nodes_22(sections["Nodes"])
        elements = _parse_elements_22(sections["Elements"], names)
    else:
        entities = _parse_entities_41(sections.get("Entities", ""))
        tags, xyz = _parse_nodes_41(sections["Nodes"])
        elements = _parse_elements_41(sections["Elements"], entities)

    lookup = np.full(int(tags.max()) + 1, -1, dtype=np.int64)
    lookup[tags] = np.arange(len(tags))                # gmsh tag -> 0-based index

    tets = np.array([e[2] for e in elements if e[0] == _TET], dtype=np.int64)
    tris = np.array([e[2] for e in elements if e[0] == _TRI], dtype=np.int64)
    lines = np.array([e[2] for e in elements if e[0] == _LINE], dtype=np.int64)
    tri_phys = np.array([e[1] for e in elements if e[0] == _TRI], dtype=np.int64)
    line_phys = np.array([e[1] for e in elements if e[0] == _LINE], dtype=np.int64)
    for etype, dim in ((_LINE, 1), (_TRI, 2), (_TET, 3)):
        _refuse_lost_negative_names(path, (e[1] for e in elements if e[0] == etype), names, dim)

    def group_nodes(cells, phys, dim):
        return {name: np.unique(lookup[cells[phys == tag]])
                for tag, name in _groups(phys, names, dim).items()}

    if len(tets):
        _refuse_shared_names(path, tri_phys, names, 2)
        tet_phys = np.array([e[1] for e in elements if e[0] == _TET], dtype=np.int64)
        volume_tags = [int(t) for t in np.unique(tet_phys) if t != 0]
        regions = names3 = None
        if volume_tags and len(volume_tags) == len(np.unique(tet_phys)):
            # every tetrahedron sits in a physical volume: regions index the names
            _refuse_shared_names(path, tet_phys, names, 3)
            volumes = _groups(tet_phys, names, 3)
            names3 = list(volumes.values())
            regions = np.searchsorted(np.asarray(list(volumes)), tet_phys)
        faces = {name: lookup[tris[tri_phys == tag]].reshape(-1, 3)
                 for tag, name in _groups(tri_phys, names, 2).items()}
        mesh = Mesh3D(xyz, lookup[tets], group_nodes(tris, tri_phys, 2),
                      regions=regions, region_names=names3)
        # A group whose faces all lie between two tetrahedra is an interface between
        # regions (meshine's write_msh(interfaces=True), a Gmsh surface between two
        # volumes), not a boundary: it goes to interfaces, as gmshio.to_fem3d keeps it
        # apart in interior_faces.
        try:
            faces, mesh.interfaces, mesh.interface_names = split_interfaces(mesh, faces)
        except ValueError as exc:
            raise GmshFormatError(f"read_msh: path {str(path)!r}: {exc}") from None
        mesh.boundary = {k: v for k, v in mesh.boundary.items() if k in faces}
        # Other faces are kept as written; a file that tags only part of the surface, or
        # winds faces inward, still reads (check() reports it) so that node sets work.
        mesh.tagged_faces = {k: np.asarray(v, dtype=int).reshape(-1, 3) for k, v in faces.items()}
        check_round_surfaces(mesh.nodes, mesh.tets, mesh.regions, mesh.region_names, where="read_msh")
        return mesh
    if len(tris):
        _refuse_shared_names(path, line_phys, names, 1)
        _refuse_shared_names(path, tri_phys, names, 2, looked_up="regions")
        return _planar_mesh(xyz, lookup, tris, tri_phys,
                            lines.reshape(-1, 2), line_phys, names)
    raise GmshFormatError(f"{path}: no triangles or tetrahedra found")


def _refuse_unwritten_names(mesh, physical, is3d) -> None:
    """Refuse a boundary name of ``mesh`` that ``physical`` leaves out, and the reverse.

    Only the names in ``physical`` are written, so a name of ``mesh.boundary`` (or, for a
    planar mesh, of ``mesh.boundary_edges``) without a tag there would not come back from
    ``read_msh``; a name in ``physical`` that the mesh does not have would be written
    without elements, which a Gmsh re-save drops.
    """
    sources = [("mesh.boundary", mesh.boundary)]
    if not is3d:
        sources.append(("mesh.boundary_edges", mesh.boundary_edges))
    for where, names in sources:
        for name in names:
            if name not in physical:
                raise ValueError(
                    f"write_msh: {where}[{name!r}] has no tag in physical, so it would not be "
                    f"written and the boundary would not come back from read_msh; give it a tag "
                    f"or drop it from the mesh; got {name!r}")
    for name in physical:
        if name not in mesh.boundary:
            raise ValueError(
                f"write_msh: physical[{name!r}] names no boundary of the mesh (mesh.boundary has "
                f"{sorted(mesh.boundary)!r}), so the group would be written without elements, "
                f"which a Gmsh re-save drops; got {name!r}")


def _refuse_shared_faces(inside) -> None:
    """Refuse an exterior face that lies in the node sets of two solid boundary names.

    ``inside`` is {name: mask over ``mesh.outward_boundary_faces()``}, in ``physical`` order. A
    face is written once, under one physical group, and ``Mesh3D`` tags each exterior face
    once, so such a face would come back under one name only and the other name would
    read back smaller than it was. Measured before this check with Gmsh 4.15.2: writing
    the face under both names gives a file whose ``check()`` fails ("tagged more than
    once") and that a Gmsh re-save mangles, so that is refused too.
    """
    names = list(inside)
    for i, first in enumerate(names):
        for second in names[i + 1:]:
            shared = int(np.count_nonzero(inside[first] & inside[second]))
            if shared:
                raise ValueError(
                    f"write_msh: mesh.boundary[{second!r}] shares {shared} exterior "
                    f"face{'s' if shared > 1 else ''} with mesh.boundary[{first!r}]: the three "
                    f"nodes of each lie in both node sets, but a face is written under one "
                    f"physical group, so one of the names would come back without it. Make the "
                    f"node sets cover no common face, or merge the names; got {second!r}")


def _refuse_empty_groups(physical, face_tags, cell_groups, cell_tags, is3d) -> None:
    """Refuse a physical group that would be written without elements.

    ``read_msh`` (and gmshio) build boundary tags and regions from elements, so a name
    whose group holds none comes back empty, and a Gmsh re-save drops it. A solid boundary gets the exterior faces
    whose three nodes lie in its node set (no face lies in two, see
    ``_refuse_shared_faces``); a name whose node set covers no exterior face gets none.
    """
    counts = Counter(int(t) for t in face_tags)
    kind = "exterior face whose three nodes lie in its node set" if is3d else "edge in mesh.boundary_edges"
    for name, tag in physical.items():
        if not counts[int(tag)]:
            raise ValueError(
                f"write_msh: mesh.boundary[{name!r}] would be written without elements: it has no "
                f"{kind}, and read_msh builds boundary tags from elements, so the name "
                f"would come back without its nodes (and a Gmsh re-save drops it); got {name!r}")
    used = Counter(int(t) for t in cell_tags)
    for name, tag in cell_groups.items():
        if not used[int(tag)]:
            raise ValueError(
                f"write_msh: region {name!r} has no {'tetrahedron' if is3d else 'triangle'}, so "
                f"its physical group would be written without elements, which a Gmsh re-save "
                f"drops; got {name!r}")


def _interface_groups(mesh, taken) -> dict:
    """``{group name: faces}`` of the interfaces of a tetrahedral ``mesh``: its ``interface_names``, else ``"a|b"``.

    ``read_msh`` tells an interface from a boundary by the two tetrahedra beside each face, so faces that do not lie
    between the two regions of their key, and a name already in ``taken`` (the boundary names), are refused."""
    out = {}
    if not mesh.interfaces:
        return out
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("write_msh: mesh.interfaces needs mesh.regions and mesh.region_names")
    corners = np.sort(mesh.tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    order = np.lexsort(corners.T)
    same = np.flatnonzero((corners[order[1:]] == corners[order[:-1]]).all(axis=1))
    beside = {tuple(corners[order[i]].tolist()): {int(mesh.regions[order[i] // 4]), int(mesh.regions[order[i + 1] // 4])}
              for i in same if mesh.regions[order[i] // 4] != mesh.regions[order[i + 1] // 4]}
    for key, faces in mesh.interfaces.items():
        name = mesh.interface_names.get(key, "|".join(map(str, key)))
        where = f"mesh.interfaces[{key!r}]"
        _check_name(f"the name of {where}", name)
        if name in taken or name in out:
            raise ValueError(f"write_msh: {where} is written as the surface name {name!r}, which another surface group has; "
                             f"give it a name of its own in mesh.interface_names; got {name!r}")
        ids = {k for k, region in enumerate(mesh.region_names) if region in key}
        wrong = sum(beside.get(tuple(sorted(face))) != ids for face in faces.tolist())
        if wrong or not len(faces):
            raise ValueError(f"write_msh: {where} holds {wrong} of {len(faces)} faces that do not lie between these two regions, "
                             "so it would not come back from read_msh as this interface")
        out[name] = faces
    return out


def write_msh(mesh, path, physical: dict[str, int] | None = None):
    """Write a Mesh3D or Mesh as ASCII .msh 2.2.

    Boundary tags are written as physical groups on the surface elements, so a
    read-back mesh carries the same named boundaries — otherwise a round trip
    would quietly lose every boundary condition. A mesh with regions
    writes one physical surface (volume for a Mesh3D) per region name (triangles outside every
    region, index -1, get physical tag 0); without regions every cell goes into
    one physical group called "domain", which `read_msh` then reports as the
    single region of the file. The ``interfaces`` of a Mesh3D are written as physical surfaces
    named by ``interface_names``, or ``"a|b"``, and come back as ``interfaces``.
    First-order meshes only: the file format's second-order cells and hexahedra are not written,
    and such a mesh raises ``TypeError``. ``physical`` fixes the boundary tags by name;
    region tags follow after the largest boundary tag, and interface tags after those. Each physical group gets its
    own elementary entity, numbered from 1 per dimension in the order the groups are
    written (a cell outside every region gets the next one): Gmsh keeps physical groups
    per entity, so groups sharing one would come back merged after Gmsh saves the file.

    Every name written must come back unchanged from ``read_msh`` and from Gmsh, so a
    name that is not a ``str`` raises ``TypeError`` and one with a double quote, NUL, a
    line break or a lone surrogate, an empty one or one over ``MAX_NAME_BYTES`` bytes in
    UTF-8 raises ``ValueError``; so do two equal region names. A ``physical`` tag must be
    an ``int``, not 0 and not shared by two names.

    Every boundary name must come back from ``read_msh``, which builds boundary tags and
    regions from elements: so ``physical``, when given, must hold exactly the names of
    ``mesh.boundary`` (and of ``mesh.boundary_edges``), and a boundary name or region that
    would be written without elements raises ``ValueError``. A solid boundary gets the
    exterior faces whose three nodes lie in its node set, wound so that its normal points
    out of the mesh, so the read-back mesh passes ``Mesh3D.check``; an exterior face whose
    nodes lie in the node sets of two names raises ``ValueError`` naming both, since a face
    is written under one group and the other name would come back smaller. A mesh with
    ``interior_faces`` raises ``ValueError``: ``read_msh`` does not read a surface inside one
    region, so the names would be lost. All of this is checked before the file is opened.
    """
    if not isinstance(mesh, (Mesh, Mesh3D)):
        raise TypeError(f"write_msh takes a first-order galerkin.Mesh or Mesh3D, not {type(mesh).__name__}: second-order "
                        "cells and hexahedra are not written")
    is3d = hasattr(mesh, "tets")
    if is3d and mesh.interior_faces:
        raise ValueError(f"write_msh: mesh.interior_faces {sorted(mesh.interior_faces)} would not be written, and read_msh does "
                         "not read surfaces inside a region: clear mesh.interior_faces to write the mesh without them")
    cells = mesh.tets if is3d else mesh.triangles
    cell_type, dim = (_TET, 3) if is3d else (_TRI, 2)
    face_type = _TRI if is3d else _LINE
    nodes = mesh.nodes if is3d else np.column_stack(
        [mesh.nodes, np.zeros(len(mesh.nodes))])

    if physical:
        for name in physical:
            _check_name("a key of physical", name)
        _check_tags(physical)
    else:
        for name in mesh.boundary:
            _check_name("a key of mesh.boundary", name)
    physical = physical or {name: i + 1 for i, name in enumerate(sorted(mesh.boundary))}
    _refuse_unwritten_names(mesh, physical, is3d)
    first_cell_tag = (max(physical.values()) + 1) if physical else 1

    # one physical group per region when the mesh carries them, else "domain"
    region_names = getattr(mesh, "region_names", None)
    regions = getattr(mesh, "regions", None)
    if regions is not None and region_names is not None:
        for i, name in enumerate(region_names):
            _check_name(f"mesh.region_names[{i}]", name)
            if name in region_names[:i]:
                # one physical group per name: the earlier region would be written unnamed
                raise ValueError(
                    f"write_msh: mesh.region_names[{i}] is also mesh.region_names"
                    f"[{list(region_names).index(name)}]; a .msh file has one physical group "
                    f"per name, so one region would come back named by its tag; got {name!r}")
        cell_groups = {name: first_cell_tag + i for i, name in enumerate(region_names)}
        region_tags = np.array([first_cell_tag + i for i in range(len(region_names))] + [0])
        cell_tags = region_tags[np.where(regions < 0, len(region_names), regions)]
    else:
        cell_groups = {"domain": first_cell_tag}
        cell_tags = np.full(len(cells), first_cell_tag)

    # surface elements carrying the boundary tags
    faces, face_tags = [], []
    if is3d:
        # outward-wound, in the same order as boundary_faces(): read_msh keeps the
        # winding as written and Mesh3D.check() refuses inward faces
        exterior = mesh.outward_boundary_faces()
        inside = {name: np.isin(exterior, mesh.boundary[name]).all(axis=1) for name in physical}
        _refuse_shared_faces(inside)
        between = _interface_groups(mesh, physical)
        for f, *hits in zip(exterior, *inside.values()):
            for (name, tag), hit in zip(physical.items(), hits):
                if hit:
                    faces.append(f); face_tags.append(tag)
                    break
    else:
        for name, tag in physical.items():
            for e in mesh.boundary_edges.get(name, []):
                faces.append(e); face_tags.append(tag)

    _refuse_empty_groups(physical, face_tags, cell_groups, cell_tags, is3d)
    if is3d and between:
        after = max(cell_groups.values()) + 1
        physical = {**physical, **{name: after + i for i, name in enumerate(between)}}
        for name, group in between.items():
            faces.extend(group)
            face_tags.extend([physical[name]] * len(group))

    # LF on every OS: text mode would write CRLF on Windows, so the file's bytes, and
    # tools that split it at LF, would depend on the OS that wrote it
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        fh.write(f"$PhysicalNames\n{len(physical) + len(cell_groups)}\n")
        for name, tag in sorted(physical.items(), key=lambda kv: kv[1]):
            fh.write(f'{dim - 1} {tag} "{name}"\n')
        for name, tag in cell_groups.items():
            fh.write(f'{dim} {tag} "{name}"\n')
        fh.write("$EndPhysicalNames\n")

        fh.write(f"$Nodes\n{len(nodes)}\n")
        for i, p in enumerate(nodes, start=1):
            fh.write("%d %r %r %r\n" % (i, float(p[0]), float(p[1]), float(p[2])))
        fh.write("$EndNodes\n")

        # one elementary entity per physical group and dimension, numbered from 1 in the
        # order the groups are listed: Gmsh keeps the physical groups of an entity, not of
        # an element, so groups sharing an entity would come back merged
        face_entity = {tag: i + 1 for i, tag in enumerate(physical.values())}
        cell_entity = {tag: i + 1 for i, tag in enumerate(cell_groups.values())}
        cell_entity[0] = len(cell_groups) + 1
        fh.write(f"$Elements\n{len(faces) + len(cells)}\n")
        n = 0
        for f, tag in zip(faces, face_tags):
            n += 1
            fh.write(f"{n} {face_type} 2 {tag} {face_entity[tag]} "
                     + " ".join(str(int(v) + 1) for v in f) + "\n")
        for c, tag in zip(cells, cell_tags):
            n += 1
            fh.write(f"{n} {cell_type} 2 {int(tag)} {cell_entity[int(tag)]} "
                     + " ".join(str(int(v) + 1) for v in c) + "\n")
        fh.write("$EndElements\n")
