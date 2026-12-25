# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``geometry.mesh_file``: a tetrahedral mesh from a file beside the document, instead of a described geometry (format 0.3).

The file lies below the document's folder. It is opened folder by folder without following links, checked on the open file and read once into
memory; its SHA-256, the mesh and every message come from those bytes. Nothing is dropped or joined in silence: elements that are not linear
tetrahedra, elements in no region or in two, and bodies that touch without sharing nodes are refused by name.
See docs/packages/simcase/mesh_file.md.
"""

from __future__ import annotations

import errno
import hashlib
import itertools
import os
import re
import stat
from collections import Counter
from contextlib import contextmanager
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path

import numpy as np

from .diagnostics import DocumentError

WHERE = "geometry.mesh_file"
FORMATS = ("abaqus", "exodus", "gmsh", "nastran")
#: the types that read a mesh file
TYPES = ("mechanics.cyclic_elasticity3d", "mechanics.cyclic_modes3d", "mechanics.elasticity3d", "mechanics.modes3d", "thermal.steady3d")
CYCLIC = TYPES[:2]
#: the largest file in bytes, and the most tetrahedra
MAXIMUM_BYTES, MAXIMUM_TETRAHEDRA = 200_000_000, 2_000_000
#: the largest node number of a Gmsh file, whose reader keeps a table up to it
MAXIMUM_NUMBER = 20_000_000
#: a tetrahedron is flat below this volume over the cube of its longest edge
FLAT = 1e-12
#: faces of two bodies touch when they are nearer than this part of the longer edge of the two (a cylinder of 12 sides in a bore: 0.065)
TOUCH = 0.1
#: and when their outward normals are opposed by more than this
OPPOSED = -0.5
OUTER = "outer"
_SAFE_OPEN = os.open in os.supports_dir_fd and hasattr(os, "O_NOFOLLOW")
#: set by the MCP server for the command line that it starts: a document that comes through it names no file
NOT_HERE = "OPENPHYSICS_NO_MESH_FILE"
_GMSH_READ = {1: 2, 2: 3, 4: 4, 15: 1}
_GMSH_NAMES = {3: "quadrangle", 5: "hexahedron", 6: "prism", 7: "pyramid", 8: "second-order line", 9: "second-order triangle", 10: "second-order quadrangle",
               11: "second-order tetrahedron", 12: "second-order hexahedron", 13: "second-order prism", 14: "second-order pyramid"}


def refuse(message, key="", code="E-MESH-FILE"):
    path = WHERE + (f".{key}" if key else "")
    raise DocumentError(f"{path}: {message}", path=path, code=code)


class Held:
    """The bytes of a file, given to a reader in place of its path."""

    def __init__(self, data: bytes, name: str):
        self.data, self.name = data, name

    def __str__(self):
        return self.name


# ----------------------------------------------------------------------------- opening

def parts_of(path) -> list:
    """The names of a relative path, or a refusal: the form is judged before anything is looked up."""
    if not isinstance(path, str) or not path:
        refuse("give the name of a file below the document's folder", "path")
    if "\\" in path:
        refuse("write the path with /, not with a backslash", "path")
    if any(ord(c) < 32 for c in path):
        refuse("the path holds a control character", "path")
    if path.startswith("/") or re.match(r"[A-Za-z]:", path) or path.startswith("~"):
        refuse("give a path below the document's folder, not an absolute one", "path")
    parts = path.split("/")
    if any(p in ("", ".", "..") for p in parts):
        refuse('the path may not hold "..", "." or an empty name: the file lies below the document\'s folder', "path")
    return parts


def read_below(folder, path) -> bytes:
    """The bytes of the regular file ``path`` below ``folder``; no link is followed and no other kind of file is opened to be read."""
    parts = parts_of(path)
    if not _SAFE_OPEN:
        refuse("a mesh file is not read on this operating system yet: that it lies below the document's folder cannot be checked safely here. Read the mesh "
               "in Python", "path")
    base = os.O_RDONLY | os.O_CLOEXEC
    try:
        here = os.open(folder, base | os.O_DIRECTORY)
    except OSError as exc:
        refuse(f"the document's folder cannot be opened ({exc.strerror})", "path")
    try:
        for i, part in enumerate(parts):
            last = i == len(parts) - 1
            shown = "/".join(parts[:i + 1])
            try:
                there = os.open(part, base | os.O_NOFOLLOW | (os.O_NONBLOCK if last else os.O_DIRECTORY), dir_fd=here)
            except (OSError, ValueError) as exc:
                refuse(_not_opened(here, part, shown, exc, last), "path")
            os.close(here)
            here = there
        about = os.fstat(here)
        if not stat.S_ISREG(about.st_mode):
            refuse(f"{path!r} is a folder or a device, not a file", "path")
        if about.st_size > MAXIMUM_BYTES:
            refuse(f"{path!r} has {about.st_size:,} bytes; the limit is {MAXIMUM_BYTES:,}", "path")
        taken = []
        left = MAXIMUM_BYTES + 1                                 # a file that grows while it is read does not pass either
        while left > 0:
            block = os.read(here, min(left, 1 << 24))
            if not block:
                break
            taken.append(block)
            left -= len(block)
    except OSError as exc:
        refuse(f"{path!r} cannot be read ({exc.strerror})", "path")
    finally:
        os.close(here)
    data = b"".join(taken)
    if len(data) > MAXIMUM_BYTES:
        refuse(f"{path!r} has more than {MAXIMUM_BYTES:,} bytes, the limit", "path")
    return data


def _not_opened(folder, part, shown, exc, last) -> str:
    try:
        if stat.S_ISLNK(os.stat(part, dir_fd=folder, follow_symlinks=False).st_mode):
            return f"{shown!r} is a link, and links are not followed, wherever they point; put the file itself below the document's folder"
    except (OSError, ValueError):
        pass
    if getattr(exc, "errno", None) == errno.ENOENT:
        return f"there is no {shown!r} below the document's folder"
    if getattr(exc, "errno", None) == errno.ENOTDIR and not last:
        return f"{shown!r} is not a folder"
    return f"{shown!r} cannot be opened ({getattr(exc, 'strerror', None) or exc})"


# ----------------------------------------------------------------------------- what the file holds, before it is parsed

def _not_read(found: dict):
    if found:
        said = ", ".join(f"{count:,} {name}" for name, count in sorted(found.items()))
        refuse(f"the file holds elements that are not read: {said}. Only linear (4-node) tetrahedra are, with triangles as names of faces; leaving the others "
               "out would leave a part of the body out", "path")


def _too_many(count):
    if count > MAXIMUM_TETRAHEDRA:
        refuse(f"the file has {count:,} tetrahedra; the limit is {MAXIMUM_TETRAHEDRA:,}", "path", "E-MESH-COUNT")


def _census_abaqus(data):
    from .mesh_formats import _ABAQUS_SURFACE_TRIANGLES
    other, tets = {}, 0
    starts = [m.start() for m in re.finditer(rb"(?m)^[ \t]*\*(?!\*)", data)] + [len(data)]
    for a, b in zip(starts[:-1], starts[1:]):
        head = data[a:b].split(b"\n", 1)[0].decode("latin-1").upper().replace(" ", "").replace("\t", "").strip()
        if re.search(r",INPUT=", head):
            refuse(f"the file names another file ({head[:60]}), which is not read; put everything into one file", "path")
        if head.startswith("*ELEMENT,") or head == "*ELEMENT":
            kind = re.search(r",TYPE=([^,]*)", head)
            kind = kind.group(1) if kind else "(no type)"
            count = data.count(b"\n", a, b) - (0 if data[b - 1:b] != b"\n" else 1) if b > a else 0
            if kind == "C3D4":
                tets += count
            elif kind not in _ABAQUS_SURFACE_TRIANGLES:
                other[f"elements of type {kind}"] = other.get(f"elements of type {kind}", 0) + max(count, 1)
        elif head.startswith("*GRDSET"):
            break
    _not_read(other)
    _too_many(tets)


def _census_nastran(data):
    from .mesh_formats import _NASTRAN_REFUSED_ELEMENTS
    names = {}
    for m in re.finditer(rb"(?m)^([A-Za-z][A-Za-z0-9]*)\*?[ ,\t]", data):
        name = m.group(1).decode("ascii").upper()
        names[name] = names.get(name, 0) + 1
    _not_read({f"{name} cards": count for name, count in names.items() if name in _NASTRAN_REFUSED_ELEMENTS})
    if "GRDSET" in names:
        for m in re.finditer(rb"(?mi)^GRDSET(\*?)([^\n]*)", data):
            text = m.group(2).decode("latin-1")
            system = text.split(",")[2:3] if "," in text else [text[8:16]]
            if system and system[0].strip() not in ("", "0"):
                refuse(f"GRDSET puts the nodes into coordinate system {system[0].strip()}; only the basic system is read", "path")
    _too_many(names.get("CTETRA", 0))
    if "ENDDATA" not in names and not re.search(rb"(?mi)^ENDDATA\s*\Z", data):
        refuse("the file does not end with ENDDATA, so it may be cut off", "path")


def _section(data, name):
    """``(first, last)`` of the bytes between $name and $Endname; both 0 without the section."""
    found = [m.end() for m in re.finditer(rb"(?m)^[ \t]*\$" + name + rb"[ \t\r]*\n", data)]
    if not found:
        return 0, 0
    if len(found) > 1:
        refuse(f"the file has {len(found)} ${name.decode()} sections; one is read", "path")
    last = data.find(b"$End" + name, found[0])
    if last < 0:
        refuse(f"the file ends inside its ${name.decode()} section", "path")
    return found[0], last


_LINE = re.compile(rb"[^\n]*\n")
_ELEMENT = re.compile(rb"(?m)^[ \t]*[0-9]+[ \t]+([0-9]+)[ \t]")                  # number and kind


def _skipped(lines, count):
    """Go past ``count`` lines; a shorter section is refused."""
    if count < 0 or sum(1 for _ in itertools.islice(lines, count)) != count:
        raise ValueError


def _census_gmsh(data):
    """Line by line on the bytes, so that a file that is too large is refused before anything as large as the file is built from it."""
    first = data[slice(*_section(data, b"MeshFormat"))].split()
    if len(first) < 2:
        refuse("the file has no $MeshFormat section, so it is no Gmsh mesh", "path")
    form = first[0].decode("latin-1")
    if first[1] != b"0":
        refuse("the file is a binary Gmsh mesh; write it as ASCII (Mesh.Binary = 0)", "path")
    if form not in ("2", "2.0", "2.1", "2.2", "4.1"):
        refuse(f"the file has Gmsh format {form}; formats 2.2 and 4.1 are read", "path")
    kinds, twice = {}, 0
    try:
        lines = _LINE.finditer(data, *_section(data, b"Elements"))
        count = int(next(lines)[0].split()[0])
        if form == "4.1":
            volumes = _volumes_with_two_groups(data[slice(*_section(data, b"Entities"))])
            for _ in range(count):
                dim, entity, kind, number = (int(v) for v in next(lines)[0].split())
                kinds[kind] = kinds.get(kind, 0) + number
                twice += number if dim == 3 and entity in volumes else 0
                _skipped(lines, number)
            largest = int(next(_LINE.finditer(data, *_section(data, b"Nodes")))[0].split()[3])
        else:
            found = Counter(m[1] for m in _ELEMENT.finditer(data, *_section(data, b"Elements")))
            kinds = {int(kind): n for kind, n in found.items()}
            if sum(kinds.values()) != count:
                raise ValueError
            lines = _LINE.finditer(data, *_section(data, b"Nodes"))
            next(lines)
            largest = max((int(line[0].split(None, 1)[0]) for line in lines if line[0].strip()), default=0)
    except (ValueError, IndexError, StopIteration):
        refuse("the file ends too early, or its $Nodes and $Elements sections do not hold what they announce", "path")
    _not_read({f"{_GMSH_NAMES.get(kind, f'type {kind}')} elements": n for kind, n in kinds.items() if kind not in _GMSH_READ})
    if twice:
        refuse(f"{twice:,} tetrahedra lie in two physical volumes; each may be in one", "path")
    _too_many(kinds.get(4, 0))
    if largest > MAXIMUM_NUMBER:
        refuse(f"the file has node number {largest:,}; the largest that is read is {MAXIMUM_NUMBER:,}. Renumber the mesh", "path")


def _volumes_with_two_groups(text) -> set:
    lines = [line.split() for line in text.split(b"\n") if line.strip()]
    if not lines:
        return set()
    points, curves, surfaces, volumes = (int(v) for v in lines[0])
    skip = 1 + points + curves + surfaces
    return {int(row[0]) for row in lines[skip:skip + volumes] if int(row[7]) > 1}


def _census_exodus(held):
    """The number of elements in the header; the reader refuses other kinds of elements by name."""
    from .mesh_formats import _exodus_open
    file = _exodus_open(held, "read_exodus")
    try:
        _too_many(int(file.dimensions.get("num_elem") or 0))
    finally:
        file.close()


# ----------------------------------------------------------------------------- the mesh

@dataclass
class MeshFile:
    """What ``geometry.mesh_file`` gave: the mesh in metres and what the summary says of the file."""

    mesh: object                                # galerkin.Mesh3D
    materials: dict                             # region -> material
    about: dict
    touching: list = field(default_factory=list)


def _parse(held, form, regions):
    """``(nodes, tetrahedra, region of each, region names, {face name: (F, 3)}, names of faces inside, tetrahedra turned)`` in the
    file's unit."""
    from . import mesh_formats
    if form == "gmsh":
        _census_gmsh(held.data)
        from galerkin.gmsh import read_msh
        mesh = read_msh(held)
        tets = getattr(mesh, "tets", None)
        if tets is None or not len(tets):
            refuse("the file holds no tetrahedra", "path")
        if mesh.regions is None:
            refuse("some tetrahedra lie in no physical volume, so they have no name and no material; give every volume a physical group", "path")
        faces = dict(mesh.tagged_faces)
        inside = [name for pair, name in (getattr(mesh, "interface_names", None) or {}).items()]
        return np.asarray(mesh.nodes), np.asarray(tets), np.asarray(mesh.regions), list(mesh.region_names), faces, inside, mesh._turned
    if form == "abaqus":
        _census_abaqus(held.data)
        mesh = mesh_formats.read_abaqus(held, regions=regions)
    elif form == "nastran":
        _census_nastran(held.data)
        mesh = mesh_formats.read_nastran(held)
    else:
        _census_exodus(held)
        mesh = mesh_formats.read_exodus(held)
    return (np.asarray(mesh.nodes), np.asarray(mesh.tetrahedra), np.asarray(mesh.regions), list(mesh.region_names),
            {name: np.asarray(f) for name, f in mesh.boundary_faces.items()}, [], mesh._turned)


def _outward(tets):
    """``(exterior faces wound outward (F, 3), their tetrahedra, the largest number of tetrahedra on one face)``."""
    from galerkin.mesh3d import OUTWARD_FACES
    faces = tets[:, OUTWARD_FACES].reshape(-1, 3)
    key = np.sort(faces, axis=1)
    order = np.lexsort(key.T[::-1])
    ordered = key[order]
    new = np.r_[True, np.any(ordered[1:] != ordered[:-1], axis=1)]
    first = np.flatnonzero(new)
    count = np.diff(np.r_[first, len(order)])
    alone = order[first[count == 1]]
    alone.sort()
    return faces[alone], alone // 4, count


def _row_keys(faces, base):
    f = np.sort(np.asarray(faces, dtype=np.int64).reshape(-1, 3), axis=1)
    return f[:, 0] * base * base + f[:, 1] * base + f[:, 2]


def load(doc, folder) -> MeshFile:
    """Read the file that the document names, below ``folder``, and check it."""
    block = doc.si["geometry"]["mesh_file"]
    form, path = block["format"], block["path"]
    data = read_below(folder, path)
    digest = hashlib.sha256(data).hexdigest()
    given = block.get("sha256")
    if given is not None:
        if not re.fullmatch(r"[0-9a-fA-F]{64}", given):
            refuse("give the 64 hexadecimal digits of the file's SHA-256", "sha256")
        if given.lower() != digest:
            refuse(f"{path!r} is not the file that the document was written for: its SHA-256 is {digest}", "sha256")
    held = Held(data, path)
    regions = dict(block["regions"])
    if not regions:
        refuse("name the material of every region of the file", "regions", "E-KEY-MISSING")
    try:
        with np.errstate(all="ignore"):                          # not finite coordinates are refused below
            nodes, tets, region, names, faces, inside, turned = _parse(held, form, list(regions) if form == "abaqus" else None)
    except DocumentError:
        raise
    except RecursionError:
        raise
    except Exception as exc:                                     # a damaged file may fail anywhere in a reader
        text = str(exc) or type(exc).__name__
        text = re.sub(r"^read_\w+: ", "", text).replace("; pass regions=[...] with the sets that are the regions", "; name in regions the sets that are the regions")
        text = text.replace("; pass regions=[...]", "")
        label = {"abaqus": "an Abaqus", "exodus": "an Exodus", "gmsh": "a Gmsh", "nastran": "a Nastran"}[form]
        refuse(f"{path!r} is not {label} mesh that can be read: {text[:400]}", "regions" if "region set" in text or "sets that are the regions" in text else "path")
    return _checked(doc, block, nodes, tets, region, names, faces, inside, {
        "path": path, "format": form, "bytes": len(data), "sha256": digest}, regions, turned)


def _checked(doc, block, nodes, tets, region, names, faces, inside, about, regions, turned) -> MeshFile:
    from galerkin.mesh3d import Mesh3D
    from physmat import units
    _too_many(len(tets))
    bad = np.flatnonzero(~np.isfinite(nodes).all(axis=1))
    if len(bad):
        refuse(f"{len(bad):,} nodes have a coordinate that is not a finite number, the first is number {int(bad[0]) + 1} in the file's order", "path")
    present = [names[i] for i in np.unique(region)]
    seen = {}
    for name in [*names, *faces, *inside]:
        other = seen.setdefault((name in names, name.casefold()), name)
        if other != name:
            refuse(f"the names {other!r} and {name!r} differ only in capitals; give them different names", "path")
    missing = [n for n in present if n not in regions]
    unknown = [n for n in regions if n not in present]
    if missing or unknown:
        said = [f"{', '.join(map(repr, missing))} of the file has no material"] * bool(missing) + [f"the file has no region {', '.join(map(repr, unknown))}"] * bool(unknown)
        refuse(f"{'; '.join(said)}. Its regions are {', '.join(map(repr, present))}", "regions", "E-SELECTION-UNKNOWN")
    if tets.min(initial=0) < 0:
        refuse("an element uses a node that the file does not define", "path")
    # nodes that no tetrahedron uses
    used = np.unique(tets)
    unused = len(nodes) - len(used)
    if unused:
        place = np.full(len(nodes), -1, dtype=np.int64)
        place[used] = np.arange(len(used))
        for name, f in faces.items():
            if len(f) and place[f].min() < 0:
                refuse(f"the face {name!r} uses nodes of no tetrahedron", "path")
        nodes, tets, faces = nodes[used], place[tets], {k: place[np.asarray(f, dtype=np.int64)] for k, f in faces.items()}
    corner = nodes[tets]
    edges = corner[:, [1, 2, 3, 2, 3, 3]] - corner[:, [0, 0, 0, 1, 1, 2]]
    longest = np.sqrt(np.einsum("tec,tec->te", edges, edges)).max(axis=1)
    volume = np.einsum("ti,ti->t", edges[:, 0], np.cross(edges[:, 1], edges[:, 2])) / 6
    flat = np.flatnonzero(np.abs(volume) <= FLAT * longest ** 3)
    if len(flat):
        refuse(f"{len(flat):,} tetrahedra have no volume, the first in region {names[region[flat[0]]]!r} at "
               f"{_point(corner[flat[0]].mean(axis=0))} {block['length_unit']}", "path")
    four = np.sort(tets, axis=1)
    order = np.lexsort(four.T)
    double = int(np.count_nonzero(np.all(four[order][1:] == four[order][:-1], axis=1)))
    if double:
        refuse(f"{double:,} tetrahedra are in the file twice, as when they lie in two regions; each may be in one", "path")
    if np.any(volume < 0):
        tets = np.where((volume < 0)[:, None], tets[:, [0, 1, 3, 2]], tets)
    skin, owner, count = _outward(tets)
    if count.max(initial=0) > 2:
        refuse(f"{int(np.count_nonzero(count > 2)):,} triangles belong to more than two tetrahedra: parts of the mesh overlap", "path")
    # the names of the faces
    base = np.int64(len(nodes))
    key = _row_keys(skin, base)
    order = np.argsort(key)
    tagged, taken = {}, np.full(len(skin), -1)
    for name, f in faces.items():
        if not len(f):
            continue
        k = np.unique(_row_keys(f, base))
        at = np.searchsorted(key[order], k).clip(max=len(skin) - 1)
        row = order[at]
        lost = int(np.count_nonzero(key[row] != k))
        if lost:
            refuse(f"{lost:,} of the {len(k):,} triangles of the face {name!r} do not lie on the surface of the body", "path")
        both = row[taken[row] >= 0]
        if len(both):
            refuse(f"the faces {list(tagged)[taken[both[0]]]!r} and {name!r} share {len(both):,} triangles; each triangle may have one name", "path")
        taken[row] = len(tagged)
        tagged[name] = skin[row]
    free = taken < 0
    if free.any():
        if OUTER in tagged:
            refuse(f"the file has a face named {OUTER!r}, and {int(free.sum()):,} surface triangles without a name, which would get that name; rename the "
                   "face or name the others", "path")
        tagged[OUTER] = skin[free]
    touching = _touching(nodes, tets, skin, owner, region, names)
    if touching and block.get("unjoined") != "intended":
        refuse(_touch_words(touching, block["length_unit"]) + ". Heat, force and displacement do not pass there. Join the meshes at common nodes, or give "
               '"unjoined": "intended" if the bodies are meant to be apart', "path", "E-MESH-UNJOINED")
    factor = float(Fraction(units.length_to_pm(1, block["length_unit"]).picometres, 10 ** 12))
    mesh = Mesh3D(nodes * factor, tets, regions=region.astype(np.int64), region_names=names, tagged_faces=tagged)
    mesh.boundary = {name: np.unique(f) for name, f in tagged.items()}
    low, high = nodes.min(axis=0), nodes.max(axis=0)
    about.update(length_unit=block["length_unit"], nodes=int(len(nodes)), tetrahedra=int(len(tets)),
                 bounding_box={"length_unit": block["length_unit"], "low": [float(v) for v in low], "high": [float(v) for v in high]},
                 faces={name: int(len(f)) for name, f in tagged.items()}, inverted_tetrahedra=turned + int(np.count_nonzero(volume < 0)), unused_nodes=int(unused),
                 worst_quality=float((6 * np.sqrt(2) * np.abs(volume) / longest ** 3).min()), unjoined=[t for t in touching])
    return MeshFile(mesh, {n: regions[n] for n in names if n in regions}, about, touching)


def _point(x):
    return "(" + ", ".join(f"{v:.6g}" for v in x) + ")"


def _touching(nodes, tets, skin, owner, region, names) -> list:
    """The pairs of bodies, by shared nodes, whose faces lie on each other: [{"regions", "triangles", "area", "largest_gap"}] in the file's unit."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    rows = np.repeat(tets[:, :1], 3, axis=1).ravel()
    count, label = connected_components(coo_matrix((np.ones(len(rows)), (rows, tets[:, 1:].ravel())), shape=(len(nodes), len(nodes))), directed=False)
    if count < 2:
        return []
    corner = nodes[skin]
    body, centre = label[skin[:, 0]], corner.mean(axis=1)
    normal = np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0])
    area = np.linalg.norm(normal, axis=1) / 2
    normal /= np.maximum(2 * area, 1e-300)[:, None]
    edge = np.linalg.norm(corner - np.roll(corner, 1, axis=1), axis=2).max(axis=1)
    reach = np.linalg.norm(corner - centre[:, None], axis=2).max(axis=1)
    found = {}
    # Triangles of like size together, so that a few large ones do not make every search wide.
    level = np.floor(np.log2(np.maximum(reach, 1e-300))).astype(int)
    for value in np.unique(level):
        those = np.flatnonzero(level == value)
        tree, wide = cKDTree(centre[those]), float(reach[those].max())
        for part in np.array_split(np.arange(len(skin)), max(1, len(skin) // 20000)):
            near = tree.query_ball_point(centre[part], wide + TOUCH * np.maximum(edge[part], float(edge[those].max())))
            size = np.fromiter(map(len, near), dtype=np.int64, count=len(near))
            if not size.sum():
                continue
            one, two = np.repeat(part, size), those[np.concatenate([np.asarray(n, dtype=np.int64) for n in near if n])]
            keep = body[one] != body[two]
            one, two = one[keep], two[keep]
            keep = np.einsum("ij,ij->i", normal[one], normal[two]) < OPPOSED
            one, two = one[keep], two[keep]
            if not len(one):
                continue
            gap = _distance(centre[one], corner[two])
            keep = gap <= TOUCH * np.maximum(edge[one], edge[two])
            for i, j, g in zip(one[keep].tolist(), two[keep].tolist(), gap[keep].tolist()):
                a, b = body[i], body[j]
                pair = found.setdefault((min(a, b), max(a, b)), {"names": set(), "faces": {}, "gaps": {}})
                pair["names"].add(tuple(sorted((names[region[owner[i]]], names[region[owner[j]]]))))
                pair["faces"][i] = float(area[i])
                pair["gaps"][i] = min(pair["gaps"].get(i, np.inf), g)
    out = []
    for (a, _b), pair in sorted(found.items()):
        mine = [v for i, v in pair["faces"].items() if body[i] == a]
        other = [v for i, v in pair["faces"].items() if body[i] != a]
        out.append({"regions": sorted({n for p in pair["names"] for n in p}), "triangles": len(pair["faces"]), "area": max(sum(mine), sum(other)), "largest_gap": max(pair["gaps"].values())})
    return out


def _distance(point, triangle):
    """The distance of each point from its triangle (Ericson's closest point, for many at once)."""
    a, b, c = triangle[:, 0], triangle[:, 1], triangle[:, 2]
    ab, ac, n = b - a, c - a, np.cross(b - a, c - a)
    size = np.maximum(np.einsum("ij,ij->i", n, n), 1e-300)
    ap = point - a
    v = np.einsum("ij,ij->i", np.cross(ap, ac), n) / size
    w = np.einsum("ij,ij->i", np.cross(ab, ap), n) / size
    inside = (v >= 0) & (w >= 0) & (v + w <= 1)
    best = np.where(inside, np.abs(np.einsum("ij,ij->i", ap, n)) / np.sqrt(size), np.inf)
    for p, q in ((a, b), (b, c), (c, a)):
        d = q - p
        t = np.clip(np.einsum("ij,ij->i", point - p, d) / np.maximum(np.einsum("ij,ij->i", d, d), 1e-300), 0, 1)
        best = np.minimum(best, np.linalg.norm(point - p - t[:, None] * d, axis=1))
    return best


def _touch_words(touching, unit) -> str:
    said = []
    for t in touching[:3]:
        who = f"two bodies of region {t['regions'][0]!r}" if len(t["regions"]) == 1 else "bodies of the regions " + " and ".join(map(repr, t["regions"]))
        said.append(f"{who} touch over {t['area']:.4g} {unit}^2 ({t['triangles']:,} triangles, up to {t['largest_gap']:.3g} {unit} apart)")
    more = f", and {len(touching) - 3} more pairs" if len(touching) > 3 else ""
    return "; ".join(said) + more + " but share no nodes, so they are not joined"


# ----------------------------------------------------------------------------- the document's side

class Component:
    """What stands in a document with a mesh file for the ``3d`` component that the 3D kinds read."""

    from_file = True
    dimension, features, selections, boundary_tags, footprints, name = "3d", (), {}, (), (), "mesh_file"
    background = {"material": None}


def is_file(comp) -> bool:
    return getattr(comp, "from_file", False)


def of(doc) -> MeshFile:
    """The document's mesh file, read at the first call and kept: later changes of the file do not enter this document."""
    if doc.mesh_source is None:
        if os.environ.get(NOT_HERE):
            refuse("a mesh file is not read through the MCP server; run the document on the command line or with Document.load", "path")
        if doc.base_directory is None:
            refuse("a document with a mesh file is read from a file (Document.load, or the command line), whose folder the path is relative to; this one came "
                   "without a folder", "path")
        doc.mesh_source = load(doc, doc.base_directory)
    touching = doc.mesh_source.touching
    if touching and doc._diagnostics is not None and not any(d.code == "W-MESH-UNJOINED" for d in doc.diagnostics):
        from physmat.units import Diagnostic
        about = doc.mesh_source.about
        doc.diagnostics.append(Diagnostic("W-MESH-UNJOINED", f"{WHERE}.unjoined", _touch_words(touching, about["length_unit"]) + ', as "unjoined": "intended" says'))
    return doc.mesh_source


@contextmanager
def reworded(doc):
    """Within it, a refusal that asks for another ``mesh.element_size`` names the mesh file instead."""
    try:
        yield
    except DocumentError as exc:
        cut = (((doc.data.get("geometry") or {}).get("mesh_file") or {}).get("cut_faces") or ()) if doc.geometry_model is None else ()
        text = str(exc)
        if len(cut) == 2 and ("'cut_low'" in text or "'cut_high'" in text):          # the solver's names of the two faces
            where = f"{WHERE}.cut_faces"
            text = text.split(": ", 1)[-1].split(" (E-")[0].replace("'cut_low'", repr(cut[0])).replace("'cut_high'", repr(cut[1])).replace("the two tags in cut_faces", "the two names")
            raise DocumentError(f"{where}: {text}", path=where, code=exc.code) from exc
        if exc.path is None or not exc.path.startswith("mesh.") or not is_file(doc.component if doc.geometry_model is None else None):
            raise
        text = re.sub(r"[;,.] ?[^;,.]*mesh\.element_size[^;,.]*$", "", re.sub(r"^mesh\.element_size: ", "", str(exc).split(" (E-")[0]))
        raise DocumentError(f"{WHERE}.path: {text}. Give a mesh with fewer tetrahedra", path=f"{WHERE}.path", code=exc.code) from exc


def entry(doc) -> dict:
    """The summary's ``mesh_file``: what was read; empty for a document that describes its geometry."""
    return {} if doc.mesh_source is None else {"mesh_file": dict(doc.mesh_source.about)}


def line(doc) -> str:
    about = of(doc).about
    low, high = about["bounding_box"]["low"], about["bounding_box"]["high"]
    size = " x ".join(f"{b - a:.6g}" for a, b in zip(low, high))
    return (f"  mesh file {about['path']} ({about['format']}, {about['bytes']:,} bytes, SHA-256 {about['sha256'][:16]}...): {about['nodes']:,} nodes, "
            f"{about['tetrahedra']:,} tetrahedra, {size} {about['length_unit']}, worst quality {about['worst_quality']:.3g}")


def refusal(tree):
    """``(path, message)`` for a type that takes no mesh file, or keys beside the block; None if it does."""
    physics = tree.get("physics")
    entries = physics if isinstance(physics, dict) else {}
    for name, entry in entries.items():
        kind = entry.get("type") if isinstance(entry, dict) else None
        if kind not in TYPES or len(entries) != 1:
            return WHERE, f"{WHERE}: a mesh file is read by {', '.join(TYPES)}, one of them alone in the document, and not by {kind!r} (physics.{name}.type)"
        block = tree["geometry"].get("mesh_file")
        if isinstance(block, dict) and ("cut_faces" in block) != (kind in CYCLIC):
            where = f"{WHERE}.cut_faces"
            return (where, f"{where}: name the two cut faces of the sector, [low, high]: the rotation by 360/sector_count degrees about rotation_axis takes the "
                    "first to the second") if kind in CYCLIC else (where, f"{where}: only a sector of a wheel has cut faces (mechanics.cyclic_modes3d, "
                                                                   "mechanics.cyclic_elasticity3d)")
        mesh = tree.get("mesh")
        for key in mesh if isinstance(mesh, dict) else ():
            return f"mesh.{key}", f"mesh.{key}: the mesh is that of the file; leave the mesh block out"
    return None


def slots(leaf, obj, listed) -> list:
    """The slots of the block (``simcase.slots`` gives its own builders)."""
    g = "geometry<mesh_file>.mesh_file"
    return [obj(g, required=True), leaf(f"{g}.path", "string", required=True), leaf(f"{g}.format", "enum", values=list(FORMATS), required=True),
            leaf(f"{g}.length_unit", "length_unit", required=True), leaf(f"{g}.sha256", "string"),
            obj(f"{g}.regions", required=True), leaf(f"{g}.regions.*", "ref", required=True),
            listed(f"{g}.cut_faces"), leaf(f"{g}.cut_faces[]", "string"), leaf(f"{g}.unjoined", "enum", values=["intended"])]


def base_of(path) -> Path:
    """The folder of a document's file."""
    return Path(path).resolve().parent
