# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Abaqus input and Nastran bulk data meshes of a ``meshine.TetMesh``, region and boundary tags kept.

Four functions, standard library and numpy only (no optional extra):

- ``write_abaqus(mesh, path)`` writes an Abaqus input file (``.inp``): ``*NODE`` (coordinates with
  ``repr``, which round-trips every float64), one ``*ELEMENT, TYPE=C3D4`` block in the mesh's
  tetrahedron order (element ``k + 1`` is tetrahedron ``k``), one ``*ELSET`` per region (in
  ``region_names`` order), and per boundary tag (in ``boundary_faces`` order) an ``*NSET`` of its nodes
  and a ``*SURFACE, TYPE=ELEMENT`` of ``<element>, S<k>`` lines, the C3D4 face numbering of the Abaqus
  documentation (S1 = nodes 1-2-3, S2 = 1-4-2, S3 = 2-4-3, S4 = 3-4-1).
- ``read_abaqus(path, *, regions=None)`` reads such a file and the common variants other programs write:
  sparse node and element numbers, keywords in any case, ``**`` comments, ``GENERATE`` sets, sets that
  name other sets, ``*SURFACE`` lines that name an element set, and triangle surface elements (``S3``,
  ``S3R``, ``M3D3``, ``SFM3D3``, ``R3D3``, ``CPS3``, ``STRI3``) whose element set becomes a boundary
  tag. The regions are the element sets that hold C3D4 elements (or the names in ``regions``); each
  C3D4 element must be in exactly one. A file with no such set gives one region, ``all``.
- ``write_nastran(mesh, path)`` writes Nastran bulk data (``.bdf`` or ``.nas``): ``GRID*`` large-field
  nodes, ``CTETRA`` with property ID ``i + 1`` for region ``i``, each boundary face as a ``CTRIA3`` with
  one property ID per tag after the regions, and the names in ``$ REGION <pid> <name>`` and
  ``$ BOUNDARY <pid> <name>`` comment lines. A 16-character real holds at least 9 significant digits,
  so a coordinate is written with the fewest digits that give it back exactly when that fits and
  otherwise rounded to the most digits that fit (relative error at most 5e-9; reading and writing the
  file again then gives the same bytes).
- ``read_nastran(path)`` reads small-field, large-field and free-field cards with continuation lines,
  Nastran reals without ``E`` (``1.5-3``), ``GRID`` (basic coordinate system only), ``CTETRA`` (4 nodes)
  and ``CTRIA3``. Regions are the ``CTETRA`` property IDs and boundary tags the ``CTRIA3`` property IDs,
  each in increasing order, named by the comment lines or ``pid<n>``.

Both readers return a ``TetMesh`` with outward-wound boundary faces (a face given outward-wound keeps
its node order; an inward one is reversed), ``boundary_nodes`` the nodes of
each tag and the interfaces between regions. A tetrahedron with negative orientation (exact
``orient3d``) has its last two nodes swapped; one with zero volume is refused. A boundary face must be
an exterior face of the tetrahedra. Nodes are kept in file order and none is dropped, so a file with
nodes no element uses gives a mesh that ``meshine.check`` refuses for orphan nodes.

Refused by name with ``ValueError``: other element types (``C3D10``, ``C3D8R``, ``CHEXA``, a 10-node
``CTETRA``, ...), ``*INCLUDE``, ``*PART``, ``*ASSEMBLY`` and ``*INSTANCE`` (export a flat input instead),
Nastran ``INCLUDE`` and a ``GRID`` in another coordinate system. The writers take a mesh that passes
``meshine.check`` (its interfaces are rebuilt, not written) whose region names and boundary tags match
``[A-Za-z][A-Za-z0-9_]{0,79}`` and are unique ignoring case (Abaqus labels ignore case), with at most
99,999,999 nodes and elements; anything else raises before a file is created, and an existing file is
never overwritten. The files are meshes, not analysis decks: no materials, properties (the Nastran
property IDs have no ``PSOLID``), loads or boundary conditions.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

__all__ = ["write_abaqus", "read_abaqus", "write_nastran", "read_nastran"]

_NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]{0,79}")
_MAX_ID = 99_999_999
#: Abaqus C3D4 faces as local node sets (documentation numbering, nodes 1-4 -> 0-3)
_C3D4_FACES = {1: (0, 1, 2), 2: (0, 3, 1), 3: (1, 3, 2), 4: (2, 3, 0)}
#: face Sk of a C3D4 element is the face opposite this local node
_OPPOSITE = {k: ({0, 1, 2, 3} - set(nodes)).pop() for k, nodes in _C3D4_FACES.items()}
_FACE_OF_OPPOSITE = {v: k for k, v in _OPPOSITE.items()}
_ABAQUS_SURFACE_TRIANGLES = ("S3", "S3R", "M3D3", "SFM3D3", "R3D3", "CPS3", "STRI3")
_ABAQUS_REFUSED_KEYWORDS = ("INCLUDE", "PART", "END PART", "ASSEMBLY", "END ASSEMBLY", "INSTANCE",
                            "END INSTANCE")
_NASTRAN_REFUSED_ELEMENTS = ("CHEXA", "CPENTA", "CPYRA", "CPYRAM", "CQUAD4", "CQUAD8", "CQUADR", "CTRIA6",
                             "CTRIAR", "CTRIAX6", "CBAR", "CBEAM", "CROD", "CBUSH", "CELAS1", "CGAP", "CSHEAR")


# ---- shared -------------------------------------------------------------------------------------------

def _outward():
    from meshine.mesh3d import OUTWARD_FACES
    return OUTWARD_FACES


def _checked(mesh, what):
    """The mesh as a checked ``TetMesh`` with its interfaces rebuilt, names checked for ``what``."""
    from meshine import TetMesh, check
    from meshine.mesh3d import interface_faces
    tets = np.asarray(mesh.tetrahedra)
    if tets.ndim != 2 or tets.shape[1] != 4:
        raise ValueError(f"{what}: only linear tetrahedra (T, 4) are written; got cells of shape {tets.shape}")
    faces = {tag: np.asarray(f, dtype=np.int64).reshape(-1, 3) for tag, f in mesh.boundary_faces.items()}
    copy = TetMesh(nodes=np.asarray(mesh.nodes, dtype=float), tetrahedra=tets.astype(np.int64),
                   regions=np.asarray(mesh.regions).astype(np.int64), region_names=list(mesh.region_names),
                   boundary_faces=faces)
    copy.interfaces = interface_faces(copy)
    check(copy)
    for kind, names in (("region name", copy.region_names), ("boundary tag", list(faces))):
        seen = {}
        for name in names:
            if not isinstance(name, str) or not _NAME.fullmatch(name):
                raise ValueError(f"{what}: the {kind} {name!r} must match [A-Za-z][A-Za-z0-9_]{{0,79}} "
                                 f"(a letter, then letters, digits or underscores; at most 80)")
            if name.upper() in seen:
                raise ValueError(f"{what}: the {kind}s {seen[name.upper()]!r} and {name!r} are equal ignoring "
                                 f"case, and Abaqus labels ignore case")
            seen[name.upper()] = name
    total = len(copy.tetrahedra) + sum(len(f) for f in faces.values())
    if len(copy.nodes) > _MAX_ID or total > _MAX_ID:
        raise ValueError(f"{what}: at most {_MAX_ID} nodes and elements; got {len(copy.nodes)} nodes and "
                         f"{total} elements")
    return copy


def _target(path, suffixes, what):
    path = Path(path)
    if path.suffix.lower() not in suffixes:
        raise ValueError(f"{what}: path must end in {' or '.join(suffixes)}")
    if path.exists():
        raise FileExistsError(f"{path} already exists; choose a new file name")
    return path


def _write_new(path, lines):
    # LF on every OS and exclusive creation: an existing file is never replaced
    with open(path, "xb") as stream:
        stream.write(("\n".join(lines) + "\n").encode("ascii"))
    return path


def _exterior(tets):
    """Map of each exterior face (sorted node triple) to (tetrahedron, opposite local node)."""
    tets = np.asarray(tets, dtype=np.int64)
    keys = np.sort(tets[:, _outward()].reshape(-1, 3), axis=1)
    _, inverse, counts = np.unique(keys, axis=0, return_inverse=True, return_counts=True)
    once = np.flatnonzero(counts[inverse.reshape(-1)] == 1)
    return {tuple(keys[i].tolist()): (int(i // 4), int(i % 4)) for i in once}


def _locate(mesh):
    """Per tag, (tetrahedron, opposite local node) of each boundary face, in order."""
    exterior = _exterior(mesh.tetrahedra)
    return {tag: [exterior[tuple(sorted(f))] for f in faces.tolist()] for tag, faces in mesh.boundary_faces.items()}


def _oriented(nodes, tets, where):
    """Tetrahedra with negative orientation get their last two nodes swapped; zero volume is refused."""
    from meshine.mesh3d import orient3d_signs
    tets = np.array(tets, dtype=np.int64).reshape(-1, 4)
    if not len(tets):
        raise ValueError(f"{where}: the file holds no linear tetrahedra")
    signs = orient3d_signs(nodes, tets)
    flat = np.flatnonzero(signs == 0)
    if len(flat):
        raise ValueError(f"{where}: {len(flat)} tetrahedra have zero volume, first element index {int(flat[0])}")
    swap = signs < 0
    tets[swap] = tets[swap][:, [0, 1, 3, 2]]
    return tets


def _mesh(nodes, tets, regions, names, tag_sets, where):
    """``TetMesh`` with each tag's faces (node triples, any winding) wound outward from their tetrahedron."""
    from meshine import TetMesh
    from meshine.mesh3d import interface_faces
    outward = _outward()
    exterior = _exterior(tets)
    faces = {}
    for tag, triples in tag_sets.items():
        out = []
        for label, triple in triples:
            hit = exterior.get(tuple(sorted(triple)))
            if hit is None:
                raise ValueError(f"{where}: face {label} of boundary tag {tag!r} is not an exterior face of the "
                                 f"tetrahedra")
            t, opposite = hit
            face = tets[t][outward[opposite]]
            # a face given outward-wound keeps its node order; an inward one takes its tetrahedron's
            given = [int(v) for v in triple]
            rotations = ([*given[k:], *given[:k]] for k in range(3))
            out.append(given if any(r == face.tolist() for r in rotations) else face)
        faces[tag] = np.array(out, dtype=np.int64).reshape(-1, 3)
    mesh = TetMesh(nodes=np.asarray(nodes, dtype=float).reshape(-1, 3), tetrahedra=tets,
                   regions=np.asarray(regions, dtype=np.int64), region_names=list(names), boundary_faces=faces)
    mesh.interfaces = interface_faces(mesh)
    return mesh


# ---- Abaqus -------------------------------------------------------------------------------------------

def write_abaqus(mesh, path):
    """Write a ``meshine.TetMesh`` as an Abaqus input file ``path`` (``.inp``); see the module docstring.

    Returns the path.
    """
    mesh = _checked(mesh, "write_abaqus")
    path = _target(path, (".inp",), "write_abaqus")
    located = _locate(mesh)
    lines = ["*HEADING", f"Tetrahedral mesh: {len(mesh.nodes)} nodes, {len(mesh.tetrahedra)} C3D4 elements",
             "*NODE"]
    lines += [f"{k}, {x!r}, {y!r}, {z!r}" for k, (x, y, z) in enumerate(mesh.nodes.tolist(), start=1)]
    lines.append("*ELEMENT, TYPE=C3D4")
    lines += [f"{k}, {a}, {b}, {c}, {d}"
              for k, (a, b, c, d) in enumerate((mesh.tetrahedra + 1).tolist(), start=1)]

    def listing(ids):
        ids = [str(i) for i in ids]
        return [", ".join(ids[i:i + 16]) for i in range(0, len(ids), 16)]

    for index, name in enumerate(mesh.region_names):
        lines.append(f"*ELSET, ELSET={name}")
        lines += listing(np.flatnonzero(mesh.regions == index) + 1)
    for tag, faces in mesh.boundary_faces.items():
        lines.append(f"*NSET, NSET={tag}")
        lines += listing(np.unique(faces) + 1)
        lines.append(f"*SURFACE, TYPE=ELEMENT, NAME={tag}")
        lines += [f"{t + 1}, S{_FACE_OF_OPPOSITE[opposite]}" for t, opposite in located[tag]]
    return _write_new(path, lines)


def _abaqus_cards(path):
    """``(keyword, params, data lines, line number)`` of each keyword, comments and blank lines left out."""
    cards = []
    with open(path, encoding="utf-8", errors="strict") as stream:
        for number, raw in enumerate(stream, start=1):
            line = raw.strip()
            if not line or line.startswith("**"):
                continue
            if line.startswith("*"):
                parts = [p.strip() for p in line[1:].split(",")]
                keyword = " ".join(parts[0].upper().split())
                params = {}
                for part in parts[1:]:
                    if not part:
                        continue
                    key, _, value = part.partition("=")
                    params[key.strip().upper()] = value.strip().strip('"')
                cards.append((keyword, params, [], number))
            elif cards:
                cards[-1][2].append((number, line))
            else:
                raise ValueError(f"read_abaqus: line {number} holds data before any keyword")
    return cards


def _abaqus_ints(data, width, where):
    """Integer rows of ``width`` from data lines; a line ending in a comma continues on the next."""
    rows, pending = [], []
    for number, line in data:
        tokens = [t.strip() for t in line.split(",")]
        continued = tokens[-1] == ""
        try:
            pending += [int(t) for t in tokens if t]
        except ValueError:
            raise ValueError(f"read_abaqus: line {number} of {where} is not a list of integers: {line!r}") from None
        if not continued:
            if len(pending) != width:
                raise ValueError(f"read_abaqus: line {number} of {where} holds {len(pending)} numbers, expected "
                                 f"{width}")
            rows.append(pending)
            pending = []
    if pending:
        raise ValueError(f"read_abaqus: {where} ends inside a continued line")
    return rows


def read_abaqus(path, *, regions=None):
    """Read an Abaqus input file of linear tetrahedra as a ``meshine.TetMesh``; see the module docstring.

    ``regions``: the names of the element sets that are the regions (matched ignoring case), in order;
    by default every element set holding C3D4 elements, in the order defined.
    """
    node_ids, coordinates = {}, []
    tet_ids, tets, tri_ids, tris = {}, [], {}, []
    elsets, nsets, surfaces = {}, {}, {}   # upper name -> (name as written, ...)

    def add_elset(name, members):
        entry = elsets.setdefault(name.upper(), (name, []))
        entry[1].extend(members)

    for keyword, params, data, number in _abaqus_cards(path):
        where = f"*{keyword} (line {number})"
        if keyword in _ABAQUS_REFUSED_KEYWORDS:
            raise ValueError(f"read_abaqus: {where} is not supported: export a flat input without parts, "
                             f"assemblies, instances or include files")
        if "INSTANCE" in params:
            raise ValueError(f"read_abaqus: {where} names an instance; export a flat input without instances")
        if keyword == "NODE":
            ids = []
            for line_number, line in data:
                tokens = [t.strip() for t in line.split(",") if t.strip()]
                if len(tokens) != 4:
                    raise ValueError(f"read_abaqus: line {line_number}: a node needs a number and three "
                                     f"coordinates (2D meshes are not read); got {line!r}")
                node = int(tokens[0])
                if node in node_ids:
                    raise ValueError(f"read_abaqus: line {line_number}: node {node} is defined twice")
                node_ids[node] = len(coordinates)
                coordinates.append([float(t) for t in tokens[1:]])
                ids.append(node)
            if "NSET" in params:
                nsets.setdefault(params["NSET"].upper(), (params["NSET"], []))[1].extend(ids)
        elif keyword == "ELEMENT":
            kind = params.get("TYPE", "").upper()
            if kind == "C3D4":
                width, ids, target = 5, tet_ids, tets
            elif kind in _ABAQUS_SURFACE_TRIANGLES:
                width, ids, target = 4, tri_ids, tris
            else:
                raise ValueError(f"read_abaqus: {where}: element type {params.get('TYPE')!r} is not supported; "
                                 f"only C3D4 (linear tetrahedra) and the triangle surface elements "
                                 f"{', '.join(_ABAQUS_SURFACE_TRIANGLES)} are read")
            members = []
            for row in _abaqus_ints(data, width, where):
                if row[0] in tet_ids or row[0] in tri_ids:
                    raise ValueError(f"read_abaqus: {where}: element {row[0]} is defined twice")
                ids[row[0]] = len(target)
                target.append(row[1:])
                members.append(row[0])
            if "ELSET" in params:
                add_elset(params["ELSET"], members)
        elif keyword in ("ELSET", "NSET"):
            name = params.get(keyword)
            if not name:
                raise ValueError(f"read_abaqus: {where} has no {keyword}= name")
            sets = elsets if keyword == "ELSET" else nsets
            members = []
            for line_number, line in data:
                for token in (t.strip() for t in line.split(",")):
                    if not token:
                        continue
                    if re.fullmatch(r"[+-]?\d+", token):
                        members.append(int(token))
                    elif token.upper() in sets:
                        members.extend(sets[token.upper()][1])
                    else:
                        raise ValueError(f"read_abaqus: line {line_number}: {keyword.lower()} {name!r} names the "
                                         f"unknown set {token!r}")
            if "GENERATE" in params:
                if len(members) != 3 or members[2] <= 0:
                    raise ValueError(f"read_abaqus: {where}: GENERATE needs first, last, step")
                members = list(range(members[0], members[1] + 1, members[2]))
            if keyword == "ELSET":
                add_elset(name, members)
            else:
                sets.setdefault(name.upper(), (name, []))[1].extend(members)
        elif keyword == "SURFACE":
            if params.get("TYPE", "ELEMENT").upper() != "ELEMENT":
                raise ValueError(f"read_abaqus: {where}: only TYPE=ELEMENT surfaces are read, got "
                                 f"TYPE={params['TYPE']}")
            name = params.get("NAME")
            if not name:
                raise ValueError(f"read_abaqus: {where} has no NAME=")
            entries = surfaces.setdefault(name.upper(), (name, []))[1]
            for line_number, line in data:
                tokens = [t.strip() for t in line.split(",") if t.strip()]
                face = tokens[1].upper() if len(tokens) == 2 else ""
                if not re.fullmatch(r"S[1-4]", face):
                    raise ValueError(f"read_abaqus: line {line_number}: a surface line is '<element or element "
                                     f"set>, S1'..'S4' of a C3D4 element; got {line!r}")
                if re.fullmatch(r"[+-]?\d+", tokens[0]):
                    elements = [int(tokens[0])]
                elif tokens[0].upper() in elsets:
                    elements = elsets[tokens[0].upper()][1]
                else:
                    raise ValueError(f"read_abaqus: line {line_number}: unknown element set {tokens[0]!r}")
                entries += [(line_number, e, int(face[1])) for e in elements]
        # other keywords (*HEADING, *MATERIAL, *STEP, ...) and their data are skipped

    if not coordinates:
        raise ValueError("read_abaqus: the file holds no *NODE")
    nodes = np.array(coordinates, dtype=float)

    def node_index(ids, what):
        try:
            return [node_ids[i] for i in ids]
        except KeyError as error:
            raise ValueError(f"read_abaqus: {what} uses the undefined node {error.args[0]}") from None

    raw = np.array([node_index(t, f"element {e}") for e, t in zip(tet_ids, tets)], dtype=np.int64).reshape(-1, 4)
    oriented = _oriented(nodes, raw, "read_abaqus")

    # regions
    tet_sets = [(upper, name, [m for m in members if m in tet_ids]) for upper, (name, members) in elsets.items()]
    if regions is None:
        chosen = [(name, members) for _, name, members in tet_sets if members]
        if not chosen:
            chosen = [("all", list(tet_ids))]
    else:
        lookup = {upper: (name, members) for upper, name, members in tet_sets}
        missing = [r for r in regions if str(r).upper() not in lookup]
        if missing:
            raise ValueError(f"read_abaqus: regions names element sets the file does not define: {missing}")
        chosen = [lookup[str(r).upper()] for r in regions]
    region_of = np.full(len(tets), -1, dtype=np.int64)
    for index, (name, members) in enumerate(chosen):
        rows = np.array([tet_ids[m] for m in members], dtype=np.int64)
        twice = rows[region_of[rows] >= 0] if len(rows) else rows
        if len(twice) or len(np.unique(rows)) != len(rows):
            element = list(tet_ids)[int(twice[0])] if len(twice) else name
            raise ValueError(f"read_abaqus: C3D4 element {element} is in more than one region set; pass "
                             f"regions=[...] with the sets that are the regions")
        region_of[rows] = index
    if (region_of < 0).any():
        element = list(tet_ids)[int(np.flatnonzero(region_of < 0)[0])]
        raise ValueError(f"read_abaqus: C3D4 element {element} is in none of the region sets "
                         f"{[name for name, _ in chosen]}; pass regions=[...]")

    # boundary tags: *SURFACE faces, then element sets of triangle surface elements
    tag_sets, labels = {}, {}
    for upper, (name, entries) in surfaces.items():
        triples = []
        for line_number, element, face in entries:
            if element not in tet_ids:
                raise ValueError(f"read_abaqus: line {line_number}: surface {name!r} names element {element}, "
                                 f"which is not a C3D4 element")
            local = raw[tet_ids[element]][list(_C3D4_FACES[face])]
            triples.append((f"S{face} of element {element}", local.tolist()))
        tag_sets[name] = triples
        labels[upper] = name
    covered = set()
    for upper, (name, members) in elsets.items():
        triangles = [m for m in members if m in tri_ids]
        if not triangles:
            continue
        if any(m in tet_ids for m in members):
            raise ValueError(f"read_abaqus: element set {name!r} holds both C3D4 and surface elements")
        if upper in labels:
            raise ValueError(f"read_abaqus: {name!r} is both a *SURFACE and a set of surface elements")
        tag_sets[name] = [(f"element {m}", node_index(tris[tri_ids[m]], f"element {m}")) for m in triangles]
        covered.update(triangles)
    loose = [e for e in tri_ids if e not in covered]
    if loose:
        raise ValueError(f"read_abaqus: {len(loose)} surface elements belong to no element set, first {loose[0]}")
    return _mesh(nodes, oriented, region_of, [name for name, _ in chosen], tag_sets, "read_abaqus")


# ---- Nastran ------------------------------------------------------------------------------------------

def _nastran_real(value, width=16):
    """The shortest Nastran real that gives ``value`` back, or the most digits that fit in ``width``."""
    value = float(value)
    if value == 0.0:
        return "0."
    best = None
    for digits in range(1, 18):
        mantissa, _, exponent = f"{value:.{digits - 1}E}".partition("E")
        if not np.isfinite(float(f"{mantissa}E{exponent}")):
            # rounding up past the largest float: round toward zero instead
            from decimal import ROUND_DOWN, Decimal
            exact = Decimal(value)
            power10 = exact.adjusted()
            mantissa = str(exact.scaleb(-power10).quantize(Decimal(1).scaleb(1 - digits), rounding=ROUND_DOWN))
            exponent = str(power10)
        if "." not in mantissa:
            mantissa += "."
        else:
            mantissa = mantissa.rstrip("0")
        power = int(exponent)
        text = mantissa if power == 0 else f"{mantissa}E{power}"
        if len(text) > width:
            break
        best = text
        if float(text) == value:
            break
    if best is None:
        raise ValueError(f"write_nastran: {value!r} does not fit in {width} characters")
    return best


def write_nastran(mesh, path):
    """Write a ``meshine.TetMesh`` as Nastran bulk data ``path`` (``.bdf`` or ``.nas``); see the module docstring.

    Returns the path.
    """
    mesh = _checked(mesh, "write_nastran")
    path = _target(path, (".bdf", ".nas"), "write_nastran")
    if not np.isfinite(mesh.nodes).all():
        raise ValueError("write_nastran: non-finite coordinates")
    count = len(mesh.region_names)
    lines = [f"$ Tetrahedral mesh: {len(mesh.nodes)} nodes, {len(mesh.tetrahedra)} CTETRA, "
             f"{sum(len(f) for f in mesh.boundary_faces.values())} CTRIA3 boundary faces", "BEGIN BULK"]
    lines += [f"$ REGION {i + 1} {name}" for i, name in enumerate(mesh.region_names)]
    lines += [f"$ BOUNDARY {count + j + 1} {tag}" for j, tag in enumerate(mesh.boundary_faces)]
    for k, (x, y, z) in enumerate(mesh.nodes.tolist(), start=1):
        lines.append(f"{'GRID*':<8}{k:>16}{'':>16}{_nastran_real(x):>16}{_nastran_real(y):>16}")
        lines.append(f"{'*':<8}{_nastran_real(z):>16}")

    def card(name, fields):
        return f"{name:<8}" + "".join(f"{f:>8}" for f in fields)

    for k, (tet, region) in enumerate(zip((mesh.tetrahedra + 1).tolist(), mesh.regions.tolist()), start=1):
        lines.append(card("CTETRA", [k, region + 1, *tet]))
    element = len(mesh.tetrahedra)
    for j, faces in enumerate(mesh.boundary_faces.values()):
        for face in (faces + 1).tolist():
            element += 1
            lines.append(card("CTRIA3", [element, count + j + 1, *face]))
    lines.append("ENDDATA")
    return _write_new(path, lines)


_NASTRAN_EXPONENT = re.compile(r"([+-]?(?:\d+\.?\d*|\.\d+))([+-]\d+)")


def _nastran_float(text, where):
    text = text.strip()
    try:
        return float(text.upper().replace("D", "E"))
    except ValueError:
        match = _NASTRAN_EXPONENT.fullmatch(text)
        if match:
            return float(f"{match.group(1)}E{match.group(2)}")
    raise ValueError(f"read_nastran: {where}: {text!r} is not a real number")


def _nastran_int(text, where):
    try:
        return int(text.strip())
    except ValueError:
        raise ValueError(f"read_nastran: {where}: {text!r} is not an integer") from None


def _nastran_cards(path):
    """``(name, fields, line number)`` of each bulk card, continuation lines joined; and the comment names."""
    with open(path, encoding="utf-8", errors="strict") as stream:
        lines = stream.read().splitlines()
    start = next((i + 1 for i, line in enumerate(lines) if line.strip().upper().startswith("BEGIN BULK")), 0)
    cards, names = [], {"REGION": {}, "BOUNDARY": {}}
    for number, line in enumerate(lines[start:], start=start + 1):
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("$"):
            words = stripped[1:].split()
            if len(words) == 3 and words[0].upper() in names and words[1].isdigit():
                names[words[0].upper()][int(words[1])] = words[2]
            continue
        if stripped.upper().startswith("ENDDATA"):
            break
        if "," in line:   # free field
            fields = line.split(",")
            first = fields[0].strip()
            if first.startswith(("+", "*")) or not first:
                if not cards:
                    raise ValueError(f"read_nastran: line {number} continues no card")
                cards[-1][1].extend(f.strip() for f in fields[1:])
                continue
            data = [f.strip() for f in fields[1:]]
            if len(data) == 9 and data[8].startswith("+"):
                data = data[:8]
            cards.append((first.upper().rstrip("*"), data, number))
            continue
        head = line[:8]
        large = head.strip().endswith("*") or head.startswith("*")
        size = 16 if large else 8
        data = [line[i:i + size].strip() for i in range(8, min(len(line), 72), size)]
        if head.startswith(("+", "*")) or not head.strip():
            if not cards:
                raise ValueError(f"read_nastran: line {number} continues no card")
            cards[-1][1].extend(data)
            continue
        cards.append((head.strip().upper().rstrip("*"), data, number))
    return cards, names


def read_nastran(path):
    """Read Nastran bulk data of linear tetrahedra as a ``meshine.TetMesh``; see the module docstring."""
    cards, names = _nastran_cards(path)
    node_ids, coordinates = {}, []
    tets, tet_pids, tris, tri_pids, element_ids = [], [], [], [], set()
    for name, fields, number in cards:
        where = f"{name} (line {number})"
        fields = fields + [""] * 12

        def element_id():
            eid = _nastran_int(fields[0], where)
            if eid in element_ids:
                raise ValueError(f"read_nastran: {where}: element {eid} is defined twice")
            element_ids.add(eid)
            return eid

        if name == "INCLUDE":
            raise ValueError(f"read_nastran: {where}: INCLUDE is not supported; put the bulk data in one file")
        if name == "GRID":
            node = _nastran_int(fields[0], where)
            if fields[1] and _nastran_int(fields[1], where) != 0:
                raise ValueError(f"read_nastran: {where}: node {node} is in coordinate system {fields[1]}; only the "
                                 f"basic system is read")
            if node in node_ids:
                raise ValueError(f"read_nastran: {where}: node {node} is defined twice")
            node_ids[node] = len(coordinates)
            coordinates.append([_nastran_float(f or "0.", where) for f in fields[2:5]])
        elif name == "CTETRA":
            if any(f for f in fields[6:12]):
                raise ValueError(f"read_nastran: {where}: CTETRA with more than 4 nodes (CTETRA10) is not supported; "
                                 f"only linear tetrahedra are read")
            element_id()
            tet_pids.append(_nastran_int(fields[1], where))
            tets.append([_nastran_int(f, where) for f in fields[2:6]])
        elif name == "CTRIA3":
            eid = element_id()
            tri_pids.append(_nastran_int(fields[1], where))
            tris.append((eid, [_nastran_int(f, where) for f in fields[2:5]]))
        elif name in _NASTRAN_REFUSED_ELEMENTS:
            raise ValueError(f"read_nastran: {where}: element card {name} is not supported; only CTETRA (4 nodes) "
                             f"and CTRIA3 boundary faces are read")
        # other cards (PSOLID, MAT1, SPC, ...) are skipped
    if not coordinates:
        raise ValueError("read_nastran: the file holds no GRID")
    nodes = np.array(coordinates, dtype=float)

    def node_index(ids, what):
        try:
            return [node_ids[i] for i in ids]
        except KeyError as error:
            raise ValueError(f"read_nastran: {what} uses the undefined node {error.args[0]}") from None

    raw = np.array([node_index(t, "a CTETRA") for t in tets], dtype=np.int64).reshape(-1, 4)
    oriented = _oriented(nodes, raw, "read_nastran")
    pids = sorted(set(tet_pids))
    clash = set(pids) & set(tri_pids)
    if clash:
        raise ValueError(f"read_nastran: property IDs {sorted(clash)} are used by both CTETRA and CTRIA3")
    regions = np.searchsorted(pids, tet_pids)
    region_names = [names["REGION"].get(p, f"pid{p}") for p in pids]
    tag_sets = {}
    for pid in sorted(set(tri_pids)):
        tag = names["BOUNDARY"].get(pid, f"pid{pid}")
        if tag in tag_sets:
            raise ValueError(f"read_nastran: two boundary property IDs are both named {tag!r}")
        tag_sets[tag] = [(f"CTRIA3 {eid}", node_index(face, f"CTRIA3 {eid}"))
                         for (eid, face), p in zip(tris, tri_pids) if p == pid]
    if len(set(region_names)) != len(region_names):
        raise ValueError(f"read_nastran: two region property IDs share a name: {region_names}")
    return _mesh(nodes, oriented, regions, region_names, tag_sets, "read_nastran")
