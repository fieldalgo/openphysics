# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Tetrahedral mesh data structure and a structured generator for boxes.

The 3D counterpart of mesh.py. What changes going from triangles to tetrahedra:

  - an element has four vertices and six edges instead of three and three
  - orientation is a sign of a 3x3 determinant rather than of a cross product
  - "the boundary" is a set of triangular faces, and an edge lies on the boundary
    only if it lies *in* one of those faces. In 2D "both endpoints on the
    boundary" was equivalent; in 3D it is not — an edge can join two boundary
    nodes while passing through the interior — and getting that wrong silently
    over-constrains a PEC problem.

Tagged boundary faces follow the contract shared with meshine and gmshio
(docs/packages/galerkin/mesh3d_format.md): ``tagged_faces`` maps a name to
(F, 3) exterior faces wound so that their normal points out of the domain, every
exterior face carries exactly one tag, and the node sets in ``boundary`` are the
nodes of those faces. ``check`` verifies the rules; ``from_mesher`` runs it on
every mesh that arrives with faces.

Boxes are triangulated in-house with the Kuhn (Freudenthal) subdivision: each
cube is cut into six tetrahedra, one per ordering of the three axis directions,
each following a monotone path from the (0,0,0) corner to the (1,1,1) corner.
Neighbouring cubes then agree face for face, so the mesh is conforming without
any bookkeeping, and the subdivision is self-similar, so element quality does not
degrade under refinement.
"""

from __future__ import annotations

from itertools import permutations

import numpy as np

from .mesh import region_values

__all__ = ["OUTWARD_FACES", "MeshCheckError", "Mesh3D", "tag_faces_by_node_sets", "box_mesh"]


# Faces opposite local vertex 0..3, wound so that the normal points out of a
# positively oriented tetrahedron (volume (p1-p0).((p2-p0)x(p3-p0)) > 0).
OUTWARD_FACES = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])
# The faces in the local order of ``Mesh3D.faces``.
_ALL_FACES = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])

# One int64 key per sorted face, (a N + b) N + c, orders faces as their rows do while N**3 fits.
_KEY_LIMIT = 2 ** 63


def _face_keys(sorted_faces, num_nodes):
    """(F,) int64 keys of (F, 3) faces whose rows are sorted, or None when the row sort must run:
    ``num_nodes**3`` does not fit an int64, or a node index lies outside ``[0, num_nodes)``."""
    n = int(num_nodes)
    if n ** 3 >= _KEY_LIMIT:
        return None
    if len(sorted_faces) and (sorted_faces[:, 0].min() < 0 or sorted_faces[:, 2].max() >= n):
        return None
    f = sorted_faces.astype(np.int64, copy=False)
    return (f[:, 0] * n + f[:, 1]) * n + f[:, 2]


def _faces_of_keys(keys, num_nodes, dtype):
    """The (F, 3) sorted faces of ``_face_keys``' keys."""
    n = int(num_nodes)                    # keys exist only for indices in [0, n), so n >= 1 unless keys is empty
    rest, c = np.divmod(keys, n)
    a, b = np.divmod(rest, n)
    return np.stack((a, b, c), axis=1).astype(dtype, copy=False)


#: tetrahedra per chunk of the face and orientation passes below
_CHUNK = 1 << 16
#: faces per bucket of ``_single_slots``: a bucket's keys, positions and sort order are about 0.4 GB
_BUCKET_FACES = 1 << 24


def _sorted_triple(a, b, c):
    """Smallest, middle and largest of three int64 arrays, elementwise."""
    lo = np.minimum(np.minimum(a, b), c)
    hi = np.maximum(np.maximum(a, b), c)
    return lo, a + b + c - lo - hi, hi


def _single_slots(tets, num_nodes, table, chunk=None, bucket_faces=None):
    """Positions ``4 t + k`` of the faces ``tets[t, table[k]]`` that belong to one tetrahedron only.

    In the order of the faces' sorted node triples, which is the order of ``np.unique`` on those
    triples. The faces are taken by ranges of their smallest node (buckets), each sorted on one int64
    key ``((lo - start) N + mid) N + hi``; a range is narrow enough for that key to fit and for about
    ``bucket_faces`` faces, so no (4T, 3) array is built and the key never overflows.
    """
    chunk, bucket_faces = chunk or _CHUNK, bucket_faces or _BUCKET_FACES
    n = int(num_nodes)
    count = len(tets)
    if not count:
        return np.zeros(0, dtype=np.int64)
    width = max(1, (2 ** 63 - 1) // max(n * n, 1))            # smallest-node range whose keys fit an int64
    buckets = max(-(-n // width), -(-4 * count // bucket_faces), 1)
    edges = np.linspace(0, n, buckets + 1).astype(np.int64)
    table = np.asarray(table)
    found = []
    for low, high in zip(edges[:-1], edges[1:]):
        keys, slots = [], []
        for start in range(0, count, chunk):
            t = np.asarray(tets[start:start + chunk], dtype=np.int64)
            index = np.arange(start, start + len(t), dtype=np.int64)
            for k in range(len(table)):
                lo, mid, hi = _sorted_triple(t[:, table[k, 0]], t[:, table[k, 1]], t[:, table[k, 2]])
                inside = (lo >= low) & (lo < high)
                keys.append(((lo[inside] - low) * n + mid[inside]) * n + hi[inside])
                slots.append(4 * index[inside] + k)
        keys, slots = np.concatenate(keys), np.concatenate(slots)
        order = np.argsort(keys, kind="stable")
        keys = keys[order]
        single = np.ones(len(keys), dtype=bool)
        same = keys[1:] == keys[:-1]
        single[1:] &= ~same
        single[:-1] &= ~same
        found.append(slots[order[single]])
        del keys, slots, order, single, same
    return np.concatenate(found)


def _slot_faces(tets, slots, table):
    """The faces ``tets[slot // 4, table[slot % 4]]``, (S, 3), in the dtype of ``tets``."""
    return tets[slots // 4][np.arange(len(slots))[:, None], np.asarray(table)[slots % 4]]


def face_owners(tets, num_nodes, faces):
    """``(slots (F, 2), count (F,))`` of ``faces`` (F, 3): the positions ``4 t + k`` in ``OUTWARD_FACES`` of the first two
    tetrahedra that hold each face, -1 where there is none, and how many hold it.

    The first is the tetrahedron the given winding points out of (side 1 of an interior face). Only the tetrahedra with
    three nodes among ``faces`` are listed. For galerkin's own modules."""
    key, parity = face_keys_and_parity(faces)
    slots, count = np.full((len(key), 2), -1, dtype=np.int64), np.zeros(len(key), dtype=np.int64)
    if not len(key):
        return slots, count
    used = np.zeros(int(num_nodes), dtype=bool)
    used[key.ravel()] = True
    hit = used[tets]
    t, k = np.nonzero(hit.sum(axis=1)[:, None] - hit >= 3)          # OUTWARD_FACES[k] leaves out vertex k
    own_key, own_parity = face_keys_and_parity(np.asarray(tets)[t][np.arange(len(t))[:, None], OUTWARD_FACES[k]])
    _, ids = np.unique(np.concatenate([key, own_key]), axis=0, return_inverse=True)
    ids = ids.reshape(-1)
    order = np.argsort(ids[len(key):], kind="stable")
    owned = ids[len(key):][order]
    first = np.searchsorted(owned, ids[:len(key)])
    count = np.searchsorted(owned, ids[:len(key)], side="right") - first
    for side in (0, 1):
        there = count > side
        at = order[first[there] + side]
        slots[there, side] = 4 * t[at] + k[at]
    front = count > 0
    turned = np.zeros(len(key), dtype=bool)
    turned[front] = own_parity[order[first[front]]] != parity[front]
    slots[turned & (count > 1)] = slots[turned & (count > 1)][:, ::-1]
    return slots, count


def split_interfaces(mesh, groups):
    """``(kept, interfaces, names)``: named face groups with the region interfaces taken out.

    A group is an interface when every one of its faces is shared by two tetrahedra
    of ``mesh`` (the rule of ``gmshio.to_fem3d``'s ``interior_faces``). The region on
    each side comes from those two tetrahedra, not from the group's name, because a
    region name may itself contain ``|``. An interface must lie between one pair of
    different regions; with ``a < b`` its names in that order, it is returned as
    ``interfaces[(a, b)]`` wound from ``a`` to ``b`` (outward from the ``a`` side),
    the shape of meshine's ``TetMesh.interfaces``. ``names[(a, b)]`` is the name of the
    group stored there (``"a|b"`` for meshine's ``write_msh(interfaces=True)``, a Gmsh
    name such as ``"seam"``), for ``Mesh3D.interface_names``. Groups with an exterior or
    unknown face, and empty groups, come back in ``kept`` unchanged.

    ``mesh`` is a constructed ``Mesh3D`` (tetrahedra positively oriented). Raises
    ``ValueError`` naming the group when an interface cannot be stored without
    losing or guessing: the mesh carries no regions, a face has one region on both
    sides, the faces lie between several pairs, or two groups lie between one pair
    (one key would hold both).
    """
    names = list(groups)
    arrays = [np.asarray(groups[k], dtype=np.int64).reshape(-1, 3) for k in names]
    if not names or not sum(len(a) for a in arrays):
        return dict(groups), {}, {}
    slots = mesh.tets[:, OUTWARD_FACES].reshape(-1, 3)
    both = np.sort(np.concatenate([slots, *arrays]), axis=1)
    keys = _face_keys(both, mesh.num_nodes)
    if keys is None:
        _, inverse = np.unique(both, axis=0, return_inverse=True)
    else:
        _, inverse = np.unique(keys, return_inverse=True)
    inverse = inverse.reshape(-1)
    slot_id = inverse[:len(slots)]
    count = np.bincount(slot_id, minlength=inverse.max() + 1)
    order = np.argsort(slot_id, kind="stable")
    first = np.searchsorted(slot_id[order], np.arange(len(count)))
    kept, interfaces, owner = {}, {}, {}
    at = len(slots)
    for name, faces in zip(names, arrays):
        ids = inverse[at:at + len(faces)]
        at += len(faces)
        if not len(faces) or (count[ids] != 2).any():
            kept[name] = groups[name]
            continue
        if mesh.regions is None or mesh.region_names is None:
            raise ValueError(f"surface group {name!r} lies inside the mesh, but the tetrahedra "
                             f"carry no region names, so it cannot be read as an interface "
                             f"between two regions")
        s1, s2 = order[first[ids]], order[first[ids] + 1]
        r1 = np.asarray(mesh.region_names, dtype=object)[mesh.regions[s1 // 4]]
        r2 = np.asarray(mesh.region_names, dtype=object)[mesh.regions[s2 // 4]]
        same = r1 == r2
        if same.any():
            raise ValueError(f"surface group {name!r} lies inside the mesh, but {int(same.sum())} "
                             f"of its {len(faces)} faces have region {r1[same][0]!r} on both "
                             f"sides, so it is not an interface between two regions")
        swap = r1 > r2
        pairs = sorted({(str(a), str(b)) for a, b in zip(np.where(swap, r2, r1), np.where(swap, r1, r2))})
        if len(pairs) > 1:
            raise ValueError(f"surface group {name!r} lies inside the mesh between more than one "
                             f"pair of regions {pairs}, so it is not one interface")
        a, b = pairs[0]
        if (a, b) in interfaces:
            raise ValueError(f"surface groups {owner[(a, b)]!r} and {name!r} both lie between "
                             f"regions {a!r} and {b!r}; interfaces holds one face set per pair "
                             f"of regions, so put them in one group")
        owner[(a, b)] = name
        interfaces[(a, b)] = slots[np.where(swap, s2, s1)]
    return kept, dict(sorted(interfaces.items())), dict(sorted(owner.items()))


class MeshCheckError(ValueError):
    """A ``Mesh3D`` breaks the tetrahedral mesh contract; ``problems`` lists every violation."""

    def __init__(self, problems):
        self.problems = list(problems)
        super().__init__("tetrahedral mesh contract violated:\n- " + "\n- ".join(self.problems))


def face_keys_and_parity(faces):
    """Sorted node triples (F, 3) and the winding parity (F,) of each face (0 even, 1 odd)."""
    f = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
    a, b, c = f[:, 0], f[:, 1], f[:, 2]
    parity = ((a > b).astype(np.int64) + (a > c) + (b > c)) % 2
    return np.sort(f, axis=1), parity


class Mesh3D:
    """Tetrahedral mesh: nodes (N, 3), tets (T, 4), optional regions and tagged boundary.

    boundary: {name: node ids} (kept for compatibility; derived from the faces
        when ``tagged_faces`` is given and ``boundary`` is not).
    tagged_faces: {name: (F, 3)} exterior faces, outward-wound, each exterior face
        tagged exactly once. The accessor method ``boundary_faces()`` keeps its
        meaning: every exterior face, untagged and sorted.
    regions, region_names: per-tetrahedron region id into region_names; ids are
        refused outside [0, len(region_names)) and negative ids always.
    interfaces: optional {(a, b): (F, 3)} faces between two regions, as the
        mesher hands them over; stored, not verified.
    interface_names: optional {(a, b): name}, the name of the face group each interface
        came from (a Gmsh physical surface such as ``"seam"``, gmshio's ``"a|b"``), as
        ``read_msh`` and ``from_mesher`` fill it; every key must be a key of
        ``interfaces``. Empty when the mesher gave no names.
    interior_faces: optional {name: (F, 3)} named faces inside the mesh, such as a thin
        plate, each shared by exactly two tetrahedra, of one region or of two, and in one
        name only. The winding is free; it names a side 1, the tetrahedron it points out of. Kept
        apart from ``tagged_faces``, whose names it may not repeat; ``check`` verifies it.
    """

    def __init__(self, nodes: np.ndarray, tets: np.ndarray,
                 boundary: dict[str, np.ndarray] | None = None,
                 regions: np.ndarray | None = None,
                 region_names: list[str] | None = None,
                 tagged_faces: dict[str, np.ndarray] | None = None,
                 interfaces: dict | None = None,
                 interface_names: dict | None = None,
                 interior_faces: dict[str, np.ndarray] | None = None):
        self.nodes = np.asarray(nodes, dtype=float)
        self.tets = np.asarray(tets, dtype=int)
        if self.nodes.ndim != 2 or self.nodes.shape[1] != 3:
            raise ValueError(f"nodes must be an (N, 3) array, got shape {self.nodes.shape}")
        if self.tets.ndim != 2 or self.tets.shape[1] != 4:
            raise ValueError(f"tets must be a (T, 4) array, got shape {self.tets.shape}")
        self.tagged_faces = {str(k): np.asarray(v, dtype=int).reshape(-1, 3)
                             for k, v in (tagged_faces or {}).items()}
        if boundary is None and tagged_faces is not None:
            boundary = {k: np.unique(v) for k, v in self.tagged_faces.items()}
        self.boundary = {k: np.asarray(v, dtype=int)
                         for k, v in (boundary or {}).items()}
        self.regions = (None if regions is None
                        else np.asarray(regions, dtype=int))
        self.region_names = list(region_names) if region_names is not None else None
        self.interfaces = {tuple(k): np.asarray(v, dtype=int).reshape(-1, 3)
                           for k, v in (interfaces or {}).items()}
        self.interface_names = {tuple(k): v for k, v in (interface_names or {}).items()}
        for key, name in self.interface_names.items():
            if key not in self.interfaces:
                raise ValueError(f"interface_names[{key!r}] names no interface: interfaces has "
                                 f"{sorted(self.interfaces)!r}; got {name!r}")
            if not isinstance(name, str):
                raise TypeError(f"interface_names[{key!r}] must be a str, not "
                                f"{type(name).__name__}; got {name!r}")
        self.interior_faces = {str(k): np.asarray(v, dtype=int).reshape(-1, 3)
                               for k, v in (interior_faces or {}).items()}
        self._faces = None
        self._boundary_faces = None
        self._check_regions()
        self._fix_orientation()   # reorders vertices only, so regions stays aligned

    def _check_regions(self):
        """Cheap input checks that need no face sort: region ids and names."""
        if self.regions is None:
            return
        if self.regions.shape != (len(self.tets),):
            raise ValueError(f"regions must hold one id per tetrahedron: got shape "
                             f"{self.regions.shape} for {len(self.tets)} tetrahedra")
        negative = int(np.count_nonzero(self.regions < 0))
        if negative:
            raise ValueError(
                f"{negative} tetrahedra carry a negative region id (a mesher marks tetrahedra "
                "outside every named volume this way); tag every volume or drop them "
                "before building the mesh")
        if self.region_names is not None:
            names = self.region_names
            if not all(isinstance(n, str) for n in names) or len(set(names)) != len(names):
                raise ValueError("region_names must be unique strings")
            if len(self.regions) and self.regions.max() >= len(names):
                raise ValueError(f"region ids must lie in [0, {len(names)}) = "
                                 f"range(len(region_names)); got {self.regions.max()}")

    @property
    def num_nodes(self) -> int:
        return len(self.nodes)

    @property
    def num_tets(self) -> int:
        return len(self.tets)

    def _edge_matrix(self, start=0, stop=None) -> np.ndarray:
        """(T, 3, 3) with rows p1-p0, p2-p0, p3-p0 (of tetrahedra start:stop)."""
        p = self.nodes[self.tets[start:stop]]
        return np.stack([p[:, 1] - p[:, 0], p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]],
                        axis=1)

    def _determinants(self) -> np.ndarray:
        """(T,) determinants of the edge matrices, computed a chunk of tetrahedra at a time."""
        out = np.empty(len(self.tets))
        for start in range(0, len(self.tets), _CHUNK):
            out[start:start + _CHUNK] = np.linalg.det(self._edge_matrix(start, start + _CHUNK))
        return out

    def _fix_orientation(self):
        """Swap two vertices so that every tetrahedron has a positive volume."""
        flipped = self._determinants() < 0.0
        self._turned = int(np.count_nonzero(flipped))            # how many the caller gave with a negative volume
        self.tets[flipped] = self.tets[flipped][:, [0, 1, 3, 2]]

    def volumes(self) -> np.ndarray:
        return np.abs(self._determinants()) / 6.0

    def by_region(self, values) -> np.ndarray:
        """Per-tetrahedron coefficient array from one value per material region.

        values: a {region name: value} mapping, or a sequence indexed by region id.
        """
        if self.regions is None:
            raise ValueError("this mesh carries no region information")
        if len(self.regions) and self.regions.min() < 0:
            raise ValueError("mesh.regions holds negative ids; they index no region")
        if isinstance(values, dict):
            if self.region_names is None:
                raise ValueError("this mesh has no region names to look up")
            missing = set(self.region_names) - set(values)
            if missing:
                raise KeyError(f"no value given for region(s) {sorted(missing)}")
            values = [values[name] for name in self.region_names]
        return region_values(values, self.regions, self.region_names)

    def dihedral_angles(self) -> np.ndarray:
        """(T, 6) interior dihedral angles in degrees, one per edge.

        Interpolation accuracy on a tetrahedron is governed by the MAXIMUM angle,
        not the minimum: slender elements are harmless as long as they do not
        flatten. Face normals are turned outward by pointing each away from the
        vertex it faces, so the angles come out interior rather than mixed.
        """
        p = self.nodes[self.tets]
        opposite = [(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)]
        n = np.empty((self.num_tets, 4, 3))
        for i, (a, b, c) in enumerate(opposite):
            nv = np.cross(p[:, b] - p[:, a], p[:, c] - p[:, a])
            nv /= np.linalg.norm(nv, axis=1)[:, None]
            inward = np.einsum("td,td->t", nv, p[:, i] - p[:, a]) > 0
            nv[inward] *= -1.0
            n[:, i] = nv
        ang = [180.0 - np.degrees(np.arccos(np.clip(
                   np.einsum("td,td->t", n[:, i], n[:, j]), -1.0, 1.0)))
               for i in range(4) for j in range(i + 1, 4)]
        return np.stack(ang, axis=1)

    def faces(self):
        """(unique sorted faces, how many tetrahedra each belongs to)."""
        if self._faces is None:
            t = self.tets
            f = np.concatenate([t[:, [1, 2, 3]], t[:, [0, 2, 3]],
                                t[:, [0, 1, 3]], t[:, [0, 1, 2]]])
            f = np.sort(f, axis=1)
            keys = _face_keys(f, self.num_nodes)
            if keys is None:
                self._faces = np.unique(f, axis=0, return_counts=True)
            else:
                uniq, count = np.unique(keys, return_counts=True)
                self._faces = _faces_of_keys(uniq, self.num_nodes, f.dtype), count
        return self._faces

    def _indices_in_range(self) -> bool:
        return not len(self.tets) or (self.tets.min() >= 0 and self.tets.max() < self.num_nodes)

    def boundary_faces(self) -> np.ndarray:
        """(F, 3) faces belonging to exactly one tetrahedron, sorted node triples (no tag).

        The rows of ``faces()`` whose count is 1; on a valid mesh found without listing every face.
        """
        if self._faces is not None or not self._indices_in_range():
            uniq, count = self.faces()
            return uniq[count == 1]
        cached = self._boundary_faces
        if cached is None or cached[0] is not self.tets:      # computed for these tetrahedra
            slots = _single_slots(self.tets, self.num_nodes, _ALL_FACES)
            cached = self._boundary_faces = (self.tets, np.sort(_slot_faces(self.tets, slots, _ALL_FACES), axis=1))
        return cached[1]

    def boundary_nodes(self) -> np.ndarray:
        return np.unique(self.boundary_faces())

    def outward_boundary_faces(self) -> np.ndarray:
        """(F, 3) exterior faces wound so that the normal points out of the domain.

        Every tetrahedron is positively oriented after construction, so the face
        opposite each vertex, read from ``OUTWARD_FACES``, is outward-wound. In the order
        of the faces' sorted node triples.
        """
        if self._indices_in_range():
            slots = _single_slots(self.tets, self.num_nodes, OUTWARD_FACES)
            return _slot_faces(self.tets, slots, OUTWARD_FACES)
        f = self.tets[:, OUTWARD_FACES].reshape(-1, 3)          # an invalid mesh: the row sort
        _, first, count = np.unique(np.sort(f, axis=1), axis=0, return_index=True, return_counts=True)
        return f[first[count == 1]]

    def validate(self) -> list[str]:
        """Every violation of the tagged-face contract (empty when the mesh satisfies it).

        Rules (shared with meshine's ``TetMesh`` and gmshio's ``FemMesh3D``): the
        tagged faces are exactly the exterior faces, each tagged once and wound
        outward; ``boundary[tag]`` is the node set of ``tagged_faces[tag]``. A mesh
        without tagged faces passes (node sets alone carry no face information).
        ``interior_faces``, with tagged faces or without: each face lies between two
        tetrahedra and is named once, under a name that is no exterior tag.
        """
        problems = []
        if len(self.tets) and (self.tets.min() < 0 or self.tets.max() >= self.num_nodes):
            return [f"tets reference node indices outside [0, {self.num_nodes})"]
        if self.interior_faces:
            problems += self._interior_problems()
        if not self.tagged_faces:
            return problems
        unknown = [f"tagged_faces[{tag!r}] references node indices outside [0, {self.num_nodes})"
                   for tag, arr in self.tagged_faces.items()
                   if len(arr) and (arr.min() < 0 or arr.max() >= self.num_nodes)]
        if unknown:
            return problems + unknown
        exterior = self.outward_boundary_faces()
        ext_key, ext_parity = face_keys_and_parity(exterior)
        tags = list(self.tagged_faces)
        given = np.concatenate([self.tagged_faces[t] for t in tags]) if tags else np.zeros((0, 3), int)
        owner = np.repeat(np.arange(len(tags)), [len(self.tagged_faces[t]) for t in tags])
        giv_key, giv_parity = face_keys_and_parity(given)
        both = np.concatenate([ext_key, giv_key])
        _, inverse = np.unique(both, axis=0, return_inverse=True)
        inverse = inverse.reshape(-1)
        ext_id, giv_id = inverse[:len(ext_key)], inverse[len(ext_key):]
        # Exterior face id -> position; -1 for a tagged face that is not exterior.
        position = np.full(inverse.max(initial=-1) + 1, -1)
        position[ext_id] = np.arange(len(ext_id))
        where = position[giv_id]
        not_exterior = where < 0
        if not_exterior.any():
            n = int(not_exterior.sum())
            example = given[not_exterior][:3].tolist()
            problems.append(f"{n} tagged faces are not exterior faces (interior or unknown), "
                            f"e.g. {example}")
        hits = np.bincount(where[~not_exterior], minlength=len(ext_key))
        untagged = int(np.count_nonzero(hits == 0))
        if untagged:
            example = exterior[hits == 0][:3].tolist()
            problems.append(f"{untagged} exterior faces carry no tag, e.g. {example}")
        doubled = np.flatnonzero(hits > 1)
        if len(doubled):
            face = exterior[doubled[0]].tolist()
            names = sorted({tags[o] for o in owner[~not_exterior][where[~not_exterior] == doubled[0]]})
            problems.append(f"{len(doubled)} exterior faces are tagged more than once, "
                            f"e.g. {face} by {names}")
        ok = ~not_exterior
        inward = giv_parity[ok] != ext_parity[where[ok]]
        if inward.any():
            n = int(inward.sum())
            problems.append(f"{n} tagged faces are wound inward (normal points into the "
                            f"domain), e.g. {given[ok][inward][:3].tolist()}")
        if set(self.boundary) != set(self.tagged_faces):
            problems.append("boundary (node sets) and tagged_faces have different tags: "
                            f"{sorted(set(self.boundary) ^ set(self.tagged_faces))}")
        for tag in tags:
            if tag in self.boundary and not np.array_equal(
                    np.unique(self.boundary[tag]), np.unique(self.tagged_faces[tag])):
                problems.append(f"boundary[{tag!r}] is not the node set of tagged_faces[{tag!r}]")
        return problems

    def _interior_problems(self) -> list[str]:
        """The violations of the rules of ``interior_faces``."""
        problems = [f"interior_faces[{tag!r}] references node indices outside [0, {self.num_nodes})"
                    for tag, f in self.interior_faces.items()
                    if len(f) and (f.min() < 0 or f.max() >= self.num_nodes)]
        both = sorted(set(self.interior_faces) & (set(self.tagged_faces) | set(self.boundary)))
        if both:
            problems.append(f"interior_faces and the exterior tags share the names {both}")
        if any("node indices" in p for p in problems):
            return problems
        names = list(self.interior_faces)
        given = np.concatenate([self.interior_faces[n] for n in names])
        owner = np.repeat(np.arange(len(names)), [len(self.interior_faces[n]) for n in names])
        _, count = face_owners(self.tets, self.num_nodes, given)
        for i, name in enumerate(names):
            wrong = given[(owner == i) & (count != 2)]
            if len(wrong):
                problems.append(f"{len(wrong)} faces of interior_faces[{name!r}] do not lie between two tetrahedra "
                                f"(exterior or unknown), e.g. {wrong[:3].tolist()}")
        _, first, inverse, times = np.unique(np.sort(given, axis=1), axis=0, return_index=True, return_inverse=True,
                                             return_counts=True)
        doubled = np.flatnonzero(times > 1)
        if len(doubled):
            holders = sorted({names[o] for o in owner[inverse.reshape(-1) == doubled[0]]})
            problems.append(f"{len(doubled)} faces are in interior_faces more than once, e.g. "
                            f"{given[first[doubled[0]]].tolist()} by {holders}")
        return problems

    def check(self) -> "Mesh3D":
        """Raise ``MeshCheckError`` listing every violation of ``validate``; return the mesh otherwise."""
        problems = self.validate()
        if problems:
            raise MeshCheckError(problems)
        return self

    def faces_tagged(self, *tags) -> np.ndarray:
        """(F, 3) outward-wound faces of the given tags concatenated; unknown tags raise KeyError."""
        unknown = [t for t in tags if t not in self.tagged_faces]
        if unknown:
            raise KeyError(f"unknown face tag(s) {unknown}; this mesh has {sorted(self.tagged_faces)}")
        if not tags:
            return np.zeros((0, 3), dtype=int)
        return np.concatenate([self.tagged_faces[t] for t in tags])


def tag_faces_by_node_sets(mesh: Mesh3D, node_sets: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Outward-wound exterior faces of ``mesh`` grouped by the node set holding all three nodes.

    Each exterior face must lie in exactly one set (a face with all three nodes in
    two sets would be degenerate on a box); otherwise ValueError.
    """
    faces = mesh.outward_boundary_faces()
    out, claimed = {}, np.zeros(len(faces), dtype=int)
    for name, nodes in node_sets.items():
        inside = np.isin(faces, np.asarray(nodes, dtype=int)).all(axis=1)
        out[name] = faces[inside]
        claimed += inside
    if np.any(claimed != 1):
        first = int(np.flatnonzero(claimed != 1)[0])
        x, y, z = mesh.nodes[faces[first]].mean(axis=0)
        raise ValueError(f"{int(np.count_nonzero(claimed != 1))} exterior faces lie in no node set "
                         f"or in several: the first, about ({x:.6g}, {y:.6g}, {z:.6g}) m, lies in "
                         f"{'none' if not claimed[first] else f'{claimed[first]} sets'}")
    return out


def box_mesh(lx: float, ly: float, lz: float,
             nx: int, ny: int, nz: int, diagonals="uniform") -> Mesh3D:
    """Kuhn subdivision of [0,lx] x [0,ly] x [0,lz] into 6 nx ny nz tetrahedra.

    Boundary tags: 'x0', 'x1', 'y0', 'y1', 'z0', 'z1', as node sets (``boundary``)
    and outward-wound faces (``tagged_faces``).

    diagonals: "uniform" (the default) gives every cube the same body diagonal, so a symmetric problem does not give
    an exactly symmetric answer; galerkin.adaptive3d needs it. "alternating" reflects a cube along each axis on which
    its index is odd: neighbours still share their face diagonals, and an even count along an axis makes the mesh
    its own mirror image along it. Same nodes, tetrahedron shapes and tags. Sizes of the effect:
    docs/packages/galerkin/mesh_diagonals.md.
    """
    if not isinstance(diagonals, str) or diagonals not in ("uniform", "alternating"):
        raise ValueError(f"diagonals must be 'uniform' or 'alternating', not {diagonals!r}")
    x = np.linspace(0.0, lx, nx + 1)
    y = np.linspace(0.0, ly, ny + 1)
    z = np.linspace(0.0, lz, nz + 1)
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    nodes = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

    def nid(i, j, k):
        return (i * (ny + 1) + j) * (nz + 1) + k

    I, J, K = (a.ravel() for a in np.meshgrid(np.arange(nx), np.arange(ny),
                                              np.arange(nz), indexing="ij"))
    cubes = nx * ny * nz
    tets = np.empty((6 * cubes, 4), dtype=int)
    for p, order in enumerate(permutations(range(3))):
        # cumulative unit steps along the axes in this order: (0,0,0) -> (1,1,1)
        step = np.zeros((4, 3), dtype=int)
        for s, axis in enumerate(order):
            step[s + 1:] += np.eye(3, dtype=int)[axis]
        for v, d in enumerate(step):
            corner = [np.where(a % 2, 1 - e, e) if diagonals == "alternating" else e for a, e in zip((I, J, K), d)]
            tets[p * cubes:(p + 1) * cubes, v] = nid(I + corner[0], J + corner[1], K + corner[2])

    i, j, k = (np.arange(nx + 1), np.arange(ny + 1), np.arange(nz + 1))
    JJ, KK = (a.ravel() for a in np.meshgrid(j, k, indexing="ij"))
    II, KK2 = (a.ravel() for a in np.meshgrid(i, k, indexing="ij"))
    II2, JJ2 = (a.ravel() for a in np.meshgrid(i, j, indexing="ij"))
    boundary = {
        "x0": nid(0, JJ, KK),   "x1": nid(nx, JJ, KK),
        "y0": nid(II, 0, KK2),  "y1": nid(II, ny, KK2),
        "z0": nid(II2, JJ2, 0), "z1": nid(II2, JJ2, nz),
    }
    mesh = Mesh3D(nodes, tets, boundary,
                  regions=np.zeros(6 * nx * ny * nz, dtype=int),
                  region_names=["domain"])
    mesh.tagged_faces = tag_faces_by_node_sets(mesh, boundary)
    return mesh
