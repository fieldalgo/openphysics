# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shared frame of the 3D history solvers on linear tetrahedra (3D creep and linear viscoelasticity).

Private. ``strain_operator`` maps the twelve nodal displacement components of each tetrahedron to its
Mandel strain; ``Constraints`` numbers the unknowns from prescribed displacement components (a value per
time instant) and ``tied`` groups (a set of nodes whose one Cartesian component shares a single unknown);
``stiff_layer`` words the warning about thin layers in bending, which linear tetrahedra make far too stiff.
"""
from collections.abc import Mapping

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from ._creep import array as _array

__all__ = []

_SQ2 = np.sqrt(2.0)

#: the deflection over beam theory below which a bent part is reported; 8 cells through it, a quarter of its thickness long, give 0.87
LEAST_DEFLECTION = 0.86
_SLENDER = 2.0              # longest extent over thickness; a clamped bar twice as long as thick locks like a long one
_BENDING = 0.08             # bending strain over the largest strain: 0.15 to 0.6 in clamped bars, 0.01 in stretched ones
_DOMINANT = 0.8             # of the bending stiffness E t^3 of a bonded stack
_STRAIGHT = 0.9             # of its box a part must fill for the numbers of a straight bar or plate to apply
_DIRECTIONS = 24            # face normals tried as the direction of the thickness


def deflection(through, along):
    """Deflection over beam theory of a bent bar of linear tetrahedra, from the cell size through its thickness and
    along its length, both over the thickness. Fitted to 32 cantilevers (L/t = 10; 1 to 8 cells through, 0.125 to 5
    thicknesses long), within 0.03; it holds within 0.1 for L/t from 2 to 20."""
    return 1/(1 + 2.4*through**1.7 + 1.15*along**2)


def _normals(nodes, tets):
    """Unit normals of the largest exterior faces of the tetrahedra, one per direction, largest total area first."""
    faces = np.concatenate([tets[:, list(f)] for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))])
    ordered = np.sort(faces, axis=1)
    key = (ordered[:, 0]*len(nodes) + ordered[:, 1])*len(nodes) + ordered[:, 2]
    rank = np.argsort(key)
    same = key[rank[1:]] == key[rank[:-1]]
    single = rank[~(np.append(same, False) | np.append(False, same))]               # faces of one tetrahedron
    a, b, c = np.moveaxis(nodes[faces[single]], 1, 0)
    normal = np.cross(b - a, c - a)
    area = np.linalg.norm(normal, axis=1)
    normal /= area[:, None]
    lead = np.take_along_axis(normal, np.argmax(np.abs(normal) > 1e-6, axis=1)[:, None], axis=1)
    kind = np.rint(normal*np.sign(lead)*100).astype(int) @ np.array([40401, 201, 1])
    _, first, member = np.unique(kind, return_index=True, return_inverse=True)
    weight = np.bincount(member, weights=area)
    return normal[first[np.argsort(-weight, kind="stable")[:_DIRECTIONS]]]


def _parts(mesh, moduli):
    """{name: element indices} of what bends as one: each connected body and, in a bonded stack, the material that holds
    most of its bending stiffness E t^3 and so bends by itself (a film on a thick substrate does not)."""
    a = np.concatenate([mesh.tets[:, 0]]*3)
    graph = sparse.coo_matrix((np.ones(len(a)), (a, mesh.tets[:, 1:].T.ravel())), shape=(mesh.num_nodes,)*2)
    count, label = connected_components(graph, directed=False)
    body = label[mesh.tets[:, 0]]
    parts = {}
    for number in np.unique(body):
        elements = np.flatnonzero(body == number)
        parts["the body" if count == 1 else f"the body of element {elements[0]}"] = elements
        kinds = np.unique(moduli[elements]) if moduli is not None else ()
        if len(kinds) < 2:
            continue
        layers = [elements[moduli[elements] == kind] for kind in kinds]
        normal = _normals(mesh.nodes, mesh.tets[elements])
        heights = mesh.nodes @ normal.T
        axis = np.argmin(np.ptp(heights[np.unique(mesh.tets[elements])], axis=0))
        rigidity = np.array([kind*np.ptp(heights[mesh.tets[layer], axis])**3 for kind, layer in zip(kinds, layers)])
        main = int(np.argmax(rigidity))
        if rigidity[main] >= _DOMINANT*rigidity.sum():
            parts[f"the layer of element {layers[main][0]}, the stiffest of a bonded stack,"] = layers[main]
    return parts


def stiff_layer(mesh, displacement, strain, moduli=None):
    """The text of the warning about the part that linear tetrahedra make stiffest in bending, or None.

    displacement (K, N, 3); strain (K, T, 6); moduli (T,) Young's moduli when there are several materials. The thickness
    is the extent along the normal of an exterior face, so a turned part is measured like a straight one. The deflection
    of a bent part is what a linear fit leaves of its displacement along that normal; over a length L and a thickness t
    it stands for a strain of 4 d t / L^2.
    """
    worst = None
    for name, elements in _parts(mesh, moduli).items():
        tets = mesh.tets[elements]
        held = np.zeros(mesh.num_nodes, dtype=bool)
        held[tets] = True
        nodes = np.flatnonzero(held)
        points = mesh.nodes[nodes]
        normals = _normals(mesh.nodes, tets)
        size = np.ptp(points @ normals.T, axis=0)
        largest = np.max(np.abs(strain[:, elements]), axis=(1, 2))

        def cell(direction):
            corners = (mesh.nodes @ direction)[tets]
            return (corners.max(axis=1) - corners.min(axis=1)).mean()
        bending = None                                      # the direction in which the part bends most
        basis, _ = np.linalg.qr(np.column_stack([np.ones(len(nodes)), (points - points.mean(axis=0))/size.max()]))
        for normal, thickness in zip(normals, size):
            across = np.flatnonzero(np.abs(normals @ normal) < 0.1)
            if not len(across):
                continue
            along = across[np.argmax(size[across])]
            if size[along] < _SLENDER*thickness*(1 - 1e-9):
                continue
            moved = (displacement[:, nodes] @ normal).T                                     # (n, K)
            bent = 4*np.ptp(moved - basis @ (basis.T @ moved), axis=0)*thickness/size[along]**2
            share = np.max(np.divide(bent, largest, out=np.zeros_like(bent), where=largest > 0))
            if share >= _BENDING and (bending is None or share > bending[0]):
                bending = share, normal, thickness, along
        if bending is None:
            continue
        _, normal, thickness, along = bending
        through, extent = cell(normal)/thickness, cell(normals[along])/thickness
        expected = deflection(through, extent)
        if expected < LEAST_DEFLECTION and (worst is None or expected < worst[0]):
            third = np.ptp(points @ np.cross(normal, normals[along]))
            a, b, c, d = np.moveaxis(mesh.nodes[tets], 1, 0)
            volume = np.abs(np.einsum("ti,ti->t", b - a, np.cross(c - a, d - a))).sum()/6
            straight = volume >= _STRAIGHT*thickness*size[along]*third
            worst = expected, name, size[along]/thickness, 1/through, extent, straight
    if worst is None:
        return None
    expected, name, slenderness, cells, extent, straight = worst
    if not straight:
        return (f"{name} bends on linear tetrahedra that may be too large for it, which would make it too stiff. It is not one "
                "straight bar or plate, so its cells through the thickness are not counted here. Use at least 8 through "
                "each wall, no longer than a quarter of its thickness, and compare two meshes")
    return (f"{name} is {slenderness:.3g} times as long as thick, bends, and has about {cells:.2g} linear tetrahedra through "
            f"its thickness, each about {extent:.2g} thicknesses long, which makes it too stiff: a clamped bar of such cells "
            f"deflects about {expected:.2f} of beam theory. Use at least 8 cells through the thickness, no longer than a "
            "quarter of it, where about 12 % remains, and compare two meshes")

def strain_operator(gradients):
    """(T, 6, 12) Mandel strain of the twelve nodal displacement components of each tetrahedron."""
    t = len(gradients)
    b = np.zeros((t, 6, 12))
    for a in range(4):
        gx, gy, gz = gradients[:, a, 0], gradients[:, a, 1], gradients[:, a, 2]
        c = 3 * a
        b[:, 0, c] = gx
        b[:, 1, c + 1] = gy
        b[:, 2, c + 2] = gz
        b[:, 3, c + 1], b[:, 3, c + 2] = gz / _SQ2, gy / _SQ2
        b[:, 4, c], b[:, 4, c + 2] = gz / _SQ2, gx / _SQ2
        b[:, 5, c], b[:, 5, c + 1] = gy / _SQ2, gx / _SQ2
    return b


class Constraints:
    """Prescribed components and tied groups of one history of ``count`` instants on ``mesh``.

    fixed (F,) prescribed dof indices and fixed_values (K, F); p the (3N, unknowns) map from the unknowns
    to all components; constrained the dof indices that are prescribed or tied (their reactions)."""

    def __init__(self, mesh, prescribed, tied, count):
        n_dof = 3 * mesh.num_nodes
        # prescribed components: {(node, component): (K,) values}
        if not isinstance(prescribed, Mapping) or not prescribed:
            raise ValueError("prescribed_displacement must map (node, component) to a value per time instant")
        fixed, values = [], []
        for key, value in prescribed.items():
            if not isinstance(key, tuple) or len(key) != 2 or any(
                    isinstance(i, (bool, np.bool_)) or not isinstance(i, (int, np.integer)) for i in key):
                raise ValueError("prescribed_displacement keys must be integer (node, component) pairs")
            node, axis = map(int, key)
            if not 0 <= node < mesh.num_nodes or not 0 <= axis < 3:
                raise ValueError("prescribed_displacement node or component is out of range")
            series = _array(value, "prescribed_displacement", None)
            if series.ndim == 0:
                series = np.full(count, float(series))
            if series.shape != (count,):
                raise ValueError("each prescribed displacement is a scalar or one value per time instant")
            fixed.append(3 * node + axis)
            values.append(series)
        self.fixed = np.array(fixed, dtype=int)
        self.fixed_values = np.array(values).T                    # (K, F)
        # unknowns: free dofs, with each tied group sharing one
        master = np.full(n_dof, -1, dtype=int)
        is_fixed = np.zeros(n_dof, dtype=bool)
        is_fixed[self.fixed] = True
        tied_dofs = []
        for group in tied or ():
            if not isinstance(group, tuple) or len(group) != 2:
                raise ValueError("tied must be a sequence of (nodes, component) pairs")
            nodes = np.unique(np.asarray(group[0], dtype=int))
            axis = group[1]
            if isinstance(axis, (bool, np.bool_)) or not isinstance(axis, (int, np.integer)) or not 0 <= axis < 3:
                raise ValueError("a tied component is 0, 1 or 2")
            if nodes.size < 2 or nodes.min() < 0 or nodes.max() >= mesh.num_nodes:
                raise ValueError("a tied group holds at least two valid nodes")
            dofs = 3 * nodes + int(axis)
            if is_fixed[dofs].any() or (master[dofs] >= 0).any():
                raise ValueError("a tied component may not also be prescribed or in another tied group")
            master[dofs] = -2                                     # placeholder: numbered below
            tied_dofs.append(dofs)
        free = np.flatnonzero(~is_fixed & (master == -1))
        master[free] = np.arange(free.size)
        for k, dofs in enumerate(tied_dofs):
            master[dofs] = free.size + k
        self.unknowns = free.size + len(tied_dofs)
        self.constrained = np.flatnonzero(is_fixed | (master >= free.size))
        active = master >= 0
        self.p = sparse.csr_matrix((np.ones(int(active.sum())), (np.flatnonzero(active), master[active])),
                                   shape=(n_dof, self.unknowns))
