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

from ._creep import array as _array

__all__ = []

_SQ2 = np.sqrt(2.0)

LEAST_CELLS = 8             # through a thin layer in bending: a cantilever then deflects 0.90 of beam theory
_THIN = 5.0                 # longest extent over thickness
_BENDING = 0.05             # bending strain over the largest strain, below which a layer is only stretched
#: cells through the thickness, tip deflection over beam theory: cantilever, L/t = 10, cube-shaped cells
_CANTILEVER = ((1, 2, 3, 4, 6, 8), (0.219, 0.504, 0.684, 0.787, 0.869, 0.903))


def stiff_layer(mesh, layers, displacement, strain):
    """The text of the warning about the layer with the fewest cells through its thickness, or None.

    layers {name: element indices}; displacement (K, N, 3); strain (K, T, 6). Extents are taken along the coordinate
    axes. The deflection of a bent layer is what a linear fit leaves of its displacement along the thickness; over
    a length L and a thickness t it stands for a strain of 4 d t / L^2.
    """
    worst = None
    for name, elements in layers.items():
        tets = mesh.tets[elements]
        held = np.zeros(mesh.num_nodes, dtype=bool)
        held[tets] = True
        nodes = np.flatnonzero(held)
        points = mesh.nodes[nodes]
        size = np.ptp(points, axis=0)
        axis = int(np.argmin(size))
        thickness, length = size[axis], size.max()
        if length < _THIN*thickness:
            continue
        corners = mesh.nodes[:, axis][tets]
        cells = thickness/(corners.max(axis=1) - corners.min(axis=1)).mean()
        if cells >= LEAST_CELLS*(1 - 1e-9) or (worst and cells >= worst[0]):
            continue
        basis, _ = np.linalg.qr(np.column_stack([np.ones(len(nodes)), (points - points.mean(axis=0))/length]))
        along = displacement[:, nodes, axis].T                                              # (n, K)
        bent = 4*np.ptp(along - basis @ (basis.T @ along), axis=0)*thickness/length**2
        largest = np.max(np.abs(strain[:, elements]), axis=(1, 2))
        if np.any((largest > 0) & (bent >= _BENDING*largest)):
            worst = cells, name, length/thickness
    if worst is None:
        return None
    cells, name, slenderness = worst
    return (f"{name} is {slenderness:.3g} times as long as thick, bends, and has about {cells:.2g} linear tetrahedra "
            f"through its thickness, which makes it far too stiff: a cantilever with so many cells deflects about "
            f"{np.interp(cells, *_CANTILEVER):.2f} of beam theory, and less when the cells are longer than thick. Use at "
            f"least {LEAST_CELLS} cells through the layer, where about 10 % remains, and compare two meshes")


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
