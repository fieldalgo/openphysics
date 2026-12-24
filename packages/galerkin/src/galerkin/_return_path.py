# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Whether the current through a conductor between flux walls has a way back, in the 3D eddy-current engines.

Package-private. On an exterior face that is no flux wall n x H = 0, so by Ampere's law no net current crosses a cut through
the model that such faces bound. Take the flux walls in groups: walls that share a node are one, and so are walls that one
piece of metal without a name joins, which carries whatever current the others leave it. Then the currents that leave through
each group add up to zero. (Test the field equation with the gradient of a function that is 1 on the group and constant in
that metal: the curl term vanishes, and what is left are the currents.) A conductor whose two terminals lie in two groups
carries no current of its own accord; a current prescribed against the sum has no solution, and the voltage that a solve then
gives is its rounding."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

#: how far the currents through a group may add up to other than zero, over the sum of their magnitudes
BALANCE = 1e-6


class Walls:
    """The groups of flux walls of a model, and what leaves through each: ``leaving`` (groups, conductors), in units of the
    conductors' currents, and ``crossing`` (groups, coils), per ampere of the coils."""

    def __init__(self, mesh, sigma, walls, conductors, edges=None, loads=None):
        """``conductors``: {name: (mask of its tetrahedra, (inflow, outflow) faces)}; ``loads`` (E, coils) with ``edges``: the
        edge loads of the stranded coils."""
        n, walls = mesh.num_nodes, np.asarray(walls, dtype=int).reshape(-1, 3)
        tets = np.asarray(mesh.tets)
        self.names = list(conductors)
        named = np.zeros(len(tets), dtype=bool)
        for mask, _ in conductors.values():
            named |= mask
        links = [walls[:, [0, 1]], walls[:, [0, 2]]] + [tets[(sigma > 0) & ~named][:, [0, k]] for k in (1, 2, 3)]
        on_wall = np.zeros(n, dtype=bool)
        on_wall[walls] = True
        touched = np.zeros(n, dtype=int)
        ends = []
        for mask, terminals in conductors.values():
            nodes = np.unique(tets[mask])
            touched[nodes] += 1
            held = [np.unique(np.asarray(faces, dtype=int)) for faces in terminals]
            ends.append([nodes_[0] for nodes_ in held])
            # metal that also lies on a wall off its terminals may lose current there, and is no obstacle
            other = np.setdiff1d(nodes[on_wall[nodes]], np.concatenate(held))
            links += [np.stack([other, np.full(len(other), end)], axis=1) for end in ends[-1] if len(other)]
        for (mask, _), (first, second) in zip(conductors.values(), ends):
            if np.any(touched[tets[mask]] > 1):                              # joined to another one: together they are
                links.append(np.array([[first, second]]))
        links = np.concatenate(links)
        _, piece = connected_components(sp.coo_array((np.ones(len(links)), (links[:, 0], links[:, 1])), shape=(n, n)),
                                        directed=False)
        groups = np.unique(piece[on_wall])
        self.leaving = np.zeros((len(groups), len(ends)))
        for j, (first, second) in enumerate(ends):
            self.leaving[np.searchsorted(groups, piece[second]), j] += 1.0
            self.leaving[np.searchsorted(groups, piece[first]), j] -= 1.0
        self.crossing = np.zeros((len(groups), 0 if loads is None else loads.shape[1]))
        if loads is not None and loads.shape[1]:
            for g, group in enumerate(groups):
                inside = (piece == group) & on_wall
                through = inside[edges[:, 1]].astype(float) - inside[edges[:, 0]]
                self.crossing[g] = loads.T @ through
            size = np.abs(loads).sum(axis=0)
            self.crossing[np.abs(self.crossing) <= 1e-9*size] = 0.0

    @property
    def one_way(self):
        """Names of the conductors whose own current has no way back."""
        return [name for j, name in enumerate(self.names) if np.any(self.leaving[:, j])]

    def unbalanced(self, currents, coil_currents, free, free_coils):
        """Names of the conductors in a group through which the prescribed ``currents`` do not add up to zero, or []. ``free``
        and ``free_coils``: indices of those driven by a voltage, which take the current that is asked of them."""
        for leaving, crossing in zip(self.leaving, self.crossing):
            if np.any(leaving[free]) or np.any(crossing[free_coils]) or not np.any(leaving):
                continue
            parts = np.concatenate([leaving*currents, crossing*coil_currents])
            if abs(parts.sum()) > BALANCE*np.abs(parts).sum():
                return [name for name, way in zip(self.names, leaving) if way]
        return []

    def common(self, free, free_coils):
        """(rows of ``leaving``, names): the groups whose currents are all prescribed. Where they add up to zero the voltages of
        the group are known only up to a common part, along the row. The names are those of conductors with nothing to share it
        with but a coil."""
        rows, alone = [], []
        for leaving, crossing in zip(self.leaving, self.crossing):
            if np.any(leaving) and not np.any(leaving[free]) and not np.any(crossing[free_coils]):
                rows.append(leaving)
                if np.any(crossing) and np.count_nonzero(leaving) == 1:
                    alone += [name for name, way in zip(self.names, leaving) if way and name not in alone]
        return np.array(rows).reshape(-1, len(self.names)), alone


def words(names, back="model the return conductor and give it the opposite current"):
    """Why ``names`` cannot carry the current that is asked of them, and what to change: a flux wall, or ``back``."""
    one = len(names) == 1
    return (f"{' and '.join(names)} {'carries' if one else 'carry'} a current from one flux wall to another and nothing leads it "
            "back: no other metal joins these walls, and on the faces between them, which are not flux walls, n x H = 0 lets "
            "no net current through, so the voltage has no value. Make a side that joins the two walls a flux wall "
            f"(flux_walls), or {back}")
