# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module: how wrong a solid with links, springs and bolts is on linear tetrahedra, from the jumps of its stress.

``energies`` is the estimate of ``stress_recovery`` for several solutions on one mesh: the energy of the jumps is the error of the
motion along the loads. A plate that is pulled also bends a little across the pull; that motion can be far off while it holds no energy
to speak of. ``point_errors`` sees it.

With s the stress of the solution, G s its averages at the nodes and z the stress of a unit force at a point, the error of the point's
displacement is estimated by the energy product of G s - s with G z - z. The product is linear in z, so it is the work of one load f
on the displacement of that unit force, and by symmetry the displacement d of the point under f, K d = f. One more solve with the
run's own matrix gives the estimate at every point and in every direction.
"""
import numpy as np
from scipy.sparse import coo_array, csr_array
from scipy.sparse.csgraph import connected_components

from .mesh3d import Mesh3D
from .stress_recovery import ROUNDING

#: the six components of a symmetric tensor and how often each stands in it
ROWS, COLUMNS, TIMES = np.array([0, 1, 2, 1, 0, 0]), np.array([0, 1, 2, 2, 2, 1]), np.array([1., 1., 1., 2., 2., 2.])
SQUARE = np.array([[0, 5, 4], [5, 1, 3], [4, 3, 2]])


class StressJumps:
    """The jumps of stresses on the linear tetrahedra of a solved ``_connections3d.Connected``, which is held until this is dropped."""

    @staticmethod
    def judges(system):
        """Whether the system is one of linear tetrahedra: the stress of others is not constant in a cell, and its jumps mean nothing here."""
        return isinstance(system.mesh, Mesh3D)

    def __init__(self, system):
        if not self.judges(system):
            raise TypeError("the stress jumps judge linear tetrahedra (Mesh3D) only")
        self.system, mesh = system, system.mesh
        self.cells, self.volume = np.asarray(mesh.tets, dtype=np.int64), system.volumes
        count, nodes = len(self.cells), mesh.num_nodes
        shear, lame = system.shear, system.lame
        kind = shear + 1j*lame
        material = np.unique(kind, return_inverse=True)[1].reshape(-1) if np.any(kind != kind[0]) else np.zeros(count, dtype=np.int64)
        rows = (int(material.max()) + 1)*nodes                                      # averages stay within a material
        place, share = (self.cells + material[:, None]*nodes).ravel(), np.repeat(self.volume, 4)
        self.scatter = csr_array((share, place, np.arange(0, 4*count + 1, 4)), shape=(count, rows))       # volume x the sum over a cell's corners
        self.gather = self.scatter.T.tocsr()
        self.weight = np.maximum(np.bincount(place, share, minlength=rows), np.finfo(float).tiny)[:, None]
        self.compliance, self.trace = 1/(4*shear), lame/(3*lame + 2*shear)          # energy density: compliance (s:s - trace tr(s)^2)
        ends = np.repeat(self.cells[:, 0], 3), self.cells[:, 1:].ravel()
        nodes_x = np.asarray(mesh.nodes, dtype=float)
        self.body = connected_components(coo_array((np.ones(3*count, dtype=np.int8), ends), shape=(nodes, nodes)), directed=False)[1][self.cells[:, 0]]

        owned, young = np.zeros(nodes, dtype=np.int64), shear*(3*lame + 2*shear)/(lame + shear)
        owned[self.cells] = self.body[:, None]
        self.nodes_of = [np.flatnonzero(owned == b) for b in range(self.body.max() + 1)]
        self.per_size = np.array([young[self.body == b].max()/np.linalg.norm(np.ptp(nodes_x[mine], axis=0)) for b, mine in enumerate(self.nodes_of)])
        self.size = np.bincount(self.body, self.volume)

    def jumps(self, stress):
        """``(stress, product)`` (T, 6): the components of ``stress`` (T, 3, 3), and what the energy product of its jumps with those of any other
        stress has as the factor of that stress, times the compliance."""
        flat = np.asarray(stress, dtype=float)[:, ROWS, COLUMNS]
        averages = (self.gather @ flat)/self.weight
        # the product of two linear fields over a cell is volume/20 (sum over the corners + product of the sums); ``total`` is the sum
        total = (self.scatter @ averages)/self.volume[:, None] - 4*flat
        at_nodes = (averages + (self.gather @ (total - flat))/self.weight)/20
        return flat, self.scatter @ at_nodes - self.volume[:, None]*total/4

    def _work(self, one, two):
        """J of each cell: half the product of the components ``one`` with the compliance times ``two``."""
        return self.compliance*(np.einsum("ti,ti,i->t", one, two, TIMES) - self.trace*one[:, :3].sum(axis=1)*two[:, :3].sum(axis=1))

    def energies(self, parts, displacement):
        """``(lost, whole)`` J for the ``jumps`` of a solution: the elastic energy that it misses, estimated, and the energy it has. A
        body whose stress is rounding misses nothing, as in ``linear_cell_stiffness``."""
        flat, product = parts
        held = np.bincount(self.body, self.volume*self._work(flat, flat))
        error = np.bincount(self.body, self._work(product, flat))
        level = np.sqrt(np.bincount(self.body, self.volume*np.einsum("ti,ti,i->t", flat, flat, TIMES))/self.size)
        moved = np.linalg.norm(displacement, axis=1)
        least = np.maximum(level.max(), self.per_size*[moved[mine].max() for mine in self.nodes_of])
        judged = (held > 0) & (level > ROUNDING*least)
        return float(np.minimum(error, held)[judged].sum()), float(held.sum())

    def point_errors(self, parts):
        """{link name: (3,) m, the estimated true less the computed displacement of its point} for the ``jumps`` of a solution."""
        system = self.system
        # the stiffness of the unit force's stress undoes the compliance: ``product`` works on its strain
        force = np.einsum("tij,taj->tai", parts[1][:, SQUARE], system.gradients).reshape(-1, 3)
        load = np.zeros(system.size)
        load[:system.nodal] = np.column_stack([np.bincount(self.cells.ravel(), force[:, c], minlength=system.mesh.num_nodes)
                                               for c in range(3)]).ravel()
        moved = system.response(load)
        return {point.name: (point.to_internal() @ (system.motion(point) @ moved))[:3] for point in system.points}
