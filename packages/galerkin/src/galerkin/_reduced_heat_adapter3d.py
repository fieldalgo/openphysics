# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The one place where galerkin.reduced_heat3d touches the internal 3D heat assembly.

AffineHeat3D splits the P1 steady heat system of solve_steady_heat_3d into parameter-independent
pieces: one stiffness per region (unit conductivity), one face mass and one ambient load per
convection tag (unit coefficient), and a fixed load (heat source and inward flux). Prescribed
temperatures are measured from a reference temperature T_ref (the first prescribed value): constants
lie in the kernel of every stiffness, so the shift is exact, and it keeps the rounding of K T at
T ~ 300 K out of the increments, as the full solver does.
"""
import numpy as np
import scipy.sparse as sp

from .assembly3d import assemble_stiffness_3d
from ._heat_kernels import source_load_3d
from ._thermal3d import boundary_system, element_source, natural_faces, prescribed_nodes
from .core.tets import refuse_subnormal_volumes


class AffineHeat3D:
    """Pieces on all nodes; ``free``/``fixed`` index the unknowns."""

    def __init__(self, mesh, regions, convection_tags, ambient, prescribed_temperature, heat_source_density,
                 inward_heat_flux):
        refuse_subnormal_volumes(mesh.volumes())
        self.mesh = mesh
        exterior = mesh.boundary_faces()
        prescribed = prescribed_nodes(mesh, exterior, prescribed_temperature)
        if not prescribed:
            raise ValueError("prescribed_temperature must hold at least one node: the reduced model measures "
                             "temperatures from the first prescribed value")
        self.fixed = np.array(sorted(prescribed), dtype=int)
        self.free = np.setdiff1d(np.arange(mesh.num_nodes), self.fixed)
        values = np.array([prescribed[i] for i in self.fixed])
        self.reference_temperature = float(prescribed[next(iter(prescribed))])
        self.lift = np.zeros(mesh.num_nodes)                       # (g - T_ref) on the fixed nodes, 0 elsewhere
        self.lift[self.fixed] = values - self.reference_temperature
        names = list(mesh.region_names)
        self.stiffness = []
        for name in regions:
            indicator = (np.asarray(mesh.regions) == names.index(name)).astype(float)
            self.stiffness.append(sp.csr_matrix(assemble_stiffness_3d(mesh, indicator)))
        source = element_source(mesh, 0.0 if heat_source_density is None else heat_source_density)
        load = source_load_3d(mesh, source)
        convection = {tag: (1.0, ambient[tag]) for tag in convection_tags}
        samples = list(natural_faces(mesh, exterior, prescribed, inward_heat_flux, convection))
        labels, offsets = np.zeros(mesh.num_nodes, dtype=int), np.array([self.reference_temperature])
        flux = [s for s in samples if s[0] == "inward_heat_flux"]
        if flux:
            _, outward, _ = boundary_system(flux, labels, offsets)
            load = load - outward
        self.load = load
        self.face_mass, self.ambient_load = [], []
        for tag in convection_tags:
            sample = [s for s in samples if s[0] == "convection" and s[1] is mesh.tagged_faces[tag]]
            robin, _, ambient_load = boundary_system(sample, labels, offsets)
            self.face_mass.append(sp.csr_matrix(robin))
            self.ambient_load.append(ambient_load)                  # h = 1: A/3 (T_amb - T_ref) per node

    def anchored(self, convection_tags):
        """Every connected component holds a prescribed node or a convection face."""
        mesh = self.mesh
        pairs = mesh.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
        graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(mesh.num_nodes,) * 2)
        count, labels = sp.csgraph.connected_components(graph, directed=False)
        held = np.zeros(count, dtype=bool)
        held[labels[self.fixed]] = True
        for tag in convection_tags:
            held[labels[np.unique(mesh.tagged_faces[tag])]] = True
        return held.all()
