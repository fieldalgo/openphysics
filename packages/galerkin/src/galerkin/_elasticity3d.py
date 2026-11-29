# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shared tetrahedral equilibrium and stress recovery with optional initial strain."""
from collections.abc import Mapping, Sequence

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from ._bond_resultant3d import bond_sides
from ._matched_faces3d import matched_surface_pairs
from ._public import refuse_text
from .assembly3d import assemble_mass_3d
from .core.checks import finite_scalar, real_array, refuse_live
from .core.tets import tet_gradients as _tet_gradients
from .mesh3d import Mesh3D
from ._tetra_materials import region_property


def constrained_dofs(mesh, prescribed, bonds=None):
    if not isinstance(prescribed, Mapping):
        raise ValueError("prescribed_displacement must map (node, component) to metres")
    fixed = {}
    for key, value in prescribed.items():
        if not isinstance(key, tuple) or len(key) != 2 or any(
                isinstance(i, (bool, np.bool_)) or not isinstance(i, (int, np.integer)) for i in key):
            raise ValueError("prescribed_displacement keys must be integer (node, component) pairs")
        node, axis = map(int, key)
        if not 0 <= node < mesh.num_nodes or not 0 <= axis < 3:
            raise ValueError("prescribed_displacement node or component is out of range")
        fixed[3 * node + axis] = finite_scalar(value, "prescribed_displacement")
    _check_constraints(mesh, fixed, bonds)
    return fixed


def _check_constraints(mesh, fixed, bonds):
    tets = mesh.tets
    graph = sparse.csr_matrix((np.ones(tets.size, dtype=bool),
                               (np.repeat(tets[:, 0], 4), tets.ravel())),
                              shape=(mesh.num_nodes, mesh.num_nodes))
    if bonds is not None:
        graph = graph + bonds
    count, labels = connected_components(graph, directed=False)
    dofs = np.array(list(fixed), dtype=int)
    nodes, axes = np.divmod(dofs, 3)
    basis = np.eye(3)
    for label in range(count):
        selected = labels[nodes] == label
        component_nodes = nodes[selected]
        component_axes = axes[selected]
        if len(component_nodes) >= 6:
            points = mesh.nodes[component_nodes]
            relative = points - points[0]
            length = np.max(np.abs(relative))
            if length > 0:
                translation = basis[component_axes]
                rotation = np.cross(relative / length, translation)
                if np.linalg.matrix_rank(np.column_stack((translation, rotation))) == 6:
                    continue
        raise ValueError(f"component {label} has unconstrained rigid-body modes")


def supported_dofs(mesh, prescribed):
    """Indices of prescribed (homogeneous) and free Cartesian displacement components."""
    fixed = constrained_dofs(mesh, prescribed)
    if any(value != 0 for value in fixed.values()):
        raise ValueError("structural dynamics require zero prescribed displacement")
    fixed = np.fromiter(fixed, dtype=int)
    return fixed, np.setdiff1d(np.arange(3 * mesh.num_nodes), fixed)


def _vector(value, label, complex_amplitude):
    if complex_amplitude:
        refuse_live(value, label)
        vector = np.asarray(value)
        if vector.dtype.kind not in "iufc" or (isinstance(value, (list, tuple))
                and any(isinstance(v, (bool, np.bool_)) for v in value)):
            raise ValueError(f"{label} must contain finite numeric amplitudes")
        vector = np.asarray(vector, dtype=complex)
        if not np.all(np.isfinite(vector)):
            raise ValueError(f"{label} must contain finite numeric amplitudes")
    else:
        vector = real_array(value, label)
    if vector.shape != (3,):
        raise ValueError(f"{label} must be a Cartesian vector of three components")
    return vector


def applied_load(mesh, volumes, body_force_density, traction, *, complex_amplitude=False):
    force = np.zeros((mesh.num_nodes, 3), dtype=complex if complex_amplitude else float)
    if body_force_density is not None:
        body = _vector(body_force_density, "body_force_density", complex_amplitude)
        np.add.at(force, mesh.tets, volumes[:, None, None] * body / 4)
    if traction is None:
        return force
    if not isinstance(traction, Mapping):
        raise ValueError("traction must map exterior face tags to Cartesian vectors")
    for tag, value in traction.items():
        if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
            raise ValueError(f"traction requires a nonempty exterior face tag, got {tag!r}")
        faces = mesh.tagged_faces[tag]
        points = mesh.nodes[faces]
        area = np.linalg.norm(np.cross(points[:, 1] - points[:, 0],
                                       points[:, 2] - points[:, 0]), axis=1) / 2
        np.add.at(force, faces, area[:, None, None] * _vector(value, "traction", complex_amplitude) / 3)
    return force


def stiffness_matrix(mesh, gradients, volumes, shear, lame):
    """Assemble C acting on the symmetric gradients of the 12 local vector bases."""
    direct = np.einsum("tai,tbj->taibj", gradients, gradients)
    swapped = direct.transpose(0, 1, 4, 3, 2)
    dot = np.einsum("tai,tbi->tab", gradients, gradients)
    identity = np.eye(3)
    blocks = ((lame * volumes)[:, None, None, None, None] * direct
              + (shear * volumes)[:, None, None, None, None]
              * (swapped + dot[:, :, None, :, None] * identity[None, :, None, :]))
    indices = (3 * mesh.tets[:, :, None] + np.arange(3)).reshape(-1, 12)
    return sparse.coo_matrix((blocks.ravel(), (np.repeat(indices, 12, axis=1).ravel(),
                                                np.tile(indices, (1, 12)).ravel())),
                             shape=(3 * mesh.num_nodes, 3 * mesh.num_nodes)).tocsr()


def mass_matrix(mesh, density):
    """Consistent vector mass with the same node-major Cartesian ordering as stiffness."""
    return sparse.kron(assemble_mass_3d(mesh, density), sparse.eye(3), format="csr")


def element_geometry(mesh):
    if not isinstance(mesh, Mesh3D):
        raise TypeError("3D elasticity takes a galerkin.Mesh3D")
    mesh.check()
    if not mesh.num_tets:
        raise ValueError("elasticity needs at least one tetrahedron")
    try:
        gradients, volumes = _tet_gradients(mesh)
    except np.linalg.LinAlgError as exc:
        raise ValueError("elasticity needs nondegenerate tetrahedra") from exc
    if not np.all(np.isfinite(gradients)) or not np.all(np.isfinite(volumes) & (volumes > 0)):
        raise ValueError("elasticity needs finite tetrahedra with positive volumes")
    return gradients, volumes


def elastic_moduli(mesh, youngs_modulus, poisson_ratio):
    young = region_property(mesh, youngs_modulus, "youngs_modulus", positive=True)
    poisson = region_property(mesh, poisson_ratio, "poisson_ratio", positive=False)
    if np.any((poisson <= -1) | (poisson >= 0.5)):
        raise ValueError("poisson_ratio must lie strictly between -1 and 0.5")
    shear = young / (2 * (1 + poisson))
    lame = young * poisson / ((1 + poisson) * (1 - 2 * poisson))
    return young, poisson, shear, lame


def strain_stress(mesh, displacement, gradients, shear, lame, thermal_strain=None):
    gradient = np.einsum("tai,taj->tij", displacement[mesh.tets], gradients)
    return _strain_stress_from_gradient(gradient, shear, lame, thermal_strain)


def _strain_stress_from_gradient(gradient, shear, lame, thermal_strain):
    strain = (gradient + gradient.transpose(0, 2, 1)) / 2
    elastic_strain = strain
    if thermal_strain is not None:
        elastic_strain = strain - thermal_strain[:, None, None] * np.eye(3)
    stress = (2 * shear[:, None, None] * elastic_strain
              + (lame * np.trace(elastic_strain, axis1=1, axis2=2))[:, None, None] * np.eye(3))
    return strain, stress


def _bond_graph(mesh, interfaces, traction):
    if interfaces is None:
        return None
    if isinstance(interfaces, (str, bytes)) or not isinstance(interfaces, Sequence):
        raise ValueError("bonded_interfaces must be a sequence of pairs of exterior face tags")
    if not len(interfaces):
        return None
    excluded = (mesh.tagged_faces[tag] for tag in (traction or {}))
    edges = [np.column_stack((a.ravel(), b.ravel()))
             for _, a, b in matched_surface_pairs(mesh, interfaces, excluded, "bonded_interfaces")]
    pairs = np.concatenate(edges)
    return sparse.csr_matrix((np.ones(len(pairs), dtype=bool), pairs.T), shape=(mesh.num_nodes,) * 2)


class ElasticEquilibrium:
    """One elastic operator, factored on the supported independent displacements."""

    def __init__(self, mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement,
                 body_force_density=None, traction=None, bonded_interfaces=None):
        for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                            ("prescribed_displacement", prescribed_displacement),
                            ("body_force_density", body_force_density), ("traction", traction)):
            refuse_text(name, value)
        self.mesh = mesh
        self.gradients, self.volumes = element_geometry(mesh)
        young, poisson, self.shear, self.lame = elastic_moduli(mesh, youngs_modulus, poisson_ratio)
        self.pressure_per_strain = young / (1 - 2 * poisson)
        self.applied = applied_load(mesh, self.volumes, body_force_density, traction)
        bonds = _bond_graph(mesh, bonded_interfaces, traction)
        fixed = constrained_dofs(mesh, prescribed_displacement, bonds)
        self.supports = np.array(sorted(fixed), dtype=int)
        self.stiffness = stiffness_matrix(mesh, self.gradients, self.volumes, self.shear, self.lame)
        reduced = self.stiffness
        self.dofs = np.arange(reduced.shape[0])
        self.tied_nodes = None
        self.bond_sides = None
        if bonds is not None:
            count, groups = connected_components(bonds, directed=False)
            self.tied_nodes = np.bincount(groups)[groups] > 1
            self.bond_sides = bond_sides(mesh, bonded_interfaces, groups)
            self.dofs = (3 * groups[:, None] + np.arange(3)).ravel()
            entries = self.stiffness.tocoo()
            reduced = sparse.coo_matrix((entries.data, (self.dofs[entries.row], self.dofs[entries.col])),
                                        shape=(3 * count, 3 * count)).tocsr()

        held = self.dofs[self.supports]
        if np.unique(held).size != held.size:
            raise ValueError("prescribe each bonded displacement component on only one node of its tied group; "
                             "multiple supports give conflicting data or an ambiguous bond force")
        self.free = np.setdiff1d(np.arange(reduced.shape[0]), held)
        self.prescribed = np.zeros(reduced.shape[0])
        self.prescribed[held] = [fixed[dof] for dof in self.supports]
        self.fixed_load = reduced[self.free][:, held] @ self.prescribed[held]
        if not np.all(np.isfinite(reduced.data)) or not np.all(np.isfinite(self.fixed_load)):
            raise ValueError("elastic stiffness or prescribed displacement load exceeds floating-point range")
        try:
            self.factor = splu(reduced[self.free][:, self.free].tocsc()) if self.free.size else None
        except RuntimeError as exc:
            raise ValueError("singular supported elastic system") from exc

    def _bonded_fields(self, independent, thermal_strain):
        displacement = independent[self.dofs].reshape(-1, 3)
        tets = self.mesh.tets
        # The gradients of the four P1 bases sum to zero. Forming relative
        # displacements first removes the element's rigid translation exactly.
        differences = displacement[tets[:, 1:]] - displacement[tets[:, :1]]
        gradient = np.einsum("tai,taj->tij", differences, self.gradients[:, 1:])
        strain, stress = _strain_stress_from_gradient(gradient, self.shear, self.lame, thermal_strain)
        element_force = np.einsum("tij,taj,t->tai", stress, self.gradients, self.volumes)
        residual = -self.applied
        np.add.at(residual, tets, element_force)
        return displacement, strain, stress, residual

    def fields(self, thermal_strain=None):
        mesh = self.mesh
        rhs = self.applied.copy()
        if thermal_strain is not None:
            pressure = self.pressure_per_strain * thermal_strain
            np.add.at(rhs, mesh.tets, (pressure * self.volumes)[:, None, None] * self.gradients)
        independent = self.prescribed.copy()
        reduced_load = np.bincount(self.dofs, weights=rhs.ravel(), minlength=independent.size)
        if self.factor is not None:
            independent[self.free] = self.factor.solve(reduced_load[self.free] - self.fixed_load)
        if self.tied_nodes is None:
            displacement = independent[self.dofs].reshape(-1, 3)
            strain, stress = strain_stress(mesh, displacement, self.gradients, self.shear, self.lame, thermal_strain)
            residual = (self.stiffness @ displacement.ravel() - rhs.ravel()).reshape(-1, 3)
        else:
            displacement, strain, stress, residual = self._bonded_fields(independent, thermal_strain)
            if self.factor is not None:
                # A small interface resultant can be sensitive to cancellation
                # in the assembled stiffness and thermal load. Refine once
                # against the physical element stresses, reusing the same LU.
                imbalance = np.bincount(self.dofs, weights=residual.ravel(), minlength=independent.size)
                independent[self.free] -= self.factor.solve(imbalance[self.free])
                displacement, strain, stress, residual = self._bonded_fields(independent, thermal_strain)
        # Summing virtual work on equal displacements gives the external support
        # reaction. The remaining force on each original trace node is the net
        # force exerted on it by its neighbors, also at a multi-body junction.
        grouped = np.bincount(self.dofs, weights=residual.ravel(), minlength=independent.size)
        reaction = np.zeros_like(residual)
        reaction.ravel()[self.supports] = grouped[self.dofs[self.supports]]
        bond = None
        if self.tied_nodes is not None:
            bond = np.zeros_like(residual)
            bond[self.tied_nodes] = residual[self.tied_nodes]
            # At a supported copy the bond balances its neighbors. Summing
            # their forces directly preserves a small bond force in the
            # presence of a much larger load applied at the support itself.
            bond.ravel()[self.supports] = 0.
            neighbors = np.bincount(self.dofs, weights=bond.ravel(), minlength=independent.size)
            bond.ravel()[self.supports] = -neighbors[self.dofs[self.supports]]
            row_scale = abs(self.stiffness) @ np.abs(displacement.ravel()) + np.abs(rhs.ravel())
            scale = np.bincount(self.dofs, weights=row_scale, minlength=independent.size)
            # Measure the free residual in the infinity norm. Individual
            # transverse equations can have zero physical load, while a
            # nonzero prescribed translation contributes stiffness roundoff.
            free_error = np.max(np.abs(grouped[self.free]), initial=0.)
            if (not np.all(np.isfinite(scale)) or not np.all(np.isfinite(bond))
                    or free_error > 1e-10 * np.max(scale[self.free], initial=0.)):
                raise ValueError("bonded elasticity failed the normalized free equilibrium check")
        if not all(np.all(np.isfinite(value)) for value in (displacement, strain, stress, residual, grouped)):
            raise ValueError("elasticity solve produced nonfinite results")
        return dict(displacement=displacement, strain=strain, stress=stress, applied_force=self.applied.copy(),
                    reaction_force=reaction, residual_force=residual, bond_force=bond, _bond_sides=self.bond_sides)


def thermoelastic_snapshots(mesh, temperatures, *, stress_free_temperature, linear_expansion_coefficient, **options):
    """Evaluate one thermal load per snapshot on the original tetrahedral nodes."""
    reference = finite_scalar(stress_free_temperature, "stress_free_temperature")
    if reference < 0:
        raise ValueError("stress_free_temperature must be nonnegative in K")
    alpha = region_property(mesh, linear_expansion_coefficient, "linear_expansion_coefficient", positive=False)
    system = ElasticEquilibrium(mesh, **options)
    for nodal in temperatures:
        with np.errstate(over="ignore", invalid="ignore"):
            mean_delta = np.sum((nodal[mesh.tets] - reference) / 4., axis=1)
            thermal_strain = alpha * mean_delta
        if not np.all(np.isfinite(thermal_strain)):
            raise ValueError("thermal expansion strain exceeds floating-point range")
        yield system.fields(thermal_strain)
