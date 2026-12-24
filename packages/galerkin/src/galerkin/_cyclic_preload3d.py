# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, SI units: the static state of a wheel under loads that repeat in every sector, and what it does to the vibration.

The static state lies in harmonic index 0. Its stress gives K_s, the spin gives K_c = Omega^2 (the mass across the axis) and the Coriolis
matrix C. All repeat in every sector, so they are reduced to an index like the stiffness and the mass:
(K + K_s - K_c) w = omega^2 M w. C is left out of this problem; ``coriolis`` tells how much it would matter.
"""
import warnings
from collections.abc import Mapping

import numpy as np
from scipy import linalg, sparse

from . import _cyclic3d, _pencil3d, buckling3d
from ._quadratic_bulk3d import tet10_basis
from ._tetra_materials import region_property
from .core.checks import finite_scalar, real_array
from .mesh3d import Mesh3D
from .quadratic_mesh3d import TET10_EDGES
from .rotating_modes3d import SMALL_ROTATION, SMALL_STRAIN, LargeStaticDeformationWarning

#: the part of the forces that make it up below which the force of a preload on a rigid motion is rounding
NEUTRAL = 1e-8
#: relative difference of the temperature on matching nodes of the cut faces that is accepted
SAME = 1e-9
#: modes are judged together, for the Coriolis force, up to this many times their coupling apart, and up to this part of their frequency
CLOSE, SAME_GROUP = 10, 0.1


def _points(mesh):
    """(shape functions (Q, n), their gradients (T, Q, n, 3), weights (T, Q) in m^3) at the points of buckling3d's K_sigma."""
    linear = mesh if isinstance(mesh, Mesh3D) else mesh.linear_mesh
    edges = linear.nodes[linear.tets[:, 1:]] - linear.nodes[linear.tets[:, :1]]
    inverse = np.linalg.inv(edges).swapaxes(1, 2)
    gradients = np.concatenate([-inverse.sum(axis=1, keepdims=True), inverse], axis=1)
    volumes = linear.volumes()[:, None]
    if linear is mesh:
        return np.full((1, 4), 0.25), gradients[:, None], volumes
    return tet10_basis(buckling3d.RULE14[0])[0], np.einsum("qak,tkj->tqaj", _pencil3d.D14, gradients), volumes * buckling3d.RULE14[1][None, :]


def _temperature(sector, temperature, reference, expansion):
    """(temperature change at every node, expansion coefficient of every tetrahedron)."""
    mesh = sector.mesh
    if reference is None or expansion is None:
        raise ValueError("a temperature needs stress_free_temperature and linear_expansion_coefficient")
    values = real_array(temperature, "temperature")
    if mesh is not sector.linear and values.shape == (sector.linear.num_nodes,):
        full = np.empty(mesh.num_nodes)
        full[mesh.tets[:, :4]] = values[mesh.tets[:, :4]]
        for middle, (a, b) in enumerate(TET10_EDGES, start=4):
            full[mesh.tets[:, middle]] = (values[mesh.tets[:, a]] + values[mesh.tets[:, b]]) / 2
        values = full
    if values.shape != (mesh.num_nodes,):
        raise ValueError("temperature needs one value (K) per node of the sector mesh")
    delta = values - finite_scalar(reference, "stress_free_temperature")
    apart = np.abs(values[sector.low] - values[sector.high]).max(initial=0.0)
    if apart > SAME * np.abs(values).max():
        raise ValueError(f"the temperature on matching nodes of the two cut faces differs by up to {apart:.3g} K: it must repeat in every sector")
    return delta, np.broadcast_to(region_property(sector.linear, expansion, "linear_expansion_coefficient", positive=False), (mesh.num_tets,))


class Preload:
    """The static state and its matrices on the sector. ``stress`` is K_s, ``softening`` K_c, ``coriolis_matrix`` C."""

    def __init__(self, sector, solid, scalar_mass, mass, held, *, load, speed, temperature, stress_free_temperature, linear_expansion_coefficient):
        self.sector, self.mass, self.speed, self.held = sector, mass, speed, held
        mesh = sector.mesh
        shape, gradients, weights = _points(mesh)
        shear, lame = (solid.shear, solid.lame) if solid.bulk is None else (solid.bulk.shear, solid.bulk.lame)
        shear, lame = (np.broadcast_to(value, (mesh.num_tets,)) for value in (shear, lame))
        thermal = 0.0
        if temperature is not None:
            delta, expansion = _temperature(sector, temperature, stress_free_temperature, linear_expansion_coefficient)
            thermal = expansion[:, None] * (delta[mesh.tets] @ shape.T)
            pressure = weights * (3 * lame + 2 * shear)[:, None] * thermal
            load = load.copy()
            np.add.at(load, mesh.tets, np.einsum("tq,tqai->tai", pressure, gradients))
        elif stress_free_temperature is not None or linear_expansion_coefficient is not None:
            raise ValueError("stress_free_temperature and linear_expansion_coefficient need a temperature")
        if speed:
            load = load + speed ** 2 * (scalar_mass @ sector.outward)
        self.displacement = self._solve(solid.stiffness, load)
        slope = np.einsum("tqaj,tai->tqij", gradients, self.displacement[mesh.tets])
        strain = (slope + slope.swapaxes(-1, -2)) / 2
        self._warn_large(slope, strain)
        # The stress that a free expansion takes away again: what is left of it is rounding, to be judged by this size.
        self.cancelled = None
        if temperature is not None:
            self.cancelled = buckling3d.geometric_stiffness(mesh, np.multiply.outer((3 * lame + 2 * shear)[:, None] * np.abs(thermal), np.eye(3)))
            strain = strain - np.multiply.outer(thermal, np.eye(3))
        trace = np.trace(strain, axis1=-2, axis2=-1)
        sigma = np.multiply.outer(lame[:, None] * trace, np.eye(3)) + 2 * shear[:, None, None, None] * strain
        if not np.isfinite(sigma).all():
            raise ValueError("the static stress is not finite")
        self.stress = buckling3d.geometric_stiffness(mesh, sigma)
        a = sector.axis
        cross = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
        self.softening = speed ** 2 * sparse.kron(scalar_mass, sparse.csr_matrix(np.eye(3) - np.outer(a, a)), format="csr")
        self.coriolis_matrix = 2 * speed * sparse.kron(scalar_mass, sparse.csr_matrix(cross), format="csr")

    def _solve(self, stiffness, load):
        """The displacement (nodes, 3) in index 0. Rigid motions on which the load does no work are held at a few components."""
        sector, basis = self.sector, self.sector.reduction(0, self.held).basis
        motions = sector.free_motions(0, self.held).real
        free = np.arange(basis.shape[1])
        if motions.shape[1]:
            work, size = np.abs(motions.T @ load.ravel()), np.abs(motions).max() * np.abs(load).sum()
            if np.any(work > NEUTRAL * size):
                raise ValueError(f"the loads move the wheel as a whole: the static supports leave {motions.shape[1]} rigid motion(s) free, along or about "
                                 "the axis, on which they do work")
            pinned = linalg.qr((_cyclic3d.adjoint(basis) @ motions).T, pivoting=True, mode="r")[1][:motions.shape[1]]
            free = np.setdiff1d(free, pinned)
        basis = basis[:, free]
        if not basis.shape[1]:
            return np.zeros((sector.mesh.num_nodes, 3))
        try:
            found = _cyclic3d.solve(_cyclic3d.hermitian(basis, stiffness), _cyclic3d.adjoint(basis) @ load.ravel())
        except _pencil3d.Singular as exc:
            raise ValueError(f"singular elastic system of the static state ({exc}): a part can move without strain") from None
        return (basis @ found).reshape(-1, 3)

    def _warn_large(self, slope, strain):
        turn = np.max(np.linalg.norm(slope - slope.swapaxes(-1, -2), axis=(-2, -1))) / np.sqrt(8)
        size = np.max(np.abs(np.linalg.eigvalsh(strain)))
        if turn > SMALL_ROTATION or size > SMALL_STRAIN:
            warnings.warn(LargeStaticDeformationWarning(
                f"the static loads turn the wheel by up to {turn:.3g} rad and strain it by up to {size:.3g}; the modes are those of the undeformed "
                f"shape under its linear stress, which assumes less than {SMALL_ROTATION} of both"), stacklevel=5)

    def neutral(self, index, basis, motions, matrix):
        """The part of the rigid ``motions`` (3 nodes, count) on which ``matrix`` has no force in this index."""
        if not motions.shape[1]:
            return motions
        force = _cyclic3d.adjoint(basis) @ (matrix @ motions)
        gross = abs(matrix) if self.cancelled is None else abs(matrix) + abs(self.cancelled)
        size = np.linalg.norm(abs(basis).T @ (gross @ np.abs(motions)), axis=0).max()
        if not size > 0:
            return motions
        _, singular, vh = np.linalg.svd(force / size)
        return motions @ _cyclic3d.adjoint(vh[int(np.sum(singular > NEUTRAL)):])

    def refuse_unstable(self, stiffness, shift):
        """Refuse a wheel that the spin moves as a whole, and a static state that has buckled, whatever index it buckles into."""
        sector = self.sector
        for index in sector.indices:
            basis = sector.reduction(index, self.held).basis
            if not basis.shape[1]:
                continue
            motions = sector.free_motions(index, self.held)
            if self.speed and self.neutral(index, basis, motions, self.stress - self.softening).shape[1] < motions.shape[1]:
                raise ValueError("the supports leave the wheel free to move across its axis or to tilt: with angular_velocity such motions depend on the "
                                 "Coriolis terms, which are not in this problem. Support the wheel, or use solve_rotating_modes_3d on the whole wheel")
            if self.unstable(index, basis, motions, stiffness, shift):
                raise ValueError(f"the loads have buckled the wheel: its stiffness with the static stress is not positive in harmonic index {index}, "
                                 "so the static state cannot exist")

    def unstable(self, index, basis, motions, stiffness, shift):
        """The number of negative eigenvalues of K + K_s in this index."""
        tangent = _cyclic3d.hermitian(basis, stiffness + self.stress)
        elastic = _cyclic3d.hermitian(basis, stiffness).diagonal().real
        if self.neutral(index, basis, motions, self.stress).shape[1]:
            tangent = tangent + shift * _cyclic3d.hermitian(basis, self.mass)
        scale = sparse.diags(1 / np.sqrt(elastic))
        try:
            return _pencil3d.factorize((scale @ tangent @ scale).tocsr())[1]
        except _pencil3d.Singular:
            return 1

    def coriolis(self, basis, vectors, omega, lumped, last):
        """(shifts in rad/s of the two waves w exp(-i omega t) and conj(w) exp(-i omega t), one column each; second-order size) of modes with unit mass.

        A mode alone shifts by -+w^H (i C) w / 2. Modes that lie closer than ``CLOSE`` times their coupling are one group, whose frequencies
        are the eigenvalues of diag(omega) with the coupling. The shift is nan where a mode above the last one computed could still belong to
        the group: no coupling is larger than the speed. ``last``: whether the basis has no further mode. The size is
        |M^(-1/2) C w|^2 / (2 omega^2) with a diagonal mass: the scale of the relative change by the terms with Omega^2."""
        forces = _cyclic3d.adjoint(basis) @ (self.coriolis_matrix @ (basis @ vectors))
        coupling = -1j * _cyclic3d.adjoint(vectors) @ forces / 2
        coupling = (coupling + _cyclic3d.adjoint(coupling)) / 2
        near = np.abs(omega[:, None] - omega) <= np.minimum(CLOSE * np.abs(coupling), SAME_GROUP * np.minimum(omega[:, None], omega))
        reaches = omega[-1] - omega <= np.minimum(CLOSE * abs(self.speed), SAME_GROUP * omega)
        count, group = sparse.csgraph.connected_components(sparse.csr_matrix(near), directed=False)
        shift = np.full((len(omega), 2), np.nan)
        for number in range(count):
            mine = np.flatnonzero(group == number)
            if last or not reaches[mine].any():
                own, between = np.diag(omega[mine]), coupling[np.ix_(mine, mine)]
                shift[mine] = np.column_stack([np.linalg.eigvalsh(own + sign * between) - omega[mine] for sign in (1, -1)])
        return shift, np.sum(np.abs(forces) ** 2 / lumped[:, None], axis=0) / (2 * omega ** 2)


def refuse_wheel_load(traction, body_force_density):
    from .cyclic_symmetry3d import WheelLoad3D
    values = [body_force_density, traction, *(traction.values() if isinstance(traction, Mapping) else ())]
    if any(isinstance(value, WheelLoad3D) for value in values):
        raise ValueError("a WheelLoad3D differs between sectors: its stress couples the harmonic indices, so modes under it need the whole wheel "
                         "(solve_prestressed_modes_3d)")
