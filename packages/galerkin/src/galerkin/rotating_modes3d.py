# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Natural frequencies of a 3D solid that spins at a constant speed, in the frame that turns with it.

With the angular velocity vector W and the axis through x0, small displacements u about the undeformed
solid, seen in the rotating frame, obey

    M u'' + C u' + (K + K_sigma(sigma0) - K_c) u = 0,
    C = 2 int rho N^T [W]x N   (Coriolis),    K_c = int rho N^T (|W|^2 I - W W^T) N   (spin softening),

where sigma0 is the static stress of the centrifugal force rho (|W|^2 I - W W^T)(x - x0), plus that of any
other static load. The centrifugal force is taken at the undeformed positions, so its stress is exactly
proportional to the speed squared. Everything returned, frequencies included, is measured in the rotating
frame; the supports turn with the solid. Complex modes follow exp(-i omega t).

That form assumes small static displacements. ``static_deformation="large"`` instead finds the static shape u0 at
large rotations, with the centrifugal force at the deformed positions, and vibrates about it: K + K_sigma becomes
the exact tangent K_T(u0) of the St. Venant-Kirchhoff law (:mod:`galerkin._large_static3d`). M, C and K_c are the same.
"""
import warnings
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import LinearOperator, eigs

from . import _elasticity3d, _large_static3d, _pencil3d, buckling3d
from ._public import ResultSurface, refuse_text
from .core.checks import finite_scalar, positive_integer, real_array
from .core.eigen import arpack_rng, arpack_search
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D
from .slender_solid3d import warn_slender_solids

__all__ = ["CampbellDiagram3DResult", "CriticalSpeeds3DResult", "LargeStaticDeformationWarning", "RotatingModes3DResult",
           "campbell_diagram_3d", "critical_speeds_3d", "solve_rotating_modes_3d"]

#: a mode whose growth rate is below this fraction of |omega| counts as neither growing nor decaying
STABLE = 1e-6
#: searches with the modes already found deflated before a missing mode is reported
SEARCHES = 4
#: static rotation (rad) and principal strain above which the small-displacement form warns
SMALL_ROTATION, SMALL_STRAIN = 0.01, 0.01
#: a hinged part: work of the centrifugal force, or stiffness by the spin, below this fraction of its terms is zero
HINGE_WORK = 1e-8
#: principal Green strain above which the St. Venant-Kirchhoff law of the large form warns
LAW_STRAIN = 0.05


class LargeStaticDeformationWarning(RuntimeWarning):
    """The static deformation is outside the range that the chosen form assumes."""


@dataclass(frozen=True, eq=False)
class RotatingModes3DResult(ResultSurface):
    """Modes in ascending |omega|, all in the rotating frame: frequency Re(omega)/(2 pi), growth rate
    Im(omega) (positive: unstable), complex nodal modes (mode, node, xyz) with phi^H M phi = 1, the sense of
    whirl about the axis (+1 a circle in the sense of the spin, -1 against it), relative residuals, and the static
    displacement (node, xyz) under the centrifugal force and the other loads.

    ``unstable_static_modes`` is counted when the static solve has supports of its own (``prestress_displacement``; 0
    without them): the modes in which the static stress has already buckled the solid on those supports, the negative
    eigenvalues of K + K_sigma there (of K_T in the large form). Above 0 the solid cannot keep that static state, and the
    modes belong to no real one. Spin softening is left out: a rotor runs above its critical speeds, where K + K_sigma -
    K_c has negative eigenvalues and nothing has buckled."""

    frequency: np.ndarray
    growth_rate: np.ndarray
    mass_normalized_displacement: np.ndarray
    whirl: np.ndarray
    relative_residual: np.ndarray
    displacement: np.ndarray
    unstable_static_modes: int = 0

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "growth_rate": "1/s", "mass_normalized_displacement": "1/kg^(1/2)",
                              "whirl": "1", "relative_residual": "1", "displacement": "m"})


@dataclass(frozen=True, eq=False)
class CampbellDiagram3DResult(ResultSurface):
    """Rotating-frame frequencies, growth rates and whirl senses (speed, mode), each speed sorted on its own, and the
    ``unstable_static_modes`` (speed,) of :class:`RotatingModes3DResult`."""

    angular_velocity: np.ndarray
    frequency: np.ndarray
    growth_rate: np.ndarray
    whirl: np.ndarray
    unstable_static_modes: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"angular_velocity": "rad/s", "frequency": "Hz", "growth_rate": "1/s", "whirl": "1",
                              "unstable_static_modes": "1"})


@dataclass(frozen=True, eq=False)
class CriticalSpeeds3DResult(ResultSurface):
    """Ascending speeds at which a rotating-frame frequency is zero, the real static shapes (mode, node, xyz)
    with max |u| = 1, relative residuals, and the ``unstable_static_modes`` (mode,) of :class:`RotatingModes3DResult`."""

    angular_velocity: np.ndarray
    critical_displacement: np.ndarray
    relative_residual: np.ndarray
    unstable_static_modes: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"angular_velocity": "rad/s", "critical_displacement": "1", "relative_residual": "1",
                              "unstable_static_modes": "1"})


def _spin_axis(rotation_axis, position):
    axis, point = real_array(rotation_axis, "rotation_axis"), real_array(position, "position")
    if axis.shape != (3,) or point.shape != (3,):
        raise ValueError("rotation_axis and position must be Cartesian vectors of three components")
    length = np.linalg.norm(axis)
    if not length > 0:
        raise ValueError("rotation_axis must not be zero")
    return axis / length, point


def centrifugal_stress(mesh, load, *, youngs_modulus, poisson_ratio, stiffness, free, loose=None, mass=None):
    """(stress (T, Q, 3, 3) at the points of buckling3d's K_sigma, displacement (N, 3)) of nodal forces ``load``.

    loose: (3 N, F) motions without strain energy, on which ``load`` does no work. As many components are held for the
    solve, without a reaction, and the motions are then taken out of the displacement (in ``mass``)."""
    if loose is not None and loose.shape[1]:
        pinned = linalg.qr(loose.T, pivoting=True, mode="r")[1][:loose.shape[1]]
        free = np.setdiff1d(free, pinned)
    k = stiffness[free][:, free]
    scale, (k,) = _pencil3d.scaled(k, (k,))
    try:
        solve, _ = _pencil3d.factorize(k)
    except _pencil3d.Singular as exc:
        raise ValueError(f"singular supported elastic system ({exc})") from None
    rhs = scale * load.ravel()[free]
    x = solve(rhs)
    x += solve(rhs - k @ x)
    u = np.zeros(3 * mesh.num_nodes)
    u[free] = scale * x
    if loose is not None and loose.shape[1]:
        weighted = mass @ loose
        u -= loose @ np.linalg.solve(loose.T @ weighted, weighted.T @ u)
    linear = mesh if isinstance(mesh, Mesh3D) else mesh.linear_mesh
    gradients, _ = _elasticity3d.element_geometry(linear)
    if linear is mesh:
        gradients = gradients[:, None]
    else:
        gradients = np.einsum("qak,tkj->tqaj", _pencil3d.D14, gradients)
    _, _, shear, lame = _elasticity3d.elastic_moduli(linear, youngs_modulus, poisson_ratio)
    local = u.reshape(-1, 3)[mesh.tets]
    du = np.einsum("tqaj,tai->tqij", gradients, local - local[:, :1])
    trace = np.trace(du, axis1=-2, axis2=-1)
    shear, lame = (np.broadcast_to(v, len(mesh.tets)) for v in (shear, lame))
    return (lame[:, None, None, None] * trace[:, :, None, None] * np.eye(3)
            + shear[:, None, None, None] * (du + du.swapaxes(-1, -2))), u.reshape(-1, 3)


class SpinningSolid:
    """The matrices of one solid and axis, for any speed: K + K_sigma(loads), M, and per unit speed the
    Coriolis matrix, K_c and K_sigma of the centrifugal stress. ``free`` selects the vibrating components."""

    def __init__(self, mesh, *, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement, rotation_axis,
                 position, prestress_displacement, traction, body_force_density, temperature, stress_free_temperature,
                 linear_expansion_coefficient, static_deformation="small", allow_rigid_modes=False):
        if static_deformation not in ("small", "large"):
            raise ValueError('static_deformation must be "small" or "large"')
        if static_deformation == "large" and any(
                v is not None for v in (temperature, stress_free_temperature, linear_expansion_coefficient)):
            raise ValueError('static_deformation="large" does not take a temperature')
        for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                            ("mass_density", mass_density), ("prescribed_displacement", prescribed_displacement),
                            ("rotation_axis", rotation_axis), ("position", position),
                            ("prestress_displacement", prestress_displacement)):
            refuse_text(name, value)
        if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
            raise TypeError("rotating modes take a galerkin.Mesh3D or a QuadraticMesh3D")
        self.mesh = mesh
        self.axis, point = _spin_axis(rotation_axis, position)
        _, free = _elasticity3d.supported_dofs(mesh, prescribed_displacement, allow_rigid_modes=allow_rigid_modes)
        self.free = free
        static = prescribed_displacement if prestress_displacement is None else prestress_displacement
        fixed = _elasticity3d.constrained_dofs(mesh, static)
        #: motions of parts that hang on a line or at a point: the spin may hold them, the elastic stiffness does not
        self.static_hinges = _elasticity3d.free_part_motions(mesh, fixed)
        self.hinges = (self.static_hinges if prestress_displacement is None else _elasticity3d.free_part_motions(
            mesh, np.setdiff1d(np.arange(3 * mesh.num_nodes), free).tolist()))[free]
        static_free = np.setdiff1d(np.arange(3 * mesh.num_nodes), np.fromiter(fixed, dtype=int))

        self.scalar_mass = _pencil3d.scalar_mass(mesh, mass_density)
        elastic = buckling3d.elastic_stiffness(mesh, youngs_modulus, poisson_ratio)
        a = self.axis
        cross = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
        outward = np.eye(3) - np.outer(a, a)
        load = self.scalar_mass @ ((mesh.nodes - point) @ outward)
        self.large = _large_static3d.LargeStatic(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio)

        def reduce(matrix):
            return matrix.tocsr()[free][:, free]

        # with static supports of its own, the static state is checked on them: K, K_sigma(loads) and K_sigma(unit spin)
        self.static_loose = None if prestress_displacement is None else static_free
        self.static_elastic = elastic
        self.elastic = reduce(elastic)
        self.mass = reduce(_pencil3d.vector_mass(self.scalar_mass))
        self.coriolis = reduce(2 * sparse.kron(self.scalar_mass, sparse.csr_matrix(cross), format="csr"))
        across = sparse.kron(self.scalar_mass, sparse.csr_matrix(outward), format="csr")
        self.softening = reduce(across)
        self.static_deformation = static_deformation
        if static_deformation == "large":
            self.static = dict(elastic=elastic, across=across, offset=mesh.nodes - point, fixed=fixed,
                               dead=_large_static3d.dead_load(mesh, traction, body_force_density, youngs_modulus=youngs_modulus,
                                                              poisson_ratio=poisson_ratio))
            return
        self._refuse_swing(load)
        sigma, self.unit_displacement = centrifugal_stress(
            mesh, load, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, stiffness=elastic, free=static_free,
            loose=self.static_hinges, mass=_pencil3d.vector_mass(self.scalar_mass))
        self.unit_stress, self.unit_load = sigma, load
        loaded = _pencil3d.static_geometric_stiffness(
            mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, prestress_displacement=static,
            traction=traction, body_force_density=body_force_density, temperature=temperature,
            stress_free_temperature=stress_free_temperature, linear_expansion_coefficient=linear_expansion_coefficient)
        self.stiffness = self.elastic if loaded is None else self.elastic + reduce(loaded[0])
        self.loaded_displacement = np.zeros_like(mesh.nodes) if loaded is None else loaded[1]
        stiffening = buckling3d.geometric_stiffness(mesh, sigma)
        self.stiffening = reduce(stiffening)
        if self.static_loose is not None:
            self.static_loaded = elastic if loaded is None else (elastic + loaded[0]).tocsr()
            self.static_stiffening = stiffening.tocsr()

    def _refuse_swing(self, load):
        """A small static displacement balances the centrifugal force only if that does no work on the free motions."""
        z = self.static_hinges
        if np.any(np.abs(z.T @ load.ravel()) > HINGE_WORK * (np.abs(z).T @ np.abs(load.ravel()))):
            raise ValueError(f"the centrifugal force turns a part that hangs on the rest along a line or at a point "
                             f"({z.shape[1]} free motion{'s' if z.shape[1] > 1 else ''}): there is no static equilibrium at small "
                             "displacements. Join the part by a face, support it, or draw it where the spin holds it")

    def _refuse_neutral_hinges(self, speed):
        """Spin and static stress must stiffen (or drive) every motion that the elastic stiffness leaves free."""
        z = self.hinges
        if not z.shape[1]:
            return
        geometric = self.stiffness - self.elastic + speed ** 2 * (self.stiffening - self.softening)
        size = np.sqrt(np.sum(np.abs(z) * (abs(geometric) @ np.abs(z)), axis=0))
        size[size == 0] = 1.0
        neutral = int(np.sum(np.abs(np.linalg.eigvalsh(z.T @ (geometric @ z) / np.outer(size, size))) <= HINGE_WORK))
        if neutral:
            raise ValueError(f"{neutral} free motion{'s' if neutral > 1 else ''} of parts that meet the rest only along a line or at a "
                             f"point, which nothing holds at {speed:.6g} rad/s: join them to the rest by a face, or support them")

    def unstable_static_modes(self, speed, u):
        """How many modes of the static state ``u`` at ``speed`` are unstable on the supports of the static solve."""
        if self.static_loose is None:
            return 0
        tangent = (self.large.tangent(u.ravel()) if self.static_deformation == "large"
                   else self.static_loaded + speed ** 2 * self.static_stiffening)
        return _pencil3d.negative_modes(self.static_elastic.tocsr(), tangent.tocsr(), self.static_loose)

    def static_state(self, speed, advice='Use static_deformation="large"'):
        """(K + K_sigma - K_c or K_T - K_c on the free components, static displacement (N, 3)); warns outside the form's
        range, with ``advice``."""
        if self.static_deformation == "small":
            self._refuse_neutral_hinges(speed)
            u = self.loaded_displacement + speed ** 2 * self.unit_displacement
            du = self.large.displacement_gradient(u)
            strain = np.max(np.abs(np.linalg.eigvalsh((du + du.swapaxes(-1, -2)) / 2)))
            turn = np.max(np.linalg.norm(du - du.swapaxes(-1, -2), axis=(-2, -1))) / np.sqrt(8)
            if turn > SMALL_ROTATION or strain > SMALL_STRAIN:
                warnings.warn(LargeStaticDeformationWarning(
                    f"at {speed:.6g} rad/s the static loads turn the solid by up to {turn:.3g} rad and strain it by up to "
                    f"{strain:.3g}; the small-displacement form assumes less than {SMALL_ROTATION} of both. {advice}"),
                    stacklevel=4)
            return self.stiffness + speed ** 2 * (self.stiffening - self.softening), u
        u = self.large.equilibrium(squared_speed=speed ** 2, **self.static)
        du = self.large.displacement_gradient(u)
        strain = np.max(np.abs(np.linalg.eigvalsh((du + du.swapaxes(-1, -2) + du.swapaxes(-1, -2) @ du) / 2)))
        if strain > LAW_STRAIN:
            warnings.warn(LargeStaticDeformationWarning(
                f"at {speed:.6g} rad/s the static strain reaches {strain:.3g}; the linear stress-strain law of "
                f'static_deformation="large" assumes less than {LAW_STRAIN}'), stacklevel=4)
        return self.large.tangent(u)[self.free][:, self.free] - speed ** 2 * self.softening, u.reshape(-1, 3)

    def expand(self, vectors):
        """(mode, node, xyz) of columns on the free components."""
        shapes = np.zeros((vectors.shape[1], 3 * self.mesh.num_nodes), dtype=vectors.dtype)
        shapes[:, self.free] = vectors.T
        return shapes.reshape(len(shapes), self.mesh.num_nodes, 3)

    def modes(self, speed, count):
        """(omega, modes, whirl, residual, static displacement) of the ``count`` modes of smallest |omega|."""
        if count > self.free.size:
            raise ValueError("mode_count must not exceed the number of free displacement components "
                             f"({self.free.size})")
        tangent, static = self.static_state(speed)
        scale, (k, c, m) = _pencil3d.scaled(self.elastic, (tangent, speed * self.coriolis, self.mass))
        omega, vectors = _gyroscopic_modes(k, c, m, count)
        vectors = scale[:, None] * vectors
        weighted = self.mass @ vectors
        vectors = vectors / np.sqrt(np.sum(vectors.real * weighted.real + vectors.imag * weighted.imag, axis=0))
        rate = -1j * omega                                        # d/dt of exp(-i omega t)
        forces = [self.elastic @ vectors, (tangent - self.elastic) @ vectors, speed * (self.coriolis @ vectors) * rate,
                  (self.mass @ vectors) * rate ** 2]
        size = sum(np.linalg.norm(f, axis=0) for f in forces)
        residual = np.linalg.norm(sum(forces), axis=0) / size
        if not np.all(np.isfinite(residual) & (residual <= 1e-6)):
            raise ValueError("rotating eigenpair residual exceeds 1e-6; check supports and mesh conditioning")
        shapes = self.expand(vectors)
        return omega, shapes, self._whirl(shapes), residual, static

    def _whirl(self, shapes):
        # two unit vectors with first x second = axis
        first = np.linalg.svd(self.axis[None])[2][1]
        second = np.cross(self.axis, first)
        a, b = shapes @ first, shapes @ second                    # (mode, node)
        weighted_a, weighted_b = (self.scalar_mass @ a.T).T, (self.scalar_mass @ b.T).T
        turning = 2 * np.sum(a.real * weighted_b.imag - a.imag * weighted_b.real, axis=1)
        size = sum(np.sum(v.real * w.real + v.imag * w.imag, axis=1) for v, w in ((a, weighted_a), (b, weighted_b)))
        return np.divide(turning, size, out=np.zeros_like(turning), where=size > 0)


def _gyroscopic_modes(k, c, m, count):
    """omega and modes (columns) of (K - i omega C - omega^2 M) phi = 0, K and M symmetric, C skew, all real.

    The state (u, r) with r = (rate / unit) u is searched for the smallest |rate|, rate = -i omega: the real
    operator (u, r) -> (-K^-1 (C u + unit M r), u / unit) has the eigenvalues 1 / rate. Rates come in the
    sets +-rate and conjugates; one of each set is returned, with Re(omega) >= 0 and the growing sign.
    Along a real omega the inertia of the Hermitian matrix K - i omega C - omega^2 M changes at every real root,
    down or up by the sign of the root's derivative. Below the first critical speed every sign is the same and the
    balance proves that no mode is missing. Above it, two missing modes of opposite sign would cancel, and unstable
    modes are not counted at any speed: there the balance finds most losses but is no proof.
    """
    size = k.shape[0]
    try:
        solve, negative = _pencil3d.factorize(k)
    except _pencil3d.Singular as exc:
        raise ValueError(f"a frequency is zero: the speed is a critical speed ({exc})") from None
    # a few power steps give the size of the lowest omega, so that both halves of the state are comparable
    x = np.random.default_rng(1).standard_normal(size)
    for _ in range(6):
        y = solve(m @ x)
        largest = np.linalg.norm(y) / np.linalg.norm(x)
        x = y / np.linalg.norm(y)
    unit = 1 / np.sqrt(largest)

    def operator(z):
        u, r = np.ravel(z)[:size], np.ravel(z)[size:]
        return np.concatenate([-solve(c @ u + unit * (m @ r)), u / unit])

    basis = np.empty((2 * size, 0))
    rng = np.random.default_rng(0)
    dense = size <= _pencil3d.DENSE or 2 * count + 6 >= 2 * size - 1
    problem = None
    for _ in range(1 if dense else SEARCHES):
        if dense:
            basis = np.eye(2 * size)
        else:
            def deflated(z, q=basis):
                y = operator(z)
                return y - q @ (q.T @ y)
            start = rng.standard_normal(2 * size)
            wanted = min(2 * count + 4, 2 * size - 2)
            _, vectors = arpack_search(eigs, LinearOperator((2 * size, 2 * size), matvec=deflated, dtype=float), k=wanted,
                                       which="LM", v0=start - basis @ (basis.T @ start), ncv=min(2 * size, 2 * wanted + 20),
                                       **arpack_rng("eigs"))
            parts = np.column_stack([basis, vectors.real, vectors.imag])
            left, singular, _ = linalg.svd(parts / np.maximum(np.linalg.norm(parts, axis=0), 1e-300),
                                           full_matrices=False)
            basis = left[:, singular > 1e-8 * singular[0]]
        images = np.column_stack([operator(column) for column in basis.T])
        inverse, ritz = linalg.eig(basis.T @ images)
        keep = np.abs(inverse) > 1e-14 * np.max(np.abs(inverse))
        rate, state = 1 / inverse[keep], basis @ ritz[:, keep]
        chosen = (rate.real >= -STABLE * np.abs(rate)) & (rate.imag <= 0)
        rate, state = rate[chosen], state[:, chosen]
        order = np.argsort(np.abs(rate))[:count]
        omega, vectors = 1j * rate[order], state[:size, order]
        problem = _missing(k, c, m, negative, omega, vectors)
        if len(order) == count and problem == 0:
            return omega, vectors
    raise ValueError(f"the search found {len(order)} of {count} modes, with a balance of {problem} against the inertia "
                     "of the dynamic stiffness; ask for another mode_count or refine the mesh")


def _missing(k, c, m, negative, omega, vectors):
    """Real roots below the highest real one, counted by inertia, minus those found (each with its sign)."""
    real = np.abs(omega.imag) <= STABLE * np.abs(omega)
    if not np.any(real):
        return 0
    cut = np.max(omega.real[real]) * (1 - _pencil3d.COUNT_MARGIN)
    try:
        below = _pencil3d.factorize((k - cut ** 2 * m).astype(complex) - 1j * cut * c)[1]
    except _pencil3d.Singular:
        return 0
    found = 0
    for w, v in zip(omega.real[real], vectors[:, real].T):
        if w < cut:
            inertia = v.real @ (m @ v.real) + v.imag @ (m @ v.imag)
            gyroscopic = 2 * (v.real @ (c @ v.imag))                  # v^H (-i C) v
            found += 1 if 2 * w * inertia > gyroscopic else -1
    return below - negative - found


def solve_rotating_modes_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement,
                            angular_velocity, rotation_axis, position, traction=None,
                            body_force_density=None, temperature=None, stress_free_temperature=None,
                            linear_expansion_coefficient=None, prestress_displacement=None, static_deformation="small",
                            mode_count=1):
    """The modes of smallest |omega| of a supported solid spinning at a constant speed, in the rotating frame.

    ``mesh`` is a ``Mesh3D`` (linear tetrahedra; they lock in bending) or a straight-sided
    ``QuadraticMesh3D``, in metres. ``angular_velocity`` (rad/s) turns the solid by the right-hand rule about
    ``rotation_axis`` (a direction) through the point ``position`` (m). E (Pa), Poisson's ratio and the density (kg/m^3)
    are scalars or region mappings. The supports ``prescribed_displacement`` (zero values) turn with the solid;
    ``prestress_displacement`` gives other supports for the static stress. The static loads are those of
    ``solve_prestressed_modes_3d``, fixed in the rotating frame. An unstable solid is returned, not refused:
    its growth rate is positive.

    ``static_deformation``: "small" (default) linearizes about the undeformed solid with the linear static stress, and
    warns (``LargeStaticDeformationWarning``) when that static solution turns or strains the solid by more than 0.01;
    "large" vibrates about the static shape found at large rotations (small strains; no temperature).
    """
    refuse_text("mode_count", mode_count)
    count = positive_integer(mode_count, "mode_count")
    refuse_text("angular_velocity", angular_velocity)
    speed = finite_scalar(angular_velocity, "angular_velocity")
    solid = SpinningSolid(
        mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, mass_density=mass_density,
        prescribed_displacement=prescribed_displacement, rotation_axis=rotation_axis, position=position,
        prestress_displacement=prestress_displacement, traction=traction, body_force_density=body_force_density,
        temperature=temperature, stress_free_temperature=stress_free_temperature,
        linear_expansion_coefficient=linear_expansion_coefficient, static_deformation=static_deformation)
    warn_slender_solids(mesh, prescribed_displacement)
    omega, shapes, whirl, residual, static = solid.modes(speed, count)
    return RotatingModes3DResult(omega.real / (2 * np.pi), omega.imag, shapes, whirl if speed >= 0 else -whirl, residual,
                                 static, solid.unstable_static_modes(speed, static))


def campbell_diagram_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement,
                        angular_velocity, rotation_axis, position, traction=None,
                        body_force_density=None, temperature=None, stress_free_temperature=None,
                        linear_expansion_coefficient=None, prestress_displacement=None, static_deformation="small",
                        mode_count=1):
    """``solve_rotating_modes_3d`` at every speed of the one-dimensional ``angular_velocity`` (rad/s), with one
    assembly and one static solution. Each speed is sorted on its own: lines that cross are not followed."""
    refuse_text("mode_count", mode_count)
    count = positive_integer(mode_count, "mode_count")
    refuse_text("angular_velocity", angular_velocity)
    speeds = real_array(angular_velocity, "angular_velocity")
    if speeds.ndim != 1 or not speeds.size:
        raise ValueError("angular_velocity must be a nonempty one-dimensional array of speeds")
    solid = SpinningSolid(
        mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, mass_density=mass_density,
        prescribed_displacement=prescribed_displacement, rotation_axis=rotation_axis, position=position,
        prestress_displacement=prestress_displacement, traction=traction, body_force_density=body_force_density,
        temperature=temperature, stress_free_temperature=stress_free_temperature,
        linear_expansion_coefficient=linear_expansion_coefficient, static_deformation=static_deformation)
    warn_slender_solids(mesh, prescribed_displacement)
    rows = []
    for speed in speeds:
        omega, _, whirl, _, static = solid.modes(float(speed), count)
        rows.append((omega.real / (2 * np.pi), omega.imag, whirl if speed >= 0 else -whirl,
                     solid.unstable_static_modes(float(speed), static)))
    frequency, growth, whirl, unstable = (np.array(column) for column in zip(*rows))
    return CampbellDiagram3DResult(speeds.astype(float), frequency, growth, whirl, unstable)


def critical_speeds_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement, rotation_axis,
                       position, traction=None, body_force_density=None, temperature=None,
                       stress_free_temperature=None, linear_expansion_coefficient=None, prestress_displacement=None,
                       mode_count=1):
    """The lowest speeds (rad/s) at which a frequency in the rotating frame is zero.

    They solve (K + K_sigma(loads)) phi = Omega^2 (K_c - K_sigma) phi per unit speed, without a sweep. A force
    fixed in the rotating frame, such as an unbalance, is then in resonance; for a rotor that is
    axisymmetric (or has equal bending stiffness in both planes) this is the forward synchronous whirl.
    """
    refuse_text("mode_count", mode_count)
    count = positive_integer(mode_count, "mode_count")
    solid = SpinningSolid(
        mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, mass_density=mass_density,
        prescribed_displacement=prescribed_displacement, rotation_axis=rotation_axis, position=position,
        prestress_displacement=prestress_displacement, traction=traction, body_force_density=body_force_density,
        temperature=temperature, stress_free_temperature=stress_free_temperature,
        linear_expansion_coefficient=linear_expansion_coefficient)
    if count > solid.free.size:
        raise ValueError(f"mode_count must not exceed the number of free displacement components ({solid.free.size})")
    if solid.hinges.shape[1]:
        raise ValueError(f"{solid.hinges.shape[1]} free motion(s) of parts that meet the rest only along a line or at a point: "
                         "critical_speeds_3d starts from the solid at rest, where nothing holds them. Join them to the rest by "
                         "a face, support them, or sweep the speed with campbell_diagram_3d")
    warn_slender_solids(mesh, prescribed_displacement)
    driving = solid.softening - solid.stiffening
    scale, (k, b) = _pencil3d.scaled(solid.elastic, (solid.stiffness, driving))
    unit = float(np.max(np.abs(b.diagonal())))
    try:
        if _pencil3d.factorize(k)[1]:
            raise _pencil3d.Singular("negative eigenvalues")
    except _pencil3d.Singular as exc:
        raise ValueError(f"the solid at rest is at or above the buckling load of its static loads ({exc})") from None
    b = b / unit
    asked = count
    while True:
        try:
            theta, vectors = buckling3d.largest_theta(b, k, asked)
        except buckling3d.NoPositive:
            raise ValueError("no critical speed: no rotating-frame frequency falls to zero in the searched range") from None
        positive = int(np.sum(theta > buckling3d.ZERO_THETA * np.max(np.abs(theta))))
        if positive < count:
            raise ValueError(f"only {positive} critical speed(s) found, fewer than mode_count = {count}")
        cut = (1 - _pencil3d.COUNT_MARGIN) / theta[count - 1]
        missing = _pencil3d.factorize(k - cut * b)[1] - int(np.sum(1 / theta[:positive] < cut))
        if missing <= 0:
            break
        if asked >= 8 * count + 32:
            raise ValueError(f"{missing} critical speed(s) below the highest returned one were not found")
        asked *= 2
    theta, vectors = theta[:count], scale[:, None] * vectors[:, :count]
    squared = 1 / (theta * unit)
    forces = [solid.stiffness @ vectors, (solid.stiffening @ vectors) * squared, -(solid.softening @ vectors) * squared]
    residual = np.linalg.norm(sum(forces), axis=0) / sum(np.linalg.norm(f, axis=0) for f in forces)
    if not np.all(np.isfinite(residual) & (residual <= 1e-6)):
        raise ValueError("critical-speed residual exceeds 1e-6; check supports and mesh conditioning")
    # warns when the small form is out of its range
    solid.static_state(float(np.sqrt(squared[-1])), "critical_speeds_3d has no other form: sweep the speed with "
                       'campbell_diagram_3d(static_deformation="large")')
    shapes = solid.expand(vectors)
    for shape in shapes:
        shape /= shape.ravel()[np.argmax(np.abs(shape))]
    speeds = np.sqrt(squared)
    return CriticalSpeeds3DResult(speeds, shapes, residual,
                                  np.array([solid.unstable_static_modes(float(speed), None) for speed in speeds]))
