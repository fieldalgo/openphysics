# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Time-harmonic vibro-acoustics in 3D: a linear elastic solid coupled to a linear acoustic fluid, SI units.

One conforming tetrahedral mesh holds both media: the regions named in ``solid_region_names`` are solid,
every other region is fluid. The displacement u (m) lives on the nodes of solid tetrahedra, the complex
pressure amplitude p (Pa) on the nodes of fluid tetrahedra; a node of the interface carries both. Time
dependence exp(-i omega t), galerkin's public convention. With n_f the unit normal leaving the fluid:

    solid:  [K_s (1 - i omega beta) - (omega^2 + i omega alpha) M_s] u - S p = f_s
    fluid:  -omega^2 S^T u + [K_f - omega^2 M_f - i omega B_Z] p = i omega L_v
    S[(a, d), b] = int_Gamma N_a (n_f)_d N_b dS

The fluid pressure loads the solid with the traction p n_f, and the interface moves the fluid,
dp/dn_f = omega^2 rho u . n_f (from rho d2u/dt2 = -grad p). K_s and M_s are the elastic stiffness and
consistent mass of ``structural_harmonic3d``; alpha (1/s) and beta (s) its Rayleigh coefficients.
K_f = int (1/rho) grad p . grad q, M_f = int p q / (rho c^2), B_Z the face mass weighted by 1/Z and L_v the
face load of the normal velocity, as in ``acoustics3d``. u and p use the same element: a ``Mesh3D`` gives
P1 for both, a ``QuadraticMesh3D`` P2 for both (straight-sided). Material values are exact per
tetrahedron and boundary values constant per face tag. Every face tag carrying a condition must lie
entirely on tetrahedra of one medium: structural conditions on solid faces, acoustic ones on fluid faces.

``solve_vibroacoustic_modes_3d`` returns the lowest undamped coupled eigenfrequencies of the pencil
K x = omega^2 M x, K = [[K_s, -S], [0, K_f]], M = [[M_s, 0], [S^T, M_f]].
"""
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigs
from .core.solve import splu

from . import _elasticity3d, _structural_eigen
from ._public import ResultSurface, refuse_text
from ._quadratic_bulk3d import bulk_stiffness as _p2_elastic_stiffness
from ._tetra_materials import refuse_live_3d, region_property
from ._thermal3d_p2 import FACE_LOAD as _P2_FACE_LOAD
from ._thermal3d_p2 import FACE_MASS as _P2_FACE_MASS
from ._thermal3d_p2 import assemble as _assemble_p2, unit_stiffness as _p2_unit_stiffness
from ._acoustics3d_common import P1_FACE_LOAD as _P1_FACE_LOAD, P1_FACE_MASS as _P1_FACE_MASS
from ._acoustics3d_common import P2_UNIT_MASS as _P2_UNIT_MASS, boundary_matrices as _boundary
from ._acoustics3d_common import complex_value as _complex_value, face_areas as _face_areas, space as _space
from ._dynamic_stiffness import SYMMETRIC_ORDERING, inverse_one_norm as _inverse_one_norm
from .assembly3d import assemble_mass_3d as _assemble_mass_3d, assemble_stiffness_3d as _assemble_stiffness_3d
from .core.checks import optional_nonnegative_scalar, positive_integer, real_array
from .core.eigen import arpack_rng, arpack_search

__all__ = ["Vibroacoustic3DResult", "VibroacousticModes3DResult", "solve_vibroacoustic_3d",
           "solve_vibroacoustic_modes_3d"]

#: an undamped system is refused when 64 eps ||A^-1||_1 (A scaled) reaches RESONANCE. From NEAR_RESONANCE on it is solved
#: again at a frequency SHIFT higher, with every matrix entry moved by 4 eps, and refused when the displacement or the
#: pressure changes by more than SENSITIVE. The entries are moved because near 0 Hz omega^2 M is lost in the rounding of
#: K - omega^2 M in the same way at both frequencies.
RESONANCE, NEAR_RESONANCE, SHIFT, SENSITIVE = 1.0, 1e-4, 1e-6, 1e-3
_REMEDY = ("the frequency is a resonance, or too close to 0 Hz, where a solid without supports or an enclosed fluid has a "
           "motion without stiffness and the answer is lost in rounding; change or raise the frequency, hold the solid, "
           "or give a fluid face a pressure or an impedance")

_LOCAL_FACES = ((1, 2, 3, 0), (0, 2, 3, 1), (0, 1, 3, 2), (0, 1, 2, 3))   # three corners, then the opposite one


@dataclass(frozen=True, eq=False)
class Vibroacoustic3DResult(ResultSurface):
    """Input frequencies (F,) Hz; complex displacement (F, N, 3) m, zero on nodes without a solid
    tetrahedron; complex pressure (F, N) Pa, zero on nodes without a fluid tetrahedron; and the relative
    residual (F,) of each coupled solve. N counts the nodes of the mesh's space (vertices, plus edge
    midpoints for a QuadraticMesh3D)."""

    frequency: np.ndarray
    displacement: np.ndarray
    acoustic_pressure: np.ndarray
    relative_residual: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "displacement": "m", "acoustic_pressure": "Pa",
                              "relative_residual": "1"})


@dataclass(frozen=True, eq=False)
class VibroacousticModes3DResult(ResultSurface):
    """Lowest coupled eigenfrequencies (M,) Hz, ascending, and their real right eigenvectors: displacement
    (N, 3, M) and pressure (N, M), scaled so the largest |pressure| of each mode is 1 Pa (or, for a mode
    without pressure, the largest |displacement| 1 m); and the relative residual (M,) of each pair."""

    frequency: np.ndarray
    displacement: np.ndarray
    acoustic_pressure: np.ndarray
    relative_residual: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "displacement": "m", "acoustic_pressure": "Pa",
                              "relative_residual": "1"})


# ---------------------------------------------------------------------------------------------------- media


def _solid_tets(linear, solid_region_names):
    if linear.regions is None or linear.region_names is None:
        raise ValueError("vibro-acoustics needs mesh.regions and mesh.region_names to tell solid from fluid")
    if isinstance(solid_region_names, (str, bytes, Mapping)) or not isinstance(solid_region_names, Sequence):
        raise TypeError("solid_region_names must be a sequence of region names")
    names = list(linear.region_names)
    chosen = list(solid_region_names)
    if not all(isinstance(name, str) for name in chosen):
        raise TypeError("solid_region_names must hold region names (str)")
    unknown = [n for n in chosen if n not in names]
    if unknown:
        raise ValueError(f"solid_region_names: unknown regions {unknown}")
    if not chosen or len(set(chosen)) != len(chosen):
        raise ValueError("solid_region_names must name one or more distinct regions")
    solid_ids = [names.index(n) for n in chosen]
    solid = np.isin(np.asarray(linear.regions), solid_ids)
    if not solid.any():
        raise ValueError("no tetrahedron lies in the solid regions")
    if solid.all():
        raise ValueError("no tetrahedron lies in a fluid region")
    fluid_names = [n for n in names if n not in chosen]
    return solid, chosen, fluid_names


def _medium_property(linear, value, label, mask, medium_names, medium, *, positive):
    """(T,) array: the property on the medium's tetrahedra, from a scalar or a map naming exactly the
    medium's regions; NaN elsewhere."""
    refuse_text(label, value)
    refuse_live_3d(value, label)
    if isinstance(value, Mapping):
        unknown = [k for k in value if k not in medium_names]
        missing = [n for n in medium_names if n not in value]
        if unknown or missing:
            raise ValueError(f"{label} regions must be exactly the {medium} regions; missing {missing}, unknown {unknown}")
        full = {n: value.get(n, 1.0) for n in linear.region_names}
        out = region_property(linear, full, label, positive=positive)
    else:
        out = region_property(linear, value, label, positive=positive)
    out = out.copy()
    out[~mask] = np.nan
    return out


def _face_owners(linear):
    """Sorted face keys of every tetrahedron face (4T,), their tetrahedra and opposite vertices."""
    n = np.int64(linear.num_nodes)
    keys, tets, opposite = [], [], []
    for a, b, c, o in _LOCAL_FACES:
        tri = np.sort(linear.tets[:, [a, b, c]], axis=1).astype(np.int64)
        keys.append((tri[:, 0] * n + tri[:, 1]) * n + tri[:, 2])
        tets.append(np.arange(linear.num_tets))
        opposite.append(linear.tets[:, o])
    keys, tets, opposite = np.concatenate(keys), np.concatenate(tets), np.concatenate(opposite)
    order = np.argsort(keys, kind="stable")
    return keys[order], tets[order], opposite[order]


def _owner_tets(linear, owners, faces):
    """Tetrahedron owning each exterior corner triple (F, 3)."""
    keys, tets, _ = owners
    n = np.int64(linear.num_nodes)
    tri = np.sort(np.asarray(faces)[:, :3], axis=1).astype(np.int64)
    wanted = (tri[:, 0] * n + tri[:, 1]) * n + tri[:, 2]
    where = np.searchsorted(keys, wanted)
    return tets[np.minimum(where, len(keys) - 1)]


def _interface(linear, owners, solid):
    """Interface corner triples (F, 3) and unit normals (F, 3) leaving the fluid tetrahedron."""
    keys, tets, opposite = owners
    first = np.flatnonzero(keys[:-1] == keys[1:])                       # interior faces: pairs of entries
    a, b = first, first + 1
    mixed = solid[tets[a]] != solid[tets[b]]
    a, b = a[mixed], b[mixed]
    fluid_entry = np.where(solid[tets[a]], b, a)
    n = np.int64(linear.num_nodes)
    k = keys[fluid_entry]
    tri = np.column_stack((k // (n * n), (k // n) % n, k % n)).astype(np.intp)
    p = linear.nodes[tri]
    normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    into_fluid = np.einsum("fi,fi->f", normal, linear.nodes[opposite[fluid_entry]] - p.mean(axis=1)) > 0
    normal[into_fluid] *= -1.0
    return tri, normal


def _tag_faces(linear, quad, owners, solid, tags, name, medium):
    """{tag: (space faces, value)} of a condition, each tag entirely on the given medium."""
    refuse_text(name, tags)
    if not isinstance(tags, Mapping):
        raise ValueError(f"{name} must map exterior face tags to values")
    corner_faces = linear.tagged_faces
    space_faces = (quad if quad is not None else linear).tagged_faces
    out = {}
    for tag, value in tags.items():
        refuse_text(name, value)
        if tag not in corner_faces or not len(corner_faces[tag]):
            raise ValueError(f"{name}: unknown or empty exterior face tag {tag!r}")
        on_solid = solid[_owner_tets(linear, owners, corner_faces[tag])]
        if (medium == "solid" and not on_solid.all()) or (medium == "fluid" and on_solid.any()):
            raise ValueError(f"{name}: face tag {tag!r} must lie entirely on {medium} tetrahedra")
        out[tag] = (np.asarray(space_faces[tag], dtype=int), value)
    return out


# ------------------------------------------------------------------------------------------------- matrices


def _operators(mesh, solid_region_names, mass_density, youngs_modulus, poisson_ratio, speed_of_sound):
    for name, value in (("mass_density", mass_density), ("youngs_modulus", youngs_modulus),
                        ("poisson_ratio", poisson_ratio), ("speed_of_sound", speed_of_sound)):
        refuse_text(name, value)
    linear, quad, order = _space(mesh)
    solid, solid_names, fluid_names = _solid_tets(linear, solid_region_names)
    fluid = ~solid
    rho = region_property(linear, mass_density, "mass_density", positive=True)
    young = _medium_property(linear, youngs_modulus, "youngs_modulus", solid, solid_names, "solid", positive=True)
    poisson = _medium_property(linear, poisson_ratio, "poisson_ratio", solid, solid_names, "solid", positive=False)
    if np.any((poisson[solid] <= -1) | (poisson[solid] >= 0.5)):
        raise ValueError("poisson_ratio must lie strictly between -1 and 0.5")
    c = _medium_property(linear, speed_of_sound, "speed_of_sound", fluid, fluid_names, "fluid", positive=True)
    shear = np.where(solid, young / (2 * (1 + poisson)), 0.0)
    lame = np.where(solid, young * poisson / ((1 + poisson) * (1 - 2 * poisson)), 0.0)
    rho_s = np.where(solid, rho, 0.0)
    inv_rho_f = np.where(fluid, 1.0 / rho, 0.0)
    compliance = np.where(fluid, 1.0 / (rho * np.where(fluid, c, 1.0) ** 2), 0.0)
    gradients, volumes = _elasticity3d.element_geometry(linear)
    if quad is None:
        n = linear.num_nodes
        k_s = _elasticity3d.stiffness_matrix(linear, gradients, volumes, shear, lame)
        m_scalar = _assemble_mass_3d(linear, rho_s)
        k_f = _assemble_stiffness_3d(linear, inv_rho_f).tocsr()
        m_f = _assemble_mass_3d(linear, compliance).tocsr()
        space_tets = linear.tets
    else:
        n = quad.num_nodes
        k_s = _p2_elastic_stiffness(quad, gradients, volumes, shear, lame)
        m_scalar = _assemble_p2(quad, (volumes * rho_s)[:, None, None] * _P2_UNIT_MASS)
        k_f = _assemble_p2(quad, _p2_unit_stiffness(linear) * inv_rho_f[:, None, None])
        m_f = _assemble_p2(quad, (volumes * compliance)[:, None, None] * _P2_UNIT_MASS)
        space_tets = quad.tets
    m_s = sp.kron(m_scalar, sp.eye(3), format="csr")
    owners = _face_owners(linear)
    tri, normal = _interface(linear, owners, solid)
    if not len(tri):
        raise ValueError("the solid and fluid regions share no face: there is no interface to couple")
    faces = tri if quad is None else quad.lift_faces(tri)
    face_mass = _P1_FACE_MASS if quad is None else _P2_FACE_MASS
    area = _face_areas(linear.nodes, tri)
    kk = faces.shape[1]
    local = area[:, None, None, None] * face_mass[None, :, :, None] * normal[:, None, None, :]   # (F, i, j, d)
    rows = 3 * np.repeat(faces, kk, axis=1)[:, :, None] + np.arange(3)                          # (F, i*j, d)
    cols = np.broadcast_to(np.tile(faces, (1, kk))[:, :, None], rows.shape)
    coupling = sp.coo_matrix((local.reshape(len(faces), kk * kk, 3).ravel(), (rows.ravel(), cols.ravel())),
                             shape=(3 * n, n)).tocsr()
    solid_nodes = np.zeros(n, dtype=bool)
    solid_nodes[np.unique(space_tets[solid])] = True
    fluid_nodes = np.zeros(n, dtype=bool)
    fluid_nodes[np.unique(space_tets[fluid])] = True
    return dict(linear=linear, quad=quad, n=n, solid=solid, owners=owners, volumes=volumes, k_s=k_s.tocsr(),
                m_s=m_s, k_f=k_f, m_f=m_f, coupling=coupling, solid_nodes=solid_nodes, fluid_nodes=fluid_nodes,
                space_tets=space_tets)


def _supports(ops, prescribed_displacement):
    """Fixed displacement equations (indices into 3N), all zero, on solid nodes."""
    if prescribed_displacement is None:
        return np.zeros(0, dtype=int)
    refuse_text("prescribed_displacement", prescribed_displacement)
    if not isinstance(prescribed_displacement, Mapping):
        raise ValueError("prescribed_displacement must map (node, component) to metres")
    fixed = []
    for key, value in prescribed_displacement.items():
        if not isinstance(key, tuple) or len(key) != 2 or any(
                isinstance(i, (bool, np.bool_)) or not isinstance(i, (int, np.integer)) for i in key):
            raise ValueError("prescribed_displacement keys must be integer (node, component) pairs")
        node, axis = map(int, key)
        if not 0 <= node < ops["n"] or not 0 <= axis < 3:
            raise ValueError("prescribed_displacement node or component is out of range")
        if not ops["solid_nodes"][node]:
            raise ValueError(f"prescribed_displacement: node {node} has no solid tetrahedron")
        if _complex_value(value, "prescribed_displacement") != 0:
            raise ValueError("vibro-acoustics requires zero prescribed displacement")
        fixed.append(3 * node + axis)
    return np.unique(np.asarray(fixed, dtype=int))


def _solid_load(ops, body_force_density, traction):
    n, quad, linear = ops["n"], ops["quad"], ops["linear"]
    force = np.zeros((n, 3), dtype=complex)
    if body_force_density is not None:
        refuse_text("body_force_density", body_force_density)
        body = _elasticity3d.load_vector(body_force_density, "body_force_density", complex_amplitude=True)
        weights = ops["volumes"] * ops["solid"]
        if quad is None:
            np.add.at(force, linear.tets, weights[:, None, None] * body / 4)
        else:
            shape = _P2_UNIT_MASS.sum(axis=1)                                    # int phi_i dV per unit volume
            np.add.at(force, quad.tets, weights[:, None, None] * shape[None, :, None] * body)
    if traction is not None:
        groups = _tag_faces(linear, quad, ops["owners"], ops["solid"], traction, "traction", "solid")
        load_ref = _P1_FACE_LOAD if quad is None else _P2_FACE_LOAD
        for tag, (faces, value) in groups.items():
            if callable(value):
                raise ValueError("traction callbacks are not taken by harmonic solves; give constant amplitudes")
            vector = _elasticity3d.load_vector(value, "traction", complex_amplitude=True)
            area = _face_areas(linear.nodes, faces)
            np.add.at(force, faces, area[:, None, None] * load_ref[None, :, None] * vector)
    return force.ravel()


def _frequencies(frequency):
    refuse_text("frequency", frequency)
    values = real_array(frequency, "frequency")
    if values.ndim == 0:
        values = values.reshape(1)
    if values.ndim != 1 or not values.size or np.any(values <= 0):
        raise ValueError("frequency must be a positive number or a nonempty 1D array of positive frequencies in Hz")
    return values


def solve_vibroacoustic_3d(mesh, *, frequency, solid_region_names, mass_density, youngs_modulus, poisson_ratio,
                           speed_of_sound, prescribed_displacement=None, body_force_density=None, traction=None,
                           mass_proportional_damping_coefficient=None,
                           stiffness_proportional_damping_coefficient=None, prescribed_acoustic_pressure=None,
                           outward_normal_velocity=None, specific_acoustic_impedance=None):
    """Coupled displacement and pressure amplitudes of a driven solid–fluid system (exp(-i omega t)).

    mesh: a Mesh3D (P1) or QuadraticMesh3D (P2) with regions; solid_region_names: the solid regions, every
    other region is fluid. frequency (Hz, > 0): a number or a 1D array. mass_density (kg/m^3): scalar or
    {region: value} over all regions; youngs_modulus (Pa) and poisson_ratio: over the solid regions;
    speed_of_sound (m/s): over the fluid regions. Structural conditions on solid face tags and nodes:
    prescribed_displacement {(node, component): 0}, a constant complex body_force_density (N/m^3, solid
    tetrahedra only), traction {tag: complex Cartesian vector, Pa}, Rayleigh mass_ (1/s) and
    stiffness_proportional_damping_coefficient (s). Acoustic conditions on fluid face tags, as in
    ``solve_acoustic_pressure_3d``: prescribed_acoustic_pressure (Pa), outward_normal_velocity (m/s) and
    specific_acoustic_impedance (Pa s/m, nonzero); untagged fluid faces are rigid, untagged solid faces
    traction-free. A solid without supports is allowed; a numerically singular system (an undamped
    resonance) raises ValueError. Returns a Vibroacoustic3DResult.
    """
    refuse_text("mass_proportional_damping_coefficient", mass_proportional_damping_coefficient)
    refuse_text("stiffness_proportional_damping_coefficient", stiffness_proportional_damping_coefficient)
    frequencies = _frequencies(frequency)
    alpha = optional_nonnegative_scalar(mass_proportional_damping_coefficient, "mass_proportional_damping_coefficient")
    beta = optional_nonnegative_scalar(stiffness_proportional_damping_coefficient,
                                       "stiffness_proportional_damping_coefficient")
    ops = _operators(mesh, solid_region_names, mass_density, youngs_modulus, poisson_ratio, speed_of_sound)
    n, linear, quad = ops["n"], ops["linear"], ops["quad"]
    fixed_u = _supports(ops, prescribed_displacement)
    force = _solid_load(ops, body_force_density, traction)
    owners, solid = ops["owners"], ops["solid"]
    pressure = _tag_faces(linear, quad, owners, solid, prescribed_acoustic_pressure or {},
                          "prescribed_acoustic_pressure", "fluid")
    velocity = _tag_faces(linear, quad, owners, solid, outward_normal_velocity or {}, "outward_normal_velocity", "fluid")
    impedance = _tag_faces(linear, quad, owners, solid, specific_acoustic_impedance or {},
                           "specific_acoustic_impedance", "fluid")
    seen = set()
    for group in (pressure, velocity, impedance):
        clash = seen & set(group)
        if clash:
            raise ValueError(f"face tags {sorted(clash)} are given more than one boundary condition")
        seen |= set(group)
    imp_groups = []
    for tag, (faces, value) in impedance.items():
        z = _complex_value(value, f"specific_acoustic_impedance[{tag!r}]")
        if z == 0:
            raise ValueError("specific_acoustic_impedance must be nonzero (use prescribed_acoustic_pressure = 0)")
        imp_groups.append((faces, 1.0 / z))
    vel_groups = [(faces, _complex_value(value, f"outward_normal_velocity[{tag!r}]"))
                  for tag, (faces, value) in velocity.items()]
    b_imp, _ = _boundary(linear, quad, n, imp_groups)
    _, vel_load = _boundary(linear, quad, n, vel_groups)
    p_fixed = np.zeros(n, dtype=complex)
    fixed_p = np.zeros(n, dtype=bool)
    for tag, (faces, value) in pressure.items():
        nodes = np.unique(faces)
        p_fixed[nodes] = _complex_value(value, f"prescribed_acoustic_pressure[{tag!r}]")
        fixed_p[nodes] = True

    u_free = np.setdiff1d(np.flatnonzero(np.repeat(ops["solid_nodes"], 3)), fixed_u)
    p_free = np.flatnonzero(ops["fluid_nodes"] & ~fixed_p)
    p_known = np.flatnonzero(fixed_p)
    s_mat = ops["coupling"]
    k_s, m_s, k_f, m_f = ops["k_s"], ops["m_s"], ops["k_f"], ops["m_f"]
    blocks = dict(kss=k_s[u_free][:, u_free], mss=m_s[u_free][:, u_free], s_up=s_mat[u_free][:, p_free],
                  kff=k_f[p_free][:, p_free], mff=m_f[p_free][:, p_free], bff=b_imp[p_free][:, p_free].tocsr(),
                  s_uk=s_mat[u_free][:, p_known], kfk=k_f[p_free][:, p_known], mfk=m_f[p_free][:, p_known],
                  bfk=b_imp[p_free][:, p_known].tocsr())
    f_u = force[u_free]
    count = frequencies.size
    displacement = np.zeros((count, n, 3), dtype=complex)
    acoustic_pressure = np.zeros((count, n), dtype=complex)
    relative = np.zeros(count)
    energy, work = np.zeros((count, 2)), np.zeros(count)

    def balanced(omega, hz):
        """(system, left, right): the coupled matrix and the diagonals that scale its rows and unknowns to order one.

        The coupling blocks are S and omega^2 S^T. A power of two near omega, moved from the pressure rows to the
        pressure unknowns, makes them equal, whatever the size of the part.
        """
        k_weight = 1.0 - 1j * omega * beta
        m_weight = -omega * omega - 1j * omega * alpha
        if not (np.isfinite(k_weight) and np.isfinite(m_weight)):
            raise ValueError(f"frequency or damping exceeds floating-point range at {hz:g} Hz")
        a_uu = k_weight * blocks["kss"] + m_weight * blocks["mss"]
        a_pp = blocks["kff"] - omega ** 2 * blocks["mff"] - 1j * omega * blocks["bff"]
        system = sp.bmat([[a_uu, -blocks["s_up"]], [-omega ** 2 * blocks["s_up"].T, a_pp]], format="csc")
        diagonal = np.concatenate([abs(k_weight) * blocks["kss"].diagonal() + abs(m_weight) * blocks["mss"].diagonal(),
                                   blocks["kff"].diagonal() + omega ** 2 * blocks["mff"].diagonal()
                                   + omega * abs(blocks["bff"].diagonal())])
        if not np.all(np.isfinite(diagonal) & (diagonal > 0)):
            raise ValueError(f"degenerate vibro-acoustic system at {hz:g} Hz: an unknown has no stiffness or mass")
        scale = 1.0 / np.sqrt(diagonal)
        balance = np.concatenate([np.ones(u_free.size), np.full(p_free.size, 2.0 ** np.round(np.log2(omega)))])
        return system, scale / balance, scale * balance

    def factor(system, left, right):
        return splu((sp.diags(left) @ system @ sp.diags(right)).tocsc(), **({} if quad is None else SYMMETRIC_ORDERING))

    for j, hz in enumerate(frequencies):
        omega = 2.0 * np.pi * hz
        system, left, right = balanced(omega, hz)
        known = p_fixed[p_known]
        a_pk = blocks["kfk"] - omega ** 2 * blocks["mfk"] - 1j * omega * blocks["bfk"]
        rhs = np.concatenate([f_u + blocks["s_uk"] @ known, 1j * omega * vel_load[p_free] - a_pk @ known])
        singular = ValueError(f"singular vibro-acoustic system at {hz:g} Hz: {_REMEDY}")
        try:
            lu = factor(system, left, right)
        except RuntimeError as exc:
            raise singular from exc
        if quad is None:
            pivots = np.abs(lu.U.diagonal())
            if not pivots.size or pivots.min() <= 1e3 * np.finfo(float).eps * pivots.max():
                raise singular
        # ``lu.U`` copies both factors, which doubles the peak memory: on ten-node tetrahedra the estimate of the
        # inverse alone decides, with losses too
        lossless = alpha == 0 and beta == 0 and not imp_groups
        size = _inverse_one_norm(lu) * (64 * np.finfo(float).eps) if lossless or quad is not None else 0.0
        if size >= RESONANCE:
            raise singular
        x = right * lu.solve(left * rhs)
        del lu                              # not held while another matrix is factored
        if lossless and size >= NEAR_RESONANCE:
            beside, left_beside, right_beside = balanced(omega * (1 + SHIFT), hz)
            signs = np.random.default_rng(0).choice([-1.0, 1.0], beside.data.size)
            beside.data = beside.data * (1.0 + 4 * np.finfo(float).eps * signs)
            y = right_beside * factor(beside, left_beside, right_beside).solve(left_beside * rhs)
            for part in (slice(0, u_free.size), slice(u_free.size, None)):
                if np.max(np.abs(y[part] - x[part]), initial=0.0) > SENSITIVE * np.max(np.abs(x[part]), initial=0.0):
                    raise ValueError(f"vibro-acoustic system too close to singular at {hz:g} Hz: {_REMEDY}")
        if not np.all(np.isfinite(x)):
            raise singular
        residual = left * (system @ x - rhs)                    # scaled rows: forces and pressures are not mixed
        denominator = np.linalg.norm(left * (abs(system) @ abs(x))) + np.linalg.norm(left * rhs)
        relative[j] = np.linalg.norm(residual) / denominator if denominator else 0.0
        if not np.isfinite(relative[j]) or relative[j] > 1e-8:
            raise ValueError(f"vibro-acoustic residual exceeds 1e-8 at {hz:g} Hz")
        motion = x[:u_free.size]
        spring = blocks["kss"] @ motion
        energy[j] = motion.real @ spring.real, motion.imag @ spring.imag
        work[j] = abs(motion @ ((1 - 1j*omega*beta)*spring - (omega**2 + 1j*omega*alpha)*(blocks["mss"] @ motion)))
        displacement[j].ravel()[u_free] = motion
        acoustic_pressure[j, p_free] = x[u_free.size:]
        acoustic_pressure[j, p_known] = known
    if quad is None:                              # the fluid's displacement is no strain: next to no stiffness there
        solid_names = {linear.region_names[k] for k in np.unique(np.asarray(linear.regions)[solid])}
        inside = {name: name in solid_names for name in linear.region_names}
        young, poisson = (value if isinstance(value, Mapping) else dict.fromkeys(solid_names, value) for value in (youngs_modulus, poisson_ratio))
        none = 1e-20*min(float(young[name]) for name in solid_names)
        _structural_eigen.warn_response_locking(frequencies, *_structural_eigen.response_error(_structural_eigen.jump_energy(
            linear, np.concatenate([displacement.real, displacement.imag]), {name: young[name] if solid_ else none for name, solid_ in inside.items()},
            {name: poisson[name] if solid_ else 0.0 for name, solid_ in inside.items()})[0], energy, work))
    for array in (frequencies, displacement, acoustic_pressure, relative):
        array.flags.writeable = False
    return Vibroacoustic3DResult(frequency=frequencies, displacement=displacement,
                                 acoustic_pressure=acoustic_pressure, relative_residual=relative)


def solve_vibroacoustic_modes_3d(mesh, *, solid_region_names, mass_density, youngs_modulus, poisson_ratio,
                                 speed_of_sound, prescribed_displacement=None, prescribed_acoustic_pressure=None,
                                 mode_count=1):
    """The ``mode_count`` lowest undamped coupled eigenfrequencies (Hz) and their right eigenvectors.

    Solves K x = omega^2 M x with K = [[K_s, -S], [0, K_f]] and M = [[M_s, 0], [S^T, M_f]] by shift-invert
    Arnoldi just below zero. Materials and supports as ``solve_vibroacoustic_3d``; prescribed_acoustic_pressure
    takes zeros only; untagged fluid faces are rigid, so a fluid enclosed by rigid walls and the solid has a
    0 Hz mode (constant pressure with its static deflection). Returns a VibroacousticModes3DResult.
    """
    refuse_text("mode_count", mode_count)
    count = positive_integer(mode_count, "mode_count")
    ops = _operators(mesh, solid_region_names, mass_density, youngs_modulus, poisson_ratio, speed_of_sound)
    n, linear, quad = ops["n"], ops["linear"], ops["quad"]
    fixed_u = _supports(ops, prescribed_displacement)
    fixed_p = np.zeros(n, dtype=bool)
    for tag, (faces, value) in _tag_faces(linear, quad, ops["owners"], ops["solid"],
                                          prescribed_acoustic_pressure or {}, "prescribed_acoustic_pressure",
                                          "fluid").items():
        if _complex_value(value, f"prescribed_acoustic_pressure[{tag!r}]") != 0:
            raise ValueError("modes take a zero prescribed_acoustic_pressure only")
        fixed_p[np.unique(faces)] = True
    u_free = np.setdiff1d(np.flatnonzero(np.repeat(ops["solid_nodes"], 3)), fixed_u)
    p_free = np.flatnonzero(ops["fluid_nodes"] & ~fixed_p)
    size = u_free.size + p_free.size
    if count >= size - 1:
        raise ValueError("mode_count must be smaller than the number of free unknowns minus one")
    s_up = ops["coupling"][u_free][:, p_free]
    k_ss, m_ss = ops["k_s"][u_free][:, u_free], ops["m_s"][u_free][:, u_free]
    k_ff, m_ff = ops["k_f"][p_free][:, p_free], ops["m_f"][p_free][:, p_free]
    # Scale each unknown so the stiffness and mass diagonals are comparable: D K D x' = lambda D M D x'.
    diag_k = np.concatenate([k_ss.diagonal(), k_ff.diagonal()])
    diag_m = np.concatenate([m_ss.diagonal(), m_ff.diagonal()])
    if not np.all(diag_m > 0):
        raise ValueError("degenerate vibro-acoustic system: an unknown has no mass")
    # lambda is solved in ``unit`` (a power of two near its largest scale, 1/s^2), because ARPACK's convergence test has
    # an absolute floor; sqrt(unit) moved from the pressure rows to the pressure unknowns balances -S and S^T.
    unit = 2.0 ** np.round(np.log2(float(np.max(diag_k / diag_m))))
    balance = np.concatenate([np.ones(u_free.size), np.full(p_free.size, 2.0 ** np.round(0.5 * np.log2(unit)))])
    shift = -1e-6 * float(np.max(diag_k / diag_m)) / unit
    left, scale = sp.diags(1.0 / np.sqrt(diag_m) / balance), sp.diags(1.0 / np.sqrt(diag_m) * balance)
    stiffness = left @ (sp.bmat([[k_ss, -s_up], [None, k_ff]], format="csc") / unit) @ scale
    mass = left @ sp.bmat([[m_ss, None], [s_up.T, m_ff]], format="csc") @ scale
    try:
        lu = splu((stiffness - shift * mass).tocsc())
    except RuntimeError as exc:
        raise ValueError("singular shifted vibro-acoustic pencil") from exc
    operator = sp.linalg.LinearOperator((size, size), matvec=lambda v: lu.solve(mass @ v), dtype=float)
    theta, vectors = arpack_search(eigs, operator, k=count, which="LM", v0=np.ones(size), **arpack_rng("eigs"))
    values = (shift + 1.0 / theta) * unit
    shift *= unit
    order = np.argsort(values.real)
    values, vectors = values[order], vectors[:, order]
    if np.any(np.abs(values.imag) > 1e-6 * np.maximum(np.abs(values.real), abs(shift))):
        raise ValueError("the coupled pencil returned complex eigenvalues: check the supports and materials")
    values = values.real
    vectors = scale @ vectors
    # each eigenvector of a real pencil with a real eigenvalue is real up to a complex factor
    pivot = np.argmax(np.abs(vectors), axis=0)
    vectors = (vectors / vectors[pivot, np.arange(count)]).real
    full_k = sp.bmat([[k_ss, -s_up], [None, k_ff]], format="csr")
    full_m = sp.bmat([[m_ss, None], [s_up.T, m_ff]], format="csr")
    kx, mx = full_k @ vectors, full_m @ vectors
    lam = np.maximum(values, 0.0)
    # relative to the uncancelled magnitudes, so a 0 Hz mode (K x = 0) is judged by the size of K and M
    size_k = np.linalg.norm(abs(full_k) @ np.abs(vectors), axis=0)
    size_m = np.linalg.norm(abs(full_m) @ np.abs(vectors), axis=0)
    residual = np.linalg.norm(kx - mx * values, axis=0) / (size_k + np.abs(values) * size_m)
    displacement = np.zeros((n * 3, count))
    displacement[u_free] = vectors[:u_free.size]
    pressure = np.zeros((n, count))
    pressure[p_free] = vectors[u_free.size:]
    peak = np.abs(pressure).max(axis=0)
    norm = np.where(peak > 0, peak, np.abs(displacement).max(axis=0))
    displacement /= norm
    pressure /= norm
    displacement = displacement.reshape(n, 3, count)
    frequency = np.sqrt(lam) / (2.0 * np.pi)
    for array in (frequency, displacement, pressure, residual):
        array.flags.writeable = False
    return VibroacousticModes3DResult(frequency=frequency, displacement=displacement, acoustic_pressure=pressure,
                                      relative_residual=residual)
