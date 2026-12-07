# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Time-harmonic linear acoustics in 3D: the scalar Helmholtz equation on P1 or P2 tetrahedra, SI units.

    -div((1/rho) grad p) - omega^2 / (rho c^2) p = 0

for the complex pressure amplitude p (Pa) of the time dependence exp(-i omega t), galerkin's public
convention. Boundary conditions on exterior face tags, with n the outward normal of the fluid:

- prescribed acoustic pressure (Pa);
- outward normal velocity v_n (m/s) of the boundary, dp/dn = i omega rho v_n (a rigid wall is v_n = 0,
  the natural condition of every untagged face);
- specific acoustic impedance Z = p / v_n (Pa s/m), dp/dn = i omega rho p / Z; Z = rho c is the first-order
  absorbing condition dp/dn = i k p for a wave leaving along n.

Weak form: int (1/rho) grad p . grad q - omega^2/(rho c^2) p q dV - int i omega p q / Z dS = int i omega v_n q dS.
The mesh is a ``Mesh3D`` (linear tetrahedra) or a ``QuadraticMesh3D`` (ten-node tetrahedra on the same
straight-sided geometry). Density and speed of sound are positive real scalars or {region name: value};
boundary values are constant per face tag. Matrices are exact for coefficients constant per tetrahedron
and per face. The sparse system is solved directly. ``solve_acoustic_modes_3d`` returns the lowest
eigenfrequencies of the rigid or pressure-released cavity, K p = omega^2 M p.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from math import factorial
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh, splu

from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._tetra_materials import refuse_live_3d, region_property
from ._thermal3d_p2 import FACE_MASS as _P2_FACE_MASS
from ._thermal3d_p2 import FACE_LOAD as _P2_FACE_LOAD
from ._thermal3d_p2 import LOCAL_EDGES, assemble as _assemble_p2, unit_stiffness as _p2_unit_stiffness
from .assembly3d import assemble_mass_3d as _assemble_mass_3d, assemble_stiffness_3d as _assemble_stiffness_3d
from .core.checks import refuse_live
from .core.tets import tet_gradients as _tet_gradients
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["AcousticPressure3DResult", "AcousticModes3DResult", "solve_acoustic_pressure_3d",
           "solve_acoustic_modes_3d"]

_P1_FACE_MASS = np.array([[2.0, 1.0, 1.0], [1.0, 2.0, 1.0], [1.0, 1.0, 2.0]]) / 12.0
_P1_FACE_LOAD = np.full(3, 1.0 / 3.0)


def _p2_unit_mass():
    """(10, 10) int phi_i phi_j dV per unit volume, exact: int lam^a dV = 6 V a! / (|a| + 3)!."""
    def poly(i):
        if i < 4:                                     # lam_i (2 lam_i - 1)
            e2, e1 = [0] * 4, [0] * 4
            e2[i], e1[i] = 2, 1
            return {tuple(e2): 2.0, tuple(e1): -1.0}
        a, b = LOCAL_EDGES[i - 4]
        e = [0] * 4
        e[a] += 1
        e[b] += 1
        return {tuple(e): 4.0}

    def integral(exponents):
        num = np.prod([factorial(k) for k in exponents])
        return 6.0 * num / factorial(sum(exponents) + 3)

    basis = [poly(i) for i in range(10)]
    out = np.zeros((10, 10))
    for i in range(10):
        for j in range(10):
            out[i, j] = sum(ci * cj * integral(tuple(x + y for x, y in zip(ei, ej)))
                            for ei, ci in basis[i].items() for ej, cj in basis[j].items())
    return out


_P2_UNIT_MASS = _p2_unit_mass()


@dataclass(frozen=True, eq=False)
class AcousticPressure3DResult(ResultSurface):
    """Complex pressure amplitude (exp(-i omega t)) at every node of the mesh's space, (N,) Pa."""

    acoustic_pressure: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"acoustic_pressure": "Pa"})


@dataclass(frozen=True, eq=False)
class AcousticModes3DResult(ResultSurface):
    """Lowest eigenfrequencies (M,) Hz, ascending, and their real mode shapes (N, M), unit modal mass."""

    frequency: np.ndarray
    acoustic_pressure: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "acoustic_pressure": "Pa"})


def _positive(value, name):
    refuse_text(name, value)
    refuse_live(value, name)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError(f"{name} must be a real number")
    x = float(value)
    if not (np.isfinite(x) and x > 0.0):
        raise ValueError(f"{name} must be a finite number > 0")
    return x


def _complex_value(value, name):
    refuse_text(name, value)
    refuse_live(value, name)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, complex, np.number)):
        raise TypeError(f"{name} must be a real or complex number")
    z = complex(value)
    if not (np.isfinite(z.real) and np.isfinite(z.imag)):
        raise ValueError(f"{name} must be finite")
    return z


def _space(mesh):
    if isinstance(mesh, QuadraticMesh3D):
        return mesh.linear_mesh, mesh, 2
    if isinstance(mesh, Mesh3D):
        mesh.check()
        return mesh, None, 1
    raise TypeError("3D acoustics takes a galerkin.Mesh3D or QuadraticMesh3D")


def _material(linear, mass_density, speed_of_sound):
    for name, value in (("mass_density", mass_density), ("speed_of_sound", speed_of_sound)):
        refuse_text(name, value)
        refuse_live_3d(value, name)
        values = value.values() if isinstance(value, Mapping) else [value]
        for v in values:
            if isinstance(v, (bool, np.bool_, complex, np.complexfloating)):
                raise TypeError(f"{name} must be real")
    rho = region_property(linear, mass_density, "mass_density", positive=True)
    c = region_property(linear, speed_of_sound, "speed_of_sound", positive=True)
    return rho, c


def _matrices(linear, quad, rho, c):
    """Stiffness int (1/rho) grad.grad and mass int phi phi / (rho c^2), over the space's nodes."""
    if quad is None:
        return _assemble_stiffness_3d(linear, 1.0 / rho).tocsr(), _assemble_mass_3d(linear, 1.0 / (rho * c * c)).tocsr()
    _, volume = _tet_gradients(linear)
    k = _assemble_p2(quad, _p2_unit_stiffness(linear) / rho[:, None, None])
    m = _assemble_p2(quad, (volume / (rho * c * c))[:, None, None] * _P2_UNIT_MASS)
    return k, m


def _tag_faces(linear, quad, tags, name):
    refuse_tagged_text(name, tags)
    if not isinstance(tags, Mapping):
        raise ValueError(f"{name} must map exterior face tags to values")
    faces = (quad if quad is not None else linear).tagged_faces
    out = {}
    for tag, value in tags.items():
        refuse_text(name, value)
        if tag not in faces or not len(faces[tag]):
            raise ValueError(f"{name}: unknown or empty exterior face tag {tag!r}")
        out[tag] = (np.asarray(faces[tag], dtype=int), value)
    return out


def _face_areas(nodes, faces):
    p = nodes[faces[:, :3]]
    return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)


def _boundary(linear, quad, n, groups):
    """Face mass (N, N) weighted per tag and face load (N,) weighted per tag, from {tag: (faces, weight)}."""
    mass_ref, load_ref = (_P1_FACE_MASS, _P1_FACE_LOAD) if quad is None else (_P2_FACE_MASS, _P2_FACE_LOAD)
    rows, cols, vals, load = [], [], [], np.zeros(n, dtype=complex)
    for faces, weight in groups:
        area = _face_areas(linear.nodes, faces)
        k = faces.shape[1]
        local = (weight * area)[:, None, None] * mass_ref
        rows.append(np.repeat(faces, k, axis=1).ravel())
        cols.append(np.tile(faces, (1, k)).ravel())
        vals.append(local.ravel())
        np.add.at(load, faces, (weight * area)[:, None] * load_ref)
    if rows:
        mat = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsr()
    else:
        mat = sp.csr_matrix((n, n), dtype=complex)
    return mat, load


def solve_acoustic_pressure_3d(mesh, *, frequency, mass_density, speed_of_sound, prescribed_acoustic_pressure=None,
                               outward_normal_velocity=None, specific_acoustic_impedance=None):
    """Complex pressure amplitude of a driven acoustic field (exp(-i omega t)).

    frequency (Hz, > 0); mass_density (kg/m^3) and speed_of_sound (m/s): positive real scalars or
    {region name: value}; prescribed_acoustic_pressure (Pa), outward_normal_velocity (m/s) and
    specific_acoustic_impedance (Pa s/m, nonzero): {exterior face tag: complex value}. A tag appears in
    at most one of the three. Untagged faces are rigid. Returns an AcousticPressure3DResult.
    """
    linear, quad, order = _space(mesh)
    f = _positive(frequency, "frequency")
    omega = 2.0 * np.pi * f
    rho, c = _material(linear, mass_density, speed_of_sound)
    space_nodes = quad.num_nodes if quad is not None else linear.num_nodes
    k_mat, m_mat = _matrices(linear, quad, rho, c)
    seen = set()
    pressure = _tag_faces(linear, quad, prescribed_acoustic_pressure or {}, "prescribed_acoustic_pressure")
    velocity = _tag_faces(linear, quad, outward_normal_velocity or {}, "outward_normal_velocity")
    impedance = _tag_faces(linear, quad, specific_acoustic_impedance or {}, "specific_acoustic_impedance")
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
    b_imp, _ = _boundary(linear, quad, space_nodes, imp_groups)
    _, load = _boundary(linear, quad, space_nodes, vel_groups)
    system = (k_mat - omega ** 2 * m_mat - 1j * omega * b_imp).astype(complex).tocsr()
    rhs = 1j * omega * load
    p = np.zeros(space_nodes, dtype=complex)
    fixed = np.zeros(space_nodes, dtype=bool)
    for tag, (faces, value) in pressure.items():
        nodes = np.unique(faces)
        p[nodes] = _complex_value(value, f"prescribed_acoustic_pressure[{tag!r}]")
        fixed[nodes] = True
    free = np.flatnonzero(~fixed)
    rhs = rhs - system @ p
    try:
        lu = splu(system[free][:, free].tocsc())
    except RuntimeError as exc:
        raise ValueError("singular acoustic system: the frequency is a resonance of the cavity") from exc
    pivots = np.abs(lu.U.diagonal())
    # a pivot at rounding level of the largest marks a singular system: the frequency is a resonance
    if not pivots.size or pivots.min() <= 1e3 * np.finfo(float).eps * pivots.max():
        raise ValueError("singular acoustic system: the frequency is a resonance of the cavity")
    sol = lu.solve(rhs[free])
    if not np.all(np.isfinite(sol)):
        raise ValueError("singular acoustic system: the frequency is a resonance of the cavity")
    p[free] = sol
    p.flags.writeable = False
    return AcousticPressure3DResult(acoustic_pressure=p)


def solve_acoustic_modes_3d(mesh, *, mass_density, speed_of_sound, mode_count=1, prescribed_acoustic_pressure=None):
    """The ``mode_count`` lowest eigenfrequencies (Hz) of the cavity: K p = omega^2 M p.

    Faces not given a prescribed (zero) pressure are rigid; a fully rigid cavity has the constant mode at
    0 Hz first. prescribed_acoustic_pressure: {exterior face tag: 0}. Returns an AcousticModes3DResult.
    """
    linear, quad, order = _space(mesh)
    refuse_text("mode_count", mode_count)
    if isinstance(mode_count, (bool, np.bool_)) or not isinstance(mode_count, (int, np.integer)):
        raise TypeError("mode_count must be an integer")
    if mode_count < 1:
        raise ValueError("mode_count must be a positive integer")
    rho, c = _material(linear, mass_density, speed_of_sound)
    k_mat, m_mat = _matrices(linear, quad, rho, c)
    n = k_mat.shape[0]
    fixed = np.zeros(n, dtype=bool)
    for tag, (faces, value) in _tag_faces(linear, quad, prescribed_acoustic_pressure or {},
                                          "prescribed_acoustic_pressure").items():
        if _complex_value(value, f"prescribed_acoustic_pressure[{tag!r}]") != 0:
            raise ValueError("modes take a zero prescribed_acoustic_pressure only")
        fixed[np.unique(faces)] = True
    free = np.flatnonzero(~fixed)
    if mode_count >= free.size:
        raise ValueError("mode_count must be smaller than the number of free nodes")
    kf, mf = k_mat[free][:, free].tocsc(), m_mat[free][:, free].tocsc()
    # shift below the spectrum (K is only semidefinite for a rigid cavity)
    scale = abs(kf.diagonal()).max() / abs(mf.diagonal()).max()
    values, vectors = eigsh(kf, k=int(mode_count), M=mf, sigma=-1e-6 * scale, which="LM")
    order_ = np.argsort(values)
    values, vectors = values[order_], vectors[:, order_]
    shapes = np.zeros((n, int(mode_count)))
    shapes[free] = vectors
    freq = np.sqrt(np.maximum(values, 0.0)) / (2.0 * np.pi)
    freq.flags.writeable = False
    shapes.flags.writeable = False
    return AcousticModes3DResult(frequency=freq, acoustic_pressure=shapes)
