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
and per face. The sparse system is solved directly, or with solver="gmres" by GMRES preconditioned with a
shifted-Laplacian AMG V-cycle (galerkin._acoustics3d_iterative). ``solve_acoustic_modes_3d`` returns the lowest
eigenfrequencies of the rigid or pressure-released cavity, K p = omega^2 M p.

Narrow tubes and slits (``NarrowDuct``, ``narrow_regions``): in a named region the fluid is replaced by the
low-reduced-frequency equivalent fluid of a circular tube or a slit, whose complex effective density
rho_eff(omega) and bulk modulus K_eff(omega) carry the viscous and thermal boundary-layer losses of the
duct's walls (galerkin._thermoviscous). The region's matrices then use 1/rho_eff and 1/K_eff in place of
1/rho and 1/(rho c^2). The region stands for ducts of the given cross-section whose length runs through it;
its mesh need not resolve the cross-section, which the model replaces.

A Cartesian perfectly matched layer (``PMLBox``) can surround an inner box of the domain: outside the inner
box along axis j the coordinate is stretched, s_j = 1 + i sigma_j / omega with sigma_j = sigma_max (xi / d)^2,
xi the distance beyond the inner box's face and d the layer's thickness on that side. A point beyond the
box on two or three axes (edges and corners) takes every stretching. The weak form becomes
int (1/rho) grad p . Lambda grad q - omega^2 s_x s_y s_z / (rho c^2) p q dV with
Lambda = diag(s_y s_z / s_x, s_x s_z / s_y, s_x s_y / s_z). Tetrahedra with every vertex in the inner box keep
the exact matrices; the others are integrated with the Grundmann-Moeller degree-5 rule. A layer of
continuous reflection exp(-2 sigma_max d / (3 c)) at normal incidence is the target of ``sigma_max``.

Thin layers inside the gas (``interior_impedances``), such as a perforated plate, on named faces inside the mesh: with
Z = (p1 - p2) / v_n, v_n from side 1 to side 2, both sides together add -(i omega / Z) int (p1 - p2)(q1 - q2) dS to the weak
form. The nodes of those faces are doubled where the layer parts the gas (galerkin._interior_interfaces3d).

A porous absorber whose frame moves (``MovingFrame`` in ``porous_regions``, on ten-node tetrahedra) adds the frame's three
displacements as unknowns: Biot's equations in displacement and pore pressure (galerkin._moving_frame3d).
"""
import warnings
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from itertools import product
from math import factorial
from types import MappingProxyType
import warnings

import numpy as np
import scipy.sparse as sp
from scipy.fft import dct
from scipy.linalg import eigh
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import ArpackNoConvergence, eigsh, splu

from ._acoustics3d_common import P2_UNIT_MASS as _P2_UNIT_MASS, boundary_matrices as _boundary
from ._acoustics3d_common import complex_value as _complex_value, face_areas as _face_areas, space as _space
from ._interior_interfaces3d import Jumps as _Jumps, cut as _cut
from . import _moving_frame3d
from ._moving_frame3d import cost as moving_frame_cost
from ._elimination import Elimination
from ._missing_modes import complete, negative_eigenvalues
from ._resonant_correction import UNRESOLVED, corrected
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from . import _thermoviscous
from ._pivot_check import clearly_regular as _clearly_regular, pivots_accepted as _pivots_accepted
from .core.eigen import arpack_rng
from .perforated_plates import PerforatedPlate, PerforatedPlateWarning
from .perforated_plates import absorber_contact as _absorber_contact, layer_impedance as _layer_impedance
from .porous_acoustics import (SHEET_RATIO, MovingFrame, PorousMaterialWarning, lies_on as _lies_on, frame_contacts as _frame_contacts,
                               moving_frames as _moving_frames,
                               moving_wall_text as _moving_wall_text, region_fluids as _region_fluids, sheet_text as _sheet_text)
from ._tetra_materials import refuse_live_3d, region_property
from ._thermal3d_p2 import STIFFNESS_POINTS as _STIFFNESS_POINTS, assemble as _assemble_p2, unit_stiffness as _p2_unit_stiffness
from ._thermal3d_p2 import basis as _p2_basis, basis_gradients as _p2_basis_gradients
from .assembly3d import assemble_mass_3d as _assemble_mass_3d, assemble_stiffness_3d as _assemble_stiffness_3d
from .core.checks import refuse_live
from .core.dissection import cross_section, dissected_factor, nested_dissection
from .core.tets import tet_gradients as _tet_gradients

__all__ = ["AcousticPressure3DResult", "AcousticModes3DResult", "AcousticTransient3DResult", "AcousticDispersionWarning",
           "PMLBox", "NarrowDuct",
           "solve_acoustic_pressure_3d", "solve_acoustic_modes_3d", "solve_acoustic_transient_3d"]

@dataclass(frozen=True, eq=False)
class AcousticPressure3DResult(ResultSurface):
    """Complex pressure amplitude (exp(-i omega t)) at every node of the mesh's space, (N,) Pa, and the time-averaged
    power lost in ``porous_regions`` (W).

    With ``interior_impedances``, else empty or None: interior_impedance_dissipation {tag: W}, the time-averaged power lost in
    each; interior_transfer_impedance {tag: the complex Z that was solved with}; and, since the nodes on them are doubled,
    acoustic_pressure has the N values of the mesh's nodes, one side's on a layer, then those of the copies. node_origin (N',)
    is the mesh's node behind each value, cells (T, 4) or (T, 10) the tetrahedra in this numbering, and
    interior_impedance_faces {tag: (side 1, side 2)}, (F, 3) or (F, 6) each, the faces with their nodes in the same order,
    wound so that their normal points from side 1 to side 2; side 1 is one side of each connected piece of a layer, the one
    that its first face as given points out of. A tag of ``surface_mass_density`` doubles the nodes in the same way.

    With a MovingFrame in ``porous_regions``, else None or 0: frame_displacement (N, 3) m, nan off the frames, and
    frame_dissipation (W), the part of porous_dissipation that is lost in the frame's own damping."""

    acoustic_pressure: np.ndarray
    porous_dissipation: float = 0.0
    interior_impedance_dissipation: dict = field(default_factory=dict)
    interior_transfer_impedance: dict = field(default_factory=dict)
    interior_impedance_faces: dict = None
    cells: np.ndarray = None
    node_origin: np.ndarray = None
    frame_displacement: np.ndarray = None
    frame_dissipation: float = 0.0

    BASIS = "3d"
    UNITS = MappingProxyType({"acoustic_pressure": "Pa", "porous_dissipation": "W", "interior_impedance_dissipation": "W",
                              "interior_transfer_impedance": "Pa s/m", "frame_displacement": "m", "frame_dissipation": "W"})


class AcousticDispersionWarning(UserWarning):
    """The time step delays or the cells advance the waves of a transient result noticeably; the result is unchanged."""


@dataclass(frozen=True, eq=False)
class AcousticTransient3DResult(ResultSurface):
    """A transient acoustic field: ``time`` (T,) s; ``acoustic_pressure`` (T, N) Pa at every node of the mesh's
    space and step; ``acoustic_energy`` (T,) J, the discrete energy 1/2 p^T M p + 1/2 Phi^T K Phi of the fluid
    (Phi the time integral of p), which the scheme conserves exactly without drive or absorbing faces."""

    time: np.ndarray
    acoustic_pressure: np.ndarray
    acoustic_energy: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"time": "s", "acoustic_pressure": "Pa", "acoustic_energy": "J"})


@dataclass(frozen=True, eq=False)
class AcousticModes3DResult(ResultSurface):
    """Lowest eigenfrequencies (M,) Hz, ascending, and their real mode shapes (N, M), unit modal mass."""

    frequency: np.ndarray
    acoustic_pressure: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "acoustic_pressure": "Pa"})


@dataclass(frozen=True)
class NarrowDuct:
    """A narrow circular tube or slit, as an equivalent fluid with viscous and thermal wall losses.

    cross_section: "circle" (give ``radius``, m) or "slit" (give ``gap``, the full width between the two
    walls, m). dynamic_viscosity (Pa s), thermal_conductivity (W/(m K)), specific_heat_capacity at constant
    pressure (J/(kg K)) and ambient_temperature (K) of the gas: positive real scalars. The gas is ideal and
    the walls are isothermal and no-slip. Used with ``solve_acoustic_pressure_3d(..., narrow_regions=...)``;
    ``effective_fluid`` gives the complex density and bulk modulus at a frequency.
    """

    cross_section: str
    radius: float = None
    gap: float = None
    dynamic_viscosity: float = None
    thermal_conductivity: float = None
    specific_heat_capacity: float = None
    ambient_temperature: float = None

    def __init__(self, *, cross_section, radius=None, gap=None, dynamic_viscosity, thermal_conductivity,
                 specific_heat_capacity, ambient_temperature):
        for name, value in (("radius", radius), ("gap", gap), ("dynamic_viscosity", dynamic_viscosity),
                            ("thermal_conductivity", thermal_conductivity),
                            ("specific_heat_capacity", specific_heat_capacity),
                            ("ambient_temperature", ambient_temperature)):
            refuse_text(name, value)
        if not isinstance(cross_section, str) or cross_section not in _thermoviscous.SHAPES:
            raise ValueError(f"cross_section must be one of {_thermoviscous.SHAPES}, not {cross_section!r}")
        if cross_section == "circle":
            if radius is None or gap is not None:
                raise ValueError('cross_section="circle" takes radius (m) and no gap')
            size = {"radius": _positive(radius, "radius"), "gap": None}
        else:
            if gap is None or radius is not None:
                raise ValueError('cross_section="slit" takes gap (m, the full width) and no radius')
            size = {"radius": None, "gap": _positive(gap, "gap")}
        values = dict(cross_section=cross_section, **size,
                      dynamic_viscosity=_positive(dynamic_viscosity, "dynamic_viscosity"),
                      thermal_conductivity=_positive(thermal_conductivity, "thermal_conductivity"),
                      specific_heat_capacity=_positive(specific_heat_capacity, "specific_heat_capacity"),
                      ambient_temperature=_positive(ambient_temperature, "ambient_temperature"))
        for name, value in values.items():
            object.__setattr__(self, name, value)

    def effective_fluid(self, *, frequency, mass_density, speed_of_sound):
        """(rho_eff in kg/m^3, K_eff in Pa), complex, at ``frequency`` (Hz) for a gas of the given mass
        density (kg/m^3) and adiabatic speed of sound (m/s), exp(-i omega t)."""
        f = _positive(frequency, "frequency")
        rho = _positive(mass_density, "mass_density")
        c = _positive(speed_of_sound, "speed_of_sound")
        size = self.radius if self.cross_section == "circle" else 0.5 * self.gap
        return _thermoviscous.effective_fluid(
            self.cross_section, size, omega=2.0 * np.pi * f, rho=rho, c=c, eta=self.dynamic_viscosity,
            kappa=self.thermal_conductivity, cp=self.specific_heat_capacity, t0=self.ambient_temperature)


_SIDES = ("x0", "x1", "y0", "y1", "z0", "z1")


@dataclass(frozen=True, kw_only=True)
class PMLBox:
    """A Cartesian perfectly matched layer around the inner box [lower_corner_position,
    upper_corner_position] (m, (x, y, z) each).

    pml_thickness: {side: m} and pml_absorption_rate: {side: 1/s}, each > 0, for the sides "x0", "x1",
    "y0", "y1", "z0" and "z1" (lower and upper face per axis, the tags of ``box_mesh``) that carry a layer;
    the two maps name the same sides. The mesh must extend beyond the inner box by exactly the thickness
    on those sides and not at all on the others. On a side, sigma = pml_absorption_rate (xi / d)^2 and
    s = 1 + i sigma / omega, xi being the distance beyond the inner box and d the thickness.
    """

    lower_corner_position: tuple
    upper_corner_position: tuple
    pml_thickness: Mapping
    pml_absorption_rate: Mapping

    def __post_init__(self):
        lower = _real_vector(self.lower_corner_position, "lower_corner_position")
        upper = _real_vector(self.upper_corner_position, "upper_corner_position")
        if np.any(lower >= upper):
            raise ValueError("lower_corner_position must be below upper_corner_position on every axis")
        maps = {}
        for name in ("pml_thickness", "pml_absorption_rate"):
            value = getattr(self, name)
            refuse_text(name, value)
            if not isinstance(value, Mapping) or not value or set(value) - set(_SIDES):
                raise ValueError(f"{name} must map one or more of {', '.join(_SIDES)} to a positive number")
            maps[name] = MappingProxyType({side: _positive(v, f"{name}[{side!r}]") for side, v in value.items()})
        if set(maps["pml_thickness"]) != set(maps["pml_absorption_rate"]):
            raise ValueError("pml_thickness and pml_absorption_rate must name the same sides")
        object.__setattr__(self, "lower_corner_position", tuple(lower))
        object.__setattr__(self, "upper_corner_position", tuple(upper))
        for name, value in maps.items():
            object.__setattr__(self, name, value)


def _grundmann_moeller(s):
    """Barycentric points (Q, 4) and weights (Q,) summing to 1 of the Grundmann-Moeller rule of degree
    2 s + 1 on a tetrahedron; the integral of f is the volume times sum(w f). Some weights are negative."""
    n, d = 3, 2 * s + 1
    points, weights = [], []
    for i in range(s + 1):
        denom = d + n - 2 * i
        w = (-1) ** i * 2.0 ** (-2 * s) * denom ** d / (factorial(i) * factorial(d + n - i)) * factorial(n)
        for beta in product(range(s - i + 1), repeat=n + 1):
            if sum(beta) == s - i:
                points.append([(2 * b + 1) / denom for b in beta])
                weights.append(w)
    return np.array(points), np.array(weights)


_GM5 = _grundmann_moeller(2)


def _real_vector(value, name):
    refuse_text(name, value)
    refuse_live(value, name)
    v = np.asarray(value)
    if v.shape != (3,) or v.dtype.kind not in "iuf":
        raise TypeError(f"{name} must be three real numbers")
    v = v.astype(float)
    if not np.all(np.isfinite(v)):
        raise ValueError(f"{name} must be finite")
    return v


def _pml_setup(pml, linear):
    """(lower, upper, thickness (3, 2), sigma_max (3, 2) zero on sides without a layer, tolerance)."""
    if not isinstance(pml, PMLBox):
        raise TypeError("pml must be a galerkin.acoustics3d.PMLBox")
    lower, upper = np.array(pml.lower_corner_position), np.array(pml.upper_corner_position)
    thickness, sigma = np.ones((3, 2)), np.zeros((3, 2))
    layer = np.zeros((3, 2), dtype=bool)
    for side in pml.pml_thickness:
        axis, end = "xyz".index(side[0]), int(side[1])
        thickness[axis, end], sigma[axis, end] = pml.pml_thickness[side], pml.pml_absorption_rate[side]
        layer[axis, end] = True
    lo, hi = linear.nodes.min(axis=0), linear.nodes.max(axis=0)
    tol = 1e-9 * float(np.max(hi - lo))
    if np.any(lower < lo - tol) or np.any(upper > hi + tol):
        raise ValueError("the PML's inner box must lie inside the mesh's bounding box")
    extent = np.stack([lower - lo, hi - upper], axis=1)                       # (3, 2) beyond the inner box
    if np.any(~layer & (extent > tol)):
        raise ValueError("the mesh extends beyond the PML's inner box on a side without a layer")
    if np.any(layer & (np.abs(extent - thickness) > tol)):
        raise ValueError("pml_thickness must equal the mesh's extent beyond the inner box on every side with a layer")
    return lower, upper, thickness, sigma, tol


def _stretch(setup, x, omega):
    """(..., 3) complex s_j at points x (..., 3)."""
    lower, upper, thickness, sigma, _ = setup
    below = np.clip(lower - x, 0.0, None) / thickness[:, 0]
    above = np.clip(x - upper, 0.0, None) / thickness[:, 1]
    return 1.0 + 1j / omega * (sigma[:, 0] * below ** 2 + sigma[:, 1] * above ** 2)


def _pml_coefficients(s):
    """Lambda's diagonal (..., 3) and the mass factor s_x s_y s_z (...,) from the stretchings (..., 3)."""
    volume = s[..., 0] * s[..., 1] * s[..., 2]
    return volume[..., None] / s ** 2, volume


def _pml_matrices(linear, quad, rho, c, setup, omega, rule=None):
    """Stiffness and mass as ``_matrices``, with the stretched coefficients on the tetrahedra not inside
    the inner box (integrated with ``rule``, default Grundmann-Moeller degree 5)."""
    lower, upper, _, _, tol = setup
    corners = linear.nodes[linear.tets]                                       # (T, 4, 3)
    inside = np.all((corners >= lower - tol) & (corners <= upper + tol), axis=(1, 2))
    keep = inside.astype(float)
    if quad is None:
        k = _assemble_stiffness_3d(linear, keep / rho).tocsr()
        m = _assemble_mass_3d(linear, keep / (rho * c * c)).tocsr()
        tets = linear.tets
    else:
        _, volume = _tet_gradients(linear)
        k = _assemble_p2(quad, _p2_unit_stiffness(linear) * (keep / rho)[:, None, None])
        m = _assemble_p2(quad, (keep * volume / (rho * c * c))[:, None, None] * _P2_UNIT_MASS)
        tets = quad.tets
    outer = np.flatnonzero(~inside)
    if not outer.size:
        return k.astype(complex), m.astype(complex)
    bary, weights = _GM5 if rule is None else rule
    grad, volume = _tet_gradients(linear)
    grad, volume, corners = grad[outer], volume[outer], corners[outer]
    points = np.einsum("qa,tad->tqd", bary, corners)                           # (T', Q, 3)
    lam, factor = _pml_coefficients(_stretch(setup, points, omega))
    if quad is None:
        phi = np.broadcast_to(bary, (len(outer),) + bary.shape)                # (T', Q, 4)
        dphi = np.broadcast_to(grad[:, None], (len(outer), len(weights), 4, 3))
    else:
        phi = np.broadcast_to(_p2_basis(bary), (len(outer), len(weights), 10))
        dphi = _p2_basis_gradients(grad, bary)
    w = weights[None, :] * volume[:, None]                                     # (T', Q)
    k_loc = np.einsum("tq,tqd,tqid,tqjd->tij", w / rho[outer, None], lam, dphi, dphi)
    m_loc = np.einsum("tq,tq,tqi,tqj->tij", w / (rho[outer] * c[outer] ** 2)[:, None], factor, phi, phi)
    t = tets[outer]
    nloc, n = t.shape[1], k.shape[0]
    rows, cols = np.repeat(t, nloc, axis=1).ravel(), np.tile(t, (1, nloc)).ravel()
    k = k + sp.coo_matrix((k_loc.ravel(), (rows, cols)), shape=(n, n)).tocsr()
    m = m + sp.coo_matrix((m_loc.ravel(), (rows, cols)), shape=(n, n)).tocsr()
    return k.tocsr(), m.tocsr()


# the 7-point Radon rule on a triangle, exact to degree 5: barycentric points and weights summing to 1
_R15 = np.sqrt(15.0)
_TRI5_POINTS = np.array([[1 / 3, 1 / 3, 1 / 3]]
                        + [np.roll([(6 - _R15) / 21, (6 - _R15) / 21, (9 + 2 * _R15) / 21], i) for i in range(3)]
                        + [np.roll([(6 + _R15) / 21, (6 + _R15) / 21, (9 - 2 * _R15) / 21], i) for i in range(3)])
_TRI5_WEIGHTS = np.array([9 / 40] + [(155 - _R15) / 1200] * 3 + [(155 + _R15) / 1200] * 3)


def _outside(points, setup):
    """(..., 3) bool: beyond the inner box along each axis."""
    lower, upper, _, _, tol = setup
    return (points < lower - tol) | (points > upper + tol)


def _faces_outside(linear, faces, setup):
    return bool(np.any(_outside(linear.nodes[faces[:, :3]].mean(axis=1), setup)))


def _velocity_faces_in_layer(linear, faces, setup):
    """Split velocity faces into (away from the layer, touching it). A face may cross only layers tangential
    to it: its normal must lie along an axis and the face must not be beyond the inner box along that axis."""
    p = linear.nodes[faces[:, :3]]
    touching = np.any(_outside(p, setup), axis=(1, 2))
    normal = np.cross(p[touching, 1] - p[touching, 0], p[touching, 2] - p[touching, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    axis = np.argmax(np.abs(normal), axis=1)
    rows = np.arange(len(axis))
    aligned = np.abs(normal[rows, axis]) >= 1.0 - 1e-12
    across = _outside(p[touching].mean(axis=1), setup)[rows, axis]
    if not np.all(aligned & ~across):
        return None
    return faces[~touching], faces[touching]


def _face_stretch(s):
    """The load weight of a face crossing tangential layers: s_t1 s_t2 = s_x s_y s_z, the normal axis's
    stretching being 1 on such a face."""
    return s[..., 0] * s[..., 1] * s[..., 2]


def _layer_face_load(linear, quad, n, faces, value, setup, omega):
    """(N,) int value s_t1 s_t2 phi_i dS over faces touching the layer, with the degree-5 Radon rule."""
    p = linear.nodes[faces[:, :3]]                                             # (F, 3, 3)
    area = _face_areas(linear.nodes, faces)
    points = np.einsum("qa,fad->fqd", _TRI5_POINTS, p)
    weight = _face_stretch(_stretch(setup, points, omega)) * _TRI5_WEIGHTS * area[:, None]   # (F, Q)
    lam = _TRI5_POINTS
    if quad is None:
        phi = lam
    else:
        phi = np.concatenate([lam * (2 * lam - 1)] + [4 * lam[:, [i]] * lam[:, [j]] for i, j in ((0, 1), (1, 2), (2, 0))],
                             axis=1)
    load = np.zeros(n, dtype=complex)
    np.add.at(load, faces, value * np.einsum("fq,qi->fi", weight, phi))
    return load


def _positive(value, name):
    refuse_text(name, value)
    refuse_live(value, name)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError(f"{name} must be a real number")
    x = float(value)
    if not (np.isfinite(x) and x > 0.0):
        raise ValueError(f"{name} must be a finite number > 0")
    return x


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


def _longest_edge(linear, cells):
    q = linear.nodes[linear.tets[cells]]
    return float(max(np.max(np.linalg.norm(q[:, i] - q[:, j], axis=1)) for i in range(4) for j in range(i)))


def _porous_matrices(linear, quad, rho, c, porous_regions, narrow_regions, frequency):
    """``(K, M, 1/rho, {name: (cells, rho, K)})`` with the porous regions' fluids, beside any narrow regions'."""
    fluids = _region_fluids(porous_regions, linear.regions, linear.region_names, lambda cells: _longest_edge(linear, cells),
                            frequency, lambda cells: (float(rho[cells[0]]), float(c[cells[0]])), 1 if quad is None else 2, 4, moving=True)
    both = sorted(set(fluids) & set(narrow_regions or {}))
    if both:
        raise ValueError(f"regions {both} are given in porous_regions and in narrow_regions")
    return (*_narrow_matrices(linear, quad, rho, c, narrow_regions or {}, frequency, fluids), fluids)


def _porous_dissipation(linear, quad, fluids, pressure, omega):
    """W, time averaged: 1/2 int [omega Im(1/K) |p|^2 - Im(1/rho) |grad p|^2 / omega] over the porous regions."""
    light, soft = np.zeros(len(linear.tets)), np.zeros(len(linear.tets))
    for cells, rho, bulk in fluids.values():
        light[cells], soft[cells] = (1 / rho).imag, (1 / bulk).imag
    k, m = _fluid_matrices(linear, quad, light, soft)
    parts = (pressure.real, pressure.imag)
    return float(sum(omega * (x @ (m @ x)) - (x @ (k @ x)) / omega for x in parts) / 2)


def _narrow_matrices(linear, quad, rho, c, narrow_regions, frequency, fluids=None):
    """``_matrices`` with the tetrahedra of each narrow region given 1/rho_eff and 1/K_eff (complex), and those of
    ``fluids`` {name: (cells, rho, K)} theirs; and 1/rho."""
    if not isinstance(narrow_regions, Mapping):
        raise ValueError("narrow_regions must map region names to NarrowDuct")
    names = linear.region_names
    if linear.regions is None or names is None:
        raise ValueError("narrow_regions needs a mesh with regions and region_names")
    inv_rho = (1.0 / rho).astype(complex)
    inv_bulk = (1.0 / (rho * c * c)).astype(complex)
    for name, duct in narrow_regions.items():
        if not isinstance(duct, NarrowDuct):
            raise ValueError(f"narrow_regions[{name!r}] must be a NarrowDuct")
        if name not in names:
            raise ValueError(f"narrow_regions: unknown region {name!r}; the mesh has {list(names)}")
        cells = np.flatnonzero(np.asarray(linear.regions) == names.index(name))
        if not len(cells):
            continue
        rho_r, c_r = float(rho[cells[0]]), float(c[cells[0]])
        rho_eff, k_eff = duct.effective_fluid(frequency=frequency, mass_density=rho_r, speed_of_sound=c_r)
        inv_rho[cells] = 1.0 / rho_eff
        inv_bulk[cells] = 1.0 / k_eff
    for cells, rho_eff, k_eff in (fluids or {}).values():
        inv_rho[cells], inv_bulk[cells] = 1.0 / rho_eff, 1.0 / k_eff
    return (*_fluid_matrices(linear, quad, inv_rho, inv_bulk), inv_rho)


def _fluid_matrices(linear, quad, inv_rho, inv_bulk):
    """The stiffness and mass matrices of per-tetrahedron 1/rho and 1/K."""
    if quad is None:
        return _assemble_stiffness_3d(linear, inv_rho).tocsr(), _assemble_mass_3d(linear, inv_bulk).tocsr()
    _, volume = _tet_gradients(linear)
    k = _assemble_p2(quad, _p2_unit_stiffness(linear) * inv_rho[:, None, None])
    m = _assemble_p2(quad, (volume * inv_bulk)[:, None, None] * _P2_UNIT_MASS)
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


def _p2_prolongation(linear, quad, free):
    """R (free P2 nodes x free vertices): vertex values interpolated to the P2 nodes (vertices identity, edge
    midpoints the mean of their two vertices), the P2 nodes being the vertices then the midpoints of quad.edges."""
    nv, n2 = linear.num_nodes, quad.num_nodes
    edges = np.asarray(quad.edges)
    rows = np.concatenate([np.arange(nv), nv + np.arange(len(edges)), nv + np.arange(len(edges))])
    cols = np.concatenate([np.arange(nv), edges[:, 0], edges[:, 1]])
    vals = np.concatenate([np.ones(nv), np.full(len(edges), 0.5), np.full(len(edges), 0.5)])
    R = sp.csr_matrix((vals, (rows, cols)), shape=(n2, nv))
    vertices = free[free < nv]
    return R[free][:, vertices].tocsr()


#: the most unknowns (pressures, and three displacements per node of the frame) of a solve with a MovingFrame, factored directly: measured
#: 6.6 GB and 214 s on one core for 91,390 on an unstructured mesh, 7.2 GB and 159 s for 133,122 on a regular one
MAX_MOVING_FRAME_UNKNOWNS = 100_000

#: Without a perfectly matched layer, a mesh with fewer couplings than this in a section (``core.dissection.
#: cross_section``) keeps SciPy's default ordering: making the nested-dissection order takes longer than it saves. Set
#: on 32 P1 and P2 meshes and judged on 28 others, flat, long and graded cells among them: none above lost more than
#: 0.1 s, and none below would have gained 0.2 s.
DISSECTION_COUPLINGS = 6200


#: The same limit for the real step matrix of the transient solve.
TRANSIENT_COUPLINGS = 11000


def _dissects(matrix, points):
    return cross_section(matrix, points)[1] >= DISSECTION_COUPLINGS


def _direct_factor(matrix, points, layered):
    """SuperLU's factor of the free block, refused as singular (a resonance) by a zero or rounding-sized pivot.

    points: the free nodes' positions, or None (a mesh cut along thin layers, whose jumps are unknowns too) for SciPy's
    default ordering; layered: whether the solve has a perfectly matched layer. The complex-symmetric matrix is factored
    in a nested-dissection order with diagonal pivots preferred (``core.dissection``); without a layer on a small or
    slender mesh (``DISSECTION_COUPLINGS``), and when that factor fails its checks, in SciPy's default ordering with
    partial pivoting."""
    singular = "singular acoustic system: the frequency is a resonance of the cavity"
    if points is not None and (layered or _dissects(matrix, points)):
        lu = dissected_factor(splu, matrix, points, refine=True, accepted=_clearly_regular)
        if lu is not None:
            return lu
    try:
        lu = splu(matrix)
    except RuntimeError as exc:
        raise ValueError(singular) from exc
    # a pivot at rounding level of the largest marks a singular system: the frequency is a resonance
    if not _pivots_accepted(matrix, lu):
        raise ValueError(singular)
    return lu


#: share of a tag's area on linear elements without a jump above which a solve warns
LARGEST_OPEN_SHARE = 0.05


def _interior_layers(linear, quad, given, sheets, omega, rho, c, taken, narrow_regions, setup):
    """``(the mesh cut along the layers and ``sheets``, {tag: Z})`` of ``interior_impedances``, checked; Z without what an absorber beside
    a plate adds."""
    name = "interior_impedances"
    for tag in dict.fromkeys((*given, *sheets)):
        if tag in taken:
            raise ValueError(f"tag {tag!r} is given more than one condition: in {name if tag in given else 'surface_mass_density'} and in "
                             f"{taken[tag]}")
    cut = _cut(linear, quad, list(dict.fromkeys((*given, *sheets))), " and ".join(
        what for what, tags in ((name, given), ("surface_mass_density", sheets)) if tags))
    narrow = np.zeros(len(linear.tets), dtype=bool)
    if isinstance(narrow_regions, Mapping) and linear.region_names is not None:
        narrow = np.isin(linear.regions, [i for i, n in enumerate(linear.region_names) if n in narrow_regions])
    impedance = {}
    for tag, value in given.items():
        where, beside = f"{name}[{tag!r}]", cut.beside[tag]
        if setup is not None and np.any(_outside(cut.linear.nodes[cut.faces[tag][0][:, :3]], setup)):
            raise ValueError(f"{where}: an interior impedance inside the PML layer is not modelled")
        density, speed = float(rho[beside[0, 0]]), float(c[beside[0, 0]])
        if isinstance(value, PerforatedPlate):
            if np.any(narrow[beside]):
                raise ValueError(f"{where}: the plate lies on a narrow region, and the end of a hole inside a narrow duct is not "
                                 "modelled: give the impedance as a number")
            if np.any(rho[beside] != density) or np.any(c[beside] != speed):
                raise ValueError(f"{where}: mass_density or speed_of_sound is not the same all around the plate, and its holes hold one "
                                 "gas: give the impedance as a number")
        impedance[tag] = _layer_impedance(where, value, omega, density, speed, 3)
        if cut.open_share[tag] > LARGEST_OPEN_SHARE:
            warnings.warn(f"{where}: {cut.open_share[tag]:.0%} of its area lies in triangles with every node on the rim, where linear "
                          "elements have no jump, so the layer is open there: use a finer mesh or a QuadraticMesh3D",
                          PerforatedPlateWarning, stacklevel=3)
        if tag in cut.one_sided:
            warnings.warn(f"{where}: the faces make a surface with one side only, such as a Moebius strip: the solution holds, but side 1 "
                          "of interior_impedance_faces changes sides along it", PerforatedPlateWarning, stacklevel=3)
    return cut, impedance


def _touch_absorbers(given, impedance, cut, fluids, rho, omega):
    """Add to ``impedance`` what the absorbers that touch a PerforatedPlate do to it, by its ``porous_contact``."""
    density = rho.astype(complex)
    for cells, own, _bulk in fluids.values():
        density[cells] = own
    for tag, plate in given.items():
        if isinstance(plate, PerforatedPlate):
            beside = cut.beside[tag]
            impedance[tag] += _absorber_contact(f"interior_impedances[{tag!r}]", plate, omega, float(rho[beside[0, 0]]),
                                                density[beside] - rho[beside])


def _solve_direct(matrix, rhs, points=None, layered=False):
    """(the solution of the sparse system, its factor), or the refusal of a resonance."""
    lu = _direct_factor(matrix, points, layered)
    sol = lu.solve(rhs)
    if not np.all(np.isfinite(sol)):
        raise ValueError("singular acoustic system: the frequency is a resonance of the cavity")
    return sol, lu


def _with_layers(system, fixed, cut, impedance, omega):
    """(the jumps, the matrix of their unknowns with the layers, {tag: (jump, mass)}) of the cut mesh."""
    jumps = _Jumps(cut, fixed)
    matrix = jumps.T.T @ sp.csr_matrix(system) @ jumps.T
    layers = {}
    for tag, z in impedance.items():
        layers[tag] = jump, mass = jumps.jump(tag)
        matrix = matrix - 1j * omega / z * (jump.T @ mass @ jump)
    return jumps, sp.csr_matrix(matrix), layers


def _lost_in_layers(y, layers, impedance):
    """{tag: W}"""
    lost = {}
    for tag, (jump, mass) in layers.items():
        step = jump @ y                                              # p1 - p2 itself, not a difference of two pressures
        lost[tag] = float(0.5 * (1 / impedance[tag]).real * sum(x @ (mass @ x) for x in (step.real, step.imag)))
    return lost


def _products(jumps, layers, impedance, omega, elastic, rest):
    """(elastic, rest) of ``_corrected`` for the unknowns of a cut mesh."""
    def elastic_y(y):
        return jumps.T.T @ elastic(jumps.T @ y)

    def rest_y(y):
        out = jumps.T.T @ (rest @ (jumps.T @ y))
        for tag, (jump, mass) in layers.items():
            out = out + 1j * omega / impedance[tag] * (jump.T @ (mass @ (jump @ y)))
        return out
    return elastic_y, rest_y


def _solve_with_jumps(system, load, pressure, fixed, cut, impedance, omega, elastic, rest, resolved):
    """(p, {tag: W}) of the cut mesh: ``system`` and ``load`` without the layers, ``pressure`` the values at ``fixed`` nodes. elastic, rest:
    see ``_corrected``; resolved(left) refuses a solution that rounding can still move too far."""
    jumps, matrix, layers = _with_layers(system, fixed, cut, impedance, omega)
    held, free = jumps.unknowns(pressure), np.flatnonzero(~fixed)
    scale, load = jumps.scale(matrix, ~fixed), jumps.T.T @ load
    rhs = scale * (load - matrix @ held)
    matrix = sp.diags(scale) @ matrix @ sp.diags(scale)
    sol, lu = _solve_direct(matrix.tocsr()[free][:, free].tocsc(), rhs[free])
    y = held.copy()
    y[free] = scale[free] * sol

    elastic_y, rest_y = _products(jumps, layers, impedance, omega, elastic, rest)
    y[free], left = _corrected(y[free], lambda r: scale[free] * lu.solve(scale[free] * r), held, free, (elastic_y,), rest_y, load,
                               ((lambda y: jumps.T @ y, elastic.cancellation),))
    resolved(left)
    return jumps.T @ y, _lost_in_layers(y, layers, impedance)


def _sheets(value, porous_regions, linear, quad, others):
    """{tag: kg/m^2} of ``surface_mass_density``, and the names of the regions whose frame moves, checked before anything is assembled."""
    regions = porous_regions if isinstance(porous_regions, Mapping) else {}
    moving = {name for name, material in regions.items() if isinstance(material, MovingFrame)}
    refuse_tagged_text("surface_mass_density", value)
    if value is not None and not isinstance(value, Mapping):
        raise ValueError("surface_mass_density must map tags of faces inside the mesh to kg/m^2")
    sheets = {tag: _positive(mass, f"surface_mass_density[{tag!r}]") for tag, mass in (value or {}).items()}
    for name, tags in (("surface_mass_density", sheets), *others.items()):
        if isinstance(tags, str) or not isinstance(tags, Iterable):
            raise TypeError(f"{name} must be a sequence of exterior face tags, such as ('z1',); got {tags!r}")
        if tags and not moving:
            raise ValueError(f"{name} belongs to a MovingFrame in porous_regions, and there is none")
    if moving and quad is None:
        raise ValueError("a MovingFrame needs ten-node tetrahedra, galerkin.QuadraticMesh3D(mesh): linear ones are far too stiff for the "
                         "bending and shear of a frame")
    if moving and linear.regions is not None and linear.region_names is not None:
        cells = np.isin(linear.regions, [i for i, name in enumerate(linear.region_names) if name in moving])
        count = quad.num_nodes + 3 * len(np.unique(quad.tets[cells]))
        if count > MAX_MOVING_FRAME_UNKNOWNS:
            raise ValueError(f"the system has {count:,} unknowns, one pressure per node and three displacements per node of the moving frame, "
                             f"above the limit of {MAX_MOVING_FRAME_UNKNOWNS:,} for a moving frame in 3D. It would take {moving_frame_cost(count)}: "
                             f"{_moving_frame3d.HELPS}, or solve_boundary_layer_acoustics where a planar or round model will do")
    return sheets, moving


def _filled(fluids, moving, count):
    """(T,) 0 in the gas, 1 in an absorber, 2 in one whose frame moves."""
    out = np.zeros(count, dtype=int)
    for name, (cells, *_fluid) in fluids.items():
        out[cells] = 2 if name in moving else 1
    return out


def _contacts(contact, given, sheets, moving, cut, filled):
    """``frame_contact`` checked, and a sheet or a cloth that does not lie between a moving frame and the gas refused."""
    beside = {} if cut is None else {tag: np.sort(filled[own], axis=0) for tag, own in cut.beside.items()}

    def on_frame(tag):
        sides = np.sum(beside[tag] == 2, axis=0)
        return int(sides[0]) if np.all(sides == sides[0]) else -1

    contact = _frame_contacts(contact, given, sheets, on_frame, bool(moving))
    for tag in {*sheets, *(t for t, how in contact.items() if how == "carried")}:
        if np.any(beside[tag] != [[0], [2]]):
            raise ValueError(f"surface_mass_density: {tag!r} must lie between a region with a MovingFrame and the gas" if tag in sheets else
                             f"frame_contact: the cloth {tag!r} must lie between a region with a MovingFrame and the gas")
    return contact


def _frames(mesh, linear, quad, cut, porous_regions, fluids, moving, sheets, contact, frequency, rho, velocity, free, bonded, sliding):
    """The ``_moving_frame3d.Frames`` of a solve, checked. ``mesh`` is the linear mesh before the cut, ``linear`` and ``quad`` the one after."""
    omega, materials = 2 * np.pi * frequency, []
    filled = _filled(fluids, moving, len(quad.tets))
    for name, (cells, *_fluid) in fluids.items():
        if name in moving:
            materials += _moving_frames(porous_regions, {name: fluids[name]}, frequency, float(rho[cells[0]]),
                                        lambda own: _longest_edge(linear, own), 4)
    skins, glued = [], []
    for tag in dict.fromkeys((*contact, *sheets)):
        (one, two), first = cut.faces[tag], filled[cut.beside[tag][0]] == 2
        for on, frame, gas in ((first, one, two), (~first, two[:, _TURNED], one[:, _TURNED])):
            if tag in sheets or contact[tag] == "carried":                        # a cloth: the sheet with its flow resistance across it
                skins.append((frame[on], gas[on], sheets.get(tag, 0.0)))
            elif contact[tag] == "bonded" and on.any():
                glued.append((frame[on], np.zeros((int(on.sum()), 3)), 0.0, False))
    walls = _moving_frame3d.mounting(mesh, quad.tets, np.flatnonzero(filled == 2), bonded, sliding,
                                     {tag: 1j * complex(v) / omega for tag, (_faces, v) in velocity.items()}, free)
    return _moving_frame3d.Frames(linear, quad.tets, quad.num_nodes, omega, materials, skins, walls + glued)


#: a six-node face wound the other way
_TURNED = [0, 2, 1, 5, 4, 3]


def _solve_with_frames(system, rhs, pressure, fixed, cut, impedance, omega, frames, points, elastic, rest, resolved):
    """(p, u, {tag: W}): the pressure, the frames' displacement and the power lost in the layers. ``points`` are the nodes before the cut;
    elastic, rest, resolved: see ``_solve_with_jumps``."""
    def corrected_by(elastic_y, rest_y, spread):
        size = len(pressure)

        def run(values, solve, held, free, elastic_u, others, load, moves):
            nothing, still = np.zeros(len(held) - size, dtype=complex), np.zeros(size, dtype=complex)

            def beside(x):
                out = -others(x)
                out[:size] += rest_y(x[:size])
                return out
            values, left = _corrected(values, solve, held, free,
                                      (lambda x: np.concatenate([elastic_y(x[:size]), nothing]), lambda x: np.concatenate([still, elastic_u(x)])),
                                      beside, load, ((lambda x: spread(x[:size]), elastic.cancellation), (moves, frames.strains.cancellation)))
            resolved(left)
            return values
        return run
    if cut is None:
        y, u = frames.solve(system, rhs, pressure, fixed, np.ones(len(pressure)), None, np.arange(len(pressure)), points,
                            corrected_by(elastic, lambda p: rest @ p, lambda p: p))
        return y, u, {}
    jumps, matrix, layers = _with_layers(system, fixed, cut, impedance, omega)
    y, u = frames.solve(matrix, jumps.T.T @ rhs, jumps.unknowns(pressure), fixed, jumps.scale(matrix, ~fixed), jumps.T, cut.origin, points,
                        corrected_by(*_products(jumps, layers, impedance, omega, elastic, rest), lambda y: jumps.T @ y))
    return jumps.T @ y, u, _lost_in_layers(y, layers, impedance)
class _Gradients:
    """The products of the stiffness int (1/rho) grad.grad from the pressure gradients of the elements, themselves from the
    differences to an element's first node.

    The assembled matrix carries the rounding of sums that cancel, of its rows and, where flat elements lie askew to the axes,
    of the elements around an edge; in a long duct that moves the resonances."""

    def __init__(self, linear, quad, inverse_density):
        self.gradients, volume = _tet_gradients(linear)
        self.quadratic, self.tets = quad is not None, linear.tets if quad is None else quad.tets
        self.points = _STIFFNESS_POINTS if self.quadratic else [None]
        self.weights, self.count = volume * inverse_density / len(self.points), linear.num_nodes if quad is None else quad.num_nodes

    def _basis(self, point):
        return self.gradients if point is None else _p2_basis_gradients(self.gradients, point[None])[:, 0]

    def _parts(self, pressure):
        differences = pressure[self.tets]
        differences = differences - differences[:, :1]
        for point in self.points:
            basis = self._basis(point)
            yield basis, differences, np.einsum("tai,ta->ti", basis, differences)

    def __call__(self, pressure):
        out = np.zeros(self.count, dtype=complex)
        for basis, _, slope in self._parts(pressure):
            local = np.einsum("tai,ti->ta", basis, slope * self.weights[:, None]).ravel()
            out += np.bincount(self.tets.ravel(), local.real, self.count) + 1j * np.bincount(self.tets.ravel(), local.imag, self.count)
        return out

    def cancellation(self, pressure):
        """How many times the rounding of the terms of the gradients exceeds that of the energy they add up to."""
        rounded = energy = 0.0
        for basis, differences, slope in self._parts(pressure):
            size, weight = np.abs(slope), np.abs(self.weights)
            rounded += 2 * np.sum(weight[:, None] * size * np.einsum("tai,ta->ti", np.abs(basis), np.abs(differences)))
            energy += np.sum(weight[:, None] * size ** 2)
        return rounded / energy if energy > 0 else 1.0


class _Differences:
    """The same products from the matrix, whose rows sum to zero: (K p)_i = sum_j K_ij (p_j - p_i). For the tensors of a
    perfectly matched layer."""

    def __init__(self, stiffness):
        matrix = stiffness.tocoo()
        beside = matrix.row != matrix.col
        self.rows, self.columns, self.values = matrix.row[beside], matrix.col[beside], matrix.data[beside]

    def __call__(self, pressure):
        part = self.values * (pressure[self.columns] - pressure[self.rows])
        n = len(pressure)
        return np.bincount(self.rows, part.real, n) + 1j * np.bincount(self.rows, part.imag, n)

    def cancellation(self, pressure):
        """How many times the sum of the sizes of the terms of p^H K p exceeds the sum."""
        terms = self.values * np.abs(pressure[self.columns] - pressure[self.rows]) ** 2
        total = np.abs(terms.sum())
        return np.abs(terms).sum() / total if total > 0 else 1.0


def _corrected_pressure(solved, lu, held, free, elastic, rest, load):
    """``_corrected`` for the pressures themselves. elastic: ``_Gradients`` or ``_Differences``; rest: a matrix."""
    return _corrected(solved, lu.solve, held, free, (elastic,), lambda p: rest @ p, load, ((lambda p: p, elastic.cancellation),))


def _corrected(solved, solve, held, free, elastic, rest, load, fields):
    """``corrected`` for the ``free`` unknowns of sum elastic(y) - rest(y) = load with the values ``held`` elsewhere. solve: by the factor
    of the free ones; elastic: the products of each stiffness. fields: for each stiffness (the field of y it acts on, the pressure or
    the frame's displacement, and the ``cancellation`` of its products); sizes are judged field by field."""
    zero = np.zeros(len(held), dtype=complex)

    def field(values, start):
        out = start.copy()
        out[free] = values
        return out

    def forces(y):
        return (sum(part(y) for part in elastic) - rest(y))[free]

    def sizes(step, values):
        if not np.max(np.abs(step), initial=0.0):
            return 0.0
        change, whole = field(step, zero), field(values, held)
        largest = [(np.max(np.abs(of(change))), np.max(np.abs(of(whole)))) for of, _ in fields]
        return max(a / b if b else (np.inf if a else 0.0) for a, b in largest)

    def moved(values):
        y = field(values, held)
        return np.finfo(float).eps * sum(cancellation(of(y)) * sizes(solve(part(y)[free]), values)
                                         for part, (of, cancellation) in zip(elastic, fields))

    return corrected(solved, solve, lambda v: forces(field(v, held)) - load[free], lambda v: forces(field(v, zero)), sizes, moved)


def solve_acoustic_pressure_3d(mesh, *, frequency, mass_density, speed_of_sound, prescribed_acoustic_pressure=None,
                               outward_normal_velocity=None, specific_acoustic_impedance=None, pml=None,
                               solver="direct", relative_tolerance=1e-10, narrow_regions=None,
                               porous_regions=None, interior_impedances=None, bonded_walls=(), sliding_walls=(),
                               surface_mass_density=None, frame_contact=None):
    """Complex pressure amplitude of a driven acoustic field (exp(-i omega t)).

    frequency (Hz, > 0); mass_density (kg/m^3) and speed_of_sound (m/s): positive real scalars or
    {region name: value}; prescribed_acoustic_pressure (Pa), outward_normal_velocity (m/s) and
    specific_acoustic_impedance (Pa s/m, nonzero): {exterior face tag: complex value}. A tag appears in
    at most one of the three. Untagged faces are rigid. pml: an optional ``PMLBox``; no tagged face may
    lie in its layer, except a velocity face crossing layers tangential to it, whose load is weighted by the
    tangential stretchings s_t1 s_t2. solver: "direct" (sparse LU, the default) or "gmres" (right-preconditioned
    GMRES with one PyAMG V-cycle on K - (1 + i) omega^2 M - i omega B_Z; needs the optional PyAMG extra, otherwise
    galerkin's AMGUnavailableError); relative_tolerance (0 < value < 1, "gmres" only): the result is accepted when
    ||b - A x|| <= relative_tolerance ||b||, refused otherwise, without a field. Returns an
    AcousticPressure3DResult.
    narrow_regions: {region name: NarrowDuct}, regions of narrow tubes or slits, whose fluid is the duct's
    equivalent fluid (complex rho_eff, K_eff at this frequency, from the region's mass_density and
    speed_of_sound); refused with pml and with solver="gmres". None (the default) leaves the solve unchanged.
    porous_regions: {region name: material of galerkin.porous_acoustics}, regions of sound absorbers in air of the region's
    mass_density and speed_of_sound; refused as narrow_regions is. The result then has porous_dissipation (W).
    interior_impedances: {tag: a PerforatedPlate, or a complex Z = (p1 - p2) / v_n in Pa s/m, v_n from side 1 to side 2,
    Re Z >= 0}, thin layers on faces inside the mesh across which the pressure jumps; a tag is a name of mesh.interior_faces
    or of mesh.interface_names. The nodes on them are doubled in the result. A PerforatedPlate beside one of
    ``porous_regions`` needs its ``porous_contact``. Needs solver="direct"; with pml, layers inside the inner box only.

    A MovingFrame in ``porous_regions`` needs a QuadraticMesh3D, and every exterior face it touches, tagged or not, in ``bonded_walls`` (the
    frame is glued to the wall and follows its outward_normal_velocity) or ``sliding_walls`` (it follows along the normal only; a symmetry
    plane slides), beside whatever condition the wall has for the gas; a face with a pressure or an impedance leaves the frame free. A
    sliding wall is flat and may face any way. surface_mass_density {tag of faces inside the mesh: kg/m^2} glues an airtight limp sheet
    to its face towards the gas. A layer of interior_impedances on a moving frame needs frame_contact {tag: "bonded", "gap" or "carried"}, as in
    ``solve_boundary_layer_acoustics``. At most 100,000 unknowns, one pressure per node and three displacements per node of the frame:
    about 7.5 GB of memory and four minutes per frequency on one core, less on a regular mesh.
    """
    if not isinstance(solver, str) or solver not in ("direct", "gmres"):
        raise ValueError(f"solver must be 'direct' or 'gmres', not {solver!r}")
    refuse_text("relative_tolerance", relative_tolerance)
    tolerance = float(relative_tolerance)
    if not 0 < tolerance < 1:
        raise ValueError("relative_tolerance must lie strictly between 0 and 1")
    linear, quad, order = _space(mesh)
    f = _positive(frequency, "frequency")
    omega = 2.0 * np.pi * f
    rho, c = _material(linear, mass_density, speed_of_sound)
    sheets, moving = _sheets(surface_mass_density, porous_regions, linear, quad,
                             {"bonded_walls": bonded_walls, "sliding_walls": sliding_walls})
    cut, given_mesh, given_space = None, linear, quad
    if interior_impedances is not None:
        refuse_tagged_text("interior_impedances", interior_impedances)
        if not isinstance(interior_impedances, Mapping):
            raise ValueError("interior_impedances must map tags of faces inside the mesh to a PerforatedPlate or a number")
    if interior_impedances or sheets:
        if solver != "direct" and interior_impedances:
            raise ValueError('interior_impedances needs solver="direct"')
        taken = {tag: name for name, tags in (("prescribed_acoustic_pressure", prescribed_acoustic_pressure),
                                              ("outward_normal_velocity", outward_normal_velocity),
                                              ("specific_acoustic_impedance", specific_acoustic_impedance)) for tag in tags or ()}
        cut, layers = _interior_layers(linear, quad, interior_impedances or {}, sheets, omega, rho, c, taken, narrow_regions,
                                       None if pml is None else _pml_setup(pml, linear))
        linear, quad = cut.linear, cut.space
    space_nodes = quad.num_nodes if quad is not None else linear.num_nodes
    fluids = None
    if porous_regions is not None:
        refuse_tagged_text("porous_regions", porous_regions)
        if pml is not None:
            raise ValueError("porous_regions cannot be combined with pml")
        if solver != "direct":
            raise ValueError('porous_regions needs solver="direct" (the gmres preconditioner assumes a real stiffness)')
        if narrow_regions is not None:
            refuse_tagged_text("narrow_regions", narrow_regions)
        k_mat, m_mat, inverse_density, fluids = _porous_matrices(linear, quad, rho, c, porous_regions, narrow_regions, f)
    elif narrow_regions is not None:
        refuse_tagged_text("narrow_regions", narrow_regions)
        if pml is not None:
            raise ValueError("narrow_regions cannot be combined with pml")
        if solver != "direct":
            raise ValueError('narrow_regions needs solver="direct" (the gmres preconditioner assumes a real stiffness)')
        k_mat, m_mat, inverse_density = _narrow_matrices(linear, quad, rho, c, narrow_regions, f)
    elif pml is None:
        k_mat, m_mat = _matrices(linear, quad, rho, c)
        inverse_density = 1.0 / rho
    else:
        setup = _pml_setup(pml, linear)
        k_mat, m_mat = _pml_matrices(linear, quad, rho, c, setup, omega)
    contact = _contacts(frame_contact, interior_impedances or {}, sheets, moving, cut, _filled(fluids or {}, moving, len((quad or linear).tets)))
    if cut is not None:
        _touch_absorbers(interior_impedances or {}, layers, cut, fluids or {}, rho, omega)
        for tag, value in (interior_impedances or {}).items():
            for name, (cells, *_fluid) in (fluids or {}).items():
                if name not in moving and not isinstance(value, PerforatedPlate) and complex(value).imag < -SHEET_RATIO * complex(value).real and np.isin(
                        cut.beside[tag], cells).any():
                    warnings.warn(f"interior_impedances[{tag!r}]: {_sheet_text(name)}", PorousMaterialWarning, stacklevel=2)
    seen = set()
    pressure = _tag_faces(linear, quad, prescribed_acoustic_pressure or {}, "prescribed_acoustic_pressure")
    velocity = _tag_faces(linear, quad, outward_normal_velocity or {}, "outward_normal_velocity")
    impedance = _tag_faces(linear, quad, specific_acoustic_impedance or {}, "specific_acoustic_impedance")
    for group in (pressure, velocity, impedance):
        clash = seen & set(group)
        if clash:
            raise ValueError(f"face tags {sorted(clash)} are given more than one boundary condition")
        seen |= set(group)
        if pml is not None and group is not velocity:
            for tag, (faces, _) in group.items():
                if _faces_outside(linear, faces, setup):
                    raise ValueError(f"face tag {tag!r} has a boundary condition inside the PML layer")
    imp_groups = []
    for tag, (faces, value) in impedance.items():
        z = _complex_value(value, f"specific_acoustic_impedance[{tag!r}]")
        if z == 0:
            raise ValueError("specific_acoustic_impedance must be nonzero (use prescribed_acoustic_pressure = 0)")
        imp_groups.append((faces, 1.0 / z))
    vel_groups, layer_load = [], np.zeros(space_nodes, dtype=complex)
    for tag, (faces, value) in velocity.items():
        v = _complex_value(value, f"outward_normal_velocity[{tag!r}]")
        if pml is not None:
            split = _velocity_faces_in_layer(linear, faces, setup)
            if split is None:
                raise ValueError(f"face tag {tag!r}: a velocity face may cross only PML layers tangential to it")
            faces, in_layer = split
            if len(in_layer):
                layer_load += _layer_face_load(linear, quad, space_nodes, in_layer, v, setup, omega)
        vel_groups.append((faces, v))
        for name, (cells, *_fluid) in (fluids or {}).items():
            if v != 0 and name not in moving and _lies_on(faces[:, :3], linear.tets[cells]):
                warnings.warn(f"outward_normal_velocity[{tag!r}]: {_moving_wall_text(name)}", PorousMaterialWarning, stacklevel=2)
    b_imp, _ = _boundary(linear, quad, space_nodes, imp_groups)
    _, load = _boundary(linear, quad, space_nodes, vel_groups)
    if pml is not None:
        load = load + layer_load
    system = (k_mat - omega ** 2 * m_mat - 1j * omega * b_imp).astype(complex).tocsr()
    rhs = 1j * omega * load
    p = np.zeros(space_nodes, dtype=complex)
    fixed = np.zeros(space_nodes, dtype=bool)
    for tag, (faces, value) in pressure.items():
        nodes = np.unique(faces)
        p[nodes] = _complex_value(value, f"prescribed_acoustic_pressure[{tag!r}]")
        fixed[nodes] = True
    elastic, rest = _Differences(k_mat) if pml is not None else _Gradients(linear, quad, inverse_density), omega ** 2 * m_mat + 1j * omega * b_imp

    def resolved(left):
        if left <= UNRESOLVED:
            return
        lengths = float(np.min(c)) / f / np.linalg.norm(np.ptp(given_mesh.nodes, axis=0))
        why = (f"the wavelength is {lengths:.0f} times the length of this long, thin mesh with an absorbing layer" if pml is not None and lengths > 10
               else f"the frequency {f:g} Hz is too close to a resonance of the cavity")
        raise ValueError(f"singular acoustic system to double precision: {why}; rounding can still move "
                         f"{'the pressure or the displacement of the frame' if moving else 'the pressure'} by {left:.1e} of "
                         f"itself, more than {UNRESOLVED:g}")

    if moving & set(fluids or {}):
        frames = _frames(given_mesh, linear, quad, cut, porous_regions, fluids, moving, sheets, contact, f, rho, velocity, [*pressure, *impedance],
                         tuple(bonded_walls), tuple(sliding_walls))
        p, u, lost = _solve_with_frames(system, rhs, p, fixed, cut, layers if cut is not None else {}, omega, frames, given_space.nodes, elastic, rest,
                                        resolved)
        frame, pores = frames.powers(p, u, omega)
        more = {} if cut is None else dict(interior_impedance_dissipation=lost, interior_transfer_impedance=layers,
                                           interior_impedance_faces=cut.faces, cells=cut.cells, node_origin=cut.origin)
        shift = frames.displacement(u)
        for array in (p, shift, *(() if cut is None else (cut.cells, cut.origin, *(side for sides in cut.faces.values() for side in sides)))):
            array.flags.writeable = False
        return AcousticPressure3DResult(acoustic_pressure=p, porous_dissipation=_porous_dissipation(linear, quad, fluids, p, omega) + frame + pores,
                                        frame_displacement=shift, frame_dissipation=frame, **more)
    if cut is not None:
        p, lost = _solve_with_jumps(system, rhs, p, fixed, cut, layers, omega, elastic, rest, resolved)
        for array in (p, cut.cells, cut.origin, *(side for sides in cut.faces.values() for side in sides)):
            array.flags.writeable = False
        return AcousticPressure3DResult(
            acoustic_pressure=p, porous_dissipation=0.0 if fluids is None else _porous_dissipation(linear, quad, fluids, p, omega),
            interior_impedance_dissipation=lost, interior_transfer_impedance=layers, interior_impedance_faces=cut.faces,
            cells=cut.cells, node_origin=cut.origin)
    free = np.flatnonzero(~fixed)
    rhs = rhs - system @ p
    if solver == "gmres":
        from . import _acoustics3d_iterative as iterative
        blocks = [mat.tocsr()[free][:, free] for mat in (system, k_mat, m_mat, b_imp)]
        sol = iterative.solve(*blocks[:3], blocks[3], omega, rhs[free], tolerance,
                              None if quad is None else _p2_prolongation(linear, quad, free))
        residual = iterative.LAST["residual"]
        if not np.all(np.isfinite(sol)) or residual > tolerance:
            raise ValueError(f"GMRES stopped after {iterative.LAST['iterations']} iterations at a relative residual "
                             f"of {residual:.3e}, above relative_tolerance ({tolerance:.1e}), on {len(free):,} free "
                             "nodes; no field is returned and the cause was not determined. Use solver=\"direct\", "
                             "which needs more memory: its measured peak was 1.7 GiB for a room with 45,325 nodes")
        p[free] = sol
        p.flags.writeable = False
        return AcousticPressure3DResult(acoustic_pressure=p)
    nodes = linear.nodes if quad is None else quad.nodes
    sol, lu = _solve_direct(system[free][:, free].tocsc(), rhs[free], nodes[free], pml is not None)
    sol, left = _corrected_pressure(sol, lu, p, free, elastic, rest, 1j * omega * load)
    resolved(left)
    p[free] = sol
    p.flags.writeable = False
    return AcousticPressure3DResult(acoustic_pressure=p, porous_dissipation=0.0 if fluids is None else
                                    _porous_dissipation(linear, quad, fluids, p, omega))


def _lowest_modes(k, m, count, shift, points):
    """The ``count`` lowest eigenpairs of K x = lambda M x, K semidefinite, searched about ``shift`` < 0 and counted: rooms
    that do not touch share every frequency when they are equal, and one start vector can miss a copy."""
    values, vectors = eigsh(k, k=count, M=m, sigma=shift, which="LM",
                            v0=np.random.default_rng(0).standard_normal(k.shape[0]), **arpack_rng("eigsh"))
    order = np.argsort(values)
    values, vectors = values[order], vectors[:, order]
    factor = []

    def inverse(x):
        if not factor:
            factor.append(splu(k - shift * m).solve)
        return factor[0](x)
    elimination = nested_dissection(k, points) if _dissects(k, points) else None
    return complete(values, vectors, mass=m, shift=shift, inverse=inverse,
                    count_below=lambda cut: negative_eigenvalues(k - cut * m, elimination))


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
    # a fixed start vector and a seeded restart generator (as cavity.py): without them ARPACK starts from
    # operating-system entropy and the result differs from run to run in the last bits
    shift = -1e-6 * scale
    try:
        values, vectors = _lowest_modes(kf, mf, int(mode_count), shift, mesh.nodes[free])
    except ArpackNoConvergence:
        # one start vector meets the copies of equal rooms one by one, and with many it stops: each room by itself
        rooms, label = connected_components(abs(kf) + abs(mf), directed=False)
        if rooms == 1:
            raise
        found = []
        for room in range(rooms):
            own = np.flatnonzero(label == room)
            k, m, count = kf[own][:, own].tocsc(), mf[own][:, own].tocsc(), min(int(mode_count), own.size)
            if own.size <= 96 or count >= own.size - 1:
                values, vectors = eigh(k.toarray(), m.toarray(), subset_by_index=(0, count - 1))
            else:
                values, vectors = _lowest_modes(k, m, count, shift, mesh.nodes[free[own]])
            found += [(value, room, own, vectors[:, i]) for i, value in enumerate(values)]
        found = sorted(found, key=lambda mode: mode[:2])[:int(mode_count)]
        values, vectors = np.array([mode[0] for mode in found]), np.zeros((free.size, int(mode_count)))
        for column, (_, _, own, vector) in enumerate(found):
            vectors[own, column] = vector
    shapes = np.zeros((n, int(mode_count)))
    shapes[free] = vectors
    freq = np.sqrt(np.maximum(values, 0.0)) / (2.0 * np.pi)
    freq.flags.writeable = False
    shapes.flags.writeable = False
    return AcousticModes3DResult(frequency=freq, acoustic_pressure=shapes)


def _uniform_time(time):
    refuse_text("time", time)
    refuse_live(time, "time")
    t = np.asarray(time, dtype=float)
    if t.ndim != 1 or len(t) < 2 or not np.all(np.isfinite(t)):
        raise ValueError("time must be a sequence of at least two finite times in s")
    steps = np.diff(t)
    dt = (t[-1] - t[0]) / (len(t) - 1)
    if not dt > 0 or np.max(np.abs(steps - dt)) > 1e-9 * dt:
        raise ValueError("time must be strictly increasing and uniformly spaced (to 1e-9 of the step)")
    return t, dt


def _velocity_history(value, times, name):
    """v_n at every time (T,), from a number or a callable of t returning a number."""
    if callable(value):
        out = np.empty(len(times))
        for i, t in enumerate(times):
            v = value(float(t))
            refuse_text(name, v)
            refuse_live(v, name)
            if isinstance(v, (bool, np.bool_)) or np.ndim(v) != 0 or np.iscomplexobj(v):
                raise TypeError(f"{name} must return a real number at each time")
            out[i] = float(v)
        if not np.all(np.isfinite(out)):
            raise ValueError(f"{name} must be finite")
        return out
    refuse_text(name, value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError(f"{name} must be a real number or a callable of time")
    if not np.isfinite(value):
        raise ValueError(f"{name} must be finite")
    return np.full(len(times), float(value))


PHASE_ERROR = 0.1           # the estimated part of the pressure in error from which the drift of the waves is reported
_AIM = 0.05                 # and the one that the step and the cells named by the warning leave
_JUDGED_NODES = 50
_JUDGED_TIMES = 50
_JUDGED_CELLS = 2000
_WINDOWS, _WINDOW_PERIODS = 10, 4     # parts of the record judged on their own where faces absorb, each of at least so many periods
_TAIL = 2e-3                # share of the energy, at the highest frequencies, that cannot reach PHASE_ERROR by itself


def _mesh_dispersion(linear, corners, order, rho, c, pressure, part=None):
    """b with which the cells make a wave of angular frequency w run ahead by the phase b w^(2 order + 1) per second.

    A Rayleigh quotient is too high by the energy of the error of the discrete wave, here the error of the nodal
    interpolant of the plane wave's first term that the cell does not hold: (d.x)^2/2 on linear and (d.x)^3/6 on
    quadratic tetrahedra. In 1D that is the known lead (k h)^2/24 or (k h)^4/1440 per radian. The directions d are those
    of the computed pressure: its gradients' principal axes with their shares, and every combination of signs, which is
    exact for one plane wave and for the modes of a box. Up to 2000 cells count by the gradient energy that passed them. part: a mask of the cells to judge.
    """
    grad, volume = _tet_gradients(linear)                                                         # (T, 4, 3), (T,)
    times = np.unique(np.linspace(0, len(pressure) - 1, _JUDGED_TIMES).astype(int))
    second, passed = np.zeros((3, 3)), np.zeros(len(volume))
    for p in pressure[times]:
        if part is not None:
            p = np.where(part[:, None], p[corners], 0.0)
        else:
            p = p[corners]
        g = np.einsum("ti,tid->td", p, grad)
        g_energy = volume/rho*np.sum(g*g, axis=1)
        passed += g_energy
        second += (g*(volume/rho)[:, None]).T @ g
    if not passed.sum() > 0:
        return 0.0
    share, axes = np.linalg.eigh(second/np.trace(second))
    share = np.sqrt(np.maximum(share, 0))
    cells = np.arange(len(volume)) if part is None else np.flatnonzero(part)
    cells = cells[np.unique(np.linspace(0, len(cells) - 1, _JUDGED_CELLS).astype(int))]
    x, grad, passed, c = linear.nodes[linear.tets[cells]], grad[cells], passed[cells], c[cells]
    if not passed.sum() > 0:
        return 0.0
    lead = np.zeros(len(cells))
    signs = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]
    for sign in signs:
        direction = axes @ (share*np.array(sign))
        s = (x - x.mean(axis=1, keepdims=True)) @ direction                                       # (T, 4)
        if order == 1:
            v = (s[:, :, None] - s[:, None])**2 @ grad
            lead += (np.sum(v.sum(axis=1)**2, axis=1) + np.sum(v**2, axis=(1, 2)))/80
            continue
        for point, weight in zip(*_GM5):
            slope = np.einsum("ti,i,tid->td", s**3/6, 4*point - 1, grad)
            for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
                middle = ((s[:, a] + s[:, b])/2)**3/6
                slope += 4*middle[:, None]*(point[a]*grad[:, b] + point[b]*grad[:, a])
            lead += weight*np.sum(((s @ point)[:, None]**2/2*direction - slope)**2, axis=1)
    return float(np.sum(passed*lead/len(signs)/2/c**(2*order))/passed.sum())


def _spectrum(pressure, dt):
    """Root mean square (Pa) of the pressure (T, N) over up to 50 nodes, the shares of its energy and their angular
    frequencies, corrected for the time step: a cosine transform in time, whose even extension has no jump."""
    steps = len(pressure) - 1
    p = pressure[:, np.unique(np.linspace(0, pressure.shape[1] - 1, _JUDGED_NODES).astype(int))]
    energy = np.sum(dct(p, type=1, axis=0)**2, axis=1)
    energy[[0, -1]] /= 2
    total = energy.sum()
    energy[np.cumsum(energy[::-1])[::-1] <= _TAIL*total] = 0        # the far tail a wave leaks when the record cuts it
    return (np.sqrt(np.mean(p**2)), energy/total if total > 0 else energy,
            2*np.tan(np.pi*np.minimum(np.arange(steps + 1)/steps, 0.98)/2)/dt)


def _phase_errors(states, dt, order):
    """Two functions: the largest part of the pressure that the time step, and that the cells put in error, each by a factor
    on the step or on the cell size.

    states: (pressure (T, N) of one connected part of the mesh in one part of the record, the time its waves have been under
    way, its _mesh_dispersion). The trapezoidal rule gives a wave of angular frequency w the frequency 2 atan(w dt/2)/dt, so
    it lags by (w - that) times this time, about w^3 dt^2/12 of it; the cells make it lead. The errors 2 sin(phase/2) are
    averaged in the mean square over the spectrum. Each counts by the root mean square of its pressure over the largest one of all states.
    """
    spectra = [(*_spectrum(pressure, dt), travelled, dispersion) for pressure, travelled, dispersion in states]
    largest = max(size for size, *_ in spectra)

    def part(phase):
        return max((size/largest*float(np.sqrt(np.sum(energy*(2*np.sin(np.minimum(phase(*wave), np.pi)/2))**2)))
                    for size, energy, *wave in spectra), default=0.0) if largest > 0 else 0.0
    return (lambda factor: part(lambda w, travelled, _: (w - 2*np.arctan(w*factor*dt/2)/(factor*dt))*travelled),
            lambda factor: part(lambda w, travelled, b: b*factor**(2*order)*w**(2*order + 1)*travelled))


def _wave_states(linear, corners, order, rho, c, pressure, dt, label, stored, lost):
    """The states that _phase_errors judges. Every connected part of the mesh by itself (label: that of each node); where faces
    absorb, each part of the record (up to ten, of at least four mean periods) by itself too, so that energy absorbed early does not hide waves that stay. A wave is
    under way since the start, or for the mean time in which the faces take the energy: stored over lost, (T, parts) J and W."""
    states, steps = [], len(pressure) - 1
    for k in range(stored.shape[1]):
        nodes = slice(None) if stored.shape[1] == 1 else np.flatnonzero(label == k)
        cells = None if stored.shape[1] == 1 else label[corners[:, 0]] == k
        dispersion = _mesh_dispersion(linear, corners, order, rho, c, pressure, cells)
        count = 1
        if np.any(lost[:, k]):
            _, energy, frequency = _spectrum(pressure[:, nodes], dt)
            count = int(np.clip(energy @ frequency*steps*dt/(2*np.pi*_WINDOW_PERIODS), 1, min(_WINDOWS, steps)))
        for window in np.array_split(np.arange(steps), count):
            taken = lost[window + 1, k].sum()
            elapsed = (window[-1] + 1)*dt
            states.append((pressure[window[0]:window[-1] + 2, nodes],
                           min(elapsed, stored[window + 1, k].sum()/taken) if taken > 0 else elapsed, dispersion))
    return states


def _report_drift(lag, lead, dt, order):
    """One AcousticDispersionWarning when the step's or the cells' part reaches PHASE_ERROR; they have opposite signs."""
    parts = (lag(1.0), lead(1.0))
    if max(parts) < PHASE_ERROR:
        return
    factors = []
    for error in (lag, lead):
        factor = 1.0
        while error(factor) > _AIM and factor > 1e-3:
            factor *= 0.9
        factors.append(factor)
    advice = [f"steps of {factors[0]*dt:.2g} s or less"] if factors[0] < 1 else []
    if factors[1] < 1:
        advice.append(f"cells {factors[1]:.2g} times as long along the waves" + (" or quadratic ones" if order == 1 else ""))
    larger = "time step" if parts[0] >= parts[1] else "mesh"
    warnings.warn(
        f"the waves drift from their true phase, more the longer the record; the {larger} dominates. At the end the time step "
        f"delays them by about {100*min(parts[0], 1):.0f} % of the pressure and the cells advance them by about "
        f"{100*min(parts[1], 1):.0f} %. The two partly cancel, so refining only one can make the result worse. "
        f"{' and '.join(advice).capitalize()} leave about {100*_AIM:.0f} % each", AcousticDispersionWarning, stacklevel=3)


def solve_acoustic_transient_3d(mesh, *, mass_density, speed_of_sound, time, initial_acoustic_pressure=None,
                                outward_normal_velocity=None, specific_acoustic_impedance=None):
    """Transient acoustic pressure of the wave equation (1/(rho c^2)) p_tt - div((1/rho) grad p) = 0, in SI.

    mesh, mass_density, speed_of_sound: as for solve_acoustic_pressure_3d. time (s): strictly increasing and
    uniformly spaced (to 1e-9 of the step), at least two values; the field is computed and returned at each.
    initial_acoustic_pressure (Pa): None (zero), a number or an (N,) array over the nodes of the mesh's space;
    the fluid starts at rest (dp/dt = 0). outward_normal_velocity: {exterior face tag: m/s as a number or a
    callable of t}, the boundary's outward normal velocity, (1/rho) dp/dn = -dv_n/dt.
    specific_acoustic_impedance: {exterior face tag: Z in Pa s/m, real and > 0}, the first-order absorbing
    condition (1/rho) dp/dn = -(1/Z) dp/dt (Z = rho c absorbs a normally incident plane wave). A tag appears in
    at most one of the two; untagged faces are rigid.

    The semi-discrete system M p'' + C p' + K p = -F'(t), F(t) = int v_n phi dS (the time-domain form of the
    frequency-domain system (K - omega^2 M - i omega C) P = i omega F), is integrated once in time,
    M p' + C p + K Phi = -F(t) + C p(0) + F(0) with Phi' = p, and stepped with the trapezoidal rule (Crank-Nicolson,
    Newmark's average acceleration): second order, unconditionally stable, one sparse LU factorization of
    M/dt + C/2 + dt K/4 reused at every step. Returns an AcousticTransient3DResult. Issues one
    AcousticDispersionWarning when the time step or the cells put 10 % of the pressure in error by the phase of the waves.
    """
    linear, quad, order = _space(mesh)
    times, dt = _uniform_time(time)
    rho, c = _material(linear, mass_density, speed_of_sound)
    n = quad.num_nodes if quad is not None else linear.num_nodes
    k_mat, m_mat = _matrices(linear, quad, rho, c)
    velocity = _tag_faces(linear, quad, outward_normal_velocity or {}, "outward_normal_velocity")
    impedance = _tag_faces(linear, quad, specific_acoustic_impedance or {}, "specific_acoustic_impedance")
    clash = set(velocity) & set(impedance)
    if clash:
        raise ValueError(f"face tags {sorted(clash)} are given more than one boundary condition")
    groups = []
    for tag, (faces, value) in impedance.items():
        z = _positive(value, f"specific_acoustic_impedance[{tag!r}]")
        groups.append((faces, 1.0 / z))
    c_mat = _boundary(linear, quad, n, groups)[0].real.tocsr() if groups else sp.csr_matrix((n, n))
    load = np.zeros((len(times), n))
    for tag, (faces, value) in velocity.items():
        unit = _boundary(linear, quad, n, [(faces, 1.0)])[1].real
        load -= np.outer(_velocity_history(value, times, f"outward_normal_velocity[{tag!r}]"), unit)
    p = np.zeros(n)
    if initial_acoustic_pressure is not None:
        refuse_text("initial_acoustic_pressure", initial_acoustic_pressure)
        refuse_live(initial_acoustic_pressure, "initial_acoustic_pressure")
        p0 = np.asarray(initial_acoustic_pressure, dtype=float)
        if p0.shape not in ((), (n,)) or not np.all(np.isfinite(p0)):
            raise ValueError(f"initial_acoustic_pressure must be a finite number or an ({n},) array")
        p = np.broadcast_to(p0, (n,)).astype(float)
    k_mat, m_mat = k_mat.tocsr(), m_mat.tocsr()
    step = (m_mat / dt + 0.5 * c_mat + 0.25 * dt * k_mat).tocsc()
    keep = (m_mat / dt - 0.5 * c_mat - 0.25 * dt * k_mat).tocsr()
    points = (linear if quad is None else quad).nodes
    try:
        lu = Elimination(points, TRANSIENT_COUPLINGS)(splu, step)
        if lu is None:
            lu = splu(step)
    except RuntimeError as exc:
        raise ValueError("singular transient acoustic system") from exc
    constant = c_mat @ p - load[0]
    phi = np.zeros(n)
    pressure = np.empty((len(times), n))
    energy = np.empty(len(times))
    pressure[0] = p
    parts, label = connected_components(m_mat, directed=False)
    stored, lost, start = np.zeros((len(times), parts)), np.zeros((len(times), parts)), p
    energy[0] = 0.5 * p @ (m_mat @ p)
    for i in range(1, len(times)):
        rhs = keep @ p - k_mat @ phi + 0.5 * (load[i] + load[i - 1]) + constant
        p_new = lu.solve(rhs)
        phi = phi + 0.5 * dt * (p + p_new)
        middle = 0.5 * (p + p_new)
        lost[i] = np.bincount(label, middle * (c_mat @ (middle - start)), parts)           # what the scheme damps
        p = p_new
        pressure[i] = p
        inertia, spring = m_mat @ p, k_mat @ phi
        energy[i] = 0.5 * p @ inertia + 0.5 * phi @ spring
        stored[i] = np.bincount(label, 0.5 * (p * inertia + phi * spring), parts)
    if not np.all(np.isfinite(pressure)):
        raise ValueError("the transient acoustic solve produced non-finite values")
    corners = linear.tets if quad is None else quad.tets[:, :4]
    states = _wave_states(linear, corners, order, rho, c, pressure, dt, label, stored, lost)
    _report_drift(*_phase_errors(states, dt, order), dt, order)
    for array in (times, pressure, energy):
        array.flags.writeable = False
    return AcousticTransient3DResult(time=times, acoustic_pressure=pressure, acoustic_energy=energy)
