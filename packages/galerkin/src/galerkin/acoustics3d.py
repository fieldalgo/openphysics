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
from scipy.sparse.linalg import ArpackError, eigsh
from .core.solve import splu
from scipy.spatial import cKDTree

from ._acoustics3d_common import P2_UNIT_MASS as _P2_UNIT_MASS, boundary_matrices as _boundary
from ._acoustics3d_common import complex_value as _complex_value, face_areas as _face_areas, space as _space
from ._duct_sections import AcousticEndWarning, note_ends
from ._interior_interfaces3d import Jumps as _Jumps, cut as _cut, interior_tag_faces as _interior_tag_faces
from . import _moving_frame3d
from ._moving_frame3d import cost as moving_frame_cost
from ._elimination import Elimination
from ._missing_modes import complete, negative_eigenvalues
from ._resonant_correction import UNRESOLVED, corrected
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from . import _thermoviscous
from ._pivot_check import clearly_regular as _clearly_regular, pivots_accepted as _pivots_accepted
from .core.eigen import arpack_rng, arpack_search, stalled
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
from .mesh3d import face_owners
from .core.tets import tet_gradients as _tet_gradients
from ._wave_cells import AcousticCellsWarning, mesh_dispersion, note_modes, note_pressure

__all__ = ["AcousticPressure3DResult", "AcousticModes3DResult", "AcousticTransient3DResult", "AcousticDispersionWarning",
           "AcousticCellsWarning", "AcousticEndWarning",
           "PMLBox", "NarrowDuct",
           "solve_acoustic_pressure_3d", "solve_acoustic_modes_3d", "solve_acoustic_transient_3d",
           "AcousticSample3DResult", "AcousticSampleWarning", "solve_acoustic_sample_3d", "hemisphere_directions"]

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
    frame_dissipation (W), the part of porous_dissipation that is lost in the frame's own damping.

    ``wave_speed_error`` estimates the part of the relative error of the pressure (root mean square) that comes from waves running too fast in large
    cells. It is not the whole error: necks, slits, holes and edges need cells of their own across them and are not in it.
    ``largest_fluid_wave_speed_error`` is the largest part of it that one fluid makes alone: above the first, the parts of several fluids cancel in it.
    Both are None with a MovingFrame, which is not judged."""

    acoustic_pressure: np.ndarray
    porous_dissipation: float = 0.0
    interior_impedance_dissipation: dict = field(default_factory=dict)
    interior_transfer_impedance: dict = field(default_factory=dict)
    interior_impedance_faces: dict = None
    cells: np.ndarray = None
    node_origin: np.ndarray = None
    frame_displacement: np.ndarray = None
    frame_dissipation: float = 0.0
    wave_speed_error: float | None = None
    largest_fluid_wave_speed_error: float | None = None

    BASIS = "3d"
    UNITS = MappingProxyType({"acoustic_pressure": "Pa", "porous_dissipation": "W", "interior_impedance_dissipation": "W",
                              "interior_transfer_impedance": "Pa s/m", "frame_displacement": "m", "frame_dissipation": "W",
                              "wave_speed_error": "1", "largest_fluid_wave_speed_error": "1"})


class AcousticDispersionWarning(UserWarning):
    """The time step delays or the cells advance the waves of a transient result noticeably; the result is unchanged."""


class AcousticSampleWarning(UserWarning):
    """The gas mesh or the absorbing layer of a finite sample is unfit for the wavelength, or an area came out negative; the result is unchanged."""


@dataclass(frozen=True, eq=False)
class AcousticSample3DResult(ResultSurface):
    """A sample before a hard floor under plane waves of 1 Pa, one per row of ``direction`` (D, 3), the unit vectors of travel.

    equivalent_absorption_area (D,) m^2: the absorbed power over the intensity of the wave. Over the sample's area times the cosine of the
    angle from the floor's normal it is the absorption coefficient. equivalent_scattering_area (D,) m^2: the power that the sample sends off, beside what the
    floor alone would return, over the intensity. acoustic_pressure (D, N) Pa: the total at the mesh's nodes, nan in the absorbing layer; with
    interior_impedances the nodes on them are doubled, and node_origin (N,) is the mesh's node behind each. floor_normal (3,) points into the gas."""
    direction: np.ndarray
    equivalent_absorption_area: np.ndarray
    equivalent_scattering_area: np.ndarray
    acoustic_pressure: np.ndarray
    floor_normal: np.ndarray
    node_origin: np.ndarray = None

    BASIS = "3d"
    UNITS = MappingProxyType({"equivalent_absorption_area": "m^2", "equivalent_scattering_area": "m^2", "acoustic_pressure": "Pa"})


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
        phi = bary                                                             # (Q, 4)
        dphi = np.broadcast_to(grad[:, None], (len(outer), len(weights), 4, 3))
    else:
        phi = _p2_basis(bary)
        dphi = _p2_basis_gradients(grad, bary)
    w = weights[None, :] * volume[:, None]                                     # (T', Q)
    t = tets[outer]
    nloc, n = t.shape[1], k.shape[0]
    k_loc = np.empty((len(outer), nloc, nloc), dtype=complex)
    lam = lam * (w / rho[outer, None])[..., None]
    for some in np.array_split(np.arange(len(outer)), len(outer) // 4000 + 1):  # (T', i, Q d) times (T', Q d, j), part by part for the memory
        g = dphi[some].transpose(0, 2, 1, 3)
        by = g.reshape(len(some), nloc, -1).transpose(0, 2, 1)
        k_loc.real[some] = (g * lam.real[some][:, None]).reshape(len(some), nloc, -1) @ by
        k_loc.imag[some] = (g * lam.imag[some][:, None]).reshape(len(some), nloc, -1) @ by
    m_loc = ((w / (rho[outer] * c[outer] ** 2)[:, None] * factor) @ (phi[:, :, None] * phi[:, None]).reshape(len(phi), -1))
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
    """(the solution of the sparse system, its factorization), or the refusal of a resonance."""
    factor = _direct_factor(matrix, points, layered)
    sol = factor.solve(rhs)
    if not np.all(np.isfinite(sol)):
        raise ValueError("singular acoustic system: the frequency is a resonance of the cavity")
    return sol, factor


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
    """(p, {tag: W}, the solution for one more nodal load) of the cut mesh: ``system`` and ``load`` without the
    layers, ``pressure`` the values at ``fixed`` nodes. elastic, rest: see ``_corrected``; resolved(left) refuses a solution that rounding can still move too far."""
    jumps, matrix, layers = _with_layers(system, fixed, cut, impedance, omega)
    held, free = jumps.unknowns(pressure), np.flatnonzero(~fixed)
    scale, load = jumps.scale(matrix, ~fixed), jumps.T.T @ load
    rhs = scale * (load - matrix @ held)
    matrix = sp.diags(scale) @ matrix @ sp.diags(scale)
    sol, factor = _solve_direct(matrix.tocsr()[free][:, free].tocsc(), rhs[free])
    y = held.copy()
    y[free] = scale[free] * sol

    elastic_y, rest_y = _products(jumps, layers, impedance, omega, elastic, rest)
    y[free], left = _corrected(y[free], lambda r: scale[free] * factor.solve(scale[free] * r), held, free, (elastic_y,), rest_y, load,
                               ((lambda y: jumps.T @ y, elastic.cancellation),))
    resolved(left)

    def again(more):
        change = np.zeros_like(y)
        change[free] = scale[free] * factor.solve((scale * (jumps.T.T @ more))[free])
        return jumps.T @ change
    return jumps.T @ y, _lost_in_layers(y, layers, impedance), again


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


class DrivenSystem:
    """The discrete sound of a mesh with absorbers and thin layers, for ``galerkin.acoustic_ports``: the checks are those of ``solve_acoustic_pressure_3d``.

    linear, quad, cut: the mesh, its quadratic space or None, and the cut along the layers or None; nodes (N, 3): the places of the unknowns;
    fluids {region: (cells, rho, K)}, impedance {tag: (faces, Z)}, rho and c per tetrahedron."""

    def __init__(self, mesh, *, frequency, mass_density, speed_of_sound, specific_acoustic_impedance=None, narrow_regions=None, porous_regions=None,
                 interior_impedances=None, taken=None):
        self.linear, self.quad, self.order = _space(mesh)
        self.omega = 2.0 * np.pi * _positive(frequency, "frequency")
        self.rho, self.c = _material(self.linear, mass_density, speed_of_sound)
        self.cut, self.layers, self.narrow = None, {}, list(narrow_regions or {})
        for name, value in (("interior_impedances", interior_impedances), ("porous_regions", porous_regions), ("narrow_regions", narrow_regions)):
            if value is not None:
                refuse_tagged_text(name, value)
        if any(isinstance(m, MovingFrame) for m in (porous_regions or {}).values()):
            raise ValueError("porous_regions: a MovingFrame is not covered here; solve_acoustic_pressure_3d takes it")
        if interior_impedances:
            self.cut, self.layers = _interior_layers(self.linear, self.quad, interior_impedances, {}, self.omega, self.rho, self.c,
                                                     {**dict.fromkeys(specific_acoustic_impedance or {}, "specific_acoustic_impedance"), **(taken or {})}, narrow_regions, None)
            self.linear, self.quad = self.cut.linear, self.cut.space
        linear, quad = self.linear, self.quad
        if porous_regions or narrow_regions:
            self.stiffness, self.mass, _, self.fluids = _porous_matrices(linear, quad, self.rho, self.c, porous_regions or {}, narrow_regions, frequency)
        else:
            self.stiffness, self.mass, self.fluids = *_matrices(linear, quad, self.rho, self.c), {}
        if self.cut is not None:
            _touch_absorbers(interior_impedances, self.layers, self.cut, self.fluids, self.rho, self.omega)
        self.nodes = np.asarray(linear.nodes if quad is None or self.cut is not None else quad.nodes)
        self.cells = np.asarray(linear.tets if quad is None else quad.tets)
        self.impedance, groups = {}, []
        for tag, (faces, value) in _tag_faces(linear, quad, specific_acoustic_impedance or {}, "specific_acoustic_impedance").items():
            z = _complex_value(value, f"specific_acoustic_impedance[{tag!r}]")
            if z == 0:
                raise ValueError("specific_acoustic_impedance must be nonzero")
            self.impedance[tag] = (faces, z)
            groups.append((faces, 1.0 / z))
        self.absorbing = _boundary(linear, quad, len(self.nodes), groups)[0]

    def region(self, name):
        """The numbers of a region's tetrahedra."""
        return np.flatnonzero(np.asarray(self.linear.regions) == self.linear.region_names.index(name))

    def faces(self, tag, name):
        """The faces of an exterior tag, (F, 3) or (F, 6)."""
        return _tag_faces(self.linear, self.quad, {tag: None}, name)[tag][0]

    def solve(self, block, last, loads):
        """The pressures (N, D) of ``loads`` (N, D) with ``block`` taken from the matrix; its unknowns ``last`` are eliminated last."""
        matrix = (self.stiffness - self.omega ** 2 * self.mass - 1j * self.omega * self.absorbing - block).tocsr()
        if self.cut is not None:
            jumps, matrix, self.jumps = _with_layers(matrix, np.zeros(len(self.nodes), dtype=bool), self.cut, self.layers, self.omega)
            scale = jumps.scale(matrix, np.ones(len(self.nodes), dtype=bool))
            factor = _direct_factor((sp.diags(scale) @ matrix @ sp.diags(scale)).tocsc(), None, False)
            self.again = lambda load: jumps.T @ (scale * factor.solve(scale * (jumps.T.T @ load)))
            self.unknowns = scale[:, None] * factor.solve(scale[:, None] * (jumps.T.T @ loads))
            return jumps.T @ self.unknowns
        rest = np.setdiff1d(np.arange(len(self.nodes)), last)
        if self.elimination is None:
            inner = matrix[rest][:, rest]
            self.elimination = np.concatenate([rest[nested_dissection(inner, self.nodes[rest])], last])
        matrix = matrix.tocsc()
        factor = dissected_factor(splu, matrix, None, refine=True, order=self.elimination, accepted=_clearly_regular)
        factor = factor or _direct_factor(matrix, None, False)
        self.again = factor.solve
        return factor.solve(loads)

    def cells_error(self, pressure, stacklevel, limit):
        """The estimated relative error of the pressure (N,) of the last solve that the wrong speed of its waves in the cells makes; warns as ``solve_acoustic_pressure_3d`` does, from ``limit``."""
        ordinary = np.ones(len(self.rho), dtype=bool)
        for name in self.narrow:
            ordinary[self.region(name)] = False
        for cells, *_fluid in self.fluids.values():
            ordinary[cells] = False
        return note_pressure(self.linear, self.cells, self.order, self.rho, self.c, self.omega, pressure, ordinary,
                             (np.ones((4, 4)) + np.eye(4))/20 if self.quad is None else _P2_UNIT_MASS, _GM5, self.again, stacklevel=stacklevel + 1, limit=limit)[0]

    elimination = None                                                                      # of an earlier frequency on the same mesh

    def dissipation(self, pressure, column):
        """(W in absorbers, W in layers, W in the faces with an impedance) of the pressure (N,) from ``column`` of the last solve."""
        pores = _porous_dissipation(self.linear, self.quad, self.fluids, pressure, self.omega) if self.fluids else 0.0
        thin = sum(_lost_in_layers(self.unknowns[:, column], self.jumps, self.layers).values()) if self.cut is not None else 0.0
        # Re(p* . B p) of the symmetric B = B1 + i B2 is p1 . B1 p1 + p2 . B1 p2
        walls = 0.5 * sum(float(x @ (self.absorbing.real @ x)) for x in (pressure.real, pressure.imag))
        return pores, thin, walls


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

    AcousticCellsWarning when the cells put about 10 % of the pressure in error; layers, narrow and porous regions are not judged, nor a mesh with a
    MovingFrame. AcousticEndWarning when a flat face with the impedance rho c of its gas sends back 5 % or more: it takes in plane waves only.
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
    imp_groups, ends = [], []
    for tag, (faces, value) in impedance.items():
        z = _complex_value(value, f"specific_acoustic_impedance[{tag!r}]")
        if z == 0:
            raise ValueError("specific_acoustic_impedance must be nonzero (use prescribed_acoustic_pressure = 0)")
        imp_groups.append((faces, 1.0 / z))
        owner = face_owners(linear.tets, linear.num_nodes, faces[:, :3])[0].max(axis=1) // 4
        gas = np.unique(rho[owner] + 1j * c[owner])
        if len(gas) == 1 and not any(np.isin(owner, cells).any() for cells, *_fluid in (fluids or {}).values()) and not (
                narrow_regions and np.isin(linear.regions[owner], [linear.region_names.index(n) for n in narrow_regions]).any()):
            ends.append((tag, faces, z, gas[0].real * gas[0].imag, gas[0].imag))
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

    def judge(p, again):
        ordinary = np.ones(len(rho), dtype=bool)
        if narrow_regions:
            ordinary &= ~np.isin(linear.regions, [linear.region_names.index(n) for n in narrow_regions])
        for cells, *_fluid in (fluids or {}).values():
            ordinary[cells] = False
        if pml is not None:
            x, (lower, upper, _, _, tol) = linear.nodes[linear.tets], setup
            ordinary &= np.all((x >= lower - tol) & (x <= upper + tol), axis=(1, 2))
        note_ends(np.asarray(linear.nodes if quad is None or cut is not None else quad.nodes), ends, p, f, stacklevel=3)
        return note_pressure(linear, linear.tets if quad is None else quad.tets, order, rho, c, omega, p, ordinary,
                             (np.ones((4, 4)) + np.eye(4))/20 if quad is None else _P2_UNIT_MASS, _GM5, again, stacklevel=3)
    if moving & set(fluids or {}):
        frames = _frames(given_mesh, linear, quad, cut, porous_regions, fluids, moving, sheets, contact, f, rho, velocity, [*pressure, *impedance],
                         tuple(bonded_walls), tuple(sliding_walls))
        p, u, lost = _solve_with_frames(system, rhs, p, fixed, cut, layers if cut is not None else {}, omega, frames, given_space.nodes, elastic, rest,
                                        resolved)
        note_ends(np.asarray(linear.nodes if quad is None or cut is not None else quad.nodes), ends, p, f, stacklevel=2)
        frame, pores = frames.powers(p, u, omega)
        more = {} if cut is None else dict(interior_impedance_dissipation=lost, interior_transfer_impedance=layers,
                                           interior_impedance_faces=cut.faces, cells=cut.cells, node_origin=cut.origin)
        shift = frames.displacement(u)
        for array in (p, shift, *(() if cut is None else (cut.cells, cut.origin, *(side for sides in cut.faces.values() for side in sides)))):
            array.flags.writeable = False
        return AcousticPressure3DResult(acoustic_pressure=p, porous_dissipation=_porous_dissipation(linear, quad, fluids, p, omega) + frame + pores,
                                        frame_displacement=shift, frame_dissipation=frame, **more)
    if cut is not None:
        p, lost, again = _solve_with_jumps(system, rhs, p, fixed, cut, layers, omega, elastic, rest, resolved)
        error = judge(p, again)
        for array in (p, cut.cells, cut.origin, *(side for sides in cut.faces.values() for side in sides)):
            array.flags.writeable = False
        return AcousticPressure3DResult(
            acoustic_pressure=p, porous_dissipation=0.0 if fluids is None else _porous_dissipation(linear, quad, fluids, p, omega),
            interior_impedance_dissipation=lost, interior_transfer_impedance=layers, interior_impedance_faces=cut.faces,
            cells=cut.cells, node_origin=cut.origin, wave_speed_error=error[0], largest_fluid_wave_speed_error=error[1])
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
        error = judge(p, None)
        p.flags.writeable = False
        return AcousticPressure3DResult(acoustic_pressure=p, wave_speed_error=error[0], largest_fluid_wave_speed_error=error[1])
    nodes = linear.nodes if quad is None else quad.nodes
    sol, factor = _solve_direct(system[free][:, free].tocsc(), rhs[free], nodes[free], pml is not None)
    sol, left = _corrected_pressure(sol, factor, p, free, elastic, rest, 1j * omega * load)
    resolved(left)
    p[free] = sol

    def again(more):
        change = np.zeros_like(p)
        change[free] = factor.solve(more[free])
        return change
    error = judge(p, again)
    p.flags.writeable = False
    return AcousticPressure3DResult(acoustic_pressure=p, wave_speed_error=error[0], largest_fluid_wave_speed_error=error[1], porous_dissipation=0.0 if fluids is None else
                                    _porous_dissipation(linear, quad, fluids, p, omega))


def hemisphere_directions(*, floor_normal, polar_count, azimuth_count, quarter=False):
    """``(directions (D, 3), weights (D,))`` of plane waves from every side onto a floor whose normal points into the gas.

    The weighted sum of ``equivalent_absorption_area`` over them is the absorption area in a diffuse field, (1/pi) times the integral over the
    half space; divided by the sample's area it is the random-incidence absorption coefficient. ``polar_count`` angles from the normal are Gauss
    points, ``azimuth_count`` angles about it equal steps. ``quarter`` takes one quarter of them, for a sample with two planes of symmetry that
    hold the normal and the coordinate axes."""
    normal = _real_vector(floor_normal, "floor_normal")
    if not np.linalg.norm(normal):
        raise ValueError("floor_normal must not be zero")
    normal = normal / np.linalg.norm(normal)
    for name, value in (("polar_count", polar_count), ("azimuth_count", azimuth_count)):
        refuse_text(name, value)
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < 1:
            raise ValueError(f"{name} must be a positive integer")
    one = np.eye(3)[np.argmin(np.abs(normal))]
    one = one - normal * (one @ normal)
    one /= np.linalg.norm(one)
    two = np.cross(normal, one)
    x, w = np.polynomial.legendre.leggauss(polar_count)
    theta, span = (x + 1) * np.pi / 4, 2 * np.pi / (4 if quarter else 1)
    phi = (np.arange(azimuth_count) + 0.5) * span / azimuth_count
    theta, phi = (a.ravel() for a in np.meshgrid(theta, phi, indexing="ij"))
    weight = np.repeat(w, azimuth_count) * np.pi / 4 * np.sin(theta) * 2 / azimuth_count
    along = np.cos(phi)[:, None] * one + np.sin(phi)[:, None] * two
    return np.sin(theta)[:, None] * along - np.cos(theta)[:, None] * normal, weight


def _enclosed(linear, faces, setup):
    """(T,) bool: the cells inside the surface ``faces``, which has to close them off."""
    name = "enclosing_surface"
    slots, count = face_owners(linear.tets, linear.num_nodes, faces)
    if np.any(count != 2):
        raise ValueError(f"{name}: it holds faces that do not lie between two tetrahedra")
    every, both = linear.faces()
    pairs = every[both == 2]
    held = np.isin(_face_keys(pairs, linear.num_nodes), _face_keys(faces, linear.num_nodes))
    owners = face_owners(linear.tets, linear.num_nodes, pairs[~held])[0] // 4
    size = len(linear.tets)
    label = connected_components(sp.coo_matrix((np.ones(len(owners)), owners.T), shape=(size, size)), directed=False)[1]
    beyond = np.any(_outside(linear.nodes[linear.tets].mean(axis=1), setup), axis=1)
    inside = ~np.isin(label, label[beyond])
    if not inside.any():
        raise ValueError(f"{name}: it does not close anything off from the gas around it: it has to reach the hard floor all along its rim")
    if np.any(inside[slots[:, 0] // 4] == inside[slots[:, 1] // 4]):
        raise ValueError(f"{name}: some of its faces have the same gas on both sides")
    return inside


def _face_keys(faces, size):
    faces = np.sort(faces, axis=1).astype(object if size > 2_000_000 else np.int64)
    return faces[:, 0] * size * size + faces[:, 1] * size + faces[:, 2]


def _floor(linear, inside, travel, setup):
    """``(normal into the gas, a point)`` of the hard floor that the gas outside the surface touches: of its hard faces, those that the waves
    ``travel`` meet, which have to lie in one plane. The others hold every direction, as a plane of symmetry or the side of a slab does."""
    _lower, _upper, _, sigma, tol = setup
    every, both = linear.faces()
    walls = every[both == 1]
    walls = walls[~inside[face_owners(linear.tets, linear.num_nodes, walls)[0].max(axis=1) // 4]]
    p = linear.nodes[walls]
    low, high = linear.nodes.min(axis=0), linear.nodes.max(axis=0)
    ends = np.zeros(len(walls), dtype=bool)                                # the far side of the absorbing layer
    for axis in range(3):
        for end, at in enumerate((low, high)):
            if sigma[axis, end] > 0:
                ends |= np.all(np.abs(p[:, :, axis] - at[axis]) <= tol, axis=1)
    p = p[~ends]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    size = np.linalg.norm(n, axis=1)
    n = n / size[:, None]
    met = np.abs(n @ travel.T).max(axis=1) > 1e-9 if len(n) else np.zeros(0, dtype=bool)
    if not met.any():
        raise ValueError("direction: the waves meet no hard floor in the gas outside enclosing_surface; a sample in free space is not covered")
    p, n, size = p[met], n[met], size[met]
    middle = p.mean(axis=1)
    # the plane with the most area is the floor
    same = lambda i: (np.abs(np.abs(n @ n[i]) - 1) < 1e-9) & (np.abs((middle - middle[i]) @ n[i]) <= tol)
    left, best = np.ones(len(n), dtype=bool), None
    while left.any():
        i = np.flatnonzero(left)[0]
        plane = same(i)
        if best is None or size[plane].sum() > size[best].sum():
            best = plane
        left &= ~plane
    if not best.all():
        raise ValueError(f"the gas outside enclosing_surface touches a hard face at {np.round(middle[~best][0], 6).tolist()} that is not the floor, and a "
                         "direction does not lie in it, so the wave would be sent back there: use a PML on that side, or directions along the face")
    i = np.flatnonzero(best)[0]
    normal, point = n[i], middle[i]
    above = (linear.nodes[linear.tets[~inside]].mean(axis=1) - point) @ normal
    if above.mean() < 0:
        normal, above = -normal, -above
    if np.any(above < 0):
        raise ValueError("there is gas outside enclosing_surface on both sides of the plane of the hard floor")
    return normal, point


def solve_acoustic_sample_3d(mesh, *, frequency, mass_density, speed_of_sound, direction, enclosing_surface, pml, porous_regions=None,
                             interior_impedances=None):
    """What a sample flush in a hard floor, or lying on one, absorbs of plane waves from given directions (exp(-i omega t)).

    frequency (Hz), mass_density (kg/m^3) and speed_of_sound (m/s) of the gas, one of each. direction: (3,) or (D, 3), the directions in
    which the waves travel, towards the floor. enclosing_surface: a name of mesh.interior_faces (or of mesh.interface_names), a surface that holds
    everything but gas and hard floor, its rim all on the floor: the opening itself for a flush sample, a box or a dome in the gas around one that
    lies on the floor. Outside it the unknown is the scattered field, which ``pml``, a PMLBox, takes up. porous_regions and interior_impedances
    (cloths, perforated plates, limp plates) as in ``solve_acoustic_pressure_3d``, inside the surface; no MovingFrame. Untagged and tagged
    exterior faces are hard; the gas outside may touch hard faces other than the floor only where every direction lies in them, such as a
    plane of symmetry or the side of a slab. One factorization serves all directions. Returns an AcousticSample3DResult. Issues one
    AcousticSampleWarning when the gas elements are too long for the wavelength, when the PML returns too much of the waves or has too few cells
    for its strength, or when an area is negative.
    """
    linear, quad, order = _space(mesh)
    f = _positive(frequency, "frequency")
    omega = 2.0 * np.pi * f
    density, speed = _positive(mass_density, "mass_density"), _positive(speed_of_sound, "speed_of_sound")
    refuse_text("direction", direction)
    refuse_live(direction, "direction")
    travel = np.atleast_2d(np.asarray(direction, dtype=float))
    length = np.linalg.norm(travel, axis=1) if travel.ndim == 2 and travel.shape[1] == 3 else np.zeros(1)
    if not (np.all(np.isfinite(length)) and np.all(length > 0)):
        raise ValueError("direction must be three finite numbers, not all zero, or rows of them")
    travel = travel / length[:, None]
    setup = _pml_setup(pml, linear)
    faces = _interior_tag_faces(linear, enclosing_surface, "enclosing_surface")
    inside = _enclosed(linear, faces, setup)
    normal, middle = _floor(linear, inside, travel, setup)
    if np.any(travel @ normal >= -1e-9):
        raise ValueError(f"direction: a wave has to travel towards the floor, whose normal into the gas is {np.round(normal, 6).tolist()}")
    beyond = np.any(_outside(linear.nodes[linear.tets], setup), axis=(1, 2))
    if np.any(inside & beyond):
        raise ValueError("enclosing_surface reaches into the PML")
    if isinstance(porous_regions, Mapping) and any(isinstance(m, MovingFrame) for m in porous_regions.values()):
        raise ValueError("porous_regions: a MovingFrame is not covered here; solve_acoustic_pressure_3d takes it")
    rho, c = np.full(len(linear.tets), density), np.full(len(linear.tets), speed)
    fluids = {}
    if porous_regions:
        refuse_tagged_text("porous_regions", porous_regions)
        fluids = _region_fluids(porous_regions, linear.regions, linear.region_names, lambda cells: _longest_edge(linear, cells), f,
                                lambda cells: (density, speed), 1 if quad is None else 2, 3)
        for name, (cells, *_fluid) in fluids.items():
            if not np.all(inside[cells]):
                raise ValueError(f"porous_regions: {name!r} lies outside enclosing_surface, where only gas may be")
    gas = np.ones(len(linear.tets), dtype=bool)
    for cells, *_fluid in fluids.values():
        gas[cells] = False
    # the faces of what sends waves off: absorbers, layers, and hard faces that are no part of the floor
    whole, sample = linear, [linear.tets[~gas][:, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]].reshape(-1, 3), _hard_faces_off_the_floor(linear, inside, travel, normal, middle, setup)]
    cut, layers = None, {}
    if interior_impedances:
        refuse_tagged_text("interior_impedances", interior_impedances)
        if enclosing_surface in interior_impedances:
            raise ValueError("interior_impedances: a layer cannot lie on enclosing_surface itself: draw the surface in the gas a little above it")
        cut, layers = _interior_layers(linear, quad, interior_impedances, {}, omega, rho, c, {}, None, setup)
        for tag, beside in cut.beside.items():
            if not np.all(inside[beside]):
                raise ValueError(f"interior_impedances[{tag!r}] lies outside enclosing_surface or on it")
        _touch_absorbers(interior_impedances, layers, cut, fluids, rho, omega)
        if np.isin(cut.origin[(mesh.num_nodes if quad is None else quad.num_nodes):], faces).any():
            raise ValueError("interior_impedances: a layer meets enclosing_surface: draw the surface in the gas a little above it")
        sample += [_interior_tag_faces(linear, tag, "interior_impedances") for tag in interior_impedances]
        linear, quad = cut.linear, cut.space
    top = _faces_seen_from_above(whole, gas, sample[1:], normal)
    unfit = _unfit_sample_mesh(whole, np.flatnonzero(gas), np.concatenate(sample), top, order, setup, f, speed, travel, normal, middle)
    nodes = np.asarray(linear.nodes if quad is None or cut is not None else quad.nodes)
    size = len(nodes)
    # inside: the sample and its gas; outside: the gas and the absorbing layer
    light, soft = np.where(inside, 1 / rho, 0).astype(complex), np.where(inside, 1 / (rho * c * c), 0).astype(complex)
    for cells, own, bulk in fluids.values():
        light[cells], soft[cells] = 1 / own, 1 / bulk
    k_in, m_in = _fluid_matrices(linear, quad, light, soft)
    held = (k_in - omega ** 2 * m_in).tocsr()
    k_out, m_out = _pml_matrices(linear, quad, np.where(inside, np.inf, rho), np.where(inside, 1.0, c), setup, omega)
    around = (k_out - omega ** 2 * m_out).tocsr()
    # the wave and its image in the floor, at the nodes; its flux through the surface goes to the load
    k = omega / speed
    image = travel - 2 * (travel @ normal)[:, None] * normal
    shift = 2 * (travel @ normal) * (middle @ normal)

    def both_waves(x, i):
        return np.exp(1j * k * (x @ travel[i])), np.exp(1j * k * (x @ image[i] + shift[i]))
    six = faces if quad is None else np.asarray((mesh if quad is not None else linear).lift_faces(faces))
    slots, _count = face_owners(mesh.linear_mesh.tets if quad is not None else mesh.tets, len(nodes), faces)
    corner = nodes[six[:, :3]]
    out = np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0])
    area = np.linalg.norm(out, axis=1) / 2
    out = out / (2 * area[:, None]) * np.where(inside[slots[:, 0] // 4], 1, -1)[:, None]
    lam = _TRI5_POINTS
    shape = lam if quad is None else np.concatenate([lam * (2 * lam - 1), 4 * lam * np.roll(lam, -1, axis=1)], axis=1)
    points = np.einsum("qa,fad->fqd", lam, corner)
    on = np.unique(six)
    known, load = np.zeros((size, len(travel)), dtype=complex), np.zeros((size, len(travel)), dtype=complex)
    for i in range(len(travel)):
        known[on, i] = sum(both_waves(nodes[on], i))
        one, two = both_waves(points, i)
        slope = 1j * k * (one * (out @ travel[i])[:, None] + two * (out @ image[i])[:, None]) / density
        np.add.at(load[:, i], six, np.einsum("f,q,fq,qa->fa", area, _TRI5_WEIGHTS, slope, shape))
    rhs = load - held @ known
    system = (held + around).tocsr()
    if cut is None:
        y = _solve_many(system, nodes, rhs)
    else:
        jumps, matrix, own = _with_layers(system, np.zeros(size, dtype=bool), cut, layers, omega)
        scale = jumps.scale(matrix, np.ones(size, dtype=bool))
        z = scale[:, None] * _solve_many(sp.diags(scale) @ matrix @ sp.diags(scale), nodes, scale[:, None] * (jumps.T.T @ rhs))
        y = jumps.T @ z
    if not np.all(np.isfinite(y)):
        raise ValueError("the solve gave no finite field")
    # powers over the intensity 1 / (2 rho c) of a wave of 1 Pa
    total = y + known
    per = 2 * density * speed
    taken = _taken(held, total, omega)
    if cut is not None:
        for i in range(len(travel)):
            taken[i] += sum(_lost_in_layers(z[:, i], own, layers).values())
    sent = _taken(around, y, omega)
    field_ = np.full((size, len(travel)), complex(np.nan, np.nan))
    cells = np.asarray(linear.tets if quad is None else quad.tets)
    out_nodes = np.unique(cells[~inside & ~beyond])
    for i in range(len(travel)):
        field_[out_nodes, i] = y[out_nodes, i] + sum(both_waves(nodes[out_nodes], i))
    in_nodes = np.unique(cells[inside])
    field_[in_nodes] = total[in_nodes]
    result = (travel, taken * per, sent * per, field_.T.copy(), normal)
    rounding = 1e-9 * (np.abs(result[1]) + np.abs(result[2])) + 1e-10 * area.sum()
    for name, value in (("equivalent_absorption_area", result[1]), ("equivalent_scattering_area", result[2])):
        if np.any(value < -rounding):
            unfit.append(f"{name} is negative, {value.min():.2g} m^2 at the least, which no sample can have")
    if unfit:
        warnings.warn(f"the areas can be far off: {'; '.join(unfit)}", AcousticSampleWarning, stacklevel=2)
    for array in (*result, *(() if cut is None else (cut.origin,))):
        array.flags.writeable = False
    return AcousticSample3DResult(*result, None if cut is None else cut.origin)


#: limits of ``solve_acoustic_sample_3d`` for linear and for quadratic elements, set from runs against the exact field of a half sphere on the floor:
#: the longest edge in the gas over the wavelength; the cells across the PML; and the exponent of its reflection per cell
SAMPLE_EDGE = {1: 0.1, 2: 0.3}
SAMPLE_LAYER_CELLS = {1: 3, 2: 2}
SAMPLE_LAYER_STRENGTH = {1: 4.5, 2: 12.5}
SAMPLE_LAYER_REFLECTION = 1e-3
SAMPLE_LAYER_THICKNESS = 0.02           # over the wavelength; the thinnest that was tried, and it did as well as the thick ones
SAMPLE_GAP = 0.1                        # of gas between the sample and the PML, over the wavelength
SAMPLE_BAR = 0.8                        # 4 area / perimeter of a piece over its second largest extent, below which it is a bent bar
SAMPLE_NEXT_EDGE = 0.7                  # of the gas elements at a piece of the sample: over its largest extent, and across that over its second largest one


def _hard_faces_off_the_floor(linear, inside, travel, normal, point, setup):
    """The hard faces inside the surface that the waves ``travel`` meet and that do not lie in the floor through ``point``."""
    every, both = linear.faces()
    walls = every[both == 1]
    walls = walls[inside[face_owners(linear.tets, linear.num_nodes, walls)[0].max(axis=1) // 4]]
    p = linear.nodes[walls]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    met = np.abs(n @ travel.T).max(axis=1, initial=0) > 1e-9 * np.linalg.norm(n, axis=1)
    return walls[met & np.any(np.abs((p - point) @ normal) > setup[-1], axis=1)]


def _faces_seen_from_above(linear, gas, others, up):
    """(F, 3): the outer faces of the absorbers, ~gas, that look up; and those of ``others`` = [hard faces, layers...] with gas above them."""
    def slope(faces, below):                                                # of the unit normals that point away from the points ``below``
        p = linear.nodes[faces]
        n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        n /= np.linalg.norm(n, axis=1)[:, None]
        return n @ up * np.where(np.einsum("fd,fd->f", n, p[:, 0] - below) < 0, -1, 1)
    cells = linear.tets[~gas]
    faces = cells[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3)
    _, first, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    first = first[count == 1]
    hard, *layers = others
    owner = linear.tets[face_owners(linear.tets, linear.num_nodes, hard)[0].max(axis=1) // 4]
    kept = [faces[first][slope(faces[first], linear.nodes[cells.ravel()[first]]) > 1e-6], hard[slope(hard, linear.nodes[owner].mean(axis=1)) < -1e-6]]
    kept += [f[np.abs(slope(f, linear.nodes[f[:, 0]])) > 1e-6] for f in layers]
    kept = np.concatenate(kept)
    return kept[np.unique(np.sort(kept, axis=1), axis=0, return_index=True)[1]]


def _bent_bar_width(linear, top, normal, point, sides, tol):
    """``(2 A / P, the edges (E, 2, 3) of P)`` of the faces ``top`` in or above the floor, seen along ``normal``: the width of a thin bar bent into any shape, half the side of a
    square and the radius of a disc. Edges in a plane of ``sides`` = [(normal, offset)] are cuts through the sample and no part of P. (inf, None) without area."""
    p = linear.nodes[top]
    p = p[np.all((p - point) @ normal >= -tol, axis=1)]
    p = p - ((p - point) @ normal)[..., None] * normal
    area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum() / 2
    if not area:
        return np.inf, None
    _, index, at = np.unique(np.round(p.reshape(-1, 3) / (1e3 * tol)), axis=0, return_index=True, return_inverse=True)
    at = at.reshape(-1, 3)
    edges, count = np.unique(np.sort(at[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0, return_counts=True)
    ends = p.reshape(-1, 3)[index][edges[count % 2 == 1]]                     # an edge on two faces lies inside
    for side, offset in sides:
        ends = ends[~np.all(np.abs(ends @ side - offset) <= tol, axis=1)]
    round_it = np.linalg.norm(ends[:, 1] - ends[:, 0], axis=1).sum()
    return (2 * area / round_it, ends) if round_it else (np.inf, None)


def _sample_pieces(linear, faces, top, travel, normal, point, tol):
    """``[(nodes, long axis, largest extent, second largest extent, rim)]`` of the connected pieces of the ``faces`` (F, 3), from what they have in or above
    the floor. A side of the mesh that every direction lies in mirrors a piece that touches it; between two such sides it is endless.
    Where the faces ``top``, seen from above, show a frame, a ring or an L, the width of its bar stands for the second extent
    and ``rim``, else None, holds the edges (E, 2, 3) that its bar runs along."""
    if not len(faces):
        return []
    sample = np.unique(faces)
    every, both = linear.faces()
    p = linear.nodes[every[both == 1]]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    n /= np.linalg.norm(n, axis=1)[:, None]
    n *= np.where(np.take_along_axis(n, np.abs(n).argmax(axis=1)[:, None], axis=1) < 0, -1, 1)
    sides = np.unique(np.round(n[np.abs(n @ travel.T).max(axis=1) <= 1e-9], 9) + 0.0, axis=0)
    ends = np.searchsorted(sample, faces)[:, [[0, 1], [1, 2]]].reshape(-1, 2)
    count, label = connected_components(sp.coo_matrix((np.ones(len(ends)), ends.T), shape=(len(sample),) * 2), directed=False)
    out = []
    for i in range(count):
        x = linear.nodes[sample[label == i]]
        above = (x - point) @ normal >= -tol
        x, endless, cuts = x[above] if above.any() else x, [], []
        for side in sides:
            span, own = linear.nodes @ side, x @ side
            low, high = own.min() <= span.min() + tol, own.max() >= span.max() - tol
            cuts += [(side, at) for at, there in ((span.min(), low), (span.max(), high)) if there]
            if low and high:
                endless.append(side)
                x = x - own[:, None] * side
            elif low or high:
                x = np.concatenate([x, x - 2 * (own - (span.min() if low else span.max()))[:, None] * side])
        found = []
        for axes in (np.eye(3), np.linalg.eigh(np.cov(x.T, bias=True))[1].T):        # those of the coordinates: a square has none of its own
            size = np.ptp(x @ axes.T, axis=0)
            order = np.argsort(-size, kind="stable")
            size = [np.inf] * len(endless) + size[order].tolist()
            found.append((size[1], size[0], endless[0] if endless else axes[order[0]]))
        second, largest, axis = min(found, key=lambda f: f[0])
        bar, rim = _bent_bar_width(linear, top[label[np.searchsorted(sample, top[:, 0])] == i], normal, point, cuts, tol)
        second, rim = (bar, rim) if 2 * bar < SAMPLE_BAR * second else (second, None)
        out.append((sample[label == i], axis, largest, second, rim))
    return out


def _unfit_sample_mesh(linear, gas, faces, top, order, setup, frequency, speed, travel, normal, point):
    """What is unfit for the wavelength and for the sample, whose faces are ``faces`` and seen from above ``top``, in the cells ``gas`` and in the PML: a list of texts."""
    wave, found = speed / frequency, []
    longest = _longest_edge(linear, gas)
    if longest > SAMPLE_EDGE[order] * wave:
        found.append(f"the longest edge in the gas is {longest:.3g} m, {longest / wave:.2g} wavelengths; keep it below {SAMPLE_EDGE[order] * wave:.3g} m")
    at = linear.nodes[np.unique(faces)] if len(faces) else np.full((1, 3), np.nan)      # nothing in the gas: no comparison with nan holds
    first, last = at.min(axis=0), at.max(axis=0)
    for nodes, axis, largest, second, rim in _sample_pieces(linear, faces, top, travel, normal, point, setup[-1]):
        beside = linear.nodes[linear.tets[gas[np.isin(linear.tets[gas], nodes).any(axis=1)]]]
        edges = np.stack([beside[:, i] - beside[:, j] for i in range(4) for j in range(i)], axis=1)          # (T, 6, 3)
        along = np.broadcast_to(axis, (len(beside), 1, 3))
        if rim is not None:                                                 # a bent bar runs along the edges of its rim: the two nearest ones
            near = cKDTree(rim.mean(axis=1)).query(beside.mean(axis=1), k=min(2, len(rim)))[1].reshape(len(beside), -1)
            along = (rim[:, 1] - rim[:, 0])[near]
            along = along / np.linalg.norm(along, axis=2)[..., None]
        longest = float(np.linalg.norm(edges, axis=2).max(initial=0.0))
        apart = edges[:, None] - np.einsum("tnd,tkd->tkn", edges, along)[..., None] * along[:, :, None]      # (T, K, 6, 3)
        across = float(np.linalg.norm(apart, axis=3).max(axis=2).min(axis=1).max(initial=0.0))
        if longest > SAMPLE_NEXT_EDGE * largest:
            found.append(f"the gas elements at the sample have edges of up to {longest:.3g} m for a sample of {largest:.3g} m; keep them below {SAMPLE_NEXT_EDGE * largest:.3g} m")
        elif across > SAMPLE_NEXT_EDGE * second:
            found.append(f"the gas elements at the sample have edges of up to {across:.3g} m across it, which is {second:.3g} m wide; keep them below "
                         f"{SAMPLE_NEXT_EDGE * second:.3g} m there")
    lower, upper, thickness, sigma, tol = setup
    x, layers = linear.nodes[linear.tets], {}
    low, high = x.min(axis=1), x.max(axis=1)
    for axis, end in np.argwhere(sigma > 0):
        d, texts = thickness[axis, end], []
        there = high[:, axis] > upper[axis] + tol if end else low[:, axis] < lower[axis] - tol
        cells = d / (high - low)[there, axis].max()
        exponent = 2 * sigma[axis, end] * d / (3 * speed)
        gap = float(upper[axis] - last[axis] if end else first[axis] - lower[axis])
        if gap < SAMPLE_GAP * wave * (1 - 1e-6):
            texts.append(f"begins {gap:.3g} m from the sample, {gap / wave:.2g} wavelengths; its near field needs at least {SAMPLE_GAP * wave:.3g} m, "
                         "or the scattering area can be wrong")
        if np.exp(-exponent) > SAMPLE_LAYER_REFLECTION:
            needed = -np.log(SAMPLE_LAYER_REFLECTION) * 3 * speed / (2 * d)
            texts.append(f"returns exp(-2 rate thickness / (3 c)) = {np.exp(-exponent):.2g} of a wave; its pml_absorption_rate has to be at least {needed:.3g} 1/s")
        if cells < SAMPLE_LAYER_CELLS[order] - 1e-6:
            texts.append(f"has a cell of 1/{cells:.2g} of its thickness; no cell may be longer across it than 1/{SAMPLE_LAYER_CELLS[order]}")
        if exponent > SAMPLE_LAYER_STRENGTH[order] * cells * (1 + 1e-6):
            texts.append(f"is too strong for its cells, which send waves back; with these cells its pml_absorption_rate may be "
                         f"{SAMPLE_LAYER_STRENGTH[order] * cells * 3 * speed / (2 * d):.3g} 1/s at most")
        if d < SAMPLE_LAYER_THICKNESS * wave * (1 - 1e-6):
            texts.append(f"is {d / wave:.2g} wavelengths thick; less than {SAMPLE_LAYER_THICKNESS} was never tried")
        for text in texts:
            layers.setdefault(text, []).append("xyz"[axis] + str(end))
    return found + [f"the PML at {', '.join(sides)} {text}" for text, sides in layers.items()]


def _taken(matrix, pressure, omega):
    """(D,) W: the time-averaged power that the gas and absorbers of ``matrix`` = K - omega^2 M take up under the pressures (N, D), since
    ``matrix @ p`` is i omega int v_n q for the outward velocity v_n: -Im(p* . matrix p) / (2 omega)."""
    flux = matrix @ pressure
    return np.sum(pressure.imag * flux.real - pressure.real * flux.imag, axis=0) / (2 * omega)


def _solve_many(matrix, points, rhs):
    """The solutions (N, D) of the symmetric ``matrix`` whose unknowns sit at ``points``, refused when they are not accurate."""
    matrix = matrix.tocsc()
    x = _direct_factor(matrix, points, True).solve(rhs)
    norm = float(abs(matrix).sum(axis=1).max())
    error = float(np.abs(matrix @ x - rhs).max() / (norm * np.abs(x).max() + np.abs(rhs).max()))
    if not error <= SAMPLE_BACKWARD_ERROR:
        raise ValueError(f"the solve is not accurate: its backward error is {error:.1e}, above {SAMPLE_BACKWARD_ERROR:.0e}; no field is returned")
    return x


#: the largest backward error of a solution of ``solve_acoustic_sample_3d``
SAMPLE_BACKWARD_ERROR = 1e-10


def _lowest_modes(k, m, count, shift, points, search=arpack_search):
    """The ``count`` lowest eigenpairs of K x = lambda M x, K semidefinite, searched about ``shift`` < 0 and counted: rooms
    that do not touch share every frequency when they are equal, and one start vector can miss a copy."""
    values, vectors = search(eigsh, k, k=count, M=m, sigma=shift, which="LM",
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
    AcousticCellsWarning when the cells put a frequency up to about 5 % too high.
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
    rooms, label = connected_components(abs(kf) + abs(mf), directed=False)
    try:
        values, vectors = _lowest_modes(kf, mf, int(mode_count), shift, mesh.nodes[free],
                                        **({} if rooms == 1 else {"search": lambda solver, *args, **options: solver(*args, **options)}))
    except ArpackError as exc:
        # one start vector meets the copies of equal rooms one by one, and with many it stops: each room by itself
        if rooms == 1 or not stalled(exc):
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
    note_modes(linear, linear.tets if quad is None else quad.tets, order, rho, c, freq, shapes, _GM5, stacklevel=2)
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
_WINDOWS, _WINDOW_PERIODS = 10, 4     # parts of the record judged on their own where faces absorb, each of at least so many periods
_TAIL = 2e-3                # share of the energy, at the highest frequencies, that cannot reach PHASE_ERROR by itself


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
    way, its mesh_dispersion). The trapezoidal rule gives a wave of angular frequency w the frequency 2 atan(w dt/2)/dt, so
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
        dispersion = mesh_dispersion(linear, corners, order, rho, c, pressure, cells, rule=_GM5)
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
    spring = k_mat @ phi
    for i in range(1, len(times)):
        rhs = keep @ p - spring + 0.5 * (load[i] + load[i - 1]) + constant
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
