# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D frames of straight two-node members: Timoshenko beams and truss bars.

Import this submodule explicitly; docs/packages/galerkin/frame3d.md holds the contract. Linear static analysis
(``solve_frame_3d``), natural frequencies (``solve_frame_modes_3d``), linear buckling (``solve_frame_buckling_3d``),
geometrically nonlinear statics with path following (``solve_frame_3d_nonlinear``: corotational beams and bars,
load control or arc length, critical points) and first-order plastic collapse with elastic–perfectly plastic hinges
at member ends (``solve_frame_plastic_3d``, ``plastic_moments``).

Each node has six unknowns in global axes, (ux, uy, uz, rx, ry, rz) in m and rad. A member's local axes run from its
``start`` node to its ``end`` node: x̂ along the member, ŷ the part of the member's ``orientation`` vector orthogonal
to x̂, ẑ = x̂ × ŷ. A beam is the exact homogeneous solution of the Timoshenko equations (cubic deflection, quadratic
rotation, coupled through Φ = 12 E I/(κ G A L²)): its stiffness is exact, so nodal values are exact for nodal loads
and, with the consistent loads of the same functions, for uniform member loads; it does not lock in shear. Axial
stretching and Saint-Venant torsion are linear. A truss bar carries only axial force. Section forces act on the face
whose outward normal is +x̂, in local axes: normal force N (tension positive), shear forces (Vy, Vz), torsional moment
T and bending moments (My, Mz), moments right-handed about x̂, ŷ, ẑ; the normal stress at a section point (y, z) is
N/A − Mz y/Iz + My z/Iy.

SI units, keyword-only registry names. Text values and JAX or PyTorch values raise TypeError.
"""
from __future__ import annotations

import dataclasses
import math
import warnings
from collections.abc import Mapping
from dataclasses import KW_ONLY, dataclass, field
from types import MappingProxyType

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp

from .core.checks import contains_live
from .core.eigen import RESTARTS, EigenSearchError, arpack_rng, arpack_search
from ._pivot_check import pivots_accepted as _pivots_accepted
from ._public import ResultSurface, refuse_text
from ._pencil3d import Singular, factorize
from ._plate_common import refine
from ._stress_level import stress_level
from ._structural_eigen import lowest_modes
from .core.solve import arpack_inverse, splu

__all__ = ["COMPONENTS", "BUCKLING_ELEMENTS_PER_MEMBER", "Section", "rectangle_section", "circle_section", "tube_section", "i_section",
           "general_section", "Member", "FrameResult", "FrameModesResult", "FrameBucklingResult", "FrameNonlinearResult",
           "FrameCriticalPoint", "FrameNonlinearError", "solve_frame_3d", "solve_frame_modes_3d", "solve_frame_buckling_3d",
           "solve_frame_3d_nonlinear", "plastic_moments", "solve_frame_plastic_3d", "FramePlasticResult",
           "FramePlasticEvent", "FramePlasticMode", "FramePlasticError", "FramePlasticSpanWarning",
           "FramePlasticInteractionWarning"]

#: the six unknowns of a node, in global axes
COMPONENTS = ("ux", "uy", "uz", "rx", "ry", "rz")
#: elements per member (a member from joint to joint, divided into this many beams) that keep the first critical
#: load of solve_frame_3d_nonlinear within 1 % of the converged linear buckling load: measured on columns pinned,
#: clamped-free, clamped-pinned and clamped-clamped and a sway portal (docs/packages/galerkin/frame3d.md,
#: "Elements per member"); the clamped-clamped column needs the most (2.4 % at 3, 0.93 % at 4)
BUCKLING_ELEMENTS_PER_MEMBER = 4
_RELEASABLE = ("ux", "rx", "ry", "rz")
_ENDS = ("start", "end")
_GAUSS_X, _GAUSS_W = np.polynomial.legendre.leggauss(5)       # exact to degree 9 on each member
_PARALLEL = 1e-6
#: a pivot of the Jacobi-scaled stiffness (unit diagonal) at or below this marks a mechanism
_SINGULAR = 1e-12


#: exact types that are neither text nor a JAX or PyTorch array: a value of one of them (or a tuple of them) is
#: accepted at once; every other value, subclasses included (bool, an IntEnum member), takes the full check
_PLAIN_TYPES = frozenset({float, int, np.float64})


def _plain(value) -> bool:
    if value is None or type(value) in _PLAIN_TYPES:
        return True
    return type(value) is tuple and all(type(v) in _PLAIN_TYPES for v in value)


def _check_inputs(name, value):
    if _plain(value):
        return
    refuse_text(name, value)
    inner = list(value.values()) if isinstance(value, Mapping) else [value]
    if any(contains_live(v) for v in inner):
        raise TypeError(f"{name}: galerkin.frame3d takes NumPy or Python numbers (no JAX or PyTorch values)")


def _positive(value, name):
    _check_inputs(name, value)
    v = float(value)
    if not (math.isfinite(v) and v > 0):
        raise ValueError(f"{name} must be a finite number > 0 (got {value!r})")
    return v


def _poisson(value):
    _check_inputs("poisson_ratio", value)
    nu = float(value)
    if not (math.isfinite(nu) and -1.0 < nu < 0.5):
        raise ValueError(f"poisson_ratio must lie in (-1, 0.5) (got {value!r})")
    return nu


# ------------------------------------------------------------------------------------------------- sections

@dataclass(frozen=True)
class Section:
    """A cross-section in its principal centroidal axes (ŷ, ẑ), the shear centre at the centroid.

    cross_section_area A (m^2); second_moment_of_area (Iy, Iz) about ŷ and ẑ (m^4); torsion_constant J (m^4,
    Saint-Venant); shear_correction_factor (κy, κz) for shear along ŷ and ẑ (the shear stiffness is κ G A); points
    (P, 2) section points (y, z) in m where ``FrameResult.normal_stress`` reports by default; kind names the
    constructor; exact names the values that are exact for the shape (the others are approximations, see
    docs/packages/galerkin/frame3d.md)."""
    cross_section_area: float
    second_moment_of_area: tuple
    torsion_constant: float
    shear_correction_factor: tuple
    section_points: np.ndarray = field(repr=False)
    kind: str = "general"
    exact: tuple = ()

    @property
    def polar_moment_of_area(self):
        """Iy + Iz (m^4): the torsional inertia ρ (Iy + Iz) per length uses it; torsion stiffness uses J."""
        return self.second_moment_of_area[0] + self.second_moment_of_area[1]


def general_section(*, cross_section_area, second_moment_of_area, torsion_constant, shear_correction_factor,
                    section_points=None) -> Section:
    """A section from its values: A, (Iy, Iz), J and (κy, κz); section_points (P, 2) (y, z) in m (default: none)."""
    for name, value in (("cross_section_area", cross_section_area), ("second_moment_of_area", second_moment_of_area),
                        ("torsion_constant", torsion_constant), ("shear_correction_factor", shear_correction_factor)):
        _check_inputs(name, value)
    a = _positive(cross_section_area, "cross_section_area")
    i = tuple(_positive(v, "second_moment_of_area") for v in np.asarray(second_moment_of_area, dtype=float).reshape(2))
    j = _positive(torsion_constant, "torsion_constant")
    k = tuple(_positive(v, "shear_correction_factor") for v in
              np.asarray(shear_correction_factor, dtype=float).reshape(2))
    pts = np.zeros((0, 2)) if section_points is None else np.asarray(section_points, dtype=float).reshape(-1, 2)
    if not np.all(np.isfinite(pts)):
        raise ValueError("section_points must be finite (y, z) pairs in m")
    return Section(a, i, j, k, pts, "general", ("cross_section_area", "second_moment_of_area", "torsion_constant",
                                                 "shear_correction_factor"))


def _shaped(section, **dimensions):
    """The section, keeping the constructor's dimensions (m) for ``plastic_moments`` (not a field: a section from
    ``general_section`` or ``dataclasses.replace`` has none)."""
    object.__setattr__(section, "_dimensions", MappingProxyType(dimensions))
    return section


def _rectangle_torsion(long, short):
    """Saint-Venant J of a long x short rectangle (Timoshenko and Goodier, Theory of Elasticity, 3rd ed., §109):
    J = long short^3/3 (1 - 192/pi^5 (short/long) sum_{n odd} tanh(n pi long/(2 short))/n^5), summed until a term
    is below 1e-16 of the sum."""
    total, n = 0.0, 1
    while True:
        term = math.tanh(n * math.pi * long / (2.0 * short)) / n ** 5
        total += term
        if term < 1e-16 * total:
            break
        n += 2
    return long * short ** 3 / 3.0 * (1.0 - 192.0 / math.pi ** 5 * (short / long) * total)


def rectangle_section(*, width, height, poisson_ratio) -> Section:
    """A solid rectangle, width b along ŷ and height h along ẑ. A, Iy = b h^3/12, Iz = h b^3/12 and the Saint-Venant
    J (series) are exact; κ = 10 (1 + ν)/(12 + 11 ν) for both directions is Cowper's (1966) approximation."""
    _check_inputs("width", width)
    _check_inputs("height", height)
    b, h = _positive(width, "width"), _positive(height, "height")
    nu = _poisson(poisson_ratio)
    kappa = 10.0 * (1.0 + nu) / (12.0 + 11.0 * nu)
    pts = np.array([[b / 2, h / 2], [-b / 2, h / 2], [-b / 2, -h / 2], [b / 2, -h / 2]])
    return _shaped(Section(b * h, (b * h ** 3 / 12.0, h * b ** 3 / 12.0), _rectangle_torsion(max(b, h), min(b, h)),
                           (kappa, kappa), pts, "rectangle", ("cross_section_area", "second_moment_of_area",
                                                              "torsion_constant")), width=b, height=h)


def _ring_points(r):
    t = np.arange(8) * (np.pi / 4)
    return np.column_stack([r * np.cos(t), r * np.sin(t)])


def circle_section(*, radius, poisson_ratio) -> Section:
    """A solid circle: A = pi r^2, I = pi r^4/4, J = pi r^4/2 (exact); κ = 6 (1 + ν)/(7 + 6 ν) (Cowper,
    approximate)."""
    r = _positive(radius, "radius")
    nu = _poisson(poisson_ratio)
    kappa = 6.0 * (1.0 + nu) / (7.0 + 6.0 * nu)
    i = math.pi * r ** 4 / 4.0
    return _shaped(Section(math.pi * r ** 2, (i, i), 2.0 * i, (kappa, kappa), _ring_points(r), "circle",
                           ("cross_section_area", "second_moment_of_area", "torsion_constant")), radius=r)


def tube_section(*, tube_outer_radius, tube_inner_radius, poisson_ratio) -> Section:
    """A circular tube: A, I = pi (ro^4 - ri^4)/4 and J = 2 I (exact); κ = 6 (1+ν)(1+m^2)^2/((7+6ν)(1+m^2)^2 +
    (20+12ν) m^2), m = ri/ro (Cowper, approximate)."""
    ro, ri = _positive(tube_outer_radius, "tube_outer_radius"), _positive(tube_inner_radius, "tube_inner_radius")
    if not ri < ro:
        raise ValueError(f"tube_inner_radius must be smaller than tube_outer_radius (got {ri!r} >= {ro!r})")
    nu = _poisson(poisson_ratio)
    m2 = (ri / ro) ** 2
    kappa = 6.0 * (1.0 + nu) * (1.0 + m2) ** 2 / ((7.0 + 6.0 * nu) * (1.0 + m2) ** 2 + (20.0 + 12.0 * nu) * m2)
    i = math.pi * (ro ** 4 - ri ** 4) / 4.0
    return _shaped(Section(math.pi * (ro ** 2 - ri ** 2), (i, i), 2.0 * i, (kappa, kappa), _ring_points(ro), "tube",
                           ("cross_section_area", "second_moment_of_area", "torsion_constant")),
                   tube_outer_radius=ro, tube_inner_radius=ri)


def i_section(*, height, flange_width, flange_thickness, web_thickness, poisson_ratio) -> Section:
    """A doubly symmetric I (no fillets): overall height h along ẑ (the web), flanges b x tf along ŷ, web tw.

    A, Iy (strong axis, about ŷ) and Iz are exact for the three rectangles. J = (2 b tf^3 + (h - 2 tf) tw^3)/3 is the
    thin-walled approximation (Young and Budynas, Roark's 7th ed., Table 10.7). κz (shear along the web) is Cowper's
    (1966) thin-walled I formula with m = 2 b tf/(d tw), n = b/d, d = h - tf the distance between the flange
    mid-planes; κy (shear along the flanges) is 5/6 of the flange area over A. Both are approximations."""
    h = _positive(height, "height")
    b = _positive(flange_width, "flange_width")
    tf = _positive(flange_thickness, "flange_thickness")
    tw = _positive(web_thickness, "web_thickness")
    nu = _poisson(poisson_ratio)
    if not 2.0 * tf < h:
        raise ValueError("an I-section needs 2 flange_thickness < height")
    if not tw <= b:
        raise ValueError("an I-section needs web_thickness <= flange_width")
    hw = h - 2.0 * tf
    area = 2.0 * b * tf + hw * tw
    iy = (b * h ** 3 - (b - tw) * hw ** 3) / 12.0
    iz = (2.0 * tf * b ** 3 + hw * tw ** 3) / 12.0
    j = (2.0 * b * tf ** 3 + hw * tw ** 3) / 3.0
    d = h - tf
    m, n = 2.0 * b * tf / (d * tw), b / d
    kz = 10.0 * (1.0 + nu) * (1.0 + 3.0 * m) ** 2 / (
        (12.0 + 72.0 * m + 150.0 * m ** 2 + 90.0 * m ** 3) + nu * (11.0 + 66.0 * m + 135.0 * m ** 2 + 90.0 * m ** 3)
        + 10.0 * n ** 2 * ((3.0 + nu) * m + 3.0 * m ** 2))
    ky = (5.0 / 6.0) * 2.0 * b * tf / area
    pts = np.array([[b / 2, h / 2], [-b / 2, h / 2], [-b / 2, -h / 2], [b / 2, -h / 2]])
    return _shaped(Section(area, (iy, iz), j, (ky, kz), pts, "i", ("cross_section_area", "second_moment_of_area")),
                   height=h, flange_width=b, flange_thickness=tf, web_thickness=tw)


# -------------------------------------------------------------------------------------------------- members

@dataclass(frozen=True)
class Member:
    """A straight member from node ``start`` to node ``end``.

    section: a ``Section``; youngs_modulus E and shear_modulus G (Pa); mass_density ρ (kg/m^3, needed for modes);
    linear_expansion_coefficient α (1/K, needed for temperature loads); orientation (3,) a vector that sets ŷ
    (required for a beam, ignored for a truss bar); released: pairs (component, end), component one of ux, rx, ry,
    rz (local axes) and end "start" or "end", a hinge or a sliding end; kind "beam" or "truss"."""
    start: int
    end: int
    _: KW_ONLY
    section: Section
    youngs_modulus: float
    shear_modulus: float = None
    mass_density: float = None
    linear_expansion_coefficient: float = None
    orientation: tuple = None
    released: tuple = ()
    kind: str = "beam"

    def __post_init__(self):
        for name in ("youngs_modulus", "shear_modulus", "mass_density", "linear_expansion_coefficient", "orientation"):
            _check_inputs(name, getattr(self, name))


def _rotation(xi, xj, member, index):
    d = np.asarray(xj, float) - np.asarray(xi, float)
    length = float(np.linalg.norm(d))
    if not length > 0:
        raise ValueError(f"member {index}: zero length (nodes {member.start} and {member.end} coincide)")
    ex = d / length
    if member.kind == "truss":
        trial = np.eye(3)[int(np.argmin(np.abs(ex)))]
    else:
        if member.orientation is None:
            raise ValueError(f"member {index}: a beam needs an orientation vector (it sets the local y axis)")
        trial = np.asarray(member.orientation, dtype=float).reshape(3)
        if not np.all(np.isfinite(trial)):
            raise ValueError(f"member {index}: orientation must be finite")
        if np.linalg.norm(_cross(trial, ex)) < _PARALLEL * np.linalg.norm(trial):
            raise ValueError(f"member {index}: orientation is parallel to the member; give a vector across it")
    ey = trial - (trial @ ex) * ex
    ey /= np.linalg.norm(ey)
    ez = _cross(ex, ey)
    return np.array([ex, ey, ez]), length


def _cross(a, b):
    """a × b of two (3,) vectors, as np.cross computes it, without its per-call overhead."""
    return np.array([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])


def member_axes(nodes, members):
    """(M, 3, 3) local axes of each member, rows x̂, ŷ, ẑ in global axes, exactly as the solves use them (and as
    ``FrameResult.frame`` reports them): x̂ from start to end, ŷ from ``orientation`` (beams), ẑ = x̂ × ŷ. A line
    force q_local in local axes is R.T @ q_local in global axes. Refuses as the solves refuse."""
    _check_inputs("nodes", nodes)
    x = np.asarray(nodes, dtype=float)
    if x.ndim != 2 or x.shape[1] != 3 or len(x) < 2 or not np.all(np.isfinite(x)):
        raise ValueError("nodes must be a finite (N, 3) array in m, N >= 2")
    out = []
    for i, mbr in enumerate(members):
        if not isinstance(mbr, Member):
            raise TypeError(f"member {i}: expected a galerkin.frame3d.Member")
        for end in (mbr.start, mbr.end):
            if not (isinstance(end, (int, np.integer)) and 0 <= end < len(x)):
                raise ValueError(f"member {i}: node index {end!r} is out of range 0..{len(x) - 1}")
        if mbr.start == mbr.end:
            raise ValueError(f"member {i}: zero length (start and end are the same node)")
        out.append(_rotation(x[mbr.start], x[mbr.end], mbr, i)[0])
    if not out:
        raise ValueError("a frame needs at least one member")
    return np.array(out)


@dataclass
class _Props:
    ea: float
    ga: tuple
    gj: float
    ei: tuple          # (EIy, EIz)
    rho_a: float
    rho_i: tuple       # (ρIy, ρIz)
    rho_ip: float
    alpha: float
    area: float
    ip: float
    beam: bool


def _props(member, index, need_mass, need_alpha):
    if not isinstance(member, Member):
        raise TypeError(f"member {index}: expected a galerkin.frame3d.Member")
    if member.kind not in ("beam", "truss"):
        raise ValueError(f"member {index}: kind must be 'beam' or 'truss' (got {member.kind!r})")
    if not isinstance(member.section, Section):
        raise TypeError(f"member {index}: section must be a galerkin.frame3d.Section")
    for name in ("youngs_modulus", "shear_modulus", "mass_density", "linear_expansion_coefficient"):
        _check_inputs(name, getattr(member, name))
    sec = member.section
    e = _positive(member.youngs_modulus, "youngs_modulus")
    beam = member.kind == "beam"
    if beam:
        if member.shear_modulus is None:
            raise ValueError(f"member {index}: a beam needs shear_modulus")
        g = _positive(member.shear_modulus, "shear_modulus")
    else:
        g = 0.0
        if member.released:
            raise ValueError(f"member {index}: a truss bar takes no releases (it is pin-jointed already)")
    rho = None
    if need_mass:
        if member.mass_density is None:
            raise ValueError(f"member {index}: natural frequencies need mass_density")
        rho = _positive(member.mass_density, "mass_density")
    alpha = 0.0
    if need_alpha:
        if member.linear_expansion_coefficient is None:
            raise ValueError(f"member {index}: a temperature load needs linear_expansion_coefficient")
        _check_inputs("linear_expansion_coefficient", member.linear_expansion_coefficient)
        alpha = float(member.linear_expansion_coefficient)
        if not math.isfinite(alpha):
            raise ValueError("linear_expansion_coefficient must be finite")
    a = sec.cross_section_area
    iy, iz = sec.second_moment_of_area
    ky, kz = sec.shear_correction_factor
    r = 0.0 if rho is None else rho
    return _Props(e * a, (ky * g * a, kz * g * a), g * sec.torsion_constant, (e * iy, e * iz), r * a,
                  (r * iy, r * iz), r * sec.polar_moment_of_area, alpha, a, sec.polar_moment_of_area, beam)


def _releases(member, index):
    out = set()
    for item in member.released:
        if not (isinstance(item, tuple) and len(item) == 2):
            raise ValueError(f"member {index}: a release is a pair (component, end), e.g. ('rz', 'end')")
        comp, end = item
        if comp not in _RELEASABLE:
            raise ValueError(f"member {index}: release component {comp!r} is not one of {_RELEASABLE}")
        if end not in _ENDS:
            raise ValueError(f"member {index}: release end {end!r} is not 'start' or 'end'")
        out.add((comp, end))
    if {("rx", "start"), ("rx", "end")} <= out:
        raise ValueError(f"member {index}: rx released at both ends leaves the member free to twist (a mechanism)")
    if {("ux", "start"), ("ux", "end")} <= out:
        raise ValueError(f"member {index}: ux released at both ends leaves the member free to slide (a mechanism)")
    return out


# ------------------------------------------------------------------------------------- element matrices

class _Plane:
    """One bending plane of a Timoshenko beam on [0, L], variables (v, θ) with θ = v' - γ (θ = rz in the x-y
    plane; θ = -ry in the x-z plane). The four functions span the exact homogeneous solution: v cubic and
    θ = v' + g v''', g = EI/(κ G A)."""

    def __init__(self, length, ei, kga):
        self.L = length
        self.g = 0.0 if kga == 0 else ei / kga
        L, g = length, self.g
        # rows: v(0), θ(0), v(L), θ(L) of the basis 1, ξ, ξ^2, ξ^3 (ξ = x/L)
        c = np.array([[1.0, 0.0, 0.0, 0.0],
                      [0.0, 1.0 / L, 0.0, 6.0 * g / L ** 3],
                      [1.0, 1.0, 1.0, 1.0],
                      [0.0, 1.0 / L, 2.0 / L, 3.0 / L + 6.0 * g / L ** 3]])
        self.a = np.linalg.solve(c, np.eye(4))           # basis coefficients of the four nodal functions

    def rows(self, xi):
        L, g = self.L, self.g
        xi = np.asarray(xi, float)
        o, z = np.ones_like(xi), np.zeros_like(xi)
        v = np.stack([o, xi, xi ** 2, xi ** 3], -1)
        dv = np.stack([z, o, 2 * xi, 3 * xi ** 2], -1) / L
        th = dv + np.stack([z, z, z, 6.0 * g / L ** 3 * o], -1)
        dth = np.stack([z, z, 2 * o, 6 * xi], -1) / L ** 2
        gamma = dv - th
        return v @ self.a, dv @ self.a, th @ self.a, dth @ self.a, gamma @ self.a

    def matrices(self, ei, kga, rho_a, rho_i):
        L = self.L
        xi = (_GAUSS_X + 1.0) / 2.0
        w = _GAUSS_W * L / 2.0
        v, dv, th, dth, gam = self.rows(xi)
        k = ei * np.einsum("q,qa,qb->ab", w, dth, dth) + kga * np.einsum("q,qa,qb->ab", w, gam, gam)
        m = rho_a * np.einsum("q,qa,qb->ab", w, v, v) + rho_i * np.einsum("q,qa,qb->ab", w, th, th)
        return k, m, v, dv, dth, w, xi

    def load_rows(self):
        """∫ v and ∫ θ' of the four nodal functions (5-point Gauss), cached: the consistent loads of a uniform line
        force and of a thermal curvature."""
        if not hasattr(self, "_load_rows"):
            xi = (_GAUSS_X + 1.0) / 2.0
            w = _GAUSS_W * self.L / 2.0
            v, _, _, dth, _ = self.rows(xi)
            self._load_rows = (w @ v, w @ dth)
        return self._load_rows

    def geometric(self, n_at_gauss):
        L = self.L
        xi = (_GAUSS_X + 1.0) / 2.0
        w = _GAUSS_W * L / 2.0
        _, dv, _, _, _ = self.rows(xi)
        return np.einsum("q,q,qa,qb->ab", w, n_at_gauss, dv, dv)


#: local DOF indices of the two bending planes: (v_i, θ_i, v_j, θ_j) with their signs (θ = -ry in x-z)
_XY = (np.array([1, 5, 7, 11]), np.array([1.0, 1.0, 1.0, 1.0]))
_XZ = (np.array([2, 4, 8, 10]), np.array([1.0, -1.0, 1.0, -1.0]))
_AX = np.array([0, 6])
_TO = np.array([3, 9])


def _place(big, idx, sign, small):
    s = sign[:, None] * small * sign[None, :]
    big[np.ix_(idx, idx)] += s


def _element(p, length, need_mass):
    """Local 12 x 12 stiffness and mass of a member (DOFs u_i, r_i, u_j, r_j in local axes)."""
    k = np.zeros((12, 12))
    m = np.zeros((12, 12))
    bar = np.array([[1.0, -1.0], [-1.0, 1.0]])
    lin = length / 6.0 * np.array([[2.0, 1.0], [1.0, 2.0]])
    k[np.ix_(_AX, _AX)] += p.ea / length * bar
    if need_mass:
        m[np.ix_(_AX, _AX)] += p.rho_a * lin
    planes = []
    if p.beam:
        k[np.ix_(_TO, _TO)] += p.gj / length * bar
        if need_mass:
            m[np.ix_(_TO, _TO)] += p.rho_ip * lin
        for (idx, sign), ei, kga, rho_i in ((_XY, p.ei[1], p.ga[0], p.rho_i[1]), (_XZ, p.ei[0], p.ga[1], p.rho_i[0])):
            plane = _Plane(length, ei, kga)
            kp, mp, *_ = plane.matrices(ei, kga, p.rho_a, rho_i)
            _place(k, idx, sign, kp)
            if need_mass:
                _place(m, idx, sign, mp)
            planes.append((idx, sign, plane, ei))
    elif need_mass:
        for c in (1, 2):
            m[np.ix_([c, c + 6], [c, c + 6])] += p.rho_a * lin
    return k, m, planes


def _element_loads(p, length, planes, q_local, d_t, grad):
    """Consistent local load vector of a uniform line force q_local (3,), a uniform temperature change d_t and the
    gradients grad = (dT/dy, dT/dz)."""
    f = np.zeros(12)
    f[_AX] += q_local[0] * length / 2.0
    f[_AX] += p.ea * p.alpha * d_t * np.array([-1.0, 1.0])
    if p.beam:
        # thermal curvatures: θ' target in each plane (x-y: kz = -α dT/dy; x-z with θ = -ry: θ' = -α dT/dz)
        targets = (-p.alpha * grad[0], -p.alpha * grad[1])
        for (idx, sign, plane, ei), q, c in zip(planes, (q_local[1], q_local[2]), targets):
            wv, wdth = plane.load_rows()
            fp = q * wv + ei * c * wdth
            f[idx] += sign * fp
    return f


def _segment_rule(a, b):
    """Gauss points (m) and weights of [a, b] (5 points: exact for the cubic shape functions times a linear load)."""
    x = a + (b - a) * (_GAUSS_X + 1.0) / 2.0
    return x, _GAUSS_W * (b - a) / 2.0


def _extra_loads(p, length, planes, extra):
    """Consistent local load vector (12,) of the loads inside a member (local axes): point forces and moments and
    linear segment loads, from the element's own shape functions (exact homogeneous solutions, so nodal values stay
    exact). Axial and torsional parts use the linear functions."""
    f = np.zeros(12)

    def lin(x):
        x = np.atleast_1d(np.asarray(x, float))
        return np.stack([1.0 - x / length, x / length], -1)

    for a, F in extra["points"]:
        f[_AX] += F[0] * lin(a)[0]
    for a, C in extra["moments"]:
        f[_TO] += C[0] * lin(a)[0]
    for a, b, qa, qb in extra["segments"]:
        x, w = _segment_rule(a, b)
        q0 = qa[0] + (qb[0] - qa[0]) * (x - a) / (b - a)
        f[_AX] += (w * q0) @ lin(x)
    if p.beam:
        # x-y plane: transverse y, moment about z (θ = rz); x-z plane: transverse z, moment about y (θ = -ry)
        for (idx, sign, plane, _), comp, mcomp, msign in zip(planes, (1, 2), (2, 1), (1.0, -1.0)):
            fp = np.zeros(4)
            for a, F in extra["points"]:
                v, _, th, _, _ = plane.rows(np.array([a / length]))
                fp += F[comp] * v[0]
            for a, C in extra["moments"]:
                v, _, th, _, _ = plane.rows(np.array([a / length]))
                fp += msign * C[mcomp] * th[0]
            for a, b, qa, qb in extra["segments"]:
                x, w = _segment_rule(a, b)
                qx = qa[comp] + (qb[comp] - qa[comp]) * (x - a) / (b - a)
                v, _, _, _, _ = plane.rows(x / length)
                fp += (w * qx) @ v
            f[idx] += sign * fp
    return f


def _section(fe, q, extra, s):
    """Section forces (6, len(s)) of ``_internal`` plus the loads inside the member. At a point load's position the
    value after the load (towards the end) is returned: a load at a acts on every cut s >= a."""
    out = _internal(fe, q, s)
    if extra is None:
        return out
    s = np.asarray(s, float)
    zero = np.zeros_like(s)
    for a, F in extra["points"]:
        on = (s >= a).astype(float)
        out[0:3] -= F[:, None] * on[None, :]
        out[4] += (a - s) * F[2] * on
        out[5] -= (a - s) * F[1] * on
    for a, C in extra["moments"]:
        on = (s >= a).astype(float)
        out[3:6] -= C[:, None] * on[None, :]
    for a, b, qa, qb in extra["segments"]:
        d = np.clip(np.minimum(s, b) - a, 0.0, None)
        r = s - a
        beta = (qb - qa) / (b - a)
        i0 = qa[:, None] * d + beta[:, None] * d ** 2 / 2.0
        i1 = qa[:, None] * d ** 2 / 2.0 + beta[:, None] * d ** 3 / 3.0 - r * i0
        out[0:3] -= i0
        out[4] += i1[2] + zero
        out[5] -= i1[1]
    return out


def _pieces(breaks):
    """Gauss points and weights over [0, L] split at the breaks (each piece smooth)."""
    xs, ws = [], []
    for a, b in zip(breaks[:-1], breaks[1:]):
        if b > a:
            x, w = _segment_rule(a, b)
            xs.append(x)
            ws.append(w)
    return np.concatenate(xs), np.concatenate(ws)


# ---------------------------------------------------------------------------------------------- the model

class _Model:
    def __init__(self, nodes, members, need_mass=False, need_alpha=False):
        _check_inputs("nodes", nodes)
        x = np.asarray(nodes, dtype=float)
        if x.ndim != 2 or x.shape[1] != 3 or len(x) < 2 or not np.all(np.isfinite(x)):
            raise ValueError("nodes must be a finite (N, 3) array in m, N >= 2")
        members = list(members)
        if not members:
            raise ValueError("a frame needs at least one member")
        self.x, self.members = x, members
        n = len(x)
        used = np.zeros(n, bool)
        rot = np.zeros(n, bool)
        self.frames, self.lengths, self.props, self.rel = [], [], [], []
        for i, mbr in enumerate(members):
            if not isinstance(mbr, Member):
                raise TypeError(f"member {i}: expected a galerkin.frame3d.Member")
            for end in (mbr.start, mbr.end):
                if not (isinstance(end, (int, np.integer)) and 0 <= end < n):
                    raise ValueError(f"member {i}: node index {end!r} is out of range 0..{n - 1}")
            if mbr.start == mbr.end:
                raise ValueError(f"member {i}: zero length (start and end are the same node)")
            pr = _props(mbr, i, need_mass, need_alpha)
            r, length = _rotation(x[mbr.start], x[mbr.end], mbr, i)
            self.frames.append(r)
            self.lengths.append(length)
            self.props.append(pr)
            self.rel.append(_releases(mbr, i))
            used[[mbr.start, mbr.end]] = True
            if pr.beam:
                rot[[mbr.start, mbr.end]] = True
        if not used.all():
            raise ValueError(f"nodes {np.flatnonzero(~used).tolist()} belong to no member")
        self.n = n
        # global DOFs: 3 translations per node, 3 rotations per node touched by a beam, then private release DOFs
        self.dof = -np.ones((n, 6), int)
        count = 0
        for a in range(n):
            for c in range(6):
                if c < 3 or rot[a]:
                    self.dof[a, c] = count
                    count += 1
        self.private = []
        self.maps = []
        self.local = []
        for i, mbr in enumerate(members):
            rmat = self.frames[i]
            rows, cols, vals = [], [], []
            for e_index, (node, end) in enumerate(((mbr.start, "start"), (mbr.end, "end"))):
                for blk in range(2):                                   # translations, rotations
                    gd = self.dof[node, 3 * blk:3 * blk + 3]
                    for lc in range(3):
                        local = 6 * e_index + 3 * blk + lc
                        name = COMPONENTS[3 * blk + lc]
                        if (name, end) in self.rel[i]:
                            rows.append(local)
                            cols.append(count)
                            vals.append(1.0)
                            self.private.append((i, name, end))
                            count += 1
                            continue
                        if gd[0] < 0:
                            continue
                        for gc in range(3):
                            rows.append(local)
                            cols.append(gd[gc])
                            vals.append(rmat[lc, gc])
            rows, cols, vals = np.array(rows, int), np.array(cols, int), np.array(vals)
            self.maps.append((rows, cols, vals))
            ucols, where = np.unique(cols, return_inverse=True)
            dense = np.zeros((12, len(ucols)))
            np.add.at(dense, (rows, where), vals)
            self.local.append((ucols, dense))                 # local u_e = dense @ u[ucols]
        self.size = count
        cache = {}
        self.elements = []
        for p, length in zip(self.props, self.lengths):       # identical members share their element matrices
            key = (dataclasses.astuple(p), length, need_mass)
            if key not in cache:
                cache[key] = _element(p, length, need_mass)
            self.elements.append(cache[key])

    def gather(self, i):
        rows, cols, vals = self.maps[i]
        return sp.csr_matrix((vals, (rows, cols)), shape=(12, self.size))

    def to_local(self, i, u):
        """The member's local end values (12,) or (12, k) of the global vector(s) u."""
        ucols, dense = self.local[i]
        return dense @ u[ucols]

    def add_global(self, f, i, fl):
        """f += T_iᵀ fl, in place."""
        ucols, dense = self.local[i]
        np.add.at(f, ucols, dense.T @ fl)

    def assemble_local(self, matrices):
        """Σ T_iᵀ k_i T_i of local 12 x 12 matrices (one per member, or None), built once from COO triplets."""
        rows, cols, vals = [], [], []
        for (ucols, dense), k in zip(self.local, matrices):
            if k is None:
                continue
            g = dense.T @ k @ dense
            rows.append(np.repeat(ucols, len(ucols)))
            cols.append(np.tile(ucols, len(ucols)))
            vals.append(g.ravel())
        if not rows:
            return sp.csr_matrix((self.size, self.size))
        out = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                            shape=(self.size, self.size)).tocsr()
        out.eliminate_zeros()        # the pattern of the nonzero couplings only, as a per-member sparse sum gives it
        return out

    def assemble(self, which):
        return self.assemble_local([e[which] for e in self.elements])


def _node_vectors(mapping, n, name, width=3):
    out = np.zeros((n, width))
    if mapping is None:
        return out
    _check_inputs(name, mapping)
    if not isinstance(mapping, Mapping):
        raise ValueError(f"{name} must map node indices to ({width},) vectors")
    for node, value in mapping.items():
        if not (isinstance(node, (int, np.integer)) and 0 <= node < n):
            raise ValueError(f"{name}: node index {node!r} is out of range 0..{n - 1}")
        v = np.asarray(value, dtype=float).reshape(width)
        if not np.all(np.isfinite(v)):
            raise ValueError(f"{name}: node {node}: values must be finite")
        out[node] += v
    return out


def _member_values(mapping, count, name, width):
    out = np.zeros((count, width))
    if mapping is None:
        return out
    _check_inputs(name, mapping)
    if not isinstance(mapping, Mapping):
        raise ValueError(f"{name} must map member indices to values")
    for idx, value in mapping.items():
        if not (isinstance(idx, (int, np.integer)) and 0 <= idx < count):
            raise ValueError(f"{name}: member index {idx!r} is out of range 0..{count - 1}")
        v = np.asarray(value, dtype=float).reshape(width)
        if not np.all(np.isfinite(v)):
            raise ValueError(f"{name}: member {idx}: values must be finite")
        out[idx] += v
    return out


def _held(held, n):
    out = np.zeros((n, 6), bool)
    if held is None:
        return out
    if not isinstance(held, Mapping):
        raise ValueError("held must map node indices to 'clamped', 'pinned' or component names")
    for node, comps in held.items():
        if not (isinstance(node, (int, np.integer)) and 0 <= node < n):
            raise ValueError(f"held: node index {node!r} is out of range 0..{n - 1}")
        if comps == "clamped":
            comps = COMPONENTS
        elif comps == "pinned":
            comps = COMPONENTS[:3]
        elif isinstance(comps, str):
            comps = (comps,)
        for c in comps:
            if c not in COMPONENTS:
                raise ValueError(f"held: node {node}: component {c!r} is not one of {COMPONENTS}")
            out[node, COMPONENTS.index(c)] = True
    return out


def _prescribed(prescribed, n, held):
    vals = {}
    if prescribed is None:
        return vals
    _check_inputs("prescribed", prescribed)
    if not isinstance(prescribed, Mapping):
        raise ValueError("prescribed must map node indices to {component: value}")
    for node, comps in prescribed.items():
        if not (isinstance(node, (int, np.integer)) and 0 <= node < n):
            raise ValueError(f"prescribed: node index {node!r} is out of range 0..{n - 1}")
        if not isinstance(comps, Mapping):
            raise ValueError(f"prescribed: node {node}: give {{component: value}} (m or rad)")
        for c, v in comps.items():
            _check_inputs("prescribed", v)
            if c not in COMPONENTS:
                raise ValueError(f"prescribed: node {node}: component {c!r} is not one of {COMPONENTS}")
            if held[node, COMPONENTS.index(c)]:
                raise ValueError(f"node {node}: component {c!r} is both held and prescribed")
            v = float(v)
            if not math.isfinite(v):
                raise ValueError(f"prescribed: node {node}: {c} must be finite")
            vals[(node, COMPONENTS.index(c))] = v
    return vals


def _member_list(mapping, count, name):
    """{member: [entries]} checked for member indices; entries as given."""
    if mapping is None:
        return {}
    _check_inputs(name, mapping)
    if not isinstance(mapping, Mapping):
        raise ValueError(f"{name} must map member indices to lists of loads")
    out = {}
    for idx, items in mapping.items():
        if not (isinstance(idx, (int, np.integer)) and 0 <= idx < count):
            raise ValueError(f"{name}: member index {idx!r} is out of range 0..{count - 1}")
        if isinstance(items, (str, bytes)) or not hasattr(items, "__iter__"):
            raise ValueError(f"{name}: member {idx}: give a list of loads")
        out[int(idx)] = list(items)
    return out


def _vector3(value, name, idx):
    v = np.asarray(value, dtype=float).reshape(3)
    if not np.all(np.isfinite(v)):
        raise ValueError(f"{name}: member {idx}: values must be finite")
    return v


def _distance(value, name, idx, length, closed=False):
    _check_inputs(name, value)
    a = float(value)
    inside = (0.0 <= a <= length) if closed else (0.0 < a < length)
    if not (math.isfinite(a) and inside):
        where = "within [0, L]" if closed else "strictly inside the member (0 < a < L); put a load at an end on the node"
        raise ValueError(f"member {idx}: {name} position {a!r} m must lie {where} (L = {length:.9g} m)")
    return a


class _Loads:
    def __init__(self, model, force, moment, line_force_density, line_force_axes, temperature_change,
                 temperature_gradient, line_loads=None, point_forces=None, point_moments=None,
                 member_load_axes="global"):
        if line_force_axes not in ("global", "local"):
            raise ValueError(f"line_force_axes must be 'global' or 'local' (got {line_force_axes!r})")
        if member_load_axes not in ("global", "local"):
            raise ValueError(f"member_load_axes must be 'global' or 'local' (got {member_load_axes!r})")
        n, m = model.n, len(model.members)
        self.force = _node_vectors(force, n, "force")
        self.moment = _node_vectors(moment, n, "moment")
        # a (2, 3) line_force_density is a linear load from its start value to its end value: a segment [0, L]
        linear = {}
        if line_force_density is not None and isinstance(line_force_density, Mapping):
            _check_inputs("line_force_density", line_force_density)
            uniform = {}
            for idx, value in line_force_density.items():
                if np.asarray(value, dtype=float).shape == (2, 3):
                    linear[idx] = np.asarray(value, dtype=float)
                else:
                    uniform[idx] = value
            line_force_density = uniform
        q = _member_values(line_force_density, m, "line_force_density", 3)
        self.q_local = np.array([model.frames[i] @ q[i] if line_force_axes == "global" else q[i] for i in range(m)])
        self.q_global = np.array([q[i] if line_force_axes == "global" else model.frames[i].T @ q[i] for i in range(m)])
        self.d_t = _member_values(temperature_change, m, "temperature_change", 1)[:, 0]
        self.grad = _member_values(temperature_gradient, m, "temperature_gradient", 2)
        # loads inside members, in local axes: points [(a, F)], moments [(a, C)], segments [(a, b, q_a, q_b)]
        self.extra = [{"points": [], "moments": [], "segments": []} for _ in range(m)]

        def local(i, v, axes):
            return model.frames[i] @ v if axes == "global" else v

        for idx, value in linear.items():
            if not (isinstance(idx, (int, np.integer)) and 0 <= idx < m):
                raise ValueError(f"line_force_density: member index {idx!r} is out of range 0..{m - 1}")
            if not np.all(np.isfinite(value)):
                raise ValueError(f"line_force_density: member {idx}: values must be finite")
            self.extra[idx]["segments"].append((0.0, model.lengths[idx], local(idx, value[0], line_force_axes),
                                                local(idx, value[1], line_force_axes)))
        for idx, items in _member_list(line_loads, m, "line_loads").items():
            for item in items:
                if len(item) != 4:
                    raise ValueError(f"line_loads: member {idx}: a segment is (a, b, q_a (3,), q_b (3,))")
                a = _distance(item[0], "line_loads", idx, model.lengths[idx], closed=True)
                b = _distance(item[1], "line_loads", idx, model.lengths[idx], closed=True)
                if not a < b:
                    raise ValueError(f"member {idx}: a line load segment needs a < b (got {a!r}, {b!r})")
                self.extra[idx]["segments"].append((a, b, local(idx, _vector3(item[2], "line_loads", idx),
                                                                member_load_axes),
                                                    local(idx, _vector3(item[3], "line_loads", idx), member_load_axes)))
        for key, name in (("points", "point_forces"), ("moments", "point_moments")):
            source = point_forces if key == "points" else point_moments
            for idx, items in _member_list(source, m, name).items():
                for item in items:
                    if len(item) != 2:
                        raise ValueError(f"{name}: member {idx}: a point load is (a, (3,) vector)")
                    a = _distance(item[0], name, idx, model.lengths[idx])
                    self.extra[idx][key].append((a, local(idx, _vector3(item[1], name, idx), member_load_axes)))
        for i, p in enumerate(model.props):
            e = self.extra[i]
            if not p.beam and (any(np.any(v[1:] != 0) for _, v in e["points"])
                               or any(np.any(qa[1:] != 0) or np.any(qb[1:] != 0) for _, _, qa, qb in e["segments"])):
                raise ValueError(f"member {i}: a truss bar takes no transverse load inside it (only along its axis)")
            if not p.beam and e["moments"]:
                raise ValueError(f"member {i}: a truss bar takes no moment inside it (it has no rotations)")
        self.has_extra = [bool(e["points"] or e["moments"] or e["segments"]) for e in self.extra]
        for i, p in enumerate(model.props):
            if not p.beam and np.any(self.q_local[i, 1:] != 0):
                raise ValueError(f"member {i}: a truss bar takes no transverse line force (only along its axis)")
            if not p.beam and np.any(self.grad[i] != 0):
                raise ValueError(f"member {i}: a truss bar takes no temperature gradient")
        for a in range(n):
            if np.any(self.moment[a] != 0) and model.dof[a, 3] < 0:
                raise ValueError(f"node {a}: a moment on a node that only truss bars meet (it has no rotations)")

    @property
    def thermal(self):
        return bool(np.any(self.d_t != 0) or np.any(self.grad != 0))

    def member_vector(self, model, i):
        """The member's local load vector (12,): uniform loads and temperatures, then the loads inside it."""
        fl = _element_loads(model.props[i], model.lengths[i], model.elements[i][2], self.q_local[i], self.d_t[i],
                            self.grad[i])
        if self.has_extra[i]:
            fl = fl + _extra_loads(model.props[i], model.lengths[i], model.elements[i][2], self.extra[i])
        return fl

    def turning(self, model, i):
        """``(A, steady)``: the member's load vector is A · Q + steady after its frame has turned by Q (3 x 3, flattened
        row by row; the unit matrix here) from the frame it was given in, the loads keeping their directions."""
        p, length, planes, extra = model.props[i], model.lengths[i], model.elements[i][2], self.extra[i]
        zero, out = np.zeros(3), np.zeros((12, 9))
        steady = _element_loads(p, length, planes, zero, self.d_t[i], self.grad[i])
        for r in range(3):
            if np.any(self.q_local[i]):
                unit = _element_loads(p, length, planes, np.eye(3)[r], 0.0, (0.0, 0.0))
                out[:, 3 * r:3 * r + 3] += np.outer(unit, self.q_local[i])
            for c in range(3) if self.has_extra[i] else ():
                def turn(v, r=r, c=c):
                    return np.eye(3)[r] * v[c]
                out[:, 3 * r + c] += _extra_loads(p, length, planes, {
                    "points": [(a, turn(v)) for a, v in extra["points"]],
                    "moments": [(a, turn(v)) for a, v in extra["moments"]],
                    "segments": [(a, b, turn(v), turn(w)) for a, b, v, w in extra["segments"]]})
        return out, steady

    def breaks(self, model, i):
        """The member's piece ends: 0, L and every load position and segment end inside it, sorted."""
        e = self.extra[i]
        pts = {0.0, model.lengths[i]}
        pts.update(a for a, _ in e["points"])
        pts.update(a for a, _ in e["moments"])
        for a, b, _, _ in e["segments"]:
            pts.update((a, b))
        return np.array(sorted(pts))

    def vector(self, model):
        f = np.zeros(model.size)
        for a in range(model.n):
            f[model.dof[a, :3]] += self.force[a]
            if model.dof[a, 3] >= 0:
                f[model.dof[a, 3:]] += self.moment[a]
        for i in range(len(model.members)):
            fl = self.member_vector(model, i)
            if np.any(fl):
                model.add_global(f, i, fl)
        return f


def _constraints(model, held, prescribed):
    fixed = np.zeros(model.size, bool)
    value = np.zeros(model.size)
    for a in range(model.n):
        for c in range(6):
            d = model.dof[a, c]
            if held[a, c]:
                if d >= 0:
                    fixed[d] = True
            if (a, c) in prescribed:
                if d < 0:
                    if prescribed[(a, c)] != 0:
                        raise ValueError(f"node {a}: {COMPONENTS[c]} prescribed on a node without rotations "
                                         "(only truss bars meet there)")
                    continue
                fixed[d] = True
                value[d] = prescribed[(a, c)]
    return fixed, value


def _drop_idle(k, fixed, f):
    """Free DOFs with no stiffness at all (a rotation that every member meeting a node releases) are dropped when
    nothing loads them."""
    diag = np.abs(k.diagonal())
    idle = (~fixed) & (diag == 0)
    if np.any(idle & (f != 0)):
        raise ValueError("a load acts on an unknown that no member resists (every member releases it)")
    return idle


def _jacobi(kff):
    """``(s, K_s)``: s = D^-1/2 with D the diagonal of a free stiffness, and K_s = S K S (S = diag s). K_s is
    dimensionless with a unit diagonal, so a singularity test on it, and its factorization, do not depend on the
    units of length (the unknowns mix m and rad). A free unknown without stiffness keeps s = 0 and a zero row."""
    d = np.abs(kff.diagonal())
    s = np.zeros_like(d)
    s[d > 0] = 1.0 / np.sqrt(d[d > 0])
    scale = sp.diags(s)
    return s, (scale @ kff @ scale).tocsr()


def _mechanism(ks, free_index, model):
    """ValueError naming the free rigid or mechanism motions of a singular scaled stiffness ``K_s``."""
    raise ValueError(_mechanism_message(ks, free_index, model))


def _mechanism_message(ks, free_index, model):
    """The message of ``_mechanism``: the free rigid or mechanism motions of a singular scaled stiffness ``K_s``
    (also the words of solve_frame_3d_nonlinear, which applies the same test)."""
    n = ks.shape[0]
    if n <= 3000:
        w, v = np.linalg.eigh(ks.toarray())
        bound = n
    else:
        bound = min(12, n - 2)
        try:                                                        # RESTARTS: identical parts have equal free motions
            matrix = ks.tocsc()
            w, v = arpack_search(sp.linalg.eigsh, matrix, k=bound, sigma=-1e-3, which="LM", maxiter=RESTARTS,
                                 OPinv=arpack_inverse(matrix, sigma=-1e-3, hermitian=True),
                                 v0=np.random.default_rng(0).standard_normal(n), **arpack_rng("eigsh"))
        except EigenSearchError as exc:                             # the motions it did find are named
            w, v = exc.eigenvalues, exc.eigenvectors
            if not len(w):
                return "the frame is a mechanism or not supported enough"
            bound = len(w)
        order = np.argsort(w)
        w, v = w[order], v[:, order]
    norm = max(float(abs(ks).sum(axis=1).max()), np.finfo(float).tiny)
    zero = np.flatnonzero(np.abs(w) <= _SINGULAR * norm)
    if zero.size == 0:
        zero = np.array([int(np.argmin(np.abs(w)))])
    names = []
    owners = {}
    for a in range(model.n):
        for c in range(6):
            if model.dof[a, c] >= 0:
                owners[model.dof[a, c]] = f"node {a} {COMPONENTS[c]}"
    offset = model.size - len(model.private)
    for i, (mi, comp, end) in enumerate(model.private):
        owners[offset + i] = f"member {mi} released {comp} at its {end}"
    for z in zero[:6]:
        top = np.argsort(-np.abs(v[:, z]))[:3]
        names.append(", ".join(owners[free_index[t]] for t in top))
    count = f"at least {len(zero)}" if len(zero) == bound < n else f"{len(zero)}"
    return (f"the frame is a mechanism or not supported enough: {count} free motion(s), led by "
            + "; ".join(f"[{n}]" for n in names))


def _factor(kff, free_index, model):
    """``(solve, s, K_s)`` of a free stiffness: the mechanism test and the factorization are those of the
    Jacobi-scaled K_s (``_jacobi``), and solve(b) = s * K_s^-1 (s * b). ``(None, s, K_s)`` without unknowns."""
    s, ks = _jacobi(kff)
    n = ks.shape[0]
    if n == 0:
        return None, s, ks
    if np.any(s == 0):
        _mechanism(ks, free_index, model)
    if n <= 3000:
        try:
            c = la.cho_factor(ks.toarray(), lower=True, check_finite=False)
        except la.LinAlgError:
            _mechanism(ks, free_index, model)
        if (np.abs(np.diag(c[0])) ** 2).min() <= _SINGULAR:
            _mechanism(ks, free_index, model)
        return (lambda b: s * la.cho_solve(c, s * b, check_finite=False)), s, ks
    # K_s is symmetric positive definite: a symmetric minimum-degree ordering, no pivoting off the diagonal
    matrix = ks.tocsc()
    try:
        lu = splu(matrix, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
    except RuntimeError:                                            # a pivot of exactly zero
        _mechanism(ks, free_index, model)
    if not _pivots_accepted(matrix, lu, _SINGULAR):
        _mechanism(ks, free_index, model)
    return (lambda b: s * lu.solve(s * b)), s, ks


# ------------------------------------------------------------------------------------------------- results

@dataclass(frozen=True)
class FrameResult(ResultSurface):
    """Static result: displacement and rotation (N, 3) in global axes (m, rad; zero rotation at a node only truss
    bars meet); per member (M members, S stations): frame (M, 3, 3) rows x̂, ŷ, ẑ; position (M, S) distance from
    the start node (m); normal_force (M, S) N; shear_force (M, S, 2) (Vy, Vz) N; torsional_moment (M, S) N m;
    bending_moment (M, S, 2) (My, Mz) N m; reaction_force and reaction_moment (N, 3) at the held and prescribed
    components; applied_force and applied_moment (N, 3), the nodal loads given; strain_energy (J);
    station_displacement and station_rotation (M, S, 3) in global axes, the element's exact displacement and rotation
    at the stations, integrated from the member's end values and its section forces (a released end's own values);
    spring_force and spring_moment (N, 3), -k u of the springs; strain_energy includes the springs' k u^2 / 2. At a
    station exactly on a point load the section forces are the values after the load (towards the end)."""
    UNITS = MappingProxyType({"displacement": "m", "rotation": "rad", "position": "m", "normal_force": "N",
                              "shear_force": "N", "torsional_moment": "N m", "bending_moment": "N m",
                              "reaction_force": "N", "reaction_moment": "N m", "applied_force": "N",
                              "applied_moment": "N m", "strain_energy": "J", "station_displacement": "m",
                              "station_rotation": "rad", "spring_force": "N", "spring_moment": "N m"})
    BASIS = "3d"

    displacement: np.ndarray
    rotation: np.ndarray
    frame: np.ndarray
    position: np.ndarray
    normal_force: np.ndarray
    shear_force: np.ndarray
    torsional_moment: np.ndarray
    bending_moment: np.ndarray
    reaction_force: np.ndarray
    reaction_moment: np.ndarray
    applied_force: np.ndarray
    applied_moment: np.ndarray
    strain_energy: float
    sections: tuple = field(repr=False, default=())
    station_displacement: np.ndarray = None
    station_rotation: np.ndarray = None
    spring_force: np.ndarray = None
    spring_moment: np.ndarray = None

    def normal_stress(self, member, section_points=None):
        """σ = N/A - Mz y/Iz + My z/Iy (Pa) at every station of ``member`` and section point (y, z) in m (default:
        the section's points); shape (S, P)."""
        sec = self.sections[member]
        pts = sec.section_points if section_points is None else np.asarray(section_points, dtype=float).reshape(-1, 2)
        iy, iz = sec.second_moment_of_area
        n = self.normal_force[member][:, None]
        my, mz = self.bending_moment[member][:, 0][:, None], self.bending_moment[member][:, 1][:, None]
        return n / sec.cross_section_area - mz * pts[None, :, 0] / iz + my * pts[None, :, 1] / iy

    def largest_normal_stress(self, member, section_points=None):
        """``(σ, x, point)``: the normal stress of largest magnitude along ``member`` at its section points (default:
        the section's), its distance x from the start (m) and the point's index. Under uniform member loads N is
        linear and the moments quadratic in x, so σ at a point is a quadratic: it is evaluated at both ends and at
        its vertex when that lies inside, which gives the exact largest value, not the largest at the stations."""
        sec = self.sections[member]
        pts = sec.section_points if section_points is None else np.asarray(section_points, dtype=float).reshape(-1, 2)
        if len(pts) == 0:
            raise ValueError(f"member {member}: its section has no section points; give section_points")
        iy, iz = sec.second_moment_of_area
        breaks = getattr(self, "_breaks", [None] * (member + 1))[member]
        if breaks is not None:
            return self._largest_piecewise(member, sec, pts, breaks)
        c = self._polynomials[member]                       # (6, 3): N, Vy, Vz, T, My, Mz as c0 + c1 x + c2 x^2
        coef = (c[0][None, :] / sec.cross_section_area - c[5][None, :] * pts[:, 0:1] / iz
                + c[4][None, :] * pts[:, 1:2] / iy)          # (P, 3)
        length = float(self.position[member][-1])
        best = (0.0, 0.0, 0)
        for k, (a0, a1, a2) in enumerate(coef):
            xs = [0.0, length]
            if a2 != 0:
                vertex = -a1 / (2.0 * a2)
                if 0.0 < vertex < length:
                    xs.append(vertex)
            for x in xs:
                value = a0 + a1 * x + a2 * x * x
                if _stress_beyond(value, best[0]):
                    best = (float(value), float(x), k)
        return best

    def _largest_piecewise(self, member, sec, pts, breaks):
        """Between load positions σ at a point is a cubic at most: fitted per piece through 4 interior points, then
        evaluated at both piece ends (each side of a jump) and at the interior roots of its derivative."""
        loads, fe = self._loads, self._ends[member]
        iy, iz = sec.second_moment_of_area
        best = (0.0, 0.0, 0)
        nodes = np.cos(np.pi * (np.arange(4) + 0.5) / 4)       # Chebyshev points of the first kind on [-1, 1]
        for a, b in zip(breaks[:-1], breaks[1:]):
            if not b > a:
                continue
            x = a + (b - a) * (nodes + 1.0) / 2.0
            g = _section(fe, loads.q_local[member], loads.extra[member], x)
            sig = (g[0][None, :] / sec.cross_section_area - g[5][None, :] * pts[:, 0:1] / iz
                   + g[4][None, :] * pts[:, 1:2] / iy)          # (P, 4)
            t = (x - a) / (b - a)
            for k, row in enumerate(sig):
                coef = np.polynomial.polynomial.polyfit(t, row, 3)
                cand = [0.0, 1.0]
                for r in np.polynomial.polynomial.polyroots(np.polynomial.polynomial.polyder(coef)):
                    if abs(r.imag) < 1e-12 and 0.0 < r.real < 1.0:
                        cand.append(float(r.real))
                for tc in cand:
                    value = float(np.polynomial.polynomial.polyval(tc, coef))
                    if _stress_beyond(value, best[0]):
                        best = (value, float(a + (b - a) * tc), k)
        return best


#: a stress larger than the one kept by more than this share of it replaces it: equal maxima (a symmetric member's
#: two ends, its section's corners) differ by a few ulps, and which of them rounded larger decided the reported
#: position and section point (macOS's x = L against Linux's x = 0 on the portal's beam, 7.5e-16 apart)
_STRESS_TIE = 64 * np.finfo(float).eps


def _stress_beyond(value, kept):
    """Whether ``value`` is larger in magnitude than ``kept`` beyond rounding (_STRESS_TIE): the first of equal maxima
    stays."""
    return abs(value) > abs(kept) * (1 + _STRESS_TIE)


@dataclass(frozen=True)
class FrameModesResult(ResultSurface):
    """Natural frequencies (K,) in Hz, ascending. Each mode shape is scaled to a largest translational component of
    +1: mode_displacement (K, N, 3) and mode_rotation (K, N, 3) (1/m) in global axes; a mode without translation
    has its largest rotation +1 instead. modal_mass (K,) is φᵀ M φ of the scaled shape (kg), so a mass-normalized
    shape is the shape divided by sqrt(modal_mass). torsion_energy_fraction (K,) is the share of each mode's elastic
    energy in the members' Saint-Venant torsion."""
    UNITS = MappingProxyType({"frequency": "Hz", "mode_displacement": "1", "mode_rotation": "1/m", "modal_mass": "kg",
                              "torsion_energy_fraction": "1"})
    BASIS = "3d"

    frequency: np.ndarray
    mode_displacement: np.ndarray
    mode_rotation: np.ndarray
    modal_mass: np.ndarray
    torsion_energy_fraction: np.ndarray


@dataclass(frozen=True)
class FrameBucklingResult(ResultSurface):
    """Linear buckling load factors (K,) ascending: the frame buckles under load_factor times the given loads.
    buckling_displacement (K, N, 3) is scaled to a largest translational component of +1; buckling_rotation
    (K, N, 3) carries the same scale (1/m), except for a mode without translation, whose largest rotation is +1.
    torsion_energy_fraction (K,) as in FrameModesResult; prestress is the static FrameResult of the loads."""
    UNITS = MappingProxyType({"load_factor": "1", "buckling_displacement": "1", "buckling_rotation": "1/m",
                              "torsion_energy_fraction": "1"})
    BASIS = "3d"

    load_factor: np.ndarray
    buckling_displacement: np.ndarray
    buckling_rotation: np.ndarray
    torsion_energy_fraction: np.ndarray
    prestress: FrameResult = field(repr=False, default=None)


def _end_forces(model, u, loads):
    """Local end forces (12,) of every member: k u_e - f_e (forces the nodes apply to the member)."""
    out = []
    for i in range(len(model.members)):
        ue = model.to_local(i, u)
        out.append(model.elements[i][0] @ ue - loads.member_vector(model, i))
    return out


def _internal(fe, q, s):
    """Section forces (6, len(s)) on the +x̂ face at distances s from the start: N, Vy, Vz, T, My, Mz."""
    s = np.asarray(s, float)
    f = -(fe[0:3][:, None] + q[:, None] * s[None, :])
    m0 = -fe[3:6]
    # moment of the start end force and of the line force about the cut at s (arm -s x̂ and -(s - t) x̂)
    arm_f = np.stack([np.zeros_like(s), fe[2] * s, -fe[1] * s])            # (-s x̂) x f_i
    arm_q = np.stack([np.zeros_like(s), q[2] * s ** 2 / 2, -q[1] * s ** 2 / 2])   # int_0^s ((t - s) x̂) x q dt
    m = m0[:, None] - arm_f - arm_q
    return np.vstack([f, m])


def _polynomial(fe, q):
    """(6, 3) coefficients c0, c1, c2 in x of N, Vy, Vz, T, My, Mz (``_internal`` as polynomials)."""
    c = np.zeros((6, 3))
    c[0:3, 0] = -fe[0:3]
    c[0:3, 1] = -q
    c[3, 0] = -fe[3]
    c[4] = (-fe[4], -fe[2], -q[2] / 2.0)
    c[5] = (-fe[5], fe[1], q[1] / 2.0)
    return c


def _integrals(c, s):
    """∫_0^s and ∫_0^s∫_0^t of c0 + c1 x + c2 x^2 at the points s."""
    one = c[0] * s + c[1] * s ** 2 / 2.0 + c[2] * s ** 3 / 3.0
    two = c[0] * s ** 2 / 2.0 + c[1] * s ** 3 / 6.0 + c[2] * s ** 4 / 12.0
    return one, two


def _piecewise_integrals(fe, loads, model, i, stations):
    """(6, S) ∫_0^s f and ∫_0^s (s - τ) f(τ) dτ of each section force f at the stations s, integrated piece by piece
    between the member's load positions (5-point Gauss per piece: exact for the polynomials of each piece)."""
    breaks = loads.breaks(model, i)
    one = np.zeros((6, len(stations)))
    two = np.zeros((6, len(stations)))
    for k, s in enumerate(stations):
        if s <= 0:
            continue
        cuts = np.concatenate([[0.0], breaks[(breaks > 0) & (breaks < s)], [s]])
        x, w = _pieces(cuts)
        g = _section(fe, loads.q_local[i], loads.extra[i], x)
        one[:, k] = g @ w
        two[:, k] = g @ (w * (s - x))
    return one, two


def _station_fields(model, u, loads, polys, position, ends):
    """(M, S, 3) displacement and rotation along each member, global axes: the element's exact field from its local
    end values ue (a released end's own unknowns) and its section forces. Kinematics of the element (local axes):
    u' = N/EA + α ΔT; φ' = T/GJ; x-y plane θ = rz, θ' = Mz/EIz + c_y, v' = θ + Vy/(κy G A); x-z plane θ = -ry,
    θ' = -My/EIy + c_z, w' = θ + Vz/(κz G A); c the thermal curvature targets of ``_element_loads``."""
    m_count, stations = position.shape
    disp = np.zeros((m_count, stations, 3))
    rot = np.zeros((m_count, stations, 3))
    for i in range(m_count):
        p, length, c = model.props[i], model.lengths[i], polys[i]
        s = position[i]
        ue = model.to_local(i, u)
        alpha_dt = p.alpha * loads.d_t[i]
        if loads.has_extra[i]:
            one, two = _piecewise_integrals(ends[i], loads, model, i, s)

            def integrals(row, _one=one, _two=two):
                return _one[row], _two[row]
        else:                                    # all six rows at once: the same arithmetic as _integrals per row
            one, two = _integrals(c.T[:, :, None], s[None, :])

            def integrals(row, _one=one, _two=two):
                return _one[row], _two[row]
        n1, _ = integrals(0)
        local_u = np.zeros((stations, 3))
        local_r = np.zeros((stations, 3))
        local_u[:, 0] = ue[0] + n1 / p.ea + alpha_dt * s
        if p.beam:
            t1, _ = integrals(3)
            local_r[:, 0] = ue[3] + t1 / p.gj
            targets = (-p.alpha * loads.grad[i][0], -p.alpha * loads.grad[i][1])
            # x-y plane: v = local y, θ = rz
            mz1, mz2 = integrals(5)
            vy1, _ = integrals(1)
            theta0, v0 = ue[5], ue[1]
            local_r[:, 2] = theta0 + mz1 / p.ei[1] + targets[0] * s
            local_u[:, 1] = v0 + theta0 * s + mz2 / p.ei[1] + targets[0] * s ** 2 / 2.0 + vy1 / p.ga[0]
            # x-z plane: w = local z, θ = -ry
            my1, my2 = integrals(4)
            vz1, _ = integrals(2)
            theta0, w0 = -ue[4], ue[2]
            theta = theta0 - my1 / p.ei[0] + targets[1] * s
            local_r[:, 1] = -theta
            local_u[:, 2] = w0 + theta0 * s - my2 / p.ei[0] + targets[1] * s ** 2 / 2.0 + vz1 / p.ga[1]
        else:
            frac = s / length
            for k in (1, 2):
                local_u[:, k] = ue[k] * (1.0 - frac) + ue[6 + k] * frac
        r = model.frames[i]
        disp[i] = local_u @ r
        rot[i] = local_r @ r
    return disp, rot


def _springs(springs, model, held, prescribed):
    """(size,) spring stiffness on the global unknowns: {node: {component: k}}, N/m for ux, uy, uz and N m (per
    radian) for rx, ry, rz, in global axes. Refused on a held or prescribed component and on a missing rotation."""
    out = np.zeros(model.size)
    if springs is None:
        return out
    _check_inputs("springs", springs)
    if not isinstance(springs, Mapping):
        raise ValueError("springs must map node indices to {component: stiffness}")
    for node, comps in springs.items():
        if not (isinstance(node, (int, np.integer)) and 0 <= node < model.n):
            raise ValueError(f"springs: node index {node!r} is out of range 0..{model.n - 1}")
        if not isinstance(comps, Mapping):
            raise ValueError(f"springs: node {node}: give {{component: stiffness}} (N/m or N m)")
        for c, v in comps.items():
            _check_inputs("springs", v)
            if c not in COMPONENTS:
                raise ValueError(f"springs: node {node}: component {c!r} is not one of {COMPONENTS}")
            ci = COMPONENTS.index(c)
            if held[node, ci]:
                raise ValueError(f"node {node}: component {c!r} is held and has a spring; give one or the other")
            if (node, ci) in prescribed:
                raise ValueError(f"node {node}: component {c!r} is prescribed and has a spring; give one or the other")
            v = float(v)
            if not (math.isfinite(v) and v >= 0):
                raise ValueError(f"springs: node {node}: {c} must be a finite stiffness >= 0 (got {v!r})")
            d = model.dof[node, ci]
            if d < 0:
                if v != 0:
                    raise ValueError(f"node {node}: a rotational spring on a node that only truss bars meet (it has "
                                     "no rotations)")
                continue
            out[d] += v
    return out


@dataclass
class _State:
    """What a static solve worked with, for the check of its answer (``galerkin._frame_second_order``);
    not part of the public result."""
    model: _Model
    loads: _Loads
    stiffness: sp.csr_matrix
    free: np.ndarray
    fixed: np.ndarray
    value: np.ndarray
    spring: np.ndarray
    solve: object
    unknowns: np.ndarray


def _static(model, held, prescribed, loads, stations, spring=None):
    k = model.assemble(0)
    if spring is not None and np.any(spring):
        k = (k + sp.diags(spring)).tocsr()
    f = loads.vector(model)
    fixed, value = _constraints(model, held, prescribed)
    idle = _drop_idle(k, fixed, f)
    free = ~fixed & ~idle
    free_index = np.flatnonzero(free)
    kff = k[free][:, free]
    u = value.copy()
    rhs = f[free] - k[free][:, fixed] @ value[fixed]
    solve, _, _ = _factor(kff, free_index, model)
    if solve is not None:
        u[free] = refine(solve, kff, rhs)
    residual = k @ u - f
    n = model.n
    disp = np.zeros((n, 3))
    rot = np.zeros((n, 3))
    react_f = np.zeros((n, 3))
    react_m = np.zeros((n, 3))
    for a in range(n):
        for c in range(6):
            d = model.dof[a, c]
            if d < 0:
                continue
            (disp if c < 3 else rot)[a, c % 3] = u[d]
            if fixed[d]:
                (react_f if c < 3 else react_m)[a, c % 3] = residual[d]
    s_frac = np.linspace(0.0, 1.0, stations)
    ends = _end_forces(model, u, loads)
    m_count = len(model.members)
    position = np.zeros((m_count, stations))
    sec_forces = np.zeros((m_count, 6, stations))
    energy = 0.0
    xi = (_GAUSS_X + 1.0) / 2.0
    for i in range(m_count):
        length = model.lengths[i]
        position[i] = s_frac * length
        extra = loads.extra[i] if loads.has_extra[i] else None
        sec_forces[i] = _section(ends[i], loads.q_local[i], extra, position[i])
        if extra is None:
            g = _internal(ends[i], loads.q_local[i], xi * length)
            w = _GAUSS_W * length / 2.0
        else:
            x, w = _pieces(loads.breaks(model, i))
            g = _section(ends[i], loads.q_local[i], extra, x)
        p = model.props[i]
        dens = g[0] ** 2 / p.ea
        if p.beam:
            dens = dens + g[1] ** 2 / p.ga[0] + g[2] ** 2 / p.ga[1] + g[3] ** 2 / p.gj + g[4] ** 2 / p.ei[0] \
                + g[5] ** 2 / p.ei[1]
        energy += 0.5 * float(w @ dens)
    spring_f = np.zeros((n, 3))
    spring_m = np.zeros((n, 3))
    if spring is not None and np.any(spring):
        energy += 0.5 * float(spring @ (u * u))
        for a in range(n):
            for c in range(6):
                d = model.dof[a, c]
                if d >= 0 and spring[d]:
                    (spring_f if c < 3 else spring_m)[a, c % 3] = -spring[d] * u[d]
    result = FrameResult(disp, rot, np.array(model.frames), position, sec_forces[:, 0], sec_forces[:, 1:3].transpose(0, 2, 1),
                         sec_forces[:, 3], sec_forces[:, 4:6].transpose(0, 2, 1), react_f, react_m, loads.force.copy(),
                         loads.moment.copy(), energy, tuple(mbr.section for mbr in model.members))
    polys = np.array([_polynomial(ends[i], loads.q_local[i]) for i in range(m_count)])
    station_disp, station_rot = _station_fields(model, u, loads, polys, position, ends)
    object.__setattr__(result, "station_displacement", station_disp)
    object.__setattr__(result, "station_rotation", station_rot)
    object.__setattr__(result, "_polynomials", polys)
    object.__setattr__(result, "spring_force", spring_f)
    object.__setattr__(result, "spring_moment", spring_m)
    object.__setattr__(result, "_ends", ends)
    object.__setattr__(result, "solve_state", _State(model, loads, k, free, fixed, value,
                                                     np.zeros(model.size) if spring is None else spring, solve, u))
    object.__setattr__(result, "_loads", loads)
    object.__setattr__(result, "_breaks", [loads.breaks(model, i) if loads.has_extra[i] else None
                                           for i in range(m_count)])
    return result, k, free, u, ends


def _check_stations(stations):
    if not (isinstance(stations, (int, np.integer)) and not isinstance(stations, bool) and stations >= 2):
        raise ValueError(f"stations must be an integer >= 2 (got {stations!r})")
    return int(stations)


def solve_frame_3d(nodes, members, *, held=None, prescribed=None, force=None, moment=None, line_force_density=None,
                   line_force_axes="global", temperature_change=None, temperature_gradient=None,
                   line_loads=None, point_forces=None, point_moments=None, member_load_axes="global",
                   springs=None, stations=11) -> FrameResult:
    """Linear static frame (see the module docstring and docs/packages/galerkin/frame3d.md).

    nodes (N, 3) m; members a sequence of ``Member``; held = {node: "clamped" | "pinned" | component names};
    prescribed = {node: {component: value}} (m, rad); force and moment = {node: (3,)} N and N m in global axes;
    line_force_density = {member: (3,)} N/m uniform along the member, or (2, 3) its start and end values of a linear
    load, in ``line_force_axes`` "global" or "local"; temperature_change = {member: ΔT} K (uniform);
    temperature_gradient = {member: (dT/dy, dT/dz)} K/m across the section in local axes. Loads inside members, in
    ``member_load_axes``: line_loads = {member: [(a, b, q_a (3,), q_b (3,)), ...]} m and N/m, linear on [a, b];
    point_forces = {member: [(a, F (3,)), ...]} and point_moments = {member: [(a, C (3,)), ...]} at 0 < a < L (m,
    N, N m); loads at one position or on overlapping segments add. springs = {node: {component: k}} in global axes,
    N/m and N m (per radian). stations: points along each member where section forces are reported."""
    stations = _check_stations(stations)
    need_alpha = temperature_change is not None or temperature_gradient is not None
    model = _Model(nodes, members, need_alpha=need_alpha)
    h = _held(held, model.n)
    pres = _prescribed(prescribed, model.n, h)
    loads = _Loads(model, force, moment, line_force_density, line_force_axes, temperature_change, temperature_gradient,
                   line_loads, point_forces, point_moments, member_load_axes)
    return _static(model, h, pres, loads, stations, _springs(springs, model, h, pres))[0]


def _torsion_fraction(model, vectors, k):
    out = np.zeros(vectors.shape[1])
    total = np.einsum("ij,ij->j", vectors, k @ vectors)
    tors = np.zeros(vectors.shape[1])
    for i, p in enumerate(model.props):
        if p.beam:
            ue = model.to_local(i, vectors)
            d = ue[3] - ue[9]
            tors += p.gj / model.lengths[i] * d * d
    for col in range(vectors.shape[1]):
        out[col] = tors[col] / total[col] if total[col] > 0 else 0.0
    return out


def _split(model, vectors):
    k = vectors.shape[1]
    disp = np.zeros((k, model.n, 3))
    rot = np.zeros((k, model.n, 3))
    for a in range(model.n):
        for c in range(6):
            d = model.dof[a, c]
            if d >= 0:
                (disp if c < 3 else rot)[:, a, c % 3] = vectors[d]
    return disp, rot


def _mode_count(mode_count, size):
    refuse_text("mode_count", mode_count)
    if not (isinstance(mode_count, (int, np.integer)) and not isinstance(mode_count, bool) and mode_count >= 1):
        raise ValueError(f"mode_count must be an integer >= 1 (got {mode_count!r})")
    if mode_count > size:
        raise ValueError(f"mode_count {mode_count} exceeds the {size} free unknowns")
    return int(mode_count)


def solve_frame_modes_3d(nodes, members, *, held=None, springs=None, mode_count=1) -> FrameModesResult:
    """Natural frequencies of the frame with consistent mass (translational ρA, rotary ρI and torsional ρ(Iy + Iz));
    held and springs as in ``solve_frame_3d``. Every member needs mass_density."""
    model = _Model(nodes, members, need_mass=True)
    h = _held(held, model.n)
    fixed, _ = _constraints(model, h, {})
    k = model.assemble(0)
    spring = _springs(springs, model, h, {})
    if np.any(spring):
        k = (k + sp.diags(spring)).tocsr()
    m = model.assemble(1)
    idle = (~fixed) & (np.abs(k.diagonal()) == 0) & (np.abs(m.diagonal()) == 0)
    free = ~fixed & ~idle
    free_index = np.flatnonzero(free)
    count = _mode_count(mode_count, int(free.sum()))
    kff, mff = k[free][:, free], m[free][:, free]
    _, sc, ks = _factor(kff, free_index, model)
    scale = sp.diags(sc)
    values, vectors = lowest_modes(ks.tocsc(), (scale @ mff @ scale).tocsc(), count)
    full = np.zeros((model.size, count))
    full[free] = sc[:, None] * vectors
    disp, rot = _split(model, full)
    _scale(model, disp, rot, full)
    modal = np.array([float(full[:, j] @ (m @ full[:, j])) for j in range(count)])
    freq = np.sqrt(np.clip(values, 0.0, None)) / (2.0 * math.pi)
    return FrameModesResult(freq, disp, rot, modal, _torsion_fraction(model, full, k))


def _scale(model, disp, rot, full):
    """Scale each shape to a largest translational component of +1 (a largest rotation of +1 when it has no
    translation), in place."""
    lengths = max(model.lengths)
    for j in range(disp.shape[0]):
        flat = disp[j].reshape(-1)
        big = flat[np.argmax(np.abs(flat))]
        rflat = rot[j].reshape(-1)
        rbig = rflat[np.argmax(np.abs(rflat))]
        s = big if abs(big) > 1e-9 * abs(rbig) * lengths else rbig
        if s == 0.0:                             # only a released end moves: it has unknowns of its own
            s = full[np.argmax(np.abs(full[:, j])), j] or 1.0
        disp[j] /= s
        rot[j] /= s
        full[:, j] /= s


#: test hooks for the registered injection checks (never set outside tests)
INJECT = {"moment": 1.0, "shear": 1.0, "member_rotation": False, "release": 1.0}


def _moment_terms(length, planes, x, w, g):
    """The local 12 x 12 geometric matrix of the shear forces, the twisting and the bending moments ``g`` = (N, Vy, Vz,
    T, My, Mz) at the points x of a beam, weights w: twice the second-order part of V·Γ + M·K of a geometrically exact
    beam in the nodal rotation vectors θ,

        Vy (θx w' + θx θy/2) + Vz (-θx v' + θx θz/2) - [T (θy θz' - θz θy') + My (θz θx' - θx θz') + Mz (θx θy' - θy θx')]/2.

    Members that meet at a node share its rotation vector, so moments are in equilibrium at corners too. Terms with the
    axial strain u' as a factor are left out."""
    zero = np.zeros((len(x), 12))
    dv, dw, ty, tz, dty, dtz, tx, dtx = (zero.copy() for _ in range(8))
    (iy, sy, plane_y, _), (iz, sz, plane_z, _) = planes
    _, d, t, dt, _ = plane_y.rows(x / length)
    dv[:, iy], tz[:, iy], dtz[:, iy] = d * sy, t * sy, dt * sy
    _, d, t, dt, _ = plane_z.rows(x / length)
    dw[:, iz], ty[:, iz], dty[:, iz] = d * sz, -t * sz, -dt * sz
    tx[:, _TO] = np.stack([1.0 - x / length, x / length], -1)
    dtx[:, _TO] = np.array([-1.0, 1.0]) / length
    out = np.zeros((12, 12))

    def add(value, left, right):                            # value left right, and its transpose
        part = (left * (w * value)[:, None]).T @ right
        np.add(out, part + part.T, out=out)
    _, vy, vz, t, my, mz = g
    vy, vz = INJECT["shear"] * vy, INJECT["shear"] * vz
    t, my, mz = INJECT["moment"] * t, INJECT["moment"] * my, INJECT["moment"] * mz
    add(vy, tx, dw + ty / 2.0)
    add(vz, tx, tz / 2.0 - dv)
    one, two = (1.0, 0.0) if INJECT["member_rotation"] else (0.5, 0.5)
    for value, p, dp, q, dq in ((t, ty, dty, tz, dtz), (my, tz, dtz, tx, dtx), (mz, tx, dtx, ty, dty)):
        add(-one * value, p, dq)
        add(two * value, q, dp)
    return out


def _release_terms(model, ends):
    """The geometric matrix of the released ends (None without any). A pin turns with its node: the member's end has the
    rotation R exp(Φ), with R the node's rotation and Φ the turn of the pin about its released local axes, so its
    rotation vector is θ + Φ + θ×Φ/2, and the end moment M does the work M·(θ×Φ)/2 beside the linear one. A sliding
    end moves by s R x̂ along a rail that turns with the node, and the end force F does the work s F·(θ×x̂).

    Two rotations released at one end are read as one rotation vector Φ, a constant-velocity joint."""
    private = {key: model.size - len(model.private) + k for k, key in enumerate(model.private)}
    rows, cols, vals = [], [], []
    for i, released in enumerate(model.rel):
        for e, end in enumerate(_ENDS):
            comps = [c for c in _RELEASABLE if (c, end) in released]
            if not comps:
                continue
            node = (model.members[i].start, model.members[i].end)[e]
            dof = np.concatenate([model.dof[node], [private[i, c, end] for c in comps]])
            turn = np.zeros((3, len(dof)))                               # θ of the node, local axes
            turn[:, 3:6] = model.frames[i]
            pin, slide = np.zeros_like(turn), np.zeros(len(dof))
            for k, c in enumerate(comps):
                if c == "ux":
                    slide[6 + k] = 1.0
                    slide[:3] = -model.frames[i][0]
                else:
                    a = "xyz".index(c[1])
                    pin[a] = -turn[a]
                    pin[a, 6 + k] = 1.0
            force, moment = ends[i][6 * e:6 * e + 3], ends[i][6 * e + 3:6 * e + 6]
            g = 0.5 * turn.T @ np.cross(pin.T, moment).T                  # M·(θ×Φ) = θ·(Φ×M)
            g += np.outer(turn.T @ np.cross([1.0, 0.0, 0.0], force), slide)
            g = INJECT["release"] * (g + g.T)
            rows.append(np.repeat(dof, len(dof)))
            cols.append(np.tile(dof, len(dof)))
            vals.append(g.ravel())
    if not rows:
        return None
    return sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                         shape=(model.size, model.size)).tocsr()


def _bent(model, pre):
    """Whether the static state bends or twists the frame by more than rounding."""
    moment = max(float(np.max(np.abs(pre.bending_moment))), float(np.max(np.abs(pre.torsional_moment))))
    extent = float(np.linalg.norm(np.ptp(model.x, axis=0)))
    return moment > 1e-9 * extent * float(np.max(np.abs(pre.normal_force)))


def _geometric(model, ends, loads, torsional_buckling=True, bent=True):
    local = []
    xi = (_GAUSS_X + 1.0) / 2.0
    w01 = _GAUSS_W / 2.0
    bar = np.array([[1.0, -1.0], [-1.0, 1.0]])
    for i in range(len(model.members)):
        length = model.lengths[i]
        p = model.props[i]
        if loads.has_extra[i]:                     # N jumps at axial point loads: integrate piece by piece
            x, w = _pieces(loads.breaks(model, i))
            g = _section(ends[i], loads.q_local[i], loads.extra[i], x)
            n_g = g[0]
            n_int = float(w @ n_g)
        else:
            x, w = xi * length, w01 * length
            g = _internal(ends[i], loads.q_local[i], x)
            n_g = g[0]
            n_int = float((w01 * length) @ n_g)
        kg = np.zeros((12, 12))
        if p.beam:
            for idx, sign, plane, _ in model.elements[i][2]:
                if loads.has_extra[i]:
                    _, dv, _, _, _ = plane.rows(x / length)
                    _place(kg, idx, sign, np.einsum("q,q,qa,qb->ab", w, n_g, dv, dv))
                else:
                    _place(kg, idx, sign, plane.geometric(n_g))
            if torsional_buckling:
                kg[np.ix_(_TO, _TO)] += n_int * p.ip / p.area / length ** 2 * bar
            if bent:
                kg += _moment_terms(length, model.elements[i][2], x, w, g)
        else:
            for c in (1, 2):
                kg[np.ix_([c, c + 6], [c, c + 6])] += n_int / length ** 2 * bar
        local.append(kg)
    out = model.assemble_local(local)
    turned = _release_terms(model, ends) if bent else None
    return out if turned is None else (out + turned).tocsr()


#: the factors of a frame are counted this far (relative) below the highest returned one
_COUNT_MARGIN = 1e-6


def _largest_inverse_factors(minus_geometric, stiffness, count):
    """The largest mu = 1 / (load factor) of -K_G x = mu K x and their K-orthonormal vectors, at least ``count`` of them.

    A search from one starting vector can miss copies of a factor that identical columns share, so the mu above the
    lowest one wanted are counted: they are the negative eigenvalues of mu K + K_G (Sylvester). Missing ones are searched
    for with those found deflated. The first search is widened after ``RESTARTS``: SciPy's own limit, ten
    times the unknowns, is minutes away."""
    n = stiffness.shape[0]
    options = dict(M=stiffness, Minv=arpack_inverse(M=stiffness, hermitian=True), which="LA",
                   v0=np.random.default_rng(0).standard_normal(n), maxiter=RESTARTS)
    try:
        mu, vec = arpack_search(sp.linalg.eigsh, minus_geometric, k=min(n - 1, count + 6), **options, **arpack_rng("eigsh"))
        while True:
            top = np.sort(mu[mu > 1e-12 * np.max(np.abs(mu))])[::-1][:count]
            if not top.size:
                return mu, vec
            cut = float(top[-1]) * (1.0 + _COUNT_MARGIN)
            try:
                missing = factorize(cut * stiffness - minus_geometric)[1] - int(np.sum(mu > cut))
            except Singular:                                        # no count: one more search looks for any
                missing = 1
            if missing <= 0:
                return mu, vec
            weighted = stiffness @ vec
            deflated = sp.linalg.LinearOperator((n, n), dtype=float, matvec=lambda x, m=mu, w=weighted: (
                minus_geometric @ np.ravel(x) - w @ (m * (w.T @ np.ravel(x)))))
            more, vectors = arpack_search(sp.linalg.eigsh, deflated, k=min(missing, 3), **options, **arpack_rng("eigsh"))
            new = more > cut
            if not np.any(new):                                     # the count was rounding: nothing is missing
                return mu, vec
            mu, vec = np.concatenate([mu, more[new]]), np.column_stack([vec, vectors[:, new]])
    except EigenSearchError as exc:
        found = np.sort(1.0 / exc.eigenvalues[exc.eigenvalues > 0]) if len(exc.eigenvalues) else np.empty(0)
        equal = int(np.sum(np.abs(found - found[0]) <= 1e-6 * found[0])) if len(found) else 0
        raise EigenSearchError(
            "the search for the load factors did not converge"
            + (f"; {equal} of the {len(found)} that it found are equal, {found[0]:.6g}" if equal > 1 else "")
            + ". It stalls when many are equal, as in a frame of many identical columns, or with the pure torsional factors "
            "of the members under one axial force. Ask for another mode_count (more than the equal ones, or fewer), leave the "
            "torsional ones out with torsional_buckling=False, or model one of the identical parts",
            exc.eigenvalues, exc.eigenvectors) from exc


def _stress_limit(model, pre):
    """The load factor at which the stress of the static state reaches Young's modulus, measured by ``stress_level`` as for
    3D solids.

    The stress of a section is the largest principal one of N/A and the moments at the section points (at the radii of
    gyration for a section without any), with the shear stress of the torque taken as T/sqrt(J A): 1.4 times too small for a
    circle, 1.7 for a thin strip. The shear forces are left out."""
    ratios, volumes = [], []
    fine = np.linspace(0.0, 1.0, 101)
    for i, member in enumerate(model.members):
        sec, x = member.section, pre.position[i]
        area, (iy, iz) = sec.cross_section_area, sec.second_moment_of_area
        y, z = sec.section_points.T if len(sec.section_points) else (
            np.sqrt(iz / area) * np.array([1, 1, -1, -1]), np.sqrt(iy / area) * np.array([1, -1, 1, -1]))
        my, mz = pre.bending_moment[i][:, :1], pre.bending_moment[i][:, 1:]
        half = 0.5 * np.abs(pre.normal_force[i][:, None] / area - mz * y / iz + my * z / iy)
        shear = pre.torsional_moment[i][:, None] / math.sqrt(sec.torsion_constant * area)
        at_stations = np.max(half + np.hypot(half, shear), axis=1) / member.youngs_modulus
        ratio = np.interp(fine, x / x[-1], at_stations)
        ratios.append(0.5 * (ratio[1:] + ratio[:-1]))
        volumes.append(np.full(len(fine) - 1, area * x[-1] / (len(fine) - 1)))
    level = stress_level(np.concatenate(ratios), np.concatenate(volumes))
    return 1.0 / level if level > 0 else math.inf


def _definite(matrix):
    """Whether a sparse symmetric matrix is positive definite: with diagonal pivots, their signs are its inertia."""
    try:
        lu = splu(matrix.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                            options={"SymmetricMode": True})
    except RuntimeError:                                                       # a pivot vanished
        return False
    return bool(np.array_equal(lu.perm_r, lu.perm_c) and np.all(lu.U.diagonal() > 0))


def solve_frame_buckling_3d(nodes, members, *, held=None, prescribed=None, force=None, moment=None,
                            line_force_density=None, line_force_axes="global", temperature_change=None,
                            temperature_gradient=None, line_loads=None, point_forces=None, point_moments=None,
                            member_load_axes="global", springs=None, mode_count=1,
                            torsional_buckling=True) -> FrameBucklingResult:
    """Linear buckling: (K + λ K_G) φ = 0 with the geometric matrix K_G of the section forces of the static solve of the
    given loads (as ``solve_frame_3d``): ∫ N (v'ᵀ v' + w'ᵀ w') dx + ∫ N (Ip/A) θx'ᵀ θx' dx of the axial force and the
    terms of the shear forces and of the bending and twisting moments (lateral-torsional buckling; ``_moment_terms``).
    A nodal ``moment`` is semitangential: it does the work M·θ on the rotation vector θ. Left out: warping, a shear centre
    off the centroid, sections with one axis of symmetry or none, loads off the member's axis, and the deflection
    before buckling. A hinge's axis and a sliding end's rail turn with their node (``_release_terms``).

    Pure torsional buckling of a member under a uniform axial force is a repeated factor: every torsional shape
    of the member has λ = G J A/(Ip |N|), one per free twist unknown, so on a section whose torsional load is the
    lower one (thin-walled open sections) the first modes can all be torsional. ``torsional_buckling=False``
    leaves the second term out; with the default, ask for more modes
    than the member has free twist unknowns, or read ``torsion_energy_fraction`` to tell the modes apart.

    Beyond the load at which the static stress reaches Young's modulus linear buckling has no meaning, so a frame whose
    lowest factor is larger is refused (``_stress_limit``)."""
    need_alpha = temperature_change is not None or temperature_gradient is not None
    model = _Model(nodes, members, need_alpha=need_alpha)
    h = _held(held, model.n)
    pres = _prescribed(prescribed, model.n, h)
    loads = _Loads(model, force, moment, line_force_density, line_force_axes, temperature_change, temperature_gradient,
                   line_loads, point_forces, point_moments, member_load_axes)
    pre, k, free, _, ends = _static(model, h, pres, loads, 11, _springs(springs, model, h, pres))
    bent = _bent(model, pre)
    if not bent and not np.any(pre.normal_force < 0):
        raise ValueError("no member is in compression under the given loads, or bent or twisted by them: there is nothing "
                         "to buckle")
    if not isinstance(torsional_buckling, bool):
        raise ValueError("torsional_buckling must be True or False")
    kg = _geometric(model, ends, loads, torsional_buckling, bent)
    kff, gff = k[free][:, free], kg[free][:, free]
    count = _mode_count(mode_count, int(free.sum()))
    _, sc, ks = _factor(kff, np.flatnonzero(free), model)
    gs = sp.diags(sc) @ gff @ sp.diags(sc)
    n = ks.shape[0]
    # K + lambda K_G is positive definite up to the lowest factor. A factor beyond the limit follows the subdivision of
    # the members, not the frame, and the search for it can take minutes.
    limit = _stress_limit(model, pre)
    nothing = ("no positive load factor: the loads do not buckle the frame" if math.isinf(limit) else
               f"no positive load factor up to {limit:.3g}, the load at which the stress of the frame reaches Young's modulus: "
               "linear buckling has no meaning beyond it, and a larger factor of the discrete equations is not returned")
    if n > 3000 and math.isfinite(limit) and _definite(ks + limit * gs):
        raise ValueError(nothing)
    if n <= 3000:
        mu, vec = la.eigh(-gs.toarray(), ks.toarray())
    else:
        mu, vec = _largest_inverse_factors(-gs, ks.tocsc(), count)
    vec = sc[:, None] * vec
    scale = max(float(np.max(np.abs(mu))), np.finfo(float).tiny)
    positive = np.flatnonzero(mu > 1e-12 * scale)
    if positive.size == 0 or np.max(mu[positive]) * limit < 1:
        raise ValueError(nothing)
    order = positive[np.argsort(-mu[positive])][:count]
    lam = 1.0 / mu[order]
    full = np.zeros((model.size, len(order)))
    full[free] = vec[:, order]
    disp, rot = _split(model, full)
    _scale(model, disp, rot, full)
    return FrameBucklingResult(lam, disp, rot, _torsion_fraction(model, full, k), pre)


# -------------------------------------------------------------------------- geometrically nonlinear statics

@dataclass(frozen=True)
class FrameCriticalPoint(ResultSurface):
    """A critical point placed on an arc-length path: bisection on the arc length between the two converged states
    whose indicators differ, until the bracket is at most 1e-6 L_c in scaled displacement (or as far as the bisection
    converges, refined False); the load factor, displacement and rotation are interpolated in the bracket to the zero
    of the symmetric tangent's eigenvalue that crossed zero (the one of smallest magnitude when the count did not
    change; the midpoint when that eigenvalue keeps its sign).

    kind "limit" (|ψᵀq| > 1e-3 ‖ψ‖ ‖q‖, ψ the left null vector of K, q the reference load) or "bifurcation";
    load_factor; bracket_load_factor (2,) at the bracket's ends; after_step, the index of the converged state the
    step started from; displacement and rotation (N, 3); null_vector and left_null_vector (N, 6), the right and left
    near-null vectors (ux, uy, uz, rx, ry, rz) of unit scaled norm (rotations times L_c); smallest_eigenvalue (2,),
    negative_eigenvalue_count (2,) and determinant_sign (2,) at the bracket's ends (the symmetric part of the
    scaled tangent, and the sign of det K); load_projection |ψᵀq|/(‖ψ‖‖q‖) (with a symmetric K, ψ is the eigenvector
    of the symmetric tangent that crossed zero); bracket_width (m, scaled); refined False when the bisection stopped
    before 1e-6 L_c and the bracket it reached is reported."""
    UNITS = MappingProxyType({"load_factor": "1", "displacement": "m", "rotation": "rad"})
    BASIS = "3d"

    kind: str
    load_factor: float
    bracket_load_factor: np.ndarray
    after_step: int
    displacement: np.ndarray
    rotation: np.ndarray
    null_vector: np.ndarray
    left_null_vector: np.ndarray
    smallest_eigenvalue: np.ndarray
    negative_eigenvalue_count: np.ndarray
    determinant_sign: np.ndarray
    load_projection: float
    bracket_width: float
    refined: bool


@dataclass(frozen=True)
class FrameNonlinearResult(ResultSurface):
    """The converged path of ``solve_frame_3d_nonlinear``, S states from the undeformed one (load factor 0).

    control "load" or "arc_length"; load_factor (S,); displacement (S, N, 3) m and rotation (S, N, 3) rad, the nodal
    rotation as a rotation vector continued along the path (so a node that turns twice reads 4π); rotation_quaternion
    (S, N, 4) the same rotations as unit quaternions (w, x, y, z); frame (S, M, 3, 3) each member's corotational axes
    (rows x̂, ŷ, ẑ); end_forces (S, M, 12) the forces and moments the nodes apply to each member in those axes
    (start, then end; N and N m); normal_force (S, M) N = EA ε of the registered strain; reaction_force and
    reaction_moment (S, N, 3) at the held components; iteration_count (S,) Newton corrections of each state;
    residual_history (S,) arrays of the scaled residual norm at each iteration; rounding_floor (S, 2) the floors of
    the force test (N) and of the increment test (m); negative_eigenvalue_count (S,) of the symmetric part of the
    scaled tangent and determinant_sign (S,) of det K (-1 and 0 when critical_points is False);
    negative_eigenvalue_count_determined (S,) True where that count was computed and is known; inertia_method (S,)
    how it was counted: "dense" (LDLᵀ, up to 3000 free unknowns), "ldl-diag" (above: the negative pivots of an
    LDLᵀ with diagonal pivots that passed its acceptance checks), "lanczos" (above, otherwise: by Lanczos, the
    eigenvalues nearest 0 taken until the most negative one reaches the smallest eigenvalue, completed by a direct
    question for missed negative eigenvalues and, for a symmetric K, checked by the sign of det K; not a proof, as an
    even number of missed eigenvalues can stay; when the count is not verified the solve stops with
    FrameNonlinearError), "" when critical_points is False;
    near_singular (S,) True where, above 3000 free unknowns, the symmetric tangent has an eigenvalue |μ| ≤
    1e-10 ‖K_s‖∞ by a verified bound (‖K_s v‖ of a unit eigenvector found): the state is critical, its sign is
    rounding, and no count is given (-1, not determined); tangent_asymmetry
    (S,) ‖K − Kᵀ‖/‖K‖ of the scaled free tangent; indicator_disagreement (S,) True where the two indicators changed
    differently since the previous state; stop_reason, why the path ended: "load_factors" (load control, every
    load factor solved), "stop_load_factor" or "stop_displacement" (arc length: the last state is on that target),
    "max_steps" (arc length: the step budget ran out first; a warning too when a stop condition was given),
    "caller" (solve_frame_3d_nonlinear's on_state ended the path) or "error" (the path of a FrameNonlinearError); critical_points, a tuple of FrameCriticalPoint (arc length only);
    warnings, a tuple of messages (also issued as RuntimeWarning); path_return, when the doubling-back test fired
    on an arc-length path, the record of the rerun with half the step that looks whether the path comes back there
    too (``confirm_returns`` of ``solve_frame_3d_nonlinear``; it never takes the warning away): state, earlier,
    rerun_came_back, rerun, rerun_state, rerun_earlier, rerun_states, seconds, factorizations, log (the logged line)
    and reason; else None.

    No warning does not prove the path stayed on one branch: a jump to another branch that is small against the
    continuous motion of its own step goes undetected, and so does a bifurcation passed on the primary branch (only
    negative_eigenvalue_count shows it). Under load control take steps small enough that each moves the structure
    little, or use arc length, before reading a state past a limit point (docs/packages/galerkin/frame3d.md)."""
    UNITS = MappingProxyType({"load_factor": "1", "displacement": "m", "rotation": "rad", "normal_force": "N",
                              "reaction_force": "N", "reaction_moment": "N m", "iteration_count": "1"})
    BASIS = "3d"

    control: str
    load_factor: np.ndarray
    displacement: np.ndarray
    rotation: np.ndarray
    rotation_quaternion: np.ndarray
    frame: np.ndarray
    end_forces: np.ndarray
    normal_force: np.ndarray
    reaction_force: np.ndarray
    reaction_moment: np.ndarray
    iteration_count: np.ndarray
    residual_history: tuple
    rounding_floor: np.ndarray
    negative_eigenvalue_count: np.ndarray
    determinant_sign: np.ndarray
    tangent_asymmetry: np.ndarray
    indicator_disagreement: np.ndarray
    stop_reason: str
    critical_points: tuple = ()
    warnings: tuple = ()
    negative_eigenvalue_count_determined: np.ndarray | None = None
    path_return: Mapping | None = None
    inertia_method: np.ndarray | None = None
    near_singular: np.ndarray | None = None


class FrameNonlinearError(RuntimeError):
    """A nonlinear frame solve that stopped: the message says why; ``path`` is the FrameNonlinearResult of every
    state that converged before it (the undeformed state at least). No unconverged state is ever returned."""

    path = None


_ARC_KEYS = ("initial", "minimum", "maximum", "max_steps", "stop_load_factor", "stop_displacement",
             "desired_iterations")
_REFUSED_LOADS = {
    "prescribed": "prescribed displacements are not supported by solve_frame_3d_nonlinear in this version; hold the "
                  "component instead",
    "springs": "springs are not supported by solve_frame_3d_nonlinear in this version (a rotational spring needs a "
               "large-rotation definition)",
    "line_force_density": "member loads (line_force_density) are not supported by solve_frame_3d_nonlinear in this "
                          "version: they would have to follow the deformed member; put the loads on nodes",
    "line_loads": "member loads (line_loads) are not supported by solve_frame_3d_nonlinear in this version; put the "
                  "loads on nodes",
    "point_forces": "member loads (point_forces) are not supported by solve_frame_3d_nonlinear in this version; put "
                    "a node at the load",
    "point_moments": "member loads (point_moments) are not supported by solve_frame_3d_nonlinear in this version; "
                     "put a node at the load",
    "temperature_change": "temperature loads (temperature_change) are not supported by solve_frame_3d_nonlinear in "
                          "this version",
    "temperature_gradient": "temperature loads (temperature_gradient) are not supported by solve_frame_3d_nonlinear "
                            "in this version",
}


def _planar_normal(x, model, force, moment):
    """The unit normal n of the plane of a planar model with moments, or ValueError naming why it is not planar.

    Planar: every node in one plane Π, every force in Π, every moment normal to Π and every beam's orientation in Π
    or normal to it. Nodes on one line take the plane through it normal to the moments."""
    why = ("moment: only fixed-axis moments in planar models are supported (all nodes in one plane, forces in it, "
           "moments normal to it, beam orientations in it or normal to it); a fixed-axis moment in 3D does no "
           "conservative work, and semi-tangential moments are not supported in this version")
    scale = float(np.max(np.abs(x - x.mean(axis=0)))) or 1.0
    centred = (x - x.mean(axis=0)) / scale
    _, sv, vt = np.linalg.svd(centred)
    loaded = moment[np.linalg.norm(moment, axis=1) > 0]
    m_dir = loaded[0] / np.linalg.norm(loaded[0])
    tol = 1e-9
    if len(sv) > 1 and sv[1] > tol * sv[0]:
        if len(sv) > 2 and sv[2] > tol * sv[0]:
            raise ValueError(why + " (the nodes are not in one plane)")
        normal = vt[2]
    else:
        line = vt[0]
        if abs(float(m_dir @ line)) > tol:
            raise ValueError(why + " (the moments are not normal to the line of the nodes)")
        normal = m_dir
    for m in loaded:
        if np.linalg.norm(_cross(m, normal)) > tol * np.linalg.norm(m):
            raise ValueError(why + " (a moment is not normal to the plane of the nodes)")
    for fv in force[np.linalg.norm(force, axis=1) > 0]:
        if abs(float(fv @ normal)) > tol * np.linalg.norm(fv):
            raise ValueError(why + " (a force is not in the plane of the nodes)")
    for i, frame in enumerate(model.frames):
        if model.props[i].beam:
            ey = frame[1]
            if not (abs(float(ey @ normal)) < tol or np.linalg.norm(_cross(ey, normal)) < tol):
                raise ValueError(why + f" (member {i}: its orientation is neither in the plane nor normal to it)")
    return normal


def _arc_options(arc_length, n):
    opts = dict(initial=None, minimum=None, maximum=None, max_steps=100, stop_load_factor=None,
                stop_displacement=None, desired_iterations=5)
    if arc_length is None:
        return opts
    if not isinstance(arc_length, Mapping):
        raise ValueError(f"arc_length must be a mapping with keys from {_ARC_KEYS}")
    for key, value in arc_length.items():
        if key not in _ARC_KEYS:
            raise ValueError(f"arc_length: unknown key {key!r} (keys: {_ARC_KEYS})")
        if value is None:
            continue
        numbers = (value[0], value[2]) if key == "stop_displacement" and isinstance(value, tuple) and len(value) == 3 \
            else value
        _check_inputs(f"arc_length {key}", numbers)
        if key in ("initial", "minimum", "maximum"):
            opts[key] = _positive(value, f"arc_length {key}")
        elif key in ("max_steps", "desired_iterations"):
            if not (isinstance(value, (int, np.integer)) and not isinstance(value, bool) and value >= 1):
                raise ValueError(f"arc_length {key} must be an integer >= 1 (got {value!r})")
            opts[key] = int(value)
        elif key == "stop_load_factor":
            v = float(value)
            if not (math.isfinite(v) and v != 0):
                raise ValueError(f"arc_length stop_load_factor must be finite and nonzero (got {value!r})")
            opts[key] = v
        else:
            if not (isinstance(value, tuple) and len(value) == 3):
                raise ValueError("arc_length stop_displacement is (node, component, value), e.g. (3, 'uz', -0.5)")
            node, comp, v = value
            if not (isinstance(node, (int, np.integer)) and 0 <= node < n):
                raise ValueError(f"arc_length stop_displacement: node index {node!r} is out of range 0..{n - 1}")
            if comp not in COMPONENTS[:3]:
                raise ValueError(f"arc_length stop_displacement: component {comp!r} is not one of ux, uy, uz")
            v = float(v)
            if not (math.isfinite(v) and v != 0):
                raise ValueError("arc_length stop_displacement: the value must be finite and nonzero")
            opts[key] = (int(node), COMPONENTS.index(comp), v)
    for a, b in (("minimum", "initial"), ("initial", "maximum"), ("minimum", "maximum")):
        if opts[a] is not None and opts[b] is not None and opts[a] > opts[b]:
            raise ValueError(f"arc_length: {a} must not exceed {b}")
    return opts


#: local rotation entries of a member's 12 end values
_ROT = np.array([3, 4, 5, 9, 10, 11])


def _corotational_matrices(model, i):
    """(K_b, H) (6, 6) of member i on its local rotations (rx, ry, rz at the start, then at the end): the linear
    element's bending and torsion stiffness, and its geometric stiffness for N = 1, ∫ (v'ᵀv' + w'ᵀw') dx +
    (Ip/A) ∫ θx'ᵀθx' dx (the corotational beam's strain, galerkin._frame3d_nonlinear)."""
    k12 = model.elements[i][0]
    p, length = model.props[i], model.lengths[i]
    h12 = np.zeros((12, 12))
    for idx, sign, plane, _ in model.elements[i][2]:
        _place(h12, idx, sign, plane.geometric(np.ones(len(_GAUSS_X))))
    h12[np.ix_(_TO, _TO)] += p.ip / p.area / length * np.array([[1.0, -1.0], [-1.0, 1.0]])
    return k12[np.ix_(_ROT, _ROT)].copy(), h12[np.ix_(_ROT, _ROT)].copy()


def _nonlinear_result(system, model, out, control, path_return=None):
    from . import _frame3d_nonlinear as nl
    recs = out.records
    s_count, n, m_count = len(recs), model.n, len(model.members)
    disp = np.array([r.state.x - system.x0 for r in recs])
    quat = np.array([r.state.quat for r in recs])
    rotvec = np.array([r.rotvec for r in recs])
    frame = np.zeros((s_count, m_count, 3, 3))
    ends = np.zeros((s_count, m_count, 12))
    normal = np.zeros((s_count, m_count))
    react_f = np.zeros((s_count, n, 3))
    react_m = np.zeros((s_count, n, 3))
    beams, bars = system.beams, system.bars
    for k, r in enumerate(recs):
        if len(beams):
            loc = r.local["beam"]
            rr = loc["frame"]
            frame[k, beams.index] = np.transpose(rr, (0, 2, 1))
            fb, _, _ = nl.beam_forces(beams, r.state.x, r.state.rmat, tangent=False)
            ends[k, beams.index] = np.einsum("eji,ebj->ebi", rr, fb.reshape(-1, 4, 3)).reshape(-1, 12)
            normal[k, beams.index] = loc["normal_force"]
        if len(bars):
            loc = r.local["bar"]
            e = loc["axis"]
            for c, i in enumerate(bars.index):
                frame[k, i] = _bar_frame(model.frames[i], e[c])
            ends[k, bars.index, 0] = -loc["normal_force"]
            ends[k, bars.index, 6] = loc["normal_force"]
            normal[k, bars.index] = loc["normal_force"]
        residual = r.f - r.load_factor * system.q
        for a in range(n):
            for c in range(6):
                d = system.dof[a, c]
                if d >= 0 and system.fixed[d]:
                    (react_f if c < 3 else react_m)[k, a, c % 3] = residual[d]
    points = []
    for p in out.points:
        p = dict(p)
        for key in ("null_vector", "left_null_vector"):
            full = np.zeros(system.size)
            full[system.free] = p[key]
            node = np.zeros((n, 6))
            for a in range(n):
                for c in range(6):
                    if system.dof[a, c] >= 0:
                        node[a, c] = full[system.dof[a, c]]
            p[key] = node
        p.pop("solves")
        points.append(FrameCriticalPoint(**p))
    return FrameNonlinearResult(
        control, np.array([r.load_factor for r in recs]), disp, rotvec, quat, frame, ends, normal, react_f, react_m,
        np.array([r.iterations for r in recs], int), tuple(r.history for r in recs),
        np.array([r.floors for r in recs]), np.array([r.count for r in recs], int),
        np.array([r.sign for r in recs], int), np.array([r.asymmetry for r in recs]),
        np.array(out.disagreement, bool), out.stop_reason, tuple(points), tuple(out.warnings),
        np.array([r.count_determined for r in recs], bool),
        None if path_return is None else MappingProxyType(dict(path_return)),
        np.array([r.inertia_method for r in recs], "<U8"), np.array([r.near_singular for r in recs], bool))


def _bar_frame(reference, axis):
    """A bar's axes at its current axis: the reference axes turned by the smallest rotation taking x̂ to the axis."""
    e0 = reference[0]
    c = float(e0 @ axis)
    v = _cross(e0, axis)
    s = float(np.linalg.norm(v))
    if s < 1e-14:
        return reference.copy() if c > 0 else np.array([-reference[0], reference[1], -reference[2]])
    k = v / s
    kx = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    r = np.eye(3) + s * kx + (1.0 - c) * (kx @ kx)
    return reference @ r.T


def solve_frame_3d_nonlinear(nodes, members, *, held=None, force=None, moment=None, control="load",
                             load_factors=None, arc_length=None, relative_tolerance=1e-10, iteration_limit=25,
                             critical_points=True, prescribed=None, springs=None, line_force_density=None,
                             line_loads=None, point_forces=None, point_moments=None, temperature_change=None,
                             temperature_gradient=None, on_state=None, confirm_returns=True) -> FrameNonlinearResult:
    """Geometrically nonlinear statics of a frame under λ times the given nodal loads: large displacements and
    rotations, small strain (docs/packages/galerkin/frame3d.md, "Geometrically nonlinear statics").

    nodes, members and held as in ``solve_frame_3d`` (holding exactly one rotation component of a node is refused:
    under large rotation it is not a constraint on any rotation coordinate). force = {node: (3,)} N, dead loads in
    global axes; moment = {node: (3,)} N m about fixed global axes, accepted in planar models only. control "load"
    with load_factors an increasing sequence (> 0), or "arc_length" (Crisfield's cylindrical arc length) with
    arc_length = {"initial", "minimum", "maximum" (m, scaled displacement), "max_steps", "desired_iterations",
    "stop_load_factor", "stop_displacement": (node, "ux" | "uy" | "uz", m)}. Newton converges when the scaled residual
    is at most relative_tolerance (‖q‖ + ‖f_int‖) plus its rounding floor and the scaled correction at most
    1e-12 L_c plus its floor, in at most iteration_limit iterations. critical_points: evaluate the indicators at
    every converged state (and place critical points under arc length). prescribed, springs, member loads and
    temperature loads are refused by name. Raises FrameNonlinearError, carrying the converged path, when a step
    fails, and with solve_frame_3d's words when the frame is a mechanism (before the path starts) or a converged
    state's tangent is singular by the same test.

    confirm_returns: when the doubling-back test fires on an arc-length path (state i back at an earlier state j),
    run the path again from the start with half the step (initial, minimum and maximum halved, up to 2 i states) to
    tell a closed loop of the equilibrium path from a path that doubled back; the rerun is logged (logger
    ``galerkin.frame3d``, INFO), costs up to another solve of the path, and changes none of the returned states. Its
    record is ``path_return``. False, or a path that on_state ended: no rerun (the warning says so).

    on_state, when given, is called as on_state(index, load_factor) after each converged state is kept (index 1, 2,
    ... of the path; 0 is the undeformed state), synchronously, so that a caller can show progress: a return value of
    None goes on, and a non-empty str ends the path there with stop_reason "caller" (every state so far kept, nothing
    else changed); an exception it raises propagates. On the last state of a path (the last load factor, or the state
    that meets an arc-length stop condition) its return value is ignored. The path is the same with or without it."""
    from . import _frame3d_nonlinear as nl
    for name, value in (("force", force), ("moment", moment), ("relative_tolerance", relative_tolerance),
                        ("iteration_limit", iteration_limit), ("load_factors", load_factors)):
        _check_inputs(name, value)
    for name, value in (("prescribed", prescribed), ("springs", springs), ("line_force_density", line_force_density),
                        ("line_loads", line_loads), ("point_forces", point_forces), ("point_moments", point_moments),
                        ("temperature_change", temperature_change), ("temperature_gradient", temperature_gradient)):
        if value is not None:
            _check_inputs(name, value)
    for name, value in (("prescribed", prescribed), ("springs", springs), ("line_force_density", line_force_density),
                        ("line_loads", line_loads), ("point_forces", point_forces), ("point_moments", point_moments),
                        ("temperature_change", temperature_change), ("temperature_gradient", temperature_gradient)):
        if value is not None:
            raise ValueError(_REFUSED_LOADS[name])
    if control not in ("load", "arc_length"):
        raise ValueError(f"control must be 'load' or 'arc_length' (got {control!r})")
    tol = _positive(relative_tolerance, "relative_tolerance")
    if not (isinstance(iteration_limit, (int, np.integer)) and not isinstance(iteration_limit, bool)
            and iteration_limit >= 1):
        raise ValueError(f"iteration_limit must be an integer >= 1 (got {iteration_limit!r})")
    if not isinstance(critical_points, bool):
        raise ValueError("critical_points must be True or False")
    if not isinstance(confirm_returns, bool):
        raise ValueError("confirm_returns must be True or False")
    if on_state is not None and not callable(on_state):
        raise ValueError("on_state must be a callable or None")
    members = list(members)
    for i, mbr in enumerate(members):
        if isinstance(mbr, Member) and mbr.released:
            raise ValueError(f"member {i}: end releases are not supported by solve_frame_3d_nonlinear in this version")
    model = _Model(nodes, members)
    n = model.n
    h = _held(held, n)
    for a in range(n):
        if model.dof[a, 3] >= 0 and int(h[a, 3:].sum()) == 1:
            raise ValueError(f"held: node {a}: exactly one rotation component is held; under large rotation that is "
                             "not a constraint on any rotation coordinate (hold none, two or three)")
    f_nodes = _node_vectors(force, n, "force")
    m_nodes = _node_vectors(moment, n, "moment")
    for a in range(n):
        if np.any(m_nodes[a] != 0) and model.dof[a, 3] < 0:
            raise ValueError(f"node {a}: a moment on a node that only truss bars meet (it has no rotations)")
    if not (np.any(f_nodes) or np.any(m_nodes)):
        raise ValueError("the reference load is zero: give force or moment")
    check_state = _no_check
    if np.any(m_nodes):
        normal = _planar_normal(model.x, model, f_nodes, m_nodes)
        loaded = np.flatnonzero(np.linalg.norm(m_nodes, axis=1) > 0)
        check_state = _out_of_plane_check(normal, loaded)
    if control == "load":
        if arc_length is not None:
            raise ValueError("arc_length is for control='arc_length'; load control takes load_factors")
        if load_factors is None:
            raise ValueError("load control needs load_factors, an increasing sequence of load factors > 0")
        lf = np.asarray(load_factors, dtype=float).reshape(-1)
        if lf.size == 0 or not np.all(np.isfinite(lf)) or lf[0] <= 0 or np.any(np.diff(lf) <= 0):
            raise ValueError("load_factors must be a non-empty increasing sequence of finite load factors > 0")
        opts = None
    else:
        if load_factors is not None:
            raise ValueError("load_factors are for control='load'; arc length takes arc_length options")
        lf = None
        opts = _arc_options(arc_length, n)
    system = nl.System(model, h, _corotational_matrices)
    system.q = nl.load_vector(system, f_nodes, m_nodes)
    _mechanism_test(system, model)
    free_q = system.q[system.free]
    if not np.any(free_q):
        raise ValueError("the reference load acts only on held components: there is nothing to solve")
    out = nl.run(system, control=control, load_factors=lf, arc=opts, tol=tol, limit=int(iteration_limit),
                 critical=critical_points, check_state=check_state, on_state=on_state)
    path_return = None
    if out.returned is not None:
        path_return = nl.confirm_return(system, out, opts, tol, int(iteration_limit), critical_points, check_state,
                                        confirm_returns)
    result = _nonlinear_result(system, model, out, control, path_return)
    for message in result.warnings:
        warnings.warn(message, RuntimeWarning, stacklevel=2)
    if out.error is not None:
        err = FrameNonlinearError(f"solve_frame_3d_nonlinear stopped after {len(out.records) - 1} converged "
                                  f"step(s): {out.error}")
        err.path = result
        raise err
    return result


def _mechanism_test(system, model):
    """Give the path following solve_frame_3d's mechanism test: on the undeformed tangent (the linear stiffness,
    symmetrised against rounding) the factorization ``_factor``, and along the path its pivot threshold and words."""
    free = system.free

    def initial(kff):
        try:
            _factor(sp.csr_matrix(0.5 * (kff + kff.T)), free, model)
        except ValueError as exc:
            return str(exc)
        return None

    system.mechanism_initial = initial
    system.mechanism_message = lambda ks: _mechanism_message(sp.csr_matrix(ks), free, model)
    system.singular_pivot = _SINGULAR


def _no_check(conv):
    return None


def _out_of_plane_check(normal, loaded):
    from . import _frame3d_nonlinear as nl
    from ._rotations import rotation_vector_from_quaternion

    def check(conv):
        theta = rotation_vector_from_quaternion(conv.state.quat[loaded])
        out = theta - (theta @ normal)[:, None] * normal[None, :]
        big = float(np.max(np.linalg.norm(out, axis=1)))
        if big > nl.OUT_OF_PLANE:
            raise nl.StateError(f"a moment-loaded node rotated {big:.3e} rad out of the plane of the model (more than "
                                f"{nl.OUT_OF_PLANE:g}): the planar path bifurcated out of plane, where fixed-axis "
                                "moments are not conservative; the converged path so far is in the error's path")
    return check


# ------------------------------------------------------------------------------------------------ plastic hinges

def _sand_heap(long, short, tau):
    """Fully plastic torque of a long x short rectangle (Nadai's sand heap): tau short^2 (3 long - short)/6."""
    return tau * short ** 2 * (3.0 * long - short) / 6.0


def plastic_moments(section, *, yield_stress):
    """``((T_p, M_py, M_pz), N_p)`` of a section from ``rectangle_section``, ``circle_section``, ``tube_section`` or
    ``i_section`` and the yield stress σ_y (Pa): the fully plastic torque and bending moments about ŷ and ẑ (N m, the
    ``plastic_moment`` of ``solve_frame_plastic_3d``) and the squash load N_p = σ_y A (N, its ``squash_load``).

    M_p = σ_y Z with Z the plastic modulus (∫|z| dA about ŷ, ∫|y| dA about ẑ); T_p from the sand heap with
    τ_y = σ_y/√3 (von Mises). Rectangle b x h: Z_y = b h²/4, Z_z = h b²/4, T_p = τ_y s² (3 l − s)/6 with s the
    smaller and l the larger side. Circle: Z = 4 r³/3, T_p = 2π r³ τ_y/3; tube: the differences of the outer and
    inner values. I section: Z of its three rectangles, and T_p the sum of their sand heaps (an approximation, as its
    J is). A section from ``general_section`` has no shape: give its capacities directly."""
    if not isinstance(section, Section):
        raise TypeError("section must be a galerkin.frame3d.Section")
    sy = _positive(yield_stress, "yield_stress")
    tau = sy / math.sqrt(3.0)
    dims = getattr(section, "_dimensions", None)
    if dims is None:
        raise ValueError(f"a {section.kind!r} section has no shape to integrate (general_section, or a replaced "
                         "section): give plastic_moment and squash_load directly")
    if section.kind == "rectangle":
        b, h = dims["width"], dims["height"]
        out = (_sand_heap(max(b, h), min(b, h), tau), sy * b * h ** 2 / 4.0, sy * h * b ** 2 / 4.0)
    elif section.kind in ("circle", "tube"):
        r3 = dims["radius"] ** 3 if section.kind == "circle" else (dims["tube_outer_radius"] ** 3
                                                                    - dims["tube_inner_radius"] ** 3)
        out = (2.0 * math.pi * r3 * tau / 3.0, 4.0 * r3 * sy / 3.0, 4.0 * r3 * sy / 3.0)
    elif section.kind == "i":
        h, b = dims["height"], dims["flange_width"]
        tf, tw = dims["flange_thickness"], dims["web_thickness"]
        hw = h - 2.0 * tf
        zy = b * tf * (h - tf) + tw * hw ** 2 / 4.0
        zz = tf * b ** 2 / 2.0 + hw * tw ** 2 / 4.0
        tp = 2.0 * _sand_heap(max(b, tf), min(b, tf), tau) + _sand_heap(max(hw, tw), min(hw, tw), tau)
        out = (tp, sy * zy, sy * zz)
    else:
        raise ValueError(f"plastic_moments: unknown section kind {section.kind!r}")
    return tuple(float(v) for v in out), float(sy * section.cross_section_area)


class FramePlasticSpanWarning(UserWarning):
    """A station inside a member exceeds a capacity: a hinge belongs inside the span, so the collapse load is an
    upper bound of the subdivided frame's; subdivide the member."""


class FramePlasticInteractionWarning(UserWarning):
    """Per-component yield is not safe here: the interaction measure (T/T_p)² + (|M_y|/M_py + |M_z|/M_pz)² of an
    end exceeds 1.05, or a member's |N|/N_p exceeds 0.15 at collapse; the collapse load may be too high."""


@dataclass(frozen=True)
class FramePlasticEvent(ResultSurface):
    """One event of ``solve_frame_plastic_3d``: at load_factor λ, the component ("rx" torsion, "ry", "rz" bending,
    local axes) of member ``member`` at ``end`` ("start" or "end"; a torsion hinge is always at the start) reached
    its capacity (kind "hinge") or returned to elastic (kind "unloading"); sign (+1 or −1) of its section moment."""
    UNITS = MappingProxyType({"load_factor": "1"})
    BASIS = "3d"

    load_factor: float
    member: int
    end: str
    component: str
    sign: int
    kind: str


@dataclass(frozen=True)
class FramePlasticMode(ResultSurface):
    """The collapse mechanism: displacement (N, 3) m and rotation (N, 3) rad of the nodes in global axes and
    plastic_rotation (M, 2, 3) rad of each member's (start, end) x (rx, ry, rz) hinge (zero where none is active),
    scaled so the largest plastic rotation is 1 rad and the loads do positive work. The members move rigidly. A
    plastic rotation is the jump of the rotation along +x̂ across the hinge (start: member − node; end: node −
    member), so each active hinge's moment times its plastic rotation is >= 0."""
    UNITS = MappingProxyType({"displacement": "m", "rotation": "rad", "plastic_rotation": "rad"})
    BASIS = "3d"

    displacement: np.ndarray
    rotation: np.ndarray
    plastic_rotation: np.ndarray


@dataclass(frozen=True)
class FramePlasticResult(ResultSurface):
    """The events of ``solve_frame_plastic_3d`` up to collapse, E events (docs/packages/galerkin/frame3d.md,
    "Plastic hinges").

    load_factor λ_c, the collapse load factor (NaN in an error's partial result); events, a tuple of
    FramePlasticEvent in order; at each event: displacement and rotation (E, N, 3) m and rad (global axes),
    normal_force (E, M, 2) N at the (start, end), torsional_moment (E, M) N m, bending_moment (E, M, 2, 2) N m
    (start, end) x (My, Mz), the section values at the member ends, and plastic_rotation (E, M, 2, 3) rad (as in
    FramePlasticMode); mechanism, the FramePlasticMode at collapse (None in a partial result); largest_normal_force (M,) N,
    the largest |N| of each member over the events; axial_share (M,) |N|/N_p at the last event (NaN without a
    squash_load); axial_share_not_checked, the members that carry axial force and have no squash_load;
    interaction_measure (M, 2) (T/T_p)² + (|M_y|/M_py + |M_z|/M_pz)² at each end at the last event (absent capacities
    left out; NaN for a member without any); stop_reason "mechanism", "inexact_mechanism" (a mode that failed the
    kinematic check with no further event at its λ: the warning says whether λ is a lower bound), or why a partial
    result stopped ("squash_load", "max_events", "no_mechanism"); warnings, the messages issued."""
    UNITS = MappingProxyType({"load_factor": "1", "displacement": "m", "rotation": "rad", "normal_force": "N",
                              "torsional_moment": "N m", "bending_moment": "N m", "plastic_rotation": "rad",
                              "largest_normal_force": "N"})
    BASIS = "3d"

    load_factor: float
    events: tuple
    displacement: np.ndarray
    rotation: np.ndarray
    normal_force: np.ndarray
    torsional_moment: np.ndarray
    bending_moment: np.ndarray
    plastic_rotation: np.ndarray
    mechanism: FramePlasticMode
    largest_normal_force: np.ndarray
    axial_share: np.ndarray
    axial_share_not_checked: tuple
    interaction_measure: np.ndarray
    stop_reason: str
    warnings: tuple = ()

    def summary(self):
        """A few lines: the collapse load factor, the events, the largest interaction measure and the axial share."""
        lines = [f"collapse load factor {self.load_factor:.9g}" if math.isfinite(self.load_factor)
                 else f"no collapse load ({self.stop_reason})"]
        hinges = sum(e.kind == "hinge" for e in self.events)
        lines.append(f"{len(self.events)} events: {hinges} hinges, {len(self.events) - hinges} unloadings")
        if np.any(np.isfinite(self.interaction_measure)):
            lines.append(f"largest interaction measure {np.nanmax(self.interaction_measure):.4g}")
        if np.any(np.isfinite(self.axial_share)):
            lines.append(f"largest axial share |N|/N_p {np.nanmax(self.axial_share):.4g}")
        if self.axial_share_not_checked:
            lines.append("axial share not checked (no squash_load) for members "
                         + ", ".join(str(i) for i in self.axial_share_not_checked))
        return "\n".join(lines)


class FramePlasticError(RuntimeError):
    """A plastic-hinge run that stopped before a mechanism formed: the message says why and at which load factor;
    ``partial`` is the FramePlasticResult of the events so far (load_factor NaN, mechanism None)."""

    partial = None


def solve_frame_plastic_3d(nodes, members, *, held=None, force=None, moment=None, line_force_density=None,
                           line_force_axes="global", line_loads=None, point_forces=None, member_load_axes="global",
                           plastic_moment=None, squash_load=None, max_events=None,
                           stations=11) -> FramePlasticResult:
    """First-order plastic collapse of a frame by events: λ times the given loads (every load, the dead load too)
    is raised from 0, and a component of a member end yields when it reaches its capacity, until the frame is a
    mechanism (docs/packages/galerkin/frame3d.md, "Plastic hinges").

    nodes, members, held, force, moment and the member loads (line_force_density, line_loads, point_forces) as in
    ``solve_frame_3d``. plastic_moment = {member: (T_p, M_py, M_pz)} N m, the capacities of the member's ends in
    local axes (None for a component that stays elastic): each component is elastic–perfectly plastic on its own,
    without interaction. squash_load = {member: N_p} N, for the axial share. max_events (default 4 x the number of
    hinge components) stops a run that cycles. stations: points along each member where the span check reads.
    Warns FramePlasticSpanWarning and FramePlasticInteractionWarning; raises FramePlasticError (with the partial
    result) when no mechanism forms within 1e6 x the first-yield load factor, at max_events, or when a member reaches
    its squash load."""
    return _solve_plastic(nodes, members, held=held, force=force, moment=moment,
                          line_force_density=line_force_density, line_force_axes=line_force_axes,
                          line_loads=line_loads, point_forces=point_forces, member_load_axes=member_load_axes,
                          plastic_moment=plastic_moment, squash_load=squash_load, max_events=max_events,
                          stations=_check_stations(stations))


# The event-to-event solve of solve_frame_plastic_3d.
#
# docs/packages/galerkin/frame3d.md ("Plastic hinges") is the contract.
#
# The state at a load factor λ is accumulated from rates: on the current structure (the frame with every yielded
# component released as an end release of ``solve_frame_3d``, so it carries its capacity as a fixed end moment), the
# linear solve of the load vector gives the rate of every end moment, nodal displacement and plastic rotation. The
# step to the next event is the smallest Δλ >= 0 at which an elastic component reaches its capacity.
#
# - Components: the torque T of a member (one hinge per member: rx released at its start) and the bending moments
#   M_y, M_z at each end, in the fixed order (member, end, component).
# - Ties (|Δλ_k − Δλ_min| <= 1e-12 Δλ_min): the first in order is released; the others are set on their capacity and
#   reach it at Δλ = 0 in the next steps, one event each. A component whose moment rate is at most 1e-12 of the
#   largest moment rate makes no event.
# - Unloading: an active hinge whose moment times plastic rotation rate is below −1e-12 of the largest such product
#   returns to elastic at the same λ (the first such in order), recorded as an unloading. When the events at one λ
#   lead back to an active set met before at that λ, the hinge whose unloading left it stays active until λ moves:
#   its unloading made it yield again at Δλ = 0 (its product may be at rounding level or large: such cycles run on
#   both). A kept hinge that turns against its moment in an accepted mechanism by more than 1e-9 of the largest
#   product is checked by the unsigned kinematic load (a warning with the bracket of λ_c).
# - A singular released stiffness (``_factor``'s test, then ``_near_singular``): the null vectors φ of the
#   Jacobi-scaled stiffness.
#   When the loads do no work on them (|f·φ| <= 1e-9 ‖f‖‖φ‖, scaled), the rates are solved with the null components
#   zero. Otherwise φ is the projection of f on the null space, oriented f·φ > 0; when every active hinge turns with
#   its moment in φ (the check above) the frame is a mechanism with mode φ, else that hinge unloads. Before either,
#   the mode's kinematic load λ_kin = Σ M θ_p / (f·φ) (signed; Σ capacity |θ_p| / (f·φ) when the signs pass) must
#   lie in [λ (1 − 1e-7), λ (1 + 1e-6)], and the mode must bend no member (max |end force| <= 1e-12 x max(EA/L)
#   x max |φ|): otherwise φ is not an exact mechanism (a nearly singular structure) and the
#   step is solved as a regular one; else λ_c is the larger of λ and λ_kin (λ_kin is an upper bound only for
#   an exact mechanism, so λ_c may be above the collapse load to within 1e-6). A run that then has no further event
#   at that λ, or whose regular step leaves equilibrium by more than 1e-6 (the step is undone), ends with
#   stop_reason "inexact_mechanism" and a warning that says whether the state is in
#   equilibrium and within every capacity (then λ is a lower bound). max_events is always a stop.

_PLASTIC_COMPONENTS = ("rx", "ry", "rz")
_PLASTIC_TIE = 1e-12            # ties: |Δλ_k − Δλ_min| <= _PLASTIC_TIE Δλ_min
_PLASTIC_ZERO_RATE = 1e-12      # a moment rate at most this share of the largest makes no event
_PLASTIC_SIGN = 1e-12           # moment x plastic rotation rate >= −_PLASTIC_SIGN x the largest
_PLASTIC_WORK = 1e-9            # the loads do work on a null vector when |f·φ| > _PLASTIC_WORK ‖f‖‖φ‖
_PLASTIC_LIMIT = 1e6            # no event within this multiple of the first-yield λ: no mechanism forms
_PLASTIC_SPAN = 1e-9            # a station inside a member beyond (1 + _PLASTIC_SPAN) x its capacity warns
_PLASTIC_INTERACTION = 1.05
_PLASTIC_AXIAL = 0.15
_PLASTIC_DENSE = 3000
_PLASTIC_KINEMATIC = 1e-7       # a mechanism's kinematic load Σ M θ_p / (f·φ) is not below λ by more than this
_PLASTIC_BRACKET = 1e-6         # nor above it by more than this
_PLASTIC_KEPT = 1e-9            # a kept hinge whose product is below −_PLASTIC_KEPT x the largest is checked (guard)
_PLASTIC_EQUILIBRIUM = 1e-8     # the state of an inexact ending is called in equilibrium to this (relative)
_PLASTIC_RIGID = 1e-12          # a mechanism bends no member: max |end force| <= this x max(EA/L) x max |φ|
_PLASTIC_LEFT = 1e-6            # a regular step after a failed mode that leaves equilibrium by more is undone
#: test hook for the registered fault injection (never set outside tests): False leaves out the sign check of the
#: active hinges before a singular structure is called a mechanism
_PLASTIC_SIGN_CHECK = True


def _plastic_release(key):
    member, end, comp = key
    return (_PLASTIC_COMPONENTS[comp], _ENDS[end])


def _plastic_value(fe, key):
    """The section moment (N m) of a component from the member's local end forces (12,): T on the +x̂ face; M(0) =
    −(start end moment), M(L) = end end moment."""
    _, end, comp = key
    if comp == 0:
        return fe[9]
    return -fe[3 + comp] if end == 0 else fe[9 + comp]


def _plastic_set_value(fe, key, v):
    _, end, comp = key
    if comp == 0:
        fe[9], fe[3] = v, -v
    elif end == 0:
        fe[3 + comp] = -v
    else:
        fe[9 + comp] = v


class _PlasticProblem:
    def __init__(self, nodes, members, held, force, moment, line_force_density, line_force_axes, line_loads,
                 point_forces, member_load_axes, plastic_moment, squash_load):
        self.base = _Model(nodes, members)
        self.members = list(self.base.members)
        self.nodes = self.base.x
        m = len(self.members)
        self.held = _held(held, self.base.n)
        self.load_args = (force, moment, line_force_density, line_force_axes, None, None, line_loads, point_forces,
                          None, member_load_axes)
        self.base_loads = _Loads(self.base, *self.load_args)
        self.cap = np.full((m, 3), np.nan)
        if plastic_moment is None:
            raise ValueError("plastic_moment is required: {member: (T_p, M_py, M_pz)} in N m (None for a component "
                             "that stays elastic)")
        _check_inputs("plastic_moment", plastic_moment)
        if not isinstance(plastic_moment, Mapping):
            raise ValueError("plastic_moment must map member indices to (T_p, M_py, M_pz) in N m")
        for idx, value in plastic_moment.items():
            if not (isinstance(idx, (int, np.integer)) and 0 <= idx < m):
                raise ValueError(f"plastic_moment: member index {idx!r} is out of range 0..{m - 1}")
            if isinstance(value, (str, bytes)) or len(value) != 3:
                raise ValueError(f"plastic_moment: member {idx}: give (T_p, M_py, M_pz), None for an elastic one")
            for c, v in enumerate(value):
                if v is None:
                    continue
                _check_inputs("plastic_moment", v)
                v = float(v)
                if not (math.isfinite(v) and v > 0):
                    raise ValueError(f"plastic_moment: member {idx}: capacities must be finite and > 0 (got {v!r})")
                self.cap[idx, c] = v
        for i, mbr in enumerate(self.members):
            if np.all(np.isnan(self.cap[i])):
                continue
            if mbr.kind == "truss":
                raise ValueError(f"member {i}: a truss bar has no plastic moments (it carries axial force only)")
            rel = self.base.rel[i]
            for c, name in enumerate(_PLASTIC_COMPONENTS):
                if math.isnan(self.cap[i, c]):
                    continue
                for end in _ENDS:
                    if (name, end) in rel:
                        what = ("T_p", "M_py", "M_pz")[c]
                        raise ValueError(f"member {i}: {name} is released at its {end} (released), so it cannot "
                                         f"have a capacity: leave {what} None")
        self.axial_stiffness = max(p.ea / length for p, length in zip(self.base.props, self.base.lengths))
        self.keys = [(i, e, c) for i in range(m) for e in (0, 1) for c in (0, 1, 2)
                     if not math.isnan(self.cap[i, c]) and not (c == 0 and e == 1)]
        if not self.keys:
            raise ValueError("plastic_moment gives no capacity: no component can yield")
        self.squash = np.full(m, np.nan)
        if squash_load is not None:
            _check_inputs("squash_load", squash_load)
            if not isinstance(squash_load, Mapping):
                raise ValueError("squash_load must map member indices to N_p in N")
            for idx, v in squash_load.items():
                if not (isinstance(idx, (int, np.integer)) and 0 <= idx < m):
                    raise ValueError(f"squash_load: member index {idx!r} is out of range 0..{m - 1}")
                self.squash[idx] = _positive(v, "squash_load")

    def cap_of(self, key):
        return self.cap[key[0], key[2]]

    # -------------------------------------------------------------------------------------------- rate solves

    def structure(self, active):
        extra = {}
        for key in active:
            extra.setdefault(key[0], []).append(_plastic_release(key))
        members = [dataclasses.replace(mbr, released=tuple(mbr.released) + tuple(extra[i])) if i in extra else mbr
                   for i, mbr in enumerate(self.members)]
        model = self.base if not extra else _Model(self.nodes, members)
        loads = self.base_loads if not extra else _Loads(model, *self.load_args)
        return model, loads

    def rates(self, active, first, regular=False):
        """("rates", model, loads, du) or ("mode", model, loads, φ) on the structure with ``active`` released;
        regular: solve it as a regular structure, without the singularity tests (its mode failed the kinematic
        check)."""
        model, loads = self.structure(active)
        k = model.assemble(0)
        f = loads.vector(model)
        fixed, _ = _constraints(model, self.held, {})
        if first:
            idle = _drop_idle(k, fixed, f)         # solve_frame_3d's words for a loaded unknown nothing resists
        else:
            idle = (~fixed) & (np.abs(k.diagonal()) == 0) & (f == 0)
        free = ~fixed & ~idle
        free_index = np.flatnonzero(free)
        kff = k[free][:, free]
        u = np.zeros(model.size)
        if first:
            solve, s, ks = _factor(kff, free_index, model)     # refuses a mechanism as solve_frame_3d does
            if solve is not None:
                if _near_singular(solve, s, ks):
                    _mechanism(ks, free_index, model)
                u[free] = refine(solve, kff, f[free])
            return "rates", model, loads, u
        try:
            solve, s, ks = _factor(kff, free_index, model)
        except ValueError as exc:
            if not str(exc).startswith("the frame is a mechanism"):
                raise
            solve = False
        if regular:
            if solve is False:
                kd = kff.toarray()
                d = np.abs(np.diag(kd))
                s = np.where(d > 0, 1.0 / np.sqrt(np.where(d > 0, d, 1.0)), 1.0)
                ks = s[:, None] * kd * s[None, :]
                u[free] = s * np.linalg.lstsq(0.5 * (ks + ks.T), s * f[free], rcond=None)[0]
            elif solve is not None:
                u[free] = refine(solve, kff, f[free])
            return "rates", model, loads, u
        if solve not in (None, False) and _near_singular(solve, s, ks):
            solve = False
        if solve is None:
            return "rates", model, loads, u
        if solve is not False:
            u[free] = refine(solve, kff, f[free])
            return "rates", model, loads, u
        n = kff.shape[0]
        if n > _PLASTIC_DENSE:
            raise ValueError(f"the released frame has {n} free unknowns; its null space is found densely up to "
                             f"{_PLASTIC_DENSE}")
        kd = kff.toarray()
        d = np.abs(np.diag(kd))
        s = np.where(d > 0, 1.0 / np.sqrt(np.where(d > 0, d, 1.0)), 1.0)
        ks = s[:, None] * kd * s[None, :]
        ks = 0.5 * (ks + ks.T)
        w, v = np.linalg.eigh(ks)
        norm = max(float(np.abs(ks).sum(axis=1).max()), np.finfo(float).tiny)
        zero = np.flatnonzero(np.abs(w) <= _SINGULAR * norm)
        if zero.size == 0:
            zero = np.array([int(np.argmin(np.abs(w)))])
        null = v[:, zero]
        fs = s * f[free]
        g = null.T @ fs
        fnorm = float(np.linalg.norm(fs))
        if np.all(np.abs(g) <= _PLASTIC_WORK * fnorm):
            rhs = fs - null @ g
            vs = la.solve(ks + null @ null.T, rhs, assume_a="sym")
            u[free] = s * vs
            return "rates", model, loads, u
        u[free] = s * (null @ g)
        return "mode", model, loads, u

    def split(self, model, loads, u, with_loads):
        """(U (n, 6), fe (M, 12), θ_p (M, 2, 3)) of a global vector of ``model``: nodal values, local end forces
        (k u_e − f_e when with_loads, else k u_e) and the plastic rotations of the released components."""
        n, m = model.n, len(self.members)
        big = np.zeros((n, 6))
        for c in range(6):
            have = model.dof[:, c] >= 0
            big[have, c] = u[model.dof[have, c]]
        fe = np.zeros((m, 12))
        tp = np.zeros((m, 2, 3))
        for i in range(m):
            ue = model.to_local(i, u)
            fe[i] = model.elements[i][0] @ ue
            if with_loads:
                fe[i] -= loads.member_vector(model, i)
            rel = model.rel[i]
            if rel:
                r = model.frames[i]
                mbr = self.members[i]
                for e, node in enumerate((mbr.start, mbr.end)):
                    node_rot = r @ big[node, 3:]
                    for c, name in enumerate(_PLASTIC_COMPONENTS):
                        if (name, _ENDS[e]) in rel:
                            own = ue[6 * e + 3 + c]
                            tp[i, e, c] = own - node_rot[c] if e == 0 else node_rot[c] - own
        return big, fe, tp


def _near_singular(solve, s, ks):
    """True when the smallest eigenvalue of the Jacobi-scaled stiffness K_s is at most ``_SINGULAR`` x its largest row
    sum (the threshold with which ``_mechanism_message`` counts null vectors): three steps of inverse
    iteration from a fixed start, then the Rayleigh quotient. The pivot test of ``frame3d._factor`` alone can pass
    an exactly singular K_s (a released portal: smallest eigenvalue 9e-16, smallest pivot² 1.4e-11)."""
    n = ks.shape[0]
    x = np.random.default_rng(0).standard_normal(n)
    x /= np.linalg.norm(x)
    for _ in range(3):
        y = solve(x / s) / s                  # K_s^-1 x, since solve(b) = s K_s^-1 (s b)
        norm_y = float(np.linalg.norm(y))
        if not (math.isfinite(norm_y) and norm_y > 0):
            return True
        x = y / norm_y
    mu = float(x @ (ks @ x))
    norm = max(float(abs(ks).sum(axis=1).max()), np.finfo(float).tiny)
    return mu <= _SINGULAR * norm


def _solve_plastic(nodes, members, *, held, force, moment, line_force_density, line_force_axes, line_loads, point_forces,
          member_load_axes, plastic_moment, squash_load, max_events, stations):
    prob = _PlasticProblem(nodes, members, held, force, moment, line_force_density, line_force_axes, line_loads,
                    point_forces, member_load_axes, plastic_moment, squash_load)
    if max_events is None:
        max_events = 4 * len(prob.keys)
    elif not (isinstance(max_events, (int, np.integer)) and not isinstance(max_events, bool) and max_events >= 1):
        raise ValueError(f"max_events must be an integer >= 1 (got {max_events!r})")
    return _PlasticRun(prob, int(max_events), stations).go()


class _PlasticRun:
    def __init__(self, prob, max_events, stations):
        self.p = prob
        self.max_events = max_events
        self.stations = stations
        n, m = prob.base.n, len(prob.members)
        self.lam = 0.0
        self.U = np.zeros((n, 6))
        self.fe = np.zeros((m, 12))
        self.tp = np.zeros((m, 2, 3))
        self.active = {}                 # key -> sign of its moment
        self.events = []
        self.states = []
        self.first = None
        self.span = {}                   # member -> largest ratio inside the span
        self.seen = {}                   # active sets met at the current λ -> (hinge unloaded from it, its product
        #                                  over the largest), or None
        self.kept = set()                # hinges that stay active at the current λ (an unloading that cycled)
        self.pending = None              # (λ, dU, dθ_p) of a mode at this λ that failed the kinematic check

    # --------------------------------------------------------------------------------------------- bookkeeping

    def record(self, key, kind, sign):
        mbr, end, comp = key
        self.events.append(FramePlasticEvent(float(self.lam), int(mbr), _ENDS[end], _PLASTIC_COMPONENTS[comp],
                                                int(sign), kind))
        self.states.append((self.U.copy(), self.fe.copy(), self.tp.copy(), self.lam))
        self.check_span()

    def check_span(self):
        p, lam = self.p, self.lam
        loads = p.base_loads
        for i in range(len(p.members)):
            if np.all(np.isnan(p.cap[i])):
                continue
            length = p.base.lengths[i]
            s = np.linspace(0.0, length, self.stations)[1:-1]
            if s.size == 0:
                continue
            extra = None
            if loads.has_extra[i]:
                e = loads.extra[i]
                extra = {"points": [(a, lam * v) for a, v in e["points"]],
                         "moments": [(a, lam * v) for a, v in e["moments"]],
                         "segments": [(a, b, lam * qa, lam * qb) for a, b, qa, qb in e["segments"]]}
            g = _section(self.fe[i], lam * loads.q_local[i], extra, s)
            for c in range(3):
                cap = p.cap[i, c]
                if math.isnan(cap):
                    continue
                ratio = float(np.max(np.abs(g[3 + c]))) / cap
                if ratio > 1.0 + _PLASTIC_SPAN and ratio > self.span.get(i, (0.0, 0))[0]:
                    self.span[i] = (ratio, c)

    def apply(self, rates, scale):
        dU, dfe, dtp = rates
        self.U += scale * dU
        self.fe += scale * dfe
        self.tp += scale * dtp

    def snap(self):
        for key, sign in self.active.items():
            _plastic_set_value(self.fe[key[0]], key, sign * self.p.cap_of(key))

    # ---------------------------------------------------------------------------------------------- the run

    def go(self):
        p = self.p
        while True:
            state = frozenset(self.active.items())
            if state in self.seen and self.seen[state] is not None:
                # back at an active set of this λ after unloading a hinge from it: that unloading led to its own
                # re-yield, so the hinge stays active until λ moves
                self.kept.add(self.seen[state][0])
            self.seen.setdefault(state, None)
            if len(self.events) >= self.max_events:
                self.stop("max_events", f"max_events ({self.max_events}) events without a mechanism at λ = "
                                        f"{self.lam:.9g}: the run was cut short, and a larger max_events lets it go "
                                        "on, or it cycles at one λ, and a larger max_events does not help. Nothing "
                                        "shows that λ is near the collapse load")
            active = tuple(sorted(self.active))
            kind, model, loads, u = p.rates(active, first=not self.events and not self.active)
            regular = False
            if kind == "mode":
                dU, dfe, dtp = p.split(model, loads, u, with_loads=False)
                size = float(np.max(np.abs(u)))
                bending = float(np.max(np.abs(dfe))) / (p.axial_stiffness * size) if size > 0 else math.inf
                lam_kin = self.kinematic(loads.vector(model) @ u, dtp, bending=bending)
                if lam_kin is None:
                    # not an exact mechanism (a nearly singular structure): solve the step as a regular one
                    self.pending = (self.lam, dU, dtp)
                    kind, model, loads, u = p.rates(active, first=False, regular=True)
                    regular = True
                else:
                    if _PLASTIC_SIGN_CHECK and self.unloading(dtp) is not None:
                        continue
                    return self.finish(dU, dtp, lam=lam_kin, work=float(loads.vector(model) @ u))
            rates = p.split(model, loads, u, with_loads=True)
            if self.unloading(rates[2]) is not None:
                continue
            before = self.snapshot() if regular else None
            out = self.step(rates)
            if out is not None:
                return out
            if before is not None:
                gap, _ = self.state_gap()
                if gap > _PLASTIC_LEFT:
                    # the regular step through the nearly singular structure left equilibrium: undo it, end there
                    self.restore(before)
                    return self.inexact(*self.pending[1:], left=gap)

    def snapshot(self):
        return (self.U.copy(), self.fe.copy(), self.tp.copy(), self.lam, dict(self.active), len(self.events),
                len(self.states), self.first, dict(self.span), dict(self.seen), set(self.kept))

    def restore(self, s):
        self.U, self.fe, self.tp, self.lam, self.active = s[0], s[1], s[2], s[3], s[4]
        del self.events[s[5]:]
        del self.states[s[6]:]
        self.first, self.span, self.seen, self.kept = s[7], s[8], s[9], s[10]

    def kinematic(self, work, dtp, bending=0.0):
        """The collapse load factor a mode gives, or None when it is not a mechanism of the current state.

        Its kinematic load λ_kin = Σ M θ_p / (f·φ) of the active hinges (M = ± capacity; signed, so that a hinge
        turning against its moment is left to the sign check; Σ capacity |θ_p| / (f·φ) when every sign passes). An
        exact null vector gives λ by virtual work; below λ by more than _PLASTIC_KINEMATIC it is no mechanism (a
        nearly singular structure). Above λ, a mode whose signs pass is an admissible mechanism, so λ <= λ_c <=
        λ_kin: accepted up to _PLASTIC_BRACKET, and the larger of λ and λ_kin is the collapse load factor (λ_kin
        comes from the capacities and the mode, λ from the accumulated state, whose steps through a nearly
        singular structure can leave it short of the collapse by about 1e-8)."""
        if not work > 0 or bending > _PLASTIC_RIGID:
            return None                 # a mechanism bends no member: its end forces vanish with the stiffness
        internal = sum(s * self.p.cap_of(k) * dtp[k[0], k[1], k[2]] for k, s in self.active.items())
        lam_kin = internal / work
        gap = (lam_kin - self.lam) / abs(self.lam)
        if gap < -_PLASTIC_KINEMATIC or gap > _PLASTIC_BRACKET:
            return None
        return max(lam_kin, self.lam)

    def at_pending(self):
        return self.pending is not None and self.pending[0] == self.lam

    def unloading(self, dtp):
        """The first active hinge (in order) that turns against its moment, returned to elastic; else None."""
        if not self.active:
            return None
        keys = sorted(self.active)
        prod = np.array([self.active[k] * self.p.cap_of(k) * dtp[k[0], k[1], k[2]] for k in keys])
        top = float(np.max(np.abs(prod)))
        for k, d in zip(keys, prod):
            if d < -_PLASTIC_SIGN * top and k not in self.kept:
                self.seen[frozenset(self.active.items())] = (k, d / top)
                sign = self.active.pop(k)
                self.record(k, "unloading", sign)
                return k
        return None

    def step(self, rates):
        p = self.p
        _, dfe, _ = rates
        cand = [k for k in p.keys if k not in self.active]
        now = np.array([_plastic_value(self.fe[k[0]], k) for k in cand])
        rate = np.array([_plastic_value(dfe[k[0]], k) for k in cand])
        top = float(np.max(np.abs(rate))) if len(rate) else 0.0
        dl = np.full(len(cand), np.inf)
        for j, k in enumerate(cand):
            if top == 0 or abs(rate[j]) <= _PLASTIC_ZERO_RATE * top:
                continue
            sg = 1.0 if rate[j] > 0 else -1.0
            dl[j] = max((sg * p.cap_of(k) - now[j]) / rate[j], 0.0)
        best = float(np.min(dl)) if len(dl) else math.inf
        # the squash load: |N| at either end reaches N_p
        squash = math.inf
        for i in np.flatnonzero(np.isfinite(p.squash)):
            for nv, rv in ((-self.fe[i, 0], -dfe[i, 0]), (self.fe[i, 6], dfe[i, 6])):
                if rv != 0:
                    sg = 1.0 if rv > 0 else -1.0
                    squash = min(squash, max((sg * p.squash[i] - nv) / rv, 0.0))
        limit = math.inf if self.first is None else _PLASTIC_LIMIT * self.first
        if math.isfinite(squash) and squash <= best and self.lam + squash <= limit:
            self.apply(rates, squash)
            self.lam += squash
            self.snap()
            self.stop("squash_load", f"a member reaches its squash load (|N|/N_p = 1) at λ = {self.lam:.9g}: "
                                     "moments carry nothing there; no collapse load")
        if (not math.isfinite(best) or self.lam + best > limit) and self.at_pending():
            return self.inexact(*self.pending[1:])
        if not math.isfinite(best) or self.lam + best > limit:
            what = ("no component's moment grows under the loads: no hinge and no mechanism forms"
                    if self.first is None else
                    f"no event within λ <= {_PLASTIC_LIMIT:g} x the first-yield λ ({self.first:.9g}): no mechanism forms")
            self.stop("no_mechanism", what)
        tied = [j for j in range(len(cand)) if dl[j] - best <= _PLASTIC_TIE * best]
        self.apply(rates, best)
        if best > 0:
            self.seen, self.kept = {}, set()
        self.lam += best
        if self.first is None:
            self.first = self.lam
        for j in tied:
            k = cand[j]
            _plastic_set_value(self.fe[k[0]], k, (1.0 if rate[j] > 0 else -1.0) * p.cap_of(k))
        self.snap()
        j = tied[0]
        key = cand[j]
        sign = 1 if rate[j] > 0 else -1
        self.active[key] = sign
        self.record(key, "hinge", sign)

    # --------------------------------------------------------------------------------------------- the result

    def arrays(self):
        p = self.p
        n, m = p.base.n, len(p.members)
        e = len(self.states)
        disp, rot = np.zeros((e, n, 3)), np.zeros((e, n, 3))
        nf, tq = np.zeros((e, m, 2)), np.zeros((e, m))
        bm, tp = np.zeros((e, m, 2, 2)), np.zeros((e, m, 2, 3))
        for j, (U, fe, plastic, _) in enumerate(self.states):
            disp[j], rot[j] = U[:, :3], U[:, 3:]
            nf[j] = np.column_stack([-fe[:, 0], fe[:, 6]])
            tq[j] = fe[:, 9]
            bm[j, :, 0] = -fe[:, 4:6]
            bm[j, :, 1] = fe[:, 10:12]
            tp[j] = plastic
        return disp, rot, nf, tq, bm, tp

    def result(self, mode, stop_reason, lam):
        p = self.p
        m = len(p.members)
        disp, rot, nf, tq, bm, tp = self.arrays()
        largest = np.max(np.abs(nf), axis=(0, 2)) if len(nf) else np.zeros(m)
        last_n = np.max(np.abs(nf[-1]), axis=1) if len(nf) else np.zeros(m)
        share = np.where(np.isfinite(p.squash), last_n / np.where(np.isfinite(p.squash), p.squash, 1.0), np.nan)
        top = float(np.max(largest)) if m else 0.0
        unchecked = tuple(int(i) for i in range(m) if not np.isfinite(p.squash[i]) and top > 0
                          and largest[i] > 1e-12 * top)
        inter = np.full((m, 2), np.nan)
        if len(nf):
            for i in range(m):
                cap = p.cap[i]
                if np.all(np.isnan(cap)):
                    continue
                for e in (0, 1):
                    total = 0.0 if math.isnan(cap[0]) else (tq[-1, i] / cap[0]) ** 2
                    bend = sum(abs(bm[-1, i, e, c]) / cap[1 + c] for c in (0, 1) if not math.isnan(cap[1 + c]))
                    inter[i, e] = total + bend ** 2
        return FramePlasticResult(float(lam), tuple(self.events), disp, rot, nf, tq, bm, tp, mode, largest, share,
                                     unchecked, inter, stop_reason, ())

    def warn(self, result, collapse=True, extra=()):
        out = list(extra)
        for i, (ratio, c) in sorted(self.span.items()):
            out.append((FramePlasticSpanWarning,
                        f"member {i}: a station inside the span reaches {ratio:.6g} x its {_PLASTIC_COMPONENTS[c]} capacity: "
                        "a hinge belongs inside the member, so the collapse load is an upper bound of the subdivided "
                        "frame's; subdivide the member"))
        inter = result.interaction_measure
        if collapse and np.any(inter > _PLASTIC_INTERACTION):
            i, e = np.unravel_index(int(np.nanargmax(inter)), inter.shape)
            count = int(np.sum(inter > _PLASTIC_INTERACTION))
            out.append((FramePlasticInteractionWarning,
                        f"member {i} at its {_ENDS[e]}: the interaction measure (T/T_p)^2 + (|M_y|/M_py + "
                        f"|M_z|/M_pz)^2 is {inter[i, e]:.6g} (> {_PLASTIC_INTERACTION:g}; {count} end(s) in all): per-component "
                        "yield overestimates combined bending and torsion there, so the collapse load may be too "
                        "high"))
        share = result.axial_share
        if collapse and np.any(share > _PLASTIC_AXIAL):
            i = int(np.nanargmax(share))
            count = int(np.sum(share > _PLASTIC_AXIAL))
            out.append((FramePlasticInteractionWarning,
                        f"member {i}: the axial share |N|/N_p is {share[i]:.6g} (> {_PLASTIC_AXIAL:g}; {count} member(s) in "
                        "all): the axial force reduces the plastic moments, which per-component yield leaves out, so "
                        "the collapse load is too high"))
        for cls, text in out:
            warnings.warn(text, cls, stacklevel=6)
        return dataclasses.replace(result, warnings=tuple(t for _, t in out))

    def stop(self, reason, message):
        gap, over = self.state_gap()
        state = (f"the state at λ = {self.lam:.9g} has an equilibrium residual of {gap:.2g} of the loads and its "
                 f"largest component {over:+.2g} beyond capacity"
                 + ("" if gap <= _PLASTIC_EQUILIBRIUM else ", so λ is not a load the frame was shown to carry"))
        partial = self.warn(self.result(None, reason, math.nan), collapse=False, extra=[(RuntimeWarning, state)])
        err = FramePlasticError(f"{message} ({state})")
        err.partial = partial
        raise err

    @staticmethod
    def scaled_mode(dU, dtp):
        # divided, not multiplied by 1/top: x * (1/x) is not always 1 (49, or macOS's top in the weekly run), and the
        # mode's largest rotation is documented as exactly 1
        top = float(np.max(np.abs(dtp)))
        scale = top if top > 0 else max(float(np.max(np.abs(dU[:, :3]))), np.finfo(float).tiny)
        return FramePlasticMode(dU[:, :3] / scale, dU[:, 3:] / scale, dtp / scale)

    def finish(self, dU, dtp, lam, work):
        """The collapse at λ_c = lam. Guard: a hinge kept by the cycle rule that turns against its moment in the
        mode by more than rounding (product below −_PLASTIC_KEPT of the largest) is not seen by the signed
        kinematic load; then the unsigned Σ capacity |θ_p| / (f·φ), an upper bound of the collapse load for an
        exact mechanism, is compared, and above lam (1 + _PLASTIC_BRACKET) the run warns with both values."""
        extra = []
        keys = sorted(self.active)
        prod = np.array([self.active[k] * self.p.cap_of(k) * dtp[k] for k in keys])
        top = float(np.max(np.abs(prod))) if len(prod) else 0.0
        against = [(k, d / top) for k, d in zip(keys, prod) if k in self.kept and d < -_PLASTIC_KEPT * top]
        if against:
            unsigned = sum(self.p.cap_of(k) * abs(dtp[k]) for k in keys) / work
            if unsigned > lam * (1.0 + _PLASTIC_BRACKET):
                (i, e, c), ratio = min(against, key=lambda kv: kv[1])
                extra.append((RuntimeWarning,
                              f"member {i} at its {_ENDS[e]}: a hinge ({_PLASTIC_COMPONENTS[c]}) kept active by the cycle "
                              f"rule turns against its moment in the mechanism (product {ratio:.3g} of the largest), "
                              f"so the collapse load factor lies between λ = {lam:.9g} and the mechanism's unsigned "
                              f"kinematic load {unsigned:.9g}"))
        return self.warn(self.result(self.scaled_mode(dU, dtp), "mechanism", lam), extra=extra)

    def state_gap(self):
        """(equilibrium residual of the accumulated state at the free unknowns relative to the nodal loads, the
        largest |component|/capacity − 1): the two conditions of the static theorem."""
        p = self.p
        base, loads = p.base, p.base_loads
        f = loads.vector(base)
        inside = np.zeros(base.size)
        members = np.zeros(base.size)
        for i in range(len(p.members)):
            base.add_global(inside, i, self.fe[i])
            fm = loads.member_vector(base, i)
            if np.any(fm):
                base.add_global(members, i, fm)
        fixed, _ = _constraints(base, p.held, {})
        nodal = self.lam * (f - members)
        gap = float(np.linalg.norm((inside - nodal)[~fixed])) / max(float(np.linalg.norm(nodal[~fixed])),
                                                                       np.finfo(float).tiny)
        over = max(abs(_plastic_value(self.fe[k[0]], k)) / p.cap_of(k) - 1.0 for k in p.keys)
        return gap, over

    def inexact(self, dU, dtp, left=None):
        """The ending when a mode at this λ failed the kinematic check and no further event follows, or the regular
        step after it left equilibrium by more than _PLASTIC_LEFT (left: that residual; the step is undone):
        stop_reason "inexact_mechanism", λ the state's, with a warning that says what the state proves."""
        gap, over = self.state_gap()
        if gap <= _PLASTIC_EQUILIBRIUM and over <= _PLASTIC_SPAN:
            what = (f"λ = {self.lam:.9g} is a lower bound of the collapse load: the state is in equilibrium "
                    f"(residual {gap:.2g} of the loads) and within every capacity")
        else:
            what = (f"λ = {self.lam:.9g} is not a proven bound of the collapse load: the state's equilibrium "
                    f"residual is {gap:.2g} of the loads and its largest component {over:+.2g} beyond capacity")
        cause = ("no further event follows" if left is None else
                 f"the regular step after it left equilibrium (residual {left:.2g} of the loads) and was undone")
        message = (f"the mode is not an exact mechanism (its kinematic load is below λ by more than "
                   f"{_PLASTIC_KINEMATIC:g}, or it bends a member) and {cause}; {what}")
        return self.warn(self.result(self.scaled_mode(dU, dtp), "inexact_mechanism", self.lam),
                         extra=[(RuntimeWarning, message)])
