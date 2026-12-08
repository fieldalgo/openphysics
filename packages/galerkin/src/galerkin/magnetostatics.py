# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D linear magnetostatics on P1 triangles: planar A_z and axisymmetric A_phi, and inductance.

Planar (``coordinate_system="cartesian"``, per metre of depth): the out-of-plane vector
potential A_z(x, y) solves ``-div((1/mu) grad A_z) = J_z`` with B = (dA/dy, -dA/dx).
Axisymmetric (``"axisymmetric"``, the full revolution of an (r, z) mesh): A_phi(r, z)
solves ``curl((1/mu) curl(A_phi e_phi)) = J_phi e_phi`` with B = (-dA/dz, dA/dr + A/r).
``mu = mu0 mu_r``, mu_r real and > 0, constant on each region (linear media).

The axisymmetric unknown is A_phi itself, not the flux function psi = r A_phi: with P1
psi the energy density |grad psi|^2/r is not integrable on a triangle with an edge on
the axis. The weak form is
``int nu (dA/dz dv/dz + (dA/dr + A/r)(dv/dr + v/r)) 2 pi r dr dz``, so its element
matrix holds ``int r grad phi_i . grad phi_j`` (exact by the centroid of the linear r),
``int (dphi_i/dr phi_j + phi_i dphi_j/dr)`` (exact, area/3) and
``int phi_i phi_j / r``. The last is integrated exactly in closed form on triangles
with a vertex on the axis, and on the other triangles exactly along the ray from
their smallest-radius vertex with a 24-point Gauss rule across the rays (its integrand
is analytic there; the error is below 1e-14 of the term on shape-regular meshes). A_phi
= 0 on the axis r = 0 is enforced by the engine on every axis node.

Boundaries: an edge or node tag in ``prescribed_magnetic_vector_potential`` holds A
(a flux wall, normal B = 0 when A is constant); every other exterior edge is natural
(tangential H = 0, a magnetic wall). A planar connected component without a prescribed
node needs exactly one ``reference_magnetic_vector_potential`` node and zero net
current. Conductors are named groups of elements carrying a total current I (A),
distributed as a uniform current density I/S over their meridional or cross-sectional
area S (one turn). See docs/packages/galerkin/magnetostatics.md.
"""
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType
from typing import NamedTuple

import numpy as np
import scipy.sparse as sp
from scipy.constants import mu_0

from .mesh import Mesh
from .core import solve as core_solve
from .core.checks import readonly_copy, real_array
from .core.triangles import triangle_geometry
from ._public import ResultSurface, refuse_text
from . import _electrostatics_p2 as p2
from . import _magnetostatics_p2 as mp2

__all__ = ["MagnetostaticsResult", "AxisymmetricMagnetostaticsResult", "MagnetostaticsIteration",
           "AxisymmetricMagnetostaticsIteration", "MagnetostaticsConvergenceError", "FrohlichBH", "BHCurve",
           "solve_magnetostatics", "inductance_matrix", "incremental_inductance_matrix"]

#: agreement of the energy and flux-linkage routes of the inductance matrix, relative to its largest entry
ROUTE_TOLERANCE = 1e-10
_GAUSS_T = np.polynomial.legendre.leggauss(24)


@dataclass(frozen=True)
class MagnetostaticsResult(ResultSurface):
    """A planar magnetostatic result per metre of depth.

    Fields: magnetic_vector_potential (N,) A_z in Wb/m; magnetic_flux_density (M,2) B in T
    and magnetic_field (M,2) H in A/m per element, (x, y) components;
    relative_permeability (M,); current_density (M,) the element J_z in A/m^2 (the
    conductor currents and current_density together; a callback's value at the
    centroid); magnetic_energy_per_depth, ``int int_0^B H dB'`` in J/m (A^T K A / 2 when linear);
    conductor_element_ids, {name: sorted element ids}; current, {name: A};
    magnetic_coenergy_per_depth, ``int int_0^H B dH'`` in J/m (the energy when linear);
    flux_linkage_per_depth, {name: Wb/m}, ``int J_unit A`` with the conductor's 1 A uniform
    density; secant_inductance_per_depth, {name: H/m}, flux linkage over current (conductors
    with zero current are left out); history, the Newton iterates (MagnetostaticsIteration;
    empty without magnetic_material). With magnetic_material, relative_permeability holds the
    secant B/(mu0 H) of the nonlinear elements. Arrays are independent read-only snapshots in
    the returned mesh's order. ``.units`` maps every quantity field to its SI unit.
    """
    mesh: Mesh
    magnetic_vector_potential: np.ndarray
    magnetic_flux_density: np.ndarray
    magnetic_field: np.ndarray
    relative_permeability: np.ndarray
    current_density: np.ndarray
    magnetic_energy_per_depth: float
    conductor_element_ids: dict
    current: dict
    magnetic_coenergy_per_depth: float = 0.0
    flux_linkage_per_depth: dict = None
    secant_inductance_per_depth: dict = None
    history: tuple = ()

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "energies"
    UNITS = MappingProxyType({
        "magnetic_vector_potential": "Wb/m", "magnetic_flux_density": "T", "magnetic_field": "A/m",
        "relative_permeability": "1", "current_density": "A/m^2", "magnetic_energy_per_depth": "J/m",
        "current": "A", "magnetic_coenergy_per_depth": "J/m", "flux_linkage_per_depth": "Wb/m",
        "secant_inductance_per_depth": "H/m"})


@dataclass(frozen=True)
class AxisymmetricMagnetostaticsResult(ResultSurface):
    """An axisymmetric magnetostatic result on an (r, z) mesh, over the full revolution.

    The fields are those of ``MagnetostaticsResult`` with the energy as a total:
    magnetic_vector_potential (N,) A_phi in Wb/m (0 on the axis);
    magnetic_flux_density (M,2) and magnetic_field (M,2), the (r, z) components at the
    centroids; relative_permeability; current_density (M,) J_phi; magnetic_energy in J;
    conductor_element_ids; current, {name: A} through the (r, z) cross-section;
    magnetic_coenergy (J); flux_linkage {name: Wb}; secant_inductance {name: H}; history
    (AxisymmetricMagnetostaticsIteration). Asking for ``magnetic_energy_per_depth`` raises
    AttributeError that says why.
    """
    mesh: Mesh
    magnetic_vector_potential: np.ndarray
    magnetic_flux_density: np.ndarray
    magnetic_field: np.ndarray
    relative_permeability: np.ndarray
    current_density: np.ndarray
    magnetic_energy: float
    conductor_element_ids: dict
    current: dict
    magnetic_coenergy: float = 0.0
    flux_linkage: dict = None
    secant_inductance: dict = None
    history: tuple = ()

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "energies"
    UNITS = MappingProxyType({
        "magnetic_vector_potential": "Wb/m", "magnetic_flux_density": "T", "magnetic_field": "A/m",
        "relative_permeability": "1", "current_density": "A/m^2", "magnetic_energy": "J", "current": "A",
        "magnetic_coenergy": "J", "flux_linkage": "Wb", "secant_inductance": "H"})


# -- input checks -------------------------------------------------------------------------------

def _coordinate_system(value):
    if value not in ("cartesian", "axisymmetric"):
        raise ValueError("coordinate_system must be 'cartesian' or 'axisymmetric'")
    return value == "axisymmetric"


def _positive_real(value, name):
    if isinstance(value, (complex, np.complexfloating)) or np.iscomplexobj(value):
        raise ValueError(f"{name} must be real: a complex permeability (loss) is outside linear magnetostatics")
    number = real_array(value, name)
    if number.shape != ():
        raise ValueError(f"{name} must be a scalar")
    if not number > 0:
        raise ValueError(f"{name} must be strictly positive")
    return float(number)


# -- nonlinear B-H materials ---------------------------------------------------------------------
# A material curve gives, elementwise for |B| = B >= 0: _h(B) = H (A/m), _dh(B) = dH/dB, _w(B) =
# int_0^B H dB' (J/m^3), _coenergy(B, H) = int_0^H B dH' (J/m^3) and _nu0() = dH/dB at 0.

class FrohlichBH:
    """Single-valued, isotropic B-H curve ``B = mu0 H + H / (a + b H)`` (Froehlich with a vacuum term).

    ``a = 1/(mu0 (mu_i - 1))`` and ``b = 1/B_s``, with initial_relative_permeability ``mu_i > 1`` and
    saturation_flux_density ``B_s > 0`` (T): the initial slope is ``mu0 mu_i``, the iron polarisation
    saturates at ``B_s`` and the slope tends to ``mu0``. ``H(B)`` is the root ``H >= 0`` of
    ``mu0 b H^2 + (mu0 a + 1 - b B) H - a B = 0``: smooth and strictly increasing.
    """

    def __init__(self, *, initial_relative_permeability, saturation_flux_density):
        refuse_text("initial_relative_permeability", initial_relative_permeability)
        refuse_text("saturation_flux_density", saturation_flux_density)
        mu_i = _positive_real(initial_relative_permeability, "initial_relative_permeability")
        if not mu_i > 1:
            raise ValueError("initial_relative_permeability of a FrohlichBH curve must exceed 1")
        self.initial_relative_permeability = mu_i
        self.saturation_flux_density = _positive_real(saturation_flux_density, "saturation_flux_density")
        self._a = 1.0/(mu_0*(mu_i - 1.0))
        self._b = 1.0/self.saturation_flux_density

    def __repr__(self):
        return (f"FrohlichBH(initial_relative_permeability={self.initial_relative_permeability!r}, "
                f"saturation_flux_density={self.saturation_flux_density!r})")

    def _h(self, B):
        B = np.asarray(B, dtype=float)
        a, b = self._a, self._b
        c2, c1, c0 = mu_0*b, mu_0*a + 1.0 - b*B, a*B
        disc = np.sqrt(c1*c1 + 4.0*c2*c0)
        safe = np.where(c1 > 0, c1 + disc, 1.0)
        return np.where(c1 > 0, 2.0*c0/safe, (disc - c1)/(2.0*c2))

    def _dh(self, B):
        H = self._h(B)
        return 1.0/(mu_0 + self._a/(self._a + self._b*H)**2)

    def _w(self, B):
        # int_0^B H dB' = int_0^H h B'(h) dh with B'(h) = mu0 + a/(a + b h)^2: a closed form found
        # independently of the coenergy's (their sum H B is checked):
        # mu0 H^2/2 + (a/b^2) [ln(1 + x) - x/(1 + x)], x = b H / a (a series for x < 0.1).
        a, b = self._a, self._b
        H = self._h(B)
        x = b*H/a
        k = np.arange(2, 40)
        series = np.sum(((-1.0)**k*(k - 1)/k)*np.minimum(x, 0.1)[..., None]**k, axis=-1)
        bracket = np.where(x < 0.1, series, np.log1p(x) - x/(1.0 + x))
        return 0.5*mu_0*H*H + a/(b*b)*bracket

    def _coenergy(self, B, H):
        a, b = self._a, self._b
        H = np.asarray(H, dtype=float)
        # mu0 H^2/2 + H/b - (a/b^2) ln(1 + x) = mu0 H^2/2 + (a/b^2) [x - ln(1 + x)], x = b H / a
        x = b*H/a
        k = np.arange(2, 40)
        series = np.sum(((-1.0)**k/k)*np.minimum(x, 0.1)[..., None]**k, axis=-1)
        return 0.5*mu_0*H*H + a/(b*b)*np.where(x < 0.1, series, x - np.log1p(x))

    def _nu0(self):
        return 1.0/(mu_0*self.initial_relative_permeability)


class BHCurve:
    """Single-valued, isotropic B-H curve from a table: magnetic_flux_density B_k (T) and
    magnetic_field H_k (A/m), both strictly increasing from (0, 0), at least 3 points.

    H(B) is the monotone (shape-preserving) PCHIP interpolant of the table; beyond the last point
    it continues with the vacuum slope, ``H = H_n + (B - B_n)/mu0``, so the last segment's slope
    dB/dH must be at least mu0. The reluctivity is nu = H/B (dH/dB at B = 0).
    """

    def __init__(self, *, magnetic_flux_density, magnetic_field):
        from scipy.interpolate import PchipInterpolator
        refuse_text("magnetic_flux_density", magnetic_flux_density)
        refuse_text("magnetic_field", magnetic_field)
        for name, value in (("magnetic_flux_density", magnetic_flux_density), ("magnetic_field", magnetic_field)):
            if np.iscomplexobj(value):
                raise ValueError(f"BHCurve {name} must be real")
        B = real_array(magnetic_flux_density, "magnetic_flux_density")
        H = real_array(magnetic_field, "magnetic_field")
        if B.ndim != 1 or H.shape != B.shape:
            raise ValueError("BHCurve needs magnetic_flux_density and magnetic_field as 1-D tables of one length")
        if len(B) < 3:
            raise ValueError("BHCurve needs at least 3 points")
        if np.any(B < 0) or np.any(H < 0):
            raise ValueError("BHCurve values must be nonnegative")
        if B[0] != 0 or H[0] != 0:
            raise ValueError("BHCurve must start at (B, H) = (0, 0)")
        if np.any(np.diff(B) <= 0) or np.any(np.diff(H) <= 0):
            raise ValueError("BHCurve magnetic_flux_density and magnetic_field must be strictly increasing")
        if (B[-1] - B[-2])/(H[-1] - H[-2]) < mu_0*(1 - 1e-12):
            raise ValueError("the last BHCurve segment has a slope dB/dH below mu0; extend the table into "
                             "saturation (the curve continues with the slope mu0)")
        self.magnetic_flux_density = readonly_copy(B)
        self.magnetic_field = readonly_copy(H)
        self._H = PchipInterpolator(B, H, extrapolate=False)
        self._dH = self._H.derivative()
        self._W = self._H.antiderivative()

    def _h(self, B):
        B = np.asarray(B, dtype=float)
        top, end = self.magnetic_flux_density[-1], self.magnetic_field[-1]
        return np.where(B > top, end + (B - top)/mu_0, self._H(np.minimum(B, top)))

    def _dh(self, B):
        B = np.asarray(B, dtype=float)
        top = self.magnetic_flux_density[-1]
        return np.where(B > top, 1.0/mu_0, self._dH(np.minimum(B, top)))

    def _w(self, B):
        B = np.asarray(B, dtype=float)
        top, end = self.magnetic_flux_density[-1], self.magnetic_field[-1]
        d = B - top
        return np.where(B > top, float(self._W(top)) + end*d + d*d/(2*mu_0), self._W(np.minimum(B, top)))

    def _coenergy(self, B, H):
        return np.asarray(H)*np.asarray(B) - self._w(B)     # the Legendre transform (no independent form)

    def _nu0(self):
        return float(self._dH(0.0))


def _magnetic_material(mesh, value, relative_permeability):
    """{region index: curve} of magnetic_material, and the element mask of nonlinear elements."""
    if value is None:
        return {}, np.zeros(len(mesh.triangles), dtype=bool)
    if not isinstance(value, Mapping) or not value:
        raise ValueError("magnetic_material must map region names to FrohlichBH or BHCurve curves")
    regions, names = _region_ids(mesh)
    curves = {}
    for name, curve in value.items():
        if name not in names:
            raise ValueError(f"magnetic_material names region {name!r} that is not in mesh.region_names")
        if not isinstance(curve, (FrohlichBH, BHCurve)):
            raise ValueError(f"magnetic_material[{name!r}] must be a FrohlichBH or a BHCurve")
        if isinstance(relative_permeability, Mapping) and name in relative_permeability:
            raise ValueError(f"region {name!r} has both a relative_permeability and a magnetic_material")
        curves[names.index(name)] = curve
    return curves, np.isin(regions, list(curves))


def _element_order(value):
    if isinstance(value, (bool, np.bool_)) or value not in (1, 2):
        raise ValueError("element_order must be 1 (linear P1) or 2 (quadratic P2)")
    return int(value)


def _space(mesh, element_order, curved_edges):
    """None for P1, or the P2 space (curved by curved_edges) for element_order=2."""
    if _element_order(element_order) == 1:
        if curved_edges is not None:
            raise ValueError("curved_edges needs element_order=2")
        return None
    triangle_geometry(mesh)
    return p2.curve(p2.space(mesh), mesh, curved_edges)


def _region_ids(mesh):
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("a region table needs a mesh with regions and region_names")
    return np.asarray(mesh.regions, dtype=int), list(mesh.region_names)


def _relative_permeability(mesh, value, nonlinear=()):
    """(M,) positive real relative permeability from a scalar or an exact region-name table; the regions
    named in ``nonlinear`` (magnetic_material) are left out of the table and get 1 here."""
    if isinstance(value, Mapping):
        regions, names = _region_ids(mesh)
        unknown = [k for k in value if k not in names]
        missing = [n for n in names if n not in value and n not in nonlinear]
        if unknown or missing:
            raise ValueError("relative_permeability regions must match mesh.region_names exactly; "
                             f"missing {missing}, unknown {unknown}")
        table = np.array([1.0 if n in nonlinear else _positive_real(value[n], f"relative_permeability in region {n!r}")
                          for n in names])
        return table[regions]
    if isinstance(value, np.ndarray) and value.ndim > 0:
        raise ValueError("relative_permeability must be a scalar or a region-name table, not an element array")
    return np.full(len(mesh.triangles), _positive_real(value, "relative_permeability"))


def _selection(mesh, selection, name):
    """Sorted element ids of a conductor: a region name, a sequence of region names or element ids."""
    if isinstance(selection, str):
        selection = [selection]
    if isinstance(selection, Sequence) and selection and all(isinstance(s, str) for s in selection):
        regions, names = _region_ids(mesh)
        unknown = [s for s in selection if s not in names]
        if unknown:
            raise ValueError(f"conductor {name!r} names regions {unknown} that are not in mesh.region_names")
        ids = np.flatnonzero(np.isin(regions, [names.index(s) for s in selection]))
    else:
        raw = np.asarray(selection)
        if raw.dtype.kind not in "iu" or raw.ndim != 1:
            raise ValueError(f"conductor {name!r} must be given by region names or a 1-D array of element ids")
        ids = np.unique(raw.astype(int))
        if len(ids) != len(raw):
            raise ValueError(f"conductor {name!r} repeats an element id")
        if len(ids) and (ids[0] < 0 or ids[-1] >= len(mesh.triangles)):
            raise ValueError(f"conductor {name!r} has element ids outside the mesh")
    if not len(ids):
        raise ValueError(f"conductor {name!r} has no elements")
    return ids


def _conductor_sets(mesh, conductors, with_current):
    """{name: (element ids, current)}; conductors must not share elements."""
    if conductors is None:
        return {}
    if not isinstance(conductors, Mapping) or not all(isinstance(k, str) for k in conductors):
        raise ValueError("conductors must map conductor names to " +
                         ("(region names or element ids, current)" if with_current else "region names or element ids"))
    sets, owner = {}, {}
    for name, spec in conductors.items():
        if with_current:
            if not isinstance(spec, tuple) or len(spec) != 2:
                raise ValueError(f"conductor {name!r} must be (region names or element ids, current in A)")
            selection, current = spec
            refuse_text(f"current of conductor {name!r}", current)     # the selection may name regions
            current = float(real_array(current, f"current of conductor {name!r}"))
        else:
            selection, current = spec, 1.0
        ids = _selection(mesh, selection, name)
        for e in ids:
            if int(e) in owner:
                raise ValueError(f"conductors {owner[int(e)]!r} and {name!r} overlap (they share element {int(e)})")
            owner[int(e)] = name
        sets[name] = (ids, current)
    return sets


# -- geometry -----------------------------------------------------------------------------------

def _gradients(nodes, triangles):
    """(M,3,2) gradients of the P1 basis and (M,) areas (counter-clockwise triangles)."""
    p = nodes[triangles]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    det = d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0]
    # rows of the inverse Jacobian: grad lambda_1 and grad lambda_2
    g1 = np.stack([d2[:, 1], -d2[:, 0]], axis=1)/det[:, None]
    g2 = np.stack([-d1[:, 1], d1[:, 0]], axis=1)/det[:, None]
    return np.stack([-g1 - g2, g1, g2], axis=1), 0.5*det


def _ray_integrals(a, b, kmax):
    """``int_0^1 s^k / (a + b s) ds`` for k = 0..kmax (columns), a > 0 and a + b > 0 (arrays).

    A geometric series in x = b/a for |x| <= 1/2; otherwise I_0 = log1p(x)/b and the
    recurrence I_{k+1} = (1/(k+1) - a I_k)/b, whose amplification |a/b| < 2 is mild."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    out = np.empty(a.shape + (kmax + 1,))
    x = np.divide(b, a, out=np.zeros_like(b), where=a > 0)
    small = np.abs(x) <= 0.5
    if np.any(small):
        xs, as_ = x[small], a[small]
        sums = np.zeros((len(xs), kmax + 1))
        power = np.ones_like(xs)
        for n in range(56):                               # 0.5^56 < 1.4e-17
            sums += power[:, None]/(n + 1.0 + np.arange(kmax + 1))[None, :]
            power = power*(-xs)
        out[small] = sums/as_[:, None]
    large = ~small
    if np.any(large):
        al, bl = a[large], b[large]
        value = np.log1p(x[large])/bl
        out[large, 0] = value
        for k in range(kmax):
            value = (1.0/(k + 1) - al*value)/bl
            out[large, k + 1] = value
    return out


def _inverse_radius_mass(nodes, triangles):
    """(M,3,3) ``int_T phi_i phi_j / r dr dz`` of P1 triangles in r >= 0.

    Entries of a vertex on the axis r = 0 are set to 0 (that unknown is held at 0; the
    integral itself diverges). Triangles with one axis vertex are integrated exactly in
    closed form; triangles with two are exact (phi of the third vertex is r/r_k);
    the rest exactly along rays from their smallest-radius vertex and by a 24-point
    Gauss rule across them."""
    p = nodes[triangles]
    r = p[:, :, 0]
    _, area = _gradients(nodes, triangles)
    out = np.zeros((len(triangles), 3, 3))
    on_axis = r == 0
    count = on_axis.sum(axis=1)
    # two axis vertices: phi_k = r / r_k, int r / r_k^2 = area r_bar / r_k^2 = area / (3 r_k)
    for e in np.flatnonzero(count == 2):
        k = int(np.flatnonzero(~on_axis[e])[0])
        out[e, k, k] = area[e]/(3.0*r[e, k])
    # one axis vertex (v0, local order rotated so it is first): lambda_1 = s(1-t), lambda_2 = s t,
    # r = s rho(t), rho = (1-t) r1 + t r2: M_ab = (2A/3) int_0^1 psi_a psi_b / rho dt exactly.
    one = np.flatnonzero(count == 1)
    if len(one):
        first = np.argmax(on_axis[one], axis=1)
        order = (first[:, None] + np.arange(3)[None, :]) % 3
        rr = np.take_along_axis(r[one], order, axis=1)
        r1, r2 = rr[:, 1], rr[:, 2]
        forward = _ray_integrals(r1, r2 - r1, 2)          # int t^k / rho
        backward = _ray_integrals(r2, r1 - r2, 2)         # int (1-t)^k / rho
        local = np.zeros((len(one), 3, 3))
        local[:, 1, 1] = backward[:, 2]
        local[:, 2, 2] = forward[:, 2]
        local[:, 1, 2] = local[:, 2, 1] = forward[:, 1] - forward[:, 2]
        local *= (2.0*area[one]/3.0)[:, None, None]
        block = np.zeros((len(one), 3, 3))
        for i in range(3):
            for j in range(3):
                block[np.arange(len(one)), order[:, i], order[:, j]] = local[:, i, j]
        out[one] = block
    # no axis vertex: Duffy from the smallest-radius vertex v0, lambda_0 = 1-s, lambda_1 = s(1-t),
    # lambda_2 = s t, r = r0 + s beta(t), beta = rho(t) - r0 >= 0, dA = 2A s ds dt.
    rest = np.flatnonzero(count == 0)
    if len(rest):
        first = np.argmin(r[rest], axis=1)
        order = (first[:, None] + np.arange(3)[None, :]) % 3
        rr = np.take_along_axis(r[rest], order, axis=1)
        r0, r1, r2 = rr[:, 0], rr[:, 1], rr[:, 2]
        x, w = _GAUSS_T
        t = (x + 1)/2
        w = w/2
        local = np.zeros((len(rest), 3, 3))
        for tq, wq in zip(t, w):
            beta = (1 - tq)*r1 + tq*r2 - r0
            K = _ray_integrals(r0, beta, 3)               # int s^k / (r0 + s beta), k = 0..3
            s00 = K[:, 1] - 2*K[:, 2] + K[:, 3]           # s (1-s)^2
            s0x = K[:, 2] - K[:, 3]                       # s^2 (1-s)
            sxx = K[:, 3]                                 # s^3
            psi = (1 - tq, tq)
            local[:, 0, 0] += wq*s00
            for a in (0, 1):
                local[:, 0, a + 1] += wq*s0x*psi[a]
                for c in (0, 1):
                    local[:, a + 1, c + 1] += wq*sxx*psi[a]*psi[c]
        local[:, 1, 0], local[:, 2, 0] = local[:, 0, 1], local[:, 0, 2]
        local *= (2.0*area[rest])[:, None, None]
        block = np.zeros((len(rest), 3, 3))
        for i in range(3):
            for j in range(3):
                block[np.arange(len(rest)), order[:, i], order[:, j]] = local[:, i, j]
        out[rest] = block
    return out


def _element_matrices(nodes, triangles, nu, axisymmetric):
    """(M,3,3) element matrices of the weak form, nu = 1/(mu0 mu_r) per element."""
    grad, area = _gradients(nodes, triangles)
    gg = np.einsum("tid,tjd->tij", grad, grad)
    if not axisymmetric:
        return (nu*area)[:, None, None]*gg
    r = nodes[triangles, 0]
    rbar = r.mean(axis=1)
    gr = grad[:, :, 0]
    cross = (area/3.0)[:, None, None]*(gr[:, :, None] + gr[:, None, :])
    mass = _inverse_radius_mass(nodes, triangles)
    return (2*np.pi*nu)[:, None, None]*((area*rbar)[:, None, None]*gg + cross + mass)


def _assemble(nodes, triangles, local, size=None):
    n = len(nodes) if size is None else size
    k = triangles.shape[1]
    rows = np.repeat(triangles, k, axis=1).ravel()
    cols = np.tile(triangles, (1, k)).ravel()
    K = sp.csr_array(sp.coo_array((local.ravel(), (rows, cols)), shape=(n, n)))
    K.sum_duplicates()
    return K


def _load(nodes, triangles, density, axisymmetric, callback=None):
    """``int J phi_i`` (planar, A/m) or ``int J phi_i 2 pi r`` (axisymmetric, A m), exact for J constant
    per element; a callback is sampled at the edge midpoints (exact for quadratic integrands)."""
    _, area = _gradients(nodes, triangles)
    n = len(nodes)
    local = np.zeros((len(triangles), 3))
    if callback is not None:
        p = nodes[triangles]
        for a, b in ((0, 1), (1, 2), (2, 0)):
            mid = 0.5*(p[:, a] + p[:, b])
            value = real_array(callback(mid[:, 0], mid[:, 1]), "current_density callback")
            value = np.broadcast_to(value, (len(triangles),))
            weight = area/3.0*value*0.5*(2*np.pi*mid[:, 0] if axisymmetric else 1.0)
            local[:, a] += weight
            local[:, b] += weight
    if np.any(density != 0):
        if axisymmetric:
            r = nodes[triangles, 0]
            local += 2*np.pi*(density*area)[:, None]*(r.sum(axis=1)[:, None] + r)/12.0
        else:
            local += (density*area/3.0)[:, None]
    return np.bincount(triangles.ravel(), weights=local.ravel(), minlength=n)


def _system_load(system, density, callback=None):
    """The load vector of the system's dofs (P1 nodes, or every P2 dof)."""
    if system.space is None:
        return _load(system.nodes, system.triangles, density, system.axisymmetric, callback)
    local = mp2.element_load(system.mesh, system.space, density, system.axisymmetric, callback)
    return np.bincount(system.cells.ravel(), weights=local.ravel(), minlength=system.size)


def _current_density(mesh, value, axisymmetric):
    """(element constant part, callback or None) of current_density (A/m^2)."""
    count = len(mesh.triangles)
    if value is None:
        return np.zeros(count), None
    if callable(value):
        return np.zeros(count), value
    if isinstance(value, Mapping):
        regions, names = _region_ids(mesh)
        unknown = [k for k in value if k not in names]
        if unknown:
            raise ValueError(f"current_density names regions {unknown} that are not in mesh.region_names")
        table = np.array([float(real_array(value.get(n, 0.0), f"current_density in region {n!r}")) for n in names])
        return table[regions], None
    number = real_array(value, "current_density")
    if number.shape != ():
        raise ValueError("current_density must be a scalar, a region-name table or a callback (x, y) -> J")
    return np.full(count, float(number)), None


def _prescribed(mesh, data, axisymmetric, space=None):
    """{dof: A} of prescribed_magnetic_vector_potential ({tag: Wb/m or callback (x, y) -> Wb/m}); with a P2
    ``space`` an edge tag also holds its edges' midpoint dofs (a callback is read at the midpoint, on the
    circle for a curved edge) and a node tag every edge between two of its nodes."""
    if data is None:
        return {}
    if not isinstance(data, Mapping):
        raise ValueError("prescribed_magnetic_vector_potential must map boundary edge or node tags to values")
    held = {}
    nodes = mesh.nodes
    points = nodes if space is None else np.concatenate([nodes, nodes[space.edges].mean(axis=1)])
    if space is not None and space.moved:
        for dof, point in space.moved.items():
            points[dof] = point
    for tag, value in data.items():
        if tag in mesh.boundary_edges:
            edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
            ids = np.unique(edges)
            if axisymmetric and len(edges) and np.all(nodes[edges, 0] == 0):
                raise ValueError(f"prescribed_magnetic_vector_potential tag {tag!r} lies only on the symmetry "
                                 "axis r = 0, where A_phi = 0 is already enforced; prescribe A on a boundary "
                                 "with r > 0")
            if space is not None and len(edges):
                ids = np.concatenate([ids, [space.edge_dof[(int(a), int(b))] for a, b in np.sort(edges, axis=1)]])
        elif tag in mesh.boundary:
            ids = np.unique(np.asarray(mesh.boundary[tag], dtype=int))
            if axisymmetric and len(ids) and np.all(nodes[ids, 0] == 0):
                raise ValueError(f"prescribed_magnetic_vector_potential tag {tag!r} lies only on the symmetry "
                                 "axis r = 0, where A_phi = 0 is already enforced; prescribe A on a boundary "
                                 "with r > 0")
            if space is not None and len(ids):
                ids = p2.extend(space, ids)
        else:
            raise ValueError(f"prescribed_magnetic_vector_potential tag {tag!r} is not a tag of "
                             "mesh.boundary_edges or mesh.boundary")
        if not len(ids):
            raise ValueError(f"prescribed_magnetic_vector_potential tag {tag!r} has no nodes")
        if callable(value):
            values = real_array(value(points[ids, 0], points[ids, 1]), f"prescribed_magnetic_vector_potential[{tag!r}]")
            values = np.broadcast_to(values, ids.shape)
        else:
            values = np.full(len(ids), float(real_array(value, f"prescribed_magnetic_vector_potential[{tag!r}]")))
        for i, v in zip(ids, values):
            i = int(i)
            if i in held and held[i] != v:
                raise ValueError(f"prescribed_magnetic_vector_potential gives node {i} two values")
            held[i] = float(v)
    return held


def _reference(data, n):
    if data is None:
        return {}
    if not isinstance(data, Mapping):
        raise ValueError("reference_magnetic_vector_potential must map node ids to values")
    out = {}
    for node, value in data.items():
        if isinstance(node, (bool, np.bool_)) or not isinstance(node, (int, np.integer)) or not 0 <= node < n:
            raise ValueError("reference_magnetic_vector_potential keys must be node ids of the mesh")
        out[int(node)] = float(real_array(value, "reference_magnetic_vector_potential"))
    return out


# -- the solve ----------------------------------------------------------------------------------

class _System:
    """The assembled operator and the held nodes of one mesh, permeability and boundary set."""

    def __init__(self, mesh, mu_r, axisymmetric, prescribed, reference, require_anchor_only=False, space=None):
        p, t, _area, _boundary, count, labels = triangle_geometry(mesh)
        if axisymmetric and np.any(p[:, 0] < 0):
            raise ValueError("axisymmetric radius r must be nonnegative")
        self.nodes, self.triangles, self.count = p, t, count
        self.axisymmetric = axisymmetric
        self.nu = 1.0/(mu_0*mu_r)
        self.space, self.mesh = space, mesh
        if space is None:
            self.labels = labels
            self.cells, self.size = t, len(p)
            self.K = _assemble(p, t, _element_matrices(p, t, self.nu, axisymmetric))
            self._grad, self._area = _gradients(p, t)
            self._mass = _inverse_radius_mass(p, t) if axisymmetric else None
            on_axis = np.flatnonzero(p[:, 0] == 0)
        else:
            self.labels = p2.labels(space, labels)
            self.cells, self.size = space.cells, space.size
            self._local = mp2.element_matrices(mesh, space, self.nu, axisymmetric)
            self.K = _assemble(p, space.cells, self._local, space.size)
            on_axis = np.flatnonzero(mp2.axis_dofs(p, space)) if axisymmetric else np.array([], dtype=int)
        labels = self.labels
        if not np.all(np.isfinite(self.K.data)):
            raise ValueError("assembled magnetostatic operator exceeds floating-point range")
        held = dict(prescribed)
        if axisymmetric:
            if reference:
                raise ValueError("reference_magnetic_vector_potential is planar only: the axis A_phi = 0 (or a "
                                 "prescribed boundary) fixes the axisymmetric potential")
            for i in on_axis:
                if held.get(int(i), 0.0) != 0.0:
                    raise ValueError("prescribed_magnetic_vector_potential must be 0 on the symmetry axis r = 0 "
                                     f"(node {int(i)}), where A_phi vanishes")
                held[int(i)] = 0.0
        anchored = np.zeros(count, dtype=bool)
        if held:
            anchored[labels[np.array(sorted(held), dtype=int)]] = True
        for node in reference:
            if node in held:
                raise ValueError("reference_magnetic_vector_potential is unnecessary on a prescribed node")
        self.gauged = []
        for component in range(count):
            selected = [node for node in reference if labels[node] == component]
            if anchored[component]:
                if selected:
                    raise ValueError("reference_magnetic_vector_potential is unnecessary on a component with a "
                                     "prescribed magnetic vector potential")
                continue
            if axisymmetric:
                raise ValueError(f"component {component} neither touches the symmetry axis nor has a prescribed "
                                 "magnetic vector potential: its potential is not determined (A_phi = c/r is "
                                 "free); prescribe A on one of its boundaries")
            if require_anchor_only:
                raise ValueError(f"component {component} has only natural boundaries: a single conductor's "
                                 "current has no return path there; prescribe A (a flux wall) or compute the "
                                 "inductance of a go-and-return pair from solve_magnetostatics' energy")
            if len(selected) != 1:
                raise ValueError(f"component {component} has only natural boundaries: exactly one "
                                 "reference_magnetic_vector_potential node is required there (a gauge)")
            held[selected[0]] = reference[selected[0]]
            self.gauged.append(component)
        self.held = held
        self.fixed = np.array(sorted(held), dtype=int)
        self.cache = {}

    def solve(self, load):
        labels = self.labels
        for component in self.gauged:
            nodes = labels == component
            if abs(load[nodes].sum()) > 1e-12*max(np.abs(load[nodes]).sum(), np.finfo(float).tiny):
                raise ValueError(f"component {component} has only natural boundaries and a nonzero net current; "
                                 "its currents must sum to zero (a return conductor)")
        bc = {(node,): value for node, value in self.held.items()}
        try:
            A = core_solve.scipy_solve_dirichlet(self.K, load, bc, factor=True, cache=self.cache)
        except (RuntimeError, ValueError) as exc:
            raise ValueError("singular or ill-conditioned magnetostatic system") from exc
        residual = self.K@A - load
        free = np.setdiff1d(np.arange(len(A)), self.fixed)
        scale = max(np.max(abs(self.K)@np.abs(A) + np.abs(load)), np.finfo(float).tiny)
        if not np.all(np.isfinite(A)) or (len(free) and np.max(np.abs(residual[free])) > 1e-10*scale):
            raise ValueError("magnetostatic solve failed the normalized free residual tolerance")
        return A

    def quadratic_energy(self, A):
        """``A^T K A / 2`` summed element by element from the gradients, without the cancellation of
        the assembled form (its entries grow as 1/h on stretched cells while the energy does not)."""
        if self.space is not None:
            return 0.5*float(np.sum(np.einsum("ti,tij,tj->t", A[self.cells], self._local, A[self.cells])))
        local = A[self.triangles]
        g = np.einsum("ti,tid->td", local, self._grad)
        if not self.axisymmetric:
            return 0.5*float(np.sum(self.nu*self._area*np.einsum("td,td->t", g, g)))
        rbar = self.nodes[self.triangles, 0].mean(axis=1)
        mass = np.einsum("ti,tij,tj->t", local, self._mass, local)
        density = (self._area*rbar*np.einsum("td,td->t", g, g) + 2.0*self._area*g[:, 0]*local.mean(axis=1) + mass)
        return float(np.pi*np.sum(self.nu*density))

    def fields(self, A, mu_r):
        if self.space is not None:
            B = mp2.centroid_fields(self.mesh, self.space, A, self.axisymmetric)
            return B, B/(mu_0*mu_r)[:, None]
        grad, _ = _gradients(self.nodes, self.triangles)
        g = np.einsum("ti,tid->td", A[self.triangles], grad)
        if self.axisymmetric:
            rc = self.nodes[self.triangles, 0].mean(axis=1)
            ac = A[self.triangles].mean(axis=1)
            B = np.stack([-g[:, 1], g[:, 0] + ac/rc], axis=1)
        else:
            B = np.stack([g[:, 1], -g[:, 0]], axis=1)
        H = B/(mu_0*mu_r)[:, None]
        return B, H


# -- nonlinear solve ----------------------------------------------------------------------------

class MagnetostaticsConvergenceError(RuntimeError):
    """The Newton iteration of a nonlinear magnetostatic solve did not converge; no result.

    ``reason`` is the message, ``history`` the completed iteration records (MagnetostaticsIteration
    or AxisymmetricMagnetostaticsIteration) and ``last_magnetic_vector_potential`` a read-only copy
    of the last iterate's nodal A in Wb/m (the keyword ``magnetic_vector_potential``).
    """

    def __init__(self, reason, history, *, magnetic_vector_potential):
        refuse_text("magnetic_vector_potential", magnetic_vector_potential)
        super().__init__(reason)
        self.reason = reason
        self.history = tuple(history)
        self.last_magnetic_vector_potential = readonly_copy(np.asarray(magnetic_vector_potential, dtype=float))


@dataclass(frozen=True)
class MagnetostaticsIteration(ResultSurface):
    """One Newton iterate of a planar nonlinear solve: iteration_count (1 is the linear start),
    relative_residual (largest free nodal residual over the load scale), relative_update (the
    largest entry of the Newton correction computed at this iterate over the largest |A|),
    line_search_fraction (the fraction of the previous correction that led here; 1 for the start
    and for full Newton steps) and magnetic_energy_per_depth (J/m) of the iterate."""
    iteration_count: int
    relative_residual: float
    relative_update: float
    line_search_fraction: float
    magnetic_energy_per_depth: float

    BASIS = "planar"
    PER_DEPTH_KIND = "energies"
    UNITS = MappingProxyType({"iteration_count": "1", "relative_residual": "1", "relative_update": "1",
                              "line_search_fraction": "1", "magnetic_energy_per_depth": "J/m"})


@dataclass(frozen=True)
class AxisymmetricMagnetostaticsIteration(ResultSurface):
    """MagnetostaticsIteration of an axisymmetric solve: the energy is magnetic_energy (J)."""
    iteration_count: int
    relative_residual: float
    relative_update: float
    line_search_fraction: float
    magnetic_energy: float

    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "energies"
    UNITS = MappingProxyType({"iteration_count": "1", "relative_residual": "1", "relative_update": "1",
                              "line_search_fraction": "1", "magnetic_energy": "J"})


#: convergence of the Newton iteration: the free residual over the load scale, and the update over |A|
NEWTON_TOLERANCE = 1e-10
_ARMIJO = 1e-4
_HALVINGS = 30


class _Nonlinear:
    """The nonlinear part of the energy on the elements of magnetic_material.

    The functional is ``1/2 A^T K0 A + sum_e V_e [w(B_e) - nu0_e B_e^2/2] - f.A``: K0 is the exact linear
    operator with the curve's initial reluctivity nu0 = dH/dB(0) on those elements, B_e the centroid
    flux density (constant on a planar P1 element) and V_e the element volume (area, or 2 pi r_c area).
    A linear curve makes the correction vanish identically, so the linear operator is reproduced.
    """

    def __init__(self, system, curves, mask, regions):
        grad, area = _gradients(system.nodes, system.triangles)
        self.elements = np.flatnonzero(mask)
        g = grad[self.elements]
        tri = system.triangles[self.elements]
        G = np.empty((len(self.elements), 2, 3))
        if system.axisymmetric:
            rc = system.nodes[tri, 0].mean(axis=1)
            G[:, 0, :] = -g[:, :, 1]
            G[:, 1, :] = g[:, :, 0] + (1.0/(3.0*rc))[:, None]
            self.volume = 2*np.pi*rc*area[self.elements]
        else:
            G[:, 0, :] = g[:, :, 1]
            G[:, 1, :] = -g[:, :, 0]
            self.volume = area[self.elements]
        self.G, self.tri, self.n = G, tri, len(system.nodes)
        self.groups = [(curve, np.flatnonzero(regions[self.elements] == index)) for index, curve in curves.items()]
        self.nu0 = np.empty(len(self.elements))
        for curve, local in self.groups:
            self.nu0[local] = curve._nu0()

    def flux_density(self, A):
        return np.einsum("eki,ei->ek", self.G, A[self.tri])

    def material(self, A):
        """(B (E,2), |B|, H, dH/dB, w) on the nonlinear elements."""
        B = self.flux_density(A)
        size = np.linalg.norm(B, axis=1)
        H, dH, w = np.empty_like(size), np.empty_like(size), np.empty_like(size)
        for curve, local in self.groups:
            H[local], dH[local], w[local] = curve._h(size[local]), curve._dh(size[local]), curve._w(size[local])
        return B, size, H, dH, w

    def reluctivity(self, size, H, dH):
        return np.where(size > 0, H/np.where(size > 0, size, 1.0), dH)

    def _local_force(self, A, state=None):
        B, size, H, dH, _ = state or self.material(A)
        nu = self.reluctivity(size, H, dH)
        return (self.volume*(nu - self.nu0))[:, None]*np.einsum("eki,ek->ei", self.G, B)

    def force(self, A, state=None):
        local = self._local_force(A, state)
        return np.bincount(self.tri.ravel(), weights=local.ravel(), minlength=self.n)

    def force_scale(self, A, state=None):
        """Per dof, the sum of |element contribution| the assembled force adds up."""
        return np.bincount(self.tri.ravel(), weights=np.abs(self._local_force(A, state)).ravel(), minlength=self.n)

    def energy_scale(self, A, state=None):
        """The sum of |terms| of energy(): sum |V| (|w| + nu0 |B|^2/2)."""
        _, size, _, _, w = state or self.material(A)
        return float(np.sum(np.abs(self.volume)*(np.abs(w) + 0.5*self.nu0*size*size)))

    def tangent(self, A, state=None):
        B, size, H, dH, _ = state or self.material(A)
        nu = self.reluctivity(size, H, dH)
        unit = np.where(size[:, None] > 0, B/np.where(size > 0, size, 1.0)[:, None], 0.0)
        M = (nu - self.nu0)[:, None, None]*np.eye(2)[None] + (dH - nu)[:, None, None]*np.einsum("ek,el->ekl", unit, unit)
        local = self.volume[:, None, None]*np.einsum("eki,ekl,elj->eij", self.G, M, self.G)
        return _assemble(np.zeros((self.n, 2)), self.tri, local)

    def energy(self, A, state=None):
        B, size, _, _, w = state or self.material(A)
        return float(np.sum(self.volume*(w - 0.5*self.nu0*size*size)))

    def coenergy(self, A, state=None):
        B, size, H, _, _ = state or self.material(A)
        wstar = np.empty_like(size)
        for curve, local in self.groups:
            wstar[local] = curve._coenergy(size[local], H[local])
        return float(np.sum(self.volume*(wstar - 0.5*self.nu0*size*size)))

    def work(self, A, state=None):
        """``int B.H dV`` of the correction: sum V (nu - nu0) |B|^2."""
        B, size, H, dH, _ = state or self.material(A)
        return float(np.sum(self.volume*(self.reluctivity(size, H, dH) - self.nu0)*size*size))


class _NonlinearP2(_Nonlinear):
    """The nonlinear part of the energy on P2 elements of magnetic_material (straight or isoparametric).

    The correction ``sum_e sum_q W_eq [w(|B_eq|) - nu0_e |B_eq|^2/2]`` is evaluated at the six points of
    Dunavant's degree-4 rule on every element: B_eq from the P2 gradients (planar (dA/dy, -dA/dx),
    axisymmetric (-dA/dz, dA/dr + A/r_q)), W_eq the rule weight times the element's Jacobian (area, or
    |det J|/2 on a curved element) and times 2 pi r_q when axisymmetric. Its gradient and Hessian are exact,
    so Newton is exact on this discrete energy; a linear curve makes the correction vanish identically.
    """

    def __init__(self, system, curves, mask, regions):
        from .core.quadrature import triangle_symmetric_rule
        bary, weights = triangle_symmetric_rule(4)
        self.elements = np.flatnonzero(mask)
        space, mesh = system.space, system.mesh
        if space.geometry is None:
            grad, area, _, _, _ = p2._geometry(mesh)
            g = p2._basis_gradients(grad[self.elements], bary)                       # (E, Q, 6, 2)
            corners = np.asarray(mesh.nodes)[np.asarray(mesh.triangles)[self.elements]]
            points = np.einsum("qa,ead->eqd", bary, corners)
            W = weights[None, :]*area[self.elements][:, None]
        else:
            points, g, det = p2._iso(space.geometry[self.elements], bary)
            W = weights[None, :]*det/2
        phi = p2._basis(bary)                                                         # (Q, 6)
        G = np.empty(g.shape[:2] + (2, 6))
        if system.axisymmetric:
            r = points[..., 0]
            G[..., 0, :] = -g[..., 1]
            G[..., 1, :] = g[..., 0] + phi[None, :, :]/r[..., None]
            W = W*2*np.pi*r
        else:
            G[..., 0, :] = g[..., 1]
            G[..., 1, :] = -g[..., 0]
        self.G, self.W = G, W
        self.tri = space.cells[self.elements]
        self.n = system.size
        self.groups = [(curve, np.flatnonzero(regions[self.elements] == index)) for index, curve in curves.items()]
        self.nu0 = np.empty(len(self.elements))
        for curve, local in self.groups:
            self.nu0[local] = curve._nu0()

    def flux_density(self, A):
        return np.einsum("eqki,ei->eqk", self.G, A[self.tri])

    def material(self, A):
        """(B (E, Q, 2), |B|, H, dH/dB, w) at the quadrature points of the nonlinear elements."""
        B = self.flux_density(A)
        size = np.linalg.norm(B, axis=-1)
        H, dH, w = np.empty_like(size), np.empty_like(size), np.empty_like(size)
        for curve, local in self.groups:
            s_ = size[local]
            H[local], dH[local], w[local] = curve._h(s_), curve._dh(s_), curve._w(s_)
        return B, size, H, dH, w

    def _local_force(self, A, state=None):
        B, size, H, dH, _ = state or self.material(A)
        nu = self.reluctivity(size, H, dH)
        return np.einsum("eq,eqki,eqk->ei", self.W*(nu - self.nu0[:, None]), self.G, B)

    def energy_scale(self, A, state=None):
        _, size, _, _, w = state or self.material(A)
        return float(np.sum(np.abs(self.W)*(np.abs(w) + 0.5*self.nu0[:, None]*size*size)))

    def tangent(self, A, state=None):
        B, size, H, dH, _ = state or self.material(A)
        nu = self.reluctivity(size, H, dH)
        unit = np.where(size[..., None] > 0, B/np.where(size > 0, size, 1.0)[..., None], 0.0)
        M = ((nu - self.nu0[:, None])[..., None, None]*np.eye(2)
             + (dH - nu)[..., None, None]*np.einsum("eqk,eql->eqkl", unit, unit))
        local = np.einsum("eq,eqki,eqkl,eqlj->eij", self.W, self.G, M, self.G)
        return _assemble(np.zeros((self.n, 2)), self.tri, local, self.n)

    def energy(self, A, state=None):
        B, size, _, _, w = state or self.material(A)
        return float(np.sum(self.W*(w - 0.5*self.nu0[:, None]*size*size)))

    def coenergy(self, A, state=None):
        B, size, H, _, _ = state or self.material(A)
        wstar = np.empty_like(size)
        for curve, local in self.groups:
            wstar[local] = curve._coenergy(size[local], H[local])
        return float(np.sum(self.W*(wstar - 0.5*self.nu0[:, None]*size*size)))

    def work(self, A, state=None):
        B, size, H, dH, _ = state or self.material(A)
        return float(np.sum(self.W*(self.reluctivity(size, H, dH) - self.nu0[:, None])*size*size))


def _free_solve(matrix, rhs, free):
    from scipy.sparse.linalg import splu
    out = np.zeros(matrix.shape[0])
    if len(free):
        block = sp.csc_array(matrix[free][:, free])
        try:
            out[free] = splu(block).solve(rhs[free])
        except RuntimeError as exc:
            raise ValueError("singular or ill-conditioned magnetostatic tangent system") from exc
    return out


#: the rounding-floor stop: every free |r_i| <= _FLOOR * eps * s_i, s_i the sum of |terms| r_i adds up
_FLOOR = 8.0
#: the line search takes a full step whose energy change is within _FLOOR_ENERGY * eps * (sum of |terms|)
#: only if the trial is itself within the rounding floor
_FLOOR_ENERGY = 1.0
#: an iterate the NEWTON_TOLERANCE criteria accept above the floor is followed by at most this many more
_FLOOR_CONTINUE = 3


def _floor_ratio(system, nonlinear, load, absK, free, A, state, residual):
    """max over free i of |r_i|/(eps s_i), s_i = sum_j |K0_ij||A_j| + sum_e |g_e,i| + |f_i| (0/0 counts as 0)."""
    if not len(free):
        return 0.0, 0.0
    scale = (absK@np.abs(A) + nonlinear.force_scale(A, state) + np.abs(load))[free]
    r = np.abs(residual[free])
    eps = np.finfo(float).eps
    ratio = np.where(r == 0, 0.0, r/np.where(scale > 0, eps*scale, np.finfo(float).tiny))
    return float(np.max(ratio)), float(np.max(scale))


def _floor_step(system, nonlinear, load, absK, free, A, state, current, trial, trial_state, value):
    """The line-search extension: the full step is taken when its energy change is within rounding
    (_FLOOR_ENERGY eps times the larger sum of |terms| of the functional) and the trial is itself within
    the rounding floor."""
    def functional_scale(A, state):
        return (0.5*float(np.abs(A)@(absK@np.abs(A))) + nonlinear.energy_scale(A, state)
                + float(np.sum(np.abs(load*A))))
    eps = np.finfo(float).eps
    if abs(value - current) > _FLOOR_ENERGY*eps*max(functional_scale(A, state), functional_scale(trial, trial_state)):
        return False
    residual = system.K@trial + nonlinear.force(trial, trial_state) - load
    return _floor_ratio(system, nonlinear, load, absK, free, trial, trial_state, residual)[0] <= _FLOOR


def _newton(system, nonlinear, load, iteration_limit, record, start=None):
    """Newton with an Armijo line search on the energy functional, from the linear (nu0) solve.

    At each iterate the Newton correction is computed; the iteration stops at the first iterate whose
    free residual is within the rounding floor (every |r_i| <= _FLOOR eps s_i, s_i the sum of the
    absolute terms r_i adds up); that iterate is returned (the correction is not applied). The floor
    stop does not look at the correction. An iterate whose free residual (over the load scale) and
    correction (over the largest |A|) are both at most NEWTON_TOLERANCE but which is above the floor
    is accepted only provisionally: up to _FLOOR_CONTINUE more iterates (not counted in
    iteration_limit) are taken, and the first one within the floor is returned; if none is, or the
    line search fails among them, the provisionally accepted iterate is returned with the history as
    it was there. ``start`` (tests only) replaces the linear solve as the first iterate.
    ``_newton.last`` holds how the last call stopped."""
    A = np.array(system.solve(load) if start is None else start, dtype=float)
    free = np.setdiff1d(np.arange(len(A)), system.fixed)
    absK = abs(system.K)
    history, fraction, extended = [], 1.0, 0
    accepted, continued, count = None, 0, 0

    def functional(A, state):
        return system.quadratic_energy(A) + nonlinear.energy(A, state) - float(load@A)

    def finish(result, last):
        _newton.last = last
        return result

    while True:
        count += 1
        if accepted is None and count > iteration_limit:
            break
        if accepted is not None:
            continued += 1
        state = nonlinear.material(A)
        internal = system.K@A + nonlinear.force(A, state)
        residual = internal - load
        scale = max(np.max(absK@np.abs(A) + np.abs(load) + np.abs(internal - system.K@A)), np.finfo(float).tiny)
        relative = float(np.max(np.abs(residual[free]))/scale) if len(free) else 0.0
        if not np.isfinite(relative):
            if accepted is not None:
                return finish(*accepted)
            raise MagnetostaticsConvergenceError(f"nonfinite residual at iteration {count}", history,
                                                 magnetic_vector_potential=A)
        step = _free_solve(system.K + nonlinear.tangent(A, state), -residual, free)
        update = float(np.max(np.abs(step))/max(np.max(np.abs(A)), np.finfo(float).tiny))
        current = functional(A, state)
        history.append(record(count, relative, update, fraction, current + float(load@A)))
        floor, largest = _floor_ratio(system, nonlinear, load, absK, free, A, state, residual)
        last = dict(stop="floor", iterates=count, relative=relative, update=update, floor=floor,
                    scale_ratio=largest/scale, extension=extended, continued=continued, floor_reached=True)
        if floor <= _FLOOR:
            return finish((A, tuple(history), state), last)
        if accepted is None and relative <= NEWTON_TOLERANCE and update <= NEWTON_TOLERANCE:
            accepted = ((A, tuple(history), state), dict(last, stop="tolerance", floor_reached=False))
        if accepted is not None and continued >= _FLOOR_CONTINUE:
            return finish(*accepted)
        slope = float(residual@step)
        fraction = 1.0
        for _ in range(_HALVINGS):
            trial = A + fraction*step
            trial_state = nonlinear.material(trial)
            value = functional(trial, trial_state)
            # near convergence the functional changes below round-off; the full step is then taken
            if value <= current + _ARMIJO*fraction*slope or abs(slope) <= 1e-13*max(abs(current), 1e-300):
                break
            if fraction == 1.0 and _floor_step(system, nonlinear, load, absK, free, A, state, current,
                                               trial, trial_state, value):
                extended += 1
                break
            fraction *= 0.5
        else:
            if accepted is not None:
                return finish(*accepted)
            raise MagnetostaticsConvergenceError(
                f"the line search found no decrease of the energy after {_HALVINGS} halvings at iteration "
                f"{count}", history, magnetic_vector_potential=A)
        A = trial
    raise MagnetostaticsConvergenceError(
        f"Newton did not reach the rounding floor, or a relative residual and correction of "
        f"{NEWTON_TOLERANCE:g}, within iteration_limit = {iteration_limit} iterates", history,
        magnetic_vector_potential=A)


_newton.last = {}


def _snapshot(mesh):
    copy = Mesh(mesh.nodes.copy(), mesh.triangles.copy(),
                {k: v.copy() for k, v in mesh.boundary.items()},
                {k: v.copy() for k, v in mesh.boundary_edges.items()},
                None if mesh.regions is None else mesh.regions.copy(), mesh.region_names)
    for a in [copy.nodes, copy.triangles, copy.regions, *copy.boundary.values(), *copy.boundary_edges.values()]:
        if a is not None:
            a.flags.writeable = False
    return copy


def _refuse_text(**values):
    for name, value in values.items():
        refuse_text(name, value)


def solve_magnetostatics(mesh, *, relative_permeability, conductors=None, current_density=None,
                         prescribed_magnetic_vector_potential=None, reference_magnetic_vector_potential=None,
                         coordinate_system="cartesian", magnetic_material=None, iteration_limit=50, element_order=1,
                         curved_edges=None):
    """Solve 2D linear magnetostatics on a conforming P1 mesh in metres, in SI.

    relative_permeability: mu_r, a positive real scalar or an exact region-name table.
        Complex values (loss), element arrays and values <= 0 are refused.
    conductors: ``{name: (selection, current)}``: a region name, a list of region names
        or a 1-D array of element ids, and the total current I in A through its cross
        section, spread uniformly (J = I / area). Conductors must not share elements.
    current_density: an additional out-of-plane J in A/m^2: a scalar, a region table
        (regions left out carry none) or a callback ``(x, y) -> J`` (``(r, z)``
        axisymmetric) sampled at the edge midpoints.
    prescribed_magnetic_vector_potential: ``{tag: A}`` in Wb/m for tags of
        mesh.boundary_edges (or node tags of mesh.boundary), a constant or a callback
        ``(x, y) -> A`` at the tag's nodes. A constant A is a flux wall (normal B = 0).
        Every other exterior boundary is natural (tangential H = 0).
    reference_magnetic_vector_potential: ``{node: A}``, planar only: exactly one gauge
        node per connected component without a prescribed node; such a component must
        carry zero net current (to 1e-12 of the sum of the absolute nodal currents).
    coordinate_system: "cartesian" (per metre of depth) or "axisymmetric" ((r, z),
        r >= 0, the full revolution). Axisymmetric: A_phi = 0 is enforced on every axis
        node; a prescribed tag lying only on the axis, a nonzero prescribed value on the
        axis and a component that neither touches the axis nor has a prescribed node are
        refused.

    magnetic_material: ``{region name: FrohlichBH or BHCurve}``, nonlinear single-valued
        isotropic B-H curves; these regions take no relative_permeability. The solve is then a
        Newton iteration on the energy functional with an Armijo line search, started from the
        linear solve with each curve's initial permeability, and stops when the free residual
        (over the load scale) and the last update (over the largest |A|) are both at most 1e-10.
        The reluctivity of a nonlinear element is that of its centroid B.
    element_order: 1 (linear P1, the default) or 2 (quadratic P2 on straight-sided triangles, linear
        media only): the unknowns are the nodes and the edge midpoints; the result keeps its shape
        (A at the nodes, B and H at the centroids). curved_edges (element_order=2): {tag of
        mesh.boundary_edges: (center, radius)} or "from-mesh", circles on which those edges lie;
        their triangles become isoparametric (an axisymmetric one may not touch the axis).
    iteration_limit: the most Newton iterates (the linear start counts as the first); a
        MagnetostaticsConvergenceError (``reason``, ``history``,
        ``last_magnetic_vector_potential``) is raised when they are spent.

    Returns a MagnetostaticsResult (energy per metre of depth, J/m) or an
    AxisymmetricMagnetostaticsResult (energy over the revolution, J). A str for a
    quantity raises TypeError (SI numbers only).
    """
    point = _operating_point(mesh, relative_permeability, conductors, current_density,
                             prescribed_magnetic_vector_potential, reference_magnetic_vector_potential,
                             coordinate_system, magnetic_material, iteration_limit, element_order=element_order,
                             curved_edges=curved_edges)
    return point.result


class _Point(NamedTuple):
    result: object
    system: object
    nonlinear: object
    state: object
    A: np.ndarray
    unit_loads: dict


def _operating_point(mesh, relative_permeability, conductors, current_density, prescribed_magnetic_vector_potential,
                     reference_magnetic_vector_potential, coordinate_system, magnetic_material, iteration_limit,
                     require_anchor_only=False, element_order=1, curved_edges=None):
    _refuse_text(relative_permeability=relative_permeability, current_density=current_density,
                 prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential,
                 reference_magnetic_vector_potential=reference_magnetic_vector_potential,
                 iteration_limit=iteration_limit)
    axisymmetric = _coordinate_system(coordinate_system)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    if isinstance(iteration_limit, (bool, np.bool_)) or not isinstance(iteration_limit, (int, np.integer)) \
            or iteration_limit < 1:
        raise ValueError("iteration_limit must be a positive integer")
    space = _space(mesh, element_order, curved_edges)
    curves, mask = _magnetic_material(mesh, magnetic_material, relative_permeability)
    names = [] if not curves else [mesh.region_names[i] for i in curves]
    mu_r = _relative_permeability(mesh, relative_permeability, names)
    regions = None if mesh.regions is None else np.asarray(mesh.regions, dtype=int)
    for index, curve in curves.items():
        mu_r[regions == index] = 1.0/(mu_0*curve._nu0())       # the operator K0 holds the initial reluctivity
    sets = _conductor_sets(mesh, conductors, with_current=True)
    density, callback = _current_density(mesh, current_density, axisymmetric)
    _, area = _gradients(mesh.nodes, mesh.triangles)
    if space is not None and space.geometry is not None:
        # curved (isoparametric) triangles: a conductor's uniform density is its current over its curved area
        from .core.quadrature import triangle_product_rule
        bary, weights = triangle_product_rule()
        curved = np.zeros(len(space.cells), dtype=bool)
        for dof in space.moved:
            curved |= np.any(space.cells == dof, axis=1)
        area = area.copy()
        area[curved] = np.sum(weights[None, :]*p2._iso(space.geometry[curved], bary)[2]/2, axis=1)
    element_j = density.copy()
    for ids, current in sets.values():
        element_j[ids] += current/area[ids].sum()
    prescribed = _prescribed(mesh, prescribed_magnetic_vector_potential, axisymmetric, space)
    reference = _reference(reference_magnetic_vector_potential, len(mesh.nodes))
    system = _System(mesh, mu_r, axisymmetric, prescribed, reference, require_anchor_only=require_anchor_only,
                     space=space)
    load = _system_load(system, element_j, callback)
    if not np.all(np.isfinite(load)):
        raise ValueError("assembled current exceeds floating-point range")
    nonlinear = None if not curves else (_Nonlinear if space is None else _NonlinearP2)(system, curves, mask, regions)
    Iteration = AxisymmetricMagnetostaticsIteration if axisymmetric else MagnetostaticsIteration
    if nonlinear is None:
        A, history, state = system.solve(load), (), None
        energy = coenergy = system.quadratic_energy(A)
    else:
        A, history, state = _newton(system, nonlinear, load, int(iteration_limit),
                                    lambda *values: Iteration(*values))
        quadratic = system.quadratic_energy(A)
        energy = quadratic + nonlinear.energy(A, state)
        coenergy = quadratic + nonlinear.coenergy(A, state)
    B, H = system.fields(A, mu_r)
    mu_out = mu_r.copy()
    if nonlinear is not None and space is None:
        Bn, size, Hn, dH, _ = state
        nu = nonlinear.reluctivity(size, Hn, dH)
        B[nonlinear.elements] = Bn
        H[nonlinear.elements] = nu[:, None]*Bn
        mu_out[nonlinear.elements] = 1.0/(mu_0*nu)
    elif nonlinear is not None:                     # P2: the curve at the centroid B of each nonlinear element
        Bn = B[nonlinear.elements]
        size = np.linalg.norm(Bn, axis=1)
        Hn, dH = np.empty_like(size), np.empty_like(size)
        for curve, local in nonlinear.groups:
            Hn[local], dH[local] = curve._h(size[local]), curve._dh(size[local])
        nu = nonlinear.reluctivity(size, Hn, dH)
        H[nonlinear.elements] = nu[:, None]*Bn
        mu_out[nonlinear.elements] = 1.0/(mu_0*nu)
    unit_loads = {}
    for name, (ids, _) in sets.items():
        unit = np.zeros(len(system.triangles))
        unit[ids] = 1.0/area[ids].sum()
        unit_loads[name] = _system_load(system, unit)
    linkage = {name: float(f@A) for name, f in unit_loads.items()}
    secant = {name: linkage[name]/current for name, (_, current) in sets.items() if current != 0}
    if callback is not None:
        centroid = system.nodes[system.triangles].mean(axis=1)
        element_j = element_j + np.broadcast_to(
            real_array(callback(centroid[:, 0], centroid[:, 1]), "current_density callback"), element_j.shape)
    if not (np.all(np.isfinite(B)) and np.isfinite(energy)):
        raise ValueError("magnetostatic fields or energy exceed floating-point range")
    cls = AxisymmetricMagnetostaticsResult if axisymmetric else MagnetostaticsResult
    result = cls(_snapshot(mesh), readonly_copy(A[:len(mesh.nodes)]), readonly_copy(B), readonly_copy(H),
                 readonly_copy(mu_out),
                 readonly_copy(element_j), energy,
                 {name: readonly_copy(ids) for name, (ids, _) in sets.items()},
                 {name: current for name, (_, current) in sets.items()},
                 coenergy, linkage, secant, tuple(history))
    return _Point(result, system, nonlinear, state, A, unit_loads)


def incremental_inductance_matrix(mesh, *, relative_permeability, magnetic_material, conductors, current_density=None,
                                  prescribed_magnetic_vector_potential=None, coordinate_system="cartesian",
                                  iteration_limit=50, element_order=1, curved_edges=None):
    """Incremental (differential) inductance matrix dLambda_i/dI_j at an operating point:
    H/m per metre of depth (planar, inductance_per_depth) or H (axisymmetric, inductance).

    The operating point is solve_magnetostatics with ``conductors = {name: (selection, current)}``
    and the other arguments as there (no reference potential: a planar component needs a flux
    wall). Entry (i, j) is ``f_i^T T^-1 f_j`` with T the Newton tangent at that point, f_j the load
    of 1 A uniform in conductor j and the prescribed potentials held: symmetric, and equal to the
    inductance matrix when the materials are linear. element_order and curved_edges as for
    solve_magnetostatics.
    """
    point = _operating_point(mesh, relative_permeability, conductors, current_density,
                             prescribed_magnetic_vector_potential, None, coordinate_system, magnetic_material,
                             iteration_limit, require_anchor_only=True, element_order=element_order,
                             curved_edges=curved_edges)
    system = point.system
    tangent = system.K if point.nonlinear is None else system.K + point.nonlinear.tangent(point.A, point.state)
    free = np.setdiff1d(np.arange(len(point.A)), system.fixed)
    F = np.stack(list(point.unit_loads.values()), axis=1)
    from scipy.sparse.linalg import splu
    columns = np.zeros_like(F)
    if len(free):
        lu = splu(sp.csc_array(tangent[free][:, free]))
        columns[free] = lu.solve(F[free])
    L = F.T@columns
    return 0.5*(L + L.T)


def inductance_matrix(mesh, *, relative_permeability, conductors, prescribed_magnetic_vector_potential=None,
                      coordinate_system="cartesian", element_order=1, curved_edges=None):
    """Inductance matrix of the named conductors: H/m per metre of depth (planar, inductance_per_depth)
    or H over the full revolution (axisymmetric, one turn each).

    relative_permeability, coordinate_system: as for solve_magnetostatics. conductors:
    ``{name: region names or element ids}`` in matrix order. prescribed_magnetic_vector_potential:
    the flux walls, ``{tag: 0.0}`` (nonzero values are an external field, not an
    inductance, and are refused). A planar component with only natural boundaries is
    refused: one conductor's current has no return path there.

    Column j is the solve with 1 A uniform in conductor j. The flux-linkage route
    ``L_ij = int J_i A_j`` (dV = 2 pi r dr dz axisymmetric) and the energy route
    ``L_ij = A_i^T K A_j`` (W = I^T L I / 2) are both computed and must agree to 1e-10
    of the largest entry (ValueError otherwise); the flux-linkage matrix is then
    symmetrised, ``(L + L^T)/2``, and returned (a NumPy array). element_order and curved_edges as
    for solve_magnetostatics.
    """
    flux, energy = _routes(mesh, relative_permeability, conductors, prescribed_magnetic_vector_potential,
                           coordinate_system, element_order, curved_edges)
    scale = max(np.max(np.abs(flux)), np.finfo(float).tiny)
    if np.max(np.abs(energy - flux)) > ROUTE_TOLERANCE*scale:
        raise ValueError("inductance energy and flux-linkage routes disagree beyond 1e-10 of the largest entry")
    return 0.5*(flux + flux.T)


def _routes(mesh, relative_permeability, conductors, prescribed_magnetic_vector_potential, coordinate_system,
            element_order=1, curved_edges=None):
    """The flux-linkage and energy matrices of inductance_matrix, before the check and symmetrisation."""
    _refuse_text(relative_permeability=relative_permeability,
                 prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential)
    axisymmetric = _coordinate_system(coordinate_system)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    if not isinstance(conductors, Mapping) or not conductors:
        raise ValueError("conductors must map at least one conductor name to its region names or element ids")
    space = _space(mesh, element_order, curved_edges)
    mu_r = _relative_permeability(mesh, relative_permeability)
    sets = _conductor_sets(mesh, conductors, with_current=False)
    prescribed = _prescribed(mesh, prescribed_magnetic_vector_potential, axisymmetric, space)
    if any(v != 0 for v in prescribed.values()):
        raise ValueError("inductance_matrix takes flux walls only: prescribed_magnetic_vector_potential must be 0")
    system = _System(mesh, mu_r, axisymmetric, prescribed, {}, require_anchor_only=True, space=space)
    _, area = _gradients(system.nodes, system.triangles)
    loads, potentials = [], []
    for ids, _ in sets.values():
        density = np.zeros(len(system.triangles))
        density[ids] = 1.0/area[ids].sum()
        load = _system_load(system, density)
        loads.append(load)
        potentials.append(system.solve(load))
    F, A = np.stack(loads, axis=1), np.stack(potentials, axis=1)
    if space is None:
        return F.T@A, A.T@(system.K@A)
    local = A[system.cells]                                          # (T, 6, n): the energy route element by element
    return F.T@A, np.einsum("tim,tij,tjn->mn", local, system._local, local)
