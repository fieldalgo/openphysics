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
import hashlib
import threading
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
from typing import NamedTuple

import numpy as np
import scipy.sparse as sp
from scipy.constants import mu_0

from ._axisymmetric_flux import AxisymmetricFluxWarning, warn_of_lost_flux
from .mesh import Mesh, refuse_untagged
from .core import solve as core_solve
from .core.checks import readonly_copy, real_array
from .core.sparse import CooMatrix
from .core.triangles import triangle_geometry
from ._public import ResultSurface, refuse_text
from ._potential_differences import Stiffness, solve_refined
from . import _electrostatics_p2 as p2
from . import _magnetostatics_p2 as mp2
from . import _bh_laws
from ._magnetostatics_common import conductor_sets as _conductor_sets
from ._magnetostatics_common import field_space as _space
from ._magnetostatics_common import positive_real as _positive_real
from ._magnetostatics_common import prescribed_potential as _prescribed
from ._magnetostatics_common import region_ids as _region_ids
from ._magnetostatics_common import relative_permeability as _relative_permeability
from . import _magnetostatics_force as mforce

__all__ = ["MagnetostaticsResult", "AxisymmetricMagnetostaticsResult", "MagnetostaticsIteration",
           "AxisymmetricMagnetostaticsIteration", "MagnetostaticsConvergenceError", "FrohlichBH", "BHCurve",
           "MagneticForceResult", "AxisymmetricMagneticForceResult", "AxisymmetricFluxWarning",
           "solve_magnetostatics", "inductance_matrix", "incremental_inductance_matrix", "magnetic_force"]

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

    def magnetic_force(self, *, body, thickness, moment_origin=None):
        """The magnetic force on ``body`` from this result; see galerkin.magnetostatics.magnetic_force."""
        try:
            state = self._force_state
        except AttributeError:
            raise ValueError("magnetic_force needs a result of solve_magnetostatics") from None
        return _magnetic_force(self, state, body=body, thickness=thickness, moment_origin=moment_origin)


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

    def magnetic_force(self, *, body, thickness, moment_origin=None):
        """The magnetic force on ``body`` from this result; see galerkin.magnetostatics.magnetic_force."""
        try:
            state = self._force_state
        except AttributeError:
            raise ValueError("magnetic_force needs a result of solve_magnetostatics") from None
        return _magnetic_force(self, state, body=body, thickness=thickness, moment_origin=moment_origin)


# -- input checks -------------------------------------------------------------------------------

def _coordinate_system(value):
    if value not in ("cartesian", "axisymmetric"):
        raise ValueError("coordinate_system must be 'cartesian' or 'axisymmetric'")
    return value == "axisymmetric"


# -- nonlinear B-H materials ---------------------------------------------------------------------
# A material curve gives, elementwise for |B| = B >= 0: h(B) = H (A/m), dh(B) = dH/dB, w(B) =
# int_0^B H dB' (J/m^3), coenergy(B, H) = int_0^H B dH' (J/m^3) and nu0() = dH/dB at 0, through the
# law it registers with galerkin._bh_laws when it is built; the 2D and 3D solves take the laws through
# _bh_laws.material_law and so read no private member of a curve.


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
        self._law = _bh_laws.FrohlichLaw(1.0/(mu_0*(mu_i - 1.0)), 1.0/self.saturation_flux_density)
        _bh_laws.register(self, self._law)

    def __repr__(self):
        return (f"FrohlichBH(initial_relative_permeability={self.initial_relative_permeability!r}, "
                f"saturation_flux_density={self.saturation_flux_density!r})")

    def __setstate__(self, state):          # a copied or unpickled curve registers its law too
        self.__dict__.update(state)
        _bh_laws.register(self, self._law)

    def _h(self, B):
        return _bh_laws.material_law(self).h(B)

    def _dh(self, B):
        return _bh_laws.material_law(self).dh(B)

    def _w(self, B):
        return _bh_laws.material_law(self).w(B)

    def _coenergy(self, B, H):
        return _bh_laws.material_law(self).coenergy(B, H)

    def _nu0(self):
        return _bh_laws.material_law(self).nu0()


class BHCurve:
    """Single-valued, isotropic B-H curve from a table: magnetic_flux_density B_k (T) and
    magnetic_field H_k (A/m), both strictly increasing from (0, 0), at least 3 points.

    H(B) is the monotone (shape-preserving) PCHIP interpolant of the table; beyond the last point
    it continues with the vacuum slope, ``H = H_n + (B - B_n)/mu0``, so the last segment's slope
    dB/dH must be at least mu0. The reluctivity is nu = H/B (dH/dB at B = 0).
    """

    def __init__(self, *, magnetic_flux_density, magnetic_field):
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
        self._law = _bh_laws.TableLaw(B, H)
        _bh_laws.register(self, self._law)

    def __setstate__(self, state):          # a copied or unpickled curve registers its law too
        self.__dict__.update(state)
        _bh_laws.register(self, self._law)

    def _h(self, B):
        return _bh_laws.material_law(self).h(B)

    def _dh(self, B):
        return _bh_laws.material_law(self).dh(B)

    def _w(self, B):
        return _bh_laws.material_law(self).w(B)

    def _coenergy(self, B, H):
        return _bh_laws.material_law(self).coenergy(B, H)

    def _nu0(self):
        return _bh_laws.material_law(self).nu0()


def _magnetic_material(mesh, value, relative_permeability):
    """{region index: B-H law} of magnetic_material, and the element mask of nonlinear elements."""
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
        curves[names.index(name)] = _bh_laws.material_law(curve)
    return curves, np.isin(regions, list(curves))


def _permanent_magnets(mesh, value, relative_permeability, magnetic_material, axisymmetric):
    """(remanence (M, 2), {region index: recoil mu_r}) of permanent_magnet ({region: (B_r (2,), mu_rec)})."""
    remanence = np.zeros((len(mesh.triangles), 2))
    if value is None:
        return remanence, {}
    if not isinstance(value, Mapping) or not value:
        raise ValueError("permanent_magnet must map region names to (remanent_flux_density (2,), "
                         "recoil_relative_permeability)")
    if magnetic_material is not None:
        raise ValueError("permanent_magnet and magnetic_material (nonlinear B-H) in one solve are outside the scope")
    regions, names = _region_ids(mesh)
    recoil = {}
    for name, spec in value.items():
        if name not in names:
            raise ValueError(f"permanent_magnet names region {name!r} that is not in mesh.region_names")
        if isinstance(relative_permeability, Mapping) and name in relative_permeability:
            raise ValueError(f"region {name!r} has both a relative_permeability and a permanent_magnet")
        if not isinstance(spec, tuple) or len(spec) != 2:
            raise ValueError(f"permanent_magnet[{name!r}] must be (remanent_flux_density (2,), "
                             "recoil_relative_permeability)")
        refuse_text(f"permanent_magnet[{name!r}]", spec)
        if np.iscomplexobj(spec[0]):
            raise ValueError(f"permanent_magnet[{name!r}] remanent_flux_density must be real")
        br = real_array(spec[0], f"permanent_magnet[{name!r}] remanent_flux_density")
        if br.shape != (2,):
            raise ValueError(f"permanent_magnet[{name!r}] remanent_flux_density must have two components")
        mu = _positive_real(spec[1], f"permanent_magnet[{name!r}] recoil_relative_permeability")
        index = names.index(name)
        cells = regions == index
        if axisymmetric and br[0] != 0 and np.any(mesh.nodes[mesh.triangles[cells], 0] == 0):
            raise ValueError(f"permanent_magnet[{name!r}] touches the axis r = 0 with a radial remanence; "
                             "the field there would not be regular")
        remanence[cells] = br
        recoil[index] = mu
    return remanence, recoil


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
        order = np.argsort(-np.abs(xs), kind="stable")
        ratio = -xs[order]
        falling = -np.abs(ratio)
        ordered = np.zeros((len(xs), kmax + 1))
        power = np.ones_like(xs)
        count = len(xs)
        for n in range(56):                               # 0.5^56 < 1.4e-17
            # The sums stay above 1/(1.5 (kmax + 1)), so a term below 1e-18 (kmax <= 3) no longer changes them: only
            # the leading rows, those of larger |x|, go on. The sums are those of all 56 terms bit for bit.
            count = count if n == 0 else int(np.searchsorted(falling[:count], -1e-18**(1.0/n)))
            if not count:
                break
            power = power[:count]
            ordered[:count] += power[:, None]/(n + 1.0 + np.arange(kmax + 1))[None, :]
            power = power*ratio[:count]
        sums = np.empty_like(ordered)
        sums[order] = ordered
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


#: the axisymmetric masses of the last meshes, by content (``_inverse_radius_mass``)
_masses, _mass_lock = {}, threading.Lock()


def _inverse_radius_mass(nodes, triangles):
    """``_inverse_radius_mass_of`` a mesh, read-only; the last few meshes' are kept, so solves on one mesh make it once."""
    key = hashlib.sha256(np.ascontiguousarray(nodes).tobytes() + np.ascontiguousarray(triangles).tobytes()).digest(), nodes.shape
    with _mass_lock:
        found = _masses.get(key)
    if found is None:
        found = _inverse_radius_mass_of(nodes, triangles)
        found.flags.writeable = False
        with _mass_lock:
            _masses[key] = found
            while len(_masses) > 4:
                _masses.pop(next(iter(_masses)))
    return found


def _inverse_radius_mass_of(nodes, triangles):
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


def _element_matrices(nodes, triangles, nu, axisymmetric, mass=None):
    """(M,3,3) element matrices of the weak form, nu = 1/(mu0 mu_r) per element; ``mass`` is _inverse_radius_mass
    when the caller has it."""
    grad, area = _gradients(nodes, triangles)
    gg = np.einsum("tid,tjd->tij", grad, grad)
    if not axisymmetric:
        return (nu*area)[:, None, None]*gg
    r = nodes[triangles, 0]
    rbar = r.mean(axis=1)
    gr = grad[:, :, 0]
    cross = (area/3.0)[:, None, None]*(gr[:, :, None] + gr[:, None, :])
    if mass is None:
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
        refuse_untagged(regions)
        table = np.array([float(real_array(value.get(n, 0.0), f"current_density in region {n!r}")) for n in names])
        return table[regions], None
    number = real_array(value, "current_density")
    if number.shape != ():
        raise ValueError("current_density must be a scalar, a region-name table or a callback (x, y) -> J")
    return np.full(count, float(number)), None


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
            self._mass = _inverse_radius_mass(p, t) if axisymmetric else None
            self.K = _assemble(p, t, _element_matrices(p, t, self.nu, axisymmetric, self._mass))
            self._grad, self.element_area = _gradients(p, t)
            on_axis = np.flatnonzero(p[:, 0] == 0)
        else:
            self.labels = p2.labels(space, labels)
            self.cells, self.size = space.cells, space.size
            self.local_matrices = mp2.element_matrices(mesh, space, self.nu, axisymmetric)
            self.K = _assemble(p, space.cells, self.local_matrices, space.size)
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
        self.fixed = np.array(sorted(held), dtype=int)
        # In a plane a constant of A has no field: a component is solved for A less its held value nearest zero, so that
        # the field does not take its digits from A's. ``held`` holds the differences and ``datum`` the constant.
        self.datum = np.zeros(self.size)
        if not axisymmetric and held:
            values, component = np.array([held[node] for node in self.fixed.tolist()], dtype=float), labels[self.fixed]
            order = np.argsort(np.abs(values), kind="stable")[::-1]
            datum = np.zeros(count)
            datum[component[order]] = values[order]              # the last one written is the nearest zero
            self.datum = datum[labels]
            held = dict(zip(self.fixed.tolist(), (values - datum[component]).tolist()))
        self.held = held
        self.cache = {}

    def _check_net_current(self, load):
        for component in self.gauged:
            nodes = self.labels == component
            if abs(load[nodes].sum()) > 1e-12*max(np.abs(load[nodes]).sum(), np.finfo(float).tiny):
                raise ValueError(f"component {component} has only natural boundaries and a nonzero net current; "
                                 "its currents must sum to zero (a return conductor)")

    def solve_in_parts(self, load):
        """Arrays whose sum is A less ``datum``, of a linear solve.

        In a plane only differences of A have a meaning. Where the reluctivity is far above that of the rest, they are
        smaller than the rounding of A: where the residual of the differences shows it, the solve is corrected
        and the correction stays an array of its own (galerkin._potential_differences). Around an axis A itself enters
        the field, and it is the only array."""
        if self.axisymmetric:
            return (self.solve(load),)
        self._check_net_current(load)
        values = np.array([self.held[node] for node in self.fixed.tolist()], dtype=float)
        rows = np.repeat(np.arange(self.size), np.diff(self.K.indptr))
        stiffness = Stiffness(CooMatrix(rows, self.K.indices, self.K.data, self.K.shape), what="magnetostatic")
        try:
            parts = solve_refined(stiffness, load, self.fixed, values, float(self.nu.max()/self.nu.min()), lambda: (
                self.cells, self.local_matrices if self.space is not None else
                _element_matrices(self.nodes, self.triangles, self.nu, False)))
        except (RuntimeError, ValueError) as exc:
            raise ValueError("singular or ill-conditioned magnetostatic system") from exc
        if parts is None:
            raise ValueError("magnetostatic solve failed the normalized free residual tolerance: the largest of "
                             f"relative_permeability is {self.nu.max()/self.nu.min():.1e} times the smallest, and next to "
                             "the elements of this mesh double precision cannot resolve both; bring them closer together "
                             "or make thin elements less thin")
        if not np.all(np.isfinite(parts)):
            raise ValueError("singular or ill-conditioned magnetostatic system")
        return parts

    def solve(self, load):
        """A less ``datum``, of a linear solve."""
        self._check_net_current(load)
        bc = {(node,): value for node, value in self.held.items()}
        try:
            A = core_solve.scipy_solve_dirichlet(self.K, load, bc, factor=True, cache=self.cache, spd=True,
                                                 refined=True)
        except (RuntimeError, ValueError) as exc:
            raise ValueError("singular or ill-conditioned magnetostatic system") from exc
        residual = self.K@A - load
        free = np.setdiff1d(np.arange(len(A)), self.fixed)
        scale = max(np.max(abs(self.K)@np.abs(A) + np.abs(load)), np.finfo(float).tiny)
        if not np.all(np.isfinite(A)) or (len(free) and np.max(np.abs(residual[free])) > 1e-10*scale):
            raise ValueError("magnetostatic solve failed the normalized free residual tolerance")
        return A

    def local_values(self, parts, elements=slice(None)):
        """(M, k) the potential ``sum(parts)`` at the dofs of ``elements``; of several arrays (a plane) less its value
        at the first dof, summed from the differences."""
        cells = self.cells[elements]
        if len(parts) == 1:
            return parts[0][cells]
        return sum(part[cells] - part[cells[:, :1]] for part in parts)

    def element_integrals(self):
        """Of linear elements: the gradients (M, 3, 2) of the shape functions, and ``int phi_i phi_j / r`` (None in a plane)."""
        return self._grad, self._mass

    def quadratic_energy(self, parts):
        """``A^T K A / 2`` of ``A = sum(parts)``, summed element by element from the gradients, without the cancellation of
        the assembled form (its entries grow as 1/h on stretched cells while the energy does not)."""
        local = self.local_values(parts)
        if self.space is not None:
            return 0.5*float(np.sum(np.einsum("ti,tij,tj->t", local, self.local_matrices, local)))
        g = np.einsum("ti,tid->td", local, self._grad)
        if not self.axisymmetric:
            return 0.5*float(np.sum(self.nu*self.element_area*np.einsum("td,td->t", g, g)))
        rbar = self.nodes[self.triangles, 0].mean(axis=1)
        mass = np.einsum("ti,tij,tj->t", local, self._mass, local)
        density = (self.element_area*rbar*np.einsum("td,td->t", g, g) + 2.0*self.element_area*g[:, 0]*local.mean(axis=1) + mass)
        return float(np.pi*np.sum(self.nu*density))

    def fields(self, parts, mu_r):
        local = self.local_values(parts)
        if self.space is not None:
            B = mp2.centroid_fields(self.mesh, self.space, local, self.axisymmetric)
            return B, B/(mu_0*mu_r)[:, None]
        grad, _ = _gradients(self.nodes, self.triangles)
        g = np.einsum("ti,tid->td", local, grad)
        if self.axisymmetric:
            rc = self.nodes[self.triangles, 0].mean(axis=1)
            ac = local.mean(axis=1)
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
    largest entry of the Newton correction computed at this iterate over the largest |A|, A less the held value nearest
    zero of its component),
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
        self.groups = [(law, np.flatnonzero(regions[self.elements] == index)) for index, law in curves.items()]
        self.nu0 = np.empty(len(self.elements))
        for law, local in self.groups:
            self.nu0[local] = law.nu0()

    def flux_density(self, A):
        return np.einsum("eki,ei->ek", self.G, A[self.tri])

    def material(self, A):
        """(B (E,2), |B|, H, dH/dB, w) on the nonlinear elements."""
        B = self.flux_density(A)
        size = np.linalg.norm(B, axis=1)
        H, dH, w = np.empty_like(size), np.empty_like(size), np.empty_like(size)
        for law, local in self.groups:
            H[local], dH[local], w[local] = law.h(size[local]), law.dh(size[local]), law.w(size[local])
        return B, size, H, dH, w

    def reluctivity(self, size, H, dH):
        return np.where(size > 0, H/np.where(size > 0, size, 1.0), dH)

    def force(self, A, state=None):
        B, size, H, dH, _ = state or self.material(A)
        nu = self.reluctivity(size, H, dH)
        local = (self.volume*(nu - self.nu0))[:, None]*np.einsum("eki,ek->ei", self.G, B)
        return np.bincount(self.tri.ravel(), weights=local.ravel(), minlength=self.n)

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
        for law, local in self.groups:
            wstar[local] = law.coenergy(size[local], H[local])
        return float(np.sum(self.volume*(wstar - 0.5*self.nu0*size*size)))

    def work(self, A, state=None):
        """``int B.H dV`` of the correction: sum V (nu - nu0) |B|^2."""
        B, size, H, dH, _ = state or self.material(A)
        return float(np.sum(self.volume*(self.reluctivity(size, H, dH) - self.nu0)*size*size))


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


def _newton(system, nonlinear, load, iteration_limit, record):
    """Newton with an Armijo line search on the energy functional, from the linear (nu0) solve.

    At each iterate the Newton correction is computed; the iteration stops at the first iterate
    whose free residual (over the load scale) and correction (over the largest |A|) are both at
    most NEWTON_TOLERANCE, and that iterate is returned (the correction is not applied)."""
    A = system.solve(load)
    free = np.setdiff1d(np.arange(len(A)), system.fixed)
    absK = abs(system.K)
    history, fraction = [], 1.0

    def functional(A, state):
        return system.quadratic_energy((A,)) + nonlinear.energy(A, state) - float(load@A)

    for count in range(1, iteration_limit + 1):
        state = nonlinear.material(A)
        internal = system.K@A + nonlinear.force(A, state)
        residual = internal - load
        scale = max(np.max(absK@np.abs(A) + np.abs(load) + np.abs(internal - system.K@A)), np.finfo(float).tiny)
        relative = float(np.max(np.abs(residual[free]))/scale) if len(free) else 0.0
        if not np.isfinite(relative):
            raise MagnetostaticsConvergenceError(f"nonfinite residual at iteration {count}", history,
                                                 magnetic_vector_potential=A + system.datum)
        step = _free_solve(system.K + nonlinear.tangent(A, state), -residual, free)
        update = float(np.max(np.abs(step))/max(np.max(np.abs(A)), np.finfo(float).tiny))
        current = functional(A, state)
        history.append(record(count, relative, update, fraction, current + float(load@A)))
        if relative <= NEWTON_TOLERANCE and update <= NEWTON_TOLERANCE:
            return A, tuple(history), state
        slope = float(residual@step)
        fraction = 1.0
        for _ in range(_HALVINGS):
            trial = A + fraction*step
            value = functional(trial, nonlinear.material(trial))
            # near convergence the functional changes below round-off; the full step is then taken
            if value <= current + _ARMIJO*fraction*slope or abs(slope) <= 1e-13*max(abs(current), 1e-300):
                break
            fraction *= 0.5
        else:
            raise MagnetostaticsConvergenceError(
                f"the line search found no decrease of the energy after {_HALVINGS} halvings at iteration "
                f"{count}", history, magnetic_vector_potential=A + system.datum)
        A = trial
    raise MagnetostaticsConvergenceError(
        f"Newton did not reach a relative residual and correction of {NEWTON_TOLERANCE:g} within "
        f"iteration_limit = {iteration_limit} iterates", history, magnetic_vector_potential=A + system.datum)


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
                         curved_edges=None, permanent_magnet=None):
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
    permanent_magnet: ``{region: (remanent_flux_density (2,), recoil_relative_permeability)}``, linear
        magnets B = mu0 mu_rec H + B_r with a constant B_r in T ((x, y), or (r, z) axisymmetric; a magnet
        touching the axis must have B_r along z). These regions take no relative_permeability; with
        magnets the energy is ``1/2 int nu |B - B_r|^2 dV`` and H = nu (B - B_r). Not with
        magnetic_material.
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
                             curved_edges=curved_edges, permanent_magnet=permanent_magnet)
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
                     require_anchor_only=False, element_order=1, curved_edges=None, permanent_magnet=None):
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
    remanence, recoil = _permanent_magnets(mesh, permanent_magnet, relative_permeability, magnetic_material,
                                           axisymmetric)
    curves, mask = _magnetic_material(mesh, magnetic_material, relative_permeability)
    if curves and space is not None:
        raise ValueError("magnetic_material (nonlinear B-H) needs element_order=1: P2 is linear media only")
    names = [mesh.region_names[i] for i in [*curves, *recoil]]
    mu_r = _relative_permeability(mesh, relative_permeability, names)
    regions = None if mesh.regions is None else np.asarray(mesh.regions, dtype=int)
    for index, law in curves.items():
        mu_r[regions == index] = 1.0/(mu_0*law.nu0())       # the operator K0 holds the initial reluctivity
    for index, mu in recoil.items():
        mu_r[regions == index] = mu
    sets = _conductor_sets(mesh, conductors, with_current=True)
    density, callback = _current_density(mesh, current_density, axisymmetric)
    _, area = _gradients(mesh.nodes, mesh.triangles)
    element_j = density.copy()
    for ids, current in sets.values():
        element_j[ids] += current/area[ids].sum()
    prescribed = _prescribed(mesh, prescribed_magnetic_vector_potential, axisymmetric, space)
    reference = _reference(reference_magnetic_vector_potential, len(mesh.nodes))
    system = _System(mesh, mu_r, axisymmetric, prescribed, reference, require_anchor_only=require_anchor_only,
                     space=space)
    current_load = _system_load(system, element_j, callback)
    magnet = mforce.magnet_load(system, remanence, system.nu)
    load = current_load + magnet
    if not np.all(np.isfinite(load)):
        raise ValueError("assembled current exceeds floating-point range")
    nonlinear = _Nonlinear(system, curves, mask, regions) if curves else None
    Iteration = AxisymmetricMagnetostaticsIteration if axisymmetric else MagnetostaticsIteration
    if nonlinear is None:
        parts, history, state = system.solve_in_parts(load), (), None
        # 1/2 int nu |B - B_r|^2 dV (the magnet terms vanish without magnets)
        energy = coenergy = (system.quadratic_energy(parts) - float(magnet@sum(parts))
                             + mforce.remanence_energy(system, remanence, system.nu))
    else:
        A, history, state = _newton(system, nonlinear, load, int(iteration_limit),
                                    lambda *values: Iteration(*values))
        parts = (A,)                                             # A less system.datum
        quadratic = system.quadratic_energy(parts)
        energy = quadratic + nonlinear.energy(A, state)
        coenergy = quadratic + nonlinear.coenergy(A, state)
    A = sum(parts) + system.datum
    B, H = system.fields(parts, mu_r)
    H = H - remanence/(mu_0*mu_r)[:, None]                       # H = nu (B - B_r) in magnets
    mu_out = mu_r.copy()
    if nonlinear is not None:
        Bn, size, Hn, dH, _ = state
        nu = nonlinear.reluctivity(size, Hn, dH)
        B[nonlinear.elements] = Bn
        H[nonlinear.elements] = nu[:, None]*Bn
        mu_out[nonlinear.elements] = 1.0/(mu_0*nu)
    warn_of_lost_flux(system, A, reluctivity=1.0/(mu_0*mu_out), regions=mesh.regions, names=mesh.region_names, stacklevel=4)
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
    object.__setattr__(result, "_force_state", (system, parts, remanence, element_j, mask))
    return _Point(result, system, nonlinear, state, sum(parts), unit_loads)


def incremental_inductance_matrix(mesh, *, relative_permeability, magnetic_material, conductors, current_density=None,
                                  prescribed_magnetic_vector_potential=None, coordinate_system="cartesian",
                                  iteration_limit=50):
    """Incremental (differential) inductance matrix dLambda_i/dI_j at an operating point:
    H/m per metre of depth (planar, inductance_per_depth) or H (axisymmetric, inductance).

    The operating point is solve_magnetostatics with ``conductors = {name: (selection, current)}``
    and the other arguments as there (no reference potential: a planar component needs a flux
    wall). Entry (i, j) is ``f_i^T T^-1 f_j`` with T the Newton tangent at that point, f_j the load
    of 1 A uniform in conductor j and the prescribed potentials held: symmetric, and equal to the
    inductance matrix when the materials are linear.
    """
    point = _operating_point(mesh, relative_permeability, conductors, current_density,
                             prescribed_magnetic_vector_potential, None, coordinate_system, magnetic_material,
                             iteration_limit, require_anchor_only=True)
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
    warn_of_lost_flux(system, A, regions=mesh.regions, names=mesh.region_names, stacklevel=4)
    if space is None:
        return F.T@A, A.T@(system.K@A)
    local = A[system.cells]                                          # (T, 6, n): the energy route element by element
    return F.T@A, np.einsum("tim,tij,tjn->mn", local, system.local_matrices, local)


# -- force and moment -------------------------------------------------------------------------------

@dataclass(frozen=True)
class MagneticForceResult(ResultSurface):
    """The magnetic force on a body of a planar solve, per metre of depth: force_per_depth (2,) N/m in
    (x, y); moment_per_depth, the z moment about moment_origin in N m/m (N); shell_element_ids, the
    elements of the shell the stress was integrated over."""
    force_per_depth: np.ndarray
    moment_per_depth: float
    shell_element_ids: np.ndarray

    BASIS = "planar"
    PER_DEPTH_KIND = "forces"
    UNITS = MappingProxyType({"force_per_depth": "N/m", "moment_per_depth": "N"})


@dataclass(frozen=True)
class AxisymmetricMagneticForceResult(ResultSurface):
    """The magnetic force on a body of revolution: force (2,) N in (r, z) over the full revolution (the
    r component is 0 by symmetry); shell_element_ids as for MagneticForceResult. No moment."""
    force: np.ndarray
    shell_element_ids: np.ndarray

    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "forces"
    UNITS = MappingProxyType({"force": "N"})


def magnetic_force(result, *, body, thickness, moment_origin=None):
    """The magnetic force (and planar z moment) on ``body`` from a solve_magnetostatics result.

    body: a region name or a list of region names. The force is the shell (virtual-work) integral of
    the Maxwell stress, ``F = -int T . grad g dV`` with ``T = nu0 (B (x) B - |B|^2 I / 2)``: g is 1 on
    the body's nodes and ``max(0, 1 - d/thickness)`` at a distance d (m) from the body (its boundary
    polygon). The shell (the elements where g varies) must be current-free vacuum: mu_r = 1, no
    magnet, no magnetic_material, no current density; it may not reach the outer boundary. The body's
    own materials, magnets and currents are free. moment_origin: (x, y) in m of the planar z moment (the
    origin by default). Axisymmetric: the axial force; the radial component is 0 and there is no moment.
    """
    if not isinstance(result, (MagnetostaticsResult, AxisymmetricMagnetostaticsResult)):
        raise ValueError("magnetic_force needs a result of solve_magnetostatics")
    return result.magnetic_force(body=body, thickness=thickness, moment_origin=moment_origin)


def _magnetic_force(result, state, *, body, thickness, moment_origin):
    """magnetic_force on a result and the solve state it carries (the system, the potential in parts, remanence, element
    current density and nonlinear mask)."""
    refuse_text("moment_origin", moment_origin)
    refuse_text("thickness", thickness)
    system, parts, remanence, element_j, nonlinear_mask = state
    mesh = result.mesh
    if isinstance(body, str):
        body = [body]
    if not isinstance(body, (list, tuple)) or not body or not all(isinstance(b, str) for b in body):
        raise ValueError("body must be a region name or a list of region names")
    regions, names = _region_ids(mesh)
    unknown = [b for b in body if b not in names]
    if unknown:
        raise ValueError(f"body names regions {unknown} that are not in mesh.region_names")
    thickness = _positive_real(thickness, "thickness")
    origin = np.zeros(2) if moment_origin is None else real_array(moment_origin, "moment_origin")
    if origin.shape != (2,):
        raise ValueError("moment_origin must be a point (x, y)")
    inside = np.isin(regions, [names.index(b) for b in body])
    g = mforce.shell_weight(system.nodes, system.triangles, inside, thickness)
    boundary = np.unique(np.concatenate([np.asarray(e).reshape(-1) for e in mesh.boundary_edges.values()])) \
        if mesh.boundary_edges else np.array([], dtype=int)
    t = system.triangles
    shell = np.flatnonzero(np.ptp(g[t], axis=1) > 0)
    exterior = _exterior_nodes(t)
    if system.axisymmetric:                                      # the axis is no boundary of the field
        exterior = exterior[system.nodes[exterior, 0] > 0]
        boundary = boundary[system.nodes[boundary, 0] > 0] if len(boundary) else boundary
    if np.any(g[exterior] > 0) or (len(boundary) and np.any(g[boundary] > 0)):
        raise ValueError("the body and its shell reach the outer boundary; keep a margin of thickness inside "
                         "the domain around the body")
    bad = (np.abs(system.nu[shell]*mu_0 - 1.0) > 1e-12) | np.any(remanence[shell] != 0, axis=1) | \
        (element_j[shell] != 0) | nonlinear_mask[shell] | inside[shell]
    if np.any(bad):
        raise ValueError("the shell around the body must be current-free vacuum (mu_r = 1, no magnet, no "
                         "magnetic_material, no current density); give the body a vacuum margin of "
                         "thickness or name more regions as body")
    force, moment, shell = mforce.shell_force(system, parts, g, origin)
    if system.axisymmetric:
        return AxisymmetricMagneticForceResult(readonly_copy(np.array([0.0, force[1]])), readonly_copy(shell))
    return MagneticForceResult(readonly_copy(force), float(moment), readonly_copy(shell))


def _exterior_nodes(triangles):
    edges = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    edges, counts = np.unique(edges, axis=0, return_counts=True)
    return np.unique(edges[counts == 1])


# Internal, outside __all__: the P1 operator and pieces galerkin.eddy_current_axisymmetric builds on.
MagnetostaticSystem, triangle_gradients, assemble_local = _System, _gradients, _assemble
current_load, mesh_snapshot = _load, _snapshot
