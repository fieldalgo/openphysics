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

import numpy as np
import scipy.sparse as sp
from scipy.constants import mu_0

from .mesh import Mesh
from .core import solve as core_solve
from .core.checks import readonly_copy, real_array
from .core.triangles import triangle_geometry
from ._public import ResultSurface, refuse_text

__all__ = ["MagnetostaticsResult", "AxisymmetricMagnetostaticsResult", "solve_magnetostatics",
           "inductance_matrix"]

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
    centroid); magnetic_energy_per_depth, A^T K A / 2 in J/m; conductor_element_ids,
    {name: sorted element ids}; current, {name: A}. Arrays are independent read-only
    snapshots in the returned mesh's order. ``.units`` maps every quantity field to its
    SI unit.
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

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "energies"
    UNITS = MappingProxyType({
        "magnetic_vector_potential": "Wb/m", "magnetic_flux_density": "T", "magnetic_field": "A/m",
        "relative_permeability": "1", "current_density": "A/m^2", "magnetic_energy_per_depth": "J/m",
        "current": "A"})


@dataclass(frozen=True)
class AxisymmetricMagnetostaticsResult(ResultSurface):
    """An axisymmetric magnetostatic result on an (r, z) mesh, over the full revolution.

    The fields are those of ``MagnetostaticsResult`` with the energy as a total:
    magnetic_vector_potential (N,) A_phi in Wb/m (0 on the axis);
    magnetic_flux_density (M,2) and magnetic_field (M,2), the (r, z) components at the
    centroids; relative_permeability; current_density (M,) J_phi; magnetic_energy in J;
    conductor_element_ids; current, {name: A} through the (r, z) cross-section. Asking
    for ``magnetic_energy_per_depth`` raises AttributeError that says why.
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

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "energies"
    UNITS = MappingProxyType({
        "magnetic_vector_potential": "Wb/m", "magnetic_flux_density": "T", "magnetic_field": "A/m",
        "relative_permeability": "1", "current_density": "A/m^2", "magnetic_energy": "J", "current": "A"})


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


def _region_ids(mesh):
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("a region table needs a mesh with regions and region_names")
    return np.asarray(mesh.regions, dtype=int), list(mesh.region_names)


def _relative_permeability(mesh, value):
    """(M,) positive real relative permeability from a scalar or an exact region-name table."""
    if isinstance(value, Mapping):
        regions, names = _region_ids(mesh)
        unknown = [k for k in value if k not in names]
        missing = [n for n in names if n not in value]
        if unknown or missing:
            raise ValueError("relative_permeability regions must match mesh.region_names exactly; "
                             f"missing {missing}, unknown {unknown}")
        table = np.array([_positive_real(value[n], f"relative_permeability in region {n!r}") for n in names])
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


def _assemble(nodes, triangles, local):
    n = len(nodes)
    rows = np.repeat(triangles, 3, axis=1).ravel()
    cols = np.tile(triangles, (1, 3)).ravel()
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


def _prescribed(mesh, data, axisymmetric):
    """{node: A} of prescribed_magnetic_vector_potential ({tag: Wb/m or callback (x, y) -> Wb/m})."""
    if data is None:
        return {}
    if not isinstance(data, Mapping):
        raise ValueError("prescribed_magnetic_vector_potential must map boundary edge or node tags to values")
    held = {}
    nodes = mesh.nodes
    for tag, value in data.items():
        if tag in mesh.boundary_edges:
            edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
            ids = np.unique(edges)
            if axisymmetric and len(edges) and np.all(nodes[edges, 0] == 0):
                raise ValueError(f"prescribed_magnetic_vector_potential tag {tag!r} lies only on the symmetry "
                                 "axis r = 0, where A_phi = 0 is already enforced; prescribe A on a boundary "
                                 "with r > 0")
        elif tag in mesh.boundary:
            ids = np.unique(np.asarray(mesh.boundary[tag], dtype=int))
            if axisymmetric and len(ids) and np.all(nodes[ids, 0] == 0):
                raise ValueError(f"prescribed_magnetic_vector_potential tag {tag!r} lies only on the symmetry "
                                 "axis r = 0, where A_phi = 0 is already enforced; prescribe A on a boundary "
                                 "with r > 0")
        else:
            raise ValueError(f"prescribed_magnetic_vector_potential tag {tag!r} is not a tag of "
                             "mesh.boundary_edges or mesh.boundary")
        if not len(ids):
            raise ValueError(f"prescribed_magnetic_vector_potential tag {tag!r} has no nodes")
        if callable(value):
            values = real_array(value(nodes[ids, 0], nodes[ids, 1]), f"prescribed_magnetic_vector_potential[{tag!r}]")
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

    def __init__(self, mesh, mu_r, axisymmetric, prescribed, reference, require_anchor_only=False):
        p, t, _area, _boundary, count, labels = triangle_geometry(mesh)
        if axisymmetric and np.any(p[:, 0] < 0):
            raise ValueError("axisymmetric radius r must be nonnegative")
        self.nodes, self.triangles, self.labels, self.count = p, t, labels, count
        self.axisymmetric = axisymmetric
        self.nu = 1.0/(mu_0*mu_r)
        self.K = _assemble(p, t, _element_matrices(p, t, self.nu, axisymmetric))
        if not np.all(np.isfinite(self.K.data)):
            raise ValueError("assembled magnetostatic operator exceeds floating-point range")
        held = dict(prescribed)
        if axisymmetric:
            if reference:
                raise ValueError("reference_magnetic_vector_potential is planar only: the axis A_phi = 0 (or a "
                                 "prescribed boundary) fixes the axisymmetric potential")
            for i in np.flatnonzero(p[:, 0] == 0):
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

    def fields(self, A, mu_r):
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
                         coordinate_system="cartesian"):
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

    Returns a MagnetostaticsResult (energy per metre of depth, J/m) or an
    AxisymmetricMagnetostaticsResult (energy over the revolution, J). A str for a
    quantity raises TypeError (SI numbers only).
    """
    _refuse_text(relative_permeability=relative_permeability, current_density=current_density,
                 prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential,
                 reference_magnetic_vector_potential=reference_magnetic_vector_potential)
    axisymmetric = _coordinate_system(coordinate_system)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    mu_r = _relative_permeability(mesh, relative_permeability)
    sets = _conductor_sets(mesh, conductors, with_current=True)
    density, callback = _current_density(mesh, current_density, axisymmetric)
    _, area = _gradients(mesh.nodes, mesh.triangles)
    element_j = density.copy()
    for ids, current in sets.values():
        element_j[ids] += current/area[ids].sum()
    prescribed = _prescribed(mesh, prescribed_magnetic_vector_potential, axisymmetric)
    reference = _reference(reference_magnetic_vector_potential, len(mesh.nodes))
    system = _System(mesh, mu_r, axisymmetric, prescribed, reference)
    load = _load(system.nodes, system.triangles, element_j, axisymmetric, callback)
    if not np.all(np.isfinite(load)):
        raise ValueError("assembled current exceeds floating-point range")
    A = system.solve(load)
    B, H = system.fields(A, mu_r)
    energy = 0.5*float(A@(system.K@A))
    if callback is not None:
        centroid = system.nodes[system.triangles].mean(axis=1)
        element_j = element_j + np.broadcast_to(
            real_array(callback(centroid[:, 0], centroid[:, 1]), "current_density callback"), element_j.shape)
    if not (np.all(np.isfinite(B)) and np.isfinite(energy)):
        raise ValueError("magnetostatic fields or energy exceed floating-point range")
    cls = AxisymmetricMagnetostaticsResult if axisymmetric else MagnetostaticsResult
    return cls(_snapshot(mesh), readonly_copy(A), readonly_copy(B), readonly_copy(H), readonly_copy(mu_r),
               readonly_copy(element_j), energy,
               {name: readonly_copy(ids) for name, (ids, _) in sets.items()},
               {name: current for name, (_, current) in sets.items()})


def inductance_matrix(mesh, *, relative_permeability, conductors, prescribed_magnetic_vector_potential=None,
                      coordinate_system="cartesian"):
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
    symmetrised, ``(L + L^T)/2``, and returned (a NumPy array).
    """
    flux, energy = _routes(mesh, relative_permeability, conductors, prescribed_magnetic_vector_potential,
                           coordinate_system)
    scale = max(np.max(np.abs(flux)), np.finfo(float).tiny)
    if np.max(np.abs(energy - flux)) > ROUTE_TOLERANCE*scale:
        raise ValueError("inductance energy and flux-linkage routes disagree beyond 1e-10 of the largest entry")
    return 0.5*(flux + flux.T)


def _routes(mesh, relative_permeability, conductors, prescribed_magnetic_vector_potential, coordinate_system):
    """The flux-linkage and energy matrices of inductance_matrix, before the check and symmetrisation."""
    _refuse_text(relative_permeability=relative_permeability,
                 prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential)
    axisymmetric = _coordinate_system(coordinate_system)
    if not isinstance(mesh, Mesh):
        raise ValueError("mesh must be a galerkin.mesh.Mesh")
    if not isinstance(conductors, Mapping) or not conductors:
        raise ValueError("conductors must map at least one conductor name to its region names or element ids")
    mu_r = _relative_permeability(mesh, relative_permeability)
    sets = _conductor_sets(mesh, conductors, with_current=False)
    prescribed = _prescribed(mesh, prescribed_magnetic_vector_potential, axisymmetric)
    if any(v != 0 for v in prescribed.values()):
        raise ValueError("inductance_matrix takes flux walls only: prescribed_magnetic_vector_potential must be 0")
    system = _System(mesh, mu_r, axisymmetric, prescribed, {}, require_anchor_only=True)
    _, area = _gradients(system.nodes, system.triangles)
    loads, potentials = [], []
    for ids, _ in sets.values():
        density = np.zeros(len(system.triangles))
        density[ids] = 1.0/area[ids].sum()
        load = _load(system.nodes, system.triangles, density, axisymmetric)
        loads.append(load)
        potentials.append(system.solve(load))
    F, A = np.stack(loads, axis=1), np.stack(potentials, axis=1)
    return F.T@A, A.T@(system.K@A)
