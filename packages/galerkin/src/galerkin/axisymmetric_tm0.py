# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Axisymmetric TM0 fields in the frequency domain: coaxial and radial ports, open space.

A body of revolution excited without azimuthal variation carries ``E = (E_r, 0, E_z)`` and
``H = H_phi(r, z) e_phi``. The unknown is E in the (r, z) plane, with lowest-order Nedelec
(edge) elements: one unknown per mesh edge, the line integral of E along it. With
``curl E = (dE_r/dz - dE_z/dr) e_phi``,

    int (1/mu) curl E . curl F 2 pi r dr dz - omega^2 int eps_c E . F 2 pi r dr dz
        - (i omega) int (n x H) . F dS = 0                     (exp(+i omega t), the kernel)

Gradients of P1 functions lie in the edge space, so static and TEM fields are represented
without the spurious stiffness that a nodal H_phi = C/r would carry. The free edge values are
solved for through the A-phi change of variables ``e = C a' - G phi`` (tree-cotree gauge, phi
tied on each conducting wall, the phi columns scaled by s/omega, symmetric diagonal
equilibration), which gives the same discrete solution while keeping the system well
conditioned as omega -> 0. A solve whose estimated 1-norm condition number times eps exceeds
1e-3 is refused. The 2 pi r weight makes the axis regular: edges on the axis carry E_z and need
no condition. Perfect conductors are holes in the mesh whose walls hold tangential E = 0 (every
boundary edge that is not a port, the open boundary, a magnetic wall or on the axis); a
magnetic wall is the natural condition n x H = 0.

Boundaries that let waves in and out are exact for the modes they carry, through projections
of the tangential E on the mode profile:

- a coaxial port, a segment z = const between radii a < b: the TEM mode E_r = V / (r ln(b/a)),
  Z0 = eta ln(b/a)/(2 pi), V = int_a^b E_r dr. Other profiles see a magnetic wall there; the
  evanescent TM0n modes decay back, so place the port where they are small.
- a radial port, a segment r = R between two plates: the radial TEM mode, the incoming and
  outgoing Hankel waves H_phi = H_1(k r), E_z ~ H_0(k r).
- ``open_boundary``, an arc of a sphere centred on the axis (or a hemisphere on a conducting
  or magnetic plane), outside which space is homogeneous: the exact Dirichlet-to-Neumann map
  of the outgoing TM_n0 multipoles h_n(k rho) P_n^1(cos theta), mode by mode.

The solve computes in exp(+i omega t), galerkin's kernel convention; complex inputs are
converted once on entry and every complex output once on exit (galerkin._conventions), so the
results follow exp(-i omega t). S parameters on coaxial ports are voltage waves referred to
Z0 (or a given real reference impedance), a = V_in / sqrt(2 Z0); a radial port's waves are
normalised to unit power (a = N A, b = -N B for the incoming and outgoing Hankel amplitudes A,
B, the sign that makes S reciprocal), with the phase of those amplitudes. See
docs/packages/galerkin/axisymmetric_tm0.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components, minimum_spanning_tree
from scipy.constants import epsilon_0, mu_0
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, onenormest
from .core.solve import splu
from scipy.special import hankel1, hankel2, ive, j0, j1, kve, lpmv, spherical_jn, spherical_yn, y0, y1

from .core.checks import finite_scalar
from .core.materials import region_index
from .core.quadrature import triangle_symmetric_rule
from .mesh import Mesh
from ._conventions import to_kernel, to_public
from ._public import ResultSurface, refuse_text

__all__ = ["AxisymmetricTM0Result", "AxisymmetricTM0SweepResult", "solve_axisymmetric_tm0",
           "sweep_axisymmetric_tm0"]

_GAUSS = np.polynomial.legendre.leggauss(6)
_GEOMETRY = 1e-9            # relative tolerance for straight port geometry
_CONDITION = 1e-3           # refuse a solve whose estimated 1-norm condition number times eps exceeds this


@dataclass(frozen=True)
class AxisymmetricTM0Result(ResultSurface):
    """Scattering parameters and fields of an axisymmetric TM0 solve, exp(-i omega t).

    F frequencies, P ports in the order given, M triangles. Excitation j is a unit incident
    wave (1 W on a lossless port) at port j, every other port matched.

    frequency (F,) Hz; scattering_parameter (F, P, P), S[f, i, j] = b_i / a_j;
    input_impedance (F, P) Ohm, Z_ref (1 + S_jj)/(1 - S_jj) on coaxial ports (the impedance
    seen into port j with the others matched; nan on radial ports); characteristic_impedance
    (F, P) Ohm, the TEM Z0 of a coaxial port or V/I of the outgoing radial wave at R;
    propagation_constant (F, P) 1/m, k = omega sqrt(mu eps_c) of the port medium (Im >= 0 on
    loss); magnetic_field (F, P, M) H_phi in A/m and electric_field (F, P, M, 2), (E_r, E_z)
    in V/m, at the triangle centroids; incident_power (F, P) W, the power of the unit incident
    wave (Re Z0 / |Z0|; 1 on lossless ports); radiated_power (F, P) W through open_boundary;
    joule_power (F, P) W lost in the volume (electric and magnetic loss); higher_mode_error
    (F, P, P), [f, i, j] an estimate of what port i adds to the error of S for excitation j by
    being a magnetic wall to its modes above TEM (five are counted): above about 0.03 in all,
    move the ports away from the discontinuity; higher_mode_attenuation_constant (F, P) 1/m, the decay of the
    slowest of them along the line, so that the estimate falls as exp(-2 alpha d). ``.units`` maps
    every quantity field to its SI unit.
    """
    mesh: Mesh
    frequency: np.ndarray
    scattering_parameter: np.ndarray
    input_impedance: np.ndarray
    characteristic_impedance: np.ndarray
    propagation_constant: np.ndarray
    magnetic_field: np.ndarray
    electric_field: np.ndarray
    incident_power: np.ndarray
    radiated_power: np.ndarray
    joule_power: np.ndarray
    higher_mode_error: np.ndarray
    higher_mode_attenuation_constant: np.ndarray
    ports: tuple

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "powers"
    UNITS = MappingProxyType({
        "frequency": "Hz", "scattering_parameter": "1", "input_impedance": "Ohm",
        "characteristic_impedance": "Ohm", "propagation_constant": "1/m", "magnetic_field": "A/m",
        "electric_field": "V/m", "incident_power": "W", "radiated_power": "W", "joule_power": "W",
        "higher_mode_error": "1", "higher_mode_attenuation_constant": "1/m"})


def _frozen(a):
    a = np.array(a)
    a.setflags(write=False)
    return a


# -- materials ----------------------------------------------------------------------------------------------

def _material(mesh, value, label, *, allow_complex, nonnegative=False):
    """(M,) values of a scalar or exact region table; complex ones moved to the kernel convention."""
    def one(v, where):
        refuse_text(label, v)
        kinds = "iufc" if allow_complex else "iuf"
        what = "number" if allow_complex else "real scalar"
        a = np.asarray(v)
        if isinstance(v, (bool, np.bool_)) or a.shape != () or a.dtype.kind not in kinds:
            raise ValueError(f"{label}{where} must be a finite {what}")
        x = complex(a) if allow_complex else float(a)
        if not np.isfinite(x):
            raise ValueError(f"{label}{where} must be a finite {what}")
        if nonnegative:
            if x < 0:
                raise ValueError(f"{label}{where} must be >= 0")
            return x
        if x.real <= 0:
            raise ValueError(f"{label}{where} must have a real part > 0")
        if x.imag < 0:
            raise ValueError(f"{label}{where} must have Im >= 0 (a passive medium in exp(-i omega t))")
        return x
    if isinstance(value, Mapping):
        regions, names = region_index(mesh)
        missing = [k for k in names if k not in value]
        unknown = [k for k in value if k not in names]
        if missing or unknown:
            raise ValueError(f"{label} regions must match mesh.region_names exactly; missing {missing}, "
                             f"unknown {unknown}")
        values = np.array([one(value[k], f" in region {k!r}") for k in names])[regions]
    else:
        values = np.full(len(mesh.triangles), one(value, ""))
    return to_kernel(values.astype(complex)) if allow_complex else values.astype(float)


# -- the edge space -----------------------------------------------------------------------------------------

class _Space:
    """Global edges (low -> high node), each triangle's three edges, their signs and local matrices."""

    def __init__(self, nodes, triangles):
        local = ((0, 1), (1, 2), (2, 0))
        pairs = np.stack([triangles[:, [a, b]] for a, b in local], axis=1)      # (T, 3, 2)
        low, high = pairs.min(axis=2), pairs.max(axis=2)
        self.edges, inverse = np.unique(np.stack([low, high], -1).reshape(-1, 2), axis=0, return_inverse=True)
        inverse = inverse.ravel()
        self.tri_edges = inverse.reshape(-1, 3)
        self.sign = np.where(pairs[:, :, 0] < pairs[:, :, 1], 1.0, -1.0)
        self.n_nodes = len(nodes)
        self.keys = self.edges[:, 0]*len(nodes) + self.edges[:, 1]          # sorted, as np.unique gives
        self.boundary = np.bincount(inverse, minlength=len(self.edges)) == 1
        p = nodes[triangles]
        r0, z0 = p[:, 0, 0], p[:, 0, 1]
        dr1, dz1 = p[:, 1, 0] - r0, p[:, 1, 1] - z0
        dr2, dz2 = p[:, 2, 0] - r0, p[:, 2, 1] - z0
        det = dr1*dz2 - dr2*dz1
        area = np.abs(det)/2
        gr = np.stack([dz1 - dz2, dz2, -dz1], axis=1)/det[:, None]               # d lambda / dr
        gz = np.stack([dr2 - dr1, -dr2, dr1], axis=1)/det[:, None]               # d lambda / dz
        # w = l_a grad l_b - l_b grad l_a; curl (dz w_r - dr w_z) = 2 (dz l_a dr l_b - dr l_a dz l_b)
        self.curl = np.stack([2*(gz[:, a]*gr[:, b] - gr[:, a]*gz[:, b]) for a, b in local], axis=1)*self.sign
        r_mid = p[:, :, 0].mean(axis=1)
        bary, weights = triangle_symmetric_rule(6)
        mass = np.zeros((len(triangles), 3, 3))
        for q, w in enumerate(weights):
            lam = bary[q]
            rq = lam @ p[:, :, 0].T
            vec = np.stack([np.stack([lam[a]*gr[:, b] - lam[b]*gr[:, a], lam[a]*gz[:, b] - lam[b]*gz[:, a]], -1)
                            for a, b in local], 1)
            mass += (w*rq)[:, None, None]*np.einsum("tic,tjc->tij", vec, vec)
        self.mass = mass*(2*np.pi*area)[:, None, None]*self.sign[:, :, None]*self.sign[:, None, :]
        self.stiff = (self.curl[:, :, None]*self.curl[:, None, :])*(2*np.pi*r_mid*area)[:, None, None]
        self.rows = np.repeat(self.tri_edges, 3, axis=1).ravel()
        self.cols = np.tile(self.tri_edges, (1, 3)).ravel()
        # the basis at the centroid (lambda = 1/3): w = (grad l_b - grad l_a)/3
        self.centre = np.stack([np.stack([(gr[:, b] - gr[:, a])/3, (gz[:, b] - gz[:, a])/3], -1)
                                for a, b in local], 1)*self.sign[:, :, None]
        owner = np.repeat(np.arange(len(triangles)), 3)
        self.owner = np.zeros(len(self.edges), dtype=int)
        self.owner[inverse] = owner


def _lookup(space, pairs):
    """Edge indices of sorted node pairs (-1 where a pair is not an edge of the mesh)."""
    if np.any(pairs < 0) or np.any(pairs >= space.n_nodes):
        return -np.ones(len(pairs), dtype=int)
    keys = pairs[:, 0]*space.n_nodes + pairs[:, 1]
    at = np.minimum(np.searchsorted(space.keys, keys), len(space.keys) - 1)
    return np.where(space.keys[at] == keys, at, -1)


def _edge_set(space, mesh, tag, label):
    if not isinstance(tag, str):
        raise ValueError(f"{label} must be tags of mesh.boundary_edges")
    if tag not in mesh.boundary_edges:
        raise ValueError(f"{label}: {tag!r} is not a tag of mesh.boundary_edges")
    pairs = np.sort(np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2), axis=1)
    if not len(pairs):
        raise ValueError(f"{label}: {tag!r} has no edges")
    ids = _lookup(space, pairs)
    if np.any(ids < 0) or not np.all(space.boundary[ids]):
        raise ValueError(f"{label}: {tag!r} holds an edge that is not on the boundary of the mesh")
    if len(np.unique(pairs)) != len(pairs) + 1:
        raise ValueError(f"{label}: {tag!r} must be one connected chain of edges")
    return ids


def _uniform(values, triangles, label, what):
    v = values[triangles]
    if np.any(np.abs(v - v[0]) > 1e-12*np.abs(v[0])):
        raise ValueError(f"{label}: the {what} next to it must be uniform")
    return v[0]


def _coax_cutoffs(a, b, count):
    """The first roots chi of J0(chi a) Y0(chi b) - J0(chi b) Y0(chi a): the TM0n cutoffs of a coax."""
    f = lambda x: j0(x*a)*y0(x*b) - j0(x*b)*y0(x*a)                       # noqa: E731
    step = np.pi/(b - a)/50
    x, out = step, []
    while len(out) < count:
        while f(x)*f(x + step) > 0:
            x += step
        out.append(brentq(f, x, x + step, xtol=1e-14*x))
        x += step
    return out


#: the modes above TEM of a port that ``higher_mode_error`` counts
_HIGHER_MODES = 5


def _higher_modes(p, nodes, edges):
    """``(cutoffs (n,), weights (n, port edges))`` of a port: weights @ (edge values) is the mode's part of the tangential E,
    normalized so that its square is int |E_n|^2 dA over the port."""
    ends = np.sort(nodes[edges][:, :, 0 if p.kind == "coax" else 1], axis=1)              # r or z of the edge ends
    length = ends[:, 1] - ends[:, 0]
    x, w = np.polynomial.legendre.leggauss(6)
    points = ends[:, :1] + length[:, None]*(x + 1)/2
    if p.kind == "coax":
        cutoffs = np.array(_coax_cutoffs(p.a, p.b, _HIGHER_MODES))
        profile = lambda c, r: j1(c*r)*y0(c*p.a) - y1(c*r)*j0(c*p.a)      # noqa: E731
        area = 2*np.pi*points
    else:
        cutoffs = np.pi*np.arange(1, _HIGHER_MODES + 1)/(p.z2 - p.z1)
        profile = lambda c, z: np.cos(c*(z - p.z1))                       # noqa: E731
        area = np.full(points.shape, 2*np.pi*p.R)
    values = np.array([profile(c, points) for c in cutoffs])
    dA = area*w*length[:, None]/2
    norm = np.sqrt(np.sum(values**2*dA, axis=(1, 2)))
    return cutoffs, np.sum(values*dA, axis=2)/length*p.g/norm[:, None]    # E = g v / length on each edge


def _higher_mode_admittance(p, cutoffs, k, omega):
    """``(|H_phi / E| of the outgoing modes, their decay in 1/m)`` in the port's medium."""
    kappa = np.sqrt(cutoffs**2 - k**2 + 0j)
    ec = epsilon_0*p.eps - 1j*p.sigma/omega
    ratio = 1.0
    if p.kind == "radial":
        x = kappa*p.R
        ratio = ive(1, x)/ive(0, x) if p.inner else kve(1, x)/kve(0, x)
    return np.abs(omega*ec/kappa*ratio), np.abs(kappa.real)


class _Port:
    pass


def _ports(mesh, space, ports, eps, mu, sigma, axis, walls, allow_none=False):
    if isinstance(ports, (str, Mapping)) or not hasattr(ports, "__iter__"):
        raise ValueError("ports must be a sequence of mesh.boundary_edges tags")
    ports = tuple(ports)
    if not ports and not allow_none:
        raise ValueError("ports must name at least one port")
    if len(set(ports)) != len(ports):
        raise ValueError("ports names a tag twice")
    nodes = mesh.nodes
    scale = float(np.max(np.abs(nodes)))
    out, used = [], set()
    for tag in ports:
        ids = _edge_set(space, mesh, tag, "ports")
        if used & set(ids.tolist()):
            raise ValueError(f"ports: {tag!r} shares an edge with another port")
        used |= set(ids.tolist())
        tris = space.owner[ids]
        ends = space.edges[ids]
        r, z = nodes[np.unique(ends), 0], nodes[np.unique(ends), 1]
        p = _Port()
        p.tag, p.ids = tag, ids
        centroid = nodes[mesh.triangles[tris]].mean(axis=1)
        lo, hi = nodes[ends[:, 0]], nodes[ends[:, 1]]
        if np.ptp(z) <= _GEOMETRY*scale:
            p.kind = "coax"
            p.a, p.b, p.z = float(r.min()), float(r.max()), float(z.mean())
            if p.a <= 1e-12*scale:
                raise ValueError(f"ports: coaxial port {tag!r} reaches the axis; it needs an inner conductor (a > 0)")
            p.g = np.sign(hi[:, 0] - lo[:, 0])                     # V = int_a^b E_r dr = g . E
            side = np.sign(centroid[:, 1] - p.z)
        elif np.ptp(r) <= _GEOMETRY*scale:
            p.kind = "radial"
            p.R, p.z1, p.z2 = float(r.mean()), float(z.min()), float(z.max())
            if p.R <= 1e-12*scale:
                raise ValueError(f"ports: radial port {tag!r} lies on the axis")
            p.g = np.sign(hi[:, 1] - lo[:, 1])                     # V = int_z1^z2 E_z dz = g . E
            side = np.sign(centroid[:, 0] - p.R)
            p.inner = bool(side[0] > 0)                            # the mesh lies outside R
        else:
            raise ValueError(f"ports: {tag!r} must be a straight segment z = const (coaxial) or r = const (radial)")
        if np.any(side != side[0]):
            raise ValueError(f"ports: the mesh lies on both sides of port {tag!r}")
        if np.any(walls[ids]):
            raise ValueError(f"ports: {tag!r} is also a magnetic wall")
        p.eps = _uniform(eps, tris, f"ports {tag!r}", "relative permittivity")
        p.mu = _uniform(mu, tris, f"ports {tag!r}", "relative permeability")
        p.sigma = _uniform(sigma, tris, f"ports {tag!r}", "electrical conductivity")
        if p.kind == "radial" and (p.eps.imag != 0 or p.mu.imag != 0 or p.sigma != 0):
            raise ValueError(f"ports: the medium at radial port {tag!r} must be lossless")
        if p.kind == "coax":
            p.cutoff = _coax_cutoffs(p.a, p.b, 1)[0]
        out.append(p)
    return tuple(out)


class _Open:
    pass


def _open_boundary(mesh, space, tag, eps, mu, sigma, walls, factor=1):
    ids = _edge_set(space, mesh, tag, "open_boundary")
    ends = space.edges[ids]
    nodes = np.unique(ends)
    r, z = mesh.nodes[nodes, 0], mesh.nodes[nodes, 1]
    (twice_c, rest), *_ = np.linalg.lstsq(np.column_stack([z, np.ones_like(z)]), r**2 + z**2, rcond=None)
    center = twice_c/2
    radius = float(np.sqrt(rest + center**2)) if rest + center**2 > 0 else 0.0
    if not radius > 0 or np.max(np.abs(np.hypot(r, z - center) - radius)) > 1e-6*radius:
        raise ValueError(f"open_boundary {tag!r} must lie on one circle centred on the axis r = 0")
    theta = np.arctan2(r, z - center)
    low, high, tol = float(theta.min()), float(theta.max()), 1e-6
    if abs(low) < tol and abs(high - np.pi) < tol:
        first, step = 1, 1
    elif abs(low) < tol and abs(high - np.pi/2) < tol or abs(low - np.pi/2) < tol and abs(high - np.pi) < tol:
        # the plane through the centre: conducting (odd degrees) unless its edges are magnetic walls (even)
        plane = np.flatnonzero(space.boundary & np.all(np.abs(mesh.nodes[space.edges, 1] - center) <= 1e-9*radius,
                                                       axis=1))
        magnetic = bool(len(plane)) and bool(np.all(walls[plane]))
        first, step = (2, 2) if magnetic else (1, 2)
    else:
        raise ValueError(f"open_boundary {tag!r} must run from the axis to the axis (a sphere) or from the axis "
                         "to the plane through its centre (a hemisphere)")
    o = _Open()
    tris = space.owner[ids]
    o.tag, o.ids, o.radius, o.center = tag, ids, radius, float(center)
    o.eps = _uniform(eps, tris, f"open_boundary {tag!r}", "relative permittivity")
    o.mu = _uniform(mu, tris, f"open_boundary {tag!r}", "relative permeability")
    o.sigma = _uniform(sigma, tris, f"open_boundary {tag!r}", "electrical conductivity")
    # p_n,e = (t_e . theta_hat)/L_e int_e P_n^1(cos theta) 2 pi r ds, and the norms int (P_n^1)^2 dS.
    # One degree per arc edge (``factor`` times that): the tangential trace is constant on each edge,
    # so its multipole coefficients decay only algebraically and the truncation is part of the mesh
    # error, shrinking with it (docs: the doubling difference converges at second order).
    count = len(ids)*factor
    o.modes = np.arange(first, first + count*step, step)
    x, w = _GAUSS
    s = (x + 1)/2
    a, b = mesh.nodes[ends[:, 0]], mesh.nodes[ends[:, 1]]
    points = a[:, None, :] + s[None, :, None]*(b - a)[:, None, :]
    length = np.linalg.norm(b - a, axis=1)
    weight = (w/2)[None, :]*length[:, None]*2*np.pi*points[..., 0]
    cos_theta = (points[..., 1] - o.center)/np.hypot(points[..., 0], points[..., 1] - o.center)
    legendre = np.stack([lpmv(1, n, cos_theta) for n in o.modes])                # (K, E, Q)
    mid = (a + b)/2
    th = np.arctan2(mid[:, 0], mid[:, 1] - o.center)
    along = np.sign((b - a)[:, 0]*np.cos(th) - (b - a)[:, 1]*np.sin(th))        # theta_hat = (cos, -sin)
    o.p = np.einsum("keq,eq->ke", legendre, weight)*(along/length)[None, :]
    o.norm = np.einsum("keq,eq->k", legendre**2, weight)
    return o


def _log_derivative(modes, x):
    """G_n = [x h_n(x)]' / (x h_n(x)) of the outgoing spherical Hankel function, exp(+i omega t).

    h = j_n - i y_n; the ratio q_n = h_{n-1}/h_n follows the forward recurrence
    1/q_{n+1} = (2n+1)/x - q_n, stable for the dominant y_n; G_n = q_n - n/x.
    """
    h0 = spherical_jn(0, x) - 1j*spherical_yn(0, x)
    h1 = spherical_jn(1, x) - 1j*spherical_yn(1, x)
    q = {1: h0/h1}
    for n in range(1, int(modes.max())):
        q[n + 1] = 1/((2*n + 1)/x - q[n])
    return np.array([q[n] - n/x for n in modes])


# -- inputs -------------------------------------------------------------------------------------------------

def _frequencies(frequency):
    refuse_text("frequency", frequency)
    f = np.atleast_1d(np.asarray(frequency))
    if isinstance(frequency, (bool, np.bool_)) or f.ndim != 1 or not len(f) or f.dtype.kind not in "iuf":
        raise ValueError("frequency must be a finite real scalar > 0 or a 1D array of them, in Hz")
    f = f.astype(float)
    if not np.all(np.isfinite(f)) or np.any(f <= 0):
        raise ValueError("frequency must be a finite real scalar > 0 or a 1D array of them, in Hz")
    return f


def _tags(value, label):
    if value is None:
        return ()
    if isinstance(value, str):
        return (value,)
    if isinstance(value, Mapping) or not hasattr(value, "__iter__"):
        raise ValueError(f"{label} must be tags of mesh.boundary_edges")
    return tuple(value)


def _references(value, port_list):
    if value is None:
        return None
    if not isinstance(value, Mapping):
        raise ValueError("reference_impedance must map coaxial port tags to real impedances in Ohm")
    tags = [p.tag for p in port_list]
    unknown = [k for k in value if k not in tags]
    if unknown:
        raise ValueError(f"reference_impedance: unknown port(s) {unknown}")
    if any(p.kind == "radial" for p in port_list):
        raise ValueError("reference_impedance is not available with radial ports")
    out = []
    for p in port_list:
        if p.tag in value:
            z = finite_scalar(value[p.tag], f"reference_impedance[{p.tag!r}]")
            if z <= 0:
                raise ValueError(f"reference_impedance[{p.tag!r}] must be a finite real scalar > 0")
            out.append(z)
        else:
            out.append(None)
    return out


def _renormalise(S, Z0, refs):
    """Voltage-wave S referred to Z0 (per frequency) -> referred to refs, through Z = R0 (1+S)(1-S)^-1 R0."""
    out = np.empty_like(S)
    eye = np.eye(S.shape[1])
    for fi in range(S.shape[0]):
        z0 = Z0[fi]
        zr = np.array([z0[i] if r is None else r for i, r in enumerate(refs)])
        root0 = np.diag(np.sqrt(z0))
        Z = root0 @ (eye + S[fi]) @ np.linalg.inv(eye - S[fi]) @ root0
        rootr = np.diag(1/np.sqrt(zr))
        Zn = rootr @ Z @ rootr
        out[fi] = (Zn - eye) @ np.linalg.inv(Zn + eye)
    return out


# -- the solve ----------------------------------------------------------------------------------------------

def solve_axisymmetric_tm0(mesh, *, frequency, ports, relative_permittivity=1.0, relative_permeability=1.0,
                           electrical_conductivity=None, open_boundary=None, magnetic_walls=None,
                           reference_impedance=None):
    """Scattering parameters and TM0 fields of a body of revolution, in SI, exp(-i omega t).

    mesh: a conforming triangle mesh of the (r, z) half plane in metres, r >= 0, covering the
        dielectric only: perfect conductors are holes, and every boundary edge that is not a
        port, the open boundary, a magnetic wall or on the axis is a conducting wall.
    frequency: f in Hz > 0, a scalar or a 1D array.
    ports: boundary-edge tags, in order. A tag on a segment z = const between radii a > 0 and
        b is a coaxial port (TEM mode), on a segment r = R between two plates a radial port
        (radial TEM mode). The medium next to a port must be uniform, a radial port's lossless.
        A frequency at or above the port's first higher mode (TM01 of the coax; k d >= pi
        between the plates) is refused.
    relative_permittivity, relative_permeability: scalars or exact region-name tables; complex
        values in exp(-i omega t) with Re > 0 and Im >= 0 (loss).
    electrical_conductivity: sigma in S/m >= 0, scalar or region table; None is 0. It adds
        i sigma/omega to the permittivity.
    open_boundary: the tag of an arc of a sphere centred on the axis (axis to axis), or of a
        hemisphere from the axis to the plane through its centre (conducting, or a magnetic
        wall), outside which space is homogeneous and unbounded.
    magnetic_walls: boundary-edge tags with n x H = 0 (a magnetic wall or symmetry plane).
    reference_impedance: real Ohm > 0 per coaxial port, ``{tag: Z}`` (others keep Z0); not
        with radial ports.

    Returns an AxisymmetricTM0Result. A str for a quantity raises TypeError. Out of scope:
    fields that vary with phi, non-axisymmetric returns, nonlinear media, time domain.
    """
    return _solve(mesh, frequency=frequency, ports=ports, relative_permittivity=relative_permittivity,
                  relative_permeability=relative_permeability, electrical_conductivity=electrical_conductivity,
                  open_boundary=open_boundary, magnetic_walls=magnetic_walls,
                  reference_impedance=reference_impedance)


class _TreeCotree:
    """The A-phi change of variables on the free edges: e_free = C a' - G phi, scaled.

    phi is one value per vertex of the contracted graph: the nodes joined by held edges
    (conducting walls, prescribed edges) form one vertex each, so the gradient of phi
    vanishes on every held edge and the curl annihilates it. A spanning forest of the free
    edges between contracted vertices carries no a' (tree-cotree gauge); a' lives on the other
    free edges, phi on the vertices less one reference per connected component. The map onto
    the free edge values is one to one, so the discrete solution is the E formulation's. The
    symmetric scaling of the phi columns by s/omega splits the system as omega -> 0 into a
    gauged curl-curl block and a Laplace block -s^2 G^T M G; s^2 balances their diagonals.
    """

    def __init__(self, space, free, held, mu, eps):
        n = space.n_nodes
        tied = space.edges[held]
        joined = sp.coo_matrix((np.ones(len(tied)), (tied[:, 0], tied[:, 1])), shape=(n, n))
        _, vertex = connected_components(joined, directed=False)          # contracted vertex per node
        edges = space.edges[free]
        u, v = vertex[edges[:, 0]], vertex[edges[:, 1]]
        lo, hi = np.minimum(u, v), np.maximum(u, v)
        loop = lo == hi
        pairs, first = np.unique(np.stack([lo[~loop], hi[~loop]], 1), axis=0, return_index=True)
        m = int(vertex.max()) + 1
        graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(m, m)).tocsr()
        tree = minimum_spanning_tree(graph).tocoo()
        tree_pairs = np.minimum(tree.row, tree.col).astype(np.int64)*m + np.maximum(tree.row, tree.col)
        candidates = np.flatnonzero(~loop)[first]                         # one free edge per vertex pair
        is_tree = np.zeros(len(free), dtype=bool)
        keys = pairs[:, 0].astype(np.int64)*m + pairs[:, 1]
        is_tree[candidates[np.isin(keys, tree_pairs)]] = True
        cotree = ~is_tree
        used = np.unique(np.concatenate([u, v]))
        count, component = connected_components(graph, directed=False)
        _, first_of = np.unique(component[used], return_index=True)    # one reference vertex per component
        phi = np.setdiff1d(used, used[first_of])
        column = -np.ones(m, dtype=int)
        column[phi] = np.arange(len(phi))
        rows = np.arange(len(free))
        n_cot = int(cotree.sum())
        if n_cot + len(phi) != len(free):
            raise RuntimeError("tree-cotree count mismatch")                 # a bug, not a user error
        C = sp.csr_matrix((np.ones(n_cot), (rows[cotree], np.arange(n_cot))), shape=(len(free), n_cot))
        g_rows, g_cols, g_vals = [], [], []
        for ends, sign in ((v, 1.0), (u, -1.0)):
            ok = (column[ends] >= 0) & ~loop
            g_rows.append(rows[ok])
            g_cols.append(column[ends[ok]])
            g_vals.append(np.full(ok.sum(), sign))
        G = sp.csr_matrix((np.concatenate(g_vals), (np.concatenate(g_rows), np.concatenate(g_cols))),
                          shape=(len(free), len(phi)))
        local = (space.stiff/(mu_0*np.real(mu))[:, None, None]).ravel()
        K = sp.csr_matrix((local, (space.rows, space.cols)), shape=(len(space.edges),)*2)[free][:, free]
        local = (space.mass*(epsilon_0*np.real(eps))[:, None, None]).ravel()
        M = sp.csr_matrix((local, (space.rows, space.cols)), shape=(len(space.edges),)*2)[free][:, free]
        top, bottom = (C.T @ K @ C).diagonal(), (G.T @ M @ G).diagonal()
        self.scale = float(np.sqrt(np.mean(np.abs(top))/np.mean(np.abs(bottom)))) if len(top) and len(bottom) \
            else 1.0
        self.C, self.G = C, G

    def transform(self, omega):
        return sp.hstack([self.C.astype(complex), (-self.scale/omega)*self.G]).tocsr()


def _gradient_lift(space, ids, values):
    """Edge values -(V(high) - V(low)) of a nodal V integrated along the held edges ``ids``.

    V starts at 0 at one node of each connected chain of held edges and follows their values
    (an edge value is the line integral of E = -grad V); V is 0 off the held nodes.
    """
    V = np.zeros(space.n_nodes, dtype=complex)
    seen = np.zeros(space.n_nodes, dtype=bool)
    lookup = {int(k): complex(x) for k, x in zip(ids, values)}
    adjacency = {}
    for k, (a, b) in zip(ids.tolist(), space.edges[ids].tolist()):
        adjacency.setdefault(a, []).append((b, k, 1.0))                  # V(b) = V(a) - value
        adjacency.setdefault(b, []).append((a, k, -1.0))                 # V(a) = V(b) + value
    for start in adjacency:
        if seen[start]:
            continue
        seen[start] = True
        stack = [start]
        while stack:
            node = stack.pop()
            for other, k, sign in adjacency[node]:
                if not seen[other]:
                    V[other] = V[node] - sign*lookup[k]
                    seen[other] = True
                    stack.append(other)
    return -(V[space.edges[:, 1]] - V[space.edges[:, 0]])


def _check_condition(matrix, lu, f):
    """Refuse when the 1-norm condition number estimate times eps exceeds _CONDITION.

    kappa_1 ~ ||A||_1 onenormest(A^-1), A^-1 applied through the LU factors. The direct solve's
    relative error is bounded by about kappa eps. Solving for the edge values directly (the internal
    formulation "e") makes kappa grow as 1/(k h)^2 at low frequency; the A-phi path keeps it bounded.
    """
    inverse = LinearOperator(matrix.shape, matvec=lu.solve, rmatvec=lambda x: lu.solve(x, trans="H"),
                             dtype=complex)
    kappa = float(abs(matrix).sum(axis=0).max())*float(onenormest(inverse))
    if kappa*np.finfo(float).eps > _CONDITION:
        raise ValueError(f"frequency {f:g} Hz: the estimated condition number {kappa:.2e} of the system loses more "
                         f"than {_CONDITION:g} of relative accuracy; use a static "
                         f"solver or a higher frequency")


def _prescribed_values(mesh, space, ids, field):
    """Line integrals of field(points) -> (Q, 2) (r, z) along the given edges, low -> high node."""
    x, w = _GAUSS
    s = (x + 1)/2
    ends = space.edges[ids]
    a, b = mesh.nodes[ends[:, 0]], mesh.nodes[ends[:, 1]]
    points = (a[:, None, :] + s[None, :, None]*(b - a)[:, None, :]).reshape(-1, 2)
    values = np.asarray(field(points)).reshape(len(ids), len(s), 2)
    return np.einsum("eqc,ec,q->e", values, b - a, w/2)


def _port_terms(p, omega, f):
    """Kernel (exp(+i omega t)) terms of one port at omega: (k, block on p.ids, drive on p.ids, Z0, incident
    amplitude, wave data for S, incident power)."""
    ec = epsilon_0*p.eps - 1j*p.sigma/omega
    k = omega*np.sqrt(mu_0*p.mu*ec)
    k = -k if k.imag > 0 else k                                # decaying: Im k <= 0 in exp(+i omega t)
    eta = np.sqrt(mu_0*p.mu/ec)
    eta = -eta if eta.real < 0 else eta
    if p.kind == "coax":
        if k.real >= p.cutoff:
            raise ValueError(f"ports: frequency {f:g} Hz is at or above the TM01 cutoff of coaxial port "
                             f"{p.tag!r}: a single-mode port needs a lower frequency")
        z0 = eta*np.log(p.b/p.a)/(2*np.pi)
        v_in = np.sqrt(2*z0)                                   # a = V_in / sqrt(2 Z0) = 1
        return (k, 1j*omega/z0*np.outer(p.g, p.g), 2j*omega*v_in/z0*p.g, z0, v_in, z0, z0.real/abs(z0))
    d = p.z2 - p.z1
    if k.real*d >= np.pi:
        raise ValueError(f"ports: frequency {f:g} Hz carries a higher plate mode at radial port {p.tag!r} "
                         f"(k d >= pi)")
    x = k*p.R
    if p.inner:                                                # incoming = outward-going H^(2)
        f_in, f_out, g_in, g_out, s = hankel2(1, x), hankel1(1, x), hankel2(0, x), hankel1(0, x), -1.0
    else:
        f_in, f_out, g_in, g_out, s = hankel1(1, x), hankel2(1, x), hankel1(0, x), hankel2(0, x), 1.0
    norm = np.sqrt(2*eta*d/k)
    amplitude = 1/norm                                         # a = A N = 1
    return (k, s*(omega*2*np.pi*p.R/eta)*(f_out/g_out)/d*np.outer(p.g, p.g),
            s*1j*omega*2*np.pi*p.R*amplitude*(f_in - f_out*g_in/g_out)*p.g,
            -1j*eta*d*g_out/(2*np.pi*p.R*f_out), amplitude, (d, eta, norm, g_in, g_out), 1.0)


def _open_terms(open_, omega):
    """Kernel block of the open boundary's Dirichlet-to-Neumann map on open_.ids at omega."""
    ec = epsilon_0*open_.eps - 1j*open_.sigma/omega
    k = omega*np.sqrt(mu_0*open_.mu*ec)
    k = -k if k.imag > 0 else k
    eta = np.sqrt(mu_0*open_.mu/ec)
    eta = -eta if eta.real < 0 else eta
    G = _log_derivative(open_.modes, k*open_.radius)
    return (omega/eta)*np.einsum("k,ki,kj->ij", 1/(G*open_.norm), open_.p, open_.p)


def _port_wave(p, v, incident, wave, driven):
    """Kernel S entry of port p from its voltage v (the incident amplitude counts when the port is driven)."""
    if p.kind == "coax":
        return (v - (incident if driven else 0.0))/np.sqrt(2*wave)
    d, eta, norm, g_in, g_out = wave
    a_in = incident if driven else 0.0
    return -(v/d/(-1j*eta) - a_in*g_in)/g_out*norm                    # b = -N B: reciprocal S


def _solve(mesh, *, frequency, ports, relative_permittivity=1.0, relative_permeability=1.0,
           electrical_conductivity=None, open_boundary=None, magnetic_walls=None, reference_impedance=None,
           prescribed=None, open_modes=1, formulation="a-phi", edges_out=None, context_out=None):
    """The solve. Tests only: ``prescribed``, ``(boundary edge node pairs, f -> (points -> kernel E))``,
    held edges driven by one extra excitation after the ports (S covers the ports only);
    ``open_modes`` multiplies the number of multipole degrees on the open boundary; ``formulation``
    "e" solves for the edge values directly (the formulation before the low-frequency change);
    ``edges_out``, a list, receives the kernel edge solution (edges, columns) of every frequency;
    ``context_out``, a dict, receives the frequency-independent setup (for the reduced-model sweep)."""
    for name, value in (("relative_permittivity", relative_permittivity),
                        ("relative_permeability", relative_permeability),
                        ("electrical_conductivity", electrical_conductivity),
                        ("reference_impedance", reference_impedance)):
        refuse_text(name, value)
    freq = _frequencies(frequency)
    nodes = np.asarray(mesh.nodes, dtype=float)
    triangles = np.asarray(mesh.triangles, dtype=int)
    if nodes.ndim != 2 or nodes.shape[1] != 2 or not np.all(np.isfinite(nodes)):
        raise ValueError("mesh.nodes must be finite (r, z) pairs")
    scale = float(np.max(np.abs(nodes[:, 0])))
    if not scale > 0:
        raise ValueError("the mesh lies on the axis r = 0")
    if np.any(nodes[:, 0] < -1e-12*scale):
        raise ValueError("an axisymmetric mesh needs r >= 0 at every node")
    axis = nodes[:, 0] <= 1e-12*scale
    eps = _material(mesh, relative_permittivity, "relative_permittivity", allow_complex=True)
    mu = _material(mesh, relative_permeability, "relative_permeability", allow_complex=True)
    sigma = np.zeros(len(triangles)) if electrical_conductivity is None else _material(
        mesh, electrical_conductivity, "electrical_conductivity", allow_complex=False, nonnegative=True)
    space = _Space(nodes, triangles)
    n_edges = len(space.edges)
    walls = np.zeros(n_edges, dtype=bool)
    for tag in _tags(magnetic_walls, "magnetic_walls"):
        walls[_edge_set(space, mesh, tag, "magnetic_walls")] = True
    port_list = _ports(mesh, space, ports, eps, mu, sigma, axis, walls, prescribed is not None)
    open_ = None
    if open_boundary is not None:
        if not isinstance(open_boundary, str):
            raise ValueError("open_boundary must be the tag of mesh.boundary_edges on the open sphere")
        open_ = _open_boundary(mesh, space, open_boundary, eps, mu, sigma, walls, open_modes)
        if set(open_.ids.tolist()) & {int(e) for p in port_list for e in p.ids}:
            raise ValueError("open_boundary shares an edge with a port")
    refs = _references(reference_impedance, port_list)
    # conducting walls: boundary edges that are none of the above and not on the axis
    on_axis = np.all(axis[space.edges], axis=1)
    open_edges = np.zeros(n_edges, dtype=bool)
    if open_ is not None:
        open_edges[open_.ids] = True
    port_edges = np.zeros(n_edges, dtype=bool)
    for p in port_list:
        port_edges[p.ids] = True
    held = space.boundary & ~on_axis & ~walls & ~open_edges & ~port_edges
    driven = None
    if prescribed is not None:
        pairs = np.sort(np.asarray(prescribed[0], dtype=int).reshape(-1, 2), axis=1)
        driven = _lookup(space, pairs)
        held[driven] = True
    free = np.flatnonzero(~held)
    if formulation not in ("a-phi", "e"):
        raise ValueError("formulation must be 'a-phi' or 'e'")
    gauge = _TreeCotree(space, free, np.flatnonzero(held), mu, eps) if formulation == "a-phi" else None
    if context_out is not None:
        context_out.update(space=space, ports=port_list, open=open_, refs=refs, free=free, eps=eps, mu=mu,
                           sigma=sigma)
    n_ports = len(port_list)
    n_cols = n_ports + (driven is not None)
    F = len(freq)
    S = np.zeros((F, n_ports, n_ports), complex)
    Hs = np.zeros((F, n_cols, len(triangles)), complex)
    Es = np.zeros((F, n_cols, len(triangles), 2), complex)
    Z0s = np.zeros((F, n_ports), complex)
    ks = np.zeros((F, n_ports), complex)
    P_inc = np.zeros((F, n_ports))
    P_rad = np.zeros((F, n_cols))
    P_loss = np.zeros((F, n_cols))
    mode_error, mode_decay = np.zeros((F, n_ports, n_ports)), np.zeros((F, n_ports))
    higher = [_higher_modes(p, nodes, space.edges[p.ids]) for p in port_list]
    for fi, f in enumerate(freq):
        omega = 2*np.pi*f
        eps_c = epsilon_0*eps - 1j*sigma/omega                     # kernel: exp(+i omega t)
        mu_abs = mu_0*mu
        curl = sp.csr_matrix(((space.stiff/mu_abs[:, None, None]).ravel(), (space.rows, space.cols)),
                             shape=(n_edges,)*2)                       # annihilates gradients exactly
        mass = sp.csr_matrix(((-omega**2*space.mass*eps_c[:, None, None]).ravel(), (space.rows, space.cols)),
                             shape=(n_edges,)*2)
        K = curl + mass
        b_rows, b_cols, b_vals = [], [], []
        rhs = np.zeros((n_edges, n_cols), complex)
        incident, waves = [], []

        def add(ids, block):
            ii, jj = np.meshgrid(ids, ids, indexing="ij")
            b_rows.append(ii.ravel())
            b_cols.append(jj.ravel())
            b_vals.append(np.asarray(block).ravel())
        for j, p in enumerate(port_list):
            k, block, drive, z0_value, v_in, wave, power = _port_terms(p, omega, f)
            ks[fi, j] = k
            add(p.ids, block)
            rhs[p.ids, j] = drive
            Z0s[fi, j] = z0_value
            incident.append(v_in)
            waves.append(wave)
            P_inc[fi, j] = power
        open_block = None
        if open_ is not None:
            open_block = _open_terms(open_, omega)
            add(open_.ids, open_block)
        rest = mass                                                    # everything but the curl part
        if b_rows:
            rest = rest + sp.csr_matrix((np.concatenate(b_vals), (np.concatenate(b_rows), np.concatenate(b_cols))),
                                        shape=K.shape)
        rest = rest.tocsr()
        A = (curl + rest).tocsr()
        e = np.zeros((n_edges, n_cols), complex)
        if driven is not None:
            values = _prescribed_values(mesh, space, driven, prescribed[1](f))
            if gauge is not None:
                # lift the gradient part of the held data with a nodal potential: the curl part
                # annihilates it exactly, so only the rest acts on it; the non-gradient remainder
                # on the held edges enters through the whole operator
                lift = _gradient_lift(space, driven, values)
                target = np.zeros(n_edges, complex)
                target[driven] = values
                remainder = np.zeros(n_edges, complex)
                remainder[held] = target[held] - lift[held]          # conducting walls stay at zero
                rhs[:, -1] -= rest @ lift + A @ remainder
                e[:, -1] = lift + remainder
            else:
                e[driven, -1] = values
                rhs[:, -1] -= A @ e[:, -1]
        Aff = A[free][:, free]
        if gauge is None:
            Aff = Aff.tocsc()
            lu = splu(Aff)
            _check_condition(Aff, lu, f)
            e[free] = lu.solve(rhs[free])
        else:
            T = gauge.transform(omega)                                 # e_free = T u
            # the curl part acts on the cotree columns only (it annihilates the gradient columns
            # exactly); forming it on them would add round-off scaled by (s/omega)^2
            Cc = gauge.C.astype(complex)
            curl_ff = curl[free][:, free]
            n_phi = T.shape[1] - Cc.shape[1]
            reduced = (T.T @ rest[free][:, free] @ T
                       + sp.block_diag([Cc.T @ curl_ff @ Cc, sp.csr_matrix((n_phi, n_phi))])).tocsc()
            # complex symmetric and well scaled: a symmetric minimum-degree ordering with diagonal
            # pivots keeps the fill an order of magnitude below COLAMD; the condition check and the
            # equivalence with the E formulation cover the accuracy
            # symmetric diagonal equilibration: the ports' and the open boundary's rank-few terms
            # grow as 1/omega against the Laplace block (the port's Z0 against the structure's
            # impedance); scaling by 1/sqrt|diag| keeps them from inflating the condition number
            weight = 1/np.sqrt(np.abs(reduced.diagonal()))
            Dw = sp.diags(weight)
            reduced = (Dw @ reduced @ Dw).tocsc()
            # without SymmetricMode SuperLU stores seven times the fill on a graded mesh of 28,025 unknowns
            lu = splu(reduced, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
            _check_condition(reduced, lu, f)
            e[free] += T @ (weight[:, None]*lu.solve(weight[:, None]*(T.T @ rhs[free])))
        for j in range(n_ports):
            for i, p in enumerate(port_list):
                S[fi, i, j] = _port_wave(p, p.g @ e[p.ids, j], incident[i], waves[i], i == j)
        for i, (p, (cutoffs, weights)) in enumerate(zip(port_list, higher)):
            admittance, decay = _higher_mode_admittance(p, cutoffs, ks[fi, i], omega)
            mode_decay[fi, i] = decay.min()
            mode_error[fi, i] = admittance @ np.abs(weights @ e[p.ids, :n_ports])**2/(4*P_inc[fi])
        if edges_out is not None:
            edges_out.append(e.copy())
        dofs = e[space.tri_edges]                                      # (T, 3, cols)
        Es[fi] = np.einsum("tkc,tkp->ptc", space.centre, dofs)
        Hs[fi] = np.einsum("tk,tkp->pt", space.curl, dofs)/(-1j*omega*mu_abs)[None, :]
        for j in range(n_cols):
            ej = e[:, j]
            P_loss[fi, j] = float(np.imag(np.conj(ej) @ (K @ ej)))/(2*omega)
            if open_block is not None:
                eo = ej[open_.ids]
                P_rad[fi, j] = float(np.imag(np.conj(eo) @ (open_block @ eo)))/(2*omega)
    if refs is not None:
        S = _renormalise(S, Z0s, refs)
    Zin = np.full((F, n_ports), np.nan + 0j)
    for j, p in enumerate(port_list):
        if p.kind == "coax":
            zr = Z0s[:, j] if refs is None or refs[j] is None else refs[j]
            Zin[:, j] = zr*(1 + S[:, j, j])/(1 - S[:, j, j])
    return AxisymmetricTM0Result(
        mesh=mesh, frequency=_frozen(freq), scattering_parameter=_frozen(to_public(S)),
        input_impedance=_frozen(to_public(Zin)), characteristic_impedance=_frozen(to_public(Z0s)),
        propagation_constant=_frozen(to_public(ks)), magnetic_field=_frozen(to_public(Hs)),
        electric_field=_frozen(to_public(Es)), incident_power=_frozen(P_inc), radiated_power=_frozen(P_rad),
        joule_power=_frozen(P_loss), higher_mode_error=_frozen(mode_error),
        higher_mode_attenuation_constant=_frozen(mode_decay), ports=tuple(p.tag for p in port_list))


#: What orthogonalization leaves of a snapshot is dropped when, times the matrix of its sample, it is at most this
#: share of ``relative_tolerance`` of the drive: the residual the reduced model keeps without it.
_SWEEP_NEGLIGIBLE = 1e-2
#: ... or when it is at most this share of the snapshot's own norm: rounding
_SWEEP_ROUNDING = 1e-14


@dataclass(frozen=True, eq=False)
class AxisymmetricTM0SweepResult(ResultSurface):
    """Scattering matrices of a reduced-model TM0 frequency sweep (exp(-i omega t)).

    frequency: (F,) Hz; scattering_parameter: (F, P, P), as ``solve_axisymmetric_tm0`` defines it (including
    ``reference_impedance``); relative_residual: (F,), the largest relative residual |b - A x| / |b| of the
    drives' reduced solutions over the unconstrained edges (an estimate, not a bound); sample_frequency: (J,)
    Hz, the frequencies solved in full, in the order added; basis_size: the number of real basis vectors;
    greedy_residuals: the largest residual after each step (the first after the three starting samples);
    converged: whether that residual reached ``relative_tolerance``.
    """

    frequency: np.ndarray
    scattering_parameter: np.ndarray
    relative_residual: np.ndarray
    sample_frequency: np.ndarray
    basis_size: int
    greedy_residuals: np.ndarray
    converged: bool

    UNITS = MappingProxyType({"frequency": "Hz", "scattering_parameter": "1", "relative_residual": "1",
                              "sample_frequency": "Hz"})

    def evaluate(self, *, frequency):
        """S of the reduced model, (F, P, P), at frequencies (Hz) inside the swept band; no full solve."""
        values = _frequencies(frequency)
        if values.min() < self.frequency[0] or values.max() > self.frequency[-1]:
            raise ValueError(f"frequencies must lie inside the swept band [{self.frequency[0]!r}, "
                             f"{self.frequency[-1]!r}] Hz")
        out = _frozen(_sweep_online(self.__dict__["_model"], values)[0])
        return out


def _sweep_online(model, freq):
    """Public S (F, P, P) and the relative residual (F,) of the reduced model at freq."""
    ctx, V = model["ctx"], model["basis"]
    free, ports = ctx["free"], ctx["ports"]
    count = len(ports)
    S = np.zeros((len(freq), count, count), complex)
    Z0s = np.zeros((len(freq), count), complex)
    residual = np.zeros(len(freq))
    for fi, f in enumerate(freq):
        omega = 2*np.pi*f
        reduced = model["curl"] - omega**2*model["eps"] + 1j*omega*model["sigma"]
        blocks, rhs_r, drives, incident, waves = [], np.zeros((V.shape[1], count), complex), [], [], []
        for j, p in enumerate(ports):
            _, block, drive, z0_value, v_in, wave, _ = _port_terms(p, omega, f)
            Vp = V[p.ids]
            reduced = reduced + Vp.T @ block @ Vp
            rhs_r[:, j] = Vp.T @ drive
            blocks.append((p.ids, block))
            drives.append(drive)
            Z0s[fi, j] = z0_value
            incident.append(v_in)
            waves.append(wave)
        if ctx["open"] is not None:
            block = _open_terms(ctx["open"], omega)
            Vo = V[ctx["open"].ids]
            reduced = reduced + Vo.T @ block @ Vo
            blocks.append((ctx["open"].ids, block))
        y = np.linalg.solve(reduced, rhs_r)
        x = V @ y                                                        # (edges, P), kernel convention
        image = model["curl_image"] @ y - omega**2*(model["eps_image"] @ y) + 1j*omega*(model["sigma_image"] @ y)
        for ids, block in blocks:
            image[ids] += block @ x[ids]
        worst = 0.0
        for j, p in enumerate(ports):
            target = np.zeros(V.shape[0], complex)
            target[p.ids] = drives[j]
            worst = max(worst, float(np.linalg.norm((image[:, j] - target)[free])/np.linalg.norm(target[free])))
            for i, q in enumerate(ports):
                S[fi, i, j] = _port_wave(q, q.g @ x[q.ids, j], incident[i], waves[i], i == j)
        residual[fi] = worst
    if ctx["refs"] is not None:
        S = _renormalise(S, Z0s, ctx["refs"])
    return to_public(S), residual


def sweep_axisymmetric_tm0(mesh, *, frequency, ports, relative_permittivity=1.0, relative_permeability=1.0,
                           electrical_conductivity=None, open_boundary=None, magnetic_walls=None,
                           reference_impedance=None, relative_tolerance=1e-8, iteration_limit=30):
    """Scattering matrices over many frequencies from a reduced model of ``solve_axisymmetric_tm0``.

    Inputs as for ``solve_axisymmetric_tm0``; frequency: a strictly increasing 1-D array of at least three
    frequencies in Hz (every one admissible for the ports). Each sample frequency is one full solve by the
    public solver's path (the low-frequency gauge included); the real and imaginary parts of the drives'
    edge solutions form a real orthonormal basis, and the reduced system is its congruence projection
    (complex symmetric, so S = S^T). Samples start at both ends and the middle and are added where the
    relative residual is largest until it is at most relative_tolerance (> 0) or iteration_limit (>= 3)
    samples are solved. Returns an AxisymmetricTM0SweepResult; ``converged`` is False when the limit stopped
    the greedy. The residual is an estimate, not a bound.
    """
    freq = _frequencies(frequency)
    if len(freq) < 3 or np.any(np.diff(freq) <= 0):
        raise ValueError("a sweep needs a strictly increasing 1D array of at least three frequencies")
    refuse_text("relative_tolerance", relative_tolerance)
    if isinstance(relative_tolerance, (bool, np.bool_)) or not isinstance(relative_tolerance, (int, float, np.integer,
                                                                                              np.floating)):
        raise TypeError("relative_tolerance must be a real number")
    tolerance = float(relative_tolerance)
    if not (np.isfinite(tolerance) and tolerance > 0.0):
        raise ValueError("relative_tolerance must be a finite number > 0")
    refuse_text("iteration_limit", iteration_limit)
    if isinstance(iteration_limit, (bool, np.bool_)) or not isinstance(iteration_limit, (int, np.integer)):
        raise TypeError("iteration_limit must be an integer")
    if iteration_limit < 3:
        raise ValueError("iteration_limit must be at least 3 (the starting samples)")
    kw = dict(ports=ports, relative_permittivity=relative_permittivity, relative_permeability=relative_permeability,
              electrical_conductivity=electrical_conductivity, open_boundary=open_boundary,
              magnetic_walls=magnetic_walls, reference_impedance=reference_impedance)
    ctx = {}

    def snapshot(f):
        edges = []
        _solve(mesh, frequency=f, edges_out=edges, context_out=ctx if not ctx else None, **kw)
        return edges[0]
    chosen = [0, len(freq)//2, len(freq) - 1]
    snaps = [snapshot(freq[j]) for j in chosen]
    space, free = ctx["space"], ctx["free"]
    n_edges = len(space.edges)
    mu_abs = mu_0*ctx["mu"]
    curl = sp.csr_matrix(((space.stiff/mu_abs[:, None, None]).ravel(), (space.rows, space.cols)), shape=(n_edges,)*2)
    eps_m = sp.csr_matrix(((space.mass*(epsilon_0*ctx["eps"])[:, None, None]).ravel(), (space.rows, space.cols)),
                          shape=(n_edges,)*2)
    sig_m = sp.csr_matrix(((space.mass*ctx["sigma"][:, None, None]).ravel(), (space.rows, space.cols)),
                          shape=(n_edges,)*2)
    basis = np.zeros((n_edges, 0))
    history = []

    def left_residuals(f):
        """For each port's drive at f, v -> the relative residual of a model whose field misses v."""
        omega = 2*np.pi*f
        terms = [(p.ids, *_port_terms(p, omega, f)[1:3]) for p in ctx["ports"]]
        blocks = [(ids, block) for ids, block, _ in terms]
        if ctx["open"] is not None:
            blocks.append((ctx["open"].ids, _open_terms(ctx["open"], omega)))

        def norm(v):
            image = curl @ v - omega**2*(eps_m @ v) + 1j*omega*(sig_m @ v)
            for ids, block in blocks:
                image[ids] += block @ v[ids]
            return np.linalg.norm(image[free])
        sizes = [np.linalg.norm(drive[np.isin(ids, free)]) for ids, _, drive in terms]
        return [lambda v, size=size: norm(v)/size for size in sizes]

    def extend(basis, samples):
        added = []
        for part, norm0, residual in [
                (v, np.linalg.norm(col[free]), left) for f, e in samples
                for col, left in zip(e.T, left_residuals(f)) for v in (col.real, col.imag)]:
            v = np.zeros(n_edges)
            v[free] = part[free]
            for _ in range(2):
                if basis.shape[1]:
                    v = v - basis @ (basis.T @ v)
                if added:
                    stack = np.column_stack(added)
                    v = v - stack @ (stack.T @ v)
            norm = np.linalg.norm(v)
            if norm > _SWEEP_ROUNDING*norm0 and residual(v) > _SWEEP_NEGLIGIBLE*tolerance:
                added.append(v/norm)
        return np.hstack([basis, np.column_stack(added)]) if added else basis
    basis = extend(basis, [(freq[j], snap) for j, snap in zip(chosen, snaps)])
    while True:
        images = [m @ basis for m in (curl, eps_m, sig_m)]
        model = dict(ctx=ctx, basis=basis, curl=basis.T @ images[0], eps=basis.T @ images[1],
                     sigma=basis.T @ images[2], curl_image=images[0], eps_image=images[1], sigma_image=images[2])
        S, residual = _sweep_online(model, freq)
        history.append(float(residual.max()))
        worst = int(np.argmax(residual))
        if residual[worst] <= tolerance or len(chosen) >= iteration_limit or worst in chosen:
            break
        chosen.append(worst)
        basis = extend(basis, [(freq[worst], snapshot(freq[worst]))])
    result = AxisymmetricTM0SweepResult(
        frequency=_frozen(freq), scattering_parameter=_frozen(S), relative_residual=_frozen(residual),
        sample_frequency=_frozen(freq[np.array(chosen)]), basis_size=int(basis.shape[1]),
        greedy_residuals=_frozen(np.array(history)), converged=bool(residual.max() <= tolerance))
    object.__setattr__(result, "_model", model)
    return result
