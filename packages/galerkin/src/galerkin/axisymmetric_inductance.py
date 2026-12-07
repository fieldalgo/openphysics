# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Axisymmetric inductance of a current loop in the (r, z) plane: the H_phi problem.

A current that runs along z and r (a via barrel, the plates it connects, a coaxial
return) makes an azimuthal field ``H = H_phi(r, z) e_phi``. Ampere's law ties it to the
current enclosed by the disk of radius r at height z: ``psi = r H_phi = I_enc / (2 pi)``,
a stream function of ``r J`` (``J_z = d_r psi / r``, ``J_r = -d_z psi / r``).

- In a current-free region ``grad psi = 0``: psi is one constant per region, ``I/(2 pi)``
  inside the loop (``enclosed_regions``) and 0 outside it and on the axis. The field
  there is ``I / (2 pi r)`` whatever the permeability, and its energy
  ``pi mu psi^2 int dr dz / r`` is integrated exactly (the divergence theorem turns
  ``int 1/r`` over a straight-sided triangle into closed-form edge integrals of ln r).
- In a conductor at direct current, ``curl(J / sigma) = 0`` decides how the current
  spreads. It is solved for ``h = H_phi`` itself with P1 triangles, the weak form
  ``int (1/sigma) curl(h e_phi) . curl(v e_phi) 2 pi r dr dz = 0`` with
  ``curl(h e_phi) = (-d_z h, d_r h + h/r)``. ``psi`` as the unknown would put
  ``|grad psi|^2 / r`` on triangles that touch the axis, which diverges for P1;
  ``h`` vanishes on the axis and the ``h/r`` terms stay bounded.
  Conductor nodes on the axis hold h = 0, nodes touching a current-free region hold
  ``psi_k / r``, and conductor edges on the mesh's outer boundary away from the axis
  are terminal faces (natural condition: zero tangential E, so the current crosses
  them normally). A closed loop is driven by an infinitesimal gap.
- In the perfect-conductor limit the field inside conductors is zero and only the
  current-free regions store energy.

``L = 2 W / I^2`` with ``W = 1/2 int mu H_phi^2 dV``. At direct current the
dissipated power is reported twice, as the quadratic form ``int |J|^2 / sigma dV``
(``joule_power``) and as the power that enters through the held nodes (``electric_power``,
the Dirichlet reactions times the held values: the discrete Poynting flux); they agree
to solver precision. See docs/packages/galerkin/axisymmetric_inductance.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.constants import mu_0
from scipy.sparse.linalg import spsolve

from .core.checks import finite_scalar
from .core.materials import region_index, region_property
from .core.quadrature import triangle_symmetric_rule
from .core.triangles import edge_table
from .mesh import Mesh
from ._public import ResultSurface, refuse_text

__all__ = ["AxisymmetricInductanceResult", "solve_axisymmetric_inductance"]

LIMITS = ("direct_current", "perfect_conductor")


@dataclass(frozen=True)
class AxisymmetricInductanceResult(ResultSurface):
    """The inductance of an axisymmetric current loop, over the full revolution.

    Fields: magnetic_field (N,) H_phi in A/m at the nodes (0 on the axis; in the
    perfect-conductor limit 0 inside conductors and the current-free value on their
    surfaces); relative_permeability (M,); magnetic_energy in J; inductance in H;
    current in A; resistance in Ohm (direct current; 0 in the perfect-conductor
    limit); joule_power, ``int |J|^2/sigma dV`` in W, and electric_power, the power
    entering through the held nodes in W (equal to solver precision; both 0 in the
    perfect-conductor limit); limit, "direct_current" or "perfect_conductor".
    Arrays are read-only. ``.units`` maps every quantity field to its SI unit.
    """
    mesh: Mesh
    magnetic_field: np.ndarray
    relative_permeability: np.ndarray
    magnetic_energy: float
    inductance: float
    current: float
    resistance: float
    joule_power: float
    electric_power: float
    limit: str

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "energies and powers"
    UNITS = MappingProxyType({
        "magnetic_field": "A/m", "relative_permeability": "1", "magnetic_energy": "J", "inductance": "H",
        "current": "A", "resistance": "Ohm", "joule_power": "W", "electric_power": "W"})


def _frozen(a):
    a = np.array(a, dtype=float)
    a.setflags(write=False)
    return a


def _names(value, label, names):
    """A tuple of distinct region names from ``value`` (a str is one name)."""
    if isinstance(value, str):
        value = (value,)
    if isinstance(value, Mapping) or not hasattr(value, "__iter__"):
        raise ValueError(f"{label} must be region names of the mesh")
    out = tuple(value)
    if not all(isinstance(n, str) for n in out):
        raise ValueError(f"{label} must be region names of the mesh")
    unknown = [n for n in out if n not in names]
    if unknown:
        raise ValueError(f"{label}: unknown region(s) {unknown}; the mesh has {names}")
    if len(set(out)) != len(out):
        raise ValueError(f"{label} names a region twice")
    return out


def _conductivity(value, conductors, names, regions):
    """(M,) sigma on conductor elements (nan elsewhere)."""
    sigma = np.full(len(regions), np.nan)
    if isinstance(value, Mapping):
        keys = list(value)
        if sorted(keys, key=str) != sorted(conductors):
            raise ValueError(f"electrical_conductivity regions must be exactly the conductors {sorted(conductors)}; "
                             f"got {keys}")
        table = {n: value[n] for n in conductors}
    else:
        table = {n: value for n in conductors}
    for name, v in table.items():
        where = "" if not isinstance(value, Mapping) else f" in region {name!r}"
        v = finite_scalar(v, f"electrical_conductivity{where}")
        if v <= 0:
            raise ValueError(f"electrical_conductivity{where} must be a finite real scalar > 0")
        sigma[regions == names.index(name)] = v
    return sigma


def _inverse_radius_integral(p):
    """(T,) exact int dr dz / r over straight-sided triangles p (T, 3, 2) with r > 0, either orientation.

    div (ln(r/c), 0) = 1/r, so the integral is the sum over the counterclockwise edges of
    (z_b - z_a) times the mean of ln(r/c) along the edge; c is the centroid radius, which
    keeps the logarithms small. The mean of ln over a linear r from r_a to r_b is
    ln(r_a/c) + (1 + d) ln(1 + d)/d - 1 with d = r_b/r_a - 1.
    """
    signed = ((p[:, 1, 0] - p[:, 0, 0])*(p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0])*(p[:, 1, 1] - p[:, 0, 1]))
    c = p[:, :, 0].mean(axis=1)
    total = np.zeros(len(p))
    for a, b in ((0, 1), (1, 2), (2, 0)):
        ra, rb = p[:, a, 0], p[:, b, 0]
        d = rb/ra - 1.0
        small = np.abs(d) < 1e-6
        safe = np.where(small, 1.0, d)
        shape = np.where(small, d/2 - d*d/6 + d**3/12, (1 + safe)*np.log1p(safe)/safe - 1.0)
        total += (p[:, b, 1] - p[:, a, 1])*(np.log(ra/c) + shape)
    return np.sign(signed)*total


def _components(elements, triangles, n_nodes):
    """Labels (len(elements),) of the edge-connected components of the given elements."""
    if len(elements) == 0:
        return np.zeros(0, dtype=int)
    tris = triangles[elements]
    pairs = np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]])
    pairs.sort(axis=1)
    key = pairs[:, 0]*n_nodes + pairs[:, 1]
    owner = np.tile(np.arange(len(elements)), 3)
    order = np.argsort(key, kind="stable")
    key, owner = key[order], owner[order]
    same = key[1:] == key[:-1]
    i, j = owner[1:][same], owner[:-1][same]
    graph = sp.coo_matrix((np.ones(len(i)), (i, j)), shape=(len(elements),)*2)
    _, labels = connected_components(graph, directed=False)
    return labels


def _check_interfaces(triangles, n_nodes, kind, names, regions):
    """Refuse an edge shared by an enclosed and a not-enclosed current-free element."""
    pairs = np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]])
    pairs.sort(axis=1)
    key = pairs[:, 0]*n_nodes + pairs[:, 1]
    owner = np.tile(np.arange(len(triangles)), 3)
    order = np.argsort(key, kind="stable")
    key, owner = key[order], owner[order]
    same = key[1:] == key[:-1]
    a, b = owner[1:][same], owner[:-1][same]
    bad = ((kind[a] == 1) & (kind[b] == 2)) | ((kind[a] == 2) & (kind[b] == 1))
    if np.any(bad):
        k = int(np.flatnonzero(bad)[0])
        inside, outside = (a[k], b[k]) if kind[a[k]] == 1 else (b[k], a[k])
        raise ValueError(f"enclosed_regions region {names[regions[inside]]!r} shares an edge with the current-free "
                         f"region {names[regions[outside]]!r}, which is not enclosed: a current sheet in a "
                         f"non-conductor; put a conductor between them or enclose both")


def _held_values(nodes, triangles, kind, axis, psi_inside, names, regions):
    """(N,) psi held by the current-free elements and the axis (nan where none), refusing conflicts."""
    n = len(nodes)
    inside = np.zeros(n, dtype=bool)
    outside = axis.copy()
    inside[triangles[kind == 1].ravel()] = True
    outside[triangles[kind == 2].ravel()] = True
    on_axis = inside & axis
    if np.any(on_axis):
        element = int(np.flatnonzero((kind == 1) & np.any(axis[triangles], axis=1))[0])
        raise ValueError(f"enclosed_regions region {names[regions[element]]!r} touches the axis r = 0, where the "
                         f"enclosed current gives an infinite field energy")
    clash = inside & outside
    if np.any(clash):
        node = int(np.flatnonzero(clash)[0])
        raise ValueError(f"node {node} at (r, z) = {tuple(float(x) for x in nodes[node])} touches both an enclosed "
                         f"and a not-enclosed current-free region (a point gap in the loop): the field there is "
                         f"infinite; separate them by a conductor")
    held = np.full(n, np.nan)
    held[outside] = 0.0
    held[inside] = psi_inside
    return held


def _conductor_system(nodes, triangles, sigma):
    """Sparse (N, N) matrix of int (1/sigma) curl(h e_phi).curl(v e_phi) 2 pi r over the given triangles."""
    bary, weights = triangle_symmetric_rule(6)
    p = nodes[triangles]                                                         # (T, 3, 2)
    r0, z0 = p[:, 0, 0], p[:, 0, 1]
    dr1, dz1 = p[:, 1, 0] - r0, p[:, 1, 1] - z0
    dr2, dz2 = p[:, 2, 0] - r0, p[:, 2, 1] - z0
    det = dr1*dz2 - dr2*dz1
    area = det/2
    # gradients of the barycentric functions
    gr = np.stack([(dz1 - dz2), dz2, -dz1], axis=1)/det[:, None]                # d/dr
    gz = np.stack([(dr2 - dr1), -dr2, dr1], axis=1)/det[:, None]                # d/dz
    r = bary @ p[:, :, 0].T                                                      # (Q, T)
    local = np.zeros((len(triangles), 3, 3))
    for q, w in enumerate(weights):
        phi = bary[q]                                                            # (3,)
        rq = r[q]
        cr = gr + phi[None, :]/rq[:, None]                                       # d_r h + h/r per basis
        local += (w*rq)[:, None, None]*(gz[:, :, None]*gz[:, None, :] + cr[:, :, None]*cr[:, None, :])
    local *= (2*np.pi*np.abs(area)/sigma)[:, None, None]
    rows = np.repeat(triangles, 3, axis=1).ravel()
    cols = np.tile(triangles, (1, 3)).ravel()
    return sp.csr_matrix((local.ravel(), (rows, cols)), shape=(len(nodes),)*2)


def _conductor_energy(nodes, triangles, h, mu):
    """1/2 int mu h^2 2 pi r over the given triangles (exact for P1 h: degree 3)."""
    bary, weights = triangle_symmetric_rule(6)
    p = nodes[triangles]
    area = 0.5*((p[:, 1, 0] - p[:, 0, 0])*(p[:, 2, 1] - p[:, 0, 1])
                - (p[:, 2, 0] - p[:, 0, 0])*(p[:, 1, 1] - p[:, 0, 1]))
    hq = bary @ h[triangles].T                                                   # (Q, T)
    rq = bary @ p[:, :, 0].T
    return float(np.sum(mu*np.abs(area)*np.pi*(weights[:, None]*hq**2*rq).sum(axis=0)))


def solve_axisymmetric_inductance(mesh, *, current, conductors, enclosed_regions, electrical_conductivity=None,
                                  relative_permeability=1.0, limit="direct_current"):
    """Inductance, field and direct-current resistance of an axisymmetric loop current, in SI.

    mesh: a conforming P1 triangle mesh of the (r, z) half plane in metres, r >= 0, with
        mesh.regions and mesh.region_names. Nodes with r = 0 are on the symmetry axis.
    current: the loop current I in A (finite, nonzero; the inductance does not depend on
        its sign or size).
    conductors: the region names that carry the current. Every other region is current
        free.
    enclosed_regions: the current-free region names inside the loop (psi = I / (2 pi),
        H_phi = I / (2 pi r)). The other current-free regions are outside it (H_phi = 0).
        An enclosed region may not touch the axis, share an edge with a not-enclosed
        current-free region, or meet one at a node.
    electrical_conductivity: direct current only (required there): sigma in S/m > 0, a
        scalar for every conductor or ``{conductor region: sigma}`` naming exactly the
        conductors. Must be None in the perfect-conductor limit.
    relative_permeability: mu_r > 0, a scalar or an exact region-name table (conductors
        included); linear, real.
    limit: "direct_current" (the default: the current spreads as a steady conduction
        current) or "perfect_conductor" (surface currents; no field inside conductors).

    Conductor edges on the mesh's outer boundary away from the axis are terminal faces:
    the current crosses them normally. Every edge-connected conductor component must
    touch the axis or a current-free region. Returns an AxisymmetricInductanceResult.
    A str for a quantity raises TypeError. Out of scope: frequency dependence (skin
    effect), plate-pair resonance, returns that are not axisymmetric, nonlinear mu.
    """
    for name, value in (("current", current), ("electrical_conductivity", electrical_conductivity),
                        ("relative_permeability", relative_permeability)):
        refuse_text(name, value)
    if not isinstance(limit, str) or limit not in LIMITS:
        raise ValueError(f"limit must be one of {LIMITS}")
    current = finite_scalar(current, "current")
    if current == 0:
        raise ValueError("current must be a finite real scalar != 0")
    regions, names = region_index(mesh)
    nodes = np.asarray(mesh.nodes, dtype=float)
    triangles = np.asarray(mesh.triangles, dtype=int)
    if nodes.ndim != 2 or nodes.shape[1] != 2 or not np.all(np.isfinite(nodes)):
        raise ValueError("mesh.nodes must be finite (r, z) pairs")
    scale = float(np.max(np.abs(nodes[:, 0]))) if len(nodes) else 0.0
    if scale <= 0:
        raise ValueError("the mesh lies on the axis r = 0")
    if np.any(nodes[:, 0] < -1e-12*scale):
        raise ValueError("an axisymmetric mesh needs r >= 0 at every node")
    axis = nodes[:, 0] <= 1e-12*scale
    conductors = _names(conductors, "conductors", names)
    enclosed = _names(enclosed_regions, "enclosed_regions", names)
    if not enclosed:
        raise ValueError("enclosed_regions must name at least one current-free region inside the loop")
    both = sorted(set(conductors) & set(enclosed))
    if both:
        raise ValueError(f"regions {both} are both conductors and enclosed_regions")
    mu_r = np.broadcast_to(np.asarray(region_property(mesh, relative_permeability, "relative_permeability",
                                                      positive=True), dtype=float), (len(triangles),))
    conductor_ids = [names.index(n) for n in conductors]
    kind = np.full(len(triangles), 2)                                            # 0 conductor, 1 enclosed, 2 outside
    kind[np.isin(regions, conductor_ids)] = 0
    kind[np.isin(regions, [names.index(n) for n in enclosed])] = 1
    if limit == "direct_current":
        if electrical_conductivity is None:
            raise ValueError("electrical_conductivity is required with limit='direct_current'")
        if not conductors:
            raise ValueError("conductors must name at least one region with limit='direct_current'")
        sigma = _conductivity(electrical_conductivity, conductors, names, regions)
    elif electrical_conductivity is not None:
        raise ValueError("electrical_conductivity must be None with limit='perfect_conductor'")
    _check_interfaces(triangles, len(nodes), kind, names, regions)
    psi_inside = current/(2*np.pi)
    held = _held_values(nodes, triangles, kind, axis, psi_inside, names, regions)
    mu = mu_0*mu_r

    # current-free energy, exact: pi mu psi^2 int dr dz / r on enclosed elements
    inside = np.flatnonzero(kind == 1)
    w_free = float(np.sum(np.pi*mu[inside]*psi_inside**2*_inverse_radius_integral(nodes[triangles[inside]])))

    field = np.zeros(len(nodes))
    free_nodes = ~np.isnan(held)
    field[free_nodes & ~axis] = held[free_nodes & ~axis]/nodes[free_nodes & ~axis, 0]
    joule = electric = 0.0
    w_cond = 0.0
    if limit == "direct_current":
        cond = np.flatnonzero(kind == 0)
        labels = _components(cond, triangles, len(nodes))
        for label in np.unique(labels):
            members = triangles[cond[labels == label]]
            if not np.any(free_nodes[members]):
                raise ValueError(f"a conductor component of region(s) "
                                 f"{sorted({names[regions[e]] for e in cond[labels == label]})} touches neither "
                                 f"the axis nor a current-free region: all its boundary is terminal faces, so its "
                                 f"current is not determined")
        K = _conductor_system(nodes, triangles[cond], sigma[cond])
        in_conductor = np.zeros(len(nodes), dtype=bool)
        in_conductor[triangles[cond].ravel()] = True
        fixed = in_conductor & free_nodes
        unknown = in_conductor & ~free_nodes
        h = np.zeros(len(nodes))
        h[fixed & ~axis] = held[fixed & ~axis]/nodes[fixed & ~axis, 0]
        fi, di = np.flatnonzero(unknown), np.flatnonzero(fixed)
        if len(fi):
            h[fi] = spsolve(K[fi][:, fi].tocsc(), -(K[fi][:, di] @ h[di]))
        joule = float(h @ (K @ h))
        electric = float(h[di] @ (K[di] @ h))
        w_cond = _conductor_energy(nodes, triangles[cond], h, mu[cond])
        field[in_conductor] = h[in_conductor]
    energy = w_free + w_cond
    return AxisymmetricInductanceResult(
        mesh=mesh, magnetic_field=_frozen(field), relative_permeability=_frozen(mu_r), magnetic_energy=energy,
        inductance=2*energy/current**2, current=current, resistance=joule/current**2, joule_power=joule,
        electric_power=electric, limit=limit)
