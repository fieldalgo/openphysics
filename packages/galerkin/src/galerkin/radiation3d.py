# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Radiated fields of a 3D time-harmonic Whitney field: far-field pattern, radiated power, directivity and
the free-space field at a finite distance, from equivalent currents on a closed surface, SI units.

The field is the complex amplitude E (V/m) of exp(-i omega t), galerkin's public convention, with mu_r = 1,
given as its line integrals on the edges of ``galerkin.core.spaces.EdgeSpace3D(mesh)`` (low to high node id),
as ``galerkin.maxwell3d`` returns it. The caller marks the tetrahedra ``enclosed`` by the equivalence
surface S: S is the set of faces between enclosed and other tetrahedra, and every source and scatterer must
be enclosed. Outside S the medium is vacuum; the tetrahedra of the outer layer (those not enclosed that
contain an edge of S) are checked to be vacuum. S must not touch the exterior boundary.

With n the outward normal of S, the equivalent currents are J = n x H and M = -n x E, H = curl E /
(i omega mu0). Outside S they radiate the free-space field

    E_p(r) = int_S (n x H) . [i omega mu0 GG(r, r') p] + (n x E) . [p x grad_r G(r - r')] dS',

G = exp(ik R) / (4 pi R), GG = (I + grad grad / k^2) G, and the far field F = lim r exp(-ik r) E,

    F . p = (ik / 4 pi) int_S [eta0 (n x H) . p - (n x E) . (rhat x p)] exp(-ik rhat . r') dS'.

Both are sums of surface functionals int_S (n x H) . w dS and int_S (n x E) . v dS with smooth w, v. They are
evaluated as volume integrals over the outer layer L with the discrete extension F_w = sum_{e in S} c_e W_e,
c_e = int_e w . dl (closed form for the plane-wave kernels, 8-point Gauss-Legendre for the Green kernels):

    int_S (n x curl E) . F dS = -int_L (curl E . curl F - k0^2 E . F) dV,
    int_S (n x E) . F dS      = -int_L (curl E . F - E . curl F) dV.

The first uses the discrete equations of the edges of S (consistent flux): no one-sided curl trace is taken.
Element integrals are exact. The radiated power integrates |F|^2 / (2 eta0) with Gauss-Legendre in cos theta
and the uniform rule in phi. Validated for Whitney (element_order = 1) fields.
"""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from ._cavity_common import C0 as _C0
from ._public import ResultSurface, refuse_text
from .core.checks import refuse_live
from .core.spaces import EdgeSpace3D as _EdgeSpace3D
from .core.spaces import TET_LOCAL_EDGES as _LOCAL_EDGES
from .core.tets import tet_gradients as _tet_gradients
from .maxwell3d import _frequency, _permittivity
from .mesh3d import Mesh3D

__all__ = ["FarFieldPattern3DResult", "RadiatedElectricField3DResult", "far_field_pattern_3d",
           "radiated_electric_field_3d"]

_MU0 = 1.25663706212e-6                         # vacuum permeability (CODATA 2018), H/m
_ETA0 = _MU0 * _C0
_I = np.array([e[0] for e in _LOCAL_EDGES])
_J = np.array([e[1] for e in _LOCAL_EDGES])
_EDGE_RULE = np.polynomial.legendre.leggauss(8)
_BATCH = 64                                     # test functions per block


@dataclass(frozen=True, eq=False)
class FarFieldPattern3DResult(ResultSurface):
    """Far field of the equivalent currents (exp(-i omega t), phase reference at the coordinate origin).

    theta, phi: rad, the directions (broadcast to one shape); far_field_theta, far_field_phi: V, the
    components of F = lim r exp(-i k0 r) E; radiated_power: W, the integral of |F|^2 / (2 eta0) over the
    sphere; directivity: 4 pi |F|^2 / (2 eta0 radiated_power) in the directions.
    """

    theta: np.ndarray
    phi: np.ndarray
    far_field_theta: np.ndarray
    far_field_phi: np.ndarray
    radiated_power: float
    directivity: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"theta": "rad", "phi": "rad", "far_field_theta": "V", "far_field_phi": "V",
                              "radiated_power": "W", "directivity": "1"})


@dataclass(frozen=True, eq=False)
class RadiatedElectricField3DResult(ResultSurface):
    """Free-space electric field of the equivalent currents at points outside S (exp(-i omega t)).

    points: (N, 3) m; electric_field: (N, 3) V/m.
    """

    points: np.ndarray
    electric_field: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"points": "m", "electric_field": "V/m"})


def _face_keys(faces, n):
    s = np.sort(np.asarray(faces, dtype=np.int64), axis=1)
    return (s[:, 0] * n + s[:, 1]) * n + s[:, 2]


def _enclosed_mask(mesh, value):
    refuse_text("enclosed", value)
    refuse_live(value, "enclosed")
    if isinstance(value, np.ndarray) and value.dtype == bool:
        if value.shape != (mesh.num_tets,):
            raise ValueError(f"enclosed as a mask must have shape (num_tets,) = ({mesh.num_tets},); got {value.shape}")
        return value.copy()
    if isinstance(value, (list, tuple)) and value and all(isinstance(v, str) for v in value):
        if mesh.regions is None or mesh.region_names is None:
            raise ValueError("enclosed as region names needs mesh.regions and mesh.region_names")
        names = list(mesh.region_names)
        unknown = [v for v in value if v not in names]
        if unknown:
            raise ValueError(f"enclosed names unknown regions {unknown}; mesh.region_names is {names}")
        if len(set(value)) != len(value):
            raise ValueError("enclosed lists a region twice")
        return np.isin(np.asarray(mesh.regions, dtype=int), [names.index(v) for v in value])
    raise TypeError("enclosed must be a boolean (num_tets,) numpy array or a nonempty list or tuple of region names")


@dataclass(frozen=True)
class _Surface:
    space: object
    edges: np.ndarray          # (S,) ids of the edges of S
    layer: np.ndarray          # (L,) ids of the outer-layer tetrahedra
    grads: np.ndarray          # (L, 4, 3)
    volumes: np.ndarray        # (L,)
    box: tuple                 # (low, high) of the enclosed nodes grown by the longest layer edge
    k0: float


def _surface(mesh, frequency, enclosed, relative_permittivity):
    if not isinstance(mesh, Mesh3D):
        raise TypeError("the radiated field takes a galerkin.Mesh3D")
    mesh.check()
    f = _frequency(frequency)
    eps = _permittivity(mesh, relative_permittivity)
    inside = _enclosed_mask(mesh, enclosed)
    if not inside.any():
        raise ValueError("enclosed selects no tetrahedron")
    if inside.all():
        raise ValueError("enclosed selects every tetrahedron: S would be the exterior boundary")
    if np.isin(mesh.tets[inside], mesh.boundary_faces()).any():
        raise ValueError("the enclosed tetrahedra touch the exterior boundary: S must lie inside the mesh")
    n = mesh.num_nodes
    local = np.stack([mesh.tets[:, [1, 2, 3]], mesh.tets[:, [0, 2, 3]], mesh.tets[:, [0, 1, 3]],
                      mesh.tets[:, [0, 1, 2]]], axis=1)                       # (T, 4, 3)
    inner_keys = np.unique(_face_keys(local[inside].reshape(-1, 3), n))
    outer_keys = np.unique(_face_keys(local[~inside].reshape(-1, 3), n))
    shared = np.intersect1d(inner_keys, outer_keys)
    if not shared.size:
        raise ValueError("S is empty: no face lies between enclosed and other tetrahedra")
    space = _EdgeSpace3D(mesh)
    faces = local[~inside].reshape(-1, 3)
    faces = faces[np.isin(_face_keys(faces, n), shared)]
    pairs = np.sort(np.concatenate([faces[:, [0, 1]], faces[:, [0, 2]], faces[:, [1, 2]]]), axis=1)
    key = space.edges[:, 0].astype(np.int64) * n + space.edges[:, 1]
    edges = np.unique(np.searchsorted(key, pairs[:, 0].astype(np.int64) * n + pairs[:, 1]))
    on_s = np.zeros(space.num_edges, dtype=bool)
    on_s[edges] = True
    layer = np.flatnonzero(~inside & on_s[space.tet_edges].any(axis=1))
    if np.any(eps[layer] != 1.0):
        raise ValueError("the tetrahedra outside S that touch it must be vacuum (relative_permittivity 1)")
    grads, volumes = _tet_gradients(mesh)
    lengths = np.linalg.norm(np.diff(mesh.nodes[space.edges[space.tet_edges[layer]]], axis=2)[..., 0, :], axis=-1)
    grow = float(lengths.max())
    points = mesh.nodes[np.unique(mesh.tets[inside])]
    box = (points.min(axis=0) - grow, points.max(axis=0) + grow)
    return _Surface(space, edges, layer, grads[layer], volumes[layer], box, 2.0 * np.pi * f / _C0)


def _field(surface, value):
    refuse_text("electric_field_line_integral", value)
    refuse_live(value, "electric_field_line_integral")
    if any(isinstance(v, (bool, np.bool_)) for v in np.asarray(value, dtype=object).flat):
        raise TypeError("electric_field_line_integral must hold numbers, not booleans")
    try:
        x = np.array(value, dtype=complex)
    except (TypeError, ValueError) as exc:
        raise TypeError("electric_field_line_integral must be a numeric (num_edges,) array") from exc
    if x.shape != (surface.space.num_edges,):
        raise ValueError(f"electric_field_line_integral must have shape (num_edges,) = ({surface.space.num_edges},); "
                         f"got {x.shape}")
    if not np.all(np.isfinite(x)):
        raise ValueError("electric_field_line_integral must be finite")
    return x


def _layer_terms(surface, x):
    """Per-layer-tetrahedron data of E: local coefficients (L, 6), curl E (L, 3) and int E dV (L, 3)."""
    te = surface.space.tet_edges[surface.layer]
    signs = surface.space.signs[surface.layer]
    a = signs * x[te]                                                           # (L, 6)
    g = surface.grads
    curls = 2.0 * np.cross(g[:, _I, :], g[:, _J, :])                            # (L, 6, 3)
    means = 0.25 * surface.volumes[:, None, None] * (g[:, _J, :] - g[:, _I, :])  # (L, 6, 3) int W dV
    gg = np.einsum("tad,tbd->tab", g, g)                                         # (L, 4, 4)
    delta = np.eye(4)
    i, j = _I, _J
    mass = (surface.volumes[:, None, None] / 20.0) * (
        (1 + delta[i][:, i])[None] * gg[:, j][:, :, j] - (1 + delta[i][:, j])[None] * gg[:, j][:, :, i]
        - (1 + delta[j][:, i])[None] * gg[:, i][:, :, j] + (1 + delta[j][:, j])[None] * gg[:, i][:, :, i])
    return te, signs, a, curls, means, mass


def _functionals(surface, terms, coefficients):
    """int_S (n x curl E) . F_c dS and int_S (n x E) . F_c dS for edge coefficients c (S, K) on S."""
    te, signs, a, curls, means, mass = terms
    full = np.zeros((surface.space.num_edges, coefficients.shape[1]), dtype=complex)
    full[surface.edges] = coefficients
    f = signs[:, :, None] * full[te]                                            # (L, 6, K)
    curl_e = np.einsum("te,ted->td", a, curls)                                   # (L, 3)
    mean_e = np.einsum("te,ted->td", a, means)                                   # (L, 3)
    curl_f = np.einsum("tek,ted->tdk", f, curls)                                 # (L, 3, K)
    mean_f = np.einsum("tek,ted->tdk", f, means)                                 # (L, 3, K)
    k2 = surface.k0 ** 2
    volume = surface.volumes[:, None]
    curl_curl = np.einsum("td,tdk->tk", curl_e, curl_f) * volume                 # (L, K)
    mass_term = np.einsum("te,tef,tfk->tk", a, mass, f)
    flux = -(curl_curl - k2 * mass_term).sum(axis=0)                             # int_S (n x curl E) . F
    trace = -(np.einsum("td,tdk->tk", curl_e, mean_f) - np.einsum("td,tdk->tk", mean_e, curl_f)).sum(axis=0)
    return flux, trace


def _plane_wave_coefficients(mesh, edges, k0, directions, vectors):
    """c[e, m] = int_e vectors[m] exp(-i k0 directions[m] . r) . dl, closed form, (S, M)."""
    a = mesh.nodes[edges[:, 0]]
    t = mesh.nodes[edges[:, 1]] - a
    alpha = k0 * (t @ directions.T)                                              # (S, M)
    small = np.abs(alpha) < 1e-6
    safe = np.where(small, 1.0, alpha)
    shape = np.where(small, 1.0 - 0.5j * alpha - alpha ** 2 / 6.0, (1.0 - np.exp(-1j * safe)) / (1j * safe))
    return (t @ vectors.T) * np.exp(-1j * k0 * (a @ directions.T)) * shape


def _angles(theta, phi):
    values = []
    for name, value in (("theta", theta), ("phi", phi)):
        refuse_text(name, value)
        refuse_live(value, name)
        if any(isinstance(v, (bool, np.bool_)) for v in np.asarray(value, dtype=object).flat):
            raise TypeError(f"{name} must hold real numbers, not booleans")
        try:
            array = np.array(value, dtype=float)
        except (TypeError, ValueError) as exc:
            raise TypeError(f"{name} must be a real number or array (rad)") from exc
        if not np.all(np.isfinite(array)):
            raise ValueError(f"{name} must be finite")
        values.append(array)
    try:
        theta, phi = np.broadcast_arrays(*values)
    except ValueError as exc:
        raise ValueError("theta and phi must broadcast to one shape") from exc
    return np.array(theta), np.array(phi)


def _far(surface, terms, theta, phi):
    """(F_theta, F_phi) in V at flat directions theta, phi."""
    mesh = surface.space.mesh
    st, ct, sp_, cp = np.sin(theta), np.cos(theta), np.sin(phi), np.cos(phi)
    rhat = np.stack([st * cp, st * sp_, ct], axis=1)
    that = np.stack([ct * cp, ct * sp_, -st], axis=1)
    phat = np.stack([-sp_, cp, np.zeros_like(phi)], axis=1)
    k0 = surface.k0
    out = np.zeros((len(theta), 2), dtype=complex)
    edges = surface.space.edges[surface.edges]
    for start in range(0, len(theta), _BATCH):
        part = slice(start, start + _BATCH)
        for column, (p, q) in enumerate(((that[part], phat[part]), (phat[part], -that[part]))):
            # J part with w = p e^{-ik rhat.r'}, M part with v = (rhat x p) e^{...} = q e^{...}
            cw = _plane_wave_coefficients(mesh, edges, k0, rhat[part], p)
            cv = _plane_wave_coefficients(mesh, edges, k0, rhat[part], q)
            flux_w, _ = _functionals(surface, terms, cw)
            _, trace_v = _functionals(surface, terms, cv)
            omega_mu = k0 * _ETA0                                                # omega mu0 = k0 eta0
            n_x_h = flux_w / (1j * omega_mu)
            out[part, column] = (1j * k0 / (4.0 * np.pi)) * (_ETA0 * n_x_h - trace_v)
    return out[:, 0], out[:, 1]


def _polar_points(value):
    refuse_text("polar_points", value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise TypeError("polar_points must be an integer")
    if value < 4:
        raise ValueError("polar_points must be at least 4")
    return int(value)


def far_field_pattern_3d(mesh, electric_field_line_integral, *, frequency, enclosed, relative_permittivity=1.0,
                         theta, phi, polar_points=32):
    """Far field, radiated power and directivity of a Whitney field's equivalent currents (exp(-i omega t)).

    mesh: the galerkin.Mesh3D of the solve; electric_field_line_integral: (num_edges,) V on the edges of
    ``EdgeSpace3D(mesh)``; frequency: Hz of the solve; enclosed: a boolean (num_tets,) mask or a list of region
    names, the tetrahedra inside the equivalence surface S (all sources and scatterers); relative_permittivity
    as given to the solve (the tetrahedra outside S that touch it must be vacuum); theta, phi: directions in
    rad (polar angle from +z, azimuth from +x), broadcast together; polar_points: Gauss-Legendre nodes in
    cos theta of the power integral (2 polar_points uniform nodes in phi). Returns a FarFieldPattern3DResult.
    """
    surface = _surface(mesh, frequency, enclosed, relative_permittivity)
    x = _field(surface, electric_field_line_integral)
    theta, phi = _angles(theta, phi)
    count = _polar_points(polar_points)
    terms = _layer_terms(surface, x)
    nodes, weights = np.polynomial.legendre.leggauss(count)
    grid_theta = np.repeat(np.arccos(nodes), 2 * count)
    grid_phi = np.tile(np.arange(2 * count) * (np.pi / count), count)
    ft, fp = _far(surface, terms, np.concatenate([theta.ravel(), grid_theta]),
                  np.concatenate([phi.ravel(), grid_phi]))
    size = theta.size
    intensity = (np.abs(ft) ** 2 + np.abs(fp) ** 2) / (2.0 * _ETA0)
    power = float(np.sum(np.repeat(weights, 2 * count) * (np.pi / count) * intensity[size:]))
    directivity = 4.0 * np.pi * intensity[:size] / power if power > 0.0 else np.full(size, np.nan)
    arrays = [theta, phi, ft[:size].reshape(theta.shape), fp[:size].reshape(theta.shape),
              directivity.reshape(theta.shape)]
    for array in arrays:
        array.flags.writeable = False
    return FarFieldPattern3DResult(theta=arrays[0], phi=arrays[1], far_field_theta=arrays[2],
                                   far_field_phi=arrays[3], radiated_power=power, directivity=arrays[4])


def _points(surface, value):
    refuse_text("points", value)
    refuse_live(value, "points")
    if any(isinstance(v, (bool, np.bool_)) for v in np.asarray(value, dtype=object).flat):
        raise TypeError("points must hold real numbers, not booleans")
    try:
        points = np.array(value, dtype=float)
    except (TypeError, ValueError) as exc:
        raise TypeError("points must be a real (N, 3) array (m)") from exc
    if points.ndim != 2 or points.shape[1] != 3 or not len(points):
        raise ValueError(f"points must have shape (N, 3) with N >= 1; got {points.shape}")
    if not np.all(np.isfinite(points)):
        raise ValueError("points must be finite")
    low, high = surface.box
    inside = np.all((points >= low) & (points <= high), axis=1)
    if inside.any():
        raise ValueError(f"points {np.flatnonzero(inside).tolist()} lie inside the box of the enclosed tetrahedra "
                         f"grown by the longest edge of the outer layer, [{low.tolist()}, {high.tolist()}] m")
    return points


def _green_coefficients(mesh, edges, k0, point):
    """Edge integrals of the kernels at one target point: (S, 3 components) for w and for v."""
    t_nodes, t_weights = _EDGE_RULE
    a = mesh.nodes[edges[:, 0]]
    d = mesh.nodes[edges[:, 1]] - a
    s = 0.5 * (t_nodes + 1.0)
    q = a[:, None, :] + s[None, :, None] * d[:, None, :]                       # (S, 8, 3)
    r_vec = point[None, None, :] - q
    r = np.linalg.norm(r_vec, axis=-1)
    rhat = r_vec / r[..., None]
    g = np.exp(1j * k0 * r) / (4.0 * np.pi * r)
    kr = k0 * r
    alpha = 1.0 + 1j / kr - 1.0 / kr ** 2
    beta = -1.0 - 3j / kr + 3.0 / kr ** 2
    # w_p = i omega mu0 GG p ; c_w[e, p] = int_e w_p . dl = i omega mu0 int GG[p, :] . d  (GG symmetric)
    gg_d = g[..., None] * (alpha[..., None] * d[:, None, :] + beta[..., None] * rhat * np.einsum("sqd,sd->sq", rhat, d)[..., None])
    wq = 0.5 * t_weights
    cw = 1j * k0 * _ETA0 * np.einsum("q,sqp->sp", wq, gg_d)
    # v_p = p x grad_r G, grad_r G = (ik - 1/R) G rhat ; c_v[e, p] = int (p x grad G) . d = p . (grad G x d)
    grad = ((1j * k0 - 1.0 / r) * g)[..., None] * rhat
    cv = np.einsum("q,sqp->sp", wq, np.cross(grad, d[:, None, :]))
    return cw, cv


def radiated_electric_field_3d(mesh, electric_field_line_integral, *, frequency, enclosed, relative_permittivity=1.0,
                               points):
    """Free-space electric field (V/m) of a Whitney field's equivalent currents at points outside S.

    Arguments as for ``far_field_pattern_3d``; points: (N, 3) m, outside the box of the enclosed tetrahedra
    grown on every side by the longest edge of the outer layer. The field is that of the sources inside S
    radiating into unbounded vacuum (the full Green's function, not the far-field approximation); reflections
    of the mesh's truncation are not part of it. Returns a RadiatedElectricField3DResult.
    """
    surface = _surface(mesh, frequency, enclosed, relative_permittivity)
    x = _field(surface, electric_field_line_integral)
    targets = _points(surface, points)
    terms = _layer_terms(surface, x)
    edges = surface.space.edges[surface.edges]
    out = np.zeros((len(targets), 3), dtype=complex)
    for n, point in enumerate(targets):
        cw, cv = _green_coefficients(surface.space.mesh, edges, surface.k0, point)
        flux_w, _ = _functionals(surface, terms, cw)
        _, trace_v = _functionals(surface, terms, cv)
        out[n] = flux_w / (1j * surface.k0 * _ETA0) + trace_v
    targets.flags.writeable = False
    out.flags.writeable = False
    return RadiatedElectricField3DResult(points=targets, electric_field=out)
