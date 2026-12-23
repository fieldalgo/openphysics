# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Radiated fields of a 3D time-harmonic Whitney field: far-field pattern, radiated power, directivity and
the free-space field at a finite distance, from equivalent currents on a closed surface, SI units.

The field is the complex amplitude E (V/m) of exp(-i omega t), galerkin's public convention, with mu_r = 1,
given as its line integrals on the edges of ``galerkin.core.spaces.EdgeSpace3D(mesh)`` (low to high node id),
as ``galerkin.maxwell3d`` returns it. The caller marks the tetrahedra ``enclosed`` by the equivalence
surface S: S is the set of faces between enclosed and other tetrahedra, and every source and scatterer must
be enclosed. Outside S the medium is vacuum; the tetrahedra of the outer layer (those not enclosed that
contain an edge of S) are checked to be vacuum. No node of S may lie on the exterior boundary; enclosed
tetrahedra may (a scatterer's conductor faces inside S).

With n the outward normal of S, the equivalent currents are J = n x H and M = -n x E, H = curl E /
(i omega mu0). Outside S they radiate the free-space field

    E_p(r) = int_S (n x H) . [i omega mu0 GG(r, r') p] + (n x E) . [p x grad_r G(r - r')] dS',

G = exp(ik R) / (4 pi R), GG = (I + grad grad / k^2) G, and the far field F = lim r exp(-ik r) E,

    F . p = (ik / 4 pi) int_S [eta0 (n x H) . p - (n x E) . (rhat x p)] exp(-ik rhat . r') dS'.

Both are sums of surface functionals int_S (n x H) . w dS and int_S (n x E) . v dS with smooth w, v. They are
evaluated as volume integrals over the outer layer L with the discrete extension F_w = sum_{e in S} c_e W_e,
c_e = int_e w . dl (closed form for the plane-wave kernels, 8-point Gauss-Legendre for the Green kernels):

    int_S (n x curl E) . F dS = int_L (curl E . curl F - k0^2 E . F) dV,
    int_S (n x E) . F dS      = -int_L (curl E . F - E . curl F) dV.

The first uses the discrete equations of the edges of S (consistent flux): no one-sided curl trace is taken.
Element integrals are exact. The radiated power integrates |F|^2 / (2 eta0) with Gauss-Legendre in cos theta
and the uniform rule in phi. Validated for Whitney (element_order = 1) fields.
"""
from dataclasses import dataclass
from collections.abc import Mapping
from types import MappingProxyType

import numpy as np
from scipy.sparse.linalg import splu

from ._cavity_common import C0 as _C0
from ._cavity_common import wall_mass as _wall_mass
from ._pivot_check import pivots_accepted as _pivots_accepted
from ._public import ResultSurface, refuse_text
from .core.checks import refuse_live
from .core.spaces import EdgeSpace3D as _EdgeSpace3D
from .core.spaces import TET_LOCAL_EDGES as _LOCAL_EDGES
from .core.spaces import edge_ids as _edge_ids
from .core.tets import tet_gradients as _tet_gradients
from .edge3d import (assemble_curlcurl_3d as _assemble_curlcurl_3d, assemble_edge_mass_3d as _assemble_edge_mass_3d,
                     eval_edge_field_3d as _eval_edge_field_3d)
from .mesh3d import Mesh3D
from . import _maxwell3d_pml as _pml

__all__ = ["EdgeCurrentField3DResult", "FarFieldPattern3DResult", "RadiatedElectricField3DResult",
           "solve_edge_current_3d", "far_field_pattern_3d", "radiated_electric_field_3d"]

_MU0 = 1.25663706212e-6                         # vacuum permeability (CODATA 2018), H/m
_ETA0 = _MU0 * _C0
_I = np.array([e[0] for e in _LOCAL_EDGES])
_J = np.array([e[1] for e in _LOCAL_EDGES])
_EDGE_RULE = np.polynomial.legendre.leggauss(8)
_BATCH = 64                                     # test functions per block


# ----------------------------------------------------------------------------- input checks (as maxwell3d's)

_FACE_EDGES = ((0, 1), (0, 2), (1, 2))


def _frequency(value):
    refuse_text("frequency", value)
    refuse_live(value, "frequency")
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError("frequency must be a real number")
    f = float(value)
    if not (np.isfinite(f) and f > 0.0):
        raise ValueError("frequency must be a finite number > 0")
    return f


def _permittivity_value(value, name):
    refuse_text(name, value)
    refuse_live(value, name)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, complex, np.number)):
        raise TypeError(f"{name} must be a real or complex number")
    z = complex(value)
    if not (np.isfinite(z.real) and np.isfinite(z.imag)):
        raise ValueError(f"{name} must be finite")
    if z.imag < 0.0:
        raise ValueError(f"{name} must be passive under exp(-i omega t): Im >= 0")
    if z == 0:
        raise ValueError(f"{name} must be nonzero")
    return z


def _permittivity(mesh, value):
    refuse_text("relative_permittivity", value)
    if isinstance(value, Mapping):
        if mesh.regions is None or mesh.region_names is None:
            raise ValueError("relative_permittivity per region needs mesh.regions and mesh.region_names")
        names = list(mesh.region_names)
        unknown = [k for k in value if k not in names]
        missing = [n for n in names if n not in value]
        if unknown or missing:
            raise ValueError(f"relative_permittivity regions must match mesh.region_names exactly; "
                             f"missing {missing}, unknown {unknown}")
        table = np.array([_permittivity_value(value[n], f"relative_permittivity[{n!r}]") for n in names])
        return table[np.asarray(mesh.regions, dtype=int)]
    return np.full(mesh.num_tets, _permittivity_value(value, "relative_permittivity"))


def _tags(mesh, value, name):
    if value is None:
        return ()
    if not isinstance(value, (list, tuple)) or not all(isinstance(t, str) for t in value):
        raise TypeError(f"{name} must be a list or tuple of exterior face tags")
    if len(set(value)) != len(value):
        raise ValueError(f"{name} lists a face tag twice")
    faces = mesh.tagged_faces or {}
    for tag in value:
        if tag not in faces or not len(faces[tag]):
            raise ValueError(f"{name}: unknown or empty exterior face tag {tag!r}")
    return tuple(value)


def _local_faces(mesh):
    return np.stack([mesh.tets[:, [1, 2, 3]], mesh.tets[:, [0, 2, 3]], mesh.tets[:, [0, 1, 3]],
                     mesh.tets[:, [0, 1, 2]]], axis=1)                       # (T, 4, 3)


def _touching_tets(mesh, faces):
    n = mesh.num_nodes
    hit = np.isin(_face_keys(_local_faces(mesh).reshape(-1, 3), n), _face_keys(faces, n)).reshape(-1, 4)
    return np.flatnonzero(hit.any(axis=1))


def _factor(system, free, points=None):
    """LU of the free block, refused as singular (a resonance) by the pivot test of maxwell3d.

    points (with a perfectly matched layer), the position of every unknown of ``system``: SuperLU's symmetric mode, diagonal pivots preferred, as maxwell3d
    order 2; partial pivoting loses the ordering on the layer's complex entries (1.2 m box, 0.1 m cells: 1.9e7
    factor entries and 19 s against 5.0e6 and 2 s, both with residual ~2e-14). Partial pivoting is the fallback on a
    zero pivot or a failed check (``_maxwell3d_pml.symmetric_factor``).
    """
    matrix = system.tocsr()[free][:, free].tocsc()
    try:
        if points is not None:
            lu = _pml.symmetric_factor(matrix, points[free])
        else:
            lu = splu(matrix, permc_spec="MMD_AT_PLUS_A")
    except RuntimeError as exc:
        raise ValueError("singular Maxwell system: the frequency is a resonance of the structure") from exc
    if not _pivots_accepted(matrix, lu):
        raise ValueError("singular Maxwell system: the frequency is a resonance of the structure")
    return lu


@dataclass(frozen=True, eq=False)
class FarFieldPattern3DResult(ResultSurface):
    """Far field of the equivalent currents (exp(-i omega t), phase reference at the coordinate origin).

    directions: (N, 3) unit vectors; far_field: (N, 3) V, F = lim r exp(-i k0 r) E (Cartesian, transverse);
    far_field_theta, far_field_phi: (N,) V, its components along the spherical unit vectors theta-hat and
    phi-hat of each direction (theta from +z, phi from +x); radiated_power: W, the integral of |F|^2 / (2 eta0)
    over the sphere; directivity: (N,), 4 pi |F|^2 / (2 eta0 radiated_power).
    """

    directions: np.ndarray
    far_field: np.ndarray
    far_field_theta: np.ndarray
    far_field_phi: np.ndarray
    radiated_power: float
    directivity: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"directions": "1", "far_field": "V", "far_field_theta": "V", "far_field_phi": "V",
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
    n = mesh.num_nodes
    local = _local_faces(mesh)
    inner_keys = np.unique(_face_keys(local[inside].reshape(-1, 3), n))
    outer_keys = np.unique(_face_keys(local[~inside].reshape(-1, 3), n))
    shared = np.intersect1d(inner_keys, outer_keys)
    if not shared.size:
        raise ValueError("S is empty: no face lies between enclosed and other tetrahedra")
    space = _EdgeSpace3D(mesh)
    faces = local[~inside].reshape(-1, 3)
    faces = faces[np.isin(_face_keys(faces, n), shared)]
    if np.isin(faces, mesh.boundary_faces()).any():
        raise ValueError("S (the faces between enclosed and other tetrahedra) touches the exterior boundary: "
                         "S must lie inside the mesh")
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
    """The (num_edges,) complex line integrals of ``field``: an array, or a result with electric_field_line_integral."""
    if hasattr(value, "electric_field_line_integral"):
        value = value.electric_field_line_integral
    refuse_text("field", value)
    refuse_live(value, "field")
    if any(isinstance(v, (bool, np.bool_)) for v in np.asarray(value, dtype=object).flat):
        raise TypeError("field must hold numbers, not booleans")
    try:
        x = np.array(value, dtype=complex)
    except (TypeError, ValueError) as exc:
        raise TypeError("field must be a numeric (num_edges,) array of edge line integrals (V) or a result "
                        "with electric_field_line_integral") from exc
    if x.shape != (surface.space.num_edges,):
        raise ValueError(f"field must have one line integral per edge, shape ({surface.space.num_edges},); "
                         f"got {x.shape}")
    if not np.all(np.isfinite(x)):
        raise ValueError("field must be finite")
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
    flux = (curl_curl - k2 * mass_term).sum(axis=0)                              # int_S (n x curl E) . F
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


def _directions(value):
    refuse_text("directions", value)
    refuse_live(value, "directions")
    if any(isinstance(v, (bool, np.bool_)) for v in np.asarray(value, dtype=object).flat):
        raise TypeError("directions must hold real numbers, not booleans")
    try:
        d = np.array(value, dtype=float)
    except (TypeError, ValueError) as exc:
        raise TypeError("directions must be a real (N, 3) array of unit vectors") from exc
    if d.ndim != 2 or d.shape[1] != 3 or not len(d):
        raise ValueError(f"directions must have shape (N, 3) with N >= 1; got {d.shape}")
    if not np.all(np.isfinite(d)):
        raise ValueError("directions must be finite")
    norms = np.linalg.norm(d, axis=1)
    if np.any(np.abs(norms - 1.0) > 1e-9):
        raise ValueError("directions must be unit vectors (|d| = 1 within 1e-9)")
    return d / norms[:, None]


def _spherical_units(rhat):
    """theta-hat and phi-hat of unit directions (phi = 0 on the z axis)."""
    theta = np.arccos(np.clip(rhat[:, 2], -1.0, 1.0))
    phi = np.arctan2(rhat[:, 1], rhat[:, 0])
    st, ct, sp_, cp = np.sin(theta), np.cos(theta), np.sin(phi), np.cos(phi)
    return (np.stack([ct * cp, ct * sp_, -st], axis=1), np.stack([-sp_, cp, np.zeros_like(phi)], axis=1))


def _far(surface, terms, rhat):
    """F (N, 3) V in the unit directions rhat: (ik / 4 pi) [eta0 A_perp + rhat x B], with A = int (n x H) e,
    B = int (n x E) e, e = exp(-ik rhat . r')."""
    mesh = surface.space.mesh
    k0 = surface.k0
    out = np.zeros((len(rhat), 3), dtype=complex)
    edges = surface.space.edges[surface.edges]
    eye = np.eye(3)
    for start in range(0, len(rhat), _BATCH):
        part = rhat[start:start + _BATCH]
        a = np.zeros((len(part), 3), dtype=complex)
        b = np.zeros((len(part), 3), dtype=complex)
        for axis in range(3):
            c = _plane_wave_coefficients(mesh, edges, k0, part, np.repeat(eye[axis][None], len(part), axis=0))
            flux, trace = _functionals(surface, terms, c)
            a[:, axis] = flux / (1j * k0 * _ETA0)                                # n x H = n x curl E / (i omega mu0)
            b[:, axis] = trace
        a_perp = a - np.sum(a * part, axis=1)[:, None] * part
        out[start:start + _BATCH] = (1j * k0 / (4.0 * np.pi)) * (_ETA0 * a_perp + np.cross(part, b))
    return out


def _polar_points(value):
    refuse_text("polar_points", value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise TypeError("polar_points must be an integer")
    if value < 4:
        raise ValueError("polar_points must be at least 4")
    return int(value)


def far_field_pattern_3d(mesh, field, *, frequency, enclosed, relative_permittivity=1.0, directions,
                         polar_points=32):
    """Far field, radiated power and directivity of a Whitney field's equivalent currents (exp(-i omega t)).

    mesh: the galerkin.Mesh3D of the solve; field: the (num_edges,) edge line integrals (V) of
    ``EdgeSpace3D(mesh)``, or a result with ``electric_field_line_integral`` of that shape; frequency: Hz of
    the solve; enclosed: a boolean (num_tets,) mask or a list of region names, the tetrahedra inside the
    equivalence surface S (all sources and scatterers); relative_permittivity as given to the solve (the
    tetrahedra outside S that touch it must be vacuum); directions: (N, 3) unit vectors; polar_points:
    Gauss-Legendre nodes in cos theta of the power integral (2 polar_points uniform nodes in phi).
    Returns a FarFieldPattern3DResult.
    """
    surface = _surface(mesh, frequency, enclosed, relative_permittivity)
    x = _field(surface, field)
    rhat = _directions(directions)
    count = _polar_points(polar_points)
    terms = _layer_terms(surface, x)
    nodes, weights = np.polynomial.legendre.leggauss(count)
    theta = np.repeat(np.arccos(nodes), 2 * count)
    phi = np.tile(np.arange(2 * count) * (np.pi / count), count)
    grid = np.stack([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)], axis=1)
    far = _far(surface, terms, np.concatenate([rhat, grid]))
    size = len(rhat)
    intensity = np.sum(np.abs(far) ** 2, axis=1) / (2.0 * _ETA0)
    power = float(np.sum(np.repeat(weights, 2 * count) * (np.pi / count) * intensity[size:]))
    directivity = 4.0 * np.pi * intensity[:size] / power if power > 0.0 else np.full(size, np.nan)
    theta_hat, phi_hat = _spherical_units(rhat)
    far = far[:size]
    arrays = [rhat, far, np.sum(far * theta_hat, axis=1), np.sum(far * phi_hat, axis=1), directivity]
    for array in arrays:
        array.flags.writeable = False
    return FarFieldPattern3DResult(directions=arrays[0], far_field=arrays[1], far_field_theta=arrays[2],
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


def radiated_electric_field_3d(mesh, field, *, frequency, enclosed, relative_permittivity=1.0, points):
    """Free-space electric field (V/m) of a Whitney field's equivalent currents at points outside S.

    Arguments as for ``far_field_pattern_3d``; points: (N, 3) m, outside the box of the enclosed tetrahedra
    grown on every side by the longest edge of the outer layer. The field is that of the sources inside S
    radiating into unbounded vacuum (the full Green's function, not the far-field approximation); reflections
    of the mesh's truncation are not part of it. Returns a RadiatedElectricField3DResult.
    """
    surface = _surface(mesh, frequency, enclosed, relative_permittivity)
    x = _field(surface, field)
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


@dataclass(frozen=True, eq=False)
class EdgeCurrentField3DResult(ResultSurface):
    """The field of impressed edge currents (exp(-i omega t)).

    electric_field_line_integral: (E,) or (E, K) V on the edges of ``EdgeSpace3D(mesh)`` (low to high node id),
    one column per current column; electric_field: (T, 3) or (T, 3, K) V/m at the tetrahedron centroids;
    input_power: W, -Re(sum_e x_e conj(I_e)) / 2 per column (a float, or (K,)).
    """

    electric_field_line_integral: np.ndarray
    electric_field: np.ndarray
    input_power: object

    BASIS = "3d"
    UNITS = MappingProxyType({"electric_field_line_integral": "V", "electric_field": "V/m", "input_power": "W"})


def _currents(value, num_edges):
    refuse_text("current", value)
    refuse_live(value, "current")
    if any(isinstance(v, (bool, np.bool_)) for v in np.asarray(value, dtype=object).flat):
        raise TypeError("current must hold numbers, not booleans")
    try:
        current = np.array(value, dtype=complex)
    except (TypeError, ValueError) as exc:
        raise TypeError("current must be a numeric (num_edges,) or (num_edges, K) array (A)") from exc
    if current.ndim not in (1, 2) or current.shape[0] != num_edges or (current.ndim == 2 and not current.shape[1]):
        raise ValueError(f"current must have shape (num_edges,) or (num_edges, K) with num_edges = {num_edges}; "
                         f"got {current.shape}")
    if not np.all(np.isfinite(current)):
        raise ValueError("current must be finite")
    return current


def _edge_current_system(mesh, k0, eps, absorbing, layer=None):
    """The Whitney matrix of ``maxwell3d`` without ports, and the conductor (fixed) edges."""
    space = _EdgeSpace3D(mesh)
    if layer is None:
        system = (_assemble_curlcurl_3d(space, 1.0) - k0 * k0 * _assemble_edge_mass_3d(space, eps.real)).astype(complex)
        if np.any(eps.imag != 0.0):
            system = system - 1j * k0 * k0 * _assemble_edge_mass_3d(space, eps.imag)
    else:
        system = _pml.whitney_system(space, k0, eps, layer)
    for tag in absorbing:
        system = system - 1j * k0 * _wall_mass(space, np.asarray(mesh.tagged_faces[tag], dtype=int))
    pec = mesh.boundary_faces()
    if absorbing:
        open_keys = np.concatenate([_face_keys(mesh.tagged_faces[t], mesh.num_nodes) for t in absorbing])
        pec = pec[~np.isin(_face_keys(pec, mesh.num_nodes), open_keys)]
    fixed = np.zeros(space.num_edges, dtype=bool)
    if len(pec):
        pairs = np.concatenate([pec[:, list(e)] for e in _FACE_EDGES])
        fixed[_edge_ids(space, pairs)] = True
    return space, system, fixed


def solve_edge_current_3d(mesh, *, frequency, relative_permittivity, current, absorbing_faces=None, pml=None):
    """Field of impressed filament currents along mesh edges (exp(-i omega t), Whitney edges).

    A drive for validating and using the radiated-field functions, not a general source model: each current
    is a uniform filament along one mesh edge. mesh: a galerkin.Mesh3D; frequency: Hz, > 0;
    relative_permittivity: a real or complex number with Im >= 0, or {region name: value}; current:
    (num_edges,) or (num_edges, K) A along each edge of ``EdgeSpace3D(mesh)`` from its lower to its higher node
    id, zero on conductor edges; absorbing_faces: face tags with the first-order Silver-Mueller condition of
    ``maxwell3d`` (the tetrahedra touching them must be vacuum); other exterior faces are perfect conductors.
    The operator is that of ``maxwell3d`` without ports; the load is i omega mu0 I_e (int_f W_e . dl = delta_ef).
    pml: an optional ``galerkin.maxwell3d.PMLBox``, the Cartesian perfectly matched layer of ``maxwell3d`` (vacuum
    tetrahedra, perfectly conducting outer faces, absorbing faces in its inner box); the equivalence surface of the
    radiated-field functions and its outer layer must then lie in the inner box. Give the layer at least 6 cells
    through its thickness; an AbsorbingLayerWarning (``galerkin.maxwell3d``) says when it has fewer. Returns an
    EdgeCurrentField3DResult.
    """
    if not isinstance(mesh, Mesh3D):
        raise TypeError("3D Maxwell takes a galerkin.Mesh3D")
    mesh.check()
    f = _frequency(frequency)
    k0 = 2.0 * np.pi * f / _C0
    eps = _permittivity(mesh, relative_permittivity)
    absorbing = _tags(mesh, absorbing_faces, "absorbing_faces")
    for tag in absorbing:
        if np.any(eps[_touching_tets(mesh, mesh.tagged_faces[tag])] != 1.0):
            raise ValueError(f"the tetrahedra touching face tag {tag!r} must be vacuum (relative_permittivity 1)")
    layer = None if pml is None else _pml.Layer(mesh, pml, eps, absorbing)
    if layer is not None:
        _pml.warn_thin_layer(layer, mesh, stacklevel=3)
    space, system, fixed = _edge_current_system(mesh, k0, eps, absorbing, layer)
    current = _currents(current, space.num_edges)
    columns = current.reshape(space.num_edges, -1)
    if np.any(columns[fixed] != 0.0):
        raise ValueError("current is nonzero on conductor edges (edges of perfectly conducting faces)")
    free = np.flatnonzero(~fixed)
    x = np.zeros(columns.shape, dtype=complex)
    if np.any(columns != 0.0):
        lu = _factor(system, free, None if layer is None else mesh.nodes[space.edges].mean(axis=1))
        rhs = 1j * k0 * _ETA0 * columns                                            # i omega mu0 I
        sol = lu.solve(np.ascontiguousarray(rhs[free]))
        if not np.all(np.isfinite(sol)):
            raise ValueError("singular Maxwell system: the frequency is a resonance of the structure")
        x[free] = sol.reshape(len(free), -1)
    power = -0.5 * np.sum(x.real * columns.real + x.imag * columns.imag, axis=0)      # -Re(x . conj(I)) / 2
    fields = np.stack([_eval_edge_field_3d(space, x[:, k]) for k in range(x.shape[1])], axis=-1)
    if current.ndim == 1:
        x, fields, power = x[:, 0], fields[..., 0], float(power[0])
    else:
        power.flags.writeable = False
    for array in (x, fields):
        array.flags.writeable = False
    return EdgeCurrentField3DResult(electric_field_line_integral=x, electric_field=fields, input_power=power)
