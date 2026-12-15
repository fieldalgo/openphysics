# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Driven time-harmonic electric field in 3D on Nedelec tetrahedra of order 1 (Whitney) or 2, SI units.

    curl curl E - k0^2 eps_r E = 0,    k0 = omega / c,

for the complex electric field amplitude E (V/m) of the time dependence exp(-i omega t), galerkin's
public convention, with mu_r = 1. Boundary conditions on exterior face tags, with n the outward normal:

- a port: a planar, axis-perpendicular rectangle of sides a > b carrying the TE10 mode
  e10 = sin(pi (xi - xi0) / a) s (xi along the long side, s the unit vector of the short side) with
  propagation constant beta = sqrt(k0^2 - (pi/a)^2). The first-order port condition is
  n x curl E = -i beta E_t + 2 i beta E_inc,t, E_inc = e10 at the driven port (zero at the others);
- an absorbing face: the first-order Silver-Mueller condition n x curl E = -i k0 E_t;
- every other exterior face is a perfect electric conductor, E_t = 0.

Weak form, for all edge functions F vanishing on the conductors (a bilinear, complex-symmetric form):

    int curl E . curl F - k0^2 eps_r E . F dV - i k0 int_absorbing E_t . F_t dS
        - i beta int_ports E_t . F_t dS = -2 i beta int_driven E_inc . F_t dS.

The volume and face matrices are exact; the face integrals with sin(pi xi / a) (the port load and the
projections) use the 7-point degree-5 triangle rule. Scattering parameters project the tangential field
on each port plane onto e10: P_q = int_q E_t . e10 dS / (a b / 2), S_qd = P_q - delta_qd, incident
amplitude 1, phase reference at each port plane.

element_order = 2 uses the first-kind degree-2 Nedelec space of ``galerkin._nedelec2_3d`` (two functions
per edge, two per face); its face integrals with sin use the collapsed 6 x 6 Gauss-Legendre rule. The
results have the same fields for both orders: the edge line integrals are the means of each edge's two
coefficients for order 2.

Modal (TEM) ports, ``solve_modal_ports_3d``: the caller gives each port's tangential mode as edge line
integrals e_p (lowest order only) instead of a rectangle. The port medium is the uniform real eps_r of
the tetrahedra touching the port face and beta_p = k0 sqrt(eps_r); the condition, load and projection
use the exact tangential face mass B_p (``tangential_face_mass_3d``): P_q = e_q^T B_q x / e_q^T B_q e_q,
and S_qd = (P_q - delta_qd) sqrt(beta_q n_q / (beta_d n_d)) with n_p = e_p^T B_p e_p (power waves).
The curl-curl and mass matrices are assembled once for all frequencies.

A port's frequency must lie in its single-mode band pi/a < k0 < min(2 pi/a, pi/b), so k0 never reaches
the low-frequency limit where the gradient null space of curl curl makes the system singular; no gauge
stabilization is used. Tetrahedra touching a port or absorbing face must be vacuum (eps_r = 1).
"""
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from ._cavity_common import C0 as _C0
from ._public import ResultSurface, refuse_text
from .core.checks import refuse_live
from .core.spaces import EdgeSpace3D as _EdgeSpace3D
from .core.spaces import edge_ids as _edge_ids
from .edge3d import (assemble_curlcurl_3d as _assemble_curlcurl_3d, assemble_edge_mass_3d as _assemble_edge_mass_3d,
                     eval_edge_field_3d as _eval_edge_field_3d)
from ._cavity_common import wall_mass as _wall_mass
from ._nedelec2_3d import Nedelec2Space3D as _Nedelec2Space3D
from .mesh3d import Mesh3D

__all__ = ["TimeHarmonicElectricField3DResult", "ScatteringMatrix3DResult", "ModalPorts3DResult",
           "solve_time_harmonic_electric_field_3d", "scattering_matrix_3d", "solve_modal_ports_3d",
           "tangential_face_mass_3d"]

_FACE_EDGES = ((0, 1), (0, 2), (1, 2))
_A1 = (6.0 - np.sqrt(15.0)) / 21.0
_A2 = (6.0 + np.sqrt(15.0)) / 21.0
#: 7-point degree-5 triangle rule: barycentric points (7, 3) and weights (7,) summing to 1
_QUAD_POINTS = np.array([[1 / 3, 1 / 3, 1 / 3],
                         [_A1, _A1, 1 - 2 * _A1], [_A1, 1 - 2 * _A1, _A1], [1 - 2 * _A1, _A1, _A1],
                         [_A2, _A2, 1 - 2 * _A2], [_A2, 1 - 2 * _A2, _A2], [1 - 2 * _A2, _A2, _A2]])
_QUAD_WEIGHTS = np.array([9 / 40] + [(155 - np.sqrt(15.0)) / 1200] * 3 + [(155 + np.sqrt(15.0)) / 1200] * 3)


@dataclass(frozen=True, eq=False)
class TimeHarmonicElectricField3DResult(ResultSurface):
    """The driven field (exp(-i omega t)) and the scattering column of the driven port.

    electric_field_line_integral: (E,) V, the line integral of E along each edge of the mesh's edge space
    (``galerkin.core.spaces.EdgeSpace3D(mesh).edges``, low to high node id); electric_field: (T, 3) V/m at
    the tetrahedron centroids; scattering_parameter: (P,) S_qd for the ports in ``port_faces`` order.
    """

    electric_field_line_integral: np.ndarray
    electric_field: np.ndarray
    scattering_parameter: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"electric_field_line_integral": "V", "electric_field": "V/m",
                              "scattering_parameter": "1"})


@dataclass(frozen=True, eq=False)
class ScatteringMatrix3DResult(ResultSurface):
    """The (P, P) scattering matrix S[q, d] of the ports in ``port_faces`` order (exp(-i omega t))."""

    scattering_parameter: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"scattering_parameter": "1"})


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


@dataclass(frozen=True)
class _Port:
    faces: np.ndarray       # (F, 3) node ids
    axis_long: int
    axis_short: int
    origin_long: float
    a: float
    b: float


def _port(mesh, tag):
    faces = np.asarray(mesh.tagged_faces[tag], dtype=int)
    points = mesh.nodes[faces].reshape(-1, 3)
    low, high = points.min(axis=0), points.max(axis=0)
    span = high - low
    scale = float(span.max())
    flat = np.flatnonzero(span <= 1e-12 * scale)
    if flat.size != 1:
        raise ValueError(f"port {tag!r} must be a planar face perpendicular to a coordinate axis")
    sides = [ax for ax in range(3) if ax != flat[0]]
    p = mesh.nodes[faces]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum()
    box = span[sides[0]] * span[sides[1]]
    if abs(area - box) > 1e-9 * box:
        raise ValueError(f"port {tag!r} must be a rectangle (its area differs from its bounding box)")
    if abs(span[sides[0]] - span[sides[1]]) <= 1e-12 * scale:
        raise ValueError(f"port {tag!r} is square (a = b): the TE10 polarization is ambiguous")
    long_, short = (sides[0], sides[1]) if span[sides[0]] > span[sides[1]] else (sides[1], sides[0])
    return _Port(faces, long_, short, float(low[long_]), float(span[long_]), float(span[short]))


def _surface_whitney(space, faces):
    """Tangential Whitney functions of the three face edges at the quadrature points.

    Returns ids (F, 3) of the face edges, the values (F, 7, 3 edges, 3) with global orientation signs,
    the physical quadrature points (F, 7, 3) and area x weight (F, 7).
    """
    points = space.mesh.nodes[faces]
    first, second = points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]
    surface = np.linalg.pinv(np.stack([first, second], axis=2))     # (F, 2, 3)
    grads = np.stack([-surface[:, 0] - surface[:, 1], surface[:, 0], surface[:, 1]], axis=1)   # (F, 3, 3)
    area = 0.5 * np.linalg.norm(np.cross(first, second), axis=1)
    i = np.array([e[0] for e in _FACE_EDGES])
    j = np.array([e[1] for e in _FACE_EDGES])
    lam = _QUAD_POINTS                                               # (7, 3)
    w = (lam[None, :, i, None] * grads[:, None, j, :] - lam[None, :, j, None] * grads[:, None, i, :])
    low, high = faces[:, i], faces[:, j]
    signs = np.where(low < high, 1.0, -1.0)                          # (F, 3)
    w = w * signs[:, None, :, None]
    ids = _edge_ids(space, np.stack([low.ravel(), high.ravel()], axis=1)).reshape(-1, 3)
    xq = np.einsum("qa,fad->fqd", lam, points)
    return ids, w, xq, area[:, None] * _QUAD_WEIGHTS[None, :]


def _mode_vector(space, port):
    """l_e = int_port e10 . W_e,t dS over the port's faces, (num_edges,)."""
    ids, w, xq, aw = _surface_whitney(space, port.faces)
    e10 = np.sin(np.pi * (xq[..., port.axis_long] - port.origin_long) / port.a)          # (F, 7)
    local = np.einsum("fq,fq,fqe->fe", aw, e10, w[..., port.axis_short])
    out = np.zeros(space.num_edges)
    np.add.at(out, ids.ravel(), local.ravel())
    return out


def _face_keys(faces, n):
    s = np.sort(np.asarray(faces, dtype=np.int64), axis=1)
    return (s[:, 0] * n + s[:, 1]) * n + s[:, 2]


def _touching_tets(mesh, faces):
    n = mesh.num_nodes
    keys = _face_keys(faces, n)
    tet_faces = np.stack([mesh.tets[:, [1, 2, 3]], mesh.tets[:, [0, 2, 3]], mesh.tets[:, [0, 1, 3]],
                          mesh.tets[:, [0, 1, 2]]], axis=1).reshape(-1, 3)
    hit = np.isin(_face_keys(tet_faces, n), keys).reshape(-1, 4).any(axis=1)
    return np.flatnonzero(hit)


def _element_order(value):
    refuse_text("element_order", value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise TypeError("element_order must be an integer, 1 or 2")
    if value not in (1, 2):
        raise ValueError("element_order must be 1 (Whitney edges) or 2 (second-order Nedelec)")
    return int(value)


def _validate(mesh, frequency, relative_permittivity, port_faces, absorbing_faces):
    if not isinstance(mesh, Mesh3D):
        raise TypeError("3D Maxwell takes a galerkin.Mesh3D")
    mesh.check()
    f = _frequency(frequency)
    k0 = 2.0 * np.pi * f / _C0
    eps = _permittivity(mesh, relative_permittivity)
    ports = _tags(mesh, port_faces, "port_faces")
    absorbing = _tags(mesh, absorbing_faces, "absorbing_faces")
    if not ports:
        raise ValueError("at least one port is needed to drive the field (port_faces is empty)")
    clash = set(ports) & set(absorbing)
    if clash:
        raise ValueError(f"face tags {sorted(clash)} are given more than one boundary condition")
    geometry = [_port(mesh, tag) for tag in ports]
    betas = []
    for tag, port in zip(ports, geometry):
        cutoff, next_cutoff = np.pi / port.a, min(2.0 * np.pi / port.a, np.pi / port.b)
        if not (cutoff < k0 < next_cutoff):
            raise ValueError(f"frequency {f!r} Hz is outside the single-mode (TE10 only) band of port {tag!r}: "
                             f"{cutoff * _C0 / (2 * np.pi)!r} Hz < f < {next_cutoff * _C0 / (2 * np.pi)!r} Hz")
        betas.append(np.sqrt(k0 * k0 - cutoff * cutoff))
    for tag in ports + absorbing:
        tets = _touching_tets(mesh, mesh.tagged_faces[tag])
        if np.any(eps[tets] != 1.0):
            raise ValueError(f"the tetrahedra touching face tag {tag!r} must be vacuum (relative_permittivity 1)")
    return k0, eps, ports, absorbing, geometry, betas


def _pec_faces(mesh, ports, absorbing):
    open_keys = np.concatenate([_face_keys(mesh.tagged_faces[t], mesh.num_nodes) for t in ports + absorbing])
    boundary = mesh.boundary_faces()
    return boundary[~np.isin(_face_keys(boundary, mesh.num_nodes), open_keys)]


def _factor(system, free, symmetric=False):
    """LU of the free block. symmetric (order 2): SuperLU's symmetric mode, diagonal pivots preferred.

    The second-order matrix is denser per row; with plain partial pivoting the minimum-degree ordering
    of A + A^T is lost to row exchanges (m = 4 of the guide: 59e6 factor entries, 40 s, against 8.4e6
    and 1 s in symmetric mode with the same residual, ~1e-13).
    """
    matrix = system.tocsr()[free][:, free].tocsc()
    try:
        if symmetric:
            lu = splu(matrix, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01, options={"SymmetricMode": True})
        else:
            lu = splu(matrix, permc_spec="MMD_AT_PLUS_A")     # the pattern is symmetric
    except RuntimeError as exc:
        raise ValueError("singular Maxwell system: the frequency is a resonance of the structure") from exc
    pivots = np.abs(lu.U.diagonal())
    # a pivot at rounding level of the largest marks a singular system: the frequency is a resonance
    if not pivots.size or pivots.min() <= 1e3 * np.finfo(float).eps * pivots.max():
        raise ValueError("singular Maxwell system: the frequency is a resonance of the structure")
    return lu


def _setup_p1(mesh, k0, eps, ports, absorbing, geometry, betas):
    space = _EdgeSpace3D(mesh)
    system = (_assemble_curlcurl_3d(space, 1.0)
              - k0 * k0 * _assemble_edge_mass_3d(space, eps.real)).astype(complex)
    if np.any(eps.imag != 0.0):
        system = system - 1j * k0 * k0 * _assemble_edge_mass_3d(space, eps.imag)
    for tag in absorbing:
        system = system - 1j * k0 * _wall_mass(space, np.asarray(mesh.tagged_faces[tag], dtype=int))
    modes = []
    for port, beta in zip(geometry, betas):
        system = system - 1j * beta * _wall_mass(space, port.faces)
        modes.append(_mode_vector(space, port))
    pec = _pec_faces(mesh, ports, absorbing)
    fixed = np.zeros(space.num_edges, dtype=bool)
    if len(pec):
        pairs = np.concatenate([pec[:, list(e)] for e in _FACE_EDGES])
        fixed[_edge_ids(space, pairs)] = True
    free = np.flatnonzero(~fixed)
    return space.num_edges, modes, free, _factor(system, free)


def _mode_vector_p2(space, port):
    """l_i = int_port e10 . F_i,t dS for the second-order functions, (num_dofs,)."""
    vals, xq, aw = space.face_functions(port.faces)
    e10 = np.sin(np.pi * (xq[..., port.axis_long] - port.origin_long) / port.a)          # (F, Q)
    local = np.einsum("fq,fq,fqa->fa", aw, e10, vals[..., port.axis_short])
    out = np.zeros(space.num_dofs)
    np.add.at(out, space.face_dofs(port.faces).ravel(), local.ravel())
    return out


def _setup_p2(mesh, k0, eps, ports, absorbing, geometry, betas):
    space = _Nedelec2Space3D(mesh)
    system = (space.curlcurl() - k0 * k0 * space.mass(eps.real)).astype(complex)
    if np.any(eps.imag != 0.0):
        system = system - 1j * k0 * k0 * space.mass(eps.imag)
    for tag in absorbing:
        system = system - 1j * k0 * space.face_mass(mesh.tagged_faces[tag])
    modes = []
    for port, beta in zip(geometry, betas):
        system = system - 1j * beta * space.face_mass(port.faces)
        modes.append(_mode_vector_p2(space, port))
    pec = _pec_faces(mesh, ports, absorbing)
    fixed = np.zeros(space.num_dofs, dtype=bool)
    if len(pec):
        fixed[space.face_dofs(pec).ravel()] = True
    free = np.flatnonzero(~fixed)
    return space, modes, free, _factor(system, free, symmetric=True)


def _setup(mesh, frequency, relative_permittivity, port_faces, absorbing_faces, element_order):
    order = _element_order(element_order)
    k0, eps, ports, absorbing, geometry, betas = _validate(mesh, frequency, relative_permittivity, port_faces,
                                                           absorbing_faces)
    build = _setup_p1 if order == 1 else _setup_p2
    space, modes, free, lu = build(mesh, k0, eps, ports, absorbing, geometry, betas)
    return order, space, ports, geometry, betas, modes, free, lu


def _solve_port(num_dofs, geometry, betas, modes, free, lu, d):
    rhs = -2j * betas[d] * modes[d]
    x = np.zeros(num_dofs, dtype=complex)
    sol = lu.solve(rhs[free].astype(complex))
    if not np.all(np.isfinite(sol)):
        raise ValueError("singular Maxwell system: the frequency is a resonance of the structure")
    x[free] = sol
    s = np.array([modes[q] @ x / (0.5 * port.a * port.b) for q, port in enumerate(geometry)], dtype=complex)
    s[d] -= 1.0
    return x, s


def solve_time_harmonic_electric_field_3d(mesh, *, frequency, relative_permittivity, port_faces, driven_port,
                                          absorbing_faces=None, element_order=1):
    """Electric field driven by the TE10 mode of unit amplitude incident at ``driven_port`` (exp(-i omega t)).

    frequency (Hz, > 0, inside every port's single-mode band); relative_permittivity: a real or complex
    number with Im >= 0, or {region name: value}; port_faces: the exterior face tags of the rectangular
    ports; driven_port: one of them; absorbing_faces: face tags with the first-order absorbing condition.
    Other exterior faces are perfect conductors. element_order: 1 (Whitney edges) or 2 (second-order
    Nedelec, two dofs per edge and two per face). Returns a TimeHarmonicElectricField3DResult.
    """
    order, space, ports, geometry, betas, modes, free, lu = _setup(mesh, frequency, relative_permittivity,
                                                                   port_faces, absorbing_faces, element_order)
    if not isinstance(driven_port, str):
        raise TypeError("driven_port must be an exterior face tag (a str)")
    if driven_port not in ports:
        raise ValueError(f"driven_port {driven_port!r} is not one of port_faces {list(ports)}")
    if order == 1:
        x, s = _solve_port(space, geometry, betas, modes, free, lu, ports.index(driven_port))
        field = _eval_edge_field_3d(_EdgeSpace3D(mesh), x)
    else:
        c, s = _solve_port(space.num_dofs, geometry, betas, modes, free, lu, ports.index(driven_port))
        x, field = space.edge_line_integrals(c), space.centroid_field(c)
    for array in (x, field, s):
        array.flags.writeable = False
    return TimeHarmonicElectricField3DResult(electric_field_line_integral=x, electric_field=field,
                                             scattering_parameter=s)


def scattering_matrix_3d(mesh, *, frequency, relative_permittivity, port_faces, absorbing_faces=None,
                         element_order=1):
    """The (P, P) scattering matrix of the ports, one factorization driven from each port in turn.

    Arguments as for ``solve_time_harmonic_electric_field_3d``. Returns a ScatteringMatrix3DResult with
    S[q, d] the TE10 amplitude at port q for unit incidence at port d.
    """
    order, space, ports, geometry, betas, modes, free, lu = _setup(mesh, frequency, relative_permittivity,
                                                                   port_faces, absorbing_faces, element_order)
    size = space if order == 1 else space.num_dofs
    matrix = np.column_stack([_solve_port(size, geometry, betas, modes, free, lu, d)[1] for d in range(len(ports))])
    matrix.flags.writeable = False
    return ScatteringMatrix3DResult(scattering_parameter=matrix)


@dataclass(frozen=True, eq=False)
class ModalPorts3DResult(ResultSurface):
    """Fields and scattering matrices of a modal-port solve over frequencies (exp(-i omega t)).

    frequency: (F,) Hz; scattering_parameter: (F, P, P), S[f, q, d] the mode amplitude at port q for unit
    incidence at port d, power-normalized; electric_field_line_integral: (F, E, P) V, the line integral of
    E along each edge (``galerkin.core.spaces.EdgeSpace3D(mesh).edges``, low to high node id) for the drive
    at port d whose incident tangential field has the given mode's line integrals in volts;
    relative_residual: (F, P), |A x - b| / |b| of each drive over the unconstrained edges.
    """

    frequency: np.ndarray
    scattering_parameter: np.ndarray
    electric_field_line_integral: np.ndarray
    relative_residual: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "scattering_parameter": "1",
                              "electric_field_line_integral": "V", "relative_residual": "1"})


def _checked_mesh(mesh):
    if not isinstance(mesh, Mesh3D):
        raise TypeError("3D Maxwell takes a galerkin.Mesh3D")
    mesh.check()
    return mesh


def tangential_face_mass_3d(mesh, tags):
    """Exact tangential Whitney face mass int W_e,t . W_f,t dS over the exterior faces of ``tags``.

    mesh: a galerkin.Mesh3D with tagged faces; tags: a list or tuple of exterior face tags. Returns a
    (E, E) scipy.sparse CSR matrix on ``galerkin.core.spaces.EdgeSpace3D(mesh).edges`` (dimensionless:
    the Whitney functions carry 1/m and the area m^2).
    """
    mesh = _checked_mesh(mesh)
    names = _tags(mesh, tags, "tags")
    if not names:
        raise ValueError("tags is empty")
    faces = np.concatenate([np.asarray(mesh.tagged_faces[t], dtype=int) for t in names])
    return _wall_mass(_EdgeSpace3D(mesh), faces).tocsr()


def _frequencies(value):
    refuse_text("frequency", value)
    refuse_live(value, "frequency")
    if np.ndim(value) == 0:
        return np.array([_frequency(value)])
    values = list(np.asarray(value, dtype=object).ravel()) if np.ndim(value) == 1 else None
    if values is None or not values:
        raise ValueError("frequency must be a number or a nonempty 1-D sequence")
    out = np.array([_frequency(v) for v in values])
    if np.any(np.diff(out) <= 0.0):
        raise ValueError("frequencies must be strictly increasing")
    return out


def _modes(value, ports, mesh, space):
    refuse_text("modes", value)
    refuse_live(value, "modes")
    if any(isinstance(x, (bool, np.bool_)) for x in np.asarray(value, dtype=object).flat):
        raise TypeError("modes must hold real numbers, not booleans")
    try:
        modes = np.array(value, dtype=float)
    except (TypeError, ValueError) as exc:
        raise TypeError("modes must be a real (P, E) array") from exc
    if modes.shape != (len(ports), space.num_edges):
        raise ValueError(f"modes must have shape (len(port_faces), num_edges) = ({len(ports)}, {space.num_edges}); "
                         f"got {modes.shape}")
    if not np.all(np.isfinite(modes)):
        raise ValueError("modes must be finite")
    for row, tag in zip(modes, ports):
        faces = np.asarray(mesh.tagged_faces[tag], dtype=int)
        pairs = np.concatenate([faces[:, list(e)] for e in _FACE_EDGES])
        support = np.zeros(space.num_edges, dtype=bool)
        support[_edge_ids(space, np.sort(pairs, axis=1))] = True
        if np.any(row[~support] != 0.0):
            raise ValueError(f"the mode of port {tag!r} is nonzero on edges off its face")
    modes.flags.writeable = False
    return modes


def _port_permittivity(mesh, eps, tag):
    values = np.unique(eps[_touching_tets(mesh, mesh.tagged_faces[tag])])
    if len(values) != 1 or values[0].imag != 0.0 or values[0].real <= 0.0:
        raise ValueError(f"the tetrahedra touching modal port {tag!r} must share one real positive "
                         f"relative_permittivity; got {values.tolist()}")
    return float(values[0].real)


def solve_modal_ports_3d(mesh, *, frequency, relative_permittivity, port_faces, modes, absorbing_faces=None):
    """Drive each port in turn with its caller-supplied TEM mode (exp(-i omega t), Whitney edges).

    frequency: Hz, a number > 0 or a strictly increasing 1-D sequence; relative_permittivity: a real or
    complex number with Im >= 0, or {region name: value}; port_faces: the exterior face tags of the ports,
    in scattering-matrix order; modes: (len(port_faces), num_edges) real array, row p the line integrals of
    port p's tangential mode field on the edges of ``EdgeSpace3D(mesh).edges`` (low to high node id), zero
    off the port's faces; absorbing_faces: face tags with the first-order absorbing condition. Other exterior
    faces are perfect conductors. Each port's medium is the uniform real permittivity of the tetrahedra
    touching it, beta = k0 sqrt(eps_r). The curl-curl and mass matrices are assembled once; each frequency
    is one factorization shared by all drives. Returns a ModalPorts3DResult.
    """
    mesh = _checked_mesh(mesh)
    frequencies = _frequencies(frequency)
    eps = _permittivity(mesh, relative_permittivity)
    ports = _tags(mesh, port_faces, "port_faces")
    absorbing = _tags(mesh, absorbing_faces, "absorbing_faces")
    if not ports:
        raise ValueError("at least one port is needed to drive the field (port_faces is empty)")
    clash = set(ports) & set(absorbing)
    if clash:
        raise ValueError(f"face tags {sorted(clash)} are given more than one boundary condition")
    for tag in absorbing:
        if np.any(eps[_touching_tets(mesh, mesh.tagged_faces[tag])] != 1.0):
            raise ValueError(f"the tetrahedra touching face tag {tag!r} must be vacuum (relative_permittivity 1)")
    space = _EdgeSpace3D(mesh)
    shape = _modes(modes, ports, mesh, space)
    port_eps = np.array([_port_permittivity(mesh, eps, tag) for tag in ports])
    loads = [_wall_mass(space, np.asarray(mesh.tagged_faces[tag], dtype=int)).tocsr() for tag in ports]
    norms = np.array([float(e @ (b @ e)) for e, b in zip(shape, loads)])
    if not np.all(np.isfinite(norms)) or np.any(norms <= 0.0):
        raise ValueError("every port mode must have a positive tangential norm on its face")
    drives = [b @ e for b, e in zip(loads, shape)]
    stiffness = _assemble_curlcurl_3d(space, 1.0).astype(complex)
    mass = _assemble_edge_mass_3d(space, eps.real).astype(complex)
    if np.any(eps.imag != 0.0):
        mass = mass + 1j * _assemble_edge_mass_3d(space, eps.imag)
    absorber = None
    for tag in absorbing:
        term = _wall_mass(space, np.asarray(mesh.tagged_faces[tag], dtype=int))
        absorber = term if absorber is None else absorber + term
    fixed = np.zeros(space.num_edges, dtype=bool)
    pec = _pec_faces(mesh, ports, absorbing)
    if len(pec):
        fixed[_edge_ids(space, np.sort(np.concatenate([pec[:, list(e)] for e in _FACE_EDGES]), axis=1))] = True
    free = np.flatnonzero(~fixed)
    count = len(ports)
    s_all = np.zeros((len(frequencies), count, count), dtype=complex)
    fields = np.zeros((len(frequencies), space.num_edges, count), dtype=complex)
    residuals = np.zeros((len(frequencies), count))
    for n, f in enumerate(frequencies):
        k0 = 2.0 * np.pi * f / _C0
        betas = k0 * np.sqrt(port_eps)
        system = stiffness - k0 * k0 * mass
        if absorber is not None:
            system = system - 1j * k0 * absorber
        for beta, b in zip(betas, loads):
            system = system - 1j * beta * b
        system = system.tocsr()
        lu = _factor(system, free)
        for d in range(count):
            rhs = -2j * betas[d] * drives[d]
            x = np.zeros(space.num_edges, dtype=complex)
            sol = lu.solve(rhs[free].astype(complex))
            if not np.all(np.isfinite(sol)):
                raise ValueError("singular Maxwell system: the frequency is a resonance of the structure")
            x[free] = sol
            residuals[n, d] = np.linalg.norm((system @ x - rhs)[free]) / np.linalg.norm(rhs[free])
            fields[n, :, d] = x
            for q in range(count):
                amplitude = shape[q] @ (loads[q] @ x) / norms[q] - (q == d)
                s_all[n, q, d] = amplitude * np.sqrt(betas[q] * norms[q] / (betas[d] * norms[d]))
    for array in (frequencies, s_all, fields, residuals):
        array.flags.writeable = False
    return ModalPorts3DResult(frequency=frequencies, scattering_parameter=s_all,
                              electric_field_line_integral=fields, relative_residual=residuals)
