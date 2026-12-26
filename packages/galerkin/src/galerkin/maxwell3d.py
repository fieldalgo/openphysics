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

With ``higher_modes=True`` a port holds its modes in place of that face term: each mode m of cutoff wavenumber up to
5.5 pi / a, TE10 included, adds -i gamma_m (int E_t . e_m dS) (int F_t . e_m dS), int |e_m|^2 dS = 1, gamma = beta_m (TE) or
k0^2 / beta_m (TM). What the modes leave out meets n x curl E = 0, so that a lossless guide keeps its power. The matrix
without its ports is factored (real when nothing in the guide is lossy or open), and the modes are a low-rank change.

The volume and face matrices are exact; the face integrals with sin(pi xi / a) (the port load and the
projections) use the 7-point degree-5 triangle rule. Scattering parameters project the tangential field
on each port plane onto e10: P_q = int_q E_t . e10 dS / (a b / 2), incident amplitude 1, and are normalized to
power waves, S_qd = (P_q - delta_qd) sqrt(beta_q a_q b_q / (beta_d a_d b_d)): |S_qd|^2 is the power leaving at port q
over the power incident at port d. Between ports of equal size the factor is 1. Phase reference at each port plane.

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

Frequency sweeps by model reduction, ``sweep_scattering_3d``: the system is affine in the coefficient
functions {1, -k0^2, -i k0, -i beta_p(k0)}. At each sample frequency one factorization gives the field and
its k0-derivative for every drive (multipoint Hermite moment matching); their real and imaginary parts
form a real orthonormal basis V, and the reduced system is the congruence V^T A(k0) V, which keeps it
complex symmetric (S = S^T) and keeps the semidefinite structure of the terms. Samples are added
greedily where the relative residual |b - A V y| / |b| of the reduced solution is largest on the
requested frequencies, until it is at most ``relative_tolerance``. The residual is an estimate, not a
bound: the Helmholtz operator is indefinite.

A port's frequency must lie in its single-mode band pi/a < k0 < min(2 pi/a, pi/b), so k0 never reaches
the low-frequency limit where the gradient null space of curl curl makes the system singular; no gauge
stabilization is used. Tetrahedra touching a port or absorbing face must be vacuum (eps_r = 1).

solver="gmres" (element_order 1 only) replaces the LU by GMRES with an auxiliary-space preconditioner built on
K + k0^2 M_|eps| (galerkin._maxwell3d_iterative).

An optional Cartesian perfectly matched layer, ``pml=PMLBox(...)`` (the class of ``galerkin.acoustics3d``), stretches
the coordinates beyond an inner box (``galerkin._maxwell3d_pml``): the layer is the medium eps = mu = Lambda, the
form int (Lambda^-1 curl E) . curl F - k0^2 (Lambda E) . F dV, integrated with the Grundmann-Moeller degree-5 rule
on the layer's tetrahedra (vacuum, perfectly conducting outer faces) and factored in SuperLU's symmetric mode.
``pml=None`` runs the code above unchanged. The layer is refused with solver="gmres": its preconditioner is built
without the layer and is not validated with it.
"""
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

from ._cavity_common import C0 as _C0
from ._pivot_check import pivots_accepted as _pivots_accepted
from ._public import ResultSurface, refuse_text
from .core.checks import refuse_live
from .core.spaces import EdgeSpace3D as _EdgeSpace3D
from .core.spaces import edge_ids as _edge_ids
from .edge3d import (assemble_curlcurl_3d as _assemble_curlcurl_3d, assemble_edge_mass_3d as _assemble_edge_mass_3d,
                     eval_edge_field_3d as _eval_edge_field_3d)
from ._cavity_common import wall_mass as _wall_mass
from ._nedelec2_3d import Nedelec2Space3D as _Nedelec2Space3D
from . import _maxwell3d_pml as _pml
from ._maxwell3d_pml import AbsorbingLayerWarning, PMLBox
from .mesh3d import Mesh3D
from ._wave_cells import AbsorbingFaceWarning, note_absorbing_faces

__all__ = ["AbsorbingFaceWarning", "AbsorbingLayerWarning", "PMLBox", "TimeHarmonicElectricField3DResult",
           "ScatteringMatrix3DResult", "ModalPorts3DResult", "ScatteringSweep3DResult", "solve_time_harmonic_electric_field_3d", "scattering_matrix_3d",
           "solve_modal_ports_3d", "sweep_scattering_3d", "tangential_face_mass_3d"]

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
    """The (P, P) scattering matrix S[q, d] of the ports in ``port_faces`` order (exp(-i omega t)).

    higher_mode_error: (P, P), an estimate of what port q adds to the error of S by absorbing its higher modes with the TE10
    constant, for unit incidence at port d: sum over the modes of cutoff wavenumber up to 5.5 pi / a of
    |gamma - beta| / (2 beta) times the mode's power norm at port q over that of the wave incident at port d. A port far from every discontinuity has 0 but
    for the mesh; above about 0.03 move the port away. With ``higher_modes=True``, which absorbs those modes by their own
    constants, the sum is over the ones left out, up to 8 pi / a, and of |gamma| / (2 beta): the port does not absorb them.
    """

    scattering_parameter: np.ndarray
    higher_mode_error: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"scattering_parameter": "1", "higher_mode_error": "1"})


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


#: the higher modes that ``higher_mode_error`` counts, or that the ports absorb: cutoff wavenumber up to this many pi / a
_HIGHER_MODE_CUTOFF = 5.5
#: and with ``higher_modes=True`` those that ``higher_mode_error`` still counts, up to this many
_REMAINING_MODE_CUTOFF = 8.0
#: a solve with ``higher_modes=True`` stands when its residual is at most this part of its load
_MODAL_RESIDUAL = 1e-10


def _higher_modes(port, k0, above=0.0, limit=_HIGHER_MODE_CUTOFF):
    """``(TE or TM, m, n, gamma)`` of the port's modes other than TE10 of cutoff wavenumber above ``above`` and up to ``limit``
    in pi / a: n x curl E = -i gamma E_t for the outgoing mode, gamma = beta_mn (TE) or k0^2 / beta_mn (TM), Im beta_mn > 0
    below cutoff."""
    out = []
    for m in range(int(limit) + 1):
        for n in range(int(limit * port.b / port.a) + 1):
            cutoff = np.pi * np.hypot(m / port.a, n / port.b)
            if (m, n) in ((0, 0), (1, 0)) or not above < cutoff * port.a / np.pi <= limit:
                continue
            beta = np.sqrt(k0 ** 2 - cutoff ** 2 + 0j)
            out.append(("TE", m, n, beta))
            if m and n:
                out.append(("TM", m, n, k0 ** 2 / beta))
    return out


def _higher_mode_vectors(space, port, order, modes):
    """l_i = int_port e_m . W_i,t dS of the modes, normalized to int |e_m|^2 dS = 1: (num_dofs, modes)."""
    if order == 1:
        ids, values, points, weight = _surface_whitney(space, port.faces)
        size = space.num_edges
    else:
        values, points, weight = space.face_functions(port.faces)
        ids, size = space.face_dofs(port.faces), space.num_dofs
    a, b = port.a, port.b
    x = np.pi / a * (points[..., port.axis_long] - port.origin_long)
    y = np.pi / b * (points[..., port.axis_short] - space.mesh.nodes[port.faces][..., port.axis_short].min())
    out = np.zeros((size, len(modes)))
    for k, (kind, m, n, _gamma) in enumerate(modes):
        along, across = np.cos(m * x) * np.sin(n * y), np.sin(m * x) * np.cos(n * y)
        p, q = (n / b, -m / a) if kind == "TE" else (m / a, n / b)
        norm = np.sqrt((p * p + q * q) * a * b / 4.0 * (1.0 if m and n else 2.0))
        local = np.einsum("fq,fqe->fe", weight * p * along, values[..., port.axis_long])
        local += np.einsum("fq,fqe->fe", weight * q * across, values[..., port.axis_short])
        out[:, k] = np.bincount(ids.ravel(), local.ravel(), size) / norm
    return out


class _LowRankFactor:
    """The factored matrix A changed by a low-rank term, A + V diag(change) V^T: one solve for each column, no new
    factorization."""

    def __init__(self, lu, vectors, change):
        self.lu, self.vectors = lu, vectors
        self.solved = lu.solve(vectors)
        self.small = np.diag(1.0 / change) + vectors.T @ self.solved

    def solve(self, load):
        x = self.lu.solve(load)
        return x - self.solved @ np.linalg.solve(self.small, self.vectors.T @ x)


class _RealFactor:
    """The factor of a real matrix, for complex loads too."""

    def __init__(self, lu):
        self.lu = lu

    def solve(self, load):
        return self.lu.solve(load.real) + 1j * self.lu.solve(load.imag) if np.iscomplexobj(load) else self.lu.solve(load)


class _ModalPortFactor:
    """Solves the system whose ports absorb TE10 and each higher mode by its own constant and nothing else:
    A = A0 - i sum gamma l l^T, A0 the system without its ports. What the modes do not hold sees no tangential magnetic
    field, so a lossless guide loses no power.

    A0 is the matrix of a closed cavity, singular at its resonances, where the guide itself is regular. Every solve is
    therefore checked by its residual in A after refinement. Where that fails, A0 with ``absorption``, the TE10 constant
    on the whole ports, is factored instead, and A is solved by GMRES with that factor.
    """

    def __init__(self, system, absorption, factor, space, geometry, betas, k0, order, te10, free):
        vectors, gammas, beyond = [], [], []
        for port, beta, mode in zip(geometry, betas, te10):
            higher = _higher_modes(port, k0)
            vectors += [mode[free, None] / np.sqrt(0.5 * port.a * port.b), _higher_mode_vectors(space, port, order, higher)[free]]
            constants = [beta, *(gamma for _kind, _m, _n, gamma in higher)]
            gammas += constants
            beyond += [gamma - beta for gamma in constants]
        self.vectors, self.gammas = np.hstack(vectors), np.array(gammas)
        self.beyond = np.array(beyond)                               # gamma less the TE10 constant of the port
        self.system, self.whole, self.absorption, self.factor = system.tocsr()[free][:, free], system, absorption, factor
        self.inner, self.iterated = None, False
        real = not np.any(system.data.imag)
        try:
            lu = _RealFactor(factor(system.real)) if real else factor(system)
            self.inner = _LowRankFactor(lu, self.vectors, -1j * self.gammas)
        except (ValueError, np.linalg.LinAlgError):
            pass                                                     # a resonance of the closed cavity

    def product(self, x):
        return self.system @ x - 1j * (self.vectors @ (self.gammas * (self.vectors.T @ x)))

    def solve(self, load):
        target = _MODAL_RESIDUAL * np.linalg.norm(load)
        if self.inner is not None and not self.iterated:
            with np.errstate(all="ignore"):
                x = self.inner.solve(load)
                for _ in range(3):
                    rest = load - self.product(x)
                    if np.linalg.norm(rest) <= target:
                        return x
                    x = x + self.inner.solve(rest)
                if np.linalg.norm(load - self.product(x)) <= target:
                    return x
        if not self.iterated:
            self.inner = None                                        # its memory before the next factor
            higher = self.beyond != 0.0
            self.inner = _LowRankFactor(self.factor(self.whole - 1j * self.absorption), self.vectors[:, higher], -1j * self.beyond[higher])
            self.iterated = True
        n = len(load)
        x, _ = sla.gmres(sla.LinearOperator((n, n), self.product, dtype=complex), load, rtol=0.1 * _MODAL_RESIDUAL, atol=0.0,
                         restart=60, maxiter=3, M=sla.LinearOperator((n, n), self.inner.solve, dtype=complex))
        if not np.linalg.norm(load - self.product(x)) <= target:
            raise ValueError("singular Maxwell system: the frequency is a resonance of the structure")
        return x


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
    for tag in ports + absorbing:                                      # first: the band below is that of a vacuum port
        tets = _touching_tets(mesh, mesh.tagged_faces[tag])
        if np.any(eps[tets] != 1.0):
            raise ValueError(f"the tetrahedra touching face tag {tag!r} must be vacuum (relative_permittivity 1)")
    betas = []
    for tag, port in zip(ports, geometry):
        cutoff, next_cutoff = np.pi / port.a, min(2.0 * np.pi / port.a, np.pi / port.b)
        if not (cutoff < k0 < next_cutoff):
            raise ValueError(f"frequency {f!r} Hz is outside the single-mode (TE10 only) band of port {tag!r}: "
                             f"{cutoff * _C0 / (2 * np.pi)!r} Hz < f < {next_cutoff * _C0 / (2 * np.pi)!r} Hz")
        betas.append(np.sqrt(k0 * k0 - cutoff * cutoff))
    ends = {}
    for tag in absorbing:
        try:
            face = _port(mesh, tag)
        except ValueError:                                           # not a rectangle: not the end of a guide
            continue
        ends[tag] = face.a, face.b
    note_absorbing_faces(k0, {tag: (p.a, p.b) for tag, p in zip(ports, geometry)}, ends, _C0, stacklevel=4)
    return k0, eps, ports, absorbing, geometry, betas


def _pec_faces(mesh, ports, absorbing):
    open_keys = np.concatenate([_face_keys(mesh.tagged_faces[t], mesh.num_nodes) for t in ports + absorbing])
    boundary = mesh.boundary_faces()
    return boundary[~np.isin(_face_keys(boundary, mesh.num_nodes), open_keys)]


def _factor(system, free, placed):
    """LU of the free block in SuperLU's symmetric mode, diagonal pivots preferred, in a nested-dissection order made
    from ``placed`` = (points, groups): the position of every unknown of ``system``, and None or one integer each,
    equal for the unknowns at one point; partial pivoting is the fallback on a zero pivot or a failed check
    (``_maxwell3d_pml.symmetric_factor``).

    With plain partial pivoting a fill-reducing ordering is lost to row exchanges (order 2, m = 4 of the guide: 59e6
    factor entries, 40 s, against 8.4e6 and 1 s in symmetric mode, both minimum degree, with the same residual,
    ~1e-13).
    """
    matrix = system.tocsr()[free][:, free].tocsc()
    try:
        points, groups = placed
        lu = _pml.symmetric_factor(matrix, points[free], None if groups is None else groups[free])
    except RuntimeError as exc:
        raise ValueError("singular Maxwell system: the frequency is a resonance of the structure") from exc
    # a pivot at rounding level of the largest marks a singular system: the frequency is a resonance
    if not _pivots_accepted(matrix, lu):
        raise ValueError("singular Maxwell system: the frequency is a resonance of the structure")
    return lu


def _setup_p1(mesh, k0, eps, ports, absorbing, geometry, betas, solver="direct", tolerance=1e-10, layer=None,
              higher_modes=False):
    space = _EdgeSpace3D(mesh)
    if layer is None:
        curlcurl = _assemble_curlcurl_3d(space, 1.0)
        system = (curlcurl - k0 * k0 * _assemble_edge_mass_3d(space, eps.real)).astype(complex)
        if np.any(eps.imag != 0.0):
            system = system - 1j * k0 * k0 * _assemble_edge_mass_3d(space, eps.imag)
    else:
        system = _pml.whitney_system(space, k0, eps, layer)
    for tag in absorbing:
        system = system - 1j * k0 * _wall_mass(space, np.asarray(mesh.tagged_faces[tag], dtype=int))
    modes, absorption = [], 0.0
    for port, beta in zip(geometry, betas):
        wall = beta * _wall_mass(space, port.faces) if higher_modes else 1j * beta * _wall_mass(space, port.faces)
        absorption, system = (absorption + wall, system) if higher_modes else (absorption, system - wall)
        modes.append(_mode_vector(space, port))
    pec = _pec_faces(mesh, ports, absorbing)
    fixed = np.zeros(space.num_edges, dtype=bool)
    if len(pec):
        pairs = np.concatenate([pec[:, list(e)] for e in _FACE_EDGES])
        fixed[_edge_ids(space, pairs)] = True
    free = np.flatnonzero(~fixed)
    if solver == "gmres":
        from ._maxwell3d_iterative import IterativeFactor
        positive = curlcurl + k0 * k0 * _assemble_edge_mass_3d(space, np.abs(eps))
        return space.num_edges, modes, free, IterativeFactor(system, positive, free, space, tolerance)
    placed = mesh.nodes[space.edges].mean(axis=1), None
    if higher_modes:
        return space.num_edges, modes, free, _ModalPortFactor(system, absorption, lambda a: _factor(a, free, placed), space,
                                                              geometry, betas, k0, 1, modes, free)
    return space.num_edges, modes, free, _factor(system, free, placed)


def _mode_vector_p2(space, port):
    """l_i = int_port e10 . F_i,t dS for the second-order functions, (num_dofs,)."""
    vals, xq, aw = space.face_functions(port.faces)
    e10 = np.sin(np.pi * (xq[..., port.axis_long] - port.origin_long) / port.a)          # (F, Q)
    local = np.einsum("fq,fq,fqa->fa", aw, e10, vals[..., port.axis_short])
    out = np.zeros(space.num_dofs)
    np.add.at(out, space.face_dofs(port.faces).ravel(), local.ravel())
    return out


def _setup_p2(mesh, k0, eps, ports, absorbing, geometry, betas, layer=None, higher_modes=False):
    space = _Nedelec2Space3D(mesh)
    if layer is None:
        lossy = np.any(eps.imag != 0.0)
        curlcurl, mass, *loss = space.curlcurl_and_masses(eps.real, *([eps.imag] if lossy else []))
        system = (curlcurl - k0 * k0 * mass).astype(complex)
        if lossy:
            system = system - 1j * k0 * k0 * loss[0]
    else:
        system = _pml.nedelec2_system(space, k0, eps, layer)
    for tag in absorbing:
        system = system - 1j * k0 * space.face_mass(mesh.tagged_faces[tag])
    modes, absorption = [], 0.0
    for port, beta in zip(geometry, betas):
        wall = beta * space.face_mass(port.faces) if higher_modes else 1j * beta * space.face_mass(port.faces)
        absorption, system = (absorption + wall, system) if higher_modes else (absorption, system - wall)
        modes.append(_mode_vector_p2(space, port))
    pec = _pec_faces(mesh, ports, absorbing)
    fixed = np.zeros(space.num_dofs, dtype=bool)
    if len(pec):
        fixed[space.face_dofs(pec).ravel()] = True
    free = np.flatnonzero(~fixed)
    placed = space.dof_points(), np.arange(space.num_dofs) // 2
    if higher_modes:
        return space, modes, free, _ModalPortFactor(system, absorption, lambda a: _factor(a, free, placed), space, geometry,
                                                    betas, k0, 2, modes, free)
    return space, modes, free, _factor(system, free, placed)


def _solver(solver, relative_tolerance, order):
    if not isinstance(solver, str) or solver not in ("direct", "gmres"):
        raise ValueError(f"solver must be 'direct' or 'gmres', not {solver!r}")
    if solver == "gmres" and order != 1:
        raise ValueError("solver='gmres' supports element_order=1 only")
    refuse_text("relative_tolerance", relative_tolerance)
    tolerance = float(relative_tolerance)
    if not 0 < tolerance < 1:
        raise ValueError("relative_tolerance must lie strictly between 0 and 1")
    return tolerance


def _setup(mesh, frequency, relative_permittivity, port_faces, absorbing_faces, element_order, solver="direct",
           relative_tolerance=1e-10, pml=None, higher_modes=False):
    order = _element_order(element_order)
    tolerance = _solver(solver, relative_tolerance, order)
    if pml is not None and solver == "gmres":
        raise ValueError("pml is not offered with solver='gmres' (its preconditioner is built without the layer); "
                         "use solver='direct'")
    if not isinstance(higher_modes, (bool, np.bool_)):
        raise TypeError("higher_modes must be a bool")
    if higher_modes and solver == "gmres":
        raise ValueError("higher_modes is not offered with solver='gmres' (each mode would be one more solve); "
                         "use solver='direct'")
    k0, eps, ports, absorbing, geometry, betas = _validate(mesh, frequency, relative_permittivity, port_faces,
                                                           absorbing_faces)
    layer = None if pml is None else _pml.Layer(mesh, pml, eps, ports + absorbing)
    if order == 1:
        if layer is not None:
            _pml.warn_thin_layer(layer, mesh, stacklevel=4)
        space, modes, free, lu = _setup_p1(mesh, k0, eps, ports, absorbing, geometry, betas, solver, tolerance, layer,
                                           higher_modes)
    else:
        space, modes, free, lu = _setup_p2(mesh, k0, eps, ports, absorbing, geometry, betas, layer, higher_modes)
    return order, space, ports, geometry, betas, modes, free, lu


def _port_powers(geometry, betas):
    """beta a b of the ports: four times omega mu0 times the power that TE10 of unit amplitude carries."""
    return np.array([beta * port.a * port.b for port, beta in zip(geometry, betas)])


def _solve_port(num_dofs, geometry, betas, modes, free, lu, d):
    rhs = -2j * betas[d] * modes[d]
    x = np.zeros(num_dofs, dtype=complex)
    sol = lu.solve(rhs[free].astype(complex))
    if not np.all(np.isfinite(sol)):
        raise ValueError("singular Maxwell system: the frequency is a resonance of the structure")
    x[free] = sol
    s = np.array([modes[q] @ x / (0.5 * port.a * port.b) for q, port in enumerate(geometry)], dtype=complex)
    s[d] -= 1.0
    power = _port_powers(geometry, betas)
    return x, s * np.sqrt(power / power[d])


def solve_time_harmonic_electric_field_3d(mesh, *, frequency, relative_permittivity, port_faces, driven_port,
                                          absorbing_faces=None, element_order=1, solver="direct",
                                          relative_tolerance=1e-10, pml=None, higher_modes=False):
    """Electric field driven by the TE10 mode of unit amplitude incident at ``driven_port`` (exp(-i omega t)).

    frequency (Hz, > 0, inside every port's single-mode band); relative_permittivity: a real or complex
    number with Im >= 0, or {region name: value}; port_faces: the exterior face tags of the rectangular
    ports; driven_port: one of them; absorbing_faces: face tags with the first-order absorbing condition.
    Other exterior faces are perfect conductors. element_order: 1 (Whitney edges) or 2 (second-order
    Nedelec, two dofs per edge and two per face). solver: "direct" (sparse LU, the default) or "gmres"
    (element_order 1 only: GMRES with an auxiliary-space preconditioner; needs the optional PyAMG extra, otherwise
    galerkin's AMGUnavailableError); relative_tolerance ("gmres" only, 0 < value < 1): a solve is accepted when
    ||b - A x|| <= relative_tolerance ||b||, refused otherwise. pml: an optional ``PMLBox`` (the class of
    ``galerkin.acoustics3d``): a Cartesian perfectly matched layer whose tetrahedra must be vacuum and whose outer
    faces are perfect conductors; ports and absorbing faces must lie in its inner box; solver="direct" only.
    higher_modes: False (the default) absorbs every mode at a port with the constant of TE10, so that a port must be far from
    every discontinuity; True absorbs each mode of cutoff wavenumber up to 5.5 pi / a with its own and
    nothing else, so that a lossless guide keeps its power; solver="direct" only.
    Returns a TimeHarmonicElectricField3DResult.
    """
    order, space, ports, geometry, betas, modes, free, lu = _setup(mesh, frequency, relative_permittivity,
                                                                   port_faces, absorbing_faces, element_order,
                                                                   solver, relative_tolerance, pml, higher_modes)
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
                         element_order=1, solver="direct", relative_tolerance=1e-10, pml=None, higher_modes=False):
    """The (P, P) scattering matrix of the ports, one factorization (or, with solver="gmres", one GMRES solve per
    drive) driven from each port in turn.

    Arguments as for ``solve_time_harmonic_electric_field_3d``. Returns a ScatteringMatrix3DResult with
    S[q, d] the TE10 power wave leaving at port q for unit incident power at port d (|S[q, d]|^2 is a ratio of
    powers; between ports of equal size it is the ratio of the amplitudes), and ``higher_mode_error``, which says
    whether a port is too near a discontinuity.
    """
    order, space, ports, geometry, betas, modes, free, lu = _setup(mesh, frequency, relative_permittivity,
                                                                   port_faces, absorbing_faces, element_order,
                                                                   solver, relative_tolerance, pml, higher_modes)
    size = space if order == 1 else space.num_dofs
    solved = [_solve_port(size, geometry, betas, modes, free, lu, d) for d in range(len(ports))]
    matrix = np.column_stack([s for _x, s in solved])
    edges, k0 = (_EdgeSpace3D(mesh) if order == 1 else space), 2.0 * np.pi * float(frequency) / _C0
    error, power = np.zeros((len(ports), len(ports))), _port_powers(geometry, betas)
    for q, (port, beta) in enumerate(zip(geometry, betas)):
        higher = (_higher_modes(port, k0, _HIGHER_MODE_CUTOFF, _REMAINING_MODE_CUTOFF) if higher_modes else
                  _higher_modes(port, k0))
        vectors = _higher_mode_vectors(edges, port, order, higher)
        absorbed = 0.0 if higher_modes else beta                      # the constant that these modes meet at the port
        weight = np.array([abs(gamma - absorbed) / (2.0 * beta) for _kind, _m, _n, gamma in higher])
        for d, (x, _s) in enumerate(solved):
            error[q, d] = weight @ np.abs(vectors.T @ x) ** 2 / (0.5 * port.a * port.b) * (power[q] / power[d])
    matrix.flags.writeable = error.flags.writeable = False
    return ScatteringMatrix3DResult(scattering_parameter=matrix, higher_mode_error=error)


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
    midpoints = mesh.nodes[space.edges].mean(axis=1)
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
        lu = _factor(system, free, (midpoints, None))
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


#: What orthogonalization leaves of a snapshot is dropped when, times the matrix of its sample, it is at most this
#: share of ``relative_tolerance`` of the right-hand side: the residual the reduced model keeps without it.
_SWEEP_NEGLIGIBLE = 1e-2
#: ... or when it is at most this share of the snapshot's own norm: rounding
_SWEEP_ROUNDING = 1e-14


@dataclass(frozen=True, eq=False)
class ScatteringSweep3DResult(ResultSurface):
    """Scattering matrices of a reduced-model frequency sweep (exp(-i omega t)).

    frequency: (F,) Hz, the requested frequencies; scattering_parameter: (F, P, P), S[f, q, d] with the
    definition of ``scattering_matrix_3d`` (TE10 ports) or ``solve_modal_ports_3d`` (modal ports);
    relative_residual: (F,), the largest relative residual |b - A x| / |b| of the drives' reduced
    solutions over the unconstrained edges (an estimate of the reduction error, not a bound);
    sample_frequency: (J,) Hz, the frequencies at which full systems were factorized, in the order added;
    basis_size: the number of real basis vectors; greedy_residuals: (J - 2,), the largest relative
    residual over the requested frequencies after each greedy step (the first after the three starting
    samples); converged: whether that residual reached ``relative_tolerance``.
    """

    frequency: np.ndarray
    scattering_parameter: np.ndarray
    relative_residual: np.ndarray
    sample_frequency: np.ndarray
    basis_size: int
    greedy_residuals: np.ndarray
    converged: bool

    BASIS = "3d"
    UNITS = MappingProxyType({"frequency": "Hz", "scattering_parameter": "1", "relative_residual": "1",
                              "sample_frequency": "Hz"})

    def evaluate(self, *, frequency):
        """S of the reduced model, (F, P, P), at frequencies (Hz) inside the swept band; no full solve."""
        values = _frequencies(frequency)
        if values.min() < self.frequency[0] or values.max() > self.frequency[-1]:
            raise ValueError(f"frequencies must lie inside the swept band [{self.frequency[0]!r}, "
                             f"{self.frequency[-1]!r}] Hz")
        model = self.__dict__["_model"]
        out = np.array([_reduced_scattering(model, 2.0 * np.pi * f / _C0)[0] for f in values])
        out.flags.writeable = False
        return out


def _sweep_problem(mesh, frequencies, relative_permittivity, port_faces, modes, absorbing_faces):
    """Affine terms, loads, outputs and coefficient functions of the driven problem over a band."""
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
    k_band = 2.0 * np.pi * frequencies / _C0
    linear = None                    # the matrix multiplying -i k0
    for tag in absorbing:
        term = _wall_mass(space, np.asarray(mesh.tagged_faces[tag], dtype=int))
        linear = term if linear is None else linear + term
    dispersive = []                  # (matrix, cutoff) multiplying -i sqrt(k0^2 - cutoff^2)
    if modes is None:
        geometry = [_port(mesh, tag) for tag in ports]
        for tag in ports:                                                      # first: the band below is that of a vacuum port
            if np.any(eps[_touching_tets(mesh, mesh.tagged_faces[tag])] != 1.0):
                raise ValueError(f"the tetrahedra touching face tag {tag!r} must be vacuum (relative_permittivity 1)")
        for tag, port in zip(ports, geometry):
            cutoff, next_cutoff = np.pi / port.a, min(2.0 * np.pi / port.a, np.pi / port.b)
            if not (cutoff < k_band.min() and k_band.max() < next_cutoff):
                raise ValueError(f"the frequencies must lie inside the single-mode (TE10 only) band of port {tag!r}: "
                                 f"{cutoff * _C0 / (2 * np.pi)!r} Hz < f < {next_cutoff * _C0 / (2 * np.pi)!r} Hz")
            dispersive.append((_wall_mass(space, port.faces), cutoff))
        loads = [_mode_vector(space, port) for port in geometry]
        outputs, scales = loads, np.array([0.5 * port.a * port.b for port in geometry])
        weight = None                # it follows the frequency: _reduced_scattering
        load_beta = [(None, port_cutoff) for _, port_cutoff in dispersive]
    else:
        shape = _modes(modes, ports, mesh, space)
        port_eps = np.array([_port_permittivity(mesh, eps, tag) for tag in ports])
        masses = [_wall_mass(space, np.asarray(mesh.tagged_faces[tag], dtype=int)).tocsr() for tag in ports]
        scales = np.array([float(e @ (b @ e)) for e, b in zip(shape, masses)])
        if not np.all(np.isfinite(scales)) or np.any(scales <= 0.0):
            raise ValueError("every port mode must have a positive tangential norm on its face")
        for root, b in zip(np.sqrt(port_eps), masses):
            linear = root * b if linear is None else linear + root * b
        loads = outputs = [b @ e for b, e in zip(masses, shape)]
        roots = np.sqrt(port_eps)
        weight = np.sqrt(roots[:, None] * scales[:, None] / (roots[None, :] * scales[None, :]))
        load_beta = [(root, None) for root in roots]
    fixed = np.zeros(space.num_edges, dtype=bool)
    pec = _pec_faces(mesh, ports, absorbing)
    if len(pec):
        fixed[_edge_ids(space, np.sort(np.concatenate([pec[:, list(e)] for e in _FACE_EDGES]), axis=1))] = True
    stiffness = _assemble_curlcurl_3d(space, 1.0).tocsr()
    mass = _assemble_edge_mass_3d(space, eps.real).astype(complex)
    if np.any(eps.imag != 0.0):
        mass = mass + 1j * _assemble_edge_mass_3d(space, eps.imag)
    return dict(space=space, midpoints=mesh.nodes[space.edges].mean(axis=1), free=np.flatnonzero(~fixed), stiffness=stiffness, mass=mass.tocsr(),
                linear=None if linear is None else linear.tocsr(),
                dispersive=[(m.tocsr(), c) for m, c in dispersive], loads=np.array(loads), outputs=np.array(outputs),
                scales=scales, weight=weight, load_beta=load_beta)


def _beta(load_beta, k):
    root, cutoff = load_beta
    return k * root if cutoff is None else np.sqrt(k * k - cutoff * cutoff)


def _beta_derivative(load_beta, k):
    root, cutoff = load_beta
    return root if cutoff is None else k / np.sqrt(k * k - cutoff * cutoff)


def _terms(problem, k):
    """[(matrix, coefficient, d coefficient / dk)] of A(k)."""
    out = [(problem["stiffness"], 1.0, 0.0), (problem["mass"], -k * k, -2.0 * k)]
    if problem["linear"] is not None:
        out.append((problem["linear"], -1j * k, -1j))
    for matrix, cutoff in problem["dispersive"]:
        beta = np.sqrt(k * k - cutoff * cutoff)
        out.append((matrix, -1j * beta, -1j * k / beta))
    return out


def _snapshots(problem, k):
    """Fields and k-derivatives of every drive at one sample, from one factorization: [(vector, residual)], where
    residual(v) is the relative residual at that sample of a model whose field misses v. A derivative is given times
    the width of the swept band, the largest step it is used for."""
    free = problem["free"]
    terms = _terms(problem, k)
    system = terms[0][0] * terms[0][1]
    for matrix, coefficient, _ in terms[1:]:
        system = system + coefficient * matrix
    rows = system.tocsr()[free]
    lu = _factor(system.tocsr(), free, (problem["midpoints"], None))
    out = []
    for d, load in enumerate(problem["loads"]):
        beta, slope = _beta(problem["load_beta"][d], k), _beta_derivative(problem["load_beta"][d], k)
        rhs = -2j * beta * load
        x = np.zeros(len(load), dtype=complex)
        x[free] = lu.solve(rhs[free].astype(complex))
        derivative_rhs = -2j * slope * load
        for matrix, _, coefficient_slope in terms:
            if coefficient_slope != 0.0:
                derivative_rhs = derivative_rhs - coefficient_slope * (matrix @ x)
        dx = np.zeros(len(load), dtype=complex)
        dx[free] = lu.solve(derivative_rhs[free])
        if not (np.all(np.isfinite(x)) and np.all(np.isfinite(dx))):
            raise ValueError("singular Maxwell system: the frequency is a resonance of the structure")
        size = np.linalg.norm(rhs[free])

        def residual(v, size=size):
            return np.linalg.norm(rows @ v) / size
        out += [(x, residual), (problem["band"] * dx, residual)]
    return out


def _extend_basis(basis, snapshots, free, negligible):
    """Append the real and imaginary parts of the vectors of ``snapshots``, orthonormalized twice, except what would
    leave a relative residual of at most ``negligible``; return the new columns."""
    added = []
    for vector, residual in snapshots:
        norm0 = np.linalg.norm(vector[free])
        for part in (vector.real, vector.imag):
            v = np.zeros(len(part))
            v[free] = part[free]
            for _ in range(2):
                if basis.shape[1]:
                    v = v - basis @ (basis.T @ v)
                if added:
                    stack = np.column_stack(added)
                    v = v - stack @ (stack.T @ v)
            norm = np.linalg.norm(v)
            if norm > _SWEEP_ROUNDING * norm0 and residual(v) > negligible:
                added.append(v / norm)
    return np.column_stack(added) if added else np.zeros((basis.shape[0], 0))


def _reduced_scattering(model, k):
    """(S (P, P), y (N, P), coefficients, betas) of the reduced model at wavenumber k."""
    coefficients = [1.0, -k * k] + ([-1j * k] if model["linear"] else []) + [
        -1j * np.sqrt(k * k - c * c) for c in model["cutoffs"]]
    system = sum(c * r for c, r in zip(coefficients, model["reduced"]))
    betas = np.array([_beta(lb, k) for lb in model["load_beta"]])
    y = np.linalg.solve(system, (-2j * betas[:, None] * model["loads"]).T)
    count = len(betas)
    amplitude = (model["outputs"] @ y) / model["scales"][:, None] - np.eye(count)
    weight = model["weight"]
    if weight is None:               # TE10 ports: power waves, as _solve_port
        power = betas * model["scales"]
        weight = np.sqrt(power[:, None] / power[None, :])
    return amplitude * weight, y, coefficients, betas


def sweep_scattering_3d(mesh, *, frequency, relative_permittivity, port_faces, modes=None, absorbing_faces=None,
                        relative_tolerance=1e-8, iteration_limit=30):
    """Scattering matrices over many frequencies from a reduced model (exp(-i omega t), Whitney edges).

    frequency: a strictly increasing 1-D sequence of at least three frequencies in Hz; relative_permittivity
    as for ``scattering_matrix_3d`` (a number or {region name: value}, frequency independent); port_faces:
    the port face tags in S order; modes: None for rectangular TE10 ports (the rules of
    ``scattering_matrix_3d``; every frequency inside every port's single-mode band), or the (P, E) TEM
    modes of ``solve_modal_ports_3d``; absorbing_faces: face tags with the first-order absorbing condition.
    relative_tolerance (> 0): the greedy stops when the largest relative residual over the requested
    frequencies is at most this; iteration_limit (>= 3): the most sample frequencies (full factorizations).
    Returns a ScatteringSweep3DResult; ``converged`` is False when the limit stopped the greedy.
    """
    mesh = _checked_mesh(mesh)
    frequencies = _frequencies(frequency)
    if len(frequencies) < 3:
        raise ValueError("a sweep needs at least three frequencies")
    refuse_text("relative_tolerance", relative_tolerance)
    refuse_live(relative_tolerance, "relative_tolerance")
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
    problem = _sweep_problem(mesh, frequencies, relative_permittivity, port_faces, modes, absorbing_faces)
    free, ks = problem["free"], 2.0 * np.pi * frequencies / _C0
    problem["band"] = ks[-1] - ks[0]
    count = len(problem["loads"])
    matrices = [problem["stiffness"], problem["mass"]] + ([problem["linear"]] if problem["linear"] is not None
                                                          else []) + [m for m, _ in problem["dispersive"]]
    loads_free = problem["loads"][:, free]
    load_norm = np.linalg.norm(loads_free, axis=1)
    basis = np.zeros((problem["space"].num_edges, 0))
    images = [np.zeros((len(free), 0), dtype=complex) for _ in matrices]     # rows: free edges
    reduced = [np.zeros((0, 0), dtype=complex) for _ in matrices]
    chosen = [0, len(ks) // 2, len(ks) - 1]
    order = list(chosen)
    history = []
    while True:
        for j in order:
            new = _extend_basis(basis, _snapshots(problem, ks[j]), free, _SWEEP_NEGLIGIBLE * tolerance)
            if not new.shape[1]:
                continue
            for n, matrix in enumerate(matrices):
                image_new = matrix @ new
                cross = basis.T @ image_new
                block = new.T @ image_new
                lower = new.T @ (matrix @ basis) if basis.shape[1] else np.zeros((new.shape[1], 0))
                reduced[n] = np.block([[reduced[n], cross], [lower, block]])
                images[n] = np.hstack([images[n], image_new[free]])
            basis = np.hstack([basis, new])
        order = []
        model = dict(reduced=[r.copy() for r in reduced], loads=problem["loads"] @ basis,
                     outputs=problem["outputs"] @ basis, scales=problem["scales"], weight=problem["weight"],
                     load_beta=problem["load_beta"], linear=problem["linear"] is not None,
                     cutoffs=[c for _, c in problem["dispersive"]])
        s_all = np.zeros((len(ks), count, count), dtype=complex)
        residual = np.zeros(len(ks))
        for f, k in enumerate(ks):
            s_all[f], y, coefficients, betas = _reduced_scattering(model, k)
            image = sum(c * (im @ y) for c, im in zip(coefficients, images))     # (free, P)
            r = image - (-2j * betas[None, :] * loads_free.T)
            residual[f] = float(np.max(np.linalg.norm(r, axis=0) / (2.0 * np.abs(betas) * load_norm)))
        history.append(float(residual.max()))
        worst = int(np.argmax(residual))
        if residual[worst] <= tolerance or len(chosen) >= iteration_limit or worst in chosen:
            break
        chosen.append(worst)
        order = [worst]
    sample = frequencies[np.array(chosen)]
    for array in (frequencies, s_all, residual, sample):
        array.flags.writeable = False
    greedy = np.array(history)
    greedy.flags.writeable = False
    result = ScatteringSweep3DResult(frequency=frequencies, scattering_parameter=s_all, relative_residual=residual,
                                     sample_frequency=sample, basis_size=int(basis.shape[1]), greedy_residuals=greedy,
                                     converged=bool(residual.max() <= tolerance))
    object.__setattr__(result, "_model", model)
    return result
