# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Laminated Reissner-Mindlin (first-order shear deformation) plates with thermal loads.

Import this submodule explicitly; docs/packages/galerkin/laminated_plate.md holds the contract.
Static, linear. The section is a stack of plies from the bottom (z = -h/2) to the top; the reference
surface is the geometric middle. Kinematics: in-plane displacement u_a(z) = u_a - z beta_a, strain
eps0 - z kappa with eps0 = sym grad u, kappa = sym grad beta (Voigt [xx, yy, engineering xy]), shear
gamma = grad w - beta. Resultants N = A eps0 - B kappa - N_T, M = B eps0 - D kappa - M_T,
Q = A_s gamma (A, B, D, A_s exact layer sums; B = 1/2 sum Qbar (z_{k+1}^2 - z_k^2)). A temperature change
dT(z) = temperature_change + temperature_gradient z gives N_T, M_T exactly.

Element: galerkin.mindlin_plate's Duran-Liberman type triangle (beta P2, w P1, shear through the
lowest-order Nedelec reduction) plus the in-plane displacement u in P2: 27 unknowns per triangle. When
B = 0 and nothing loads or holds the in-plane displacement, u is left out (it would be zero) and the
system is the bending one alone.

SI units, keyword-only registry names. layers: a sequence of IsotropicPly / OrthotropicPly. gauge_pressure
acts on the top face (q = -p along +z), force = {vertex: N along +z}; temperature_change (K) and
temperature_gradient (K/m) are scalars or callable(points (Q, 2)) -> (Q,). supports as in
galerkin.mindlin_plate; membrane_supports = {tag: "fixed" | "normal" | "tangential"} holds u, u . n or
u . tau; prescribed = {tag: (deflection, rotation[, displacement])} callables; held = {vertex: component
names} holds those components at zero ("deflection", "rotation_x", "rotation_y", "displacement_x",
"displacement_y"). JAX or PyTorch values raise TypeError.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from .core.checks import contains_live
from ._public import ResultSurface, refuse_text
from ._plate_common import (CORNER, MID_RULE, SEVEN_RULE, SUPPORTS, PlateGeometry, bending_operator,
                            plate_constraints, pressure_load, shear_operator, solve_refined, tag_edges)

__all__ = ["SUPPORTS", "MEMBRANE_SUPPORTS", "HELD_COMPONENTS", "IsotropicPly", "OrthotropicPly",
           "LaminateStiffness", "laminate_stiffness", "LaminatedPlateResult", "solve_laminated_plate"]

#: in-plane support kinds: hold u, its normal component, or its tangential component
MEMBRANE_SUPPORTS = ("fixed", "normal", "tangential")
#: component names of ``held``
HELD_COMPONENTS = ("deflection", "rotation_x", "rotation_y", "displacement_x", "displacement_y")


def _positive(value, name):
    v = float(value)
    if not np.isfinite(v) or v <= 0:
        raise ValueError(f"{name} must be a finite number above zero")
    return v


def _finite(value, name):
    v = float(value)
    if not np.isfinite(v):
        raise ValueError(f"{name} must be finite")
    return v


def _plain(name, value):
    refuse_text(name, value)
    if contains_live(value) or (isinstance(value, (list, tuple)) and any(contains_live(v) for v in value)):
        raise TypeError(f"{name}: laminated plates take NumPy or Python numbers (no JAX or PyTorch values)")


@dataclass(frozen=True, kw_only=True)
class IsotropicPly:
    """An isotropic ply: thickness (m), youngs_modulus (Pa), poisson_ratio, linear_expansion_coefficient (1/K)."""
    thickness: float
    youngs_modulus: float
    poisson_ratio: float
    linear_expansion_coefficient: float | None = None

    def __post_init__(self):
        for name in ("thickness", "youngs_modulus", "poisson_ratio", "linear_expansion_coefficient"):
            _plain(name, getattr(self, name))
        _positive(self.thickness, "thickness")
        _positive(self.youngs_modulus, "youngs_modulus")
        if not -1.0 < float(self.poisson_ratio) < 0.5:
            raise ValueError("poisson_ratio must lie in (-1, 0.5)")
        if self.linear_expansion_coefficient is not None:
            _finite(self.linear_expansion_coefficient, "linear_expansion_coefficient")


@dataclass(frozen=True, kw_only=True)
class OrthotropicPly:
    """An orthotropic ply: thickness (m), youngs_modulus (E1, E2) (Pa), poisson_ratio nu12, shear_modulus
    (G12, G13, G23) (Pa), linear_expansion_coefficient (alpha1, alpha2) (1/K), rotation theta (rad) from x to
    the fibre axis 1."""
    thickness: float
    youngs_modulus: tuple
    poisson_ratio: float
    shear_modulus: tuple
    linear_expansion_coefficient: tuple | None = None
    rotation: float | None = None

    def __post_init__(self):
        for name in ("thickness", "youngs_modulus", "poisson_ratio", "shear_modulus",
                     "linear_expansion_coefficient", "rotation"):
            _plain(name, getattr(self, name))
        _positive(self.thickness, "thickness")
        e = np.asarray(self.youngs_modulus, dtype=float)
        g = np.asarray(self.shear_modulus, dtype=float)
        if e.shape != (2,) or g.shape != (3,):
            raise ValueError("youngs_modulus must be (E1, E2) and shear_modulus (G12, G13, G23)")
        for v in (*e, *g):
            _positive(v, "youngs_modulus / shear_modulus")
        nu = _finite(self.poisson_ratio, "poisson_ratio")
        if nu * nu * e[1] / e[0] >= 1.0:
            raise ValueError("the ply's compliance is not positive definite (poisson_ratio^2 E2/E1 >= 1)")
        if self.linear_expansion_coefficient is not None:
            a = np.asarray(self.linear_expansion_coefficient, dtype=float)
            if a.shape != (2,) or not np.all(np.isfinite(a)):
                raise ValueError("linear_expansion_coefficient must be finite (alpha1, alpha2)")
        if self.rotation is not None:
            _finite(self.rotation, "rotation")


def _constants(ply):
    """(E1, E2, nu12, G12, G13, G23, alpha1, alpha2, theta) of a ply."""
    if isinstance(ply, IsotropicPly):
        e, nu = float(ply.youngs_modulus), float(ply.poisson_ratio)
        g = e / (2.0 * (1.0 + nu))
        a = 0.0 if ply.linear_expansion_coefficient is None else float(ply.linear_expansion_coefficient)
        return e, e, nu, g, g, g, a, a, 0.0
    e1, e2 = (float(v) for v in ply.youngs_modulus)
    g12, g13, g23 = (float(v) for v in ply.shear_modulus)
    a1, a2 = (0.0, 0.0) if ply.linear_expansion_coefficient is None else \
        (float(v) for v in ply.linear_expansion_coefficient)
    theta = 0.0 if ply.rotation is None else float(ply.rotation)
    return e1, e2, float(ply.poisson_ratio), g12, g13, g23, a1, a2, theta


def _ply_matrices(ply):
    """Qbar (3 x 3, engineering shear), Qbar_s (2 x 2, (xz, yz)) and alpha (3,) in plate axes."""
    e1, e2, nu12, g12, g13, g23, a1, a2, theta = _constants(ply)
    den = 1.0 - nu12 * nu12 * e2 / e1
    q11, q22, q12, q66 = e1 / den, e2 / den, nu12 * e2 / den, g12
    c, s = np.cos(theta), np.sin(theta)
    c2, s2 = c * c, s * s
    qb = np.empty((3, 3))
    qb[0, 0] = q11 * c2 * c2 + 2 * (q12 + 2 * q66) * s2 * c2 + q22 * s2 * s2
    qb[1, 1] = q11 * s2 * s2 + 2 * (q12 + 2 * q66) * s2 * c2 + q22 * c2 * c2
    qb[0, 1] = qb[1, 0] = (q11 + q22 - 4 * q66) * s2 * c2 + q12 * (s2 * s2 + c2 * c2)
    qb[0, 2] = qb[2, 0] = (q11 - q12 - 2 * q66) * c2 * c * s + (q12 - q22 + 2 * q66) * c * s2 * s
    qb[1, 2] = qb[2, 1] = (q11 - q12 - 2 * q66) * c * s2 * s + (q12 - q22 + 2 * q66) * c2 * c * s
    qb[2, 2] = (q11 + q22 - 2 * q12 - 2 * q66) * s2 * c2 + q66 * (s2 * s2 + c2 * c2)
    qs = np.array([[g13 * c2 + g23 * s2, (g13 - g23) * c * s], [(g13 - g23) * c * s, g13 * s2 + g23 * c2]])
    alpha = np.array([a1 * c2 + a2 * s2, a1 * s2 + a2 * c2, 2 * (a1 - a2) * c * s])
    return qb, qs, alpha


def _section(layers, shear_correction_factor):
    if isinstance(layers, (str, bytes)) or not isinstance(layers, Sequence) or len(layers) == 0:
        raise ValueError("layers must be a non-empty sequence of IsotropicPly or OrthotropicPly")
    for ply in layers:
        if not isinstance(ply, (IsotropicPly, OrthotropicPly)):
            raise ValueError("layers must hold IsotropicPly or OrthotropicPly")
    k = _positive(shear_correction_factor, "shear_correction_factor")
    t = np.array([float(p.thickness) for p in layers])
    h = float(t.sum())
    z = -0.5 * h + np.concatenate([[0.0], np.cumsum(t)])
    a, b, d, s = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((2, 2))
    n0, m0, ng, mg = np.zeros(3), np.zeros(3), np.zeros(3), np.zeros(3)
    for ply, z0, z1 in zip(layers, z[:-1], z[1:]):
        qb, qs, alpha = _ply_matrices(ply)
        p1, p2, p3 = z1 - z0, 0.5 * (z1 * z1 - z0 * z0), (z1 ** 3 - z0 ** 3) / 3.0
        a += p1 * qb
        b += p2 * qb
        d += p3 * qb
        s += p1 * qs
        qa = qb @ alpha
        n0 += p1 * qa
        m0 += p2 * qa
        ng += p2 * qa
        mg += p3 * qa
    return a, b, d, k * s, h, (n0, m0, ng, mg)


@dataclass(frozen=True)
class LaminateStiffness(ResultSurface):
    """A (N/m), B (N), D (N m) for [xx, yy, engineering xy] and A_s (N/m) for (xz, yz)."""
    UNITS = MappingProxyType({"extensional_stiffness": "N/m", "coupling_stiffness": "N",
                              "bending_stiffness": "N m", "transverse_shear_stiffness": "N/m"})
    BASIS = "3d"

    extensional_stiffness: np.ndarray
    coupling_stiffness: np.ndarray
    bending_stiffness: np.ndarray
    transverse_shear_stiffness: np.ndarray


def laminate_stiffness(layers, *, shear_correction_factor=5.0 / 6.0) -> LaminateStiffness:
    """The section's A, B, D and A_s (plies listed from the bottom; the reference surface is the middle)."""
    _plain("shear_correction_factor", shear_correction_factor)
    a, b, d, s, _, _ = _section(layers, shear_correction_factor)
    return LaminateStiffness(a, b, d, s)


@dataclass(frozen=True)
class LaminatedPlateResult(ResultSurface):
    """Nodal fields and element resultants of a laminated plate.

    deflection (N,) m; rotation and displacement (N + E, 2): vertices, then the midpoints of ``edges``.
    Element values at the centroid (T, ...): curvature [k_xx, k_yy, k_xy] (1/m) and strain
    [e_xx, e_yy, e_xy] of the reference surface (tensor components), membrane_force_per_width
    [N_xx, N_yy, N_xy] (N/m), moment_per_width [M_xx, M_yy, M_xy] (N m/m), shear_force_per_width
    [Q_x, Q_y] (N/m) and transverse_shear_strain (gamma_xz, gamma_yz). applied_force and reaction_force
    (N,) are the vertical nodal forces (N). strain_energy is 1/2 u.K.u (J), the mechanical quadratic
    form; with a temperature load it does not include the thermal terms.
    """
    UNITS = MappingProxyType({"deflection": "m", "rotation": "rad", "displacement": "m", "curvature": "1/m",
                              "strain": "1", "membrane_force_per_width": "N/m", "moment_per_width": "N",
                              "shear_force_per_width": "N/m", "transverse_shear_strain": "1",
                              "applied_force": "N", "reaction_force": "N", "strain_energy": "J"})
    BASIS = "3d"
    PER_DEPTH_KIND = "forces"

    deflection: np.ndarray
    rotation: np.ndarray
    displacement: np.ndarray
    edges: np.ndarray
    curvature: np.ndarray
    strain: np.ndarray
    membrane_force_per_width: np.ndarray
    moment_per_width: np.ndarray
    shear_force_per_width: np.ndarray
    transverse_shear_strain: np.ndarray
    applied_force: np.ndarray
    reaction_force: np.ndarray
    strain_energy: float


def _field_at(geo, value, name, lam):
    """(T, Q) values of a scalar or callable(points) at barycentric points lam."""
    if value is None:
        return np.zeros((len(geo.tri), len(lam)))
    if callable(value):
        pts = np.einsum("qa,tac->tqc", lam, geo.x).reshape(-1, 2)
        v = np.asarray(value(pts), dtype=float)
        if v.shape != (len(pts),) or not np.all(np.isfinite(v)):
            raise ValueError(f"{name} callable must return finite values of shape (Q,)")
        return v.reshape(len(geo.tri), len(lam))
    if isinstance(value, Mapping):
        raise ValueError(f"{name}: a scalar or a callable (region mappings are not taken)")
    return np.full((len(geo.tri), len(lam)), _finite(value, name))


def _directions(mesh, geo, tag, nodes_of_edge):
    """Unit tangent of a boundary node (the recorded circle's, when the tag has one)."""
    curves = {str(k): np.asarray(c, dtype=float) for k, (c, _) in (getattr(mesh, "boundary_curves", None) or {}).items()}
    p2 = geo.p2_points()
    out = []
    for node, (a, b) in nodes_of_edge:
        if tag in curves:
            r = p2[node] - curves[tag]
            out.append((node, np.array([-r[1], r[0]]) / np.hypot(*r)))
        else:
            t = geo.nodes[b] - geo.nodes[a]
            out.append((node, t / np.hypot(*t)))
    return out


def _membrane_constraints(mesh, geo, membrane_supports, prescribed_u, held, ux0, uy0):
    """Fixed in-plane dofs with values and rotated (one direction held) in-plane constraints."""
    n = len(geo.nodes)
    edge_index = {(int(a), int(b)): i for i, (a, b) in enumerate(geo.edges)}

    def mid(a, b):
        key = (min(a, b), max(a, b))
        if key not in edge_index:
            raise ValueError(f"boundary edge {key} is not an edge of the mesh")
        return n + edge_index[key]

    fixed, kind_of, dirs = {}, {}, {}
    for tag, kind in (membrane_supports or {}).items():
        if kind not in MEMBRANE_SUPPORTS:
            raise ValueError(f"membrane_supports[{tag!r}] must be one of {MEMBRANE_SUPPORTS}")
        pairs = []
        for a, b in tag_edges(mesh, tag, "membrane_supports"):
            a, b = int(a), int(b)
            pairs += [(a, (a, b)), (b, (a, b)), (mid(a, b), (a, b))]
        for node, tau in _directions(mesh, geo, tag, pairs):
            if kind == "fixed":
                kind_of[node] = "fixed"
            else:
                kind_of.setdefault(node, "dir")
                d = tau if kind == "tangential" else np.array([-tau[1], tau[0]])
                dirs.setdefault(node, []).append(d)
    for node, values in prescribed_u.items():
        kind_of[node] = ("value", values)
    rotated = {}
    for node, kind in kind_of.items():
        sx, sy = ux0 + node, uy0 + node
        if isinstance(kind, tuple):
            fixed[sx], fixed[sy] = kind[1]
        elif kind == "fixed":
            fixed[sx] = fixed[sy] = 0.0
        else:
            ds = dirs[node]
            ref = ds[0]
            aligned = [d if d @ ref >= 0 else -d for d in ds]
            if any(abs(np.arctan2(ref[0] * d[1] - ref[1] * d[0], ref @ d)) > CORNER for d in aligned):
                fixed[sx] = fixed[sy] = 0.0
            else:
                d = np.sum(aligned, axis=0)
                rotated[node] = d / np.hypot(*d)
    for v, comps in held.items():
        for c in comps:
            if c == "displacement_x":
                fixed[ux0 + v] = 0.0
            elif c == "displacement_y":
                fixed[uy0 + v] = 0.0
    return fixed, rotated


def _check_rigid(geo, plate_fixed, plate_rot, mem_fixed, mem_rot, membrane, ux0, uy0):
    """ValueError when the constraints leave a rigid motion free (3 bending modes, plus 3 in-plane ones)."""
    n = len(geo.nodes)
    adj = sp.coo_matrix((np.ones(geo.tri.size), (np.repeat(np.arange(len(geo.tri)), 3), geo.tri.ravel())),
                        shape=(len(geo.tri), n)).tocsr()
    count, label = connected_components(adj.T @ adj, directed=False)
    p2 = geo.p2_points()
    p2_label = np.concatenate([label, label[geo.edges[:, 0]]])
    ncol = 6 if membrane else 3
    for comp in range(count):
        rows = []
        for dof in plate_fixed:
            if dof < n:
                if label[dof] == comp:
                    x, y = p2[dof]
                    rows.append([1.0, x, y, 0, 0, 0])
            else:
                node = (dof - n) % geo.n_p2
                if p2_label[node] == comp:
                    rows.append([0, 1.0, 0, 0, 0, 0] if dof - n < geo.n_p2 else [0, 0, 1.0, 0, 0, 0])
        for node, tau in plate_rot.items():
            if p2_label[node] == comp:
                rows.append([0, tau[0], tau[1], 0, 0, 0])
        for dof in mem_fixed:
            node = dof - ux0 if dof < uy0 else dof - uy0
            if p2_label[node] == comp:
                x, y = p2[node]
                rows.append([0, 0, 0, 1.0, 0, -y] if dof < uy0 else [0, 0, 0, 0, 1.0, x])
        for node, d in mem_rot.items():
            if p2_label[node] == comp:
                x, y = p2[node]
                rows.append([0, 0, 0, d[0], d[1], -y * d[0] + x * d[1]])
        m = np.asarray(rows, dtype=float).reshape(-1, 6)[:, :ncol]
        if len(m) == 0 or np.linalg.matrix_rank(m) < ncol:
            first = int(np.flatnonzero(label == comp)[0])
            what = "rigid motion of the plate (bending or in-plane)" if membrane else "rigid motion of the plate"
            raise ValueError(f"supports leave a {what} free (the part containing node {first}): hold the deflection "
                             "at three non-collinear points or clamp or simply support edges"
                             + ("; hold the in-plane displacement with membrane_supports or held" if membrane else ""))


def _assemble(geo, a_mat, b_mat, d_mat, s_mat, membrane):
    """Global stiffness, the element shear operator and the element unknowns (w, beta[, u])."""
    n, np2, ntri = len(geo.nodes), geo.n_p2, len(geo.tri)
    ndof = n + 2 * np2 + (2 * np2 if membrane else 0)
    ux0, uy0 = n + 2 * np2, n + 3 * np2
    ldofs = np.concatenate([geo.dofs, ux0 + geo.p2, uy0 + geo.p2], axis=1) if membrane else geo.dofs
    nloc = ldofs.shape[1]
    lam, wq = MID_RULE
    bb = bending_operator(geo.p2_gradients(lam))                         # (T, Q, 3, 12): (beta | u) -> Voigt
    area = geo.area
    kb = np.einsum("q,tqai,ab,tqbj->tij", wq, bb, d_mat, bb) * area[:, None, None]
    nw = geo.whitney(lam)
    mw = np.einsum("q,tqac,cd,tqbd->tab", wq, nw, s_mat, nw) * area[:, None, None]
    bs = shear_operator(geo)
    ke = np.zeros((ntri, nloc, nloc))
    ke[:, :15, :15] = np.einsum("tai,tab,tbj->tij", bs, mw, bs)
    ke[:, 3:15, 3:15] += kb
    if membrane:
        ke[:, 15:, 15:] = np.einsum("q,tqai,ab,tqbj->tij", wq, bb, a_mat, bb) * area[:, None, None]
        kub = -np.einsum("q,tqai,ab,tqbj->tij", wq, bb, b_mat, bb) * area[:, None, None]
        ke[:, 15:, 3:15] = kub
        ke[:, 3:15, 15:] = np.transpose(kub, (0, 2, 1))
    rows = np.repeat(ldofs, nloc, axis=1).ravel()
    cols = np.tile(ldofs, (1, nloc)).ravel()
    return sp.csr_matrix((ke.ravel(), (rows, cols)), shape=(ndof, ndof)), bs, ldofs


def stiffness_matrix(mesh, *, layers, shear_correction_factor=5.0 / 6.0):
    """The unconstrained global stiffness with the in-plane unknowns, and the geometry. Unknowns: w (N), beta_x,
    beta_y, u_x, u_y (N + E each, vertices then edge midpoints). Internal helper for checks; not in ``__all__``."""
    a, b, d, s, _, _ = _section(layers, shear_correction_factor)
    geo = PlateGeometry(mesh)
    return _assemble(geo, a, b, d, s, True)[0], geo


_QUANTITIES = ("shear_correction_factor", "gauge_pressure", "force", "temperature_change", "temperature_gradient",
               "prescribed")


def solve_laminated_plate(mesh, *, layers, shear_correction_factor=5.0 / 6.0, gauge_pressure=None, force=None,
                          temperature_change=None, temperature_gradient=None, supports=None, membrane_supports=None,
                          prescribed=None, held=None) -> LaminatedPlateResult:
    """Solve the static laminated plate on ``mesh`` (galerkin.Mesh, m); see the module docstring."""
    for name, value in zip(_QUANTITIES, (shear_correction_factor, gauge_pressure, force, temperature_change,
                                         temperature_gradient, prescribed)):
        refuse_text(name, value)
        inner = list(value.values()) if isinstance(value, Mapping) else [value]
        if any(contains_live(v) for v in inner):
            raise TypeError(f"{name}: solve_laminated_plate takes NumPy or Python numbers (no JAX or PyTorch values)")
    a_mat, b_mat, d_mat, s_mat, h, (n0, m0, ng, mg) = _section(layers, shear_correction_factor)
    geo = PlateGeometry(mesh)
    n, np2, ntri = len(geo.nodes), geo.n_p2, len(geo.tri)

    held = dict(held or {})
    for v, comps in held.items():
        if not (isinstance(v, (int, np.integer)) and not isinstance(v, bool) and 0 <= v < n):
            raise ValueError(f"held: {v!r} is not a vertex index of the mesh")
        comps = (comps,) if isinstance(comps, str) else tuple(comps)
        for c in comps:
            if c not in HELD_COMPONENTS:
                raise ValueError(f"held[{v}]: unknown component {c!r}; use {HELD_COMPONENTS}")
        held[v] = comps
    pairs, prescribed_u_fns = {}, {}
    for tag, entry in (prescribed or {}).items():
        if not (isinstance(entry, tuple) and len(entry) in (2, 3) and all(callable(f) for f in entry)):
            raise ValueError(f"prescribed[{tag!r}] must be (deflection, rotation[, displacement]) callables")
        pairs[tag] = entry[:2]
        if len(entry) == 3:
            prescribed_u_fns[tag] = entry[2]

    lam7, w7 = SEVEN_RULE
    t0 = _field_at(geo, temperature_change, "temperature_change", lam7)
    g0 = _field_at(geo, temperature_gradient, "temperature_gradient", lam7)
    scale_a = np.max(np.abs(a_mat))
    coupled = np.max(np.abs(b_mat)) > 1e-14 * scale_a * h
    thermal_in_plane = (np.any(t0) and np.max(np.abs(n0)) > 0) or (np.any(g0) and np.max(np.abs(ng)) > 1e-14 * np.max(np.abs(mg)) / h)
    holds_u = bool(membrane_supports) or bool(prescribed_u_fns) or any(
        c.startswith("displacement") for comps in held.values() for c in comps)
    membrane = bool(coupled or thermal_in_plane or holds_u)

    ndof = n + 2 * np2 + (2 * np2 if membrane else 0)
    ux0, uy0 = n + 2 * np2, n + 3 * np2

    stiffness, bs, ldofs = _assemble(geo, a_mat, b_mat, d_mat, s_mat, membrane)
    area = geo.area

    # loads
    load = np.zeros(ndof)
    load[:n] = pressure_load(geo, mesh, gauge_pressure)
    for v, value in (force or {}).items():
        if not (isinstance(v, (int, np.integer)) and not isinstance(v, bool) and 0 <= v < n):
            raise ValueError(f"force: {v!r} is not a vertex index of the mesh")
        value = float(value)
        if not np.isfinite(value):
            raise ValueError("force values must be finite")
        load[int(v)] += value
    if np.any(t0) or np.any(g0):
        bb7 = bending_operator(geo.p2_gradients(lam7))                  # (T, 7, 3, 12)
        nt = t0[..., None] * n0 + g0[..., None] * ng                     # (T, 7, 3)
        mt = t0[..., None] * m0 + g0[..., None] * mg
        fb = -np.einsum("q,tqai,tqa->ti", w7, bb7, mt) * area[:, None]
        np.add.at(load, ldofs[:, 3:15], fb)
        if membrane:
            fu = np.einsum("q,tqai,tqa->ti", w7, bb7, nt) * area[:, None]
            np.add.at(load, ldofs[:, 15:], fu)

    # constraints
    plate_fixed, plate_rot = plate_constraints(mesh, geo, supports, pairs)
    for v, comps in held.items():
        for c in comps:
            if c == "deflection":
                plate_fixed[v] = 0.0
            elif c == "rotation_x":
                plate_fixed[n + v] = 0.0
                plate_rot.pop(v, None)
            elif c == "rotation_y":
                plate_fixed[n + np2 + v] = 0.0
                plate_rot.pop(v, None)
    prescribed_u = {}
    for tag, fn in prescribed_u_fns.items():
        e = tag_edges(mesh, tag, "prescribed")
        edge_index = {(int(a), int(b)): i for i, (a, b) in enumerate(geo.edges)}
        nodes = np.concatenate([np.unique(e), [n + edge_index[(min(int(a), int(b)), max(int(a), int(b)))] for a, b in e]])
        vals = np.asarray(fn(geo.p2_points()[nodes]), dtype=float).reshape(len(nodes), 2)
        if not np.all(np.isfinite(vals)):
            raise ValueError(f"prescribed[{tag!r}] displacement returned non-finite values")
        prescribed_u.update({int(k): tuple(v) for k, v in zip(nodes, vals)})
    if membrane:
        mem_fixed, mem_rot = _membrane_constraints(mesh, geo, membrane_supports, prescribed_u, held, ux0, uy0)
    else:
        mem_fixed, mem_rot = {}, {}
    _check_rigid(geo, plate_fixed, plate_rot, mem_fixed, mem_rot, membrane, ux0, uy0)

    fixed = {**plate_fixed, **mem_fixed}
    tr = sp.lil_matrix((ndof, ndof))
    tr.setdiag(1.0)
    for rot, (sa, sb) in ((plate_rot, (n, n + np2)), (mem_rot, (ux0, uy0))):
        for node, d in rot.items():
            ia, ib = sa + node, sb + node
            normal = np.array([-d[1], d[0]])
            tr[ia, ia], tr[ia, ib] = normal[0], d[0]
            tr[ib, ia], tr[ib, ib] = normal[1], d[1]
            fixed[ib] = 0.0
    tr = tr.tocsr()
    kr = (tr.T @ stiffness @ tr).tocsr()
    fr = tr.T @ load
    held_dofs = np.fromiter(fixed.keys(), dtype=int, count=len(fixed))
    vals = np.fromiter(fixed.values(), dtype=float, count=len(fixed))
    free = np.setdiff1d(np.arange(ndof), held_dofs)
    a_sol = np.zeros(ndof)
    a_sol[held_dofs] = vals
    a_sol[free] = solve_refined(kr[free][:, free].tocsc(), fr[free] - kr[free][:, held_dofs] @ vals)
    u = tr @ a_sol
    if not np.all(np.isfinite(u)):
        raise ValueError("the plate solve produced non-finite values")
    residual = stiffness @ u - load
    reaction = np.zeros(n)
    held_w = held_dofs[held_dofs < n]
    reaction[held_w] = residual[held_w]

    # element results at the centroid
    ue = u[ldofs]
    centroid = np.full((1, 3), 1.0 / 3.0)
    bc = bending_operator(geo.p2_gradients(centroid))[:, 0]                # (T, 3, 12)
    kv = np.einsum("tai,ti->ta", bc, ue[:, 3:15])
    ev = np.einsum("tai,ti->ta", bc, ue[:, 15:]) if membrane else np.zeros((ntri, 3))
    tc = _field_at(geo, temperature_change, "temperature_change", centroid)[:, 0]
    gc = _field_at(geo, temperature_gradient, "temperature_gradient", centroid)[:, 0]
    ntc = np.outer(tc, n0) + np.outer(gc, ng)
    mtc = np.outer(tc, m0) + np.outer(gc, mg)
    nres = ev @ a_mat.T - kv @ b_mat.T - ntc
    mres = ev @ b_mat.T - kv @ d_mat.T - mtc
    m_edge = np.einsum("tai,ti->ta", bs, ue[:, :15])
    gamma = -np.einsum("ta,tac->tc", m_edge, geo.whitney(centroid)[:, 0])
    w = u[:n]
    beta = np.stack([u[n:n + np2], u[n + np2:n + 2 * np2]], axis=1)
    disp = np.stack([u[ux0:ux0 + np2], u[uy0:uy0 + np2]], axis=1) if membrane else np.zeros((np2, 2))
    half = np.array([1.0, 1.0, 0.5])
    energy = 0.5 * float(u @ (stiffness @ u))
    return LaminatedPlateResult(w, beta, disp, geo.edges.copy(), kv * half, ev * half, nres, mres,
                                gamma @ s_mat.T, gamma, load[:n].copy(), reaction, energy)
