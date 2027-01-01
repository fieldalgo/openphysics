# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shared by plate_shell_modes and plate_shell_buckling: scaled models, mass, geometric stiffness, eigenpairs.

Private. Every model is built in scaled units (lengths over the mesh's extent, moduli over the largest
Young's modulus, densities over the largest density), so the answers do not depend on the units of the
input. The static solvers' element stiffness and supports are used as they are.

A model holds the unconstrained stiffness, a sparse basis ``basis`` of the unknowns that satisfy the
supports (and, on shells, the midpoint normal ties), and what the callers need to build the other matrix.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import ArpackError, LinearOperator, eigsh
from .core.solve import splu

from . import _laminate_common, laminated_plate as _lp, mindlin_plate as _mp, shell as _sh
from ._plate_common import (SEVEN_RULE, PlateGeometry, bending_matrix, bending_operator, check_rigid, element_unknowns,
                            plate_constraints, strain_forces, symmetric_factor)
from ._public import refuse_text
from .core.checks import contains_live
from .core.eigen import arpack_rng, arpack_search
from .mesh import ShellMesh

#: pencils up to this size are solved densely
DENSE = 96
#: largest residual ||K x - s G x|| / (||K x|| + ||s G x||) accepted
RESIDUAL = 1e-6
#: 1/factor at most this fraction of the largest |1/factor| counts as zero
ZERO = 1e-10
#: largest set of the largest-magnitude search
SEARCH_LIMIT = 256
#: load factors closer than this (relative) are not told apart by counting between them
GAP = 1e-6
#: restarts allowed beside a shift; far fewer are needed there, and a search that needs more starts over from zero load
RESTARTS = 100
#: how close (relative) counting brings the shift to the lowest load factor where they crowd too much for the first one
CLOSE = 1e-7
#: cycles of the first try from zero load, which is enough for load factors well apart
EASY = 1
#: the largest relative residual of a probe solve with which the signs of the pivots are trusted
PIVOTS = 1e-4
#: the same for the stiffness itself, whose solves carry the eigenvectors; above it the default order with pivoting is used
SOUND = 1e-6


# -- inputs ------------------------------------------------------------------------------------------------

def refuse(function, **quantities):
    """TypeError for text, JAX or PyTorch values among the named quantities."""
    for name, value in quantities.items():
        refuse_text(name, value)
        if isinstance(value, Mapping):
            inner = list(value.values())
        elif isinstance(value, (list, tuple)):
            inner = list(value)
        else:
            inner = [value]
        if any(contains_live(v) for v in inner):
            raise TypeError(f"{name}: {function} takes NumPy or Python numbers (no JAX or PyTorch values)")


def positive(value, name):
    v = float(value)
    if not np.isfinite(v) or v <= 0:
        raise ValueError(f"{name} must be a finite number above zero")
    return v


def poisson(value):
    v = float(value)
    if not -1.0 < v < 0.5:
        raise ValueError("poisson_ratio must lie in (-1, 0.5)")
    return v


def layer_densities(layers, mass_density):
    """One density per ply: a scalar for all, or a sequence of the plies' own."""
    if isinstance(mass_density, Sequence) or (isinstance(mass_density, np.ndarray) and mass_density.ndim):
        if len(mass_density) != len(layers):
            raise ValueError("mass_density must be one number or one per ply")
        return [positive(v, "mass_density") for v in mass_density]
    return [positive(mass_density, "mass_density")] * len(layers)


def largest_modulus(layers):
    return max(max(_laminate_common.constants(p)[:2]) for p in layers)


def _extent(nodes, triangles):
    used = nodes[np.unique(triangles)]
    size = float(np.max(np.ptp(used, axis=0)))
    if not np.isfinite(size) or size <= 0:
        raise ValueError("the mesh has no extent")
    return size


# -- models ------------------------------------------------------------------------------------------------

@dataclass
class Model:
    """K (scaled), the constraint basis and the maps from the unknowns to nodal fields."""
    kind: str                 # "plate" or "shell"
    geo: object
    mesh: object
    length: float             # m per scaled length
    modulus: float            # Pa per scaled modulus
    stiffness: sp.csr_matrix
    basis: sp.csr_matrix
    element_dofs: np.ndarray  # (T, n)
    local: np.ndarray | None  # shells: (T, 33, 36) map to the local unknowns
    membrane: bool            # in-plane displacement among the unknowns
    massless: int             # free unknowns without inertia (drilling where the surface is flat)
    section: tuple = ()       # shells: per-facet A, B, D, A_s (scaled) and the element stiffness
    strain: dict | None = None  # the section matrices of ``strain_forces`` (scaled)
    thickness: float = np.inf   # the smallest one, over ``length``

    def assemble(self, element):
        d = self.element_dofs
        n = d.shape[1]
        size = self.stiffness.shape[0]
        if self.local is not None:
            element = np.einsum("tai,tab,tbj->tij", self.local, element, self.local, optimize=True)
        return sp.csr_matrix((element.ravel(), (np.repeat(d, n, axis=1).ravel(), np.tile(d, (1, n)).ravel())),
                             shape=(size, size))

    def strain_stiffness(self):
        """``apply(x)``: K x of (n, m) unknowns through the strains (galerkin._plate_common.strain_forces)."""
        element = strain_forces(self.geo, **self.strain)
        if self.local is not None:
            translations = tuple(slice(c, 36, 6) for c in range(3))
        else:
            translations = (slice(0, 3), *((slice(15, 21), slice(21, 27)) if self.membrane else ()))

        def forces(x):
            u = element_unknowns(self.element_dofs, x, np.zeros_like(x), translations)
            if self.local is None:
                f = element(u)
            else:
                f = np.einsum("tai,ta->ti", self.local, element(np.einsum("tai,ti->ta", self.local, u)))
            out = np.zeros_like(x)
            np.add.at(out, self.element_dofs, f)
            return out

        return lambda x: np.stack([forces(column) for column in x.T], axis=1)

    @property
    def offsets(self):
        """Local offsets of (w, beta_x, beta_y, u_1, u_2); w has 3 unknowns, the others 6."""
        return 0, 3, 9, 15, 21

    def fields(self, x):
        """Displacement (modes, N + E, 3) with its largest component +1, the rotation on that scale (1/m) and the
        factor applied to each mode, of full scaled unknown vectors x (modes, dofs)."""
        npts, count = self.geo.n_p2, len(x)
        if self.kind == "shell":
            u = x.reshape(count, npts, 6)
            displacement, rotation = u[:, :, :3].copy(), u[:, :, 3:].copy()
        else:
            n = len(self.geo.nodes)
            displacement = np.zeros((count, npts, 3))
            displacement[:, :n, 2] = x[:, :n]
            displacement[:, n:, 2] = 0.5 * (x[:, self.geo.edges[:, 0]] + x[:, self.geo.edges[:, 1]])
            rotation = np.stack([x[:, n:n + npts], x[:, n + npts:n + 2 * npts]], axis=-1)
            if self.membrane:
                s = n + 2 * npts
                displacement[:, :, 0], displacement[:, :, 1] = x[:, s:s + npts], x[:, s + npts:]
        flat = displacement.reshape(count, -1)
        peak = flat[np.arange(count), np.argmax(np.abs(flat), axis=1)][:, None, None]
        return displacement / peak, rotation / (peak * self.length), 1.0 / peak[:, 0, 0]


def _scaled_plate_mesh(mesh, length):
    curves = getattr(mesh, "boundary_curves", None)
    curves = None if curves is None else {k: ((c[0] / length, c[1] / length), r / length) for k, (c, r) in curves.items()}
    return SimpleNamespace(nodes=np.asarray(mesh.nodes, dtype=float) / length, triangles=mesh.triangles,
                           boundary_edges=mesh.boundary_edges, boundary_curves=curves)


def _basis(ndof, fixed, rotations):
    """Columns of the free unknowns; at a rotated node only the direction normal to its held one stays."""
    held = np.zeros(ndof, dtype=bool)
    held[np.fromiter(fixed, dtype=int, count=len(fixed))] = True
    special = np.zeros(ndof, dtype=bool)
    extra = []
    for ia, ib, d in rotations:
        special[[ia, ib]] = True
        if held[ia] or held[ib]:
            # one axis is held as well: the other stays free only when the held direction is that axis
            if held[ia] and not held[ib] and abs(d[1]) < 1e-12:
                extra.append(((ib, 1.0),))
            elif held[ib] and not held[ia] and abs(d[0]) < 1e-12:
                extra.append(((ia, 1.0),))
            continue
        extra.append(((ia, -d[1]), (ib, d[0])))
    plain = np.flatnonzero(~held & ~special)
    rows, cols, vals = list(plain), list(range(len(plain))), [1.0] * len(plain)
    for j, entries in enumerate(extra):
        for i, v in entries:
            rows.append(i)
            cols.append(len(plain) + j)
            vals.append(float(v))
    return sp.csr_matrix((vals, (rows, cols)), shape=(ndof, len(plain) + len(extra)))


def _need_plate_mesh(mesh):
    p = np.asarray(getattr(mesh, "nodes", np.zeros((0, 0))), dtype=float)
    if p.ndim != 2 or p.shape[1] != 2:
        raise ValueError("a plate needs a 2D galerkin.Mesh")
    return p


def plate_model(mesh, *, youngs_modulus, poisson_ratio, thickness, shear_correction_factor, supports):
    """The isotropic Reissner-Mindlin plate (w, beta). Returns the model and the per-triangle thickness (scaled)."""
    length = _extent(_need_plate_mesh(mesh), mesh.triangles)
    e, nu, t, k = _mp.materials(mesh, youngs_modulus, poisson_ratio, thickness, shear_correction_factor)
    modulus = float(np.max(e))
    small = _scaled_plate_mesh(mesh, length)
    geo = PlateGeometry(small)
    stiffness, d, s, _, _ = _mp.assemble(geo, e / modulus, nu, t / length, k)
    fixed, rotated = plate_constraints(small, geo, supports, None)
    check_rigid(geo, fixed, rotated)
    n = len(geo.nodes)
    basis = _basis(geo.ndof, fixed, [(n + i, n + geo.n_p2 + i, d) for i, d in rotated.items()])
    strain = dict(bending=d[:, None, None] * bending_matrix(nu), shear=s[:, None, None] * np.eye(2))
    return Model("plate", geo, small, length, modulus, stiffness, basis, geo.dofs, None, False, 0, strain=strain,
                 thickness=float(np.min(t)) / length), t / length


def _held_plate(held, n):
    out = {}
    for v, comps in (held or {}).items():
        if not (isinstance(v, (int, np.integer)) and not isinstance(v, bool) and 0 <= v < n):
            raise ValueError(f"held: {v!r} is not a vertex index of the mesh")
        comps = (comps,) if isinstance(comps, str) else tuple(comps)
        for c in comps:
            if c not in _lp.HELD_COMPONENTS:
                raise ValueError(f"held[{v}]: unknown component {c!r}; use {_lp.HELD_COMPONENTS}")
        out[int(v)] = comps
    return out


def laminated_plate_model(mesh, *, layers, shear_correction_factor, supports, membrane_supports, held, coupled=False):
    """The laminated plate; the in-plane displacement is an unknown when B (or ``coupled``) or its supports ask."""
    length = _extent(_need_plate_mesh(mesh), mesh.triangles)
    a, b, d, s, h, _ = _lp.laminate_section(layers, shear_correction_factor)
    modulus = largest_modulus(layers)
    small = _scaled_plate_mesh(mesh, length)
    geo = PlateGeometry(small)
    n, npts = len(geo.nodes), geo.n_p2
    held = _held_plate(held, n)
    membrane = bool(coupled or np.max(np.abs(b)) > 1e-14 * np.max(np.abs(a)) * h or membrane_supports
                    or any(c.startswith("displacement") for comps in held.values() for c in comps))
    a, b, d, s = a / (modulus * length), b / (modulus * length ** 2), d / (modulus * length ** 3), s / (modulus * length)
    stiffness, _, dofs = _lp.assemble(geo, a, b, d, s, membrane)
    ux0, uy0 = n + 2 * npts, n + 3 * npts
    fixed, rotated = plate_constraints(small, geo, supports, None)
    for v, comps in held.items():
        for c in comps:
            if c == "deflection":
                fixed[v] = 0.0
            elif c == "rotation_x":
                fixed[n + v] = 0.0
            elif c == "rotation_y":
                fixed[n + npts + v] = 0.0
    in_plane, in_plane_rotated = ({}, {})
    if membrane:
        in_plane, in_plane_rotated = _lp.membrane_constraints(small, geo, membrane_supports, {}, held, ux0, uy0)
    _lp.check_rigid(geo, fixed, rotated, in_plane, in_plane_rotated, membrane, ux0, uy0)
    basis = _basis(stiffness.shape[0], {**fixed, **in_plane},
                   [(n + i, n + npts + i, t) for i, t in rotated.items()]
                   + [(ux0 + i, uy0 + i, t) for i, t in in_plane_rotated.items()])
    strain = dict(bending=d[None], shear=s[None])
    if membrane:
        strain.update(membrane=a[None], coupling=b[None])
    return Model("plate", geo, small, length, modulus, stiffness, basis, dofs, None, membrane, 0, strain=strain,
                 thickness=h / length)


def _shell_basis(geo, fixed):
    """Sparse basis of the shell unknowns that satisfy the holds and the midpoint normal ties."""
    nn, npts = len(geo.nodes3), geo.n_p2
    held = np.zeros(6 * npts, dtype=bool)
    held[np.fromiter(fixed, dtype=int, count=len(fixed))] = True
    direct = ~held
    direct.reshape(npts, 6)[nn:, :3] = False                       # midpoint displacements follow below
    index = -np.ones(6 * npts, dtype=int)
    plain = np.flatnonzero(direct)
    index[plain] = np.arange(len(plain))
    rows, cols, vals = [plain], [np.arange(len(plain))], [np.ones(len(plain))]
    r, c, v = [], [], []
    col = len(plain)
    for i, (a, b) in enumerate(geo.edges):
        m, n = 6 * (nn + i), geo.edge_normal[i]
        free = ~held[m:m + 3]
        axes = np.eye(3)[free]
        part = np.where(free, n, 0.0)
        size = part @ part
        if size > 1e-24:
            # u_m . n = mean(u_a, u_b) . n, taken by the free components along n
            lift = part / size
            for q in np.flatnonzero(lift):
                for end in (a, b):
                    for z in range(3):
                        j = index[6 * end + z]
                        if j >= 0 and n[z] != 0.0:
                            r.append(m + q)
                            c.append(j)
                            v.append(0.5 * n[z] * lift[q])
            unit = part / np.sqrt(size)
            if len(axes) == 3:
                t1 = np.cross(unit, np.eye(3)[np.argmin(np.abs(unit))])
                t1 /= np.linalg.norm(t1)
                axes = np.stack([t1, np.cross(unit, t1)])
            elif len(axes) == 2:
                p, q = axes
                axes = ((unit @ q) * p - (unit @ p) * q)[None]
            else:
                axes = axes[:0]
        for axis in axes:
            for q in np.flatnonzero(axis):
                r.append(m + q)
                c.append(col)
                v.append(axis[q])
            col += 1
    rows.append(np.asarray(r, dtype=int))
    cols.append(np.asarray(c, dtype=int))
    vals.append(np.asarray(v, dtype=float))
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(6 * npts, col))


def _flat_drilling(geo, fixed):
    """Free rotations about the normal at points whose facets are parallel: they carry no inertia."""
    npts = geo.n_p2
    n = np.repeat(geo.frame[:, 2], 6, axis=0)
    node = geo.p2.ravel()
    first = np.zeros((npts, 3))
    first[node[::-1]] = n[::-1]
    off = np.linalg.norm(np.cross(n, first[node]), axis=1) > 1e-8
    bent = np.zeros(npts, dtype=bool)
    bent[node[off]] = True
    held = np.zeros((npts, 6), dtype=bool)
    held.reshape(-1)[np.fromiter(fixed, dtype=int, count=len(fixed))] = True
    stopped = np.any(held[:, 3:] & (np.abs(first) > 1e-8), axis=1)
    return int(np.sum(~bent & ~stopped))


def _scaled_shell_mesh(mesh):
    if not isinstance(mesh, ShellMesh):
        raise ValueError("a shell needs a galerkin.mesh.ShellMesh (see parametric_shell_mesh and planar_shell_mesh)")
    length = _extent(mesh.nodes, mesh.triangles)
    return ShellMesh(mesh.nodes / length, mesh.triangles, mesh.boundary_edges), length


def shell_model(mesh, *, held, held_vertices, isotropic=None, laminate=None):
    """A shell model. ``isotropic`` = (E, nu, h, k); ``laminate`` = (layers, material_axis, k)."""
    small, length = _scaled_shell_mesh(mesh)
    geo = _sh.ShellGeometry(small)
    nt = len(geo.tri)
    if isotropic is not None:
        e, nu, h, k = isotropic
        modulus = e
        ke, local, _, a, d, s = _sh.element_stiffness(geo, 1.0, nu, h / length, k)
        a_t, b_t, d_t, s_t = np.broadcast_to(a, (nt, 3, 3)), np.zeros((nt, 3, 3)), d[None], s[None]
    else:
        layers, axis, k = laminate
        a, b, d, s, h, thermal = _sh.layer_section(layers, k)
        modulus = largest_modulus(layers)
        section = (a / (modulus * length), b / (modulus * length ** 2), d / (modulus * length ** 3),
                   s / (modulus * length), None, thermal)
        c, sn = _laminate_common.material_rotation(geo.frame, axis)
        a_t, b_t, d_t, s_t, _ = _sh.facet_section(c, sn, section)
        ke, local, _ = _sh.laminate_element_stiffness(geo, a_t, b_t, d_t, s_t)
    dofs = (6 * geo.p2[:, :, None] + np.arange(6)).reshape(nt, 36)
    size = 6 * geo.n_p2
    stiffness = sp.csr_matrix((ke.ravel(), (np.repeat(dofs, 36, axis=1).ravel(), np.tile(dofs, (1, 36)).ravel())),
                              shape=(size, size))
    _, fixed, _ = _sh.constraint_rows(small, geo, held, None, held_vertices)
    _sh.check_rigid(geo, fixed)
    return Model("shell", geo, small, length, modulus, stiffness, _shell_basis(geo, fixed), dofs, local, True,
                 _flat_drilling(geo, fixed), (a_t, b_t, d_t, s_t, ke),
                 dict(bending=d_t, shear=s_t, membrane=a_t, coupling=b_t, drilling=a_t[:, 2, 2]), float(h) / length)


# -- mass and geometric stiffness ----------------------------------------------------------------------------

def _p2_values(lam):
    return np.concatenate([lam * (2 * lam - 1), 4 * lam[:, [1, 2, 0]] * lam[:, [2, 0, 1]]], axis=1)


def mass_matrix(model, translational, coupling, rotary):
    """Consistent mass of 1/2 int I0 |u|^2 - 2 I1 u.beta + I2 |beta|^2 with (scaled) per-triangle or scalar
    I0, I1, I2. The normal displacement is P1 at the vertices, the others P2; the drilling rotation has none."""
    lam, w = SEVEN_RULE
    n2 = _p2_values(lam)
    m1 = np.einsum("q,qi,qj->ij", w, lam, lam)
    m2 = np.einsum("q,qi,qj->ij", w, n2, n2)
    nt = len(model.geo.tri)
    i0, i1, i2 = (np.broadcast_to(np.asarray(v, dtype=float), (nt,)) * model.geo.area
                  for v in (translational, coupling, rotary))
    size = 33 if model.local is not None else model.element_dofs.shape[1]
    me = np.zeros((nt, size, size))
    me[:, :3, :3] = i0[:, None, None] * m1
    _, *betas = model.offsets[:3]
    for o in betas:
        me[:, o:o + 6, o:o + 6] = i2[:, None, None] * m2
    if model.membrane:
        for ob, ou in zip(betas, model.offsets[3:]):
            me[:, ou:ou + 6, ou:ou + 6] = i0[:, None, None] * m2
            me[:, ou:ou + 6, ob:ob + 6] = me[:, ob:ob + 6, ou:ou + 6] = -i1[:, None, None] * m2
    return model.assemble(me)


def geometric_matrix(model, force):
    """K_sigma of 1/2 int N : (grad v (x) grad v) over every displacement component v in the unknowns;
    ``force`` (T, 7, 3) is [N_11, N_22, N_12] (scaled) at the seven-point rule in the element's axes."""
    lam, w = SEVEN_RULE
    geo = model.geo
    n = np.stack([np.stack([force[..., 0], force[..., 2]], -1), np.stack([force[..., 2], force[..., 1]], -1)], -2)
    size = 33 if model.local is not None else model.element_dofs.shape[1]
    ke = np.zeros((len(geo.tri), size, size))
    mean = np.einsum("q,tqij->tij", w, n)
    ke[:, :3, :3] = np.einsum("tai,tij,tbj,t->tab", geo.grad, mean, geo.grad, geo.area, optimize=True)
    if model.membrane:
        g = geo.p2_gradients(lam)
        block = np.einsum("q,tqai,tqij,tqbj,t->tab", w, g, n, g, geo.area, optimize=True)
        for o in model.offsets[3:]:
            ke[:, o:o + 6, o:o + 6] = block
    return model.assemble(ke)


def membrane_force(model, x):
    """(T, 7, 3) scaled membrane force of a static shell solution x, in the facet frames."""
    a_t, b_t, *_ = model.section
    bb = bending_operator(model.geo.p2_gradients(SEVEN_RULE[0]))
    loc = np.einsum("tai,ti->ta", model.local, x[model.element_dofs])
    strain = np.einsum("tqai,ti->tqa", bb, loc[:, 15:27])
    curvature = np.einsum("tqai,ti->tqa", bb, loc[:, 3:15])
    return np.einsum("tab,tqb->tqa", a_t, strain) - np.einsum("tab,tqb->tqa", b_t, curvature)


# -- eigenpairs ----------------------------------------------------------------------------------------------

def reduced(model, matrix):
    r = (model.basis.T @ matrix @ model.basis).tocsr()
    return 0.5 * (r + r.T)


def _symmetric_factor(matrix, trusted=None):
    """``symmetric_factor``; the pivots are trusted up to PIVOTS when no bound is given."""
    return symmetric_factor(matrix, trusted or PIVOTS)


def _factor(stiffness):
    factored = _symmetric_factor(stiffness, SOUND)
    if factored is not None and factored[1] == 0:                # about a fifth of the fill of the default order
        return factored[0]
    try:
        return splu(stiffness.tocsc())
    except RuntimeError as exc:
        raise RoundingError("the supported stiffness is singular; check the supports and the mesh") from exc


def _largest_magnitude(other, stiffness, solve, k):
    """The k eigenvalues of largest |theta| of other x = theta K x, K-orthonormal vectors, descending |theta|."""
    size = stiffness.shape[0]
    if size <= DENSE or k >= size - 1:
        theta, x = la.eigh(other.toarray(), stiffness.toarray())
    else:
        try:
            theta, x = arpack_search(eigsh, other, k=k, M=stiffness, Minv=LinearOperator(stiffness.shape, matvec=solve, dtype=float),
                                     which="LM", ncv=min(size, max(3 * k, 40)),
                                     v0=np.random.default_rng(0).standard_normal(size), **arpack_rng("eigsh"))
        except ArpackError as exc:
            raise RoundingError(f"the eigenvalue iteration failed ({exc}); check the supports and the mesh") from exc
    order = np.argsort(-np.abs(theta), kind="stable")
    return theta[order], x[:, order]


class RoundingError(ValueError):
    """A refusal that the rounding of a thin structure's stored stiffness can cause; the pairs may still be corrected."""


def _residual(stiffness, other, factor, x):
    a, b = stiffness @ x, (other @ x) * factor
    r = np.linalg.norm(a - b, axis=0) / (np.linalg.norm(a, axis=0) + np.linalg.norm(b, axis=0))
    if not np.all(np.isfinite(r) & (r <= RESIDUAL)):
        raise RoundingError(f"eigenpair residual exceeds {RESIDUAL:g}; check the supports and the mesh")
    return r


def lowest_frequencies(model, mass, count):
    """(omega^2, unknowns (count, dofs) of unit generalized mass, residuals), scaled, ascending.

    M x = theta K x with theta = 1/omega^2: K is positive definite on the supported unknowns, and unknowns
    without inertia are theta = 0, never among the largest. Unconnected parts are solved one by one: a single
    starting vector can miss copies of a frequency that identical parts share."""
    k, m = reduced(model, model.stiffness), reduced(model, mass)
    finite = k.shape[0] - model.massless
    if count > finite:
        raise ValueError(f"mode_count must not exceed the number of modes with inertia ({finite})")
    parts, label = connected_components(abs(k) + abs(m), directed=False)
    theta, vectors = [], []
    for part in range(parts):
        own = np.flatnonzero(label == part)
        kp, mp = k[own][:, own], m[own][:, own]
        solve = _factor(kp).solve if len(own) > DENSE else None
        th, x = _largest_magnitude(mp, kp, solve, min(len(own), count + 4))
        full = np.zeros((k.shape[0], len(th)))
        full[own] = x
        theta.append(th)
        vectors.append(full)
    theta, vectors = np.concatenate(theta), np.concatenate(vectors, axis=1)
    order = np.argsort(-theta, kind="stable")[:count]
    theta, vectors = theta[order], vectors[:, order]
    if not np.all(np.isfinite(theta) & (theta > 0)):
        raise RoundingError("expected finite positive eigenvalues for a supported structure")
    vectors = vectors / np.sqrt(np.einsum("im,im->m", vectors, m @ vectors))
    square = np.einsum("im,im->m", vectors, k @ vectors)          # theta carries the rounding of the solves; this does not
    order = np.argsort(square, kind="stable")
    square, vectors = square[order], vectors[:, order]
    return square, (model.basis @ vectors).T, _residual(k, m, square, vectors)


def _ends(other, stiffness, solve, steps=30):
    """Estimates of the largest and smallest theta of other x = theta K x, from inside the spectrum: the extreme Ritz
    values of a short Lanczos run in the K inner product."""
    q = solve(other @ np.random.default_rng(0).standard_normal(stiffness.shape[0]))
    basis, images, alpha, beta = [], [], [], []
    for _ in range(min(steps, len(q))):
        image = stiffness @ q
        norm = np.sqrt(max(q @ image, 0.0))
        if not norm > 0 or (beta and norm <= 1e-10 * max(map(abs, alpha + beta[1:]), default=0.0)):
            break
        beta.append(norm)
        basis.append(q / norm)
        images.append(image / norm)
        q = solve(other @ basis[-1])
        alpha.append(float(q @ images[-1]))
        for _ in range(2):                                       # keep the basis K-orthogonal
            q = q - np.array(basis).T @ (np.array(images) @ q)
    if not alpha:
        return 0.0, 0.0
    ritz = la.eigh_tridiagonal(alpha, beta[1:len(alpha)], eigvals_only=True)
    return float(ritz[-1]), float(ritz[0])


def _count_below(other, stiffness, low, high, trusted=None):
    """The number of load factors of K x = lambda other x between 0 and a point of the empty interval (low, high): by
    Sturm the negative eigenvalues of K - point other, K being positive definite. Another point is tried when the
    pivots at the first cannot be trusted, as beside a factor; None when none can."""
    for part in (0.5, 0.35, 0.65):
        factored = _symmetric_factor(stiffness - (low + part * (high - low)) * other, trusted)
        if factored is not None:
            return factored[1]
    return None


def _all_found(other, stiffness, found, end, count):
    """Whether the ascending factors ``found``, complete up to ``end``, are as many as there are, at least up to a gap
    above the ``count``-th; None when the number cannot be told."""
    upper = np.append(found[1:], end)
    gaps = np.flatnonzero(upper > (1 + GAP) * found) + 1
    gaps = gaps[gaps >= count]
    if not len(gaps):
        return None
    below = _count_below(other, stiffness, found[gaps[0] - 1], upper[gaps[0] - 1])
    return None if below is None else bool(below == gaps[0])


def _beside(other, stiffness, lu, shift, k, ceiling):
    """The ``k`` load factors nearest ``shift`` in the sense of |lambda / (lambda - shift)|, ascending, those between 0
    and ``ceiling`` only, with their vectors; None when ARPACK gives up. Factors at infinity (no geometric stiffness)
    are at 1 in that sense, and come out as noise above the ceiling."""
    size = stiffness.shape[0]
    try:
        found, x = eigsh(stiffness, k=k, M=other, sigma=shift, mode="buckling", which="LM", maxiter=RESTARTS,
                         OPinv=LinearOperator(stiffness.shape, matvec=lu.solve, dtype=float),
                         ncv=min(size, max(3 * k, 20)), v0=np.random.default_rng(0).standard_normal(size),
                         **arpack_rng("eigsh"))
    except ArpackError:
        return None
    order = np.argsort(found, kind="stable")
    order = order[(found[order] > 0) & (found[order] < ceiling)]
    return found[order], x[:, order]


def _just_below(other, stiffness, high):
    """A point below the lowest positive load factor, closer to it than ``CLOSE``, by halving the interval up to ``high``, which has some
    below it; None when a count cannot be trusted or there are none."""
    count = _symmetric_factor(stiffness - (1.0 + CLOSE) * high * other)
    if count is None or not count[1]:
        return None
    low = 0.0
    while high - low > CLOSE * high:
        middle = 0.5 * (low + high) if low else 0.99 * high
        count = _symmetric_factor(stiffness - middle * other)
        if count is None:
            return None
        if count[1]:
            high = middle
        else:
            low = middle
    return low


def _lowest_shifted(other, stiffness, estimate, count, ceiling):
    """The ``count`` lowest positive factors of K x = lambda other x and their K-orthonormal vectors, by shift and
    invert near ``estimate`` (at or above the lowest), or None when their number cannot be confirmed.

    The factors of a compressed shell crowd together, more so on fine meshes; from a shift beside them they are far
    apart again. A Lanczos run can miss copies, so the factors up to a gap above the last one are counted. Where hundreds lie
    within a millionth of each other, as those of a soft cored plate at its shear stiffness, the shift has to be as close: it is
    moved there by counting (``_just_below``)."""
    shift, want, clear, near = 0.99 * estimate, count + 4, False, None
    for _ in range(40):
        if want >= stiffness.shape[0] - 1:
            return None
        factored = _symmetric_factor(stiffness - shift * other)
        if factored is None:
            return None
        lu, below = factored
        if clear and below:                                      # still above the lowest factor
            shift *= 0.7
            continue
        pairs = _beside(other, stiffness, lu, shift, want, ceiling)
        del lu, factored
        if pairs is None:
            if near is not None:
                return None
            near = _just_below(other, stiffness, estimate)
            if near is None:
                return None
            shift = near
            continue
        found, x = pairs
        if np.count_nonzero(found < shift) != below:             # factors far below the shift are not among the nearest
            shift, clear = 0.7 * shift, True
            continue
        if len(found) > count and _all_found(other, stiffness, found[:-1], found[-1], count):
            x = x[:, :count]
            scale = np.einsum("im,im->m", x, stiffness @ x)
            return scale / np.einsum("im,im->m", x, other @ x), x / np.sqrt(scale)
        want *= 2
        if want > SEARCH_LIMIT:
            return None
    return None


def _from_zero(other, stiffness, solve, count):
    """(factors, vectors, the reversed factor) from the largest |theta| of other x = theta K x when one cycle finds
    them and the count agrees, else None. Enough for load factors that lie well apart, as a plate's do."""
    size = stiffness.shape[0]
    if count + 4 >= size - 1:
        return None
    try:
        theta, x = eigsh(other, k=count + 4, M=stiffness, which="LM", ncv=min(size, max(3 * count + 12, 40)),
                         Minv=LinearOperator(stiffness.shape, matvec=solve, dtype=float), maxiter=EASY,
                         v0=np.random.default_rng(0).standard_normal(size), **arpack_rng("eigsh"))
    except ArpackError:
        return None
    order = np.argsort(-theta, kind="stable")
    theta, x = theta[order], x[:, order]
    floor = np.abs(theta).min()                                  # every |theta| above it is among these
    good = theta[theta > floor * (1 + GAP)]
    if len(good) < count:
        return None
    if not _all_found(other, stiffness, 1.0 / good, 1.0 / floor, count):
        return None
    x = x[:, :count]
    scale = np.einsum("im,im->m", x, stiffness @ x)
    factor = scale / np.einsum("im,im->m", x, other @ x)
    return factor, x / np.sqrt(scale), float(1.0 / theta[-1]) if -theta[-1] >= theta[0] * (1 - 1e-9) else np.nan


def _shifted_load_factors(stiffness, other, count):
    """(factors, vectors, the reversed factor) as ``lowest_load_factors`` defines them, or None. The factors are counted;
    the reversed one only beside the lowest factor, not when ``_from_zero`` answers."""
    factored = _symmetric_factor(stiffness, SOUND)
    if factored is None or factored[1]:
        return None
    solve = factored[0].solve
    easy = _from_zero(other, stiffness, solve, count)
    if easy is not None:
        return easy
    high, low = _ends(other, stiffness, solve)
    del factored, solve
    if not high > 1e-6 * abs(low):
        return None                                              # hardly compressive: the full search decides
    ceiling = 1.0 / (ZERO * max(high, -low))
    lowest = _lowest_shifted(other, stiffness, 1.0 / high, count, ceiling)
    if lowest is None:
        return None
    factor, x = lowest
    reverse, limit = np.nan, factor[0] * (1 + 2e-6)
    earlier = _count_below(-other, stiffness, limit, factor[0] * (1 + 1e-5))
    if earlier is None:
        return None
    if earlier:
        against = _lowest_shifted(-other, stiffness, min(limit, 1.0 / max(-low, 1.0 / limit)), 1, ceiling)
        if against is None:
            return None
        if against[0][0] * (1 - 1e-9) <= factor[0]:
            reverse = -against[0][0]
    return factor, x, float(reverse)


def factors_below(model, geometric, factor):
    """How many positive load factors lie below ``factor``, or None when the pivots cannot be trusted."""
    return _count_below(-reduced(model, geometric), reduced(model, model.stiffness), 0.999 * factor, 1.001 * factor)


def estimated_lowest_factor(model, geometric):
    """The lowest positive load factor from inside the spectrum, so at or above it, or None: too small a model, pivots that
    cannot be trusted, or hardly any compression."""
    k, g = reduced(model, model.stiffness), -reduced(model, geometric)
    factored = _symmetric_factor(k, SOUND) if k.shape[0] > DENSE else None
    if factored is None or factored[1]:
        return None
    high, low = _ends(g, k, factored[0].solve)
    return 1.0 / high if high > 1e-6 * abs(low) else None


def lowest_load_factors(model, geometric, count):
    """(ascending positive factors, unknowns (count, dofs), residuals, the reversed factor).

    The reversed factor is the negative factor of smallest magnitude when that is no larger than the first positive
    factor, otherwise nan. A large model is solved beside its lowest factors and the factors are counted
    (``_shifted_load_factors``). A small one, and one whose count cannot be confirmed, is searched from zero load:
    -K_sigma x = theta K x with theta = 1/factor, the largest |theta| in growing sets, where a positive theta above the
    smallest |theta| of its set is a true largest one; what it finds is counted too, and refused when factors are
    missing or cannot be counted."""
    k, g = reduced(model, model.stiffness), -reduced(model, geometric)
    size = k.shape[0]
    if count > size:
        raise ValueError(f"mode_count must not exceed the number of free unknowns ({size})")
    if size > DENSE:
        shifted = _shifted_load_factors(k, g, count)
        if shifted is not None:
            factor, x, reverse = shifted
            return factor, (model.basis @ x).T, _residual(k, g, factor, x), reverse
    solve = _factor(k).solve if size > DENSE else None
    search = count + 4
    while True:
        search = min(search, size)
        theta, x = _largest_magnitude(g, k, solve, search)
        everything = len(theta) == size
        floor = 0.0 if everything else abs(theta[-1])
        good = np.flatnonzero((theta > floor) & (theta > ZERO * abs(theta[0])))
        if len(good) >= count or everything or search >= SEARCH_LIMIT:
            break
        search = min(4 * search, SEARCH_LIMIT)
    if len(good) == 0:
        raise ValueError("no positive load factor: the prestress does not compress any mode"
                         + ("" if everything else f" (none among the {len(theta)} largest |1/load factor|, down to "
                                                  f"{floor:.6g})"))
    if len(good) < count:
        raise ValueError(f"only {len(good)} positive load factor(s) found, fewer than mode_count = {count}")
    good = good[np.argsort(-theta[good], kind="stable")]
    if not everything and not _all_found(g, k, 1.0 / theta[good], 1.0 / floor, count):
        raise RoundingError(f"the number of load factors up to the one of mode_count = {count} cannot be confirmed: some may be "
                         "missing; check the supports and the mesh, or ask for another mode_count")
    good = good[:count]
    negative = theta[theta < 0]
    reverse = np.nan
    if len(negative) and -negative.min() >= theta[good[0]] * (1 - 1e-9):
        reverse = 1.0 / negative.min()
    factor, x = 1.0 / theta[good], x[:, good]
    return factor, (model.basis @ x).T, _residual(k, g, factor, x), float(reverse)

# -- very thin structures ----------------------------------------------------------------------------------------

# The entries of the stored stiffness are rounded before the small strains of large deflections are formed, which moves its
# eigenvalues by about 1e-16 (span/thickness)^2 and its residuals by more. ``frequencies`` and ``load_factors`` first solve
# the stored pencil and return that answer as it is. Only when that refuses for rounding, or rounding moved the values by more
# than ``THIN_PLAIN``, are the pairs computed anew with the stiffness applied through the strains (``Model.strain_stiffness``).
#
# A block of vectors is improved by Rayleigh-Ritz steps on itself, on S (K x - lambda M x), with S the inverse of the stored
# stiffness, and on its last change (LOBPCG), until the corrections settle. Their size r = |S (K x - lambda M x)| / |x| in
# the energy norm bounds the error: the pencil is self-adjoint in the energy product, so an exact 1/lambda lies within the
# relative distance r.
#
# None is missed: the pivots of the stored K - mu M, with mu in a gap, count the eigenvalues below mu. The number is that of K
# as long as the difference of the two stiffnesses is small beside K - mu M. On a pair of unit energy that is |1 - mu/lambda|,
# and the difference is measured on every pair found; eps is twice the largest ratio.

#: thickness over length below which a refusal names the thickness, and below which it is the likely cause
THIN, THIN_LIMIT = 1e-3, 3e-6
#: the stored pencil's answer is kept when its rounding error estimates are at most this
THIN_PLAIN = 1e-8
#: the largest relative residual of a probe solve with which the factors of the stored stiffness serve as a guide
THIN_GUIDE = 0.1
#: the same for K - mu M. Beside an eigenvalue a probe is amplified without bound, which says nothing about the signs of
#: the pivots; their number is accepted only when as many pairs were found
THIN_BESIDE = 1e6
#: the largest eps with which the pivots of the stored pencil may count
THIN_SPREAD = 0.3
#: vectors beyond the wanted ones, and power steps from a random block before the first Rayleigh-Ritz step
THIN_EXTRA = 8
THIN_START = 4
#: the iteration stops below this size of the corrections, or when they no longer halve ...
THIN_SETTLED = 1e-9
#: ... and an answer is given when they reached this one
THIN_ACCEPTED = 1e-7
THIN_ROUNDS = 200
#: ... unless so many rounds in a row did not halve them before
THIN_STALLED = 20


def frequencies(model, mass, count):
    """``(omega^2, unknowns (count, dofs), residuals, rounding error estimates)``."""
    def again(refusal):
        square, x, residual, estimate, _ = _through_strains(model, mass, count, refusal)
        return square, x / np.sqrt(_dots(x.T, mass @ x.T))[:, None], residual, estimate

    def plain():
        square, x, residual = lowest_frequencies(model, mass, count)
        return square, x, residual, _estimate(model, mass, square, x)

    return _plain_or_again(model, plain, again, 3)


def load_factors(model, geometric, count):
    """``(factors, unknowns (count, dofs), residuals, the reversed factor, rounding error estimates)``."""
    def again(refusal):
        factor, x, residual, estimate, reversed_too = _through_strains(model, -geometric, count, refusal)
        reverse = np.nan
        if reversed_too:                                         # the reversed load buckles about as early: solve that too
            against = _through_strains(model, geometric, 1, refusal)[0][0]
            if against * (1 - 1e-9) <= factor[0]:
                reverse = -float(against)
        return factor, x, residual, reverse, estimate

    def plain():
        factor, x, residual, reverse = lowest_load_factors(model, geometric, count)
        return factor, x, residual, reverse, _estimate(model, -geometric, factor, x)

    return _plain_or_again(model, plain, again, 4)


def _plain_or_again(model, plain, again, estimate):
    """The answer of the stored pencil when rounding hardly moved it (``answer[estimate]``), else the one through the strains."""
    try:
        answer = plain()
    except RoundingError as refusal:
        try:
            return again(refusal)
        except RoundingError as last:
            raise _named(model, last) from None
    if np.all(answer[estimate] <= THIN_PLAIN):
        return answer
    try:
        return again(RoundingError("not better through the strains"))
    except RoundingError:
        return answer


def _named(model, refusal):
    """The refusal with the thickness as its cause where the structure is thin."""
    if not model.thickness < THIN:
        return refusal
    what, ratio = str(refusal).split(";")[0], f"the thickness is {model.thickness:.1e} of the length"
    if model.thickness < THIN_LIMIT:
        return RoundingError(f"{what}: {ratio}, beyond the limit of double precision. Use a thickness above about 1e-6 of the "
                             "length, or a membrane model that neglects bending; otherwise check the supports and the mesh")
    return RoundingError(f"{what}: {ratio}, where rounding counts. A finer mesh or a smaller mode_count may help; otherwise "
                         "check the supports and the mesh")


def _estimate(model, other, value, x):
    """The relative distance of the values from the Rayleigh quotients through the strains."""
    x = x.T
    return np.abs(_dots(x, model.strain_stiffness()(x)) / _dots(x, other @ x) / value - 1.0)


def _dots(a, b):
    return np.einsum("im,im->m", a, b)


def _through_strains(model, other, count, refusal):
    """The ``count`` lowest positive lambda of K x = lambda other x with K through the strains, energy-normal unknowns,
    residuals, bounds r, and whether -other has one about as low. Raises ``refusal`` when they cannot be told."""
    k, m = reduced(model, model.stiffness), reduced(model, other)
    diagonal = k.diagonal()
    if not np.all(diagonal > 0.0):
        raise refusal
    scale = 1.0 / np.sqrt(diagonal)
    scaling = sp.diags(scale)
    k_scaled, m_scaled = ((scaling @ a @ scaling).tocsr() for a in (k, m))
    k_scaled, m_scaled = 0.5 * (k_scaled + k_scaled.T), 0.5 * (m_scaled + m_scaled.T)
    factored = _symmetric_factor(k_scaled, THIN_GUIDE)
    if factored is None or factored[1]:
        raise refusal
    guide = factored[0]
    forces, across = model.strain_stiffness(), model.basis.T.tocsr()

    def stiffness(y):
        return across @ forces(model.basis @ y)

    def solve(b):
        return scale[:, None] * guide.solve(scale[:, None] * b)

    size, pairs = k.shape[0], count + THIN_EXTRA
    x = np.random.default_rng(0).standard_normal((size, 0))
    while True:
        pairs = min(pairs, size)
        x = np.hstack([x, np.random.default_rng(pairs).standard_normal((size, pairs - x.shape[1]))])
        try:
            value, x, bound, backward = _block(stiffness, solve, m, x, count)
        except la.LinAlgError:
            raise refusal from None
        if not np.all(bound[:count] <= THIN_ACCEPTED):           # also when fewer than count are positive
            raise refusal
        y = x / scale[:, None]
        spread = np.abs(_dots(y, k_scaled @ y) - 1.0)            # the energy of x is 1
        if _complete(m_scaled, k_scaled, value, spread, count):
            break
        if pairs >= min(SEARCH_LIMIT, size):
            raise refusal
        pairs = min(2 * pairs, SEARCH_LIMIT)
    value, x, bound = value[:count], x[:, :count], bound[:count]
    a, b = stiffness(x), (m @ x) * value
    residual = np.linalg.norm(a - b, axis=0) / (np.linalg.norm(a, axis=0) + np.linalg.norm(b, axis=0))
    return value, (model.basis @ x).T, residual, bound, backward


def _complete(other, k, value, spread, count):
    """Whether the ascending positive ``value``, up to a gap at or above the ``count``-th, are as many as there are."""
    for last in range(count, len(value)):
        beside = value[last - 1:last + 1]
        if not beside[1] > beside[0] * (1 + GAP):
            continue
        # what the stored stiffness changes in K - mu M on each pair, relative to what that is, in the middle of the gap
        middle = beside.mean()
        eps = 2.0 * float(np.max(spread * value / np.abs(value - middle)))
        half = 0.3 * (beside[1] - beside[0]) / 2
        if eps <= THIN_SPREAD and _count_below(other, k, middle - half, middle + half, THIN_BESIDE) == last:
            return True
    return False


def _block(stiffness, solve, m, x, count):
    """``(lambda ascending, x of unit energy, bounds r, whether a negative 1/lambda is about as large)`` of the pairs of
    largest 1/lambda, the first ``count`` of them settled, from the starting vectors x; only positive ones are returned."""
    for _ in range(THIN_START):
        x = solve(m @ np.linalg.qr(x)[0])
    x = np.linalg.qr(x)[0]
    x, kx, mx, theta = _ritz(x, stiffness(x), m @ x, x.shape[1])
    backward = bool(-theta[-1] >= 0.5 * theta[0])
    best = previous = None
    mark, since = np.inf, 0
    for _ in range(THIN_ROUNDS):
        w, bound = _errors(stiffness, solve, kx, mx, theta)
        worst = float(np.max(bound[:count])) if len(theta) >= count and theta[count - 1] > 0.0 else np.inf
        since += 1
        if worst < 0.5 * mark:
            mark, since = worst, 0
        if best is None or worst < best[0]:
            best = worst, x, theta, bound
        if worst <= THIN_SETTLED or since == (THIN_STALLED if best[0] > THIN_ACCEPTED else 2):
            break
        if previous is not None:
            w = np.hstack([w, previous])
        for _ in range(2):                                       # the new directions, K-orthogonal to the pairs
            w = w - x @ (kx.T @ w)
        size = np.sqrt(np.abs(_dots(w, stiffness(w))))
        w = w[:, size > 0.0] / size[size > 0.0]
        kw = stiffness(w)
        values, vectors = la.eigh(0.5 * (w.T @ kw + kw.T @ w))
        keep = values > 1e-8 * values[-1]
        turn_to = vectors[:, keep] / np.sqrt(values[keep])
        w, kw = w @ turn_to, kw @ turn_to
        before, k_before, pairs = x, kx, x.shape[1]
        x, _, _, _ = _ritz(np.hstack([x, w]), np.hstack([kx, kw]), np.hstack([mx, m @ w]), pairs)
        previous = x - before @ (k_before.T @ x)
        x, kx, mx, theta = _ritz(x, stiffness(x), m @ x, pairs)
    _, x, theta, bound = best
    positive = theta > 0.0
    bound = bound[positive] if np.count_nonzero(positive) >= count else np.full(count, np.inf)
    return 1.0 / theta[positive], x[:, positive], bound, backward


def _errors(stiffness, solve, kx, mx, theta):
    """The corrections S (K x - M x / theta) of x of unit energy, and their energy norms r (inf unless theta > 0)."""
    value = 1.0 / np.where(theta > 0.0, theta, theta[0])
    w = solve(kx - mx * value)
    return w, np.where(theta > 0.0, np.sqrt(np.abs(_dots(w, stiffness(w)))), np.inf)


def _ritz(x, kx, mx, keep):
    """The ``keep`` Ritz pairs of the largest theta of m x = theta K x in the span of x."""
    scale = 1.0 / np.sqrt(_dots(x, kx))
    a, b = (scale[:, None] * (x.T @ y) * scale for y in (kx, mx))
    theta, v = la.eigh(0.5 * (b + b.T), 0.5 * (a + a.T))
    order = np.argsort(-theta, kind="stable")[:keep]
    v = scale[:, None] * v[:, order]
    return x @ v, kx @ v, mx @ v, theta[order]
