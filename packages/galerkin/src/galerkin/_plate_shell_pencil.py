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
from scipy.sparse.linalg import LinearOperator, eigsh, splu

from . import _laminate_common, laminated_plate as _lp, mindlin_plate as _mp, shell as _sh
from ._plate_common import SEVEN_RULE, PlateGeometry, bending_operator, check_rigid, plate_constraints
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
    section: tuple = ()       # shells: per-facet A, B (scaled)

    def assemble(self, element):
        d = self.element_dofs
        n = d.shape[1]
        size = self.stiffness.shape[0]
        if self.local is not None:
            element = np.einsum("tai,tab,tbj->tij", self.local, element, self.local, optimize=True)
        return sp.csr_matrix((element.ravel(), (np.repeat(d, n, axis=1).ravel(), np.tile(d, (1, n)).ravel())),
                             shape=(size, size))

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
    stiffness = _mp.assemble(geo, e / modulus, nu, t / length, k)[0]
    fixed, rotated = plate_constraints(small, geo, supports, None)
    check_rigid(geo, fixed, rotated)
    n = len(geo.nodes)
    basis = _basis(geo.ndof, fixed, [(n + i, n + geo.n_p2 + i, d) for i, d in rotated.items()])
    return Model("plate", geo, small, length, modulus, stiffness, basis, geo.dofs, None, False, 0), t / length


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
    stiffness, _, dofs = _lp.assemble(geo, a / (modulus * length), b / (modulus * length ** 2),
                                       d / (modulus * length ** 3), s / (modulus * length), membrane)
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
    return Model("plate", geo, small, length, modulus, stiffness, basis, dofs, None, membrane, 0)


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
        ke, local, _, a, _, _ = _sh.element_stiffness(geo, 1.0, nu, h / length, k)
        a_t, b_t = np.broadcast_to(a, (nt, 3, 3)), np.zeros((nt, 3, 3))
    else:
        layers, axis, k = laminate
        a, b, d, s, _, thermal = _sh.layer_section(layers, k)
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
                 _flat_drilling(geo, fixed), (a_t, b_t, ke))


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
    a_t, b_t, _ = model.section
    bb = bending_operator(model.geo.p2_gradients(SEVEN_RULE[0]))
    loc = np.einsum("tai,ti->ta", model.local, x[model.element_dofs])
    strain = np.einsum("tqai,ti->tqa", bb, loc[:, 15:27])
    curvature = np.einsum("tqai,ti->tqa", bb, loc[:, 3:15])
    return np.einsum("tab,tqb->tqa", a_t, strain) - np.einsum("tab,tqb->tqa", b_t, curvature)


# -- eigenpairs ----------------------------------------------------------------------------------------------

def reduced(model, matrix):
    r = (model.basis.T @ matrix @ model.basis).tocsr()
    return 0.5 * (r + r.T)


def _factor(stiffness):
    try:
        return splu(stiffness.tocsc())
    except RuntimeError as exc:
        raise ValueError("the supported stiffness is singular; check the supports and the mesh") from exc


def _largest_magnitude(other, stiffness, solve, k):
    """The k eigenvalues of largest |theta| of other x = theta K x, K-orthonormal vectors, descending |theta|."""
    size = stiffness.shape[0]
    if size <= DENSE or k >= size - 1:
        theta, x = la.eigh(other.toarray(), stiffness.toarray())
    else:
        theta, x = arpack_search(eigsh, other, k=k, M=stiffness, Minv=LinearOperator(stiffness.shape, matvec=solve, dtype=float),
                                 which="LM", ncv=min(size, max(3 * k, 40)),
                                 v0=np.random.default_rng(0).standard_normal(size), **arpack_rng("eigsh"))
    order = np.argsort(-np.abs(theta), kind="stable")
    return theta[order], x[:, order]


def _residual(stiffness, other, factor, x):
    a, b = stiffness @ x, (other @ x) * factor
    r = np.linalg.norm(a - b, axis=0) / (np.linalg.norm(a, axis=0) + np.linalg.norm(b, axis=0))
    if not np.all(np.isfinite(r) & (r <= RESIDUAL)):
        raise ValueError(f"eigenpair residual exceeds {RESIDUAL:g}; check the supports and the mesh")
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
        raise ValueError("expected finite positive eigenvalues for a supported structure")
    vectors = vectors / np.sqrt(np.einsum("im,im->m", vectors, m @ vectors))
    return 1.0 / theta, (model.basis @ vectors).T, _residual(k, m, 1.0 / theta, vectors)


def lowest_load_factors(model, geometric, count):
    """(ascending positive factors, unknowns (count, dofs), residuals, the reversed factor).

    -K_sigma x = theta K x with theta = 1/factor. The largest |theta| are taken in growing sets: a positive
    theta above the smallest |theta| of its set is a true largest one. The reversed factor is the negative
    factor of smallest magnitude when that is no larger than the first positive factor, otherwise nan."""
    k, g = reduced(model, model.stiffness), -reduced(model, geometric)
    size = k.shape[0]
    if count > size:
        raise ValueError(f"mode_count must not exceed the number of free unknowns ({size})")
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
    good = good[np.argsort(-theta[good], kind="stable")][:count]
    negative = theta[theta < 0]
    reverse = np.nan
    if len(negative) and -negative.min() >= theta[good[0]] * (1 - 1e-9):
        reverse = 1.0 / negative.min()
    factor, x = 1.0 / theta[good], x[:, good]
    return factor, (model.basis @ x).T, _residual(k, g, factor, x), float(reverse)
