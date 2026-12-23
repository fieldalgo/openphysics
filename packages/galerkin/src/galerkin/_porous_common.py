# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shared assembly of galerkin.porous_flow and galerkin.poroelasticity (internal).

Scalar P1/P2 pressure spaces on straight-sided triangles, the tensor mobility kappa/mu per triangle, the
gravity load, boundary tags with outward normals and consistent edge loads, prescribed rows with the sharing
rule (a prescribed row's residual is shared equally among the tags that prescribe it, and only among them),
and the time-scheme coefficients (backward Euler; BDF2 after one backward-Euler step).
"""
import inspect
from collections.abc import Mapping

import numpy as np

from . import _double_double as dd
from . import _p2_geometry as p2
from .core.backend import is_live
from .core.checks import finite_scalar, readonly_copy, uniform_step
from .core.materials import is_per_region, region_index

LEGENDRE_POINTS, LEGENDRE_WEIGHTS = np.polynomial.legendre.leggauss(5)
LEGENDRE_POINTS, LEGENDRE_WEIGHTS = (LEGENDRE_POINTS + 1) / 2, LEGENDRE_WEIGHTS / 2
UNIFORM_GRID = 1e-12              # relative step spread up to which each step keeps its own factor key
PRESSURE_ERROR = 1e-6            # largest error of a pressure that is lost in rounding, over the largest pressure
PAIR_ROUNDING = 1e-24             # a refinement step this small against the unknowns is rounding of the pairs
RESIDUAL_TOLERANCE = 1e-10        # normalized free residual of a step; above it the system is singular
SCHEMES = ("bdf2", "backward_euler")


def numpy_only(value, name, module):
    def live(v):
        return is_live(v) or (isinstance(v, Mapping) and any(live(x) for x in v.values())) or (
            isinstance(v, (list, tuple)) and any(live(x) for x in v))
    if live(value):
        raise TypeError(f"{name}: {module} takes NumPy values only")


# -- materials --------------------------------------------------------------------------------------------------

def per_triangle(mesh, value, name, *, lower=None, upper=None, positive=False, closed_upper=None):
    """(M,) float per triangle from a scalar or an exact {region name: scalar} table."""
    def check(v, where):
        v = finite_scalar(v, f"{name}{where}")
        if positive and not v > 0:
            raise ValueError(f"{name}{where} must be > 0")
        if lower is not None and v < lower:
            raise ValueError(f"{name}{where} must be >= {lower}")
        if upper is not None and not v < upper:
            raise ValueError(f"{name}{where} must be < {upper}")
        if closed_upper is not None and v > closed_upper:
            raise ValueError(f"{name}{where} must be <= {closed_upper}")
        return v
    count = len(mesh.triangles)
    if not is_per_region(value):
        return np.full(count, check(value, ""))
    regions, names = _regions(mesh, value, name)
    return np.array([check(value[n], f" in region {n!r}") for n in names])[regions]


def _regions(mesh, value, name):
    regions, names = region_index(mesh)
    unknown = [k for k in value if k not in names]
    missing = [n for n in names if n not in value]
    if unknown or missing:
        raise ValueError(f"{name} regions must match mesh.region_names exactly; missing {missing}, unknown {unknown}")
    return regions, names


def _tensor(value, where):
    if isinstance(value, (str, bytes)):
        raise TypeError(f"permeability{where}: SI numbers only")
    a = np.asarray(value)
    if a.dtype.kind not in "iuf":
        raise ValueError(f"permeability{where} must be a real scalar or a (2, 2) array in m^2")
    a = a.astype(float)
    if a.shape == ():
        if not np.isfinite(a) or not a > 0:
            raise ValueError(f"permeability{where} must be a finite scalar > 0 m^2")
        return float(a) * np.eye(2)
    if a.shape != (2, 2) or not np.all(np.isfinite(a)):
        raise ValueError(f"permeability{where} must be a finite scalar or a (2, 2) array in m^2")
    if abs(a[0, 1] - a[1, 0]) > 1e-12 * np.max(np.abs(a)):
        raise ValueError(f"permeability{where} must be symmetric")
    a = (a + a.T) / 2
    if not np.all(np.linalg.eigvalsh(a) > 0):
        raise ValueError(f"permeability{where} must be positive definite")
    return a


def mobility(mesh, permeability, dynamic_viscosity):
    """(M, 2, 2) kappa/mu per triangle."""
    if isinstance(permeability, Mapping):
        regions, names = _regions(mesh, permeability, "permeability")
        table = np.stack([_tensor(permeability[n], f" in region {n!r}") for n in names])
        kappa = table[regions]
    else:
        kappa = np.broadcast_to(_tensor(permeability, ""), (len(mesh.triangles), 2, 2)).copy()
    mu = per_triangle(mesh, dynamic_viscosity, "dynamic_viscosity", positive=True)
    return kappa / mu[:, None, None]


def gravity(mesh, fluid_mass_density, gravitational_acceleration):
    """(M, 2) rho_f g per triangle, or None."""
    if (fluid_mass_density is None) != (gravitational_acceleration is None):
        raise ValueError("give fluid_mass_density and gravitational_acceleration together, or neither")
    if fluid_mass_density is None:
        return None
    rho = per_triangle(mesh, fluid_mass_density, "fluid_mass_density", lower=0.0)
    g = np.asarray(gravitational_acceleration)
    if g.dtype.kind not in "iuf" or g.shape != (2,) or not np.all(np.isfinite(g)):
        raise ValueError("gravitational_acceleration must be a finite (2,) vector in m/s^2")
    return rho[:, None] * g.astype(float)[None, :]


# -- scalar spaces ----------------------------------------------------------------------------------------------

class Scalar:
    """The P1 or P2 scalar space of a mesh with its quadrature: ``cells`` (T, nloc), ``size``, ``points``
    (size, 2) dof coordinates, ``values`` (Q, nloc) basis values, ``gradients`` (T, Q, nloc, 2), ``wq`` (T, Q)
    weights times area, ``quadrature`` (T, Q, 2) physical points; ``space`` the P2 space (always built: the
    Taylor-Hood displacement and P2 pressure use it)."""

    def __init__(self, mesh, order, space=None):
        self.order = order
        self.space = p2.space(mesh) if space is None else space
        grad, area, bary, weights, points = p2.affine_geometry(mesh)
        self.grad, self.area, self.bary = grad, area, bary
        self.wq = area[:, None] * weights[None, :]
        self.quadrature = points
        nodes = np.asarray(mesh.nodes, dtype=float)
        if order == 1:
            self.cells = np.asarray(mesh.triangles, dtype=int)
            self.size = len(nodes)
            self.points = nodes
            self.values = bary
            self.gradients = np.broadcast_to(grad[:, None], (len(grad), len(weights), 3, 2))
        else:
            self.cells = self.space.cells
            self.size = self.space.size
            self.points = np.concatenate([nodes, nodes[self.space.edges].mean(axis=1)])
            self.values = p2.basis(bary)
            self.gradients = p2.basis_gradients(grad, bary)

    def scatter(self, local, out=None):
        """Sum local (T, nloc) contributions into a (size,) vector."""
        out = np.zeros(self.size) if out is None else out
        np.add.at(out, self.cells, local)
        return out

    def centroid_gradient(self, values):
        """(T, 2) gradient of the field at each triangle's centroid."""
        centre = np.full((1, 3), 1 / 3)
        if self.order == 1:
            g = np.broadcast_to(self.grad, self.grad.shape)
        else:
            g = p2.basis_gradients(self.grad, centre)[:, 0]
        return np.einsum("tid,ti->td", g, np.asarray(values)[self.cells])

    def evaluate(self, values):
        """(T, Q) field values at the quadrature points."""
        return np.einsum("qi,ti->tq", self.values, np.asarray(values)[self.cells])


def assemble(rows, cols, local, shape):
    import scipy.sparse as sp
    r = np.repeat(rows[:, :, None], cols.shape[1], axis=2)
    c = np.repeat(cols[:, None, :], rows.shape[1], axis=1)
    return sp.csr_matrix((local.ravel(), (r.ravel(), c.ravel())), shape=shape)


def diffusion(scalar, mob):
    """H = int grad w . (kappa/mu) grad p. Each element matrix gets its diagonal as minus the sum of its
    off-diagonal entries: the rows then sum to zero exactly (constants are in the kernel of H, as in exact
    arithmetic), so the absolute pressure level does not enter the fluxes and reactions through rounding."""
    local = np.einsum("tq,tqid,tde,tqje->tij", scalar.wq, scalar.gradients, mob, scalar.gradients)
    idx = np.arange(local.shape[1])
    local[:, idx, idx] = 0.0
    local[:, idx, idx] = -local.sum(axis=2)
    H = assemble(scalar.cells, scalar.cells, local, (scalar.size, scalar.size))
    off = ~np.eye(local.shape[1], dtype=bool)                   # for level_free_product: i, j, H_ij with i != j
    i, j = np.nonzero(off)
    H.differences = (local[:, i, j].ravel(), scalar.cells[:, i].ravel(), scalar.cells[:, j].ravel(),
                     dd.Gather(scalar.cells[:, i].ravel(), scalar.size))
    return H


def level_free_product(H, p):
    """H p of a double-double pair p (galerkin._double_double) from the element matrices in difference form,
    sum_j H_ij (p_j - p_i): the rows of H sum to zero, so this is H p without the absolute level of p entering
    through the rounding of the assembled row sums (which matters for the reactions of a field held near a large
    constant level)."""
    values, i, j, gather = H.differences
    hi, lo = dd.add((p[0][j], p[1][j]), (-p[0][i], -p[1][i]))
    q, e = dd.two_product(values, hi)
    return gather.sum((q, e + values * lo))


def mass(scalar, coefficient):
    """int c w p with c per triangle (M,)."""
    local = np.einsum("t,tq,qi,qj->tij", coefficient, scalar.wq, scalar.values, scalar.values)
    return assemble(scalar.cells, scalar.cells, local, (scalar.size, scalar.size))


def gravity_load(scalar, mob, rho_g):
    """int grad w . (kappa/mu) rho_f g (the gravity part of the flux, on the right-hand side)."""
    if rho_g is None:
        return np.zeros(scalar.size)
    flux = np.einsum("tde,te->td", mob, rho_g)
    local = np.einsum("tq,tqid,td->ti", scalar.wq, scalar.gradients, flux)
    return scalar.scatter(local)


# -- boundary ---------------------------------------------------------------------------------------------------

class Boundary:
    """Exterior edges of a mesh, and the edges of each tag of mesh.boundary_edges with their outward normals."""

    def __init__(self, mesh, space):
        tri = np.asarray(mesh.triangles, dtype=int)
        self.nodes = np.asarray(mesh.nodes, dtype=float)
        self.space = space
        third = {}
        count = {}
        for t in tri:
            for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
                key = (min(t[i], t[j]), max(t[i], t[j]))
                count[key] = count.get(key, 0) + 1
                third[key] = t[k]
        self.exterior = {key: third[key] for key, c in count.items() if c == 1}
        self.tags = {}
        for tag, edges in mesh.boundary_edges.items():
            rows = np.asarray(edges, dtype=int).reshape(-1, 2)
            for a, b in rows.tolist():
                if (min(a, b), max(a, b)) not in self.exterior:
                    raise ValueError(f"boundary_edges tag {tag!r} holds an edge ({a}, {b}) that is not exterior")
            self.tags[tag] = rows

    def edges(self, tag, name):
        if tag not in self.tags:
            raise ValueError(f"{name} tag {tag!r} is not a tag of mesh.boundary_edges")
        if not len(self.tags[tag]):
            raise ValueError(f"{name} tag {tag!r} holds no edge")
        return self.tags[tag]

    def normal(self, a, b):
        pa, pb = self.nodes[a], self.nodes[b]
        d = pb - pa
        n = np.array([d[1], -d[0]]) / np.linalg.norm(d)
        c = self.nodes[self.exterior[(min(a, b), max(a, b))]]
        return n if np.dot(c - pa, n) < 0 else -n

    def dofs(self, tag, name, order):
        """Sorted dofs on a tag's edges: nodes, and with order 2 the edge midpoints."""
        rows = self.edges(tag, name)
        dofs = set(rows.ravel().tolist())
        if order == 2:
            dofs |= {self.space.edge_dof[(min(a, b), max(a, b))] for a, b in rows.tolist()}
        return sorted(dofs)

    def edge_rule(self, tag, name):
        """(E, G, 2) Gauss points, (E, G) weights times length, (E, 2) normals, (E, 3) dofs (a, b, midpoint)."""
        rows = self.edges(tag, name)
        pa, pb = self.nodes[rows[:, 0]], self.nodes[rows[:, 1]]
        length = np.linalg.norm(pb - pa, axis=1)
        s = LEGENDRE_POINTS
        points = pa[:, None, :] + s[None, :, None] * (pb - pa)[:, None, :]
        weights = length[:, None] * LEGENDRE_WEIGHTS[None, :]
        normals = np.array([self.normal(a, b) for a, b in rows.tolist()])
        mids = np.array([self.space.edge_dof[(min(a, b), max(a, b))] for a, b in rows.tolist()], dtype=int)
        return points, weights, normals, np.column_stack([rows, mids])


def edge_shapes(order):
    """(G, nloc) edge shape functions at the Gauss points: (a, b) for P1, (a, b, midpoint) for P2."""
    s = LEGENDRE_POINTS
    if order == 1:
        return np.column_stack([1 - s, s])
    return np.column_stack([(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)])


# -- data -------------------------------------------------------------------------------------------------------

def _required_positionals(fn):
    try:
        params = inspect.signature(fn).parameters.values()
    except (TypeError, ValueError):
        return None
    return sum(1 for p in params if p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD) and p.default is p.empty)


def sampler(value, name, shape, kinds, transient):
    """A function (points (Q, 2), normals (Q, 2) or None, t) -> values ``shape`` per point.

    A constant, or a callback: with ``transient`` the forms (t) -> constant, (points, t) for values and
    (points, normals, t) for boundary data (``kinds`` "value" or "boundary"); without it (points) or
    (points, normals). Callback results are checked once per call."""
    tail = () if shape == () else shape

    def constant(v):
        a = np.asarray(v)
        if isinstance(v, (str, bytes)) or a.dtype.kind not in "iuf" or a.shape != tail or not np.all(np.isfinite(a)):
            what = "a finite real scalar" if tail == () else f"a finite real {tail} vector"
            raise ValueError(f"{name} must be {what} or a callback")
        return a.astype(float)

    if not callable(value):
        c = constant(value)
        return lambda points, normals, t: np.broadcast_to(c, (len(points), *tail))
    count = _required_positionals(value)
    spatial = 1 if kinds == "value" else 2
    forms = {spatial + 1: "space-time", 1: "time"} if transient else {spatial: "space"}
    if count not in forms:
        want = " or ".join(f"{n} positional parameters" for n in sorted(forms))
        raise ValueError(f"a {name} callback must take {want}")
    form = forms[count]

    def checked(raw, n):
        numpy_only(raw, name, "galerkin's porous solvers")
        a = np.asarray(raw)
        if form == "time":
            return np.broadcast_to(constant(raw), (n, *tail))
        if a.dtype.kind not in "iuf" or a.shape != (n, *tail) or not np.all(np.isfinite(a)):
            raise ValueError(f"a {name} callback must return a finite real {(n, *tail)} array")
        return a.astype(float)

    def call(points, normals, t):
        args = [readonly_copy(points)]
        if kinds == "boundary":
            args.append(readonly_copy(normals))
        if form == "time":
            return checked(value(t), len(points))
        if form == "space-time":
            args.append(t)
        return checked(value(*args), len(points))
    return call


class Rows:
    """Prescribed rows of one field: {row: (sampler, point)} and the tags prescribing each row."""

    def __init__(self):
        self.entries = {}         # row -> (sampler, point index or coordinates, source)
        self.tags = {}            # row -> [tags]

    def put(self, row, value_fn, point, source, tag):
        if row in self.entries and self.entries[row][2] != source:
            other = self.entries[row]
            self.entries[row] = (_agree(other, (value_fn, point, source)), point, f"{other[2]} and {source}")
        else:
            self.entries.setdefault(row, (value_fn, point, source))
        if tag is not None:
            self.tags.setdefault(row, []).append(tag)

    def values(self, t):
        """{row: value at time t}."""
        out = {}
        for row, (fn, point, _source) in self.entries.items():
            out[row] = float(fn(point[None, :], None, t)[0])
        return out


def _agree(first, second):
    """A row named by two sources: they must give the same value at every time (checked when sampled)."""
    f1, p1, s1 = first
    f2, p2_, s2 = second

    def both(points, normals, t):
        a, b = f1(points, normals, t), f2(points, normals, t)
        a_, b_ = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
        if not np.all(np.abs(a_ - b_) <= 1e-12 * np.maximum(np.abs(a_), np.abs(b_))):   # relative; 0 equals only 0
            raise ValueError(f"a dof is given two different prescribed values: {float(a[0])!r} from {s1} and "
                             f"{float(b[0])!r} from {s2}")
        return a
    return both


def share(residual, rows):
    """{tag: sum of the residual over its rows, each row shared equally among the tags prescribing it}."""
    out = {}
    for row, tags in rows.tags.items():
        part = residual[row] / len(tags)
        for tag in tags:
            out[tag] = out.get(tag, 0.0) + part
    return out


# -- time -------------------------------------------------------------------------------------------------------

def time_grid(time, scheme):
    """(instants, nominal step or None). BDF2 needs a uniform grid. On one whose steps differ by rounding beyond
    UNIFORM_GRID the nominal step is given: it keys the factors, so that their number does not grow with the grid."""
    t = np.asarray(time)
    if isinstance(time, (str, bytes)) or t.dtype.kind not in "iuf" or t.ndim != 1 or len(t) < 2:
        raise ValueError("time must be a 1D array of at least two instants in s")
    t = t.astype(float)
    if not np.all(np.isfinite(t)) or t[0] < 0 or not np.all(np.diff(t) > 0):
        raise ValueError("time must be finite, nonnegative and increasing")
    if scheme not in SCHEMES:
        raise ValueError(f"time_integration must be one of {SCHEMES}")
    if scheme == "bdf2":
        steps = np.diff(t)
        if np.ptp(steps) > UNIFORM_GRID * np.max(steps):
            return t, uniform_step(t, " for time_integration='bdf2'; use 'backward_euler' for a graded grid")
    return t, None


def step_key(dt, a0):
    """The factor-cache key of a step: dt to 13 significant digits (relative, so steps of any size are told
    apart, and the rounding spread of a uniform grid shares one factor) and a0."""
    return (float(f"{dt:.13g}"), a0)


def coefficients(scheme, step):
    """(a0, a1, a2) of step ``step`` (1-based): BE (1, -1, 0); BDF2 (3/2, -2, 1/2) from the second step."""
    if scheme == "bdf2" and step >= 2:
        return 1.5, -2.0, 0.5
    return 1.0, -1.0, 0.0


# -- solve ------------------------------------------------------------------------------------------------------

def constrained_solve(A, rhs, fixed, cache, key, what, apply=None, pressure=None):
    """x with x[row] = value for {row: value} in ``fixed`` and A x = rhs on the other rows; the full residual
    r = A x - rhs (the reactions on the fixed rows). ``rhs`` is an array or a double-double pair: a right-hand side
    that holds a product (a storage term of the last step) must be a pair, or its rounding enters r. The free block is equilibrated symmetrically by
    1/sqrt(|diagonal|) (rows of very different units, as displacement and pressure rows, then carry comparable
    rounding) and factored once per ``key``. The solve is refined with residuals in double-double arithmetic
    (galerkin._double_double: the same bits on every platform) from ``apply`` (a pair x -> the pair A x; by default
    the stored A), and the returned residual is the same product: with the level-free diffusion product the
    absolute pressure level does not enter. ``pressure``: (first pressure row, mask of the pressures to judge, their
    coordinates); a pressure that the refinement leaves off by more than ``PRESSURE_ERROR`` is refused."""
    from scipy.sparse.linalg import splu
    import scipy.sparse as sp
    n = A.shape[0]
    rhs = rhs if isinstance(rhs, tuple) else (rhs, np.zeros_like(rhs))
    minus_rhs = -rhs[0], -rhs[1]
    rows = np.array(sorted(fixed), dtype=int)
    values = np.array([fixed[r] for r in rows], dtype=float)
    free = np.setdiff1d(np.arange(n), rows)
    if key not in cache:
        block = A[free][:, free].tocsc()
        d = np.abs(block.diagonal())
        scale = np.where(d > 0, 1.0 / np.sqrt(np.where(d > 0, d, 1.0)), 1.0)
        Ds = sp.diags(scale)
        try:
            lu = splu((Ds @ block @ Ds).tocsc())
        except RuntimeError as exc:
            raise ValueError(f"{what}: the system is singular ({exc}); prescribe a value where the field has "
                             "no other anchor") from exc
        cache[key] = (lu, scale, dd.Product(A) if apply is None else None)
    lu, scale, stored = cache[key]
    product = stored if apply is None else apply
    x = np.zeros(n), np.zeros(n)
    x[0][rows] = values
    step = np.zeros(len(free))
    for _ in range(4):                       # the first pass is the plain solve; then refinement
        r = dd.add(product(x), minus_rhs)
        before, step = step, scale * lu.solve(scale * r[0][free])
        x[0][free], x[1][free] = dd.add((x[0][free], x[1][free]), (-step, 0.0))
    r = dd.add(product(x), minus_rhs)
    xf = x[0]
    size = np.abs(A) @ np.abs(xf) + np.abs(rhs[0])
    rf = r[0]
    if not np.all(np.isfinite(xf)) or (len(free) and np.any(np.abs(rf[free]) > RESIDUAL_TOLERANCE * np.maximum(
            size[free], 1e-300 + 1e-12 * float(np.max(size[free]))))):
        raise ValueError(f"{what}: the system is singular or ill-conditioned (row residual above "
                         f"{RESIDUAL_TOLERANCE:g} of its terms); prescribe a value where the field has no other anchor")
    if pressure is not None:
        start, judged, points = pressure
        inside = free >= start
        inside[inside] = judged[free[inside] - start]
        size = float(np.max(np.abs(xf[start:]), initial=0.0))
        largest = float(np.max(np.abs(xf[free]) / scale, initial=0.0))        # of all unknowns, in the units of the solve
        off = _left_over(before[inside], step[inside], PAIR_ROUNDING * largest * scale[inside])
        if len(off) and np.max(off) > PRESSURE_ERROR * size:
            worst = int(np.argmax(off))
            px, py = points[free[inside][worst] - start]
            raise ValueError(f"{what}: the pressure about x = {px:.6g} m, y = {py:.6g} m is lost in rounding: it is off by about "
                             f"{off[worst] / size:.1g} of the largest pressure. What lies there is nearly cut off from every "
                             "prescribed pressure: compare the permeabilities of the regions, or prescribe a pressure there")
    return xf, rf


def _left_over(before, last, floor):
    """The error that the refinement leaves, per unknown, from its last two steps: the rest of a geometric series.

    Where a layer of next to no permeability cuts a region off, the factorization has lost the level of its pressure, and
    the steps shrink slowly or not at all. floor: a last step below it is the rounding of the pairs."""
    a, b = np.abs(before), np.abs(last)
    with np.errstate(divide="ignore", invalid="ignore"):
        rest = np.where(b < a, b * b / np.abs(before - last), np.inf)
    return np.where(b > floor, rest, 0.0)
