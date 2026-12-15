# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases shared by the galerkin.conjugate_heat3d tests: meshes, exact and series solutions, averages."""
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

PI = np.pi


def dof_coordinates(mesh, order):
    return mesh.nodes.copy() if order == 1 else np.array(QuadraticMesh3D(mesh).nodes)


def balance_terms(result):
    """The two heat-rate identities as (difference, scale), the scale the per-dof absolute sums."""
    def total(a):
        return 0.0 if a is None else float(np.sum(a))

    def size(a):
        return 0.0 if a is None else float(np.sum(np.abs(a)))

    names = ("generated_heat_rate", "reaction_heat_rate", "outward_prescribed_heat_rate",
             "outward_convective_heat_rate", "advective_heat_rate")
    first = (total(result.generated_heat_rate) + total(result.reaction_heat_rate)
             - total(result.outward_prescribed_heat_rate) - total(result.outward_convective_heat_rate)
             - total(result.advective_heat_rate))
    parts = (result.exterior_enthalpy_outflow, result.velocity_divergence_heat_rate, result.interior_jump_heat_rate)
    second = total(result.advective_heat_rate) - sum(parts)
    return ((first, sum(size(getattr(result, n)) for n in names)),
            (second, size(result.advective_heat_rate) + sum(abs(x) for x in parts)))


def balance_ok(result, bound=1e-10):
    (a, sa), (b, sb) = balance_terms(result)
    return abs(a) <= bound * sa and abs(b) <= bound * sb


def shifted(mesh, offset):
    """A copy of a Mesh3D with its nodes moved by ``offset``."""
    return Mesh3D(mesh.nodes + np.asarray(offset, dtype=float), mesh.tets, regions=mesh.regions,
                  region_names=mesh.region_names, tagged_faces=dict(mesh.tagged_faces))


def mapped(mesh, xs, ys, zs):
    """box_mesh(1, 1, 1, nx, ny, nz) with its grid lines moved to the coordinates xs, ys, zs."""
    nodes = mesh.nodes.copy()
    for axis, lines in enumerate((xs, ys, zs)):
        index = np.rint(nodes[:, axis] * (len(lines) - 1)).astype(int)
        nodes[:, axis] = np.asarray(lines)[index]
    return Mesh3D(nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names,
                  tagged_faces=dict(mesh.tagged_faces))


def with_regions(mesh, solid, names=("solid", "fluid")):
    """The mesh with regions from a predicate on tetrahedron centroids: ``solid(centroids)`` True -> names[0]."""
    centroids = mesh.nodes[mesh.tets].mean(axis=1)
    regions = np.where(solid(centroids), 0, 1)
    return Mesh3D(mesh.nodes, mesh.tets, regions=regions, region_names=list(names),
                  tagged_faces=dict(mesh.tagged_faces))


def retag(mesh, tags):
    """The mesh with its exterior faces tagged by ``tags``: {name: predicate on face centroids (F, 3) -> bool}.

    Each exterior face takes the first tag whose predicate holds; faces matching none are tagged "other" (the mesh
    contract wants every exterior face tagged)."""
    faces = mesh.outward_boundary_faces()
    centroids = mesh.nodes[faces].mean(axis=1)
    taken = np.zeros(len(faces), dtype=bool)
    out = {}
    for name, test in tags.items():
        hit = test(centroids) & ~taken
        taken |= hit
        if hit.any():
            out[name] = faces[hit]
    if not taken.all():
        out["other"] = faces[~taken]
    return Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names, tagged_faces=out)


def split_held(mesh, held_tags):
    """Rule R (registered): split every tetrahedron whose four vertices lie on faces of ``held_tags`` into four at
    its centroid. Faces are unchanged, so tags and conformity are kept."""
    held = np.zeros(mesh.num_nodes, dtype=bool)
    for tag in held_tags:
        held[np.unique(mesh.tagged_faces[tag])] = True
    bad = held[mesh.tets].all(axis=1)
    if not bad.any():
        return mesh
    centroids = mesh.nodes[mesh.tets[bad]].mean(axis=1)
    new_ids = mesh.num_nodes + np.arange(len(centroids))
    pieces = []
    for t, c in zip(mesh.tets[bad], new_ids):
        a, b, d, e = t
        pieces += [[c, b, d, e], [a, c, d, e], [a, b, c, e], [a, b, d, c]]
    tets = np.concatenate([mesh.tets[~bad], np.array(pieces)])
    regions = None if mesh.regions is None else np.concatenate([mesh.regions[~bad], np.repeat(mesh.regions[bad], 4)])
    return Mesh3D(np.vstack([mesh.nodes, centroids]), tets, regions=regions, region_names=mesh.region_names,
                  tagged_faces=dict(mesh.tagged_faces))


# -- V1 manufactured -----------------------------------------------------------------------------

def manufactured(U):
    def velocity(p):
        x, y, z = p[:, 0], p[:, 1], p[:, 2]
        return U * np.column_stack([np.sin(PI * x) * np.cos(PI * y),
                                    -np.cos(PI * x) * np.sin(PI * y) + np.sin(PI * y) * np.cos(PI * z),
                                    -np.cos(PI * y) * np.sin(PI * z)])

    def T(p):
        x, y, z = p[..., 0], p[..., 1], p[..., 2]
        return 1 + np.sin(2 * PI * x) * np.sin(PI * y) * np.sin(PI * z) + x * y * z

    def grad(p):
        x, y, z = p[..., 0], p[..., 1], p[..., 2]
        s = np.sin
        c = np.cos
        return np.stack([2 * PI * c(2 * PI * x) * s(PI * y) * s(PI * z) + y * z,
                         PI * s(2 * PI * x) * c(PI * y) * s(PI * z) + x * z,
                         PI * s(2 * PI * x) * s(PI * y) * c(PI * z) + x * y], axis=-1)

    def Q(p):
        x, y, z = p[:, 0], p[:, 1], p[:, 2]
        lap = -6 * PI**2 * np.sin(2 * PI * x) * np.sin(PI * y) * np.sin(PI * z)
        return np.sum(velocity(p) * grad(p), axis=1) - lap

    return velocity, T, grad, Q


def field_errors(mesh, result, T, grad):
    """L2 and H1-seminorm errors by the collapsed 5x5x5 rule."""
    from galerkin import _stokes3d_common as common
    from galerkin import _stokes3d_adapter as adapter
    linear = QuadraticMesh3D(mesh).linear_mesh
    g, vol = adapter.geometry(linear)
    bary, w = common.VOLUME_POINTS, common.VOLUME_WEIGHTS
    points = np.einsum("qa,tad->tqd", bary, linear.nodes[linear.tets])
    if result.element_order == 1:
        local = result.temperature[linear.tets]
        value = np.einsum("qa,ta->tq", bary, local)
        gradient = np.einsum("tad,ta->td", g, local)[:, None, :]
    else:
        quad = QuadraticMesh3D(mesh)
        local = result.temperature[quad.tets]
        values, deriv = adapter.tet10_basis(bary)
        value = np.einsum("qn,tn->tq", values, local)
        gradient = np.einsum("qnk,tkd,tn->tqd", deriv, g, local)
    weight = 6 * vol[:, None] * w[None, :]
    l2 = np.sqrt(np.sum(weight * (value - T(points))**2))
    h1 = np.sqrt(np.sum(weight * np.sum((gradient - grad(points))**2, axis=-1)))
    return l2, h1


def boundary_dofs(points, lo, hi):
    tol = 1e-12 * max(np.subtract(hi, lo))
    on = np.zeros(len(points), dtype=bool)
    for axis in range(3):
        on |= (np.abs(points[:, axis] - lo[axis]) < tol) | (np.abs(points[:, axis] - hi[axis]) < tol)
    return np.flatnonzero(on)


# -- plane averages (the trace of the FE field on a grid plane x = x0) ---------------------------

def _plane_faces(mesh, x0):
    tol = 1e-12 * np.ptp(mesh.nodes[:, 0])
    faces = mesh.tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3)
    on = (np.abs(mesh.nodes[faces][:, :, 0] - x0) < tol).all(axis=1)
    return np.unique(np.sort(faces[on], axis=1), axis=0)


def plane_average(mesh, result, x0, weight=None):
    """int weight T dA / int weight dA over the grid plane x = x0 (6x6 collapsed rule per triangle)."""
    from galerkin import _stokes3d_common as common
    faces = _plane_faces(mesh, x0)
    fpts, fwts = common.FACE_POINTS, common.FACE_WEIGHTS
    x = mesh.nodes[faces]
    area2 = np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1)
    points = np.einsum("qa,fad->fqd", fpts, x)
    if result.element_order == 1:
        T = np.einsum("qa,fa->fq", fpts, result.temperature[faces])
    else:
        lifted = QuadraticMesh3D(mesh).lift_faces(faces)
        T = np.einsum("qn,fn->fq", common.tri6_basis(fpts), result.temperature[lifted])
    wq = area2[:, None] * fwts[None, :]
    if weight is not None:
        wq = wq * weight(points.reshape(-1, 3)).reshape(wq.shape)
    return float(np.sum(wq * T) / np.sum(wq))


def perimeter_average(mesh, result, x0, walls):
    """The mean of T over the edges of the plane x = x0 that lie on a wall line (64-point Gauss).

    ``walls`` is a list of predicates on node coordinates, one per straight wall; an edge counts when both its
    endpoints satisfy the same predicate (an edge joining two different walls crosses the interior)."""
    faces = _plane_faces(mesh, x0)
    edges = np.unique(np.sort(faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
    keep = np.zeros(len(edges), dtype=bool)
    for wall in walls:
        on = wall(mesh.nodes)
        keep |= on[edges].all(axis=1)
    edges = edges[keep]
    s, w = np.polynomial.legendre.leggauss(64)
    s, w = (s + 1) / 2, w / 2
    quad = QuadraticMesh3D(mesh) if result.element_order == 2 else None
    n = mesh.num_nodes
    num = den = 0.0
    for a, b in edges:
        length = np.linalg.norm(mesh.nodes[b] - mesh.nodes[a])
        if quad is None:
            T = (1 - s) * result.temperature[a] + s * result.temperature[b]
        else:
            mid = n + int(np.flatnonzero((quad.edges[:, 0] == min(a, b)) & (quad.edges[:, 1] == max(a, b)))[0])
            T = ((1 - s) * (1 - 2 * s) * result.temperature[a] + s * (2 * s - 1) * result.temperature[b]
                 + 4 * s * (1 - s) * result.temperature[mid])
        num += length * np.sum(w * T)
        den += length
    return num / den


# -- V2a/V2b parallel-plate slab with uniform wall flux -------------------------------------------

PLATES = dict(b=1e-3, L=10e-3, w=1e-3, s=0.5e-3, k=0.6, rho_c=4.18e6, U_m=0.01, q=1e4, k_s=200.0, T0=300.0)
NUSSELT_UNIFORM_FLUX = 140.0 / 17.0


def plate_velocity(p):
    b, U = PLATES["b"], PLATES["U_m"]
    y = p[:, 1]
    u = np.where(np.abs(y) <= b, 1.5 * U * (1 - (y / b)**2), 0.0)
    return np.column_stack([u, 0 * u, 0 * u])


def plate_temperature(p, conjugate=False):
    b, k, q, T0 = PLATES["b"], PLATES["k"], PLATES["q"], PLATES["T0"]
    C = q / (PLATES["rho_c"] * PLATES["U_m"] * b)
    y = p[:, 1]
    yy = np.clip(y, -b, b)
    T = T0 + C * p[:, 0] + 1.5 * q / (k * b) * (yy**2 / 2 - yy**4 / (12 * b**2))
    if conjugate:
        T = T + np.where(np.abs(y) > b, q / PLATES["k_s"] * (np.abs(y) - b), 0.0)
    return T


def plate_mesh(n, conjugate=False):
    """V2a: box (4n, n, 1) over x in [0, L], y in [-b, b], z in [0, w]; V2b adds n/4 rows of solid each side."""
    b, s, L, w = PLATES["b"], PLATES["s"], PLATES["L"], PLATES["w"]
    if not conjugate:
        ys = np.linspace(-b, b, n + 1)
    else:
        ns = max(n // 4, 1)
        ys = np.concatenate([np.linspace(-b - s, -b, ns + 1), np.linspace(-b, b, n + 1)[1:],
                             np.linspace(b, b + s, ns + 1)[1:]])
    base = box_mesh(1.0, 1.0, 1.0, 4 * n, len(ys) - 1, 1)
    mesh = mapped(base, np.linspace(0, L, 4 * n + 1), ys, np.linspace(0, w, 2))
    if conjugate:
        mesh = with_regions(mesh, lambda c: np.abs(c[:, 1]) > b)
    top, bottom = ys[-1], ys[0]
    tol = 1e-9 * L
    tags = {"inlet": lambda c: np.abs(c[:, 0]) < tol,
            "outlet_solid": lambda c: (np.abs(c[:, 0] - L) < tol) & (np.abs(c[:, 1]) > b),
            "outlet": lambda c: np.abs(c[:, 0] - L) < tol,
            "bottom": lambda c: np.abs(c[:, 1] - bottom) < tol, "top": lambda c: np.abs(c[:, 1] - top) < tol}
    return retag(mesh, tags)


# -- V2c Graetz (isothermal walls, no axial conduction) ------------------------------------------

def graetz_bulk(x_star, N=64, modes=40):
    """theta_b(x*) of the parallel-plate Graetz problem (parabolic flow, uniform inlet, isothermal walls, no
    axial conduction), x* = x / (D_h Pe), D_h = 4 b. Chebyshev collocation in xi = y/b on N + 1 points.

    In xi and X = x alpha / (U_m b^2) = 16 x*: 1.5 (1 - xi^2) theta_X = theta_xixi, theta(+-1) = 0."""
    from numpy.polynomial import chebyshev as C
    k = np.arange(N + 1)
    xi = np.cos(PI * k / N)
    c = np.ones(N + 1)
    c[0] = c[-1] = 2
    c = c * (-1)**k
    X = np.tile(xi, (N + 1, 1)).T
    D = np.outer(c, 1 / c) / (X - X.T + np.eye(N + 1))
    D = D - np.diag(D.sum(axis=1))
    D2 = (D @ D)[1:-1, 1:-1]
    u = 1.5 * (1 - xi[1:-1]**2)
    beta, vec = np.linalg.eig(np.linalg.solve(np.diag(u), -D2))
    order = np.argsort(beta.real)
    beta, vec = beta.real[order][:modes], vec.real[:, order][:, :modes]
    phi = np.zeros((N + 1, modes))
    phi[1:-1] = vec

    def integral(values):
        coef = C.chebfit(xi, values, N)
        anti = C.chebint(coef)
        return C.chebval(1.0, anti) - C.chebval(-1.0, anti)

    U = 1.5 * (1 - xi**2)
    flow = integral(U)
    weights = np.array([integral(U * phi[:, n]) for n in range(modes)])
    norms = np.array([integral(U * phi[:, n]**2) for n in range(modes)])
    coeff = weights / norms
    X_ = 16 * np.asarray(x_star, dtype=float)
    return np.sum(coeff[:, None] * weights[:, None] * np.exp(-np.outer(beta, X_)), axis=0) / flow, 4 * beta[0]


GRAETZ = dict(b=1e-3, w=0.5e-3, k=0.6, rho_c=4.18e6, peclet=1000.0, x_end=0.06)


def graetz_mean_speed():
    g = GRAETZ
    return g["peclet"] * g["k"] / (g["rho_c"] * 4 * g["b"])


def graetz_length():
    return GRAETZ["x_end"] * 4 * GRAETZ["b"] * GRAETZ["peclet"]


def graetz_velocity(p):
    u = 1.5 * graetz_mean_speed() * (1 - (p[:, 1] / GRAETZ["b"])**2)
    return np.column_stack([u, 0 * u, 0 * u])


def graetz_mesh(nx, ny):
    b, w, L = GRAETZ["b"], GRAETZ["w"], graetz_length()
    mesh = mapped(box_mesh(1.0, 1.0, 1.0, nx, ny, 1), np.linspace(0, L, nx + 1), np.linspace(-b, b, ny + 1),
                  np.linspace(0, w, 2))
    tol = 1e-9 * L
    return retag(mesh, {"inlet": lambda c: np.abs(c[:, 0]) < tol, "outlet": lambda c: np.abs(c[:, 0] - L) < tol,
                        "walls": lambda c: np.abs(np.abs(c[:, 1]) - b) < 1e-9 * b})


# -- V2d-V2f square duct -------------------------------------------------------------------------

DUCT = dict(a=1e-3, L=4e-3, k=0.6, rho_c=4.18e6, q=1e4, peclet=10.0, T0=300.0, s=0.25e-3, k_s=6e3)
NUSSELT_H2 = 3.091
NUSSELT_H1 = 3.608


def duct_shape(y, z, a, terms=200):
    """The fully developed laminar profile in the square [0, a]^2, unit mean: the single series of the solution of
    lap w = -1, w = sum_{m odd} m^-3 [1 - cosh(m pi (z - a/2) / a) / cosh(m pi / 2)] sin(m pi y / a)."""
    y, z = np.asarray(y, dtype=float), np.asarray(z, dtype=float)
    t = np.abs(z / a - 0.5)
    total = np.zeros(np.broadcast(y, z).shape)
    mean = 0.0
    for m in range(1, 2 * terms, 2):
        ratio = np.exp(m * PI * (t - 0.5)) * (1 + np.exp(-2 * m * PI * t)) / (1 + np.exp(-m * PI))
        total += (1 - ratio) * np.sin(m * PI * y / a) / m**3
        mean += (2 / (m * PI)) * (1 - (2 / (m * PI)) * np.tanh(m * PI / 2)) / m**3
    on_wall = (y <= 0) | (y >= a) | (z <= 0) | (z >= a)
    return np.where(on_wall, 0.0, total / mean)


def duct_mean_speed():
    return DUCT["peclet"] * DUCT["k"] / (DUCT["rho_c"] * DUCT["a"])


def duct_velocity(p, origin=0.0):
    a = DUCT["a"]
    y, z = p[:, 1] - origin, p[:, 2] - origin
    inside = (y >= 0) & (y <= a) & (z >= 0) & (z <= a)
    u = np.where(inside, duct_mean_speed() * duct_shape(np.clip(y, 0, a), np.clip(z, 0, a), a), 0.0)
    return np.column_stack([u, 0 * u, 0 * u])


def duct_mesh(nx, n, conjugate=False):
    """The duct x in [0, L], cross-section [0, a]^2 (V2e: walls of thickness s around it, cross-section
    [-s, a + s]^2, solid outside [0, a]^2). Tags: inlet, outlet (fluid and solid parts), walls (outer)."""
    a, s, L = DUCT["a"], DUCT["s"], DUCT["L"]
    if not conjugate:
        lines = np.linspace(0, a, n + 1)
    else:
        ns = max(n // 4, 1)
        lines = np.concatenate([np.linspace(-s, 0, ns + 1), np.linspace(0, a, n + 1)[1:],
                                np.linspace(a, a + s, ns + 1)[1:]])
    mesh = mapped(box_mesh(1.0, 1.0, 1.0, nx, len(lines) - 1, len(lines) - 1), np.linspace(0, L, nx + 1),
                  lines, lines)
    lo, hi = lines[0], lines[-1]
    if conjugate:
        mesh = with_regions(mesh, lambda c: (c[:, 1] < 0) | (c[:, 1] > a) | (c[:, 2] < 0) | (c[:, 2] > a))
    tol = 1e-9 * L

    def fluid(c):
        return (c[:, 1] > 0) & (c[:, 1] < a) & (c[:, 2] > 0) & (c[:, 2] < a)

    return retag(mesh, {"inlet": lambda c: (np.abs(c[:, 0]) < tol) & fluid(c),
                        "inlet_solid": lambda c: np.abs(c[:, 0]) < tol,
                        "outlet": lambda c: (np.abs(c[:, 0] - L) < tol) & fluid(c),
                        "outlet_solid": lambda c: np.abs(c[:, 0] - L) < tol,
                        "walls": lambda c: (np.abs(c[:, 1] - lo) < tol) | (np.abs(c[:, 1] - hi) < tol)
                        | (np.abs(c[:, 2] - lo) < tol) | (np.abs(c[:, 2] - hi) < tol)})


def duct_gradient(conjugate=False):
    """The fully developed axial temperature gradient C = q P / (rho_c U_m A) of the uniform-flux duct; P is the
    perimeter the flux q enters through (the outer one, 4 (a + 2 s), with the walls of V2e)."""
    a = DUCT["a"]
    perimeter = 4 * (a + 2 * DUCT["s"]) if conjugate else 4 * a
    return DUCT["q"] * perimeter / (DUCT["rho_c"] * duct_mean_speed() * a * a)


def duct_nusselt(mesh, result, x0, conjugate=False):
    """q D_h / (k (mean wall temperature - bulk)) at x = x0 (D_h = a), on the fluid boundary [0, a]^2."""
    a = DUCT["a"]
    bulk = plane_average(mesh, result, x0, weight=lambda p: duct_velocity(p)[:, 0])
    tol = 1e-9 * a

    def line(axis, value):
        other = 2 if axis == 1 else 1
        return lambda p: (np.abs(p[:, axis] - value) < tol) & (p[:, other] > -tol) & (p[:, other] < a + tol)

    wall = perimeter_average(mesh, result, x0, [line(1, 0.0), line(1, a), line(2, 0.0), line(2, a)])
    q = DUCT["q"] if not conjugate else DUCT["q"] * (a + 2 * DUCT["s"]) / a   # the flux reaching the fluid wall
    return q * a / (DUCT["k"] * (wall - bulk))


# -- V6 heated chip in a duct --------------------------------------------------------------------

CHIP = dict(L=8e-3, H=2e-3, W=2e-3, x0=3e-3, x1=5e-3, height=0.5e-3, Q=1e9, k_chip=150.0, k=0.6, rho_c=4.18e6,
            rho=1000.0, mu=1e-3, reynolds=20.0, T_in=300.0)


def chip_mean_speed():
    return CHIP["reynolds"] * CHIP["mu"] / (CHIP["rho"] * CHIP["H"])


def chip_inflow(p):
    H = CHIP["H"]
    u = chip_mean_speed() * duct_shape(np.clip(p[:, 1], 0, H), np.clip(p[:, 2], 0, H), H)
    return np.column_stack([u, 0 * u, 0 * u])


def chip_mesh(level, cells=(16, 4, 4), height=None):
    """Cells (16, 4, 4) x 2^level over the duct; chip region where the centroid is in the chip block; tags inlet,
    outlet, walls (fluid exterior walls), chip_walls (the chip's exterior faces)."""
    n = 2**level
    L, H, W = CHIP["L"], CHIP["H"], CHIP["W"]
    top = CHIP["height"] if height is None else height
    nx, ny, nz = (c * n for c in cells)
    mesh = mapped(box_mesh(1.0, 1.0, 1.0, nx, ny, nz), np.linspace(0, L, nx + 1),
                  np.linspace(0, H, ny + 1), np.linspace(0, W, nz + 1))
    mesh = with_regions(mesh, lambda c: (c[:, 0] > CHIP["x0"]) & (c[:, 0] < CHIP["x1"]) & (c[:, 1] < top),
                        names=("chip", "fluid"))
    tol = 1e-9 * L
    return retag(mesh, {"inlet": lambda c: np.abs(c[:, 0]) < tol, "outlet": lambda c: np.abs(c[:, 0] - L) < tol,
                        "chip_walls": lambda c: (c[:, 0] > CHIP["x0"] - tol) & (c[:, 0] < CHIP["x1"] + tol)
                        & (c[:, 1] < top + tol),
                        "walls": lambda c: np.ones(len(c), dtype=bool)})


#: V6′ (registered after the V6 l = 2 flow was refused): chip 1 mm tall, cells (8, 2, 2) x 2^l
CHIP_PRIME = dict(cells=(8, 2, 2), height=1e-3)


def chip_meshes(level, prime=False):
    """(mesh, fluid sub-mesh, split count): the V6 mesh with rule R applied to the fluid tetrahedra whose four
    vertices lie on the fluid's inlet, walls or chip interface (the same tetrahedra split in the whole mesh, so the
    flow result's mesh stays a sub-mesh of it)."""
    from galerkin.conjugate_heat3d import region_submesh_3d
    mesh = chip_mesh(level, **CHIP_PRIME) if prime else chip_mesh(level)
    fluid = region_submesh_3d(mesh, ["fluid"])
    is_fluid = mesh.regions == mesh.region_names.index("fluid")
    used = np.unique(mesh.tets[is_fluid])
    held = np.zeros(mesh.num_nodes, dtype=bool)
    for tag in ("inlet", "walls", "interface"):
        held[used[np.unique(fluid.tagged_faces[tag])]] = True
    bad = is_fluid & held[mesh.tets].all(axis=1)
    centroids = mesh.nodes[mesh.tets[bad]].mean(axis=1)
    pieces = []
    for t, c in zip(mesh.tets[bad], mesh.num_nodes + np.arange(len(centroids))):
        a, b, d, e = t
        pieces += [[c, b, d, e], [a, c, d, e], [a, b, c, e], [a, b, d, c]]
    split = Mesh3D(np.vstack([mesh.nodes, centroids]),
                   np.concatenate([mesh.tets[~bad], np.array(pieces, dtype=int).reshape(-1, 4)]),
                   regions=np.concatenate([mesh.regions[~bad], np.repeat(mesh.regions[bad], 4)]),
                   region_names=mesh.region_names, tagged_faces=dict(mesh.tagged_faces))
    return split, region_submesh_3d(split, ["fluid"]), int(bad.sum())
