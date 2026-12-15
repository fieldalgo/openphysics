# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases shared by the galerkin.conjugate_heat tests: meshes, exact solutions and error measures."""
import numpy as np

from galerkin import _electrostatics_p2 as p2
from galerkin.mesh import Mesh, rectangle_mesh

PI = np.pi


def dof_coordinates(mesh, order):
    """(n, 2) coordinates of the temperature dofs: the nodes, then (P2) the edge midpoints."""
    if order == 1:
        return mesh.nodes.copy()
    space = p2.space(mesh)
    return np.concatenate([mesh.nodes, mesh.nodes[space.edges].mean(axis=1)])


def balance_terms(result):
    """The two balance identities of a ConjugateHeatResult, each as (difference, sum of absolute terms)."""
    def total(a):
        return 0.0 if a is None else float(np.sum(a))

    def size(a):
        return 0.0 if a is None else float(np.sum(np.abs(a)))

    first = (total(result.generated_heat_rate_per_depth) + total(result.reaction_heat_rate_per_depth)
             - total(result.outward_prescribed_heat_rate_per_depth)
             - total(result.outward_convective_heat_rate_per_depth) - total(result.advective_heat_rate_per_depth))
    first_scale = sum(size(getattr(result, name)) for name in (
        "generated_heat_rate_per_depth", "reaction_heat_rate_per_depth", "outward_prescribed_heat_rate_per_depth",
        "outward_convective_heat_rate_per_depth", "advective_heat_rate_per_depth"))
    parts = (result.exterior_enthalpy_outflow_per_depth, result.velocity_divergence_heat_rate_per_depth,
             result.interior_jump_heat_rate_per_depth)
    second = total(result.advective_heat_rate_per_depth) - sum(parts)
    second_scale = size(result.advective_heat_rate_per_depth) + sum(abs(x) for x in parts)
    return (first, first_scale), (second, second_scale)


# -- V1 manufactured solution -----------------------------------------------------------------

def manufactured(U):
    """(velocity, T, dT/dx, dT/dy, Q) of the V1 case with k = rho_c = 1."""
    def velocity(x, y):
        return U * np.stack([np.sin(PI * x) * np.cos(PI * y), -np.cos(PI * x) * np.sin(PI * y)], axis=-1)

    def T(x, y):
        return 1 + np.sin(2 * PI * x) * np.sin(PI * y) + x * y

    def Tx(x, y):
        return 2 * PI * np.cos(2 * PI * x) * np.sin(PI * y) + y

    def Ty(x, y):
        return PI * np.sin(2 * PI * x) * np.cos(PI * y) + x

    def Q(points):
        x, y = points[:, 0], points[:, 1]
        u = velocity(x, y)
        return u[:, 0] * Tx(x, y) + u[:, 1] * Ty(x, y) + 5 * PI**2 * np.sin(2 * PI * x) * np.sin(PI * y)

    return velocity, T, Tx, Ty, Q


def field_errors(mesh, result, T, Tx, Ty):
    """L2 and H1-seminorm errors of a result against T by the 6x6 Gauss-Duffy rule."""
    grad, area, bary, weights, points = p2.affine_geometry(mesh)
    if result.element_order == 1:
        local = result.temperature[mesh.triangles]
        value = np.einsum("qa,ta->tq", bary, local)
        gradient = np.einsum("tad,ta->td", grad, local)[:, None, :]
    else:
        local = result.temperature[p2.space(mesh).cells]
        value = np.einsum("qi,ti->tq", p2.basis(bary), local)
        gradient = np.einsum("tqid,ti->tqd", p2.basis_gradients(grad, bary), local)
    x, y = points[..., 0], points[..., 1]
    w = area[:, None] * weights
    l2 = np.sqrt(np.sum(w * (value - T(x, y))**2))
    h1 = np.sqrt(np.sum(w * ((gradient[..., 0] - Tx(x, y))**2 + (gradient[..., 1] - Ty(x, y))**2)))
    return l2, h1


def boundary_dofs(coordinates, lo=(0.0, 0.0), hi=(1.0, 1.0)):
    """Indices of the dofs on the boundary of the box [lo, hi]."""
    x, y = coordinates[:, 0], coordinates[:, 1]
    tol = 1e-12 * max(hi[0] - lo[0], hi[1] - lo[1])
    return np.flatnonzero((np.abs(x - lo[0]) < tol) | (np.abs(x - hi[0]) < tol)
                          | (np.abs(y - lo[1]) < tol) | (np.abs(y - hi[1]) < tol))


# -- V2a/V2b parallel plates with uniform wall flux ---------------------------------------------

PLATES = dict(b=1e-3, L=10e-3, s=0.5e-3, k=0.6, rho_c=4.18e6, U_m=0.01, q=1e4, k_s=200.0, T0=300.0)
NUSSELT_UNIFORM_FLUX = 140.0 / 17.0


def plate_velocity(x, y):
    b, U_m = PLATES["b"], PLATES["U_m"]
    u = np.where(np.abs(y) <= b, 1.5 * U_m * (1 - (y / b)**2), 0.0)
    return np.stack([u, np.zeros_like(u)], axis=-1)


def plate_temperature(x, y, conjugate=False):
    """The exact fully developed temperature (fluid quartic; solid walls linear when ``conjugate``)."""
    b, k, q, T0 = PLATES["b"], PLATES["k"], PLATES["q"], PLATES["T0"]
    C = q / (PLATES["rho_c"] * PLATES["U_m"] * b)

    def fluid(yy):
        return 1.5 * q / (k * b) * (yy**2 / 2 - yy**4 / (12 * b**2))

    inside = T0 + C * x + fluid(np.clip(y, -b, b))
    if not conjugate:
        return inside
    return inside + np.where(np.abs(y) > b, q / PLATES["k_s"] * (np.abs(y) - b), 0.0)


def plate_mesh(ny):
    """V2a: rectangle_mesh(L, 2b, 4 ny, ny) shifted to y in [-b, b]."""
    m = rectangle_mesh(PLATES["L"], 2 * PLATES["b"], 4 * ny, ny)
    nodes = m.nodes - np.array([0.0, PLATES["b"]])
    return Mesh(nodes, m.triangles, m.boundary, m.boundary_edges)


def conjugate_plate_mesh(ny):
    """V2b: the fluid y in [-b, b] on ny rows and each solid wall on ny // 4 rows (s = b / 2), 4 ny columns.

    Regions "solid" and "fluid" by centroid. The diagonal of the fluid's top-left cell is flipped so that no
    fluid triangle has its three vertices on the inlet and the no-slip interface. Edge tags: left_fluid,
    left_solid, right_fluid, right_solid, bottom, top.
    """
    b, s, L = PLATES["b"], PLATES["s"], PLATES["L"]
    ns = ny // 4
    ys = np.concatenate([np.linspace(-b - s, -b, ns + 1), np.linspace(-b, b, ny + 1)[1:],
                         np.linspace(b, b + s, ns + 1)[1:]])
    nx = 4 * ny
    xs = np.linspace(0.0, L, nx + 1)
    X, Y = np.meshgrid(xs, ys, indexing="xy")
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    rows = len(ys) - 1
    top_fluid_row = ns + ny - 1

    def nid(i, j):
        return j * (nx + 1) + i

    tris = []
    for j in range(rows):
        for i in range(nx):
            n00, n10, n11, n01 = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
            if i == 0 and j == top_fluid_row:
                tris += [[n00, n10, n01], [n10, n11, n01]]
            else:
                tris += [[n00, n10, n11], [n00, n11, n01]]
    tris = np.array(tris)
    centroid_y = nodes[tris][:, :, 1].mean(axis=1)
    regions = (np.abs(centroid_y) < b).astype(int)            # 0 solid, 1 fluid

    def side(i, js):
        return np.array([[nid(i, j), nid(i, j + 1)] for j in js])

    fluid_rows = range(ns, ns + ny)
    solid_rows = [j for j in range(rows) if j not in fluid_rows]
    edges = {"left_fluid": side(0, fluid_rows), "left_solid": side(0, solid_rows),
             "right_fluid": side(nx, fluid_rows), "right_solid": side(nx, solid_rows),
             "bottom": np.array([[nid(i, 0), nid(i + 1, 0)] for i in range(nx)]),
             "top": np.array([[nid(i, rows), nid(i + 1, rows)] for i in range(nx)])}
    boundary = {tag: np.unique(e) for tag, e in edges.items()}
    return Mesh(nodes, tris, boundary, edges, regions, ["solid", "fluid"])


def line_average(mesh, result, x0, weight):
    """(T at the top of the line x = x0, int weight T dy / int weight dy) along the vertical grid line x = x0.

    The FE trace on the line's edges, 64-point Gauss–Legendre per edge."""
    space = p2.space(mesh)
    on = np.flatnonzero(np.abs(mesh.nodes[:, 0] - x0) < 1e-12 * np.ptp(mesh.nodes[:, 0]))
    on = on[np.argsort(mesh.nodes[on, 1])]
    s, w = np.polynomial.legendre.leggauss(64)
    s, w = (s + 1) / 2, w / 2
    num = den = 0.0
    for a, c in zip(on[:-1], on[1:]):
        ya, yc = mesh.nodes[a, 1], mesh.nodes[c, 1]
        y = ya + s * (yc - ya)
        if result.element_order == 1:
            T = (1 - s) * result.temperature[a] + s * result.temperature[c]
        else:
            m = result.temperature[space.edge_dof[(min(a, c), max(a, c))]]
            T = (1 - s) * (1 - 2 * s) * result.temperature[a] + s * (2 * s - 1) * result.temperature[c] \
                + 4 * s * (1 - s) * m
        wy = weight(y) * w * (yc - ya)
        num += np.sum(wy * T)
        den += np.sum(wy)
    return result.temperature[on[-1]], num / den


def nusselt(mesh, result, x0, top):
    """(4 b / k) q / (T_wall - T_bulk) at x = x0, with T_wall the FE temperature at (x0, b)."""
    b, k, q = PLATES["b"], PLATES["k"], PLATES["q"]
    weight = lambda y: plate_velocity(x0, y)[..., 0]  # noqa: E731
    _t, bulk = line_average(mesh, result, x0, weight)
    wall_node = np.flatnonzero((np.abs(mesh.nodes[:, 0] - x0) < 1e-12) & (np.abs(mesh.nodes[:, 1] - top) < 1e-12))
    wall = result.temperature[wall_node[0]]
    return 4 * b / k * q / (wall - bulk)


# -- V6 heated chip in a channel ----------------------------------------------------------------

CHIP = dict(L=0.04, H=0.01, x0=0.012, x1=0.020, height=0.002, Q=1e8, k_chip=150.0, k=0.6, rho_c=4.18e6,
            rho=1000.0, mu=1e-3, reynolds=50.0, T_in=300.0)


def chip_mean_speed():
    return CHIP["reynolds"] * CHIP["mu"] / (CHIP["rho"] * CHIP["H"])


def chip_inflow(x, y):
    H = CHIP["H"]
    u = 6 * chip_mean_speed() * y * (H - y) / H**2
    return np.stack([u, np.zeros_like(u)], axis=-1)


def chip_mesh(level):
    """The V6 channel on 40 * 2**level x 10 * 2**level square cells (h = 1 mm / 2**level), regions "fluid" and
    "chip"; tags left, right, top, bottom (exterior). Each fluid cell takes the diagonal that leaves no fluid
    triangle with all three vertices on the inlet, the walls or the chip (Taylor–Hood needs a free vertex)."""
    n = 2**level
    nx, ny = 40 * n, 10 * n
    L, H = CHIP["L"], CHIP["H"]
    xs, ys = np.linspace(0.0, L, nx + 1), np.linspace(0.0, H, ny + 1)
    X, Y = np.meshgrid(xs, ys, indexing="xy")
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    i0, i1, j1 = round(CHIP["x0"] / L * nx), round(CHIP["x1"] / L * nx), round(CHIP["height"] / H * ny)

    def nid(i, j):
        return j * (nx + 1) + i

    def in_chip(i, j):
        return i0 <= i < i1 and j < j1

    held = np.zeros(len(nodes), dtype=bool)
    I, J = np.meshgrid(np.arange(nx + 1), np.arange(ny + 1), indexing="xy")
    held[(I == 0).ravel() | (J == 0).ravel() | (J == ny).ravel()] = True
    held[((I >= i0) & (I <= i1) & (J <= j1)).ravel()] = True
    tris, regions = [], []
    for j in range(ny):
        for i in range(nx):
            n00, n10, n11, n01 = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
            chip = in_chip(i, j)
            pair = [[n00, n10, n11], [n00, n11, n01]]
            if not chip and any(held[t].all() for t in pair):
                pair = [[n00, n10, n01], [n10, n11, n01]]
                if any(held[t].all() for t in pair):
                    raise ValueError(f"cell ({i}, {j}) has no admissible diagonal")
            tris += pair
            regions += [1 if chip else 0] * 2
    edges = {"left": np.array([[nid(0, j), nid(0, j + 1)] for j in range(ny)]),
             "right": np.array([[nid(nx, j), nid(nx, j + 1)] for j in range(ny)]),
             "bottom": np.array([[nid(i, 0), nid(i + 1, 0)] for i in range(nx)]),
             "top": np.array([[nid(i, ny), nid(i + 1, ny)] for i in range(nx)])}
    return Mesh(nodes, np.array(tris), {t: np.unique(e) for t, e in edges.items()}, edges, np.array(regions),
                ["fluid", "chip"])
