# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Turek–Hron fluid–structure benchmark geometry, meshes and cases for the galerkin.fsi tests (written before
results).

Geometry and parameters: S. Turek and J. Hron, "Proposal for numerical benchmarking of fluid-structure interaction
between an elastic object and laminar incompressible flow", in H.-J. Bungartz and M. Schäfer (eds.),
Fluid-Structure Interaction, LNCSE 53, Springer 2006, pp. 371-385; restated in S. Turek, J. Hron, M. Razzaq,
H. Wobker and M. Schäfer, "Numerical benchmarking of fluid-structure interaction: a comparison of different
discretization and solution approaches", in Fluid-Structure Interaction II, LNCSE 73, Springer 2010, pp. 413-424
(section 2): channel 2.5 x 0.41, cylinder of radius 0.05 at (0.2, 0.2), elastic bar 0.35 x 0.02 with its right
bottom corner at (0.6, 0.19), attached to the cylinder; control point A(0) = (0.6, 0.2); parabolic inflow of mean
U; St. Venant-Kirchhoff solid.
"""
import numpy as np

from galerkin.mesh import Mesh

L, H = 2.5, 0.41
CENTER, RADIUS = (0.2, 0.2), 0.05
BAR_TIP, BAR_BOTTOM, BAR_TOP = 0.6, 0.19, 0.21
POINT_A = (0.6, 0.2)
#: where the bar's straight sides meet the circle
X_ATTACH = CENTER[0] + np.sqrt(RADIUS ** 2 - (BAR_TOP - CENTER[1]) ** 2)
THETA_ATTACH = np.arcsin((BAR_TOP - CENTER[1]) / RADIUS)

#: FSI1, Turek et al. 2010 (LNCSE 73), Table 2, method 3, finest row (19 320 832 unknowns)
FSI1_REFERENCE = {"ux_A": 2.2705e-5, "uy_A": 8.2088e-4, "drag": 14.2943, "lift": 0.76375}

#: the coarse mesh sizes (m): near the cylinder and the bar, and far from them
SIZE_NEAR, SIZE_FAR, GRADE_LENGTH = 0.02, 0.1, 0.5
CIRCLE_SEGMENTS = 48


def _arc(theta0, theta1, n):
    th = np.linspace(theta0, theta1, n)
    return np.column_stack([CENTER[0] + RADIUS * np.cos(th), CENTER[1] + RADIUS * np.sin(th)])


def _body_loops():
    """The hole of the fluid region (cylinder with the bar) and the bar's outline, both counter-clockwise."""
    n_big = int(round(CIRCLE_SEGMENTS * (2 * np.pi - 2 * THETA_ATTACH) / (2 * np.pi))) + 1
    n_small = max(3, int(round(CIRCLE_SEGMENTS * 2 * THETA_ATTACH / (2 * np.pi))) + 2)
    big = _arc(THETA_ATTACH, 2 * np.pi - THETA_ATTACH, n_big)             # top attachment, round the left, bottom
    hole = np.vstack([big, [[BAR_TIP, BAR_BOTTOM], [BAR_TIP, POINT_A[1]], [BAR_TIP, BAR_TOP]]])
    small = _arc(THETA_ATTACH, -THETA_ATTACH, n_small)                     # the bar's left end, top to bottom
    bar = np.vstack([small, [[BAR_TIP, BAR_BOTTOM], [BAR_TIP, POINT_A[1]], [BAR_TIP, BAR_TOP]]])
    return hole, bar


def _on_circle(p):
    return abs(np.hypot(p[0] - CENTER[0], p[1] - CENTER[1]) - RADIUS) <= 1e-9


def _name(p):
    x, y = float(p[0]), float(p[1])
    if abs(x) <= 1e-9:
        return "inflow"
    if abs(x - L) <= 1e-9:
        return "outflow"
    if abs(y) <= 1e-9 or abs(y - H) <= 1e-9:
        return "wall"
    if np.hypot(x - CENTER[0], y - CENTER[1]) <= RADIUS * (1 + 1e-6):
        return "cylinder"
    return "body"


def coarse_mesh():
    """The level-1 mesh: meshine (quality Delaunay) on the fluid region and the bar region, sizes graded from
    SIZE_NEAR at the body to SIZE_FAR at GRADE_LENGTH from it."""
    from meshine import Domain, generate
    hole, bar = _body_loops()
    d = Domain(size=SIZE_FAR)
    d.add_region("fluid", [(0.0, 0.0), (L, 0.0), (L, H), (0.0, H)], holes=[hole])
    d.add_region("solid", bar)

    def size_fn(x, y):
        dx = np.maximum(np.maximum(CENTER[0] - RADIUS - x, x - BAR_TIP), 0.0)
        dy = np.maximum(np.abs(y - CENTER[1]) - RADIUS, 0.0)
        dist = np.hypot(dx, dy)
        return SIZE_NEAR + (SIZE_FAR - SIZE_NEAR) * np.clip(dist / GRADE_LENGTH, 0.0, 1.0)
    tm = generate(d, _name, min_angle=28, size_fn=size_fn)
    return _galerkin_mesh(np.asarray(tm.nodes, dtype=float), np.asarray(tm.triangles, dtype=int),
                          np.asarray(tm.regions, dtype=int), list(tm.region_names),
                          {k: np.asarray(v, dtype=int) for k, v in tm.boundary_edges.items()})


def _signed_area(loop):
    x, y = loop[:, 0], loop[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def _galerkin_mesh(nodes, tri, regions, names, boundary_edges):
    nodes, tri, regions = _split_boundary_triangles(nodes, tri, regions, names, boundary_edges)
    boundary = {k: np.unique(v) for k, v in boundary_edges.items()}
    return Mesh(nodes, tri, boundary, boundary_edges, regions=regions, region_names=names)


def _split_boundary_triangles(nodes, tri, regions, names, boundary_edges):
    """Split every fluid triangle whose three vertices lie on the fluid's Dirichlet boundary (the exterior edges and
    the interface with the solid) into three around its centroid: Taylor-Hood needs a vertex off that boundary."""
    fluid = names.index("fluid")
    edges = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    owner = np.tile(regions, 3)
    on = np.zeros(len(nodes), dtype=bool)
    for e in boundary_edges.values():
        on[np.asarray(e).ravel()] = True
    fluid_edges = {tuple(e) for e in edges[owner == fluid].tolist()}
    solid_edges = {tuple(e) for e in edges[owner != fluid].tolist()}
    for a, b in fluid_edges & solid_edges:
        on[a] = on[b] = True
    bad = np.flatnonzero((regions == fluid) & on[tri].all(axis=1))
    if not len(bad):
        return nodes, tri, regions
    centroid = nodes[tri[bad]].mean(axis=1)
    c = len(nodes) + np.arange(len(bad))
    a, b, cc = tri[bad, 0], tri[bad, 1], tri[bad, 2]
    keep = np.setdiff1d(np.arange(len(tri)), bad)
    tri = np.concatenate([tri[keep], np.stack([a, b, c], 1), np.stack([b, cc, c], 1), np.stack([cc, a, c], 1)])
    regions = np.concatenate([regions[keep], np.full(3 * len(bad), fluid)])
    return np.vstack([nodes, centroid]), tri, regions


def refine(mesh):
    """Uniform refinement: every triangle into four; the midpoint of an edge with both nodes on the circle is
    moved onto the circle. Regions and boundary tags follow."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    tri = np.asarray(mesh.triangles, dtype=int)
    edges = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    uniq, inv = np.unique(edges, axis=0, return_inverse=True)
    mid = 0.5 * (nodes[uniq[:, 0]] + nodes[uniq[:, 1]])
    for k, (a, b) in enumerate(uniq.tolist()):
        if _on_circle(nodes[a]) and _on_circle(nodes[b]):
            d = mid[k] - np.asarray(CENTER)
            mid[k] = np.asarray(CENTER) + d * (RADIUS / np.hypot(*d))
    n = len(nodes)
    m = n + inv.reshape(3, -1).T                                            # (T, 3): midpoints of 01, 12, 20
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    m01, m12, m20 = m[:, 0], m[:, 1], m[:, 2]
    new_tri = np.concatenate([np.stack([a, m01, m20], 1), np.stack([m01, b, m12], 1), np.stack([m20, m12, c], 1),
                              np.stack([m01, m12, m20], 1)])
    regions = np.tile(np.asarray(mesh.regions), 4)
    index = {tuple(e): n + k for k, e in enumerate(uniq.tolist())}
    boundary_edges = {}
    for tag, e in mesh.boundary_edges.items():
        out = []
        for p, q in np.asarray(e).tolist():
            mm = index[(min(p, q), max(p, q))]
            out += [[p, mm], [mm, q]]
        boundary_edges[tag] = np.array(out, dtype=int)
    return _galerkin_mesh(np.vstack([nodes, mid]), new_tri, regions, list(mesh.region_names), boundary_edges)


def benchmark_meshes(levels=3):
    """B1 < B2 < ... (nested: each refines the previous one uniformly)."""
    out = [coarse_mesh()]
    for _ in range(levels - 1):
        out.append(refine(out[-1]))
    return out


def inflow(mean_velocity):
    """The parabolic inflow 1.5 U 4 y (H - y) / H^2 (benchmark eq. (10))."""
    def v(x, y):
        u = 1.5 * mean_velocity * 4.0 * y * (H - y) / H ** 2
        return np.stack([u, np.zeros_like(u)], axis=-1)
    return v


def flow_conditions(mean_velocity):
    return {"inflow": inflow(mean_velocity), "wall": (0.0, 0.0), "cylinder": (0.0, 0.0)}


def lame_to_youngs(shear_modulus, poisson_ratio):
    return 2.0 * shear_modulus * (1.0 + poisson_ratio)


# ----------------------------------------------------------------------------- periodic records (stage 2)

def ramp(t):
    """The smooth start of the unsteady tests, (1 - cos(pi t / 2)) / 2 for t < 2 s, then 1 (Turek et al., LNCSE 73,
    2010, eq. (11))."""
    return 0.5 * (1.0 - np.cos(np.pi * t / 2.0)) if t < 2.0 else 1.0


def refined_extremum(t, y, k):
    """(time, value) of the parabola through samples k - 1, k, k + 1 at its vertex (uniform t)."""
    a, b, c = y[k - 1], y[k], y[k + 1]
    den = a - 2.0 * b + c
    s = 0.0 if den == 0 else 0.5 * (a - c) / den
    return t[k] + s * (t[1] - t[0]), b - 0.25 * (a - c) * s


def maxima(t, y):
    """Refined local maxima [(time, value)] of a sampled series."""
    return [refined_extremum(t, y, k) for k in range(1, len(y) - 1) if y[k] >= y[k - 1] and y[k] > y[k + 1]]


def window_extrema(t, y, t0, t1):
    """Refined (max, min) of y over samples with t0 <= t <= t1."""
    idx = np.nonzero((t >= t0) & (t <= t1))[0]
    kmax, kmin = idx[np.argmax(y[idx])], idx[np.argmin(y[idx])]
    vmax = refined_extremum(t, y, kmax)[1] if 0 < kmax < len(y) - 1 else y[kmax]
    vmin = -refined_extremum(t, -y, kmin)[1] if 0 < kmin < len(y) - 1 else y[kmin]
    return vmax, vmin


def last_period_by_maxima(t, y, others=()):
    """Mean, amplitude and frequency of y over its last full period between consecutive refined maxima, and the
    same mean and amplitude of every series in ``others`` over that period."""
    m = maxima(t, y)
    (t0, _a), (t1, _b) = m[-2], m[-1]
    out = []
    for z in (y,) + tuple(others):
        hi, lo = window_extrema(t, z, t0, t1)
        out.append((0.5 * (hi + lo), 0.5 * (hi - lo)))
    return out, 1.0 / (t1 - t0), (t0, t1)
