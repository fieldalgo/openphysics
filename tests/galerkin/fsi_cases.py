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


# ----------------------------------------------------------------------------- interface edge nodes (gate A in 2D)

def plug_channel(n=2):
    """Gate A (2D): a channel (0, 3) x (0, 1) over a solid plug (1, 2) x (-1, 0) in its floor, the plug's top (the
    interface) flush with the floor; n cells per metre, right triangles. Tags: inflow, outflow, lid, floor (fluid),
    plug_sides, base (solid). The interface's end nodes lie on the floor."""
    xs = np.linspace(0.0, 3.0, 3 * n + 1)
    ys = np.linspace(-1.0, 1.0, 2 * n + 1)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    nyp = len(ys)
    nid = lambda i, j: i * nyp + j                                                 # noqa: E731
    tri, reg = [], []
    for i in range(len(xs) - 1):
        for j in range(nyp - 1):
            xc, yc = 0.5 * (xs[i] + xs[i + 1]), 0.5 * (ys[j] + ys[j + 1])
            if yc < 0 and not 1.0 < xc < 2.0:
                continue
            a, b, c, d = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
            tri += [[a, b, c], [a, c, d]]
            reg += [0 if yc > 0 else 1] * 2
    tri = np.array(tri)
    used = np.unique(tri)
    new = -np.ones(len(nodes), dtype=int)
    new[used] = np.arange(len(used))
    nodes, tri = nodes[used], new[tri]
    edges = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    uniq, count = np.unique(edges, axis=0, return_counts=True)
    tagged = {}
    for e in uniq[count == 1]:
        xm, ym = nodes[e].mean(axis=0)
        if ym > 0:
            tag = "inflow" if xm < 1e-12 else "outflow" if xm > 3 - 1e-12 else "lid"
        elif abs(ym) < 1e-12:
            tag = "floor"
        else:
            tag = "base" if abs(ym + 1) < 1e-12 else "plug_sides"
        tagged.setdefault(tag, []).append(e.tolist())
    return _galerkin_mesh(nodes, tri, np.array(reg), ["fluid", "solid"],
                          {k: np.array(v, dtype=int) for k, v in tagged.items()})


def plug_flow():
    """Poiseuille flow of mean 1 m/s in the plug channel (mu = 1 Pa s): u = 6 y (1 - y), p = c - 12 x; the inflow and
    the outflow hold it, the lid and the floor are walls."""
    profile = lambda x, y: np.stack([6.0 * y * (1.0 - y), 0.0 * y], axis=-1)       # noqa: E731
    return {"inflow": profile, "outflow": profile, "lid": (0.0, 0.0), "floor": (0.0, 0.0)}


def plug_exact_load(solid, c):
    """The consistent load (N + E, 2) of the exact Poiseuille traction (6 mu, -(c - 12 x)) on the plug's top."""
    from galerkin import _p2_geometry as p2
    space = p2.space(solid)
    exact = np.zeros((space.size, 2))
    g = np.array([0.5 - np.sqrt(15) / 10, 0.5, 0.5 + np.sqrt(15) / 10])
    gw = np.array([5.0, 8.0, 5.0]) / 18.0
    xs = np.asarray(solid.nodes)
    wet = np.sort(np.asarray(solid.boundary_edges["interface"]), axis=1)
    for a, b in wet.tolist():
        m = space.edge_dof[(a, b)]
        length = float(np.hypot(*(xs[b] - xs[a])))
        for s, w in zip(g, gw):
            x = (1 - s) * xs[a, 0] + s * xs[b, 0]
            t = np.array([6.0, -(c - 12.0 * x)])
            for dof, phi in ((a, (1 - s) * (1 - 2 * s)), (b, s * (2 * s - 1)), (m, 4 * s * (1 - s))):
                exact[dof] += w * length * phi * t
    dofs = np.concatenate([np.unique(wet), [space.edge_dof[tuple(e)] for e in wet.tolist()]])
    return exact, dofs


def _load_numbers(load, exact, dofs):
    return {"load_ratio": float(np.abs(load[dofs, 1]).sum() / np.abs(exact[dofs, 1]).sum()),
            "load_x_ratio": float(load[:, 0].sum() / exact[:, 0].sum()),
            "worst_nodal_error": float(np.max(np.abs(load[dofs] - exact[dofs])) / np.max(np.abs(exact)))}


def run_plug_2d(n=2, *, youngs=1e14):
    """Gate A (2D, steady): the fluid's force on the plug against the consistent load of the exact Poiseuille
    traction on its top, and the plug's interface u_y against the plug alone under that load (sides free, base
    clamped): the load ratios (x: the sums; y: the sums of |F_y|, the pressure changes sign on the plug), the worst
    nodal error over the largest exact load, u_y ratios (max |u_y|, at the end vertices, worst error); and the
    result."""
    from galerkin import fsi
    mesh = plug_channel(n)
    supports = {"base": (0.0, 0.0)}
    result = fsi.solve_fsi_steady_2d(mesh, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=plug_flow(),
                                     youngs_modulus=youngs, poisson_ratio=0.3, prescribed_displacement=supports)
    c = float(np.mean(np.asarray(result.flow.pressure) + 12.0 * np.asarray(result.flow.mesh.nodes)[:, 0]))
    solid, _smap = fsi.region_submesh(mesh, "solid")
    exact, dofs = plug_exact_load(solid, c)
    out = _load_numbers(np.asarray(result.interface_force), exact, dofs)
    alone = fsi.solve_st_venant_kirchhoff_2d(solid, youngs_modulus=youngs, poisson_ratio=0.3,
                                             prescribed_displacement=supports, force_per_depth=exact)
    xs = np.asarray(solid.nodes)
    verts = np.unique(np.asarray(solid.boundary_edges["interface"]))
    ref = np.asarray(alone.displacement)[verts, 1]
    got = np.asarray(result.solid.displacement)[verts, 1]
    edge = (np.abs(xs[verts, 0] - 1) < 1e-12) | (np.abs(xs[verts, 0] - 2) < 1e-12)
    out.update({"max_uy_ratio": float(np.max(np.abs(got)) / np.max(np.abs(ref))),
                "edge_max_uy_ratio": float(np.max(np.abs(got[edge])) / np.max(np.abs(ref[edge]))),
                "worst_uy_error": float(np.max(np.abs(got - ref)) / np.max(np.abs(ref))),
                "iterations": len(result.coupling_history)})
    return out, result


def plug_transient_step_load(n=2, rate=None):
    """Gate A (2D, transient): the force of one coupled step (the step residual with inertia, ``_interface_force``)
    for the exact Poiseuille state of the plug channel at rest mesh (w = 0, the scheme's rate ``rate`` or zero)
    against the consistent load of the exact traction (plus, with a rate, the inertia's share)."""
    from galerkin import fsi
    from galerkin import _p2_geometry as p2
    mesh = plug_channel(n)
    fluid, fmap = fsi.region_submesh(mesh, "fluid")
    solid, smap = fsi.region_submesh(mesh, "solid")
    iface_f, iface_s, pairs = fsi._interface_maps(fluid, fmap, solid, smap)
    space = p2.space(fluid)
    edges = np.asarray(space.edges)
    x = np.asarray(fluid.nodes, dtype=float)
    pts = np.concatenate([x, 0.5 * (x[edges[:, 0]] + x[edges[:, 1]])])
    u = np.column_stack([6.0 * pts[:, 1] * (1.0 - pts[:, 1]), 0 * pts[:, 1]])
    n2 = len(pts)
    c = 7.0
    state = {"u": np.concatenate([u[:, 0], u[:, 1]]), "w": np.zeros(2 * n2), "pressure": c - 12.0 * x[:, 0], "x": x}

    class _Rate:
        def rate_of(self, _state):
            return np.zeros(2 * n2) if rate is None else np.concatenate([rate(pts)[:, 0], rate(pts)[:, 1]])
    on = fsi._tag_dofs(fluid, edges, ("interface",))
    n2s = p2.space(solid).size
    load = fsi._interface_force(_Rate(), state, fluid, edges, 1.0, 1.0, on, iface_f, iface_s, pairs, n2s,
                                share_tags=tuple(plug_flow()))
    exact, dofs = plug_exact_load(solid, c)
    return _load_numbers(load, exact, dofs), load


def plug_steady_force(n=2):
    """Gate A (2D, steady): the coupling's interface force for the exact Poiseuille flow of the plug channel
    (``solve_navier_stokes`` on the fluid region, no coupling) against the consistent load of its exact traction."""
    from galerkin import fsi
    from galerkin.navier_stokes import solve_navier_stokes
    mesh = plug_channel(n)
    fluid, fmap = fsi.region_submesh(mesh, "fluid")
    solid, smap = fsi.region_submesh(mesh, "solid")
    iface_f, iface_s, pairs = fsi._interface_maps(fluid, fmap, solid, smap)
    bc = dict(plug_flow(), interface=(0.0, 0.0))
    flow = solve_navier_stokes(fluid, mass_density=1.0, dynamic_viscosity=1.0, prescribed_velocity=bc)
    force_f = fsi._steady_interface_force(flow, 1.0, 1.0, list(plug_flow()), iface_f)
    from galerkin import _p2_geometry as p2
    load = np.zeros((p2.space(solid).size, 2))
    load[iface_s] = force_f[iface_f]
    load[pairs[:, 1]] = force_f[pairs[:, 0]]
    c = float(np.mean(np.asarray(flow.pressure) + 12.0 * np.asarray(flow.mesh.nodes)[:, 0]))
    exact, dofs = plug_exact_load(solid, c)
    return _load_numbers(load, exact, dofs)
