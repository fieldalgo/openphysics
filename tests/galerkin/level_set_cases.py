"""Cases of the level-set and two-phase checks (tests/galerkin/test_level_set*.py).

Crossed ("union jack") rectangle meshes: every square split into 4 triangles by its diagonals, so the mesh is
mirror-symmetric. R smooth rigid rotation; Z Zalesak's slotted disk; V single vortex with time reversal; D
redistancing; B static bubble; H rising bubble (Hysing et al. 2009, test case 1).
"""
import numpy as np

from galerkin.level_set import advect_level_set, solve_two_phase_flow
from galerkin.mesh import Mesh

#: Hysing et al., Int. J. Numer. Meth. Fluids 60 (2009) 1259-1288 (MOX report 23/2008), test case 1:
#: Table V (TP2D, 1/h = 320) and the consensus stated after Table XII.
HYSING_1 = {"min_circularity": 0.9013, "min_circularity_time": 1.9041, "max_rise_velocity": 0.2417,
            "max_rise_velocity_time": 0.9213, "final_centroid_y": 1.0813}


def crossed_mesh(nx, ny, width=1.0, height=1.0):
    xs, ys = np.linspace(0, width, nx + 1), np.linspace(0, height, ny + 1)
    gx, gy = np.meshgrid(xs, ys, indexing="ij")
    corners = np.column_stack([gx.ravel(), gy.ravel()])
    cx, cy = np.meshgrid(0.5*(xs[1:] + xs[:-1]), 0.5*(ys[1:] + ys[:-1]), indexing="ij")
    centres = np.column_stack([cx.ravel(), cy.ravel()])
    nodes = np.concatenate([corners, centres])

    def c(i, j):
        return i*(ny + 1) + j
    tris = []
    for i in range(nx):
        for j in range(ny):
            m = len(corners) + i*ny + j
            a, b, d, e = c(i, j), c(i + 1, j), c(i + 1, j + 1), c(i, j + 1)
            tris += [[a, b, m], [b, d, m], [d, e, m], [e, a, m]]
    tris = np.array(tris)
    edges = {"bottom": [[c(i, 0), c(i + 1, 0)] for i in range(nx)],
             "top": [[c(i, ny), c(i + 1, ny)] for i in range(nx)],
             "left": [[c(0, j), c(0, j + 1)] for j in range(ny)],
             "right": [[c(nx, j), c(nx, j + 1)] for j in range(ny)]}
    boundary = {k: np.unique(np.array(v)) for k, v in edges.items()}
    return Mesh(nodes, tris, boundary, {k: np.array(v) for k, v in edges.items()})


def rotation(x, y, t):
    return np.stack([2*np.pi*(0.5 - y), 2*np.pi*(x - 0.5)], axis=-1)


def r_initial(x, y):
    return (x - 0.5)**2 + (y - 0.75)**2 - 0.15**2


def r_run(n):
    mesh = crossed_mesh(n, n)
    t = np.linspace(0.0, 1.0, 8*n + 1)
    return mesh, advect_level_set(mesh, time=t, advection_velocity=rotation, initial_level_set=r_initial)


def zalesak_distance(x, y):
    """Signed distance to Zalesak's slotted disk (radius 0.15 at (0.5, 0.75), slot 0.05 wide reaching from the
    bottom of the disk to y = 0.85), negative inside."""
    cx, cy, r, w, top = 0.5, 0.75, 0.15, 0.05, 0.85
    disk = np.hypot(x - cx, y - cy) - r
    # the slot: the box |x - cx| < w/2, y < top (cut out of the disk)
    dx = np.abs(x - cx) - w/2
    dy = y - top
    outside_box = np.hypot(np.maximum(dx, 0), np.maximum(dy, 0))
    box = np.where((dx <= 0) & (dy <= 0), np.maximum(dx, dy), outside_box)
    shape = np.maximum(disk, -box)
    # exact distance near the slot's corners on the circle is not needed: the max of two distances is a distance
    # wherever one of them is attained; the slot rim corners are reproduced to O(h) by redistancing
    return shape


def vortex(period):
    def u(x, y, t):
        s = np.cos(np.pi*t/period)
        return np.stack([-np.sin(np.pi*x)**2*np.sin(2*np.pi*y)*s, np.sin(np.pi*y)**2*np.sin(2*np.pi*x)*s], axis=-1)
    return u


def circle(cx, cy, r):
    return lambda x, y: np.hypot(x - cx, y - cy) - r


def d_field(x, y):
    r, th = np.hypot(x - 0.5, y - 0.5), np.arctan2(y - 0.5, x - 0.5)
    return (r - 0.25)*(1 + 0.5*np.sin(3*th) + 2*(x - 0.5)**2)


def static_bubble(n, steps=10, dt=0.01, sigma=1.0, **kw):
    mesh = crossed_mesh(n, n)
    t = dt*np.arange(steps + 1)
    walls = {tag: (0.0, 0.0) for tag in ("left", "right", "bottom", "top")}
    kw.setdefault("mass_density", (1.0, 1.0))
    kw.setdefault("dynamic_viscosity", (0.1, 0.1))
    # the registered static-bubble cases (stage-1 L5, stage-2 G1/G2) step above the explicit capillary bound on purpose
    kw.setdefault("capillary_time_step", "warn")
    return mesh, solve_two_phase_flow(mesh, time=t, initial_level_set=circle(0.5, 0.5, 0.25), surface_tension=sigma,
                                      prescribed_velocity=walls, **kw)


def pressure_jump(mesh, result, step=-1, radius=0.25):
    eps = 1.5*max(np.linalg.norm(mesh.nodes[mesh.triangles] - mesh.nodes[np.roll(mesh.triangles, -1, axis=1)],
                                 axis=2).max(), 0)
    r = np.hypot(mesh.nodes[:, 0] - 0.5, mesh.nodes[:, 1] - 0.5)
    p = result.pressure[step]
    return p[r < radius - 3*eps].mean() - p[r > radius + 3*eps].mean()


def hysing(n, duration, dt=1/400, **kw):
    mesh = crossed_mesh(n, 2*n, 1.0, 2.0)
    steps = int(round(duration/dt))
    t = dt*np.arange(steps + 1)
    return mesh, solve_two_phase_flow(
        mesh, time=t, initial_level_set=circle(0.5, 0.5, 0.25), mass_density=(100.0, 1000.0),
        dynamic_viscosity=(1.0, 10.0), surface_tension=24.5, gravitational_acceleration=kw.pop("gravity", (0.0, -0.98)),
        prescribed_velocity={"bottom": (0.0, 0.0), "top": (0.0, 0.0)}, slip_walls=["left", "right"],
        reinitialization_interval=1, area_correction=True, **kw)


def zalesak_exact(x, y):
    """Exact signed distance to Zalesak's slotted disk: radius 0.15 at (0.5, 0.75); the slot 0.05 wide from the
    bottom of the disk up to y = 0.85. Negative inside."""
    cx, cy, r, half, top = 0.5, 0.75, 0.15, 0.025, 0.85
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    y_end = cy - np.sqrt(r**2 - half**2)
    in_disk = np.hypot(x - cx, y - cy) < r
    in_slot = (np.abs(x - cx) < half) & (y < top)
    inside = in_disk & ~in_slot

    def seg(ax, ay, bx, by):
        abx, aby = bx - ax, by - ay
        t = np.clip(((x - ax)*abx + (y - ay)*aby)/(abx**2 + aby**2), 0, 1)
        return np.hypot(x - ax - t*abx, y - ay - t*aby)
    d = np.minimum.reduce([seg(cx - half, y_end, cx - half, top), seg(cx + half, y_end, cx + half, top),
                           seg(cx - half, top, cx + half, top)])
    # the arc: the circle without its bottom part between the slot sides
    angle = np.arctan2(y - cy, x - cx)
    gap = np.arctan2(y_end - cy, half)                     # angle of the right end (below the centre)
    on_arc = ~((angle < gap) & (angle > -np.pi - gap))
    arc = np.where(on_arc, np.abs(np.hypot(x - cx, y - cy) - r),
                   np.minimum(np.hypot(x - cx - half, y - y_end), np.hypot(x - cx + half, y - y_end)))
    d = np.minimum(d, arc)
    return np.where(inside, -d, d)


def symmetric_difference(space, a, b):
    """Area of {a < 0} xor {b < 0} for two P2 level sets, both piecewise linear on the sub-triangles."""
    from galerkin import level_set as ls
    va, vb = a[space.sub_dofs], b[space.sub_dofs]
    index = np.arange(len(va))
    unit = np.eye(3)[None].repeat(len(va), axis=0)
    parent_a, tri_a, _, _ = ls._clip(index, unit, va)               # pieces of {a < 0} in sub-barycentrics
    vals_b = np.einsum("kva,ka->kv", tri_a, vb[parent_a])
    parent_ab, tri_ab, _, _ = ls._clip(parent_a, tri_a, vals_b)

    def area(parent, tri):
        lam = tri[:, :, 1:]
        d1, d2 = lam[:, 1] - lam[:, 0], lam[:, 2] - lam[:, 0]
        return float(np.sum(space.area[space.sub_parent[parent]]/4*np.abs(d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0])))
    both = area(parent_ab, tri_ab)
    return space.measures(a)[0] + space.measures(b)[0] - 2*both


#: Hysing et al. (2009), test case 2: Table XIII (TP2D, 1/h = 640), Table XV (MooNMD) and Table XVI.
HYSING_2 = {"first_max_rise_velocity": 0.2524, "first_max_rise_velocity_time": 0.7332, "final_centroid_y": 1.1380}


def hysing2(n, duration, dt=1/400, **kw):
    mesh = crossed_mesh(n, 2*n, 1.0, 2.0)
    steps = int(round(duration/dt))
    t = dt*np.arange(steps + 1)
    return mesh, solve_two_phase_flow(
        mesh, time=t, initial_level_set=circle(0.5, 0.5, 0.25), mass_density=(1.0, 1000.0),
        dynamic_viscosity=(0.1, 10.0), surface_tension=1.96, gravitational_acceleration=(0.0, -0.98),
        prescribed_velocity={"bottom": (0.0, 0.0), "top": (0.0, 0.0)}, slip_walls=["left", "right"],
        reinitialization_interval=1, area_correction=True, **kw)


#: the viscous mode-2 period of case O (R = 0.25, rho = 1, mu = 1e-2 in both fluids, sigma = 1), from the linear
#: normal mode with both fluids viscous (stream function r^n + I_n(q r) inside, r^-n + K_n(q r) outside)
OSCILLATION_PERIOD = 0.49084801660915767
OSCILLATION_DECAY = -1.213718570243896          # Re lambda, 1/s


def oscillation_drop(x, y, radius=0.25, amplitude=0.02, centre=(1.0, 1.0)):
    """A drop r = R (1 + a cos 2 theta), as a function with that zero set (redistanced before use)."""
    r, th = np.hypot(x - centre[0], y - centre[1]), np.arctan2(y - centre[1], x - centre[0])
    return r - radius*(1 + amplitude*np.cos(2*th))


def oscillation(periods=1.5, steps_per_period=100, sigma=1.0, n=80, **kw):
    from galerkin.level_set import redistance_level_set
    mesh = crossed_mesh(n, n, 2.0, 2.0)
    start = redistance_level_set(mesh, level_set=oscillation_drop)
    dt = OSCILLATION_PERIOD/steps_per_period
    t = dt*np.arange(int(round(periods*steps_per_period)) + 1)
    return mesh, solve_two_phase_flow(
        mesh, time=t, initial_level_set=start, mass_density=(1.0, 1.0), dynamic_viscosity=(1e-2, 1e-2),
        surface_tension=sigma, slip_walls=["left", "right", "bottom", "top"], reinitialization_interval=1, **kw)


def second_moment(mesh, phi):
    """int_inside (x - x_c)^2 - (y - y_c)^2 of the piecewise-linear inside phase (exact: degree-2 rule)."""
    from galerkin import level_set as ls
    space = ls._Space(mesh)
    parent, tri, _, _ = space.pieces(phi)
    lam = tri[:, :, 1:]
    d1, d2 = lam[:, 1] - lam[:, 0], lam[:, 2] - lam[:, 0]
    area = space.area[parent]*np.abs(d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0])
    mids = space.physical(parent, 0.5*(tri + np.roll(tri, -1, axis=1)))          # (K, 3, 2)
    centroid = (area[:, None]*space.physical(parent, tri).mean(axis=1)).sum(axis=0)/area.sum()
    d = mids - centroid
    return float(np.sum(area*np.mean(d[..., 0]**2 - d[..., 1]**2, axis=1)))


def zero_crossings(t, values):
    """Times where values changes sign, by linear interpolation between steps."""
    v = np.asarray(values)
    k = np.flatnonzero(np.sign(v[1:]) != np.sign(v[:-1]))
    return t[k] - v[k]*(t[k + 1] - t[k])/(v[k + 1] - v[k])
