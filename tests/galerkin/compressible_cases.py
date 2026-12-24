# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Exact references and meshes for the 2D compressible-flow tests (docs/packages/galerkin/compressible_flow.md).

- ``riemann``: the exact solution of the 1D Riemann problem of an ideal gas (Toro, "Riemann Solvers and Numerical
  Methods for Fluid Dynamics", ch. 4: Newton iteration on the star pressure, then sampling), written here.
- ``oblique_shock``, ``prandtl_meyer_mach``: the theta-beta-M relation and the Prandtl-Meyer function.
- ``isentropic_vortex``: Shu's isentropic vortex.
"""
import numpy as np

from galerkin.compressible_flow import IdealGas
from galerkin.mesh import Mesh, rectangle_mesh

#: the gas of the dimensionless problems: gamma = 1.4, R = 1
UNIT_GAS = IdealGas(heat_capacity_ratio=1.4, specific_gas_constant=1.0)


def _f(p, rho, pk, ck, g):
    """Toro's pressure function f_K(p) and its derivative."""
    if p > pk:                                                    # shock
        a, b = 2.0 / ((g + 1.0) * rho), (g - 1.0) / (g + 1.0) * pk
        q = np.sqrt(a / (p + b))
        return (p - pk) * q, q * (1.0 - 0.5 * (p - pk) / (b + p))
    r = p / pk                                                    # rarefaction
    return 2.0 * ck / (g - 1.0) * (r ** ((g - 1.0) / (2.0 * g)) - 1.0), r ** (-(g + 1.0) / (2.0 * g)) / (rho * ck)


def star_state(left, right, g):
    """(p*, u*) of the Riemann problem with primitive states (rho, u, p)."""
    rl, ul, pl = left
    rr, ur, pr = right
    cl, cr = np.sqrt(g * pl / rl), np.sqrt(g * pr / rr)
    if 2.0 * (cl + cr) / (g - 1.0) <= ur - ul:
        raise ValueError("the data generate vacuum")
    p = max(1e-12, 0.5 * (pl + pr) - 0.125 * (ur - ul) * (rl + rr) * (cl + cr))
    for _ in range(200):
        fl, dl = _f(p, rl, pl, cl, g)
        fr, dr = _f(p, rr, pr, cr, g)
        step = (fl + fr + ur - ul) / (dl + dr)
        new = max(p - step, 1e-14 * p)
        if abs(new - p) <= 1e-15 * (new + p):
            p = new
            break
        p = new
    fl, _ = _f(p, rl, pl, cl, g)
    fr, _ = _f(p, rr, pr, cr, g)
    return p, 0.5 * (ul + ur) + 0.5 * (fr - fl)


def riemann(left, right, g, x, t, x0=0.5):
    """Exact (rho, u, p) at points x (array) and time t > 0."""
    rl, ul, pl = left
    rr, ur, pr = right
    cl, cr = np.sqrt(g * pl / rl), np.sqrt(g * pr / rr)
    ps, us = star_state(left, right, g)
    s = (np.asarray(x, dtype=float) - x0) / t
    rho, u, p = np.empty_like(s), np.empty_like(s), np.empty_like(s)
    gm = (g - 1.0) / (g + 1.0)
    left_side = s <= us
    # left of the contact
    if ps > pl:                                                   # left shock
        sl = ul - cl * np.sqrt((g + 1) / (2 * g) * ps / pl + (g - 1) / (2 * g))
        rs = rl * (ps / pl + gm) / (gm * ps / pl + 1)
        m = left_side & (s < sl)
        rho[m], u[m], p[m] = rl, ul, pl
        m = left_side & (s >= sl)
        rho[m], u[m], p[m] = rs, us, ps
    else:                                                         # left rarefaction
        cs = cl * (ps / pl) ** ((g - 1) / (2 * g))
        head, tail = ul - cl, us - cs
        rs = rl * (ps / pl) ** (1 / g)
        m = left_side & (s < head)
        rho[m], u[m], p[m] = rl, ul, pl
        m = left_side & (s >= head) & (s <= tail)
        f = 2 / (g + 1) + (g - 1) / ((g + 1) * cl) * (ul - s[m])
        rho[m] = rl * f ** (2 / (g - 1))
        u[m] = 2 / (g + 1) * (cl + (g - 1) / 2 * ul + s[m])
        p[m] = pl * f ** (2 * g / (g - 1))
        m = left_side & (s > tail)
        rho[m], u[m], p[m] = rs, us, ps
    right_side = ~left_side
    if ps > pr:                                                   # right shock
        sr = ur + cr * np.sqrt((g + 1) / (2 * g) * ps / pr + (g - 1) / (2 * g))
        rs = rr * (ps / pr + gm) / (gm * ps / pr + 1)
        m = right_side & (s > sr)
        rho[m], u[m], p[m] = rr, ur, pr
        m = right_side & (s <= sr)
        rho[m], u[m], p[m] = rs, us, ps
    else:                                                         # right rarefaction
        cs = cr * (ps / pr) ** ((g - 1) / (2 * g))
        head, tail = ur + cr, us + cs
        rs = rr * (ps / pr) ** (1 / g)
        m = right_side & (s > head)
        rho[m], u[m], p[m] = rr, ur, pr
        m = right_side & (s <= head) & (s >= tail)
        f = 2 / (g + 1) - (g - 1) / ((g + 1) * cr) * (ur - s[m])
        rho[m] = rr * f ** (2 / (g - 1))
        u[m] = 2 / (g + 1) * (-cr + (g - 1) / 2 * ur + s[m])
        p[m] = pr * f ** (2 * g / (g - 1))
        m = right_side & (s < tail)
        rho[m], u[m], p[m] = rs, us, ps
    return rho, u, p


#: Toro's tests 1-3: (left (rho, u, p), right, end time)
TORO = {1: ((1.0, 0.0, 1.0), (0.125, 0.0, 0.1), 0.2),
        2: ((1.0, -2.0, 0.4), (1.0, 2.0, 0.4), 0.15),
        3: ((1.0, 0.0, 1000.0), (1.0, 0.0, 0.01), 0.012)}


def strip(n, width=0.05):
    """rectangle_mesh of the shock tube [0, 1] x [0, width] with n cells per unit length."""
    return rectangle_mesh(1.0, width, n, max(1, int(round(n * width))))


def oblique_shock(mach, theta, g=1.4):
    """(beta, p2/p1, M2) of the weak attached oblique shock, angles in radians."""
    from scipy.optimize import brentq
    f = lambda b: (np.tan(theta)
                   - 2 / np.tan(b) * (mach ** 2 * np.sin(b) ** 2 - 1) / (mach ** 2 * (g + np.cos(2 * b)) + 2))
    lo = np.arcsin(1 / mach) + 1e-9
    grid = np.linspace(lo, np.pi / 2, 2000)
    k = np.flatnonzero(np.diff(np.sign([f(b) for b in grid])))[0]
    beta = brentq(f, grid[k], grid[k + 1])
    mn = mach * np.sin(beta)
    ratio = 1 + 2 * g / (g + 1) * (mn ** 2 - 1)
    mn2 = np.sqrt((1 + (g - 1) / 2 * mn ** 2) / (g * mn ** 2 - (g - 1) / 2))
    return beta, ratio, mn2 / np.sin(beta - theta)


def prandtl_meyer(mach, g=1.4):
    k = np.sqrt((g + 1) / (g - 1))
    return k * np.arctan(np.sqrt((mach ** 2 - 1) / k ** 2)) - np.arctan(np.sqrt(mach ** 2 - 1))


def prandtl_meyer_mach(mach, turn, g=1.4):
    from scipy.optimize import brentq
    target = prandtl_meyer(mach, g) + turn
    return brentq(lambda m: prandtl_meyer(m, g) - target, 1.0 + 1e-12, 50.0)


def isentropic_vortex(x, t, *, strength=5.0, centre=(5.0, 5.0), velocity=(1.0, 1.0), period=10.0, g=1.4):
    """Shu's vortex (rho, u, v, p) at points x (T, 2), advected in a periodic box of side ``period``."""
    cx = (np.asarray(centre)[0] + velocity[0] * t) % period
    cy = (np.asarray(centre)[1] + velocity[1] * t) % period
    dx = (x[:, 0] - cx + period / 2) % period - period / 2
    dy = (x[:, 1] - cy + period / 2) % period - period / 2
    r2 = dx * dx + dy * dy
    e = strength / (2 * np.pi) * np.exp(0.5 * (1 - r2))
    u, v = velocity[0] - e * dy, velocity[1] + e * dx
    temp = 1 - (g - 1) * strength ** 2 / (8 * g * np.pi ** 2) * np.exp(1 - r2)
    rho = temp ** (1 / (g - 1))
    return rho, u, v, rho * temp


def periodic_box(n, side=10.0):
    m = rectangle_mesh(side, side, n, n)
    return m


def l1(mesh_area, values, exact):
    return float(np.sum(mesh_area * np.abs(values - exact)) / np.sum(mesh_area * np.abs(exact)))


def gmsh_command():
    try:
        import gmshio
    except ImportError:
        return None
    return gmshio.gmsh_command()


def run_geo_2d(geo, clmax):
    """Mesh a .geo text in 2D with Gmsh (msh 4.1) and read it as a galerkin Mesh, counter-clockwise."""
    import subprocess
    import tempfile
    from pathlib import Path
    from galerkin.gmsh import read_msh
    with tempfile.TemporaryDirectory() as d:
        src, out = Path(d) / "m.geo", Path(d) / "m.msh"
        src.write_text(geo)
        proc = subprocess.run([*gmsh_command(), "-2", str(src), "-format", "msh41", "-o", str(out), "-v", "1",
                               "-clmax", repr(float(clmax))], capture_output=True, text=True)
        if proc.returncode:
            raise RuntimeError(proc.stdout + proc.stderr)
        mesh = read_msh(out)
    p, t = mesh.nodes, mesh.triangles.copy()
    a = p[t[:, 1]] - p[t[:, 0]]
    b = p[t[:, 2]] - p[t[:, 0]]
    flip = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0] < 0
    t[flip] = t[flip][:, [0, 2, 1]]
    return Mesh(p, t, mesh.boundary, mesh.boundary_edges, mesh.regions, mesh.region_names)


def polygon_geo(points, sides, size):
    """A .geo of the polygon ``points`` (closed, counter-clockwise) with one Physical Curve per side name."""
    lines = [f"Point({i + 1}) = {{{float(x)!r}, {float(y)!r}, 0, {float(size)!r}}};" for i, (x, y) in enumerate(points)]
    k = len(points)
    for i in range(k):
        lines.append(f"Line({i + 1}) = {{{i + 1}, {(i + 1) % k + 1}}};")
    lines.append("Curve Loop(1) = {" + ", ".join(str(i + 1) for i in range(k)) + "};")
    lines.append("Plane Surface(1) = {1};")
    names = {}
    for i, name in enumerate(sides):
        names.setdefault(name, []).append(i + 1)
    for name, ids in names.items():
        lines.append(f'Physical Curve("{name}") = {{{", ".join(map(str, ids))}}};')
    lines.append('Physical Surface("gas") = {1};')
    lines.append("Mesh.Algorithm = 6;")
    return "\n".join(lines) + "\n"


def unstructured_rectangle(width, height, size, sides=("bottom", "right", "top", "left")):
    return run_geo_2d(polygon_geo([(0, 0), (width, 0), (width, height), (0, height)], sides, size), size)


def cell_areas(mesh):
    from galerkin.core.triangles import triangle_geometry
    return triangle_geometry(mesh)[2]


def perturbed(mesh, h, fraction=0.2, seed=20261222):
    """The mesh with its interior nodes jittered by up to ``fraction`` * h in each direction (fixed seed)."""
    p = mesh.nodes.copy()
    on_boundary = np.zeros(len(p), dtype=bool)
    for e in mesh.boundary_edges.values():
        on_boundary[np.asarray(e).reshape(-1)] = True
    rng = np.random.default_rng(seed)
    p[~on_boundary] += fraction * h * rng.uniform(-1.0, 1.0, size=(int((~on_boundary).sum()), 2))
    return Mesh(p, mesh.triangles, mesh.boundary, mesh.boundary_edges, mesh.regions, mesh.region_names)


def shock_tube(case, n, *, walls="slip", scale=None, mesh=None, sides=("left", "right", "bottom", "top"), **options):
    """Toro test ``case`` on the 1 x 0.05 strip (or ``mesh``), along x. ``scale`` = (rho, p, length) runs the same
    problem in those units (U1). Returns (result, mesh, exact (rho, u, p) at the centroids, in the run's units)."""
    import galerkin.compressible_flow as cf
    left, right, end = TORO[case]
    rs, ps, ls = scale or (1.0, 1.0, 1.0)
    vs = np.sqrt(ps / rs)
    if mesh is None:
        mesh = strip(n)
        if scale:
            mesh = Mesh(mesh.nodes * ls, mesh.triangles, mesh.boundary, mesh.boundary_edges, mesh.regions,
                        mesh.region_names)
    a, b, lo, hi = sides
    bc = {a: cf.SupersonicOutflow(), b: cf.SupersonicOutflow()}
    if walls == "slip":
        bc[lo], bc[hi] = cf.SlipWall(), cf.SlipWall()
    else:
        bc[lo] = bc[hi] = cf.Periodic(tags=(lo, hi), translation=(0.0, 0.05 * ls))
    on_left = lambda x: x[:, 0] < 0.5 * ls
    result = cf.solve_compressible_flow_2d(
        mesh, gas=UNIT_GAS,
        initial_mass_density=lambda x: rs * np.where(on_left(x), left[0], right[0]),
        initial_velocity=lambda x: vs * np.column_stack([np.where(on_left(x), left[1], right[1]), 0 * x[:, 0]]),
        initial_pressure=lambda x: ps * np.where(on_left(x), left[2], right[2]),
        boundary_conditions=bc, end_time=end * ls / vs, **options)
    rho, u, p = riemann(left, right, 1.4, result.cell_centroids[:, 0] / ls, end)
    return result, mesh, (rs * rho, vs * u, ps * p)


def column_spread(mesh, values):
    """Largest relative spread of ``values`` over triangles with the same centroid x (on a rectangle_mesh strip: the
    same column and the same type, lower or upper of the split square)."""
    x = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0]
    keys = np.round(x / np.ptp(mesh.nodes[:, 0]) * 1e8).astype(np.int64)
    order = np.argsort(keys, kind="stable")
    keys, v = keys[order], np.asarray(values)[order]
    start = np.flatnonzero(np.r_[True, keys[1:] != keys[:-1]])
    spread = np.maximum.reduceat(v, start) - np.minimum.reduceat(v, start)
    return float(np.max(spread / np.abs(np.add.reduceat(v, start) / np.diff(np.r_[start, len(v)]))))


def vortex_run(n, limiter, *, jitter=False, periods=1.0, side=10.0):
    """Shu's vortex through the periodic box for ``periods`` periods; (result, mesh, L1 error of rho per area)."""
    import galerkin.compressible_flow as cf
    mesh = periodic_box(n, side)
    if jitter:
        mesh = perturbed(mesh, side / n)
    x = cf.Periodic(tags=("left", "right"), translation=(side, 0.0))
    y = cf.Periodic(tags=("bottom", "top"), translation=(0.0, side))
    start = lambda q: isentropic_vortex(q, 0.0)
    result = cf.solve_compressible_flow_2d(
        mesh, gas=UNIT_GAS, initial_mass_density=lambda q: start(q)[0],
        initial_velocity=lambda q: np.column_stack(start(q)[1:3]), initial_pressure=lambda q: start(q)[3],
        boundary_conditions={"left": x, "right": x, "bottom": y, "top": y}, end_time=side * periods,
        limiter=limiter)
    area = cell_areas(mesh)
    exact = isentropic_vortex(result.cell_centroids, side * periods)[0]
    return result, mesh, float(np.sum(area * np.abs(result.density[-1] - exact)) / np.sum(area))


def normal_shock(mach, rho1=1.4, p1=1.0, g=1.4):
    """(rho2, u2, p2) behind a shock moving at ``mach`` into gas at rest (rho1, p1), and the shock speed."""
    c1 = np.sqrt(g * p1 / rho1)
    m2 = mach * mach
    rho2 = rho1 * (g + 1) * m2 / ((g - 1) * m2 + 2)
    p2 = p1 * (2 * g * m2 - (g - 1)) / (g + 1)
    u2 = 2 * c1 * (m2 - 1) / ((g + 1) * mach)
    return (rho2, u2, p2), mach * c1


def channel_mesh(kind, nx, ny, height=1.0, seed=20261222):
    """Structured channels of nx x ny squares: "S" split along one diagonal (rectangle_mesh), "A" alternating
    diagonals (chequerboard), "X" crossed (a centre node, four triangles per square), "P" S with the interior nodes
    off the centreline moved by up to 0.2 h (fixed seed)."""
    h = height / ny
    base = rectangle_mesh(nx * h, height, nx, ny)
    if kind == "S":
        return base
    if kind == "P":
        p = base.nodes.copy()
        inner = ((p[:, 0] > 1e-9 * h) & (p[:, 0] < nx * h - 1e-9 * h) & (p[:, 1] > 1e-9 * h)
                 & (p[:, 1] < height - 1e-9 * h) & (np.abs(p[:, 1] - 0.5 * height) > 1e-9 * h))
        rng = np.random.default_rng(seed)
        p[inner] += 0.2 * h * rng.uniform(-1.0, 1.0, size=(int(inner.sum()), 2))
        return Mesh(p, base.triangles, base.boundary, base.boundary_edges, base.regions, base.region_names)
    nid = lambda i, j: j * (nx + 1) + i
    nodes, tris = [base.nodes], []
    count = len(base.nodes)
    for j in range(ny):
        for i in range(nx):
            a, b, c, d = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
            if kind == "A":
                tris += [[a, b, c], [a, c, d]] if (i + j) % 2 == 0 else [[a, b, d], [b, c, d]]
            elif kind == "X":
                nodes.append([[(i + 0.5) * h, (j + 0.5) * h]])
                m = count
                count += 1
                tris += [[a, b, m], [b, c, m], [c, d, m], [d, a, m]]
            else:
                raise ValueError(kind)
    return Mesh(np.concatenate(nodes), np.array(tris), base.boundary, base.boundary_edges)


def quirk(nx=200, ny=20, height=1.0, mach=6.0, travel=0.75, perturbation=1e-6, mesh_kind="S", **options):
    """Quirk's odd-even test: a planar shock moving down a channel of structured triangles (channel_mesh) whose
    centreline nodes are moved by +-1e-6 h alternately. Returns (result, shock speed)."""
    import galerkin.compressible_flow as cf
    h = height / ny
    mesh = channel_mesh(mesh_kind, nx, ny, height)
    p = mesh.nodes.copy()
    centre = np.flatnonzero(np.abs(p[:, 1] - 0.5 * height) < 1e-9 * h)
    column = np.round(p[centre, 0] / h).astype(int)
    p[centre, 1] += perturbation * h * np.where(column % 2 == 0, 1.0, -1.0)
    mesh = Mesh(p, mesh.triangles, mesh.boundary, mesh.boundary_edges, mesh.regions, mesh.region_names)
    (rho2, u2, p2), speed = normal_shock(mach)
    x0 = 5 * h
    behind = lambda x: x[:, 0] < x0
    bc = {"left": cf.SupersonicInflow(mass_density=rho2, prescribed_velocity=(u2, 0.0), pressure=p2),
          "right": cf.SupersonicOutflow(),
          "bottom": cf.SlipWall(), "top": cf.SlipWall()}
    result = cf.solve_compressible_flow_2d(
        mesh, gas=UNIT_GAS, initial_mass_density=lambda x: np.where(behind(x), rho2, 1.4),
        initial_velocity=lambda x: np.column_stack([np.where(behind(x), u2, 0.0), 0 * x[:, 0]]),
        initial_pressure=lambda x: np.where(behind(x), p2, 1.0), boundary_conditions=bc,
        end_time=travel * nx * h / speed, **options)
    return result, speed


def rotated_strip(angle, size, length=1.0, width=0.05):
    """An unstructured (Gmsh), perturbed 1 x 0.05 strip along the direction ``angle``; ends 'start'/'end', sides
    'side_a'/'side_b'."""
    d, n = np.array([np.cos(angle), np.sin(angle)]), np.array([-np.sin(angle), np.cos(angle)])
    corners = [(0.0, 0.0), tuple(length * d), tuple(length * d + width * n), tuple(width * n)]
    mesh = run_geo_2d(polygon_geo(corners, ("side_a", "end", "side_b", "start"), size), size)
    return perturbed(mesh, size)


def shock_tube_along(case, angle, size):
    """Toro test ``case`` along the direction ``angle`` on ``rotated_strip``; (result, mesh, exact rho)."""
    import galerkin.compressible_flow as cf
    left, right, end = TORO[case]
    d = np.array([np.cos(angle), np.sin(angle)])
    mesh = rotated_strip(angle, size)
    s = lambda x: x @ d
    on_left = lambda x: s(x) < 0.5
    bc = {"start": cf.SupersonicOutflow(), "end": cf.SupersonicOutflow(), "side_a": cf.SlipWall(),
          "side_b": cf.SlipWall()}
    speed = lambda x: np.where(on_left(x), left[1], right[1])
    result = cf.solve_compressible_flow_2d(
        mesh, gas=UNIT_GAS, initial_mass_density=lambda x: np.where(on_left(x), left[0], right[0]),
        initial_velocity=lambda x: speed(x)[:, None] * d[None, :],
        initial_pressure=lambda x: np.where(on_left(x), left[2], right[2]), boundary_conditions=bc, end_time=end)
    rho = riemann(left, right, 1.4, s(result.cell_centroids), end)[0]
    return result, mesh, rho


TURN = np.radians(10.0)
RUN = 0.7          # wall length after the turn


def _supersonic_corner(kind, size, end_time, mach=2.0, **options):
    """M = 2 flow (rho 1.4, p 1, c 1) along a wall that turns by 10 deg at x = 0.1 (wedge, compression) or x = 0.2
    (corner, expansion), in a domain 0.7 long after the turn and 1 high (Gmsh, unstructured)."""
    import galerkin.compressible_flow as cf
    x0, rise = (0.1, np.tan(TURN)) if kind == "wedge" else (0.2, -np.tan(TURN))
    points = [(0.0, 0.0), (x0, 0.0), (x0 + RUN, RUN * rise), (x0 + RUN, 1.0), (0.0, 1.0)]
    mesh = run_geo_2d(polygon_geo(points, ("wall", "wall", "outlet", "top", "inlet"), size), size)
    inflow = cf.SupersonicInflow(mass_density=1.4, prescribed_velocity=(mach, 0.0), pressure=1.0)
    bc = {"inlet": inflow, "top": inflow, "wall": cf.SlipWall(), "outlet": cf.SupersonicOutflow()}
    result = cf.solve_compressible_flow_2d(mesh, gas=UNIT_GAS, initial_mass_density=1.4,
                                           initial_velocity=(mach, 0.0), initial_pressure=1.0,
                                           boundary_conditions=bc, end_time=end_time, **options)
    return result, mesh, x0


def wedge_measures(result, mesh, x0, size):
    """(plateau p2/p1, shock angle in rad) of the wedge flow: the area-weighted mean pressure between the ramp and
    the exact shock (3 h margins, 0.5 to 0.95 after the leading edge), and the least-squares line through the
    crossings of p = (p1 + p2)/2 on vertical stations."""
    beta, ratio, _ = oblique_shock(2.0, TURN)
    x, y = result.cell_centroids.T
    p = result.pressure[-1]
    area = cell_areas(mesh)
    s = x - x0
    region = (s > 0.35) & (s < 0.65) & (y > s * np.tan(TURN) + 3 * size) & (y < s * np.tan(beta) - 3 * size)
    plateau = float(np.sum(area[region] * p[region]) / np.sum(area[region]))
    level = 0.5 * (1.0 + ratio)
    xs, ys = [], []
    for station in np.linspace(0.2, 0.6, 9):
        band = np.abs(s - station) < size
        order = np.argsort(y[band])
        yb, pb = y[band][order], p[band][order]
        above = np.flatnonzero((pb[:-1] >= level) & (pb[1:] < level))
        if len(above):
            k = above[-1]
            ys.append(yb[k] + (level - pb[k]) * (yb[k + 1] - yb[k]) / (pb[k + 1] - pb[k]))
            xs.append(station)
    slope = np.polyfit(xs, ys, 1)[0]
    return plateau, float(np.arctan(slope)), len(xs)


def fan_exact(mach=2.0, g=1.4):
    """Leading and trailing ray angles (rad, from the incoming flow direction) and the downstream Mach number of the
    centred expansion around the 10 deg corner, and M(ray angle) inside it."""
    from scipy.optimize import brentq
    m2 = prandtl_meyer_mach(mach, TURN, g)
    mu = lambda m: np.arcsin(1.0 / m)
    lead, trail = mu(mach), mu(m2) - TURN
    nu1 = prandtl_meyer(mach, g)

    def mach_at(phi):
        if phi >= lead:
            return mach
        if phi <= trail:
            return m2
        # ray angle phi = theta + mu(M), with the flow angle theta = -(nu(M) - nu1)
        return brentq(lambda m: -(prandtl_meyer(m, g) - nu1) + mu(m) - phi, mach, m2)
    return lead, trail, m2, mach_at


def corner_measures(result, mesh, x0, size, radii=(0.4, 0.5, 0.6)):
    """(downstream plateau Mach, fitted leading and trailing ray angles in rad) of the corner flow."""
    from scipy.optimize import least_squares
    lead, trail, m2, mach_at = fan_exact()
    x, y = result.cell_centroids.T
    mach = result.mach_number[-1]
    area = cell_areas(mesh)
    s = x - x0
    region = (s > 0.4) & (s < 0.65) & (y > -s * np.tan(TURN) + 3 * size) & (y < s * np.tan(trail) - 3 * size)
    plateau = float(np.sum(area[region] * mach[region]) / np.sum(area[region]))
    radius, phi = np.hypot(s, y), np.arctan2(y, s)
    samples = []
    for r in radii:
        ring = (np.abs(radius - r) < size) & (phi > -TURN + 0.05) & (phi < np.radians(50.0))
        samples.append((phi[ring], mach[ring]))
    angles = np.concatenate([a for a, _ in samples])
    values = np.concatenate([m for _, m in samples])
    exact = np.vectorize(mach_at)

    def misfit(q):
        a, b = q                                       # fitted leading and trailing ray angles
        mapped = lead + (angles - a) * (lead - trail) / (a - b)
        return exact(mapped) - values
    fit = least_squares(misfit, [lead, trail]).x
    return plateau, float(fit[0]), float(fit[1])


def nozzle_wall(x):
    """Upper wall of the slender nozzle: half-height 1 at the throat x = 4, parabolic on both sides, slopes <= 3 deg
    (1.104 at the inlet x = 0, 1.156 at the exit x = 10)."""
    k = np.where(x < 4.0, 0.0065, 0.0043)
    return 1.0 + k * (x - 4.0) ** 2


def area_mach(ratio, supersonic, g=1.4):
    """Mach number of the isentropic area-Mach relation A/A* = ``ratio``."""
    from scipy.optimize import brentq
    f = lambda m: (1 / m) * ((2 / (g + 1)) * (1 + 0.5 * (g - 1) * m * m)) ** ((g + 1) / (2 * (g - 1))) - ratio
    return brentq(f, 1.0 + 1e-12, 10.0) if supersonic else brentq(f, 1e-6, 1.0 - 1e-12)


def nozzle(size, end_time, outlet=None, **options):
    """Half of the slender nozzle (symmetry plane y = 0 as a slip wall), SubsonicInflow at x = 0 (p0 = 1,
    T0 = 1, R = 1), ``outlet`` (default SupersonicOutflow) at x = 10 (Gmsh, unstructured; the wall as a polyline of 41 points), started
    from the quasi-1D isentropic flow."""
    import galerkin.compressible_flow as cf
    xs = np.linspace(10.0, 0.0, 41)
    points = [(0.0, 0.0), (10.0, 0.0)] + [(float(x), float(nozzle_wall(x))) for x in xs]
    sides = ["axis", "outlet"] + ["wall"] * (len(xs) - 1) + ["inlet"]
    mesh = run_geo_2d(polygon_geo(points, sides, size), size)
    gas = UNIT_GAS

    def start(x):
        """The quasi-1D isentropic flow (subsonic before the throat, supersonic after) as the initial state."""
        ratio = nozzle_wall(x[:, 0])
        mach = np.array([area_mach(a, xx > 4.0) if abs(a - 1.0) > 1e-12 else 1.0 for a, xx in zip(ratio, x[:, 0])])
        temp = 1.0 / (1 + 0.2 * mach ** 2)
        return temp, mach * np.sqrt(1.4 * temp)
    bc = {"inlet": cf.SubsonicInflow(total_pressure=1.0, total_temperature=1.0, flow_direction=(1.0, 0.0)),
          "outlet": outlet or cf.SupersonicOutflow(), "wall": cf.SlipWall(),
          "axis": cf.SlipWall()}
    result = cf.solve_compressible_flow_2d(
        mesh, gas=gas, initial_mass_density=lambda x: start(x)[0] ** 2.5,
        initial_velocity=lambda x: np.column_stack([start(x)[1], 0 * x[:, 0]]),
        initial_pressure=lambda x: start(x)[0] ** 3.5, boundary_conditions=bc, end_time=end_time, **options)
    return result, mesh


def lax_liu3(n, **options):
    """Lax and Liu's configuration 3 on n x n split squares of [0, 1]^2 to t = 0.3, extrapolation on all sides."""
    import galerkin.compressible_flow as cf
    mid, speed = 0.532258064516129, 1.206045378311055
    states = np.array([[1.5, 0.0, 0.0, 1.5], [mid, speed, 0.0, 0.3], [0.137992831541219, speed, speed,
                                                                     0.029032258064516], [mid, 0.0, speed, 0.3]])

    def pick(x, q):
        right, top = x[:, 0] >= 0.5, x[:, 1] >= 0.5
        k = np.where(top, np.where(right, 0, 1), np.where(right, 3, 2))
        return states[k, q]
    out = cf.SupersonicOutflow()
    result = cf.solve_compressible_flow_2d(
        rectangle_mesh(1.0, 1.0, n, n), gas=UNIT_GAS, initial_mass_density=lambda x: pick(x, 0),
        initial_velocity=lambda x: np.column_stack([pick(x, 1), pick(x, 2)]), initial_pressure=lambda x: pick(x, 3),
        boundary_conditions={"left": out, "right": out, "bottom": out, "top": out}, end_time=0.3, **options)
    return result


def stored_grid_at(grid, points):
    """Bilinear interpolation of a cell-centred n x n grid on [0, 1]^2 (index [i, j] at x_i, y_j) at points."""
    from scipy.interpolate import RegularGridInterpolator
    n = grid.shape[0]
    centres = (np.arange(n) + 0.5) / n
    return RegularGridInterpolator((centres, centres), np.asarray(grid, dtype=float), bounds_error=False,
                                   fill_value=None)(points)


#: post hoc (2026-12-24, not the gate): the L1 errors of rho at n = 64. An order from two coarse levels lets a defect pass that is small
#: beside their errors, and the ladder's finest pair, 64 -> 128, is a study run
VORTEX_64 = {("none", False): 1.19048e-3, ("none", True): 1.25036e-3,
             ("venkatakrishnan", False): 1.18814e-3, ("venkatakrishnan", True): 1.24974e-3}


def vortex_ladder(limiter, jitter, record_property, levels=(32, 64, 128)):
    """V1's ladder: L1 errors of rho and the observed orders, each level recorded; the error at n = 64 is that of ``VORTEX_64`` to 1 %."""
    import time
    errors = []
    for n in levels:
        start = time.perf_counter()
        result, _mesh, error = vortex_run(n, limiter, jitter=jitter)
        errors.append(error)
        if n == 64:
            assert abs(error / VORTEX_64[limiter, jitter] - 1) <= 0.01, error
        record_property(f"n{n}", {"l1_rho": error, "steps": result.step_count,
                                  "seconds": round(time.perf_counter() - start, 1),
                                  "first_order_cells": result.first_order_cells})
    orders = np.log2(np.array(errors[:-1]) / np.array(errors[1:]))
    record_property("orders", orders.tolist())
    return orders


def wall_layer_mesh(aspect, ny, nx=4, jitter=0.0, seed=20261222):
    """nx x ny split rectangles of height 1/ny and width aspect/ny over [0, nx aspect/ny] x [0, 1]; ``jitter`` moves
    the interior nodes by up to that fraction of the local cell size in each direction (fixed seed)."""
    dy = 1.0 / ny
    mesh = rectangle_mesh(nx * aspect * dy, 1.0, nx, ny)
    if not jitter:
        return mesh
    p = mesh.nodes.copy()
    on_boundary = np.zeros(len(p), dtype=bool)
    for e in mesh.boundary_edges.values():
        on_boundary[np.asarray(e).reshape(-1)] = True
    rng = np.random.default_rng(seed)
    k = int((~on_boundary).sum())
    p[~on_boundary] += jitter * rng.uniform(-1.0, 1.0, size=(k, 2)) * [aspect * dy, dy]
    return Mesh(p, mesh.triangles, mesh.boundary, mesh.boundary_edges, mesh.regions, mesh.region_names)


def wall_flux_errors(aspect, ny, jitter=0.0, nx=4):
    """N0: the lower wall's shear stress and heat flux for u = y + y^2/2, T = 1 + 0.3 y + 0.2 y^2 (p = 1, R = 1,
    mu = k = 1) against the exact values mu u'(0) = 1 and -k T'(0) = -0.3; the largest relative errors."""
    import galerkin.compressible_flow as cf
    mesh = wall_layer_mesh(aspect, ny, nx, jitter)
    width = nx * aspect / ny
    per = cf.Periodic(tags=("left", "right"), translation=(width, 0.0))
    bc = {"left": per, "right": per, "bottom": cf.NoSlipWall(prescribed_temperature=1.0), "top": cf.SlipWall()}
    temp = lambda y: 1.0 + 0.3 * y + 0.2 * y * y
    result = cf.solve_compressible_flow_2d(
        mesh, gas=UNIT_GAS, initial_mass_density=lambda x: 1.0 / temp(x[:, 1]),
        initial_velocity=lambda x: np.column_stack([x[:, 1] + 0.5 * x[:, 1] ** 2, 0 * x[:, 0]]),
        initial_pressure=1.0, boundary_conditions=bc, end_time=1e-12,
        transport_model=cf.ConstantTransport(dynamic_viscosity=1.0, thermal_conductivity=1.0))
    shear, heat = result.wall_shear_stress[0], result.inward_heat_flux[0]
    return float(np.abs(shear - 1.0).max()), float(np.abs(heat + 0.3).max() / 0.3)


def couette(ny, *, lower="isothermal", mach=0.5, reynolds=100.0, prandtl=0.72, end_time=20.0, **options):
    """Compressible Couette flow between y = 0 (fixed; isothermal at T_w = 1 or adiabatic) and y = 1 (moving at U,
    isothermal at T_w), periodic in x over 0.25; gamma 1.4, R 1, p = 1, constant mu (Re_H = rho_w U H / mu) and
    k = mu c_p / Pr; started from the exact steady state. Returns (result, exact u(y), exact T(y), U, mu, k)."""
    import galerkin.compressible_flow as cf
    cp = 3.5
    u_wall = mach * np.sqrt(1.4)
    mu = u_wall / reynolds
    k = mu * cp / prandtl
    rise = mu * u_wall * u_wall / (2.0 * k)
    if lower == "isothermal":
        temp = lambda y: 1.0 + rise * y * (1.0 - y)
        bottom = cf.NoSlipWall(prescribed_temperature=1.0)
    else:
        temp = lambda y: 1.0 + rise * (1.0 - y * y)
        bottom = cf.NoSlipWall()
    speed = lambda y: u_wall * y
    mesh = rectangle_mesh(0.25, 1.0, max(2, ny // 4), ny)
    per = cf.Periodic(tags=("left", "right"), translation=(0.25, 0.0))
    bc = {"left": per, "right": per, "bottom": bottom,
          "top": cf.NoSlipWall(prescribed_velocity=(u_wall, 0.0), prescribed_temperature=1.0)}
    result = cf.solve_compressible_flow_2d(
        mesh, gas=UNIT_GAS, initial_mass_density=lambda x: 1.0 / temp(x[:, 1]),
        initial_velocity=lambda x: np.column_stack([speed(x[:, 1]), 0 * x[:, 0]]), initial_pressure=1.0,
        boundary_conditions=bc, end_time=end_time,
        transport_model=cf.ConstantTransport(dynamic_viscosity=mu, thermal_conductivity=k), **options)
    return result, speed, temp, u_wall, mu, k


def shear_wave(n, *, jitter=False, amplitude=1e-3, mach=0.1, viscosity=0.01, end_time=0.625):
    """A decaying shear wave u = U + eps sin(2 pi y) in the periodic unit box (rho = 1, p = 1, gamma 1.4, R 1,
    constant mu, Pr 0.72); exact u = U + eps exp(-4 pi^2 nu t) sin(2 pi y). Returns (result, mesh, exact u at the
    centroids at the end, the fitted decay rate, the exact rate)."""
    import galerkin.compressible_flow as cf
    mesh = rectangle_mesh(1.0, 1.0, n, n)
    if jitter:
        mesh = perturbed(mesh, 1.0 / n)
    x = cf.Periodic(tags=("left", "right"), translation=(1.0, 0.0))
    y = cf.Periodic(tags=("bottom", "top"), translation=(0.0, 1.0))
    base = mach * np.sqrt(1.4)
    result = cf.solve_compressible_flow_2d(
        mesh, gas=UNIT_GAS, initial_mass_density=1.0,
        initial_velocity=lambda q: np.column_stack([base + amplitude * np.sin(2 * np.pi * q[:, 1]), 0 * q[:, 0]]),
        initial_pressure=1.0, boundary_conditions={"left": x, "right": x, "bottom": y, "top": y}, end_time=end_time,
        transport_model=cf.ConstantTransport(dynamic_viscosity=viscosity, thermal_conductivity=viscosity * 3.5 / 0.72))
    rate = 4 * np.pi ** 2 * viscosity
    yc = result.cell_centroids[:, 1]
    area = cell_areas(mesh)
    s = np.sin(2 * np.pi * yc)
    amp = [np.sum(area * (result.velocity[k][:, 0] - base) * s) / np.sum(area * s * s) for k in (0, -1)]
    fitted = float(np.log(amp[0] / amp[1]) / end_time)
    exact = base + amplitude * np.exp(-rate * end_time) * s
    return result, mesh, exact, fitted, rate


def similarity_plate(mach, prandtl=0.72, gamma=1.4, wall_temperature_ratio=None, sutherland=None, edge_temperature=1.0,
                     eta_max=12.0):
    """The compressible laminar flat-plate similarity solution (Howarth-Dorodnitsyn variables, eta = U/sqrt(2 xi)
    int rho dy, xi = rho_e mu_e U x): (C f'')' + f f'' = 0 and (C g'/Pr)' + f g' + [2m/(1+m) (1 - 1/Pr) C f' f'']' = 0,
    g = H/H_e, m = (gamma - 1) M^2 / 2, C = rho mu / (rho_e mu_e); mu from Sutherland's law (``sutherland`` = S in
    the units of edge_temperature), "constant" (constant mu) or None (mu ~ T, C = 1). ``wall_temperature_ratio``
    None: adiabatic wall.
    Returns c_f sqrt(Re_x), the wall heat flux into the gas q sqrt(Re_x) / (rho_e U c_p T_e), the wall temperature
    T_w / T_e."""
    from scipy.integrate import solve_bvp
    m = 0.5 * (gamma - 1) * mach ** 2
    a = 2 * m / (1 + m) * (1 - 1 / prandtl)

    def chap(theta):
        if sutherland == "constant":
            return 1.0 / theta                          # constant mu: C = rho / rho_e = T_e / T
        if sutherland is None:
            return np.ones_like(theta)
        s_ = sutherland / edge_temperature
        return np.sqrt(theta) * (1 + s_) / (theta + s_)

    def rhs(eta, y):
        f, fp, cfpp, gg, flux = y
        theta = np.maximum((1 + m) * gg - m * fp * fp, 1e-6)
        c = chap(theta)
        gp = (flux - a * fp * cfpp) * prandtl / c
        return np.vstack([fp, cfpp / c, -f * cfpp / c, gp, -f * gp])

    def bc(y0, y1):
        wall = y0[4] if wall_temperature_ratio is None else y0[3] - (wall_temperature_ratio / (1 + m))
        return np.array([y0[0], y0[1], y1[1] - 1.0, y1[3] - 1.0, wall])
    eta = np.linspace(0, eta_max, 400)
    guess = np.vstack([eta - 1.2 * (1 - np.exp(-eta)), 1 - np.exp(-eta), 0.47 * np.exp(-eta), np.ones_like(eta),
                       np.zeros_like(eta)])
    sol = solve_bvp(rhs, bc, eta, guess, tol=1e-10, max_nodes=100000)
    if not sol.success:
        raise RuntimeError(sol.message)
    y0 = sol.y[:, 0]
    return float(np.sqrt(2) * y0[2]), float(-(1 + m) * y0[4] / np.sqrt(2)), float((1 + m) * y0[3])


#: Sutherland's law for air as given by F. M. White, Viscous Fluid Flow (3rd ed., McGraw-Hill 2006), table 1-2:
#: mu_0 = 1.716e-5 Pa s at T_0 = 273 K, S = 111 K (the coefficients a user supplies; galerkin holds none)
WHITE_AIR = dict(reference_dynamic_viscosity=1.716e-5, reference_temperature=273.0, sutherland_temperature=111.0)


def plate_mesh(dy_wall, *, aspect=10.0, growth=1.1, height=0.5, lead=0.2, length=1.0):
    """A structured channel over [-lead, length] x [0, height], cells graded from dy_wall at y = 0 by ``growth`` up to
    the height, wall cells of width aspect * dy_wall; tags 'lead' (y = 0, x < 0), 'plate' (y = 0, x >= 0), 'inlet',
    'outlet', 'top'."""
    dx = aspect * dy_wall
    nl, npl = int(round(lead / dx)), int(round(length / dx))
    xs = np.concatenate([np.linspace(-lead, 0.0, nl + 1), np.linspace(0.0, length, npl + 1)[1:]])
    ys = [0.0]
    step = dy_wall
    while ys[-1] < height - 1e-12:
        ys.append(min(ys[-1] + step, height))
        step *= growth
    if height - ys[-2] < 0.5 * (ys[-2] - ys[-3]):    # no sliver at the top
        ys.pop(-2)
    ys = np.array(ys)
    nx, ny = len(xs) - 1, len(ys) - 1
    X, Y = np.meshgrid(xs, ys, indexing="xy")
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    nid = lambda i, j: j * (nx + 1) + i
    tris = []
    for j in range(ny):
        for i in range(nx):
            a, b, c, d = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
            tris += [[a, b, c], [a, c, d]]
    bottom = [[nid(i, 0), nid(i + 1, 0)] for i in range(nx)]
    edges = {"lead": np.array(bottom[:nl]), "plate": np.array(bottom[nl:]),
             "inlet": np.array([[nid(0, j), nid(0, j + 1)] for j in range(ny)]),
             "outlet": np.array([[nid(nx, j), nid(nx, j + 1)] for j in range(ny)]),
             "top": np.array([[nid(i, ny), nid(i + 1, ny)] for i in range(nx)])}
    boundary = {k: np.unique(v.ravel()) for k, v in edges.items()}
    return Mesh(nodes, np.array(tris), boundary, edges)


def plate(mach, reynolds, dy_wall, *, wall="adiabatic", law="sutherland", temperature=300.0, end_flows=2.0,
          aspect=10.0, length=1.0, wall_temperature_ratio=1.0, **options):
    """Laminar flat plate of length 1 m in air (gamma 1.4, R 287.05) at ``mach``, T_inf = 300 K, Re_L = ``reynolds``
    (the pressure is set by it); ``law`` "sutherland" (WHITE_AIR, Pr 0.72) or "constant" (mu, k of the free stream);
    ``wall`` "adiabatic" or "isothermal" (T_w = ``wall_temperature_ratio`` T_inf). Supersonic: inflow at the inlet,
    extrapolation at the top and
    outlet; subsonic: SubsonicInflow, and SubsonicOutflow at the top and outlet. Run for ``end_flows`` flow-through
    times. ``length`` > 1 continues the plate past x = 1 (Re_L stays based on 1 m). Returns (result, mesh,
    free-stream dict)."""
    import galerkin.compressible_flow as cf
    gas = cf.AIR
    g, r = gas.heat_capacity_ratio, gas.specific_gas_constant
    c = np.sqrt(g * r * temperature)
    u = mach * c
    suth = cf.SutherlandTransport(**WHITE_AIR, prandtl_number=0.72)
    mu = cf._coefficients(suth, np.array([temperature]), g * r / (g - 1))[0][0]
    rho = reynolds * mu / u
    p = rho * r * temperature
    transport = suth if law == "sutherland" else cf.ConstantTransport(
        dynamic_viscosity=mu, thermal_conductivity=mu * g * r / (g - 1) / 0.72)
    mesh = plate_mesh(dy_wall, aspect=aspect, length=length)
    plate_bc = cf.NoSlipWall() if wall == "adiabatic" else \
        cf.NoSlipWall(prescribed_temperature=wall_temperature_ratio * temperature)
    if mach > 1:
        inflow = cf.SupersonicInflow(mass_density=rho, prescribed_velocity=(u, 0.0), pressure=p)
        bc = {"inlet": inflow, "top": cf.SupersonicOutflow(), "outlet": cf.SupersonicOutflow()}
    else:
        t0 = temperature * (1 + 0.5 * (g - 1) * mach ** 2)
        p0 = p * (t0 / temperature) ** (g / (g - 1))
        bc = {"inlet": cf.SubsonicInflow(total_pressure=p0, total_temperature=t0, flow_direction=(1.0, 0.0)),
              "top": cf.SubsonicOutflow(pressure=p), "outlet": cf.SubsonicOutflow(pressure=p)}
    bc.update(lead=cf.SlipWall(), plate=plate_bc)
    result = cf.solve_compressible_flow_2d(
        mesh, gas=gas, initial_mass_density=rho, initial_velocity=(u, 0.0), initial_pressure=p,
        boundary_conditions=bc, end_time=end_flows * (0.2 + length) / u, transport_model=transport, **options)
    free = dict(rho=rho, u=u, p=p, T=temperature, mu=mu, c=c, cp=g * r / (g - 1), k=mu * g * r / (g - 1) / 0.72)
    if law == "sutherland":
        free["sutherland"] = WHITE_AIR["sutherland_temperature"]
    return result, mesh, free


def plate_edge_cf(result, free, x, cf_free, band=(0.06, 0.09)):
    """c_f sqrt(Re_x) normalized by the boundary-layer edge state (the mean of the cells over x +- 0.02 and
    y in ``band``, above the layer and below the leading-edge wave) instead of the free stream."""
    c = result.cell_centroids
    rho, u, temp = result.density[-1], result.velocity[-1][:, 0], result.temperature[-1]
    out = []
    for xi, value in zip(x, cf_free):
        sel = (np.abs(c[:, 0] - xi) < 0.02) & (c[:, 1] > band[0]) & (c[:, 1] < band[1])
        rho_e, u_e, t_e = rho[sel].mean(), u[sel].mean(), temp[sel].mean()
        scale = (free["rho"] * free["u"] ** 2) / (rho_e * u_e ** 2)
        mu_ratio = 1.0
        if "sutherland" in free:
            s_, t0 = free["sutherland"], free["T"]
            mu_ratio = (t_e / t0) ** 1.5 * (t0 + s_) / (t_e + s_)
        re_ratio = (rho_e * u_e / (free["rho"] * free["u"])) / mu_ratio
        out.append(value * scale * np.sqrt(re_ratio))
    return np.array(out)


def plate_measures(result, free, x_range=(0.2, 0.8)):
    """c_f sqrt(Re_x) (free-stream normalized), q sqrt(Re_x)/(rho U c_p T) and the wall temperature ratio (the
    centroids of the wall cells) along the plate, at the plate-edge midpoints within ``x_range``."""
    x = result.wall_edge_midpoints[:, 0]
    sel = (x >= x_range[0]) & (x <= x_range[1])
    re_x = free["rho"] * free["u"] * x[sel] / free["mu"]
    cf_ = 2 * result.wall_shear_stress[-1][sel] / (free["rho"] * free["u"] ** 2) * np.sqrt(re_x)
    q = result.inward_heat_flux[-1][sel] * np.sqrt(re_x) / (free["rho"] * free["u"] * free["cp"] * free["T"])
    return x[sel], cf_, q


def cylinder_geo(wall_size, far_size, box=(-6.0, 12.0, -6.0, 6.0)):
    """A .geo of the box minus the unit-diameter cylinder at the origin; tags inlet, outlet, top, bottom, cyl."""
    x0, x1, y0, y1 = (float(v) for v in box)
    return f"""SetFactory("OpenCASCADE");
Rectangle(1) = {{{x0!r}, {y0!r}, 0, {x1 - x0!r}, {y1 - y0!r}}};
Disk(2) = {{0, 0, 0, 0.5, 0.5}};
BooleanDifference(3) = {{ Surface{{1}}; Delete; }}{{ Surface{{2}}; Delete; }};
cyl() = Curve In BoundingBox{{-0.6, -0.6, -1, 0.6, 0.6, 1}};
inl() = Curve In BoundingBox{{{x0 - 0.1!r}, {y0 - 0.1!r}, -1, {x0 + 0.1!r}, {y1 + 0.1!r}, 1}};
out() = Curve In BoundingBox{{{x1 - 0.1!r}, {y0 - 0.1!r}, -1, {x1 + 0.1!r}, {y1 + 0.1!r}, 1}};
top() = Curve In BoundingBox{{{x0 - 0.1!r}, {y1 - 0.1!r}, -1, {x1 + 0.1!r}, {y1 + 0.1!r}, 1}};
bot() = Curve In BoundingBox{{{x0 - 0.1!r}, {y0 - 0.1!r}, -1, {x1 + 0.1!r}, {y0 + 0.1!r}, 1}};
Physical Curve("cyl") = {{cyl()}};
Physical Curve("inlet") = {{inl()}};
Physical Curve("outlet") = {{out()}};
Physical Curve("top") = {{top()}};
Physical Curve("bottom") = {{bot()}};
Physical Surface("gas") = {{3}};
Field[1] = Distance; Field[1].CurvesList = {{cyl()}};
Field[2] = Threshold; Field[2].InField = 1;
Field[2].SizeMin = {float(wall_size)!r}; Field[2].SizeMax = {float(far_size)!r};
Field[2].DistMin = 0.0; Field[2].DistMax = 6.0;
Background Field = 2;
Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromPoints = 0; Mesh.MeshSizeFromCurvature = 0;
Mesh.Algorithm = 6;
"""


def cylinder_compressible(reynolds, mach, mesh, end_time, *, inlet="total", outputs=20, **options):
    """Steady cylinder flow (D = 1, U = 1, rho = 1, gamma 1.4, R 1; constant mu = 1/Re, Pr 0.72): at the inlet
    SubsonicInflow (``inlet`` "total", the free stream's totals), SubsonicVelocityInflow ("velocity", U and T) or
    SubsonicMassFluxInflow ("mass_flux", rho U along x and T),
    SubsonicOutflow at the free-stream pressure, the top and bottom moving with the free stream, an adiabatic
    cylinder. Returns (result, drag coefficient from the wall traction at the end, history of it)."""
    import galerkin.compressible_flow as cf
    c = 1.0 / mach
    p = c * c / 1.4
    t_inf = p                                         # R = 1, rho = 1
    t0 = t_inf * (1 + 0.2 * mach ** 2)
    p0 = p * (t0 / t_inf) ** 3.5
    mu = 1.0 / reynolds
    stream = cf.NoSlipWall(prescribed_velocity=(1.0, 0.0))
    if inlet == "total":
        inflow = cf.SubsonicInflow(total_pressure=p0, total_temperature=t0, flow_direction=(1.0, 0.0))
    elif inlet == "velocity":
        inflow = cf.SubsonicVelocityInflow(prescribed_velocity=(1.0, 0.0), prescribed_temperature=t_inf)
    elif inlet == "mass_flux":
        inflow = cf.SubsonicMassFluxInflow(mass_flux=1.0, flow_direction=(1.0, 0.0), prescribed_temperature=t_inf)
    else:
        raise ValueError(f"inlet must be 'total', 'velocity' or 'mass_flux', not {inlet!r}")
    bc = {"inlet": inflow,
          "outlet": cf.SubsonicOutflow(pressure=p), "top": stream, "bottom": stream, "cyl": cf.NoSlipWall()}
    times = np.linspace(0.0, end_time, outputs + 1)[1:]
    result = cf.solve_compressible_flow_2d(
        mesh, gas=UNIT_GAS, initial_mass_density=1.0, initial_velocity=(1.0, 0.0), initial_pressure=p,
        boundary_conditions=bc, end_time=end_time, output_times=times,
        transport_model=cf.ConstantTransport(dynamic_viscosity=mu, thermal_conductivity=mu * 3.5 / 0.72), **options)
    mid = result.wall_edge_midpoints
    on_cyl = np.hypot(mid[:, 0], mid[:, 1]) < 0.6
    lengths = _wall_edge_lengths(mesh, mid)
    drag = np.array([2.0 * np.sum(lengths[on_cyl] * result.wall_traction[k][on_cyl, 0])
                     for k in range(len(result.time))])
    return result, float(drag[-1]), drag


def recirculation_length(points, axial_velocity, radius=0.5, x_max=8.0):
    """L_r/D behind a cylinder of diameter 1 at the origin: from the rear point (radius, 0) to the first point on
    the wake axis y = 0 where u, interpolated linearly from the given points, turns from negative to non-negative
    (0 if u is not negative right behind the cylinder)."""
    from scipy.interpolate import LinearNDInterpolator
    x = np.arange(radius + 0.005, x_max, 0.005)
    u = LinearNDInterpolator(np.asarray(points), np.asarray(axial_velocity))(np.column_stack([x, 0 * x]))
    ok = np.isfinite(u)
    x, u = x[ok], u[ok]
    if len(u) == 0 or u[0] >= 0:
        return 0.0
    k = int(np.argmax(u >= 0))
    if u[k] < 0:
        return float("nan")
    xs = x[k - 1] + (x[k] - x[k - 1]) * (-u[k - 1]) / (u[k] - u[k - 1])
    return float(xs - radius)


def _wall_edge_lengths(mesh, midpoints):
    edges = np.concatenate([np.asarray(e).reshape(-1, 2) for e in mesh.boundary_edges.values()])
    mids = 0.5 * (mesh.nodes[edges[:, 0]] + mesh.nodes[edges[:, 1]])
    from scipy.spatial import cKDTree
    k = cKDTree(mids).query(midpoints)[1]
    return np.linalg.norm(mesh.nodes[edges[k, 0]] - mesh.nodes[edges[k, 1]], axis=1)


def cylinder_incompressible(reynolds, mesh):
    """The same cylinder with galerkin.navier_stokes (Taylor-Hood, incompressible, rho = 1, mu = 1/Re): velocity
    (1, 0) at the inlet, top and bottom, traction-free outlet; C_D = 2 F_x from the wall pressure and shear."""
    from galerkin.navier_stokes import solve_navier_stokes
    result = solve_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=1.0 / reynolds,
                                 prescribed_velocity={"inlet": (1.0, 0.0), "top": (1.0, 0.0), "bottom": (1.0, 0.0),
                                                      "cyl": (0.0, 0.0)})
    edges = np.asarray(mesh.boundary_edges["cyl"]).reshape(-1, 2)
    a, b = mesh.nodes[edges[:, 0]], mesh.nodes[edges[:, 1]]
    mid = 0.5 * (a + b)
    length = np.linalg.norm(b - a, axis=1)
    n = -mid / np.linalg.norm(mid, axis=1)[:, None]                 # outward of the fluid: into the cylinder
    t = (b - a) / length[:, None]                                   # wall_shear_stress is along the listed edges
    p = result.pressure
    p_edge = 0.5 * (p[edges[:, 0]] + p[edges[:, 1]])
    shear = np.asarray(result.wall_shear_stress["cyl"])
    force = np.sum(length[:, None] * (p_edge[:, None] * n + shear[:, None] * t), axis=0)
    return result, float(2.0 * force[0]), float(2.0 * np.sum(length * shear * t[:, 0]))
