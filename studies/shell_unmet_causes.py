# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Causes of four shell criteria recorded as registered, not met (docs/packages/galerkin/shell.md).

Diagnostic only: it asserts nothing and required CI never runs it. Run from the repository root:

    python studies/shell_unmet_causes.py sphere    # sphere octant: R/h sweep, drilling scale, location, no pole fan
    python studies/shell_unmet_causes.py cylinder  # [0/90/90/0] cylinder: n_x and n_theta sweeps, location
    python studies/shell_unmet_causes.py rounding  # [0/90/90/0] free expansion at 30 deg and the bimetal twist

The drilling scale and the extended-precision refinement patch private functions inside this process only. Those functions
have since changed name, and since 2026-12-23 the solver corrects its answers through the strains, so the recorded numbers are
reproduced by a checkout of 2351e27d3 and not by the present code.
rounding: the original cases (a corner vertex clamped for the free expansion, the centre for the bimetal;
mesh 16 x 16 on a plane rotated by scipy Rotation.random(random_state=0) and shifted), then 1e-15 random
load noise, a residual refinement in numpy.longdouble, the same cases on z = 0, one-ulp node-coordinate
noise and other rotations (post hoc), and a symmetric one-ulp perturbation of every stored entry of the
assembled system. The same cases with the centre clamped instead of the corner (rebuilt before the
original setup was known) are printed last.
"""
import inspect
import sys
import textwrap

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.spatial.transform import Rotation

sys.path.insert(0, "tests/galerkin")

from test_laminated_shell import OFFSET, ROT, bimetal, plies  # noqa: E402

from galerkin import shell as sh  # noqa: E402
from galerkin._plate_common import bending_operator  # noqa: E402
from galerkin.laminated_plate import laminate_stiffness  # noqa: E402
from galerkin.mesh import ShellMesh, parametric_shell_mesh, rectangle_mesh  # noqa: E402
from galerkin.shell import planar_shell_mesh, solve_laminated_shell, solve_shell  # noqa: E402

# ---------------------------------------------------------------- sphere
SPHERE_HELD = {"right": ("uz", "rx", "ry"), "bottom": ("uy", "rx", "rz"), "top": ("ux", "ry", "rz")}
_ORIGINAL_STIFFNESS = sh._element_stiffness
_SOURCE = textwrap.dedent(inspect.getsource(_ORIGINAL_STIFFNESS)).replace(
    "(g * h * area)[:, None, None]", "(DRILL * g * h * area)[:, None, None]")
_NS = dict(sh.__dict__)
exec(_SOURCE, _NS)  # noqa: S102 - the shipped function with a drilling multiplier, in this process only


def sphere(n, h=0.01, e=1e6, nu=0.3, p=1.0, drill=None):
    mesh = parametric_shell_mesh(
        lambda q: np.stack([np.sin(q[:, 0]) * np.cos(q[:, 1]), np.sin(q[:, 0]) * np.sin(q[:, 1]), np.cos(q[:, 0])], 1),
        u_range=(0.0, np.pi / 2), v_range=(0.0, np.pi / 2), nx=n, ny=n)
    if drill is not None:
        _NS["DRILL"] = drill
        sh._element_stiffness = _NS["_element_stiffness"]
    try:
        res = solve_shell(mesh, youngs_modulus=e, poisson_ratio=nu, thickness=h, gauge_pressure=p, held=SPHERE_HELD)
    finally:
        sh._element_stiffness = _ORIGINAL_STIFFNESS
    ur = np.einsum("nc,nc->n", res.displacement[:len(mesh.nodes)], mesh.nodes)
    exact = -p * (1 - nu) / (2 * e * h)
    return mesh, np.abs(ur - exact) / abs(exact)


def run_sphere():
    for n in (16, 32):
        for h in (0.04, 0.01, 0.0025):
            err = sphere(n, h=h)[1].max()
            print(f"sphere n {n}, R/h {1 / h:g}: max error {err:.4g}; error / (R/h) {err * h:.4g}")
    for drill in (1.0, 1e-4, 1e2):
        print(f"sphere drilling modulus x{drill:g}: n 16 {sphere(16, drill=drill)[1].max():.4g}, "
              f"n 32 {sphere(32, drill=drill)[1].max():.4g}")
    mesh, err = sphere(32)
    polar = np.degrees(np.arccos(np.clip(mesh.nodes[:, 2], -1, 1)))
    for lo, hi in ((0, 10), (10, 45), (45, 80), (80, 90.1)):
        band = (polar >= lo) & (polar < hi)
        print(f"sphere n 32, polar angle {lo}-{hi} deg: max error {err[band].max():.3g}")
    for n in (16, 32):                                   # post hoc: an octant without a pole fan
        grid_mesh, grid_err = sphere(n)
        away = grid_err[np.degrees(np.arccos(np.clip(grid_mesh.nodes[:, 2], -1, 1))) >= 10].max()
        octant = _cube_octant(n // 2)
        print(f"(post hoc) n {n}: grid away from the pole {away:.4g}; octant without a pole fan "
              + ", ".join(f"R/h {1 / h:g}: {_sphere_error(octant, h).max():.4g}" for h in (0.04, 0.01, 0.0025)))


def _cube_octant(m):
    """Three cube faces {x = 1}, {y = 1}, {z = 1} over [0, 1]^2 projected on the unit sphere, m cells a side."""
    points, index, triangles = [], {}, []

    def node(p):
        q = tuple(np.round(p / np.linalg.norm(p), 14))
        if q not in index:
            index[q] = len(points)
            points.append(q)
        return index[q]

    for axis in range(3):
        u, v = [a for a in range(3) if a != axis]
        grid = {}
        for i in range(m + 1):
            for j in range(m + 1):
                p = np.zeros(3)
                p[axis], p[u], p[v] = 1.0, i / m, j / m
                grid[i, j] = node(p)
        for i in range(m):
            for j in range(m):
                a, b, c, d = grid[i, j], grid[i + 1, j], grid[i + 1, j + 1], grid[i, j + 1]
                triangles += [(a, b, c), (a, c, d)] if (i + j) % 2 == 0 else [(a, b, d), (b, c, d)]
    nodes, triangles = np.array(points), np.array(triangles)
    p = nodes[triangles]
    inward = np.einsum("tc,tc->t", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p.mean(axis=1)) < 0
    triangles[inward] = triangles[inward][:, [0, 2, 1]]
    count = {}
    for t in triangles:
        for e in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            count[tuple(sorted(e))] = count.get(tuple(sorted(e)), 0) + 1
    boundary = np.array([e for e, k in count.items() if k == 1])
    tags = {name: boundary[np.all(np.abs(nodes[boundary][:, :, axis]) < 1e-12, axis=1)]
            for name, axis in (("right", 2), ("bottom", 1), ("top", 0))}
    return ShellMesh(nodes, triangles, tags)


def _sphere_error(mesh, h, e=1e6, nu=0.3, p=1.0):
    res = solve_shell(mesh, youngs_modulus=e, poisson_ratio=nu, thickness=h, gauge_pressure=p, held=SPHERE_HELD)
    ur = np.einsum("nc,nc->n", res.displacement[:len(mesh.nodes)], mesh.nodes)
    exact = -p * (1 - nu) / (2 * e * h)
    return np.abs(ur - exact) / abs(exact)


# ---------------------------------------------------------------- cross-ply cylinder
CYLINDER_HELD = {"left": ("ux", "ry", "rz"), "right": ("ux", "ry", "rz"), "bottom": ("uz", "rx", "ry"),
                 "top": ("uy", "rx", "rz")}


def run_cylinder(h=0.01, p=1.0):
    a = np.asarray(laminate_stiffness(plies((0, 90, 90, 0), h)).extensional_stiffness)
    registered = p * a[0, 0] / (a[0, 0] * a[1, 1] - a[0, 1] ** 2)
    held = p / a[1, 1]
    print(f"cylinder references: registered (N_x = 0) {registered:.6g}, u_x held {held:.6g}, "
          f"apart {abs(registered - held) / registered:.2e}")
    for nx, nt in ((32, 32), (64, 32), (128, 32), (128, 8), (128, 16), (128, 64)):
        mesh = parametric_shell_mesh(lambda q: np.stack([q[:, 0], np.cos(q[:, 1]), np.sin(q[:, 1])], 1),
                                     u_range=(0.0, 1.0), v_range=(0.0, np.pi / 2), nx=nx, ny=nt)
        res = solve_laminated_shell(mesh, layers=plies((0, 90, 90, 0), h), material_axis=np.array([1.0, 0, 0]),
                                    gauge_pressure=p, held=CYLINDER_HELD)
        nn = len(mesh.nodes)
        w = np.einsum("nc,nc->n", res.displacement[:nn], np.c_[np.zeros(nn), mesh.nodes[:, 1:]])
        w = np.sign(w.mean()) * w
        err = np.abs(w - held) / held
        ends = (mesh.nodes[:, 0] < 0.1) | (mesh.nodes[:, 0] > 0.9)
        print(f"cylinder n_x {nx}, n_theta {nt} (R dtheta / dx {(np.pi / 2 / nt) * nx:.3g}): against registered "
              f"{np.abs(w - registered).max() / registered:.3g}, "
              f"against u_x held {err.max():.3g} (ends {err[ends].max():.3g}, middle {err[~ends].max():.3g})")


# ---------------------------------------------------------------- free expansion and bimetal twist
def crossply_strain(h=0.01, dt=100.0):
    """eps_T = A^-1 N_T of [0/90/90/0] by hand: equal in both in-plane directions (A11 = A22)."""
    e1, e2, nu12, g12 = 25e6, 1e6, 0.25, 0.5e6
    d = 1 - nu12 * nu12 * e2 / e1
    q0 = np.array([[e1 / d, nu12 * e2 / d, 0], [nu12 * e2 / d, e2 / d, 0], [0, 0, g12]])
    a0 = np.array([1e-6, 3e-6, 0.0])
    q90, a90 = q0[[1, 0, 2]][:, [1, 0, 2]], a0[[1, 0, 2]]
    nt = h / 4 * (2 * q0 @ a0 + 2 * q90 @ a90)
    return np.linalg.solve(np.asarray(laminate_stiffness(plies((0, 90, 90, 0), h)).extensional_stiffness), nt) * dt


def _plane(rot, off, rng=None):
    m = rectangle_mesh(1.0, 1.0, 16, 16)
    mesh = planar_shell_mesh(m, orientation=rot, offset=off)
    if rng is not None:
        nodes = mesh.nodes + np.spacing(np.abs(mesh.nodes)) * rng.choice([-1.0, 0.0, 1.0], size=mesh.nodes.shape)
        mesh = ShellMesh(nodes, mesh.triangles, mesh.boundary_edges)
    centre = int(np.argmin(np.hypot(m.nodes[:, 0] - 0.5, m.nodes[:, 1] - 0.5)))
    return mesh, centre


def free_expansion(rot=ROT, off=OFFSET, temperature=100.0, support="corner", rng=None):
    """Errors of u (relative to max |exact|) and theta (relative to max |eps_T|)."""
    mesh, centre = _plane(rot, off, rng)
    a = 0 if support == "corner" else centre
    axis = rot @ np.array([np.cos(np.pi / 6), np.sin(np.pi / 6), 0.0])
    res = solve_laminated_shell(mesh, layers=plies((0, 90, 90, 0), 0.01), material_axis=axis,
                                temperature_change=temperature, held_vertices={a: "clamped"})
    eps = crossply_strain()
    points = np.vstack([mesh.nodes, 0.5 * (mesh.nodes[res.edges[:, 0]] + mesh.nodes[res.edges[:, 1]])])
    exact = eps[0] * (points - mesh.nodes[a])
    return np.abs(res.displacement - exact).max() / np.abs(exact).max(), np.abs(res.rotation).max() / np.abs(eps).max()


def twist(h, rot=ROT, off=OFFSET, temperature=100.0, rng=None):
    """max |k_xy| over facets (tensor component, in the plane's axes) over the mean |k_xx|."""
    mesh, centre = _plane(rot, off, rng)
    res = solve_laminated_shell(mesh, layers=bimetal(h), material_axis=rot[:, 0], temperature_change=temperature,
                                held_vertices={centre: "clamped"})
    geo = sh._ShellGeometry(mesh)
    x = np.hstack([res.displacement, res.rotation]).ravel()
    gd = (6 * geo.p2[:, :, None] + np.arange(6)).reshape(len(geo.tri), 36)
    local = np.einsum("tai,ti->ta", sh._local_operator(geo), x[gd])
    kv = np.einsum("tai,ti->ta", bending_operator(geo.p2_gradients(np.full((1, 3), 1 / 3)))[:, 0], local[:, 3:15])
    k = np.zeros((len(kv), 2, 2))
    k[:, 0, 0], k[:, 1, 1], k[:, 0, 1] = kv[:, 0], kv[:, 1], kv[:, 2] / 2
    k[:, 1, 0] = k[:, 0, 1]
    r = np.einsum("tai,ib->tba", geo.frame[:, :2], rot[:, :2])
    kp = np.einsum("tab,tbc,tdc->tad", r, k, r)
    return np.abs(kp[:, 0, 1]).max() / np.abs(kp[:, 0, 0]).mean()


_SOLVE = sh.solve_refined


def _longdouble_refined(matrix, rhs, steps=3):
    x = _SOLVE(matrix, rhs)
    lu = spla.splu(matrix.tocsc())
    m = matrix.tocsr()
    data = m.data.astype(np.longdouble)
    rows = np.repeat(np.arange(m.shape[0]), np.diff(m.indptr))
    for _ in range(steps):
        xl = x.astype(np.longdouble)
        product = np.zeros(m.shape[0], dtype=np.longdouble)
        np.add.at(product, rows, data * xl[m.indices])
        x = (xl + lu.solve((rhs.astype(np.longdouble) - product).astype(float)).astype(np.longdouble)).astype(float)
    return x


def _perturbed(rng):
    def solve(matrix, rhs, steps=3):
        m = matrix.tocoo()
        key = np.minimum(m.row, m.col).astype(np.int64) * m.shape[0] + np.maximum(m.row, m.col)
        _, inverse = np.unique(key, return_inverse=True)
        sign = rng.choice([-1.0, 1.0], size=inverse.max() + 1)[inverse]
        return _SOLVE(sp.csc_matrix((m.data + sign * np.spacing(np.abs(m.data)), (m.row, m.col)), shape=m.shape),
                      rhs, steps)
    return solve


def _with(solver, call):
    sh.solve_refined = solver
    try:
        return call()
    finally:
        sh.solve_refined = _SOLVE


def run_rounding():
    rng = np.random.default_rng(5)
    noise = lambda: (lambda q: 100.0 * (1.0 + 1e-15 * rng.standard_normal(len(q))))  # noqa: E731
    cases = [("free expansion (u, theta)", lambda **k: free_expansion(**k)),
             ("bimetal twist a/h 100", lambda **k: twist(0.01, **k)),
             ("bimetal twist a/h 10", lambda **k: twist(0.1, **k))]
    for label, case in cases:
        fmt = lambda v: "/".join(f"{x:.3g}" for x in np.atleast_1d(v))  # noqa: E731
        base = case()
        print(f"{label}: rotated plane {fmt(base)}; z = 0 {fmt(case(rot=np.eye(3), off=np.zeros(3)))}")
        print(f"   1e-15 load noise: {', '.join(fmt(case(temperature=noise())) for _ in range(5))}")
        print(f"   longdouble residual refinement: {fmt(_with(_longdouble_refined, case))}")
        moved = [fmt(_with(_perturbed(np.random.default_rng(100 + d)), case)) for d in range(5)]
        print(f"   one-ulp perturbation of every stored entry: {', '.join(moved)}")
        print(f"   (post hoc) one-ulp node noise: {', '.join(fmt(case(rng=np.random.default_rng(11 + d))) for d in range(4))}")
        print(f"   (post hoc) other rotations: "
              f"{', '.join(fmt(case(rot=Rotation.random(random_state=s).as_matrix())) for s in range(1, 5))}")
    print("rebuilt case, centre clamped: free expansion " + "/".join(f"{x:.3g}" for x in free_expansion(support="centre")))


if __name__ == "__main__":
    commands = {"sphere": run_sphere, "cylinder": run_cylinder, "rounding": run_rounding}
    for arg in sys.argv[1:] or ["sphere", "cylinder", "rounding"]:
        commands[arg]()
