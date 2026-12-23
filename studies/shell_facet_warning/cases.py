import sys
import numpy as np
import galerkin.mesh as gm
from galerkin.mesh import ShellMesh, parametric_shell_mesh
from galerkin.shell import solve_shell
from indicators import chi, omega
_ALT = gm._structured


def _one(nu, nv):
    m = gm.rectangle_mesh(1.0, 1.0, int(nu), int(nv))
    return m.nodes, m.triangles, m.boundary_edges


def grid(f, u, v, nx, ny, cut):
    gm._structured = _one if cut == "one" else _ALT
    try:
        return parametric_shell_mesh(f, u_range=u, v_range=v, nx=nx, ny=ny)
    finally:
        gm._structured = _ALT


def vertex_areas(mesh):
    p = mesh.nodes[mesh.triangles]
    a = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 6
    return np.bincount(mesh.triangles.ravel(), np.repeat(a, 3), len(mesh.nodes))


def report(mesh, got, exact, h):
    e = np.abs(got / exact - 1)
    w = vertex_areas(mesh)
    out = dict(e=float(e.max()), rms=float(np.sqrt((w * e**2).sum() / w.sum())), lo=float((got / exact).min()),
               hi=float((got / exact).max()))
    return {**out, **chi(mesh.nodes, mesh.triangles, h), **omega(mesh.nodes, mesh.triangles)}


def c1(rh, n, cut, nx=None, nt=None, nu=0.3):
    """Cylinder R = 1 about x, arc 90 deg, axial length pi/2 (square cells); p outward; x = 0 a symmetry plane, x = L free."""
    h = 1 / rh
    L = np.pi / 2
    f = lambda q: np.stack([q[:, 0], np.sin(q[:, 1]), np.cos(q[:, 1])], 1)
    m = grid(f, (0, L), (0, np.pi / 2), nx or n, nt or n, cut)
    held = {"left": ["ux", "ry", "rz"], "bottom": ["uy", "rx", "rz"], "top": ["uz", "rx", "ry"]}
    r = solve_shell(m, youngs_modulus=1.0, poisson_ratio=nu, thickness=h, held=held,
                    traction=lambda x: np.stack([0 * x[:, 0], x[:, 1], x[:, 2]], 1) / np.hypot(x[:, 1], x[:, 2])[:, None])
    N = m.nodes * [0, 1, 1]
    un = (r.displacement[:len(m.nodes)] * N).sum(1)
    return m, report(m, un, np.full(len(un), 1 / h), h)


def c2(rh, n, cut, nu=0.3):
    """Sphere R = 1, polar angle 45..90 deg, 90 deg of longitude; the 45 deg edge has the exact membrane displacement."""
    h = 1 / rh
    w = (1 - nu) / (2 * h)
    f = lambda q: np.stack([np.sin(q[:, 0]) * np.cos(q[:, 1]), np.sin(q[:, 0]) * np.sin(q[:, 1]), np.cos(q[:, 0])], 1)
    m = grid(f, (np.pi / 4, np.pi / 2), (0, np.pi / 2), n, n, cut)
    held = {"right": ["uz", "rx", "ry"], "bottom": ["uy", "rx", "rz"], "top": ["ux", "ry", "rz"]}
    r = solve_shell(m, youngs_modulus=1.0, poisson_ratio=nu, thickness=h, held=held,
                    prescribed={"left": (lambda x: w * x / np.linalg.norm(x, axis=1)[:, None], lambda x: 0 * x)},
                    traction=lambda x: x / np.linalg.norm(x, axis=1)[:, None])
    un = (r.displacement[:len(m.nodes)] * m.nodes).sum(1)
    return m, report(m, un, np.full(len(un), w), h)
