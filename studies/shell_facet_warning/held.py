import json, sys, time
import numpy as np
from galerkin.mesh import ShellMesh
from galerkin.shell import solve_shell
from cases import c1, grid, report, vertex_areas
from indicators import chi, omega


def frame(mesh, h):
    return {**chi(mesh.nodes, mesh.triangles, h), **omega(mesh.nodes, mesh.triangles)}


def vector_error(mesh, u, ref, h):
    e = np.linalg.norm(u - ref, axis=1) / np.linalg.norm(ref, axis=1).max()
    w = vertex_areas(mesh)
    return dict(e=float(e.max()), rms=float(np.sqrt((w * e**2).sum() / w.sum())), **frame(mesh, h))


def h1(rh, n, cut="alt", k=0.07, nu=0.3):
    """The exact field is w n (n the unit normal, w constant), without rotation; holding global x and y does not hold
    the tangential displacement (a translation along z stays free), so the edges get the exact displacement."""
    h = 1 / (k * rh)
    w = (1 + nu) / (2 * k**2 * h)

    def normal(x):
        v = np.stack([-k * x[:, 1], -k * x[:, 0], np.ones(len(x))], 1)
        return v / np.linalg.norm(v, axis=1)[:, None]
    m = grid(lambda q: np.stack([q[:, 0], q[:, 1], k * q[:, 0] * q[:, 1]], 1), (-.5, .5), (-.5, .5), n, n, cut)
    r = solve_shell(m, youngs_modulus=1.0, poisson_ratio=nu, thickness=h, traction=normal,
                    prescribed={t: (lambda x: w * normal(x), lambda x: 0 * x) for t in ("left", "right", "bottom", "top")})
    return m, report(m, (r.displacement[:len(m.nodes)] * normal(m.nodes)).sum(1), np.full(len(m.nodes), w), h)


def h2(rh, n, cut="alt", nu=0.3):
    h = 1 / rh
    f = lambda q: np.stack([np.sin(q[:, 0]) * np.cos(q[:, 1]), np.sin(q[:, 0]) * np.sin(q[:, 1]), np.cos(q[:, 0])], 1)
    m = grid(f, (0, np.pi / 2), (0, np.pi / 2), n, n, cut)
    held = {"right": ["uz", "rx", "ry"], "bottom": ["uy", "rx", "rz"], "top": ["ux", "ry", "rz"]}
    r = solve_shell(m, youngs_modulus=1.0, poisson_ratio=nu, thickness=h, held=held,
                    traction=lambda x: x / np.linalg.norm(x, axis=1)[:, None])
    un = (r.displacement[:len(m.nodes)] * m.nodes).sum(1)
    out = report(m, un, np.full(len(un), (1 - nu) / (2 * h)), h)
    pole = np.argmin(np.linalg.norm(m.nodes - [0, 0, 1], axis=1))
    fan = np.unique(m.triangles[(m.triangles == pole).any(1)])
    out["e_away"] = float(np.abs(np.delete(un, fan) * 2 * h / (1 - nu) - 1).max())
    return m, out


def arch(x):
    """Pure bending of the arc (0, sin t, cos t), t from 0 (clamped), unit curvature change: u and rotation."""
    t = np.arctan2(x[:, 1], x[:, 2])
    # du/dt = phi ex x (0, cos t, -sin t), phi = t:  uy' = t sin t, uz' = t cos t
    return np.stack([0 * t, np.sin(t) - t * np.cos(t), np.cos(t) + t * np.sin(t) - 1], 1), np.stack([t, 0 * t, 0 * t], 1)


def h3(rh, n, cut="alt"):
    h = 1 / rh
    L = np.pi / 2
    m = grid(lambda q: np.stack([q[:, 0], np.sin(q[:, 1]), np.cos(q[:, 1])], 1), (0, L), (0, np.pi / 2), n, n, cut)
    r = solve_shell(m, youngs_modulus=1.0, poisson_ratio=0.0, thickness=h, held={"bottom": "clamped"},
                    prescribed={"top": (lambda x: arch(x)[0], lambda x: arch(x)[1])})
    return m, vector_error(m, r.displacement[:len(m.nodes)], arch(m.nodes)[0], h)


def _h4(rh, n, cut):
    h = 10 / rh
    f = lambda q: 10 * np.stack([np.sin(q[:, 0]) * np.cos(q[:, 1]), np.sin(q[:, 0]) * np.sin(q[:, 1]), np.cos(q[:, 0])], 1)
    m = grid(f, (np.radians(18), np.pi / 2), (0, np.pi / 2), n, n, cut)
    at = lambda p: int(np.argmin(np.linalg.norm(m.nodes - p, axis=1)))
    r = solve_shell(m, youngs_modulus=6.825e7, poisson_ratio=0.3, thickness=h,
                    force={at([10, 0, 0]): (h**3, 0, 0), at([0, 10, 0]): (0, -h**3, 0)},
                    held={"bottom": ["uy", "rx", "rz"], "top": ["ux", "ry", "rz"]}, held_vertices={at([10, 0, 0]): ["uz"]})
    return m, r.displacement[:len(m.nodes)], h


def _h5(rh, n, cut):
    h = 0.5 / rh
    m = grid(lambda q: np.stack([q[:, 0], q[:, 1], q[:, 0]**2 - q[:, 1]**2], 1), (-.5, .5), (-.5, .5), n, n, cut)
    r = solve_shell(m, youngs_modulus=2e11, poisson_ratio=0.3, thickness=h, traction=(0.0, 0.0, -8000 * h),
                    held={"left": "clamped"})
    return m, r.displacement[:len(m.nodes)], h


def h7a(rh, n): return c1(rh, n, "alt", nx=n, nt=5 * n)
def h7b(rh, n): return c1(rh, n, "alt", nx=5 * n, nt=n)


def h8_mesh(n):
    import meshine
    L = np.pi / 2
    d = meshine.Domain(size=L / n)
    d.add_region("p", meshine.rectangle(0, 0, L, L))
    g = meshine.generate(d, meshine.box_sides(0, L, 0, L))
    q, t = np.asarray(g.nodes, float), np.asarray(g.triangles, int)
    from galerkin import from_mesher
    b = from_mesher(g).boundary_edges
    return ShellMesh(np.stack([q[:, 0], np.sin(q[:, 1]), np.cos(q[:, 1])], 1), t, b), b


def h8(rh, n):
    h = 1 / rh
    m, b = h8_mesh(n)
    held = {"left": ["ux", "ry", "rz"], "bottom": ["uy", "rx", "rz"], "top": ["uz", "rx", "ry"]}
    r = solve_shell(m, youngs_modulus=1.0, poisson_ratio=0.3, thickness=h, held=held,
                    traction=lambda x: np.stack([0 * x[:, 0], x[:, 1], x[:, 2]], 1) / np.hypot(x[:, 1], x[:, 2])[:, None])
    un = (r.displacement[:len(m.nodes)] * m.nodes * [0, 1, 1]).sum(1)
    return m, report(m, un, np.full(len(un), 1 / h), h)


RH = (25, 50, 100, 200, 400, 800)
if __name__ == "__main__":
    case, cut = (sys.argv[1].split(":") + ["alt"])[:2]
    f = {"H1": h1, "H2": h2, "H3": h3, "H7a": h7a, "H7b": h7b, "H8": h8}[case]
    for n in [int(x) for x in (sys.argv[2] if len(sys.argv) > 2 else "8,16,32").split(",")]:
        for rh in RH:
            t = time.time()
            _, r = f(rh, n, cut) if case in ("H1", "H2", "H3") else f(rh, n)
            print(json.dumps(dict(case=case, cut=cut, n=n, rh=rh, **r, s=round(time.time() - t, 1))), flush=True)
