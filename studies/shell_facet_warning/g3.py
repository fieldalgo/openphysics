"""Engine-level cases of registration 3: fields at n = 8, 16, 32 and references; the comparison is the product's."""
import json, sys, time, numpy as np
import cases, held
from cases import grid
from galerkin.mesh import rectangle_mesh
from galerkin.shell import solve_shell, solve_laminated_shell
from galerkin.mindlin_plate import solve_mindlin_plate
from galerkin.laminated_plate import solve_laminated_plate, OrthotropicPly
from simcase.mechanics_mesh_check import displacement_change
A = np.pi / 2
cyl = lambda q: np.stack([q[:, 0], np.sin(q[:, 1]), np.cos(q[:, 1])], 1)
rad = lambda x: np.stack([0 * x[:, 0], x[:, 1], x[:, 2]], 1) / np.hypot(x[:, 1], x[:, 2])[:, None]
SYM = {"bottom": ["uy", "rx", "rz"], "top": ["uz", "rx", "ry"]}
def shell(m, h, E=1.0, nu=0.3, **k):
    r = solve_shell(m, youngs_modulus=E, poisson_ratio=nu, thickness=h, **k); return m, r.displacement[:len(m.nodes)]
def K1(rh, n, cut="alt"): return shell(grid(cyl, (0, A), (0, A), n, n, cut), 1 / rh, held={**SYM, "left": "clamped", "right": "clamped"}, traction=rad)
def K3(rh, n, cut="alt"): return shell(grid(cyl, (0, A), (0, A), n, n, cut), 1 / rh, held={**SYM, "left": "clamped", "right": "clamped"}, traction=lambda x: rad(x) * (x[:, :1] < A / 2))
def K4(rh, n, cut="alt"):
    m = grid(cyl, (0, A), (0, A), n, n, cut); f = np.zeros((len(m.nodes), 3))
    for a, b in m.boundary_edges["right"]:
        l = np.linalg.norm(m.nodes[a] - m.nodes[b]); f[[a, b], 2] -= l / 2
    return shell(m, 1 / rh, held={**SYM, "left": "clamped"}, force={int(i): tuple(f[i]) for i in np.flatnonzero(f[:, 2])})
def K2(rh, n, cut="alt"): m, u, h = held._h4(rh, n, cut); return m, u
def K7(rh, n, cut="alt"): m, u, h = held._h5(rh, n, cut); return m, u
def K8(rh, n, cut="alt"):
    R, a = 25.0, 25.0 * np.radians(40)
    m = grid(lambda q: np.stack([q[:, 0], R * np.sin(q[:, 1] / R), R * np.cos(q[:, 1] / R)], 1), (0, 25), (0, a), n, n, cut)
    return shell(m, R / rh, E=4.32e8, nu=0.0, traction=(0, 0, -90.0 * 4 * R / rh / 1.0), held={"left": ["uy", "uz"], "right": ["ux", "ry", "rz"], "bottom": ["uy", "rx", "rz"]})
S = ("left", "right", "bottom", "top")
def plate(m, h, how): r = solve_mindlin_plate(m, youngs_modulus=1.0, poisson_ratio=0.3, thickness=h, gauge_pressure=-1.0, supports={s: how for s in S}); return m, r.deflection
def K6(rh, n): return plate(rectangle_mesh(1.0, 1.0, n, n), 0.01, "clamped")
def P1(rh, n):
    h = 1 / rh; m = rectangle_mesh(1.0, 1.0, n, n)
    if n < 64: return plate(m, h, "simply_supported")
    x, y = m.nodes.T; D = h**3 / 12 / (1 - .09); G = 1 / 2.6; w = 0 * x                                   # hard support: w_K + M_K/(k G h)
    for i in range(1, 400, 2):
        for j in range(1, 400, 2):
            if i * j < 4000: q = 16 / np.pi**2 / i / j; l = np.pi**2 * (i * i + j * j); w = w + q * (1 / (D * l * l) + 1 / (5 / 6 * G * h * l)) * np.sin(i * np.pi * x) * np.sin(j * np.pi * y)
    return m, w
ply = lambda t, a: OrthotropicPly(thickness=t, youngs_modulus=(140e9, 10e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3.5e9), rotation=np.radians(a))
def L1(rh, n, cut="alt"):
    m = grid(cyl, (0, A), (0, A), n, n, cut); h = 1 / rh
    r = solve_laminated_shell(m, layers=[ply(h / 2, 0), ply(h / 2, 90)], material_axis=(1.0, 0, 0), gauge_pressure=1e3, held={s: "clamped" for s in S}); return m, r.displacement[:len(m.nodes)]
def L2(rh, n):
    m = rectangle_mesh(1.0, 1.0, n, n); r = solve_laminated_plate(m, layers=[ply(.005, 45), ply(.005, -45)], gauge_pressure=-1.0, supports={s: "clamped" for s in S}, membrane_supports={s: "fixed" for s in S})
    return m, np.c_[r.displacement[:len(m.nodes)], r.deflection]
if __name__ == "__main__":
    for job in sys.argv[1:]:
        c, rh = job.split(":"); rh = float(rh); f = globals()[c]; t = time.time()
        o = {n: f(rh, n) for n in ((8, 16, 32, 64) if c == "P1" else (8, 16, 32, 48, 64))}
        d = lambda a, b: displacement_change(o[a][0].nodes, o[a][1], o[b][0].nodes, o[b][1], o[b][0].triangles)
        gap = None
        if c != "P1":                               # 48 against 64 on their common 16-cell vertices
            from scipy.spatial import cKDTree
            pad = lambda x: np.column_stack([x, 0 * x[:, :1]]) if x.shape[1] == 2 else x
            q = pad(o[16][0].nodes); i48, i64 = (cKDTree(pad(o[k][0].nodes)).query(q)[1] for k in (48, 64))
            from types import SimpleNamespace as N
            gap = displacement_change(q, o[48][1][i48], pad(o[64][0].nodes), o[64][1], o[64][0].triangles)
        print(json.dumps(dict(case=c, rh=rh, gap=gap, e={n: d(n, 64) for n in (8, 16, 32)}, change={"8-16": d(8, 16), "16-32": d(16, 32)}, s=round(time.time() - t))), flush=True)
