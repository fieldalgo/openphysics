import json, sys, time, numpy as np
import cases, held, galerkin.shell as gs
from fields import eta, z, rigid, _geometry
keep = {}; real = gs.solve_shell
def spy(m, **k):
    t = time.perf_counter(); r = real(m, **k); keep.update(r=r, k=k, s=time.perf_counter() - t); return r
cases.solve_shell = held.solve_shell = spy
unit = lambda x: x / np.linalg.norm(x, axis=1)[:, None]
def ref(c, m, h):
    x = m.nodes
    if c in ("C1", "H7a", "H7b", "H8"):
        n = x * [0, 1, 1]                                      # N_x = 0: u_x = -nu p R x/(E h)
        return np.c_[-0.3 * x[:, 0] / h, x[:, 1] / h, x[:, 2] / h]
    if c in ("C2", "H2"): return 0.7 / (2 * h) * unit(x)
    return held.arch(x)[0]
F = {"C1": cases.c1, "C2": cases.c2, "H2": held.h2, "H3": held.h3, "H7a": lambda r, n, c: held.h7a(r, n), "H7b": lambda r, n, c: held.h7b(r, n), "H8": lambda r, n, c: held.h8(r, n)}
def measure(m, r, k, R):
    x, t, _, a = _geometry(m); w = np.bincount(t.ravel(), np.repeat(a / 3, 3), len(x)); u = r.displacement[:len(x)]
    g = rigid(x, R, w); d = np.linalg.norm(u - R, axis=1); s = np.linalg.norm(R - g, axis=1).max()
    t0 = time.perf_counter(); et = eta(m, u); t1 = time.perf_counter(); zz = z(m, r, k["youngs_modulus"], k["poisson_ratio"], k["thickness"]); t2 = time.perf_counter()
    return dict(e=float(d.max() / s), rms=float(np.sqrt((w * d**2).sum() / w.sum()) / s), eta=et, **zz, t_eta=t1 - t0, t_z=t2 - t1)
if __name__ == "__main__":
    for a in sys.argv[1:]:
        c, cut = (a.split(":") + ["alt"])[:2]
        for n in (8, 16) if c[:2] == "H7" else (8, 16, 32):
            for rh in (25, 100, 400):
                m, _ = F[c](rh, n, cut); o = measure(m, keep["r"], keep["k"], ref(c, m, 1 / rh))
                print(json.dumps(dict(case=c, cut=cut, n=n, rh=rh, **o, t_solve=keep["s"])), flush=True)
