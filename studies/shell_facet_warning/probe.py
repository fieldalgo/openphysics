"""POST HOC, exploratory: mesh-scale oscillation of the solved displacement against a local quadratic fit."""
import sys, numpy as np, scipy.sparse as sp
import galerkin.shell as gs, cases, held
from scipy.sparse import csr_matrix
keep = {}
real = gs.solve_shell
def spy(m, **k):
    r = real(m, **k); keep["u"] = r.displacement[:len(m.nodes)]; return r
cases.solve_shell = held.solve_shell = spy

def eta(mesh, u):
    x, t = mesh.nodes, mesh.triangles; N = len(x)
    i = t[:, [0, 1, 2, 1, 2, 0]].ravel(); j = t[:, [1, 2, 0, 0, 1, 2]].ravel()
    A = csr_matrix((np.ones(len(i)), (i, j)), (N, N)); A = A + sp.eye(N); B = (A @ A).tocsr()
    nv = np.cross(x[t[:, 1]] - x[t[:, 0]], x[t[:, 2]] - x[t[:, 0]]); vn = np.zeros((N, 3)); np.add.at(vn, t.ravel(), np.repeat(nv, 3, 0))
    out = np.zeros(N)
    for v in range(N):
        k = B.indices[B.indptr[v]:B.indptr[v + 1]]; n = vn[v] / np.linalg.norm(vn[v]); a = np.linalg.svd(n[None])[2][1:]
        q = (x[k] - x[v]) @ a.T; q = q / abs(q).max(0)
        F = np.c_[np.ones(len(k)), q, q[:, 0]**2, q[:, 0] * q[:, 1], q[:, 1]**2]
        out[v] = np.linalg.norm(u[k] - F @ np.linalg.lstsq(F, u[k], rcond=1e-10)[0], axis=1).max()
    return out.max() / np.linalg.norm(u, axis=1).max()
F = {"C1": lambda r, n: cases.c1(r, n, "alt"), "C1one": lambda r, n: cases.c1(r, n, "one"), "C2": lambda r, n: cases.c2(r, n, "alt"),
     "C2one": lambda r, n: cases.c2(r, n, "one"), "H2": held.h2, "H3": held.h3, "H3one": lambda r, n: held.h3(r, n, "one"), "H7a": held.h7a, "H7b": held.h7b, "H8": held.h8}
if __name__ == "__main__":
    for c in sys.argv[1:]:
        for n in (8, 16):
            for r in (25, 100, 400) if c in ("H7a", "H7b") else held.RH:
                m, o = F[c](r, n); print(f"{c:6s} n{n:3d} R/h{r:4d} e {100*o['e']:8.2f}%  eta {100*eta(m, keep['u']):7.2f}%", flush=True)
