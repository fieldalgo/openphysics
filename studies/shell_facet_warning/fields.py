"""The two candidates of registration 2: eta (roughness of the displacement) and z (recovered resultants)."""
import numpy as np
import scipy.sparse as sp
from indicators import topology
FOLD = np.radians(30.0)


def _geometry(mesh):
    x, t = mesh.nodes, mesh.triangles
    nv = np.cross(x[t[:, 1]] - x[t[:, 0]], x[t[:, 2]] - x[t[:, 0]])
    area = np.linalg.norm(nv, axis=1) / 2
    return x, t, nv / (2 * area)[:, None], area


def rigid(x, u, w):
    """Best rigid motion of u (weights w): the fitted values."""
    c = (w[:, None] * x).sum(0) / w.sum()
    y = x - c
    s = np.sqrt((w * (y**2).sum(1)).sum() / w.sum())
    y = y / s
    E = np.zeros((len(x), 3, 6))
    E[:, 0, 0] = E[:, 1, 1] = E[:, 2, 2] = 1
    E[:, 0, 4], E[:, 0, 5] = y[:, 2], -y[:, 1]
    E[:, 1, 3], E[:, 1, 5] = -y[:, 2], y[:, 0]
    E[:, 2, 3], E[:, 2, 4] = y[:, 1], -y[:, 0]
    M = np.einsum("v,vai,vaj->ij", w, E, E)
    return np.einsum("vai,i->va", E, np.linalg.solve(M, np.einsum("v,vai,va->i", w, E, u)))


def _smooth_edges(mesh, n):
    g = topology(mesh.nodes, mesh.triangles)
    n2 = n[g["t2"]] * np.where(g["flip"], -1.0, 1.0)[:, None]
    th = np.arctan2(np.linalg.norm(np.cross(n[g["t1"]], n2), axis=1), (n[g["t1"]] * n2).sum(1))
    return g, th <= FOLD


def eta(mesh, u):
    x, t, n, area = _geometry(mesh)
    N = len(x)
    w = np.bincount(t.ravel(), np.repeat(area / 3, 3), N)
    r = u - rigid(x, u, w)
    g, smooth = _smooth_edges(mesh, n)
    assert smooth.all(), "folds: not needed for the calibration"
    i = np.r_[t[:, 0], t[:, 1], t[:, 2]]
    j = np.r_[t[:, 1], t[:, 2], t[:, 0]]
    A = sp.csr_matrix((np.ones(2 * len(i)), (np.r_[i, j], np.r_[j, i])), (N, N)) + sp.identity(N)
    B = (A @ A).tocsr()
    B.sort_indices()
    vn = np.zeros((N, 3))
    np.add.at(vn, t.ravel(), np.repeat(n * area[:, None], 3, 0))
    vn /= np.linalg.norm(vn, axis=1)[:, None]
    e = np.eye(3)[np.abs(vn).argmin(1)]
    a1 = np.cross(vn, e)
    a1 /= np.linalg.norm(a1, axis=1)[:, None]
    a2 = np.cross(vn, a1)
    size = np.diff(B.indptr)
    worst = 0.0
    for m in np.unique(size):                                     # vertices with equally many neighbours together
        v = np.flatnonzero(size == m)
        k = B.indices[B.indptr[v][:, None] + np.arange(m)]
        d = x[k] - x[v][:, None]
        q = np.stack([np.einsum("vka,va->vk", d, a1[v]), np.einsum("vka,va->vk", d, a2[v])], 2)
        q = q / np.abs(q).max((1, 2))[:, None, None]
        F = np.stack([np.ones_like(q[..., 0]), q[..., 0], q[..., 1], q[..., 0]**2, q[..., 0] * q[..., 1], q[..., 1]**2], 2)
        U, S, _ = np.linalg.svd(F, full_matrices=False)
        U = U * (S > 1e-9 * S[:, :1])[:, None, :]
        rk = r[k]
        miss = rk - np.einsum("vki,vli,vla->vka", U, U, rk)
        worst = max(worst, float(np.linalg.norm(miss, axis=2).max()))
    return worst / float(np.linalg.norm(r, axis=1).max())


def z(mesh, result, e, nu, h):
    x, t, n, area = _geometry(mesh)
    f = result.frame
    c = 1 / (e * h)
    S = np.array([[1, -nu, 0], [-nu, 1, 0], [0, 0, 2 * (1 + nu)]]) * c
    w = np.bincount(t.ravel(), np.repeat(area, 3), len(x))
    lam = np.full((3, 3), 1 / 6) + np.eye(3) / 2                    # edge-midpoint-type rule, degree 2
    out = []
    for q, s in ((result.membrane_force_per_width, S), (result.moment_per_width, S * 12 / h**2)):
        T = np.zeros((len(t), 3, 3))
        T[:, 0, 0], T[:, 1, 1], T[:, 0, 1], T[:, 1, 0] = q[:, 0], q[:, 1], q[:, 2], q[:, 2]
        G = np.einsum("tia,tij,tjb->tab", f, T, f)
        V = np.zeros((len(x), 9))
        for a in range(3):
            np.add.at(V, t[:, a], G.reshape(-1, 9) * area[:, None])
        V = (V / w[:, None]).reshape(-1, 3, 3)
        L = np.einsum("tia,tvab,tjb->tvij", f, V[t], f)
        star = np.stack([L[..., 0, 0], L[..., 1, 1], L[..., 0, 1]], -1)
        d = np.einsum("qv,tvi->tqi", lam, star) - q[:, None]
        out.append(float((np.einsum("tqi,ij,tqj->t", d, s, d) / 3 * area).sum() / (2 * result.strain_energy)))
    return dict(z=float(np.sqrt(sum(out))), z_m=float(np.sqrt(out[0])), z_b=float(np.sqrt(out[1])))
