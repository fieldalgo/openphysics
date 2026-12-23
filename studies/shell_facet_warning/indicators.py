"""The two indicators of the registration, from nodes, triangles and thickness alone."""
import numpy as np


def _weighted_percentile(x, w, q):
    o = np.argsort(x, kind="stable")
    c = np.cumsum(w[o])
    return float(x[o][min(np.searchsorted(c, q * c[-1] * (1 - 1e-12)), len(x) - 1)])


def topology(nodes, tri):
    tri = np.asarray(tri)
    e = np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
    owner = np.tile(np.arange(len(tri)), 3)
    apex = np.concatenate([tri[:, 2], tri[:, 0], tri[:, 1]])
    lo, hi = e.min(1), e.max(1)
    forward = e[:, 0] == lo
    order = np.lexsort((hi, lo))
    lo, hi, owner, apex, forward = (a[order] for a in (lo, hi, owner, apex, forward))
    same = np.flatnonzero((lo[1:] == lo[:-1]) & (hi[1:] == hi[:-1]))
    return dict(a=lo[same], b=hi[same], t1=owner[same], t2=owner[same + 1], c=apex[same], d=apex[same + 1],
                flip=forward[same] == forward[same + 1])


def chi(nodes, tri, h, fold=np.radians(30.0)):
    x = np.asarray(nodes, float)
    x = x - x.mean(0)
    n = np.cross(x[tri[:, 1]] - x[tri[:, 0]], x[tri[:, 2]] - x[tri[:, 0]])
    area = np.linalg.norm(n, axis=1) / 2
    n = n / (2 * area)[:, None]
    g = topology(x, tri)
    n1, n2 = n[g["t1"]], n[g["t2"]] * np.where(g["flip"], -1.0, 1.0)[:, None]
    theta = np.arctan2(np.linalg.norm(np.cross(n1, n2), axis=1), (n1 * n2).sum(1))
    length = np.linalg.norm(x[g["b"]] - x[g["a"]], axis=1)
    d = 2 * (area[g["t1"]] + area[g["t2"]]) / length / 3          # centroid distances to the edge, both sides
    w = area[g["t1"]] + area[g["t2"]]
    keep = theta <= fold
    bent = theta > np.radians(1.0)
    value = theta * d / h
    return dict(chi=_weighted_percentile(value[keep], w[keep], 0.95) if keep.any() else 0.0,
                chi_max=float(value[keep].max()) if keep.any() else 0.0,
                folds=float((~keep & bent).sum() / max(bent.sum(), 1)))


def omega(nodes, tri):
    x = np.asarray(nodes, float)
    x = x - x.mean(0)
    p = x[tri]
    sides = np.stack([np.linalg.norm(p[:, 1] - p[:, 0], axis=1), np.linalg.norm(p[:, 2] - p[:, 1], axis=1),
                      np.linalg.norm(p[:, 0] - p[:, 2], axis=1)], 1)
    longest = sides.max(1)
    nv = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    area = np.linalg.norm(nv, axis=1) / 2
    g = topology(x, tri)
    a, b, c, d, t1, t2 = (g[k] for k in ("a", "b", "c", "d", "t1", "t2"))
    length = np.linalg.norm(x[b] - x[a], axis=1)
    cand = (length >= longest[t1] * (1 - 1e-9)) & (length >= longest[t2] * (1 - 1e-9))
    m = nv[t1] + nv[t2] * np.where(g["flip"], -1.0, 1.0)[:, None]
    m = m / np.linalg.norm(m, axis=1)[:, None]
    # order round the quadrilateral: a, c, b, d; convex when both diagonals separate the other two corners
    def turn(i, j, k):
        return np.einsum("ij,ij->i", np.cross(x[j] - x[i], x[k] - x[j]), m)
    turns = np.stack([turn(a, c, b), turn(c, b, d), turn(b, d, a), turn(d, a, c)], 1)
    cand &= np.all(turns > 0, 1) | np.all(turns < 0, 1)
    heights = 2 * (area[t1] + area[t2]) / length / 3
    idx = np.flatnonzero(cand)
    idx = idx[np.argsort(-(length / heights)[idx], kind="stable")]
    used = np.zeros(len(tri), bool)
    quads = []
    for i in idx:
        if not used[t1[i]] and not used[t2[i]]:
            used[t1[i]] = used[t2[i]] = True
            quads.append(i)
    quads = np.array(quads, int)
    paired = area[used].sum() / area.sum()
    if not len(quads):
        return dict(omega=0.0, paired=float(paired), alike=0.0)
    # sides of the quadrilaterals
    side = {}
    for q, i in enumerate(quads):
        ring = [a[i], c[i], b[i], d[i]]
        for k in range(4):
            side.setdefault(frozenset((ring[k], ring[(k + 1) % 4])), []).append((q, k))
    def sign(q, k):
        i = quads[q]
        r = [x[j] for j in (a[i], c[i], b[i], d[i])]
        mid = [(r[j] + r[(j + 1) % 4]) / 2 for j in range(4)]
        along = mid[(k + 2) % 4] - mid[k]
        across = np.cross(m[i], along)
        other = mid[(k + 3) % 4] - mid[(k + 1) % 4]
        other = other * np.sign(other @ across)
        t = r[2] - r[0]
        return along, m[i], np.sign((t @ along) * (t @ other))
    total = weight = 0.0
    for pair in side.values():
        if len(pair) != 2:
            continue
        (q1, k1), (q2, k2) = pair
        _, n1, s1 = sign(q1, k1)
        _, n2, s2 = sign(q2, k2)
        if n1 @ n2 < 0:
            s2 = -s2
        w = sum(area[t1[quads[q]]] + area[t2[quads[q]]] for q in (q1, q2))
        total += w * s1 * s2
        weight += w
    alike = total / weight if weight else 0.0
    return dict(omega=float(paired * max(alike, 0.0)), paired=float(paired), alike=float(alike))
