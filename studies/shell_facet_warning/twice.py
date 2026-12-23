"""How far the field moves from n to 2n cells at the shared vertices, against the error at n (structured cases)."""
import sys, numpy as np, probe, cases, held
from probe import F, keep
for c in sys.argv[1:]:
    for n in (8, 16):
        for r in held.RH if n == 8 else (100, 200, 400, 800):
            o = {}
            for k in (n, 2 * n):
                m, q = F[c](r, k); o[k] = (m, keep["u"].copy(), q["e"])
            (m1, u1, e1), (m2, u2, e2) = o[n], o[2 * n]
            d = np.linalg.norm(m1.nodes[:, None] - m2.nodes[None], axis=2); j = d.argmin(1); assert d.min(1).max() < 1e-9
            print(f"{c} n{n} R/h{r} e(n) {100*e1:.1f} e(2n) {100*e2:.1f} change {100*np.linalg.norm(u1-u2[j],axis=1).max()/np.linalg.norm(u2,axis=1).max():.1f}", flush=True)
