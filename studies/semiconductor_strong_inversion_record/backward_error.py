# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Diagnosis (amendment 2, section 1): componentwise backward error of the Newton linear solve at stalled iterates."""
import sys, json, collections
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
sys.path.insert(0, 'tests/galerkin')
import galerkin._drift_diffusion as DD
import test_semiconductor as T

EPS = np.finfo(float).eps
eps_ox, phi_ms, level = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
out = sys.argv[4]
buf = collections.deque(maxlen=10)
current = {}
orig_solve = DD._sparse_solve

def recording_solve(A, b):
    x = orig_solve(A, b)
    if current.get("in_newton"):
        buf.append((A, np.array(b), np.array(x), current["it"]))
        current["it"] += 1
    return x
DD._sparse_solve = recording_solve

def omega(M, d, b):
    r = np.abs(M @ d - b)
    den = abs(M) @ np.abs(d) + np.abs(b)
    w = np.where(den > 0, r / np.where(den > 0, den, 1), np.where(r > 0, np.inf, 0))
    return w

def blocks(w, N, Ns):
    sl = {"psi": slice(0, N), "n": slice(N, N + Ns), "p": slice(N + Ns, N + 2 * Ns)}
    return {k: float(np.max(w[s]) / EPS) if w[s].size else 0.0 for k, s in sl.items()}

def analyse(self, A, b, x, k, N, Ns):
    M = sp.coo_array((A.values, (A.rows, A.cols)), shape=A.shape).tocsr()
    rec = {"iteration": k, "step_max_VT": float(np.max(np.abs(x)))}
    w0 = omega(M, x, b); i0 = int(np.argmax(w0))
    rec["omega0"] = blocks(w0, N, Ns); rec["omega0_row"] = i0
    lu = splu(M.tocsc())
    d = x.copy(); hist = []
    for _ in (1, 2):
        d = d + lu.solve(b - M @ d)
        hist.append({"omega": blocks(omega(M, d, b), N, Ns), "corr_VT": float(np.max(np.abs(d - x)))})
    rec["rows_refined"] = hist
    c = np.zeros(M.shape[1]); Mc = M.tocoo()
    np.maximum.at(c, Mc.col, np.abs(Mc.data)); c[c == 0] = 1.0
    Ms = (M @ sp.diags(1.0 / c)).tocsc()
    lu2 = splu(Ms)
    y = lu2.solve(b); d2 = y / c
    ch = [{"omega": blocks(omega(M, d2, b), N, Ns), "corr_VT": float(np.max(np.abs(d2 - x)))}]
    for _ in (1, 2):
        y = y + lu2.solve(b - Ms @ y); d2 = y / c
        ch.append({"omega": blocks(omega(M, d2, b), N, Ns), "corr_VT": float(np.max(np.abs(d2 - x)))})
    rec["rowcol_0_1_2"] = ch
    node = i0 if i0 < N else self.d.semi_nodes[(i0 - N) % Ns]
    rec["worst_row_block"] = "psi" if i0 < N else ("n" if i0 < N + Ns else "p")
    rec["worst_row_xy_nm"] = [float(v) * 1e9 for v in self.d.nodes[node]]
    return rec

results = []
orig_newton = DD.Problem.newton
def analysing_newton(self, state):
    buf.clear(); current.update(in_newton=True, it=1)
    try:
        conv, it, norms = orig_newton(self, state)
    finally:
        current["in_newton"] = False
    if not conv:
        N, Ns = self.N, len(self.d.semi_nodes)
        y_of = lambda k: None
        for A, b, x, k in buf:
            try:
                results.append(analyse(self, A, b, x, k, N, Ns))
            except RuntimeError as exc:
                results.append({"iteration": k, "probe_error": str(exc)})
        results.append({"newton_failed_after": it})
    return conv, it, norms
DD.Problem.newton = analysing_newton

try:
    T.mos_solve(level, [1.0, 2.0], phi_ms, eps_ox)
    results.append({"ramp": "converged"})
except Exception as exc:
    results.append({"ramp": f"{type(exc).__name__}: {str(exc)[:300]}"})
json.dump(results, open(out, "w"), indent=1)
print(out, len(results))
