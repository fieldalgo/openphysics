"""Temporary diagnostic (not for main): does SuperLU on a singular matrix without zero rows end the process?"""
import subprocess
import sys
import textwrap

CASE = textwrap.dedent('''
    import sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
    kind, n = sys.argv[1], int(sys.argv[2])
    def lap1(m):
        return sp.diags([-np.ones(m - 1), 2 * np.ones(m), -np.ones(m - 1)], [-1, 0, 1]).tolil()
    if kind == "chain":                               # 1D pure Neumann: elimination ends on an exactly zero pivot
        a = lap1(n); a[0, 0] = a[-1, -1] = 1
        A = a.tocsc()
    elif kind == "neumann2d":                           # pure Neumann Laplacian on an n x n grid: constants in the null space
        a = lap1(n); a[0, 0] = a[-1, -1] = 1
        A = (sp.kron(a, sp.eye(n)) + sp.kron(sp.eye(n), a)).tocsc()
    elif kind == "neumann3d":
        a = lap1(n); a[0, 0] = a[-1, -1] = 1; I = sp.eye(n)
        A = (sp.kron(sp.kron(a, I), I) + sp.kron(sp.kron(I, a), I) + sp.kron(sp.kron(I, I), a)).tocsc()
    else:                                             # two blocks: one held (Dirichlet row), one floating
        a = lap1(n); a[-1, -1] = 1
        held = (sp.kron(a, sp.eye(n)) + sp.kron(sp.eye(n), a)).tolil(); held[0, 0] += 1
        b = lap1(n); b[0, 0] = b[-1, -1] = 1
        floating = sp.kron(b, sp.eye(n)) + sp.kron(sp.eye(n), b)
        A = sp.block_diag([held.tocsr(), floating]).tocsc()
    from galerkin.core.solve import spd_factor, factored
    for label, call in (("spd", lambda: spd_factor(spla.splu, A)), ("default", lambda: factored(spla.splu, A))):
        try:
            call(); print(label, "factored", flush=True)
        except RuntimeError as exc:
            print(label, "RuntimeError", exc, flush=True)
''')


def test_diag_singular():
    for kind, n in (("chain", 2), ("chain", 10), ("chain", 3000), ("neumann2d", 6), ("neumann2d", 60), ("neumann3d", 5), ("neumann3d", 20), ("floating2d", 8),
                    ("floating2d", 50)):
        p = subprocess.run([sys.executable, "-c", CASE, kind, str(n)], capture_output=True, text=True, timeout=600)
        tail = (p.stdout + p.stderr).strip().splitlines()[-4:]
        print(f"CASE {kind} n={n} unknowns={n ** (1 if kind == 'chain' else 3 if '3d' in kind else 2) * (2 if 'floating' in kind else 1)} "
              f"exit={p.returncode} :: {' | '.join(tail)}")
