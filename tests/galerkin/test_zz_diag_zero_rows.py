"""Temporary diagnostic (not for main): which matrices with a row of zeros end the process under SuperLU."""
import subprocess
import sys
import textwrap

CASE = textwrap.dedent('''
    import sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
    shape, n, options = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    a = sp.diags([-np.ones(n - 1), 2.5 * np.ones(n), -np.ones(n - 1)], [-1, 0, 1]).tolil()
    if shape == "2d":
        a = (sp.kron(a, sp.eye(n)) + sp.kron(sp.eye(n), a)).tolil()
    m = a.shape[0]
    for k in range(m // 3, m, max(1, m // 7)):     # rows and columns of zeros, as nodes that no element holds
        a[k, :] = 0; a[:, k] = 0
    A = a.tocsc()
    kw = {"permc_spec": "MMD_AT_PLUS_A", "diag_pivot_thresh": 0.0, "options": {"SymmetricMode": True}} \\
        if options == "spd" else {}
    try:
        spla.splu(A, **kw); print("factored")
    except RuntimeError as exc:
        print("RuntimeError", exc)
''')


def test_diag_zero_rows():
    for shape, n in (("1d", 4), ("1d", 50), ("1d", 3000), ("2d", 6), ("2d", 40), ("2d", 90)):
        for options in ("spd", "default"):
            p = subprocess.run([sys.executable, "-c", CASE, shape, str(n), options], capture_output=True, text=True,
                               timeout=600)
            tail = (p.stdout + p.stderr).strip().splitlines()[-2:]
            print(f"ZERO {shape} n={n} unknowns={n if shape == '1d' else n * n} {options} exit={p.returncode} :: "
                  f"{' | '.join(tail)}")
