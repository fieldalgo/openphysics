"""A 0 Hz eddy-current solve factors its magnetostatic block once, with bitwise the answers of factoring each time.

fields(0) needs the block's solution three times (the impedance, the real and the imaginary field). The kept factor
(core.factor_reuse.KeptFactor on the Problem) is reused only for the bitwise-identical block. The same solve with a
factor that is never kept (keep_limit=0) must give byte-for-byte the same result.
"""
import numpy as np

import eddy_current_cases as cases
import galerkin.eddy_current as ec
from galerkin.core.factor_reuse import KeptFactor


def _solve(monkeypatch, keep):
    calls = []
    real = ec.splu

    def counting(matrix, *args, **kwargs):
        calls.append(matrix.shape[0])
        return real(matrix, *args, **kwargs)

    monkeypatch.setattr(ec, "splu", counting)
    if not keep:
        monkeypatch.setattr(ec, "KeptFactor", lambda factor: KeptFactor(factor, keep_limit=0))
    mesh = cases.coax_mesh(1e-3, 3e-3, 3.5e-3, 1e-4, 0)
    result = ec.solve_eddy_current(mesh, frequency=0.0, current={"inner": 1.0, "outer": -1.0},
                                   electrical_conductivity=cases.SIGMA,
                                   conductors={"inner": "inner", "outer": "outer_conductor"}, ground="outer")
    monkeypatch.undo()
    return result, len(calls)


def test_dc_solve_factors_once_and_matches_factoring_each_time(monkeypatch):
    kept, kept_calls = _solve(monkeypatch, keep=True)
    fresh, fresh_calls = _solve(monkeypatch, keep=False)
    assert kept_calls == 1 and fresh_calls == 3
    for name in sorted(vars(kept)):
        a, b = getattr(kept, name), getattr(fresh, name)
        if isinstance(a, np.ndarray):
            assert a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes(), name
        elif isinstance(a, dict):
            assert repr(sorted(a.items())) == repr(sorted(b.items())), name
