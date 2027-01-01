"""Temporary diagnostic (not for main): the balance gate's numbers at the step macOS refuses."""
import sys
import numpy as np
from galerkin import transient_heat as th
from galerkin._heat_balance import FLOOR_CAP, ROUNDING_FACTOR
from galerkin._phase_change_regions import CONVECTION_ROUNDING
sys.path.insert(0, "tests/galerkin")
import test_transient_heat_relaxes_to_ambient as t


def test_diag(monkeypatch):
    rows, kept = [], th._balance_kept

    def spy(imbalance, throughput, nodal, level):
        ok = kept(imbalance, throughput, nodal, level)
        rows.append((len(rows), float(imbalance), float(throughput), float(nodal), float(level), ok))
        return ok
    monkeypatch.setattr(th, "_balance_kept", spy)
    try:
        t.cooled()
    except Exception as exc:
        print("FAILED", type(exc).__name__, exc)
    eps = np.finfo(float).eps
    for i, imb, thr, nod, lev, ok in rows[-6:]:
        print(f"call {i}: imbalance {imb:.3e} throughput {thr:.3e} nodal {nod:.3e} level {lev:.3e} "
              f"old-limit {1e-10*thr + min(ROUNDING_FACTOR*eps*nod, FLOOR_CAP*thr):.3e} "
              f"conv-floor {CONVECTION_ROUNDING*eps*lev:.3e} ok {ok}")
