"""Temporary diagnostic (not for main): why the time-data probe cuts a step for rounding noise alone."""
import sys
import numpy as np
from galerkin import _time_data as td
sys.path.insert(0, "tests/galerkin")
import test_species_transport_time_probe as t


def test_diag_gw(monkeypatch):
    real = td.DataProbe._decide

    def spy(self, name, tt, h, shares, weights, diff, contribution, spread, scales):
        out = real(self, name, tt, h, shares, weights, diff, contribution, spread, scales)
        if out:
            print(f"CUT {name} t={tt:.9g} h={h:.6g} diff={np.max(np.abs(diff)):.3e} contribution="
                  f"{np.max(np.abs(contribution)):.3e} spread={np.max(np.abs(spread)):.3e} scales={np.asarray(scales)} "
                  f"tolerance={getattr(self, 'tolerance', {}).get(name)} window={getattr(self, '_windows', {}).get(name)}")
            print("   noise at stages:", [t.ROUNDING(s) for s in (tt, tt + h / 2, tt + h)])
        return out
    monkeypatch.setattr(td.DataProbe, "_decide", spy)
    r, found = t.gw_run("source", lambda time: 0.0)
    print("source cuts", r.probe_cut_steps, found)
