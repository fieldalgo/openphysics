# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D nonlinear magnetostatics: the Newton line search in its round-off regime (a post hoc engine change).

On Linux x86-64 (SkylakeX OpenBLAS kernel) the Frohlich rod of ``data/frohlich_rod_line_search_mesh.npz`` (935
tetrahedra; mu_i 1000, B_s 1.5 T, H0 = 2e4 A/m) stalled at Newton iterate 7: free residual 1.6e-10 (above
NEWTON_TOLERANCE), an Armijo decrease asked for below the rounding of the energy functional, all 30 halvings failed.
Whether a full solve reaches that state depends on the platform's BLAS and libm (the Haswell kernel and macOS arm64
converge without it), so the regime is tested here on ``_line_search`` with constructed inputs that no platform
result decides, and the full solve only for what holds everywhere: it converges by Newton's own test.
"""
from pathlib import Path

import numpy as np
import pytest

import galerkin.magnetostatics3d as m3d
from galerkin.magnetostatics import FrohlichBH
from galerkin.magnetostatics3d import NEWTON_TOLERANCE, _line_search, curl_current_density, solve_magnetostatics_3d
from galerkin.mesh3d import Mesh3D

DATA = Path(__file__).resolve().parent / "data" / "frohlich_rod_line_search_mesh.npz"
A, STEP = np.zeros(3), np.ones(3)
# the stalled iterate as measured on Linux: functional (J), slope residual . step (J), the functional's scale
# |a.K0 a / 2| + |W| + |b . a| (J) and the free residual (above NEWTON_TOLERANCE); 1e-4 |slope| / scale = 1.3e-17
CURRENT, SLOPE, SCALE = -3.9306047901322644e-05, -6.906268684952651e-18, 5.208011941820859e-05
RELATIVE = 1.6500822136821617e-10


def _calls():
    seen = {"energy": [], "residual": []}

    def stalled_energy(x):                     # every trial a rounding above the current value: Armijo fails
        seen["energy"].append(float(x[0]))
        return CURRENT + 5e-19

    def residual(x):                           # the full step brings the free residual to rounding
        seen["residual"].append(float(x[0]))
        return 2e-16 if x[0] == 1.0 else 2 * RELATIVE
    return seen, stalled_energy, residual


def _search(energy, residual, scale=SCALE, slope=SLOPE):
    return _line_search(A, STEP, slope=slope, current=CURRENT, relative=RELATIVE, count=7, energy=energy,
                        free_residual=residual, scale=lambda: scale)


def test_the_armijo_path_is_unchanged_and_never_asks_the_residual():
    seen, _, residual = _calls()
    trial, fraction = _search(lambda x: CURRENT + 1e-6 * SCALE * -x[0], residual, slope=-1e-6 * SCALE)
    assert np.array_equal(trial, A + STEP) and fraction == 1.0 and seen["residual"] == []


def test_the_armijo_path_reports_the_fraction_it_took():
    seen, _, residual = _calls()
    trial, fraction = _search(lambda x: CURRENT if x[0] > 0.3 else CURRENT - 1.0, residual, slope=-1.0)
    assert fraction == 0.25 and np.array_equal(trial, A + 0.25 * STEP) and seen["residual"] == []


def test_a_stall_at_rounding_takes_the_step_that_lowers_the_free_residual():
    seen, energy, residual = _calls()
    trial, fraction = _search(energy, residual)
    assert np.array_equal(trial, A + STEP) and fraction == 1.0
    assert len(seen["energy"]) == m3d._HALVINGS and seen["residual"] == [1.0]


def test_without_the_round_off_regime_the_stall_is_refused(monkeypatch):
    """The regression: the engine before the change (the regime switched off) refuses the same inputs."""
    _, energy, residual = _calls()
    monkeypatch.setattr(m3d, "_ROUNDOFF", 0.0)
    with pytest.raises(ValueError, match="no decrease of the energy after 30 halvings at Newton iteration 7$"):
        _search(energy, residual)


def test_outside_the_regime_a_failed_armijo_search_is_still_refused():
    """A slope above rounding (1e-4 |slope| > 1e-12 scale) keeps the refusal, whatever the residual does."""
    seen, energy, residual = _calls()
    with pytest.raises(ValueError, match="no decrease of the energy after 30 halvings"):
        _search(energy, residual, scale=SCALE * 1e-6)
    assert seen["residual"] == []


def test_in_the_regime_a_residual_that_never_decreases_is_refused():
    _, energy, _ = _calls()
    with pytest.raises(ValueError, match="no decrease of the energy or the free residual after 30 halvings"):
        _search(energy, lambda x: RELATIVE)


def test_the_regime_step_is_a_step_not_a_convergence_exit():
    """The search returns a trial iterate and its fraction only; NEWTON_TOLERANCE remains the solve's one
    convergence test."""
    _, energy, residual = _calls()
    result = _search(energy, residual)
    assert len(result) == 2 and result[0].shape == A.shape and RELATIVE > NEWTON_TOLERANCE


def _case():
    with np.load(DATA) as z:
        mesh = Mesh3D(z["nodes"], z["tets"].astype(np.int64), regions=z["regions"].astype(np.int64),
                      region_names=[str(s) for s in z["region_names"]])

    def winding(p):                         # 2000 turns/m spread over 1.5 mm <= r <= 2 mm, the whole height
        tau = np.clip((2e-3 - np.hypot(p[:, 0], p[:, 1])) / 0.5e-3, 0.0, 1.0)
        out = np.zeros_like(p)
        out[:, 2] = 2000.0 * tau * ((p[:, 2] >= 0.0) & (p[:, 2] <= 0.5e-3))
        return out
    kw = dict(current_density=curl_current_density(mesh, winding) * 10.0,
              relative_permeability=np.ones(mesh.num_tets),
              magnetic_material={"rod": FrohlichBH(initial_relative_permeability=1000.0,
                                                   saturation_flux_density=1.5)})
    return mesh, kw


def test_the_rod_case_converges_by_newtons_own_test_on_every_platform():
    """The full solve on the mesh that stalled on Linux: it converges (with or without the regime, depending on
    the platform's rounding), and only its last iterate passes NEWTON_TOLERANCE."""
    mesh, kw = _case()
    r = solve_magnetostatics_3d(mesh, **kw)
    *before, last = r.newton_history
    assert last[1] <= NEWTON_TOLERANCE and last[2] <= NEWTON_TOLERANCE
    assert all(h[1] > NEWTON_TOLERANCE or h[2] > NEWTON_TOLERANCE for h in before)
    rod = np.asarray(mesh.regions) == list(mesh.region_names).index("rod")
    assert 1.38 < float(np.mean(r.magnetic_flux_density[rod, 2])) < 1.50    # B(H0) = 1.4406 T
