# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D nonlinear magnetostatics: the Newton line search in its round-off regime (a post hoc engine change).

``data/frohlich_rod_line_search_mesh.npz`` is a 935-tetrahedron mesh of nested z-aligned cylinders (an iron rod of
radius 1 mm inside a solenoid winding, height 0.5 mm) on which the Frohlich rod (mu_i 1000, B_s 1.5 T) at
H0 = 2e4 A/m stalled: at Newton iterate 7 the free residual was 1.6e-10 (above NEWTON_TOLERANCE), the Armijo decrease
asked for was below the rounding of the energy functional, and all 30 halvings failed. The line search now accepts,
in that regime only, a trial whose free residual decreases; convergence is still the NEWTON_TOLERANCE test.
"""
from pathlib import Path

import numpy as np
import pytest

import galerkin.magnetostatics3d as m3d
from galerkin.magnetostatics import FrohlichBH
from galerkin.magnetostatics3d import NEWTON_TOLERANCE, curl_current_density, solve_magnetostatics_3d
from galerkin.mesh3d import Mesh3D

DATA = Path(__file__).resolve().parent / "data" / "frohlich_rod_line_search_mesh.npz"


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


def test_the_case_stalls_without_the_round_off_regime(monkeypatch):
    """The regression: with the regime switched off (the engine before the change) the solve is refused."""
    mesh, kw = _case()
    monkeypatch.setattr(m3d, "_ROUNDOFF", 0.0)
    with pytest.raises(ValueError, match="no decrease of the energy after 30 halvings at Newton iteration 7"):
        solve_magnetostatics_3d(mesh, **kw)


def test_the_round_off_regime_takes_the_step_and_newton_converges_by_its_own_test():
    mesh, kw = _case()
    r = solve_magnetostatics_3d(mesh, **kw)
    count, relative, update, _fraction, _energy = r.newton_history[-1]
    assert relative <= NEWTON_TOLERANCE and update <= NEWTON_TOLERANCE
    assert count == 8 and r.newton_history[6][1] > NEWTON_TOLERANCE     # iterate 7 was not converged
    rod = np.asarray(mesh.regions) == list(mesh.region_names).index("rod")
    assert 1.38 < float(np.mean(r.magnetic_flux_density[rod, 2])) < 1.50    # B(H0) = 1.4406 T


def test_the_round_off_step_is_not_an_exit():
    """With the iterates cut at 7 (the iterate the regime rescues) the solve is still refused: the accepted step
    does not count as convergence."""
    mesh, kw = _case()
    with pytest.raises(ValueError, match="within iteration_limit = 7 iterates"):
        solve_magnetostatics_3d(mesh, iteration_limit=7, **kw)
