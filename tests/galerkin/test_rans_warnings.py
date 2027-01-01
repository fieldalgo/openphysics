# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two silent ways to a wrong RANS answer, found by review (2026-12-23), now warned about.

1. An inflow without a prescribed nt keeps nt's natural (zero-flux) condition there: no turbulence enters and the
   plate stays laminar (M1: c_f(0.97) 3.1e-4 against 2.68e-3 with nt = 3 nu at the inflow).
2. A first wall vertex far above y+ = 1: the wall is resolved, not modelled, and c_f loses accuracy. The result
   now has wall_y_plus per wall edge, and the solve warns above WALL_Y_PLUS_LIMIT.
"""
import warnings

import numpy as np
import pytest

import rans_cases as rc
import galerkin.rans as gr
from galerkin import _rans_common
from galerkin.mesh import rectangle_mesh
from galerkin.rans import RansInflowWarning, RansResolutionWarning, solve_rans_spalart_allmaras_2d

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.rans.RansExperimentalWarning")


def _problem(velocity, nt):
    mesh = rectangle_mesh(4.0, 1.0, 8, 4)
    return _rans_common.RansProblem(mesh, 1.0, 1e-3, velocity, nt, ("bottom", "top"), None, None, None)


def test_an_inflow_without_nt_is_found():
    inflow = lambda x, y: np.stack([6 * y * (1 - y), 0 * y], axis=-1)       # noqa: E731
    assert set(_problem({"left": inflow}, None).inflow_without_nt(None)) == {"left"}
    assert _problem({"left": inflow}, {"left": 0.0}).inflow_without_nt({"left": 0.0}) == {}       # 0 is a value
    # an outflow brings nothing in
    outflow = {"left": inflow, "right": inflow}
    assert set(_problem(outflow, {"left": 0.0}).inflow_without_nt({"left": 0.0})) == set()


def _solve(**changes):
    kw = rc.plate_conditions(2e-7)
    kw.update(changes)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_rans_spalart_allmaras_2d(rc.plate_mesh(1), **kw)
    _solve.messages = [str(w.message) for w in caught]
    return r, {w.category for w in caught}


def _channel(nt):
    mesh = rectangle_mesh(4.0, 1.0, 16, 8)
    kw = dict(mass_density=1.0, dynamic_viscosity=1e-4, wall_tags=("bottom", "top"),
              prescribed_velocity={"left": lambda x, y: np.stack([6 * y * (1 - y), 0 * y], axis=-1)},
              initial_velocity=(1.0, 0.0))
    if nt is not None:
        kw["prescribed_spalart_allmaras_working_variable"] = {"left": nt}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solve_rans_spalart_allmaras_2d(mesh, **kw)
    return {w.category for w in caught}


def test_a_channel_with_nt_at_its_inflow_is_quiet():
    assert RansInflowWarning not in _channel(lambda x, y: 3e-4 * 4 * y * (1 - y))


def test_a_channel_without_nt_at_its_inflow_warns():
    assert RansInflowWarning in _channel(None)


@pytest.fixture(scope="module")
def registered():
    return _solve()


@pytest.mark.slow
def test_the_registered_plate_warns_of_neither(registered):
    r, categories = registered
    assert RansInflowWarning not in categories and RansResolutionWarning not in categories
    y_plus = r.wall_y_plus["plate"]
    assert y_plus.shape == r.wall_shear_stress["plate"].shape
    assert 1.5 < float(np.interp(0.97, r.wall_points["plate"][:, 0], y_plus)) < 2.5     # dy1 1.07e-5, u_tau 0.037


@pytest.mark.slow
def test_a_plate_without_nt_at_the_inflow_warns_and_is_laminar(registered):
    r, categories = _solve(prescribed_spalart_allmaras_working_variable=None)
    assert RansInflowWarning in categories
    cf = float(np.interp(0.97, r.wall_points["plate"][:, 0], r.skin_friction_coefficient["plate"]))
    blasius = 0.664 / np.sqrt(0.97 / 2e-7)
    assert cf == pytest.approx(blasius, rel=0.1)              # the turbulent registered plate: 2.68e-3


@pytest.mark.slow
def test_a_coarse_first_spacing_warns(monkeypatch):
    monkeypatch.setitem(rc.PLATE_M3, "first_y", rc.PLATE_M3["first_y"] * 20)
    r, categories = _solve()
    assert RansResolutionWarning in categories
    assert float(np.max(r.wall_y_plus["plate"])) > gr.WALL_Y_PLUS_LIMIT
    # post hoc (2027-01-01): this plate's wall shear also alternates from edge to edge (9 edges, 31 % of the plate,
    # up to 2.8 %), and the solve says so
    assert any("alternates from one wall edge to the next" in m for m in _solve.messages)
