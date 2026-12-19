# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D induction heating: the registered convergence series on levels 0-2 (slow).

The registered judgement uses levels 0-3 and was made in the registered study (registration of 2026-12-19, results in
docs/packages/galerkin/induction_heating_3d.md); level 3 takes minutes per case, so this file solves levels 0-2,
checks that every error equals the study's record to 1e-6 relative (a regression check, no new threshold) and that
the met criteria already hold their order bounds on the pair 1 -> 2: L3 total loss and H1(a) temperature order
>= 1.8, and for X-E1 the twin difference A(a) order >= 1.8. The element-mean loss density L1 is checked at level
0 in test_induction_heating3d.py.
"""
import numpy as np
import pytest

import induction_heating3d_cases as cases
import induction_heating_cases as xe1
from galerkin.core.tets import tet_gradients
from galerkin.eddy_current3d import solve_eddy_current_3d
from galerkin.eddy_current_axisymmetric import solve_axisymmetric_eddy_current
from galerkin.induction_heating import solve_steady_induction_heat
from galerkin.induction_heating3d import solve_steady_induction_heat_3d

# the registered study's record, levels 0, 1, 2 (relative errors; l3 signed)
RECORDED = {
    "xe1-1.0-0.3": [
        {"l3": 0.032916281755, "h1a": 0.0303009001236, "h1c": 0.0306025807701, "a_loss": 0.0137029111994,
         "a_temperature": 0.0122730408544},
        {"l3": 0.00853258312441, "h1a": 0.00789379588744, "h1c": 0.00796592080423, "a_loss": 0.00376045231429,
         "a_temperature": 0.00336550738916},
        {"l3": 0.00215245343388, "h1a": 0.00199374297717, "h1c": 0.00201155071012, "a_loss": 0.000977469960375,
         "a_temperature": 0.000875658791023}],
    "xe1-1.0-1.0": [
        {"l3": -0.00145318025322, "h1a": 0.00444530004891, "h1c": 0.00477036061681, "a_loss": 0.00433827929748,
         "a_temperature": 0.00604419068073},
        {"l3": -0.000354724160585, "h1a": 0.00110651656709, "h1c": 0.00119013749952, "a_loss": 0.00107386215894,
         "a_temperature": 0.00150848239267},
        {"l3": -8.81246030751e-05, "h1a": 0.000276323766698, "h1c": 0.000297401243241, "a_loss": 0.000266903275046,
         "a_temperature": 0.000376717909944}],
    "xe1-100.0-0.3": [
        {"l3": 0.0330237207654, "h1a": 0.0304078455713, "h1c": 0.0307097921451, "a_loss": 0.0672563162762,
         "a_temperature": 0.0633426252181},
        {"l3": 0.0085482864704, "h1a": 0.00790945956593, "h1c": 0.00798161585052, "a_loss": 0.0169783999358,
         "a_temperature": 0.016411877252},
        {"l3": 0.00215457110108, "h1a": 0.00199585638031, "h1c": 0.00201366809803, "a_loss": 0.00427117477381,
         "a_temperature": 0.00415627572154}],
    "wire": [
        {"l3": 0.0297136783064, "h1a": 0.0273509835127, "h1c": 0.0262226616954},
        {"l3": 0.00767134010431, "h1a": 0.00709440928862, "h1c": 0.00681404330361},
        {"l3": 0.00193175048375, "h1a": 0.00178840056116, "h1c": 0.00171930280654}],
}


def _errors(case, level):
    if case == "wire":
        mesh, rs, height = cases.wire_mesh(level)
        kw, thermal = cases.wire_eddy(mesh), cases.wire_thermal(mesh)
        exact_w, exact_t = float(cases.wire_loss_inside(cases.WIRE["a"])), cases.wire_temperature()
    else:
        mu_r, ratio = (float(v) for v in case.split("-")[1:])
        mesh, rs, height = cases.xe1_mesh(ratio, level)
        kw, thermal = cases.xe1_eddy(mesh, mu_r, ratio), cases.xe1_thermal(mesh)
        exact_w, exact_t = float(xe1.loss_inside(cases.CYL["a"], mu_r, ratio)), xe1.Temperature(mu_r, ratio)
    eddy = solve_eddy_current_3d(mesh, **kw)
    res = solve_steady_induction_heat_3d(mesh, eddy_current_result=eddy, electrical_conductivity=kw["electrical_conductivity"],
                                         current=[cases.CURRENT], **thermal)
    _, volumes = tet_gradients(mesh)
    whole, _, _, nodal = cases.temperature_errors(mesh, np.asarray(res.thermal.temperature), volumes, exact_t)
    out = {"l3": res.induced_power / height / exact_w - 1, "h1a": whole, "h1c": nodal}
    if case != "wire":
        m2 = xe1.mesh(mu_r, ratio, level)
        eddy2 = solve_axisymmetric_eddy_current(m2, frequency=xe1.frequency(mu_r, ratio), current={"coil": cases.CURRENT},
                                                **xe1.eddy_arguments(mu_r))
        heat2 = solve_steady_induction_heat(m2, eddy_current_result=eddy2, thermal_conductivity=xe1.thermal_conductivity(),
                                            prescribed_temperature=xe1.wall_temperature(m2))
        index = np.argmin(abs(m2.nodes[:, 0][:, None] - rs[None, :]), axis=1)
        t2 = np.bincount(index, weights=np.asarray(heat2.thermal.temperature), minlength=len(rs)) / np.bincount(index)
        t3 = cases.ring_means(mesh, np.asarray(res.thermal.temperature), rs)
        out["a_loss"] = abs(res.induced_power / height / (eddy2.joule_power / cases.CYL["h"]) - 1)
        out["a_temperature"] = float(np.max(abs(t3 - t2)) / (float(exact_t(np.array(0.0))) - cases.T_WALL))
    return out


@pytest.mark.slow
@pytest.mark.parametrize("case", list(RECORDED))
def test_series_matches_the_lab_record_and_its_orders(case):
    series = [_errors(case, level) for level in range(3)]
    for level, (measured, recorded) in enumerate(zip(series, RECORDED[case])):
        for name, value in recorded.items():
            assert measured[name] == pytest.approx(value, rel=1e-6, abs=0), (case, level, name)
    for name in ("l3", "h1a") + (("a_loss",) if case != "wire" else ()):
        order = np.log2(abs(series[1][name]) / abs(series[2][name]))
        assert order >= 1.8, (case, name, order)
