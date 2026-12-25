# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The resolution warning of galerkin.viscoelastic_flow2d (registration S1 v2.1): the default-selection part.

The indicator B_w and t = RESOLUTION_THRESHOLD = 0.27 were fixed on the calibration cases (K1 channel, K2 turning
cylinders, K3 flow past a cylinder; the slow test_viscoelastic_flow2d_resolution_k*.py files) before the held-out
runs. Here: the K1 pair at Oldroyd-B wall Wi 4, beta 0.5 (ny 4 warns, e_tau 0.125; ny 32 does not, e_tau 0.00105),
the warning's text and fields, the indicator field of the result (0 at the held inflow vertices), and that the
result is still returned."""
import warnings

import numpy as np
import pytest

import viscoelastic_flow2d_cases as vc
import viscoelastic_resolution_cases as rc
import galerkin.viscoelastic_flow2d as ve
from galerkin._conjugate_resolution import ResolutionWarning

# measured on the calibration run (first run, 2026-12-24); pinned with a 2 % margin
K1_WI4 = {4: (0.4882, 0.1252), 32: (0.07072, 0.001047)}       # ny: (largest B_w, e_tau)


def _channel(ny, Wi=4.0):
    case = vc.Channel(Wi, beta=rc.BETA)
    mesh = vc.channel_mesh(ny)
    walls, traction = case.conditions()
    model = ve.OldroydB(polymer_viscosity=case.eta_p, relaxation_time=case.lam)
    inflow = ve.channel_inflow_conformation(model, solvent_viscosity=case.eta_s, width=vc.H,
                                            mean_velocity=case.flow_rate() / vc.H)
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        result = ve.solve_viscoelastic_flow(mesh, model=model, solvent_viscosity=case.eta_s, mass_density=0.0,
                                            prescribed_velocity=walls, traction=traction,
                                            inflow_conformation={"left": inflow})
    found = [w for w in seen if issubclass(w.category, ve.ViscoelasticResolutionWarning)]
    cxx, cxy, cyy = case.conformation_of_rate(case.rate(mesh.nodes[:, 1]))
    k = case.eta_p / case.lam
    reference = k * np.stack([np.stack([cxx - 1, cxy], -1), np.stack([cxy, cyy - 1], -1)], -2)
    return mesh, result, found, reference


@pytest.mark.parametrize("ny", [4, 32])
def test_the_k1_pair_at_wall_wi_4(ny, record_property):
    mesh, result, found, reference = _channel(ny)
    largest = float(np.max(result.resolution_indicator))
    error = rc.e_tau(np.asarray(result.polymer_stress), reference)
    record_property("largest_indicator", largest)
    record_property("e_tau", error)
    pinned_largest, pinned_error = K1_WI4[ny]
    assert abs(largest - pinned_largest) <= 0.02 * pinned_largest and abs(error - pinned_error) <= 0.02 * pinned_error
    if ny == 4:
        assert error >= rc.MUST_WARN and len(found) == 1
    else:
        assert error <= rc.MUST_STAY_SILENT and found == []


def test_the_warning_names_the_largest_value_its_place_the_share_and_a_cell_size():
    mesh, result, found, _reference = _channel(4)
    warning = found[0]
    message = warning.message
    assert isinstance(message, ResolutionWarning) and isinstance(message, UserWarning)
    assert warning.filename == __file__
    I = np.asarray(result.resolution_indicator)
    k = int(np.argmax(I))
    t = ve.RESOLUTION_THRESHOLD
    assert t == 0.27
    assert message.resolution_indicator == pytest.approx(float(I[k]), rel=1e-15)
    assert message.position == pytest.approx(tuple(mesh.nodes[k]), abs=0)
    assert message.share == pytest.approx(float(np.mean(I >= t)), rel=1e-15)
    p = mesh.nodes[mesh.triangles]
    longest = np.max(np.linalg.norm(p - np.roll(p, 1, axis=1), axis=2), axis=1)
    h = max(longest[j] for j in range(len(mesh.triangles)) if k in mesh.triangles[j])
    assert message.element_size == pytest.approx(h * np.sqrt(t / I[k]), rel=1e-14)
    text = str(message)
    for part in (f"{I[k]:.3g}", "threshold 0.27", f"{message.share:.1%}", f"{message.element_size:.3g} m",
                 "every edge halved", "sharp corner"):
        assert part in text, (part, text)
    assert message.coarse == text and message.outside is None


def test_the_indicator_field_is_zero_at_the_held_inflow_vertices_and_read_only():
    mesh, result, _found, _reference = _channel(8)
    I = result.resolution_indicator
    assert I.shape == (len(mesh.nodes),) and not I.flags.writeable
    assert ve.ViscoelasticFlowResult.UNITS["resolution_indicator"] == "1"
    inflow = np.isclose(mesh.nodes[:, 0], 0.0)
    assert np.all(I[inflow] == 0.0) and np.max(I[~inflow]) > 0
    assert np.all(I >= 0)


def test_the_threshold_follows_from_the_calibration_table():
    """The registered rule on the pinned calibration values (30 of the 33 registered runs; K2 on 24 x 192 did not fit
    in memory): B_w does not separate (s 0.2708 < q 0.2882), t = s rounded down = 0.27, 2 of 14 silent runs warn
    (<= 1 in 5); A_w also qualifies with the smaller s / q, B and A do not."""
    s, q, t, false, silent = rc.threshold_rule(rc.CALIBRATION, 2)
    assert (round(s, 4), round(q, 4), t, false, silent) == (0.2708, 0.2882, 0.27, 2, 14)
    assert t == ve.RESOLUTION_THRESHOLD and false <= silent / 5
    s_a, q_a, _t_a, false_a, _ = rc.threshold_rule(rc.CALIBRATION, 3)
    assert false_a <= silent / 5 and s_a / q_a < s / q
    assert len(rc.CALIBRATION) == 30
