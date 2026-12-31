# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.transient_conjugate2d`` with fixed steps that are too long (registered TC8 with the reviewer's
amendment, before the code ran): when the embedded error estimates of a fixed TR-BDF2 run add up to more than 2.5 % of
its temperature range, W-TIME-STEP says that some outputs may be off by up to about that sum and advises the adaptive
steps."""
import copy

import numpy as np
import pytest

import simcase
from simcase import Document

TYPE = "thermal.transient_conjugate2d"
WATER = {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3", "thermal_conductivity": "0.6 W/(m K)",
         "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"}
WALL = ["0 m/s", "0 m/s"]


def solved(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def flagged(result):
    return [d for d in result.doc.diagnostics if d.code == "W-TIME-STEP"]


def slab(stepping, times=(0, 10)):
    """K9's water at rest, 20 x 2 mm, its floor set from 300 to 320 K at t = 0."""
    return {"openphysics": "0.3", "name": "water at rest heated at its floor",
            "geometry": {"version": 1, "components": {"layer": {
                "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
                "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2}, "background": {"material": "water"}}}},
            "materials": {"water": dict(WATER)},
            "physics": {"still": {"type": TYPE, "flow": {"model": "flow.stokes2d", "prescribed_velocity": {
                side: WALL for side in ("left", "right", "bottom", "top")}},
                "prescribed_temperature": {"bottom": "320 K"}, "initial_temperature": "300 K", "element_order": 2,
                "time_stepping": stepping}},
            "mesh": {"element_size": "0.25 mm"},
            "study": {"type": "transient", "time": {"unit": "s", "values": list(times)}},
            "results": {"save_fields": False, "plots": False}}


def series(y, t):
    """The insulated slab's series (K9)."""
    alpha, L = 0.6 / 4.18e6, 2e-3
    k = 2 * np.arange(200) + 1
    return 320.0 - 20.0 * np.sum(4 / (k * np.pi) * np.sin(np.outer(y, k) * np.pi / (2 * L))
                                 * np.exp(-(k * np.pi / (2 * L)) ** 2 * alpha * t), axis=1)


@pytest.mark.slow                    # this piece's 60 s default budget
def test_g8_1_one_fixed_step_warns_and_the_adaptive_steps_do_not():
    """G8.1 (own): the slab in one fixed step to 10 s warns; adaptive, it does not and is within 2.5 % of the 20 K
    step of the series at 10 s."""
    fixed, adaptive = solved(slab("fixed")), solved(slab("adaptive"))
    assert fixed.time_error() > 0.025 and [d.path for d in flagged(fixed)] == ["physics.still.time_stepping"]
    assert 'time_stepping "adaptive"' in flagged(fixed)[0].message
    # the sum is an estimate that can overstate (reviewed: 4.45 % for a true 2.08 %): the message does not say outputs are
    # off by more than the limit, only that they may be off by up to about the sum
    assert "are off by more than" not in flagged(fixed)[0].message
    assert "may be off by up to about that much" in flagged(fixed)[0].message
    y = np.asarray(adaptive.mesh.nodes)[:, 1]
    assert adaptive.time_error() is None and not flagged(adaptive)
    assert np.max(np.abs(adaptive.temperature[-1] - series(y, 10.0))) <= 0.025 * 20.0
    assert fixed.summary()["fixed_step_error_share"] == fixed.time_error()


@pytest.mark.slow
def test_g8_2_the_reviewed_plate():
    """G8.2 (post hoc): the review's plate in fixed steps of 100 s warns; adaptive, it does not."""
    tree = {"openphysics": "0.3", "name": "p", "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 5}, "background": {"material": "water"},
                "features": [{"name": "pl", "type": "rect", "x": 10, "y": 0, "w": 20, "h": 1, "material": "copper"}]}}},
            "materials": {"water": dict(WATER),
                          "copper": {"thermal_conductivity": "400 W/(m K)", "volumetric_heat_capacity": "3.45e6 J/(m^3 K)"}},
            "physics": {"cooling": {"type": TYPE, "flow": {"model": "flow.navier_stokes2d",
                                                           "prescribed_velocity": {"left": ["20 mm/s", "0 m/s"]},
                                                           "traction": {"right": ["0 Pa", "0 Pa"]}},
                                    "prescribed_temperature": {"left": "300 K"}, "inward_heat_flux": {"bottom": "1e4 W/m^2"},
                                    "initial_temperature": "300 K", "time_stepping": "fixed"}},
            "mesh": {"element_size": "0.75 mm"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [0, 100, 200]}},
            "results": {"save_fields": False, "plots": False}}
    fixed = solved(tree)
    tree["physics"]["cooling"]["time_stepping"] = "adaptive"
    adaptive = solved(tree)
    assert flagged(fixed) and not flagged(adaptive)


@pytest.mark.slow                    # this piece's 60 s default budget
def test_g8_3_a_fixed_run_of_the_k1_channel():
    """G8.3 (own): the K runs are adaptive and are not judged; the K1 channel in fixed steps (one per output interval)
    is judged, and its worst output's error against the adaptive run at 1e-6 is what the page records."""
    channel = {"openphysics": "0.3", "name": "water channel between two aluminium walls",
               "geometry": {"version": 1, "components": {"channel": {
                   "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
                   "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 4}, "background": {"material": "water"},
                   "features": [{"name": "lower", "type": "rect", "x": 0, "y": 0, "w": 20, "h": 1,
                                 "material": "aluminium"},
                                {"name": "upper", "type": "rect", "x": 0, "y": 3, "w": 20, "h": 1,
                                 "material": "aluminium"}]}}},
               "materials": {"water": dict(WATER), "aluminium": {"thermal_conductivity": "237 W/(m K)",
                                                                 "volumetric_heat_capacity": "2.42e6 J/(m^3 K)"}},
               "physics": {"cooling": {"type": TYPE,
                                       "flow": {"prescribed_velocity": {"left": ["5 mm/s", "0 m/s"]},
                                                "traction": {"right": ["0 Pa", "0 Pa"]}},
                                       "prescribed_temperature": {"left": "310 K"},
                                       "inward_heat_flux": {"bottom": "2e4 W/m^2"},
                                       "initial_temperature": "310 K", "element_order": 2}},
               "mesh": {"element_size": "0.5 mm"},
               "study": {"type": "transient", "time": {"unit": "s", "values": [0, 5, 20, 60]}},
               "results": {"save_fields": False, "plots": False}}
    adaptive = solved(channel)
    assert adaptive.time_error() is None and not flagged(adaptive)
    channel["physics"]["cooling"]["time_stepping"] = "fixed"
    fixed = solved(channel)
    worst = float(np.max(np.abs(fixed.temperature - adaptive.temperature)) / np.ptp(adaptive.temperature))
    assert (fixed.time_error() > 0.025) == bool(flagged(fixed))
    if flagged(fixed):
        assert worst > 0.0
