# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The stored 1D profile of the Celia et al. (1990) van Genuchten case, checked against itself and the soil law.

The record (reference_values/richards/celia1990_vg_1d.json) is the planned engine's scheme in 1D on a fine grid
(nz = 800, dt = 10 s), written by the generator beside it; it is code-to-code evidence by the same author, not a
published value, and the column length and end time are not confirmed against the paper. These checks need no
engine: the stored water content against richards_references' soil law, the stored front and stored water
against the stored profile, the mass balance, the head bounds and the self-convergence ladder.

Gate C2 (the engine's 2D strip at nz = 200, dt = 600 s against this record) is here too. The record is labelled
different-discretization, which is usually report-only; C2 is gated because its bounds were registered before the
run.
"""
from pathlib import Path

import numpy as np
import pytest

import richards_references as rr
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "richards"


def scalar(ref, name):
    value = np.asarray(ref.arrays[name])
    assert value.shape == (1,), name
    return float(value[0])


@pytest.fixture(scope="module")
def ref():
    return load_reference(HERE / "celia1990_vg_1d.json")


def test_inputs_are_the_celia_soil_and_column(ref):
    soil, column = ref.inputs["soil"], ref.inputs["column"]
    s = rr.CELIA_SOIL
    assert (soil["residual_water_content"], soil["saturated_water_content"], soil["alpha_per_m"], soil["n"],
            soil["saturated_conductivity_m_per_s"], soil["pore_connectivity"]) == (
        s.residual_water_content, s.saturated_water_content, s.alpha, s.n, s.saturated_conductivity,
        s.pore_connectivity)
    assert (column["length_m"], column["initial_pressure_head_m"], column["top_pressure_head_m"],
            column["bottom_pressure_head_m"], column["end_time_s"]) == (1.0, -10.0, -0.75, -10.0, 86400.0)
    assert ref.inputs["reference_grid"] == {"cells": 800, "time_step_s": 10.0, "steps": 8640}


def test_profile_against_the_soil_law_and_bounds(ref):
    z, h, theta = (np.asarray(ref.arrays[k]) for k in ("elevation", "pressure_head", "water_content"))
    assert z.shape == h.shape == theta.shape == (801,)
    assert np.max(np.abs(z - np.linspace(0, 1, 801))) <= 1e-15
    assert np.max(np.abs(theta - rr.CELIA_SOIL.water_content(h))) <= 1e-15
    assert h[0] == -10.0 and h[-1] == -0.75
    assert h.min() >= -10.0 - 1e-9 and h.max() <= -0.75 + 1e-9
    assert np.all(np.diff(h) >= -1e-12)          # wetter upward, from the dry bottom to the wet top


def test_front_and_mass_balance(ref):
    z, h, theta = (np.asarray(ref.arrays[k]) for k in ("elevation", "pressure_head", "water_content"))
    soil = rr.CELIA_SOIL
    crossing = 0.5 * float(soil.water_content(-10.0) + soil.water_content(-0.75))
    front = scalar(ref, "front_depth")
    assert abs(rr.front_depth(z, theta, crossing) - front) <= 1e-15
    # lumped stored water, against the initial state (the top node at its prescribed head from t = 0)
    mass = np.full(801, 1 / 800)
    mass[[0, -1]] /= 2
    initial = np.full(801, -10.0)
    initial[-1] = -0.75
    stored = float(np.sum(mass * (theta - soil.water_content(initial))))
    assert abs(stored - scalar(ref, "stored_water_change")) <= 1e-15
    inflow = scalar(ref, "cumulative_inflow_top") + scalar(ref, "cumulative_inflow_bottom")
    assert abs(inflow / stored - 1) <= 1e-12
    assert -1e-6 <= scalar(ref, "cumulative_inflow_bottom") <= 0.0


def test_self_convergence_ladder(ref):
    """The ladder as the generator measured it, at the precision quoted when the case was registered."""
    cells, dt = np.asarray(ref.arrays["ladder_cells"]), np.asarray(ref.arrays["ladder_time_step"])
    front, inflow = np.asarray(ref.arrays["ladder_front_depth"]), np.asarray(ref.arrays["ladder_cumulative_inflow"])
    got = {(int(c), float(d)): (f * 100, q * 100) for c, d, f, q in zip(cells, dt, front, inflow)}
    quoted_front = {(400, 10.0): 50.397, (800, 10.0): 50.382, (200, 10.0): 50.438, (200, 60.0): 50.421,
                    (200, 600.0): 50.336}
    for key, cm in quoted_front.items():
        assert abs(got[key][0] - cm) <= 5e-4, (key, got[key])
    assert abs(got[(800, 10.0)][1] - 4.1080) <= 5e-5 and abs(got[(200, 600.0)][1] - 4.0940) <= 5e-5
    assert got[(800, 10.0)][0] == scalar(ref, "front_depth") * 100
    # the front moves less from 400 to 800 cells than from 200 to 400
    assert abs(got[(400, 10.0)][0] - got[(800, 10.0)][0]) < abs(got[(200, 10.0)][0] - got[(400, 10.0)][0])


def test_c2_the_engine_against_the_stored_profile(ref, record_property):
    """C2: front within 0.3 cm of the record's, infiltration within 1 % of the registered 4.1080 cm (the record's
    4.10807 cm agrees with it to 1e-4), profile gap within 2 %."""
    import richards_cases as rc
    from test_richards import celia_front, report
    mesh, r, width = rc.celia()
    z, theta = rc.column(mesh, r.water_content[-1])
    front = celia_front(z, theta)
    infiltration = float(r.cumulative_inflow_per_depth["top"][-1]) / width
    stored_infiltration = scalar(ref, "cumulative_inflow_top")
    assert abs(stored_infiltration / 0.041080 - 1) <= 1e-4
    theta_ref = np.interp(z, np.asarray(ref.arrays["elevation"]), np.asarray(ref.arrays["water_content"]))
    init = float(rc.CELIA.water_content(pressure_head=-10.0))
    gap = np.trapezoid(np.abs(theta - theta_ref), z) / np.trapezoid(np.abs(theta_ref - init), z)
    stored_front = scalar(ref, "front_depth")
    report(record_property, "c2", {"front_cm": front * 100, "reference_front_cm": stored_front * 100,
                                   "infiltration_cm": infiltration * 100, "profile_gap": float(gap)})
    assert abs(front - stored_front) <= 0.003
    assert abs(infiltration / 0.041080 - 1) <= 0.01
    assert gap <= 0.02
