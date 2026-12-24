# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.richards2d``'s solute block: the code review's document cases (post hoc, each the reviewer's case).

- KR1: the example runs without a dispersion warning (a vertical column has nothing to spread across the flow).
- KR2: upwind under an evaporating surface where salt has built up, on the second review's columns (0.6 m and 0.3 m
  of loam over a water table, 1 and 3 mm/day; the reviewer measured them 6 to 8 % low), warns; central does not.
  The evaporating name needs no inflow concentration.
- KR3: central advection overshooting the supplied range names it (W-RICHARDS-SOLUTE-RANGE).
- KR4: a concentration pulse inside one study step enters exactly (the table's exact integral).
- KR5: a negative concentration is refused; the dispersion warning says its width from the ratio and its direction.
"""
import copy

import numpy as np
import pytest

from simcase import Document, examples, run
from simcase.diagnostics import DocumentError

DAY = 86400.0
LOAM = {"type": "van_genuchten_mualem", "residual_water_content": 0.078, "saturated_water_content": 0.43,
        "van_genuchten_alpha": "3.6 1/m", "van_genuchten_exponent": 1.56,
        "saturated_hydraulic_conductivity": "0.2496 m/day"}
GARDNER = {"type": "exponential_gardner", "residual_water_content": 0.06, "saturated_water_content": 0.40,
           "gardner_alpha": "1 1/m", "saturated_hydraulic_conductivity": "1e-5 m/s"}


def column(entry, times_h, cells, width=0.05):
    return {"openphysics": "0.3", "name": "kr", "geometry": {"length_unit": "m", "depth": None,
            "domain": {"xmin": 0, "xmax": width, "ymin": 0, "ymax": 1}}, "materials": {},
            "physics": {"column": {"type": "flow.richards2d", "gravity_direction": [0, -1], **entry}},
            "mesh": {"subdivision_count": [1, cells]},
            "study": {"type": "transient", "time": {"unit": "h", "values": list(times_h)}},
            "results": {"save_fields": False, "plots": False}}


def solved(d):
    return run(Document.from_dict(copy.deepcopy(d)), verbose=False)


def found(r, code):
    return [x for x in r.doc.diagnostics if x.code == code]


def test_kr1_the_example_has_no_dispersion_warning():
    r = solved(examples.EXAMPLES["richards_column_salt"])
    assert not found(r, "W-RICHARDS-SOLUTE-DISPERSION"), [x.message for x in found(r, "W-RICHARDS-SOLUTE-DISPERSION")]
    assert float(np.max(r.solute.maximum_transverse_numerical_dispersion_ratio)) <= 0.22


def evaporating(height, cells, days, aL_cm, rate="1 mm/day", advection="upwind"):
    """The reviewer's column (second review): loam of ``height`` m over a water table at its bottom (h = 0), the
    initial water table there, evaporation ``rate``, salt 1 in the soil and in the water from below,
    alpha_T = alpha_L / 10, daily steps."""
    entry = {"soil_model": LOAM, "initial_water_table": ["0 m", "0 m"], "prescribed_pressure_head": {"bottom": "0 m"},
             "atmospheric_boundary": {"top": {"potential_outward_volumetric_flux": rate}},
             "solute": {"species": {"salt": {"longitudinal_dispersivity": f"{aL_cm} cm",
                                             "transverse_dispersivity": f"{aL_cm / 10} cm"}},
                        "initial_concentration": {"salt": "1 mol/m^3"},
                        "inflow_concentration": {"bottom": {"salt": "1 mol/m^3"}}, "advection": advection}}
    d = column(entry, [24 * k for k in range(days + 1)], cells)
    d["geometry"]["domain"]["ymax"] = height
    return d


#: the reviewer's columns (height m, cells, days, alpha_L cm, rate): measured 6.0 %, 7.2 % and 8.4 % low (upwind,
#: against its 1D reference; central within 0.2 %)
LAYER_CASES = [(0.6, 30, 20, 5, "1 mm/day"), (0.6, 20, 100, 10, "1 mm/day"), (0.3, 15, 20, 5, "3 mm/day")]


@pytest.mark.parametrize("case", LAYER_CASES)
def test_kr2_upwind_under_an_evaporating_surface_warns(case, record_property):
    up = solved(evaporating(*case))
    w = [x for x in found(up, "W-RICHARDS-SOLUTE-DISPERSION") if "evaporating surface" in x.message]
    central = solved(evaporating(*case, advection="central"))
    low = 1 - float(np.nanmax(np.asarray(up.solute.concentration["salt"])[-1])) / float(
        np.nanmax(np.asarray(central.solute.concentration["salt"])[-1]))
    record_property(f"kr2{case}", {"upwind_below_central": low, "warned": bool(w)})
    assert w and "up to about" in w[0].message
    assert not [x for x in found(central, "W-RICHARDS-SOLUTE-DISPERSION") if "evaporating surface" in x.message]


def unit_gradient(solute, times_h, cells=50):
    entry = {"soil_model": GARDNER, "initial_pressure_head": "-1 m", "free_drainage": ["bottom"],
             "inward_volumetric_flux": {"top": f"{float(1e-5 / np.e)!r} m/s"}, "solute": solute}
    return column(entry, times_h, cells, width=0.02)


def test_kr3_a_central_overshoot_is_named():
    solute = {"species": {"s": {"longitudinal_dispersivity": "1 mm", "transverse_dispersivity": "0.1 mm"}},
              "initial_concentration": {"s": "1 mol/m^3"}, "inflow_concentration": {"top": {"s": "2 mol/m^3"}},
              "advection": "central"}
    r = solved(unit_gradient(solute, [0.25 * k for k in range(41)]))
    assert float(np.nanmax(np.asarray(r.solute.concentration["s"]))) > 2.001
    assert found(r, "W-RICHARDS-SOLUTE-RANGE")
    solute["advection"] = "upwind"
    assert not found(solved(unit_gradient(solute, [0.25 * k for k in range(41)])), "W-RICHARDS-SOLUTE-RANGE")


def test_kr4_a_pulse_inside_one_step_enters_exactly():
    pulse = {"waveform": "table", "time": {"unit": "h", "values": [0, 3, 3.0001, 5.1, 5.1001, 12]},
             "values": {"unit": "mol/m^3", "values": [0, 0, 1, 1, 0, 0]}}
    solute = {"species": {"s": {"longitudinal_dispersivity": "1 cm", "transverse_dispersivity": "1 mm"}},
              "initial_concentration": {"s": "0 mol/m^3"}, "inflow_concentration": {"top": {"s": pulse}}}
    r = solved(unit_gradient(solute, [0, 12, 24], cells=20))
    entered = float(np.asarray(r.solute.inward_species_rate_per_depth["s"]["top"])[1] * 12 * 3600)
    hours = (5.1 - 3.0001) + 0.5 * 0.0001 * 2
    exact = 1e-5 / np.e * 0.02 * hours * 3600
    assert abs(entered - exact) <= 1e-9 * exact, (entered, exact)


def test_kr5_negative_concentration_refused_and_the_warning_says_its_width():
    solute = {"species": {"s": {"longitudinal_dispersivity": "1 cm", "transverse_dispersivity": "1 mm"}},
              "initial_concentration": {"s": "-1 mol/m^3"}, "inflow_concentration": {"top": {"s": "0 mol/m^3"}}}
    with pytest.raises(DocumentError) as info:
        solved(unit_gradient(solute, [0, 1]))
    assert info.value.code == "E-DOMAIN" and "initial_concentration" in info.value.path
    solute = {"species": {"s": {"longitudinal_dispersivity": "1 mm", "transverse_dispersivity": "0.1 mm"}},
              "initial_concentration": {"s": "0 mol/m^3"}, "inflow_concentration": {"top": {"s": "1 mol/m^3"}}}
    r = solved(unit_gradient(solute, [0.25 * k for k in range(9)], cells=10))
    w = found(r, "W-RICHARDS-SOLUTE-DISPERSION")
    assert w and "along the flow" in w[0].message and "% wider" in w[0].message and "about 10 %" not in w[0].message
