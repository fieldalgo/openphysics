# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.richards2d``'s solute block: the code review's document cases (post hoc, each the reviewer's case).

- KR1: the example runs without a dispersion warning (a vertical column has nothing to spread across the flow).
- KR2: upwind under an evaporating surface (loam over a water table 0.6 m deep, 1 mm/day, 100 days) warns at the
  reviewer's meshes nz 30, 45 and 60 (the reviewer measured the surface salt 10 %, 7 % and 5 % low there against
  its own 1D reference; that reference is not checked here); central at nz 30 does not. The evaporating name needs
  no inflow concentration.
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


def evaporating(cells, advection):
    entry = {"soil_model": LOAM, "initial_water_table": ["0 m", "0.4 m"], "prescribed_pressure_head": {"bottom": "0.4 m"},
             "atmospheric_boundary": {"top": {"potential_outward_volumetric_flux": "1 mm/day"}},
             "solute": {"species": {"salt": {"longitudinal_dispersivity": "5 cm", "transverse_dispersivity": "20 cm"}},
                        "initial_concentration": {"salt": "1 mol/m^3"},
                        "inflow_concentration": {"bottom": {"salt": "1 mol/m^3"}}, "advection": advection}}
    return column(entry, [24 * k for k in range(101)], cells)


@pytest.mark.parametrize("cells", [30, 45, 60])
def test_kr2_upwind_under_an_evaporating_surface_warns(cells, record_property):
    r = solved(evaporating(cells, "upwind"))
    w = [x for x in found(r, "W-RICHARDS-SOLUTE-DISPERSION") if "evaporating surface" in x.message]
    top = float(np.nanmax(np.asarray(r.solute.concentration["salt"])[-1]))
    record_property(f"kr2[{cells}]", {"surface_salt": top, "warned": bool(w)})
    assert w


def test_kr2_central_under_an_evaporating_surface_does_not(record_property):
    r = solved(evaporating(30, "central"))
    record_property("kr2[central]", float(np.nanmax(np.asarray(r.solute.concentration["salt"])[-1])))
    assert not [x for x in found(r, "W-RICHARDS-SOLUTE-DISPERSION") if "evaporating surface" in x.message]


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
