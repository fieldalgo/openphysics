# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-RICHARDS-FRONT-RESOLUTION``: the infiltrated amount of one run, judged from the height of the elements against the depth of
the wet soil (``simcase.richards_front``). The references are the same documents on finer meshes and steps."""
import copy
import re

import numpy as np
import pytest

from simcase import Document, run
from simcase.richards_front import estimated_error

CODE, INFO = "W-RICHARDS-FRONT-RESOLUTION", "I-RICHARDS-FRONT-NOT-JUDGED"
LOAM = {"type": "van_genuchten_mualem", "residual_water_content": 0.078, "saturated_water_content": 0.43, "van_genuchten_alpha": "3.6 1/m",
        "van_genuchten_exponent": 1.56, "pore_connectivity": 0.5, "saturated_hydraulic_conductivity": "2.889e-6 m/s"}
HOUR = 3600.0


def solve(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def told(result, code=CODE):
    return [d for d in result.doc.diagnostics if d.code == code]


def document(geometry, mesh, times, materials=None, **physics):
    p = {"type": "flow.richards2d", "gravity_direction": [0, -1], "initial_pressure_head": "-10 m", **physics}
    return {"openphysics": "0.3", "name": "front", "geometry": geometry, "materials": materials or {}, "physics": {"p": p}, "mesh": mesh,
            "results": {"save_fields": False, "plots": False},
            "study": {"type": "transient", "time": {"unit": "s", "values": [float(t) for t in times]}}}


def column(cells, steps=24, hours=6.0, **physics):
    domain = {"xmin": 0.0, "xmax": 0.1, "ymin": 0.0, "ymax": 1.0}
    physics = physics or {"prescribed_pressure_head": {"top": "0 m"}}
    return document({"length_unit": "m", "depth": None, "domain": domain}, {"subdivision_count": [1, cells]},
                    np.linspace(0, hours * HOUR, steps + 1), soil_model=LOAM, **physics)


def strip(size, steps=12, width=0.15):
    """Water over a part of the top: the flux is singular where it ends."""
    ground = {"dimension": "2d", "length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 0.6, "ymin": 0, "ymax": 0.6},
              "background": {"material": "loam"}, "features": [{"name": "pond", "type": "segment", "points": [[0, 0.6], [width, 0.6]]}],
              "boundary_tags": [{"tag": "wet", "select": {"boundary": {"feature": "pond"}}}]}
    return document({"version": 1, "components": {"g": ground}}, {"element_size": f"{size} m"}, np.linspace(0, 6 * HOUR, steps + 1),
                    {"loam": {"soil_model": LOAM}}, prescribed_pressure_head={"wet": "0 m"})


def amount(result, name="top"):
    return result.summary()["cumulative_inflow_per_depth"][name]["values"][-1]


def test_a_front_on_high_elements_is_told_with_its_error_and_a_height():
    r, fine = solve(column(10)), solve(column(80, 96))
    error, (note,) = amount(r) / amount(fine) - 1, told(r)
    said = r.summary()["estimated_infiltration_error"]["top"]
    assert error > 0.1 and 0.5 * error < said < 2 * error
    assert note.path == "physics.p.prescribed_pressure_head.top" and note.severity == "warning" and not told(r, INFO)
    height = float(re.search(r"Elements (\S+) m high", note.message).group(1))
    better = solve(column(int(np.ceil(1 / height))))
    assert abs(amount(better) / amount(fine) - 1) < 0.05 and not told(better) and not told(better, INFO)


def test_the_depth_is_that_of_the_water_gained():
    r = solve(column(40))
    dry = 0.078 + 0.352 * (1 + 36.0 ** 1.56) ** -(1 - 1 / 1.56)
    sharp = amount(r) / 0.1 / (0.43 - dry)                              # as if all behind the front were saturated
    assert r.fronts["top"]["depth"] == pytest.approx(sharp, rel=0.15) and r.fronts["top"]["height"] == pytest.approx(0.025)


def test_one_step_is_told():
    (note,) = told(solve(column(40, steps=1)))
    assert "it entered in 1 step" in note.message and "4 steps" in note.message


def test_the_free_end_of_a_strip_counts():
    r, fine = solve(strip(0.05)), solve(strip(0.0125, 36))
    error = amount(r, "wet") / amount(fine, "wet") - 1
    front = r.fronts["wet"]
    assert front["free_ends"] == 1 and front["width"] == pytest.approx(0.15) and solve(column(10)).fronts["top"]["free_ends"] == 0
    assert error > 0.1 and 0.5 * error < r.summary()["estimated_infiltration_error"]["wet"] < 2 * error and told(r)
    without = estimated_error({**front, "free_ends": 0})[0]
    assert estimated_error(front)[0] - without == pytest.approx(0.2 * front["height"] / 0.15)


def test_water_from_a_given_flux_is_not_estimated():
    r = solve(column(10, inward_volumetric_flux={"top": "1e-6 m/s"}))
    (info,) = told(r, INFO)
    assert not told(r) and r.fronts == {} and "the given flux fixes how much water enters" in info.message
    both = solve(column(10, inward_volumetric_flux={"left": "1e-7 m/s"}, prescribed_pressure_head={"top": "0 m"}))
    assert told(both) and told(both, INFO) and "; front resolution not judged" in both.front_note()


def test_a_front_inside_one_element_above_a_water_table_is_found():
    doc = column(5, hours=1.0)
    del doc["physics"]["p"]["initial_pressure_head"]
    doc["physics"]["p"]["initial_water_table"] = ["0 m", "0.7 m"]
    assert "top" in solve(doc).fronts


def test_the_soil_at_the_front_is_read():
    """A coarse sand above the loam: the front stands in the loam."""
    ground = {"dimension": "2d", "length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 0.1, "ymin": 0, "ymax": 1}, "background": {
        "material": "sand"}, "features": [{"name": "low", "type": "rect", "x": 0, "y": 0, "w": 0.1, "h": 0.9, "material": "loam"}]}
    sand = {**LOAM, "van_genuchten_alpha": "14.5 1/m", "van_genuchten_exponent": 2.68, "saturated_hydraulic_conductivity": "8.25e-5 m/s"}
    r = solve(document({"version": 1, "components": {"g": ground}}, {"element_size": "0.05 m"}, np.linspace(0, 6 * HOUR, 25),
                       {"sand": {"soil_model": sand}, "loam": {"soil_model": LOAM}}, prescribed_pressure_head={"top": "0 m"}))
    alone = solve(column(20)).fronts["top"]
    assert r.fronts["top"]["depth"] > 0.15 and r.fronts["top"]["length"] == pytest.approx(alone["length"], rel=0.05)


def test_the_two_mesh_check_takes_the_place_of_the_estimate():
    r = solve(column(10, prescribed_pressure_head={"top": "0 m"}, resolution_check=True))
    assert not told(r) and not told(r, INFO) and r.front_judged()


def test_a_reason_accepts_the_warning():
    (note,) = told(solve(column(10, prescribed_pressure_head={"top": "0 m"}, accept={CODE: "a first look"})))
    assert note.acknowledged is not None
