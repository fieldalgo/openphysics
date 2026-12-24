# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-RICHARDS-FRONT-RESOLUTION``: the infiltrated amount of one run, judged from the height of the elements against the depth of
the wet soil (``simcase.richards_front``). The references are the same documents on finer meshes and steps."""
import copy
import re

import numpy as np
import pytest

from simcase import Document, run
from simcase.richards_front import estimated_error, total, unsure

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
    assert "The estimate is rough" in note.message and "resolution_check: true" in note.message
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
    without = estimated_error({**front, "free_ends": 0})["elements"]
    assert estimated_error(front)["elements"] - without == pytest.approx(0.2 * front["height"] / 0.15)


def level(size, steps=10, water="0.3 m", days=0.5):
    """Water that stands at the left side of a square metre of dry loam."""
    ground = {"dimension": "2d", "length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1},
              "background": {"material": "loam"}}
    return document({"version": 1, "components": {"g": ground}}, {"element_size": f"{size} m"}, np.linspace(0, days * 24 * HOUR, steps + 1),
                    {"loam": {"soil_model": LOAM}}, water_level_elevation={"left": water})


def test_a_water_level_is_judged_on_what_stands_under_water():
    """RF-1 of the review of f6bac9ba9: the dry part of the side made the water look dry and the boundary long."""
    r = solve(level(0.1))
    front = r.fronts["left"]
    assert front["wet"] == 0.0 and front["width"] == pytest.approx(0.3, abs=0.1) and front["free_ends"] == 0
    error = amount(r, "left") / amount(solve(level(0.025, 30)), "left") - 1
    assert error > 0.05 and 0.4 * error < total(front) < 2.5 * error and told(r)
    rising = {"waveform": "table", "time": {"unit": "h", "values": [0, 6, 12]}, "values": {"unit": "m", "values": [0.1, 0.4, 0.2]}}
    front = solve(level(0.1, water=rising)).fronts["left"]
    assert front["width"] == pytest.approx(0.4, abs=0.1) and front["drive"] > 1.0


def course(heads, hours, steps=3, cells=50, **physics):
    table = {"waveform": "table", "time": {"unit": "h", "values": hours}, "values": {"unit": "m", "values": heads}}
    return column(cells, steps, prescribed_pressure_head={"top": table}, **physics)


def test_a_head_that_rises_within_the_steps_is_told():
    """RF-2 of the same review: the steps take the head at their ends, so the water comes too early."""
    heads, hours = [-10, -1, 0, 0], [0, 2, 4, 7]
    r, fine = solve(course(heads, hours)), solve(course(heads, hours, 60, 200))
    error, (note,) = amount(r) / amount(fine) - 1, told(r)
    assert error > 0.15 and 0.5 * error < total(r.fronts["top"]) < 2 * error
    assert "the head there changes within the steps" in note.message and "resolution_check: true" in note.message
    height, times = re.search(r"Elements (\S+) m high at the front and steps (\d+) times shorter where the head changes", note.message).groups()
    better = solve(course(heads, hours, 3 * int(times), int(np.ceil(1 / float(height)))))
    assert abs(amount(better) / amount(fine) - 1) < 0.05 and not told(better)
    assert solve(column(50)).fronts["top"]["drive"] == pytest.approx(1.0, abs=1e-12)


def test_the_course_of_the_head_is_weighed_by_the_conductivity():
    front = solve(course([-10, -1, 0, 0], [0, 2, 4, 7])).fronts["top"]
    h = -np.geomspace(10, 1e-7, 20001)
    wet = (1 + (3.6 * -h) ** 1.56) ** -(1 - 1 / 1.56)
    k = np.sqrt(wet) * (1 - (1 - wet ** (1.56 / 0.56)) ** (0.56 / 1.56)) ** 2
    drawn = np.concatenate([[0], np.cumsum((k[1:] + k[:-1]) / 2 * np.diff(h))])          # int K dh from -10 m, over K_s
    t = np.linspace(0, 6, 60001)
    of = np.interp(np.interp(t, [0, 2, 4, 7], [-10, -1, 0, 0]), h, drawn)
    ends = np.interp(np.interp([2, 4, 6], [0, 2, 4, 7], [-10, -1, 0, 0]), h, drawn).sum() * 2        # the run has steps of 2 h
    assert front["drive"] == pytest.approx(ends / np.trapezoid(of, t), rel=0.02)
    assert estimated_error(front)["course"] == pytest.approx(np.sqrt(front["drive"]) - 1) and front["drive"] > 1.2


def test_water_that_flows_out_again_counts():
    heads, hours = [0, 0, -1, -1], [0, 3, 3.2, 7]
    r = solve(course(heads, hours, 24, 20))
    front = r.fronts["top"]
    flow = np.diff(r.solved.cumulative_inflow_per_depth["top"])
    assert front["wet"] == 0.0 and front["returned"] == pytest.approx(flow[flow > 0].sum() / flow.sum() - 1) and front["returned"] > 0.05
    assert total(front) - total({**front, "returned": 0.0}) == pytest.approx(0.3 * front["returned"])
    (note,) = told(r)
    assert "of the water flowed out again" in note.message and "mostly too much" not in note.message


def test_water_from_a_given_flux_is_not_estimated():
    r = solve(column(10, inward_volumetric_flux={"top": "1e-6 m/s"}))
    (info,) = told(r, INFO)
    assert not told(r) and r.fronts == {} and "the given flux fixes how much water enters" in info.message and "read the front from the water content" in info.message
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


CRUST = {**LOAM, "residual_water_content": 0.1, "saturated_water_content": 0.39, "van_genuchten_alpha": "5.9 1/m",
         "van_genuchten_exponent": 1.48, "saturated_hydraulic_conductivity": "3.639e-6 m/s"}                # sandy clay loam
BELOW = {**LOAM, "residual_water_content": 0.057, "saturated_water_content": 0.41, "van_genuchten_alpha": "12.4 1/m",
         "van_genuchten_exponent": 2.28, "saturated_hydraulic_conductivity": "4.053e-5 m/s"}                # loamy sand


def crusted(size, steps=40, minutes=120, crust=CRUST, below=BELOW):
    """5 cm of a tight soil over a loose one, under water; the front ends 0.19 m deep."""
    ground = {"dimension": "2d", "length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 0.05, "ymin": 0, "ymax": 0.6},
              "background": {"material": "crust"}, "features": [{"name": "low", "type": "rect", "x": 0, "y": 0, "w": 0.05, "h": 0.55, "material": "low"}]}
    return document({"version": 1, "components": {"g": ground}}, {"element_size": f"{size} m"}, np.linspace(0, minutes * 60.0, steps + 1),
                    {"crust": {"soil_model": crust}, "low": {"soil_model": below}}, initial_pressure_head="-4.65 m",
                    prescribed_pressure_head={"top": "0 m"})


def test_a_thin_crust_that_the_front_has_passed_is_told():
    """RF-4 of the review of 70dcfd6a45: one or two elements in the crust let too much in while the front was there, and it stays."""
    r, fine = solve(crusted(0.05)), solve(crusted(0.0065, 80))
    error, (note,), front = amount(r) / amount(fine) - 1, told(r), r.fronts["top"]
    (layer,) = front["passed"]
    assert error > 0.1 and 0.4 * error < total(front) < 2.5 * error and estimated_error(front)["elements"] < 0.05
    assert "the front has passed 'background'" in note.message and layer["depth"] == pytest.approx(0.05, abs=1e-6)
    height = float(re.search(r"Elements (\S+) m high at the front and in 'background'", note.message).group(1))
    better = solve(crusted(height))
    assert abs(amount(better) / amount(fine) - 1) < 0.05 and not told(better)


def test_a_passed_soil_counts_by_its_share_of_the_resistance():
    r = solve(crusted(0.05))
    (layer,) = r.fronts["top"]["passed"]
    heads, y = np.asarray(r.solved.pressure_head), np.asarray(r.mesh.nodes)[:, 1]
    entry = min(heads[1:, np.isclose(y, 0.55)].mean(axis=1).max(), 0.0)
    wet = (1 + (12.4 * -entry) ** 2.28) ** -(1 - 1 / 2.28)
    k = 4.053e-5 * np.sqrt(wet) * (1 - (1 - wet ** (2.28 / 1.28)) ** (1.28 / 2.28)) ** 2
    crust, low = 0.05 / 3.639e-6, (r.fronts["top"]["depth"] - 0.05) / k
    assert layer["share"] == pytest.approx(crust / (crust + low), rel=1e-3) and 0.05 < layer["share"] < 0.95
    loose = solve(crusted(0.05, minutes=40, crust=BELOW, below=CRUST)).fronts["top"]             # a loose soil above holds nothing back
    assert loose["passed"][0]["share"] < 0.2 and estimated_error(loose)["passed"] < estimated_error(loose)["elements"]


def test_a_passed_soil_counts_by_the_head_that_is_lost_in_it():
    """The soil below stays far drier than wet, so the crust takes more of the head than of the resistance."""
    crust = {**LOAM, "van_genuchten_alpha": "2 1/m", "van_genuchten_exponent": 1.36, "saturated_hydraulic_conductivity": "5.3e-7 m/s"}
    below = {**LOAM, "van_genuchten_alpha": "2.2 1/m", "van_genuchten_exponent": 1.47, "saturated_hydraulic_conductivity": "2.4e-6 m/s"}
    doc = crusted(0.05, steps=11, minutes=120, crust=crust, below=below)
    doc["physics"]["p"]["initial_pressure_head"] = "-0.4 m"
    r = solve(doc)
    front, y, last = r.fronts["top"], np.asarray(r.mesh.nodes)[:, 1], np.asarray(r.solved.pressure_head)[-1]
    under = last[np.isclose(y, 0.55)].mean()
    assert front["passed"][0]["share"] == pytest.approx((0.05 - under) / (front["depth"] + 0.4), rel=1e-6) and under < -0.05
    doc["physics"]["p"]["gravity_direction"] = [0, 0]
    r = solve(doc)
    front, last = r.fronts["top"], np.asarray(r.solved.pressure_head)[-1]
    assert front["passed"][0]["loss"] == pytest.approx(-last[np.isclose(y, 0.55)].mean() / 0.4, rel=1e-6)


def test_a_passed_soil_that_leaves_the_estimate_unsure_is_told_as_not_judged():
    """Eight elements in the crust, a small share of it: an estimate below the limit that rests on that share."""
    r = solve(crusted(0.0065, 80))
    front, (info,) = r.fronts["top"], told(r, INFO)
    layer = unsure(front)
    assert not told(r) and total(front) < 0.05 < total({**front, "passed": [{**layer, "share": 1.0}]})
    assert "was not judged: the front has passed 'background'" in info.message and "resolution_check: true" in info.message
    assert "was not judged" in r.front_note() and unsure(solve(column(40)).fronts["top"]) is None and unsure(solve(crusted(0.05)).fronts["top"]) is None


def test_one_soil_in_two_regions_is_judged_as_one():
    r = solve(crusted(0.05, minutes=120, crust=LOAM, below=LOAM))
    e = estimated_error(r.fronts["top"])
    assert 0 < e["passed"] <= 1.3 * e["elements"]


def test_the_two_mesh_check_takes_the_place_of_the_estimate():
    r = solve(column(10, prescribed_pressure_head={"top": "0 m"}, resolution_check=True))
    assert not told(r) and not told(r, INFO) and r.front_judged()


def test_a_reason_accepts_the_warning():
    (note,) = told(solve(column(10, prescribed_pressure_head={"top": "0 m"}, accept={CODE: "a first look"})))
    assert note.acknowledged is not None
