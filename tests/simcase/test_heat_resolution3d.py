"""``W-HEAT-RESOLUTION`` of ``thermal.steady3d``: the run against quadratic elements on the same mesh."""
import copy

import numpy as np
import pytest

import simcase
from simcase import heat_resolution3d

# a chip on a plate one element thick that conducts badly: the peak is 14 % low on this mesh with no other warning
CHIP = {
    "openphysics": "0.3", "name": "chip 3d",
    "geometry": {"version": 1, "components": {"p": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 22.56, "ymin": 0, "ymax": 9.86, "zmin": 0, "zmax": 1.608},
        "background": {"material": None},
        "features": [
            {"name": "plate", "type": "box", "xmin": 0, "ymin": 0, "zmin": 0, "xmax": 22.56, "ymax": 9.86,
             "zmax": 1.012, "material": "plate"},
            {"name": "chip", "type": "box", "xmin": 12.871, "ymin": 4.479, "zmin": 1.012, "xmax": 21.989,
             "ymax": 8.464, "zmax": 1.608, "material": "chip"}]}}},
    "materials": {"plate": {"thermal_conductivity": "0.118105 W/(m K)"},
                  "chip": {"thermal_conductivity": "319.342 W/(m K)"}},
    "physics": {"heat": {"type": "thermal.steady3d", "heat_source_density": {"chip": "11810.5 W/m^3"},
                         "prescribed_temperature": {"z0": "300 K"}}},
    "mesh": {"element_size": "1.61143 mm"}, "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False}}


# four layers cooled on one side: the lowest temperature is 17 % high on this mesh with no other warning
LAYERS = {
    "openphysics": "0.3", "name": "layers 3d",
    "geometry": {"version": 1, "components": {"p": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 16.62, "ymin": 0, "ymax": 5.88, "zmin": 0, "zmax": 4.805},
        "background": {"material": None},
        "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
            {"name": "L0", "thickness": 0.876, "material": "m0"}, {"name": "L1", "thickness": 2.166, "material": "m1"},
            {"name": "L2", "thickness": 1.189, "material": "m2"}, {"name": "L3", "thickness": 0.574, "material": "m3"}]}]}}},
    "materials": {"m0": {"thermal_conductivity": "2000 W/(m K)"}, "m1": {"thermal_conductivity": "38.8621 W/(m K)"},
                  "m2": {"thermal_conductivity": "1870.07 W/(m K)"}, "m3": {"thermal_conductivity": "209.007 W/(m K)"}},
    "physics": {"heat": {"type": "thermal.steady3d", "heat_source_density": {"m2": "1.74931e+06 W/m^3"},
                         "convection": {"left": {"heat_transfer_coefficient": "42827 W/(m^2 K)",
                                                 "ambient_temperature": "300 K"}}}},
    "mesh": {"element_size": "3.20333 mm"}, "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False}}

# six layers held on the left and convected on the right: the peak lies between two vertices of the quadratic solve,
# which its vertex values miss; the run is some 43 % low there
SIX = {
    "openphysics": "0.3", "name": "six layers",
    "geometry": {"version": 1, "components": {"p": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 11.73, "ymin": 0, "ymax": 13.792, "zmin": 0, "zmax": 3.697},
        "background": {"material": None},
        "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
            {"name": f"L{i}", "thickness": t, "material": f"m{i}"}
            for i, t in enumerate((0.321, 0.063, 1.358, 0.075, 1.856, 0.024))]}]}}},
    "materials": {f"m{i}": {"thermal_conductivity": f"{k} W/(m K)"}
                  for i, k in enumerate((1885.24, 374.417, 5.77361, 37.8753, 1467.01, 0.167986))},
    "physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"left": "300 K"},
                         "convection": {"right": {"heat_transfer_coefficient": "13966.9 W/(m^2 K)",
                                                  "ambient_temperature": "400 K"}}}},
    "mesh": {"element_size": "2.5053 mm"}, "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False}}

# a plate heated inside, held at 300 K below and at 339.7 K on the fin's top: both ends of the model are the held
# temperatures, exact on any mesh, while the plate's highest temperature is some 24 % of its rise too low
FINS = {
    "openphysics": "0.3", "name": "fins",
    "geometry": {"version": 1, "components": {"p": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 24.0566, "ymin": 0, "ymax": 9.9877, "zmin": 0, "zmax": 5.3621},
        "background": {"material": None},
        "features": [
            {"name": "plate", "type": "box", "xmin": 0.0, "xmax": 24.0566, "ymin": 0.0, "ymax": 9.9877, "zmin": 0.0,
             "zmax": 1.0299, "material": "plate"},
            {"name": "fin0", "type": "box", "xmin": 17.0372, "xmax": 18.6079, "ymin": 5.8598, "ymax": 7.7504,
             "zmin": 1.0299, "zmax": 5.3621, "material": "fin0"}]}}},
    "materials": {"plate": {"thermal_conductivity": "1.75361 W/(m K)"}, "fin0": {"thermal_conductivity": "22.7691 W/(m K)"}},
    "physics": {"heat": {"type": "thermal.steady3d", "heat_source_density": {"plate": "733691 W/m^3"},
                         "prescribed_temperature": {"z0": "300 K", "fin0.z1": "339.7 K"}}},
    "mesh": {"element_size": "1.71833 mm"}, "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False}}

def _run(data):
    return simcase.run(simcase.Document.from_dict(copy.deepcopy(data)), verbose=False)


def _codes(result):
    return [d.code for d in result.doc.diagnostics]


def _found(result, code="W-HEAT-RESOLUTION"):
    return [d for d in result.doc.diagnostics if d.code == code]


def _cooled(data):
    out = copy.deepcopy(data)
    source = out["physics"]["heat"]["heat_source_density"]
    for key, value in source.items():
        number, unit = value.split(" ", 1)
        source[key] = f"-{number} {unit}"
    return out


def _convected(data):
    out = copy.deepcopy(data)
    del out["physics"]["heat"]["prescribed_temperature"]
    out["physics"]["heat"]["convection"] = {"z0": {"heat_transfer_coefficient": "2732.23 W/(m^2 K)",
                                                   "ambient_temperature": "300 K"}}
    return out


def _thinner(data):
    out = copy.deepcopy(data)
    out["materials"]["plate"]["thermal_conductivity"] = "0.5 W/(m K)"
    return out


@pytest.fixture(scope="module")
def chip():
    return _run(CHIP)


def test_a_quiet_coarse_chip_warns_with_a_size(chip):
    found = _found(chip)
    assert len(found) == 1 and "W-SOURCE-RESOLUTION" not in _codes(chip)
    words = found[0].message
    assert "highest temperature is 14.3 % of the span too low" in words
    assert "to mesh.controls" in words and "then run again" in words
    assert words.endswith("this check warned again; then make it smaller once more")


def test_a_lone_layers_feature_is_advised_the_size_it_takes():
    # the extrude route refuses mesh.controls, so the advice names the sizes that act there
    found = _found(_run(LAYERS))
    assert len(found) == 1
    words = found[0].message
    assert "lowest temperature is 16.9 % of the span too high" in words
    assert "mesh.controls" not in words and "give mesh.element_size" in words
    finer = copy.deepcopy(LAYERS)
    finer["mesh"]["element_size"] = "0.7 mm"           # at 1 mm a layer's lowest temperature is still 4.6 % low
    assert "W-HEAT-RESOLUTION" not in _codes(_run(finer))


def test_a_region_off_while_both_ends_are_held_warns():
    found = _found(_run(FINS))
    assert len(found) == 1
    words = found[0].message
    assert "in plate the highest temperature is 19.8 % of its rise too low" in words
    assert "while both ends of the whole model are within 3.5 %" in words
    assert "in fin0 the lowest temperature is 15.8 % of its rise too low" in words


def test_a_whole_model_warning_names_its_regions_too(chip):
    words = _found(chip)[0].message
    assert "the highest temperature is 14.3 % of the span too low" in words
    assert "(and in chip the lowest temperature is 14.4 % of its rise too low" in words


def test_the_region_part_changes_no_result(monkeypatch):
    checked = _run(FINS)
    monkeypatch.setattr(heat_resolution3d, "regions_beyond", lambda *a, **k: [])
    plain = _run(FINS)
    assert "W-HEAT-RESOLUTION" not in _codes(plain)
    assert np.array_equal(checked.solution.temperature, plain.solution.temperature)


def test_one_region_is_not_compared():
    from types import SimpleNamespace
    mesh = SimpleNamespace(region_names=["only"], regions=np.zeros(1, dtype=int))
    cells = np.array([[0, 1, 2, 3]])
    assert heat_resolution3d.regions_beyond(np.array([300.0, 301, 302, 303]), np.array([300.0, 310, 320, 330]),
                                            cells, cells, mesh, (300.0, 330.0), 30.0) == []


def test_a_node_two_regions_share_counts_in_both():
    from types import SimpleNamespace
    # two tetrahedra sharing the face 1-2-3; node 3 is the peak of both regions on the fine solve
    mesh = SimpleNamespace(region_names=["a", "b"], regions=np.array([0, 1]))
    cells = np.array([[0, 1, 2, 3], [4, 1, 2, 3]])
    run = np.array([300.0, 300.0, 300.0, 330.0, 300.0])
    fine = np.array([300.0, 300.0, 300.0, 340.0, 300.0])
    found = heat_resolution3d.regions_beyond(run, fine, cells, cells, mesh, (300.0, 300.0), 40.0)
    assert sorted((b[1], b[2]) for b in found) == [("a", "highest"), ("b", "highest")]


def test_the_check_leaves_the_result_as_it_was(chip, monkeypatch):
    monkeypatch.setattr(heat_resolution3d, "MOST", 0)
    unchecked = _run(CHIP)
    assert "W-HEAT-RESOLUTION" not in _codes(unchecked)
    assert np.array_equal(unchecked.solution.temperature, chip.solution.temperature)
    assert np.array_equal(unchecked.mesh.nodes, chip.mesh.nodes)


@pytest.mark.parametrize("make", [lambda d: d, _convected, _thinner], ids=["held", "convected", "thinner"])
def test_a_cooled_chip_is_judged_as_the_heated_one(make, monkeypatch):
    seen = []
    measure = heat_resolution3d.error_of
    monkeypatch.setattr(heat_resolution3d, "error_of", lambda *a: seen.append(measure(*a)) or seen[-1])
    heated, cooled = _run(make(CHIP)), _run(_cooled(make(CHIP)))
    (up, end_up, _), (down, end_down, _) = seen
    assert (end_up, end_down) == (0, 1)                  # the peak of the heated chip, the trough of the cooled one
    assert abs(down) == pytest.approx(abs(up), rel=1e-9)
    assert len(_found(heated)) == len(_found(cooled))


def test_a_failed_quadratic_solve_leaves_check_failed(chip, monkeypatch):
    import galerkin.thermal3d as gt
    linear = gt.solve_steady_heat_3d

    def broken(mesh, **kwargs):
        if kwargs.get("element_order") == 2:
            raise MemoryError("no room for the quadratic system")
        return linear(mesh, **kwargs)
    monkeypatch.setattr(gt, "solve_steady_heat_3d", broken)
    failed = _run(CHIP)
    assert "W-HEAT-RESOLUTION" not in _codes(failed)
    words = _found(failed, "W-CHECK-FAILED")[0].message
    assert "MemoryError" in words and "The result stands" in words
    assert np.array_equal(failed.solution.temperature, chip.solution.temperature)


def test_a_peak_between_vertices_is_seen():
    # the ends of the quadratic solve are read at every node, the mid-edge nodes too
    found = _found(_run(SIX))
    assert len(found) == 1
    assert "the highest temperature is 43.8 % of the span too low" in found[0].message


def test_a_quadratic_solve_that_is_not_finite_leaves_check_failed(chip, monkeypatch):
    import galerkin.thermal3d as gt
    linear = gt.solve_steady_heat_3d

    def spoiled(mesh, **kwargs):
        result = linear(mesh, **kwargs)
        if kwargs.get("element_order") == 2:
            result.full_temperature[0] = np.nan
        return result
    monkeypatch.setattr(gt, "solve_steady_heat_3d", spoiled)
    failed = _run(CHIP)
    assert "W-HEAT-RESOLUTION" not in _codes(failed)
    words = _found(failed, "W-CHECK-FAILED")[0].message
    assert "not finite" in words and "The result stands" in words
    assert np.array_equal(failed.solution.temperature, chip.solution.temperature)


def test_a_mesh_beyond_the_limit_warns_that_it_is_not_checked(chip, monkeypatch):
    monkeypatch.setattr(heat_resolution3d, "MOST", 100)
    large = _run(CHIP)
    words = _found(large, "W-CHECK-FAILED")[0].message
    assert "tetrahedra, more than the 100" in words and "check_resolution" in words
    assert "W-HEAT-RESOLUTION" not in _codes(large) and not _found(large, "I-HEAT-RESOLUTION-SKIPPED")
    assert np.array_equal(large.solution.temperature, chip.solution.temperature)


def test_check_resolution_false_leaves_one_line(monkeypatch):
    monkeypatch.setattr(heat_resolution3d, "MOST", 100)
    off = copy.deepcopy(CHIP)
    off["physics"]["heat"]["check_resolution"] = False
    quiet = _run(off)
    assert [d.code for d in quiet.doc.diagnostics if "RESOLUTION" in d.code or d.code == "W-CHECK-FAILED"] \
        == ["I-HEAT-RESOLUTION-SKIPPED"]
    assert "check_resolution is false" in _found(quiet, "I-HEAT-RESOLUTION-SKIPPED")[0].message


def test_check_resolution_takes_true_or_false():
    wrong = copy.deepcopy(CHIP)
    wrong["physics"]["heat"]["check_resolution"] = "no"
    with pytest.raises(simcase.DocumentError) as refused:
        _run(wrong)
    assert "check_resolution: expected true or false" in str(refused.value)


@pytest.mark.parametrize("arguments, why", [
    ({"thermal_conductivity": {"a": np.eye(3)}}, "direction"),
    ({"thermal_conductivity": 1.0, "radiation": {"z1": (0.5, 300.0)}}, "radiation"),
    ({"thermal_conductivity": 1.0, "natural_convection": {"z1": object()}}, "natural convection"),
    ({"thermal_conductivity": 1.0, "enclosure_radiation": {"z1": object()}}, "enclosure radiation"),
    ({"thermal_conductivity": 1.0, "motion": object()}, "motion"),
    ({"thermal_conductivity": 1.0, "thermal_contact_conductance": {("a", "b"): 1.0}}, "contact conductance"),
    ({"thermal_conductivity": 1.0, "element_order": 2}, "quadratic"),
])
def test_the_reasons_it_is_not_made(arguments, why):
    assert why in heat_resolution3d._skipped(arguments, {})


def test_a_temperature_model_is_not_checked():
    class Model:
        def evaluate(self, temperature):
            return temperature
    assert "temperature" in heat_resolution3d._skipped({"thermal_conductivity": {"a": Model()}}, {})
    assert "one value" in heat_resolution3d._skipped({"thermal_conductivity": 1.0}, {"z0": np.array([1.0, 2.0])})


def test_a_linear_field_stays_quiet():
    slab = copy.deepcopy(CHIP)
    slab["geometry"]["components"]["p"]["features"] = slab["geometry"]["components"]["p"]["features"][:1]
    slab["geometry"]["components"]["p"]["domain"]["zmax"] = 1.012
    slab["physics"]["heat"] = {"type": "thermal.steady3d", "prescribed_temperature": {"x0": "350 K", "x1": "300 K"}}
    quiet = _run(slab)
    assert not _found(quiet) and not _found(quiet, "I-HEAT-RESOLUTION-SKIPPED")


def test_a_source_warning_answers_for_the_mesh():
    coarse = copy.deepcopy(CHIP)
    coarse["mesh"]["element_size"] = "3 mm"
    coarse["materials"]["chip"]["thermal_conductivity"] = "0.2 W/(m K)"
    answered = _run(coarse)
    assert "W-SOURCE-RESOLUTION" in _codes(answered) and "W-HEAT-RESOLUTION" not in _codes(answered)
