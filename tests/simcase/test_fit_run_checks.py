"""simcase.fit on documents whose runs warn, and the checks of a fit's data (amendment 5 of the fit study).

* F23: a plane-strain cantilever of a nearly incompressible rubber (nu 0.495) warns W-MAGNITUDE at every run; the
  fit carries the code, names it beside the interval while it is unacknowledged, and strict refuses the first run;
* F24: P1 radiation across a thin grey gas (W-RADIATION-THIN), the same;
* F25: a document fit says that mesh and time-step error are not in its interval; a callable fit does not.

F23 (d) and F24 (c) are the review's own cases (amendment 5b): a 1 mm P1 cantilever whose fitted E is 7.06 against a
truth of 10 (locking: the interval note says that such error is not in the interval), and a P1 gas fitted to a
discrete-ordinates run, k 6.08 against 5; on 9f6238c8 neither fit held its run's warning.
"""

from __future__ import annotations

import copy
import json

import pytest

from simcase import FitError, fit, optimization

CANTILEVER = {"openphysics": "0.3", "name": "cantilever",
              "geometry": {"length_unit": "mm", "depth": None,
                           "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2},
                           "background": {"material": "rubber"}},
              "materials": {"rubber": {"youngs_modulus": "10 MPa", "poisson_ratio": 0.495}},
              "physics": {"beam": {"type": "mechanics.elasticity2d", "plane": "strain",
                                   "prescribed_displacement": {"left": {"x": "0 mm", "y": "0 mm"}},
                                   "traction": {"right": ["0 Pa", "1e4 Pa"]}}},
              "mesh": {"element_size": "2 mm"}}
ACCEPTED = copy.deepcopy(CANTILEVER)
ACCEPTED["materials"]["rubber"]["poisson_ratio"] = {"value": 0.495,
                                                     "accept": {"W-MAGNITUDE": "a nearly incompressible model rubber"}}
E = {"name": "E", "path": "materials.rubber.youngs_modulus", "lower": "1 MPa", "upper": "30 MPa", "start": "5 MPa"}

THIN_GAS = {"openphysics": "0.3", "name": "thin gas",
            "geometry": {"version": 1, "components": {"medium": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 0.1}, "background": {"material": "gas"}}}},
            "materials": {"gas": {"thermal_conductivity": "5 W/(m K)", "absorption_coefficient": "0.01 1/m"}},
            "physics": {"heat": {"type": "thermal.participating_radiation2d", "method": "p1",
                                 "prescribed_temperature": {"left": "1000 K", "right": "500 K"},
                                 "wall_radiation": {"left": {"emissivity": 1}, "right": {"emissivity": 1}},
                                 "symmetry": ["bottom", "top"]}},
            "mesh": {"element_size": "50 mm"}, "study": {"type": "single"},
            "results": {"derived": [{"name": "T", "type": "probe", "field": "temperature",
                                     "points": [[f"{x} m", "0.05 m"] for x in (0.2, 0.4, 0.6, 0.8)]}]}}
K_GAS = {"name": "k", "path": "materials.gas.thermal_conductivity", "lower": "0.5 W/(m K)", "upper": "50 W/(m K)",
         "start": "2 W/(m K)"}

MESH_WORDS = "mesh and time-step error are not in it"


def cantilever_rows(document=CANTILEVER):
    summary = optimization._run_point(document)["balance"]
    return [{"name": name, "result": f"balance.{key}", "value": summary[key]["value"], "unit": summary[key]["unit"],
             "sigma": 0.01 * summary[key]["value"]}
            for name, key in (("u", "maximum_displacement"), ("W", "strain_energy_per_depth"))]


def gas_rows():
    values = optimization._run_point(THIN_GAS)["derived"]["T"]["value"]
    return [{"name": f"T{i}", "result": f"derived.T[{i}]", "value": v, "unit": "K", "sigma": 0.5}
            for i, v in enumerate(values)]


@pytest.fixture(scope="module")
def cantilever_fit():
    return fit({"parameters": [dict(E)], "data": cantilever_rows()}, model=CANTILEVER)


@pytest.fixture(scope="module")
def gas_fit():
    return fit({"parameters": [dict(K_GAS)], "data": gas_rows()}, model=THIN_GAS)


def check_unacknowledged(result, code, path, name):
    assert result.status == "converged"
    entries = [w for w in result.run_warnings if w["code"] == code]
    assert len(entries) == 1, result.run_warnings
    w = entries[0]
    assert w["path"] == path and w["acknowledged"] is None and w["last_run"] is True
    assert w["runs"] == result.evaluations and w["message"]
    assert result.as_dict()["run_warnings"] == result.run_warnings
    line = next(x for x in result.report().splitlines() if x.lstrip().startswith(f"{name} = "))
    assert "interval [" in line and f"(unacknowledged in the last run: {code})" in line
    assert line.index("interval [") < line.index(code)
    assert any(code in x and path in x for x in result.report().splitlines() if "run warning" in x)


def test_f23_a_warning_of_every_run_is_carried_and_named_beside_the_interval(cantilever_fit):
    check_unacknowledged(cantilever_fit, "W-MAGNITUDE", "materials.rubber.poisson_ratio", "E")


def test_f24_a_thin_gas_warning_is_carried_and_named_beside_the_interval(gas_fit):
    check_unacknowledged(gas_fit, "W-RADIATION-THIN", "physics.heat.method", "k")


def test_f23_an_accepted_warning_is_carried_with_its_reason_and_not_beside_the_interval():
    result = fit({"parameters": [dict(E)], "data": cantilever_rows(ACCEPTED)}, model=ACCEPTED, strict=True)
    assert result.status == "converged"
    (w,) = [w for w in result.run_warnings if w["code"] == "W-MAGNITUDE"]
    assert w["acknowledged"] == "a nearly incompressible model rubber" and w["last_run"] is True
    assert "unacknowledged" not in result.report()


@pytest.mark.parametrize("document, parameter, code", [(CANTILEVER, E, "W-MAGNITUDE"),
                                                       (THIN_GAS, K_GAS, "W-RADIATION-THIN")])
def test_f23_f24_strict_refuses_the_first_run_with_an_unacknowledged_warning(document, parameter, code):
    data = cantilever_rows() if document is CANTILEVER else gas_rows()
    runs = []
    with pytest.raises(FitError) as caught:
        fit({"parameters": [dict(parameter)], "data": data}, model=document, strict=True,
            on_run=lambda point, summary: runs.append(point))
    assert caught.value.code == "E-FIT-STRICT" and code in str(caught.value) and "accept" in str(caught.value)
    assert len(runs) == 1


def test_f25_a_document_fit_says_that_mesh_and_time_step_error_are_not_in_its_interval(cantilever_fit):
    note = cantilever_fit.interval_note
    assert MESH_WORDS in note and "finer mesh" in note
    assert cantilever_fit.as_dict()["interval_note"] == note and note in cantilever_fit.report()
    callable_fit = fit({"parameters": [{"name": "a", "lower": 0, "upper": 2, "start": 0.5}],
                        "data": [{"name": "y", "result": "y", "value": 1.0, "sigma": 0.1}]},
                       model=lambda v: {"y": v["a"]})
    assert callable_fit.interval_note is None and callable_fit.run_warnings == []
    assert "mesh" not in callable_fit.report()


# -- F23 (d), F24 (c): the review's cases (amendment 5b) ----------------------------------------------------------

REVIEW_BAR = {"openphysics": "0.3", "name": "bar",
              "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 4},
                           "background": {"material": "m"}},
              "materials": {"m": {"youngs_modulus": "10 MPa", "poisson_ratio": 0.495}},
              "physics": {"b": {"type": "mechanics.elasticity2d", "plane": "strain",
                                "prescribed_displacement": {"left": {"x": "0 mm", "y": "0 mm"}},
                                "traction": {"right": ["0 Pa", "1e3 Pa"]}}},
              "mesh": {"element_size": "1 mm"}}
#: examples/simcase/participating_gas_slab.json as shipped, copied (the tests open no file of the checkout)
GAS_SLAB = json.loads(
    '{"openphysics": "0.3", "name": "Conduction and radiation across a gas layer", "geometry": {"version": 1, '
    '"components": {"medium": {"dimension": "2d", "length_unit": "m", "depth": null, "domain": {"xmin": 0, "xmax": 1, '
    '"ymin": 0, "ymax": 0.1}, "background": {"material": "gas"}}}}, "materials": {"gas": {"thermal_conductivity": '
    '"22.68 W/(m K)", "absorption_coefficient": "1 1/m", "source": "illustrative values: conduction and radiation of '
    'similar size, not a real gas"}}, "physics": {"heat": {"type": "thermal.participating_radiation2d", "method": '
    '"discrete-ordinates", "angular_quadrature": {"polar": 8, "azimuthal": 32}, "prescribed_temperature": {"left": '
    '"1000 K", "right": "500 K"}, "wall_radiation": {"left": {"emissivity": 1}, "right": {"emissivity": 1}}, '
    '"symmetry": ["bottom", "top"]}}, "mesh": {"element_size": "25 mm"}, "study": {"type": "single"}, "results": '
    '{"save_fields": true, "plots": false}}')


def review_bar():
    length, height, load, e_strain = 0.02, 0.004, 1e3 * 0.004, 1e7 / (1 - 0.495 ** 2)
    d = load * length ** 3 / (3 * e_strain * height ** 3 / 12) + load * length / ((5 / 6) * 1e7 / (2 * 1.495) * height)
    data = [{"name": f"u{i}", "result": "balance.maximum_displacement", "value": d * (1 + e) * 1e3, "unit": "mm",
             "sigma": d * 1e3 * 0.01} for i, e in enumerate((0.004, -0.006, 0.002, -0.003))]
    spec = {"parameters": [{"name": "E", "path": "materials.m.youngs_modulus", "lower": "1 MPa", "upper": "50 MPa",
                            "start": "5 MPa"}], "data": data}
    return spec, REVIEW_BAR


def review_gas():
    g = copy.deepcopy(GAS_SLAB)
    g["mesh"]["element_size"] = "50 mm"
    g["materials"]["gas"].update(thermal_conductivity="5 W/(m K)", absorption_coefficient="0.3 1/m")
    g["results"]["derived"] = [{"name": "T", "type": "probe", "field": "temperature",
                                "points": [[f"{x} m", "0.05 m"] for x in (0.1, 0.3, 0.5, 0.7, 0.9)]}]
    reference = optimization._run_point(g)
    p1 = copy.deepcopy(g)
    p1["physics"]["heat"]["method"] = "p1"
    p1["physics"]["heat"].pop("angular_quadrature")
    data = [{"name": f"T{i}", "result": f"derived.T[{i}]", "value": v, "unit": "K", "sigma": 3.0}
            for i, v in enumerate(reference["derived"]["T"]["value"])]
    spec = {"parameters": [{"name": "k", "path": "materials.gas.thermal_conductivity", "lower": "0.5 W/(m K)",
                            "upper": "50 W/(m K)", "start": "2 W/(m K)"}], "data": data}
    return spec, p1


@pytest.mark.parametrize("case, code, path, name", [
    (review_bar, "W-MAGNITUDE", "materials.m.poisson_ratio", "E"),
    (review_gas, "W-RADIATION-THIN", "physics.heat.method", "k")], ids=["F23d", "F24c"])
def test_f23d_f24c_the_reviews_lost_warnings_are_carried_and_strict_refuses_them(case, code, path, name):
    spec, document = case()
    result = fit(spec, model=document)
    check_unacknowledged(result, code, path, name)
    assert MESH_WORDS in result.interval_note
    runs = []
    with pytest.raises(FitError) as caught:
        fit(spec, model=document, strict=True, on_run=lambda point, summary: runs.append(point))
    assert caught.value.code == "E-FIT-STRICT" and len(runs) == 1

