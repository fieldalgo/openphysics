# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Parameter fitting (simcase.fit) on documents: recovery, what the data cannot separate, units, workers.

The documents are 20 mm x 2 mm slabs meshed at 1 mm, read by five temperature probes:

* F1-doc: 300 K on the left, a uniform source of 1e6 W/m^3, an inward flux q = 2e4 W/m^2 on the right, the
  material conductivity k = 2 W/(m K). T(x) = 300 K + x (q + Q L) / k - Q x^2 / (2 k): the curvature fixes k
  and the slope q. The data are the document's own run plus seeded noise of 0.05 K.
* F3-doc: both faces at 300 K with the source: T = 300 K + Q x (L - x) / (2 k) fixes Q / k only.
* F6: an elastic bar whose Young's modulus is fitted with bounds in GPa and in Pa.
"""

from __future__ import annotations

import copy
import json

import numpy as np
import pytest

import simcase.optimization as optimization
from simcase import FitError, fit
from simcase import parameter_fit as driver

XS = (2, 6, 10, 14, 18)
SLAB = {"openphysics": "0.3", "name": "slab",
        "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2},
                     "background": {"material": "wall"}},
        "materials": {"wall": {"thermal_conductivity": "2 W/(m K)"}},
        "physics": {"heat": {"type": "thermal.steady2d", "heat_source_density": "1e6 W/m^3",
                             "prescribed_temperature": {"left": "300 K"}, "inward_heat_flux": {"right": "2e4 W/m^2"}}},
        "mesh": {"element_size": "1 mm"},
        "results": {"derived": [{"name": "T", "type": "probe", "field": "temperature",
                                 "points": [[f"{x} mm", "1 mm"] for x in XS]}]}}
HELD = copy.deepcopy(SLAB)
HELD["physics"]["heat"]["prescribed_temperature"] = {"left": "300 K", "right": "300 K"}
del HELD["physics"]["heat"]["inward_heat_flux"]

K = {"name": "k", "path": "materials.wall.thermal_conductivity", "lower": "0.5 W/(m K)", "upper": "10 W/(m K)",
     "start": "1 W/(m K)"}
Q_FLUX = {"name": "q", "path": "physics.heat.inward_heat_flux.right", "lower": "0 W/m^2", "upper": "1e5 W/m^2",
          "start": "5e4 W/m^2"}
Q_SOURCE = {"name": "Q", "path": "physics.heat.heat_source_density", "lower": "1e5 W/m^3", "upper": "1e7 W/m^3",
            "start": "5e5 W/m^3"}


def temperatures(document) -> np.ndarray:
    return np.array(optimization._run_point(document)["derived"]["T"]["value"])


def noisy_rows(document, seed: int, sigma=0.05):
    y = temperatures(document) + np.random.default_rng(seed).normal(0.0, sigma, len(XS))
    return [{"name": f"T{i}", "result": f"derived.T[{i}]", "value": float(v), "unit": "K", "sigma": sigma}
            for i, v in enumerate(y)]


@pytest.fixture(scope="module")
def slab_spec():
    return {"parameters": [dict(K), dict(Q_FLUX)], "data": noisy_rows(SLAB, 0)}


@pytest.fixture(scope="module")
def slab_fit(slab_spec):
    return fit(slab_spec, model=SLAB)


def by_name(result):
    return {p["name"]: p for p in result.parameters}


# -- F1-doc -----------------------------------------------------------------------------------------

def test_f1_doc_a_material_value_and_a_physics_key_are_recovered(slab_fit):
    result = slab_fit
    assert result.status == "converged", result.message
    truth = {"k": 2.0, "q": 2e4}
    for name, p in by_name(result).items():
        lo, hi = p["interval"]
        assert lo <= truth[name] <= hi, (name, p["interval"])
        assert abs(p["value"] / truth[name] - 1) <= 0.01, (name, p["value"])
    assert by_name(result)["k"]["unit"] == "W/(m K)" and by_name(result)["q"]["unit"] == "W/m^2"
    assert result.jacobian["output_noise"] == 1e-12 and result.jacobian["step"] == pytest.approx(1e-6, rel=1e-12)
    assert "direct solve" in result.jacobian["noise_source"]
    assert result.document["materials"]["wall"]["thermal_conductivity"] == by_name(result)["k"]["text"]


def test_the_fit_is_saved_with_its_document(slab_fit, tmp_path):
    out = slab_fit.save(tmp_path / "fit")
    saved = json.loads((out / "fit.json").read_text(encoding="utf-8"))
    assert saved["status"] == "converged" and saved["evaluations"] == slab_fit.evaluations
    model = json.loads((out / "model.json").read_text(encoding="utf-8"))
    assert model["physics"]["heat"]["inward_heat_flux"]["right"] == by_name(slab_fit)["q"]["text"]


# -- F3-doc -----------------------------------------------------------------------------------------

def test_f3_doc_source_and_conductivity_are_not_separated_and_k_alone_is_recovered():
    data = noisy_rows(HELD, 1)
    both = fit({"parameters": [dict(Q_SOURCE), dict(K)], "data": data}, model=HELD)
    assert both.status == "converged", both.message
    p = by_name(both)
    separated = bool(both.not_determined) and {"Q", "k"} <= set(both.not_determined[0]["parameters"])
    correlated = (not separated and abs(both.correlation[0][1]) > 0.99
                  and "not determined within the bounds" in p["Q"]["flags"]
                  and "not determined within the bounds" in p["k"]["flags"])
    assert separated or correlated, (both.singular_values, both.correlation, p)
    if separated:
        assert p["Q"]["interval"] is None and p["k"]["interval"] is None
    alone = fit({"parameters": [dict(K)], "data": data}, model=HELD)
    k = alone.parameters[0]
    assert alone.status == "converged" and k["interval"][0] <= 2.0 <= k["interval"][1]
    assert abs(k["value"] / 2.0 - 1) <= 0.01


# -- F6 units, failures and refusals of a document ----------------------------------------------------

BAR = {"openphysics": "0.3", "name": "bar",
       "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2},
                    "background": {"material": "steel"}},
       "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
       "physics": {"bar": {"type": "mechanics.elasticity2d", "plane": "stress",
                           "prescribed_displacement": {"left": {"x": "0 mm", "y": "0 mm"}},
                           "traction": {"right": ["1e8 Pa", "0 Pa"]}}},
       "mesh": {"element_size": "1 mm"}}


def test_f6_a_modulus_in_gpa_is_reported_in_gpa_and_equals_the_fit_in_pa():
    summary = optimization._run_point(BAR)["balance"]
    data = [{"name": "u", "result": "balance.maximum_displacement", "value": summary["maximum_displacement"]["value"]
             * 1e3, "unit": "mm", "sigma": 1e-6},
            {"name": "W", "result": "balance.strain_energy_per_depth",
             "value": summary["strain_energy_per_depth"]["value"], "unit": "J/m", "sigma": 1e-4}]
    path = "materials.steel.youngs_modulus"
    gpa = fit({"parameters": [{"name": "E", "path": path, "lower": "100 GPa", "upper": "300 GPa",
                               "start": "150 GPa"}], "data": data}, model=BAR)
    pa = fit({"parameters": [{"name": "E", "path": path, "lower": "1e11 Pa", "upper": "3e11 Pa",
                              "start": "1.5e11 Pa"}], "data": data}, model=BAR)
    assert gpa.status == pa.status == "converged"
    e_gpa, e_pa = gpa.parameters[0], pa.parameters[0]
    assert e_gpa["unit"] == "GPa" and e_pa["unit"] == "Pa"
    assert abs(e_gpa["value"] / 200 - 1) <= 1e-6 and e_gpa["text"].endswith(" GPa")
    assert abs(e_gpa["value_si"] / e_pa["value_si"] - 1) <= 1e-12
    assert abs(e_gpa["standard_error"] * 1e9 / e_pa["standard_error"] - 1) <= 1e-9
    assert gpa.residuals[0]["unit"] == "m" and gpa.residuals[0]["sigma"] == pytest.approx(1e-9, rel=1e-12)


def test_f6_a_document_run_that_fails_ends_the_fit_with_its_words(monkeypatch, slab_spec):
    calls = {"n": 0}
    real = optimization._run_point

    def flaky(point, *args):
        calls["n"] += 1
        if calls["n"] == 3:
            raise RuntimeError("the mesher stopped")
        return real(point, *args)
    monkeypatch.setattr(optimization, "_run_point", flaky)
    result = fit(slab_spec, model=SLAB)
    assert result.status == "run_failed" and "RuntimeError: the mesher stopped" in result.message
    assert result.evaluations == 3 and result.history[-1]["error"] == "RuntimeError: the mesher stopped"


def refused(spec, model=SLAB):
    with pytest.raises(FitError) as caught:
        fit(spec, model=model)
    return caught.value


def test_a_geometry_parameter_is_refused_with_its_code_and_path():
    tree = copy.deepcopy(SLAB)
    tree["geometry"] = {"version": 1, "parameters": {"L": {"value": "20 mm"}}, "components": {"c": {
        "dimension": "2d", "length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": "L", "ymin": 0, "ymax": 2},
        "background": {"material": "wall"}}}}
    error = refused({"parameters": [{"name": "L", "path": "geometry.parameters.L.value", "lower": "10 mm",
                                     "upper": "30 mm"}], "data": noisy_rows(SLAB, 0)[:1]}, tree)
    assert error.spec_path == "parameters[0].path" and error.code == "E-CONTRACT"
    assert "remeshes" in str(error) and "physics and material values" in str(error)


def test_a_nested_leaf_the_sweep_refuses_is_refused_in_its_words():
    tree = copy.deepcopy(SLAB)
    tree["physics"]["heat"]["convection"] = {"top": {"heat_transfer_coefficient": "10 W/(m^2 K)",
                                                     "ambient_temperature": "300 K"}}
    nested = "physics.heat.convection.top.heat_transfer_coefficient"
    error = refused({"parameters": [{"name": "h", "path": nested, "lower": "1 W/(m^2 K)",
                                     "upper": "100 W/(m^2 K)"}], "data": noisy_rows(SLAB, 0)[:1]}, tree)
    assert error.spec_path == "parameters[0].path" and "names no value of this document" in str(error)


@pytest.mark.parametrize("change, path, words", [
    (lambda s: s["parameters"][0].update(upper="10 W/(m^2 K)"), "parameters[0].upper", ""),
    (lambda s: s["parameters"][0].update(upper="10 mW/(m K)"), "parameters[0].upper", "one unit"),
    (lambda s: s["parameters"][1].update(path=K["path"]), "parameters[1].path", "the same value"),
    (lambda s: s["parameters"][0].update(path="materials.nope.thermal_conductivity"), "parameters[0].path", ""),
    (lambda s: s.update(model=SLAB), "model", "given twice"),
])
def test_a_document_spec_that_cannot_run_is_refused_at_its_path(slab_spec, change, path, words):
    spec = copy.deepcopy(slab_spec)
    change(spec)
    error = refused(spec)
    assert error.spec_path == path and words in str(error), str(error)


def test_a_data_row_in_a_unit_of_another_quantity_is_refused_at_the_first_run(slab_spec):
    spec = copy.deepcopy(slab_spec)
    spec["data"][2]["unit"] = "m"
    assert refused(spec).spec_path == "data[2].unit"
    spec["data"][2]["unit"] = "K"
    spec["data"][4]["result"] = "derived.T[9]"
    assert refused(spec).spec_path == "data[4].result"


def test_a_data_row_in_degc_is_converted_and_its_sigma_is_a_difference(slab_spec):
    spec = copy.deepcopy(slab_spec)
    row = spec["data"][0]
    spec["data"][0] = {**row, "value": row["value"] - 273.15, "unit": "degC"}
    spec["parameters"] = [dict(K)]
    spec["parameters"][0]["start"] = "2 W/(m K)"
    spec["max_evaluations"] = 2
    result = fit(spec, model=SLAB)                     # the budget ends it; the rows are bound at the first run
    assert result.status == "not_converged" and "budget" in result.message
    assert result.history[0]["cost"] is not None


# -- the step from a document's solver tolerance ------------------------------------------------------

def test_the_output_noise_of_a_document_is_its_largest_relative_tolerance():
    assert driver._document_noise(SLAB)[0] == 1e-12
    species = {"physics": {"c": {"type": "species.transport2d"}}}
    noise, source = driver._document_noise(species)
    assert noise == 1e-6 and source == "physics.c.relative_tolerance (the kind's default)"
    joule = {"physics": {"j": {"type": "joule.temperature2d", "iteration": {"relative_tolerance": 1e-7}},
                         "h": {"type": "thermal.steady2d"}}}
    assert driver._document_noise(joule) == (1e-7, "physics.j.iteration.relative_tolerance")
    fsi = {"physics": {"f": {"type": "fsi.transient2d"}}}
    assert driver._document_noise(fsi)[0] == driver.UNSTATED_TOLERANCE
    assert driver._jacobian({}, species)["step"] == pytest.approx(1e-3, rel=1e-12)
    assert driver._jacobian({"jacobian": {"scheme": "central"}}, species)["step"] == pytest.approx(1e-2, rel=1e-12)


# -- F7 workers ---------------------------------------------------------------------------------------

def bits(result):
    return ([float(p["value_si"]).hex() for p in result.parameters],
            [[None if c is None else float(c).hex() for c in row] for row in result.covariance],
            result.evaluations, [h["scaled"] for h in result.history])


def test_f7_workers_give_the_same_fit_bit_for_bit(slab_spec, slab_fit):
    one = fit(slab_spec, model=SLAB, workers=1)
    two = fit(slab_spec, model=SLAB, workers=2)
    assert one.status == two.status == "converged"
    assert bits(one) == bits(two) == bits(slab_fit)
    assert one.as_dict()["parameters"] == two.as_dict()["parameters"] == slab_fit.as_dict()["parameters"]
