# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.fit against several curves of documents: load cases, the noise source, points left out, workers.

The slab is the 20 mm x 2 mm one of test_fit_documents.py (300 K on the left, five temperature probes):

* M5: two load cases of one document. "source": a uniform source Q and an insulated right face, so the temperatures
  see Q / k only; "flux": no source and a known inward flux of 2e4 W/m^2, so they see k only. Fitting k (both
  curves) and Q ("source" only) recovers both, and Q is determined only by the curves together;
* M5b: the output noise of a slab and an iterative Joule rectangle is the rectangle's tolerance, with no run;
* M8: rows of a CSV left out equal the CSV without them; their model value is a run of the fitted document;
* M10: workers and a pool that returns the runs in reverse order give the serial fit bit for bit.
"""

from __future__ import annotations

import copy

import numpy as np
import pytest

import simcase.optimization as optimization
from simcase import fit, fit_check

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
K = {"name": "k", "path": "materials.wall.thermal_conductivity", "lower": "0.5 W/(m K)", "upper": "10 W/(m K)",
     "start": "1 W/(m K)"}
Q = {"name": "Q", "path": "physics.heat.heat_source_density", "lower": "1e5 W/m^3", "upper": "1e7 W/m^3",
     "start": "5e5 W/m^3"}
SOURCE = {"physics.heat.inward_heat_flux.right": "0 W/m^2", "physics.heat.heat_source_density": "1e6 W/m^3"}
FLUX = {"physics.heat.heat_source_density": "0 W/m^3", "physics.heat.inward_heat_flux.right": "2e4 W/m^2"}


def case(changes):
    from simcase import sweep_point
    doc = SLAB
    for path, text in changes.items():
        doc = sweep_point(doc, path, text)
    return doc


def temperatures(document) -> np.ndarray:
    return np.array(optimization._run_point(document)["derived"]["T"]["value"])


def noisy(document, seed, prefix):
    y = temperatures(document) + np.random.default_rng(seed).normal(0.0, 0.05, len(XS))
    return [{"name": f"{prefix}{i}", "result": f"derived.T[{i}]", "value": float(v), "unit": "K"}
            for i, v in enumerate(y)]


def m5_spec():
    return {"model": SLAB, "parameters": [dict(K), dict(Q)],
            "curves": [{"name": "source", "case": {"physics.heat.inward_heat_flux.right": "0 W/m^2"},
                        "data": noisy(case(SOURCE), 0, "S"), "sigma": "0.05 K"},
                       {"name": "flux", "case": {"physics.heat.heat_source_density": "0 W/m^3"},
                        "parameters": ["k"], "data": noisy(case(FLUX), 1, "F"), "sigma": "0.05 K"}]}


@pytest.fixture(scope="module")
def m5_fit():
    return fit(m5_spec())


def by_name(result):
    return {p["name"]: p for p in result.parameters}


def bits(result):
    return ([float(p["value_si"]).hex() for p in result.parameters],
            [[None if c is None else float(c).hex() for c in row] for row in result.covariance],
            result.evaluations, [(h.get("curve"), h["scaled"], h["values"]) for h in result.history])


def test_m5_two_load_cases_recover_k_and_q_and_q_is_determined_only_together(m5_fit):
    result = m5_fit
    assert result.status == "converged", result.message
    truth = {"k": 2.0, "Q": 1e6}
    for name, p in by_name(result).items():
        lo, hi = p["interval"]
        assert lo <= truth[name] <= hi, (name, p["interval"])
        assert abs(p["value"] / truth[name] - 1) <= 0.01, (name, p["value"])
    assert "determined only by the curves together" in by_name(result)["Q"]["flags"]
    assert "determined only by the curves together" not in by_name(result)["k"]["flags"]
    assert result.documents[1]["physics"]["heat"]["heat_source_density"] == "0 W/m^3"


def test_m5_a_curve_reruns_only_for_its_own_parameters(m5_fit):
    seen = {}
    for h in m5_fit.history:
        own = tuple(sorted(h["values"].items()))
        assert (h["curve"], own) not in seen, h               # each (curve, own values) runs once
        seen[(h["curve"], own)] = h["index"]
    assert m5_fit.evaluations == len(seen)
    flux = [h for h in m5_fit.history if h["curve"] == "flux"]
    assert all(set(h["values"]) == {"k"} for h in flux)
    assert len({h["values"]["k"] for h in flux}) == len(flux)


def test_m5c_a_wrong_load_on_the_one_curve_that_determines_k_is_named_at_k(m5_fit):
    """Only "flux" determines k ("source" sees Q / k only), so nothing else in the data checks k. Written as
    1000 W/m^2 where the data were made with 1200, the load moves k to about 1.67 (truth 2) with a chi-square that
    raises no alarm; the line at k says which curve alone fixes it, in the flags of the result and in the report."""
    words = "only curve 'flux' determines k; nothing else in these data checks it"
    spec = m5_spec()
    made = dict(FLUX, **{"physics.heat.inward_heat_flux.right": "1200 W/m^2"})
    spec["curves"][1]["case"] = {"physics.heat.heat_source_density": "0 W/m^3",
                                 "physics.heat.inward_heat_flux.right": "1000 W/m^2"}
    spec["curves"][1]["data"] = noisy(case(made), 1, "F")
    wrong = fit(spec)
    assert wrong.status == "converged", wrong.message
    k = by_name(wrong)["k"]
    assert not k["interval"][0] <= 2.0 <= k["interval"][1], k["interval"]
    assert wrong.goodness_of_fit["probability"] > 0.01 and not wrong.disagreeing
    for result in (wrong, m5_fit):
        assert words in by_name(result)["k"]["flags"], by_name(result)["k"]["flags"]
        assert not any("determines" in f for f in by_name(result)["Q"]["flags"])
        line = next(text for text in result.report().splitlines() if text.startswith("  k = "))
        assert line.endswith(words) or f"{words};" in line, line


JOULE = {"openphysics": "0.3", "name": "Joule heated rectangle",
         "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0.0, "xmax": 1.0, "ymin": 0.0, "ymax": 0.2}},
         "materials": {}, "mesh": {"subdivision_count": [24, 6]}, "study": {"type": "single"},
         "physics": {"electric": {
             "type": "joule.temperature2d", "prescribed_electric_potential": {"left": "10 V", "right": "0 V"},
             "thermal_conductivity": "1 W/(m K)", "prescribed_temperature": {"left": "300 K", "right": "300 K"},
             "initial_temperature": "300 K",
             "electrical_conductivity": {"model": "linear_resistivity", "reference_conductivity": "2 S/m",
                                         "reference_temperature": "300 K",
                                         "resistivity_temperature_coefficient": "0.01 1/K",
                                         "valid": {"temperature": ["290 K", "400 K"]}},
             "iteration": {"relaxation_factor": 0.5, "temperature_tolerance": "1e-8 K", "relative_tolerance": 1e-6,
                           "iteration_limit": 100}}},
         "results": {"derived": [{"name": "T", "type": "probe", "field": "temperature",
                                  "points": [[f"{x} m", "0.1 m"] for x in (0.1, 0.3, 0.5, 0.7, 0.9)]}]}}


def test_m5b_the_output_noise_is_the_largest_of_the_curves_without_a_run():
    rows = [{"name": f"T{i}", "result": f"derived.T[{i}]", "value": 300.0 + i, "unit": "K"} for i in range(5)]
    spec = {"parameters": [{"name": "k", "lower": "0.5 W/(m K)", "upper": "10 W/(m K)", "start": "1 W/(m K)"}],
            "curves": [{"name": "slab", "model": SLAB, "parameters": {"k": "materials.wall.thermal_conductivity"},
                        "data": rows},
                       {"name": "joule", "model": JOULE, "parameters": {"k": "physics.electric.thermal_conductivity"},
                        "data": [dict(r, name=f"J{i}") for i, r in enumerate(rows)]}]}
    checked = fit_check(spec)
    jac = checked["jacobian"]
    assert jac["output_noise"] == 1e-6 and jac["step"] == pytest.approx(1e-3, rel=1e-12)
    assert jac["noise_source"] == "curves[1]: physics.electric.iteration.relative_tolerance"
    assert [c["name"] for c in checked["curves"]] == ["slab", "joule"]


def test_m8_rows_left_out_of_a_csv_equal_the_csv_without_them_and_keep_their_lines(tmp_path):
    rows = noisy(SLAB, 0, "T")
    lines = ["name,result,value,unit,sigma"] + [f"{r['name']},{r['result']},{r['value']!r},K,0.05" for r in rows]
    lines.insert(4, "")                                          # a blank line before T3
    (tmp_path / "all.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    kept = [ln for ln in lines if not ln.startswith(("T1,", "T3,"))]
    (tmp_path / "kept.csv").write_text("\n".join(kept) + "\n", encoding="utf-8")
    params = [dict(K), {"name": "q", "path": "physics.heat.inward_heat_flux.right", "lower": "0 W/m^2",
                        "upper": "1e5 W/m^2", "start": "5e4 W/m^2"}]
    left = fit({"parameters": params, "data": {"csv": str(tmp_path / "all.csv")},
                "left_out": [{"row": "T1", "reason": "the probe came loose"}, {"row": "T3", "reason": "outlier"}]},
               model=SLAB)
    without = fit({"parameters": [dict(p) for p in params], "data": {"csv": str(tmp_path / "kept.csv")}},
                  model=SLAB)
    assert left.status == "converged" and without.format == "simcase-fit-v1" and left.format == "simcase-fit-v2"
    assert bits(left)[:3] == bits(without)[:3]
    assert [(h["scaled"], h["values"]) for h in left.history] == [(h["scaled"], h["values"]) for h in without.history]
    assert [{k: v for k, v in r.items() if k != "curve"} for r in left.residuals] == without.residuals
    assert [(e["name"], e["line"]) for e in left.left_out] == [("T1", 3), ("T3", 6)]
    out = left.save(tmp_path / "fit")
    import json
    fitted = json.loads((out / "model.json").read_text(encoding="utf-8"))
    direct = temperatures(fitted)
    for e in left.left_out:
        i = int(e["name"][1:])
        assert abs(e["model"] / direct[i] - 1) <= 1e-12, (e, direct[i])
        assert abs(e["residual"] - (e["model"] - e["value_si"]) / e["sigma_si"]) <= 1e-12 * max(1, abs(e["residual"]))
    report = left.report().split("\n")
    assert ("  left out: 2 of 5 points (not in the fit): T1 (line 3): the probe came loose; T3 (line 6): outlier"
            in report)


def test_m1c_the_slab_as_one_curve_equals_the_current_form_bit_for_bit():
    rows = noisy(SLAB, 0, "T")
    for r in rows:
        r["sigma"] = 0.05
    params = [dict(K), {"name": "q", "path": "physics.heat.inward_heat_flux.right", "lower": "0 W/m^2",
                        "upper": "1e5 W/m^2", "start": "5e4 W/m^2"}]
    current = fit({"parameters": params, "data": rows}, model=SLAB)
    one = fit({"parameters": [dict(p) for p in params], "curves": [{"name": "slab", "model": SLAB, "data": rows}]})
    assert bits(current)[:3] == bits(one)[:3]
    assert current.residuals == [{k: v for k, v in r.items() if k != "curve"} for r in one.residuals]
    assert current.cost == one.cost and current.goodness_of_fit == one.goodness_of_fit


class ReversedPool:
    """A stand-in worker pool: it runs each batch here and returns the runs in reverse order."""

    def __init__(self, workers, runner=None):
        self.workers = workers

    def run(self, points, max_nodes, finish):
        done = [optimization._run_point(p, max_nodes) for p in points]
        for i in reversed(range(len(points))):
            finish({"index": i, "status": "ok", "summary": done[i]})

    def close(self):
        pass


def test_m10_workers_and_a_reversed_pool_give_the_serial_fit_bit_for_bit(monkeypatch, m5_fit):
    two = fit(m5_spec(), workers=2)
    assert bits(two) == bits(m5_fit)
    import simcase.points
    monkeypatch.setattr(simcase.points, "WorkerPool", ReversedPool)
    reversed_order = fit(m5_spec(), workers=2)
    assert bits(reversed_order) == bits(m5_fit)
