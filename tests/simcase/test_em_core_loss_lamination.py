# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Sheets thicker than the skin depth in the ``core_loss`` block, and what the block says about itself.

Registered before the code (2026-12-23), never loosened:
- L1: the factor the warning names against sheets solved on a mesh, d/delta = 1, 3.11 and 9.8, <= 1e-2.
- L2: at one frequency ``W-LAMINATION-THICK`` is silent at d/delta = 0.99 and raised at 1.01, before the solve.
- L3: in time, a settled sine is silent at 0.95 and raised at 1.05; its factor at 3.11 is the one of L2, <= 1e-2.
- L4: the factor of a triangular flux density against its series, 200 steps per period, <= 1e-2.
- L5: a sheet thicker than its region is wide is told in both kinds (registered as a refusal; a warning since the review of
  2026-12-23, because sheets stacked along the depth can be).
- L6: no array changes; a Steinmetz law and the shipped documents raise nothing.
- H1-H3: a conducting core, kW/m^3 and W/kg, the largest flux density and the constant properties.
The coefficients are invented numbers, not those of a product.
"""

from __future__ import annotations

import json
import math
import re

import numpy as np
import pytest
from scipy.constants import mu_0

from simcase import Document
from simcase.cli import main
from simcase.em_core_loss import skin_factor, waveform_excess

from test_em_core_loss_document import BERTOTTI, EXAMPLES, F, STEINMETZ, in_time, with_core
from test_em_eddy2d import refusal, sha, solve

CODE = "W-LAMINATION-THICK"
MU, SIGMA = 2000.0, 2e6
WHERE = f"{F}.core_loss.regions.core.thickness"


def sheet(ratio, frequency=1000.0, law=BERTOTTI, entry=None) -> dict:
    """The two bars under a core whose sheets are ``ratio`` skin depths thick at ``frequency``."""
    depth = 1 / math.sqrt(math.pi * frequency * mu_0 * MU * SIGMA)             # ``entry`` may replace the frequency
    law = {**law, "thickness": f"{ratio * depth!r} m"} if law is BERTOTTI else law
    doc = with_core({"core": law}, **{"frequency": f"{frequency} Hz", **(entry or {})})
    doc["materials"]["steel"]["relative_permeability"] = MU
    return doc


def thick(found) -> list:
    return [d for d in found if d["code"] == CODE]


def of_run(doc) -> list:
    return thick(solve(doc).summary()["diagnostics"])


def excess(message) -> float:
    return 1 + float(re.search(r"comes out ([0-9.e+-]+) % too large", message).group(1)) / 100


@pytest.mark.parametrize("ratio", [1.0, 3.11, 9.8])
def test_l1_the_factor_against_a_solved_sheet(ratio):
    from galerkin import Mesh, rectangle_mesh
    from galerkin.core_loss import BertottiLoss, sinusoidal_core_loss
    from galerkin.eddy_current import solve_eddy_current
    d, elements = 0.35e-3, 400                                                  # the sheet between two gaps of d/2
    frequency = ratio ** 2 / (math.pi * mu_0 * MU * SIGMA * d ** 2)
    height = 4 * d / elements
    base = rectangle_mesh(2 * d, height, 2 * elements, 4)
    regions = (np.abs(base.nodes[base.triangles].mean(axis=1)[:, 0] - d) > d / 2).astype(int)
    mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges, regions, ["sheet", "air"])
    solved = solve_eddy_current(mesh, frequency=frequency, electrical_conductivity={"sheet": SIGMA, "air": 0.0},
                                relative_permeability={"sheet": MU, "air": 1.0}, conductors={"sheet": "sheet"},
                                current={"sheet": 0.0}, prescribed_magnetic_vector_potential={"left": 0.0, "right": 0.0},
                                applied_magnetic_flux_density=(0.0, 0.5))
    mean = solved.magnetic_flux_density[regions == 0].mean(axis=0)              # triangles of equal area
    law = BertottiLoss(reference_hysteresis_loss_density=0.0, reference_excess_loss_density=0.0, reference_frequency=50.0,
                       reference_magnetic_flux_density=1.0, flux_density_exponent=2.0, electrical_conductivity=SIGMA,
                       thickness=d)
    classical = sinusoidal_core_loss(magnetic_flux_density=mean[None], frequency=frequency, loss=law)
    joule = solved.joule_power_per_depth / (d * height)
    error = classical.classical_loss_density[0] / joule * float(skin_factor(ratio)) - 1
    print(f"L1 d/delta {ratio}: factor {1 / float(skin_factor(ratio)):.6g}, difference {error:.3g}")
    assert abs(error) <= 1e-2


def test_l1_the_factor_is_smooth_where_its_form_changes():
    for x in (0.1, 50.0):
        assert abs(float(skin_factor(x * (1 - 1e-9))) / float(skin_factor(x * (1 + 1e-9))) - 1) <= 1e-8
    assert float(skin_factor(0.0)) == 1.0 and abs(float(skin_factor(1e4)) * 1e4 / 3 - 1) <= 1e-12


def test_l2_the_warning_comes_before_the_solve_and_only_above_one_skin_depth():
    def found(ratio, **physics):
        doc = Document.from_dict(sheet(ratio, **physics))
        doc.validate()
        doc.validate()
        return thick([d.as_dict() for d in doc.diagnostics])
    assert found(0.99) == []
    (one,) = found(1.01)
    assert one["path"] == WHERE and "1.01 times the skin depth at 1000 Hz" in one["message"]
    assert found(1.01, entry=dict(frequency={"unit": "Hz", "values": [100, 900]})) == []
    (one,) = found(1.01, entry=dict(frequency={"unit": "Hz", "values": [100, 4000, 900]}))
    assert "2.02 times the skin depth at 4000 Hz" in one["message"]
    assert found(1.01, entry=dict(frequency="0 Hz")) == []


def test_l2_strict_and_accept(tmp_path):
    doc = sheet(3.11)
    doc["mesh"]["element_size"] = "0.5 mm"                                       # the bars are resolved
    path = tmp_path / "case.json"
    path.write_text(json.dumps(doc), encoding="utf-8")
    assert main(["validate", str(path), "--strict"]) == 3
    law = doc["physics"]["field"]["core_loss"]["regions"]["core"]
    law["thickness"] = {"value": law["thickness"], "accept": {CODE: "an upper bound is enough"}}
    path.write_text(json.dumps(doc), encoding="utf-8")
    assert main(["run", str(path), "--strict", "-q", "-o", str(tmp_path / "out")]) == 0


def test_l3_a_settled_sine_in_time():
    assert of_run(in_time(sheet(0.95), 1000)) == []
    assert [d["path"] for d in of_run(in_time(sheet(1.05), 1000))] == [WHERE]
    r = solve(in_time(sheet(3.11), 1000))
    (late,), (early,) = thick(r.summary()["diagnostics"]), of_run(sheet(3.11))
    print(f"L3: {excess(late['message'])} in time, {excess(early['message'])} at one frequency")
    assert abs(excess(late["message"]) / excess(early["message"]) - 1) <= 1e-2


def test_l3_strict_refuses_the_late_warning(tmp_path):
    path = tmp_path / "case.json"
    path.write_text(json.dumps(in_time(sheet(3.11), 1000, steps=20)), encoding="utf-8")
    assert main(["run", str(path), "--strict", "-q", "-o", str(tmp_path / "out")]) == 3


@pytest.mark.parametrize("ratio", [1.0, 3.0])
def test_l4_a_triangle_against_its_series(ratio):
    n = np.arange(1, 200001, 2.0)
    exact = (1 / n ** 2).sum() / (skin_factor(ratio * np.sqrt(n)) / n ** 2).sum()
    b = np.zeros((201, 2, 2))
    b[:, 0, 1] = np.interp(np.arange(201), [0, 50, 150, 200], [0, 1, -1, 0])
    b[:, 1, 0] = 0.3 * b[:, 0, 1]
    got = waveform_excess(b, 1e-3, np.array([1.0, 2.0]), 1000.0 / ratio ** 2)
    print(f"L4 d/delta {ratio}: {got:.6g} against {exact:.6g}")
    assert abs(got / exact - 1) <= 1e-2
    assert waveform_excess(0 * b, 1e-3, np.array([1.0, 2.0]), 1000.0) == 1.0


@pytest.mark.parametrize("transient", [False, True])
def test_l5_a_sheet_thicker_than_its_region(transient, tmp_path):
    doc = with_core({"core": {**BERTOTTI, "thickness": "0.35 m"}})
    doc = in_time(doc, 1000, steps=20) if transient else doc
    messages = [d["message"] for d in of_run(doc)]
    assert len(messages) == 2 and sum("only 0.002 m wide" in m and "check its unit" in m for m in messages) == 1
    # sheets stacked along the depth of a narrow leg are a model like any other: 2.1 mm of a poor conductor in 2 mm
    law = {**BERTOTTI, "thickness": "2.1 mm", "electrical_conductivity": "1e4 S/m"}
    doc["physics"]["field"]["core_loss"]["regions"]["core"] = law
    (found,) = of_run(doc)
    assert "only 0.002 m wide" in found["message"]
    law["thickness"] = {"value": "2.1 mm", "accept": {CODE: "stacked along the depth"}}
    (found,) = of_run(doc)
    assert found["acknowledged"] == "stacked along the depth"


def test_l3_a_waveform_is_not_told_the_limit_of_one_sine():
    """100 Hz with a 40th harmonic of 5 %: 'fits below 414 Hz' would sound as if 100 Hz were fine (review LD-1)."""
    doc = in_time(sheet(math.sqrt(100 / 413.6), frequency=100.0), 100, steps=400)
    at = np.linspace(0, 0.03, 1201)
    wave = 300 * (np.sin(200 * math.pi * at) + 0.05 * np.sin(8000 * math.pi * at))
    for name, sign in (("a", 1), ("b", -1)):
        doc["physics"]["field"]["conductors"][name]["current"] = {
            "waveform": "table", "time": {"unit": "s", "values": at.tolist()},
            "values": {"unit": "A", "values": (sign * wave).tolist()}}
    doc["materials"]["copper"]["electrical_conductivity"] = "1e5 S/m"
    doc["physics"]["field"]["core_loss"]["period"] = "0.01 s"
    (found,) = of_run(doc)
    n = np.array([1.0, 40.0])
    exact = (n ** 2 * [1, 0.0025]).sum() / (n ** 2 * [1, 0.0025] * skin_factor(np.sqrt(n / 4.136))).sum()
    print(f"LD-1: {excess(found['message']):.4g} against {exact:.4g}")
    assert abs(excess(found["message"]) / exact - 1) <= 1e-2
    assert "harmonics that carry loss all lie below about 413.6 Hz" in found["message"]
    assert "The law fits below" not in found["message"]


def test_a_relative_permeability_of_one_is_said():
    doc = sheet(5.0)
    assert not [line for line in solve(doc).log if "nonmagnetic" in line]
    del doc["materials"]["steel"]["relative_permeability"]
    r = solve(doc)
    assert [line for line in r.log if line.startswith("core: relative_permeability is 1")]
    assert "nonmagnetic metal" in r.summary()["core_loss"]["skin_depth_of_the_sheets"]


def test_l6_the_loss_is_the_law_unchanged_and_steinmetz_is_silent():
    from galerkin.core_loss import BertottiLoss, sinusoidal_core_loss
    doc = sheet(3.11)
    r = solve(doc)
    law = BertottiLoss(reference_hysteresis_loss_density=6000.0, reference_excess_loss_density=800.0, reference_frequency=50.0,
                       reference_magnetic_flux_density=1.0, flux_density_exponent=1.8, electrical_conductivity=SIGMA,
                       thickness=float(r.doc.si["physics"]["field"]["core_loss"]["regions"]["core"]["thickness"]))
    direct = sinusoidal_core_loss(magnetic_flux_density=r.solved[0].magnetic_flux_density, frequency=1000.0,
                                  loss={"core": law}, mesh=r.mesh)
    assert thick(r.summary()["diagnostics"])
    assert sha(r.arrays()["classical_loss_density"][0]) == sha(direct.classical_loss_density)
    assert sha(r.arrays()["core_loss_density"][0]) == sha(direct.core_loss_density)
    assert of_run(sheet(30, law=STEINMETZ)) == []


def test_l6_the_shipped_documents_raise_nothing():
    names = [p for p in EXAMPLES.glob("*.json") if '"core_loss"' in p.read_text(encoding="utf-8")]
    assert names
    for path in names:
        assert of_run(json.loads(path.read_text(encoding="utf-8"))) == [], path.name


@pytest.mark.parametrize("transient", [False, True])
@pytest.mark.parametrize("named", [False, True])
def test_h1_a_conducting_core_is_told_one_thing(transient, named):
    doc = with_core({"core": STEINMETZ})
    doc["materials"]["steel"]["electrical_conductivity"] = "2e6 S/m"
    if named:
        doc["physics"]["field"]["conductors"]["c"] = {"region": "core", "current": "0 A"}
    got = refusal(in_time(doc, 1000, steps=20) if transient else doc)
    assert got[:2] == ("E-CONTRACT", f"{F}.core_loss.regions.core") and "electrical_conductivity 0" in got[2]


def test_h2_kilowatts_per_cubic_metre_and_watts_per_kilogram():
    other = {**BERTOTTI, "reference_hysteresis_loss_density": "6 kW/m^3", "reference_excess_loss_density": "0.8 kW/m^3"}
    one, two = solve(with_core({"core": BERTOTTI})).arrays(), solve(with_core({"core": other})).arrays()
    assert {k: sha(v) for k, v in one.items()} == {k: sha(v) for k, v in two.items()}
    got = refusal(with_core({"core": {**STEINMETZ, "reference_core_loss_density": "1.3 W/kg"}}))
    assert got[1] == f"{F}.core_loss.regions.core.reference_core_loss_density"
    assert "multiply the number by the mass density" in got[2] and "acceleration" not in got[2]


def test_h3_the_largest_flux_density_is_in_the_log_and_the_summary():
    for doc in (with_core({"core": STEINMETZ}), in_time(with_core({"core": STEINMETZ}), 1000, steps=20)):
        r = solve(doc)
        core = r.summary()["core_loss"]
        peak = core["maximum_magnetic_flux_density"]
        b = np.abs(np.asarray(r.arrays()["magnetic_flux_density"]))[..., np.asarray(r.mesh.regions)
                                                                    == list(r.mesh.region_names).index("core"), :]
        assert peak["unit"] == "T" and b.max() <= peak["value"] <= math.sqrt(2) * b.max()
        assert "does not saturate" in core["material"]
        assert [line for line in r.log if f"{peak['value']:.4g} T" in line and "does not saturate" in line]


def test_h3_induction_heating_says_that_nothing_melts():
    r = solve(json.loads((EXAMPLES / "induction_rod_axisymmetric.json").read_text(encoding="utf-8")))
    assert "nothing melts" in r.summary()["coupling"] and [line for line in r.log if " K (constant properties, nothing" in line]
