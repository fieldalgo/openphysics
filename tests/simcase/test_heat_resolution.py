# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-HEAT-RESOLUTION``: a 2D steady heat solve checked against the same problem on its mesh cut finer.

A heat flux enters the side of a thin layer that conducts badly (0.076 W/(m K) between 0.8 and 2.9 W/(m K)): with 3.2 mm
elements the peak is 13 % low, and before this check no warning said so. The check cuts each triangle in four, twice
here, solves again and extrapolates the difference of the peaks as for linear elements."""
import copy
import json
import re
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, heat_resolution, run

ROOT = Path(__file__).resolve().parents[2]
SAYS = re.compile(r"moves the temperature by (\S+) % of the span at \((\S+), (\S+)\) m, and the (highest|lowest) temperature is "
                  r"(\S+) % of the span too (high|low).*Use elements of about (\S+) m there")


def layered(size=3.2, unit="mm", flux="800 W/m^2", turned=False):
    f = 1.0 if unit == "mm" else 1e-3
    shapes = [{"name": "thin", "type": "rect", "x": 0, "y": 7 * f, "w": 44 * f, "h": 2.8 * f, "material": "thin"},
              {"name": "top", "type": "rect", "x": 0, "y": 9.8 * f, "w": 44 * f, "h": 6.2 * f, "material": "top"}]
    domain, side, cooled = {"xmin": 0, "xmax": 44 * f, "ymin": 0, "ymax": 16 * f}, "left", "top"
    if turned:                                                       # the plate a quarter turn round: x <- y, y <- 44 - x
        shapes = [{**s, "x": s["y"], "y": 0, "w": s["h"], "h": s["w"]} for s in shapes]
        domain, side, cooled = {"xmin": 0, "xmax": 16 * f, "ymin": 0, "ymax": 44 * f}, "bottom", "right"
    return {"openphysics": "0.3", "name": "layered side flux",
            "geometry": {"length_unit": unit, "depth": None, "domain": domain, "background": {"material": "a"}, "shapes": shapes},
            "materials": {"a": {"thermal_conductivity": "0.8 W/(m K)", "source": "test"},
                          "thin": {"thermal_conductivity": "0.076 W/(m K)", "source": "test"},
                          "top": {"thermal_conductivity": "2.9 W/(m K)", "source": "test"}},
            "physics": {"heat": {"type": "thermal.steady2d", "heat_source_density": "0 W/m^3", "inward_heat_flux": {side: flux},
                                 "convection": {cooled: {"heat_transfer_coefficient": "43 W/(m^2 K)",
                                                         "ambient_temperature": "300 K"}}}},
            "mesh": {"element_size": f"{size * f:.6g} {unit}", "minimum_angle": "28 deg"}, "study": {"type": "single"},
            "results": {"save_fields": True, "plots": False}}


def solved(d):
    return run(Document.from_dict(d), verbose=False)


def said(result):
    return [SAYS.search(d.message).groups() for d in result.doc.diagnostics if d.code == heat_resolution.CODE]


def rise(result):
    return float(np.max(result.temperature)) - 300.0


@pytest.fixture(scope="module")
def coarse():
    return solved(layered())


@pytest.fixture(scope="module")
def truth():
    return rise(solved(layered(0.27)))                 # 1/12 of the size; 1/6 is 0.9 % off it


def test_the_warning_names_the_place_and_the_size(coarse):
    ((moved, x, y, end, error, sign, size),) = said(coarse)
    assert [d.path for d in coarse.doc.diagnostics if d.code == heat_resolution.CODE] == ["physics.heat"]
    assert (end, sign) == ("highest", "low") and float(error) > 10
    assert float(x) == 0 and 0.007 <= float(y) <= 0.0098 and 0.0001 < float(size) < 0.0032
    (message,) = [d.message for d in coarse.doc.diagnostics if d.code == heat_resolution.CODE]
    assert ": give region 'thin' that element_size, then run again" in message


@pytest.mark.slow
def test_the_advised_size_on_the_region_alone_resolves_it(coarse, truth):
    size = float(said(coarse)[0][6])
    d = layered()
    d["geometry"]["shapes"][0]["element_size"] = f"{size * 1e3:.6g} mm"            # the thin layer alone
    there = solved(d)
    assert said(there) == [] and abs(rise(there) / truth - 1) < 0.01


@pytest.mark.slow
def test_a_flux_into_a_thin_layer_warns(coarse, truth):
    (words,) = said(coarse)
    moved, x, y, end, error, sign, size = words
    assert [d.path for d in coarse.doc.diagnostics if d.code == heat_resolution.CODE] == ["physics.heat"]
    assert (end, sign) == ("highest", "low") and rise(coarse) / truth - 1 < -0.1
    assert float(error) / 100 == pytest.approx(1 - rise(coarse) / truth, rel=0.1)      # the estimate, against the truth
    assert float(x) == 0 and 0.007 <= float(y) <= 0.0098                             # on the flux side, in the thin layer
    assert float(moved) > 5 and 0.0001 < float(size) < 0.0032
    (message,) = [d.message for d in coarse.doc.diagnostics if d.code == heat_resolution.CODE]
    assert message.endswith("then run again and see whether this check still warns")


@pytest.mark.slow
def test_the_advised_size_resolves_it(coarse, truth):
    size = float(said(coarse)[0][6])
    there = solved(layered(size * 1e3))
    assert said(there) == []
    assert abs(rise(there) / truth - 1) < 0.01


def test_a_fine_mesh_and_one_material_are_quiet():
    assert said(solved(layered(0.53))) == []
    one = layered()
    one["materials"]["thin"] = one["materials"]["top"] = copy.deepcopy(one["materials"]["a"])
    assert said(solved(one)) == []


def test_the_words_do_not_move_with_the_unit_or_a_turn(coarse):
    assert said(solved(layered(unit="m"))) == said(coarse)
    turned = said(solved(layered(turned=True)))
    assert len(turned) == 1 and float(turned[0][4]) == pytest.approx(float(said(coarse)[0][4]), rel=0.1)


def test_a_cooled_body_is_judged_at_its_lowest_temperature(coarse):
    """The heat flux reversed: the temperature falls below the ambient as much as it rose, and the error is the same."""
    (cooled,) = said(solved(layered(flux="-800 W/m^2")))
    (heated,) = said(coarse)
    assert (cooled[3], cooled[5]) == ("lowest", "high") and cooled[4] == heated[4] and cooled[6] == heated[6]


def test_the_check_changes_no_result(monkeypatch, coarse):
    monkeypatch.setattr(heat_resolution, "flag", lambda *a, **k: None)
    bare = solved(layered())
    checked, plain = coarse._raw_arrays(), bare._raw_arrays()
    assert checked.keys() == plain.keys() and all(np.array_equal(checked[k], plain[k]) for k in plain)
    keep = lambda s: json.dumps({k: v for k, v in s.items() if k not in ("diagnostics", "timing")}, sort_keys=True, default=str)
    assert keep(coarse.summary()) == keep(bare.summary())


@pytest.mark.slow
def test_a_held_side_is_held_on_the_finer_mesh():
    """A side at a given temperature is held at its middle nodes too: else the finer solve is warmer, and warns falsely."""
    d = layered()
    d["physics"]["heat"].pop("inward_heat_flux")
    d["physics"]["heat"]["heat_source_density"] = {"background": "2e4 W/m^3", "thin": "0 W/m^3", "top": "0 W/m^3"}
    d["physics"]["heat"]["prescribed_temperature"] = {"left": "300 K"}
    d["mesh"]["element_size"] = "2 mm"
    result = solved(d)
    assert said(result) == [] and abs(rise(result) / rise(solved({**d, "mesh": {**d["mesh"], "element_size": "0.33 mm"}})) - 1) < 0.01


def test_one_finding_one_warning():
    """A heated layer one element thick warns W-SOURCE-RESOLUTION, and this check says nothing more."""
    d = layered()
    d["physics"]["heat"].pop("inward_heat_flux")
    d["physics"]["heat"]["heat_source_density"] = {"background": "0 W/m^3", "thin": "2e5 W/m^3", "top": "0 W/m^3"}
    codes = {x.code for x in solved(d).doc.diagnostics}
    assert "W-SOURCE-RESOLUTION" in codes and heat_resolution.CODE not in codes


def test_not_made_where_it_does_not_hold(monkeypatch):
    table = layered()
    table["materials"]["thin"]["thermal_conductivity"] = {"model": "temperature_table",
                                                         "temperature": {"unit": "K", "values": [250, 450]},
                                                         "values": {"unit": "W/(m K)", "values": [0.076, 0.08]}}
    skipped = lambda r: [(d.path, d.message) for d in r.doc.diagnostics if d.code == heat_resolution.SKIPPED]
    result = solved(table)
    assert said(result) == [] and len(skipped(result)) == 1
    assert "its conductivity depends on the temperature" in skipped(result)[0][1]
    monkeypatch.setattr(heat_resolution, "ONCE", 40)
    big = solved(layered())
    assert said(big) == [] and [path for path, _ in skipped(big)] == ["physics.heat"] and "triangles" in skipped(big)[0][1]


def test_accept_acknowledges_it_and_strict_refuses_it_otherwise(tmp_path):
    from simcase.cli import main
    path = tmp_path / "layered.json"
    path.write_text(json.dumps(layered()))
    assert main(["run", str(path), "-o", str(tmp_path / "out"), "--strict"]) != 0
    accepted = layered()
    accepted["physics"]["heat"]["accept"] = {heat_resolution.CODE: "the peak at the side is not used"}
    path.write_text(json.dumps(accepted))
    assert main(["run", str(path), "-o", str(tmp_path / "out2"), "--strict"]) == 0
    result = solved(accepted)
    (found,) = [d for d in result.doc.diagnostics if d.code == heat_resolution.CODE]
    assert found.acknowledged == "the peak at the side is not used"


def example(name):
    return json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))


def test_a_multiphysics_document_names_its_heat_entry():
    """The heat entry of the heated-slab chain, with a core that conducts badly and a heat flux into its side."""
    doc = example("multiphysics_heated_slab")
    doc["mesh"]["element_size"] = "0.1 um"
    doc["materials"]["core"]["thermal_conductivity"] = "0.05 W/(m K)"
    doc["physics"]["heat1"] = {"type": "thermal.steady2d", "inward_heat_flux": {"left": "2e6 W/m^2"},
                               "prescribed_temperature": {"bottom": "300 K", "top": "300 K"}}
    result = run(Document.from_dict(doc), verbose=False)
    assert [d.path for d in result.doc.diagnostics if d.code == heat_resolution.CODE] == ["physics.heat1"]


def test_a_coupled_heat_source_warns_once():
    """In an electric -> heat chain the coupled check counts the heat through the surface: it warns, and this one not."""
    doc = example("multiphysics_joule_thermoelastic_strip")
    del doc["physics"]["structure"], doc["couplings"]["expansion"]
    strip = doc["geometry"]["components"]["strip"]
    strip["domain"] = {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 1.6}
    strip["features"] = [{"name": "thin", "type": "rect", "x": 0, "y": 0.7, "w": 4, "h": 0.28, "material": "thin"},
                         {"name": "cap", "type": "rect", "x": 0, "y": 0.98, "w": 4, "h": 0.62, "material": "cap"}]
    doc["materials"]["thin"] = {**doc["materials"]["strip"], "thermal_conductivity": "0.5 W/(m K)"}
    doc["materials"]["cap"] = {**doc["materials"]["strip"], "thermal_conductivity": "20 W/(m K)"}
    doc["physics"]["heat"] = {"type": "thermal.steady2d", "prescribed_temperature": {"right": "300 K"},
                              "inward_heat_flux": {"left": "2e5 W/m^2"}}
    doc["physics"]["dc"]["prescribed_electric_potential"] = {"left": "0 V", "right": "0.001 V"}
    doc["mesh"]["element_size"] = "0.2 mm"
    codes = [d.code for d in run(Document.from_dict(doc), verbose=False).doc.diagnostics]
    assert "W-SOURCE-RESOLUTION" in codes and heat_resolution.CODE not in codes


def test_the_2d_heat_page_reads_it(coarse):
    """Studio's 2D heat page shows ``summary.diagnostics`` of the run."""
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from simcase.studio import run_warnings
    found = run_warnings.of_diagnostics(coarse.summary()["diagnostics"])
    assert [w["code"] for w in found if w["code"] == heat_resolution.CODE] == [heat_resolution.CODE]
    assert set(found[0]) == set(run_warnings.KEYS)


@pytest.mark.slow
def test_one_cut_is_scaled_as_for_linear_elements(monkeypatch, truth):
    """Cut once (L = 1), the difference of the peaks is 3/4 of the error: the factor 1/(1 - 4**-L) gives it back."""
    monkeypatch.setattr(heat_resolution, "TWICE", 0)
    words = said(solved(layered(1.6)))
    true = 1 - rise(solved(layered(1.6))) / truth
    assert len(words) == 1 and float(words[0][4]) / 100 == pytest.approx(true, rel=0.15)


def test_halved_keeps_area_sides_and_regions():
    from galerkin.mesh import Mesh
    square = Mesh(np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float), np.array([[0, 1, 2], [0, 2, 3]]),
                  {"bottom": np.array([0, 1])}, boundary_edges={"bottom": np.array([[0, 1]])},
                  regions=np.array([0, 1]), region_names=["a", "b"])
    fine, parent, ends = heat_resolution.halved(square)
    assert len(fine.triangles) == 8 and len(fine.nodes) == 4 + 5
    assert np.isclose(np.sum(fine.areas()), 1.0) and list(np.asarray(fine.regions)) == [0, 1] * 4
    assert len(fine.boundary_edges["bottom"]) == 2 and np.allclose(fine.nodes[4:].min(axis=0), [0, 0])
    assert list(parent) == [0, 1] * 4
    held = heat_resolution._held({0: 300.0, 1: 310.0}, square, ends)          # the bottom side's two ends, by number
    middle = 4 + int(np.flatnonzero(np.all(np.sort(ends, axis=1) == [0, 1], axis=1))[0])
    assert held == {0: 300.0, 1: 310.0, middle: 305.0} and np.allclose(fine.nodes[middle], [0.5, 0])
    assert heat_resolution._held({"bottom": 300.0}, square, ends) == {"bottom": 300.0}      # a side by name stays
