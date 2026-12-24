# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.conjugate2d``, ``thermal.conjugate3d`` and ``species.transport2d``: an inlet that carries less than its velocity prescribes is
reported by ``W-PRESCRIBED-FLOW`` and the summary's ``prescribed_flow``."""
import json
from pathlib import Path

import pytest

import simcase
from simcase import Document

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def conjugate(element):
    """The chip example as a 2 mm water duct between two 4 mm silicon plates; the inlet's velocity 5 mm/s."""
    tree = example("conjugate_chip_channel")
    box = tree["geometry"]["components"]["channel"]
    box["domain"]["ymax"] = 10
    box["features"] = [{"name": name, "type": "rect", "x": 0, "y": y, "w": 20, "h": 4, "material": "silicon"}
                       for name, y in (("chip", 0), ("lid", 6))]
    velocity = tree["physics"]["cooling"]["flow"]["prescribed_velocity"]
    del velocity["bottom"], velocity["top"]
    tree["mesh"]["element_size"] = f"{element} mm"
    return tree, 1e-5


def species(element):
    """The reactor example as a 2 mm channel between two voids; the inlet's velocity 1 mm/s."""
    tree = example("species_channel_stokes_reactor")
    box = tree["geometry"]["components"]["channel"]
    box["domain"]["ymax"] = 6
    box["features"] = [{"name": name, "type": "rect", "x": 0, "y": y, "w": 20, "h": 2, "material": None}
                       for name, y in (("low", 0), ("high", 4))]
    box["boundary_tags"] = [{"tag": f"wall_{name}", "select": {"boundary": {"of": name}}} for name in ("low", "high")]
    flow = tree["physics"]["reactor"]["flow"]
    still = ["0 m/s", "0 m/s"]
    flow["prescribed_velocity"] = {"wall_low": still, "wall_high": still, "left": flow["prescribed_velocity"]["left"]}
    tree["mesh"]["element_size"] = f"{element} mm"
    return tree, 2e-6


def solved(tree):
    doc = Document.from_dict(tree)
    result = simcase.run(doc, verbose=False)
    summary = result.summary()
    flow = summary["prescribed_flow"] if "prescribed_flow" in summary else summary["flow"]["prescribed_flow"]
    return flow, [d for d in doc.diagnostics if d.code == "W-PRESCRIBED-FLOW"]


@pytest.mark.parametrize("build, entry", [(conjugate, "cooling"), (species, "reactor")])
def test_an_inlet_of_one_element_is_reported(build, entry):
    tree, rate = build(2.1)
    flow, found = solved(tree)
    assert [d.path for d in found] == [f"physics.{entry}.flow.prescribed_velocity.left"]
    assert "33.3 % below" in found[0].message
    assert list(flow) == ["left"]
    assert flow["left"]["requested"]["value"] == pytest.approx(-rate, rel=1e-12)
    assert flow["left"]["actual"]["value"] == pytest.approx(-2 * rate / 3, rel=1e-12)


@pytest.mark.parametrize("build", [conjugate, species])
def test_a_finer_inlet_carries_its_flow_without_a_warning(build):
    tree, rate = build(1)
    flow, found = solved(tree)
    assert not found
    assert flow["left"]["actual"]["value"] == pytest.approx(-rate, rel=1e-12)


@pytest.mark.parametrize("name", ["conjugate_chip_channel", "species_channel_stokes_reactor"])
def test_the_examples_raise_no_warning(name):
    flow, found = solved(example(name))
    assert not found and flow["left"]["actual"]["value"] == pytest.approx(flow["left"]["requested"]["value"], rel=1e-9)


def test_a_3d_duct_reports_the_flow_its_walls_take():
    """One element across the duct, the walls written first: the inlet's points are on them, and what they take is
    missing."""
    tree = example("conjugate_block_duct3d")
    tree["mesh"]["element_size"] = "4 mm"
    result = simcase.run(Document.from_dict(tree), verbose=False)
    flow = result.summary()["prescribed_flow"]
    assert list(flow) == ["inlet"] and flow["inlet"]["requested"]["value"] == pytest.approx(-4e-8, rel=1e-12)
    assert flow["inlet"]["actual"]["value"] == pytest.approx(-2.2945259353741474e-8, rel=1e-6)
    found = [d for d in result.doc.diagnostics if d.code == "W-PRESCRIBED-FLOW"]
    assert [d.path for d in found] == ["physics.cooling.flow.prescribed_velocity.inlet"]
    assert "'inlet' is -2.29453e-08 m^3/s, 42.6 % below" in found[0].message
