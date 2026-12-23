# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase._two_meshes``: what two meshes can and cannot say, on documents whose data fix some of the results."""
import copy
import json
import math
from pathlib import Path

import pytest

from simcase import Document, run
from simcase._two_meshes import compare_meshes

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def two(name, *sizes):
    data = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    out = []
    for size in sizes:
        case = copy.deepcopy(data)
        case["mesh"] = {**case["mesh"], **size}
        out.append(run(Document.from_dict(case), verbose=False).summary())
    return out


def pick(pair, *keys):
    for key in keys:
        pair = [s[key] for s in pair]
    return tuple(p["value"] for p in pair)


def test_a_flow_rate_that_the_inflow_fixes_is_not_judged_and_a_free_quantity_beside_it_is():
    pair = two("flow_channel_post", {"element_size": "0.7 mm"}, {})
    rate = pick(pair, "volumetric_flow_rate_per_depth", "right")
    alone = compare_meshes({"the outflow": rate}, .05)
    assert not alone["applicable"] and alone["resolved"] is None and alone["not_judged"] == ["the outflow"]
    assert alone["reason"].startswith("not judged: the outflow is the same on both meshes. Either the given data fix it, or these cells hold")
    drop = pick(pair, "wall_shear_stress_range", "top", "maximum")
    both = compare_meshes({"the outflow": rate, "the largest wall shear stress": drop}, .05)
    assert both["applicable"] and both["quantity"] == "the largest wall shear stress" and both["not_judged"] == ["the outflow"]
    assert both["relative_change"] > .05 and both["resolved"] is False


def test_a_solution_that_the_cells_hold_exactly_is_not_judged_either():
    pair = two("elastic_plate", {}, {"subdivision_count": [7, 3]})
    found = compare_meshes({"the largest displacement": pick(pair, "balance", "maximum_displacement"),
                            "the strain energy": pick(pair, "balance", "strain_energy_per_depth")}, .05)
    assert not found["applicable"] and "are the same" in found["reason"] and "fix them" in found["reason"]


def test_the_verdict():
    found = compare_meshes({"a": (1.0, 1.02), "b": (2.0, 2.0), "c": (0.0, 0.0), "d": (.5, .4, 10.0)}, .05)
    assert found["changes"] == {"a": pytest.approx(.02/1.02), "b": 0, "c": 0, "d": pytest.approx(.01)}
    assert (found["quantity"], found["resolved"], found["not_judged"]) == ("a", True, ["b", "c"])
    assert compare_meshes({"a": (1.0, 0.0)}, .05)["relative_change"] == math.inf
    nearly = compare_meshes({"a force that equilibrium nearly fixes": (1.0, 1 + 6e-7)}, .05)
    assert nearly["resolved"] is True                                 # what the check does not catch
    with pytest.raises(ValueError, match="at least one"):
        compare_meshes({}, .05)
    with pytest.raises(ValueError, match="b: compare_meshes takes finite numbers"):
        compare_meshes({"b": (math.nan, 1.0)}, .05)
