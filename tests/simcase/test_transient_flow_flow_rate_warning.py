# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The transient flow documents report an inlet that carries less than its velocity prescribes; they do not change it."""
import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
#: mm/s: up to 10, back through 0 to -5
TABLE = {"waveform": "table", "time": {"unit": "s", "values": [0, 0.1, 0.25]}, "values": {"unit": "mm/s", "values": [0, 10, -5]}}
TIMES = [0, 0.05, 0.1, 0.15, 0.2, 0.25]
SPEED = np.array([5.0, 10.0, 5.0, 0.0, -5.0]) * 1e-3                       # the table at TIMES[1:], m/s
STILL = ["0 m/s", "0 m/s"]


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def channel(names):
    """A 3 mm x 1 mm channel of water; ``names`` in the order they are written."""
    tree = example("transient_channel_startup")
    tree["geometry"]["components"]["channel"].update(length_unit="mm", domain={"xmin": 0, "xmax": 3, "ymin": 0, "ymax": 1})
    tree["materials"]["fluid"] = {"mass_density": "1000 kg/m^3", "dynamic_viscosity": "1e-3 Pa s"}
    flow = tree["physics"]["flow"]
    del flow["body_force_density"]
    given = {"left": {"x": TABLE, "y": "0 m/s"}, "top": STILL, "bottom": STILL}
    flow.update(prescribed_velocity={n: given[n] for n in names}, traction={"right": ["0 Pa", "0 Pa"]})
    tree["mesh"] = {"element_size": "0.25 mm"}
    tree["study"]["time"] = {"unit": "s", "values": TIMES}
    return tree


def duct(walls_first):
    """The example's 1 mm square duct, 1 mm long."""
    tree = example("transient_duct_startup3d")
    box = tree["geometry"]["components"]["duct"]
    box["domain"]["zmax"] = box["features"][0]["layers"][0]["thickness"] = 1
    velocity = tree["physics"]["flow"]["prescribed_velocity"]
    inlet = {"z0": {"x": "0 m/s", "y": "0 m/s", "z": TABLE}}
    walls = {name: value for name, value in velocity.items() if name != "z0"}
    tree["physics"]["flow"]["prescribed_velocity"] = {**walls, **inlet} if walls_first else {**inlet, **walls}
    tree["study"]["time"] = {"unit": "s", "values": TIMES}
    return tree


def solved(tree):
    result = run(Document.from_dict(tree), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == "W-PRESCRIBED-FLOW"]


def test_a_duct_whose_walls_take_a_part_of_the_flow():
    result, found = solved(duct(True))
    flow = result.prescribed_flow
    assert list(flow) == ["z0"]
    assert np.max(np.abs(flow["z0"]["requested"] + SPEED * 1e-6)) <= 1e-12 * 1e-8
    assert np.max(np.abs(flow["z0"]["actual"] + 19 / 24 * SPEED * 1e-6)) <= 1e-12 * 1e-8
    assert [d.path for d in found] == ["physics.flow.prescribed_velocity.z0"]
    assert "at 0.1 s is -7.91667e-09 m^3/s, not the -1e-08 m^3/s" in found[0].message and "20.8 %" in found[0].message
    told = result.summary()
    assert told["prescribed_flow"]["z0"] == {q: {"unit": "m^3/s", "values": v.tolist()} for q, v in flow["z0"].items()}
    assert told["prescribed_flow_time_axis"] == "row k belongs to time[k + 1]"


def test_a_channel_whose_walls_take_a_part_of_the_flow():
    result, found = solved(channel(("bottom", "top", "left")))
    flow = result.prescribed_flow["left"]
    assert np.max(np.abs(flow["requested"] + SPEED * 1e-3)) <= 1e-12 * 1e-5
    ends = np.asarray(result.mesh.nodes)[np.asarray(result.mesh.boundary_edges["left"], int), 1]
    beside = [abs(np.ptp(e)) for e in ends if np.min(np.abs(e)) < 1e-12 or np.min(np.abs(e - 1e-3)) < 1e-12]
    assert len(beside) == 2                                # an inlet edge of length h at a wall loses h / 6 of its flow
    assert flow["actual"][1] == pytest.approx(-1e-2 * (1e-3 - sum(beside) / 6), rel=1e-9)
    assert [d.path for d in found] == ["physics.flow.prescribed_velocity.left"] and "m^2/s" in found[0].message


@pytest.mark.parametrize("tree", [channel(("left", "bottom", "top")), duct(False)], ids=["channel", "duct"])
def test_an_inlet_written_first_carries_its_flow_without_a_warning(tree):
    result, found = solved(tree)
    flow, = result.prescribed_flow.values()
    assert not found and np.max(np.abs(flow["actual"] - flow["requested"])) <= 1e-12 * np.max(np.abs(flow["requested"]))
