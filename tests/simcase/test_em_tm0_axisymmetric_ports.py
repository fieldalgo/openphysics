# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.tm0_axisymmetric`` reports a port too near a step of the line (``W-PORT-NEAR``), against mode matching. The registered
judgement on 150 random steps is in docs/packages/simcase/em_axisymmetric.md."""
import copy
import json
from pathlib import Path
import re

from refsol import axisymmetric_tm0 as ref
from simcase import Document, cli, run

from em_axisymmetric_documents import component, document, rect

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "tm0_coax_slab.json"
NEAR = "W-PORT-NEAR"


def step(below, above, frequency=100.0):
    """A line 0.2 to 0.5 mm for ``below`` mm, then 0.2 to 1.0 mm for ``above`` mm; GHz."""
    features = [rect("face", 0.5, 0.0, 0.5, below, None)]
    physics = {"type": "em.tm0_axisymmetric", "frequency": {"unit": "GHz", "values": [10.0, frequency]},
               "ports": ["bottom", "top"]}
    return document(physics, component((0.2, 1.0, 0.0, below + above), features, background="air"), {"air": {}}, "0.05 mm")


def solved(data):
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == NEAR]


def error(result, below, above):
    exact = ref.coax_step(position=(2e-4, 5e-4, 1e-3), frequency=1e11, terms=100, length=(below * 1e-3, above * 1e-3))
    return abs(result.scattering_parameter[1] - exact.scattering_parameter).max()


def test_near_ports_are_reported_and_the_advised_lengths_mend_it():
    result, found = solved(step(0.2, 0.2))
    assert error(result, 0.2, 0.2) > 0.05 and len(found) == 1 and found[0].path.endswith(".ports")
    assert "1e+11 Hz" in found[0].message
    more = {name: 1e3 * float(length) for name, length in re.findall(r"'(\w+)' by ([\d.e+-]+) m", found[0].message)}
    far = 0.2 + more.get("bottom", 0.0), 0.2 + more["top"]
    result, found = solved(step(*far))
    assert not found and error(result, *far) < 0.03
    assert not solved(json.loads(EXAMPLE.read_text(encoding="utf-8")))[1]


def test_strict_stops_on_it_and_accept_lets_it_pass(tmp_path, capsys):
    accepted = step(0.2, 0.2)
    next(iter(accepted["physics"].values()))["accept"] = {NEAR: "a first look"}
    for name, data, status in (("near", step(0.2, 0.2), 3), ("accepted", accepted, 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        assert cli.main(["run", str(path), "-o", str(tmp_path / name), "--strict"]) == status
        assert (NEAR in capsys.readouterr().err) == (status == 3)
