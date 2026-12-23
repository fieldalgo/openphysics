# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` of the two plasticity types where the plastic strain stays small because the mesh locks."""
import json
from pathlib import Path

import pytest

from simcase import Document, run
from simcase.cli import main

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
SMALL, FINITE = "mechanics.plasticity3d", "mechanics.finite_strain_plasticity3d"


def pad(kind, squeeze, **physics):
    """A 40 x 40 x 5 mm steel pad between rough platens, 5 mm cells: +68 % force at 0.03 mm against ten-node tetrahedra."""
    box = dict(xmin=0, xmax=40, ymin=0, ymax=40, zmin=0, zmax=5)
    return {"openphysics": "0.3", "name": "pad", "mesh": {"element_size": "5 mm"},
            "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "yield_stress": "250 MPa"}},
            "geometry": {"version": 1, "components": {"part": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": None}, "domain": box,
                "features": [{"name": "p", "type": "box", "material": "steel", **box}]}}},
            "physics": {"p": {"type": kind, "element_order": 1, "supports": {"p.z0": "fixed"}, "load_factors": {"values": [.25, .5, .75, 1]},
                              "prescribed_displacement": {"p.z1": {"x": "0 mm", "y": "0 mm", "z": f"-{squeeze} mm"}}, **physics}}}


def locking(data):
    return [d for d in run(Document.from_dict(data), verbose=False).doc.diagnostics if d.code == "W-P1-LOCKING"]


@pytest.mark.parametrize("kind", [SMALL, FINITE])
def test_a_pad_below_ten_yield_strains(kind):
    for squeeze in (.02, .03):
        [found] = locking(pad(kind, squeeze))
        assert found.path == "physics.p.element_order" and "Use element_order 2" in found.message
        assert "exceed 10 yield strains" not in found.message
    summary = run(Document.from_dict(pad(kind, .03)), verbose=False).summary()["p1_locking"]
    assert summary["checked"] is True and .6 < summary["estimated_ratio"] < .9 and summary["acknowledged"] is None
    assert not locking(pad(kind, .003))
    [found] = locking(pad(kind, .02, accept={"W-P1-LOCKING": "a first look"}))
    assert found.acknowledged == "a first look"


@pytest.mark.parametrize("kind", [SMALL, FINITE])
def test_a_check_not_made_is_said_in_the_message_and_the_summary(kind, monkeypatch):
    from galerkin import plastic_locking
    monkeypatch.setattr(plastic_locking, "UNKNOWNS", 100)
    result = run(Document.from_dict(pad(kind, .02)), verbose=False)
    [found] = [d for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]
    assert "with more than 100 unknowns this was not checked" in found.message
    summary = result.summary()["p1_locking"]
    assert summary["checked"] is False and summary["largest_checked"] == 100 and summary["unknowns"] > 100


def test_the_bar_cycle_is_silent():
    assert not locking(json.loads((EXAMPLES / "plasticity_bar_cycle.json").read_text(encoding="utf-8")))


def test_strict_counts_the_warnings_that_come_after_the_solve(tmp_path, capsys):
    roof = json.loads((EXAMPLES / "shell_scordelis_lo_roof.json").read_text(encoding="utf-8"))
    roof["mesh"]["subdivision_count"] = [12, 12]
    reason = roof["physics"]["roof"].pop("accept")
    file = tmp_path / "roof.json"
    file.write_text(json.dumps(roof), encoding="utf-8")
    assert main(["run", str(file), "--strict", "--out", str(tmp_path / "out")]) == 3
    assert "W-SMALL-STRAIN" in capsys.readouterr().err
    roof["physics"]["roof"]["accept"] = reason
    file.write_text(json.dumps(roof), encoding="utf-8")
    assert main(["run", str(file), "--strict", "--out", str(tmp_path / "out2")]) == 0
