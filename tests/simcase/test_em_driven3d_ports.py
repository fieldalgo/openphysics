# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.driven3d`` reports a port too near a discontinuity (``W-PORT-NEAR``), against mode matching. The registered judgement
on 200 random guides is in docs/packages/simcase/em_driven3d.md."""
import json
from pathlib import Path
import re

import numpy as np
import pytest

pytest.importorskip("meshloom")
from partly_filled_guide import partly_filled_guide  # noqa: E402
from simcase import Document, cli, run  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "em_driven3d_dielectric_slab.json"
NEAR = "W-PORT-NEAR"
A, EPS, LENGTH, FREQUENCY = 20.0, 6.0, 6.0, 11e9                                           # mm, Hz


def guide(before, after, width=A / 2):
    """A 20 mm by 8 mm guide with a slab 6 mm long over ``width`` of it, ``before`` and ``after`` mm from the ports."""
    return {"openphysics": "0.3", "name": "slab guide", "geometry": {"version": 1, "components": {"guide": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": "physmat:vacuum"},
                "domain": {"xmin": 0, "xmax": A, "ymin": 0, "ymax": 8, "zmin": 0, "zmax": before + LENGTH + after},
                "features": [{"id": "slab", "name": "slab", "type": "extrude", "material": "glass",
                              "profile": {"type": "rect", "x": 0, "y": 0, "w": width, "h": 8},
                              "zmin": before, "zmax": before + LENGTH}]}}},
            "materials": {"glass": {"relative_permittivity": EPS}},
            "physics": {"em1": {"type": "em.driven3d", "frequency": "11 GHz", "ports": ["z0", "z1"], "element_order": 2}},
            "mesh": {"element_size": "3 mm"}, "results": {"save_fields": False, "plots": False}}


def solved(data):
    result = run(Document.from_dict(data), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == NEAR]


def error(result, before, after):
    k0 = 2 * np.pi * FREQUENCY / 299792458.0
    true = partly_filled_guide(A * 1e-3, k0, EPS, 0.0, A * 5e-4, before * 1e-3, LENGTH * 1e-3, after * 1e-3)
    return abs(result.scattering_parameter[:, 0] - true[:, 0]).max()


def test_near_ports_are_reported_and_the_advised_lengths_mend_it():
    result, found = solved(guide(4.0, 6.0))
    assert error(result, 4.0, 6.0) > 0.2 and len(found) == 1 and found[0].path == "physics.em1.ports"
    more = {name: 1e3 * float(length) for name, length in re.findall(r"'(z\d)' by ([\d.e+-]+) m", found[0].message)}
    assert set(more) == {"z0", "z1"}
    far = 4.0 + more["z0"], 6.0 + more["z1"]
    result, found = solved(guide(*far))
    assert not found and error(result, *far) < 0.03


def test_a_slab_over_the_whole_cross_section_may_be_near():
    assert not solved(guide(1.0, 1.0, width=A))[1]
    assert not solved(json.loads(EXAMPLE.read_text(encoding="utf-8")))[1]


def test_strict_stops_on_it_and_accept_lets_it_pass(tmp_path, capsys):
    accepted = guide(4.0, 6.0)
    accepted["physics"]["em1"]["accept"] = {NEAR: "a first look"}
    for name, data, status in (("near", guide(4.0, 6.0), 3), ("accepted", accepted, 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        assert cli.main(["run", str(path), "-o", str(tmp_path / name), "--strict"]) == status
        assert (NEAR in capsys.readouterr().err) == (status == 3)


def test_ports_of_different_size_exchange_power_not_amplitude(tmp_path):
    """An empty bend: port z0 is 22.86 mm wide, port x1 20 mm. The higher modes at the bend reach both ports (W-PORT-NEAR)."""
    data = guide(0.0, 14.0, width=22.86)
    data["geometry"]["components"]["guide"].update(domain={"xmin": 0, "xmax": 22.86, "ymin": 0, "ymax": 8, "zmin": 0, "zmax": 20}, features=[])
    data["physics"]["em1"].update(ports=["z0", "x1"], frequency="10 GHz")
    del data["materials"]
    result, found = solved(data)
    s = result.scattering_parameter
    lost = 1.0 - np.sum(np.abs(s) ** 2, axis=0)
    assert abs(s[0, 1] - s[1, 0]) <= 1e-10 and len(found) == 1
    assert np.all(lost > 0.0) and np.all(lost < 0.2)                                        # absorbed at the ports; was -0.14
    rows = (result.save(tmp_path / "out") / "scattering.csv").read_text(encoding="utf-8").splitlines()[-4:]
    assert float(rows[1].split(",")[3]) == pytest.approx(float(rows[2].split(",")[3]), rel=1e-10)
