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
from galerkin import maxwell3d  # noqa: E402
from simcase import Document, cli, em_driven3d, run  # noqa: E402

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


def test_ports_near_a_partial_slab_are_right():
    """With the TE10 constant for every mode this guide was 0.28 off, and the first one near the second cutoff 0.5."""
    result, found = solved(guide(4.0, 6.0))
    assert not found and error(result, 4.0, 6.0) < 0.03
    first_order = maxwell3d.scattering_matrix_3d(result.mesh, **{**result.solver_arguments, "higher_modes": False})
    assert abs(first_order.scattering_parameter - result.scattering_parameter).max() > 0.2


def test_a_slab_over_the_whole_cross_section_may_be_near():
    assert not solved(guide(1.0, 1.0, width=A))[1]
    assert not solved(json.loads(EXAMPLE.read_text(encoding="utf-8")))[1]


def test_metal_at_a_port_is_reported_and_the_advised_length_mends_it():
    """A metal block 0.4 mm from port z0: the port does not absorb the edges' modes above 5.5 pi / a."""
    def block(before):
        data = guide(before, 8.0)
        shape = data["geometry"]["components"]["guide"]["features"][0]
        shape.update(material=None, profile={"type": "rect", "x": 2, "y": 3, "w": 11, "h": 5}, zmax=before + 4.0)
        data["geometry"]["components"]["guide"]["domain"]["zmax"] = before + 12.0
        data["materials"], data["physics"]["em1"]["frequency"] = {}, "13 GHz"
        result, found = solved(data)
        s = result.scattering_parameter
        assert abs(s.conj().T @ s - np.eye(2)).max() < 1e-9          # no power is lost, near or far
        k0 = 2.0 * np.pi * 13e9 / 299792458.0
        back = np.exp(-1j * np.sqrt(k0 ** 2 - (np.pi / (A * 1e-3)) ** 2) * 1e-3 * np.array([before, 8.0]))
        return s * np.outer(back, back), found                       # at the block's faces
    far, found = block(12.0)
    assert not found
    s, found = block(0.4)
    assert abs(s - far).max() > 0.2 and len(found) == 1 and found[0].path == "physics.em1.ports"
    ((port, length),) = re.findall(r"'(z\d)' by ([\d.e+-]+) m", found[0].message)
    s, found = block(0.4 + 1e3 * float(length))
    assert port == "z0" and 0.5 < 1e3 * float(length) < 4.0 and abs(s - far).max() < 0.05 and not found


def test_the_modes_left_out_are_reported(tmp_path, capsys, monkeypatch):
    """A slab leaves out too little for the limit, so it is lowered here."""
    monkeypatch.setattr(em_driven3d, "HIGHER_MODE_LIMIT", 1e-9)
    accepted = guide(1.0, 6.0)
    accepted["physics"]["em1"]["accept"] = {NEAR: "a first look"}
    for name, data, status in (("near", guide(1.0, 6.0), 3), ("accepted", accepted, 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        assert cli.main(["run", str(path), "-o", str(tmp_path / name), "--strict"]) == status
        assert (NEAR in capsys.readouterr().err) == (status == 3)
    (found,) = solved(guide(1.0, 6.0))[1]
    assert found.path == "physics.em1.ports" and re.search(r"'z0' by [\d.e+-]+ m", found.message)


def test_ports_of_different_size_exchange_power_not_amplitude(tmp_path):
    """An empty bend: port z0 is 22.86 mm wide, port x1 20 mm. The higher modes at the bend reach both ports, which absorb them."""
    data = guide(0.0, 14.0, width=22.86)
    data["geometry"]["components"]["guide"].update(domain={"xmin": 0, "xmax": 22.86, "ymin": 0, "ymax": 8, "zmin": 0, "zmax": 20}, features=[])
    data["physics"]["em1"].update(ports=["z0", "x1"], frequency="10 GHz")
    del data["materials"]
    result, found = solved(data)
    s = result.scattering_parameter
    lost = 1.0 - np.sum(np.abs(s) ** 2, axis=0)
    assert abs(s[0, 1] - s[1, 0]) <= 1e-10 and not found
    assert np.all(np.abs(lost) < 0.01)               # -0.14 with amplitudes for power; 0.12 with the higher modes absorbed as TE10
    rows = (result.save(tmp_path / "out") / "scattering.csv").read_text(encoding="utf-8").splitlines()[-4:]
    assert float(rows[1].split(",")[3]) == pytest.approx(float(rows[2].split(",")[3]), rel=1e-10)
