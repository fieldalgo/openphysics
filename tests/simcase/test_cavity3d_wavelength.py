# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.cavity3d`` reports a mesh too coarse for its modes (``W-WAVELENGTH-MESH``), against the closed form of the lowest
mode of a box with conducting walls. The registered judgement on 381 random boxes is in docs/packages/simcase/cavity3d.md."""
import copy
import json
from pathlib import Path
import re

import numpy as np
import pytest

from simcase import Document, cli, run

ROOT = Path(__file__).resolve().parents[2]
WAVELENGTH = "W-WAVELENGTH-MESH"
SIDES = (1.0, 0.8, 0.6)
CONDUCTIVITY = 58e6


def box(counts, walls=True, permittivity=None):
    background = "physmat:vacuum" if permittivity is None else "filling"
    index = 1.0 if permittivity is None else np.sqrt(permittivity)
    data = {"openphysics": "0.3", "name": "box", "geometry": {
                "length_unit": "m", "domain": {"xmin": 0, "xmax": SIDES[0], "ymin": 0, "ymax": SIDES[1],
                                               "zmin": 0, "zmax": SIDES[2]},
                "background": {"material": background}, "shapes": []},
            "materials": {} if permittivity is None else {"filling": {"relative_permittivity": permittivity}},
            "physics": {"em1": {"type": "em.cavity3d", "search": "near_target", "mode_count": 1,
                                "boundary": {"electrical_conductivity": "58 MS/m"} if walls else "pec",
                                "target_frequency": f"{float(frequency() / index)!r} Hz"}},
            "mesh": {"subdivision_count": counts}}
    return data


def frequency():
    return 299792458.0 / 2 * np.hypot(1 / SIDES[0], 1 / SIDES[1])


def quality():
    """Of E_z = sin(pi x/a) sin(pi y/b): omega mu |H|^2 over the volume, by R_s |H_t|^2 over the walls."""
    a, b, c = SIDES
    mu, omega, kx, ky = 4e-7 * np.pi, 2 * np.pi * frequency(), np.pi / a, np.pi / b
    volume = a * b * c / 4 * (kx ** 2 + ky ** 2)
    walls = c * b * kx ** 2 + c * a * ky ** 2 + a * b / 2 * (kx ** 2 + ky ** 2)
    return omega * mu * volume / (np.sqrt(omega * mu / 2 / CONDUCTIVITY) * walls)


def solved(data):
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == WAVELENGTH]


def test_a_coarse_box_is_reported_and_the_advised_counts_mend_it():
    coarse, found = solved(box([2, 2, 2]))
    assert abs(coarse.quality_factor[0] / quality() - 1) > 0.05 and len(found) == 1
    assert found[0].path == "mesh.subdivision_count" and "quality factor" in found[0].message
    counts = json.loads(re.search(r"subdivision_count (\[.*?\])", found[0].message)[1])
    fine, again = solved(box(counts))
    assert not again and abs(fine.quality_factor[0] / quality() - 1) < 0.05
    assert abs(np.real(fine.resonant_frequency[0]) / frequency() - 1) < 0.01
    assert WAVELENGTH in "\n".join(coarse.log)


def test_without_wall_loss_fewer_cells_are_enough():
    """Four cells per wavelength are enough for the frequency, not for Q."""
    counts = [3, 3, 2]
    _coarse, found = solved(box([2, 2, 1], walls=False))
    assert len(found) == 1 and "quality factor" not in found[0].message
    quiet, none = solved(box(counts, walls=False))
    assert not none and abs(quiet.resonant_frequency[0] / frequency() - 1) < 0.05 and solved(box(counts))[1]


def test_the_wavelength_is_that_in_the_material():
    """The same mesh and mode, filled with permittivity 9: the shape is the same, and so is the count. A denser slab in the
    same box makes the count its own."""
    assert not solved(box([6, 6, 5]))[1] and not solved(box([6, 6, 5], permittivity=9.0))[1]
    slab = json.loads((ROOT / "examples" / "simcase" / "cavity_lossy_slab.json").read_text(encoding="utf-8"))
    assert not solved(slab)[1]
    slab["materials"]["lossy_dielectric"]["relative_permittivity"] = {"re": 20.0, "im": 0.2}
    assert len(solved(slab)[1]) == 1


def test_strict_stops_on_it_and_accept_lets_it_pass(tmp_path, capsys):
    accepted = box([2, 2, 2])
    accepted["physics"]["em1"]["accept"] = {WAVELENGTH: "a first look"}
    for name, data, status in (("coarse", box([2, 2, 2]), 3), ("accepted", accepted, 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        assert cli.main(["run", str(path), "-o", str(tmp_path / name), "--strict"]) == status
        assert (WAVELENGTH in capsys.readouterr().err) == (status == 3)


@pytest.mark.parametrize("name", ["cavity_box", "cavity_lossy_slab"])
def test_shipped_examples_are_quiet(name):
    assert not solved(json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8")))[1]


def test_a_component_meshed_by_element_size_is_told_a_size():
    data = box([1, 1, 1])
    flat = data["geometry"]
    data["geometry"] = {"version": 1, "components": {"box": {
        "dimension": "3d", "length_unit": "m", "domain": flat["domain"], "background": {"material": "physmat:vacuum"},
        "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
            {"name": "air", "thickness": SIDES[2], "material": "physmat:vacuum"}]}]}}}
    data["mesh"] = {"element_size": "0.5 m"}
    _coarse, found = solved(data)
    assert len(found) == 1 and found[0].path == "mesh.element_size"
    size = float(re.search(r"element_size of ([\d.e+-]+) m or less", found[0].message)[1])
    data["mesh"] = {"element_size": f"{size!r} m"}
    fine, again = solved(data)
    assert not again and abs(fine.quality_factor[0] / quality() - 1) < 0.05


def test_the_advised_counts_keep_an_object_on_grid_planes():
    """A dielectric in the lower half: 3 or 5 cells over it would be refused. One document run twice says it once."""
    data = box([2, 4, 2])
    data["materials"]["block"] = {"relative_permittivity": 4.0}
    data["geometry"]["shapes"] = [{"name": "block", "type": "box", "material": "block", "xmin": 0, "xmax": SIDES[0],
                                   "ymin": SIDES[1] / 4, "ymax": SIDES[1] / 2, "zmin": 0, "zmax": SIDES[2] / 2}]
    doc = Document.from_dict(copy.deepcopy(data))
    run(doc, verbose=False)
    run(doc, verbose=False)
    (found,) = [d for d in doc.diagnostics if d.code == WAVELENGTH]
    counts = json.loads(re.search(r"subdivision_count (\[.*?\])", found.message)[1])
    assert counts[1] % 4 == 0 and counts[2] % 2 == 0 and min(counts) > 2
    data["mesh"]["subdivision_count"] = counts
    assert not solved(data)[1]
