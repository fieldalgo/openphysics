# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-PLATE-MESH``: what a plate document says about a mesh too coarse, or with cells too long, for its answer."""
import json
import math
import re

import numpy as np
import pytest

from simcase import Document, run
from simcase.cli import main

CODE = "W-PLATE-MESH"
SIDES = ("left", "right", "bottom", "top")


def _plate(kind, counts, sides=(1.0, 1.0), supports=None, **entry):
    return {"openphysics": "0.3", "name": "plate",
            "geometry": {"length_unit": "m", "depth": None,
                         "domain": {"xmin": 0, "xmax": sides[0], "ymin": 0, "ymax": sides[1]}},
            "mesh": {"subdivision_count": list(counts)}, "materials": {},
            "physics": {"plate": {"type": f"mechanics.{kind}", "youngs_modulus": "200 GPa", "poisson_ratio": 0.0,
                                  "thickness": "10 mm", "supports": supports or {s: "simply_supported" for s in SIDES},
                                  **entry}}}


def _run(data):
    result = run(Document.from_dict(data), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == CODE]


def _advised(message):
    return [int(n) for n in re.search(r"use mesh.subdivision_count \[(\d+), (\d+)\]", message).groups()]


STRIP = _plate("plate2d", (14, 20), (1.0, 0.1), {"bottom": "simply_supported_soft", "top": "simply_supported_soft"},
               gauge_pressure="1 kPa")


def test_long_cells_across_a_strip():
    # 20 cells along the short span and cells 14 times as long as wide: 0.1 m between the supports, nu = 0
    q, length, e, t = 1e3, 0.1, 200e9, 0.01
    exact = 5.0 * q * length ** 4 / (384.0 * e * t ** 3 / 12.0) + q * length ** 2 / (8.0 * 5.0 / 6.0 * e / 2.0 * t)
    result, (found,) = _run(STRIP)
    off = np.abs(result.solved.deflection).max() / exact - 1.0
    assert off > 0.10
    assert found.severity == "warning" and found.path == "mesh.subdivision_count"
    assert "its cells are 14 times as long as wide" in found.message and "too high" in found.message
    assert float(re.search(r"about ([\d.]+) %", found.message)[1]) == pytest.approx(100.0 * off, rel=0.4)
    data = json.loads(json.dumps(STRIP))
    data["mesh"]["subdivision_count"] = _advised(found.message)
    result, found = _run(data)
    assert not found and np.abs(result.solved.deflection).max() == pytest.approx(exact, rel=0.02)


def test_half_as_many_square_cells_along_the_span_are_enough():
    data = json.loads(json.dumps(STRIP))
    data["mesh"]["subdivision_count"] = [100, 10]
    _, found = _run(data)
    assert not found


@pytest.mark.parametrize("kind, entry", [("plate_modes2d", {"mass_density": "7800 kg/m^3", "mode_count": 3}),
                                         ("plate_buckling2d", {"membrane_force_per_width": ["-1 N/m", "0 N/m", "0 N/m"],
                                                               "mode_count": 3})])
def test_modes_and_buckling_name_the_value(kind, entry):
    _, (found,) = _run(_plate(kind, (4, 4), **entry))
    assert re.search(r"(frequency|load factor) \d (is|may be)", found.message)
    counts = _advised(found.message)
    first, found = _run(_plate(kind, counts, **entry))
    assert not found
    waves = math.pi ** 2 * np.array([2.0, 5.0, 5.0])
    if kind == "plate_modes2d":
        exact = waves * math.sqrt(200e9 * 0.01 ** 2 / 12.0 / 7800.0) / 2.0 / math.pi
        assert first.solved.frequency == pytest.approx(exact, rel=0.02)
    else:
        exact = 200e9 * 0.01 ** 3 / 12.0 * waves[0] ** 2 / math.pi ** 2
        assert first.solved.load_factor[0] == pytest.approx(exact, rel=0.02)


def test_a_laminate():
    data = _plate("plate2d", (6, 6), gauge_pressure="1 kPa")
    entry = data["physics"]["plate"]
    for key in ("youngs_modulus", "poisson_ratio", "thickness"):
        del entry[key]
    data["materials"]["ply"] = {"orthotropic": {"youngs_modulus": ["140 GPa", "9 GPa"], "poisson_ratio": 0.3,
                                                "shear_modulus": ["5 GPa", "5 GPa", "3 GPa"]}}
    entry["layers"] = [{"material": "ply", "thickness": "2 mm", "rotation": f"{a} deg"} for a in (0, 90, 90, 0)]
    _, (found,) = _run(data)
    data["mesh"]["subdivision_count"] = _advised(found.message)
    assert not _run(data)[1]


def test_strict_stops_and_accept_lets_through(tmp_path, capsys):
    source, data = tmp_path / "strip.json", json.loads(json.dumps(STRIP))
    source.write_text(json.dumps(data))
    assert main(["run", str(source), "--out", str(tmp_path / "plain")]) == 0
    assert CODE in capsys.readouterr().out
    assert main(["run", str(source), "--strict", "--out", str(tmp_path / "strict")]) == 3
    assert CODE in capsys.readouterr().err
    data["physics"]["plate"]["accept"] = {CODE: "a first look"}
    source.write_text(json.dumps(data))
    assert main(["run", str(source), "--strict", "--out", str(tmp_path / "accepted")]) == 0
    assert _run(data)[1][0].acknowledged == "a first look"


def test_a_deflection_that_is_rounding_is_not_judged():
    """Clamped in its plane and heated evenly a laminate is stressed and does not bend; a pressure is judged as without the heat."""
    ply = {"orthotropic": {"youngs_modulus": ["140 GPa", "9 GPa"], "poisson_ratio": 0.3, "shear_modulus": ["5 GPa", "5 GPa", "3 GPa"],
                           "linear_expansion_coefficient": ["1e-6 1/K", "3e-5 1/K"]}}
    data = _plate("plate2d", (6, 6), temperature_change="100 K")
    entry = data["physics"]["plate"]
    for key in ("youngs_modulus", "poisson_ratio", "thickness", "gauge_pressure"):
        entry.pop(key, None)
    data["materials"]["ply"] = ply
    entry["layers"] = [{"material": "ply", "thickness": "2 mm", "rotation": f"{a} deg"} for a in (0, 90, 90, 0)]
    entry["membrane_supports"] = {side: "fixed" for side in SIDES}
    result, found = _run(data)
    assert np.abs(result.solved.deflection).max() < 1e-15 and not found
    entry["gauge_pressure"] = "1 kPa"
    assert len(_run(data)[1]) == 1


def _middle(counts, thickness):
    return _plate("plate2d", counts, supports={s: "clamped" for s in SIDES}, thickness=thickness,
                  point_forces=[{"position": ["0.5 m", "0.5 m"], "force": "1 kN"}])


def test_a_point_force_loses_more_beside_it():
    # clamped square, Kirchhoff: w = 0.00561 P a^2/D under the force (Timoshenko and Woinowsky-Krieger, table 37)
    exact = 0.005612 * 1e3 / (200e9 * 0.002 ** 3 / 12.0)
    result, (found,) = _run(_middle((8, 8), "2 mm"))
    off = np.abs(result.solved.deflection).max() / exact - 1.0
    assert off > 0.08
    assert float(re.search(r"deflection is about ([\d.]+) %", found.message)[1]) == pytest.approx(100.0 * off, rel=0.35)
    result, found = _run(_middle(_advised(found.message), "2 mm"))
    assert not found and np.abs(result.solved.deflection).max() == pytest.approx(exact, rel=0.02)


def test_under_a_point_force_a_thick_plate_has_no_deflection():
    # shear alone: w grows by P ln 2/(2 pi S) each time the cells are halved
    deflection = []
    for n in (24, 48):
        result, (found,) = _run(_middle((n, n), "200 mm"))
        deflection.append(float(np.abs(result.solved.deflection).max()))
        assert "has no limit on a plate this thick" in found.message and "too coarse" not in found.message
    step = 1e3 * math.log(2.0) / (2.0 * math.pi * 5.0 / 6.0 * 200e9 / 2.0 * 0.2)
    assert deflection[1] - deflection[0] == pytest.approx(step, rel=0.15)
    said = float(re.search(r"adds about ([\d.]+) %", found.message)[1])
    assert said == pytest.approx(100.0 * step / deflection[1], rel=0.05)


def test_the_search_for_a_count_ends_in_time(monkeypatch):
    import simcase._plate_mesh_check as check
    data = _plate("plate2d", (4, 4), supports={s: "clamped" for s in SIDES}, gauge_pressure="1 kPa")
    monkeypatch.setattr(check, "BUDGET", 0.0)
    _, (found,) = _run(data)                     # the first solves always run; what follows is estimated from them
    assert "which was not solved here" in found.message and 8 < max(_advised(found.message)) <= 32
