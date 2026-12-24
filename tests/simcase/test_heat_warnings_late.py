# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The warnings the heat documents raise after their solve: ``simcase run`` prints them, ``--strict`` stops on them, and
``physics.<name>.accept`` acknowledges them. The advice they give removes them."""
import copy
import json
import re

import numpy as np
import pytest

from simcase import Document, DocumentError, run
from simcase.cli import main


def plate(kind, **entry):
    """10 mm by 2 mm; k 1 W/(m K), rho c 1e6 J/(m^3 K)."""
    return {"openphysics": "0.3", "name": "plate", "materials": {}, "mesh": {"subdivision_count": [10, 2]},
            "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}},
            "physics": {"heat": {"type": kind, "thermal_conductivity": "1 W/(m K)", **entry}},
            "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def warming(step, steps=4):
    out = plate("thermal.transient2d", volumetric_heat_capacity="1e6 J/(m^3 K)", initial_temperature="300 K",
                prescribed_temperature={"left": {"unit": "K", "values": [300.0] + [400.0] * steps}})
    out["study"] = {"type": "transient", "time": {"unit": "s", "values": [step * i for i in range(steps + 1)]}}
    return out


def heated():
    out = plate("thermal.steady2d", heat_source_density="1e6 W/m^3", prescribed_temperature={"left": "300 K", "right": "300 K"})
    out["mesh"]["subdivision_count"] = [2, 1]
    return out


CASES = {"W-TIME-STEP": warming(50.0), "W-TRANSIENT-OVERSHOOT": warming(1e-3), "W-SOURCE-RESOLUTION": heated()}


@pytest.mark.parametrize("code", CASES)
def test_the_command_line_prints_it_and_strict_stops_unless_accepted(code, tmp_path, capsys):
    model = tmp_path / "m.json"
    model.write_text(json.dumps(CASES[code]))
    assert main(["run", str(model), "-o", str(tmp_path / "a")]) == 0
    assert capsys.readouterr().out.count(f"warning {code} at") == 1
    assert main(["run", str(model), "-o", str(tmp_path / "b"), "--strict"]) == 3
    assert code in capsys.readouterr().err
    accepted = copy.deepcopy(CASES[code])
    raised = [d["code"] for d in run(Document.from_dict(accepted), verbose=False).summary()["diagnostics"]
              if d["severity"] == "warning"]
    accepted["physics"]["heat"]["accept"] = {c: "seen" for c in raised}
    model.write_text(json.dumps(accepted))
    assert main(["run", str(model), "-o", str(tmp_path / "c"), "--strict"]) == 0


def test_accept_changes_no_number():
    data = warming(50.0)
    plain = run(Document.from_dict(data), verbose=False).temperature
    data["physics"]["heat"]["accept"] = {"W-TIME-STEP": "seen"}
    assert np.array_equal(plain, run(Document.from_dict(data), verbose=False).temperature)
    data["physics"]["heat"]["accept"] = {"W-TIME-STEP": ""}
    with pytest.raises(DocumentError):
        Document.from_dict(data)


def test_the_advised_edge_and_step_suit_every_material():
    from simcase.heat_range import _advice
    nodes = [[0, 0], [1, 0], [0, 1], [2, 0], [2, 2]]
    cells = [[0, 1, 2], [1, 3, 4]]                        # longest edges 2^0.5 and 5^0.5
    enough, edge = _advice(nodes, cells, [0.01, 1.0], 3.0)
    assert enough == pytest.approx(2 / 0.06) and edge == pytest.approx((6 * 0.01 * 3.0) ** 0.5)


@pytest.mark.parametrize("wide", [1, 0.4])
def test_the_advised_number_of_layers_removes_the_warning(wide):
    """1 mm, 0.55 mm heated (0.02 W/(m K), 1e7 W/m^3), 1 mm at 0.5 mm elements: the layer holds two elements already."""
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")

    def told(parts):
        data = {"openphysics": "0.3", "name": "stack", "geometry": {"version": 1, "components": {"c": {
            "dimension": "3d", "length_unit": "mm", "background": {"material": None},
            "domain": {"xmin": 0, "xmax": wide, "ymin": 0, "ymax": wide, "zmin": 0, "zmax": 2.55},
            "features": [{"name": "s", "type": "layers", "z0": 0, "layers": [
                {"name": f"l{i}", "thickness": t, "material": "hot" if hot else "cold"} for i, (t, hot) in enumerate(parts)]}]}}},
            "materials": {"hot": {"thermal_conductivity": "0.02 W/(m K)"}, "cold": {"thermal_conductivity": "1 W/(m K)"}},
            "physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K", "z1": "300 K"},
                                 "heat_source_density": {"hot": "1e7 W/m^3"}}},
            "mesh": {"element_size": "0.5 mm"}, "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}
        return [d["message"] for d in run(Document.from_dict(data), verbose=False).summary()["diagnostics"]
                if d["code"] == "W-SOURCE-RESOLUTION"]
    count = int(re.search(r"m there: (\d+) or more along", told([(1, 0), (0.55, 1), (1, 0)])[0])[1])
    assert count > 5 and not told([(1, 0)] + [(0.55 / count, 1)] * count + [(1, 0)])


def test_the_diffusivity_of_a_directional_conductivity_is_its_smallest():
    from types import SimpleNamespace

    from simcase.heat_range import diffusivities
    records = {m: {"thermal_conductivity": k, "volumetric_heat_capacity": 2.0} for m, k in (("x", [40.0, 7.0, 5.0]), ("y", 3.0))}
    mesh = SimpleNamespace(regions=np.array([1, 0]), region_names=["a", "b"])
    assert diffusivities(records, {"a": "x", "b": "y"}, mesh).tolist() == [1.5, 2.5]
