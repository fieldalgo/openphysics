# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SOURCE-RESOLUTION`` of the heat entry of a 2D chain whose heat source comes through a coupling.

The chain's heat entry makes the check that ``joule.steady2d`` makes of its own heat (``edge_curvature``), on the same
mesh with the same numbers; only the path differs: ``physics.<heat entry>.heat_source_density``, the key the coupled
source takes, in place of the Joule document's ``prescribed_electric_potential``. Before, a strip one element thick was
11 % too hot with no word. The check reads the solve and writes no number of it."""
import copy
import json
import re
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from simcase import Document, multiphysics, registry, run, thermal_regions

ROOT = Path(__file__).resolve().parents[2]
STRIP = json.loads((ROOT / "examples" / "simcase" / "multiphysics_joule_thermoelastic_strip.json").read_text())
NUMBERS = re.compile(r"by (\S+) K along one element edge \((\S+) m long\), (\S+) % of the temperature span of (\S+) K"
                     r".*Use elements of about (\S+) m there")


def strip(size="1 mm", *, structure=True, convection=None, unit="mm", turned=False):
    d = copy.deepcopy(STRIP)
    if not structure:
        del d["physics"]["structure"], d["couplings"]["expansion"]
    if convection:
        d["physics"]["heat"]["convection"] = {"top": {"heat_transfer_coefficient": convection,
                                                      "ambient_temperature": "300 K"}}
    component = d["geometry"]["components"]["strip"]
    if unit == "m":
        component["length_unit"], component["depth"] = "m", "0.0002 m"
        component["domain"] = {"xmin": 0, "xmax": 0.001, "ymin": 0, "ymax": 0.0005}
    if turned:                                                           # the strip a quarter turn round
        component["domain"] = {"xmin": 0, "xmax": 0.5, "ymin": 0, "ymax": 1}
        d["physics"]["heat"]["prescribed_temperature"] = {"bottom": "300 K", "top": "300 K"}
        d["physics"]["dc"]["prescribed_electric_potential"] = {"bottom": "0 V", "top": "0.2 V"}
    d["mesh"]["element_size"] = size
    return d


def joule_twin(chain):
    """The chain's electric and heat entries as one ``joule.steady2d`` document."""
    d = copy.deepcopy(chain)
    heat, dc = d["physics"]["heat"], d["physics"]["dc"]
    d["openphysics"] = "0.3"
    d["physics"] = {"joule": {**{k: v for k, v in heat.items() if k != "type"}, "type": "joule.steady2d",
                              "prescribed_electric_potential": dc["prescribed_electric_potential"]}}
    d.pop("couplings", None)
    d["materials"]["strip"] = {k: v for k, v in d["materials"]["strip"].items()
                               if k in ("electrical_conductivity", "thermal_conductivity")}
    return d


def bends(result):
    return [(d.path, NUMBERS.search(d.message).groups()) for d in result.doc.diagnostics
            if d.code == "W-SOURCE-RESOLUTION"]


@pytest.mark.parametrize("structure, convection", [(True, None), (False, None), (False, "2e4 W/(m^2 K)")])
def test_chain_warns_as_the_joule_document(structure, convection):
    chain = strip(structure=structure, convection=convection)
    ours, twin = bends(run(Document.from_dict(chain), verbose=False)), bends(run(Document.from_dict(joule_twin(chain)), verbose=False))
    assert len(ours) == len(twin) == 1
    assert ours[0][0] == "physics.heat.heat_source_density"
    assert twin[0][0] == "physics.joule.prescribed_electric_potential"
    assert ours[0][1] == twin[0][1]                                       # each number, as written


def test_the_example_is_fine_enough():
    assert bends(run(Document.from_dict(STRIP), verbose=False)) == []


def test_the_check_changes_no_result(monkeypatch):
    def arrays(result):
        heat = result.results["heat"]
        return {k: np.asarray(v) for k, v in heat._raw_arrays().items()}, json.dumps(
            {k: v for k, v in heat.summary().items() if k not in ("diagnostics", "timing")}, sort_keys=True, default=str)
    checked = arrays(run(Document.from_dict(strip()), verbose=False))
    monkeypatch.setattr(thermal_regions, "_flag_coupled_source", lambda *a, **k: None)
    bare = arrays(run(Document.from_dict(strip()), verbose=False))
    assert checked[0].keys() == bare[0].keys()
    assert all(np.array_equal(checked[0][k], bare[0][k]) for k in bare[0])
    assert checked[1] == bare[1]


def test_unit_and_turn_give_the_same_words():
    words = [bends(run(Document.from_dict(d), verbose=False))[0][1]
             for d in (strip(structure=False), strip("0.001 m", structure=False, unit="m"),
                       strip(structure=False, turned=True))]
    assert words[1] == words[0]
    assert words[2][1:] == words[0][1:]           # the turned mesh is another mesh: its bend, not its size, may move
    assert abs(float(words[2][0]) / float(words[0][0]) - 1) < 0.05


def test_the_advised_size_resolves_the_strip():
    def rise(d):
        return float(np.max(run(Document.from_dict(d), verbose=False).results["heat"].temperature)) - 300.0
    advised = float(bends(run(Document.from_dict(strip(structure=False)), verbose=False))[0][1][4])
    there, fine = strip(f"{advised} m", structure=False), strip("0.02 mm", structure=False)
    assert bends(run(Document.from_dict(there), verbose=False)) == []
    assert abs(rise(there) / rise(fine) - 1) < 0.05


@pytest.fixture
def heater(monkeypatch):
    """A test kind that turns the heat entry's temperature into a heat source per element, on its mesh: a loop."""
    from galerkin.coupling import Field
    from multiphysics_fixtures import RelayResult, _relay_slots
    name = "test.heater"

    def prepare(doc, pname):
        mesh = thermal_regions.prepare_coupled_region(doc.views["heat"]).mesh
        return SimpleNamespace(view=doc.views[pname], name=pname, mesh=mesh, triangle_regions=None)

    def solve(state, inputs, verbose):
        cells = np.asarray(state.mesh.triangles)
        t = np.asarray(inputs["x"].values)[cells].mean(axis=1) if "x" in inputs else np.full(len(cells), 300.0)
        q = 1e9 * (1.0 + 1e-3 * (t - 300.0))
        return RelayResult(state.view, q), {"y": Field(state.mesh, q, location="element", unit="W/m^3")}

    ports = ({"name": "x", "direction": "input", "quantity": "temperature", "unit": "K", "location": "node",
              "combine": "sum"},
             {"name": "y", "direction": "output", "quantity": "joule_power_density", "unit": "W/m^3",
              "location": "element"})
    registry.kinds()
    monkeypatch.setitem(registry._KINDS, name, registry.PhysicsKind(
        name=name, types=frozenset({name}), precedence=60, validate=lambda doc: None,
        run=lambda doc, verbose=True: None, summary=lambda doc: "heater", result_types=(RelayResult,),
        slots=_relay_slots(name), coupling=multiphysics.CouplingHook(prepare=prepare, solve=solve, ports=ports)))
    return name


def test_a_loop_warns_once_of_its_last_solve(heater):
    d = strip(structure=False)
    d["physics"] = {"heat": d["physics"]["heat"], "heater": {"type": heater, "gain": 1.0, "offset": "1 K"}}
    d["couplings"] = {"q": {"from": "heater.y", "to": "heat.heat_source_density", "transfer": "same_mesh"},
                      "t": {"from": "heat.temperature", "to": "heater.x", "transfer": "same_mesh"}}
    d["study"] = {"type": "single", "loops": [{
        "physics": ["heat", "heater"], "method": "fixed_point", "max_iterations": 30, "relaxation": 1.0,
        "tolerance": {"port": "heat.temperature", "norm": "max_abs", "value": "1e-9 K"}}]}
    result = run(Document.from_dict(d), verbose=False)
    assert result.loops[0]["iterations"] > 2
    found = bends(result)
    assert len(found) == 1
    span = float(np.ptp(result.results["heat"].temperature))
    assert float(found[0][1][3]) == pytest.approx(span, rel=1e-3)
