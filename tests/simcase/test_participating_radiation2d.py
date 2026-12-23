# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.participating_radiation2d``: the registered criteria K1-K11 of the document kind.

K1 the document is the engine call, to the bit; K2 and K11 the slab against its exact solution; K3 units; K4 no
radiation; K5 balances; K6 the furnace's mesh and directions; K7 refusals; K8 warnings; K9 determinism and files.
"""
import copy
from functools import lru_cache
import json
import subprocess
import sys

import numpy as np
import pytest
from scipy.optimize import brentq

from galerkin import participating_radiation as engine
from refsol.participating_radiation import conduction_radiation_slab
from simcase import Document, examples, run
from simcase import participating_radiation2d as kind
from simcase.diagnostics import DocumentError

EXAMPLES = ("participating_gas_slab", "participating_furnace_square", "participating_fibrous_insulation")
FIELDS = ("temperature", "incident_radiation", "radiative_heat_flux", "radiative_heat_source_density")
COARSE = {"polar": 2, "azimuthal": 8}
BALANCE = 1e-10


def heat(tree):
    return next(iter(tree["physics"].values()))


def example(name, **changes):
    tree = copy.deepcopy(examples.EXAMPLES[name])
    heat(tree).update(changes)
    return tree


def other_method(name):
    tree = example(name)
    p = heat(tree)
    if p["method"] == "p1":
        p.update(method="discrete-ordinates", angular_quadrature=dict(COARSE))
        tree["mesh"]["element_size"] = "2 mm"              # discrete ordinates on the P1 example's mesh is slow
    else:
        p["method"] = "p1"
        del p["angular_quadrature"]
    return tree


def regions(method="p1"):
    """Two regions with every thermal map and a symmetry line."""
    p = {"type": kind.PHYSICS, "method": method, "heat_source_density": {"block": "20000 W/m^3"},
         "prescribed_temperature": {"left": "900 K"}, "inward_heat_flux": {"bottom": "500 W/m^2"},
         "convection": {"right": {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}},
         "wall_radiation": {"left": {"emissivity": 0.9}, "right": {"emissivity": 0.4}, "bottom": {"emissivity": 0.7}},
         "symmetry": ["top"]}
    if method != "p1":
        p["angular_quadrature"] = dict(COARSE)
    return {"openphysics": "0.3", "name": "two regions",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0, "xmax": 400, "ymin": 0, "ymax": 200}, "background": {"material": "a"},
                "features": [{"name": "block", "type": "rect", "x": 100, "y": 50, "w": 100, "h": 100, "material": "b"}]}}},
            "materials": {"a": {"thermal_conductivity": "5 W/(m K)", "absorption_coefficient": "2 1/m"},
                          "b": {"thermal_conductivity": "1 W/(m K)", "absorption_coefficient": "8 1/m",
                                "scattering_coefficient": "6 1/m"}},
            "physics": {"h": p}, "mesh": {"element_size": "40 mm"}, "study": {"type": "single"},
            "results": {"save_fields": True, "plots": False}}


@lru_cache(maxsize=None)
def _ran(text):
    return run(Document.from_dict(json.loads(text)), verbose=False)


def ran(tree):
    """The result of a document, solved once per process."""
    return _ran(json.dumps(tree))


CASES = {**{name: lambda name=name: example(name) for name in EXAMPLES},
         **{f"{name}-other": lambda name=name: other_method(name) for name in EXAMPLES},
         "regions-p1": regions, "regions-ordinates": lambda: regions("discrete-ordinates")}


def by_hand(name, mesh):
    """The engine's arguments written from the documents' numbers in SI, not read from them."""
    fine, coarse = engine.AngularQuadrature(polar=8, azimuthal=32), engine.AngularQuadrature(polar=2, azimuthal=8)
    if name.startswith("regions"):
        out = dict(thermal_conductivity={"background": 5.0, "block": 1.0},
                   absorption_coefficient={"background": 2.0, "block": 8.0},
                   scattering_coefficient={"background": 0.0, "block": 6.0},
                   heat_source_density={"background": 0.0, "block": 2e4}, prescribed_temperature={"left": 900.0},
                   inward_heat_flux={"bottom": 500.0}, convection={"right": (20.0, 300.0)},
                   wall_radiation={"left": 0.9, "right": 0.4, "bottom": 0.7}, symmetry=("top",))
        directions = coarse if name.endswith("ordinates") else None
    elif name.startswith("participating_gas_slab"):
        out = dict(thermal_conductivity=22.68, absorption_coefficient=1.0, symmetry=("bottom", "top"),
                   prescribed_temperature={"left": 1000.0, "right": 500.0}, wall_radiation={"left": 1.0, "right": 1.0})
        directions = None if name.endswith("other") else fine
    elif name.startswith("participating_furnace_square"):
        out = dict(thermal_conductivity=5.0, absorption_coefficient=0.5, heat_source_density=1e5,
                   prescribed_temperature={"bottom": 800.0},
                   wall_radiation={"bottom": 0.8, "left": 0.6, "right": 0.6, "top": 0.6})
        directions = None if name.endswith("other") else engine.AngularQuadrature(polar=4, azimuthal=16)
    else:
        out = dict(thermal_conductivity=0.03, absorption_coefficient=50.0, scattering_coefficient=950.0,
                   symmetry=("bottom", "top"), prescribed_temperature={"left": 800.0, "right": 300.0},
                   wall_radiation={"left": 0.8, "right": 0.8})
        directions = coarse if name.endswith("other") else None
    out["method"] = "p1" if directions is None else "discrete-ordinates"
    if directions is not None:
        out["quadrature"] = directions
    return engine.solve_conduction_radiation(mesh, **out)


@pytest.mark.filterwarnings("ignore::galerkin.participating_radiation.ParticipatingRadiationWarning")
@pytest.mark.parametrize("name", CASES)
def test_k1_k5_the_document_is_the_engine_call(name):
    result = ran(CASES[name]())
    direct = by_hand(name, result.mesh)
    for field in FIELDS:
        assert np.array_equal(result.arrays()[field], getattr(direct, field)), field
    assert np.array_equal(result.arrays()["heat_flux"], direct.conductive_heat_flux)
    assert result.wall_rates() == {tag: direct.wall_rate(tag) for tag in result.wall_rates()}
    assert result.heat_rates() == {key: float(getattr(direct, key).sum()) for key in kind.BALANCE_KEYS}
    assert max(result.balances().values()) <= BALANCE


# --- K2, K11: the exact slab -------------------------------------------------------------------------

def slab(right, intervals=200):
    return conduction_radiation_slab(length=1.0, absorption_coefficient=1.0, scattering_coefficient=0.0,
                                     thermal_conductivity=22.68, temperature=(1000.0, right), intervals=intervals)


def slab_error(result):
    exact = slab(500.0)
    x = result.mesh.nodes[:, 0]
    middle = np.interp(0.5, *(a[np.argsort(x)] for a in (x, result.arrays()["temperature"])))
    held = np.asarray(result.solved.reaction_heat_rate_per_depth)[x == 0].sum()/0.1
    return max(abs(held/exact.heat_flux-1), abs(middle/np.interp(0.5, exact.depth, exact.temperature)-1))


def test_k2_gas_slab_against_the_exact_solution():
    assert slab_error(ran(example("participating_gas_slab"))) <= 5e-3


CONVECTION = {"right": {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "300 K"}}


def test_k11_a_wall_held_by_convection():
    result = ran(example("participating_gas_slab", prescribed_temperature={"left": "1000 K"}, convection=CONVECTION))
    wall = brentq(lambda T: slab(T, 100).heat_flux-50.0*(T-300.0), 310.0, 990.0, xtol=1e-6)
    flux = result.heat_rates()["outward_convective_heat_rate_per_depth"]/0.1
    mean = 300.0+flux/50.0                    # the convective wall's mean temperature
    assert abs(mean/wall-1) <= 5e-3 and abs(flux/slab(wall).heat_flux-1) <= 5e-3


# --- K3, K4, K6 --------------------------------------------------------------------------------------

def in_other_units(tree):
    """``regions`` written in cm, degC, W/(cm K) and 1/cm."""
    other = copy.deepcopy(tree)
    p = heat(other)
    p["heat_source_density"] = {"block": "0.02 W/cm^3"}
    p["prescribed_temperature"] = {"left": "626.85 degC"}
    p["inward_heat_flux"] = {"bottom": "0.05 W/cm^2"}
    p["convection"]["right"] = {"heat_transfer_coefficient": "0.002 W/(cm^2 K)", "ambient_temperature": "26.85 degC"}
    other["materials"] = {"a": {"thermal_conductivity": "0.05 W/(cm K)", "absorption_coefficient": "0.02 1/cm"},
                          "b": {"thermal_conductivity": "0.01 W/(cm K)", "absorption_coefficient": "0.08 1/cm",
                                "scattering_coefficient": "0.06 1/cm"}}
    other["mesh"] = {"element_size": "4 cm"}
    return other


def test_k3_other_units_give_the_same_result():
    tree = regions("discrete-ordinates")
    a, b = ran(tree), ran(in_other_units(tree))
    assert np.array_equal(a.mesh.nodes, b.mesh.nodes)
    for field in FIELDS:
        x, y = a.arrays()[field], b.arrays()[field]
        assert np.max(abs(x-y)) <= 1e-12*np.max(abs(x)), field


def test_k4_without_radiation_it_is_steady_conduction():
    tree = regions("discrete-ordinates")
    for m in tree["materials"].values():
        m["absorption_coefficient"] = "0 1/m"
        m.pop("scattering_coefficient", None)
    for wall in heat(tree)["wall_radiation"].values():
        wall["emissivity"] = 0
    plain = copy.deepcopy(tree)
    p = heat(plain)
    for key in ("method", "angular_quadrature", "wall_radiation", "symmetry"):
        del p[key]
    p["type"] = "thermal.steady2d"
    for m in plain["materials"].values():
        del m["absorption_coefficient"]
    a, b = ran(tree), run(Document.from_dict(plain), verbose=False)
    T = np.asarray(b.solution.temperature)
    assert np.array_equal(a.mesh.nodes, b.mesh.nodes)
    assert np.max(abs(a.arrays()["temperature"]-T)) <= 1e-10*np.max(T)
    assert not np.any(a.arrays()["incident_radiation"])


def furnace_rate(size, polar=4, azimuthal=16):
    tree = example("participating_furnace_square", angular_quadrature={"polar": polar, "azimuthal": azimuthal})
    tree["mesh"]["element_size"] = size
    return ran(tree).wall_rates()["bottom"]


def test_k6_furnace_mesh_and_directions():
    coarse, middle, fine = (furnace_rate(size) for size in ("200 mm", "100 mm", "50 mm"))
    assert abs(fine/middle-1) <= 1e-2
    assert abs(furnace_rate("100 mm", 8, 32)/middle-1) <= 1e-2
    assert abs(fine-middle) < abs(middle-coarse)


# --- K7 refusals -------------------------------------------------------------------------------------

def edited(change, method="p1"):
    tree = regions(method)
    change(tree, heat(tree))
    return tree


def _segment(tree, p):
    c = tree["geometry"]["components"]["c"]
    c["features"].append({"name": "part", "type": "segment", "points": [[0, 200], [100, 200]]})
    c["boundary_tags"] = [{"tag": "lid", "select": {"boundary": {"feature": "part"}}}]
    p["wall_radiation"]["lid"] = {"emissivity": 0.5}


def _selection(tree, p):
    tree["geometry"]["components"]["c"]["selections"] = {"roof": {"boundary": "domain.top"}}
    p["wall_radiation"]["roof"] = {"emissivity": 0.5}


def _set(key, value):
    return lambda tree, p: p.__setitem__(key, value)


REFUSALS = {
    "wall and symmetry": (lambda t, p: p["symmetry"].append("left"), "p1", "E-CONTRACT", "physics.h.symmetry[1]"),
    "a selection on a symmetry side": (_selection, "p1", "E-CONTRACT", "physics.h.symmetry[0]"),
    "an edge in neither": (lambda t, p: p["wall_radiation"].pop("bottom"), "p1", "E-CONTRACT",
                           "physics.h.wall_radiation"),
    "unknown boundary": (lambda t, p: p["wall_radiation"].update(lid={"emissivity": 1}), "p1", "E-SELECTION-UNKNOWN",
                         "physics.h.wall_radiation.lid"),
    "no method": (lambda t, p: p.pop("method"), "p1", "E-KEY-MISSING", "physics.h.method"),
    "directions with p1": (_set("angular_quadrature", COARSE), "p1", "E-CONTRACT", "physics.h.angular_quadrature"),
    "no directions": (lambda t, p: p.pop("angular_quadrature"), "discrete-ordinates", "E-KEY-MISSING",
                      "physics.h.angular_quadrature"),
    "six angles": (_set("angular_quadrature", {"polar": 2, "azimuthal": 6}), "discrete-ordinates", "E-DOMAIN",
                   "physics.h.angular_quadrature.azimuthal"),
    "emissivity": (_set("wall_radiation", {"left": {"emissivity": 1.2}}), "p1", "E-DOMAIN",
                   "physics.h.wall_radiation.left.emissivity"),
    "negative absorption": (lambda t, p: t["materials"]["a"].update(absorption_coefficient="-1 1/m"), "p1", "E-DOMAIN",
                            "materials.a.absorption_coefficient"),
    "no absorption key": (lambda t, p: t["materials"]["a"].pop("absorption_coefficient"), "p1", "E-PROPERTY-MISSING",
                          "materials.a.absorption_coefficient"),
    "p1 in vacuum": (lambda t, p: t["materials"]["a"].update(absorption_coefficient="0 1/m"), "p1", "E-DOMAIN",
                     "materials.a.absorption_coefficient"),
    "nothing holds the temperature": (lambda t, p: (p.pop("prescribed_temperature"), p.pop("convection")), "p1",
                                      "E-KEY-MISSING", "physics.h.prescribed_temperature"),
    "a condition on a symmetry line": (_set("inward_heat_flux", {"top": "1 W/m^2"}), "p1", "E-CONTRACT",
                                       "physics.h.symmetry[0]"),
    "radiation": (_set("radiation", {"left": {"emissivity": 1, "ambient_temperature": "300 K"}}), "p1", "E-CONTRACT",
                  "physics.h.radiation"),
    "enclosure_radiation": (_set("enclosure_radiation", {}), "p1", "E-CONTRACT", "physics.h.enclosure_radiation"),
    "a void": (lambda t, p: (t["geometry"]["components"]["c"]["features"][0].update(material=None),
                             p.pop("heat_source_density")), "p1", "E-CONTRACT", "geometry.components.c.features"),
    "a transient study": (lambda t, p: t.update(study={"type": "transient", "time": {"unit": "s", "values": [0, 1]}}),
                          "p1", "E-CONTRACT", "study.type"),
    "an unknown region": (_set("heat_source_density", {"lid": "1 W/m^3"}), "p1", "E-SELECTION-UNKNOWN",
                          "physics.h.heat_source_density.lid"),
    "axisymmetric": (lambda t, p: t["geometry"]["components"]["c"].update(dimension="axisymmetric"), "p1", "E-CONTRACT",
                     "geometry.components.c.dimension"),
}


@pytest.mark.parametrize("name", REFUSALS)
def test_k7_refusals_come_before_the_solve(name, monkeypatch):
    change, method, code, path = REFUSALS[name]
    monkeypatch.setattr(engine, "solve_conduction_radiation", lambda *a, **k: pytest.fail("the engine was called"))
    with pytest.raises(DocumentError) as error:
        run(Document.from_dict(edited(change, method)), verbose=False)
    found = [(d.code, d.path) for d in error.value.diagnostics]
    assert (code, path) in found, (found, str(error.value))


def test_a_tag_on_part_of_a_side_takes_its_edges_from_the_side():
    """A lid on half of the top: the tag's edges leave ``top``, so both names may be used."""
    result = ran(edited(_segment))
    edges = result.mesh.boundary_edges
    assert not {tuple(sorted(e)) for e in edges["lid"].tolist()} & {tuple(sorted(e)) for e in edges["top"].tolist()}
    assert set(result.wall_rates()) == {"left", "right", "bottom", "lid"}


@pytest.mark.parametrize("key, value", [
    ("convection", {"heat_transfer_coefficient": "100 W/(m^2 K)", "ambient_temperature": "300 K"}),
    ("inward_heat_flux", "500 W/m^2"), ("prescribed_temperature", "300 K")])
def test_a_selection_on_the_symmetry_line_takes_no_thermal_condition(key, value):
    """The line is ``top``; the selection ``roof`` holds the same edges."""
    def change(tree, p):
        _selection(tree, p)
        p["wall_radiation"].pop("roof", None)
        p["symmetry"] = ["top"]
        p["wall_radiation"].pop("top", None)
        p.setdefault(key, {})["roof"] = value
    with pytest.raises(DocumentError, match="symmetry line 'top'") as error:
        run(Document.from_dict(edited(change)), verbose=False)
    assert error.value.diagnostics[0].path == f"physics.h.{key}.roof"


def test_k7_missing_edges_are_named_and_zero_kelvin_is_refused():
    with pytest.raises(DocumentError, match="missing on 'bottom'"):
        run(Document.from_dict(edited(lambda t, p: p["wall_radiation"].pop("bottom"))), verbose=False)
    with pytest.raises(DocumentError, match="K") as error:
        run(Document.from_dict(edited(_set("prescribed_temperature", {"left": "0 K"}))), verbose=False)
    assert error.value.diagnostics[0].path == "physics.h.prescribed_temperature.left"


def test_k7_a_slanted_symmetry_line_a_large_solve_and_a_failed_one(monkeypatch):
    monkeypatch.setattr(kind, "MAXIMUM_CELL_DIRECTIONS", 1000)
    with pytest.raises(DocumentError, match="GB of memory") as error:
        run(Document.from_dict(regions("discrete-ordinates")), verbose=False)
    assert (error.value.diagnostics[0].code, error.value.diagnostics[0].path) == (
        "E-DOMAIN", "physics.h.angular_quadrature")
    monkeypatch.undo()

    def fails(*a, **k):
        raise engine.HeatNewtonError("the solve stopped", [1.0], temperature=np.ones(1))
    monkeypatch.setattr(engine, "solve_conduction_radiation", fails)
    with pytest.raises(DocumentError, match="the solve stopped") as error:
        run(Document.from_dict(regions()), verbose=False)
    assert (error.value.diagnostics[0].code, error.value.diagnostics[0].path) == ("E-DOMAIN", "physics.h")

    # a component's domain is a rectangle and voids are refused, so no document reaches this refusal today
    def slanted(*a, **k):
        raise ValueError("symmetry tag 'top' has an edge that is neither horizontal nor vertical")
    monkeypatch.setattr(engine, "solve_conduction_radiation", slanted)
    with pytest.raises(DocumentError, match="neither horizontal") as error:
        run(Document.from_dict(regions("discrete-ordinates")), verbose=False)
    assert error.value.diagnostics[0].code == "E-CONTRACT"


# --- K8 warnings -------------------------------------------------------------------------------------

def codes(result):
    return {d["code"] for d in result.summary()["diagnostics"] if d["code"].startswith("W-RADIATION")}


def test_k8_warnings_reach_the_summary():
    thin = other_method("participating_gas_slab")          # P1, beta L = 0.18
    doc = Document.from_dict(thin)
    doc.validate()
    assert [d.code for d in doc.diagnostics if d.code.startswith("W-")] == ["W-RADIATION-THIN"]
    assert codes(ran(thin)) == {"W-RADIATION-THIN"}
    assert codes(ran(example("participating_fibrous_insulation"))) == set()
    assert codes(ran(other_method("participating_fibrous_insulation"))) == {"W-RADIATION-LAYER"}


def test_k8_every_engine_warning_is_carried(monkeypatch):
    solve = engine.solve_conduction_radiation

    def with_more(*a, **k):
        for topic, text in (("negative", "3 nodes below zero"), ("new", "something else")):
            engine.warnings.warn(engine.ParticipatingRadiationWarning(text, topic), stacklevel=2)
        return solve(*a, **k)
    monkeypatch.setattr(engine, "solve_conduction_radiation", with_more)
    result = run(Document.from_dict(regions()), verbose=False)
    found = {d["code"]: d["message"] for d in result.summary()["diagnostics"]}
    assert found["W-RADIATION-NEGATIVE"] == "3 nodes below zero" and found["W-RADIATION-ENGINE"] == "something else"
    assert any("W-RADIATION-ENGINE" in line for line in result.result_lines())


# --- K9 determinism and files --------------------------------------------------------------------------

def _timeless(folder):
    summary = json.loads((folder/"summary.json").read_text(encoding="utf-8"))
    summary.pop("timing")
    with np.load(folder/"fields.npz") as z:
        return summary, {k: z[k].tobytes() for k in z.files if k != "metadata_json"}


def test_k9_repeated_runs_and_a_fresh_process_agree(tmp_path):
    tree = regions("discrete-ordinates")
    source = tmp_path/"doc.json"
    source.write_text(json.dumps(tree), encoding="utf-8")
    for name in ("one", "two"):
        run(Document.load(source), verbose=False).save(tmp_path/name)
    subprocess.run([sys.executable, "-m", "simcase", "run", str(source), "-o", str(tmp_path/"three")], check=True,
                   capture_output=True)
    first = _timeless(tmp_path/"one")
    assert _timeless(tmp_path/"two") == first and _timeless(tmp_path/"three") == first
    summary = first[0]
    assert summary["result_format"] == kind.RESULT_FORMAT and summary["refractive_index"] == 1
    assert summary["wall_radiative_heat_rate_per_depth"]["left"]["unit"] == "W/m"
    with pytest.raises(FileExistsError):
        run(Document.load(source), verbose=False).save(tmp_path/"one")


def test_the_shipped_examples_are_the_listed_ones():
    from pathlib import Path
    folder = Path(__file__).resolve().parents[2]/"examples"/"simcase"
    for name in EXAMPLES:
        assert json.loads((folder/f"{name}.json").read_text(encoding="utf-8")) == examples.EXAMPLES[name]
        assert "refractive index 1" in Document.from_dict(examples.EXAMPLES[name]).summary()


# --- injected faults: each must fail its gate -------------------------------------------------------------

def _faulty(monkeypatch, change):
    arguments = kind.solver_arguments
    monkeypatch.setattr(kind, "solver_arguments", lambda doc, materials: change(arguments(doc, materials)))


def _swap_coefficients(kw):
    zero = {k: 0.0 for k in kw["absorption_coefficient"]}
    return {**kw, "absorption_coefficient": kw.get("scattering_coefficient", zero),
            "scattering_coefficient": kw["absorption_coefficient"]}


def _swap_walls(kw):
    walls = dict(kw["wall_radiation"])
    walls["left"], walls["right"] = walls["right"], walls["left"]
    return {**kw, "wall_radiation": walls}


@pytest.mark.parametrize("change", [_swap_coefficients, _swap_walls])
def test_swapped_inputs_are_caught(monkeypatch, change):
    _faulty(monkeypatch, change)
    result = run(Document.from_dict(regions()), verbose=False)
    assert not np.array_equal(result.arrays()["temperature"], by_hand("regions-p1", result.mesh).temperature)


def test_symmetry_read_as_black_walls_is_caught(monkeypatch):
    _faulty(monkeypatch, lambda kw: {**kw, "symmetry": (), "wall_radiation": {
        **kw["wall_radiation"], **{tag: 1.0 for tag in kw["symmetry"]}}})
    assert slab_error(run(Document.from_dict(example("participating_gas_slab", angular_quadrature=COARSE)),
                          verbose=False)) > 5e-2


def test_a_coefficient_read_in_the_wrong_unit_is_caught(monkeypatch):
    """K3 fails when 1/cm is read as 1/m."""
    tree = regions("discrete-ordinates")
    sound = ran(tree).arrays()["temperature"]
    _faulty(monkeypatch, lambda kw: {**kw, **{key: {r: v/100 for r, v in kw[key].items()} for key in (
        "absorption_coefficient", "scattering_coefficient")}})
    wrong = run(Document.from_dict(in_other_units(tree)), verbose=False).arrays()["temperature"]
    assert np.max(abs(wrong-sound)) > 1e-11*np.max(sound)


def test_a_reversed_wall_sign_is_caught(monkeypatch):
    """K1 compares each wall's rate with the engine's, so rates given out of the wall fail it."""
    result = ran(regions())
    direct = by_hand("regions-p1", result.mesh)
    engine_rates = {tag: direct.wall_rate(tag) for tag in ("left", "right", "bottom")}
    assert result.wall_rates() == engine_rates
    monkeypatch.setattr(engine.RadiativeTransferResult, "wall_rate", lambda self, tag, rate=(
        engine.RadiativeTransferResult.wall_rate): -rate(self, tag))
    assert result.wall_rates() != engine_rates
    assert result.summary()["wall_radiative_heat_rate_per_depth"]["left"]["value"] == -engine_rates["left"]
