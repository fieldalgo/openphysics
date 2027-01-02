# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Sweeps of a multiphysics document over a material value, a convection and a radiation; a component as a variable.

Pre-registered checks: M1 to M9 in docs/packages/simcase/multiphysics_document.md, V1 to V7 in sweep_point.md.
"""

import collections
import copy
import functools
from decimal import Decimal

import numpy as np
import pytest
from scipy.optimize import brentq

from simcase import (Document, DocumentError, FitError, OptimizationError, UncertaintyError, _solve_store, conjugate_heat3d, fit,
                     multiphysics, multiphysics_sweep, optimize, registry, run, sweep_point, swept_quantity, uncertainty)

from multiphysics_fixtures import heated_slab
from test_multiphysics_sweep import ALPHA, AREA, E, K, LENGTH, SIGMA, _wall, assert_same, bar, by_hand, read, solved, strip, swept
from test_multiphysics_sweep_reuse import busbar, flows  # noqa: F401 - a fixture


def exposed(tree, face="bottom"):
    """Its heat entry with one face to a fluid, and the same face radiating."""
    tree["physics"]["heat"]["convection"] = {face: {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "290 K"}}
    tree["physics"]["heat"]["radiation"] = {face: {"emissivity": 0.5, "ambient_temperature": "280 K"}}
    return tree


def material(name, key):
    return ["materials", name, key]


def exchange(block, key, face="bottom"):
    return ["physics", "heat", block, face, key]


#: {case: (document, keys of the value, unit, two values)}
CASES = {
    "strip k": (strip, material("strip", "thermal_conductivity"), "W/(m K)", (1, 3)),
    "strip sigma": (strip, material("strip", "electrical_conductivity"), "S/m", (500, 2000)),
    "strip E": (strip, material("strip", "youngs_modulus"), "GPa", (5, 20)),
    "strip alpha": (strip, material("strip", "linear_expansion_coefficient"), "1/K", (0.00002, 0.00003)),
    "strip nu": (strip, material("strip", "poisson_ratio"), None, (0.2, 0.3)),
    "bar k": (bar, material("alloy", "thermal_conductivity"), "W/(m K)", (5, 20)),
    "slab k": (heated_slab, material("core", "thermal_conductivity"), "W/(m K)", (100, 140)),
    **{f"{name} {word}": (lambda make=make: exposed(make()), exchange(block, key), unit, values)
       for name, make in (("strip", strip), ("bar", bar))
       for word, block, key, unit, values in (
           ("h", "convection", "heat_transfer_coefficient", "W/(m^2 K)", (10, 500)),
           ("T_inf", "convection", "ambient_temperature", "K", (280, 320)),
           ("emissivity", "radiation", "emissivity", None, (0.1, 0.9)),
           ("T_a", "radiation", "ambient_temperature", "K", (270, 330)))},
}
#: M4: the physics that each value reaches
SOLVED = {"strip k": {"heat", "structure"}, "strip sigma": {"dc", "heat", "structure"}, "strip E": {"structure"},
          "strip alpha": {"structure"}, "strip nu": {"structure"}, "bar k": {"heat", "structure"},
          "slab k": {"heat1", "modes1"}}


def sweep(tree, keys, unit, values):
    return swept(tree, ".".join(keys), unit, values)


def written(unit, value):
    return value if unit is None else f"{Decimal(repr(value)).normalize():f} {unit}"


@pytest.fixture
def solves(monkeypatch):
    """How often each type of physics was solved."""
    count = collections.Counter()
    for name in ("electric.steady2d", "electric.steady3d", "thermal.steady2d", "thermal.steady3d", "mechanics.thermoelastic2d",
                 "mechanics.thermoelastic3d", "em.modes2d"):
        kind = registry.kind_of_type(name)
        if "solve" in vars(kind.coupling) and not hasattr(kind.coupling.solve, "counted"):
            real = kind.coupling.solve

            def solve(state, inputs, verbose, real=real, kind=kind):
                count[kind.name] += 1
                return real(state, inputs, verbose)
            solve.counted = True
            hook = copy.copy(kind.coupling)
            object.__setattr__(hook, "solve", solve)
            patched = copy.copy(kind)
            object.__setattr__(patched, "coupling", hook)
            monkeypatch.setitem(registry._KINDS, kind.name, patched)
    return count


@pytest.mark.parametrize("case", CASES)
def test_m1_m4_every_point_is_the_document_by_hand_and_only_what_the_value_reaches_is_solved_again(case, solves, tmp_path):
    make, keys, unit, values = CASES[case]
    found = solved(sweep(make(), keys, unit, values), tmp_path / "sweep")
    tree = make()
    reached = SOLVED.get(case, {"heat", "structure"})
    expected = collections.Counter()
    for name, entry in tree["physics"].items():
        expected[registry.kind_of_type(entry["type"]).name] += 2 if name in reached else 1
    assert solves == expected
    assert set(found.points[1]["reused"]) == set(tree["physics"]) - reached
    for i, value in enumerate(values):
        alone = solved(by_hand(tree, keys, written(unit, value))).save(tmp_path / f"alone{i}")
        assert_same(tmp_path / "sweep" / f"point_{i:04d}", alone, models=False)
        assert read(tmp_path / "sweep" / f"point_{i:04d}" / "model.json")["materials"].keys() == tree["materials"].keys()


def _rise(result):
    return float(np.max(result.results["heat"].temperature)) - 300.0


def test_m2_the_bar_s_rise_and_the_force_on_its_walls_follow_the_material():
    """At 0.1 V: the largest rise is sigma V^2 / (8 k), the force E alpha A sigma V^2 / (12 k)."""
    for key, unit, values, power_of_rise, power_of_force in (
            ("thermal_conductivity", "W/(m K)", (5, 20), -1, -1), ("electrical_conductivity", "S/m", (5e4, 2e5), 1, 1),
            ("youngs_modulus", "GPa", (100, 300), 0, 1), ("linear_expansion_coefficient", "1/K", (1e-5, 3e-5), 0, 1)):
        found = solved(sweep(bar(1.25), material("alloy", key), unit, values))
        ratio = values[1] / values[0]
        rise = [_rise(found.results[i]) for i in range(2)]
        force = [_wall(p) for p in found.points]
        assert rise[1] / rise[0] == pytest.approx(ratio ** power_of_rise, rel=1e-8), key
        assert force[1] / force[0] == pytest.approx(ratio ** power_of_force, rel=1e-8), key
        k = {"thermal_conductivity": values}.get(key, (K, K))
        sigma = {"electrical_conductivity": values}.get(key, (SIGMA, SIGMA))
        young = {"youngs_modulus": (1e11, 3e11)}.get(key, (E, E))
        alpha = {"linear_expansion_coefficient": values}.get(key, (ALPHA, ALPHA))
        for i in range(2):
            assert rise[i] == pytest.approx(sigma[i] * 0.01 / (8 * k[i]), rel=1e-2), key
            assert force[i] == pytest.approx(young[i] * alpha[i] * AREA * sigma[i] * 0.01 / (12 * k[i]), rel=1e-2), key


def _ended(block, values):
    tree = bar(1.25)
    del tree["physics"]["heat"]["prescribed_temperature"]["right"]
    tree["physics"]["heat"][block] = {"right": values}
    return tree


def _end(result):
    heat = result.results["heat"]
    x = np.asarray(heat.arrays()["node_coordinates"])[:, 0]
    return float(np.mean(np.asarray(heat.temperature)[x > LENGTH * (1 - 1e-9)]))


def test_m3_the_end_of_the_bar_in_a_fluid_and_in_radiation():
    q = SIGMA * (0.1 / LENGTH) ** 2
    for key, unit, values in (("heat_transfer_coefficient", "W/(m^2 K)", (200, 2000)), ("ambient_temperature", "K", (280, 350))):
        fluid = {"heat_transfer_coefficient": "500 W/(m^2 K)", "ambient_temperature": "300 K"}
        found = solved(sweep(_ended("convection", fluid), exchange("convection", key, "right"), unit, values))
        for i, value in enumerate(values):
            h, ambient = (value, 300.0) if unit != "K" else (500.0, value)
            exact = (q * LENGTH ** 2 / 2 + h * LENGTH * (ambient - 300.0)) / (K + h * LENGTH)
            assert abs(_end(found.results[i]) - 300.0 - exact) <= 1e-2 * abs(exact), (key, value)
    for key, unit, values in (("emissivity", None, (0.2, 0.9)), ("ambient_temperature", "K", (290, 400))):
        ends, exacts = [], []
        around = {"emissivity": 0.8, "ambient_temperature": "300 K"}
        found = solved(sweep(_ended("radiation", around), exchange("radiation", key, "right"), unit, values))
        for i, value in enumerate(values):
            eps, ambient = (value, 300.0) if unit is None else (0.8, value)
            exact = brentq(lambda t: K * t / LENGTH - q * LENGTH / 2 + eps * 5.670374419e-8 * ((300 + t) ** 4 - ambient ** 4),
                           -200, 2000)
            ends.append(_end(found.results[i]))
            exacts.append(exact)
            assert abs(_end(found.results[i]) - 300.0 - exact) <= 1e-2 * abs(exact), (key, value)
        # radiation moves this end little: what the swept value itself changes, by the same measure
        assert ends[1] - ends[0] == pytest.approx(exacts[1] - exacts[0], rel=1e-2), key


@pytest.mark.parametrize("name, key, unit, values, again", [
    ("copper", "thermal_conductivity", "W/(m K)", (300, 390), False),
    ("air", "dynamic_viscosity", "Pa s", (2e-5, 1.85e-5), True)])
def test_m1_m5_the_busbar_s_points_are_the_documents_by_hand(name, key, unit, values, again, flows, tmp_path):  # noqa: F811
    solved(sweep(busbar("1.3 mm"), material(name, key), unit, values), tmp_path / "sweep")
    assert len(flows) == (2 if again else 1)
    alone = solved(by_hand(busbar("1.3 mm"), material(name, key), busbar()["materials"][name][key])).save(tmp_path / "alone")
    assert_same(tmp_path / "sweep" / "point_0001", alone, models=False)


@pytest.fixture(scope="module")
def first():
    """What a sweep of the busbar keeps after its first point."""
    store = _solve_store.Store()
    with _solve_store.using(store):
        multiphysics.run(Document.from_dict(busbar("1.3 mm")), verbose=False)
    return store


@pytest.mark.parametrize("name, key, text, again", [
    ("copper", "electrical_conductivity", "4e7 S/m", False), ("copper", "youngs_modulus", "100 GPa", False),
    ("air", "thermal_conductivity", "0.024 W/(m K)", False), ("air", "mass_density", "1 kg/m^3", True)])
def test_m5_the_flow_is_solved_again_exactly_when_the_material_is_in_it(name, key, text, again, first, monkeypatch):
    class Asked(Exception):
        pass
    asked = []

    def ended(doc, path, function, *arguments):
        asked.append(function(*arguments) is first.kept["flow"][2])
        raise Asked

    def solver(model):
        @functools.wraps(real(model))
        def call(mesh, **options):
            raise Asked
        return call
    real = conjugate_heat3d._flow_solver
    monkeypatch.setattr(conjugate_heat3d.flow3d, "solve_noting_pressure", ended)
    monkeypatch.setattr(conjugate_heat3d, "_flow_solver", solver)
    store = _solve_store.Store()
    store.kept.update(first.kept)
    with _solve_store.using(store), pytest.raises(Asked):
        multiphysics.run(Document.from_dict(by_hand(busbar("1.3 mm"), material(name, key), text)), verbose=False)
    assert asked == ([] if again else [True])


@pytest.mark.parametrize("case", ["strip k", "strip E", "strip h"])
def test_m6_a_physics_that_is_wrongly_called_unreached_is_solved_again(case, monkeypatch, tmp_path):
    make, keys, unit, values = CASES[case]
    monkeypatch.setattr(multiphysics_sweep, "_reached", lambda tree, parameter: [])
    solved(sweep(make(), keys, unit, values), tmp_path / "sweep")
    for i, value in enumerate(values):
        alone = solved(by_hand(make(), keys, written(unit, value))).save(tmp_path / f"alone{i}")
        assert_same(tmp_path / "sweep" / f"point_{i:04d}", alone, models=False)


def _tree(**changed):
    tree = exposed(strip())
    tree["materials"]["strip"].update(changed)
    return tree


@pytest.mark.parametrize("tree, parameter, words", [
    (_tree(electrical_conductivity={"model": "linear_resistivity", "reference_conductivity": "1000 S/m"}),
     "materials.strip.electrical_conductivity", "is a model, not one scalar property"),
    (_tree(thermal_conductivity="physmat:Cu"), "materials.strip.thermal_conductivity", "is a library reference"),
    (_tree(thermal_conductivity=["2 W/(m K)", "3 W/(m K)"]), "materials.strip.thermal_conductivity", "is not a single quantity"),
    (_tree(youngs_modulus={"value": "10 GPa", "accept": {"W-X": "y"}}), "materials.strip.youngs_modulus", "is an annotated value"),
    (_tree(), "materials.strip", "is not a property of a material record"),
    (_tree(), "materials.nope.youngs_modulus", "names no value of this document's materials"),
    (_tree(mass_density="1 kg/m^3"), "materials.strip.mass_density", "is read by no physics of this document"),
    (heated_slab(), "materials.core.thermo_optic_coefficient", "which a sweep does not vary"),
    (_tree(), "physics.heat.convection.bottom", "is not one quantity"),
    (_tree(), "physics.heat.convection.bottom.emissivity", "is not one quantity"),
    (_tree(), "physics.heat.convection.top.heat_transfer_coefficient", "is not one quantity"),
])
def test_m7_what_is_not_one_value_says_why(tree, parameter, words):
    assert swept_quantity(tree, parameter) is None
    said = multiphysics_sweep._not_swept({**tree, "study": {"type": "single"}}, parameter)
    assert words in said
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(swept(tree, parameter, "K", [1, 2]))
    assert any(d.code == "E-CONTRACT" and d.path == "study.parameter" for d in caught.value.diagnostics) or any(
        d.severity == "error" and not d.path.startswith("study") for d in caught.value.diagnostics)


def test_the_quantity_of_a_material_and_of_an_exchange_is_told():
    tree = exposed(strip())
    assert swept_quantity(tree, "materials.strip.youngs_modulus") == ("10 GPa", "youngs_modulus")
    assert swept_quantity(tree, "physics.heat.radiation.bottom.emissivity") == (0.5, "emissivity")
    tree["materials"] = {"an alloy": tree["materials"]["strip"]}
    assert swept_quantity(tree, 'materials["an alloy"].youngs_modulus') == ("10 GPa", "youngs_modulus")


@pytest.mark.parametrize("physics", [[1], None, "x", {"heat": 1}, {"heat": {"type": 3}}, {"heat": {"type": "no.such"}}])
def test_a_material_of_a_document_of_the_wrong_shape_is_no_value_to_sweep(physics):
    assert swept_quantity({**strip(), "physics": physics}, "materials.strip.youngs_modulus") is None


def test_m8_two_workers_write_the_same_points_of_a_material(tmp_path):
    tree = sweep(strip(), material("strip", "thermal_conductivity"), "W/(m K)", (1, 2, 3))
    solved(tree, tmp_path / "one")
    multiphysics.run(Document.from_dict(tree), verbose=False, outdir=tmp_path / "two", workers=2)
    for i in range(3):
        assert_same(tmp_path / "one" / f"point_{i:04d}", tmp_path / "two" / f"point_{i:04d}")


# -- a component as a variable ---------------------------------------------------------------------

PULL = "physics.s.traction.right[0]"
DISPLACEMENT = "balance.maximum_displacement"
#: u / t of the free end, L (1 + nu)(1 - 2 nu)/(E (1 - nu)): 1 mm, 10 GPa, 0.25
PER_PASCAL = 1e-3 * 1.25 * 0.5 / (1e10 * 0.75)


def pulled(pull="2 MPa"):
    tree = strip()
    return {"openphysics": "0.3", "geometry": tree["geometry"], "mesh": tree["mesh"],
            "materials": {"strip": {k: tree["materials"]["strip"][k] for k in ("youngs_modulus", "poisson_ratio")}},
            "physics": {"s": {"type": "mechanics.elasticity2d", "plane": "strain",
                              "prescribed_displacement": tree["physics"]["structure"]["prescribed_displacement"],
                              "traction": {"right": [pull, "0 Pa"]}}}}


@pytest.fixture
def documents(monkeypatch):
    """Every tree that is read."""
    seen, real = [], Document.from_dict.__func__

    def read_(cls, tree, *arguments, **options):
        seen.append(copy.deepcopy(tree))
        return real(cls, tree, *arguments, **options)
    monkeypatch.setattr(Document, "from_dict", classmethod(read_))
    return seen


def _each_is_by_hand(seen):
    """Every document differs from the first in the component alone: with it written back, it is that one."""
    pulls = set()
    for tree in seen:
        pull = tree["physics"]["s"]["traction"]["right"][0]
        hand = pulled(pull)
        assert {k: tree[k] for k in hand} == hand
        pulls.add(pull)
    return pulls


def test_v1_v2_optimize_finds_the_pull_of_a_displacement(documents):
    result = optimize({"variables": [{"name": "t", "path": PULL, "lower": "1 MPa", "upper": "9 MPa"}],
                       "objective": {"result": DISPLACEMENT, "target": f"{5e6 * PER_PASCAL!r} m"}}, model=pulled())
    assert result.status == "converged"
    assert float(result.optimum["texts"]["t"].split()[0]) == pytest.approx(5, rel=1e-3)
    assert len(_each_is_by_hand(documents)) > 3


def test_v1_v3_uncertainty_carries_the_spread_of_the_pull(documents):
    result = uncertainty({"inputs": [{"name": "t", "path": PULL, "distribution": {"type": "normal", "mean": "2 MPa",
                                                                                  "std": "0.1 MPa"}}],
                          "outputs": [{"name": "u", "result": DISPLACEMENT}], "design": {"method": "latin_hypercube", "samples": 10, "replicates": 2, "seed": 1}},
                         model=pulled())
    assert len(_each_is_by_hand(documents)) >= 20             # two replicates of ten
    t = np.array([s["inputs"]["t"]["si"] for s in result.samples])
    u = np.array([s["outputs"]["u"] for s in result.samples])
    assert len(t) >= 20 and np.std(t) > 1e4
    assert u / t == pytest.approx(np.full(len(t), PER_PASCAL), rel=1e-8)
    assert np.std(u) / np.mean(u) == pytest.approx(np.std(t) / np.mean(t), rel=1e-8)


def test_v1_v4_fit_finds_the_pull_from_the_displacement(documents):
    result = fit({"parameters": [{"name": "t", "path": PULL, "lower": "1 MPa", "upper": "9 MPa"}],
                  "data": [{"name": "u", "result": DISPLACEMENT, "value": 5e6 * PER_PASCAL, "unit": "m", "sigma": 1e-10}]},
                 model=pulled())
    assert result.parameters[0]["value"] == pytest.approx(5, rel=1e-6)
    assert len(_each_is_by_hand(documents)) > 3


def _calls(paths, tree):
    """Each driver given these paths as its variables: ``(its error, the call)``."""
    bounds = [{"name": f"v{i}", "path": p, "lower": "1 MPa", "upper": "9 MPa"} for i, p in enumerate(paths)]
    spread = [{"name": f"v{i}", "path": p, "distribution": {"type": "uniform", "lower": "1 MPa", "upper": "9 MPa"}}
              for i, p in enumerate(paths)]
    rows = [{"name": f"u{i}", "result": DISPLACEMENT, "value": 1e-7, "unit": "m", "sigma": 1e-9} for i in range(3)]
    return [(OptimizationError, lambda: optimize({"variables": bounds, "objective": {"result": DISPLACEMENT}}, model=tree)),
            (UncertaintyError, lambda: uncertainty({"inputs": spread, "outputs": [{"name": "u", "result": DISPLACEMENT}],
                                                    "design": {"method": "latin_hypercube", "samples": 4, "replicates": 2, "seed": 1}}, model=tree)),
            (FitError, lambda: fit({"parameters": bounds, "data": rows}, model=tree))]


@pytest.mark.parametrize("path, words", [(PULL[:-3], r"is a vector, and a sweep varies one component"),
                                         (PULL[:-3] + "[2]", r"names no component of .*right\[0\] to \[1\]")])
def test_v5_a_vector_and_a_component_it_does_not_have_are_refused_with_the_path_to_write(path, words):
    for error, call in _calls([path], pulled()):
        with pytest.raises(error, match=words) as caught:
            call()
        assert caught.value.spec_path.endswith("[0].path")


def test_v5_a_vector_with_its_accept_is_refused_with_the_form_to_write():
    tree = pulled()
    tree["physics"]["s"]["traction"]["right"] = {"value": ["2 MPa", "0 Pa"], "accept": {"W-MAGNITUDE": "small"}}
    for error, call in _calls([PULL], tree):
        with pytest.raises(error, match="write the vector alone there"):
            call()


def test_v6_one_component_under_two_spellings_is_one_value():
    for error, call in _calls([PULL, 'physics.s.traction["right"][0]'], pulled()):
        with pytest.raises(error, match="the same value of the model") as caught:
            call()
        assert caught.value.spec_path == caught.value.spec_path.split("[")[0] + "[1].path"


def test_v6_a_named_component_and_a_convection_are_one_value_however_they_are_written():
    from simcase.optimization import _variables
    tree = exposed(strip())
    for unit, paths in (("um", ("physics.structure.prescribed_displacement.left.x",
                                'physics.structure.prescribed_displacement["left"]["x"]')),
                        ("W/(m^2 K)", ("physics.heat.convection.bottom.heat_transfer_coefficient",
                                       'physics.heat.convection["bottom"].heat_transfer_coefficient'))):
        for second in paths:
            entries = [{"name": f"v{i}", "path": p, "lower": f"0 {unit}", "upper": f"90 {unit}"}
                       for i, p in enumerate((paths[0], second))]
            with pytest.raises(OptimizationError, match="the same value of the model") as caught:
                _variables({"variables": entries}, tree)
            assert caught.value.spec_path == "variables[1].path"


def test_two_components_of_one_vector_are_two_inputs():
    spread = {"type": "uniform", "lower": "1 MPa", "upper": "2 MPa"}
    result = uncertainty({"inputs": [{"name": "x", "path": PULL, "distribution": spread},
                                     {"name": "y", "path": PULL[:-3] + "[1]", "distribution": {**spread, "lower": "0 MPa"}}],
                          "outputs": [{"name": "u", "result": DISPLACEMENT}],
                          "design": {"method": "latin_hypercube", "samples": 4, "replicates": 2, "seed": 1}}, model=pulled())
    for sample in result.samples[:3]:
        hand = pulled(sample["inputs"]["x"]["text"])
        hand["physics"]["s"]["traction"]["right"][1] = sample["inputs"]["y"]["text"]
        assert run(Document.from_dict(hand), verbose=False).summary()["balance"]["maximum_displacement"]["value"] == (
            sample["outputs"]["u"])


def test_two_components_of_one_vector_are_two_values(documents):
    result = fit({"parameters": [{"name": "x", "path": PULL, "lower": "1 MPa", "upper": "9 MPa"},
                                 {"name": "nu", "path": "materials.strip.poisson_ratio", "lower": 0.2, "upper": 0.3}],
                  "data": [{"name": "u", "result": DISPLACEMENT, "value": 5e6 * PER_PASCAL, "unit": "m", "sigma": 1e-10},
                           {"name": "s", "result": "balance.maximum_stress", "value": 5e6, "unit": "Pa", "sigma": 1e3}]},
                 model=pulled())
    assert result.parameters[0]["value"] == pytest.approx(5, rel=1e-6)
    tree = sweep_point(sweep_point(pulled(), PULL, "3 MPa"), PULL[:-3] + "[1]", "1 MPa")
    assert tree["physics"]["s"]["traction"]["right"] == ["3 MPa", "1 MPa"]


def test_an_exchange_is_a_variable_of_the_drivers_too():
    """One path rule serves ``sweep_point`` and the three drivers."""
    from simcase.optimization import _variables
    from simcase.parameter_fit import _parameters
    from simcase.uncertainty_analysis import _resolve
    tree = exposed(strip())
    path = "physics.heat.convection.bottom.heat_transfer_coefficient"
    entry = {"name": "h", "path": path, "lower": "1 W/(m^2 K)", "upper": "90 W/(m^2 K)"}
    assert _variables({"variables": [entry]}, tree)[0].quantity == "heat_transfer_coefficient"
    assert _parameters({"parameters": [entry]}, tree)[0].quantity == "heat_transfer_coefficient"
    assert _resolve(tree, path, "inputs[0].path")[1] == "heat_transfer_coefficient"
    assert sweep_point(tree, path, "60 W/(m^2 K)", check=False)["physics"]["heat"]["convection"]["bottom"][
        "heat_transfer_coefficient"] == "60 W/(m^2 K)"
