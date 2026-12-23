# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Runs of the 3D heat kinds that must end in a coded refusal.

Part 1: run() of thermal.steady3d, thermal.transient3d and joule.steady3d applies mesh.element_count_limit
on the extrude route before extruding, with the refusal build_thermal3d_mesh gives (E-MESH-ESTIMATE at
mesh.element_count_limit). Before, run() extruded and solved whatever the count.

Part 2: a ValueError from the galerkin solve becomes a DocumentError at physics.<name>, our words first and
galerkin's sentence after them, as galerkin gives it. A sentence is E-DOMAIN only when a test here reaches it
through the real solver, so a reworded sentence fails here instead of silently changing class:

    galerkin's sentence                                              class     reached by
    electrical_conductivity[<region>] must be a finite positive number  E-DOMAIN  joule, sigma 0 S/m
    electric solution or Joule power exceeds floating-point range    E-DOMAIN  joule, V 1e300 V
    heat solve failed the normalized heat balance tolerance          E-DOMAIN  steady, k 1e-300 W/(m K)
    electric solve failed discrete power balance                     E-DOMAIN  joule, sigma 1e-22 S/m in a layer
    <condition> on '<name>' lies entirely on prescribed-temperature nodes (every face fully prescribed),
    so it changes no temperature; it needs a face with at least one node that is not fixed
                                                                     E-CONTRACT  one-cell bar
    any other sentence (among them nonfinite heat solution or residual; singular or ill-conditioned
    constrained heat system; singular electric system; time interval produces a nonfinite heat matrix;
    nonfinite heat load on interval <i>; nonfinite transient heat solution on interval <i>; must be a
    finite scalar > 0; must contain finite real numbers; transient heat solve failed the free residual
    tolerance on interval <i>, which no test reaches since galerkin floors that test's scale (the
    1e-300 W/m^3 source that reached it now runs); the other "exceeds floating-point range" and
    "failed ... tolerance" sentences)                               E-CONTRACT  not reached

Before, a plain ValueError "physics.<name> (<kind>): <solver sentence>" left run(). With two fixed potentials,
joule.steady3d leaves resistance out where it is undefined (equal potentials; no current, as between two
bodies that do not touch); before, balance() divided by a zero current.
"""
import copy
import json

import numpy as np
import pytest

import simcase
from shared_meshes import shared_meshes  # noqa: F401  (the tests read refusals and results, not meshes)
from simcase import Document, DocumentError, GeometryError, build_thermal3d_mesh, run

import test_joule_steady3d as kj
import test_thermal_steady3d as ks
import test_thermal_transient3d as kt

DOCS = {"thermal.steady3d": lambda: ks.e1(0.8), "thermal.transient3d": lambda: kt.e1(0.8),
        "joule.steady3d": lambda: kj.layered(0.8)}


def _count(data):
    import simcase.thermal3d as t3
    from simcase.geometry_document import _pick, parse
    model = parse(data)
    comp = _pick(model, None)
    return t3.extrude_count(model, comp, t3._element_size(data, comp))["tetrahedra"]


@pytest.mark.parametrize("kind", list(DOCS))
def test_run_applies_the_count_limit_on_the_extrude_route_before_extruding(kind, monkeypatch):
    import meshine
    data = DOCS[kind]()
    n = _count(data)
    assert 1000 < n < 20000                                  # a small document
    data["mesh"]["element_count_limit"] = n - 1
    with pytest.raises(GeometryError) as built:
        build_thermal3d_mesh(copy.deepcopy(data))
    calls = []
    real = meshine.extrude

    def counted(*args, **kwargs):
        calls.append(1)
        return real(*args, **kwargs)
    monkeypatch.setattr(meshine, "extrude", counted)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert calls == []
    assert (err.value.code, err.value.path) == ("E-MESH-ESTIMATE", "mesh.element_count_limit")
    assert str(err.value) == str(built.value)
    # the same code, path and sentence; run() raises the kind's DocumentError, the builder its GeometryError
    assert type(err.value) is DocumentError and type(built.value) is GeometryError


def test_a_fine_mesh_with_a_small_limit_is_refused_before_extruding(monkeypatch):
    """The document that ran until memory ran out: element_size 0.1 mm (2,457,600 tetrahedra) and a limit
    of 1000. Refused after the footprint mesh, before any extrusion or solve: the extruder is replaced by a
    stand-in that fails the test, so a regression fails at once instead of building the mesh."""
    import meshine

    def refuse(*args, **kwargs):
        pytest.fail("the extruder was called for a document above its element count limit")
    monkeypatch.setattr(meshine, "extrude", refuse)
    data = ks.e1(0.8)
    data["physics"]["heat"]["prescribed_temperature"] = {"z0": "300 K", "z1": "301 K"}
    data["mesh"] = {"element_size": "0.1 mm", "element_count_limit": 1000}
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert (err.value.code, err.value.path) == ("E-MESH-ESTIMATE", "mesh.element_count_limit")
    assert "2,457,600 tetrahedra on the extrude route" in str(err.value)


@pytest.mark.parametrize("kind", list(DOCS))
@pytest.mark.parametrize("size", ["1e-300 m", "4e-13 m"])
def test_an_element_size_below_a_picometre_is_refused_as_the_mesh_builder_refuses_it(kind, size, monkeypatch):
    """Sizes are kept in whole picometres; one that rounds to 0 is refused by the size check the mesh routes
    share (E-DOMAIN, "must be positive"), before the footprint mesh. Before, the footprint mesher ran into its
    point limit (a bare MeshSizeLimitError)."""
    import meshine
    monkeypatch.setattr(meshine, "extrude", lambda *a, **k: pytest.fail("the extruder was called"))
    data = DOCS[kind]()
    data["mesh"]["element_size"] = size
    with pytest.raises(GeometryError) as built:
        build_thermal3d_mesh(copy.deepcopy(data))
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert (err.value.code, err.value.path) == ("E-DOMAIN", "mesh.element_size")
    assert str(err.value) == str(built.value) == "mesh.element_size: must be positive"


@pytest.mark.parametrize("kind", list(DOCS))
def test_an_element_count_limit_of_0_is_refused_as_the_mesh_builder_refuses_it(kind):
    """The reader accepts 0 (it refuses a negative limit); the check the mesh routes share takes a positive
    integer only. Before, run() on the extrude route ignored the limit and solved (7,680 tetrahedra)."""
    data = DOCS[kind]()
    data["mesh"]["element_count_limit"] = 0
    Document.from_dict(copy.deepcopy(data))                    # the reader accepts it
    with pytest.raises(GeometryError) as built:
        build_thermal3d_mesh(copy.deepcopy(data))
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert (err.value.code, err.value.path) == ("E-VALUE-FORM", "mesh.element_count_limit")
    assert str(err.value) == str(built.value) == "mesh.element_count_limit: a positive integer"


# ----------------------------------------------------------------------------- part 2: solver refusals

POSITIVE = ("needs a finite positive value here", "check the material values")
RANGE = ("goes beyond the floating-point range with these values",
         "check the material and boundary values for very large or very small numbers")
BALANCE = ("does not balance within its tolerance with these values",
           "check the material and boundary values for numbers far apart in size")


def _steady_card(k_si):
    data = json.loads(kt.CARD.read_text(encoding="utf-8"))
    data["materials"]["Si"]["thermal_conductivity"] = k_si
    return data


def _transient_card(q):
    data = kt.card(times=(0, 1e-4, 2e-3))
    data["physics"]["heat"]["heat_source_density"] = {"Si (top)": q}
    return data


def _joule_card(**edit):
    data = kj.card2()
    if "v_z0" in edit:
        data["physics"]["joule"]["prescribed_electric_potential"]["z0"] = edit["v_z0"]
    if "sigma_slab" in edit:
        data["materials"]["slab"]["electrical_conductivity"] = edit["sigma_slab"]
    return data


# (document, physics name, kind, our words, the solver's sentence): one row per E-DOMAIN sentence, through the
# real solver. The finite-positive sentence names the solver's region ('background' on card 2, whose material is
# "slab"), so it is matched by pattern, not pinned.
DOMAIN = {
    "steady k=1e-300, balance tolerance": (
        lambda: _steady_card("1e-300 W/(m K)"), "heat", "thermal.steady3d", BALANCE,
        r"heat solve failed the normalized heat balance tolerance"),
    "joule V=1e300, floating-point range": (
        lambda: _joule_card(v_z0="1e300 V"), "joule", "joule.steady3d", RANGE,
        r"electric solution or Joule power exceeds floating-point range"),
    "joule sigma=1e-22 in the middle layer, power balance": (
        lambda: kj.layered(0.8, materials={"core": {"electrical_conductivity": "1e-22 S/m",
                                                    "thermal_conductivity": "1 W/(m K)"}}),
        "joule", "joule.steady3d", BALANCE, r"electric solve failed discrete power balance"),
    "joule sigma=0, finite positive": (
        lambda: _joule_card(sigma_slab="0 S/m"), "joule", "joule.steady3d", POSITIVE,
        r"electrical_conductivity\['[^']+'\] must be a finite positive number"),
}


def test_a_source_of_1e_300_w_per_m3_runs_to_the_end():
    """The transient card with a 1e-300 W/m^3 source, which galerkin used to refuse on interval 0 (its free
    residual test compared subnormal rounding with 1e-10 of a subnormal scale), runs every interval and
    its temperatures are finite."""
    result = run(Document.from_dict(_transient_card("1e-300 W/m^3")), verbose=False)
    s = result.solution
    assert len(s.time) == 3 and np.all(np.isfinite(s.temperature))


@pytest.mark.parametrize("case", list(DOMAIN))
def test_a_solver_sentence_a_test_reaches_is_e_domain_in_the_words_of_its_class(case):
    import re
    make, name, kind, (what, advice), pattern = DOMAIN[case]
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(make()), verbose=False)
    cause = err.value.__cause__
    assert type(cause) is ValueError and re.fullmatch(pattern, str(cause)), str(cause)
    assert (err.value.code, err.value.path) == ("E-DOMAIN", f"physics.{name}")
    assert str(err.value) == f"the {kind} solve {what} ({cause}); {advice}."


FLUX = "1e4 W/m^2"
CONVECTION = {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}


def _transient_corner():
    """Card 1 fixed on x0 and y0: one corner triangle of z1 has its three nodes on those faces."""
    return kt.card(physics={"type": "thermal.transient3d", "initial_temperature": "300 K",
                            "prescribed_temperature": {"x0": "300 K", "y0": "300 K"}, "inward_heat_flux": {"z1": FLUX}})


def _joule_corner():
    """Three layers fixed on left and bottom: a corner triangle of z1 has its three nodes on those faces."""
    return kj.layered(physics={"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
                               "prescribed_temperature": {"left": "300 K", "bottom": "300 K"},
                               "inward_heat_flux": {"z1": FLUX}})


def _transient_one_cell_bar():
    """A bar one cell long, fixed at both ends: every node of the side faces is fixed."""
    data = kt._bar(0.25)
    data["study"] = kt._times([0, 1])
    physics = data["physics"]["heat"]
    physics.pop("heat_source_window")
    physics["inward_heat_flux"] = {"left": FLUX}
    return data


def _joule_one_cell_bar():
    data = kj.bar(0.25)
    physics = data["physics"]["joule"]
    physics["prescribed_temperature"] = {"z0": "300 K", "z1": "300 K"}
    physics["convection"] = {"left": copy.deepcopy(CONVECTION)}
    return data


# inputs no matched class covers: E-CONTRACT, the solver's sentence as it gives it
CONTRACT = {
    "transient one-cell bar": (_transient_one_cell_bar, "heat", "thermal.transient3d",
                               "inward_heat_flux on 'left' lies entirely on prescribed-temperature nodes (every face fully prescribed), so it changes no temperature; it needs a face with at least one node that is not fixed"),
    "joule one-cell bar": (_joule_one_cell_bar, "joule", "joule.steady3d",
                           "convection on 'left' lies entirely on prescribed-temperature nodes (every face fully prescribed), so it changes no temperature; it needs a face with at least one node that is not fixed"),
}


def test_a_flux_face_with_a_corner_triangle_runs():
    """A flux on z1 whose corner triangle has its three nodes on the fixed x0 and y0 (thermal.transient3d)
    or left and bottom (joule.steady3d): galerkin assembles that triangle into the reactions, so both runs
    end with the flux's heat q A entering through z1 and the conservation residual within its gate."""
    transient = run(Document.from_dict(_transient_corner()), verbose=False).summary()
    entering = -np.asarray(transient["outward_heat_rate_by_boundary"]["z1"]["values"])
    area = 200e-6 * 200e-6                                                    # card 1's z1, m^2
    assert entering.min() > 0
    assert abs(entering - 1e4 * area).max() <= 1e-10 * 1e4 * area
    assert max(transient["relative_conservation_residual"]["values"]) <= 1e-10
    joule = run(Document.from_dict(_joule_corner()), verbose=False).summary()["balance"]
    assert joule["applied_heat_rate"]["value"] > 0                            # the flux on z1, the one applied rate
    assert joule["relative_conservation_residual"]["value"] <= 1e-10


@pytest.mark.parametrize("case", list(CONTRACT))
def test_a_solver_refusal_no_class_matches_is_e_contract_at_the_physics(case):
    make, name, kind, solver = CONTRACT[case]
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(make()), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", f"physics.{name}")
    assert str(err.value) == f"physics.{name}: the {kind} solve cannot use these inputs ({solver})."
    assert type(err.value.__cause__) is ValueError and str(err.value.__cause__) == solver


@pytest.mark.parametrize("sentence, code", [
    ("electrical_conductivity['core'] must be a finite positive number", "E-DOMAIN"),
    ("electric solution or Joule power exceeds floating-point range", "E-DOMAIN"),
    ("heat solve failed the normalized heat balance tolerance", "E-DOMAIN"),
    ("electric solve failed discrete power balance", "E-DOMAIN"),
    ("assembled heat system exceeds floating-point range", "E-CONTRACT"),         # not reached by a test
    ("heat solve failed the normalized free residual tolerance", "E-CONTRACT"),
    ("transient heat solve failed the free residual tolerance on interval 12", "E-CONTRACT"),
    ("nonfinite heat solution or residual", "E-CONTRACT"),
    ("thermal_conductivity['core'] must be a finite positive number", "E-CONTRACT"),
    ("x: electric solve failed discrete power balance", "E-CONTRACT"),           # the whole sentence must match
    ("anything else", "E-CONTRACT"),
])
def test_solver_refusal_codes_by_the_solver_sentence(sentence, code):
    from simcase.thermal3d import solver_refusal
    refusal = solver_refusal("p", "thermal.steady3d", ValueError(sentence))
    assert isinstance(refusal, DocumentError) and (refusal.code, refusal.path) == (code, "physics.p")


@pytest.mark.parametrize("potential", ["0 V", "1 V"])
def test_two_equal_fixed_potentials_return_a_result_without_a_resistance(potential):
    data = _joule_card()
    data["physics"]["joule"]["prescribed_electric_potential"] = {"z0": potential, "z1": potential}
    result = run(Document.from_dict(data), verbose=False)
    balance = result.balance()
    assert "resistance" not in balance and balance["potential_difference"] == 0.0
    assert set(balance["inward_current"]) == {"z0", "z1"}
    assert "resistance" not in json.dumps(result.summary(), default=str)


def test_two_bodies_that_do_not_touch_return_an_open_circuit_without_a_resistance():
    """Three layers (h 0.8 mm) with the middle one void: z0 and z1 are on two bodies that do not touch. No current
    flows, so there is no resistance; before, balance() divided by the zero current (ZeroDivisionError)."""
    data = kj.layered(0.8, physics={"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
                                    "prescribed_temperature": {"z0": "300 K", "z1": "300 K"}})
    data["geometry"]["components"]["pkg"]["features"][0]["layers"][1]["material"] = None
    balance = run(Document.from_dict(data), verbose=False).balance()
    assert balance["inward_current"] == {"z0": 0.0, "z1": 0.0}
    assert balance["potential_difference"] == 1.0 and "resistance" not in balance


def test_equal_potentials_give_no_resistance_even_with_a_rounding_current():
    """The solve gives exactly 0 A for equal potentials on every document tried; a current at rounding level must
    not turn into a resistance of 0 ohm either. The solved result's currents are replaced by +-1e-18 A."""
    data = _joule_card()
    data["physics"]["joule"]["prescribed_electric_potential"] = {"z0": "1 V", "z1": "1 V"}
    result = run(Document.from_dict(data), verbose=False)
    solved = result.electric

    class Rounding:
        inward_current = {"z0": 1e-18, "z1": -1e-18}

        def __getattr__(self, key):
            return getattr(solved, key)
    result.electric = Rounding()
    balance = result.balance()
    assert balance["inward_current"] == {"z0": 1e-18, "z1": -1e-18}
    assert balance["potential_difference"] == 0.0 and "resistance" not in balance
