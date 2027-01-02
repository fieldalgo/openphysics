# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the mesh alone decides is refused before a multiphysics run solves anything (multiphysics_document.md): the size of a
structure that comes after minutes of flow, and supports, potentials and temperatures that leave a body loose. The refusal is the one that
the entry's own turn gives, and nothing is meshed twice for it."""
import copy
import warnings

import pytest

import test_multiphysics_chain3d as chain3d
import test_multiphysics_cooled_solid2d as cooled2d
import test_multiphysics_cooled_solid3d as cooled
import test_multiphysics_transient_chain3d as pulse
from simcase import Document, DocumentError, conjugate_heat2d, conjugate_heat3d, mechanics3d, multiphysics, run, thermal3d, thermal_transient3d


@pytest.fixture
def nothing_solved(monkeypatch):
    """Every solver of the chains fails the test."""
    import galerkin.electric3d
    import galerkin.thermal3d
    import galerkin.thermoelasticity3d
    import galerkin.transient_heat3d

    def solving(*_args, **_kwargs):
        pytest.fail("something was solved before the refusal")
    for where, name in ((conjugate_heat3d, "solve_flow"), (conjugate_heat3d, "_solve_heat"), (conjugate_heat2d, "solve_flow"),
                        (galerkin.electric3d, "solve_steady_electric_3d"), (galerkin.thermal3d, "solve_steady_heat_3d"),
                        (galerkin.transient_heat3d, "solve_transient_heat_3d"), (galerkin.thermoelasticity3d, "solve_thermoelasticity_3d")):
        monkeypatch.setattr(where, name, solving)


def refused(document):
    """``(code, path, words)`` of the refusal of a run."""
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(copy.deepcopy(document)), verbose=False)
    return err.value.code, err.value.path, str(err.value)


def flow_then_structure(order=1, **structure):
    document = cooled.stacked("extrude", cooled.PLATE, cooled.STILL, cooled.FIVE, 1.0)
    document["physics"]["structure"].update(element_order=order, **structure)
    return document


def own_words(order):
    """The refusal that the structure's own turn gives: the run without the look ahead."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(multiphysics, "_look_ahead", lambda *_args: {})
        return refused(flow_then_structure(order))


@pytest.mark.parametrize("order, limit", [(1, "MAXIMUM_UNKNOWNS"), (2, "MAXIMUM_UNKNOWNS_P2")])
def test_a_structure_over_its_size_is_refused_before_the_flow_in_the_same_words(order, limit, monkeypatch, request):
    monkeypatch.setattr(mechanics3d, limit, 100)
    late = own_words(order)
    request.getfixturevalue("nothing_solved")
    assert refused(flow_then_structure(order)) == late
    assert late[:2] == ("E-MESH-COUNT", "mesh.element_size") and "the limit is 100" in late[2]


def test_so_is_one_behind_a_loop_in_a_sweep_and_in_time(nothing_solved, monkeypatch):
    monkeypatch.setattr(mechanics3d, "MAXIMUM_UNKNOWNS", 10)
    from simcase import examples
    loop = examples.document("multiphysics_cooled_busbar_feedback3d")
    assert any(p["type"] == "mechanics.thermoelastic3d" for p in loop["physics"].values()) and loop["study"]["loops"]
    assert refused(loop)[:2] == ("E-MESH-COUNT", "mesh.element_size")
    assert refused(pulse.small(supports=dict.fromkeys(("left", "bottom", "z0"), "roller")))[:2] == ("E-MESH-COUNT", "mesh.element_size")
    sweep = flow_then_structure()
    sweep["study"] = {"type": "sweep", "parameter": "materials.metal.youngs_modulus", "values": {"unit": "GPa", "values": [100, 110]}}
    result = run(Document.from_dict(sweep), verbose=False)
    assert [(p["status"], p["code"]) for p in result.points] == [("refused", "E-MESH-COUNT")] * 2


def two_bars(**without):
    """A current heats two bars that do not touch; ``without`` leaves one out of the ends that an entry holds."""
    size = {"ymin": 0, "ymax": 1, "zmin": 0, "zmax": 4}
    ends = lambda entry, a, b: {f"{bar}.{end}": value for bar in ("one", "two") if bar != without.get(entry)
                                for end, value in (("z0", a), ("z1", b))}                                            # noqa: E731
    return {"openphysics": chain3d.ENVELOPE, "name": "Two bars", "mesh": {"element_size": "1 mm"},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": None}, "domain": {"xmin": 0, "xmax": 3, **size},
                "features": [{"name": name, "type": "box", "material": "bar", "xmin": x, "xmax": x + 1, **size}
                             for name, x in (("one", 0), ("two", 2))]}}},
            "materials": {"bar": {"thermal_conductivity": "10 W/(m K)", "electrical_conductivity": "1e5 S/m"}},
            "physics": {"dc": {"type": "electric.steady3d", "prescribed_electric_potential": ends("dc", "0.01 V", "0 V")},
                        "heat": {"type": "thermal.steady3d", "prescribed_temperature": ends("heat", "300 K", "300 K")}},
            "couplings": {"heating": {"from": "dc.joule_power_density", "to": "heat.heat_source_density", "transfer": "same_mesh"}}}


def test_a_body_without_a_temperature_behind_the_current(nothing_solved):
    code, path, words = refused(two_bars(heat="two"))
    assert (code, path) == ("E-CONTRACT", "physics.heat.prescribed_temperature") and "separate body with no fixed temperature" in words


def test_a_body_without_a_potential_behind_the_heat(nothing_solved):
    document = two_bars(dc="two")
    document["couplings"] = {"warming": {"from": "heat.temperature", "to": "dc.temperature", "transfer": "same_mesh"}}
    document["materials"]["bar"]["electrical_conductivity"] = chain3d.MODEL
    code, path, words = refused(document)
    assert path == "physics.dc.prescribed_electric_potential" and "has no fixed potential" in words


def test_the_flow_and_the_heat_that_a_current_comes_before(nothing_solved, monkeypatch):
    from simcase import flow3d
    from test_multiphysics_current_cooled3d import plate
    monkeypatch.setattr(thermal_transient3d, "MAXIMUM_VALUES", 10)
    assert refused(pulse.small())[:2] == ("E-MESH-ESTIMATE", "study.time")

    def too_large(*_args):
        raise DocumentError("too large", path="mesh.element_size", code="E-MESH-COUNT")
    monkeypatch.setattr(flow3d, "check_size", too_large)
    assert refused(plate())[2] == "too large"


def test_supports_that_leave_the_structure_loose(nothing_solved):
    loose = flow_then_structure()
    (side, kind), *_ = loose["physics"]["structure"]["supports"].items()
    loose["physics"]["structure"]["supports"] = {side: kind}
    code, path, words = refused(loose)
    assert path.startswith("physics.structure.supports") and "rigid" in words or "move" in words, words
    plane = cooled2d.stacked([*cooled2d.PLATE, ("lid", 1, "metal")], cooled2d.STILL, {"bottom": {"x": "0 m", "y": "0 m"}}, 1.0)
    with pytest.raises((DocumentError, ValueError), match="rigid"):
        run(Document.from_dict(plane), verbose=False)


def test_one_mesh_an_entry_and_every_warning_once(monkeypatch):
    """The entry that was looked at ahead is solved on the mesh it was looked at on; what its mesher warned of is told in its turn, and
    what the look itself raises is not told twice."""
    meshed, build, before = [], thermal3d.build, mechanics3d.check_size

    def building(view):
        warnings.warn("the mesher of this test", UserWarning, stacklevel=1)
        meshed.append(view.sole_physics()[0])
        return build(view)

    def checking(*args, **kwargs):
        warnings.warn("the size of this test", UserWarning, stacklevel=1)
        return before(*args, **kwargs)
    monkeypatch.setattr(thermal3d, "build", building)
    monkeypatch.setattr(mechanics3d, "check_size", checking)
    events = []
    with warnings.catch_warnings(record=True) as heard:
        warnings.simplefilter("always")
        result = multiphysics.run(Document.from_dict(two_bars()), verbose=False, on_event=lambda e: events.append((e["event"], e["physics"])))
        chained = run(Document.from_dict(chain3d.chain()), verbose=False)
    assert events == [("physics_preparing", "dc"), ("physics_preparing", "heat")] + [(what, name) for name in ("dc", "heat") for what in ("physics_started", "physics_finished")]
    assert meshed == ["dc", "heat", "dc", "heat", "structure"]
    told = [d for d in chained.doc.diagnostics if "of this test" in d.message]
    assert sorted((d.path, d.message) for d in told) == [
        ("physics.dc", "UserWarning: the mesher of this test"), ("physics.heat", "UserWarning: the mesher of this test"),
        ("physics.structure", "UserWarning: the mesher of this test"), ("physics.structure", "UserWarning: the size of this test")]
    assert sum(str(w.message) == "the size of this test" for w in heard) == 1
    assert result.timings["heat"] > 0


def test_a_refusal_keeps_what_was_warned_before_it(monkeypatch):
    def checking(*_args, **_kwargs):
        warnings.warn("the size of this test", UserWarning, stacklevel=1)
        raise DocumentError("too large", path="mesh.element_size", code="E-MESH-COUNT")
    monkeypatch.setattr(mechanics3d, "check_size", checking)
    document = Document.from_dict(flow_then_structure())
    events = []
    with pytest.warns(UserWarning, match="the size of this test"), pytest.raises(DocumentError, match="too large"):
        multiphysics.run(document, verbose=False, on_event=events.append)
    assert events == [{"event": f"physics_{what}", "physics": "structure"} for what in ("preparing", "started")]                     # which entry it is, as in its turn
    assert any("the size of this test" in d.message for d in document.views["structure"].diagnostics)


def test_an_entry_that_a_sweep_uses_again_is_not_looked_at_again(monkeypatch):
    """The voltage of the second of two currents reaches neither the first current nor the heat that takes it."""
    document = two_bars()
    document["physics"]["other"] = copy.deepcopy(document["physics"]["dc"])
    document["study"] = {"type": "sweep", "parameter": 'physics.other.prescribed_electric_potential["one.z0"]',
                         "values": {"unit": "V", "values": [0.01, 0.02]}}
    looked, real = [], thermal3d._checked_inputs
    monkeypatch.setattr(thermal3d, "_checked_inputs", lambda *a, **k: looked.append(1) or real(*a, **k))
    result = run(Document.from_dict(document), verbose=False)
    assert [p["reused"] for p in result.points] == [[], ["dc", "heat"]] and len(looked) == 2          # ahead and in its turn, once
