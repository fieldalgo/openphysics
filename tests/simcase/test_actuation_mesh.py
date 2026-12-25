# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-ACTUATION-MESH``: a limit voltage of ``em.electrostatic_actuation2d`` that a coarse mesh puts too high."""
import copy
from types import SimpleNamespace

import numpy as np
import pytest

import galerkin.electrostatic_actuation as engine
import simcase
from simcase import actuation_mesh
from simcase.examples import EXAMPLES
from simcase.schema import Document


def beam(length, thickness, gap, size):
    """The shipped clamped beam over the whole electrode, in other sizes (um)."""
    d = copy.deepcopy(EXAMPLES["em_actuated_beam"])
    part = d["geometry"]["components"]["switch"]
    part["domain"].update(xmax=length, ymax=gap + thickness)
    part["features"][0].update(y=gap, w=length, h=thickness)
    d["physics"]["actuator"].pop("prescribed_electric_potential")
    d["mesh"] = {"element_size": f"{size} um"}
    return d


def run(document):
    r = simcase.run(Document.from_dict(document), verbose=False)
    return r, [d.message for d in r.doc.diagnostics if d.code == actuation_mesh.CODE]


@pytest.fixture(scope="module")
def coarse():
    return run(beam(4.9, 0.49, 0.52, 1.2))


def test_one_element_through_a_beam_is_told_and_the_answer_is_kept(coarse):
    r, said = coarse
    assert r.solid_element_layers <= 2 and len(said) == 1
    limit = r.usable_limit
    assert f"the limit is {limit:.6g} V on it" in said[0] and "on the unsafe side" in said[0]
    finer = float(said[0].split(" on it, and ")[1].split(" V")[0])
    model, arguments, _ = simcase.em_electrostatic_actuation2d.solver_arguments(
        r.doc, actuation_mesh.split(r.mesh), r.region_materials)
    again = engine.electrostatic_actuation_path_2d(model, maximum_travel=0.45, **arguments)
    assert finer == pytest.approx(again.stability_limit_electric_potential, rel=1e-5)
    assert finer < limit/(1 + actuation_mesh.LIMIT)
    assert ("There short waves set it" in said[0]) == (again.stability_limit_reason == "short_waves")


def test_a_slender_beam_with_two_layers_is_compared_and_quiet(monkeypatch):
    calls = []
    follow = engine.electrostatic_actuation_path_2d
    monkeypatch.setattr(engine, "electrostatic_actuation_path_2d", lambda *a, **k: calls.append(1) or follow(*a, **k))
    r, said = run(beam(16, 1, 0.5, 0.7))
    assert r.solid_element_layers == 2 and calls and not said


def test_the_split_mesh_is_the_same_shape(coarse):
    mesh = coarse[0].mesh
    finer = actuation_mesh.split(mesh)

    def areas(m):
        a, b, c = np.moveaxis(m.nodes[m.triangles], 1, 0)
        return ((b - a)[:, 0]*(c - a)[:, 1] - (b - a)[:, 1]*(c - a)[:, 0])/2
    assert areas(finer) == pytest.approx(np.tile(areas(mesh)/4, 4), rel=1e-9)
    assert len(np.unique(np.round(finer.nodes/1e-12), axis=0)) == len(finer.nodes)          # no side was cut twice
    assert (finer.regions == np.tile(mesh.regions, 4)).all()
    for tag, edges in mesh.boundary_edges.items():
        halves = np.asarray(finer.boundary_edges[tag])
        assert len(halves) == 2*len(edges) and set(halves.ravel()) == set(finer.boundary[tag])
        half = np.linalg.norm(np.diff(finer.nodes[halves], axis=1), axis=2).ravel()
        whole = np.linalg.norm(np.diff(mesh.nodes[np.asarray(edges)], axis=1), axis=2).ravel()
        assert half == pytest.approx(np.tile(whole/2, 2), rel=1e-9)


@pytest.mark.parametrize("first, second, told", [
    (100.0, 100/1.014, False), (100.0, 100/1.016, True), (100.0, 120.0, False),     # only a limit that is too high is unsafe
    (None, 90.0, True), (100.0, None, False), (None, None, False)])
def test_what_is_told(coarse, monkeypatch, first, second, told):
    r = coarse[0]
    for stops in (False, True):
        doc = Document.from_dict(beam(4.9, 0.49, 0.52, 1.2))
        doc.validate()
        found = SimpleNamespace(stability_limit_electric_potential=second, stability_limit_reason="pull_in")

        def follow(*a, stops=stops, found=found, **k):
            if stops:
                raise engine.ActuationConvergenceError("stopped", found)
            return found
        monkeypatch.setattr(engine, "electrostatic_actuation_path_2d", follow)
        actuation_mesh.flag(SimpleNamespace(doc=doc, mesh=r.mesh, region_materials=r.region_materials, usable_limit=first,
                                            solid_element_layers=1, curve=r.curve), 0.45)
        said = [d.message for d in doc.diagnostics if d.code == actuation_mesh.CODE]
        assert len(said) == told
        if told and first is None:
            assert "no limit was found up to maximum_travel on it, and 90 V with every element split" in said[0]


def test_which_meshes_are_compared(monkeypatch):
    held = [np.zeros((2, 2))]
    monkeypatch.setattr(actuation_mesh, "held_corners", lambda _result: (held[0], 1.0))

    def of(layers, reason, nodes):
        return actuation_mesh.wanted(SimpleNamespace(solid_element_layers=layers, mesh=SimpleNamespace(nodes=range(nodes)),
                                                     curve=SimpleNamespace(stability_limit_reason=reason)))
    assert of(2, "pull_in", 10**6) == "all" and of(3, "pull_in", 100) is None
    assert of(4, "short_waves", 250) == "all" and of(4, "short_waves", 251) == "corners"
    held[0] = np.zeros((0, 2))                                          # a layer held along its bottom has no such corner
    assert of(4, "short_waves", 251) is None


def test_only_the_triangles_at_the_held_corners_are_split(coarse):
    r = coarse[0]
    mesh = r.mesh
    points, side = actuation_mesh.held_corners(r)
    gap = 0.52e-6
    assert np.sort(points, axis=0) == pytest.approx(np.array([[0, gap], [4.9e-6, gap]]), abs=1e-12)

    def areas(m):
        a, b, c = np.moveaxis(m.nodes[m.triangles], 1, 0)
        return ((b - a)[:, 0]*(c - a)[:, 1] - (b - a)[:, 1]*(c - a)[:, 0])/2
    whole = actuation_mesh.split(mesh)
    fine = actuation_mesh.split(r.mesh, points)
    wide = actuation_mesh.split(r.mesh, points, side)
    for finer in (fine, wide):
        assert len(mesh.triangles) < len(finer.triangles) <= len(whole.triangles)
        assert (areas(finer) > 0).all()
        for region in np.unique(mesh.regions):
            assert areas(finer)[finer.regions == region].sum() == pytest.approx(areas(mesh)[mesh.regions == region].sum(), rel=1e-12)
        sides = np.sort(np.concatenate([finer.triangles[:, [0, 1]], finer.triangles[:, [1, 2]], finer.triangles[:, [2, 0]]]), axis=1)
        used, times = np.unique(sides, axis=0, return_counts=True)
        rim = {tuple(sorted(e)) for tag in finer.boundary_edges for e in np.asarray(finer.boundary_edges[tag]).tolist()}
        assert times.max() == 2 and rim == {tuple(e) for e in used[times == 1].tolist()}                    # no hanging node
    assert len(fine.triangles) <= len(wide.triangles)
    touched = np.any(np.min(np.linalg.norm(mesh.nodes[:, None] - points, axis=2), axis=1)[mesh.triangles] == 0, axis=1)
    small = np.unique(areas(fine))
    assert small.min() <= areas(mesh)[touched].max()/4*(1 + 1e-9)


def test_short_waves_on_a_finer_mesh_are_compared_at_the_corners(monkeypatch, coarse):
    """The second, wider split is tried when the first gives no limit; the message names what was split."""
    r, seen = coarse[0], []
    waves = SimpleNamespace(stability_limit_reason="short_waves")

    def follow(model, **_k):
        seen.append(len(model.triangles))
        return SimpleNamespace(stability_limit_electric_potential=None if len(seen) == 1 else 90.0, stability_limit_reason="short_waves")
    monkeypatch.setattr(engine, "electrostatic_actuation_path_2d", follow)
    monkeypatch.setattr(actuation_mesh, "MOST_NODES", 1)
    doc = Document.from_dict(beam(4.9, 0.49, 0.52, 1.2))
    doc.validate()
    result = SimpleNamespace(doc=doc, mesh=r.mesh, model_mesh=r.model_mesh, region_materials=r.region_materials, usable_limit=100.0,
                             solid_element_layers=4, curve=waves)
    actuation_mesh.flag(result, 0.45)
    said = [d.message for d in doc.diagnostics if d.code == actuation_mesh.CODE]
    assert len(said) == 1 and "90 V, 10 % lower, with the elements at the held corners split in four" in said[0]
    assert len(seen) == 2 and seen[0] <= seen[1] < 4*len(r.mesh.triangles) + 1


@pytest.mark.parametrize("stops, told", [(2, "W-ACTUATION-MESH"), (3, "W-CHECK-FAILED")])
def test_a_curve_that_stops_before_a_limit_is_tried_on_a_wider_split_and_then_told(monkeypatch, coarse, stops, told):
    """Two of 14 limits that were too high were passed over in silence, because the second curve stopped early."""
    r, seen = coarse[0], []

    def follow(model, **_k):
        seen.append(len(model.triangles))
        if len(seen) <= stops:
            raise engine.ActuationConvergenceError("Newton's method failed", None if len(seen) == 1 else SimpleNamespace(
                stability_limit_electric_potential=None))
        return SimpleNamespace(stability_limit_electric_potential=90.0, stability_limit_reason="short_waves")
    monkeypatch.setattr(engine, "electrostatic_actuation_path_2d", follow)
    monkeypatch.setattr(actuation_mesh, "MOST_NODES", 1)
    doc = Document.from_dict(beam(4.9, 0.49, 0.52, 1.2))
    doc.validate()
    actuation_mesh.flag(SimpleNamespace(
        doc=doc, mesh=r.mesh, model_mesh=r.model_mesh, region_materials=r.region_materials, usable_limit=100.0, solid_element_layers=4,
        curve=SimpleNamespace(stability_limit_reason="short_waves")), 0.45)
    assert len(seen) == 3 and seen == sorted(seen)
    assert [d.code for d in doc.diagnostics if d.code in ("W-ACTUATION-MESH", "W-CHECK-FAILED")] == [told]


def test_a_refused_second_curve_keeps_the_result(monkeypatch, coarse):
    r = coarse[0]

    def refuse(*_a, **_k):
        raise ValueError("ill-conditioned")
    monkeypatch.setattr(engine, "electrostatic_actuation_path_2d", refuse)
    doc = Document.from_dict(beam(4.9, 0.49, 0.52, 1.2))
    doc.validate()
    actuation_mesh.flag(SimpleNamespace(doc=doc, mesh=r.mesh, region_materials=r.region_materials, usable_limit=100.0,
                                        solid_element_layers=1, curve=r.curve), 0.45)
    assert [d.code for d in doc.diagnostics if d.code.startswith("W-CHECK")] == ["W-CHECK-FAILED"]


@pytest.mark.slow
def test_the_shipped_layer_is_compared_and_quiet():
    r, said = run(EXAMPLES["em_rippling_layer"])
    assert actuation_mesh.wanted(r) == "all" and not said
