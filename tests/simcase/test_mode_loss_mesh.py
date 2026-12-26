# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.modes2d`` says when the mesh makes the loss of a mode wrong (``W-WAVELENGTH-MESH``). The registered judgement on random
guides is in docs/packages/simcase/pml_modes.md; here a slab with a closed form, a bent guide and a round one."""
import copy

import numpy as np
import pytest
from scipy.optimize import newton

from simcase import Document, _mode_loss_mesh as judged, run, views
from simcase.physics_pml_modes import coordinates

COARSE = "W-WAVELENGTH-MESH"
WAVELENGTH = 1.55


def document(size, shapes, half=(0.1, 1.2), clad=1.444, core=2.0, walls=None, **physics):
    """Guides in a box of half widths ``half`` um; ``size`` (um) of the cores, twice that around them."""
    index = lambda n: {"refractive_index": n if np.isrealobj(n) else {"n": n.real, "k": n.imag}}  # noqa: E731
    x, y = half
    return {"openphysics": "0.3", "name": "guide", "geometry": {
                "length_unit": "um", "depth": None, "domain": {"xmin": -x, "xmax": x, "ymin": -y, "ymax": y},
                "background": {"material": "clad"}, "shapes": [{"material": "core", "element_size": f"{size} um", **s} for s in shapes]},
            "materials": {"clad": index(clad), "core": index(core)},
            "physics": {"em1": {"type": "em.modes2d", "formulation": "vector", "vacuum_wavelength": f"{WAVELENGTH} um", "mode_count": 1,
                                "effective_index_threshold": 1.4441, "boundary": dict(dict.fromkeys(("left", "right", "bottom", "top"), "pec"),
                                                                                      **(walls or {})), **physics}},
            "mesh": {"element_size": f"{2 * size} um"}, "study": {"type": "single"}, "results": {"plots": False}}


def slab(size, **more):
    return document(size, [{"name": "film", "type": "rect", "x": -0.1, "y": -0.25, "w": 0.2, "h": 0.5}], clad=1.444 + 1e-4j, **more)


def bent(size, radius="14 um"):
    return document(size, [{"name": "strip", "type": "rect", "x": -0.4, "y": -0.2, "w": 0.8, "h": 0.4}], half=(1.7, 1.2), core=2.2,
                    target_effective_index=1.61, pml={"pml_thickness": {"right": "0.5 um"}}, bend={"bend_radius": radius, "axis": "x", "bend_origin": "0 um"})


def fibre(size):
    return document(size, [{"name": "rod", "type": "circle", "cx": 0, "cy": 0, "r": 0.4}], half=(1.4, 1.4), clad=1.444 + 1e-3j)


def solved(data, monkeypatch):
    """(result, its first n_eff, the estimated error of it), under exp(-i omega t) as the result."""
    asked, real = [], judged.judge
    monkeypatch.setattr(judged, "judge", lambda *a: asked.append(a) or real(*a))
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    monkeypatch.setattr(judged, "judge", real)
    return result, result.effective_index[0, 0], change_of(asked[0])


def change_of(asked):
    _, mesh, regions, permittivity, wavelength, inputs, found, _ = asked
    layer = None if inputs.pml is None else coordinates(mesh, inputs.pml, inputs.bend)
    cells = judged._Cells(mesh, permittivity, wavelength, inputs.boundary, layer, inputs.pml, inputs.bend)
    shares = judged.vector_shares(cells, regions, found["neff"], found["vector_field"], wavelength, [0]) if "vector_field" in found \
        else judged.scalar_shares(cells, regions, found["neff"], found["fields"], [0])
    return np.conj(shares[0].sum())


def warned(result):
    return [d for d in result.doc.diagnostics if d.code == COARSE]


def exact_te(clad=1.444 + 1e-4j, core=2.0, thickness=0.5, half=1.2):
    """n_eff of TE0 of the slab between conductors at +-half um: kappa tan(kappa t/2) = gamma coth(gamma (half - t/2))."""
    k = 2 * np.pi / WAVELENGTH

    def f(n):
        kappa, gamma = k * np.sqrt(core ** 2 - n ** 2 + 0j), k * np.sqrt(n ** 2 - clad ** 2 + 0j)
        return kappa * np.tan(kappa * thickness / 2) - gamma / np.tanh(gamma * (half - thickness / 2))
    return newton(f, 1.79 + 1e-5j, tol=1e-13)


@pytest.mark.parametrize("formulation", ["vector", "scalar"])
def test_the_estimate_is_the_error_of_a_slab_against_its_closed_form(formulation, monkeypatch):
    more = {"walls": {"left": "pec", "right": "pec"}} if formulation == "vector" else {"walls": {"left": "pmc", "right": "pmc"}}
    data = slab(0.15 if formulation == "vector" else 0.18, **more)
    data["physics"]["em1"]["formulation"] = formulation
    if formulation == "scalar":
        del data["physics"]["em1"]["effective_index_threshold"]
    result, n, change = solved(data, monkeypatch)
    true = exact_te()
    assert abs(n.imag / true.imag - 1) > 0.05                              # the mesh is coarse
    assert abs(n + change - true) < 0.25 * abs(n - true)
    assert abs((n + change).imag / true.imag - 1) < 0.25 * abs(n.imag / true.imag - 1)
    (found,) = warned(result)
    assert found.path == "mesh.element_size" and "loss of mode 1" in found.message and "dB/cm may be off by about" in found.message


@pytest.mark.parametrize("guide, coarse, fine", [(bent, 0.13, 0.035), (fibre, 0.2, 0.05)])
def test_a_coarse_guide_is_told_by_how_much_and_a_fine_one_is_silent(guide, coarse, fine, monkeypatch):
    result, n, change = solved(guide(coarse), monkeypatch)
    reference = run(Document.from_dict(guide(fine)), verbose=False)
    true = reference.effective_index[0, 0]
    error = n.imag / true.imag - 1
    assert abs(error) > 0.05 and abs((n + change).imag / true.imag - 1) < 0.4 * abs(error)
    assert warned(result) and not warned(reference)


def test_the_area_between_a_circle_and_its_polygon_is_counted(monkeypatch):
    _, n, change = solved(fibre(0.2), monkeypatch)
    monkeypatch.setattr(judged, "_round_edges", lambda cells, regions: None)
    _, _, without = solved(fibre(0.2), monkeypatch)
    true = run(Document.from_dict(fibre(0.05)), verbose=False).effective_index[0, 0]
    assert abs(n + change - true) < 0.5 * abs(n + without - true)


def test_the_bend_inside_a_triangle_is_counted_where_it_is_tight(monkeypatch):
    """The solve takes one coefficient for each triangle. At a radius of 2.5 um that is most of the error of a coarse mesh."""
    _, n, change = solved(bent(0.1, "2.5 um"), monkeypatch)
    true = run(Document.from_dict(bent(0.035, "2.5 um")), verbose=False).effective_index[0, 0]
    assert abs(n + change - true) < 0.1 * abs(n - true)


def test_the_coordinate_factors_are_those_of_the_solve_at_the_centroids():
    from simcase.runner import build_mesh
    model = build_mesh(Document.from_dict(bent(0.15)))
    inputs = views.modes_inputs(model.kernel_doc.sole_physics()[1])
    mesh = model.solver_mesh
    ours = judged.coordinate_factors(mesh, inputs.pml, inputs.bend, mesh.nodes[mesh.triangles].mean(axis=1))
    np.testing.assert_allclose(np.stack(ours, axis=1), coordinates(mesh, inputs.pml, inputs.bend).factors, rtol=1e-13)


def test_the_answers_are_the_same_to_the_bit_and_accept_acknowledges(monkeypatch):
    data = bent(0.13)
    data["physics"]["em1"]["accept"] = {COARSE: "a first look"}
    with_it = run(Document.from_dict(data), verbose=False)
    monkeypatch.setattr(judged, "judge", lambda *a: None)
    without = run(Document.from_dict(data), verbose=False)
    assert [d.acknowledged for d in warned(with_it)] == ["a first look"] and not warned(without)
    assert with_it.effective_index.tobytes() == without.effective_index.tobytes()
    for name in ("edges", "transverse", "longitudinal", "electric"):
        assert getattr(with_it.vector_fields[0], name).tobytes() == getattr(without.vector_fields[0], name).tobytes()


def test_a_lossless_guide_and_a_loss_too_small_to_matter_are_not_judged(monkeypatch):
    calls = []
    real = judged._Cells
    monkeypatch.setattr(judged, "_Cells", lambda *a: calls.append(a) or real(*a))
    for k in (0.0, 1e-12):
        data = slab(0.15)
        data["materials"]["clad"] = {"refractive_index": {"n": 1.444, "k": k} if k else 1.444}
        assert not warned(run(Document.from_dict(data), verbose=False))
    assert not calls


def test_a_sweep_warns_once_and_counts_its_points():
    data = slab(0.15)
    data["study"] = {"type": "sweep", "parameter": "physics.em1.vacuum_wavelength", "values": {"unit": "um", "values": [1.5, 1.55, 1.6]}}
    (found,) = warned(run(Document.from_dict(data), verbose=False))
    assert "at vacuum_wavelength" in found.message and "(and at 2 more of the study's points)" in found.message


@pytest.mark.parametrize("fails", ["singular", "memory", "not a number"])
def test_a_check_that_fails_leaves_the_answer_and_says_so(fails, monkeypatch):
    real = judged.vector_shares

    def broken(*a):
        if fails == "not a number":
            return real(*a) * np.nan
        raise {"singular": np.linalg.LinAlgError("Singular matrix"), "memory": MemoryError()}[fails]
    whole = run(Document.from_dict(slab(0.15)), verbose=False)
    monkeypatch.setattr(judged, "vector_shares", broken)
    result = run(Document.from_dict(slab(0.15)), verbose=False)
    assert result.effective_index.tobytes() == whole.effective_index.tobytes() and not warned(result)
    (told,) = [d for d in result.doc.diagnostics if d.code == "W-CHECK-FAILED"]
    assert told.path == "mesh.element_size" and told.message.startswith("what the mesh does to the loss was not checked")
    assert "W-CHECK-FAILED" in "\n".join(result.log)
    assert warned(whole) and not [d for d in whole.doc.diagnostics if d.code == "W-CHECK-FAILED"]


@pytest.mark.parametrize("mistake", [KeyError, TypeError, IndexError, AttributeError])
def test_a_mistake_in_the_check_is_not_taken_for_a_solve_that_failed(mistake, monkeypatch):
    def broken(*a):
        raise mistake("a mistake")
    monkeypatch.setattr(judged, "vector_shares", broken)
    with pytest.raises(mistake):
        run(Document.from_dict(slab(0.15)), verbose=False)


def test_the_index_and_the_loss_are_told_apart_and_one_accept_takes_both():
    data = document(0.4, [{"name": "strip", "type": "rect", "x": -0.4, "y": -0.2, "w": 0.8, "h": 0.4}], half=(1.7, 1.2), core=2.6, clad=1.444 + 1e-3j)
    texts = [d.message for d in warned(run(Document.from_dict(data), verbose=False))]
    assert len(texts) == 2 and sum("the loss of mode" in t for t in texts) == 1 and sum("normalized index" in t for t in texts) == 1
    data["physics"]["em1"]["accept"] = {COARSE: "a first look"}
    assert [d.acknowledged for d in warned(run(Document.from_dict(data), verbose=False))] == ["a first look"] * 2


def test_a_polygon_that_the_user_draws_is_not_taken_for_a_circle(monkeypatch):
    """Sixteen corners with one element on a side: the area to their circle is not missing."""
    at = 2 * np.pi * np.arange(16) / 16
    corners = [[round(0.4 * float(np.cos(a)), 4), round(0.4 * float(np.sin(a)), 4)] for a in at]
    data = document(0.164, [{"name": "rod", "type": "polygon", "points": corners}], half=(1.4, 1.4), clad=1.444 + 1e-3j)
    calls, real = [], judged._round_edges
    monkeypatch.setattr(judged, "_round_edges", lambda *a: calls.append(a) or real(*a))
    result = run(Document.from_dict(data), verbose=False)
    assert not calls and not warned(result)
    run(Document.from_dict(fibre(0.2)), verbose=False)
    assert calls
