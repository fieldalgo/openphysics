# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-THERMAL-BUCKLING`` of ``mechanics.thermoelastic3d``, alone and in a multiphysics document."""
import json
from pathlib import Path
import re

import numpy as np
import pytest

from simcase import Document, _thermal_buckling, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
CODE = "W-THERMAL-BUCKLING"


def strip(length=40, width=8, thickness=.5, size=2, rise=60, **physics):
    """A copper strip between two walls, at one temperature: it buckles at pi^2 / 3 (t / L)^2 / alpha."""
    warm = f"{300 + rise} K"
    return {"openphysics": "0.3", "name": "strip", "geometry": {"version": 1, "components": {"strip": {
        "dimension": "3d", "length_unit": "mm", "background": {"material": None},
        "domain": {"xmin": 0, "xmax": length, "ymin": 0, "ymax": width, "zmin": 0, "zmax": thickness},
        "features": [{"name": "strip", "type": "layers", "z0": 0, "layers": [
            {"name": "strip", "thickness": thickness, "material": "copper"}]}]}}},
        "materials": {"copper": {"thermal_conductivity": "390 W/(m K)", "youngs_modulus": "117 GPa", "poisson_ratio": .34,
                                 "linear_expansion_coefficient": "17 ppm/K"}},
        "physics": {"stress": {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                               "prescribed_temperature": {"left": warm, "right": warm},
                               "supports": {"left": "fixed", "right": "fixed"}, **physics}},
        "mesh": {"element_size": f"{size} mm"}, "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def solved(data):
    return run(Document.from_dict(data), verbose=False)


def told(result, code=CODE):
    return [d for d in result.doc.diagnostics if d.code == code]


def start(diagnostic):
    return float(re.search(r"about ([\d.]+) K", diagnostic.message)[1])


@pytest.mark.parametrize("order, element", [(1, None), (2, None), (1, "hexahedron"), (2, "hexahedron")])
def test_strips_on_every_element(order, element):
    """30.2 and 4.8 K by the column's formula; 1 mm thick, 121 K."""
    def made(*sizes):
        data = strip(*sizes, element_order=order)
        if element:
            data["mesh"]["element_type"] = element
        return solved(data)
    [note] = told(made(40, 8, .5))
    assert note.path == "physics.stress" and start(note) == pytest.approx(30.2, rel=.05)
    assert "here it is 60 K" in note.message and "K above" in note.message and "roller" in note.message
    [note] = told(made(60, 10, .3))
    assert start(note) == pytest.approx(4.84, rel=.05)
    thick = made(40, 8, 1)
    assert not told(thick) and not told(thick, "W-CHECK-FAILED")


@pytest.mark.parametrize("size", [4, 1])
def test_the_element_size_does_not_matter(size):
    """Linear tetrahedra alone would buckle at 827 and 160 K."""
    [note] = told(solved(strip(size=size)))
    assert start(note) == pytest.approx(30.2, rel=.05)
    assert not told(solved(strip(thickness=1, size=size)))


def test_cooling_a_sliding_end_and_accept():
    assert not told(solved(strip(rise=-60)))
    assert not told(solved(strip(supports={"left": "fixed"})))
    [note] = told(solved(strip(accept={CODE: "the bend is wanted"})))
    assert note.acknowledged == "the bend is wanted"


def test_a_part_that_is_not_thin_is_not_solved_again(monkeypatch):
    from galerkin import kernels
    monkeypatch.setattr(kernels, "thermal_buckling", lambda *a, **k: pytest.fail("solved again"))
    for data in (strip(thickness=10, size=5), strip(thickness=3), json.loads((EXAMPLES / "thermoelastic_bimetal3d.json").read_text())):
        solved(data)


@pytest.mark.parametrize("failure, words", [
    (RuntimeError("Factor is exactly singular"), "smaller mesh.element_size"), (MemoryError(), "MemoryError")])
def test_a_check_that_fails_leaves_the_run(monkeypatch, failure, words):
    """A failure is told of only where the sizes of the part put it near buckling, and the answer is the same."""
    from galerkin import kernels

    def fails(*a, **k):
        raise failure
    usual = solved(strip())
    monkeypatch.setattr(kernels, "thermal_buckling", fails)
    result = solved(strip())
    [note] = told(result, "W-CHECK-FAILED")
    assert words in note.message and "0.5 mm thick" in note.message and not told(result)
    assert np.array_equal(result.solid.displacement, usual.solid.displacement)
    assert not told(solved(strip(rise=10)), "W-CHECK-FAILED")


def test_a_mesh_above_the_limit_says_so(monkeypatch):
    from galerkin import _thermal_buckling3d
    monkeypatch.setattr(_thermal_buckling3d, "MOST_UNKNOWNS", 5000)
    [note] = told(solved(strip()), "W-CHECK-FAILED")
    assert "the limit is 5,000" in note.message and "larger mesh.element_size" in note.message


def test_in_a_multiphysics_document():
    """A bar that its current heats between two walls, made thin: the temperature is highest in the middle."""
    data = json.loads((EXAMPLES / "multiphysics_joule_thermoelastic_bar3d.json").read_text(encoding="utf-8"))
    [bar] = data["geometry"]["components"].values()
    bar["domain"].update(zmax=.25)
    bar["features"][0]["layers"][0]["thickness"] = .25
    data["physics"]["structure"]["supports"] = {"left": "fixed", "right": "fixed"}
    data["physics"]["dc"]["prescribed_electric_potential"]["left"] = "0.4 V"
    data["results"]["save_fields"] = False
    result = solved(data)
    [note] = told(result)
    assert note.path == "physics.structure" and "the force of the fluid" not in note.message


def test_under_the_force_of_a_coolant():
    """A cover 0.1 mm thick over 8 mm of warm water buckles at about 20 K; the coolant's force on it stays as it is."""
    data = json.loads((EXAMPLES / "multiphysics_coolant_pressure3d.json").read_text(encoding="utf-8"))
    channel = data["geometry"]["components"]["channel"]
    channel["domain"].update(zmax=1.1)
    channel["features"][0]["layers"][1]["thickness"] = .1
    data["physics"]["structure"].update(stress_free_temperature="270 K")
    data["mesh"]["element_size"] = "0.5 mm"
    data["results"]["save_fields"] = False
    [note] = told(solved(data))
    assert "with the force of the fluid as it is" in note.message and 15 < start(note) < 35


def test_a_force_that_buckles_alone():
    """The same strip with one end free to slide, pushed by nine tenths and eleven tenths of its column load 20.19 EI / L^2."""
    from galerkin import box_mesh
    from galerkin.kernels import NodalLoad
    mesh = box_mesh(.04, .008, .0005, 20, 4, 1)
    left, right = (np.flatnonzero(np.abs(mesh.nodes[:, 0] - x) < 1e-9) for x in (0, .04))
    held = {(int(n), c): 0.0 for c in range(3) for n in (*left, *(right if c else ()))}
    stress = np.zeros((mesh.num_tets, 3, 3))
    stress[:, 0, 0] = -60e6
    for part, alone in ((.9, False), (1.1, True)):
        force = np.zeros((mesh.num_nodes, 3))
        force[right, 0] = -part*20.19*117e9*.008*.0005**3/12/.04**2/len(right)
        doc = Document.from_dict(strip())
        _thermal_buckling.note(doc, mesh, stress, {
            "youngs_modulus": 117e9, "poisson_ratio": .34, "stress_free_temperature": 300.0, "linear_expansion_coefficient": 17e-6,
            "prescribed_displacement": held, "traction": {"wet": NodalLoad(force)}}, np.full(mesh.num_nodes, 301.0))
        notes = [d.message for d in doc.diagnostics if d.code == CODE]
        assert bool(notes) is alone and all("the force of the fluid alone buckles this body" in text for text in notes)
