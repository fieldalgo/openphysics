# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-EXPOSURE-MESH`` and ``W-STEP-UNBOUNDED`` of a moisture run (docs/packages/simcase/moisture3d.md#validation)."""
import copy
import math

import numpy as np
import pytest

from simcase import Document, _moisture_resolution as resolution, build_thermal3d_mesh, moisture3d, run

D, HOLDS = 1e-12, 4.0


def slab(elements, hours, step=200, *, layers=None, initial="0 %", humidity=None, materials=None, **physics):
    """1 mm of compound, one face at 85 % relative humidity unless told otherwise; ``step``: steps per study."""
    layers = layers or [{"name": "mould", "thickness": 1, "material": "compound"}]
    hours = hours if isinstance(hours, list) else [0, hours]
    time = {"unit": "h", "values": hours}
    if step:
        time["maximum_step"] = f"{hours[-1] * 3600 / step} s"
    return {"openphysics": "0.3", "name": "slab", "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": None},
                "domain": {"xmin": 0, "xmax": .5, "ymin": 0, "ymax": .5, "zmin": 0,
                           "zmax": sum(v["thickness"] for v in layers)},
                "features": [{"name": "s", "type": "layers", "z0": 0, "layers": layers}]}}},
            "materials": materials or {"compound": {"diffusion_coefficient": f"{D} m^2/s",
                                                    "saturated_moisture_concentration": f"{HOLDS} kg/m^3"}},
            "physics": {"p": {"type": "moisture.transient3d", "initial_relative_humidity": initial,
                              "prescribed_relative_humidity": humidity or {"z1": "85 %"}, **physics}},
            "study": {"type": "transient", "time": time}, "mesh": {"element_size": f"{1 / elements} mm"}}


def solve(data):
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    return result, {d.code: d for d in result.doc.diagnostics if d.severity == "warning"}


def error(result, k=-1, change=.85, faces=1):
    """The uptake of the 1 mm slab against the exact series, relative."""
    n = (np.arange(4000) + .5) * math.pi
    share = 1 - 2 * np.sum(np.exp(-n ** 2 * D * float(result.time[k]) * faces ** 2 / 1e-6) / n ** 2)
    return float((result.moisture_mass[k] - result.moisture_mass[0]) / (.25e-9 * HOLDS * change) / share - 1)


@pytest.mark.parametrize("elements, hours", [(4, 1), (4, 6), (4, 12), (8, 1), (2, 24)])
def test_an_uptake_that_is_too_high_is_told_with_its_size_and_the_named_mesh_resolves_it(elements, hours):
    result, said = solve(slab(elements, hours))
    wrong = error(result)
    assert wrong > .05 and said["W-EXPOSURE-MESH"].path == "mesh.element_size"
    message = said["W-EXPOSURE-MESH"].message
    much = message.split("up to about ")[1].split(",")[0]
    stated = float(much.split()[0]) - 1 if "times" in much else float(much.split()[0]) / 100
    assert .5 < stated / wrong < 2
    size, unit = message.split("element_size of about ")[1].split(",")[0].split()
    data = slab(elements, hours, 100)
    data["mesh"]["element_size"] = f"{size} {unit}"
    for side in ("xmax", "ymax"):                                 # a thinner column: the same slab, fewer elements
        data["geometry"]["components"]["c"]["domain"][side] = .1
    finer, again = solve(data)
    finer.diffusion.moisture_mass = finer.moisture_mass * 25
    assert abs(error(finer)) < .05 and not again


def test_a_resolved_uptake_is_not_doubted():
    result, said = solve(slab(16, 24))
    assert abs(error(result)) < .01 and not said


def test_only_the_study_times_that_are_not_resolved_are_named():
    result, said = solve(slab(8, [0, 1, 24, 100]))
    assert error(result, 1) > .2 and abs(error(result, 2)) < .03 and abs(error(result, 3)) < .01
    assert "at t = 3600 s is too high" in said["W-EXPOSURE-MESH"].message


def test_drying_is_judged_as_wetting():
    result, said = solve(slab(4, 1, initial="85 %", humidity={"z1": "0 %"}))
    assert error(result, change=-.85) > 1 and "2.1 times" in said["W-EXPOSURE-MESH"].message


def test_a_mesh_whose_every_node_is_exposed_is_told():
    """One element between two exposed faces is full at once: no gradient is left to show it."""
    result, said = solve(slab(1, 1, humidity={"z0": "85 %", "z1": "85 %"}))
    assert error(result, faces=2) > 3 and "W-EXPOSURE-MESH" in said


def test_the_excess_of_a_block_exposed_on_every_side():
    """Where exposed faces meet, the sum of what each would take up counts the edges twice: it gave 11 % for a true 42 %."""
    data = slab(3, 3, layers=[{"name": "mould", "thickness": 1, "material": "compound"}],
                humidity={k: "85 %" for k in ("left", "right", "bottom", "top", "z0", "z1")})
    data["geometry"]["components"]["c"]["domain"].update(xmax=1, ymax=1)
    result, said = solve(data)
    n = (np.arange(4000) + .5) * math.pi
    left = [2 * np.sum(np.exp(-n ** 2 * D * 3 * 3600 * 4 / (w * 1e-3) ** 2) / n ** 2) for w in (1, 1, 1)]
    wrong = (result.moisture_mass[-1] / (1e-9 * HOLDS * .85)) / (1 - np.prod(left)) - 1
    stated = float(said["W-EXPOSURE-MESH"].message.split("up to about ")[1].split(" %")[0]) / 100
    assert wrong > .05 and .5 < stated / wrong < 2


def test_faces_that_meet_take_up_what_a_block_does():
    assert resolution._meeting(np.diag([.4, 0, 0])) == 1
    assert resolution._meeting(np.diag([.4, .2, .5])) == pytest.approx((1 - .6 * .8 * .5) / 1.1)
    assert resolution._meeting(np.zeros((3, 3))) == 1


def test_coarse_elements_behind_a_thin_permeable_layer_are_told():
    """The film takes up little and is resolved; the coarse compound behind it holds the excess."""
    film = {"diffusion_coefficient": "1e-9 m^2/s", "saturated_moisture_concentration": "0.4 kg/m^3"}
    data = slab(4, 1, layers=[{"name": "mould", "thickness": 1, "material": "compound"},
                              {"name": "film", "thickness": .01, "material": "film"}])
    data["materials"]["film"] = film
    result, said = solve(data)
    assert error(result) > .3 and "region compound needs an element_size of about 36 um" in said["W-EXPOSURE-MESH"].message


@pytest.mark.parametrize("beside", ["1e-13 m^2/s", "1e-11 m^2/s"])
def test_a_coefficient_of_three_values_is_judged_through_the_exposed_face(beside):
    """The uptake of the slab goes along z: what the coefficient is beside that must not change what is said."""
    data = slab(4, 1)
    data["materials"]["compound"]["diffusion_coefficient"] = [beside, beside, f"{D} m^2/s"]
    result, said = solve(data)
    message = said["W-EXPOSURE-MESH"].message
    stated = float(message.split("up to about ")[1].split(" times")[0]) - 1
    assert .5 < stated / error(result) < 2 and "element_size of about 36 um" in message


def test_a_given_maximum_step_that_is_too_long_is_told():
    result, said = solve(slab(16, 200, step=2))
    assert error(result) < -.05 and said["W-STEP-UNBOUNDED"].path == "study.time.maximum_step"
    assert "the last time step alone brings" in said["W-STEP-UNBOUNDED"].message
    advised = float(said["W-STEP-UNBOUNDED"].message.split("Give a maximum_step of ")[1].split(" s")[0])
    data = slab(16, 200)
    data["study"]["time"]["maximum_step"] = f"{advised} s"
    finer, again = solve(data)
    assert abs(error(finer)) < .02 and not again


def test_without_a_maximum_step_the_step_is_told_once():
    result, _said = solve(slab(16, 200, step=None))
    assert sum(d.code == "W-STEP-UNBOUNDED" for d in result.doc.diagnostics) == 1


def test_the_warning_can_be_accepted_and_nothing_is_said_without_a_change():
    _result, said = solve(slab(4, 1, accept={"W-EXPOSURE-MESH": "only the last time is used"}))
    assert said["W-EXPOSURE-MESH"].acknowledged == "only the last time is used"
    assert not solve(slab(4, 1, initial="85 %"))[1]


@pytest.mark.parametrize("humidity", [{"z1": "85 %"}, {"z0": "20 %", "z1": "85 %"}])
def test_the_three_numbers_against_their_definition(humidity):
    """Written once more, tetrahedron by tetrahedron, on two layers with an impermeable one below."""
    layers = [{"name": "die", "thickness": .5, "material": "die"}, {"name": "a", "thickness": .5, "material": "a"},
              {"name": "b", "thickness": .25, "material": "b"}]
    materials = {"die": {"impermeable": True},
                 "a": {"diffusion_coefficient": "1e-12 m^2/s", "saturated_moisture_concentration": "4 kg/m^3"},
                 "b": {"diffusion_coefficient": "5e-12 m^2/s", "saturated_moisture_concentration": "9 kg/m^3"}}
    if "z0" in humidity:
        layers = layers[1:]
        materials.pop("die")
    doc = Document.from_dict(slab(4, 2, 7, layers=layers, materials=materials, initial="40 %", humidity=humidity))
    doc.validate()
    mesh = build_thermal3d_mesh(doc)
    from galerkin.moisture3d import solve_transient_moisture_3d
    doc, plain, _route, built = moisture3d._accepted(doc, mesh, "test")
    inputs = moisture3d.diffusion_inputs(doc, plain, built)
    times = np.linspace(0, 7200., 8)
    history = solve_transient_moisture_3d(plain, time=times, **inputs)
    selected = moisture3d.humidity_faces(doc, plain, built, inputs["impermeable_regions"] or [])
    faces = np.unique(np.sort(np.concatenate(list(selected.values())), axis=1), axis=0)
    found, = resolution.resolutions(plain, history, np.array([0, 7]), faces, inputs)
    w, before = history.relative_humidity[7], history.relative_humidity[6]
    x, names = np.asarray(plain.nodes), list(plain.region_names)
    taken = space = gained = at_once = 0.0
    on = np.zeros(len(x))
    for node, value in inputs["prescribed_relative_humidity"].items():
        on[node] = value - .4
    for tet, region in zip(np.asarray(plain.tets), np.asarray(plain.regions)):
        if names[region] in (inputs["impermeable_regions"] or ()):
            continue
        d, c = (inputs[k][names[region]] for k in ("diffusion_coefficient", "saturated_moisture_concentration"))
        system = np.column_stack([x[tet], np.ones(4)])
        capacity = abs(np.linalg.det(system)) / 6 * c
        slope = np.linalg.solve(system, w[tet])[:3]
        along = x[tet] @ slope / np.linalg.norm(slope) if np.linalg.norm(slope) > 0 else np.zeros(4)
        gain = capacity * (w[tet].mean() - before[tet].mean()) * np.sign(w[tet].mean() - .4)
        taken += capacity * abs(w[tet].mean() - .4)
        gained += gain
        space += gain / (times[7] - times[6]) * (along.max() - along.min()) ** 2 / d
        at_once += capacity * abs(on[tet].mean())
    planar = 0.0
    top = x[:, 2].max()
    for tri in faces:
        d, c = (5e-12, 9) if x[tri, 2].min() > top / 2 else (1e-12, 4)
        area = np.linalg.norm(np.cross(x[tri[1]] - x[tri[0]], x[tri[2]] - x[tri[0]])) / 2
        planar += area * abs(on[tri].mean()) * c * 2 * math.sqrt(d * times[7] / math.pi)
    assert found.coarse_mesh or found.long_step                    # else the numbers are bounds
    np.testing.assert_allclose([found.space, found.exposure, found.step],
                               [space / taken, at_once / planar, gained / taken], rtol=1e-9)


def test_the_bounds_that_spare_work_change_no_decision(monkeypatch):
    kept = []
    monkeypatch.setattr(resolution, "warn", lambda _doc, found, **_: kept.append(found))
    data = slab(8, [0, 1, 6, 24, 100, 400], step=400)
    solve(data)
    monkeypatch.setattr(resolution, "_within", lambda *_: False)
    solve(data)
    spared, full = kept
    assert any(math.isinf(r.element_size) for r in spared)
    assert [(r.coarse_mesh, r.long_step) for r in spared] == [(r.coarse_mesh, r.long_step) for r in full]
    assert all(a.space >= b.space * (1 - 1e-12) for a, b in zip(spared, full))
