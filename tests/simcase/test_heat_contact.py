# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``W-CONTACT-WITHOUT-AREA`` of the 3D heat solves: heat that the elements carry where bodies meet along an edge or at a point only.

The truth of a contact without an area is the same problem with its nodes doubled, one for each body: ``_apart`` builds that mesh
here, from the faces that two tetrahedra share, and galerkin solves it."""

import copy

import numpy as np
import pytest

import simcase
from galerkin import Mesh3D
from simcase import contact_without_area, heat_contact, multiphysics, thermal3d
from simcase.diagnostics import DocumentError

CODE = "W-CONTACT-WITHOUT-AREA"
HOT = ("hot", "copper", (0, 4, 0, 4, 0, 2))
COLD = ("cold", "aluminium", (4, 8, 0, 4, 2, 4))                  # meets the hot one along x = 4 mm, z = 2 mm
MATERIALS = {"copper": (400, 3.4e6), "aluminium": (200, 2.4e6), "poor": (1, 2e6)}
SOURCE = {"heat_source_density": {"hot": "1e7 W/m^3"}, "prescribed_temperature": {"cold.x1": "300 K"}}
AIR = {"convection": {"hot.x0": {"heat_transfer_coefficient": "1000 W/(m^2 K)", "ambient_temperature": "300 K"}}}


def document(boxes, heat, h=1.0, times=None):
    sides = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    corners = np.array([b[2] for b in boxes], dtype=float)
    domain = [float(f(corners[:, i])) for i, f in enumerate((min, max) * 3)]
    used = {b[1] for b in boxes}
    out = {"openphysics": "0.3", "name": "Boxes", "mesh": {"element_size": f"{h} mm"},
           "geometry": {"version": 1, "components": {"c": {
               "dimension": "3d", "length_unit": "mm", "domain": dict(zip(sides, domain)), "background": {"material": None},
               "features": [{"name": n, "type": "box", "material": m, **dict(zip(sides, map(float, at)))} for n, m, at in boxes]}}},
           "materials": {m: {"thermal_conductivity": f"{MATERIALS[m][0]} W/(m K)"} for m in used},
           "physics": {"heat": {"type": "thermal.steady3d", **copy.deepcopy(heat)}}}
    if times is not None:
        out["study"] = {"type": "transient", "time": {"unit": "s", "values": [float(t) for t in times]}}
        out["physics"]["heat"].update(type="thermal.transient3d", initial_temperature="300 K")
        for m in used:
            out["materials"][m]["volumetric_heat_capacity"] = f"{MATERIALS[m][1]} J/(m^3 K)"
    return out


def solve(tree):
    result = simcase.run(simcase.Document.from_dict(tree), verbose=False)
    return result, told(result)


def told(result):
    return [d for d in result.doc.diagnostics if d.code == CODE]


def _apart(mesh):
    """``(mesh, old node of each node)`` with every node doubled for each group of tetrahedra that faces at it join."""
    tets, faces = np.asarray(mesh.tets), {}
    for t, cell in enumerate(tets.tolist()):
        for i in range(4):
            faces.setdefault(tuple(sorted(cell[:i] + cell[i + 1:])), []).append(t)
    leader = list(range(tets.size))

    def find(a):
        while leader[a] != a:
            a = leader[a]
        return a
    place = {(t, v): 4 * t + i for t, cell in enumerate(tets.tolist()) for i, v in enumerate(cell)}
    for face, holders in faces.items():
        for v in face if len(holders) == 2 else ():
            leader[find(place[holders[0], v])] = find(place[holders[1], v])
    group, new = np.unique([find(a) for a in range(tets.size)], return_inverse=True)
    old = tets.ravel()[group]
    tags = {tag: np.array([[new[place[faces[tuple(sorted(f))][0], v]] for v in f] for f in np.asarray(at).tolist()])
            for tag, at in mesh.tagged_faces.items() if len(at)}
    return Mesh3D(nodes=np.asarray(mesh.nodes)[old], tets=new.reshape(-1, 4), regions=np.asarray(mesh.regions),
                  region_names=list(mesh.region_names), tagged_faces=tags), old


def _opened(result):
    """The temperature (S, N) of the same problem with its contacts open, its mesh, and the numbers of its bodies."""
    from galerkin.thermal3d import solve_steady_heat_3d
    from galerkin.transient_heat3d import solve_transient_heat_3d
    from simcase import thermal3d_natural, thermal_transient3d
    (entry,) = result.doc.si["physics"].values()
    transient = entry["type"] == "thermal.transient3d"
    groups = thermal_transient3d.natural_groups(entry) if transient else {g: w for g, w in thermal3d.NATURAL_KEYS.items() if entry.get(g)}
    mesh, _ = thermal3d_natural.natural(result.doc, result.mesh, result.built, groups=groups)
    held = {f"held {k}": v for k, v in thermal3d.prescribed_faces(result.doc, result.mesh, result.built).items()}
    mesh, old = _apart(mesh if not held else thermal3d_natural.tagged(mesh, held))
    fixed = {int(n): float(entry["prescribed_temperature"][k[5:]]) for k in held for n in np.unique(mesh.tagged_faces[k])}
    arguments = {**result.inputs, "prescribed_temperature": fixed}
    if transient:
        arguments["initial_temperature"] = np.full(mesh.num_nodes, 300.0)
    solved = (solve_transient_heat_3d if transient else solve_steady_heat_3d)(mesh, **arguments)
    return np.atleast_2d(solved.temperature), mesh


def test_the_hot_block_that_only_its_edge_cools_is_told():
    """The case that was found: 1.6 K above the cold block for 671 K."""
    radiation = {"radiation": {"hot.x0": {"emissivity": 0.8, "ambient_temperature": "300 K"}}}
    for h in (1.0, 0.5):
        result, (found,) = solve(document([HOT, COLD], {**SOURCE, **radiation}, h))
        other, mesh = _opened(result)
        assert result.temperature.max() < 303 and abs(other.max() - 971.46) < 1
        assert found.path == "physics.heat" and found.severity == "warning"
        assert found.message.startswith("cold and hot meet only along an edge or at a point near (0.004, ")
        assert "hot would be at 971." in found.message and f"and not {result.temperature.max():.5g} K" in found.message
        assert not [d for d in result.doc.diagnostics if "HEAT-RESOLUTION" in d.code]           # smaller elements do not mend it


def _random(rng, transient):
    """Two to four boxes on a grid of 1 mm that touch in some way, with random sources and sinks."""
    boxes = []
    while len(boxes) < rng.integers(2, 5):
        low = rng.integers(0, 4, 3) if boxes else np.zeros(3, int)
        high = low + rng.integers(1, 4, 3)
        gaps = [np.maximum(low, a) - np.minimum(high, b) for a, b in boxes]
        if all((g >= 0).any() for g in gaps) and (not boxes or any((g <= 0).all() for g in gaps)):
            boxes.append((low, high))
    heat, names = {"heat_source_density": {"a": "3e6 W/m^3"}}, "abcd"[:len(boxes)]
    for key in (f"{n}.{side}" for n in names for side in ("x0", "x1", "y0", "y1", "z0", "z1")):
        chance = rng.random()
        if chance < 0.1:
            heat.setdefault("prescribed_temperature", {})[key] = "300 K"
        elif chance < 0.4:
            heat.setdefault("convection", {})[key] = {"heat_transfer_coefficient": f"{10 ** rng.uniform(1, 3.5):.4g} W/(m^2 K)",
                                                      "ambient_temperature": f"{rng.choice([280, 300, 330])} K"}
        elif chance < 0.45 and not transient:
            heat.setdefault("radiation", {})[key] = {"emissivity": 0.8, "ambient_temperature": "300 K"}
    tree = document([(n, rng.choice(["copper", "aluminium"]), tuple(np.stack(b, axis=1).ravel().tolist())) for n, b in zip(names, boxes)],
                    heat, times=np.linspace(0, 10 ** rng.uniform(-1, 1.5), 6) if transient else None)
    return tree


@pytest.mark.parametrize("transient", [False, True], ids=["steady", "transient"])
def test_random_boxes_are_told_where_opening_their_contacts_changes_the_answer(transient):
    """More than 5 % of the span in a body's mean temperature: always told. Less than 0.5 %: never. And never where nothing opens."""
    rng, counts = np.random.default_rng(11), {"far": 0, "near": 0, "whole": 0, "free": 0}
    while min(counts["far"], counts["near"] + counts["whole"]) < 6:
        try:
            result, found = solve(_random(rng, transient))
        except DocumentError:                                 # a face that is covered, or a body that nothing cools
            continue
        try:
            other, mesh = _opened(result)
        except ValueError:                                    # without the contact a body has nothing that holds its temperature
            counts["free"] += 1
            assert found
            continue
        if mesh.num_nodes == result.mesh.num_nodes:
            counts["whole"] += 1
            assert not found
            continue
        volume, old = mesh.volumes(), np.asarray(result.mesh.tets)
        part = contact_without_area._joined(mesh.num_nodes, mesh.tets[:, :1].repeat(3, axis=1), mesh.tets[:, 1:])[mesh.tets[:, 0]]
        apart = [np.bincount(part, (a[old].mean(axis=1) - b[mesh.tets].mean(axis=1)) * volume) / np.maximum(np.bincount(part, volume), 1e-300)
                 for a, b in zip(np.atleast_2d(result.temperature), other)]
        moved = np.abs(apart).max() / np.ptp(other)
        counts["far"] += moved > 0.05
        counts["near"] += moved < 0.005
        assert found if moved > 0.05 else not found if moved < 0.005 else True, moved


def test_a_body_that_meets_a_fixed_face_along_its_edge_only():
    """The fixed face is the cold block's top side; the hot one only touches its edge."""
    cold = ("cold", "aluminium", (4, 8, 0, 4, 0, 2))
    hot = ("hot", "copper", (0, 4, 0, 4, 2, 4))
    result, (found,) = solve(document([hot, cold], {"heat_source_density": {"hot": "1e7 W/m^3"}, **AIR,
                                                    "prescribed_temperature": {"cold.z1": "300 K"}}))
    assert "hot and the fixed temperature cold.z1 meet only along an edge" in found.message
    assert "hot would be at 3" in found.message and "Let the fixed temperature take a face of it" in found.message


def test_a_body_that_nothing_else_holds():
    result, (found,) = solve(document([HOT, COLD], SOURCE))
    assert "a part has nothing that holds its temperature, and the problem has no answer" in found.message or "exchanges no heat" in found.message
    idle = {"heat_source_density": {"cold": "1e7 W/m^3"}, "prescribed_temperature": {"cold.x1": "300 K"}}
    result, (found,) = solve(document([HOT, COLD], idle))
    assert "hot" in found.message
    even = {"prescribed_temperature": {"cold.x1": "300 K"}}
    assert solve(document([HOT, COLD], even))[1] == []                # no heat goes anywhere


def test_a_poor_conductor_beside_the_contact():
    """Two good squares of a checkerboard: one 10 times poorer joins them, one 100 times poorer does not (the rule of a current)."""
    boxes = [("a", "copper", (0, 4, 0, 2, 0, 4)), ("b", "copper", (4, 8, 0, 2, 4, 8)), ("p", "poor", (4, 8, 0, 2, 0, 4)),
             ("q", "poor", (0, 4, 0, 2, 4, 8))]
    heat = {"prescribed_temperature": {"a.x0": "300 K", "q.x0": "300 K", "b.x1": "310 K", "p.x1": "310 K"}}
    for conductivity, count in ((40, 0), (4, 1)):
        tree = document(boxes, heat)
        tree["materials"]["poor"]["thermal_conductivity"] = f"{conductivity} W/(m K)"
        _result, found = solve(tree)
        assert len(found) == count
    assert "of the heat that one of them exchanges goes over it" in found[0].message


def test_a_contact_buried_in_a_poor_conductor():
    """No node of the contact lies on the outside of the whole."""
    good = [("a", "copper", (1, 4, 1, 3, 1, 4)), ("b", "copper", (4, 7, 1, 3, 4, 7))]
    rest = [("p", "poor", (4, 7, 1, 3, 1, 4)), ("q", "poor", (1, 4, 1, 3, 4, 7)), ("front", "poor", (1, 7, 0, 1, 1, 7)),
            ("back", "poor", (1, 7, 3, 4, 1, 7)), ("west", "poor", (0, 1, 0, 4, 1, 7)), ("east", "poor", (7, 8, 0, 4, 1, 7))]
    heat = {"heat_source_density": {"a": "1e7 W/m^3"}, "prescribed_temperature": {"east.x1": "300 K"}}
    _result, (found,) = solve(document(good + rest, heat))
    assert "a and b meet only along an edge" in found.message


def test_heat_that_each_body_keeps_to_itself_does_not_go_over(monkeypatch):
    """Two equal blocks, each heated and cooled by itself: at the nodes they share each brings its own source and its own loss,
    and next to nothing goes over."""
    other = ("cold", "copper", (4, 8, 0, 4, 2, 4))
    film = {"heat_transfer_coefficient": "1e5 W/(m^2 K)", "ambient_temperature": "300 K"}
    heat = {"heat_source_density": "1e8 W/m^3", "convection": {"hot.z1": film, "cold.z0": film}}
    seen = []
    judge = heat_contact.Watch.judge
    monkeypatch.setattr(heat_contact.Watch, "judge", lambda *a: seen.append(judge(*a)) or seen[-1])
    for times in (None, [0, 0.01, 0.1]):
        assert solve(document([HOT, other], heat, times=times))[1] == []
    assert all(found is None or found[0] < 0.01 for found in seen), seen


def test_bodies_that_share_a_face_are_looked_at_once(monkeypatch):
    """No contact: nothing is judged and nothing is solved again."""
    monkeypatch.setattr(heat_contact.Watch, "judge", lambda *a, **k: pytest.fail("judged"))
    boxes = [HOT, ("cold", "aluminium", (4, 8, 0, 4, 0, 2))]
    assert solve(document(boxes, SOURCE))[1] == [] and solve(document(boxes, SOURCE, times=[0, 1]))[1] == []


def test_the_answer_is_not_touched_and_the_warning_can_be_accepted(monkeypatch):
    tree = document([HOT, COLD], {**SOURCE, **AIR})
    result, _found = solve(tree)
    tree["physics"]["heat"]["accept"] = {CODE: "a bond wire joins them"}
    _result, (found,) = solve(tree)
    assert found.acknowledged == "a bond wire joins them"
    monkeypatch.setattr(heat_contact.Watch, "steady", lambda *a: False)
    plain, _ = solve(document([HOT, COLD], {**SOURCE, **AIR}))
    for key, value in plain.arrays().items():
        assert np.array_equal(value, result.arrays()[key]), key


def test_a_second_solve_that_fails_leaves_the_share(monkeypatch):
    import galerkin.thermal3d as engine
    solved = engine.solve_steady_heat_3d
    calls = []

    def once(mesh, **given):
        calls.append(mesh.num_nodes)
        if len(calls) > 1:
            raise RuntimeError("no memory")
        return solved(mesh, **given)
    monkeypatch.setattr(engine, "solve_steady_heat_3d", once)
    _result, (found,) = solve(document([HOT, COLD], {**SOURCE, **AIR}))
    assert len(calls) == 2 and "of the heat that one of them exchanges goes over it" in found.message


# -- in a multiphysics document ------------------------------------------------------------------

def _coupled(transient=False, feedback=False):
    """A current through the hot block alone heats it; its conductivity may follow the temperature."""
    tree = document([HOT, COLD], {**AIR, "prescribed_temperature": {"cold.x1": "300 K"}}, times=[0, 1, 2, 3] if transient else None)
    tree["openphysics"] = "0.3/multiphysics.1"
    sigma = {"model": "linear_resistivity", "reference_conductivity": "1e5 S/m", "reference_temperature": "300 K",
             "resistivity_temperature_coefficient": "0.004 1/K", "valid": {"temperature": ["200 K", "2000 K"]}} if feedback else "1e5 S/m"
    for material, value in (("copper", sigma), ("aluminium", "1e5 S/m")):
        tree["materials"][material]["electrical_conductivity"] = value
    tree["physics"]["dc"] = {"type": "electric.steady3d", "prescribed_electric_potential": {"hot.y0": "40 mV", "hot.y1": "0 V"}}
    tree["couplings"] = {"heating": {"from": "dc.joule_power_density", "to": "heat.heat_source_density", "transfer": "same_mesh"}}
    if feedback:
        tree["couplings"]["back"] = {"from": "heat.temperature", "to": "dc.temperature", "transfer": "same_mesh"}
        tree.setdefault("study", {"type": "single"})["loops"] = [{
            "physics": ["heat", "dc"], "method": "fixed_point", "max_iterations": 60, "relaxation": 1,
            "tolerance": {"port": "heat.temperature", "norm": "max_abs", "value": "1e-6 K"}}]
        if not transient:
            tree["physics"]["dc"]["initial_temperature"] = "300 K"
    return tree


@pytest.mark.parametrize("transient", [False, True], ids=["steady", "transient"])
@pytest.mark.parametrize("feedback", [False, True], ids=["one way", "loop"])
def test_the_heat_of_a_current_is_told_once(transient, feedback):
    result = multiphysics.run(simcase.Document.from_dict(_coupled(transient, feedback)), verbose=False)
    found = [d for d in told(result) if d.path == "physics.heat"]
    assert len(found) == 1 and "hot would be at 3" in found[0].message
    # the heat of the same power given as a source, judged alone
    power = np.asarray(result.results["dc"].electric[-1].joule_power_density if transient else result.results["dc"].joule_power_density)
    hot = np.asarray(result.results["heat"].mesh.regions) == list(result.results["heat"].mesh.region_names).index("hot")
    alone = document([HOT, COLD], {**AIR, "prescribed_temperature": {"cold.x1": "300 K"}, "heat_source_density": {
        "hot": f"{float(np.average(power[hot], weights=result.results['heat'].mesh.volumes()[hot]))!r} W/m^3"}},
        times=[0, 1, 2, 3] if transient else None)
    _single, (single,) = solve(alone)
    kelvin = [float(d.message.split("hot would be at ")[1].split(" K")[0]) for d in (found[0], single)]
    assert abs(kelvin[0] - kelvin[1]) < 0.05 * (kelvin[1] - 300)


def test_the_stress_of_a_heat_over_an_edge_is_told():
    tree = document([HOT, COLD], {**SOURCE, **AIR})
    tree["openphysics"] = "0.3/multiphysics.1"
    for material in tree["materials"].values():
        material.update(youngs_modulus="1e11 Pa", poisson_ratio=0.3, linear_expansion_coefficient="2e-5 1/K")
    tree["physics"]["structure"] = {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K",
                                    "supports": {"hot.x0": "fixed", "cold.x1": "fixed"}}
    tree["couplings"] = {"load": {"from": "heat.temperature", "to": "structure.temperature", "transfer": "same_mesh"}}
    found = told(multiphysics.run(simcase.Document.from_dict(tree), verbose=False))
    assert [d.path for d in found] == ["physics.heat"]
