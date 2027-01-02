# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``bolts``, ``joints`` and ``connections`` of ``mechanics.elasticity3d`` and ``mechanics.modes3d`` documents.

Registered before the implementation: C1 bit-identical to direct engine calls; C3 the tightened force and the locked state
(1e-9); C4 force and moment balance (1e-8); C5 bolt and member as parallel springs (1e-9); C6 the axial frequency of a rod
with a tip mass and a spring (order 1.8, 2e-3); C7 every refusal by code and path; C8 the joint's force by balance (1e-8)
and the warning exactly when it opens; C9 millimetres against metres (1e-9). The published bolted joint (V1) is in
``test_mechanics_connections3d_published.py``. That documents without these keys keep every bit is held by the tests of
the two kinds.
"""
import copy
import gc
import json
import re
import subprocess
import sys

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from galerkin import QuadraticMesh3D  # noqa: E402
from galerkin.stress_recovery import linear_cell_stiffness  # noqa: E402
from galerkin.structural_connections3d import (DistributingLink, PointMass, PointSpring, PretensionSection,  # noqa: E402
                                               RigidLink, solve_connected_elasticity_3d, solve_connected_modes_3d)
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_elasticity3d, mesh3d_from_arrays, mesh3d_to_arrays,  # noqa: E402
                     run, solve_elasticity3d, solve_modes3d)
from simcase.split_regions import split_regions  # noqa: E402

E, RHO = 200e9, 7800.0


def box(name, x, y, z, material="steel"):
    return {"name": name, "type": "box", "material": material,
            **{f"{a}{end}": v for a, pair in zip("xyz", (x, y, z)) for end, v in zip(("min", "max"), pair)}}


def document(features, domain, entry, poisson=0.0, size="8 mm", **material):
    return {"openphysics": "0.3", "name": "connected", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "domain": dict(zip(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"), domain)),
        "background": {"material": None}, "features": features}}},
        "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": poisson, **material}},
        "physics": {"load": entry}, "mesh": {"element_size": size}}


def clamped(poisson=0.0, force="20 kN", **entry):
    """A 10 x 10 mm bolt in a 14 mm hole of two 30 x 30 x 10 mm plates; one rigid link carries both at the top."""
    features = [box("lower", (0, 30), (0, 30), (0, 10)), box("upper", (0, 30), (0, 30), (10, 20)),
                box("hole", (8, 22), (8, 22), (0, 20), None), box("low", (10, 20), (10, 20), (0, 10)),
                box("high", (10, 20), (10, 20), (10, 20))]
    entry = {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"},
             "bolts": {"m": {"between": ["low", "high"], "axial_force": force}},
             "joints": {"flange": {"between": ["lower", "upper"]}},
             "connections": {"links": {"head": {"type": "rigid", "boundaries": ["z1"],
                                                "position": ["15 mm", "15 mm", "20 mm"]}}}, **entry}
    return document(features, (0, 30, 0, 30, 0, 20), entry, poisson)


def pulled(newton, **kwargs):
    data = clamped(**kwargs)
    data["physics"]["load"]["connections"]["links"]["head"]["force"] = ["0 N", "0 N", f"{newton} N"]
    return data


def solve(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def same(a, b):
    assert np.asarray(a).tobytes() == np.asarray(b).tobytes()


def moved_too_little(message):
    return float(re.search(r"loads: what they move comes out about (\d+) % too small", message)[1])


def close(a, b, rel=1e-9):
    assert a == pytest.approx(b, rel=rel, abs=0)


def codes(result, code="W-JOINT-OPENS"):
    return [d.path for d in result.doc.diagnostics if d.code == code]


# ----------------------------------------------------------------------------- C5, C3, C8, C4

KB, KM = E*100e-6/20e-3, E*(900 - 196)*1e-6/20e-3


def test_bolt_and_member_share_the_load_as_parallel_springs():
    result, free = solve(pulled(9000)), solve(clamped())
    state = result.solid.pretension_sections["m"]
    close(state.adjustment, 20e3*(1/KB + 1/KM))
    close(state.axial_force, 20e3 + 9000*KB/(KB + KM))
    close(result.joints["flange"]["normal_force"], -20e3 + 9000*KM/(KB + KM))
    close(result.tightened.pretension_sections["m"].axial_force, 20e3)
    # without a load the document is solved once, and the locked bolt keeps its force
    assert free.solid is free.tightened
    locked = clamped()
    locked["physics"]["load"]["bolts"]["m"] = {"between": ["low", "high"],
                                               "adjustment": f"{free.solid.pretension_sections['m'].adjustment!r} m"}
    held = solve(locked)
    assert held.tightened is None
    close(held.solid.pretension_sections["m"].axial_force, 20e3)
    assert np.max(np.abs(held.displacement - free.displacement)) <= 1e-9*np.max(np.abs(free.displacement))
    entry = result.summary()["bolts"]["m"]
    close(entry["axial_force_change"]["value"], 9000*KB/(KB + KM), 1e-8)
    assert held.summary()["bolts"]["m"]["tightened_axial_force"] is None


def test_every_bolt_keeps_its_own_force():
    """Two bolts in one pair of plates, tightened together to different forces and locked for a load of 1 N."""
    features = [box("lower", (0, 60), (0, 30), (0, 10)), box("upper", (0, 60), (0, 30), (10, 20))]
    for name, at in (("a", 0), ("b", 30)):
        features += [box(f"hole_{name}", (at + 8, at + 22), (8, 22), (0, 20), None),
                     box(f"low_{name}", (at + 10, at + 20), (10, 20), (0, 10)),
                     box(f"high_{name}", (at + 10, at + 20), (10, 20), (10, 20))]
    features.append(box("cap", (0, 60), (0, 30), (20, 30)))
    entry = {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"}, "joints": {"flange": {"between": ["lower", "upper"]}},
             "bolts": {name: {"between": [f"low_{name}", f"high_{name}"], "axial_force": force}
                       for name, force in (("a", "20 kN"), ("b", "5 kN"))},
             "connections": {"links": {"eye": {"type": "distributing", "boundaries": ["z1"], "force": ["0 N", "0 N", "1 N"],
                                               "position": ["30 mm", "15 mm", "30 mm"]}}}}
    result = solve(document(features, (0, 60, 0, 30, 0, 30), entry, 0.3))
    for name, force in (("a", 20e3), ("b", 5e3)):
        assert abs(result.solid.pretension_sections[name].axial_force - force) < 1.0
        close(result.tightened.pretension_sections[name].axial_force, force)
    close(result.joints["flange"]["normal_force"], -25e3, 1e-4)


def test_the_joint_warns_exactly_when_it_opens():
    closed, opened = solve(pulled(9000)), solve(pulled(30000))
    assert closed.joints["flange"]["opens"] is False and codes(closed) == []
    assert closed.joints["flange"]["tensile_area_fraction"] == 0
    assert opened.joints["flange"]["opens"] is True and codes(opened) == ["physics.load.joints.flange"]
    close(opened.joints["flange"]["tensile_area_fraction"], 1.0)
    close(opened.joints["flange"]["normal_force"], -20e3 + 30000*KM/(KB + KM))


def test_a_joint_opens_at_one_edge_while_it_is_still_pressed_together():
    data = pulled(0)
    data["physics"]["load"]["connections"]["links"]["head"]["moment"] = ["0 N m", "150 N m", "0 N m"]
    result = solve(data)
    state = result.joints["flange"]
    assert state["normal_force"] < 0 < state["maximum_normal_stress"]
    assert 0 < state["tensile_area_fraction"] < 0.5
    assert codes(result) == ["physics.load.joints.flange"]
    data["physics"]["load"]["accept"] = {"W-JOINT-OPENS": "known"}
    accepted = solve(data)
    assert [d.acknowledged for d in accepted.doc.diagnostics if d.code == "W-JOINT-OPENS"] == ["known"]


def example(half=12, rope=(0, 0, 500), joints=("flange", "head", "nut"), size="4 mm"):
    """The shipped bolted plates with plates 2 ``half`` mm wide, another force on the rope and only some of its joints."""
    from simcase.examples import EXAMPLES
    data = copy.deepcopy(EXAMPLES["bolted_plates"])
    part, entry = data["geometry"]["components"]["joint"], data["physics"]["load"]
    for feature in part["features"]:
        if feature["name"] in ("lower", "upper"):
            feature.update(xmin=-half, xmax=half, ymin=-half, ymax=half)
        if feature["name"] == "lug":
            feature.update(xmin=half, xmax=half + 8)
    part["domain"].update(xmin=-half - 8, xmax=half + 13, ymin=-half - 8, ymax=half + 8)
    entry["connections"]["links"]["rope"].update(position=[f"{half + 18} mm", "0 mm", "20 mm"], force=[f"{v} N" for v in rope])
    entry["joints"] = {name: entry["joints"][name] for name in joints}
    data["mesh"]["element_size"] = size
    return data


def opened(result):
    return {d.path.split("physics.load.")[1]: d.message for d in result.doc.diagnostics if d.code == "W-JOINT-OPENS"}


def test_the_warning_tells_tightening_from_the_loads():
    alone, both = solve(example(18, (0, 0, 0))), solve(example(18, (0, 0, 3000)))
    before = alone.joints["flange"]
    assert before["opens"] and before["tensile_area_fraction"] == before["tightened_tensile_area_fraction"] > 0.1
    assert before["opened_area_fraction"] == 0
    assert "Tightening causes it, not the loads" in opened(alone)["joints.flange"]
    after = both.summary()["joints"]["flange"]
    assert after["tightened_tensile_area_fraction"] == before["tensile_area_fraction"] and after["opened_area_fraction"] > 0.01
    assert "The loads open another" in opened(both)["joints.flange"]
    # all of it by the loads; and no solve that tightens alone
    pulled_open = solve(pulled(30000))
    assert "The loads cause it" in opened(pulled_open)["joints.flange"]
    assert all("do not rely on axial_force_change" in opened(result)["joints.flange"] for result in (pulled_open, both))
    close(pulled_open.joints["flange"]["opened_area_fraction"], 1.0)
    data = pulled(30000)
    bolt = data["physics"]["load"]["bolts"]["m"]
    del bolt["axial_force"]
    bolt["adjustment"] = "0.01 mm"
    locked = solve(data)
    assert locked.summary()["joints"]["flange"]["opened_area_fraction"] is None
    assert "cannot tell" in opened(locked)["joints.flange"]


def test_a_clamped_face_that_no_joint_names_is_watched():
    sideways = solve(example(rope=(3000, 0, 0), joints=("flange",)))
    assert sideways.joints["flange"]["opens"] is False
    assert list(opened(sideways)) == ["bolts.m10"] and "between lower and nut" in opened(sideways)["bolts.m10"]
    assert "smaller mesh.element_size" in opened(sideways)["bolts.m10"]
    # named, it is the joint's own warning, with the same numbers
    named = solve(example(rope=(3000, 0, 0)))
    assert list(opened(named)) == ["joints.nut"]
    area = f"{100*named.joints['nut']['tensile_area_fraction']:.3g} % of its area"
    assert area in opened(sideways)["bolts.m10"] and area in opened(named)["joints.nut"]


def test_a_part_welded_to_a_clamped_one_is_not_a_clamped_face():
    data = example(joints=("flange",), size="3 mm")
    part, entry = data["geometry"]["components"]["joint"], data["physics"]["load"]
    part["features"].append(box("pad", (-12, 12), (10, 12), (24, 30)))
    entry["connections"]["links"]["rope"].update(boundaries=["pad.z1"], position=["0 mm", "11 mm", "30 mm"])
    result = solve(data)
    pull = result.solid.stress[np.asarray(result.mesh.regions) == list(result.mesh.region_names).index("pad")][:, 2, 2]
    assert pull.max() > 0 and not any("pad" in text for text in opened(result).values())


def test_a_bolt_that_pushes_is_reported():
    data = pulled(-9000, force="0 N")
    result = solve(data)
    assert result.solid.pretension_sections["m"].axial_force < -1000
    assert codes(result, "W-BOLT-PUSHES") == ["physics.load.bolts.m"]
    assert "not tightened (axial_force is 0)" in next(d.message for d in result.doc.diagnostics if d.code == "W-BOLT-PUSHES")
    pressed = solve(pulled(-200000))
    assert "A real bolt cannot push" in next(d.message for d in pressed.doc.diagnostics if d.code == "W-BOLT-PUSHES")
    data["physics"]["load"]["accept"] = {"W-BOLT-PUSHES": "known"}
    accepted = solve(data)
    assert [d.acknowledged for d in accepted.doc.diagnostics if d.code == "W-BOLT-PUSHES"] == ["known"]
    # rounding about zero is no push, and neither is a tight bolt
    assert codes(solve(clamped(force="0 N")), "W-BOLT-PUSHES") == codes(solve(pulled(-9000)), "W-BOLT-PUSHES") == []


def test_a_bolt_beside_a_tight_one_can_need_a_negative_adjustment():
    holes = [box("hole_a", (8, 22), (8, 22), (0, 20), None), box("hole_b", (53, 67), (8, 22), (0, 20), None)]
    shanks = [box(f"{n}{i}", x, (10, 20), z) for n, x in (("a", (10, 20)), ("b", (55, 65)))
              for i, z in ((1, (0, 10)), (2, (10, 20)))]
    heads = [box("head_a", (6, 24), (6, 24), (20, 26)), box("head_b", (51, 69), (6, 24), (20, 26))]
    plates = [box("lower", (0, 70), (0, 30), (0, 10)), box("upper", (0, 70), (0, 30), (10, 20))]
    between = {"a": {"between": ["a1", "a2"]}, "b": {"between": ["b1", "b2"]}}

    def two(**bolts):
        entry = {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"},
                 "bolts": {name: {**between[name], **bolt} for name, bolt in bolts.items()}}
        return document([*plates, *holes, *shanks, *heads], (0, 70, 0, 30, 0, 26), entry, size="5 mm")
    first = solve(two(a={"axial_force": "25 kN"}, b={"axial_force": "0 N"})).solid
    adjustments = {name: state.adjustment for name, state in first.pretension_sections.items()}
    assert adjustments["b"] < -1e-8 < 0 < adjustments["a"]
    again = solve(two(**{name: {"adjustment": f"{value!r} m"} for name, value in adjustments.items()}))
    close(again.solid.pretension_sections["a"].axial_force, 25e3)
    assert abs(again.solid.pretension_sections["b"].axial_force) < 25e3*1e-9 and codes(again, "W-BOLT-PUSHES") == []


@pytest.mark.parametrize("held, pull", [("lower", 500), ("upper", 0)])
def test_a_support_on_one_part_leaves_the_joints_force_defined(held, pull):
    data = example(joints=("flange",))                     # the rope pulls the upper plate
    data["physics"]["load"]["supports"] = {f"{held}.x0": "fixed"}
    result = solve(data)
    close(result.joints["flange"]["normal_force"], pull - result.solid.pretension_sections["m10"].axial_force, 1e-8)
    data["physics"]["load"]["supports"] = {"lower.x0": "fixed", "upper.x0": "fixed"}
    assert solve(data).joints["flange"]["normal_force"] is None


def loaded_joint():
    """Everything at once: traction, body force, an eccentric link and a spring to ground, Poisson ratio 0.3."""
    data = pulled(4000, poisson=0.3)
    entry = data["physics"]["load"]
    entry["traction"] = {"upper.x1": ["2 MPa", "-1 MPa", "3 MPa"], "lower.x1": ["0 MPa", "0 MPa", "1 MPa"]}
    entry["body_force_density"] = ["1e6 N/m^3", "0 N/m^3", "-2e6 N/m^3"]
    entry["connections"]["links"]["head"].update(boundaries=["high.z1"], position=["15 mm", "18 mm", "35 mm"],
                                                 moment=["3 N m", "0 N m", "-2 N m"])
    entry["connections"]["links"]["pad"] = {"type": "distributing", "boundaries": ["upper.z1"],
                                            "position": ["-10 mm", "15 mm", "15 mm"], "force": ["100 N", "50 N", "0 N"]}
    entry["connections"]["springs"] = {
        "stay": {"between": ["ground", "head"], "translational_spring_stiffness": ["1e4 N/mm", "0 N/mm", "2e4 N/mm"],
                 "rotational_spring_stiffness": ["0 N m", "500 N m", "0 N m"], "position": ["15 mm", "15 mm", "40 mm"]},
        "tie": {"between": ["pad", "head"], "translational_spring_stiffness": ["0 N/mm", "3e3 N/mm", "0 N/mm"]}}
    return data


def test_forces_and_moments_balance():
    result = solve(loaded_joint())
    solid, x = result.solid, result.mesh.nodes
    nodal = solid.applied_force + solid.reaction_force
    force, moment = [nodal], [np.cross(x, nodal)]
    for name, at in (("head", (0.015, 0.018, 0.035)), ("pad", (-0.01, 0.015, 0.015))):
        point = solid.points[name]
        force.append(point.applied_force + point.reaction_force)
        moment.append(np.cross(at, force[-1]) + point.applied_moment + point.reaction_moment)
    stay = solid.springs["stay"]
    force.append(stay.force)
    moment.append(np.cross((0.015, 0.015, 0.04), stay.force) + stay.moment)
    size = np.abs(solid.reaction_force).sum()
    assert np.max(np.abs(np.vstack(force).sum(axis=0))) <= 1e-8*size
    assert np.max(np.abs(np.vstack(moment).sum(axis=0))) <= 1e-8*size*0.03
    summary = result.summary()
    assert np.max(np.abs(summary["force_imbalance"]["values"])) <= 1e-8*size
    assert summary["maximum_residual_force"]["value"] <= 1e-8*size
    # the lists name ground first there, so its side of the spring is given
    np.testing.assert_allclose(summary["connections"]["springs"]["stay"]["force"]["values"], -stay.force, rtol=1e-12)
    # the joint: what the lower plate carries is what its support gives it
    lower = np.unique(result.mesh.tets[result.mesh.regions == result.mesh.region_names.index("lower")])
    volume = 704e-6*10e-3
    given = solid.reaction_force[lower, 2].sum() - 2e6*volume + 1e6*30e-3*10e-3
    close(result.joints["flange"]["normal_force"], -given, 1e-8)


def pushed(x, y=0.0, z=0.0, **joint):
    data = clamped(poisson=0.3)
    entry = data["physics"]["load"]
    entry["connections"]["links"]["head"]["force"] = [f"{x} N", f"{y} N", f"{z} N"]
    entry["joints"]["flange"].update(joint)
    return data


@pytest.mark.parametrize("force", [(3000.0, 0.0, 0.0), (900.0, -1700.0, 2500.0), (0.0, 0.0, 1000.0)])
def test_the_force_along_a_joint_is_what_the_support_takes_from_the_lower_plate(force):
    """The lower plate touches the flange and its support alone, so the engine's reactions there balance the joint."""
    result = solve(pushed(*force))
    mesh, state = result.mesh, result.summary()["joints"]["flange"]
    lower = np.unique(mesh.tets[np.asarray(mesh.regions) == list(mesh.region_names).index("lower")])
    support = np.asarray(result.solid.reaction_force)[lower[mesh.nodes[lower, 2] < 1e-9]].sum(axis=0)
    size = 20e3 + np.abs(force).sum()
    assert abs(state["normal_force"]["value"] + support[2]) < 1e-8*size
    assert abs(state["shear_force"]["value"] - np.hypot(*support[:2])) < 1e-8*size
    assert state["shear_to_normal_ratio"] == pytest.approx(np.hypot(*support[:2])/support[2], rel=1e-6, abs=1e-8)
    # and from the other side of the plane
    turned = pushed(*force)
    turned["physics"]["load"]["joints"]["flange"]["between"] = ["upper", "lower"]
    other = solve(turned).summary()["joints"]["flange"]
    for name in ("normal_force", "shear_force"):
        assert abs(state[name]["value"] - other[name]["value"]) < 1e-8*size


def test_a_joint_slips_beyond_its_friction():
    state = solve(pushed(3000.0)).summary()["joints"]["flange"]
    ratio = state["required_friction_coefficient"]                              # the push is hardly off the centre of pressure
    assert state["shear_to_normal_ratio"] <= ratio < 1.05*state["shear_to_normal_ratio"]
    assert 0.02 < ratio < 0.2
    warned = {k: codes(solve(pushed(3000.0, friction_coefficient=k*ratio)), "W-JOINT-SLIPS") for k in (1 - 1e-6, 1 + 1e-6)}
    assert warned == {1 - 1e-6: ["physics.load.joints.flange"], 1 + 1e-6: []}
    assert codes(solve(pushed(3000.0)), "W-JOINT-SLIPS") == []                  # 0.2 without a value of its own
    result = solve(pushed(3000.0*0.21/ratio))
    message = next(d.message for d in result.doc.diagnostics if d.code == "W-JOINT-SLIPS")
    assert "the limit is 0.2, a usual friction coefficient" in message and "cannot slip" in message
    data = pushed(3000.0, friction_coefficient=0.9*ratio)
    plain = solve(pushed(3000.0))
    same(solve(data).solid.displacement, plain.solid.displacement)
    data["physics"]["load"]["accept"] = {"W-JOINT-SLIPS": "a dowel carries it"}
    assert [d.acknowledged for d in solve(data).doc.diagnostics if d.code == "W-JOINT-SLIPS"] == ["a dowel carries it"]
    for value in (0, -0.1):
        with pytest.raises(DocumentError) as refused:
            solve(pushed(3000.0, friction_coefficient=value))
        assert [d.path for d in refused.value.diagnostics] == ["physics.load.joints.flange.friction_coefficient"]


def test_a_joint_that_nothing_presses_slips_and_one_without_bolts_does_not_say_so():
    data = pushed(3000.0, 0.0, 60e3)
    state = solve(data).summary()["joints"]["flange"]
    assert state["normal_force"]["value"] > 0 and state["shear_to_normal_ratio"] is None
    assert "and nothing presses it" in next(d.message for d in solve(data).doc.diagnostics if d.code == "W-JOINT-SLIPS")
    entry = data["physics"]["load"]
    del entry["bolts"]
    assert codes(solve(data), "W-JOINT-SLIPS") == []


def thin(size, load="100 N", force="5 kN"):
    """A 2 mm plate bolted to a 12 mm block; a force at its free end, 40 mm away, bends it."""
    features = [box("block", (0, 24), (0, 24), (0, 12)), box("plate", (0, 60), (0, 24), (12, 14)),
                box("hole", (7, 17), (7, 17), (0, 14), None), box("low", (8, 16), (8, 16), (0, 12)),
                box("high", (8, 16), (8, 16), (12, 14)), box("head", (5, 19), (5, 19), (14, 19)),
                box("nut", (5, 19), (5, 19), (-5, 0))]
    entry = {"type": "mechanics.elasticity3d", "supports": {"block.x0": "fixed"},
             "bolts": {"m": {"between": ["low", "high"], "axial_force": force}},
             "joints": {"flange": {"between": ["block", "plate"]}},
             "connections": {"links": {"end": {"type": "distributing", "boundaries": ["plate.x1"],
                                               "position": ["60 mm", "12 mm", "13 mm"], "force": ["0 N", "0 N", load]}}}}
    return document(features, (0, 60, 0, 24, -5, 19), entry, 0.3, size)


def test_the_loads_and_the_tightening_are_judged_apart():
    """The bolt's stress is far larger than the load's: judged together they hide a plate that bends 1/3 of what it should."""
    result = solve(thin("3 mm"))
    (found,) = [d for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]
    share = float(re.search(r"loads: what they move comes out about (\d+) % too small", found.message)[1])/100
    moved = [r.points["end"].displacement[2] for r in (result.solid, result.tightened)]
    # the free length as a beam 40 to 44 mm long: the bending alone, so the true motion is larger
    beam = 100.0*0.036**3/(3*200e9*0.024*0.002**3/12)
    assert (moved[0] - moved[1])/beam < 0.75 and share > 0.3 and found.path == "mesh.element_size"
    # the same number from the public estimate; the bolt's stress left in hides the plate
    def ratio(stress):
        (body,) = linear_cell_stiffness(result.mesh, stress=stress, youngs_modulus=200e9, poisson_ratio=0.3)
        return body.deflection_ratio
    apart = ratio(result.solid.stress - result.tightened.stress)
    assert 1 - apart == pytest.approx(share, abs=0.006)
    assert ratio(result.solid.stress) > apart + 0.1
    data = thin("3 mm")
    data["physics"]["load"]["accept"] = {"W-P1-LOCKING": "a first look"}
    assert [d.acknowledged for d in solve(data).doc.diagnostics if d.code == "W-P1-LOCKING"] == ["a first look"]


def pulled_bar(size, **loads):
    """A bar 60 mm long and 10 mm thick, held at one end. ``end`` is pulled a little off the middle: the bar also bends across the pull."""
    links = {"end": {"type": "distributing", "boundaries": ["x1"], "position": ["60 mm", "10 mm", "5.3 mm"], "force": ["1 kN", "0 N", "0 N"]},
             "side": {"type": "distributing", "boundaries": ["y1"], "position": ["30 mm", "20 mm", "5 mm"]}}
    for name, load in loads.items():
        links[name].update(load)
    entry = {"type": "mechanics.elasticity3d", "supports": {"x0": "fixed"}, "connections": {"links": links}}
    return document([box("bar", (0, 60), (0, 20), (0, 10))], (0, 60, 0, 20, 0, 10), entry, 0.3, size)


def test_a_loaded_point_that_moves_wrongly_across_its_force_is_told():
    """The energy, and the motion along the pull, are right within 2 %; the point is 25 % off against ten-node tetrahedra on the same mesh."""
    result = solve(pulled_bar("5 mm"))
    (said,) = [d.message for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]
    share = float(re.search(r"loads: the displacement they give the point end is off by about (\d+) % or more, most of it across its force", said)[1])
    mesh = QuadraticMesh3D(result.mesh)
    held = {(int(n), c): 0.0 for n in np.unique(mesh.tagged_faces["x0"]) for c in range(3)}
    true = solve_connected_elasticity_3d(
        mesh, youngs_modulus=200e9, poisson_ratio=0.3, prescribed_displacement=held, force={"end": (1000.0, 0.0, 0.0)},
        links={"end": DistributingLink("x1", position=(0.06, 0.01, 0.0053))}).points["end"].displacement
    moved = result.solid.points["end"].displacement
    wrong = np.linalg.norm(moved - true)/np.linalg.norm(true)
    assert moved[0] == pytest.approx(true[0], rel=0.03) and wrong > 0.2 and 0.5*wrong < share/100 < 1.1*wrong


def test_the_most_wrong_loaded_point_is_named_and_a_right_one_is_not():
    """Only loaded points are judged: ``side`` carries nothing or 1 N. A bar pulled in its middle and a short block are
    right and say nothing."""
    def said(data):
        return " ".join(d.message for d in solve(data).doc.diagnostics if d.code == "W-P1-LOCKING")
    assert "the point end" in said(pulled_bar("5 mm", side={"force": ["0 N", "1 N", "0 N"]}))
    assert said(pulled_bar("2 mm", end={"position": ["60 mm", "10 mm", "5 mm"]})) == ""
    links = {"top": {"type": "distributing", "boundaries": ["z1"], "position": ["10 mm", "10 mm", "9 mm"], "force": ["1 kN", "200 N", "-1 kN"]}}
    entry = {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"}, "connections": {"links": links}}
    assert said(document([box("block", (0, 20), (0, 20), (0, 8))], (0, 20, 0, 20, 0, 8), entry, 0.3, "1 mm")) == ""


def test_the_check_skips_ten_node_tetrahedra_and_keeps_no_factor():
    from galerkin._connections3d import Connected
    from galerkin.kernels import solve_connected_keeping
    from simcase.mechanics_connections3d import judge_stiffness
    result = solve(pulled_bar("5 mm"))
    alive = [one for one in gc.get_objects() if isinstance(one, Connected)]
    assert not alive and result.model.missing.point[1] == "end"
    mesh = QuadraticMesh3D(result.mesh)
    solid, system = solve_connected_keeping(
        mesh, youngs_modulus=200e9, poisson_ratio=0.3, force={"end": (1000.0, 0.0, 0.0)}, links={"end": DistributingLink("x1", position=(0.06, 0.01, 0.0053))},
        prescribed_displacement={(int(n), c): 0.0 for n in np.unique(mesh.tagged_faces["x0"]) for c in range(3)})
    assert judge_stiffness(result.doc.si["physics"]["load"], system, None, solid) is None


def test_springs_that_hold_the_energy_are_counted():
    """A stout block on soft springs moves as they let it, whatever its elements do."""
    entry = {"type": "mechanics.elasticity3d", "supports": {}, "connections": {
        "links": {"foot": {"type": "rigid", "boundaries": ["z0"], "position": ["10 mm", "10 mm", "0 mm"]},
                  "top": {"type": "distributing", "boundaries": ["z1"], "position": ["10 mm", "10 mm", "20 mm"],
                          "force": ["100 N", "0 N", "0 N"]}},
        "springs": {"mount": {"between": ["foot", "ground"], "translational_spring_stiffness": ["1e4 N/m"]*3,
                              "rotational_spring_stiffness": ["1e3 N m"]*3}}}}
    data = document([box("block", (0, 20), (0, 20), (0, 20))], (0, 20, 0, 20, 0, 20), entry, 0.3, "20 mm")
    assert not any("loads: what they move" in d.message for d in solve(data).doc.diagnostics)
    for name, value in (("translational_spring_stiffness", "1e12 N/m"), ("rotational_spring_stiffness", "1e9 N m")):
        entry["connections"]["springs"]["mount"][name] = [value]*3
    assert any("the share of a load that springs take is off" in d.message for d in solve(data).doc.diagnostics)


def test_a_joint_changes_no_bit_and_matches_the_engine_on_two_sides():
    data = loaded_joint()
    result = solve(data)
    bare = copy.deepcopy(data)
    del bare["physics"]["load"]["joints"]
    without = solve(bare)
    for key, value in without.arrays().items():
        same(value, result.arrays()[key])
    assert codes(without, "I-JOINT-UNCHECKED") == ["physics.load.bolts"] and codes(result, "I-JOINT-UNCHECKED") == []
    # galerkin's bonded pair gives the same force
    data = pulled(4000, poisson=0.3)
    del data["physics"]["load"]["bolts"]
    result = solve(data)
    split = split_regions(result.mesh, {("lower", "upper"): ("a", "b")})
    direct = solve_connected_elasticity_3d(
        split.mesh, youngs_modulus=E, poisson_ratio=0.3, prescribed_displacement=held(split.mesh, "z0"),
        links={"head": RigidLink("z1", position=(0.015, 0.015, 0.02))}, force={"head": (0, 0, 4000)},
        bonded_interfaces=[("a", "b")])
    close(result.joints["flange"]["normal_force"], direct.bond_resultant("a", position=(0, 0, 0)).normal_force, 1e-8)


def test_a_joint_works_without_bolts_and_says_when_its_force_is_not_defined():
    features = [box("lower", (0, 30), (0, 10), (0, 10)), box("upper", (0, 30), (0, 10), (10, 20))]
    entry = {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"}, "traction": {"z1": ["0 MPa", "0 MPa", "2 MPa"]},
             "joints": {"glue": {"between": ["lower", "upper"]}}}
    data = document(features, (0, 30, 0, 10, 0, 20), entry, 0.3)
    result = solve(data)
    close(result.joints["glue"]["normal_force"], 600.0, 1e-8)
    assert type(result.solid).__name__ == "Elasticity3DResult"
    entry["supports"] = {"x0": "fixed"}               # holds both sides: it may push the plates together or apart itself
    result = solve(data)
    assert result.joints["glue"]["normal_force"] is None and result.summary()["joints"]["glue"]["normal_force"] is None
    assert codes(result) == ["physics.load.joints.glue"]


# ----------------------------------------------------------------------------- C1, C9

def held(mesh, *tags):
    return {(int(n), c): 0.0 for tag in tags for n in np.unique(mesh.tagged_faces[tag]) for c in range(3)}


def test_a_document_gives_the_bits_of_the_engine(tmp_path):
    data = pulled(9000, poisson=0.3)
    data["physics"]["load"]["traction"] = {"y1": ["1 MPa", "0 MPa", "0 MPa"]}
    document_ = Document.from_dict(data)
    built = build_thermal3d_mesh(document_)
    mesh = built.mesh
    split = split_regions(mesh, {("low", "high"): ("bolt:m:low", "bolt:m:high")}).mesh
    common = dict(youngs_modulus=dict.fromkeys(mesh.region_names, E), poisson_ratio=dict.fromkeys(mesh.region_names, 0.3),
                  prescribed_displacement=held(split, "z0"), links={"head": RigidLink("z1", position=(0.015, 0.015, 0.02))})
    cut = ("bolt:m:low", "bolt:m:high")
    first = solve_connected_elasticity_3d(split, pretension_sections={"m": PretensionSection(cut, axial_force=20e3)}, **common)
    locked = PretensionSection(cut, adjustment=first.pretension_sections["m"].adjustment)
    direct = solve_connected_elasticity_3d(split, pretension_sections={"m": locked}, force={"head": (0, 0, 9000)},
                                           traction={"y1": (1e6, 0, 0)}, **common)
    path = tmp_path / "joint.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    done = subprocess.run([sys.executable, "-m", "simcase", "run", str(path), "--out", str(tmp_path / "out")],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    with np.load(tmp_path / "out" / "fields.npz") as saved:
        for result in (solve(data), solve_elasticity3d(document_, built, verbose=False)):
            for name in ("displacement", "strain", "stress", "applied_force", "reaction_force", "residual_force", "bond_force"):
                same(result.arrays()[name], getattr(direct, name))
                same(saved[name], getattr(direct, name))
            assert result.solid.pretension_sections["m"].axial_force == direct.pretension_sections["m"].axial_force
    check_elasticity3d(document_, built)


def bracket(size="5 mm", **entry):
    features = [box("arm", (0, 40), (0, 10), (0, 10))]
    entry = {"type": "mechanics.modes3d", "supports": {"x0": "fixed"}, "mode_count": 3, **entry}
    return document(features, (0, 40, 0, 10, 0, 10), entry, 0.3, size, mass_density="7800 kg/m^3")


@pytest.mark.parametrize("order", [1, 2])
def test_modes_give_the_bits_of_the_engine(order, tmp_path):
    """C1, and Q7 at element_order 2: through run, on the mesh read back, and through the command line and its files."""
    inertia = [[2e-5, 1e-6, 0], [1e-6, 3e-5, 0], [0, 0, 3e-5]]
    data = bracket(connections={
        "links": {"motor": {"type": "rigid", "boundaries": ["x1"], "position": ["55 mm", "5 mm", "5 mm"]},
                  "mount": {"type": "distributing", "boundaries": ["arm.z0"], "position": ["20 mm", "5 mm", "-5 mm"]}},
        "springs": {"foot": {"between": ["mount", "ground"], "translational_spring_stiffness": ["0 N/m", "0 N/m", "1e6 N/m"]},
                    "strut": {"between": ["motor", "mount"], "translational_spring_stiffness": ["1e6 N/m", "0 N/m", "0 N/m"]}},
        "point_masses": {"motor": {"mass": "0.2 kg", "rotational_inertia": {"unit": "kg m^2", "values": inertia}}}})
    if order == 2:
        data["physics"]["load"]["element_order"] = 2
    document_ = Document.from_dict(data)
    built = build_thermal3d_mesh(document_)
    mesh = built.mesh if order == 1 else QuadraticMesh3D(built.mesh)
    direct = solve_connected_modes_3d(
        mesh, youngs_modulus={"arm": E}, poisson_ratio={"arm": 0.3}, mass_density={"arm": RHO},
        prescribed_displacement={(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}, mode_count=3,
        links={"motor": RigidLink("x1", position=(0.055, 0.005, 0.005)),
               "mount": DistributingLink("z0", position=(0.02, 0.005, -0.005))},
        springs={"foot": PointSpring("mount", translational_spring_stiffness=(0, 0, 1e6)),
                 "strut": PointSpring("motor", "mount", translational_spring_stiffness=(1e6, 0, 0))},
        point_masses={"motor": PointMass(mass=0.2, rotational_inertia=inertia)})
    read_back = mesh3d_from_arrays(mesh3d_to_arrays(built, document_), document_)
    for result in (solve(data), solve_modes3d(document_, built, verbose=False), solve_modes3d(document_, read_back, verbose=False)):
        same(result.frequency, direct.frequency)
        same(result.mass_normalized_displacement, direct.mass_normalized_displacement)
        assert result.field_layout == f"modes3d-p{order}-node-regions-v1" and len(result.node_coordinates) == mesh.num_nodes
    path = tmp_path / "motor.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    done = subprocess.run([sys.executable, "-m", "simcase", "run", str(path), "--out", str(tmp_path / "out")], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    with np.load(tmp_path / "out" / "fields.npz") as saved:
        same(saved["frequency"], direct.frequency)
        same(saved["mass_normalized_displacement"], direct.mass_normalized_displacement)
    summary = result.summary()["connections"]
    assert summary["point_masses"]["motor"]["mass"] == {"value": 0.2, "unit": "kg"}


def test_frequencies_far_too_high_say_so_once():
    """The bracket on linear tetrahedra gave 593.8 Hz without a word; ten-node tetrahedra give 410 Hz. A long arm warns by its shape. Both are told
    that element_order 2 removes it, and there neither warns (Q10)."""
    from simcase import examples

    def told(data):
        return [d for d in solve(data).doc.diagnostics if d.code == "W-P1-LOCKING"]

    shipped = examples.document("motor_bracket_modes")
    assert not told(shipped)                                             # on ten-node tetrahedra
    del shipped["physics"]["vibration"]["element_order"]
    shipped["mesh"] = {"element_size": "5 mm"}
    shipped["physics"]["vibration"]["accept"] = {"W-P1-LOCKING": "the mesh of this check"}
    found, = told(shipped)
    assert found.path == "mesh.element_size" and "stress jumps" in found.message and found.acknowledged == "the mesh of this check"
    del shipped["physics"]["vibration"]["accept"]
    found, = told(shipped)
    assert found.severity == "warning" and "smaller elements" in found.message
    tip = {"links": {"tip": {"type": "rigid", "boundaries": ["x1"], "position": ["40 mm", "5 mm", "5 mm"]}}}
    slender, = told(bracket(connections=tip))
    assert slender.path == "mesh.element_size" and "mesh.element_size of at most" in slender.message
    assert "Set element_order to 2, or smaller elements" in found.message and "or element_order 2" in slender.message
    assert not any("Quadratic" in d.message for d in (found, slender))
    quadratic = bracket(connections=tip, element_order=2)
    shipped["physics"]["vibration"]["element_order"] = 2
    assert not told(shipped) and not told(quadratic)


#: scikit-fem on ten-node tetrahedra, 2 mm, the same link, mass and spring; twenty-seven-node cells of another program give 411, 803, 2431, 3703 Hz
BRACKET = (410., 802., 2426., 3702.)


def test_the_bracket_on_ten_node_tetrahedra_has_the_independent_frequencies():
    """Q6."""
    from simcase import examples
    found = solve(examples.document("motor_bracket_modes")).frequency
    print("bracket", found, found/np.array(BRACKET) - 1)
    assert np.max(np.abs(found/np.array(BRACKET) - 1)) <= 0.02


def test_a_thin_plate_with_a_link_warns_as_one_without():
    """Q10: long ten-node tetrahedra through a plate held on its sides."""
    def said(**more):
        features = [{"name": "sheet", "type": "layers", "z0": 0, "layers": [{"name": "sheet", "thickness": 1, "material": "steel"}]}]
        entry = {"type": "mechanics.modes3d", "supports": dict.fromkeys(("left", "right", "bottom", "top"), "fixed"), "mode_count": 1, "element_order": 2, **more}
        data = document(features, (0, 100, 0, 100, 0, 1), entry, 0.3, "20 mm", mass_density="7800 kg/m^3")
        return [d for d in solve(data).doc.diagnostics if d.code.startswith("W-P")]
    plain, = said()
    linked, = said(connections={"links": {"p": {"type": "distributing", "boundaries": ["z1"], "position": ["50 mm", "50 mm", "10 mm"]}},
                                "point_masses": {"p": {"mass": "0.01 kg"}}})
    assert plain.code == linked.code == "W-P2-THIN-PLATE" and plain.path == linked.path == "mesh.element_size"


@pytest.mark.parametrize("load", ["springs", "point_masses"])
def test_the_spread_of_a_distributing_link_counts_every_ten_node_dof(load, monkeypatch):
    """Q11: refused before the solve, by the nodes that the spring or the mass couples."""
    import galerkin.structural_connections3d as engine
    monkeypatch.setattr(engine, "solve_connected_modes_3d", None)
    connections = {"links": {"p": {"type": "distributing", "boundaries": ["z1"], "position": ["20 mm", "5 mm", "12 mm"]}},
                   "springs": {"s": {"between": ["p", "ground"], "translational_spring_stiffness": ["1 N/mm"]*3}},
                   "point_masses": {"p": {"mass": "0.1 kg"}}}
    connections = {"links": connections["links"], load: connections[load]}
    with pytest.raises(DocumentError) as refused:
        solve(bracket("1.6 mm", connections=connections, element_order=2))
    assert refused.value.code == "E-MESH-COUNT" and refused.value.path == "physics.load.connections.links.p.boundaries"
    with pytest.raises(TypeError):                                       # the vertices alone are few enough: linear elements reach the solver
        solve(bracket("1.6 mm", connections=connections))


def in_metres(value, key=None):
    if isinstance(value, dict):
        return {k: in_metres(v, k) for k, v in value.items()}
    if isinstance(value, list):
        return [in_metres(v, key) for v in value]
    if isinstance(value, str) and value.endswith(" mm"):
        return f"{float(value[:-3])/1000!r} m"
    if isinstance(value, str) and value.endswith(" N/mm"):
        return f"{float(value[:-5])*1000!r} N/m"
    if isinstance(value, str) and value.endswith(" kN"):
        return f"{float(value[:-3])*1000!r} N"
    return value


def test_millimetres_and_metres_give_one_answer():
    a, b = solve(loaded_joint()), solve(in_metres(loaded_joint()))
    assert np.max(np.abs(a.displacement - b.displacement)) <= 1e-9*np.max(np.abs(a.displacement))
    close(a.solid.pretension_sections["m"].axial_force, b.solid.pretension_sections["m"].axial_force)


# ----------------------------------------------------------------------------- C6

def test_the_axial_frequency_of_a_rod_with_a_tip_mass_and_a_spring():
    from scipy.optimize import brentq
    length, area, mass, spring = 0.04, 1e-4, 0.05, 2e8
    speed = np.sqrt(E/RHO)

    def balance(k):
        return E*area*k*np.cos(k*length) - (mass*(k*speed)**2 - spring)*np.sin(k*length)
    exact = brentq(balance, 1e-3, 0.999*np.pi/length)*speed/(2*np.pi)
    errors, tetrahedra = [], []
    for size in ("10 mm", "5 mm", "2.5 mm"):
        data = bracket(size, mode_count=1, connections={
            "links": {"tip": {"type": "rigid", "boundaries": ["right"], "position": ["40 mm", "5 mm", "5 mm"],
                              "held": ["uy", "uz", "rx", "ry", "rz"]}},
            "springs": {"stop": {"between": ["tip", "ground"], "translational_spring_stiffness": ["2e8 N/m", "0 N/m", "0 N/m"]}},
            "point_masses": {"tip": {"mass": "0.05 kg"}}})
        data["materials"]["steel"]["poisson_ratio"] = 0.0
        data["physics"]["load"]["supports"] = {"left": "fixed"}
        # one layer: the extrude route, whose meshes are cut in half exactly
        data["geometry"]["components"]["c"]["features"] = [
            {"name": "arm", "type": "layers", "z0": 0, "layers": [{"name": "arm", "thickness": 10, "material": "steel"}]}]
        result = solve(data)
        tetrahedra.append(result.mesh.num_tets)
        errors.append(result.frequency[0]/exact - 1)
    assert tetrahedra == [48, 48*8, 48*64]
    orders = np.log2(np.array(errors[:-1])/errors[1:])
    print("errors", errors, "orders", orders)
    assert np.all(orders >= 1.8) and 0 < errors[-1] <= 2e-3


# ----------------------------------------------------------------------------- supports beside connections

def test_a_symmetry_plane_through_the_bolt_gives_the_whole_joint():
    """Half of the clamped joint: the roller holds both copies of the section's nodes, and each is held once."""
    def model(half):
        cut = 15 if half else 30
        features = [box("lower", (0, 30), (0, cut), (0, 10)), box("upper", (0, 30), (0, cut), (10, 20)),
                    box("hole", (8, 22), (8, min(22, cut)), (0, 20), None),
                    box("low", (10, 20), (10, min(20, cut)), (0, 10)), box("high", (10, 20), (10, min(20, cut)), (10, 20)),
                    box("cap", (0, 30), (0, cut), (20, 30))]
        entry = {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed", **({"y1": "roller"} if half else {})},
                 "bolts": {"m": {"between": ["low", "high"], "axial_force": "10 kN" if half else "20 kN"}},
                 "joints": {"flange": {"between": ["lower", "upper"]}}}
        return document(features, (0, 30, 0, cut, 0, 30), entry, 0.0, "2.5 mm")
    half, whole = solve(model(True)), solve(model(False))
    assert half.solid.pretension_sections["m"].adjustment == pytest.approx(
        whole.solid.pretension_sections["m"].adjustment, rel=0.02)
    close(half.joints["flange"]["normal_force"], -10e3, 1e-8)
    assert np.max(np.abs(half.summary()["force_imbalance"]["values"])) < 1e-5
    assert set(half.reaction_force_by_support()) == {"z0", "y1"}


@pytest.mark.parametrize("held", ["support", "held point", "spring to ground"])
@pytest.mark.parametrize("kind", ["mechanics.elasticity3d", "mechanics.modes3d"])
def test_a_slender_part_warns_however_it_is_held(held, kind):
    """Two elements through a bar 10 mm thick and 100 mm long: too stiff in bending. A link holds it as a support does."""
    entry = {"type": kind, "supports": {}}
    links = {}
    if held == "support":
        entry["supports"] = {"x0": "fixed"}
    else:
        links["root"] = {"type": "rigid", "boundaries": ["x0"], "position": ["0 mm", "5 mm", "5 mm"]}
    if held == "held point":
        links["root"]["held"] = ["ux", "uy", "uz", "rx", "ry", "rz"]
    if kind == "mechanics.elasticity3d":
        links["tip"] = {"type": "distributing", "boundaries": ["x1"], "position": ["100 mm", "5 mm", "5 mm"],
                        "force": ["0 N", "0 N", "10 N"]}
    else:
        entry["mode_count"] = 1
        links["tip"] = {"type": "distributing", "boundaries": ["x1"], "position": ["100 mm", "5 mm", "5 mm"]}
    entry["connections"] = {"links": links}
    if held == "spring to ground":
        entry["connections"]["springs"] = {"foot": {"between": ["root", "ground"],
                                                    "translational_spring_stiffness": ["1e9 N/m"]*3,
                                                    "rotational_spring_stiffness": ["1e6 N m"]*3}}
    material = {} if kind == "mechanics.elasticity3d" else {"mass_density": "7800 kg/m^3"}
    result = solve(document([box("bar", (0, 100), (0, 10), (0, 10))], (0, 100, 0, 10, 0, 10), entry, 0.3, "5 mm", **material))
    (said,) = [d.message for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]
    if kind == "mechanics.modes3d":                        # from the mesh and what holds it
        assert "10 mm thick" in said and "reaches 100 mm from its supports" in said
    else:                                                  # from the stress; a cantilever of 2 elements bends about 45 % too little
        assert 30 <= moved_too_little(said) <= 60


def test_short_parts_joined_into_a_long_one_warn_as_one_body():
    """Five bars 18 mm long and 10 mm thick, joined end to end by rigid links: none is slender, the row is."""
    bars = [box(f"b{i}", (22*i, 22*i + 18), (0, 10), (0, 10)) for i in range(5)]
    links = {f"l{i}": {"type": "rigid", "boundaries": [f"b{i}.x1", f"b{i + 1}.x0"], "position": [f"{22*i + 20} mm", "5 mm", "5 mm"]}
             for i in range(4)}
    links["l3"]["force"] = ["0 N", "0 N", "1 N"]
    entry = {"type": "mechanics.elasticity3d", "supports": {"b0.x0": "fixed"}, "connections": {"links": links}}
    (said,) = [d.message for d in solve(document(bars, (0, 106, 0, 10, 0, 10), entry, 0.3, "5 mm")).doc.diagnostics
               if d.code == "W-P1-LOCKING"]
    assert 30 <= moved_too_little(said) <= 65


def test_a_bolt_in_plain_tension_is_not_too_stiff_and_one_that_bends_is():
    """One element across a shank that is only stretched is enough; pushed sideways it bends."""
    assert codes(solve(clamped()), "W-P1-LOCKING") == []
    (said,) = [d.message for d in solve(pushed(3000.0)).doc.diagnostics if d.code == "W-P1-LOCKING"]
    assert moved_too_little(said) >= 5 and "tightening" not in said


def test_two_solves_of_a_bolted_document_warn_of_a_solid_once():
    data = example(size="6 mm")
    part, entry = data["geometry"]["components"]["joint"], data["physics"]["load"]
    for feature in part["features"]:                       # plates 24 mm thick together, 124 mm long, held at one end
        if feature["name"] in ("lower", "upper"):
            feature["xmax"] = 112
        if feature["name"] == "lug":
            feature.update(xmin=112, xmax=120)
    part["domain"]["xmax"] = 125
    entry["connections"]["links"]["rope"]["position"][0] = "130 mm"
    entry["supports"] = {"lower.x0": "fixed", "upper.x0": "fixed"}
    (said,) = [d.message for d in solve(data).doc.diagnostics if d.code == "W-P1-LOCKING"]
    assert said.count("what they move") == said.count("adjustment of the bolts") == 1


def test_springs_and_held_points_can_replace_the_supports():
    data = clamped()
    entry = data["physics"]["load"]
    entry["supports"] = {}
    entry["connections"]["links"]["head"]["held"] = ["ux", "uy", "uz", "rx", "ry", "rz"]
    entry["traction"] = {"low.z0": ["0 MPa", "0 MPa", "-10 MPa"]}               # the shank's free end pulls 1 kN
    entry["bolts"]["m"] = {"between": ["low", "high"], "adjustment": "0.01 mm"}
    result = solve(data)
    close(result.solid.pretension_sections["m"].axial_force, 1000.0, 1e-8)
    close(result.summary()["connections"]["links"]["head"]["reaction_force"]["values"][2], 1000.0, 1e-8)
    modes = bracket(connections={
        "links": {"end": {"type": "rigid", "boundaries": ["x0"], "position": ["0 mm", "5 mm", "5 mm"]}},
        "springs": {"mount": {"between": ["end", "ground"], "translational_spring_stiffness": ["1e5 N/m"]*3,
                              "rotational_spring_stiffness": ["1e3 N m"]*3}}})
    del modes["physics"]["load"]["supports"]
    assert np.all(solve(modes).frequency > 0)


# ----------------------------------------------------------------------------- C7

def refused(change, data=None, code="E-CONTRACT", path="", words=""):
    data = copy.deepcopy(clamped() if data is None else data)
    change(data["physics"]["load"], data)
    with pytest.raises(DocumentError) as err:
        solve(data)
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    found = (errors[0].code, errors[0].path, errors[0].message) if errors else (err.value.code, err.value.path, str(err.value))
    assert found[:2] == (code, "physics.load" + path), found
    assert words in found[2], found[2]


def put(*keys):
    """A change that sets the last of ``keys`` at the path of the others (None deletes)."""
    *path, last, value = keys

    def change(entry, _data):
        for key in path:
            entry = entry[key]
        if value is None:
            del entry[last]
        else:
            entry[last] = value
    return change


HEAD = ("connections", "links", "head")
SPRING = {"between": ["head", "ground"], "translational_spring_stiffness": ["0 N/m", "0 N/m", "1 N/m"]}
REFUSALS = [
    (put("bolts", "m", "between", ["low", "bolt"]), "E-SELECTION-UNKNOWN", ".bolts.m.between[1]", "lower"),
    (put("joints", "flange", "between", ["low", "x"]), "E-SELECTION-UNKNOWN", ".joints.flange.between[1]", ""),
    (put(*HEAD, "boundaries", ["z9"]), "E-SELECTION-UNKNOWN", ".connections.links.head.boundaries[0]", ""),
    (put(*HEAD, "boundaries", ["lower.z1"]), "E-CONTRACT", ".connections.links.head.boundaries[0]", "inside"),
    (put("connections", "springs", {"s": {**SPRING, "between": ["head", "foot"]}}), "E-SELECTION-UNKNOWN",
     ".connections.springs.s.between[1]", "ground"),
    (put("bolts", "m", "between", ["low", "low"]), "E-CONTRACT", ".bolts.m.between", "different"),
    (put("bolts", "m", "between", ["low", "upper"]), "E-CONTRACT", ".bolts.m.between", "share no face"),
    (put("joints", "flange", "between", ["low", "upper"]), "E-CONTRACT", ".joints.flange.between", "share no face"),
    (put("joints", "flange", "between", ["high", "low"]), "E-CONTRACT", ".joints.flange.between", "bolt m"),
    (put("bolts", "m", "adjustment", "0.1 mm"), "E-CONTRACT", ".bolts.m", "not both"),
    (put("bolts", "m", "axial_force", None), "E-CONTRACT", ".bolts.m", "axial_force"),
    (put("bolts", "m", "axial_force", "-1 kN"), "E-DOMAIN", ".bolts.m.axial_force", "tension"),
    (put("bolts", "m", "order", 1), "E-CONTRACT", ".bolts.m.order", "no difference"),
    (put("tightening_sequence", ["m"]), "E-CONTRACT", ".tightening_sequence", "no difference"),
    (put(*HEAD, "held", ["ux", "ux"]), "E-CONTRACT", ".connections.links.head.held", "twice"),
    (put("connections", "links", "head", {"type": "distributing", "boundaries": ["z1"], "position": ["0 mm"]*3,
                                          "held": ["ux"]}), "E-CONTRACT", ".connections.links.head.held", "follows its faces"),
    (put(*HEAD, "position", ["0 mm", "0 mm"]), "E-VALUE-FORM", ".connections.links.head.position", "three"),
    (put("connections", "links", "ground", {"type": "rigid", "boundaries": ["z1"], "position": ["0 mm"]*3}), "E-CONTRACT",
     ".connections.links.ground", "another name"),
    (put("connections", "springs", {"s": {**SPRING, "between": ["head", "head"]}}), "E-CONTRACT",
     ".connections.springs.s.between", "different"),
    (put("connections", "springs", {"s": {**SPRING, "translational_spring_stiffness": ["0 N/m"]*3}}), "E-CONTRACT",
     ".connections.springs.s", "positive"),
    (put("connections", "springs", {"s": {**SPRING, "translational_spring_stiffness": ["-1 N/m", "0 N/m", "0 N/m"]}}),
     "E-DOMAIN", ".connections.springs.s.translational_spring_stiffness[0]", ""),
    (put("connections", "springs", {"s": {**SPRING, "axes": [1]}}), "E-CONTRACT", ".connections.springs.s.axes", "x, y and z"),
    (put("connections", "links", {}), "E-KEY-MISSING", ".connections.links", ""),
    (put("connections", "point_masses", {"head": {"mass": "1 kg"}}), "E-CONTRACT", ".connections.point_masses", "no inertia"),
    (put("connections", "bonded_interfaces", []), "E-CONTRACT", ".connections.bonded_interfaces", "bonded already"),
    (put(*HEAD, "prescribed_displacement", {"x": "1 mm"}), "E-CONTRACT",
     ".connections.links.head.prescribed_displacement", "held"),
    (put("supports", {"x0": "roller", "z0": "fixed"}), "E-CONTRACT", ".connections.links.head.boundaries", "support 'x0'"),
    (put("connections", "links", "side", {"type": "rigid", "boundaries": ["x1"], "position": ["0 mm"]*3}), "E-CONTRACT",
     ".connections.links.side.boundaries", "rigid link head"),
    (put("connections", "links", "side", {"type": "rigid", "boundaries": ["low.x0"], "position": ["0 mm"]*3}), "E-CONTRACT",
     ".connections.links.side.boundaries", "bolt m"),
    (put("connections", "links", "side", {"type": "distributing", "boundaries": ["low.x0"], "position": ["0 mm"]*3}),
     "E-CONTRACT", ".connections.links.side.boundaries", "bolt m"),
    (put("supports", {"z0": "fixed", "low.x0": "fixed", "high.x0": "fixed"}), "E-CONTRACT", ".bolts.m.between", "both sides"),
]


@pytest.mark.parametrize("change, code, path, words", REFUSALS)
def test_refusals(change, code, path, words):
    refused(change, code=code, path=path, words=words)


def test_a_load_on_a_held_component_is_refused():
    data = pulled(100)
    refused(put(*HEAD, "held", ["uz"]), data, path=".connections.links.head.force", words="held keeps at zero")


def test_an_untightened_part_that_only_a_bolt_holds_is_refused():
    """The lower half of the shank hangs on the section alone: it can slide while the bolt is tightened."""
    data = clamped()
    data["physics"]["load"]["supports"] = {"lower.z0": "fixed"}
    del data["physics"]["load"]["connections"]
    with pytest.raises(DocumentError) as err:
        solve(data)
    assert err.value.path == "physics.load.supports" and "free" in str(err.value)


def test_the_engine_counts_free_motions_with_connections():
    def change(entry, _data):
        entry["supports"] = {"low.z0": "fixed"}
        entry["connections"]["links"]["head"]["boundaries"] = ["high.z1"]
    refused(change, path=".supports", words="7 free motions")


def test_a_bolt_without_a_gap_and_a_bent_section_are_refused():
    def tight(_entry, data):
        data["geometry"]["components"]["c"]["features"][2].update(xmin=10, xmax=20, ymin=10, ymax=20)
    refused(tight, path=".bolts.m.between", words="lower, upper is bonded")

    data = clamped()
    features = data["geometry"]["components"]["c"]["features"]
    features[3:] = [box("low", (10, 20), (10, 20), (0, 20)), box("high", (12, 18), (12, 18), (15, 20))]
    refused(lambda *_: None, data, path=".bolts.m.between", words="one plane")


def test_orthotropic_materials_and_sizes_are_refused(monkeypatch):
    from simcase import mechanics3d, mechanics_connections3d
    data = clamped()
    data["materials"]["steel"] = {"orthotropic": {"youngs_modulus": ["200 GPa"]*3, "poisson_ratio": [0.3]*3,
                                                  "shear_modulus": ["70 GPa"]*3}}
    with pytest.raises(DocumentError) as err:
        solve(data)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "materials.steel.orthotropic")
    for key in ("bolts", "joints", "connections"):
        data = clamped()
        data["mesh"]["element_type"] = "hexahedron"
        entry = data["physics"]["load"]
        entry["element_order"] = 1
        for other in {"bolts", "joints", "connections"} - {key}:
            del entry[other]
        with pytest.raises(DocumentError) as err:
            solve(data)
        assert (err.value.code, err.value.path) == ("E-CONTRACT", "mesh.element_type"), key
    data = clamped()
    data["physics"]["load"]["connections"]["links"]["head"]["type"] = "distributing"
    data["physics"]["load"]["connections"]["springs"] = {"s": SPRING}
    monkeypatch.setattr(mechanics_connections3d, "MAXIMUM_SPREAD_NODES", 10)
    refused(lambda *_: None, data, "E-MESH-COUNT", ".connections.links.head.boundaries", "at most 10")
    monkeypatch.setattr(mechanics3d, "MAXIMUM_FACTORED_UNKNOWNS", 300)
    with pytest.raises(DocumentError) as err:
        solve(clamped())
    assert (err.value.code, err.value.path) == ("E-MESH-COUNT", "mesh.element_size")


@pytest.mark.parametrize("key, value, code, words", [
    ("bolts", {"m": {"between": ["a", "b"], "axial_force": "1 kN"}}, "E-KEY-UNKNOWN", "does not change the frequencies"),
    ("joints", {"j": {"between": ["a", "b"]}}, "E-KEY-UNKNOWN", "elasticity3d"),
])
def test_modes_refuse_what_belongs_to_a_static_solve(key, value, code, words):
    refused(put(key, value), bracket(), code, f".{key}", words)


def test_modes_refuse_loads_and_impossible_bodies():
    link = {"type": "rigid", "boundaries": ["x1"], "position": ["40 mm", "5 mm", "5 mm"]}
    refused(put("connections", {"links": {"tip": {**link, "force": ["1 N"]*3}}}), bracket(),
            path=".connections.links.tip.force", words="unloaded")
    for inertia, words in (([[1, 0, 0], [0, 1, 0], [0, 0, 3]], "rigid body"), ([[1, 1, 0], [0, 1, 0], [0, 0, 1]], "symmetric")):
        refused(put("connections", {"links": {"tip": link}, "point_masses": {
            "tip": {"mass": "1 kg", "rotational_inertia": {"unit": "kg m^2", "values": inertia}}}}), bracket(), "E-DOMAIN",
            ".connections.point_masses.tip.rotational_inertia", words)
    refused(put("connections", {"links": {"tip": link}, "point_masses": {"top": {"mass": "1 kg"}}}), bracket(),
            "E-SELECTION-UNKNOWN", ".connections.point_masses.top", "tip")


# ----------------------------------------------------------------------------- Studio

def test_studio_does_not_run_them_on_the_3d_page():
    from simcase.studio import elasticity3d_runs, modes3d_runs

    class Refused(Exception):
        def __init__(self, status, words, code=None, path=None):
            super().__init__(words)
            self.path = path
    for module, data, key in ((elasticity3d_runs, clamped(), "bolts"), (modes3d_runs, bracket(connections={
            "links": {"tip": {"type": "rigid", "boundaries": ["x1"], "position": ["0 mm"]*3}}}), "connections")):
        with pytest.raises(Refused) as err:
            module.read(data, Refused)
        assert err.value.path == f"physics.load.{key}" and "simcase run" in str(err.value)


# ----------------------------------------------------------------------------- a joint that is twisted, or cannot be judged

def two_bolts(moment, force=(0.0, 0.0), **joint):
    """Two 20 mm plates on two 10 mm square bolts 60 mm apart, 10 kN each, with nuts and heads; the upper plate is twisted
    through a link on its lug, the lower one is held at its foot."""
    features = [box("lower", (0, 100), (0, 40), (0, 20)), box("upper", (0, 100), (0, 40), (20, 40))]
    entry = {"type": "mechanics.elasticity3d", "supports": {"foot.z0": "fixed"}, "bolts": {}, "joints": {"flange": {"between": ["lower", "upper"], **joint}},
             "connections": {"links": {"lug": {"type": "distributing", "boundaries": ["lug.z1"], "position": ["50 mm", "20 mm", "50 mm"],
                                               "force": [f"{force[0]} N", f"{force[1]} N", "0 N"], "moment": ["0 N m", "0 N m", f"{moment} N m"]}}}}
    features += [box("foot", (35, 65), (0, 40), (-20, 0)), box("lug", (35, 65), (0, 40), (40, 50))]
    for name, x in (("a", 20), ("b", 80)):
        features += [box(f"hole_{name}", (x - 7, x + 7), (13, 27), (0, 40), None), box(f"low_{name}", (x - 5, x + 5), (15, 25), (-8, 20)),
                     box(f"high_{name}", (x - 5, x + 5), (15, 25), (20, 48)), box(f"nut_{name}", (x - 10, x + 10), (10, 30), (-8, 0)),
                     box(f"head_{name}", (x - 10, x + 10), (10, 30), (40, 48))]
        entry["bolts"][name] = {"between": [f"low_{name}", f"high_{name}"], "axial_force": "10 kN"}
    return document(features, (0, 100, 0, 40, -20, 50), entry, 0.3)


def test_the_moment_that_twists_a_joint_counts():
    """100 N m on two bolts 60 mm apart ask 1.67 kN of each: 0.167 of their 10 kN, were they points. As forces they cancel."""
    result = solve(two_bolts(100.0, friction_coefficient=0.15))
    state = result.summary()["joints"]["flange"]
    assert state["shear_to_normal_ratio"] < 0.002 and 0.15 < state["required_friction_coefficient"] < 0.167
    [message] = [d.message for d in result.doc.diagnostics if d.code == "W-JOINT-SLIPS"]
    assert "a moment of" in message and "the limit is 0.15, its friction_coefficient" in message
    # the same from the other side of the plane
    turned = two_bolts(100.0, friction_coefficient=0.17)
    turned["physics"]["load"]["joints"]["flange"]["between"] = ["upper", "lower"]
    other = solve(turned)
    assert codes(other, "W-JOINT-SLIPS") == []
    other = other.summary()["joints"]["flange"]
    for name in ("twisting_moment", "required_friction_coefficient"):
        a, b = (one[name]["value"] if isinstance(one[name], dict) else one[name] for one in (state, other))
        assert a == pytest.approx(b, rel=1e-6)


def test_force_and_moment_together_need_more_friction_than_either():
    needed = [solve(two_bolts(m, (0.0, f))).summary()["joints"]["flange"]["required_friction_coefficient"]
              for m, f in ((60.0, 0.0), (0.0, 3000.0), (60.0, 3000.0))]
    assert max(needed[:2]) < needed[2] < needed[0] + needed[1]


def test_the_friction_a_plane_needs():
    from scipy.optimize import linprog

    from simcase.mechanics_connections3d import friction_needed
    # two points: a couple, a force through the middle, and a force on one of them that the other cannot help with
    pair, press = np.array([[-1.0, 0.0], [1.0, 0.0]]), np.array([2.0, 2.0])
    assert friction_needed(pair, press, [[0, -1.0], [0, 1.0]]) == pytest.approx(0.5, rel=1e-6)
    assert friction_needed(pair, press, [[1.0, 0], [1.0, 0]]) == pytest.approx(0.5, rel=1e-6)
    assert friction_needed(pair, press, [[0, 0], [0, 1.0]]) == pytest.approx(0.5, rel=1e-6)
    assert friction_needed(pair, press, np.zeros((2, 2))) == 0
    # a uniformly pressed disc of radius R holds a moment of 2/3 mu N R, a square of side a 0.3826 mu N a
    line = (np.arange(200) + 0.5)/100 - 1
    square = np.stack(np.meshgrid(line, line), axis=-1).reshape(-1, 2)
    disc = square[np.hypot(*square.T) < 1]
    for points, arm in ((disc, 2/3), (square, 2*0.382598)):
        along = np.zeros_like(points)
        along[0], along[-1] = (0, 1), (0, -1)
        moment = abs(float(np.sum(points[:, 0]*along[:, 1])))
        assert friction_needed(points, np.full(len(points), 1/len(points)), along) == pytest.approx(moment/arm, rel=2e-3)
    # against the other side of the theorem, the friction forces themselves, with a polygon for the circle
    rng, angle = np.random.default_rng(4), 2*np.pi*(np.arange(240) + 0.5)/240
    for _ in range(8):
        count = int(rng.integers(3, 9))
        points, press, along = rng.normal(size=(count, 2)), rng.uniform(0.01, 1, count), rng.normal(size=(count, 2))
        bound = np.zeros((count*240, 2*count + 1))
        for k in range(count):
            bound[k*240:(k + 1)*240, 2*k], bound[k*240:(k + 1)*240, 2*k + 1] = np.cos(angle), np.sin(angle)
            bound[k*240:(k + 1)*240, -1] = -press[k]
        balance = np.zeros((3, 2*count + 1))
        balance[0, :-1:2] = balance[1, 1:-1:2] = 1
        balance[2, :-1:2], balance[2, 1:-1:2] = -points[:, 1], points[:, 0]
        best = linprog(np.eye(2*count + 1)[-1], bound, np.zeros(len(bound)), balance, balance[:, :-1] @ along.ravel(),
                       bounds=[(None, None)]*(2*count + 1)).fun
        assert friction_needed(points, press, along) == pytest.approx(best, rel=3e-4)


def test_a_joint_whose_slip_cannot_be_judged_says_so():
    linked, held = two_bolts(0.0, (0.0, 3000.0)), two_bolts(0.0)
    linked["physics"]["load"]["connections"]["links"]["lug"].update(boundaries=["upper.x1"], position=["100 mm", "20 mm", "30 mm"])
    held["physics"]["load"]["supports"].update({"lower.x0": "roller", "upper.x0": "roller"})
    for data, why in ((linked, "a link acts on nodes at the edge"), (held, "supports act on both parts at the edge")):
        result = solve(data)
        state = result.summary()["joints"]["flange"]
        assert state["shear_force"] is None and state["required_friction_coefficient"] is None and state["twisting_moment"] is None
        [note] = [d for d in result.doc.diagnostics if d.code == "I-JOINT-UNCHECKED"]
        assert note.path == "physics.load.joints.flange" and why in note.message and "not judged" in note.message
    assert codes(solve(clamped()), "I-JOINT-UNCHECKED") == []
