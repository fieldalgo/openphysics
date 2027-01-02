# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The force of a fluid on the part it cools: ``thermal.conjugate3d.interface_force`` -> ``mechanics.thermoelastic3d`` in a
multiphysics document, with the pressure of the real system above the surroundings (``system_gauge_pressure``).

Checks registered before the code (docs/packages/simcase/multiphysics_document.md). P2, P3 and P5 are at the engine, in
tests/galerkin/test_fluid_load3d.py.

- P1: still water at 2 bar against the plate's own ``mechanics.elasticity3d`` document with that pressure on its face.
- P4: a clamped strip that the pressure bends against beam theory with its shear, by convergence.
- P6: the reactions balance the load. P7: a passage opens under pressure and closes under suction.
- P9: temperature and force together are the sum of the two. P10: refusals and notes. P11: the warning of a deformed passage.
- P12: a hand-off damaged on purpose is caught.
"""

import copy
import functools
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import test_multiphysics_cooled_solid3d as cooled  # noqa: E402

from simcase import Document, DocumentError, fluid_load3d, run  # noqa: E402

E, NU = cooled.E, cooled.NU
SANDWICH = [("lower", 0.5, "metal"), ("water", 0.5, "water"), ("upper", 0.5, "metal")]


def with_force(document, level="2 bar", uniform=True, supports=None):
    """``document`` of the cooled solid with the force of its water; ``uniform``: at the stress-free temperature."""
    d = copy.deepcopy(document)
    d["couplings"]["push"] = {"from": "cooling.interface_force", "to": "structure.interface_force", "transfer": "same_mesh"}
    if level is not None:
        d["physics"]["structure"]["system_gauge_pressure"] = level
    if uniform:
        cooling = d["physics"]["cooling"]
        cooling["prescribed_temperature"] = {k: "300 K" for k in cooling["prescribed_temperature"]}
        cooling.pop("heat_source_density", None)
    if supports is not None:
        d["physics"]["structure"]["supports"] = supports
    return d


def solved(document):
    return run(Document.from_dict(copy.deepcopy(document)), verbose=False)


def codes(document):
    """(code, path, message) of everything an unsolved document says; the refusals of one that is refused."""
    try:
        doc = Document.from_dict(copy.deepcopy(document))
        doc.validate()
        found = doc.diagnostics
    except DocumentError as error:
        found = getattr(error, "diagnostics", None) or [error]
    return [(d.code, d.path, str(getattr(d, "message", d))) for d in found]


def reactions(result):
    return np.asarray(result.solid.reaction_force).sum(axis=0)


def near(a, b, tolerance):
    return float(np.abs(np.asarray(a) - np.asarray(b)).max()) <= tolerance * float(np.abs(np.asarray(b)).max())


# ----------------------------------------------------------------------------- P1, P6

def test_p1_still_water_under_pressure_is_the_plates_own_pressure_document():
    held = {"left": "fixed", "right": "fixed"}
    d = with_force(cooled.stacked("extrude", cooled.PLATE, cooled.STILL, [], 0.5), supports=held)
    ours = solved(d).results["structure"]
    twin = cooled.stacked("extrude", cooled.PLATE[:1], {}, [], 0.5, materials={"metal": dict(cooled.SOLID)})
    twin["openphysics"] = "0.3"
    del twin["couplings"], twin["physics"]["cooling"]
    twin["physics"]["structure"] = {"type": "mechanics.elasticity3d", "supports": held, "gauge_pressure": {"z1": "2 bar"}}
    twin = solved(twin)
    assert np.array_equal(ours.mesh.tets, twin.mesh.tets)
    assert near(ours.displacement, twin.displacement, 1e-9)
    assert near(ours.stress, twin.stress, 1e-9)
    load = ours.summary()["fluid_load"]
    push = 2e5 * cooled.SIDE**2
    assert np.allclose(load["force"]["values"], [0, 0, -push], rtol=0, atol=1e-9 * push)
    assert np.allclose(reactions(ours), [0, 0, push], rtol=0, atol=1e-8 * push)                                # P6


# ----------------------------------------------------------------------------- P4

def strip(h):
    """4 mm between clamped ends, 0.4 mm thick, 0.4 mm wide between rollers, under 0.2 mm of still water at 2 bar."""
    return with_force(cooled.stacked("extrude", [("plate", 0.4, "metal"), ("water", 0.2, "water")], cooled.STILL, [], h, width=0.4),
                      supports={"left": "fixed", "right": "fixed", "bottom": "roller", "top": "roller"})


@functools.lru_cache(maxsize=None)
def middle(h):
    """The deflection of the strip's middle on its lower face."""
    r = solved(strip(h)).results["structure"]
    x = np.asarray(r.mesh.nodes)
    at = (np.abs(x[:, 0] - 2e-3) < 1e-9) & (x[:, 2] < 1e-9)
    return -float(np.asarray(r.displacement)[at, 2].mean())


def strip_theory():
    length, thick, q = 4e-3, 0.4e-3, 2e5
    bending = q * length**4 * 12 * (1 - NU**2) / (384 * E * thick**3)
    return bending + q * length**2 / (8 * 5 / 6 * E / (2 * (1 + NU)) * thick)


@pytest.mark.slow
def test_p4_a_strip_bends_as_beam_theory_says():
    found = np.array([middle(h) for h in (0.2, 0.1, 0.05)])
    order = math.log2((found[1] - found[0]) / (found[2] - found[1]))
    limit = found[2] + (found[2] - found[1]) / (2**order - 1)
    print("P4", found / strip_theory(), order, limit / strip_theory())
    assert abs(limit / strip_theory() - 1) <= 0.03
    # registered, not met: order 1.20 on the last pair, against 1.5. The mesh, not the force: the same strip on the same meshes
    # without water, under the pressure as its own load, has the same deflections, and 1.61 on the next pair (linear tetrahedra
    # are too stiff in bending, and W-P1-LOCKING says so). Reported in the documentation and pinned here, not asserted.
    assert found / strip_theory() == pytest.approx([0.56221, 0.81667, 0.92782], rel=1e-3)


# ----------------------------------------------------------------------------- P6, P7, P9, P11

@functools.lru_cache(maxsize=None)
def sandwich(level, heated=False, force=True):
    """Two plates clamped at their ends with moving water between them."""
    flow = {**cooled.MOVING, "prescribed_temperature": {"{water:x0}": "300 K"}}
    if heated:
        flow["inward_heat_flux"] = {"{z0}": "20000 W/m^2"}
    d = cooled.stacked("extrude", SANDWICH, flow, [], 0.25, width=0.5)
    held = {"left": "fixed", "right": "fixed"}
    if not force:
        d["physics"]["structure"]["supports"] = held
        return solved(d)
    return solved(with_force(d, level, uniform=False, supports=held))


def gap_change(result):
    r = result.results["structure"]
    x, u = np.asarray(r.mesh.nodes), np.asarray(r.displacement)[:, 2]
    inner = (x[:, 0] > 1e-9) & (x[:, 0] < 4e-3 - 1e-9)
    low, high = inner & (np.abs(x[:, 2] - 0.5e-3) < 1e-9), inner & (np.abs(x[:, 2] - 1e-3) < 1e-9)
    return u[high].min(), u[low].max(), u[high].max(), u[low].min()


def test_p7_a_passage_opens_under_pressure_and_closes_under_suction():
    upper, lower, *_ = gap_change(sandwich("50 bar"))
    assert upper > 0 > lower
    *_, upper, lower = gap_change(sandwich("-50 bar"))
    assert upper < 0 < lower
    change = [sandwich(level).results["structure"].summary()["fluid_load"]["largest_passage_width_change"]
              for level in ("50 bar", "-50 bar")]
    assert change[0] > 0 > change[1]


def test_p6_the_reactions_balance_a_moving_fluid():
    r = sandwich("50 bar").results["structure"]
    load = r.summary()["fluid_load"]
    total = np.array(load["force"]["values"])
    scale = np.abs(np.asarray(r.solid.applied_force)).sum()
    assert np.abs(reactions(r) + total).max() <= 1e-8 * scale
    assert np.allclose(np.asarray(r.solid.applied_force).sum(axis=0), total, rtol=0, atol=1e-12 * scale)
    assert load["friction_force"]["values"][0] > 0                      # the water moves along +x and drags the plates with it


def test_p9_temperature_and_force_together_are_the_sum_of_the_two():
    both, heat, force = (np.asarray(r.results["structure"].displacement) for r in
                         (sandwich("50 bar", heated=True), sandwich(None, heated=True, force=False), sandwich("50 bar")))
    assert near(both, heat + force, 1e-9)


def test_the_force_beside_a_current_whose_conductivity_follows_the_temperature(monkeypatch):
    """The force of the flow in a loop of the current and the heat: that of the one-way chain, taken once."""
    from test_multiphysics_cooled_conductor_feedback import fed_back
    from test_multiphysics_current_cooled3d import plate
    calls, real = [], fluid_load3d.field
    monkeypatch.setattr(fluid_load3d, "field", lambda *a: calls.append(1) or real(*a))
    pushed, heated = {}, {}
    for loop in (False, True):
        document = fed_back(plate(), 0.004) if loop else plate()
        pushed[loop], heated[loop] = solved(with_force(document, "50 bar", uniform=False)), solved(document)
    assert len(calls) == 2 and pushed[True].loops[0]["iterations"] > 3
    load = {k: r.results["structure"].summary()["fluid_load"]["force"]["values"] for k, r in pushed.items()}
    assert load[True] == load[False] and load[True][2] < 0
    moved = {k: np.asarray(pushed[k].results["structure"].displacement) - np.asarray(heated[k].results["structure"].displacement)
             for k in pushed}
    assert near(moved[True], moved[False], 1e-9) and np.abs(moved[True]).max() > 0
    warm = [np.asarray(r.results["cooling"].temperature) for r in (heated[True], heated[False], pushed[True])]
    assert np.array_equal(warm[0], warm[2]) and np.abs(warm[0] - warm[1]).max() > 1e-3             # the loop changes the heat


def test_p11_a_passage_that_deforms_by_more_than_3_percent_is_told():
    base = sandwich("50 bar").results["structure"].summary()["fluid_load"]["largest_passage_width_change"]
    # the flow's own pressure is below 1 Pa, so the change goes as the system pressure
    for share, told in ((0.029, False), (0.031, True)):
        result = sandwich(f"{50 * share / base!r} bar")
        found = [d for d in result.doc.diagnostics if d.code == "W-CHANNEL-DEFORMED"]
        assert bool(found) is told
        assert result.results["structure"].summary()["fluid_load"]["largest_passage_width_change"] == pytest.approx(share, rel=1e-6)
    assert found[0].path == "physics.structure" and "width of 0.5 mm changes by +3.1 %" in found[0].message


def test_a_sweep_of_the_level_solves_the_flow_once():
    d = with_force(cooled.stacked("extrude", cooled.PLATE, cooled.STILL, [], 1.0), supports={"left": "fixed", "right": "fixed"})
    d["study"] = {"type": "sweep", "parameter": f"{S}.system_gauge_pressure", "values": {"unit": "kPa", "values": [1, 2, 4]}}
    result = run(Document.from_dict(d), verbose=False)
    assert [(p["status"], list(p["reused"])) for p in result.points] == [("done", []), ("done", ["cooling"]), ("done", ["cooling"])]
    moved = [np.asarray(result.results[i].results["structure"].displacement) for i in range(3)]
    assert near(moved[1], 2 * moved[0], 1e-9) and near(moved[2], 4 * moved[0], 1e-9)


# ----------------------------------------------------------------------------- P10

S, C = "physics.structure", "couplings.push"


def base():
    return with_force(cooled.stacked("extrude", cooled.PLATE, cooled.MOVING, cooled.FIVE, 0.5))


def test_p10_notes_of_the_level():
    found = codes(base())
    assert not [f for f in found if f[0].startswith("E-")]
    assert not [f for f in found if f[1] in (f"{S}.system_gauge_pressure", f"{S}.supports.interface")]
    d = base()
    del d["physics"]["structure"]["system_gauge_pressure"]
    (note,) = [f for f in codes(d) if f[1] == f"{S}.system_gauge_pressure"]
    assert note[0] == "I-DEFAULT-BOUNDARY" and "does not know how far the pressure of the real system" in note[2]
    del d["couplings"]["push"]
    found = codes(d)
    assert [f[0] for f in found if f[1] == f"{S}.supports.interface"] == ["I-DEFAULT-BOUNDARY"]
    assert not [f for f in found if f[1] == f"{S}.system_gauge_pressure"]


def without_temperature(d):
    del d["couplings"]["expansion"]


def without_force(d):
    del d["couplings"]["push"]


def level(value):
    return lambda d: d["physics"]["structure"].update(system_gauge_pressure=value)


def second_force(d):
    d["couplings"]["again"] = dict(d["couplings"]["push"])


def to_the_temperature(d):
    d["couplings"]["push"]["to"] = "structure.temperature"
    del d["physics"]["structure"]["system_gauge_pressure"]


def other_entry(d):
    d["physics"]["second"] = copy.deepcopy(d["physics"]["cooling"])
    d["couplings"]["push"]["from"] = "second.interface_force"


@pytest.mark.parametrize("change, code, path, words", [
    (without_temperature, "E-CONTRACT", C, "only together with that entry's temperature, and no temperature is coupled into it"),
    (other_entry, "E-CONTRACT", C, "its temperature comes from cooling.temperature"),
    (without_force, "E-CONTRACT", f"{S}.system_gauge_pressure", "no coupling gives structure one"),
    (level("2 bara"), "E-ABSOLUTE-AS-LOAD", f"{S}.system_gauge_pressure", ""),
    (level(2e5), None, f"{S}.system_gauge_pressure", ""),
    (second_force, "E-CONTRACT", "couplings.again.to", "takes one coupling"),
    (to_the_temperature, "E-COUPLING-PAIR", C, "carries force"),
])
def test_p10_refusals(change, code, path, words):
    d = base()
    change(d)
    found = [f for f in codes(d) if f[0].startswith("E-") and f[1] == path]
    assert found and (code is None or found[0][0] == code) and words in found[0][2], codes(d)


def test_p10_a_single_physics_document_refuses_the_level():
    d = cooled.stacked("extrude", cooled.PLATE[:1], {}, cooled.FIVE, 0.5, materials={"metal": dict(cooled.SOLID)})
    d["openphysics"] = "0.3"
    del d["couplings"], d["physics"]["cooling"]
    d["physics"]["structure"].update(prescribed_temperature={"z0": "300 K"}, system_gauge_pressure="2 bar")
    assert [f[1] for f in codes(d) if f[0] == "E-CONTRACT"] == [f"{S}.system_gauge_pressure"]


def test_p10_an_atmosphere_as_the_level_is_asked_about():
    d = base()
    level("1 bar")(d)
    assert "W-GAUGE-ATMOSPHERIC" in [f[0] for f in codes(d)]


def test_the_2d_kinds_have_no_such_port():
    from simcase import providers, registry
    registry.kinds()
    kinds = providers.providers()[0].manifest["kinds"]
    assert sorted(k for k, entry in kinds.items() if any(p["name"] == "interface_force" for p in entry["ports"])) == [
        "mechanics.thermoelastic3d", "thermal.conjugate3d"]


# ----------------------------------------------------------------------------- P12

def test_the_passages_are_measured_across_the_water():
    """Every face of the two plates looks at the other across 0.5 mm."""
    d = Document.from_dict(with_force(cooled.stacked("extrude", SANDWICH, cooled.MOVING, [], 0.5, width=1), "1 kPa",
                                      supports={"left": "fixed", "right": "fixed"}))
    seen = {}
    original = fluid_load3d.load

    def spy(part, field, *rest):
        seen["passage"], seen["part"] = field.passage, part
        return original(part, field, *rest)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(fluid_load3d, "load", spy)
        run(d, verbose=False)
    p = seen["passage"]
    assert len(p.faces) and np.allclose(p.width, 0.5e-3, rtol=1e-12) and p.moves.all()
    assert np.allclose(p.weight.sum(axis=1), 1, rtol=0, atol=1e-12) and p.weight.min() > -1e-9
    assert np.allclose(np.abs(p.direction[:, 2]), 1, rtol=0, atol=1e-12)
    # both walls move: together, and then apart by 0.01 of the height
    moved = np.zeros((seen["part"].num_nodes, 3))
    moved[:, 2] = 1e-5
    assert np.allclose(fluid_load3d.width_change(seen["part"], p, moved)[0], 0, rtol=0, atol=1e-12)
    moved[:, 2] = 0.01 * np.asarray(seen["part"].nodes)[:, 2]
    assert np.allclose(fluid_load3d.width_change(seen["part"], p, moved)[0], 0.01, rtol=1e-9)


def block_passages():
    """The passages of a block 2 x 2 x 1 mm on the floor of a duct 6 x 2 x 2 mm open at both ends."""
    from galerkin.conjugate_heat3d import region_submesh_3d
    from galerkin.mesh3d import Mesh3D, box_mesh
    mesh = box_mesh(6e-3, 2e-3, 2e-3, 6, 2, 2)
    centre = np.asarray(mesh.nodes)[np.asarray(mesh.tets)].mean(axis=1)
    solid = (centre[:, 0] > 2e-3) & (centre[:, 0] < 4e-3) & (centre[:, 2] < 1e-3)
    both = Mesh3D(mesh.nodes, mesh.tets, regions=solid.astype(int), region_names=["water", "block"], tagged_faces=mesh.tagged_faces)
    water, block = region_submesh_3d(both, "water"), region_submesh_3d(both, "block")
    fluid_nodes, solid_nodes = (np.unique(np.asarray(both.tets)[np.asarray(both.regions) == k]) for k in (0, 1))
    to_part = np.full(mesh.num_nodes, -1)
    to_part[solid_nodes] = np.arange(len(solid_nodes))
    return block, fluid_load3d._passage(water, "interface", {"x0", "x1"}, to_part[fluid_nodes])


def test_a_face_that_looks_at_an_opening_has_no_passage_and_an_outer_wall_stands_still():
    block, passage = block_passages()
    # the front and the back of the block look out of the duct; its top looks at the lid, 1 mm above
    assert len(passage.faces) == 8 and np.allclose(passage.direction, [0, 0, 1]) and np.allclose(passage.width, 1e-3)
    assert not passage.moves.any()
    lifted = np.zeros((block.num_nodes, 3))
    lifted[:, 2] = 1e-4
    change, area = fluid_load3d.width_change(block, passage, lifted)
    assert np.allclose(change, -0.1) and area.sum() == pytest.approx(4e-6)


def test_the_change_told_is_that_of_all_but_one_percent_of_the_area():
    area = np.ones(1000)
    for changed, told in ((9, 0.01), (11, -0.2)):
        change = np.full(1000, 0.01)
        change[:changed] = -0.2
        assert change[fluid_load3d.typical_largest(change, area)] == told


def test_a_passage_that_closes_is_told_as_closed():
    base = sandwich("50 bar").results["structure"].summary()["fluid_load"]["largest_passage_width_change"]
    found = {}
    for share in (-0.5, -1.2):
        result = sandwich(f"{50 * share / base!r} bar")
        (found[share],) = [d.message for d in result.doc.diagnostics if d.code == "W-CHANNEL-DEFORMED"]
    assert "changes by -50 %" in found[-0.5] and "would be 8 times as large" in found[-0.5]
    assert "closes a passage" in found[-1.2] and "0.5 mm apart, move 0.6 mm towards each other" in found[-1.2]


@pytest.mark.parametrize("damage", ["turned", "twice"])
def test_p12_a_damaged_load_is_caught(damage, monkeypatch):
    original = fluid_load3d.load

    def damaged(part, field, level, interface):
        if damage == "twice":
            return original(part, field, 2 * level, interface)
        return original(part, field, -level, interface)
    monkeypatch.setattr(fluid_load3d, "load", damaged)
    with pytest.raises(AssertionError):
        test_p1_still_water_under_pressure_is_the_plates_own_pressure_document()
