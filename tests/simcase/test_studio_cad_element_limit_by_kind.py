# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD element limit by kind of run (cad_document_v16.md section 24). A heat or electric run (steady heat,
transient heat, electric, Joule) is refused before meshing only when the estimate passes 1.5 x 900,000 tetrahedra,
and on its mesh past 900,000. A run with a structure in it (structural, thermo-structural, at either element order)
takes 750,000 (600,000 until 2026-12-28), before meshing and on the mesh itself, a mesh kept from a heat run
included. The mesh route builds up to 900,000 and says when the mesh serves heat and electric runs only.

The limits are tested on both sides with the stage 6a plate and the limits scaled down to its counts: the rule
compares counts with numbers, so a plate of a few thousand tetrahedra against a limit of a few thousand is the
same comparison as a part of 900,000 against 900,000, without meshing 900,000. What the scaled limits do not show
(the mesher's point cap at 900,000 and the time of such a mesh) is in the last two tests. The tests need the CAD
worker and the compiled mesher, and are skipped without them.
"""
import copy
import math

import pytest

from simcase import DEFAULT_ELEMENT_COUNT_LIMIT
from simcase.studio import cad_heat, cad_limits, cad_mesh, cad_study

import test_studio_cad_order2 as plate
from test_studio_cad_limits import plate_run
from test_studio_cad_order2 import native, order  # noqa: F401  (fixtures)

HEAT_ELECTRIC = (["steady_heat"], ["transient_heat"], ["electric"], ["electric", "steady_heat"],
                 ["electric", "transient_heat"], ["heat_run_order2"])   # cad_document_v16.md section 28
STRUCTURE = (["structural"], ["steady_heat", "structural"], ["transient_heat", "structural"], ["structural_p2"],
             ["steady_heat_p2", "structural_p2"])


def test_the_limits_by_kind_of_run():
    assert cad_mesh.HEAT_ELECTRIC_LIMIT == 900_000 and cad_mesh.BEFORE_MESHING_ALLOWANCE == 1.5
    assert DEFAULT_ELEMENT_COUNT_LIMIT == 600_000                      # other 3D documents keep theirs
    for kinds in HEAT_ELECTRIC:
        assert cad_mesh.element_limits(kinds) == (1_350_000, 900_000), kinds
    for kinds in STRUCTURE:
        assert cad_mesh.element_limits(kinds) == (750_000, 750_000), kinds
    assert cad_mesh.element_limits(None) == (1_350_000, 900_000)       # the mesh route and the count
    assert cad_mesh.COUNT_STOP == 1_350_000                            # every run counts as far


def test_every_solve_kind_is_one_or_the_other():
    assert set(cad_limits.TIME_SLOPES) | set(cad_limits.TIME_SLOPES_P2) == \
        {k for kinds in HEAT_ELECTRIC + STRUCTURE for k in kinds}


@pytest.fixture
def scaled(native, monkeypatch):
    """The plate's whole count at h 2 mm, and a function that sets the heat and electric limit and the structure's
    (the count stopping where the largest of them stops)."""
    cad_mesh._counts.clear()
    prepared = prepared_plate()
    estimate, refusal = cad_mesh.limits_before_meshing(prepared)
    assert refusal is None

    def limits(heat_electric=None, structure=None):
        if heat_electric is not None:
            monkeypatch.setattr(cad_mesh, "HEAT_ELECTRIC_LIMIT", heat_electric)
        if structure is not None:
            monkeypatch.setattr(cad_mesh, "STRUCTURE_LIMIT", structure)
        monkeypatch.setattr(cad_mesh, "COUNT_STOP", cad_mesh.BEFORE_MESHING_ALLOWANCE * cad_mesh.HEAT_ELECTRIC_LIMIT)
        cad_mesh._counts.clear()
    yield estimate, limits
    cad_mesh._counts.clear()


def prepared_plate():
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(plate.FIXTURES["plate"]))
    assert refusal is None
    prepared, refusal = cad_mesh.prepare(dict(doc, materials=[], bodies=[], interfaces=[]), 2.0, None)
    assert refusal is None, refusal
    return prepared


@pytest.mark.parametrize("kinds", HEAT_ELECTRIC, ids="+".join)
def test_a_heat_or_electric_run_is_refused_before_meshing_only_past_one_and_a_half_times_its_limit(scaled, kinds):
    estimate, limits = scaled
    # an estimate over the limit but within 1.5 times it is meshed
    limits(heat_electric=math.ceil(estimate / 1.5), structure=1)
    assert math.ceil(estimate / 1.5) < estimate
    expected, refusal = cad_mesh.limits_before_meshing(prepared_plate(), (kinds, 0))
    assert refusal is None, refusal
    assert expected == pytest.approx(estimate)
    # just under 1.5 times the limit it is not
    limit = math.floor(estimate / 1.5) - 1
    limits(heat_electric=limit)
    _, refusal = cad_mesh.limits_before_meshing(prepared_plate(), (kinds, 0))
    assert refusal["code"] == "CAD_MESH_LIMIT", refusal
    p = refusal["params"]
    assert p["reason"] == "elements" and p["limit"] == limit and p["estimate_limit"] == math.floor(1.5 * limit)
    # the count stops once it passes 1.5 times the limit, so the estimate is the count there, a lower bound
    assert p["whole"] is False and p["estimate"] <= math.ceil(estimate)


@pytest.mark.parametrize("kinds", STRUCTURE, ids="+".join)
def test_a_run_with_a_structure_has_its_own_limit_before_meshing(scaled, kinds):
    estimate, limits = scaled
    limits(heat_electric=10 ** 7, structure=math.ceil(estimate))
    _, refusal = cad_mesh.limits_before_meshing(prepared_plate(), (kinds, 0))
    assert refusal is None or refusal["params"]["reason"] != "elements", refusal
    limits(structure=math.ceil(estimate) - 1)
    _, refusal = cad_mesh.limits_before_meshing(prepared_plate(), (kinds, 0))
    p = refusal["params"]
    assert refusal["code"] == "CAD_MESH_LIMIT" and p["reason"] == "elements", refusal
    assert p["limit"] == math.ceil(estimate) - 1 and "estimate_limit" not in p     # compared with the limit itself


@pytest.fixture
def counted(monkeypatch):
    """A function that answers the check before meshing of a run for a count, without a part: the count is as if kept."""
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "65536")             # the memory limit, which comes after, is not met
    prepared = dict(solid=dict(plc={}), doc={}, settings=dict(h_mm=1.0))
    monkeypatch.setattr(cad_mesh, "_counts_key", lambda prepared: "a count")

    def check(kinds, count):
        monkeypatch.setitem(cad_mesh._counts, "a count", dict(stop=cad_mesh.COUNT_STOP, estimate=float(count), volume=1.0,
                                                              graded_share=0.0, whole=True))
        return cad_mesh.limits_before_meshing(prepared, (kinds, 0, True))
    return check


@pytest.mark.parametrize("kinds", STRUCTURE[:3], ids="+".join)
def test_a_structure_takes_750_000_tetrahedra_and_not_one_more(counted, kinds):
    """Section 24's limit of a run with a structure at its boundary, before meshing and on the mesh, without the allowance of
    the heat and electric runs."""
    assert counted(kinds, 750_000) == (750_000, None)
    estimate, refusal = counted(kinds, 750_001)
    assert estimate is None and refusal["code"] == "CAD_MESH_LIMIT", refusal
    p = refusal["params"]
    assert (p["reason"], p["estimate"], p["limit"]) == ("elements", 750_001, 750_000) and "estimate_limit" not in p
    assert cad_mesh.structure_limit_refusal(kinds, 750_000) is None
    assert cad_mesh.structure_limit_refusal(kinds, 750_001)["params"] == {"reason": "structure_elements",
                                                                          "tetrahedra": 750_001, "limit": 750_000}


@pytest.mark.parametrize("kinds", STRUCTURE[3:], ids="+".join)
def test_order_2_has_the_same_element_limit_before_its_own_limit_of_unknowns(counted, kinds):
    assert counted(kinds, 750_001)[1]["params"]["reason"] == "elements"
    assert counted(kinds, 750_000)[1]["params"]["reason"] == "unknowns"      # 820,000 unknowns, unchanged


@pytest.mark.parametrize("kinds", HEAT_ELECTRIC, ids="+".join)
def test_a_heat_or_electric_run_does_not_have_the_structures_limit(counted, kinds):
    for count in (750_001, 900_001, 1_350_000):
        assert counted(kinds, count) == (count, None)
    p = counted(kinds, 1_350_001)[1]["params"]
    assert (p["reason"], p["limit"], p["estimate_limit"]) == ("elements", 900_000, 1_350_000)
    assert cad_mesh.structure_limit_refusal(kinds, 900_000) is None


def test_the_mesh_limit_is_compared_with_the_mesh_not_the_estimate():
    for kinds in HEAT_ELECTRIC + (None,):
        assert cad_mesh.structure_limit_refusal(kinds, 10 ** 9) is None
    for kinds in STRUCTURE:
        assert cad_mesh.structure_limit_refusal(kinds, 750_000) is None
        refusal = cad_mesh.structure_limit_refusal(kinds, 750_001)
        assert refusal["code"] == "CAD_MESH_LIMIT"
        assert refusal["params"] == {"reason": "structure_elements", "tetrahedra": 750_001, "limit": 750_000}


def test_the_mesher_stops_at_the_heat_and_electric_limit(native, monkeypatch):
    """The mesher's point cap is ceil(900,000 / 4) points, and the mesh it answers is checked against 900,000
    tetrahedra (a structure run then checks its own limit on it). The check is shown on the plate's own answer,
    with the limit at its count and one below."""
    import meshloom
    seen = {}
    real = meshloom.generate3d

    def spy(*args, **kwargs):
        seen["max_points"] = kwargs["max_points"]
        seen["raw"] = real(*args, **kwargs)
        return seen["raw"]
    monkeypatch.setattr(meshloom, "generate3d", spy)
    prepared = prepared_plate()
    inputs = cad_mesh._size_inputs(prepared["doc"])
    built = cad_mesh.build(prepared["solid"], inputs, prepared["settings"])
    assert seen["max_points"] == cad_mesh.point_cap(900_000)
    tetrahedra = len(seen["raw"]["tetrahedra"])
    assert tetrahedra == len(built["tetrahedra"])
    plc = cad_mesh.Plc(prepared["solid"])
    sizes = cad_mesh.SizeField(inputs, plc, prepared["settings"]["h_mm"])
    monkeypatch.setattr(cad_mesh, "HEAT_ELECTRIC_LIMIT", tetrahedra)
    cad_mesh._checked(prepared["solid"], plc, sizes, seen["raw"])
    monkeypatch.setattr(cad_mesh, "HEAT_ELECTRIC_LIMIT", tetrahedra - 1)
    with pytest.raises(cad_mesh.TooLarge):
        cad_mesh._checked(prepared["solid"], plc, sizes, seen["raw"])


def heat_doc():
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(plate.FIXTURES["plate"]))
    assert refusal is None
    return dict(doc, materials=[plate.material()], bodies=[dict(body="body3", material="mat90")], interfaces=[],
                conditions=[dict(id="bc70", kind="fixed_temperature", kelvin=400.0, faces=[plate.LEFT], unresolved=[]),
                            dict(id="bc71", kind="convection", coefficient=50.0, ambient_kelvin=300.0,
                                 faces=[plate.TOP], unresolved=[])])


def structure_doc():
    conditions = plate.AXIAL + [dict(id="bc84", kind="force", fx=1000.0, fy=0, fz=0, faces=[plate.RIGHT])]
    return plate.document(conditions, dict(kind="structural"), element_order=1)


def test_a_mesh_kept_from_a_heat_run_does_not_pass_into_a_structure_run(native, order, monkeypatch):
    """The same plate, meshed once: the heat run makes and keeps the mesh, and a structure run on that kept mesh is
    refused for its own limit, after meshing, with the mesh's count. The mesh stays kept: an electric run reuses it.
    With the structure's limit at the mesh's count the structure run solves."""
    cad_mesh._cache.clear()
    cad_mesh._counts.clear()
    heat = cad_heat.run(heat_doc(), 2.0, jobs=plate.Jobs())
    assert heat["ok"], heat
    assert len(cad_mesh._cache) == 1
    tetrahedra = next(iter(cad_mesh._cache.values()))["stats"]["tetrahedra"]
    # the estimate passes (the structure's limit before meshing is at the estimate), the mesh does not
    estimate, _ = cad_mesh.limits_before_meshing(prepared_plate())
    if math.ceil(estimate) >= tetrahedra:
        pytest.fail(f"the plate's estimate {estimate} is not below its mesh {tetrahedra}: choose another stand-in")
    monkeypatch.setattr(cad_mesh, "STRUCTURE_LIMIT", tetrahedra - 1)
    reply = plate.run(structure_doc())
    assert reply["ok"] is False and reply["code"] == "CAD_MESH_LIMIT", reply
    assert reply["params"] == {"reason": "structure_elements", "tetrahedra": tetrahedra, "limit": tetrahedra - 1}
    assert len(cad_mesh._cache) == 1                                           # kept, not made again
    electric = cad_study.run(plate_run("electric"), "study99", 2.0, None, jobs=plate.Jobs())
    assert electric["ok"], electric
    monkeypatch.setattr(cad_mesh, "STRUCTURE_LIMIT", tetrahedra)
    assert plate.run(structure_doc())["ok"]


def test_a_structure_run_that_makes_a_mesh_over_its_limit_is_refused_and_the_mesh_kept(native, order, monkeypatch):
    cad_mesh._cache.clear()
    cad_mesh._counts.clear()
    estimate, _ = cad_mesh.limits_before_meshing(prepared_plate())
    monkeypatch.setattr(cad_mesh, "STRUCTURE_LIMIT", math.ceil(estimate))
    reply = plate.run(structure_doc())
    kept = list(cad_mesh._cache.values())
    assert len(kept) == 1
    tetrahedra = kept[0]["stats"]["tetrahedra"]
    assert tetrahedra > math.ceil(estimate), "the stand-in needs a mesh larger than its estimate"
    assert reply["params"] == {"reason": "structure_elements", "tetrahedra": tetrahedra, "limit": math.ceil(estimate)}
    assert cad_heat.run(heat_doc(), 2.0, jobs=plate.Jobs())["ok"]                # the heat run takes the kept mesh


def test_the_mesh_route_says_when_a_mesh_serves_heat_and_electric_runs_only(native, monkeypatch):
    cad_mesh._cache.clear()
    cad_mesh._counts.clear()
    doc = heat_doc()
    built = cad_mesh.generate(copy.deepcopy(doc), 2.0, jobs=plate.Jobs())
    assert built["ok"] and built["heat_electric_only"] is False, built
    tetrahedra = built["stats"]["tetrahedra"]
    monkeypatch.setattr(cad_mesh, "STRUCTURE_LIMIT", tetrahedra)
    assert cad_mesh.generate(copy.deepcopy(doc), 2.0, jobs=plate.Jobs())["heat_electric_only"] is False
    monkeypatch.setattr(cad_mesh, "STRUCTURE_LIMIT", tetrahedra - 1)
    again = cad_mesh.generate(copy.deepcopy(doc), 2.0, jobs=plate.Jobs())
    assert again["ok"] and again["reused"] and again["heat_electric_only"] is True


def test_the_count_route_gives_each_limit(native):
    cad_mesh._counts.clear()
    reply = cad_mesh.count(heat_doc(), 2.0)
    assert reply["ok"], reply
    assert (reply["limit"], reply["estimate_limit"], reply["structure_limit"]) == (900_000, 1_350_000, 750_000)


def test_an_estimate_gives_the_limit_of_its_kind_of_run(native, order):
    electric = cad_study.estimate(plate_run("electric"), "study99", 2.0, None)
    assert electric["ok"] and electric["limits"]["tetrahedra"] == 900_000, electric
    heat = cad_study.estimate(heat_doc(), None, 2.0, None)
    assert heat["ok"] and heat["limits"]["tetrahedra"] == 900_000, heat
    structure = cad_study.estimate(structure_doc(), "study99", 2.0, None)
    assert structure["ok"] and structure["limits"]["tetrahedra"] == 750_000, structure
