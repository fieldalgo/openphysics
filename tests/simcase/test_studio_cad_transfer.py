# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studies on different meshes and the field transfer between them (cad_document_v15.md sections 5, 8 to 10):
the test hook of TR7, the resolved settings per part, the meshes and transfers of a run. Needs the pinned CAD
worker and the compiled mesher."""
import copy
import json
import math

import numpy as np
import pytest

from simcase.studio import cad_mesh, cad_study

from test_studio_cad_study import (A, FIXTURES, L, LEFT, POTENTIALS, RIGHT, SIGMA, START, V, document,  # noqa: F401
                                   material, native, run)
from test_studio_cad_structure import AXIAL, unpack
from test_studio_cad_structure import document as structure_document
from test_studio_cad_structure import run as structure_run

END = "body3/extrude2/sketch1/end"


def cylinder():
    from simcase.studio import cad_heat
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(FIXTURES["cylinder"]))
    assert refusal is None, refusal
    return doc


def test_the_plc_reply_hook_sees_every_replay_and_its_settings(native, monkeypatch):
    """TR7's hook (section 13): ``cad_mesh.PLC_REPLY_HOOK`` receives each --plc reply with the part's resolved
    settings and what it returns is the reply the mesh is built from; no route sets it."""
    assert cad_mesh.PLC_REPLY_HOOK is None
    seen = []

    def zero_deviation(solid, settings):
        seen.append(dict(settings))
        solid = copy.deepcopy(solid)
        for c in solid["plc"].get("curved", []):
            c["deviation_mm"] = 0.0
        return solid

    doc = cylinder()
    honest, refusal = cad_mesh.prepare(doc, 2.0, 0.1)
    assert refusal is None, refusal
    curved = honest["solid"]["plc"]["curved"]
    assert curved and all(c["deviation_mm"] > 0 for c in curved)
    monkeypatch.setattr(cad_mesh, "PLC_REPLY_HOOK", zero_deviation)
    injected, refusal = cad_mesh.prepare(doc, 2.0, 0.1)
    assert refusal is None, refusal
    assert seen == [dict(h_mm=2.0, curve_tolerance_mm=0.1)]
    assert all(c["deviation_mm"] == 0.0 for c in injected["solid"]["plc"]["curved"])
    assert cad_mesh.mesh_key(injected)[0] != cad_mesh.mesh_key(honest)[0]      # the key follows the reply


def _structure_doc(study, conditions, version=15):
    return dict(structure_document(conditions, study), version=version)


LINEAR = [dict(id="bc70", kind="fixed_temperature", kelvin=300, faces=[LEFT]),
          dict(id="bc71", kind="fixed_temperature", kelvin=400, faces=[RIGHT])]


def test_one_mesh_studies_keep_the_version_14_estimate_and_record(native):
    """TR8 on C's side: a version 15 document without ``mesh`` estimates and records as version 14 does, apart
    from ``record.document.version``; no ``meshes``, no ``transfers``."""
    study = dict(kind="thermo_structural", reference_kelvin=300)
    old, new = _structure_doc(study, LINEAR + AXIAL, 14), _structure_doc(study, LINEAR + AXIAL)
    a, b = cad_study.estimate(old, "study99", 2.0, None), cad_study.estimate(new, "study99", 2.0, None)
    assert a["ok"] and b == a and "meshes" not in b, (a, b)
    ra, rb = structure_run(old)["record"], structure_run(new)["record"]
    assert "meshes" not in rb and "transfers" not in rb
    assert rb["document"].pop("version") == 15 and ra["document"].pop("version") == 14
    for r in (ra, rb):                                      # a run id is new each run
        r.pop("measured", None), r.pop("run")
    assert json.dumps(ra) == json.dumps(rb)


def test_the_estimate_of_a_study_on_two_meshes(native):
    """Section 8: one entry per mesh in ``meshes``, the largest mesh's counts at the top level."""
    study = dict(kind="thermo_structural", reference_kelvin=300, mesh=dict(h_mm=1.3), heat_mesh=dict(h_mm=2.0))
    reply = cad_study.estimate(_structure_doc(study, LINEAR + AXIAL), "study99", 2.0, None)
    assert reply["ok"], reply
    meshes = reply["meshes"]
    assert [m["parts"] for m in meshes] == [["heat"], ["structure"]]
    assert [m["h_mm"] for m in meshes] == [2.0, 1.3]
    assert all(set(m) == {"parts", "h_mm", "tetrahedra", "nodes"} for m in meshes)
    largest = max(meshes, key=lambda m: m["tetrahedra"])
    assert reply["tetrahedra"] == largest["tetrahedra"] and reply["nodes"] == largest["nodes"]


@pytest.mark.parametrize("heat_mesh, run_tol, path", [
    (dict(h_mm=2.0, curve_tolerance_mm=3.0), None, "/studies/0/heat_mesh/curve_tolerance_mm"),
    (dict(h_mm=0.05), 0.1, "/studies/0/heat_mesh/h_mm"),
])
def test_a_curve_tolerance_above_the_resolved_size_is_refused(native, heat_mesh, run_tol, path):
    """Section 5, at run time: a part's resolved curve tolerance above its resolved h is CAD_RANGE at the field
    that came from the study, before the element limit."""
    study = dict(kind="thermo_structural", reference_kelvin=300, heat_mesh=heat_mesh)
    reply = cad_study.estimate(_structure_doc(study, LINEAR + AXIAL), "study99", 2.0, run_tol)
    assert reply.get("code") == "CAD_RANGE" and reply["path"] == path, reply


def test_a_linear_temperature_crosses_to_a_finer_structure_mesh(native):
    """TR1 on C's side: P1 interpolation reproduces the linear field at every structure node; one
    ``interpolation`` entry, no node outside; ``meshes`` after ``mesh`` and ``transfers`` after ``versions``."""
    study = dict(kind="thermo_structural", reference_kelvin=300, mesh=dict(h_mm=1.3), heat_mesh=dict(h_mm=2.0))
    reply = structure_run(_structure_doc(study, LINEAR + AXIAL))
    assert reply["ok"], reply
    record = reply["record"]
    keys = list(record)
    assert keys.index("meshes") == keys.index("mesh") + 1 and keys.index("transfers") == keys.index("versions") + 1
    meshes = record["meshes"]
    assert [m["parts"] for m in meshes] == [["heat"], ["structure"]]
    assert "field" in meshes[0] and "field" not in meshes[1]
    nodes, T = unpack(record["field"]["nodes_m"], "<f8", 3), unpack(record["field"]["temperature_k"], "<f8")
    exact = 300.0 + 100.0 * nodes[:, 0] / nodes[:, 0].max()
    assert np.abs(T - exact).max() <= 1e-12 * 400.0
    [transfer] = record["transfers"]
    assert transfer["from"] == "heat" and transfer["to"] == "structure" and transfer["field"] == "temperature"
    assert transfer["method"] == "interpolation" and transfer["nodes_outside"] == 0
    assert "transfers_made" not in transfer


def test_a_uniform_joule_heat_crosses_to_the_heat_mesh_exactly(native):
    """TR3a on C's side: the plate under a voltage, electric at h 1 and heat at h 2 mm; the uniform Joule
    density moves with a raw error at most 1e-12 and the rescaled total equals the source's and I² R."""
    fixed = [dict(id="bc94", kind="fixed_temperature", kelvin=300, faces=[LEFT, RIGHT])]
    study = dict(kind="joule", mesh=dict(h_mm=2.0), electric_mesh=dict(h_mm=1.0))
    reply = run(dict(document("plate", POTENTIALS + fixed, study), version=15))
    assert reply["ok"], reply
    record = reply["record"]
    [transfer] = record["transfers"]
    assert (transfer["from"], transfer["to"], transfer["field"], transfer["method"]) == (
        "electric", "heat", "joule_w_m3", "conservative")
    power = SIGMA * A * V ** 2 / L
    assert abs(transfer["relative_error_raw"]) <= 1e-12
    assert transfer["total_target"] == pytest.approx(transfer["total_source"], rel=1e-12)
    assert transfer["total_source"] == pytest.approx(power, rel=1e-9)
    density = unpack(record["field"]["joule_w_m3"], "<f8")
    assert np.abs(density - SIGMA * (V / L) ** 2).max() <= 1e-12 * SIGMA * (V / L) ** 2
    assert record["values"]["heat"]["bodies"]["body3"]["generated_w"] == pytest.approx(power, rel=1e-9)


def test_nodes_outside_within_the_limit_are_accepted(native, monkeypatch):
    """TR6 on C's side: the cylinder's heat at h 2 mm (tolerance 0.1) and its structure at h 1 mm (0.01). The
    structure's nodes on the true surface lie outside the coarse heat mesh's chords, within section 9.4's
    limit, the two PLCs' deviations plus the contact rule."""
    conditions = [dict(id="bc70", kind="fixed_temperature", kelvin=300, faces=[START]),
                  dict(id="bc71", kind="fixed_temperature", kelvin=400, faces=[END]),
                  dict(id="bc81", kind="fixed", faces=[START])]
    study = dict(kind="thermo_structural", reference_kelvin=300, mesh=dict(h_mm=1.0, curve_tolerance_mm=0.01),
                 heat_mesh=dict(h_mm=2.0, curve_tolerance_mm=0.1))
    doc = _structure_doc(study, conditions)
    base = cylinder()
    doc.update(commands=base["commands"], workplanes=base["workplanes"])
    reported = {}

    def seen(solid, settings):
        reported[settings["h_mm"]] = max(c["deviation_mm"] for c in solid["plc"]["curved"])
        return solid

    monkeypatch.setattr(cad_mesh, "PLC_REPLY_HOOK", seen)            # observes, returns the reply unchanged
    reply = structure_run(doc)
    assert reply["ok"], reply
    [transfer] = reply["record"]["transfers"]
    limit = reported[2.0] + reported[1.0] + max(1e-6 * math.hypot(10.0, 10.0, 10.0), 1e-6)
    assert transfer["nodes_outside"] > 0 and 0 < transfer["max_outside_mm"] <= limit


def test_meshes_with_other_bodies_are_refused():
    """Section 9.4: a transfer between meshes whose bodies differ is CAD_TRANSFER ``bodies``, before any point
    is located."""
    from simcase.studio import cad_transfer

    class Mesh:
        def __init__(self, volume, inputs):
            self.bodies = volume

    inputs = dict(meshes=[dict(parts=["heat"], own=False, key="a", deviation_mm={}),
                          dict(parts=["structure"], own=True, key="b", deviation_mm={})])
    meshes = cad_transfer.Meshes([["body3", "body7"], ["body3"]], inputs, Mesh)
    with pytest.raises(cad_transfer.Refused) as caught:
        meshes.interpolate("heat", "structure", np.zeros(4))
    answer = caught.value.answer
    assert answer["code"] == "CAD_TRANSFER"
    assert answer["params"] == {"reason": "bodies", "from": "heat", "to": "structure", "bodies": ["body7"]}


def test_the_advice_of_several_meshes_counts_the_base_once():
    """Section 8: one mesh is version 14's advice; parts on one mesh take the largest term, meshes add their
    terms above the 145 MB base, and a coupled run also takes the coupled sum over each part's own mesh."""
    from simcase.studio import cad_limits as lim
    heat, structure = (["steady_heat"], 40000.0, 9000.0), (["structural"], 90000.0, 18000.0)
    for coupled in (False, True):
        for kinds, t, n in (heat, structure, (["steady_heat", "structural"], 90000.0, 18000.0)):
            assert lim.advice_meshes([(kinds, t, n)], coupled=coupled) == lim.advice_mb(kinds, t, n, coupled=coupled)
    two = lim.advice_meshes([heat, structure])
    assert two == pytest.approx(lim.advice_mb(*heat) + lim.advice_mb(*structure) - lim.ADVICE_BASE_MB, rel=1e-15)
    coupled = lim.advice_meshes([heat, structure], coupled=True)
    summed = lim.ADVICE_BASE_MB + lim.COUPLED_FACTOR * (lim.SLOPES["steady_heat"] * 40000.0
                                                         + lim.SLOPES["structural"] * 90000.0) / 1000.0
    assert coupled == max(two, summed)


CJ1_TABLE = {"kelvin": [250.0, 600.0], "values": [50000.0, 400000.0]}   # sigma = 1e5 (1 + 0.01 (T - 300))


def test_a_coupled_joule_loop_transfers_at_every_iterate(native):
    """TR5 on C's side: CJ1 (an insulated bar under 0.02 V with sigma(T), 50 steps to 1000 s) with the heat at
    h 2 mm and the electric part at h 1 mm. Its fields are uniform, so both transfers are exact and the run
    meets CJ1's backward Euler recursion to 1e-6 K; every iterate projects the Joule heat and interpolates the
    temperature back (section 9.5), the Joule total kept to 1e-12."""
    pots = [dict(c, volts=0.02 if c["volts"] else 0.0) for c in POTENTIALS]
    study = dict(kind="joule", initial_kelvin=300.0, time=dict(end_s=1000.0, steps=50),
                 coupling=dict(tolerance_k=1e-9), mesh=dict(h_mm=2.0), electric_mesh=dict(h_mm=1.0))
    doc = document("plate", pots, study,
                   materials=[material(electrical_conductivity=CJ1_TABLE, density=2000.0, specific_heat=500.0)])
    reply = run(dict(doc, version=15))
    assert reply["ok"], reply
    record = reply["record"]
    v = record["values"]
    assert list(v) == ["electric", "heat", "coupling"]
    kelvin = 474.59727008596076
    body = v["heat"]["bodies"]["body3"]
    assert body["maximum_k"][-1] == pytest.approx(kelvin, abs=1e-6)
    assert body["minimum_k"][-1] == pytest.approx(kelvin, abs=1e-6)
    sigma = 1e5 * (1 + 0.01 * (kelvin - 300.0))
    assert v["electric"]["conditions"]["bc91"]["a"] == pytest.approx(sigma * 5e-5 * 0.02 / 0.02, rel=1e-8)
    assert body["joule_w"][-1] == pytest.approx(v["electric"]["bodies"]["body3"]["joule_w"], rel=1e-12)
    c = v["coupling"]
    assert len(c["iterations"]) == 50 and max(c["temperature_change_k"]) <= 1e-9
    assert [m["parts"] for m in record["meshes"]] == [["electric"], ["heat"]]
    assert "field" in record["meshes"][0] and "potential_v" in record["meshes"][0]["field"]
    joule, back = record["transfers"]
    assert (joule["from"], joule["to"], joule["field"]) == ("electric", "heat", "joule_w_m3")
    assert (back["from"], back["to"], back["field"]) == ("heat", "electric", "temperature")
    iterates = sum(c["iterations"])
    assert joule["transfers_made"] == iterates and back["transfers_made"] == 2 * iterates
    assert joule["largest_relative_error"] <= 1e-12 and joule["largest_relative_error_raw"] <= 1e-12
    assert back["largest_outside_mm"] <= 1e-9
    assert record["field"]["joule_w_m3"]


def test_the_transfers_are_galerkins_with_a_uniform_field_exact():
    """simcase's layer is galerkin's coupling.transfer3d: the functions and the plan give galerkin's values bit
    for bit, the plan on repeated use; a uniform field comes back exactly and a linear one to rounding; a point
    beyond the limit raises galerkin's TransferRefused, which simcase exports."""
    from galerkin.coupling import transfer3d as galerkin_transfer
    from galerkin.mesh3d import box_mesh
    from simcase import TransferRefused, interpolate_nodal3d, plan_transfer3d, project_density3d

    def body(n, shift=0.0):
        m = box_mesh(1.0, 0.5, 0.25, n, n, n)
        m.nodes = m.nodes * (1.0 + shift)
        m.regions, m.region_names = np.zeros(m.num_tets, dtype=np.int64), ["body3"]
        return m

    source, target = body(3), body(4, shift=1e-7)      # the target's far faces lie 1e-7 outside the source
    limit = {0: 1e-6}
    assert TransferRefused is galerkin_transfer.TransferRefused
    rng = np.random.default_rng(7)
    plan = plan_transfer3d(source, target, outside_distance_limit=limit)
    assert plan.nodes_outside > 0
    for _ in range(2):
        values, density = rng.random(source.num_nodes), rng.random(source.num_tets)
        a = plan.interpolate(values)
        b = interpolate_nodal3d(source, values, target, outside_distance_limit=limit)
        c = galerkin_transfer.interpolate_p1(source, values, target, outside_distance_limit=limit)
        assert a.values.tobytes() == b.values.tobytes() == c.values.tobytes()
        p = plan.conserve(density)
        q = project_density3d(source, density, target, outside_distance_limit=limit)
        r = galerkin_transfer.transfer_conservative(source, density, target, outside_distance_limit=limit)
        assert p.raw.tobytes() == q.raw.tobytes() == r.raw.tobytes()
        assert p.density.tobytes() == q.density.tobytes() == r.density.tobytes()
    uniform = plan.interpolate(np.full(source.num_nodes, 300.0))
    assert (uniform.values == 300.0).all()                     # exact: no strain at the stress-free temperature
    linear = plan.interpolate(300.0 + 100.0 * source.nodes[:, 0] - 40.0 * source.nodes[:, 2])
    inside = (target.nodes <= [1.0, 0.5, 0.25]).all(axis=1)     # the nodes outside take the nearest point
    exact = 300.0 + 100.0 * target.nodes[:, 0] - 40.0 * target.nodes[:, 2]
    assert np.abs(linear.values - exact)[inside].max() <= 1e-12 * 400.0
    with pytest.raises(TransferRefused):
        plan_transfer3d(source, target, outside_distance_limit={0: 1e-9})
def test_coupled_thermoelasticity_transfers_at_every_iterate(native):
    """TR4 on C's side, with CE7's closed form: a free body (symmetry planes only) under coupled
    thermo-elasticity, insulated with a uniform source, heats at q t / (rho c) with -1.8 W of thermoelastic
    heat in every interval. Its fields are uniform, so with the heat at h 2 mm and the structure at h 1.3 mm
    the transfers are exact and CE7's values hold; the temperature moves to the structure and the
    thermoelastic heat back at every iterate."""
    from test_studio_cad_thermoelastic import HEAT, SYNTHETIC, symmetry, v14
    BOTTOM = "body3/extrude2/sketch1/side/bottom"
    heat = dict(HEAT, mesh=dict(h_mm=2.0))
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98", mesh=dict(h_mm=1.3),
                 coupling=dict(thermoelastic=True, tolerance_k=1e-9, relaxation=0.5))
    doc = dict(v14([symmetry(81, LEFT, BOTTOM, START)], study, SYNTHETIC, source=3.8e6, also=[heat]), version=15)
    reply = run(doc)
    assert reply["ok"], reply
    record = reply["record"]
    v = record["values"]
    assert record["result"] == "cad-structural-v3" and list(v) == ["heat", "coupling", "structure"]
    body = v["heat"]["bodies"]["body3"]
    assert body["maximum_k"][5] == pytest.approx(305.0, rel=1e-9) and body["minimum_k"][10] == pytest.approx(310.0, rel=1e-9)
    assert body["thermoelastic_w"] == pytest.approx([-1.8] * 10, rel=1e-9)
    assert body["stored_j"][10] - body["stored_j"][0] == pytest.approx(20.0, rel=1e-9)
    corner = math.sqrt(20.0 ** 2 + 10.0 ** 2 + 5.0 ** 2)
    assert v["structure"]["bodies"]["body3"]["max_displacement_mm"] == pytest.approx(0.01 * corner, rel=1e-9)
    assert [m["parts"] for m in record["meshes"]] == [["heat"], ["structure"]]
    heat_entry = record["meshes"][0]
    assert len(heat_entry["field"]["temperature_k"]) == 11 and heat_entry["field"]["thermoelastic_w_m3"]
    assert len(record["field"]["temperature_k"]) == 11
    temperature, thermo = record["transfers"]
    assert (temperature["from"], temperature["to"], temperature["method"]) == ("heat", "structure", "interpolation")
    assert (thermo["from"], thermo["to"], thermo["field"]) == ("structure", "heat", "thermoelastic_w_m3")
    assert thermo["largest_relative_error"] <= 1e-12 and temperature["transfers_made"] > thermo["transfers_made"] >= 10


def test_coupled_thermoelasticity_transfers_at_every_iterate(native):
    """TR4 on C's side, with CE7's closed form: a free body (symmetry planes only) under coupled
    thermo-elasticity, insulated with a uniform source, heats at q t / (rho c) with -1.8 W of thermoelastic
    heat in every interval. Its fields are uniform, so with the heat at h 2 mm and the structure at h 1.3 mm
    the transfers are exact and CE7's values hold; the temperature moves to the structure and the
    thermoelastic heat back at every iterate."""
    from test_studio_cad_thermoelastic import HEAT, SYNTHETIC, symmetry, v14
    BOTTOM = "body3/extrude2/sketch1/side/bottom"
    heat = dict(HEAT, mesh=dict(h_mm=2.0))
    study = dict(kind="thermo_structural", reference_kelvin=300.0, heat="study98", mesh=dict(h_mm=1.3),
                 coupling=dict(thermoelastic=True, tolerance_k=1e-9, relaxation=0.5))
    doc = dict(v14([symmetry(81, LEFT, BOTTOM, START)], study, SYNTHETIC, source=3.8e6, also=[heat]), version=15)
    reply = run(doc)
    assert reply["ok"], reply
    record = reply["record"]
    v = record["values"]
    assert record["result"] == "cad-structural-v3" and list(v) == ["heat", "coupling", "structure"]
    body = v["heat"]["bodies"]["body3"]
    assert body["maximum_k"][5] == pytest.approx(305.0, rel=1e-9) and body["minimum_k"][10] == pytest.approx(310.0, rel=1e-9)
    assert body["thermoelastic_w"] == pytest.approx([-1.8] * 10, rel=1e-9)
    assert body["stored_j"][10] - body["stored_j"][0] == pytest.approx(20.0, rel=1e-9)
    corner = math.sqrt(20.0 ** 2 + 10.0 ** 2 + 5.0 ** 2)
    assert v["structure"]["bodies"]["body3"]["max_displacement_mm"] == pytest.approx(0.01 * corner, rel=1e-9)
    assert [m["parts"] for m in record["meshes"]] == [["heat"], ["structure"]]
    heat_entry = record["meshes"][0]
    assert len(heat_entry["field"]["temperature_k"]) == 11 and heat_entry["field"]["thermoelastic_w_m3"]
    assert len(record["field"]["temperature_k"]) == 11
    temperature, thermo = record["transfers"]
    assert (temperature["from"], temperature["to"], temperature["method"]) == ("heat", "structure", "interpolation")
    assert (thermo["from"], thermo["to"], thermo["field"]) == ("structure", "heat", "thermoelastic_w_m3")
    assert thermo["largest_relative_error"] <= 1e-12 and temperature["transfers_made"] > thermo["transfers_made"] >= 10


def test_a_steady_coupled_joule_loop_on_two_meshes(native):
    """CJ2's bar (sigma falling with T, both ends held at 300 K) with the electric part at h 1 mm and the heat
    at h 2 mm: the loop converges within its tolerances on each part's own mesh, the Joule heat the heat mesh
    received is the electric part's to 1e-12 and leaves through the held ends; one iterate's transfers each."""
    from test_studio_cad_coupling import ENDS, TABLE
    study = dict(kind="joule", coupling=dict(tolerance_k=1e-9), mesh=dict(h_mm=2.0), electric_mesh=dict(h_mm=1.0))
    doc = document("plate", copy.deepcopy(POTENTIALS) + copy.deepcopy(ENDS), study,
                   materials=[material(electrical_conductivity=TABLE)])
    reply = run(dict(doc, version=15))
    assert reply["ok"], reply
    record = reply["record"]
    v = record["values"]
    assert record["result"] == "cad-joule-v3" and list(v) == ["electric", "heat", "coupling"]
    c = v["coupling"]
    assert c["temperature_change_k"][-1] <= 1e-9 and c["conductivity_change_rel"][-1] <= 1e-8
    power = v["electric"]["power_w"]
    assert v["heat"]["bodies"]["body3"]["generated_w"] == pytest.approx(power, rel=1e-9)
    assert sum(v["heat"]["outward_w"].values()) == pytest.approx(power, rel=1e-9)
    joule, back = record["transfers"]
    assert joule["transfers_made"] == c["iterations"] and back["transfers_made"] == 2 * c["iterations"]
    assert abs(joule["largest_relative_error"]) <= 1e-12
