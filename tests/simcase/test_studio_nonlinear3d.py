# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D runs of the nonlinear solid kinds (N1): ``mechanics.contact3d``, ``mechanics.plasticity3d`` and
``mechanics.hyperelasticity3d`` documents through ``POST /api/model3d/run``.

Pre-registered checks (fixed before implementation, 2026-12-19; never loosened). rel(a, b) = max|a - b| /
max(max|b|, S), S the reference array's largest absolute entry. Every numeric check is run with
OPENBLAS_NUM_THREADS=1 under OPENBLAS_CORETYPE=Haswell and SkylakeX.

- N1: the route's result, ``simcase.solve_<kind>`` on the route's kept mesh read back, and ``simcase.run`` agree
  within rel <= 1e-9 per float array of ``result.arrays()``; integer and boolean arrays exactly. 7 cases: the
  shipped plasticity example (also at ``physics.solid``), the shipped large-deformation example (element_order 2)
  and its element_order 1 variant, the shipped rigid-sphere contact example, a block on a rigid plane and two
  bodies across a gap. Bit equality is printed, not asserted.
- N1c: ``python -m simcase run`` writes ``fields.npz``; its arrays equal the route's within the N1 bound (one case
  per kind).
- N1r: the route's record equals the record written from the direct result (run ids excluded).
- P2: a bar 40 x 10 x 10 mm, E = 200 GPa, nu = 0.3, sigma_y = 250 MPa, H_iso = 10 GPa, H_kin = 0, rollers on x0,
  y0, z0, x1 pulled 0.2 mm in x, load factors [0.2, 0.6, 1.0, 0.5]: the bilinear uniaxial law, rel <= 1e-6 (step 1
  elastic: largest equivalent plastic strain <= 1e-12).
- H2: a block 20 x 10 x 10 mm, E = 3 MPa, nu = 0.45, stretched to 1.5 times its length in 10 steps, element_order 1:
  the homogeneous stretch of the energy W = mu/2 (I1 - 3) - mu ln J + lambda/2 (ln J)^2 solved here by brentq,
  rel <= 1e-6.
- C3a-c: a block on a rigid plane (pressure E delta / L), two bodies in series ((d - g0) / (h/E1 + h/E2)), rel <=
  1e-6; no contact when the gap stays open (pressures exactly 0, every gap > 0).
- S1-S3: the load steps and the kinds' own fields; C1: the kept mesh is shared with Structure.
- R1-R5: the refusals.
"""
import base64
import copy
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, DocumentError, mesh3d_from_arrays, run  # noqa: E402
from simcase.studio import (app, contact3d_runs, heat3d_runs, hyperelasticity3d_runs, model3d_api,  # noqa: E402
                            nonlinear3d_runs, plasticity3d_runs, run_kinds, stress3d_runs)

import test_mechanics_contact3d as mc  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
WAIT = 600.0
N1_BOUND = 1e-9
CLOSED_FORM = 1e-6
SOLVERS = {"mechanics.plasticity3d": simcase.solve_plasticity3d,
           "mechanics.hyperelasticity3d": simcase.solve_hyperelasticity3d,
           "mechanics.contact3d": simcase.solve_contact3d}
NINE = ("acoustics.modes3d, acoustics.pressure3d, em.driven3d, em.eddy_current3d, em.induction_heating3d, em.magnetostatics3d, em.moving_conductor3d, flow.navier_stokes3d, flow.stokes3d, joule.steady3d, mechanics.contact3d, mechanics.elasticity3d, mechanics.explicit_dynamics3d, mechanics.finite_strain_plasticity3d, mechanics.homogenization3d, mechanics.hygrothermal3d, mechanics.hyperelasticity3d, mechanics.modes3d, "
        "mechanics.plasticity3d, mechanics.prestressed_modes3d, mechanics.rotating_modes3d, mechanics.thermoelastic3d, mechanics.topology3d, moisture.transient3d, piezoelectric.harmonic3d, piezoelectric.modes3d, thermal.conjugate3d, thermal.homogenization3d, thermal.steady3d, thermal.transient3d, thermoelectric.steady3d, thermoelectric.transient3d")


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def solid(data):
    """A document as Studio writes it: the one physics entry at ``physics.solid``."""
    data = copy.deepcopy(data)
    (entry,) = data["physics"].values()
    data["physics"] = {"solid": entry}
    return data


def p2_bar(factors=(0.2, 0.6, 1.0, 0.5)):
    data = example("plasticity_bar_cycle")
    data["materials"]["steel"] = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "yield_stress": "250 MPa",
                                  "isotropic_hardening_modulus": "10 GPa"}
    data["physics"]["cycle"]["load_factors"] = {"values": list(factors)}
    return data


def h2_block():
    data = example("hyperelastic_block_stretch")
    data["physics"]["stretch"].pop("element_order")
    return data


def started(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    t0 = time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{run_id}").json())["status"] == "running":
        assert time.monotonic() - t0 < WAIT, status
        time.sleep(0.05)
    return run_id, status


def done(client, doc):
    run_id, status = started(client, doc)
    assert status["status"] == "done", status["error"]
    return run_id


def held(run_id):
    return model3d_api.runs.get(run_id)


def counts():
    return model3d_api.jobs.processes_started, sorted(model3d_api.jobs.jobs), sorted(model3d_api.runs.runs)


def decoded(text, width=None):
    a = np.frombuffer(base64.b64decode(text), dtype="<f4").astype(np.float64)
    return a.reshape(-1, width) if width else a


def surface(client, run_id, **params):
    reply = client.get(f"/api/model3d/runs/{run_id}/surface", params=params)
    assert reply.status_code == 200, reply.text
    return reply.json()


def rel(a, b):
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    scale = max(float(np.max(np.abs(b), initial=0.0)), np.finfo(float).tiny)
    return float(np.max(np.abs(a - b), initial=0.0)) / scale


def compare_arrays(got: dict, want: dict, label: str) -> float:
    """N1: float arrays within rel <= N1_BOUND, the others exactly; returns the largest rel."""
    assert sorted(got) == sorted(want), label
    worst = 0.0
    for key in want:
        a, b = np.asarray(got[key]), np.asarray(want[key])
        assert a.shape == b.shape, (label, key)
        if b.dtype.kind == "f":
            r = rel(a, b)
            worst = max(worst, r)
            assert r <= N1_BOUND, (label, key, r)
        else:
            assert np.array_equal(a, b), (label, key)
    return worst


def surface_nodes(run_id):
    return np.asarray(held(run_id).kept.surface["surface_nodes"], dtype=np.int64)


# ----------------------------------------------------------------------------- N1, N1r, N1c

N1_CASES = {
    "plasticity example": lambda: example("plasticity_bar_cycle"),
    "plasticity example at physics.solid": lambda: solid(example("plasticity_bar_cycle")),
    "large deformation example (element_order 2)": lambda: example("hyperelastic_block_stretch"),
    "large deformation, element_order 1": h2_block,
    "contact example (rigid sphere)": lambda: example("contact_sphere_on_block"),
    "contact, rigid plane": mc.plane_block,
    "contact, two bodies": lambda: mc.two_bodies(0.6),
}


@pytest.mark.parametrize("case", list(N1_CASES))
def test_n1_the_route_equals_the_solve_on_the_kept_mesh_and_simcase_run(client, case):
    doc = N1_CASES[case]()
    run_id = done(client, copy.deepcopy(doc))
    route = held(run_id)
    kind = run_kinds.kind_of(doc)
    mesh = mesh3d_from_arrays(route.kept.mesh_arrays, copy.deepcopy(doc), route.component)
    direct = SOLVERS[kind](Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)
    whole = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    got = route.result.arrays()
    worst = max(compare_arrays(got, direct.arrays(), f"{case}: solve"),
                compare_arrays(got, whole.arrays(), f"{case}: run"))
    bits = all(np.asarray(got[k]).tobytes() == np.asarray(whole.arrays()[k]).tobytes() for k in got)
    print(f"N1 {case}: largest rel {worst:.3g}; bit equal to simcase.run: {bits}")


def canonical(record):
    record = copy.deepcopy(record)
    for part in (record, record["values"], record["surface"]):
        part.pop("run")
    return json.dumps(record, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


@pytest.mark.parametrize("case, record", [("plasticity example", "mechanics-plasticity3d-run-v1"),
                                          ("large deformation example (element_order 2)",
                                           "mechanics-hyperelasticity3d-run-v1"),
                                          ("contact, rigid plane", "mechanics-contact3d-run-v1")])
def test_n1r_the_record_equals_the_record_written_from_the_direct_result(client, case, record):
    doc = N1_CASES[case]()
    run_id = done(client, copy.deepcopy(doc))
    route_record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    runs, route = model3d_api.runs, held(run_id)
    mesh = mesh3d_from_arrays(route.kept.mesh_arrays, copy.deepcopy(doc), route.component)
    result = SOLVERS[run_kinds.kind_of(doc)](Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)
    direct = heat3d_runs.Run("h3d-000000000000", route.key, route.component, copy.deepcopy(doc), route.expected,
                             status="done", step="done", reused=route.reused, route=route.route, kept=route.kept,
                             unit=route.unit, pm_per_unit=route.pm_per_unit)
    direct.result = result
    direct.values = runs._values(direct, result, route.kept)
    with runs.lock:
        runs.runs[direct.id] = direct
    assert route_record["result"] == record
    assert canonical(route_record) == canonical(runs.record(direct.id))


@pytest.mark.parametrize("case", ["plasticity example", "large deformation example (element_order 2)",
                                  "contact, two bodies"])
def test_n1c_the_cli_writes_the_route_s_arrays(client, case, tmp_path):
    doc = N1_CASES[case]()
    run_id = done(client, copy.deepcopy(doc))
    model = tmp_path / "model.json"
    model.write_text(json.dumps(doc), encoding="utf-8")
    out = tmp_path / "out"
    subprocess.run([sys.executable, "-m", "simcase", "run", str(model), "-o", str(out), "-q"], check=True, cwd=ROOT)
    with np.load(out / "fields.npz") as npz:
        saved = {k: npz[k] for k in held(run_id).result.arrays()}
    worst = compare_arrays(held(run_id).result.arrays(), saved, f"{case}: CLI")
    print(f"N1c {case}: largest rel {worst:.3g}")


# ----------------------------------------------------------------------------- P2

E_STEEL, SIGMA_Y, H_ISO, L_BAR, DELTA_BAR, AREA_BAR = 200e9, 250e6, 10e9, 0.040, 0.2e-3, 1e-4


def bilinear(factors):
    """The uniaxial bilinear law with linear isotropic hardening, strain driven: (strain, stress, ep) per factor."""
    plastic, accumulated, rows = 0.0, 0.0, []
    for f in factors:
        eps = DELTA_BAR / L_BAR * f
        trial = E_STEEL * (eps - plastic)
        radius = SIGMA_Y + H_ISO * accumulated
        if abs(trial) > radius:
            step = (abs(trial) - radius) / (E_STEEL + H_ISO)
            plastic += math.copysign(step, trial)
            accumulated += step
        rows.append((eps, E_STEEL * (eps - plastic), accumulated))
    return rows


def test_p2_the_plastic_bar_follows_the_bilinear_law_at_every_step(client):
    factors = (0.2, 0.6, 1.0, 0.5)
    run_id = done(client, p2_bar(factors))
    values = client.get(f"/api/model3d/runs/{run_id}/values").json()
    x = np.asarray(held(run_id).result.mesh.nodes)[surface_nodes(run_id), 0]
    rows = bilinear(factors)
    assert rows[1][2] > 0 and rows[0][2] == 0
    for k, (eps, sigma, ep) in enumerate(rows, start=1):
        got_ep = decoded(surface(client, run_id, field="equivalent_plastic_strain", step=str(k))["values"])
        if ep == 0:
            assert np.max(np.abs(got_ep)) <= 1e-12, (k, np.max(np.abs(got_ep)))
        else:
            assert rel(got_ep, np.full_like(got_ep, ep)) <= CLOSED_FORM, (k, rel(got_ep, np.full_like(got_ep, ep)))
        ux = decoded(surface(client, run_id, field="displacement_x", step=str(k))["values"])
        assert rel(ux, eps * x) <= CLOSED_FORM, (k, rel(ux, eps * x))
        reaction = values["steps"][k - 1]["reaction_force_by_support"]["left"]["value"][0]
        assert abs(reaction + sigma * AREA_BAR) <= CLOSED_FORM * abs(sigma * AREA_BAR), (k, reaction, sigma)
        print(f"P2 step {k}: eps {eps:.6g}, sigma {sigma:.9g} Pa, ep {ep:.9g}; reaction {reaction:.12g} N")
    vm = decoded(surface(client, run_id, field="von_mises_stress")["values"])
    assert rel(vm, np.full_like(vm, abs(rows[-1][1]))) <= CLOSED_FORM
    assert rows[3][1] == pytest.approx(rows[2][1] - E_STEEL * 0.0025, rel=1e-12)       # the closed form unloads
    last = decoded(surface(client, run_id, field="equivalent_plastic_strain", step="4")["values"])
    third = decoded(surface(client, run_id, field="equivalent_plastic_strain", step="3")["values"])
    assert rel(last, third) <= CLOSED_FORM


# ----------------------------------------------------------------------------- H2

def homogeneous_stretch(lam, E=3e6, nu=0.45):
    mu, lame = E / (2 * (1 + nu)), E * nu / ((1 + nu) * (1 - 2 * nu))
    lt = brentq(lambda t: mu * (t * t - 1) + lame * math.log(lam * t * t), 0.2, 1.0 + 1e-12, xtol=1e-15, rtol=1e-15)
    J = lam * lt * lt
    return lt, J, mu * (lam - 1 / lam) + lame * math.log(J) / lam


def test_h2_the_block_follows_the_homogeneous_stretch(client):
    run_id = done(client, h2_block())
    values = client.get(f"/api/model3d/runs/{run_id}/values").json()
    lam = 1.5
    _lt, J, P11 = homogeneous_stretch(lam)
    stretch = decoded(surface(client, run_id, field="stretch")["values"])
    ratio = decoded(surface(client, run_id, field="volume_ratio")["values"])
    assert rel(stretch, np.full_like(stretch, lam)) <= CLOSED_FORM
    assert rel(ratio, np.full_like(ratio, J)) <= CLOSED_FORM
    reaction = values["reaction_force_by_support"]["left"]["value"][0]
    assert abs(reaction + P11 * 1e-4) <= CLOSED_FORM * P11 * 1e-4, (reaction, -P11 * 1e-4)
    x = np.asarray(held(run_id).result.mesh.nodes)[surface_nodes(run_id), 0]
    for k in range(1, 11):
        ux = decoded(surface(client, run_id, field="displacement_x", step=str(k))["values"])
        assert rel(ux, 0.05 * k * x) <= CLOSED_FORM, (k, rel(ux, 0.05 * k * x))
    # post hoc (added with the error injection X6, stricter): the von Mises stress is the Cauchy stress's,
    # sigma_11 = P11 lambda / J (uniaxial), not the first Piola-Kirchhoff stress's
    vm = decoded(surface(client, run_id, field="von_mises_stress")["values"])
    assert rel(vm, np.full_like(vm, P11 * lam / J)) <= CLOSED_FORM, rel(vm, np.full_like(vm, P11 * lam / J))
    print(f"H2: stretch {stretch.min()!r}..{stretch.max()!r}, J {ratio.min()!r} (ref {J!r}), "
          f"reaction {reaction!r} N (ref {-P11 * 1e-4!r})")


# ----------------------------------------------------------------------------- C3

def contact_surface(client, run_id):
    nodes = surface_nodes(run_id)
    c = held(run_id).result.contact_arrays()
    slave = np.isin(nodes, np.asarray(c["contact_node_ids"]))
    p = decoded(surface(client, run_id, field="contact_pressure")["values"])
    gap = decoded(surface(client, run_id, field="gap")["values"])
    return slave, p, gap, c


def test_c3a_a_rigid_plane_gives_the_uniform_pressure(client):
    run_id = done(client, mc.plane_block())
    slave, p, _gap, c = contact_surface(client, run_id)
    want = 1e9 * 4e-6 / 4e-3
    assert np.all(c["contact_active"] == 1) and slave.any()
    assert rel(p[slave], np.full(slave.sum(), want)) <= CLOSED_FORM
    assert np.all(p[~slave] == 0)
    values = client.get(f"/api/model3d/runs/{run_id}/values").json()
    force = np.linalg.norm(values["contact"]["top"]["contact_force"]["value"])
    assert abs(force - want * 16e-6) <= CLOSED_FORM * want * 16e-6
    print(f"C3a: pressure {p[slave].min()!r}..{p[slave].max()!r} Pa (ref {want!r}); force {force!r} N")


def test_c3b_two_bodies_in_series_share_one_pressure(client):
    run_id = done(client, mc.two_bodies(0.6))
    slave, p, _gap, _c = contact_surface(client, run_id)
    want = (0.6e-3 - 0.5e-3) / (5e-3 / 200e9 + 5e-3 / 100e9)
    assert rel(p[slave], np.full(slave.sum(), want)) <= CLOSED_FORM
    assert np.all(p[~slave] == 0)
    print(f"C3b: pressure {p[slave].min()!r}..{p[slave].max()!r} Pa (ref {want!r})")


def test_c3c_no_contact_when_the_gap_stays_open(client):
    run_id = done(client, mc.two_bodies(0.3))
    slave, p, gap, c = contact_surface(client, run_id)
    assert np.all(p == 0) and not np.any(c["contact_active"])
    assert np.all(gap[slave] > 0)
    values = client.get(f"/api/model3d/runs/{run_id}/values").json()
    assert values["contact"]["face"]["active_nodes"] == 0


# ----------------------------------------------------------------------------- S1-S3, C1

@pytest.mark.parametrize("make", [p2_bar, h2_block], ids=["P2", "H2"])
def test_s1_every_step_s_surface_is_the_history_row(client, make):
    run_id = done(client, make())
    result = held(run_id).result
    history = np.asarray(result.solid.displacement_history, dtype=np.float64)
    nodes = surface_nodes(run_id)
    for k in range(1, len(history) + 1):
        answer = surface(client, run_id, field="displacement", step=str(k))
        assert (answer["step"], answer["steps"]) == (k, len(history))
        got = np.frombuffer(base64.b64decode(answer["values"]), dtype="<f4")
        assert got.tobytes() == history[k - 1][nodes].astype("<f4").tobytes(), k


def test_s2_steps_and_modes_are_refused_where_they_do_not_apply(client):
    run_id = done(client, p2_bar())
    words = nonlinear3d_runs.END_ONLY.format(field="stress_xx", count=4)
    reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"field": "stress_xx", "step": "1"})
    assert (reply.status_code, reply.json()) == (400, {"detail": words})
    assert surface(client, run_id, field="stress_xx", step="4")["step"] == 4
    for bad in ("0", "5", "1.5", "x", "-1"):
        reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"step": bad})
        assert (reply.status_code, reply.json()) == (400, {"detail": "step: 1 to 4"}), bad
    reply = client.post(f"/api/model3d/runs/{run_id}/cut", json={"axis": "x", "at": 20, "field": "plastic_strain_xx",
                                                                 "step": 2})
    assert reply.status_code == 400 and "end of the load path" in reply.json()["detail"]
    reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"mode": "1"})
    assert reply.json() == {"detail": "mode: a mechanics.plasticity3d run has no modes"}
    contact = done(client, mc.plane_block())
    for path, params in ((f"/api/model3d/runs/{contact}/surface", {"step": "1"}),):
        assert client.get(path, params=params).json() == {"detail": "step: a mechanics.contact3d run has no load steps"}
    assert client.get(f"/api/model3d/runs/{contact}/surface", params={"mode": "1"}).json() == {
        "detail": "mode: a mechanics.contact3d run has no modes"}
    heat = done(client, json.loads((Path(model3d_api.__file__).parent / "static" / "model3d-layer-stack-3d.json")
                                   .read_text(encoding="utf-8")))
    assert client.get(f"/api/model3d/runs/{heat}/surface", params={"step": "1"}).json() == {
        "detail": "step: a thermal.steady3d run has no load steps"}
    csv = client.get(f"/api/model3d/runs/{run_id}/export/surface.csv",
                     params={"field": "equivalent_plastic_strain", "step": "2"})
    assert csv.status_code == 200 and "# load step: 2 of 4 (load factor 0.6)" in csv.text


@pytest.mark.parametrize("make, fields", [(p2_bar, ("equivalent_plastic_strain",)),
                                          (h2_block, ("stretch", "volume_ratio"))], ids=["P2", "H2"])
def test_s3_triangle_fields_are_their_tetrahedron_s_values(client, make, fields):
    run_id = done(client, make())
    route = held(run_id)
    answers = run_kinds.for_document(route.doc).answers
    tri = answers.triangle_tetrahedra(route.result.mesh, route.kept)
    for name in fields:
        got = np.frombuffer(base64.b64decode(surface(client, run_id, field=name)["values"]), dtype="<f4")
        assert got.tobytes() == answers.tet_values(route.result, name)[tri].astype("<f4").tobytes(), name
    if "stretch" in fields:
        F = np.asarray(route.result.solid.deformation_gradient)
        want = np.array([math.sqrt(max(np.linalg.eigvalsh(f.T @ f))) for f in F])
        assert rel(answers.tet_values(route.result, "stretch"), want) <= 1e-12


def test_c1_the_nonlinear_runs_share_structure_s_kept_mesh(client):
    bar = p2_bar()
    structure = copy.deepcopy(bar)
    elastic = {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}}   # the other kinds take no yield keys
    structure["materials"] = elastic
    structure["physics"] = {"solid": {"type": "mechanics.elasticity3d", "supports": {"left": "fixed"},
                                      "traction": {"right": ["1 MPa", "0 MPa", "0 MPa"]}}}
    first = done(client, structure)
    before = model3d_api.jobs.processes_started
    hyper = copy.deepcopy(structure)
    hyper["physics"] = {"solid": {"type": "mechanics.hyperelasticity3d",
                                  "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
                                  "prescribed_displacement": {"right": {"x": "0.4 mm"}}, "load_steps": 2}}
    contact = copy.deepcopy(structure)
    contact["physics"] = {"solid": {"type": "mechanics.contact3d",
                                    "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
                                    "contact": {"wall": {"slave": "right", "rigid_plane": {
                                        "point": ["40 mm", "0 mm", "0 mm"], "normal": [-1, 0, 0],
                                        "displacement": ["-0.01 mm", "0 mm", "0 mm"]}}}}}
    ids = [done(client, doc) for doc in (bar, hyper, contact)]
    assert model3d_api.jobs.processes_started == before
    digests = {client.get(f"/api/model3d/runs/{i}/values").json()["mesh"]["digest"] for i in [first] + ids}
    assert len(digests) == 1
    assert all(client.get(f"/api/model3d/runs/{i}").json()["reused"] for i in ids)


# ----------------------------------------------------------------------------- R1-R5

def refused_before_anything(client, doc):
    before = counts()
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 400, reply.text
    assert counts() == before
    return reply.json()


def test_r1_the_refusals_list_the_nine_kinds(client):
    assert run_kinds.not_wired("mechanics.buckling3d") == (
        f"Studio's 3D run does not take mechanics.buckling3d documents yet; it takes {NINE}.")
    assert len(run_kinds.RUN_KINDS) == 32 and "mechanics.contact3d or" not in run_kinds.no_kind()   # W1: thirteen; R12: eighteen; 3D flow; X1; moving conductors; moisture: twenty; cells, thermoelectric: twenty-four; rotating modes: twenty-five


@pytest.mark.parametrize("change, words, code, path", [
    (lambda d: d["materials"]["steel"].pop("yield_stress"), "Yield stress is missing for steel.",
     "E-PROPERTY-MISSING", "materials.steel.yield_stress"),
    (lambda d: d["materials"]["steel"].pop("youngs_modulus"), "Young's modulus is missing for steel.",
     "E-PROPERTY-MISSING", "materials.steel.youngs_modulus"),
    (lambda d: d["materials"]["steel"].update(poisson_ratio=0.6), stress3d_runs.POISSON_WORDS, "E-DOMAIN",
     "materials.steel.poisson_ratio")], ids=["yield stress", "Young's modulus", "Poisson ratio"])
def test_r2_material_refusals_are_in_studio_s_words(client, change, words, code, path):
    doc = p2_bar()
    change(doc)
    assert refused_before_anything(client, doc) == {"detail": words, "code": code, "path": path}


def engine_refusal(doc):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(copy.deepcopy(doc))
    exc = err.value
    errors = [d for d in exc.diagnostics or [] if d.severity == "error"]
    d = errors[0] if len(errors) == 1 else exc
    return {"detail": d.message, "code": d.code, "path": d.path}


def _with(make, **entry):
    doc = make()
    (p,) = doc["physics"].values()
    for k, v in entry.items():
        if v is None:
            p.pop(k, None)
        else:
            p[k] = v
    return doc


R3_CASES = {
    "contact element_order 2": lambda: _with(mc.plane_block, element_order=2),
    "contact load_factors": lambda: _with(mc.plane_block, load_factors=[0.5, 1.0]),
    "large deformation gauge_pressure": lambda: _with(h2_block, gauge_pressure={"right": "1 kPa"}),
    "plasticity without load_factors": lambda: _with(p2_bar, load_factors=None),
    "contact pair with two masters": lambda: _with(mc.plane_block, contact={"top": {
        "slave": "z1", "master": "z0", "rigid_plane": {"point": ["0 mm", "0 mm", "4 mm"], "normal": [0, 0, -1]}}}),
}


@pytest.mark.parametrize("case", list(R3_CASES))
def test_r3_engine_refusals_keep_the_engine_s_words_and_path(client, case):
    doc = R3_CASES[case]()
    want = engine_refusal(doc)
    got = refused_before_anything(client, doc)
    print(f"R3 {case}: {got}")
    assert got == want


def test_r4_a_load_past_the_limit_load_ends_in_the_engine_s_words(client):
    doc = p2_bar((0.5, 1.0))
    p = doc["physics"]["cycle"]
    p.pop("prescribed_displacement")
    p["traction"] = {"right": ["300 MPa", "0 MPa", "0 MPa"]}
    doc["materials"]["steel"].pop("isotropic_hardening_modulus")
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    run_id, status = started(client, doc)
    assert status["status"] == "error"
    assert status["error"] == {"message": err.value.message, "code": "E-DOMAIN",
                               "path": "physics.cycle.load_factors"}
    assert client.get(f"/api/model3d/runs/{run_id}/values").status_code == 409


def test_r5_supports_that_leave_the_body_free_name_component_1(client):
    doc = p2_bar()
    doc["physics"]["cycle"]["supports"] = {"left": "roller"}
    _run_id, status = started(client, doc)
    assert status["status"] == "error", status
    assert status["error"]["message"].startswith("Supports leave Component 1 free to move or turn")
    assert status["error"]["code"] == "E-CONTRACT"


def test_the_answers_modules_name_their_kinds():
    for module, kind in ((contact3d_runs, "mechanics.contact3d"), (plasticity3d_runs, "mechanics.plasticity3d"),
                         (hyperelasticity3d_runs, "mechanics.hyperelasticity3d")):
        assert module.PHYSICS == kind and module.HEAT is False and run_kinds.RUN_KINDS[kind].answers is module
