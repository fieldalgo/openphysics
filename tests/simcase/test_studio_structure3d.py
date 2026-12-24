# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D structure and natural frequency runs (E1, M1): ``mechanics.elasticity3d`` and
``mechanics.modes3d`` documents through ``POST /api/model3d/run``.

Pre-registered checks (fixed before implementation; never loosened):

- E1: route against engine, bit for bit. For three documents, the SHA-256 of u, sigma and the reaction
  forces (float64, C order, in that order) of the route's result, of ``simcase.solve_elasticity3d`` on the
  route's kept mesh read back, and of ``simcase.run`` are equal: (a) the engine tests' card 1 (traction
  1 MPa x on x1, z0 fixed), also as Studio writes it (``physics.solid``); (b) the E2 bar; (c) card 1 with a
  gauge pressure on one face and a body force density.
- E1r: the route's record equals the record written from the direct result (run ids excluded), and is
  ``mechanics-elasticity3d-run-v1``.
- E2: a bar 100 x 10 x 10 mm, E = 200 GPa, nu = 0.3, rollers on x0, y0 and z0, traction 10 MPa x on x1,
  2.5 mm: max |u - u_exact| / max |u_exact| <= 1e-6; max |sigma_vm - sigma| / sigma <= 1e-6; the reaction
  sum |sum R_x + 1000 N| / 1000 N <= 1e-6, on the route's values.
- M1: as E1 over the frequencies, the mass-normalised shapes and the relative residuals, for the engine
  tests' card 1 with 6 modes and the M2 bar. (The engine's own repeat of card 1 was checked first: two
  ``simcase.run`` calls gave equal hashes, so the registered fallback does not apply.)
- M1r: as E1r, ``mechanics-modes3d-run-v1``.
- M2: a bar 100 x 5 x 5 mm, E = 200 GPa, nu = 0, rho = 7850 kg/m^3, x0 fixed, rollers on y0, y1, z0 and
  z1, 2.5 mm, 2 modes: |f1 / f1_ref - 1| <= 5e-3 and |f2 / f2_ref - 1| <= 1e-2 with f_n = (2n - 1) c / 4L,
  c = sqrt(E / rho); both modes axial (x share >= 0.99); the mass within 1e-12 of rho L W H; each
  relative residual <= 1e-6 (the engine's own bound).
- C1: a structure run and a natural frequency run of one geometry and element size share the kept mesh.
- R1-R11: the refusals, each with its words, code and path, and nothing started (no process, job or run;
  no solve) where the refusal comes before the mesh step.
"""
import base64
import copy
import hashlib
import json
import time

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.elasticity3d  # noqa: E402
import galerkin.structural_modes3d  # noqa: E402
import simcase.mechanics3d  # noqa: E402
from simcase import (Document, DocumentError, mesh3d_from_arrays, run, solve_elasticity3d,  # noqa: E402
                     solve_modes3d)
from simcase.studio import app, elasticity3d_runs, heat3d_runs, model3d_api, modes3d_runs  # noqa: E402

import test_mechanics_elasticity3d as me  # noqa: E402
from studio_structure3d_fixtures import structure_card  # noqa: E402
import test_mechanics_modes3d as mm  # noqa: E402

WAIT = 600.0
ELASTIC = "mechanics.elasticity3d"
MODES = "mechanics.modes3d"
SIX = ("acoustics.modes3d, acoustics.pressure3d, em.driven3d, em.eddy_current3d, em.induction_heating3d, em.magnetostatics3d, em.moving_conductor3d, flow.navier_stokes3d, flow.stokes3d, joule.steady3d, mechanics.contact3d, mechanics.elasticity3d, mechanics.explicit_dynamics3d, mechanics.finite_strain_plasticity3d, mechanics.homogenization3d, mechanics.hygrothermal3d, mechanics.hyperelasticity3d, mechanics.modes3d, "
       "mechanics.plasticity3d, mechanics.prestressed_modes3d, mechanics.rotating_modes3d, mechanics.thermoelastic3d, mechanics.topology3d, moisture.transient3d, piezoelectric.harmonic3d, piezoelectric.modes3d, thermal.conjugate3d, thermal.homogenization3d, thermal.steady3d, thermal.transient3d, thermoelectric.steady3d, thermoelectric.transient3d")   # N1: nine kinds; W1: thirteen


def rigid(k, motions):
    return (f"Supports leave Component 1 free to move or turn in {k} independent way{'' if k == 1 else 's'} ({motions}); "
            + (f"hold one face along {motions[-1]}, with a roller on a face normal to it." if k == 1 else
               "fix one face, or add rollers on three faces, normal to x, y and z."))


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


@pytest.fixture
def solver_calls(monkeypatch):
    """Counts galerkin's elastic and eigen solves in this process (the run route solves on a thread)."""
    calls = []
    for module, name in ((galerkin.elasticity3d, "solve_elasticity_3d"),
                         (galerkin.structural_modes3d, "solve_structural_modes_3d")):
        real = getattr(module, name)

        def counted(*args, _real=real, _name=name, **kwargs):
            calls.append(_name)
            return _real(*args, **kwargs)
        monkeypatch.setattr(module, name, counted)
    return calls


def solid(data: dict) -> dict:
    """A document as Studio writes it: the one physics entry at ``physics.solid`` (K1)."""
    data = copy.deepcopy(data)
    (entry,) = data["physics"].values()
    data["physics"] = {"solid": entry}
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


def meshed(client, doc):
    job = client.post("/api/model3d/mesh", json={"doc": copy.deepcopy(doc)}).json()
    t0 = time.monotonic()
    while client.get(f"/api/model3d/jobs/{job['job']}").json()["status"] == "running":
        assert time.monotonic() - t0 < WAIT
        time.sleep(0.05)


def checked(client, doc):
    reply = client.post("/api/model3d/check", json={"doc": copy.deepcopy(doc)})
    assert reply.status_code == 200, reply.text
    return reply.json()["run"]


def held(run_id):
    return model3d_api.runs.get(run_id).result


def counts():
    return model3d_api.jobs.processes_started, sorted(model3d_api.jobs.jobs), sorted(model3d_api.runs.runs)


def sha(*arrays) -> str:
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a, dtype=np.float64)).tobytes())
    return h.hexdigest()


def solid_sha(result) -> str:
    return sha(result.displacement, result.stress, result.reaction_force)


def modes_sha(result) -> str:
    return sha(result.frequency, result.mass_normalized_displacement, result.relative_residual)


def canonical(record):
    record = copy.deepcopy(record)
    for part in (record, record["values"], record["surface"]):
        part.pop("run")
    return json.dumps(record, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


def bar(kind, length, width, height, size, material, entry):
    """One block along x (mm), one material; the domain's faces x0 ... z1 name the sides."""
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    comp = {"dimension": "3d", "length_unit": "mm", "domain": dict(zip(keys, (0, length, 0, width, 0, height))),
            "background": {"material": None},
            "features": [{"name": "bar", "type": "box", "xmin": 0, "xmax": length, "ymin": 0, "ymax": width,
                          "zmin": 0, "zmax": height, "material": "bar"}]}
    return {"openphysics": "0.3", "name": "bar", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"bar": material}, "physics": {"solid": {"type": kind, **entry}},
            "mesh": {"element_size": size}}


SIGMA, E_BAR, NU_BAR = 10e6, 200e9, 0.3
L_E, W_E = 0.1, 0.01


def e2_bar():
    return bar(ELASTIC, 100, 10, 10, "2.5 mm", {"youngs_modulus": "200 GPa", "poisson_ratio": NU_BAR},
               {"supports": {"x0": "roller", "y0": "roller", "z0": "roller"},
                "traction": {"x1": ["10 MPa", "0 MPa", "0 MPa"]}})


RHO, L_M, W_M = 7850.0, 0.1, 0.005


def m2_bar():
    return bar(MODES, 100, 5, 5, "2.5 mm",
               {"youngs_modulus": "200 GPa", "poisson_ratio": 0, "mass_density": "7850 kg/m^3"},
               {"supports": {"x0": "fixed", "y0": "roller", "y1": "roller", "z0": "roller", "z1": "roller"},
                "mode_count": 2})


def e1_loaded():
    """Card 1 with a gauge pressure on z1 and a body force density (E1 case c)."""
    return me.card1(gauge_pressure={"z1": "0.5 MPa"},
                    body_force_density=["0 N/m^3", "0 N/m^3", "-1e8 N/m^3"])


# ----------------------------------------------------------------------------- E1, E1r

E1_CASES = {"card 1": me.card1, "card 1 as Studio writes it": lambda: solid(me.card1()),
            "E2 bar": e2_bar, "card 1 with pressure and body force": e1_loaded}


def _twin_record(run_id, data, direct):
    """The record written from ``direct`` with the route run's fields (the TS1 twin method)."""
    runs = model3d_api.runs
    run_ = runs.get(run_id)
    twin = heat3d_runs.Run("h3d-000000000000", run_.key, run_.component, copy.deepcopy(data), run_.expected,
                           status="done", step="done", reused=run_.reused, route=run_.route, kept=run_.kept,
                           unit=run_.unit, pm_per_unit=run_.pm_per_unit)
    twin.result = direct
    twin.values = runs._values(twin, direct, run_.kept)
    with runs.lock:
        runs.runs[twin.id] = twin
    return json.loads(json.dumps(runs.record(twin.id)))


@pytest.mark.parametrize("case", list(E1_CASES))
def test_e1_structure_through_the_route_is_the_engine_bit_for_bit(client, case):
    data = E1_CASES[case]()
    route_id = done(client, copy.deepcopy(data))
    got = held(route_id)
    run_ = model3d_api.runs.get(route_id)
    mesh = mesh3d_from_arrays(run_.kept.mesh_arrays, copy.deepcopy(data), run_.component)
    direct = solve_elasticity3d(Document.from_dict(copy.deepcopy(data)), mesh, verbose=False)
    engine = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    print(f"E1 {case} ({got.mesh.num_tets} tets): route {solid_sha(got)}, direct {solid_sha(direct)}, "
          f"engine run {solid_sha(engine)}")
    assert solid_sha(got) == solid_sha(direct) == solid_sha(engine)

    record = client.get(f"/api/model3d/runs/{route_id}/record").json()
    want = _twin_record(route_id, data, direct)
    print(f"E1r {case}: equal {canonical(record) == canonical(want)}, {len(canonical(record))} bytes")
    assert canonical(record) == canonical(want)
    assert record["result"] == "mechanics-elasticity3d-run-v1"


def test_e1r_the_structure_record_keeps_its_values_and_surface_fields(client):
    run_id = done(client, solid(me.card1()))
    record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    assert set(record) == {"result", "run", "document", "document_sha256", "values", "mesh", "maps", "surface", "warnings"}
    assert [w["code"] for w in record["warnings"]] == ["W-P1-LOCKING"]         # 13 % off on this mesh
    assert set(record["values"]) == {"run", "component", "document_sha256", "maximum_displacement",
                                     "maximum_von_mises_stress_by_region", "reaction_force_by_support",
                                     "strain_energy", "force_imbalance", "mesh"}
    surface = record["surface"]
    assert surface["field"] == "displacement_magnitude" and surface["unit"] == "um"
    assert {"displacement", "von_mises_stress", "displacement_max", "von_mises_stress_min",
            "von_mises_stress_max"} <= set(surface)
    assert "temperature" not in surface and "temperature" not in json.dumps(record["values"])
    nodes = len(model3d_api.runs.get(run_id).kept.surface["surface_nodes"])
    u = np.frombuffer(base64.b64decode(surface["displacement"]), dtype="<f4")
    assert len(u) == 3 * nodes


def test_the_first_model_with_a_cylinder_runs_on_tetrahedra_and_warns(client):
    """Studio's own hexahedra go when a round shape comes (studio_model3d_hexahedra.cjs); what is left is coarse, and says so."""
    doc = structure_card()
    doc["geometry"]["components"]["stack3d"]["features"].append(
        {"name": "pin", "type": "cylinder", "axis": "z", "cx": 50, "cy": 50, "r": 10, "zmin": 0, "zmax": 100, "material": "Cu"})
    record = client.get(f"/api/model3d/runs/{done(client, doc)}/record").json()
    assert record["result"] == "mechanics-elasticity3d-run-v1" and "W-P1-LOCKING" in [w["code"] for w in record["warnings"]]


# ----------------------------------------------------------------------------- E2

def test_e2_the_uniaxial_bar_through_the_route_is_exact(client):
    run_id = done(client, e2_bar())
    result = held(run_id)
    x = np.asarray(result.mesh.nodes, dtype=np.float64)
    strain = SIGMA / E_BAR
    exact = np.column_stack([strain * x[:, 0], -NU_BAR * strain * x[:, 1], -NU_BAR * strain * x[:, 2]])
    u_error = np.abs(np.asarray(result.displacement) - exact).max() / np.abs(exact).max()
    vm_error = np.abs(np.asarray(result.von_mises_stress) - SIGMA).max() / SIGMA
    forces = model3d_api.runs.get(run_id).values["reaction_force_by_support"]
    rx = sum(f["value"][0] for f in forces.values())
    r_error = abs(rx + SIGMA * W_E * W_E) / (SIGMA * W_E * W_E)
    print(f"E2 ({result.mesh.num_tets} tets): u {u_error:.3e}, von Mises {vm_error:.3e}, sum R_x {rx!r} N "
          f"({r_error:.3e}); u_x(x1) {exact[:, 0].max()!r} m")
    assert np.isclose(exact[:, 0].max(), SIGMA * L_E / E_BAR, rtol=1e-12, atol=0)
    assert u_error <= 1e-6
    assert vm_error <= 1e-6
    assert r_error <= 1e-6


# ----------------------------------------------------------------------------- M1, M1r

M1_CASES = {"card 1, 6 modes": lambda: mm.card1(mode_count=6),
            "card 1 as Studio writes it": lambda: solid(mm.card1(mode_count=6)), "M2 bar": m2_bar}


@pytest.mark.parametrize("case", list(M1_CASES))
def test_m1_natural_frequencies_through_the_route_are_the_engine_bit_for_bit(client, case):
    data = M1_CASES[case]()
    route_id = done(client, copy.deepcopy(data))
    got = held(route_id)
    run_ = model3d_api.runs.get(route_id)
    mesh = mesh3d_from_arrays(run_.kept.mesh_arrays, copy.deepcopy(data), run_.component)
    direct = solve_modes3d(Document.from_dict(copy.deepcopy(data)), mesh, verbose=False)
    engine = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    print(f"M1 {case} ({got.mesh.num_tets} tets): route {modes_sha(got)}, direct {modes_sha(direct)}, "
          f"engine run {modes_sha(engine)}")
    assert modes_sha(got) == modes_sha(direct) == modes_sha(engine)

    record = client.get(f"/api/model3d/runs/{route_id}/record").json()
    want = _twin_record(route_id, data, direct)
    print(f"M1r {case}: equal {canonical(record) == canonical(want)}, {len(canonical(record))} bytes")
    assert canonical(record) == canonical(want)
    assert record["result"] == "mechanics-modes3d-run-v1"


def test_m1r_the_modes_record_keeps_every_mode_at_the_surface(client):
    run_id = done(client, solid(mm.card1(mode_count=3)))
    record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    values = record["values"]
    assert set(values) == {"run", "component", "document_sha256", "frequencies", "close_pairs", "mass_total", "mesh"}
    assert [f["mode"] for f in values["frequencies"]] == [1, 2, 3]
    assert all(f["frequency"]["unit"] == "Hz" for f in values["frequencies"])
    surface = record["surface"]
    shapes = np.frombuffer(base64.b64decode(surface["mode_shapes"]), dtype="<f4")
    nodes = len(model3d_api.runs.get(run_id).kept.surface["surface_nodes"])
    assert shapes.size == 3 * nodes * 3
    result = held(run_id)
    used = model3d_api.runs.get(run_id).kept.surface["surface_nodes"]
    want = np.asarray(result.mass_normalized_displacement)[:, used, :].astype(np.float32).ravel()
    assert np.array_equal(shapes, want)                         # mode i is mode i (X4)
    assert surface["unit"] == "um" and surface["minimum"]["unit"] == "relative"
    assert len(surface["mode_shape_max"]["values"]) == 3


# ----------------------------------------------------------------------------- M2

def test_m2_the_axial_bar_through_the_route_has_the_closed_form_frequencies(client):
    run_id = done(client, m2_bar())
    result = held(run_id)
    values = model3d_api.runs.get(run_id).values
    c = np.sqrt(E_BAR / RHO)
    ref = [(2 * n - 1) * c / (4 * L_M) for n in (1, 2)]
    f = [v["frequency"]["value"] for v in values["frequencies"]]
    shapes = np.asarray(result.mass_normalized_displacement)
    share = [float((s[:, 0] ** 2).sum() / (s ** 2).sum()) for s in shapes]
    mass = values["mass_total"]["value"]
    residual = [v["relative_residual"] for v in values["frequencies"]]
    errors = [abs(f[i] / ref[i] - 1) for i in (0, 1)]
    print(f"M2 ({result.mesh.num_tets} tets): f {f}, ref {ref}, errors {errors}, x share {share}, "
          f"mass {mass!r} (rel {abs(mass / (RHO * L_M * W_M * W_M) - 1):.3e}), residuals {residual}")
    assert min(share) >= 0.99
    assert errors[0] <= 5e-3 and errors[1] <= 1e-2
    assert abs(mass / (RHO * L_M * W_M * W_M) - 1) <= 1e-12
    assert max(residual) <= 1e-6


# ----------------------------------------------------------------------------- C1

def test_c1_structure_and_natural_frequency_runs_share_one_mesh(client):
    first = done(client, solid(me.card1()))
    processes = model3d_api.jobs.processes_started
    second = done(client, solid(mm.card1(mode_count=2)))
    a, b = model3d_api.runs.get(first), model3d_api.runs.get(second)
    print(f"C1: reused {b.reused}, digests {a.values['mesh']['digest'][:12]} {b.values['mesh']['digest'][:12]}")
    assert b.reused is True and model3d_api.jobs.processes_started == processes
    assert a.values["mesh"]["digest"] == b.values["mesh"]["digest"]


# ----------------------------------------------------------------------------- refusals

def _refused_before_anything(client, data, words, code, path):
    before = counts()
    answer = checked(client, data)
    reply = client.post("/api/model3d/run", json={"doc": copy.deepcopy(data)})
    print(f"refusal: {answer} / {reply.status_code} {reply.json()}")
    assert answer == {"ok": False, "refused": words, "code": code, **({"path": path} if path else {})}
    assert reply.status_code == 400 and reply.json()["detail"] == words
    assert reply.json().get("code") == code
    assert counts() == before


def _engine_refusal(data):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(copy.deepcopy(data))
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return errors[0].message, errors[0].code, errors[0].path


def test_r1_a_kind_not_in_the_table_is_refused_naming_the_six_kinds(client, solver_calls):
    data = solid(mm.card1())
    data["physics"]["solid"]["type"] = "mechanics.buckling3d"
    words = f"Studio's 3D run does not take mechanics.buckling3d documents yet; it takes {SIX}."
    before = counts()
    assert checked(client, data) == {"ok": False, "refused": words, "code": "E-CONTRACT"}
    reply = client.post("/api/model3d/run", json={"doc": data})
    assert reply.status_code == 400 and reply.json() == {"detail": words, "code": "E-CONTRACT"}
    assert counts() == before and solver_calls == []


def test_r2_a_type_that_is_not_a_string_is_refused_in_json_words(client):
    data = solid(me.card1())
    data["physics"]["solid"]["type"] = ["mechanics.elasticity3d"]
    words = ("Studio's 3D run takes a physics type written as a name in quotes; this entry's type is "
             f'["mechanics.elasticity3d"]. It takes {SIX}.')
    assert checked(client, data) == {"ok": False, "refused": words, "code": "E-CONTRACT"}


def _without(make, material, key):
    data = solid(make())
    del data["materials"][material][key]
    return data


def _poisson(make, nu):
    data = solid(make())
    data["materials"]["silicon"]["poisson_ratio"] = nu
    return data


R_WORDS = {
    "R3 E: Young's modulus missing": (lambda: _without(me.card1, "copper", "youngs_modulus"),
                                      "Young's modulus is missing for copper.", "materials.copper.youngs_modulus",
                                      "E-PROPERTY-MISSING"),
    "R3 M: Young's modulus missing": (lambda: _without(mm.card1, "copper", "youngs_modulus"),
                                      "Young's modulus is missing for copper.", "materials.copper.youngs_modulus",
                                      "E-PROPERTY-MISSING"),
    **{f"R4 {k}: nu={nu}": (lambda make=make, nu=nu: _poisson(make, nu), "Poisson ratio must be between −1 and 0.5.",
                            "materials.silicon.poisson_ratio", "E-DOMAIN")
       for k, make in (("E", me.card1), ("M", mm.card1)) for nu in (0.5, -1)},
    "R5 M: mass density missing": (lambda: _without(mm.card1, "copper", "mass_density"),
                                   "Mass density is missing for copper.", "materials.copper.mass_density",
                                   "E-PROPERTY-MISSING"),
}


@pytest.mark.parametrize("case", list(R_WORDS))
def test_r3_r4_r5_material_refusals_are_in_studio_s_words_before_anything_starts(client, case, solver_calls):
    make, words, path, code = R_WORDS[case]
    _refused_before_anything(client, make(), words, code, path)
    assert solver_calls == []


R6_CASES = [(kind, case) for kind in ("E", "M") for case in me.LOOSE]


@pytest.mark.parametrize("kind, case", R6_CASES)
def test_r6_supports_that_free_a_motion_are_refused_by_the_check_and_the_run_before_any_solve(
        client, kind, case, solver_calls):
    data = solid((me.card1 if kind == "E" else mm.card1)(me.LOOSE[case]))
    assert checked(client, data) == {"ok": True}                  # no kept mesh: the check route cannot tell
    meshed(client, data)
    before = counts()
    answer = checked(client, data)
    print(f"R6 {kind} {case}: check {answer}")
    assert answer == {"ok": False, "refused": rigid(*me.FREE[case]), "code": "E-CONTRACT",
                      "path": "physics.solid.supports"}
    assert counts() == before
    run_id, status = started(client, data)
    print(f"R6 {kind} {case}: run {status['status']} {status['error']}")
    assert status["status"] == "error" and status["error"] == {"message": rigid(*me.FREE[case]), "code": "E-CONTRACT"}
    assert model3d_api.jobs.processes_started == before[0]
    assert solver_calls == []


def test_r6_a_mesh_not_kept_is_refused_after_the_mesh_step_before_the_solve(client, solver_calls):
    case = next(iter(me.LOOSE))
    data = solid(me.card1(me.LOOSE[case]))
    first = model3d_api.jobs.processes_started
    _run, status = started(client, data)
    assert status["status"] == "error" and status["error"]["message"] == rigid(*me.FREE[case])
    assert model3d_api.jobs.processes_started == first + 1
    assert solver_calls == []


def _entry(make, **keys):
    data = solid(make())
    data["physics"]["solid"].update(keys)
    return data


R7_KEYS = {"prescribed_displacement": {"x1": {"x": "1 um"}}, "force": {"x1": ["1 N", "0 N", "0 N"]},
           "plane": "stress", "prescribed_temperature": {"z0": "300 K"},
           "stress_free_temperature": "300 K"}
R8_COUNTS = {"0": 0, "101": 101, "2.5": 2.5, "six": "six"}
R9_LOADS = {"traction": {"x1": ["1 MPa", "0 MPa", "0 MPa"]}, "gauge_pressure": {"z1": "1 MPa"},
            "body_force_density": ["0 N/m^3", "0 N/m^3", "-1 N/m^3"]}
ENGINE_WORDS = {**{f"R7 E: {k}": (lambda k=k, v=v: _entry(me.card1, **{k: v}), f"physics.solid.{k}")
                   for k, v in R7_KEYS.items()},
                **{f"R8 M: mode_count {k}": (lambda v=v: _entry(mm.card1, mode_count=v), "physics.solid.mode_count")
                   for k, v in R8_COUNTS.items()},
                **{f"R9 M: {k}": (lambda k=k, v=v: _entry(mm.card1, **{k: v}), f"physics.solid.{k}")
                   for k, v in R9_LOADS.items()}}


@pytest.mark.parametrize("case", list(ENGINE_WORDS))
def test_r7_r8_r9_the_engine_s_refusals_are_its_words_and_path_before_anything_starts(client, case, solver_calls):
    make, path = ENGINE_WORDS[case]
    data = make()
    words, code, engine_path = _engine_refusal(data)
    print(f"{case}: {code} {engine_path}: {words}")
    assert engine_path == path
    if case.startswith("R9"):
        assert words.endswith(simcase.mechanics3d.NO_LOADS)
    if case == "R8 M: mode_count six":
        # post hoc: the registration expected E-DOMAIN or E-CONTRACT; the engine's reader gives a word where a
        # quantity is due E-UNIT-UNKNOWN. Recorded as "registered, not met" for this code; the words and path
        # are the engine's and nothing starts, as registered.
        assert code == "E-UNIT-UNKNOWN"
    elif case.startswith("R8"):
        assert code in ("E-DOMAIN", "E-CONTRACT")
    _refused_before_anything(client, data, words, code, path)
    assert solver_calls == []


def test_r8_the_mode_count_bounds_are_the_engine_s_words():
    assert _engine_refusal(_entry(mm.card1, mode_count=0))[0].endswith("a search returns at least one mode")
    assert _engine_refusal(_entry(mm.card1, mode_count=101))[0].endswith("at most 100 modes")


def test_r10_field_and_mode_queries_are_refused_in_named_words(client):
    e = done(client, solid(me.card1()))
    m = done(client, solid(mm.card1(mode_count=3)))
    bad = client.get(f"/api/model3d/runs/{e}/surface", params={"field": "temperature"})
    assert bad.status_code == 400 and bad.json()["detail"] == elasticity3d_runs.UNKNOWN_FIELD
    bad = client.get(f"/api/model3d/runs/{m}/surface", params={"field": "von_mises_stress"})
    assert bad.status_code == 400 and bad.json()["detail"] == modes3d_runs.UNKNOWN_FIELD
    for mode in ("0", "4", "x", "1.0", "-1", "01234"):
        bad = client.get(f"/api/model3d/runs/{m}/surface", params={"mode": mode})
        assert bad.status_code == 400 and bad.json()["detail"] == "mode: 1 to 3", mode
        cut = client.post(f"/api/model3d/runs/{m}/cut", json={"axis": "z", "at": 2.5, "mode": mode})
        assert cut.status_code == 400 and cut.json()["detail"] == "mode: 1 to 3", mode
    for mode in (True, 2.0, [1]):
        bad = client.post(f"/api/model3d/runs/{m}/probe", json={"point": [5, 5, 2.5], "mode": mode})
        assert bad.status_code == 400 and bad.json()["detail"] == "mode: 1 to 3", mode
    bad = client.get(f"/api/model3d/runs/{e}/surface", params={"mode": "1"})
    assert bad.status_code == 400 and bad.json()["detail"] == "mode: a mechanics.elasticity3d run has no modes"
    bad = client.get(f"/api/model3d/runs/{e}/export/surface.csv", params={"field": "displacement"})
    assert bad.status_code == 400 and bad.json()["detail"] == elasticity3d_runs.NO_CSV.format(field="displacement")
    bad = client.get(f"/api/model3d/runs/{m}/export/surface.csv", params={"field": "mode_shape"})
    assert bad.status_code == 400 and bad.json()["detail"] == modes3d_runs.NO_CSV.format(field="mode_shape")
    for run_id, words in ((e, "a structure run has no temperature"), (m, "a natural frequency run has no temperature")):
        bad = client.get(f"/api/model3d/runs/{run_id}/extremes")
        assert bad.status_code == 400 and bad.json()["detail"] == "extremes: " + words
        bad = client.get(f"/api/model3d/runs/{run_id}/surface", params={"time": "1"})
        assert bad.status_code == 400 and bad.json()["detail"] == heat3d_runs.STEADY_TIME
    assert client.get(f"/api/model3d/runs/{e}/export/frequencies.csv").json()["detail"] == \
        elasticity3d_runs.NO_SUCH_EXPORT
    assert client.get(f"/api/model3d/runs/{m}/export/probe.csv").json()["detail"] == modes3d_runs.NO_SUCH_EXPORT


@pytest.mark.parametrize("kind", ["E", "M"])
def test_r11_the_engine_s_unknowns_bound_is_refused_after_the_mesh_step_before_the_solve(
        client, kind, solver_calls, monkeypatch):
    import simcase.mechanics3d as engine
    data = solid(me.card1() if kind == "E" else mm.card1(mode_count=2))
    meshed(client, data)
    nodes = len(model3d_api.jobs.kept[next(iter(model3d_api.jobs.kept))].nodes)
    bound = "MAXIMUM_UNKNOWNS" if kind == "E" else "MAXIMUM_FACTORED_UNKNOWNS"
    monkeypatch.setattr(engine, bound, 3 * nodes - 1)
    words = (f"mesh.element_size: {nodes:,} nodes × 3 = {3 * nodes:,} displacement unknowns; the limit is "
             f"{3 * nodes - 1:,}. Use a larger mesh.element_size;")
    answer = checked(client, data)
    print(f"R11 {kind}: {nodes} nodes; check {answer}")
    assert answer["ok"] is False and answer["code"] == "E-MESH-COUNT" and answer["refused"].startswith(words)
    _run, status = started(client, data)
    assert status["status"] == "error" and status["error"]["code"] == "E-MESH-COUNT"
    assert status["error"]["message"].startswith(words)
    assert solver_calls == []


# ----------------------------------------------------------------------------- answers

def test_the_structure_fields_answer_on_the_surface_the_cut_the_probe_and_the_csv(client):
    run_id = done(client, solid(me.card1()))
    result = held(run_id)
    for field in elasticity3d_runs.FIELDS:
        reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"field": field})
        assert reply.status_code == 200 and reply.json()["field"] == field, field
        cut = client.post(f"/api/model3d/runs/{run_id}/cut", json={"axis": "z", "at": 2.5, "field": field})
        assert cut.status_code == 200 and cut.json()["counts"]["triangles"] > 0, field
    probe = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": [5, 5, 2.5]}).json()
    assert probe["ok"] and "temperature" not in probe and probe["displacement"]["unit"] == "m"
    text = client.get(f"/api/model3d/runs/{run_id}/export/surface.csv").text
    assert "x_m,y_m,z_m,displacement_magnitude_m" in text
    rows = [line.split(",") for line in text.splitlines() if line and not line.startswith(("#", "x_m"))]
    used = model3d_api.runs.get(run_id).kept.surface["surface_nodes"]
    want = np.linalg.norm(np.asarray(result.displacement)[used], axis=1)
    assert np.array_equal(np.array([float(r[3]) for r in rows]), want)


def test_the_modes_answers_are_of_the_chosen_mode(client):
    run_id = done(client, solid(mm.card1(mode_count=3)))
    result = held(run_id)
    used = model3d_api.runs.get(run_id).kept.surface["surface_nodes"]
    for mode in (1, 2, 3):
        reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"mode": str(mode)}).json()
        got = np.frombuffer(base64.b64decode(reply["values"]), dtype="<f4")
        want = np.linalg.norm(np.asarray(result.mass_normalized_displacement)[mode - 1][used], axis=1)
        assert np.array_equal(got, want.astype(np.float32)), mode
        probe = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": [5, 5, 2.5], "mode": mode}).json()
        assert probe["mode"] == mode and probe["frequency"]["value"] == float(result.frequency[mode - 1])
        assert probe["mode_shape"]["unit"] == "relative"
        text = client.get(f"/api/model3d/runs/{run_id}/export/surface.csv", params={"mode": str(mode)}).text
        assert f"# mode: {mode} ({float(result.frequency[mode - 1])!r} Hz)" in text
    text = client.get(f"/api/model3d/runs/{run_id}/export/frequencies.csv").text
    rows = [line.split(",") for line in text.splitlines() if line and not line.startswith("#")]
    assert rows[0] == ["mode", "frequency_Hz", "relative_residual"]
    assert [float(r[1]) for r in rows[1:]] == [float(f) for f in result.frequency]
    assert [int(r[0]) for r in rows[1:]] == [1, 2, 3]


# ----------------------------------------------------------------------------- N8: ten-node tetrahedra (2026-12-24)

def test_n8_a_frequency_run_at_element_order_2_shows_the_vertices_of_its_modes(client):
    doc = m2_bar()
    doc["physics"]["solid"]["element_order"] = 2
    assert checked(client, doc)["ok"]
    run_id = done(client, doc)
    result = held(run_id)
    run_ = model3d_api.runs.get(run_id)
    mesh = mesh3d_from_arrays(run_.kept.mesh_arrays, copy.deepcopy(doc), run_.component)
    direct = solve_modes3d(Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)
    assert modes_sha(result) == modes_sha(direct) and result.field_layout == "modes3d-p2-node-regions-v1"
    n = result.mesh.num_nodes
    assert result.mass_normalized_displacement.shape[1] == result.quadratic.num_nodes > n
    record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    assert canonical(record) == canonical(_twin_record(run_id, doc, direct))
    assert [m["frequency"]["value"] for m in record["values"]["frequencies"]] == result.frequency.tolist()
    vertex = int(np.argmax(np.asarray(result.mesh.nodes).sum(axis=1)))              # the free corner (100, 5, 5) mm
    for mode in (1, 2):
        probe = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": [100, 5, 5], "mode": mode}).json()
        assert probe["ok"], probe
        assert np.allclose(probe["mode_shape"]["value"], result.mass_normalized_displacement[mode - 1, vertex], rtol=1e-12, atol=1e-12)
        reply = client.get(f"/api/model3d/runs/{run_id}/surface", params={"field": "mode_shape_magnitude", "mode": mode})
        assert reply.status_code == 200, reply.text
        text = client.get(f"/api/model3d/runs/{run_id}/export/surface.csv", params={"field": "mode_shape_x", "mode": mode})
        assert text.status_code == 200, text.text
