# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D run of natural frequencies under load through ``POST /api/model3d/run``.

Registered before the implementation (2026-12-23). The run answers the bits of ``simcase.run`` (SP1); the shapes and
the static state at the surface are those of the saved arrays (SP5); the warnings are the run's (SP6) and go with every
export that holds a frequency (SP17); refusals are the kind's own (SP9); Cancel ends the solve process (SP10); a model
over Studio's memory is refused before it (SP11). These check the way from the engine to the page; the physics is
checked in ``test_mechanics_prestressed_modes3d.py``. The page is driven by
``studio_model3d_prestressed.cjs`` and ``tools/studio_browser/model3d_prestressed_browser.mjs``."""
import base64
import copy
import json
import time

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from physmat import units  # noqa: E402
from simcase import Document, build_thermal3d_mesh, run  # noqa: E402
from simcase.studio import heat3d_transient, model3d_api, prestressed_modes3d_runs, solve_limits, unit_menus  # noqa: E402
from test_mechanics_prestressed_modes3d import bar, example, pulled, two_materials  # noqa: E402
import studio_prestressed3d_fixtures as fx  # noqa: E402
from ten_node import field_at  # noqa: E402
from test_studio_em_acoustics3d import answer, client, decoded, done, started  # noqa: E402, F401

PAIRS = {"xx": (0, 0), "yy": (1, 1), "zz": (2, 2), "xy": (0, 1), "yz": (1, 2), "xz": (0, 2)}
def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def small(order):
    data = two_materials(order)
    data["mesh"]["element_size"] = "10 mm"
    return data


def test_sp1_sp5_the_route_answers_what_simcase_solves(client):  # noqa: F811
    """The example, then two materials under heat and every load at both element orders, on one kept mesh."""
    for data in (example(), small(1), small(2)):
        check_route(client, data)
    _run, status = started(client, pulled(-8e9, order=1))               # SP9, known in the solve: past the buckling load
    assert status["status"] == "error" and status["error"]["path"] == "physics.bar"
    assert "at or above the buckling load" in status["error"]["message"]


def check_route(client, data):  # noqa: F811
    run_id, direct = done(client, data), solved(data)
    held = model3d_api.runs.get(run_id)
    corners = len(direct.mesh.nodes)
    want = {"frequency": direct.frequency, "relative_residual": direct.relative_residual,
            "mass_normalized_displacement": direct.mass_normalized_displacement[:, :corners],
            "static_displacement": direct.static_displacement[:corners], "static_stress": direct.static_stress,
            "static_von_mises_stress": direct.static_von_mises_stress}
    assert sorted(held.result.arrays) == sorted(want)
    for name, value in want.items():
        assert np.array_equal(held.result.arrays[name], value), name
    s, values = direct.summary(), client.get(f"/api/model3d/runs/{run_id}/values").json()
    assert [f["mode"] for f in values["frequencies"]] == list(range(1, len(direct.frequency) + 1))
    assert [f["frequency"]["value"] for f in values["frequencies"]] == direct.frequency.tolist()
    for key in ("close_pairs", "static_state", "unstable_static_modes", "unloaded_frequencies", "element_order"):
        assert values[key] == json.loads(json.dumps(s[key])), key

    # the record: every mode and the whole static state at the surface, as float32
    record = client.get(f"/api/model3d/runs/{run_id}/record").json()
    assert record["result"] == "mechanics-prestressed-modes3d-run-v1"
    assert [w["code"] for w in record.get("warnings", [])] == [d.code for d in direct.doc.diagnostics if d.severity == "warning"]
    surface, nodes = record["surface"], held.kept.surface["surface_nodes"]
    triangles = np.asarray(nodes)[held.kept.surface["surface_triangles"]]
    tets = np.asarray(direct.mesh.tets)
    owners = [[t for t in np.flatnonzero((tets == tri[0]).any(axis=1)) if set(tri) <= set(tets[t].tolist())]
              for tri in triangles.tolist()]
    outer = np.array([len(t) == 1 for t in owners])                      # a face between two regions has two
    owner = np.array([t[0] for t, alone in zip(owners, outer) if alone])
    shapes = decoded(surface["mode_shapes"]).reshape(-1, len(nodes), 3)
    assert np.array_equal(shapes, want["mass_normalized_displacement"][:, nodes].astype(np.float32))
    assert np.array_equal(decoded(surface["static_displacement"]).reshape(-1, 3),
                          want["static_displacement"][nodes].astype(np.float32))
    assert np.array_equal(decoded(surface["static_von_mises_stress"])[outer],
                          direct.static_von_mises_stress[owner].astype(np.float32))
    for name, (i, j) in PAIRS.items():
        assert np.array_equal(decoded(surface[f"static_stress_{name}"])[outer], direct.static_stress[owner, i, j].astype(np.float32))
    size = np.linalg.norm(want["static_displacement"][nodes], axis=1)
    assert surface["static_displacement_magnitude_max"]["value"] == pytest.approx(size.max(), rel=1e-6)

    # a mode's answers differ by mode, the static state's do not
    one, two = (decoded(answer(client, run_id, "surface", field="mode_shape_x", mode=m)["values"]) for m in (1, 2))
    assert np.array_equal(one, shapes[0, :, 0]) and np.array_equal(two, shapes[1, :, 0]) and not np.array_equal(one, two)
    a, b = (answer(client, run_id, "surface", field="static_stress_zz", mode=m) for m in (1, 2))
    assert a == b
    assert client.get(f"/api/model3d/runs/{run_id}/surface", params={"mode": len(direct.frequency) + 1}).status_code == 400
    middle = [5, 5, 20]
    probe = client.post(f"/api/model3d/runs/{run_id}/probe", json={"point": middle, "mode": 2}).json()
    tet = probe["tetrahedron"]
    assert probe["mode"] == 2 and probe["frequency"]["value"] == direct.frequency[1]
    # the element's own field at the point, also between the corners of a ten-node one
    for name, field, entry in (("mode_shape", "mass_normalized_displacement", 1), ("static_displacement", "static_displacement", ...)):
        inside = field_at(direct, tet, probe["point_m"], field, entry)
        np.testing.assert_allclose(probe[name]["value"], inside, rtol=0, atol=1e-10 * np.abs(inside).max())
    assert probe["static_stress"]["value"]["zz"] == direct.static_stress[tet, 2, 2] and probe["static_stress"]["unit"] == "Pa"


def decoded_as_stored(name, text):
    kind = "<u4" if name in ("indices", "triangle_faces", "triangle_regions") else "<f4"
    return np.frombuffer(base64.b64decode(text), dtype=kind)


def assert_same_record(got, want, path="", scales=None):
    """Exact but for what the solve gives: 1e-6 of the size of its quantity, 1e-5 as float32 (the kernels of a BLAS differ)."""
    if isinstance(want, dict):
        assert list(got) == list(want), path
        if path == "":
            top = want["surface"]
            scales = {"stress": top["static_von_mises_stress_max"]["value"],
                      "displacement": top["static_displacement_magnitude_max"]["value"]}
        for key in want:
            assert_same_record(got[key], want[key], f"{path}.{key}", scales)
    elif isinstance(want, list):
        assert len(got) == len(want), path
        for k, (a, b) in enumerate(zip(got, want)):
            assert_same_record(a, b, f"{path}[{k}]", scales)
    elif path.endswith("relative_residual"):
        assert 0 <= got < 1e-6
    elif isinstance(want, float) and not path.startswith((".document", ".mesh")):
        size = next((v for k, v in scales.items() if k in path), 0) if path.startswith(".surface") else 0
        assert abs(got - want) <= 1e-6 * max(abs(want), size), path
    elif isinstance(want, str) and path.startswith(".surface.") and len(want) > 64:
        name = path.rsplit(".", 1)[1]
        a, b = decoded_as_stored(name, got), decoded_as_stored(name, want)
        if name == "mode_shapes":                    # the sign of an eigenvector is free
            a, b = a.reshape(3, -1), b.reshape(3, -1)
            a = a * np.sign(np.sum(a * b, axis=1, keepdims=True))
        size = max([float(np.abs(b).max())] + [v for k, v in scales.items() if k in name])
        assert a.shape == b.shape and np.abs(a.astype(float) - b).max() <= (0 if b.dtype.kind == "u" else 1e-5 * size), path
    else:
        assert got == want, path


@pytest.mark.parametrize("fixture", fx.CASES)
def test_sp6_sp17_the_warnings_are_the_run_s_and_go_with_every_frequency(client, fixture):  # noqa: F811
    make, stored_id, code = fx.CASES[fixture]
    data = make()
    run_id, direct = done(client, data), solved(data)
    want = [{k: d.as_dict().get(k) for k in ("code", "path", "message", "acknowledged")}
            for d in direct.doc.diagnostics if d.severity == "warning"]
    assert ([w["code"] for w in want if w["code"].startswith("W-PRESTRESS")]) == [code]
    fresh = json.loads(client.get(f"/api/model3d/runs/{run_id}/record").text.replace(run_id, stored_id))
    # the unstable bar has one linear element across its 10 mm, which does lock: unloaded, its first frequency is 19.6 kHz,
    # and 12.6 kHz on ten-node elements of 5 mm
    assert [w["code"] for w in fresh["warnings"]] == ["W-P1-LOCKING"] * (code == "W-PRESTRESS-UNSTABLE") + [code]     # the mesh is judged first
    assert_same_record(fresh, json.loads((fx.FIXTURES / fixture).read_text(encoding="utf-8")))   # the page's checks read it
    exported = json.loads(client.get(f"/api/model3d/runs/{run_id}/export/run.json").text)
    for record in (client.get(f"/api/model3d/runs/{run_id}/record").json(),
                   client.get(f"/api/model3d/runs/{run_id}/record", params={"maps": "not kept"}).json(), exported):
        assert record.get("warnings", []) == want
    for name in ("frequencies.csv", "surface.csv?field=mode_shape_x&mode=1", "surface.csv?field=static_stress_zz",
                 "cut.csv?field=mode_shape_x&mode=1&axis=z&at=20"):
        reply = client.get(f"/api/model3d/runs/{run_id}/export/{name}")
        assert reply.status_code == 200, reply.text
        head = [line for line in reply.text.splitlines() if line.startswith("#")]
        assert [w["code"] for w in want] == [line.split()[2] for line in head if line.startswith("# WARNING")], name
        assert reply.text.splitlines()[len(head)].startswith(("mode,frequency_Hz", "x_m,y_m,z_m"))
        assert any("(no mode)" in line for line in head) == ("static_stress" in name)
        assert any(line.startswith("# mode: 1") for line in head) == ("mode_shape" in name)
    if code == "W-PRESTRESS-UNSTABLE":
        assert client.get(f"/api/model3d/runs/{run_id}/values").json()["unstable_static_modes"] >= 1


def edited(**changes):
    data = bar(1e8, size="10 mm", order=1, length=40, static={"z0": "fixed"})
    for key, value in changes.items():
        data["physics"]["bar"].pop(key, None)
        if value is not None:
            data["physics"]["bar"][key] = value
    return data


REFUSED = {"no load": (dict(traction=None), ""), "empty static supports": (dict(prestress_supports={}), ".prestress_supports"),
           "no element order": (dict(element_order=None), ".element_order"),
           # known on the mesh only: the first of them ends its run, the check then answers from the kept mesh
           "loose static supports": (dict(prestress_supports={"z0": "roller"}), ".prestress_supports"),
           "a load on a held face": (dict(prestress_supports=None), ".traction.z1")}


def test_sp9_refusals_are_the_kind_s_at_the_value_and_the_mended_document_runs(client, monkeypatch):  # noqa: F811
    from simcase import DocumentError
    ended = 0
    for name, (changes, where) in REFUSED.items():
        data = edited(**changes)
        with pytest.raises(DocumentError) as err:
            solved(data)
        words = next((d.message for d in err.value.diagnostics if d.severity == "error"), str(err.value))
        reply = client.post("/api/model3d/run", json={"doc": data})
        if reply.status_code == 200:
            ended += 1
            while (status := client.get(f"/api/model3d/runs/{reply.json()['run']}").json())["status"] == "running":
                time.sleep(0.05)
            found = status["error"]
            assert client.post("/api/model3d/check", json={"doc": data}).json()["run"]["path"] == "physics.bar" + where
        else:
            found = {**reply.json(), "message": reply.json()["detail"]}
        assert (found["message"], found["path"]) == (words, "physics.bar" + where), name
    assert ended == 2
    first = done(client, edited())
    monkeypatch.setattr(heat3d_transient, "HELD_BYTES", 1)              # a run dropped for a later one asks for a new run
    second = done(client, edited(mode_count=2))
    reply = client.get(f"/api/model3d/runs/{first}/values")
    assert reply.status_code == 404 and reply.json()["detail"] == heat3d_transient.GONE
    assert client.get(f"/api/model3d/runs/{second}/values").status_code == 200


def test_sp10_cancel_ends_the_solve_and_the_next_run_starts(client):  # noqa: F811
    run_id = client.post("/api/model3d/run", json={"doc": bar(1e8, static={"z0": "fixed"}, size="3 mm")}).json()["run"]
    t0 = time.monotonic()
    while (process := model3d_api.runs.get(run_id).solve_process) is None:
        assert time.monotonic() - t0 < 60 and model3d_api.runs.get(run_id).status == "running"
        time.sleep(0.02)
    folder, t0 = model3d_api.runs.get(run_id).solve_dir, time.monotonic()
    assert client.post(f"/api/model3d/runs/{run_id}/cancel").json()["cancelled"]
    assert time.monotonic() - t0 < 2 and not process.is_alive() and not heat3d_transient.Path(folder).exists()
    assert model3d_api.runs.get(run_id).result is None
    reply = client.post("/api/model3d/run", json={"doc": edited()})
    assert reply.status_code == 200 and client.post(f"/api/model3d/runs/{reply.json()['run']}/cancel").json()["cancelled"]


def test_a_cancel_frees_the_child_slot_before_it_replies(client, monkeypatch):  # noqa: F811
    """Cancel ends the solve child and frees the one child slot itself, so a run started right after its reply is not
    refused as busy. The receiving thread freed it only when its pipe poll next woke: on Windows a child ended before
    it took its pipe's handle leaves no end-of-file, and runs started 30 to 70 ms after a cancel were refused with 429
    (the weekly Windows run). Before the change only that thread called release_slot."""
    import threading
    runs, calls = model3d_api.runs, []
    release, cancel = runs.meshes.release_slot, runs.cancel

    def recorded_release(owner):
        calls.append((owner, threading.get_ident()))
        release(owner)

    def recorded_cancel(run_id):
        calls.append(("cancel", threading.get_ident()))
        return cancel(run_id)

    monkeypatch.setattr(runs.meshes, "release_slot", recorded_release)
    monkeypatch.setattr(runs, "cancel", recorded_cancel)
    run_id = client.post("/api/model3d/run", json={"doc": bar(1e8, static={"z0": "fixed"}, size="3 mm")}).json()["run"]
    t0 = time.monotonic()
    while model3d_api.runs.get(run_id).solve_process is None:
        assert time.monotonic() - t0 < 60 and model3d_api.runs.get(run_id).status == "running"
        time.sleep(0.02)
    assert client.post(f"/api/model3d/runs/{run_id}/cancel").json()["solve"]["exited"]
    (cancelling,) = [ident for owner, ident in calls if owner == "cancel"]
    assert (run_id, cancelling) in calls


def test_sp11_a_model_over_studio_s_memory_is_refused_before_the_solve(client, monkeypatch):  # noqa: F811
    data = edited(element_order=2)
    mesh = build_thermal3d_mesh(Document.from_dict(copy.deepcopy(data)))
    need = solve_limits.memory(getattr(mesh, "mesh", mesh), 2)
    monkeypatch.setattr(solve_limits, "MAXIMUM_MEMORY", need)
    done(client, data)
    monkeypatch.setattr(solve_limits, "MAXIMUM_MEMORY", need * (1 - 1e-9))
    started_before = model3d_api.runs.solve_processes_started
    reply = client.post("/api/model3d/run", json={"doc": data})                       # the mesh is kept: at once
    assert reply.status_code == 400 and reply.json()["path"] == "mesh.element_size"
    assert "simcase run model.json" in reply.json()["detail"] and "element_order 1" in reply.json()["detail"]
    assert "element_order" not in solve_limits.OVER.format(need=5, limit=4, advice="")
    assert client.post("/api/model3d/check", json={"doc": data}).json()["run"]["refused"] == reply.json()["detail"]
    model3d_api.jobs.kept.clear()
    _run, status = started(client, data)                                              # after the mesh step
    assert status["error"] == {"message": reply.json()["detail"], "code": "E-MESH-COUNT", "path": "mesh.element_size"}
    assert model3d_api.runs.solve_processes_started == started_before


@pytest.mark.parametrize("order", [1, 2])
def test_sp11_the_bound_counts_what_the_factorization_holds(order):
    """The profile against the factor SuperLU makes of the same solid, both held in reverse Cuthill-McKee order."""
    from galerkin import QuadraticMesh3D
    from scipy.sparse import csr_matrix, identity, kron
    from scipy.sparse.linalg import splu
    from scipy.sparse.csgraph import reverse_cuthill_mckee
    mesh = build_thermal3d_mesh(Document.from_dict(bar(1e8, static={"z0": "fixed"}, size="5 mm", length=60)))
    mesh = getattr(mesh, "mesh", mesh)
    mesh = mesh if order == 1 else QuadraticMesh3D(mesh)
    tets, n = np.asarray(mesh.tets), len(np.asarray(mesh.nodes))
    k = tets.shape[1]
    graph = csr_matrix((np.ones(tets.size * k), (np.repeat(tets, k, axis=1).ravel(), np.tile(tets, (1, k)).ravel())), shape=(n, n))
    graph = graph + 1e6 * identity(n)
    solid = csr_matrix(kron(graph, np.ones((3, 3)) + 3 * np.eye(3)))
    place = reverse_cuthill_mckee(solid, symmetric_mode=True)
    factor = splu(solid[place][:, place].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
    counted = solve_limits.profile_entries(tets, n)
    linear = mesh if order == 1 else mesh.linear_mesh
    assert solve_limits.memory(linear, order) == solve_limits.BASE_MEMORY + solve_limits.BYTES_PER_ENTRY * counted
    assert 0.75 < factor.L.nnz / counted < 1.1


def test_the_static_fields_are_named_apart_from_the_modes():
    fields = prestressed_modes3d_runs.FIELDS
    assert {f for f, (_w, unit, _c) in fields.items() if unit != "relative"} == {f for f in fields if f.startswith("static_")}


def test_the_units_the_page_offers_are_the_registry_s():
    assert unit_menus.main(["--check"]) == 0
    page = (unit_menus.MENUS.parent / "workspace-model3d-prestressed.mjs").read_text(encoding="utf-8")
    assert all(f"MENUS.{name}" in page for name in ("traction", "gauge_pressure", "body_force_density"))
    assert "N/m^2" not in page and "MN/m^3" not in page                 # offered once and refused by the reader
    data = example()
    entry = data["physics"]["bar"]
    for unit in units.quantity("gauge_pressure").menu:
        entry["gauge_pressure"] = {"left": f"1 {unit}"}
        Document.from_dict(copy.deepcopy(data)).validate()
