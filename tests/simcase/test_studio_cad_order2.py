# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Structural studies at ``element_order`` 2 (cad_document_v16.md section 15) through cad_study.run.

The models are those of test_studio_cad_structure.py (the stage 6a 20 x 10 x 5 mm plate). Fields linear in
space are exact on ten-node tetrahedra, vertices and edge nodes alike: a bar under an end force and a bar
heated uniformly. A field that is not linear (a cantilever bent by a tip force, a bar with a convective face
heated at one end) is compared with scikit-fem's ten-node solution on the same mesh, an independent
assembly: every node, within 1e-9 of the largest value. Until the document readers take the key (section
15.7), the tests take it out of the copy of the document the worker reads; the tests need the
CAD worker and the compiled mesher, and are skipped without them.
"""
import base64
import copy
import json
from pathlib import Path

import numpy as np
import pytest
import cad_worker

from simcase.studio import cad_heat, cad_limits, cad_structure, cad_study

FIXTURES = json.loads((Path(__file__).parent / "data" / "cad_physics_fixtures.json").read_text())
FACE = "body3/extrude2/sketch1/{}"
LEFT, RIGHT, BOTTOM, TOP = (FACE.format(f"side/{s}") for s in ("left", "right", "bottom", "top"))
START, END = FACE.format("start"), FACE.format("end")
E, NU, ALPHA, K, L, W, H = 70e9, 0.33, 2.3e-5, 167.0, 0.02, 0.01, 0.005
A = W * H
AXIAL = [dict(id="bc81", kind="displacement", dx=0, faces=[LEFT]),
         dict(id="bc82", kind="displacement", dy=0, faces=[BOTTOM]),
         dict(id="bc83", kind="displacement", dz=0, faces=[START])]


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture
def native():
    worker = cad_worker.worker_path()
    if not worker or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


@pytest.fixture
def order(monkeypatch):
    """Let the worker read a document whose study gives ``element_order``: the key is taken out of the copy
    the worker reads (its reader comes with section 15.7) and kept everywhere else."""
    from simcase.studio import cad_replay
    real = cad_replay.replay

    def replay(doc, *args, **kwargs):
        if isinstance(doc, dict) and doc.get("studies"):
            doc = dict(doc, studies=[{k: v for k, v in s.items() if k != "element_order"} for s in doc["studies"]])
        return real(doc, *args, **kwargs)

    monkeypatch.setattr(cad_replay, "replay", replay)


def material(**extra):
    out = dict(id="mat90", name="Aluminium", thermal_conductivity=K, density=2700.0, specific_heat=896.0,
               young_modulus=E, poisson_ratio=NU, thermal_expansion=ALPHA)
    out.update(extra)
    return out


def document(conditions, study, materials=None, studies=(), element_order=2):
    doc, refusal = cad_heat.upgrade_to_v6(copy.deepcopy(FIXTURES["plate"]))
    assert refusal is None, refusal
    return dict(doc, version=11, materials=materials or [material()], bodies=[dict(body="body3", material="mat90")],
                interfaces=[], conditions=[dict(c, unresolved=[]) for c in conditions],
                studies=[*studies, dict(dict(id="study99", name="Study"), **study,
                                        **({} if element_order is None else {"element_order": element_order}))])


def run(doc, h=2.0):
    return cad_study.run(doc, "study99", h, None, jobs=Jobs())


def unpack(text, dtype, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


def ten_node(field):
    """(every node (N + E, 3), vertices (N, 3), tetrahedra (T, 4), edges (E, 2)) of an order 2 record's field."""
    vertices = unpack(field["nodes_m"], "<f8", 3)
    edges = unpack(field["quadratic_edges"], "<u4", 2).astype(np.int64)
    return np.vstack([vertices, vertices[edges].mean(axis=1)]), vertices, \
        unpack(field["tetrahedra"], "<u4", 4).astype(np.int64), edges


def edge_count(tets):
    pairs = np.sort(tets[:, [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]]].reshape(-1, 2), axis=1)
    return len(np.unique(pairs, axis=0))


def test_a_bar_in_tension_is_exact_at_every_node(native, order):
    force = 1000.0
    reply = run(document(AXIAL + [dict(id="bc84", kind="force", fx=force, fy=0, fz=0, faces=[RIGHT])],
                         dict(kind="structural")))
    assert reply["ok"], reply
    record = reply["record"]
    assert record["mesh"]["element_order"] == 2
    nodes, vertices, tets, edges = ten_node(record["field"])
    assert record["mesh"]["quadratic_nodes"] == len(edges) == edge_count(tets)
    # section 15.5: what the elastic solve did, after the mesh
    assert list(record)[list(record).index("mesh") + 1] == "solver"
    assert set(record["solver"]) == {"preconditioner", "iterations", "factorized"}
    assert record["solver"]["factorized"] or record["solver"]["iterations"] > 0
    u = unpack(record["field"]["displacement_m"], "<f8", 3)
    assert len(u) == len(nodes)
    strain = force / (E * A)
    exact = np.column_stack([strain * nodes[:, 0], -NU * strain * nodes[:, 1], -NU * strain * nodes[:, 2]])
    assert np.abs(u - exact).max() <= 1e-9 * np.abs(exact).max()
    values = record["values"]
    assert values["reactions_n"]["bc81"] == pytest.approx([-force, 0, 0], abs=1e-9 * force)
    assert np.abs(values["force_balance_n"]).max() <= 1e-9 * force
    assert values["load_work_j"] == pytest.approx(force * strain * L, rel=1e-9)
    assert values["stress_work_j"] == pytest.approx(values["load_work_j"], rel=1e-9)
    assert 2 * values["bodies"]["body3"]["strain_energy_j"] == pytest.approx(values["stress_work_j"], rel=1e-12)
    assert unpack(record["field"]["von_mises_pa"], "<f8") == pytest.approx(force / A, rel=1e-9)
    assert len(unpack(record["surface"]["displacement"], "<f4")) == 3 * len(unpack(record["surface"]["von_mises"], "<f4"))


def test_order_1_written_is_the_absent_key_to_the_bit(native, order):
    conditions = AXIAL + [dict(id="bc84", kind="force", fx=0, fy=-200.0, fz=0, faces=[RIGHT])]
    written, absent = (cad_study.run(document(conditions, dict(kind="structural"), element_order=k), "study99", 2.0,
                                     None, jobs=Jobs(), reuse=False)["record"] for k in (1, None))
    for key in ("values", "field", "mesh", "mesh_key", "surface", "versions"):
        assert json.dumps(written[key]) == json.dumps(absent[key]), key
    assert "solver" not in written and "solver" not in absent     # an order 1 record is version 15's


def skfem_elastic(vertices, tets, held, traction=None, temperature=None, tref=None):
    """scikit-fem's ten-node elastic solution on the mesh: ``held`` {component: facet predicate} holds the
    component at every dof of those facets, ``traction`` (predicate, vector) loads facets, ``temperature`` (a
    scalar P2 field) adds the thermal strain. Returns (displacement at every dof (D, 3), the basis)."""
    skfem = pytest.importorskip("skfem")
    from skfem.helpers import div
    from skfem.models.elasticity import lame_parameters, linear_elasticity
    mesh = skfem.MeshTet(vertices.T.copy(), tets.T.copy())
    basis = skfem.Basis(mesh, skfem.ElementVector(skfem.ElementTetP2()), intorder=4)
    lam, mu = lame_parameters(E, NU)
    stiffness = skfem.asm(linear_elasticity(lam, mu), basis)
    load = np.zeros(basis.N)
    if traction is not None:
        where, vector = traction
        facets = skfem.FacetBasis(mesh, basis.elem, facets=mesh.facets_satisfying(where), intorder=4)

        @skfem.LinearForm
        def tract(v, w):
            return sum(vector[i] * v.value[i] for i in range(3))
        load += skfem.asm(tract, facets)
    if temperature is not None:
        scalar = skfem.Basis(mesh, skfem.ElementTetP2(), intorder=4)

        @skfem.LinearForm
        def thermal(v, w):
            return (3 * lam + 2 * mu) * ALPHA * (w["T"] - tref) * div(v)
        load += skfem.asm(thermal, basis, T=scalar.interpolate(temperature))
    fixed = np.concatenate([basis.get_dofs(mesh.facets_satisfying(where)).all(f"u^{c + 1}")
                            for c, where in held.items()])
    u = skfem.solve(*skfem.condense(stiffness, load, D=np.unique(fixed)))
    return u, basis


def to_skfem(nodes, basis):
    """The index of each of ``nodes`` among the basis's vector dofs (N, 3), matched by position."""
    locs = basis.doflocs
    key = {}
    for dof in range(0, locs.shape[1]):
        key.setdefault(tuple(np.round(locs[:, dof] * 1e12).astype(np.int64)), []).append(dof)
    out = np.array([key[tuple(np.round(p * 1e12).astype(np.int64))] for p in nodes])
    assert out.shape == (len(nodes), 3)
    return out


def test_a_cantilever_matches_scikit_fem_p2_on_the_same_mesh(native, order):
    force = -200.0
    reply = run(document([dict(id="bc80", kind="fixed", faces=[LEFT]),
                          dict(id="bc84", kind="force", fx=0, fy=force, fz=0, faces=[RIGHT])], dict(kind="structural")))
    assert reply["ok"], reply
    record = reply["record"]
    nodes, vertices, tets, _ = ten_node(record["field"])
    u = unpack(record["field"]["displacement_m"], "<f8", 3)
    left = lambda x: np.isclose(x[0], 0.0)              # noqa: E731
    right = lambda x: np.isclose(x[0], L)               # noqa: E731
    reference, basis = skfem_elastic(vertices, tets, {0: left, 1: left, 2: left}, (right, (0, force / A, 0)))
    ours = u.ravel()
    theirs = reference[to_skfem(nodes, basis)].ravel()
    assert np.abs(ours - theirs).max() <= 1e-9 * np.abs(theirs).max()
    values = record["values"]
    assert values["reactions_n"]["bc80"] == pytest.approx([0, -force, 0], abs=1e-9 * abs(force))
    assert values["stress_work_j"] == pytest.approx(values["load_work_j"], rel=1e-9)


def test_a_heated_bar_with_a_convective_face_matches_scikit_fem_p2(native, order):
    skfem = pytest.importorskip("skfem")
    h, ambient, hot, tref = 2000.0, 300.0, 400.0, 300.0
    conditions = [dict(id="bc70", kind="fixed_temperature", kelvin=hot, faces=[LEFT]),
                  dict(id="bc71", kind="convection", coefficient=h, ambient_kelvin=ambient, faces=[TOP]), *AXIAL]
    reply = run(document(conditions, dict(kind="thermo_structural", reference_kelvin=tref)))
    assert reply["ok"], reply
    record = reply["record"]
    nodes, vertices, tets, _ = ten_node(record["field"])
    T = unpack(record["field"]["temperature_k"], "<f8")
    assert len(T) == len(nodes)
    # the heat: scikit-fem's ten-node solve with the same fixed dofs and convection
    from skfem.models.poisson import laplace, mass, unit_load
    mesh = skfem.MeshTet(vertices.T.copy(), tets.T.copy())
    scalar = skfem.Basis(mesh, skfem.ElementTetP2(), intorder=4)
    top = skfem.FacetBasis(mesh, scalar.elem, facets=mesh.facets_satisfying(lambda x: np.isclose(x[1], W)), intorder=4)
    system = K * skfem.asm(laplace, scalar) + h * skfem.asm(mass, top)
    rhs = h * ambient * skfem.asm(unit_load, top)
    held = scalar.get_dofs(mesh.facets_satisfying(lambda x: np.isclose(x[0], 0.0))).all()
    x = np.zeros(scalar.N)
    x[held] = hot
    reference_T = skfem.solve(*skfem.condense(system, rhs, x=x, D=held))
    index = {tuple(np.round(p * 1e12).astype(np.int64)): i for i, p in enumerate(scalar.doflocs.T)}
    mine = np.array([index[tuple(np.round(p * 1e12).astype(np.int64))] for p in nodes])
    assert np.abs(T - reference_T[mine]).max() <= 1e-9 * (hot - ambient)
    heat = record["values"]["heat"]
    assert abs(heat["balance_w"]) <= 1e-9 * abs(heat["conditions_w"]["bc70"])
    assert heat["conditions_w"]["bc70"] == pytest.approx(-heat["conditions_w"]["bc71"], rel=1e-9)
    # the structure: scikit-fem's elastic solve loaded by scikit-fem's own temperature
    u = unpack(record["field"]["displacement_m"], "<f8", 3)
    held_axes = {0: lambda x: np.isclose(x[0], 0.0), 1: lambda x: np.isclose(x[1], 0.0), 2: lambda x: np.isclose(x[2], 0.0)}
    reference, basis = skfem_elastic(vertices, tets, held_axes, temperature=reference_T, tref=tref)
    theirs = reference[to_skfem(nodes, basis)].ravel()
    assert np.abs(u.ravel() - theirs).max() <= 1e-9 * np.abs(theirs).max()
    s = record["values"]["structure"]
    assert s["stress_work_j"] == pytest.approx(s["load_work_j"], rel=1e-9)
    assert np.abs(s["force_balance_n"]).max() <= 1e-9 * s["thermal_force_n"]


def test_a_free_bar_heated_uniformly_is_exact_at_every_node(native, order):
    fixed = dict(id="bc70", kind="fixed_temperature", kelvin=400, faces=[LEFT, RIGHT])
    reply = run(document([fixed, *AXIAL], dict(kind="thermo_structural", reference_kelvin=300)))
    assert reply["ok"], reply
    field = reply["record"]["field"]
    nodes = ten_node(field)[0]
    assert unpack(field["temperature_k"], "<f8") == pytest.approx(400, rel=1e-9)
    u = unpack(field["displacement_m"], "<f8", 3)
    assert np.abs(u - ALPHA * 100 * nodes).max() <= 1e-9 * ALPHA * 100 * L
    assert np.abs(unpack(field["von_mises_pa"], "<f8")).max() <= 1e-6 * E * ALPHA * 100


def test_order_2_refuses_a_named_heat_study_then_tables_before_meshing(native, order):
    warm = dict(id="study98", name="Warm-up", kind="transient_heat", initial_kelvin=300,
                time=dict(end_s=2.0, steps=4, save_every=2))
    fixed = dict(id="bc70", kind="fixed_temperature", kelvin=400, faces=[LEFT, RIGHT])
    table = dict(kelvin=[200.0, 500.0], values=[E, 0.9 * E])
    doc = document([fixed, *AXIAL], dict(kind="thermo_structural", reference_kelvin=300, heat="study98"),
                   materials=[material(young_modulus=table)], studies=[warm])
    doc["version"] = 14                                  # temperature tables (cad_document_v14.md section 4)
    reply = run(doc)
    assert (reply["code"], reply["path"], reply["params"]) == (
        "CAD_ELEMENT_ORDER", "/studies/1/element_order", dict(reason="heat_study", element_order=2, study="study98"))
    doc = document([fixed, *AXIAL], dict(kind="thermo_structural", reference_kelvin=300),
                   materials=[material(young_modulus=table)])
    doc["version"] = 14
    reply = run(doc)
    assert (reply["code"], reply["params"]) == ("CAD_ELEMENT_ORDER", dict(
        reason="tables", element_order=2, bodies=["body3"], properties=["young_modulus"]))


def test_order_2_answers_a_structural_table_before_version_14s_table_refusal(native, order):
    table = dict(kelvin=[250.0, 600.0], values=[E, 0.9 * E])
    doc = document(AXIAL + [dict(id="bc84", kind="force", fx=1000.0, fy=0, fz=0, faces=[RIGHT])],
                   dict(kind="structural"), materials=[material(young_modulus=table)])
    doc["version"] = 14
    reply = run(doc)
    assert (reply["code"], reply["path"], reply["params"]) == ("CAD_ELEMENT_ORDER", "/studies/0/element_order", dict(
        reason="tables", element_order=2, bodies=["body3"], properties=["young_modulus"]))
    assert cad_study.run(document(doc["conditions"], dict(kind="structural"), materials=doc["materials"],
                                  element_order=None) | dict(version=14), "study99", 2.0, None,
                         jobs=Jobs())["code"] == "CAD_MATERIAL_RANGE"


def test_an_order_2_record_exports_ten_node_tetrahedra(native, order, tmp_path):
    meshio = pytest.importorskip("meshio")
    from simcase import export
    force = 1000.0
    record = run(document(AXIAL + [dict(id="bc84", kind="force", fx=force, fy=0, fz=0, faces=[RIGHT])],
                          dict(kind="structural")))["record"]
    nodes, vertices, tets, edges = ten_node(record["field"])
    path = export.export_cad_record(record, tmp_path / "fields.vtu")
    mesh = meshio.read(path)
    assert [block.type for block in mesh.cells] == ["tetra10"] and len(mesh.cells[0].data) == len(tets)
    assert np.array_equal(mesh.points, nodes)
    cells = mesh.cells[0].data
    assert np.array_equal(cells[:, :4], tets)
    # each edge node is the midpoint of its tetrahedron's edge, in VTK's (and galerkin's) edge order
    pairs = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
    for k, (a, b) in enumerate(pairs):
        assert np.array_equal(mesh.points[cells[:, 4 + k]], (vertices[tets[:, a]] + vertices[tets[:, b]]) / 2)
    u = mesh.point_data["displacement"]
    assert np.array_equal(u, unpack(record["field"]["displacement_m"], "<f8", 3))
    strain = force / (E * A)
    assert np.abs(u[:, 0] - strain * nodes[:, 0]).max() <= 1e-9 * strain * L
    assert np.array_equal(mesh.cell_data["regions"][0], unpack(record["field"]["regions"], "<u4"))
    with meshio.xdmf.TimeSeriesReader(export.export_cad_xdmf(record, tmp_path / "fields.xdmf")) as reader:
        points, blocks = reader.read_points_cells()
        _, point_data, _ = reader.read_data(0)
    assert [block.type for block in blocks] == ["tetra10"] and np.array_equal(blocks[0].data, cells)
    assert np.array_equal(points, nodes) and np.array_equal(point_data["displacement"], u)


def test_the_summary_echoes_a_written_element_order_first_in_python_and_studio(tmp_path):
    import subprocess
    from simcase.studio import cad_sweep
    records = json.loads((Path(__file__).parent / "cad_structure_records.json").read_text())["records"]
    plain = records["structural_tension"]
    written = {k: copy.deepcopy(plain) for k in (1, 2)}
    for k, r in written.items():
        r["document"]["studies"][0]["element_order"] = k
    base = cad_sweep.record_summary(plain)
    assert base[0][0] != "element_order"
    for k, r in written.items():
        assert cad_sweep.record_summary(r) == [["element_order", float(k)], *base]
    # Studio's cadRecordSummary gives the same pairs (section 15.5: both readers)
    module = Path(cad_sweep.__file__).parent / "static" / "workspace-cad-summary.mjs"
    source = tmp_path / "records.json"
    source.write_text(json.dumps([plain, written[1], written[2]]))
    script = (f"import({json.dumps(module.as_uri())}).then(M=>{{const rs=JSON.parse(require('fs').readFileSync("
              f"{json.dumps(str(source))},'utf8'));console.log(JSON.stringify(rs.map(r=>M.cadRecordSummary(r))));}})")
    try:
        out = subprocess.run(["node", "-e", script], capture_output=True, text=True, check=True, timeout=60).stdout
    except FileNotFoundError:
        pytest.skip("Node.js required")
    js = json.loads(out)
    assert [[n for n, _ in s] for s in js] == [[n for n, _ in s] for s in
                                               (base, cad_sweep.record_summary(written[1]), cad_sweep.record_summary(written[2]))]
    assert js[1][0] == ["element_order", 1] and js[2][0] == ["element_order", 2]


def test_studio_reads_saves_and_opens_order_2_records_and_still_refuses_broken_ones(native, order, tmp_path, monkeypatch):
    """Section 15.5 in Studio's reader (workspace-cad-heat-record.mjs): a session holding order 1, order 2 and
    thermo-structural order 2 records, and one solved again after a memory stop (``solver.memory_stop``), is written
    and opened again with its records unchanged; an order 2 record with the field of order 1, an unknown key, a wrong
    edge table or a malformed memory stop is refused, as is order 1 with order 2's keys."""
    import subprocess
    force = 1000.0
    # element_order is a version 16 key: the documents Studio keeps are of the current version, 17
    structural = dict(document(AXIAL + [dict(id="bc84", kind="force", fx=force, fy=0, fz=0, faces=[RIGHT])], dict(kind="structural")), version=17)
    records = {"order1": run(dict(structural, studies=[{k: v for k, v in s.items() if k != "element_order"}
                                                      for s in structural["studies"]]))["record"],
               "order2": run(structural)["record"],
               "thermo2": run(dict(document([dict(id="bc85", kind="fixed_temperature", kelvin=350.0, faces=[LEFT]), *AXIAL],
                                            dict(kind="thermo_structural", reference_kelvin=300)), version=17))["record"]}
    # a run whose first solve was stopped at the memory limit and solved again without factoring (section 15.4)
    from test_studio_cad_order2_limits import Jobs as Slots, bimetal_cantilever, stop_first_solve
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "8192")
    stop_first_solve(monkeypatch)
    records["stopped"] = cad_study.run(bimetal_cantilever(2.0), "study99", 2.0, None, jobs=Slots())["record"]
    assert all(r is not None for r in records.values()), records
    assert records["stopped"]["solver"]["memory_stop"]["limit_mb"] == 8192
    nodes = len(base64.b64decode(records["order2"]["field"]["nodes_m"])) // 24
    assert records["order2"]["mesh"]["element_order"] == 2 and "solver" in records["order2"]
    broken = {}
    # the field of order 1 under order 2's keys: the displacement holds the vertices only
    b = copy.deepcopy(records["order2"])
    b["field"]["displacement_m"] = base64.b64encode(base64.b64decode(b["field"]["displacement_m"])[:nodes * 24]).decode()
    broken["vertices only"] = b
    b = copy.deepcopy(records["order2"]); b["field"]["extra"] = ""; broken["unknown field key"] = b
    b = copy.deepcopy(records["order2"]); b["extra"] = 1; broken["unknown top key"] = b
    b = copy.deepcopy(records["order2"]); del b["solver"]; broken["no solver"] = b
    b = copy.deepcopy(records["order2"]); b["solver"]["preconditioner"] = "ilu"; broken["unknown preconditioner"] = b
    b = copy.deepcopy(records["order2"]); del b["field"]["quadratic_edges"]; broken["no edge table"] = b
    b = copy.deepcopy(records["order2"])
    edges = np.frombuffer(base64.b64decode(b["field"]["quadratic_edges"]), dtype="<u4").copy(); edges[0] = nodes
    b["field"]["quadratic_edges"] = base64.b64encode(edges.tobytes()).decode(); broken["edge outside the mesh"] = b
    b = copy.deepcopy(records["order2"]); b["mesh"]["quadratic_nodes"] += 1; broken["edge count"] = b
    b = copy.deepcopy(records["order1"]); b["mesh"]["element_order"] = 2; broken["order 1 with an order"] = b
    b = copy.deepcopy(records["stopped"]); b["solver"]["factorized"] = True; broken["memory stop yet factored"] = b
    b = copy.deepcopy(records["stopped"]); b["solver"]["memory_stop"]["mechanism"] = "oom"; broken["stop mechanism"] = b
    b = copy.deepcopy(records["stopped"]); del b["solver"]["memory_stop"]["limit_mb"]; broken["stop without limit"] = b
    source = tmp_path / "records.json"
    source.write_text(json.dumps({"good": records, "broken": broken}))
    static = Path(cad_study.__file__).parent / "static"
    script = (f"Promise.all([import({json.dumps((static / 'workspace-cad-heat-record.mjs').as_uri())}),"
              f"import({json.dumps((static / 'workspace-model3d-session.mjs').as_uri())}),"
              f"import({json.dumps((static / 'workspace-cad-element-order.mjs').as_uri())})]).then(([R,S,E])=>{{"
              f"const x=JSON.parse(require('fs').readFileSync({json.dumps(str(source))},'utf8'));"
              "const good=Object.values(x.good),doc=x.good.order2.document;"
              "const text=S.writeModel3dSession(doc,null,good);"
              "const back=S.readModel3dSession(JSON.parse(text));"
              "const again=S.writeModel3dSession(back.document,null,back.runs);"
              "console.log(JSON.stringify({good:Object.fromEntries(Object.entries(x.good).map(([k,r])=>[k,R.isCadStructuralRecord(r)])),"
              "broken:Object.fromEntries(Object.entries(x.broken).map(([k,r])=>[k,R.isCadStructuralRecord(r)])),"
              "same:JSON.stringify(back.runs)===JSON.stringify(good),again:again===text,"
              "stop:back.runs.map(E.recordMemoryStopText)}));})")
    try:
        proc = subprocess.run(["node", "-e", script], capture_output=True, text=True, timeout=120)
    except FileNotFoundError:
        pytest.skip("Node.js required")
    assert proc.returncode == 0, proc.stderr
    got = json.loads(proc.stdout)
    assert got["good"] == {"order1": True, "order2": True, "thermo2": True, "stopped": True}
    assert got["broken"] == {k: False for k in broken}
    assert got["same"] and got["again"]
    # the reopened records in words: only the one solved again says why, with the server's limit and preconditioner
    said = dict(zip(records, got["stop"]))
    assert {k: v for k, v in said.items() if k != "stopped"} == {"order1": None, "order2": None, "thermo2": None}
    again = {"amg": "with the AMG iteration", "diagonal": "with the diagonal iteration", None: "without factoring"}
    assert said["stopped"]["en"].startswith("The direct solve was stopped at the 8,192 MB memory limit")
    assert said["stopped"]["en"].endswith(f"; the structure was solved again {again[records['stopped']['solver']['preconditioner']]}.")
