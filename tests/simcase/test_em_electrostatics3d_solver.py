# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``physics.<n>.solver`` of an ``em.electrostatics3d`` document: the iterative solve, its limits and refusals."""
import json
from types import SimpleNamespace

import numpy as np
import pytest

from simcase import Document, DocumentError, run
from simcase import em_electrostatics3d as em

SOLVER = "physics.field.solver"


def document(matrix=True, **entry):
    """Two layers between plates; one side is a third conductor."""
    keys = {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1}
    layers = [{"name": "low", "thickness": 0.4, "material": "glass"},
              {"name": "high", "thickness": 0.6, "material": "air"}]
    field = {"type": "em.electrostatics3d",
             "prescribed_electric_potential": {"z1": "1 V", "left": "0.5 V", "z0": "0 V"}, **entry}
    if matrix:
        field["capacitance_matrix"] = {"ground": ["z0"]}
    return {"openphysics": "0.3", "name": "layers", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "domain": keys, "background": {"material": None},
        "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": layers}]}}},
        "materials": {"glass": {"relative_permittivity": 5}, "air": {"relative_permittivity": 1}},
        "physics": {"field": field}, "mesh": {"element_size": "0.2 mm"}}


def solved(**kw):
    return run(Document.from_dict(document(**kw)), verbose=False)


def refusal(data):
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(data), verbose=False)
    return caught.value


@pytest.mark.parametrize("matrix", [True, False])
def test_the_iterative_document_gives_the_direct_answers(matrix, tmp_path):
    pytest.importorskip("pyamg")
    direct, iterated = solved(matrix=matrix), solved(matrix=matrix, solver="amg-pcg")
    assert np.max(np.abs(iterated.electric_potential - direct.electric_potential)) <= 1e-12
    largest = max(abs(q) for q in direct.charge.values())
    assert all(abs(iterated.charge[name] - q) <= 1e-12*largest for name, q in direct.charge.items())
    if matrix:
        C = direct.capacitance_matrix
        assert np.max(np.abs(iterated.capacitance_matrix - C)) <= 1e-12*np.max(np.abs(C))
    report = iterated.summary()["solver"]
    assert report["requested"] == report["path"] == "amg-pcg" and report["iterations"] > 0
    assert report["last_correction"] <= 1e-12 and any(line.startswith("solver amg-pcg: ") for line in iterated.log)
    iterated.save(tmp_path/"run")
    assert json.loads((tmp_path/"run"/"summary.json").read_text(encoding="utf-8"))["solver"] == report


def test_direct_is_the_default_and_says_nothing_new():
    absent, named = solved(), solved(solver="direct")
    assert absent.electric_potential.tobytes() == named.electric_potential.tobytes()
    assert absent.capacitance_matrix.tobytes() == named.capacitance_matrix.tobytes()
    assert "solver" not in absent.summary() and not any("solver" in line for line in absent.log)


def test_a_solver_is_refused_before_meshing(monkeypatch):
    monkeypatch.setattr(em.t3, "build", lambda *args: pytest.fail("a mesh was built"))
    assert refusal(document(solver="amg")).path == SOLVER
    monkeypatch.setattr("importlib.util.find_spec", lambda name: None)
    error = refusal(document(solver="amg-pcg"))
    assert error.path == SOLVER and 'pip install "galerkin[amg]"' in str(error)


def test_the_node_limits():
    for nodes, solver, words in ((100_001, "direct", f'or set {SOLVER} to "amg-pcg" (up to 1,500,000 nodes'),
                                 (1_500_001, "direct", "the limit of em.electrostatics3d is 100,000"),
                                 (1_500_001, "amg-pcg", "with solver amg-pcg is 1,500,000")):
        with pytest.raises(DocumentError) as caught:
            em.check_size(SimpleNamespace(num_nodes=nodes), solver, "physics.field")
        assert words in str(caught.value) and caught.value.code == "E-MESH-COUNT"
        assert ("amg-pcg" in str(caught.value)) == (nodes == 100_001 or solver == "amg-pcg")
    em.check_size(SimpleNamespace(num_nodes=1_500_000), "amg-pcg", "physics.field")
    em.check_size(SimpleNamespace(num_nodes=100_000))


def test_an_iteration_that_fails_factors_a_small_mesh_and_refuses_a_large_one(monkeypatch):
    pytest.importorskip("pyamg")
    from galerkin import _spd_solve
    direct = solved()
    monkeypatch.setattr(_spd_solve, "iteration_cap", lambda n: 3)
    with pytest.warns(RuntimeWarning, match="solved by the direct factorization instead"):
        fallen = solved(solver="amg-pcg")
    report = fallen.summary()["solver"]
    assert report["path"] == "direct-fallback" and report["last_correction"] is None
    assert "solver amg-pcg: not accepted; solved by the direct factorization instead" in fallen.log
    assert fallen.electric_potential.tobytes() == direct.electric_potential.tobytes()
    monkeypatch.setattr(em, "MAXIMUM_NODES", 10)
    error = refusal(document(solver="amg-pcg"))
    assert error.path == "physics.field" and "direct_fallback is off, so nothing was factored" in str(error)
