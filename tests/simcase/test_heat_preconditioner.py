# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``physics.<n>.preconditioner`` of ``thermal.steady3d``: the same answers with ``"amg"``, what the summary says, and the refusals."""
import numpy as np
import pytest

from simcase import Document, DocumentError, run
from simcase import thermal3d as t3

SINK = {"prescribed_temperature": {"z0": "300 K"}, "heat_source_density": "1e8 W/m^3"}
AIR = {"heat_transfer_coefficient": "100 W/(m^2 K)", "ambient_temperature": "290 K"}


def document(size="0.45 mm", conductivity="50 W/(m K)", **entry):
    """A cube of 10 mm: a metal under a poorer one."""
    layers = [{"name": "low", "thickness": 5, "material": "steel"}, {"name": "high", "thickness": 5, "material": "paste"}]
    return {"openphysics": "0.3", "name": "block", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "background": {"material": None},
        "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
        "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": layers}]}}},
        "materials": {"steel": {"thermal_conductivity": conductivity}, "paste": {"thermal_conductivity": "2 W/(m K)"}},
        "mesh": {"element_size": size}, "physics": {"heat": {"type": "thermal.steady3d", **SINK, **entry}}}


def solved(**kw):
    return run(Document.from_dict(document(**kw)), verbose=False)


def test_amg_gives_the_answer_of_the_default():
    pytest.importorskip("pyamg")
    default, amg = solved(convection={"z1": AIR}), solved(convection={"z1": AIR}, preconditioner="amg")
    assert np.max(np.abs(amg.temperature - default.temperature)) <= 1e-9 * np.ptp(default.temperature)
    report = amg.summary()["solver"]
    assert report["requested"] == report["preconditioner"] == "amg" and not report["factorized"]
    assert 0 < report["iterations"] < default.solution.solver_path["iterations"]/2
    assert f"heat solve: {report['iterations']} iteration(s), preconditioner amg" in amg.log
    assert "solver" not in default.summary() and not any("heat solve" in line for line in default.log)


def test_diagonal_is_the_default_and_a_small_system_is_factorized():
    absent, named = solved(), solved(preconditioner="diagonal")
    assert absent.temperature.tobytes() == named.temperature.tobytes()
    assert named.summary()["solver"] == {"requested": "diagonal", **absent.solution.solver_path}
    pytest.importorskip("pyamg")
    small = solved(size="2 mm", preconditioner="amg")
    assert small.summary()["solver"] == {"requested": "amg", "preconditioner": None, "iterations": 0, "factorized": True}
    assert "heat solve: factorized; preconditioner amg was not used" in small.log


def test_an_iteration_that_is_not_accepted_is_factorized(monkeypatch):
    pytest.importorskip("pyamg")
    from galerkin import _spd_solve
    direct = solved()
    monkeypatch.setattr(_spd_solve, "iteration_cap", lambda n: 3)
    result = solved(preconditioner="amg")
    assert result.summary()["solver"]["factorized"] and any("not accepted, and factorized instead" in line for line in result.log)
    assert np.max(np.abs(result.temperature - direct.temperature)) <= 1e-9 * np.ptp(direct.temperature)


@pytest.mark.parametrize("entry, words", [
    ({"radiation": {"z1": {"emissivity": 0.8, "ambient_temperature": "290 K"}}}, "radiation"),
    ({"natural_convection": {"z1": AIR}}, "natural_convection"),
    ({"conductivity": {"model": "temperature_table", "temperature": {"unit": "K", "values": [200, 600]},
                       "values": {"unit": "W/(m K)", "values": [60, 40]}}},
     "materials.steel.thermal_conductivity"), ({"preconditioner": "ilu"}, "ilu"), ({}, 'pip install "galerkin[amg]"')])
def test_the_key_is_refused_before_meshing(entry, words, monkeypatch):
    monkeypatch.setattr(t3, "build", lambda *args: pytest.fail("a mesh was built"))
    if not entry:
        monkeypatch.setattr("importlib.util.find_spec", lambda name: None)
    with pytest.raises(DocumentError) as refused:
        solved(**{"preconditioner": "amg", **entry})
    assert refused.value.path == "physics.heat.preconditioner" and words in str(refused.value)


def test_other_heat_documents_do_not_take_the_key():
    data = document(preconditioner="amg", initial_temperature="300 K")
    data["physics"]["heat"]["type"] = "thermal.transient3d"
    data["study"] = {"type": "transient", "time": ["0 s", "1 s"]}
    for material in data["materials"].values():
        material["volumetric_heat_capacity"] = "3e6 J/(m^3 K)"
    with pytest.raises(DocumentError) as refused:
        Document.from_dict(data).validate()
    assert refused.value.path == "physics.heat.preconditioner"
