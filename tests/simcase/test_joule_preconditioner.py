# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``physics.<n>.preconditioner`` of ``joule.steady3d``: the same answers, what the summary says, and the refusals."""
import numpy as np
import pytest

from simcase import Document, DocumentError, run
from simcase import thermal3d as t3

MODEL = {"model": "linear_resistivity", "reference_conductivity": "1e6 S/m", "reference_temperature": "300 K",
         "resistivity_temperature_coefficient": "0.004 1/K", "valid": {"temperature": ["250 K", "600 K"]}}
LOOP = {"initial_temperature": "300 K", "iteration": {"temperature_tolerance": "1 mK", "relative_tolerance": 1e-3, "relaxation_factor": 1},
        "prescribed_electric_potential": {"z0": "0 V", "z1": "1 mV"}}


def document(size="0.55 mm", conductivity="1e6 S/m", **entry):
    layers = [{"name": "low", "thickness": 5, "material": "steel"}, {"name": "high", "thickness": 5, "material": "copper"}]
    return {"openphysics": "0.3", "name": "block", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "background": {"material": None},
        "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
        "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": layers}]}}},
        "materials": {"steel": {"electrical_conductivity": conductivity, "thermal_conductivity": "15 W/(m K)"},
                      "copper": {"electrical_conductivity": "5.8e7 S/m", "thermal_conductivity": "400 W/(m K)"}},
        "mesh": {"element_size": size}, "physics": {"joule": {
            "type": "joule.steady3d", "prescribed_electric_potential": {"z0": "0 V", "z1": "20 mV"},
            "prescribed_temperature": {"z0": "300 K"}, **entry}}}


def solved(**kw):
    return run(Document.from_dict(document(**kw)), verbose=False)


@pytest.mark.parametrize("entry", [{}, {"conductivity": MODEL, **LOOP}])
def test_the_answers_are_the_same_and_the_summary_says_how(entry):
    pytest.importorskip("pyamg")
    default, amg = solved(**entry), solved(preconditioner="amg", **entry)
    rise = np.ptp(default.heat.temperature)
    assert np.max(np.abs(amg.heat.temperature - default.heat.temperature)) <= 1e-8 * rise
    assert amg.electric.joule_power == pytest.approx(default.electric.joule_power, rel=1e-8, abs=0)
    report = amg.summary()["solver"]
    assert report["requested"] == "amg"
    for what in ("electric", "heat"):
        assert report[what]["preconditioner"] == "amg" and not report[what]["factorized"]
        assert f"{what} solve: {report[what]['iterations']} iteration(s), preconditioner amg" in amg.log
    assert "solver" not in default.summary()
    path = default.electric.solver_path                          # the default iterates this block, and the log says so
    assert path["iterations"] and f"electric solve: {path['iterations']} iteration(s), preconditioner diagonal" in default.log


def test_the_key_is_refused_before_meshing(monkeypatch):
    monkeypatch.setattr(t3, "build", lambda *args: pytest.fail("a mesh was built"))
    newton = {"initial_temperature": "300 K", "iteration": {"temperature_tolerance": "1e-6 K", "method": "newton"}}
    for entry, words in (({"preconditioner": "ilu"}, "ilu"), ({"conductivity": MODEL, **newton, "preconditioner": "amg"}, "newton"), (None, "galerkin[amg]")):
        if entry is None:
            monkeypatch.setattr("importlib.util.find_spec", lambda name: None)
        with pytest.raises(DocumentError) as refused:
            solved(**(entry or {"preconditioner": "amg"}))
        assert refused.value.path == "physics.joule.preconditioner" and words in str(refused.value)


def test_a_small_document_says_nothing_of_its_electric_solve():
    result = solved(size="2.5 mm")
    assert result.electric.solver_path["factorized"] and not any("electric solve" in line for line in result.log)
