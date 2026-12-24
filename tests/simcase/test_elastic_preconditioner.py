# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``physics.<n>.preconditioner`` of the static 3D elastic documents: the same answers with ``"amg"``, what the summary says of
the solve, and the refusals."""
import numpy as np
import pytest

from simcase import Document, DocumentError, mechanics3d, run
from simcase import thermal3d as t3

THERMAL = {"stress_free_temperature": "300 K", "prescribed_temperature": {"z0": "300 K", "z1": "400 K"}}
LOADED = {"traction": {"z1": ["1 MPa", "0 MPa", "-2 MPa"]}}


def document(kind="elasticity3d", size="0.8 mm", length=10, supports=None, **entry):
    """Steel under a softer half; the box is ``length`` mm long and 10 mm (2 mm when longer than 20) in the others."""
    side = 10 if length <= 20 else 2
    material = {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}, "tin": {"youngs_modulus": "50 GPa", "poisson_ratio": 0.36}}
    if kind == "thermoelastic3d":
        for values, expansion, conductivity in zip(material.values(), (12, 22), (50, 67)):
            values.update(linear_expansion_coefficient=f"{expansion} ppm/K", thermal_conductivity=f"{conductivity} W/(m K)")
    layers = [{"name": "low", "thickness": side/2, "material": "steel"}, {"name": "high", "thickness": side/2, "material": "tin"}]
    given = THERMAL if kind == "thermoelastic3d" else LOADED
    return {"openphysics": "0.3", "name": "block", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "background": {"material": None},
        "domain": {"xmin": 0, "xmax": length, "ymin": 0, "ymax": side, "zmin": 0, "zmax": side},
        "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": layers}]}}},
        "materials": material, "mesh": {"element_size": size},
        "physics": {"solid": {"type": f"mechanics.{kind}", "supports": supports or {"z0": "fixed"}, **given, **entry}}}


def solved(*args, **kw):
    return run(Document.from_dict(document(*args, **kw)), verbose=False)


def close(one, other, limit):
    assert np.max(np.abs(np.asarray(one) - np.asarray(other))) <= limit*np.max(np.abs(np.asarray(other)))


@pytest.mark.parametrize("kind, order", [("elasticity3d", None), ("thermoelastic3d", None), ("thermoelastic3d", 2)])
def test_amg_gives_the_answers_of_the_default(kind, order):
    pytest.importorskip("pyamg")
    entry = {} if order is None else {"element_order": order, "size": "1.6 mm"}
    default, amg = solved(kind, **entry), solved(kind, preconditioner="amg", **entry)
    close(amg.solid.displacement, default.solid.displacement, 1e-9)
    close(amg.solid.stress, default.solid.stress, 1e-8)
    report = amg.summary()["solver"]
    assert report["requested"] == report["preconditioner"] == "amg" and not report["factorized"]
    assert 0 < report["iterations"] < default.solid.solver_path["iterations"]/4
    assert f"elastic solve: {report['iterations']} iteration(s), preconditioner amg" in amg.log
    assert "solver" not in default.summary() and not any("elastic solve" in line for line in default.log)


def test_diagonal_is_the_default():
    absent, named = solved(), solved(preconditioner="diagonal")
    assert absent.solid.displacement.tobytes() == named.solid.displacement.tobytes()
    assert absent.solid.stress.tobytes() == named.solid.stress.tobytes()
    assert named.summary()["solver"] == {"requested": "diagonal", **absent.solid.solver_path}


def test_a_solve_that_is_factorized_says_so():
    """A small system, and a bar that reaches ten times its thickness from its support, are not iterated on."""
    pytest.importorskip("pyamg")
    for entry in ({"size": "2.5 mm"}, {"size": "0.35 mm", "length": 40, "supports": {"left": "fixed"}}):
        result = solved(preconditioner="amg", **entry)
        assert result.summary()["solver"] == {"requested": "amg", "preconditioner": None, "iterations": 0, "factorized": True}
        assert "elastic solve: factorized; preconditioner amg was not used" in result.log


def test_an_iteration_that_is_not_accepted_is_factorized_or_refused(monkeypatch):
    pytest.importorskip("pyamg")
    from galerkin import _spd_solve
    monkeypatch.setattr(_spd_solve, "amg_iteration_cap", lambda n: 3)
    result = solved(preconditioner="amg")
    assert result.summary()["solver"]["factorized"] and any("not accepted, and factorized instead" in line for line in result.log)
    monkeypatch.setattr(mechanics3d, "MAXIMUM_FACTORED_UNKNOWNS", 10)
    with pytest.raises(DocumentError) as refused:
        solved(preconditioner="amg")
    assert refused.value.code == "E-MESH-COUNT" and "did not solve this model" in str(refused.value)
    assert "preconditioner" not in str(refused.value)               # which a document without it is told of


@pytest.mark.parametrize("kind", ["elasticity3d", "thermoelastic3d"])
def test_the_key_is_refused_before_meshing(kind, monkeypatch):
    monkeypatch.setattr(t3, "build", lambda *args: pytest.fail("a mesh was built"))
    where = "physics.solid.preconditioner"
    with pytest.raises(DocumentError) as refused:
        solved(kind, preconditioner="ilu")
    assert refused.value.path == where
    monkeypatch.setattr("importlib.util.find_spec", lambda name: None)
    with pytest.raises(DocumentError) as refused:
        solved(kind, preconditioner="amg")
    assert refused.value.path == where and 'pip install "galerkin[amg]"' in str(refused.value)


def test_another_kind_does_not_take_the_key():
    data = document(preconditioner="amg")
    data["physics"]["solid"].update(type="mechanics.modes3d", mode_count=3)
    del data["physics"]["solid"]["traction"]
    for material in data["materials"].values():
        material["mass_density"] = "7800 kg/m^3"
    with pytest.raises(DocumentError) as refused:
        Document.from_dict(data).validate()
    assert refused.value.path == "physics.solid.preconditioner"


def test_solves_that_take_no_preconditioner_refuse_the_key():
    """On hexahedra and with links the key would have changed nothing without a word."""
    cells = document(preconditioner="amg", element_order=1)
    cells["mesh"]["element_type"] = "hexahedron"
    linked = document(preconditioner="amg", connections={"links": {"top": {
        "type": "rigid", "boundaries": ["z1"], "position": ["5 mm", "5 mm", "10 mm"]}}})
    linked["physics"]["solid"].pop("traction")
    for data, words in ((cells, "the solve on hexahedra chooses its own"), (linked, "a document with connections takes none")):
        with pytest.raises(DocumentError, match=words) as refused:
            Document.from_dict(data).validate()
        assert refused.value.path == "physics.solid.preconditioner"
