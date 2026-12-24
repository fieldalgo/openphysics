# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-FIELD-RESOLUTION`` of ``em.electrostatics3d``: the error that the mesh leaves in charges, capacitances and energy."""
from types import SimpleNamespace

import numpy as np
import pytest

from galerkin.electrostatics3d import capacitance_matrix_3d, solve_electrostatics_3d
from galerkin.mesh3d import box_mesh
from simcase import Document, run
from simcase._electroquasistatic_errors import electrostatic_mesh_errors

CODE = "W-FIELD-RESOLUTION"


def solved(n, scale=1.0, lift=0.0):
    """A cube of side ``scale`` in n^3 cells: its floor's middle third at 1 V, its whole top at ``lift`` V."""
    mesh = box_mesh(scale, scale, scale, n, n, n)
    x = np.asarray(mesh.nodes) / scale
    inside = (np.abs(x[:, 0] - 0.5) < 1 / 6 + 1e-9) & (np.abs(x[:, 1] - 0.5) < 1 / 6 + 1e-9)
    held = {"pad": (np.flatnonzero(inside & (x[:, 2] < 1e-9)), 1.0), "top": (np.flatnonzero(x[:, 2] > 1 - 1e-9), lift)}
    eps = {name: 2.0 for name in mesh.region_names}
    result = solve_electrostatics_3d(mesh, relative_permittivity=eps, conductors=held)
    matrix = capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"pad": held["pad"][0]}, ground=held["top"][0])

    def alone(name):
        return np.asarray(solve_electrostatics_3d(mesh, relative_permittivity=eps, conductors={
            n: (ids, float(n == name)) for n, (ids, _v) in held.items()}).electric_potential)
    look = SimpleNamespace(node_coordinates=np.asarray(mesh.nodes), cells=np.asarray(mesh.tets), _measure=mesh.volumes, mesh=mesh,
                           solver_arguments={"conductors": held, "relative_permittivity": eps}, solved=result, matrix_conductors=["pad"],
                           electric_potential=np.asarray(result.electric_potential), stored_energy=result.stored_energy,
                           capacitance_matrix=np.asarray(matrix))
    return look, alone


@pytest.mark.parametrize("scale", [1e-9, 1.0, 1e3])
def test_a_flat_electrode_is_told_at_any_size(scale):
    """Against the limit of 6, 12 and 24 cells . The estimate reads too low at the edge of a flat
    electrode on an insulated face, where the charge approaches its limit with the first power of the size: 0.36 of the error here, 0.57 at 48."""
    charge = [solved(n, scale)[0].solved.charge["pad"] for n in (6, 12, 24)]
    order = np.log2((charge[0] - charge[1]) / (charge[1] - charge[2]))
    limit = charge[2] - (charge[1] - charge[2]) / (2 ** order - 1)
    found = electrostatic_mesh_errors(*solved(6, scale))
    error = charge[0] / limit - 1
    assert error > 0.2 and 0.3 * error < found["charge"][0] < error
    # one conductor at 1 V against one at 0 V: the same quantity three times
    assert found["capacitance"][0] == pytest.approx(found["charge"][0], rel=1e-6)
    assert found["energy"][0] == pytest.approx(found["charge"][0], rel=1e-6)


def test_without_a_conductor_alone_the_energy_is_judged_alone():
    look, alone = solved(6)
    both = electrostatic_mesh_errors(look, alone)
    assert electrostatic_mesh_errors(look, None) == {"energy": both["energy"]}


def ball(size, **entry):
    """A sphere of 1 mm in a cube of 5 mm between grounded walls."""
    return {"openphysics": "0.3", "name": "ball", "materials": {"air": {"relative_permittivity": 1}},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": "air"},
                "domain": {f"{a}{m}": v for a in "xyz" for m, v in (("min", 0), ("max", 5))},
                "features": [{"name": "ball", "type": "sphere", "cx": 2.5, "cy": 2.5, "cz": 2.5, "r": 1, "material": None}]}}},
            "physics": {"p": {"type": "em.electrostatics3d", "prescribed_electric_potential": {
                "ball": "1 V", **dict.fromkeys(("x0", "x1", "y0", "y1", "z0", "z1"), "0 V")}, **entry}},
            "mesh": {"element_size": f"{size} mm"}}


def test_a_coarse_document_is_told_and_a_plate_is_not():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    result = run(Document.from_dict(ball(0.8)), verbose=False)
    summary = result.summary()
    note, = [d for d in summary["diagnostics"] if d["code"] == CODE]
    assert note["path"] == "mesh.element_size" and "the stored energy" in note["message"] and "An element_size of about" in note["message"]
    assert summary["estimated_mesh_error"] == result.field_error > 0.02 and "charge" in summary["estimated_mesh_error_of"]
    told = run(Document.from_dict(ball(0.8, accept={CODE: "a first look"})), verbose=False).summary()["diagnostics"]
    assert [d["acknowledged"] for d in told if d["code"] == CODE] == ["a first look"]


@pytest.fixture
def iterated():
    """The ball by ``amg-pcg``, and the same by a factor."""
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    pytest.importorskip("pyamg")
    return lambda **entry: run(Document.from_dict(ball(0.8, capacitance_matrix={"ground": ["x0"]}, **entry)), verbose=False)


def test_after_an_iteration_charges_and_capacitances_are_judged_too(iterated):
    direct = iterated()
    result = iterated(solver="amg-pcg")
    assert result.solver_report["path"] == "amg-pcg" and not result.matrix_fell_back
    assert result.field_error_of == direct.field_error_of and "energy" not in result.field_error_of
    assert result.field_error == pytest.approx(direct.field_error, rel=1e-6)


@pytest.mark.parametrize("error", [ValueError("not accepted"), MemoryError("no room")])
def test_what_could_not_be_judged_is_said_and_the_result_stands(iterated, monkeypatch, error):
    from simcase import _electroquasistatic_errors as errors
    judge = errors.electrostatic_mesh_errors

    def without(found, alone):
        if alone is not None:
            raise error
        return judge(found, None)
    monkeypatch.setattr(errors, "electrostatic_mesh_errors", without)
    result = iterated()
    said = result.summary()["estimated_mesh_error_of"]
    assert said.startswith("the stored energy; charges and capacitances were not judged") and str(error) in said
    monkeypatch.setattr(errors, "electrostatic_mesh_errors", lambda *_: (_ for _ in ()).throw(MemoryError("no room")))
    result = iterated()
    assert result.field_error_of.startswith("not estimated: MemoryError") and result.stored_energy > 0
