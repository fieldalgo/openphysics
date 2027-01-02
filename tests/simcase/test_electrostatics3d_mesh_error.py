# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-FIELD-RESOLUTION`` of ``em.electrostatics3d``: the error that the mesh leaves in charges, capacitances and energy."""
from collections import UserDict
from types import SimpleNamespace

import numpy as np
import pytest

from galerkin.electrostatics3d import ElectrostaticFactor3D, capacitance_matrix_3d, solve_electrostatics_3d
from galerkin.kernels import conductors_alone
from galerkin.mesh3d import box_mesh
from simcase import Document, run
from simcase import em_electrostatics3d as kind
from simcase import _electroquasistatic_errors as errors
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

    alone = {name: np.asarray(solve_electrostatics_3d(mesh, relative_permittivity=eps, conductors={
        n: (ids, float(n == name)) for n, (ids, _v) in held.items()}).electric_potential) for name in held}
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


def test_what_has_no_conductor_alone_is_not_judged():
    look, alone = solved(6)
    both = electrostatic_mesh_errors(look, alone)
    assert set(both) == {"energy", "charge", "capacitance"}
    assert electrostatic_mesh_errors(look, {}) == {"energy": pytest.approx(both["energy"])}
    assert electrostatic_mesh_errors(look, {"top": alone["top"]})["charge"][1] == "the charge of 'top'"


def test_the_products_of_all_potentials_at_once_are_those_of_each_two():
    look, alone = solved(5)
    e = errors._Estimate(look)
    weight, potentials = np.linspace(1.0, 3.0, len(e.cells)), [look.electric_potential, *alone.values()]
    each = [e.off(e.field(v)) for v in potentials]
    apart = np.array([[e.product(a, b, weight) for b in each] for a in each])
    for block in (7, 20_000):
        together = e.products(potentials, weight, block=block)
        assert together == pytest.approx(np.moveaxis(apart, 2, 0), rel=1e-10, abs=1e-12 * np.abs(apart).max())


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
    return lambda **entry: run(Document.from_dict(ball(0.8, capacitance_matrix={"ground": ["x0", "x1", "y0", "y1", "z0", "z1"]},
                                                    **entry)), verbose=False)


def test_after_an_iteration_charges_and_capacitances_are_judged_too(iterated, monkeypatch):
    from galerkin import _spd_solve
    direct, counted, pcg = iterated(), [], _spd_solve.pcg

    def counting(*args, **kwargs):
        counted.append(kwargs.get("rtol"))
        return pcg(*args, **kwargs)
    monkeypatch.setattr(_spd_solve, "pcg", counting)
    monkeypatch.setattr(kind, "SHARE", 10.0)
    result = iterated(solver="amg-pcg")
    assert result.solver_report["path"] == "amg-pcg" and not result.matrix_fell_back
    assert result.field_error_of == direct.field_error_of and "energy" not in result.field_error_of
    assert result.field_error == pytest.approx(direct.field_error, rel=0.05)
    # the ball's column is the matrix's, five of the six walls are iterated loosely, the last is the rest
    assert counted.count(kind.LOOSE) == 5 and set(counted) == {None, kind.LOOSE}


def test_what_the_budget_leaves_out_is_said(iterated, monkeypatch):
    monkeypatch.setattr(kind, "SHARE", 0.0)
    summary = iterated(solver="amg-pcg").summary()
    note, = [d for d in summary["diagnostics"] if d["code"] == "W-CHARGE-NOT-JUDGED"]
    said = summary["estimated_mesh_error_of"].partition("not judged, to save time: the charge of ")[2]
    assert set(said.split(", ")) == {repr(w) for w in ("x0", "x1", "y0", "y1", "z0", "z1")} and said in note["message"]
    assert "physics.p.capacitance_matrix" in note["message"]
    result = iterated()                                                        # a factor serves all
    assert "not judged" not in result.field_error_of
    assert "W-CHARGE-NOT-JUDGED" not in {d["code"] for d in result.summary()["diagnostics"]}


def test_the_smallest_charges_are_judged_first(iterated, monkeypatch):
    """Their relative errors are the largest. A charge that is not judged in any case is not named."""
    from galerkin import kernels
    asked = []

    def nothing(factor, held, **options):
        asked.append(list(held))
        return {}, 0
    monkeypatch.setattr(kernels, "conductors_alone", nothing)
    volts = {"ball": "1 V", "x0": "0.1 V", "x1": "0 V", "y0": "0 V", "y1": "0 V", "z0": "0 V", "z1": "0.9 V"}
    result = iterated(solver="amg-pcg", prescribed_electric_potential=volts)
    charge = {n: abs(q) for n, q in result.charge.items()}
    big = [n for n in sorted(charge, key=charge.get) if charge[n] > 0.005 * max(charge.values())]
    assert asked == [big + [n for n in sorted(charge, key=charge.get) if n not in big]]
    assert result.field_error_of.endswith(", ".join(map(repr, big)))


def test_a_check_without_memory_leaves_the_result(iterated, monkeypatch):
    def full(*_args):
        raise MemoryError("no room")
    monkeypatch.setattr(errors, "electrostatic_mesh_errors", full)
    result = iterated()
    assert result.field_error_of == "not estimated: MemoryError: no room" and result.stored_energy > 0


@pytest.mark.parametrize("solver", ["direct", "amg-pcg"])
def test_conductors_alone_from_what_a_solve_left(solver):
    if solver == "amg-pcg":
        pytest.importorskip("pyamg")
    mesh = box_mesh(1.0, 1.0, 1.0, 6, 6, 6)
    x = np.asarray(mesh.nodes)
    held = {"low": np.flatnonzero(x[:, 2] < 1e-9), "high": np.flatnonzero(x[:, 2] > 1 - 1e-9),
            "pin": np.flatnonzero(np.abs(x - [0.5, 0.5, 0.5]).max(axis=1) < 0.2)}
    given, factor = {"relative_permittivity": 2.0, "solver": solver, "direct_fallback": True}, ElectrostaticFactor3D()
    solve_electrostatics_3d(mesh, conductors={n: (ids, 1.0) for n, ids in held.items()}, shared_factor=factor, **given)
    want = {name: np.asarray(solve_electrostatics_3d(mesh, conductors={n: (ids, float(n == name)) for n, ids in held.items()},
                                                    **given).electric_potential) for name in held}

    def check(iterations, names, used):
        got, took = conductors_alone(factor, held, rtol=1e-10, iterations=iterations)
        assert set(got) == names and (took > 0) == used
        for name in names:
            assert got[name] == pytest.approx(want[name], abs=1e-8)
    check(1000, set(held), solver == "amg-pcg")
    if solver == "amg-pcg":
        check(0, set(), False)
    capacitance_matrix_3d(mesh, conductors=UserDict((n, held[n]) for n in ("low", "pin")), ground=held["high"], shared_factor=factor, **given)
    check(0, set(held), False)                                   # both columns of the matrix, and the rest


def test_the_rim_of_a_flat_electrode_is_found_and_a_face_at_90_degrees_is_not():
    """``flat_rims``: the pad on the floor meets the insulated floor in one plane; the held top meets the insulated sides at
    90 degrees and has no rim. The pad is two cells across on 6 cells (a third of the side)."""
    look, _alone = solved(6)
    found = errors.flat_rims(look.mesh, {n: ids for n, (ids, _v) in look.solver_arguments["conductors"].items()})
    assert set(found) == {"pad"}
    elements, across = found["pad"]
    assert elements.any() and 1.0 <= across <= 3.0


def pad(size, **entry):
    """A flat pad flush with the insulated floor of a dielectric box under a grounded top (mm)."""
    return {"openphysics": "0.3", "name": "pad", "materials": {"d": {"relative_permittivity": 2}},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": None},
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": -0.1, "zmax": 0.3},
                "features": [{"name": "slab", "type": "box", "xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 0.3,
                              "material": "d"},
                             {"name": "pad", "type": "box", "xmin": 0.3, "xmax": 0.7, "ymin": 0.3, "ymax": 0.7, "zmin": -0.1,
                              "zmax": 0, "material": None}]}}},
            "physics": {"p": {"type": "em.electrostatics3d", "prescribed_electric_potential": {"pad": "1 V", "z1": "0 V"}, **entry}},
            "mesh": {"element_size": f"{size} mm"}}


def test_a_warning_at_a_flat_rim_says_how_much_larger_the_error_can_be():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    summary = run(Document.from_dict(pad(0.2)), verbose=False).summary()
    note, = [d for d in summary["diagnostics"] if d["code"] == CODE]
    assert "At the rim of a flat electrode on an insulated face ('pad'" in note["message"]
    assert any(f"up to {low[0]:g} times this estimate" in note["message"] and f"up to {low[1]:g} times in one ({low[2]})" in note["message"]
               for low in kind.RIM_LOW.values())
    assert "At the rim of a flat electrode" in summary["estimated_mesh_error_of"]
    ball_note, = [d for d in run(Document.from_dict(ball(0.8)), verbose=False).summary()["diagnostics"] if d["code"] == CODE]
    assert "flat electrode" not in ball_note["message"] and ball_note["message"].endswith("see that this warning goes.")
