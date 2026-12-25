# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SHELL-MESH`` of curved shells, and ``W-PLATE-MESH`` of a shell on a plane."""
import copy
import json
import math

import numpy as np
import pytest

from galerkin.kernels import plate_mesh_error
from simcase import Document, run
from simcase._plate_mesh_check import as_plate

ISOTROPIC = {"youngs_modulus": "70 GPa", "poisson_ratio": 0.3}


def document(kind, domain, cells, entry, results=None, materials=None):
    out = {"openphysics": "0.3", "name": "s", "geometry": {"length_unit": "m", "depth": None, "domain": dict(
        zip(("xmin", "xmax", "ymin", "ymax"), map(float, domain)))}, "materials": materials or {},
        "mesh": {"subdivision_count": list(cells)}, "physics": {"p": {"type": f"mechanics.{kind}", **entry}}}
    return out if results is None else {**out, "results": results}


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def said(result, code="W-SHELL-MESH"):
    return [d.message for d in result.doc.diagnostics if d.code == code]


def tube(cells, results=None, load=None, kind="shell_buckling3d", thickness="5 mm"):
    """A tube of radius 1 m under an axial load."""
    entry = {**ISOTROPIC, "surface": {"type": "cylinder", "radius": "1 m", "closed": True}, "thickness": thickness,
             "held": {"left": ["ux", "uy", "uz"], "right": ["uy", "uz"]}}
    entry.update(load or {"line_force_density": {"right": ["-1 kN/m", "0 N/m", "0 N/m"]}, "mode_count": 1})
    return document(kind, (0, 1, -math.pi, math.pi), cells, entry, results)


def factor(result):
    return float(result.solved.load_factor[0])


def test_a_buckling_load_that_is_far_too_high_is_told_with_its_side_and_a_grid():
    """The classical load E h^2 / (R sqrt(3 (1 - nu^2))) of the perfect tube, 1059 kN/m, is 2.1 times as large on 12 cells."""
    coarse = solved(tube([10, 12]))
    classical = 70e9 * 0.005**2 / math.sqrt(3 * (1 - 0.3**2)) / 1e3
    assert factor(coarse) > 1.5 * classical
    (message,) = said(coarse)
    assert "the load factor is " in message and "on the unsafe side" in message and "use mesh.subdivision_count [" in message
    assert "mesh check: solved again on [" in "\n".join(coarse.log)
    off = solved(tube([10, 12], {"mesh_check": False}))
    assert not said(off) and factor(off) == factor(coarse)
    assert "was not checked: results.mesh_check is false" in "\n".join(off.log)


def panel(cells, results=None, **entry):
    """A quarter of a tube of radius 1 m and 2 m long, clamped all round, under pressure."""
    return document("shell3d", (0, 2, -math.pi / 4, math.pi / 4), cells, {
        **ISOTROPIC, "surface": {"type": "cylinder", "radius": "1 m"}, "thickness": "5 mm", "gauge_pressure": "1 kPa",
        "held": dict.fromkeys(("left", "right", "bottom", "top"), ["clamped"]), **entry}, results)


def largest(result):
    return float(np.linalg.norm(result.solved.displacement[:len(result.mesh.nodes)], axis=1).max())


def test_a_static_panel_and_the_grid_that_it_is_told_to_use():
    coarse = solved(panel([8, 6]))
    (message,) = said(coarse)
    counts = json.loads(message[message.index("subdivision_count [") + len("subdivision_count "):])
    fine, advised = (largest(solved(panel(n, {"mesh_check": False}))) for n in ([48, 72], counts))
    assert abs(largest(coarse) / fine - 1) > 0.1 and advised == pytest.approx(fine, rel=0.05)
    assert ("above" in message) == (largest(coarse) > fine)


def test_a_fine_grid_is_not_solved_again():
    result = solved(panel([24, 32]))
    assert not said(result) and "the mesh of this curved shell was not checked" in result.summary()["mesh_check"]["note"]


def test_the_check_that_a_document_asks_for_is_not_done_twice():
    result = solved(panel([8, 6], {"mesh_check": True}))
    assert not said(result) and result.summary()["mesh_check"]["checked"] is True


def test_a_grid_too_large_to_be_solved_again_is_told_from_its_cells():
    from simcase import _shell_mesh_check as check
    old, check.MOST = check.MOST, 100
    try:
        result = solved(panel([8, 6]))
    finally:
        check.MOST = old
    (message,) = said(result)
    assert "a finer grid is too large to be solved here" in message and "use mesh.subdivision_count [" in message


@pytest.mark.parametrize("error", [MemoryError, RuntimeError, FloatingPointError])
def test_a_second_solve_that_fails_keeps_the_answer(monkeypatch, error):
    import simcase.mechanics_shell as shells
    before = largest(solved(panel([8, 6], {"mesh_check": False})))

    def fails(doc):
        raise error("no")
    monkeypatch.setattr(shells, "_solve", fails)
    result = solved(panel([8, 6]))
    assert largest(result) == before and error.__name__ in said(result)[0] and error.__name__ in result.summary()["mesh_check"]["note"]


def sheet(cells, **entry):
    return document("shell3d", (0, 1, 0, 1), cells, {**ISOTROPIC, "surface": {"type": "plane"}, "thickness": "10 mm",
                    "gauge_pressure": "1 kPa", "held": dict.fromkeys(("left", "right", "bottom", "top"), ["clamped"]), **entry})


def test_a_shell_on_a_plane_has_the_estimate_of_a_plate():
    """The same plate as ``plate2d`` on the grid of a shell says the same."""
    (message,) = said(solved(sheet([5, 5])), "W-PLATE-MESH")
    plate = document("plate2d", (0, 1, 0, 1), [5, 5], {**ISOTROPIC, "thickness": "10 mm", "gauge_pressure": "1 kPa",
                     "supports": dict.fromkeys(("left", "right", "bottom", "top"), "clamped")})
    plate["mesh"]["cell_diagonals"] = "alternating"
    assert said(solved(plate), "W-PLATE-MESH") == [message]
    assert not said(solved(sheet([40, 40])), "W-PLATE-MESH")


def test_turned_layers_and_a_weight_give_the_estimate_of_the_same_plate():
    ply = {"ply": {"orthotropic": {"youngs_modulus": ["135 GPa", "9 GPa"], "poisson_ratio": 0.3,
                                   "shear_modulus": ["5 GPa", "5 GPa", "3.3 GPa"]}}}
    layers = [{"material": "ply", "thickness": "5 mm", "rotation": f"{a} deg"} for a in (0, 60)]
    turned = copy.deepcopy(layers)
    for layer, a in zip(turned, (30, 90)):
        layer["rotation"] = f"{a} deg"
    hold = dict.fromkeys(("left", "right"), ["clamped"])
    entry = {"surface": {"type": "plane"}, "material_axis": [math.cos(math.pi / 6), 0.5, 0], "layers": layers, "held": hold,
             "traction": ["0 Pa", "0 Pa", "-1 kPa"]}
    shell = document("shell3d", (0, 1, 0, 1), [4, 5], entry, materials=ply)
    plate = document("plate2d", (0, 1, 0, 1), [4, 5], {
        "layers": turned, "gauge_pressure": "1 kPa", "supports": dict.fromkeys(hold, "clamped"),
        "membrane_supports": dict.fromkeys(hold, "fixed")}, materials=ply)
    plate["mesh"]["cell_diagonals"] = "alternating"
    one, two = solved(shell), solved(plate)
    assert len(said(one, "W-PLATE-MESH")) == len(said(two, "W-PLATE-MESH")) == 1
    found = plate_mesh_error(*as_plate(one.mesh, one.solved, one.inputs))[0]
    wanted = plate_mesh_error(two.mesh, two.solved, two.inputs)[0]
    assert found == pytest.approx(wanted, rel=0.05, abs=0.002)


def test_a_sheet_that_is_only_pulled_has_no_such_estimate():
    pulled = sheet([4, 4], held={"left": ["clamped"], "right": {"ux": "1 mm", "uz": "0 m"}})
    del pulled["physics"]["p"]["gauge_pressure"]
    assert not said(solved(pulled), "W-PLATE-MESH")
