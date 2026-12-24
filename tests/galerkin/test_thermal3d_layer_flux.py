# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.thermal3d: the heat flux inside a thin layer that conducts far better than what is beside it."""
import numpy as np
import pytest

from galerkin import _heat_flux3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.thermal3d import solve_steady_heat_3d


TURN = np.linalg.qr(np.array([[2.0, 1.0, 0.5], [-1.0, 2.0, 1.0], [0.5, -1.0, 3.0]]))[0]


def sandwich(thickness, ratio, n=(8, 3, 3)):
    """A unit box of ``n`` cells between two temperatures, turned in space; the fourth column, ``thickness`` cells wide,
    conducts ``ratio`` times better. The exact flux is one constant along the box's first axis."""
    m = box_mesh(1.0, 1.0, 1.0, *n)
    x = m.nodes.copy()
    cell = 1.0/n[0]
    layer = np.abs(x[m.tets, 0].mean(axis=1) - 3.5*cell) < 0.5*cell
    x[x[:, 0] > 3.5*cell, 0] -= (1.0 - thickness)*cell
    exact = 40.0/((1.0 - cell) + thickness*cell/ratio)
    faces = m.tagged_faces
    held = {**dict.fromkeys(np.unique(faces["x0"]).tolist(), 340.0), **dict.fromkeys(np.unique(faces["x1"]).tolist(), 300.0)}
    mesh = Mesh3D(x@TURN.T, m.tets, regions=layer.astype(int), region_names=["body", "layer"], tagged_faces=faces)
    return mesh, layer, dict(thermal_conductivity={"body": 1.0, "layer": ratio}, prescribed_temperature=held), exact*TURN[:, 0]


@pytest.mark.parametrize("thickness, ratio", [(1e-4, 1e8), (3e-5, 3e7), (1e-5, 1e7), (1e-5, 3e7), (1.0, 1e10), (1.0, 10.0)])
@pytest.mark.parametrize("iterated", [False, True])
def test_flux_inside_the_layer_is_the_flux_outside(thickness, ratio, iterated, monkeypatch):
    if iterated:
        monkeypatch.setattr("galerkin._spd_solve.ITERATIVE_ABOVE", 20)
    mesh, layer, data, exact = sandwich(thickness, ratio)
    q = solve_steady_heat_3d(mesh, **data).heat_flux
    error = np.linalg.norm(q - exact, axis=1)/np.linalg.norm(exact)
    assert np.max(error[~layer]) < 1e-5
    assert np.max(error[layer]) < 1e-5


def test_only_the_flux_is_corrected(monkeypatch):
    """The temperatures and the nodal rates are those of the solve; without the correction the layer's flux is wrong."""
    mesh, layer, data, exact = sandwich(1e-5, 1e7)
    corrected = solve_steady_heat_3d(mesh, **data)
    monkeypatch.setattr("galerkin.thermal3d.temperature_correction", lambda *args: None)
    plain = solve_steady_heat_3d(mesh, **data)
    for name in ("temperature", "reaction_heat_rate", "residual_heat_rate", "generated_heat_rate"):
        np.testing.assert_array_equal(getattr(corrected, name), getattr(plain, name))
    assert np.max(np.linalg.norm(plain.heat_flux[layer] - exact, axis=1)) > 1e-3*np.linalg.norm(exact)


def test_a_correction_that_stalls_is_refused(monkeypatch):
    monkeypatch.setattr(_heat_flux3d, "CORRECTIONS", 0)
    monkeypatch.setattr(_heat_flux3d, "ACCEPT", 1e-9)
    mesh, _, data, _ = sandwich(1e-5, 1e7)
    with pytest.raises(ValueError, match="flux inside the better conductor would be wrong"):
        solve_steady_heat_3d(mesh, **data)
