# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-MEAN-DILATATION-SOFT``: ten-node elements with the mean dilatation, too few through a bending thickness.

- the measure against the exact integrals of a bending field, and 0 in a uniform one;
- a cantilever against Timoshenko's beam: too soft with a warning, right without one when solved as advised;
- ``accept``, ``--strict`` and Studio's record.
"""
import copy
import json

import numpy as np
import pytest

from galerkin.finite_strain_plasticity3d import SOFT_VOLUME_CHANGE, discarded_volume_change
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from simcase import Document, run
from simcase.cli import main

CODE = "W-MEAN-DILATATION-SOFT"
L, H, E = 8e-3, 1e-3, 200e9
LOAD = 1e6


def cantilever(cells=1, nu=0.3, **entry):
    return {
        "openphysics": "0.3", "name": "bent",
        "geometry": {"version": 1, "components": {"beam": {
            "dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 8, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
            "background": {"material": None}, "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [{"name": "bar", "thickness": 1, "material": "steel"}]}]}}},
        "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": nu, "yield_stress": "400 MPa"}},
        "physics": {"solid": {"type": "mechanics.finite_strain_plasticity3d", "supports": {"left": "fixed"},
                              "traction": {"right": ["0 Pa", "0 Pa", f"{LOAD} Pa"]}, "load_factors": {"values": [1]}, **entry}},
        "mesh": {"element_size": f"{1/cells:.9g} mm"}}


def ratio(result, nu):
    arrays = result.arrays()
    end = np.isclose(arrays["node_coordinates"][:, 0], L)
    force = LOAD*H**2
    beam = force*L**3/(3*E*H**4/12) + force*L/(5/6*E/2/(1 + nu)*H**2)
    return arrays["displacement"][-1][end, 2].mean()/beam


def warnings(result):
    return [d for d in result.doc.diagnostics if d.code == CODE]


def test_the_measure_of_a_bending_field_is_the_exact_one():
    """u = c (x z, 0, -x^2/2) is bending without a Poisson effect: the only strain is c z, so the measure is the variance of z in
    the elements over the mean of 3 z^2; the integral of z^2 over a tetrahedron is V/20 (sum of z_i^2 + (sum of z_i)^2)."""
    linear = box_mesh(4.0, 1.0, 1.0, 4, 1, 1)
    linear = Mesh3D(linear.nodes - [0, 0, 0.5], linear.tets)
    mesh = QuadraticMesh3D(linear)
    x, _, z = mesh.nodes.T
    bent = 1e-6*np.column_stack([x*z, 0*x, -x**2/2])
    corner, volume = linear.nodes[linear.tets][:, :, 2], linear.volumes()
    square = volume @ ((corner**2).sum(1) + corner.sum(1)**2)/20
    exact = (square - volume @ corner.mean(1)**2)/3/square
    stretched = 1e-3*np.column_stack([mesh.nodes[:, 0], -0.3*mesh.nodes[:, 1], -0.3*mesh.nodes[:, 2]])
    found = discarded_volume_change(mesh, displacement=[bent, stretched, 0*bent])
    assert found[0] == pytest.approx(exact, rel=1e-5) and exact > 0.1
    assert found[1] < 1e-20 and found[2] == 0
    assert np.array_equal(found, discarded_volume_change(mesh, displacement=[bent, stretched, 0*bent], nodes=mesh.nodes))
    with pytest.raises(ValueError, match="ten-node"):
        discarded_volume_change(linear, displacement=[linear.nodes])
    with pytest.raises(ValueError, match="displacement must be"):
        discarded_volume_change(mesh, displacement=bent)


@pytest.mark.parametrize("nu", [0.3, 0.49])
def test_one_element_through_a_bending_thickness_warns(nu):
    soft = run(Document.from_dict(cantilever(nu=nu)), verbose=False)
    (found,) = warnings(soft)
    assert ratio(soft, nu) > 1.2
    assert found.severity == "warning" and found.path == "physics.solid.mean_dilatation" and "at least 3 elements" in found.message
    summary = soft.summary()["mean_dilatation_softness"]
    assert summary["discarded_volume_change"] > SOFT_VOLUME_CHANGE == summary["limit"] and summary["acknowledged"] is None


def test_solved_as_advised_or_without_the_mean_dilatation_it_is_right_and_quiet():
    for document in (cantilever(3), cantilever(mean_dilatation=False)):
        result = run(Document.from_dict(document), verbose=False)
        assert ratio(result, 0.3) == pytest.approx(1, abs=0.03)
        assert not warnings(result) and "mean_dilatation_softness" not in result.summary()


def test_accept_and_strict(tmp_path):
    plain, accepted = cantilever(), cantilever(accept={CODE: "a sketch"})
    for name, document, code in (("plain", plain, 3), ("accepted", accepted, 0)):
        path = tmp_path/f"{name}.json"
        path.write_text(json.dumps(document), encoding="utf-8")
        assert main(["run", "--strict", str(path), "--out", str(tmp_path/name)]) == code
    summary = json.loads((tmp_path/"accepted"/"summary.json").read_text(encoding="utf-8"))
    assert summary["mean_dilatation_softness"]["acknowledged"] == "a sketch"


def test_studio_records_it():
    from simcase.studio.finite_plasticity3d_runs import warnings as recorded
    result = run(Document.from_dict(copy.deepcopy(cantilever())), verbose=False)
    (warning,) = recorded(result)
    assert warning["code"] == CODE and warning["acknowledged"] is None
