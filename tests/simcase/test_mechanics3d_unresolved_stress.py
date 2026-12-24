# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` after the solve: the stress of linear tetrahedra jumps too much between them.

Registered on 2026-12-24 before the judgement on 600 random documents; these are small ones of each kind. Before the check
a rubber block came out up to 69 % too stiff without a word.
"""
import copy
import warnings

import numpy as np
import pytest

from galerkin.mesh3d import box_mesh
from simcase import Document, mesh3d_locking, run

CODE = "W-P1-LOCKING"
PUSH, SHEAR = ["0 Pa", "0 Pa", "-1 kPa"], ["1 kPa", "0 Pa", "0 Pa"]
MATERIAL = {"youngs_modulus": "3 MPa", "poisson_ratio": 0.4987}
KINDS = {"elasticity3d": ({}, {}), "plasticity3d": ({"load_factors": [0.5, 1, 0.1]}, {"yield_stress": "3 GPa"}),
         "hyperelasticity3d": ({"load_steps": 1}, {}),
         "finite_strain_plasticity3d": ({"load_factors": [1], "element_order": 1}, {"yield_stress": "3 GPa"})}


def document(kind="elasticity3d", traction=PUSH, *, nu=0.4987, size=0.5, unit="mm", supports=None, layers=("rubber",), stiff=1.0, **more):
    physics, material = KINDS[kind]
    rubber = {**MATERIAL, "poisson_ratio": nu, **material}
    return {"openphysics": "0.3", "name": kind, "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": unit, "domain": {"xmin": 0, "xmax": 1.25, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
        "background": {"material": None},
        "features": [{"name": "block", "type": "layers", "z0": 0,
                      "layers": [{"name": f"l{i}", "thickness": 1 / len(layers), "material": m} for i, m in enumerate(layers)]}]}}},
        "materials": {"rubber": rubber, "steel": {**rubber, "youngs_modulus": f"{3 * stiff} MPa", "poisson_ratio": 0.3}},
        "physics": {"s": {"type": f"mechanics.{kind}", "supports": supports or {"z0": "fixed"}, "traction": {"z1": traction},
                          **physics, **more}},
        "mesh": {"element_size": f"{size} {unit}"}}


def solve(data):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def found(result):
    return [d for d in result.doc.diagnostics if d.code == CODE]


def top(result, component):
    arrays = result.arrays()
    u = np.asarray(arrays["displacement"])
    x = arrays["node_coordinates"]
    return (u[-1] if u.ndim == 3 else u)[np.isclose(x[:, 2], x[:, 2].max())][:, component].mean()


@pytest.mark.parametrize("kind", KINDS)
def test_every_kind_warns_and_the_warning_changes_no_array(kind, monkeypatch):
    warned = solve(document(kind))
    only, = found(warned)
    assert (only.path, only.acknowledged) == ("mesh.element_size", None)
    assert "a finer mesh helps little" in only.message and "element_order 2" in only.message
    accepted, = found(solve(document(kind, accept={CODE: "checked by hand"})))
    assert accepted.acknowledged == "checked by hand"
    monkeypatch.setattr(mesh3d_locking, "warn_unresolved", lambda *args: None)
    plain = solve(document(kind))
    a, b = warned.arrays(), plain.arrays()
    assert not found(plain) and list(a) == list(b) and all(np.array_equal(a[k], b[k]) for k in a)


@pytest.mark.parametrize("traction, component, nu", [(PUSH, 2, 0.4987), (SHEAR, 0, 0.4987), (SHEAR, 0, 0.3)])
def test_a_warned_block_is_too_stiff_and_ten_node_tetrahedra_are_not(traction, component, nu):
    """The sheared block near 0.5 is the case the first limit missed: its jumps hold 3 to 4 % of the energy."""
    kind = dict(kind="plasticity3d", traction=traction, nu=nu)
    linear, advised, fine = (solve(document(size=s, element_order=o, **kind)) for s, o in ((0.5, 1), (1 / 3, 2), (0.2, 2)))
    assert len(found(linear)) == 1 and not found(advised)
    assert top(linear, component) / top(fine, component) < 0.9
    assert top(advised, component) == pytest.approx(top(fine, component), rel=0.05)


SIDES = {"z0": "fixed", **{side: "roller" for side in ("left", "right", "bottom", "top")}}


@pytest.mark.parametrize("supports, layers, stiff", [
    (SIDES, ("rubber",), 1.0), (SIDES, ("rubber", "steel", "rubber"), 1e5),
    ({"z0": "roller", "left": "roller", "bottom": "roller"}, ("rubber",), 1.0)])
def test_a_uniform_stress_does_not_warn_near_a_poisson_ratio_of_one_half(supports, layers, stiff):
    """Confined, confined in layers whose pressures differ, and free to spread: the linear answer is exact."""
    assert found(solve(document(supports=supports, layers=layers, stiff=stiff, size=1 / 3))) == []


def test_a_finer_mesh_of_an_ordinary_material_does_not_warn():
    assert len(found(solve(document(traction=SHEAR, nu=0.3)))) == 1
    assert found(solve(document(traction=SHEAR, nu=0.3, size=0.125))) == []


def test_the_share_does_not_depend_on_units_and_is_the_energy_of_the_jumps():
    mesh = box_mesh(1.25, 1.0, 1.0, 2, 2, 2)
    count = len(mesh.tets)
    stress = np.random.default_rng(3).normal(size=(count, 3, 3))
    stress += stress.transpose(0, 2, 1)
    regions, e, nu = np.arange(count) % 2, np.where(np.arange(count) % 2, 1e9, 3e6), np.where(np.arange(count) % 2, 0.3, 0.49)
    share = mesh3d_locking.unresolved_share(mesh.nodes, mesh.tets, regions, stress, e, nu)
    assert 0.1 < share < 1
    again = mesh3d_locking.unresolved_share(1e-6 * mesh.nodes, mesh.tets, regions, 1e200 * stress, 1e90 * e, nu)
    assert again == pytest.approx(share, rel=1e-12)
    # by quadrature, exact for the square of a linear function: weights 1/4 at four points
    x = mesh.nodes[mesh.tets]
    volume = np.abs(np.linalg.det(x[:, 1:] - x[:, :1])) / 6
    a = (5 - 5**0.5) / 20
    points = np.full((4, 4), a) + (1 - 4 * a) * np.eye(4)
    smooth = np.zeros((count, 4, 3, 3))
    for region in (0, 1):
        mine = regions == region
        weight, total = np.zeros(len(mesh.nodes)), np.zeros((len(mesh.nodes), 3, 3))
        for corner in range(4):
            np.add.at(weight, mesh.tets[mine, corner], volume[mine])
            np.add.at(total, mesh.tets[mine, corner], volume[mine, None, None] * stress[mine])
        smooth[mine] = total[mesh.tets[mine]] / weight[mesh.tets[mine]][..., None, None]

    def energy(s):                                      # (T, 3, 3) -> density
        return ((1 + nu) * np.sum(s * s, axis=(1, 2)) - nu * np.trace(s, axis1=1, axis2=2)**2) / (2 * e)
    missed = sum(np.sum(volume / 4 * energy(np.einsum("c,tcij->tij", p, smooth) - stress)) for p in points)
    assert share == pytest.approx(missed / (missed + np.sum(volume * energy(stress))), rel=1e-12)
