# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Charges of 3D electrostatic solves with permittivity ratios from 1e4 to 1e6.

Registered before the implementation: no refusal; potential, conductor charges and capacitance within 1e-10 of a
reference refined in extended precision; the layered plate within 1e-10 of its exact capacitance with the
large permittivity on either side; and the checks still refuse a wrong solve (faults put into the linear solve).
The reactions used to come from ``K @ V``, whose rounding grows with the ratio: these cases were refused.
"""
import numpy as np
import pytest
from scipy.sparse.linalg import splu

from galerkin import box_mesh
from galerkin import electrostatics3d as es3
from galerkin.electrostatics3d import capacitance_matrix_3d, solve_electrostatics_3d
from galerkin.mesh3d import Mesh3D
from refsol import electrostatics as ref

PLACES = ("floating block", "block on the 1 V face", "column between the faces", "layer")


def problem(ratio, place, loss=1.0):
    """A jittered, sheared box between two conductors, with a large permittivity in part of it."""
    box = box_mesh(1.0, 1.0, 1.0, 6, 6, 8)
    u = np.array(box.nodes)
    centre = u[box.tets].mean(axis=1)
    inside = np.all((u > 1e-9) & (u < 1 - 1e-9), axis=1)
    x = u.copy()
    x[inside] += np.random.default_rng(7).uniform(-0.02, 0.02, (int(inside.sum()), 3))
    x = x @ np.array([[1.0, 0.0, 0.0], [0.3, 1.0, 0.0], [0.2, -0.15, 0.8]])
    low, high = {"floating block": (0.375, 0.625), "block on the 1 V face": (0.625, 1.0),
                 "column between the faces": (0.0, 1.0), "layer": (0.5, 1.0)}[place]
    dense = (centre[:, 2] > low) & (centre[:, 2] < high)
    if place != "layer":
        dense &= np.all(np.abs(centre[:, :2] - 0.5) < 0.2, axis=1)
    return (Mesh3D(x, box.tets), np.where(dense, ratio, 1.0) * loss,
            {"zero": (np.flatnonzero(u[:, 2] < 1e-9), 0.0), "one": (np.flatnonzero(u[:, 2] > 1 - 1e-9), 1.0)})


def reference(mesh, eps, conductors):
    """(potential, charge of conductor "one"): refinement in long double, K V from potential differences."""
    gradients, volumes = es3._mesh(mesh)
    K = es3._stiffness(mesh, gradients, volumes, np.conj(eps)).tocsr()       # the solver's exp(+i omega t)
    wide = np.clongdouble if K.dtype.kind == "c" else np.longdouble
    row, data = np.repeat(np.arange(K.shape[0]), np.diff(K.indptr)), K.data.astype(wide)

    def flux(v):
        out = np.zeros(K.shape[0], dtype=wide)
        np.add.at(out, row, data * (v[K.indices] - v[row]))
        return out
    v = np.zeros(K.shape[0], dtype=wide)
    v[conductors["one"][0]] = 1.0
    free = np.setdiff1d(np.arange(K.shape[0]), np.concatenate([n for n, _ in conductors.values()]))
    lu = splu(K[free][:, free].tocsc())
    for _ in range(6):
        v[free] += lu.solve(np.asarray(-flux(v)[free], dtype=K.dtype))
    return np.conj(v), np.conj(flux(v)[conductors["one"][0]].sum())


@pytest.mark.parametrize("loss", [1.0, 1 + 0.02j])
@pytest.mark.parametrize("ratio", [1e4, 1e5, 1e6])
@pytest.mark.parametrize("place", PLACES)
def test_potential_and_charge_against_extended_precision(place, ratio, loss):
    mesh, eps, conductors = problem(ratio, place, loss)
    v, charge = reference(mesh, eps, conductors)
    result = solve_electrostatics_3d(mesh, relative_permittivity=eps, conductors=conductors)
    matrix = capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"one": conductors["one"][0]},
                                   ground=conductors["zero"][0])
    assert np.max(np.abs(result.electric_potential - v)) <= 1e-10
    assert abs(result.charge["one"] - charge) <= 1e-10 * abs(charge)
    assert abs(result.charge["zero"] + charge) <= 1e-10 * abs(charge)
    assert abs(matrix[0, 0] - charge) <= 1e-10 * abs(charge)


@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e6])
@pytest.mark.parametrize("dense_side", ["grounded", "driven"])
def test_the_exact_layered_plate_with_the_large_permittivity_on_either_side(ratio, dense_side):
    mesh = box_mesh(1.0, 1.0, 0.6, 9, 9, 10)
    z = mesh.nodes[:, 2]
    lower = mesh.nodes[mesh.tets].mean(axis=1)[:, 2] < 0.3
    eps = np.where(lower == (dense_side == "grounded"), ratio, 1.0)
    held = {"relative_permittivity": eps, "ground": np.flatnonzero(z == z.min())}
    top = np.flatnonzero(z == z.max())
    exact = ref.layered_plate_capacitance(thickness=(0.3, 0.3), relative_permittivity=(ratio, 1.0), length=(1.0, 1.0))
    assert abs(capacitance_matrix_3d(mesh, conductors={"top": top}, **held)[0, 0] - exact) <= 1e-10 * exact
    solved = solve_electrostatics_3d(mesh, conductors={"top": (top, 1.0)}, **held)
    assert abs(solved.charge["top"] - exact) <= 1e-10 * exact
    assert abs(2 * solved.stored_energy - exact) <= 1e-10 * exact
    # D is the same in both layers, though the field in the dense one is `ratio` times smaller
    assert np.max(np.abs(solved.electric_flux_density - [0.0, 0.0, -exact])) <= 1e-10 * exact


FAULTS = ("one wrong node", "held nodes missing", "load dropped", "factor off", "factor of another permittivity")


@pytest.mark.parametrize("fault", FAULTS)
@pytest.mark.parametrize("ratio", [2.0, 1e6])
@pytest.mark.parametrize("place", PLACES)
def test_the_checks_refuse_a_wrong_solve(place, ratio, fault, monkeypatch):
    mesh, eps, conductors = problem(ratio, place)
    charge = 1e-9 if fault == "load dropped" else None
    plain, kept = es3._scipy_solve_dirichlet, {}
    changed = np.where(np.arange(mesh.num_tets) % 2, eps, 1.01 * eps)
    other = es3._stiffness(mesh, *es3._mesh(mesh), changed)
    held = np.concatenate([n for n, _ in conductors.values()])
    free = np.setdiff1d(np.arange(mesh.num_nodes), held)

    def faulty(K, load, bc, **options):
        """The fault is in the first solve and in its correction alike."""
        if fault == "held nodes missing":
            bc = dict(list(bc.items())[:-5])
        if fault == "load dropped":
            load = 0 * load
        if fault == "factor of another permittivity":
            K, options = other, {**options, "cache": kept}
        v = plain(K, load, bc, **options)
        if fault == "one wrong node":
            v[free[len(free) // 2]] += 1e-3
        if fault == "factor off":
            v[free] *= 1.001
        return v
    solve = {"relative_permittivity": eps, "conductors": conductors, "free_charge_density": charge}
    solve_electrostatics_3d(mesh, **solve)
    monkeypatch.setattr(es3, "_scipy_solve_dirichlet", faulty)
    with pytest.raises(ValueError, match="electrostatic solve"):
        solve_electrostatics_3d(mesh, **solve)
