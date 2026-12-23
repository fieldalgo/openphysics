# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The symmetric ordering of the 3D electrostatic solve: the numbers of the default ordering up to rounding.

Registered before the implementation, for permittivity ratios of 1, 1e3 and 1e6. Against the same solve with
SciPy's default ordering and pivoting: potential within 1e-11 of its span, capacitance within 1e-10 of the largest
entry. Against the exact layered plate: capacitance within 1e-10. Free residual within 1e-13 of
max(|K| |V| + |f|). A lossy permittivity keeps the default ordering, and so its bits.
"""
import numpy as np
import pytest
from scipy.sparse.linalg import splu

from galerkin import box_mesh
from galerkin.core import solve as core_solve
from galerkin.core.solve import spd_options
from galerkin.electrostatics3d import ElectrostaticFactor3D, capacitance_matrix_3d, solve_electrostatics_3d
from galerkin.mesh3d import Mesh3D
from refsol import electrostatics as ref

RATIOS = [1.0, 1e3, 1e6]


@pytest.fixture
def options(monkeypatch):
    """The keyword options of every SuperLU factor the solve makes."""
    seen = []

    def spy(matrix, **kwargs):
        seen.append(kwargs)
        return splu(matrix, **kwargs)
    monkeypatch.setattr(core_solve, "splu", spy)
    return seen


def box():
    """A 1 x 1 x 0.6 m box; its faces as conductors that meet at edges (a shared node stays with the first)."""
    mesh = box_mesh(1.0, 1.0, 0.6, 7, 7, 6)
    x, z = mesh.nodes[:, 0], mesh.nodes[:, 2]
    faces, held = {}, set()
    for name, on in (("bottom", z == z.min()), ("left", x == x.min()), ("right", x == x.max()), ("top", z == z.max())):
        faces[name] = np.array([n for n in np.flatnonzero(on).tolist() if n not in held])
        held.update(faces[name].tolist())
    return mesh, faces


def permittivity(mesh, ratio, pattern):
    centre = mesh.nodes[mesh.tets].mean(axis=1)
    if pattern == "layers":
        return np.where(centre[:, 2] < 0.3, ratio, 1.0)
    if pattern == "inclusion":
        return np.where(np.all(np.abs(centre - [0.5, 0.5, 0.3]) < 0.2, axis=1), ratio, 1.0)
    return ratio ** np.random.default_rng(5).random(mesh.num_tets)              # another value in every tetrahedron


def free_residual(factor, result, load):
    K = factor.storage["stiffness"]
    held = np.concatenate(list(result.conductor_node_ids.values()))
    free = np.setdiff1d(np.arange(K.shape[0]), held)
    scale = np.max(abs(K) @ np.abs(result.electric_potential) + np.abs(load))
    return np.max(np.abs(result.residual_charge[free])) / scale


@pytest.mark.parametrize("ratio", RATIOS)
@pytest.mark.parametrize("pattern", ["layers", "inclusion", "every tetrahedron"])
@pytest.mark.parametrize("charge", [None, 1e-9])
def test_conductors_that_meet_at_edges_and_several_grounds(ratio, pattern, charge, options, monkeypatch):
    mesh, faces = box()
    eps = permittivity(mesh, ratio, pattern)
    volts = {"bottom": 0.0, "left": -2.0, "right": 0.0, "top": 5.0}
    ground = np.concatenate([faces["bottom"], faces["right"]])

    def both():
        factor = ElectrostaticFactor3D()
        solved = solve_electrostatics_3d(mesh, relative_permittivity=eps, free_charge_density=charge,
                                         conductors={k: (faces[k], v) for k, v in volts.items()}, shared_factor=factor)
        matrix = capacitance_matrix_3d(mesh, relative_permittivity=eps, ground=ground, shared_factor=factor,
                                       conductors={k: faces[k] for k in ("left", "top")})
        return factor, solved, matrix
    factor, solved, matrix = both()
    assert options == [spd_options()]
    monkeypatch.setattr(core_solve, "spd_splu", splu)                           # the default ordering, with pivoting
    _, before, matrix_before = both()
    assert np.max(np.abs(solved.electric_potential - before.electric_potential)) <= 1e-11 * np.ptp(
        before.electric_potential)
    assert np.max(np.abs(matrix - matrix_before)) <= 1e-10 * np.max(np.abs(matrix_before))
    assert free_residual(factor, solved, solved.applied_charge) <= 1e-13


@pytest.mark.parametrize("ratio", RATIOS)
def test_the_exact_capacitance_of_a_layered_plate(ratio, options):
    mesh = box_mesh(1.0, 1.0, 0.6, 5, 5, 6)
    z = mesh.nodes[:, 2]
    eps = permittivity(mesh, ratio, "layers")
    C = capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"top": np.flatnonzero(z == z.max())},
                              ground=np.flatnonzero(z == z.min()))[0, 0]
    exact = ref.layered_plate_capacitance(thickness=(0.3, 0.3), relative_permittivity=(ratio, 1.0), length=(1.0, 1.0))
    assert options == [spd_options()]
    assert abs(C - exact) <= 1e-10 * exact


@pytest.mark.parametrize("ratio", RATIOS)
def test_a_component_without_a_conductor(ratio, options, monkeypatch):
    """Two boxes that do not touch: one between conductors, one with a reference node and balanced charge."""
    one, faces = box()
    n, t = one.num_nodes, one.num_tets
    mesh = Mesh3D(np.vstack([one.nodes, one.nodes + [3.0, 0.0, 0.0]]), np.vstack([one.tets, one.tets + n]))
    eps = np.tile(permittivity(one, ratio, "every tetrahedron"), 2)
    volume = np.abs(np.linalg.det(one.nodes[one.tets[:, 1:]] - one.nodes[one.tets[:, :1]])) / 6
    low = one.nodes[one.tets].mean(axis=1)[:, 2] < 0.3
    charge = np.concatenate([np.zeros(t), np.where(low, 1e-9, -1e-9 * volume[low].sum() / volume[~low].sum())])

    def solve():
        return solve_electrostatics_3d(mesh, relative_permittivity=eps, free_charge_density=charge,
                                       conductors={"bottom": (faces["bottom"], 0.0), "top": (faces["top"], 5.0)},
                                       reference_electric_potential={n: 7.0})
    solved = solve()
    assert options == [spd_options()]
    monkeypatch.setattr(core_solve, "spd_splu", splu)
    before = solve()
    for part in (slice(0, n), slice(n, None)):                                  # each component by its own span
        a, b = solved.electric_potential[part], before.electric_potential[part]
        assert np.max(np.abs(a - b)) <= 1e-11 * np.ptp(b)


@pytest.mark.parametrize("ratio", RATIOS)
def test_a_lossy_permittivity_keeps_the_default_ordering(ratio, options):
    mesh, faces = box()
    eps = permittivity(mesh, ratio, "every tetrahedron") * (1 + 0.02j)
    capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"top": faces["top"]}, ground=faces["bottom"])
    assert options == [{}]


def test_an_exactly_singular_block_is_refused_with_and_without_the_ordering():
    singular = np.zeros((3, 3))
    singular[0, 0] = 1.0
    K = core_solve.sp.csr_array(singular)
    for spd in (False, True):
        with pytest.raises(ValueError, match="singular sparse matrix"):
            core_solve.scipy_solve_dirichlet(K, np.ones(3), {(0,): 1.0}, factor=True, cache={}, spd=spd)
