# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``solver="amg-pcg"`` of the 3D electrostatic solves: the direct answers without a factorization, or a refusal.

The registered problems (40, against references refined in long double) are recorded in the documentation; this file
runs small ones against the direct solve, which is right to 1e-14 on them.
"""
import numpy as np
import pytest

from galerkin import Mesh3D, box_mesh
from galerkin import _electrostatics3d_iterate as iterate
from galerkin import _spd_solve
from galerkin import electrostatics3d as es
from galerkin.electrostatics3d import ElectrostaticFactor3D, capacitance_matrix_3d, solve_electrostatics_3d

pytest.importorskip("pyamg")
AMG = {"solver": "amg-pcg", "direct_fallback": False}
CUBE = box_mesh(1.0, 1.0, 1.0, 9, 8, 10)
TOP, BOTTOM = (np.unique(CUBE.tagged_faces[name]) for name in ("z1", "z0"))
LEFT, RIGHT = TOP[CUBE.nodes[TOP, 0] < 0.4], TOP[CUBE.nodes[TOP, 0] > 0.6]


def block(ratio, mesh=CUBE):
    """A dielectric block that touches no conductor."""
    centre = mesh.nodes[mesh.tets].mean(axis=1)
    return np.where((np.abs(centre - 0.5) < 0.25).all(axis=1), ratio, 1.0)


def thin_gap(gap):
    mesh = box_mesh(1.0, 1.0, 1.0, 8, 8, 8)
    height = np.r_[0.0, 0.2, 0.4, 0.4 + gap/2, 0.4 + gap, 0.55, 0.7, 0.85, 1.0]
    nodes = mesh.nodes.copy()
    nodes[:, 2] = height[np.rint(nodes[:, 2]*8).astype(int)]
    return Mesh3D(nodes, mesh.tets, tagged_faces=mesh.tagged_faces)


def same(one, other, limit=1e-12):
    span = np.ptp(other.electric_potential)
    assert np.max(np.abs(one.electric_potential - other.electric_potential)) <= limit*span
    largest = max((abs(q) for q in other.charge.values()), default=0.0)
    assert all(abs(one.charge[name] - q) <= limit*largest for name, q in other.charge.items())
    assert one.stored_energy == pytest.approx(other.stored_energy, rel=limit, abs=0)


@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e8])
def test_the_solve_and_the_matrix_are_the_direct_ones(ratio, monkeypatch):
    problem = {"relative_permittivity": block(ratio), "ground": BOTTOM}
    volts, nodes = {"a": (LEFT, 1.0), "b": (RIGHT, -2.0)}, {"a": LEFT, "b": RIGHT}
    direct = solve_electrostatics_3d(CUBE, conductors=volts, **problem)
    matrix = capacitance_matrix_3d(CUBE, conductors=nodes, **problem)
    assert direct.solver_info is None
    monkeypatch.setattr(es, "_scipy_solve_dirichlet", lambda *args, **kwargs: pytest.fail("a factorization"))
    shared = ElectrostaticFactor3D()
    solved = solve_electrostatics_3d(CUBE, conductors=volts, **problem, **AMG, shared_factor=shared)
    iterated = capacitance_matrix_3d(CUBE, conductors=nodes, **problem, **AMG, shared_factor=shared)
    same(solved, direct)
    assert np.max(np.abs(iterated - matrix)) <= 1e-12*np.max(np.abs(matrix)) and np.array_equal(iterated, iterated.T)
    assert (shared.hierarchies, shared.factorizations, shared.direct_fallbacks) == (1, 0, 0)
    info = solved.solver_info
    assert info["path"] == "amg-pcg" and info["last_correction"] <= iterate.ACCEPT and info["corrections"] >= 1


@pytest.mark.parametrize("gap", [1e-3, 1e-6])
@pytest.mark.parametrize("scale", [1e-9, 1.0, 1e3])
def test_a_thin_gap_in_any_unit(gap, scale):
    mesh = thin_gap(gap)
    mesh = Mesh3D(mesh.nodes*scale, mesh.tets, tagged_faces=mesh.tagged_faces)
    problem = {"relative_permittivity": 1.0, "ground": np.unique(mesh.tagged_faces["z0"]),
               "conductors": {"top": (np.unique(mesh.tagged_faces["z1"]), 1.0)}}
    same(solve_electrostatics_3d(mesh, **problem, **AMG), solve_electrostatics_3d(mesh, **problem))


def test_free_charge_and_a_body_without_a_conductor():
    centre = CUBE.nodes[CUBE.tets].mean(axis=1)
    charge = np.where(centre[:, 0] < 0.5, 1e-6, -1e-6)
    charge -= charge @ CUBE.volumes()/CUBE.volumes().sum()
    for extra in ({"conductors": {}, "reference_electric_potential": {0: 3.0}},
                  {"conductors": {"top": (TOP, 0.0)}, "ground": BOTTOM}, ):
        problem = {"relative_permittivity": block(1e3), "free_charge_density": charge, **extra}
        same(solve_electrostatics_3d(CUBE, **problem, **AMG), solve_electrostatics_3d(CUBE, **problem), 1e-11)


def test_nothing_to_solve_is_a_solution():
    result = solve_electrostatics_3d(CUBE, relative_permittivity=1.0, conductors={"top": (TOP, 0.0)}, ground=BOTTOM,
                                     **AMG)
    assert not result.electric_potential.any() and result.solver_info["iterations"] == 0


def _early(patch):
    patch.setattr(_spd_solve, "CG_RTOL", 1e-6)


def _cap(patch):
    patch.setattr(_spd_solve, "iteration_cap", lambda n: 3)


def _matrix(patch):
    """Every solve is of a block 1% off."""
    solve = _spd_solve.pcg
    patch.setattr(_spd_solve, "pcg", lambda A, *args: solve(1.01*A, *args))


def _preconditioner(patch):
    """A preconditioner that is not symmetric."""
    from galerkin import _amg
    make = _amg.preconditioner

    def skewed(A):
        apply, levels = make(A)
        return lambda r: apply(r) + 0.3*np.roll(apply(r), 1), levels
    patch.setattr(_amg, "preconditioner", skewed)


@pytest.mark.parametrize("ratio", [1.0, 1e6])
@pytest.mark.parametrize("fault", [_early, _cap, _matrix, _preconditioner])
def test_no_wrong_answer_is_accepted(fault, ratio, monkeypatch):
    problem = {"relative_permittivity": block(ratio), "conductors": {"a": (LEFT, 1.0)}, "ground": BOTTOM}
    direct = solve_electrostatics_3d(CUBE, **problem)
    fault(monkeypatch)
    try:
        solved = solve_electrostatics_3d(CUBE, **problem, **AMG)
    except ValueError as refused:
        assert 'solver="amg-pcg" was not accepted on' in str(refused)
    else:
        same(solved, direct, 1e-11)


def test_a_fallback_is_the_direct_solve_and_says_so_once(monkeypatch):
    _cap(monkeypatch)
    problem = {"relative_permittivity": block(10.0), "ground": BOTTOM}
    volts, nodes = {"a": (LEFT, 1.0), "b": (RIGHT, 0.0)}, {"a": LEFT, "b": RIGHT}
    direct = solve_electrostatics_3d(CUBE, conductors=volts, **problem)
    shared = ElectrostaticFactor3D()
    with pytest.warns(RuntimeWarning, match='"amg-pcg" was not accepted .* did not converge in 3 iterations; solved '
                                            "by the direct factorization instead") as seen:
        solved = solve_electrostatics_3d(CUBE, conductors=volts, **problem, solver="amg-pcg", shared_factor=shared)
        matrix = capacitance_matrix_3d(CUBE, conductors=nodes, **problem, solver="amg-pcg", shared_factor=shared)
    assert len(seen) == 1 and solved.solver_info["path"] == "direct-fallback"
    assert solved.electric_potential.tobytes() == direct.electric_potential.tobytes()
    assert matrix.tobytes() == capacitance_matrix_3d(CUBE, conductors=nodes, **problem).tobytes()
    assert (shared.factorizations, shared.direct_fallbacks) == (1, 1)
    with pytest.raises(ValueError, match="direct_fallback is off, so nothing was factored"):
        solve_electrostatics_3d(CUBE, conductors=volts, **problem, **AMG)


def test_an_extreme_permittivity_is_refused_not_wrong():
    mesh = box_mesh(1.0, 1.0, 1.0, 12, 12, 12)
    problem = {"relative_permittivity": block(1e13, mesh), "ground": np.unique(mesh.tagged_faces["z0"]),
               "conductors": {"top": (np.unique(mesh.tagged_faces["z1"]), 1.0)}}
    with pytest.raises(ValueError, match="was not accepted on"):
        solve_electrostatics_3d(mesh, **problem, **AMG)


def test_what_it_does_not_take_is_refused_by_name(monkeypatch):
    problem = {"conductors": {"a": (LEFT, 1.0)}, "ground": BOTTOM}
    for call, nodes in ((solve_electrostatics_3d, {"a": (LEFT, 1.0)}), (capacitance_matrix_3d, {"a": LEFT})):
        problem = {"conductors": nodes, "ground": BOTTOM}
        with pytest.raises(ValueError, match='relative_permittivity: solver="amg-pcg" takes a real permittivity'):
            call(CUBE, relative_permittivity=4.0 + 0.1j, solver="amg-pcg", **problem)
        with pytest.raises(ValueError, match='solver must be "direct" or "amg-pcg"'):
            call(CUBE, relative_permittivity=4.0, solver="hx-pcg", **problem)
        with pytest.raises(ValueError, match='direct_fallback=False belongs to solver="amg-pcg"'):
            call(CUBE, relative_permittivity=4.0, direct_fallback=False, **problem)
        with pytest.raises(TypeError, match="direct_fallback must be True or False"):
            call(CUBE, relative_permittivity=4.0, solver="amg-pcg", direct_fallback=0, **problem)
        with monkeypatch.context() as patch:
            patch.setitem(__import__("sys").modules, "pyamg", None)
            with pytest.raises(ImportError, match='solver="amg-pcg" needs PyAMG'):
                call(CUBE, relative_permittivity=4.0, solver="amg-pcg", **problem)
