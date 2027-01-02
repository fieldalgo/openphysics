# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The estimated error of a linked solid on linear tetrahedra (``galerkin._connected_error``): its energies against the public
``linear_cell_stiffness``, its points against the definition, one unit force at a time, and against ten-node tetrahedra."""
import numpy as np
import pytest

from galerkin import QuadraticMesh3D, _spd_solve, box_mesh
from galerkin.kernels import StressJumps, solve_connected_keeping
from galerkin.mesh3d import Mesh3D
from galerkin.stress_recovery import linear_cell_stiffness
from galerkin.structural_connections3d import DistributingLink, PointSpring, RigidLink, solve_connected_elasticity_3d

YOUNG, POISSON = {"steel": 200e9, "resin": 3e9}, {"steel": 0.3, "resin": 0.4}


def two_bars(cells=(8, 2, 2)):
    """A bar whose upper half is resin, and a second one beside it; their ends are joined by a spring."""
    one = box_mesh(0.1, 0.02, 0.01, *cells)
    count, nodes = len(one.nodes), np.vstack([one.nodes, one.nodes + [0, 0.05, 0]])
    tets = np.vstack([one.tets, np.asarray(one.tets) + count])
    regions = (nodes[tets].mean(axis=1)[:, 2] > 0.005).astype(np.int64)
    faces = {f"{name}{k}": np.asarray(f) + k*count for k in (0, 1) for name, f in one.tagged_faces.items()}
    return Mesh3D(nodes, tets, regions=regions, region_names=["steel", "resin"], tagged_faces=faces)


def held(mesh, *tags):
    return {(int(n), c): 0.0 for tag in tags for n in np.unique(mesh.tagged_faces[tag]) for c in range(3)}


def solved(mesh, **more):
    links = {"a": DistributingLink("x10", position=(0.1, 0.01, 0.02)), "b": RigidLink("x11", position=(0.1, 0.06, 0.005))}
    springs = {"s": PointSpring("a", "b", translational_spring_stiffness=(1e5, 2e5, 3e5), position=(0.1, 0.035, 0.005))}
    given = dict(youngs_modulus=YOUNG, poisson_ratio=POISSON, prescribed_displacement=held(mesh, "x00", "x01"), links=links, springs=springs)
    return (*solve_connected_keeping(mesh, **given, **more), given)


def by_definition(system, given, stress):
    """{link: error}: for a unit force in each direction, the energy product of the two stresses' jumps, cell by cell."""
    mesh, cells = system.mesh, np.asarray(system.mesh.tets)
    corner = mesh.nodes[cells]
    volume = np.abs(np.linalg.det(corner[:, 1:] - corner[:, :1]))/6
    names = np.asarray(mesh.region_names)[mesh.regions]
    young, poisson = (np.array([v[n] for n in names]) for v in (YOUNG, POISSON))

    def jumps(s):
        out = np.zeros((len(cells), 4, 3, 3))
        for name in YOUNG:
            mine = np.flatnonzero(names == name)
            total, weight = np.zeros((len(mesh.nodes), 3, 3)), np.zeros(len(mesh.nodes))
            for k in range(4):
                np.add.at(total, cells[mine, k], volume[mine, None, None]*s[mine])
                np.add.at(weight, cells[mine, k], volume[mine])
            out[mine] = (total[cells[mine]].T/weight[cells[mine]].T).T - s[mine, None]
        return out

    def product(a, b):
        strain = ((1 + poisson)*b.T - poisson*np.trace(b, axis1=1, axis2=2)*np.eye(3)[:, :, None]).T/young[:, None, None]
        return np.einsum("tij,tij->t", a, strain)
    mine, out = jumps(stress), {}
    for name in given["links"]:
        out[name] = np.zeros(3)
        for c in range(3):
            unit = jumps(solve_connected_elasticity_3d(mesh, **given, force={name: np.eye(3)[c]}).stress)
            out[name][c] = volume/20 @ (sum(product(mine[:, k], unit[:, k]) for k in range(4)) + product(mine.sum(axis=1), unit.sum(axis=1)))
    return out


@pytest.mark.parametrize("iterated", [False, True])
def test_one_solve_gives_every_point_in_every_direction(monkeypatch, iterated):
    if iterated:
        monkeypatch.setattr(_spd_solve, "ITERATIVE_ABOVE", 10)
    result, system, given = solved(two_bars(), force={"a": (100.0, 5.0, 0.0)}, moment={"b": (0.0, 2.0, 1.0)})
    if iterated:                                          # as if the answer had come without a factor
        system.solver.factorizations, system.solver.solve = 0, None
    check = StressJumps(system)
    got, want = check.point_errors(check.jumps(result.stress)), by_definition(system, given, result.stress)
    for name in want:
        assert np.linalg.norm(got[name] - want[name]) <= (0.03 if iterated else 1e-10)*np.linalg.norm(want[name])


def test_the_energies_are_those_of_the_public_estimate():
    result, system, _ = solved(two_bars(), force={"a": (100.0, 5.0, 30.0)})
    check = StressJumps(system)
    lost, whole = check.energies(check.jumps(result.stress), result.displacement)
    energy = np.einsum("tij,tij,t->t", result.stress, result.strain, system.volumes)/2
    bodies = linear_cell_stiffness(system.mesh, stress=result.stress, displacement=result.displacement, youngs_modulus=YOUNG, poisson_ratio=POISSON)
    assert len(bodies) == 2 and whole == pytest.approx(energy.sum(), rel=1e-12)
    assert lost == pytest.approx(sum((1 - b.deflection_ratio)*energy[b.cells].sum() for b in bodies), rel=1e-10)


def test_the_motion_across_a_pull_is_judged_where_the_energy_is_right():
    """A bar pulled a little off its middle: the energy misses 1 %, the point 44 % of its motion, nearly all of it across the pull. Two cells
    through the thickness make the estimate run low."""
    mesh = box_mesh(0.06, 0.02, 0.01, 12, 4, 2)
    given = dict(youngs_modulus=200e9, poisson_ratio=0.3, links={"end": DistributingLink("x1", position=(0.06, 0.01, 0.0053))},
                 force={"end": (1000.0, 0.0, 0.0)})
    result, system = solve_connected_keeping(mesh, prescribed_displacement=held(mesh, "x0"), **given)
    check = StressJumps(system)
    parts = check.jumps(result.stress)
    lost, whole = check.energies(parts, result.displacement)
    fine = QuadraticMesh3D(mesh)
    true = solve_connected_elasticity_3d(fine, prescribed_displacement=held(fine, "x0"), **given).points["end"].displacement
    moved, error = result.points["end"].displacement, check.point_errors(parts)["end"]
    missing = true - moved
    assert lost/whole < 0.01 and abs(missing[2]) > 0.4*np.linalg.norm(true)
    assert error @ missing > 0.99*np.linalg.norm(error)*np.linalg.norm(missing)
    assert 0.3 < np.linalg.norm(error)/np.linalg.norm(missing) < 1.1


def test_ten_node_tetrahedra_are_refused():
    mesh = QuadraticMesh3D(box_mesh(0.02, 0.02, 0.02, 1, 1, 1))
    _, system = solve_connected_keeping(mesh, youngs_modulus=200e9, poisson_ratio=0.3, prescribed_displacement=held(mesh, "x0"),
                                        links={"end": RigidLink("x1", position=(0.02, 0.01, 0.01))}, force={"end": (1.0, 0.0, 0.0)})
    assert not StressJumps.judges(system)
    with pytest.raises(TypeError, match="linear tetrahedra"):
        StressJumps(system)
