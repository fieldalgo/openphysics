# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The nonlinear solid solvers refuse a part that no support holds, before they factor anything.

Registered on 2026-12-23. The models are unit cells of a grid: one clamped on x = 0, another apart from it, on a common
edge or on a common corner. The stiffness at the start is then singular, which the sparse factorization does not always
report. Contact and friction do not count as supports. Models whose parts are held some other way are solved; that their
answers are bit-identical to those before the check was measured once, on 20 models and every solve of the solvers'
own tests.
"""
import inspect

import numpy as np
import pytest

from galerkin import Mesh3D, QuadraticMesh3D, box_mesh
from galerkin._elasticity3d import held_dofs
from galerkin._rigid_parts import rank_by_parts
from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d
from galerkin.contact3d import (ContactLoadStep3D, ContactPair3D, ElasticBody3D, RigidSurface3D,
                                solve_frictional_contact_3d, solve_frictionless_contact_3d)
from galerkin.drucker_prager3d import solve_drucker_prager_3d
from galerkin.finite_strain_plasticity3d import solve_finite_strain_j2_plasticity_3d
from galerkin.fsi import SolidConvergenceError, solve_st_venant_kirchhoff_2d, solve_st_venant_kirchhoff_dynamic_2d
from galerkin.hyperelasticity3d import solve_neo_hookean_3d
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.plasticity3d import solve_j2_plasticity_3d
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d

ELASTIC = dict(youngs_modulus=70e9, poisson_ratio=0.3)
ALONG, PULL = {"far": (0.0, 0.0, 1e6)}, {"far": (1e6, 0.0, 0.0)}


def cells(shape, keep, size=1e-3):
    """The kept unit cells of a grid. Tags: "held" on x = 0, "far" on the largest x, "rest"."""
    box = box_mesh(*(size * np.array(shape)), *shape)
    cell = np.floor(box.nodes[box.tets].mean(axis=1) / size).astype(int)
    tets = box.tets[[keep(*c) for c in cell]]
    used, local = np.unique(tets, return_inverse=True)
    nodes, tets = box.nodes[used], local.reshape(-1, 4)
    faces = np.concatenate([tets[:, [1, 2, 3]], tets[:, [0, 3, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 1]]])
    _, first, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    outer = faces[first[count == 1]]
    x = nodes[outer][:, :, 0]
    held, far = np.isclose(x, 0).all(axis=1), np.isclose(x, nodes[:, 0].max()).all(axis=1)
    tags = {"held": outer[held], "far": outer[far], "rest": outer[~held & ~far]}
    return Mesh3D(nodes, tets, {k: np.unique(v) for k, v in tags.items()}, tagged_faces=tags)


APART = cells((3, 1, 1), lambda i, j, k: i != 1)
EDGE = cells((2, 2, 1), lambda i, j, k: i == j)
CORNER = cells((2, 2, 2), lambda i, j, k: i == j == k)
RING = cells((3, 5, 1), lambda i, j, k: i == 0 or (i, j) in {(1, 0), (1, 4), (2, 1), (2, 2), (2, 3)})   # held by two hinges


def clamp(mesh, *tags):
    return {(int(n), c): 0.0 for tag in tags for n in np.unique(mesh.tagged_faces[tag]) for c in range(3)}


PLASTIC = dict(**ELASTIC, yield_stress=2e8)


def contact(mesh, supports, traction, friction=None, second=False):
    end = mesh.nodes.max(axis=0)
    plane = RigidSurface3D(np.array([[end[0], y, z] for y, z in ((-1, -1), (1, -1), (1, 1), (-1, 1))]) + [2e-5, 0, 0],
                           np.array([[0, 2, 1], [0, 3, 2]]), prescribed_displacement=[-2.1e-5, 0.0, 0.0])
    bodies = [ElasticBody3D(mesh, **ELASTIC, prescribed_displacement=supports, traction=traction)]
    if second:
        other = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
        bodies.insert(0, ElasticBody3D(other, **ELASTIC, prescribed_displacement=clamp(other, "x0")))
    pairs = [ContactPair3D((len(bodies) - 1, "far"), plane)]
    if friction is None:
        return solve_frictionless_contact_3d(bodies, pairs).displacement[-1]
    return solve_frictional_contact_3d([ContactLoadStep3D(bodies, pairs)],
                                       friction_coefficient=friction).steps[-1].displacement[-1]


SOLVERS = {
    "J2": lambda m, s, t: solve_j2_plasticity_3d(m, **PLASTIC, prescribed_displacement=s, traction=t, load_factors=[1.0]),
    "J2, load cases": lambda m, s, t: solve_j2_plasticity_3d(
        m, **PLASTIC, prescribed_displacement=s, load_cases={"a": {"traction": t}}, load_factors={"a": [1.0]}),
    "Chaboche": lambda m, s, t: solve_chaboche_plasticity_3d(
        m, **PLASTIC, back_stress_modulus=[1e10], back_stress_recovery=[10.0], prescribed_displacement=s, traction=t,
        load_factors=[1.0]),
    "Drucker-Prager": lambda m, s, t: solve_drucker_prager_3d(
        m, **ELASTIC, friction_angle=0.5, dilation_angle=0.5, cohesion=1e8, prescribed_displacement=s, traction=t,
        load_factors=[1.0]),
    "finite strain": lambda m, s, t: solve_finite_strain_j2_plasticity_3d(
        m, **PLASTIC, prescribed_displacement=s, traction=t, load_factors=[1.0]),
    "hyperelastic": lambda m, s, t: solve_neo_hookean_3d(m, **ELASTIC, prescribed_displacement=s, traction=t, load_steps=1),
    "contact": contact,
    "contact, second body": lambda m, s, t: contact(m, s, t, second=True),
    "contact with friction": lambda m, s, t: contact(m, s, t, friction=0.3),
}


@pytest.fixture
def no_factorization(monkeypatch):
    import galerkin._plasticity3d_common
    import galerkin.contact3d
    import galerkin.hyperelasticity3d

    def splu(*args, **kwargs):
        raise AssertionError("a matrix was factored before the refusal")
    for module in (galerkin._plasticity3d_common, galerkin.hyperelasticity3d):
        monkeypatch.setattr(module, "splu", splu)
    monkeypatch.setattr(galerkin.contact3d.spla, "splu", splu)


@pytest.mark.parametrize("scale", [1e-6, 1.0, 1e3])
@pytest.mark.parametrize("name", SOLVERS)
def test_a_part_that_nothing_holds_is_refused_with_what_to_do(name, scale, no_factorization):
    for mesh, free in ((EDGE, "1 free motion "), (CORNER, "3 free motions ")):
        mesh = Mesh3D(mesh.nodes * scale, mesh.tets, mesh.boundary, tagged_faces=mesh.tagged_faces)
        for m in (mesh,) if "contact" in name else (mesh, QuadraticMesh3D.from_mesh(mesh)):
            for traction in (ALONG, PULL):
                with pytest.raises(ValueError, match=f"{free}of parts that meet the rest only along a line or at a point; "
                                                     "join them to the rest by a face, or support each of them") as caught:
                    SOLVERS[name](m, clamp(m, "held"), traction)
                assert ("contact and friction do not count as supports" in str(caught.value)) == ("contact" in name)
    with pytest.raises(ValueError, match="does not hold it against rigid motion" if "contact" in name
                       else "support every separate part"):
        SOLVERS[name](APART, clamp(APART, "held"), PULL)


@pytest.mark.parametrize("name", SOLVERS)
def test_parts_held_some_other_way_are_solved(name):
    for mesh, tags in ((EDGE, ("held", "far")), (APART, ("held", "far")), (RING, ("held",))):
        if "contact" in name and tags != ("held",):
            continue                                                             # the slave face is held
        result = SOLVERS[name](mesh, clamp(mesh, *tags), {"rest": (0.0, 1e5, 0.0)})
        u = np.asarray(getattr(result, "displacement", result))
        assert 0 < np.abs(u).max() < 1e-4


def test_the_rank_part_by_part_is_the_dense_one():
    """Random parts in 2D and 3D, joined at random points: the free motions of a singular value decomposition."""
    rng, seen = np.random.default_rng(1), set()
    for _ in range(300):
        width, count = int(rng.choice([3, 6])), int(rng.integers(1, 12))
        dim = 2 if width == 3 else 3
        centres = rng.random((count, dim))

        def motion(point, part, dim=dim, centres=centres):
            r = point - centres[part]
            if dim == 2:
                return np.array([[1, 0, -r[1]], [0, 1, r[0]]])
            return np.hstack((np.eye(3), np.cross(np.eye(3), r).T))
        blocks = []
        for _ in range(int(rng.integers(0, 4 * count))):
            a, b, point = *rng.integers(0, count, 2), rng.integers(0, 3, dim) / 2.0
            blocks.append(((int(a),), motion(point, a)[:int(rng.integers(1, dim + 1))]) if a == b or rng.random() < 0.2
                          else ((int(a), int(b)), np.hstack((motion(point, a), -motion(point, b)))))
        dense = np.zeros((sum(len(rows) for _parts, rows in blocks), width * count))
        at = 0
        for parts, rows in blocks:
            for k, a in enumerate(parts):
                dense[at:at + len(rows), width * a:width * (a + 1)] = rows[:, width * k:width * (k + 1)]
            at += len(rows)
        rank = np.linalg.matrix_rank(dense, tol=1e-9) if len(dense) else 0
        assert rank_by_parts(blocks, count, width) == rank
        seen.add(rank == width * count)
    assert seen == {True, False}


def test_many_parts_are_checked_one_at_a_time(monkeypatch):
    """A checkerboard of 500 cubes that meet along edges, held at one end: a dense check would decompose 3,000 columns."""
    largest, svd = [0], np.linalg.svd

    def counted(a, *args, **kwargs):
        largest[0] = max(largest[0], min(a.shape))
        return svd(a, *args, **kwargs)
    monkeypatch.setattr(np.linalg, "svd", counted)
    board = cells((10, 10, 10), lambda i, j, k: (i + j + k) % 2 == 0)
    held_dofs(board, clamp(board, "held"))
    assert largest[0] <= 6
    chain = cells((40, 40, 1), lambda i, j, k: i == j)
    with pytest.raises(ValueError, match="39 free motions"):
        held_dofs(chain, clamp(chain, "held"))


@pytest.mark.parametrize("name", [name for name in SOLVERS if "contact" not in name])     # contact names the body
def test_one_body_that_is_not_held_is_not_called_a_separate_part(name):
    box = cells((1, 1, 1), lambda i, j, k: True)
    with pytest.raises(ValueError, match="does not hold the body against its six rigid motions") as caught:
        SOLVERS[name](box, {(0, 0): 0.0}, PULL)
    assert "separate part" not in str(caught.value)


def test_prestressed_modes_name_the_loose_part_not_buckling():
    kw = dict(**ELASTIC, mass_density=2700.0)
    for mesh, free in ((EDGE, 1), (CORNER, 3)):
        with pytest.raises(ValueError, match=f"{free} free motion"):
            solve_prestressed_modes_3d(mesh, **kw, prescribed_displacement=clamp(mesh, "held"))
    # the stress of a load may hold what the supports of the vibration leave free: a weight on a string
    pulled = solve_prestressed_modes_3d(EDGE, **kw, prescribed_displacement=clamp(EDGE, "held"), traction=PULL,
                                        prestress_displacement={**clamp(EDGE, "held"), **{
                                            (int(n), c): 0.0 for n in np.unique(EDGE.tagged_faces["far"]) for c in (1, 2)}})
    assert pulled.frequency[0] > 0


def squares(shape=(3, 1), keep=lambda i, j: i != 1):
    m = rectangle_mesh(shape[0] * 1e-3, shape[1] * 1e-3, 2 * shape[0], 2 * shape[1])
    cell = np.floor(m.nodes[m.triangles].mean(axis=1) * 1e3).astype(int)
    tri = m.triangles[[bool(keep(i, j)) for i, j in cell]]
    used, local = np.unique(tri, return_inverse=True)
    nodes, tri = m.nodes[used], local.reshape(-1, 3)
    edges = np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
    _, first, count = np.unique(np.sort(edges, axis=1), axis=0, return_index=True, return_counts=True)
    outer = edges[first[count == 1]]
    x = nodes[outer][:, :, 0]
    held, far = np.isclose(x, 0).all(axis=1), np.isclose(x, shape[0] * 1e-3).all(axis=1)
    tags = {"held": outer[held], "far": outer[far], "rest": outer[~held & ~far]}
    return Mesh(nodes, tri, {k: np.unique(v) for k, v in tags.items()}, tags, np.zeros(len(tri), int), ["a"])


def test_st_venant_kirchhoff_needs_a_held_edge_on_every_part():
    mesh, one = squares(), {"held": (0.0, 0.0)}
    for body in (None, (0.0, -1e5)):
        with pytest.raises(ValueError, match=r"no edge of 1 separate part of the mesh \(one about x = 0.0025 m"):
            solve_st_venant_kirchhoff_2d(mesh, **ELASTIC, prescribed_displacement=one, body_force_density=body)
    both = solve_st_venant_kirchhoff_2d(mesh, **ELASTIC, prescribed_displacement={**one, "far": (0.0, 0.0)},
                                        body_force_density=(0.0, -1e5))
    assert 0 < np.abs(both.displacement).max() < 1e-9
    assert "time" in inspect.signature(solve_st_venant_kirchhoff_dynamic_2d).parameters
    free = solve_st_venant_kirchhoff_dynamic_2d(mesh, **ELASTIC, mass_density=2700.0, time=np.linspace(0, 1e-6, 5),
                                                prescribed_displacement=one, body_force_density=(0.0, -1e5))
    assert np.isfinite(free.displacement).all()


def test_st_venant_kirchhoff_names_a_part_that_hangs_on_a_corner_when_it_does_not_converge():
    one, load = {"held": (0.0, 0.0)}, dict(**ELASTIC, body_force_density=(0.0, -1e5))
    hinge, chain = squares((2, 2), lambda i, j: i == j), squares((3, 3), lambda i, j: i == j)
    for mesh, free in ((hinge, "1 free motion "), (chain, "2 free motions ")):
        with pytest.raises(SolidConvergenceError, match=f"{free}of parts that meet the rest only at a point, one of the part") as caught:
            solve_st_venant_kirchhoff_2d(mesh, **load, prescribed_displacement=one)
        assert caught.value.history or "singular" in str(caught.value)
    # a load that pulls straight on the corner holds the part, and is solved as before
    pull = dict(youngs_modulus=1e6, poisson_ratio=0.3, body_force_density=(1e4, 1e4))
    straight = solve_st_venant_kirchhoff_2d(hinge, **pull, prescribed_displacement=one).displacement
    start = np.zeros_like(straight)
    start[:, 0] = start[:, 1] = 1e-9 * np.arange(len(start)) / len(start)
    again = solve_st_venant_kirchhoff_2d(hinge, **pull, prescribed_displacement=one, initial_displacement=start).displacement
    assert np.abs(straight).max() > 0 and np.abs(straight - again).max() < 1e-6 * np.abs(straight).max()
    # held at its far end, or by two corners
    ring = squares((3, 3), lambda i, j: i == 0 or (i, j) in {(1, 0), (2, 1), (1, 2)})
    for mesh, held in ((hinge, {**one, "far": (0.0, 0.0)}), (ring, one)):
        assert 0 < np.abs(solve_st_venant_kirchhoff_2d(mesh, **load, prescribed_displacement=held).displacement).max() < 1e-7
