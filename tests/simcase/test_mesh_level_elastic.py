# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.solve_linear_elastic3d on a Kuhn-subdivided bar (cad_document_v11.md sections 9 and 10).

Closed forms exact for P1 tetrahedra (the exact displacement is linear): a bar held by axial supports
(one component on each of three orthogonal faces) under an end traction stretches by sigma L / E;
heated uniformly by dT it expands by alpha dT x without stress; held axially at both ends it carries
sigma_xx = -E alpha dT. The rigid-motion check names the motions a support leaves free, and the work
and balance check has a scale for a stress-free thermal expansion (its thermal terms) but none for a rigid
motion, which it refuses (the contract's open item).
"""
import numpy as np
import pytest

import simcase
from simcase import structure3d
from test_mesh_level_transient_electric import box, mesh_of

E, NU, ALPHA = 200e9, 0.3, 12e-6
SIZE = (0.06, 0.01, 0.01)


@pytest.fixture(scope="module")
def bar():
    g, t, reg, faces = box(6, 2, 2, SIZE, regions=lambda i: 0 if i < 3 else 1)
    return g, faces, mesh_of(g, t, reg, ["a", "b"], faces)


def on(faces, name):
    return np.unique(faces[name])


def axial(faces, both_ends=False):
    held = {(int(n), 0): 0.0 for n in on(faces, "x0")}
    if both_ends:
        held.update({(int(n), 0): 0.0 for n in on(faces, "x1")})
    held.update({(int(n), 1): 0.0 for n in on(faces, "y0")})
    held.update({(int(n), 2): 0.0 for n in on(faces, "z0")})
    return held


def test_a_bar_in_tension_and_its_work(bar):
    g, faces, mesh = bar
    sigma = 1e7
    solution, version = simcase.solve_linear_elastic3d(mesh, axial(faces), E, NU, traction={"x1": np.array([sigma, 0, 0])})
    assert version
    assert solution.displacement[on(faces, "x1"), 0] == pytest.approx(sigma * SIZE[0] / E, rel=1e-12)
    assert solution.stress[:, 0, 0] == pytest.approx(sigma, rel=1e-12)
    load, stress, total, scale, *_ = structure3d.work_terms(mesh, solution, E, NU)
    assert load == pytest.approx(sigma * SIZE[1] * SIZE[2] * sigma * SIZE[0] / E, rel=1e-12)
    assert stress == pytest.approx(load, rel=1e-12) and np.abs(total).max() <= 1e-12 * scale


def test_two_materials_and_a_nonuniform_temperature_keep_the_work_identity(bar):
    g, faces, mesh = bar
    held = {(int(n), c): 0.0 for n in on(faces, "x0") for c in range(3)}
    held.update({(int(n), 0): 1e-6 for n in on(faces, "x1")})
    T = 300 + 200 * g[:, 0] / SIZE[0] + 50 * g[:, 1] / SIZE[1]
    solution, _ = simcase.solve_linear_elastic3d(
        mesh, held, {"a": 200e9, "b": 70e9}, {"a": 0.3, "b": 0.33}, traction={"y1": np.array([0, 1e6, 2e5])},
        temperature=T, stress_free_temperature=293.15, linear_expansion_coefficient={"a": 12e-6, "b": 23e-6})
    load, stress, *_ = structure3d.work_terms(mesh, solution, {"a": 200e9, "b": 70e9}, {"a": 0.3, "b": 0.33})
    assert stress < 0 and stress == pytest.approx(load, rel=1e-11)


def test_free_and_held_thermal_expansion(bar):
    g, faces, mesh = bar
    T = np.full(len(g), 400.0)
    free, _ = simcase.solve_linear_elastic3d(mesh, axial(faces), E, NU, temperature=T, stress_free_temperature=300.0,
                                             linear_expansion_coefficient=ALPHA)
    assert free.displacement[:, 0] == pytest.approx(ALPHA * 100 * g[:, 0], abs=1e-12 * ALPHA * 100 * SIZE[0])
    assert np.abs(free.stress).max() <= 1e-6 * E * ALPHA * 100
    held, _ = simcase.solve_linear_elastic3d(mesh, axial(faces, both_ends=True), E, NU, temperature=T,
                                             stress_free_temperature=300.0, linear_expansion_coefficient=ALPHA)
    assert held.stress[:, 0, 0] == pytest.approx(-E * ALPHA * 100, rel=1e-12)


def test_a_rigid_motion_has_no_work_scale_and_is_refused(bar):
    """The exact work of a rigid motion is zero and its rounding (about 1e-18 to 5e-18 of |u| |K| |u|
    measured) has no scale in the contract's check, so the check refuses it: an open item of
    cad_document_v11.md (a rounding floor), asserted here as it stands."""
    g, faces, mesh = bar
    centre = np.array(SIZE) / 2
    moved = {(int(n), c): float((np.array([1e-6, -2e-6, 5e-7]) + 1e-4 * np.cross([0, 0, 1.0], g[n] - centre))[c])
             for n in on(faces, "x0") for c in range(3)}
    with pytest.raises(ValueError) as info:
        simcase.solve_linear_elastic3d(mesh, moved, E, NU)
    assert info.value.balance_error is not None and info.value.balance_error > 1e-9


@pytest.mark.parametrize("held,free", [
    (lambda g, f: {(int(n), 2): 0.0 for n in on(f, "z0")},
     [("translation", "x"), ("translation", "y"), ("rotation", "z")]),
    (lambda g, f: {(n, c): 0.0 for n in range(len(g)) if g[n, 1] == 0 and g[n, 2] == 0 for c in range(3)},
     [("rotation", "x")]),
])
def test_free_rigid_motions_are_named(bar, held, free):
    g, faces, mesh = bar
    with pytest.raises(ValueError) as info:
        simcase.solve_linear_elastic3d(mesh, held(g, faces), E, NU)
    assert info.value.bodies == ["a", "b"]
    assert [(m["kind"], m["axis"]) for m in info.value.free] == free


def test_a_rotation_names_its_axis_point(bar):
    g, faces, mesh = bar
    line = {(n, c): 0.0 for n in range(len(g)) if g[n, 1] == 0 and g[n, 2] == 0 for c in range(3)}
    with pytest.raises(ValueError) as info:
        simcase.solve_linear_elastic3d(mesh, line, E, NU)
    (motion,) = info.value.free
    assert motion["point_mm"][1:] == pytest.approx([0.0, 0.0], abs=1e-9)


def test_a_rotation_about_the_volume_centroid_on_a_graded_mesh():
    """One symmetry plane z = 0 leaves the rotation about z through the part's volume centroid, which
    on a mesh graded along x is not the mean of its nodes."""
    g, t, reg, faces = box(6, 2, 2, SIZE)
    g = g.copy()
    g[:, 0] = SIZE[0] * (g[:, 0] / SIZE[0]) ** 2                 # nodes crowd towards x = 0
    mesh = mesh_of(g, t, reg, ["bar"], faces)
    assert abs(g[:, 0].mean() - SIZE[0] / 2) > 1e-3
    with pytest.raises(ValueError) as info:
        simcase.solve_linear_elastic3d(mesh, {(int(n), 2): 0.0 for n in on(faces, "z0")}, E, NU)
    rotation = info.value.free[2]
    assert rotation["axis"] == "z"
    assert rotation["point_mm"] == pytest.approx([30.0, 5.0, 5.0], abs=1e-9)


def test_a_failed_work_check_carries_its_ratio(bar, monkeypatch):
    g, faces, mesh = bar
    monkeypatch.setattr(structure3d, "BALANCE_BOUND", -1.0)
    with pytest.raises(ValueError) as info:
        simcase.solve_linear_elastic3d(mesh, axial(faces), E, NU, traction={"x1": np.array([1e7, 0, 0])})
    assert info.value.balance_error is not None and info.value.balance_error >= 0


def test_the_support_check_does_not_grow_with_the_square_of_the_prescribed_components():
    """free_motions once took a full SVD of its m x 6 rows, building an m x m matrix (1.8 GB more for a
    bimetal strip's 11,052 components); it now reduces the rows to their 6 x 6 QR factor first."""
    import tracemalloc
    rng = np.random.default_rng(7)
    nodes = rng.uniform(0.0, 0.01, size=(8000, 3))
    nodes[:, 2] = 0.0                                                   # z held on a plane: tz, rx and ry
    members = np.arange(len(nodes))
    dofs = np.concatenate([3 * members + 2, [0, 1]])                    # and x, y at node 0: m = 8002
    tracemalloc.start()
    free = structure3d.free_motions(nodes, dofs, members, nodes.mean(axis=0))
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    m = len(dofs)
    (motion,) = free                                                    # the rotation about z through node 0
    assert (motion["kind"], motion["axis"]) == ("rotation", "z")
    assert motion["point_mm"][:2] == pytest.approx(list(nodes[0, :2] * 1e3), abs=1e-6)
    assert peak < 0.02 * m * m * 8, (peak, m * m * 8)                  # an m x m matrix: 512 MB


def test_the_reduced_support_check_names_the_same_motions_as_the_full_svd():
    rng = np.random.default_rng(11)
    nodes = rng.uniform(-0.005, 0.005, size=(30, 3))
    members = np.arange(len(nodes))
    centre = nodes.mean(axis=0)
    for held in ([3 * i + 2 for i in range(10)], [3 * i for i in range(30)], [3 * 0, 3 * 0 + 1, 3 * 0 + 2],
                 [3 * i + c for i in (0, 1) for c in range(3)]):
        dofs = np.array(held)
        scale = float(np.ptp(nodes, axis=0).max())
        node, axis = np.divmod(dofs, 3)
        basis = np.eye(3)[axis]
        rows = np.hstack([basis, np.cross((nodes[node] - centre) / scale, basis)])
        _, s, vh = np.linalg.svd(rows, full_matrices=True)                # the former computation
        rank = int(np.sum(s > structure3d.RIGID_TOLERANCE * s.max()))
        full = [] if rank == 6 else [structure3d._motion(v, centre, scale)
                                     for v in structure3d._rref(vh[rank:], 1e-12)]
        reduced = structure3d.free_motions(nodes, dofs, members, centre)
        assert len(reduced) == len(full) == 6 - rank
        assert [(m["kind"], m.get("axis")) for m in reduced] == [(m["kind"], m.get("axis")) for m in full]


def test_one_elastic_problem_at_several_temperatures_is_the_one_call_solve_to_the_bit(bar):
    """simcase.LinearElastic3D: its operator is built once and each solve equals solve_linear_elastic3d with
    the same arguments, byte for byte (a nonuniform temperature, two materials, a traction, a thermal strain per
    tetrahedron); a rigid support is refused at the first solve as the one-call solve refuses it."""
    g, faces, mesh = bar
    held = {(int(n), c): 0.0 for n in on(faces, "x0") for c in range(3)}
    E2, NU2, A2 = {"a": 200e9, "b": 70e9}, {"a": 0.3, "b": 0.33}, {"a": 12e-6, "b": 23e-6}
    traction = {"y1": np.array([0, 1e6, 2e5])}
    problem = simcase.LinearElastic3D(mesh, held, E2, NU2, traction=traction)
    for k in range(3):
        T = 300 + (100 + 50 * k) * g[:, 0] / SIZE[0] + 20 * k * g[:, 1] / SIZE[1]
        got, version = problem.solve(T, 293.15, A2)
        want, same = simcase.solve_linear_elastic3d(mesh, held, E2, NU2, traction=traction, temperature=T,
                                                    stress_free_temperature=293.15, linear_expansion_coefficient=A2)
        assert version == same
        for key in ("displacement", "strain", "stress", "applied_force", "reaction_force", "residual_force"):
            assert np.asarray(getattr(got, key)).tobytes() == np.asarray(getattr(want, key)).tobytes(), key
    strain = np.linspace(1e-5, 4e-4, len(mesh.tets))
    got, _ = problem.solve(T, 293.15, 0.0, thermal_strain=strain)
    want, _ = simcase.solve_linear_elastic3d(mesh, held, E2, NU2, traction=traction, temperature=T,
                                             stress_free_temperature=293.15, linear_expansion_coefficient=0.0,
                                             thermal_strain=strain)
    assert np.asarray(got.displacement).tobytes() == np.asarray(want.displacement).tobytes()
    loose = simcase.LinearElastic3D(mesh, {(int(n), 0): 0.0 for n in on(faces, "x0")}, E, NU)
    with pytest.raises(ValueError) as caught:
        loose.solve(T, 293.15, ALPHA)
    assert caught.value.free
