# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The zero-net-flux check of the enclosed flow solvers: walls that slide along themselves pass however the mesh lies,
and a real net flux is refused however small it is beside them. The bound is in docs/packages/galerkin/stokes.md."""
import numpy as np
import pytest

import stokes_cases as cases
from galerkin.mesh import Mesh
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.stokes import solve_stokes
from galerkin.stokes3d import solve_stokes_3d
from galerkin.transient_navier_stokes import solve_transient_navier_stokes
from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d
from test_stokes3d import split_locked

TIME = np.linspace(0.0, 0.2, 3)
FACES = ("x0", "x1", "y0", "y1", "z0", "z1")


def turned_square(angle, origin=(0.0, 0.0), size=1.0, n=8):
    """The unit square, turned, moved and scaled, and the matrix that turned it."""
    c, s = np.cos(angle), np.sin(angle)
    turn = np.array([[c, -s], [s, c]])
    mesh = cases.box_mesh(1.0, 1.0, n, n)
    return Mesh((mesh.nodes @ turn.T + np.array(origin))*size, mesh.triangles, mesh.boundary, mesh.boundary_edges), turn


def sliding_top(turn, origin=(0.0, 0.0), size=1.0, speed=1.0, inlet=0.0):
    """The top slides along itself; the first quarter of the bottom lets fluid in at ``inlet``."""
    def along(x, y):
        return (np.stack([x, y], axis=-1)/size - np.array(origin)) @ turn[:, 0]

    def top(x, y, t=None):
        s = along(x, y)
        return np.where((s > 1e-6) & (s < 1 - 1e-6), speed, 0.0)[..., None]*turn[:, 0]

    def bottom(x, y, t=None):
        s = along(x, y)
        return np.where((s > 1e-6) & (s < 0.26), inlet, 0.0)[..., None]*turn[:, 1]
    return {"top": top, "bottom": bottom, "left": (0.0, 0.0), "right": (0.0, 0.0)}


SOLVERS = {
    "stokes": lambda mesh, data: solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=data).velocity,
    "navier_stokes": lambda mesh, data: solve_navier_stokes(mesh, mass_density=20.0, dynamic_viscosity=1.0,
                                                            prescribed_velocity=data).velocity,
    "transient": lambda mesh, data: solve_transient_navier_stokes(
        mesh, mass_density=1.0, dynamic_viscosity=0.1, time=TIME, prescribed_velocity=data,
        initial_velocity=lambda x, y: np.stack([0*x, 0*y], axis=-1)).velocity}


@pytest.mark.parametrize("solver", SOLVERS)
def test_turning_the_cavity_turns_the_flow(solver):
    (level, still), (mesh, turn) = turned_square(0.0), turned_square(0.3)
    expected = SOLVERS[solver](level, sliding_top(still))
    assert np.max(np.abs(SOLVERS[solver](mesh, sliding_top(turn)) @ turn - expected)) <= 1e-10


@pytest.mark.parametrize("angle", [0.3, 1.1])
@pytest.mark.parametrize("origin", [(0.0, 0.0), (1e3, -2e3), (1e6, 3e6)])
@pytest.mark.parametrize("size, speed", [(1.0, 1.0), (1e-6, 1e6), (1e6, 1e-6)])
def test_sliding_wall_is_accepted(angle, origin, size, speed):
    mesh, turn = turned_square(angle, origin, size)
    result = solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=sliding_top(turn, origin, size, speed))
    assert np.max(np.linalg.norm(result.velocity, axis=1)) == pytest.approx(speed, rel=1e-9)


@pytest.mark.parametrize("angle", [0.0, 0.3])
@pytest.mark.parametrize("origin, inlet", [((0.0, 0.0), 1.0), ((0.0, 0.0), 1e-6), ((0.0, 0.0), 1e-9), ((1e3, -2e3), 1e-6),
                                           ((1e6, 3e6), 1e-3)])
def test_small_inlet_beside_a_sliding_wall_is_refused(angle, origin, inlet):
    mesh, turn = turned_square(angle, origin)
    for speed in (0.0, 1.0):
        with pytest.raises(ValueError, match="zero net flux"):
            solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=sliding_top(turn, origin, 1.0, speed, inlet))


def test_axisymmetric_sliding_wall_and_inlet():
    mesh = cases.box_mesh(0.7, 1.3, 6, 8)
    side = lambda r, z: np.stack([0*r, np.where((z > 1e-6) & (z < 1.3 - 1e-6), 1.0, 0.0)], axis=-1)    # noqa: E731
    walls = {"right": side, "top": (0.0, 0.0), "bottom": (0.0, 0.0)}
    solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=walls, coordinate_system="axisymmetric")
    inlet = lambda r, z: np.stack([0*r, np.where(r < 0.2, 1e-9, 0.0)], axis=-1)                         # noqa: E731
    with pytest.raises(ValueError, match="zero net flux"):
        solve_stokes(mesh, dynamic_viscosity=1.0, prescribed_velocity=dict(walls, bottom=inlet), coordinate_system="axisymmetric")


def turned_cube(seed, n=3):
    turn = np.eye(3)
    if seed is not None:
        turn, r = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
        turn = turn*np.sign(np.diag(r))
        turn = turn if np.linalg.det(turn) > 0 else turn[:, [1, 0, 2]]
    box = split_locked(box_mesh(1.0, 1.0, 1.0, n, n, n), FACES)
    return Mesh3D(box.nodes @ turn.T, box.tets, tagged_faces=box.tagged_faces), turn


def sliding_face(turn, inlet=lambda t: 0.0):
    """The face z1 slides along itself; the middle of z0 lets fluid in at ``inlet(t)``."""
    def value(p, speed, direction):
        q = p @ turn
        return np.where(np.all((q[:, :2] > 1e-6) & (q[:, :2] < 1 - 1e-6), axis=1), speed, 0.0)[:, None]*direction
    data = {face: (0.0, 0.0, 0.0) for face in FACES}
    return dict(data, z1=lambda p, t=0.0: value(p, 1.0, turn[:, 0]), z0=lambda p, t=0.0: value(p, inlet(t), turn[:, 2]))


SOLVERS_3D = {
    "stokes": lambda mesh, data: solve_stokes_3d(mesh, dynamic_viscosity=1.0, prescribed_velocity=data).velocity,
    "navier_stokes": lambda mesh, data: solve_navier_stokes_3d(mesh, mass_density=5.0, dynamic_viscosity=1.0,
                                                               prescribed_velocity=data).velocity,
    "transient": lambda mesh, data: solve_transient_navier_stokes_3d(
        mesh, mass_density=1.0, dynamic_viscosity=0.1, time=TIME, prescribed_velocity=data, initial_velocity=lambda p: 0*p).velocity}


@pytest.mark.parametrize("solver", SOLVERS_3D)
def test_turning_the_cube_turns_the_flow(solver):
    (level, still), (mesh, turn) = turned_cube(None), turned_cube(1)
    expected = SOLVERS_3D[solver](level, sliding_face(still))
    assert np.max(np.abs(SOLVERS_3D[solver](mesh, sliding_face(turn)) @ turn - expected)) <= 1e-9


@pytest.mark.parametrize("seed", [None, 1])
def test_small_inlet_in_3d_is_refused(seed):
    mesh, turn = turned_cube(seed)
    for speed in (1.0, 1e-6, 1e-9):
        with pytest.raises(ValueError, match="zero net flux"):
            SOLVERS_3D["stokes"](mesh, sliding_face(turn, lambda t, speed=speed: speed))
    # an inlet that opens after the first instant
    with pytest.raises(ValueError, match="at t = 0.1 s .* net flux"):
        SOLVERS_3D["transient"](mesh, sliding_face(turn, lambda t: 1e-9*(t > 0.05)))


HINT = "coordinates may have been rounded"


def message(solve, *args):
    with pytest.raises(ValueError, match="net flux") as info:
        solve(*args)
    return str(info.value)


def test_the_error_suggests_rounded_coordinates_only_for_a_tiny_flux():
    mesh, turn = turned_square(0.3)
    rounded = Mesh(np.round(mesh.nodes, 9), mesh.triangles, mesh.boundary, mesh.boundary_edges)
    assert HINT in message(SOLVERS["stokes"], rounded, sliding_top(turn))
    assert HINT not in message(SOLVERS["stokes"], mesh, sliding_top(turn, inlet=0.1))
    assert HINT not in message(SOLVERS["stokes"], mesh, sliding_top(turn, speed=0.0, inlet=1e-9))       # nothing slides
    cube, turn = turned_cube(1)
    rounded = Mesh3D(np.round(cube.nodes, 9), cube.tets, tagged_faces=cube.tagged_faces)
    assert HINT in message(SOLVERS_3D["stokes"], rounded, sliding_face(turn))
    assert HINT not in message(SOLVERS_3D["stokes"], cube, sliding_face(turn, lambda t: 0.1))
    # the later instants of the transient solver have their own check
    for speed, expected in ((1e-9, True), (0.1, False)):
        text = message(SOLVERS_3D["transient"], cube, sliding_face(turn, lambda t, speed=speed: speed*(t > 0.05)))
        assert "at t = 0.1 s" in text and (HINT in text) == expected
