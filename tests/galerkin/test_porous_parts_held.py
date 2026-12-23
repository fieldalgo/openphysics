# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Porous flow and poroelasticity refuse a part of the mesh whose pressure level or position nothing sets.

Registered on 2026-12-23. The models are unit squares of a grid, apart or joined at a corner. Before the check a part
without a pressure level got up to 9e14 Pa and one without a support moved by 1e5 m. The reference is the null space of
the matrix the solver would factor.
"""
import numpy as np
import pytest

import galerkin._porous_common as pc
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.poroelasticity import solve_poroelasticity
from galerkin.porous_flow import solve_darcy, solve_transient_darcy
from test_parts_held3d import squares

FLOW = dict(permeability=1e-12, dynamic_viscosity=1e-3)
SOLID = dict(**FLOW, youngs_modulus=1e7, poisson_ratio=0.25, time=[0.0, 1.0, 2.0])
CLAMP = {("held", 0): 0.0, ("held", 1): 0.0}
BOTH = {**CLAMP, ("far", 0): 0.0, ("far", 1): 0.0}
APART, CORNER = squares(), squares((2, 2), lambda i, j: i == j)


def named(mesh, names):
    """The mesh with one region on each side of its middle."""
    x = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0]
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, (x > mesh.nodes[:, 0].mean()).astype(int), names)


def scaled(mesh, factor):
    return Mesh(mesh.nodes * factor, mesh.triangles, mesh.boundary, mesh.boundary_edges, mesh.regions, mesh.region_names)


@pytest.fixture
def no_solve(monkeypatch):
    def solved(*args, **kwargs):
        raise AssertionError("a matrix was solved before the refusal")
    monkeypatch.setattr(pc, "constrained_solve", solved)


@pytest.mark.parametrize("size", [1e-9, 1e-6, 1e-3, 1.0, 1e3])
def test_a_part_without_a_level_or_a_hold_is_refused_by_name(size, no_solve):
    apart, corner = (scaled(named(m, ["sand", "clay"]), size / 1e-3) for m in (APART, CORNER))
    one, flux = {"held": 0.0}, {"far": 1e-6}
    level = r"nothing sets the pressure level of the separate part of region 'clay' about x = "
    for load in ({}, {"inward_volumetric_flux": flux}, {"fluid_source_density": 1e-3}):
        for order in (1, 2):
            with pytest.raises(ValueError, match=level):
                solve_darcy(apart, **FLOW, prescribed_pore_pressure=one, **load, element_order=order)
            with pytest.raises(ValueError, match=level + r".* storage_coefficient above 0"):
                solve_transient_darcy(apart, **FLOW, storage_coefficient={"sand": 1e-9, "clay": 0.0}, time=[0.0, 1.0],
                                      initial_pore_pressure=0.0, prescribed_pore_pressure=one, **load, element_order=order)
    solid = dict(**SOLID, biot_coefficient=1.0, prescribed_pore_pressure=one)
    for mesh, motions in ((apart, "3 rigid motions free in the separate part of region 'clay'"),
                          (corner, "1 rigid motion free in the part of region 'clay'")):
        for load in ({}, {"traction": {"far": (0.0, 1e3)}}):
            with pytest.raises(ValueError, match=motions):
                solve_poroelasticity(mesh, **solid, storage_coefficient=1e-9, prescribed_displacement=CLAMP, **load)
    # no storage, and a skeleton that does not feel the pressure
    with pytest.raises(ValueError, match=level):
        solve_poroelasticity(apart, **{**solid, "biot_coefficient": {"sand": 1.0, "clay": 0.0}}, storage_coefficient=0.0,
                             prescribed_displacement=BOTH)


def test_parts_that_something_holds_are_solved():
    one, both = {"held": 0.0}, {"held": 0.0, "far": 0.0}
    load = dict(fluid_source_density=1e-3)
    assert np.abs(solve_darcy(APART, **FLOW, prescribed_pore_pressure=both, **load).pore_pressure).max() < 1.0
    # the pressure is one value at a shared node, so a corner carries the level over
    assert np.abs(solve_darcy(CORNER, **FLOW, prescribed_pore_pressure=one).pore_pressure).max() == 0
    stored = solve_transient_darcy(APART, **FLOW, storage_coefficient=1e-9, time=[0.0, 1.0], initial_pore_pressure=5.0,
                                   prescribed_pore_pressure=one)
    x = APART.nodes[:, 0]
    assert stored.pore_pressure[-1][x > 1.5e-3] == pytest.approx(5.0, rel=1e-9)
    # without storage or drainage a part that can move is undrained: the pressure carries the load
    undrained = solve_poroelasticity(APART, **SOLID, biot_coefficient=1.0, storage_coefficient=0.0, prescribed_displacement=BOTH,
                                     prescribed_pore_pressure=one, traction={"rest": (0.0, 1e3)})
    assert 0 < np.abs(undrained.displacement).max() < 1e-5 and np.abs(undrained.pore_pressure).max() < 1e5
    ring = squares((3, 3), lambda i, j: i == 0 or (i, j) in {(1, 0), (2, 1), (1, 2)})                 # two corners hold it
    held = solve_poroelasticity(ring, **SOLID, biot_coefficient=1.0, storage_coefficient=1e-9, prescribed_displacement=CLAMP,
                                prescribed_pore_pressure=one, traction={"far": (0.0, 1e3)})
    assert 0 < np.abs(held.displacement).max() < 1e-5


@pytest.mark.parametrize("ratio", [1e-8, 1e-11, 1e-16])
def test_a_pressure_level_that_storage_can_not_carry_is_refused(ratio):
    """A closed square at 5 Pa stays at 5 Pa. ratio: S h^2 / (dt k / mu); at 1e-16 the step used to return anything."""
    mobility, storage, size = 1e-7, 1e-9, 0.5e-3
    step = storage * size ** 2 / (ratio * mobility)
    mesh = named(APART, ["sand", "clay"])
    closed = dict(storage_coefficient=storage, time=[0.0, step], prescribed_pore_pressure={"held": 5.0}, initial_pore_pressure=5.0)
    fluid = dict(permeability=1e-10, dynamic_viscosity=1e-3)
    def darcy(order):
        return solve_transient_darcy(mesh, **fluid, **closed, element_order=order)

    def biot(_order):
        return solve_poroelasticity(mesh, **{**SOLID, **fluid, **closed}, biot_coefficient=0.0, prescribed_displacement=BOTH)
    for run, order in ((darcy, 1), (darcy, 2), (biot, 2)):
        if ratio < 1e-14:
            with pytest.raises(ValueError, match="pressure level of the separate part of region 'clay' .*lost in rounding.*time step of|singular"):
                run(order)
        else:
            assert run(order).pore_pressure[-1] == pytest.approx(5.0, rel=1e-6)


def test_the_errors_of_a_level_add_up_over_the_steps():
    """Each step is off by less than 1e-6. Without the sum this block ended at 4.985 Pa for 5 Pa after 3,000 steps."""
    square = rectangle_mesh(1e-3, 1e-3, 4, 4)
    fluid = dict(permeability=1e-10, dynamic_viscosity=1e-3, storage_coefficient=1e-9, initial_pore_pressure=5.0,
                 prescribed_pore_pressure={})
    for count in (1, 3000):
        for scheme in ("backward_euler", "bdf2"):
            try:
                found = solve_transient_darcy(square, **fluid, time=79433.0 * np.arange(count + 1), time_integration=scheme)
            except ValueError as exc:
                assert "all steps together" in str(exc)
            else:
                assert found.pore_pressure[-1] == pytest.approx(5.0, rel=2e-6)


@pytest.mark.parametrize("ratio", [1e-6, 1e-12, 1e-15, 1e-21])
def test_a_pressure_behind_a_layer_of_next_to_no_permeability_is_right_or_refused(ratio):
    """One pressure is prescribed and nothing flows, so it holds everywhere."""
    solved = 0
    for divisions in ((5, 1), (6, 2), (9, 3), (10, 4)):
        mesh = rectangle_mesh(1.0, 1.0, *divisions)
        x = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0]
        mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, ((x > 0.4) & (x < 0.6)).astype(int), ["rock", "seal"])
        fluid = dict(permeability={"rock": 1e-10, "seal": 1e-10 * ratio}, dynamic_viscosity=1e-3,
                     prescribed_pore_pressure={"left": 1e5})
        clamped = {("left", 0): 0.0, ("left", 1): 0.0}
        for solve in (lambda: solve_darcy(mesh, **fluid), lambda: solve_darcy(mesh, **fluid, element_order=2),
                      lambda: solve_transient_darcy(mesh, **fluid, storage_coefficient=0.0, time=[0.0, 1.0], initial_pore_pressure=0.0),
                      lambda: solve_poroelasticity(mesh, **{**SOLID, **fluid}, biot_coefficient=0.0, storage_coefficient=0.0,
                                                   prescribed_displacement=clamped)):
            try:
                pressure = solve().pore_pressure
            except ValueError as exc:
                assert "nearly cut off from every" in str(exc) or "singular" in str(exc)
            else:
                assert np.atleast_2d(pressure)[-1] == pytest.approx(1e5, rel=2e-6)
                solved += 1
    assert solved == 16 if ratio >= 1e-12 else solved < 16


def test_the_refusal_stands_at_the_body_that_moves():
    """Five squares of a checkerboard, held on the left: only the two on the right can move."""
    board = squares((3, 3), lambda i, j: (i + j) % 2 == 0)
    with pytest.raises(ValueError, match=r"free in the part about x = 0.0025 m, y = 0.000?[25]"):
        solve_poroelasticity(Mesh(board.nodes, board.triangles, board.boundary, board.boundary_edges), **SOLID, biot_coefficient=1.0,
                             storage_coefficient=1e-9, prescribed_displacement=CLAMP, prescribed_pore_pressure={"held": 0.0})


class Captured(Exception):
    pass


def singular(matrix, fixed):
    """The free block, scaled to a unit diagonal scale by rows and columns, has a null space."""
    a = matrix.toarray()
    keep = np.setdiff1d(np.arange(len(a)), list(fixed))
    a = a[np.ix_(keep, keep)]
    for _ in range(8):
        rows, columns = np.abs(a).max(axis=1), np.abs(a).max(axis=0)
        if rows.min() == 0 or columns.min() == 0:
            return True
        a = a / np.sqrt(rows)[:, None] / np.sqrt(columns)[None, :]
    values = np.linalg.svd(a, compute_uv=False)
    assert not 1e-13 < values[-1] / values[0] < 1e-9, "neither singular nor regular"
    return bool(values[-1] <= 1e-13 * values[0])


@pytest.mark.parametrize("seeds", [range(60)])
def test_the_verdict_is_that_of_the_matrix(seeds, monkeypatch):
    import galerkin.poroelasticity as solid
    import galerkin.porous_flow as flow

    def capture(matrix, rhs, fixed, *args, **kwargs):
        raise Captured(singular(matrix, fixed))
    monkeypatch.setattr(pc, "constrained_solve", capture)
    checks = [(solid, "_refuse_free_parts"), (solid, "_refuse_parts_without_pressure_level"), (solid, "_check_rigid_modes"),
              (flow, "_refuse_parts_without_pressure_level")]
    kept = [getattr(*check) for check in checks]
    seen = set()
    for seed in seeds:
        rng = np.random.default_rng(seed)
        shape = tuple(int(v) for v in rng.integers(1, 4, 2))
        cells = rng.random(shape) < rng.uniform(0.4, 0.9)
        cells[0, 0] = cells[-1, -1] = True
        mesh = squares(shape, lambda i, j, cells=cells: cells[i, j])
        mesh = named(mesh, ["a", "b"])
        tags = [tag for tag in ("held", "far", "rest") if len(mesh.boundary_edges[tag])]
        fixed = {(tag, c): 0.0 for tag in tags for c in (0, 1) if rng.random() < 0.5} or {(tags[0], 0): 0.0}
        level = {tag: 0.0 for tag in tags if rng.random() < 0.4}
        storage = {"a": float(rng.choice([0.0, 1e-9])), "b": float(rng.choice([0.0, 1e-9]))}
        biot = {"a": float(rng.choice([0.0, 0.5, 1.0])), "b": float(rng.choice([0.0, 0.5, 1.0]))}
        calls = [lambda: solve_poroelasticity(mesh, **SOLID, biot_coefficient=biot, storage_coefficient=storage,
                                              prescribed_displacement=fixed, prescribed_pore_pressure=level),
                 lambda: solve_transient_darcy(mesh, **FLOW, storage_coefficient=storage, time=[0.0, 1.0],
                                               initial_pore_pressure=0.0, prescribed_pore_pressure=level)]
        if level:
            calls.append(lambda: solve_darcy(mesh, **FLOW, prescribed_pore_pressure=level))
        for k, call in enumerate(calls):
            for (module, name), check in zip(checks, kept):
                setattr(module, name, check)
            try:
                call()
            except ValueError:
                refused = True
            except Captured:
                refused = False
            for module, name in checks:
                setattr(module, name, lambda *args, **kwargs: None)
            try:
                call()
            except Captured as found:
                assert refused == found.args[0], (seed, k)
            except ValueError as exc:                                                     # nothing prescribed at all
                assert refused and "storage_coefficient 0 everywhere" in str(exc)
            seen.add((k, refused))
    for (module, name), check in zip(checks, kept):
        setattr(module, name, check)
    assert seen == {(k, refused) for k in range(3) for refused in (True, False)}
