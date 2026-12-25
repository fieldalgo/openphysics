# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""cad_document_v16.md section 25: an order 1 structure solved once is asked at iteration PAUSE_AT of its first run
whether to factor; it is counted only where the run is foreseen to need more than half its limit, and factored where
the counted factorization fits the run's memory and costs at most FACTOR_WORK_BUDGET multiplications per entry."""
import math

import numpy as np
import pytest

from simcase import solve_linear_elastic3d
from simcase.studio import cad_fill

#: residual norms of a first run that converges (falls 10 decades in 300 iterations) and of one that does not
CONVERGING = list(np.logspace(12, 2, 300))
STALLING = list(np.logspace(12, 11.3, 300))


def _box(width, cells_across, cells_through):
    """A box width x width x 0.01 m held on z = 0: the meshes of the calibration (plate, cube)."""
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(width, width, 0.01, cells_across, cells_across, cells_through)
    held = {(int(i), c): 0.0 for i in np.flatnonzero(mesh.nodes[:, 2] <= 1e-12) for c in range(3)}
    return mesh, held


def test_the_cap_is_galerkins():
    from galerkin import _spd_solve
    for n in (10_001, 33_489, 147_852, 262_116, 1_000_000):
        assert cad_fill.iteration_cap(n) == _spd_solve.iteration_cap(n)


def test_the_foreseen_iterations():
    assert cad_fill.foreseen_iterations(CONVERGING, 1.0) == pytest.approx(300 + 2 * 200 / (12 - 10 * 99 / 299 - 2),
                                                                          rel=1e-9)
    assert cad_fill.foreseen_iterations(STALLING, 1.0) > 3000
    assert cad_fill.foreseen_iterations([1.0] * 300, 1.0) == math.inf


def _no_count(monkeypatch):
    def counted(*args, **kwargs):
        pytest.fail("counted a run foreseen to converge")
    monkeypatch.setattr(cad_fill, "run_referee", counted)


def test_a_run_foreseen_to_converge_is_not_counted(monkeypatch):
    _no_count(monkeypatch)
    plate, held = _box(0.2, 60, 3)
    at, decide = cad_fill.order1_pause(plate.nodes, plate.tets, held)
    assert at == cad_fill.PAUSE_AT == 300
    assert decide(CONVERGING, 1.0) is False and "count" not in decide.outcome


@pytest.mark.parametrize("answer, factor", [
    (dict(entries=16_911_594, multiplications=4_331_119_491.0, matrix_entries=1_217_223), True),      # plate:3
    (dict(entries=286_691_040, multiplications=505_591_298_766.0, matrix_entries=4_904_478), False),  # block:16, work
    (dict(entries=342_838_512, multiplications=305_478_859_680.0, matrix_entries=10_709_424), False),  # plate:6, memory
    (dict(capped="watchdog"), False), (dict(capped="blas_allocation"), False),
    (dict(error="the referee exceeded its time limit"), False), (dict(entries=10), False)])
def test_a_stalling_run_is_counted_and_the_rule_decides(monkeypatch, answer, factor):
    """The counts of the calibration's bodies as the child gives them; a count stopped, failed, timed out or without
    the work counts answers to go on, today's path. The count is made once for both solves of a structure."""
    plate, held = _box(0.2, 60, 3)
    seen = []
    monkeypatch.setattr(cad_fill, "run_referee", lambda *a, **k: seen.append((a, k)) or answer)
    at, decide = cad_fill.order1_pause(plate.nodes, plate.tets, held, limit_mb=8192)
    assert decide(STALLING, 1.0) is factor and decide(STALLING, 1.0) is factor
    (args, kwargs), = seen
    assert kwargs == dict(work=True) and args[3] == int(cad_fill.ORDER1_SHARE * 8192) == 1228


def test_a_thin_plate_is_counted_and_factored():
    """plate:3 of the calibration: 33,489 free unknowns, 3,558 multiplications per entry, 542 MB counted."""
    plate, held = _box(0.2, 60, 3)
    at, decide = cad_fill.order1_pause(plate.nodes, plate.tets, held)
    assert decide(STALLING, 1.0) is True
    count = decide.outcome["count"]
    assert count["multiplications"] / count["matrix_entries"] == pytest.approx(3558.2, rel=1e-3)


def test_a_compact_cube_keeps_the_iteration():
    """cube:36 of the calibration (147,852 free unknowns), whose diagonal does not converge: 6.0 GB and 281 s factored
    against 78 s with AMG. Its count, 11 GB, does not fit (or the count is stopped at 0.15 of the limit)."""
    cube, held = _box(0.01, 36, 36)
    assert 3 * len(cube.nodes) - len(held) == 147_852
    at, decide = cad_fill.order1_pause(cube.nodes, cube.tets, held)
    assert decide(STALLING, 1.0) is False
    count = decide.outcome["count"]
    assert "capped" in count or cad_fill.referee_mb(count["entries"]) > 8192


def _plate_load():
    """plate:3 of the calibration at Poisson ratio 0.49: its first diagonal run converges at iteration 582."""
    plate, held = _box(0.2, 60, 3)
    return plate, held, dict(traction={"z1": np.array([1e6, 0.0, -2e6])})


def test_the_structure_solve_takes_the_answer(monkeypatch):
    """Through simcase.solve_linear_elastic3d: going on is the solve without the question, to the bit; factoring at the
    pause is the factorization's answer."""
    plate, held, k = _plate_load()
    plain, _ = solve_linear_elastic3d(plate, held, 2e11, 0.49, **k)
    _no_count(monkeypatch)
    pause = cad_fill.order1_pause(plate.nodes, plate.tets, held)
    paused, _ = solve_linear_elastic3d(plate, held, 2e11, 0.49, **k, first_pause=pause)
    assert pause[1].outcome["foreseen"] < 3 * cad_fill.iteration_cap(33_489) // 5 / 2     # asked, not counted
    assert dict(paused.solver_path) == dict(plain.solver_path) and plain.solver_path["iterations"] > 300
    assert np.array_equal(paused.displacement, plain.displacement)
    factored, _ = solve_linear_elastic3d(plate, held, 2e11, 0.49, **k, first_pause=(300, lambda norms, target: True))
    assert dict(factored.solver_path) == {"preconditioner": "diagonal", "iterations": 300, "factorized": True}
    assert np.abs(factored.displacement - plain.displacement).max() <= 1e-8 * np.abs(plain.displacement).max()
    # with a temperature the solve takes the question too (the order 1 temperature tests check the rest)
    warm, _ = solve_linear_elastic3d(plate, held, 2e11, 0.49, **k, temperature=np.full(len(plate.nodes), 300.0),
                                     stress_free_temperature=300.0, linear_expansion_coefficient=1e-5,
                                     first_pause=(300, lambda norms, target: True))
    assert dict(warm.solver_path) == {"preconditioner": "diagonal", "iterations": 300, "factorized": True}


def test_the_count_is_a_public_estimate():
    """simcase.factor_counts_estimate, which the count's child calls: its entries are factor_entries_estimate_p2's, and
    plate:3 of the calibration has its counted 3,558 multiplications per entry."""
    from simcase import factor_counts_estimate, factor_entries_estimate_p2
    plate, held = _box(0.2, 60, 3)
    nodes = cad_fill.held_nodes(held)
    counts = factor_counts_estimate(len(plate.nodes), plate.tets, nodes)
    assert set(counts) == {"entries", "multiplications", "matrix_entries"}
    assert counts["entries"] == factor_entries_estimate_p2(len(plate.nodes), plate.tets, nodes)
    assert counts["multiplications"] / counts["matrix_entries"] == pytest.approx(3558.2, rel=1e-3)
    assert factor_counts_estimate(len(plate.nodes), plate.tets, range(len(plate.nodes))) == dict(
        entries=0, multiplications=0.0, matrix_entries=0)
