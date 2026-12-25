# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""cad_document_v16.md section 25 with a temperature: the order 1 question asked of thermo-structural and coupled
solves, and the counted factorization held against what the memory limit leaves beside what the run holds."""
import numpy as np
import pytest

from simcase import LinearElastic3D, solve_linear_elastic3d
from simcase.studio import cad_fill

STALLING = list(np.logspace(12, 11.3, 300))
#: plate:3 of the calibration as the child counts it: 16,911,594 entries (397 MB at ENTRY_MB), 3,558 per entry
PLATE3 = dict(entries=16_911_594, multiplications=4_331_119_491.0, matrix_entries=1_217_223)


def _box(width, cells_across, cells_through):
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(width, width, 0.01, cells_across, cells_across, cells_through)
    held = {(int(i), c): 0.0 for i in np.flatnonzero(mesh.nodes[:, 2] <= 1e-12) for c in range(3)}
    return mesh, held


@pytest.mark.parametrize("held_mb, factor", [(1000.0, True), (7794.5, True), (7794.7, False),
                                             (8000.0, False), (None, False)])
def test_the_factorization_fits_beside_what_the_run_holds(monkeypatch, held_mb, factor):
    """397.4 MB counted: factored while the run holds at most 7,794.6 MB of the 8,192; a platform without a reading of
    resident memory keeps today's path."""
    plate, held = _box(0.2, 60, 3)
    monkeypatch.setattr(cad_fill, "run_referee", lambda *a, **k: PLATE3)
    at, decide = cad_fill.order1_pause(plate.nodes, plate.tets, held, limit_mb=8192, resident_mb=lambda: held_mb)
    assert decide(STALLING, 1.0) is factor
    if held_mb is not None:
        assert decide.outcome["held_mb"] == held_mb
        assert decide.outcome["factor_mb"] == pytest.approx(cad_fill.ENTRY_MB * PLATE3["entries"])


def test_what_the_run_holds_is_read_at_each_question(monkeypatch):
    """Counted once for the run; what it holds is read again at each question (a loop's later solve may hold more)."""
    plate, held = _box(0.2, 60, 3)
    counts, readings = [], iter([1000.0, 8000.0])
    monkeypatch.setattr(cad_fill, "run_referee", lambda *a, **k: counts.append(1) or PLATE3)
    at, decide = cad_fill.order1_pause(plate.nodes, plate.tets, held, limit_mb=8192, resident_mb=lambda: next(readings))
    assert decide(STALLING, 1.0) is True and decide(STALLING, 1.0) is False and counts == [1]


def test_the_run_holds_what_the_watchdog_reads():
    from simcase.studio import cad_memory
    plate, held = _box(0.2, 60, 3)
    at, decide = cad_fill.order1_pause(plate.nodes, plate.tets, held)
    assert decide(STALLING, 1.0) is True
    reading = cad_memory.resident_mb()
    if reading is not None:
        assert 0 < decide.outcome["held_mb"] <= reading + 64


CONVERGING = list(np.logspace(12, 2, 300))     # foreseen well within half the limit: today's question goes on
#: a count over the work budget (74,000 multiplications per matrix entry), within the memory
COSTLY = dict(PLATE3, multiplications=80_000.0 * PLATE3["matrix_entries"])


def test_a_coupled_loop_is_asked_at_its_first_iteration_and_factors_wherever_it_fits(monkeypatch):
    """cad_document_v16.md section 25, "A coupled loop": the loop's question, on the run's one count, answers to
    factor whenever the counted factorization fits beside what the run holds, an iteration foreseen to converge and a
    count over the work budget included; today's question on the same elements still goes on for both."""
    plate, held = _box(0.2, 60, 3)
    monkeypatch.setattr(cad_fill, "run_referee", lambda *a, **k: PLATE3)
    at, decide = cad_fill.order1_pause(plate.nodes, plate.tets, held, limit_mb=8192, resident_mb=lambda: 1000.0)
    loop_at, loop = decide.loop
    assert (at, loop_at) == (cad_fill.PAUSE_AT, 1)
    assert decide(CONVERGING, 1.0) is False
    assert loop([1e12], 1.0) is True and decide.outcome["factor_mb"] == pytest.approx(cad_fill.ENTRY_MB * PLATE3["entries"])
    monkeypatch.setattr(cad_fill, "run_referee", lambda *a, **k: COSTLY)
    at, decide = cad_fill.order1_pause(plate.nodes, plate.tets, held, limit_mb=8192, resident_mb=lambda: 1000.0)
    assert decide(STALLING, 1.0) is False and decide.loop[1]([1e12], 1.0) is True


@pytest.mark.parametrize("held_mb", [7794.7, None])
def test_a_coupled_loop_whose_factorization_does_not_fit_goes_on(monkeypatch, held_mb):
    plate, held = _box(0.2, 60, 3)
    monkeypatch.setattr(cad_fill, "run_referee", lambda *a, **k: PLATE3)
    at, decide = cad_fill.order1_pause(plate.nodes, plate.tets, held, limit_mb=8192, resident_mb=lambda: held_mb)
    assert decide.loop[1]([1e12], 1.0) is False
    monkeypatch.setattr(cad_fill, "run_referee", lambda *a, **k: dict(capped="watchdog"))
    at, decide = cad_fill.order1_pause(plate.nodes, plate.tets, held, limit_mb=8192, resident_mb=lambda: 1000.0)
    assert decide.loop[1]([1e12], 1.0) is False


def test_a_loop_operator_asked_the_loops_question_factors_a_converging_system_once():
    """The plate at Poisson ratio 0.3 converges by iterating; asked the loop's question its first solve factors at
    iteration 1 and later solves use that factorization, within the iteration's tolerance of today's answers."""
    plate, held = _box(0.2, 60, 3)
    asked = []
    loop = (1, lambda n, t: asked.append(len(n)) or True)
    today = LinearElastic3D(plate, held, 2e11, 0.3)
    operator = LinearElastic3D(plate, held, 2e11, 0.3, first_pause=loop, reuse_factorization=True)
    for rise in (1.0, 2.0):
        T = 300.0 + rise * (_warm(plate) - 300.0)
        expected, _ = today.solve(T, 300.0, 1.2e-5)
        got, _ = operator.solve(T, 300.0, 1.2e-5)
        assert not expected.solver_path["factorized"] and got.solver_path["factorized"]
        scale = np.abs(expected.displacement).max()
        assert np.abs(got.displacement - expected.displacement).max() <= 1e-8 * scale
    assert asked == [1]


def _warm(mesh):
    return 300.0 + 40.0 * mesh.nodes[:, 2] / 0.01 + 15.0 * mesh.nodes[:, 0] / 0.2


def test_a_solve_with_a_temperature_takes_the_answer():
    """plate:3 at Poisson ratio 0.49, warmed: going on is the solve without the question, to the bit; factoring at
    the pause is the factorization's answer."""
    plate, held = _box(0.2, 60, 3)
    t = dict(temperature=_warm(plate), stress_free_temperature=300.0, linear_expansion_coefficient=1.2e-5)
    plain, _ = solve_linear_elastic3d(plate, held, 2e11, 0.49, **t)
    asked = []
    on, _ = solve_linear_elastic3d(plate, held, 2e11, 0.49, **t,
                                   first_pause=(300, lambda norms, target: asked.append(1) and False))
    assert asked == [1] and plain.solver_path["iterations"] > 300
    assert dict(on.solver_path) == dict(plain.solver_path) and np.array_equal(on.displacement, plain.displacement)
    factored, _ = solve_linear_elastic3d(plate, held, 2e11, 0.49, **t, first_pause=(300, lambda norms, target: True))
    assert dict(factored.solver_path) == {"preconditioner": "diagonal", "iterations": 300, "factorized": True}
    assert np.abs(factored.displacement - plain.displacement).max() <= 1e-8 * np.abs(plain.displacement).max()


def test_a_loops_operator_asks_each_solve_and_factors_once():
    """simcase.LinearElastic3D, the operator of a thermo-structural run and of a coupled loop: each solve asked; the
    factorization made at the first answer serves the later solves, whose results are those of a lone solve."""
    plate, held = _box(0.2, 60, 3)
    asked = []
    operator = LinearElastic3D(plate, held, 2e11, 0.49, first_pause=(300, lambda n, t: asked.append(1) or True))
    first, _ = operator.solve(_warm(plate), 300.0, 1.2e-5)
    second, _ = operator.solve(2 * _warm(plate) - 300.0, 300.0, 1.2e-5)
    assert asked == [1, 1]
    assert dict(first.solver_path) == dict(second.solver_path) == {"preconditioner": "diagonal", "iterations": 300,
                                                                    "factorized": True}
    alone, _ = solve_linear_elastic3d(plate, held, 2e11, 0.49, temperature=2 * _warm(plate) - 300.0,
                                      stress_free_temperature=300.0, linear_expansion_coefficient=1.2e-5,
                                      first_pause=(300, lambda n, t: True))
    assert np.array_equal(second.displacement, alone.displacement)


def test_a_loops_operator_that_reuses_its_factorization_asks_once():
    """reuse_factorization, as the CAD loops build their operator: the factorization made at the first answer solves
    every later solve at once, unasked, with the bits of a lone solve that factors at the pause."""
    plate, held = _box(0.2, 60, 3)
    asked = []
    operator = LinearElastic3D(plate, held, 2e11, 0.49, first_pause=(300, lambda n, t: asked.append(1) or True),
                               reuse_factorization=True)
    first, _ = operator.solve(_warm(plate), 300.0, 1.2e-5)
    second, _ = operator.solve(2 * _warm(plate) - 300.0, 300.0, 1.2e-5)
    assert asked == [1]
    assert dict(first.solver_path) == {"preconditioner": "diagonal", "iterations": 300, "factorized": True}
    assert dict(second.solver_path) == {"preconditioner": None, "iterations": 0, "factorized": True}
    alone, _ = solve_linear_elastic3d(plate, held, 2e11, 0.49, temperature=2 * _warm(plate) - 300.0,
                                      stress_free_temperature=300.0, linear_expansion_coefficient=1.2e-5,
                                      first_pause=(300, lambda n, t: True))
    assert np.array_equal(second.displacement, alone.displacement)
