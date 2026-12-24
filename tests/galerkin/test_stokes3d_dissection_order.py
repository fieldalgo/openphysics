"""3D Stokes direct solve in the nested-dissection order (stokes3d.DISSECTION_ABOVE).

At and above the threshold the saddle system is factored in _stokes3d_common.dissection_order: velocity by
position, pressures last, the gauge multiplier last, no pivoting. Its solution must be within 1e-10 of the COLAMD
solve. Below the threshold, and whenever the dissection factor raises or its solution fails the residual check,
the solve is today's COLAMD solve, bit for bit. The factor notes name the order used.
"""

import numpy as np
import pytest

import galerkin.stokes3d as stokes3d
import test_stokes3d as cases
from galerkin.factorizations import record_factorizations
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

FACES = ("x0", "x1", "y0", "y1", "z0", "z1")


def _poiseuille():
    mesh = QuadraticMesh3D.from_mesh(box_mesh(1.0, 1.0, 1.0, 3, 3, 3))

    def velocity(points):
        z = points[:, 2]
        return np.column_stack([z * (1 - z) / 2, 0 * z, 0 * z])

    def traction_x0(points):
        z = points[:, 2]
        return np.column_stack([np.ones(len(z)), 0 * z, -(1 - 2 * z) / 2])

    def traction_x1(points):
        z = points[:, 2]
        return np.column_stack([0 * z, 0 * z, (1 - 2 * z) / 2])
    return mesh, dict(prescribed_velocity={"z0": velocity, "z1": velocity, "y0": (None, 0.0, None),
                                           "y1": (None, 0.0, None)}, traction={"x0": traction_x0, "x1": traction_x1})


def _cavity():
    mesh = QuadraticMesh3D.from_mesh(cases.split_locked(box_mesh(1.0, 1.0, 1.0, 3, 3, 3), FACES))

    def lid(points):
        p = np.asarray(points)
        return np.column_stack([16 * p[:, 0] * (1 - p[:, 0]) * p[:, 2] * (1 - p[:, 2]), 0 * p[:, 0], 0 * p[:, 0]])
    return mesh, dict(prescribed_velocity={t: (lid if t == "y1" else (0.0, 0.0, 0.0)) for t in FACES})


def _solve(case, threshold, monkeypatch):
    monkeypatch.setattr(stokes3d, "DISSECTION_ABOVE", threshold)
    mesh, bc = case()
    with record_factorizations() as notes:
        result = stokes3d.solve_stokes_3d(mesh, dynamic_viscosity=1.0, solver="direct", **bc)
    return result, [n.get("ordering") for n in notes]


def _same_bits(a, b):
    return a.velocity.tobytes() == b.velocity.tobytes() and a.pressure.tobytes() == b.pressure.tobytes()


@pytest.mark.parametrize("case", [_poiseuille, _cavity], ids=["pressure_given", "enclosed_gauge"])
def test_dissection_order_matches_colamd(case, monkeypatch):
    today, today_orders = _solve(case, 10 ** 9, monkeypatch)
    dissected, orders = _solve(case, 0, monkeypatch)
    assert today_orders == ["COLAMD"] and orders == ["dissection"]
    for name in ("velocity", "pressure"):
        a, b = getattr(today, name), getattr(dissected, name)
        assert np.max(np.abs(a - b)) <= 1e-10 * np.max(np.abs(a)), name


def test_below_the_threshold_is_todays_solve(monkeypatch):
    mesh, bc = _poiseuille()
    with record_factorizations() as notes:
        stokes3d.solve_stokes_3d(mesh, dynamic_viscosity=1.0, solver="direct", **bc)
    assert [n.get("ordering") for n in notes] == ["COLAMD"]          # the small case is below the default


def test_a_failing_dissection_factor_falls_back_bit_for_bit(monkeypatch):
    today, _ = _solve(_cavity, 10 ** 9, monkeypatch)
    real = stokes3d.splu

    def failing(matrix, *args, **kwargs):
        if kwargs.get("permc_spec") == "NATURAL":
            raise RuntimeError("Factor is exactly singular")
        return real(matrix, *args, **kwargs)

    monkeypatch.setattr(stokes3d, "splu", failing)
    with pytest.warns(RuntimeWarning, match="nested-dissection factor"):
        fallback, orders = _solve(_cavity, 0, monkeypatch)
    assert orders == ["COLAMD"] and _same_bits(today, fallback)


def test_a_rejected_dissection_solution_falls_back_bit_for_bit(monkeypatch):
    today, _ = _solve(_cavity, 10 ** 9, monkeypatch)
    real = stokes3d.unresolved
    calls = []

    def reject_first(*args, **kwargs):
        calls.append(1)
        return "pressure" if len(calls) == 1 else real(*args, **kwargs)

    monkeypatch.setattr(stokes3d, "unresolved", reject_first)
    with pytest.warns(RuntimeWarning, match="residual check"):
        fallback, orders = _solve(_cavity, 0, monkeypatch)
    assert orders == ["dissection", "COLAMD"] and _same_bits(today, fallback)
