# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Published-value benchmarks (NAFEMS LE1, LE10, Schaefer-Turek 2D-1) and one measured case.

The criteria were registered before any of these values was computed; the CI subsets below are
the registered ones. A registered criterion that was judged not met is printed, not asserted;
docs/packages/galerkin/public_benchmarks.md gives every verdict with its numbers.
"""
import numpy as np
import pytest

import published_benchmark_cases as cases

# Judgement-run verdicts (docs/packages/galerkin/public_benchmarks.md); True = asserted here,
# False = registered and not met: printed only. LE1-b is judged on n = 64 and has no CI subset.
MET = {
    'LE1-a': True, 'LE1-b': True, 'LE1-c': True,
    'LE10-a': True, 'LE10-b': False, 'LE10-c': False,
    'ST1-a': True, 'ST1-b': True, 'ST1-c': True, 'ST1-d': True,
    'M-a': True, 'M-b': True,
}


def check(name, ok, detail):
    print(f"{name}: {'met' if ok else 'not met'} ({detail})")
    if MET[name]:
        assert ok, f"{name} registered and met at judgement, now fails: {detail}"


@pytest.mark.slow
def test_nafems_le1_sigma_yy_at_d():
    values = [cases.le1_solve(n)[0][1] for n in (8, 16, 32)]
    err = [v - cases.LE1_SIGMA_YY_D for v in values]
    order = cases.orders(err)[-1]
    check('LE1-a', abs(err[-1]) <= 0.01*cases.LE1_SIGMA_YY_D, f"n=32 {values[-1]/1e6:.4f} MPa")
    check('LE1-c', order >= 1.5, f"order 16->32 {order:.2f}")


@pytest.mark.slow
def test_nafems_le10_sigma_yy_at_d():
    values = [cases.le10_solve(n)[0] for n in (2, 4, 8)]
    ext, p = cases.richardson(*values)
    ref = cases.LE10_SIGMA_YY_D
    check('LE10-a', abs(values[-1] - ref) <= 0.02*abs(ref), f"n=8 {values[-1]/1e6:.4f} MPa")
    check('LE10-b', ext is not None and abs(ext - ref) <= 0.01*abs(ref),
          f"extrapolated {ext and ext/1e6} MPa, p {p:.2f}")
    check('LE10-c', abs(values[2] - values[1]) <= 0.6*abs(values[1] - values[0]),
          f"differences {abs(values[1] - values[0])/1e6:.4f}, {abs(values[2] - values[1])/1e6:.4f} MPa")


@pytest.mark.slow
def test_schaefer_turek_2d1_drag_lift_pressure_difference():
    rows = [cases.st_solve(m) for m in (8, 16, 32)]
    last = rows[-1]
    drag_err = [r['drag'] - cases.ST_DRAG for r in rows]
    order = cases.orders(drag_err)[-1]
    check('ST1-a', abs(drag_err[-1]) <= 5e-3*cases.ST_DRAG, f"m=32 C_D {last['drag']:.6f}")
    check('ST1-b', abs(last['lift'] - cases.ST_LIFT) <= 1e-3, f"m=32 C_L {last['lift']:.6f}")
    check('ST1-c', abs(last['dp'] - cases.ST_DP) <= 5e-3*cases.ST_DP, f"m=32 dp {last['dp']:.6f}")
    check('ST1-d', order >= 1.5, f"C_D order 16->32 {order:.2f}")


@pytest.mark.slow
def test_measured_warpage_of_copper_on_silicon_strip():
    slopes = [cases.strip_solve(k)[0] for k in (1, 2, 4)]
    check('M-a', abs(slopes[2] - slopes[1]) <= 5e-3*slopes[2], f"k=2 {slopes[1]*1e6:.4f}, k=4 {slopes[2]*1e6:.4f} um/K")
    check('M-b', abs(slopes[2] - cases.WARPAGE_MEASURED) <= 0.10*cases.WARPAGE_MEASURED,
          f"model {slopes[2]*1e6:.4f} um/K against measured 0.700")


def test_meshes_follow_the_published_geometry():
    """Every boundary node lies on its curve; D, a1 and a2 are vertices."""
    mesh, _, _, d = cases.le1_mesh(4)
    assert np.allclose(mesh.nodes[d], (2.0, 0.0))
    for tag, (a, b) in (('inner', cases.INNER), ('outer', cases.OUTER)):
        x, y = mesh.nodes[mesh.boundary[tag]].T
        assert np.allclose((x/a)**2 + (y/b)**2, 1.0, atol=1e-14)
    flow, front, rear = cases.st_mesh(8)
    assert np.allclose(flow.nodes[front], (0.15, 0.2)) and np.allclose(flow.nodes[rear], (0.25, 0.2))
    r = np.hypot(*(flow.nodes[flow.boundary['cylinder']] - cases.ST_CENTER).T)
    assert np.allclose(r, cases.ST_RADIUS, atol=1e-15)
    assert np.all(flow.areas() > 0)
    linear, sets, d = cases.le10_mesh(2)
    assert np.allclose(linear.nodes[d], (2.0, 0.0, 0.6))
    assert np.allclose(linear.nodes[sets['midline'], 2], 0.3)
