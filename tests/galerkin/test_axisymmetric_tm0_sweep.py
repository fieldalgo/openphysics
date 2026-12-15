# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.axisymmetric_tm0.sweep_axisymmetric_tm0: the reduced-model TM0 frequency sweep.

The reference is the public per-frequency solver on the same mesh and frequencies. The registered cases
(level 2, 401 frequencies) are judged in the research study; these tests use level 1 and 41 frequencies with
the same thresholds. The timing row runs only with OPENPHYSICS_SWEEP_FULL=1.
"""
import os
import resource
import time

import numpy as np
import pytest

import test_axisymmetric_tm0_solver as tm
from galerkin.axisymmetric_tm0 import AxisymmetricTM0SweepResult, solve_axisymmetric_tm0, sweep_axisymmetric_tm0

MM = tm.MM


def _slab(r, z):
    return "slab" if 3.5*MM < z < 6.5*MM else "air"


CASES = {
    "coax_slab": (lambda: tm._line(1, (0, 3.5*MM, 6.5*MM, tm.LENGTH), _slab),
                  dict(ports=("p1", "p2"), relative_permittivity={"air": 1.0, "slab": 4.0}), (1e9, 80e9), True),
    "coax_conducting": (lambda: tm._line(1, (0, 3.5*MM, 6.5*MM, tm.LENGTH), _slab),
                        dict(ports=("p1", "p2"), relative_permittivity={"air": 1.0, "slab": 4.0},
                             electrical_conductivity={"air": 0.0, "slab": 0.5}), (1e9, 80e9), False),
    "via_radial": (lambda: tm._via_mesh(1, radial=True), dict(ports=("p1", "rim"), relative_permittivity=4.0),
                   (1e9, 40e9), True),
    "open_flange": (lambda: tm._flange_mesh(1), dict(ports=("port",), open_boundary="sky"), (10e9, 120e9), False),
}


@pytest.mark.parametrize("name", list(CASES))
def test_sweep_matches_the_direct_solver_and_is_symmetric_and_passive(name):
    make, kw, band, lossless = CASES[name]
    mesh = make()
    grid = np.linspace(*band, 41)
    sweep = sweep_axisymmetric_tm0(mesh, frequency=grid, **kw)
    assert isinstance(sweep, AxisymmetricTM0SweepResult) and sweep.converged
    s = sweep.scattering_parameter
    direct = solve_axisymmetric_tm0(mesh, frequency=grid, **kw).scattering_parameter
    print(f"{name}: samples {len(sweep.sample_frequency)}, basis {sweep.basis_size}, max |dS| {np.max(abs(s - direct)):.2e}")
    assert np.max(abs(s - direct)) <= 1e-6                                       # N1
    assert np.max(abs(s - s.transpose(0, 2, 1))) <= 1e-10                        # N2
    assert max(np.linalg.svd(x, compute_uv=False).max() for x in s) <= 1 + 1e-8  # N3 passivity
    if lossless:
        assert np.max(abs(1 - np.sum(abs(s)**2, axis=1))) <= 1e-8               # N3 power


def test_reference_impedance_evaluate_and_read_only():
    mesh = tm._line(1, (0, 3.5*MM, 6.5*MM, tm.LENGTH), _slab)
    kw = dict(ports=("p1", "p2"), relative_permittivity={"air": 1.0, "slab": 4.0}, reference_impedance={"p1": 50.0})
    grid = np.linspace(1e9, 80e9, 41)
    sweep = sweep_axisymmetric_tm0(mesh, frequency=grid, **kw)
    between = [3.3e9, 47.7e9]
    direct = solve_axisymmetric_tm0(mesh, frequency=between, **kw).scattering_parameter
    assert np.max(abs(sweep.evaluate(frequency=between) - direct)) <= 1e-6
    np.testing.assert_array_equal(sweep.evaluate(frequency=grid), sweep.scattering_parameter)
    for name in ("frequency", "scattering_parameter", "relative_residual", "sample_frequency", "greedy_residuals"):
        assert not getattr(sweep, name).flags.writeable
    with pytest.raises(ValueError):
        sweep.evaluate(frequency=81e9)
    limited = sweep_axisymmetric_tm0(mesh, frequency=grid, iteration_limit=3, **kw)
    assert len(limited.sample_frequency) == 3 and not limited.converged


@pytest.mark.parametrize("change", ["two", "decreasing", "tolerance", "tolerance_text", "limit", "limit_float",
                                    "cutoff"])
def test_bad_sweep_inputs_are_refused(change):
    mesh = tm._line(0)
    kw = dict(frequency=np.linspace(1e9, 30e9, 5), ports=("p1", "p2"))
    error = ValueError
    if change == "two":
        kw["frequency"] = [1e9, 2e9]
    elif change == "decreasing":
        kw["frequency"] = [3e9, 2e9, 1e9]
    elif change == "tolerance":
        kw["relative_tolerance"] = -1.0
    elif change == "tolerance_text":
        kw["relative_tolerance"], error = "1e-8", TypeError
    elif change == "limit":
        kw["iteration_limit"] = 2
    elif change == "limit_float":
        kw["iteration_limit"], error = 5.0, TypeError
    else:
        kw["frequency"] = np.linspace(1e9, 600e9, 5)                  # above the coax TM01 cutoff
    with pytest.raises(error):
        sweep_axisymmetric_tm0(mesh, **kw)


if os.environ.get("OPENPHYSICS_SWEEP_FULL") == "1":
    def test_sweep_time_against_the_direct_solver_open_flange_level3():
        """N9 (registered): Q, the open flange at level 3, 401 frequencies; time ratio >= 5; RSS reported."""
        mesh = tm._flange_mesh(3)
        kw = dict(ports=("port",), open_boundary="sky")
        grid = np.linspace(10e9, 120e9, 401)
        start = time.perf_counter()
        sweep = sweep_axisymmetric_tm0(mesh, frequency=grid, **kw)
        reduced = time.perf_counter() - start
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        start = time.perf_counter()
        direct = solve_axisymmetric_tm0(mesh, frequency=grid, **kw).scattering_parameter
        full = time.perf_counter() - start
        print(f"reduced {reduced:.1f} s, direct {full:.1f} s, ratio {full/reduced:.1f}, "
              f"max |dS| {np.max(abs(sweep.scattering_parameter - direct)):.2e}, peak RSS after reduced {rss//1024} MiB")
        assert full/reduced >= 5
