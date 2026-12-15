# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D steady Navier-Stokes with solver="gmres": the pressure-mass Schur complement on the Reynolds-number ladder of
test_navier_stokes3d_krylov_reynolds.py (K4 a).

Registered before any code or result (docs/packages/galerkin/navier_stokes3d.md): at Re 100 the LSC mean GMRES
iterations must be at most half those of the pressure-mass approximation. Registered, not met (first run,
2026-12-15): 69.8 (LSC, measured by the K3 row) against 65.3 (pressure mass). This row records the pressure-mass
ladder without asserting the gate.
"""
import pytest

from test_navier_stokes3d_krylov_reynolds import _ladder

pytest.importorskip("pyamg")


def test_k4a_pressure_mass_ladder_reported(record_property):
    mass = _ladder("pressure_mass")
    record_property("k4a_pressure_mass", mass)
    assert 100.0 in mass and "mean" in mass[100.0], mass          # the ladder reached Re 100
    lsc = _ladder("lsc", (1.0, 10.0, 50.0, 100.0))
    assert lsc[100.0]["mean"] <= 0.5*mass[100.0]["mean"], (lsc, mass)   # as registered; fails (not for landing)
