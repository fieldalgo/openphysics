# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S1 of the flow residual-scale registration, transient 3D Navier-Stokes with gmres: the channel start-up K of
test_transient_navier_stokes3d_gmres with rho, mu and the tractions times k (the same physics in another mass
unit). No refusal; velocity and pressure / k within 1e-9 of k = 1 (gmres) and within the existing promise 1e-8 of
the direct solve at the same k; the direct solve within 1e-12 of its k = 1 run with the same Newton solves.

Before the change: k = 1e-4 gave u 3.1e-7 (promise 1e-8). k = 1e-7 was refused before and after the residual-scale
change: GMRES stalled at a relative residual that grows as 1/k (2.0e-9 to 2.4e-9 at k = 1e-7), because the linear
solve's one relative 2-norm over momentum and continuity rows was filled by the continuity rows. Met by amendment 3
(the continuity rows scaled by max|F| / max|B| in GMRES, galerkin._navier_stokes3d_krylov): k = 1e-7 now takes the
same GMRES iterations as k = 1e-4 and is within 1.3e-12 of k = 1.
The bounds 1e-12 and 1e-9 were set after a prototype was seen.
"""
import pytest

import flow_scaling_cases as fc

pytest.importorskip("pyamg")

# Each test or its module reference takes more than 30 s alone (single thread): slow list.
pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def references():
    return {solver: fc.channel_k(1.0, solver) for solver in ("direct", "gmres")}


@pytest.mark.parametrize("k", fc.MASS_UNITS[1:], ids=str)
def test_s1_transient3d_gmres_does_not_depend_on_the_mass_unit(references, k, record_property):
    direct, gmres = fc.channel_k(k, "direct"), fc.channel_k(k, "gmres")
    unit = (1.0, 1.0, 1.0)
    d_direct = fc.differences(direct, references["direct"], unit, unit, pressure_unit=(k, 1.0))
    d_gmres = fc.differences(gmres, references["gmres"], unit, unit, pressure_unit=(k, 1.0))
    d_promise = fc.differences(gmres, direct, unit, unit, pressure_unit=(1.0, 1.0))
    record_property("iterations", [references["direct"].iteration_count, direct.iteration_count,
                                   references["gmres"].iteration_count, gmres.iteration_count])
    record_property("differences", {"direct": d_direct, "gmres": d_gmres, "gmres_vs_direct": d_promise})
    print(k, direct.iteration_count, gmres.iteration_count, d_direct, d_gmres, d_promise)
    assert direct.iteration_count == references["direct"].iteration_count
    assert max(d_direct) <= fc.DIRECT
    assert max(d_gmres) <= fc.GMRES and max(d_promise) <= fc.PROMISE["transient"]
    assert max(direct.newton_residuals) <= 1e-10 and max(gmres.newton_residuals) <= 1e-10

