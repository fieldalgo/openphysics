# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S1 of the flow residual-scale registration, transient 3D Navier-Stokes with gmres: the channel start-up K of
test_transient_navier_stokes3d_gmres with rho, mu and the tractions times k (the same physics in another mass
unit). No refusal; velocity and pressure / k within 1e-9 of k = 1 (gmres) and within the existing promise 1e-8 of
the direct solve at the same k; the direct solve within 1e-12 of its k = 1 run with the same Newton solves.

Before the change: k = 1e-4 gave u 3.1e-7 (promise 1e-8). k = 1e-7: registered, not met. The solve is refused
before and after the change: GMRES stalls at a relative residual that grows as 1/k (after: 1.1e-11, 1.0e-10,
3.5e-10, 2.0e-9 to 2.4e-9 at k = 1e-5, 1e-6, 3e-7, 1e-7; before: 6.5e-12 ... 9.0e-10), above its target.
Correction (2026-12-22): the registration attributed the refusal to the forcing following the understated
residual; the stall is there with the fix too. Cause measured with a scratch test: the linear solve's one relative
2-norm over momentum and continuity rows; with the continuity rows scaled by k in that norm, k = 1e-5 and 1e-7
converge in the reference's 14 Newton solves. The GMRES stopping norm is outside this registration. The test asserts
the named refusal, not the stall level, so a later change shows.
The bounds 1e-12 and 1e-9 were set after a prototype was seen.
"""
import pytest

import flow_scaling_cases as fc

pytest.importorskip("pyamg")


@pytest.fixture(scope="module")
def references():
    return {solver: fc.channel_k(1.0, solver) for solver in ("direct", "gmres")}


@pytest.mark.parametrize("k", [k for k in fc.MASS_UNITS[1:] if k != 1e-7], ids=str)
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


def test_s1_transient3d_gmres_mass_unit_1e_minus_7_registered_not_met(references, record_property):
    from galerkin.transient_navier_stokes3d import TransientNavierStokes3DConvergenceError
    direct = fc.channel_k(1e-7, "direct")
    d_direct = fc.differences(direct, references["direct"], (1.0, 1.0, 1.0), (1.0, 1.0, 1.0), pressure_unit=(1e-7, 1.0))
    record_property("direct_differences", d_direct)
    assert direct.iteration_count == references["direct"].iteration_count and max(d_direct) <= fc.DIRECT
    with pytest.raises(TransientNavierStokes3DConvergenceError, match="GMRES reached") as info:
        fc.channel_k(1e-7, "gmres")
    record_property("registered_not_met", str(info.value))
    print("registered, not met:", info.value)
