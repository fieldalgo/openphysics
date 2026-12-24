# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S8 (coupling with 3D flow results) and the S2a regression case of the 3D reacting-species verification.

S8: a flow result on another mesh is refused; a uniform Stokes3DResult and a uniform NavierStokes3DResult give the
same result as the constant velocity to 1e-12. The uniform flows prescribe u on the inlet x0 and leave the other faces
stress free (the exact solution has zero stress), with and without SUPG; their divergence term is reported (S4).

S2a (amendment 1 items 3-4) is judged in studies/species_transport3d_long_cases.py at n = 8, 16 and 24. The default
run keeps one regression check: n = 8, a miss <= 3.0% of 4 Nu_T = 11.910 (a regression bound set from the reviewer's
measurement of 2.5% at 8 cells per side; not the judgment). Before the run, the series velocity is checked against
the Chebyshev solve (N = 128) to 1e-10 at the cross-section's grid points. D is set from the inlet flux as the
engine integrates it (its face rule and the velocity's trace), checked against the P1 trace's exact integral. Nodes
on both the inlet and a wall take the wall's value 0.
"""
import numpy as np
import pytest

from galerkin import species_transport as st
from galerkin import species_transport3d as st3
from galerkin.mesh3d import box_mesh
from species_transport3d_cases import S2A_RATE, first_order, s2a_run, series_against_chebyshev

SPEED = 0.2


def _case(velocity, stabilization):
    mesh = box_mesh(1.0, 0.5, 0.5, 8, 4, 4)
    return st3.solve_species_transport_3d(
        mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=0.01)], reactions=[first_order(k=0.5)],
        advection_velocity=velocity, stabilization=stabilization,
        mass_transfer={"x0": {"A": st.MassTransfer(mass_transfer_coefficient=SPEED, bulk_concentration=1.0)}})


def _uniform_flow(kind):
    mesh = box_mesh(1.0, 0.5, 0.5, 8, 4, 4)
    if kind == "stokes":
        from galerkin.stokes3d import solve_stokes_3d
        return solve_stokes_3d(mesh, dynamic_viscosity=1.0, prescribed_velocity={"x0": (SPEED, 0.0, 0.0)})
    from galerkin.navier_stokes3d import solve_navier_stokes_3d
    return solve_navier_stokes_3d(mesh, dynamic_viscosity=1.0, mass_density=1.0,
                                  prescribed_velocity={"x0": (SPEED, 0.0, 0.0)})


@pytest.mark.filterwarnings("ignore::galerkin.species_transport.CellPecletWarning")
@pytest.mark.parametrize("kind", ["stokes", "navier-stokes"])
def test_s8_a_uniform_flow_result_equals_the_constant_velocity(kind, record_property):
    flow = _uniform_flow(kind)
    assert np.abs(flow.velocity - np.array([SPEED, 0.0, 0.0])).max() <= 1e-12 * SPEED
    for stabilization in ("none", "supg"):
        carried = _case(flow, stabilization)
        constant = _case((SPEED, 0.0, 0.0), stabilization)
        a, b = carried.concentration["A"], constant.concentration["A"]
        difference = float(np.abs(a - b).max() / np.abs(b).max())
        record_property(f"difference_{stabilization}", difference)
        record_property(f"divergence_term_{stabilization}", carried.balance["A"]["divergence_term"])
        assert difference <= 1e-12, difference


def test_s8_a_flow_result_on_another_mesh_is_refused():
    from galerkin.stokes3d import solve_stokes_3d
    flow = solve_stokes_3d(box_mesh(1.0, 0.5, 0.5, 4, 2, 2), dynamic_viscosity=1.0,
                           prescribed_velocity={"x0": (SPEED, 0.0, 0.0)})
    with pytest.raises(ValueError, match="the flow result is on another mesh"):
        _case(flow, "none")


def test_s2a_regression_at_eight_cells_per_side(record_property):
    assert series_against_chebyshev(8) <= 1e-10
    rate, info = s2a_run(8)
    miss = abs(rate - S2A_RATE) / S2A_RATE
    assert info["flux"] == pytest.approx(info["exact_p1_flux"], rel=1e-12)    # the engine's rule is exact for P1
    assert any(issubclass(w.category, st.CellPecletWarning) for w in info["warnings"])
    record_property("rate", rate)
    record_property("miss", miss)
    print(f"\nS2a n = 8 (regression): rate {rate:.4f}, miss {miss:.3%}, series terms to n = {info['terms']}")
    assert miss <= 0.03, miss
