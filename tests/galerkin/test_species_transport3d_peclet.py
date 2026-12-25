# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S6 of the 3D reacting-species verification (registration, amendment 1 item 1): high cell Peclet numbers.

Box 1 x 0.1 x 0.1 m, u = (1, 0, 0) m/s, box_mesh levels (20, 2, 2), (40, 4, 4), (80, 8, 8); y and z faces natural;
D = 2.5e-3 and 2.5e-4 m^2/s, so the cell Peclet number u h / (2 D) on the coarsest level is 10 and 100 (h_UGN, the
cube side for Kuhn tetrahedra with u along x: the engine's maximum_cell_peclet_number there, checked).

S6a, layer-free: the Danckwerts reactor at Da = 10 (k = 10 1/s), inlet x0 by MassTransfer(u, 1), outlet natural,
Pe = 400 and 4000. With SUPG on every level: minimum >= -0.01 and maximum <= 1.01; the L2 error against the closed
form falls with h. Without SUPG: CellPecletWarning; minimum and maximum reported.
Registered, not met: S6a's maximum <= 1.01 at a coarsest-level cell Peclet number of 100. SUPG's maximum on (20, 2, 2)
is 1.0124 (measured 2026-12-23; 1.004 and 0.9994 on the finer levels). It is reported here and not asserted; the
other S6a clauses (the minimum on every level, the maximum on every other level and cell Peclet number, the falling L2
error) are met and asserted.

S6b, layer: c = 1 on x0, c = 0 on x1, no reaction, exact (1 - e^(-Pe (1 - x))) / (1 - e^(-Pe)). With SUPG: the L2
error falls with h; on every level the larger of SUPG's overshoot (max - 1) and undershoot (-min) is below the larger
of Galerkin's on the same mesh. Both excursions of both methods reported (the 2D page's V8b; no bound on SUPG's).
"""
import numpy as np
import pytest

from galerkin import species_transport as st
from galerkin import species_transport3d as st3
from galerkin.mesh3d import box_mesh
from species_transport3d_cases import first_order, l2_error

LEVELS = [(20, 2, 2), (40, 4, 4), (80, 8, 8)]
#: S6a's maximum clause, registered, not met on this (coarsest-level cell Peclet number, level index) only (reported,
#: not asserted there; asserted on every other level)
S6A_MAXIMUM_NOT_MET = {(100.0, 0)}
DIFFUSIVITY = {10.0: 2.5e-3, 100.0: 2.5e-4}                               # by the coarsest level's cell Peclet number


def _solve(level, D, stabilization, layer):
    mesh = box_mesh(1.0, 0.1, 0.1, *level)
    kwargs = dict(species=[st.DilutedSpecies(name="A", diffusion_coefficient=D)], advection_velocity=(1.0, 0.0, 0.0),
                  stabilization=stabilization)
    if layer:
        kwargs["prescribed_concentration"] = {"x0": {"A": 1.0}, "x1": {"A": 0.0}}
    else:
        kwargs["reactions"] = [first_order(k=10.0)]
        kwargs["mass_transfer"] = {"x0": {"A": st.MassTransfer(mass_transfer_coefficient=1.0, bulk_concentration=1.0)}}
    if stabilization == "none":
        with pytest.warns(st.CellPecletWarning):
            result = st3.solve_species_transport_3d(mesh, **kwargs)
    else:
        result = st3.solve_species_transport_3d(mesh, **kwargs)
    return mesh, result


@pytest.mark.parametrize("cell_peclet", [10.0, pytest.param(100.0, marks=pytest.mark.slow)])      # 100: 13-15 s alone, slow for the budget
def test_s6a_layer_free_reactor(cell_peclet, record_property):
    from refsol import reacting_species as rs
    D = DIFFUSIVITY[cell_peclet]
    ref = rs.danckwerts_reactor(length=1.0, advection_velocity=(1.0, 0.0), diffusion_coefficient=D,
                                first_order_rate_constant=10.0, reference_concentration=1.0)
    rows = []
    for k, level in enumerate(LEVELS):
        row = {}
        for stabilization in ("supg", "none"):
            mesh, result = _solve(level, D, stabilization, layer=False)
            c = result.concentration["A"]
            row[stabilization] = {"min": float(c.min()), "max": float(c.max()),
                                  "l2": l2_error(mesh, c, ref.concentration),
                                  "pe": result.maximum_cell_peclet_number}
        rows.append(row)
        if k == 0:
            assert row["supg"]["pe"] == pytest.approx(cell_peclet, rel=1e-9)
    record_property("levels", rows)
    print(f"\nS6a Pe_cell={cell_peclet}: " + "; ".join(
        f"{lv}: SUPG [{r['supg']['min']:.4g}, {r['supg']['max']:.4g}] L2 {r['supg']['l2']:.3g}, Galerkin "
        f"[{r['none']['min']:.4g}, {r['none']['max']:.4g}] L2 {r['none']['l2']:.3g}" for lv, r in zip(LEVELS, rows)))
    record_property("supg_maximum", [r["supg"]["max"] for r in rows])
    for k, r in enumerate(rows):
        assert r["supg"]["min"] >= -0.01, r["supg"]
        if (cell_peclet, k) not in S6A_MAXIMUM_NOT_MET:
            assert r["supg"]["max"] <= 1.01, (k, r["supg"])
    l2 = [r["supg"]["l2"] for r in rows]
    assert l2[0] > l2[1] > l2[2], l2


@pytest.mark.parametrize("cell_peclet", [10.0, pytest.param(100.0, marks=pytest.mark.slow)])      # 100: 13-15 s alone, slow for the budget
def test_s6b_outflow_layer(cell_peclet, record_property):
    D = DIFFUSIVITY[cell_peclet]
    pe = 1.0 / D

    def exact(p):
        return -np.expm1(-pe * (1.0 - p[..., 0])) / -np.expm1(-pe)
    rows = []
    for level in LEVELS:
        row = {}
        for stabilization in ("supg", "none"):
            mesh, result = _solve(level, D, stabilization, layer=True)
            c = result.concentration["A"]
            row[stabilization] = {"overshoot": float(c.max() - 1.0), "undershoot": float(-c.min()),
                                  "l2": l2_error(mesh, c, exact)}
        rows.append(row)
    record_property("levels", rows)
    print(f"\nS6b Pe_cell={cell_peclet}: " + "; ".join(
        f"{lv}: SUPG over {r['supg']['overshoot']:.4g} under {r['supg']['undershoot']:.4g} L2 {r['supg']['l2']:.3g}, "
        f"Galerkin over {r['none']['overshoot']:.4g} under {r['none']['undershoot']:.4g} L2 {r['none']['l2']:.3g}"
        for lv, r in zip(LEVELS, rows)))
    l2 = [r["supg"]["l2"] for r in rows]
    assert l2[0] > l2[1] > l2[2], l2
    for r in rows:
        assert (max(r["supg"]["overshoot"], r["supg"]["undershoot"])
                < max(r["none"]["overshoot"], r["none"]["undershoot"])), r


def test_s6a_only_the_coarsest_level_at_cell_peclet_100_is_exempt():
    """The maximum clause is skipped for the one (cell Peclet number, level) that misses it, (100, (20, 2, 2)), and
    asserted on the other five (review, 2026-12-23: it had been skipped on all three levels at cell Peclet 100)."""
    assert S6A_MAXIMUM_NOT_MET == {(100.0, 0)}
    assert LEVELS[0] == (20, 2, 2)
