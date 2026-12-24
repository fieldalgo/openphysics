# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.compressible_flow: a computed inviscid flow that holds gas its initial state and inflows cannot make is refused
(docs/packages/galerkin/compressible_flow.md, "A flow that has broken up")."""
import warnings
from types import SimpleNamespace

import numpy as np
import pytest

import compressible_cases as cc
import galerkin.compressible_flow as cf
from galerkin.mesh import rectangle_mesh


def limits(inflow=None, pressure=(1.0, 1.0)):
    """(the judge, the given state) of 800 cells of equal area with gas at rest, density 1 and ``pressure`` left and right."""
    p = np.repeat(pressure, 400).astype(float)
    geo = SimpleNamespace(area=np.full(800, 1.0 / 800), centroid=np.zeros((800, 2)))
    boundary = SimpleNamespace(groups=[(None, inflow, "left")] if inflow else [], outflow_backflow_by_tag={})
    U = np.stack([np.ones(800), np.zeros(800), np.zeros(800), p / 0.4], axis=1)
    return cf._Limits(geo, boundary, cc.UNIT_GAS, U), U


def test_the_entropy_of_the_gas_may_not_fall_and_a_few_cells_do_not_count():
    judge, U = limits()
    judge.refuse(U, 0.0)
    cold = U.copy()
    cold[:8, 3] *= 0.19                                           # 1 % of the mass below a fifth of the given entropy
    with pytest.raises(cf.CompressibleFlowCollapseError, match="entropy.*down to 0.19 of the lowest.*8 of the 800 cells") as found:
        judge.refuse(cold, 2.0)
    assert (found.value.time, found.value.since, found.value.quantity) == (2.0, 2.0, "entropy")
    cold = U.copy()
    cold[:8, 3] *= 0.21
    judge.refuse(cold, 3.0)
    thin = U.copy()
    thin[0] *= 1e-2                                               # one almost empty cell: 1.25e-5 of the mass
    thin[0, 3] *= 1e-5
    judge.refuse(thin, 4.0)


def test_the_total_enthalpy_is_judged_only_where_the_given_pressures_are_close():
    judge, U = limits()
    hot = U.copy()
    hot[:8, 3] *= 3.1
    judge.broken(hot, 1.0)
    with pytest.raises(cf.CompressibleFlowCollapseError, match=r"total enthalpy.*3\.1 times.*began at t = 1 s") as found:
        judge.refuse(hot, 2.0)
    assert found.value.since == 1.0 and found.value.quantity == "total enthalpy"
    judge, U = limits()
    warm = U.copy()
    warm[:12, 3] *= 2.1                                           # 1.5 % of the mass above twice the given: broken up and calmed down
    with pytest.raises(cf.CompressibleFlowCollapseError, match="12 of the 800 cells"):
        judge.refuse(warm, 1.0)
    warm[7:, 3] = U[7:, 3]                                        # 0.9 %: next to a pulse
    judge.refuse(warm, 1.0)
    judge, U = limits(pressure=(5.0, 1.0))                        # a strong tube: its waves do raise the total enthalpy
    hot = U.copy()
    hot[:8, 3] *= 20.0
    judge.refuse(hot, 1.0)


def test_an_inlet_whose_entropy_follows_the_pressure_inside_is_not_judged():
    inlet = cf.SubsonicVelocityInflow(prescribed_velocity=(0.1, 0.0), prescribed_temperature=1.0)
    assert not limits(inlet)[0].known
    assert limits(cf.SubsonicInflow(total_pressure=1.1, total_temperature=1.0, flow_direction=(1.0, 0.0)))[0].known


def test_a_strong_blast_against_walls_is_returned():
    mesh = rectangle_mesh(1.0, 1.0, 24, 24)
    x, y = mesh.nodes[mesh.triangles].mean(axis=1).T
    walls = {side: cf.SlipWall() for side in ("left", "right", "bottom", "top")}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = cf.solve_compressible_flow_2d(
            mesh, gas=cc.UNIT_GAS, initial_mass_density=1.0, initial_velocity=(0.0, 0.0),
            initial_pressure=np.where(np.hypot(x - 0.4, y - 0.4) < 0.15, 200.0, 1.0), boundary_conditions=walls, end_time=0.1)
    assert result.pressure[-1].max() > 5.0


@pytest.mark.parametrize("density, mach", [(0.1, 5.0), (0.2, 5.0), (0.05, 3.0)])
def test_a_stream_that_pushes_a_lighter_gas_ahead_is_returned(density, mach):
    """Equal pressures, but the stream's rho u^2 is 13 to 35 times larger: it works on the light gas like a piston and raises its
    total enthalpy rightly (found in review, against a 1D solve)."""
    mesh = rectangle_mesh(1.0, 0.05, 60, 3)
    stream = cf.SupersonicInflow(mass_density=1.0, prescribed_velocity=(mach * 1.4 ** 0.5, 0.0), pressure=1.0)
    walls = {side: cf.SlipWall() for side in ("right", "bottom", "top")}
    result = cf.solve_compressible_flow_2d(mesh, gas=cc.UNIT_GAS, initial_mass_density=density, initial_velocity=(0.0, 0.0),
                                           initial_pressure=1.0, boundary_conditions={"left": stream, **walls},
                                           end_time=0.4 / mach)
    assert result.density[-1].max() > 1.0
