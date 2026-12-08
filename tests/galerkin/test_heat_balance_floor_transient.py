# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The rounding floor of the transient 2D and radiating 3D heat balances scales with the products their residuals form.

Registered 2026-12-07 before the code. The residual multiplies the stiffness by each component's centered temperature,
so the floor's nodal scale uses |K| |centered(T)|, not |K| times the increment from the solve's offset. The case: a
1 cm square (2 x 2 cells), k = 1e6 W/(m K), rho c = 1e5 J/(m^3 K), emissivity 0.9 on every edge, cooling from 1000 K
for 20 s toward an ambient of 1e-12 K or 300 K, in 100 and 400 steps. With the increment from the offset the floor was
1252 times 1e-10 of the throughput, so an imbalance of 1e-8 of the throughput passed. Now:
- G1: every step's floor share 4 eps sum(scale) / (1e-10 throughput) is below 1;
- G2: 1e-8 of the throughput added to the imbalance of the step with the largest share is refused.

The radiating 3D transient balance had the same overstatement: its scale used the conduction times the interval's
increment, while the residual multiplies the centered temperature. The case: a 1 cm cube (box_mesh 2 x 2 x 2),
k = 1e8 W/(m K), rho c = 1e5, emissivity 0.9 on every face, from 600 K in 6 s steps toward the ambient of the lumped
history T = 600 + 150 sin(2 pi t / 600) K. Its Newton iteration stops at the third interval (the documented
floating-point limit: the spacing of T times the conductance exceeds the 1e-8 acceptance); the two balances before
that had a floor of 450 times 1e-10 of the throughput and accepted an injected 1e-8. Now both shares are below 1 and
the injection is refused.
"""
import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

import galerkin._radiation3d as radiation3d
import galerkin.transient_heat as transient_heat
from galerkin import box_mesh
from galerkin._radiation import RadiationNewtonError
from galerkin.mesh import rectangle_mesh
from galerkin.transient_heat import solve_transient_heat
from galerkin.transient_heat3d import solve_transient_heat_3d

EPS = np.finfo(float).eps


def balances(monkeypatch, ambient, steps):
    calls = []
    accepted = transient_heat.balance_accepted

    def recorded(imbalance, throughput, nodal_scale_sum, *args):
        calls.append((imbalance, throughput, nodal_scale_sum))
        return accepted(imbalance, throughput, nodal_scale_sum, *args)

    monkeypatch.setattr(transient_heat, "balance_accepted", recorded)
    mesh = rectangle_mesh(0.01, 0.01, 2, 2)
    solve_transient_heat(mesh, thermal_conductivity=1e6, volumetric_heat_capacity=1e5,
                         time=np.linspace(0.0, 20.0, steps + 1), initial_temperature=np.full(mesh.num_nodes, 1000.0),
                         prescribed_temperature={}, radiation={tag: (0.9, ambient) for tag in mesh.boundary_edges})
    monkeypatch.setattr(transient_heat, "balance_accepted", accepted)
    return calls


@pytest.mark.parametrize("steps", [100, 400])
@pytest.mark.parametrize("ambient", [1e-12, 300.0])
def test_the_floor_follows_the_residual_products(monkeypatch, ambient, steps):
    calls = balances(monkeypatch, ambient, steps)
    assert len(calls) == steps
    shares = [4 * EPS * nodal / (1e-10 * throughput) for _, throughput, nodal in calls]
    assert max(shares) < 1.0                                                             # G1
    imbalance, throughput, nodal = calls[int(np.argmax(shares))]
    assert not transient_heat.balance_accepted(imbalance + np.copysign(1e-8, imbalance) * throughput,
                                               throughput, nodal)                        # G2


def test_the_radiating_3d_floor_follows_the_residual_products(monkeypatch):
    calls = []
    accepted = radiation3d.balance_accepted

    def recorded(imbalance, throughput, nodal_scale_sum, *args):
        calls.append((imbalance, throughput, nodal_scale_sum))
        return accepted(imbalance, throughput, nodal_scale_sum, *args)

    monkeypatch.setattr(radiation3d, "balance_accepted", recorded)
    omega, side = 2 * np.pi / 600.0, 0.01
    c = 1e5 * (side / 6) / (0.9 * SIGMA)

    def ambient(t):
        return float(((600.0 + 150.0 * np.sin(omega * t)) ** 4 + c * 150.0 * omega * np.cos(omega * t)) ** 0.25)

    mesh = box_mesh(side, side, side, 2, 2, 2)
    with pytest.raises(RadiationNewtonError, match="did not converge in 50 iterations"):
        solve_transient_heat_3d(mesh, thermal_conductivity=1e8, volumetric_heat_capacity=1e5,
                                time=np.linspace(0.0, 600.0, 101), initial_temperature=np.full(mesh.num_nodes, 600.0),
                                radiation={tag: (0.9, ambient) for tag in mesh.tagged_faces})
    assert len(calls) == 2
    shares = [4 * EPS * nodal / (1e-10 * throughput) for _, throughput, nodal in calls]
    assert max(shares) < 1.0
    imbalance, throughput, nodal = calls[0]
    assert not accepted(imbalance + np.copysign(1e-8, imbalance) * throughput, throughput, nodal)
