# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The heat solves accept the exact discrete solution of a long rod (the rounding floor of the balance sum).

Registered 2026-12-07 before the code.
The rod: box_mesh(cells mm, 1 mm, 1 mm, cells, 1, 1), 300 K at x = 0 and 310 K at x = L, k = 130 W/(m K),
Q = 1e6 W/m^3, the other faces insulated. Before this change the 3D solve refused it from 3000 cells on with
"heat solve failed the normalized heat balance tolerance" (relative imbalance 1.16e-10 at 3000, 2.33e-10 at 4000).
- F1 3D P1 (solve_steady_heat_3d), cells 2000, 2600, 3000, 4000, 8000: accepted, and relative_conservation_residual is the relative
  imbalance of the returned rates;
- F2 the same rod on the 10-node space (galerkin._thermal3d_p2), cells 2000 and 4000, and as a 2D strip
  (galerkin.thermal.solve_steady_heat, rectangle_mesh(cells mm, 1 mm, cells, 1)), cells 2000, 4000 and 8000:
  accepted;
- F6 one tetrahedron's source dropped from the balance (not from the solve): rejected at 500 and 2000 cells;
- F7 the 2D steady and 2D transient balances: delta = 1e-6 of the throughput injected into one reaction rejected,
  the exact rates accepted.
"""
import numpy as np
import pytest
from scipy.sparse.linalg import spsolve

from galerkin import _thermal3d_p2 as p2
from galerkin._heat_balance import balance_accepted
from galerkin.assembly import assemble_mass, assemble_stiffness
from galerkin.assembly3d import assemble_stiffness_3d
from galerkin.core.tets import tet_gradients
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh
from galerkin.thermal import solve_steady_heat
from galerkin.thermal3d import solve_steady_heat_3d

K, Q, T0, T1 = 130.0, 1e6, 300.0, 310.0


def ends(x, length):
    return {**{int(i): T0 for i in np.flatnonzero(x == 0)},
            **{int(i): T1 for i in np.flatnonzero(np.abs(x - length) <= 1e-12 * length)}}


@pytest.mark.parametrize("cells", [2000, 2600, 3000, 4000, 8000])
def test_f1_the_3d_rod_is_accepted(cells):
    length = cells * 1e-3
    mesh = box_mesh(length, 1e-3, 1e-3, cells, 1, 1)
    result = solve_steady_heat_3d(mesh, thermal_conductivity=K, heat_source_density=Q,
                                  prescribed_temperature=ends(mesh.nodes[:, 0], length))
    rates = (result.generated_heat_rate, result.reaction_heat_rate)
    relative = abs(sum(float(r.sum()) for r in rates)) / sum(float(np.abs(r).sum()) for r in rates)
    assert result.relative_conservation_residual == pytest.approx(relative, rel=1e-6, abs=0)
    # the case the purely relative gate refused: from 4000 cells on every platform (Linux 2.2e-10 at 4000); at 3000
    # the residual is at the gate (Linux 1.17e-10, macOS 7.0e-11), so there only the acceptance is checked
    if cells >= 4000:
        assert result.relative_conservation_residual > 1e-10


@pytest.mark.parametrize("cells", [2000, 4000])
def test_f2_the_quadratic_rod_is_accepted(cells):
    length = cells * 1e-3
    mesh = box_mesh(length, 1e-3, 1e-3, cells, 1, 1)
    p2.solve_steady_heat(mesh, thermal_conductivity=K, heat_source_density=Q,
                         prescribed_temperature={"x0": T0, "x1": T1})


@pytest.mark.parametrize("cells", [2000, 4000, 8000])
def test_f2_the_2d_strip_is_accepted(cells):
    length = cells * 1e-3
    mesh = rectangle_mesh(length, 1e-3, cells, 1)
    solve_steady_heat(mesh, thermal_conductivity=K, heat_source_density=Q,
                      prescribed_temperature=ends(mesh.nodes[:, 0], length))


def rod_rates(cells):
    length = cells * 1e-3
    mesh = box_mesh(length, 1e-3, 1e-3, cells, 1, 1)
    stiffness = assemble_stiffness_3d(mesh, np.full(mesh.num_tets, K)).tocsr()
    _, volumes = tet_gradients(mesh)
    load = np.zeros(mesh.num_nodes)
    np.add.at(load, mesh.tets.ravel(), np.repeat(Q * volumes / 4, 4))
    x = mesh.nodes[:, 0]
    fixed = np.array(sorted(ends(x, length)))
    free = np.setdiff1d(np.arange(mesh.num_nodes), fixed)
    u = np.zeros(mesh.num_nodes)
    u[fixed] = np.where(x[fixed] == 0, 0.0, T1 - T0)
    u[free] = spsolve(stiffness[free][:, free].tocsc(), load[free] - stiffness[free][:, fixed] @ u[fixed])
    residual = stiffness @ u - load
    reaction = np.zeros_like(u)
    reaction[fixed] = residual[fixed]
    return mesh, volumes, load, reaction, abs(stiffness) @ np.abs(u) + np.abs(load)


@pytest.mark.parametrize("cells", [500, 2000])
def test_f6_a_dropped_source_element_is_rejected(cells):
    mesh, volumes, load, reaction, nodal = rod_rates(cells)
    counted = load.copy()
    np.subtract.at(counted, mesh.tets[0], Q * volumes[0] / 4)
    rates = (counted, reaction)
    assert balance_accepted(sum(float(r.sum()) for r in (load, reaction)),
                            sum(float(np.abs(r).sum()) for r in (load, reaction)), float(nodal.sum()))
    assert not balance_accepted(sum(float(r.sum()) for r in rates), sum(float(np.abs(r).sum()) for r in rates),
                                float(nodal.sum()))


def strip(cells, transient):
    length = cells * 1e-3
    mesh = rectangle_mesh(length, 1e-3, cells, 1)
    stiffness = assemble_stiffness(mesh, K).tocsr()
    load = assemble_mass(mesh, 1.0) @ np.full(len(mesh.nodes), Q)
    x = mesh.nodes[:, 0]
    fixed = np.array(sorted(ends(x, length)))
    free = np.setdiff1d(np.arange(len(x)), fixed)
    mass = assemble_mass(mesh, 3.4e6).tocsr() / 10.0 if transient else 0 * stiffness
    system = (stiffness + mass).tocsr()
    u = np.zeros(len(x))
    u[fixed] = np.where(x[fixed] == 0, 0.0, T1 - T0)
    u[free] = spsolve(system[free][:, free].tocsc(), load[free] - system[free][:, fixed] @ u[fixed])
    storage = mass @ u
    residual = storage + stiffness @ u - load
    reaction = np.zeros_like(u)
    reaction[fixed] = residual[fixed]
    nodal = abs(mass) @ np.abs(u) + abs(stiffness) @ np.abs(u) + np.abs(load)
    return fixed, (load, reaction, -storage), nodal


@pytest.mark.parametrize("transient", [False, True], ids=["steady 2D", "transient 2D"])
def test_f7_the_2d_balances(transient):
    fixed, rates, nodal = strip(500, transient)
    imbalance = sum(float(r.sum()) for r in rates)
    throughput = sum(float(np.abs(r).sum()) for r in rates)
    assert balance_accepted(imbalance, throughput, float(nodal.sum()))
    assert not balance_accepted(imbalance + np.copysign(1e-6, imbalance) * throughput, throughput,
                                float(nodal.sum()))
