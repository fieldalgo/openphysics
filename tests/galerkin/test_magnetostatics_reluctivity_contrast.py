# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.magnetostatics in a plane next to a permeability many decades higher: the small B of the other material."""
import numpy as np
import pytest
from scipy.constants import mu_0

from galerkin.magnetostatics import solve_magnetostatics
from galerkin.mesh import Mesh, rectangle_mesh

N = 10


def stack(thickness=1.0, turn=0.0):
    """Ten columns of cells in x; the fourth, ``thickness`` cells wide, is the region "layer"."""
    m = rectangle_mesh(1.0, 1.0, N, N)
    x = m.nodes.copy()
    layer = np.abs(x[m.triangles, 0].mean(axis=1) - 3.5/N) < 0.5/N
    x[x[:, 0] > 3.5/N, 0] -= (1.0 - thickness)/N
    c, s = np.cos(turn), np.sin(turn)
    return Mesh(x@np.array([[c, s], [-s, c]]), m.triangles, m.boundary, m.boundary_edges, layer.astype(int), ["air", "layer"])


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("wall", [0.0, 1000.0])
@pytest.mark.parametrize("ratio, thickness", [(1e-3, 1.0), (1e6, 1e-4), (1e-6, 1.0), (1e10, 1.0), (1e-10, 1.0)])
def test_series_of_two_permeabilities(order, wall, ratio, thickness):
    """A jumps by ``drop`` across a stack in series: H along the layers is one constant and B = mu H in each. The
    constant ``wall`` has no field."""
    drop, turn = 1e-2, 0.3
    mesh = stack(thickness, turn)
    q = solve_magnetostatics(mesh, relative_permeability={"air": 1.0, "layer": ratio}, element_order=order,
                             prescribed_magnetic_vector_potential={"left": wall, "right": wall - drop})
    applied = wall - (wall - drop)                                       # what the walls hold in double precision
    along = np.array([-np.sin(turn), np.cos(turn)])
    H = applied/(mu_0*((N - 1)/N + ratio*thickness/N))
    mu = mu_0*np.where(mesh.regions == 1, ratio, 1.0)
    error = np.linalg.norm(q.magnetic_flux_density - (mu*H)[:, None]*along, axis=1)
    assert np.max(error/(mu*H)) < 2e-10
    energy = 0.5*H*applied
    assert q.magnetic_energy_per_depth == pytest.approx(energy, rel=2e-10)


def test_wall_constant_moves_no_field_and_no_force():
    """A block beside a wall held at 1000 Wb/m: the same B, energy and force as with that wall at 0."""
    m = rectangle_mesh(1.0, 1.0, 16, 16)
    x, y = m.nodes[m.triangles].mean(axis=1).T
    mesh = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges,
                ((np.abs(x - 0.4) < 0.1) & (np.abs(y - 0.5) < 0.15)).astype(int), ["air", "block"])
    results = [solve_magnetostatics(mesh, relative_permeability={"air": 1.0, "block": 1e-5},
                                    prescribed_magnetic_vector_potential={"left": wall, "right": wall - 0.5})
               for wall in (0.0, 1000.0)]
    zero, raised = results
    np.testing.assert_allclose(raised.magnetic_flux_density, zero.magnetic_flux_density,
                               atol=1e-12*np.abs(zero.magnetic_flux_density[mesh.regions == 1]).max())
    np.testing.assert_allclose(raised.magnetic_vector_potential - 1000.0, zero.magnetic_vector_potential, atol=3e-13)
    force = [q.magnetic_force(body="block", thickness=0.2).force_per_depth for q in results]
    np.testing.assert_allclose(force[1], force[0], atol=1e-12*np.abs(force[0]).max())


def test_contrast_beyond_double_precision_is_refused():
    """A layer 1e-5 cells thin and 1e-13 as permeable: the matrix no longer holds what the rest adds to it."""
    with pytest.raises(ValueError, match="times the smallest.*double precision cannot resolve both"):
        solve_magnetostatics(stack(1e-5), relative_permeability={"air": 1.0, "layer": 1e-13},
                             prescribed_magnetic_vector_potential={"left": 1.0, "right": 0.0})
