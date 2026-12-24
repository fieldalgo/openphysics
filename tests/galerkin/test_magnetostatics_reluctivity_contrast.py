# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.magnetostatics in a plane next to a permeability many decades higher: the small B of the other material."""
import mpmath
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


def _in_forty_digits(mesh, relative_permeability, current_density, wall_nodes):
    """B in each triangle of the same linear elements, with A = 0 on ``wall_nodes``."""
    with mpmath.workdps(40):
        free = np.setdiff1d(np.arange(len(mesh.nodes)), wall_nodes)
        place = dict(zip(free.tolist(), range(len(free))))
        matrix, load = mpmath.zeros(len(free)), mpmath.zeros(len(free), 1)
        curls = []
        for cell, mu, density in zip(mesh.triangles.tolist(), relative_permeability, current_density):
            p = [[mpmath.mpf(float(v)) for v in mesh.nodes[n]] for n in cell]
            twice = (p[1][0] - p[0][0])*(p[2][1] - p[0][1]) - (p[2][0] - p[0][0])*(p[1][1] - p[0][1])
            # (d/dy, -d/dx) of the basis function of corner i is its opposite edge over twice the area
            curl = [[(p[(i + 2) % 3][k] - p[(i + 1) % 3][k])/twice for k in (0, 1)] for i in range(3)]
            curls.append(curl)
            for i, a in enumerate(cell):
                if a not in place:
                    continue
                load[place[a]] += mpmath.mpf(float(density))*twice/6
                for j, b in enumerate(cell):
                    if b in place:
                        matrix[place[a], place[b]] += (curl[i][0]*curl[j][0] + curl[i][1]*curl[j][1])*twice/(
                            2*mpmath.mpf(mu_0)*mpmath.mpf(float(mu)))
        values = mpmath.lu_solve(matrix, load)
        potential = [values[place[n]] if n in place else mpmath.mpf(0) for n in range(len(mesh.nodes))]
        return np.array([[float(sum(potential[n]*c[k] for n, c in zip(cell, curl))) for k in (0, 1)]
                         for cell, curl in zip(mesh.triangles.tolist(), curls)])


def test_thin_cells_beside_a_ratio_of_1e11():
    """A current beside a corner of a permeability 1e11 times higher, in cells down to 6e-7 of the width: the largest
    residual is 6e-11, and B in the small regions was wrong by 2 %."""
    size, columns = 0.02, np.cumsum([0.0, 0.15, 0.425, 4.24e-5, 0.425, 3.71e-5])
    rows = np.cumsum([0.0, 0.332, 0.332, 5.98e-7, 0.332, 4.08e-3])
    m = rectangle_mesh(1.0, 1.0, 5, 5)
    i, j = np.rint(5*m.nodes).astype(int).T
    x, y = np.floor(5*m.nodes[m.triangles].mean(axis=1) + 1e-9).astype(int).T
    region = np.where(x < 2, 0, 1)
    region[(x > 2) & (y > 1)] = 2
    mesh = Mesh(size*np.column_stack([columns[i], rows[j]]), m.triangles, m.boundary, m.boundary_edges, region,
                ["coil", "iron", "air"])
    q = solve_magnetostatics(mesh, relative_permeability={"coil": 1.0, "iron": 1e11, "air": 1.0},
                             conductors={"coil": ("coil", -0.276)},
                             prescribed_magnetic_vector_potential={"left": 1000.0, "bottom": 1000.0})
    walls = np.unique(np.concatenate([m.boundary_edges["left"].ravel(), m.boundary_edges["bottom"].ravel()]))
    exact = _in_forty_digits(mesh, q.relative_permeability, q.current_density, walls)
    error = np.linalg.norm(q.magnetic_flux_density - exact, axis=1)
    for part in range(3):
        assert np.max(error[region == part]) < 1e-7*np.max(np.linalg.norm(exact[region == part], axis=1))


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
