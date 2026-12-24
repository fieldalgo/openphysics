# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``galerkin.fracture.crack_tip_error_estimate`` (docs/packages/galerkin/fracture2d.md): its definition, units and refusals.

How far it is from the true error is judged on ``edge_crack`` documents (tests/simcase/test_mechanics_edge_crack.py)."""
import numpy as np
import pytest

from galerkin import Mesh
from galerkin.elasticity import solve_elasticity
from galerkin.fracture import crack_tip_error_estimate, crack_tip_integrals

E, NU = 200e9, 0.3


def slit_square(n=8, size=1.0, angle=0.0):
    """[-1, 1]^2 times ``size`` with a slit from the left side to the centre, uneven grid lines, turned by ``angle``."""
    line = np.linspace(-1.0, 1.0, n + 1)
    x, y = line + 0.04 * np.sin(np.pi * line), line - 0.03 * np.sin(np.pi * line)
    nodes = np.array([(a, b) for b in y for a in x])
    nodes[np.abs(nodes) < 1e-12] = 0.0
    at = np.arange(len(nodes)).reshape(n + 1, n + 1)
    tris = np.array([t for j in range(n) for i in range(n)
                     for t in ((at[j, i], at[j, i + 1], at[j + 1, i + 1]), (at[j, i], at[j + 1, i + 1], at[j + 1, i]))])
    outer = np.flatnonzero(np.abs(nodes).max(axis=1) > 1 - 1e-12)
    slit = at[n // 2, :n // 2]
    copy = np.arange(len(nodes))
    copy[slit] = len(nodes) + np.arange(len(slit))
    below = nodes[tris].mean(axis=1)[:, 1] < 0
    tris[below] = copy[tris[below]]
    c, s = np.cos(angle), np.sin(angle)
    nodes = np.vstack([nodes, nodes[slit] - [0.0, 1e-9]]) * size @ np.array([[c, s], [-s, c]])
    return Mesh(nodes, tris, boundary={"outer": np.append(outer, copy[slit[0]])})


@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_the_error_estimate_against_its_definition(plane):
    """On a turned square: K as a linear functional found by unit displacements, dense solves and the compliance matrix."""
    mesh, direction = slit_square(angle=0.7), np.array([np.cos(0.7), np.sin(0.7)])
    held = {(n, c): 1e-6 * (n % 7 - 3) * (c + 1) for n in mesh.boundary["outer"].tolist() for c in (0, 1)}
    given = dict(youngs_modulus=E, poisson_ratio=NU, plane=plane)
    result = solve_elasticity(mesh, prescribed_displacement=held, body_force_density=(3e4, -5e4), **given)
    asked = dict(position=mesh.nodes[np.argmin(np.hypot(*mesh.nodes.T))], crack_direction=direction, **given,
                 integration_annulus_radii=[(0.4, 0.8), (0.5, 0.7)])
    sums, sizes = crack_tip_error_estimate(result, mesh, prescribed_displacement=held, **asked)

    nu, modulus = (NU / (1 - NU), E / (1 - NU ** 2)) if plane == "strain" else (NU, E)
    compliance = np.array([[1, -nu, 0], [-nu, 1, 0], [0, 0, 2 * (1 + nu)]]) / modulus
    tri, size = mesh.triangles, 2 * mesh.num_nodes
    strain, area = np.zeros((len(tri), 3, size)), np.zeros(len(tri))
    for t, nodes in enumerate(tri):
        inverse = np.linalg.inv(np.column_stack([np.ones(3), mesh.nodes[nodes]]))
        area[t] = abs(np.linalg.det(np.column_stack([np.ones(3), mesh.nodes[nodes]]))) / 2
        strain[t, 0, 2 * nodes], strain[t, 1, 2 * nodes + 1] = inverse[1], inverse[2]
        strain[t, 2, 2 * nodes], strain[t, 2, 2 * nodes + 1] = inverse[2], inverse[1]
    law = np.linalg.inv(compliance)
    stiffness = np.einsum("tki,kl,tlj,t->ij", strain, law, strain, area)

    class Field:                                                             # any displacement, with its stress
        def __init__(self, u):
            self.displacement, self.stress = u.reshape(-1, 2), np.einsum("kl,tlj,j->tk", law, strain, u)
    functional = np.zeros((2, 2, size))
    for i in range(size):
        k = crack_tip_integrals(Field(np.eye(size)[i]), mesh, **asked)
        functional[:, 0, i], functional[:, 1, i] = k.opening_stress_intensity_factor, k.sliding_stress_intensity_factor
    free = np.setdiff1d(np.arange(size), [2 * n + c for n, c in held])

    def off(stress, points=np.array([[4, 1, 1], [1, 4, 1], [1, 1, 4]]) / 6):
        nodal = np.array([np.average(stress[(tri == n).any(axis=1)], axis=0, weights=area[(tri == n).any(axis=1)])
                          for n in range(mesh.num_nodes)])
        return np.einsum("pa,tai->tpi", points, nodal[tri]) - stress[:, None]
    for ring in (0, 1):
        for mode in (0, 1):
            dual = np.zeros(size)
            dual[free] = np.linalg.solve(stiffness[np.ix_(free, free)], functional[ring, mode, free])
            each = np.einsum("tpi,ij,tpj,t->t", off(result.stress), compliance, off(Field(dual).stress), area) / 3
            assert sums[ring, mode] == pytest.approx(each.sum(), rel=1e-7)
            assert sizes[ring, mode] == pytest.approx(np.abs(each).sum(), rel=1e-7)


@pytest.mark.parametrize("scale", [1e-9, 1.0, 1e3])
def test_the_error_estimate_scales_with_the_unit_of_length(scale):
    def estimate(factor):
        mesh = slit_square(size=factor)
        held = {(n, c): 1e-6 * factor * (n % 7 - 3) for n in mesh.boundary["outer"].tolist() for c in (0, 1)}
        given = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain")
        return np.array(crack_tip_error_estimate(
            solve_elasticity(mesh, prescribed_displacement=held, **given), mesh, position=(0.0, 0.0),
            crack_direction=(1.0, 0.0), integration_annulus_radii=[(0.4 * factor, 0.8 * factor)],
            prescribed_displacement=held, **given))
    np.testing.assert_allclose(estimate(scale), estimate(1.0) * np.sqrt(scale), rtol=1e-8)


def test_the_error_estimate_refuses_two_materials_and_text():
    mesh = slit_square()
    held = {(n, c): 1e-6 * (n % 7) for n in mesh.boundary["outer"].tolist() for c in (0, 1)}
    given = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain")
    result = solve_elasticity(mesh, prescribed_displacement=held, **given)
    far = np.hypot(*mesh.nodes[mesh.triangles].mean(axis=1).T) > 1.1
    other = type("R", (), {"displacement": result.displacement, "stress": np.where(far[:, None], 2.0, 1.0) * result.stress})
    with pytest.raises(ValueError, match="one material in the whole body"):
        crack_tip_error_estimate(other, mesh, position=(0.0, 0.0), crack_direction=(1.0, 0.0), prescribed_displacement=held,
                                 integration_annulus_radii=[(0.4, 0.6)], **given)
    with pytest.raises(TypeError):
        crack_tip_error_estimate(result, mesh, position=(0.0, 0.0), crack_direction=(1.0, 0.0),
                                 prescribed_displacement="0 mm",
                                 integration_annulus_radii=[(0.4, 0.6)], **given)
