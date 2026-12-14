# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Acceptance of galerkin.buckling3d's refusals, and of a prestress of mixed sign that must not be refused.

R1: no load, or a load that gives sigma0 = 0, is refused as "the prestress is zero". R2: a prestress
that compresses no mode is refused as "no positive load factor"; the refusal says how many of the largest
|1/load factor| it searched and down to what magnitude, so a positive factor above 1/that magnitude is
not excluded. The sign-flip injection and the large tension cases ran into ARPACK's iteration limit on
the first implementation; the search was then capped and widened, and these cases, together with the
column, plate and shear cases below that were not used in its development, were checked after the fix.
"""
import numpy as np
import pytest

import buckling3d_cases as C
from galerkin import buckling3d
from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

R1 = "the prestress is zero: there is no buckling load"
R2 = "no positive load factor: the prestress does not compress any mode"


@pytest.fixture(scope="module")
def short_column():
    m = QuadraticMesh3D.from_mesh(box_mesh(C.B, C.B, 0.2, 1, 1, 20))
    fixed = {(int(i), c): 0.0 for i in C.on_plane(m.nodes, 2, 0.0, 0.2) for c in range(3)}
    return m, fixed


@pytest.mark.parametrize("load", [{}, {"traction": {"z1": (0, 0, 0.0)}}], ids=["no load", "zero traction"])
def test_no_prestress_is_refused(short_column, load):
    m, fixed = short_column
    with pytest.raises(ValueError, match=f"^{R1}"):
        solve_linear_buckling_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=fixed, **load)


@pytest.mark.slow
def test_tension_is_refused(short_column):
    m, fixed = short_column
    with pytest.raises(ValueError, match=f"^{R2}"):
        solve_linear_buckling_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=fixed,
                                 traction={"z1": (0, 0, 1e4)})


@pytest.mark.slow
def test_a_flipped_geometric_stiffness_is_refused(monkeypatch):
    original = buckling3d._geometric_stiffness
    monkeypatch.setattr(buckling3d, "_geometric_stiffness", lambda mesh, sigma: -original(mesh, sigma))
    with pytest.raises(ValueError, match=f"^{R2}"):
        C.column_case(20, 2, "pinned-pinned")


@pytest.fixture(scope="module")
def stocky_column():
    """b = 0.3 m, L = 6 m, base fixed, P2 2 x 2 x 40."""
    m = QuadraticMesh3D.from_mesh(box_mesh(0.3, 0.3, 6.0, 2, 2, 40))
    base = {(int(i), c): 0.0 for i in C.on_plane(m.nodes, 2, 0.0, 6.0) for c in range(3)}
    return m, base


def stocky(column, stress):
    m, base = column
    return solve_linear_buckling_3d(m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=base,
                                    traction={"z1": (0, 0, stress)}).load_factor


@pytest.mark.slow
def test_tension_of_a_column_with_a_fixed_base_is_refused(stocky_column):
    """The fixed base leaves compressive principal stresses near it (about -0.18 MPa under +1 MPa)."""
    with pytest.raises(ValueError, match=f"^{R2}"):
        stocky(stocky_column, +1e6)


@pytest.mark.slow
def test_the_same_column_compressed_buckles_and_is_refused_when_k_sigma_is_flipped(stocky_column, monkeypatch):
    lam = stocky(stocky_column, -1e6)
    assert np.isfinite(lam[0]) and lam[0] > 0
    original = buckling3d._geometric_stiffness
    monkeypatch.setattr(buckling3d, "_geometric_stiffness", lambda mesh, sigma: -original(mesh, sigma))
    with pytest.raises(ValueError, match=f"^{R2}"):
        stocky(stocky_column, -1e6)


def test_shear_with_principal_stresses_of_both_signs_is_not_refused(monkeypatch):
    """A square plate in uniform in-plane shear: the factors are positive and both searches agree."""
    a, t, tau = 0.1, 0.002, 1e6
    m = QuadraticMesh3D.from_mesh(box_mesh(a, a, t, 8, 8, 2))
    nodes = m.nodes
    edges = np.unique(np.concatenate([C.on_plane(nodes, 0, 0.0, a), C.on_plane(nodes, 0, a, a),
                                      C.on_plane(nodes, 1, 0.0, a), C.on_plane(nodes, 1, a, a)]))
    o, ax = C.at(nodes, 0, 0, 0, a), C.at(nodes, a, 0, 0, a)
    buck = {(int(i), 2): 0.0 for i in edges}
    buck.update({(o, 0): 0.0, (o, 1): 0.0, (ax, 1): 0.0})
    pre = {(o, 0): 0.0, (o, 1): 0.0, (o, 2): 0.0, (ax, 1): 0.0, (ax, 2): 0.0, (C.at(nodes, 0, a, 0, a), 2): 0.0}

    def solve():
        return solve_linear_buckling_3d(
            m, youngs_modulus=C.E, poisson_ratio=C.NU, prescribed_displacement=buck, prestress_displacement=pre,
            traction={"x1": (0, tau, 0), "x0": (0, -tau, 0), "y1": (tau, 0, 0), "y0": (-tau, 0, 0)},
            mode_count=3).load_factor

    direct = solve()
    assert np.all(np.isfinite(direct)) and direct[0] > 0
    monkeypatch.setattr(buckling3d, "LA_ITERATIONS", 1)
    assert np.allclose(solve(), direct, rtol=1e-10, atol=0)
