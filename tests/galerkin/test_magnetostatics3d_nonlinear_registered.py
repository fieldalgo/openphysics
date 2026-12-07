# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D nonlinear magnetostatics: the registered criteria that were NOT met, asserted unchanged.

Registration revision 2 (2026-12-07). Each test below fails on purpose, with the measured value in
its docstring; none is weakened, skipped or marked xfail. The file sits in its own commit at the tip
of the branch so batches can leave it out (docs/packages/galerkin/magnetostatics_3d.md).
The file runs in about 140 s alone (the M1 I3 series solves four meshes up to 79,042 unknowns).
"""
import numpy as np
import pytest
from scipy.constants import mu_0
from scipy.optimize import brentq

from galerkin.magnetostatics import BHCurve, FrohlichBH
from galerkin.magnetostatics3d import (conduction_current_density, curl_current_density, region_permeability,
                                       solve_magnetostatics_3d)
from magnetostatics3d_cases import (BOX_WALLS, coax_iron_mesh, coax_sleeve_reference, gmsh_command, region_faces,
                                    saturated_toroid_reference, toroid_core_mesh, toroid_field)

needs_gmsh = pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
CURVE = FrohlichBH(initial_relative_permeability=1000.0, saturation_flux_density=1.6)
I1, I2, I3 = 1297.6052242438768, 36298.91349553143, 1580259.8228401153
M2_I = 20114.186182693975
EPS_FLOOR = 2.03e-16


def _toroid(s, current, curve=CURVE):
    mesh = toroid_core_mesh(0.1 * s)
    J = curl_current_density(mesh, lambda p: toroid_field(p, current=current))
    return mesh, J, solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS,
                                            magnetic_material={"core": curve})


@needs_gmsh
def test_m4_linear_curve_flux_density_matches_stage_one_to_1e12():
    """Registered: B of a linear curve equals the stage-1 solve to 1e-12 (max norm). Measured 5.1e-12
    here (up to 3.6e-11 at s = 0.5): rounding of the two solves at a 1000:1 contrast."""
    Bt = np.array([0.0, 100.0, 200.0, 300.0])
    lin = BHCurve(magnetic_flux_density=Bt, magnetic_field=Bt / (1000.0 * mu_0))
    mesh, J, r = _toroid(1.0, I2, lin)
    ref = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS,
                                  relative_permeability=region_permeability(mesh, {"core": 1000.0}))
    scale = np.abs(ref.magnetic_flux_density).max()
    assert np.abs(r.magnetic_flux_density - ref.magnetic_flux_density).max() / scale <= 1e-12


@needs_gmsh
def test_m4_newton_order_estimate_at_least_1p8():
    """Registered: log r_(k+1) / log r_k >= 1.8 on the last pair with r_(k+1) >= 1e3 eps_floor, both
    iterates undamped. Measured 1.40 here (M1 s = 1, I2); 1.25-1.85 across the series."""
    _, _, r = _toroid(1.0, I2)
    res = [h[1] for h in r.newton_history]
    frac = [h[3] for h in r.newton_history]
    pairs = [k for k in range(len(res) - 1)
             if res[k + 1] >= 1e3 * EPS_FLOOR and frac[k] == 1.0 and frac[k + 1] == 1.0 and 0 < res[k] < 1]
    k = pairs[-1]
    assert np.log(res[k + 1]) / np.log(res[k]) >= 1.8


@needs_gmsh
def test_m3_energy_identity_at_m1_i1_s08():
    """Registered: |I Lambda - (W + W')| <= 1e-10 I Lambda on every mesh. Measured 1.5e-10 at M1 I1
    s = 0.8 (a^T r / a^T b the same 1.5e-10: the stopping residual)."""
    _, _, r = _toroid(0.8, I1)
    lam = float(r.load @ r.vector_potential) / I1
    assert abs(I1 * lam - (r.magnetic_energy + r.magnetic_coenergy)) <= 1e-10 * abs(I1 * lam)


@needs_gmsh
def test_m1_i3_order_and_extrapolation():
    """Registered at I3 (core mean B 2.5 T): observed orders >= 1.0 and the three-point extrapolation
    within 3e-3. Measured orders 1.14, 0.88, 3.66; the model Q = Q_inf + C s^p has no root (no fit)."""
    ref = saturated_toroid_reference(I3, 1000.0, 1.6)["flux_linkage"]
    s = [1.0, 0.8, 0.63, 0.5]
    lam = []
    for x in s:
        _, _, r = _toroid(x, I3)
        lam.append(float(r.load @ r.vector_potential) / I3)
    e = [v / ref - 1 for v in lam]
    orders = [np.log(abs(e[i] / e[i + 1])) / np.log(s[i] / s[i + 1]) for i in range(3)]
    assert min(orders) >= 1.0
    (h1, h2, h3), (q1, q2, q3) = s[-3:], lam[-3:]
    gap = lambda p: (q1 - q2) / (h1 ** p - h2 ** p) - (q2 - q3) / (h2 ** p - h3 ** p)
    grid = np.linspace(0.2, 6, 300)
    vals = [gap(p) for p in grid]
    roots = [brentq(gap, x, y) for x, y, u, v in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]) if u * v < 0]
    assert roots, "no extrapolation fit"
    p = roots[0]
    q_inf = q3 - (q2 - q3) / (h2 ** p - h3 ** p) * h3 ** p
    assert abs(q_inf / ref - 1) <= 3e-3


@needs_gmsh
def test_m2a_three_d_against_two_d_at_clmax_005():
    """Registered: |3D/2D - 1| <= max(|3D error|, |2D error|) on every mesh. Measured at clmax 0.05:
    1.73e-3 against max(1.30e-3, 4.3e-4)."""
    from galerkin.magnetostatics import solve_magnetostatics
    from galerkin.mesh import Mesh
    from scipy.spatial import cKDTree
    lc = 0.05
    mesh = coax_iron_mesh(lc, "sleeve")
    Ji, _ = conduction_current_density(mesh, "inner", current=1.0,
                                       terminals=(region_faces(mesh, "inner", "z0"), region_faces(mesh, "inner", "z1")))
    Jo, _ = conduction_current_density(mesh, "outer", current=1.0,
                                       terminals=(region_faces(mesh, "outer", "z1"), region_faces(mesh, "outer", "z0")))
    r = solve_magnetostatics_3d(mesh, current_density=(Ji + Jo) * M2_I, flux_walls=["z0", "z1"],
                                magnetic_material={"iron": CURVE})
    three = float(r.load @ r.vector_potential) / M2_I / lc
    f = mesh.tagged_faces["z0"]
    nodes = np.unique(f)
    loc = np.full(mesh.num_nodes, -1)
    loc[nodes] = np.arange(len(nodes))
    tri = loc[f]
    xy = mesh.nodes[nodes][:, :2]
    regions = mesh.regions[cKDTree(mesh.nodes[mesh.tets].mean(axis=1)[:, :2]).query(xy[tri].mean(axis=1))[1]]
    plane = Mesh(xy, tri, {}, regions=regions, region_names=list(mesh.region_names))
    two_r = solve_magnetostatics(plane, relative_permeability={"inner": 1.0, "gap": 1.0, "outer": 1.0},
                                 conductors={"inner": ("inner", M2_I), "outer": ("outer", -M2_I)},
                                 reference_magnetic_vector_potential={0: 0.0}, magnetic_material={"iron": CURVE})
    P = xy[tri]
    d1, d2 = P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]
    area = 0.5 * np.abs(d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0])
    two = float(np.sum(np.asarray(two_r.current_density) * area
                       * np.asarray(two_r.magnetic_vector_potential)[tri].mean(axis=1))) / M2_I
    ref = coax_sleeve_reference(M2_I, 1000.0, 1.6)
    assert abs(three / two - 1) <= max(abs(three / ref - 1), abs(two / ref - 1))
