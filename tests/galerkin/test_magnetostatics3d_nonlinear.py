# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D nonlinear B-H magnetostatics: the registered gates that passed, at the coarse end of each series.

Registration revision 2 (2026-12-07). Records of the full series are in
docs/packages/galerkin/magnetostatics_3d.md (nonlinear B-H). The registered criteria that were
not met are asserted unchanged in test_magnetostatics3d_nonlinear_registered.py, kept out of batches.
"""
import numpy as np
import pytest
import scipy.sparse.linalg as spla
from scipy.constants import mu_0

from galerkin.core.tets import tet_gradients
from galerkin.magnetostatics import BHCurve, FrohlichBH
from galerkin.magnetostatics3d import (_curls, _load, conduction_current_density, curl_current_density,
                                       region_permeability, solve_magnetostatics_3d)
from magnetostatics3d_cases import (BOX_WALLS, coax_iron_mesh, coax_sleeve_reference, gmsh_command,
                                    region_faces, saturated_toroid_reference, toroid_core_mesh, toroid_field)

needs_gmsh = pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
CURVE = FrohlichBH(initial_relative_permeability=1000.0, saturation_flux_density=1.6)
I2 = 36298.91349553143          # registered: core mean |B| = 1.5 T
M2_I = 20114.186182693975       # registered: sleeve mean |B| = 1.5 T


def _toroid(current, curve=CURVE):
    mesh = toroid_core_mesh(0.1)
    J = curl_current_density(mesh, lambda p: toroid_field(p, current=current))
    return mesh, J, solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS,
                                            magnetic_material={"core": curve})


@needs_gmsh
def test_saturated_toroid_coarse():
    """M1 at s = 1, the knee current: Lambda against the exact 1D-quadrature value (record -6.12e-3),
    the energy identity IL = W + W' (= a^T r exactly), the pointwise Legendre identity, Newton count."""
    mesh, _, r = _toroid(I2)
    ref = saturated_toroid_reference(I2, 1000.0, 1.6)
    lam = float(r.load @ r.vector_potential) / I2
    assert abs(lam / ref["flux_linkage"] - 1) <= 1e-2
    gap = I2 * lam - (r.magnetic_energy + r.magnetic_coenergy)
    assert abs(gap) <= 1e-10 * abs(I2 * lam)
    assert gap == pytest.approx(float(r.vector_potential @ r.residual), rel=1e-6, abs=1e-12 * abs(I2 * lam))
    core = mesh.regions == 1
    B = np.linalg.norm(r.magnetic_flux_density[core], axis=1)
    H = CURVE._h(B)
    assert np.max(np.abs(CURVE._w(B) + CURVE._coenergy(B, H) - H * B) / (H * B)) <= 1e-12
    assert len(r.newton_history) <= 15
    assert all(h[3] == 1.0 for h in r.newton_history)


@needs_gmsh
def test_linear_curve_one_iteration_and_stage_one_linkage():
    """M4 (part met): a linear curve converges in one iteration and its linkage matches the
    stage-1 linear solve to 1e-12 (record 1.5e-13). Post-hoc (not registered): the B difference is
    at most the B of the unapplied last Newton step (record 5.1e-12 <= 3.6e-11)."""
    Bt = np.array([0.0, 100.0, 200.0, 300.0])
    lin = BHCurve(magnetic_flux_density=Bt, magnetic_field=Bt / (1000.0 * mu_0))
    mesh, J, r = _toroid(I2, lin)
    ref = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS,
                                  relative_permeability=region_permeability(mesh, {"core": 1000.0}))
    assert len(r.newton_history) == 1
    assert abs(r.source_work / ref.source_work - 1) <= 1e-12
    scale = np.abs(ref.magnetic_flux_density).max()
    step_b = np.abs(np.einsum("te,ted->td", r.last_step[r.space.tet_edges],
                              _curls(tet_gradients(mesh)[0], r.space.signs))).max() / scale
    assert np.abs(r.magnetic_flux_density - ref.magnetic_flux_density).max() / scale <= step_b


def _coax(kind, clmax):
    mesh = coax_iron_mesh(clmax, kind)
    Ji, _ = conduction_current_density(mesh, "inner", current=1.0,
                                       terminals=(region_faces(mesh, "inner", "z0"), region_faces(mesh, "inner", "z1")))
    Jo, _ = conduction_current_density(mesh, "outer", current=1.0,
                                       terminals=(region_faces(mesh, "outer", "z1"), region_faces(mesh, "outer", "z0")))
    return mesh, Ji, Jo


def _lam(mesh, J, walls, unit):
    r = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=walls, magnetic_material={"iron": CURVE})
    return float(unit @ r.vector_potential), r


@needs_gmsh
def test_sleeve_against_the_exact_linkage():
    """M2(a) final mesh: 3D Lambda' within 5e-3 of the exact value (record -4.6e-4)."""
    mesh, Ji, Jo = _coax("sleeve", 0.025)
    r = solve_magnetostatics_3d(mesh, current_density=(Ji + Jo) * M2_I, flux_walls=["z0", "z1"],
                                magnetic_material={"iron": CURVE})
    per_length = float(r.load @ r.vector_potential) / M2_I / 0.025
    assert abs(per_length / coax_sleeve_reference(M2_I, 1000.0, 1.6) - 1) <= 5e-3


@needs_gmsh
def test_block_derivatives_and_incremental_matrix():
    """M3 on M2(b) at clmax 0.05: dLambda/dI by the tangent against a Richardson central difference
    (steps 1e-3 I, 5e-4 I) and dW'/dI against Lambda, both <= 1e-6 (records 1.9e-12); the two-
    conductor incremental matrix symmetric to 1e-10 and its L21 against a difference (record 1.2e-12)."""
    mesh, Ji, Jo = _coax("block", 0.05)
    unit = Ji + Jo
    walls = ["z0", "z1"]
    r = solve_magnetostatics_3d(mesh, current_density=unit * M2_I, flux_walls=walls, magnetic_material={"iron": CURVE})
    u = r.load / M2_I
    cot = r.gauge.cotree_edges
    tangent = float(u[cot] @ spla.spsolve(r.tangent[cot][:, cot].tocsc(), u[cot]))
    lam, co = {}, {}
    for f in (1e-3, 5e-4):
        for s in (1, -1):
            rr = solve_magnetostatics_3d(mesh, current_density=unit * M2_I * (1 + s * f), flux_walls=walls,
                                         magnetic_material={"iron": CURVE})
            lam[f, s] = float(u @ rr.vector_potential)
            co[f, s] = rr.magnetic_coenergy

    def rich(q):
        D = {f: (q[f, 1] - q[f, -1]) / (2 * f * M2_I) for f in (1e-3, 5e-4)}
        return (4 * D[5e-4] - D[1e-3]) / 3
    assert tangent == pytest.approx(rich(lam), rel=1e-6, abs=0)
    assert rich(co) == pytest.approx(float(u @ r.vector_potential), rel=1e-6, abs=0)

    walls = ["z0", "z1", "side"]
    r2 = solve_magnetostatics_3d(mesh, current_density=unit * M2_I, flux_walls=walls, magnetic_material={"iron": CURVE})
    u1, u2 = _load(r2.space, Ji)[:, 0], _load(r2.space, -Jo)[:, 0]
    cot = r2.gauge.cotree_edges
    lu = spla.splu(r2.tangent[cot][:, cot].tocsc())
    L = np.array([[u1[cot] @ lu.solve(u1[cot]), u1[cot] @ lu.solve(u2[cot])],
                  [u2[cot] @ lu.solve(u1[cot]), u2[cot] @ lu.solve(u2[cot])]])
    assert abs(L[0, 1] - L[1, 0]) <= 1e-10 * np.abs(L).max()
    D = {}
    for f in (1e-3, 5e-4):
        D[f] = (_lam(mesh, Ji * M2_I * (1 + f) + Jo * M2_I, walls, u2)[0]
                - _lam(mesh, Ji * M2_I * (1 - f) + Jo * M2_I, walls, u2)[0]) / (2 * f * M2_I)
    assert L[1, 0] == pytest.approx((4 * D[5e-4] - D[1e-3]) / 3, rel=1e-6, abs=0)


@needs_gmsh
def test_refusals():
    mesh = toroid_core_mesh(0.1)
    J = curl_current_density(mesh, lambda p: toroid_field(p, current=1.0))
    with pytest.raises(ValueError, match="both a relative_permeability"):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS,
                                relative_permeability=region_permeability(mesh, {"core": 5.0}),
                                magnetic_material={"core": CURVE})
    with pytest.raises(ValueError, match="FrohlichBH or a BHCurve"):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, magnetic_material={"core": 3.0})
    with pytest.raises(ValueError, match="one excitation"):
        solve_magnetostatics_3d(mesh, current_density=np.stack([J, J], axis=2), flux_walls=BOX_WALLS,
                                magnetic_material={"core": CURVE})
    with pytest.raises(ValueError, match="iteration_limit"):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, magnetic_material={"core": CURVE},
                                iteration_limit=0)
    with pytest.raises(ValueError, match="Newton did not reach"):
        solve_magnetostatics_3d(mesh, current_density=J * I2, flux_walls=BOX_WALLS, magnetic_material={"core": CURVE},
                                iteration_limit=2)
