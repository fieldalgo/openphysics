# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.piezoelectric3d mesh convergence on a manufactured solution (pre-registered row S5).

Cube L = 1 mm, rotated (fully anisotropic) PZT-4, u_i = U0 sin(k_i.x + a_i), phi = PHI0 sin(k_phi.x + b) with
the body force and free charge in closed form. (a) Dirichlet on all faces; (b) Dirichlet on five faces, the
exact traction and surface charge on z = L. Meshes: P1 n = 4, 8, 16; P2 n = 3, 6, 12 (n = 12 under ``slow``).
Errors by a degree-9 collapsed Gauss rule. Gates on the order between the two finest meshes: P1 L2 >= 1.8,
H1 >= 0.85; P2 L2 >= 2.7, H1 >= 1.75, for u and phi, both variants. The gated P2 rows (n = 6, 12) are the slow
files test_piezoelectric3d_convergence_p2_{dirichlet,mixed}.py; here the P2 order between n = 3 and 6 is only
reported, not asserted.
"""
import numpy as np
import pytest

import piezoelectric3d_cases as cases
from galerkin.mesh3d import box_mesh
from galerkin.piezoelectric3d import solve_piezoelectric_3d

FACES = ("x0", "x1", "y0", "y1", "z0", "z1")
GATES = {1: (1.8, 0.85), 2: (2.7, 1.75)}


def _solve(order, n, variant):
    voigt, tensors = cases.rotated_pzt4()
    exact = cases.Manufactured(tensors)
    mesh = box_mesh(exact.L, exact.L, exact.L, n, n, n)
    held = FACES if variant == "a" else FACES[:5]
    kwargs = dict(prescribed_displacement={f: cases.xyz(exact.u) for f in held},
                  prescribed_electric_potential={f: cases.xyz(exact.phi) for f in held},
                  body_force_density=cases.xyz(exact.body_force), free_charge_density=cases.xyz(exact.free_charge))
    if variant == "b":
        kwargs["traction"] = {"z1": cases.traction(exact.fields, "z1")}
        kwargs["surface_charge_density"] = {"z1": cases.surface_charge(exact.fields, "z1")}
    r = solve_piezoelectric_3d(mesh, **cases.material(voigt), element_order=order, **kwargs)
    return np.array(cases.errors(mesh, r, exact)), exact.L / n


def _orders(order, ns, variant):
    rows = [_solve(order, n, variant) for n in ns]
    errs = np.array([e for e, _h in rows])
    hs = np.array([h for _e, h in rows])
    rates = np.log(errs[-2] / errs[-1]) / np.log(hs[-2] / hs[-1])
    return errs, rates


def _check(order, ns, variant, record_property, *, assert_gate=True):
    errs, rates = _orders(order, ns, variant)
    record_property("errors_l2u_h1u_l2phi_h1phi", errs.tolist())
    record_property("orders", rates.tolist())
    l2, h1 = GATES[order]
    if assert_gate:
        assert rates[0] >= l2 and rates[2] >= l2, rates
        assert rates[1] >= h1 and rates[3] >= h1, rates


@pytest.mark.parametrize("variant", ["a", "b"])
def test_s5_p1(variant, record_property):
    _check(1, (4, 8, 16), variant, record_property)


@pytest.mark.parametrize("variant", ["a", "b"])
def test_s5_p2_coarse_report(variant, record_property):
    """n = 3, 6 only: reported, the registered gate needs n = 12 (slow)."""
    _check(2, (3, 6), variant, record_property, assert_gate=False)
