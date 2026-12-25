# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``capacitance_matrix_3d(element_order=2)``: quadratic tetrahedra against closed forms and the linear path.

Pre-registered 2026-12-25, before any code or measurement (openphysics-lab
notes/galerkin-p2-capacitance-3d-2026-12-25/00-preregistration.md):
- P2-1: the EC2 layered plate within 1e-12 of refsol.layered_plate_capacitance (the field is linear, so exact).
- P2-2: with a real permittivity the order-1 space with its held values is a subspace of the order-2 one, so every
  diagonal entry of order 2 is at most the one of order 1 times (1 + 1e-12): the EC4 two-shell matrix and the three
  concentric-sphere meshes of P2-4.
- P2-4: concentric spheres a = 0.5 m, b = 1.0 m, eps 2 (meshloom, h = 0.2, 0.14, 0.1) against
  refsol.concentric_sphere_capacitance: the observed order of the order-2 error between the two finest meshes is at
  least 1.5 (a polyhedral boundary limits it to O(h^2)). The order-1 errors and orders are printed only.
- P2-5: solver="amg-pcg" and the direct solve agree to 1e-9 of max|C| on the EC4 two shells.
- P2-6: element_order=1 given explicitly is bit for bit the call without it.
- P2-7: refusals (element_order 3, 0, "2", True, 2.0; order 2 with a shared_factor), and a doctored order-2 stiffness
  is refused by the energy route.
P2-3 (scikit-fem, same mesh) is in test_crosscheck_skfem_electrostatics3d_p2.py.
"""
import math

import numpy as np
import pytest
from galerkin import electrostatics3d as es3
from galerkin.electrostatics3d import ElectrostaticFactor3D, capacitance_matrix_3d
from refsol import electrostatics as ref

import test_electrostatics3d as ec

SPHERE_H = (0.2, 0.14, 0.1)


def two_shells(order, solver="direct"):
    mesh, nodes = ec.shells()
    return capacitance_matrix_3d(mesh, relative_permittivity=ec.SHELL_EPS, ground=nodes["sphere2"], solver=solver,
                                 conductors={"inner": nodes["sphere0"], "middle": nodes["sphere1"]},
                                 element_order=order)


def concentric(h, order):
    mesh, nodes = ec.shells(h, radii=(0.5, 1.0))
    return capacitance_matrix_3d(mesh, relative_permittivity=2.0, conductors={"inner": nodes["sphere0"]},
                                 ground=nodes["sphere1"], element_order=order)[0, 0]


def test_p2_1_layered_plate_is_exact():
    mesh, bottom, top, eps = ec.plate()
    C = capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"bottom": bottom}, ground=top,
                              element_order=2)
    exact = ref.layered_plate_capacitance(thickness=[ec.H1, ec.H2], relative_permittivity=[ec.EPS1, ec.EPS2],
                                          length=[1.0, 1.0])
    assert C.shape == (1, 1)
    assert abs(C[0, 0] - exact) <= 1e-12 * exact


def test_p2_2_order_two_is_below_order_one_on_the_two_shells():
    linear, quadratic = two_shells(1), two_shells(2)
    assert np.all(np.diag(quadratic) <= np.diag(linear) * (1 + 1e-12))
    assert np.allclose(quadratic, quadratic.T, rtol=0, atol=1e-12 * np.max(np.abs(quadratic)))


def test_p2_2_p2_4_concentric_spheres_converge():
    exact = ref.concentric_sphere_capacitance(position=[0.5, 1.0], relative_permittivity=2.0)
    errors = {}
    for h in SPHERE_H:
        linear, quadratic = concentric(h, 1), concentric(h, 2)
        assert quadratic <= linear * (1 + 1e-12)                                  # P2-2
        errors[h] = (linear / exact - 1, quadratic / exact - 1)
        print(f"P2-4 h={h}: order 1 {errors[h][0]:+.3e}, order 2 {errors[h][1]:+.3e}")
    (h1, (l1, q1)), (h2, (l2, q2)) = list(errors.items())[-2:]
    rate = lambda a, b: math.log(abs(a) / abs(b)) / math.log(h1 / h2)
    print(f"P2-4 observed order: order 1 {rate(l1, l2):.2f}, order 2 {rate(q1, q2):.2f}")
    assert rate(q1, q2) >= 1.5


def test_p2_5_amg_pcg_agrees_with_the_direct_solve():
    pytest.importorskip("pyamg")
    direct, iterated = two_shells(2), two_shells(2, solver="amg-pcg")
    assert np.max(np.abs(iterated - direct)) <= 1e-9 * np.max(np.abs(direct))


def test_p2_6_order_one_given_explicitly_is_the_default_bit_for_bit():
    mesh, nodes = ec.shells()
    kwargs = dict(relative_permittivity=ec.SHELL_EPS, ground=nodes["sphere2"],
                  conductors={"inner": nodes["sphere0"], "middle": nodes["sphere1"]})
    assert np.array_equal(capacitance_matrix_3d(mesh, **kwargs), capacitance_matrix_3d(mesh, element_order=1, **kwargs))


@pytest.mark.parametrize("order, error", [(3, ValueError), (0, ValueError), ("2", TypeError), (True, TypeError),
                                          (2.0, TypeError)])
def test_p2_7_element_order_refusals(order, error):
    mesh, bottom, top, eps = ec.plate()
    with pytest.raises(error, match="element_order"):
        capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"b": bottom}, ground=top,
                              element_order=order)


def test_p2_7_order_two_refuses_a_shared_factor():
    mesh, bottom, top, eps = ec.plate()
    with pytest.raises(ValueError, match="shared_factor is not available with element_order=2"):
        capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"b": bottom}, ground=top,
                              element_order=2, shared_factor=ElectrostaticFactor3D())


def test_p2_7_a_doctored_stiffness_is_refused_by_the_energy_route(monkeypatch):
    mesh, bottom, top, eps = ec.plate()
    assemble = es3._p2._p2.assemble
    monkeypatch.setattr(es3._p2._p2, "assemble", lambda quad, local: 1.01 * assemble(quad, local))
    with pytest.raises(ValueError, match="energy and charge routes disagree"):
        capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"b": bottom}, ground=top, element_order=2)
