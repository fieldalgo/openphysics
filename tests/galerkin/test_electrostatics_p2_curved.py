# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Curved (isoparametric) P2 electrostatics: curved_edges with element_order=2.

The edges of tagged circular arcs get their midpoint node on the circle, so the
triangles along them are quadratic maps. References are closed forms written here:
the isolated sphere in open space (DtN arc and the sphere both curved), the planar
coax on an annulus, and the annulus area through a uniform free charge. Gates marked
"after" in docs/packages/galerkin/electrostatics_p2.md were set after a first
measurement run.
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0

from galerkin import Mesh, annulus_mesh, capacitance_matrix, solve_electrostatics

import test_electrostatics_open_boundary as open_space

AXI = "axisymmetric"
SPHERE = {"left": ((0.0, 0.0), 1.0), "right": ((0.0, 0.0), 2.0)}
ANNULUS = {"inner": ((0.0, 0.0), 1.0), "outer": ((0.0, 0.0), 3.0)}


def _orders(errors):
    return [np.log2(e0/e1) for e0, e1 in zip(errors, errors[1:])]


def _sphere_errors(curved, sizes=(2, 4, 8, 16)):
    exact = 4*np.pi*epsilon_0*2.0
    errors = []
    for n in sizes:
        result = open_space._sphere_charge(open_space._shell_mesh(1.0, 2.0, n), 2.0, element_order=2,
                                           curved_edges=curved)
        assert abs(result.charge["sphere"] - 2*result.stored_energy) < 1e-12*exact
        assert abs(result.charge["sphere"] + result.charge["infinity"]) < 1e-10*exact
        errors.append(abs(result.charge["sphere"]/exact - 1))
    return errors


def _annulus_errors(curved, sizes=(2, 4, 8, 16)):
    errors = []
    for n in sizes:
        mesh = annulus_mesh(1.0, 3.0, n, 4*n)
        C = capacitance_matrix(mesh, relative_permittivity=1.0, conductors={"inner": mesh.boundary["inner"]},
                               ground=mesh.boundary["outer"], element_order=2, curved_edges=curved)
        errors.append(abs(C[0, 0]/(2*np.pi*epsilon_0/np.log(3.0)) - 1))
    return errors


def test_curved_sphere_in_open_space_recovers_fourth_order():
    curved = _sphere_errors(SPHERE)
    straight = _sphere_errors(None, (8, 16))
    assert min(_orders(curved)) > 3.5 and curved[-1] < 5e-7, curved
    assert curved[-1] < straight[-1]/1000, (curved, straight)


def test_curved_annulus_coax_recovers_fourth_order():
    curved = _annulus_errors(ANNULUS)
    straight = _annulus_errors(None)
    assert min(_orders(curved)) > 3.8 and curved[-1] < 5e-6, curved
    assert max(_orders(straight)) < 3.2 and curved[-1] < straight[-1]/10, straight


def test_curved_triangles_integrate_the_annulus_area():
    errors = []
    for n in (2, 4, 8):
        mesh = annulus_mesh(1.0, 3.0, n, 4*n)
        result = solve_electrostatics(mesh, relative_permittivity=1.0, conductors={"inner": (mesh.boundary["inner"], 0.0)},
                                      ground=mesh.boundary["outer"], free_charge_density=1.0, element_order=2,
                                      curved_edges=ANNULUS)
        errors.append(abs(result.free_charge_per_depth/(8*np.pi) - 1))
        assert abs(sum(result.charge_per_depth.values()) + result.free_charge_per_depth) < 1e-10*8*np.pi
    assert min(_orders(errors)) > 3.6 and errors[-1] < 5e-6, errors


def test_jax_permittivity_carries_the_derivative():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    mesh = open_space._shell_mesh(1.0, 2.0, 3)

    def c(eps):
        return capacitance_matrix(mesh, relative_permittivity=eps, conductors={"s": mesh.boundary["left"]},
                                  coordinate_system=AXI, open_boundary="right", element_order=2,
                                  curved_edges=SPHERE)[0, 0]

    value, slope = jax.value_and_grad(c)(jax.numpy.asarray(3.0))
    assert abs(float(slope)*3.0/float(value) - 1) < 1e-12


def test_none_keeps_straight_sides_and_refusals():
    mesh = annulus_mesh(1.0, 3.0, 2, 8)
    kwargs = dict(relative_permittivity=1.0, conductors={"inner": (mesh.boundary["inner"], 1.0)},
                  ground=mesh.boundary["outer"])
    straight = solve_electrostatics(mesh, element_order=2, **kwargs)
    none = solve_electrostatics(mesh, element_order=2, curved_edges=None, **kwargs)
    assert np.array_equal(straight.electric_potential, none.electric_potential)
    assert np.array_equal(straight.residual_charge_per_depth, none.residual_charge_per_depth)
    with pytest.raises(ValueError, match="needs element_order=2"):
        solve_electrostatics(mesh, curved_edges=ANNULUS, **kwargs)
    with pytest.raises(ValueError, match="needs element_order=2"):
        capacitance_matrix(mesh, relative_permittivity=1.0, conductors={"inner": mesh.boundary["inner"]},
                           ground=mesh.boundary["outer"], curved_edges=ANNULUS)
    with pytest.raises(ValueError, match="is not a tag of mesh.boundary_edges"):
        solve_electrostatics(mesh, element_order=2, curved_edges={"nowhere": ((0, 0), 1.0)}, **kwargs)
    with pytest.raises(ValueError, match="must lie on its circle"):
        solve_electrostatics(mesh, element_order=2, curved_edges={"inner": ((0, 0), 1.1)}, **kwargs)
    for spec in ((0.0, 1.0), ((0, 0), -1.0), ((0, 0), np.nan), ((0, 0, 0), 1.0)):
        with pytest.raises(ValueError, match="curved_edges"):
            solve_electrostatics(mesh, element_order=2, curved_edges={"inner": spec}, **kwargs)
    with pytest.raises(ValueError, match="must map tags"):
        solve_electrostatics(mesh, element_order=2, curved_edges={}, **kwargs)
    bogus = Mesh(mesh.nodes, mesh.triangles, mesh.boundary,
                 {**mesh.boundary_edges, "chord": np.array([[int(mesh.boundary["inner"][0]),
                                                             int(mesh.boundary["inner"][2])]])})
    with pytest.raises(ValueError, match="not a mesh edge"):
        solve_electrostatics(bogus, element_order=2, curved_edges={"chord": ((0, 0), 1.0)}, **kwargs)
