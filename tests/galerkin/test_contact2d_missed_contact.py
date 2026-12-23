# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact2d: a contact patch between the slave nodes, or on one or two of them, is refused or reported.

A rigid cylinder (R = 50 mm) pressed 5 um into a block of 8 x 4 mm, midway between two nodes. At h = 0.05 mm the force
is 2884 N/m.
"""
import warnings

import numpy as np
import pytest

from galerkin.contact2d import (CoarseContactWarning, ContactLoadStep2D, ContactPair2D, ElasticBody2D, MissedContactError,
                                MissedContactWarning, RigidSurface2D, solve_frictional_contact_2d,
                                solve_frictionless_contact_2d, solve_large_sliding_contact_2d,
                                solve_large_sliding_frictional_contact_2d)
from galerkin.mesh import rectangle_mesh

MM, UM, R = 1e-3, 1e-6, 50e-3


def frictionless(steps):
    return [solve_frictionless_contact_2d(steps[-1].bodies, steps[-1].contact_pairs, plane="strain")]


SOLVERS = {
    "frictionless": frictionless,
    "friction": lambda s: solve_frictional_contact_2d(s, plane="strain", friction_coefficient=.3).steps,
    "friction dual": lambda s: solve_frictional_contact_2d(s, plane="strain", friction_coefficient=.3,
                                                           multipliers="dual").steps,
    "large": lambda s: solve_large_sliding_contact_2d(s, plane="strain").steps,
    "large friction": lambda s: solve_large_sliding_frictional_contact_2d(s, plane="strain", friction_coefficient=.3).steps,
}


def press(h, down=5 * UM, *, solver="frictionless", path=(1.0,), gap=0.0):
    """Force (N/m) at every step."""
    mesh = rectangle_mesh(8 * MM, 4 * MM, round(8 * MM / h), round(4 * MM / h))
    held = {(int(k), c): 0.0 for k in np.unique(mesh.boundary_edges["bottom"]) for c in (0, 1)}
    body = ElasticBody2D(mesh, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=held)
    x = np.linspace(-6 * MM, 6 * MM, 241)
    arc = np.c_[4 * MM + h / 2 + x, 4 * MM + gap + R - np.sqrt(R**2 - x**2)]
    steps = [ContactLoadStep2D([body], [ContactPair2D((0, "top"), RigidSurface2D(arc, prescribed_displacement=[0, -down * s]))])
             for s in path]
    return [abs(s.contact[0].contact_force_per_depth[1]) for s in SOLVERS[solver](steps)]


@pytest.mark.parametrize("solver", SOLVERS)
def test_every_solver_refuses_a_cylinder_pressed_between_the_nodes(solver):
    with pytest.raises(MissedContactError, match="contact force is 0 N.*overlap by .* near .0.005, 0.004. m"):
        press(2 * MM, solver=solver, path=(.5, 1.0) if solver != "friction dual" else (.1, .2))


@pytest.mark.parametrize("solver", ["friction", "large", "large friction"])
def test_a_step_without_contact_is_named_when_a_later_one_finds_it(solver):
    with pytest.warns() as caught:
        forces = press(1 * MM, solver=solver, path=(.2, 1.0))
    assert forces[0] == 0 < forces[1] < 0.5 * 2884
    assert [w.category for w in caught] == [MissedContactWarning]*2
    assert "without force but with an overlap: 0)" in str(caught[0].message) and "step 1" in str(caught[1].message)


def test_two_nodes_are_reported_and_a_resolved_or_open_contact_is_silent():
    with pytest.warns(MissedContactWarning, match="part of the contact is missed: with 2 active slave nodes.* overlap by 4.1e-06 m"):
        assert press(1 * MM)[0] == pytest.approx(1005, rel=0.05)
    with pytest.warns(CoarseContactWarning, match="2 active nodes") as caught:             # hardly any overlap is left
        press(.25 * MM)
    assert len(caught) == 1
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert press(.1 * MM)[0] == pytest.approx(2884, rel=0.02)
        assert press(2 * MM, .5 * UM, gap=1 * UM)[0] == 0


def test_an_overlap_drawn_into_the_geometry_is_reported():
    with pytest.warns(MissedContactWarning, match="overlap by 5e-06 m .* closing by 0 m"):
        press(2 * MM, 0.0, gap=-5 * UM)


@pytest.mark.parametrize("solver", SOLVERS)
def test_a_master_beside_the_slave_is_reported(solver):
    """A segment beside the block: no slave edge faces it, so no motion can make a force."""
    mesh = rectangle_mesh(8 * MM, 4 * MM, 8, 4)
    held = {(int(k), c): 0.0 for k in np.unique(mesh.boundary_edges["bottom"]) for c in (0, 1)}
    body = ElasticBody2D(mesh, youngs_modulus=1e9, poisson_ratio=.3, prescribed_displacement=held)
    beside = RigidSurface2D([[9 * MM, 4 * MM], [12 * MM, 4 * MM]], prescribed_displacement=[0, -1 * MM])
    with pytest.warns(MissedContactWarning, match="no part of the slave surface faces the master surface") as caught:
        SOLVERS[solver]([ContactLoadStep2D([body], [ContactPair2D((0, "top"), beside)])])
    assert len(caught) == 1
