# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit dynamics with J2 plasticity (galerkin.explicit_dynamics3d, model=J2Plasticity): the nodal volume, the
stable step at a plastic state, inversion failures and rollback (fast). The criteria (P1 to P12) are in
docs/packages/galerkin/explicit_dynamics3d.md.
"""
import numpy as np
import pytest

from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import box_mesh

E, NU, RHO, SY = 200e3, 0.3, 1.0, 200.0
C = np.sqrt(E*(1 - NU)/((1 + NU)*(1 - 2*NU))/RHO)


def _compressed_cube(nodal, strain=0.01, n=3, outputs=21):
    m = box_mesh(1.0, 1.0, 1.0, n, n, n)
    rng = np.random.default_rng(5)
    inner = ~(np.isclose(m.nodes, 0.0) | np.isclose(m.nodes, 1.0)).any(axis=1)
    m.nodes[inner] += 0.08/n*rng.standard_normal((inner.sum(), 3))
    T = 40/C
    pd = {}
    for axis in range(3):
        pd.update({(int(k), axis): 0.0 for k in np.flatnonzero(np.isclose(m.nodes[:, axis], 0.0))})
    pd.update({(int(k), 0): (lambda t: -strain*t/T) for k in np.flatnonzero(np.isclose(m.nodes[:, 0], 1.0))})
    law = ed.J2Plasticity(SY, ed.LinearHardening(0.0), nodal_volume=nodal)
    r = ed.solve_explicit_dynamics_3d(m, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO,
                                      time=np.linspace(0, T, outputs), model=law, prescribed_displacement=pd,
                                      mass_proportional_damping_coefficient=0.5*C)
    return m, law, r, pd


@pytest.mark.parametrize("nodal", [False, True])
def test_the_step_bound_holds_at_a_plastic_state(nodal):
    # P7 (fast part): the estimate against the finite-difference tangent of the return from a plastic state
    m, law, r, pd = _compressed_cube(nodal)
    body = ed._PlasticBody(m, E, NU, RHO, law)
    u = r.displacement[-1]
    # replay the run's plastic state: the state of the body after the last output, rebuilt by one evaluation
    # with the committed state of a run continued to that point is not public, so drive the body by the path
    for k in range(1, len(r.time)):
        body.internal(r.displacement[k])
        body.commit()
    assert np.any(body.ep > 0)
    free = np.ones(3*m.num_nodes, bool)
    free[[3*node + c for node, c in pd]] = False
    eps = 1e-9
    columns = []
    base = u.ravel()
    for k in np.flatnonzero(free):
        du = np.zeros(base.size)
        du[k] = eps
        plus = body.internal((base + du).reshape(-1, 3), keep=False)[0].ravel()
        minus = body.internal((base - du).reshape(-1, 3), keep=False)[0].ravel()
        columns.append((plus - minus)[free]/(2*eps))
    stiffness = np.array(columns).T
    mass = np.repeat(body.mass, 3)[free]
    a = stiffness/np.sqrt(np.outer(mass, mass))
    lam = float(np.max(np.real(np.linalg.eigvals(0.5*(a + a.T)))))
    estimate = body.stable_step(u)
    true = 2/np.sqrt(lam)
    # the safety direction only; P7's lower bound (0.4) is judged on the P3 and P5 cases in the slow tests
    assert estimate <= true, (estimate, true, estimate/true)


def test_an_inverted_element_stops_the_nodal_variant_with_its_name():
    # amendment 1: an element with det F <= 0 stops the run with the element and the time
    m = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    centre = int(np.argmin(np.linalg.norm(m.nodes - 0.5, axis=1)))
    v = np.zeros((m.num_nodes, 3))
    v[centre, 0] = 50*C
    with pytest.raises(ed.ExplicitDynamicsError, match=r"element \d+ inverted \(det F <= 0\) in the step from t = ") as info:
        ed.solve_explicit_dynamics_3d(m, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO,
                                      time=np.linspace(0, 2/C, 3), model=ed.J2Plasticity(SY), initial_velocity=v)
    assert info.value.element is not None and info.value.result is not None
