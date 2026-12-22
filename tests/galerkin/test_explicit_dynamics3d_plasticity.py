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
    law = ed.J2Plasticity(yield_stress=SY, hardening=ed.LinearHardening(isotropic_hardening_modulus=0.0), nodal_volume=nodal)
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
                                      time=np.linspace(0, 2/C, 3), model=ed.J2Plasticity(yield_stress=SY), initial_velocity=v)
    assert info.value.element is not None and info.value.result is not None


def _cube_with_velocity(speed, strain, hardening):
    m = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    x1 = np.flatnonzero(np.isclose(m.nodes[:, 0], 1.0))
    pd = {}
    for axis in range(3):
        pd.update({(int(k), axis): 0.0 for k in np.flatnonzero(np.isclose(m.nodes[:, axis], 0.0))})
    pv = {(int(k), 0): -speed*C for k in x1}
    return ed.solve_explicit_dynamics_3d(m, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO,
                                         time=np.linspace(0, strain/(speed*C), 11),
                                         model=ed.J2Plasticity(yield_stress=SY, hardening=hardening), prescribed_displacement=pd,
                                         prescribed_velocity=pv, safety_factor=1.0)


@pytest.mark.parametrize("nodal", [False, True])
@pytest.mark.parametrize("hardening", [ed.LinearHardening(isotropic_hardening_modulus=2000.0), ed.VoceHardening(saturation_stress=80.0, saturation_rate=20.0, isotropic_hardening_modulus=500.0),
                                       ed.TabularHardening(equivalent_plastic_strain=[0.0, 0.01, 0.1], flow_stress=[SY, 240.0, 280.0])])
def test_the_plastic_work_closes_the_energy_balance(nodal, hardening):
    m = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    T = 40/C
    pd = {}
    for axis in range(3):
        pd.update({(int(k), axis): 0.0 for k in np.flatnonzero(np.isclose(m.nodes[:, axis], 0.0))})
    pd.update({(int(k), 0): (lambda t: -0.05*t/T) for k in np.flatnonzero(np.isclose(m.nodes[:, 0], 1.0))})
    r = ed.solve_explicit_dynamics_3d(m, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO,
                                      time=np.linspace(0, T, 21), model=ed.J2Plasticity(yield_stress=SY, hardening=hardening, nodal_volume=nodal),
                                      prescribed_displacement=pd, mass_proportional_damping_coefficient=0.5*C)
    work = abs(r.external_work[-1])
    # measured 1.05e-4 to 1.16e-4 of the work; the plastic work is most of it
    assert np.max(np.abs(r.energy_balance_error)) <= 1e-3*work
    assert 0.7*work < r.plastic_dissipated_energy[-1] < work
    assert np.all(np.diff(r.plastic_dissipated_energy) >= 0) and np.all(np.diff(r.equivalent_plastic_strain, axis=0) >= 0)
    assert r.equivalent_plastic_strain.shape == r.pressure.shape == (21, m.num_tets)


def test_a_rollback_restores_the_plastic_state():
    # P9-f: a cube compressed to 50 % at 0.02 c rolls back 6 times; without the restore of the plastic state the
    # balance is off by 0.63 of the work and the largest ep doubles (1.45 against 0.74)
    r = _cube_with_velocity(0.02, 0.5, ed.LinearHardening(isotropic_hardening_modulus=2000.0))
    assert r.rollback_count >= 1
    assert np.max(np.abs(r.energy_balance_error)) <= 1e-3*abs(r.external_work[-1])
    assert r.equivalent_plastic_strain[-1].max() < 1.0


def test_elastic_runs_carry_empty_plastic_fields():
    m = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    r = ed.solve_explicit_dynamics_3d(m, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO,
                                      time=np.linspace(0, 1/C, 3), initial_velocity=np.ones((m.num_nodes, 3)))
    assert r.plastic_dissipated_energy.shape == (3,) and not np.any(r.plastic_dissipated_energy)
    assert r.equivalent_plastic_strain.shape == r.pressure.shape == (3, 0)
