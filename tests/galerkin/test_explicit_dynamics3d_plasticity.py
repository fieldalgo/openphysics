# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit dynamics with J2 plasticity (galerkin.explicit_dynamics3d, model=J2Plasticity): the nodal volume, the
stable step at a plastic state, inversion failures and rollback (fast). The criteria (P1 to P12) are in
docs/packages/galerkin/explicit_dynamics3d.md.
"""
import numpy as np
import pytest

from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import Mesh3D, box_mesh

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


def _two_region_bar(n=4):
    m = box_mesh(2.0, 1.0, 1.0, 2*n, n, n)
    centre = m.nodes[m.tets].mean(axis=1)
    regions = (centre[:, 0] > 1.0).astype(int)
    return Mesh3D(m.nodes, m.tets, regions=regions, region_names=["soft", "stiff"], tagged_faces=m.tagged_faces)


def _interface_residual(group_by_region=True):
    # nu = 0: Hencky gives tau = 2 mu ln F per axis, so F = diag(lambda_r, 1, 1) is a uniaxial-strain state; the
    # stretches are chosen so that the nominal stress E ln lambda / lambda is the same on both sides, which is an
    # exact equilibrium of the bar (elastic: the yield stress is far away)
    mesh = _two_region_bar()
    E = {"soft": 1e9, "stiff": 4e9}
    target = -E["soft"]*np.log(0.99)/0.99
    lam = {"soft": 0.99}
    lo, hi = 0.9, 1.0
    for _ in range(200):
        mid = 0.5*(lo + hi)
        if -E["stiff"]*np.log(mid)/mid > target:
            lo = mid
        else:
            hi = mid
    lam["stiff"] = 0.5*(lo + hi)
    x = mesh.nodes[:, 0]
    u = np.zeros((mesh.num_nodes, 3))
    u[:, 0] = np.where(x <= 1.0, (lam["soft"] - 1)*x, (lam["soft"] - 1) + (lam["stiff"] - 1)*(x - 1.0))
    law = ed.J2Plasticity(yield_stress=1e15)
    body = ed._PlasticBody(mesh, E, 0.0, 1000.0, law)
    if not group_by_region:
        # P9-g: the nodal volume ratio pooled over every region at a node
        pooled = ed._PlasticBody(Mesh3D(mesh.nodes, mesh.tets), E["soft"], 0.0, 1000.0, law)
        body.corner, body.group_node = pooled.corner, pooled.group_node
        body.group_volume = pooled.group_volume
        body.group_bulk = np.bincount(body.corner.ravel(), weights=np.repeat(body.volumes*body.bulk/4, 4),
                                      minlength=len(body.group_volume))/body.group_volume
    f, _ = body.internal(u, keep=False)
    interior = ~(np.isclose(x, 0.0) | np.isclose(x, 2.0))
    scale = target*(1.0/(2*4))**2            # the nominal stress times a face area of one cell
    return float(np.max(np.abs(f[interior, 0]))/scale)


def test_p10c_the_nodal_volume_keeps_regions_apart_at_an_interface():
    # P10-c: the two-region bar in exact uniaxial equilibrium; with the nodal volume ratio per (node, region) the
    # interior nodes, interface included, carry no force
    assert _interface_residual() <= 1e-10
    # P9-g: pooled over the regions, the interface nodes are out of balance
    assert _interface_residual(group_by_region=False) > 1e-3


def test_p12_repeated_plastic_runs_are_bit_identical():
    runs = [_cube_with_velocity(0.02, 0.2, ed.VoceHardening(saturation_stress=80.0, saturation_rate=20.0))
            for _ in range(2)]
    for name in ("displacement", "velocity", "energy_balance_error", "plastic_dissipated_energy",
                 "equivalent_plastic_strain", "pressure", "reaction_force"):
        assert np.array_equal(getattr(runs[0], name), getattr(runs[1], name)), name


def test_docs_plasticity_example_runs():
    # the third python block of the English and the Korean page: a coarse copper bar hitting a rigid wall
    import contextlib
    import io
    import re
    from pathlib import Path
    pages = ["docs/packages/galerkin/explicit_dynamics3d.md",
             "docs/locales/ko/pages/packages/galerkin/explicit_dynamics3d.md"]
    root = Path(__file__).resolve().parents[2]
    blocks = [re.findall(r"```python\n(.*?)```", (root/p).read_text(encoding="utf-8"), re.S)[2] for p in pages]
    assert blocks[0] == blocks[1]
    namespace = {}
    with contextlib.redirect_stdout(io.StringIO()) as out:
        exec(compile(blocks[0], "explicit_dynamics3d.md", "exec"), namespace)
    assert "length" in out.getvalue()
    result = namespace["result"]
    assert result.equivalent_plastic_strain[-1].max() > 1.0 and result.plastic_dissipated_energy[-1] > 0


def test_p9d_the_step_bound_keeps_its_volumetric_part_on_an_elastic_box():
    # post hoc, after the judgement: injection P9-d (the volumetric term zeroed in the step bound) gave 0.66 of the
    # true step on the collapsed cylinder, still safe. On an elastic box at nu = 0.45 the volumetric stiffness sets
    # the top frequency, and the injected bound gives 1.69 times the true step; the clean bound gives 0.52.
    from explicit_plasticity_cases import step_check
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    body = ed._PlasticBody(mesh, 200e9, 0.45, 7800.0, ed.J2Plasticity(yield_stress=1e9))
    u = 1e-4*np.random.default_rng(3).standard_normal((mesh.num_nodes, 3))
    with np.errstate(over="ignore", invalid="ignore"):
        r = step_check(body, u, [])
    assert not np.any(body.ep > 0)
    assert 0.4 <= r["ratio"] <= 1.0


def test_an_initial_displacement_beyond_yield_is_returned_at_the_start():
    # review: the first return of an initial displacement beyond yield was booked in the first step, against a start
    # energy that held only its elastic part (1.959 J of 8.60 J off), and equivalent_plastic_strain[0] was 0. The
    # return is now committed at time[0]: ep[0] > 0 and the books close from there
    m = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    law = ed.J2Plasticity(yield_stress=1e4, hardening=ed.LinearHardening(isotropic_hardening_modulus=1e5))
    u0 = 0.02*m.nodes*[1.0, -0.5, -0.5]                                  # 2 % stretch, far beyond yield
    r = ed.solve_explicit_dynamics_3d(m, youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1000.0,
                                      time=np.linspace(0.0, 2e-3, 5), initial_displacement=u0, model=law)
    assert r.equivalent_plastic_strain[0].min() > 0
    # 7.1e-4 J here (four steps at the stability bound); the old code was off by the first return's work, 108.7 J
    assert np.max(np.abs(r.energy_balance_error)) <= 1e-4*(r.kinetic_energy.max() + r.strain_energy.max())


@pytest.mark.parametrize("nodal", [False, True])
def test_the_step_estimate_forms_the_whole_mesh_once_and_the_chunks_agree(nodal, monkeypatch):
    # review item 3: the estimate went chunk by chunk and formed the gradient and the nodal volume ratio of the
    # whole mesh for every chunk. It now forms them once; the chunked bound equals the bound of each element
    # evaluated on its own, to the bit.
    m, law, r, _ = _compressed_cube(nodal)
    body = ed._PlasticBody(m, E, NU, RHO, law)
    for k in range(1, len(r.time)):
        body.internal(r.displacement[k])
        body.commit()
    u = r.displacement[-1]
    monkeypatch.setattr(ed, "_CHUNK", 7)
    calls = []
    gradient = body._gradient
    monkeypatch.setattr(body, "_gradient", lambda v: calls.append(1) or gradient(v))
    estimate = body.stable_step(u)
    assert len(calls) == 1
    whole = body.element_bounds(u)
    assert estimate == 2.0/np.sqrt(float(np.max(whole)))
    one = np.array([body.element_bounds(u, slice(e, e + 1))[0] for e in range(len(m.tets))])
    assert np.array_equal(one, whole)


def test_a_bad_model_is_refused_with_j2_plasticity_named():
    # review item 4: the error text lists every model the solve takes
    m = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    with pytest.raises(TypeError, match=r"J2Plasticity\(\.\.\.\)"):
        ed.solve_explicit_dynamics_3d(m, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO, time=[0.0, 1e-3],
                                      model="j2")


@pytest.mark.parametrize("nodal", [False, True])
def test_the_screening_bound_is_above_every_element_and_keeps_the_estimate(nodal):
    # piece E (registered 2026-12-23), CB1 and CB2 on a plastic state: the cheap bound is at least each element's
    # 9 x 9 value, and the screened estimate is the exhaustive maximum to the bit
    m, law, r, _ = _compressed_cube(nodal)
    body = ed._PlasticBody(m, E, NU, RHO, law)
    for k in range(1, len(r.time)):
        body.internal(r.displacement[k])
        body.commit()
    assert np.any(body.ep > 0)
    u = r.displacement[-1]
    h = body._gradient(u)
    j = 1.0 + ed.jacobian_excess(h)
    _, _, p_bar, second = body._volumetric(j)
    fields = (h, j, p_bar, second)
    exact = body.element_bounds(u, slice(None), fields)
    cheap = body.screening_bounds(u, fields)
    assert np.all(cheap >= exact), float(np.min(cheap/exact))
    assert body.stable_step(u) == 2.0/np.sqrt(float(np.max(exact)))


@pytest.mark.parametrize("nodal", [False, True])
def test_the_plain_element_warns_of_locking_once_it_yields(nodal):
    # review of the J2 documents (2026-12-23): nodal_volume=False gave a Taylor foot spread of 1.59 mm against
    # 4.18 mm without a word on locking
    import warnings
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _compressed_cube(nodal)
    locking = [w for w in caught if issubclass(w.category, ed.PlasticLockingWarning)]
    assert len(locking) == (0 if nodal else 1), [str(w.message) for w in caught]
    if not nodal:
        assert "nodal_volume=True" in str(locking[0].message)
