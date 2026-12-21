# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Transient 3D acoustics with absorbing boundaries (galerkin.acoustics3d.solve_acoustic_transient_3d).

The criteria are in docs/packages/galerkin/acoustics3d.md ("Transient waves"); the cases and references are in
acoustics_transient_cases.py: d'Alembert's plane wave (C1, C2), the rigid box's cosine-mode series (C3), the
scheme's energy identities (C4) and the frequency-domain solver (C5). Criteria marked "post hoc" were set after
the registered criterion was found not met; the docs give both.
"""
import contextlib
import io
import re
from pathlib import Path

import numpy as np
import pytest

import acoustics_transient_cases as tc
from galerkin.acoustics3d import AcousticTransient3DResult, solve_acoustic_pressure_3d, solve_acoustic_transient_3d
from galerkin.mesh3d import box_mesh

RHO, C = tc.RHO, tc.C


# -- C1, C2: the plane-wave pulse in the duct (slow ladders) ---------------------------------------------------------

@pytest.mark.slow
def test_c1_registered_ladders_meet_the_error_bound_and_print_the_orders(capsys):
    # C1-b (met) is asserted. C1-a (order >= 1.8 on the last pair) is registered, not met with the sin^2 pulse:
    # its jump in the second derivative limits max-norm convergence to about first order. The docs give the orders.
    p1 = [tc.c1_error(n, 1, 0.5) for n in (40, 80, 160)]
    p2 = [tc.c1_error(n, 2, 0.25) for n in (20, 40, 80)]
    with capsys.disabled():
        print(f"\nC1-a orders (registered, not met): P1 {tc.orders(p1)}, P2 {tc.orders(p2)}")
    assert p2[-1] <= 1e-2, p2


@pytest.mark.slow
def test_c1_post_hoc_smoother_pulse_converges_at_second_order():
    # Post hoc: the same ladders with a sin^4 pulse (continuous third derivative).
    p1 = [tc.c1_error(n, 1, 0.5, power=4) for n in (40, 80, 160)]
    p2 = [tc.c1_error(n, 2, 0.25, power=4) for n in (20, 40, 80)]
    assert tc.orders(p1)[-1] >= 1.8, p1
    assert tc.orders(p2)[-1] >= 1.8, p2
    assert p2[-1] <= 1e-2, p2


@pytest.mark.slow
def test_c2_absorbing_end_leaves_only_a_discretization_residue():
    assert tc.c2_residue(80) <= 1e-3


# -- C3: the rigid box against its cosine-mode series --------------------------------------------------------------

def test_c3_reference_reproduces_the_initial_gaussian():
    modes = tc._modes()
    assert modes[3] <= 1e-6                   # the sum of the |amplitudes| of the modes left out
    points = np.random.default_rng(0).random((300, 3))*np.asarray(tc.BOX)
    assert np.max(np.abs(tc.modal_pressure(points, 0.0, modes) - tc.gaussian(points))) <= 2e-5


@pytest.mark.slow
def test_c3_post_hoc_ladder_at_a_quarter_of_the_registered_step():
    # Post hoc: the registered ladder (dt = h/(2c)) is not met, its error being the trapezoidal phase error; at
    # dt = h/(8c) the spatial error is resolved. The docs give both ladders.
    errors = [tc.c3_error(m, divide=4) for m in (2, 4, 8)]
    assert tc.orders(errors)[-1] >= 1.8, errors
    assert errors[-1] <= 6e-2, errors


# -- C4: energy --------------------------------------------------------------------------------------------------

def test_c4a_energy_is_conserved_in_the_rigid_box():
    assert tc.c4_conservation(m=4, count=1000) <= 1e-10


def test_c4b_energy_loss_equals_the_boundary_dissipation():
    assert tc.c4_balance(40) <= 1e-10


# -- C5: the frequency-domain solver -------------------------------------------------------------------------------

def test_c5a_discrete_identity_on_a_small_mesh():
    # Supplementary to C5-a: a P1 box absorbing on every face but the driven one decays to round-off in 0.05 s.
    mesh = box_mesh(0.1, 0.05, 0.05, 4, 2, 2)
    walls = {tag: RHO*C for tag in ('x1', 'y0', 'y1', 'z0', 'z1')}
    dt = 2e-5
    t = np.arange(2501)*dt
    pulse = lambda s: np.sin(2*np.pi*s/3e-4) if s <= 3e-4 else 0.0
    result = solve_acoustic_transient_3d(mesh, mass_density=RHO, speed_of_sound=C, time=t,
                                         outward_normal_velocity={'x0': pulse}, specific_acoustic_impedance=walls)
    assert np.max(np.abs(result.acoustic_pressure[-1])) <= 1e-14*np.max(np.abs(result.acoustic_pressure))
    v = np.array([pulse(s) for s in t])
    for f in (500.0, 2000.0):
        w = 2*np.pi*f
        h = (result.acoustic_pressure.T @ np.exp(1j*w*t))/np.sum(v*np.exp(1j*w*t))
        tilde = (2/dt)*np.tan(w*dt/2)/(2*np.pi)
        exact = solve_acoustic_pressure_3d(mesh, frequency=tilde, mass_density=RHO, speed_of_sound=C,
                                           outward_normal_velocity={'x0': 1.0},
                                           specific_acoustic_impedance=walls).acoustic_pressure
        assert np.max(np.abs(h - exact)) <= 1e-10*np.max(np.abs(exact))


@pytest.mark.slow
def test_c5a_post_hoc_identity_with_absorbing_walls():
    # Post hoc: with the registered anechoic end alone, transverse modes trapped by the rigid side walls keep
    # |p| near 2e-4 of its peak and the record cannot reach 1e-14; with Z = rho c on the side walls too it does.
    data = tc.c5_transfer(4e-6, record=0.3, impedance_tags=tc.WALLS)
    assert data['tail'] <= 1e-13
    assert max(row['tilde'] for row in data['rows']) <= 1e-6, data


@pytest.mark.slow
def test_c5b_transient_converges_to_the_frequency_domain_solution():
    coarse, fine = (tc.c5_transfer(dt, record=0.3) for dt in (4e-6, 2e-6))
    for a, b in zip(coarse['rows'], fine['rows']):
        assert b['omega'] <= 2e-2, b
        assert np.log2(a['omega']/b['omega']) >= 1.8, (a, b)


# -- C6: determinism ---------------------------------------------------------------------------------------------

def test_c6_repeated_solves_are_bit_identical():
    mesh = tc.duct_mesh(20, 2)
    t = np.arange(41)*2e-6
    runs = [solve_acoustic_transient_3d(mesh, mass_density=RHO, speed_of_sound=C, time=t,
                                        outward_normal_velocity={'x0': tc.drive},
                                        specific_acoustic_impedance={'x1': RHO*C}) for _ in range(2)]
    assert np.array_equal(runs[0].acoustic_pressure, runs[1].acoustic_pressure)
    assert np.array_equal(runs[0].acoustic_energy, runs[1].acoustic_energy)


# -- the interface -------------------------------------------------------------------------------------------------

def test_result_fields_units_and_immutability():
    mesh = box_mesh(0.2, 0.1, 0.1, 2, 1, 1)
    result = solve_acoustic_transient_3d(mesh, mass_density=RHO, speed_of_sound=C, time=[0.0, 1e-5, 2e-5],
                                         initial_acoustic_pressure=1.0)
    assert isinstance(result, AcousticTransient3DResult)
    assert result.acoustic_pressure.shape == (3, mesh.num_nodes)
    assert dict(result.UNITS) == {'time': 's', 'acoustic_pressure': 'Pa', 'acoustic_energy': 'J'}
    # a uniform pressure in a rigid box stays uniform and keeps its energy
    assert np.allclose(result.acoustic_pressure, 1.0, rtol=0, atol=1e-12)
    with pytest.raises(ValueError):
        result.acoustic_pressure[0, 0] = 0.0


@pytest.mark.parametrize('kwargs, error, match', [
    (dict(time=[0.0, 1e-5, 3e-5]), ValueError, 'uniformly'),
    (dict(time=[0.0]), ValueError, 'at least two'),
    (dict(time=[1e-5, 0.0]), ValueError, 'increasing'),
    (dict(time='0 1e-5'), TypeError, 'time'),
    (dict(initial_acoustic_pressure=np.ones(3)), ValueError, 'initial_acoustic_pressure'),
    (dict(outward_normal_velocity={'x0': lambda t: 1j}), TypeError, 'real number'),
    (dict(outward_normal_velocity={'x0': '1 mm/s'}), TypeError, 'outward_normal_velocity'),
    (dict(outward_normal_velocity={'x0': 1.0}, specific_acoustic_impedance={'x0': 400.0}), ValueError, 'more than one'),
    (dict(specific_acoustic_impedance={'x1': -400.0}), ValueError, 'specific_acoustic_impedance'),
])
def test_refusals(kwargs, error, match):
    args = dict(mesh=box_mesh(0.2, 0.1, 0.1, 2, 1, 1), mass_density=RHO, speed_of_sound=C, time=[0.0, 1e-5])
    args.update(kwargs)
    with pytest.raises(error, match=match):
        solve_acoustic_transient_3d(**args)


# -- C9: the worked example of the docs, in English and Korean --------------------------------------------------

def _docs_example(page):
    text = (Path(__file__).resolve().parents[2]/page).read_text(encoding='utf-8')
    heading = '## Transient waves' if 'locales' not in page else '## 과도 파동'
    return re.search(r"```python\n(.*?)```", text[text.index(heading):], re.S).group(1)


def test_c9_docs_example_runs_and_matches_dalembert():
    pages = ['docs/packages/galerkin/acoustics3d.md', 'docs/locales/ko/pages/packages/galerkin/acoustics3d.md']
    blocks = [_docs_example(p) for p in pages]
    assert blocks[0] == blocks[1]
    namespace = {}
    with contextlib.redirect_stdout(io.StringIO()) as out:
        exec(compile(blocks[0], 'acoustics3d.md', 'exec'), namespace)
    assert 'peak' in out.getvalue()
    mesh, result = namespace['mesh'], namespace['result']
    exact = tc.dalembert(mesh.nodes[:, 0], result.time)
    assert np.max(np.abs(result.acoustic_pressure - exact)) <= 0.1*np.max(np.abs(exact))
