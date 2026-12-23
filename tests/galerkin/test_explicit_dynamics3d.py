# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit finite-strain dynamics on linear tetrahedra (galerkin.explicit_dynamics3d).

The criteria were registered before the judged runs (docs/packages/galerkin/explicit_dynamics3d.md); the cases
and their references are in explicit_dynamics_cases.py. The slow tests run the judgement ladders.
"""
import contextlib
import io
import re
from pathlib import Path

import numpy as np
import pytest

import explicit_dynamics_cases as cases
from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import box_mesh


def _cube(n=2):
    return box_mesh(1.0, 1.0, 1.0, n, n, n)


# -- C13: the other models (C12, an independent assembly, is in test_crosscheck_skfem_explicit_dynamics3d.py) ----

def test_c13_mooney_rivlin_and_ogden():
    for name, row in cases.model_checks().items():
        assert row["force_vs_energy"] <= 1e-7, (name, row)
        assert row["tangent"] <= 1e-6, (name, row)
        assert row["spin"]["angular"] <= 1e-10 and row["spin"]["energy"] <= 1e-4, (name, row)


# -- C5-d, C5-e: the stable-step bound and the return to a checked state --------------------------------------------

def test_c5d_estimate_tangent_matches_finite_differences():
    assert cases.tangent_check()["worst"] <= 1e-6


def _graded_cube(n=5):
    # element sizes from about 0.008 to 0.5 of the side: x -> x^3 in each direction
    mesh = _cube(n)
    mesh.nodes[:] = mesh.nodes**3
    return mesh


@pytest.mark.parametrize("graded", [False, True])
@pytest.mark.parametrize("nu", [-0.5, 0.0, 0.3, 0.45])
def test_screened_stable_step_equals_the_full_maximum(nu, graded):
    # The Neo-Hookean screening bound is above every element's 9 x 9 value, and the screened search returns the
    # maximum of the generic route (tangent of hyperelasticity3d) over all elements: on a regular and a strongly
    # graded mesh, at rest, at random small and finite strains and at a 20 % stretch with a shear.
    rng = np.random.default_rng(11)
    mesh = _graded_cube() if graded else _cube(5)
    body = ed._Body(mesh, 1e6, nu, 1000.0, None)
    stretch = mesh.nodes @ np.array([[0.2, 0.05, 0.0], [0.0, -0.06, 0.0], [0.0, 0.0, -0.06]])
    h = np.min(body.volumes)**(1/3)
    for u in [amplitude*h*rng.standard_normal((mesh.num_nodes, 3)) for amplitude in (0.0, 1e-4, 0.01, 0.05)] + [
            stretch, stretch + 0.02*h*rng.standard_normal((mesh.num_nodes, 3))]:
        fast = np.concatenate([body.element_bounds(u, part) for part in body._parts()])
        assert np.all(body.screening_bounds(u) >= fast)
        screened = body.stable_step(u)
        body.neo_hookean = False
        generic = np.concatenate([body.element_bounds(u, part) for part in body._parts()])
        full = body.stable_step(u)
        f0, w0 = body.internal(u)
        body.neo_hookean = True
        f1, w1 = body.internal(u)
        assert np.max(np.abs(fast/generic - 1)) <= 1e-13
        assert abs(screened/full - 1) <= 1e-13 and screened == 2/np.sqrt(np.max(fast))
        # rounding against the stress scale (mu h^2 for a nodal force, mu V for the energy): at small strain both
        # are cancellations of larger terms
        assert np.max(np.abs(f1 - f0)) <= 1e-14*(np.max(np.abs(f0)) + 1e6*0.2**2)
        assert abs(w1 - w0) <= 1e-14*(abs(w0) + 1e6)


def test_c5e_fast_compression_returns_to_a_checked_state():
    row = cases.rollback_case()
    assert row["rollbacks"] >= 1, row


def test_equal_steps_keep_dense_outputs_stable():
    # Regression (found in the first judged run): shortening only the last step before each output excited the
    # highest mode and inverted an element after a few periods at a strain of 2e-4.
    row = cases.bar_vibration(40, periods=8, per_period=50)
    assert abs(row["vs_discrete"]) <= 1e-3, row


@pytest.mark.parametrize("a, b", [(1.05, 2.95), (1.0, 0.55)])
def test_unequal_output_intervals_keep_the_step_stable(a, b):
    # Regression (found after the first judged attempt): output intervals alternating 1.05 and 2.95 of the step
    # gave a periodic pattern of unequal steps that grew the energy 2e6 times on this bar.
    row = cases.alternating_outputs(a, b)
    assert row["growth"] <= 1.01 and row["energy"] <= 1e-3, row


def test_the_step_never_increases_in_a_large_vibration():
    # Registered after the first judged attempt: the estimate follows the strain of a large vibration, and a step
    # that followed it up and down grew K + W 1.026 times in these 30 periods. The step is now non-increasing.
    row = cases.large_vibration()
    assert row["growth"] <= 1.005, row
    assert np.all(np.diff(row["time_step"][1:]) <= 1e-12*row["time_step"][1]), row


def test_hermite_interpolation_orders_on_the_bar_mode():
    # The interpolation of outputs between two steps: fourth order in the step for u, third for v, on the exact
    # first axial mode of the bar, u = A sin(w t) sin(pi X / 2L).
    w = np.pi*cases.C_BAR/(2*cases.L_BAR)
    x = np.linspace(0.0, cases.L_BAR, 11)
    exact = lambda t: (np.sin(w*t)*np.sin(np.pi*x/2), w*np.cos(w*t)*np.sin(np.pi*x/2))
    errors = []
    for dt in (0.1/w, 0.05/w, 0.025/w):
        t0, q = 0.3/w, 0.37
        (u0, v0), (u1, v1), (ue, ve) = exact(t0), exact(t0 + dt), exact(t0 + q*dt)
        ui, vi = ed._hermite(u0, v0, u1, v1, dt, q)
        errors.append((np.max(np.abs(ui - ue)), np.max(np.abs(vi - ve))/w))
    eu, ev = np.array(errors).T
    assert np.all(np.log2(eu[:-1]/eu[1:]) >= 3.8) and np.all(np.log2(ev[:-1]/ev[1:]) >= 2.8), errors


def test_outputs_between_steps_are_interpolated_and_marked():
    # A list with a gap shorter than the step and an interval that is not a whole number of steps: those outputs
    # are interpolated, the steps stay equal, and the last output is landed on exactly.
    mesh = cases.bar_mesh(20)
    body = cases.body_of(mesh, cases.E_STEEL, 0.0, cases.RHO_STEEL)
    h = 0.9*body.stable_step(np.zeros((body.n, 3)))
    x0, _ = cases.face_dofs(mesh, 0, 0.0)
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, 0] = cases.V0*np.sin(np.pi*mesh.nodes[:, 0]/2)
    # 100 intervals of one step (the median, so the run's step is h), a gap of 0.3 h, then 20 intervals of 2.37 h
    times = np.unique(np.concatenate([np.arange(0, 101)*h, [100.3*h], np.arange(0, 21)*h*2.37 + 101*h,
                                      [160.0*h]]))
    ts = []
    r = ed._solve(mesh, youngs_modulus=cases.E_STEEL, poisson_ratio=0.0, mass_density=cases.RHO_STEEL, time=times,
                  initial_velocity=v0, prescribed_displacement={(int(k), c): 0.0 for k in x0 for c in (0, 1, 2)},
                  _hook=lambda t, u, v: ts.append(t))
    steps = np.diff(np.concatenate([[0.0], ts]))
    assert not r.interpolated[:101].any() and r.interpolated[101:-1].all() and not r.interpolated[-1]
    assert r.time[-1] == times[-1] and np.allclose(r.time, times, rtol=0, atol=0)
    assert np.all(np.diff(steps[:-3]) <= 1e-12*h) and np.all(steps <= h*(1 + 1e-12))
    # the interpolated states agree with the integrator's trajectory to the interpolation error
    assert np.max(np.abs(r.energy_balance_error))/np.max(r.kinetic_energy + r.strain_energy) <= 1e-3

# -- C8: stops and refusals --------------------------------------------------------------------------------------------

def _kwargs(**extra):
    out = dict(youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1000.0, time=[0.0, 1e-3])
    out.update(extra)
    return out


def test_a_node_in_no_tetrahedron_is_refused():
    # Regression (review of the first version): such a node has no mass, and a = 0/0 gave nan displacements
    # with only a RuntimeWarning.
    from galerkin.mesh3d import Mesh3D
    cube = _cube(2)
    mesh = Mesh3D(np.vstack([cube.nodes, [[5.0, 5.0, 5.0]]]), cube.tets, boundary=cube.boundary)
    with pytest.raises(ValueError, match=r"belong to no tetrahedron .*: 27;"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs())


def test_prescribed_displacement_history_is_not_evaluated_outside_the_run():
    # Regression (review of the first version): the history was evaluated before time[0] and after time[-1],
    # so a ramp starting at time[0] got half its velocity there and a bounded signal raised.
    mesh = _cube(2)
    t0, t1, rate = 0.25, 0.25 + 2e-3, 0.01
    top = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 1.0))]
    bottom = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))]
    def ramp(t):
        if not t0 <= t <= t1:
            raise ValueError(f"outside the measured range: {t!r}")
        return -rate*(t - t0)
    r = ed.solve_explicit_dynamics_3d(mesh, **_kwargs(time=np.linspace(t0, t1, 5)),
                                      prescribed_displacement={**{(k, 2): ramp for k in top},
                                                               **{(k, c): 0.0 for k in bottom for c in range(3)}})
    assert np.allclose(r.velocity[:, top, 2], -rate, rtol=1e-6, atol=0.0)

def test_c8_inverted_element_stops_with_the_last_valid_state():
    mesh = _cube(2)
    top = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 1.0))]
    bottom = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))]
    mu, lam = cases._lame(1e6, 0.3)
    cd = np.sqrt((lam + 2*mu)/1000.0)
    with pytest.raises(ed.ExplicitDynamicsError, match="inverted") as info:
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(time=[0.0, 2.0/(0.3*cd)]),
                                      prescribed_velocity={(k, 2): -0.3*cd for k in top},
                                      prescribed_displacement={(k, c): 0.0 for k in bottom for c in range(3)})
    error = info.value
    assert error.element is not None and error.result.time[-1] > 0
    last = error.result.displacement[-1]
    assert last.shape == (mesh.num_nodes, 3) and np.all(np.isfinite(last)) and np.all(np.diff(error.result.time) > 0)


@pytest.mark.parametrize("extra, match", [
    (dict(poisson_ratio=0.46), "not supported"),
    (dict(poisson_ratio=-1.0), "between -1 and 0.5"),
    (dict(time_step=1.0), "above the stable-step estimate"),
    (dict(time=[0.0, 0.0]), "strictly increasing"),
    (dict(time="0 1"), "time"),
    (dict(safety_factor=1.5), "safety_factor"),
    (dict(safety_factor=0.0), "safety_factor"),
    (dict(prescribed_displacement={(0, 0): 0.0}, prescribed_velocity={(0, 0): 0.0}), "both"),
    (dict(prescribed_displacement={(0, 3): 0.0}), "components"),
    (dict(initial_velocity=np.zeros((2, 3))), "initial_velocity"),
])
def test_c8_refusals(extra, match):
    with pytest.raises((ValueError, TypeError), match=match):
        ed.solve_explicit_dynamics_3d(_cube(1), **_kwargs(**extra))


def test_c8_fixed_step_above_a_later_estimate_stops():
    mesh = _cube(2)
    body = cases.body_of(mesh, 1e6, 0.3, 1000.0)
    est = body.stable_step(np.zeros((body.n, 3)))
    top = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 1.0))]
    bottom = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))]
    with pytest.raises(ed.ExplicitDynamicsError, match="above the stable-step estimate"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(time=[0.0, 400*est]), time_step=0.999*est,
                                      prescribed_displacement={**{(k, 2): (lambda t: -0.25*min(1.0, t/(200*est)))
                                                                  for k in top},
                                                               **{(k, c): 0.0 for k in bottom for c in range(3)}})


# -- C10: determinism -------------------------------------------------------------------------------------------------

def test_c10_repeated_runs_are_bit_identical():
    runs = [cases.bar_wave(20, "free", outputs=19) for _ in range(2)]
    assert runs[0] == {**runs[1], "seconds": runs[0]["seconds"]}


def test_result_is_read_only_with_units():
    mesh = _cube(1)
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, 0] = 0.1
    r = ed.solve_explicit_dynamics_3d(mesh, **_kwargs(), initial_velocity=v0)
    assert r.units["angular_momentum"] == "kg m^2/s" and r.units["impulse"] == "N s"
    with pytest.raises(ValueError):
        r.displacement[0, 0, 0] = 1.0
    assert np.allclose(r.linear_momentum, r.linear_momentum[0])          # free translation: momentum kept


# -- the judgement ladders (slow) ------------------------------------------------------------------------------------

@pytest.mark.slow
def test_c4_free_spinning_cube():
    row = cases.spinning()
    assert row["angular"] <= 1e-10 and row["linear"] <= 1e-12, row
    assert row["strain_over_K0"] <= 1e-4 and row["total"] <= 1e-4 and row["energy"] <= 1e-4, row


@pytest.mark.slow
@pytest.mark.parametrize("name", ["bar", "cube", "cube perturbed"])
def test_c5_critical_step(name):
    row = cases.critical(name)
    below, above = row["runs"][0.99], row["runs"][1.01]
    assert below["stopped"] is None and below["shadow_rise"] <= 1e-4, row
    assert above["stopped"] is not None or above["growth"] >= 1e6, row
    assert row["estimate"] <= row["dt_true"], row
    if name != "cube perturbed":
        assert row["ratio"] >= 0.5, row


@pytest.mark.slow
def test_c5b_damped_critical_step():
    row = cases.critical("cube", alpha_factor=0.1)
    assert row["runs"][0.99]["stopped"] is None and row["runs"][0.99]["shadow_rise"] <= 1e-4, row


@pytest.mark.slow
def test_c7c_long_undamped_run():
    assert cases.long_run()["drift"] <= 1e-4


# -- the worked example of the docs, English and Korean ---------------------------------------------------------------

def _docs_example(page):
    text = (Path(__file__).resolve().parents[2]/page).read_text(encoding="utf-8")
    return re.search(r"```python\n(.*?)```", text, re.S).group(1)


def test_docs_example_runs():
    pages = ["docs/packages/galerkin/explicit_dynamics3d.md",
             "docs/locales/ko/pages/packages/galerkin/explicit_dynamics3d.md"]
    blocks = [_docs_example(p) for p in pages]
    assert blocks[0] == blocks[1]
    namespace = {}
    with contextlib.redirect_stdout(io.StringIO()) as out:
        exec(compile(blocks[0], "explicit_dynamics3d.md", "exec"), namespace)
    assert "peak far-end velocity" in out.getvalue()
    far = np.flatnonzero(namespace["mesh"].nodes[:, 0] == 1.0)
    assert abs(namespace["result"].velocity[:, far, 0].max()/1.0 - 1) <= 0.1


# -- EnergyBalanceWarning ----------------------------------------------------------------------------------------------

def _caught(run):
    import warnings
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = run()
    return result, [w for w in caught if issubclass(w.category, ed.EnergyBalanceWarning)]


def test_the_energy_warning_names_d15_whose_pairs_lose_energy_at_the_rim():
    # D15: two 0.1 m cubes (4 x 4 x 4 cells) meet at 2 % of the bar speed; pairs dropped at the rim while penetrated
    # leave 2.9 % of K0 in the balance, which the run names
    import explicit_pair_contact_cases as pc
    a, b = box_mesh(0.1, 0.1, 0.1, 4, 4, 4), box_mesh(0.1, 0.1, 0.1, 4, 4, 4)
    mesh, (_, ob) = pc.join((a, (0, 0, 0), "a"), (b, (0.1 + 1e-4, 0, 0), "b"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:ob, 0], v0[ob:, 0] = 1.0, -1.0
    r, warned = _caught(lambda: ed.solve_explicit_dynamics_3d(
        mesh, youngs_modulus=1e7, poisson_ratio=0.3, mass_density=1000.0,
        time=np.linspace(0.0, 0.5e-4 + 3*0.1/100.0, 61), initial_velocity=v0,
        contact={("a_x1", "b_x0"): ed.SurfacePair3D()}))
    ratio = np.max(np.abs(r.energy_balance_error))/r.kinetic_energy[0]
    assert ratio > 0.02
    assert len(warned) == 1 and "above ENERGY_BALANCE_LEVEL = 0.001" in str(warned[0].message)


def test_the_energy_warning_is_silent_on_a_closed_balance():
    mesh = box_mesh(1.0, 0.1, 0.1, 20, 2, 2)
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, 1] = np.sin(np.pi*mesh.nodes[:, 0])         # 1 m/s: strains of about 2e-4, above W's rounding
    r, warned = _caught(lambda: ed.solve_explicit_dynamics_3d(
        mesh, youngs_modulus=2e11, poisson_ratio=0.3, mass_density=7800.0, time=np.linspace(0.0, 2e-4, 5),
        initial_velocity=v0))
    assert not warned and r.energy_balance_status == "judged"
    assert r.largest_energy_balance_error <= 1e-3*r.energy_scale
    assert r.largest_energy_balance_error >= np.max(np.abs(r.energy_balance_error))     # every step, not the outputs


def test_a_body_at_rest_is_not_judged_and_says_so():
    # at rest the error and the scale are rounding of the same size, below the rounding floor
    mesh = box_mesh(1.0, 0.1, 0.1, 20, 2, 2)
    r, warned = _caught(lambda: ed.solve_explicit_dynamics_3d(
        mesh, youngs_modulus=2e11, poisson_ratio=0.3, mass_density=7800.0, time=[0.0, 1e-4],
        initial_displacement=1e-30*np.ones((mesh.num_nodes, 3))))
    assert not warned and r.energy_balance_status == "not judged: below rounding"


def test_a_run_at_a_strain_of_1e_9_with_a_wrong_balance_is_judged_and_warns(monkeypatch):
    # the rounding floor is far below a strain of 1e-9 (100 eps x the coordinates over the cell height): a ring-down
    # at that strain is judged; its internal force is made 1 % too large, so its balance is wrong on purpose
    internal = ed._Body.internal
    monkeypatch.setattr(ed._Body, "internal", lambda self, u: (lambda f, w: (1.01*f, w))(*internal(self, u)))
    mesh = box_mesh(1.0, 0.1, 0.1, 20, 2, 2)
    c = np.sqrt(2e11/7800.0)
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, 1] = 1e-9*c*np.sin(np.pi*mesh.nodes[:, 0])
    r, warned = _caught(lambda: ed.solve_explicit_dynamics_3d(
        mesh, youngs_modulus=2e11, poisson_ratio=0.3, mass_density=7800.0, time=np.linspace(0.0, 2e-4, 5),
        initial_velocity=v0))
    assert r.energy_balance_status == "judged" and len(warned) == 1
