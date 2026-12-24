# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit dynamics with rigid contact surfaces (galerkin.explicit_dynamics3d): refusals, the step bound with
contact springs, rollback, and the result fields.

The criteria (K1 to K13) are in docs/packages/galerkin/explicit_dynamics3d.md; the cases and their references are in
explicit_contact_cases.py. The slow ladders are in test_explicit_dynamics3d_contact_ladders.py.
"""
import contextlib
import io
import re
import warnings
from pathlib import Path

import numpy as np
import pytest

import explicit_contact_cases as cases
from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import Mesh3D, box_mesh


def _cube(n=2):
    return box_mesh(1.0, 1.0, 1.0, n, n, n)


def _kwargs(**extra):
    out = dict(youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1000.0, time=[0.0, 1e-3])
    out.update(extra)
    return out


# -- K7-c: Weyl's bound with several surfaces on one node ---------------------------------------------------------

@pytest.mark.parametrize("coincident", [False, True])
def test_k7c_the_bound_covers_nodes_on_two_planes(coincident):
    row = cases.corner_bound(coincident)
    assert row["ratio"] <= 1.0, row


# -- K13: a return to a checked state while a node sticks --------------------------------------------------------

def test_k13_rollback_restores_the_contact_state():
    row = cases.rollback_stick()
    assert row["rollbacks"] >= 1 and row["energy"] <= 1e-3, row


# -- K8: refusals and stops ----------------------------------------------------------------------------------------

def test_k8_an_initially_penetrating_state_is_refused_with_its_nodes():
    mesh = _cube()
    plane = ed.RigidPlane3D([0.0, 0.0, 1e-3], [0.0, 0.0, 1.0])
    with pytest.raises(ValueError, match=r"penetrates a rigid surface at contact node\(s\) 0, 3, 6, 9"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(contact={"z0": plane}))


def test_k8_a_contact_node_with_every_component_prescribed_is_refused():
    mesh = _cube()
    z0 = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))]
    with pytest.raises(ValueError, match="all three components prescribed"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(
            contact={"z0": ed.RigidPlane3D([0.0, 0.0, -1.0], [0.0, 0.0, 1.0])},
            prescribed_displacement={(z0[0], c): 0.0 for c in range(3)}))


@pytest.mark.parametrize("make, match", [
    (lambda: ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 0.0]), "normal must not be zero"),
    (lambda: ed.RigidPlane3D([0.0, 0.0, np.nan], [0.0, 0.0, 1.0]), "finite"),
    (lambda: ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], friction_coefficient=-0.1), "friction_coefficient"),
    (lambda: ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], friction_coefficient=np.inf),
     "friction_coefficient"),
    (lambda: ed.RigidSphere3D([0.0, 0.0, 0.0], radius=0.0), "radius"),
    (lambda: ed.RigidSphere3D([0.0, 0.0, 0.0], radius=-1.0), "radius"),
    (lambda: ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], displacement=[0.0, 1.0]), "three components"),
])
def test_k8_bad_surfaces_are_refused(make, match):
    with pytest.raises(ValueError, match=match):
        make()


@pytest.mark.parametrize("make", [
    lambda: ed.RigidPlane3D("0 0 0", [0.0, 0.0, 1.0]),
    lambda: ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], friction_coefficient="0.3"),
    lambda: ed.RigidSphere3D([0.0, 0.0, 0.0], radius="1 m"),
])
def test_k8_text_is_refused(make):
    with pytest.raises(TypeError):
        make()


@pytest.mark.parametrize("extra, match", [
    (dict(contact={"nope": ed.RigidPlane3D([0.0, 0.0, -1.0], [0.0, 0.0, 1.0])}), "nonempty exterior face tag"),
    (dict(contact={"z0": "plane"}), "RigidPlane3D or RigidSphere3D"),
    (dict(contact={"z0": []}), "holds no surface"),
    (dict(contact=[1, 2]), "must map exterior face tags"),
    (dict(contact={"z0": ed.RigidPlane3D([0.0, 0.0, -1.0], [0.0, 0.0, 1.0])}, contact_penalty_factor=0.0),
     "contact_penalty_factor"),
    (dict(contact={"z0": ed.RigidPlane3D([0.0, 0.0, -1.0], [0.0, 0.0, 1.0])}, contact_penalty_factor=np.nan),
     "contact_penalty_factor"),
])
def test_k8_bad_contact_arguments_are_refused(extra, match):
    with pytest.raises((ValueError, TypeError), match=match):
        ed.solve_explicit_dynamics_3d(_cube(), **_kwargs(**extra))


def test_k8_a_displacement_history_of_the_wrong_shape_is_refused():
    plane = ed.RigidPlane3D([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], displacement=lambda t: [0.0, 0.0])
    with pytest.raises(ValueError, match="three components"):
        ed.solve_explicit_dynamics_3d(_cube(), **_kwargs(contact={"z0": plane}))


def test_k8_a_node_at_the_centre_of_a_sphere_stops_the_run():
    mesh = _cube()
    sphere = ed.RigidSphere3D([0.5, 0.5, -0.2], radius=0.1,
                              displacement=lambda t: np.array([0.0, 0.0, 0.2*min(t/1e-3, 1.0)]))
    with pytest.raises((ed.ExplicitDynamicsError, ValueError), match="centre of a rigid sphere"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(contact={"z0": sphere}, time=[0.0, 2e-3]))


# -- K10: determinism and the run without contact ------------------------------------------------------------------

def test_k10_contact_runs_are_bit_identical():
    def run():
        return cases.bar_rebound(20, end=2.5, spacing=0.02)
    a, b = run(), run()
    a.pop("seconds"), b.pop("seconds")
    assert a == b


def test_without_contact_the_contact_fields_are_empty_and_read_only():
    r = ed.solve_explicit_dynamics_3d(_cube(), **_kwargs())
    assert np.all(r.contact_force == 0) and np.all(r.contact_energy == 0)
    assert np.all(r.frictional_dissipated_energy == 0) and np.all(r.rigid_surface_work == 0)
    assert np.all(np.isnan(r.minimum_gap))
    for name in ("contact_force", "contact_energy", "frictional_dissipated_energy", "rigid_surface_work",
                 "minimum_gap"):
        with pytest.raises(ValueError):
            getattr(r, name)[0] = 1.0
    assert r.UNITS["contact_force"] == "N" and r.UNITS["minimum_gap"] == "m"


def test_a_short_bar_rebound_closes_its_energy_balance():
    row = cases.bar_rebound(20, end=3.0)
    assert row["energy"] <= 5e-3 and abs(row["rebound_over_V"] - 1) <= 0.05, row


def test_a_mesh_node_outside_every_tetrahedron_stays_refused_with_contact():
    cube = _cube()
    mesh = Mesh3D(np.vstack([cube.nodes, [[5.0, 5.0, 5.0]]]), cube.tets, boundary=cube.boundary,
                  tagged_faces=cube.tagged_faces)
    with pytest.raises(ValueError, match="belong to no tetrahedron"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(contact={"z0": ed.RigidPlane3D([0, 0, -1.0], [0, 0, 1.0])}))


def test_docs_contact_example_runs():
    # the second python block of the English and the Korean page: the bar thrown against a rigid wall
    pages = ["docs/packages/galerkin/explicit_dynamics3d.md",
             "docs/locales/ko/pages/packages/galerkin/explicit_dynamics3d.md"]
    root = Path(__file__).resolve().parents[2]
    blocks = [re.findall(r"```python\n(.*?)```", (root/p).read_text(encoding="utf-8"), re.S)[1] for p in pages]
    assert blocks[0] == blocks[1]
    namespace = {}
    with contextlib.redirect_stdout(io.StringIO()) as out:
        exec(compile(blocks[0], "explicit_dynamics3d.md", "exec"), namespace)
    # the printed line is the one both pages state after the block
    for page in pages:
        stated = re.search(r"`(contact from [^`]*)`", (root/page).read_text(encoding="utf-8").split(blocks[0], 1)[1])
        assert stated and stated.group(1) == out.getvalue().strip(), (page, out.getvalue())
    result = namespace["result"]
    assert abs(result.linear_momentum[-1, 0]/(7800.0*0.05**2) - 1.0) <= 0.05


def test_contact_setup_is_linear_in_the_prescribed_components():
    # the count of prescribed components per node was quadratic in their number (hours at 1e5 components)
    import time
    import explicit_dynamics_cases as base
    mesh = box_mesh(1.0, 1.0, 0.01, 100, 100, 1)
    body = base.body_of(mesh, 1e6, 0.3, 1000.0)
    top = np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.01))
    plane = {"z0": ed.RigidPlane3D([0.0, 0.0, -1.0], [0.0, 0.0, 1.0])}
    seconds = []
    for count in (len(top)//4, len(top)):
        prescribed = [int(k) for k in top[:count] for _ in range(3)]
        best = float("inf")
        for _ in range(3):
            start = time.perf_counter()
            ed._Contact(mesh, body, plane, 1.0, 1.0, prescribed)
            best = min(best, time.perf_counter() - start)
        seconds.append(best)
    # the growth for 4 times the nodes, best of three (wall clock alone is unreliable on a loaded machine)
    assert seconds[1] < 8*seconds[0], seconds


def _one_sided_bounce(omega_dt, phase):
    """KE out over KE in of one mass on a one-sided spring (omega = 1) under velocity Verlet, entering at 1 m/s
    from a gap of phase*dt."""
    dt = omega_dt
    x, v = phase*dt, -1.0
    a = -min(x, 0.0)
    while True:
        v_half = v + 0.5*dt*a
        x += dt*v_half
        a = -min(x, 0.0)
        v = v_half + 0.5*dt*a
        if x > 0 and v > 0 and x > dt*abs(v):
            return v*v


@pytest.mark.parametrize("omega_dt, capped", [(0.5, True), (0.9, False), (1.8, False)])
def test_e2_one_sided_spring_energy_gain_against_omega_dt(omega_dt, capped):
    # E2: velocity Verlet gains energy each time a one-sided spring opens and closes; at the cap (omega dt = 0.5)
    # the mean gain over random entry phases is <= 1e-3, without it (0.9, and 0.9 x 2) it is not
    phases = np.random.default_rng(0).random(2000)
    mean_gain = float(np.mean([_one_sided_bounce(omega_dt, p) for p in phases]) - 1.0)
    assert (mean_gain <= 1e-3) == capped, mean_gain


def test_the_contact_step_cap_sets_and_records_the_step():
    mesh = cases.base.bar_mesh(20)
    v = np.zeros((mesh.num_nodes, 3))
    v[:, 0] = -1.0
    kw = dict(youngs_modulus=cases.base.E_STEEL, poisson_ratio=0.0, mass_density=cases.base.RHO_STEEL,
              time=np.linspace(0, 0.5*cases.base.L_BAR/cases.base.C_BAR, 6), initial_velocity=v,
              contact={"x0": ed.RigidPlane3D([-1e-6, 0, 0], [1, 0, 0])})
    capped = ed.solve_explicit_dynamics_3d(mesh, **kw)
    free = ed.solve_explicit_dynamics_3d(mesh, **kw, contact_step_limit=None)
    assert np.all(capped.contact_step_limited[1:]) and not np.any(free.contact_step_limited)
    assert np.all(capped.contact_step_product[1:] <= 0.5*(1 + 1e-12))
    assert np.all(free.contact_step_product[1:] > 0.5) and capped.step_count > free.step_count
    # a fixed step above the cap is refused with the cap named
    with pytest.raises(ValueError, match="above the contact step cap"):
        ed.solve_explicit_dynamics_3d(mesh, **kw, time_step=float(free.time_step[-1]))
    with pytest.raises(ValueError, match="contact_step_limit must be None or a number in"):
        ed.solve_explicit_dynamics_3d(mesh, **kw, contact_step_limit=2.0)


def test_contact_step_cap_is_the_cap_the_solve_uses():
    # the public rule against the solve: omega_c dt of a capped step is the limit, and omega_c is the function's
    mesh = cases.base.bar_mesh(20)
    v = np.zeros((mesh.num_nodes, 3))
    v[:, 0] = -1.0
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=cases.base.E_STEEL, poisson_ratio=0.0,
                                      mass_density=cases.base.RHO_STEEL,
                                      time=np.linspace(0, 0.5*cases.base.L_BAR/cases.base.C_BAR, 6),
                                      initial_velocity=v, contact={"x0": ed.RigidPlane3D([-1e-6, 0, 0], [1, 0, 0])})
    omega_c = float(r.contact_step_product[1]/r.time_step[1])
    estimate = float(r.stable_time_step[0])               # the first estimate holds the contact term (p_max = 1)
    omega0_sq = (2.0/estimate)**2/(1.0 + 1.0*1)
    got, cap = ed.contact_step_cap(omega0_sq, 1, contact_penalty_factor=1.0)
    assert got == pytest.approx(omega_c, rel=1e-12) and cap == pytest.approx(0.5/omega_c, rel=1e-12)
    assert ed.contact_step_cap(omega0_sq, 1, contact_penalty_factor=1.0, contact_step_limit=None)[1] == float("inf")
    nan, inf = ed.contact_step_cap(omega0_sq, 0, contact_penalty_factor=1.0)
    assert np.isnan(nan) and inf == float("inf")


def test_runs_without_contact_do_not_see_the_cap():
    mesh = _cube()
    r = ed.solve_explicit_dynamics_3d(mesh, **_kwargs(initial_velocity=np.ones((mesh.num_nodes, 3))))
    assert not np.any(r.contact_step_limited) and np.all(np.isnan(r.contact_step_product))


def test_a_rollback_with_the_contact_step_cap_on_restores_the_contact_state():
    # the default path has a rollback check too: at kappa = 0.05 the cap (omega_c dt <= 0.5) does not bind, the
    # falling element estimate forces a return, and contact, friction, the tallies and contact_step_product come
    # back with it; the run agrees with one at a fixed step below the smallest step used, which never returns
    captured = {}
    solve = ed.solve_explicit_dynamics_3d

    def keep(*args, **kwargs):
        captured["r"] = solve(*args, **kwargs)
        return captured["r"]

    cases.ed.solve_explicit_dynamics_3d = keep
    try:
        run = cases.rollback_stick(kappa=0.05, contact_step_limit=0.5)
        r = captured["r"]
        fixed = cases.rollback_stick(kappa=0.05, contact_step_limit=0.5, time_step=0.999*run["smallest_step"])
    finally:
        cases.ed.solve_explicit_dynamics_3d = solve
    assert run["rollbacks"] >= 1 and fixed["rollbacks"] == 0
    assert not np.any(r.contact_step_limited)
    omega_c = r.contact_step_product[1:]/r.time_step[1:]
    assert np.allclose(omega_c, omega_c[0], rtol=1e-12)
    assert run["energy"] <= 1e-3 and fixed["energy"] <= 1e-3, (run, fixed)
    for key in ("contact_force_z", "reaction_z", "contact_energy"):
        assert abs(run[key]/fixed[key] - 1) <= 2e-2, (key, run[key], fixed[key])
    # the cube sticks at this penalty: friction does rounding-level work in both runs
    assert abs(run["friction"] - fixed["friction"]) <= 1e-9*fixed["contact_energy"], (run, fixed)


def _rotation(rng):
    q = rng.standard_normal(4)
    a, b, c, d = q/np.linalg.norm(q)
    return np.array([[a*a + b*b - c*c - d*d, 2*(b*c - a*d), 2*(b*d + a*c)],
                     [2*(b*c + a*d), a*a - b*b + c*c - d*d, 2*(c*d - a*b)],
                     [2*(b*d - a*c), 2*(c*d + a*b), a*a - b*b - c*c + d*d]])


def test_a_face_resting_exactly_on_a_rotated_plane_is_accepted():
    # review: a cube whose face z0 lies on a rotated plane was refused for a penetration of rounding size
    # (39 of 50 orientations, "deepest" 8.67e-19 m); gaps of rounding size are now taken as contact
    rng = np.random.default_rng(11)
    for _ in range(50):
        R = _rotation(rng)
        mesh = box_mesh(0.1, 0.1, 0.1, 2, 2, 2)
        mesh.nodes[:] = mesh.nodes @ R.T + np.array([0.3, -0.2, 0.7])
        wall = ed.RigidPlane3D(mesh.nodes[0].copy(), R[:, 2].copy())
        r = ed.solve_explicit_dynamics_3d(mesh, **_kwargs(time=[0.0, 1e-4], contact={"z0": wall}))
        assert r.minimum_gap[0] > -1e-15


def test_a_real_initial_penetration_is_still_refused_with_its_depth():
    mesh = box_mesh(0.1, 0.1, 0.1, 2, 2, 2)
    wall = ed.RigidPlane3D([0.0, 0.0, 1e-6], [0.0, 0.0, 1.0])
    with pytest.raises(ValueError, match=r"penetrates a rigid surface .* deepest by 1e-06 m"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(contact={"z0": wall}))


def test_a_sphere_smaller_than_the_contact_faces_warns():
    # review: a 0.1 m cube with 0.05 m cells pressed 0.02 m by a sphere of radius 0.02 m between its nodes feels no
    # force (Hertz gives about 590 N); the node-to-surface check cannot resolve it, so it is now named
    mesh = box_mesh(0.1, 0.1, 0.1, 2, 2, 2)
    sphere = ed.RigidSphere3D([0.025, 0.025, 0.02 - 0.02], radius=0.02,
                              displacement=lambda t: np.array([0.0, 0.0, 0.02*min(t/1e-3, 1.0)]) - [0.0, 0.0, 0.02])
    with pytest.warns(ed.ContactResolutionWarning, match="below twice the largest edge"):
        r = ed.solve_explicit_dynamics_3d(mesh, **_kwargs(time=[0.0, 1e-3], contact={"z0": sphere}))
    assert not np.any(r.contact_force[-1])
    # a sphere large against the faces does not warn
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error", ed.ContactResolutionWarning)
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(time=[0.0, 1e-5],
                                                      contact={"z0": ed.RigidSphere3D([0.05, 0.05, -1.0], radius=1.0)}))


def test_the_result_docstring_states_the_books_the_engine_keeps():
    # review: the docstring's balance had no contact, surface-work or friction terms, and impulse did not say that it
    # holds the contact impulse and leaves out damping
    doc = " ".join(ed.ExplicitDynamics3DResult.__doc__.split())
    assert "K + W + E_c - W_ext - W_s + D + D_f - (K + W + E_c)(t0)" in doc
    assert "applied, reaction and contact forces, without the damping forces" in doc
    # and the books: a frictional block pressed by a moving plane, with damping
    mesh = box_mesh(0.1, 0.1, 0.1, 2, 2, 2)
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, :] = [0.5, 0.0, -2.0]
    plane = ed.RigidPlane3D([0.0, 0.0, -1e-6], [0.0, 0.0, 1.0], friction_coefficient=0.3,
                            displacement=lambda t: np.array([0.2*t, 0.0, 0.0]))
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1000.0,
                                      time=np.linspace(0.0, 4e-3, 9), initial_velocity=v0, contact={"z0": plane},
                                      mass_proportional_damping_coefficient=20.0)
    books = (r.kinetic_energy + r.strain_energy + r.contact_energy - r.external_work - r.rigid_surface_work
             + r.dissipated_energy + r.frictional_dissipated_energy)
    books = books - (r.kinetic_energy[0] + r.strain_energy[0] + r.contact_energy[0])
    assert np.allclose(books, r.energy_balance_error, rtol=0, atol=1e-12*r.kinetic_energy[0])
    assert np.max(r.frictional_dissipated_energy) > 0 and np.max(r.contact_energy) > 0
    # impulse = momentum change + the damping impulse, which it leaves out (damping force -c M v)
    m_total = 1000.0*0.1**3
    damping_impulse = -20.0*m_total*np.concatenate([[0.0], np.cumsum(
        0.5*np.diff(r.time)*(r.linear_momentum[1:, 2] + r.linear_momentum[:-1, 2])/m_total)])
    change = r.linear_momentum[:, 2] - r.linear_momentum[0, 2]
    # the damping impulse is 1.9 % of the change here; the books agree to 2.6e-4 (outputs trapezoidal in time)
    assert np.max(np.abs(r.impulse[:, 2] + damping_impulse - change)) <= 2e-3*np.max(np.abs(change))


def test_a_huge_penalty_factor_warns_with_its_cost():
    # review: contact_penalty_factor 1e6 was accepted silently (about 1000 times the steps under the step cap)
    mesh = box_mesh(0.1, 0.1, 0.1, 2, 2, 2)
    with pytest.warns(ed.ContactStepWarning, match="shrinks the step by about 1e\\+03 times"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(time=[0.0, 1e-6], contact_penalty_factor=1e6,
                                                      contact={"z0": ed.RigidPlane3D([0, 0, -1e-6], [0, 0, 1.0])}))


def test_a_surface_that_jumps_past_the_body_in_one_step_warns():
    # review: a sphere moved through the body within one step passed it without a force, silently
    mesh = box_mesh(0.1, 0.1, 0.1, 2, 2, 2)
    sphere = ed.RigidSphere3D([0.05, 0.05, 0.31], radius=0.2,
                              displacement=lambda t: np.array([0.0, 0.0, -1.0 if t > 2e-4 else 0.0]))
    with pytest.warns(ed.ContactStepWarning, match="more than the shortest edge"):
        r = ed.solve_explicit_dynamics_3d(mesh, **_kwargs(time=[0.0, 1e-3], contact={"z1": sphere}))
    assert not np.any(r.contact_force)
    # a surface moving a fraction of an edge per step does not warn
    import warnings
    slow = ed.RigidSphere3D([0.05, 0.05, 0.31], radius=0.2, displacement=lambda t: np.array([0.0, 0.0, -1.0*t]))
    with warnings.catch_warnings():
        warnings.simplefilter("error", ed.ContactStepWarning)
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(time=[0.0, 1e-3], contact={"z1": slow}))

# -- too few elements across what a surface touches ----------------------------------------------------------------

def _pressed(n, radius, depth, **extra):
    """A 1 m cube of n cells whose top is pressed by a rigid sphere, slowly enough for a full patch."""
    mesh = box_mesh(1.0, 1.0, 0.5, n, n, max(1, n//2))
    held = {(int(k), c): 0.0 for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0)) for c in range(3)}
    top = ed.RigidSphere3D([0.5, 0.5, 0.5 + radius], radius=radius, displacement=lambda t: np.array([0.0, 0.0, -depth*t/0.05]))
    return ed.solve_explicit_dynamics_3d(mesh, **_kwargs(time=[0.0, 0.05], prescribed_displacement=held, contact={"z1": top}, **extra))


def test_a_patch_of_few_elements_is_reported_and_a_finer_one_is_not():
    with pytest.warns(ed.CoarseContactWarning, match=r"rigid surface 0 on contact\['z1'\] touches only about 1\.\d elements"):
        coarse = _pressed(4, 2.0, 0.02)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        fine = _pressed(20, 2.0, 0.02)
    assert coarse.contact_patch_elements.shape == (1,) and 1.0 <= coarse.contact_patch_elements[0] < 2.0
    # the patch reaches from the axis to the first open node, one element or less beyond the contact radius
    radius = np.hypot(*(fine_nodes(fine)[:, :2] - 0.5).T).max()
    assert radius*20 <= fine.contact_patch_elements[0] <= radius*20 + 1.5


def fine_nodes(result):
    mesh = box_mesh(1.0, 1.0, 0.5, 20, 20, 10)
    return mesh.nodes[np.any(result.contact_force != 0.0, axis=(0, 2))]


def test_a_whole_face_has_no_edge_and_an_untouched_surface_no_patch():
    mesh = _cube(2)
    floor, far = ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), ed.RigidPlane3D([0.0, 0.0, 9.0], [0.0, 0.0, -1.0])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = ed.solve_explicit_dynamics_3d(mesh, **_kwargs(contact={"z0": floor, "z1": far}, time=[0.0, 1e-2],
                                                          initial_velocity=np.tile([0.0, 0.0, -0.1], (len(mesh.nodes), 1))))
    assert np.isposinf(r.contact_patch_elements[0]) and np.isnan(r.contact_patch_elements[1])
    assert not r.contact_patch_elements.flags.writeable
    assert ed.solve_explicit_dynamics_3d(mesh, **_kwargs()).contact_patch_elements.shape == (0,)
