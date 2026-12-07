# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.steady_joule_heat3d ``method="newton"`` against its pre-registration.

Pre-registration: openphysics-lab ``notes/joule3d-temperature-conductivity-newton-2026-12-07/README.md``
(ae302a2), written after the Picard validation results were seen (stated there); its thresholds come from the 2D Newton
contract (``temperature_joule_heating``) and the 2D nonlinear magnetostatics criterion 3. Gates run here at
engine level: N-J (element and assembled Jacobians against central differences, 1e-7), N-Q (order >= 1.8 on
the last three undamped states above the fixed floor 1e3*2.2e-16, with e_i = max|H(T_i) - T_i| / max|T_i|;
at most 30 states, the last ratio <= 1e-2), N-P (Newton against Picard on the same mesh, both at
temperature_tolerance 1e-9 K and relative_tolerance 1e-12: <= 1e-7 K, Picard's observed contraction
recorded), N-alpha0 (alpha = 0 equals the constant conductivity to 1e-12 in at most 2 states), N-B (every
boundary kind: convection, flux, contact, region models, several terminals, by N-P), N-F (failures as in the
2D table) and the regression (``method`` omitted is the Picard path). The simcase gates (G-K1, G-K3 meshes)
are in ``tests/simcase/test_joule_steady3d_newton.py``.
"""
import numpy as np
import pytest

from galerkin import steady_joule_heat3d as sj
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.steady_joule_heat3d import solve_steady_temperature_joule_heat_3d
from galerkin.temperature_joule_heating import ConductivityModel, JouleConvergenceError

K, S0, A, T0, L, W = 400.0, 5.8e7, 0.004, 300.0, 10e-3, 1e-3
V = float(np.sqrt(55*8*K/S0))                     # theta_max about 50 K, as G-K1
FLOOR = 1e3*2.2e-16


def model(alpha=A, lo=250.0, hi=450.0, derivative=True):
    sigma = lambda t: S0/(1 + alpha*(t - T0))                                        # noqa: E731
    dsigma = (lambda t: -S0*alpha/(1 + alpha*(t - T0))**2) if derivative else None    # noqa: E731
    return ConductivityModel(sigma, (lo, hi), derivative=dsigma)


def bar(n=8, m=1):
    mesh = box_mesh(W, W, L, m, m, n)
    ends = np.flatnonzero((mesh.nodes[:, 2] == 0) | (mesh.nodes[:, 2] == L))
    return mesh, {int(i): T0 for i in ends}


def two_regions(n=8):
    """The bar with its upper half a second region."""
    base = box_mesh(W, W, L, 1, 1, n)
    upper = base.nodes[base.tets].mean(axis=1)[:, 2] > L/2
    return Mesh3D(base.nodes, base.tets, regions=upper.astype(int), region_names=["lower", "upper"],
                  tagged_faces=base.tagged_faces)


def run(mesh, fixed, sigma, method, voltages=None, **kw):
    args = dict(electrical_conductivity=sigma, prescribed_electric_potential=voltages or {"z0": V, "z1": 0.0},
                thermal_conductivity=K, prescribed_temperature=fixed, initial_temperature=T0,
                temperature_tolerance=1e-9, relative_tolerance=1e-12, method=method)
    args.update(kw)
    return solve_steady_temperature_joule_heat_3d(mesh, **args)


def contraction(history):
    """Picard's observed contraction: the largest ratio of successive defects over its last three steps."""
    d = [h.temperature_change for h in history]
    return max(b/a for a, b in zip(d[-4:-1], d[-3:]) if a > 0)


def agree(mesh, fixed, sigma, record_property, name, **kw):
    """N-P: Newton and Picard on the same mesh within 1e-7 K; Picard's contraction recorded."""
    picard = run(mesh, fixed, sigma, "picard", **kw)
    newton = run(mesh, fixed, sigma, "newton", **kw)
    gap = float(np.max(np.abs(np.asarray(newton.heat.temperature) - np.asarray(picard.heat.temperature))))
    record_property(f"{name}_newton_picard_gap_K", gap)
    record_property(f"{name}_picard_contraction", contraction(picard.history))
    record_property(f"{name}_states", [len(newton.history), len(picard.history)])
    assert gap <= 1e-7
    return newton, picard


# -- N-J: tangent consistency ---------------------------------------------------------------------

def _newton_at(mesh, fixed, sigma, **heat):
    voltages = heat.pop("voltages", {"z0": V, "z1": 0.0})
    newton = sj._JointNewton3D(mesh, mesh, K, fixed, heat.get("inward_heat_flux"), heat.get("convection"),
                               heat.get("thermal_contact_conductance"), voltages)
    rng = np.random.default_rng(1)
    temperature = T0 + 40*rng.random(mesh.num_nodes)
    potential = V*rng.random(mesh.num_nodes)
    return newton, temperature, potential


JACOBIAN_CASES = {
    "bar": lambda: (*bar(4), model()),
    "regions": lambda: (two_regions(4), bar(4)[1], {"lower": model(), "upper": model(alpha=0.01)}),
}


@pytest.mark.parametrize("case", sorted(JACOBIAN_CASES))
def test_nj_element_jacobian_against_central_differences(case):
    mesh, fixed, sigma = JACOBIAN_CASES[case]()
    newton, temperature, potential = _newton_at(mesh, fixed, sigma)
    blocks = newton.element_jacobian(sj.conductivity_at_temperature(mesh, sigma, temperature),
                                     sj._conductivity_derivative_3d(mesh, sigma, temperature), potential)
    tets = mesh.tets

    def local(v_local, t_local):
        sig = np.empty(mesh.num_tets)
        means = t_local.mean(axis=1)
        laws = sigma if isinstance(sigma, dict) else None
        for e in range(mesh.num_tets):
            law = laws[mesh.region_names[mesh.regions[e]]] if laws else sigma
            sig[e] = law.evaluate(np.array([means[e]]))[0]
        r_v, load = newton.element_residuals(sig, v_local)
        return np.concatenate([r_v, -load], axis=1)

    v0, t0 = potential[tets], temperature[tets]
    for j in range(8):
        h = 1e-6*(V if j < 4 else 300.)
        dv, dt = np.zeros_like(v0), np.zeros_like(t0)
        (dv if j < 4 else dt)[:, j % 4] = h
        central = (local(v0 + dv, t0 + dt) - local(v0 - dv, t0 - dt))/(2*h)
        assert np.max(np.abs(blocks[:, :, j] - central)) <= 1e-7*np.max(np.abs(central))


ASSEMBLED_CASES = {
    "bar": lambda: (*bar(4), model(), {}),
    "regions": lambda: (two_regions(4), bar(4)[1], {"lower": model(), "upper": model(alpha=0.01)}, {}),
    "convection": lambda: (*bar(4), model(), {"convection": {"x0": (50.0, 290.0), "y1": (20.0, 310.0)},
                                               "inward_heat_flux": {"x1": 1e4}}),
}


@pytest.mark.parametrize("case", sorted(ASSEMBLED_CASES))
def test_nj_assembled_jacobian_against_central_differences(case):
    mesh, fixed, sigma, heat = ASSEMBLED_CASES[case]()
    newton, temperature, potential = _newton_at(mesh, fixed, sigma, **heat)
    n = mesh.num_nodes

    def residual(v, t):
        sig = sj.conductivity_at_temperature(mesh, sigma, t)
        r_v, load = newton.element_residuals(sig, v[mesh.tets])
        electric, joule = np.zeros(n), np.zeros(n)
        np.add.at(electric, mesh.tets, r_v)
        np.add.at(joule, mesh.tets, load)
        return np.concatenate([electric, newton.heat_operator @ t - joule])

    jacobian = newton.jacobian(sj.conductivity_at_temperature(mesh, sigma, temperature),
                               sj._conductivity_derivative_3d(mesh, sigma, temperature), potential)
    rng = np.random.default_rng(2)
    for _ in range(3):
        d = rng.standard_normal(2*n)*np.concatenate([np.full(n, V), np.full(n, 10.0)])
        h = 1e-6
        central = (residual(potential + h*d[:n], temperature + h*d[n:])
                   - residual(potential - h*d[:n], temperature - h*d[n:]))/(2*h)
        assert np.max(np.abs(jacobian @ d - central)) <= 1e-7*np.max(np.abs(central))


def test_nj_heat_operator_is_the_heat_solve():
    """A (H1 - H2) = Q1 - Q2 for the heat solve with convection, flux and contact (A is its operator)."""
    from galerkin.thermal3d import solve_steady_heat_3d
    mesh = _two_slabs()
    fixed = {int(i): T0 for i in mesh.boundary["left_x0"]}
    heat = dict(thermal_conductivity=K, prescribed_temperature=fixed,
                convection={"right_x1": (30.0, 290.0)}, inward_heat_flux={"left_y1": 2e3},
                thermal_contact_conductance={("left_x1", "right_x0"): 5e3})
    newton = sj._JointNewton3D(mesh, mesh, K, fixed, heat["inward_heat_flux"], heat["convection"],
                               heat["thermal_contact_conductance"], {"left_x0": V, "left_y0": 0.0})
    rng = np.random.default_rng(3)
    q1, q2 = 1e9*rng.random(mesh.num_tets), 1e9*rng.random(mesh.num_tets)
    h1 = solve_steady_heat_3d(mesh, heat_source_density=q1, **heat)
    h2 = solve_steady_heat_3d(mesh, heat_source_density=q2, **heat)
    difference = newton.heat_operator @ (np.asarray(h1.temperature) - np.asarray(h2.temperature))
    load = np.asarray(h1.generated_heat_rate) - np.asarray(h2.generated_heat_rate)
    free = np.setdiff1d(np.arange(mesh.num_nodes), list(fixed))
    assert np.max(np.abs(difference[free] - load[free])) <= 1e-9*np.max(np.abs(load))


# -- N-Q, N-P, N-alpha0 -----------------------------------------------------------------------------

def _states(monkeypatch):
    """The temperatures each evaluation starts from (the first conductivity evaluation of each pair)."""
    seen = []
    original = sj.conductivity_at_temperature

    def spy(mesh, law, temperature):
        seen.append(np.array(temperature, dtype=float))
        return original(mesh, law, temperature)
    monkeypatch.setattr(sj, "conductivity_at_temperature", spy)
    return seen


def check_order(history, starts, record_property, name):
    """N-Q on the accepted states: e_i = max|H - T| / max|T_i| (the stopping test's norm)."""
    assert len(starts) == 2*len(history), "a damped or rejected candidate: N-Q uses undamped states only"
    e = [h.temperature_change/float(np.max(np.abs(t))) for h, t in zip(history, starts[::2])]
    record_property(f"{name}_defects", e)
    assert len(e) <= 30
    assert e[-1] <= 1e-2*e[-2], e
    above = [x for x in e if x > FLOOR]
    small = [x for x in above if x <= 1e-3]
    record_property(f"{name}_C", max((b/a**2 for a, b in zip(small, small[1:])), default=0.0))
    if len(above) >= 3:
        a, b, c = above[-3:]
        order = np.log(c/b)/np.log(b/a)
        record_property(f"{name}_order", float(order))
        assert order >= 1.8, e
    else:
        record_property(f"{name}_order", "fewer than three states above the floor (ratio rule only)")


def test_nq_quadratic_on_the_finest_bar(monkeypatch, record_property):
    mesh, fixed = bar(32, 4)
    starts = _states(monkeypatch)
    result = run(mesh, fixed, model(), "newton")
    check_order(result.history, starts, record_property, "bar")


def test_np_newton_matches_picard_on_the_bar(record_property):
    mesh, fixed = bar(16, 2)
    agree(mesh, fixed, model(), record_property, "bar")


def test_np_without_a_derivative(record_property):
    """dsigma/dT by differences only shapes the step: the result still agrees with Picard."""
    mesh, fixed = bar(16, 2)
    agree(mesh, fixed, model(derivative=False), record_property, "differences")


def test_nalpha0_equals_the_constant_conductivity_in_two_states():
    mesh, fixed = bar(16, 2)
    zero = run(mesh, fixed, ConductivityModel(lambda t: S0 + 0*t, (250.0, 450.0)), "newton")
    constant = run(mesh, fixed, S0, "newton")
    assert len(zero.history) <= 2
    for x, y in ((zero.electric.electric_potential, constant.electric.electric_potential),
                 (np.asarray(zero.heat.temperature) - T0, np.asarray(constant.heat.temperature) - T0)):
        assert np.max(np.abs(np.asarray(x) - np.asarray(y))) <= 1e-12*np.max(np.abs(np.asarray(y)))


# -- N-B: every boundary kind -------------------------------------------------------------------------

LEFT, RIGHT = 4e-3, 6e-3


def _two_slabs(n=4):
    left = box_mesh(LEFT, W, W, n, 1, 1)
    right = box_mesh(RIGHT, W, W, n, 1, 1)
    nodes = right.nodes.copy()
    nodes[:, 0] += LEFT
    faces = {"left_" + tag: tris for tag, tris in left.tagged_faces.items()}
    faces.update({"right_" + tag: tris + left.num_nodes for tag, tris in right.tagged_faces.items()})
    return Mesh3D(np.vstack([left.nodes, nodes]), np.vstack([left.tets, right.tets + left.num_nodes]),
                  regions=np.repeat([0, 1], [left.num_tets, right.num_tets]), region_names=["left", "right"],
                  tagged_faces=faces)


def test_nb_convection_and_flux(record_property):
    mesh, fixed = bar(16, 2)
    agree(mesh, fixed, model(), record_property, "convection",
          convection={"x0": (2e3, 300.0), "y1": (500.0, 320.0)}, inward_heat_flux={"x1": 2e4})


def test_nb_region_models(record_property):
    mesh = two_regions(16)
    agree(mesh, bar(16)[1], {"lower": model(), "upper": model(alpha=0.008)}, record_property, "regions")


def test_nb_contact_and_several_terminals(record_property):
    mesh = _two_slabs(8)
    fixed = {int(i): T0 for tag in ("left_x0", "right_x1") for i in mesh.boundary[tag]}
    agree(mesh, fixed, {"left": model(), "right": model(alpha=0.006)}, record_property, "contact",
          voltages={"left_x0": V/2, "left_x1": 0.0, "right_x0": 0.0, "right_x1": V/2},
          thermal_contact_conductance={("left_x1", "right_x0"): 2e5})


# -- N-F: failures -----------------------------------------------------------------------------------

def test_nf_iteration_limit_keeps_the_last_accepted_state():
    mesh, fixed = bar()
    with pytest.raises(JouleConvergenceError) as err:
        run(mesh, fixed, model(), "newton", iteration_limit=2)
    e = err.value
    assert len(e.history) == 2 and "did not converge after 2 iterations" in e.reason
    assert e.__cause__ is None and e.last_temperature.shape == (mesh.num_nodes,)


def test_nf_a_first_state_outside_the_range_is_refused_before_any_record():
    mesh, fixed = bar()
    with pytest.raises(JouleConvergenceError) as err:
        run(mesh, fixed, model(lo=310.0), "newton")
    assert err.value.history == () or len(err.value.history) == 0
    assert "outside" in str(err.value.__cause__)


def test_nf_a_candidate_outside_the_range_is_shortened(monkeypatch):
    mesh, fixed = bar()
    original = sj._JointNewton3D.step
    calls = []

    def long_step(self, *args):
        calls.append(1)
        step = original(self, *args)
        return 64*step if len(calls) == 1 else step              # the first full step leaves [250, 450] K
    monkeypatch.setattr(sj._JointNewton3D, "step", long_step)
    result = run(mesh, fixed, model(), "newton")
    reference = run(mesh, fixed, model(), "picard")
    assert np.max(np.abs(np.asarray(result.heat.temperature) - np.asarray(reference.heat.temperature))) <= 1e-7


def test_nf_no_acceptable_candidate_reports_the_defect(monkeypatch):
    mesh, fixed = bar()
    original = sj._JointNewton3D.step
    monkeypatch.setattr(sj._JointNewton3D, "step", lambda self, *args: -original(self, *args))
    with pytest.raises(JouleConvergenceError) as err:
        run(mesh, fixed, model(), "newton")
    assert "Newton step does not reduce the temperature defect" in err.value.reason
    assert len(err.value.history) == 1


def test_nf_unknown_method_is_refused():
    mesh, fixed = bar()
    with pytest.raises(ValueError, match="method"):
        run(mesh, fixed, model(), "secant")


# -- regression: the default is the Picard path -------------------------------------------------------

def test_the_default_is_picard_bit_for_bit():
    mesh, fixed = bar()
    args = dict(electrical_conductivity=model(), prescribed_electric_potential={"z0": V, "z1": 0.0},
                thermal_conductivity=K, prescribed_temperature=fixed, initial_temperature=T0,
                temperature_tolerance=1e-9)
    default = solve_steady_temperature_joule_heat_3d(mesh, **args)
    picard = solve_steady_temperature_joule_heat_3d(mesh, method="picard", **args)
    np.testing.assert_array_equal(default.heat.temperature, picard.heat.temperature)
    assert default.history == picard.history
