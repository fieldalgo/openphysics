# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D electrostatic actuation with an initial stress (galerkin.electrostatic_actuation3d): the registered gates T1 to T17.

Registered before the implementation, with the additions of the approval; numbers and what was known beforehand are in
docs/packages/galerkin/electrostatic_actuation3d.md. The frequencies (T6, T7, T18 to T20) are in
test_electrostatic_actuation_modes3d.py."""
import numpy as np
import pytest
from electrostatic_actuation3d_cases import (boxes, column, mirrored, narrow_beam, plane_strain_beam, plate_on_a_post, slice_of_beam,
                                             stub)
from scipy.constants import epsilon_0
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar

import galerkin._actuation3d as discrete
import galerkin.electrostatic_actuation3d as actuation
from galerkin.electrostatic_actuation import ActuationConvergenceError, PullInError, electrostatic_actuation_path_2d
from galerkin.electrostatic_actuation3d import (SoftSolidError, electrostatic_actuation_path_3d,
                                                solve_electrostatic_actuation_3d)

E, NU = 1e11, 0.3
M = E*(1 - NU)/((1 + NU)*(1 - 2*NU))
H, G = 1e-3, 1e-6


def model_of(mesh, *, youngs_modulus=1.0, poisson_ratio=NU, relative_permittivity=1.0, initial_stress=None, **conditions):
    return discrete.Model(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                          relative_permittivity=relative_permittivity, initial_stress=initial_stress, solid_region="solid",
                          gap_region="gap", **conditions)


# --------------------------------------------------------------------------- T1

def column_volts(x, stress=0.0):
    """The voltage of the column at travel x: eps V^2/(2 g^2 (1 - x)^2) = F (M (F^2 - 1)/2 + S0), F the stretch. Without a voltage an S0
    along the gap shortens or lengthens it, which is part of x."""
    F = 1 + G/H*x
    return np.sqrt(np.maximum(2*(G*(1 - x))**2*F*(M*(F*F - 1)/2 + stress)/epsilon_0, 0))


@pytest.mark.parametrize("stress", [0.0, 2e7, -2e7])
@pytest.mark.parametrize("cells", [(1, 1, 2, 2), (2, 1, 1, 3)])
def test_t1_column_is_exact_through_pull_in(cells, stress):
    mesh, conditions = column(H, G, 2e-4, cells)
    r = electrostatic_actuation_path_3d(mesh, youngs_modulus=E, poisson_ratio=NU, maximum_travel=0.5,
                                        initial_stress=np.diag([0, 0, stress]), **conditions)
    end = r.displacement[:, np.argmin(np.linalg.norm(mesh.nodes, axis=1)), 2]/-G                  # downwards over the gap
    best = minimize_scalar(lambda x: -column_volts(x, stress), bounds=(end[0], 0.9), method="bounded", options=dict(xatol=1e-13))
    assert np.max(np.abs(r.electric_potential[1:]/column_volts(end[1:], stress) - 1)) <= 1e-9
    assert r.pull_in_electric_potential == pytest.approx(-best.fun, rel=1e-9)
    assert r.pull_in_index == r.stability_limit_index and np.all(r.stable[:r.pull_in_index])
    free = (np.sqrt(1 - 2*stress/M) - 1)*H/G                                                      # the stretch that S0 alone makes
    assert end[0] == pytest.approx(free, abs=1e-9)
    area = (2e-4)**2
    pull = epsilon_0*r.electric_potential**2*area/2/(G*(1 - end))**2
    assert r.electric_force[:, 2] == pytest.approx(-pull, rel=1e-9) and np.max(np.abs(r.electric_force[:, :2])) <= 1e-9*pull.max()
    assert r.charge == pytest.approx(epsilon_0*r.electric_potential*area/(G*(1 - end)), rel=1e-9)


# --------------------------------------------------------------------------- T2

def test_t2_residual_and_tangent_follow_from_the_potential():
    mesh, conditions = column(1.0, 0.5, 0.8, (2, 2, 1, 2))
    stress = np.array([[0.02, 0.01, 0], [0.01, -0.01, 0.005], [0, 0.005, 0.03]])
    m = model_of(mesh, relative_permittivity=1.7, initial_stress=stress, **conditions)
    rng, beta = np.random.default_rng(1), 0.3
    x, d, other = 0.02*rng.standard_normal(len(m.free)), rng.standard_normal(len(m.free)), rng.standard_normal(len(m.free))

    def potential(y):
        u = m.full(y)
        return m.solid_energy(u) - beta*m.eps_r*m.solve_gap(u, tangent=False).energy

    def residual(y):
        u = m.full(y)
        return m.residual(u, beta, m.solve_gap(u, tangent=False))[0]
    step = 1e-5
    slope = (potential(x + step*d) - potential(x - step*d))/(2*step)
    assert slope == pytest.approx(residual(x) @ d, rel=1e-7)
    u = m.full(x)
    operator = m.coupled(m.solid_stiffness(u), beta, m.solve_gap(u))
    change = (residual(x + step*d) - residual(x - step*d))/(2*step)
    assert np.max(np.abs(change - operator @ d)) <= 1e-6*np.max(np.abs(change))
    assert other @ (operator @ d) == pytest.approx(d @ (operator @ other), rel=1e-12)


# --------------------------------------------------------------------------- T3, T4

def test_t3_a_slice_is_the_plane_strain_engine():
    exact = plane_strain_beam()[2]                                                        # 0.07 % above that of (120, 4, 4)
    errors = []
    for n, m in ((4, 1), (8, 2), (16, 3)):
        mesh, held = slice_of_beam(n, m, length=20.0)
        r = electrostatic_actuation_path_3d(mesh, youngs_modulus=E, poisson_ratio=NU, maximum_travel=0.5, arc_step=0.1, **held)
        errors.append(abs(r.pull_in_electric_potential/exact - 1))
    print("T3", errors)
    assert errors[2] < errors[1] < errors[0] and errors[2] <= 5e-3


def test_t4_force_at_a_small_voltage_is_that_of_the_force_engine():
    from galerkin.electrostatic_force import solve_electrostatic_force_3d
    mesh, conditions = stub(2)
    force = solve_electrostatic_actuation_3d(mesh, electric_potential=1e5, **conditions).electric_force[0, 2]
    errors = []
    for level in (2, 4, 6):
        linear = stub(level)[0].linear_mesh
        solid = np.unique(linear.tets[np.asarray(linear.regions) == 0])
        other = solve_electrostatic_force_3d(linear, relative_permittivity=1.0, conductors={"beam": (solid, 1e5)},
                                             ground=np.unique(linear.tagged_faces["ground"]), components=("z",))
        errors.append(abs(other.force["beam"][2]/force - 1))
    print("T4", errors)
    assert errors[2] < errors[1] < errors[0] and errors[2] <= 0.02


# --------------------------------------------------------------------------- T5, T15

def buckled_beam(stress=None):
    """A slender clamped beam with plane faces of its own, and the stress at which the linear pencil is singular."""
    mesh, conditions = slice_of_beam(6, 1, length=20.0)
    return mesh, dict(youngs_modulus=E, poisson_ratio=NU, initial_stress=stress, **conditions)


def test_t5_stiffness_with_an_axial_stress_is_that_of_the_buckling_engine():
    """The smallest compression that makes the stiffness singular: the pencil of buckling3d on the solid's own mesh, against the
    count of negative pivots here just below and just above it."""
    from galerkin import Mesh3D, QuadraticMesh3D, buckling3d
    mesh, conditions = buckled_beam()
    m = model_of(mesh, **{**conditions, "youngs_modulus": E})
    linear = mesh.linear_mesh
    inside = np.asarray(linear.regions) == 0
    used, new = np.unique(linear.tets[inside], return_inverse=True)
    alone = QuadraticMesh3D(Mesh3D(np.asarray(linear.nodes)[used], new.reshape(-1, 4)))
    K = buckling3d.elastic_stiffness(alone, E, NU)
    stress = np.broadcast_to(np.diag([-1.0, 0, 0]), (alone.num_tets, 14, 3, 3))
    S = buckling3d.geometric_stiffness(alone, stress)
    order = {tuple(k): i for i, k in enumerate(np.round(mesh.nodes*1e6).astype(int).tolist())}
    whole = np.array([order[tuple(k)] for k in np.round(alone.nodes*1e6).astype(int).tolist()])
    dofs = (3*whole[:, None] + np.arange(3)).ravel()
    free = np.flatnonzero(np.isin(dofs, m.free))
    theta = eigh(-S[free][:, free].toarray(), K[free][:, free].toarray(), eigvals_only=True)
    critical = 1/theta[-1]
    for factor, count in ((1 - 1e-6, 0), (1 + 1e-6, 1)):
        at = model_of(mesh, **{**conditions, "initial_stress": np.diag([-factor*critical, 0, 0])})
        assert at.solid_factor(at.solid_stiffness(at.zero)).negative == count
    with pytest.raises(ValueError, match="initial_stress buckles the solid"):
        electrostatic_actuation_path_3d(mesh, **{**conditions, "initial_stress": np.diag([-1.01*critical, 0, 0])})


def test_t15_a_stress_out_of_balance_deforms_the_solid_without_a_voltage():
    """A block on three planes of symmetry, free elsewhere: S0 is released wholly, by the stretches sqrt(1 + 2 e) with C e = -S0."""
    mesh2 = boxes([0, 1, 2], [0, 1, 2], [0, 1, 2], lambda x, y, z: (z > 1) & (x < 1) & (y < 1), {
        "x": [(0, 0)], "y": [(1, 0)], "ground": [(2, 0)], "top": [(2, 2)]})
    stress = np.diag([3e8, -2e8, 5e8])
    r = electrostatic_actuation_path_3d(mesh2, youngs_modulus=E, poisson_ratio=NU, ground="ground", sliding_boundary=("x", "y", "top"),
                                        prescribed_displacement={"x": (0, None, None), "y": (None, 0, None), "top": (None, None, 0)},
                                        initial_stress=stress, maximum_travel=0.02, electric_potential=10.0)
    compliance = (np.diag(stress)*(1 + NU) - NU*np.trace(stress))/E
    stretch = np.sqrt(1 - 2*compliance) - 1
    solid = np.unique(mesh2.tets[np.asarray(mesh2.linear_mesh.regions) == 0])
    x = mesh2.nodes[solid] - [0, 0, 2]
    assert r.electric_potential[0] == 0 and np.max(np.abs(r.displacement[0, solid] - x*stretch)) <= 1e-12
    assert r.travel[0] == pytest.approx(np.linalg.norm(stretch), rel=1e-9) and r.travel[0] > 5e-3
    # between clamps an axial stress is in balance: the given shape is kept exactly
    mesh, conditions = buckled_beam(np.diag([1e8, 0, 0]))
    assert np.all(electrostatic_actuation_path_3d(mesh, maximum_travel=0.1, **conditions).displacement[0] == 0)


# --------------------------------------------------------------------------- T8

def held(x):
    return np.stack([(x[0] < 1e-9) | (x[0] > 10 - 1e-9), (x[0] < 1e-9) | (x[1] < 1e-9), x[0] < 1e-9])


def still(x):
    far = (x[1] > 4 - 1e-9) | (x[2] < 1e-9) | (x[2] > 4 - 1e-9) | (x[0] < 1e-9)
    return np.stack([far | (x[0] > 10 - 1e-9), far | (x[1] < 1e-9), far])


def staggered_difference(level):
    from electrostatic_actuation3d_skfem import staggered
    mesh, conditions = stub(level)
    volts = 4.15e8                                                                                # half the voltage maximum
    r = solve_electrostatic_actuation_3d(mesh, electric_potential=volts, **conditions)
    linear = mesh.linear_mesh
    regions = np.asarray(linear.regions)
    u, _x, _turns = staggered((np.asarray(linear.nodes), np.asarray(linear.tets)), np.flatnonzero(regions == 0),
                              np.flatnonzero(regions == 1), held, still, lambda x: x[2] < 1e-9, E=E, nu=NU, eps_r=1.0, volts=volts)
    return np.max(np.linalg.norm(u, axis=0))/r.gap/r.travel[0] - 1


def test_t8_independent_staggered_solve():
    difference = staggered_difference(1)
    print("T8", difference)
    assert abs(difference) <= 5e-3


@pytest.mark.slow
def test_t8_independent_staggered_solve_on_a_finer_mesh():
    difference = staggered_difference(3)
    print("T8", difference)
    assert abs(difference) <= 5e-3


# --------------------------------------------------------------------------- T9, T14

#: Batra, Porfiri, Spinello, J. Sound Vib. 309 (2008) 600-612, tables 4 to 6, ANSYS: (V at pull-in, largest deflection there, um)
PUBLISHED = {100e6: (226.0, 0.618), 0.0: (208.0, 0.642), -100e6: (188.0, 0.660)}


@pytest.mark.slow
@pytest.mark.parametrize("stress", list(PUBLISHED))
def test_t9_the_published_narrow_beam(stress):
    mesh, conditions = narrow_beam(1, stress)
    r = electrostatic_actuation_path_3d(mesh, maximum_travel=0.7, **conditions)
    volts, deflection = PUBLISHED[stress]
    found = r.pull_in_electric_potential, r.travel[r.pull_in_index]*r.gap*1e6
    print("T9", stress, found, found[0]/volts - 1, found[1]/deflection - 1)
    assert found == pytest.approx((volts, deflection), rel=0.05) and r.pull_in_index == r.stability_limit_index


# --------------------------------------------------------------------------- T10

def dense_count(m, u, beta):
    """The negative eigenvalues of the condensed stiffness, found by a dense solve."""
    operator = m.coupled(m.solid_stiffness(u), beta, m.solve_gap(u))
    K = np.stack([operator @ c for c in np.eye(len(m.free))], axis=1)
    return int(np.sum(np.linalg.eigvalsh(0.5*(K + K.T)) < 0))


def test_t10_eigenvalues_and_the_dense_count_agree_past_a_second_instability():
    mesh, conditions = slice_of_beam(6, 1, length=20.0)
    curve = actuation._Curve(model_of(mesh, **{**conditions, "youngs_modulus": E}))
    trace = actuation._Trace(curve)
    trace.follow(stop_travel=0.6)
    m, seen = curve.model, []
    at = trace.states[trace.pull_in]
    assert abs(at.values[0]) <= 1e-3
    for k in (trace.pull_in - 1, trace.pull_in + 1, len(trace.states) - 1):
        state = trace.states[k]
        for factor in (1.0, 4.0, 400.0):                             # the same shape under a larger load: more motions give way
            beta = factor*state.beta
            count = m.lowest(m.coupled(m.solid_stiffness(state.u), beta, m.solve_gap(state.u)), curve.reference,
                             curve.reference_factor)[1]
            seen.append(count)
            assert count == dense_count(m, state.u, beta), (k, factor)
            if factor == 1.0:
                assert count == state.negative == (0 if k < trace.pull_in else 1)
    print("T10", seen)
    assert len(m.free) >= 100 and max(seen) > discrete.EIGENVALUES       # enough unknowns for Lanczos, and more than one batch


# --------------------------------------------------------------------------- T11

def test_t11_units_do_not_matter():
    results = []
    for scale in (1.0, 1e-9, 1e-3):
        mesh, conditions = stub(1, scale)
        results.append(electrostatic_actuation_path_3d(mesh, maximum_travel=0.2, arc_step=0.1, **conditions))
        r = results[-1]
        assert r.electric_potential/scale == pytest.approx(results[0].electric_potential, rel=1e-9)
        assert r.displacement/scale == pytest.approx(results[0].displacement, rel=1e-9, abs=1e-10)


def test_t11_a_plane_of_symmetry_is_the_whole():
    mesh, conditions = stub(1)
    volts = [2e8, 5e8]
    half = solve_electrostatic_actuation_3d(mesh, electric_potential=volts, **conditions)
    both = {**conditions, "sliding_boundary": ("middle",),
            "prescribed_displacement": {k: v for k, v in conditions["prescribed_displacement"].items() if k != "centre"}}
    whole = solve_electrostatic_actuation_3d(mirrored(mesh, 1, 0.0), electric_potential=volts, **both)
    assert whole.travel == pytest.approx(half.travel, rel=1e-6)
    assert whole.charge == pytest.approx(2*half.charge, rel=1e-6)
    assert whole.electric_force[:, 2] == pytest.approx(2*half.electric_force[:, 2], rel=1e-6)
    assert np.max(np.abs(whole.electric_force[:, 1])) <= 1e-6*np.max(np.abs(whole.electric_force))


def test_a_plane_of_symmetry_hides_the_tilt_and_the_result_says_so():
    """A plate on a post tilts (found in review). A quarter of it stays stable far above that voltage. Beside the tilted branch the default
    step has to be taken back."""
    mesh, conditions = plate_on_a_post("xy")
    quarter = solve_electrostatic_actuation_3d(mesh, electric_potential=2e9, **conditions)
    assert quarter.stable[0] and "stable within the symmetry" in quarter.symmetry_note and "tilting" in quarter.symmetry_note
    mesh, conditions = plate_on_a_post("x")
    with pytest.raises(PullInError, match="is above the limit") as refused:
        solve_electrostatic_actuation_3d(mesh, electric_potential=2e9, **conditions)
    assert refused.value.path.stability_limit_electric_potential == pytest.approx(1.326e9, rel=2e-3)
    # the plane of symmetry given by the support alone also brings the note, a side held in all directions does not
    support = {**conditions, "sliding_boundary": ()}
    assert solve_electrostatic_actuation_3d(mesh, electric_potential=1e8, **support).symmetry_note == quarter.symmetry_note
    support["prescribed_displacement"] = {"top": (0, 0, 0)}
    assert solve_electrostatic_actuation_3d(mesh, electric_potential=1e8, **support).symmetry_note is None


def test_a_limit_beside_another_branch_says_that_it_was_only_approached():
    """Half a plate on a post, one corner of it 1e-4 lower (found in review): the curve can step over to the tilted branch."""
    from galerkin import Mesh3D, QuadraticMesh3D
    mesh, conditions = plate_on_a_post("xy")
    linear = mirrored(mesh, 0, 0.0).linear_mesh
    x = np.array(linear.nodes)
    x[(abs(x[:, 2] - 1) < 1e-9) & (abs(x[:, 0] + 6) < 1e-9) & (x[:, 1] < 6.1), 2] += 1e-4
    mesh = QuadraticMesh3D(Mesh3D(x, np.array(linear.tets), regions=linear.regions, region_names=linear.region_names,
                                  tagged_faces=linear.tagged_faces))
    conditions = {**conditions, "sliding_boundary": ("y",), "prescribed_displacement": {
        k: v for k, v in conditions["prescribed_displacement"].items() if k != "x"}}
    met = electrostatic_actuation_path_3d(mesh, maximum_travel=0.12, **conditions)
    with pytest.warns(RuntimeWarning, match="last stable state that was found"):
        near = electrostatic_actuation_path_3d(mesh, maximum_travel=0.12, arc_step=0.02, **conditions)
    assert met.limit_note is None and abs(met.lowest_stiffness_ratio[met.stability_limit_index]) < 1e-6
    assert near.lowest_stiffness_ratio[near.stability_limit_index] > 1e-3 and "arc_step" in near.limit_note
    assert 0.99 < near.stability_limit_electric_potential/met.stability_limit_electric_potential < 1


def test_a_point_that_is_not_located_ends_the_curve_with_what_was_found(monkeypatch):
    mesh, conditions = stub(1)

    def lost(self, state, ds, upper, at_fold):
        if self.curve.model.travel(upper.u) > 0.1:
            raise ActuationConvergenceError("not located")
        return None
    monkeypatch.setattr(actuation._Trace, "_loss", lost)
    with pytest.raises(ActuationConvergenceError, match="not located; a smaller arc_step may help") as stopped:
        electrostatic_actuation_path_3d(mesh, maximum_travel=0.3, **conditions)
    assert 0.09 < stopped.value.path.travel[-1] <= 0.1 and np.all(stopped.value.path.stable)


# --------------------------------------------------------------------------- T12, T16

def test_t12_a_soft_solid_is_refused_with_its_curve():
    mesh, conditions = column(2e-4, G, 2e-4)
    with pytest.raises(SoftSolidError, match="surface ripples could give way first") as refused:
        electrostatic_actuation_path_3d(mesh, youngs_modulus=E, poisson_ratio=NU, **conditions)
    path = refused.value.path
    assert path.stability_limit_index is None and np.all(path.pressure_over_modulus <= actuation.PRESSURE_LIMIT)
    assert actuation.PRESSURE_LIMIT == 1e-3 and np.all(path.stable)
    with pytest.raises(SoftSolidError):
        solve_electrostatic_actuation_3d(mesh, youngs_modulus=E, poisson_ratio=NU, electric_potential=1.5*path.electric_potential[-1],
                                         **conditions)


def test_t12_t16_voltages_around_pull_in_and_the_note_on_ripples():
    mesh, conditions = column(H, G, 2e-4)
    material = dict(youngs_modulus=E, poisson_ratio=NU, **conditions)
    path = electrostatic_actuation_path_3d(mesh, **material)
    top = path.pull_in_electric_potential
    r = solve_electrostatic_actuation_3d(mesh, electric_potential=[0.0, 0.5*top, 0.999*top], **material)
    assert np.all(r.stable) and r.electric_potential == pytest.approx([0, 0.5*top, 0.999*top], rel=1e-12)
    for one in (path, r):
        assert "ripples" in one.ripples_note and "not judged" in one.ripples_note
    with pytest.raises(PullInError, match="no equilibrium exists") as refused:
        solve_electrostatic_actuation_3d(mesh, electric_potential=[0.5*top, 1.001*top], **material)
    assert refused.value.path.stability_limit_electric_potential == pytest.approx(top, rel=1e-9)
    for volts in (top, np.nextafter(top, 0), np.nextafter(top, 1e9), refused.value.path.pull_in_electric_potential):      # to the last digit
        try:
            assert np.all(solve_electrostatic_actuation_3d(mesh, electric_potential=volts, **material).stable)
        except PullInError:
            pass
    with pytest.raises(PullInError):
        solve_electrostatic_actuation_3d(mesh, electric_potential=top, **material)


def test_t12_a_stalled_iteration_gives_no_state(monkeypatch):
    mesh, conditions = stub(1)
    monkeypatch.setattr(discrete, "gmres", lambda system, goal, **_: (0.999*goal, 1))              # not converged, nearly right
    with pytest.raises(ActuationConvergenceError, match="an iteration fails") as stopped:
        electrostatic_actuation_path_3d(mesh, maximum_travel=0.3, **conditions)
    assert len(stopped.value.path.travel) == 1                          # only the start, which needs no iteration
    with pytest.raises(ActuationConvergenceError):
        solve_electrostatic_actuation_3d(mesh, electric_potential=1e8, **conditions)


def test_t12_eigenvalues_that_do_not_converge_leave_no_state(monkeypatch):
    from scipy.sparse.linalg import ArpackNoConvergence

    def fails(*_, **__):
        raise ArpackNoConvergence("stopped", np.zeros(0), np.zeros((0, 0)))
    monkeypatch.setattr(discrete, "eigsh", fails)
    mesh, conditions = stub(1)
    with pytest.raises(ActuationConvergenceError, match="its stability is not known"):
        electrostatic_actuation_path_3d(mesh, maximum_travel=0.3, **conditions)


def test_t12_a_folded_gap_ends_the_curve_with_what_was_found(monkeypatch):
    mesh, conditions = stub(1)
    folded = discrete.Model.inverted
    monkeypatch.setattr(discrete.Model, "inverted", lambda self, u: folded(self, u) or self.travel(u) > 0.2)
    with pytest.raises(ActuationConvergenceError, match="an element folds") as stopped:
        electrostatic_actuation_path_3d(mesh, maximum_travel=0.3, **conditions)
    path = stopped.value.path
    assert 0.15 < path.travel[-1] <= 0.2 and path.stability_limit_index is None


@pytest.mark.parametrize("change, words", [
    (dict(ground="floor"), "'floor' is not a tag"), (dict(ground=()), "at least one tag"), (dict(ground="clamp"), "ground must lie on"),
    (dict(prescribed_displacement={"clamp": (0, 0)}), "three of 0"), (dict(prescribed_displacement={"clamp": (0, 0, 1e-9)}), "three of 0"),
    (dict(prescribed_displacement={"centre": (None, 0, None)}), "free to move rigidly"),
    (dict(prescribed_displacement={"ground": (0, 0, 0)}), "is not on the solid"),
    (dict(initial_stress=[1e6, 0, 0]), "3 x 3"), (dict(initial_stress=[[0, 1e6, 0], [0, 0, 0], [0, 0, 0]]), "symmetric"),
    (dict(solid_region="beam"), "not one of the mesh's region_names"), (dict(poisson_ratio=0.5), "poisson_ratio"),
    (dict(youngs_modulus=0.0), "youngs_modulus"), (dict(relative_permittivity=-1.0), "relative_permittivity"),
    (dict(maximum_travel=1.0), "maximum_travel"), (dict(arc_step=1.0), "arc_step"), (dict(sliding_boundary="wall"), "'wall' is not a tag")])
def test_inputs_are_checked(change, words):
    mesh, conditions = stub(1)
    with pytest.raises(ValueError, match=words):
        electrostatic_actuation_path_3d(mesh, **{**conditions, **change})


def test_the_mesh_must_be_quadratic():
    mesh, conditions = stub(1)
    with pytest.raises(TypeError, match="QuadraticMesh3D"):
        electrostatic_actuation_path_3d(mesh.linear_mesh, **conditions)


# --------------------------------------------------------------------------- T17

def test_t17_below_the_refusal_the_ripples_of_the_2d_engine_never_come_first():
    """The 2D engine judges ripples. Up to the pressure at which the 3D engine refuses, it names pull-in as the limit."""
    from electrostatic_actuation_cases import clamped_beam
    from electrostatic_actuation_cases import column as column2
    pressures = []
    cases = [(column2, (0.5, 1e-3), dict(width=1e-3)), (column2, (0.5, 1e-3), dict(width=4e-3, n=6)),
             (clamped_beam, (0.1, 0.02, 24), {}), (clamped_beam, (0.2, 0.0105, 24, 4), {})]
    for make, arguments, options in cases:
        mesh, conditions = make(*arguments, **options)
        r = electrostatic_actuation_path_2d(mesh, youngs_modulus=E, poisson_ratio=NU, maximum_travel=0.5, **conditions)
        k = r.stability_limit_index
        pressures.append(epsilon_0*r.electric_potential[k]**2/2/(r.gap*(1 - r.travel[k]))**2/E)
        assert k == r.pull_in_index and k is not None
    print("T17", pressures)
    assert 0.8e-3 < max(pressures) <= 1e-3
