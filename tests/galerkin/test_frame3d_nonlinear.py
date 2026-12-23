# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_3d_nonlinear: the element gates and the API.

Gates of the large-displacement pre-registration (with its amendments 1 and 2), thresholds as registered:
- G1, the tangent at the undeformed state equals the linear stiffness, ‖K_T(0) − K‖/‖K‖ ≤ 1e-12;
- G2, the small-load limit equals ``solve_frame_3d``, ‖u(λ)/λ − u_lin‖/‖u_lin‖ ≤ 1e-5 for displacements, rotations
  and end forces;
- G5, the consistent tangent against central differences of the internal force (step 1e-6, spins applied
  multiplicatively) on 20 seeded states, ‖K_fd − K‖_F/‖K‖_F ≤ 1e-6;
- G7, objectivity: f(Q s) = Q f(s), K(Q s) = Q K Qᵀ and the local section forces unchanged, ≤ 1e-10.
Then the result surface, the typed error and the refusals of registration §7 and amendment 1.
"""
import dataclasses
import math

import numpy as np
import pytest

import api_scan
import frame3d_nonlinear_cases as cases
from galerkin import _frame3d_nonlinear as nl
from galerkin import _rotations as rot
from galerkin.frame3d import (FrameCriticalPoint, FrameNonlinearError, FrameNonlinearResult, Member, _corotational_matrices,
                              _Model, general_section, i_section, rectangle_section, solve_frame_3d,
                              solve_frame_3d_nonlinear, solve_frame_buckling_3d)

E, NU = 210e9, 0.3
G = E / (2 * (1 + NU))


# ------------------------------------------------------------------------------------------- models

def portal():
    """The docs page's portal, with nodal forces only."""
    nodes = np.array([[0, 0, 0], [0, 4, 0], [6, 4, 0], [6, 0, 0]], float)
    sec = i_section(height=0.3, flange_width=0.15, flange_thickness=0.012, web_thickness=0.008, poisson_ratio=0.3)
    steel = dict(section=sec, youngs_modulus=210e9, shear_modulus=81e9)
    members = [Member(0, 1, orientation=(-1, 0, 0), **steel), Member(1, 2, orientation=(0, 1, 0), **steel),
               Member(2, 3, orientation=(1, 0, 0), **steel)]
    held = {0: "clamped", 3: "clamped", 1: ("uz", "rx", "ry"), 2: ("uz", "rx", "ry")}
    return nodes, members, held, dict(force={1: (2e4, 0, 0), 2: (0.0, -1.5e4, 0.0)})


def space_frame():
    """A 3D frame of beams and truss bars in seeded random orientations; one beam is stocky (Φ ≥ 0.1)."""
    rng = np.random.default_rng(5)
    nodes = np.array([[0, 0, 0], [2.0, 0.3, 0.1], [2.2, 1.9, 0.4], [0.1, 2.1, -0.2], [1.1, 1.0, 1.8]], float)
    slender = rectangle_section(width=0.05, height=0.08, poisson_ratio=NU)
    stocky = rectangle_section(width=0.5, height=0.7, poisson_ratio=NU)
    bar = general_section(cross_section_area=2e-4, second_moment_of_area=(1e-9, 1e-9), torsion_constant=1e-9,
                          shear_correction_factor=(1, 1))
    members = []
    for i, j, sec in ((0, 1, slender), (1, 2, stocky), (2, 3, slender), (3, 0, slender), (1, 4, slender),
                      (2, 4, slender)):
        members.append(Member(i, j, section=sec, youngs_modulus=E, shear_modulus=G,
                              orientation=tuple(rng.normal(size=3))))
    members += [Member(0, 4, section=bar, youngs_modulus=E, kind="truss"),
                Member(3, 4, section=bar, youngs_modulus=E, kind="truss")]
    held = {0: "clamped", 3: "pinned"}
    return nodes, members, held, dict(force={4: (3e3, -2e3, -5e3), 2: (1e3, 1e3, 0.0)})


def planar_frame_with_moments():
    """A planar two-bay frame in the x-y plane with nodal forces in the plane and moments about z."""
    nodes = np.array([[0, 0, 0], [0, 3, 0], [4, 3, 0], [4, 0, 0], [8, 3, 0], [8, 0, 0]], float)
    sec = rectangle_section(width=0.2, height=0.3, poisson_ratio=NU)
    steel = dict(section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0.0, 0.0, 1.0))
    members = [Member(a, b, **steel) for a, b in ((0, 1), (1, 2), (2, 3), (2, 4), (4, 5))]
    held = {k: ("uz", "rx", "ry") for k in range(6)}
    held.update({0: "clamped", 3: "pinned", 5: "clamped"})
    held[3] = ("ux", "uy", "uz", "rx", "ry")
    return nodes, members, held, dict(force={1: (1e4, -2e4, 0), 4: (0, -3e4, 0)}, moment={2: (0, 0, 5e3)})


SMALL_LOAD_CASES = {"portal": portal, "space frame": space_frame, "planar frame with moments": planar_frame_with_moments}


def _system(nodes, members, held=None, force=None, moment=None):
    model = _Model(nodes, members)
    from galerkin.frame3d import _held, _node_vectors
    h = _held(held, model.n)
    system = nl.System(model, h, _corotational_matrices)
    system.q = nl.load_vector(system, _node_vectors(force, model.n, "force"), _node_vectors(moment, model.n, "moment"))
    return model, system


def _scaled(system, k):
    s = system.force_scale
    return k * s[:, None] * s[None, :]


def _identity_state(system):
    return nl.State(system.x0.copy(), np.tile([1.0, 0.0, 0.0, 0.0], (system.n, 1)))


# ------------------------------------------------------------------------------------------- G1, G2

@pytest.mark.parametrize("case", list(SMALL_LOAD_CASES))
def test_g1_the_undeformed_tangent_is_the_linear_stiffness(case):
    nodes, members, held, loads = SMALL_LOAD_CASES[case]()
    model, system = _system(nodes, members, held, **loads)
    _, k, _ = system.evaluate(_identity_state(system))
    k_lin = model.assemble(0).toarray()
    # rotations scaled by L_c so that the norm does not mix units; G1: ≤ 1e-12
    assert np.linalg.norm(_scaled(system, k - k_lin)) <= 1e-12 * np.linalg.norm(_scaled(system, k_lin))


def _end_forces_linear(r):
    """The linear solve's local end forces (forces the nodes apply to each member) from its section forces."""
    sec = np.concatenate([r.normal_force[:, :, None], r.shear_force, r.torsional_moment[:, :, None],
                          r.bending_moment], axis=2)
    return np.concatenate([-sec[:, 0], sec[:, -1]], axis=1)


@pytest.mark.parametrize("case", list(SMALL_LOAD_CASES))
def test_g2_the_small_load_limit_is_the_linear_solve(case):
    nodes, members, held, loads = SMALL_LOAD_CASES[case]()
    lin = solve_frame_3d(nodes, members, held=held, **loads)
    l_min = min(np.linalg.norm(nodes[m.end] - nodes[m.start]) for m in members)
    lam = 1e-6 * l_min / np.max(np.abs(lin.displacement))
    try:
        buck = solve_frame_buckling_3d(nodes, members, held=held, **loads)
        lam = min(lam, 1e-6 * abs(float(buck.load_factor[0])))
    except ValueError:
        pass                                               # no compressed member
    r = solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=[lam], **loads)
    ends_lin = _end_forces_linear(lin)
    for got, ref in ((r.displacement[1] / lam, lin.displacement), (r.rotation[1] / lam, lin.rotation),
                     (r.end_forces[1] / lam, ends_lin)):
        assert np.linalg.norm(got - ref) <= 1e-5 * np.linalg.norm(ref)     # G2: ≤ 1e-5


# ------------------------------------------------------------------------------------------- G5, G7

def _tangent_frame():
    """Three beams (one stocky) and two bars meeting at four nodes, for the tangent checks."""
    nodes = np.array([[0, 0, 0], [1.2, 0.3, -0.2], [1.5, 1.4, 0.6], [0.2, 1.1, 1.3]], float)
    sec = rectangle_section(width=0.3, height=0.5, poisson_ratio=0.3)
    beam = dict(section=sec, youngs_modulus=1e3, shear_modulus=400.0)
    members = [Member(0, 1, orientation=(0, 0, 1), **beam), Member(1, 2, orientation=(1, 0, 0), **beam),
               Member(2, 3, orientation=(0, 1, 0), **beam),
               Member(0, 3, section=sec, youngs_modulus=1e3, kind="truss"),
               Member(1, 3, section=sec, youngs_modulus=1e3, kind="truss")]
    return nodes, members


def _random_states(system, count=20, seed=2026):
    """Seeded states: a rigid motion of any size (rotation vectors up to 3π, so total rotations above 2π) times a
    deformation of strain about 1e-3 and local rotations up to 0.5 rad."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(count):
        big = rng.normal(size=3)
        big *= rng.uniform(0.0, 3.0 * math.pi) / np.linalg.norm(big)
        qr = rot.quaternion_from_rotation_vector(big)
        r = rot.matrix_from_quaternion(qr)
        x = (system.x0 * (1.0 + 1e-3 * rng.normal(size=3)) + 1e-3 * rng.normal(size=system.x0.shape)) @ r.T \
            + rng.normal(size=3)
        local = rng.normal(size=(system.n, 3))
        local *= (rng.uniform(0.0, 0.25, system.n) / np.linalg.norm(local, axis=1))[:, None]
        quat = rot.quaternion_multiply(rot.quaternion_from_rotation_vector(local), np.tile(qr, (system.n, 1)))
        out.append(nl.State(x, quat))
    return out


def _finite_difference_tangent(system, state, h=1e-6):
    k = np.zeros((system.size, system.size))
    for j in range(system.size):
        d = np.zeros(system.size)
        d[j] = h * (1.0 if system.rotational[j] else system.lc)
        fp, _, _ = system.evaluate(nl.update(system, state, d), tangent=False)
        fm, _, _ = system.evaluate(nl.update(system, state, -d), tangent=False)
        k[:, j] = (fp - fm) / (2.0 * d[j])
    return k


def test_g5_the_tangent_is_the_derivative_of_the_internal_force():
    nodes, members = _tangent_frame()
    _, system = _system(nodes, members)
    worst = 0.0
    for state in _random_states(system):
        _, k, local = system.evaluate(state)
        th = local["beam"]["rotations"].reshape(-1, 2, 3)
        assert np.max(np.linalg.norm(th, axis=2)) <= 0.5 + 1e-12
        assert np.max(np.abs(local["beam"]["strain"])) > 1e-4          # the N-dependent terms matter
        k_fd = _finite_difference_tangent(system, state)
        worst = max(worst, np.linalg.norm(_scaled(system, k_fd - k)) / np.linalg.norm(_scaled(system, k)))
    assert worst <= 1e-6                                                # G5: ≤ 1e-6


def _rotations_for_objectivity():
    rng = np.random.default_rng(7)
    axes = rng.normal(size=(3, 3))
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    angles = (0.7, 2.3, math.pi - 1e-3)                                 # one near π
    return [rot.matrix_from_quaternion(rot.quaternion_from_rotation_vector(a * ax)) for a, ax in zip(angles, axes)]


def _blockdiag(q, size, system):
    big = np.zeros((size, size))
    for a in range(system.n):
        for blk in range(2):
            d = system.dof[a, 3 * blk:3 * blk + 3]
            if d[0] >= 0:
                big[np.ix_(d, d)] = q
    return big


def _check_objective(system, system_q, state, q):
    f, k, loc = system.evaluate(state)
    rq = rot.quaternion_from_matrix(q)
    state_q = nl.State(state.x @ q.T, rot.quaternion_multiply(rot.quaternion_multiply(np.tile(rq, (system.n, 1)),
                                                                                       state.quat),
                                                              rot.quaternion_inverse(np.tile(rq, (system.n, 1)))))
    fq, kq, locq = system_q.evaluate(state_q)
    big = _blockdiag(q, system.size, system)
    out = [np.linalg.norm(fq - big @ f) / np.linalg.norm(f),
           np.linalg.norm(_scaled(system, kq - big @ k @ big.T)) / np.linalg.norm(_scaled(system, k))]
    for kind in ("beam", "bar"):
        if kind in loc:
            a = loc[kind]["normal_force"]
            out.append(np.max(np.abs(locq[kind]["normal_force"] - a)) / max(np.max(np.abs(f)), 1e-300))
    m, mq = loc["beam"]["moments"], locq["beam"]["moments"]
    out.append(np.max(np.abs(mq - m)) / np.max(np.abs(m)))
    return max(out)


def test_g7_objectivity_of_forces_tangent_and_section_forces():
    worst = 0.0
    # the G5 states
    nodes, members = _tangent_frame()
    _, system = _system(nodes, members)
    states = _random_states(system)
    for q in _rotations_for_objectivity():
        rot_members = [dataclasses.replace(m, orientation=None if m.orientation is None
                                           else tuple(q @ np.asarray(m.orientation, float))) for m in members]
        _, system_q = _system(nodes @ q.T, rot_members)
        for state in states:
            worst = max(worst, _check_objective(system, system_q, state, q))
    # the converged 45° bend at P = 600, 8 elements (amendment 2)
    nodes, members, held, loads = cases.bend(8)
    r = solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=np.linspace(100, 600, 6), **loads)
    _, system = _system(nodes, members, held, **loads)
    state = nl.State(nodes + r.displacement[-1], r.rotation_quaternion[-1])
    for q in _rotations_for_objectivity():
        n_q, m_q, held_q, loads_q = cases.bend(8, rotation=q)
        _, system_q = _system(n_q, m_q, held_q, **loads_q)
        worst = max(worst, _check_objective(system, system_q, state, q))
    assert worst <= 1e-10                                               # G7: ≤ 1e-10


# ------------------------------------------------------------------------------------------- result surface

@pytest.fixture(scope="module")
def rules():
    return api_scan.load_rules()


@pytest.mark.parametrize("cls", [FrameNonlinearResult, FrameCriticalPoint])
def test_fields_are_registry_or_structural_names(cls, rules):
    registry_fields = []
    for f in dataclasses.fields(cls):
        structural = api_scan.structural_entry(f.name, cls.__module__, rules)
        quantity = rules.registry.get(f.name)
        assert structural is not None or quantity is not None, f"{cls.__name__}.{f.name}"
        if structural is None and quantity is not None:
            assert "result" in quantity[0], f"{cls.__name__}.{f.name} has no result place"
            registry_fields.append(f.name)
    assert set(cls.UNITS) == set(registry_fields), cls.__name__
    for name, unit in cls.UNITS.items():
        assert unit == rules.registry[name][1], (cls.__name__, name, unit)


def test_result_shapes_frozen_and_units():
    nodes, members, held, loads = cases.circle_cantilever(4)
    r = solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=[0.2, 0.4], **loads)
    s, n, m = 3, 5, 4
    assert r.control == "load" and r.load_factor.tolist() == [0.0, 0.2, 0.4]
    assert r.displacement.shape == (s, n, 3) and r.rotation.shape == (s, n, 3)
    assert r.rotation_quaternion.shape == (s, n, 4) and r.frame.shape == (s, m, 3, 3)
    assert r.end_forces.shape == (s, m, 12) and r.normal_force.shape == (s, m)
    assert r.reaction_force.shape == (s, n, 3) and r.rounding_floor.shape == (s, 2)
    assert len(r.residual_history) == s and r.iteration_count[0] == 0 and np.all(r.iteration_count[1:] >= 1)
    assert r.units["displacement"] == "m" and r.units["reaction_moment"] == "N m"
    with pytest.raises(dataclasses.FrozenInstanceError):
        r.control = "arc_length"
    # the reaction balances the end moment
    assert r.reaction_moment[-1, 0, 2] == pytest.approx(-0.4 * 2 * math.pi * 100 / 10, rel=1e-9)
    assert r.warnings == ()


def test_the_typed_error_carries_the_converged_path():
    nodes, members, held, loads = cases.two_bar_truss()
    with pytest.raises(FrameNonlinearError) as info:
        # one iteration cannot converge the second, nonlinear step
        solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=[1e-5, 3e-4], iteration_limit=1, **loads)
    path = info.value.path
    assert isinstance(path, FrameNonlinearResult)
    assert path.load_factor[0] == 0.0 and np.all(np.isfinite(path.displacement))
    assert "load factor" in str(info.value)


def test_dense_and_sparse_factorizations_agree(monkeypatch):
    nodes, members, held, loads = cases.lee_frame(10)[:4]
    opts = dict(held=held, control="arc_length", arc_length=dict(initial=5.0, maximum=20.0, max_steps=36), **loads)
    dense = solve_frame_3d_nonlinear(nodes, members, **opts)
    monkeypatch.setattr(nl, "DENSE_LIMIT", 10)
    sparse = solve_frame_3d_nonlinear(nodes, members, **opts)
    np.testing.assert_allclose(sparse.load_factor, dense.load_factor, rtol=1e-9, atol=0)
    np.testing.assert_allclose(sparse.displacement, dense.displacement, rtol=0, atol=1e-9 * 120)
    assert np.array_equal(sparse.negative_eigenvalue_count, dense.negative_eigenvalue_count)
    assert np.array_equal(sparse.determinant_sign, dense.determinant_sign)
    assert len(sparse.critical_points) == len(dense.critical_points) == 1
    assert sparse.critical_points[0].load_factor == pytest.approx(dense.critical_points[0].load_factor, rel=1e-9)


# ------------------------------------------------------------------------------------------- refusals

def _cantilever():
    nodes, members, held, loads = cases.circle_cantilever(2)
    return nodes, members, held


def _call(**kw):
    nodes, members, held = _cantilever()
    base = dict(held=held, force={2: (0.0, 1.0, 0.0)}, load_factors=[1.0])
    base.update(kw)
    return solve_frame_3d_nonlinear(nodes, members, **base)


def _three_d_moment():
    nodes = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1]], float)
    sec = rectangle_section(width=0.1, height=0.2, poisson_ratio=NU)
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=o)
               for i, o in ((0, (0, 1, 0)), (1, (1, 0, 0)), (2, (1, 0, 0)))]
    return solve_frame_3d_nonlinear(nodes, members, held={0: "clamped"}, moment={3: (0, 0, 1.0)}, load_factors=[1.0])


def _moment_off_normal():
    nodes, members, held = _cantilever()
    return solve_frame_3d_nonlinear(nodes, members, held=held, moment={2: (0.0, 1.0, 1.0)}, load_factors=[1.0])


def _force_out_of_plane_with_moment():
    nodes, members, held = _cantilever()
    return solve_frame_3d_nonlinear(nodes, members, held=held, moment={2: (0.0, 0.0, 1.0)},
                                    force={2: (0.0, 0.0, 1.0)}, load_factors=[1.0])


def _released():
    nodes, members, held = _cantilever()
    members = [dataclasses.replace(members[0], released=(("rz", "end"),)), members[1]]
    return solve_frame_3d_nonlinear(nodes, members, held=held, force={2: (0, 1.0, 0)}, load_factors=[1.0])


NONLINEAR_REFUSALS = [
    ("prescribed", lambda: _call(prescribed={1: {"ux": 0.0}}), "prescribed displacements are not supported"),
    ("springs", lambda: _call(springs={2: {"uy": 1.0}}), "springs are not supported"),
    ("line_force_density", lambda: _call(line_force_density={0: (0, 1.0, 0)}), r"member loads \(line_force_density\)"),
    ("line_loads", lambda: _call(line_loads={0: [(0.0, 1.0, (0, 1, 0), (0, 1, 0))]}), r"member loads \(line_loads\)"),
    ("point_forces", lambda: _call(point_forces={0: [(1.0, (0, 1, 0))]}), r"member loads \(point_forces\)"),
    ("point_moments", lambda: _call(point_moments={0: [(1.0, (0, 0, 1))]}), r"member loads \(point_moments\)"),
    ("temperature_change", lambda: _call(temperature_change={0: 1.0}), r"temperature loads \(temperature_change\)"),
    ("temperature_gradient", lambda: _call(temperature_gradient={0: (1.0, 0.0)}),
     r"temperature loads \(temperature_gradient\)"),
    ("end releases", _released, "end releases are not supported"),
    ("moment in a non-planar model", _three_d_moment, "semi-tangential moments are not supported in this version"),
    ("moment not normal to the plane", _moment_off_normal, "only fixed-axis moments in planar models"),
    ("force out of the plane of a moment model", _force_out_of_plane_with_moment, "a force is not in the plane"),
    ("one held rotation component", lambda: _call(held={0: "clamped", 2: ("rx",)}), "exactly one rotation component"),
    ("zero reference load", lambda: _call(force=None), "the reference load is zero"),
    ("zero load vector", lambda: _call(force={2: (0.0, 0.0, 0.0)}), "the reference load is zero"),
    ("load on held components only", lambda: _call(force={0: (0.0, 1.0, 0.0)}), "only on held components"),
    ("unknown control", lambda: _call(control="displacement"), "control must be"),
    ("load factors missing", lambda: _call(load_factors=None), "needs load_factors"),
    ("load factors not increasing", lambda: _call(load_factors=[1.0, 0.5]), "increasing"),
    ("load factors from zero", lambda: _call(load_factors=[0.0, 1.0]), "increasing"),
    ("arc options under load control", lambda: _call(arc_length={"initial": 1.0}), "arc_length is for"),
    ("load factors under arc length", lambda: _call(control="arc_length"), "load_factors are for"),
    ("unknown arc option", lambda: _call(control="arc_length", load_factors=None, arc_length={"step": 1.0}),
     "unknown key"),
    ("arc minimum above maximum", lambda: _call(control="arc_length", load_factors=None,
                                                arc_length={"minimum": 2.0, "maximum": 1.0}), "must not exceed"),
    ("stop displacement component", lambda: _call(control="arc_length", load_factors=None,
                                                  arc_length={"stop_displacement": (2, "rx", 1.0)}), "component"),
    ("relative tolerance", lambda: _call(relative_tolerance=0.0), "relative_tolerance"),
    ("iteration limit", lambda: _call(iteration_limit=0), "iteration_limit"),
    ("critical points flag", lambda: _call(critical_points=1), "critical_points"),
]


@pytest.mark.parametrize("name, call, match", NONLINEAR_REFUSALS, ids=[r[0] for r in NONLINEAR_REFUSALS])
def test_refusals_are_named(name, call, match):
    with pytest.raises(ValueError, match=match):
        call()


def test_text_values_raise_type_error():
    for kw in (dict(force={2: ("1 kN", 0, 0)}), dict(relative_tolerance="1e-10"),
               dict(line_force_density={0: ("1 N/m", 0, 0)})):
        with pytest.raises(TypeError, match="SI numbers only"):
            _call(**kw)


def test_a_local_rotation_above_the_limit_is_refused():
    """One element bent through a full turn would need a local end rotation of π: refused with the typed error."""
    nodes, members, held, loads = cases.circle_cantilever(1)
    with pytest.raises(FrameNonlinearError, match="pi/2|pi or more|did not converge"):
        solve_frame_3d_nonlinear(nodes, members, held=held, load_factors=[0.25, 0.5, 0.75], **loads)
