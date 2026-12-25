# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.cohesive_zone2d: bilinear mixed-mode cohesive interfaces, fast checks.

The law (no mesh): the area under the mixed-mode curve is the Benzeggagh-Kenane toughness, the peak traction is
K delta_0(B), the consistent tangent matches central differences, and damage never heals (the secant branch).
Small double cantilever beam (DCB) and end-notched flexure (ENF) runs on coarse meshes: the initial compliance
against galerkin.elasticity on the same mesh with a traction-free slit, the energy bookkeeping (external work =
strain energy + dissipated energy), monotone damage, linear unloading and reloading through the origin, and the
ENF snap-back of the load-point deflection followed under crack-mouth sliding control. The tolerances are those
of the pre-registered validation (docs/packages/galerkin/cohesive_zone2d.md); the full DCB/ENF study with
mesh, load-step and cohesive-length convergence is reported there, not run here.
"""
import dataclasses
import re
import warnings

import numpy as np
import pytest

import api_scan
from galerkin._cohesive import CONTACT_BAND, law_parameters, warn_of_work_defect
from galerkin.cohesive_zone2d import (CohesiveConvergenceError, CohesiveInterface2D, CohesiveLaw2D,
                                      CohesiveZone2DResult, solve_cohesive_zone_2d, split_mesh_at_interface)
from galerkin.elasticity import solve_elasticity
from galerkin.mesh import Mesh, rectangle_mesh

E, NU = 70e9, 0.3
H = 2e-3
G1, G2 = 300.0, 600.0
N = 30e6
S = N * np.sqrt(G2 / G1)
K = 1e16


def law(**over):
    kw = dict(cohesive_stiffness=K, cohesive_normal_strength=N, cohesive_shear_strength=S,
              mode_i_fracture_energy=G1, mode_ii_fracture_energy=G2, mixed_mode_exponent=2.0)
    kw.update(over)
    return CohesiveLaw2D(**kw)


def two_arms(length, nt):
    """Square cells H/nt, regions lower (y < H) and upper; arm end tags and a 1 mm load patch at mid-top."""
    m = rectangle_mesh(length, 2 * H, int(round(length * nt / H)), 2 * nt)
    regions = (m.nodes[m.triangles].mean(axis=1)[:, 1] > H).astype(int)
    edges = dict(m.boundary_edges)
    left = edges["left"]
    y = m.nodes[left].mean(axis=1)[:, 1]
    edges["top_end"], edges["bottom_end"] = left[y > H], left[y < H]
    top = edges["top"]
    edges["load_patch"] = top[np.abs(m.nodes[top].mean(axis=1)[:, 0] - length / 2) < 0.5e-3]
    return Mesh(m.nodes, m.triangles, m.boundary, edges, regions, ["lower", "upper"])


def precrack(mesh, interface, a0):
    return (mesh.nodes[interface.lower_edges].mean(axis=1)[:, 0] < a0).astype(float)


DCB_PATTERN = {("top_end", 1): 1.0, ("bottom_end", 1): -1.0}
DCB_SUPPORT = {("right", 0): 0.0, ("right", 1): 0.0}


def dcb(steps, nt=4, length=30e-3, a0=10e-3, cohesive=None):
    mesh, interface = split_mesh_at_interface(two_arms(length, nt), lower_region="lower", upper_region="upper")
    result = solve_cohesive_zone_2d(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", interface=interface,
                                    cohesive_law=cohesive or law(), prescribed_displacement=DCB_SUPPORT,
                                    load_pattern=DCB_PATTERN, control_pattern=DCB_PATTERN,
                                    control_displacement=steps, initial_damage=precrack(mesh, interface, a0))
    return mesh, interface, result


def test_the_path_ends_where_an_arm_that_nothing_holds_comes_off():
    """Only the lower arm is held, along its lower side. The upper one is lifted by its cracked end until the last
    points part; its position is undetermined from there on, with or without a coarser path before.

    Long before that the solver must not jump to an upper arm that floats away with no force. 6571.872 N/m is the force of the
    module's first solver, which accepted a residual by the relative tolerance only."""
    mesh, interface = split_mesh_at_interface(two_arms(10e-3, 4), lower_region="lower", upper_region="upper")
    p = mesh.nodes
    bottom = np.flatnonzero(p[:, 1] == p[:, 1].min())
    lift = {("top_end", 1): 1.0}
    stops = []

    def solve(steps):
        return solve_cohesive_zone_2d(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", interface=interface,
                                      cohesive_law=law(), load_pattern=lift, control_pattern=lift, control_displacement=steps,
                                      prescribed_displacement={(int(n), c): 0.0 for n in bottom for c in (0, 1)},
                                      initial_damage=precrack(mesh, interface, 3e-3))
    for step in (10e-6, 5e-6):
        steps = step * np.arange(1, round(2e-3 / step) + 1)
        assert solve(steps[steps < 92e-6]).force_per_depth[-1] == pytest.approx(6571.872, rel=1e-6)
        with pytest.raises(CohesiveConvergenceError, match="separates a part of the body that no support holds") as caught:
            solve(steps)
        assert caught.value.separated and "np.float64" not in str(caught.value)
        stops.append(steps[caught.value.step_index])
    assert abs(stops[0] - stops[1]) <= 10e-6 * (1 + 1e-9)


# ------------------------------------------------------------------------------------------------ the law

def test_mixed_mode_area_is_the_bk_toughness_and_the_peak_is_k_delta0():
    c = law()
    for b in (0.0, 0.25, 0.5, 0.75, 1.0):
        d0 = np.sqrt((N / K) ** 2 + ((S / K) ** 2 - (N / K) ** 2) * b ** 2)
        gc = G1 + (G2 - G1) * b ** 2
        df = 2 * gc / (K * d0)
        lam = np.unique(np.concatenate([np.linspace(0, 1.2 * df, 4001), [d0, df]]))
        sep = np.column_stack([np.sqrt(b) * lam, np.sqrt(1 - b) * lam])
        traction, damage, _ = c.evaluate(interface_separation=sep, damage=np.zeros(len(lam)))
        work = np.trapezoid(traction[:, 0], sep[:, 0]) + np.trapezoid(traction[:, 1], sep[:, 1])
        assert work == pytest.approx(gc, rel=1e-9)
        assert np.max(np.hypot(*traction.T)) == pytest.approx(K * d0, rel=1e-12)
        assert damage[-1] == 1.0 and np.all(np.diff(damage) >= 0)


def test_consistent_tangent_matches_central_differences():
    c = law(cohesive_stiffness=1e14)
    params = law_parameters(c)
    rng = np.random.default_rng(0)
    worst = 0.0
    for _ in range(300):
        sep = rng.normal(size=(1, 2)) * rng.choice([1e-7, 5e-7, 2e-6, 8e-6])
        hist = np.array([rng.choice([0.0, 0.1, 0.5, 0.9])])
        _, d, tangent = c.evaluate(interface_separation=sep, damage=hist)
        lam = np.hypot(sep[0, 0], max(sep[0, 1], 0.0))
        b = sep[0, 0] ** 2 / lam ** 2
        k, n0, s0, nf, sf, eta = params
        d0 = np.sqrt(n0 ** 2 + (s0 ** 2 - n0 ** 2) * b ** eta)
        df = (n0 * nf + (s0 * sf - n0 * nf) * b ** eta) / d0
        trial = np.clip(df * (lam - d0) / (lam * (df - d0)), 0, 1) if lam > d0 else 0.0
        near = min(abs(lam - d0) / d0, abs(lam - df) / df, abs(trial - hist[0]) + (trial == 0 and hist[0] == 0),
                   abs(sep[0, 1]) / np.abs(sep).max())
        if near < 1e-6:
            continue
        h = 1e-7 * np.abs(sep).max()
        fd = np.zeros((2, 2))
        for j in range(2):
            e = np.zeros((1, 2))
            e[0, j] = h
            fd[:, j] = (c.evaluate(interface_separation=sep + e, damage=hist)[0]
                        - c.evaluate(interface_separation=sep - e, damage=hist)[0])[0] / (2 * h)
        worst = max(worst, np.abs(fd - tangent[0]).max() / k)
    assert worst <= 1e-6


def test_damage_does_not_heal_and_unloading_is_secant():
    c = law()
    lam1 = (N / K + 2 * G1 / N) / 2
    _, d1, _ = c.evaluate(interface_separation=[[0.0, lam1]], damage=[0.0])
    band = CONTACT_BAND * N / K                       # the C1 closing band of damaged points
    for opening in np.linspace(0.0, lam1, 10, endpoint=False)[1:]:      # openings beyond the band
        traction, d, _ = c.evaluate(interface_separation=[[0.0, opening]], damage=d1)
        assert d[0] == d1[0] and opening > band
        assert traction[0, 1] == pytest.approx((1 - d1[0]) * K * opening, rel=1e-12, abs=0.0)
    traction, _, tangent = c.evaluate(interface_separation=[[0.0, -1e-9]], damage=[1.0])
    assert traction[0, 1] == pytest.approx(-K * 1e-9) and tangent[0, 1, 1] == K   # contact keeps K
    traction, _, tangent = c.evaluate(interface_separation=[[0.0, 0.0]], damage=[1.0])
    assert traction[0, 1] == pytest.approx(-K * band / 4) and tangent[0, 1, 1] == pytest.approx(K / 2)


def test_law_refuses_inconsistent_data():
    with pytest.raises(ValueError, match="final separation"):
        law(cohesive_stiffness=1e6)
    with pytest.raises(ValueError, match="mixed_mode_exponent"):
        law(mixed_mode_exponent=0.5)
    with pytest.raises(TypeError, match="SI numbers only"):
        law(cohesive_normal_strength="30 MPa")
    with pytest.raises(ValueError, match="damage"):
        law().evaluate(interface_separation=[[0.0, 1e-6]], damage=[1.5])


# ------------------------------------------------------------------------------------------- the interface

def test_split_mesh_duplicates_the_shared_edges():
    base = two_arms(4e-3, 2)
    mesh, interface = split_mesh_at_interface(base, lower_region="lower", upper_region="upper")
    assert len(mesh.nodes) == len(base.nodes) + 5 and interface.lower_edges.shape == (4, 2)
    assert np.allclose(mesh.nodes[interface.lower_edges], mesh.nodes[interface.upper_edges])
    upper = mesh.triangles[mesh.regions == 1]
    assert not np.isin(interface.lower_edges, upper).any() and np.isin(interface.upper_edges, upper).all()
    top_end = mesh.boundary_edges["top_end"]
    assert np.isin(top_end, upper).all()                      # the upper arm's end edge moved to the copies
    with pytest.raises(ValueError, match="share no edge"):
        split_mesh_at_interface(Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges,
                                     np.where(base.regions == 1, 1, 0) * 0, ["lower", "upper"]),
                                lower_region="lower", upper_region="upper")
    with pytest.raises(ValueError, match="both sides"):
        CohesiveInterface2D(lower_edges=[[0, 1]], upper_edges=[[1, 2]])


def test_solver_refuses_bad_inputs():
    mesh, interface = split_mesh_at_interface(two_arms(4e-3, 2), lower_region="lower", upper_region="upper")
    base = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", interface=interface, cohesive_law=law(),
                prescribed_displacement=DCB_SUPPORT, load_pattern=DCB_PATTERN, control_pattern=DCB_PATTERN,
                control_displacement=[1e-7])
    with pytest.raises(ValueError, match="homogeneous"):
        solve_cohesive_zone_2d(mesh, **{**base, "prescribed_displacement": {("right", 0): 1e-6}})
    with pytest.raises(ValueError, match="unknown boundary edge tag"):
        solve_cohesive_zone_2d(mesh, **{**base, "load_pattern": {("nowhere", 1): 1.0}})
    with pytest.raises(ValueError, match="initial_damage"):
        solve_cohesive_zone_2d(mesh, **{**base, "initial_damage": np.ones(3)})
    with pytest.raises(TypeError, match="SI numbers only"):
        solve_cohesive_zone_2d(mesh, **{**base, "control_displacement": ["1 um"]})
    with pytest.raises(ValueError, match="plane"):
        solve_cohesive_zone_2d(mesh, **{**base, "plane": "axisymmetric"})


# ------------------------------------------------------------------------------------- structural checks

def slit_compliance(length, nt, a0):
    """f . u at P = 1 on the same mesh with a traction-free slit y = H, x < a0 (copies moved by 1e-9 H)."""
    m = two_arms(length, nt)
    p, t = m.nodes.copy(), m.triangles.copy()
    on = np.flatnonzero((np.abs(p[:, 1] - H) < 1e-12) & (p[:, 0] < a0 - 1e-12))
    copy = {int(n): len(p) + i for i, n in enumerate(on)}
    upper = m.regions == 1
    tu = t[upper]
    for n, c in copy.items():
        tu[tu == n] = c
    t[upper] = tu
    ut = t[upper]
    ue = {tuple(e) for e in np.sort(np.concatenate([ut[:, [0, 1]], ut[:, [1, 2]], ut[:, [2, 0]]]), axis=1).tolist()}
    edges = {}
    for tag, es in m.boundary_edges.items():
        edges[tag] = np.array([[copy.get(x, x), copy.get(y, y)] if tuple(sorted((copy.get(x, x), copy.get(y, y))))
                               in ue else [x, y] for x, y in es.tolist()])
    mesh = Mesh(np.vstack([p, p[on] + [0.0, 1e-9 * H]]), t, m.boundary, edges, m.regions, m.region_names)
    traction = {"top_end": (0.0, 1.0 / H), "bottom_end": (0.0, -1.0 / H)}
    r = solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", traction=traction,
                         prescribed_displacement={("right", 0): 0.0, ("right", 1): 0.0})
    u = np.asarray(r.displacement)

    def edge_mean(tag):          # the consistent nodal weights of a uniform traction: half an edge per end
        e = edges[tag]
        w = np.zeros(len(mesh.nodes))
        np.add.at(w, e.ravel(), 0.5)
        return w @ u[:, 1] / w.sum()

    return edge_mean("top_end") - edge_mean("bottom_end")


STRONG = dict(cohesive_stiffness=3600 * K, cohesive_normal_strength=60 * N, cohesive_shear_strength=60 * S)
UNSEEN = "nothing of the interface softens"


def told(solve):
    """What the solver warns of."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = solve()
    return result, [str(w.message) for w in caught]


def test_a_crack_that_elements_far_longer_than_its_zone_cannot_show_is_told():
    """A zone of about 7 um and elements of 1 mm: no load softens them. By fracture mechanics the crack grows from about 0.15 mm on.

    The rate the message gives is that of galerkin.elasticity on the same mesh with slits one element apart."""
    (_, _, r), messages = told(lambda: dcb([0.05e-3, 0.2e-3, 0.1e-3], nt=2, length=20e-3, cohesive=law(**STRONG)))
    assert not r.dissipated_energy_per_depth[-1] and not np.any((r.damage > 0) & (r.damage < 1))
    assert len(messages) == 1 and messages[0].startswith(UNSEEN + ", but at load step 1 (control_displacement 0.0002 m)")
    slits = [slit_compliance(20e-3, 2, a) for a in (10e-3, 11e-3)]
    expected = 0.5 * r.force_per_depth[1] ** 2 * (slits[1] - slits[0]) / 1e-3 / G1
    assert 1.2 < expected < 2.2
    assert float(re.search(r"release ([\d.]+) times", messages[0])[1]) == pytest.approx(expected, rel=0.05)


def test_a_second_crack_without_load_does_not_hide_the_first():
    """A crack inside the bond releases nothing. Averaged over the rows beside both, 1.6 times the toughness would read as less than 0.6."""
    ratios = []
    for second in ((0, 0), (15e-3, 18e-3)):
        mesh, interface = split_mesh_at_interface(two_arms(20e-3, 2), lower_region="lower", upper_region="upper")
        x = mesh.nodes[interface.lower_edges].mean(axis=1)[:, 0]
        cracks = ((x < 10e-3) | (x > second[0]) & (x < second[1])).astype(float)
        _, messages = told(lambda: solve_cohesive_zone_2d(
            mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", interface=interface, cohesive_law=law(**STRONG),
            prescribed_displacement=DCB_SUPPORT, load_pattern=DCB_PATTERN, control_pattern=DCB_PATTERN,
            control_displacement=[0.2e-3], initial_damage=cracks))
        ratios.append(float(re.search(r"release ([\d.]+) times", messages[0])[1]))
    assert ratios[1] == pytest.approx(ratios[0], rel=0.05)


def test_the_unseen_crack_is_silent_where_nothing_should_grow_or_something_softens():
    strong = law(**STRONG)
    assert told(lambda: dcb([0.1e-3], nt=2, length=20e-3, cohesive=strong))[1] == []                    # below the critical load
    assert told(lambda: dcb([1e-6], nt=2, length=20e-3, a0=0.0, cohesive=strong))[1] == []               # no crack
    assert not any(UNSEEN in m for m in told(lambda: dcb([0.05e-3, 0.2e-3], nt=2, length=20e-3))[1])      # it grows


def test_the_unseen_crack_is_judged_by_the_toughness_of_its_mode(monkeypatch):
    """Both arms pushed the same way: mode II, twice the toughness of mode I here. The diagonals of the triangles mix the modes a little."""
    from galerkin import _cohesive, cohesive_zone2d
    found = []
    monkeypatch.setattr(cohesive_zone2d, "warn_of_unseen_crack",
                        lambda *args, stacklevel: found.append(_cohesive.release_beyond_the_crack(*args)))
    mesh, interface = split_mesh_at_interface(two_arms(20e-3, 2), lower_region="lower", upper_region="upper")
    for sign, toughness in ((-1.0, G1), (1.0, G2)):
        pattern = {("top_end", 1): 1.0, ("bottom_end", 1): sign}
        solve_cohesive_zone_2d(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", interface=interface, cohesive_law=law(**STRONG),
                               prescribed_displacement=DCB_SUPPORT, load_pattern=pattern, control_pattern=pattern,
                               control_displacement=[0.1e-3], initial_damage=precrack(mesh, interface, 10e-3))
        assert found[-1][2] == pytest.approx(toughness, rel=0.05)


@pytest.mark.parametrize("scale", [1e-6, 1e3])
def test_the_unseen_crack_does_not_depend_on_the_size(scale):
    """Lengths and toughness times c, stiffness over c, the same strength: the same stresses and the same message."""
    def solve(c):
        m = two_arms(20e-3, 2)
        mesh, interface = split_mesh_at_interface(Mesh(m.nodes * c, m.triangles, m.boundary, m.boundary_edges, m.regions, m.region_names),
                                                  lower_region="lower", upper_region="upper")
        cohesive = law(cohesive_stiffness=3600 * K / c, cohesive_normal_strength=60 * N, cohesive_shear_strength=60 * S,
                       mode_i_fracture_energy=G1 * c, mode_ii_fracture_energy=G2 * c)
        return solve_cohesive_zone_2d(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", interface=interface, cohesive_law=cohesive,
                                      prescribed_displacement=DCB_SUPPORT, load_pattern=DCB_PATTERN, control_pattern=DCB_PATTERN,
                                      control_displacement=[0.2e-3 * c], initial_damage=precrack(mesh, interface, 10e-3 * c))
    plain = [re.sub(r"control_displacement \S+", "", told(lambda: solve(c))[1][0]) for c in (1.0, scale)]
    assert UNSEEN in plain[0] and plain[0] == plain[1]


UP = np.concatenate([[0.02e-3, 0.04e-3], np.arange(0.05e-3, 0.6e-3 + 1e-12, 0.01e-3)])
I1 = len(UP) - 1                         # the last loading step, delta1 = 0.6 mm, past the peak


@pytest.fixture(scope="module")
def dcb_run():
    """Load to delta1, unload to 0 and reload to delta1 in 10 steps each, then 5 more 10 um steps."""
    d1 = UP[-1]
    return dcb(np.concatenate([UP, np.linspace(d1, 0.0, 11)[1:], np.linspace(0.0, d1, 11)[1:],
                               d1 + np.arange(1, 6) * 1e-5]))


def test_dcb_initial_compliance_energy_balance_and_monotone_damage(dcb_run):
    mesh, interface, r = dcb_run
    assert isinstance(r, CohesiveZone2DResult)
    assert np.all(r.damage[0] == precrack(mesh, interface, 10e-3)[:, None])        # first step elastic
    # D1 (registered 0.5 %): the first step against the slit on the same mesh, loaded by the same uniform
    # end tractions
    c_slit = slit_compliance(30e-3, 4, 10e-3)
    assert r.load_point_displacement[0] / r.force_per_depth[0] == pytest.approx(c_slit, rel=5e-3)
    # the crack grew and the load fell past its peak; every step converged (some through dissipation control)
    assert r.delaminated_length[I1] > 10e-3 + 3e-3 and r.force_per_depth[I1] < 0.9 * r.force_per_depth.max()
    # I1: damage never decreases; E1 (registered 0.5 % of the final dissipation): W = U + D at every step
    assert np.all(np.diff(r.damage, axis=0) >= 0)
    defect = r.external_work_per_depth - r.strain_energy_per_depth - r.dissipated_energy_per_depth
    assert np.max(np.abs(defect)) <= 5e-3 * r.dissipated_energy_per_depth[-1]
    assert np.allclose(r.control_displacement, r.load_point_displacement, rtol=1e-12, atol=1e-15)


def test_unloading_keeps_damage_and_is_linear_through_the_origin(dcb_run):
    r = dcb_run[2]
    back = slice(I1, I1 + 21)                                            # unloading and reloading to delta1
    # I2 (amendment 1): bitwise until the step before delta1, rounding (1e-12) at the return to delta1
    assert all(np.array_equal(r.damage[j], r.damage[I1]) for j in range(I1, I1 + 20))
    assert np.max(np.abs(r.damage[I1 + 20] - r.damage[I1])) <= 1e-12
    k = r.force_per_depth[I1] / r.load_point_displacement[I1]
    delta = r.load_point_displacement[back]
    zero = np.abs(delta) <= 1e-9 * UP[-1]                                # the step at delta = 0
    assert zero.sum() == 1
    ratio = r.force_per_depth[back][~zero] / delta[~zero]
    assert np.max(np.abs(ratio / k - 1)) <= 1e-6                         # I3
    # at delta = 0 the closing band of the damaged faces (d K band/4 at zero gap) leaves a small force
    assert abs(r.force_per_depth[back][zero][0]) <= 2e-4 * r.force_per_depth.max()
    assert np.any(r.damage[-1] > r.damage[I1] + 1e-12)                  # I4: grows again past delta1


def enf(steps, length=100e-3, a0=30e-3, cohesive=None):
    """End-notched flexure, n_t = 4, span 100 mm, pre-crack 30 mm, under crack-mouth sliding control."""
    mesh, interface = split_mesh_at_interface(two_arms(length, 4), lower_region="lower", upper_region="upper")
    p = mesh.nodes
    left = int(np.flatnonzero((p[:, 0] == 0) & (p[:, 1] == 0))[0])
    right = int(np.flatnonzero((np.abs(p[:, 0] - length) < 1e-12) & (p[:, 1] == 0))[0])
    mouth = np.flatnonzero((p[:, 0] == 0) & (np.abs(p[:, 1] - H) < 1e-12))
    upper_nodes = np.unique(mesh.triangles[mesh.regions == 1])
    lower, upper = (int(n) for n in sorted(mouth, key=lambda n: n in upper_nodes))
    return solve_cohesive_zone_2d(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", interface=interface,
                                  cohesive_law=cohesive or law(), prescribed_displacement={(left, 1): 0.0, (right, 0): 0.0,
                                                                                           (right, 1): 0.0},
                                  load_pattern={("load_patch", 1): -1.0},
                                  control_pattern={(lower, 0): 1.0, (upper, 0): -1.0},
                                  control_displacement=steps, initial_damage=precrack(mesh, interface, a0))


def test_an_enf_does_not_answer_with_an_upper_arm_that_slides_freely():
    """In the last of these steps the module's first solver jumped to an interface that is all open: the upper arm then slides
    without resistance, any force balances, and it answered 3.1e4 N/m here and up to 3.2e5 later. The points that still hold make
    the force follow the sliding, whatever the steps."""
    weak = law(cohesive_stiffness=1e15, mode_i_fracture_energy=30.0, mode_ii_fracture_energy=60.0)
    coarse, fine = (enf(2.5e-6 * np.arange(1, 11 * n + 1) / n, length=20e-3, a0=6e-3, cohesive=weak) for n in (1, 2))
    assert np.all(coarse.damage.min(axis=1) < 1.0) and coarse.force_per_depth[-1] == pytest.approx(4.488e4, rel=1e-3)
    assert fine.force_per_depth[1::2] == pytest.approx(coarse.force_per_depth, rel=1e-6)


def test_enf_snap_back_is_followed_under_crack_mouth_sliding_control():
    csd_c = 1.1445e-4                                                    # LEFM, n_t = 4 (the registered table)
    steps = np.concatenate([0.8 * csd_c * np.arange(1, 6) / 5, csd_c * (0.8 + np.arange(1, 51) / 50)])
    r = enf(steps)
    j = int(np.argmax(r.force_per_depth))
    assert 0 < j < len(steps) - 1 and r.delaminated_length[-1] > 30e-3 + 2e-3
    assert np.all(np.diff(r.control_displacement) > 0)
    # the load-point deflection decreases after the peak while the crack-mouth sliding grows: the snap-back
    # (its size, registered N4, is judged in the study, docs/packages/galerkin/cohesive_zone2d.md)
    assert np.any(np.diff(r.load_point_displacement[j:]) < 0)
    process = (r.damage[-1] > 0) & (r.damage[-1] < 1)
    sep = r.interface_separation[process]
    assert np.mean(sep[:, 0] ** 2 / (sep[:, 0] ** 2 + np.maximum(sep[:, 1], 0) ** 2)) > 0.99   # mode II
    defect = r.external_work_per_depth - r.strain_energy_per_depth - r.dissipated_energy_per_depth
    assert np.max(np.abs(defect)) <= 5e-3 * r.dissipated_energy_per_depth[-1]   # E1


def test_work_balance_with_only_the_upper_arm_loaded():
    """The mode mixity of a point changes while its damage grows. External work minus strain and dissipated energy stays
    within E1's 0.5 % and falls with the load step; the mixity at the end of each substep alone leaves 2.8 and 1.4 %."""
    upper = {("top_end", 1): 1.0}
    left = []
    for count in (32, 64):                                                                      # 20 and 10 um steps
        mesh, interface = split_mesh_at_interface(two_arms(20e-3, 4), lower_region="lower", upper_region="upper")
        r = solve_cohesive_zone_2d(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", interface=interface,
                                   cohesive_law=law(), prescribed_displacement=DCB_SUPPORT, load_pattern=upper,
                                   control_pattern=DCB_PATTERN, control_displacement=0.64e-3 * np.arange(1, count + 1)
                                   / count, initial_damage=precrack(mesh, interface, 10e-3))
        assert r.delaminated_length[-1] >= 12e-3                                                # the crack grew
        defect = r.external_work_per_depth - r.strain_energy_per_depth - r.dissipated_energy_per_depth
        left.append(np.max(np.abs(defect)) / r.dissipated_energy_per_depth[-1])
    assert left[0] <= 5e-3 and left[1] < left[0]


def upper_arm(steps, nt=8, length=30e-3):
    """A DCB loaded and controlled at its upper arm only (mixed mode)."""
    upper = {("top_end", 1): 1.0}
    mesh, interface = split_mesh_at_interface(two_arms(length, nt), lower_region="lower", upper_region="upper")
    return solve_cohesive_zone_2d(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", interface=interface,
                                  cohesive_law=law(), prescribed_displacement=DCB_SUPPORT, load_pattern=upper,
                                  control_pattern=upper, control_displacement=steps,
                                  initial_damage=precrack(mesh, interface, 10e-3))


def test_dissipation_control_stays_on_the_loading_path():
    """The constraint of the dissipation control also holds near the origin. The solver once went there in the step to
    0.555 mm, on to a reversed load, and came back to the target with a crack 1.75 mm too long; at 0.56 mm the force was 16.6 % too low."""
    r = upper_arm(np.array([0.3, 0.5, 0.54, 0.545, 0.55, 0.555, 0.56]) * 1e-3)
    assert r.dissipation_control_substep_count.max() > 0
    # the run in 10 um steps, whose dissipation control never left the path
    assert r.force_per_depth[-1] == pytest.approx(13991.63, rel=1e-6)
    assert r.delaminated_length[-1] == pytest.approx(12.125e-3, rel=1e-12)


def test_a_dissipation_control_that_finds_no_path_ends_in_a_named_error(monkeypatch):
    monkeypatch.setattr("galerkin._cohesive.RELEASED_FRACTION", 1e9)           # no substep is ever accepted
    with pytest.raises(CohesiveConvergenceError, match="did not converge under displacement or dissipation control") as caught:
        dcb(UP)
    assert f"(control_displacement {float(UP[caught.value.step_index])!r} m)" in str(caught.value)       # no np.float64(...)
    assert re.search(r"[1-9][\d.]* % of the interface still holds", str(caught.value))


def test_a_step_too_large_for_the_work_integral_warns():
    with pytest.warns(RuntimeWarning, match=r"load step 1 .* smaller steps"):
        dcb([0.02e-3, 0.2e-3])


def test_a_first_step_that_damages_warns_only_when_it_is_large():
    """From the origin the trapezoidal work is the strain energy, so the balance misses all that step dissipates."""
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        r = dcb([0.05e-3])[2]
    left = r.external_work_per_depth[0] - r.strain_energy_per_depth[0] - r.dissipated_energy_per_depth[0]
    assert r.dissipated_energy_per_depth[0] > 0
    assert left == pytest.approx(-r.dissipated_energy_per_depth[0], rel=1e-6)
    assert abs(left) < 0.05 * r.external_work_per_depth[0]
    with pytest.warns(RuntimeWarning, match=r"load step 0 .* begin with a step that stays elastic"):
        dcb([0.2e-3])


@pytest.mark.parametrize("moved, warns", [(0.57, True), (0.051, True), (0.049, False), (0.005, False)])
def test_the_work_balance_warning_needs_a_share_of_the_work(moved, warns):
    """The second of three steps moves the balance by ``moved`` of the work so far, always over 10 % of the dissipated
    energy. 0.57 is what the solver's step off the loading path moved before it was corrected."""
    work, dissipated = np.array([1.0, 2.0, 3.0]), np.array([0.0, 0.02, 0.04])
    strain = work - dissipated - 2.0 * moved * np.array([0, 1, 1])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        warn_of_work_defect([1e-4, 2e-4, 3e-4], work, strain, dissipated, 2)
    assert [("load step 1 " in str(w.message), "elastic" in str(w.message)) for w in caught] == [(True, False)] * warns


@pytest.mark.parametrize("path", [[0.2, 0.3, 0.36], np.linspace(0.2, 0.5, 10)], ids=["short", "long"])
def test_a_longer_path_does_not_silence_the_warning(path):
    with pytest.warns(RuntimeWarning, match=r"load step 0 .* 100 % of the energy dissipated so far"):
        dcb(np.array(path) * 1e-3)


def test_a_step_that_once_jumped_to_another_branch_follows_the_path():
    """Both arms pulled the same way: until 2026-12-23 the step from 760 to 770 um ended on another equilibrium than smaller
    steps, with 20,055 N/m and a balanced energy."""
    load = {("top_end", 1): 0.7, ("bottom_end", 1): 0.3}
    ends = []
    for size in (10, 5):
        mesh, interface = split_mesh_at_interface(two_arms(30e-3, 2), lower_region="lower", upper_region="upper")
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            r = solve_cohesive_zone_2d(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", interface=interface,
                                       cohesive_law=law(), prescribed_displacement=DCB_SUPPORT, load_pattern=load,
                                       control_pattern=load, initial_damage=precrack(mesh, interface, 10e-3),
                                       control_displacement=np.arange(1, 770 // size + 1) * size * 1e-6)
        left = r.external_work_per_depth - r.strain_energy_per_depth - r.dissipated_energy_per_depth
        assert np.abs(left / r.external_work_per_depth).max() < 1e-3
        ends.append((r.force_per_depth[-1], r.delaminated_length[-1]))
    assert ends == [pytest.approx((35624.08, 10.5e-3), rel=1e-5)] * 2


def test_convergence_error_names_the_step():
    mesh, interface = split_mesh_at_interface(two_arms(6e-3, 2), lower_region="lower", upper_region="upper")
    with pytest.raises(CohesiveConvergenceError) as info:
        solve_cohesive_zone_2d(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", interface=interface,
                               cohesive_law=law(), prescribed_displacement=DCB_SUPPORT, load_pattern=DCB_PATTERN,
                               control_pattern=DCB_PATTERN, control_displacement=[1e-7, 1e-1], iteration_limit=1)
    assert info.value.step_index == 1


# ---------------------------------------------------------------------------------------- result surface

def test_result_fields_are_registry_or_structural_names(dcb_run):
    rules = api_scan.load_rules()
    registry = []
    for f in dataclasses.fields(CohesiveZone2DResult):
        structural = api_scan.structural_entry(f.name, CohesiveZone2DResult.__module__, rules)
        quantity = rules.registry.get(f.name)
        assert structural is not None or quantity is not None, f.name
        if structural is None:
            assert "result" in quantity[0], f.name
            registry.append(f.name)
            assert CohesiveZone2DResult.UNITS[f.name] == quantity[1], f.name
    assert set(CohesiveZone2DResult.UNITS) == set(registry) and CohesiveZone2DResult.BASIS == "planar"
    r = dcb_run[2]
    with pytest.raises(AttributeError, match="per metre of depth"):
        r.dissipated_energy
    for f in dataclasses.fields(r):
        value = getattr(r, f.name)
        if isinstance(value, np.ndarray):
            assert not value.flags.writeable, f.name


# ------------------------------------------------------------------- reload from a fully unloaded state

def _reload_defects(r, last_load, unload):
    """(damage unchanged through the cycle, largest secant deviation, |P(0)| / P_max, deviation at the return)."""
    cycle = slice(last_load, last_load + 2 * unload + 1)
    force, control = r.force_per_depth[cycle], r.control_displacement[cycle]
    at_zero = np.arange(2 * unload + 1) == unload
    same = all(np.array_equal(r.damage[j], r.damage[last_load]) for j in range(last_load, last_load + 2 * unload))
    secant = np.max(np.abs(force[~at_zero] / control[~at_zero] * control[0] / force[0] - 1))
    return same, secant, abs(force[unload]) / r.force_per_depth.max(), abs(force[-1] / force[0] - 1)


def test_dcb_reload_from_zero_with_a_long_crack():
    """The registered unloading run's failure on a small mesh: at delta = 0 the damaged faces lie inside the closing
    band, and plain Newton cycles at the first reload step whatever its size."""
    up = np.concatenate([UP, 0.6e-3 + 1e-5 * np.arange(1, 31)])
    _, _, r = dcb(np.concatenate([up, up[-1] * np.array([0.5, 0.0, 0.05, 1.0, 0.0, 1.0])]))
    same, secant, at_zero, back = _reload_defects(r, len(up) - 1, 2)
    assert same and secant <= 1e-6 and back <= 1e-6
    assert at_zero <= 2e-4                                      # the closing band's force, as above
    # and back to the old maximum in one step from zero, where rounding alone would add damage
    for j in (len(up) + 3, len(up) + 5):
        assert np.max(np.abs(r.damage[j] - r.damage[len(up) - 1])) <= 1e-12
    assert abs(r.force_per_depth[-1] / r.force_per_depth[len(up) - 1] - 1) <= 1e-6


def test_enf_reload_from_zero_under_crack_mouth_control():
    """Mode II, load and control patterns differ, so the line search must subtract the work of the load."""
    csd_c = 1.1445e-4
    up = np.concatenate([0.8 * csd_c * np.arange(1, 6) / 5, csd_c * (0.8 + np.arange(1, 36) / 50)])
    r = enf(np.concatenate([up, up[-1] * np.array([0.5, 0.0, 0.1, 1.0, 0.0, 1.05])]))
    assert np.argmax(r.force_per_depth) < len(up) - 1
    same, secant, at_zero, back = _reload_defects(r, len(up) - 1, 2)
    assert same and secant <= 1e-6 and back <= 1e-6 and at_zero <= 1e-6
    # in one step from zero to 5 % past the old maximum: the crack reopens, then the damage grows
    assert r.control_displacement[-1] > up[-1]
    assert np.all(r.damage[-1] >= r.damage[-2]) and np.max(r.damage[-1] - r.damage[-2]) > 1e-3
    assert r.dissipated_energy_per_depth[-1] > r.dissipated_energy_per_depth[-2]


def coarse_loads(steps, length, strength, toughness, both, nt=1, mode_ii=None):
    """Loads of a DCB (both arm ends, or the upper one, loaded) with elements of 1 or 2 mm and one to three of them across the zone."""
    mesh, interface = split_mesh_at_interface(two_arms(length, nt), lower_region="lower", upper_region="upper")
    stiffness, shear, toughness_ii, exponent = mode_ii or (1e15, strength, 2 * toughness, None)
    cohesive = CohesiveLaw2D(cohesive_stiffness=stiffness, cohesive_normal_strength=strength, cohesive_shear_strength=shear,
                             mode_i_fracture_energy=toughness, mode_ii_fracture_energy=toughness_ii,
                             **({} if exponent is None else {"mixed_mode_exponent": exponent}))
    return solve_cohesive_zone_2d(
        mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", interface=interface, cohesive_law=cohesive,
        prescribed_displacement=DCB_SUPPORT, load_pattern=DCB_PATTERN if both else {("top_end", 1): 1.0},
        control_pattern=DCB_PATTERN, control_displacement=steps, initial_damage=precrack(mesh, interface, 4e-3)).force_per_depth


ROUNDED = (20e-3, 59.4254e6, 215.177, False, 2, (1.57146988e14, 63.072e6, 533.081, 1.05594))


@pytest.mark.filterwarnings("ignore:load step:RuntimeWarning")
@pytest.mark.parametrize("end, count, model, load", [
    (277e-6, 1, (14e-3, 66.2e6, 96.0, True), 38378.2092),                       # 34,269 N/m before
    (192e-6, 1, (14e-3, 88.6e6, 285.0, False), 53502.6123),                     # 47,507
    (159e-6, 1, (10e-3, 75.1e6, 203.0, True), 60865.3853),                      # 50,780
    (523e-6 / 12, 1, (10e-3, 71.7e6, 229.0, False), 59707.6544),                # stopped before the last separation
    # exactly 2 elements across the zone: 34,899
    (208.574e-6 / 6, 1, (20e-3, 65.689e6, 154.229, False, 1, (3.55693e14, 101.001e6, 179.867, 1.8599)), 47323.4056),
    # the defect of the work hid the energy a snap-back released: 13,373
    (247.44219e-6 * 2 / 3, 8, (20e-3, 47.0066e6, 155.034, False, 2, (2.4861577e14, 50.9461e6, 236.747, 2.33975)), 14078.9991),
    # an equilibrium on the returning part of a snap-back: 37,400
    (300.5726e-6 / 3, 2, (20e-3, 80.5641e6, 347.965, False, 2, (7.1518244e14, 127.3168e6, 448.86, 1.34688)), 38616.6125),
    (337.74394e-6 / 2, 2, ROUNDED, 22336.3879),                                 # 19,680
    (337.74394e-6 / 3, 4, ROUNDED, 25572.2515)])                                # the last increment of a step is a rounding error
def test_on_a_coarse_interface_the_load_is_on_the_path(end, count, model, load):
    """The loads are those of the same model in 48 steps; the comments give what the solver returned before."""
    assert coarse_loads(np.linspace(0, end, count + 1)[1:], *model)[-1] == pytest.approx(load, rel=1e-6)


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore:load step:RuntimeWarning")
def test_a_dissipation_controlled_substep_does_not_pass_over_the_target():
    """One and 24 load steps lead to one load: 14,375 N/m instead of 16,224 in one step, with a rule left out."""
    model = (20e-3, 59.0824e6, 245.299, False, 2, (1.8419058e15, 93.2286e6, 334.353, 1.26004))
    once, often = (coarse_loads(np.linspace(0, 319.74284e-6, count + 1)[1:], *model)[-1] for count in (1, 24))
    assert once == pytest.approx(often, rel=1e-6)
