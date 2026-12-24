# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.cohesive_zone3d: the mixed-mode law, single elements and small double cantilever beams (DCB).

The law without a mesh, a patch test on an oblique interface, separation of a pair of elements in pure and mixed
mode against the closed-form toughness, and small DCB runs: damage never heals, unloading is linear, the answer
does not depend on the units, the orientation or the numbering. The DCB and ENF studies against independent
fracture mechanics are in docs/packages/galerkin/cohesive_zone3d.md. Tolerances are the pre-registered ones.
"""
import warnings

import numpy as np
import pytest

from galerkin._cohesive import (elements_across_the_zone, softened_fraction, warn_of_coarse_interface,
                                warn_of_work_defect)
from galerkin.cohesive_zone2d import CohesiveLaw2D
from galerkin.cohesive_zone3d import (CohesiveConvergenceError, CohesiveLaw3D, CohesiveZone3DResult,
                                      solve_cohesive_zone_3d, split_mesh_at_interface)
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

E, NU = 70e9, 0.3
G1, G2 = 300.0, 600.0
N = 30e6
S = N * np.sqrt(G2 / G1)
K = 1e16
LAW = dict(cohesive_stiffness=K, cohesive_normal_strength=N, cohesive_shear_strength=S,
           mode_i_fracture_energy=G1, mode_ii_fracture_energy=G2, mixed_mode_exponent=2.0)


def two_bodies(xs, ys, zs, move=lambda p: p):
    """The box mesh on the grid (xs, ys, zs), zs[0] = 0, and its mirror image below z = 0, with separate nodes.

    Tags are box_mesh's x0 ... z1 with "up_" and "lo_"; the interface is lo_z0 | up_z0. ``move`` maps the nodes."""
    box = box_mesh(1, 1, 1, len(xs) - 1, len(ys) - 1, len(zs) - 1)
    index = np.rint(box.nodes * [len(xs) - 1, len(ys) - 1, len(zs) - 1]).astype(int)
    up = np.column_stack([np.asarray(axis, dtype=float)[index[:, c]] for c, axis in enumerate((xs, ys, zs))])
    count = len(up)
    faces = {}
    for tag, f in box.tagged_faces.items():
        faces["up_" + tag], faces["lo_" + tag] = f, f[:, [1, 0, 2]] + count
    mesh = Mesh3D(move(np.vstack([up, up * [1, 1, -1]])), np.vstack([box.tets, box.tets[:, [1, 0, 2, 3]] + count]),
                  {tag: np.unique(f) for tag, f in faces.items()}, regions=np.repeat([0, 1], len(box.tets)),
                  region_names=["upper", "lower"], tagged_faces=faces)
    return QuadraticMesh3D.from_mesh(mesh)


PAIR = ("lo_z0", "up_z0")


# ------------------------------------------------------------------------------------------------ the law

def test_mixed_mode_area_is_the_bk_toughness_and_the_peak_is_k_delta0():            # M1
    law = CohesiveLaw3D(**LAW)
    for b in (0.0, 0.25, 0.5, 0.75, 1.0):
        gc = G1 + (G2 - G1) * b ** 2
        d0 = np.sqrt((N / K) ** 2 + ((S / K) ** 2 - (N / K) ** 2) * b ** 2)
        df = 2 * gc / (K * d0)
        lam = np.unique(np.concatenate([np.linspace(0, 1.2 * df, 4001), [d0, df]]))
        sep = lam[:, None] * [np.sqrt(b) * 0.6, np.sqrt(b) * 0.8, np.sqrt(1 - b)]
        traction, damage, _ = law.evaluate(interface_separation=sep, damage=np.zeros(len(lam)))
        assert sum(np.trapezoid(traction[:, c], sep[:, c]) for c in range(3)) == pytest.approx(gc, rel=1e-9)
        assert np.max(np.linalg.norm(traction, axis=1)) == pytest.approx(K * d0, rel=1e-12)
        assert damage[-1] == 1.0 and np.all(np.diff(damage) >= 0)


def test_consistent_tangent_matches_central_differences():                          # M2
    law = CohesiveLaw3D(**LAW)
    rng = np.random.default_rng(0)
    # 2000 states, less those within 1e-6 (relative) of a kink of the law, where it has no derivative
    sep = rng.normal(size=(2000, 3)) * rng.choice([3e-9, 1e-8, 1e-6, 1e-5], size=(2000, 1))
    hist = rng.choice([0.0, 0.1, 0.5, 0.9], size=2000)
    _, damage, tangent = law.evaluate(interface_separation=sep, damage=hist)
    lam = np.sqrt(sep[:, 0] ** 2 + sep[:, 1] ** 2 + np.maximum(sep[:, 2], 0) ** 2)
    be = ((sep[:, 0] ** 2 + sep[:, 1] ** 2) / lam ** 2) ** 2
    d0 = np.sqrt((N / K) ** 2 + ((S / K) ** 2 - (N / K) ** 2) * be)
    df = 2 * (G1 + (G2 - G1) * be) / (K * d0)
    trial = np.clip(df * (lam - d0) / (lam * (df - d0)), 0, 1)
    smooth = ((np.abs(lam / d0 - 1) > 1e-6) & (np.abs(lam / df - 1) > 1e-6) & (np.abs(trial - hist) > 1e-6)
              | (trial == 0) & (hist == 0) & (np.abs(lam / d0 - 1) > 1e-6))
    smooth &= np.abs(sep[:, 2]) > 1e-6 * np.abs(sep).max(axis=1)
    for band in (-0.01 * N / K, 0.01 * N / K):
        smooth &= np.abs(sep[:, 2] - band) > 1e-6 * np.abs(sep).max(axis=1)
    assert smooth.sum() > 1900 and np.sum(damage[smooth] > hist[smooth]) > 300
    step = 1e-7 * np.abs(sep).max(axis=1)
    worst = 0.0
    for c in range(3):
        shift = step[:, None] * np.eye(3)[c]
        high, low = (law.evaluate(interface_separation=sep + s * shift, damage=hist)[0] for s in (1, -1))
        worst = max(worst, np.max(np.abs((high - low) / (2 * step[:, None]) - tangent[:, :, c])[smooth]))
    assert worst <= 1e-6 * K


def test_the_law_does_not_depend_on_the_tangent_axes_and_reduces_to_2d():           # M3
    law, plane = CohesiveLaw3D(**LAW), CohesiveLaw2D(**LAW)
    rng = np.random.default_rng(1)
    sep = rng.normal(size=(500, 3)) * rng.choice([3e-9, 1e-8, 1e-6, 1e-5], size=(500, 1))
    hist = rng.choice([0.0, 0.3, 0.9, 1.0], size=500)
    traction, damage, tangent = law.evaluate(interface_separation=sep, damage=hist)
    c, s = np.cos(0.7), np.sin(0.7)
    turn = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    turned = law.evaluate(interface_separation=sep @ turn.T, damage=hist)
    size = np.maximum(np.linalg.norm(traction, axis=1), 1e-300)
    assert np.max(np.abs(turned[0] - traction @ turn.T) / size[:, None]) <= 1e-12 * K * 1e-5 / size.min() + 1e-12
    assert np.max(np.abs(turned[1] - damage)) <= 1e-12
    assert np.max(np.abs(turned[2] - turn @ tangent @ turn.T)) <= 1e-12 * np.max(np.abs(tangent))
    sep[:, 1] = 0.0
    traction, damage, tangent = law.evaluate(interface_separation=sep, damage=hist)
    flat = plane.evaluate(interface_separation=sep[:, [0, 2]], damage=hist)
    assert np.allclose(traction[:, [0, 2]], flat[0], rtol=1e-12, atol=0) and np.all(traction[:, 1] == 0)
    assert np.allclose(damage, flat[1], rtol=1e-12, atol=0)
    assert np.max(np.abs(tangent[:, [0, 2]][:, :, [0, 2]] - flat[2])) <= 1e-12 * K


def test_damage_does_not_heal_and_unloading_is_secant():                            # M4
    law = CohesiveLaw3D(**LAW)
    top = 0.5 * (N / K + 2 * G1 / N)
    _, damage, _ = law.evaluate(interface_separation=[[0, 0, top]], damage=[0.0])
    sep = np.linspace(0.05, 0.99, 10)[:, None] * [0, 0, top]
    traction, after, _ = law.evaluate(interface_separation=sep, damage=np.full(10, damage[0]))
    assert np.array_equal(after, np.full(10, damage[0]))
    assert np.allclose(traction[:, 2], (1 - damage[0]) * K * sep[:, 2], rtol=1e-12, atol=0)
    closed = law.evaluate(interface_separation=[[0, 0, -1e-8]], damage=[1.0])[0]
    assert closed[0, 2] == pytest.approx(-K * 1e-8, rel=1e-12)                      # contact with the full stiffness


def test_law_refuses_inconsistent_data():
    with pytest.raises(ValueError, match="mode I"):
        CohesiveLaw3D(**{**LAW, "mode_i_fracture_energy": 1e-3})
    with pytest.raises(ValueError, match="mixed_mode_exponent"):
        CohesiveLaw3D(**{**LAW, "mixed_mode_exponent": 0.5})
    with pytest.raises(TypeError):
        CohesiveLaw3D(**{**LAW, "cohesive_stiffness": "1e16"})
    with pytest.raises(ValueError, match="damage"):
        CohesiveLaw3D(**LAW).evaluate(interface_separation=[[0, 0, 1e-9]], damage=[1.5])


# ---------------------------------------------------------------------------------------- single elements

def test_uniform_traction_on_an_oblique_interface():                                # P1
    """Uniaxial stress sigma through a tilted interface: the separation is sigma n_z / K along z everywhere."""
    def tilt(p):
        x, y, z = p.T
        plane = 0.2 * x + 0.1 * y
        return np.column_stack([x, y, plane + z * (1 - np.sign(z) * plane)])
    mesh = two_bodies(np.linspace(0, 1, 3), np.linspace(0, 1, 3), [0, 1.0], tilt)
    p = mesh.nodes

    def node(x, y):
        return int(np.flatnonzero(np.all(np.abs(p - [x, y, -1]) < 1e-12, axis=1))[0])
    supports = {(node(0, 0), c): 0.0 for c in range(3)}
    supports |= {(node(1, 0), 1): 0.0, (node(1, 0), 2): 0.0, (node(0, 1), 2): 0.0}
    law = CohesiveLaw3D(**{**LAW, "cohesive_stiffness": 1e11, "mode_i_fracture_energy": 3e4,
                           "mode_ii_fracture_energy": 6e4})
    pull = {("up_z1", 2): 1.0, ("lo_z1", 2): -1.0}
    r = solve_cohesive_zone_3d(mesh, youngs_modulus=E, poisson_ratio=NU,
                               cohesive_interface=PAIR, cohesive_law=law, prescribed_displacement=supports,
                               load_pattern=pull, control_pattern=pull, control_displacement=[1e-5])
    assert r.damage.max() == 0
    normal = r.interface_axes[:, 2]
    assert np.allclose(normal, np.array([-0.2, -0.1, 1]) / np.sqrt(1.05), rtol=1e-12)
    sigma = r.force[0]                                                              # over an area of 1 m^2
    jump = np.einsum("epi,eij->epj", r.interface_separation, r.interface_axes)
    exact = sigma * normal[:, None, 2:] * [0, 0, 1] / 1e11
    assert np.max(np.abs(jump - exact)) <= 1e-8 * np.abs(exact).max()


def pull_apart(direction, steps):
    """A stiff upper body leaves a fixed lower one along ``direction`` (sliding 1, sliding 2, opening).

    The bodies are turned so that the direction is z, and the upper one may only move along z: it cannot rotate,
    so the separation stays proportional and uniform. A layer of 1 Pa, held at its top, keeps it from floating
    once it is separated."""
    direction = np.asarray(direction, dtype=float)
    side = np.cross(direction, [0, 0, 1.0]) if abs(direction[2]) < 0.9 else np.array([1.0, 0, 0])
    side /= np.linalg.norm(side)
    turn = np.stack([side, np.cross(direction, side), direction])
    linear = two_bodies([0, 1e-3], [0, 1e-3], [0, 1e-3, 2e-3], lambda p: p @ turn.T).linear_mesh
    height = (linear.nodes[linear.tets].mean(axis=1) @ turn)[:, 2]
    mesh = QuadraticMesh3D.from_mesh(Mesh3D(
        linear.nodes.copy(), linear.tets.copy(), {k: v.copy() for k, v in linear.boundary.items()},
        regions=np.where(height > 1e-3, 1, 0),
        region_names=["stiff", "soft"], tagged_faces={k: v.copy() for k, v in linear.tagged_faces.items()}))
    lower = np.unique(mesh.tets[height < 0])
    held = {(int(n), c): 0.0 for n in lower for c in range(3)}
    held |= {(int(n), c): 0.0 for n in np.setdiff1d(np.arange(mesh.num_nodes), lower) for c in range(2)}
    held |= {("up_z1", c): 0.0 for c in range(3)}
    pattern = {("up_z0", 2): 1.0}
    return solve_cohesive_zone_3d(mesh, youngs_modulus={"stiff": E, "soft": 1.0}, poisson_ratio=0.0,
                                  cohesive_interface=PAIR, cohesive_law=CohesiveLaw3D(**LAW),
                                  prescribed_displacement=held, load_pattern=pattern, control_pattern=pattern,
                                  control_displacement=steps)


@pytest.mark.parametrize("direction, b", [((0, 0, 1), 0.0), ((1, 0, 0), 1.0), ((0, 1, 0), 1.0), ((0.6, 0.8, 0), 1.0),
                                          ((np.sqrt(0.5), 0, np.sqrt(0.5)), 0.5)])
@pytest.mark.filterwarnings("ignore:load step 0")                                  # one step: its work is not integrated
def test_a_separated_element_has_dissipated_its_toughness(direction, b):            # P2 and P3
    gc = G1 + (G2 - G1) * b ** 2
    onset = np.sqrt(N ** 2 + (S ** 2 - N ** 2) * b ** 2) / K
    final = 2 * gc / (K * onset)
    for steps in (np.r_[0.5 * onset, np.linspace(onset, 1.1 * final, 12)], [1.1 * final]):
        r = pull_apart(direction, steps)
        assert np.all(r.damage[-1] == 1.0)
        assert r.dissipated_energy[-1] == pytest.approx(gc * 1e-6, rel=1e-6)
        assert r.delaminated_area[-1] == pytest.approx(1e-6, rel=1e-12) and r.process_zone_area[-1] == 0


def pull_two_blocks(steps, held=(), damage=None, on_step=None):
    """Two 1 mm cubes, the lower one fixed at its far face; the upper one is moved along z by its far face."""
    mesh = two_bodies(*[[0, 0.5e-3, 1e-3]] * 2, [0, 1e-3])
    given = [mesh.nodes.copy(), mesh.tets.copy(), *(f.copy() for f in mesh.tagged_faces.values())]
    pattern = {("up_z1", 2): 1.0}
    try:
        return solve_cohesive_zone_3d(
            mesh, youngs_modulus=E, poisson_ratio=0.0, cohesive_interface=PAIR, cohesive_law=CohesiveLaw3D(**LAW),
            prescribed_displacement={**{("lo_z1", c): 0.0 for c in range(3)}, **{(tag, c): 0.0 for tag, c in held}},
            load_pattern=pattern, control_pattern=pattern, control_displacement=steps, on_step=on_step,
            initial_damage=None if damage is None else np.full(len(mesh.tagged_faces["lo_z0"]), damage))
    finally:                                                                        # the solve leaves its inputs as they were
        assert all(map(np.array_equal, given, [mesh.nodes, mesh.tets, *mesh.tagged_faces.values()]))


def test_the_path_ends_where_a_part_that_nothing_holds_comes_off():
    """The interface opens fully at 2 G_Ic / N = 20 um. Past it the upper cube has no position of its own."""
    steps = np.arange(1, 31) * 1e-6
    sides = [("up_x0", 0), ("up_y0", 1)]                                            # guided, it cannot turn
    with pytest.raises(CohesiveConvergenceError, match="separates a part of the body that no support holds") as caught:
        pull_two_blocks(steps, sides)
    error = caught.value
    assert error.separated and steps[error.step_index - 1] < 20e-6 <= steps[error.step_index] + 1e-12
    assert "np.float64" not in str(error) and f"control_displacement {float(steps[error.step_index])!r} m" in str(error)
    assert len(error.partial.force) == error.step_index and np.all(error.partial.damage < 1)
    before = pull_two_blocks(steps[:error.step_index], sides)
    for name in ("force", "damage", "displacement"):
        assert np.array_equal(getattr(before, name), getattr(error.partial, name))
    assert np.abs(before.displacement).max() < 25e-6
    with pytest.raises(CohesiveConvergenceError, match="separates"):                # free to turn as well
        pull_two_blocks(steps)


@pytest.mark.parametrize("short", [0.0, 1e-15, 1e-12, 1e-9, 1e-7])
def test_a_point_with_next_to_no_strength_left_holds_nothing(short):
    """A step that ends within rounding of the separation (20 um), or short of it by less than 1e-6, separates the part.

    Whether the damage of its points ends at 1 or just below depends on the order of the additions."""
    with pytest.raises(CohesiveConvergenceError, match="separates") as caught:
        pull_two_blocks([5e-6, 19e-6, 20e-6 * (1 - short), 21e-6], [("up_x0", 0), ("up_y0", 1)])
    assert caught.value.separated and caught.value.step_index == 2


def test_on_step_reports_each_converged_step_and_changes_nothing():
    steps, sides = np.array([2, 6, 12, 5, 14]) * 1e-6, [("up_x0", 0), ("up_y0", 1)]
    plain, calls = pull_two_blocks(steps, sides), []
    told = pull_two_blocks(steps, sides, on_step=lambda *a: calls.append(a) or "ignored")
    assert calls == [(k, 5) for k in range(1, 6)]
    names = ("force", "damage", "displacement", "external_work", "dissipated_energy", "strain_energy")
    assert all(np.array_equal(getattr(plain, n), getattr(told, n)) for n in names)

    class Cancelled(Exception):
        pass

    for error in (Cancelled("stop"), CohesiveConvergenceError("the caller's own", 0)):
        def cancel(done, count):
            if done == 3:
                raise error
        with pytest.raises(type(error)) as caught:
            pull_two_blocks(steps, sides, on_step=cancel)
        assert caught.value is error and getattr(error, "partial", None) is None
        again = pull_two_blocks(steps, sides)
        assert all(np.array_equal(getattr(plain, n), getattr(again, n)) for n in names)
    # a step that does not converge is not reported
    calls.clear()
    with pytest.raises(CohesiveConvergenceError):
        pull_two_blocks([10e-6, 30e-6], sides, on_step=lambda *a: calls.append(a))
    assert calls == [(1, 2)]
    with pytest.raises(TypeError, match="on_step"):
        pull_two_blocks(steps, sides, on_step=1)


def test_a_separated_part_may_rest_on_the_other_one():
    """Fully cracked and guided sideways, the upper cube is pressed down: contact holds it. Lifted, nothing does."""
    sides = [("up_x0", 0), ("up_y0", 1)]
    pressed = pull_two_blocks([-1e-6, -2e-6], sides, damage=1.0)
    assert pressed.force[1] == pytest.approx(2 * pressed.force[0], rel=1e-2) and pressed.force[0] < -10
    with pytest.raises(CohesiveConvergenceError, match="separates") as caught:
        pull_two_blocks([-1e-6, 1e-6], sides, damage=1.0)
    assert caught.value.separated and caught.value.step_index == 1
    for steps, held in (([1e-6], sides), ([1e-6], []), ([-1e-6], [])):    # lifted at once; pressed, but free to slide
        with pytest.raises(CohesiveConvergenceError, match="separates") as caught:
            pull_two_blocks(steps, held, damage=1.0)
        assert caught.value.separated and caught.value.step_index == 0


# ------------------------------------------------------------------------------------------- a small DCB

STEPS = np.r_[0.1, 0.2, np.arange(0.24, 0.401, 0.02), 0.2, 0.0, 0.2, 0.4, 0.42] * 1e-3
TOP = 10                                                                            # the last step at 0.4 mm


def small_dcb(length=1.0, force=1.0, turn=np.eye(3), steps=STEPS, tilt=0.0, **options):
    """A 14 mm DCB, 4 mm wide, arms 1.5 mm, pre-crack 6 mm, one arm-end force tilted along the width by ``tilt``
    (mixed mode); every length times ``length``, every force times ``force``, the body turned by ``turn``."""
    mesh = two_bodies(np.r_[0, 3, np.arange(5, 11), 14] * 1e-3 * length, np.linspace(0, 4e-3, 3) * length,
                      np.array([0, 1.5e-3]) * length, lambda p: p @ turn.T)
    row = mesh.tagged_faces["lo_z0"][:, :3]
    pre = ((mesh.nodes[row].mean(axis=1) @ turn)[:, 0] < 6e-3 * length).astype(float)

    def pattern(tag, vector):
        return {(tag, c): float(w) for c, w in enumerate(turn @ vector) if w}
    ends = pattern("up_x0", [0, tilt, 1.0]) | pattern("lo_x0", [0, 0, -1.0])
    law = CohesiveLaw3D(cohesive_stiffness=K * force / length, cohesive_normal_strength=N * force,
                        cohesive_shear_strength=S * force, mode_i_fracture_energy=G1 * force * length,
                        mode_ii_fracture_energy=G2 * force * length)
    return solve_cohesive_zone_3d(
        mesh, youngs_modulus=E * force, poisson_ratio=NU, cohesive_interface=PAIR, cohesive_law=law,
        prescribed_displacement={(tag, c): 0.0 for tag in ("up_x1", "lo_x1") for c in range(3)},
        load_pattern=ends, control_pattern=ends, control_displacement=np.asarray(steps) * length,
        initial_damage=pre, **options)


#: on this coarse mesh the drop of the force in the 0.02 mm step to 0.36 mm moves the work balance by 10 %
DROP = "ignore:load step 8"
#: from an opening of 0.4 mm on the front of the small DCB reaches the 4 mm elements of its clamped end
COARSE = "ignore:.*interface elements across the zone"


@pytest.fixture(scope="module")
def run():
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "load step 8", RuntimeWarning)
        return small_dcb()


@pytest.mark.filterwarnings("ignore:load step 0")
@pytest.mark.filterwarnings(COARSE)
def test_damage_is_irreversible_and_unloading_is_linear(run):                               # I1-I5 on the small mesh
    r = run
    assert isinstance(r, CohesiveZone3DResult) and r.UNITS["force"] == "N"
    assert r.delaminated_area[TOP] > 4e-3 * (6e-3 + 1e-3) and r.force[TOP] < 0.95 * r.force.max()
    assert np.all(np.diff(r.damage, axis=0) >= 0)
    assert np.array_equal(r.damage[TOP], r.damage[TOP + 2]) and np.max(r.damage[TOP + 4] - r.damage[TOP]) <= 1e-12
    secant = r.force[TOP] / r.control_displacement[TOP]
    for j in (TOP + 1, TOP + 3, TOP + 4):
        assert r.force[j] == pytest.approx(secant * r.control_displacement[j], rel=1e-6)
    assert abs(r.force[TOP + 2]) <= 5e-4 * r.force.max()                            # the closing band's force
    assert np.any(r.damage[-1] > r.damage[TOP] + 1e-3)
    straight = small_dcb(steps=np.r_[0.4, 0.42] * 1e-3)                             # one step, never unloaded
    assert np.allclose(straight.force, r.force[[TOP, -1]], rtol=1e-6)
    assert np.allclose(r.load_point_displacement, r.control_displacement, rtol=1e-12)


@pytest.mark.filterwarnings(DROP)
@pytest.mark.parametrize("length, force", [(1e-9 / 14e-3, 1.0), (1e-6 / 14e-3, 1.0), (1 / 14e-3, 1.0),
                                           (1e3 / 14e-3, 1.0), (1.0, 1e-9), (1.0, 1e3)])
def test_the_answer_does_not_depend_on_the_units(run, length, force):               # U: specimens of 1e-9 to 1e3 m
    r = small_dcb(length, force)
    peak = run.force.max()
    assert np.max(np.abs(r.force / (force * length ** 2) - run.force)) <= 1e-6 * peak
    assert np.max(np.abs(r.damage - run.damage)) <= 1e-6
    assert np.allclose(r.dissipated_energy / (force * length ** 3), run.dissipated_energy, rtol=1e-6)


def test_the_answer_does_not_depend_on_the_orientation():                           # M5
    steps = np.r_[0.2, 0.3, 0.36] * 1e-3
    reference = small_dcb(steps=steps, tilt=2.0)
    sliding = np.abs(reference.interface_separation[..., :2]).max()
    assert reference.damage[-1].max() == 1.0 and sliding > 0.05 * reference.interface_separation[..., 2].max()
    about_the_normal = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1.0]])
    cyclic = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0.0]])
    for turn in (about_the_normal, cyclic):
        r = small_dcb(steps=steps, tilt=2.0, turn=turn)
        assert np.allclose(r.force, reference.force, rtol=1e-7)
        assert np.allclose(r.dissipated_energy, reference.dissipated_energy, rtol=1e-7)


# ------------------------------------------------------------------------------------------------ inputs

def test_solver_refuses_bad_inputs():
    mesh = two_bodies([0, 1.0], [0, 1.0], [0, 1.0])
    good = dict(youngs_modulus=E, poisson_ratio=NU, cohesive_interface=PAIR, cohesive_law=CohesiveLaw3D(**LAW),
                prescribed_displacement={("lo_z1", c): 0.0 for c in range(3)}, load_pattern={("up_z1", 2): 1.0},
                control_pattern={("up_z1", 2): 1.0}, control_displacement=[1e-9])
    assert solve_cohesive_zone_3d(mesh, **good).force[0] > 0
    for error, match, change in (
            (ValueError, "homogeneous", {"prescribed_displacement": {("lo_z1", 0): 1e-6}}),
            (ValueError, "face tag", {"load_pattern": {("nowhere", 2): 1.0}}),
            (ValueError, "component", {"control_pattern": {("up_z1", 3): 1.0}}),
            (ValueError, "supported", {"load_pattern": {("lo_z1", 2): 1.0}}),
            (ValueError, "matching", {"cohesive_interface": ("lo_z0", "up_z1")}),
            (ValueError, "pair", {"cohesive_interface": "lo_z0"}),
            (ValueError, "per interface element", {"initial_damage": [0.0]}),
            (ValueError, "nonempty", {"control_displacement": []}),
            (TypeError, "CohesiveLaw3D", {"cohesive_law": CohesiveLaw2D(**LAW)}),
            (ValueError, "iteration_limit", {"iteration_limit": 0})):
        with pytest.raises(error, match=match):
            solve_cohesive_zone_3d(mesh, **{**good, **change})
    with pytest.raises(TypeError, match="QuadraticMesh3D"):
        solve_cohesive_zone_3d(mesh.linear_mesh, **good)


@pytest.mark.filterwarnings(COARSE)
def test_later_steps_do_not_silence_the_work_balance_warning():
    """The balance moves in the second step; the energy dissipated afterwards must not hide it."""
    for steps in ([0.02, 0.1, 0.15], [0.02, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6]):
        with pytest.warns(RuntimeWarning, match=r"load step 1 .* of the energy dissipated so far"):
            small_dcb(steps=np.array(steps) * 1e-3)


def test_convergence_error_names_the_step():
    with pytest.raises(CohesiveConvergenceError) as info:
        small_dcb(steps=[1e-6, 1e-3], iteration_limit=1)
    assert info.value.step_index == 1
    kept, alone = info.value.partial, small_dcb(steps=[1e-6], iteration_limit=5)     # the steps before it
    assert np.array_equal(kept.force, alone.force) and np.array_equal(kept.displacement, alone.displacement)


# ------------------------------------------------------------------------------------- splitting a mesh

def slab_stack():
    """[0, 3] x [0, 1] x [0, 2]: "low" below z = 1, "left" (x < 1) and "right" above it, and box_mesh's face tags."""
    box = box_mesh(3.0, 1.0, 2.0, 6, 2, 4)
    x, _, z = box.nodes[box.tets].mean(axis=1).T
    return Mesh3D(box.nodes, box.tets, regions=np.where(z < 1, 0, np.where(x < 1, 1, 2)),
                  region_names=["low", "left", "right"], tagged_faces=box.tagged_faces)


def test_split_mesh_duplicates_the_shared_faces():
    mesh = slab_stack()
    split, tags = split_mesh_at_interface(mesh, lower_regions=["low"], upper_regions=["left", "right"])
    assert split.check() is split and tags == ("interface_lower", "interface_upper")
    assert split.num_nodes == mesh.num_nodes + 7 * 3 and np.array_equal(split.regions, mesh.regions)
    assert np.allclose(split.volumes(), mesh.volumes(), rtol=1e-12)
    lower, upper = (split.nodes[split.tagged_faces[t]] for t in tags)
    normal = np.cross(lower[:, 1] - lower[:, 0], lower[:, 2] - lower[:, 0]) / 2
    assert normal.sum(axis=0) == pytest.approx([0, 0, 3.0], abs=1e-12) and np.all(normal[:, 2] > 0)
    assert np.array_equal(np.sort(lower, axis=1), np.sort(upper, axis=1))
    for tag, f in mesh.tagged_faces.items():                                         # the same faces, by position
        assert np.array_equal(split.nodes[split.tagged_faces[tag]], mesh.nodes[f])
    # the bodies are apart, and the engine takes the pair: a rigid lift of the upper body opens the whole interface
    assert not np.intersect1d(split.tets[split.regions == 0], split.tets[split.regions > 0]).size
    pull = {("z1", 2): 1.0}
    r = solve_cohesive_zone_3d(QuadraticMesh3D.from_mesh(split), youngs_modulus=E, poisson_ratio=0.0,
                               cohesive_interface=tags, cohesive_law=CohesiveLaw3D(**LAW),
                               prescribed_displacement={("z0", c): 0.0 for c in range(3)}, load_pattern=pull,
                               control_pattern=pull, control_displacement=[1e-10])
    assert np.allclose(r.interface_traction[..., 2], r.force[0] / 3.0, rtol=1e-6)


def test_split_mesh_refuses_what_it_cannot_split():
    mesh = slab_stack()
    for match, lower, upper in (("not one of", ["low"], ["up"]), ("share a region", ["low"], ["low", "left"]),
                                ("neither group", ["low"], ["left"]), ("different region names", [], ["left"])):
        with pytest.raises(ValueError, match=match):
            split_mesh_at_interface(mesh, lower_regions=lower, upper_regions=upper)
    bare = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces)
    with pytest.raises(ValueError, match="named regions"):
        split_mesh_at_interface(bare, lower_regions=["low"], upper_regions=["left"])


@pytest.mark.filterwarnings(COARSE)
def test_a_first_step_that_damages_warns_only_when_it_is_large():
    """From the origin the trapezoidal work is the strain energy, so the balance misses all that step dissipates."""
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        r = small_dcb(steps=[0.05e-3])
    left = r.external_work[0] - r.strain_energy[0] - r.dissipated_energy[0]
    assert r.dissipated_energy[0] > 0 and left == pytest.approx(-r.dissipated_energy[0], rel=1e-6)
    assert abs(left) < 0.05 * r.external_work[0]
    with pytest.warns(RuntimeWarning, match=r"load step 0 .* begin with a step that stays elastic"):
        small_dcb(steps=[0.1e-3])


def test_the_elements_across_the_zone_are_counted():
    """A traction that falls linearly to zero over four elements of any width, one of them twice as wide, is four."""
    law = CohesiveLaw3D(**LAW)
    onset, final = N / K, 2 * G1 / N
    _, damage, _ = law.evaluate(interface_separation=np.array([0, 0, 1.0]) * (onset + (final - onset) * np.array(
        [[0.25], [0.5], [0.99]])), damage=np.zeros(3))
    params = (K, onset, S / K, final, 2 * G2 / S, 2.0)
    assert np.allclose(softened_fraction(damage, np.full((3, 2), np.nan), params), [0.25, 0.5, 0.99], rtol=1e-9)
    assert np.allclose(softened_fraction(damage, np.tile([onset, final], (3, 1)), params), [0.25, 0.5, 0.99], rtol=1e-9)
    ahead, behind = np.zeros((2, 3)), np.ones((2, 3))
    corner = np.vstack([ahead, [[k / 4, k / 4, (k + 1) / 4] for k in range(4)], behind])
    state = np.vstack([ahead, np.full((4, 3), 0.99), behind])
    assert elements_across_the_zone(corner, state, np.ones(8)) == pytest.approx(4)
    assert elements_across_the_zone(corner, state, np.array([1, 1, 1, 2, 1, 1, 9, 9.0])) == pytest.approx(4)
    assert elements_across_the_zone(ahead, ahead, np.ones(2)) == np.inf
    # a front between two elements: nothing softens, and only a point that has just separated tells of the short zone
    front = np.vstack([ahead, behind])
    assert elements_across_the_zone(front, front, np.ones(4)) == np.inf
    assert elements_across_the_zone(front, front, np.ones(4), separated=True) == 0
    assert elements_across_the_zone(behind, behind, np.ones(2), separated=True) == np.inf          # nothing is left
    # an element with points of damage 0 and 1 holds the whole fall
    front[1] = [0, 1, 1]
    assert elements_across_the_zone(front, front, np.ones(4)) == 1
    with pytest.warns(RuntimeWarning, match=r"load step 1 .* about 1\.9 interface elements .* fewer than 2"):
        warn_of_coarse_interface([1e-4, 2e-4, 3e-4], [np.inf, 1.9, 2.5], 2)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warn_of_coarse_interface([1e-4, 2e-4], [np.inf, 2.0], 2)


def test_a_front_in_coarse_elements_warns():
    """1 mm elements hold the zone of the small DCB; the 4 mm ones at its clamped end, reached at 0.4 mm, do not."""
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=COARSE.removeprefix("ignore:"))
        small_dcb(steps=np.r_[0.03, 0.1, 0.2, 0.3] * 1e-3)
    with pytest.warns(RuntimeWarning, match=r"load step 4 .* interface elements across the zone"):
        small_dcb(steps=np.r_[0.03, 0.1, 0.2, 0.3, 0.4] * 1e-3)


def coarse_dcb(steps, x=(0, 3.5, 6, 8.5, 11, 14), thickness=1.5e-3, toughness=150.0, strength=90e6, stiffness=1e15):
    """2.5 mm elements along the crack and a softening zone of about 1.4 mm."""
    mesh = two_bodies(np.array(x) * 1e-3, np.array([0, 4e-3]), np.array([0, thickness]))
    crack = mesh.nodes[mesh.tagged_faces["lo_z0"][:, :3]].mean(axis=1)[:, 0] < 6e-3
    law = CohesiveLaw3D(cohesive_stiffness=stiffness, cohesive_normal_strength=strength, cohesive_shear_strength=strength,
                        mode_i_fracture_energy=toughness, mode_ii_fracture_energy=toughness)
    ends = {("up_x0", 2): 1.0, ("lo_x0", 2): -1.0}
    return solve_cohesive_zone_3d(
        mesh, youngs_modulus=E, poisson_ratio=NU, cohesive_interface=PAIR, cohesive_law=law, load_pattern=ends,
        prescribed_displacement={(tag, c): 0.0 for tag in ("up_x1", "lo_x1") for c in range(3)},
        control_pattern=ends, control_displacement=steps, initial_damage=crack.astype(float))


def test_a_zone_shorter_than_an_element_warns():
    """At the end of a step no point is left half softened."""
    with pytest.warns(RuntimeWarning, match=r"has (about 0\.\d|less than one) interface elements? across the zone"):
        r = coarse_dcb([0.21e-3, 0.42e-3])
    assert r.softening_zone_element_count.min() < 1 and set(np.unique(r.damage[-1])) == {0.0, 1.0}


def test_a_crack_that_elements_far_longer_than_its_zone_cannot_show_is_told():
    """60 times the strength of the small beam: nothing softens at any load, and the beam would never fail."""
    def solve(opening):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            r = coarse_dcb([opening], strength=90e6 * 60, stiffness=1e15 * 3600)
        assert set(np.unique(r.damage[-1])) == {0.0, 1.0} and r.dissipated_energy[-1] == 0
        return [str(w.message) for w in caught]
    # beam theory with rigid roots: the crack grows from 2 a^2 / 3 (G / (E I))^(1/2) = 0.066 mm on
    assert solve(0.03e-3) == []
    message, = solve(0.13e-3)
    assert message.startswith("nothing of the interface softens, but at load step 0 (control_displacement 0.00013 m)")


@pytest.mark.filterwarnings("ignore:load step:RuntimeWarning")
def test_three_snap_backs_end_in_the_same_state_in_one_two_and_five_steps():
    """Each jump starts from a state in which no point softens yet, and leaves one in which none does any more."""
    once = coarse_dcb([0.42e-3])
    for count in (2, 5):
        r = coarse_dcb(np.linspace(0, 0.42e-3, count + 1)[1:])
        assert r.force[-1] == pytest.approx(once.force[-1], rel=1e-8)
        assert np.array_equal(r.damage[-1], once.damage[-1])
    assert once.dissipation_control_substep_count[0] > 10


@pytest.mark.filterwarnings("ignore:load step:RuntimeWarning")
def test_an_elastic_stretch_between_two_onsets_is_not_passed_over():
    """One substep once separated the softening points and the next ones too: 36.7 N. An independent solution of review
    without Newton's method, on a similar mesh, gives 53.8 N."""
    r = coarse_dcb([0.3e-3], x=(0, 3.5, 6, 8.5, 11, 13.5, 16, 19), thickness=2e-3, toughness=300.0)
    assert r.force[0] == pytest.approx(53.85, abs=0.01)


@pytest.mark.parametrize("moved, warns", [(0.57, True), (0.051, True), (0.049, False), (0.005, False)])
def test_the_work_balance_warning_needs_a_share_of_the_work(moved, warns):
    """The second of three steps moves the balance by ``moved`` of the work so far, always over 10 % of the energy
    dissipated so far."""
    work, dissipated = np.array([1.0, 2.0, 3.0]), np.array([0.0, 0.02, 0.04])
    strain = work - dissipated - 2.0 * moved * np.array([0, 1, 1])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        warn_of_work_defect([1e-4, 2e-4, 3e-4], work, strain, dissipated, 2)
    assert [("load step 1 " in str(w.message), "elastic" in str(w.message)) for w in caught] == [(True, False)] * warns
