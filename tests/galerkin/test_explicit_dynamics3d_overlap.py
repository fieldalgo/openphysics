"""The undeclared overlap warning (registration UW, 2026-12-24, version 2 and its review): a node of one body deeper
inside another than DEPTH of the nearest face's reference length (more than at the start), with no formed pair
holding it, is named by UndeclaredContactWarning at the step it is first found. The expected step, bodies, depth and
limit come from a brute force over the run's own steps (explicit_overlap_cases)."""

import numpy as np
import pytest

import explicit_overlap_cases as oc
from galerkin import _pair_contact as pcm
from galerkin import explicit_dynamics3d as ed


@pytest.mark.parametrize("kind", ["head-on", "oblique", "declared elsewhere"])
@pytest.mark.parametrize("n", [2, 4, 8])
def test_uw1_a_block_thrown_at_a_face_nobody_tagged(n, kind):
    out, expected, above = oc.judge(*oc.thrown_block(n, kind))
    assert expected is not None and not above and not out["start"]
    assert oc.agrees(out, expected)
    assert len(out["passing"]) == 1


def test_uw1_the_closed_form_at_two_cells():
    out, expected, _ = oc.judge(*oc.thrown_block(2, "head-on"))
    t_star = oc.closed_form_first(2)
    dt = float(np.max(np.diff(out["steps"])))
    assert t_star <= out["passing"][0].time <= t_star + dt + 1e-12


@pytest.mark.parametrize("moving", ["plate", "block"])
def test_uw2_a_thin_body_passing_between_two_outputs_is_caught(moving):
    out, expected, _ = oc.judge(*oc.thin_through_block(moving))
    assert expected is not None and oc.agrees(out, expected)


def test_uw2c_plates_crossing_in_less_than_a_step_are_not_seen():
    # the case it cannot see: at v dt = 2 T no node of either plate lands deep in the other at any step
    mesh, v0, time, _ = oc.plates_faster_than_a_step(2*oc.FAST["thickness"] + 2e-5)
    out, expected, _ = oc.judge(mesh, v0, time, time_step=oc.FAST["dt"])
    assert expected is None and not out["passing"] and len(out["steps"]) == 4


def test_uw2c_the_same_speed_warns_where_a_node_lands_deep():
    mesh, v0, time, _ = oc.plates_faster_than_a_step(1.5*oc.FAST["thickness"])
    out, expected, _ = oc.judge(mesh, v0, time, time_step=oc.FAST["dt"])
    assert expected is not None and oc.agrees(out, expected)


@pytest.mark.parametrize("kind, declared", [("touching", False), ("press-fit", False), ("flat", False),
                                            ("flat", True)])
def test_uw3_a_curved_or_unlike_fit_is_silent(kind, declared):
    out, expected, above = oc.judge(*oc.cylinders(kind, declared))
    assert expected is None and not above
    assert not out["passing"] and not out["start"]


@pytest.mark.parametrize("kind", ["touching", "press-fit"])
def test_uw3_a_pair_declared_on_the_curved_fit_is_refused_at_the_start(kind):
    # not the check's: a pair's start overlap above 0.001 of the reference is refused before the run
    with pytest.raises(ValueError, match="initial state"):
        oc.run(*oc.cylinders(kind, True))


@pytest.mark.parametrize("way", ["coarse sleeve", "coarse shaft"])
def test_uw3_a_thin_liner_says_only_its_start_overlap(way):
    out, expected, above = oc.judge(*oc.liner(way, 0.0))
    assert expected is None and not out["passing"]
    assert len(out["start"]) == (1 if above else 0)
    if above:
        w = out["start"][0]
        best = max(above.values(), key=lambda v: v[0] - v[1])
        assert abs(w.depth - best[0]) <= 1e-9*best[0] and abs(w.limit - best[1]) <= 1e-9*best[1]


@pytest.mark.parametrize("way", ["coarse sleeve", "coarse shaft"])
def test_uw3_a_thin_liner_pushed_on_warns(way):
    out, expected, _ = oc.judge(*oc.liner(way, 3e-4))
    assert expected is not None and oc.agrees(out, expected)


def test_uw4_a_body_folding_onto_itself_without_self_contact_is_not_checked():
    # out of the check: one body is never tested against itself (declare self-contact)
    out = oc.run(*oc.u_fold())
    assert not out["passing"] and not out["start"] and out["error"] is None


def test_uw9_a_run_that_ends_early_still_warns_at_a_kept_step():
    mesh, v, time, rigid, pd = oc.ends_early()
    out, expected, _ = oc.judge(mesh, v, time, rigid=rigid, prescribed_displacement=pd)
    assert isinstance(out["error"], ed.ExplicitDynamicsError) and "inverted" in str(out["error"])
    assert out["error"].result.rollback_count > 0 and out["all_steps"] > len(out["steps"])
    assert expected is not None and oc.agrees(out, expected)
    assert out["passing"][0].time in set(out["steps"]) and out["passing"][0].time <= out["error"].result.time[-1]


def test_the_skip_ends_when_a_pair_lets_go():
    held, let_go = oc.let_go_in_place()
    assert held == [] and len(let_go) == 9


def test_the_names_come_from_what_the_user_wrote():
    out = oc.run(*oc.thrown_block(2, "head-on"))
    w = out["passing"][0]
    assert "'c_x0'" in w.bodies[0] and "'k_x0'" in w.bodies[1]
    assert "nothing is wrong" in str(w) and "SurfacePair3D" in str(w)


def test_a_starting_depth_holds_only_while_the_node_stays_inside():
    counts, _ = oc.leaves_and_comes_back()
    assert counts[0] == 0 and counts[1] == 0 and counts[2] > 0


@pytest.mark.parametrize("depth", [0.004, 0.006, 0.009])
def test_the_skip_finds_a_node_let_go_outside_as_a_check_at_every_step_does(depth):
    # from the review: held some way in at the last check, let go just outside, then pushed back in
    with_skip, every_step = oc.skip_against_full(*oc.let_go_outside(depth))
    assert every_step is not None and with_skip == every_step


@pytest.mark.parametrize("seed", [131, 194] + list(range(10)))
def test_the_skip_finds_what_a_check_at_every_step_does_in_a_graded_block(seed):
    # from the review: the nearest face, and so the limit, changes as a node moves past faces of unlike size; the
    # margin taken from the nearest face's limit warned late at seeds 131 and 194 of 200
    with_skip, every_step = oc.skip_against_full(*oc.into_a_graded_block(seed))
    assert with_skip == every_step
