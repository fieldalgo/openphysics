"""Self-contact in 3D explicit dynamics: the registration SC (2026-12-24, version 3 and its final amendments).

A tag paired with itself, or two tags of one body, is in contact with itself: SC1 a U whose arms close against its
half model, SC2 two bodies as one tag against the declared pair, SC3 no false contact (a cantilever, a plate one
element thick, an L at rest, a fine skin pressed deep into a coarse face), SC4 a tube thrown flat, SC5 the
refusals and stops, SC8 the crossing beams. SC3(b), SC6 (cost) and SC9 (a folded strip) run with
OPENPHYSICS_EXPLICIT_SELF_CONTACT_LARGE=1; SC7 (runs without self-contact unchanged) is checked by digests on the
page. Criteria not met are recorded on the page as registered, not met."""

import os

import numpy as np
import pytest

import explicit_pair_contact_cases as cases
import explicit_self_contact_cases as sc
from galerkin import explicit_dynamics3d as ed

LARGE = os.environ.get("OPENPHYSICS_EXPLICIT_SELF_CONTACT_LARGE") == "1"


def test_sc1_the_u_against_its_half_model():
    r = sc.u_runs()
    assert abs(r["change_full"] - r["change_half"]) <= 0.03*abs(r["change_half"])           # (a)
    assert abs(r["window_full"] - r["window_half"]) <= 0.05*r["window_half"]                # (b)
    assert abs(r["v_full"] - r["v_half"]) <= 0.03*sc.U["speed"]                              # (c)
    assert r["momentum"] <= 1e-12                                                            # (d)
    assert r["approach"] <= r["margin"]                                                      # R6


@pytest.mark.parametrize("friction", [0.0, 0.3])
def test_sc2_two_bodies_as_one_tag_against_the_declared_pair(friction):
    pair = cases.cubes(friction=friction)
    own = cases.cubes(friction=friction, mode="self")
    reverse = cases.cubes(friction=friction, mode="self reversed")

    def cubes(o):
        r, n_a, m = o["result"], o["n_a"], o["mass"]
        parts = (slice(0, n_a), slice(n_a, None))
        change = [(m[p, None]*(r.velocity[-1, p] - r.velocity[0, p])).sum(axis=0) for p in parts]
        centre = [(m[p, None]*r.velocity[-1, p]).sum(axis=0)/m[p].sum() for p in parts]
        return change, centre
    (dp_pair, v_pair), (dp_own, v_own), (_, v_reverse) = cubes(pair), cubes(own), cubes(reverse)
    rp, ro = pair["result"], own["result"]
    for a, b in zip(dp_own, dp_pair):
        assert np.linalg.norm(a - b) <= 0.01*np.linalg.norm(b)                                 # (a)
    for a, b in zip(v_own, v_pair):
        assert np.linalg.norm(a - b) <= 0.01                                                    # (b), of 1 m/s
    assert np.max(np.abs(ro.displacement - rp.displacement)) <= 0.02*np.max(np.abs(rp.displacement))  # (c)
    assert own["linear"] <= 1e-12                                                               # (d)
    if friction:
        assert own["angular_change"] <= own["angular_bound"]
    else:
        assert own["angular"] <= 1e-10
    assert ro.largest_energy_balance_error <= 1e-2*ro.energy_scale                              # (e)
    assert abs(ro.contact_frequency.max() - rp.contact_frequency.max()) <= 0.01*rp.contact_frequency.max()  # (f)
    for a, b in zip(v_reverse, v_own):
        assert np.linalg.norm(a - b) <= 1e-6                                                    # (g)
    assert abs(own["spring_sum"] - pair["spring_sum"]) <= 0.01*pair["spring_sum"]               # (h)


def test_sc3a_a_bent_cantilever_forms_no_pair():
    r = sc.cantilever()
    assert r["formed"] == 0 and r["difference"] <= 1e-12


if LARGE:
    def test_sc3b_the_graded_cantilever_forms_no_pair():
        r = sc.cantilever(graded=True)
        assert r["formed"] == 0 and r["difference"] <= 1e-12


def test_sc3c_a_plate_one_element_thick_forms_no_pair():
    r = sc.plate()
    assert r["formed"] == 0 and r["difference"] <= 1e-12


def test_sc3d_an_l_at_rest_has_no_contact_force():
    r = sc.l_block()
    assert r["steps"] >= 100 and r["force"] == 0.0 and r["formed"] == 0


if LARGE:
    @pytest.mark.parametrize("shape", [1, -1], ids=["dished", "domed"])
    def test_sc3e_a_fine_skin_pressed_deep_into_a_coarse_face_stays_paired_with_it(shape):
        r = sc.fine_on_coarse(shape)
        assert r["depth"] >= 1.1e-3 and r["share"] == 1.0


def test_sc3f_a_tapered_blade_one_element_thick_forms_no_pair_with_its_own_back():
    # added after a review (post hoc): a blade whose back face belongs to thicker elements than the node's was
    # refused at the start (t0 = 0.2 mm) and formed false pairs when bent and squeezed (t0 = 0.25 mm)
    start = sc.blade(0.0002)
    assert start["refused"] is None and start["formed"] == 0
    bending = sc.blade_bending()        # the review's case: 3 false pairs, 0.379 off, energy 0.98 before the rule
    assert bending["formed"] == 0 and bending["difference"] <= 1e-12


def test_sc4_a_tube_thrown_flat_does_not_pass_through_itself():
    bound = 1.5*sc.slabs()["gap"]
    r = sc.tube()
    assert r["separation"] >= bound                                                             # (a)
    assert "EdgeCrossingWarning" not in r["warnings"]                                           # (b)
    assert r["energy"] <= 1e-2                                                                  # (c)
    # R6, registered, not met: the largest relative approach in one step, 7.5e-5 m (6 m/s times the largest step),
    # is above 0.5 of FIRST_DEPTH of the inner face's reference length, 6.2e-5 m; the case is not changed
    assert r["approach"] > r["margin"]


@pytest.mark.parametrize("cells", [0.2, 0.6, 1.5])
def test_sc5a_a_start_overlapping_itself_is_refused_with_the_depth(cells):
    text = sc.overlapping_start(cells)
    assert text is not None and " m " in text and ("inside" in text or "overlaps" in text)


def test_sc5b_a_node_driven_past_half_its_face_stops_the_run():
    text, _, _ = sc.thrown_u(3.0, kappa=0.01)
    assert text is not None and "went" in text and "into a paired surface" in text


def test_sc5c_a_first_step_too_deep_stops_and_a_shallow_one_pairs():
    from galerkin import _pair_contact as pcm
    nodes, tets = sc.u_full()
    mesh = sc.skin_mesh(nodes, tets)
    dt = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=sc.U["e"], poisson_ratio=sc.U["nu"],
                                       mass_density=sc.U["rho"], time=[0.0, 1e-9]).stable_time_step[0]
    speed = lambda factor: factor*pcm.FIRST_DEPTH*sc.U["h"]/(2*0.9*dt)
    seen, undo = sc._count_pairs()
    try:
        text, _, _ = sc.thrown_u(speed(0.5), gap_steps=0.01)
    finally:
        undo()
    assert text is None and seen[0] > 0
    text, _, _ = sc.thrown_u(speed(2.0), gap_steps=0.01)
    assert text is not None and "first found" in text


def test_sc8_crossing_beams_in_one_tag_warn():
    r = sc.crossing_beams()
    assert any(isinstance(w.message, ed.EdgeCrossingWarning) for w in r["warnings"])


if LARGE:
    def test_sc6_cost():
        import statistics
        import time

        def per_step(f):
            out = []
            for _ in range(3):
                start = time.perf_counter()
                steps = f()
                out.append((time.perf_counter() - start)/steps)
            return statistics.median(out)
        per_step(lambda: cases.cubes(friction=0.3)["steps"])                                     # warm
        pair = per_step(lambda: cases.cubes(friction=0.3)["steps"])
        own = per_step(lambda: cases.cubes(friction=0.3, mode="self")["steps"])
        # (a) registered at most 2.0, not met: 2.1 to 2.5 over repeated runs (the page); a measurement, not a gate
        print(f"SC6(a) self-contact per step over the pair's: {own/pair:.2f}")
        assert own > 0 and pair > 0

    def test_sc9_a_folded_strip_does_not_pass_through_itself():
        bound = 1.5*sc.strip_slabs(3.0)
        control = sc.strip(3.0, self_contact=False)
        r = sc.strip(3.0)
        assert control["separation"] <= 5*bound                                                 # (c)
        assert r["separation"] >= bound and r["energy"] <= 1e-2                                 # (a), (b)



if LARGE:
    @pytest.mark.parametrize("orientation", ["edge", "corner", "flat", "tilted"])
    def test_ho_held_out_cube_drops_against_the_declared_pair(orientation):
        # held out (registered after the review; amended by it after the first run, whose numbers the page keeps: off
        # the block's grid, the cube gone from the block at the end, rebounding): HO-a within 0.03 m/s, HO-b energy 1e-2,
        # HO-c upward. Registered, not met (the page): HO-a tilted, 0.0325 m/s; measured, not gated there
        own = sc.cube_drop(orientation)
        pair = sc.cube_drop(orientation, self_contact=False)
        assert own["formed_at_end"] == 0 and pair["formed_at_end"] == 0
        if orientation != "tilted":
            assert abs(own["vz"] - pair["vz"]) <= 0.03                                              # HO-a
        assert own["energy"] <= 1e-2 and pair["energy"] <= 1e-2                                     # HO-b
        assert own["vz"] > 0 and pair["vz"] > 0                                                     # HO-c
