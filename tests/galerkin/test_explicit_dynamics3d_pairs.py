# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Contact between deformable bodies in solve_explicit_dynamics_3d: refusals and the engine's books (fast).

The judged cases of the deformable-contact registration (D1 to D9) are in explicit_pair_contact_cases.py and their
own test files; this file holds the refusals (D12) and quick diagnostics of the wiring: the pair forces in both
half-steps, the ledger, momentum and the reported frequency.
"""

import numpy as np
import pytest

from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import Mesh3D, box_mesh


def two_bars(cells=10, cross=(1, 2), gap=1e-5, L=0.1, w=5e-3):
    """Two bars L x w x w along x, the second gap beyond the first, as one mesh with every face tagged (a_*, b_*)."""
    a = box_mesh(L, w, w, cells, cross[0], cross[0])
    b = box_mesh(L, w, w, cells, cross[1], cross[1])
    off = a.num_nodes
    tags = {f"a_{k}": v for k, v in a.tagged_faces.items()}
    tags.update({f"b_{k}": v + off for k, v in b.tagged_faces.items()})
    mesh = Mesh3D(np.concatenate([a.nodes, b.nodes + [L + gap, 0.0, 0.0]]), np.concatenate([a.tets, b.tets + off]),
                  tagged_faces=tags)
    return mesh, off


E, RHO = 200e9, 7800.0
C = np.sqrt(E/RHO)


def _run(mesh, contact, v_a, off, end, outputs=31, **kw):
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:off, 0] = v_a
    return ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=0.0, mass_density=RHO,
                                         time=np.linspace(0.0, end, outputs), initial_velocity=v0, contact=contact,
                                         **kw)


def test_two_bars_exchange_their_velocities_with_closed_books():
    mesh, off = two_bars()
    L = 0.1
    r = _run(mesh, {("a_x1", "b_x0"): ed.SurfacePair3D()}, 1.0, off, 2.6*L/C, outputs=53)
    body = ed._Body(mesh, E, 0.0, RHO, None)
    p_a = (body.mass[None, :off]*r.velocity[:, :off, 0]).sum(axis=1)
    m_a = body.mass[:off].sum()
    k0 = 0.5*m_a
    # diagnostics of the wiring at 10 cells (the judged ladder is D1): with the pair force in only one half-step
    # bar a kept about half its momentum and the books were off by 0.6 of the impact energy; momentum is constant
    assert np.max(np.abs(r.linear_momentum[:, 0] - r.linear_momentum[0, 0])) <= 1e-12*m_a
    assert np.max(np.abs(r.energy_balance_error)) <= 2e-3*k0
    assert p_a[-1]/m_a < 0.05                    # bar a nearly at rest after the impact (0.034 V at 10 cells)
    assert np.max(r.contact_frequency) > 0 and np.all(r.contact_step_product <= 0.5 + 1e-12)
    assert np.nanmin(r.minimum_gap) < 0 < r.minimum_gap[-1]


def test_rigid_and_elastic_runs_report_no_pair_frequency():
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1000.0,
                                      time=[0.0, 1e-3], initial_velocity=np.ones((mesh.num_nodes, 3)))
    assert r.contact_frequency.shape == (2,) and not np.any(r.contact_frequency)


@pytest.mark.parametrize("contact, error, message", [
    ({("a_x1", "a_x1"): "pair"}, TypeError, "SurfacePair3D"),
    ({("a_x1", "a_x1"): ed.SurfacePair3D()}, ValueError, "self-contact"),
    ({("a_x1", "a_y0"): ed.SurfacePair3D()}, ValueError, "share node"),
    ({("a_x1", "nope"): ed.SurfacePair3D()}, ValueError, "nonempty exterior face tag"),
    ({("a_x1",): ed.SurfacePair3D()}, ValueError, "tuple of two face tags"),
    ({("a_x1", 3): ed.SurfacePair3D()}, ValueError, "tuple of two face tags"),
    ({("a_x1", "b_x0"): ed.SurfacePair3D(), ("b_x0", "a_x1"): ed.SurfacePair3D()}, ValueError, "declared twice"),
])
def test_bad_pairs_are_refused(contact, error, message):
    mesh, off = two_bars(cells=2)
    with pytest.raises(error, match=message):
        _run(mesh, contact, 1.0, off, 1e-7, outputs=2)


def test_bad_friction_and_initial_penetration_are_refused():
    with pytest.raises(ValueError):
        ed.SurfacePair3D(friction_coefficient=-0.1)
    with pytest.raises(TypeError):
        ed.SurfacePair3D(friction_coefficient="0.3")
    # a starting overlap within 1e-3 of the face's reference length forms pairs, which act from t0 with their energy
    # in the books; a deeper one is refused with its depth (review of 2026-12-23, point 3: 0.2 of a cell threw the
    # bodies apart with 22 times the kinetic energy, outside the books)
    mesh, off = two_bars(cells=2, gap=-1e-6)
    r = _run(mesh, {("a_x1", "b_x0"): ed.SurfacePair3D()}, 0.0, off, 1e-6, outputs=3)
    assert r.minimum_gap[0] < -9e-7 and r.contact_energy[0] > 0
    # the starting pairs also set the first step (measured: 3.9e-3 of the starting contact energy; 0.35 when the
    # first step ignored them and released the springs in one step)
    assert np.max(np.abs(r.energy_balance_error)) <= 1e-2*r.contact_energy[0]
    mesh, off = two_bars(cells=2, gap=-1e-4)
    with pytest.raises(ValueError, match=r"overlaps a paired surface .* above 0.001\); its penalty springs"):
        _run(mesh, {("a_x1", "b_x0"): ed.SurfacePair3D()}, 0.0, off, 1e-7, outputs=2)
    mesh, off = two_bars(cells=2, gap=-1e-3)
    with pytest.raises(ValueError, match="inside the other body of a pair"):
        _run(mesh, {("a_x1", "b_x0"): ed.SurfacePair3D()}, 1.0, off, 1e-7, outputs=2)


# -- judged cases that fit the fast budget (deformable-contact registration 92b0ee55, amendment 1) -----------------

import explicit_pair_contact_cases as cases  # noqa: E402


def test_d3_two_free_cubes_conserve_momentum_and_frictionless_angular_momentum():
    # D3-a and D3-b on two free cubes meeting off-centre with spin; D3-c with friction: the change of the angular
    # momentum within the derived residual sum dt sum |g| |F_t| (judged: 6.71e-5 against 6.88e-5)
    smooth = cases.cubes(friction=0.0)
    assert smooth["touched"]
    assert smooth["linear"] <= 1e-12 and smooth["angular"] <= 1e-10
    rough = cases.cubes(friction=0.3)
    assert rough["linear"] <= 1e-12
    assert 0 < rough["angular_change"] <= rough["angular_bound"]


def test_d5_the_order_of_the_pair_does_not_change_a_bit():
    a = cases.bars(40, order=("a_x1", "b_x0"), outputs=101)
    b = cases.bars(40, order=("b_x0", "a_x1"), outputs=101)
    assert np.array_equal(a["displacement"], b["displacement"])
    assert np.array_equal(a["contact_force"], b["contact_force"])


def test_d7t_a_plate_one_element_thick():
    # struck from one side, with its far face also paired: no pair with the far face, no node through; driven
    # through (200 m/s, kappa 1e-4) the run stops by name
    hit = cases.thin_plate()
    assert hit["touched"] and hit["far_pairs"] == 0 and not hit["crossed"] and hit["stopped"] is None
    through = cases.thin_plate(speed=200.0, kappa=1e-4)
    assert through["stopped"] is not None and "passed through each other" in through["stopped"]
    assert through["far_pairs"] == 0


def test_d9c_a_hard_static_press_keeps_its_pairs():
    # p/E = 0.05 on unlike meshes: no pair is dropped while still penetrating, and the total contact force is p A
    # within 1 % at rest (judged: 0 dropped, -0.031 %)
    r = cases.press()
    assert r["dropped"] == 0
    assert abs(r["force_rel"]) <= 0.01


def test_d14_repeated_runs_are_bit_identical():
    one = cases.cubes(friction=0.3)
    two = cases.cubes(friction=0.3)
    for key in ("linear", "angular", "angular_change", "angular_bound", "contact_energy_max", "energy"):
        assert one[key] == two[key]


def test_edge_to_edge_contact_is_not_detected_a_stated_limit():
    # amendment 1, scope: two crossing edges with no node inside a face pass each other without force. Two square
    # bars, each turned 45 degrees about its own axis so that an edge faces the other, cross at right angles with
    # the edges 2 mm into each other; each bar is one cell long, so no node lies near the crossing. The diagnostic
    # asserts that the crossing is not detected: no pair, no force, no negative gap. It asserts no bound.
    from galerkin.mesh3d import Mesh3D

    def bar(axis):
        m = box_mesh(1.0, 0.1, 0.1, 1, 1, 1)
        x = m.nodes - [0.5, 0.05, 0.05]
        c, s = np.cos(np.pi/4), np.sin(np.pi/4)
        x = x @ np.array([[1, 0, 0], [0, c, -s], [0, s, c]]).T          # an edge of the square section on top
        if axis == "y":
            x = x[:, [1, 0, 2]]*[1, 1, -1]                               # along y, an edge at the bottom
        m.nodes[:] = x
        return m

    a = bar("x")
    b = bar("y")
    half = 0.05*np.sqrt(2)
    off = a.num_nodes
    nodes = np.concatenate([a.nodes, b.nodes + [0.0, 0.0, 2*half - 2e-3]])
    tets = np.concatenate([a.tets, b.tets + off])
    tags = {f"a_{k}": v for k, v in a.tagged_faces.items()}
    tags.update({f"b_{k}": v + off for k, v in b.tagged_faces.items()})
    mesh = Mesh3D(nodes, tets, tagged_faces=tags)
    # the facing faces: a's two faces at its top edge and b's two at its bottom edge
    x = mesh.nodes
    def facing(prefix, want_top):
        best = []
        for k, f in mesh.tagged_faces.items():
            if not k.startswith(prefix):
                continue
            centre = x[f].mean(axis=1)[:, 2].mean()
            best.append((centre, k))
        best.sort()
        return [k for _, k in (best[-2:] if want_top else best[:2])]
    pairs = {}
    for ka in facing("a_", True):
        for kb in facing("b_", False):
            pairs[(ka, kb)] = ed.SurfacePair3D()
    # the edges overlap by 2 mm at the crossing: a's top edge above b's bottom edge
    assert np.isclose(x[:off, 2].max() - x[off:, 2].min(), 2e-3)
    assert len(pairs) == 4
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1000.0,
                                      time=[0.0, 1e-4, 2e-4], contact=pairs)
    assert not np.any(r.contact_force) and not np.any(r.contact_energy)
    assert np.all(np.isnan(r.minimum_gap) | (r.minimum_gap > 0))


def test_the_search_skin_gives_the_pairs_and_bits_of_a_search_every_step(monkeypatch):
    # amendment 2, the search interval: the candidates kept from a search widened by the skin, tested again against
    # each step's boxes, are those of a new search at every step it serves (checked), and the run is the same to
    # the bit as with a search every step, with fewer searches (gate on D1 at 40 cells and D4 3 x 3 on 4 x 4:
    # 2 searches against 2,391 and 2,780, the same per-step digest of pairs and forces)
    from galerkin import _pair_contact as pcm
    made = []
    init = pcm.PairContact.__init__

    def keep(self, *args, **kwargs):
        init(self, *args, **kwargs)
        made.append(self)

    monkeypatch.setattr(pcm.PairContact, "__init__", keep)
    monkeypatch.setattr(pcm, "CHECK_SKIN", True)
    skin = cases.cubes(friction=0.3)
    monkeypatch.setattr(pcm, "SKIN_SEARCH", False)
    every = cases.cubes(friction=0.3)
    assert made[0].skin_checks > 0 and made[0].searches < made[1].searches
    assert made[1].skin_checks == 0
    for key in ("linear", "angular", "angular_change", "angular_bound", "contact_energy_max", "energy"):
        assert skin[key] == every[key]


def test_d3f_two_coarse_free_balls_keep_their_momenta_and_warn_of_the_coarse_patch():
    # D3-f (registered 2026-12-23, post hoc): on a curved tessellation most closest points fall on edges and
    # vertices, where the pseudo-normal differs from the face normal; frictionless, the angular momentum stays at
    # rounding (the D3-b bound). The patch at the largest force has a handful of nodes on a curved surface: the
    # pair warning (W1) fires once
    r = cases.free_balls()
    assert r["touched"]
    assert r["linear"] <= 1e-12 and r["angular"] <= 1e-10, r
    assert [c for c, _ in r["warnings"]] == ["PairResolutionWarning"], r["warnings"]
    assert "('a_surface', 'b_surface')" in r["warnings"][0][1]


def test_flat_matched_bars_raise_no_patch_warning():
    # W2: two bars meeting end on press flat faces; the patch check stays silent at any number of nodes
    import warnings
    mesh, off = two_bars(cells=10, cross=(1, 2))
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = _run(mesh, {("a_x1", "b_x0"): ed.SurfacePair3D()}, 1.0, off, 3*0.1/C)
    assert np.nanmin(r.minimum_gap) < 0
    assert not [w for w in caught if issubclass(w.category, ed.ContactResolutionWarning)], \
        [str(w.message) for w in caught]


def test_an_overlap_deeper_than_a_cell_is_refused():
    # review of the contact (2026-12-23), point 1: two 0.1 m cubes of 4 x 4 x 4 cells overlapping by 1.5 cells passed
    # through each other in silence (a rejection deeper than the element was taken as the body's other side)
    a, b = box_mesh(0.1, 0.1, 0.1, 4, 4, 4), box_mesh(0.1, 0.1, 0.1, 4, 4, 4)
    mesh, (_, off) = cases.join((a, (0, 0, 0), "a"), (b, (0.1 - 1.5*0.025, 0, 0), "b"))
    with pytest.raises(ValueError, match="50 node.s. inside the other body of a pair"):
        _run(mesh, {("a_x1", "b_x0"): ed.SurfacePair3D()}, 1.0, off, 1e-7, outputs=2)


def _patch_warnings(mesh, contact, moving_from, end=3e-3):
    import warnings
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[moving_from:, 2] = -1.0
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=1e7, poisson_ratio=0.3, mass_density=1000.0,
                                      time=np.linspace(0.0, end, 11), initial_velocity=v0, contact=contact)
    return [w.category for w in caught if issubclass(w.category, ed.ContactResolutionWarning)]


def test_the_patch_warning_counts_the_pass_that_formed_and_sees_an_edge_landing():
    # review of the contact (2026-12-23), point 2: a coarse ball on a plate formed its pairs in one pass only and the
    # smaller (empty) pass hid it; a cube landing on its edge pressed flat faces that are not parallel
    plate = box_mesh(0.2, 0.2, 0.05, 4, 4, 2)
    ball = cases.ball_mesh(4, 0.05)
    mesh, (_, ob) = cases.join((plate, (0, 0, 0), "p"), (ball, (0.1, 0.1, 0.1 + 1e-4), "b"))
    assert _patch_warnings(mesh, {("b_surface", "p_z1"): ed.SurfacePair3D()}, ob) == [ed.PairResolutionWarning]
    cube = box_mesh(0.05, 0.05, 0.05, 4, 4, 4)
    th = np.radians(20.0)
    turn = np.array([[1, 0, 0], [0, np.cos(th), -np.sin(th)], [0, np.sin(th), np.cos(th)]])
    cube.nodes[:] = (cube.nodes - 0.025) @ turn.T
    cube.nodes[:] += [0.1, 0.1, 0.05 + 1e-4 - cube.nodes[:, 2].min()]
    mesh, (_, oc) = cases.join((plate, (0, 0, 0), "p"), (cube, (0, 0, 0), "c"))
    assert _patch_warnings(mesh, {("c_z0", "p_z1"): ed.SurfacePair3D()}, oc) == [ed.PairResolutionWarning]
    flat = box_mesh(0.05, 0.05, 0.05, 2, 2, 2)
    mesh, (_, of) = cases.join((plate, (0, 0, 0), "p"), (flat, (0.075, 0.075, 0.05 + 1e-4), "f"))
    assert _patch_warnings(mesh, {("f_z0", "p_z1"): ed.SurfacePair3D()}, of) == []


def test_a_small_starting_overlap_that_would_throw_the_bodies_apart_is_refused():
    # review of the contact (2026-12-23), point 3: cubes overlapping by 0.2 of a cell left at 4.67 m/s from 1 m/s
    a, b = box_mesh(0.1, 0.1, 0.1, 4, 4, 4), box_mesh(0.1, 0.1, 0.1, 4, 4, 4)
    mesh, (_, off) = cases.join((a, (0, 0, 0), "a"), (b, (0.1 - 0.2*0.025, 0, 0), "b"))
    with pytest.raises(ValueError, match="deepest 0.005 m"):
        _run(mesh, {("a_x1", "b_x0"): ed.SurfacePair3D()}, 1.0, off, 1e-7, outputs=2)


def test_the_first_minimum_gap_leaves_out_rejected_pairs():
    # review of the contact (2026-12-23), point 7: a block 0.1 mm above a 2 mm plate, paired with both faces of the
    # plate, read -0.0021 at the first output (the rejected pairs against the plate's far face)
    plate = box_mesh(0.2, 0.2, 0.002, 4, 4, 1)
    block = box_mesh(0.05, 0.05, 0.05, 2, 2, 2)
    mesh, (_, ob) = cases.join((plate, (0, 0, 0), "p"), (block, (0.075, 0.075, 0.002 + 1e-4), "b"))
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=1e7, poisson_ratio=0.3, mass_density=1000.0,
                                      time=[0.0, 1e-5], contact={("b_z0", "p_z1"): ed.SurfacePair3D(),
                                                                ("b_z0", "p_z0"): ed.SurfacePair3D()})
    assert abs(r.minimum_gap[0] - 1e-4) <= 1e-12


def test_the_rim_hold_is_off_by_default():
    # review of 2026-12-23: with the hold a body sliding off an edge did not tip over (D17 on the page)
    from galerkin import _pair_contact
    assert _pair_contact.RIM_HOLD is False


def test_a_pressed_block_sliding_off_the_rim_is_released_with_its_energy_booked(monkeypatch):
    # amendment 3 (2026-12-23), rim hysteresis, switched on (off by default): a block pressed onto a plate (a body
    # force of 2e4 m/s^2) slides off the plate's edge at 10 m/s; its pairs are held past the rim and released past
    # RELEASE while still penetrated, with their spring energy booked in the balance and named once
    import warnings
    from galerkin import _pair_contact
    monkeypatch.setattr(_pair_contact, "RIM_HOLD", True)
    plate = box_mesh(0.08, 0.04, 0.01, 8, 4, 1)
    block = box_mesh(0.02, 0.02, 0.02, 2, 2, 2)
    mesh, (_, ob) = cases.join((plate, (0, 0, 0), "p"), (block, (0.05, 0.01, 0.01 + 1e-6), "b"))
    held = {(int(k), c): 0.0 for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0)) for c in range(3)}
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[ob:, 0] = 10.0
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=1e7, poisson_ratio=0.3, mass_density=1000.0,
                                          time=np.linspace(0.0, 6e-3, 7), initial_velocity=v0,
                                          prescribed_displacement=held,
                                          body_force_density=lambda p, t: np.array([0.0, 0.0, -2e7]),
                                          contact={("b_z0", "p_z1"): ed.SurfacePair3D()})
    released = [w for w in caught if issubclass(w.category, ed.PairReleaseWarning)]
    assert len(released) == 1 and "booked in the energy balance" in str(released[0].message)
    assert np.max(np.abs(r.energy_balance_error)) <= 1e-3*np.max(np.abs(r.external_work))
