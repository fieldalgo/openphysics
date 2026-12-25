# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact2d: the complementarity constant of each contact pair (pre-registered, docs/packages/galerkin/contact2d.md,
"Complementarity constant per contact pair").

The four sliding solvers (small and large sliding, frictionless and Coulomb) test their sets with lambda - c g, where c
was the largest Young's modulus of all bodies over two lengths. With a body much softer than another, that c is far too
large for the soft pair and the frictional set iteration cycles. c is now per pair, from E_p = min(slave, master
largest modulus), the slave's for a rigid master; the lengths are those of all pairs, as before.

Cases (lower block 4 x 0.6 m, 24 x 4 cells, held at its bottom; upper block 1 x 0.5 m, 7 x 4 cells, at x = 1.2,
pressed by 0.2 mm at its top and then moved along; the softer body has E = 1 GPa, the other ratio times that):

- N1: every ratio 1 ... 1e6 and side settles; after the press the small-sliding, large-sliding and finite-strain normal
  forces agree within 1e-3 (finite strain where it settles).
- N1b: a softer slave approaches the same slave on a rigid line (1e-4 at 1e6, and less than at 1e2); with the softer
  body as master the force settles to one answer (1e5 against 1e6 within 1e-4). Forces normalised by E_soft x press.
- N2: two independent pairs side by side (steel on steel beside a pair 1e4 times softer); the soft pair's force equals
  that of the soft pair alone (1e-12 small sliding, 1e-9 large sliding); the old constant fails (fault injection).
- C3: at ratio 1 every result is bit-identical to the old constant.
- F: the finite-strain convergence error names the way out when the slave body is the stiffer one, and only then.
"""
import numpy as np
import pytest

from galerkin import contact2d
from galerkin.contact2d import (ContactConvergenceError, ContactLoadStep2D, ContactPair2D, ElasticBody2D, RigidSurface2D,
                                solve_finite_strain_contact_2d, solve_finite_strain_frictional_contact_2d,
                                solve_frictional_contact_2d, solve_frictionless_contact_2d,
                                solve_large_sliding_contact_2d, solve_large_sliding_frictional_contact_2d)
from galerkin.mesh import Mesh, rectangle_mesh

E_SOFT, NU, MU, PRESS = 1e9, 0.3, 0.3, 2e-4
RATIOS = (1.0, 1e2, 1e3, 1e4, 1e5, 1e6)
SMALL = ((PRESS, 0.0), (PRESS, 1e-5))
LARGE = ((PRESS, 0.0), (PRESS, 0.1), (PRESS, 0.2), (PRESS, 0.3))
FINITE = ((PRESS, 0.0), (PRESS, 0.01))
TOP = 0.6                                       # the lower block's top


def shifted(mesh, dx, dy):
    return Mesh(mesh.nodes + [dx, dy], mesh.triangles, mesh.boundary, mesh.boundary_edges)


def held(mesh, tag, d):
    return {(int(i), k): float(d[k]) for i in mesh.boundary[tag] for k in (0, 1)}


def blocks(e_lower, e_upper, press, shift, x0=0.0):
    """The two bodies (lower, upper) and their pair, the upper bottom as slave; x0 moves the pair along x."""
    low = shifted(rectangle_mesh(4.0, TOP, 24, 4), x0, 0.0)
    up = shifted(rectangle_mesh(1.0, 0.5, 7, 4), x0 + 1.2, TOP)
    return ([ElasticBody2D(low, youngs_modulus=e_lower, poisson_ratio=NU, prescribed_displacement=held(low, "bottom", (0, 0))),
             ElasticBody2D(up, youngs_modulus=e_upper, poisson_ratio=NU,
                           prescribed_displacement=held(up, "top", (shift, -press)))],
            [ContactPair2D((1, "bottom"), (0, "top"))])


def moduli(ratio, soft):
    """(E lower, E upper): the upper block is the slave, so soft == "slave" makes it the softer body."""
    return (ratio * E_SOFT, E_SOFT) if soft == "slave" else (E_SOFT, ratio * E_SOFT)


def steps(ratio, soft, rows):
    return [ContactLoadStep2D(*blocks(*moduli(ratio, soft), p, s)) for p, s in rows]


def on_rigid_line(rows):
    """The upper block (E_soft) as slave on a rigid line at the lower block's top."""
    out = []
    for p, s in rows:
        up = shifted(rectangle_mesh(1.0, 0.5, 7, 4), 1.2, TOP)
        body = ElasticBody2D(up, youngs_modulus=E_SOFT, poisson_ratio=NU, prescribed_displacement=held(up, "top", (s, -p)))
        out.append(ContactLoadStep2D([body], [ContactPair2D((0, "bottom"), RigidSurface2D([[-1.0, TOP], [6.0, TOP]]))]))
    return out


def solve(kind, mu, data):
    """Run one of the four sliding solvers (kind small/large, mu None or MU) on a list of steps."""
    if kind == "small" and mu is None:
        return [solve_frictionless_contact_2d(data[0].bodies, data[0].contact_pairs, plane="strain")]
    if kind == "small":
        return solve_frictional_contact_2d(data, plane="strain", friction_coefficient=mu).steps
    if mu is None:
        return solve_large_sliding_contact_2d(data, plane="strain").steps
    return solve_large_sliding_frictional_contact_2d(data, plane="strain", friction_coefficient=mu).steps


def rows_of(kind):
    return SMALL if kind == "small" else LARGE


def normal(step, body=1):
    """The slave body's normal contact force per depth (N/m), upward positive."""
    return float(np.asarray(step.contact_force_per_depth[body])[:, 1].sum())


def scaled(step, body=1):
    """F^ = F_y / (E_soft press): the normalised normal force."""
    return normal(step, body) / (E_SOFT * PRESS)


def old_constant(systems, pairs):
    """The constant before this change: the largest modulus of all bodies, the same for every pair."""
    shortest = min(float(pr["_length"].min()) for pr in pairs)
    longest = max(float(pr["_length"].sum()) for pr in pairs)
    return np.full(len(pairs), max(s["e_max"] for s in systems) / (shortest * longest))


SOLVERS = [("small", None), ("small", MU), ("large", None), ("large", MU)]
SOLVER_IDS = ["small", "small_mu", "large", "large_mu"]


@pytest.mark.parametrize("kind,mu", SOLVERS, ids=SOLVER_IDS)
@pytest.mark.parametrize("soft", ["slave", "master"])
def test_n1_every_ratio_and_side_settles(kind, mu, soft):
    """N1: every ratio from 1 to 1e6 settles within 50 iterations a row (a ContactConvergenceError would fail here)."""
    for ratio in RATIOS:
        for st in solve(kind, mu, steps(ratio, soft, rows_of(kind))):
            assert st.iterations <= contact2d.MAX_ITERATIONS


def _finite(mu, data):
    run = (solve_finite_strain_contact_2d(data) if mu is None
           else solve_finite_strain_frictional_contact_2d(data, friction_coefficient=mu))
    return run.steps


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore::galerkin.contact2d.ContactStepEquilibriumWarning")
@pytest.mark.parametrize("mu", [None, MU], ids=["frictionless", "frictional"])
@pytest.mark.parametrize("soft", ["slave", "master"])
def test_n1_the_press_force_agrees_across_the_solvers(mu, soft):
    """N1 agreement: after the press, small sliding, large sliding and finite strain (where it settles) agree within
    1e-3 at every ratio (the strain is 4e-4; finite strain differs from small strain by about that)."""
    for ratio in RATIOS:
        forces = [normal(solve(kind, mu, steps(ratio, soft, rows_of(kind)))[0]) for kind in ("small", "large")]
        try:
            forces.append(normal(_finite(mu, steps(ratio, soft, FINITE))[0]))
        except ContactConvergenceError:
            pass                                # F: recorded on the page, no gate here
        assert max(forces) - min(forces) <= 1e-3 * max(abs(f) for f in forces), (ratio, forces)


@pytest.mark.parametrize("kind,mu", SOLVERS, ids=SOLVER_IDS)
def test_n1b_a_softer_slave_approaches_the_rigid_line(kind, mu):
    """N1b, softer body as slave: F^ against the same slave on a rigid line, in every row: at 1e6 within 1e-4, and
    smaller than at 1e2."""
    ref = [scaled(st, 0) for st in solve(kind, mu, on_rigid_line(rows_of(kind)))]

    def gap(ratio):
        got = [scaled(st) for st in solve(kind, mu, steps(ratio, "slave", rows_of(kind)))]
        return max(abs(g - r) / abs(r) for g, r in zip(got, ref))
    far, near = gap(1e6), gap(1e2)
    assert far <= 1e-4 and far < near, (far, near)


@pytest.mark.parametrize("kind,mu", SOLVERS, ids=SOLVER_IDS)
def test_n1b_a_softer_master_settles_to_one_answer(kind, mu):
    """N1b, softer body as master: |F^(1e6) - F^(1e5)| / F^(1e6) <= 1e-4 in every row."""
    a, b = ([scaled(st) for st in solve(kind, mu, steps(r, "master", rows_of(kind)))] for r in (1e6, 1e5))
    assert max(abs(x - y) / abs(x) for x, y in zip(a, b)) <= 1e-4


STEEL, SOFT_PAIR = 2e11, 2e7


def side_by_side(soft_lower, rows, alone=False):
    """Steel on steel at x = 0 and, at x = 10, an upper block of SOFT_PAIR on a lower block of soft_lower; alone keeps
    only the second pair."""
    data = []
    for p, s in rows:
        b2, p2 = blocks(soft_lower, SOFT_PAIR, p, s, x0=10.0)
        if alone:
            data.append(ContactLoadStep2D(b2, p2))
            continue
        b1, _ = blocks(STEEL, STEEL, p, s)
        data.append(ContactLoadStep2D(b1 + b2, [ContactPair2D((1, "bottom"), (0, "top")),
                                                ContactPair2D((3, "bottom"), (2, "top"))]))
    return data


def frictional(kind, mu, data):
    fn = solve_frictional_contact_2d if kind == "small" else solve_large_sliding_frictional_contact_2d
    return fn(data, plane="strain", friction_coefficient=mu).steps


N2_GATE = {"small": 1e-12, "large": 1e-9}


@pytest.mark.parametrize("soft_lower", [SOFT_PAIR, STEEL], ids=["soft_pair", "soft_slave_on_steel"])
@pytest.mark.parametrize("mu", [0.0, MU], ids=["mu0", "mu"])
@pytest.mark.parametrize("kind", ["small", "large"])
def test_n2_a_steel_pair_beside_a_soft_pair(kind, mu, soft_lower):
    """N2: both pairs settle, and the soft pair's normal force equals that of the soft pair solved alone (1e-12 small
    sliding, direct solves; 1e-9 large sliding, whose geometry stop is 1e-10 of the largest displacement of all
    bodies, a scale common to the pairs: a miss would point to that scale, not to c)."""
    rows = rows_of(kind)
    both = frictional(kind, mu, side_by_side(soft_lower, rows))
    alone = frictional(kind, mu, side_by_side(soft_lower, rows, alone=True))
    for b, a in zip(both, alone):
        assert abs(normal(b, 3) - normal(a, 1)) <= N2_GATE[kind] * abs(normal(a, 1))


@pytest.mark.parametrize("soft_lower", [SOFT_PAIR, STEEL], ids=["soft_pair", "soft_slave_on_steel"])
def test_n2_the_old_constant_fails(soft_lower, monkeypatch):
    """N2 fault injection (as registered): with the old constant the small-sliding frictional solver does not settle."""
    monkeypatch.setattr(contact2d, "_active_set_constant", old_constant)
    with pytest.raises(ContactConvergenceError):
        frictional("small", MU, side_by_side(soft_lower, SMALL))


@pytest.mark.parametrize("kind,mu", SOLVERS, ids=SOLVER_IDS)
@pytest.mark.parametrize("soft", ["slave", "master"])
def test_c3_ratio_1_is_bit_identical_to_the_old_constant(kind, mu, soft, monkeypatch):
    """C3: with equal moduli the pair's c is the old c, so every field is the same to the bit."""
    new = solve(kind, mu, steps(1.0, soft, rows_of(kind)))
    monkeypatch.setattr(contact2d, "_active_set_constant", old_constant)
    old = solve(kind, mu, steps(1.0, soft, rows_of(kind)))
    for a, b in zip(new, old):
        assert a.iterations == b.iterations
        for f in ("displacement", "contact_force_per_depth", "reaction_force_per_depth"):
            for x, y in zip(getattr(a, f), getattr(b, f)):
                assert np.array_equal(x, y)


def development_blocks(e_lower, e_upper, rows):
    """The development geometry, where these finite-strain failures were found: lower 3 x 0.5 (21 x 3), upper
    1 x 0.5 (5 x 4) at x = 1."""
    out = []
    for p, s in rows:
        low = rectangle_mesh(3.0, 0.5, 21, 3)
        up = shifted(rectangle_mesh(1.0, 0.5, 5, 4), 1.0, 0.5)
        out.append(ContactLoadStep2D(
            [ElasticBody2D(low, youngs_modulus=e_lower, poisson_ratio=NU, prescribed_displacement=held(low, "bottom", (0, 0))),
             ElasticBody2D(up, youngs_modulus=e_upper, poisson_ratio=NU, prescribed_displacement=held(up, "top", (s, -p)))],
            [ContactPair2D((1, "bottom"), (0, "top"))]))
    return out


HINT = "making the softer body the slave helps up to a ratio of about 1e3"


@pytest.mark.slow
def test_f_a_stiffer_slave_names_the_way_out():
    """F: finite strain, a slave 100 times stiffer than its master, does not settle; the error says why and names the
    way out, without promising more than a ratio of about 1e3 (measured: a softer slave fails from 1e4 here)."""
    with pytest.raises(ContactConvergenceError, match=HINT) as err:
        solve_finite_strain_contact_2d(development_blocks(E_SOFT, 1e2 * E_SOFT, [(1e-3, 0.0), (1e-3, 0.01)]))
    assert "contact pair 0 has a slave body stiffer than its master body" in str(err.value)


@pytest.mark.slow
def test_f_a_softer_slave_does_not_name_it():
    """F: a softer slave that does not settle (friction, ratio 1e5) gets no such hint: the slave is already the softer
    body."""
    with pytest.raises(ContactConvergenceError) as err:
        solve_finite_strain_frictional_contact_2d(development_blocks(1e5 * E_SOFT, E_SOFT, [(5e-4, 0.0), (1e-3, 0.0)]),
                                                  friction_coefficient=MU)
    assert "slave body stiffer" not in str(err.value)
