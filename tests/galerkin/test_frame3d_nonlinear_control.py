# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_3d_nonlinear: outcomes of the path control that must not be silent.

- A mechanism is refused before the path starts, with ``solve_frame_3d``'s mechanism test and words, and a converged
  state whose tangent that test calls singular stops the path with the typed error.
"""
import math
import warnings

import numpy as np
import pytest

from galerkin.frame3d import (FrameNonlinearError, Member, rectangle_section, solve_frame_3d,
                              solve_frame_3d_nonlinear)

E, NU = 210e9, 0.3
G = E / (2 * (1 + NU))
MECHANISM = "the frame is a mechanism or not supported enough"


# ------------------------------------------------------------------------------------------- mechanisms

def pinned_inclined_beam():
    """A 4 m beam along (0.8, 0, 0.6), both ends pinned (free to twist), 5 kN at midspan."""
    axis = np.array([0.8, 0.0, 0.6])
    nodes = np.array([0.0 * axis, 2.0 * axis, 4.0 * axis])
    sec = rectangle_section(width=0.1, height=0.2, poisson_ratio=NU)
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0))
               for i in range(2)]
    return nodes, members, {0: "pinned", 2: "pinned"}, {1: (0.0, -5e3, 0.0)}


def test_a_beam_free_to_twist_is_refused_with_the_linear_words():
    nodes, members, held, force = pinned_inclined_beam()
    with pytest.raises(ValueError, match=MECHANISM) as linear:
        solve_frame_3d(nodes, members, held=held, force=force)
    with pytest.raises(FrameNonlinearError, match=MECHANISM) as info:
        solve_frame_3d_nonlinear(nodes, members, held=held, force=force, load_factors=[0.5, 1.0])
    assert "1 free motion(s)" in str(linear.value) and "1 free motion(s)" in str(info.value)
    assert info.value.path.load_factor.tolist() == [0.0]
    with pytest.raises(FrameNonlinearError, match=MECHANISM):
        solve_frame_3d_nonlinear(nodes, members, held=held, force=force, control="arc_length")


@pytest.mark.parametrize("inclination", np.linspace(0.0, math.pi, 7))
def test_an_unsupported_frame_under_balanced_loads_is_refused(inclination):
    """An unsupported L-shaped frame in a plane inclined about x, pulled by balanced forces at its two ends."""
    c, s = math.cos(inclination), math.sin(inclination)
    turn = np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])
    nodes = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.5, 0.0]]) @ turn.T
    sec = rectangle_section(width=0.1, height=0.2, poisson_ratio=NU)
    members = [Member(0, 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=tuple(turn[:, 2])),
               Member(1, 2, section=sec, youngs_modulus=E, shear_modulus=G, orientation=tuple(turn[:, 2]))]
    pull = (nodes[2] - nodes[0]) / np.linalg.norm(nodes[2] - nodes[0]) * 1e4
    force = {0: tuple(-pull), 2: tuple(pull)}
    with pytest.raises(ValueError, match=MECHANISM):
        solve_frame_3d(nodes, members, force=force)
    for control, options in (("load", dict(load_factors=[1.0, 2.0])), ("arc_length", {})):
        with pytest.raises(FrameNonlinearError, match=MECHANISM + r": 6 free motion\(s\)"):
            solve_frame_3d_nonlinear(nodes, members, force=force, control=control, **options)


def _column_count(load_factor):
    """A clamped column of 4 elements under an axial tip load: (outcome, message) at one load factor."""
    sec = rectangle_section(width=0.05, height=0.08, poisson_ratio=NU)
    nodes = np.c_[np.linspace(0.0, 3.0, 5), np.zeros((5, 2))]
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0))
               for i in range(4)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        try:
            r = solve_frame_3d_nonlinear(nodes, members, held={0: "clamped"}, force={4: (-1.0, 0.0, 0.0)},
                                         load_factors=[load_factor])
        except FrameNonlinearError as exc:
            return "raised", exc
    return int(r.negative_eigenvalue_count[-1]), None


def test_a_converged_state_with_a_singular_tangent_stops_the_path():
    """Bisection on the load factor to the column's first buckling load, by the negative-eigenvalue count. As the
    load closes on it, a state is reached whose tangent the mechanism test calls singular: the path stops there
    with the typed error, which carries that converged state, instead of continuing from a singular stiffness."""
    lo, hi = 1.0, 1e5
    assert _column_count(lo)[0] == 0 and _column_count(hi)[0] >= 1
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        outcome, exc = _column_count(mid)
        if outcome == "raised":
            break
        lo, hi = (mid, hi) if outcome == 0 else (lo, mid)
    else:
        pytest.fail(f"no state was called singular; the bracket closed at {lo!r}, {hi!r}")
    assert "singular by the linear solver's mechanism test" in str(exc) and MECHANISM in str(exc)
    assert exc.path.load_factor.tolist() == [0.0, mid]
