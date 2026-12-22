# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Post hoc correction (registered after review): the mechanism test and the solves of galerkin.frame3d do not
depend on the unit of length.

One frame at lengths scaled by 1e-5, 1e-3, 1 and 1e3, with the loads scaled as E L^2, gives the same dimensionless
displacement u/L, rotation, frequency f L sqrt(rho/E) and load factor to 1e-9; true mechanisms are refused at every
scale; good frames of many members (the dense and the sparse factorization) are not."""

import numpy as np
import pytest

from galerkin.frame3d import (Member, circle_section, solve_frame_3d, solve_frame_buckling_3d,
                              solve_frame_modes_3d)

E, NU, RHO = 160e9, 0.3, 7800.0
G = E / (2 * (1 + NU))
SCALES = (1e-5, 1e-3, 1.0, 1e3)


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-300))


def space_frame(scale, divisions=8):
    """A column, a beam and an arm out of plane, each in ``divisions`` members, circle section r = 0.01 L."""
    corners = scale * np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.2, 0.0, 1.0], [1.2, 0.8, 1.0]])
    orient = [(1.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.0, 0.0, 1.0)]
    sec = circle_section(radius=0.01 * scale, poisson_ratio=NU)
    nodes, members = [corners[0]], []
    for leg in range(3):
        for k in range(1, divisions + 1):
            nodes.append(corners[leg] + (corners[leg + 1] - corners[leg]) * k / divisions)
            members.append(Member(len(nodes) - 2, len(nodes) - 1, section=sec, youngs_modulus=E, shear_modulus=G,
                                  mass_density=RHO, orientation=orient[leg]))
    return np.array(nodes), members, len(nodes) - 1


@pytest.fixture(scope="module")
def solved():
    out = {}
    for scale in SCALES:
        nodes, members, tip = space_frame(scale)
        p = 1e-6 * E * scale ** 2
        static = solve_frame_3d(nodes, members, held={0: "clamped"},
                                force={tip: (0.3 * p, -0.5 * p, -p)}, moment={tip: (0.0, 0.2 * p * scale, 0.0)})
        modes = solve_frame_modes_3d(nodes, members, held={0: "clamped"}, mode_count=4)
        buckling = solve_frame_buckling_3d(nodes, members, held={0: "clamped"}, force={4: (0.0, 0.0, -p)},
                                           mode_count=2)
        out[scale] = (static, modes, buckling)
    return out


@pytest.mark.parametrize("scale", SCALES)
def test_the_same_frame_at_every_scale(solved, scale):
    ref_s, ref_m, ref_b = solved[1.0]
    s, m, b = solved[scale]
    assert rel(s.displacement / scale, ref_s.displacement) <= 1e-9
    assert rel(s.rotation, ref_s.rotation) <= 1e-9
    assert rel(s.bending_moment / scale ** 3, ref_s.bending_moment) <= 1e-9
    wave = np.sqrt(RHO / E)
    assert rel(m.frequency * scale * wave, ref_m.frequency * wave) <= 1e-9
    assert rel(b.load_factor, ref_b.load_factor) <= 1e-9


def _free(scale):
    nodes, members, tip = space_frame(scale, 2)
    return dict(nodes=nodes, members=members, held={}, force={tip: (0.0, 0.0, -1.0)})


def _hinge_chain(scale):
    """Three collinear hinges: pinned ends and a hinge (ry, rz released) in the middle."""
    sec = circle_section(radius=0.02 * scale, poisson_ratio=NU)
    nodes = scale * np.array([[0.0, 0, 0], [0.5, 0, 0], [1.0, 0, 0]])
    members = [Member(0, 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0),
                      released=(("ry", "end"), ("rz", "end"))),
               Member(1, 2, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0))]
    return dict(nodes=nodes, members=members, held={0: "pinned", 2: "pinned"}, force={1: (0.0, 0.0, -1.0)})


def _truss_square(scale):
    """A pin-jointed square without a diagonal: it shears freely in its plane."""
    sec = circle_section(radius=0.02 * scale, poisson_ratio=NU)
    nodes = scale * np.array([[0.0, 0, 0], [1.0, 0, 0], [1.0, 1.0, 0], [0.0, 1.0, 0]])
    members = [Member(a, b, section=sec, youngs_modulus=E, kind="truss") for a, b in ((0, 1), (1, 2), (2, 3), (3, 0))]
    return dict(nodes=nodes, members=members, held={0: ("ux", "uy", "uz"), 1: ("uy", "uz"), 2: ("uz",), 3: ("uz",)},
                force={2: (1.0, 0.0, 0.0)})


@pytest.mark.parametrize("scale", SCALES)
@pytest.mark.parametrize("frame", [_free, _hinge_chain, _truss_square])
def test_true_mechanisms_are_refused_at_every_scale(frame, scale):
    case = frame(scale)
    with pytest.raises(ValueError, match="mechanism"):
        solve_frame_3d(case["nodes"], case["members"], held=case["held"], force=case["force"])


@pytest.mark.parametrize("scale", (1e-5, 1.0))
@pytest.mark.parametrize("count", (100, 600))
def test_many_slender_members_are_not_refused(count, scale):
    """100 members (600 unknowns, dense) and 600 members (3600 unknowns, sparse) of a cantilever, L/r = 1e3:
    the tip deflection is the one-member value, which is nodally exact. The bound is that of rounding: the scaled
    stiffness of a chain of n members still has a condition number near n^4 (up to 2.7e-6 measured at 600 members)."""
    sec = circle_section(radius=1e-3 * scale, poisson_ratio=NU)

    def tip(n):
        nodes = np.array([[scale * i / n, 0.0, 0.0] for i in range(n + 1)])
        members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0))
                   for i in range(n)]
        return solve_frame_3d(nodes, members, held={0: "clamped"}, force={n: (0.0, 0.0, -1e-9 * E * scale ** 2)}) \
            .displacement[n, 2]

    assert rel(tip(count), tip(1)) <= 1e-4


def test_a_mechanism_on_the_sparse_path_is_named():
    """600 members (3600 unknowns, the sparse factorization) held only at one node: three free rotations."""
    sec = circle_section(radius=1e-3, poisson_ratio=NU)
    n = 600
    nodes = np.array([[i / n, 0.0, 0.0] for i in range(n + 1)])
    members = [Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0, 1, 0))
               for i in range(n)]
    with pytest.raises(ValueError, match=r"mechanism or not supported enough: 3 free motion\(s\)"):
        solve_frame_3d(nodes, members, held={0: ("ux", "uy", "uz")}, force={n: (0.0, 0.0, -1.0)})
