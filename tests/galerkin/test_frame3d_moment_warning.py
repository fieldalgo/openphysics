# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Frame buckling leaves out the geometric terms of bending and twisting moments, and says so where they could matter:
the L-shaped strip of Code_Aster SSLL105 (it buckles at 0.680 N and 1.088 N), and frames for which they cannot."""
import warnings

import numpy as np
import pytest
from galerkin.frame3d import (
    FrameMomentWarning,
    Member,
    circle_section,
    rectangle_section,
    solve_frame_buckling_3d,
)

E, NU = 71240e6, 0.31
SAYS = "leaves their geometric terms out"


def strip(parts=10, leg=0.24):
    along = [(leg*k/parts, 0, 0) for k in range(parts + 1)] + [(leg, -leg*k/parts, 0) for k in range(1, parts + 1)]
    section = rectangle_section(width=0.030, height=0.0006, poisson_ratio=NU)
    return np.array(along), [Member(k, k + 1, section=section, youngs_modulus=E, shear_modulus=E/2/(1 + NU),
                                    orientation=(1, 1, 0)) for k in range(2*parts)]


def column(parts=8, length=2.0, section=None):
    section = section or circle_section(radius=0.01, poisson_ratio=0.3)
    return np.array([(0, 0, length*k/parts) for k in range(parts + 1)]), [
        Member(k, k + 1, section=section, youngs_modulus=2e11, shear_modulus=8e10, orientation=(1, 0, 0))
        for k in range(parts)]


def factor(model, load, **more):
    nodes, members = model
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_frame_buckling_3d(nodes, members, held={0: "clamped"}, force={len(nodes) - 1: load}, **more)
    assert all(w.category is FrameMomentWarning and SAYS in str(w.message) for w in caught) and len(caught) <= 1
    return float(r.load_factor[0]), bool(caught)


def test_the_l_shaped_strip_warns_or_says_so_in_the_refusal():
    value, warned = factor(strip(), (-1.0, 0, 0))
    assert warned and 1.6 < value < 1.7                                         # 0.680 N with the terms left out
    with pytest.raises(ValueError, match=f"nothing to buckle.*{SAYS}|do not buckle the frame.*{SAYS}"):
        solve_frame_buckling_3d(*strip(), held={0: "clamped"}, force={20: (1.0, 0, 0)})


def test_pure_compression_and_small_moments_do_not_warn():
    plain, warned = factor(column(), (0, 0, -1.0))
    assert not warned
    assert factor(column(), (1e-4, 0, -1.0)) == (pytest.approx(plain, rel=1e-6), False)
    assert factor(column(), (0.3, 0, -1.0))[1]                                  # the same column, bent
    with pytest.raises(ValueError) as refusal:
        solve_frame_buckling_3d(*column(), held={0: "clamped"}, force={8: (0, 0, 1.0)})
    assert SAYS not in str(refusal.value) and "nothing to buckle" in str(refusal.value)


def test_twist_alone_warns():
    nodes, members = column()
    with pytest.warns(FrameMomentWarning):
        solve_frame_buckling_3d(nodes, members, held={0: "clamped"}, force={8: (0, 0, -1.0)}, moment={8: (0, 0, 2.0)})
