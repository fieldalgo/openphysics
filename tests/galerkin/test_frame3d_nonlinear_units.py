# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d.solve_frame_3d_nonlinear: the same dome in m and in mm.

A shallow lattice dome of steel tubes (3 rings, 7 ribs, rise 1.0 m, span 10 m, pinned at its base ring, 50 kN down
at the apex with 1 % sideways), arc length with the default steps. Both paths pass a bifurcation near load factor
1.589 that the bisection cannot place to 1e-6 L_c, and both warn with the bracket reached. That warning gives the
bracket's width in units of L_c (the mean member length), not in the model's length unit. Near such a point the
Newton iteration counts are set by rounding (the tangent is nearly singular), so where the bisection stops, and the
steps that follow, may differ between the two units and between kernels; the states up to it are the same.
"""
import math
import re
import warnings

import numpy as np

from galerkin.frame3d import Member, solve_frame_3d_nonlinear, tube_section


def _dome(unit):
    rings, ribs, span, rise = 3, 7, 10.0, 1.0
    nodes = [(0.0, 0.0, rise)]
    for r in range(1, rings + 1):
        rad = 0.5 * span * r / rings
        z = rise * (1.0 - (rad / (0.5 * span)) ** 2)
        nodes += [(rad * math.cos(2 * math.pi * k / ribs), rad * math.sin(2 * math.pi * k / ribs), z)
                  for k in range(ribs)]
    nodes = np.array(nodes) * unit
    sec = tube_section(tube_outer_radius=0.05 * unit, tube_inner_radius=0.045 * unit, poisson_ratio=0.3)
    ring = lambda r, k: 1 + (r - 1) * ribs + (k % ribs)
    pairs = [(0, ring(1, k)) for k in range(ribs)]
    pairs += [(ring(r, k), ring(r + 1, k)) for k in range(ribs) for r in range(1, rings)]
    pairs += [(ring(r, k), ring(r, k + 1)) for r in range(1, rings + 1) for k in range(ribs)]
    members = [Member(a, b, section=sec, youngs_modulus=2.1e11 / unit ** 2, shear_modulus=8.1e10 / unit ** 2,
                      orientation=(0.0, 0.0, 1.0) if abs(nodes[b, 2] - nodes[a, 2]) < 0.9 * np.linalg.norm(
                          nodes[b] - nodes[a]) else (1.0, 0.0, 0.0)) for a, b in pairs]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return solve_frame_3d_nonlinear(nodes, members, held={ring(rings, k): "pinned" for k in range(ribs)},
                                        force={0: (500.0, 0.0, -5.0e4)}, control="arc_length",
                                        arc_length={"max_steps": 40})


def test_the_unplaced_bracket_is_given_in_units_of_l_c_in_m_and_in_mm():
    runs = {unit: _dome(unit) for unit in (1.0, 1000.0)}
    np.testing.assert_allclose(runs[1.0].load_factor, runs[1000.0].load_factor, rtol=1e-9, atol=1e-12)   # 0 to 40
    width = re.compile(r"the bracket reached, (\S+) L_c in scaled displacement")
    for unit, r in runs.items():
        lc = _lc(unit)
        (text,) = [w for w in r.warnings if "could not be placed" in w]
        (point,) = [p for p in r.critical_points if not p.refined]
        found = width.search(text)
        assert found, text
        assert found.group(1) == f"{point.bracket_width / lc:.3g}"          # the record is a model length
        assert 1e-6 < float(found.group(1)) < 1e-1


def _lc(unit):
    """L_c of the dome: the mean member length."""
    rings, ribs, span, rise = 3, 7, 10.0, 1.0
    pts = [(0.0, 0.0, rise)]
    for r in range(1, rings + 1):
        rad = 0.5 * span * r / rings
        z = rise * (1.0 - (rad / (0.5 * span)) ** 2)
        pts += [(rad * math.cos(2 * math.pi * k / ribs), rad * math.sin(2 * math.pi * k / ribs), z) for k in range(ribs)]
    pts = np.array(pts) * unit
    ring = lambda r, k: 1 + (r - 1) * ribs + (k % ribs)
    pairs = [(0, ring(1, k)) for k in range(ribs)]
    pairs += [(ring(r, k), ring(r + 1, k)) for k in range(ribs) for r in range(1, rings)]
    pairs += [(ring(r, k), ring(r, k + 1)) for r in range(1, rings + 1) for k in range(ribs)]
    return float(np.mean([np.linalg.norm(pts[b] - pts[a]) for a, b in pairs]))
