# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.magnetic_force against the stored independent scikit-fem value for I1 (a magnet above an iron block).

I1 (registered before both tools' values): a 4 x 2 mm magnet (B_r = (0, 1.2) T, mu_rec = 1.05) at
x in [-2, 2], y in [0.5, 2.5] mm, 0.5 mm above an 8 x 2 mm block with mu_r = 1000 at y in [-2, 0] mm, in the
box [-20, 20]^2 mm with A = 0 on every side; the quantity is F_y on the magnet (N/m). Criterion 5: the two
tools' extrapolated values agree to 5e-4 relative. The stored record is a different discretization (its own
meshes, moved-mesh virtual work, P2 Richardson value ``Fy_reference``).

galerkin's series (the one reported before the record was opened): a structured grid with every material
edge on a grid line, 0.5 mm cells in the core [-5, 5] x [-3, 3.5] mm graded by 1.3 outwards (cells capped at
4 mm), grid lines bisected k = 0..5 times; P1, the shell force (discrete virtual work) with shells of 0.2 and
0.4 mm inside the 0.5 mm air gap; Richardson with p = 2 over the last two levels. The registration fixed
the levels (k = 0..5) and has no rule on run time; the full series takes about three minutes, so it is
marked slow (a post-hoc choice for run time only, the levels are unchanged). A fast test asserts the record
and reports one coarse level.
"""
import json
from pathlib import Path

import numpy as np
import pytest

import crosscheck
from reference_loader import load_reference
from galerkin.magnetostatics import magnetic_force, solve_magnetostatics
from test_magnetostatics_solver import grid

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
MM = 1e-3
SHELLS = (0.2, 0.4)


def record():
    return load_reference(HERE / "magnetostatics_force_i1.json")


def _axis(lo, hi, breaks, fine=0.5, growth=1.3, largest=4.0):
    """Grid lines in mm: uniform ``fine`` between the breakpoints, graded geometrically to the box."""
    b = sorted(breaks)
    core = [b[0]]
    for a, c in zip(b[:-1], b[1:]):
        core += list(np.linspace(a, c, int(round((c - a)/fine)) + 1)[1:])

    def grow(start, end):
        points, h, x, sign = [], fine, start, np.sign(end - start)
        while abs(end - x) > 1e-12:
            h = min(h*growth, largest)
            x = x + sign*h
            if sign*(x - end) > -0.5*h:
                x = end
            points.append(x)
        return points
    return np.array(sorted(set(grow(b[0], lo)) | set(core) | set(grow(b[-1], hi))))


def i1_mesh(k, half=20.0):
    xs = _axis(-half, half, [-5, -4, -2, 2, 4, 5])
    ys = _axis(-half, half, [-3, -2, 0, 0.5, 2.5, 3.5])
    for _ in range(k):
        xs = np.sort(np.concatenate([xs, (xs[:-1] + xs[1:])/2]))
        ys = np.sort(np.concatenate([ys, (ys[:-1] + ys[1:])/2]))

    def region(x, y):
        x, y = x/MM, y/MM
        magnet = (np.abs(x) < 2) & (y > 0.5) & (y < 2.5)
        iron = (np.abs(x) < 4) & (y > -2) & (y < 0)
        return np.where(magnet, 1, np.where(iron, 2, 0))
    return grid(xs*MM, ys*MM, region, ["air", "magnet", "iron"])


def force(k):
    result = solve_magnetostatics(i1_mesh(k), relative_permeability={"air": 1.0, "iron": 1000.0},
                                  permanent_magnet={"magnet": ((0.0, 1.2), 1.05)},
                                  prescribed_magnetic_vector_potential={s: 0.0 for s in ("left", "right", "bottom", "top")})
    return [magnetic_force(result, body="magnet", thickness=t*MM).force_per_depth[1] for t in SHELLS]


def test_stored_i1_record_and_a_coarse_report(record_property):
    ref = record()
    rec, inputs = ref.record, ref.inputs
    assert rec["comparison"] == "different-discretization"
    assert rec["consumers"] == ["tests/galerkin/test_crosscheck_magnetostatics_force.py"]
    assert inputs["magnet_m"] == [-0.002, 0.002, 0.0005, 0.0025] and inputs["B_r_T"] == [0.0, 1.2]
    assert inputs["mu_rec"] == 1.05 and inputs["iron_m"] == [-0.004, 0.004, -0.002, 0.0]
    assert inputs["iron_mu_r"] == 1000.0 and inputs["domain_m"] == [-0.02, 0.02, -0.02, 0.02]
    reference = float(np.asarray(ref.arrays["Fy_reference"]).reshape(-1)[0])
    assert reference < 0
    assert np.asarray(ref.arrays["Fy_virtual_work_P2"]).shape == (5,)
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        coarse = force(2)
    difference = max(abs(f - reference)/abs(reference) for f in coarse)
    record_property("i1_coarse_k2", json.dumps(dict(galerkin=coarse, reference=reference, relative=difference)))
    crosscheck.emit(crosscheck.make_record(
        case=rec["case"], physics=rec["physics"], api="galerkin.magnetostatics.magnetic_force",
        discretization=dict(kind="P1 on one structured grid, level 2 (no extrapolation)", shells_mm=list(SHELLS)),
        tool="scikit-fem", tool_discretization=rec["references"][0]["discretization"],
        matched=rec["matched"], not_matched=rec["not_matched"],
        observables=[crosscheck.observable("F_y", "N/m", "largest |galerkin - stored P2 extrapolation| / |stored|",
                                           difference)],
        analytical_acceptance="tests/galerkin/test_magnetostatics_force.py; criterion 5 in the slow test here",
        stopwatch=stopwatch, stored=ref))


@pytest.mark.slow
def test_i1_criterion_5_extrapolated_values_agree(record_property):
    reference = float(np.asarray(record().arrays["Fy_reference"]).reshape(-1)[0])
    series = np.array([force(k) for k in range(6)])                       # (levels, shells)
    extrapolated = series[-1] + (series[-1] - series[-2])/3
    differences = np.abs(extrapolated - reference)/abs(reference)
    record_property("i1_criterion_5", json.dumps(dict(series=series.tolist(), extrapolated=extrapolated.tolist(),
                                                      reference=reference, relative=differences.tolist())))
    assert np.all(differences <= 5e-4), differences
