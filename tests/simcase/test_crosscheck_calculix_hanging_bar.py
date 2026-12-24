# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""SW7 (cad_document_v16.md section 19.7): the CAD path's self-weight against CalculiX's stored values.

A steel bar 10 x 10 x 100 mm, z up, Poisson's ratio 0.3, hangs under [0, 0, -g] from its top face, clamped: a case
without a closed answer (the clamp holds the lateral contraction, and its edges are singular). The reference is
CalculiX's, on its own C3D10 meshes at three levels, run with one thread (reference_values/calculix/
generate_hanging_bar.py): u_z at the free end's corners (0, 0, 0) and (W, W, 0), and the mean u_z over the free end.

Registered before the CAD path's values were computed: at element order 2 and h 2.5 and 1.25 mm, the three values
within 1e-3 of the magnitude of CalculiX's finest free-end mean. The allowance is twice the reference's own spread:
its two finest levels differ by up to 5.1e-4 of that magnitude, since the clamp's singular edges slow both tools'
convergence. Needs the pinned CAD worker and the compiled mesher; without them the test is skipped, not passed.
"""
from pathlib import Path

import numpy as np
import pytest

from reference_loader import load_reference

import test_studio_cad_self_weight as S

native = S.native
REFERENCE = load_reference(Path(__file__).parent / "reference_values/calculix/calculix_hanging_bar.json")


def end_mean(record):
    """The mean u_z over the free end z = 0 of an order 2 record: on each six-node triangle of that face the vertex
    shape functions integrate to 0 and the edge ones to a third of the area each (straight triangles)."""
    field = record["field"]
    nodes = S._unpack(field["nodes_m"], "<f8", 3)
    u = S._unpack(field["displacement_m"], "<f8", 3)
    edges = S._unpack(field["quadratic_edges"], "<u4", 2)
    index = {frozenset(map(int, e)): len(nodes) + k for k, e in enumerate(edges)}
    tets = S._unpack(field["tetrahedra"], "<u4", 4)
    total = area = 0.0
    for tet in tets:
        for face in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            c = [int(tet[k]) for k in face]
            if np.abs(nodes[c, 2]).max() > 1e-12:
                continue
            a = np.linalg.norm(np.cross(nodes[c[1]] - nodes[c[0]], nodes[c[2]] - nodes[c[0]])) / 2
            total += a / 3 * sum(u[index[frozenset(p)], 2] for p in ((c[0], c[1]), (c[1], c[2]), (c[0], c[2])))
            area += a
    assert abs(area - S.W * S.W) <= 1e-9 * S.W * S.W
    return total / area


@pytest.mark.parametrize("h", [2.5, 1.25])
def test_sw7_the_clamped_hanging_bar_matches_calculix(native, h):
    rows = np.asarray(REFERENCE.arrays["u_z_at_points"])
    reference = rows[-1]
    doc = S.hanging(2)
    doc["materials"] = [S.steel(nu=0.3)]
    doc["conditions"] = [dict(id="bc1", kind="fixed", faces=[S.BAR + "end"], unresolved=[])]
    record = S.run(doc, h)
    p, u = S.points(record["field"]), S._unpack(record["field"]["displacement_m"], "<f8", 3)
    at = lambda q: int(np.flatnonzero(np.linalg.norm(p - q, axis=1) < 1e-12)[0])
    ours = [u[at([0.0, 0.0, 0.0]), 2], u[at([S.W, S.W, 0.0]), 2], end_mean(record)]
    assert np.abs(np.array(ours) - reference).max() <= 1e-3 * abs(reference[2]), (ours, reference.tolist())
