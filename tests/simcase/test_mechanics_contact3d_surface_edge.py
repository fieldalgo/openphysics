# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONTACT-SURFACE-EDGE`` of ``mechanics.contact3d``: a slave node beside its rigid surface and on or behind the
surface's continuation at some row.

Checks registered before the implementation (2026-12-24, reviewed): E1 the warning fires on (a) a block on a plane
carried 18 mm off it in small sliding, at the rows and with the counts a count made here gives; (b) the same in large
sliding with the reach fault of an earlier code put back, at the rows whose force falls short and not at those whose
force is complete; (c) a tilted plane; (e) it stays silent when the plane is carried off lowered (every node beside but
in front); E2 none of these warns without the check; and --strict counts it. Two changes made after the
implementation was first run, both reported: a node the row has in contact counts as on the continuation (the solve
leaves it about 1e-10 m from it, beyond the registered 1e-9 of the extent, so the registered test flagged in-contact
nodes by the sign of round-off); and the registered sphere case (d), a sphere dragged with the reach fault, cannot
warn, since the cap moves with the sphere and the contact stays over its cells: the sphere branch is checked here on
its geometry instead.
"""
import copy
import json
import re

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, mechanics_nonlinear3d as kind, run  # noqa: E402
from simcase.cli import main  # noqa: E402

import test_mechanics_contact3d_large_sliding as ls  # noqa: E402

FACTORS = [0.2, 0.4, 0.6, 0.8, 1.0]
EDGE = "W-CONTACT-SURFACE-EDGE"


def carried(sliding, displacement, normal=(0, 0, 1)):
    """The block of the large-sliding tests, mu 0.3, held at its top, on a plane moved by its own displacement."""
    entry = ls.plane_entry([(0, 0, 0)], None, (0.0, 0.0, 0.0), mu=0.3)
    entry["load_path"] = {"load_factor": {"values": FACTORS}}
    entry["contact"]["base"]["rigid_plane"].update(displacement=list(displacement), normal=list(normal))
    data = ls.block_document(entry)
    data["physics"]["slide"]["sliding"] = sliding
    return data


def edge_notes(result):
    return [d for d in result.doc.diagnostics if d.code == EDGE]


def rows_named(message):
    return [int(k) for k in re.findall(r"(\d+) \(\d+ of \d+ nodes", message)]


def counted_here(result, displacement):
    """Per row, the slave nodes beside the plane z = factor * dz, x in its square moved by factor * dx: outside the
    square's x-y range and below the plane or in contact."""
    data = result.doc.si["physics"]["slide"]
    d = np.array([float(v) for v in data["contact"]["base"]["rigid_plane"]["displacement"]])
    square = np.asarray(result.rigid["base"][0])
    arrays = result.arrays()
    ids = arrays["contact_node_ids"]
    x = np.asarray(result.mesh.nodes)[ids]
    extent = float(np.ptp(np.asarray(result.mesh.nodes), axis=0).max())
    out = []
    for k, f in enumerate(FACTORS):
        q = x + arrays["displacement"][k][ids] - f * d
        side = max(float(np.ptp(square[:, 0])), float(np.ptp(square[:, 1]))) * 1e-9
        outside = ((q[:, 0] < square[:, 0].min() - side) | (q[:, 0] > square[:, 0].max() + side)
                   | (q[:, 1] < square[:, 1].min() - side) | (q[:, 1] > square[:, 1].max() + side))
        c = result.engine.steps[k].contact[0]           # the row's own states (the saved state is the last row's)
        on = result.bodies[0][1][np.asarray(c.nodes)[np.asarray(c.state) > 0]]
        behind = (q[:, 2] <= 1e-9 * extent) | np.isin(ids, on)
        out.append(int(np.count_nonzero(outside & behind)))
    return out


def test_e1a_small_sliding_off_the_plane_warns_at_the_rows_counted_here():
    result = run(Document.from_dict(carried("small", ["-18 mm", "0 mm", "0.003 mm"])), verbose=False)
    notes = edge_notes(result)
    assert [n.path for n in notes] == ["physics.slide.contact.base"]
    assert "small sliding pairs the surfaces in the reference" in notes[0].message
    counts = counted_here(result, None)
    assert rows_named(notes[0].message) == [k for k, n in enumerate(counts) if n]
    for k, n in enumerate(counts):
        if n:
            assert f"{k} ({n} of 74 nodes" in notes[0].message
    assert counts[-1] == 65                       # the block wholly beside it, its 9 lifted trailing nodes not counted
    # the result is the reference pairing's: the force is that of a plane without an edge
    assert [round(float(s.contact[0].contact_force[2]), 2) for s in result.engine.steps] == [6.61, 13.22, 19.83,
                                                                                              26.44, 33.05]


def test_e1b_large_sliding_with_the_old_reach_fault_warns_where_the_force_falls(monkeypatch):
    original = kind._reach
    monkeypatch.setattr(kind, "_reach", lambda slave, rows, moves, margin: original(
        slave, [(s, np.zeros(3)) for s, _t in rows], moves, margin))
    result = run(Document.from_dict(carried("large", ["-18 mm", "0 mm", "0.003 mm"])), verbose=False)
    force = [float(s.contact[0].contact_force[2]) for s in result.engine.steps]
    complete = [6.61 * (k + 1) for k in range(5)]
    short = [k for k in range(5) if force[k] < 0.999 * complete[k]]
    assert short == [2, 3, 4]
    notes = edge_notes(result)
    assert len(notes) == 1 and rows_named(notes[0].message) == short
    assert "the force of the whole pair is not reliable in these rows" in notes[0].message
    unpaired = [74 - len(s.contact[0].nodes) for s in result.engine.steps]
    assert unpaired == [0, 0, 24, 74, 74] and "2 (33 of 74" in notes[0].message   # 33 beside, 9 of them still paired


def test_e1b_the_same_path_with_the_reach_as_it_is_is_silent():
    result = run(Document.from_dict(carried("large", ["-18 mm", "0 mm", "0.003 mm"])), verbose=False)
    assert not edge_notes(result)


def test_e1c_a_tilted_plane_warns():
    result = run(Document.from_dict(carried("small", ["-18 mm", "0 mm", "0.003 mm"], normal=(0, 0.002, 1))),
                 verbose=False)
    notes = edge_notes(result)
    assert len(notes) == 1 and rows_named(notes[0].message) == [1, 2, 3, 4]


def test_e1e_carried_off_lowered_is_silent():
    result = run(Document.from_dict(carried("small", ["-18 mm", "0 mm", "-0.01 mm"])), verbose=False)
    assert not edge_notes(result)
    assert all(float(np.linalg.norm(s.contact[0].contact_force)) == 0.0 for s in result.engine.steps)


def test_the_sphere_branch_on_its_geometry():
    """A cap of two cells (four triangles) of a sphere R 1 centred at z = 1 over a face normal to z: a point inside the
    ball outside the cells is beside; one inside the ball on the edge the two cells share is not; one outside the ball
    is not; an active one just outside the ball beside the cells is."""
    xs, ys = [-0.2, 0.0, 0.2], [-0.1, 0.1]
    grid = np.array([[x, y, 1 - np.sqrt(1 - x * x - y * y)] for x in xs for y in ys])
    tri = np.array([[0, 2, 3], [0, 3, 1], [2, 4, 5], [2, 5, 3]])
    entry = {"center": [0.0, 0.0, 1.0], "radius": 1.0}
    points = np.array([[0.5, 0.0, 0.2],            # inside the ball, beyond the cells
                       [0.0, 0.0, 0.01],           # inside the ball, on the shared edge x = 0
                       [0.5, 0.0, -0.1],           # outside the ball
                       [0.5, 0.0, 1 - np.sqrt(1 - 0.25) - 1e-6]])   # just in front of the sphere, but active
    got = kind._beside(points, grid, tri, "rigid_sphere", entry, np.zeros(3), 1.0,
                       np.array([False, False, False, True]))
    assert got.tolist() == [True, False, False, True]


def test_e2_without_the_check_none_warns(monkeypatch):
    monkeypatch.setattr(kind, "_edge_notes", lambda *args, **kwargs: None)
    result = run(Document.from_dict(carried("small", ["-18 mm", "0 mm", "0.003 mm"])), verbose=False)
    assert not edge_notes(result) and not [d for d in result.doc.diagnostics if d.code.startswith("W-CONTACT")]


@pytest.mark.filterwarnings("ignore")
def test_strict_counts_it_and_accept_lets_it_pass(tmp_path):
    tree = carried("small", ["-18 mm", "0 mm", "0.003 mm"])
    got, summary = ls.strict_run(copy.deepcopy(tree), tmp_path / "plain", "--strict")
    assert got == 3 and [d["code"] for d in summary["diagnostics"] if d["severity"] == "warning"] == [EDGE]
    tree["physics"]["slide"]["accept"] = {EDGE: ls.REASON}
    got, summary = ls.strict_run(tree, tmp_path / "accepted", "--strict")
    assert got == 0
    assert json.dumps([d["acknowledged"] for d in summary["diagnostics"] if d["code"] == EDGE]) == json.dumps([ls.REASON])
