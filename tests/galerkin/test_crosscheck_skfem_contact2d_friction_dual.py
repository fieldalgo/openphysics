# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.contact2d frictional solves with dual multipliers against stored scikit-fem values (same discretisation).

The record reference_values/scikit-fem/contact2d_friction_dual_mortar.json holds an independent scikit-fem solve,
written separately from the written case definition and stored before the dual option of this engine existed:
scikit-fem's P1 stiffness and Puso-Laursen segmentation (repository commit be3e8121, not a PyPI release), dual test
functions psi_a = 2 N_a - N_b from scikit-fem's own facet basis values, the same written active-set rule. Cases: a
block on a rigid line inclined by 37 degrees, the Cattaneo-Mindlin load path of two bodies with nonmatching meshes
(four steps) and a two-material frictionless patch. Registered criterion: displacement, both multipliers and the
contact force within 1e-8 relative, and the same active and stick sets at every step.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

from reference_loader import load_reference
from galerkin.contact2d import (ContactLoadStep2D, ContactPair2D, ElasticBody2D, RigidSurface2D,
                                solve_frictional_contact_2d)
from galerkin.mesh import Mesh

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"


@pytest.fixture(scope="module")
def record():
    return load_reference(HERE / "contact2d_friction_dual_mortar.json")


def tensor(xs, ys):
    nx, ny = len(xs) - 1, len(ys) - 1
    gx, gy = np.meshgrid(xs, ys, indexing="xy")
    nodes = np.column_stack([gx.ravel(), gy.ravel()])
    nid = lambda i, j: j * (nx + 1) + i  # noqa: E731
    tris = [t for j in range(ny) for i in range(nx)
            for t in ([nid(i, j), nid(i + 1, j), nid(i + 1, j + 1)], [nid(i, j), nid(i + 1, j + 1), nid(i, j + 1)])]
    edges = {"bottom": [[nid(i, 0), nid(i + 1, 0)] for i in range(nx)],
             "top": [[nid(i, ny), nid(i + 1, ny)] for i in range(nx)],
             "left": [[nid(0, j), nid(0, j + 1)] for j in range(ny)],
             "right": [[nid(nx, j), nid(nx, j + 1)] for j in range(ny)]}
    return nodes, np.array(tris), {k: np.array(v) for k, v in edges.items()}


def meshes(case):
    if case == "I37":
        th = np.deg2rad(37)
        t, n = np.array([np.cos(th), np.sin(th)]), np.array([-np.sin(th), np.cos(th)])
        loc, tris, edges = tensor(np.linspace(0, 1, 7), np.linspace(0, .5, 4))
        return [(loc[:, :1] * t + loc[:, 1:] * n, tris, edges)]
    if case == "P2":
        return [tensor(np.linspace(0, 1, 8), np.linspace(0, .5, 4)), tensor(np.linspace(0, 1, 6), np.linspace(.5, 1, 5))]
    a, r = 1e-3, 10.0
    lower = tensor(np.linspace(-4 * a, 4 * a, 33), np.linspace(-4 * a, 0, 17))
    un, ut, ue = tensor(np.linspace(-4 * a, 4 * a, 25), np.linspace(0, 4 * a, 13))
    x, y = un.T
    return [lower, (np.column_stack([x, y + x ** 2 / (2 * r) * (1 - y / (4 * a))]), ut, ue)]


def solve(record, case):
    inp = record.inputs[case]
    ms = meshes(case)
    for (nodes, tris, _), body in zip(ms, inp["bodies"]):
        digest = hashlib.sha256(np.ascontiguousarray(nodes, "<f8").tobytes()
                                + np.ascontiguousarray(tris, "<i8").tobytes()).hexdigest()
        assert digest == body["mesh_sha256"]
    gm = [Mesh(nodes, tris, {k: np.unique(v) for k, v in edges.items()}, edges) for nodes, tris, edges in ms]
    steps = []
    for st in inp["steps"]:
        bodies = [ElasticBody2D(m, youngs_modulus=b["youngs_modulus_Pa"], poisson_ratio=b["poisson_ratio"],
                                prescribed_displacement={(int(n), int(c)): v for n, c, v in pd},
                                traction={k: np.array(v) for k, v in tr.items()} or None)
                  for m, b, pd, tr in zip(gm, inp["bodies"], st["prescribed_displacement"], st["traction"])]
        pairs = [ContactPair2D(tuple(p["slave"]), RigidSurface2D(p["rigid_nodes"]) if "rigid_nodes" in p
                               else tuple(p["master"])) for p in inp["pairs"]]
        steps.append(ContactLoadStep2D(bodies=bodies, contact_pairs=pairs))
    return solve_frictional_contact_2d(steps, plane=inp["plane"], friction_coefficient=inp["friction_coefficient"],
                                       multipliers="dual")


@pytest.mark.parametrize("case", ["I37", "Mk1", "P2"])
def test_matches_stored_scikit_fem_values(record, case):
    result = solve(record, case)
    a = record.arrays
    assert result.multipliers == "dual" and len(result.steps) == len(record.inputs[case]["steps"])
    for k, step in enumerate(result.steps, 1):
        for b, u in enumerate(step.displacement):
            stored = a[f"{case}_step{k}_displacement_body{b}"]
            assert np.abs(u - stored).max() <= 1e-8 * np.abs(stored).max()
        m = a[f"{case}_step{k}_multipliers"]
        c = step.contact[0]
        index = {int(v): i for i, v in enumerate(c.nodes)}
        rows = [index[int(v)] for v in m[:, 0]]
        scale = np.abs(m[:, 1]).max()
        assert np.abs(c.contact_pressure[rows] - m[:, 1]).max() <= 1e-8 * scale
        assert np.abs(c.tangential_traction[rows] - m[:, 2]).max() <= 1e-8 * scale
        if record.inputs[case]["friction_coefficient"] > 0:
            np.testing.assert_array_equal(c.state[rows], m[:, 3].astype(int))
        else:
            np.testing.assert_array_equal(c.state[rows] > 0, m[:, 3] > 0)
        force = a[f"{case}_step{k}_contact_force_on_slave"]
        assert np.linalg.norm(c.contact_force_per_depth - force) <= 1e-8 * np.linalg.norm(force)
