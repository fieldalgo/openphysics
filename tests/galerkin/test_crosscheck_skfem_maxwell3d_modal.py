# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Stored scikit-fem values for a coax driven through caller-supplied TEM port modes.

The record is an independent scikit-fem ElementTetN1 assembly of the registered coax (inner radius
0.25 mm, outer 1 mm, length 6 mm, nr 2, nt 16, nz 6) with eps_r = 4, optionally a lossy slab
(2.2 + 0.05i for centroid z in (2, 4) mm), driven through first-order TEM port conditions at 1 and 3 GHz.
This file checks the record against the test's own mesh recipe and the coax's analytic transmission.
"""
from pathlib import Path

import numpy as np

from coax_meshes3d import coax
from reference_loader import load_reference
from test_maxwell3d import canonical_sha256

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
A, B, LENGTH = .25e-3, 1e-3, 6e-3
C0 = 299792458.0


def same_mesh(mesh, ref):
    """The recipe's mesh: the same canonical SHA-256 as the record, or the same connectivity with every node
    within 4 ulp (4 machine epsilon, as contact2d's same_mesh) of the coordinates the record stores. The record
    keeps each edge's endpoints (lower node id first), so the edges, keyed by those endpoints, must be the
    record's and cover every node. The nodes are r cos t, r sin t: the system's cos and sin may differ from the
    generator's in the last bits (Windows), which changes the SHA-256 and nothing else."""
    from galerkin.core.spaces import EdgeSpace3D
    if canonical_sha256(mesh) == ref.inputs["mesh"].rsplit(" ", 1)[-1]:
        return True
    edges = EdgeSpace3D(mesh).edges
    lower, upper = np.asarray(ref.arrays["edge_lower_endpoint"]), np.asarray(ref.arrays["edge_upper_endpoint"])
    if len(edges) != len(lower) or np.unique(edges).size != len(mesh.nodes):
        return False
    stored = {tuple(np.round(np.concatenate([lo, hi]), 12)): n for n, (lo, hi) in enumerate(zip(lower, upper))}
    mine = [tuple(np.round(np.concatenate([mesh.nodes[a], mesh.nodes[b]]), 12)) for a, b in edges]
    if len(stored) != len(lower) or set(mine) != set(stored):
        return False
    order = np.array([stored[k] for k in mine])
    ours = np.concatenate([mesh.nodes[edges[:, 0]], mesh.nodes[edges[:, 1]]], axis=1)
    theirs = np.concatenate([lower[order], upper[order]], axis=1)
    return bool(np.abs(ours - theirs).max() <= 4 * np.finfo(float).eps)


def test_stored_modal_coax_record_matches_the_mesh_recipe_and_the_analytic_line():
    ref = load_reference(HERE / "maxwell3d_modal_tem_coax.json")
    mesh, _, _ = coax(A, B, LENGTH, 2, 16, 6)
    assert same_mesh(mesh, ref)
    assert len(ref.arrays["edge_integral"]) == ref.inputs["mesh_size"]["edges"]
    for f in ref.inputs["frequency_hz"]:
        s = np.asarray(ref.arrays[f"S_uniform_{f / 1e9:g}GHz"])
        assert np.max(np.abs(s - s.T)) <= 1e-12
        exact = np.exp(1j * 2 * np.pi * f / C0 * 2.0 * LENGTH)       # exp(-i omega t): +i beta L
        assert abs(s[1, 0] - exact) < .02 and abs(s[0, 0]) < .02


def _slab(centroids):
    inside = (centroids[:, 2] > LENGTH / 3) & (centroids[:, 2] < 2 * LENGTH / 3)
    return inside.astype(int), ["host", "slab"]


def test_modal_ports_against_stored_scikit_fem():
    from galerkin.core.spaces import EdgeSpace3D
    from galerkin.maxwell3d import solve_modal_ports_3d
    from coax_meshes3d import tem_mode
    ref = load_reference(HERE / "maxwell3d_modal_tem_coax.json")
    limits = ref.inputs["thresholds"]
    for case, regions, eps in (("uniform", None, 4.0), ("slab", _slab, {"host": 4.0, "slab": 2.2 + 0.05j})):
        mesh, tri, layer = coax(A, B, LENGTH, 2, 16, 6, regions=regions)
        assert same_mesh(mesh, ref)
        modes = [tem_mode(mesh, tri, layer, 0, A), tem_mode(mesh, tri, layer, 6, A)]
        res = solve_modal_ports_3d(mesh, frequency=ref.inputs["frequency_hz"], relative_permittivity=eps,
                                   port_faces=["near", "far"], modes=modes)
        for n, f in enumerate(ref.inputs["frequency_hz"]):
            stored = np.asarray(ref.arrays[f"S_{case}_{f / 1e9:g}GHz"])
            ds = float(np.max(np.abs(res.scattering_parameter[n] - stored)))
            print(f"{case} {f:g} Hz: max |dS| {ds:.2e}")
            assert ds <= limits["S_absolute"]
        if case == "slab":
            space = EdgeSpace3D(mesh)
            p0, p1 = mesh.nodes[space.edges[:, 0]], mesh.nodes[space.edges[:, 1]]
            mine = {tuple(np.round(np.concatenate([lo, hi]), 12)): v
                    for lo, hi, v in zip(p0, p1, res.electric_field_line_integral[-1, :, 0])}
            keys = [tuple(np.round(np.concatenate([lo, hi]), 12))
                    for lo, hi in zip(ref.arrays["edge_lower_endpoint"], ref.arrays["edge_upper_endpoint"])]
            assert len(set(keys)) == len(keys) == len(mine) and set(keys) == set(mine)
            stored = np.asarray(ref.arrays["edge_integral"])
            de = float(np.max(np.abs(np.array([mine[k] for k in keys]) - stored)) / np.max(np.abs(stored)))
            print(f"slab edge integrals: {de:.2e} of the largest")
            assert de <= limits["edge_integral_relative_to_max_magnitude"]
