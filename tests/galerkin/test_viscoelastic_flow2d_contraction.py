# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V8 of the viscoelastic-flow registration (with amendment 3, C1): the planar 4:1 contraction, Oldroyd-B,
beta = 1/9, rho = 0.

Half domain with the symmetry plane y = 0 (u_y = 0 held, the shear traction free: the private ``symmetry`` option of
galerkin.viscoelastic_flow2d._solve, since the public API has no component-wise condition), inlet channel 40 L and
outlet channel 50 L long (L = 1 m the downstream half-width, upstream half-width 4 L), a mesh graded to the
re-entrant corner with <= 30k triangles (viscoelastic_flow2d_cases.contraction_arrays; SHA-256 in MESH_SHA256, fixed
before any V8 solve; stored in platform_values, since meshine's later conforming-Delaunay smoothing builds other node positions
from the same recipe). Fully developed Oldroyd-B inlet (velocity and conformation), traction-free outlet; downstream
mean velocity U = 1 m/s, Wi = lambda U / L = lambda.

Reference (approved): Niethammer et al., arXiv:1702.02475, Table 4, M5: L_c = 1.445 (Wi 0.5), 1.367 (1.0), 1.275
(1.5), at Re = 0.01 (solved here at rho = 0: a difference in conditions, not measured, not a correction). Gate:
|L_c - ref| <= 0.02 at Wi 0.5 and 1.0, <= 0.03 at 1.5, L_c decreasing with Wi. Length check: the same solve with both
channels 1.5 times as long (60 L and 75 L) at Wi 1.0 changes L_c by at most 0.005 (if not, the longer domain becomes
the V8 domain and the check is repeated once). Amendment A7 predicts V8 may miss its 0.02 bound at <= 30k triangles.

L_c (amendment 3, C1): the distance from the contraction plane x = 0 to the zero of the wall shear stress on the
upstream channel wall y = 4 L, in units of L, interpolated linearly between edge midpoints: the zero nearest the
corner approached from upstream (viscoelastic_flow2d_cases.vortex_length scans from the far end toward the corner and
takes the first sign change; the Moffatt eddies closer to the corner change the sign again). Definition check (run
first, part of V8): the Newtonian L_c from galerkin.stokes.solve_stokes with eta_0 on the V8 mesh (mirrored about
y = 0 into the full domain, since solve_stokes has no symmetry-plane condition) lies within 0.05 of 1.5 on the
horizontal wall; if not, V8 is not judged ("definition check failed").

The registration's original wall (the upstream vertical wall, the step x = 0) is kept as a recorded verdict: there,
before amendment 3, L_c = 2.1729 (Wi 1e-6), 2.9808 (0.5), 2.9578 (1.0): registered, not met. The horizontal-wall
values 1.4948, 1.4459, 1.3675 of that run were seen before amendment 3 was written, so the V8 verdict under C1 is
labelled "definition changed after the values were seen". The length check is in
test_viscoelastic_flow2d_contraction_length.py (each file about 1.5 h alone).
"""
import numpy as np
import pytest

import viscoelastic_flow2d_cases as vc
from galerkin.mesh import Mesh
from galerkin.stokes import solve_stokes
import galerkin.viscoelastic_flow2d as ve

pytestmark = pytest.mark.slow

MESH_SHA256 = {1.0: "2ee66028049b52fa94976a1f3c32b7c507f73d44f061c07ddd9bcc5bbf5227c5",
               1.5: "b5b5b0fb2945dcb128342b8bce6c8672822d25bbd496f4e54204c003d8197403"}
REFERENCE = {0.5: 1.445, 1.0: 1.367, 1.5: 1.275}
BOUND = {0.5: 0.02, 1.0: 0.02, 1.5: 0.03}
VERTICAL_WALL_BEFORE_C1 = {1e-6: 2.1729, 0.5: 2.9808, 1.0: 2.9578}      # registered wall: registered, not met
ETA_S, ETA_P = 1.0 / 9.0, 8.0 / 9.0
_CACHE = {}


def _mesh(scale):
    from pathlib import Path
    stored = Path(__file__).parent / "platform_values" / f"viscoelastic_flow2d_contraction_L{scale:g}.npz"
    with np.load(stored, allow_pickle=False) as z:
        nodes, triangles = z["nodes"], z["triangles"]
    assert vc.array_sha(nodes, triangles) == MESH_SHA256[scale]
    mesh = vc.contraction_mesh(nodes, triangles)
    assert len(mesh.triangles) <= 30000
    return mesh


def _mirrored(mesh):
    """The full domain: the half mesh and its mirror image about y = 0, the nodes on y = 0 shared."""
    nodes = mesh.nodes
    on_axis = np.isclose(nodes[:, 1], 0.0)
    index = np.full(len(nodes), -1)
    index[~on_axis] = len(nodes) + np.arange(int(np.sum(~on_axis)))
    index[on_axis] = np.flatnonzero(on_axis)
    mirror = np.concatenate([nodes, nodes[~on_axis] * np.array([1.0, -1.0])])
    tri = np.concatenate([mesh.triangles, index[mesh.triangles][:, ::-1]])
    edges = {}
    for tag, e in mesh.boundary_edges.items():
        if tag == "symmetry":
            continue
        edges[tag] = np.concatenate([e, index[e][:, ::-1]])
    return Mesh(mirror, tri, {k: np.unique(v) for k, v in edges.items()}, edges, np.zeros(len(tri), dtype=int),
                ["fluid"])


def _horizontal(mesh, shear):
    return vc.vortex_length(mesh, shear["upstream_wall"], "upstream_wall", 0, 0.0)


def _vertical(mesh, shear):
    return vc.vortex_length(mesh, shear["step"], "step", 1, 4.0)


def _chain(scale, wis):
    mesh = _mesh(scale)
    done = _CACHE.setdefault(scale, {})
    previous = None
    for Wi in wis:
        if Wi not in done:
            model = ve.OldroydB(polymer_viscosity=ETA_P, relaxation_time=Wi)
            walls, inflow = vc.contraction_conditions(model, ETA_S)
            system, record, x, history, converged = ve._solve(
                mesh, model=model, solvent_viscosity=ETA_S, mass_density=0.0, prescribed_velocity=walls,
                inflow_conformation=inflow, initial_state=previous, symmetry=("symmetry",))
            result = ve._result(system, record, x, history, converged, list(walls))
            done[Wi] = ((_horizontal(mesh, result.wall_shear_stress), _vertical(mesh, result.wall_shear_stress)),
                        result)
            print("V8 scale", scale, "Wi", Wi, "L_c (horizontal wall, vertical wall)", done[Wi][0], "steps",
                  result.iteration_count, flush=True)
        previous = done[Wi][1]
    return {Wi: done[Wi][0][0] for Wi in wis}


def _definition_check():
    mesh = _mesh(1.0)
    full = _mirrored(mesh)
    walls, _inflow = vc.contraction_conditions(ve.OldroydB(polymer_viscosity=ETA_P, relaxation_time=1.0), ETA_S)
    inlet = walls["inlet"]
    walls = dict(walls, inlet=lambda x, y: inlet(x, np.abs(y)))
    result = solve_stokes(full, dynamic_viscosity=ETA_S + ETA_P, prescribed_velocity=walls)
    upper = np.asarray(full.boundary_edges["upstream_wall"])
    upper_rows = full.nodes[upper[:, 0], 1] > 0
    half = Mesh(full.nodes, full.triangles, full.boundary, {"upstream_wall": upper[upper_rows]}, full.regions,
                full.region_names)
    shear = np.asarray(result.wall_shear_stress["upstream_wall"])[upper_rows]
    return vc.vortex_length(half, shear, "upstream_wall", 0, 0.0)


def test_v8_contraction_vortex_length(record_property):
    L_newtonian = _definition_check()
    record_property("definition_check_newtonian_L_c", L_newtonian)
    print("V8 definition check: Newtonian L_c (solve_stokes, full domain) on the horizontal wall", L_newtonian)
    assert L_newtonian is not None and abs(L_newtonian - 1.5) <= 0.05, f"definition check failed: {L_newtonian}"
    L = _chain(1.0, [1e-6] + list(REFERENCE))
    record_property("lengths", L)
    record_property("vertical_wall_before_amendment_3", VERTICAL_WALL_BEFORE_C1)
    print("V8 L_c on the horizontal wall", L)
    assert all(L[Wi] is not None and abs(L[Wi] - REFERENCE[Wi]) <= BOUND[Wi] for Wi in REFERENCE), L
    assert L[0.5] > L[1.0] > L[1.5], L
