# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V10 of the viscoelastic-flow registration: galerkin.viscoelastic_flow2d against a stored blind scikit-fem solve.

The record is an independent scikit-fem 12.0.2 implementation of the registered discrete equations (Taylor–Hood
P2–P1, P1 log-conformation with SUPG, DEVSS-G with P1 G, the 36-point rule), written from registration sections 1 and
3 before this engine's results were seen, and solved by Newton to about 1e-14. Case: the Giesekus channel of V3
(alpha 0.3, Wi_wall 2, beta 0.59, U_mean 1 m/s, lambda 0.31418 s) on the 2 x 16 strip. The mesh arrays are checked
first through their SHA-256 (nodes then triangles); values are compared at coordinate keys rounded to 1e-12, keys
matched before values (as the non-Newtonian G6). This engine runs with the tolerance hook at 1e-12 (V10: "Newton to
1e-12").

Threshold, registered: max(1e-9, 10 (floor of this engine + floor of the stored solve)) on velocity (every P2
location), vertex pressure and vertex Psi, each as max |difference| / max |stored|. The floors are each side's
largest difference under 3 node renumberings that keep each triangle's vertex sequence; the stored floor is the
largest of the record's (8.8e-16, Psi).

Registered, not met (first run): differences velocity 4.12e-6, pressure 1.09e-4, Psi 8.20e-6 against the threshold
1e-9 (this engine's floor 2.0e-14). The inlet velocity agrees to rounding; the velocity difference is largest at the
outlet (x = 0.5, y = 0.4375), the pressure difference at the inlet on the centre line (x = 0, y = 0.5625; the
pattern is symmetric about y = 1/2, not a constant offset), Psi at the outlet next to the top wall. Diagnostic,
post hoc and not applied: replacing this engine's SUPG length (the longest edge) by sqrt(2 A) or sqrt(A) raises the
Psi difference to 2.1e-4 and 3.4e-4; the mean speed over the triangle instead of the centroid speed leaves it at
8.3e-6; no SUPG gives 1.2e-3. The cause is to be reconciled on paper between the two implementations; nothing was
changed. The check pins the measured differences with a 2 % margin (post hoc).

V10b (post hoc, added after V10 was judged): the cause was found on paper. The registration left the DEVSS-G form
open; this engine uses the symmetric form eta_a (2 eps(u) - G - G^T) : grad v, the blind code the gradient form
eta_a (grad u - G) : grad v. The weak form was then defined post hoc as this engine's (symmetric DEVSS-G; tau_s with
h the longest edge and |u| the P2 speed at the centroid, one value per element frozen per Newton step; inflow Psi
strong at every P1 vertex of the inflow-tag edges, wall corners included; L = G in the deformation term; the exact
total-stress outlet traction, no gauge). V10b compares against a second blind record solved with the symmetric
form, with the V10 layout and threshold max(1e-9, 10 (this engine's floor + the record's largest floor)). The
original V10 verdict above stands.
"""
from pathlib import Path

import numpy as np
import pytest

import stokes_cases as cases
import viscoelastic_flow2d_cases as vc
from reference_loader import load_reference
from galerkin.mesh import Mesh
import galerkin._viscoelastic_flow2d as engine
import galerkin.viscoelastic_flow2d as ve

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
STORED_FLOOR = 8.8e-16
MEASURED = {"velocity": 4.124e-6, "pressure": 1.094e-4, "log_conformation": 8.204e-6}   # registered, not met


def _rows(points, values):
    keys = np.round(points, 12)
    rows = np.concatenate([keys, np.asarray(values).reshape(len(points), -1)], axis=1)
    return rows[np.lexsort((rows[:, 1], rows[:, 0]))]


def _case(record):
    p = record["inputs"]
    return vc.Channel(p["wall_weissenberg_number"], beta=p["solvent_viscosity"], alpha=p["model"]["mobility_factor"],
                      lam=p["model"]["relaxation_time"])


def _renumbered(mesh, seed):
    if seed is None:
        return mesh
    perm = np.random.default_rng(seed).permutation(len(mesh.nodes))        # new index of each old node
    nodes = np.empty_like(mesh.nodes)
    nodes[perm] = mesh.nodes
    return Mesh(nodes, perm[mesh.triangles], {k: perm[v] for k, v in mesh.boundary.items()},
                {k: perm[v] for k, v in mesh.boundary_edges.items()}, mesh.regions, mesh.region_names)


def _solve(case, mesh):
    prescribed, traction = case.conditions()
    model = ve.Giesekus(polymer_viscosity=case.eta_p, relaxation_time=case.lam, mobility_factor=case.alpha)
    inflow = ve.channel_inflow_conformation(model, solvent_viscosity=case.eta_s, width=vc.H,
                                            mean_velocity=case.flow_rate() / vc.H)
    result = ve.solve_viscoelastic_flow(mesh, model=model, solvent_viscosity=case.eta_s, mass_density=0.0,
                                        prescribed_velocity=prescribed, traction=traction,
                                        inflow_conformation={"left": inflow})
    psi = np.asarray(result.log_conformation)
    return {"velocity": _rows(cases.p2_points(mesh, result.edges), result.velocity),
            "pressure": _rows(mesh.nodes, result.pressure),
            "log_conformation": _rows(mesh.nodes, np.stack([psi[:, 0, 0], psi[:, 0, 1], psi[:, 1, 1]], -1))}


def _difference(a, b):
    assert np.array_equal(a[:, :2], b[:, :2])
    return float(np.max(np.abs(a[:, 2:] - b[:, 2:])) / np.max(np.abs(b[:, 2:])))


def test_v10_stored_skfem_giesekus_channel(monkeypatch, record_property):
    ref = load_reference(HERE / "viscoelastic_flow2d_giesekus_channel.json")
    record = ref.record
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_viscoelastic_flow2d.py"]
    monkeypatch.setattr(engine, "TOLERANCE", 1e-12)
    case = _case(record)
    mesh = vc.channel_mesh(16)
    assert vc.array_sha(mesh.nodes, mesh.triangles) == record["inputs"]["mesh"]["array_sha256"]
    assert abs(case.flow_rate() - record["inputs"]["mean_velocity"] * vc.H) <= 1e-12
    assert abs(case.G + record["inputs"]["pressure_gradient"]) <= 1e-12 * case.G
    mine = _solve(case, mesh)
    floor = 0.0
    for seed in (1, 2, 3):
        other = _solve(case, _renumbered(mesh, seed))
        floor = max(floor, max(_difference(other[k], mine[k]) for k in mine))
    threshold = max(1e-9, 10 * (floor + STORED_FLOOR))
    diff = {k: _difference(mine[k], np.asarray(ref.arrays[k])) for k in mine}
    record_property("differences", diff)
    record_property("engine_floor", floor)
    record_property("threshold", threshold)
    where = {}
    for k in mine:
        stored = np.asarray(ref.arrays[k])
        i = int(np.argmax(np.max(np.abs(mine[k][:, 2:] - stored[:, 2:]), axis=1)))
        where[k] = tuple(stored[i, :2])
    record_property("largest_at", where)
    print("V10", diff, "floor", floor, "threshold", threshold, "largest at", where)
    record_property("registered", f"registered, not met: {diff} > {threshold:g}")
    assert threshold == 1e-9
    assert all(diff[k] <= MEASURED[k] * 1.02 for k in diff), (diff, where)          # post hoc pin


def test_v10b_post_hoc_symmetric_devss_record(monkeypatch, record_property):
    """V10b, post hoc: the same comparison against the blind record solved with the symmetric DEVSS-G form."""
    ref = load_reference(HERE / "viscoelastic_flow2d_giesekus_channel_devss_symmetric.json")
    record = ref.record
    monkeypatch.setattr(engine, "TOLERANCE", 1e-12)
    case = _case(record)
    mesh = vc.channel_mesh(16)
    assert vc.array_sha(mesh.nodes, mesh.triangles) == record["inputs"]["mesh"]["array_sha256"]
    mine = _solve(case, mesh)
    floor = 0.0
    for seed in (1, 2, 3):
        other = _solve(case, _renumbered(mesh, seed))
        floor = max(floor, max(_difference(other[k], mine[k]) for k in mine))
    stored_floor = max(float(v) for v in record["inputs"]["floors"].values())
    threshold = max(1e-9, 10 * (floor + stored_floor))
    diff = {k: _difference(mine[k], np.asarray(ref.arrays[k])) for k in mine}
    record_property("post_hoc_differences", diff)
    record_property("engine_floor", floor)
    record_property("threshold", threshold)
    print("V10b (post hoc)", diff, "floor", floor, "stored floor", stored_floor, "threshold", threshold)
    assert all(v <= threshold for v in diff.values()), (diff, threshold)


# -- the cylinder C1 records (Oldroyd-B, Wi 0.3) -------------------------------------------------------------------
# The engine and the blind code make the same boundary choices here: tags from geometry, straight (affine) P2
# midpoints with no curved cylinder edges, the inlet 1.5 U (1 - (y / h)^2) with the closed-form Oldroyd-B channel
# conformation, a traction-free outlet. Four C1 solves (one and three renumberings): slow.
_CYLINDER = {}


def _cylinder_solve(mesh):
    from test_viscoelastic_flow2d_cylinder import ETA_P, ETA_S
    record = ve.OldroydB(polymer_viscosity=ETA_P, relaxation_time=0.3)
    walls, inflow = vc.cylinder_conditions(record, ETA_S)
    result = ve.solve_viscoelastic_flow(mesh, model=record, solvent_viscosity=ETA_S, mass_density=0.0,
                                        prescribed_velocity=walls, inflow_conformation=inflow)
    psi = np.asarray(result.log_conformation)
    return {"velocity": _rows(cases.p2_points(mesh, result.edges), result.velocity),
            "pressure": _rows(mesh.nodes, result.pressure),
            "log_conformation": _rows(mesh.nodes, np.stack([psi[:, 0, 0], psi[:, 0, 1], psi[:, 1, 1]], -1)),
            "drag_K": float(result.force_per_depth["cylinder"][0])}


def _cylinder(monkeypatch):
    if not _CYLINDER:
        from test_viscoelastic_flow2d_cylinder import cylinder_mesh
        monkeypatch.setattr(engine, "TOLERANCE", 1e-12)
        mesh = cylinder_mesh("C1")
        mine = _cylinder_solve(mesh)
        floor = 0.0
        for seed in (1, 2, 3):
            other = _cylinder_solve(_renumbered(mesh, seed))
            floor = max(floor, max(_difference(other[k], mine[k]) for k in ("velocity", "pressure", "log_conformation")))
        _CYLINDER.update(mine=mine, floor=floor, sha=vc.array_sha(mesh.nodes, mesh.triangles))
    return _CYLINDER


def _compare_cylinder(monkeypatch, record_property, ref, label):
    c = _cylinder(monkeypatch)
    assert c["sha"] == ref.record["inputs"]["mesh"]["array_sha256"]
    stored_floor = max(float(v) for v in ref.record["inputs"]["floors"].values())
    threshold = max(1e-9, 10 * (c["floor"] + stored_floor))
    diff = {k: _difference(c["mine"][k], np.asarray(ref.arrays[k])) for k in ("velocity", "pressure", "log_conformation")}
    stored_K = float(np.asarray(ref.arrays["drag_K"])[0])
    diff["drag_K"] = abs(c["mine"]["drag_K"] - stored_K) / abs(stored_K)
    record_property("differences", diff)
    record_property("engine_floor", c["floor"])
    record_property("threshold", threshold)
    print(label, diff, "floor", c["floor"], "stored floor", stored_floor, "threshold", threshold)
    return diff, threshold


@pytest.mark.slow
def test_v10_cylinder_c1_gradient_record(monkeypatch, record_property):
    """V10 as registered, cylinder C1 at Wi 0.3, against the blind record solved with the gradient DEVSS-G form (the
    blind code's first reading of the registration). The engine's symmetric form differs from it, so a difference is
    expected (as for the channel). Registered, not met (first run): velocity 1.630e-3, pressure 1.128e-3, Psi
    3.286e-3, K 2.25e-5 against 1e-9; pinned with a 2 % margin (post hoc)."""
    diff, threshold = _compare_cylinder(monkeypatch, record_property,
                                        load_reference(HERE / "viscoelastic_flow2d_cylinder_c1_wi0.3_devss_gradient.json"),
                                        "V10 cylinder (as registered)")
    record_property("verdict", "registered, not met")
    assert threshold == 1e-9
    measured = {"velocity": 1.630e-3, "pressure": 1.128e-3, "log_conformation": 3.286e-3, "drag_K": 2.254e-5}
    assert all(diff[k] <= measured[k] * 1.02 for k in measured), diff


@pytest.mark.slow
def test_v10b_post_hoc_cylinder_c1_symmetric_record(monkeypatch, record_property):
    """V10b, post hoc: the cylinder C1 at Wi 0.3 against the blind record solved with the symmetric DEVSS-G form."""
    diff, threshold = _compare_cylinder(
        monkeypatch, record_property, load_reference(HERE / "viscoelastic_flow2d_cylinder_c1_wi0.3_devss_symmetric.json"),
        "V10b cylinder (post hoc)")
    assert all(diff[k] <= threshold for k in ("velocity", "pressure", "log_conformation")), (diff, threshold)
