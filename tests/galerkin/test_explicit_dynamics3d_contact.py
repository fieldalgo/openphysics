# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Explicit dynamics with rigid contact surfaces (galerkin.explicit_dynamics3d): refusals, the step bound with
contact springs, rollback, and the result fields.

The criteria (K1 to K13) are in docs/packages/galerkin/explicit_dynamics3d.md; the cases and their references are in
explicit_contact_cases.py. The slow ladders are in test_explicit_dynamics3d_contact_ladders.py.
"""
import contextlib
import io
import re
from pathlib import Path

import numpy as np
import pytest

import explicit_contact_cases as cases
from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import Mesh3D, box_mesh


def _cube(n=2):
    return box_mesh(1.0, 1.0, 1.0, n, n, n)


def _kwargs(**extra):
    out = dict(youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1000.0, time=[0.0, 1e-3])
    out.update(extra)
    return out


# -- K7-c: Weyl's bound with several surfaces on one node ---------------------------------------------------------

@pytest.mark.parametrize("coincident", [False, True])
def test_k7c_the_bound_covers_nodes_on_two_planes(coincident):
    row = cases.corner_bound(coincident)
    assert row["ratio"] <= 1.0, row


# -- K13: a return to a checked state while a node sticks --------------------------------------------------------

def test_k13_rollback_restores_the_contact_state():
    row = cases.rollback_stick()
    assert row["rollbacks"] >= 1 and row["energy"] <= 1e-3, row


# -- K8: refusals and stops ----------------------------------------------------------------------------------------

def test_k8_an_initially_penetrating_state_is_refused_with_its_nodes():
    mesh = _cube()
    plane = ed.RigidPlane3D([0.0, 0.0, 1e-3], [0.0, 0.0, 1.0])
    with pytest.raises(ValueError, match=r"penetrates a rigid surface at contact node\(s\) 0, 3, 6, 9"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(contact={"z0": plane}))


def test_k8_a_contact_node_with_every_component_prescribed_is_refused():
    mesh = _cube()
    z0 = [int(k) for k in np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))]
    with pytest.raises(ValueError, match="all three components prescribed"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(
            contact={"z0": ed.RigidPlane3D([0.0, 0.0, -1.0], [0.0, 0.0, 1.0])},
            prescribed_displacement={(z0[0], c): 0.0 for c in range(3)}))


@pytest.mark.parametrize("make, match", [
    (lambda: ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 0.0]), "normal must not be zero"),
    (lambda: ed.RigidPlane3D([0.0, 0.0, np.nan], [0.0, 0.0, 1.0]), "finite"),
    (lambda: ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], friction_coefficient=-0.1), "friction_coefficient"),
    (lambda: ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], friction_coefficient=np.inf),
     "friction_coefficient"),
    (lambda: ed.RigidSphere3D([0.0, 0.0, 0.0], radius=0.0), "radius"),
    (lambda: ed.RigidSphere3D([0.0, 0.0, 0.0], radius=-1.0), "radius"),
    (lambda: ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], displacement=[0.0, 1.0]), "three components"),
])
def test_k8_bad_surfaces_are_refused(make, match):
    with pytest.raises(ValueError, match=match):
        make()


@pytest.mark.parametrize("make", [
    lambda: ed.RigidPlane3D("0 0 0", [0.0, 0.0, 1.0]),
    lambda: ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], friction_coefficient="0.3"),
    lambda: ed.RigidSphere3D([0.0, 0.0, 0.0], radius="1 m"),
])
def test_k8_text_is_refused(make):
    with pytest.raises(TypeError):
        make()


@pytest.mark.parametrize("extra, match", [
    (dict(contact={"nope": ed.RigidPlane3D([0.0, 0.0, -1.0], [0.0, 0.0, 1.0])}), "nonempty exterior face tag"),
    (dict(contact={"z0": "plane"}), "RigidPlane3D or RigidSphere3D"),
    (dict(contact={"z0": []}), "holds no surface"),
    (dict(contact=[1, 2]), "must map exterior face tags"),
    (dict(contact={"z0": ed.RigidPlane3D([0.0, 0.0, -1.0], [0.0, 0.0, 1.0])}, contact_penalty_factor=0.0),
     "contact_penalty_factor"),
    (dict(contact={"z0": ed.RigidPlane3D([0.0, 0.0, -1.0], [0.0, 0.0, 1.0])}, contact_penalty_factor=np.nan),
     "contact_penalty_factor"),
])
def test_k8_bad_contact_arguments_are_refused(extra, match):
    with pytest.raises((ValueError, TypeError), match=match):
        ed.solve_explicit_dynamics_3d(_cube(), **_kwargs(**extra))


def test_k8_a_displacement_history_of_the_wrong_shape_is_refused():
    plane = ed.RigidPlane3D([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], displacement=lambda t: [0.0, 0.0])
    with pytest.raises(ValueError, match="three components"):
        ed.solve_explicit_dynamics_3d(_cube(), **_kwargs(contact={"z0": plane}))


def test_k8_a_node_at_the_centre_of_a_sphere_stops_the_run():
    mesh = _cube()
    sphere = ed.RigidSphere3D([0.5, 0.5, -0.2], radius=0.1,
                              displacement=lambda t: np.array([0.0, 0.0, 0.2*min(t/1e-3, 1.0)]))
    with pytest.raises((ed.ExplicitDynamicsError, ValueError), match="centre of a rigid sphere"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(contact={"z0": sphere}, time=[0.0, 2e-3]))


# -- K10: determinism and the run without contact ------------------------------------------------------------------

def test_k10_contact_runs_are_bit_identical():
    def run():
        return cases.bar_rebound(20, end=2.5, spacing=0.02)
    a, b = run(), run()
    a.pop("seconds"), b.pop("seconds")
    assert a == b


def test_without_contact_the_contact_fields_are_empty_and_read_only():
    r = ed.solve_explicit_dynamics_3d(_cube(), **_kwargs())
    assert np.all(r.contact_force == 0) and np.all(r.contact_energy == 0)
    assert np.all(r.frictional_dissipated_energy == 0) and np.all(r.rigid_surface_work == 0)
    assert np.all(np.isnan(r.minimum_gap))
    for name in ("contact_force", "contact_energy", "frictional_dissipated_energy", "rigid_surface_work",
                 "minimum_gap"):
        with pytest.raises(ValueError):
            getattr(r, name)[0] = 1.0
    assert r.UNITS["contact_force"] == "N" and r.UNITS["minimum_gap"] == "m"


def test_a_short_bar_rebound_closes_its_energy_balance():
    row = cases.bar_rebound(20, end=3.0)
    assert row["energy"] <= 5e-3 and abs(row["rebound_over_V"] - 1) <= 0.05, row


def test_a_mesh_node_outside_every_tetrahedron_stays_refused_with_contact():
    cube = _cube()
    mesh = Mesh3D(np.vstack([cube.nodes, [[5.0, 5.0, 5.0]]]), cube.tets, boundary=cube.boundary,
                  tagged_faces=cube.tagged_faces)
    with pytest.raises(ValueError, match="belong to no tetrahedron"):
        ed.solve_explicit_dynamics_3d(mesh, **_kwargs(contact={"z0": ed.RigidPlane3D([0, 0, -1.0], [0, 0, 1.0])}))


def test_docs_contact_example_runs():
    # the second python block of the English and the Korean page: the bar thrown against a rigid wall
    pages = ["docs/packages/galerkin/explicit_dynamics3d.md",
             "docs/locales/ko/pages/packages/galerkin/explicit_dynamics3d.md"]
    root = Path(__file__).resolve().parents[2]
    blocks = [re.findall(r"```python\n(.*?)```", (root/p).read_text(encoding="utf-8"), re.S)[1] for p in pages]
    assert blocks[0] == blocks[1]
    namespace = {}
    with contextlib.redirect_stdout(io.StringIO()) as out:
        exec(compile(blocks[0], "explicit_dynamics3d.md", "exec"), namespace)
    assert "rebound" in out.getvalue()
    result = namespace["result"]
    assert abs(result.linear_momentum[-1, 0]/(7800.0*0.05**2) - 1.0) <= 0.05


def test_contact_setup_is_linear_in_the_prescribed_components():
    # the count of prescribed components per node was quadratic in their number (hours at 1e5 components)
    import time
    import explicit_dynamics_cases as base
    mesh = box_mesh(1.0, 1.0, 0.01, 100, 100, 1)
    body = base.body_of(mesh, 1e6, 0.3, 1000.0)
    top = np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.01))
    plane = {"z0": ed.RigidPlane3D([0.0, 0.0, -1.0], [0.0, 0.0, 1.0])}
    seconds = []
    for count in (len(top)//4, len(top)):
        prescribed = [int(k) for k in top[:count] for _ in range(3)]
        best = float("inf")
        for _ in range(3):
            start = time.perf_counter()
            ed._Contact(mesh, body, plane, 1.0, 1.0, prescribed)
            best = min(best, time.perf_counter() - start)
        seconds.append(best)
    # the growth for 4 times the nodes, best of three (wall clock alone is unreliable on a loaded machine)
    assert seconds[1] < 8*seconds[0], seconds
