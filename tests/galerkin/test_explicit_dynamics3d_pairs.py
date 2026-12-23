# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Contact between deformable bodies in solve_explicit_dynamics_3d: refusals and the engine's books (fast).

The judged cases of the deformable-contact registration (D1 to D9) are in explicit_pair_contact_cases.py and their
own test files; this file holds the refusals (D12) and quick diagnostics of the wiring: the pair forces in both
half-steps, the ledger, momentum and the reported frequency.
"""

import numpy as np
import pytest

from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import Mesh3D, box_mesh


def two_bars(cells=10, cross=(1, 2), gap=1e-5, L=0.1, w=5e-3):
    """Two bars L x w x w along x, the second gap beyond the first, as one mesh with every face tagged (a_*, b_*)."""
    a = box_mesh(L, w, w, cells, cross[0], cross[0])
    b = box_mesh(L, w, w, cells, cross[1], cross[1])
    off = a.num_nodes
    tags = {f"a_{k}": v for k, v in a.tagged_faces.items()}
    tags.update({f"b_{k}": v + off for k, v in b.tagged_faces.items()})
    mesh = Mesh3D(np.concatenate([a.nodes, b.nodes + [L + gap, 0.0, 0.0]]), np.concatenate([a.tets, b.tets + off]),
                  tagged_faces=tags)
    return mesh, off


E, RHO = 200e9, 7800.0
C = np.sqrt(E/RHO)


def _run(mesh, contact, v_a, off, end, outputs=31, **kw):
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:off, 0] = v_a
    return ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=0.0, mass_density=RHO,
                                         time=np.linspace(0.0, end, outputs), initial_velocity=v0, contact=contact,
                                         **kw)


def test_two_bars_exchange_their_velocities_with_closed_books():
    mesh, off = two_bars()
    L = 0.1
    r = _run(mesh, {("a_x1", "b_x0"): ed.SurfacePair3D()}, 1.0, off, 2.6*L/C, outputs=53)
    body = ed._Body(mesh, E, 0.0, RHO, None)
    p_a = (body.mass[None, :off]*r.velocity[:, :off, 0]).sum(axis=1)
    m_a = body.mass[:off].sum()
    k0 = 0.5*m_a
    # diagnostics of the wiring at 10 cells (the judged ladder is D1): with the pair force in only one half-step
    # bar a kept about half its momentum and the books were off by 0.6 of the impact energy; momentum is constant
    assert np.max(np.abs(r.linear_momentum[:, 0] - r.linear_momentum[0, 0])) <= 1e-12*m_a
    assert np.max(np.abs(r.energy_balance_error)) <= 2e-3*k0
    assert p_a[-1]/m_a < 0.05                    # bar a nearly at rest after the impact (0.034 V at 10 cells)
    assert np.max(r.contact_frequency) > 0 and np.all(r.contact_step_product <= 0.5 + 1e-12)
    assert np.nanmin(r.minimum_gap) < 0 < r.minimum_gap[-1]


def test_rigid_and_elastic_runs_report_no_pair_frequency():
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1000.0,
                                      time=[0.0, 1e-3], initial_velocity=np.ones((mesh.num_nodes, 3)))
    assert r.contact_frequency.shape == (2,) and not np.any(r.contact_frequency)


@pytest.mark.parametrize("contact, error, message", [
    ({("a_x1", "a_x1"): "pair"}, TypeError, "SurfacePair3D"),
    ({("a_x1", "a_x1"): ed.SurfacePair3D()}, ValueError, "self-contact"),
    ({("a_x1", "a_y0"): ed.SurfacePair3D()}, ValueError, "share node"),
    ({("a_x1", "nope"): ed.SurfacePair3D()}, ValueError, "nonempty exterior face tag"),
    ({("a_x1",): ed.SurfacePair3D()}, ValueError, "tuple of two face tags"),
    ({("a_x1", 3): ed.SurfacePair3D()}, ValueError, "tuple of two face tags"),
    ({("a_x1", "b_x0"): ed.SurfacePair3D(), ("b_x0", "a_x1"): ed.SurfacePair3D()}, ValueError, "declared twice"),
])
def test_bad_pairs_are_refused(contact, error, message):
    mesh, off = two_bars(cells=2)
    with pytest.raises(error, match=message):
        _run(mesh, contact, 1.0, off, 1e-7, outputs=2)


def test_bad_friction_and_initial_penetration_are_refused():
    with pytest.raises(ValueError):
        ed.SurfacePair3D(friction_coefficient=-0.1)
    with pytest.raises(TypeError):
        ed.SurfacePair3D(friction_coefficient="0.3")
    # an overlap within 0.25 of the shortest face edge (2.5 mm here) is a first detection and forms pairs; a deeper
    # one would be ignored, so it is refused
    mesh, off = two_bars(cells=2, gap=-1e-4)
    r = _run(mesh, {("a_x1", "b_x0"): ed.SurfacePair3D()}, 0.0, off, 1e-7, outputs=2)
    assert r.minimum_gap[0] < -9e-5 and np.max(r.contact_energy) > 0
    mesh, off = two_bars(cells=2, gap=-1e-3)
    with pytest.raises(ValueError, match="penetrates a paired surface"):
        _run(mesh, {("a_x1", "b_x0"): ed.SurfacePair3D()}, 1.0, off, 1e-7, outputs=2)
