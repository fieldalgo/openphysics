# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.phase_field_fracture2d against stored scikit-fem values (same meshes, functional and load paths).

Criterion G9, registered 2026-12-22: an independent implementation with scikit-fem 12.0.2 (its own splits, Newton
iteration and L-BFGS-B damage bounds), both run to a damage change of 1e-9 per staggered iteration. The homogeneous
bars (AT1, AT2), the optimal-profile strip at c = l/8 and a notched tension block (AT2, spectral split, 10 steps):
damage max-abs <= 1e-5, reactions and energies <= 1e-6 of the largest stored value. Post hoc: the notched block's
energy balance |E_el + E_frac - E_frac(0) - W| <= 0.02 W at every step (the G7 check in CI).
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.phase_field_fracture2d import solve_phase_field_fracture_2d
from phase_field_meshes import E, GC, NU, tensor_mesh
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
pytestmark = pytest.mark.filterwarnings("error::galerkin.phase_field_fracture2d.PhaseFieldResolutionWarning")
SAME = dict(damage_tolerance=1e-9, energy_tolerance=1e-14)


@pytest.fixture(scope="module")
def reference():
    return load_reference(HERE / "phase_field_fracture2d_at1_at2.json")


def _check_mesh(reference, key, mesh):
    stored = reference.inputs["meshes"][key]
    assert hashlib.sha256(np.ascontiguousarray(mesh.nodes, "<f8").tobytes()).hexdigest() == stored["nodes_sha256_f8"]
    assert hashlib.sha256(np.ascontiguousarray(mesh.triangles, "<i8").tobytes()).hexdigest() == stored["triangles_sha256_i8"]


def _solve(mesh, ell, **kw):
    return solve_phase_field_fracture_2d(mesh, **{"youngs_modulus": E, "poisson_ratio": NU, "plane": "strain",
                                                  "critical_energy_release_rate": GC, "length_scale": ell, **kw})


@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_g9_homogeneous_bar(reference, model):
    ell = 1e-3
    mesh = rectangle_mesh(ell / 2, ell / 4, 4, 2)
    _check_mesh(reference, f"bar_{model}", mesh)
    a = reference.arrays
    r = _solve(mesh, ell, poisson_ratio=0.0, plane="stress", model=model, residual_stiffness=0.0,
               prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0, ("right", 0): ell / 2},
               load_factors=list(a[f"bar_{model}_load_factors"]), **SAME)
    reaction = np.array([h[mesh.boundary["right"], 0].sum() for h in r.reaction_force_per_depth_history])
    stored = a[f"bar_{model}_reaction"]
    assert np.abs(reaction - stored).max() <= 1e-6 * np.abs(stored).max()
    assert np.abs(r.damage_history.mean(axis=1) - a[f"bar_{model}_damage"]).max() <= 1e-5


@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_g9_optimal_profile_strip(reference, model):
    ell, cells = 1e-3, 8
    base = rectangle_mesh(20 * ell, 4 * ell, 20 * cells, 4 * cells)
    mesh = Mesh(base.nodes - [10 * ell, 0], base.triangles, base.boundary, base.boundary_edges)
    _check_mesh(reference, f"strip_{model}", mesh)
    crack = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0, atol=1e-9 * ell / cells, rtol=0))
    r = _solve(mesh, ell, model=model, residual_stiffness=0.0, load_factors=[1.0],
               prescribed_displacement={(int(n), c): 0.0 for n in range(len(mesh.nodes)) for c in (0, 1)},
               prescribed_damage={int(n): 1.0 for n in crack}, **SAME)
    a = reference.arrays
    order = np.lexsort(mesh.nodes.T[::-1])
    assert np.abs(mesh.nodes[order] - a[f"strip_{model}_coordinates"]).max() == 0.0
    assert np.abs(r.damage[order] - a[f"strip_{model}_damage"]).max() <= 1e-5
    stored = a[f"strip_{model}_fracture_energy"][0]
    assert abs(r.fracture_energy_per_depth[-1] - stored) <= 1e-6 * stored


def test_g9_notched_tension_with_the_spectral_split(reference):
    ell = 4e-5
    c = ell / 4
    mesh = tensor_mesh(np.linspace(0, 40 * c, 41), np.linspace(-10 * c, 10 * c, 21))
    _check_mesh(reference, "notched", mesh)
    p = mesh.nodes
    notch = np.flatnonzero((p[:, 0] <= 10 * c + 1e-12 * c) & (np.isclose(p[:, 1], 0, atol=1e-9 * c)
                                                               | np.isclose(p[:, 1], c, atol=1e-9 * c)))
    kw = dict(model="AT2", split="spectral", residual_stiffness=1e-6, prescribed_damage={int(n): 1.0 for n in notch},
              prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): 1.5e-6}, **SAME)
    a = reference.arrays
    r = _solve(mesh, ell, load_factors=list(a["notched_load_factors"]), **kw)
    reaction = np.array([h[mesh.boundary["top"], 1].sum() for h in r.reaction_force_per_depth_history])
    for ours, stored in ((reaction, a["notched_reaction"]), (r.strain_energy_per_depth, a["notched_strain_energy"]),
                         (r.fracture_energy_per_depth, a["notched_fracture_energy"])):
        assert np.abs(ours - stored).max() <= 1e-6 * np.abs(stored).max()
    order = np.lexsort(p.T[::-1])
    assert np.abs(p[order] - a["notched_coordinates"]).max() == 0.0
    assert np.abs(r.damage[order] - a["notched_damage"]).max() <= 1e-5
    # post hoc: the energy balance of this stable path, from the notch's own profile at zero load
    start = _solve(mesh, ell, load_factors=[0.0], **kw).fracture_energy_per_depth[-1]
    balance = np.abs(r.strain_energy_per_depth + r.fracture_energy_per_depth - start - r.external_work_per_depth)
    assert np.all(balance <= 0.02 * r.external_work_per_depth)
