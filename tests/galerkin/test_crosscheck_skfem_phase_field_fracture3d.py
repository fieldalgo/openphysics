# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.phase_field_fracture3d against stored scikit-fem values (same meshes, functional and load paths).

Criterion T6, registered 2026-12-23: an independent implementation with scikit-fem 12.0.2 (its own 3x3 splits,
Newton iteration with a finite-difference tangent and L-BFGS-B damage bounds), both run to a damage change of 1e-9
per staggered iteration. The homogeneous bars (AT1, AT2) and a notched tension block (2880 tetrahedra, AT2,
spectral split, 10 steps): damage max-abs <= 1e-5, reactions and energies <= 1e-6 of the largest stored value.
The notched block is slow; the post hoc energy balance of its stable path is checked with it (T7(b) form).
"""
import hashlib
import warnings
from pathlib import Path

import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.phase_field_fracture3d import PhaseFieldStrengthWarning, solve_phase_field_fracture_3d
from phase_field3d_meshes import E, GC, NU
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
pytestmark = [pytest.mark.filterwarnings("error::galerkin.phase_field_fracture2d.PhaseFieldResolutionWarning"),
              # bodies smaller than 4 l (the homogeneous bars) warn of the length scale; not what these tests check
              pytest.mark.filterwarnings("ignore:length_scale .* times the body:UserWarning")]
SAME = dict(damage_tolerance=1e-9, energy_tolerance=1e-14)


@pytest.fixture(scope="module")
def reference():
    return load_reference(HERE / "phase_field_fracture3d_at1_at2.json")


def _check_mesh(reference, key, mesh):
    stored = reference.inputs["meshes"][key]
    assert hashlib.sha256(np.ascontiguousarray(mesh.nodes, "<f8").tobytes()).hexdigest() == stored["nodes_sha256_f8"]
    assert hashlib.sha256(np.ascontiguousarray(mesh.tets, "<i8").tobytes()).hexdigest() == stored["tets_sha256_i8"]


def _solve(mesh, ell, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", PhaseFieldStrengthWarning)
        return solve_phase_field_fracture_3d(mesh, **{"youngs_modulus": E, "poisson_ratio": NU,
                                                      "critical_energy_release_rate": GC, "length_scale": ell, **kw})


@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_t6_homogeneous_bar(reference, model):
    ell = 1e-3
    mesh = box_mesh(ell / 2, ell / 4, ell / 4, 4, 2, 2)
    _check_mesh(reference, f"bar_{model}", mesh)
    a = reference.arrays
    r = _solve(mesh, ell, poisson_ratio=0.0, model=model, residual_stiffness=0.0,
               prescribed_displacement={("x0", 0): 0.0, ("y0", 1): 0.0, ("z0", 2): 0.0, ("x1", 0): ell / 2},
               load_factors=list(a[f"bar_{model}_load_factors"]), **SAME)
    reaction = np.array([h[mesh.boundary["x1"], 0].sum() for h in r.reaction_force_history])
    stored = a[f"bar_{model}_reaction"]
    assert np.abs(reaction - stored).max() <= 1e-6 * np.abs(stored).max()
    assert np.abs(r.damage_history.mean(axis=1) - a[f"bar_{model}_damage"]).max() <= 1e-5


@pytest.mark.slow
def test_t6_notched_tension_block_with_the_spectral_split(reference):
    ell = 4e-5
    h = ell / 4
    base = box_mesh(20 * h, 12 * h, 2 * h, 20, 12, 2)
    mesh = Mesh3D(base.nodes - [0.0, 6 * h, 0.0], base.tets, base.boundary)
    _check_mesh(reference, "notched", mesh)
    p = mesh.nodes
    notch = np.flatnonzero((p[:, 0] <= 5 * h + 1e-12 * h) & (np.isclose(p[:, 1], 0, atol=1e-9 * h)
                                                              | np.isclose(p[:, 1], h, atol=1e-9 * h)))
    kw = dict(model="AT2", split="spectral", residual_stiffness=1e-6, prescribed_damage={int(n): 1.0 for n in notch},
              prescribed_displacement={("y0", 0): 0.0, ("y0", 1): 0.0, ("y0", 2): 0.0, ("y1", 1): 9e-7}, **SAME)
    a = reference.arrays
    r = _solve(mesh, ell, load_factors=list(a["notched_load_factors"]), **kw)
    reaction = np.array([hh[mesh.boundary["y1"], 1].sum() for hh in r.reaction_force_history])
    for ours, stored in ((reaction, a["notched_reaction"]), (r.strain_energy, a["notched_strain_energy"]),
                         (r.fracture_energy, a["notched_fracture_energy"])):
        assert np.abs(ours - stored).max() <= 1e-6 * np.abs(stored).max()
    order = np.lexsort(p.T[::-1])
    assert np.abs(p[order] - a["notched_coordinates"]).max() == 0.0
    assert np.abs(r.damage[order] - a["notched_damage"]).max() <= 1e-5
    start = _solve(mesh, ell, load_factors=[0.0], **kw).fracture_energy[-1]
    balance = np.abs(r.strain_energy + r.fracture_energy - start - r.external_work)
    assert np.all(balance <= 0.02 * r.external_work)
