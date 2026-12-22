# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Exterior acoustics against stored Bempp-cl 0.4.2 surface pressures on the same meshes (code-to-code, K8).

The record (reference_values/bempp-cl/rigid_scattering.json) holds the total pressure of two rigid unit spheres and
of a rigid unit cube in an oblique plane wave, solved in a separate environment with the same P1 space, equation and
coupling. Bempp is never imported here. Gates, registered before the comparison, on the relative surface L2
difference: 1e-5 with a finer quadrature, 1e-3 with the default one.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest
from reference_loader import load_reference

import acoustics3d_boundary_cases as cases
from galerkin import _boundary_elements3d as elements
from galerkin import acoustics3d_boundary as module

HERE = Path(__file__).resolve().parent
FINER = elements.Quadrature(far=6, singular=6, near=2.5, near_points=4)


@pytest.mark.parametrize("name", ["two_spheres", "cube"])
def test_k8_same_mesh_as_bempp(name, monkeypatch):
    monkeypatch.setenv("OPENPHYSICS_GALERKIN_THREADS", "auto")                    # same bits, shorter wait
    ref = load_reference(HERE / "reference_values/bempp-cl/rigid_scattering.json")
    mesh = {"two_spheres": lambda: cases.two_spheres_mesh(4), "cube": lambda: cases.cube_mesh(6)}[name]()
    stored = ref.inputs["mesh"][name]
    assert len(mesh[0]) == stored["nodes"]
    assert hashlib.sha256(np.ascontiguousarray(mesh[1], dtype="<i8").tobytes()).hexdigest() == stored["triangles_sha256"]
    surface = module.ClosedSurface3D(*mesh)
    wave = module.PlaneWave(direction=ref.inputs["direction"], acoustic_pressure=1.0)
    zero = np.zeros((surface.num_triangles, 1), dtype=complex)
    gaps = [cases.relative_error(*mesh, module._solve_loads(surface, ref.inputs["wavenumber"][name], zero, [wave],
                                                            rule)[:, 0], ref.arrays[f"{name}_pressure"])
            for rule in (FINER, elements.DEFAULT)]
    print(name, "finer, default quadrature against Bempp-cl:", gaps)
    assert gaps[0] <= 1e-5
    assert gaps[1] <= 1e-3
