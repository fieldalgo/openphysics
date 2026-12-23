# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An elastic body vibrating in water against scikit-fem and Bempp-cl joined in a separate environment (D1).

The record (reference_values/bempp-cl/vibrating_solid.json) holds the displacement and the wet pressure of a free L-shaped
body on scikit-fem's own mesh, with the same elements, solved densely. Neither tool is imported here. Gates, registered
before the comparison: 1e-4 relative with a finer boundary-element quadrature, 1e-2 with the default one.
"""
from pathlib import Path

import numpy as np
from reference_loader import load_reference

from galerkin import _boundary_elements3d as elements
from galerkin import vibroacoustics3d_exterior as module
from galerkin.mesh3d import Mesh3D

HERE = Path(__file__).resolve().parent
FINER = elements.Quadrature(far=6, singular=6, near=2.5, near_points=4)


def test_d1_same_mesh_as_scikit_fem_and_bempp(monkeypatch):
    monkeypatch.setenv("OPENPHYSICS_GALERKIN_THREADS", "auto")                    # same bits, shorter wait
    ref = load_reference(HERE / "reference_values/bempp-cl/vibrating_solid.json")
    data, a = ref.inputs, ref.arrays
    mesh = Mesh3D(np.array(a["nodes"]), np.array(a["tetrahedra"], dtype=np.int64))
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces={"wet": mesh.outward_boundary_faces()})
    solid = module._Solid(mesh, data["mass_density"], data["youngs_modulus"], data["poisson_ratio"], None)
    assert np.array_equal(solid.wet_nodes, a["wet_nodes"])
    force = solid.load(None, {"wet": np.array(data["traction_real"]) + 1j * np.array(data["traction_imag"])})
    gaps = []
    for rule in (FINER, elements.DEFAULT):
        row = module._solve_one(solid, force, data["frequency"], data["fluid_mass_density"], data["speed_of_sound"], 0.0,
                                0.0, None, True, rule)
        gaps.append([np.linalg.norm(row[0].reshape(-1, 3) - a["displacement"]) / np.linalg.norm(a["displacement"]),
                     np.linalg.norm(row[1].acoustic_pressure - a["pressure"]) / np.linalg.norm(a["pressure"]),
                     abs(row[4] / float(a["radiated_power"][0]) - 1)])
    print("displacement, pressure, power: finer", gaps[0], "default", gaps[1])
    assert max(gaps[0]) <= 1e-4
    assert max(gaps[1]) <= 1e-2
