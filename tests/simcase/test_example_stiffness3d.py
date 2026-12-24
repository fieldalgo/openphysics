# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped 3D structural examples are not too stiff in bending: a user copies their meshes.

Linear tetrahedra lock in bending. "Too stiff" is 1 - (f / f1)^2, with f1 the first frequency of the shipped document
and f that of galerkin's modes on ten-node tetrahedra of the same body.

- E1: random_vibration_cantilever and response_spectrum_cantilever are at most 5 % too stiff.
- E2: the first load factor of buckling_column is within 1 % of the shear-corrected (Engesser) column.
- E3: the examples whose mesh stays coarse (harmonic_plate, transient_plate, vibroacoustic_plate_cavity) say so in
  their name.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np
import pytest
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from refsol.buckling import cowper_shear_correction, shear_column

from simcase import Document, build_thermal3d_mesh, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def shipped(name: str) -> dict:
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


@pytest.mark.parametrize("name, quadratic_size, key", [
    ("random_vibration_cantilever", "4 mm", "modal_frequency"),
    pytest.param("response_spectrum_cantilever", "25 mm", "frequency", marks=pytest.mark.slow)])
def test_e1_the_first_frequency_is_not_locked(name, quadratic_size, key):
    data = shipped(name)
    coarse = copy.deepcopy(data)
    coarse["mesh"]["element_size"] = quadratic_size
    mesh = QuadraticMesh3D(build_thermal3d_mesh(coarse).mesh)
    (material,) = Document.from_dict(coarse).si["materials"].values()
    clamped = np.flatnonzero(np.abs(np.asarray(mesh.nodes)[:, 0]) < 1e-12)
    reference = float(solve_prestressed_modes_3d(
        mesh, prescribed_displacement={(int(n), c): 0.0 for n in clamped for c in range(3)}, mode_count=1,
        **{k: material[k] for k in ("youngs_modulus", "poisson_ratio", "mass_density")}).frequency[0])
    first = float(run(Document.from_dict(data), verbose=False).arrays()[key][0])
    too_stiff = 1 - (reference / first) ** 2
    print(f"E1 {name}: {first:.2f} Hz against {reference:.2f} Hz, {too_stiff:.2%} too stiff")
    assert 0 <= too_stiff <= 0.05


def test_e2_the_buckling_example_is_near_the_shear_corrected_column():
    result = run(Document.from_dict(shipped("buckling_column")), verbose=False)
    e, nu, b, length, p = 200e9, 0.3, 0.02, 0.2, 100e6
    reference = shear_column(youngs_modulus=e, shear_modulus=e / (2 * (1 + nu)), second_moment_of_area=b ** 4 / 12,
                             cross_section_area=b * b,
                             shear_correction_factor=cowper_shear_correction(poisson_ratio=nu, kind="rectangle"),
                             length=length, kind="clamped-free", shear_model="engesser").critical_force / (p * b * b)
    print(f"E2 {result.load_factor[0]:.5f} against {reference:.5f}")
    assert abs(result.load_factor[0] / reference - 1) <= 0.01


@pytest.mark.parametrize("name", ["harmonic_plate", "transient_plate", "vibroacoustic_plate_cavity"])
def test_e3_a_coarse_example_says_so_in_its_name(name):
    assert "(coarse mesh: " in shipped(name)["name"]
