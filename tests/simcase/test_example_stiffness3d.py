# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped 3D structural examples are not too stiff in bending: a user copies their meshes.

Linear tetrahedra lock in bending. "Too stiff" is 1 - (f / f1)^2, with f1 the first frequency of the shipped document.

- E1: against the Euler-Bernoulli cantilever, response_spectrum_cantilever and random_vibration_cantilever are at most
  5 % too stiff. (test_element_order_2_dynamics3d.py holds the harmonic, transient and vibro-acoustic plates.)
- E2: the first load factor of buckling_column is within 1 % of the shear-corrected (Engesser) column.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from refsol.buckling import cowper_shear_correction, shear_column

from simcase import Document, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def shipped(name: str) -> dict:
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


@pytest.mark.parametrize("name, key, young, density, length, height", [
    ("random_vibration_cantilever", "modal_frequency", 70e9, 2700.0, 0.12, 0.012),
    ("response_spectrum_cantilever", "frequency", 200e9, 7800.0, 1.0, 0.05)])
def test_e1_the_first_frequency_is_not_locked(name, key, young, density, length, height):
    beam = 1.8751040687 ** 2 / (2 * np.pi * length ** 2) * np.sqrt(young * height ** 2 / (12 * density))
    first = float(run(Document.from_dict(shipped(name)), verbose=False).arrays()[key][0])
    too_stiff = 1 - (beam / first) ** 2
    print(f"E1 {name}: {first:.2f} Hz against {beam:.2f} Hz, {too_stiff:.2%} too stiff")
    assert -0.01 <= too_stiff <= 0.05


def test_e2_the_buckling_example_is_near_the_shear_corrected_column():
    result = run(Document.from_dict(shipped("buckling_column")), verbose=False)
    e, nu, b, length, p = 200e9, 0.3, 0.02, 0.2, 100e6
    reference = shear_column(youngs_modulus=e, shear_modulus=e / (2 * (1 + nu)), second_moment_of_area=b ** 4 / 12,
                             cross_section_area=b * b,
                             shear_correction_factor=cowper_shear_correction(poisson_ratio=nu, kind="rectangle"),
                             length=length, kind="clamped-free", shear_model="engesser").critical_force / (p * b * b)
    print(f"E2 {result.load_factor[0]:.5f} against {reference:.5f}")
    assert abs(result.load_factor[0] / reference - 1) <= 0.01
