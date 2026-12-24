# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""BT5 (registered 2026-12-15): the example column of ``mechanics.buckling3d``
(``examples/simcase/buckling_column.json``, 20 x 20 x 200 mm steel, z0 fixed, 100 MPa on z1, clamped-free) at
``element_order: 2`` and 5 mm: the first load factor within 1 % of the Engesser column
(``refsol.buckling.shear_column``, clamped-free, Cowper kappa); element_order 1 is +19.4 % there (the docs)."""
import json
from pathlib import Path

import pytest

from refsol.buckling import cowper_shear_correction, shear_column
from simcase import Document, run

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "buckling_column.json"


def test_bt5_the_example_column_at_element_order_2():
    data = json.loads(EXAMPLE.read_text())
    data["mesh"]["element_size"] = "5 mm"        # the registered mesh; the example is shipped on 10 mm
    assert data["physics"]["buckling"]["element_order"] == 2
    result = run(Document.from_dict(data), verbose=False)
    e, nu, b, length, p = 200e9, 0.3, 0.02, 0.2, 100e6
    reference = shear_column(youngs_modulus=e, shear_modulus=e / (2 * (1 + nu)), second_moment_of_area=b ** 4 / 12,
                             cross_section_area=b * b,
                             shear_correction_factor=cowper_shear_correction(poisson_ratio=nu, kind="rectangle"),
                             length=length, kind="clamped-free", shear_model="engesser").critical_force / (p * b * b)
    error = result.load_factor[0] / reference - 1
    print("BT5", result.load_factor, reference, f"{error:.4%}")
    assert abs(error) <= 0.01
