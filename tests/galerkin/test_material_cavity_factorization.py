# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The material cavity's sparse LU factorizations and their options.

The shifted operators S - sigma M (the eigen search) and T(l0) (the impedance iteration) are
complex symmetric: they are factored with the MMD_AT_PLUS_A ordering and SuperLU's symmetric
mode, which prefers the diagonal pivot, at its default threshold 1.0. The gradient Gram matrix
keeps the ordering alone.
"""

import numpy as np
import pytest

from galerkin import CavityMaterialRegion, solve_material_cavity_box
from galerkin import material_cavity

SHIFTED = {"permc_spec": "MMD_AT_PLUS_A", "diag_pivot_thresh": 1.0, "options": {"SymmetricMode": True}}
GRAM = {"permc_spec": "MMD_AT_PLUS_A"}


@pytest.fixture
def factored(monkeypatch):
    calls = []
    inner = material_cavity.spla.splu

    def splu(matrix, *args, **kwargs):
        calls.append((matrix.shape[0], args, kwargs))
        return inner(matrix, *args, **kwargs)

    monkeypatch.setattr(material_cavity.spla, "splu", splu)
    return calls


def test_the_shifted_operators_use_the_symmetric_mode_and_the_gram_matrix_the_ordering_alone(factored):
    slab = CavityMaterialRegion(lower_corner_position=(0, 0, 0), upper_corner_position=(1.0, 0.8, 0.3),
                                relative_permittivity=4 + 0.4j)
    result = solve_material_cavity_box(box_size=(1.0, 0.8, 0.6), subdivision_count=(4, 4, 4), regions=[slab],
                                       mode_count=3, target_frequency=150e6,
                                       electrical_conductivity={"z0": 5.8e7})
    free = result.mass_normalized_electric_field_line_integral.shape[0] - result.pec_edges.size
    shifted = [(args, kwargs) for size, args, kwargs in factored if size == free]
    gram = [(args, kwargs) for size, args, kwargs in factored if size != free]
    # One eigen search plus one impedance iteration per mode (or a group's repeated searches).
    assert len(shifted) >= 2 and len(gram) == 1
    assert all(args == () and kwargs == SHIFTED for args, kwargs in shifted)
    assert gram == [((), GRAM)]
