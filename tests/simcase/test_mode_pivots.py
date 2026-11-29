# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase's scalar peak normalization picks the node galerkin's "peak" convention picks, ties included."""
import numpy as np
import pytest

from galerkin import rectangle_mesh
from galerkin.mode_overlap import normalize_scalar
from galerkin.core.pivots import pivot_index as galerkin_pivot
from simcase._pivots import pivot_index as simcase_pivot


def _mirror_field(mesh, phase):
    # odd in x about the centre line: every peak has an equally large mirror image of opposite sign
    x, y = mesh.nodes[:, 0], mesh.nodes[:, 1]
    return np.sin(2 * np.pi * x) * np.sin(np.pi * y) * np.exp(1j * phase)


@pytest.mark.parametrize("phase", [0.0, 0.4, 2.0])
@pytest.mark.parametrize("nudge", [0, 1, -1])
def test_simcase_and_galerkin_peak_choose_the_same_node(phase, nudge):
    mesh = rectangle_mesh(1.0, 1.0, 8, 8)
    phi = _mirror_field(mesh, phase)
    size = abs(phi)
    tied = np.flatnonzero(size >= (1 - 1e-12) * size.max())
    assert len(tied) >= 2                                 # the case the rule is for
    if nudge:                                             # one ulp on the higher index of the tie
        k = tied[-1]
        phi[k] = phi[k] * (1 + nudge * np.finfo(float).eps)
    i = simcase_pivot(phi)
    assert i == galerkin_pivot(phi) == tied[0]
    np.testing.assert_array_equal(normalize_scalar(mesh, phi, "peak"), phi / phi[i])
    columns = np.stack([phi, phi[::-1]], axis=1)
    np.testing.assert_array_equal(simcase_pivot(columns, axis=0), galerkin_pivot(columns, axis=0))
