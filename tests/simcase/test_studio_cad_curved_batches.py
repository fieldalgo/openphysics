# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An element's Jacobian bounds are the same bits whatever elements are computed beside it (cad_document_v16.md section 17).

``cad_curved._settle`` compares the bounds of a few elements with those found for the whole mesh. As a matrix product over
all elements the Bernstein coefficients came out differently in the last bit for 42 of the 418 batches below on a Linux
x86-64 processor, 251 with two other kernels of the same library. No CAD worker is needed."""
import numpy as np

from simcase.studio import cad_curved


def test_an_element_s_bounds_do_not_depend_on_its_batch():
    points = np.random.default_rng(1).random((4000, 10, 3))
    corners = np.array([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)], dtype=float)
    straight = np.vstack((corners, corners[cad_curved.EDGES].mean(axis=1)))
    for nodes in (points, straight + 0.2 * (points - 0.5)):
        whole = cad_curved._least(nodes)
        assert np.isfinite(whole[1]).any()
        for size in (1, 2, 3, 5, 7, 8, 11, 16, 23, 40):
            for first in range(0, len(nodes) - size, 97):
                part = slice(first, first + size)
                for some, every in zip(cad_curved._least(nodes[part]), whole, strict=True):
                    assert np.array_equal(some, every[part]), (size, first)
