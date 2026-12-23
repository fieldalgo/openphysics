# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Gate M1 over every ``meshine.generate`` call of the meshine tests: each returned mesh is conforming Delaunay,
on all elements and on each region's elements (``delaunay_check``)."""
import functools

import meshine
import meshine.refine

from delaunay_check import violations

_GENERATE = meshine.refine.generate


@functools.wraps(_GENERATE)
def _checked_generate(*args, **kwargs):
    mesh = _GENERATE(*args, **kwargs)
    total, per_region = violations(mesh)
    assert (total, per_region) == (0, 0), (
        f"meshine.generate returned a mesh that is not conforming Delaunay: {total} edge(s) over all elements, "
        f"{per_region} over the regions' own elements")
    return mesh


meshine.generate = _checked_generate
meshine.refine.generate = _checked_generate
