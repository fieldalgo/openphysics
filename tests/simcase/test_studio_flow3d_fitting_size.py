# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The element size Studio's 3D flow refusal suggests passes the bound it names (review A8).

The shipped Stokes duct at 0.15 mm has 16,824 tetrahedra, over Studio's 10,000. The h⁻³ guess said 0.18 mm, whose
mesh has 14,304 and was refused again; the mesher rounds its divisions, and 0.21 mm (5,568) is the first that fits.
The suggestion is now meshed and counted before it is offered.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

import meshloom
from simcase.studio import flow3d_runs as f

if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

DUCT = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "flow_duct_stokes3d.json"


def duct(size):
    doc = json.loads(DUCT.read_text(encoding="utf-8"))
    doc["mesh"]["element_size"] = size
    return doc


def test_the_shipped_duct_at_0_15_mm_is_offered_a_size_that_fits():
    doc = duct("0.15 mm")
    tets = f._tetrahedra_at(doc, "0.15 mm")
    assert tets == 16824
    fit = f.fitting_size(doc, tets)
    assert fit == ("0.21 mm", 5568)
    assert f._tetrahedra_at(doc, fit[0]) <= f.MAX_TETRAHEDRA


def test_the_refusal_names_the_checked_size():
    import simcase
    from simcase import Document
    doc = duct("0.15 mm")
    built = simcase.build_thermal3d_mesh(doc, None)
    mesh = simcase.mesh3d_from_arrays(simcase.mesh3d_to_arrays(built, doc, None), doc, None)
    words, estimate = f.solve_check(copy.deepcopy(doc), mesh)
    assert estimate is None
    assert "A mesh.element_size of 0.21 mm fits (5,568 tetrahedra, meshed and counted)." in words


def test_no_size_is_offered_when_none_is_found():
    calls = []

    def never(size):
        calls.append(size)
        return 20000
    assert f.fitting_size(duct("0.15 mm"), 16824, count=never) is None
    assert len(calls) == f.FIT_TRIES
    sizes = [float(c.split(" ")[0]) for c in calls]
    assert sizes == sorted(sizes) and len(set(sizes)) == len(sizes)       # every candidate larger than the last


def test_a_document_of_several_components_is_not_searched():
    doc = duct("0.15 mm")
    doc["geometry"]["components"]["second"] = copy.deepcopy(next(iter(doc["geometry"]["components"].values())))
    assert f.fitting_size(doc, 16824) is None
