# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.solve_flow3d``: the 3D flow kinds' solve on a kept mesh (``build_thermal3d_mesh``'s, or its arrays read
back) is ``simcase.run``'s result bit for bit; another type and another component's mesh are refused."""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def duct(name, size):
    d = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    d["mesh"]["element_size"] = size
    return d


def digests(result):
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(result.arrays().items())}


@pytest.mark.parametrize("name,size", [("flow_duct_stokes3d", "0.35 mm"), ("flow_duct_navier_stokes3d", "0.5 mm")])
def test_solve_flow3d_on_the_kept_mesh_is_run(name, size):
    doc = duct(name, size)
    ran = simcase.run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    document = Document.from_dict(copy.deepcopy(doc))
    mesh = simcase.build_thermal3d_mesh(document)
    solved = simcase.solve_flow3d(document, mesh, verbose=False)
    assert digests(solved) == digests(ran)
    assert solved.summary()["volumetric_flow_rate"] == ran.summary()["volumetric_flow_rate"]
    assert solved.split_corner_tetrahedra == ran.split_corner_tetrahedra
    # the mesh's arrays read back give the same result
    again = simcase.solve_flow3d(document, simcase.mesh3d_from_arrays(simcase.mesh3d_to_arrays(mesh, document), document), verbose=False)
    assert digests(again) == digests(ran)


def test_solve_flow3d_refuses_another_type():
    doc = json.loads((EXAMPLES / "flow_lid_cavity.json").read_text(encoding="utf-8"))
    with pytest.raises(DocumentError, match="solve_flow3d takes a flow.stokes3d or flow.navier_stokes3d document"):
        simcase.solve_flow3d(Document.from_dict(doc), None, verbose=False)


def test_check_flow3d_gives_the_solve_mesh_without_solving():
    doc = duct("flow_duct_stokes3d", "0.35 mm")
    document = Document.from_dict(copy.deepcopy(doc))
    mesh = simcase.build_thermal3d_mesh(document)
    got = simcase.check_flow3d(document, mesh)
    ran = simcase.solve_flow3d(document, mesh, verbose=False)
    assert got["tetrahedra"] == len(ran.mesh.tets) and got["split_corner_tetrahedra"] == ran.split_corner_tetrahedra
    assert got["velocity_nodes"] == len(ran.velocity) and got["pressure_nodes"] == len(ran.pressure)
    assert got["unknowns"] == 3 * got["velocity_nodes"] + got["pressure_nodes"]
