# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V31 of the pre-registered 3D plan on meshloom's own meshes: C2 and C3 written with ``meshine.write_msh`` and read
back with ``gmshio.read_msh`` and ``gmshio.to_fem3d`` (no Gmsh binary) keep their region names, nodes (bitwise),
(tetrahedron, region) pairs and per-tag boundary face sets. The same check on synthetic meshes is in
``tests/meshine/test_mesh3d.py``."""
import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)
gmshio = pytest.importorskip("gmshio")

from meshine.mesh3d import TetMesh, write_msh  # noqa: E402
from quality_cases import generate  # noqa: E402


def canonical(faces):
    return sorted(tuple(sorted(f)) for f in np.asarray(faces).tolist())


@pytest.mark.parametrize("case,h", [("C2", 0.12), ("C2", 0.06), ("C3", 0.8), ("C3", 0.4)])
def test_v31_meshloom_mesh_round_trips_through_gmshio(case, h, tmp_path):
    m = generate(case, h)
    mesh = TetMesh(nodes=m["nodes"], tetrahedra=m["tetrahedra"], regions=m["regions"],
                   region_names=list(m["region_names"]),
                   boundary_faces={k: np.asarray(v) for k, v in m["boundary_faces"].items()})
    back = gmshio.to_fem3d(gmshio.read_msh(write_msh(mesh, tmp_path / f"{case}.msh")))
    assert list(back.region_names) == mesh.region_names
    assert np.array_equal(back.nodes, mesh.nodes)                   # repr round-trips every float64
    assert sorted(zip(map(tuple, back.tetrahedra.tolist()), back.regions.tolist())) == \
        sorted(zip(map(tuple, mesh.tetrahedra.tolist()), mesh.regions.tolist()))
    assert list(back.boundary_faces) == list(mesh.boundary_faces)
    for tag, faces in mesh.boundary_faces.items():
        assert canonical(back.boundary_faces[tag]) == canonical(faces), tag
