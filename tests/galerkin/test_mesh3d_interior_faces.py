# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``Mesh3D.interior_faces``: named faces inside a mesh, their rules, and every galerkin function that copies, lifts,
refines or writes a mesh (simcase's are in tests/simcase/test_interior_faces_kept.py)."""
import copy

import numpy as np
import pytest

from galerkin import Mesh3D, QuadraticMesh3D, box_mesh, write_msh
from galerkin._cavity_common import normalized_mesh
from galerkin._moving import moved_mesh
from galerkin.adaptive3d import solve_steady_heat_adaptive_3d
from galerkin.conjugate_heat3d import region_submesh_3d
from galerkin.homogenization import mirror_octant_cell
from galerkin.mesh3d import OUTWARD_FACES, MeshCheckError
from galerkin.piezoelectric3d import solve_piezoelectric_3d


def plane(mesh, axis, value):
    """The interior faces of ``mesh`` in a coordinate plane, wound out of the tetrahedra below it."""
    faces = mesh.tets[:, OUTWARD_FACES]
    on = np.isclose(mesh.nodes[faces][..., axis], value).all(axis=2)
    below = mesh.nodes[mesh.tets].mean(axis=1)[:, axis] < value
    return faces[on & below[:, None]]


def with_faces(mesh, regions=None, names=None, **interior):
    return Mesh3D(mesh.nodes, mesh.tets.copy(), regions=mesh.regions if regions is None else regions,
                  region_names=names or mesh.region_names, tagged_faces=mesh.tagged_faces, interior_faces=interior)


def plated(shape=(2, 2, 2)):
    """A box whose region ``b`` is x > 0.5, with ``wall`` between the regions and ``plate`` (z = 0.5) inside both."""
    box = box_mesh(1.0, 1.0, 1.0, *shape)
    regions = (box.nodes[box.tets].mean(axis=1)[:, 0] > 0.5).astype(int)
    return with_faces(box, regions, ["a", "b"], wall=plane(box, 0, 0.5), plate=plane(box, 2, 0.5)).check()


def normals(nodes, faces):
    p = nodes[faces[:, :3]]
    return np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]) / 2


def same(one, other):
    assert list(one) == list(other)
    for name in one:
        assert np.array_equal(one[name], other[name])


def test_the_rules():
    box = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    good = plane(box, 0, 0.5)
    assert len(good) == 8
    assert with_faces(box, plate=good, other=plane(box, 1, 0.5)).check().interior_faces["plate"].shape == (8, 3)
    with_faces(box, plate=good[:, [0, 2, 1]]).check()                         # either winding
    diagonal = box.tets[0][[0, 1, 3]]
    outer = box.tagged_faces["x0"]
    for interior, words in ((dict(plate=np.vstack([good, outer[:2]])), r"2 faces of interior_faces\['plate'\] do not lie between"),
                            (dict(plate=np.vstack([good, [[0, 1, 26]]])), "1 faces .* do not lie between"),
                            (dict(plate=good, again=good[:1, [1, 2, 0]]), r"more than once.*\['again', 'plate'\]"),
                            (dict(plate=np.vstack([good, good[:1]])), r"more than once.*\['plate'\]"),
                            (dict(x0=good), r"share the names \['x0'\]"),
                            (dict(plate=[[0, 1, 27]]), "outside"), (dict(plate=[[-1, 0, 1]]), "outside")):
        with pytest.raises(MeshCheckError, match=words):
            with_faces(box, **interior).check()
        with pytest.raises(MeshCheckError, match=words):
            QuadraticMesh3D(with_faces(box, **interior))
    with_faces(box, one=diagonal[None]).check()                               # a single face between two tetrahedra
    # without tagged faces the rules hold too, and exterior faces need no tag
    bare = Mesh3D(box.nodes, box.tets.copy(), interior_faces={"plate": good})
    assert bare.validate() == []
    assert len(Mesh3D(box.nodes, box.tets.copy(), interior_faces={"plate": outer}).validate()) == 1
    assert box.interior_faces == {} and Mesh3D(box.nodes, box.tets.copy()).interior_faces == {}


def test_the_quadratic_mesh_lifts_them():
    mesh = plated()
    lifted = QuadraticMesh3D.from_mesh(mesh)
    same(lifted.linear_mesh.interior_faces, mesh.interior_faces)
    for name, faces in lifted.interior_faces.items():
        assert faces.shape == (len(mesh.interior_faces[name]), 6)
        assert np.array_equal(faces[:, :3], mesh.interior_faces[name])
        for k, (i, j) in enumerate(((0, 1), (1, 2), (2, 0))):
            assert np.allclose(lifted.nodes[faces[:, 3 + k]], (lifted.nodes[faces[:, i]] + lifted.nodes[faces[:, j]]) / 2)
        with pytest.raises(ValueError):
            faces[0, 0] = 0
    mesh.interior_faces["plate"][:] = 0                                       # a snapshot, not a view
    assert lifted.linear_mesh.interior_faces["plate"].any()


def test_copies_keep_them():
    mesh = plated()
    same(copy.copy(mesh).interior_faces, mesh.interior_faces)
    same(normalized_mesh(mesh, "a solver")[0].interior_faces, mesh.interior_faces)
    same(moved_mesh(mesh, np.ones((mesh.num_nodes, 3)), 0.1).interior_faces, mesh.interior_faces)
    identity = np.diag([3.0, 3, 3, 1, 1, 1]) * 1e10
    solved = solve_piezoelectric_3d(mesh, elasticity_tensor=identity, piezoelectric_stress_coefficient=np.zeros((3, 6)),
                                    relative_permittivity=1.0, prescribed_displacement={"z0": (0.0, 0.0, 0.0)},
                                    prescribed_electric_potential={"z0": 0.0})
    same(solved.mesh.interior_faces, mesh.interior_faces)
    assert solved.mesh.interior_faces["plate"] is not mesh.interior_faces["plate"]


def test_refinement_keeps_the_surface():
    """Newest-vertex bisection: the pieces of each surface cover it once, wound as before, on a mesh that passes the check."""
    mesh = plated()
    mesh.interior_faces["wall"] = mesh.interior_faces["wall"][:, [0, 2, 1]]    # the other winding
    result = solve_steady_heat_adaptive_3d(mesh, thermal_conductivity=1.0, relative_tolerance=1e-9,
                                           prescribed_temperature={"x0": 0.0, "x1": 1.0, "z1": 5.0}, node_count_limit=400)
    fine = result.mesh.check()
    assert fine.num_nodes > 300 and list(fine.interior_faces) == ["wall", "plate"]
    for name, axis, sign in (("wall", 0, -1.0), ("plate", 2, 1.0)):
        faces = fine.interior_faces[name]
        assert len(faces) > 8 and np.allclose(fine.nodes[faces][..., axis], 0.5)
        n = normals(fine.nodes, faces)
        assert (sign * n[:, axis] > 0).all() and sign * n[:, axis].sum() == pytest.approx(1.0, rel=1e-12)


def test_a_mirrored_octant_keeps_them():
    octant = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    full = mirror_octant_cell(with_faces(octant, wall=plane(octant, 0, 0.5))).check()
    faces = full.interior_faces["wall"]
    x = full.nodes[faces][..., 0]
    low, high = np.isclose(x, 0.5).all(axis=1), np.isclose(x, 1.5).all(axis=1)
    n = normals(full.nodes, faces)[:, 0]
    assert (low | high).all() and n[low].sum() == pytest.approx(4.0) and n[high].sum() == pytest.approx(-4.0)
    assert (n[low] > 0).all() and (n[high] < 0).all()                         # side 1 stays side 1


def test_a_submesh_keeps_what_lies_inside_it():
    mesh = plated()
    part = region_submesh_3d(mesh, "a").check()
    assert list(part.interior_faces) == ["plate"]                             # the wall is its exterior now
    p = part.nodes[part.interior_faces["plate"]]
    assert np.allclose(p[..., 2], 0.5) and p[..., 0].max() == 0.5
    assert np.abs(normals(part.nodes, part.interior_faces["plate"])).sum() == pytest.approx(0.5)
    whole = region_submesh_3d(mesh, ["a", "b"]).check()
    same(whole.interior_faces, mesh.interior_faces)


def test_write_msh_refuses_what_read_msh_cannot_read(tmp_path):
    mesh = plated()
    with pytest.raises(ValueError, match=r"interior_faces \['plate', 'wall'\]"):
        write_msh(mesh, tmp_path / "a.msh")
    assert not (tmp_path / "a.msh").exists()
    mesh.interior_faces = {}
    write_msh(mesh, tmp_path / "a.msh")
