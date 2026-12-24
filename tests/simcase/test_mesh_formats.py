# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Abaqus input and Nastran bulk data meshes (simcase.mesh_formats): round trips that keep region and
boundary tags, meshio 5.3 as the independent reader, foreign-file variants and refusals by name."""

import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

from meshine import Domain, TetMesh, box_sides, check, extrude, generate, rectangle
from meshine.mesh3d import interface_faces
from simcase import mesh_formats
from simcase.mesh_formats import read_abaqus, read_nastran, write_abaqus, write_nastran

ROOT = Path(__file__).resolve().parents[2]
#: C3D4 faces as 1-based node positions, from the Abaqus documentation's element face table; typed here,
#: not imported from the implementation
ABAQUS_C3D4_FACES = {"S1": (1, 2, 3), "S2": (1, 4, 2), "S3": (2, 4, 3), "S4": (3, 4, 1)}


#: M1 and M2 as meshine generated them on Linux (written by ``python tests/simcase/test_mesh_formats.py``). The
#: meshes are frozen because meshine's Qhull triangulation breaks exact ties differently on macOS, which gave other
#: meshes there and so other Exodus bytes than the stored readings were made from.
FROZEN = ROOT / "tests" / "simcase" / "data" / "exodus" / "meshes_m1_m2.npz"
FROZEN_SHA256 = "b15b96bbe13086bef0575d39c03520a595919c9c34cd0ae3a3c86897c3d8b1bf"


def _generated_m1():
    """M1: two footprint regions, two layers, three materials; non-integer coordinates; six tags."""
    d = Domain(size=0.23)
    d.add_region("core", rectangle(0.3, 0.2, 0.7, 0.6))
    d.add_region("frame", rectangle(0, 0, 1.1, 0.9), holes=[rectangle(0.3, 0.2, 0.7, 0.6)])
    return check(extrude(generate(d, box_sides(0, 1.1, 0, 0.9)), [0.0, 0.37, 0.81],
                         {"core": ["Si", "Cu"], "frame": ["Si", "oxide"]}, size=0.2))


def _generated_m2():
    """M2: one region, millimetre-sized, with irrational-looking coordinates."""
    d = Domain(size=0.0031)
    d.add_region("block", rectangle(0, 0, 0.0127, 0.0093))
    return check(extrude(generate(d, box_sides(0, 0.0127, 0, 0.0093)), [-0.0011, 0.0042], size=0.0029))


def _write_frozen(path=FROZEN):
    """Write the generated M1 and M2 (every array and the order of names) to ``path``."""
    arrays = {}
    for name, make in (("M1", _generated_m1), ("M2", _generated_m2)):
        m = make()
        arrays.update({f"{name}/nodes": m.nodes, f"{name}/tetrahedra": m.tetrahedra, f"{name}/regions": m.regions,
                       f"{name}/region_names": np.array(m.region_names),
                       f"{name}/boundary_names": np.array(list(m.boundary_faces)),
                       f"{name}/interface_pairs": np.array(list(m.interfaces), dtype=str).reshape(-1, 2)})
        for tag in m.boundary_faces:
            arrays[f"{name}/boundary_faces/{tag}"] = m.boundary_faces[tag]
            arrays[f"{name}/boundary_nodes/{tag}"] = m.boundary_nodes[tag]
        for a, b in m.interfaces:
            arrays[f"{name}/interfaces/{a}/{b}"] = m.interfaces[(a, b)]
    np.savez(path, **arrays)


def _frozen(name):
    """M1 or M2 from the frozen file, as the same ``TetMesh``."""
    with np.load(FROZEN, allow_pickle=False) as f:
        a = {key: f[key] for key in f.files if key.startswith(f"{name}/")}
    tags = [str(t) for t in a[f"{name}/boundary_names"]]
    mesh = TetMesh(nodes=a[f"{name}/nodes"], tetrahedra=a[f"{name}/tetrahedra"], regions=a[f"{name}/regions"],
                   region_names=[str(r) for r in a[f"{name}/region_names"]],
                   boundary_faces={t: a[f"{name}/boundary_faces/{t}"] for t in tags},
                   boundary_nodes={t: a[f"{name}/boundary_nodes/{t}"] for t in tags},
                   interfaces={(str(x), str(y)): a[f"{name}/interfaces/{x}/{y}"]
                               for x, y in a[f"{name}/interface_pairs"]})
    return check(mesh)


def _m1():
    return _frozen("M1")


def _m2():
    return _frozen("M2")


def _m3():
    """M3: M1 with its tetrahedra shuffled, so the regions interleave in tetrahedron order."""
    m = _m1()
    order = np.random.default_rng(7).permutation(len(m.tetrahedra))
    out = TetMesh(nodes=m.nodes, tetrahedra=m.tetrahedra[order], regions=m.regions[order],
                  region_names=m.region_names, boundary_faces=m.boundary_faces)
    out.interfaces = interface_faces(out)
    return check(out)


MESHES = {"M1": _m1, "M2": _m2, "M3": _m3}


def _rotated(face):
    """An oriented face rotated so that its smallest node comes first (keeps the winding)."""
    k = int(np.argmin(face))
    return tuple(int(v) for v in np.roll(face, -k))


def _assert_tags(read, original):
    assert list(read.boundary_faces) == list(original.boundary_faces)
    for tag, faces in original.boundary_faces.items():
        assert [_rotated(f) for f in read.boundary_faces[tag]] == [_rotated(f) for f in faces], tag
        assert np.array_equal(read.boundary_nodes[tag], original.boundary_nodes[tag]), tag


def _assert_identical(a, b):
    assert np.array_equal(a.nodes, b.nodes) and a.nodes.dtype == b.nodes.dtype
    assert np.array_equal(a.tetrahedra, b.tetrahedra) and np.array_equal(a.regions, b.regions)
    assert a.region_names == b.region_names and list(a.boundary_faces) == list(b.boundary_faces)
    for tag in a.boundary_faces:
        assert np.array_equal(a.boundary_faces[tag], b.boundary_faces[tag])
        assert np.array_equal(a.boundary_nodes[tag], b.boundary_nodes[tag])
    assert list(a.interfaces) == list(b.interfaces)
    for key in a.interfaces:
        assert np.array_equal(a.interfaces[key], b.interfaces[key])


def test_the_test_meshes_are_what_the_registration_names():
    import hashlib
    assert hashlib.sha256(FROZEN.read_bytes()).hexdigest() == FROZEN_SHA256
    m1, m3 = _m1(), _m3()
    assert (len(m1.nodes), len(m1.tetrahedra), len(_m2().nodes), len(_m2().tetrahedra)) == (294, 1080, 105, 282)
    assert len(m1.tetrahedra) >= 1000 and len(m1.boundary_faces) >= 6 and len(m1.region_names) >= 2
    assert np.any(m1.nodes != np.round(m1.nodes))
    assert np.count_nonzero(np.diff(m3.regions)) > 100


@pytest.mark.parametrize("name", sorted(MESHES))
def test_abaqus_write_read_keeps_the_mesh_and_its_tags(tmp_path, name):
    """C1 and C2."""
    mesh = MESHES[name]()
    first = write_abaqus(mesh, tmp_path / "a.inp")
    read = check(read_abaqus(first))
    assert np.array_equal(read.nodes, mesh.nodes)
    assert np.array_equal(read.tetrahedra, mesh.tetrahedra) and np.array_equal(read.regions, mesh.regions)
    assert read.region_names == mesh.region_names
    _assert_tags(read, mesh)
    second = write_abaqus(read, tmp_path / "b.inp")
    assert second.read_bytes() == first.read_bytes()
    _assert_identical(read_abaqus(second), read)


@pytest.mark.parametrize("name", sorted(MESHES))
def test_abaqus_surfaces_follow_the_documented_c3d4_face_table(tmp_path, name):
    """C4: every *SURFACE line rebuilt with the documentation's face table gives the original face."""
    mesh = MESHES[name]()
    lines = write_abaqus(mesh, tmp_path / "a.inp").read_text().splitlines()
    for tag, faces in mesh.boundary_faces.items():
        start = lines.index(f"*SURFACE, TYPE=ELEMENT, NAME={tag}") + 1
        entries = [line.split(", ") for line in lines[start:start + len(faces)]]
        rebuilt = [{int(mesh.tetrahedra[int(e) - 1][p - 1]) for p in ABAQUS_C3D4_FACES[s]} for e, s in entries]
        assert rebuilt == [set(f.tolist()) for f in faces], tag


@pytest.mark.parametrize("name", sorted(MESHES))
def test_meshio_reads_our_abaqus_file(tmp_path, name):
    """C3."""
    meshio = pytest.importorskip("meshio")
    mesh = MESHES[name]()
    got = meshio.abaqus.read(write_abaqus(mesh, tmp_path / "a.inp"))
    assert np.array_equal(got.points, mesh.nodes)
    assert [c.type for c in got.cells] == ["tetra"] and np.array_equal(got.cells[0].data, mesh.tetrahedra)
    for index, region in enumerate(mesh.region_names):
        assert np.array_equal(got.cell_sets[region][0], np.flatnonzero(mesh.regions == index)), region
    for tag in mesh.boundary_faces:
        assert np.array_equal(got.point_sets[tag], mesh.boundary_nodes[tag]), tag


@pytest.mark.parametrize("name", sorted(MESHES))
def test_nastran_write_read_keeps_the_mesh_and_its_tags(tmp_path, name):
    """C5 and C6: coordinates within 5e-9 relative, then bit-identical."""
    mesh = MESHES[name]()
    first = write_nastran(mesh, tmp_path / "a.bdf")
    read = check(read_nastran(first))
    error = np.abs(read.nodes - mesh.nodes)
    assert np.all(error <= 5e-9 * np.abs(mesh.nodes))
    assert np.all(read.nodes[mesh.nodes == 0] == 0)
    assert np.array_equal(read.tetrahedra, mesh.tetrahedra) and np.array_equal(read.regions, mesh.regions)
    assert read.region_names == mesh.region_names
    _assert_tags(read, mesh)
    second = write_nastran(read, tmp_path / "b.nas")
    assert second.read_bytes() == first.read_bytes()
    _assert_identical(read_nastran(second), read)


@pytest.mark.parametrize("value", [0.1, -1.0 / 3.0, 2.0 ** -40, 6.02214076e23, -9.999999999999e-300,
                                   1e300, 123456789.123, 5e-324, 1.7976931348623157e308, 0.5])
def test_a_nastran_real_fits_in_16_characters_within_5e_9(value):
    """The bound of C5 for single values, and one more write giving the same text."""
    text = mesh_formats._nastran_real(value)
    assert len(text) <= 16 and "." in text
    assert abs(float(text) - value) <= 5e-9 * abs(value)
    assert mesh_formats._nastran_real(float(text)) == text


@pytest.mark.parametrize("name", sorted(MESHES))
def test_meshio_reads_our_nastran_file(tmp_path, name):
    """C7."""
    meshio = pytest.importorskip("meshio")
    mesh = MESHES[name]()
    path = write_nastran(mesh, tmp_path / "a.bdf")
    got = meshio.read(path, file_format="nastran")
    assert np.array_equal(got.points, read_nastran(path).nodes)
    assert [c.type for c in got.cells] == ["tetra", "triangle"]
    assert np.array_equal(got.cells[0].data, mesh.tetrahedra)
    assert np.array_equal(got.cell_data["nastran:ref"][0], mesh.regions + 1)
    faces = np.concatenate(list(mesh.boundary_faces.values()))
    assert np.array_equal(got.cells[1].data, faces)
    pids = np.concatenate([np.full(len(f), len(mesh.region_names) + j + 1)
                           for j, f in enumerate(mesh.boundary_faces.values())])
    assert np.array_equal(got.cell_data["nastran:ref"][1], pids)


# ---- C8: files written by other programs ---------------------------------------------------------------

def _small():
    d = Domain(size=0.6)
    d.add_region("lower", rectangle(0, 0, 1, 0.5))
    d.add_region("upper", rectangle(0, 0.5, 1, 1))
    return check(extrude(generate(d, box_sides(0, 1, 0, 1)), [0.0, 0.25, 0.75], size=0.6))


def _foreign_abaqus(mesh, flip):
    """Sparse ids, lower-case keywords, comments, GENERATE, *SURFACE by element set name, S3 triangles for
    one tag, and the element ``flip`` written with negative orientation."""
    node_id = [7 + 10 * k for k in range(len(mesh.nodes))]
    lines = ["** written by hand for the reader test", "*heading", "foreign deck", "*node"]
    lines += [f"{node_id[k]}, {x!r}, {y!r}, {z!r}" for k, (x, y, z) in enumerate(mesh.nodes.tolist())]
    order = np.argsort(mesh.regions, kind="stable")          # region by region, so GENERATE can list them
    element_id = {int(t): 1000 + 2 * j for j, t in enumerate(order)}
    lines.append("*element, type=C3D4")
    for t in order.tolist():
        a, b, c, d = (node_id[i] for i in mesh.tetrahedra[t])
        if t == flip:
            c, d = d, c
        lines.append(f"{element_id[t]},{a},{b},\n{c},{d}" if t % 5 == 0 else f"{element_id[t]}, {a}, {b}, {c}, {d}")
    lines = "\n".join(lines).split("\n")
    for index, name in enumerate(mesh.region_names):
        members = sorted(element_id[int(t)] for t in np.flatnonzero(mesh.regions == index))
        lines += [f"*elset, elset={name}, generate", f"{members[0]}, {members[-1]}, 2"]
    from meshine.mesh3d import OUTWARD_FACES
    position = {frozenset(OUTWARD_FACES[o].tolist()): o for o in range(4)}
    documented = {s: frozenset(p - 1 for p in nodes) for s, nodes in ABAQUS_C3D4_FACES.items()}
    tags = list(mesh.boundary_faces)
    triangle_tag, surface_tags = tags[0], tags[1:]
    exterior = {}
    for t, tet in enumerate(mesh.tetrahedra.tolist()):
        for local in range(4):
            exterior.setdefault(frozenset(tet[i] for i in range(4) if i != local), (t, local))
    # S3 shell elements for the first tag
    lines.append(f"*element, type=S3, elset={triangle_tag}")
    lines += [f"{5000 + j}, " + ", ".join(str(node_id[i]) for i in f[::-1])
              for j, f in enumerate(mesh.boundary_faces[triangle_tag].tolist())]
    for tag in surface_tags:
        by_face = {}
        for f in mesh.boundary_faces[tag].tolist():
            t, local = exterior[frozenset(f)]
            tet = list(mesh.tetrahedra[t])
            if t == flip:
                tet[2], tet[3] = tet[3], tet[2]
            positions = frozenset(tet.index(v) for v in f)
            face = next(s for s, p in documented.items() if p == positions)
            by_face.setdefault(face, []).append(element_id[t])
        lines.append(f"*surface, type=element, name={tag}")
        for face, members in sorted(by_face.items()):
            if face == "S2":
                lines.insert(lines.index(f"*surface, type=element, name={tag}"),
                             f"*elset, elset={tag}_{face}\n" + ", ".join(map(str, members)))
                lines.append(f"{tag}_{face}, {face}")
            else:
                lines += [f"{e}, {face}" for e in members]
    lines.append("** end")
    return "\n".join(lines) + "\n", node_id, element_id


def test_a_foreign_abaqus_file_reads_like_meshio_reads_it(tmp_path):
    meshio = pytest.importorskip("meshio")
    mesh = _small()
    flip = 3
    text, _, element_id = _foreign_abaqus(mesh, flip)
    path = tmp_path / "foreign.inp"
    path.write_text(text)
    read = check(read_abaqus(path, regions=mesh.region_names))
    got = meshio.abaqus.read(path)
    assert np.array_equal(read.nodes, got.points) and np.array_equal(read.nodes, mesh.nodes)
    theirs = got.cells_dict["tetra"]
    swapped = np.flatnonzero(np.any(read.tetrahedra != theirs, axis=1))
    order = np.argsort(mesh.regions, kind="stable")
    assert swapped.tolist() == [int(np.flatnonzero(order == flip)[0])]
    assert np.array_equal(read.tetrahedra[swapped[0]], theirs[swapped[0]][[0, 1, 3, 2]])
    assert np.array_equal(read.tetrahedra, mesh.tetrahedra[order])
    assert read.region_names == mesh.region_names
    assert sorted(read.boundary_faces) == sorted(mesh.boundary_faces)
    for tag, faces in mesh.boundary_faces.items():
        assert sorted(_rotated(f) for f in read.boundary_faces[tag]) == sorted(_rotated(f) for f in faces), tag


def _foreign_nastran(mesh, flip):
    """Small, large and free-field GRID cards (the large ones continued), reals without E, sparse ids,
    CTETRA in small and free field, one with negative orientation, names in comments for one tag only."""
    def small(x):
        """An 8-character Nastran real without E (``2.5-1``), or None when 3 digits do not give x back."""
        if x == 0:
            return "0."
        mantissa, _, power = f"{x:.2E}".partition("E")
        text = f"{mantissa.rstrip('0')}{int(power):+d}"
        return text if float(f"{mantissa}E{power}") == x and len(text) <= 8 else None
    node_id = [3 + 2 * k for k in range(len(mesh.nodes))]
    lines = ["SOL 101", "CEND", "BEGIN BULK", "$ REGION 2 lower", "$ REGION 5 upper"]
    for k, (x, y, z) in enumerate(mesh.nodes.tolist()):
        kind = k % 3
        texts = [small(v) for v in (x, y, z)]
        if kind == 0 and None not in texts:
            lines.append(f"{'GRID':<8}{node_id[k]:>8}{'':>8}" + "".join(f"{v:>8}" for v in texts))
        elif kind == 2:
            lines.append(f"GRID,{node_id[k]},,{x!r},{y!r},{z!r}")
        else:   # large field, 10 significant digits, continued on a '*' line
            lines.append(f"{'GRID*':<8}{node_id[k]:>16}{'':>16}{x:>16.9E}{y:>16.9E}")
            lines.append(f"{'*':<8}{z:>16.9E}")
    pid = {0: 2, 1: 5}
    for t, (tet, region) in enumerate(zip(mesh.tetrahedra.tolist(), mesh.regions.tolist())):
        a, b, c, d = (node_id[i] for i in tet)
        if t == flip:
            c, d = d, c
        if t % 2:
            lines.append(f"CTETRA,{100 + t},{pid[region]},{a},{b},{c},{d}")
        else:
            lines.append(f"{'CTETRA':<8}" + "".join(f"{v:>8}" for v in (100 + t, pid[region], a, b, c, d)))
    eid = 9000
    for j, faces in enumerate(mesh.boundary_faces.values()):
        for f in faces.tolist():
            eid += 1
            lines.append(f"{'CTRIA3':<8}" + "".join(f"{v:>8}" for v in (eid, 20 + j, *(node_id[i] for i in f))))
    first_tag = next(iter(mesh.boundary_faces))
    lines.insert(3, f"$ BOUNDARY 20 {first_tag}")
    lines += ["PSOLID         2       1", "ENDDATA"]
    return "\n".join(lines) + "\n"


def test_a_foreign_nastran_file_reads_like_meshio_reads_it(tmp_path):
    meshio = pytest.importorskip("meshio")
    mesh = _small()
    flip = 4
    path = tmp_path / "foreign.bdf"
    path.write_text(_foreign_nastran(mesh, flip))
    assert "GRID*" in path.read_text() and "GRID," in path.read_text()
    read = check(read_nastran(path))
    got = meshio.read(path, file_format="nastran")
    assert np.array_equal(read.nodes, got.points)
    assert np.all(np.abs(read.nodes - mesh.nodes) <= 5e-10 * np.abs(mesh.nodes))
    assert any(line[:8] == "GRID    " and "-" in line[24:] for line in path.read_text().splitlines())
    theirs = got.cells_dict["tetra"]
    swapped = np.flatnonzero(np.any(read.tetrahedra != theirs, axis=1))
    assert swapped.tolist() == [flip]
    assert np.array_equal(read.tetrahedra[flip], theirs[flip][[0, 1, 3, 2]])
    assert np.array_equal(read.tetrahedra, mesh.tetrahedra)
    assert read.region_names == ["lower", "upper"] and np.array_equal(read.regions, mesh.regions)
    names = list(mesh.boundary_faces)
    assert list(read.boundary_faces) == [names[0]] + [f"pid{20 + j}" for j in range(1, len(names))]
    for (tag, faces), got_faces in zip(mesh.boundary_faces.items(), read.boundary_faces.values()):
        assert [_rotated(f) for f in got_faces] == [_rotated(f) for f in faces], tag


# ---- C9: refusals by name ------------------------------------------------------------------------------

_INP_HEAD = "*NODE\n1, 0., 0., 0.\n2, 1., 0., 0.\n3, 0., 1., 0.\n4, 0., 0., 1.\n"


@pytest.mark.parametrize("deck, word", [
    ("*ELEMENT, TYPE=C3D10\n1, 1, 2, 3, 4, 1, 2, 3, 4, 1, 2\n", "C3D10"),
    ("*ELEMENT, TYPE=C3D8R\n1, 1, 2, 3, 4, 1, 2, 3, 4\n", "C3D8R"),
    ("*ELEMENT, TYPE=C3D6\n1, 1, 2, 3, 4, 1, 2\n", "C3D6"),
    ("*INCLUDE, INPUT=other.inp\n", "INCLUDE"),
    ("*PART, NAME=body\n", "PART"),
    ("*INSTANCE, NAME=body-1, PART=body\n", "INSTANCE"),
])
def test_abaqus_refuses_what_it_does_not_read_by_name(tmp_path, deck, word):
    path = tmp_path / "x.inp"
    path.write_text(_INP_HEAD + deck)
    with pytest.raises(ValueError, match=word):
        read_abaqus(path)


_BDF_HEAD = "BEGIN BULK\nGRID,1,,0.,0.,0.\nGRID,2,,1.,0.,0.\nGRID,3,,0.,1.,0.\nGRID,4,,0.,0.,1.\n"


@pytest.mark.parametrize("deck, word", [
    ("CTETRA,1,1,1,2,3,4,5,6,7,8,9,10\n", "CTETRA"),
    ("CHEXA,1,1,1,2,3,4,1,2,3,4\n", "CHEXA"),
    ("CPENTA,1,1,1,2,3,4,1,2\n", "CPENTA"),
    ("CQUAD4,1,1,1,2,3,4\n", "CQUAD4"),
    ("INCLUDE 'other.bdf'\n", "INCLUDE"),
    ("GRID,9,3,0.,0.,2.\n", "coordinate system"),
])
def test_nastran_refuses_what_it_does_not_read_by_name(tmp_path, deck, word):
    path = tmp_path / "x.bdf"
    path.write_text(_BDF_HEAD + deck + "ENDDATA\n")
    with pytest.raises(ValueError, match=word):
        read_nastran(path)


def test_the_readers_refuse_a_flat_tetrahedron(tmp_path):
    (tmp_path / "x.inp").write_text(_INP_HEAD.replace("0., 0., 1.", "1., 1., 0.") + "*ELEMENT, TYPE=C3D4\n1, 1, 2, 3, 4\n")
    with pytest.raises(ValueError, match="zero volume"):
        read_abaqus(tmp_path / "x.inp")


@pytest.mark.parametrize("write", [write_abaqus, write_nastran])
def test_the_writers_refuse_before_creating_a_file(tmp_path, write, monkeypatch):
    mesh = _m1()
    suffix = ".inp" if write is write_abaqus else ".bdf"
    target = tmp_path / f"x{suffix}"

    def refused(m, match, error=ValueError):
        with pytest.raises(error, match=match):
            write(m, target)
        assert not target.exists()

    def renamed(**changes):
        fields = dict(nodes=mesh.nodes, tetrahedra=mesh.tetrahedra, regions=mesh.regions,
                      region_names=mesh.region_names, boundary_faces=mesh.boundary_faces)
        fields.update(changes)
        return TetMesh(**fields)

    refused(renamed(tetrahedra=np.hstack([mesh.tetrahedra, mesh.tetrahedra[:, :1]])), r"\(T, 4\)")
    refused(renamed(region_names=["Si", "Cu layer", "oxide"]), "'Cu layer'")
    refused(renamed(region_names=["Si", "si", "oxide"]), "ignoring case")
    faces = dict(mesh.boundary_faces)
    faces["Top"] = faces.pop("z1")
    refused(renamed(boundary_faces=faces), "ignoring case")
    refused(renamed(boundary_faces={k: v for k, v in mesh.boundary_faces.items() if k != "z0"}), "contract")
    monkeypatch.setattr(mesh_formats, "_MAX_ID", 1000)
    refused(mesh, "at most 1000")
    monkeypatch.undo()
    with pytest.raises(ValueError, match="must end in"):
        write(mesh, tmp_path / "x.txt")
    target.write_bytes(b"keep")
    with pytest.raises(FileExistsError):
        write(mesh, target)
    assert target.read_bytes() == b"keep"


def test_a_region_set_choice_is_needed_when_sets_overlap(tmp_path):
    mesh = _m1()
    path = write_abaqus(mesh, tmp_path / "a.inp")
    with open(path, "a") as stream:
        stream.write("*ELSET, ELSET=EALL, GENERATE\n1, %d, 1\n" % len(mesh.tetrahedra))
    with pytest.raises(ValueError, match="more than one region set; pass regions"):
        read_abaqus(path)
    assert read_abaqus(path, regions=["si", "CU", "Oxide"]).region_names == mesh.region_names
    single = read_abaqus(path, regions=["EALL"])
    assert single.region_names == ["EALL"] and not single.regions.any()


# ---- C12: the base install ---------------------------------------------------------------------------

def test_mesh_formats_work_and_xdmf_names_the_extra_without_meshio(tmp_path):
    """C12: with meshio unimportable, the mesh formats work (C1 on M1) and both XDMF functions raise
    ImportError naming the extra, writing nothing."""
    script = f"""
import json, sys
sys.modules["meshio"] = None
import numpy as np
import simcase, simcase.mesh_formats as mf, simcase.export as ex
from test_mesh_formats import _m1
m = _m1()
r = mf.read_abaqus(mf.write_abaqus(m, {str(tmp_path / 'a.inp')!r}))
n = mf.read_nastran(mf.write_nastran(m, {str(tmp_path / 'a.bdf')!r}))
assert np.array_equal(r.nodes, m.nodes) and np.array_equal(r.tetrahedra, m.tetrahedra)
assert np.array_equal(n.tetrahedra, m.tetrahedra) and r.region_names == n.region_names == m.region_names
records = json.loads(open({str(Path(__file__).parent / 'data' / 'cad_records_small.json')!r}).read())
np.savez({str(tmp_path / 'f.npz')!r}, field_layout=np.array("thermal2d-p1-node-cell-v2"))
for call in (lambda: ex.export_xdmf({str(tmp_path / 'f.npz')!r}, {str(tmp_path / 'x.xdmf')!r}),
             lambda: ex.export_cad_xdmf(records["electric"], {str(tmp_path / 'c.xdmf')!r})):
    try:
        call()
    except ImportError as error:
        print("ImportError", error)
"""
    environment = {**os.environ, "PYTHONPATH": os.pathsep.join(
        filter(None, [str(Path(__file__).parent), os.environ.get("PYTHONPATH")]))}
    done = subprocess.run([sys.executable, "-c", script], cwd=ROOT, capture_output=True, text=True, env=environment)
    assert done.returncode == 0, done.stderr
    assert done.stdout.count("ImportError export needs meshio: pip install 'simcase[export]'") == 2, done.stdout
    assert not (tmp_path / "x.xdmf").exists() and not (tmp_path / "c.xdmf").exists()


def test_importing_simcase_and_mesh_formats_does_not_import_meshio():
    done = subprocess.run([sys.executable, "-c", "import sys, simcase, simcase.mesh_formats, simcase.export; "
                           "print('meshio' in sys.modules)"], cwd=ROOT, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert done.stdout.strip() == "False"


@pytest.mark.parametrize("card", ["*SYSTEM\n0., 0., 0., 0., 1., 0.\n*NODE", "*NODE, SYSTEM=C", "*node, system = s", "*NMAP, NSET=ALL, TYPE=RECTANGULAR\n*NODE"])
def test_abaqus_cards_that_move_nodes_are_refused(card, tmp_path):
    whole = "*NODE\n1, 0., 0., 0.\n2, 1., 0., 0.\n3, 0., 1., 0.\n4, 0., 0., 1.\n*ELEMENT, TYPE=C3D4, ELSET=A\n1, 1, 2, 3, 4\n"
    path = tmp_path / "part.inp"
    for text in (whole, whole.replace("*NODE", "*NODE, SYSTEM=R")):
        path.write_text(text)
        assert len(read_abaqus(path).tetrahedra) == 1
    path.write_text(whole.replace("*NODE", card))
    with pytest.raises(ValueError, match="global system"):
        read_abaqus(path)


@pytest.mark.parametrize("card", ["GRDSET,,5", " GRDSET,,5", "GRDSET  " + " " * 15 + "5", "GRDSET* " + " " * 31 + "5"])
def test_a_nastran_grdset_with_a_system_is_refused(card, tmp_path):
    whole = "GRID,1,,0.,0.,0.\nGRID,2,,1.,0.,0.\nGRID,3,,0.,1.,0.\nGRID,4,,0.,0.,1.\nCTETRA,1,1,1,2,3,4\nENDDATA\n"
    path = tmp_path / "part.nas"
    path.write_text("GRDSET,,0,,,,,2\n" + whole)
    assert len(read_nastran(path).tetrahedra) == 1
    path.write_text(card + "\n" + whole)
    with pytest.raises(ValueError, match="coordinate system 5"):
        read_nastran(path)
    path.write_text("GRDSET\t\t5\n" + whole)
    with pytest.raises(ValueError, match="line 1 holds a tab"):
        read_nastran(path)
    path.write_text("$ a\tcomment\n" + whole.replace("GRID,1,", "GRID,\t1,"))
    assert len(read_nastran(path).tetrahedra) == 1


if __name__ == "__main__":
    # regenerate the frozen meshes (on Linux, where the stored Exodus readings were made)
    _write_frozen()


# ----------------------------------------------------------------------------- a round surface in a file

@pytest.mark.parametrize("write, read, suffix", [("write_abaqus", "read_abaqus", "inp"), ("write_nastran", "read_nastran", "bdf"),
                                                 ("write_exodus", "read_exodus", "exo")])
@pytest.mark.parametrize("sides", [12, 6])
def test_a_reader_warns_of_a_round_region_and_changes_nothing(tmp_path, monkeypatch, write, read, suffix, sides):
    """A bar in 12 flat sides is 4.5 % smaller than the cylinder on which its nodes lie; one in 6 is a hexagon."""
    import warnings

    import galerkin
    from simcase import mesh_formats
    a = 2 * np.pi * np.arange(sides) / sides
    d = Domain(size=5.0)
    d.add_region("bar", np.column_stack([np.cos(a), np.sin(a)]))
    mesh = extrude(generate(d), [0.0, 1.5, 3.0], {"bar": ["bar", "bar"]}, size=5.0)
    path = tmp_path / f"bar.{suffix}"
    getattr(mesh_formats, write)(mesh, path)
    with warnings.catch_warnings(record=True) as found:
        warnings.simplefilter("always")
        got = getattr(mesh_formats, read)(path)
    assert [w.category for w in found] == [galerkin.RoundSurfaceWarning] * (sides == 12)
    if found:
        text = str(found[0].message)
        assert text.startswith(f"{read}: ") and "a cylinder of radius 1 m" in text and "4.5 % smaller" in text
        assert found[0].filename == __file__
    monkeypatch.setattr("galerkin.round_surfaces.check_round_surfaces", lambda *a, **k: None)
    plain = getattr(mesh_formats, read)(path)
    assert all(getattr(got, k).tobytes() == getattr(plain, k).tobytes() for k in ("nodes", "tetrahedra", "regions"))
