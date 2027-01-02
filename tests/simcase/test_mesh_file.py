# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``geometry.mesh_file``: the numbers of a run from a file against the solver called on the same mesh, and the refusals."""

import copy
import hashlib
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest
from galerkin.cyclic_symmetry3d import solve_cyclic_elasticity_3d, solve_cyclic_modes_3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_modes3d import solve_structural_modes_3d
from galerkin.thermal3d import solve_steady_heat_3d
from mesh_file_cases import COUNT, ENDING, KINDS, METRE, assembled, bar, loaded, numbers, saved, sector, tree, write
from simcase import Document, DocumentError, mesh_file, mesh_formats, registry, run

FILES = Path(__file__).parent / "mesh_files"
# a mesh file is refused there (test_a_system_without_safe_opening_refuses holds the words)
pytestmark = pytest.mark.skipif(sys.platform == "win32", reason="a mesh file is refused on Windows")



def part(kind):
    return sector() if "cyclic" in kind else bar()


def refused(folder, data, where="geometry.mesh_file.path"):
    """The message of a document that is refused at ``where``."""
    with pytest.raises(DocumentError) as caught:
        loaded(folder, data)
    assert caught.value.path == where, str(caught.value)
    return str(caught.value)


def abaqus(folder, mesh, **block):
    return tree(write(mesh, folder, "abaqus"), **block)


# ------------------------------------------------------------------------------------------- the numbers

def in_python(kind, mesh):
    """The arrays of the solver called on ``mesh`` (metres), without a document."""
    material = {"youngs_modulus": {"LEFT": 200e9, "RIGHT": 70e9}, "poisson_ratio": {"LEFT": 0.3, "RIGHT": 0.33}}
    density = {"LEFT": 7850.0, "RIGHT": 2700.0}

    def held(face, m=mesh):
        return {(int(n), c): 0.0 for n in np.unique(m.tagged_faces[face]) for c in range(3)}
    wheel = {"cut_faces": ("LOW", "HIGH"), "sector_count": COUNT, "rotation_axis": (0, 0, 1), "position": (0, 0, 0), "angular_velocity": 500.0,
             "mass_density": density, **material}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if kind == "mechanics.elasticity3d":
            out = solve_elasticity_3d(mesh, prescribed_displacement=held("x0"), traction={"x1": (1e6, 0.0, 1e5)}, **material)
            return {"displacement": out.displacement, "stress": out.stress, "reaction_force": out.reaction_force}
        if kind == "mechanics.modes3d":
            fine = QuadraticMesh3D(mesh)
            fixed = {(int(n), c): 0.0 for n in fine.boundary["x0"] for c in range(3)}
            return {"frequency": solve_structural_modes_3d(fine, prescribed_displacement=fixed, mode_count=3, mass_density=density, **material).frequency}
        if kind == "thermal.steady3d":
            out = solve_steady_heat_3d(mesh, thermal_conductivity={"LEFT": 50.0, "RIGHT": 160.0}, convection={"x1": (50.0, 400.0)},
                                       prescribed_temperature={int(n): 300.0 for n in np.unique(mesh.tagged_faces["x0"])})
            return {"temperature": out.temperature, "reaction_heat_rate": out.reaction_heat_rate}
        if kind == "mechanics.cyclic_modes3d":
            out = solve_cyclic_modes_3d(mesh, prescribed_displacement=held("BORE"), mode_count=2, harmonic_indices=[0, 1], **wheel)
            return {"frequency": np.asarray(out.frequency)[None], "coriolis_shift": np.asarray(out.coriolis_shift)[None]}
        out = solve_cyclic_elasticity_3d(mesh, prescribed_displacement=held("BORE"), **wheel)
        return {"displacement": out.displacement, "stress": out.stress, "reaction_force": out.reaction_force}


@pytest.mark.parametrize("kind", KINDS)
def test_a_run_from_a_file_is_the_run_of_the_same_mesh_in_python(kind, tmp_path):
    mesh, reference = part(kind), None
    for form in ENDING:
        doc = loaded(tmp_path, tree(write(mesh, tmp_path, form), form, kind))
        nodes = mesh.nodes
        if form == "nastran":                                     # its columns hold fewer digits: the coordinates that the file holds
            nodes = mesh_formats.read_nastran(tmp_path / "part.nas").nodes
            assert np.abs(nodes - mesh.nodes).max() < 1e-6 * np.abs(mesh.nodes).max()
        same = Mesh3D(nodes * 1e-3, mesh.tets, regions=mesh.regions, region_names=mesh.region_names, tagged_faces=mesh.tagged_faces)
        found = numbers(run(doc, verbose=False))
        assert np.array_equal(found["node_coordinates"][:len(nodes)], same.nodes)
        assert np.array_equal(found["tetrahedra"][:, :4], mesh.tets) and np.array_equal(found["tetrahedron_regions"], mesh.regions)
        if reference is None or form == "nastran":
            expected = in_python(kind, same)
            reference = reference or expected
        else:
            expected = reference
        for key, value in expected.items():
            value = np.asarray(value)
            size = np.nanmax(np.abs(value))
            assert np.allclose(found[key], value, rtol=0, atol=1e-12 * size, equal_nan=True), (form, key, np.nanmax(np.abs(found[key] - value)) / size)


@pytest.mark.parametrize("kind", KINDS)
def test_the_unit_of_the_file_changes_nothing(kind, tmp_path):
    mesh, first = part(kind), None
    for unit in METRE:
        scaled = copy.copy(mesh)
        scaled.nodes = mesh.nodes * (1e-3 / METRE[unit])
        doc = loaded(tmp_path, tree(write(scaled, tmp_path, "abaqus"), kind=kind, unit=unit))
        result = run(doc, verbose=False)
        box = result.summary()["mesh_file"]["bounding_box"]
        assert box["length_unit"] == unit and box["high"] == pytest.approx(list(scaled.nodes.max(axis=0)), rel=1e-12)
        found = numbers(result)
        first = first or found
        for key in first:
            if "residual" in key or "prescribed_node" in key or key in ("mass_normalized_displacement", "relative_coriolis_size"):
                continue                                          # rounding itself, or a sign that a mode may have either way
            size = np.nanmax(np.abs(first[key]), initial=0)
            tolerance = 1e-6 if key == "nodal_diameter_share" else 1e-12 if key == "node_coordinates" else 1e-9
            assert np.allclose(found[key], first[key], rtol=0, atol=tolerance * max(size, 1e-300), equal_nan=True), (unit, key)


@pytest.mark.parametrize("unit, thick, reach", [("mm", "2 mm", "200 mm"), ("m", "0.002 m", "0.2 m")])
def test_a_plate_too_thin_for_its_elements_is_told_in_the_unit_of_the_file(unit, thick, reach, tmp_path):
    mesh = bar((400.0, 400.0, 2.0), (4, 4, 1))
    mesh.nodes = mesh.nodes * (1e-3 / METRE[unit])
    data = tree(write(mesh, tmp_path, "abaqus"), kind="mechanics.modes3d", unit=unit)
    data["physics"]["part"]["supports"] = dict.fromkeys(("x0", "x1", "y0", "y1"), "fixed")
    told, = [d for d in run(loaded(tmp_path, data), verbose=False).summary()["diagnostics"] if d["code"] == "W-P2-THIN-PLATE"]
    assert told["path"] == mesh_file.WHERE
    assert f"the body is {thick} thick along z and reaches {reach} from its supports" in told["message"]
    assert "Write the file with elements of at most" in told["message"] and "mesh.element_size" not in told["message"]


def test_a_bar_too_coarse_in_bending_is_not_sent_to_hexahedra(tmp_path):
    result = run(loaded(tmp_path, abaqus(tmp_path, bar((400.0, 20.0, 5.0), (8, 2, 1)))), verbose=False)
    told, = [d for d in result.summary()["diagnostics"] if d["code"] == "W-P1-LOCKING"]
    assert told["path"] == mesh_file.WHERE
    assert "QuadraticMesh3D" in told["message"] and "mesh.element_type" not in told["message"]


def test_the_largest_stress_at_a_held_end_is_told_in_the_file_s_unit(tmp_path):
    result = run(loaded(tmp_path, abaqus(tmp_path, bar((400.0, 20.0, 5.0), (40, 4, 2)))), verbose=False)
    codes = [d.code for d in result.doc.diagnostics]
    (told,) = [d.message for d in result.doc.diagnostics if d.code == "I-STRESS-UNBOUNDED"]
    place, unit = told.split("near (")[1].split(")")[0], told.split(") ")[1][:2]
    assert "a support" in told and unit == "mm" and abs(float(place.split(",")[0])) < 1e-9 and "W-CHECK-FAILED" not in codes


@pytest.mark.parametrize("name", ["gmsh_22.msh", "gmsh_41.msh"])
def test_files_that_gmsh_wrote(name, tmp_path):
    shutil.copy(FILES / name, tmp_path)
    data = tree(name, "gmsh", "thermal.steady3d", regions={"left": "steel", "right": "soft"})
    data["physics"]["part"].update(prescribed_temperature={"cold": "300 K"}, convection={"hot": data["physics"]["part"]["convection"]["x1"]})
    result = run(loaded(tmp_path, data), verbose=False)
    volume = np.bincount(result.mesh.regions, result.mesh.volumes())
    assert volume == pytest.approx([1e-6, 1e-6], rel=1e-12)
    corner = result.mesh.nodes[result.mesh.tagged_faces["sides"]]
    area = np.linalg.norm(np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]), axis=1).sum() / 2
    assert area == pytest.approx(8e-4, rel=1e-12)
    # two layers of 10 mm in series with h = 50 W/(m^2 K) at 400 K: linear in each layer, so exact on linear tetrahedra
    flux = 100 / (0.01 / 50 + 0.01 / 160 + 1 / 50)
    assert result.arrays()["temperature"].max() == pytest.approx(400 - flux / 50, rel=1e-10)


SPARSE = """*Heading
 numbers with gaps, sets of sets and GENERATE
*Node
 10, 0., 0., 0.
 200, 1., 0., 0.
 3000, 0., 1., 0.
 40000, 0., 0., 1.
 7, 1., 1., 1.
*Element, type=C3D4
 5, 10, 200, 3000, 40000
 70, 200, 3000, 40000, 7
*Elset, elset=ONE
 5
*Elset, elset=OTHER, generate
 70, 90, 10
*Elset, elset=BODY
 ONE, OTHER
*Surface, type=ELEMENT, name=FOOT
 ONE, S1
"""

NASTRAN_FREE = """BEGIN BULK
MAT1,1,2.+11,,.3
PSOLID,1,1
PSOLID,2,1
GRID,10,,0.,0.,0.
GRID,20,,1.,0.,0.
GRID,30,,0.,1.,0.
GRID,40,,0.,0.,1.
GRID,50,,1.,1.,1.
CTETRA,1,1,10,20,30,40
CTETRA,2,2,20,30,40,50
ENDDATA
"""


def test_sparse_numbers_sets_of_sets_and_generated_sets(tmp_path):
    (tmp_path / "part.inp").write_text(SPARSE)
    got = mesh_file.of(loaded(tmp_path, tree("part.inp", regions={"BODY": "steel"}, unit="m") | {"physics": {"part": {
        "type": "mechanics.elasticity3d", "supports": {"FOOT": "fixed"}}}}))
    assert got.mesh.volumes() == pytest.approx([1 / 6, 1 / 3], rel=1e-12)
    assert sorted(got.mesh.tagged_faces) == ["FOOT", "outer"] and len(got.mesh.tagged_faces["outer"]) == 5


def test_nastran_in_free_and_small_field(tmp_path):
    small = "\n".join("".join(f"{v:<8}" for v in line.split(",")) if line[:4] in ("GRID", "CTET", "PSOL", "MAT1") else line for line in NASTRAN_FREE.split("\n"))
    volumes = []
    for text in (NASTRAN_FREE, small):
        (tmp_path / "part.nas").write_text(text)
        data = tree("part.nas", "nastran", unit="m", regions={"pid1": "steel", "pid2": "soft"})
        data["physics"]["part"] = {"type": "mechanics.elasticity3d", "supports": {"outer": "fixed"}}
        got = mesh_file.of(loaded(tmp_path, data))
        volumes.append(got.mesh.volumes())
    assert volumes[0] == pytest.approx([1 / 6, 1 / 3], rel=1e-12) and np.array_equal(*volumes)


def test_materials_belong_to_the_names(tmp_path):
    data = abaqus(tmp_path, bar(), kind="thermal.steady3d")
    one = numbers(run(loaded(tmp_path, data), verbose=False))["temperature"]
    data["geometry"]["mesh_file"]["regions"] = {"RIGHT": "soft", "LEFT": "steel"}
    assert np.array_equal(one, numbers(run(loaded(tmp_path, data), verbose=False))["temperature"])
    data["geometry"]["mesh_file"]["regions"] = {"LEFT": "soft", "RIGHT": "steel"}
    assert not np.allclose(one, numbers(run(loaded(tmp_path, data), verbose=False))["temperature"], rtol=1e-6)


def test_a_wheel_about_a_tilted_axis(tmp_path):
    """The same twisted sector about z and about (1, 2, 2)/3: the same frequencies and the same largest stress."""
    found = []
    for axis in ((0.0, 0.0, 1.0), (1 / 3, 2 / 3, 2 / 3)):
        row = []
        for kind in KINDS[3:]:
            data = abaqus(tmp_path, sector(axis=axis), kind=kind)
            data["physics"]["part"]["rotation_axis"] = list(axis)
            result = run(loaded(tmp_path, data), verbose=False)
            row.append(numbers(result))
            result.summary()
        found.append(row)
    assert found[0][0]["frequency"] == pytest.approx(found[1][0]["frequency"], rel=1e-9)
    assert found[0][1]["von_mises_stress"] == pytest.approx(found[1][1]["von_mises_stress"], rel=1e-9)


def test_the_cut_faces_of_a_wheel(tmp_path):
    data = abaqus(tmp_path, sector(), kind="mechanics.cyclic_modes3d")
    block = data["geometry"]["mesh_file"]
    block["cut_faces"] = ["HIGH", "LOW"]                          # a turn the other way does not take HIGH to LOW
    with pytest.raises(DocumentError) as caught:
        run(loaded(tmp_path, data), verbose=False)
    assert "takes 'LOW' to 'HIGH': swap the two names" in str(caught.value) and caught.value.path == "geometry.mesh_file.cut_faces"
    for wrong, word in (["LOW", "LOW"], "two different"), (["LOW"], "two different"), (["LOW", "NONE"], "'NONE'"):
        block["cut_faces"] = wrong
        assert word in refused(tmp_path, data, "geometry.mesh_file.cut_faces")
    del block["cut_faces"]
    assert "[low, high]" in refused(tmp_path, data, "geometry.mesh_file.cut_faces")
    data = abaqus(tmp_path, bar(), cut_faces=["x0", "x1"])
    assert "only a sector" in refused(tmp_path, data, "geometry.mesh_file.cut_faces")


# ------------------------------------------------------------------------------------------- the hash and the file's life

def test_the_hash_is_of_the_bytes_that_were_used(tmp_path):
    data = abaqus(tmp_path, bar(), kind="thermal.steady3d")
    path, block = tmp_path / "part.inp", data["geometry"]["mesh_file"]
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert run(loaded(tmp_path, data), verbose=False).summary()["mesh_file"]["sha256"] == digest
    for given in (digest, digest.upper()):
        block["sha256"] = given
        loaded(tmp_path, data)
    doc = loaded(tmp_path, data)
    path.write_bytes(path.read_bytes().replace(b"100.0", b"110.0"))
    other = hashlib.sha256(path.read_bytes()).hexdigest()
    assert other != digest
    assert run(doc, verbose=False).summary()["mesh_file"]["sha256"] == digest, "a document reads its file once"
    assert other in refused(tmp_path, data, "geometry.mesh_file.sha256")
    for bad in ("", "12", digest[:-1] + "g", digest + "0"):
        block["sha256"] = bad
        assert "64 hexadecimal" in refused(tmp_path, data, "geometry.mesh_file.sha256")
    del block["sha256"]
    assert run(loaded(tmp_path, data), verbose=False).summary()["mesh_file"]["sha256"] == other


def test_a_saved_run_keeps_the_document_as_written(tmp_path):
    data = abaqus(tmp_path, bar(), kind="thermal.steady3d")
    run(loaded(tmp_path, data), verbose=False).save(tmp_path / "out")
    assert '"path": "part.inp"' in (tmp_path / "out" / "model.json").read_text()


# ------------------------------------------------------------------------------------------- paths

def test_paths_that_are_refused_and_nothing_outside_is_opened(tmp_path, monkeypatch):
    home, outside = tmp_path / "home", tmp_path / "outside"
    (home / "sub").mkdir(parents=True)
    outside.mkdir()
    good = write(bar(), home / "sub", "abaqus")
    shutil.copy(home / "sub" / good, home / good)
    shutil.copy(home / good, outside / good)
    (home / "link.inp").symlink_to(outside / good)
    (home / "inner.inp").symlink_to(home / good)
    (home / "relative.inp").symlink_to(good)
    (home / "dangling.inp").symlink_to(home / "nothing")
    (home / "folder").symlink_to(outside)
    (home / "same").symlink_to(home / "sub")
    os.mkfifo(home / "fifo")
    here = os.getcwd()
    os.chdir(home)                                                # a socket's path may have about 100 characters
    try:
        with socket.socket(socket.AF_UNIX) as s:
            s.bind("socket")
    finally:
        os.chdir(here)
    (home / "locked.inp").write_text("x")
    paths = ["", ".", "..", "../outside/part.inp", "sub/../part.inp", "sub/./part.inp", "./part.inp", "sub//part.inp", "sub/", "/", str(outside / good), "//part.inp",
             "~/part.inp", "~", "C:/part.inp", "c:part.inp", "C:\\part.inp", "sub\\part.inp", "..\\outside\\part.inp", "\\\\server\\part.inp", "part.inp\0", "\0",
             "part\n.inp", "sub", "fifo", "socket", "link.inp", "inner.inp", "relative.inp", "dangling.inp", "folder/part.inp", "same/part.inp", "PART.INP", "Sub/part.inp",
             "nothing.inp", "part.inp/part.inp", "a" * 5000, "/".join(["a"] * 3000), "file:///etc/passwd", "sub/../../outside/part.inp"]
    assert len(paths) >= 40
    opened, real = [], os.open

    def watched(path, flags, *args, **kwargs):
        there = real(path, flags, *args, **kwargs)
        opened.append(os.readlink(f"/proc/self/fd/{there}") if os.path.isdir("/proc/self/fd") else str(path))
        return there
    if (home / "PART.INP").exists():                              # a file system that ignores capitals finds it
        paths = [p for p in paths if p not in ("PART.INP", "Sub/part.inp")]
    monkeypatch.setattr(os, "open", watched)
    for path in paths:
        text = refused(home, tree(path))
        if path in ("link.inp", "inner.inp", "relative.inp", "dangling.inp", "folder/part.inp", "same/part.inp"):
            assert "is a link" in text
    assert opened and not [p for p in opened if str(outside) in p]
    os.link(home / good, home / "hard.inp")                       # a hard link is the file itself
    for path in ("part.inp", "sub/part.inp", "hard.inp"):
        loaded(home, tree(path))


@pytest.mark.parametrize("text, word", [
    ("*INCLUDE, INPUT=other.inp\n", "other"), ("*Include,input=/etc/passwd\n", "INPUT"), ("*NODE, INPUT=nodes.txt\n", "INPUT"),
    ("*ELEMENT, TYPE=C3D4, ELSET=LEFT, INPUT=../x\n", "INPUT")])
def test_abaqus_files_that_name_other_files(text, word, tmp_path):
    data = abaqus(tmp_path, bar())
    path = tmp_path / "part.inp"
    path.write_text(path.read_text() + text)
    assert word.lower() in refused(tmp_path, data).lower()


@pytest.mark.parametrize("line", ["INCLUDE 'other.nas'", "include other.nas", "INCLUDE '/etc/passwd'"])
def test_nastran_files_that_name_other_files(line, tmp_path):
    data = tree(write(bar(), tmp_path, "nastran"), "nastran")
    path = tmp_path / "part.nas"
    path.write_text(path.read_text().replace("BEGIN BULK", "BEGIN BULK\n" + line))
    assert "include" in refused(tmp_path, data).lower()


# ------------------------------------------------------------------------------------------- damaged and large files

@pytest.mark.parametrize("form", ENDING)
def test_damaged_files_are_refused(form, tmp_path):
    whole = (tmp_path / write(bar(), tmp_path, form)).read_bytes()
    data, path = tree(f"part.{ENDING[form]}", form), tmp_path / f"part.{ENDING[form]}"
    for share in np.linspace(0.02, 0.97, 12):
        path.write_bytes(whole[:int(share * len(whole))])
        try:
            loaded(tmp_path, data)
        except DocumentError as exc:
            assert exc.path.startswith("geometry.mesh_file") or exc.path.startswith("physics.part")
        else:                                                     # nothing but what follows the mesh was cut away
            pytest.fail(f"{form} cut at {share:.2f} was read")
    rng = np.random.default_rng(1)
    for _ in range(12):
        path.write_bytes(rng.bytes(2000))
        refused(tmp_path, data)
        spoiled = bytearray(whole)
        for at in rng.integers(0, len(whole), 5):
            spoiled[at] = int(rng.integers(0, 256))
        path.write_bytes(bytes(spoiled))
        try:
            loaded(tmp_path, data)
        except DocumentError:
            pass


def test_sizes_are_judged_before_reading(tmp_path, monkeypatch):
    data = abaqus(tmp_path, bar())
    with open(tmp_path / "part.inp", "r+b") as f:
        f.truncate(201_000_000)                                   # a sparse file: no disk is used
    read = []
    monkeypatch.setattr(os, "read", lambda *a: read.append(a) or b"")
    assert "201,000,000 bytes" in refused(tmp_path, data) and not read


def test_too_many_tetrahedra(tmp_path, monkeypatch):
    monkeypatch.setattr(mesh_file, "MAXIMUM_TETRAHEDRA", 143)
    for form in ENDING:
        assert "144 tetrahedra; the limit is 143" in refused(tmp_path, tree(write(bar(), tmp_path, form), form))


@pytest.mark.parametrize("text", [
    "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n1000000000000\n1 0 0 0\n$EndNodes\n$Elements\n1\n1 4 2 1 1 1 2 3 4\n$EndElements\n",
    "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$Nodes\n1 1000000000000 1 1000000000000\n3 1 0 1000000000000\n$EndNodes\n$Elements\n1 1 1 1\n3 1 4 1\n1 1 2 3 4\n$EndElements\n",
    "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n4\n1 0 0 0\n2 1 0 0\n3 0 1 0\n1000000000000 0 0 1\n$EndNodes\n$Elements\n1\n1 4 2 1 1 1 2 3 1000000000000\n$EndElements\n",
    "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$Nodes\n1 4 1 4\n3 1 0 4\n1\n2\n3\n4\n0 0 0\n1 0 0\n0 1 0\n0 0 1\n$EndNodes\n$Elements\n1 1 1 1\n3 1 4 1000000000000\n1 1 2 3 4\n$EndElements\n"])
def test_gmsh_files_that_promise_too_much(text, tmp_path):
    (tmp_path / "part.msh").write_text(text)
    refused(tmp_path, tree("part.msh", "gmsh"))


# ------------------------------------------------------------------------------------------- what the mesh must be

def test_other_elements_are_named_and_counted(tmp_path):
    data = abaqus(tmp_path, bar())
    path = tmp_path / "part.inp"
    whole = path.read_text()
    for kind, row in (("C3D8", "9001, 1,2,3,4,5,6,7,8"), ("C3D6", "9001, 1,2,3,4,5,6"), ("C3D10", "9001, 1,2,3,4,5,6,7,8,9,10")):
        path.write_text(whole + f"*ELEMENT, TYPE={kind}, ELSET=LEFT\n{row}\n")
        assert f"1 elements of type {kind}" in refused(tmp_path, data)
    path.write_text("*Part, name=P\n" + whole + "*End Part\n*Assembly, name=A\n*Instance, name=I, part=P\n*End Instance\n*End Assembly\n")
    assert "instance" in refused(tmp_path, data).lower()
    data = tree(write(bar(), tmp_path, "gmsh"), "gmsh")
    path = tmp_path / "part.msh"
    whole = path.read_text()
    count = int(whole.split("$Elements\n")[1].split("\n")[0])
    more = whole.replace(f"$Elements\n{count}\n", f"$Elements\n{count + 2}\n")
    path.write_text(more.replace("$EndElements", f"{count + 1} 5 2 7 7 1 2 3 4 5 6 7 8\n{count + 2} 7 2 7 7 1 2 3 4 5\n$EndElements"))
    text = refused(tmp_path, data)
    assert "1 hexahedron elements" in text and "1 pyramid elements" in text
    data = tree(write(bar(), tmp_path, "nastran"), "nastran")
    path = tmp_path / "part.nas"
    path.write_text(path.read_text().replace("ENDDATA", "CHEXA,9001,1,1,2,3,4,5,6,\n,7,8\nENDDATA"))
    assert "1 CHEXA cards" in refused(tmp_path, data)


def test_other_coordinate_systems(tmp_path):
    data = tree(write(bar(), tmp_path, "nastran"), "nastran")
    path = tmp_path / "part.nas"
    path.write_text(path.read_text().replace("BEGIN BULK", "BEGIN BULK\nGRDSET,,2"))
    assert "coordinate system 2" in refused(tmp_path, data)


def test_binary_and_unknown_gmsh_files(tmp_path):
    data, path = tree(write(bar(), tmp_path, "gmsh"), "gmsh"), tmp_path / "part.msh"
    whole = path.read_text()
    path.write_text(whole.replace("2.2 0 8", "2.2 1 8"))
    assert "binary" in refused(tmp_path, data)
    path.write_text(whole.replace("2.2 0 8", "4.0 0 8"))
    assert "Gmsh format 4.0" in refused(tmp_path, data)


@pytest.mark.parametrize("card", [
    "*SYSTEM\n0,0,0,0,1,0", "*NMAP, NSET=ALL, TYPE=RECTANGULAR", "*NCOPY, CHANGE NUMBER=1000, OLD SET=ALL, SHIFT\n1.,0.,0.", "*NGEN\n1,3",
    "*NFILL\nA, B, 3", "*ELGEN\n1,2", "*ELCOPY, ELEMENT SHIFT=1000, OLD SET=LEFT, SHIFT NODES=1000", "*IMPERFECTION, FILE=x, STEP=1", "*TIE, NAME=T\nA, B",
    "*MODEL CHANGE, REMOVE\nLEFT", "*MPC\nBEAM, 1, 2", "*EQUATION\n1", "*RIGID BODY, REF NODE=1, ELSET=LEFT", "*INITIAL CONDITIONS, TYPE=TEMPERATURE, FILE=x"])
def test_abaqus_keywords_that_could_change_the_mesh(card, tmp_path):
    data, path = abaqus(tmp_path, bar()), tmp_path / "part.inp"
    whole = path.read_text()
    for text in (card + "\n" + whole, whole + card + "\n"):
        path.write_text(text)
        said = refused(tmp_path, data)
        assert card.split(",")[0].split("\n")[0] in said and "could change the mesh" in said
    path.write_text(whole + "*MATERIAL, NAME=X\n*ELASTIC\n1.,.3\n*SOLID SECTION, ELSET=LEFT, MATERIAL=X\n*STEP\n*STATIC\n*BOUNDARY\n1,1,3\n*END STEP\n")
    loaded(tmp_path, data)


@pytest.mark.parametrize("option", ["*NODE, SYSTEM=C", "*NODE, FILE=x", "*NODE,\nSYSTEM=C", "*ELEMENT, TYPE=C3D4, ELSET=LEFT, FILE=x", "*ELEMENT, TYPE=C3D4, ELSET=LEFT, OFFSET=5"])
def test_abaqus_options_that_could_change_the_mesh(option, tmp_path):
    data, path = abaqus(tmp_path, bar()), tmp_path / "part.inp"
    key, whole = re.escape(option.split(",")[0]), path.read_text()
    path.write_text(re.sub(rf"(?mi)^{key}\b.*$", lambda m: option, whole, count=1))
    assert path.read_text() != whole
    refused(tmp_path, data)


@pytest.mark.parametrize("card", [
    "GRDSET,,5", " GRDSET,,5", "GRDSET\t\t5", "GRDSET*" + " " * 17 + f"{5:>16}", "GRDSET  " + " " * 8 + f"{5:>8}", "=,*(1),=,*(1.),==", "=(3)",
    "RBE2,900,1,123456,2,3", "CSHELL,900,1,1,2,3", "CONM2,900,1,,5.", "MPC,1,1,1,1.,2,1,-1.", "SPOINT,9000", "GRIDB,9000,,,0."])
def test_nastran_cards_that_could_change_the_mesh(card, tmp_path):
    data, path = tree(write(bar(), tmp_path, "nastran"), "nastran"), tmp_path / "part.nas"
    whole = path.read_text()
    path.write_text(whole.replace("ENDDATA", card + "\nENDDATA"))
    refused(tmp_path, data)
    path.write_text(whole.replace("ENDDATA", "MAT1,9,2.+11,,.3\nPSOLID,9,9\nCORD2R,5,,0.,0.,0.,0.,0.,1.,\n,1.,0.,0.\nSPC1,1,123,1\nGRDSET,,0\nPARAM,POST,-1\nENDDATA"))
    loaded(tmp_path, data)


def test_nastran_include_above_the_bulk_data(tmp_path):
    data, path = tree(write(bar(), tmp_path, "nastran"), "nastran"), tmp_path / "part.nas"
    text = path.read_text()
    path.write_text("SOL 101\nCEND\nINCLUDE 'x.dat'\n" + ("" if "BEGIN BULK" in text else "BEGIN BULK\n") + text)
    assert "INCLUDE" in refused(tmp_path, data)


def test_gmsh_node_counts(tmp_path):
    data, path = tree("part.msh", "gmsh", regions={"left": "steel", "right": "soft"}), tmp_path / "part.msh"
    for name in ("gmsh_22.msh", "gmsh_41.msh"):
        text = (FILES / name).read_text()
        old = re.search(r"\$Nodes\n.*\n", text)[0]
        new = old.replace(" 78 1 ", " 300000000 1 ") if name == "gmsh_41.msh" else "$Nodes\n300000000\n"
        assert new != old
        path.write_text(text.replace(old, new))
        assert "do not hold what they announce" in refused(tmp_path, data)


def test_an_exodus_header_that_miscounts(tmp_path):
    data, path = tree(write(bar(), tmp_path, "exodus"), "exodus"), tmp_path / "part.exo"
    whole = path.read_bytes()
    at = whole.index(b"num_elem\0\0\0\0"[:8]) + 8              # the length of the dimension stands behind its name
    assert whole[at:at + 4] == (144).to_bytes(4, "big")
    path.write_bytes(whole[:at] + (3).to_bytes(4, "big") + whole[at + 4:])
    assert "announces 3 elements and its blocks hold 144" in refused(tmp_path, data)


def test_exodus_in_hdf5_is_refused(tmp_path):
    data = tree(write(bar(), tmp_path, "exodus"), "exodus")
    (tmp_path / "part.exo").write_bytes(b"\x89HDF\r\n\x1a\n" + bytes(500))
    assert "HDF5" in refused(tmp_path, data)


def test_regions_and_their_materials(tmp_path):
    data = abaqus(tmp_path, bar())
    block = data["geometry"]["mesh_file"]
    for given, word in (({"LEFT": "steel"}, "RIGHT"), ({"LEFT": "steel", "RIGHT": "soft", "THIRD": "soft"}, "THIRD"), ({"MIDDLE": "steel"}, "MIDDLE")):
        block["regions"] = given
        with pytest.raises(DocumentError) as caught:
            loaded(tmp_path, data)
        assert word in str(caught.value) and caught.value.path.startswith("geometry.mesh_file"), str(caught.value)
    block["regions"] = {}
    refused(tmp_path, data, "geometry.mesh_file.regions")
    block["regions"] = {"LEFT": "steel", "RIGHT": "wood"}
    assert "wood" in refused(tmp_path, data, "geometry.mesh_file.regions.RIGHT")


def test_tetrahedra_in_no_region_or_in_two(tmp_path):
    (tmp_path / "part.inp").write_text(SPARSE.replace(" ONE, OTHER\n", " ONE\n"))
    data = tree("part.inp", regions={"BODY": "steel"}, unit="m")
    assert "none of the region sets ['BODY'], 1 elements in all" in refused(tmp_path, data, "geometry.mesh_file.regions")
    (tmp_path / "part.inp").write_text(SPARSE)
    data["geometry"]["mesh_file"]["regions"] = {"BODY": "steel", "ONE": "soft"}
    assert "more than one region set" in refused(tmp_path, data, "geometry.mesh_file.regions")
    data = gmsh_tree(tmp_path, bar())
    path = tmp_path / "part.msh"
    text, last = path.read_text(), len(bar().tets) + 112
    path.write_text(text.replace(f"\n{last} 4 2 8 8 ", f"\n{last} 4 2 0 0 "))
    assert path.read_text() != text and "in no physical volume" in refused(tmp_path, data)
    text = (FILES / "gmsh_41.msh").read_text()
    path.write_text(text.replace(" 1 1 6 -1 2 ", " 2 1 2 6 -1 2 "))
    assert path.read_text() != text and "two physical volumes" in refused(tmp_path, tree("part.msh", "gmsh", regions={"left": "steel", "right": "soft"}))


def changed(mesh, nodes=None, tets=None, regions=None, faces=None):
    return assembled(mesh.nodes if nodes is None else nodes, mesh.tets if tets is None else tets, mesh.regions if regions is None else regions,
                     mesh.region_names, mesh.tagged_faces if faces is None else faces)


def gmsh_tree(folder, mesh, **block):
    return tree(write(mesh, folder, "gmsh"), "gmsh", **block)


def test_tetrahedra_without_volume_and_not_finite_nodes(tmp_path):
    mesh = bar()
    nodes = mesh.nodes.copy()
    nodes[mesh.tets[5][0]] = nodes[mesh.tets[5][1:]].mean(axis=0)
    assert "tetrahedra have no volume" in refused(tmp_path, gmsh_tree(tmp_path, changed(mesh, nodes)))
    for bad in (np.nan, np.inf):
        nodes = mesh.nodes.copy()
        nodes[12, 1] = bad
        refused(tmp_path, gmsh_tree(tmp_path, changed(mesh, nodes)))


def test_double_tetrahedra_and_overlaps(tmp_path):
    mesh = bar()
    assert "in the file twice" in refused(tmp_path, gmsh_tree(tmp_path, changed(mesh, tets=np.vstack([mesh.tets, mesh.tets[:3]]), regions=np.r_[mesh.regions, 0, 0, 0])))
    inner = int(np.argmin(np.linalg.norm(mesh.nodes - [50, 10, 5], axis=1)))
    row = mesh.tets[np.any(mesh.tets == inner, axis=1)][0]
    far = int(np.argmax(np.linalg.norm(mesh.nodes - [50, 10, 5], axis=1)))
    extra = np.r_[row[row != inner][:2], inner, far]
    refused(tmp_path, gmsh_tree(tmp_path, changed(mesh, tets=np.vstack([mesh.tets, extra]), regions=np.r_[mesh.regions, 0])))


def test_inverted_tetrahedra_and_unused_nodes_are_counted(tmp_path):
    mesh = bar()
    tets = mesh.tets.copy()
    tets[:7] = tets[:7][:, [0, 1, 3, 2]]
    nodes = np.vstack([mesh.nodes, [[1e3, 0, 0], [0, 1e3, 0]]])
    turned = copy.copy(mesh)
    turned.nodes, turned.tets = nodes, tets
    result = run(loaded(tmp_path, gmsh_tree(tmp_path, turned)), verbose=False)
    about = result.summary()["mesh_file"]
    assert (about["inverted_tetrahedra"], about["unused_nodes"], about["nodes"], about["bounding_box"]["high"]) == (7, 2, 63, [100.0, 20.0, 10.0])
    straight = run(loaded(tmp_path, gmsh_tree(tmp_path, mesh)), verbose=False)
    assert np.allclose(result.arrays()["displacement"], straight.arrays()["displacement"], rtol=1e-9)


def test_names_of_faces(tmp_path):
    mesh, faces = bar(), dict(bar().tagged_faces)
    del faces["z1"]
    got = mesh_file.of(loaded(tmp_path, gmsh_tree(tmp_path, changed(mesh, faces=faces))))
    assert sorted(got.mesh.tagged_faces) == ["outer", "x0", "x1", "y0", "y1", "z0"] and got.about["faces"]["outer"] == 24
    faces["outer"] = faces.pop("z0")
    assert "'outer'" in refused(tmp_path, gmsh_tree(tmp_path, changed(mesh, faces=faces)))
    faces = dict(mesh.tagged_faces)
    faces["X0"] = faces.pop("z1")
    assert "differ only in capitals" in refused(tmp_path, gmsh_tree(tmp_path, changed(mesh, faces=faces)))
    faces = dict(mesh.tagged_faces)
    faces["again"] = faces["x0"][:3]
    assert "share 3 triangles" in refused(tmp_path, gmsh_tree(tmp_path, changed(mesh, faces=faces)))
    data = gmsh_tree(tmp_path, mesh)
    data["physics"]["part"]["supports"] = {"nowhere": "fixed"}
    text = refused(tmp_path, data, "physics.part.supports.nowhere")
    assert "x0" in text and "z1" in text


# ------------------------------------------------------------------------------------------- bodies that touch

def pair(gap, second=(2, 3, 2), joined=False, shift=0.0, scale=1.0):
    """Two blocks, LEFT and RIGHT, that meet at x = 1 with a gap."""
    a, b = box_mesh(1, 1, 1, 2, 2, 2), box_mesh(1, 1, 1, *((2, 2, 2) if joined else second))
    nodes = np.vstack([a.nodes, b.nodes + [1 + gap, shift, 0]]) * scale
    tets = np.vstack([a.tets, b.tets + len(a.nodes)])
    if joined:
        _, first, back = np.unique(np.round(nodes / scale, 9), axis=0, return_index=True, return_inverse=True)
        nodes, tets = nodes[first], back.ravel()[tets]
    return assembled(nodes, tets, np.repeat([0, 1], [len(a.tets), len(b.tets)]), ("LEFT", "RIGHT"), {})


def touching(mesh, folder):
    data = gmsh_tree(folder, mesh, unjoined="intended")
    data["physics"]["part"] = {"type": "mechanics.elasticity3d", "supports": {"outer": "fixed"}}
    doc = loaded(folder, data)
    said = [d for d in doc.diagnostics if d.code == "W-MESH-UNJOINED"]
    assert len(said) == bool(mesh_file.of(doc).touching)
    return mesh_file.of(doc).touching


def test_bodies_that_touch_without_common_nodes(tmp_path):
    rng = np.random.default_rng(4)
    for seed in range(20):
        second, scale = tuple(int(v) for v in rng.integers(1, 5, 3)), float(10 ** rng.uniform(-3, 3))
        assert not touching(pair(0.0, joined=True, scale=scale), tmp_path)
        for gap in (0.0, 1e-3):
            found = touching(pair(gap, second, scale=scale), tmp_path)
            assert len(found) == 1 and found[0]["regions"] == ["LEFT", "RIGHT"], (seed, gap, second)
            assert found[0]["area"] == pytest.approx(scale ** 2, rel=1e-9) and found[0]["largest_gap"] == pytest.approx(gap * scale, abs=1e-9 * scale)
        longest = np.sqrt(2) * max(0.5, 1 / second[1], 1 / second[2])
        assert not touching(pair(0.12 * longest, second, scale=scale), tmp_path)


def test_touching_bodies_are_refused_unless_intended(tmp_path):
    data = gmsh_tree(tmp_path, pair(0.0))
    data["physics"]["part"] = {"type": "mechanics.elasticity3d", "supports": {"outer": "fixed"}}
    with pytest.raises(DocumentError) as caught:
        loaded(tmp_path, data)
    text = str(caught.value)
    assert "'LEFT' and 'RIGHT' touch over 1 mm^2" in text and '"unjoined": "intended"' in text and "E-MESH-UNJOINED" in text


def test_a_body_split_by_double_nodes(tmp_path):
    mesh = bar()
    tets, nodes = mesh.tets.copy(), mesh.nodes
    right = mesh.nodes[mesh.tets].mean(axis=1)[:, 0] > 100 / 3 * 2
    cut = np.unique(tets[right])
    cut = cut[np.abs(nodes[cut][:, 0] - 200 / 3) < 1e-9]
    table = np.arange(len(nodes))
    table[cut] = len(nodes) + np.arange(len(cut))
    tets[right] = table[tets[right]]
    found = touching(changed(mesh, np.vstack([nodes, nodes[cut]]), tets, faces={}), tmp_path)
    assert len(found) == 1 and found[0]["regions"] == ["RIGHT"] and found[0]["area"] == pytest.approx(200, rel=1e-12)


def cube(size, low=(0, 0, 0), cells=1):
    size, cells = np.broadcast_to(size, 3), np.broadcast_to(cells, 3)
    m = box_mesh(*(float(v) for v in size), *(int(v) for v in cells))
    return m.nodes + low, m.tets


def both(one, two):
    return assembled(np.vstack([one[0], two[0]]), np.vstack([one[1], two[1] + len(one[0])]), np.repeat([0, 1], [len(one[1]), len(two[1])]), ("LEFT", "RIGHT"), {})


@pytest.mark.parametrize("one, two", [
    (cube(10, cells=2), cube(10, (9, 0, 0), 2)), (cube(10, cells=2), cube(10, (7, 0, 0), 2)), (cube(10, cells=2), cube(10, (7.3, 1.1, 2.7), 3)),
    (cube(10), cube(4, (3, 3, 3))), (cube(10, cells=3), cube(4, (3, 3, 3))),
    (cube((40, 40, 2), cells=(2, 2, 1)), cube((3, 3, 60), (11, 12, -29))),              # a rod through a plate, no node of one in the other
    (cube((40, 40, 2), cells=(10, 10, 1)), cube((3, 3, 60), (11, 12, -59))),              # that ends inside the plate
    (cube(10), cube(10)), (cube(10, cells=2), cube(10, cells=3)),                      # the same body twice
    (cube((10, 10, 0.3), cells=(3, 3, 1)), cube((10, 10, 0.3), cells=(2, 2, 1)))])
def test_bodies_that_lie_inside_each_other(one, two, tmp_path):
    for turned in (np.eye(3), np.linalg.qr(np.random.default_rng(3).normal(size=(3, 3)))[0]):
        for a, b in ((one, two), (two, one)):
            data = gmsh_tree(tmp_path, both((a[0] @ turned, a[1]), (b[0] @ turned, b[1])), unjoined="intended")
            data["physics"]["part"] = {"type": "mechanics.elasticity3d", "supports": {"outer": "fixed"}}
            assert "'LEFT' and 'RIGHT' lie inside each other" in refused(tmp_path, data)


@pytest.mark.parametrize("shift", [(5, 5), (3, 3), (-5, 0), (0, 6), (5, -5)])
@pytest.mark.parametrize("size, cells", [(10, 1), (3, 1), (10, 3)])
def test_contact_over_a_part_of_a_coarse_face(shift, size, cells, tmp_path):
    covered = np.prod([max(0, min(10, s + size) - max(0, s)) for s in shift])
    found = touching(both(cube(10), cube(size, (*shift, 10), cells)), tmp_path)
    assert bool(found) == (covered > 0) and all(f["area"] > 0.3 * covered for f in found)


@pytest.mark.parametrize("low", [(10, 10, 0), (10, 10, 10), (0, 10, 10), (10, 3, 10), (12, 0, 0), (0, 0, 14)])
def test_bodies_that_share_an_edge_or_a_corner_or_nothing(low, tmp_path):
    for cells in (1, 2, 3):
        assert not touching(both(cube(10, cells=2), cube(10, low, cells)), tmp_path), (low, cells)


@pytest.mark.parametrize("sides", [(12, 12), (12, 48), (48, 12), (17, 29), (24, 13)])
def test_a_shaft_longer_than_its_hub(sides, tmp_path):
    """The shaft's edges run through the end faces of the hub near the bore, by the flatness of the sides: touching, not inside each other."""
    for turn in (0.0, 0.3, 0.5):
        for low, height in ((-1.0, 3.0), (0.1, 0.1), (0.1, 3.0)):
            a, b = ring(0.4, 1.0, sides[0], turn * 2 * np.pi / sides[0]), ring(1.0, 1.6, sides[1], 0.0)
            shaft = a[0] * [1, 1, height / 0.3] + [0, 0, low]
            assert len(touching(both((shaft, a[1]), b), tmp_path)) == 1


def ring(inner, outer, sides, start):
    """A hollow or full prism of ``sides`` sides, one cell high, its radii 0 or more."""
    corner, cells = [], []
    radii = [r for r in (inner, outer)]
    for z in (0.0, 0.3):
        for r in radii:
            for i in range(sides):
                a = start + 2 * np.pi * i / sides
                corner.append([r * np.cos(a), r * np.sin(a), z])
    s = sides
    for i in range(s):
        j = (i + 1) % s
        low = [i, s + i, s + j, j]                               # inner i, outer i, outer j, inner j
        v = [*low, *(2 * s + k for k in low)]
        cells += [[v[a] for a in t] for t in ((0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6))]
    return np.array(corner), np.array(cells)


@pytest.mark.parametrize("sides", [12, 17])
@pytest.mark.parametrize("turn", [0.0, 0.5])
def test_a_cylinder_in_a_bore(sides, turn, tmp_path):
    """Both drawn as polygons on the same circle: with sides that do not meet, the faces are apart by up to the sagitta."""
    shaft, hub = ring(0.4, 1.0, sides, turn * 2 * np.pi / sides), ring(1.0, 1.6, 12, 0.0)
    nodes, tets = np.vstack([shaft[0], hub[0]]), np.vstack([shaft[1], hub[1] + len(shaft[0])])
    found = touching(assembled(nodes, tets, np.repeat([0, 1], [len(shaft[1]), len(hub[1])]), ("LEFT", "RIGHT"), {}), tmp_path)
    assert len(found) == 1
    assert found[0]["area"] == pytest.approx(2 * np.pi * 0.3, rel=0.05), "the whole bore, not a few facets"


# ------------------------------------------------------------------------------------------- who reads a mesh file

def test_every_other_kind_refuses_by_name(tmp_path):
    data = abaqus(tmp_path, bar())
    registry._load_builtin()
    types = sorted(registry.physics_types())
    assert len([t for t in types if "3d" in t]) > 30 and set(mesh_file.TYPES) == set(KINDS) <= set(types)
    for kind in types:
        if kind in mesh_file.TYPES:
            continue
        data["physics"] = {"part": {"type": kind}}
        text = refused(tmp_path, data, "geometry.mesh_file")
        assert f"not by '{kind}'" in text and "thermal.steady3d" in text


def test_nothing_else_beside_the_mesh_file(tmp_path):
    data = abaqus(tmp_path, bar())
    refused(tmp_path, data | {"mesh": {"element_size": "1 mm"}}, "mesh.element_size")
    two = copy.deepcopy(data)
    two["physics"]["heat"] = {"type": "thermal.steady3d"}
    refused(tmp_path, two, "openphysics")
    two = copy.deepcopy(data)
    two["geometry"]["version"] = 1
    with pytest.raises(DocumentError):
        loaded(tmp_path, two)
    for key, value in (("format", "stl"), ("length_unit", "inch"), ("unjoined", "yes")):
        wrong = copy.deepcopy(data)
        wrong["geometry"]["mesh_file"][key] = value
        refused(tmp_path, wrong, f"geometry.mesh_file.{key}")


def test_a_document_without_a_folder_looks_at_no_path(tmp_path, monkeypatch):
    data = abaqus(tmp_path, bar())
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(mesh_file, "read_below", lambda *a: pytest.fail("the path was looked at"))
    said = set()
    for path in ("part.inp", "missing.inp", "/etc/passwd"):
        data["geometry"]["mesh_file"]["path"] = path
        for make in (Document.from_dict, lambda d: Document.loads(json.dumps(d))):
            with pytest.raises(DocumentError) as caught:
                make(copy.deepcopy(data))
            assert caught.value.path == "geometry.mesh_file.path"
            said.add(str(caught.value))
    assert len(said) == 1 and "Document.load" in said.pop()


def test_a_system_without_safe_opening_refuses(tmp_path, monkeypatch):
    data = abaqus(tmp_path, bar())
    monkeypatch.setattr(mesh_file, "_SAFE_OPEN", False)
    monkeypatch.setattr(os, "open", lambda *a, **k: pytest.fail("opened"))
    with pytest.raises(DocumentError) as caught:
        mesh_file.read_below(tmp_path, "part.inp")
    assert "this operating system" in str(caught.value), data


def test_a_folder_given_from_python(tmp_path):
    data = abaqus(tmp_path, bar())
    assert mesh_file.of(Document.from_dict(data, base_directory=tmp_path)).about["tetrahedra"] == 144


def test_the_mcp_server_reads_no_mesh_file(tmp_path):
    from simcase.mcp_server import Workspace
    data, said = abaqus(tmp_path, bar()), set()
    for path in ("part.inp", "missing.inp"):
        data["geometry"]["mesh_file"]["path"] = path
        saved(tmp_path, data)
        outcome = Workspace(tmp_path).call("simcase_validate", {"model": "model.json"})
        said.add("".join(outcome.texts()))
    assert len(said) == 1 and "MCP server" in said.pop()


def test_studio_gives_the_same_answer_whether_the_file_exists_or_not(tmp_path, monkeypatch):
    from simcase.studio.server import validation_payload
    data, said = abaqus(tmp_path, bar()), set()
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(mesh_file, "read_below", lambda *a: pytest.fail("the path was looked at"))
    for kind in KINDS:
        given = tree("part.inp", kind=kind)
        for path in ("part.inp", "missing.inp"):
            given["geometry"]["mesh_file"]["path"] = path
            reply = validation_payload(copy.deepcopy(given))
            assert not reply.get("ok") and not reply.get("valid")
            said.add((kind, repr(reply)))
    assert len(said) == len(KINDS), data and said


def test_a_mesh_that_is_too_large_for_the_kind_names_the_file(tmp_path, monkeypatch):
    from simcase import mechanics_cyclic3d
    data = abaqus(tmp_path, sector(), kind="mechanics.cyclic_modes3d")
    monkeypatch.setattr(mechanics_cyclic3d, "MAXIMUM_NODES", 50)
    with pytest.raises(DocumentError) as caught:
        run(loaded(tmp_path, data), verbose=False)
    assert caught.value.path == "geometry.mesh_file.path" and "element_size" not in str(caught.value)


def test_the_command_line(tmp_path, capsys):
    from simcase.cli import main
    path = saved(tmp_path, abaqus(tmp_path, bar(), kind="thermal.steady3d"))
    assert main(["validate", str(path)]) == 0
    text = capsys.readouterr().out
    assert "mesh file part.inp (abaqus" in text and "100 x 20 x 10 mm" in text and "SHA-256" in text
    assert main(["run", str(path)]) == 0


SWAPPER = """
import os, sys
home, outside = sys.argv[1:]
os.chdir(home)
os.symlink(outside, "link"); os.symlink(os.path.join(outside, "part.inp"), "sub/link")
print("ready", flush=True)
while True:                                 # the folder, then the file, is a link to the outside and back again
    for a, b in (("sub", "link"), ("sub/part.inp", "sub/link")):
        for one, two in ((a, "kept"), (b, a), (a, b), ("kept", a)):
            os.rename(one, two)
"""


def test_a_link_put_in_place_while_the_file_is_opened(tmp_path):
    """A second process exchanges the folder and the file for links to another file: that one is never read."""
    home, outside = tmp_path / "home", tmp_path / "outside"
    (home / "sub").mkdir(parents=True)
    outside.mkdir()
    (home / "sub" / "part.inp").write_bytes(b"mine")
    (outside / "part.inp").write_bytes(b"secret")
    with subprocess.Popen([sys.executable, "-c", SWAPPER, str(home), str(outside)], stdout=subprocess.PIPE) as other:
        try:
            assert other.stdout.readline().strip() == b"ready"
            read = said = 0
            for _ in range(4000):
                try:
                    assert mesh_file.read_below(home, "sub/part.inp") == b"mine"
                    read += 1
                except DocumentError as exc:
                    said += "is a link" in str(exc)
            assert other.poll() is None and read and said, (read, said)
        finally:
            other.kill()


@pytest.mark.parametrize("page", ["packages/simcase/mesh_file.md", "locales/ko/pages/packages/simcase/mesh_file.md"])
def test_the_example_of_the_page(page, tmp_path):
    text = (Path(__file__).parents[2] / "docs" / page).read_text(encoding="utf-8")
    shutil.copy(FILES / "gmsh_41.msh", tmp_path / "blocks.msh")
    result = run(loaded(tmp_path, json.loads(re.search(r"```json\n(.*?)```", text, re.S)[1])), verbose=False)
    assert f"{result.arrays()['temperature'].max():.3f} K" == "301.295 K" and "301.295 K" in text
    rows = dict(re.findall(r"^\| (Gmsh|Abaqus|Nastran|Exodus II) \| (.*?) \|", text, re.M))
    assert set(rows) == {"Gmsh", "Abaqus", "Nastran", "Exodus II"}
    assert f"{mesh_file.MAXIMUM_TETRAHEDRA:,}" in text and f"{mesh_file.MAXIMUM_BYTES / 1e6:.0f} MB" in text
