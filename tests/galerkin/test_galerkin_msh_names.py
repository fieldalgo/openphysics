"""Physical names through galerkin's ``write_msh`` (MSH 2.2) and ``read_msh``.

Measured with Gmsh 4.15.2 (``gmsh a.msh -save -format msh22|msh41``) and galerkin's own
reader, before this check existed:

* a name with any character ``str.splitlines`` breaks a line at, or a lone ``"``,
  vanished in galerkin's own round trip;
* ``a"b``, the empty name, NUL and names over 128 bytes in UTF-8 came back from
  galerkin but not from Gmsh, which ends a name at the quote or NUL, drops an empty
  one and keeps 128 bytes (cutting ``"가" * 43`` inside a character, so the file it
  saved was not UTF-8);
* a duplicate or zero physical tag put two names on one tag or none, and a tag that
  is not an integer failed half way through the file.

``write_msh`` now refuses those names and tags before it opens the file. The rule is
meshine's ``write_msh``, gmshio's ``.geo`` names and simcase's boundary tags: galerkin
imports none of them, so ``MAX_NAME_BYTES`` is its own and a test pins it to theirs.

Gmsh keeps VT, FF, FS, GS, RS, NEL, LS and PS inside a name, but ``read_msh`` split
lines with ``str.splitlines`` and lost them; it now splits at ``\\n`` (dropping the CR
of a CRLF file). Two physical groups of the boundary dimension with one name kept
only the last; Gmsh itself keeps one group per name and dimension (the ``.geo``
refuses the second tag, the API blanks its name, a re-save drops it), so
``read_msh`` refuses the file. A file that is not UTF-8 raises ``GmshFormatError``
naming the path, line, column and byte instead of a bare ``UnicodeDecodeError``.

Every file is written as bytes, so the tests see the same bytes on Windows.
"""

import subprocess

import numpy as np
import pytest

from galerkin import box_mesh, read_msh, write_msh
from galerkin.gmsh import MAX_NAME_BYTES, GmshFormatError
from galerkin.mesh import Mesh, layered_rectangle_mesh
from galerkin.mesh3d import Mesh3D

PLANAR = layered_rectangle_mesh([0.4, 1.0], 0.5, [2, 3], 2, region_names=["core", "clad"])
SOLID = box_mesh(1, 1, 1, 2, 2, 2)

LINE_BREAKS = ["\n", "\r", "\x0b", "\x0c", "\x1c", "\x1d", "\x1e", "\x85", "\u2028", "\u2029"]

#: (value, a phrase the message must contain)
BAD_NAMES = ([('a"b', "double quote"), ('"', "double quote"), ("", "empty"),
              ("a\x00b", "NUL"), ("a\ud800b", "UTF-8"), ("a" * 129, "129 bytes"),
              ("가" * 43, "129 bytes"), ("\U0001F600" * 33, "132 bytes")]
             + [(f"a{c}b", "line break") for c in LINE_BREAKS])

GOOD_NAMES = [" ", " a ", "a b", "a\\b", "a\\", "a\\nb", "a\tb", "a\x01b", "a\x1fb", "a\x7fb",
              "é", "공동", "\U0001F600", "a,b;c}", "$End", "$EndPhysicalNames", "a|b",
              "a" * 128, "가" * 42, "\U0001F600" * 32, "é" * 64]


def planar(boundary="left", region="core"):
    """``PLANAR`` with boundary ``left`` renamed to ``boundary`` and region ``core`` to ``region``."""
    ren = {"left": boundary}
    return Mesh(PLANAR.nodes, PLANAR.triangles,
                {ren.get(k, k): v for k, v in PLANAR.boundary.items()},
                {ren.get(k, k): v for k, v in PLANAR.boundary_edges.items()},
                PLANAR.regions, [region, "clad"])


def solid(boundary="x0"):
    return Mesh3D(SOLID.nodes, SOLID.tets,
                  {(boundary if k == "x0" else k): v for k, v in SOLID.boundary.items()})


def _physical(name):
    return {name: 1, "right": 2, "top": 3, "bottom": 4}


#: every name write_msh writes: (the words the error names it by, call that writes it)
SITES = {
    "planar boundary": ("a key of mesh.boundary", lambda n, p: write_msh(planar(boundary=n), p)),
    "solid boundary": ("a key of mesh.boundary", lambda n, p: write_msh(solid(n), p)),
    "physical": ("a key of physical", lambda n, p: write_msh(planar(boundary=n), p, _physical(n))),
    "region": ("mesh.region_names[0]", lambda n, p: write_msh(planar(region=n), p)),
}


@pytest.mark.parametrize("site", SITES)
@pytest.mark.parametrize("value,phrase", BAD_NAMES)
def test_a_name_that_does_not_come_back_is_refused(site, value, phrase, tmp_path):
    where, write = SITES[site]
    path = tmp_path / "m.msh"
    with pytest.raises(ValueError) as err:
        write(value, path)
    message = str(err.value)
    assert message.startswith(f"write_msh: {where} ") and phrase in message, message
    assert message.endswith(repr(value)), message
    assert not path.exists(), "refused before the file is opened"


@pytest.mark.parametrize("value", [1, None, b"left", ("a",)])
def test_a_name_that_is_not_text_is_refused(value, tmp_path):
    with pytest.raises(TypeError, match=r"^write_msh: a key of mesh\.boundary must be a str"):
        write_msh(planar(boundary=value), tmp_path / "m.msh")
    with pytest.raises(TypeError, match=r"^write_msh: mesh\.region_names\[0\] must be a str"):
        write_msh(planar(region=value), tmp_path / "m.msh")


@pytest.mark.parametrize("tag", ["1", 1.0, 1.5, True, None])
def test_a_tag_that_is_not_an_integer_is_refused(tag, tmp_path):
    path = tmp_path / "m.msh"
    with pytest.raises(TypeError, match=r"^write_msh: physical\['left'\] must be an int"):
        write_msh(planar(), path, {"left": tag, "right": 2, "top": 3, "bottom": 4})
    assert not path.exists()


@pytest.mark.parametrize("physical,where,phrase", [
    ({"left": 0, "right": 2, "top": 3, "bottom": 4}, "left", "0 marks an element outside every group"),
    ({"left": 2, "right": 2, "top": 3, "bottom": 4}, "right", "is also physical['left']"),
])
def test_a_tag_that_loses_a_name_is_refused(physical, where, phrase, tmp_path):
    with pytest.raises(ValueError, match=rf"^write_msh: physical\['{where}'\]") as err:
        write_msh(planar(), tmp_path / "m.msh", physical)
    assert phrase in str(err.value)


def test_two_regions_with_one_name_are_refused(tmp_path):
    """They were written as one physical group, so the first region came back named "5"."""
    path = tmp_path / "m.msh"
    with pytest.raises(ValueError, match="'clad' more than once"):
        planar(region="clad")
    mesh = planar()
    mesh.region_names[0] = "clad"                                        # past the mesh's own check
    with pytest.raises(ValueError, match=r"^write_msh: mesh\.region_names\[1\] is also "
                                         r"mesh\.region_names\[0\]; .*got 'clad'$"):
        write_msh(mesh, path)
    assert not path.exists()


def test_numpy_and_negative_tags_still_write(tmp_path):
    path = tmp_path / "m.msh"
    write_msh(planar(), path, {"left": np.int64(-1), "right": 2, "top": 3, "bottom": 4})
    assert set(read_msh(path).boundary_edges) == {"left", "right", "top", "bottom"}


def test_the_limit_is_the_one_of_the_other_writers():
    """galerkin imports none of these packages; the value is pinned here instead."""
    assert MAX_NAME_BYTES == 128
    meshine = pytest.importorskip("meshine.mesh3d")
    gmshio_geo = pytest.importorskip("gmshio.geo")
    assert MAX_NAME_BYTES == meshine.MAX_NAME_BYTES == gmshio_geo.MAX_NAME_BYTES
    simcase = pytest.importorskip("simcase.geometry_document")
    assert MAX_NAME_BYTES == simcase.MAX_TAG_BYTES


@pytest.mark.parametrize("name", GOOD_NAMES)
def test_an_accepted_name_comes_back(name, tmp_path):
    write_msh(planar(boundary=name, region=name), tmp_path / "p.msh")
    back = read_msh(tmp_path / "p.msh")
    assert name in back.boundary_edges and back.region_names == [name, "clad"]
    write_msh(solid(name), tmp_path / "s.msh")
    back = read_msh(tmp_path / "s.msh")
    assert name in back.boundary and name in back.tagged_faces


# ---------------------------------------------------------------------------
# read_msh

def _bytes_with(name: bytes, mesh=None):
    """What write_msh writes for ``mesh`` (planar by default) with boundary
    ``PLACEHOLDER``, the name's bytes put in its place."""
    import os
    import tempfile
    fd, path = tempfile.mkstemp(suffix=".msh")
    os.close(fd)
    try:
        write_msh(mesh or planar(boundary="PLACEHOLDER"), path)
        with open(path, "rb") as fh:
            raw = fh.read()
    finally:
        os.unlink(path)
    return raw.replace(b'"PLACEHOLDER"', b'"' + name + b'"')


# Gmsh 4.15.2 keeps these inside a name; LF, CR and NUL it changes
KEPT_BY_GMSH = ["\x0b", "\x0c", "\x1c", "\x1d", "\x1e", "\x85", "\u2028", "\u2029"]


@pytest.mark.parametrize("ch", KEPT_BY_GMSH)
def test_a_name_with_a_character_gmsh_keeps_is_read_whole(ch, tmp_path):
    path = tmp_path / "m.msh"
    path.write_bytes(_bytes_with(f"a{ch}b".encode("utf-8")))
    assert f"a{ch}b" in read_msh(path).boundary_edges


@pytest.mark.parametrize("mesh", ["planar", "solid"])
def test_write_msh_writes_lf_line_ends_on_every_os(mesh, tmp_path):
    """Text mode wrote CRLF on Windows (seen there: the bytes split at LF lost "$Elements")."""
    path = tmp_path / "m.msh"
    write_msh(planar() if mesh == "planar" else solid(), path)
    raw = path.read_bytes()
    assert b"\r" not in raw and raw.endswith(b"$EndElements\n")
    assert raw.split(b"\n").count(b"$Elements") == 1


def test_crlf_line_ends_read_the_same_as_lf(tmp_path):
    raw = _bytes_with(b"left")
    (tmp_path / "lf.msh").write_bytes(raw)
    (tmp_path / "crlf.msh").write_bytes(raw.replace(b"\n", b"\r\n"))
    a, b = read_msh(tmp_path / "lf.msh"), read_msh(tmp_path / "crlf.msh")
    assert np.array_equal(a.nodes, b.nodes) and np.array_equal(a.triangles, b.triangles)
    assert a.region_names == b.region_names and set(a.boundary_edges) == set(b.boundary_edges)
    for k in a.boundary_edges:
        assert np.array_equal(a.boundary_edges[k], b.boundary_edges[k])


def test_a_file_with_cr_line_ends_is_refused(tmp_path):
    """Gmsh 4.15.2 reads such a file as an empty mesh; it is not one Gmsh writes."""
    path = tmp_path / "m.msh"
    path.write_bytes(_bytes_with(b"left").replace(b"\n", b"\r"))
    with pytest.raises(GmshFormatError, match="no \\$MeshFormat section"):
        read_msh(path)


def _with_duplicate(raw: bytes, line: bytes) -> bytes:
    """``raw`` with one more $PhysicalNames entry ``line``."""
    head, rest = raw.split(b"$PhysicalNames\n", 1)
    count, rest = rest.split(b"\n", 1)
    return head + b"$PhysicalNames\n" + str(int(count) + 1).encode() + b"\n" + line + b"\n" + rest


def test_two_boundary_groups_with_one_name_are_refused(tmp_path):
    # write_msh tags left 1, bottom 2 (sorted, PLACEHOLDER first): name tag 2 "left" as well
    raw = _bytes_with(b"left").replace(b'1 2 "bottom"', b'1 2 "left"')
    path = tmp_path / "m.msh"
    path.write_bytes(raw)
    with pytest.raises(GmshFormatError) as err:
        read_msh(path)
    message = str(err.value)
    assert message.startswith(f"read_msh: path {str(path)!r}:"), message
    assert "physical curves 1 and 2 are both named 'left'" in message, message


def test_an_unnamed_group_and_a_group_named_by_its_tag_are_refused(tmp_path):
    raw = _bytes_with(b"left")
    raw = raw.replace(b'1 2 "bottom"\n', b"").replace(b"$PhysicalNames\n6\n", b"$PhysicalNames\n5\n")
    raw = raw.replace(b'1 1 "left"', b'1 1 "2"')
    path = tmp_path / "m.msh"
    path.write_bytes(raw)
    with pytest.raises(GmshFormatError, match=r"physical curves 1 and 2 are both named '2' "
                                              r"\(tag 2 has no name"):
        read_msh(path)


def test_two_solid_boundary_groups_with_one_name_are_refused(tmp_path):
    raw = _bytes_with(b"x0", solid("PLACEHOLDER")).replace(b'"x1"', b'"x0"')
    path = tmp_path / "m.msh"
    path.write_bytes(raw)
    with pytest.raises(GmshFormatError, match="physical surfaces 1 and 2 are both named 'x0'"):
        read_msh(path)


def test_a_name_without_elements_is_not_a_clash(tmp_path):
    raw = _with_duplicate(_bytes_with(b"left"), b'1 99 "left"')
    path = tmp_path / "m.msh"
    path.write_bytes(raw)
    assert "left" in read_msh(path).boundary_edges


def test_two_planar_regions_with_one_name_are_refused(tmp_path):
    """They read as region_names ["clad", "clad"]. Measured with Gmsh 4.15.2 and the
    file below: a re-save (msh22 or msh41) keeps the name on the first group only, so
    read_msh then gave ["clad", "6"], and gmshio put the second group's triangles in
    region -1; a .geo cannot name two physical surfaces alike, and write_msh refuses
    two equal region names. As for volumes, the file is refused, naming it."""
    raw = _bytes_with(b"left").replace(b'2 5 "core"', b'2 5 "clad"')
    path = tmp_path / "m.msh"
    path.write_bytes(raw)
    with pytest.raises(GmshFormatError) as err:
        read_msh(path)
    message = str(err.value)
    assert message.startswith(f"read_msh: path {str(path)!r}:"), message
    assert "physical surfaces 5 and 6 are both named 'clad'; regions are looked up" in message, message


def test_an_unnamed_planar_region_clashing_with_a_numeric_name_is_refused(tmp_path):
    raw = _bytes_with(b"left").replace(b'2 5 "core"\n', b"").replace(b'2 6 "clad"', b'2 6 "5"')
    raw = raw.replace(b"$PhysicalNames\n6\n", b"$PhysicalNames\n5\n")
    path = tmp_path / "m.msh"
    path.write_bytes(raw)
    with pytest.raises(GmshFormatError, match=r"physical surfaces 5 and 6 are both named '5' "
                                              r"\(tag 5 has no name"):
        read_msh(path)


def test_planar_regions_with_their_own_names_still_read(tmp_path):
    path = tmp_path / "m.msh"
    path.write_bytes(_bytes_with(b"left"))
    assert read_msh(path).region_names == ["core", "clad"]


def test_a_file_that_is_not_utf8_names_where(tmp_path):
    raw = _bytes_with("café".encode("cp1252"))
    path = tmp_path / "m.msh"
    path.write_bytes(raw)
    offset = raw.index(b"\xe9")
    line = raw[:offset].count(b"\n") + 1
    with pytest.raises(GmshFormatError) as err:
        read_msh(path)
    message = str(err.value)
    assert message.startswith(f"read_msh: path {str(path)!r} is not UTF-8 text: the byte 0xe9 at "
                              f"line {line}, column 9 (byte offset {offset})"), message
    assert "'1 1 \"caf\\xe9\"'" in message, message
    assert isinstance(err.value, ValueError)


def test_a_binary_file_is_refused_as_binary(tmp_path):
    path = tmp_path / "m.msh"
    path.write_bytes(b"$MeshFormat\n2.2 1 8\n\x01\x00\x00\x00\xff\xfe\n$EndMeshFormat\n")
    with pytest.raises(GmshFormatError, match="binary .msh is not supported"):
        read_msh(path)


# ---------------------------------------------------------------------------
# Gmsh 4.15.2, kept so a Gmsh that behaves differently shows up

def _gmsh_command():
    """How to start Gmsh (gmshio.gmsh_command), or None.

    Not gmshio.find_gmsh(): for the gmsh PyPI wheel that names a launcher which starts
    whichever python PATH gives."""
    try:
        import gmshio
    except ImportError:
        return None
    return gmshio.gmsh_command()


needs_gmsh = pytest.mark.skipif(_gmsh_command() is None, reason="gmshio or the gmsh executable not found")


def _resave(src, dst):
    subprocess.run([*_gmsh_command(), str(src), "-save", "-format", "msh22", "-o", str(dst), "-v", "0"],
                   check=True, capture_output=True, timeout=120)


@needs_gmsh
def test_an_accepted_name_comes_back_through_gmsh(tmp_path):
    for k, name in enumerate(GOOD_NAMES):
        src, dst = tmp_path / f"a{k}.msh", tmp_path / f"b{k}.msh"
        write_msh(planar(boundary=name, region=name), src)
        _resave(src, dst)
        back = read_msh(dst)
        assert name in back.boundary_edges and back.region_names == [name, "clad"], name


@needs_gmsh
@pytest.mark.parametrize("name", KEPT_BY_GMSH)
def test_gmsh_keeps_these_characters(name, tmp_path):
    src, dst = tmp_path / "a.msh", tmp_path / "b.msh"
    src.write_bytes(_bytes_with(f"a{name}b".encode("utf-8")))
    _resave(src, dst)
    assert f"a{name}b" in read_msh(dst).boundary_edges


@needs_gmsh
@pytest.mark.parametrize("name", ['a"b', "", "a\x00b", "a" * 129, "a\rb", "a\nb"])
def test_gmsh_changes_the_refused_names(name, tmp_path):
    src, dst = tmp_path / "a.msh", tmp_path / "b.msh"
    src.write_bytes(_bytes_with(name.encode("utf-8")))
    _resave(src, dst)
    try:
        back = read_msh(dst)
    except (GmshFormatError, KeyError, ValueError):   # a line break can break the file
        return
    assert name not in back.boundary_edges


@needs_gmsh
def test_gmsh_cuts_a_long_name_inside_a_character(tmp_path):
    src, dst = tmp_path / "a.msh", tmp_path / "b.msh"
    src.write_bytes(_bytes_with(("가" * 43).encode("utf-8")))
    _resave(src, dst)
    with pytest.raises(GmshFormatError, match="is not UTF-8 text: the byte 0xea at line"):
        read_msh(dst)
