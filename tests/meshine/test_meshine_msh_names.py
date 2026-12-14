# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Region, boundary and interface names ``write_msh`` writes into a .msh file.

``write_msh`` writes each name between double quotes on a ``$PhysicalNames`` line,
in UTF-8. It refuses exactly the names that do not come back unchanged through
``gmshio.read_msh`` directly (path A) and through Gmsh 4.15.2 reading the file and
saving it again (path B), measured with the PyPI wheel:

* a double quote ends the name early;
* the empty name: Gmsh drops it (B);
* NUL: Gmsh ends the name there (B);
* every character ``str.splitlines`` breaks a line at (``\\n``, ``\\r``, ``\\x0b``,
  ``\\x0c``, ``\\x1c``-``\\x1e``, ``\\x85``, U+2028, U+2029) splits the
  ``$PhysicalNames`` line ``read_msh`` reads (A and B);
* a lone surrogate cannot be encoded as UTF-8;
* Gmsh keeps only the first 128 bytes of a name, and cuts a multi-byte character in
  two at that edge (B). An interface is written as ``"a|b"``, so with
  ``interfaces=True`` the joined name must fit too.

Everything else came back unchanged and is accepted: spaces at either end,
backslashes, tabs and the other control characters, ``$End``, ``|`` and non-ASCII
text, which ``write_msh`` used to refuse with an unexplained ``UnicodeEncodeError``.
These are the rules of ``gmshio``'s own name check plus the empty name; meshine
does not import gmshio, so the rules are its own.

The round trips need gmshio (A) and the gmsh executable (B) and are skipped without
them, like ``test_mesh3d.py``.
"""

import subprocess

import pytest

from meshine import Domain, TetMesh, box_sides, extrude, generate, rectangle, write_msh


def _two_layers():
    d = Domain(size=0.6)
    d.add_region("q", rectangle(0, 0, 1, 1))
    return extrude(generate(d, box_sides(0, 1, 0, 1)), [0.0, 0.5, 1.0], {"q": ["lower", "upper"]})


BASE = _two_layers()

LINE_BREAKS = ["\n", "\r", "\x0b", "\x0c", "\x1c", "\x1d", "\x1e", "\x85", " ", " "]

#: (value, a phrase the message must contain)
BAD_NAMES = ([('a"b', "double quote"), ('"', "double quote"), ("", "empty"),
              ("a\x00b", "NUL"), ("a\ud800b", "UTF-8"), ("a" * 129, "129 bytes"),
              ("가" * 43, "129 bytes"), ("\U0001F600" * 33, "132 bytes"),
              ("a" * 10_000, "10000 bytes")]
             + [(f"a{c}b", "line break") for c in LINE_BREAKS])

GOOD_NAMES = [" ", " a ", "a b", "a\\b", "a\\", "a\\nb", "a\tb", "a\x01b", "a\x1fb", "a\x7fb",
              "é", "공동", "\U0001F600", "a,b;c}", "$End", "$EndPhysicalNames", "a|b",
              "a" * 128, "가" * 42, "\U0001F600" * 32, "é" * 64]


def mesh(region="lower", boundary="z0", pair=None):
    """``BASE`` with region 0 renamed to ``region``, tag z0 to ``boundary`` and the one
    interface keyed by ``pair`` (default: the two region names)."""
    faces = {(boundary if k == "z0" else k): v for k, v in BASE.boundary_faces.items()}
    (only,) = BASE.interfaces.values()
    return TetMesh(BASE.nodes, BASE.tetrahedra, BASE.regions, [region, "upper"], faces,
                   interfaces={pair or (region, "upper"): only})


#: every name write_msh writes: (the words the error names it by, mesh with that name, interfaces)
SITES = {
    "region": ("mesh.region_names[0]", lambda n: mesh(region=n, pair=("lower", "upper")), False),
    "boundary": ("a key of mesh.boundary_faces", lambda n: mesh(boundary=n), False),
    "interface": ("mesh.interfaces", lambda n: mesh(pair=(n, "upper")), True),
}


# an empty side of an interface still gives the non-empty name "|upper"
REFUSALS = [(site, value, phrase) for site in SITES for value, phrase in BAD_NAMES
            if (site, value) != ("interface", "")]


@pytest.mark.parametrize("site, value, phrase", REFUSALS)
def test_a_name_that_does_not_come_back_is_refused_by_its_source(site, value, phrase, tmp_path):
    where, build, interfaces = SITES[site]
    if site == "interface" and phrase.endswith(" bytes"):     # the joined name is 6 bytes longer
        phrase = f"{len(f'{value}|upper'.encode('utf-8'))} bytes"
    path = tmp_path / "m.msh"
    with pytest.raises(ValueError) as err:
        write_msh(build(value), path, interfaces=interfaces)
    message = str(err.value)
    assert message.startswith("write_msh: ")
    assert where in message and phrase in message
    shown = repr(value) if site != "interface" else repr(f"{value}|upper")
    assert message.endswith(f"got {shown}")
    assert not path.exists()                    # nothing is written before the check


@pytest.mark.parametrize("site", SITES)
@pytest.mark.parametrize("value", [1, None, b"name", 2.5])
def test_a_name_that_is_not_text_is_refused_by_its_source(site, value, tmp_path):
    where, build, interfaces = SITES[site]
    with pytest.raises(TypeError) as err:
        write_msh(build(value), tmp_path / "m.msh", interfaces=interfaces)
    message = str(err.value)
    assert message.startswith("write_msh: ") and where in message
    assert type(value).__name__ in message and message.endswith(f"got {value!r}")


def test_a_joined_interface_name_must_fit_in_128_bytes(tmp_path):
    a, b = "a" * 64, "b" * 63                  # 64 + 1 + 63 = 128 bytes: written
    m = TetMesh(BASE.nodes, BASE.tetrahedra, BASE.regions, [a, b], dict(BASE.boundary_faces),
                interfaces={(a, b): next(iter(BASE.interfaces.values()))})
    write_msh(m, tmp_path / "fits.msh", interfaces=True)
    b = "b" * 64                                # 129 bytes: each side alone is fine
    m = TetMesh(BASE.nodes, BASE.tetrahedra, BASE.regions, [a, b], dict(BASE.boundary_faces),
                interfaces={(a, b): next(iter(BASE.interfaces.values()))})
    write_msh(m, tmp_path / "plain.msh")        # interfaces are not written: no joined name
    with pytest.raises(ValueError, match=r"^write_msh: mesh.interfaces\[.*129 bytes"):
        write_msh(m, tmp_path / "joined.msh", interfaces=True)


def test_interface_names_are_checked_only_when_written(tmp_path):
    write_msh(mesh(pair=('a"b', "upper")), tmp_path / "m.msh")


def test_names_from_extrude_are_refused_naming_where_they_came_from(tmp_path):
    d = Domain(size=0.6)
    d.add_region("q", rectangle(0, 0, 1, 1))
    fp = generate(d, box_sides(0, 1, 0, 1))
    bad = "x\ry"
    # extrude keeps such a mesh: it is valid in memory, only the MSH file cannot hold the name
    by_material = extrude(fp, [0.0, 1.0], {"q": [bad]})
    with pytest.raises(ValueError, match=r"^write_msh: mesh.region_names\[0\] \(.*extrude.*material"):
        write_msh(by_material, tmp_path / "m.msh")
    for argument in ("bottom", "top"):
        m = extrude(fp, [0.0, 1.0], **{argument: bad})
        with pytest.raises(ValueError, match=r"^write_msh: a key of mesh.boundary_faces \(.*extrude.*bottom"):
            write_msh(m, tmp_path / "m.msh")


def _names(path):
    gmshio = pytest.importorskip("gmshio")
    m = gmshio.read_msh(path)
    return ({n for (dim, _), n in m.physical_names.items() if dim == 3},
            {n for (dim, _), n in m.physical_names.items() if dim == 2})


def _joined_fits(name):
    return len(f"{name}|upper".encode("utf-8")) <= 128


def _write(name, path):
    """``name`` as region, boundary and, when the joined name fits, interface."""
    return write_msh(mesh(region=name, boundary=name), path, interfaces=_joined_fits(name))


def _expected(name):
    surfaces = {name, "z1", "left", "right", "bottom", "top"}
    return {name, "upper"}, surfaces | ({f"{name}|upper"} if _joined_fits(name) else set())


@pytest.mark.parametrize("name", GOOD_NAMES)
def test_an_accepted_name_comes_back_through_gmshio_and_galerkin(name, tmp_path):
    path = _write(name, tmp_path / "m.msh")
    assert _names(path) == _expected(name)
    galerkin = pytest.importorskip("galerkin")
    g = galerkin.read_msh(path)
    assert g.region_names == [name, "upper"] and name in g.tagged_faces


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


@needs_gmsh
def test_an_accepted_name_comes_back_through_gmsh(tmp_path):
    paths = []
    for k, name in enumerate(GOOD_NAMES):
        src = _write(name, tmp_path / f"a{k}.msh")
        dst = tmp_path / f"b{k}.msh"
        subprocess.run([*_gmsh_command(), str(src), "-save", "-format", "msh41", "-o", str(dst), "-v", "0"],
                       check=True, capture_output=True, timeout=120)
        paths.append((name, dst))
    for name, dst in paths:
        assert _names(dst) == _expected(name), name


@needs_gmsh
@pytest.mark.parametrize("name", ["", "a\x00b", "a" * 129, "a\rb"])
def test_gmsh_changes_the_refused_names(name, tmp_path):
    """The measurement behind the rules, kept so a Gmsh that keeps these names shows up.

    The file is the one write_msh writes for the name "PLACEHOLDER", with the name's
    UTF-8 bytes put in its place."""
    src = write_msh(mesh(region="PLACEHOLDER", boundary="z0", pair=("lower", "upper")), tmp_path / "a.msh")
    raw = src.read_bytes().replace(b'"PLACEHOLDER"', b'"' + name.encode("utf-8") + b'"')
    src.write_bytes(raw)
    dst = tmp_path / "b.msh"
    subprocess.run([*_gmsh_command(), str(src), "-save", "-format", "msh41", "-o", str(dst), "-v", "0"],
                   check=True, capture_output=True, timeout=120)
    try:
        regions, _ = _names(dst)
    except ValueError:                           # a line break splits the $PhysicalNames line
        return
    assert name not in regions


def test_ascii_output_is_unchanged_by_the_utf8_encoding(tmp_path):
    """A mesh with ASCII names gives the same bytes it gave when write_msh wrote ASCII."""
    path = write_msh(BASE, tmp_path / "m.msh", interfaces=True)
    raw = path.read_bytes()
    assert raw.decode("ascii").encode("utf-8") == raw
    assert b' "lower"\n' in raw and b' "lower|upper"\n' in raw


def test_write_msh_writes_lf_line_ends_on_every_os(tmp_path):
    """Text mode would write CRLF on Windows: the bytes are the same on every OS."""
    raw = write_msh(BASE, tmp_path / "m.msh", interfaces=True).read_bytes()
    assert b"\r" not in raw and raw.endswith(b"$EndElements\n")
