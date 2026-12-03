# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Region and boundary names gmshio writes into a .geo script.

A name is written between double quotes as ``Physical Surface("name")``. Gmsh 4.15.2
copies it into the .msh ``$PhysicalNames`` section and ``read_msh`` reads it back. The
builders refuse exactly the names that do not survive that round trip, measured with
Gmsh 4.15.2 (the PyPI wheel):

* a double quote ends the .geo string early, and the rest of the script is misread;
* NUL ends the name inside Gmsh;
* every character ``str.splitlines`` breaks a line at (``\\n``, ``\\r``, ``\\x0b``,
  ``\\x0c``, ``\\x1c``-``\\x1e``, ``\\x85``, U+2028, U+2029) splits the
  ``$PhysicalNames`` line ``read_msh`` reads;
* a lone surrogate cannot be encoded as UTF-8;
* Gmsh keeps only the first 128 bytes of a name, and cuts a multi-byte character in
  two at that edge.

Everything else came back unchanged and is accepted: the empty name, spaces at either
end, backslashes, tabs and the other control characters, and non-ASCII text.

The round-trip checks at the end need a gmsh executable and are skipped without one,
like ``test_generate.py``.
"""

import hashlib

import numpy as np
import pytest

from gmshio import find_gmsh, generate, geo, to_fem2d, to_fem3d

needs_gmsh = pytest.mark.skipif(find_gmsh() is None, reason="gmsh executable not found")

SQUARE = [(0, 0), (1, 0), (1, 1), (0, 1)]

LINE_BREAKS = ["\n", "\r", "\x0b", "\x0c", "\x1c", "\x1d", "\x1e", "\x85", " ", " "]

#: (value, a phrase the message must contain)
BAD_NAMES = ([('a"b', "double quote"), ('"', "double quote"), ("a\x00b", "NUL"),
              ("a\ud800b", "UTF-8"), ("a" * 129, "129 bytes"),
              ("가" * 43, "129 bytes"), ("a" * 10_000, "10000 bytes")]
             + [(f"a{c}b", "line break") for c in LINE_BREAKS])

GOOD_NAMES = ["", " ", " a ", "a b", "a\\b", "a\\", "a\\nb", "a\tb", "a\x01b", "a\x1fb",
              "a\x7fb", "a b", "é", "공동", "\U0001F600", "a,b;c}",
              "$End", "a" * 128, "가" * 42, "\U0001F600" * 32]


def _geo_region(name):
    return geo.Geo().add_region(name, SQUARE).render()


def _geo_boundary(name):
    return geo.Geo().add_region("r", SQUARE).render(name)


def _geo_namer(name):
    return geo.Geo().add_region("r", SQUARE).render(lambda mid: name)


#: every place a caller's name reaches a .geo script: (argument named in the error, writer)
SITES = {
    "Geo.add_region name": ("name", _geo_region),
    "Geo.render str": ("boundary_names", _geo_boundary),
    "Geo.render callable": ("boundary_names", _geo_namer),
    "box_cavity volume_name": ("volume_name",
                               lambda n: geo.box_cavity(1, 1, 1, 0.5, volume_name=n)),
    "box_cavity boundary_name": ("boundary_name",
                                 lambda n: geo.box_cavity(1, 1, 1, 0.5, boundary_name=n)),
    "circular_fiber core_name": ("core_name",
                                 lambda n: geo.circular_fiber(1, 3, 0.5, core_name=n)),
    "circular_fiber clad_name": ("clad_name",
                                 lambda n: geo.circular_fiber(1, 3, 0.5, clad_name=n)),
    "circular_fiber boundary_name": ("boundary_name",
                                     lambda n: geo.circular_fiber(1, 3, 0.5, boundary_name=n)),
}


@pytest.mark.parametrize("site", SITES)
@pytest.mark.parametrize("value, phrase", BAD_NAMES, ids=[ascii(v)[:24] for v, _ in BAD_NAMES])
def test_a_name_that_does_not_survive_gmsh_is_refused(site, value, phrase):
    argument, write = SITES[site]
    with pytest.raises(ValueError) as info:
        write(value)
    message = str(info.value)
    assert argument in message and phrase in message
    assert repr(value)[:60] in message


@pytest.mark.parametrize("site", SITES)
@pytest.mark.parametrize("value", [5, 1.5, None, b"core", ["core"], np.int64(3)],
                         ids=["int", "float", "None", "bytes", "list", "np.int64"])
def test_a_name_that_is_not_a_str_raises_type_error(site, value):
    argument, write = SITES[site]
    with pytest.raises(TypeError) as info:
        write(value)
    assert argument in str(info.value) and repr(value) in str(info.value)


@pytest.mark.parametrize("site", SITES)
@pytest.mark.parametrize("value", GOOD_NAMES, ids=[ascii(v)[:24] for v in GOOD_NAMES])
def test_a_name_that_survives_gmsh_is_written_as_given(site, value):
    text = SITES[site][1](value)
    assert f'("{value}")' in text


@pytest.mark.parametrize("value", [None, 5, b"outer", ("outer",)])
def test_render_refuses_boundary_names_that_is_neither_str_nor_callable(value):
    g = geo.Geo().add_region("r", SQUARE)
    with pytest.raises(TypeError, match="boundary_names") as info:
        g.render(value)
    assert repr(value) in str(info.value)


def test_add_region_refuses_a_bad_name_before_render():
    """Before the fix ``add_region(5, ...)`` was kept and ``render(None)`` then failed with
    a bare ``'NoneType' object is not callable``."""
    g = geo.Geo()
    with pytest.raises(TypeError, match=r"Geo\.add_region: name .* got 5"):
        g.add_region(5, SQUARE)
    with pytest.raises(ValueError, match="double quote"):
        g.add_region('x"y', SQUARE)
    assert g._regions == []


def test_a_bad_name_from_the_boundary_namer_names_the_edge():
    g = geo.Geo().add_region("r", SQUARE)
    with pytest.raises(ValueError) as info:
        g.render(lambda mid: "p\nq" if mid == (0.5, 0.0) else "ok")
    message = str(info.value)
    assert "boundary_names" in message and "(0.5, 0.0)" in message and "'p\\nq'" in message
    with pytest.raises(TypeError) as info:
        g.render(lambda mid: None if mid[0] == 1.0 else "ok")
    assert "boundary_names" in str(info.value) and "(1.0, 0.5)" in str(info.value)


def test_box_cavity_reported_case_is_refused():
    with pytest.raises(ValueError, match="volume_name"):
        geo.box_cavity(1, 1, 1, .1, volume_name='a"b', boundary_name="p\nq")
    with pytest.raises(ValueError, match="boundary_name"):
        geo.box_cavity(1, 1, 1, .1, boundary_name="p\nq")


def test_circular_fiber_refuses_one_name_for_core_and_cladding():
    """Measured: Gmsh 4.15.2 reports "Physical surface 1 already exists" on the second
    ``Physical Surface("x")``, still exits 0, and the cladding has no physical group."""
    with pytest.raises(ValueError, match="core_name and clad_name") as info:
        geo.circular_fiber(1, 3, 0.5, core_name="x", clad_name="x")
    assert "'x'" in str(info.value)
    # a region and a boundary may share a name: they are in different dimensions
    assert 'Physical Curve("x")' in geo.circular_fiber(1, 3, 0.5, core_name="x",
                                                        boundary_name="x")


def test_default_names_give_the_same_bytes():
    """Hashes of the scripts written before names were checked (main 36abb03)."""
    two = geo.Geo().add_region("a", SQUARE).add_region("b", [(1, 0), (2, 0), (2, 1), (1, 1)])
    one = geo.Geo().add_region("a", SQUARE)
    scripts = {
        "geo_outer": two.render(),
        "geo_sides": one.render(geo.box_sides(0, 1, 0, 1)),
        "box_cavity": geo.box_cavity(1, 1, 1, .1),
        "rib_waveguide": geo.rib_waveguide(),
        "circular_fiber": geo.circular_fiber(1.0, 5.0, 0.1),
        "circular_fiber_named": geo.circular_fiber(1.0, 5.0, 0.1, 0.3, core_name="c",
                                                   clad_name="k", boundary_name="b"),
    }
    digests = {k: hashlib.sha256(v.encode("utf-8")).hexdigest()[:16] for k, v in scripts.items()}
    assert digests == EXPECTED_DIGESTS


EXPECTED_DIGESTS = {
    "geo_outer": "7f68662d2eab10f3",
    "geo_sides": "2b1e14bac6367c97",
    "box_cavity": "62a9122bbd4644a5",
    "rib_waveguide": "70f0d9c5464e0427",
    "circular_fiber": "08cd79c668413b2b",
    "circular_fiber_named": "a4a83e15e57034cc",
}


# -- the round trip, with Gmsh -----------------------------------------------------------

ROUND_TRIP = ["", " a ", "a\\b", "a\tb", "a\x01b", "공동", "\U0001F600",
              "a" * 128, "가" * 42]


@needs_gmsh
@pytest.mark.parametrize("value", ROUND_TRIP, ids=[ascii(v)[:24] for v in ROUND_TRIP])
def test_an_accepted_name_comes_back_from_gmsh_unchanged_2d(value):
    script = geo.Geo().add_region(value, SQUARE).render(lambda mid: value)
    fem = to_fem2d(generate(script, dim=2, clmax=0.5, verbosity=0))
    assert fem.region_names == [value]
    assert list(fem.boundary_edges) == [value]


@needs_gmsh
@pytest.mark.parametrize("value", ROUND_TRIP, ids=[ascii(v)[:24] for v in ROUND_TRIP])
def test_an_accepted_name_comes_back_from_gmsh_unchanged_3d(value):
    script = geo.box_cavity(1, 1, 1, 0.5, volume_name=value, boundary_name=value)
    fem = to_fem3d(generate(script, dim=3, verbosity=0))
    assert fem.region_names == [value]
    assert list(fem.boundary_faces) == [value]
