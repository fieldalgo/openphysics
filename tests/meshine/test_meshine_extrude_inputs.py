# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""meshine.extrude refuses a wrong argument where it is given, by name.

The rule of galerkin's and gmshio's public numbers: text raises ``TypeError``;
booleans, complex numbers, arrays or scalars of the wrong shape, ``None`` (where it
is not allowed), NaN, infinities and numbers out of range raise ``ValueError``. Every
message starts ``extrude: <argument>``. A footprint, a boundary name or a material
name of the wrong type raises ``TypeError``. The values that were already accepted
still give the same mesh (``test_accepted_numbers_give_the_same_mesh``).
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from meshine import Domain, TriMesh, box_sides, extrude, generate, rectangle


@pytest.fixture(scope="module")
def fp() -> TriMesh:
    d = Domain(size=0.5)
    d.add_region("a", rectangle(0, 0, 1, 1))
    return generate(d, box_sides(0, 1, 0, 1))


# -- z -------------------------------------------------------------------------

@pytest.mark.parametrize("z", [[0, "1"], ("0", 1.0), np.array(["0", "1"]), "01", b"01"])
def test_z_text_is_a_type_error(fp, z):
    with pytest.raises(TypeError, match=r"^extrude: z must hold .*not text; got "):
        extrude(fp, z)


@pytest.mark.parametrize("z", [[False, True], [0, np.True_], np.array([False, True]), [0, 1 + 0j],
                               [0, np.complex128(1)], np.array([0, 1], dtype=complex), [0, None],
                               [0, 10 ** 400], [0, [1]]])
def test_z_level_that_is_not_a_real_number_is_refused(fp, z):
    with pytest.raises(ValueError, match=r"^extrude: z must hold finite real levels given as Python or "
                                         r"NumPy integers or floats; got z\[\d\] = "):
        extrude(fp, z)


@pytest.mark.parametrize("z", [None, 1.0, np.float64(1.0), [[0, 1]], [0], [], [0, math.nan], [0, math.inf],
                               [0, -math.inf], [0, 1, 1], [1, 0], {0, 1}, iter([0, 1])])
def test_z_shape_and_order(fp, z):
    with pytest.raises(ValueError, match=r"^extrude: z must hold at least two finite, strictly increasing "
                                         r"levels .*; got "):
        extrude(fp, z)


# -- size ----------------------------------------------------------------------

@pytest.mark.parametrize("size", ["0.1", b"0.1"])
def test_size_text_is_a_type_error(fp, size):
    with pytest.raises(TypeError, match=r"^extrude: size must be .*not text; got "):
        extrude(fp, [0, 1], size=size)


@pytest.mark.parametrize("size", [True, False, np.True_, 1 + 0j, math.inf, -math.inf, math.nan, 0, 0.0, -1,
                                  np.float64(-0.5), [0.5], np.array(0.5), np.array([0.5]), 10 ** 400])
def test_size_out_of_range_or_not_a_number(fp, size):
    with pytest.raises(ValueError, match=r"^extrude: size must be positive and finite \(0 < size < inf\) "
                                         r"given as a Python or NumPy integer or float; got "):
        extrude(fp, [0, 1], size=size)


def test_size_too_small_to_count_sub_layers(fp):
    with pytest.raises(ValueError, match=r"^extrude: size = 1e-300 splits layer 0 \(thickness 1.0\) into "
                                         r"more sub-layers than can be counted"):
        extrude(fp, [0, 1], size=1e-300)


def test_size_and_divisions_together(fp):
    with pytest.raises(ValueError, match=r"^extrude: give divisions or size, not both"):
        extrude(fp, [0, 1], divisions=2, size=0.5)


# -- divisions -----------------------------------------------------------------

@pytest.mark.parametrize("divisions", ["2", b"2", ["2"]])
def test_divisions_text_is_a_type_error(fp, divisions):
    with pytest.raises(TypeError, match=r"^extrude: divisions must be .*not text; got "):
        extrude(fp, [0, 1], divisions=divisions)


@pytest.mark.parametrize("divisions", [True, np.True_, np.array([True]), [2, True], 2.0, np.float64(2),
                                       np.array(2.0), 2 + 0j, 0, -1, [1, 0], 10 ** 30, [None]])
def test_divisions_that_are_not_positive_integers(fp, divisions):
    z = [0, 1, 2] if np.ndim(divisions) and len(divisions) == 2 else [0, 1]
    with pytest.raises(ValueError, match=r"^extrude: divisions must be positive integers, one or one per "
                                         r"layer; got "):
        extrude(fp, z, divisions=divisions)


@pytest.mark.parametrize("divisions, z", [([2, 3], [0, 1]), ([1, 2, 3], [0, 1, 2]), ([], [0, 1]),
                                          ([[2]], [0, 1])])
def test_divisions_count_per_layer(fp, divisions, z):
    with pytest.raises(ValueError, match=r"^extrude: divisions must be positive integers, one or one per "
                                         rf"layer \({len(z) - 1} layers?\); got "):
        extrude(fp, z, divisions=divisions)


# -- names, materials and the footprint ----------------------------------------

@pytest.mark.parametrize("key", ["bottom", "top", "void"])
@pytest.mark.parametrize("value", [1, 3.0, None, b"z0", True])
def test_boundary_name_must_be_text(fp, key, value):
    with pytest.raises(TypeError, match=rf"^extrude: {key} must be a boundary name \(str\); got "):
        extrude(fp, [0, 1], **{key: value})


def test_clashing_boundary_names_keep_their_message(fp):
    with pytest.raises(ValueError, match=r"^extrude: bottom, top and void must differ .*clash: \['left'\]"):
        extrude(fp, [0, 1], top="left")


@pytest.mark.parametrize("materials", [5, ["x"], "x", ("a", "b"), 1.5])
def test_materials_of_the_wrong_kind(fp, materials):
    with pytest.raises(TypeError, match=r"^extrude: materials must be a mapping .*, a function .* or None; got "):
        extrude(fp, [0, 1], materials)


def test_materials_row_as_text(fp):
    with pytest.raises(TypeError, match=r"^extrude: materials\['a'\] must hold one material name or None "
                                        r"per layer, not text; got 's'"):
        extrude(fp, [0, 1], {"a": "s"})


@pytest.mark.parametrize("row", [None, 5])
def test_materials_row_that_is_not_a_sequence(fp, row):
    with pytest.raises(ValueError, match=r"^extrude: materials\['a'\] must hold one material name or None "
                                         r"per layer \(1 layer\); got "):
        extrude(fp, [0, 1], {"a": row})


def test_materials_row_of_the_wrong_length_keeps_its_message(fp):
    with pytest.raises(ValueError, match=r"^extrude: materials\['a'\] has 2 entries for 1 layers"):
        extrude(fp, [0, 1], {"a": ["s", "t"]})


@pytest.mark.parametrize("name", [1, True, 2.5, b"x"])
def test_material_name_must_be_text_or_none(fp, name):
    with pytest.raises(TypeError, match=r"^extrude: materials\['a'\]\[0\] must be a material name \(str\) "
                                        r"or None; got "):
        extrude(fp, [0, 1], {"a": [name]})
    with pytest.raises(TypeError, match=r"^extrude: materials\('a', 0\) must return a material name \(str\) "
                                        r"or None; got "):
        extrude(fp, [0, 1], lambda region, k: name)


@pytest.mark.parametrize("footprint", [None, "fp", 5, np.zeros((3, 2)), {"nodes": []}])
def test_footprint_must_be_a_trimesh(footprint):
    with pytest.raises(TypeError, match=r"^extrude: footprint must be a meshine.TriMesh .*; got "):
        extrude(footprint, [0, 1])


def test_other_refusals_name_the_function(fp):
    with pytest.raises(ValueError, match=r"^extrude: materials has no entry for footprint regions \['a'\]"):
        extrude(fp, [0, 1], {"b": ["x"]})
    with pytest.raises(ValueError, match=r"^extrude: every cell is void"):
        extrude(fp, [0, 1], {"a": [None]})


def test_materials_for_a_region_the_footprint_lacks_are_refused(fp):
    # the row of a region left out of the Domain, or misspelt next to a correct one, used
    # to vanish without a word, and with it the material it named
    with pytest.raises(ValueError, match=r"^extrude: materials has entries for regions the footprint does "
                                         r"not have: \['pad'\]; the footprint's regions are \['a'\]$"):
        extrude(fp, [0, 1], {"a": ["si"], "pad": ["cu"]})
    with pytest.raises(ValueError, match=r"no entry for footprint regions \['a'\]"):   # missing comes first
        extrude(fp, [0, 1], {"pad": ["cu"]})


# -- what was accepted still is, with the same mesh ----------------------------

def _same(m1, m2):
    assert m1.region_names == m2.region_names
    for x, y in ((m1.nodes, m2.nodes), (m1.tetrahedra, m2.tetrahedra), (m1.regions, m2.regions)):
        assert x.dtype == y.dtype and np.array_equal(x, y)
    assert m1.boundary_faces.keys() == m2.boundary_faces.keys()
    for k in m1.boundary_faces:
        assert np.array_equal(m1.boundary_faces[k], m2.boundary_faces[k])


@pytest.mark.parametrize("kwargs", [
    {"z": (np.float32(0.0), 1, np.int64(2))}, {"z": range(3)}, {"z": np.array([0, 1, 2], dtype=np.int32)},
    {"z": np.array([0.0, 1.0, 2.0], dtype=object)},
    {"z": [0.0, 1.0, 2.0], "size": np.float64(0.5)}, {"z": [0.0, 1.0, 2.0], "size": np.int64(1)},
    {"z": [0.0, 1.0, 2.0], "size": 1}, {"z": [0.0, 1.0, 2.0], "divisions": np.uint8(2)},
    {"z": [0.0, 1.0, 2.0], "divisions": [2]}, {"z": [0.0, 1.0, 2.0], "divisions": (2, 3)},
    {"z": [0.0, 1.0, 2.0], "divisions": np.array([2, 3], dtype=np.int16)},
    {"z": [0.0, 1.0, 2.0], "divisions": np.array(2)},
])
def test_accepted_numbers_give_the_same_mesh(fp, kwargs):
    given = kwargs.pop("z")
    z = [float(x) for x in given]
    plain = {k: (int(v) if np.ndim(v) == 0 and k == "divisions" else
                 [int(x) for x in v] if k == "divisions" else float(v)) for k, v in kwargs.items()}
    _same(extrude(fp, given, **kwargs), extrude(fp, z, **plain))
