# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.modes2d`` says when its box is small, its mesh coarse, or a mode possibly lost, against the exact modes of a round fibre. The
registered judgement on random guides is in docs/packages/simcase/waveguide_tutorial.md."""
import json
import re
from pathlib import Path

import numpy as np
import pytest

from refsol import fiber
from simcase import Document, run
from simcase.mode_window import WALLS, _beside, _film_beta2, deficit, errors

WINDOW, MESH = "W-MODE-WINDOW", "W-WAVELENGTH-MESH"
CORE, CLADDING, RADIUS = 1.46, 1.44, 3.0                                                    # um


def guide(half, element=0.8, wavelength=3.0, count=1, formulation="scalar", around=None, **entry):
    edge = {side: "pec" for side in ("left", "right", "top", "bottom")}
    physics = {"type": "em.modes2d", "formulation": formulation, "vacuum_wavelength": f"{wavelength} um", "mode_count": count,
               "boundary": edge, **entry}
    if formulation == "vector":
        physics["effective_index_threshold"] = CLADDING
    return {"openphysics": "0.3", "name": "fibre", "geometry": {
                "length_unit": "um", "depth": None, "domain": {"xmin": -half, "xmax": half, "ymin": -half, "ymax": half},
                "background": {"material": "clad"},
                "shapes": [{"name": "core", "type": "circle", "cx": 0, "cy": 0, "r": RADIUS, "material": "core",
                            "element_size": f"{element} um"}]},
            "materials": {"core": {"refractive_index": CORE}, "clad": {"refractive_index": CLADDING}},
            "physics": {"em1": physics}, "mesh": {"element_size": f"{around or 1.5 * element} um"}, "study": {"type": "single"}}


def solved(data):
    result = run(Document.from_dict(data), verbose=False)
    return result, {d.code: d for d in result.doc.diagnostics if d.code in (WINDOW, MESH)}


def off(result, wavelength, mode=0, formulation="scalar"):
    given = dict(radius=RADIUS * 1e-6, refractive_index=(CORE, CLADDING), vacuum_wavelength=wavelength * 1e-6)
    exact = fiber.lp_modes(**given) if formulation == "scalar" else fiber.vector_modes(**given)
    exact = sorted((m.effective_index for m in exact), reverse=True)[0]
    return abs(np.real(result.effective_index[0, mode]) ** 2 - exact ** 2) / (CORE ** 2 - CLADDING ** 2)


@pytest.mark.parametrize("formulation, half", [("scalar", 7.0), ("vector", 5.0)])
def test_a_small_box_is_reported_and_the_walls_moved_as_told_mend_it(formulation, half):
    result, found = solved(guide(half, formulation=formulation))
    assert off(result, 3.0, formulation=formulation) > 0.05 and set(found) == {WINDOW}
    moves = dict(re.findall(r"(left|right|bottom|top) by ([\d.e+-]+) m", found[WINDOW].message))
    assert set(moves) == {"left", "right", "bottom", "top"}
    result, found = solved(guide(half + 1e6 * float(moves["left"]), formulation=formulation))
    assert not found and off(result, 3.0, formulation=formulation) < 0.05


def test_a_coarse_mesh_is_reported_and_the_size_told_mends_it():
    result, found = solved(guide(9.0, element=3.0, wavelength=1.0, count=3))
    assert set(found) == {MESH} and "region 'core'" in found[MESH].message
    size = 1e6 * float(re.search(r"try ([\d.e+-]+) m or less", found[MESH].message)[1])
    assert not solved(guide(9.0, element=size, wavelength=1.0, count=3))[1]


def test_a_mode_that_the_walls_push_below_the_cladding_is_told():
    """V = 1.2: HE11 is guided, and in a box of 1.7 radii its index lies below the cladding's. It is guided in a larger one."""
    wavelength = 2 * np.pi * RADIUS * np.sqrt(CORE ** 2 - CLADDING ** 2) / 1.2
    with pytest.raises(ValueError, match="the walls push it down, and in a larger box it may be guided"):
        solved(guide(5.0, wavelength=wavelength, formulation="vector"))
    assert np.real(solved(guide(16.0, wavelength=wavelength, formulation="vector", element=1.0))[0].effective_index[0, 0]) > CLADDING
    result, found = solved(guide(5.0, wavelength=wavelength, count=2))                       # a scalar run returns it with the others
    assert np.real(result.effective_index[0, 0]) < CLADDING
    assert "0 of 2 modes are guided" in found[WINDOW].message and found[WINDOW].path == "physics.em1.mode_count"


def test_a_warning_is_accepted_and_stays_with_its_run():
    data = guide(7.0, accept={WINDOW: "a first look"})
    doc = Document.from_dict(data)
    result = run(doc, verbose=False)
    assert [d.acknowledged for d in result.doc.diagnostics if d.code == WINDOW] == ["a first look"]
    assert not [d for d in doc.diagnostics if d.code == WINDOW]


def test_a_plane_of_symmetry_is_no_wall_of_the_box():
    """A slab across the box: magnetic walls that the film touches have no part, and for a vector mode the width between
    such walls is not the box's. A scalar mode is zero at an electric wall, film or not."""
    nodes = np.array([[x, y] for y in np.linspace(-3, 3, 13) for x in (0.0, 0.5)])
    triangles = np.array([t for i in range(0, 24, 2) for t in ((i, i + 1, i + 3), (i, i + 3, i + 2))])
    centre = nodes[triangles].mean(axis=1)[:, 1]
    eps = np.where(np.abs(centre) < 0.5, 4.0, 1.0)
    walls = {side: "pec" for side in ("left", "right", "bottom", "top")}
    field = np.exp(-np.abs(centre))[:, None]
    planes = {**walls, "left": "pmc", "right": "pmc"}
    out = errors(nodes, triangles, np.zeros(len(triangles), dtype=int), eps, 2.0, 1.5, field, planes, "scalar")
    assert set(out["walls"]) == {"bottom", "top"}
    empty = deficit(nodes, triangles, np.ones(len(eps)), 2.0, 1.0, np.sqrt(0.9), walls, "scalar")
    assert deficit(nodes, triangles, eps, 2.0, 1.0, np.sqrt(0.9), walls, "scalar") == pytest.approx(empty)
    crossed = deficit(nodes, triangles, eps, 2.0, 1.0, np.sqrt(0.9), walls, "vector")
    assert crossed == pytest.approx(0.1 * 4 / (np.pi / 6) ** 2)
    assert empty == pytest.approx(0.1 * 4 / ((np.pi / 6) ** 2 + (np.pi / 0.5) ** 2))
    assert deficit(nodes, triangles, eps, 2.0, 1.0, np.sqrt(0.9), planes, "scalar") == pytest.approx(crossed)
    magnetic = {**planes, "bottom": "pmc"}
    assert deficit(nodes, triangles, eps, 2.0, 1.0, np.sqrt(0.9), magnetic, "scalar") == pytest.approx(4 * crossed)
    assert deficit(nodes, triangles, eps, 2.0, 1.0, np.sqrt(0.9), dict.fromkeys(walls, "pmc"), "scalar") is None


RIB, SUBSTRATE = 3.44, 3.40


def rib(half, *, cut=None, plain=False, film=0.5, **boundary):
    """A low rib in side walls at -half and half; with ``cut`` a wall of that kind goes through its middle. ``plain``: a film alone."""
    def rect(name, x, y, w, h, material, element):
        return {"name": name, "type": "rect", "x": x, "y": y, "w": w, "h": h, "material": material, "element_size": f"{element} um"}
    left = 0.0 if cut else -half
    edge = {**dict.fromkeys(("left", "right", "top", "bottom"), "pec"), **({"left": cut} if cut else {}), **boundary}
    return {"openphysics": "0.3", "name": "rib", "geometry": {
                "length_unit": "um", "depth": None, "domain": {"xmin": left, "xmax": half, "ymin": -5.0, "ymax": 2.0},
                "background": {"material": "physmat:vacuum"},
                "shapes": [rect("substrate", left - 1, -6.0, half - left + 2, 6.0, "substrate", 0.3),
                           rect("slab", left - 1, 0.0, half - left + 2, film, "film", 0.1),
                           *([] if plain else [rect("rib", -1.0, 0.0, 2.0, 0.8, "film", 0.1)])]},
            "materials": {"film": {"refractive_index": RIB}, "substrate": {"refractive_index": SUBSTRATE}},
            "physics": {"em1": {"type": "em.modes2d", "formulation": "scalar", "vacuum_wavelength": "1.15 um", "mode_count": 1,
                                "boundary": edge}},
            "mesh": {"element_size": "0.3 um"}, "study": {"type": "single"}}


def test_the_side_walls_of_a_rib_are_walls_although_its_slab_goes_through_them():
    far, found = solved(rib(9.0))
    assert not found
    near, found = solved(rib(1.3))
    n = [float(np.real(r.effective_index[0, 0])) for r in (near, far)]
    assert (n[1] ** 2 - n[0] ** 2) / (RIB ** 2 - SUBSTRATE ** 2) > 0.05
    assert found[WINDOW].path == "geometry" and "left by" in found[WINDOW].message and "right by" in found[WINDOW].message


@pytest.mark.parametrize("cut, half, film", [("pmc", 1.3, 0.5), ("pec", 3.0, 0.7)])
def test_the_plane_that_cuts_a_rib_in_half_is_not_named(cut, half, film):
    """The first mode is even, so a magnetic wall holds it. In an electric one the modes are odd, and the first is one of the slab."""
    assert not solved(rib(9.0, cut="pmc"))[1]
    found = solved(rib(half, cut=cut, film=film))[1]
    assert "right by" in found[WINDOW].message and "left by" not in found[WINDOW].message


def test_a_film_between_planes_of_symmetry_has_no_side_walls():
    assert not solved(rib(1.0, plain=True, film=1.0, left="pmc", right="pmc"))[1]


@pytest.mark.parametrize("along", [True, False])
def test_the_layers_along_a_wall_give_the_index_of_their_own_mode(along):
    """Against the exact TE and TM modes of a slab in one cladding."""
    from scipy.optimize import brentq
    core, clad, half, k = 2.0, 1.5, 0.3, 5.0
    y = np.linspace(-3, 3, 121)
    nodes = np.array([[x, v] for v in y for x in (0.0, 0.05)])
    triangles = np.array([t for i in range(0, 240, 2) for t in ((i, i + 1, i + 3), (i, i + 3, i + 2))])
    corner = nodes[triangles]
    eps = np.where(np.abs(corner.mean(axis=1)[:, 1]) < half, core ** 2, clad ** 2)
    _at, beside, on = _beside(corner, *WALLS["left"])
    ratio = 1.0 if along else (core / clad) ** 2

    def even(n):
        inside, outside = k * np.sqrt(core ** 2 - n * n), k * np.sqrt(n * n - clad ** 2)
        return inside * np.sin(inside * half) - ratio * outside * np.cos(inside * half)
    exact = brentq(even, clad + 1e-9, core - 1e-9)
    for ends in ((True, True), (False, True), (False, False)):
        assert np.sqrt(_film_beta2(corner, eps, k, 0, on, beside, ends, along)) / k == pytest.approx(exact, abs=1e-4)


def test_a_rib_mode_pressed_below_the_substrate_is_told():
    """The film goes through the side walls and not through the bottom one, which gives the index that a guided mode lies above."""
    far = solved(rib(9.0, film=0.3))[0]
    assert float(np.real(far.effective_index[0, 0])) > SUBSTRATE
    near, found = solved(rib(1.1, film=0.3))
    assert float(np.real(near.effective_index[0, 0])) < SUBSTRATE
    assert found[WINDOW].path == "physics.em1.mode_count" and "larger" in found[WINDOW].message


def test_noise_in_a_component_that_the_mode_hardly_has_is_no_tail():
    """The second mode of this strip on a slab runs along the slab, polarized across the side walls. Its component along them is 0.2 % of its
    strength there, and was taken for a tail that shifts b by 0.04; a box twice as wide shifts it by 0.0015."""
    path = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "geometry_v1_imprint_rib.json"
    result, found = solved(json.loads(path.read_text(encoding="utf-8")))
    assert result.effective_index.shape == (1, 2) and not found
