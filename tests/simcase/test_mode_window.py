# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.modes2d`` says when its box is small, its mesh coarse, or a mode possibly lost, against the exact modes of a round fibre. The
registered judgement on random guides is in docs/packages/simcase/waveguide_tutorial.md."""
import re

import numpy as np
import pytest

from refsol import fiber
from simcase import Document, run
from simcase.mode_window import deficit, errors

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
    """A slab across the box: the walls that the film touches have no part, and the width between them is not the box's."""
    nodes = np.array([[x, y] for y in np.linspace(-3, 3, 13) for x in (0.0, 0.5)])
    triangles = np.array([t for i in range(0, 24, 2) for t in ((i, i + 1, i + 3), (i, i + 3, i + 2))])
    centre = nodes[triangles].mean(axis=1)[:, 1]
    eps = np.where(np.abs(centre) < 0.5, 4.0, 1.0)
    walls = {side: "pec" for side in ("left", "right", "bottom", "top")}
    field = np.exp(-np.abs(centre))[:, None]
    out = errors(nodes, triangles, np.zeros(len(triangles), dtype=int), eps, 2.0, 1.5, field, walls, "scalar")
    assert set(out["walls"]) == {"bottom", "top"}
    empty = deficit(nodes, triangles, np.ones(len(eps)), 2.0, 1.0, np.sqrt(0.9), walls, "scalar")
    crossed = deficit(nodes, triangles, eps, 2.0, 1.0, np.sqrt(0.9), walls, "scalar")
    assert crossed == pytest.approx(0.1 * 4 / (np.pi / 6) ** 2)
    assert empty == pytest.approx(0.1 * 4 / ((np.pi / 6) ** 2 + (np.pi / 0.5) ** 2))
    magnetic = {**walls, "bottom": "pmc"}
    assert deficit(nodes, triangles, eps, 2.0, 1.0, np.sqrt(0.9), magnetic, "scalar") == pytest.approx(4 * crossed)
    assert deficit(nodes, triangles, eps, 2.0, 1.0, np.sqrt(0.9), dict.fromkeys(walls, "pmc"), "scalar") is None
