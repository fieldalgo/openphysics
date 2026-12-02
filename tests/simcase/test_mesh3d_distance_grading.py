# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The distance grading of a ``3d`` component: ``mesh.controls`` ``near``, ``far`` and
``refinement_distance`` on a region selection (stage 5; meshloom route).

``{"select": <region expression>, "near": h0, "far": h1, "refinement_distance": d}`` gives the size
h0 on the selection, growing linearly with the distance from it to h1 at d and beyond, as in 2D. It
reaches meshloom as ``h_field``, which caps every region's own size pointwise; several gradings
combine by minimum.

Pre-registered (decided 2026-11-29, before the implementation):

- C1, the size: the hand-off's ``h_field`` equals near + (far - near) min(d / distance, 1) at points
  whose distance d to the selection is known by hand: inside it (0), beside a face, off an edge and
  off a corner (Euclidean), beyond the distance, in a hole of the selected cell, and with two
  gradings the smaller of the two. Tolerance 1e-12 relative (doubles of exact lengths).
- C2, the refusals, by name with their path and code: the three keys not together (the words of the
  2D rule, ``resolve.py``: "a distance grading needs near, far and refinement_distance together, got
  [...]"); a length that is not positive (the quantity registry's words); a boundary selection; a selected cell with a sloped side;
  a component with a sampled surface (builder and general routes). ``z_divisions`` stays refused.
- D5, no grading: the hand-off has no field and meshloom is called without ``h_field``, so every
  mesh built before is built by the same call (the digests in the repository's 3D tests hold them:
  ``test_geometry_engine3d*.py``, ``test_thermal_steady3d*.py``, ``test_thermal_transient3d.py``,
  ``test_joule_steady3d.py``, ``test_mesh3d_thin_layer.py`` and the Studio 3D tests), and the
  estimate keeps its value bit for bit (checked here on documents with one size, with sizes per
  region and with a thin layer, against the sum the engine computed before).
- D5, determinism: a document with a grading gives the same SHA-256 of nodes, tetrahedra and
  regions in two fresh processes and in this one (the mesher samples the field on an octree).
"""
import hashlib
import json
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import build_mesh3d, estimate_mesh3d  # noqa: E402
from simcase import geometry_engine3d as engine  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402

MM = 1e-3


def doc(features, *, controls=None, size="2 mm", domain=(0, 10, 0, 10, 0, 10), background="air"):
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    comp = {"dimension": "3d", "length_unit": "mm", "domain": dict(zip(keys, domain)),
            "background": {"material": background}, "features": features}
    mesh = {"element_size": size}
    if controls is not None:
        mesh["controls"] = controls
    return {"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": comp}}, "mesh": mesh}


def box(name, x0, x1, y0, y1, z0, z1, material="Cu", **kw):
    return {"name": name, "type": "box", "xmin": x0, "xmax": x1, "ymin": y0, "ymax": y1, "zmin": z0, "zmax": z1,
            "material": material, **kw}


def grading(select, near, far, distance):
    return {"select": select, "near": f"{near} mm", "far": f"{far} mm", "refinement_distance": f"{distance} mm"}


CORE = box("core", 4, 6, 4, 6, 4, 6)
GRADED = doc([CORE], controls=[grading({"feature": "core"}, 0.5, 2, 4)])


def field_of(document):
    return engine._prepare(document)[2].h_field


def expected(near, far, distance, d):
    return (near + (far - near) * min(d / distance, 1.0)) * MM


# ----------------------------------------------------------------------------- C1


def test_c1_size_is_near_on_the_selection_and_linear_in_the_euclidean_distance():
    field = field_of(GRADED)
    cases = [((5, 5, 5), 0.0),                       # inside
             ((4, 4, 4), 0.0),                       # a corner of the selection
             ((7, 5, 5), 1.0),                       # beside a face
             ((7, 7, 5), 2.0 ** 0.5),                # off an edge
             ((7, 7, 7), 3.0 ** 0.5),                # off a corner
             ((3, 5, 2), 5.0 ** 0.5),
             ((0, 5, 5), 4.0),                       # at the distance
             ((0, 0, 0), 48.0 ** 0.5)]               # beyond it
    points = np.array([p for p, _ in cases], dtype=float) * MM
    got = field(points)
    want = np.array([expected(0.5, 2, 4, d) for _, d in cases])
    assert got.shape == (len(cases),)
    assert np.abs(got - want).max() <= 1e-12 * want.max(), (got, want)
    assert got[0] == 0.5 * MM and got[-1] == 2 * MM


def test_c1_two_gradings_combine_by_minimum():
    other = box("pin", 8, 9, 8, 9, 0, 10)
    d = doc([CORE, other], controls=[grading({"feature": "core"}, 0.5, 2, 4), grading("pin", 0.25, 3, 2)])
    field = field_of(d)
    points = np.array([(5, 5, 5), (8.5, 8.5, 5), (7, 7, 5), (7.5, 8.5, 5), (1, 1, 9)], dtype=float) * MM
    core_d = [0.0, (2 * 2.5 ** 2) ** 0.5, 2.0 ** 0.5, (1.5 ** 2 + 2.5 ** 2) ** 0.5, (2 * 3 ** 2 + 3 ** 2) ** 0.5]
    pin_d = [(2 * 2 ** 2) ** 0.5, 0.0, 2.0 ** 0.5, 0.5, (2 * 7 ** 2) ** 0.5]
    # the pin's ramp asks for a slope of 2.75 / 2 > 1; the mesher is handed a slope of 1, a distance of 2.75
    # (mesh3d_grading.handed; the core's slope, 0.375, is handed over as written)
    want = np.array([min(expected(0.5, 2, 4, a), expected(0.25, 3, 2.75, b)) for a, b in zip(core_d, pin_d)])
    assert np.abs(field(points) - want).max() <= 1e-12 * want.max()
    from_pin = np.isclose(field(points), [expected(0.25, 3, 2.75, b) for b in pin_d], rtol=1e-12, atol=0)
    assert from_pin.tolist() == [False, True, False, True, False]          # each grading is the smaller somewhere


def test_c1_distance_to_a_slab_layer_with_a_box_cut_out_of_it():
    layers = [{"name": n, "thickness": t, "material": m} for n, t, m in (("low", 4, "Si"), ("mid", 2, "SiO2"),
                                                                         ("up", 4, "Si2"))]
    d = doc([{"name": "stack", "type": "layers", "z0": 0, "layers": layers}, CORE],
            controls=[grading("SiO2", 0.5, 2, 4)], background=None)
    field = field_of(d)
    points = np.array([(1, 1, 5), (5, 5, 5), (5, 4.5, 5), (5, 5, 7), (2, 2, 1)], dtype=float) * MM
    # (5, 5, 7) lies over the box: the nearest oxide is beside the box's top edge, not below the point
    want = np.array([expected(0.5, 2, 4, x) for x in (0.0, 1.0, 0.5, 2.0 ** 0.5, 3.0)])
    assert np.abs(field(points) - want).max() <= 1e-12 * want.max()


def test_a_grading_refines_the_mesh_near_the_selection():
    plain = build_mesh3d(doc([CORE])).mesh
    graded = build_mesh3d(GRADED).mesh
    assert len(graded.tets) > 2 * len(plain.tets)
    nodes, tets = np.asarray(graded.nodes), np.asarray(graded.tets)
    corners = nodes[tets]
    longest = np.linalg.norm(corners[:, :, None, :] - corners[:, None, :, :], axis=3).max(axis=(1, 2))
    centre = corners.mean(axis=1)
    inside = np.all(np.abs(centre - 5 * MM) < 1 * MM, axis=1)
    far = np.linalg.norm(centre - 5 * MM, axis=1) > 6.5 * MM
    assert inside.any() and far.any()
    assert np.median(longest[inside]) < 0.5 * np.median(longest[far])


def test_a_named_region_selection_and_a_region_name_select_the_same_cells():
    named = doc([CORE], controls=[grading("near_core", 0.5, 2, 4)])
    named["geometry"]["components"]["c"]["selections"] = {"near_core": {"region": {"feature": "core"}}}
    points = np.array([(5, 5, 5), (7, 7, 7), (0, 0, 0)], dtype=float) * MM
    want = field_of(GRADED)(points)
    assert np.array_equal(field_of(named)(points), want)
    assert np.array_equal(field_of(doc([CORE], controls=[grading("core", 0.5, 2, 4)]))(points), want)


# ----------------------------------------------------------------------------- C2


def refused(document, message, path, code="E-CONTRACT"):
    for call in (build_mesh3d, estimate_mesh3d):
        with pytest.raises(GeometryError) as err:
            call(document)
        assert str(err.value) == message, str(err.value)
        assert (err.value.path, err.value.code) == (path, code)


@pytest.mark.parametrize("drop", ["near", "far", "refinement_distance"])
def test_c2_the_three_keys_come_together(drop):
    entry = grading({"feature": "core"}, 0.5, 2, 4)
    del entry[drop]
    refused(doc([CORE], controls=[entry]),
            "mesh.controls[0]: a distance grading needs near, far and refinement_distance together, "
            f"got {sorted(set(entry) - {'select'})}", "mesh.controls[0]")


def test_c2_a_grading_and_a_size_in_one_entry():
    entry = dict(grading({"feature": "core"}, 0.5, 2, 4), element_size="1 mm")
    refused(doc([CORE], controls=[entry]),
            "mesh.controls[0]: a distance grading needs near, far and refinement_distance together, "
            "got ['element_size', 'far', 'near', 'refinement_distance']", "mesh.controls[0]")


@pytest.mark.parametrize("key", ["near", "far", "refinement_distance"])
def test_c2_lengths_are_positive(key):
    entry = grading({"feature": "core"}, 0.5, 2, 4)
    entry[key] = "0 mm"
    quantity = "refinement_distance" if key == "refinement_distance" else "element_size"
    refused(doc([CORE], controls=[entry]), f'mesh.controls[0].{key}: "0 mm" is 0 m; {quantity} must be > 0 m.',
            f"mesh.controls[0].{key}", "E-DOMAIN")


def test_c2_a_boundary_selection():
    refused(doc([CORE], controls=[grading("core.x0", 0.5, 2, 4)]),
            "mesh.controls[0]: a distance grading on a boundary selection is not taken yet for 3d components; "
            "select a region", "mesh.controls[0]")


def test_c2_a_selected_cell_with_a_sloped_side():
    wedge = {"name": "wedge", "type": "extrude", "zmin": 2, "zmax": 4, "material": "Cu",
             "profile": {"type": "trapezoid", "cx": 5, "y": 3, "w": 4, "w_top": 2, "h": 3}}
    refused(doc([wedge], controls=[grading({"feature": "wedge"}, 0.5, 2, 4)]),
            "mesh.controls[0]: a distance grading measures the distance to cells with axis-aligned sides; the "
            "selection holds 'wedge', which has a sloped side", "mesh.controls[0]")
    # the background beside the wedge has the same sloped side
    with pytest.raises(GeometryError, match="which has a sloped side"):
        build_mesh3d(doc([wedge], controls=[grading("background", 0.5, 2, 4)]))
    # a box elsewhere in the same component is taken
    apart = doc([wedge, box("pin", 8, 9, 8, 9, 6, 8)], controls=[grading("pin", 0.5, 2, 4)])
    assert field_of(apart)(np.array([[8.5, 8.5, 7.0]]) * MM)[0] == 0.5 * MM


def test_c2_a_rect_extrude_is_taken():
    pad = {"name": "pad", "type": "extrude", "zmin": 4, "zmax": 6, "material": "Cu",
           "profile": {"type": "rect", "x": 4, "y": 4, "w": 2, "h": 2}}
    points = np.array([(5, 5, 5), (7, 7, 7), (0, 0, 0)], dtype=float) * MM
    assert np.array_equal(field_of(doc([pad], controls=[grading("pad", 0.5, 2, 4)]))(points), field_of(GRADED)(points))


@pytest.mark.parametrize("zmax, route", [(10, "builder"), (6, "general")])
def test_c2_a_component_with_a_sampled_surface(zmax, route):
    via = {"name": "via", "type": "cylinder", "cx": 5, "cy": 5, "r": 1.5, "zmin": 0, "zmax": zmax, "material": "Cu"}
    refused(doc([via], controls=[grading("via", 0.5, 2, 4)], background="FR4"),
            "mesh.controls[0]: a distance grading (near, far, refinement_distance) is not taken yet for a 3d "
            "component with a sampled surface", "mesh.controls[0]", "E-3D-COMBINATION")


def test_c2_z_divisions_stays_refused():
    with pytest.raises(GeometryError) as err:
        build_mesh3d(doc([CORE], controls=[{"select": "core", "z_divisions": 3}]))
    assert str(err.value) == "mesh.controls[0].z_divisions: not taken for 3d components yet; use element_size"


# ----------------------------------------------------------------------------- D5


def old_estimate(document):
    """6.3 (sum V_r / h_r^3 + the thin-layer term): the engine's estimate without gradings where no
    two regions of different sizes meet."""
    data = document
    model = engine.parse(data)
    comp = engine._pick(model, None)
    opts = engine._mesh_options(data, comp)
    assert opts["gradings"] == []
    cx = engine._evaluate(comp, through_meshloom=False)
    size_of = {c.index: c.mesh_size if c.mesh_size is not None else opts["size"] for c in cx.cells}
    for ctl in opts["controls"]:
        for ci in cx.select(ctl["select"])[1]:
            size_of[ci] = ctl["size"]
    region_h, volume = {}, {}
    for c in cx.cells:
        if not c.void:
            region_h[c.region] = min(region_h.get(c.region, size_of[c.index]), size_of[c.index])
            volume[c.region] = volume.get(c.region, 0) + c.volume
    return engine.TETRAHEDRA_PER_VOLUME * (sum(float(Fraction(volume[r], region_h[r] ** 3)) for r in volume)
                                           + engine._thin_excess(cx, region_h))


#: "sizes per region" by hand, in mm: a 2 mm cube at 0.7 mm (volume 8) in a 10 mm cube at 1.5 mm
#: (volume 992). Its six faces (area 6 x 4 = 24) and twelve edges (length 12 x 2 = 24) are an
#: interface between the two sizes, where the estimate adds its transition terms:
#: 6.3 [V_f / h_f^3 + V_c / h_c^3] + 6.3 [1.54 A (1 / h_f^2 - 1 / h_c^2) + 6.7 L (1 / h_f - 1 / h_c)]
SIZES_PER_REGION_ESTIMATE = (6.3 * (8 / 0.7 ** 3 + 992 / 1.5 ** 3)
                             + 6.3 * (1.54 * 24 * (1 / 0.49 - 1 / 2.25) + 6.7 * 24 * (1 / 0.7 - 1 / 1.5)))

NO_GRADING = {
    "one size": doc([CORE]),
    "sizes per region": doc([dict(CORE, element_size="0.7 mm")], controls=[{"select": "background",
                                                                           "element_size": "1.5 mm"}]),
    "a thin layer": doc([box("sheet", 0, 10, 0, 10, 4, 4.3), box("pin", 2, 3, 2, 3, 0, 10)], size="1.5 mm"),
}


@pytest.mark.parametrize("name", list(NO_GRADING))
def test_d5_without_a_grading_the_call_and_the_estimate_are_the_same(name, monkeypatch):
    document = NO_GRADING[name]
    cx, comp, handoff, _info = engine._prepare(document)
    assert handoff.h_field is None
    # bit for bit the engine's own estimate of the sizes, which the grading code does not touch
    assert handoff.estimate == engine._sizes(cx, comp, engine._mesh_options(document, comp))[1]
    if name == "sizes per region":
        # and the number itself, derived by hand, so that the check does not rest on the engine alone
        assert handoff.estimate == pytest.approx(SIZES_PER_REGION_ESTIMATE, rel=1e-12, abs=0)
        assert SIZES_PER_REGION_ESTIMATE == pytest.approx(3142.224108843537, rel=1e-12, abs=0)
    if name != "sizes per region":
        # and, where no two regions of different sizes meet, the closed form of that estimate (the
        # engine adds a transition term at such an interface, which this form does not hold)
        assert handoff.estimate == old_estimate(document)
    calls = []
    real = meshloom.generate3d

    def spy(*args, **kwargs):
        calls.append(sorted(kwargs))
        return real(*args, **kwargs)
    monkeypatch.setattr(meshloom, "generate3d", spy)
    build_mesh3d(document)
    assert calls == [["facet_tags", "h", "max_points", "region_points"]]


def test_d5_with_a_grading_the_field_is_handed_over(monkeypatch):
    calls = []
    real = meshloom.generate3d

    def spy(*args, **kwargs):
        calls.append(kwargs)
        return real(*args, **kwargs)
    monkeypatch.setattr(meshloom, "generate3d", spy)
    build_mesh3d(GRADED)
    assert sorted(calls[0]) == ["facet_tags", "h", "h_field", "max_points", "region_points"]
    assert calls[0]["h"] == 2 * MM and callable(calls[0]["h_field"])


def digest(document) -> str:
    mesh = build_mesh3d(document).mesh
    sha = hashlib.sha256()
    for array, kind in ((mesh.nodes, "<f8"), (mesh.tets, "<i8"), (mesh.regions, "<i8")):
        sha.update(np.ascontiguousarray(np.asarray(array), dtype=kind).tobytes())
    return sha.hexdigest()


DETERMINISM = doc([CORE, box("pin", 8, 9, 8, 9, 0, 10, element_size="1 mm")],
                  controls=[grading({"feature": "core"}, 0.4, 2, 4), grading("pin", 0.5, 3, 2)])


_FRESH = """
import sys
sys.path[:0] = {paths!r}
import simcase
from test_mesh3d_distance_grading import DETERMINISM, digest
print(simcase.__file__)
print(digest(DETERMINISM))
"""


def test_d5_a_graded_mesh_is_the_same_in_fresh_processes():
    """Two fresh processes build the mesh this process builds. The children get this process's
    ``sys.path`` (as ``test_geometry_engine3d``'s G5 does) and report the ``simcase`` they imported:
    without it a child run from another checkout imports the installed package, and the test would
    compare the meshes of two code trees."""
    import simcase
    here = Path(__file__).resolve()
    code = _FRESH.format(paths=[str(here.parent)] + [p for p in sys.path if p])
    procs = [subprocess.Popen([sys.executable, "-c", code], stdout=subprocess.PIPE, text=True,
                              cwd=here.parent.parent.parent) for _ in range(2)]
    mine = digest(DETERMINISM)
    for p in procs:
        out, _ = p.communicate()
        assert p.returncode == 0
        imported, fresh = out.split()
        assert Path(imported).resolve() == Path(simcase.__file__).resolve(), (imported, simcase.__file__)
        assert fresh == mine, (mine, fresh)


# ----------------------------------------------------------------------------- E1, L1
#
# Pre-registered (decided 2026-11-29).
# - E1: a grading whose selection selects nothing used to be taken silently and capped the whole
#   component at ``far``. An expression, or a named selection that is not optional, that selects no
#   cell is refused, E-CONTRACT at mesh.controls[i]: "select <expr> selects no region of component
#   '<name>'; a distance grading needs a region to measure the distance from". An OPTIONAL named
#   selection that is empty makes the grading a no-op: the ungraded mesh and estimate, bit for bit.
# - L1: near, far and refinement_distance are refused when they round to 0 pm, E-DOMAIN at
#   mesh.controls[i].<key>: "<raw> is below the engine's length resolution (1 pm)", before meshing.
#   near = far stays legal (a constant cap).


@pytest.mark.parametrize("select", [{"material": "Cu "}, {"any": []}])
def test_e1_an_expression_that_selects_nothing_is_refused(select, monkeypatch):
    monkeypatch.setattr(meshloom, "generate3d", lambda *a, **k: pytest.fail("meshed"))
    refused(doc([CORE], controls=[grading(select, 0.25, 0.6, 2)]),
            f"mesh.controls[0]: select {json.dumps(select)} selects no region of component 'c'; a distance grading "
            "needs a region to measure the distance from", "mesh.controls[0]")


def test_e1_an_empty_optional_named_selection_makes_the_grading_a_no_op():
    plain = doc([CORE])
    empty = doc([CORE], controls=[grading("maybe", 0.25, 0.6, 2)])
    empty["geometry"]["components"]["c"]["selections"] = {"maybe": {"region": {"material": "Cu "}, "optional": True}}
    assert engine._prepare(empty)[2].h_field is None
    assert engine._prepare(empty)[2].estimate == engine._prepare(plain)[2].estimate           # bit for bit
    assert digest(empty) == digest(plain)
    # beside a live grading the empty one adds nothing either
    both = doc([CORE], controls=[grading("maybe", 0.25, 0.6, 2), grading("core", 0.5, 2, 4)])
    both["geometry"]["components"]["c"]["selections"] = empty["geometry"]["components"]["c"]["selections"]
    points = np.array([(5, 5, 5), (7, 7, 7), (0, 0, 0)], dtype=float) * MM
    assert np.array_equal(field_of(both)(points), field_of(GRADED)(points))


@pytest.mark.parametrize("key", ["near", "far", "refinement_distance"])
def test_l1_a_length_that_rounds_to_zero_picometres_is_refused_before_meshing(key, monkeypatch):
    monkeypatch.setattr(meshloom, "generate3d", lambda *a, **k: pytest.fail("meshed"))
    entry = grading({"feature": "core"}, 0.5, 2, 4)
    entry[key] = "1e-10 mm"                                   # 0.1 pm
    refused(doc([CORE], controls=[entry]),
            f"mesh.controls[0].{key}: \"1e-10 mm\" is below the engine's length resolution (1 pm)",
            f"mesh.controls[0].{key}", "E-DOMAIN")


@pytest.mark.parametrize("key", ["near", "far", "refinement_distance"])
def test_l1_a_length_beyond_the_picometre_grid_is_refused_by_name(key, monkeypatch):
    """A length too long for the engine's int64 picometre grid is refused at its own key, before meshing,
    by the estimate, the mesh and the run alike ("1e30 m" is refused the same way)."""
    from simcase import Document, run
    from simcase.diagnostics import DocumentError
    monkeypatch.setattr(meshloom, "generate3d", lambda *a, **k: pytest.fail("meshed"))
    entry = grading({"feature": "core"}, 0.5, 2, 4)
    entry[key] = "1e300 um"
    graded = doc([CORE], controls=[entry])
    path = f"mesh.controls[0].{key}"
    words = f'{path}: "1e300 um" is outside the int64 picometre grid (about +-9.2e6 m).'
    refused(graded, words, path, "E-DOMAIN")
    graded["materials"] = {"Cu": {"thermal_conductivity": "400 W/(m*K)"},
                           "air": {"thermal_conductivity": "0.025 W/(m*K)"}}
    graded["physics"] = {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}}
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(graded), verbose=False)
    assert (err.value.code, err.value.path, str(err.value)) == ("E-DOMAIN", path, words)


def test_l1_near_equal_to_far_is_a_constant_cap():
    document = doc([CORE], controls=[grading({"feature": "core"}, 1, 1, 4)])
    estimate = estimate_mesh3d(document).tetrahedra
    assert np.isfinite(estimate) and estimate > estimate_mesh3d(doc([CORE])).tetrahedra
    points = np.array([(5, 5, 5), (7, 7, 7), (0, 0, 0)], dtype=float) * MM
    assert np.array_equal(field_of(document)(points), np.full(3, 1 * MM))
    assert len(build_mesh3d(document).mesh.tets) > len(build_mesh3d(doc([CORE])).mesh.tets)


# ----------------------------------------------------------------------------- S1
#
# Pre-registered (decided 2026-11-29): "sloped" is decided on
# the selected cells themselves, slab by slab, not on the plan-wide 2D cells. A sloped extrude at another
# height cuts the plan under an axis-aligned box or slab layer; the union of the selection's cells in a
# slab is still bounded by axis-aligned sides, and its distance is exact. S1: such selections are taken and
# the handed size equals a brute-force oracle (the distance to the box or slab computed directly) within
# 1e-12 relative at 2,000 seeded points; a box cut by a wedge at the same height, and the wedge itself, are
# still refused in the same words.

WEDGE = {"name": "wedge", "type": "extrude", "zmin": 2, "zmax": 4, "material": "Cu",
         "profile": {"type": "trapezoid", "cx": 5, "y": 3, "w": 4, "w_top": 2, "h": 3}}


def oracle(points_mm, lo, hi, near, far, distance):
    gap = np.maximum(np.maximum(np.array(lo) - points_mm, points_mm - np.array(hi)), 0.0)
    d = np.sqrt((gap ** 2).sum(axis=1))
    return (near + (far - near) * np.minimum(d / distance, 1.0)) * MM


def test_s1_a_box_above_a_wedge_at_another_height_is_taken():
    lid = box("lid", 3, 8, 2, 7, 6, 8)                         # over the wedge's footprint, at another z
    document = doc([WEDGE, lid], controls=[grading("lid", 0.5, 2, 4)])
    points = np.random.default_rng(11).random((2000, 3)) * 10
    got = field_of(document)(points * MM)
    want = oracle(points, (3, 2, 6), (8, 7, 8), 0.5, 2, 4)
    assert np.abs(got - want).max() <= 1e-12 * want.max()
    assert len(build_mesh3d(document).mesh.tets) > 0


def test_s1_a_slab_layer_with_a_wedge_in_another_layer_is_taken():
    layers = [{"name": n, "thickness": t, "material": m} for n, t, m in (("low", 4, "Si"), ("mid", 1, "SiO2"),
                                                                         ("up", 5, "Si2"))]
    wedge = dict(WEDGE, zmin=6, zmax=8)                        # inside the upper layer only
    document = doc([{"name": "stack", "type": "layers", "z0": 0, "layers": layers}, wedge],
                   controls=[grading("SiO2", 0.5, 2, 4)], background=None)
    points = np.random.default_rng(12).random((2000, 3)) * 10
    got = field_of(document)(points * MM)
    want = oracle(points, (0, 0, 4), (10, 10, 5), 0.5, 2, 4)
    assert np.abs(got - want).max() <= 1e-12 * want.max()


def test_s1_a_box_cut_by_a_wedge_at_the_same_height_is_still_refused():
    cut = box("cut", 1, 9, 1, 5, 2, 4, material="Al")          # the later wedge cuts into it between z 2 and 4
    refused(doc([cut, WEDGE], controls=[grading("cut", 0.5, 2, 4)]),
            "mesh.controls[0]: a distance grading measures the distance to cells with axis-aligned sides; the "
            "selection holds 'cut', which has a sloped side", "mesh.controls[0]")
    refused(doc([cut, WEDGE], controls=[grading({"feature": "wedge"}, 0.5, 2, 4)]),
            "mesh.controls[0]: a distance grading measures the distance to cells with axis-aligned sides; the "
            "selection holds 'wedge', which has a sloped side", "mesh.controls[0]")
    # the box and the wedge together are axis-aligned again where the wedge lies inside the box
    whole = doc([cut, dict(WEDGE, profile=dict(WEDGE["profile"], y=1.5, h=3))],
                controls=[grading({"any": [{"feature": "cut"}, {"feature": "wedge"}]}, 0.5, 2, 4)])
    points = np.random.default_rng(13).random((2000, 3)) * 10
    want = oracle(points, (1, 1, 2), (9, 5, 4), 0.5, 2, 4)
    assert np.abs(field_of(whole)(points * MM) - want).max() <= 1e-12 * want.max()


if __name__ == "__main__":
    print(json.dumps(sorted(NO_GRADING)))
