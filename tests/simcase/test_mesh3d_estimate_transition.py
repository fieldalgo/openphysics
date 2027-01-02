# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D estimate's transition terms: the graded layer on the coarse side of a finer region.

meshloom triangulates a face shared by a fine region (h_f) and a coarser one (h_c) at the fine size
and grades the coarse side back up; T = 6.3 (sum V/h^3 + thin excess) did not count that layer, so
card 1 with its oxide and via controlled was built with 1.4-2.1 times its estimate. The terms

    6.3 [a sum_F A_F (1/h_f^2 - 1/h_c^2) + b sum_e L_e (1/h_f - 1/h_c,e)],  a = 1.54, b = 6.7,

were fitted once on their own calibration set (studies/mesh3d_estimate_transition_calibration.py:
C1-C6 at 0.879-1.086 after the fit) and frozen before any case below was measured.

Pre-registered (coordinator decisions 2026-11-29):
- The measures equal the study's analytic face areas and edge lengths for C1-C6 (1e-12 relative).
- G-3: card 1 with ``mesh.controls`` element_size on SiO2 and via at 3.4, 2.4 and 1.7 um: built /
  estimate in [0.67, 1.5] (3.4 um on pull requests; 2.4 um slow; 1.7 um main tier only, with
  OPENPHYSICS_GEOMETRY3D_FULL=1).
- G-4: two shapes not used in the calibration, in [0.67, 1.5]: a 20 um Cu box at 2 um centred in a
  200 um Si block at 40 um, and card 1 with its via alone controlled at 2 um.
- G-5: every one-size document (no controls, no per-region sizes) has no transition term and the
  estimate main computed before it, bit for bit (``mesh3d_estimate_g5_main.json``, made by
  studies/mesh3d_estimate_g5_values.py), and Studio's mesh-size advice for card 1 is unchanged.
- G-1 and G-2 stay in test_mesh3d_estimate_thin.py, unmodified, in [0.5, 2.0].
"""
import copy
import json
import os
import sys
from pathlib import Path

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent))
import simcase  # noqa: E402
from simcase import geometry_engine3d as engine  # noqa: E402
from test_geometry_engine3d import doc, g1_doc  # noqa: E402

FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
BAND = (0.67, 1.5)
STATIC = Path(simcase.__file__).parent / "studio" / "static"
CARD1 = STATIC / "model3d-layer-stack-3d.json"
CARD2 = STATIC / "model3d-via-slab-3d.json"
G5 = json.loads((Path(__file__).parent / "mesh3d_estimate_g5_main.json").read_text(encoding="utf-8"))


def measures(d):
    cx, comp, _ho, _info = engine._prepare(d)
    region_h, _volume = engine.region_sizes(cx, comp, engine._mesh_options(d, comp))
    return engine.transition_measures(cx, region_h)


def ratio(d):
    built = len(engine.build_mesh3d(d).mesh.tets)
    estimate = engine._prepare(d)[2].estimate
    print(f"{d['name']}: built {built}, estimate {estimate:.0f}, built / estimate {built / estimate:.3f}")
    return built / estimate


# ----------------------------------------------------------------------------- the calibration set's measures

def box_in_block(h_f_mm, lo=0, hi=1):
    return {"openphysics": "0.3", "name": f"box at {h_f_mm} mm in [{lo}, {hi}] mm",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": lo, "xmax": hi, "ymin": lo, "ymax": hi, "zmin": lo, "zmax": hi},
                "background": {"material": "m"},
                "features": [{"name": "b", "type": "box", "xmin": 0.3, "xmax": 0.7, "ymin": 0.3, "ymax": 0.7,
                              "zmin": 0.3, "zmax": 0.7, "material": "n"}]}}},
            "materials": {"m": {"thermal_conductivity": "1 W/(m K)"}, "n": {"thermal_conductivity": "2 W/(m K)"}},
            "mesh": {"element_size": "0.2 mm", "element_count_limit": 3_000_000,
                     "controls": [{"select": "b", "element_size": f"{h_f_mm} mm"}]}}


def slab_in_stack(h_f_um):
    return {"openphysics": "0.3", "name": f"slab at {h_f_um} um",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "um",
                "domain": {"xmin": 0, "xmax": 200, "ymin": 0, "ymax": 200, "zmin": 0, "zmax": 610},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                    {"name": "a", "thickness": 300, "material": "lower"},
                    {"name": "s", "thickness": 10, "material": "slab"},
                    {"name": "b", "thickness": 300, "material": "upper"}]},
                    {"name": "dot", "type": "box", "xmin": 0, "xmax": 40, "ymin": 0, "ymax": 40,
                     "zmin": 0, "zmax": 40, "material": "lower"}]}}},
            "materials": {"lower": {"thermal_conductivity": "1 W/(m K)"},
                          "slab": {"thermal_conductivity": "2 W/(m K)"},
                          "upper": {"thermal_conductivity": "3 W/(m K)"}},
            "mesh": {"element_size": "40 um", "element_count_limit": 3_000_000,
                     "controls": [{"select": "slab", "element_size": f"{h_f_um} um"}]}}


BOX_AREA, BOX_EDGES, SLAB_AREA = 6 * 0.4e-3 ** 2, 12 * 0.4e-3, 2 * (200e-6) ** 2
CALIBRATION = [("C1", box_in_block(0.05), BOX_AREA, BOX_EDGES, 0.05e-3, 0.2e-3),
               ("C2", box_in_block(0.025), BOX_AREA, BOX_EDGES, 0.025e-3, 0.2e-3),
               ("C3", box_in_block(0.0125), BOX_AREA, BOX_EDGES, 0.0125e-3, 0.2e-3),
               ("C4", slab_in_stack(5), SLAB_AREA, 0.0, 5e-6, 40e-6),
               ("C5", box_in_block(0.025, -0.8, 1.8), BOX_AREA, BOX_EDGES, 0.025e-3, 0.2e-3),
               ("C6", slab_in_stack(2.5), SLAB_AREA, 0.0, 2.5e-6, 40e-6)]


@pytest.mark.parametrize("name,d,area,edges,h_f,h_c", CALIBRATION, ids=[c[0] for c in CALIBRATION])
def test_the_measures_equal_the_studys_areas_and_edge_lengths(name, d, area, edges, h_f, h_c):
    faces, edge_sum = measures(d)
    x1, x2 = area * (1 / h_f ** 2 - 1 / h_c ** 2), edges * (1 / h_f - 1 / h_c)
    assert abs(faces - x1) <= 1e-12 * x1
    assert (edge_sum == 0.0) if x2 == 0 else abs(edge_sum - x2) <= 1e-12 * x2


def test_the_constants_are_the_frozen_fit():
    assert (engine.TRANSITION_FACE, engine.TRANSITION_EDGE) == (1.54, 6.7)


# ----------------------------------------------------------------------------- G-3, G-4

def card1(**mesh):
    d = json.loads(CARD1.read_text(encoding="utf-8"))
    d["mesh"].pop("controls", None)  # card 1 without its via mesh control: its geometry at this file's sizes
    d["mesh"] = {**d["mesh"], **mesh}
    return d


def oxide_controlled(h_um, limit=3_000_000):
    """G-3's document. The ratio does not depend on the limit; it is raised so that the 1.7 um case,
    which the new estimate puts over the default 600,000, is built and measured."""
    d = card1(controls=[{"select": "SiO2", "element_size": f"{h_um} um"},
                        {"select": "via", "element_size": f"{h_um} um"}], element_count_limit=limit)
    d["name"] = f"G-3 card 1, SiO2 and via at {h_um} um"
    return d


def test_the_1_7_um_card_is_now_refused_before_meshing_at_the_default_limit():
    """Built with 734,088 tetrahedra; main estimated 516,431 and let it through to meshing. The new
    estimate is over 600,000, so E-MESH-ESTIMATE refuses it before any meshing."""
    d = oxide_controlled(1.7, limit=600000)
    with pytest.raises(engine.GeometryError) as info:
        engine._prepare(d)
    assert info.value.code == "E-MESH-ESTIMATE"
    found = int(str(info.value).split("about ")[1].split(" tetrahedra")[0])
    print(f"1.7 um at the default limit: refused before meshing, estimate {found}")
    assert found > 600000


def test_g3_card1_oxide_and_via_at_3_4_um():
    assert BAND[0] <= ratio(oxide_controlled(3.4)) <= BAND[1]


@pytest.mark.slow
def test_g3_card1_oxide_and_via_at_2_4_um():
    assert BAND[0] <= ratio(oxide_controlled(2.4)) <= BAND[1]


if FULL:
    def test_g3_card1_oxide_and_via_at_1_7_um():
        assert BAND[0] <= ratio(oxide_controlled(1.7)) <= BAND[1]


def test_g4_cu_box_at_2_um_in_a_si_block_at_40_um():
    d = {"openphysics": "0.3", "name": "G-4 Cu box in Si block",
         "geometry": {"version": 1, "components": {"c": {
             "dimension": "3d", "length_unit": "um",
             "domain": {"xmin": 0, "xmax": 200, "ymin": 0, "ymax": 200, "zmin": 0, "zmax": 200},
             "background": {"material": "Si"},
             "features": [{"name": "cu", "type": "box", "xmin": 90, "xmax": 110, "ymin": 90, "ymax": 110,
                           "zmin": 90, "zmax": 110, "material": "Cu"}]}}},
         "materials": {"Si": {"thermal_conductivity": "130 W/(m K)"}, "Cu": {"thermal_conductivity": "400 W/(m K)"}},
         "mesh": {"element_size": "40 um", "controls": [{"select": "cu", "element_size": "2 um"}]}}
    assert BAND[0] <= ratio(d) <= BAND[1]


def test_g4_card1_via_alone_at_2_um():
    d = card1(controls=[{"select": "via", "element_size": "2 um"}])
    d["name"] = "G-4 card 1, via alone at 2 um"
    assert BAND[0] <= ratio(d) <= BAND[1]


# ----------------------------------------------------------------------------- G-5

def g5_documents():
    card = json.loads(CARD1.read_text(encoding="utf-8"))
    card["mesh"].pop("controls", None)  # card 1 without its via mesh control: its geometry at this file's sizes
    out = {"card1 default": card, "card2 default": json.loads(CARD2.read_text(encoding="utf-8"))}
    for h in ("6.38 um", "14.2 um"):
        d = copy.deepcopy(card)
        d["mesh"]["element_size"] = h
        out[f"card1 at {h}"] = d
    for t, h in [(10, 40), (5, 40), (10, 20), (5, 20), (2, 40), (2, 20), (2, 15), (5, 15), (10, 15)]:
        d = copy.deepcopy(card)
        d["geometry"]["parameters"]["t_ox"]["value"] = f"{t} um"
        d["mesh"]["element_size"] = f"{h} um"
        out[f"G-1 card1 t_ox {t} um at {h} um"] = d
    for seed in range(200):
        out[f"G1 box set seed {seed}"] = g1_doc(seed)[0]
    out["thick box"] = doc([{"name": "b", "type": "box", "xmin": 2, "xmax": 6, "ymin": 2, "ymax": 6, "zmin": 0,
                             "zmax": 2, "material": "m"}], domain=(0, 10, 0, 10, 0, 4), size="0.4 mm")
    return out


def test_g5_one_size_documents_keep_mains_estimate_bit_for_bit():
    documents = g5_documents()
    assert sorted(documents) == sorted(G5["estimates"]), "the G-5 list and the stored values differ"
    for name, d in documents.items():
        data = getattr(d, "data", d)
        try:
            cx, comp, ho, _info = engine._prepare(data)
        except Exception as exc:                    # seed 69: every cell void, refused on main too
            assert G5["estimates"][name] == f"refused: {type(exc).__name__}: {exc}", name
            continue
        if cx is not None:                          # meshloom route: no transition term at one size
            region_h, _volume = engine.region_sizes(cx, comp, engine._mesh_options(data, comp))
            assert len(set(region_h.values())) == 1, name
            assert engine.transition_measures(cx, region_h) == (0.0, 0.0), name
        assert repr(float(ho.estimate)) == G5["estimates"][name], name


def test_g5_studio_mesh_size_advice_for_card1_is_unchanged():
    """The count advice for card 1 equals main's record (the keys the count estimate decides). Four keys
    are no longer compared with the record: ``suggested_seconds``, ``minute_seconds``, ``suggested_minute``
    and ``minute_tetrahedra``. They follow the time model, which changed to 2 s + 0.26 ms per estimated
    tetrahedron after this test was written (#471's G-5 protected the count advice, not the time); they
    are checked against the time model here instead."""
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from simcase.geometry_document import _pick, parse
    from simcase.mesh3d_estimate import SECONDS_PER_TETRAHEDRON, mesh_seconds
    from simcase.studio import model3d_api
    card = json.loads(CARD1.read_text(encoding="utf-8"))
    card["mesh"].pop("controls", None)  # card 1 without its via mesh control: the record is of its geometry at 40 um
    advice = model3d_api._estimate_advice(card, _pick(parse(card), None))
    count_keys = ("limit", "tetrahedra", "suggested_size", "suggested_tetrahedra")
    assert {k: advice[k] for k in count_keys} == {k: G5["studio_advice_card1"][k] for k in count_keys}
    time_keys = ("suggested_seconds", "minute_seconds", "suggested_minute", "minute_tetrahedra")
    assert set(advice) == set(count_keys) | set(time_keys)
    # the advice's seconds are mesh_seconds of the unrounded estimate; its tetrahedra are rounded, so the
    # two agree to half a tetrahedron's time
    half = SECONDS_PER_TETRAHEDRON / 2
    assert advice["suggested_seconds"] == pytest.approx(mesh_seconds(advice["suggested_tetrahedra"]), rel=0, abs=half)
    assert advice["minute_seconds"] == pytest.approx(mesh_seconds(advice["minute_tetrahedra"]), rel=0, abs=half)
    assert advice["minute_seconds"] <= model3d_api.MINUTE_SECONDS
    # the size the docs quote: workspace.md's refusal example, "9.8 µm: under a minute" and "Use 9.8 µm"
    assert (advice["suggested_minute"], advice["minute_tetrahedra"]) == (9.8, 165276)
