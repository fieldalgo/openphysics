# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The mesh of a wheel sector from a document (simcase.cyclic_sector): gates K2, K3 and the refusals of K11, registered on 2026-12-24."""
import copy
import math
import warnings

import cyclic_documents as D
import numpy as np
import pytest

from galerkin import _cyclic3d
from simcase import Document, DocumentError, cyclic_sector, geometry_document
from simcase.geometry_engine import evaluate_component
from simcase.mechanics_cyclic3d import build_cyclic_sector


def meshed(block, count, at, size, sense):
    model = geometry_document.parse({"openphysics": "0.3", "name": "s", "geometry": block, "materials": {"steel": {}, "alu": {}}, "physics": {}})
    return model, cyclic_sector.sector_mesh(model, model.components["sector"], size * 1e-3, (at[0] * 1e-3, at[1] * 1e-3, 0.0), count, sense, "physics.p")[0]


def check_draw(seed, digits):
    """The volume error of a random sector that the engine's own check of the cut faces has passed."""
    block, layers, count, at, size = D.random_sector(seed, digits)
    sense = 1 if seed % 2 else -1
    model, mesh = meshed(block, count, at, size, sense)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _cyclic3d.Sector(mesh, cyclic_sector.CUT, count, (0, 0, sense), (at[0] * 1e-3, at[1] * 1e-3, 0.0))
    if any(f["type"] == "circle" for f in block["components"]["plan"]["features"]):
        return 0.0                                              # a circle is a polygon in every mesh
    plan = evaluate_component(model.components["plan"])
    exact = sum(plan.area_of_region(r) * 1e-24 * layer["thickness"] * 1e-3 for layer in layers for r, m in layer["map"].items() if m)
    return abs(float(mesh.volumes().sum()) / exact - 1)


@pytest.mark.parametrize("digits, limit", [(9, 1e-9), (5, 1e-5)])
def test_k2_k3_random_sectors(digits, limit):
    """Ten of the registered draws; the others are the slow test. Coordinates with five decimals miss the cut planes by up to 5e-6 mm."""
    worst = max(check_draw(seed, digits) for seed in range(10))
    print("K3", digits, worst)
    assert worst <= limit


@pytest.mark.slow
@pytest.mark.parametrize("digits", [9, 8, 7, 6, 5])
def test_k2_k3_every_draw(digits):
    worst = max(check_draw(seed, digits) for seed in (range(200) if digits == 9 else range(1000, 1050)))
    print("K3", digits, worst)
    assert worst <= (1e-9 if digits == 9 else 1e-5)


def test_a_sector_of_every_kind():
    """Any start, an axis off the origin, both senses, a half wheel, and thin tips on the axis."""
    for count, start, inner, at in ((12, 0.3, 20, (0, 0)), (2, 0.4, 0, (5, 7)), (3, 1.0, 30, (-40, 12)), (5, 0.0, 0, (0, 0)), (30, 2.0, 0, (0, 0))):
        for axis in ([0, 0, 1], [0, 0, -1]):
            document = D.wheel(count, start=start, inner=inner, at=at, rotation_axis=axis)
            mesh = build_cyclic_sector(document)
            assert len(mesh.tagged_faces["cut_low"]) == len(mesh.tagged_faces["cut_high"]) > 0
            _cyclic3d.Sector(mesh, cyclic_sector.CUT, count, axis, (at[0] * 1e-3, at[1] * 1e-3, 0.0))


def refused(document):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(document)
    return str(caught.value)


def test_k11_the_angle_and_the_coordinates_that_would_fit():
    text = refused(D.wheel(6, digits=2))
    assert text.startswith("physics.wheel.sector_count: seen from the axis the solid fills 59.999") and "360/6 = 60 degrees" in text
    assert "[10, 17.32050808] and [50, 86.60254038] mm" in text
    six = [round(100 * math.cos(math.radians(60)), 8), round(100 * math.sin(math.radians(60)), 8)]
    assert six == [50.0, 86.60254038]
    assert "fills 30 degrees, but one of 11 sectors fills 360/11" in refused({**(d := D.wheel(12)), "physics": {"wheel": {**d["physics"]["wheel"], "sector_count": 11}}})


def edited(change, **options):
    document = copy.deepcopy(D.wheel(12, **options))
    change(document["geometry"]["components"]["plan"]["features"], document)
    return refused(document)


def test_k11_shapes_that_are_no_sector():
    def over(features, _document):
        features[1]["points"] = [[70, -5], [90, -5], [90, 8], [70, 8]]
    assert "the solid reaches over a cut plane" in (text := edited(over)) and "curved cut faces" in text and "galerkin.cyclic_symmetry3d" in text

    def band_with_a_step(features, _document):
        a = math.radians(30)
        low, high = [[40, 0], [60, 0]], [[70 * math.cos(a), 70 * math.sin(a)], [40 * math.cos(a), 40 * math.sin(a)]]
        features[1]["points"] = low + [[round(x, 9), round(y, 9)] for x, y in high]
        features[1]["material"] = None
    text = edited(band_with_a_step)
    assert "the two cut faces differ from 60 to 70 mm from the axis" in text or "differ from 40 to 70 mm" in text

    def island(features, _document):
        del features[0]
    text = edited(lambda f, d: (island(f, d), d["geometry"]["components"]["plan"].update(boundary_tags=[]),
                                [row["map"].pop("hub") for row in d["geometry"]["components"]["sector"]["features"][0]["layers"]]))
    assert "seen from the axis the solid fills" in text

    def taken(features, document):
        features.append({"name": "cut_low", "type": "circle", "cx": 60, "cy": 15, "r": 2, "material": None})
    assert "'cut_low' is a name of the sector's own cut" in edited(taken)


def test_k11_one_corner_beside_the_plane():
    def moved(features, _document):
        features[0]["points"][-1] = [20, 0.02]
        features[1]["points"] = [[60, 5], [70, 5], [70, 8], [60, 8]]
    text = edited(moved)
    assert "only at points" in text and "The corner [20, 0.02] mm misses such a plane by 0.02 mm" in text


def test_k11_the_geometry_block():
    assert "two components" in refused({**(d := D.wheel(12)), "geometry": {"version": 1, "components": {"sector": d["geometry"]["components"]["sector"]}}})
    for change, text in ((lambda s: s.update(background={"material": "steel"}), "the space around a sector is empty"),
                         (lambda s: s["features"][0]["layers"][0].pop("footprint") and s["features"][0]["layers"][0].pop("map")
                          and s["features"][0]["layers"][0].update(material="steel"), "each of its layers has a footprint")):
        document = copy.deepcopy(D.wheel(12))
        change(document["geometry"]["components"]["sector"])
        assert text in refused(document)


def test_the_faces_have_their_names():
    mesh = build_cyclic_sector(D.wheel(12, size="8 mm"))
    x = {name: mesh.nodes[faces] for name, faces in mesh.tagged_faces.items()}
    radius = {name: np.hypot(p[..., 0], p[..., 1]) for name, p in x.items()}
    assert set(x) == {"z0", "z1", "void", "bore", "rim", "cut_low", "cut_high"}
    assert np.all(x["z0"][..., 2] == 0) and np.allclose(x["z1"][..., 2], 0.025) and radius["rim"].min() > 0.0995 and radius["bore"].max() < 0.02 + 1e-9
    assert np.all(np.abs(x["cut_low"][..., 1]) < 1e-12) and np.allclose(np.arctan2(x["cut_high"][..., 1], x["cut_high"][..., 0]), math.pi / 6)
