# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""dropped_features no longer evaluates the component again for every covered feature.

For each area feature with no surviving piece, ``geometry.dropped_features`` evaluated the component
again with the features up to that one: N covered features cost N more evaluations, each of all of them,
so /api/multiphysics/validate took 32 s for 300 copies of a rectangle and 392 s for 1000 (a 102 KB
document), and every version 1 region reader shares it. In that evaluation the feature is the latest,
so it owns every piece it covers inside the domain: its own area is its area inside the domain, alone.
That is now read from the feature evaluated by itself, once per distinct shape. A rectangle inside the
domain needs no evaluation, since its own area is its width times its height. The answer is the same;
the component is evaluated once.

The oracle below is the old function, kept here to compare the two on every shipped version 1 2D
document and on a seeded family of 240 documents with overlapping, duplicate, hidden, outside, sliver
and void features.
"""
import copy
import dataclasses
import json
import random
from pathlib import Path

import pytest

import simcase
from simcase import Document, geometry, geometry_engine

ROOT = Path(__file__).resolve().parents[2]
SHIPPED = ["examples/simcase/elastic_regions.json", "examples/simcase/joule_temperature_regions.json",
           "examples/simcase/thermoelastic_regions.json", "examples/simcase/geometry_v1_imprint_rib.json",
           "examples/simcase/geometry_v1_soi_strip.json"]
#: the installed package's Studio template (the installed suite copies tests and examples, not package sources)
TEMPLATE = Path(simcase.__file__).resolve().parent / "studio" / "static" / "multiphysics-template.json"


def old_dropped_features(doc):
    """geometry.dropped_features before this change (one evaluation per feature without a surviving piece)."""
    comp = doc.component
    rc = doc.complex()
    dom = comp.domain
    min_area = geometry.AREA_EPS * (dom["xmax"] - dom["xmin"]) * (dom["ymax"] - dom["ymin"])
    ppu = float(doc._pm_per_unit())
    out = []
    for i, f in enumerate(comp.features):
        if f.type in ("segment", "layers"):
            continue
        if any(i in c.feature_indices and c.area >= min_area for c in rc.cells):
            continue
        alone = geometry_engine.evaluate_component(dataclasses.replace(comp, features=comp.features[:i + 1], selections={},
                                                                       boundary_tags=[]))
        own = sum(c.area for c in alone.cells if i in c.feature_indices)
        if own >= min_area:
            continue
        out.append(f"geometry.features: {f.name!r} covers {own / ppu ** 2:g} square {doc.length_unit} inside the "
                   f"domain, under {geometry.AREA_EPS:g} of the domain, so it would be dropped and contribute no material. "
                   "Check its size and position against the domain.")
    return out


def heat_view(tree):
    """A standalone heat document of a multiphysics envelope's thermal physics (the region reader's input)."""
    d = copy.deepcopy(tree)
    d["openphysics"] = "0.3"
    d["physics"] = {k: v for k, v in d["physics"].items() if v.get("type") == "thermal.steady2d"}
    d.pop("couplings", None)
    for m in d.get("materials", {}).values():        # the optical coupling's keys, not a heat document's
        for k in ("thermo_optic_coefficient", "reference_temperature"):
            m.pop(k, None)
    return d


def family(n=240, seed=20261129):
    """Seeded version 1 heat documents: rectangles inside, outside, overlapping, duplicated, hidden by later
    ones, slivers under the area limit, and voids."""
    base = heat_view(json.loads(TEMPLATE.read_text(encoding="utf-8")))
    comp = next(iter(base["geometry"]["components"]))
    dom = base["geometry"]["components"][comp]["domain"]
    proto = base["geometry"]["components"][comp]["features"][0]
    rng = random.Random(seed)
    w, h = float(dom["xmax"]) - float(dom["xmin"]), float(dom["ymax"]) - float(dom["ymin"])
    out = []
    for k in range(n):
        feats = []
        for j in range(rng.randint(1, 9)):
            kind = rng.choice(["inside", "outside", "dup", "cover", "sliver", "void", "edge"])
            fx, fy = float(dom["xmin"]) + rng.random() * w, float(dom["ymin"]) + rng.random() * h
            fw, fh = rng.choice([0.05, 0.2, 0.5]) * w, rng.choice([0.05, 0.2, 0.5]) * h
            if kind == "outside":
                fx = float(dom["xmax"]) + w
            if kind == "sliver":                       # 1 pm x 10 pm: on the grid, under AREA_EPS of the domain
                fw, fh = 1e-6, 1e-5
            if kind == "edge":
                fx = float(dom["xmax"]) - fw / 4
            f = dict(proto, name=f"f{j}", x=round(fx, 6), y=round(fy, 6), w=round(fw, 12), h=round(fh, 12))
            for key in [k2 for k2 in ("cx", "cy", "xmin", "xmax", "ymin", "ymax") if k2 in proto]:
                f.pop(key, None)
            if kind == "void":
                f["material"] = None
            if kind in ("dup", "cover") and feats:
                prev = feats[-1]
                f = dict(prev, name=f"f{j}")
                if kind == "cover":
                    f.update(w=prev["w"] * 1.5, h=prev["h"] * 1.5)
            feats.append(f)
        d = copy.deepcopy(base)
        d["geometry"]["components"][comp]["features"] = base["geometry"]["components"][comp]["features"] + feats
        out.append(d)
    return out


def documents():
    docs = []
    for rel in SHIPPED:
        docs.append((rel, json.loads((ROOT / rel).read_text(encoding="utf-8"))))
    docs.append(("multiphysics-template heat view", heat_view(json.loads(TEMPLATE.read_text(encoding="utf-8")))))
    docs += [(f"family {i}", d) for i, d in enumerate(family())]
    return docs


def test_the_answer_is_the_old_one_on_every_document(monkeypatch):
    # every region reader passes its hand-off to geometry.dropped_features: record old and new on it there
    from simcase import reader
    real = geometry.dropped_features
    seen = []

    def both(doc):
        try:
            old = old_dropped_features(doc)
        except Exception as exc:
            old = f"raised {type(exc).__name__}: {exc}"
        try:
            new = real(doc)
        except Exception as exc:
            new = f"raised {type(exc).__name__}: {exc}"
        seen.append((old, new))
        return new if isinstance(new, list) else []
    monkeypatch.setattr(geometry, "dropped_features", both)
    compared, dropped, changed = 0, 0, []
    for name, tree in documents():
        seen.clear()
        reader.check(copy.deepcopy(tree))
        for old, new in seen:
            compared += 1
            dropped += isinstance(old, list) and bool(old)
            if old != new:
                changed.append((name, old, new))
    assert compared >= 200 and dropped >= 20, (compared, dropped)
    assert changed == []


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    return TestClient(server.app, raise_server_exceptions=False)


@pytest.mark.parametrize("copies", [0, 10, 60])
def test_one_validate_evaluates_the_component_once(client, monkeypatch, copies):
    sizes = []
    real = geometry_engine.evaluate_component
    monkeypatch.setattr(geometry_engine, "evaluate_component", lambda comp, *a, **k: sizes.append(len(comp.features)) or real(comp, *a, **k))
    tree = json.loads(TEMPLATE.read_text(encoding="utf-8"))
    comp = next(iter(tree["geometry"]["components"]))
    feats = tree["geometry"]["components"][comp]["features"]
    feats += [dict(feats[0], name=f"q{i}") for i in range(copies)]
    if copies:
        # the copies cover the first rect, so its name selects nothing and a mesh control on it is
        # refused (E-SELECTION-UNKNOWN); grade at the last copy, which owns that area
        for control in tree["mesh"]["controls"]:
            if control["select"] == feats[0]["name"]:
                control["select"] = f"q{copies - 1}"
    reply = client.post("/api/multiphysics/validate", json={"doc": tree})
    assert reply.status_code == 200 and reply.json()["ok"] is True
    # the component once: a covered rect inside the domain owns w h by itself
    assert sizes == [2 + copies]
