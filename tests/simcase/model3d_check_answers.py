# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The server's /api/model3d/check answers that the Y6b pure-helper tests read
(tests/simcase/studio_model3d_y6b.cjs), recorded so those tests use the server's faces, not hand-written ones.

Each fixture is studio_session_fixtures/model3d-check-<name>.json: the document's source, the component, and the
answer cut to what the helpers read (ok, the route, the mesh estimate's route, the display faces without their
triangles, boundary_keys and selections). Write them again from the repository root with

    python tests/simcase/model3d_check_answers.py

test_studio_model3d_check_fixtures.py asserts that each recorded answer equals the server's current one.
"""
import copy
import json
from pathlib import Path

HERE = Path(__file__).parent
FIXTURES = HERE / "studio_session_fixtures"
FACE_KEYS = ("id", "axis", "at", "names", "alone", "minus", "plus", "exterior", "tag")


def _static():
    import simcase

    return Path(simcase.__file__).parent / "studio" / "static"


def card(name):
    return json.loads((_static() / name).read_text(encoding="utf-8"))


def lone_layers():
    """Card 1 without its via and its heat source: a lone layers feature, which takes the extrude route."""
    doc = card("model3d-layer-stack-3d.json")
    comp = doc["geometry"]["components"]["stack3d"]
    comp["features"] = [f for f in comp["features"] if f["type"] == "layers"]
    del doc["mesh"]["controls"]  # the card's control is on the via, and a lone layers feature takes none
    doc["physics"]["heat"].pop("heat_source_density", None)
    return doc


def lone_layers_refused():
    """The lone layers document with fixed temperatures on z0, left and top (300 K) and z1 (310 K), and an element
    size the estimate refuses: the route is still answered, and the extrude route groups the three keys."""
    doc = lone_layers()
    doc["mesh"]["element_size"] = "0.5 um"
    doc["physics"]["heat"]["prescribed_temperature"] = {"z0": "300 K", "left": "300 K", "top": "300 K", "z1": "310 K"}
    return doc


def card1_fixed_overlap():
    """Card 1 with Fixed temperature 2 on the selection fixed_temperature_2 (stack.sub.domain.x0 and stack.top.domain.x1),
    and keys added on face 6 (stack.sub.domain.x0), face 13 (stack.top.domain.x1) and z1: the answer gives each key's
    faces, from which the page refuses a key on a face already in a fixed temperature."""
    doc = card("model3d-layer-stack-3d.json")
    comp = doc["geometry"]["components"]["stack3d"]
    comp["selections"] = {**comp.get("selections", {}),
                          "fixed_temperature_2": {"boundary": {"any": ["stack.sub.domain.x0", "stack.top.domain.x1"]}}}
    doc["physics"]["heat"]["prescribed_temperature"] = {
        "z0": "300 K", "fixed_temperature_2": "310 K", "stack.sub.domain.x0": "320 K", "stack.top.domain.x1": "330 K",
        "z1": "340 K"}
    return doc


def card1_fixed_form(selector):
    """Card 1 with Fixed temperature 2 on the selection fixed_temperature_2 written as `selector`."""
    def make():
        doc = card("model3d-layer-stack-3d.json")
        comp = doc["geometry"]["components"]["stack3d"]
        comp["selections"] = {**comp.get("selections", {}), "fixed_temperature_2": {"boundary": selector}}
        doc["physics"]["heat"]["prescribed_temperature"] = {"z0": "300 K", "fixed_temperature_2": "310 K"}
        return doc
    return make


def with_selection(make, component=None):
    """A document from `make` with a named selection lid = {boundary: domain.z1} on its 3d component."""
    def made():
        doc = make()
        comps = doc["geometry"]["components"]
        comp = comps[component] if component else next(c for c in comps.values() if c.get("dimension") == "3d")
        comp["selections"] = {**comp.get("selections", {}), "lid": {"boundary": "domain.z1"}}
        return doc
    return made


def card1_with(selections, prescribed=None):
    """Card 1 with `selections` added to its component (and its fixed temperatures replaced by `prescribed`)."""
    def make():
        doc = card("model3d-layer-stack-3d.json")
        comp = doc["geometry"]["components"]["stack3d"]
        comp["selections"] = {**comp.get("selections", {}), **selections}
        if prescribed is not None:
            doc["physics"]["heat"]["prescribed_temperature"] = prescribed
        return doc
    return make


def general_cylinder():
    """Card 2 with its via short of the slab's top (zmax 0.6 m): a cylinder in no builder shape, meshed on the
    meshloom route, which takes no selections."""
    doc = card("model3d-via-slab-3d.json")
    doc["geometry"]["components"]["c"]["features"][0]["zmax"] = 0.6
    return doc


CASES = {
    "card1": ("model3d-layer-stack-3d.json", "stack3d", lambda: card("model3d-layer-stack-3d.json")),
    "card2": ("model3d-via-slab-3d.json", None, lambda: card("model3d-via-slab-3d.json")),
    "lone-layers": ("model3d-layer-stack-3d.json without its via and heat source", "stack3d", lone_layers),
    "card1-fixed-overlap": ("model3d-layer-stack-3d.json with fixed_temperature_2 on stack.sub.domain.x0 and "
                            "stack.top.domain.x1, and keys on those two names and z1", "stack3d", card1_fixed_overlap),
    "card1-fixed-plain": ("model3d-layer-stack-3d.json with Fixed temperature 2 on fixed_temperature_2 = "
                          "{boundary: stack.top.domain.x1}", "stack3d", card1_fixed_form("stack.top.domain.x1")),
    "card1-fixed-other": ("model3d-layer-stack-3d.json with Fixed temperature 2 on fixed_temperature_2 = "
                          "{boundary: {provenance: stack.top.domain.x1}}", "stack3d",
                          card1_fixed_form({"provenance": "stack.top.domain.x1"})),
    "card2-selection": ("model3d-via-slab-3d.json with lid = {boundary: domain.z1}", None,
                        with_selection(lambda: card("model3d-via-slab-3d.json"))),
    "lone-layers-selection": ("the lone layers document with lid = {boundary: domain.z1}", "stack3d",
                              with_selection(lone_layers, "stack3d")),
    "card1-lid": ("model3d-layer-stack-3d.json with lid = {boundary: stack.top.top}", "stack3d",
                  card1_with({"lid": {"boundary": "stack.top.top"}})),
    "card1-fixed1": ("model3d-layer-stack-3d.json after Add picked face 6 on z0: fixed_temperature_1 = {boundary: {any: "
                     "[z0, stack.sub.domain.x0]}} at 300 K", "stack3d",
                     card1_with({"fixed_temperature_1": {"boundary": {"any": ["z0", "stack.sub.domain.x0"]}}},
                                {"fixed_temperature_1": "300 K"})),
    "card1-selector-forms": ("model3d-layer-stack-3d.json with around = {boundary: {of: via}}, cu = {region: {material: "
                             "Cu}} and mixed = {boundary: {any: [z0, {of: via}]}}", "stack3d",
                             card1_with({"around": {"boundary": {"of": "via"}}, "cu": {"region": {"material": "Cu"}},
                                         "mixed": {"boundary": {"any": ["z0", {"of": "via"}]}}})),
    "card1-lid-fixed": ("model3d-layer-stack-3d.json with stack.sub.domain.x0 at 305 K and lid = {boundary: "
                        "stack.top.domain.x1} at 310 K", "stack3d",
                        card1_with({"lid": {"boundary": "stack.top.domain.x1"}},
                                   {"z0": "300 K", "stack.sub.domain.x0": "305 K", "lid": "310 K"})),
    "card1-lid-list": ("model3d-layer-stack-3d.json with lid = {boundary: {any: [stack.top.domain.x1, "
                       "stack.oxide.domain.x1]}} at 310 K", "stack3d",
                       card1_with({"lid": {"boundary": {"any": ["stack.top.domain.x1", "stack.oxide.domain.x1"]}}},
                                  {"z0": "300 K", "lid": "310 K"})),
    "card1-face-twice": ("model3d-layer-stack-3d.json with lid = {boundary: {any: [stack.sub.domain.x0, "
                         "stack.top.domain.x1]}} at 310 K and stack.sub.domain.x0 at 320 K: face 6 in two", "stack3d",
                         card1_with({"lid": {"boundary": {"any": ["stack.sub.domain.x0", "stack.top.domain.x1"]}}},
                                    {"z0": "300 K", "lid": "310 K", "stack.sub.domain.x0": "320 K"})),
    "general-cylinder": ("model3d-via-slab-3d.json with the via's zmax 0.6 m", None, general_cylinder),
    "lone-layers-refused": ("the lone layers document, z0, left and top at 300 K and z1 at 310 K, element size 0.5 um",
                            "stack3d", lone_layers_refused),
}


def cut(answer):
    """The part of a check answer the helpers read."""
    estimate = (answer.get("mesh") or {}).get("estimate") or {}
    return {
        "ok": answer.get("ok"),
        "route": answer.get("route"),
        "selections_taken": answer.get("selections_taken"),
        "mesh": {"ok": (answer.get("mesh") or {}).get("ok"), "estimate": {"route": estimate.get("route")}},
        "display": {"faces": [{k: f.get(k) for k in FACE_KEYS} for f in answer["display"]["faces"]]},
        "boundary_keys": answer.get("boundary_keys"),
        "selections": answer.get("selections"),
    }


def answer(client, name):
    source, component, make = CASES[name]
    doc = make()
    body = {"doc": copy.deepcopy(doc)}
    if component:
        body["component"] = component
    reply = client.post("/api/model3d/check", json=body)
    reply.raise_for_status()
    return {"source": source, "component": component, "answer": cut(reply.json())}


def main():
    from fastapi.testclient import TestClient

    from simcase.studio import app

    client = TestClient(app)
    for name in CASES:
        path = FIXTURES / f"model3d-check-{name}.json"
        path.write_text(json.dumps(answer(client, name), indent=1) + "\n", encoding="utf-8")
        print(path)


if __name__ == "__main__":
    main()
