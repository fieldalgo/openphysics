# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SELECTION-VOID``: ``{"between": [A, "exterior"]}`` says what it leaves out of A's outer faces on void."""
import json
import random

import pytest

from simcase import Document, cli, parse_geometry, selection_void


def document(selector, solid=True, background=None, void=None, accept=None):
    """A 2 x 2 x 2 mm block (a square in 2D) on the lower side of a 4 mm domain."""
    block = {"name": "block", "material": "m", **({"type": "box", "xmin": 1, "xmax": 3, "ymin": 1, "ymax": 3, "zmin": 0, "zmax": 2}
                                                  if solid else {"type": "rect", "x": 1, "y": 0, "w": 2, "h": 2})}
    domain = {f"{a}{e}": v for a in ("xyz" if solid else "xy") for e, v in (("min", 0), ("max", 4))}
    component = {"dimension": "3d" if solid else "2d", "length_unit": "mm", "domain": domain,
                 "background": {"material": background}, "features": [block, *([void] if void else [])],
                 "selections": {"skin": {"boundary": selector}}, **({} if solid else {"depth": None}),
                 **({"accept": accept} if accept else {})}
    kind = "thermal.steady3d" if solid else "thermal.steady2d"
    return {"openphysics": "0.3", "name": "t", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"m": {"thermal_conductivity": "1 W/(m K)"}},
            "physics": {"p": {"type": kind, "prescribed_temperature": {"skin": "300 K"}}},
            "mesh": {"element_size": "1 mm"}, "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def found(data):
    return selection_void.find(parse_geometry(data).components["c"])


OUTSIDE = {"between": ["block", "exterior"]}


@pytest.mark.parametrize("background", [None, "m"])
def test_the_share_left_out_and_a_selector_that_takes_it(background):
    """Faces: 4 mm^2 on the floor, 4 x 4 on the sides, 4 on top. With a material around it only the named void counts."""
    void = {"name": "gap", "type": "box", "material": None, "xmin": 3, "xmax": 4, "ymin": 1, "ymax": 3, "zmin": 0, "zmax": 2}
    (path, share, wider, text), = found(document(OUTSIDE, background=background, void=None if background is None else void))
    assert path == "geometry.components.c.selections.skin"
    assert share == pytest.approx(20 / 24 if background is None else 4 / 8, rel=1e-12)
    assert wider == ({"of": "block"} if background is None else {"any": [OUTSIDE, {"between": ["block", {"feature": "gap"}]}]})
    assert json.dumps(wider) in text and f"{100 * share:.2g} %" in text
    assert not found(document(wider, background=background, void=None if background is None else void))


def test_a_plane_part_and_a_tag():
    (_path, share, wider, _text), = found(document(OUTSIDE, solid=False, background=None))
    assert share == pytest.approx(6 / 8, rel=1e-12) and wider == {"of": "block"}
    data = document("domain.z0")
    data["geometry"]["components"]["c"]["boundary_tags"] = [{"tag": "outer_skin", "select": {"boundary": OUTSIDE}}]
    assert [row[0] for row in found(data)] == ["geometry.components.c.boundary_tags[0].select"]


@pytest.mark.parametrize("selector", [{"of": "block"}, "domain.z0", {"between": ["block", "background"]},
                                      {"any": [OUTSIDE, {"between": ["block", "background"]}]}])
def test_no_word_where_nothing_is_left_out(selector):
    assert not found(document(selector))


def test_the_document_says_so_and_accept_and_strict_know_it(tmp_path):
    d, = (d for d in Document.from_dict(document(OUTSIDE)).diagnostics if d.code == "W-SELECTION-VOID")
    assert d.severity == "warning" and d.acknowledged is None and d.path.endswith("selections.skin")
    accepted = document(OUTSIDE, accept={"W-SELECTION-VOID": "the floor alone is held"})
    d, = (d for d in Document.from_dict(accepted).diagnostics if d.code == "W-SELECTION-VOID")
    assert d.acknowledged == "the floor alone is held"
    for data, code in ((document(OUTSIDE), 3), (accepted, 0)):
        (tmp_path / "d.json").write_text(json.dumps(data), encoding="utf-8")
        assert cli.main(["validate", "--strict", str(tmp_path / "d.json")]) == code


def test_random_blocks_against_a_count_of_unit_cubes():
    """The faces left out of a block between others and gaps on a 5 x 5 x 5 grid, counted cube by cube."""
    rng, warned = random.Random(7), 0
    for _ in range(40):
        grid, features = {}, []
        for name, material in (("block", "m"), ("gap", None), ("other", "n"), ("pit", None)):
            spans = [sorted(rng.sample(range(6), 2)) for _ in range(3)]
            features.append({"name": name, "type": "box", "material": material,
                             **{f"{a}{e}": s[k] for a, s in zip("xyz", spans) for k, e in enumerate(("min", "max"))}})
            for x in range(*spans[0]):
                for y in range(*spans[1]):
                    for z in range(*spans[2]):
                        grid[x, y, z] = name
        outside = void = 0
        for (x, y, z), name in grid.items():
            for step in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)) if name == "block" else ():
                at = (x + step[0], y + step[1], z + step[2])
                outside += not all(0 <= v < 5 for v in at)
                void += all(0 <= v < 5 for v in at) and grid.get(at) in (None, "gap", "pit")
        data = document(OUTSIDE)
        component = data["geometry"]["components"]["c"]
        component.update(domain={f"{a}{e}": v for a in "xyz" for e, v in (("min", 0), ("max", 5))}, features=features)
        component["selections"]["skin"]["optional"] = True               # one that selects nothing is refused before
        rows = found(data)
        assert len(rows) == bool(void)
        if void:
            warned += 1
            assert rows[0][1] == pytest.approx(void / (void + outside), rel=1e-12) and rows[0][2] is not None
    assert warned > 20
