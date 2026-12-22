# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Three sentences of the geometry and Studio 3D pages, checked against the code they describe.

- geometry_document.md: an element size is a length with its unit, not an expression;
- geometry_document.md: a study sweep names a physics value only, and the cited function holds its refusal;
- studio_3d.md: ``suggested_minute`` is the smallest size estimated at most ``MINUTE_SECONDS``.
Each page is read in English and Korean.
"""
import ast
import copy
import json
import re
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError, resolve

ROOT = Path(__file__).resolve().parents[2]
PAGES = {name: [ROOT / "docs" / "packages" / "simcase" / name,
                ROOT / "docs" / "locales" / "ko" / "pages" / "packages" / "simcase" / name]
         for name in ("geometry_document.md", "studio_3d.md")}
CARD = json.loads((Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json").read_text())


def refusal(edit) -> list:
    tree = copy.deepcopy(CARD)
    edit(tree)
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    return [(d.code, d.path) for d in caught.value.diagnostics if d.severity == "error"]


@pytest.mark.parametrize("where", ["mesh", "feature", "control"])
def test_an_element_size_is_a_length_with_its_unit_not_an_expression(where):
    def edit(tree):
        if where == "mesh":
            tree["mesh"]["element_size"] = "2 * t_ox"
        elif where == "feature":
            tree["geometry"]["components"]["stack3d"]["features"][0]["element_size"] = "2 * t_ox"
        else:
            tree["mesh"]["controls"] = [{"select": "stack3d", "element_size": "t_ox"}]
    found = refusal(edit)
    assert found and all(code == "E-UNIT-UNKNOWN" for code, _ in found), found
    for page in PAGES["geometry_document.md"]:
        assert "`mesh_size` and `mesh.controls`" not in page.read_text(encoding="utf-8")
        assert "E-UNIT-UNKNOWN" in page.read_text(encoding="utf-8")


def test_a_study_sweep_names_a_physics_value_and_the_cited_function_is_its_refusal():
    tree = json.loads((ROOT / "examples" / "simcase" / "geometry_v1_soi_strip.json").read_text(encoding="utf-8"))
    tree["study"] = {"type": "sweep", "parameter": "geometry.parameters.w.value", "values": ["0.2 um", "0.3 um"]}
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    assert [(d.code, d.path) for d in caught.value.diagnostics] == [("E-CONTRACT", "study.parameter")]
    for page in PAGES["geometry_document.md"]:
        text = page.read_text(encoding="utf-8")
        cited = re.findall(r"`(\w+)` in `packages/simcase/src/simcase/resolve\.py`", text)     # by name: lines move
        assert cited == ["study_values"]
        assert "schema.py:367-371" not in text
    source = Path(resolve.__file__).read_text(encoding="utf-8")        # the cited file, checkout or installed
    (function,) = [n for n in ast.walk(ast.parse(source)) if isinstance(n, ast.FunctionDef) and n.name == cited[0]]
    assert "only a physics value can be swept" in ast.get_source_segment(source, function)


def test_the_suggested_minute_is_the_documented_number_of_seconds():
    pytest.importorskip("fastapi", reason="the studio extra is not installed")
    from simcase.studio import model3d_api
    seconds = model3d_api.MINUTE_SECONDS
    assert seconds == 45.0
    english, korean = (p.read_text(encoding="utf-8") for p in PAGES["studio_3d.md"])
    assert f"the smallest whose estimated time is at most {seconds:g} s" in english
    assert f"추정 시간이 {seconds:g} s 이하인 가장 작은 크기" in korean


def test_the_reading_and_scaling_citations_point_at_physmat():
    """The 1 pm grid section cited packages/simcase/src/simcase/units.py, retired in 4a30c1076."""
    from fractions import Fraction
    from physmat import units
    source = Path(units.__file__).read_text(encoding="utf-8").splitlines()  # the cited file, checkout or installed
    assert "float.__repr__" in "\n".join(source[465:470])                 # lines 466-470: a float by its repr
    assert source[106].startswith("LENGTH_UNITS")                         # line 107
    for page in PAGES["geometry_document.md"]:
        text = page.read_text(encoding="utf-8")
        assert "packages/simcase/src/simcase/units.py" not in text
        assert "`packages/physmat/src/physmat/units.py:466-470`" in text
        assert "`packages/physmat/src/physmat/units.py:107`" in text
    for unit in units.LENGTH_UNITS:                                       # each unit is a whole number of pm
        grid = units.length_to_pm(1, unit)
        assert grid.error is None and Fraction(grid.picometres) == grid.exact, unit
    assert units.length_to_pm(1, "in").picometres == 25_400_000_000
    assert units.length_to_pm(1, "mil").picometres == 25_400_000
