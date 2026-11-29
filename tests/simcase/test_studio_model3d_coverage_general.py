"""Studio's check coverage of a 3d component with cylinders and spheres (``model3d_api._coverage_shapes``).

Slice 5-display (coordinator decision 2026-11-29: option 1, exact volumes per feature):
- (a) builder shapes answer as on main: the C4 and C11 documents of test_geometry_display3d.py give main
  c358762's coverage, recorded below. Generated with main c358762 checked out:
  ``model, comp, shapes = simcase.studio.model3d_api.shapes_of(test_geometry_display3d.c4())`` (and c11),
  then ``json.dumps(model3d_api._coverage_shapes(comp, shapes), sort_keys=True)``.
- (b) general components (boxes with a cylinder or a sphere) answer with ``_coverage``'s rule and fields:
  ``volume`` is the feature's exact body in the domain, ``owned`` the exact volume its own atoms keep
  (``Display3D.feature_volumes``), compared exactly as a + b pi; full, partial and none are each met.
"""

import json
import math
import sys
from pathlib import Path

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent))
import test_geometry_display3d as G  # noqa: E402
import test_geometry_engine3d as s1  # noqa: E402
from simcase.studio import model3d_api as M  # noqa: E402

MAIN = json.loads('{"C11": [{"coverage": "partial", "covered_by": [1, 2], "id": "sc", "index": 0, "owned": '
                  '2.421644337142132, "text": "covered in part by 2 (sb), 3 (sa)", "type": "sphere", "volume": '
                  '4.1887902047863905}, {"coverage": "partial", "covered_by": [2], "id": "sb", "index": 1, '
                  '"owned": 1.2435470920459597, "text": "covered in part by 3 (sa)", "type": "sphere", "volume": '
                  '1.7671458676442584}, {"coverage": "full", "covered_by": [], "id": "sa", "index": 2, "owned": '
                  '0.5235987755982988, "text": "", "type": "sphere", "volume": 0.5235987755982988}], "C4": '
                  '[{"coverage": "full", "covered_by": [], "id": "via", "index": 0, "owned": 0.2827433388230814, '
                  '"text": "", "type": "cylinder", "volume": 0.2827433388230814}]}')


def coverage(doc):
    model, comp, shapes = M.shapes_of(doc)
    return M._coverage_shapes(comp, shapes)


@pytest.mark.parametrize("name", ["C4", "C11"])
def test_a_builder_shapes_keep_main_s_coverage(name):
    got = json.loads(json.dumps(coverage(getattr(G, name.lower())()), sort_keys=True))
    assert got == MAIN[name]


def _box(name, lo, hi, material):
    return {"name": name, "type": "box", "xmin": lo[0], "xmax": hi[0], "ymin": lo[1], "ymax": hi[1], "zmin": lo[2],
            "zmax": hi[2], "material": material}


def test_b_a_box_with_a_later_cylinder_is_partial_and_the_cylinder_full():
    feats = [_box("blk", (0, 0, 0), (4, 3, 1), "m1"),
             {"name": "via", "type": "cylinder", "cx": 2, "cy": 1.5, "r": 0.5, "zmin": 0, "zmax": 2, "material": "cu"}]
    got = coverage(s1.doc(feats, domain=(0, 4, 0, 3, 0, 2), background="bg", size="0.25 mm"))
    blk, via = got
    assert blk["coverage"] == "partial" and blk["covered_by"] == [1] and blk["text"] == "covered in part by 2 (via)"
    assert blk["volume"] == pytest.approx(12.0, rel=1e-15)
    assert blk["owned"] == pytest.approx(12.0 - math.pi * 0.25, rel=1e-15)
    assert blk["size"] == [4.0, 3.0, 1.0]
    assert via["coverage"] == "full" and via["covered_by"] == [] and via["text"] == ""
    assert via["volume"] == via["owned"] == pytest.approx(math.pi * 0.25 * 2, rel=1e-15)


def test_b_a_box_covered_by_a_later_box_is_none_beside_a_full_sphere():
    feats = [_box("inner", (1, 1, 0.25), (2, 2, 0.75), "m1"), _box("cover", (0.5, 0.5, 0), (2.5, 2.5, 1), "m2"),
             {"name": "ball", "type": "sphere", "cx": 3.25, "cy": 1.5, "cz": 1.5, "r": 0.25, "material": "ms"}]
    got = coverage(s1.doc(feats, domain=(0, 4, 0, 3, 0, 2), background="bg", size="0.25 mm"))
    inner, cover, ball = got
    assert inner["coverage"] == "none" and inner["covered_by"] == [1]
    assert inner["text"] == "covered by 2 (cover); adds no region" and inner["owned"] == 0
    assert inner["volume"] == pytest.approx(0.5, rel=1e-15)
    assert cover["coverage"] == "full" and cover["owned"] == pytest.approx(4.0, rel=1e-15)
    assert ball["coverage"] == "full" and ball["type"] == "sphere"
    assert ball["volume"] == ball["owned"] == pytest.approx(4 / 3 * math.pi * 0.25 ** 3, rel=1e-15)
