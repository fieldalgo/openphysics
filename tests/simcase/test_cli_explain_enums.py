# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase explain`` lists the enum inputs (a physics type, a support, ``model.type``, ``element_order``, ...).

Pre-registered checks (2026-12-20, fixed before implementation; never loosened):

- X1: on the large-deformation example with an Ogden ``model``, ``explain --json`` has a row
  ``physics.stretch.model.type`` with the value "ogden", and rows for ``physics.stretch.type``, each support and
  ``element_order``, each with ``"kind": "enum"`` and the value as written; the text form prints them ``path: value``.
- X2: no quantity or default row changes. explain_base_rows.json holds, per shipped format 0.3 example, the row
  count and the SHA-256 of the rows (JSON, keys sorted) that ``explain --json`` printed at main 79eed8ce5, before
  this change (made once from that commit). Here the rows without the enum rows must give the same count and digest.
  Three examples raised a TypeError (a complex material value) in ``explain --json`` at that commit; the file records
  the error. Integration change: the complex-value fix of the same batch writes such a value as {"re", "im"}, so these
  three now succeed, with that form and with their enum rows.
  The row of piezoelectric_bimorph was made again on 2027-01-02: its element_size went from 0.5 to 1 mm, no other row changed.
"""
import contextlib
import hashlib
import io
import json
from pathlib import Path

import pytest

from simcase.cli import main

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
BASE = json.loads((Path(__file__).parent / "explain_base_rows.json").read_text(encoding="utf-8"))
OGDEN = {"type": "ogden", "terms": [{"weight": 1.0, "exponent": 1.3}, {"weight": 0.0019, "exponent": 5.0},
                                    {"weight": -0.0159, "exponent": -2.0}]}


def explain(path, *flags):
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
        code = main(["explain", *flags, str(path)])
    return code, out.getvalue()


def test_x1_the_enum_inputs_are_rows_with_their_value_as_written(tmp_path):
    data = json.loads((EXAMPLES / "hyperelastic_block_stretch.json").read_text(encoding="utf-8"))
    data["physics"]["stretch"]["model"] = OGDEN
    path = tmp_path / "ogden.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    code, out = explain(path, "--json")
    rows = json.loads(out)
    assert code == 0
    by_path = {r["path"]: r for r in rows}
    want = {"physics.stretch.model.type": "ogden", "physics.stretch.type": "mechanics.hyperelasticity3d",
            "physics.stretch.supports.left": "roller", "physics.stretch.supports.bottom": "roller",
            "physics.stretch.supports.z0": "roller", "physics.stretch.element_order": 2}
    for key, value in want.items():
        row = by_path[key]
        assert (row["kind"], row["value"], row["authored"], row["default"]) == ("enum", value, value, False), key
    kinds = [("default" if r["default"] else r.get("kind", "input")) for r in rows]
    assert kinds == sorted(kinds, key=["input", "enum", "default"].index)       # inputs, then enums, then defaults
    enum_paths = [r["path"] for r in rows if r.get("kind") == "enum"]
    assert enum_paths.index("physics.stretch.type") < enum_paths.index("physics.stretch.supports.left") \
        < enum_paths.index("physics.stretch.element_order") < enum_paths.index("physics.stretch.model.type")
    code, text = explain(path)
    assert code == 0 and "physics.stretch.model.type: ogden" in text.splitlines()
    assert "physics.stretch.supports.z0: roller" in text.splitlines()


def _has_complex(value):
    if isinstance(value, dict):
        return set(value) == {"re", "im"} or any(_has_complex(v) for v in value.values())
    if isinstance(value, list):
        return any(_has_complex(v) for v in value)
    return False


@pytest.mark.parametrize("name", sorted(BASE))
def test_x2_no_quantity_or_default_row_changes(name):
    base = BASE[name]
    if "error" in base:
        # integration (2026-12-20): explain --json raised this TypeError at main 79eed8ce5 (the record keeps it); the
        # complex-value fix of the same batch writes a complex value as {"re", "im"}, so it now succeeds
        code, out = explain(EXAMPLES / name, "--json")
        rows = json.loads(out)
        assert code == 0 and rows
        complex_values = [r for r in rows if _has_complex(r.get("value"))]
        assert complex_values, "no complex value written as {re, im}"
        enums = [r for r in rows if r.get("kind") == "enum"]
        assert any(r["path"].startswith("physics.") and r["path"].endswith(".type") for r in enums)
        assert all(r["value"] == r["authored"] and r["default"] is False for r in enums)
        return
    code, out = explain(EXAMPLES / name, "--json")
    rows = [r for r in json.loads(out) if r.get("kind") != "enum"]
    digest = hashlib.sha256(json.dumps(rows, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
                            .encode("utf-8")).hexdigest()
    assert code == 0 and (len(rows), digest) == (base["rows"], base["sha256"])
