# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` of ``piezoelectric.modes3d``: once, although the kind solves with the terminal shorted and open."""
import json
from pathlib import Path

from simcase import Document, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def test_a_clamped_strip_is_reported_once():
    data = json.loads((EXAMPLES / "piezo_thickness_resonator.json").read_text(encoding="utf-8"))
    [entry] = data["physics"].values()
    assert not [d for d in run(Document.from_dict(data), verbose=False).doc.diagnostics if d.code == "W-P1-LOCKING"]
    [component] = data["geometry"]["components"].values()
    thick = component["domain"]["zmax"] - component["domain"]["zmin"]
    component["domain"].update(xmin=0, xmax=8*thick, ymin=0, ymax=thick)
    data["mesh"]["element_size"] = f"{thick/2} mm"
    entry.update(supports={"left": "fixed"}, mode_count=1)
    entry.pop("element_order")
    [found] = [d for d in run(Document.from_dict(data), verbose=False).doc.diagnostics if d.code == "W-P1-LOCKING"]
    assert found.path.endswith(".element_order") and "of mode 1" in found.message
