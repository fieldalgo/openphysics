# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The units that a Studio page offers for a load, from the registry the document's reader uses.

``static/workspace-unit-menus.mjs`` is generated: ``python -m simcase.studio.unit_menus --write`` after a menu of ``NAMES``
changes in the registry; ``--check`` exits 1 when the file differs.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

from physmat import units

#: the quantities whose units a page checks before it writes them
NAMES = ("traction", "gauge_pressure", "body_force_density")
MENUS = Path(__file__).resolve().parent / "static" / "workspace-unit-menus.mjs"


def text() -> str:
    """The text of ``workspace-unit-menus.mjs``."""
    rows = [f" {name}:Object.freeze({json.dumps(list(units.quantity(name).menu))})," for name in NAMES]
    return "\n".join(["// Copyright 2026 Yongha Kim (FieldAlgo)", "// SPDX-License-Identifier: Apache-2.0",
                      "// Generated from physmat's registry: python -m simcase.studio.unit_menus --write",
                      "// The units that a document takes for each quantity.", "export const MENUS=Object.freeze({", *rows, "});", ""])


def main(argv) -> int:
    if argv == ["--write"]:
        MENUS.write_text(text(), encoding="utf-8")
        return 0
    if argv == ["--check"]:
        if MENUS.read_text(encoding="utf-8") == text():
            return 0
        print(f"{MENUS.name} is out of date; run python -m simcase.studio.unit_menus --write")
        return 1
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
