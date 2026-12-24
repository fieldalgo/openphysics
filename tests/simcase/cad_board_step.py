# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A STEP file of a board with n x n packages standing on it, and the document that imports every solid.

The board is 10 n x 10 n x 2 mm; each package a box 6 x 6 x 5 mm on its top face, 2 mm inside a 10 mm cell of its own,
so that no two packages touch and every contact is 36 mm2."""
import hashlib
import re

from cad_cleanup_steps import SIDES, TOP, write

CELL, SIDE, THICK, TALL = 10.0, 6.0, 2.0, 5.0
SHARED = 17  # the entities write() puts before a solid's own: contexts, units, the product and the origin's frame


def box(low, high):
    """The Part 21 lines of one box as a solid, numbered from 1 with the shared entities first."""
    (a, b, c), (d, e, f) = low, high
    corners = [(a, b, c), (d, b, c), (d, e, c), (a, e, c), (a, b, f), (d, b, f), (d, e, f), (a, e, f)]
    return write("a board with packages", corners, {**SIDES, "z1": TOP})[0].splitlines()


def board(n):
    """The file's text and the entity number of each solid, the board's first, then the packages' row by row."""
    m = (CELL - SIDE) / 2
    lows = [(CELL * (i % n) + m, CELL * (i // n) + m) for i in range(n * n)]
    files = [box((0, 0, 0), (CELL * n, CELL * n, THICK))]
    files += [box((x, y, THICK), (x + SIDE, y + SIDE, THICK + TALL)) for x, y in lows]
    start = files[0].index("DATA;") + 1
    out, solids, representation = files[0][:start + SHARED], [], ""
    for lines in files:
        moved = len(out) - start - SHARED
        for line in lines[start + SHARED:]:
            line = re.sub(r"#(\d+)", lambda k: f"#{int(k[1]) + moved * (int(k[1]) > SHARED)}", line)
            if "ADVANCED_BREP_SHAPE_REPRESENTATION" in line:
                representation = representation or line
                break
            out.append(line)
        solids.append(len(out) - start)
        assert out[-1].startswith(f"#{solids[-1]}=MANIFOLD_SOLID_BREP"), out[-1]
    k = len(out) - start + 1
    items = ",".join(f"#{s}" for s in solids)
    out.append(re.sub(r"^#\d+=(.*\(#\d+,)#\d+\)", rf"#{k}=\g<1>{items})", representation))
    out.append(f"#{k + 1}=SHAPE_DEFINITION_REPRESENTATION(#14,#{k});")
    return "\n".join([*out, "ENDSEC;", "END-ISO-10303-21;", ""]), solids


def document(n):
    """The version 16 document that imports the board (body3) and every package (body13, body23, ...)."""
    text, solids = board(n)
    file = {"id": "file1", "name": "board.step", "sha256": hashlib.sha256(text.encode()).hexdigest(),
            "bytes": len(text.encode()), "text": text}
    commands = [{"op": "import", "id": f"import{10 * k + 2}", "file": "file1", "body": f"body{10 * k + 3}", "item": s,
                 "occurrence": [0]} for k, s in enumerate(solids)]
    return {"format": "openphysics-cad", "version": 16, "name": "board", "unit": "mm", "next_id": 10 * len(solids) + 3,
            "workplanes": [], "commands": commands, "materials": [], "bodies": [], "interfaces": [], "conditions": [],
            "studies": [], "files": [file]}
