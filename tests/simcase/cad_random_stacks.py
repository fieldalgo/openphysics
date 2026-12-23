# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Made-up stacks of many touching bodies, for tests that compare two ways to the same reply.

Regular packages hide differences: every bump meets its plates alike. These stacks mix round and square pads of several
sizes between two plates, in a regular or a shuffled order, some hanging over a plate's edge, some touching or
overlapping one another. A stack follows from its seed alone, so a seed names it. Some are refused (`overlap`,
`surface`): the refusal is a reply to compare too.
"""
import random


def _square(x, y, a, b):
    return [(x - a, y - b), (x + a, y - b), (x + a, y + b), (x - a, y + b)]


def stack(seed):
    """``(document, h_mm)`` of a seed: a version 5 document of 18 to 38 extrusions, and a mesh size to ask it at."""
    draw = random.Random(seed)
    commands = []
    planes = [{"id": "top", "origin": [0, 0, 1], "x_axis": [1, 0, 0], "normal": [0, 0, 1]},
              {"id": "low", "origin": [0, 0, -1], "x_axis": [1, 0, 0], "normal": [0, 0, 1]}]

    def body(plane, points, radius, depth):
        m = len(commands) // 2 + 1
        ids = [f"p{m}_{i}" for i in range(len(points))]
        constraints = [{"id": f"c{m}{a}{i}", "kind": "coordinate", "point": ids[i], "axis": a, "value": float(v)}
                       for i, p in enumerate(points) for a, v in zip("xy", p)]
        circles = [] if radius is None else [{"id": f"r{m}_0", "center": ids[0], "r": radius}]
        lines = [] if circles else [{"id": f"l{m}_{i}", "start": ids[i], "end": ids[(i + 1) % len(ids)]} for i in range(len(ids))]
        constraints += [{"id": f"d{m}_0", "kind": "diameter", "curve": f"r{m}_0", "value": 2 * radius} for _ in circles]
        commands.append({"op": "sketch", "id": f"s{m}", "plane": plane, "points": [{"id": i, "xy": list(p)} for i, p in zip(ids, points)],
                         "lines": lines, "arcs": [], "circles": circles, "constraints": constraints})
        commands.append({"op": "extrude", "id": f"e{m}", "sketch": f"s{m}", "body": f"b{m}", "operation": "new", "depth": depth,
                         "flip": False})

    n = draw.choice([4, 5, 6])
    width = n * 1.0
    body("low", _square(0, 0, width * draw.choice([.5, .45, .7]), width * .6), None, 1.0)
    order = [(i, j) for i in range(n) for j in range(n)]
    if draw.random() < .5:
        draw.shuffle(order)
    touching = draw.random() < .4
    for i, j in order:
        x, y = round(i - (n - 1) / 2 + draw.choice([0, 0, .1]), 4), round(j - (n - 1) / 2, 4)
        r = draw.choice([.5, .5, .3]) if touching else draw.choice([.2, .3, .35])
        if draw.random() < .5:
            body("XY", [(x, y)], r, 1.0)
        else:
            body("XY", _square(x, y, r, draw.choice([r, .25])), None, 1.0)
    body("top", _square(draw.choice([0, .3]), 0, width * .5, width * draw.choice([.5, .62])), None, draw.choice([.5, 1.0]))
    document = {"format": "openphysics-cad", "version": 5, "name": "v", "unit": "mm", "next_id": 9999, "workplanes": planes,
                "commands": commands, "conditions": []}
    return document, draw.choice([.4, .8, 1.5])
