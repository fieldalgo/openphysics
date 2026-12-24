# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""STEP models of two bodies that touch on free-form faces (cad_document_v16.md section 6.3).

A block 20 x 20 x 4 mm has a hole 2 mm deep, whose outline is four cubic arcs that no circle or ellipse fits, and a part
of the same outline stands in it. The hole is cut with an import of its own, so that the two walls are independent faces.
The outline can be written in other ways that are the same curve (``degree 4``, ``split``) or made larger by a length."""
import hashlib
from math import comb

import numpy as np
from cad_board_step import SHARED, box, joined
from cad_cleanup_steps import Writer

A, B, K = 3.0, 2.2, 0.7
FOOT = 22.3476               # mm2, exactly: (x dy - y dx) / 2 along the four arcs
AROUND = 17.122971225447458  # mm, their length: Gauss-Legendre with 200 points an arc
DEPTH = 2.0


def outline(form="plain", larger=0.0):
    """The arcs' control points, one array (n + 1, 2) an arc of degree n."""
    a, b = A + larger, B + larger
    ends = [(a, 0), (0, b), (-a, 0), (0, -b)]
    inner = [((a, K * b), (K * a, b)), ((-K * a, b), (-a, K * b)), ((-a, -K * b), (-K * a, -b)), ((K * a, -b), (a, -K * b))]
    arcs = [np.array([ends[i], *inner[i], ends[(i + 1) % 4]], float) for i in range(4)]
    if form == "degree 4":
        return [np.array([p[0], *[(i * p[i - 1] + (4 - i) * p[i]) / 4 for i in (1, 2, 3)], p[3]]) for p in arcs]
    if form == "split":
        halves = []
        for p in arcs:
            q = (p[:-1] + p[1:]) / 2
            r = (q[:-1] + q[1:]) / 2
            m = (r[0] + r[1]) / 2
            halves += [np.array([p[0], q[0], r[0], m]), np.array([m, r[1], q[2], p[3]])]
        return halves
    assert form == "plain"
    return arcs


def bezier(points, t):
    n = len(points) - 1
    return sum(comb(n, i) * t**i * (1 - t) ** (n - i) * points[i] for i in range(n + 1))


def off_outline(p, arcs):
    """The distance of point ``p`` (x, y) from the outline, by Newton's method on each arc."""
    best = np.inf
    for c in arcs:
        n = len(c) - 1
        first = np.diff(c, axis=0) * n
        second = np.diff(first, axis=0) * (n - 1)
        t = min(np.linspace(0, 1, 201), key=lambda s: np.linalg.norm(bezier(c, s) - p))
        for _ in range(8):
            r, d = bezier(c, t) - p, bezier(first, t)
            t = min(1.0, max(0.0, t - r @ d / (d @ d + r @ bezier(second, t))))
        best = min(best, np.linalg.norm(bezier(c, t) - p))
    return best


class Solid(Writer):
    """The Part 21 lines of one solid of planes and B-spline faces."""

    def __init__(self):
        super().__init__()
        self.head = box((0, 0, 0), (1, 1, 1))
        self.start = self.head.index("DATA;") + 1
        self.lines = [line.split("=", 1)[1][:-1] for line in self.head[self.start:self.start + SHARED]]

    def vertex(self, p):
        return self.add(f"VERTEX_POINT('',{self.point(p)})")

    def line(self, p, along, a, b):
        vector = self.add(f"VECTOR('',{self.direction(along)},1.)")
        return self.add(f"EDGE_CURVE('',{a},{b},{self.add(f'LINE({chr(39) * 2},{self.point(p)},{vector})')},.T.)")

    def spline(self, points, a, b):
        n = len(points)
        curve = self.add(f"B_SPLINE_CURVE_WITH_KNOTS('',{n - 1},({','.join(points)}),.UNSPECIFIED.,.F.,.F.,({n},{n}),(0.,1.),"
                         ".UNSPECIFIED.)")
        return self.add(f"EDGE_CURVE('',{a},{b},{curve},.T.)")

    def patch(self, net):
        n, m = len(net), len(net[0])
        rows = ",".join(f"({','.join(row)})" for row in net)
        return self.add(f"B_SPLINE_SURFACE_WITH_KNOTS('',{n - 1},{m - 1},({rows}),.UNSPECIFIED.,.F.,.F.,.F.,({n},{n}),({m},{m}),"
                        "(0.,1.),(0.,1.),.UNSPECIFIED.)")

    def plane(self, p, normal, x):
        frame = self.add(f"AXIS2_PLACEMENT_3D('',{self.point(p)},{self.direction(normal)},{self.direction(x)})")
        return self.add(f"PLANE('',{frame})")

    def face(self, uses, surface):
        """A face whose loop is ``uses``: (edge, in its own direction)."""
        ends = [self.add(f"ORIENTED_EDGE('',*,*,{edge},{'.T.' if along else '.F.'})") for edge, along in uses]
        loop = self.add(f"EDGE_LOOP('',({','.join(ends)}))")
        return self.add(f"ADVANCED_FACE('',({self.add(f'FACE_OUTER_BOUND({chr(39) * 2},{loop},.T.)')}),{surface},.T.)")

    def close(self, faces):
        solid = self.add(f"MANIFOLD_SOLID_BREP('',{self.add(f'CLOSED_SHELL({chr(39) * 2},({chr(44).join(faces)}))')})")
        self.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('part',(#{SHARED},{solid}),#7)")
        return self.head[:self.start] + [f"#{i + 1}={line};" for i, line in enumerate(self.lines)]


def pillar(arcs, low, high, loose=0.0):
    """The solid of outline ``arcs`` between z = low and z = high; with ``loose`` its rims' curves bulge that far (mm) out of
    its side faces between the corners, as an imported file's edges can."""
    w, n = Solid(), len(arcs)
    levels = (low, high)
    ends = [[w.vertex((*arc[0], z)) for arc in arcs] for z in levels]
    points = [[[w.point((*p, z)) for p in arc] for arc in arcs] for z in levels]
    if loose:
        curves = [[[points[r][i][k] if k in (0, len(arcs[i]) - 1) else w.point((*(p * (1 + loose / np.linalg.norm(p))), levels[r]))
                    for k, p in enumerate(arcs[i])] for i in range(n)] for r in (0, 1)]
    else:
        curves = points
    rims = [[w.spline(curves[r][i], ends[r][i], ends[r][(i + 1) % n]) for i in range(n)] for r in (0, 1)]
    up = [w.line((*arcs[i][0], low), (0, 0, 1), ends[0][i], ends[1][i]) for i in range(n)]
    faces = [w.face([(e, False) for e in reversed(rims[0])], w.plane((0, 0, low), (0, 0, -1), (1, 0, 0))),
             w.face([(e, True) for e in rims[1]], w.plane((0, 0, high), (0, 0, 1), (1, 0, 0)))]
    for i in range(n):
        faces.append(w.face([(rims[0][i], True), (up[(i + 1) % n], True), (rims[1][i], False), (up[i], False)],
                            w.patch(list(zip(points[0][i], points[1][i])))))
    return w.close(faces)


#: the heights (mm) of the bicubic patch's control points over a square of 20 mm, z[i][j] at x = 20 i / 3, y = 20 j / 3
DOME = np.array([[4, 4.5, 4, 3.6], [4.2, 7, 6, 4], [4, 6.5, 3, 4.4], [3.8, 4, 4.6, 4]])


def dome_height(x, y):
    return bezier(np.array([bezier(row, y / 20) for row in DOME]), x / 20)


def dome():
    """The solid between z = 0 and the patch: its volume is the mean of DOME times 400 mm2, exactly."""
    w, at = Solid(), [0.0, 20 / 3, 40 / 3, 20.0]
    net = [[w.point((at[i], at[j], DOME[i][j])) for j in range(4)] for i in range(4)]
    corner = [(0, 0), (3, 0), (3, 3), (0, 3)]
    side = [(1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0)]
    foot = [(at[i], at[j], 0.0) for i, j in corner]
    low, high = [w.vertex(p) for p in foot], [w.add(f"VERTEX_POINT('',{net[i][j]})") for i, j in corner]
    base = [w.line(foot[k], side[k], low[k], low[(k + 1) % 4]) for k in range(4)]
    up = [w.line(foot[k], (0, 0, 1), low[k], high[k]) for k in range(4)]
    rim = [w.spline([net[i + side[k][0] * t][j + side[k][1] * t] for t in range(4)], high[k], high[(k + 1) % 4])
           for k, (i, j) in enumerate(corner)]
    faces = [w.face([(e, False) for e in reversed(base)], w.plane((0, 0, 0), (0, 0, -1), (1, 0, 0))),
             w.face([(e, True) for e in rim], w.patch(net))]
    for k in range(4):
        out = (side[k][1], -side[k][0], 0)
        faces.append(w.face([(base[k], True), (up[(k + 1) % 4], True), (rim[k], False), (up[k], False)],
                            w.plane(foot[k], out, (0, 0, 1))))
    return w.close(faces)


def imported(solids, cut, consumed):
    """The document that imports ``solids`` as body3, body13, body23 and cuts body ``cut`` with body ``consumed``."""
    text, items = joined(solids)
    file = {"id": "file1", "name": "contact.step", "sha256": hashlib.sha256(text.encode()).hexdigest(),
            "bytes": len(text.encode()), "text": text}
    commands = [{"op": "import", "id": f"import{10 * k + 2}", "file": "file1", "body": f"body{10 * k + 3}", "item": item,
                 "occurrence": [0]} for k, item in enumerate(items)]
    commands.append({"op": "boolean", "id": "boolean50", "body": cut, "operation": "cut", "tools": [consumed]})
    return {"format": "openphysics-cad", "version": 16, "name": "contact", "unit": "mm", "next_id": 60, "workplanes": [],
            "commands": commands, "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": [],
            "files": [file]}


def standing(part="plain", hole="plain", larger=0.0, tall=6.0, part_first=False, loose=0.0):
    """The part ``tall`` mm high (body13) in the block's hole (body3); with ``part_first`` the part is body3, the block body13."""
    block = box((-10, -10, 0), (10, 10, 4))
    stand = pillar(outline(part, larger), DEPTH, DEPTH + tall, loose)
    tool = pillar(outline(hole), DEPTH, DEPTH + 3.0, loose)
    return imported([stand, block, tool], "body13", "body23") if part_first else imported([block, stand, tool], "body3", "body23")


def domed():
    """The solid under the patch (body3) and what is left of a 10 mm high block above it (body13)."""
    return imported([dome(), box((0, 0, 0), (20, 20, 10)), dome()], "body13", "body23")
