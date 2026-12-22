# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Document builders for the stage 8 clean-up corpus runner (cad_cleanup_run.py): sketches fully constrained by
fixed points, extrudes, workplanes, and a call to the worker directly or through Studio's Python route. Written from
the contract (versions 4, 5, 7, 13 and 16), not from any implementation's tests."""

import copy
import json
import subprocess


class Doc:
    def __init__(self, name="case"):
        self.n = 1
        self.d = {
            "format": "openphysics-cad",
            "version": 16,
            "name": name,
            "unit": "mm",
            "next_id": 1,
            "files": [],
            "workplanes": [],
            "materials": [],
            "bodies": [],
            "interfaces": [],
            "conditions": [],
            "studies": [],
            "commands": [],
        }

    def id(self, prefix):
        i = self.n
        self.n += 1
        self.d["next_id"] = self.n
        return f"{prefix}{i}"

    def sketch(self, plane="XY", polygons=(), circles=(), arcs=(), points=()):
        """A fully constrained sketch: each polygon vertex and point fixed, each circle's centre fixed with its
        radius, each arc (centre, start, end) with centre and start fixed and its end on one axis."""
        sid = self.id("sketch")
        pts, lines, circ, arc, cons = [], [], [], [], []
        self.lines_of = getattr(self, "lines_of", {})
        k = [0]

        def point(xy, fixed=True):
            pid = self.id("p")
            k[0] += 1
            pts.append({"id": pid, "xy": [float(xy[0]), float(xy[1])]})
            if fixed:
                cons.append({"id": self.id("k"), "kind": "fixed", "point": pid})
            return pid

        for poly in polygons:
            ids = [point(p) for p in poly]
            for j in range(len(ids)):
                lines.append({"id": self.id("l"), "start": ids[j], "end": ids[(j + 1) % len(ids)]})
        for c, r in circles:
            cid = self.id("circle")
            circ.append({"id": cid, "center": point(c), "r": float(r)})
            cons.append({"id": self.id("k"), "kind": "radius", "curve": cid, "value": float(r)})
        for c, a, b, axis in arcs:
            aid = self.id("arc")
            ce, st, en = point(c), point(a), point(b, fixed=False)
            arc.append({"id": aid, "center": ce, "start": st, "end": en})
            cons.append(
                {
                    "id": self.id("k"),
                    "kind": "coordinate",
                    "point": en,
                    "axis": axis,
                    "value": float(b[0 if axis == "x" else 1]),
                }
            )
        for p in points:
            point(p)
        self.lines_of[sid] = [ln["id"] for ln in lines]
        self.d["commands"].append(
            {
                "op": "sketch",
                "id": sid,
                "plane": plane,
                "points": pts,
                "lines": lines,
                "arcs": arc,
                "circles": circ,
                "constraints": cons,
            }
        )
        return sid

    def sketch_polygon(self, pts, plane="XY", circles=()):
        return self.sketch(plane, polygons=[pts], circles=circles)

    def workplane(self, z):
        wp = self.id("wp")
        self.d["workplanes"].append(
            {"id": wp, "origin": [0.0, 0.0, float(z)], "x_axis": [1.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]}
        )
        return wp

    def extrude(self, sketch, depth, operation="new", body=None, flip=False):
        eid = self.id("extrude")
        body = body or self.id("body")
        self.d["commands"].append(
            {
                "op": "extrude",
                "id": eid,
                "sketch": sketch,
                "body": body,
                "operation": operation,
                "depth": depth,
                "flip": flip,
            }
        )
        return eid, body

    def box(self, x0, y0, x1, y1, z0, z1):
        plane = self.workplane(z0) if z0 else "XY"
        s = self.sketch_polygon([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], plane)
        return self.extrude(s, z1 - z0)

    def add(self, cmd, prefix):
        cid = self.id(prefix)
        self.d["commands"].append({"id": cid, **cmd})
        return cid

    def json(self):
        return copy.deepcopy(self.d)


MODE = {"studio": False}


def studio_call(payload, request):
    """The same request through Studio's Python route: cad_replay.step_list and cad_replay.replay (the server's
    checks, limits and protocol), the worker taken from OPENPHYSICS_CAD_WORKER."""
    from simcase.studio import cad_replay

    if request == "--step-list":
        return cad_replay.step_list("case.step", payload["text"])
    return cad_replay.replay(payload)


def call(worker, payload, request=None, timeout=600):
    if MODE["studio"]:
        return studio_call(copy.deepcopy(payload), request)
    p = subprocess.run(
        [worker] + ([request] if request else []),
        input=json.dumps(payload).encode(),
        capture_output=True,
        timeout=timeout,
        check=False,
    )
    try:
        return json.loads(p.stdout or b"{}")
    except ValueError:
        return {"unparsed": p.stdout[:300].decode("utf-8", "replace"), "stderr": p.stderr[-300:].decode()}
