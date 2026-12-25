# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An edge that a part and the air round it share has one set of samples, also where the edge is graded from a short edge
beside it (cad_document_v6.md, contact areas and shared geometry).

Each body divides the edge on its own. The first step of a graded edge is the length of the short edge beside it as that
edge is sampled at the time, so one body could take it from the kernel's first samples of a small rounding and the other
from its new ones. Where a file's vertex stands a little off the rounding's circle the two lengths differ, by 1e-5 of
themselves on NIST STC-10 e2 (AP242): its air box had 18 pairs of points 1.5e-6 to 1.1e-5 mm apart, the mesher filled the
space round them with tetrahedra and the mesh was refused as "sliver". The block here is a small one with such a vertex. The
test needs the CAD worker; without it it is skipped, not passed.
"""
import json
import math
import subprocess

import numpy as np
import pytest
import cad_worker
import test_cad_part_runner as R
from scipy.spatial import cKDTree

from simcase.studio import cad_replay


def rounded_wedge(L, A, H, D, r, off, turn=0.0):
    """STEP text (mm) of a prism D high on the triangle (0, 0), (L, 0), (A, H), its edge at (A, H) rounded by r, turned about z; the
    rounding's end on the side to (0, 0) stands ``off`` outside its circle, as in files whose vertices are rounded."""
    out = []
    def add(s): out.append(s); return f"#{len(out)}"
    c, s_ = math.cos(turn), math.sin(turn); R = lambda x, y, z=0.: (x * c - y * s_, x * s_ + y * c, z)
    f = lambda v: "(" + ",".join(repr(float(q)) for q in v) + ")"
    pt = lambda p: add(f"CARTESIAN_POINT('',{f(p)})"); dr = lambda d: add(f"DIRECTION('',{f(d)})")
    ax = lambda p, z, x: add(f"AXIS2_PLACEMENT_3D('',{pt(p)},{dr(z)},{dr(x)})")
    # unit vectors from the apex along its two sides, the rounding's centre and its ends
    u, v = [(q / math.hypot(x - A, -H), -H / math.hypot(x - A, -H)) for x, q in ((L, L - A), (0, -A))]
    half = math.acos(u[0] * v[0] + u[1] * v[1]) / 2; t, w = r / math.tan(half), math.hypot(u[0] + v[0], u[1] + v[1]); m = [q + (a + b) / w * r / math.sin(half) for q, a, b in zip((A, H), u, v)]
    P = [(0, 0), (L, 0), (A + t * u[0], H + t * u[1]), (A + t * v[0] + off * v[1], H + t * v[1] - off * v[0])]; n = len(P)
    V = [[add(f"VERTEX_POINT('',{pt(R(*p, z))})") for p in P] for z in (0., D)]
    def line(a, b, va, vb):
        d = [q - p for p, q in zip(a, b)]; m = math.sqrt(sum(q * q for q in d)); v = add(f"VECTOR('',{dr([q / m for q in d])},1.)")
        return add(f"EDGE_CURVE('',{va},{vb},{add(f'LINE({chr(39)*2},{pt(a)},{v})')},.T.)")
    rim = []
    for k, z in enumerate((0., D)):
        row = []
        for i in range(n):
            j = (i + 1) % n
            if i == 2: row.append(add(f"EDGE_CURVE('',{V[k][2]},{V[k][3]},{add(f'CIRCLE({chr(39)*2},{ax(R(*m, z), (0, 0, 1), R(1, 0))},{r!r})')},.T.)"))
            else: row.append(line(R(*P[i], z), R(*P[j], z), V[k][i], V[k][j]))
        rim.append(row)
    up = [line(R(*P[i], 0.), R(*P[i], D), V[0][i], V[1][i]) for i in range(n)]
    oe = lambda e, t: add(f"ORIENTED_EDGE('',*,*,{e},{'.T.' if t else '.F.'})")
    def face(edges, surf):
        b = add(f"FACE_OUTER_BOUND('',{add('EDGE_LOOP({0},({1}))'.format(chr(39) * 2, ','.join(oe(*e) for e in edges)))},.T.)"); return add(f"ADVANCED_FACE('',({b}),{surf},.T.)")
    F = [face([(rim[0][i], False) for i in reversed(range(n))], add(f"PLANE('',{ax((0, 0, 0), (0, 0, -1), R(1, 0))})")),
         face([(rim[1][i], True) for i in range(n)], add(f"PLANE('',{ax((0, 0, D), (0, 0, 1), R(1, 0))})"))]
    for i, nrm in enumerate([(0, -1), (-u[1], u[0]), None, (v[1], -v[0])]):
        j = (i + 1) % n; e = [(rim[0][i], True), (up[j], True), (rim[1][i], False), (up[i], False)]
        F.append(face(e, add(f"CYLINDRICAL_SURFACE('',{ax(R(*m), (0, 0, 1), R(1, 0))},{r!r})") if nrm is None else add(f"PLANE('',{ax(R(*P[i]), R(*nrm), (0, 0, 1))})")))
    b = add(f"MANIFOLD_SOLID_BREP('part',{add('CLOSED_SHELL({0},({1}))'.format(chr(39) * 2, ','.join(F)))})")
    u = [add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))"), add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))"), add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())")]
    un = add(f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-3),{u[0]},'distance_accuracy_value','')")
    g = add(f"(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({un}))GLOBAL_UNIT_ASSIGNED_CONTEXT(({','.join(u)}))REPRESENTATION_CONTEXT('',''))")
    rep = add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('part',({b},{ax((0, 0, 0), (0, 0, 1), (1, 0, 0))}),{g})")
    ac = add("APPLICATION_CONTEXT('design')"); pc = add(f"PRODUCT_CONTEXT('',{ac},'mechanical')"); pr = add(f"PRODUCT('part','part','',({pc}))"); fm = add(f"PRODUCT_DEFINITION_FORMATION('','',{pr})")
    pd = add(f"PRODUCT_DEFINITION('design','',{fm},{add(f'PRODUCT_DEFINITION_CONTEXT({chr(39)}part definition{chr(39)},{ac},{chr(39)}design{chr(39)})')})"); sh = add(f"PRODUCT_DEFINITION_SHAPE('','',{pd})"); add(f"SHAPE_DEFINITION_REPRESENTATION({sh},{rep})")
    return ("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('part.step','2026-01-01T00:00:00',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n"
            + "\n".join(f"#{i + 1}={q};" for i, q in enumerate(out)) + "\nENDSEC;\nEND-ISO-10303-21;\n")


def in_air(text):
    """The document of the STEP text's one solid in an air box 5 mm larger on every side."""
    solid, = cad_replay.step_list("part.step", text)["solids"]
    blank = R.driver("read", doc={"format": "openphysics-cad", "version": 7, "name": "part", "unit": "mm", "next_id": 1, "files": [],
                                  "workplanes": [], "commands": [], "materials": [], "bodies": [], "interfaces": [], "conditions": []})["doc"]
    made = R.driver("add_import", doc=blank, name="part.step", text=text, solids=[{k: solid[k] for k in ("item", "occurrence")}])
    doc = cad_replay.upgrade(made["doc"])["document"]
    n = doc["next_id"]
    doc["commands"].append({"op": "enclosure", "id": f"enclosure{n}", "body": f"body{n + 1}", "shape": "box", "around": "all", "margin": 5})
    return dict(doc, next_id=n + 2)


@pytest.mark.parametrize("block, h", [
    (dict(L=12.33, A=6.05, H=16.12, D=1.32, r=0.36, off=5e-4, turn=0.89), 3.6),
    (dict(L=10.59, A=5.09, H=15.09, D=1.35, r=0.25, off=5e-4, turn=1.07), 10.3)])
def test_a_graded_edge_shared_by_two_bodies_has_one_set_of_samples(block, h):
    worker = cad_worker.worker_path()
    if not worker:
        pytest.skip("the CAD worker is not installed")
    doc = in_air(rounded_wedge(**block))
    out = subprocess.run([worker, "--plc", f"--h-mm={h}"], input=json.dumps(doc).encode(), capture_output=True, timeout=600)
    reply = json.loads(out.stdout)
    assert reply.get("ok") is not False, reply
    points = np.array(reply["plc"]["vertices_mm"])
    # no edge of the part is near 1e-4 mm long, and the vertex off its circle is 5e-4 mm from it
    apart = [float(np.linalg.norm(points[i] - points[j])) for i, j in sorted(cKDTree(points).query_pairs(1e-4))]
    assert apart == []
