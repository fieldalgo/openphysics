# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A quarter-torus band written as a bicubic B-spline with a slightly elliptic section, closed by two planar
caps, as STEP text: a free-form face whose shape the test chooses.

The band is S(u, v) = (R + x(v)) E(u) + z(v) Z, where E is a clamped cubic B-spline fitted by least squares to the
unit quarter circle in the XY plane and (x, z) one fitted to the ellipse of semi-axes ``a`` (radial) and ``b``
(along z), its ends held. The caps lie in the planes y = 0 and x = 0. With ``a`` = ``b`` the kernel reads the band
as a torus; with ``b`` slightly larger it reads it as a torus only while its fit holds (``b - a`` up to about 0.014
at R 200, a 20), and as a spline beyond.
"""
import hashlib
import math

import numpy as np


def _knots(n):
    inner = n - 4
    return [4] + [1] * inner + [4], [0.0] + [k / (inner + 1) for k in range(1, inner + 1)] + [1.0]


def _basis(U, t):
    p, n = 3, len(U) - 4
    t = min(t, U[n] - 1e-15)
    k = max(i for i in range(len(U) - 1) if U[i] <= t < U[i + 1])
    N, left, right = [1.0] + [0.0] * p, [0.0] * (p + 1), [0.0] * (p + 1)
    for j in range(1, p + 1):
        left[j], right[j], saved = t - U[k + 1 - j], U[k + j] - t, 0.0
        for r in range(j):
            tmp = N[r] / (right[r + 1] + left[j - r])
            N[r], saved = saved + right[r + 1] * tmp, left[j - r] * tmp
        N[j] = saved
    out = [0.0] * n
    out[k - p:k + 1] = N
    return out


def _fit(n, curve, m=400):
    mult, knots = _knots(n)
    U = [k for k, c in zip(knots, mult) for _ in range(c)]
    ts = [i / (m - 1) for i in range(m)]
    A = np.array([_basis(U, t) for t in ts])
    B = np.array([curve(t) for t in ts])
    P = np.linalg.lstsq(A, B, rcond=None)[0]
    P[0], P[-1] = B[0], B[-1]
    return P.tolist()


def step_text(R=200.0, a=20.0, b=20.0, nu=12, nv=33):
    """The band's STEP text (AP214, millimetres) and the number of its solid's MANIFOLD_SOLID_BREP."""
    E = _fit(nu, lambda t: (math.cos(math.pi / 2 * t), math.sin(math.pi / 2 * t)))
    X = _fit(nv, lambda t: (a * math.cos(2 * math.pi * t), b * math.sin(2 * math.pi * t)))
    X[-1] = X[0]
    poles = [[((R + x) * ex, (R + x) * ey, z) for x, z in X] for ex, ey in E]
    lines, count = [], [0]

    def e(s):
        count[0] += 1
        lines.append(f"#{count[0]}={s};")
        return count[0]

    f = lambda x: repr(float(x))
    point = lambda p: e(f"CARTESIAN_POINT('',({f(p[0])},{f(p[1])},{f(p[2])}))")
    ids = [[point(p) for p in row] for row in poles]
    um, uk = _knots(nu)
    vm, vk = _knots(nv)
    ints = lambda xs: "(" + ",".join(str(x) for x in xs) + ")"
    reals = lambda xs: "(" + ",".join(f(x) for x in xs) + ")"
    refs = lambda xs: "(" + ",".join(f"#{i}" for i in xs) + ")"
    rows = ",".join(refs(row) for row in ids)
    surface = e(f"B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({rows}),.UNSPECIFIED.,.F.,.F.,.F.,{ints(um)},{ints(vm)},{reals(uk)},{reals(vk)},.UNSPECIFIED.)")
    curve = lambda ps, m, k: e(f"B_SPLINE_CURVE_WITH_KNOTS('',3,{refs(ps)},.UNSPECIFIED.,.F.,.F.,{ints(m)},{reals(k)},.UNSPECIFIED.)")
    c0, c1, cs = curve(ids[0], vm, vk), curve(ids[-1], vm, vk), curve([row[0] for row in ids], um, uk)
    v0, v1 = e(f"VERTEX_POINT('',#{ids[0][0]})"), e(f"VERTEX_POINT('',#{ids[-1][0]})")
    e0, e1 = e(f"EDGE_CURVE('',#{v0},#{v0},#{c0},.T.)"), e(f"EDGE_CURVE('',#{v1},#{v1},#{c1},.T.)")
    es = e(f"EDGE_CURVE('',#{v0},#{v1},#{cs},.T.)")
    oe = lambda edge, sense: e(f"ORIENTED_EDGE('',*,*,#{edge},{sense})")
    loop = e(f"EDGE_LOOP('',({','.join('#%d' % x for x in (oe(es, '.T.'), oe(e1, '.T.'), oe(es, '.F.'), oe(e0, '.F.')))}))")
    band = e(f"ADVANCED_FACE('band',(#{e(f'FACE_OUTER_BOUND({chr(39)}{chr(39)},#{loop},.T.)')}),#{surface},.T.)")

    def plane(origin, normal, ref):
        o, n, r = point(origin), e(f"DIRECTION('',{reals(normal)})"), e(f"DIRECTION('',{reals(ref)})")
        return e(f"PLANE('',#{e(f'AXIS2_PLACEMENT_3D({chr(39)}{chr(39)},#{o},#{n},#{r})')})")

    caps = []
    for edge, pl in ((e0, plane((R, 0, 0), (0, -1, 0), (1, 0, 0))), (e1, plane((0, R, 0), (-1, 0, 0), (0, 1, 0)))):
        ring = e(f"EDGE_LOOP('',(#{oe(edge, '.T.')}))")
        caps.append(e(f"ADVANCED_FACE('cap',(#{e(f'FACE_OUTER_BOUND({chr(39)}{chr(39)},#{ring},.T.)')}),#{pl},.T.)"))
    shell = e(f"CLOSED_SHELL('',{refs([band, *caps])})")
    solid = e(f"MANIFOLD_SOLID_BREP('band',#{shell})")
    origin = e(f"AXIS2_PLACEMENT_3D('',#{point((0, 0, 0))},#{e(chr(68) + 'IRECTION(' + chr(39) + chr(39) + ',(0.,0.,1.))')},#{e(chr(68) + 'IRECTION(' + chr(39) + chr(39) + ',(1.,0.,0.))')})")
    mm = e("( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )")
    rad = e("( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )")
    sr = e("( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() )")
    unc = e(f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#{mm},'distance_accuracy_value','')")
    ctx = e(f"( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{unc})) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad},#{sr})) REPRESENTATION_CONTEXT('',''))")
    rep = e(f"ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid},#{origin}),#{ctx})")
    app = e("APPLICATION_CONTEXT('automotive_design')")
    product = e(f"PRODUCT('band','band','',(#{e(f'PRODUCT_CONTEXT({chr(39)}{chr(39)},#{app},{chr(39)}mechanical{chr(39)})')}))")
    pdf = e(f"PRODUCT_DEFINITION_FORMATION('','',#{product})")
    pd = e(f"PRODUCT_DEFINITION('design','',#{pdf},#{e(f'PRODUCT_DEFINITION_CONTEXT({chr(39)}part definition{chr(39)},#{app},{chr(39)}design{chr(39)})')})")
    e(f"SHAPE_DEFINITION_REPRESENTATION(#{e(f'PRODUCT_DEFINITION_SHAPE({chr(39)}{chr(39)},{chr(39)}{chr(39)},#{pd})')},#{rep})")
    head = ("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('near torus band'),'2;1');\n"
            "FILE_NAME('band.stp','2026-01-01T00:00:00',(''),(''),'','','');\n"
            "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n")
    return head + "\n".join(lines) + "\nENDSEC;\nEND-ISO-10303-21;\n", solid


def file_entry(file_id, text, name="band.stp"):
    """A document's `files` entry for ``text``."""
    data = text.encode()
    return {"id": file_id, "name": name, "sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data), "text": text}
