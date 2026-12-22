# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A STEP frustum (or cylinder, or cone to its apex) about the z axis whose side and flat ends are written as
surfaces of revolution of a line, the way an IGES type 120 surface reaches the STEP reader. ``frustum`` returns the
text and the exact volume and area."""
import math

#: the ways the straight line of a surface of revolution is written
PROFILES = ("line", "backward line", "spline", "polyline")


def frustum(r0=5.0, r1=3.0, height=10.0, z0=0.0, side="line", ends="line", *, seam=True, degrees=False, spline_edges=False,
            shift=(0.0, 0.0, 0.0), tilt=(0.0, 0.0, 0.0), pcurve=False, styled=False,
            other_unit=False):
    """``side`` and ``ends``: one of PROFILES, or "analytic" for the cylinder, cone or planes themselves. ``shift``
    and ``tilt`` move the side's line and its far end; ``seam=False`` bounds a cone to its apex by its base alone.
    ``styled`` gives the side's surface a colour, and ``other_unit`` adds a context of angles in degrees that does not
    hold the solid."""
    lines = []

    def add(s):
        lines.append(s)
        return len(lines)

    def triple(kind, v):
        return add(f"{kind}('',({','.join(repr(float(x)) for x in v)}))")

    def point(*v):
        return triple("CARTESIAN_POINT", v)

    def way(*v):
        n = math.sqrt(sum(x * x for x in v))
        return triple("DIRECTION", [x / n for x in v])

    def place(z, axis=1.0):
        return add(f"AXIS2_PLACEMENT_3D('',#{point(0, 0, z)},#{way(0, 0, axis)},#{way(1, 0, 0)})")

    def straight(a, b):
        d = [y - x for x, y in zip(a, b)]
        size = math.sqrt(sum(x * x for x in d)) or 1.0
        return add(f"LINE('',#{point(*a)},#{add(f'VECTOR({chr(39) * 2},#{way(*(d if any(d) else (0, 0, 1)))},{size!r})')})")

    def spline(a, b):
        return add(f"B_SPLINE_CURVE_WITH_KNOTS('',1,(#{point(*a)},#{point(*b)}),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.)")

    def turned(a, b, how):
        if how == "backward line":
            a, b = b, a
        curve = spline(a, b) if how == "spline" else add(f"POLYLINE('',(#{point(*a)},#{point(*b)}))") if how == "polyline" else straight(a, b)
        return add(f"SURFACE_OF_REVOLUTION('',#{curve},#{add(f'AXIS1_PLACEMENT({chr(39) * 2},#{point(0, 0, -1)},#{way(0, 0, 1)})')})")

    z1 = z0 + height
    low, high = (r0, 0.0, z0), (r1, 0.0, z1)
    v0, v1 = (add(f"VERTEX_POINT('',#{point(*p)})") for p in (low, high))

    def ring(r, z, v):
        if spline_edges:
            w = math.sqrt(0.5)
            p = [point(r * x, r * y, z) for x, y in ((1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1), (1, 0))]
            c = add("(BOUNDED_CURVE()B_SPLINE_CURVE(2,(" + ",".join(f"#{i}" for i in p) + "),.UNSPECIFIED.,.T.,.F.)"
                    "B_SPLINE_CURVE_WITH_KNOTS((3,2,2,2,3),(0.,1.,2.,3.,4.),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()"
                    "RATIONAL_B_SPLINE_CURVE((" + ",".join(repr(w if i % 2 else 1.0) for i in range(9)) + "))REPRESENTATION_ITEM(''))")
        else:
            c = add(f"CIRCLE('',#{place(z)},{float(r)!r})")
        return add(f"EDGE_CURVE('',#{v},#{v},#{c},.T.)")

    apex = r1 == 0
    e0 = ring(r0, z0, v0)
    e1 = None if apex else ring(r1, z1, v1)

    def loop(*edges):
        used = ",".join(f"#{add(f'ORIENTED_EDGE({chr(39) * 2},*,*,#{e},.{s}.)')}" for e, s in edges)
        return add(f"FACE_OUTER_BOUND('',#{add(f'EDGE_LOOP({chr(39) * 2},({used}))')},.T.)")

    if side == "analytic":
        half = math.atan2(r0 - r1, height)
        same = "T"
        surface = add(f"CYLINDRICAL_SURFACE('',#{place(z0)},{float(r0)!r})" if r0 == r1 else
                      f"CONICAL_SURFACE('',#{place(z0, -1.0)},{float(r0)!r},{math.degrees(half) if degrees else half!r})")
    else:
        moved = [x + s for x, s in zip(low, shift)], [x + s + t for x, s, t in zip(high, shift, tilt)]
        surface = turned(*moved, side)
        same = "F" if side == "backward line" else "T"
    side_surface = surface
    line = (spline if spline_edges else straight)(low, high)
    if pcurve:
        flat = add(f"PCURVE('',#{surface},#{add('DEFINITIONAL_REPRESENTATION($,(),$)')})")
        line = add(f"SURFACE_CURVE('',#{line},(#{flat}),.CURVE_3D.)")
    if seam:
        s = add(f"EDGE_CURVE('',#{v0},#{v1},#{line},.T.)")
        bound = loop((e0, "T"), (s, "T"), *([] if apex else [(e1, "F")]), (s, "F"))
    else:
        bound = loop((e0, "T"))
    faces = [add(f"ADVANCED_FACE('',(#{bound}),#{surface},.{same}.)")]
    for z, r, e, up in [(z0, r0, e0, False)] + ([] if apex else [(z1, r1, e1, True)]):
        bound = loop((e, "T" if up else "F"))
        if ends == "analytic":
            surface, same = add(f"PLANE('',#{place(z)})"), up
        else:  # away from the axis the revolution's normal is -z
            surface, same = turned((0.0, 0.0, z), (r, 0.0, z), ends), up == (ends == "backward line")
        faces.append(add(f"ADVANCED_FACE('',(#{bound}),#{surface},.{'T' if same else 'F'}.)"))
    solid = add(f"MANIFOLD_SOLID_BREP('part',#{add('CLOSED_SHELL({0},({1}))'.format(chr(39) * 2, ','.join(f'#{f}' for f in faces)))})")
    mm = add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))")
    radian = add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))")
    degree = None
    if degrees or other_unit:
        size = add(f"PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({math.pi / 180!r}),#{radian})")
        exponents = add("DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.)")
        degree = add(f"(CONVERSION_BASED_UNIT('DEGREE',#{size})NAMED_UNIT(#{exponents})PLANE_ANGLE_UNIT())")
    if other_unit:
        c = add(f"(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{degree}))REPRESENTATION_CONTEXT('',''))")
        add(f"SHAPE_REPRESENTATION('',(#{place(0)}),#{c})")
    if styled:
        colour = add(f"FILL_AREA_STYLE_COLOUR('',#{add('COLOUR_RGB({0},1.,0.,0.)'.format(chr(39) * 2))})")
        area = add(f"SURFACE_STYLE_FILL_AREA(#{add(f'FILL_AREA_STYLE({chr(39) * 2},(#{colour}))')})")
        use = add(f"SURFACE_STYLE_USAGE(.BOTH.,#{add(f'SURFACE_SIDE_STYLE({chr(39) * 2},(#{area}))')})")
        add(f"STYLED_ITEM('',(#{add(f'PRESENTATION_STYLE_ASSIGNMENT((#{use}))')}),#{side_surface})")
    context = add("(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#"
                  f"{add(f'UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),#{mm},{chr(39) * 2},{chr(39) * 2})')}))"
                  f"GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{degree if degrees else radian}))REPRESENTATION_CONTEXT('',''))")
    add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{context})")
    body = "\n".join(f"#{i}={s};" for i, s in enumerate(lines, 1))
    text = ("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\n"
            f"FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{body}\nENDSEC;\nEND-ISO-10303-21;\n")
    slant = math.hypot(height, r0 - r1)
    return text, dict(solid=solid, faces=faces, volume=math.pi * height * (r0 * r0 + r0 * r1 + r1 * r1) / 3,
                      area=math.pi * ((r0 + r1) * slant + r0 * r0 + r1 * r1))
