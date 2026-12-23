# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Version 5 CAD documents for meshing tests: a shaft through part of a hole in a plate, a hemisphere
in a matching cup, a cone in a matching seat, and a box on a tilted workplane. They are the models of
the worker's tests (tests/simcase/studio_cad_plc.cjs and studio_cad_contacts.cjs), written here
in Python; every used sketch is fully constrained, so the worker solves it to the same geometry."""


def _k(id, kind, **fields):
    return dict(id=id, kind=kind, **fields)


def _doc(commands, workplanes=()):
    return dict(format="openphysics-cad", version=5, name="Curved", unit="mm", next_id=100,
                workplanes=list(workplanes), commands=commands, conditions=[])


def _sketch(id, plane, points, lines=(), arcs=(), circles=(), constraints=()):
    return dict(op="sketch", id=id, plane=plane, points=[dict(id=p, xy=list(xy)) for p, xy in points],
                lines=[dict(id=i, start=a, end=b) for i, a, b in lines], arcs=list(arcs), circles=list(circles),
                constraints=list(constraints))


def _rect(id, plane, x, y, w, h, p):
    n = [p + s for s in "abcd"]
    xy = [(x, y), (x + w, y), (x + w, y + h), (x, y + h)]
    lines = [(p + "1", n[0], n[1]), (p + "2", n[1], n[2]), (p + "3", n[2], n[3]), (p + "4", n[3], n[0])]
    return _sketch(id, plane, [(i, (a + 0.1, b + 0.1)) for i, (a, b) in zip(n, xy)], lines, constraints=[
        _k(p + "x", "coordinate", point=n[0], axis="x", value=x), _k(p + "y", "coordinate", point=n[0], axis="y", value=y),
        _k(p + "h1", "horizontal", line=p + "1"), _k(p + "v1", "vertical", line=p + "2"),
        _k(p + "h2", "horizontal", line=p + "3"), _k(p + "v2", "vertical", line=p + "4"),
        _k(p + "w", "length", line=p + "1", value=w), _k(p + "h", "length", line=p + "2", value=h)])


def _circle(id, plane, x, y, r, p):
    return _sketch(id, plane, [(p + "c", (x + 0.1, y))], circles=[dict(id=p + "rim", center=p + "c", r=r + 0.2)],
                   constraints=[_k(p + "x", "coordinate", point=p + "c", axis="x", value=x),
                                _k(p + "y", "coordinate", point=p + "c", axis="y", value=y),
                                _k(p + "r", "radius", curve=p + "rim", value=r)])


def _extrude(id, sketch, body, depth):
    return dict(op="extrude", id=id, sketch=sketch, body=body, operation="new", depth=depth, flip=False)


def _revolve(id, sketch, body):
    return dict(op="revolve", id=id, sketch=sketch, body=body, operation="new", axis="y", angle=360, flip=False)


def shaft_in_hole():
    """A 20 x 20 x 5 mm plate with a hole of radius 5 and a shaft of radius 5 from z = 2 to 7: the
    shaft's wall touches the hole's over 3 mm (a cylindrical contact)."""
    plate, hole = _rect("sketch1", "XY", -10, -10, 20, 20, "a"), _circle("x", "XY", 0, 0, 5, "h")
    for key in ("points", "circles", "constraints"):
        plate[key] += hole[key]
    return _doc([plate, _extrude("extrude2", "sketch1", "body3", 5), _circle("sketch4", "wp9", 0, 0, 5, "s"),
                 _extrude("extrude5", "sketch4", "body6", 5)],
                [dict(id="wp9", origin=[0, 0, 2], x_axis=[1, 0, 0], normal=[0, 0, 1])])


def ball_cup():
    """A hemisphere of radius 5 in a cup whose inner face is the same sphere (a spherical contact)."""
    ball = _sketch("sketch1", "XY", [("o", (0, 0.1)), ("p", (5.1, 0)), ("q", (0.1, 5.2))],
                   [("b1", "o", "p"), ("b2", "q", "o")], arcs=[dict(id="ba", center="o", start="p", end="q")],
                   constraints=[_k("bo", "origin", point="o"), _k("bh", "horizontal", line="b1"),
                                _k("bl", "length", line="b1", value=5), _k("bv", "vertical", line="b2")])
    cup = _sketch("sketch4", "XY", [("co", (0.1, 0)), ("cp", (5.1, 0.1)), ("cr", (8.2, 0)), ("cs", (7.9, 8.1)),
                                    ("ct", (0.1, 7.8)), ("cq", (0, 4.9))],
                  [("c1", "cp", "cr"), ("c2", "cr", "cs"), ("c3", "cs", "ct"), ("c4", "ct", "cq")],
                  arcs=[dict(id="ca", center="co", start="cp", end="cq")],
                  constraints=[_k("coo", "origin", point="co"), _k("cpx", "coordinate", point="cp", axis="x", value=5),
                               _k("cpy", "coordinate", point="cp", axis="y", value=0), _k("ch", "horizontal", line="c1"),
                               _k("cl", "length", line="c1", value=3), _k("cv", "vertical", line="c2"),
                               _k("cz", "length", line="c2", value=8), _k("ct3", "horizontal", line="c3"),
                               _k("ctx", "coordinate", point="ct", axis="x", value=0), _k("cv4", "vertical", line="c4")])
    return _doc([ball, _revolve("revolve2", "sketch1", "body3"), cup, _revolve("revolve5", "sketch4", "body6")])


def cone_seat():
    """A frustum r 5 -> 3 over 6 mm in a ring whose inner face is the same cone (a conical contact)."""
    male = _sketch("sketch1", "XY", [("a", (0.1, 0)), ("b", (5.2, 0)), ("c", (3.1, 6.1)), ("d", (0, 5.9))],
                   [("m1", "a", "b"), ("m2", "b", "c"), ("m3", "c", "d"), ("m4", "d", "a")],
                   constraints=[_k("o", "origin", point="a"), _k("mh", "horizontal", line="m1"),
                                _k("ml", "length", line="m1", value=5), _k("mv", "vertical", line="m4"),
                                _k("mz", "length", line="m4", value=6), _k("mt", "horizontal", line="m3"),
                                _k("mx", "coordinate", point="c", axis="x", value=3)])
    female = _sketch("sketch4", "XY", [("e", (5.1, 0)), ("f", (10.2, 0)), ("g", (9.9, 6.1)), ("h", (3.2, 5.8))],
                     [("f1", "e", "f"), ("f2", "f", "g"), ("f3", "g", "h"), ("f4", "h", "e")],
                     constraints=[_k("ex", "coordinate", point="e", axis="x", value=5),
                                  _k("ey", "coordinate", point="e", axis="y", value=0), _k("fh", "horizontal", line="f1"),
                                  _k("fl", "length", line="f1", value=5), _k("fv", "vertical", line="f2"),
                                  _k("fz", "length", line="f2", value=6), _k("ft", "horizontal", line="f3"),
                                  _k("hx", "coordinate", point="h", axis="x", value=3)])
    return _doc([male, _revolve("revolve2", "sketch1", "body3"), female, _revolve("revolve5", "sketch4", "body6")])


def tilted_box(normal, x_axis):
    """The worker tests' tilted box: a 20 x 10 rectangle on a workplane through (1, 2, 3) with this normal and
    x axis, extruded 5 mm along the normal (studio_cad_plc.cjs, "planar facets are exactly coplanar")."""
    return _doc([_rect("sketch1", "wp9", 0, 0, 20, 10, "a"), _extrude("extrude2", "sketch1", "body3", 5)],
                [dict(id="wp9", origin=[1, 2, 3], x_axis=list(x_axis), normal=list(normal))])
