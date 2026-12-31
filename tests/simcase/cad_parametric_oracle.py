# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form solids of the CAD stage 3 acceptance corpus, independent of the code under test.

The corpus (``cad_parametric_cases.json``) writes every expected volume, face area and face
centroid by hand as an exact number of the form ``a/pi + b + c*pi + d*pi^2`` with rational
coefficients. This module recomputes them from the shape parameters alone, with elementary
formulas: rectangle and disc areas, prism and cylinder volumes, the lateral area pi*d*h of a
cylinder, Pappus's theorems for solids and surfaces of revolution (the torus 2*pi^2*R*r^2 and
4*pi^2*R*r), and the centroid 2r/pi of a half circle and of a half cylinder surface. It imports
nothing from simcase, Studio or the CAD worker.

It also counts the degrees of freedom of a sketch from its entities and constraint kinds, as an
independent check on the diagnostics the corpus expects.
"""
from fractions import Fraction
import re


class Pi:
    """An exact number sum(c[k] * pi**k) for k in -1..2, with rational coefficients."""

    __slots__ = ("c",)

    def __init__(self, terms=None):
        self.c = {k: Fraction(v) for k, v in (terms or {}).items() if Fraction(v) != 0}

    @classmethod
    def of(cls, value):
        if isinstance(value, Pi):
            return value
        if isinstance(value, str):
            return parse(value)
        if isinstance(value, float):
            raise TypeError("exact values are written as integers or strings, not floats")
        return cls({0: value})

    def __add__(self, other):
        other, out = Pi.of(other), dict(self.c)
        for k, v in other.c.items():
            out[k] = out.get(k, 0) + v
        return Pi(out)

    __radd__ = __add__

    def __neg__(self):
        return Pi({k: -v for k, v in self.c.items()})

    def __sub__(self, other):
        return self + (-Pi.of(other))

    def __rsub__(self, other):
        return Pi.of(other) - self

    def __mul__(self, other):
        other, out = Pi.of(other), {}
        for i, a in self.c.items():
            for j, b in other.c.items():
                out[i + j] = out.get(i + j, 0) + a * b
        if any(k not in (-1, 0, 1, 2) for k, v in out.items() if v):
            raise ValueError("outside the corpus number form")
        return Pi(out)

    __rmul__ = __mul__

    def __truediv__(self, other):
        """Division by a rational, or by a single power of pi times a rational."""
        other = Pi.of(other)
        if len(other.c) != 1:
            raise ValueError("division by a sum is not closed in the corpus number form")
        (k, v), = other.c.items()
        return self * Pi({-k: 1 / v})

    def __rtruediv__(self, other):
        return Pi.of(other) / self

    def __eq__(self, other):
        try:
            return self.c == Pi.of(other).c
        except (TypeError, ValueError):
            return NotImplemented

    def __hash__(self):
        return hash(tuple(sorted(self.c.items())))

    def rational(self):
        return set(self.c) <= {0}

    def __float__(self):
        import math
        return sum(float(v) * math.pi ** k for k, v in self.c.items())

    def __repr__(self):
        return f"Pi({format_pi(self)!r})"


PI = Pi({1: 1})
_TERM = re.compile(r"\s*([+-]?)\s*(\d+(?:/\d+)?)?\s*(\*?\s*pi(?:\^(2))?|/\s*pi)?\s*")


def parse(text):
    """Parse '4800 - 96*pi', '-10/pi', '1000*pi^2', '445/38', 'pi' into a Pi."""
    out, pos, text = {}, 0, text.strip()
    if not text:
        raise ValueError("empty number")
    while pos < len(text):
        m = _TERM.match(text, pos)
        if not m or m.end() == pos or not (m.group(2) or m.group(3)):
            raise ValueError(f"cannot parse {text!r} at {pos}")
        sign = -1 if m.group(1) == "-" else 1
        if pos and not m.group(1):
            raise ValueError(f"missing sign in {text!r}")
        coeff = Fraction(m.group(2)) if m.group(2) else Fraction(1)
        power = 0
        if m.group(3):
            power = -1 if m.group(3).lstrip().startswith("/") else (2 if m.group(4) else 1)
        out[power] = out.get(power, 0) + sign * coeff
        pos = m.end()
    return Pi(out)


def format_pi(value):
    """The corpus spelling of a number, e.g. '4800 - 96*pi' (for messages)."""
    names = {-1: "/pi", 0: "", 1: "*pi", 2: "*pi^2"}
    text = ""
    for k in (0, 1, 2, -1):
        v = value.c.get(k)
        if v:
            body = names[k][1:] if abs(v) == 1 and k > 0 else str(abs(v)) + names[k]
            text += (" - " if v < 0 else " + ") + body
    if not text:
        return "0"
    return text[3:] if text.startswith(" + ") else "-" + text[3:]


# ---- faces ----------------------------------------------------------------------------------

def face(surface, area, centroid):
    return {"surface": surface, "area": Pi.of(area),
            "centroid": [None if c is None else Pi.of(c) for c in centroid]}


def composite(surface, parts):
    """A planar face made of signed parts [(sign, area, centroid)]. Its centroid is the
    area-weighted mean when that mean is exact in the corpus number form, else unspecified."""
    area = sum((Pi.of(a) * s for s, a, _ in parts), Pi())
    centroid = []
    for i in range(3):
        moment = sum((Pi.of(a) * Pi.of(c[i]) * s for s, a, c in parts), Pi())
        centroid.append(_ratio(moment, area))
    return face(surface, area, centroid)


def _ratio(num, den):
    """num / den when it is rational (num a rational multiple of den), else None."""
    if not num.c:
        return Pi()
    keys = set(num.c) | set(den.c)
    ratios = {num.c.get(k, 0) / den.c[k] if den.c.get(k) else None for k in keys}
    if len(ratios) == 1 and None not in ratios:
        return Pi.of(ratios.pop())
    return None


def frame(plane):
    """(origin, x axis, y axis) of a sketch plane, as exact vectors in mm."""
    if isinstance(plane, str):
        return {"XY": ((0, 0, 0), (1, 0, 0), (0, 1, 0)),
                "YZ": ((0, 0, 0), (0, 1, 0), (0, 0, 1)),
                "ZX": ((0, 0, 0), (0, 0, 1), (1, 0, 0))}[plane]
    origin, x, n = plane["origin"], plane["x_axis"], plane["normal"]
    y = (n[1] * x[2] - n[2] * x[1], n[2] * x[0] - n[0] * x[2], n[0] * x[1] - n[1] * x[0])
    return tuple(origin), tuple(x), y


def normal(plane):
    o, x, y = frame(plane)
    return (x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0])


def place(plane, u, v, w=0):
    """World point of sketch coordinates (u, v) moved by w along the plane normal."""
    o, x, y = frame(plane)
    n = normal(plane)
    return [Pi.of(o[i]) + Pi.of(u) * x[i] + Pi.of(v) * y[i] + Pi.of(w) * n[i] for i in range(3)]


def box_faces(prefix, plane, x0, y0, w, h, depth, w0=0):
    """Faces of a rectangle [x0, x0+w] x [y0, y0+h] on ``plane`` extruded by ``depth`` along the
    normal from offset w0. Lines: bottom (y = y0), right (x = x0+w), top, left."""
    x0, y0, w, h, d = (Fraction(v) for v in (x0, y0, w, h, depth))
    cx, cy, mid = x0 + w / 2, y0 + h / 2, Fraction(w0) + d / 2
    return {
        f"{prefix}/start": face("plane", w * h, place(plane, cx, cy, w0)),
        f"{prefix}/end": face("plane", w * h, place(plane, cx, cy, Fraction(w0) + d)),
        f"{prefix}/side/bottom": face("plane", w * d, place(plane, cx, y0, mid)),
        f"{prefix}/side/right": face("plane", h * d, place(plane, x0 + w, cy, mid)),
        f"{prefix}/side/top": face("plane", w * d, place(plane, cx, y0 + h, mid)),
        f"{prefix}/side/left": face("plane", h * d, place(plane, x0, cy, mid)),
    }


def solid(volume, faces, **extra):
    return {"volume": Pi.of(volume), "faces": faces, **extra}


def rename_sides(faces, prefix, names):
    """Map the generic line names of box_faces onto a sketch's own line IDs."""
    out = {}
    for label, f in faces.items():
        for generic, own in names.items():
            if label == f"{prefix}/side/{generic}":
                label = f"{prefix}/side/{own}"
                break
        out[label] = f
    return out


# ---- shape families -------------------------------------------------------------------------

def box(p):
    """A rectangle extruded on a built-in or explicit plane."""
    faces = box_faces(p["prefix"], p.get("plane", "XY"), p.get("x0", 0), p.get("y0", 0),
                      p["width"], p["height"], p["depth"])
    return solid(Fraction(p["width"]) * p["height"] * p["depth"],
                 rename_sides(faces, p["prefix"], p.get("lines", {})))


def cylinder(p):
    r, d, pre = Fraction(p["diameter"]) / 2, Fraction(p["depth"]), p["prefix"]
    cx, cy = p.get("centre", (0, 0))
    return solid(r * r * d * PI, {
        f"{pre}/start": face("plane", r * r * PI, (cx, cy, 0)),
        f"{pre}/end": face("plane", r * r * PI, (cx, cy, d)),
        f"{pre}/side/{p['circle']}": face("cylinder", 2 * r * d * PI, (cx, cy, d / 2)),
    })


def plate_with_holes(p):
    """Plate w x h x t on XY at the origin with holes drilled from the top cap, each
    {"prefix", "point", "centre", "diameter", "depth"} with depth "through" or a blind depth
    (flat floor). Faces are labelled <prefix>/wall/<point> and <prefix>/floor/<point>."""
    w, h, t = (Fraction(p[k]) for k in ("width", "height", "thickness"))
    pre = p["prefix"]
    faces = box_faces(pre, "XY", 0, 0, w, h, t)
    top, bottom, holes, removed = [(1, w * h, (w / 2, h / 2, t))], [(1, w * h, (w / 2, h / 2, 0))], {}, Pi()
    for hole in p["holes"]:
        cx, cy = (Fraction(v) for v in hole["centre"])
        r = Fraction(hole["diameter"]) / 2
        through = hole["depth"] == "through"
        hd = t if through else Fraction(hole["depth"])
        disc = r * r * PI
        top.append((-1, disc, (cx, cy, t)))
        if through:
            bottom.append((-1, disc, (cx, cy, 0)))
        else:
            faces[f"{hole['prefix']}/floor/{hole['point']}"] = face("plane", disc, (cx, cy, t - hd))
        faces[f"{hole['prefix']}/wall/{hole['point']}"] = face("cylinder", 2 * r * hd * PI, (cx, cy, t - hd / 2))
        holes[f"{hole['prefix']}/{hole['point']}"] = {"diameter": 2 * r, "depth": hd, "wall_area": Pi.of(2 * r * hd) * PI,
                             "removed_volume": disc * hd}
        removed = removed + disc * hd
    faces[f"{pre}/end"] = composite("plane", top)
    faces[f"{pre}/start"] = composite("plane", bottom)
    return solid(w * h * t - removed, faces, holes=holes)


def pocket(p):
    """Plate w x h x t with a rectangular pocket cut from the top cap: corner (px, py), size
    pw x ph, depth pd. pd = t is a through cut. A pocket with py < 0 breaks out through the side
    of line bottom: its wall at y = py lies outside the plate and gives no face, and the side of
    bottom loses a notch but stays one face."""
    w, h, t = (Fraction(p[k]) for k in ("width", "height", "thickness"))
    px, py, pw, ph, pd = (Fraction(p[k]) for k in ("px", "py", "pw", "ph", "pd"))
    pre, cut, lines = p["prefix"], p["cut"], p["lines"]
    y0 = max(py, Fraction(0))  # the part of the pocket inside the plate
    inside, cx, cy = pw * (py + ph - y0), px + pw / 2, (y0 + py + ph) / 2
    faces = box_faces(pre, "XY", 0, 0, w, h, t)
    faces[f"{pre}/end"] = composite("plane", [(1, w * h, (w / 2, h / 2, t)), (-1, inside, (cx, cy, t))])
    walls = box_faces(cut, "XY", px, y0, pw, py + ph - y0, pd, t - pd)
    for generic, own in lines.items():
        if generic == "bottom" and py < 0:
            continue
        faces[f"{cut}/side/{own}"] = walls[f"{cut}/side/{generic}"]
    if py < 0:
        faces[f"{pre}/side/bottom"] = composite("plane", [(1, w * t, (w / 2, 0, t / 2)),
                                                          (-1, pw * pd, (cx, 0, t - pd / 2))])
    if pd == t:
        faces[f"{pre}/start"] = composite("plane", [(1, w * h, (w / 2, h / 2, 0)), (-1, inside, (cx, cy, 0))])
    else:
        faces[f"{cut}/end"] = face("plane", inside, (cx, cy, t - pd))
    return solid(w * h * t - inside * pd, faces)


def slot(p):
    """Two half discs of radius r at (0, 0) and (L, 0) joined by tangent lines, extruded."""
    L, r, d, pre = Fraction(p["length"]), Fraction(p["radius"]), Fraction(p["depth"]), p["prefix"]
    cap = 2 * r * L + r * r * PI
    names = p["curves"]
    return solid(cap * d, {
        f"{pre}/start": face("plane", cap, (L / 2, 0, 0)),
        f"{pre}/end": face("plane", cap, (L / 2, 0, d)),
        f"{pre}/side/{names['bottom']}": face("plane", L * d, (L / 2, -r, d / 2)),
        f"{pre}/side/{names['top']}": face("plane", L * d, (L / 2, r, d / 2)),
        f"{pre}/side/{names['right_arc']}": face("cylinder", r * d * PI, (L + 2 * r / PI, 0, d / 2)),
        f"{pre}/side/{names['left_arc']}": face("cylinder", r * d * PI, (-2 * r / PI, 0, d / 2)),
    })


def revolve_rectangle(p):
    """Rectangle r1 <= x <= r2, 0 <= y <= H on XY, revolved about the sketch y axis (world +Y)
    counterclockwise by ``angle`` degrees (360, 180 or another angle). r1 = 0 touches the axis,
    whose line sweeps no face. Lines: inner (x = r1), bottom (y = 0), outer (x = r2), top.
    ``sense`` -1 turns the other way (an axis directed along -Y, or a flipped revolve): every
    centroid's z changes sign."""
    r1, r2, H, ang = (Fraction(p[k]) for k in ("r1", "r2", "height", "angle"))
    pre, names = p["prefix"], p["lines"]
    t = ang / 360  # fraction of a full turn
    ring = (r2 * r2 - r1 * r1) * t * PI
    faces = {}

    def off_axis(radius_term):
        """Centroid (x, z) of a sector of the turn, at distance k from the axis."""
        if t == 1:
            return 0, 0
        if t == Fraction(1, 2):  # the half turn sweeps x -> -x through -z
            return 0, -radius_term
        return None, None

    # planar annular sectors at y = 0 and y = H; centroid distance 4(r2^3-r1^3)/(3 pi (r2^2-r1^2))
    k_ring = Fraction(4) * (r2 ** 3 - r1 ** 3) / (3 * (r2 * r2 - r1 * r1)) / PI
    x, z = off_axis(k_ring)
    faces[f"{pre}/side/{names['bottom']}"] = face("plane", ring, (x, 0, z))
    faces[f"{pre}/side/{names['top']}"] = face("plane", ring, (x, H, z))
    for key, radius in (("outer", r2), ("inner", r1)):
        if radius == 0:
            continue  # a line on the axis sweeps no face
        x, z = off_axis(2 * radius / PI)
        faces[f"{pre}/side/{names[key]}"] = face("cylinder", 2 * radius * H * t * PI, (x, H / 2, z))
    if t != 1:
        mid = (r1 + r2) / 2
        faces[f"{pre}/start"] = face("plane", (r2 - r1) * H, (mid, H / 2, 0))
        end = {Fraction(1, 2): (-mid, H / 2, 0), Fraction(1, 4): (0, H / 2, -mid)}.get(t, (None, H / 2, None))
        faces[f"{pre}/end"] = face("plane", (r2 - r1) * H, end)
    if p.get("sense", 1) == -1:  # the turn runs the other way about +Y: mirror z
        faces = {k: {**f, "centroid": [f["centroid"][0], f["centroid"][1],
                                       None if f["centroid"][2] is None else -f["centroid"][2]]}
                 for k, f in faces.items()}
    return solid(ring * H, faces)


def torus(p):
    R, r = Fraction(p["centre_x"]), Fraction(p["diameter"]) / 2
    return solid(2 * R * r * r * PI * PI,
                 {f"{p['prefix']}/side/{p['circle']}": face("torus", 4 * R * r * PI * PI, (0, 0, 0))})


def boss(p):
    """Box w x w x t with a circle of diameter dia at (c, c) on its top cap, extruded by bd:
    join (a boss), cut (a blind cylindrical pocket from the top) or, with ``intersect``, the
    box intersected with a cylinder that spans it in z."""
    w, t, c = Fraction(p["width"]), Fraction(p["thickness"]), Fraction(p["centre"])
    r, bd = Fraction(p["diameter"]) / 2, Fraction(p.get("boss_depth", 0))
    pre, feat, circ, op = p["prefix"], p["feature"], p["circle"], p["operation"]
    disc = r * r * PI
    if op == "intersect":
        return solid(disc * t, {
            f"{pre}/start": face("plane", disc, (c, c, 0)),
            f"{pre}/end": face("plane", disc, (c, c, t)),
            f"{feat}/side/{circ}": face("cylinder", 2 * r * t * PI, (c, c, t / 2)),
        })
    faces = box_faces(pre, "XY", 0, 0, w, w, t)
    faces[f"{pre}/end"] = composite("plane", [(1, w * w, (c, c, t)), (-1, disc, (c, c, t))])
    sign = 1 if op == "join" else -1
    faces[f"{feat}/side/{circ}"] = face("cylinder", 2 * r * bd * PI, (c, c, t + sign * bd / 2))
    faces[f"{feat}/end"] = face("plane", disc, (c, c, t + sign * bd))
    return solid(w * w * t + sign * disc * bd, faces)


def two_boxes(p):
    """Box A [0, a]^2 x [0, t] (body of ``pre_a``) and box B [b0, b0+b]^2 x [0, t] (``pre_b``),
    b0 < a < b0 + b, combined by union, cut (A - B) or intersect. A union merges the coplanar caps of A and B
    into one face with both sources (labels '?caps:start' and '?caps:end'). A cut or intersect
    keeps the source of A, the operand named in ``body``, on caps where both operands' caps
    coincide. Every side keeps the source of the box it came from."""
    a, b0, b, t = (Fraction(p[k]) for k in ("a", "b0", "b", "t"))
    A, B, op, bl = p["pre_a"], p["pre_b"], p["operation"], p["b_lines"]
    b1, ov = b0 + b, a - b0  # far corner of B and the overlap width
    mid = t / 2

    def side(label, length, centre):
        return label, face("plane", length * t, (*centre, mid))

    if op == "intersect":
        cap = ov * ov
        centre = (b0 + ov / 2, b0 + ov / 2)
        faces = dict([side(f"{A}/side/right", ov, (a, b0 + ov / 2)), side(f"{A}/side/top", ov, (b0 + ov / 2, a)),
                      side(f"{B}/side/{bl['left']}", ov, (b0, b0 + ov / 2)), side(f"{B}/side/{bl['bottom']}", ov, (b0 + ov / 2, b0))])
        faces[f"{A}/start"] = face("plane", cap, (*centre, 0))
        faces[f"{A}/end"] = face("plane", cap, (*centre, t))
        return solid(cap * t, faces)
    parts_a, parts_b, parts_o = (a * a, (a / 2, a / 2)), (b * b, (b0 + b / 2, b0 + b / 2)), (ov * ov, (b0 + ov / 2, b0 + ov / 2))
    if op == "union":
        signed = [(1, *parts_a), (1, *parts_b), (-1, *parts_o)]
        faces = dict([side(f"{A}/side/bottom", a, (a / 2, 0)), side(f"{A}/side/left", a, (0, a / 2)),
                      side(f"{A}/side/right", b0, (a, b0 / 2)), side(f"{A}/side/top", b0, (b0 / 2, a)),
                      side(f"{B}/side/{bl['bottom']}", b1 - a, ((a + b1) / 2, b0)), side(f"{B}/side/{bl['left']}", b1 - a, (b0, (a + b1) / 2)),
                      side(f"{B}/side/{bl['right']}", b, (b1, b0 + b / 2)), side(f"{B}/side/{bl['top']}", b, (b0 + b / 2, b1))])
        names = ("?caps:start", "?caps:end")
    else:  # cut: A - B
        signed = [(1, *parts_a), (-1, *parts_o)]
        faces = dict([side(f"{A}/side/bottom", a, (a / 2, 0)), side(f"{A}/side/left", a, (0, a / 2)),
                      side(f"{A}/side/right", b0, (a, b0 / 2)), side(f"{A}/side/top", b0, (b0 / 2, a)),
                      side(f"{B}/side/{bl['left']}", ov, (b0, b0 + ov / 2)), side(f"{B}/side/{bl['bottom']}", ov, (b0 + ov / 2, b0))])
        names = (f"{A}/start", f"{A}/end")
    for name, z in zip(names, (0, t)):
        faces[name] = composite("plane", [(s, area, (*c, z)) for s, area, c in signed])
    area = faces[names[0]]["area"]
    return solid(area * t, faces)


def side_hole(p):
    """Plate w x h x t on XY with a through hole of diameter dia drilled from the side face of
    line bottom (y = 0) at (x, z) = (hx, hz), along +Y through the plate."""
    w, h, t = (Fraction(p[k]) for k in ("width", "height", "thickness"))
    hx, hz, r = Fraction(p["hx"]), Fraction(p["hz"]), Fraction(p["diameter"]) / 2
    pre, hole, point = p["prefix"], p["hole"], p["point"]
    disc = r * r * PI
    faces = box_faces(pre, "XY", 0, 0, w, h, t)
    faces[f"{pre}/side/bottom"] = composite("plane", [(1, w * t, (w / 2, 0, t / 2)), (-1, disc, (hx, 0, hz))])
    faces[f"{pre}/side/top"] = composite("plane", [(1, w * t, (w / 2, h, t / 2)), (-1, disc, (hx, h, hz))])
    faces[f"{hole}/wall/{point}"] = face("cylinder", 2 * r * h * PI, (hx, h / 2, hz))
    return solid(w * h * t - disc * h, faces,
                 holes={f"{hole}/{point}": {"diameter": 2 * r, "depth": h, "wall_area": Pi.of(2 * r * h) * PI,
                               "removed_volume": disc * h}})


def joined_boxes(p):
    """Box A [0, a] x [0, h] x [0, t] joined with box B [a, a + b] x [0, h] x [0, t] by a later
    extrusion: one box (a + b) x h x t. The coplanar caps and the coplanar sides of lines bottom
    and top merge ('?merged:start', '?merged:end', '?merged:bottom', '?merged:top'); A's side
    of line left and B's side of line right keep their sources; A's right and B's left vanish."""
    a, b, h, t = (Fraction(p[k]) for k in ("a", "b", "h", "t"))
    A, B = p["pre_a"], p["pre_b"]
    L = a + b
    faces = {
        "?merged:start": face("plane", L * h, (L / 2, h / 2, 0)),
        "?merged:end": face("plane", L * h, (L / 2, h / 2, t)),
        "?merged:bottom": face("plane", L * t, (L / 2, 0, t / 2)),
        "?merged:top": face("plane", L * t, (L / 2, h, t / 2)),
        f"{A}/side/{p['left']}": face("plane", h * t, (0, h / 2, t / 2)),
        f"{B}/side/{p['right']}": face("plane", h * t, (L, h / 2, t / 2)),
    }
    return solid(L * h * t, faces)


def strip_cut(p):
    """Plate w x h x t on XY with a strip x0 <= x <= x0 + sw across the whole height cut from the
    start cap up to z = sd (sd < t): the start cap falls into two pieces ('?start:0' for
    x < x0, '?start:1'), the cut's side lines at x = x0 and x0 + sw give the walls, its end cap
    the ceiling, and the sides of lines bottom and top lose the notch but stay one face each."""
    w, h, t = (Fraction(p[k]) for k in ("width", "height", "thickness"))
    x0, sw, sd = Fraction(p["x0"]), Fraction(p["sw"]), Fraction(p["sd"])
    pre, cut, walls = p["prefix"], p["cut"], p["walls"]
    faces = box_faces(pre, "XY", 0, 0, w, h, t)
    del faces[f"{pre}/start"]
    faces["?start:0"] = face("plane", x0 * h, (x0 / 2, h / 2, 0))
    faces["?start:1"] = face("plane", (w - x0 - sw) * h, ((x0 + sw + w) / 2, h / 2, 0))
    for line, y in (("bottom", 0), ("top", h)):
        faces[f"{pre}/side/{line}"] = composite("plane", [(1, w * t, (w / 2, y, t / 2)),
                                                          (-1, sw * sd, (x0 + sw / 2, y, sd / 2))])
    faces[f"{cut}/side/{walls[0]}"] = face("plane", h * sd, (x0, h / 2, sd / 2))
    faces[f"{cut}/side/{walls[1]}"] = face("plane", h * sd, (x0 + sw, h / 2, sd / 2))
    faces[f"{cut}/end"] = face("plane", sw * h, (x0 + sw / 2, h / 2, sd))
    return solid(w * h * t - sw * h * sd, faces)


def two_bodies(p):
    """Two separate bodies, each a corpus geometry spec {"shape", "params"}: for example a base
    and a box made on a plane attached to one of the base's faces."""
    base, top = measure(p["base"]), measure(p["top"])
    return {"bodies": {p["base_body"]: base["volume"], p["top_body"]: top["volume"]},
            "volume": base["volume"] + top["volume"], "faces": {**base["faces"], **top["faces"]}}


SHAPES = {f.__name__: f for f in (box, cylinder, plate_with_holes, pocket, slot, revolve_rectangle, torus,
                                   boss, two_boxes, side_hole, joined_boxes, strip_cut, two_bodies)}


def measure(spec):
    """Volume, faces (and holes or bodies) of a corpus geometry spec {"shape", "params"}."""
    return SHAPES[spec["shape"]](spec["params"])


# ---- sketch degrees of freedom --------------------------------------------------------------

#: degrees of freedom each constraint kind removes (contract section 5), counted independently
WEIGHT = {"fixed": 2, "origin": 2, "coincident": 2, "point_on": 1, "midpoint": 2, "horizontal": 1,
          "vertical": 1, "parallel": 1, "perpendicular": 1, "equal": 1, "tangent": 1, "concentric": 2,
          "length": 1, "coordinate": 1, "distance": 1, "radius": 1, "diameter": 1, "angle": 1}


def counted_dof(sketch):
    """2 per point, 1 per circle radius, minus 1 per arc (its end stays on its radius), minus each
    constraint's weight. Equals the solver's count when no constraint is redundant or conflicting."""
    return (2 * len(sketch["points"]) + len(sketch.get("circles", [])) - len(sketch.get("arcs", []))
            - sum(WEIGHT[c["kind"]] for c in sketch["constraints"]))


# ---- compatibility --------------------------------------------------------------------------

def upgrade_v4(doc):
    """Contract section 12: version 4 -> 5. version 5; each sketch gains empty arcs and circles;
    each extrusion gains operation new and flip false; nothing else changes."""
    import copy
    out = copy.deepcopy(doc)
    out["version"] = 5
    commands = []
    for c in out["commands"]:
        if c["op"] == "sketch":
            c = {**c, "arcs": c.get("arcs", []), "circles": c.get("circles", [])}
            keys = ["op", "id", "plane", "points", "lines", "arcs", "circles", "constraints"]
            c = {k: c[k] for k in keys}
        elif c["op"] == "extrude":
            c = {"op": "extrude", "id": c["id"], "sketch": c["sketch"], "body": c["body"],
                 "operation": c.get("operation", "new"), "depth": c["depth"], "flip": c.get("flip", False)}
        commands.append(c)
    out["commands"] = commands
    return out


def upgrade_v5(doc):
    """cad_document_v6.md section 11: version 5 -> 6. version 6; empty materials, bodies and
    interfaces inserted after commands and before conditions; nothing else changes."""
    import copy
    out = {}
    for key, value in doc.items():
        if key == "conditions":
            out.update(materials=[], bodies=[], interfaces=[])
        out[key] = copy.deepcopy(value)
    out["version"] = 6
    return out


def upgrade_v6(doc):
    """cad_document_v7.md section 11: version 6 -> 7. version 7; an empty files list inserted after
    next_id and before workplanes; nothing else changes."""
    import copy
    out = {}
    for key, value in doc.items():
        if key == "workplanes":
            out["files"] = []
        out[key] = copy.deepcopy(value)
    out["version"] = 7
    return out


def upgrade_v7(doc):
    """cad_document_v8.md section 9: version 7 -> 8. version 8; nothing else changes."""
    import copy
    out = copy.deepcopy(doc)
    out["version"] = 8
    return out


def upgrade_v8(doc):
    """cad_document_v9.md section 9: version 8 -> 9. version 9; nothing else changes."""
    import copy
    out = copy.deepcopy(doc)
    out["version"] = 9
    return out


def upgrade_v9(doc):
    """cad_document_v10.md section 12: version 9 -> 10. version 10; an empty studies list appended
    after conditions; nothing else changes."""
    import copy
    out = copy.deepcopy(doc)
    out["version"] = 10
    out["studies"] = []
    return out


def upgrade_v10(doc):
    """cad_document_v11.md section 12: version 10 -> 11. version 11; nothing else changes."""
    import copy
    out = copy.deepcopy(doc)
    out["version"] = 11
    return out


def upgrade_v11(doc):
    """cad_document_v12.md section 12: version 11 -> 12. version 12; nothing else changes."""
    import copy
    out = copy.deepcopy(doc)
    out["version"] = 12
    return out


def upgrade_v12(doc):
    """cad_document_v13.md section 12: version 12 -> 13, a part document. version 13; nothing else changes."""
    import copy
    out = copy.deepcopy(doc)
    out["version"] = 13
    return out


def upgrade_v13(doc):
    """cad_document_v14.md section 12: version 13 -> 14, a part document or an assembly keeps its kind; nothing
    else changes."""
    import copy
    out = copy.deepcopy(doc)
    out["version"] = 14
    return out


def upgrade_v14(doc):
    """cad_document_v15.md section 12: version 14 -> 15, a part document or an assembly keeps its kind; nothing
    else changes."""
    import copy
    out = copy.deepcopy(doc)
    out["version"] = 15
    return out


def upgrade_v15(doc):
    """cad_document_v16.md section 11: version 15 -> 16, a part document or an assembly keeps its kind; nothing
    else changes."""
    import copy
    out = copy.deepcopy(doc)
    out["version"] = 16
    return out


def upgrade_v16(doc):
    """cad_document_v17.md section 1: version 16 -> 17, a part document or an assembly keeps its kind; nothing
    else changes."""
    import copy
    out = copy.deepcopy(doc)
    out["version"] = 17
    return out
