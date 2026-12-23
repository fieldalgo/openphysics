# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The documents of the 2D mesh check with the answer written by hand (test_region_mesh_check.py): the points where the exact
stress or heat flux has no upper limit, with the angles of material around them, and the rule their largest value must get."""
from __future__ import annotations

import copy
import math

STEEL, SOFT = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}, {"youngs_modulus": "20 GPa", "poisson_ratio": 0.3}
E_STEEL, E_SOFT = (200e9, 0.3), (20e9, 0.3)
CLAMPED = {"x": "0 mm", "y": "0 mm"}


def rect(name, x, y, w, h, material):
    return {"name": name, "type": "rect", "x": x, "y": y, "w": w, "h": h, "material": material}


def circle(name, x, y, r, material):
    return {"name": name, "type": "circle", "cx": x, "cy": y, "r": r, "material": material}


VOID = rect("gap", -10, -10, 20, 20, None)
CUT = rect("cut", 0, 0, 10, 10, None)


def regions(features, materials, size=1.0, box=(-10, 10, -10, 10), selections=None, **physics):
    """A region document in mm on ``box`` (steel where no feature is), checked."""
    component = {"dimension": "2d", "length_unit": "mm", "depth": None, "background": {"material": "steel"},
                 "domain": dict(zip(("xmin", "xmax", "ymin", "ymax"), box)), "features": copy.deepcopy(features),
                 **({"selections": selections} if selections else {})}
    return {"openphysics": "0.3", "name": "regions", "geometry": {"version": 1, "components": {"c": component}},
            "materials": copy.deepcopy(materials), "mesh": {"element_size": f"{size} mm"}, "results": {"mesh_check": True},
            "physics": {"p": copy.deepcopy(physics)}}


def elastic(features, held, load, soft=False, plane="strain", **more):
    return regions(features, {"steel": STEEL, **({"soft": SOFT} if soft else {})}, type="mechanics.elasticity2d", plane=plane,
                   prescribed_displacement=held, traction=load, **more)


def heat(features, soft=False, **more):
    """Conductivity 10 in "steel" and 1 in "soft"."""
    materials = {"steel": {"thermal_conductivity": "10 W/(m K)"},
                 **({"soft": {"thermal_conductivity": "1 W/(m K)"}} if soft else {})}
    return regions(features, materials, type="thermal.steady2d", **more)


def rectangle(cells, size=(1, 1), **physics):
    """A rectangle document in m, checked."""
    return {"openphysics": "0.3", "name": "rectangle", "materials": {}, "mesh": {"subdivision_count": list(cells)},
            "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": size[0], "ymin": 0, "ymax": size[1]}},
            "physics": {"p": copy.deepcopy(physics)}, "results": {"mesh_check": True}}


def heat_rectangle(cells, **physics):
    return rectangle(cells, type="thermal.steady2d", thermal_conductivity="1 W/(m K)",
                     prescribed_temperature={"left": "300 K"}, **physics)


def elastic_rectangle(cells, held, load, size=(1, 1), nu=0.3, plane="stress", **more):
    return rectangle(cells, size, type="mechanics.elasticity2d", plane=plane, youngs_modulus="200 GPa", poisson_ratio=nu,
                     prescribed_displacement=held, traction=load, **more)


def fillet(radius, arc):
    """An L part whose re-entrant corner at the origin has the ``radius`` (mm): a true arc, or 24 straight sides."""
    c = (radius, radius)
    round_ = [{"arc": {"center": list(c), "to": [0, radius], "ccw": False}}] if arc else [
        {"line": [c[0] - radius * math.sin(a), c[1] - radius * math.cos(a)]} for a in
        (math.pi / 2 * i / 24 for i in range(1, 24))] + [{"line": [0, radius]}]
    path = {"name": "cut", "type": "path", "material": None, "start": [10, 0], "segments": [
        {"line": [radius, 0]}, *round_, {"line": [0, 10]}, {"line": [10, 10]}, {"line": [10, 0]}]}
    return elastic([path], {"top": CLAMPED}, {"right": ["0 Pa", "-1 MPa"]}, size=0.5)


def crack(side):
    mouth, held = {"left": (["0 m", "0.5 m"], "bottom"), "bottom": (["0.5 m", "0 m"], "left")}[side]
    load = {"top": ["0 Pa", "1 MPa"]} if side == "left" else {"right": ["1 MPa", "0 Pa"]}
    return elastic_rectangle((16, 16), {held: CLAMPED}, load, plane="strain", edge_crack={
        "side": side, "mouth_position": mouth, "length": "0.25 m",
        "integration_annulus_radii": {"unit": "m", "values": [[0.1, 0.2]]}})


FLUX = {"inward_heat_flux": {"top": "100 W/m^2"}}
WARM = {"convection": {"top": {"heat_transfer_coefficient": "5 W/(m^2 K)", "ambient_temperature": "350 K"}}}
#: at a clamped end beside free sides: [(position, [(angle, material)])]
END = [((0, 0), [(90, "own")]), ((0, 1), [(90, "own")])]
_X = 1 + math.sqrt(3)                             # where the discs of radius 2 about x = -1 and 1 have the height 1

#: name: (document, the points where its largest value may be, all listed points: [(position in the document's unit, [(angle
#: in degrees, material), ...])]). The largest value has no limit.
UNBOUNDED = {
    "heat flux beside a fixed side, 8": (heat_rectangle((8, 8), **FLUX), [(0, 1)], [((0, 1), [(90, "own")])]),
    "heat flux beside a fixed side, 16 x 8": (heat_rectangle((16, 8), **FLUX), [(0, 1)], [((0, 1), [(90, "own")])]),
    "convection beside a fixed side, 8": (heat_rectangle((8, 8), **WARM), [(0, 1)], [((0, 1), [(90, "own")])]),
    "convection beside a fixed side, 16": (heat_rectangle((16, 16), **WARM), [(0, 1)], [((0, 1), [(90, "own")])]),
    "L bracket, wide": (elastic([rect("cut", 2, -4, 8, 14, None)], {"top": CLAMPED}, {"right": ["0 Pa", "-1 MPa"]}), [(2, -4)],
                        [((2, -4), [(270, "steel")]), ((-10, 10), [(90, "steel")]), ((2, 10), [(90, "steel")])]),
    "L bracket, thin": (elastic([rect("cut", -5, -6, 15, 16, None)], {"top": CLAMPED}, {"right": ["0 Pa", "-1 MPa"]}), [(-5, -6)],
                        [((-5, -6), [(270, "steel")]), ((-10, 10), [(90, "steel")]), ((-5, 10), [(90, "steel")])]),
    "edge crack, left": (crack("left"), [(0.25, 0.5)], [((0.25, 0.5), []), ((0, 0), [(90, "own")]), ((1, 0), [(90, "own")])]),
    "edge crack, bottom": (crack("bottom"), [(0.5, 0.25)], [((0.5, 0.25), []), *END]),
    "disc on a plate": (elastic([VOID, rect("plate", -10, -10, 20, 6, "steel"), circle("disc", 0, -4, 2, "steel")],
                                {"left": {"x": "0 mm"}, "bottom": {"y": "0 mm"}}, {"right": ["1 MPa", "0 Pa"]}, size=0.5),
                        [(-2, -4), (2, -4)], [((-2, -4), [(270, "steel")]), ((2, -4), [(270, "steel")])]),
    "two overlapping discs": (elastic([VOID, circle("a", -1, 0, 2, "steel"), circle("b", 1, 0, 2, "steel"),
                                       rect("hand", 2, -1, 8, 2, "steel"), rect("foot", -10, -1, 8, 2, "steel")],
                                      {"left": CLAMPED}, {"right": ["1 MPa", "0 Pa"]}, size=0.4),
                              [(x, y) for x in (-_X, 0, _X) for y in (-math.sqrt(3), -1, 1, math.sqrt(3))],
                              [*(((x, y), [(240, "steel")]) for x in (-_X, _X) for y in (-1, 1)),
                               *(((0, y), [(240, "steel")]) for y in (-math.sqrt(3), math.sqrt(3))),
                               *(((-10, y), [(90, "steel")]) for y in (-1, 1))]),
    "L part on two sliding faces": (elastic([CUT], {"wall": {"x": "0 mm"}, "floor": {"y": "0 mm"}}, {"left": ["-1 MPa", "0 Pa"]},
                                            selections={"wall": {"boundary": "cut.left"}, "floor": {"boundary": "cut.bottom"}}),
                                    [(0, 0)], [((0, 0), [(270, "steel")])]),
}


def strip(load=None):
    """A strip of two layers clamped at its left end, under a ``load`` at the right end or, without one, heated."""
    layer, more = [rect("layer", -10, 0, 20, 1, "soft")], dict(box=(-10, 10, -1, 1), size=0.25)
    if load is not None:
        return elastic(layer, {"left": CLAMPED}, {"right": load}, soft=True, **more)
    materials = {n: {**m, "thermal_conductivity": "10 W/(m K)", "linear_expansion_coefficient": a} for n, m, a in
                 (("steel", STEEL, "1e-5 1/K"), ("soft", SOFT, "2e-5 1/K"))}
    return regions(layer, materials, type="mechanics.thermoelastic2d", plane="strain", stress_free_temperature="300 K",
                   prescribed_displacement={"left": CLAMPED}, prescribed_temperature={"left": "400 K"}, **more)


STRIP_POINTS = [((-10, -1), [(90, "steel")]), ((-10, 1), [(90, "soft")]), ((-10, 0), [(90, "steel"), (90, "soft")]),
                ((10, 0), [(90, "soft"), (90, "steel")])]

