# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D documents of the mesh check with the answer written by hand (test_solid_mesh_check.py): the rules their largest value may
get, and the lines along which the exact stress or heat flux has no upper limit, with the angles of material around them."""
from __future__ import annotations

import copy

E_STEEL, E_SOFT = (200e9, 0.3), (20e9, 0.3)
MECHANICAL = {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}, "soft": {"youngs_modulus": "20 GPa", "poisson_ratio": 0.3}}
THERMAL = {"steel": {"thermal_conductivity": "10 W/(m K)"}, "soft": {"thermal_conductivity": "1 W/(m K)"}}
BLOCK = (-5, 5, -5, 5, 0, 5)
PULL = {"x1": ["1 MPa", "0 Pa", "0 Pa"]}
ROLLERS = {"x0": "roller", "y0": "roller", "z0": "roller"}


def box(name, x, y, z, material):
    return {"name": name, "type": "box", "xmin": x[0], "xmax": x[1], "ymin": y[0], "ymax": y[1], "zmin": z[0], "zmax": z[1],
            "material": material}


def cylinder(name, r, z, material):
    return {"name": name, "type": "cylinder", "cx": 0, "cy": 0, "r": r, "zmin": z[0], "zmax": z[1], "material": material}


def sphere(name, r, z, material):
    return {"name": name, "type": "sphere", "cx": 0, "cy": 0, "cz": z, "r": r, "material": material}


def solid(features, size, domain=BLOCK, background="steel", check=True, **physics):
    """A document in mm, checked unless ``check`` is another value; None leaves the key out."""
    materials = THERMAL if physics["type"].startswith("thermal") else MECHANICAL
    used = {f["material"] for f in features} | {background}
    component = {"dimension": "3d", "length_unit": "mm", "features": copy.deepcopy(features), "background": {"material": background},
                 "domain": dict(zip(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"), domain))}
    return {"openphysics": "0.3", "name": "solid", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {m: copy.deepcopy(materials[m]) for m in ("steel", "soft") if m in used},
            "mesh": {"element_size": f"{size} mm"}, "physics": {"p": copy.deepcopy(physics)},
            "results": {} if check is None else {"mesh_check": check}}


def elastic(features, size, supports, traction, **more):
    return solid(features, size, type="mechanics.elasticity3d", supports=supports, traction=traction, **more)


def heat(features, size, **more):
    return solid(features, size, type="thermal.steady3d", **more)


def rectangle(x, y, z):
    """The four edges, as pairs of ends, of the rectangle that two of the three ranges span at one value of the third."""
    corners = [(a, b, c) for a in x for b in y for c in z]
    return [(p, q) for i, p in enumerate(corners) for q in corners[i + 1:] if sum(s != t for s, t in zip(p, q)) == 1]


ONE, TWO = [(90, "steel")], [(270, "steel")]
AROUND = [(90, "soft"), (270, "steel")]
CORNER = box("cut", (0, 5), (-5, 5), (2, 5), None)
ONCE, EITHER, ELSEWHERE = ("unbounded",), ("unbounded", "at_point"), ("elsewhere",)

#: name: (document, the rules allowed, [((end, end) in mm, [(angle, material), ...])])
DOCUMENTS = {
    "L prism": (elastic([CORNER], 1.2, {"z1": "fixed"}, {"x1": ["0 Pa", "0 Pa", "-1 MPa"]}), ONCE,
                [(((0, -5, 2), (0, 5, 2)), TWO), *((e, ONE) for e in rectangle((-5, 0), (-5, 5), (5,)))]),
    "L prism, thin": (elastic([box("cut", (-3, 5), (-5, 5), (1.5, 5), None)], 1.0, {"z1": "fixed"},
                              {"x1": ["0 Pa", "0 Pa", "-1 MPa"]}), ONCE,
                      [(((-3, -5, 1.5), (-3, 5, 1.5)), TWO), *((e, ONE) for e in rectangle((-5, -3), (-5, 5), (5,)))]),
    "clamped bar": (elastic([], 0.8, {"x0": "fixed"}, {"x1": ["0 Pa", "0 Pa", "-1 MPa"]}, domain=(0, 10, -1, 1, 0, 2)), ONCE,
                    [(e, ONE) for e in rectangle((0,), (-1, 1), (0, 2))]),
    "half a face held": (heat([box("half", (-5, 0), (-5, 5), (0, 1), "steel")], 1.2, prescribed_temperature={"half.z0": "300 K"},
                              heat_source_density="1e6 W/m^3"), ONCE, [(((0, -5, 0), (0, 5, 0)), [(180, "steel")])]),
    "inclusion": (elastic([box("i", (-2, 2), (-2, 2), (1, 4), "soft")], 1.2, ROLLERS, PULL), EITHER,
                  [(e, AROUND) for e in rectangle((-2, 2), (-2, 2), (1, 4))]),
    "two layers": (elastic([box("upper", (-5, 5), (-5, 5), (2.5, 5), "soft")], 1.2, {"x0": "fixed"}, PULL), EITHER,
                   [(((-5, -5, 0), (-5, 5, 0)), ONE), (((-5, -5, 0), (-5, -5, 2.5)), ONE), (((-5, 5, 0), (-5, 5, 2.5)), ONE),
                    (((-5, -5, 5), (-5, 5, 5)), [(90, "soft")]), (((-5, -5, 2.5), (-5, -5, 5)), [(90, "soft")]),
                    (((-5, 5, 2.5), (-5, 5, 5)), [(90, "soft")]), *((e, [(90, "steel"), (90, "soft")]) for e in
                                                                     rectangle((-5, 5), (-5, 5), (2.5,)))]),
    "spherical cavity": (elastic([sphere("cavity", 1, 2.5, None)], 0.9, ROLLERS, PULL), ELSEWHERE, []),
    "cylindrical hole": (elastic([cylinder("bore", 1, (0, 5), None)], 0.9, ROLLERS, PULL), ELSEWHERE, []),
    "roller on a re-entrant face": (elastic([CORNER], 1.2, {"cut.x0": "roller", "y0": "roller", "z0": "roller"},
                                            {"x0": ["-1 MPa", "0 Pa", "0 Pa"]}), ONCE, [(((0, -5, 2), (0, 5, 2)), TWO)]),
}
#: the edge of a circle: (its radius and height in mm, [(angle, material)])
SHAFT = (elastic([cylinder("wide", 2, (0, 4), "steel"), cylinder("narrow", 1, (4, 8), "steel")], 0.6, {"wide.bottom": "fixed"},
                 {"narrow.top": ["0 Pa", "0 Pa", "1 MPa"]}, domain=(-3, 3, -3, 3, 0, 8), background=None), ONCE,
         [(1, 4, TWO), (2, 0, ONE)])
