# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Documents of the axisymmetric EM kinds (test support): em.eddy_current_axisymmetric and em.tm0_axisymmetric.

Lengths are in mm in the documents; the reference cases follow the engine's registered cases
(tests/galerkin/eddy_current_axisymmetric_cases.py and tests/galerkin/test_axisymmetric_tm0_solver.py).
"""
import copy


def component(domain, features=(), background="air", boundary_tags=None, selections=None):
    comp = {"dimension": "axisymmetric", "length_unit": "mm",
            "domain": dict(zip(("xmin", "xmax", "ymin", "ymax"), domain)),
            "background": {"material": background}, "features": copy.deepcopy(list(features))}
    if boundary_tags:
        comp["boundary_tags"] = copy.deepcopy(boundary_tags)
    if selections:
        comp["selections"] = copy.deepcopy(selections)
    return comp


def document(physics, comp, materials, element_size, controls=None, name="axisymmetric em", results=None):
    mesh = {"element_size": element_size, "minimum_angle": "28 deg"}
    if controls:
        mesh["controls"] = copy.deepcopy(controls)
    doc = {"openphysics": "0.3", "name": name, "geometry": {"version": 1, "components": {"c": comp}},
           "materials": copy.deepcopy(materials), "physics": {"em": physics}, "mesh": mesh,
           "study": {"type": "single"}}
    if results is not None:
        doc["results"] = results
    return doc


# -- em.eddy_current_axisymmetric -------------------------------------------------------------------------

SIGMA = 5.8e7                         # S/m, the engine cases' copper
CYLINDER = dict(a=1.0, b=2.0, c=2.2, outer=3.0, h=0.5)     # mm


def rect(name, x, y, w, h, material):
    return {"name": name, "type": "rect", "x": x, "y": y, "w": w, "h": h, "material": material}


def cylinder(frequency, *, mu_r=1.0, element_size="0.1 mm", cylinder_size=None, turns=1):
    """X-E1: a conducting cylinder r < a in the winding b..c of height h (no flux walls)."""
    g = CYLINDER
    features = [rect("rod", 0.0, 0.0, g["a"], g["h"], "copper"),
                rect("winding", g["b"], 0.0, g["c"] - g["b"], g["h"], "wire")]
    materials = {"air": {"electrical_conductivity": "0 S/m"},
                 "copper": {"electrical_conductivity": f"{SIGMA!r} S/m", "relative_permeability": mu_r},
                 "wire": {"electrical_conductivity": "0 S/m"}}
    physics = {"type": "em.eddy_current_axisymmetric", "frequency": frequency,
               "coils": {"coil": {"region": "winding", "turn_count": turns}}}
    controls = [{"select": "rod", "element_size": cylinder_size}] if cylinder_size else None
    return document(physics, component((0.0, g["outer"], 0.0, g["h"]), features), materials, element_size, controls)


def two_coils(frequency, element_size="0.5 mm"):
    """Two coils (40 and 60 turns) over a copper plate in a box held at A = 0 (E3)."""
    features = [rect("plate", 0.0, 0.0, 10.0, 1.0, "copper"),
                rect("low", 2.0, 1.5, 1.0, 1.0, "wire"), rect("high", 2.0, 2.5, 1.0, 1.0, "wire")]
    materials = {"air": {}, "copper": {"electrical_conductivity": "3.5e7 S/m"}, "wire": {}}
    physics = {"type": "em.eddy_current_axisymmetric", "frequency": frequency,
               "coils": {"low": {"region": "low", "turn_count": 40}, "high": {"region": "high", "turn_count": 60}},
               "flux_walls": ["right", "bottom", "top"]}
    return document(physics, component((0.0, 12.0, -4.0, 8.0), features), materials, element_size)


# -- em.tm0_axisymmetric ----------------------------------------------------------------------------------

def coax_line(frequency, element_size, *, eps=1.0, mu=1.0, slab=None):
    """T1/T2: a coaxial line a = 0.2 mm, b = 0.5 mm, z in [0, 10] mm, ports bottom and top; ``slab`` is
    (z0, z1, eps) of a dielectric section."""
    def medium(e, m):
        out = {}
        if e != 1.0:
            out["relative_permittivity"] = {"re": e.real, "im": e.imag} if isinstance(e, complex) else e
        if m != 1.0:
            out["relative_permeability"] = m
        return out
    materials = {"line": medium(eps, mu)}
    features = []
    if slab is not None:
        z0, z1, e = slab
        materials["slab"] = medium(e, 1.0)
        features.append(rect("slab", 0.2, z0, 0.3, z1 - z0, "slab"))
    physics = {"type": "em.tm0_axisymmetric", "frequency": frequency, "ports": ["bottom", "top"]}
    return document(physics, component((0.2, 0.5, 0.0, 10.0), features, background="line"), materials,
                    element_size)


R1, R_OUT, GAP = 0.5, 5.0, 0.2       # mm, the radial line of T4


def radial_line(frequency, element_size, ports=("left", "right")):
    physics = {"type": "em.tm0_axisymmetric", "frequency": frequency, "ports": list(ports)}
    return document(physics, component((R1, R_OUT, 0.0, GAP), background="gap"), {"gap": {}}, element_size)


def open_flange(frequency, element_size):
    """T6: a coax 0.2-0.5 mm, z in [-2, 0] mm, opening through a conducting plane into a hemisphere of
    radius 3 mm; the background is void (a perfect conductor), the arc is the open boundary."""
    features = [{"name": "sky", "type": "circle", "cx": 0.0, "cy": 0.0, "r": 3.0, "material": "air"},
                rect("metal", 0.0, -2.0, 3.0, 2.0, None), rect("coax", 0.2, -2.0, 0.3, 2.0, "air")]
    tags = [{"tag": "arc", "select": {"boundary": "sky.boundary"}},
            {"tag": "feed", "select": {"boundary": "coax.bottom"}}]
    physics = {"type": "em.tm0_axisymmetric", "frequency": frequency, "ports": ["feed"], "open_boundary": "arc"}
    return document(physics, component((0.0, 3.0, -2.0, 3.0), features, background=None, boundary_tags=tags),
                    {"air": {}}, element_size)
