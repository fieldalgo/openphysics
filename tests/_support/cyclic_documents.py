# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Documents of wheel sectors for the acceptance tests of mechanics.cyclic_modes3d (unshipped test support)."""
import math

import numpy as np

YOUNG, POISSON, DENSITY, EXPANSION = 2e11, 0.3, 7850.0, 1.2e-5


def points_about(at, start, digits):
    """(radius, angle in the sector) -> document coordinates in mm."""
    return lambda r, angle: [round(float(at[0] + r * math.cos(start + angle)), digits), round(float(at[1] + r * math.sin(start + angle)), digits)]


def band(place, inner, outer, pitch, chords):
    """A polygon from the start to the end of the sector between two radii (the axis itself for ``inner`` 0)."""
    rim = [place(outer, pitch * i / chords) for i in range(chords + 1)]
    return rim + ([place(inner, pitch * i / chords) for i in range(chords, -1, -1)] if inner else [place(0.0, 0.0)])


def geometry(features, layers, at=(0.0, 0.0), reach=160.0, tags=()):
    low, high = np.floor(np.subtract(at, reach)), np.ceil(np.add(at, reach))
    domain = {"xmin": float(low[0]), "xmax": float(high[0]), "ymin": float(low[1]), "ymax": float(high[1])}
    height = round(sum(layer["thickness"] for layer in layers), 6)
    return {"version": 1, "components": {
        "plan": {"dimension": "2d", "depth": None, "length_unit": "mm", "domain": domain, "background": {"material": None}, "features": features,
                 "boundary_tags": list(tags)},
        "sector": {"dimension": "3d", "length_unit": "mm", "domain": {**domain, "zmin": 0, "zmax": height}, "background": {"material": None},
                   "features": [{"name": "sector", "type": "layers", "z0": 0, "layers": layers}]}}}


def wheel(count, *, start=0.0, outer=100.0, inner=20.0, at=(0.0, 0.0), layers=((10.0, True, True), (15.0, True, False)), chords=None, blade=True,
          digits=9, size="14 mm", order=1, **physics):
    """A hub with a blade in the middle of the sector; ``layers`` are (thickness in mm, with blade, with hub). Tags: bore, rim."""
    pitch = 2 * math.pi / count
    chords = chords or max(1, math.ceil(pitch * outer / 10))
    place = points_about(at, start, digits)
    features = [{"name": "hub", "type": "polygon", "points": band(place, inner, outer, pitch, chords), "material": "steel"}]
    if blade:
        corners = ((0.5, 0.35), (0.9, 0.35), (0.9, 0.6), (0.5, 0.6))
        features.append({"name": "blade", "type": "polygon", "points": [place(r * outer, a * pitch) for r, a in corners], "material": "steel"})
    rows = [{"name": f"l{i}", "thickness": t, "footprint": "plan", "map": {"hub": "steel" if hub else None, **({"blade": "steel" if fan else None} if blade else {})}}
            for i, (t, fan, hub) in enumerate(layers)]
    tags = [{"tag": "rim", "select": {"boundary": {"any": [f"hub.e{i + 1}" for i in range(chords)]}}}]
    if inner:
        tags.append({"tag": "bore", "select": {"boundary": {"any": [f"hub.e{chords + 2 + i}" for i in range(chords)]}}})
    return {"openphysics": "0.3", "name": "wheel", "geometry": geometry(features, rows, at, 1.6 * outer, tags),
            "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3",
                                    "linear_expansion_coefficient": "1.2e-5 1/K"}},
            "physics": {"wheel": {"type": "mechanics.cyclic_modes3d", "sector_count": count, "rotation_axis": [0, 0, 1],
                                  "position": [f"{at[0]} mm", f"{at[1]} mm", "0 mm"], "supports": {"z0": "fixed"}, "mode_count": 2, "element_order": order,
                                  **physics}},
            "mesh": {"element_size": size}}


def loaded_wheel(count, *, order=2, supports=None, **more):
    """A ``mechanics.cyclic_elasticity3d`` document of the same shapes; what ``wheel`` does not know of goes to the physics entry."""
    shape = {key: more.pop(key) for key in ("start", "outer", "inner", "at", "layers", "chords", "blade", "digits", "size") if key in more}
    document = wheel(count, order=order, **shape)
    entry = document["physics"]["wheel"]
    entry.pop("mode_count")
    entry.update(type="mechanics.cyclic_elasticity3d", supports=supports or {"bore": "fixed"}, **more)
    return document


def random_sector(seed, digits=9):
    """(geometry block, layers, sector count, axis position in mm, element size in mm): the registered draws of gate K2."""
    q = np.random.default_rng(seed)
    count = int(q.integers(2, 41))
    pitch, start = 2 * np.pi / count, q.uniform(0, 6.28)
    at, outer = np.round(q.uniform(-50, 50, 2) * (q.random() < .5), digits), 100.0             # typed with the digits of the other coordinates
    inner = 0.0 if q.random() < .2 else q.uniform(10, 70)
    chords = max(1, int(np.ceil(pitch * outer / q.uniform(5, 30))))
    place = points_about(at, start, digits)
    features = [{"name": "hub", "type": "polygon", "points": band(place, inner, outer, pitch, chords), "material": "steel"}]
    extra = int(q.integers(0, 4))
    if extra > 0:
        r = inner + (outer - inner) * q.uniform(.3, .5)
        features.append({"name": "band", "type": "polygon", "points": band(place, r, r + (outer - inner) * q.uniform(.1, .3), pitch, chords), "material": "alu"})
    if extra > 1:
        r = inner + (outer - inner) * .88
        features.append({"name": "blade", "type": "polygon", "material": "steel",
                         "points": [place(r + d, a * pitch) for d, a in ((-6, .35), (6, .35), (6, .6), (-6, .6))]})
    if extra > 2:
        r = inner + (outer - inner) * .15
        x, y = place(r, .5 * pitch)
        features.append({"name": "hole", "type": "circle", "cx": x, "cy": y, "r": round(float(min(.05 * (outer - inner), .2 * r * min(pitch, 1))), 6), "material": None})
    made, layers = {f["name"]: f["material"] for f in features if f["material"]}, []
    for i in range(int(q.integers(1, 4))):
        table = dict(made)
        if i:
            table = {name: (material if q.random() < .6 else None) for name, material in table.items()}
        layers.append({"name": f"l{i}", "thickness": float(np.round(q.uniform(2, 20), 3)), "footprint": "plan", "map": table})
    return geometry(features, layers, at), layers, count, at, float(q.uniform(6, 30))


def random_wheel(seed):
    """(document, part of the lowest frequency at which it spins): the registered draws of the Coriolis warning."""
    q = np.random.default_rng(20261224 + seed)
    kind, count, thick = ("ring", "disc", "blades")[seed % 3], int(q.integers(3, 9)), float(np.round(q.uniform(4, 30), 1))
    inner = 0.0 if kind == "disc" else float(np.round(q.uniform(15, 60 if kind == "ring" else 30), 1))
    layers = ((thick, True, True),) if kind != "blades" else ((thick, False, True), (float(np.round(q.uniform(4, 15), 1)), True, bool(q.random() < .5)))
    supports = {"z0": "fixed"} if kind == "blades" and q.random() < .3 else {"rim": "fixed"} if kind == "disc" else {"bore": "fixed"}
    return (wheel(count, size="25 mm", inner=inner, layers=layers, blade=kind == "blades", supports=supports, mode_count=4),
            float(np.exp(q.uniform(np.log(.01), np.log(.8)))))
