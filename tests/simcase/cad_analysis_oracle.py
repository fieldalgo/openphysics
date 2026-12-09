# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form steady conduction values of the CAD stage 4 acceptance corpus.

The corpus (``cad_analysis_cases.json``) writes each expected heat rate and temperature as a
number together with the name of its formula and the formula's parameters in SI units. This
module evaluates the formulas from those parameters with elementary one-dimensional conduction:
a plane wall, walls in series, a wall with a convective or a prescribed-flux face, the
cylindrical wall Q = 2 pi k L dT / ln(r2/r1) and its logarithmic profile, concentric cylindrical
walls in series, the spherical wall Q = 4 pi k dT / (1/r1 - 1/r2), and the solid cylinder with a
uniform source, T(r) = Ts + q (R^2 - r^2) / (4 k). It imports nothing from simcase, Studio, the
CAD worker or a reference tool.

Solid measures of the corpus geometries come from the stage 3 oracle (``cad_parametric_oracle``),
with three shapes added here: a spherical shell made by revolving a half annulus, a box with a
closed cavity, and an open cup (a box with a square pocket reaching one cap).
"""
import math
from fractions import Fraction

from cad_parametric_oracle import PI, SHAPES, face, measure, solid


# ---- formulas, parameters in SI units ---------------------------------------------------------

def slab_rate(p):
    """Plane wall, fixed temperatures on both faces: Q = k A dT / L (W)."""
    return p["k"] * p["area"] * p["dT"] / p["L"]


def series_slab_rate(p):
    """Two walls in series, bonded: Q = A dT / (L1/k1 + L2/k2) (W)."""
    return p["area"] * p["dT"] / (p["L1"] / p["k1"] + p["L2"] / p["k2"])


def series_slab_interface(p):
    """Interface temperature of series_slab_rate, counted from the hot face T1 of wall 1 (K)."""
    return p["T1"] - series_slab_rate(p) * p["L1"] / (p["k1"] * p["area"])


def convection_slab_rate(p):
    """Wall with a fixed face Tf and a convective face (h, T_amb): Q = A (T_amb - Tf) / (L/k + 1/h),
    positive from the fluid into the wall (W)."""
    return p["area"] * (p["T_amb"] - p["Tf"]) / (p["L"] / p["k"] + 1 / p["h"])


def convection_slab_surface(p):
    """Temperature of the convective face of convection_slab_rate (K)."""
    return p["T_amb"] - convection_slab_rate(p) / (p["h"] * p["area"])


def flux_slab_surface(p):
    """Wall with a fixed face Tf and a face with inward flux q'' (W/m^2): T = Tf + q'' L / k (K)."""
    return p["Tf"] + p["flux"] * p["L"] / p["k"]


def flux_rate(p):
    """Heat rate through a face with a uniform flux q'' (W/m^2) over its area: Q = q'' A (W)."""
    return p["flux"] * p["area"]


def flux_convection_surface(p):
    """Wall with inward flux q'' on one face and convection (h, T_amb) on the other, no fixed
    temperature: the convective face is at T_amb + q''/h (K)."""
    return p["T_amb"] + p["flux"] / p["h"]


def flux_convection_heated(p):
    """The flux face of flux_convection_surface: T_amb + q''/h + q'' L / k (K)."""
    return flux_convection_surface(p) + p["flux"] * p["L"] / p["k"]


def cylinder_wall_rate(p):
    """Cylindrical wall r1 < r < r2 of length L, T1 at r1 and T2 at r2:
    Q = 2 pi k L (T1 - T2) / ln(r2/r1), outward from r1 (W)."""
    return 2 * math.pi * p["k"] * p["L"] * (p["T1"] - p["T2"]) / math.log(p["r2"] / p["r1"])


def cylinder_wall_temperature(p):
    """T(r) = T1 - (T1 - T2) ln(r/r1) / ln(r2/r1) at the radius p["r"] (K)."""
    return p["T1"] - (p["T1"] - p["T2"]) * math.log(p["r"] / p["r1"]) / math.log(p["r2"] / p["r1"])


def cylinder_wall_convection_rate(p):
    """Cylindrical wall with T1 fixed at r1 and convection (h, T_amb) at r2:
    Q = 2 pi L (T1 - T_amb) / (ln(r2/r1)/k + 1/(h r2)) (W)."""
    return 2 * math.pi * p["L"] * (p["T1"] - p["T_amb"]) / (math.log(p["r2"] / p["r1"]) / p["k"]
                                                            + 1 / (p["h"] * p["r2"]))


def composite_cylinder_rate(p):
    """Concentric walls r1 < r < r2 (k1) and r2 < r < r3 (k2), bonded, T1 at r1 and T3 at r3:
    Q = 2 pi L (T1 - T3) / (ln(r2/r1)/k1 + ln(r3/r2)/k2) (W)."""
    return 2 * math.pi * p["L"] * (p["T1"] - p["T3"]) / (math.log(p["r2"] / p["r1"]) / p["k1"]
                                                         + math.log(p["r3"] / p["r2"]) / p["k2"])


def composite_cylinder_interface(p):
    """Temperature at r2 of composite_cylinder_rate (K)."""
    return p["T1"] - composite_cylinder_rate(p) * math.log(p["r2"] / p["r1"]) / (2 * math.pi * p["k1"] * p["L"])


def sphere_wall_rate(p):
    """Spherical wall r1 < r < r2, T1 at r1 and T2 at r2: Q = 4 pi k (T1 - T2) / (1/r1 - 1/r2) (W)."""
    return 4 * math.pi * p["k"] * (p["T1"] - p["T2"]) / (1 / p["r1"] - 1 / p["r2"])


def rod_source_temperature(p):
    """Solid cylinder of radius R with a uniform source q (W/m^3), side at Ts, ends insulated:
    T(r) = Ts + q (R^2 - r^2) / (4 k) at the radius p["r"] (K)."""
    return p["Ts"] + p["q"] * (p["R"] ** 2 - p["r"] ** 2) / (4 * p["k"])


def rod_source_generated(p):
    """Heat generated in rod_source_temperature's cylinder of length L: q pi R^2 L (W)."""
    return p["q"] * math.pi * p["R"] ** 2 * p["L"]


def source_total(p):
    """Heat generated by a uniform source q (W/m^3) in a volume V (m^3): q V (W)."""
    return p["q"] * p["V"]


def source_slab_top(p):
    """Two bonded walls: wall 1 (L1, k1) on a fixed face T0, wall 2 (L2, k2) with a uniform source
    q and an insulated far face. Wall 1 carries Q = q L2 A; the interface is at
    T0 + q L2 L1 / k1 and the insulated face at that plus q L2^2 / (2 k2) (K)."""
    interface = p["T0"] + p["q"] * p["L2"] * p["L1"] / p["k1"]
    return interface + p["q"] * p["L2"] ** 2 / (2 * p["k2"]) if p.get("at") == "far" else interface


def ratio(p):
    """A value scaled by an exact factor: p["value"] * p["factor"]."""
    return p["value"] * p["factor"]


FORMULAS = {f.__name__: f for f in (
    slab_rate, series_slab_rate, series_slab_interface, convection_slab_rate, convection_slab_surface,
    flux_slab_surface, flux_rate, flux_convection_surface, flux_convection_heated, cylinder_wall_rate,
    cylinder_wall_temperature, cylinder_wall_convection_rate, composite_cylinder_rate,
    composite_cylinder_interface, sphere_wall_rate, rod_source_temperature, rod_source_generated,
    source_total, source_slab_top, ratio)}


def evaluate(name, params):
    return FORMULAS[name](params)


# ---- the one shape this stage adds ------------------------------------------------------------

def spherical_shell(p):
    """Half annulus r1 <= rho <= r2 in x >= 0 on XY, revolved a full turn about the sketch y axis.
    The two lines on the axis sweep no face; each arc sweeps a sphere centred on the origin."""
    r1, r2, pre = Fraction(p["r1"]), Fraction(p["r2"]), p["prefix"]
    return solid(Fraction(4, 3) * (r2 ** 3 - r1 ** 3) * PI, {
        f"{pre}/side/{p['outer']}": face("sphere", 4 * r2 * r2 * PI, (0, 0, 0)),
        f"{pre}/side/{p['inner']}": face("sphere", 4 * r1 * r1 * PI, (0, 0, 0)),
    })


def box_with_cavity(p):
    """A box w x w x w on XY at the origin with a closed cubic cavity c x c x c cut from an explicit plane
    at z = z0, the cavity's sketch at (x0, y0): the outer box's six faces and the cavity's six walls."""
    from cad_parametric_oracle import box_faces, rename_sides
    w, c = Fraction(p["width"]), Fraction(p["cavity"])
    outer = box_faces(p["prefix"], "XY", 0, 0, w, w, w)
    plane = {"origin": [0, 0, p["z0"]], "x_axis": [1, 0, 0], "normal": [0, 0, 1]}
    inner = rename_sides(box_faces(p["cavity_prefix"], plane, p["x0"], p["y0"], c, c, c), p["cavity_prefix"], p["cavity_lines"])
    return solid(w ** 3 - c ** 3, {**outer, **inner})


def open_cup(p):
    """A box w x w x d on an explicit plane at z = z0 (lines renamed by ``lines``) with a square pocket
    c x c of depth pd cut from a plane at z = zc, its sketch at (x0, y0). The pocket reaches one cap of
    the box: that cap keeps the area outside the pocket, the pocket's own cap at that end gives no face,
    and its other cap (start when it opens at the end, end when it opens at the start) is the floor."""
    from cad_parametric_oracle import box_faces, composite, rename_sides
    w, d, c, pd = (Fraction(p[k]) for k in ("width", "depth", "cavity", "pocket_depth"))
    z0, zc, x0, y0 = (Fraction(p[k]) for k in ("z0", "zc", "x0", "y0"))
    pre, cut = p["prefix"], p["cut_prefix"]
    plane = {"origin": [0, 0, p["z0"]], "x_axis": [1, 0, 0], "normal": [0, 0, 1]}
    faces = rename_sides(box_faces(pre, plane, 0, 0, w, w, d), pre, p.get("lines", {}))
    cut_plane = {"origin": [0, 0, p["zc"]], "x_axis": [1, 0, 0], "normal": [0, 0, 1]}
    walls = rename_sides(box_faces(cut, cut_plane, x0, y0, c, c, pd), cut, p["cut_lines"])
    cx, cy = x0 + c / 2, y0 + c / 2
    if zc + pd == z0 + d:
        opening, open_z, floor = "end", z0 + d, "start"
    elif zc == z0:
        opening, open_z, floor = "start", z0, "end"
    else:
        raise ValueError("the pocket reaches neither cap")
    faces[f"{pre}/{opening}"] = composite("plane", [(1, w * w, (w / 2, w / 2, open_z)), (-1, c * c, (cx, cy, open_z))])
    faces.update({k: v for k, v in walls.items() if k != f"{cut}/{opening}"})
    return solid(w * w * d - c * c * pd, faces)


SHAPES.setdefault("spherical_shell", spherical_shell)
SHAPES.setdefault("box_with_cavity", box_with_cavity)
SHAPES.setdefault("open_cup", open_cup)

__all__ = ["FORMULAS", "evaluate", "measure", "spherical_shell"]
