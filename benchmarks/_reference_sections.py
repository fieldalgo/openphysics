# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The reference line cross-sections of benchmarks/benchmark_p2_graded_sections.py (pre-registered).

Geometry from sipi.templates in millimetres (scaled to metres), with the reference impedances
in ohm and the default-mesh errors and node counts of an independent study. ``key`` names
each section; ``quantities`` maps a quantity to (reference ohm, default error in %).
"""
from sipi import templates

MM = 1e-3


def _mm(**kw):
    return {k: (v*MM if k in ("width", "gap", "ground_width", "plane_spacing", "substrate_height",
                              "thickness", "air_height", "box_width") else v) for k, v in kw.items()}


def _sl(w, t):
    return templates.stripline(**_mm(width=w, plane_spacing=1.0, eps_r=4.0, thickness=t))


def _csl(w, s, t):
    return templates.coupled_stripline(**_mm(width=w, gap=s, plane_spacing=1.0, eps_r=3.5, thickness=t))


def _ms(w, t):
    return templates.microstrip(**_mm(width=w, substrate_height=1.0, eps_r=4.3, thickness=t,
                                      air_height=160.0, box_width=320.0))


def _cms(w, s, t):
    return templates.coupled_microstrip(**_mm(width=w, gap=s, substrate_height=1.0, eps_r=4.3, thickness=t,
                                              air_height=160.0, box_width=320.0))


def _gcpw(t):
    return templates.grounded_coplanar(**_mm(width=0.5, gap=0.25, ground_width=4.0, substrate_height=1.0,
                                             eps_r=4.3, thickness=t, air_height=160.0, box_width=320.0))


Z, D, C = "Z0", "Zdiff", "Zcommon"

#: key: (builder, {quantity: (reference ohm, default error %)}, default nodes or None, finite thickness)
SECTIONS = {
    "SL0.5 t17.5": (lambda: _sl(0.5, 0.0175), {Z: (48.06464, -0.137)}, 7859, True),
    "SL0.5 t35": (lambda: _sl(0.5, 0.035), {Z: (46.40189, -0.172)}, 4546, True),
    "SL0.5 t70": (lambda: _sl(0.5, 0.07), {Z: (43.60427, -0.186)}, 3215, True),
    "SL0.25 t35": (lambda: _sl(0.25, 0.035), {Z: (63.22596, -0.199)}, None, True),
    "SL2 t35": (lambda: _sl(2.0, 0.035), {Z: (18.31097, -0.067)}, None, True),
    "CSL.4/.3 t35": (lambda: _csl(0.4, 0.3, 0.035), {D: (91.59079, -0.226), C: (31.85929, -0.132)}, 7112, True),
    "MS1 t17.5": (lambda: _ms(1.0, 0.0175), {Z: (70.92130, -0.136)}, None, True),
    "MS1 t35": (lambda: _ms(1.0, 0.035), {Z: (70.30102, -0.158)}, None, True),
    "MS1 t70": (lambda: _ms(1.0, 0.07), {Z: (69.26507, -0.204)}, None, True),
    "MS0.5 t35": (lambda: _ms(0.5, 0.035), {Z: (93.45717, -0.209)}, None, True),
    "MS2 t35": (lambda: _ms(2.0, 0.035), {Z: (48.56463, -0.115)}, None, True),
    "CMS1/1 t35": (lambda: _cms(1.0, 1.0, 0.035), {D: (118.89126, -0.176), C: (40.16489, -0.120)}, None, True),
    "GCPW t35": (lambda: _gcpw(0.035), {Z: (65.28955, -0.239)}, None, True),
    "SL0.25 t0": (lambda: _sl(0.25, 0.0), {Z: (69.95855, -0.376)}, 3007, False),
    "SL0.5 t0": (lambda: _sl(0.5, 0.0), {Z: (50.21623, -0.417)}, 2569, False),
    "SL1 t0": (lambda: _sl(1.0, 0.0), {Z: (32.67681, -0.530)}, 2102, False),
    "SL2 t0": (lambda: _sl(2.0, 0.0), {Z: (19.28966, -0.305)}, 2852, False),
    "CSL.4/.3 t0": (lambda: _csl(0.4, 0.3, 0.0), {D: (102.15331, -0.444), C: (34.29547, -0.269)}, 5298, False),
    "CSL.2/.1 t0": (lambda: _csl(0.2, 0.1, 0.0), {D: (102.56427, -0.431), C: (54.39730, -0.206)}, 7334, False),
    "CSL1/.2 t0": (lambda: _csl(1.0, 0.2, 0.0), {D: (59.80280, -0.263), C: (19.28622, -0.106)}, 11695, False),
    "MS0.5 t0": (lambda: _ms(0.5, 0.0), {Z: (96.36424, -0.350)}, 6617, False),
    "MS1 t0": (lambda: _ms(1.0, 0.0), {Z: (71.73484, -0.381)}, 5397, False),
    "MS2 t0": (lambda: _ms(2.0, 0.0), {Z: (49.18640, -0.255)}, 5854, False),
    "CMS1/1 t0": (lambda: _cms(1.0, 1.0, 0.0), {D: (122.43874, -0.480), C: (40.77155, -0.311)}, None, False),
    "GCPW t0": (lambda: _gcpw(0.0), {Z: (70.15635, -0.375)}, None, False),
}


def impedances(params):
    """{quantity: ohm} of sipi LineParameters: Z0 of one signal, Zdiff and Zcommon of a pair."""
    if len(params.names) == 1:
        return {Z: float(params.z0)}
    modes = params.even_odd()
    return {D: float(modes["z_diff"]), C: float(modes["z_common"])}
