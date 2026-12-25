# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped examples of ``thermal.mhd_duct2d`` (``examples/simcase/mhd_duct_heat_*.json``), one for each state.

The liquid is that of ``simcase.mhd2d_examples`` with a thermal conductivity, a heat capacity and an expansion
coefficient: document values of the size of those of hot liquid lithium, not measured data. All are a
100 mm square duct.

- ``mhd_duct_heat_side_wall``: Hunt's duct at Ha 100, one side wall heated, with the flow's own heat, far downstream.
- ``mhd_duct_heat_entry``: the upper half at Ha 20, the top wall heated, followed over ten metres from the inlet.
- ``mhd_duct_heat_upward``: the same section upright and evenly heated, liquid flowing upwards with buoyancy.
"""
from .mhd2d_examples import _document, _grade, _lithium


def _heated_lithium(buoyant=False):
    out = {**_lithium(buoyant), "thermal_conductivity": "50 W/(m K)", "volumetric_heat_capacity": "2.1e6 J/(m^3 K)"}
    if buoyant:
        out["isobaric_expansion_coefficient"] = "2e-4 1/K"
    return out


_SQUARE = {"xmin": -50, "xmax": 50, "ymin": -50, "ymax": 50}

MHD_DUCT_HEAT_SIDE_WALL = _document(
    "Liquid lithium in a square duct across a magnetic field, one side wall heated (Ha 100)", "duct", _SQUARE,
    {"lithium": _heated_lithium()},
    {"heat": {"type": "thermal.mhd_duct2d", "magnetic_flux_density": ["0 T", "24.495 mT"],
              "volumetric_flow_rate": "5e-4 m^3/s", "wall_sheet_conductance": {"bottom": "7500 S", "top": "7500 S"},
              "inward_heat_flux": {"right": "1e4 W/m^2"}, "flow_heat": True}},
    {"element_size": "5 mm", "controls": [
        *(_grade(side, "0.25 mm", "5 mm", "15 mm") for side in ("bottom", "top")),
        *(_grade(side, "1.2 mm", "5 mm", "12 mm") for side in ("left", "right"))]})

_HALF = {"xmin": -50, "xmax": 50, "ymin": 0, "ymax": 50}
_COARSE = {"element_size": "6 mm", "controls": [
    _grade("top", "1.2 mm", "6 mm", "16 mm"), *(_grade(side, "2.5 mm", "6 mm", "10 mm") for side in ("left", "right"))]}

MHD_DUCT_HEAT_ENTRY = _document(
    "Liquid lithium warms from the inlet of a duct on: top and bottom wall heated, the upper half (Ha 20)", "duct",
    _HALF, {"lithium": _heated_lithium()},
    {"heat": {"type": "thermal.mhd_duct2d", "magnetic_flux_density": ["0 T", "4.899 mT"],
              "volumetric_flow_rate": "1.25e-4 m^3/s", "velocity_symmetry": ["bottom"],
              "inward_heat_flux": {"top": "1e4 W/m^2"}, "flow_heat": False, "inlet_temperature": "300 degC",
              "positions": {"unit": "m", "values": [0.2, 0.5, 1, 2, 5, 10]}}}, _COARSE)

MHD_DUCT_HEAT_UPWARD = _document(
    "Liquid lithium flows up an evenly heated vertical duct in a magnetic field, with buoyancy (Ha 20)", "duct",
    _SQUARE, {"lithium": _heated_lithium(True)},
    {"heat": {"type": "thermal.mhd_duct2d", "magnetic_flux_density": ["0 T", "4.899 mT"],
              "volumetric_flow_rate": "5e-4 m^3/s", "axial_gravitational_acceleration": "-9.81 m/s^2",
              "inward_heat_flux": {side: "1e4 W/m^2" for side in ("left", "right", "bottom", "top")},
              "flow_heat": False}},
    {"element_size": "6 mm", "controls": [
        *(_grade(side, "1.2 mm", "6 mm", "16 mm") for side in ("bottom", "top")),
        *(_grade(side, "2.5 mm", "6 mm", "10 mm") for side in ("left", "right"))]})
