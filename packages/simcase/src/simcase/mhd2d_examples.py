# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped liquid-metal examples (``examples/simcase/mhd_*.json``), as ``simcase.examples`` lists them.

The liquid's numbers are document values of the size of those of hot liquid lithium, not measured data. With them
sqrt(mu/sigma) is 1.2247e-5 T m, so the Hartmann number on a half width L is B L/1.2247e-5 T m.

- ``mhd_duct_lithium_hunt``: a 100 mm square duct at Ha 100 whose walls across the field conduct (ratio 0.05).
- ``mhd_duct_thick_walls``: the same liquid at Ha 20 between two 10 mm steel-like walls that are regions of the mesh.
- ``mhd_channel_brake2d``: a field across a plane channel flattens and slows an entering flow, with inertia.
- ``mhd_pump2d``: electrodes and a field normal to the plane drive the liquid against a pressure.
"""


def _lithium(density=True):
    return {"dynamic_viscosity": "4.5e-4 Pa s", "electrical_conductivity": "3e6 S/m",
            **({"mass_density": "500 kg/m^3"} if density else {}),
            "source": "document values of the size of those of hot liquid lithium; not measured data"}


def _document(name, component, domain, materials, physics, mesh, features=()):
    block = {"dimension": "2d", "length_unit": "mm", "depth": "1 m", "domain": domain,
             "background": {"material": "lithium"}}
    if features:
        block["features"] = list(features)
    return {"openphysics": "0.3", "name": name, "geometry": {"version": 1, "components": {component: block}},
            "materials": materials, "physics": physics, "mesh": mesh, "study": {"type": "single"},
            "results": {"save_fields": True, "plots": False}}


def _grade(select, near, far, distance):
    return {"select": select, "near": near, "far": far, "refinement_distance": distance}


MHD_DUCT_LITHIUM_HUNT = _document(
    "Liquid lithium in a square duct across a magnetic field, conducting Hartmann walls (Ha 100)", "duct",
    {"xmin": -50, "xmax": 50, "ymin": -50, "ymax": 50}, {"lithium": _lithium()},
    {"flow": {"type": "flow.mhd_duct2d", "magnetic_flux_density": ["0 T", "24.495 mT"],
              "volumetric_flow_rate": "5e-5 m^3/s", "wall_sheet_conductance": {"bottom": "7500 S", "top": "7500 S"}}},
    {"element_size": "5 mm", "controls": [
        *(_grade(side, "0.25 mm", "5 mm", "15 mm") for side in ("bottom", "top")),
        *(_grade(side, "1.2 mm", "5 mm", "12 mm") for side in ("left", "right"))]})

MHD_DUCT_THICK_WALLS = _document(
    "Liquid lithium between two solid conducting walls, as regions of the section (Ha 20)", "duct",
    {"xmin": -50, "xmax": 50, "ymin": -60, "ymax": 60},
    {"lithium": _lithium(), "wall_metal": {"electrical_conductivity": "1.5e6 S/m", "source": "document value"}},
    {"flow": {"type": "flow.mhd_duct2d", "magnetic_flux_density": ["0 T", "4.899 mT"], "pressure_gradient": "0.01 Pa/m",
              "solid_regions": ["lower_wall", "upper_wall"]}},
    {"element_size": "5 mm", "controls": [
        *(_grade({"between": [wall, "background"]}, "1.2 mm", "5 mm", "12 mm")
          for wall in ("lower_wall", "upper_wall")),
        *(_grade(side, "2.5 mm", "5 mm", "8 mm") for side in ("left", "right"))]},
    [{"name": "lower_wall", "type": "rect", "x": -50, "y": -60, "w": 100, "h": 10, "material": "wall_metal"},
     {"name": "upper_wall", "type": "rect", "x": -50, "y": 50, "w": 100, "h": 10, "material": "wall_metal"}])

MHD_CHANNEL_BRAKE2D = _document(
    "Electromagnetic brake: liquid lithium enters a channel with a field across it (Ha 20, Re 100)", "channel",
    {"xmin": 0, "xmax": 80, "ymin": -10, "ymax": 10}, {"lithium": _lithium()},
    {"flow": {"type": "flow.mhd2d", "inertia": True, "magnetic_flux_density": ["0 T", "24.495 mT", "0 T"],
              "prescribed_velocity": {"left": ["9 mm/s", "0 m/s"], "bottom": ["0 m/s", "0 m/s"],
                                      "top": ["0 m/s", "0 m/s"]}, "traction": {"right": ["0 Pa", "0 Pa"]}}},
    {"element_size": "2.5 mm", "controls": [_grade(side, "0.35 mm", "2.5 mm", "7 mm") for side in ("bottom", "top")]})

MHD_PUMP2D = _document(
    "Electromagnetic pump: electrodes above and below liquid lithium in a field normal to the plane", "channel",
    {"xmin": 0, "xmax": 80, "ymin": -10, "ymax": 10}, {"lithium": _lithium(False)},
    {"flow": {"type": "flow.mhd2d", "inertia": False, "magnetic_flux_density": ["0 T", "0 T", "20 mT"],
              "prescribed_velocity": {"bottom": ["0 m/s", "0 m/s"], "top": ["0 m/s", "0 m/s"]},
              "traction": {"left": ["0 Pa", "0 Pa"], "right": ["-0.02 Pa", "0 Pa"]},
              "prescribed_electric_potential": {"bottom": "10 uV", "top": "0 V"}}},
    {"element_size": "2.5 mm", "controls": [_grade(side, "0.35 mm", "2.5 mm", "7 mm") for side in ("bottom", "top")]})
