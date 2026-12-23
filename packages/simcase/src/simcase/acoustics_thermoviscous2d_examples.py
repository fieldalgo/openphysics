# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The shipped ``acoustics.thermoviscous2d`` examples (``examples/simcase/thermoviscous_*.json``), as
``simcase.examples`` lists them."""
import copy

AIR = {"source": "document value: dry air near 20 degC, 1 atm", "mass_density": "1.2043 kg/m^3",
       "speed_of_sound": "343.2 m/s", "dynamic_viscosity": "1.814e-5 Pa s", "thermal_conductivity": "0.02587 W/(m K)",
       "specific_heat_capacity": "1006 J/(kg K)"}


def _document(name, component, entry, mesh):
    return {"openphysics": "0.3", "name": name, "geometry": {"version": 1, "components": component},
            "materials": {"air": dict(AIR)},
            "physics": {"sound": {"type": "acoustics.thermoviscous2d", "ambient_temperature": "293.15 K", **entry}},
            "mesh": mesh, "study": {"type": "single"}, "results": {"save_fields": True, "plots": False}}


#: half of a slit 0.2 mm wide and 5 mm long (``bottom`` is its centre plane), 1 Pa in, closed by rho c
THERMOVISCOUS_SLIT = _document(
    "Sound through a narrow slit with viscous and thermal wall losses",
    {"slit": {"dimension": "2d", "length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 5, "ymin": 0, "ymax": 0.1},
              "background": {"material": "air"}}},
    {"prescribed_acoustic_pressure": {"left": "1 Pa"}, "specific_acoustic_impedance": {"right": "413.32 Pa s/m"},
     "slip_walls": ["bottom"], "frequency": {"unit": "kHz", "values": [1, 3, 10]},
     "transmission": {"from": "left", "to": "right"}},
    {"element_size": "25 um", "controls": [{"select": "top", "near": "10 um", "far": "25 um",
                                            "refinement_distance": "60 um"}]})

#: half of a planar Helmholtz resonator (``left`` is the symmetry plane): cavity 20 x 20 mm, neck 2.3 mm wide, 5 mm long
THERMOVISCOUS_RESONATOR = _document(
    "Helmholtz resonator with boundary-layer losses",
    {"resonator": {"dimension": "2d", "length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 25},
                   "background": {"material": "air"},
                   "features": [{"name": "block", "type": "rect", "x": 1.15, "y": 20, "w": 8.85, "h": 5,
                                 "material": None}]}},
    {"prescribed_acoustic_pressure": {"top": "1 Pa"}, "slip_walls": ["left"], "wall_model": "boundary_layer",
     "frequency": {"unit": "Hz", "values": [1000, 1200, 1400, 1450, 1500, 1520, 1540, 1560, 1600, 1700, 1800, 2000]}},
    {"element_size": "0.5 mm"})

#: the air gap of a MEMS microphone, axisymmetric: 2 um high, 100 um in radius, its floor moving, its rim open
THERMOVISCOUS_MICROPHONE_GAP = _document(
    "Squeezed air gap of a microphone, floor moving at 1 mm/s",
    {"gap": {"dimension": "axisymmetric", "length_unit": "um", "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 2},
             "background": {"material": "air"}}},
    {"outward_normal_velocity": {"bottom": "-1 mm/s"}, "prescribed_acoustic_pressure": {"right": "0 Pa"},
     "frequency": {"unit": "kHz", "values": [1, 10, 100]}},
    {"element_size": "0.4 um"})

FOAM = {"source": "document value: an open-cell foam", "porosity": 0.9996, "airflow_resistivity": "18709 Pa s/m^2", "tortuosity": 1.001,
        "viscous_characteristic_length": "70.93 um", "thermal_characteristic_length": "159.07 um"}

#: half of a silencer (``bottom`` is its centre plane): a duct 40 mm high, 25 mm of foam on both sides over 200 mm
POROUS_LINED_DUCT = _document(
    "Silencer: a duct lined with foam",
    {"silencer": {"dimension": "2d", "length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 320, "ymin": 0, "ymax": 45},
                  "background": {"material": "air"},
                  "features": [
                      {"name": "wall_before", "type": "rect", "x": 0, "y": 20, "w": 60, "h": 25, "material": None},
                      {"name": "lining", "type": "rect", "x": 60, "y": 20, "w": 200, "h": 25, "material": "foam"},
                      {"name": "wall_after", "type": "rect", "x": 260, "y": 20, "w": 60, "h": 25, "material": None}]}},
    {"prescribed_acoustic_pressure": {"left": "1 Pa"}, "specific_acoustic_impedance": {"right": "413.31576 Pa s/m"},
     "slip_walls": ["bottom", "top", "outer"], "wall_model": "boundary_layer",
     "porous_regions": {"lining": {"model": "johnson_champoux_allard", "gas": "air"}},
     "frequency": {"unit": "Hz", "values": [250, 500, 1000, 2000]}, "transmission": {"from": "left", "to": "right"}},
    {"element_size": "4 mm"})
POROUS_LINED_DUCT["materials"]["foam"] = FOAM

#: a tube 20 mm high with a microperforated plate 50 mm before its rigid end
PERFORATED_ABSORBER = _document(
    "Microperforated absorber: a plate with 0.3 mm holes before a rigid wall",
    {"tube": {"dimension": "2d", "length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 20},
              "background": {"material": "air"},
              "features": [{"name": "cavity", "type": "rect", "x": 50, "y": 0, "w": 50, "h": 20, "material": "air"}],
              "selections": {"plate": {"boundary": {"between": ["cavity", "background"]}}}}},
    {"prescribed_acoustic_pressure": {"left": "1 Pa"}, "slip_walls": ["bottom", "top", "right"], "wall_model": "boundary_layer",
     "perforated_plates": {"plate": {"hole_diameter": "0.3 mm", "plate_thickness": "0.5 mm", "open_area_ratio": 0.01,
                                     "hole_ends": "computed_sharp_edges"}},
     "frequency": {"unit": "Hz", "values": [250, 500, 750, 1000, 1500]}, "absorption": {"at": "left"}},
    {"element_size": "5 mm"})

#: the silencer of ``POROUS_LINED_DUCT`` with a perforated facing that the foam touches
PERFORATED_LINED_DUCT = copy.deepcopy(POROUS_LINED_DUCT)
PERFORATED_LINED_DUCT["name"] = "Silencer: a duct lined with foam behind a perforated facing"
PERFORATED_LINED_DUCT["geometry"]["components"]["silencer"]["selections"] = {
    "facing": {"boundary": {"between": ["lining", "background"]}}}
PERFORATED_LINED_DUCT["physics"]["sound"]["perforated_plates"] = {
    "facing": {"hole_diameter": "0.5 mm", "plate_thickness": "0.5 mm", "hole_spacing": "2.2156 mm", "hole_pattern": "square",
               "hole_ends": "computed_sharp_edges", "porous_contact": True}}

#: a limp cloth 50 mm before the rigid end of the same tube: the plate's document with a screen in its place
SCREEN_ABSORBER = copy.deepcopy(PERFORATED_ABSORBER)
SCREEN_ABSORBER["name"] = "Screen absorber: a limp cloth before a rigid wall"
SCREEN_ABSORBER["geometry"]["components"]["tube"]["selections"] = {"cloth": {"boundary": {"between": ["cavity", "background"]}}}
del SCREEN_ABSORBER["physics"]["sound"]["perforated_plates"]
SCREEN_ABSORBER["physics"]["sound"].update(
    acoustic_screens={"cloth": {"specific_acoustic_impedance": "400 Pa s/m", "surface_mass_density": "0.1 kg/m^2"}},
    frequency={"unit": "Hz", "values": [200, 500, 1000, 1716]})

#: 50 mm of stiff foam whose frame moves, with an airtight film glued to its face, behind 50 mm of air
BONDED_FILM_ABSORBER = _document(
    "Stiff foam with a film glued to its face: its frame moves",
    {"tube": {"dimension": "2d", "length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 20},
              "background": {"material": "air"},
              "features": [{"name": "lining", "type": "rect", "x": 50, "y": 0, "w": 50, "h": 20, "material": "foam"}],
              "selections": {"face": {"boundary": {"between": ["lining", "background"]}}}}},
    {"prescribed_acoustic_pressure": {"left": "1 Pa"}, "slip_walls": ["bottom", "top", "right"], "wall_model": "boundary_layer",
     "porous_regions": {"lining": {"model": "johnson_champoux_allard", "gas": "air", "frame": "moving"}},
     "frame_mounting": {"right": "bonded", "bottom": "sliding", "top": "sliding"},
     "bonded_sheets": {"face": {"surface_mass_density": "0.5 kg/m^2"}},
     "frequency": {"unit": "Hz", "values": [200, 367, 1000]}, "absorption": {"at": "left"}},
    {"element_size": "4 mm"})
BONDED_FILM_ABSORBER["materials"]["foam"] = {
    "source": "Doutres, Dauchez, Genevaux, Dazel, Acta Polytechnica 48(3), 2008, table 1, foam C; the modulus measured at 5 Hz",
    "porosity": 0.97, "airflow_resistivity": "57000 Pa s/m^2", "tortuosity": 1.54, "viscous_characteristic_length": "24.6 um",
    "thermal_characteristic_length": "73.8 um", "frame_mass_density": "46 kg/m^3", "youngs_modulus": {"value": "214 kPa", "accept": {"W-MAGNITUDE": "measured on the dry foam, far softer than a solid"}}, "poisson_ratio": 0.3,
    "mechanical_loss_factor": 0.115}
