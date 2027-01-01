# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Example documents (also used by the tests)."""

import copy
import functools
import json
from importlib import resources

from .thermal_examples import THERMAL_SLAB, THERMAL_MIXED, THERMAL_REGIONS, TRANSIENT_THERMAL_REGIONS

_PEC = {"left": "pec", "right": "pec", "top": "pec", "bottom": "pec"}

SOI_STRIP = {
    "openphysics": "0.3",
    "name": "SOI strip waveguide 500 x 220 nm",
    "geometry": {
        "length_unit": "um", "depth": None,
        "domain": {"xmin": -1.5, "xmax": 1.5, "ymin": -1.2, "ymax": 1.2},
        "background": {"material": "physmat:SiO2"},
        "shapes": [
            {"name": "core", "type": "rect", "x": -0.25, "y": 0.0, "w": 0.5, "h": 0.22, "material": "physmat:Si",
             "element_size": "0.02 um"},
        ],
    },
    "physics": {"em1": {"type": "em.modes2d", "formulation": "vector", "vacuum_wavelength": "1.55 um",
                        "mode_count": 2, "effective_index_threshold": 1.45, "boundary": dict(_PEC)}},
    "mesh": {"element_size": "0.25 um",
             "grading": {"position": ["0 um", "0.11 um"], "near": "0.02 um", "far": "0.16 um",
                         "refinement_distance": "1 um"}},
    "study": {"type": "sweep", "parameter": "physics.em1.vacuum_wavelength",
              "values": {"unit": "um", "values": [1.4, 1.45, 1.5, 1.55, 1.6, 1.65, 1.7]}},
}

SLAB_TE_CHECK = {
    "openphysics": "0.3",
    "name": "220 nm Si slab, TE check against refsol",
    "geometry": {
        "length_unit": "um", "depth": None,
        "domain": {"xmin": -0.5, "xmax": 0.5, "ymin": -1.2, "ymax": 1.2},
        "background": {"material": "physmat:SiO2"},
        "shapes": [
            {"name": "film", "type": "rect", "x": -0.5, "y": 0.0, "w": 1.0, "h": 0.22, "material": "physmat:Si",
             "element_size": "0.01 um"},
        ],
    },
    "physics": {"em1": {"type": "em.modes2d", "formulation": "scalar", "vacuum_wavelength": "1.55 um",
                        "mode_count": 1,
                        "boundary": {"left": "pmc", "right": "pmc", "top": "pec", "bottom": "pec"}}},
    "mesh": {"element_size": "0.25 um",
             "grading": {"position": ["0 um", "0.11 um"], "near": "0.01 um", "far": "0.08 um",
                         "refinement_distance": "1 um"}},
    "study": {"type": "single"},
}

HADLEY_RIB = {
    "openphysics": "0.3",
    "name": "Hadley 2002 rib waveguide, slab 0.3 um",
    "geometry": {
        "length_unit": "um", "depth": None,
        "domain": {"xmin": -9.0, "xmax": 9.0, "ymin": -10.0, "ymax": 3.0},
        "background": {"material": "physmat:vacuum"},
        "shapes": [
            {"name": "substrate", "type": "rect", "x": -9.0, "y": -10.0, "w": 18.0, "h": 10.0, "material": "n3.40"},
            {"name": "slab", "type": "rect", "x": -9.0, "y": 0.0, "w": 18.0, "h": 0.3, "material": "n3.44",
             "element_size": "0.1 um"},
            {"name": "rib", "type": "rect", "x": -1.5, "y": 0.0, "w": 3.0, "h": 1.0, "material": "n3.44",
             "element_size": "0.1 um"},
        ],
    },
    "materials": {"n3.40": {"refractive_index": 3.4}, "n3.44": {"refractive_index": 3.44}},
    "physics": {"em1": {"type": "em.modes2d", "formulation": "scalar", "vacuum_wavelength": "1.15 um",
                        "mode_count": 1, "boundary": dict(_PEC)}},
    "mesh": {"element_size": "0.6 um",
             "grading": {"position": ["0 um", "0.5 um"], "near": "0.1 um", "far": "0.6 um",
                         "refinement_distance": "3 um"}},
    "study": {"type": "single"},
}

FIBER = {
    "openphysics": "0.3",
    "name": "step-index fiber a = 4 um, n1 = 1.45, n2 = 1.44",
    "geometry": {
        "length_unit": "um", "depth": None,
        "domain": {"xmin": -20.0, "xmax": 20.0, "ymin": -20.0, "ymax": 20.0},
        "background": {"material": "clad"},
        "shapes": [
            {"name": "core", "type": "circle", "cx": 0.0, "cy": 0.0, "r": 4.0, "material": "core",
             "element_size": "0.5 um"},
        ],
    },
    "materials": {"core": {"refractive_index": 1.45}, "clad": {"refractive_index": 1.44}},
    "physics": {"em1": {"type": "em.modes2d", "formulation": "scalar", "vacuum_wavelength": "1.55 um",
                        "mode_count": 2, "boundary": dict(_PEC)}},
    "mesh": {"element_size": "3 um",
             "grading": {"position": ["0 um", "0 um"], "near": "0.5 um", "far": "3 um",
                         "refinement_distance": "12 um"}},
    "study": {"type": "single"},
}

VECTOR_SLAB = {
    "openphysics": "0.3",
    "name": "220 nm dielectric slab, vector TE",
    "geometry": {
        "length_unit": "um", "depth": None,
        "domain": {"xmin": -0.05, "xmax": 0.05, "ymin": -1.5, "ymax": 1.72},
        "background": {"material": "clad"},
        "shapes": [{"name": "film", "type": "rect", "x": -0.05, "y": 0.0, "w": 0.1, "h": 0.22, "material": "film",
                    "element_size": "0.012 um"}],
    },
    "materials": {"film": {"refractive_index": 3.48}, "clad": {"refractive_index": 1.444}},
    "physics": {"em1": {"type": "em.modes2d", "formulation": "vector", "vacuum_wavelength": "1.55 um",
                        "mode_count": 1, "effective_index_threshold": 1.444, "boundary": dict(_PEC)}},
    "mesh": {"element_size": "0.06 um",
             "grading": {"position": ["0 um", "0.11 um"], "near": "0.012 um", "far": "0.06 um",
                         "refinement_distance": "1 um"}},
    "study": {"type": "single"},
}

VECTOR_FIBER = copy.deepcopy(FIBER)
VECTOR_FIBER["name"] = "step-index fiber, full vector modes"
VECTOR_FIBER["physics"]["em1"].update(formulation="vector", mode_count=6, effective_index_threshold=1.44)

HADLEY_RIB_VECTOR = copy.deepcopy(HADLEY_RIB)
HADLEY_RIB_VECTOR["name"] = "Hadley 2002 rib waveguide, slab 0.3 um, full vector"
# 3.4 is the substrate index. The side slabs guide modes above it, so this interval
# also holds slab modes; mode_count = 1 keeps only the highest, the rib mode.
HADLEY_RIB_VECTOR["physics"]["em1"].update(formulation="vector", effective_index_threshold=3.4)

VECTOR_SLAB_SWEEP = copy.deepcopy(VECTOR_SLAB)
VECTOR_SLAB_SWEEP["name"] = "220 nm dielectric slab, tracked vector TE wavelength sweep"
VECTOR_SLAB_SWEEP["study"] = dict(type="sweep", parameter="physics.em1.vacuum_wavelength",
                                  values={"unit": "um", "values": [1.45, 1.5, 1.55, 1.6, 1.65]})

EXAMPLES = {"soi_strip": SOI_STRIP, "slab_te_check": SLAB_TE_CHECK, "hadley_rib": HADLEY_RIB,
            "hadley_rib_vector": HADLEY_RIB_VECTOR, "fiber": FIBER, "vector_slab": VECTOR_SLAB, "vector_fiber": VECTOR_FIBER,
            "vector_slab_sweep": VECTOR_SLAB_SWEEP}


CAVITY_BOX = {
    "openphysics": "0.3",
    "name": "Vacuum PEC cube, modes near 250 MHz",
    "geometry": {
        "length_unit": "m",
        "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
        "background": {"material": "physmat:vacuum"},
        "shapes": [],
    },
    "physics": {"em1": {"type": "em.cavity3d", "boundary": "pec", "search": "near_target",
                         "target_frequency": "250 MHz", "mode_count": 5}},
    "mesh": {"subdivision_count": [6, 6, 6]},
    "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False},
}

EXAMPLES["cavity_box"] = CAVITY_BOX

CAVITY_LOSSY_SLAB = {
    "openphysics": "0.3",
    "name": "Copper box with a lossy dielectric slab, Q near 150 MHz",
    "geometry": {
        "length_unit": "m",
        "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 0.8, "zmin": 0, "zmax": 0.6},
        "background": {"material": "physmat:vacuum"},
        "shapes": [{"type": "box", "name": "slab", "material": "lossy_dielectric",
                    "xmin": 0, "xmax": 1, "ymin": 0, "ymax": 0.8, "zmin": 0, "zmax": 0.3}],
    },
    # exp(-i omega t): Im relative_permittivity >= 0 is loss
    "materials": {"lossy_dielectric": {"relative_permittivity": {"re": 4.0, "im": 0.04}}},
    "physics": {"em1": {"type": "em.cavity3d", "boundary": {"electrical_conductivity": "58 MS/m"},
                         "search": "near_target", "target_frequency": "150 MHz",
                         "mode_count": 3}},
    "mesh": {"subdivision_count": [8, 8, 8]},
    "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False},
}

EXAMPLES["cavity_lossy_slab"] = CAVITY_LOSSY_SLAB

# Opt-in subspace tracking of the isolated HE11 polarization pair. The next
# guided family (TE01/TM01/HE21) is the observed lower guard.
VECTOR_FIBER_SUBSPACE_SWEEP = copy.deepcopy(VECTOR_FIBER)
VECTOR_FIBER_SUBSPACE_SWEEP["name"] = "step-index fiber, HE11 pair subspace wavelength sweep"
VECTOR_FIBER_SUBSPACE_SWEEP["physics"]["em1"]["mode_count"] = 2
VECTOR_FIBER_SUBSPACE_SWEEP["study"] = {
    "type": "sweep", "parameter": "physics.em1.vacuum_wavelength",
    "values": {"unit": "um", "values": [1.5, 1.525, 1.55, 1.575, 1.6]},
    "tracking": {"method": "electric-l2-subspace-v1", "cluster_span_tolerance": 1e-4, "cluster_gap_threshold": 1e-3}}
EXAMPLES["vector_fiber_subspace_sweep"] = VECTOR_FIBER_SUBSPACE_SWEEP

# These examples are deliberately excluded from the optional Studio.
EXAMPLES.update(thermal_slab=THERMAL_SLAB, thermal_mixed=THERMAL_MIXED, thermal_regions=THERMAL_REGIONS)

TRANSIENT_THERMAL_UNIFORM = {
    'openphysics': '0.3', 'name': 'Insulated constant-source transient heat',
    'geometry': {'length_unit': 'm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 1, 'ymin': 0, 'ymax': 1}},
    'materials': {},
    'physics': {'heat1': {'type': 'thermal.transient2d', 'thermal_conductivity': '2.5 W/(m K)',
                         # c = 4 J/(m^3 K) is below the plausibility band: a manufactured solution
                         'volumetric_heat_capacity': {'value': '4 J/(m^3 K)',
                                                      'accept': {'W-MAGNITUDE': 'manufactured solution'}},
                         'initial_temperature': '300 K', 'prescribed_temperature': {},
                         'heat_source_density': '8 W/m^3'}},
    'mesh': {'subdivision_count': [4, 4]},
    'study': {'type': 'transient', 'time': {'unit': 's', 'values': [0., .1, .3]}},
    'results': {'save_fields': True, 'plots': False},
}
EXAMPLES['transient_thermal_uniform'] = TRANSIENT_THERMAL_UNIFORM
EXAMPLES['transient_thermal_regions'] = TRANSIENT_THERMAL_REGIONS


# Constant-boundary steady example; supported by the headless runner only.
THERMAL_BOUNDARY = {
    'openphysics': '0.3', 'name': 'Steady additive outward flux and convection',
    'geometry': {'length_unit': 'm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 1, 'ymin': 0, 'ymax': 1}},
    'materials': {},
    'physics': {'heat1': {'type': 'thermal.steady2d', 'thermal_conductivity': '2 W/(m K)',
                          'heat_source_density': '0 W/m^3', 'prescribed_temperature': {'left': '300 K'},
                          # 2 W/m^2 leaves the body through the right side
                          'inward_heat_flux': {'right': '-2 W/m^2'},
                          'convection': {'right': {'heat_transfer_coefficient': '4 W/(m^2 K)',
                                                   'ambient_temperature': '290 K'}}}},
    'mesh': {'subdivision_count': [8, 8]},
    'study': {'type': 'single'},
    'results': {'save_fields': True, 'plots': False},
}
EXAMPLES['thermal_boundary'] = THERMAL_BOUNDARY

# Convective cooling of a slab: insulated at x=0, convection at x=L, insulated top and
# bottom, so the field is one-dimensional in x and comparable with the
# refsol.transient_heat_robin.ConvectiveSlab series. Headless runner only (boundary layout).
TRANSIENT_THERMAL_BOUNDARY = {
    'openphysics': '0.3', 'name': 'Convective cooling of a slab',
    'geometry': {'length_unit': 'm', 'depth': None, 'domain': {'xmin': 0, 'xmax': 0.05, 'ymin': 0, 'ymax': 0.01}},
    'materials': {},
    'physics': {'heat1': {'type': 'thermal.transient2d', 'thermal_conductivity': '50 W/(m K)',
                         'volumetric_heat_capacity': '3600000 J/(m^3 K)',
                         'initial_temperature': '400 K', 'prescribed_temperature': {},
                         'heat_source_density': '0 W/m^3',
                         'convection': {'right': {'heat_transfer_coefficient': '500 W/(m^2 K)',
                                                  'ambient_temperature': '300 K'}}}},
    'mesh': {'subdivision_count': [20, 2]},
    'study': {'type': 'transient', 'time': {'unit': 's', 'values': [5.*i for i in range(17)]}},
    'results': {'save_fields': True, 'plots': False},
}
EXAMPLES['transient_thermal_boundary'] = TRANSIENT_THERMAL_BOUNDARY

from .electric_examples import ELECTRIC_RECTANGLE, JOULE_RECTANGLE, JOULE_TEMPERATURE, JOULE_TEMPERATURE_REGIONS
EXAMPLES.update(electric_rectangle=ELECTRIC_RECTANGLE, joule_rectangle=JOULE_RECTANGLE,
                joule_temperature=JOULE_TEMPERATURE, joule_temperature_regions=JOULE_TEMPERATURE_REGIONS)

from .mechanics_examples import ELASTIC_PLATE, ELASTIC_REGIONS, THERMOELASTIC_BAR, THERMOELASTIC_REGIONS
EXAMPLES.update(elastic_plate=ELASTIC_PLATE, thermoelastic_bar=THERMOELASTIC_BAR,
                elastic_regions=ELASTIC_REGIONS, thermoelastic_regions=THERMOELASTIC_REGIONS)

from .em_axisymmetric_examples import COIL_CYLINDER_IMPEDANCE, TM0_COAX_SLAB
EXAMPLES.update(coil_cylinder_impedance=COIL_CYLINDER_IMPEDANCE, tm0_coax_slab=TM0_COAX_SLAB)

from .flow_examples import FLOW_CHANNEL_POST, FLOW_LID_CAVITY, FLOW_PIPE_AXISYMMETRIC
EXAMPLES.update(flow_channel_post=FLOW_CHANNEL_POST, flow_pipe_axisymmetric=FLOW_PIPE_AXISYMMETRIC,
                flow_lid_cavity=FLOW_LID_CAVITY)

from .em_electrostatics_examples import ELECTROSTATICS_COAX_AXISYMMETRIC, ELECTROSTATICS_TWO_LAYER_CAPACITOR
EXAMPLES.update(em_electrostatics_two_layer_capacitor=ELECTROSTATICS_TWO_LAYER_CAPACITOR,
                em_electrostatics_coax_axisymmetric=ELECTROSTATICS_COAX_AXISYMMETRIC)

from .em_electrostatic_actuation_examples import ACTUATED_BEAM, RIPPLING_LAYER
EXAMPLES.update(em_actuated_beam=ACTUATED_BEAM, em_rippling_layer=RIPPLING_LAYER)

from .em_electroquasistatic_examples import (CHARGING_LAYERED_PLATE3D, CHARGING_TWO_LAYER_INSULATION, ELECTRODE_PAIR3D,
                                             LOSSY_BEAD_AXISYMMETRIC)
EXAMPLES.update(em_charging_two_layer_insulation=CHARGING_TWO_LAYER_INSULATION,
                em_lossy_bead_axisymmetric=LOSSY_BEAD_AXISYMMETRIC, em_charging_layered_plate3d=CHARGING_LAYERED_PLATE3D,
                em_electrode_pair3d=ELECTRODE_PAIR3D)

from .em_magnetostatics_examples import MAGNETOSTATICS_BUSBAR_PAIR, MAGNETOSTATICS_SOLENOID_AXISYMMETRIC
EXAMPLES.update(em_magnetostatics_busbar_pair=MAGNETOSTATICS_BUSBAR_PAIR,
                em_magnetostatics_solenoid_axisymmetric=MAGNETOSTATICS_SOLENOID_AXISYMMETRIC)

from .flow3d_examples import FLOW_DUCT_NAVIER_STOKES3D, FLOW_DUCT_NAVIER_STOKES3D_GMRES, FLOW_DUCT_STOKES3D
EXAMPLES.update(flow_duct_stokes3d=FLOW_DUCT_STOKES3D, flow_duct_navier_stokes3d=FLOW_DUCT_NAVIER_STOKES3D,
                flow_duct_navier_stokes3d_gmres=FLOW_DUCT_NAVIER_STOKES3D_GMRES)
from .em_electrostatics3d_examples import ELECTROSTATICS3D_LAYERED_PLATE, ELECTROSTATICS3D_SPHERICAL_CAPACITOR
EXAMPLES.update(em_electrostatics3d_layered_plate=ELECTROSTATICS3D_LAYERED_PLATE,
                em_electrostatics3d_spherical_capacitor=ELECTROSTATICS3D_SPHERICAL_CAPACITOR)
from .mechanics_nonlinear3d_examples import (CONTACT_SPHERE_ON_BLOCK, FINITE_PLASTICITY_BAR_STRETCH,
                                             FINITE_PLASTICITY_CAVITY_BLOCK, HYPERELASTIC_BLOCK_STRETCH,
                                             PLASTICITY_BAR_CYCLE, SLIDING_BLOCK_ON_PLANE, TWO_BLOCKS_SLIDING, PLASTICITY_CHABOCHE_CYCLE, PLASTICITY_LOAD_CASES,
                                             PLASTICITY_SOIL_TRIAXIAL)
EXAMPLES.update(plasticity_bar_cycle=PLASTICITY_BAR_CYCLE, plasticity_chaboche_cycle=PLASTICITY_CHABOCHE_CYCLE,
                plasticity_soil_triaxial=PLASTICITY_SOIL_TRIAXIAL, plasticity_load_cases=PLASTICITY_LOAD_CASES,
                hyperelastic_block_stretch=HYPERELASTIC_BLOCK_STRETCH,
                contact_sphere_on_block=CONTACT_SPHERE_ON_BLOCK, sliding_block_on_plane=SLIDING_BLOCK_ON_PLANE, two_blocks_sliding=TWO_BLOCKS_SLIDING,
                finite_plasticity_bar_stretch=FINITE_PLASTICITY_BAR_STRETCH,
                finite_plasticity_cavity_block=FINITE_PLASTICITY_CAVITY_BLOCK)
from .semiconductor2d_examples import SEMICONDUCTOR_MOS_CAPACITOR, SEMICONDUCTOR_PN_DIODE
EXAMPLES.update(semiconductor_pn_diode=SEMICONDUCTOR_PN_DIODE, semiconductor_mos_capacitor=SEMICONDUCTOR_MOS_CAPACITOR)
from .em_induction_heating3d_examples import INDUCTION_ROD_IN_SOLENOID
EXAMPLES.update(induction_rod_in_solenoid=INDUCTION_ROD_IN_SOLENOID)
from .piezoelectric_dynamic3d_examples import PIEZO_THICKNESS_ADMITTANCE, PIEZO_THICKNESS_RESONATOR
EXAMPLES.update(piezo_thickness_resonator=PIEZO_THICKNESS_RESONATOR,
                piezo_thickness_admittance=PIEZO_THICKNESS_ADMITTANCE)
from .em_magnetic3d_examples import EDDY_CURRENT_COAXIAL_LINE, MAGNETOSTATICS_IRON_ROD_IN_SOLENOID
EXAMPLES.update(magnetostatics_iron_rod_in_solenoid=MAGNETOSTATICS_IRON_ROD_IN_SOLENOID,
                eddy_current_coaxial_line=EDDY_CURRENT_COAXIAL_LINE)
from .em_driven3d_examples import EM_DRIVEN3D_DIELECTRIC_SLAB, EM_DRIVEN3D_INDUCTIVE_WINDOW, EM_DRIVEN3D_MATCHED_LAYER
EXAMPLES.update(em_driven3d_dielectric_slab=EM_DRIVEN3D_DIELECTRIC_SLAB,
                em_driven3d_inductive_window=EM_DRIVEN3D_INDUCTIVE_WINDOW,
                em_driven3d_matched_layer=EM_DRIVEN3D_MATCHED_LAYER)
from .mechanics_shell_examples import (PLATE_ANGLE_PLY_CLAMPED, PLATE_LAMINATE_RESERVE, PLATE_MINDLIN_SQUARE,
                                       SHELL_CROSS_PLY_PANEL, SHELL_LAMINATE_CYLINDER, SHELL_PLY_DISCOUNT_PANEL,
                                       SHELL_SCORDELIS_LO_ROOF)
EXAMPLES.update(plate_mindlin_square=PLATE_MINDLIN_SQUARE, plate_angle_ply_clamped=PLATE_ANGLE_PLY_CLAMPED,
                shell_scordelis_lo_roof=SHELL_SCORDELIS_LO_ROOF, shell_cross_ply_panel=SHELL_CROSS_PLY_PANEL,
                plate_laminate_reserve=PLATE_LAMINATE_RESERVE, shell_laminate_cylinder=SHELL_LAMINATE_CYLINDER,
                shell_ply_discount_panel=SHELL_PLY_DISCOUNT_PANEL)
from .mechanics_frame_examples import (FRAME_BEAM_MODES, FRAME_CANTILEVER_TIP_LOAD, FRAME_COLUMN_BUCKLING,
                                       FRAME_PORTAL_LATERAL_LOAD)
EXAMPLES.update(frame_cantilever_tip_load=FRAME_CANTILEVER_TIP_LOAD, frame_portal_lateral_load=FRAME_PORTAL_LATERAL_LOAD,
                frame_column_buckling=FRAME_COLUMN_BUCKLING, frame_beam_modes=FRAME_BEAM_MODES)
from .mechanics_dynamics3d_examples import (FATIGUE_POWER_CYCLE, PRESTRESSED_HARMONIC_TENSION_BAR, PRESTRESSED_MODES_TENSION_BAR,
                                            RANDOM_VIBRATION_CANTILEVER, RESPONSE_SPECTRUM_CANTILEVER,
                                            ROTATING_BLADE_OBLIQUE, ROTATING_OVERHUNG_ROTOR)
EXAMPLES.update(response_spectrum_cantilever=RESPONSE_SPECTRUM_CANTILEVER,
                random_vibration_cantilever=RANDOM_VIBRATION_CANTILEVER,
                fatigue_power_cycle=FATIGUE_POWER_CYCLE,
                prestressed_modes_tension_bar=PRESTRESSED_MODES_TENSION_BAR,
                prestressed_harmonic_tension_bar=PRESTRESSED_HARMONIC_TENSION_BAR,
                rotating_overhung_rotor=ROTATING_OVERHUNG_ROTOR, rotating_blade_oblique=ROTATING_BLADE_OBLIQUE)
from .mechanics_cyclic3d_examples import CYCLIC_FAN_BLADE_FORCE, CYCLIC_FAN_MODES, CYCLIC_HEATED_RING_MODES
EXAMPLES.update(cyclic_fan_modes=CYCLIC_FAN_MODES, cyclic_heated_ring_modes=CYCLIC_HEATED_RING_MODES,
                cyclic_fan_blade_force=CYCLIC_FAN_BLADE_FORCE)
from .vibroacoustic_exterior3d_examples import VIBRATING_BLOCK_IN_WATER
EXAMPLES.update(vibrating_block_in_water=VIBRATING_BLOCK_IN_WATER)
from .homogenization_examples import (HOMOGENIZATION_FIBER_COMPOSITE, HOMOGENIZATION_LAYER_STACK,
                                      HOMOGENIZATION_VIA_SHEET)
EXAMPLES.update(homogenization_fiber_composite=HOMOGENIZATION_FIBER_COMPOSITE,
                homogenization_via_sheet=HOMOGENIZATION_VIA_SHEET, homogenization_layer_stack=HOMOGENIZATION_LAYER_STACK)
from .topology2d_examples import TOPOLOGY_CANTILEVER2D
EXAMPLES.update(topology_cantilever2d=TOPOLOGY_CANTILEVER2D)
from .mechanics_shell_path_examples import SHELL_ROOF_SNAP_THROUGH
EXAMPLES.update(shell_roof_snap_through=SHELL_ROOF_SNAP_THROUGH)
from .mechanics_frame_large_examples import FRAME_LEE_LARGE_DISPLACEMENT
EXAMPLES.update(frame_lee_large_displacement=FRAME_LEE_LARGE_DISPLACEMENT)
from .conjugate_examples import (CONJUGATE_HEAT_BLOCK_DUCT3D, CONJUGATE_HEAT_CHIP_CHANNEL,
                                 TRANSIENT_CONJUGATE_HEAT_CHANNEL)
EXAMPLES.update(conjugate_chip_channel=CONJUGATE_HEAT_CHIP_CHANNEL, conjugate_block_duct3d=CONJUGATE_HEAT_BLOCK_DUCT3D,
                transient_conjugate_channel=TRANSIENT_CONJUGATE_HEAT_CHANNEL)
from .buoyant_examples import BUOYANT_CAVITY, BUOYANT_CUBE3D, BUOYANT_DOUBLE_GLAZING, BUOYANT_DOUBLE_GLAZING3D
EXAMPLES.update(buoyant_cavity=BUOYANT_CAVITY, buoyant_double_glazing=BUOYANT_DOUBLE_GLAZING,
                buoyant_cube3d=BUOYANT_CUBE3D, buoyant_double_glazing3d=BUOYANT_DOUBLE_GLAZING3D)
from .low_mach_buoyant_examples import LOW_MACH_HOT_WALL_GAP
EXAMPLES.update(low_mach_hot_wall_gap=LOW_MACH_HOT_WALL_GAP)
from .transient_buoyant_examples import TRANSIENT_BUOYANT_CAVITY, TRANSIENT_BUOYANT_GLAZING_WARMUP
EXAMPLES.update(transient_buoyant_cavity=TRANSIENT_BUOYANT_CAVITY,
                transient_buoyant_glazing_warmup=TRANSIENT_BUOYANT_GLAZING_WARMUP)
from .state_space_examples import STATE_SPACE_ARM, STATE_SPACE_CHIP_PLATE
EXAMPLES.update(state_space_chip_plate=STATE_SPACE_CHIP_PLATE, state_space_arm=STATE_SPACE_ARM)
from .transient_flow_examples import TRANSIENT_CHANNEL_STARTUP, TRANSIENT_DUCT_STARTUP3D
EXAMPLES.update(transient_channel_startup=TRANSIENT_CHANNEL_STARTUP, transient_duct_startup3d=TRANSIENT_DUCT_STARTUP3D)
from .mechanics_contact2d_examples import CONTACT_CYLINDER_ON_BLOCK, SLIDING_CYLINDER_ON_BLOCK
EXAMPLES.update(contact_cylinder_on_block=CONTACT_CYLINDER_ON_BLOCK, sliding_cylinder_on_block=SLIDING_CYLINDER_ON_BLOCK)
from .phase_change2d_examples import PHASE_CHANGE_NEUMANN_STRIP, PHASE_CHANGE_PARAFFIN_IN_ALUMINIUM
EXAMPLES.update(phase_change_neumann_strip=PHASE_CHANGE_NEUMANN_STRIP)
EXAMPLES.update(phase_change_paraffin_in_aluminium=PHASE_CHANGE_PARAFFIN_IN_ALUMINIUM)
from .mechanics_explicit3d_examples import EXPLICIT_BAR_IMPACT, EXPLICIT_SPHERE_INDENTATION, EXPLICIT_TAYLOR_BAR
EXAMPLES.update(explicit_bar_impact=EXPLICIT_BAR_IMPACT, explicit_sphere_indentation=EXPLICIT_SPHERE_INDENTATION,
                explicit_taylor_bar=EXPLICIT_TAYLOR_BAR)
from .species_transport2d_examples import SPECIES_CHANNEL_STOKES_REACTOR, SPECIES_TUBULAR_REACTOR
EXAMPLES.update(species_tubular_reactor=SPECIES_TUBULAR_REACTOR,
                species_channel_stokes_reactor=SPECIES_CHANNEL_STOKES_REACTOR)
from .mechanics_fracture2d_examples import PHASE_FIELD_EDGE_CRACK
EXAMPLES.update(phase_field_edge_crack=PHASE_FIELD_EDGE_CRACK)
from .mechanics_laminate_damage2d_examples import LAMINATE_DAMAGE_OPEN_HOLE, LAMINATE_DAMAGE_STRIP
EXAMPLES.update(laminate_damage_strip=LAMINATE_DAMAGE_STRIP, laminate_damage_open_hole=LAMINATE_DAMAGE_OPEN_HOLE)
from .mechanics_fracture3d_examples import PHASE_FIELD_EDGE_CRACK3D
EXAMPLES.update(phase_field_edge_crack3d=PHASE_FIELD_EDGE_CRACK3D)
from .thin_film2d_examples import THIN_FILM_JOURNAL_BEARING, THIN_FILM_SQUEEZED_PLATE, THIN_FILM_THRUST_PAD
EXAMPLES.update(thin_film_journal_bearing=THIN_FILM_JOURNAL_BEARING, thin_film_thrust_pad=THIN_FILM_THRUST_PAD,
                thin_film_squeezed_plate=THIN_FILM_SQUEEZED_PLATE)
from .participating_radiation2d_examples import (PARTICIPATING_FIBROUS_INSULATION, PARTICIPATING_FURNACE_SQUARE,
                                                 PARTICIPATING_GAS_SLAB)
EXAMPLES.update(participating_gas_slab=PARTICIPATING_GAS_SLAB, participating_furnace_square=PARTICIPATING_FURNACE_SQUARE,
                participating_fibrous_insulation=PARTICIPATING_FIBROUS_INSULATION)
from .acoustics_thermoviscous2d_examples import (BONDED_FILM_ABSORBER, PERFORATED_ABSORBER, PERFORATED_LINED_DUCT, POROUS_LINED_DUCT, SCREEN_ABSORBER,
                                                 THERMOVISCOUS_MICROPHONE_GAP, THERMOVISCOUS_RESONATOR, THERMOVISCOUS_SLIT)
EXAMPLES.update(thermoviscous_slit=THERMOVISCOUS_SLIT, thermoviscous_resonator=THERMOVISCOUS_RESONATOR,
                thermoviscous_microphone_gap=THERMOVISCOUS_MICROPHONE_GAP, porous_lined_duct=POROUS_LINED_DUCT,
                perforated_absorber=PERFORATED_ABSORBER, perforated_lined_duct=PERFORATED_LINED_DUCT,
                screen_absorber=SCREEN_ABSORBER, bonded_film_absorber=BONDED_FILM_ABSORBER)
from .fsi2d_examples import FSI_FLAP_STARTUP, FSI_FLAP_STEADY
EXAMPLES.update(fsi_flap_steady=FSI_FLAP_STEADY, fsi_flap_startup=FSI_FLAP_STARTUP)
from .richards2d_examples import RICHARDS_COLUMN_SALT, RICHARDS_DAM_RAIN, RICHARDS_RAIN_DITCH
EXAMPLES.update(richards_rain_ditch=RICHARDS_RAIN_DITCH, richards_dam_rain=RICHARDS_DAM_RAIN,
                richards_column_salt=RICHARDS_COLUMN_SALT)
from .compressible_flow2d_examples import (COMPRESSIBLE_CONE_TAYLOR_MACCOLL, COMPRESSIBLE_CONICAL_NOZZLE,
                                           COMPRESSIBLE_WEDGE_OBLIQUE_SHOCK)
EXAMPLES.update(compressible_wedge_oblique_shock=COMPRESSIBLE_WEDGE_OBLIQUE_SHOCK,
                compressible_cone_taylor_maccoll=COMPRESSIBLE_CONE_TAYLOR_MACCOLL,
                compressible_conical_nozzle=COMPRESSIBLE_CONICAL_NOZZLE)
from .mhd2d_examples import (MHD_CHANNEL_BRAKE2D, MHD_DUCT_LITHIUM_HUNT, MHD_DUCT_THICK_WALLS,
                             MHD_PUMP2D)
EXAMPLES.update(mhd_duct_lithium_hunt=MHD_DUCT_LITHIUM_HUNT, mhd_duct_thick_walls=MHD_DUCT_THICK_WALLS,
                mhd_channel_brake2d=MHD_CHANNEL_BRAKE2D, mhd_pump2d=MHD_PUMP2D)
from .mechanics_cohesive2d_examples import COHESIVE_DOUBLE_CANTILEVER_BEAM
EXAMPLES.update(cohesive_double_cantilever_beam=COHESIVE_DOUBLE_CANTILEVER_BEAM)
from .mechanics_crack3d_examples import SURFACE_CRACK_PLATE
EXAMPLES.update(surface_crack_plate=SURFACE_CRACK_PLATE)
from .tracing3d_examples import (TRACING_ELECTRON_GAP, TRACING_GLASS_BALL_RAYS,
                                  TRACING_PROTON_CYCLOTRON, TRACING_SETTLING_DUCT)
EXAMPLES.update(tracing_electron_gap=TRACING_ELECTRON_GAP, tracing_proton_cyclotron=TRACING_PROTON_CYCLOTRON,
                tracing_settling_duct=TRACING_SETTLING_DUCT, tracing_glass_ball_rays=TRACING_GLASS_BALL_RAYS)
from .mhd3d_examples import MHD_MAGNET_ENTRY3D, MHD_MAGNET_EXIT3D  # noqa: E402
EXAMPLES.update(mhd_magnet_exit3d=MHD_MAGNET_EXIT3D, mhd_magnet_entry3d=MHD_MAGNET_ENTRY3D)
from .mhd_duct_heat2d_examples import (MHD_DUCT_HEAT_ENTRY, MHD_DUCT_HEAT_SIDE_WALL,
                                       MHD_DUCT_HEAT_UPWARD)
EXAMPLES.update(mhd_duct_heat_side_wall=MHD_DUCT_HEAT_SIDE_WALL, mhd_duct_heat_entry=MHD_DUCT_HEAT_ENTRY,
                mhd_duct_heat_upward=MHD_DUCT_HEAT_UPWARD)
from .elastohydrodynamic_contact_examples import EHL_BALL_ON_RACE, EHL_ROLLER_ON_FLAT, EHL_SLIDING_ROLLERS
EXAMPLES.update(ehl_ball_on_race=EHL_BALL_ON_RACE, ehl_roller_on_flat=EHL_ROLLER_ON_FLAT,
                ehl_sliding_rollers=EHL_SLIDING_ROLLERS)
from .mechanics_cohesive3d_examples import COHESIVE3D_DOUBLE_CANTILEVER_BEAM, COHESIVE3D_END_LOADED_SPLIT
EXAMPLES.update(cohesive3d_double_cantilever_beam=COHESIVE3D_DOUBLE_CANTILEVER_BEAM,
                cohesive3d_end_loaded_split=COHESIVE3D_END_LOADED_SPLIT)

from .mechanics_connections3d_examples import BOLTED_PLATES, MOTOR_BRACKET_MODES
EXAMPLES.update(bolted_plates=BOLTED_PLATES, motor_bracket_modes=MOTOR_BRACKET_MODES)

from .mechanics_shell_modes_examples import (PLATE_MODES_SQUARE, PLATE_SHEAR_BUCKLING, SHELL_CYLINDER_BUCKLING,
                                             SHELL_MODES_PANEL)
EXAMPLES.update(plate_modes_square=PLATE_MODES_SQUARE, plate_shear_buckling=PLATE_SHEAR_BUCKLING,
                shell_modes_panel=SHELL_MODES_PANEL, shell_cylinder_buckling=SHELL_CYLINDER_BUCKLING)

# ----------------------------------------------------------------------------- every example, by name

#: the examples kept as files (examples/simcase in the repository), packed by tools/pack_examples.py
PACKED_FILE = "example_documents.json"


@functools.lru_cache(maxsize=1)
def _packed() -> dict:
    return json.loads(resources.files(__package__).joinpath(PACKED_FILE).read_text(encoding="utf-8"))


def names() -> list:
    """The names ``python -m simcase example`` takes: ``EXAMPLES`` and the packed files."""
    return sorted({*EXAMPLES, *_packed()})


def document(name) -> dict:
    """A copy of the example ``name``; KeyError for another name."""
    return copy.deepcopy(EXAMPLES[name] if name in EXAMPLES else _packed()[name])


def needs_meshloom(data) -> bool:
    """Whether the document has a ``3d`` component that meshloom meshes: any but one ``layers`` feature, a grid of
    hexahedra and the types that mesh their body themselves."""
    from .geometry_engine3d import OWN_GRID_TYPES
    geometry = data["geometry"]
    if (geometry.get("version") != 1 or (data.get("mesh") or {}).get("element_type") == "hexahedron"
            or any(entry["type"] in OWN_GRID_TYPES for entry in data["physics"].values())):
        return False
    from .geometry_document import parse
    from .mesh3d_estimate import route_of
    return any(c.dimension == "3d" and route_of(c) != "extrude" for c in parse(data).components.values())


def needs(data) -> list:
    """The packages beyond simcase's own that the document's run needs: ``meshloom``, ``pyamg`` (a flow whose solver is not the direct one)."""
    amg = any(entry["type"].startswith("flow.") and entry.get("solver", "direct") != "direct"
                for entry in data["physics"].values())
    return ["meshloom"] * needs_meshloom(data) + ["pyamg"] * amg


def table() -> list:
    """``[(name, [physics types], description, needs)]`` of every example, by name."""
    rows = []
    for name in names():
        data = document(name)
        rows.append((name, [entry["type"] for entry in data["physics"].values()], data["name"], needs(data)))
    return rows
