# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol's public API against the units convention: the API units scan.

The rule, the module lists and the structural names are shared with galerkin and physmat
in tests/_support/ (api_scan.py and its JSON files). This file holds refsol's part:
api_units_allowlist.json next to it is empty (since L3 commit 13; physmat's since L1
commit 3) and may not grow, so no public callable may violate the rule. Every refsol module is public. docs/development.md describes the scan.
"""
from pathlib import Path

import pytest

import api_scan

PACKAGE = "refsol"
ALLOWLIST = Path(__file__).with_name("api_units_allowlist.json")

# Valid calls for the TypeError clause, keyed "module:callable": each returns the callable
# and keyword arguments that make a valid call. A module needs them once it has no
# allowlist entries and takes a quantity.
P2 = [[0.1, 0.2], [0.3, 0.4]]
SLAB = dict(length=1.0, thermal_conductivity=2.5, volumetric_heat_capacity=4.0)
PLUG = dict(thickness=(1e-3, 1e-5), velocity=0.14, thermal_conductivity=(0.6, 1.2), volumetric_heat_capacity=(4.18e6, 4.18e8))


def _case(module, name, **kwargs):
    """A case calling ``module.name`` (``Class.method`` on an instance from ``_instances``)."""
    def make():
        import importlib
        mod = importlib.import_module(f"refsol.{module}")
        if "." in name:
            cls, method = name.split(".")
            return getattr(_instances(mod)[cls], method), kwargs
        return getattr(mod, name), kwargs
    return make


def _instances(mod):
    import numpy as np
    from refsol import plug_flow_wall as pf, reacting_species as rs, transient_heat_multilayer as ml, transient_heat_robin as rb
    if mod is pf:
        return {"PlugFlowWall": pf.PlugFlowWall(**PLUG)}
    if mod is rs:
        return {"RotatingGaussian": rs.rotating_gaussian(angular_velocity=6.283185307179586, diffusion_coefficient=1e-4,
                                                         length=0.05, position=(0.25, 0.0), reference_concentration=1.0)}
    if mod is ml:
        return {"LayeredWall": ml.LayeredWall(position=[0., .01, .03], thermal_conductivity=[45., .5],
                                              volumetric_heat_capacity=[3.6e6, 1.2e6])}
    return {"ConvectiveSlab": rb.ConvectiveSlab(**SLAB, heat_transfer_coefficient=5.0, ambient_temperature=300.0,
                                                initial_temperature=350.0),
            "FluxSlab": rb.FluxSlab(**SLAB, inward_heat_flux=100.0, initial_temperature=300.0),
            "PeriodicAmbientSlab": rb.PeriodicAmbientSlab(**SLAB, heat_transfer_coefficient=5.0,
                                                          ambient_temperature=300.0, temperature_difference=20.0,
                                                          angular_frequency=2*np.pi)}


_HEAT = [
    ("thermal", "slab", dict(points=P2, length=1.0, thermal_conductivity=2.0, prescribed_temperature=(300.0, 310.0))),
    ("thermal", "sine_manufactured", dict(points=P2, length=(1.0, 1.0), thermal_conductivity=1.0,
                                          reference_temperature=300.0, temperature_difference=1.0)),
    ("thermal3d", "sine_product", dict(points=[[0.1, 0.2, 0.3]], length=(1.0, 1.0, 1.0), thermal_conductivity=1.0,
                                       reference_temperature=300.0, temperature_difference=1.0)),
    ("thermal3d", "layered_slab", dict(points=[[0.0, 0.0, 0.5]], position=[0.0, 1.0], thermal_conductivity=[1.0],
                                       prescribed_temperature=(300.0, 310.0))),
    ("thermal_boundary", "dirichlet_robin_slab", dict(length=1.0, thermal_conductivity=2.5, prescribed_temperature=320.0,
                                                      heat_source_density=5.0, inward_heat_flux=-0.7,
                                                      heat_transfer_coefficient=10.0, ambient_temperature=300.0)),
    ("thermal_boundary", "robin_only_slab", dict(length=1.0, thermal_conductivity=2.5, heat_transfer_coefficient=(8.0, 12.0),
                                                 ambient_temperature=(300.0, 310.0), heat_source_density=5.0,
                                                 inward_heat_flux=(-0.7, 0.2))),
    ("thermal_boundary", "sine_flux", dict(points=P2, thermal_conductivity=2.5)),
    ("thermal_boundary", "sine_source", dict(points=P2, thermal_conductivity=2.5)),
    ("thermal_convection", "ConvectionRectangle", dict(length=(0.6, 1.0), thermal_conductivity=52.0,
                                                       heat_transfer_coefficient=750.0, prescribed_temperature=373.15,
                                                       ambient_temperature=273.15)),
    ("thermal_multilayer", "layered_slab", dict(points=[[0.01, 0.0]], position=[0.0, 0.02, 0.05],
                                                thermal_conductivity=[15.0, 0.8], prescribed_temperature=(420.0, 300.0),
                                                heat_source_density=[2e5, -3e4])),
    ("thermal_multilayer", "composite_cylinder", dict(points=[[0.012, 0.0]], position=[0.01, 0.015, 0.03],
                                                      thermal_conductivity=[50.0, 0.25],
                                                      prescribed_temperature=(500.0, 310.0),
                                                      heat_source_density=[1e6, 0.0])),
    ("transient_heat", "uniform_insulated", dict(points=P2, time=2.0, volumetric_heat_capacity=4.0, heat_source_density=-8.0,
                                                 initial_temperature=300.0, initial_time=0.0)),
    ("transient_heat", "moving_affine", dict(points=P2, time=0.2, thermal_conductivity=2.5, volumetric_heat_capacity=4.0,
                                             initial_time=0.0)),
    ("transient_heat", "sine_manufactured", dict(points=P2, time=0.5, thermal_conductivity=2.5, volumetric_heat_capacity=4.0)),
    ("transient_heat", "p1_matrices", dict(nodes=[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]], triangles=[[0, 1, 2]],
                                           thermal_conductivity=1.0, volumetric_heat_capacity=4.0)),
    ("transient_heat", "backward_euler_amplitude", dict(decay_rate=2.0, time=[0.0, 0.1, 0.3])),
    ("transient_heat_multilayer", "LayeredWall", dict(position=[0.0, 0.01, 0.03], thermal_conductivity=[45.0, 0.5],
                                                      volumetric_heat_capacity=[3.6e6, 1.2e6])),
    ("transient_heat_multilayer", "LayeredWall.fields", dict(points=[[0.01, 0.0]], time=1.0, prescribed_temperature=(400.0, 300.0),
                                                             temperature_difference=[60.0, -25.0])),
    ("transient_heat_multilayer", "LayeredWall.source_amplitudes", dict(initial_temperature=300.0,
                                                                        heat_source_density=[2e5, 5e4], terms=3)),
    ("transient_heat_multilayer", "LayeredWall.source_driven", dict(points=[[0.01, 0.0]], time=1.0, initial_temperature=300.0,
                                                                    heat_source_density=[2e5, 5e4], terms=3)),
    ("plug_flow_wall", "PlugFlowWall", PLUG),
    ("plug_flow_wall", "PlugFlowWall.validity", dict(position=1.0)),
    ("plug_flow_wall", "PlugFlowWall.bulk_temperature", dict(position=1.0, time=10.0, temperature_difference=1.0)),
    ("transient_heat_robin", "ConvectiveSlab", dict(SLAB, heat_transfer_coefficient=5.0, ambient_temperature=300.0,
                                                    initial_temperature=350.0)),
    ("transient_heat_robin", "ConvectiveSlab.temperature", dict(points=[0.5], time=0.2, relative_tolerance=1e-13)),
    ("transient_heat_robin", "ConvectiveSlab.outward_heat_flux", dict(time=0.2, relative_tolerance=1e-13)),
    ("transient_heat_robin", "FluxSlab", dict(SLAB, inward_heat_flux=100.0, initial_temperature=300.0)),
    ("transient_heat_robin", "FluxSlab.temperature", dict(points=[0.5], time=0.2, relative_tolerance=1e-13)),
    ("transient_heat_robin", "FluxSlab.mean_temperature", dict(time=0.2)),
    ("transient_heat_robin", "PeriodicAmbientSlab", dict(SLAB, heat_transfer_coefficient=5.0, ambient_temperature=300.0,
                                                         temperature_difference=20.0, angular_frequency=6.0)),
    ("transient_heat_robin", "PeriodicAmbientSlab.discrete_wavenumber", dict(time_step=0.01)),
    ("transient_heat_robin", "PeriodicAmbientSlab.complex_amplitude", dict(points=[0.5], time_step=0.01)),
    ("transient_heat_robin", "PeriodicAmbientSlab.ambient", dict(time=0.3)),
    ("transient_heat_robin", "PeriodicAmbientSlab.temperature", dict(points=[0.5], time=0.3)),
    ("transient_heat_robin", "PeriodicAmbientSlab.outward_heat_flux", dict(time=0.3)),
]
_JOULE_LAW = dict(prescribed_temperature=(300.0, 300.0), reference_conductivity=1.0,
                  conductivity_temperature_coefficient=-0.005, reference_temperature=300.0, thermal_conductivity=1.0)
_JOULE = [
    ("joule_slab", "constant_conductivity", dict(length=1.0, prescribed_electric_potential=(1.0, 0.0),
                                                 prescribed_temperature=(300.0, 310.0), electrical_conductivity=1.0,
                                                 thermal_conductivity=1.0, reference_temperature=300.0)),
    ("joule_slab", "voltage_driven", dict(_JOULE_LAW, length=1.0, prescribed_electric_potential=(1.0, 0.0))),
    ("joule_slab", "drop_scale", dict(reference_conductivity=1.0, conductivity_temperature_coefficient=0.5,
                                      thermal_conductivity=1.0)),
    ("joule_slab", "fold_current", dict(_JOULE_LAW, length=1.0)),
    ("joule_slab", "current_driven", dict(_JOULE_LAW, length=1.0, current_density=1.0,
                                          prescribed_electric_potential=0.0)),
]
_ELASTIC = dict(youngs_modulus=70e9, poisson_ratio=0.3, plane="stress")
_THERMOELASTIC = dict(_ELASTIC, stress_free_temperature=300.0, linear_expansion_coefficient=2e-5)
_STRIP = dict(thickness=[1e-3, 2e-3], youngs_modulus=[70e9, 200e9], poisson_ratio=[0.3, 0.3],
              linear_expansion_coefficient=[23e-6, 12e-6], temperature_change=80.0, length=0.02)
_PAIRS = dict(thickness=(1e-3, 2e-3), youngs_modulus=(70e9, 200e9), linear_expansion_coefficient=(23e-6, 12e-6),
              temperature_change=80.0)
_NORMALS = [[1.0, 0.0], [0.0, 1.0]]
_MECHANICS = [
    ("bimetal", "curvature", dict(thickness=[1e-3, 2e-3], youngs_modulus=[70e9, 200e9],
                                  linear_expansion_coefficient=[23e-6, 12e-6], temperature_change=80.0)),
    ("bimetal", "timoshenko_curvature", _PAIRS),
    ("bimetal", "villarceau_curvature", _PAIRS),
    ("bimetal", "stoney_uniaxial_curvature", dict(thickness=(1e-6, 5e-4), youngs_modulus=170e9, stress=1e8)),
    ("bimetal", "strip_fields", dict(_STRIP, points=[[5e-4, 0.01]])),
    ("bimetal", "end_traction", dict(_STRIP, points=[[5e-4, 0.0]], normals=[[0.0, -1.0]])),
    ("elasticity", "stress_from_strain", dict(_ELASTIC, strain=[[1e-4, 2e-4, 3e-4]])),
    ("elasticity", "affine", dict(_ELASTIC, points=P2, displacement_gradient=[[1e-4, 2e-5], [0.0, -3e-5]],
                                  displacement=(1e-6, 0.0))),
    ("elasticity", "sine_manufactured", dict(_ELASTIC, points=P2)),
    ("elasticity_multilayer", "laminate_axial", dict(points=[[0.1, 0.004]], position=[0.0, 0.003, 0.008],
                                                     youngs_modulus=[70e9, 200e9], poisson_ratio=[0.3, 0.25],
                                                     strain_xx=1e-3, plane="strain")),
    ("elasticity_multilayer", "series_bar", dict(points=[[0.004, 0.1]], position=[0.0, 0.003, 0.008],
                                                 youngs_modulus=[70e9, 200e9], poisson_ratio=[0.0, 0.0],
                                                 stress_xx=1e6, plane="stress")),
    ("elasticity_multilayer", "composite_cylinder", dict(points=[[0.012, 0.0]], position=[0.01, 0.015, 0.03],
                                                         youngs_modulus=[70e9, 200e9], poisson_ratio=[0.3, 0.25],
                                                         plane="strain", gauge_pressure=(1e6, 0.0),
                                                         linear_expansion_coefficient=[2e-5, 1e-5],
                                                         temperature_change=[[10.0, 0.0], [10.0, 0.0]])),
    ("elasticity_traction", "traction_from_stress", dict(normals=_NORMALS, stress=[[1e6, 2e6, 3e6], [1e6, 2e6, 3e6]])),
    ("elasticity_traction", "uniaxial", dict(_ELASTIC, points=P2, stress_xx=1e6)),
    ("elasticity_traction", "shear", dict(_ELASTIC, points=P2, stress_xy=1e6)),
    ("elasticity_traction", "polynomial_manufactured", dict(_ELASTIC, points=P2)),
    ("elasticity_traction", "polynomial_traction", dict(_ELASTIC, points=P2, normals=_NORMALS)),
    ("elasticity_traction", "polynomial_resultants", _ELASTIC),
    ("thermoelastic_traction", "parent_state", dict(_THERMOELASTIC, strain=[[1e-4, 2e-4, 3e-4]], temperature=[320.0])),
    ("thermoelastic_traction", "traction_from_stress", dict(normals=_NORMALS, stress=[[[1e6, 0.0, 0.0], [0.0, 2e6, 0.0],
                                                                                      [0.0, 0.0, 0.0]]] * 2)),
    ("thermoelastic_traction", "uniform_combined", dict(_THERMOELASTIC, points=P2, temperature_change=20.0,
                                                        stress=(8e6, -2e6, 3e6), displacement=(2e-5, -1e-5))),
    ("thermoelastic_traction", "polynomial_manufactured", dict(_THERMOELASTIC, points=P2)),
    ("thermoelasticity", "state_from_3d", dict(_THERMOELASTIC, strain=[[1e-4, 2e-4, 3e-4]], temperature=[320.0])),
    ("thermoelasticity", "uniform_free", dict(_THERMOELASTIC, points=P2, temperature_change=20.0)),
    ("thermoelasticity", "uniform_constrained", dict(_THERMOELASTIC, points=P2, temperature_change=20.0)),
    ("thermoelasticity", "linear_temperature", dict(_THERMOELASTIC, points=P2, temperature_change=10.0,
                                                    temperature_gradient=20.0)),
    ("thermoelasticity", "sine_manufactured", dict(_THERMOELASTIC, points=P2, temperature_difference=20.0,
                                                   displacement=(1e-4, 6e-5), length=(1.0, 1.0))),
]
_COAX = dict(position=(1.0, 3.0), prescribed_electric_potential=(1.0, 0.0))
LOSSY_PAIR = dict(relative_permittivity=(2.0, 5.0), electrical_conductivity=(1e-10, 3e-11))
_ELECTROSTATICS = [
    ("electrostatics", "coax_capacitance", dict(position=(1.0, 3.0), relative_permittivity=2.2 + 0.044j)),
    ("electrostatics", "two_layer_plate_capacitance", dict(thickness=(3e-4, 7e-4), relative_permittivity=(2.0, 5.0),
                                                           length=2e-3)),
    ("electroquasistatic", "layered_plate_admittance", dict(thickness=(0.1, 0.2), **LOSSY_PAIR, frequency=50.0)),
    ("electroquasistatic", "two_shell_admittance", dict(position=(0.5, 0.75, 1.0), **LOSSY_PAIR, frequency=50.0)),
    ("electroquasistatic", "two_layer_plate_step", dict(thickness=(0.1, 0.2), **LOSSY_PAIR, electric_potential=1.0,
                                                        time=1e-3)),
    ("electroquasistatic", "two_shell_step", dict(position=(0.5, 0.75, 1.0), **LOSSY_PAIR, electric_potential=1.0,
                                                  time=1e-3)),
    ("electroquasistatic", "sphere_in_ball_potential", dict(position=(0.0, 0.5), radius=(1.0, 3.0), **LOSSY_PAIR,
                                                            electric_field=1.0, frequency=50.0)),
    ("electroquasistatic", "sphere_in_ball_step", dict(position=(0.0, 0.5), radius=(1.0, 3.0), **LOSSY_PAIR,
                                                       electric_field=1.0, time=1e-3)),
    ("electrostatics", "concentric_sphere_capacitance", dict(position=(0.5, 1.0), relative_permittivity=2.0)),
    ("electrostatics", "layered_plate_capacitance", dict(thickness=(0.1, 0.2), relative_permittivity=(2.0, 5.0),
                                                         length=(1.0, 1.0))),
    ("electrostatics", "two_shell_capacitance_matrix", dict(position=(0.5, 0.75, 1.0),
                                                            relative_permittivity=(2.0, 5.0))),
    ("electrostatics", "open_shell_capacitance_matrix", dict(position=(0.5, 0.75, 1.0),
                                                             relative_permittivity=(3.0, 2.0))),
    ("electrostatics", "two_sphere_capacitance_matrix", dict(position=(0.5, 0.25), length=1.0)),
    ("electrostatics", "sphere_over_ground_plane_capacitance", dict(position=(0.5, 0.75))),
    ("electrostatics", "disk_over_ground_plane_capacitance", dict(position=(0.5, 0.25))),
    # re-exported by refsol.electrostatics (their own module, metallic, is clean since L3 commit 12)
    ("metallic", "coax_potential", dict(_COAX, points=P2)),
    ("metallic", "coax_field_magnitude", dict(_COAX, points=P2)),
]
_MAGNETOSTATICS = [
    ("magnetostatics", "coax_fields", dict(points=[[0.5e-3, 0.0]], position=(1e-3, 3e-3), current=1.0,
                                           relative_permeability=(50.0, 1.0))),
    ("magnetostatics", "coax_inductance_per_depth", dict(position=(1e-3, 3e-3), relative_permeability=(50.0, 1.0))),
    ("magnetostatics", "coax_energy_per_depth", dict(position=(1e-3, 3e-3), current=1.0,
                                                     relative_permeability=(50.0, 1.0))),
    ("magnetostatics", "thick_coax_fields", dict(points=[[0.5e-3, 0.0]], position=(1e-3, 3e-3, 3.5e-3), current=1.0,
                                                 relative_permeability=1.0)),
    ("magnetostatics", "thick_coax_inductance_per_depth", dict(position=(1e-3, 3e-3, 3.5e-3),
                                                               relative_permeability=1.0)),
    ("magnetostatics", "thick_coax_energy_per_depth", dict(position=(1e-3, 3e-3, 3.5e-3), current=1.0,
                                                           relative_permeability=1.0)),
    ("magnetostatics", "layered_slab_fields", dict(points=[[0.5e-3, 0.0]], position=[0.0, 1e-3, 2e-3],
                                                   relative_permeability=[1.0, 100.0], current_density=1e6)),
    ("magnetostatics", "layered_slab_energy_per_depth", dict(position=[0.0, 1e-3, 2e-3],
                                                             relative_permeability=[1.0, 100.0], current_density=1e6,
                                                             length=1e-3)),
    ("magnetostatics", "sine_fields", dict(points=P2, relative_permeability=1.0)),
    ("magnetostatics", "sine_energy_per_depth", dict(relative_permeability=1.0)),
    ("magnetostatics", "uniform_patch_fields", dict(points=P2, magnetic_flux_density=1.0, relative_permeability=1.0)),
    ("magnetostatics", "uniform_patch_energy", dict(magnetic_flux_density=1.0, length=(1.0, 1.0),
                                                    relative_permeability=1.0)),
    ("magnetostatics", "solenoid_fields", dict(points=[[1e-3, 0.0]], position=(2e-3, 3e-3), current_density=1e6,
                                               relative_permeability=1000.0)),
    ("magnetostatics", "solenoid_energy", dict(position=(2e-3, 3e-3), current_density=1e6, length=2e-3,
                                               relative_permeability=1000.0)),
    ("magnetostatics", "solenoid_inductance", dict(position=(2e-3, 3e-3), length=2e-3, relative_permeability=1000.0)),
    ("magnetostatics", "axisymmetric_sine_fields", dict(points=P2, relative_permeability=1.0)),
    ("magnetostatics", "axisymmetric_sine_energy", dict(relative_permeability=1.0)),
]
_WIRE = dict(radius=1e-3, electrical_conductivity=5.8e7, frequency=1e4, relative_permeability=1.0)
_COAX3 = dict(position=(1e-3, 3e-3, 3.5e-3), electrical_conductivity=5.8e7, frequency=1e4, relative_permeability=1.0)
_WIRE_RETURN = dict(position=(1e-3, 3e-3), electrical_conductivity=5.8e7, frequency=1e4, relative_permeability=1.0)
_SLOT = dict(thickness=(1e-3, 0.5e-3), length=0.5e-3, electrical_conductivity=5.8e7, frequency=1e4, relative_permeability=1.0)
_EDDY = [
    ("eddy_current", "wire_impedance", _WIRE),
    ("eddy_current", "wire_fields", dict(_WIRE, points=[[0.5e-3, 0.0]], current=1.0 + 0.5j)),
    ("eddy_current", "wire_return_impedance", dict(_WIRE_RETURN)),
    ("eddy_current", "wire_return_fields", dict(_WIRE_RETURN, points=[[2e-3, 0.0]], current=1.0)),
    ("eddy_current", "coax_impedance", _COAX3),
    ("eddy_current", "coax_fields", dict(_COAX3, points=[[0.5e-3, 0.0]], current=1.0)),
    ("eddy_current", "slot_bar_impedance", _SLOT),
    ("eddy_current", "slot_bar_fields", dict(_SLOT, points=[[1e-3, 0.0]], current=1.0)),
]
_FR = dict(initial_relative_permeability=1000.0, saturation_flux_density=1.6)
_NONLINEAR = [
    ("magnetostatics_nonlinear", "froehlich_curve", dict(_FR, magnetic_flux_density=1.0)),
    ("magnetostatics_nonlinear", "slab_fields", dict(_FR, points=[[1.5e-3, 0.0]], position=(0.0, 1e-3, 2e-3),
                                                     current_density=1e6, relative_permeability=1.0)),
    ("magnetostatics_nonlinear", "slab_integrals", dict(_FR, position=(0.0, 1e-3, 2e-3), current_density=1e6,
                                                        length=1e-3, relative_permeability=1.0)),
    ("magnetostatics_nonlinear", "coax_fields", dict(_FR, points=[[2e-3, 0.0]], position=(1e-3, 3e-3), current=10.0,
                                                     relative_permeability=1.0)),
    ("magnetostatics_nonlinear", "coax_integrals", dict(_FR, position=(1e-3, 3e-3), current=10.0,
                                                        relative_permeability=1.0)),
    ("magnetostatics_nonlinear", "solenoid_fields", dict(_FR, points=[[1e-3, 0.0]], position=(2e-3, 3e-3),
                                                         current_density=1e6)),
    ("magnetostatics_nonlinear", "solenoid_integrals", dict(_FR, position=(2e-3, 3e-3), current_density=1e6,
                                                            length=2e-3)),
]
_VIEW = [
    ("view_factors_2d", "concentric_cylinders", dict(radius=(0.1, 0.3))),
    ("view_factors_2d", "concentric_arc", dict(radius=(0.1, 0.3), arc_angle=2.0)),
    ("view_factors_2d", "eccentric_cylinder_arc", dict(radius=(0.1, 0.5), offset=0.1, arc_angle=(0.3, 1.9))),
    ("view_factors_2d", "parallel_cylinders", dict(radius=(0.1, 0.2), gap=0.05)),
    ("view_factors_2d", "cylinder_strip", dict(radius=0.1, separation=0.3, offset=(-0.2, 0.4))),
    ("view_factors_2d", "parallel_strips", dict(length=(1.0, 2.0), separation=0.7, offset=0.9)),
    ("view_factors_2d", "wedge", dict(length=(1.0, 0.6), included_angle=1.1)),
    ("view_factors_2d", "strips_with_cylinder", dict(length=2.0, separation=1.0, radius=0.2, position=(0.0, 0.0))),
    ("view_factors_2d", "strips_with_cylinder_enclosure", dict(length=2.0, separation=1.0, radius=0.2,
                                                               position=(0.0, 0.0))),
]
_PARTICIPATING = [
    ("participating_radiation", "isothermal_square_flux", dict(optical_side=1.0, position=0.5)),
    ("participating_radiation", "equilibrium_slab", dict(optical_thickness=1.0, emissivity=(1.0, 0.5), intervals=20)),
    ("participating_radiation", "conduction_radiation_slab",
     dict(length=1.0, absorption_coefficient=0.5, scattering_coefficient=0.5, thermal_conductivity=50.0,
          temperature=(1000.0, 500.0), emissivity=(1.0, 0.5), intervals=20)),
]
_EC3 = dict(radius=1e-2, electrical_conductivity=5.8e7, frequency=1e3, magnetic_flux_density=1e-3,
            relative_permeability=1.0)
_EDDY3D = [
    ("eddy_current_3d", "sphere_response", _EC3),
    ("eddy_current_3d", "sphere_fields", dict(_EC3, points=[[1e-3, 2e-3, 3e-3]])),
    ("eddy_current_3d", "cylinder_response", _EC3),
    ("eddy_current_3d", "cylinder_fields", dict(_EC3, points=[[1e-3, 2e-3, 3e-3]])),
    ("eddy_current_3d", "coaxial_loop_mutual_inductance", dict(position=(1.0, 0.7), length=0.3)),
    ("eddy_current_3d", "loop_inductance", dict(position=(1.0, 0.01))),
]
_TM0_COAX = dict(position=(0.2e-3, 0.5e-3), frequency=1e9)
_TM0 = [
    ("axisymmetric_tm0", "coax_cascade", dict(_TM0_COAX, length=[1e-2], relative_permittivity=4.0,
                                              relative_permeability=1.0, reference_impedance=50.0)),
    ("axisymmetric_tm0", "tm0_cutoff_wavenumbers", dict(position=(0.2e-3, 0.5e-3), terms=3)),
    ("axisymmetric_tm0", "coax_step", dict(position=(0.2e-3, 0.5e-3, 1e-3), frequency=1e9, terms=5,
                                           relative_permittivity=1.0, relative_permeability=1.0)),
    ("axisymmetric_tm0", "coax_step_capacitance", dict(position=(0.2e-3, 0.5e-3, 1e-3), terms=5,
                                                       relative_permittivity=1.0)),
    ("axisymmetric_tm0", "radial_line", dict(position=(0.5e-3, 5e-3), thickness=0.2e-3, frequency=1e9,
                                             relative_permittivity=1.0, relative_permeability=1.0,
                                             reference_impedance=5.0)),
    ("axisymmetric_tm0", "radial_outgoing_fields", dict(points=[[1e-3, 0.0]], frequency=1e9, relative_permittivity=1.0,
                                                        relative_permeability=1.0)),
    ("axisymmetric_tm0", "tm_multipole_fields", dict(points=[[1e-3, 1e-3]], l=1, frequency=1e9,
                                                     relative_permittivity=1.0, relative_permeability=1.0)),
    ("axisymmetric_tm0", "tm_multipole_radiated_power", dict(l=1, frequency=1e9, relative_permittivity=1.0,
                                                             relative_permeability=1.0)),
    ("axisymmetric_tm0", "tm_multipole_wave_impedance", dict(l=1, radius=1e-3, frequency=1e9,
                                                             relative_permittivity=1.0, relative_permeability=1.0)),
]
_CYLCOIL = dict(position=(1e-3, 2e-3, 2.2e-3), length=0.5e-3, electrical_conductivity=5.8e7, frequency=1e3,
                relative_permeability=1.0)
_EDDYAX = [
    ("eddy_current_axisymmetric", "coil_on_cylinder_impedance", _CYLCOIL),
    ("eddy_current_axisymmetric", "coil_on_cylinder_fields", dict(_CYLCOIL, points=[[0.5e-3, 0.0]], current=1.0)),
    ("eddy_current_axisymmetric", "coil_above_plate_impedance", dict(position=(2e-3, 4e-3), length=(0.5e-3, 2.5e-3),
                                                                     thickness=[1e-3], electrical_conductivity=[3.5e7, 0.0],
                                                                     frequency=1e3, relative_permeability=1.0)),
]
_SOI = dict(refractive_index=(1.444, 3.48, 1.444), thickness=0.22e-6, vacuum_wavelength=1.55e-6)
_LOSSY = dict(relative_permittivity=[1.444 ** 2, 3.48 ** 2 + 0.07j, 1.444 ** 2], thickness=[0.22e-6],
              vacuum_wavelength=1.55e-6)
_BENT = dict(refractive_index=(1.444, 3.48, 1.444), thickness=0.22e-6, bend_radius=2e-6, vacuum_wavelength=1.55e-6)
_EM_PLANAR = [
    ("slab", "modes", dict(_SOI, mode_count=5)),
    ("slab", "num_modes_symmetric", dict(_SOI)),
    ("slab", "field_te", dict(_SOI, points=[0.0, 0.2e-6], effective_index=2.85)),
    ("lossy_slab", "exterior_root", dict(relative_permittivity=1.444 ** 2, effective_index=2.85 + 0.01j,
                                         branch="decay")),
    ("lossy_slab", "characteristic", dict(_LOSSY, effective_index=2.85 + 0.01j)),
    ("lossy_slab", "residual", dict(_LOSSY, effective_index=2.85 + 0.01j)),
    ("lossy_slab", "solve", dict(_LOSSY, target_effective_index=2.85 + 0.01j, relative_tolerance=1e-10,
                                 iteration_limit=12)),
    ("lossy_slab", "continued_root", dict(path=lambda t: ([1.444 ** 2, 3.48 ** 2 + 0.07j * t, 1.444 ** 2],
                                                          [0.22e-6]),
                                          vacuum_wavelength=1.55e-6, effective_index=2.8517, subdivision_count=2,
                                          relative_tolerance=1e-10)),
    ("lossy_slab", "three_layer_modes", dict(_SOI, mode_count=1, subdivision_count=2, relative_tolerance=1e-10)),
    ("lossy_slab", "substrate_leaky_mode", dict(refractive_index=(1.444, 3.48, 1.444, 3.48),
                                                thickness=(0.22e-6, 0.25e-6), vacuum_wavelength=1.55e-6, mode_index=0,
                                                subdivision_count=12, relative_tolerance=1e-10)),
    ("lossy_slab", "field", dict(_LOSSY, points=[0.0, 0.1e-6], effective_index=2.85 + 0.01j)),
    ("bent_slab", "characteristic", dict(_BENT, effective_index=3.0 + 1e-9j)),
    ("bent_slab", "residual", dict(_BENT, effective_index=3.0 + 1e-9j)),
    ("bent_slab", "mode", dict(_BENT, mode_index=0, target_effective_index=3.013, relative_tolerance=1e-10)),
]
_FIBER = dict(radius=4e-6, refractive_index=(1.45, 1.44), vacuum_wavelength=1.55e-6)
_EM_FIBER = [
    ("fiber", "v_number", dict(_FIBER)),
    ("fiber", "lp_modes", dict(_FIBER, l_max=1)),
    ("fiber", "vector_modes", dict(_FIBER, l_max=1)),
    ("fiber", "fundamental_neff", dict(_FIBER)),
    ("fiber", "vector_group_index", dict(_FIBER, label="HE11")),
    ("fiber", "vector_mode_field", dict(_FIBER, points=[[1e-6, 0.5e-6]], label="HE11", polarization=1)),
]
_CYLINDER = dict(vacuum_angular_wavenumber=3.14e6, radius=1e-6)
_EM_SCATTERING = [
    ("scattering", "incident", dict(points=[[2e-6, 0.5e-6]], vacuum_angular_wavenumber=3.14e6)),
    ("scattering", "scattered", dict(_CYLINDER, points=[[2e-6, 0.5e-6]], terms=20)),
    ("scattering", "total", dict(_CYLINDER, points=[[0.5e-6, 0.0], [2e-6, 0.5e-6]], kind="dielectric",
                                 refractive_index=1.5 + 0.01j, terms=20)),
    ("scattering", "scattering_width", dict(_CYLINDER, kind="dielectric", refractive_index=1.5, terms=20)),
    ("benchmarks", "rib_neff", dict(thickness=0.3e-6)),
]
_BOX = (1.0, 0.8, 0.6)
_EM_CAVITY = [
    ("cavity", "rectangular_cavity_modes", dict(box_size=_BOX, frequency_limit=4e8)),
    ("material_cavity", "quality_factor", dict(resonant_frequency=1.5e8 - 6e5j)),
    ("material_cavity", "complex_frequency_from_eigenvalue", dict(wavenumber_squared=10.6 - 0.08j)),
    ("material_cavity", "uniformly_filled_eigenvalue", dict(wavenumber_squared=19.7, relative_permittivity=4 + 0.04j,
                                                            relative_permeability=1.0)),
    ("material_cavity", "dielectric_loss_quality_factor", dict(loss_tangent=0.01)),
    ("material_cavity", "slab_loaded_cavity_modes", dict(box_size=_BOX, thickness=0.3, frequency_limit=2e8,
                                                         relative_permittivity=(4 + 0.04j, 1.0),
                                                         relative_permeability=(1.0, 1.0), scan_samples=400,
                                                         subdivision_count=4)),
    ("wall_loss", "wall_loss_modes", dict(box_size=_BOX, frequency_limit=3e8, electrical_conductivity=5.8e7,
                                          relative_permittivity=1.0, relative_permeability=1.0)),
    ("wall_loss", "pozar_te101_quality_factor", dict(box_size=(0.02286, 0.01016, 0.02), electrical_conductivity=5.8e7)),
    ("metallic", "rect_waveguide_cutoffs", dict(box_size=(1.0, 0.5))),
    ("metallic", "rect_cavity_resonances", dict(box_size=_BOX)),
]
# L2 commit 6 emptied refsol's eight heat modules, L2 commit 7 joule_slab, L2 commit 8 the six mechanics and
# thermoelastic modules, L3 commit 10 electrostatics, L3 commit 11c slab, lossy_slab and bent_slab, L3 commit
# 11d fiber, L3 commit 11e scattering and benchmarks and L3 commit 12 cavity, material_cavity, wall_loss and
# metallic: each callable that takes a quantity has a case.
_COLUMN = dict(youngs_modulus=200e9, second_moment_of_area=2e-8, length=1.0, kind="pinned-pinned")
_SHEAR = dict(_COLUMN, shear_modulus=77e9, cross_section_area=6e-4, shear_correction_factor=0.85,
              shear_model="engesser")
_BEAM = dict(youngs_modulus=210e9, shear_modulus=80e9, second_moment_of_area=1e-6, cross_section_area=1e-3,
             shear_correction_factor=5 / 6, length=1.0)
_BUCKLING = [
    ("beams", "cantilever_tip", dict(_BEAM, force=1.0)),
    ("beams", "simply_supported_midspan", dict(_BEAM, line_force_density=1.0)),
    ("beams", "frequencies", dict(_BEAM, mass_density=7850.0, kind="pinned-pinned", mode_count=1)),
    ("buckling", "cowper_shear_correction", dict(poisson_ratio=0.3, kind="rectangle")),
    ("buckling", "euler_column", _COLUMN),
    ("buckling", "shear_column", _SHEAR),
    ("buckling", "euler_column_mode", dict(points=[0.2, 0.5], length=1.0, kind="pinned-pinned")),
    ("buckling", "shear_column_mode", dict(_SHEAR, points=[0.2, 0.5])),
    ("buckling", "plate_simply_supported", dict(youngs_modulus=200e9, poisson_ratio=0.3, thickness=0.01,
                                                length=(1.0, 1.0), load_ratio=0.0)),
    ("buckling", "plate_mode", dict(points=[[0.2, 0.3]], length=(1.0, 1.0), half_wave_count=(1, 1))),
]
_STOKES = [
    ("stokes", "channel_flow", dict(points=[[0.5, 0.05]], dynamic_viscosity=1e-3, pressure_gradient=1.0,
                                    wall_velocity=0.0, length=(1.0, 0.1))),
    ("stokes", "pipe_flow", dict(points=[[0.0, 0.5]], dynamic_viscosity=1e-3, pressure_gradient=1.0, radius=0.1,
                                 length=1.0)),
    ("stokes", "taylor_couette", dict(points=[[1.5, 0.0]], dynamic_viscosity=1e-3, radius=(1.0, 2.0),
                                      angular_velocity=(1.0, 0.0))),
    ("stokes", "kovasznay", dict(points=[[0.0, 0.0]], dynamic_viscosity=1e-3, mass_density=1000.0,
                                 characteristic_velocity=0.04, length=1.0, lower_corner_position=(-0.5, -0.5),
                                 upper_corner_position=(1.0, 1.5))),
]
_BIOT = dict(youngs_modulus=1e7, poisson_ratio=0.25, biot_coefficient=1.0, storage_coefficient=2e-8,
             permeability=1e-13, dynamic_viscosity=1e-3)
_POROELASTICITY = [
    ("poroelasticity", "terzaghi_consolidation", dict(points=[[0.0, 0.5]], time=10.0, length=1.0,
                                                      traction=(0.0, -1e4), **_BIOT)),
    ("poroelasticity", "mandel", dict(points=[[0.5, 0.5]], time=10.0, length=(1.0, 1.0),
                                      force_per_depth=(0.0, -1e4), **_BIOT)),
]
_PZ_MAT = dict(elasticity_tensor=[[1.27e11, 8.0e10, 8.5e10, 0, 0, 0], [8.0e10, 1.27e11, 8.5e10, 0, 0, 0],
                                  [8.5e10, 8.5e10, 1.17e11, 0, 0, 0], [0, 0, 0, 2.3e10, 0, 0],
                                  [0, 0, 0, 0, 2.3e10, 0], [0, 0, 0, 0, 0, 2.35e10]],
               piezoelectric_stress_coefficient=[[0, 0, 0, 0, 17.0, 0], [0, 0, 0, 17.0, 0, 0],
                                                 [-6.6, -6.6, 23.2, 0, 0, 0]],
               relative_permittivity=[[1700.0, 0, 0], [0, 1700.0, 0], [0, 0, 1430.0]])
_PZ_PLANE = dict(_PZ_MAT, displacement_gradient=[[1e-4, 0.0], [0.0, -1e-4]], electric_field=(1e4, 0.0))
_PIEZO = [
    ("piezoelectric", "strain_charge_to_e_form", dict(
        elastic_compliance=[[16.5e-12, -4.78e-12, -8.45e-12, 0, 0, 0], [-4.78e-12, 16.5e-12, -8.45e-12, 0, 0, 0],
                            [-8.45e-12, -8.45e-12, 20.7e-12, 0, 0, 0], [0, 0, 0, 43.5e-12, 0, 0],
                            [0, 0, 0, 0, 43.5e-12, 0], [0, 0, 0, 0, 0, 42.6e-12]],
        piezoelectric_strain_coefficient=[[0, 0, 0, 0, 741e-12, 0], [0, 0, 0, 741e-12, 0, 0],
                                          [-274e-12, -274e-12, 593e-12, 0, 0, 0]],
        relative_permittivity=[[3130.0, 0, 0], [0, 3130.0, 0], [0, 0, 3400.0]])),
    ("piezoelectric", "thickness_mode", dict(_PZ_MAT, points=[0.0, 5e-4], thickness=1e-3, kind="open", traction=1e6)),
    ("piezoelectric", "thickness_mode_resonance", dict(_PZ_MAT, thickness=1e-3, mass_density=7500.0)),
    ("piezoelectric", "uniform_plane_strain", dict(_PZ_PLANE, points=[[0.0, 0.0]])),
    ("piezoelectric", "uniform_plane_strain_boundary", dict(_PZ_PLANE, points=[[0.0, 0.5]], lower_corner_position=(0.0, 0.0),
                                                            upper_corner_position=(1.0, 1.0))),
    ("piezoelectric", "manufactured_plane_strain", dict(_PZ_MAT, points=[[1e-3, 5e-4]], length=(2e-3, 1e-3))),
    ("piezoelectric", "manufactured_plane_strain_boundary", dict(_PZ_MAT, points=[[0.0, 5e-4]], length=(2e-3, 1e-3))),
]
_MAGNET = [
    ("permanent_magnet_3d", "sphere", dict(points=[[0.1, 0.0, 0.0]], radius=0.01, position=(0.0, 0.0, 0.0),
                                           remanent_flux_density=(0.0, 0.0, 1.2))),
    ("permanent_magnet_3d", "sphere_energy", dict(radius=0.01, remanent_flux_density=(0.0, 0.0, 1.2))),
    ("permanent_magnet_3d", "sphere_in_flux_wall", dict(points=[[0.02, 0.0, 0.0]], radius=(0.01, 0.03),
                                                        position=(0.0, 0.0, 0.0),
                                                        remanent_flux_density=(0.0, 0.0, 1.2))),
    ("permanent_magnet_3d", "two_spheres", dict(radius=(0.01, 0.01), position=[[0.0, 0.0, 0.0], [0.05, 0.0, 0.0]],
                                                remanent_flux_density=[[0.0, 0.0, 1.2], [0.0, 0.0, 1.2]])),
    ("permanent_magnet_3d", "two_spheres_fields", dict(points=[[0.1, 0.0, 0.0]], radius=(0.01, 0.01),
                                                       position=[[0.0, 0.0, 0.0], [0.05, 0.0, 0.0]],
                                                       remanent_flux_density=[[0.0, 0.0, 1.2], [0.0, 0.0, 1.2]])),
    ("permanent_magnet_3d", "sphere_above_iron", dict(points=[[0.0, 0.0, 0.1]], radius=0.01, position=(0.0, 0.0, 0.03),
                                                      remanent_flux_density=(0.0, 0.0, 1.2))),
    ("permanent_magnet_3d", "sphere_in_uniform_field", dict(radius=0.01, remanent_flux_density=(0.0, 0.0, 1.2),
                                                            magnetic_flux_density=(0.1, 0.0, 0.0))),
    ("permanent_magnet_3d", "cuboid", dict(points=[[0.1, 0.0, 0.0]], box_size=(0.01, 0.006, 0.003),
                                           position=(0.0, 0.0, 0.0), remanent_flux_density=(0.0, 0.0, 1.2))),
    ("permanent_magnet_3d", "two_cuboids", dict(box_size=[[0.01, 0.006, 0.003]] * 2,
                                                position=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.01]],
                                                remanent_flux_density=[[0.0, 0.0, 1.2]] * 2)),
    ("permanent_magnet_3d", "two_cuboids_fields", dict(points=[[0.1, 0.0, 0.0]], box_size=[[0.01, 0.006, 0.003]] * 2,
                                                       position=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.01]],
                                                       remanent_flux_density=[[0.0, 0.0, 1.2]] * 2)),
    ("permanent_magnet_3d", "cylinder", dict(points=[[0.1, 0.0, 0.0]], radius=0.005, length=0.01,
                                             position=(0.0, 0.0, 0.0), remanent_flux_density=(0.0, 0.0, 1.2))),
]
_AC_FLUID = dict(speed_of_sound=343.0, mass_density=1.204, frequency=700.0, outward_normal_velocity=1e-3)
_AC_DISP = dict(element_order=1, element_size=1e-3, frequency=1000.0, speed_of_sound=343.0, length=1.0)
_ACOUSTICS = [
    ("acoustics", "rigid_box_modes", dict(length=(1.0, 0.7, 0.5), speed_of_sound=343.0, frequency_limit=200.0)),
    ("acoustics", "tube", dict(_AC_FLUID, points=[0.0, 0.4], length=0.8, specific_acoustic_impedance=413.0)),
    ("acoustics", "pulsating_sphere", dict(_AC_FLUID, points=[[0.1, 0.0, 0.0]], radius=0.05)),
    ("acoustics", "spherical_shell", dict(_AC_FLUID, points=[[0.1, 0.0, 0.0]], radius=(0.05, 0.4),
                                          specific_acoustic_impedance=413.0)),
    ("acoustics", "discrete_dispersion", _AC_DISP),
    ("acoustics", "leading_phase_error", _AC_DISP),
]
_E3 = dict(youngs_modulus=2.1e11, poisson_ratio=0.3)
_ELASTICITY3D = [
    ("elasticity3d", "spherical_shell", dict(_E3, points=[[0.06, 0.0, 0.0]], radius=(0.05, 0.08),
                                            gauge_pressure=(1e6, 0.0))),
    ("elasticity3d", "thick_cylinder", dict(_E3, points=[[0.06, 0.0, 0.0]], radius=(0.05, 0.08),
                                           gauge_pressure=(1e6, 0.0), ends="open")),
    ("elasticity3d", "kelvin_point_force", dict(_E3, points=[[1.0, 1.0, 1.0]], force=(0.0, 0.0, 1.0),
                                               position=(0.0, 0.0, 0.0))),
    ("elasticity3d", "boussinesq_point_load", dict(_E3, points=[[0.1, 0.0, 0.1]], force=1.0)),
]
_DUCT = dict(length=(0.004, 0.0025), pressure_gradient=120.0, dynamic_viscosity=2e-3)
_MHD = [
    ("mhd_duct", "hartmann_channel", dict(position=[0.0], length=0.02, dynamic_viscosity=1e-3, electrical_conductivity=1e6,
                                          magnetic_flux_density=0.01, pressure_gradient=1.0, wall_sheet_conductance=0.0)),
    ("mhd_duct", "mhd_duct", dict(points=[[0.0, 0.0]], length=(0.02, 0.02), dynamic_viscosity=1e-3,
                                  electrical_conductivity=1e6, magnetic_flux_density=0.01, pressure_gradient=1.0,
                                  wall_sheet_conductance=(100.0, 0.0), terms=50)),
    ("mhd_duct", "mhd_duct_with_thick_walls", dict(points=[[0.0, 0.0]], length=(0.02, 0.02), thickness=0.001,
                                                   dynamic_viscosity=1e-3, electrical_conductivity=(1e6, 1e6),
                                                   magnetic_flux_density=0.01, pressure_gradient=1.0, terms=50)),
    ("mhd_duct", "mhd_pipe", dict(points=[[0.0, 0.0]], radius=0.01, dynamic_viscosity=1e-3, electrical_conductivity=1e6,
                                  magnetic_flux_density=0.01, pressure_gradient=1.0, wall_sheet_conductance=100.0)),
]
_STOKES3D = [
    ("stokes3d", "rectangular_duct", dict(_DUCT, points=[[0.0, 0.0]])),
    ("stokes3d", "rectangular_duct_wall_shear", dict(_DUCT, points=[[0.0, 0.00125]])),
    ("stokes3d", "elliptic_pipe", dict(_DUCT, points=[[0.0, 0.0]])),
    ("stokes3d", "elliptic_pipe_wall_shear", dict(_DUCT, points=[[0.002, 0.0]])),
    ("stokes3d", "beltrami_flow", dict(points=[[0.0, 0.0, 0.0]], length=0.02, characteristic_velocity=0.3,
                                       dynamic_viscosity=1.5e-3, mass_density=998.0)),
]
_PLATE = dict(youngs_modulus=1e6, poisson_ratio=0.3, thickness=0.01)
_MINDLIN = [
    ("mindlin_plate", "simply_supported_rectangle", dict(_PLATE, points=[[0.5, 0.5]], length=(1.0, 1.0),
                                                         shear_correction_factor=5 / 6, gauge_pressure=1.0)),
    ("mindlin_plate", "circular_plate", dict(_PLATE, points=[[0.1, 0.0]], radius=1.0, shear_correction_factor=5 / 6,
                                             gauge_pressure=1.0, kind="clamped")),
    ("mindlin_plate", "navier_point_force", dict(_PLATE, points=[[0.25, 0.25]], length=(1.0, 1.0),
                                                 position=(0.5, 0.5), force=1.0, terms=20)),
    ("mindlin_plate", "navier_uniform", dict(_PLATE, points=[[0.5, 0.5]], length=(1.0, 1.0), gauge_pressure=1.0,
                                             terms=20)),
]
_PLY = dict(thickness=0.05, youngs_modulus=(25e6, 1e6), poisson_ratio=0.25, shear_modulus=(5e5, 5e5, 2e5),
            linear_expansion_coefficient=(1e-6, 3e-6))


def _layers():
    from refsol import laminated_plate as lp
    return [lp.layer(**_PLY, rotation=0.0), lp.layer(**_PLY, rotation=1.5707963267948966)]


def _laminated_case(name, **kwargs):
    def make():
        from refsol import laminated_plate as lp
        args = dict(kwargs)
        if "layers" in args:
            args["layers"] = _layers()
        return getattr(lp, name), args
    return make


_LAMINATED = {
    "refsol.laminated_plate:layer": _laminated_case("layer", **_PLY, rotation=0.0),
    "refsol.laminated_plate:isotropic_layer": _laminated_case("isotropic_layer", thickness=0.1, youngs_modulus=1e6,
                                                             poisson_ratio=0.3, linear_expansion_coefficient=1e-5),
    "refsol.laminated_plate:laminate": _laminated_case("laminate", layers=True, shear_correction_factor=5 / 6),
    "refsol.laminated_plate:cross_ply_navier": _laminated_case("cross_ply_navier", points=[[0.5, 0.5]], layers=True,
                                                               length=(1.0, 1.0), shear_correction_factor=5 / 6,
                                                               gauge_pressure=1.0, temperature_change=1.0,
                                                               temperature_gradient=1.0),
    "refsol.laminated_plate:free_plate_thermal": _laminated_case("free_plate_thermal", layers=True,
                                                                 temperature_change=1.0, temperature_gradient=1.0,
                                                                 shear_correction_factor=5 / 6),
}


_CELL = dict(radius=0.3, length=1.0)
_EPAIR = dict(youngs_modulus=(3e9, 70e9), poisson_ratio=(0.35, 0.22))
_EQUAL_SHEAR = dict(youngs_modulus=(2.5e9, 2.9166666666666665e9), poisson_ratio=(0.25, 0.4583333333333333))
_HOMOGENIZATION = [
    ("homogenization", "laminate_conductivity", dict(thermal_conductivity=[1.0, 10.0], thickness=[0.2, 0.8])),
    ("homogenization", "laminate_plane_stiffness", dict(youngs_modulus=[1e9, 10e9], poisson_ratio=[0.3, 0.25],
                                                         thickness=[0.2, 0.8], plane="strain")),
    ("homogenization", "checkerboard_conductivity", dict(thermal_conductivity=(1.0, 10.0))),
    ("homogenization", "circle_area_fraction", _CELL),
    ("homogenization", "wiener_conductivity_bounds", dict(_CELL, thermal_conductivity=(1.0, 10.0))),
    ("homogenization", "hashin_shtrikman_conductivity_bounds", dict(_CELL, thermal_conductivity=(1.0, 10.0))),
    ("homogenization", "rayleigh_square_array_conductivity", dict(_CELL, thermal_conductivity=(1.0, 10.0))),
    ("homogenization", "perrins_square_array_conductivity", dict(_CELL, thermal_conductivity=(1.0, 10.0))),
    ("homogenization", "plane_constitutive", dict(youngs_modulus=70e9, poisson_ratio=0.33, plane="stress")),
    ("homogenization", "voigt_reuss_plane_stiffness", dict(_CELL, **_EPAIR, plane="strain")),
    ("homogenization", "equal_shear_plane_stiffness", dict(_CELL, **_EQUAL_SHEAR, plane="strain")),
    ("homogenization", "laminate_conductivity_3d", dict(thermal_conductivity=[1.0, 10.0], thickness=[0.2, 0.8])),
    ("homogenization", "isotropic_stiffness_3d", dict(youngs_modulus=70e9, poisson_ratio=0.33)),
    ("homogenization", "laminate_stiffness_3d", dict(youngs_modulus=[1e9, 10e9], poisson_ratio=[0.3, 0.25],
                                                      thickness=[0.2, 0.8])),
    ("homogenization", "cube_volume_fraction", dict(length=(1.0, 0.5))),
    ("homogenization", "wiener_conductivity_bounds_3d", dict(thermal_conductivity=(1.0, 10.0), length=(1.0, 0.5))),
    ("homogenization", "voigt_reuss_stiffness_3d", dict(**_EPAIR, length=(1.0, 0.5))),
    ("homogenization", "equal_shear_stiffness_3d", dict(**_EQUAL_SHEAR, length=(1.0, 0.5))),
]
_SPECIES = [
    ("reacting_species", "danckwerts_reactor", dict(length=0.1, advection_velocity=(1e-3, 0.0), diffusion_coefficient=1e-5,
                                                    first_order_rate_constant=1e-2, reference_concentration=1.0)),
    ("reacting_species", "thiele_slab", dict(thickness=1e-3, diffusion_coefficient=1e-9, first_order_rate_constant=4e-3,
                                             prescribed_concentration=1.0)),
    ("reacting_species", "thiele_cylinder", dict(radius=1e-3, diffusion_coefficient=1e-9, first_order_rate_constant=4e-3,
                                                 prescribed_concentration=1.0)),
    ("reacting_species", "linear_network_slab", dict(length=1e-3, diffusion_coefficient=[1e-9, 2e-9],
                                                     first_order_rate_constant=[[0.0, 3e-6], [1e-6, 0.0]],
                                                     prescribed_concentration=[1.0, 0.0])),
    ("reacting_species", "fisher_kpp_front_speed", dict(diffusion_coefficient=1e-4, first_order_rate_constant=1.0,
                                                        time=30.0)),
    ("reacting_species", "fisher_kpp_front_position", dict(diffusion_coefficient=1e-4, first_order_rate_constant=1.0,
                                                           time=[20.0, 30.0])),
    ("reacting_species", "taylor_aris_dispersion", dict(gap=1e-3, diffusion_coefficient=1e-6,
                                                        advection_velocity=(0.02, 0.0))),
    ("reacting_species", "rotating_gaussian", dict(angular_velocity=6.283185307179586, diffusion_coefficient=1e-4,
                                                   length=0.05, position=(0.25, 0.0), reference_concentration=1.0)),
    ("reacting_species", "RotatingGaussian.centre", dict(time=0.3)),
    ("reacting_species", "RotatingGaussian.concentration", dict(points=P2, time=0.3)),
    ("reacting_species", "outflow_layer", dict(points=P2, length=1.0, advection_velocity=(1.0, 0.0),
                                               diffusion_coefficient=0.1, prescribed_concentration=(0.0, 1.0))),
]
STRING_CASES = {f"refsol.{module}:{name}": _case(module, name, **kwargs)
                for module, name, kwargs in _HEAT + _JOULE + _MECHANICS + _ELECTROSTATICS + _EM_PLANAR + _EM_FIBER
                + _EM_SCATTERING + _EM_CAVITY + _MAGNETOSTATICS + _EDDY + _NONLINEAR + _BUCKLING + _STOKES + _POROELASTICITY + _PIEZO
                + _MAGNET + _ACOUSTICS + _VIEW + _PARTICIPATING + _ELASTICITY3D + _EDDY3D + _STOKES3D + _MHD
                + _HOMOGENIZATION
                + _TM0 + _EDDYAX + _MINDLIN + _SPECIES}
STRING_CASES.update(_LAMINATED)


def _anisotropic_case(name, **kwargs):
    def make():
        from refsol import anisotropic_elasticity
        return getattr(anisotropic_elasticity, name), dict(kwargs)
    return make


def _moisture_case(name, **kwargs):
    def make():
        from refsol import moisture
        return getattr(moisture, name), dict(kwargs)
    return make


_SHEETS = dict(points=[0.5], thickness=(1.0, 0.7), diffusion_coefficient=(1.0, 3.0),
               saturated_moisture_concentration=(4.0, 10.0))
STRING_CASES.update({
    "refsol.moisture:two_layer_uptake": _moisture_case("two_layer_uptake", **_SHEETS, time=0.5),
    "refsol.moisture:two_layer_steady": _moisture_case("two_layer_steady", **_SHEETS, relative_humidity=(1.0, 0.2)),
    "refsol.moisture:one_sided_uptake": _moisture_case("one_sided_uptake", points=[0.5], thickness=1.0,
                                                       diffusion_coefficient=1.0, time=0.5, strain=1e-3),
})
_STIFF = [[float(i == j) for j in range(6)] for i in range(6)]
_AT = dict(points=[[1.5, 0.0, 0.0]], elasticity_tensor=_STIFF)
STRING_CASES.update({
    "refsol.anisotropic_elasticity:elasticity_tensor": _anisotropic_case(
        "elasticity_tensor", youngs_modulus=(3.0, 2.0, 1.0), poisson_ratio=(0.2, 0.2, 0.2), shear_modulus=(1.0,) * 3),
    "refsol.anisotropic_elasticity:uniaxial_tension": _anisotropic_case("uniaxial_tension", **_AT,
                                                                       direction=(1.0, 0.0, 0.0), stress=1.0),
    "refsol.anisotropic_elasticity:pure_bending": _anisotropic_case("pure_bending", **_AT, stress=(1.0, 0.0), length=1.0),
    "refsol.anisotropic_elasticity:stroh_exponential": _anisotropic_case(
        "stroh_exponential", points=[[0.0, 0.0, 0.0]], length=1.0, displacement=1.0,
        elasticity_tensor=[[5.0 if i == j else 0.1 * (i + j) for j in range(6)] for i in range(6)]),
    "refsol.anisotropic_elasticity:orthotropic_tube": _anisotropic_case("orthotropic_tube", **_AT, radius=(1.0, 2.0),
                                                                       gauge_pressure=(1.0, 0.0)),
})


@pytest.fixture(scope="module")
def rules():
    return api_scan.load_rules()


def test_public_parameters_match_the_allowlist(rules):
    problems = api_scan.allowlist_problems(PACKAGE, ALLOWLIST, rules)
    assert not problems, "\n".join(problems)


def test_allowlist_is_canonical_and_never_grows():
    problems = api_scan.allowlist_format_problems(PACKAGE, ALLOWLIST)
    assert not problems, "\n".join(problems)


def test_refsol_allowlist_is_empty_and_its_clauses_apply(rules):
    # P3-3 at L3 commit 13: no refsol entry is left and none may be added, so every scanned public module is
    # clean and the removed-name and string clauses apply to all of them
    # (test_clean_modules_refuse_strings_and_removed_names).
    assert api_scan.load_allowlist(ALLOWLIST) == []
    assert api_scan.BASELINE_COUNTS[PACKAGE] == 0
    scanned = sorted(m.__name__ for m in api_scan.scanned_modules(PACKAGE, rules))
    assert scanned
    assert sorted(api_scan.clean_modules(PACKAGE, ALLOWLIST, rules)) == scanned


def test_every_module_is_public_or_internal(rules):
    problems = api_scan.module_problems(PACKAGE, rules)
    assert not problems, "\n".join(problems)
    assert rules.internal[PACKAGE] == ()


def test_public_modules_export_only_their_own_callables(rules):
    _, foreign = api_scan.package_items(PACKAGE, rules)
    assert not foreign, "\n".join(foreign)


def test_listed_result_classes_exist(rules):
    # Their constructors are outside the scan; their field names are check P3-11's job.
    problems = api_scan.result_class_problems(PACKAGE, rules)
    assert not problems, "\n".join(problems)


def test_clean_modules_refuse_strings_and_removed_names(rules):
    problems = api_scan.string_refusal_problems(PACKAGE, ALLOWLIST, rules, STRING_CASES)
    problems += api_scan.removed_name_problems(PACKAGE, ALLOWLIST, rules)
    assert not problems, "\n".join(problems)


def test_the_scoped_removed_names(rules):
    # L3 commit 11d: radius is a registry name since L3 commit 11d0, and refsol.fiber takes it (the core radius);
    # bent_slab's former radius (bend_radius since 11c) stays asserted absent from refsol.bent_slab, where it was.
    # refsol.view_factors_2d: offset and gap are registry names since the 2D view factors; elasticity.affine's former
    # offset (displacement since L2 commit 8) and the slabs' former gap (thickness since 11c) stay asserted absent
    # from the modules that took them.
    assert sorted((r.package, r.kind, r.name, r.scope) for r in rules.removed if r.scope) == [
        ("refsol", "parameter", "gap", ("refsol.slab", "refsol.lossy_slab", "refsol.bent_slab")),
        ("refsol", "parameter", "offset", ("refsol.elasticity",)),
        ("refsol", "parameter", "radius", ("refsol.bent_slab",))]
    for name in ("radius", "offset", "gap"):
        assert "api" in rules.registry[name][0]
    for module in ("refsol.bent_slab", "refsol.slab", "refsol.lossy_slab", "refsol.elasticity"):
        assert module in api_scan.clean_modules(PACKAGE, ALLOWLIST, rules)
