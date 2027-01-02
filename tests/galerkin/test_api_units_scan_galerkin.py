# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin's public API against the units convention: the API units scan.

The rule, the module lists and the structural names are shared with refsol and physmat
in tests/_support/ (api_scan.py and its JSON files). This file holds galerkin's part:
api_units_allowlist.json next to it is empty (since L3 commit 13; physmat's since L1
commit 3) and may not grow, so no public callable may violate the rule. docs/development.md describes the scan.
"""
import importlib.util
from pathlib import Path

import pytest

import api_scan

PACKAGE = "galerkin"
ALLOWLIST = Path(__file__).with_name("api_units_allowlist.json")

# Valid calls for the TypeError clause, keyed "module:callable": each returns the callable
# and keyword arguments that make a valid call. A module needs them once it has no
# allowlist entries and takes a quantity.


def _steady_heat():
    from galerkin.mesh import rectangle_mesh
    from galerkin.thermal import solve_steady_heat
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    return solve_steady_heat, dict(mesh=mesh, thermal_conductivity=2.0, prescribed_temperature={0: 300.0},
                                   heat_source_density=5.0, inward_heat_flux={"right": 3.0})


def _transient_heat():
    import numpy as np
    from galerkin.mesh import rectangle_mesh
    from galerkin.transient_heat import solve_transient_heat
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    return solve_transient_heat, dict(mesh=mesh, thermal_conductivity=2.0, volumetric_heat_capacity=3.0,
                                      time=np.array([0.0, 1.0]), initial_temperature=np.full(9, 300.0),
                                      prescribed_temperature={0: 300.0}, heat_source_density=5.0,
                                      inward_heat_flux={"right": 3.0})


def _steady_heat_3d():
    from galerkin.mesh3d import box_mesh
    from galerkin.thermal3d import solve_steady_heat_3d
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    return solve_steady_heat_3d, dict(mesh=mesh, thermal_conductivity=2.0, prescribed_temperature={0: 300.0},
                                      heat_source_density=5.0)


def _transient_heat_3d():
    import numpy as np
    from galerkin.transient_heat3d import solve_transient_heat_3d
    _, kwargs = _steady_heat_3d()
    kwargs.update(volumetric_heat_capacity=3.0, time=[0.0, 0.5],
                  initial_temperature=np.full(kwargs["mesh"].num_nodes, 300.0))
    return solve_transient_heat_3d, kwargs


def _uniform_shift_terms():
    from galerkin.transient_heat3d import uniform_shift_terms
    _, kwargs = _steady_heat_3d()
    kwargs = {k: kwargs[k] for k in ("mesh", "thermal_conductivity", "prescribed_temperature")}
    return uniform_shift_terms, dict(kwargs, volumetric_heat_capacity=3.0)


def _transient_heat_3d_plan():
    from galerkin.transient_heat3d import transient_heat_3d_factorization_plan
    return transient_heat_3d_factorization_plan, dict(time=[0.0, 0.5])


def _transient_joule_heat_3d():
    from galerkin.transient_joule_heat3d import solve_transient_joule_heat_3d
    _, kwargs = _transient_heat_3d()
    kwargs.pop("heat_source_density")
    kwargs.update(electrical_conductivity=2.0, prescribed_electric_potential={"x0": 0.0, "x1": 1.0},
                  temperature_tolerance=1e-8)
    return solve_transient_joule_heat_3d, kwargs


def _steady_temperature_joule_heat_3d():
    from galerkin.steady_joule_heat3d import solve_steady_temperature_joule_heat_3d
    _, kwargs = _steady_heat_3d()
    kwargs.pop("heat_source_density", None)
    kwargs.update(electrical_conductivity=2.0, prescribed_electric_potential={"x0": 0.0, "x1": 1.0},
                  initial_temperature=300.0, temperature_tolerance=1e-8)
    return solve_steady_temperature_joule_heat_3d, kwargs


def _thermoelectric_3d():
    from galerkin.thermoelectric3d import solve_steady_thermoelectric_3d
    _, kwargs = _steady_heat_3d()
    kwargs.pop("heat_source_density")
    return solve_steady_thermoelectric_3d, dict(kwargs, electrical_conductivity=2.0, seebeck_coefficient=1e-4,
                                                electrical_contact_conductance={}, thermal_contact_conductance={},
                                                prescribed_electric_potential={"x0": 0.0}, inward_current={"x1": 1.0},
                                                initial_temperature=300.0, temperature_tolerance=1e-8)


def _transient_thermoelectric_3d():
    from galerkin.transient_thermoelectric3d import solve_transient_thermoelectric_3d
    _, kwargs = _thermoelectric_3d()
    return solve_transient_thermoelectric_3d, dict(kwargs, volumetric_heat_capacity=1.0, time=[0.0, 0.5])


def _thermoelectric_step_error():
    from galerkin.transient_thermoelectric3d import ThermoelectricStepError
    return ThermoelectricStepError, dict(reason="no state found", history=(), temperature=[300.0, 301.0],
                                         time_index=1, time=0.5)


def _thermoelectric_error():
    from galerkin.thermoelectric3d import ThermoelectricConvergenceError
    return ThermoelectricConvergenceError, dict(reason="no steady state found", history=(), temperature=[300.0, 301.0])


def _step_error():
    from galerkin.transient_heat import TransientHeatStepError
    return TransientHeatStepError, dict(time_index=1, time=0.5)


def _matched_contact():
    import numpy as np
    from galerkin.contact3d import ContactPair3D, ElasticBody3D
    from galerkin.matched_contact3d import solve_matched_contact_3d
    from galerkin.mesh3d import box_mesh
    bodies = []
    for k in range(2):
        m = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
        m = type(m)(m.nodes + np.array([0.0, 0.0, float(k)]), m.tets, tagged_faces=m.tagged_faces)
        held = {(int(i), 0): 0.0 for i in np.unique(m.tagged_faces["x0"])}
        held.update({(int(i), 1): 0.0 for i in np.unique(m.tagged_faces["y0"])})
        if k == 0:
            held.update({(int(i), 2): 0.0 for i in np.unique(m.tagged_faces["z0"])})
        bodies.append(ElasticBody3D(m, youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=held,
                                    traction={"z1": (0.0, 0.0, -1e6)} if k == 1 else None))
    return solve_matched_contact_3d, dict(bodies=bodies, contact_pairs=[ContactPair3D((1, "z0"), (0, "z1"))], duration=1e6)


def _contact_time_limit_error():
    from galerkin.matched_contact3d import ContactTimeLimitError
    return ContactTimeLimitError, dict(message="stopped", duration=1.0, sets=1, inner_solves=2, inner_iterations=0,
                                       set_size=3)


def _electric_inputs():
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    left = {int(i): 1.0 for i in mesh.boundary["left"]}
    return mesh, dict(mesh=mesh, electrical_conductivity=2.0, prescribed_electric_potential=left,
                      inward_current_density={"right": -3.0})


def _steady_electric():
    from galerkin.electric import solve_steady_electric
    return solve_steady_electric, _electric_inputs()[1]


def _steady_electric_3d():
    from galerkin import box_mesh
    from galerkin.electric3d import solve_steady_electric_3d
    return solve_steady_electric_3d, dict(mesh=box_mesh(1., 1., 1., 1, 1, 1),
                                         electrical_conductivity=2.,
                                         prescribed_electric_potential={"x0": 0., "x1": 1.})


def _electrostatics_3d_inputs():
    import numpy as np
    from galerkin import box_mesh
    mesh = box_mesh(1., 1., 1., 1, 1, 1)
    z = mesh.nodes[:, 2]
    return mesh, np.flatnonzero(z == 0.), np.flatnonzero(z == 1.)


def _electrostatics_3d():
    from galerkin.electrostatics3d import solve_electrostatics_3d
    mesh, bottom, top = _electrostatics_3d_inputs()
    return solve_electrostatics_3d, dict(mesh=mesh, relative_permittivity=2., conductors={"hot": (bottom, 1.)},
                                         ground=top, free_charge_density=1e-9)


def _capacitance_matrix_3d():
    from galerkin.electrostatics3d import capacitance_matrix_3d
    mesh, bottom, top = _electrostatics_3d_inputs()
    return capacitance_matrix_3d, dict(mesh=mesh, relative_permittivity=2., conductors={"hot": bottom}, ground=top)


def _electroquasistatic(solver, dimension):
    """One electroquasistatic solver of ``dimension``: plates on a small mesh."""
    from galerkin import electroquasistatic, electroquasistatic3d
    from galerkin.mesh import rectangle_mesh
    if dimension == 2:
        mesh = rectangle_mesh(1.0, 1.0, 2, 2)
        bottom, top, function = [0, 1, 2], [6, 7, 8], getattr(electroquasistatic, solver)
    else:
        mesh, bottom, top = _electrostatics_3d_inputs()
        function = getattr(electroquasistatic3d, solver + "_3d")
    kw = dict(mesh=mesh, relative_permittivity=2.0, electrical_conductivity=1e-9, ground=top)
    if solver == "admittance_matrix":
        return function, dict(kw, frequency=50.0, conductors={"hot": bottom})
    kw["conductors"] = {"hot": (bottom, 1.0)}
    if solver == "solve_harmonic_electroquasistatic":
        return function, dict(kw, frequency=50.0)
    return function, dict(kw, time=[0.0, 1e-3], initial_free_charge_density=1e-9,
                          initial_electric_potential=[0.0] * len(mesh.nodes))


def _open_shell_inputs():
    """An icosahedral shell between radii 0.5 and 1 (one layer of prisms, three tetrahedra each)."""
    import numpy as np
    from galerkin import Mesh3D
    g = (1 + 5 ** 0.5) / 2
    ico = np.array([[-1, g, 0], [1, g, 0], [-1, -g, 0], [1, -g, 0], [0, -1, g], [0, 1, g], [0, -1, -g], [0, 1, -g],
                    [g, 0, -1], [g, 0, 1], [-g, 0, -1], [-g, 0, 1]], dtype=float)
    ico /= np.linalg.norm(ico, axis=1, keepdims=True)
    tri = np.array([[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4], [11, 10, 2],
                    [10, 7, 6], [7, 1, 8], [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5],
                    [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1]])
    a, b, c = np.sort(tri, axis=1).T
    o = 12
    tets = np.vstack([np.c_[a + o, b + o, c + o, c], np.c_[a + o, b + o, b, c], np.c_[a + o, a, b, c]])
    nodes = np.vstack([0.5 * ico, ico])
    p = nodes[tets]
    vol = np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))
    tets[vol < 0] = tets[vol < 0][:, [0, 2, 1, 3]]
    mesh = Mesh3D(nodes, tets, tagged_faces={"inner": tri[:, [0, 2, 1]], "outer": tri + o})
    return mesh, np.arange(12)


def _electrostatics_3d_open():
    from galerkin.electrostatics3d_open import solve_electrostatics_3d_open
    mesh, inner = _open_shell_inputs()
    return solve_electrostatics_3d_open, dict(mesh=mesh, relative_permittivity=2., open_boundary="outer",
                                              conductors={"hot": (inner, 1.)}, free_charge_density=1e-9)


def _electrostatic_force():
    from galerkin.electrostatic_force import solve_electrostatic_force
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    return solve_electrostatic_force, dict(mesh=mesh, relative_permittivity=2.0, ground=mesh.boundary["bottom"],
                                           conductors={"top": (mesh.boundary["top"], 1.0)})


def _electrostatic_force_3d():
    import numpy as np
    from galerkin import box_mesh
    from galerkin.electrostatic_force import solve_electrostatic_force_3d
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 2)
    z = mesh.nodes[:, 2]
    return solve_electrostatic_force_3d, dict(mesh=mesh, relative_permittivity=2.0, ground=np.flatnonzero(z == z.min()),
                                              conductors={"top": (np.flatnonzero(z == z.max()), 1.0)})


def _actuation_inputs():
    from electrostatic_actuation_cases import column
    mesh, conditions = column(1e-2, 1e-3)
    return dict(mesh=mesh, youngs_modulus=1e6, poisson_ratio=0.3, relative_permittivity=1.0, **conditions)


def _electrostatic_actuation():
    from galerkin.electrostatic_actuation import solve_electrostatic_actuation_2d
    return solve_electrostatic_actuation_2d, dict(_actuation_inputs(), electric_potential=1.0)


def _electrostatic_actuation_path():
    from galerkin.electrostatic_actuation import electrostatic_actuation_path_2d
    return electrostatic_actuation_path_2d, dict(_actuation_inputs(), electric_potential=1.0)


def _electrostatic_actuation_modes():
    from galerkin.electrostatic_actuation import solve_electrostatic_actuation_modes_2d
    return solve_electrostatic_actuation_modes_2d, dict(_actuation_inputs(), mass_density=1e3, electric_potential=1.0, mode_count=1)


def _actuation3d_inputs():
    from electrostatic_actuation3d_cases import column
    mesh, conditions = column(1e-3, 1e-6, 2e-4)
    return dict(mesh=mesh, youngs_modulus=1e11, poisson_ratio=0.3, relative_permittivity=1.0, electric_potential=1.0, **conditions)


def _electrostatic_actuation_3d():
    from galerkin.electrostatic_actuation3d import solve_electrostatic_actuation_3d
    return solve_electrostatic_actuation_3d, _actuation3d_inputs()


def _electrostatic_actuation_path_3d():
    from galerkin.electrostatic_actuation3d import electrostatic_actuation_path_3d
    return electrostatic_actuation_path_3d, _actuation3d_inputs()


def _electrostatic_actuation_modes_3d():
    from galerkin.electrostatic_actuation3d import solve_electrostatic_actuation_modes_3d
    return solve_electrostatic_actuation_modes_3d, dict(_actuation3d_inputs(), mass_density=1e3, mode_count=1)


def _capacitance_matrix_3d_open():
    from galerkin.electrostatics3d_open import capacitance_matrix_3d_open
    mesh, inner = _open_shell_inputs()
    return capacitance_matrix_3d_open, dict(mesh=mesh, relative_permittivity=2., open_boundary="outer",
                                            conductors={"hot": inner})


def _steady_joule_heat():
    from galerkin.electric import solve_steady_electric
    from galerkin.joule_heating import solve_steady_joule_heat
    mesh, kwargs = _electric_inputs()
    electric = solve_steady_electric(**kwargs)
    return solve_steady_joule_heat, dict(mesh=mesh, electrical_result=electric, thermal_conductivity=5.0,
                                         prescribed_temperature={0: 300.0}, inward_heat_flux={"top": 2.0})


def _temperature_joule_heat():
    from galerkin.temperature_joule_heating import ConductivityModel, solve_temperature_joule_heat
    mesh, kwargs = _electric_inputs()
    right = {int(i): 300.0 for i in mesh.boundary["right"]}
    return solve_temperature_joule_heat, dict(
        mesh=mesh, electrical_conductivity=ConductivityModel(lambda t: 2.0 / (1 + 0.01 * (t - 300)), (250.0, 900.0)),
        thermal_conductivity=5.0, prescribed_electric_potential=kwargs["prescribed_electric_potential"],
        prescribed_temperature=right, initial_temperature=300.0, temperature_tolerance=1e-8,
        inward_current_density={"right": -3.0}, inward_heat_flux={"top": 2.0}, relaxation_factor=1.0,
        relative_tolerance=1e-10, iteration_limit=100)


def _convergence_error():
    from galerkin.temperature_joule_heating import JouleConvergenceError
    return JouleConvergenceError, dict(reason="maximum iterations exceeded", history=(), temperature=[300.0, 301.0])


def _heat_newton_error():
    from galerkin._heat_newton import HeatNewtonError
    return HeatNewtonError, dict(reason="maximum iterations exceeded", history=(), temperature=[300.0, 301.0])


def _radiation_newton_error():
    from galerkin._radiation import RadiationNewtonError
    return RadiationNewtonError, dict(reason="maximum iterations exceeded", history=(), temperature=[300.0, 301.0])


def _square():
    from galerkin.mesh import rectangle_mesh
    return rectangle_mesh(1.0, 1.0, 2, 2)


_ELASTIC = dict(youngs_modulus=70e9, poisson_ratio=0.3, plane="stress")


def _held(mesh):
    return {(int(i), c): 0.0 for i in mesh.boundary["left"] for c in (0, 1)}


def _constitutive_matrix():
    from galerkin.elasticity import constitutive_matrix
    return constitutive_matrix, dict(_ELASTIC)


def _elasticity():
    from galerkin.elasticity import solve_elasticity
    mesh = _square()
    return solve_elasticity, dict(_ELASTIC, mesh=mesh, prescribed_displacement=_held(mesh),
                                  body_force_density=(0.0, -1e3), traction={"right": (1e5, 0.0)})


def _elasticity_3d():
    from galerkin.elasticity3d import solve_elasticity_3d
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    fixed = {(node, axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
    return solve_elasticity_3d, dict(mesh=mesh, youngs_modulus=1e6, poisson_ratio=0.25,
                                     prescribed_displacement=fixed, body_force_density=(0., -1e3, 0.),
                                     traction={"x1": (1e3, 0., 0.)})


def _iteration_time_limit():
    from galerkin.elasticity3d import iteration_time_limit
    return iteration_time_limit, dict(duration=60.0)


def _linear_buckling_3d():
    import numpy as np
    from galerkin.buckling3d import solve_linear_buckling_3d
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1, 1, 2, 1, 1, 2)
    base = {(node, axis): 0.0 for node in mesh.boundary["z0"] for axis in range(3)}
    return solve_linear_buckling_3d, dict(
        mesh=mesh, youngs_modulus=1e6, poisson_ratio=0.25, prescribed_displacement=base,
        prestress_displacement=base, traction={"z1": (0.0, 0.0, -1e3)}, body_force_density=(0.0, 0.0, -1.0),
        temperature=np.full(mesh.num_nodes, 310.0), stress_free_temperature=300.0,
        linear_expansion_coefficient=2e-5, mode_count=1)


def _contact_body_2d():
    from galerkin.contact2d import ElasticBody2D
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    fixed = {(int(node), axis): 0.0 for node in mesh.boundary["bottom"] for axis in range(2)}
    return ElasticBody2D, dict(mesh=mesh, youngs_modulus=1e6, poisson_ratio=0.25, prescribed_displacement=fixed,
                               body_force_density=(0.0, -1e3), traction={"right": (1e3, 0.0)})


def _rigid_surface_2d():
    from galerkin.contact2d import RigidSurface2D
    return RigidSurface2D, dict(nodes=[[0.0, 1.0], [1.0, 1.0]], prescribed_displacement=(0.0, -1e-3))


def _frictional_contact_2d():
    from galerkin.contact2d import ContactLoadStep2D, ContactPair2D, RigidSurface2D, solve_frictional_contact_2d
    _, kwargs = _contact_body_2d()
    from galerkin.contact2d import ElasticBody2D
    mesh = kwargs["mesh"]
    fixed = {(int(node), axis): (0.0 if axis == 0 else -1e-4) for node in mesh.boundary["top"] for axis in range(2)}
    body = ElasticBody2D(mesh, youngs_modulus=1e6, poisson_ratio=0.25, prescribed_displacement=fixed)
    step = ContactLoadStep2D(bodies=[body], contact_pairs=[ContactPair2D((0, "bottom"),
                                                                         RigidSurface2D([[-1.0, 0.0], [2.0, 0.0]]))])
    return solve_frictional_contact_2d, dict(steps=[step], plane="strain", friction_coefficient=0.3)


def _large_sliding_frictional_contact_2d():
    from galerkin.contact2d import solve_large_sliding_frictional_contact_2d
    _, kwargs = _frictional_contact_2d()
    return solve_large_sliding_frictional_contact_2d, kwargs


def _finite_strain_frictional_contact_2d():
    from galerkin.contact2d import solve_finite_strain_frictional_contact_2d
    _, kwargs = _frictional_contact_2d()
    kwargs.pop("plane")
    return solve_finite_strain_frictional_contact_2d, kwargs


def _frictional_contact_3d():
    from galerkin.contact3d import (ContactLoadStep3D, ContactPair3D, ElasticBody3D, RigidSurface3D,
                                    solve_frictional_contact_3d)
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    fixed = {(int(node), axis): (0.0 if axis < 2 else -1e-4) for node in mesh.boundary["z1"] for axis in range(3)}
    body = ElasticBody3D(mesh, youngs_modulus=1e6, poisson_ratio=0.25, prescribed_displacement=fixed)
    plane = RigidSurface3D([[-1.0, -1.0, 0.0], [2.0, -1.0, 0.0], [2.0, 2.0, 0.0], [-1.0, 2.0, 0.0]],
                           [[0, 1, 2], [0, 2, 3]])
    step = ContactLoadStep3D(bodies=[body], contact_pairs=[ContactPair3D((0, "z0"), plane)])
    return solve_frictional_contact_3d, dict(steps=[step], friction_coefficient=0.3)


def _core_loss_inputs():
    import numpy as np
    from galerkin.core_loss import SteinmetzLoss
    law = SteinmetzLoss(reference_core_loss_density=1e4, reference_frequency=50.0, reference_magnetic_flux_density=1.0,
                        frequency_exponent=1.4, flux_density_exponent=2.2)
    return law, np.array([[1.0, 0.0]])


def _steinmetz_loss():
    from galerkin.core_loss import SteinmetzLoss
    return SteinmetzLoss, dict(reference_core_loss_density=1e4, reference_frequency=50.0,
                               reference_magnetic_flux_density=1.0, frequency_exponent=1.4, flux_density_exponent=2.2)


def _bertotti_loss():
    from galerkin.core_loss import BertottiLoss
    return BertottiLoss, dict(reference_hysteresis_loss_density=1e4, reference_excess_loss_density=1e3,
                              reference_frequency=50.0, reference_magnetic_flux_density=1.0, flux_density_exponent=1.8,
                              electrical_conductivity=2e6, thickness=0.35e-3)


def _sinusoidal_core_loss():
    from galerkin.core_loss import sinusoidal_core_loss
    law, b = _core_loss_inputs()
    return sinusoidal_core_loss, dict(magnetic_flux_density=b, frequency=50.0, loss=law)


def _waveform_core_loss():
    from galerkin.core_loss import waveform_core_loss
    law, b = _core_loss_inputs()
    return waveform_core_loss, dict(magnetic_flux_density=[b, -b, b], time=[0.0, 0.01, 0.02], loss=law)


def _core_loss_total():
    import numpy as np
    from galerkin.core_loss import core_loss_total
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    return core_loss_total, dict(mesh=mesh, core_loss_density=np.ones(8))
def _large_sliding_frictional_contact_3d():
    from galerkin.contact3d import solve_large_sliding_frictional_contact_3d
    _, kwargs = _frictional_contact_3d()
    return solve_large_sliding_frictional_contact_3d, kwargs


def _basquin_damage():
    from galerkin.fatigue import basquin_damage
    return basquin_damage, dict(stress=[0.0, 2e8, -2e8, 0.0], fatigue_strength_coefficient=9e8,
                                fatigue_strength_exponent=-0.09, mean_stress_correction="goodman",
                                ultimate_tensile_strength=6e8)


def _coffin_manson_damage():
    from galerkin.fatigue import coffin_manson_damage
    return coffin_manson_damage, dict(plastic_strain=[0.0, 2e-3, -2e-3, 0.0], fatigue_ductility_coefficient=0.3,
                                      fatigue_ductility_exponent=-0.5)


def _equivalent_stress():
    from galerkin.fatigue import equivalent_stress
    return equivalent_stress, dict(stress=[[[1e6, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]],
                                   measure="signed_von_mises")


def _cohesive_law_2d():
    from galerkin.cohesive_zone2d import CohesiveLaw2D
    return CohesiveLaw2D, dict(cohesive_stiffness=1e14, cohesive_normal_strength=3e7, cohesive_shear_strength=4e7,
                               mode_i_fracture_energy=300.0, mode_ii_fracture_energy=600.0, mixed_mode_exponent=2.0)


def _cohesive_law_2d_evaluate():
    law_class, kwargs = _cohesive_law_2d()
    return law_class(**kwargs).evaluate, dict(interface_separation=[[0.0, 1e-6]], damage=[0.0])


def _phase_field_fracture_2d():
    import numpy as np
    from galerkin.mesh import rectangle_mesh
    from galerkin.phase_field_fracture2d import solve_phase_field_fracture_2d
    mesh = rectangle_mesh(1e-3, 1e-3, 4, 4)
    return solve_phase_field_fracture_2d, dict(
        mesh=mesh, youngs_modulus=2.1e11, poisson_ratio=0.3, plane="strain", critical_energy_release_rate=2.7e3,
        length_scale=1e-3, prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0, ("right", 0): 1e-7},
        load_factors=[1.0], traction={"top": [0.0, 1e6]}, initial_damage=np.zeros(25), residual_stiffness=1e-6,
        damage_tolerance=1e-4, energy_tolerance=1e-8, staggered_iteration_limit=50, relative_tolerance=1e-10)


def _phase_field_fracture_3d():
    import numpy as np
    from galerkin.mesh3d import box_mesh
    from galerkin.phase_field_fracture3d import solve_phase_field_fracture_3d
    mesh = box_mesh(1e-3, 1e-3, 1e-3, 4, 4, 4)
    return solve_phase_field_fracture_3d, dict(
        mesh=mesh, youngs_modulus=2.1e11, poisson_ratio=0.3, critical_energy_release_rate=2.7e3, length_scale=1e-3,
        prescribed_displacement={("x0", 0): 0.0, ("y0", 1): 0.0, ("z0", 2): 0.0, ("x1", 0): 1e-7},
        load_factors=[1.0], traction={"z1": [0.0, 0.0, 1e6]}, initial_damage=np.zeros(125), residual_stiffness=1e-6,
        damage_tolerance=1e-4, energy_tolerance=1e-8, staggered_iteration_limit=50, relative_tolerance=1e-10)


def _phase_field_ductile_2d():
    import numpy as np
    from galerkin.mesh import rectangle_mesh
    from galerkin.phase_field_ductile2d import solve_phase_field_ductile_2d
    mesh = rectangle_mesh(1e-3, 1e-3, 4, 4)
    return solve_phase_field_ductile_2d, dict(
        mesh=mesh, youngs_modulus=2.1e11, poisson_ratio=0.3, critical_energy_release_rate=2.7e3, length_scale=1e-3,
        yield_stress=2.5e8, isotropic_hardening_modulus=2.1e9,
        prescribed_displacement={("left", 0): 0.0, ("bottom", 1): 0.0, ("right", 0): 1e-7}, load_factors=[1.0],
        traction={"top": [0.0, 1e6]}, initial_damage=np.zeros(25), residual_stiffness=1e-6, damage_tolerance=1e-4,
        energy_tolerance=1e-8, staggered_iteration_limit=50, relative_tolerance=1e-10,
        initial_plastic_strain=np.zeros((32, 3, 3)), initial_equivalent_plastic_strain=np.zeros(32))


def _cohesive_zone_2d():
    import numpy as np
    from galerkin.cohesive_zone2d import split_mesh_at_interface, solve_cohesive_zone_2d
    from galerkin.mesh import Mesh, rectangle_mesh
    base = rectangle_mesh(4e-3, 2e-3, 4, 2)
    regions = (base.nodes[base.triangles].mean(axis=1)[:, 1] > 1e-3).astype(int)
    mesh, interface = split_mesh_at_interface(Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges,
                                                   regions, ["lower", "upper"]), lower_region="lower",
                                              upper_region="upper")
    law_class, law_kwargs = _cohesive_law_2d()
    pattern = {("top", 1): 1.0}
    return solve_cohesive_zone_2d, dict(mesh=mesh, youngs_modulus=7e10, poisson_ratio=0.3, plane="strain",
                                        interface=interface, cohesive_law=law_class(**law_kwargs),
                                        prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0},
                                        load_pattern=pattern, control_pattern=pattern,
                                        control_displacement=[1e-9], initial_damage=np.zeros(4),
                                        relative_tolerance=1e-8, iteration_limit=30)


def _cohesive_law_3d():
    from galerkin.cohesive_zone3d import CohesiveLaw3D
    return CohesiveLaw3D, _cohesive_law_2d()[1]


def _cohesive_law_3d_evaluate():
    law_class, kwargs = _cohesive_law_3d()
    return law_class(**kwargs).evaluate, dict(interface_separation=[[1e-7, 0.0, 1e-7]], damage=[0.0])


def _cohesive_zone_3d():
    import numpy as np
    from galerkin.cohesive_zone3d import solve_cohesive_zone_3d
    from galerkin.mesh3d import Mesh3D, box_mesh
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    box, faces = box_mesh(1.0, 1.0, 1.0, 1, 1, 1), {}
    for tag, f in box.tagged_faces.items():
        faces["up_" + tag], faces["lo_" + tag] = f, f[:, [1, 0, 2]] + len(box.nodes)
    mesh = QuadraticMesh3D.from_mesh(Mesh3D(
        np.vstack([box.nodes, box.nodes * [1, 1, -1]]), np.vstack([box.tets, box.tets[:, [1, 0, 2, 3]] + len(box.nodes)]),
        {tag: np.unique(f) for tag, f in faces.items()}, tagged_faces=faces))
    law_class, law_kwargs = _cohesive_law_3d()
    pattern = {("up_z1", 2): 1.0}
    return solve_cohesive_zone_3d, dict(mesh=mesh, youngs_modulus=7e10, poisson_ratio=0.3,
                                        cohesive_interface=("lo_z0", "up_z0"), cohesive_law=law_class(**law_kwargs),
                                        prescribed_displacement={("lo_z1", c): 0.0 for c in range(3)},
                                        load_pattern=pattern, control_pattern=pattern, control_displacement=[1e-9],
                                        initial_damage=[0.0, 0.0])


def _contact_body_3d():
    from galerkin.contact3d import ElasticBody3D
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    fixed = {(int(node), axis): 0.0 for node in mesh.boundary["z0"] for axis in range(3)}
    return ElasticBody3D, dict(mesh=mesh, youngs_modulus=1e6, poisson_ratio=0.25, prescribed_displacement=fixed,
                               body_force_density=(0.0, 0.0, -1e3), traction={"x1": (1e3, 0.0, 0.0)})


def _rigid_surface_3d():
    from galerkin.contact3d import RigidSurface3D
    return RigidSurface3D, dict(nodes=[[0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [0.0, 1.0, 1.0]], triangles=[[0, 2, 1]],
                                prescribed_displacement=(0.0, 0.0, -1e-3))


def _neo_hookean_3d():
    from galerkin.hyperelasticity3d import solve_neo_hookean_3d
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    fixed = {(node, axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
    return solve_neo_hookean_3d, dict(mesh=mesh, youngs_modulus=1e6, poisson_ratio=0.25,
                                      prescribed_displacement=fixed, body_force_density=(0., -1e3, 0.),
                                      traction={"x1": (1e3, 0., 0.)}, load_steps=1)


def _non_newtonian_flow():
    from galerkin.mesh import rectangle_mesh
    from galerkin.non_newtonian import Carreau, solve_non_newtonian_flow
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    law = Carreau(zero_shear_viscosity=1.0, infinite_shear_viscosity=0.0, time_constant=1.0, flow_behavior_index=0.5)
    return solve_non_newtonian_flow, dict(mesh=mesh, viscosity_model=law, mass_density=0.0,
                                          prescribed_velocity={"left": (0.0, 0.0)},     # without a wall: no steady flow
                                          traction={"right": (1.0, 0.0)}, body_force_density=(0.0, 0.0))


def _law(name, **kwargs):
    def case():
        import galerkin.non_newtonian as nn
        return getattr(nn, name), kwargs
    return case


def _viscoelastic_flow():
    import numpy as np
    import galerkin.viscoelastic_flow2d as ve
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(1.0, 1.0, 2, 2, diagonals="alternating")          # a short channel, no triangle held whole
    model = ve.OldroydB(polymer_viscosity=0.41, relaxation_time=0.1)
    conformation = ve.channel_inflow_conformation(model, solvent_viscosity=0.59, width=1.0, mean_velocity=1.0)
    return ve.solve_viscoelastic_flow, dict(
        mesh=mesh, model=model, solvent_viscosity=0.59, mass_density=0.0,
        prescribed_velocity={"left": lambda x, y: np.stack([6*y*(1 - y), 0*y], axis=-1), "bottom": (0.0, 0.0),
                             "top": (0.0, 0.0)},
        traction={"right": (0.0, 0.0)}, body_force_density=(0.0, 0.0), inflow_conformation={"left": conformation})


def _viscoelastic(name, **kwargs):
    def case():
        import galerkin.viscoelastic_flow2d as ve
        return getattr(ve, name), kwargs
    return case


def _channel_inflow_conformation():
    import galerkin.viscoelastic_flow2d as ve
    return ve.channel_inflow_conformation, dict(model=ve.OldroydB(polymer_viscosity=0.41, relaxation_time=1.0),
                                                solvent_viscosity=0.59, width=1.0, mean_velocity=1.0)


def _hyperelastic_3d():
    from galerkin.hyperelasticity3d import MooneyRivlin, solve_hyperelastic_3d
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    fixed = {(node, axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
    return solve_hyperelastic_3d, dict(mesh=mesh, youngs_modulus=1e6, poisson_ratio=0.3,
                                       prescribed_displacement=fixed, model=MooneyRivlin(c01_fraction=0.5),
                                       body_force_density=(0., -1e3, 0.), traction={"x1": (1e3, 0., 0.)}, load_steps=1)


def _explicit_dynamics_3d():
    from galerkin.explicit_dynamics3d import RigidPlane3D, solve_explicit_dynamics_3d
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    fixed = {(int(node), axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
    wall = RigidPlane3D([1.001, 0.0, 0.0], [-1.0, 0.0, 0.0])
    return solve_explicit_dynamics_3d, dict(mesh=mesh, youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1000.0,
                                            time=[0.0, 1e-3], prescribed_displacement=fixed,
                                            body_force_density=(0., -1e3, 0.), traction={"x1": (1e3, 0., 0.)},
                                            mass_proportional_damping_coefficient=1.0, safety_factor=0.9,
                                            contact={"x1": wall}, contact_penalty_factor=1.0)


def _rigid_plane_3d():
    from galerkin.explicit_dynamics3d import RigidPlane3D
    return RigidPlane3D, dict(point=[0.0, 0.0, 0.0], normal=[0.0, 0.0, 1.0], displacement=[0.0, 0.0, 1e-3],
                              friction_coefficient=0.3)


def _surface_pair_3d():
    from galerkin.explicit_dynamics3d import SurfacePair3D
    return SurfacePair3D, dict(friction_coefficient=0.3)


def _artificial_viscosity():
    from galerkin.explicit_dynamics3d import ArtificialViscosity
    return ArtificialViscosity, dict(linear_bulk_viscosity_coefficient=0.06, quadratic_bulk_viscosity_coefficient=1.2)


def _rigid_sphere_3d():
    from galerkin.explicit_dynamics3d import RigidSphere3D
    return RigidSphere3D, dict(center=[0.0, 0.0, 1.0], radius=0.5, displacement=[0.0, 0.0, -1e-3],
                               friction_coefficient=0.3)


def _j2_plasticity():
    from galerkin.explicit_dynamics3d import J2Plasticity, LinearHardening
    return J2Plasticity, dict(yield_stress=2e8, hardening=LinearHardening(isotropic_hardening_modulus=1e9))


def _linear_hardening():
    from galerkin.explicit_dynamics3d import LinearHardening
    return LinearHardening, dict(isotropic_hardening_modulus=1e9)


def _voce_hardening():
    from galerkin.explicit_dynamics3d import VoceHardening
    return VoceHardening, dict(saturation_stress=1e8, saturation_rate=10.0, isotropic_hardening_modulus=1e8)


def _tabular_hardening():
    from galerkin.explicit_dynamics3d import TabularHardening
    return TabularHardening, dict(equivalent_plastic_strain=[0.0, 0.1], flow_stress=[2e8, 3e8])


def _contact_step_cap():
    from galerkin.explicit_dynamics3d import contact_step_cap
    return contact_step_cap, dict(omega0_squared=4.0e12, pairs_per_node=1, contact_penalty_factor=1.0,
                                  contact_step_limit=0.5)


def _mooney_rivlin():
    from galerkin.hyperelasticity3d import MooneyRivlin
    return MooneyRivlin, dict(c01_fraction=0.5)


def _finite_strain_j2_plasticity_3d():
    from galerkin.finite_strain_plasticity3d import solve_finite_strain_j2_plasticity_3d
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    fixed = {(node, axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
    return solve_finite_strain_j2_plasticity_3d, dict(
        mesh=mesh, youngs_modulus=2e11, poisson_ratio=0.3, yield_stress=2.5e8, isotropic_hardening_modulus=1e9,
        prescribed_displacement=fixed, body_force_density=(0., -1e3, 0.), traction={"x1": (1e3, 0., 0.)},
        load_factors=[1.0])


def _discarded_volume_change():
    from galerkin.finite_strain_plasticity3d import discarded_volume_change
    from galerkin.mesh3d import box_mesh
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    mesh = QuadraticMesh3D(box_mesh(1, 1, 1, 1, 1, 1))
    return discarded_volume_change, dict(mesh=mesh, displacement=[1e-3*mesh.nodes**2], nodes=mesh.nodes)


def _chaboche_plasticity_3d():
    from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d
    _, kwargs = _j2_plasticity_3d()
    kwargs = {name: value for name, value in kwargs.items() if not name.endswith("hardening_modulus")}
    return solve_chaboche_plasticity_3d, kwargs | dict(back_stress_modulus=[1e10], back_stress_recovery=[100.],
                                                       isotropic_saturation_stress=1e7, isotropic_saturation_rate=10.)


def _drucker_prager_3d():
    from galerkin.drucker_prager3d import solve_drucker_prager_3d
    _, kwargs = _j2_plasticity_3d()
    kwargs = {name: value for name, value in kwargs.items() if not name.endswith("hardening_modulus")
              and name != "yield_stress"}
    return solve_drucker_prager_3d, kwargs | dict(friction_angle=.4, dilation_angle=.2, cohesion=1e6,
                                                  cohesion_hardening_modulus=1e6)


def _j2_plasticity_3d():
    from galerkin.mesh3d import box_mesh
    from galerkin.plasticity3d import solve_j2_plasticity_3d
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    fixed = {(node, axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
    return solve_j2_plasticity_3d, dict(mesh=mesh, youngs_modulus=2e11, poisson_ratio=0.3, yield_stress=2.5e8,
                                        isotropic_hardening_modulus=1e9, kinematic_hardening_modulus=1e9,
                                        prescribed_displacement=fixed, body_force_density=(0., -1e3, 0.),
                                        traction={"x1": (1e3, 0., 0.)}, load_factors=[1.0])


def _structural_harmonic_3d():
    from galerkin.structural_harmonic3d import solve_structural_harmonic_3d
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    fixed = {(node, axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
    return solve_structural_harmonic_3d, dict(mesh=mesh, youngs_modulus=1e6, poisson_ratio=.25,
                                             mass_density=1000., prescribed_displacement=fixed, frequency=[1.],
                                             body_force_density=(1., 0., 0.), traction={"x1": (1., 0., 0.)},
                                             mass_proportional_damping_coefficient=.2,
                                             stiffness_proportional_damping_coefficient=1e-4)


def _skipped_resonance():
    from galerkin.structural_harmonic3d import skipped_resonance
    solve, kwargs = _structural_harmonic_3d()
    response = solve(**kwargs)
    return skipped_resonance, dict({k: v for k, v in kwargs.items() if k != "frequency"}, response=response)


def _structural_transient_3d():
    from galerkin.structural_transient3d import solve_structural_transient_3d
    _, kwargs = _elasticity_3d()
    return solve_structural_transient_3d, dict(kwargs, mass_density=2000., time=[0., 0.01],
                                              mass_proportional_damping_coefficient=1.,
                                              stiffness_proportional_damping_coefficient=1e-4)


def _structural_modes_3d():
    from galerkin.structural_modes3d import solve_structural_modes_3d
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    fixed = {(node, axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
    return solve_structural_modes_3d, dict(mesh=mesh, youngs_modulus=1e6, poisson_ratio=.25,
                                          mass_density=1000., prescribed_displacement=fixed, mode_count=2)


def _wheel_load_3d():
    from galerkin.cyclic_symmetry3d import WheelLoad3D
    return WheelLoad3D, dict(traction={"z1": (1., 0., 0.)}, body_force_density=(1., 0., 0.))


def _wheel_heat_load_3d():
    from galerkin.cyclic_symmetry3d import WheelHeatLoad3D
    return WheelHeatLoad3D, dict(inward_heat_flux={"z1": 1.}, heat_source_density=1.)


def _cyclic_modes_3d():
    import numpy as np
    from galerkin import box_mesh
    from galerkin.cyclic_symmetry3d import solve_cyclic_modes_3d
    from galerkin.mesh3d import Mesh3D
    # A quarter of a square ring: the box's x becomes the radius 1..2 and its y the angle.
    box = box_mesh(1., 1., 1., 1, 2, 1)
    r, angle = 1. + box.nodes[:, 0], np.pi / 2 * box.nodes[:, 1]
    mesh = Mesh3D(np.column_stack((r * np.cos(angle), r * np.sin(angle), box.nodes[:, 2])), box.tets,
                  tagged_faces=box.tagged_faces)
    held = {(int(i), c): 0. for i in mesh.boundary["z0"] for c in range(3)}
    return solve_cyclic_modes_3d, dict(mesh=mesh, cut_faces=("y0", "y1"), sector_count=4, rotation_axis=(0., 0., 1.),
                                       position=(0., 0., 0.), youngs_modulus=1e5, poisson_ratio=.3, mass_density=1000.,
                                       prescribed_displacement=held, mode_count=2)


def _cyclic_elasticity_3d():
    from galerkin.cyclic_symmetry3d import solve_cyclic_elasticity_3d
    _, kwargs = _cyclic_modes_3d()
    del kwargs["mode_count"]
    return solve_cyclic_elasticity_3d, dict(kwargs, traction={"z1": (1., 0., 0.)}, body_force_density=(1., 0., 0.),
                                            angular_velocity=1.)


def _cyclic_steady_heat_3d():
    from galerkin.cyclic_symmetry3d import solve_cyclic_steady_heat_3d
    _, kwargs = _cyclic_modes_3d()
    geometry = {name: kwargs[name] for name in ("mesh", "cut_faces", "sector_count", "rotation_axis", "position")}
    held = {int(i): 300. for i in kwargs["mesh"].boundary["z0"]}
    return solve_cyclic_steady_heat_3d, dict(geometry, thermal_conductivity=2., prescribed_temperature=held,
                                             heat_source_density=5., inward_heat_flux={"z1": 3.})


def _submodel_elasticity_3d():
    from galerkin import box_mesh
    from galerkin.elasticity3d import solve_elasticity_3d
    from galerkin.submodel3d import solve_submodel_elasticity_3d
    whole, material = box_mesh(1., 1., 1., 1, 1, 1), dict(youngs_modulus=1e5, poisson_ratio=.3)
    held = {(int(i), c): 0. for i in whole.boundary["x0"] for c in range(3)}
    coarse = solve_elasticity_3d(whole, prescribed_displacement=held, traction={"x1": (1., 0., 0.)}, **material)
    return solve_submodel_elasticity_3d, dict(material, mesh=box_mesh(.5, 1., 1., 1, 1, 1), cut_faces="x1", global_mesh=whole,
                                              global_result=coarse, prescribed_displacement=held,
                                              traction={"y0": (0., 0., 0.)}, body_force_density=(0., 0., 0.),
                                              outside_distance_limit=0.)


def _compare_submodel_stress_3d():
    from galerkin import box_mesh
    from galerkin.submodel3d import compare_submodel_stress_3d
    solve, kwargs = _submodel_elasticity_3d()
    larger = box_mesh(.75, 1., 1., 1, 1, 1)
    return compare_submodel_stress_3d, dict(first=solve(**kwargs), second=solve(**dict(kwargs, mesh=larger)), position=[.2, .5, .5],
                                            outside_distance_limit=0.)


def _submodel_steady_heat_3d():
    from galerkin import box_mesh
    from galerkin.submodel3d import solve_submodel_steady_heat_3d
    from galerkin.thermal3d import solve_steady_heat_3d
    whole = box_mesh(1., 1., 1., 1, 1, 1)
    coarse = solve_steady_heat_3d(whole, thermal_conductivity=2., prescribed_temperature={0: 300.}, heat_source_density=5.)
    return solve_submodel_steady_heat_3d, dict(mesh=box_mesh(.5, 1., 1., 1, 1, 1), cut_faces="x1", global_mesh=whole,
                                               global_result=coarse, thermal_conductivity=2., prescribed_temperature={0: 300.},
                                               heat_source_density=5., inward_heat_flux={"y0": 1.}, outside_distance_limit=0.)
def _reduce_heat_3d():
    from galerkin import box_mesh
    from galerkin.state_space3d import HeatFluxInput, PointTemperatureOutput, reduce_heat_3d
    return reduce_heat_3d, dict(mesh=box_mesh(1., 1., 1., 1, 1, 1), thermal_conductivity=2., volumetric_heat_capacity=1e6,
                                inputs={"q": HeatFluxInput("x1")}, outputs={"t": PointTemperatureOutput(position=(1., 0., 0.))},
                                time_range=(1., 1e6), initial_temperature=300., prescribed_temperature={0: 300.},
                                heat_source_density=5., inward_heat_flux={"z1": 3.}, relative_tolerance=.1)


def _ambient_temperature_input():
    from galerkin.state_space3d import AmbientTemperatureInput
    return AmbientTemperatureInput, dict(faces="x1", heat_transfer_coefficient=5.)


def _point_temperature_output():
    from galerkin.state_space3d import PointTemperatureOutput
    return PointTemperatureOutput, dict(position=(1., 0., 0.))


def _state_space_frequency_response():
    reduce, kwargs = _reduce_heat_3d()
    return reduce(**kwargs).frequency_response, dict(frequency=1e-6)


def _state_space_simulate():
    reduce, kwargs = _reduce_heat_3d()
    return reduce(**kwargs).simulate, dict(time=[0., 10.], inputs={"q": 1.})


def _reduce_structure_3d():
    from galerkin import box_mesh
    from galerkin.structural_state_space3d import RigidInterface, reduce_structure_3d
    mesh = box_mesh(1., 1., 1., 2, 1, 1)
    return reduce_structure_3d, dict(mesh=mesh, rigid_interfaces={"a": RigidInterface("x1")}, youngs_modulus=1e9, poisson_ratio=.3, mass_density=1000.,
                                     mode_count=2, modal_damping_ratio=.02, mass_proportional_damping_coefficient=0.,
                                     stiffness_proportional_damping_coefficient=0.,
                                     prescribed_displacement={(int(n), c): 0. for n in mesh.boundary["x0"] for c in range(3)})


def _rigid_interface():
    from galerkin.structural_state_space3d import RigidInterface
    return RigidInterface, dict(faces="x1", position=(1., 0., 0.))


def _point_displacement_output():
    from galerkin.structural_state_space3d import PointDisplacementOutput
    return PointDisplacementOutput, dict(position=(1., 0., 0.), direction=(0., 0., 1.))


def _structural_state_space_frequency_response():
    reduce, kwargs = _reduce_structure_3d()
    return reduce(**kwargs).frequency_response, dict(frequency=1.)


def _structural_state_space_simulate():
    reduce, kwargs = _reduce_structure_3d()
    model = reduce(**kwargs)
    return model.simulate, dict(time=[0., 10.], inputs={name: 1. for name in model.input_names})


def _join_state_space():
    from galerkin.structural_state_space3d import RigidInterface, join_state_space
    reduce, kwargs = _reduce_structure_3d()
    model = reduce(**dict(kwargs, rigid_interfaces={"a": RigidInterface("x1")}))
    return join_state_space, dict(models={"p": model, "q": model}, connections=[("p.a", "q.a")], modal_damping_ratio=.02)


def _prestressed_modes_3d():
    from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
    _, kwargs = _structural_modes_3d()
    return solve_prestressed_modes_3d, dict(
        kwargs, prestress_displacement=kwargs["prescribed_displacement"], traction={"x1": (1., 0., 0.)},
        body_force_density=(1., 0., 0.), temperature=[301.] * kwargs["mesh"].num_nodes, stress_free_temperature=300.,
        linear_expansion_coefficient=1e-6)

def _prestressed_harmonic_3d():
    from galerkin.prestressed_harmonic3d import solve_prestressed_harmonic_3d
    _, kwargs = _structural_modes_3d()
    del kwargs["mode_count"]
    return solve_prestressed_harmonic_3d, dict(
        kwargs, prestress_displacement=kwargs["prescribed_displacement"], frequency=[1.], traction={"x1": (1., 0., 0.)},
        body_force_density=(1., 0., 0.), mass_proportional_damping_coefficient=1.,
        stiffness_proportional_damping_coefficient=1.)


def _rotating_modes_3d():
    from galerkin.rotating_modes3d import solve_rotating_modes_3d
    _, kwargs = _prestressed_modes_3d()
    return solve_rotating_modes_3d, dict(kwargs, angular_velocity=1., rotation_axis=(0., 0., 1.), position=(0., 0., 0.))


def _campbell_diagram_3d():
    from galerkin.rotating_modes3d import campbell_diagram_3d
    _, kwargs = _rotating_modes_3d()
    return campbell_diagram_3d, dict(kwargs, angular_velocity=[1., 2.])


def _critical_speeds_3d():
    from galerkin.rotating_modes3d import critical_speeds_3d
    _, kwargs = _rotating_modes_3d()
    del kwargs["angular_velocity"]
    return critical_speeds_3d, dict(kwargs, mode_count=1)


def _connected_elasticity_3d():
    from galerkin.mesh3d import box_mesh
    from galerkin.structural_connections3d import PointSpring, RigidLink, solve_connected_elasticity_3d
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    spring = PointSpring("end", translational_spring_stiffness=(1., 1., 1.))
    return solve_connected_elasticity_3d, dict(
        mesh=mesh, youngs_modulus=1., poisson_ratio=.25, links={"end": RigidLink("x1", position=(1., 0., 0.))},
        prescribed_displacement={(int(n), a): 0. for n in mesh.boundary["x0"] for a in range(3)},
        prescribed_points={("end", "rx"): 0.}, force={"end": (1., 0., 0.)}, moment={"end": (0., 1., 0.)},
        springs={"ground": spring}, body_force_density=(0., 0., 1.), traction={"y0": (0., 1., 0.)})


def _connected_modes_3d():
    from galerkin.structural_connections3d import PointMass, solve_connected_modes_3d
    _, options = _connected_elasticity_3d()
    for name in ("force", "moment", "body_force_density", "traction"):
        del options[name]
    return solve_connected_modes_3d, dict(options, mass_density=1., point_masses={"end": PointMass(mass=1.)}, mode_count=1)


def _point_mass():
    from galerkin.structural_connections3d import PointMass
    return PointMass, dict(mass=1., rotational_inertia=((1., 0., 0.), (0., 1., 0.), (0., 0., 1.)))


def _connected_bond_resultant():
    from galerkin.mesh3d import Mesh3D, box_mesh
    from galerkin.structural_connections3d import solve_connected_elasticity_3d
    import numpy as np
    box = box_mesh(1, 1, 1, 1, 1, 1)
    count = len(box.nodes)
    tags = {f"{side}_{tag}": faces + shift for side, shift in (("a", 0), ("b", count))
            for tag, faces in box.tagged_faces.items()}
    mesh = Mesh3D(np.vstack((box.nodes, box.nodes + [1., 0., 0.])), np.vstack((box.tets, box.tets + count)),
                  tagged_faces=tags)
    result = solve_connected_elasticity_3d(
        mesh, youngs_modulus=1., poisson_ratio=.25, bonded_interfaces=[("a_x1", "b_x0")],
        prescribed_displacement={(int(n), a): 0. for n in box.boundary["x0"] for a in range(3)})
    return result.bond_resultant, dict(face_tag="a_x1", position=(1., 0., 0.))


def _rigid_link():
    from galerkin.structural_connections3d import RigidLink
    return RigidLink, dict(faces="x1", position=(1., 0., 0.))


def _distributing_link():
    from galerkin.structural_connections3d import DistributingLink
    return DistributingLink, dict(faces="x1", position=(1., 0., 0.))


def _point_spring():
    from galerkin.structural_connections3d import PointSpring
    return PointSpring, dict(first="p", translational_spring_stiffness=(1., 0., 0.),
                             rotational_spring_stiffness=(0., 1., 0.), position=(0., 0., 0.))


def _pretension_section():
    from galerkin.structural_connections3d import PretensionSection
    return PretensionSection, dict(faces=("a", "b"), axial_force=1.)


def _random_vibration_3d():
    from galerkin.random_vibration3d import solve_random_vibration_3d
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    fixed = {(node, axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
    return solve_random_vibration_3d, dict(mesh=mesh, youngs_modulus=1e6, poisson_ratio=.25, mass_density=1000.,
                                           prescribed_displacement=fixed, excitation_direction=(0., 0., 1.),
                                           frequency=[1., 100.], base_acceleration_spectral_density=[1., 1.],
                                           mode_count=2, modal_damping_ratio=.05)


def _reduce_substructure_3d():
    from galerkin.substructuring3d import reduce_substructure_3d
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(1, 1, 1, 2, 1, 1)
    return reduce_substructure_3d, dict(mesh=mesh, youngs_modulus=1e6, poisson_ratio=.25, mass_density=1000.,
                                        interface_nodes={"joint": mesh.boundary["x1"]}, mode_count=1,
                                        prescribed_displacement={(int(mesh.boundary["x0"][0]), 0): 0.})


def _assembled_modes_3d():
    from galerkin.substructuring3d import solve_assembled_modes_3d
    reduce, kwargs = _reduce_substructure_3d()
    return solve_assembled_modes_3d, dict(parts=[reduce(**kwargs)], connections=[], mode_count=1,
                                          placements=[None])


def _design_spectrum():
    from galerkin.response_spectrum3d import DesignSpectrum
    return DesignSpectrum, dict(modal_damping_ratio=.05, frequency=[1., 100.], spectral_acceleration=[2., 2.])


def _design_spectrum_at():
    cls, kwargs = _design_spectrum()
    return cls(**kwargs).spectral_acceleration_at, dict(frequency=[10.])


def _reference_stress():
    from galerkin.fatigue import reference_stress
    return reference_stress, dict(stress=[[[1e6, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]],
                                  measure="signed_von_mises")


def _cqc_correlation():
    from galerkin.response_spectrum3d import cqc_correlation
    return cqc_correlation, dict(frequency=[1., 2.], modal_damping_ratio=.05)


def _response_spectrum():
    import numpy as np
    from galerkin.mesh3d import box_mesh
    from galerkin.response_spectrum3d import DesignSpectrum, solve_response_spectrum_3d
    mesh = box_mesh(1., .5, .5, 2, 1, 1)
    solid = dict(youngs_modulus=200e9, poisson_ratio=.3, mass_density=7800.,
                 prescribed_displacement={(int(n), c): 0. for n in mesh.boundary["x0"] for c in range(3)}, mode_count=1)
    spectrum = DesignSpectrum(modal_damping_ratio=.05, frequency=[1e-3, 1e9], spectral_acceleration=[1., 1.])
    response = solve_response_spectrum_3d(mesh, **solid, excitation_direction=np.array([0., 0., 1.]), spectrum=spectrum,
                                          zero_period_acceleration=1.)
    return mesh, solid, spectrum, response


def _combination_checks():
    from galerkin.response_spectrum3d import combination_checks
    _mesh, _solid, spectrum, response = _response_spectrum()
    return combination_checks, dict(response=response, spectrum=spectrum, frequency=1e4)


def _next_natural_frequency():
    from galerkin.response_spectrum3d import next_natural_frequency
    mesh, solid, _spectrum, _response = _response_spectrum()
    return next_natural_frequency, dict(mesh=mesh, **solid)


def _combine_modal_responses():
    from galerkin.response_spectrum3d import combine_modal_responses
    return combine_modal_responses, dict(values=[1., -2.], frequency=[1., 2.], modal_damping_ratio=.05,
                                         combination="cqc", rigid_response_coefficient=[.5, 1.],
                                         missing_mass_response=.5)


def _rigid_response_coefficient():
    from galerkin.response_spectrum3d import DesignSpectrum, rigid_response_coefficient
    spectrum = DesignSpectrum(modal_damping_ratio=.05, frequency=[1., 10.], spectral_acceleration=[2., 1.])
    return rigid_response_coefficient, dict(frequency=[2., 5.], spectrum=spectrum, zero_period_acceleration=1.)


def _response_spectrum_3d():
    from galerkin.response_spectrum3d import solve_response_spectrum_3d
    from galerkin.mesh3d import box_mesh
    cls, kwargs = _design_spectrum()
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    fixed = {(node, axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
    spectrum = cls(modal_damping_ratio=.05, frequency=[1e-3, 1e6], spectral_acceleration=[2., 2.])
    return solve_response_spectrum_3d, dict(mesh=mesh, youngs_modulus=1e6, poisson_ratio=.25, mass_density=1000.,
                                            prescribed_displacement=fixed, excitation_direction=(0., 0., 1.),
                                            spectrum=spectrum, mode_count=2, zero_period_acceleration=1.)


def _maxwell_field_3d():
    from galerkin.maxwell3d import solve_time_harmonic_electric_field_3d
    from galerkin.mesh3d import box_mesh
    return solve_time_harmonic_electric_field_3d, dict(mesh=box_mesh(.02, .01, .04, 2, 1, 4), frequency=10e9,
                                                       relative_permittivity=1.0, port_faces=["z0"], driven_port="z0",
                                                       absorbing_faces=["z1"])


def _maxwell_scattering_3d():
    from galerkin.maxwell3d import scattering_matrix_3d
    from galerkin.mesh3d import box_mesh
    return scattering_matrix_3d, dict(mesh=box_mesh(.02, .01, .04, 2, 1, 4), frequency=10e9, relative_permittivity=1.0,
                                      port_faces=["z0", "z1"])


def _radiation_case():
    import numpy as np
    from galerkin.core.spaces import EdgeSpace3D
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(.6, .6, .6, 4, 4, 4)
    mesh.nodes[:] -= .3
    space = EdgeSpace3D(mesh)
    current = np.zeros(space.num_edges)
    ends = mesh.nodes[space.edges]                                       # (E, 2, 3): one edge on the z axis at 0
    current[np.flatnonzero(np.all(np.abs(ends[:, :, :2]) < 1e-12, axis=(1, 2)) & (ends[:, :, 2].min(axis=1) == 0))[0]] = 1.0
    enclosed = np.abs(mesh.nodes[mesh.tets].mean(axis=1)).max(axis=1) < .1
    return mesh, current, enclosed


def _edge_current_3d():
    from galerkin.radiation3d import solve_edge_current_3d
    mesh, current, _ = _radiation_case()
    return solve_edge_current_3d, dict(mesh=mesh, frequency=3e8, relative_permittivity=1.0, current=current,
                                       absorbing_faces=["x0", "x1", "y0", "y1", "z0", "z1"])


def _far_field_pattern_3d():
    import numpy as np
    from galerkin.radiation3d import far_field_pattern_3d
    mesh, _, enclosed = _radiation_case()
    from galerkin.core.spaces import EdgeSpace3D
    return far_field_pattern_3d, dict(mesh=mesh, field=np.zeros(EdgeSpace3D(mesh).num_edges), frequency=3e8,
                                      enclosed=enclosed, relative_permittivity=1.0, directions=[[0., 0., 1.]],
                                      polar_points=4)


def _radiated_field_3d():
    from galerkin.radiation3d import radiated_electric_field_3d
    function, kwargs = _far_field_pattern_3d()
    kwargs.pop("directions"), kwargs.pop("polar_points")
    return radiated_electric_field_3d, dict(kwargs, points=[[3., 0., 0.]])


def _coax_modal():
    from coax_meshes3d import coax, tem_mode
    mesh, tri, layer = coax(.25e-3, 1e-3, 5e-3, 1, 12, 2)
    return mesh, [tem_mode(mesh, tri, layer, 0, .25e-3), tem_mode(mesh, tri, layer, 2, .25e-3)]


def _maxwell_modal_3d():
    from galerkin.maxwell3d import solve_modal_ports_3d
    mesh, modes = _coax_modal()
    return solve_modal_ports_3d, dict(mesh=mesh, frequency=1e9, relative_permittivity=4.0, port_faces=["near", "far"],
                                      modes=modes)


def _maxwell_sweep_3d():
    import numpy as np
    from galerkin.maxwell3d import sweep_scattering_3d
    from galerkin.mesh3d import box_mesh
    return sweep_scattering_3d, dict(mesh=box_mesh(.02, .01, .04, 2, 1, 4), frequency=np.linspace(8e9, 14e9, 5),
                                     relative_permittivity=1.0, port_faces=["z0", "z1"])


def _maxwell_sweep_evaluate():
    target, kwargs = _maxwell_sweep_3d()
    return target(**kwargs).evaluate, dict(frequency=9e9)


def _acoustic_pressure_3d():
    from galerkin.acoustics3d import solve_acoustic_pressure_3d
    from galerkin.mesh3d import box_mesh
    return solve_acoustic_pressure_3d, dict(mesh=box_mesh(1, .1, .1, 4, 1, 1), frequency=343., mass_density=1.2,
                                            speed_of_sound=343., prescribed_acoustic_pressure={"x0": 1.0},
                                            outward_normal_velocity={"y0": 1e-3},
                                            specific_acoustic_impedance={"x1": 411.6})


def _acoustic_ports_3d():
    from galerkin.acoustic_ports import solve_acoustic_ports_3d
    from galerkin.mesh3d import box_mesh
    return solve_acoustic_ports_3d, dict(mesh=box_mesh(1, .1, .1, 4, 1, 1), frequency=343., mass_density=1.2, speed_of_sound=343., ports=("x0",),
                                         specific_acoustic_impedance={"x1": 411.6})


def _pml_box():
    from galerkin.acoustics3d import PMLBox
    return PMLBox, dict(lower_corner_position=(0., 0., 0.), upper_corner_position=(1., .1, .1),
                        pml_thickness={"x1": .25}, pml_absorption_rate={"x1": 9477.44})


def _narrow_duct():
    from galerkin.acoustics3d import NarrowDuct
    return NarrowDuct, dict(cross_section="circle", radius=2e-4, gap=None, dynamic_viscosity=1.81e-5,
                            thermal_conductivity=0.0257, specific_heat_capacity=1005.0, ambient_temperature=293.15)


def _narrow_duct_effective_fluid():
    target, kwargs = _narrow_duct()
    return target(**kwargs).effective_fluid, dict(frequency=1e3, mass_density=1.2, speed_of_sound=343.)


def _johnson_champoux_allard():
    from galerkin.porous_acoustics import JohnsonChampouxAllard
    return JohnsonChampouxAllard, dict(porosity=0.98, airflow_resistivity=1.8e4, tortuosity=1.05,
                                       viscous_characteristic_length=7e-5, thermal_characteristic_length=1.5e-4,
                                       dynamic_viscosity=1.81e-5, thermal_conductivity=0.0257, specific_heat_capacity=1005.0,
                                       ambient_temperature=293.15, static_thermal_permeability=3e-9, frame_mass_density=12.0)


def _frame_resonance():
    from galerkin.porous_acoustics import frame_resonance_frequency
    return frame_resonance_frequency, dict(thickness=0.02, frame_mass_density=46.0, frame_youngs_modulus=214e3, poisson_ratio=0.3)


def _delany_bazley_miki():
    from galerkin.porous_acoustics import DelanyBazleyMiki
    return DelanyBazleyMiki, dict(airflow_resistivity=1.8e4)


def _acoustic_layer():
    from galerkin.layered_acoustics import AcousticLayer
    return AcousticLayer, dict(thickness=0.05)


def _acoustic_sheet():
    from galerkin.layered_acoustics import AcousticSheet
    return AcousticSheet, dict(specific_acoustic_impedance=400.0, surface_mass_density=0.2, coincidence_frequency=2500.0, mechanical_loss_factor=0.01)


def _acoustic_stack(method=None, **given):
    def case():
        from galerkin.layered_acoustics import AcousticSheet, AcousticStack
        parts = dict(layers=[AcousticSheet(specific_acoustic_impedance=400.0), _acoustic_layer()[0](thickness=0.05)], mass_density=1.2, speed_of_sound=343.0)
        return (AcousticStack, parts) if method is None else (getattr(AcousticStack(**parts), method), dict(frequency=500.0, **given))
    return case


def _porous_method(material, method):
    def case():
        target, kwargs = material()
        air = dict(frequency=1e3, mass_density=1.2, speed_of_sound=343.)
        return getattr(target(**kwargs), method), air if method == "effective_fluid" else dict(air, thickness=0.03)
    return case


def _perforated_plate():
    from galerkin.perforated_plates import PerforatedPlate
    return PerforatedPlate, dict(hole_diameter=8e-4, plate_thickness=8e-4, open_area_ratio=0.02, dynamic_viscosity=1.81e-5,
                                 end_resistance_factor=4.0, end_mass_factor=0.8)


def _perforated_plate_impedance():
    target, kwargs = _perforated_plate()
    return target(**kwargs).transfer_impedance, dict(frequency=1e3, mass_density=1.2)


def _computed_end(mass):
    def case():
        from galerkin import perforated_plates as module
        kwargs = dict(perforation_constant=3.0)
        return ((module.computed_sharp_edge_end_mass_factor, dict(kwargs, open_area_ratio=0.02)) if mass else
                (module.computed_sharp_edge_end_resistance_factor, kwargs))
    return case


def _acoustic_modes_3d():
    from galerkin.acoustics3d import solve_acoustic_modes_3d
    from galerkin.mesh3d import box_mesh
    return solve_acoustic_modes_3d, dict(mesh=box_mesh(1, .8, .6, 2, 2, 2), mass_density=1.2, speed_of_sound=343.,
                                         mode_count=2, prescribed_acoustic_pressure={"x1": 0.0})


def _acoustic_transient_3d():
    from galerkin.acoustics3d import solve_acoustic_transient_3d
    from galerkin.mesh3d import box_mesh
    return solve_acoustic_transient_3d, dict(mesh=box_mesh(1, .8, .6, 2, 2, 2), mass_density=1.2, speed_of_sound=343.,
                                             time=[0.0, 1e-4, 2e-4], initial_acoustic_pressure=0.0,
                                             outward_normal_velocity={"x0": 1e-3},
                                             specific_acoustic_impedance={"x1": 411.6})


def _acoustic_sample_3d():
    """A square of a hard floor with a box of gas over it: nothing absorbs, which the refusals do not need."""
    import numpy as np
    from galerkin.acoustics3d import PMLBox, solve_acoustic_sample_3d
    from galerkin.mesh3d import Mesh3D, box_mesh, face_owners
    box = box_mesh(5., 5., 3., 5, 5, 3)
    centre = box.nodes[box.tets].mean(axis=1)
    over = np.all((centre[:, :2] > 2.) & (centre[:, :2] < 3.), axis=1) & (centre[:, 2] < 1.)
    every, count = box.faces()
    inner = every[count == 2]
    owners = face_owners(box.tets, box.num_nodes, inner)[0] // 4
    mesh = Mesh3D(box.nodes, box.tets.copy(), interior_faces={"around": inner[over[owners[:, 0]] != over[owners[:, 1]]]})
    sides = ("x0", "x1", "y0", "y1", "z1")
    pml = PMLBox(lower_corner_position=(1., 1., 0.), upper_corner_position=(4., 4., 2.), pml_thickness=dict.fromkeys(sides, 1.),
                 pml_absorption_rate=dict.fromkeys(sides, 3e3))
    return solve_acoustic_sample_3d, dict(mesh=mesh, frequency=40., mass_density=1.2, speed_of_sound=343., direction=(0., 0., -1.),
                                          enclosing_surface="around", pml=pml, porous_regions=None, interior_impedances=None)


def _tetrahedron_surface():
    from galerkin.acoustics3d_boundary import ClosedSurface3D
    return ClosedSurface3D(nodes=[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
                           triangles=[[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]], face_tags={"slant": [3]})


def _plane_wave():
    from galerkin.acoustics3d_boundary import PlaneWave
    return PlaneWave, dict(direction=(0., 0., 1.), acoustic_pressure=1.0)


def _acoustic_exterior_3d():
    from galerkin.acoustics3d_boundary import solve_acoustic_exterior_3d
    wave, wave_kwargs = _plane_wave()
    return solve_acoustic_exterior_3d, dict(surface=_tetrahedron_surface(), frequency=20., mass_density=1.2,
                                            speed_of_sound=343., outward_normal_velocity={"slant": -1e-3},
                                            incident=wave(**wave_kwargs), memory_limit=2.0 ** 30)


def _thermoviscous_acoustics(layer=False):
    from galerkin import thermoviscous_acoustics as module
    from galerkin.mesh import rectangle_mesh
    kwargs = dict(mesh=rectangle_mesh(1e-3, 1e-4, 8, 8), frequency=1e3, mass_density=1.2, speed_of_sound=343.,
                  dynamic_viscosity=1.81e-5, thermal_conductivity=0.0257, specific_heat_capacity=1005.,
                  ambient_temperature=293.15, isobaric_expansion_coefficient=1 / 293.15,
                  prescribed_acoustic_pressure={"left": 1.0}, specific_acoustic_impedance={"right": 411.6},
                  slip_walls=("bottom",), adiabatic_walls=(), coordinate_system="cartesian")
    if layer:
        return module.solve_boundary_layer_acoustics, dict(kwargs, outward_normal_velocity={"top": 1e-3})
    return module.solve_thermoviscous_acoustics, dict(kwargs, bulk_viscosity=1.1e-5,
                                                      prescribed_velocity={"top": (0.0, 1e-3)})


def _boundary_layer_acoustics():
    return _thermoviscous_acoustics(layer=True)


def _vibroacoustic_exterior_3d():
    from galerkin.mesh3d import box_mesh
    from galerkin.vibroacoustics3d_exterior import solve_vibroacoustic_exterior_3d
    return solve_vibroacoustic_exterior_3d, dict(
        mesh=box_mesh(1, 1, 1, 1, 1, 1), frequency=20., mass_density=2700., youngs_modulus=70e9, poisson_ratio=.33,
        fluid_mass_density=1.2, speed_of_sound=343., prescribed_displacement={(0, 0): 0.0},
        body_force_density=(0., 0., 1.), traction={"x1": (1., 0., 0.)}, mass_proportional_damping_coefficient=1.,
        stiffness_proportional_damping_coefficient=1e-6, incident=None, fluid_loading=True, memory_limit=2.0 ** 30)


def _vibroacoustic_box():
    import numpy as np
    from galerkin.mesh3d import Mesh3D, box_mesh
    block = box_mesh(1, .1, .1, 4, 1, 1)
    regions = (block.nodes[block.tets, 0].mean(axis=1) > .5).astype(int)
    owner = {}
    for t, tet in enumerate(block.tets):
        for face in ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)):
            owner[tuple(sorted(tet[list(face)]))] = regions[t]
    tags = {}
    for tag, faces in block.tagged_faces.items():
        side = np.array([owner[tuple(sorted(f))] for f in faces])
        for index, name in enumerate(("solid", "fluid")):
            if np.any(side == index):
                tags[f"{tag}_{name}"] = faces[side == index]
    mesh = Mesh3D(block.nodes, block.tets, regions=regions, region_names=["solid", "fluid"], tagged_faces=tags)
    held = np.flatnonzero(block.nodes[:, 0] == 0.0)
    return mesh, dict(solid_region_names=["solid"], mass_density={"solid": 2700., "fluid": 1000.},
                      youngs_modulus=70e9, poisson_ratio=.33, speed_of_sound=1500.,
                      prescribed_displacement={(int(n), a): 0.0 for n in held for a in range(3)})


def _vibroacoustic_3d():
    from galerkin.vibroacoustics3d import solve_vibroacoustic_3d
    mesh, common = _vibroacoustic_box()
    return solve_vibroacoustic_3d, dict(mesh=mesh, frequency=300., **common, body_force_density=(1., 0., 0.),
                                        traction={"y0_solid": (0., 1., 0.)},
                                        mass_proportional_damping_coefficient=1.0,
                                        stiffness_proportional_damping_coefficient=1e-6,
                                        prescribed_acoustic_pressure={"x1_fluid": 1.0},
                                        outward_normal_velocity={"y0_fluid": 1e-3},
                                        specific_acoustic_impedance={"y1_fluid": 1.5e6})


def _vibroacoustic_modes_3d():
    from galerkin.vibroacoustics3d import solve_vibroacoustic_modes_3d
    mesh, common = _vibroacoustic_box()
    return solve_vibroacoustic_modes_3d, dict(mesh=mesh, **common, mode_count=2,
                                              prescribed_acoustic_pressure={"x1_fluid": 0.0})


def _snapshot():
    import numpy as np
    from galerkin.thermoelasticity import TemperatureSnapshot
    mesh = _square()
    return TemperatureSnapshot, dict(nodes=mesh.nodes, triangles=mesh.triangles, temperature=np.full(9, 310.0))


def _freeze():
    import numpy as np
    from galerkin.thermoelasticity import freeze_temperature
    return freeze_temperature, dict(mesh=_square(), temperature=np.full(9, 310.0))


def _thermoelasticity():
    import numpy as np
    from galerkin.thermoelasticity import freeze_temperature, solve_thermoelasticity
    mesh = _square()
    return solve_thermoelasticity, dict(_ELASTIC, mesh=mesh,
                                        temperature_snapshot=freeze_temperature(mesh, temperature=np.full(9, 310.0)),
                                        stress_free_temperature=300.0, linear_expansion_coefficient=2e-5,
                                        prescribed_displacement=_held(mesh), body_force_density=(0.0, -1e3),
                                        traction={"right": (1e5, 0.0)})


def _thermoelasticity3d():
    import numpy as np
    from galerkin import box_mesh
    from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    return solve_thermoelasticity_3d, dict(
        mesh=mesh, temperature=np.full(mesh.num_nodes, 310.0), stress_free_temperature=300.0,
        linear_expansion_coefficient=2e-5, youngs_modulus=3e9, poisson_ratio=0.25,
        prescribed_displacement=dict.fromkeys(np.ndindex(mesh.num_nodes, 3), 0.0),
        body_force_density=(0.0, 0.0, 0.0), traction={"x1": (0.0, 0.0, 0.0)},
    )


def _thermoelastic_operator3d():
    import numpy as np
    from galerkin import box_mesh
    from galerkin.thermoelasticity3d import ThermoelasticOperator3D
    mesh = box_mesh(1, 1, 1, 1, 1, 1)
    return ThermoelasticOperator3D, dict(
        mesh=mesh, youngs_modulus=3e9, poisson_ratio=0.25,
        prescribed_displacement=dict.fromkeys(np.ndindex(mesh.num_nodes, 3), 0.0),
        body_force_density=(0.0, 0.0, 0.0), traction={"x1": (0.0, 0.0, 0.0)},
    )


def _thermoelastic_operator3d_solve():
    import numpy as np
    build, kwargs = _thermoelastic_operator3d()
    mesh = kwargs["mesh"]
    return build(**kwargs).solve, dict(temperature=np.full(mesh.num_nodes, 310.0), stress_free_temperature=300.0,
                                       linear_expansion_coefficient=2e-5)


def _static_section_3d():
    solve, kwargs = _elasticity_3d()
    return solve(**kwargs).section_resultant, dict(position=[.5, 0., 0.], outward_normal=[1., 0., 0.],
                                                moment_origin=[.5, .5, .5])


def _section_convergence_3d():
    from galerkin import box_mesh
    from galerkin.section_convergence3d import check_section_mesh_convergence_3d
    solve, kwargs = _elasticity_3d()
    results = []
    for n in (1, 2):
        mesh = box_mesh(1., 1., 1., n, 1, 1)
        fixed = {(int(i), j): 0. for i in mesh.boundary["x0"] for j in range(3)}
        results.append(solve(**{**kwargs, "mesh": mesh, "prescribed_displacement": fixed}))
    return check_section_mesh_convergence_3d, dict(results=results, position=[.5, 0., 0.],
        outward_normal=[1., 0., 0.], moment_origin=[.5, .5, .5], force_tolerance=1., moment_tolerance=1.,
        relative_tolerance=.01)


def _transient_section_3d():
    solve, kwargs = _structural_transient_3d()
    return solve(**kwargs).section_resultant, dict(sample_index=1, position=[.5, 0., 0.],
                                                outward_normal=[1., 0., 0.], moment_origin=[.5, .5, .5])


def _bond_resultant_3d():
    from test_thermal_contact3d import CONTACT, two_slabs
    from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
    import numpy as np
    mesh = two_slabs(1)
    result = solve_thermoelasticity_3d(
        mesh, temperature=np.full(mesh.num_nodes, 300.), stress_free_temperature=300.,
        linear_expansion_coefficient=0., youngs_modulus=3e9, poisson_ratio=0.25,
        prescribed_displacement={(int(node), axis): 0. for node in mesh.boundary["left_x0"] for axis in range(3)},
        bonded_interfaces=[CONTACT],
    )
    return result.bond_resultant, dict(face_tag=CONTACT[0], position=[0., 0., 0.])


def _thermoelasticity_history_3d():
    from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d
    _, kwargs = _thermoelasticity3d()
    kwargs.update(time=[0.0], temperature=kwargs["temperature"][None, :])
    return solve_thermoelasticity_history_3d, kwargs


def _steady_thermoelasticity():
    from galerkin.thermal_mechanical import solve_steady_thermoelasticity
    mesh = _square()
    return solve_steady_thermoelasticity, dict(_ELASTIC, mesh=mesh, thermal_conductivity=2.0,
                                               prescribed_temperature={int(i): 310.0 for i in mesh.boundary["left"]},
                                               heat_source_density=5.0, linear_expansion_coefficient=2e-5,
                                               stress_free_temperature=300.0, prescribed_displacement=_held(mesh),
                                               body_force_density=(0.0, -1e3))


def _gap_coupled_thermoelasticity():
    from galerkin.thermal_mechanical import solve_gap_coupled_thermoelasticity
    _, kwargs = _steady_thermoelasticity()
    kwargs.update(gap_conductance={"right": (0.03, 1e-2, 300.0)}, relaxation_factor=1.0,
                  relative_tolerance=1e-10, iteration_limit=100)
    return solve_gap_coupled_thermoelasticity, kwargs


def _transient_thermoelasticity():
    from galerkin.transient_thermal_mechanical import solve_transient_thermoelasticity
    solve_transient_heat, kwargs = _transient_heat()
    heat = solve_transient_heat(**kwargs)
    return solve_transient_thermoelasticity, dict(_ELASTIC, mesh=kwargs["mesh"], heat=heat,
                                                  linear_expansion_coefficient=2e-5, stress_free_temperature=300.0,
                                                  prescribed_displacement=_held(kwargs["mesh"]),
                                                  body_force_density=(0.0, -1e3))


def _transient_thermoelastic_error():
    from galerkin.transient_thermal_mechanical import TransientThermoelasticError
    return TransientThermoelasticError, dict(stage="mechanics", time_index=1, time=0.5)


def _mesh_motion():
    import numpy as np
    from galerkin.shape import MeshMotion
    return MeshMotion, dict(design_velocity=np.zeros((9, 2)), t=0.0)


def _admissible_interval():
    import numpy as np
    from galerkin.shape import admissible_interval
    return admissible_interval, dict(mesh=_square(), design_velocity=np.zeros((9, 2)))


def _motion_step_record():
    import numpy as np
    from galerkin.shape import MotionStep
    mesh = _square()
    return MotionStep, dict(xp=np, t=0.0, design_velocity=np.zeros((9, 2)), moved=mesh)


def _coax_conductors():
    from galerkin.mesh import annulus_mesh
    mesh = annulus_mesh(1.0, 3.0, 2, 12)
    return mesh, mesh.boundary["inner"], mesh.boundary["outer"]


def _electrostatics():
    from galerkin.electrostatics import solve_electrostatics
    mesh, inner, outer = _coax_conductors()
    return solve_electrostatics, dict(mesh=mesh, relative_permittivity=2.2 + 0.044j,
                                      conductors={"inner": (inner, 1.0)}, ground=outer, free_charge_density=1e-6)


def _capacitance():
    from galerkin.electrostatics import capacitance_matrix
    mesh, inner, outer = _coax_conductors()
    return capacitance_matrix, dict(mesh=mesh, relative_permittivity=2.2, conductors={"inner": inner}, ground=outer)


def _magnetostatics():
    import numpy as np
    from galerkin.mesh import rectangle_mesh
    from galerkin.magnetostatics import solve_magnetostatics
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    return solve_magnetostatics, dict(mesh=mesh, relative_permeability=2.0, conductors={"wire": (np.arange(8), 1.0)},
                                      current_density=3.0, prescribed_magnetic_vector_potential={"left": 0.0},
                                      reference_magnetic_vector_potential=None)


def _inductance():
    import numpy as np
    from galerkin.mesh import rectangle_mesh
    from galerkin.magnetostatics import inductance_matrix
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    return inductance_matrix, dict(mesh=mesh, relative_permeability=2.0, conductors={"wire": np.arange(8)},
                                   prescribed_magnetic_vector_potential={"left": 0.0})


def _eddy_current_inputs():
    from galerkin.mesh import disk_mesh
    mesh = disk_mesh((1e-3, 3e-3), 2, 8, region_names=["wire", "air"])
    return dict(mesh=mesh, frequency=1e3, electrical_conductivity=5.8e7, relative_permeability=1.0,
                conductors={"wire": "wire"}, prescribed_magnetic_vector_potential={"outer": 0.0})


def _impedance_matrix():
    from galerkin.eddy_current import impedance_matrix
    return impedance_matrix, _eddy_current_inputs()


def _eddy_current():
    from galerkin.eddy_current import solve_eddy_current
    return solve_eddy_current, dict(_eddy_current_inputs(), current={"wire": 1.0},
                                    applied_magnetic_flux_density=(0.0, 0.1))


def _frohlich():
    from galerkin.magnetostatics import FrohlichBH
    return FrohlichBH, dict(initial_relative_permeability=1000.0, saturation_flux_density=1.6)


def _bh_curve():
    from galerkin.magnetostatics import BHCurve
    return BHCurve, dict(magnetic_flux_density=[0.0, 1.0, 2.0], magnetic_field=[0.0, 100.0, 5e5])


def _incremental_inductance():
    import numpy as np
    from galerkin.mesh import rectangle_mesh
    from galerkin.magnetostatics import FrohlichBH, incremental_inductance_matrix
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    mesh.regions, mesh.region_names = np.zeros(8, dtype=int), ["iron"]
    return incremental_inductance_matrix, dict(
        mesh=mesh, relative_permeability=1.0, conductors={"wire": (np.arange(8), 1.0)},
        magnetic_material={"iron": FrohlichBH(initial_relative_permeability=100.0, saturation_flux_density=1.6)},
        current_density=0.0, prescribed_magnetic_vector_potential={"left": 0.0}, iteration_limit=20)


def _magnetostatics_convergence_error():
    from galerkin.magnetostatics import MagnetostaticsConvergenceError
    return MagnetostaticsConvergenceError, dict(reason="iteration_limit spent", history=(),
                                                magnetic_vector_potential=[0.0, 1e-3])

def _stokes():
    import numpy as np
    from galerkin.mesh import Mesh
    from galerkin.stokes import solve_stokes
    xs = np.linspace(0.0, 1.0, 5)
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    nodes = np.stack([X.ravel(), Y.ravel()], axis=1)
    tris = []
    for i in range(4):
        for j in range(4):
            a, b, c, d = i * 5 + j, (i + 1) * 5 + j, i * 5 + j + 1, (i + 1) * 5 + j + 1
            tris += [[a, b, d], [a, d, c]] if (i + j) % 2 == 0 else [[a, b, c], [b, d, c]]
    bottom = np.array([[i * 5, (i + 1) * 5] for i in range(4)])
    top = np.array([[i * 5 + 4, (i + 1) * 5 + 4] for i in range(4)])
    mesh = Mesh(nodes, np.array(tris), {}, {"bottom": bottom, "top": top}, np.zeros(32, dtype=int), ["fluid"])
    return solve_stokes, dict(mesh=mesh, dynamic_viscosity=1e-3, prescribed_velocity={"bottom": (0.0, 0.0)},
                              traction={"top": (0.0, 0.0)}, body_force_density=(1.0, 0.0))


def _stokes_3d():
    from galerkin.mesh3d import box_mesh
    from galerkin.stokes3d import solve_stokes_3d
    mesh = box_mesh(2.0, 1.0, 0.5, 4, 2, 1)
    return solve_stokes_3d, dict(mesh=mesh, dynamic_viscosity=1e-3,
                                 prescribed_velocity={"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0)},
                                 traction={"x0": (1.0, 0.0, 0.0)}, body_force_density=(0.0, 0.0, 0.0))


def _mindlin_plate():
    from galerkin.mesh import rectangle_mesh
    from galerkin.mindlin_plate import solve_mindlin_plate
    return solve_mindlin_plate, dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), youngs_modulus=1e6, poisson_ratio=0.3,
                                     thickness=0.01, shear_correction_factor=5 / 6, gauge_pressure=1.0,
                                     force={4: 1.0}, supports={"left": "clamped"},
                                     prescribed={"right": (lambda p: 0.0 * p[:, 0], lambda p: 0.0 * p)})


_ORTHO = dict(thickness=0.05, youngs_modulus=(25e6, 1e6), poisson_ratio=0.25, shear_modulus=(5e5, 5e5, 2e5),
              linear_expansion_coefficient=(1e-6, 3e-6), rotation=0.0)


_ELASTIC3 = dict(youngs_modulus=(3e9, 2e9, 1e9), poisson_ratio=(0.2, 0.2, 0.2), shear_modulus=(1e9, 1e9, 1e9))


def _anisotropic(name, **kwargs):
    def make():
        from galerkin import anisotropic_material
        return getattr(anisotropic_material, name), dict(kwargs)
    return make


def _moisture(name, **change):
    def make():
        import numpy as np
        from galerkin import moisture3d
        from galerkin.mesh3d import box_mesh
        mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
        common = dict(mesh=mesh, saturated_moisture_concentration=4.0)
        if name == "solve_hygrothermal_elasticity_3d":
            held = {(i, k): 0.0 for i in range(8) for k in range(3)}
            common.update(relative_humidity=np.ones(8), hygroscopic_expansion_coefficient=2e-4,
                          stress_free_relative_humidity=0.0, temperature=np.full(8, 300.0),
                          stress_free_temperature=293.0, linear_expansion_coefficient=1e-5, youngs_modulus=1e9,
                          poisson_ratio=0.3, prescribed_displacement=held)
        else:
            common.update(diffusion_coefficient=1e-12, prescribed_relative_humidity={0: 1.0})
        return getattr(moisture3d, name), dict(common, **change)
    return make


def _laminated_plate():
    from galerkin.laminated_plate import OrthotropicPly, solve_laminated_plate
    from galerkin.mesh import rectangle_mesh
    layers = [OrthotropicPly(**_ORTHO), OrthotropicPly(**{**_ORTHO, "rotation": 1.5707963267948966})]
    sides = ("left", "right", "bottom", "top")
    return solve_laminated_plate, dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), layers=layers, shear_correction_factor=5 / 6,
                                       gauge_pressure=1.0, force={4: 1.0}, temperature_change=1.0,
                                       temperature_gradient=1.0, supports={s: "simply_supported" for s in sides},
                                       membrane_supports={s: "tangential" for s in sides})


def _shell():
    import numpy as np
    from galerkin.mesh import parametric_shell_mesh
    from galerkin.shell import solve_shell
    mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1),
                                 u_range=(0.0, 1.0), v_range=(0.0, 1.0), nx=2, ny=2)
    return solve_shell, dict(mesh=mesh, youngs_modulus=1e6, poisson_ratio=0.3, thickness=0.01,
                             shear_correction_factor=5 / 6, gauge_pressure=1.0, traction=(0.0, 0.0, -1.0),
                             force={4: (0.0, 0.0, 1.0)}, held={"left": "clamped"})


def _plate_modes():
    from galerkin.mesh import rectangle_mesh
    from galerkin.plate_shell_modes import solve_plate_modes
    return solve_plate_modes, dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), youngs_modulus=1e6, poisson_ratio=0.3,
                                   thickness=0.01, mass_density=1000.0, shear_correction_factor=5 / 6,
                                   supports={"left": "clamped"})


def _laminated_plate_modes():
    from galerkin.plate_shell_modes import solve_laminated_plate_modes
    _, kwargs = _laminated_plate()
    return solve_laminated_plate_modes, dict(mass_density=1000.0, **{k: kwargs[k] for k in (
        "mesh", "layers", "shear_correction_factor", "supports", "membrane_supports")})


def _shell_modes():
    from galerkin.plate_shell_modes import solve_shell_modes
    _, kwargs = _shell()
    return solve_shell_modes, dict(mass_density=1000.0, **{k: kwargs[k] for k in (
        "mesh", "youngs_modulus", "poisson_ratio", "thickness", "shear_correction_factor", "held")})


def _laminated_shell_modes():
    from galerkin.plate_shell_modes import solve_laminated_shell_modes
    _, kwargs = _laminated_shell()
    return solve_laminated_shell_modes, dict(mass_density=1000.0, **{k: kwargs[k] for k in (
        "mesh", "layers", "material_axis", "shear_correction_factor", "held")})


def _plate_buckling():
    from galerkin.plate_shell_buckling import solve_plate_buckling
    _, kwargs = _plate_modes()
    del kwargs["mass_density"]
    return solve_plate_buckling, dict(kwargs, membrane_force_per_width=(-1.0, 0.0, 0.0))


def _laminated_plate_buckling():
    from galerkin.plate_shell_buckling import solve_laminated_plate_buckling
    _, kwargs = _laminated_plate_modes()
    del kwargs["mass_density"]
    return solve_laminated_plate_buckling, dict(kwargs, membrane_force_per_width=(-1.0, 0.0, 0.0))


def _shell_loads(kwargs):
    del kwargs["mass_density"]
    return dict(kwargs, gauge_pressure=1.0, pressure_load="fixed_direction", traction=(0.0, 0.0, -1.0),
                force={4: (0.0, 0.0, 1.0)}, line_force_density={"right": (-1.0, 0.0, 0.0)})


def _shell_buckling():
    from galerkin.plate_shell_buckling import solve_shell_buckling
    return solve_shell_buckling, _shell_loads(_shell_modes()[1])


def _laminated_shell_buckling():
    from galerkin.plate_shell_buckling import solve_laminated_shell_buckling
    return solve_laminated_shell_buckling, _shell_loads(_laminated_shell_modes()[1])


def _frame_parts():
    from galerkin.frame3d import Member, rectangle_section
    sec = rectangle_section(width=0.1, height=0.2, poisson_ratio=0.3)
    members = [Member(0, 1, section=sec, youngs_modulus=200e9, shear_modulus=80e9, mass_density=7850.0,
                      linear_expansion_coefficient=1e-5, orientation=(0.0, 1.0, 0.0))]
    return [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], members, sec


def _frame_static():
    from galerkin.frame3d import solve_frame_3d
    nodes, members, _ = _frame_parts()
    return solve_frame_3d, dict(nodes=nodes, members=members, held={0: "clamped"}, prescribed={1: {"ux": 0.0}},
                                force={1: (0.0, 1.0, 0.0)}, moment={1: (0.0, 0.0, 1.0)},
                                line_force_density={0: (0.0, 1.0, 0.0)}, temperature_change={0: 1.0},
                                temperature_gradient={0: (1.0, 0.0)})


def _frame_nonlinear():
    from galerkin.frame3d import solve_frame_3d_nonlinear
    nodes, members, _ = _frame_parts()
    return solve_frame_3d_nonlinear, dict(nodes=nodes, members=members, held={0: "clamped"},
                                          force={1: (0.0, 1.0, 0.0)}, moment={1: (0.0, 0.0, 1.0)},
                                          load_factors=[1e-3], relative_tolerance=1e-10, iteration_limit=25)


def _frame_modes():
    from galerkin.frame3d import solve_frame_modes_3d
    nodes, members, _ = _frame_parts()
    return solve_frame_modes_3d, dict(nodes=nodes, members=members, held={0: "clamped"}, mode_count=1)


def _frame_buckling():
    from galerkin.frame3d import solve_frame_buckling_3d
    nodes, members, _ = _frame_parts()
    return solve_frame_buckling_3d, dict(nodes=nodes, members=members, held={0: "clamped"}, prescribed={1: {"uy": 0.0}},
                                         force={1: (-1.0, 0.0, 0.0)}, moment={1: (0.0, 0.0, 0.0)},
                                         line_force_density={0: (0.0, 0.0, 0.0)}, temperature_change={0: 0.0},
                                         temperature_gradient={0: (0.0, 0.0)}, mode_count=1)


def _frame_member():
    from galerkin.frame3d import Member
    _, _, sec = _frame_parts()
    return Member, dict(start=0, end=1, section=sec, youngs_modulus=200e9, shear_modulus=80e9, mass_density=7850.0,
                        linear_expansion_coefficient=1e-5, orientation=(0.0, 1.0, 0.0))


def _frame_plastic():
    from galerkin.frame3d import solve_frame_plastic_3d
    nodes, members, _ = _frame_parts()
    return solve_frame_plastic_3d, dict(nodes=nodes, members=members, held={0: "clamped"}, force={1: (0.0, 1.0, 0.0)},
                                        moment={1: (0.0, 0.0, 1.0)}, line_force_density={0: (0.0, 1.0, 0.0)},
                                        plastic_moment={0: (None, 1e4, 1e4)}, squash_load={0: 1e6})


def _frame_plastic_moments():
    from galerkin.frame3d import plastic_moments
    _, _, sec = _frame_parts()
    return plastic_moments, dict(section=sec, yield_stress=355e6)


def _frame_rectangle():
    from galerkin.frame3d import rectangle_section
    return rectangle_section, dict(width=0.1, height=0.2, poisson_ratio=0.3)


def _frame_circle():
    from galerkin.frame3d import circle_section
    return circle_section, dict(radius=0.1, poisson_ratio=0.3)


def _frame_tube():
    from galerkin.frame3d import tube_section
    return tube_section, dict(tube_outer_radius=0.1, tube_inner_radius=0.08, poisson_ratio=0.3)


def _frame_i():
    from galerkin.frame3d import i_section
    return i_section, dict(height=0.3, flange_width=0.15, flange_thickness=0.012, web_thickness=0.008,
                           poisson_ratio=0.3)


def _frame_general():
    from galerkin.frame3d import general_section
    return general_section, dict(cross_section_area=1e-3, second_moment_of_area=(1e-6, 2e-6), torsion_constant=1e-6,
                                 shear_correction_factor=(5 / 6, 5 / 6))


def _steady_heat_hex_3d():
    from galerkin.hexahedra import box_hex_mesh, solve_steady_heat_hex_3d
    return solve_steady_heat_hex_3d, dict(mesh=box_hex_mesh([0, 1], [0, 1], [0, 1]), thermal_conductivity=2.0,
                                          prescribed_temperature={0: 300.0}, heat_source_density=5.0,
                                          inward_heat_flux={"x1": 3.0}, convection={"z1": (4.0, 310.0)})


def _cells_across():
    from galerkin.hexahedra import box_hex_mesh
    from galerkin.slender_solid3d import cells_across
    return cells_across, dict(mesh=box_hex_mesh([0.0, 1.0, 2.0], [0.0, 1.0], [0.0, 1.0]), prescribed_displacement={(0, 0): 0.0})


def _slender_solids():
    from galerkin.mesh3d import box_mesh
    from galerkin.slender_solid3d import slender_solids
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    return slender_solids, dict(mesh=mesh, prescribed_displacement={(int(n), 0): 0.0 for n in mesh.boundary["x0"]})


def _elasticity_hex_3d():
    from galerkin.hexahedra import box_hex_mesh, solve_elasticity_hex_3d
    mesh = box_hex_mesh([0, 1], [0, 1], [0, 1])
    return solve_elasticity_hex_3d, dict(mesh=mesh, youngs_modulus=2.0, poisson_ratio=0.3,
                                         prescribed_displacement={(int(n), c): 0.0 for n in mesh.boundary["z0"]
                                                                  for c in range(3)},
                                         body_force_density=(0.0, 0.0, 1.0), traction={"z1": (1.0, 0.0, 0.0)})


def _thermoelasticity_hex_3d():
    from galerkin.hexahedra import solve_thermoelasticity_hex_3d
    _, data = _elasticity_hex_3d()
    return solve_thermoelasticity_hex_3d, dict(temperature=[300.0] * 8, stress_free_temperature=290.0,
                                               linear_expansion_coefficient=1e-5, **data)


def _structural_modes_hex_3d():
    from galerkin.hexahedra import solve_structural_modes_hex_3d
    _, data = _elasticity_hex_3d()
    return solve_structural_modes_hex_3d, dict(mass_density=1.0, mode_count=2, **{
        k: data[k] for k in ("mesh", "youngs_modulus", "poisson_ratio", "prescribed_displacement")})


def _displacement_gradients_hex_3d():
    from galerkin.hexahedra import box_hex_mesh, displacement_gradients_hex_3d
    mesh = box_hex_mesh([0, 1], [0, 1], [0, 1])
    return displacement_gradients_hex_3d, dict(mesh=mesh, displacement=[[0.0, 0.0, 1e-3 * x] for x in mesh.nodes[:, 0]])


def _large_deflection_hex_3d():
    from galerkin.hexahedra import estimate_large_deflection_hex_3d
    _, data = _elasticity_hex_3d()
    mesh = data["mesh"]
    return estimate_large_deflection_hex_3d, dict(displacement=[[1e-3 * z, 0.0, 0.0] for z in mesh.nodes[:, 2]], **{
        k: data[k] for k in ("mesh", "youngs_modulus", "poisson_ratio", "prescribed_displacement")})


def _laminated_shell():
    import numpy as np
    from galerkin.laminated_plate import OrthotropicPly
    from galerkin.mesh import parametric_shell_mesh
    from galerkin.shell import solve_laminated_shell
    mesh = parametric_shell_mesh(lambda p: np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1),
                                 u_range=(0.0, 1.0), v_range=(0.0, 1.0), nx=2, ny=2)
    return solve_laminated_shell, dict(mesh=mesh, layers=[OrthotropicPly(**_ORTHO)], material_axis=(1.0, 0.0, 0.0),
                                       shear_correction_factor=5 / 6, gauge_pressure=1.0, traction=(0.0, 0.0, -1.0),
                                       force={4: (0.0, 0.0, 1.0)}, temperature_change=1.0, temperature_gradient=1.0,
                                       held={"left": "clamped"})


def _planar_shell_mesh():
    from galerkin.mesh import rectangle_mesh
    from galerkin.shell import planar_shell_mesh
    return planar_shell_mesh, dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), offset=(0.0, 0.0, 1.0))


def _laminate_stiffness():
    from galerkin.laminated_plate import OrthotropicPly, laminate_stiffness
    return laminate_stiffness, dict(layers=[OrthotropicPly(**_ORTHO)], shear_correction_factor=5 / 6)


def _orthotropic_ply():
    from galerkin.laminated_plate import OrthotropicPly
    return OrthotropicPly, dict(_ORTHO)


def _isotropic_ply():
    from galerkin.laminated_plate import IsotropicPly
    return IsotropicPly, dict(thickness=0.1, youngs_modulus=1e6, poisson_ratio=0.3, linear_expansion_coefficient=1e-5)


def _ply_strength():
    from galerkin.laminate_failure import PlyStrength
    return PlyStrength, dict(longitudinal_tensile_strength=1.5e9, longitudinal_compressive_strength=1.2e9,
                             transverse_tensile_strength=4e7, transverse_compressive_strength=2e8,
                             in_plane_shear_strength=7e7, transverse_shear_strength=8e7, tsai_wu_interaction=-0.5,
                             shear_inclination_tension=0.3, shear_inclination_compression=0.25)


def _laminate_ply_stresses():
    from galerkin.laminate_failure import laminate_ply_stresses
    from galerkin.laminated_plate import OrthotropicPly
    return laminate_ply_stresses, dict(layers=[OrthotropicPly(**_ORTHO)], membrane_force_per_width=[1.0, 0.0, 0.0],
                                       moment_per_width=[1.0, 0.0, 0.0], temperature_change=1.0,
                                       temperature_gradient=1.0)


def _progressive_failure():
    from galerkin.laminate_failure import PlyStrength, progressive_failure
    return progressive_failure, dict(_laminate_ply_stresses()[1], strengths=PlyStrength(**_ply_strength()[1]),
                                     criterion="maximum_stress", matrix_stiffness_retention=0.3,
                                     fiber_stiffness_retention=1e-3)


def _progressive_shell():
    from galerkin.laminate_failure import PlyStrength, solve_progressive_shell
    return solve_progressive_shell, dict(_laminated_shell()[1], strengths=PlyStrength(**_ply_strength()[1]),
                                         criterion="maximum_stress", matrix_stiffness_retention=0.3,
                                         fiber_stiffness_retention=1e-3, load_factor_window=0.1, step_limit=1)


def _ply_fracture_energy():
    from galerkin.laminate_crack_band import PlyFractureEnergy
    return PlyFractureEnergy, {f"{name}_fracture_energy": 1e13 for name in (
        "fiber_tension", "fiber_compression", "matrix_tension", "matrix_compression", "shear")}


def _crack_band_shell():
    from galerkin.laminate_crack_band import PlyFractureEnergy, solve_crack_band_shell
    from galerkin.laminate_failure import PlyStrength
    return solve_crack_band_shell, dict(_laminated_shell()[1], strengths=PlyStrength(**_ply_strength()[1]),
                                        fracture_energies=PlyFractureEnergy(**_ply_fracture_energy()[1]), tooth_count=5,
                                        load_factor_window=0.0, end_load_ratio=0.5, step_limit=1)


def _shell_path():
    from galerkin.shell_path import solve_laminated_shell_path
    return solve_laminated_shell_path, dict(_laminated_shell()[1], pressure_load="fixed_direction", first_load_factor_step=0.1, largest_step=0.01,
                                            stop_load_factor=1.0, step_limit=1)


def _imperfect_mesh():
    import numpy as np
    from galerkin.shell_path import imperfect_mesh
    return imperfect_mesh, dict(mesh=_laminated_shell()[1]["mesh"], displacement=np.ones((400, 3)), imperfection_amplitude=1e-3)


def _recover_ply_stresses():
    from galerkin.laminate_failure import recover_ply_stresses
    solve, kwargs = _laminated_plate()
    return recover_ply_stresses, dict(result=solve(**kwargs), layers=kwargs["layers"], temperature_change=1.0,
                                      temperature_gradient=1.0)


def _magnetic_force():
    import numpy as np
    from galerkin.mesh import disk_mesh
    from galerkin.magnetostatics import magnetic_force, solve_magnetostatics
    mesh = disk_mesh([1e-3, 4e-3], [2, 4], 16, ["magnet", "air"])
    result = solve_magnetostatics(mesh, relative_permeability={"air": 1.0},
                                  permanent_magnet={"magnet": (np.array([1.0, 0.0]), 1.05)},
                                  prescribed_magnetic_vector_potential={"outer": 0.0})
    return magnetic_force, dict(result=result, body="magnet", thickness=1e-3, moment_origin=[0.0, 0.0])


def _magnetic_force_method():
    _, kwargs = _magnetic_force()
    return kwargs.pop("result").magnetic_force, kwargs


def _axisymmetric_magnetic_force_method():
    from galerkin.magnetostatics import solve_magnetostatics
    from magnetostatics_meshes import half_disk
    mesh = half_disk([1e-3, 4e-3], [2, 4], 16, ["magnet", "air"])
    result = solve_magnetostatics(mesh, relative_permeability={"air": 1.0},
                                  permanent_magnet={"magnet": ((0.0, 1.0), 1.05)}, coordinate_system="axisymmetric",
                                  prescribed_magnetic_vector_potential={"outer": 0.0})
    return result.magnetic_force, dict(body="magnet", thickness=1e-3, moment_origin=[0.0, 0.0])


def _mhd_duct():
    from galerkin.mhd_duct import rectangular_duct_mesh, solve_mhd_duct
    return solve_mhd_duct, dict(
        mesh=rectangular_duct_mesh(width=0.02, height=0.02, hartmann_number=2.0, field_axis="y"),
        dynamic_viscosity=1e-3, electrical_conductivity=1e6, magnetic_flux_density=(0.0, 0.006), pressure_gradient=1.0,
        mass_density=500.0, wall_sheet_conductance={"top": 100.0}, prescribed_electric_potential={"left": 0.0})


def _mhd_duct_mesh():
    from galerkin.mhd_duct import rectangular_duct_mesh
    return rectangular_duct_mesh, dict(width=0.02, height=0.02, hartmann_number=2.0, field_axis="y")


def _mhd_flow():
    from galerkin.mesh import rectangle_mesh
    from galerkin.mhd import solve_mhd_flow
    return solve_mhd_flow, dict(
        mesh=rectangle_mesh(1.0, 1.0, 2, 2), mass_density=1.0, dynamic_viscosity=1.0, electrical_conductivity=1.0,
        magnetic_flux_density=(0.0, 0.0, 1.0), prescribed_velocity={"bottom": (0.0, 0.0)}, traction={"top": (1.0, 0.0)},
        body_force_density=(1.0, 0.0), prescribed_electric_potential={"left": 0.0},
        wall_sheet_conductance={"right": 1.0})


def _mhd_flow_3d():
    from galerkin.mesh3d import box_mesh
    from galerkin.mhd3d import solve_mhd_flow_3d
    return solve_mhd_flow_3d, dict(
        mesh=box_mesh(1.0, 1.0, 1.0, 1, 1, 1), mass_density=1.0, dynamic_viscosity=1.0, electrical_conductivity=1.0,
        magnetic_flux_density=(0.0, 0.0, 0.1), prescribed_velocity={"z0": (0.0, 0.0, 0.0)},
        traction={"z1": (1.0, 0.0, 0.0)}, body_force_density=(1.0, 0.0, 0.0), prescribed_electric_potential={"x0": 0.0},
        wall_sheet_conductance={"x1": 1.0})


def _duct_heat():
    from galerkin.duct_heat import solve_duct_heat
    solve, arguments = _mhd_duct()
    return solve_duct_heat, dict(
        flow=solve(**arguments), thermal_conductivity=40.0, volumetric_heat_capacity=2e6,
        inward_heat_flux={"top": 1e3}, axially_uniform_heat={"bottom": 10.0}, heat_source_density=1e3)


def _duct_heat_entry():
    from galerkin.duct_heat import solve_duct_heat_entry
    _solve, arguments = _duct_heat()
    del arguments["axially_uniform_heat"]
    return solve_duct_heat_entry, dict(arguments, positions=[0.1, 0.2], inlet_temperature=600.0,
                                       axially_uniform_heat={"bottom": 10.0}, prescribed_temperature={})


def _buoyant_mhd_duct():
    from galerkin.duct_buoyancy import solve_buoyant_mhd_duct
    _solve, arguments = _mhd_duct()
    arguments = {name: value for name, value in arguments.items() if name != "pressure_gradient"}
    return solve_buoyant_mhd_duct, dict(
        arguments, volumetric_flow_rate=1e-4, mass_density=500.0, isobaric_expansion_coefficient=2e-4,
        axial_gravitational_acceleration=-9.81, thermal_conductivity=40.0, volumetric_heat_capacity=2e6,
        inward_heat_flux={"top": 1e3}, axially_uniform_heat={"bottom": 10.0}, heat_source_density=1e3)


def _mhd_pressure_drop():
    solve, arguments = _mhd_duct()
    return solve(**arguments).pressure_drop, dict(length=2.0)


def _navier_stokes():
    from galerkin.navier_stokes import solve_navier_stokes
    solve, arguments = _stokes()
    return solve_navier_stokes, dict(arguments, mass_density=1e-6, initial_velocity=None)   # Stokes-like: converges


def _fsi_benchmark_mesh():
    from fsi_cases import benchmark_meshes
    return benchmark_meshes(1)[0]


def _st_venant_kirchhoff():
    import numpy as np
    from galerkin.fsi import solve_st_venant_kirchhoff_2d
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(1.0, 0.1, 4, 1)
    n = len(mesh.nodes) + len(np.unique(np.sort(np.concatenate([mesh.triangles[:, [0, 1]], mesh.triangles[:, [1, 2]],
                                                               mesh.triangles[:, [2, 0]]]), axis=1), axis=0))
    return solve_st_venant_kirchhoff_2d, dict(
        mesh=mesh, youngs_modulus=1e6, poisson_ratio=0.3, prescribed_displacement={"left": (0.0, 0.0)},
        body_force_density=(0.0, -10.0), force_per_depth=np.zeros((n, 2)), initial_displacement=np.zeros((n, 2)))


def _fsi_steady():
    from galerkin.fsi import solve_fsi_steady_2d
    from fsi_cases import flow_conditions
    return solve_fsi_steady_2d, dict(
        mesh=_fsi_benchmark_mesh(), mass_density=1000.0, dynamic_viscosity=1.0, prescribed_velocity=flow_conditions(0.2),
        youngs_modulus=1.4e6, poisson_ratio=0.4, prescribed_displacement={"cylinder": (0.0, 0.0)},
        relative_tolerance=1e-6)


def _st_venant_kirchhoff_dynamic():
    import numpy as np
    from galerkin.fsi import solve_st_venant_kirchhoff_dynamic_2d
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(1.0, 0.1, 4, 1)
    n = len(mesh.nodes) + len(np.unique(np.sort(np.concatenate([mesh.triangles[:, [0, 1]], mesh.triangles[:, [1, 2]],
                                                               mesh.triangles[:, [2, 0]]]), axis=1), axis=0))
    return solve_st_venant_kirchhoff_dynamic_2d, dict(
        mesh=mesh, youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1000.0, time=np.array([0.0, 0.01, 0.02]),
        prescribed_displacement={"left": (0.0, 0.0)}, body_force_density=(0.0, -10.0), force_per_depth=np.zeros((n, 2)),
        initial_displacement=np.zeros((n, 2)), initial_velocity=np.zeros((n, 2)), spectral_radius=0.8)


def _fsi_transient():
    import numpy as np
    from galerkin import _p2_geometry as p2
    from galerkin.fsi import region_submesh, solve_transient_fsi_2d
    import fsi_transient_cases as c
    mesh = c.plate_cavity()
    fluid, solid = region_submesh(mesh, "fluid")[0], region_submesh(mesh, "solid")[0]
    nf, ns = p2.space(fluid).size, p2.space(solid).size
    return solve_transient_fsi_2d, dict(
        mesh=mesh, mass_density=c.RHO_F, dynamic_viscosity=c.MU_F,
        prescribed_velocity={"left": (0.0, 0.0), "bottom": (0.0, 0.0), "top": (0.0, 0.0)}, youngs_modulus=c.E_S,
        poisson_ratio=c.NU_S, solid_mass_density=c.RHO_S, prescribed_displacement={"clamp": (0.0, 0.0)},
        time=np.array([0.0, 0.01]), body_force_density=(0.0, 0.0), initial_velocity=np.zeros((nf, 2)),
        initial_displacement=np.zeros((ns, 2)), initial_solid_velocity=np.zeros((ns, 2)), relative_tolerance=1e-6,
        iteration_limit=100, spectral_radius=0.8)


def _solid_first_period(transient, call):
    """The arguments of a transient case that its solid's first period without fluid takes."""
    _, kwargs = transient()
    names = ("mesh", "youngs_modulus", "poisson_ratio", "solid_mass_density", "prescribed_displacement")
    return call, {name: kwargs[name] for name in names}


def _solid_first_period_2d():
    from galerkin.fsi import solid_first_period_2d
    return _solid_first_period(_fsi_transient, solid_first_period_2d)


def _solid_first_period_3d():
    from galerkin.fsi3d_transient import solid_first_period_3d
    return _solid_first_period(_fsi3d_transient, solid_first_period_3d)


def _fluid_boundary_force_history():
    import numpy as np
    from galerkin.fsi import fluid_boundary_force_history, region_submesh
    from galerkin.transient_navier_stokes import solve_transient_navier_stokes
    from fsi_cases import flow_conditions
    fluid, _map = region_submesh(_fsi_benchmark_mesh(), "fluid")
    inflow = flow_conditions(0.2)["inflow"]
    bc = dict(flow_conditions(0.2), inflow=lambda x, y, t: inflow(x, y), interface=(0.0, 0.0))
    flow = solve_transient_navier_stokes(fluid, mass_density=1000.0, dynamic_viscosity=1.0, time=np.array([0.0, 0.1]),
                                         initial_velocity=lambda x, y: np.zeros(np.shape(x) + (2,)),
                                         prescribed_velocity=bc)
    return fluid_boundary_force_history, dict(result=flow, tags=("cylinder", "interface"), mass_density=1000.0,
                                              dynamic_viscosity=1.0)


def _fluid_boundary_force():
    from galerkin.fsi import fluid_boundary_force, region_submesh
    from galerkin.navier_stokes import solve_navier_stokes
    from fsi_cases import flow_conditions
    fluid, _map = region_submesh(_fsi_benchmark_mesh(), "fluid")
    bc = dict(flow_conditions(0.2), interface=(0.0, 0.0))
    flow = solve_navier_stokes(fluid, mass_density=1000.0, dynamic_viscosity=1.0, prescribed_velocity=bc)
    return fluid_boundary_force, dict(result=flow, tags=("cylinder", "interface"), mass_density=1000.0,
                                      dynamic_viscosity=1.0)


def _fsi3d_steady():
    from galerkin.fsi3d import solve_fsi_steady_3d
    from fsi3d_cases import small_channel, small_channel_conditions
    return solve_fsi_steady_3d, dict(
        mesh=small_channel(), mass_density=1000.0, dynamic_viscosity=1.0,
        prescribed_velocity=small_channel_conditions(), youngs_modulus=1.4e6, poisson_ratio=0.4,
        prescribed_displacement={"wall": (0.0, 0.0, 0.0)}, traction={"outflow": (0.0, 0.0, 0.0)},
        relative_tolerance=1e-6)


def _fsi3d_transient():
    import numpy as np
    import fsi3d_transient_cases as c
    from galerkin.fsi3d_transient import solve_transient_fsi_3d
    mesh = c.plug_column(1)
    ns = c.solid_quadratic(mesh).num_nodes
    from galerkin.fsi3d import region_submesh_3d
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    nf = QuadraticMesh3D(region_submesh_3d(mesh, "fluid")[0]).num_nodes
    return solve_transient_fsi_3d, dict(
        mesh=mesh, mass_density=c.RHO_F, dynamic_viscosity=c.MU_F, prescribed_velocity=c.PLUG_FLOW,
        youngs_modulus=c.YOUNGS, poisson_ratio=c.NU, solid_mass_density=c.RHO_S,
        prescribed_displacement=c.PLUG_SUPPORTS, time=np.array([0.0, 0.004]), traction={"outlet": (0.0, 0.0, 0.0)},
        initial_velocity=np.zeros((nf, 3)), initial_displacement=np.zeros((ns, 3)),
        initial_solid_velocity=np.zeros((ns, 3)), relative_tolerance=1e-6, iteration_limit=100, spectral_radius=0.8)


def _st_venant_kirchhoff_dynamic_3d():
    import numpy as np
    import fsi3d_transient_cases as c
    from galerkin.fsi3d_transient import solve_st_venant_kirchhoff_dynamic_3d
    q, clamp = c.cantilever()
    return solve_st_venant_kirchhoff_dynamic_3d, dict(
        mesh=q, youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1.0, time=np.array([0.0, 0.01]),
        prescribed_displacement=clamp, initial_displacement=np.zeros((q.num_nodes, 3)),
        initial_velocity=np.zeros((q.num_nodes, 3)), force=np.zeros((q.num_nodes, 3)), spectral_radius=0.8)


def _fluid_boundary_force_3d():
    from galerkin.fsi3d import fluid_boundary_force_3d, region_submesh_3d
    from galerkin.navier_stokes3d import solve_navier_stokes_3d
    from fsi3d_cases import small_channel, small_channel_conditions
    fluid, _map = region_submesh_3d(small_channel(), "fluid")
    flow = solve_navier_stokes_3d(fluid, mass_density=1000.0, dynamic_viscosity=1.0,
                                  prescribed_velocity=dict(small_channel_conditions(), interface=(0.0, 0.0, 0.0)))
    return fluid_boundary_force_3d, dict(result=flow, tags="interface", mass_density=1000.0, dynamic_viscosity=1.0)


def _rans_spalart_allmaras():
    from galerkin.rans import solve_rans_spalart_allmaras_2d
    from stokes_cases import box_mesh
    return solve_rans_spalart_allmaras_2d, dict(
        mesh=box_mesh(1.0, 0.5, 4, 2), mass_density=1.0, dynamic_viscosity=0.1, wall_tags=("bottom",),
        prescribed_velocity={"top": (1.0, 0.0)}, prescribed_spalart_allmaras_working_variable={"top": 0.03},
        initial_velocity=(1.0, 0.0), initial_spalart_allmaras_working_variable=0.03, body_force_density=(0.0, 0.0),
        spalart_allmaras_source=0.0, characteristic_velocity=1.0)


def _rans_k_omega_sst():
    from galerkin.rans_sst import solve_rans_k_omega_sst_2d
    from stokes_cases import box_mesh
    return solve_rans_k_omega_sst_2d, dict(
        mesh=box_mesh(1.0, 0.5, 4, 2), mass_density=1.0, dynamic_viscosity=0.1, wall_tags=("bottom",),
        prescribed_velocity={"top": (1.0, 0.0)}, prescribed_turbulent_kinetic_energy={"top": 0.01},
        prescribed_specific_dissipation_rate={"top": 1.0}, initial_velocity=(1.0, 0.0),
        initial_turbulent_kinetic_energy=0.01, initial_specific_dissipation_rate=1.0, body_force_density=(0.0, 0.0),
        characteristic_velocity=1.0)


def _sutherland_law():
    from galerkin.property_laws import SutherlandLaw
    return SutherlandLaw, dict(reference_value=1.716e-5, reference_temperature=273.15, sutherland_temperature=110.4,
                               temperature_range=(200.0, 1000.0))


def _sutherland_law_method(name):
    target, kwargs = _sutherland_law()
    return getattr(target(**kwargs), name), dict(temperature=300.0)


def _temperature_law_method(name):
    import numpy as np
    from galerkin.property_laws import TemperatureLaw
    return getattr(TemperatureLaw(lambda T: 1.0 + 0.0 * T, (200.0, 1000.0)), name), dict(temperature=np.array([300.0]))


def _buoyant_flow():
    import numpy as np
    from galerkin.buoyant_flow import solve_buoyant_flow
    from galerkin.mesh import Mesh, rectangle_mesh
    m = rectangle_mesh(1.0, 1.0, 4, 4)
    mesh = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, np.zeros(len(m.triangles), dtype=int), ["fluid"])
    return solve_buoyant_flow, dict(mesh=mesh, fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=1.0,
                                    thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                                    isobaric_expansion_coefficient=1e-3, reference_temperature=300.0,
                                    gravitational_acceleration=(0.0, -9.81), prescribed_velocity={"bottom": (0.0, 0.0)},
                                    traction={"top": (0.0, 0.0)}, prescribed_temperature={"left": 300.0},
                                    inward_heat_flux={"right": 1.0}, convection={"top": (1.0, 290.0)},
                                    heat_source_density=1.0, body_force_density=(0.0, 0.0))


def _low_mach_buoyant_flow():
    import buoyant_flow_cases
    from galerkin.low_mach_buoyant_flow import solve_low_mach_buoyant_flow
    mesh = buoyant_flow_cases.square(4, width=0.01, height=0.01)    # an enclosed part, corners split
    return solve_low_mach_buoyant_flow, dict(
        mesh=mesh, fluid_regions="fluid", dynamic_viscosity=1.8e-5, thermal_conductivity=0.026,
        specific_heat_capacity=1004.5, specific_gas_constant=287.0, reference_temperature=300.0,
        gravitational_acceleration=(0.0, -9.81), fill_absolute_pressure=101325.0, fill_temperature=300.0,
        prescribed_velocity={t: (0.0, 0.0) for t in ("left", "right", "bottom", "top")},
        prescribed_temperature={"left": 310.0}, inward_heat_flux={"right": 1.0}, convection={"top": (1.0, 290.0)},
        heat_source_density=1.0, body_force_density=(0.0, 0.0))


def _transient_buoyant_flow():
    import numpy as np
    from galerkin.transient_buoyant_flow import solve_transient_buoyant_flow
    from galerkin.mesh import Mesh, rectangle_mesh
    m = rectangle_mesh(1.0, 1.0, 4, 4)
    mesh = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, np.zeros(len(m.triangles), dtype=int), ["fluid"])
    return solve_transient_buoyant_flow, dict(
        mesh=mesh, fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=1.0, thermal_conductivity=1.0,
        volumetric_heat_capacity=1.0, isobaric_expansion_coefficient=1e-3, reference_temperature=300.0,
        gravitational_acceleration=(0.0, -9.81), time=np.array([0.0, 0.1]), initial_temperature=300.0,
        prescribed_velocity={"bottom": (0.0, 0.0)}, traction={"top": (0.0, 0.0)}, prescribed_temperature={"left": 300.0},
        inward_heat_flux={"right": 1.0}, convection={"top": (1.0, 290.0)}, heat_source_density=1.0,
        body_force_density=(0.0, 0.0), initial_velocity=np.zeros((81, 2)), newton_tolerance=1e-10)


def _transient_buoyant_flow_error():
    from galerkin.transient_buoyant_flow import TransientBuoyantFlowConvergenceError
    return TransientBuoyantFlowConvergenceError, dict(message="no convergence", time_index=1, time=0.5, history=())


def _buoyant_flow_3d():
    from galerkin.buoyant_flow3d import solve_buoyant_flow_3d
    from galerkin.mesh3d import Mesh3D, box_mesh
    m = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    mesh = Mesh3D(m.nodes, m.tets, regions=[0] * m.num_tets, region_names=["fluid"], tagged_faces=m.tagged_faces)
    return solve_buoyant_flow_3d, dict(mesh=mesh, fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=1.0,
                                       thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                                       isobaric_expansion_coefficient=1e-3, reference_temperature=300.0,
                                       gravitational_acceleration=(0.0, 0.0, -9.81),
                                       prescribed_velocity={"z0": (0.0, 0.0, 0.0)}, traction={"z1": (0.0, 0.0, 0.0)},
                                       prescribed_temperature={"x0": 300.0}, inward_heat_flux={"x1": 1.0},
                                       convection={"y0": (1.0, 290.0)}, heat_source_density=1.0,
                                       body_force_density=(0.0, 0.0, 0.0))


def _conjugate_heat():
    from galerkin.conjugate_heat import solve_conjugate_heat
    from galerkin.mesh import rectangle_mesh
    return solve_conjugate_heat, dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), thermal_conductivity=1.0,
                                      volumetric_heat_capacity=1.0, prescribed_velocity=(1.0, 0.0),
                                      prescribed_temperature={"left": 300.0}, heat_source_density=1.0,
                                      inward_heat_flux={"top": 1.0}, convection={"bottom": (1.0, 290.0)})



def _turbulent_heat():
    from types import SimpleNamespace

    import numpy as np

    import galerkin._electrostatics_p2 as p2
    from galerkin.mesh import rectangle_mesh
    from galerkin.turbulent_heat import solve_turbulent_heat_2d
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    space = p2.space(mesh)
    flow = SimpleNamespace(mesh=mesh, edges=space.edges, velocity=np.tile([1.0, 0.0], (space.size, 1)),
                           eddy_viscosity=np.zeros(space.size))
    return solve_turbulent_heat_2d, dict(mesh=mesh, flow=flow, thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                                         specific_heat_capacity=1.0, dynamic_viscosity=0.71,
                                         turbulent_prandtl_number=0.85, prescribed_temperature={"left": 300.0},
                                         heat_source_density=1.0, inward_heat_flux={"top": 1.0},
                                         convection={"bottom": (1.0, 290.0)})


def _transient_conjugate_heat():
    from galerkin.mesh import rectangle_mesh
    from galerkin.transient_conjugate_heat import solve_transient_conjugate_heat
    return solve_transient_conjugate_heat, dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), thermal_conductivity=1.0,
                                                volumetric_heat_capacity=1e3, prescribed_velocity=(1.0, 0.0),
                                                prescribed_temperature={"left": 300.0}, time=[0.0, 1.0],
                                                initial_temperature=300.0, heat_source_density=1.0,
                                                inward_heat_flux={"top": 1.0}, convection={"bottom": (1.0, 290.0)},
                                                relative_tolerance=1e-6, temperature_tolerance=1e-6)


def _darcy():
    from galerkin.mesh import rectangle_mesh
    from galerkin.porous_flow import solve_darcy
    return solve_darcy, dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), permeability=1e-12, dynamic_viscosity=1e-3,
                             prescribed_pore_pressure={"left": 1.0}, inward_volumetric_flux={"top": 1e-9},
                             fluid_source_density=1e-10, fluid_mass_density=1000.0,
                             gravitational_acceleration=(0.0, -9.81))


def _radiative_transfer():
    from galerkin.mesh import rectangle_mesh
    from galerkin.participating_radiation import solve_radiative_transfer
    return solve_radiative_transfer, dict(
        mesh=rectangle_mesh(1.0, 1.0, 2, 2), absorption_coefficient=3.0, scattering_coefficient=0.5,
        temperature=400.0, wall_radiation={k: (0.8, 300.0) for k in ("left", "right", "bottom", "top")}, method="p1")


def _conduction_radiation():
    from galerkin.mesh import rectangle_mesh
    from galerkin.participating_radiation import solve_conduction_radiation
    return solve_conduction_radiation, dict(
        mesh=rectangle_mesh(1.0, 1.0, 2, 2), thermal_conductivity=1.0, absorption_coefficient=3.0,
        scattering_coefficient=0.5, prescribed_temperature={"left": 300.0}, heat_source_density=1.0,
        inward_heat_flux={"top": 1.0}, convection={"bottom": (1.0, 290.0)},
        wall_radiation={k: 0.8 for k in ("left", "right", "bottom", "top")}, method="p1")


def _richards_soils():
    from galerkin.richards import ExponentialGardner, VanGenuchtenMualem
    vg = dict(residual_water_content=0.1, saturated_water_content=0.4, van_genuchten_alpha=2.0, van_genuchten_exponent=2.0,
              saturated_hydraulic_conductivity=1e-5, pore_connectivity=0.5)
    gardner = dict(residual_water_content=0.1, saturated_water_content=0.4, gardner_alpha=1.0,
                   saturated_hydraulic_conductivity=1e-5)
    return VanGenuchtenMualem, vg, ExponentialGardner, gardner


def _richards():
    from galerkin.mesh import rectangle_mesh
    from galerkin.richards import solve_richards
    vg, kw, _, _ = _richards_soils()
    return solve_richards, dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), soil=vg(**kw), gravity_direction=(0.0, -1.0),
                                time=[0.0, 1.0], initial_pressure_head=-1.0, prescribed_pressure_head={"bottom": -1.0},
                                inward_volumetric_flux={"top": 1e-7}, specific_storage=1e-4, head_tolerance=1e-8,
                                residual_tolerance=1e-10, iteration_limit=100)


def _richards_solute():
    from galerkin.mesh import rectangle_mesh
    from galerkin.richards_solute import Solute, solve_richards_solute
    vg, kw, _, _ = _richards_soils()
    return solve_richards_solute, dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), solutes=(Solute(name="u"),),
                                       initial_concentration={"u": 1.0},
                                       inflow_concentration={"top": {"u": 1.0}, "bottom": {"u": 1.0}},
                                       prescribed_concentration={"left": {"u": 1.0}}, bulk_mass_density=1500.0,
                                       maximum_courant_number=1.0, soil=vg(**kw), gravity_direction=(0.0, -1.0),
                                       time=[0.0, 1.0], initial_pressure_head=-1.0,
                                       prescribed_pressure_head={"bottom": -1.0}, inward_volumetric_flux={"top": 1e-7})


def _solute_record():
    from galerkin.richards_solute import Solute
    return Solute, dict(name="u", diffusion_coefficient=2e-9, longitudinal_dispersivity=0.02,
                        transverse_dispersivity=0.002, distribution_coefficient=1e-4,
                        liquid_first_order_rate_constant=1e-5, sorbed_first_order_rate_constant=1e-5)


def _steady_richards():
    from galerkin.mesh import rectangle_mesh
    from galerkin.richards import solve_steady_richards
    vg, kw, _, _ = _richards_soils()
    return solve_steady_richards, dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), soil=vg(**kw),
                                       gravity_direction=(0.0, -1.0), prescribed_pressure_head={"bottom": -1.0},
                                       inward_volumetric_flux={"top": 1e-7}, initial_pressure_head=-1.0,
                                       head_tolerance=1e-8, residual_tolerance=1e-10, iteration_limit=100)


def _atmospheric_boundary():
    from galerkin.richards import AtmosphericBoundary
    return AtmosphericBoundary, dict(potential_inward_volumetric_flux=1e-7, critical_pressure_head=-150.0,
                                     ponding_pressure_head=0.0)


def _richards_soil(which, method=None):
    def case():
        vg, vkw, gardner, gkw = _richards_soils()
        cls, kw = (vg, vkw) if which == "vg" else (gardner, gkw)
        if method is None:
            return cls, kw
        return getattr(cls(**kw), method), dict(pressure_head=-0.5)
    return case


def _richards_3d():
    from galerkin.mesh3d import box_mesh
    from galerkin.richards3d import solve_richards_3d
    vg, kw, _, _ = _richards_soils()
    return solve_richards_3d, dict(mesh=box_mesh(1.0, 1.0, 1.0, 1, 1, 2), soil=vg(**kw), gravity_direction=(0.0, 0.0, -1.0),
                                   time=[0.0, 1.0], initial_pressure_head=-1.0, prescribed_pressure_head={"z0": -1.0},
                                   inward_volumetric_flux={"z1": 1e-7}, specific_storage=1e-4, head_tolerance=1e-8,
                                   residual_tolerance=1e-10, iteration_limit=100)


def _steady_richards_3d():
    from galerkin.mesh3d import box_mesh
    from galerkin.richards3d import solve_steady_richards_3d
    vg, kw, _, _ = _richards_soils()
    return solve_steady_richards_3d, dict(mesh=box_mesh(1.0, 1.0, 1.0, 1, 1, 2), soil=vg(**kw),
                                          gravity_direction=(0.0, 0.0, -1.0), prescribed_pressure_head={"z0": -1.0},
                                          inward_volumetric_flux={"z1": 1e-7}, initial_pressure_head=-1.0,
                                          head_tolerance=1e-8, residual_tolerance=1e-10, iteration_limit=100)


def _transient_darcy():
    from galerkin.porous_flow import solve_transient_darcy
    solve, arguments = _darcy()
    return solve_transient_darcy, dict(arguments, storage_coefficient=1e-9, time=[0.0, 1.0], initial_pore_pressure=0.0)


def _poroelasticity():
    from galerkin.mesh import rectangle_mesh
    from galerkin.poroelasticity import solve_poroelasticity
    return solve_poroelasticity, dict(
        mesh=rectangle_mesh(1.0, 1.0, 2, 2), youngs_modulus=1e7, poisson_ratio=0.25, biot_coefficient=1.0,
        storage_coefficient=1e-9, permeability=1e-12, dynamic_viscosity=1e-3, time=[0.0, 1.0],
        prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0}, prescribed_pore_pressure={"top": 0.0},
        traction={"top": (0.0, -1e3)}, inward_volumetric_flux={"left": 0.0}, body_force_density=(0.0, -1.0),
        fluid_source_density=0.0, fluid_mass_density=1000.0, gravitational_acceleration=(0.0, -9.81),
        initial_displacement=None, initial_pore_pressure=0.0)


def _navier_stokes_3d():
    from galerkin.navier_stokes3d import solve_navier_stokes_3d
    solve, arguments = _stokes_3d()
    return solve_navier_stokes_3d, dict(arguments, mass_density=1e-6, initial_velocity=None)   # Stokes-like


def _transient_navier_stokes_3d():
    import numpy as np
    from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d
    solve, arguments = _stokes_3d()
    return solve_transient_navier_stokes_3d, dict(arguments, mass_density=1e-6, time=np.array([0.0, 0.1, 0.2]),
                                                  initial_velocity=lambda x: np.zeros((len(x), 3)))


def _conjugate_heat_3d():
    from galerkin.conjugate_heat3d import solve_conjugate_heat_3d
    from galerkin.mesh3d import box_mesh
    return solve_conjugate_heat_3d, dict(mesh=box_mesh(1.0, 1.0, 1.0, 1, 1, 1), thermal_conductivity=1.0,
                                         volumetric_heat_capacity=1.0, prescribed_velocity=(1.0, 0.0, 0.0),
                                         prescribed_temperature={"x0": 300.0}, heat_source_density=1.0,
                                         inward_heat_flux={"z1": 1.0}, convection={"z0": (1.0, 290.0)})


def _piezoelectric():
    import numpy as np
    from galerkin.mesh import Mesh
    from galerkin.piezoelectric import solve_piezoelectric
    nodes = np.array([[0.0, 0.0], [1e-3, 0.0], [1e-3, 1e-3], [0.0, 1e-3]])
    edges = {"bottom": np.array([[0, 1]]), "top": np.array([[2, 3]])}
    mesh = Mesh(nodes, np.array([[0, 1, 2], [0, 2, 3]]), {}, edges, np.zeros(2, dtype=int), ["piezo"])
    c = np.diag([139e9, 139e9, 115e9, 25.6e9, 25.6e9, 30.6e9])
    e = np.zeros((3, 6))
    e[2, 2] = 15.1
    return solve_piezoelectric, dict(mesh=mesh, elasticity_tensor=c, piezoelectric_stress_coefficient=e,
                                     relative_permittivity=600.0, electrodes={"ground": ("bottom", 0.0)},
                                     prescribed_displacement={"bottom": (0.0, 0.0)},
                                     prescribed_electric_potential={"top": 1.0}, traction={"top": (0.0, 1.0)},
                                     surface_charge_density=None, body_force_density=(0.0, 0.0),
                                     free_charge_density=0.0)
def _piezoelectric_3d():
    import numpy as np
    from galerkin.mesh3d import box_mesh
    from galerkin.piezoelectric3d import solve_piezoelectric_3d
    mesh = box_mesh(1e-3, 1e-3, 1e-3, 1, 1, 1)
    c = np.diag([139e9, 139e9, 115e9, 25.6e9, 25.6e9, 30.6e9])
    e = np.zeros((3, 6))
    e[2, 2] = 15.1
    return solve_piezoelectric_3d, dict(mesh=mesh, elasticity_tensor=c, piezoelectric_stress_coefficient=e,
                                        relative_permittivity=600.0, electrodes={"ground": ("z0", 0.0)},
                                        prescribed_displacement={"z0": (0.0, 0.0, 0.0)},
                                        prescribed_electric_potential={"z1": 1.0}, traction={"z1": (0.0, 0.0, 1.0)},
                                        surface_charge_density=None, body_force_density=(0.0, 0.0, 0.0),
                                        free_charge_density=0.0, element_order=1)


def _piezoelectric_modes_3d():
    from galerkin.piezoelectric3d import solve_piezoelectric_modes_3d
    _, kwargs = _piezoelectric_3d()
    for key in ("prescribed_electric_potential", "traction", "surface_charge_density", "body_force_density",
                "free_charge_density"):
        kwargs.pop(key)
    kwargs.update(mass_density=7500.0, mode_count=1)
    return solve_piezoelectric_modes_3d, kwargs


def _piezoelectric_harmonic_3d():
    from galerkin.piezoelectric3d import solve_piezoelectric_harmonic_3d
    _, kwargs = _piezoelectric_3d()
    kwargs.update(mass_density=7500.0, frequency=[1e3])
    return solve_piezoelectric_harmonic_3d, kwargs


def _axisymmetric_eddy_inputs():
    import numpy as np
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(1e-3, 1e-3, 4, 4)
    mesh.regions = np.zeros(mesh.num_triangles, dtype=int)
    mesh.region_names = ["coil"]
    return dict(mesh=mesh, frequency=1e3, electrical_conductivity={"coil": 0.0}, relative_permeability=1.0,
                coils={"coil": ("coil", 10)}, prescribed_magnetic_vector_potential={"right": 0.0})


def _coil_impedance():
    from galerkin.eddy_current_axisymmetric import coil_impedance_matrix
    return coil_impedance_matrix, _axisymmetric_eddy_inputs()


def _axisymmetric_eddy():
    from galerkin.eddy_current_axisymmetric import solve_axisymmetric_eddy_current
    return solve_axisymmetric_eddy_current, dict(_axisymmetric_eddy_inputs(), current={"coil": 1.0},
                                                 current_density=2.0, applied_magnetic_flux_density=(0.0, 0.1))


def _transient_eddy():
    import numpy as np
    from galerkin.mesh import rectangle_mesh
    from galerkin.transient_eddy_current import solve_transient_eddy_current
    mesh = rectangle_mesh(1e-3, 1e-3, 4, 4)
    return solve_transient_eddy_current, dict(
        mesh=mesh, time=np.linspace(0.0, 1e-4, 3), electrical_conductivity=5.8e7,
        conductors={"m": np.arange(mesh.num_triangles)}, current={"m": 1.0}, relative_permeability=1.0,
        prescribed_magnetic_vector_potential={"left": 0.0, "right": 0.0})


def _transient_axisymmetric_eddy():
    import numpy as np
    from galerkin.transient_eddy_current import solve_transient_axisymmetric_eddy_current
    inputs = _axisymmetric_eddy_inputs()
    inputs.pop("frequency")
    return solve_transient_axisymmetric_eddy_current, dict(inputs, time=np.linspace(0.0, 1e-4, 3),
                                                           current={"coil": 1.0})


def _circuit_element(name, **quantity):
    def case():
        from galerkin import circuit_eddy_current
        return getattr(circuit_eddy_current, name), dict(name="x", positive="a", negative="0", **quantity)
    return case


def _circuit(branch):
    from galerkin.circuit_eddy_current import Circuit, FieldBranch, Resistor, VoltageSource
    return Circuit([VoltageSource("v", "a", "0", electric_potential=1.0), Resistor("r", "a", "b", resistance=1.0),
                    FieldBranch(branch, "b", "0")])


def _circuit_eddy():
    from galerkin.circuit_eddy_current import solve_circuit_eddy_current
    inputs = _transient_eddy()[1]
    inputs.pop("current")
    return solve_circuit_eddy_current, dict(inputs, length=1.0, circuit=_circuit("m"))


def _circuit_axisymmetric_eddy():
    from galerkin.circuit_eddy_current import solve_circuit_axisymmetric_eddy_current
    inputs = _transient_axisymmetric_eddy()[1]
    inputs.pop("current")
    return solve_circuit_axisymmetric_eddy_current, dict(inputs, circuit=_circuit("coil"))


def _machine_inputs():
    from galerkin.mesh import disk_mesh, layered_annulus_mesh
    rotor = disk_mesh([0.02, 0.025], [2, 1], 16, ["iron", "rotor_gap"])
    stator = layered_annulus_mesh(0.025, [0.026, 0.04], [1, 2], 16, ["stator_gap", "yoke"])
    return dict(rotor_mesh=rotor, stator_mesh=stator, relative_permeability={"iron": 1000.0, "rotor_gap": 1.0,
                "stator_gap": 1.0, "yoke": 1000.0}, length=0.05, integration_annulus_radii=(0.025, 0.026),
                permanent_magnet=None, prescribed_magnetic_vector_potential={"outer": 0.0})


def _rotating_machine():
    import numpy as np
    from galerkin.rotating_machine import solve_rotating_machine
    return solve_rotating_machine, dict(_machine_inputs(), time=np.linspace(0.0, 1e-3, 3),
                                        rotor_angle=np.arange(3)*2*np.pi/16)


def _circuit_rotating_machine():
    from galerkin.circuit_eddy_current import Circuit, FieldBranch, Resistor
    from galerkin.circuit_rotating_machine import solve_circuit_rotating_machine
    inputs = dict(_rotating_machine()[1], windings={"m": {"yoke": 1.0}})
    return solve_circuit_rotating_machine, dict(inputs, circuit=Circuit([Resistor("r", "a", "0", resistance=1.0),
                                                                         FieldBranch("m", "a", "0")]))


def _rotating_machine_static():
    from galerkin.rotating_machine import solve_rotating_machine_static
    return solve_rotating_machine_static, dict(_machine_inputs(), rotor_angle=[0.0])
def _particles():
    from galerkin.mesh3d import box_mesh
    return dict(mesh=box_mesh(1.0, 1.0, 1.0, 2, 2, 2), position=[[0.3, 0.4, 0.5]], initial_velocity=(0.1, 0.0, 0.0),
                time=[0.0, 0.1], electric_field=(0.0, 0.0, 1.0), particle_charge=1.0)


def _charged_particles():
    from galerkin.particle_tracing import trace_charged_particles_3d
    return trace_charged_particles_3d, dict(_particles(), particle_mass=1.0, magnetic_flux_density=(0.0, 0.0, 1.0))


def _drag_particles():
    from galerkin.particle_tracing import trace_drag_particles_3d
    return trace_drag_particles_3d, dict(_particles(), particle_diameter=0.01, particle_density=1e3,
                                         advection_velocity=(0.0, 0.0, 0.0),
                                         dynamic_viscosity=1.0, mass_density=1.0,
                                         gravitational_acceleration=(0.0, 0.0, -1.0))


def _particle_field():
    from galerkin.particle_tracing import ParticleField
    return ParticleField, dict(values=[[[0.0, 0.0, 1.0]], [[0.0, 0.0, 2.0]]], location="element", time=[0.0, 1.0])


def _rays():
    from galerkin.mesh3d import box_mesh
    from galerkin.ray_tracing import trace_rays_3d
    return trace_rays_3d, dict(mesh=box_mesh(1.0, 1.0, 1.0, 2, 2, 2), position=[[0.3, 0.4, 0.5]],
                               ray_direction=(1.0, 0.0, 0.0), refractive_index=1.5, step_length=0.1,
                               maximum_path_length=0.5)


def _level_set_mesh():
    from galerkin.mesh import rectangle_mesh
    return rectangle_mesh(1.0, 1.0, 24, 24)


def _advect_level_set():
    import numpy as np
    from galerkin.level_set import advect_level_set
    return advect_level_set, dict(mesh=_level_set_mesh(), time=np.linspace(0.0, 0.01, 2),
                                  advection_velocity=lambda x, y, t: np.stack([0*x + 1.0, 0*y], axis=-1),
                                  initial_level_set=lambda x, y: np.hypot(x - 0.5, y - 0.5) - 0.25)


def _redistance_level_set():
    from galerkin.level_set import redistance_level_set
    return redistance_level_set, dict(mesh=_level_set_mesh(),
                                      level_set=lambda x, y: (x - 0.5)**2 + (y - 0.5)**2 - 0.0625)


def _two_phase_flow():
    import numpy as np
    from galerkin.level_set import solve_two_phase_flow
    walls = {tag: (0.0, 0.0) for tag in ("left", "right", "bottom", "top")}
    return solve_two_phase_flow, dict(mesh=_level_set_mesh(), time=np.linspace(0.0, 0.001, 2),
                                      initial_level_set=lambda x, y: np.hypot(x - 0.5, y - 0.5) - 0.25,
                                      mass_density=(1.0, 1.0), dynamic_viscosity=(0.1, 0.1), surface_tension=1.0,
                                      prescribed_velocity=walls)


def _st_species():
    from galerkin.species_transport import DilutedSpecies
    return DilutedSpecies, dict(name="A", diffusion_coefficient=1e-9)


def _st_arrhenius():
    from galerkin.species_transport import ArrheniusRateConstant
    return ArrheniusRateConstant, dict(pre_exponential_factor=2.0, activation_energy=1e4, temperature_exponent=0.0)


def _st_reaction():
    from galerkin.species_transport import MassActionReaction
    return MassActionReaction, dict(stoichiometry={"A": -1}, forward_rate_constant=1.0, reaction_enthalpy=-1e4)


def _st_transfer():
    from galerkin.species_transport import MassTransfer
    return MassTransfer, dict(mass_transfer_coefficient=1e-3, bulk_concentration=1.0)


def _st_kwargs():
    from galerkin.mesh import rectangle_mesh
    from galerkin.species_transport import DilutedSpecies, MassActionReaction, MassTransfer
    return dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), species=[DilutedSpecies(name="A", diffusion_coefficient=1.0)],
                reactions=[MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=1.0)],
                advection_velocity=(0.1, 0.0), temperature=300.0, prescribed_concentration={"left": {"A": 1.0}},
                inward_species_flux={"top": {"A": 0.1}},
                mass_transfer={"right": {"A": MassTransfer(mass_transfer_coefficient=0.1, bulk_concentration=0.5)}},
                species_source_density={"A": 0.2})


def _st_solve():
    from galerkin.species_transport import solve_species_transport
    return solve_species_transport, dict(_st_kwargs(), initial_concentration={"A": 0.0}, time=[0.0, 0.1],
                                         relative_tolerance=1e-4, concentration_tolerance=1e-10)


def _st3_solve():
    from galerkin.mesh3d import box_mesh
    from galerkin.species_transport import DilutedSpecies, MassActionReaction, MassTransfer
    from galerkin.species_transport3d import solve_species_transport_3d
    return solve_species_transport_3d, dict(
        mesh=box_mesh(1.0, 1.0, 1.0, 2, 1, 1), species=[DilutedSpecies(name="A", diffusion_coefficient=1.0)],
        reactions=[MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=1.0)],
        advection_velocity=(0.1, 0.0, 0.0), temperature=300.0, prescribed_concentration={"x0": {"A": 1.0}},
        inward_species_flux={"z1": {"A": 0.1}},
        mass_transfer={"x1": {"A": MassTransfer(mass_transfer_coefficient=0.1, bulk_concentration=0.5)}},
        species_source_density={"A": 0.2}, initial_concentration={"A": 0.0}, time=[0.0, 0.1],
        relative_tolerance=1e-4, concentration_tolerance=1e-10)


def _st_residual():
    from galerkin.species_transport import species_transport_residual
    kw = _st_kwargs()
    return species_transport_residual, dict(kw, concentration={"A": [0.5] * kw["mesh"].nodes.shape[0]})


def _li_electrode():
    from galerkin.lithium_ion import Electrode
    return Electrode, dict(thickness=80e-6, particle_radius=6e-6, porosity=0.33, active_material_volume_fraction=0.57,
                           bruggeman_exponent=1.7, electrical_conductivity=150.0, maximum_concentration=30000.0,
                           diffusion_coefficient=2e-14, intercalation_rate_constant=2e-6,
                           initial_electrode_stoichiometry=0.8, open_circuit_potential=lambda x: 0.2 - 0.1 * x)


def _li_separator():
    from galerkin.lithium_ion import Separator
    return Separator, dict(thickness=20e-6, porosity=0.45, bruggeman_exponent=1.6)


def _li_electrolyte():
    from galerkin.lithium_ion import Electrolyte
    return Electrolyte, dict(initial_concentration=1200.0, transference_number=0.3, diffusion_coefficient=2.5e-10,
                             electrical_conductivity=1.2, thermodynamic_factor=1.0)


def _li_cell_parts():
    from galerkin.lithium_ion import Electrode, Electrolyte, Separator
    e, kw = _li_electrode()
    neg = Electrode(**kw)
    pos = Electrode(**{**kw, "open_circuit_potential": lambda x: 4.0 - 0.6 * x, "initial_electrode_stoichiometry": 0.4})
    return dict(negative_electrode=neg, separator=Separator(**_li_separator()[1]), positive_electrode=pos,
                electrolyte=Electrolyte(**_li_electrolyte()[1]))


def _li_cell():
    from galerkin.lithium_ion import Cell
    return Cell, dict(**_li_cell_parts(), temperature=298.15)


def _li_discharge():
    from galerkin.lithium_ion import Cell, solve_constant_current_discharge
    cls, kw = _li_cell()
    return solve_constant_current_discharge, dict(cell=Cell(**kw), current_density=1.0, time=[0.0, 1.0],
                                                  elements=(2, 1, 2), radial_elements=2, lower_voltage_cut_off=2.0)


def _ec_species():
    from galerkin.electrochemistry import Species
    return Species, dict(name="M", charge_number=2, diffusion_coefficient=1e-9)


def _ec_reaction():
    from galerkin.electrochemistry import ElectrodeReaction
    return ElectrodeReaction, dict(electrode_potential=-0.01, exchange_current_density=1.0,
                                   anodic_transfer_coefficient=0.5, cathodic_transfer_coefficient=0.5,
                                   equilibrium_potential=0.0, electrons=2, stoichiometry={"M": 1.0},
                                   cathodic_orders={"M": 1.0}, reference_concentration={"M": 100.0})


def _ec_bulk():
    from galerkin.electrochemistry import ElectrolyteBulk
    return ElectrolyteBulk, dict(concentration={"M": 100.0, "X": 200.0}, electric_potential=0.0)


def _ec_porous_strip():
    from galerkin.mesh import layered_rectangle_mesh
    return layered_rectangle_mesh([1e-3], 1e-4, 4, 1, region_names=["electrode"])


def _ec_porous():
    from galerkin.electrochemistry import ElectrodeReaction, PorousElectrode
    return PorousElectrode, dict(specific_interfacial_area=1e5, electrical_conductivity=10.0, porosity=0.4,
                                 effective_transport_factor=0.25,
                                 reaction=ElectrodeReaction(exchange_current_density=1.0, kinetics="linear"))


def _ec_medium():
    from galerkin.electrochemistry import PorousMedium
    return PorousMedium, dict(porosity=0.4, effective_transport_factor=0.25)


def _ec_secondary():
    import numpy as np
    from galerkin.electrochemistry import ElectrodeReaction, solve_secondary_current_distribution
    cls, kw = _ec_porous()
    return solve_secondary_current_distribution, dict(
        mesh=_ec_porous_strip(), electrical_conductivity=1.0, temperature=298.15,
        prescribed_electric_potential={"right": 0.0},
        electrodes={"left": ElectrodeReaction(electrode_potential=0.01, exchange_current_density=1.0)},
        porous_regions={"electrode": cls(**kw)}, prescribed_electrode_potential={"right": 0.0},
        inward_current_density={"bottom": 1.0}, current_source_density={"electrode": lambda p: np.zeros(len(p))})


def _ec_tertiary():
    import numpy as np
    from galerkin.electrochemistry import (ElectrodeReaction, ElectrolyteBulk, Species,
                                           solve_tertiary_current_distribution)
    rx = ElectrodeReaction(electrode_potential=-0.01, exchange_current_density=1.0, electrons=2,
                           stoichiometry={"M": 1.0}, cathodic_orders={"M": 1.0}, reference_concentration={"M": 100.0})
    cls, kw = _ec_porous()
    return solve_tertiary_current_distribution, dict(
        mesh=_ec_porous_strip(), species=[Species(name="M", charge_number=2, diffusion_coefficient=1e-9)],
        temperature=298.15, porous_regions={"electrode": cls(**kw)}, prescribed_electrode_potential={"right": 0.0},
        inward_current_density={"bottom": 0.0}, current_source_density={"electrolyte": lambda p: np.zeros(len(p))},
        advection_velocity=lambda p: np.zeros((len(p), 2)), outflow_boundaries=("right",),
        bulk={"right": ElectrolyteBulk(concentration={"M": 100.0}, electric_potential=0.0)}, electrodes={"left": rx},
        transport="supporting-electrolyte", electrical_conductivity=1.0, prescribed_concentration={"top": {"M": 100.0}},
        prescribed_electric_potential={"top": 0.0}, inward_species_flux={"bottom": {"M": 0.0}},
        species_source_density={"M": lambda p: np.zeros(len(p))}, initial_concentration={"M": 100.0},
        time=np.array([0.0, 1.0]))


def _film_mesh():
    from galerkin.mesh import rectangle_mesh
    return rectangle_mesh(1.0, 1.0, 2, 2)


def _film_liquid():
    from galerkin.thin_film import solve_liquid_film
    return solve_liquid_film, dict(
        mesh=_film_mesh(), gap=1e-3, dynamic_viscosity=1e-3, prescribed_pressure={"left": 1.0, "right": 0.0},
        wall_velocity={"lower": (1.0, 0.0)}, cavitation="reynolds", cavitation_pressure=0.0, film_gap_rate=0.0, mass_density=1.0)


def _film_supply():
    from galerkin.thin_film import solve_transient_liquid_film
    return solve_transient_liquid_film, dict(
        mesh=_film_mesh(), gap=lambda p, t: 0.0 * p[:, 0] + 1e-3, dynamic_viscosity=1e-3, time=[0.0, 1.0],
        prescribed_pressure={"left": 1.0, "right": 0.0}, cavitation_pressure=0.0, wall_velocity={"lower": (1.0, 0.0)},
        initial_film_fraction=1.0, prescribed_film_fraction={"left": 1.0}, mass_density=1.0)


def _film_gas():
    from galerkin.thin_film import solve_gas_film
    return solve_gas_film, dict(
        mesh=_film_mesh(), gap=1e-3, dynamic_viscosity=1e-3, absolute_pressure=1e5, prescribed_pressure={"left": 1e5},
        wall_velocity={"lower": (1.0, 0.0)}, slip_model="first-order", mean_free_path=1e-5, accommodation_coefficient=0.9, mass_density=1.0)


def _film_squeeze():
    from galerkin.thin_film import solve_squeeze_film
    return solve_squeeze_film, dict(
        mesh=_film_mesh(), gap=1e-3, dynamic_viscosity=1e-3, absolute_pressure=1e5, displacement=1e-6, frequency=1.0,
        vented_tags=("left",), slip_model="first-order", mean_free_path=1e-5, accommodation_coefficient=0.9, mass_density=1.0)


def _line_contact():
    from galerkin.elastohydrodynamic import solve_line_contact
    return solve_line_contact, dict(
        reduced_radius=0.01, force_per_depth=1e4, wall_velocity=(1.0, 1.0), dynamic_viscosity=0.04, youngs_modulus=(2e11, 2e11),
        poisson_ratio=(0.3, 0.3), inlet_length=0.005, node_count=100)


def _point_contact():
    from galerkin.elastohydrodynamic import solve_point_contact
    return solve_point_contact, dict(
        reduced_radius=(0.01, 0.01), force=10.0, wall_velocity=(1.0, 1.0), dynamic_viscosity=0.04, youngs_modulus=(2e11, 2e11),
        poisson_ratio=(0.3, 0.3), inlet_length=0.001, node_count=33)


def _thermal_line_contact():
    from galerkin.elastohydrodynamic import BodyHeat, OilHeat, solve_thermal_line_contact
    return solve_thermal_line_contact, dict(_line_contact()[1], inlet_length=0.01, oil_heat=OilHeat(**_oil_heat()[1]),
                                            body_heat=(BodyHeat(**_body_heat()[1]),) * 2, layer_count=8)


def _oil_heat():
    from galerkin.elastohydrodynamic import OilHeat
    return OilHeat, dict(temperature=313.0, temperature_viscosity_coefficient=0.04, mass_density=870.0, thermal_conductivity=0.13,
                         specific_heat_capacity=2000.0, isobaric_expansion_coefficient=6.5e-4)


def _body_heat():
    from galerkin.elastohydrodynamic import BodyHeat
    return BodyHeat, dict(thermal_conductivity=47.0, mass_density=7850.0, specific_heat_capacity=450.0)


def _barus_viscosity():
    from galerkin.elastohydrodynamic import BarusViscosity
    return BarusViscosity, dict(dynamic_viscosity=0.04, pressure_viscosity_coefficient=2e-8)


def _roelands_viscosity():
    from galerkin.elastohydrodynamic import RoelandsViscosity
    return RoelandsViscosity, dict(dynamic_viscosity=0.04, pressure_viscosity_coefficient=2e-8)


def _film_resultant():
    import numpy as np
    from galerkin.thin_film import film_resultant
    return film_resultant, dict(mesh=_film_mesh(), pressure=np.ones(9), direction=np.ones(9))


def _drift_diffusion():
    from galerkin.mesh import layered_rectangle_mesh
    from galerkin.semiconductor import solve_drift_diffusion
    mesh = layered_rectangle_mesh([1e-6, 2e-6], 1e-7, [8, 8], 1, region_names=["p", "n"])
    return solve_drift_diffusion, dict(mesh=mesh, relative_permittivity=11.7, temperature=300.0,
                                       intrinsic_carrier_concentration=1e16, electron_mobility=0.14,
                                       hole_mobility=0.045, donor_concentration={"p": 0.0, "n": 1e22},
                                       acceptor_concentration={"p": 1e22, "n": 0.0}, electron_lifetime=1e-7,
                                       hole_lifetime=1e-7, electron_auger_coefficient=1e-43,
                                       hole_auger_coefficient=1e-43, ohmic_contacts={"left": 0.1, "right": 0.0},
                                       bias_step=0.05)
def _ideal_gas():
    from galerkin.compressible_flow import IdealGas
    return IdealGas, dict(heat_capacity_ratio=1.4, specific_gas_constant=287.05)


def _supersonic_inflow():
    from galerkin.compressible_flow import SupersonicInflow
    return SupersonicInflow, dict(mass_density=1.2, prescribed_velocity=(700.0, 0.0), pressure=1e5)


def _subsonic_inflow():
    from galerkin.compressible_flow import SubsonicInflow
    return SubsonicInflow, dict(total_pressure=1.2e5, total_temperature=300.0, flow_direction=(1.0, 0.0))


def _subsonic_velocity_inflow():
    from galerkin.compressible_flow import SubsonicVelocityInflow
    return SubsonicVelocityInflow, dict(prescribed_velocity=(30.0, 0.0), prescribed_temperature=300.0)


def _subsonic_mass_flux_inflow():
    from galerkin.compressible_flow import SubsonicMassFluxInflow
    return SubsonicMassFluxInflow, dict(mass_flux=30.0, flow_direction=(1.0, 0.0), prescribed_temperature=300.0)


def _subsonic_outflow():
    from galerkin.compressible_flow import SubsonicOutflow
    return SubsonicOutflow, dict(pressure=1e5)


def _periodic():
    from galerkin.compressible_flow import Periodic
    return Periodic, dict(tags=("left", "right"), translation=(1.0, 0.0))


def _no_slip_wall():
    from galerkin.compressible_flow import NoSlipWall
    return NoSlipWall, dict(prescribed_velocity=(1.0, 0.0), prescribed_temperature=300.0)


def _constant_transport():
    from galerkin.compressible_flow import ConstantTransport
    return ConstantTransport, dict(dynamic_viscosity=1.8e-5, thermal_conductivity=0.026)


def _sutherland_transport():
    from galerkin.compressible_flow import SutherlandTransport
    return SutherlandTransport, dict(reference_dynamic_viscosity=1.716e-5, reference_temperature=273.0,
                                     sutherland_temperature=111.0, prandtl_number=0.72)


def _compressible_flow():
    from galerkin.compressible_flow import AIR, SlipWall, solve_compressible_flow_2d
    from galerkin.mesh import rectangle_mesh
    wall = SlipWall()
    return solve_compressible_flow_2d, dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), gas=AIR,
                                            initial_mass_density=1.2, initial_velocity=(0.0, 0.0),
                                            initial_pressure=1e5,
                                            boundary_conditions={t: wall for t in ("left", "right", "bottom", "top")},
                                            end_time=1e-6)


def _induction_heat():
    from galerkin.eddy_current_axisymmetric import solve_axisymmetric_eddy_current
    from galerkin.induction_heating import solve_steady_induction_heat
    inputs = _axisymmetric_eddy_inputs()
    eddy = solve_axisymmetric_eddy_current(current={"coil": 1.0}, **inputs)
    mesh = inputs["mesh"]
    right = {int(i): 300.0 for i in mesh.boundary["right"]}
    return solve_steady_induction_heat, dict(mesh=mesh, eddy_current_result=eddy, thermal_conductivity=5.0,
                                             prescribed_temperature=right, inward_heat_flux={"top": 2.0})


def _induction_heat_3d_inputs():
    import induction_heating3d_cases as cases
    from galerkin.eddy_current3d import solve_eddy_current_3d
    mesh, _, _ = cases.xe1_mesh(1.0, 0)
    kw = cases.xe1_eddy(mesh, 1.0, 1.0)
    return mesh, kw, solve_eddy_current_3d(mesh, **kw)


def _induction_loss_density_3d():
    from galerkin.induction_heating3d import induction_loss_density_3d
    _, kw, eddy = _induction_heat_3d_inputs()
    return induction_loss_density_3d, dict(eddy_current_result=eddy,
                                           electrical_conductivity=kw["electrical_conductivity"], current=[1.0])


def _induction_flux_density_3d():
    from galerkin.induction_heating3d import induction_flux_density_3d
    _, _, eddy = _induction_heat_3d_inputs()
    return induction_flux_density_3d, dict(eddy_current_result=eddy, current=[1.0])


def _induction_current_density_3d():
    from galerkin.induction_heating3d import induction_current_density_3d
    _, kw, eddy = _induction_heat_3d_inputs()
    return induction_current_density_3d, dict(eddy_current_result=eddy,
                                              electrical_conductivity=kw["electrical_conductivity"], current=[1.0])


def _induction_heat_3d():
    import induction_heating3d_cases as cases
    from galerkin.induction_heating3d import solve_steady_induction_heat_3d
    mesh, kw, eddy = _induction_heat_3d_inputs()
    return solve_steady_induction_heat_3d, dict(mesh=mesh, eddy_current_result=eddy,
                                                electrical_conductivity=kw["electrical_conductivity"], current=[1.0],
                                                inward_heat_flux={"z1": 2.0}, **cases.xe1_thermal(mesh))


def _induction_convergence_error():
    import numpy as np
    from galerkin.induction_heating3d import InductionConvergenceError
    return InductionConvergenceError, dict(reason="did not converge", history=(), temperature=np.full(4, 300.0))


def _temperature_induction_heat_3d():
    import induction_heating3d_cases as cases
    from galerkin.induction_heating3d import solve_steady_temperature_induction_heat_3d
    mesh, kw, _ = _induction_heat_3d_inputs()
    return solve_steady_temperature_induction_heat_3d, dict(
        mesh=mesh, frequency=cases.xe1_frequency(1.0, 1.0),
        electrical_conductivity={"cylinder": cases.SIGMA, "gap": 0.0, "coil": 0.0, "outside": 0.0},
        stranded_coils=kw["stranded_coils"], current=[1.0], initial_temperature=300.0, temperature_tolerance=1e-6,
        relative_permeability=1.0, inward_heat_flux={"z1": 2.0}, **cases.xe1_thermal(mesh))


def _transient_navier_stokes():
    import numpy as np
    from galerkin import _electrostatics_p2 as p2
    from galerkin.transient_navier_stokes import solve_transient_navier_stokes
    _solve, arguments = _stokes()
    size = p2.space(arguments["mesh"]).size
    return solve_transient_navier_stokes, dict(arguments, mass_density=1e-6, time=np.array([0.0, 0.1, 0.2]),
                                               initial_velocity=np.zeros((size, 2)),
                                               mesh_displacement=np.zeros((3, len(arguments["mesh"].nodes), 2)))


def _waveguide_modes():
    from galerkin.mesh import rectangle_mesh
    from galerkin.waveguide import solve_waveguide_modes
    mesh = rectangle_mesh(2e-6, 1e-6, 8, 4)
    return solve_waveguide_modes, dict(mesh=mesh, relative_permittivity=2.25 + 0.01j, vacuum_wavelength=1.55e-6,
                                       target_effective_index=1.4, search_mode_count=2, relative_permeability=1.0)


def _stress_optic_strain(mesh):
    import numpy as np
    return np.tile([1e-4, -2e-4, 5e-5], (mesh.num_triangles, 1))


def _photoelastic_permittivity():
    from galerkin.mesh import rectangle_mesh
    from galerkin.stress_optic import photoelastic_permittivity
    mesh = rectangle_mesh(2e-6, 1e-6, 2, 2)
    return photoelastic_permittivity, dict(relative_permittivity=2.25, strain=_stress_optic_strain(mesh),
                                           photoelastic_p11=0.121, photoelastic_p12=0.270, strain_zz=1e-4)


def _stress_optic_modes():
    from galerkin.stress_optic import solve_stress_optic_modes
    _, kwargs = _waveguide_modes()
    return solve_stress_optic_modes, dict(kwargs, strain=_stress_optic_strain(kwargs["mesh"]), photoelastic_p11=0.121,
                                          photoelastic_p12=0.270, strain_zz=1e-4)


def _degenerate_branches():
    import jax
    jax.config.update("jax_enable_x64", True)
    import numpy as np
    from galerkin.mesh import rectangle_mesh
    from galerkin.shape import MeshMotion
    from galerkin.waveguide import degenerate_branch_derivatives
    mesh = rectangle_mesh(2e-6, 1e-6, 8, 4)
    motion = MeshMotion(design_velocity=np.zeros((mesh.num_nodes, 2)), t=jax.numpy.asarray(0.0))
    return degenerate_branch_derivatives, dict(mesh=mesh, relative_permittivity=2.25, vacuum_wavelength=1.55e-6,
                                               target_effective_index=1.4, search_mode_count=2,
                                               relative_permeability=1.0, motion=motion, relative_tolerance=1e-8)


def _modal_pml():
    from galerkin.waveguide import ModalPML
    return ModalPML, dict(pml_thickness={"left": 2e-7, "right": 2e-7}, pml_strength=3.0, pml_order=2)


def _bend():
    from galerkin.waveguide import Bend
    return Bend, dict(bend_radius=1e-5, bend_origin=0.0)


def _cavity_box():
    from galerkin.cavity import solve_cavity_box
    return solve_cavity_box, dict(box_size=(1.0, 0.8, 0.6), subdivision_count=(2, 2, 2), mode_count=1,
                                  target_frequency=2.2e8)


def _cavity():
    from galerkin.cavity import solve_cavity
    from galerkin.mesh3d import box_mesh
    return solve_cavity, dict(mesh=box_mesh(1.0, 0.8, 0.6, 2, 2, 2), mode_count=1, target_frequency=2.2e8)


def _material_region():
    from galerkin.material_cavity import CavityMaterialRegion
    return CavityMaterialRegion, dict(lower_corner_position=(0.0, 0.0, 0.0), upper_corner_position=(1.0, 0.8, 0.3),
                                      relative_permittivity=4.0 + 0.04j, relative_permeability=1.0)


def _material_cavity_box():
    from galerkin.material_cavity import solve_material_cavity_box
    region, kwargs = _material_region()
    return solve_material_cavity_box, dict(box_size=(1.0, 0.8, 0.6), subdivision_count=(2, 2, 2),
                                           regions=[region(**kwargs)], mode_count=1, target_frequency=1.5e8,
                                           electrical_conductivity={"z1": 1e6})


def _material_cavity():
    from galerkin.material_cavity import solve_material_cavity
    from galerkin.mesh3d import box_mesh
    return solve_material_cavity, dict(mesh=box_mesh(1.0, 0.8, 0.6, 2, 2, 2), relative_permittivity={"domain": 4.0},
                                       relative_permeability={"domain": 1.0 + 0.01j},
                                       electrical_conductivity={"z1": 1e6}, mode_count=1, target_frequency=0.8e8)


def _panel(name, polygons, **kwargs):
    """A valid call of a galerkin.panel_electrostatics solver on a small case of tests/galerkin/test_panel_electrostatics.py."""
    def case():
        from galerkin import panel_electrostatics
        return getattr(panel_electrostatics, name), dict(polygons=polygons, box_size=(0.008, 0.002), **kwargs)
    return case


_SQUARE = [[0.0038, 0.000975], [0.0042, 0.000975], [0.0042, 0.001025], [0.0038, 0.001025]]
_SECOND = [[0.0045, 0.000975], [0.0049, 0.000975], [0.0049, 0.001025], [0.0045, 0.001025]]
_THREE = [[[0.003425, 0.0006], [0.003775, 0.0006], [0.00375, 0.00065], [0.00345, 0.00065]],
          [[0.00425, 0.0011], [0.00465, 0.0011], [0.004675, 0.00116], [0.004225, 0.00116]],
          [[0.0039, 0.00155], [0.0041, 0.00155], [0.00409, 0.00159], [0.00391, 0.00159]]]
#: the smallest admitted harmonic corner solve of _THREE (16 subdivisions); each takes about 27 s
_PANEL_CASES = {
    "solve_grounded_rectangle": _panel("solve_grounded_rectangle", [_SQUARE], panels_per_edge=8),
    "solve_grounded_rectangle_edges": _panel("solve_grounded_rectangle_edges", [_SQUARE], panels_per_edge=8),
    "solve_grounded_corner_rectangle_edges": _panel("solve_grounded_corner_rectangle_edges", [_SQUARE],
                                                    panels_per_edge=32),   # three-level minimum
    "solve_grounded_rectangle_ground_bands": _panel("solve_grounded_rectangle_ground_bands", [_SQUARE],
                                                    panels_per_edge=8, ground_breaks=(0.0038, 0.0042)),
    "solve_grounded_corner_rectangle_ground_bands": _panel("solve_grounded_corner_rectangle_ground_bands",
                                                           [_SQUARE], panels_per_edge=32,
                                                           ground_breaks=(0.0038, 0.0042)),
    "solve_two_ground_rectangle": _panel("solve_two_ground_rectangle", [_SQUARE], panels_per_edge=8),
    "solve_two_ground_rectangle_edges": _panel("solve_two_ground_rectangle_edges", [_SQUARE], panels_per_edge=8),
    "solve_two_ground_corner_rectangle_edges": _panel("solve_two_ground_corner_rectangle_edges", [_SQUARE],
                                                      panels_per_edge=16),
    "solve_two_ground_rectangle_ground_bands": _panel("solve_two_ground_rectangle_ground_bands", [_SQUARE],
                                                      panels_per_edge=8, ground_breaks=(0.0038, 0.0042)),
    "solve_two_ground_corner_rectangle_ground_bands": _panel("solve_two_ground_corner_rectangle_ground_bands",
                                                             [_SQUARE], panels_per_edge=16,
                                                             ground_breaks=(0.0038, 0.0042)),
    "solve_two_ground_linear_corner_rectangle_edges": _panel("solve_two_ground_linear_corner_rectangle_edges",
                                                             [_SQUARE], panels_per_edge=16),
    "solve_two_ground_harmonic_corner_three_active_edges": _panel(
        "solve_two_ground_harmonic_corner_three_active_edges", _THREE, panels_per_edge=16),
    "solve_two_ground_harmonic_corner_guard_edges": _panel(
        "solve_two_ground_harmonic_corner_guard_edges", _THREE, panels_per_edge=16, signal_indices=(0, 1)),
    "solve_two_ground_harmonic_corner_single_active_edges": _panel(
        "solve_two_ground_harmonic_corner_single_active_edges", _THREE, panels_per_edge=16, signal_index=2),
    "solve_open_rectangle": _panel("solve_open_rectangle", [_SQUARE, _SECOND], panels_per_edge=8,
                                   ground_indices=(1,)),
    "solve_open_rectangle_edges": _panel("solve_open_rectangle_edges", [_SQUARE, _SECOND], panels_per_edge=8,
                                         ground_indices=(1,)),
}

def _axisymmetric_inductance():
    from galerkin.axisymmetric_inductance import solve_axisymmetric_inductance
    from galerkin.mesh import layered_rectangle_mesh
    mesh = layered_rectangle_mesh([1e-3, 3e-3], 2e-3, 2, 2, region_names=["wire", "gap"])
    return solve_axisymmetric_inductance, dict(mesh=mesh, current=1.0, conductors=("wire",), enclosed_regions=("gap",),
                                               electrical_conductivity=5.8e7, relative_permeability=1.0)


def _steady_heat_adaptive():
    from galerkin.adaptive import solve_steady_heat_adaptive
    from galerkin.mesh import rectangle_mesh
    return solve_steady_heat_adaptive, dict(mesher=lambda size_fn: rectangle_mesh(1.0, 1.0, 2, 2),
                                            thermal_conductivity=2.0, prescribed_temperature={"left": 300.0},
                                            heat_source_density=5.0, relative_tolerance=0.1, node_count_limit=100,
                                            iteration_limit=1, marking_fraction=0.5)


def _elasticity_adaptive():
    from galerkin.adaptive_elasticity import solve_elasticity_adaptive
    from galerkin.mesh import rectangle_mesh
    return solve_elasticity_adaptive, dict(mesher=lambda size_fn: rectangle_mesh(1.0, 1.0, 2, 2), youngs_modulus=2e11,
                                           poisson_ratio=0.3, plane="strain",
                                           prescribed_displacement={("left", 0): 0.0, ("left", 1): 0.0},
                                           traction={"right": (1e6, 0.0)}, body_force_density=(0.0, -7e4),
                                           relative_tolerance=0.1, node_count_limit=100, iteration_limit=1,
                                           marking_fraction=0.5)


def _elasticity_adaptive_3d():
    from galerkin.adaptive_elasticity3d import solve_elasticity_adaptive_3d
    from galerkin.mesh3d import box_mesh
    return solve_elasticity_adaptive_3d, dict(mesh=box_mesh(1.0, 1.0, 1.0, 1, 1, 1), youngs_modulus=2e11,
                                              poisson_ratio=0.3,
                                              prescribed_displacement={("x0", c): 0.0 for c in range(3)},
                                              traction={"x1": (1e6, 0.0, 0.0)}, body_force_density=(0.0, 0.0, -7e4),
                                              relative_tolerance=0.1, node_count_limit=100, iteration_limit=1,
                                              marking_fraction=0.5)


def _steady_heat_adaptive_3d():
    from galerkin.adaptive3d import solve_steady_heat_adaptive_3d
    from galerkin.mesh3d import box_mesh
    return solve_steady_heat_adaptive_3d, dict(mesh=box_mesh(1.0, 1.0, 1.0, 1, 1, 1), thermal_conductivity=2.0,
                                               prescribed_temperature={"x0": 300.0}, heat_source_density=5.0,
                                               relative_tolerance=0.1, node_count_limit=100, iteration_limit=1,
                                               marking_fraction=0.5)


def _kuhn_mesh():
    import numpy as np
    from galerkin.adaptive3d import kuhn_mesh
    return kuhn_mesh, dict(cells=np.array([[0, 0, 0]]), element_size=0.5, position=(0.0, 0.0, 0.0))


def _crack_front_integrals():
    import numpy as np
    from crack_cases import CRACK, solve_straight
    from crack_meshes import cylinder
    from galerkin.fracture3d import crack_front_integrals
    mesh = cylinder(0.2, 8, layers=2)
    result = solve_straight(mesh, (1.0, 0.0, 0.0), youngs_modulus=1.0, poisson_ratio=0.3)
    return crack_front_integrals, dict(result=result, mesh=mesh, crack_faces=CRACK, youngs_modulus=1.0,
                                       poisson_ratio=0.3, integration_annulus_radii=np.array([[0.3, 0.7]]),
                                       front_averaging_length=0.2,
                                       body_force_density=(0.0, 0.0, 0.0), traction={})


def _crack_growth_life():
    from galerkin.crack_growth import crack_growth_life
    return crack_growth_life, dict(crack_length=[1e-3, 2e-3], stress_intensity_factor=[1e7, 1.4e7],
                                   load_factor=[0.0, 1.0], reference_growth_rate=1e-11,
                                   reference_stress_intensity_range=1e6, paris_exponent=3.0,
                                   threshold_stress_intensity_range=1e6, fracture_toughness=1e8, walker_exponent=0.5)


def _crack_length_after():
    function, kwargs = _crack_growth_life()
    return function(**kwargs).crack_length_after, dict(load_repeats=10.0)
def _crack_tip_error_estimate():
    from galerkin.fracture import crack_tip_error_estimate
    given = {k: v for k, v in _crack_tip_integrals()[1].items() if k not in ("body_force_density", "traction")}
    nodes = given["mesh"].nodes
    held = {(int(n), c): 1e-6 * nodes[n, 1] * (c == 1) for n in given["mesh"].boundary["outer"] for c in (0, 1)}
    return crack_tip_error_estimate, dict(given, prescribed_displacement=held)


def _crack_tip_integrals():
    import numpy as np
    from galerkin.elasticity import solve_elasticity
    from galerkin.fracture import crack_tip_integrals
    from galerkin.mesh import Mesh
    # a square with a notch from the left edge to the centre (the lower face 1e-9 below the upper)
    n = 8
    x = np.linspace(-1.0, 1.0, n + 1)
    nodes = np.array([(a, b) for b in x for a in x])
    index = np.arange(len(nodes)).reshape(n + 1, n + 1)
    tris = []
    for j in range(n):
        for i in range(n):
            a, b, c, d = index[j, i], index[j, i + 1], index[j + 1, i + 1], index[j + 1, i]
            tris += [(a, b, c), (a, c, d)]
    tris = np.array(tris)
    mid = n // 2
    slit = [index[mid, i] for i in range(mid)]                     # y = 0, x < 0
    copies = nodes[slit].copy()
    copies[:, 1] -= 1e-9
    new = {int(s): len(nodes) + k for k, s in enumerate(slit)}
    nodes = np.vstack([nodes, copies])
    below = nodes[tris].mean(axis=1)[:, 1] < 0
    sub = tris[below]
    for a, b in new.items():
        sub[sub == a] = b
    tris[below] = sub
    outer = [int(i) for i in range(len(nodes)) if abs(abs(nodes[i, 0]) - 1) < 1e-12 or abs(abs(nodes[i, 1]) - 1) < 1e-12]
    mesh = Mesh(nodes, tris, boundary={"outer": np.array(outer)})
    result = solve_elasticity(mesh, youngs_modulus=2e11, poisson_ratio=0.3, plane="strain",
                              prescribed_displacement={(n_, c): 1e-6 * nodes[n_, 1] * (c == 1) for n_ in outer for c in (0, 1)})
    return crack_tip_integrals, dict(result=result, mesh=mesh, position=(0.0, 0.0), crack_direction=(1.0, 0.0),
                                     youngs_modulus=2e11, poisson_ratio=0.3, plane="strain",
                                     integration_annulus_radii=[(0.5, 0.75)], body_force_density=(0.0, 0.0),
                                     traction={})


def _axisymmetric_tm0():
    from galerkin.axisymmetric_tm0 import solve_axisymmetric_tm0
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    mesh.nodes[:, 0] = 1e-3 + 1e-3*mesh.nodes[:, 0]
    mesh.nodes[:, 1] *= 1e-3
    return solve_axisymmetric_tm0, dict(mesh=mesh, frequency=1e9, ports=("bottom", "top"),
                                        relative_permittivity=2.0, relative_permeability=1.0,
                                        electrical_conductivity=0.0, reference_impedance={"bottom": 50.0})


def _axisymmetric_tm0_sweep():
    import numpy as np
    from galerkin.axisymmetric_tm0 import sweep_axisymmetric_tm0
    target, kwargs = _axisymmetric_tm0()
    kwargs["frequency"] = np.array([1e9, 2e9, 3e9])
    return sweep_axisymmetric_tm0, kwargs


def _axisymmetric_tm0_sweep_evaluate():
    target, kwargs = _axisymmetric_tm0_sweep()
    return target(**kwargs).evaluate, dict(frequency=2e9)


def _reduced_problem():
    from galerkin.mesh import layered_rectangle_mesh
    from galerkin.reduced_basis import AffineSteadyHeat
    mesh = layered_rectangle_mesh([0.5, 1.0], 0.5, 2, 1)
    kwargs = dict(mesh=mesh, thermal_conductivity={"layer0": (1.0, 2.0), "layer1": 3.0},
                  prescribed_temperature={int(i): 300.0 for i in mesh.boundary["left"]}, heat_source_density=5.0)
    return AffineSteadyHeat, kwargs


def _reduced_method(name):
    def case():
        cls, kwargs = _reduced_problem()
        return getattr(cls(**kwargs), name), dict(thermal_conductivity={"layer0": 1.5})
    return case


def _reduce_steady_heat():
    from galerkin.reduced_basis import reduce_steady_heat
    cls, kwargs = _reduced_problem()
    return reduce_steady_heat, dict(problem=cls(**kwargs), training=[[1.0], [2.0]], relative_tolerance=1e-6)


def _reduced_model_method(name):
    def case():
        solve, kwargs = _reduce_steady_heat()
        return getattr(solve(**kwargs), name), dict(thermal_conductivity={"layer0": 1.5})
    return case


def _homogenize_conductivity():
    from galerkin.homogenization import homogenize_conductivity
    from galerkin.mesh import rectangle_mesh
    return homogenize_conductivity, dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), thermal_conductivity=2.0)


def _homogenize_elasticity():
    from galerkin.homogenization import homogenize_elasticity
    from galerkin.mesh import rectangle_mesh
    return homogenize_elasticity, dict(mesh=rectangle_mesh(1.0, 1.0, 2, 2), youngs_modulus=70e9, poisson_ratio=0.3,
                                       plane="strain")


def _homogenize_thermal_expansion():
    from galerkin.homogenization import homogenize_thermal_expansion
    from galerkin.mesh3d import box_mesh
    return homogenize_thermal_expansion, dict(mesh=box_mesh(1.0, 1.0, 1.0, 2, 2, 2), youngs_modulus=70e9,
                                              poisson_ratio=0.3, linear_expansion_coefficient=23e-6)


def _homogenize_elasticity_and_expansion():
    from galerkin.homogenization import homogenize_elasticity_and_expansion
    from galerkin.mesh3d import box_mesh
    return homogenize_elasticity_and_expansion, dict(mesh=box_mesh(1.0, 1.0, 1.0, 2, 2, 2), youngs_modulus=70e9,
                                              poisson_ratio=0.3, linear_expansion_coefficient=23e-6)


def _topology_case():
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(2.0, 1.0, 2, 1)
    clamp = {("left", 0): 0.0, ("left", 1): 0.0}
    return dict(mesh=mesh, youngs_modulus=200e9, poisson_ratio=0.3, plane="stress", prescribed_displacement=clamp,
                traction={"right": (0.0, -1e6)}, filter_radius=0.8, penalization_exponent=3.0,
                minimum_stiffness_ratio=1e-9, body_force_density=(0.0, -1.0))


def _evaluate_compliance():
    from galerkin.topology_optimization import evaluate_compliance
    return evaluate_compliance, dict(_topology_case(), design_density=[0.5] * 4)


def _optimize_compliance():
    from galerkin.topology_optimization import optimize_compliance
    return optimize_compliance, dict(_topology_case(), volume_fraction=0.5, move_limit=0.2, relative_tolerance=1e-2,
                                     iteration_limit=2)


def _topology_case_3d():
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(2.0, 1.0, 1.0, 2, 1, 1)
    clamp = {(int(n), k): 0.0 for n in mesh.boundary["x0"] for k in range(3)}
    return dict(mesh=mesh, youngs_modulus=200e9, poisson_ratio=0.3, prescribed_displacement=clamp,
                traction={"x1": (0.0, -1e6, 0.0)}, filter_radius=0.8, penalization_exponent=3.0,
                minimum_stiffness_ratio=1e-9, body_force_density=(0.0, -1.0, 0.0))


def _evaluate_compliance_3d():
    from galerkin.topology_optimization3d import evaluate_compliance_3d
    return evaluate_compliance_3d, dict(_topology_case_3d(), design_density=[0.5] * 12)


def _optimize_compliance_3d():
    from galerkin.topology_optimization3d import optimize_compliance_3d
    return optimize_compliance_3d, dict(_topology_case_3d(), volume_fraction=0.5, move_limit=0.2,
                                        relative_tolerance=1e-2, iteration_limit=2)


def _linear_solution_3d():
    from galerkin.elasticity3d import solve_elasticity_3d
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(2.0, 1.0, 1.0, 2, 1, 1)
    given = dict(youngs_modulus=100.0, poisson_ratio=0.3)
    held = {(int(n), c): 0.0 for n in mesh.boundary["x0"] for c in range(3)}
    return mesh, given, held, solve_elasticity_3d(mesh, prescribed_displacement=held, traction={"x1": [0.0, 0.0, -1.0]}, **given)


def _linear_cell_stiffness():
    from galerkin.stress_recovery import linear_cell_stiffness
    mesh, given, _held, solved = _linear_solution_3d()
    return linear_cell_stiffness, dict(mesh=mesh, stress=solved.stress, displacement=solved.displacement, **given)


def _design_stiffness():
    from galerkin.stress_recovery import design_stiffness
    mesh, given, _held, solved = _linear_solution_3d()
    return design_stiffness, dict(mesh=mesh, displacement=solved.displacement, youngs_modulus=[1.0]*len(mesh.tets), poisson_ratio=0.3)


def _recovered_cell_tensor():
    from galerkin.stress_recovery import recovered_cell_tensor
    solve, given = _homogenize_elasticity()
    solved = solve(**given)
    return recovered_cell_tensor, dict(mesh=given["mesh"], result=solved, youngs_modulus=70e9, poisson_ratio=0.3)


def _recovered_cell_expansion():
    from types import SimpleNamespace

    import numpy as np

    from galerkin.homogenization import homogenize_elasticity
    from galerkin.mesh3d import box_mesh
    from galerkin.stress_recovery import recovered_cell_expansion
    mesh, given = box_mesh(1.0, 1.0, 1.0, 1, 1, 1), dict(youngs_modulus=70e9, poisson_ratio=0.3)
    free = SimpleNamespace(stress=np.zeros((len(mesh.tets), 6)), linear_expansion_coefficient=np.full(6, 1e-5))
    return recovered_cell_expansion, dict(mesh=mesh, result=(homogenize_elasticity(mesh, **given), free), linear_expansion_coefficient=1e-5, **given)


def _estimate_large_deflection():
    from galerkin.large_deflection import estimate_large_deflection
    mesh, given, held, solved = _linear_solution_3d()
    return estimate_large_deflection, dict(mesh=mesh, displacement=solved.displacement, prescribed_displacement=held, **given)


def _estimate_plate_large_deflection():
    import numpy as np
    from galerkin.large_deflection import estimate_plate_large_deflection
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    centre = np.all(np.abs(mesh.nodes - 0.5) < 1e-9, axis=1)
    return estimate_plate_large_deflection, dict(mesh=mesh, deflection=0.1*centre, extensional_stiffness=np.eye(3), strain_energy=1.0,
                                                 held=[(0, 0), (0, 1), (2, 1)])


def _estimate_plastic_locking():
    from galerkin.plastic_locking import estimate_plastic_locking
    mesh, given, held, solved = _linear_solution_3d()
    return estimate_plastic_locking, dict(mesh=mesh, displacement=solved.displacement[None], load_factors=[1.0], prescribed_displacement=held,
                                          applied_force=solved.applied_force, yield_stress=1.0, isotropic_hardening_modulus=1.0,
                                          kinematic_hardening_modulus=1.0, **given)


def _estimate_load_step_error():
    from galerkin.plastic_steps import estimate_load_step_error
    mesh, given, held, solved = _linear_solution_3d()
    return estimate_load_step_error, dict(mesh=mesh, displacement=solved.displacement[None], load_factors=[1.0], prescribed_displacement=held,
                                          applied_force=solved.applied_force, yield_stress=1.0, isotropic_hardening_modulus=1.0, kinematic_hardening_modulus=1.0, **given)


def _transfer_meshes():
    from galerkin.mesh3d import box_mesh
    return box_mesh(1.0, 1.0, 1.0, 2, 2, 2), box_mesh(1.0, 1.0, 1.0, 3, 3, 3)


def _interpolate_p1():
    from galerkin.coupling.transfer3d import interpolate_p1
    source, target = _transfer_meshes()
    return interpolate_p1, dict(source_mesh=source, values=source.nodes[:, 0], target_mesh=target,
                                outside_distance_limit=0.0)


def _plan_transfer():
    from galerkin.coupling.transfer3d import plan_transfer
    source, target = _transfer_meshes()
    return plan_transfer, dict(source_mesh=source, target_mesh=target, outside_distance_limit=0.0)


def _transfer_conservative():
    from galerkin.coupling.transfer3d import transfer_conservative
    source, target = _transfer_meshes()
    return transfer_conservative, dict(source_mesh=source, density=[1.0] * len(source.tets), target_mesh=target,
                                       outside_distance_limit={0: 1e-6})


def _phase_change_heat():
    import numpy as np
    from galerkin.mesh import rectangle_mesh
    from galerkin.phase_change import solve_phase_change_heat
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    return solve_phase_change_heat, dict(mesh=mesh, thermal_conductivity=2.0, volumetric_heat_capacity=3.0,
                                         volumetric_latent_heat=10.0, solidus_temperature=272.0,
                                         liquidus_temperature=274.0, time=np.array([0.0, 1.0]),
                                         initial_temperature=np.full(9, 270.0), prescribed_temperature={0: 270.0},
                                         heat_source_density=5.0, inward_heat_flux={"right": 3.0},
                                         convection={"top": (2.0, 280.0)})


def _phase_change_heat_regions():
    import numpy as np
    from galerkin.mesh import Mesh, rectangle_mesh
    from galerkin.phase_change import solve_phase_change_heat_regions
    base = rectangle_mesh(1.0, 1.0, 2, 2)
    mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges,
                regions=(base.nodes[base.triangles].mean(axis=1)[:, 0] > 0.5).astype(int), region_names=["wall", "pcm"])
    return solve_phase_change_heat_regions, dict(
        mesh=mesh, regions={"wall": {"thermal_conductivity": 4.0, "volumetric_heat_capacity": 2.0},
                            "pcm": {"thermal_conductivity": 2.0, "volumetric_heat_capacity": 3.0,
                                    "volumetric_latent_heat": 10.0, "solidus_temperature": 272.0,
                                    "liquidus_temperature": 274.0}},
        time=np.array([0.0, 1.0]), initial_temperature=np.full(9, 270.0), prescribed_temperature={0: 270.0},
        heat_source_density=5.0, inward_heat_flux={"right": 3.0}, convection={"top": (2.0, 280.0)})



def _phase_change_heat_3d():
    import numpy as np
    from galerkin.mesh3d import box_mesh
    from galerkin.phase_change3d import solve_phase_change_heat_3d
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    return solve_phase_change_heat_3d, dict(
        mesh=mesh, regions={"domain": {"thermal_conductivity": 2.0, "volumetric_heat_capacity": 3.0,
                                       "volumetric_latent_heat": 10.0, "solidus_temperature": 272.0,
                                       "liquidus_temperature": 274.0}},
        time=np.array([0.0, 1.0]), initial_temperature=np.full(8, 270.0), prescribed_temperature={0: 270.0},
        heat_source_density=5.0, inward_heat_flux={"x1": 3.0}, convection={"z1": (2.0, 280.0)})
STRING_CASES = {"galerkin.thermal:solve_steady_heat": _steady_heat,
                "galerkin.matched_contact3d:solve_matched_contact_3d": _matched_contact,
                "galerkin.matched_contact3d:ContactTimeLimitError": _contact_time_limit_error,
                # phase change by the enthalpy method (2026-12-16)
                "galerkin.phase_change:solve_phase_change_heat": _phase_change_heat,
                # phase change over several material regions (2026-12-22)
                "galerkin.phase_change:solve_phase_change_heat_regions": _phase_change_heat_regions,
                # phase change in 3D (2026-12-24)
                "galerkin.phase_change3d:solve_phase_change_heat_3d": _phase_change_heat_3d,
                # periodic unit-cell homogenization (2026-12-15)
                "galerkin.homogenization:homogenize_conductivity": _homogenize_conductivity,
                "galerkin.homogenization:homogenize_elasticity": _homogenize_elasticity,
                "galerkin.homogenization:homogenize_thermal_expansion": _homogenize_thermal_expansion,
                "galerkin.homogenization:homogenize_elasticity_and_expansion": _homogenize_elasticity_and_expansion,
                # 2D density-based topology optimization (2026-12-16)
                "galerkin.topology_optimization:evaluate_compliance": _evaluate_compliance,
                "galerkin.topology_optimization:optimize_compliance": _optimize_compliance,
                # 3D density-based topology optimization (2026-12-20)
                "galerkin.topology_optimization3d:evaluate_compliance_3d": _evaluate_compliance_3d,
                "galerkin.topology_optimization3d:optimize_compliance_3d": _optimize_compliance_3d,
                # reduced-basis steady heat (2026-12-15)
                "galerkin.reduced_basis:AffineSteadyHeat": _reduced_problem,
                **{f"galerkin.reduced_basis:AffineSteadyHeat.{name}": _reduced_method(name)
                   for name in ("parameter_values", "thermal_conductivity_table", "coercivity_lower_bound",
                                "continuity_upper_bound", "free_temperature", "solve")},
                "galerkin.reduced_basis:reduce_steady_heat": _reduce_steady_heat,
                **{f"galerkin.reduced_basis:ReducedSteadyHeat.{name}": _reduced_model_method(name)
                   for name in ("solve", "check")},
                # what a solution leaves out, estimated from it (2026-12-24)
                "galerkin.stress_recovery:linear_cell_stiffness": _linear_cell_stiffness,
                "galerkin.stress_recovery:design_stiffness": _design_stiffness,
                "galerkin.stress_recovery:recovered_cell_tensor": _recovered_cell_tensor,
                "galerkin.stress_recovery:recovered_cell_expansion": _recovered_cell_expansion,
                "galerkin.large_deflection:estimate_large_deflection": _estimate_large_deflection,
                "galerkin.large_deflection:estimate_plate_large_deflection": _estimate_plate_large_deflection,
                "galerkin.plastic_locking:estimate_plastic_locking": _estimate_plastic_locking,
                "galerkin.plastic_steps:estimate_load_step_error": _estimate_load_step_error,
                # CAD stage 7d: the field transfer between tetrahedral meshes (cad_document_v15.md section 9)
                "galerkin.coupling.transfer3d:interpolate_p1": _interpolate_p1,
                "galerkin.coupling.transfer3d:transfer_conservative": _transfer_conservative,
                "galerkin.coupling.transfer3d:plan_transfer": _plan_transfer,
                "galerkin.fracture:crack_tip_integrals": _crack_tip_integrals,
                "galerkin.fracture3d:crack_front_integrals": _crack_front_integrals,
                "galerkin.crack_growth:crack_growth_life": _crack_growth_life,
                "galerkin.crack_growth:CrackGrowthLife.crack_length_after": _crack_length_after,
                "galerkin.fracture:crack_tip_error_estimate": _crack_tip_error_estimate,
                # adaptive 2D heat (2026-12-15)
                "galerkin.adaptive:solve_steady_heat_adaptive": _steady_heat_adaptive,
                # adaptive 2D elasticity (2026-12-23)
                "galerkin.adaptive_elasticity:solve_elasticity_adaptive": _elasticity_adaptive,
                # adaptive 3D elasticity (2026-12-23)
                "galerkin.adaptive_elasticity3d:solve_elasticity_adaptive_3d": _elasticity_adaptive_3d,
                # adaptive 3D heat (2026-12-15)
                "galerkin.adaptive3d:solve_steady_heat_adaptive_3d": _steady_heat_adaptive_3d,
                "galerkin.adaptive3d:kuhn_mesh": _kuhn_mesh,
                "galerkin.transient_heat:solve_transient_heat": _transient_heat,
                "galerkin.thermal3d:solve_steady_heat_3d": _steady_heat_3d,
                "galerkin.transient_heat3d:solve_transient_heat_3d": _transient_heat_3d,
                "galerkin.transient_heat3d:uniform_shift_terms": _uniform_shift_terms,
                "galerkin.transient_heat3d:transient_heat_3d_factorization_plan": _transient_heat_3d_plan,
                "galerkin.transient_joule_heat3d:solve_transient_joule_heat_3d": _transient_joule_heat_3d,
                "galerkin.steady_joule_heat3d:solve_steady_temperature_joule_heat_3d": _steady_temperature_joule_heat_3d,
                "galerkin.thermoelectric3d:solve_steady_thermoelectric_3d": _thermoelectric_3d,
                "galerkin.thermoelectric3d:ThermoelectricConvergenceError": _thermoelectric_error,
                "galerkin.transient_thermoelectric3d:solve_transient_thermoelectric_3d": _transient_thermoelectric_3d,
                "galerkin.transient_thermoelectric3d:ThermoelectricStepError": _thermoelectric_step_error,
                "galerkin.transient_heat:TransientHeatStepError": _step_error,
                # L2 commit 7 emptied electric, joule_heating and temperature_joule_heating
                "galerkin.electric:solve_steady_electric": _steady_electric,
                "galerkin.electric3d:solve_steady_electric_3d": _steady_electric_3d,
                "galerkin.electrostatics3d:solve_electrostatics_3d": _electrostatics_3d,
                "galerkin.electrostatics3d:capacitance_matrix_3d": _capacitance_matrix_3d,
                **{f"galerkin.electroquasistatic{module}:{name}{suffix}":
                   (lambda name=name, dimension=dimension: _electroquasistatic(name, dimension))
                   for module, suffix, dimension in (("", "", 2), ("3d", "_3d", 3))
                   for name in ("solve_harmonic_electroquasistatic", "admittance_matrix",
                                "solve_transient_electroquasistatic")},
                "galerkin.electrostatics3d_open:solve_electrostatics_3d_open": _electrostatics_3d_open,
                "galerkin.electrostatic_force:solve_electrostatic_force": _electrostatic_force,
                "galerkin.electrostatic_force:solve_electrostatic_force_3d": _electrostatic_force_3d,
                "galerkin.electrostatic_actuation:solve_electrostatic_actuation_2d": _electrostatic_actuation,
                "galerkin.electrostatic_actuation:electrostatic_actuation_path_2d": _electrostatic_actuation_path,
                "galerkin.electrostatic_actuation:solve_electrostatic_actuation_modes_2d": _electrostatic_actuation_modes,
                "galerkin.electrostatic_actuation3d:solve_electrostatic_actuation_3d": _electrostatic_actuation_3d,
                "galerkin.electrostatic_actuation3d:electrostatic_actuation_path_3d": _electrostatic_actuation_path_3d,
                "galerkin.electrostatic_actuation3d:solve_electrostatic_actuation_modes_3d": _electrostatic_actuation_modes_3d,
                "galerkin.electrostatics3d_open:capacitance_matrix_3d_open": _capacitance_matrix_3d_open,
                "galerkin.joule_heating:solve_steady_joule_heat": _steady_joule_heat,
                "galerkin.temperature_joule_heating:solve_temperature_joule_heat": _temperature_joule_heat,
                "galerkin.temperature_joule_heating:JouleConvergenceError": _convergence_error,
                # the nonlinear heat Newton errors (surface radiation, shared Newton loop) take its form
                "galerkin._heat_newton:HeatNewtonError": _heat_newton_error,
                "galerkin._radiation:RadiationNewtonError": _radiation_newton_error,
                # L2 commit 8 emptied elasticity, thermoelasticity, the two workflows, shape and coupling (whose
                # parameters are all structural)
                "galerkin.elasticity:constitutive_matrix": _constitutive_matrix,
                "galerkin.elasticity:solve_elasticity": _elasticity,
                "galerkin.structural_harmonic3d:skipped_resonance": _skipped_resonance,
                "galerkin.structural_harmonic3d:solve_structural_harmonic_3d": _structural_harmonic_3d,
                "galerkin.structural_transient3d:solve_structural_transient_3d": _structural_transient_3d,
                "galerkin.structural_modes3d:solve_structural_modes_3d": _structural_modes_3d,
                "galerkin.random_vibration3d:solve_random_vibration_3d": _random_vibration_3d,
                "galerkin.maxwell3d:solve_time_harmonic_electric_field_3d": _maxwell_field_3d,
                "galerkin.maxwell3d:scattering_matrix_3d": _maxwell_scattering_3d,
                # modal (TEM) ports (2026-12-15)
                "galerkin.maxwell3d:solve_modal_ports_3d": _maxwell_modal_3d,
                # reduced-model frequency sweeps (2026-12-15)
                "galerkin.maxwell3d:sweep_scattering_3d": _maxwell_sweep_3d,
                "galerkin.maxwell3d:ScatteringSweep3DResult.evaluate": _maxwell_sweep_evaluate,
                # radiated fields and the edge-current drive (2026-12-18)
                "galerkin.radiation3d:solve_edge_current_3d": _edge_current_3d,
                "galerkin.radiation3d:far_field_pattern_3d": _far_field_pattern_3d,
                "galerkin.radiation3d:radiated_electric_field_3d": _radiated_field_3d,
                "galerkin.acoustics3d:solve_acoustic_pressure_3d": _acoustic_pressure_3d,
                "galerkin.acoustic_ports:solve_acoustic_ports_3d": _acoustic_ports_3d,
                # narrow tubes and slits in 3D acoustics (2026-12-20)
                "galerkin.acoustics3d:NarrowDuct": _narrow_duct,
                "galerkin.acoustics3d:NarrowDuct.effective_fluid": _narrow_duct_effective_fluid,
                "galerkin.acoustics3d:solve_acoustic_modes_3d": _acoustic_modes_3d,
                "galerkin.acoustics3d:PMLBox": _pml_box,
                # transient 3D acoustics (2026-12-21)
                "galerkin.acoustics3d:solve_acoustic_transient_3d": _acoustic_transient_3d,
                # exterior acoustics by boundary elements (2026-12-23)
                "galerkin.acoustics3d:solve_acoustic_sample_3d": _acoustic_sample_3d,
                "galerkin.acoustics3d_boundary:PlaneWave": _plane_wave,
                "galerkin.acoustics3d_boundary:solve_acoustic_exterior_3d": _acoustic_exterior_3d,
                # perforated plates (2026-12-23)
                "galerkin.perforated_plates:PerforatedPlate": _perforated_plate,
                "galerkin.perforated_plates:PerforatedPlate.transfer_impedance": _perforated_plate_impedance,
                "galerkin.perforated_plates:computed_sharp_edge_end_resistance_factor": _computed_end(False),
                "galerkin.perforated_plates:computed_sharp_edge_end_mass_factor": _computed_end(True),
                # porous absorbers (2026-12-23)
                "galerkin.porous_acoustics:JohnsonChampouxAllard": _johnson_champoux_allard,
                "galerkin.porous_acoustics:DelanyBazleyMiki": _delany_bazley_miki,
                "galerkin.porous_acoustics:frame_resonance_frequency": _frame_resonance,
                "galerkin.porous_acoustics:JohnsonChampouxAllard.effective_fluid":
                    _porous_method(_johnson_champoux_allard, "effective_fluid"),
                "galerkin.porous_acoustics:DelanyBazleyMiki.effective_fluid": _porous_method(_delany_bazley_miki, "effective_fluid"),
                "galerkin.porous_acoustics:_Porous.surface_impedance": _porous_method(_delany_bazley_miki, "surface_impedance"),
                # layered acoustics (2026-12-24)
                "galerkin.layered_acoustics:AcousticLayer": _acoustic_layer,
                "galerkin.layered_acoustics:AcousticSheet": _acoustic_sheet,
                "galerkin.layered_acoustics:AcousticStack": _acoustic_stack(),
                **{f"galerkin.layered_acoustics:AcousticStack.{name}": _acoustic_stack(name, incidence_angle=0.5)
                   for name in ("surface_impedance", "sound_absorption_coefficient", "transmission_loss")},
                **{f"galerkin.layered_acoustics:AcousticStack.{name}": _acoustic_stack(name, incidence_angle_limit=1.3)
                   for name in ("diffuse_absorption_coefficient", "diffuse_transmission_loss")},
                "galerkin.layered_acoustics:AcousticStack.finite_sample_absorption":
                    _acoustic_stack("finite_sample_absorption", width=0.5, length=0.4, incidence_angle=0.5, azimuth_angle=0.2),
                "galerkin.layered_acoustics:AcousticStack.diffuse_finite_sample_absorption":
                    _acoustic_stack("diffuse_finite_sample_absorption", width=0.5, length=0.4),
                # thermoviscous acoustics, planar and axisymmetric (2026-12-23)
                "galerkin.thermoviscous_acoustics:solve_thermoviscous_acoustics": _thermoviscous_acoustics,
                "galerkin.thermoviscous_acoustics:solve_boundary_layer_acoustics": _boundary_layer_acoustics,
                "galerkin.vibroacoustics3d_exterior:solve_vibroacoustic_exterior_3d": _vibroacoustic_exterior_3d,
                "galerkin.vibroacoustics3d:solve_vibroacoustic_3d": _vibroacoustic_3d,
                "galerkin.vibroacoustics3d:solve_vibroacoustic_modes_3d": _vibroacoustic_modes_3d,
                "galerkin.section_convergence3d:check_section_mesh_convergence_3d": _section_convergence_3d,
                "galerkin.elasticity3d:Elasticity3DResult.section_resultant": _static_section_3d,
                "galerkin.structural_transient3d:StructuralTransient3DResult.section_resultant": _transient_section_3d,
                "galerkin.elasticity3d:Elasticity3DResult.bond_resultant": _bond_resultant_3d,
                "galerkin.elasticity3d:solve_elasticity_3d": _elasticity_3d,
                # the time limit of the elastic iteration (2026-12-23)
                "galerkin.elasticity3d:iteration_time_limit": _iteration_time_limit,
                "galerkin.buckling3d:solve_linear_buckling_3d": _linear_buckling_3d,
                "galerkin.prestressed_modes3d:solve_prestressed_modes_3d": _prestressed_modes_3d,
                "galerkin.prestressed_harmonic3d:solve_prestressed_harmonic_3d": _prestressed_harmonic_3d,
                "galerkin.rotating_modes3d:solve_rotating_modes_3d": _rotating_modes_3d,
                "galerkin.rotating_modes3d:campbell_diagram_3d": _campbell_diagram_3d,
                "galerkin.rotating_modes3d:critical_speeds_3d": _critical_speeds_3d,
    "galerkin.cyclic_symmetry3d:solve_cyclic_elasticity_3d": _cyclic_elasticity_3d,
    "galerkin.cyclic_symmetry3d:solve_cyclic_modes_3d": _cyclic_modes_3d,
    "galerkin.cyclic_symmetry3d:WheelLoad3D": _wheel_load_3d,
    "galerkin.submodel3d:solve_submodel_elasticity_3d": _submodel_elasticity_3d,
    "galerkin.submodel3d:compare_submodel_stress_3d": _compare_submodel_stress_3d,
    "galerkin.submodel3d:solve_submodel_steady_heat_3d": _submodel_steady_heat_3d,
    "galerkin.cyclic_symmetry3d:solve_cyclic_steady_heat_3d": _cyclic_steady_heat_3d,
    "galerkin.cyclic_symmetry3d:WheelHeatLoad3D": _wheel_heat_load_3d,
                "galerkin.state_space3d:reduce_heat_3d": _reduce_heat_3d,
                "galerkin.state_space3d:AmbientTemperatureInput": _ambient_temperature_input,
                "galerkin.state_space3d:PointTemperatureOutput": _point_temperature_output,
                "galerkin.state_space3d:StateSpaceModel.frequency_response": _state_space_frequency_response,
                "galerkin.state_space3d:StateSpaceModel.simulate": _state_space_simulate,
                "galerkin.structural_state_space3d:reduce_structure_3d": _reduce_structure_3d,
                "galerkin.structural_state_space3d:RigidInterface": _rigid_interface,
                "galerkin.structural_state_space3d:PointDisplacementOutput": _point_displacement_output,
                "galerkin.structural_state_space3d:StructuralStateSpaceModel.frequency_response": _structural_state_space_frequency_response,
                "galerkin.structural_state_space3d:StructuralStateSpaceModel.simulate": _structural_state_space_simulate,
                "galerkin.structural_state_space3d:join_state_space": _join_state_space,
                # frictionless contact 2D (2026-12-15): the body and rigid-surface records take the quantities
                "galerkin.contact2d:ElasticBody2D": _contact_body_2d,
                "galerkin.contact2d:RigidSurface2D": _rigid_surface_2d,
                "galerkin.contact2d:solve_frictional_contact_2d": _frictional_contact_2d,
                # large-sliding frictional contact 2D (2026-12-22): the load-path solver takes friction_coefficient
                "galerkin.contact2d:solve_large_sliding_frictional_contact_2d": _large_sliding_frictional_contact_2d,
                # finite-strain frictional contact 2D (2026-12-23): the load-path solver takes friction_coefficient
                "galerkin.contact2d:solve_finite_strain_frictional_contact_2d": _finite_strain_frictional_contact_2d,
                # cohesive zone 2D (2026-12-16): the law record, its evaluation and the load-path solver
                "galerkin.cohesive_zone2d:CohesiveLaw2D": _cohesive_law_2d,
                "galerkin.cohesive_zone2d:CohesiveLaw2D.evaluate": _cohesive_law_2d_evaluate,
                "galerkin.cohesive_zone2d:solve_cohesive_zone_2d": _cohesive_zone_2d,
                # phase-field fracture 2D (2026-12-22): the load-path solver
                "galerkin.phase_field_fracture2d:solve_phase_field_fracture_2d": _phase_field_fracture_2d,
                "galerkin.phase_field_fracture3d:solve_phase_field_fracture_3d": _phase_field_fracture_3d,
                "galerkin.phase_field_ductile2d:solve_phase_field_ductile_2d": _phase_field_ductile_2d,
                # cohesive zone 3D (2026-12-23)
                "galerkin.cohesive_zone3d:CohesiveLaw3D": _cohesive_law_3d,
                "galerkin.cohesive_zone3d:CohesiveLaw3D.evaluate": _cohesive_law_3d_evaluate,
                "galerkin.cohesive_zone3d:solve_cohesive_zone_3d": _cohesive_zone_3d,
                # frictionless contact 3D (2026-12-15): the same records for tetrahedral bodies and triangulated surfaces
                "galerkin.contact3d:ElasticBody3D": _contact_body_3d,
                "galerkin.contact3d:RigidSurface3D": _rigid_surface_3d,
                # frictional contact 3D (2026-12-19): the load-path solver takes friction_coefficient
                "galerkin.contact3d:solve_frictional_contact_3d": _frictional_contact_3d,
                # large-sliding frictional contact 3D (2026-12-22): the load-path solver takes friction_coefficient
                "galerkin.contact3d:solve_large_sliding_frictional_contact_3d": _large_sliding_frictional_contact_3d,
                # fatigue post-processor (2026-12-19): the damage sums and the stress reduction take quantities
                # particle tracing (2026-12-22): particle, field and fluid quantities by registry name
                "galerkin.particle_tracing:trace_charged_particles_3d": _charged_particles,
                "galerkin.particle_tracing:trace_drag_particles_3d": _drag_particles,
                "galerkin.particle_tracing:ParticleField": _particle_field,
                "galerkin.ray_tracing:trace_rays_3d": _rays,
                "galerkin.fatigue:basquin_damage": _basquin_damage,
                "galerkin.core_loss:SteinmetzLoss": _steinmetz_loss,
                "galerkin.core_loss:BertottiLoss": _bertotti_loss,
                "galerkin.core_loss:sinusoidal_core_loss": _sinusoidal_core_loss,
                "galerkin.core_loss:waveform_core_loss": _waveform_core_loss,
                "galerkin.core_loss:core_loss_total": _core_loss_total,
                "galerkin.fatigue:coffin_manson_damage": _coffin_manson_damage,
                "galerkin.fatigue:equivalent_stress": _equivalent_stress,
                "galerkin.fatigue:reference_stress": _reference_stress,
                # Craig-Bampton substructuring (2026-12-22)
                "galerkin.substructuring3d:reduce_substructure_3d": _reduce_substructure_3d,
                "galerkin.substructuring3d:solve_assembled_modes_3d": _assembled_modes_3d,
                # links, springs and pretension sections of solids (2026-12-23)
                "galerkin.structural_connections3d:solve_connected_elasticity_3d": _connected_elasticity_3d,
                "galerkin.structural_connections3d:ConnectedElasticity3DResult.bond_resultant": _connected_bond_resultant,
                "galerkin.structural_connections3d:solve_connected_modes_3d": _connected_modes_3d,
                "galerkin.structural_connections3d:PointMass": _point_mass,
                "galerkin.structural_connections3d:RigidLink": _rigid_link,
                "galerkin.structural_connections3d:DistributingLink": _distributing_link,
                "galerkin.structural_connections3d:PointSpring": _point_spring,
                "galerkin.structural_connections3d:PretensionSection": _pretension_section,
                # response spectrum analysis (2026-12-20): the design spectrum, its lookup, CQC and the 3D solve
                "galerkin.response_spectrum3d:DesignSpectrum": _design_spectrum,
                "galerkin.response_spectrum3d:DesignSpectrum.spectral_acceleration_at": _design_spectrum_at,
                "galerkin.response_spectrum3d:combination_checks": _combination_checks,
                "galerkin.response_spectrum3d:cqc_correlation": _cqc_correlation,
                "galerkin.response_spectrum3d:next_natural_frequency": _next_natural_frequency,
                "galerkin.response_spectrum3d:combine_modal_responses": _combine_modal_responses,
                "galerkin.response_spectrum3d:rigid_response_coefficient": _rigid_response_coefficient,
                "galerkin.response_spectrum3d:solve_response_spectrum_3d": _response_spectrum_3d,
                "galerkin.hyperelasticity3d:solve_neo_hookean_3d": _neo_hookean_3d,
                # compressible Mooney-Rivlin and Ogden models (2026-12-19)
                "galerkin.hyperelasticity3d:solve_hyperelastic_3d": _hyperelastic_3d,
                # explicit finite-strain dynamics on linear tetrahedra (2026-12-22)
                "galerkin.explicit_dynamics3d:solve_explicit_dynamics_3d": _explicit_dynamics_3d,
                "galerkin.explicit_dynamics3d:RigidPlane3D": _rigid_plane_3d,
                "galerkin.explicit_dynamics3d:RigidSphere3D": _rigid_sphere_3d,
                "galerkin.explicit_dynamics3d:contact_step_cap": _contact_step_cap,
                "galerkin.explicit_dynamics3d:SurfacePair3D": _surface_pair_3d,
                "galerkin.explicit_dynamics3d:ArtificialViscosity": _artificial_viscosity,
                "galerkin.hyperelasticity3d:MooneyRivlin": _mooney_rivlin,
                # explicit-dynamics J2 plasticity (2026-12-22): the law and its hardening rules
                "galerkin._explicit_plasticity:J2Plasticity": _j2_plasticity,
                "galerkin._explicit_plasticity:LinearHardening": _linear_hardening,
                "galerkin._explicit_plasticity:VoceHardening": _voce_hardening,
                "galerkin._explicit_plasticity:TabularHardening": _tabular_hardening,
                # 2D non-Newtonian flow (2026-12-22): the solve, the laws and the Arrhenius shift
                # 2D steady viscoelastic flow (2026-12-23): the solve, the models and the inflow helper
                "galerkin.viscoelastic_flow2d:solve_viscoelastic_flow": _viscoelastic_flow,
                "galerkin.viscoelastic_flow2d:OldroydB": _viscoelastic("OldroydB", polymer_viscosity=1.0, relaxation_time=1.0),
                "galerkin.viscoelastic_flow2d:Giesekus": _viscoelastic("Giesekus", polymer_viscosity=1.0, relaxation_time=1.0,
                                                                mobility_factor=0.3),
                "galerkin.viscoelastic_flow2d:channel_inflow_conformation": _channel_inflow_conformation,
                "galerkin.non_newtonian:solve_non_newtonian_flow": _non_newtonian_flow,
                "galerkin.non_newtonian:Newtonian": _law("Newtonian", dynamic_viscosity=1.0),
                "galerkin.non_newtonian:PowerLaw": _law(
                    "PowerLaw", reference_dynamic_viscosity=1.0, reference_shear_rate=1.0, flow_behavior_index=0.5,
                    minimum_dynamic_viscosity=0.01, maximum_dynamic_viscosity=100.0),
                "galerkin.non_newtonian:Carreau": _law(
                    "Carreau", zero_shear_viscosity=1.0, infinite_shear_viscosity=0.0, time_constant=1.0,
                    flow_behavior_index=0.5),
                "galerkin.non_newtonian:CarreauYasuda": _law(
                    "CarreauYasuda", zero_shear_viscosity=1.0, infinite_shear_viscosity=0.0, time_constant=1.0,
                    flow_behavior_index=0.5, transition_exponent=2.0),
                "galerkin.non_newtonian:Cross": _law(
                    "Cross", zero_shear_viscosity=1.0, infinite_shear_viscosity=0.0, time_constant=1.0, rate_exponent=1.0),
                "galerkin.non_newtonian:Bingham": _law(
                    "Bingham", plastic_viscosity=1.0, yield_stress=1.0, regularization_time=10.0),
                "galerkin.non_newtonian:HerschelBulkley": _law(
                    "HerschelBulkley", reference_dynamic_viscosity=1.0, reference_shear_rate=1.0, flow_behavior_index=0.5,
                    minimum_dynamic_viscosity=0.01, maximum_dynamic_viscosity=100.0, yield_stress=1.0,
                    regularization_time=10.0),
                "galerkin.non_newtonian:ArrheniusShift": _law(
                    "ArrheniusShift", activation_temperature=1000.0, reference_temperature=300.0),
                "galerkin.plasticity3d:solve_j2_plasticity_3d": _j2_plasticity_3d,
                # Chaboche and Drucker-Prager plasticity (2026-12-22)
                "galerkin.chaboche_plasticity3d:solve_chaboche_plasticity_3d": _chaboche_plasticity_3d,
                "galerkin.drucker_prager3d:solve_drucker_prager_3d": _drucker_prager_3d,
                # finite-strain J2 plasticity (2026-12-22)
                "galerkin.finite_strain_plasticity3d:discarded_volume_change": _discarded_volume_change,
                "galerkin.finite_strain_plasticity3d:solve_finite_strain_j2_plasticity_3d": _finite_strain_j2_plasticity_3d,
                "galerkin.thermoelasticity:TemperatureSnapshot": _snapshot,
                "galerkin.thermoelasticity:freeze_temperature": _freeze,
                "galerkin.thermoelasticity:solve_thermoelasticity": _thermoelasticity,
                "galerkin.thermoelasticity3d:solve_thermoelasticity_3d": _thermoelasticity3d,
                "galerkin.thermoelasticity3d:ThermoelasticOperator3D": _thermoelastic_operator3d,
                "galerkin.thermoelasticity3d:ThermoelasticOperator3D.solve": _thermoelastic_operator3d_solve,
                "galerkin.transient_thermoelasticity3d:solve_thermoelasticity_history_3d": _thermoelasticity_history_3d,
                "galerkin.thermal_mechanical:solve_steady_thermoelasticity": _steady_thermoelasticity,
                "galerkin.thermal_mechanical:solve_gap_coupled_thermoelasticity": _gap_coupled_thermoelasticity,
                "galerkin.transient_thermal_mechanical:solve_transient_thermoelasticity": _transient_thermoelasticity,
                "galerkin.transient_thermal_mechanical:TransientThermoelasticError": _transient_thermoelastic_error,
                "galerkin.shape:MeshMotion": _mesh_motion,
                "galerkin.shape:admissible_interval": _admissible_interval,
                "galerkin.shape:MotionStep": _motion_step_record,
                # L3 commit 10 emptied electrostatics
                "galerkin.electrostatics:solve_electrostatics": _electrostatics,
                "galerkin.electrostatics:capacitance_matrix": _capacitance,
                "galerkin.magnetostatics:solve_magnetostatics": _magnetostatics,
                "galerkin.magnetostatics:inductance_matrix": _inductance,
                # the eddy-current solver (2026-12-07)
                "galerkin.eddy_current:impedance_matrix": _impedance_matrix,
                "galerkin.eddy_current:solve_eddy_current": _eddy_current,
                # 2D Stokes (2026-12-07)
                "galerkin.stokes:solve_stokes": _stokes,
                # 3D Stokes (2026-12-07)
                "galerkin.stokes3d:solve_stokes_3d": _stokes_3d,


                # 2D Navier–Stokes (2026-12-07)
                "galerkin.mhd_duct:solve_mhd_duct": _mhd_duct,
                "galerkin.mhd:solve_mhd_flow": _mhd_flow,
                "galerkin.mhd3d:solve_mhd_flow_3d": _mhd_flow_3d,
                "galerkin.duct_buoyancy:solve_buoyant_mhd_duct": _buoyant_mhd_duct,
                "galerkin.duct_heat:solve_duct_heat": _duct_heat,
                "galerkin.duct_heat:solve_duct_heat_entry": _duct_heat_entry,
                "galerkin.mhd_duct:rectangular_duct_mesh": _mhd_duct_mesh,
                "galerkin.mhd_duct:MhdDuctResult.pressure_drop": _mhd_pressure_drop,
                "galerkin.navier_stokes:solve_navier_stokes": _navier_stokes,
                # 2D RANS Spalart-Allmaras (2026-12-20)
                "galerkin.rans:solve_rans_spalart_allmaras_2d": _rans_spalart_allmaras,
                "galerkin.rans_sst:solve_rans_k_omega_sst_2d": _rans_k_omega_sst,
                # steady 2D FSI (2026-12-22)
                "galerkin.fsi:solve_st_venant_kirchhoff_2d": _st_venant_kirchhoff,
                "galerkin.fsi:solve_fsi_steady_2d": _fsi_steady,
                "galerkin.fsi:solve_st_venant_kirchhoff_dynamic_2d": _st_venant_kirchhoff_dynamic,
                "galerkin.fsi:fluid_boundary_force_history": _fluid_boundary_force_history,
                "galerkin.fsi:fluid_boundary_force": _fluid_boundary_force,
                # steady 3D FSI (2026-12-23)
                "galerkin.fsi3d:solve_fsi_steady_3d": _fsi3d_steady,
                "galerkin.fsi3d:fluid_boundary_force_3d": _fluid_boundary_force_3d,
                # transient 3D FSI (2026-12-24)
                "galerkin.fsi3d_transient:solve_transient_fsi_3d": _fsi3d_transient,
                "galerkin.fsi3d_transient:solve_st_venant_kirchhoff_dynamic_3d": _st_venant_kirchhoff_dynamic_3d,
                # transient 2D FSI (2026-12-22)
                "galerkin.fsi:solve_transient_fsi_2d": _fsi_transient,
                # the solid's first period of the time-step check (2027-01-01)
                "galerkin.fsi:solid_first_period_2d": _solid_first_period_2d,
                "galerkin.fsi3d_transient:solid_first_period_3d": _solid_first_period_3d,
                # 3D Navier–Stokes (2026-12-15)
                "galerkin.navier_stokes3d:solve_navier_stokes_3d": _navier_stokes_3d,
                # 3D transient Navier–Stokes (2026-12-15)
                "galerkin.transient_navier_stokes3d:solve_transient_navier_stokes_3d": _transient_navier_stokes_3d,


                # 2D conjugate heat (2026-12-15)
                "galerkin.conjugate_heat:solve_conjugate_heat": _conjugate_heat,
                # 2D turbulent heat (2026-12-23)
                "galerkin.turbulent_heat:solve_turbulent_heat_2d": _turbulent_heat,
                # 2D transient conjugate heat (2026-12-23)
                "galerkin.transient_conjugate_heat:solve_transient_conjugate_heat": _transient_conjugate_heat,
                # 2D buoyant flow (2026-12-22)
                "galerkin.buoyant_flow:solve_buoyant_flow": _buoyant_flow,
                # 2D low-Mach buoyant flow (2026-12-23)
                "galerkin.low_mach_buoyant_flow:solve_low_mach_buoyant_flow": _low_mach_buoyant_flow,
                # temperature laws of the 2D buoyant flow (2026-12-23)
                "galerkin.property_laws:SutherlandLaw": _sutherland_law,
                "galerkin.property_laws:SutherlandLaw.values": lambda: _sutherland_law_method("values"),
                "galerkin.property_laws:SutherlandLaw.slopes": lambda: _sutherland_law_method("slopes"),
                "galerkin.property_laws:TemperatureLaw.values": lambda: _temperature_law_method("values"),
                "galerkin.property_laws:TemperatureLaw.slopes": lambda: _temperature_law_method("slopes"),
                # 3D buoyant flow (2026-12-23)
                "galerkin.buoyant_flow3d:solve_buoyant_flow_3d": _buoyant_flow_3d,
                "galerkin.participating_radiation:solve_radiative_transfer": _radiative_transfer,
                "galerkin.participating_radiation:solve_conduction_radiation": _conduction_radiation,
                # 2D transient buoyant flow (2026-12-23)
                "galerkin.transient_buoyant_flow:solve_transient_buoyant_flow": _transient_buoyant_flow,
                "galerkin.transient_buoyant_flow:TransientBuoyantFlowConvergenceError": _transient_buoyant_flow_error,
                "galerkin.porous_flow:solve_darcy": _darcy,
                "galerkin.porous_flow:solve_transient_darcy": _transient_darcy,
                # 2D Richards equation (2026-12-23)
                "galerkin.richards:solve_richards": _richards,
                "galerkin.richards:solve_steady_richards": _steady_richards,
                # solutes in variably saturated flow (2026-12-24)
                "galerkin.richards_solute:solve_richards_solute": _richards_solute,
                "galerkin.richards_solute:Solute": _solute_record,
                "galerkin.richards:AtmosphericBoundary": _atmospheric_boundary,
                "galerkin.richards:VanGenuchtenMualem": _richards_soil("vg"),
                "galerkin.richards:ExponentialGardner": _richards_soil("gardner"),
                "galerkin.richards:VanGenuchtenMualem.water_content": _richards_soil("vg", "water_content"),
                "galerkin.richards:VanGenuchtenMualem.conductivity": _richards_soil("vg", "conductivity"),
                "galerkin.richards:VanGenuchtenMualem.capacity": _richards_soil("vg", "capacity"),
                "galerkin.richards:ExponentialGardner.water_content": _richards_soil("gardner", "water_content"),
                "galerkin.richards:ExponentialGardner.conductivity": _richards_soil("gardner", "conductivity"),
                "galerkin.richards:ExponentialGardner.capacity": _richards_soil("gardner", "capacity"),
                # 3D Richards equation (2026-12-24)
                "galerkin.richards3d:solve_richards_3d": _richards_3d,
                "galerkin.richards3d:solve_steady_richards_3d": _steady_richards_3d,
                "galerkin.poroelasticity:solve_poroelasticity": _poroelasticity,


                # 3D conjugate heat (2026-12-15)
                "galerkin.conjugate_heat3d:solve_conjugate_heat_3d": _conjugate_heat_3d,


                # 2D piezoelectricity (2026-12-07)
                "galerkin.piezoelectric:solve_piezoelectric": _piezoelectric,
                # 3D piezoelectricity (2026-12-15)
                "galerkin.piezoelectric3d:solve_piezoelectric_3d": _piezoelectric_3d,
                "galerkin.piezoelectric3d:solve_piezoelectric_modes_3d": _piezoelectric_modes_3d,
                "galerkin.piezoelectric3d:solve_piezoelectric_harmonic_3d": _piezoelectric_harmonic_3d,
                # Reissner-Mindlin plate (2026-12-15)
                "galerkin.mindlin_plate:solve_mindlin_plate": _mindlin_plate,
                # laminated plate (2026-12-15)
                "galerkin.moisture3d:solve_steady_moisture_3d": _moisture("solve_steady_moisture_3d"),
                "galerkin.moisture3d:solve_transient_moisture_3d": _moisture(
                    "solve_transient_moisture_3d", time=[0.0, 1e3], initial_relative_humidity=0.5),
                "galerkin.moisture3d:solve_hygrothermal_elasticity_3d": _moisture("solve_hygrothermal_elasticity_3d"),
                "galerkin.anisotropic_material:isotropic_elasticity_tensor": _anisotropic(
                    "isotropic_elasticity_tensor", youngs_modulus=1e9, poisson_ratio=0.3),
                "galerkin.anisotropic_material:orthotropic_elasticity_tensor": _anisotropic(
                    "orthotropic_elasticity_tensor", **_ELASTIC3),
                "galerkin.anisotropic_material:rotate_elasticity_tensor": _anisotropic(
                    "rotate_elasticity_tensor", elasticity_tensor=[[float(i == j) for j in range(6)] for i in range(6)],
                    orientation=[[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]),
                "galerkin.anisotropic_material:rotate_expansion_tensor": _anisotropic(
                    "rotate_expansion_tensor", linear_expansion_coefficient=[1e-6, 2e-6, 3e-6, 0.0, 0.0, 0.0],
                    orientation=[[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]),
                "galerkin.laminated_plate:solve_laminated_plate": _laminated_plate,
                "galerkin.laminated_plate:laminate_stiffness": _laminate_stiffness,
                "galerkin.laminated_plate:OrthotropicPly": _orthotropic_ply,
                "galerkin.laminated_plate:IsotropicPly": _isotropic_ply,
                # laminate failure (2026-12-23)
                "galerkin.laminate_failure:PlyStrength": _ply_strength,
                "galerkin.laminate_failure:laminate_ply_stresses": _laminate_ply_stresses,
                "galerkin.laminate_failure:recover_ply_stresses": _recover_ply_stresses,
                "galerkin.laminate_failure:progressive_failure": _progressive_failure,
                "galerkin.laminate_failure:solve_progressive_shell": _progressive_shell,
                "galerkin.laminate_crack_band:PlyFractureEnergy": _ply_fracture_energy,
                "galerkin.laminate_crack_band:solve_crack_band_shell": _crack_band_shell,
                "galerkin.shell_path:solve_laminated_shell_path": _shell_path,
                "galerkin.shell_path:imperfect_mesh": _imperfect_mesh,
                # curved shell (2026-12-15)
                # hexahedra (2026-12-23)
                "galerkin.hexahedra:solve_steady_heat_hex_3d": _steady_heat_hex_3d,
                "galerkin.slender_solid3d:cells_across": _cells_across,
                "galerkin.slender_solid3d:slender_solids": _slender_solids,
                "galerkin.hexahedra:solve_elasticity_hex_3d": _elasticity_hex_3d,
                "galerkin.hexahedra:solve_thermoelasticity_hex_3d": _thermoelasticity_hex_3d,
                "galerkin.hexahedra:solve_structural_modes_hex_3d": _structural_modes_hex_3d,
                "galerkin.hexahedra:displacement_gradients_hex_3d": _displacement_gradients_hex_3d,
                "galerkin.hexahedra:estimate_large_deflection_hex_3d": _large_deflection_hex_3d,
                "galerkin.shell:solve_shell": _shell,
                "galerkin.shell:planar_shell_mesh": _planar_shell_mesh,
                "galerkin.shell:solve_laminated_shell": _laminated_shell,
                "galerkin.plate_shell_modes:solve_plate_modes": _plate_modes,
                "galerkin.plate_shell_modes:solve_laminated_plate_modes": _laminated_plate_modes,
                "galerkin.plate_shell_modes:solve_shell_modes": _shell_modes,
                "galerkin.plate_shell_modes:solve_laminated_shell_modes": _laminated_shell_modes,
                "galerkin.plate_shell_buckling:solve_plate_buckling": _plate_buckling,
                "galerkin.plate_shell_buckling:solve_laminated_plate_buckling": _laminated_plate_buckling,
                "galerkin.plate_shell_buckling:solve_shell_buckling": _shell_buckling,
                "galerkin.plate_shell_buckling:solve_laminated_shell_buckling": _laminated_shell_buckling,
                # 3D frames (2026-12-22)
                "galerkin.frame3d:solve_frame_3d": _frame_static,
                "galerkin.frame3d:solve_frame_3d_nonlinear": _frame_nonlinear,
                "galerkin.frame3d:solve_frame_modes_3d": _frame_modes,
                "galerkin.frame3d:solve_frame_buckling_3d": _frame_buckling,
                "galerkin.frame3d:Member": _frame_member,
                "galerkin.frame3d:solve_frame_plastic_3d": _frame_plastic,
                "galerkin.frame3d:plastic_moments": _frame_plastic_moments,
                "galerkin.frame3d:rectangle_section": _frame_rectangle,
                "galerkin.frame3d:circle_section": _frame_circle,
                "galerkin.frame3d:tube_section": _frame_tube,
                "galerkin.frame3d:i_section": _frame_i,
                "galerkin.frame3d:general_section": _frame_general,
                # 2D transient Navier–Stokes (2026-12-07)
                "galerkin.transient_navier_stokes:solve_transient_navier_stokes": _transient_navier_stokes,
                "galerkin.magnetostatics:incremental_inductance_matrix": _incremental_inductance,
                "galerkin.magnetostatics:magnetic_force": _magnetic_force,
                "galerkin.magnetostatics:MagnetostaticsResult.magnetic_force": _magnetic_force_method,
                "galerkin.magnetostatics:AxisymmetricMagnetostaticsResult.magnetic_force": _axisymmetric_magnetic_force_method,
                "galerkin.magnetostatics:FrohlichBH": _frohlich,
                "galerkin.magnetostatics:BHCurve": _bh_curve,
                "galerkin.magnetostatics:MagnetostaticsConvergenceError": _magnetostatics_convergence_error,


                # axisymmetric eddy currents (2026-12-07)
                "galerkin.eddy_current_axisymmetric:coil_impedance_matrix": _coil_impedance,
                "galerkin.eddy_current_axisymmetric:solve_axisymmetric_eddy_current": _axisymmetric_eddy,
                "galerkin.induction_heating:solve_steady_induction_heat": _induction_heat,
                # 2D transient eddy currents (2026-12-20)
                "galerkin.transient_eddy_current:solve_transient_eddy_current": _transient_eddy,
                "galerkin.transient_eddy_current:solve_transient_axisymmetric_eddy_current":
                    _transient_axisymmetric_eddy,
                # circuits coupled to 2D transient eddy currents (2026-12-22)
                "galerkin.circuit_eddy_current:Resistor": _circuit_element("Resistor", resistance=1.0),
                "galerkin.circuit_eddy_current:Inductor": _circuit_element("Inductor", inductance=1.0),
                "galerkin.circuit_eddy_current:Capacitor": _circuit_element("Capacitor", capacitance=1.0,
                                                                            electric_potential=0.5),
                "galerkin.circuit_eddy_current:VoltageSource": _circuit_element("VoltageSource",
                                                                                electric_potential=1.0),
                "galerkin.circuit_eddy_current:CurrentSource": _circuit_element("CurrentSource", current=1.0),
                "galerkin.circuit_eddy_current:Diode": _circuit_element("Diode", resistance=1.0, blocking_resistance=2.0,
                                                                        electric_potential=0.5),
                "galerkin.circuit_eddy_current:Switch": _circuit_element("Switch", resistance=1.0,
                                                                         blocking_resistance=2.0, time=[0.0]),
                "galerkin.circuit_eddy_current:solve_circuit_eddy_current": _circuit_eddy,
                "galerkin.circuit_eddy_current:solve_circuit_axisymmetric_eddy_current": _circuit_axisymmetric_eddy,
                # 2D rotating machine (2026-12-21)
                "galerkin.rotating_machine:solve_rotating_machine": _rotating_machine,
                "galerkin.rotating_machine:solve_rotating_machine_static": _rotating_machine_static,
                "galerkin.circuit_rotating_machine:solve_circuit_rotating_machine": _circuit_rotating_machine,
                # thin-film flow (2026-12-23)
                "galerkin.thin_film:solve_liquid_film": _film_liquid,
                "galerkin.thin_film:solve_transient_liquid_film": _film_supply,
                "galerkin.thin_film:solve_gas_film": _film_gas,
                "galerkin.thin_film:solve_squeeze_film": _film_squeeze,
                "galerkin.thin_film:film_resultant": _film_resultant,
                # elastohydrodynamic line contact (2026-12-23)
                "galerkin.elastohydrodynamic:solve_line_contact": _line_contact,
                "galerkin.elastohydrodynamic:solve_point_contact": _point_contact,
                "galerkin.elastohydrodynamic:BarusViscosity": _barus_viscosity,
                "galerkin.elastohydrodynamic:RoelandsViscosity": _roelands_viscosity,
                "galerkin.elastohydrodynamic:solve_thermal_line_contact": _thermal_line_contact,
                "galerkin.elastohydrodynamic:OilHeat": _oil_heat,
                "galerkin.elastohydrodynamic:BodyHeat": _body_heat,
                # 2D electrochemistry (2026-12-22)
                "galerkin.electrochemistry:Species": _ec_species,
                # lithium-ion P2D cell (2026-12-24)
                "galerkin.lithium_ion:Electrode": _li_electrode,
                "galerkin.lithium_ion:Separator": _li_separator,
                "galerkin.lithium_ion:Electrolyte": _li_electrolyte,
                "galerkin.lithium_ion:Cell": _li_cell,
                "galerkin.lithium_ion:solve_constant_current_discharge": _li_discharge,
                "galerkin.electrochemistry:ElectrodeReaction": _ec_reaction,
                "galerkin.electrochemistry:ElectrolyteBulk": _ec_bulk,
                "galerkin.electrochemistry:PorousElectrode": _ec_porous,
                "galerkin.electrochemistry:PorousMedium": _ec_medium,
                "galerkin.electrochemistry:solve_secondary_current_distribution": _ec_secondary,
                "galerkin.electrochemistry:solve_tertiary_current_distribution": _ec_tertiary,
                "galerkin.species_transport:DilutedSpecies": _st_species,
                "galerkin.species_transport:ArrheniusRateConstant": _st_arrhenius,
                "galerkin.species_transport:MassActionReaction": _st_reaction,
                "galerkin.species_transport:MassTransfer": _st_transfer,
                "galerkin.species_transport:solve_species_transport": _st_solve,
                "galerkin.species_transport:species_transport_residual": _st_residual,
                "galerkin.species_transport3d:solve_species_transport_3d": _st3_solve,
                # 2D level set and two-phase flow (2026-12-21)
                "galerkin.level_set:advect_level_set": _advect_level_set,
                "galerkin.level_set:redistance_level_set": _redistance_level_set,
                "galerkin.level_set:solve_two_phase_flow": _two_phase_flow,
                "galerkin.semiconductor:solve_drift_diffusion": _drift_diffusion,
                "galerkin.compressible_flow:solve_compressible_flow_2d": _compressible_flow,
                "galerkin.compressible_flow:IdealGas": _ideal_gas,
                "galerkin.compressible_flow:SupersonicInflow": _supersonic_inflow,
                "galerkin.compressible_flow:SubsonicInflow": _subsonic_inflow,
                "galerkin.compressible_flow:SubsonicVelocityInflow": _subsonic_velocity_inflow,
                "galerkin.compressible_flow:SubsonicMassFluxInflow": _subsonic_mass_flux_inflow,
                "galerkin.compressible_flow:SubsonicOutflow": _subsonic_outflow,
                "galerkin.compressible_flow:Periodic": _periodic,
                "galerkin.compressible_flow:NoSlipWall": _no_slip_wall,
                "galerkin.compressible_flow:ConstantTransport": _constant_transport,
                "galerkin.compressible_flow:SutherlandTransport": _sutherland_transport,
                # 3D induction heating (2026-12-19)
                "galerkin.induction_heating3d:induction_loss_density_3d": _induction_loss_density_3d,
                "galerkin.induction_heating3d:induction_current_density_3d": _induction_current_density_3d,
                "galerkin.induction_heating3d:induction_flux_density_3d": _induction_flux_density_3d,
                "galerkin.induction_heating3d:solve_steady_induction_heat_3d": _induction_heat_3d,
                "galerkin.induction_heating3d:solve_steady_temperature_induction_heat_3d": _temperature_induction_heat_3d,
                "galerkin.induction_heating3d:InductionConvergenceError": _induction_convergence_error,
                # L3 commit 11b: the public mode functions (the others take no quantity)
                "galerkin.waveguide:solve_waveguide_modes": _waveguide_modes,
                # shape-derivative follow-up 4 (2026-11-21): the branch slopes of degenerate modes
                "galerkin.waveguide:degenerate_branch_derivatives": _degenerate_branches,
                "galerkin.waveguide:ModalPML": _modal_pml,
                "galerkin.waveguide:Bend": _bend,
                # stress-optic modes (2026-12-16)
                "galerkin.stress_optic:photoelastic_permittivity": _photoelastic_permittivity,
                "galerkin.stress_optic:solve_stress_optic_modes": _stress_optic_modes,
                # L3 commit 12: the public cavity functions in SI
                "galerkin.cavity:solve_cavity_box": _cavity_box,
                "galerkin.cavity:solve_cavity": _cavity,
                "galerkin.material_cavity:CavityMaterialRegion": _material_region,
                "galerkin.material_cavity:solve_material_cavity_box": _material_cavity_box,
                "galerkin.material_cavity:solve_material_cavity": _material_cavity,
                # panel API (2026-11-26): the public panel solvers in SI (box_size is their one quantity)
                **{f"galerkin.panel_electrostatics:{name}": case for name, case in _PANEL_CASES.items()},
                # axisymmetric H_phi inductance (2026-12-07)
                "galerkin.axisymmetric_inductance:solve_axisymmetric_inductance": _axisymmetric_inductance,
                # axisymmetric TM0 (2026-12-07)
                "galerkin.axisymmetric_tm0:solve_axisymmetric_tm0": _axisymmetric_tm0,
                # reduced-model TM0 sweeps (2026-12-15)
                "galerkin.axisymmetric_tm0:sweep_axisymmetric_tm0": _axisymmetric_tm0_sweep,
                "galerkin.axisymmetric_tm0:AxisymmetricTM0SweepResult.evaluate": _axisymmetric_tm0_sweep_evaluate}


@pytest.fixture(scope="module")
def rules():
    return api_scan.load_rules()


def test_public_parameters_match_the_allowlist(rules):
    problems = api_scan.allowlist_problems(PACKAGE, ALLOWLIST, rules)
    assert not problems, "\n".join(problems)


def test_allowlist_is_canonical_and_never_grows():
    problems = api_scan.allowlist_format_problems(PACKAGE, ALLOWLIST)
    assert not problems, "\n".join(problems)


def test_galerkin_allowlist_is_empty_and_its_clauses_apply(rules):
    # P3-3 at L3 commit 13: no galerkin entry is left and none may be added, so every scanned public module is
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


def test_public_names_are_not_kernel_names(rules):
    # galerkin.kernels exists since L2 commit 4: the public names and objects are disjoint from its own (D7).
    problems = api_scan.kernel_disjointness(PACKAGE, rules)
    assert problems is not None and importlib.util.find_spec("galerkin.kernels") is not None
    assert not problems, "\n".join(problems)


# L2 commit 4 (Appendix D, D21): the top-level assembly and solve kernels and the physics modules' helpers left
# the public API for the internal galerkin.kernels, which re-exports them unchanged from their modules.
MOVED_TOP_LEVEL = {"assembly": ["assemble_stiffness", "assemble_mass", "assemble_boundary_mass", "assemble_load"],
                   "assembly3d": ["tet_gradients", "assemble_stiffness_3d", "assemble_mass_3d"],
                   "solver": ["solve_dirichlet"],
                   # L3 commit 11 (Appendix D): the em kernels; simcase's em.modes2d calls them (route K, D1)
                   "edge": ["assemble_curlcurl", "assemble_edge_mass", "assemble_edge_grad", "eval_edge_field"],
                   "edge3d": ["assemble_curlcurl_3d", "assemble_edge_mass_3d", "assemble_edge_grad_3d",
                              "eval_edge_field_3d"],
                   "waveguide": ["solve_modes", "assemble_mode_system"],
                   "pml": ["radial_pml_coeffs"],
                   "mode_overlap": ["vector_power", "vector_cross_power", "vector_field_overlap", "normalize_vector",
                                    "coupling_efficiency", "confinement_factor", "overlap_matrix", "centroid_field",
                                    "interpolate_vector_field", "effective_area", "scalar_power", "scalar_overlap",
                                    "normalize_scalar", "scalar_coupling_efficiency", "scalar_confinement_factor",
                                    "scalar_effective_area"]}
MOVED_HELPERS = {"elasticity": ["lame", "constitutive", "element_materials", "element_constitutive",
                                "stiffness_and_stress", "stress_of", "body_load", "check_solution", "displacement",
                                "at_fixed", "vector_stiffness"],
                 "thermoelasticity": ["verify_snapshot", "thermal_coefficient", "physical_energy"],
                 "thermal": ["scalar_boundary_system"], "thermal3d": ["source_load_3d", "dirichlet_from_faces"],
                 "materials": ["region_property"],
                 "shape": ["solve_steady_heat_moving", "solve_transient_heat_moving", "solve_steady_electric_moving",
                           "solve_elasticity_moving", "solve_thermoelasticity_moving",
                           "solve_steady_thermoelasticity_moving"],
                 # L3 commit 11: the internal galerkin.mode_coordinates was never public (no removed name; its
                 # module name is also bound on galerkin once imported)
                 "mode_coordinates": ["mode_coordinates", "scalar_coordinate_system", "solve_scalar_coordinates"]}
MOVED_HELPERS["core.checks"] = ["uniform_step"]                  # never moved: always in galerkin.core
MOVED_HELPERS["core.solve"] = ["spd_splu"]                       # likewise
NEVER_PUBLIC = {"region_property", "uniform_step", "spd_splu", *MOVED_HELPERS["mode_coordinates"]}
# names that galerkin.kernels added later and no public module ever held: kernel name -> (module, name there)
ADDED = {**{name: ("galerkin._thermal_buckling3d", name) for name in (
             "BucklingScreen", "BucklingTooLarge", "highest_strain", "lowest_modulus", "thermal_buckling", "thin_parts")},
         "p2_space": ("galerkin._p2_geometry", "space"), "p2_local_edges": ("galerkin._p2_geometry", "LOCAL_EDGES"),
         "cut_along_interfaces_3d": ("galerkin._interior_interfaces3d", "cut"),
         "linear_frame_is_enough": ("galerkin._frame_second_order", "linear_is_enough"),
         "flow_inertia": ("galerkin._flow_inertia", "flow_inertia"),
         "last_step_heat_3d": ("galerkin._last_step_heat3d", "last_step_heat_3d"),
         "fsi_sudden_start": ("galerkin._fsi_time_step", "sudden_start"),
         "NodalLoad": ("galerkin._elasticity3d", "NodalLoad"),
         "WallForce": ("galerkin._fluid_load3d", "WallForce"),
         "wall_force_3d": ("galerkin._fluid_load3d", "wall_force_3d"),
         "frame_moments_lack": ("galerkin._frame_second_order", "moments"),
         "conductors_alone": ("galerkin._electrostatics3d_shared", "conductors_alone"),
         "node_factor_counts": ("galerkin._elimination", "node_factor_counts"),
         "out_of_memory": ("galerkin.core.solve", "out_of_memory"),
         "modes_factor_count": ("galerkin._structural_eigen", "modes_factor_count"),
         "buckles_below": ("galerkin.plate_shell_buckling", "buckles_below"),
         "estimated_load_factor": ("galerkin.plate_shell_buckling", "estimated_load_factor"),
         "face_wrinkling": ("galerkin._face_wrinkling", "face_wrinkling"),
         "layer_shear_effect": ("galerkin._layer_shear", "layer_shear_effect"),
         "plate_mesh_error": ("galerkin._plate_mesh_error", "mesh_error"),
         "plate_output_error": ("galerkin._plate_mesh_error", "output_error"),
         "connected_large_deflection": ("galerkin._connected_large_deflection", "connected_large_deflection"),
         "StressJumps": ("galerkin._connected_error", "StressJumps"),
         "solve_connected_keeping": ("galerkin.structural_connections3d", "solve_connected_keeping"),
         "second_order_frame": ("galerkin._frame_second_order", "second_order"),
         "patch_elements": ("galerkin._contact_patch", "patch_elements"),
         "one_blas_thread": ("galerkin.core.blas_threads", "one_blas_thread"),
         "KeptFactors": ("galerkin.core.kept_factor", "KeptFactors"),
         "keeping_factors": ("galerkin.core.kept_factor", "keeping_factors"),
         "blas_threads_of_before": ("galerkin.core.blas_threads", "blas_threads_of_before")}


HEAT_KERNELS = {"scalar_boundary_system", "source_load_3d", "dirichlet_from_faces"}
# L2 commit 8: the mechanics helpers and the moving-mesh solves left the clean modules for the package-private
# galerkin._mechanics_kernels and galerkin._moving
DEFINING = {**{n: "galerkin._heat_kernels" for n in HEAT_KERNELS},
            **{n: "galerkin._mechanics_kernels" for n in MOVED_HELPERS["elasticity"] + MOVED_HELPERS["thermoelasticity"]},
            **{n: "galerkin._moving" for n in MOVED_HELPERS["shape"]},
            # L3 commit 11: galerkin.waveguide is the public mode module; its kernels moved to a package-private one
            **{n: "galerkin._waveguide_kernels" for n in MOVED_TOP_LEVEL["waveguide"]}}


def test_kernels_reexport_the_moved_names_unchanged(rules):
    import galerkin
    import galerkin.kernels as kernels
    moved = {**MOVED_TOP_LEVEL, **MOVED_HELPERS}
    assert sorted(kernels.__all__) == sorted([n for names in moved.values() for n in names] + list(ADDED))
    for name, (module, original) in ADDED.items():
        assert getattr(kernels, name) is getattr(importlib.import_module(module), original), name
        assert not hasattr(galerkin, name), name
    for module, names in moved.items():
        for name in names:
            # L2 commits 6 and 8: the heat and mechanics helpers and the moving-mesh solves moved to package-private
            # modules (the clean modules hold no removed name); galerkin.kernels re-exports them from there
            defining = importlib.import_module(DEFINING.get(name, f"galerkin.{module}"))
            assert getattr(kernels, name) is getattr(defining, name), name
    for name in (n for names in MOVED_TOP_LEVEL.values() for n in names):
        assert name not in galerkin.__all__ and not hasattr(galerkin, name), name
    public = {n for m in rules.public[PACKAGE] for n in api_scan.public_names(importlib.import_module(m))}
    assert not public & set(kernels.__all__)
    removed = {r.name for r in rules.removed if r.package == PACKAGE and r.kind == "name"}
    # galerkin.materials and galerkin.mode_coordinates were never public
    assert removed == set(kernels.__all__) - NEVER_PUBLIC - set(ADDED)
    assert "galerkin.kernels" in rules.internal[PACKAGE]


#: spec 4.3: the public mode functions and spec objects, defined in galerkin.waveguide and re-exported at the top level
PUBLIC_MODE_NAMES = {"solve_waveguide_modes", "WaveguideModes", "ModalPML", "Bend", "mode_power", "cross_power",
                     "field_overlap", "mode_coupling_efficiency", "mode_confinement_factor", "mode_effective_area"}


def test_public_mode_names_are_hosted_by_waveguide_and_re_exported(rules):
    import galerkin
    import galerkin.kernels as kernels
    import galerkin.waveguide as waveguide
    assert PUBLIC_MODE_NAMES <= set(waveguide.__all__) and PUBLIC_MODE_NAMES <= set(galerkin.__all__)
    for name in PUBLIC_MODE_NAMES:
        assert getattr(galerkin, name) is getattr(waveguide, name), name
        assert getattr(waveguide, name).__module__ == "galerkin.waveguide", name
        assert not hasattr(kernels, name), name                     # D7: distinct names ...
    for name in kernels.__all__:
        assert all(getattr(kernels, name) is not getattr(waveguide, n) for n in waveguide.__all__), name  # ... objects


def test_star_import_gives_the_public_names():
    namespace = {}
    exec("from galerkin import *", namespace)
    names = set(namespace) - {"__builtins__"}
    # 78 before L2 commit 4: its 8 kernels left, and so did the submodules assembly3d and solver, which the
    # top-level imports no longer bind. 68 before L3 commit 11a: its 27 em kernels left, and so did the
    # submodules assembly, mode_overlap, pml and waveguide, which the top-level imports no longer bind (37).
    # L3 commit 11b adds the 10 public mode names and binds assembly, mode_overlap and waveguide again
    # (mode_coordinates too, which is not listed: its name is a kernel's).
    # Axisymmetric electrostatics, the quadratic solid mesh and the curved one each add one public type; so does
    # RoundSurfaceWarning, the warning of a mesh file.
    assert len(names) == 54 and {
        "Mesh", "QuadraticMesh3D", "CurvedMesh3D", "AxisymmetricElectrostaticsResult", "EdgeSpace", "EdgeSpace3D", "core", "edge", "waveguide"
    } <= names
    assert PUBLIC_MODE_NAMES <= names and "mode_coordinates" not in names
    assert not names & {"assemble_stiffness", "solve_dirichlet", "tet_gradients", "assembly3d", "solver", "kernels"}
    assert not names & {n for k in ("edge", "edge3d", "waveguide", "pml", "mode_overlap") for n in MOVED_TOP_LEVEL[k]}
