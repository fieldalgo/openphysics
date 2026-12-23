# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of the flow residual-scale registration (S1): one dimensionless problem per solver, solved at several unit
scalings (L m, U m/s, mu Pa s, with rho = Re mu / (U L), Re = 100), compared as u / U and p / (rho U^2).

The scalings and cases were registered before the product change. The bounds the tests assert (direct 1e-12,
gmres 1e-9 against the gmres reference) were set after a prototype was seen (amendment 1, item 1).
"""
import numpy as np

import level_set_cases
import stokes_cases
import test_stokes3d
import test_transient_navier_stokes3d_gmres as gmres_cases
from galerkin.level_set import solve_two_phase_flow
from galerkin.mesh3d import box_mesh
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.transient_navier_stokes import solve_transient_navier_stokes
from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d

RE = 100.0
REFERENCE = (1.0, 1.0, 1e-2)
SCALINGS = [REFERENCE, (1.0, 1.0, 1e-6), (1.0, 1.0, 1e-9), (1e-3, 1e-2, 1e3), (1e3, 1.0, 1e-4)]
STEADY_2D_EXTRA = (1e3, 1.0, 1e-7)
MASS_UNITS = [1.0, 1e-4, 1e-7, 1e4]          # the transient 3D gmres K case: rho, mu and traction times k
FACES = ("x0", "x1", "y0", "y1", "z0", "z1")
DIRECT, GMRES = 1e-12, 1e-9
PROMISE = {"steady": 1e-7, "transient": 1e-8}


def density(scaling):
    length, speed, mu = scaling
    return RE * mu / (speed * length)


def _lid2d(length, speed, timed=False):
    def lid(x, y, *t):
        return np.stack([speed * 16 * (x / length) ** 2 * (1 - x / length) ** 2, 0 * x], axis=-1)
    walls = {"top": lid, "bottom": (0.0, 0.0), "left": (0.0, 0.0), "right": (0.0, 0.0)}
    return walls


def _lid3d(length, speed, timed=False):
    def lid(x, *t):
        s = x / length
        return np.column_stack([speed * 16 * s[:, 0] * (1 - s[:, 0]) * s[:, 2] * (1 - s[:, 2]), 0 * s[:, 0],
                                0 * s[:, 0]])
    return {f: lid if f == "y1" else (0.0, 0.0, 0.0) for f in FACES}


def steady2d(scaling, **kw):
    length, speed, mu = scaling
    mesh = stokes_cases.box_mesh(length, length, 16, 16)
    return solve_navier_stokes(mesh, mass_density=density(scaling), dynamic_viscosity=mu,
                               prescribed_velocity=_lid2d(length, speed), **kw)


def steady3d(scaling, solver="direct", **kw):
    length, speed, mu = scaling
    mesh = test_stokes3d.split_locked(box_mesh(length, length, length, 6, 6, 6), FACES)
    return solve_navier_stokes_3d(mesh, mass_density=density(scaling), dynamic_viscosity=mu,
                                  prescribed_velocity=_lid3d(length, speed), solver=solver, **kw)


def gmres_counts():
    """The GMRES iterations of each linear solve of the last steady 3D gmres solve (Stokes start first)."""
    from galerkin import navier_stokes3d
    return [navier_stokes3d.LAST.get("gmres_start_iterations")] + list(navier_stokes3d.LAST.get("gmres_iterations") or [])


def same_counts(counts, reference):
    """Amendment 3, R3: the same number of linear solves, each within one GMRES iteration of the reference's."""
    return len(counts) == len(reference) and all(abs(a - b) <= 1 for a, b in zip(counts, reference))


def transient2d(scaling):
    length, speed, mu = scaling
    mesh = stokes_cases.box_mesh(length, length, 12, 12)
    return solve_transient_navier_stokes(mesh, mass_density=density(scaling), dynamic_viscosity=mu,
                                         time=np.linspace(0.0, 0.3 * length / speed, 4),
                                         initial_velocity=lambda x, y: np.zeros(np.shape(x) + (2,)),
                                         prescribed_velocity=_lid2d(length, speed))


def transient3d(scaling):
    length, speed, mu = scaling
    mesh = test_stokes3d.split_locked(box_mesh(length, length, length, 4, 4, 4), FACES)
    return solve_transient_navier_stokes_3d(mesh, mass_density=density(scaling), dynamic_viscosity=mu,
                                            time=np.linspace(0.0, 0.3 * length / speed, 4),
                                            initial_velocity=lambda x: np.zeros((len(x), 3)),
                                            prescribed_velocity=_lid3d(length, speed))


def channel_k(k, solver):
    """The channel start-up K of test_transient_navier_stokes3d_gmres with rho, mu and the tractions times k."""
    mesh, kw = gmres_cases._k()
    kw = dict(kw, mass_density=kw["mass_density"] * k, dynamic_viscosity=kw["dynamic_viscosity"] * k)
    kw["traction"] = {tag: (lambda f: (lambda x, t: k * f(x, t)))(f) for tag, f in kw["traction"].items()}
    return solve_transient_navier_stokes_3d(mesh, solver=solver, **kw)


def two_phase(scaling):
    length, speed, mu = scaling
    rho = density(scaling)
    mesh = level_set_cases.crossed_mesh(20, 20, length, length)
    return solve_two_phase_flow(mesh, time=np.linspace(0.0, 0.3 * length / speed, 4),
                                initial_level_set=lambda x, y: np.hypot(x - 0.5 * length, y - 0.4 * length)
                                - 0.2 * length,
                                mass_density=(rho, 2 * rho), dynamic_viscosity=(mu, 3 * mu), surface_tension=0.0,
                                prescribed_velocity=_lid2d(length, speed))


def differences(result, reference, scaling, reference_scaling=REFERENCE, pressure_unit=None):
    """(velocity, pressure) max differences of u / U and p / (rho U^2), relative to the reference's maxima."""
    _length, speed, _mu = scaling
    ref_speed = reference_scaling[1]
    rho, ref_rho = density(scaling), density(reference_scaling)
    if pressure_unit is not None:
        rho, ref_rho = pressure_unit
    u, u0 = np.asarray(result.velocity) / speed, np.asarray(reference.velocity) / ref_speed
    p, p0 = np.asarray(result.pressure) / (rho * speed ** 2), np.asarray(reference.pressure) / (ref_rho * ref_speed ** 2)
    return (float(np.max(np.abs(u - u0)) / np.max(np.abs(u0))), float(np.max(np.abs(p - p0)) / np.max(np.abs(p0))))


def final_residual(result):
    residuals = result.newton_residuals
    return float(residuals[-1]) if len(residuals) else 0.0
