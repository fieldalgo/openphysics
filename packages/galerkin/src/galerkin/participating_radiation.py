# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Thermal radiation in absorbing, emitting and scattering media, planar 2D and steady, alone or with conduction.

Grey medium of refractive index 1 with isotropic scattering between diffuse grey opaque walls. **Glass has a
refractive index near 1.5 and emits about 2.25 times as much: this module does not cover it.** Two methods:
``method="p1"``, the P1 approximation (a diffusion equation for the incident radiation, poor in thin media and
near walls), and ``method="discrete-ordinates"``, linear discontinuous elements along the directions of an
``AngularQuadrature``, whose error at fixed directions (ray effects) no mesh refinement removes.
Equations, limits and measured errors: docs/packages/galerkin/participating_radiation.md.

SI units, NumPy values only. The medium is the whole mesh and every exterior edge is a wall or a symmetry line.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
import warnings

import numpy as np
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.sparse import block_array, coo_array, diags_array
from scipy.sparse.linalg import splu

from ._heat_kernels import scalar_boundary_system as _scalar_boundary_system
from ._heat_newton import HeatNewtonError
from ._p2_boundary import expand_tags
from ._participating_inputs import (AngularQuadrature, check_method, medium_boundary, medium_coefficients,
                                    refuse_on_symmetry)
from ._participating_transfer import (BLACK, ISOTROPIC, Diffusion, DiffusionPreconditioner, GmresError, Mesh2,
                                      Transport, gmres, isolated_cells)
from ._public import ResultSurface, outward_from_inward, refuse_text
from .core import kernels
from .core.boundary import scalar_boundary_samples
from .core.checks import finite_scalar, readonly_copy, real_array, refuse_live
from .core.loads import source_load
from .core.triangles import triangle_geometry
from .materials import is_per_region, region_property

__all__ = ["AngularQuadrature", "ConductionRadiationResult", "GmresError", "HeatNewtonError",
           "ParticipatingRadiationWarning", "RadiativeTransferResult", "solve_conduction_radiation",
           "solve_radiative_transfer"]

MAX_NEWTON = 50
MAX_HALVINGS = 30
TOLERANCE = 1e-12
NEWTON_TOLERANCE = 1e-8
#: sqrt(3 kappa beta) h above which the mesh is called coarse: at 0.38 a square's corner flux is still 3% off
LAYER_LIMIT = 0.3
#: above this normalized residual the coupled solve is far from its solution: it solves the radiation loosely, and
#: discrete ordinates start from the P1 solution instead of from conduction alone
FAR = 1e-2


class ParticipatingRadiationWarning(UserWarning):
    """The method or the mesh is outside the range where the result can be trusted, or a value is negative.

    ``topic`` says which: "thin" (P1 in a thin medium), "layer" (cells coarse for the boundary layers) or
    "negative" (a negative incident radiation or emissive power).
    """

    def __init__(self, message, topic=None):
        super().__init__(message)
        self.topic = topic


@dataclass
class RadiativeTransferResult(ResultSurface):
    """Radiation field of ``solve_radiative_transfer``; rates are per metre of depth.

    ``temperature`` (N,) K is the given one, or in radiative equilibrium the medium's (NaN at a node whose
    emissive power is negative); at a wall it differs from the wall's temperature. ``incident_radiation``
    (N,) W/m^2 is the integral of the intensity over all directions, the area-weighted mean of the
    ``element_incident_radiation`` (M, 3) at the triangles' corners, and ``emissive_power`` (N,) sigma T^4.
    ``radiative_heat_flux`` (M, 2) W/m^2 is the mean over each triangle. ``radiative_heat_source_density``
    (M,) W/m^3 is the mean heat the medium gives to the radiation, absorption_coefficient (4 sigma T^4 - G).
    ``wall_edges`` (E, 2) nodes with ``wall_tags``, ``wall_edge_length`` (E,) m and
    ``wall_radiative_heat_flux`` (E, 2) W/m^2 at their two ends, absorbed minus emitted;
    ``wall_radiative_heat_rate_per_depth`` (N,) W/m is its nodal integral:
    **positive into the wall**, the opposite sign of ``outward_radiative_heat_rate_per_depth`` of
    ``galerkin.thermal``. ``minimum_incident_radiation`` is the smallest corner value and
    ``negative_node_count`` the number of nodes that a negative corner value, or in equilibrium a negative
    emissive power, touches: nothing is clipped. ``gmres_iterations`` counts the sweeps (0 for P1).
    """

    temperature: np.ndarray
    emissive_power: np.ndarray
    incident_radiation: np.ndarray
    element_incident_radiation: np.ndarray
    radiative_heat_flux: np.ndarray
    radiative_heat_source_density: np.ndarray
    wall_edges: np.ndarray
    wall_tags: tuple
    wall_edge_length: np.ndarray
    wall_radiative_heat_flux: np.ndarray
    wall_radiative_heat_rate_per_depth: np.ndarray
    minimum_incident_radiation: float
    negative_node_count: int
    method: str
    gmres_iterations: int

    UNITS = MappingProxyType({
        "temperature": "K", "emissive_power": "W/m^2", "incident_radiation": "W/m^2",
        "element_incident_radiation": "W/m^2", "radiative_heat_flux": "W/m^2",
        "radiative_heat_source_density": "W/m^3", "wall_edge_length": "m", "wall_radiative_heat_flux": "W/m^2",
        "wall_radiative_heat_rate_per_depth": "W/m", "minimum_incident_radiation": "W/m^2"})

    def wall_rate(self, tag):
        """Net radiation into the wall ``tag`` in W per metre of depth."""
        rows = [i for i, name in enumerate(self.wall_tags) if name == tag]
        if not rows:
            raise ValueError(f"{tag!r} is not a wall of this result")
        return float(self.wall_edge_length[rows]@self.wall_radiative_heat_flux[rows].mean(axis=1))


@dataclass
class ConductionRadiationResult(RadiativeTransferResult):
    """``RadiativeTransferResult`` of ``solve_conduction_radiation`` with the heat balance of the medium.

    ``conductive_heat_flux`` (M, 2) W/m^2 is -k grad T. The nodal rates (N,) W/m are those of
    ``galerkin.thermal``: ``generated``, ``reaction`` (positive injects heat, at prescribed nodes),
    ``outward_prescribed`` and ``outward_convective``. ``newton_residuals`` are normalized.
    """

    conductive_heat_flux: np.ndarray = None
    generated_heat_rate_per_depth: np.ndarray = None
    reaction_heat_rate_per_depth: np.ndarray = None
    outward_prescribed_heat_rate_per_depth: np.ndarray = None
    outward_convective_heat_rate_per_depth: np.ndarray = None
    newton_residuals: tuple = ()

    UNITS = MappingProxyType({**RadiativeTransferResult.UNITS, "conductive_heat_flux": "W/m^2",
                              "generated_heat_rate_per_depth": "W/m", "reaction_heat_rate_per_depth": "W/m",
                              "outward_prescribed_heat_rate_per_depth": "W/m",
                              "outward_convective_heat_rate_per_depth": "W/m"})


def _warn(topic, message):
    warnings.warn(ParticipatingRadiationWarning(message, topic), stacklevel=4)


def _setup(mesh, absorption, scattering, walls, symmetry, method, quadrature, *, with_temperature, layers):
    method, quadrature = check_method(method, quadrature)
    p, t, area, _boundary, _count, labels = triangle_geometry(mesh)
    kappa, sigma = medium_coefficients(mesh, absorption, scattering, method)
    boundary = medium_boundary(mesh, p, t, walls, symmetry, with_temperature=with_temperature,
                               directions=method != "p1")
    grid = Mesh2(p, t, area, boundary)
    beta = kappa+sigma
    path = 4*float(area.sum())/float(boundary.length.sum())
    thickness = float(beta@area)/float(area.sum())*path
    if method == "p1" and thickness < 1:
        _warn("thin", f"method='p1' in a thin medium: the mean extinction times the mean beam length is {thickness:.2g}, "
              "below 1, where the P1 approximation is poor; compare with method='discrete-ordinates'")
    if layers:
        x = p[grid.t]
        longest = np.max(np.hypot(*(np.roll(x, -1, axis=1)-x).transpose(2, 0, 1)), axis=1)
        cells = np.sqrt(3*kappa*beta)*longest
        if cells.max() > LAYER_LIMIT:
            _warn("layer", f"the cells are coarse for the radiation's boundary layers: sqrt(3 kappa beta) h reaches "
                  f"{cells.max():.3g}, above {LAYER_LIMIT}; mean wall fluxes are better than values near walls and "
                  "corners, which need finer cells there")
    return method, quadrature, p, t, area, labels, grid, kappa, sigma


def _power(temperature):
    return SIGMA*temperature**4


def _slope(temperature):
    return 4*SIGMA*temperature**3


def _lost(kappa, power, incident):
    """Net emission per volume."""
    return kappa*(4*power-incident)


def _marshak(grid, diffusion, incident, power_ends):
    """(walls, 2) P1 net flux into the walls."""
    return diffusion.coefficient[:, None]*(incident[grid.wall_edges]-4*power_ends)


def _gain(transport, irradiation, power_ends):
    """(walls, 2) discrete-ordinates net flux into the walls, absorbed minus emitted."""
    emitted = (transport.half_range/np.pi)[:, None]*power_ends
    return transport.mesh.emissivity[:, None]*(irradiation-emitted)


def _fields(grid, kappa, power_corners, incident_corners, flux_corners, gain, *, unknown, loss=None):
    if loss is None:
        loss = _lost(kappa, power_corners.reshape(-1, 3).mean(axis=1), incident_corners.reshape(-1, 3).mean(axis=1))
    minimum = float(incident_corners.min())
    touched = np.unique(grid.corner[incident_corners < 0])
    power = grid.nodal(power_corners)
    if unknown:
        touched = np.union1d(touched, np.flatnonzero(power < 0))
    if len(touched):
        _warn("negative", f"negative radiation at {len(touched)} of {grid.n} nodes: the smallest incident radiation is "
              f"{minimum:.3g} W/m^2 and the smallest emissive power {float(power.min()):.3g} W/m^2; nothing is "
              "clipped, refine the mesh there")
    tags = tuple(grid.boundary.tags[i] for i in grid.boundary.tag[:grid.boundary.walls])
    with np.errstate(invalid="ignore"):
        temperature = np.where(power >= 0, (np.abs(power)/SIGMA)**0.25, np.nan)
    return dict(temperature=temperature, emissive_power=power, incident_radiation=grid.nodal(incident_corners),
                element_incident_radiation=incident_corners.reshape(-1, 3), radiative_heat_flux=flux_corners,
                radiative_heat_source_density=loss, wall_edges=grid.wall_edges.copy(), wall_tags=tags,
                wall_edge_length=grid.wall_length.copy(),
                wall_radiative_heat_flux=gain, wall_radiative_heat_rate_per_depth=grid.wall_load(
                    np.ones(len(gain)), gain),
                minimum_incident_radiation=minimum, negative_node_count=len(touched))


def _finish(cls, grid, fields, **more):
    result = cls(**fields, **more)
    for name in ("temperature", "incident_radiation", "wall_radiative_heat_rate_per_depth"):
        values = getattr(result, name)
        if not np.all(np.isfinite(values) | (np.isnan(values) & (name == "temperature"))):
            raise ValueError(f"nonfinite {name} in the radiation solve")
    return result


def _p1_flux(grid, beta, incident):
    return -np.einsum("eid,ei->ed", grid.gradient, incident[grid.t])/(3*beta)[:, None]


def _mean(corners):
    return corners.reshape(-1, 3, 2).mean(axis=1)


def solve_radiative_transfer(mesh, *, absorption_coefficient, wall_radiation, method, scattering_coefficient=None,
                             temperature=None, radiative_heat_source_density=None, symmetry=(), quadrature=None):
    """Radiation in a medium of given temperature, or in radiative equilibrium with a given heat supply.

    absorption_coefficient and scattering_coefficient are thermal (total, grey) coefficients in 1/m, >= 0,
    scalars or {region name: value}; no scattering by default. Give exactly one of temperature,
    in K > 0, a scalar or (N,) nodal values, and radiative_heat_source_density, the heat in
    W/m^3 that the medium receives from elsewhere and
    gives to the radiation, a scalar or per region: 0 is radiative equilibrium; the medium temperature is then
    unknown and absorption_coefficient must be > 0. wall_radiation maps exterior edge tags to
    (emissivity, temperature); symmetry lists the tags of symmetry lines, horizontal or vertical for
    discrete ordinates. method is "p1" or "discrete-ordinates" (no default), the latter with
    quadrature=AngularQuadrature(polar=, azimuthal=). A part of the medium in which nothing emits has no
    radiation. Returns a ``RadiativeTransferResult``; ParticipatingRadiationWarning when P1 is used in a thin
    medium, the mesh is too coarse for the boundary layers or a value is negative; GmresError if the
    iteration fails. See docs/packages/galerkin/participating_radiation.md.
    """
    refuse_text("temperature", temperature)
    refuse_text("radiative_heat_source_density", radiative_heat_source_density)
    if (temperature is None) == (radiative_heat_source_density is None):
        raise ValueError("give exactly one of temperature and radiative_heat_source_density")
    unknown = temperature is None
    method, quadrature, p, t, area, labels, grid, kappa, sigma = _setup(
        mesh, absorption_coefficient, scattering_coefficient, wall_radiation, symmetry, method, quadrature,
        with_temperature=True, layers=not unknown)
    beta = kappa+sigma
    power_ends = np.repeat(_power(grid.boundary.temperature)[:, None], 2, axis=1)
    if unknown:
        if np.any(kappa == 0):
            raise ValueError("an unknown medium temperature needs absorption_coefficient > 0 everywhere")
        value = radiative_heat_source_density
        supply = (np.array(region_property(mesh, value, "radiative_heat_source_density"), dtype=float)
                  if is_per_region(value) else
                  np.full(grid.m, finite_scalar(value, "radiative_heat_source_density")))
        black = np.zeros(int(labels.max())+1, dtype=bool)
        black[labels[grid.wall_edges[grid.emissivity > 0, 0]]] = True
        if not np.all(black):
            raise ValueError("radiative equilibrium needs a wall with emissivity > 0 in each connected part")
        absorbing, returned = np.zeros(grid.m), beta
        given = np.repeat(supply, 3)*ISOTROPIC
    else:
        nodal = real_array(temperature, "temperature")
        if nodal.shape not in ((), (grid.n,)):
            raise ValueError("temperature must be a scalar or one value per node")
        if np.any(nodal <= 0):
            raise ValueError("temperature must be an absolute temperature > 0 K")
        nodal = np.broadcast_to(nodal, (grid.n,)).copy()
        absorbing, returned = kappa, sigma
        given = np.repeat(kappa, 3)*_power(nodal)[grid.corner]*BLACK
    silent = isolated_cells(grid, kappa)
    iterations = 0
    if method == "p1":
        diffusion = Diffusion(grid, absorbing, beta)
        load = grid.corner_load(np.ones(grid.m), given/ISOTROPIC)+grid.wall_load(4*diffusion.coefficient, power_ends)
        matrix = diffusion.matrix+grid.cells(np.where(silent, beta, 0.0))
        incident = splu(matrix.tocsc()).solve(load)
        gain = _marshak(grid, diffusion, incident, power_ends)
        flux = _p1_flux(grid, beta, incident)
        corners = incident[grid.corner]
    else:
        transport = Transport(grid, beta, quadrature)
        scatter = np.repeat(returned, 3)*ISOTROPIC
        size = 3*grid.m

        def back(x):
            return np.concatenate([part.ravel() for part in transport.sweep(
                scatter*x[:size], transport.reflected(x[size:].reshape(-1, 2)))])

        first = np.concatenate([a.ravel() for a in transport.sweep(given, transport.emitted(power_ends))])
        x, iterations = gmres(lambda v: v-back(v), first, DiffusionPreconditioner(grid, absorbing, returned),
                              tolerance=TOLERANCE)
        corners, irradiation, flux = transport.sweep(
            given+scatter*x[:size], transport.emitted(power_ends)+transport.reflected(x[size:].reshape(-1, 2)),
            vectors=True)
        gain, flux = _gain(transport, irradiation, power_ends), _mean(flux)
    power = ((corners+np.repeat(supply/kappa, 3))/4 if unknown else _power(nodal)[grid.corner])
    fields = _fields(grid, kappa, power, corners, flux, gain, unknown=unknown)
    if not unknown:
        fields["temperature"] = nodal
    return _finish(RadiativeTransferResult, grid, fields, method=method, gmres_iterations=iterations)


def _prescribed(mesh, value, n):
    if not isinstance(value, Mapping):
        raise ValueError("prescribed_temperature must map node indices or edge tags to temperatures in K")
    out = {}
    for node, number in expand_tags(mesh, value, "prescribed_temperature", "scalar").items():
        if isinstance(node, (bool, np.bool_)) or not isinstance(node, (int, np.integer)) or not 0 <= node < n:
            raise ValueError(f"prescribed_temperature: {node!r} is not a node of the mesh")
        number = finite_scalar(number, "prescribed_temperature value")
        if number <= 0:
            raise ValueError("prescribed_temperature must be absolute temperatures > 0 K")
        out[int(node)] = number
    return out


def solve_conduction_radiation(mesh, *, thermal_conductivity, absorption_coefficient, wall_radiation,
                               prescribed_temperature, method, scattering_coefficient=None,
                               heat_source_density=None, inward_heat_flux=None, convection=None, symmetry=(),
                               quadrature=None):
    """Steady conduction and radiation in the same medium: -div(k grad T) + kappa (4 sigma T^4 - G) = Q.

    thermal_conductivity (> 0) in W/(m K) is a scalar or per region; prescribed_temperature maps nodes or edge
    tags to K; heat_source_density, inward_heat_flux and convection are those of
    ``galerkin.thermal.solve_steady_heat``, and each connected part needs a prescribed temperature or a positive
    heat transfer coefficient; none of these may lie on a symmetry line. wall_radiation maps every exterior edge tag that is no symmetry line to its emissivity:
    a wall has the temperature of the medium's nodes on it, takes up the radiation it absorbs and passes the
    heat on by conduction, convection or its prescribed temperature. Other arguments as
    ``solve_radiative_transfer``. Newton's method on the exact tangent; HeatNewtonError if it fails.
    Returns a ``ConductionRadiationResult``. See docs/packages/galerkin/participating_radiation.md.
    """
    for name, value in (("thermal_conductivity", thermal_conductivity), ("heat_source_density", heat_source_density),
                        ("convection", convection), ("prescribed_temperature", prescribed_temperature)):
        refuse_text(name, value)
    outward = outward_from_inward(inward_heat_flux, "inward_heat_flux")
    method, quadrature, p, t, area, labels, grid, kappa, sigma = _setup(
        mesh, absorption_coefficient, scattering_coefficient, wall_radiation, symmetry, method, quadrature,
        with_temperature=False, layers=True)
    refuse_live(thermal_conductivity, "thermal_conductivity")
    if is_per_region(thermal_conductivity):
        k = region_property(mesh, thermal_conductivity, "thermal_conductivity", positive=True)
    else:
        k = finite_scalar(thermal_conductivity, "thermal_conductivity")
        if k <= 0:
            raise ValueError("thermal_conductivity must be a finite scalar > 0")
    refuse_on_symmetry(mesh, symmetry, prescribed_temperature=prescribed_temperature, inward_heat_flux=inward_heat_flux,
                       convection=convection)
    prescribed = _prescribed(mesh, prescribed_temperature, grid.n)
    count = int(labels.max())+1
    anchors, constrained = [0.0]*count, np.zeros(count, dtype=bool)
    constrained[labels[list(prescribed)]] = True
    samples = scalar_boundary_samples(mesh, p, t, prescribed, outward, convection)
    robin, prescribed_out, ambient, _ = _scalar_boundary_system(samples, grid.n, labels, anchors, constrained)
    if not np.all(constrained):
        raise ValueError("each connected part needs prescribed_temperature or a positive convection "
                         "heat_transfer_coefficient")
    element = np.asarray(kernels.p1_stiffness(mesh, k))
    conduction = (grid.cell_matrix(element)+robin).tocsr()
    source = 0.0 if heat_source_density is None else heat_source_density
    generated = np.asarray(source_load(mesh, p, t, area, source), dtype=float)
    applied = generated+ambient-prescribed_out
    fixed = np.array(sorted(prescribed), dtype=int)
    free = np.setdiff1d(np.arange(grid.n), fixed)
    start = np.zeros(grid.n)
    start[fixed] = [prescribed[i] for i in fixed]
    start[free] = splu(conduction[free][:, free].tocsc()).solve((applied-conduction@start)[free])
    bounds = _condition_range(start[fixed], robin, ambient)
    if bounds[0] <= 0:
        raise ValueError("convection must have ambient temperatures > 0 K")
    model = (_P1Coupling if method == "p1" else _OrdinatesCoupling)(grid, kappa, sigma, quadrature)
    if np.all(kappa+sigma > 0):
        near = model if method == "p1" else _P1Coupling(grid, kappa, sigma, None)
        start = _start(near, conduction, applied, start, free, bounds, solve=method != "p1")
    elif np.any(start <= 0):
        start[free] = np.clip(start[free], *bounds)
    temperature, x, history, iterations = _newton(model, conduction, applied, start, free)
    power = _power(temperature)
    corners, flux, gain, loss = model.fields(power, x)
    fields = _fields(grid, kappa, power[grid.corner], corners, flux, gain, unknown=False, loss=loss)
    fields.update(temperature=temperature, emissive_power=power)
    residual = conduction@temperature-applied+model.heat(x)
    reaction = np.zeros(grid.n)
    reaction[fixed] = residual[fixed]
    gradient = np.einsum("eid,ei->ed", grid.gradient, temperature[grid.t])
    conductive = -np.broadcast_to(k, (grid.m,))[:, None]*gradient
    return _finish(ConductionRadiationResult, grid, fields, method=method, gmres_iterations=iterations,
                   conductive_heat_flux=conductive, generated_heat_rate_per_depth=generated,
                   reaction_heat_rate_per_depth=reaction, outward_prescribed_heat_rate_per_depth=prescribed_out,
                   outward_convective_heat_rate_per_depth=robin@temperature-ambient, newton_residuals=tuple(history))


def _condition_range(prescribed, robin, ambient):
    """The lowest and highest temperature in K that a boundary condition gives: prescribed, or a convecting fluid's."""
    transfer = robin@np.ones(robin.shape[0])
    given = np.concatenate([prescribed, ambient[transfer > 0]/transfer[transfer > 0]])
    return float(given.min()), float(given.max())


def _normalized(model, conduction, applied, temperature, x):
    """The residual of the heat equation and its scale."""
    residual = conduction@temperature-applied+model.heat(x)
    return residual, float(np.max(abs(conduction)@temperature+abs(applied)+model.magnitude(x)))


def _start(model, conduction, applied, start, free, bounds, *, solve):
    """The first temperature of Newton's method: ``start``, conduction alone, unless it is far from the solution.

    Where radiation carries the heat, conduction alone needs temperature differences of any size: negative
    temperatures on one side, and on the other so hot that Newton, which takes a quarter off a temperature far above
    the solution in each step, would need dozens of them. The start is then clipped to the ``bounds`` of the
    boundary conditions and, with ``solve``, replaced by the solution of the P1 ``model``.
    """
    if np.all(start > 0):
        residual, scale = _normalized(model, conduction, applied, start, model.field(_power(start), None, 0.0)[0])
        if np.max(abs(residual[free]), initial=0.0) <= FAR*scale:
            return start
    start = start.copy()
    start[free] = np.clip(start[free], *bounds)
    if solve:
        try:
            return _newton(model, conduction, applied, start, free)[0]
        except HeatNewtonError:
            pass
    return start


def _newton(model, conduction, applied, temperature, free):
    """Newton's method on the temperature; the radiation x of each temperature is solved, not updated.

    The unknown x is the deviation from local equilibrium: G - 4 E in the medium, and at the walls of discrete
    ordinates the irradiation less D E/pi. The medium loses -kappa (G - 4 E), so no large numbers are
    subtracted in optically thick media. A Newton step gives the temperature and the first guess of x.
    """
    history, iterations, x, far = [], 0, None, False
    try:
        for step in range(MAX_NEWTON+1):
            power = _power(temperature)
            x, used = model.field(power, x, 1e-6 if far else 1e-14)
            iterations += used
            residual, scale = _normalized(model, conduction, applied, temperature, x)
            norm = float(np.max(abs(residual[free]), initial=0.0))/scale
            if not np.isfinite(norm):
                raise HeatNewtonError("nonfinite residual in the conduction-radiation solve", [*history, np.inf],
                                      temperature=temperature)
            history.append(norm)
            loose, far = far, norm > FAR
            if loose and not far:
                x, used = model.field(power, x, 1e-14)          # accept only what is solved accurately
                iterations += used
                residual, scale = _normalized(model, conduction, applied, temperature, x)
                norm = history[-1] = float(np.max(abs(residual[free]), initial=0.0))/scale
            if norm <= 1e-15 or (len(history) > 1 and norm <= 1e-11 and norm > history[-2]/2):
                return temperature, x, history, iterations
            if step == MAX_NEWTON:
                break
            change, dx, used = model.correct(conduction, _slope(temperature), residual, free,
                                              1e-4 if far else NEWTON_TOLERANCE)
            iterations += used
            size = 1.0
            for _ in range(MAX_HALVINGS):
                if np.all(temperature+size*change > 0):
                    break
                size /= 2
            else:
                raise HeatNewtonError("a Newton step keeps a node at a nonpositive temperature", history,
                                      temperature=temperature)
            temperature = temperature+size*change
            x = x+size*dx-model.equilibrium(_power(temperature)-power)
    except GmresError as exc:
        raise HeatNewtonError(f"conduction-radiation solve: {exc}", history, temperature=temperature) from exc
    raise HeatNewtonError(f"the conduction-radiation solve did not converge in {MAX_NEWTON} iterations; last "
                          f"normalized residual {history[-1]:.3e}", history, temperature=temperature)


def _emitting(grid, kappa):
    """(N,) 1 at the nodes of connected parts where something emits, else 0: the others have no radiation."""
    out = np.ones(grid.n)
    out[np.unique(grid.t[isolated_cells(grid, kappa)])] = 0.0
    return out


class _P1Coupling:
    """x is the nodal deviation G - 4 E."""

    def __init__(self, grid, kappa, sigma, _quadrature):
        self.grid, self.kappa, self.beta = grid, kappa, kappa+sigma
        self.diffusion = Diffusion(grid, kappa, self.beta)
        self.emitting = _emitting(grid, kappa)
        self.matrix = self.diffusion.matrix+grid.cells(np.where(isolated_cells(grid, kappa), self.beta, 0.0))
        self.factor = splu(self.matrix.tocsc())
        self.exchange = self.diffusion.absorption+self.diffusion.walls

    def equilibrium(self, power):
        return 4*self.emitting*power

    def field(self, power, _guess, _accuracy):
        return -self.factor.solve(self.diffusion.stiffness@self.equilibrium(power)), 0

    def heat(self, x):
        # the medium's net emission less the walls' net gain, which the wall nodes pass to conduction
        return -(self.exchange@x)

    def magnitude(self, x):
        return self.exchange@abs(x)

    def correct(self, conduction, slope, residual, free, _tolerance):
        supply = 4*self.exchange@diags_array(slope)
        top, low = (conduction+supply).tocsr()[free], -supply.tocsr()[:, free]
        system = block_array([[top[:, free], -self.exchange[free]], [low, self.matrix]])
        step = splu(system.tocsc()).solve(np.concatenate([-residual[free], np.zeros(self.grid.n)]))
        out = np.zeros(self.grid.n)
        out[free] = step[:len(free)]
        return out, step[len(free):], 0

    def fields(self, power, x):
        incident = x+self.equilibrium(power)
        gain = self.diffusion.coefficient[:, None]*x[self.grid.wall_edges]
        loss = -self.kappa*x[self.grid.t].mean(axis=1)
        return incident[self.grid.corner], _p1_flux(self.grid, self.beta, incident), gain, loss


class _OrdinatesCoupling:
    """x holds G - 4 E at the corners (3M,) and the walls' irradiation less D E/pi (2 walls,)."""

    def __init__(self, grid, kappa, sigma, quadrature):
        self.grid, self.kappa, self.sigma = grid, kappa, sigma
        self.transport = Transport(grid, kappa+sigma, quadrature)
        self.size = 3*grid.m
        self.emit, self.scatter = np.repeat(kappa, 3)*BLACK, np.repeat(sigma, 3)*ISOTROPIC
        self.emission = 4*grid.cells(kappa)+grid.walls(grid.emissivity*self.transport.half_range/np.pi)
        self.emitting = _emitting(grid, kappa)
        self.precondition = DiffusionPreconditioner(grid, kappa, sigma)

    def _parts(self, x):
        return x[:self.size], x[self.size:].reshape(-1, 2)

    def _absorbed(self, x):
        volume, wall = self._parts(x)
        return self.grid.corner_load(self.kappa, volume)+self.grid.wall_load(self.grid.emissivity, wall)

    def _change(self, power, x):
        """The radiation (not its deviation) that a change of the emissive power and of the radiation x cause."""
        volume, wall = self._parts(x)
        source = self.emit*power[self.grid.corner]+self.scatter*volume
        incoming = self.transport.emitted(power[self.grid.wall_edges])+self.transport.reflected(wall)
        return np.concatenate([a.ravel() for a in self.transport.sweep(source, incoming)])

    def _deviation(self, power, x, *, vectors=False):
        """The sweep of the deviation: its source is the streaming of E/pi, and a wall reflects it."""
        volume, wall = self._parts(x)
        gradient = np.einsum("eid,ei->ed", self.grid.gradient, (self.emitting*power)[self.grid.t])/np.pi
        return self.transport.sweep(self.scatter*volume, self.transport.reflected(wall), streaming=gradient,
                                    vectors=vectors)

    def equilibrium(self, power):
        power = self.emitting*power
        wall = (self.transport.half_range/np.pi)[:, None]*power[self.grid.wall_edges]
        return np.concatenate([4*power[self.grid.corner], wall.ravel()])

    def field(self, power, guess, accuracy):
        x = np.zeros(self.size+2*len(self.grid.wall_edges)) if guess is None else guess
        still, iterations = np.zeros(self.grid.n), 0
        for _ in range(4):
            defect = np.concatenate([a.ravel() for a in self._deviation(power, x)])-x
            if np.max(abs(defect), initial=0.0) <= accuracy*np.max(abs(x), initial=0.0):
                break
            step, used = gmres(lambda v: v-self._change(still, v), defect, self.precondition,
                               tolerance=max(NEWTON_TOLERANCE, accuracy))
            x, iterations = x+step, iterations+used
        return x, iterations

    def heat(self, x):
        return -self._absorbed(x)

    def magnitude(self, x):
        return self._absorbed(abs(x))

    def correct(self, conduction, slope, residual, free, tolerance):
        thermal = (conduction+self.emission@diags_array(slope)).tocsr()
        factor = splu(thermal[free][:, free].tocsc())

        def response(rhs):
            out = np.zeros(self.grid.n)
            out[free] = factor.solve(rhs[free])
            return out

        def apply(dx):
            return dx-self._change(slope*response(self._absorbed(dx)), dx)

        plain = response(-residual)
        rhs = self._change(slope*plain, np.zeros(self.size+2*len(self.grid.wall_edges)))
        precondition = DiffusionPreconditioner(self.grid, self.kappa, self.sigma, slope=slope, thermal=thermal,
                                               free=free)
        dx, used = gmres(apply, rhs, precondition, tolerance=tolerance)
        return plain+response(self._absorbed(dx)), dx, used

    def fields(self, power, x):
        volume, wall, flux = self._deviation(power, x, vectors=True)
        corners = volume+self.equilibrium(power)[:self.size]
        loss = -self.kappa*volume.reshape(-1, 3).mean(axis=1)
        return corners, _mean(flux), self.grid.emissivity[:, None]*wall, loss
