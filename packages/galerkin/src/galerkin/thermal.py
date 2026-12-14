# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady isotropic heat conduction on conforming P1 triangles.

Conductivity is scalar or piecewise constant on named regions (galerkin.materials).
Heat sources may also be mesh-bound ElementHeatSource values or coordinate callbacks. Import this submodule explicitly. See
docs/packages/galerkin/thermal_steady2d.md and
docs/packages/galerkin/multimaterial.md for SI units, boundary signs and
validation limits. No other physics module is required.

Conductivity, heat source, Dirichlet temperatures and boundary data may be JAX
or PyTorch values (callbacks may return them); the result arrays are then in
that library and carry derivatives. NumPy inputs compute exactly as before.

The public function takes keyword-only SI quantities under registry names, with the
inward heat flux (positive enters the body). It negates the inward values once and
calls the internal ``solve_steady_heat_outward`` (outside ``__all__``), which keeps the
outward form galerkin's own callers use (``joule_heating``, the workflows and the
moving-mesh solve).
"""
from dataclasses import dataclass
import inspect
from types import MappingProxyType
from collections.abc import Mapping

import numpy as np
from scipy.sparse import issparse
from scipy.sparse.linalg import splu

from .heat_source import ElementHeatSource
from ._heat_balance import balance_accepted
from .materials import is_per_region, region_property
from .postprocess import element_gradient
from .core import forms, kernels
from .core.backend import Backend, backend_of, is_live, lift, live_namespace, scatter_add, to_numpy
from .core.boundary import scalar_boundary_samples
from .core.checks import real_value
from .core.loads import ElementSource, source_load
from .core.measure import ScalarMeasure
from .core import solve as core_solve
from .core.sparse import CooMatrix
from .core.triangles import triangle_geometry
from ._heat_newton import HeatNewtonError
from ._natural_convection import NonlinearEdges, natural_convection_2d
from ._radiation import (RadiationNewtonError, newton as _radiation_newton, refuse_nonpositive,
                         surface_radiation)
from ._enclosure_radiation import enclosure_radiation as _enclosure_radiation
from ._heat_kernels import component_offsets as _offsets, scalar_boundary_system as _scalar_boundary_system
from ._public import ResultSurface, outward_from_inward, refuse_text

# Public names. Internal: the boundary system (galerkin._heat_kernels, re-exported by galerkin.kernels) and
# solve_steady_heat_outward, the outward-form body that galerkin's own callers use (outside __all__).
__all__ = ["SteadyHeatResult", "PlanarSteadyHeatResult", "AxisymmetricSteadyHeatResult", "solve_steady_heat",
           "ElementHeatSource", "RadiationNewtonError", "EnclosureViewFactors", "enclosure_view_factors"]


def _numbers(matrix):
    """A NumPy snapshot of a CooMatrix as a SciPy CSR array, for checks."""
    return CooMatrix(matrix.rows, matrix.cols, to_numpy(matrix.values), matrix.shape).to_scipy_array()


def _coo(xp, matrix):
    """A CooMatrix in ``xp`` from a CooMatrix or SciPy matrix.

    A canonical SciPy CSR (summed, sorted) returns from ``to_scipy`` unchanged.
    """
    if issparse(matrix):
        matrix = matrix.tocoo()
        return CooMatrix(matrix.row, matrix.col, lift(xp, matrix.data), matrix.shape)
    return CooMatrix(matrix.rows, matrix.cols, lift(xp, matrix.values), matrix.shape)


class SteadyHeatResult(ResultSurface):
    """Base of the steady heat results: ``PlanarSteadyHeatResult`` (``coordinate_system``
    "cartesian", nodal rates per metre of depth) and ``AxisymmetricSteadyHeatResult``
    ("axisymmetric", nodal rates over the full revolution). Not constructed itself.

    Fields: temperature (N,) K and heat_flux (M,2) W/m^2, then the nodal heat rates
    (N,): generated (the source load), reaction (residual=(K+H)*T-applied on fixed
    nodes, zero on free nodes; positive injects heat, so the Dirichlet thermostat's
    outward contribution is -reaction), residual, outward_prescribed (G),
    ambient_convective (B), outward_convective (C=H*T-B), applied (load+B-G, the
    system right-hand side) and outward_radiative (R, the surface radiation
    emissivity*sigma*(T^4-T_ambient^4) integrated against each node's shape; None
    without ``radiation``) and outward_natural_convective (N, the natural convection
    h0*|T-T_ambient|^n*(T-T_ambient) against each node's shape; None without
    ``natural_convection``) and, planar only, outward_enclosure_radiative (X, the net
    radiation exchange of the ``enclosure_radiation`` surfaces with each other and the
    surroundings; None without it). Total outward heat is -reaction+G+C+R+N+X.
    newton_residuals holds the normalized free residuals of the Newton iterations of a
    radiating or naturally convecting solve (None otherwise). ``.units`` maps every quantity field
    to its SI unit.
    """


_RATES = ("generated_heat_rate", "reaction_heat_rate", "residual_heat_rate", "outward_prescribed_heat_rate",
          "ambient_convective_heat_rate", "outward_convective_heat_rate", "applied_heat_rate",
          "outward_radiative_heat_rate", "outward_natural_convective_heat_rate")


@dataclass
class PlanarSteadyHeatResult(SteadyHeatResult):
    """A Cartesian (planar) steady heat result: nodal heat rates in W per metre of depth.

    See ``SteadyHeatResult``. The optional rates are None when built without them.
    """
    temperature: np.ndarray
    heat_flux: np.ndarray
    generated_heat_rate_per_depth: np.ndarray
    reaction_heat_rate_per_depth: np.ndarray
    residual_heat_rate_per_depth: np.ndarray
    outward_prescribed_heat_rate_per_depth: np.ndarray | None = None
    ambient_convective_heat_rate_per_depth: np.ndarray | None = None
    outward_convective_heat_rate_per_depth: np.ndarray | None = None
    applied_heat_rate_per_depth: np.ndarray | None = None
    outward_radiative_heat_rate_per_depth: np.ndarray | None = None
    newton_residuals: tuple | None = None
    outward_natural_convective_heat_rate_per_depth: np.ndarray | None = None
    outward_enclosure_radiative_heat_rate_per_depth: np.ndarray | None = None

    coordinate_system = "cartesian"
    BASIS = "planar"
    UNITS = MappingProxyType({"temperature": "K", "heat_flux": "W/m^2",
                              **{f"{name}_per_depth": "W/m" for name in _RATES},
                              "outward_enclosure_radiative_heat_rate_per_depth": "W/m"})


@dataclass
class AxisymmetricSteadyHeatResult(SteadyHeatResult):
    """An axisymmetric steady heat result: nodal heat rates in W over the full revolution.

    See ``SteadyHeatResult``. Its fields have no ``_per_depth``; asking for one raises
    AttributeError, which says why.
    """
    temperature: np.ndarray
    heat_flux: np.ndarray
    generated_heat_rate: np.ndarray
    reaction_heat_rate: np.ndarray
    residual_heat_rate: np.ndarray
    outward_prescribed_heat_rate: np.ndarray | None = None
    ambient_convective_heat_rate: np.ndarray | None = None
    outward_convective_heat_rate: np.ndarray | None = None
    applied_heat_rate: np.ndarray | None = None
    outward_radiative_heat_rate: np.ndarray | None = None
    newton_residuals: tuple | None = None
    outward_natural_convective_heat_rate: np.ndarray | None = None

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    UNITS = MappingProxyType({"temperature": "K", "heat_flux": "W/m^2", **{name: "W" for name in _RATES}})


def _steady_result(coordinate_system):
    """The result class of a solve in ``coordinate_system`` (validated by ScalarMeasure)."""
    return AxisymmetricSteadyHeatResult if coordinate_system == "axisymmetric" else PlanarSteadyHeatResult


def _element_source(heat_source, mesh):
    """An ElementHeatSource as the checked element values core.loads takes; other sources unchanged."""
    if isinstance(heat_source, ElementHeatSource):
        return ElementSource(heat_source.on_mesh(mesh))
    return heat_source


def solve_steady_heat(mesh, *, thermal_conductivity, prescribed_temperature, heat_source_density=None,
                      inward_heat_flux=None, convection=None, radiation=None, coordinate_system="cartesian",
                      motion=None, natural_convection=None, enclosure_radiation=None):
    """Solve -div(k grad T)=Q with prescribed temperatures, inward heat flux, Robin and radiation data, in SI.

    thermal_conductivity is a finite scalar k>0 in W/(m K), or {region name: k}
    with every mesh.region_names entry. heat_source_density is Q in W/m^3: a
    scalar, {region name: Q}, a callback receiving (Q,2) metre coordinates
    (positions) and returning (Q,) W/m^3, or ElementHeatSource(mesh, values) with
    (M,) W/m^3 in exact cell order; None (the default) is no source.
    prescribed_temperature maps integer node indices (exterior or interior: a
    prescribed temperature on an internal surface is an ordinary constraint, and
    its reaction is the heat that surface injects) to scalar temperatures in K;
    every disconnected component requires a prescribed temperature or positive
    Robin support. inward_heat_flux maps edge tags to the normal heat flux
    entering the body (W/m^2, positive in); convection maps tags to
    (heat_transfer_coefficient h, ambient_temperature) in W/(m^2 K) and K,
    h>=0, so that the heat leaving the body is h*(T-ambient) less the inward
    flux. Boundary values are scalars or callbacks(position, outward_normal)->(Q,).
    Untagged natural edges are insulated. See docs/packages/galerkin/thermal_flux_robin.md.
    radiation maps tags to (emissivity, ambient_temperature), 0<=emissivity<=1 and
    ambient_temperature>0 K, scalars or callbacks like the convection pair: the
    surface also loses emissivity*sigma*(T^4-ambient^4) to its surroundings
    (sigma = scipy.constants.Stefan_Boltzmann, absolute K; no view factors between
    surfaces). A tag may carry convection and radiation together. The solve is then
    nonlinear: Newton's method on the exact tangent, from the solution linearized at
    the ambient temperature; RadiationNewtonError (a RuntimeError, like
    JouleConvergenceError, with reason, history and last_temperature) if it does not
    converge. Radiation takes NumPy values only and is refused with motion; prescribed
    temperatures must then be > 0 K. With every emissivity 0 the result is that of
    the solve without radiation, bit for bit. See docs/packages/galerkin/thermal_radiation.md.
    natural_convection maps tags to (h0, ambient_temperature) or (h0, ambient, n): h0>=0
    in W/(m^2 K^(1+n)) and the ambient are scalars or callbacks like the convection pair,
    0<=n<=1 a constant (default n=1/4, laminar natural convection); the edges also lose
    h0*|T-ambient|^n*(T-ambient). Solved with radiation's Newton method (in one solve
    with radiation when both are given) from the solution with the constant coefficient
    h0*max(1 K, largest |T_D-ambient|)^n; HeatNewtonError (the base of
    RadiationNewtonError) if it does not converge. NumPy values only; refused with
    motion and, in axisymmetric coordinates, with a nonzero h0 on the symmetry axis.
    Every h0 0 gives the solve without it, bit for bit.
    enclosure_radiation maps tags to constant (emissivity, ambient_temperature) pairs: the
    edges exchange grey diffuse radiation with each other (view factors with occlusion by
    every exterior edge, patch-constant radiosity) and with their ambient through what they
    do not see of each other. Planar only, NumPy values only, refused with motion; at most
    2000 listed edges. Solved with radiation's Newton method; every emissivity 0 gives the
    solve without it, bit for bit. See docs/packages/galerkin/enclosure_radiation.md.
    coordinate_system="axisymmetric" interprets coordinates as (r,z), r>=0,
    and uses the full 2*pi*r volume and surface measure: the result is then an
    AxisymmetricSteadyHeatResult with nodal heat rates in W over the revolution,
    otherwise a PlanarSteadyHeatResult with rates in W per metre of depth.
    motion=galerkin.shape.MeshMotion(design_velocity, t) solves on the nodes
    X0 + t*design_velocity and carries the derivative with respect to the JAX or
    PyTorch scalar t (a shape derivative); see docs/packages/galerkin/shape_derivative.md.

    A str for a quantity raises TypeError (SI numbers only). The inward flux is
    negated once, as 0.0 - x (a callback's checked float result likewise), and the
    outward-form solve runs exactly as before; see galerkin._public.
    """
    outward_flux = outward_from_inward(inward_heat_flux, "inward_heat_flux")     # a non-mapping: ValueError
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection), ("radiation", radiation),
                        ("natural_convection", natural_convection),
                        ("enclosure_radiation", enclosure_radiation)):
        refuse_text(name, value)
    return solve_steady_heat_outward(mesh, conductivity=thermal_conductivity, dirichlet=prescribed_temperature,
                              heat_source=0.0 if heat_source_density is None else heat_source_density,
                              outward_flux=outward_flux, convection=convection, radiation=radiation,
                              coordinate_system=coordinate_system, motion=motion,
                              natural_convection=natural_convection, enclosure_radiation=enclosure_radiation)


def solve_steady_heat_outward(mesh, *, conductivity, dirichlet, heat_source=0.0,
                       outward_flux=None, convection=None, radiation=None, coordinate_system="cartesian",
                       motion=None, natural_convection=None, enclosure_radiation=None):
    """Solve -div(k grad T)=Q with Dirichlet, outward flux and Robin data (the outward form).

    The body of solve_steady_heat before the galerkin step, for galerkin's own callers.

    conductivity is finite scalar k>0 in W/(m K), or {region name: k} with
    every mesh.region_names entry. heat_source is scalar Q, {region name: Q},
    a callback receiving (Q,2) metre coordinates and returning (Q,) W/m^3,
    or ElementHeatSource(mesh, values) with (M,) W/m^3 in exact cell order.
    dirichlet maps integer node indices (exterior or interior: a prescribed
    temperature on an internal surface is an ordinary constraint, and its
    reaction is the heat that surface injects) to scalar temperatures in K;
    every disconnected component requires Dirichlet or positive Robin support.
    outward_flux maps edge tags to g; convection maps tags to (h, ambient).
    q.n = g+h*(T-ambient), h>=0. Boundary scalars or callbacks
    (points_m, outward_normals)->(Q,) use W/m^2, W/(m^2 K), K respectively.
    Untagged natural edges are insulated. See docs/packages/galerkin/thermal_flux_robin.md.
    coordinate_system="axisymmetric" interprets coordinates as (r,z), r>=0,
    and uses the full 2*pi*r volume and surface measure. Nodal heat rates then
    have units W, recorded on the result, instead of the Cartesian W/m.
    motion=galerkin.shape.MeshMotion(design_velocity, t) solves on the nodes
    X0 + t*design_velocity and carries the derivative with respect to the JAX or
    PyTorch scalar t (a shape derivative); see docs/packages/galerkin/shape_derivative.md.
    radiation maps tags to (emissivity, ambient) and natural_convection to (h0, ambient[, n])
    as solve_steady_heat documents.
    """
    if motion is not None and radiation is not None:
        raise ValueError("radiation is not supported with motion (a shape derivative of the nonlinear "
                         "radiating solve is not implemented)")
    if motion is not None and enclosure_radiation is not None:
        raise ValueError("enclosure_radiation is not supported with motion (a shape derivative of the nonlinear "
                         "solve is not implemented)")
    if motion is not None and natural_convection is not None:
        raise ValueError("natural_convection is not supported with motion (a shape derivative of the nonlinear "
                         "solve is not implemented)")
    if motion is not None:
        from ._moving import solve_steady_heat_moving
        return solve_steady_heat_moving(mesh, motion, thermal_conductivity=conductivity,
                                        prescribed_temperature=dirichlet, heat_source_density=heat_source,
                                        outward_heat_flux=outward_flux, convection=convection,
                                        coordinate_system=coordinate_system)
    if not is_per_region(conductivity):
        k = real_value(conductivity, "thermal_conductivity")
        if tuple(k.shape) != () or to_numpy(k) <= 0:
            raise ValueError("thermal_conductivity must be a finite scalar > 0")
        k = k if is_live(k) else float(k)
    p, t, area, _boundary, count, labels = triangle_geometry(mesh)
    measure = ScalarMeasure(mesh, coordinate_system)
    if is_per_region(conductivity):
        k = region_property(mesh, conductivity, "thermal_conductivity", positive=True, live=True)
    if not isinstance(dirichlet, Mapping):
        raise ValueError("prescribed_temperature must map node indices to temperatures in K")
    prescribed = {}
    anchors = [0.0]*count
    constrained = np.zeros(count, dtype=bool)
    for node, value in dirichlet.items():
        if isinstance(node, (bool, np.bool_)) or not isinstance(node, (int, np.integer)):
            raise ValueError("prescribed_temperature node indices must be integers")
        if not 0 <= node < len(p):
            raise ValueError(f"prescribed_temperature node {node} is outside the mesh's {len(p)} nodes")
        value = real_value(value, "prescribed_temperature value")
        if tuple(value.shape) != ():
            raise ValueError("prescribed_temperature values must be scalar")
        prescribed[int(node)] = value if is_live(value) else float(value)
        component = labels[node]
        if not constrained[component]:
            anchors[component] = value
            constrained[component] = True
    measure.check_axis_dirichlet(prescribed)
    _refuse_timed_radiation(radiation)
    radiating = surface_radiation(mesh, p, t, prescribed, radiation, measure)
    surface = radiating
    radiant = radiating if radiating is not None and radiating.active else None
    natural = natural_convection_2d(mesh, p, t, prescribed, natural_convection, measure)
    natural_active = natural if natural is not None and natural.active else None
    if natural_active is not None:
        # one Newton solve for every nonlinear edge term
        radiating = natural_active if radiant is None else NonlinearEdges(radiant, natural_active)
    enclosure = _enclosure_radiation(mesh, p, t, prescribed, enclosure_radiation, measure)
    enclosure_active = enclosure if enclosure is not None and enclosure.active else None
    if enclosure_active is not None:
        nonlinear = [term for term in (radiant, natural_active) if term is not None]
        radiating = enclosure_active if not nonlinear else NonlinearEdges(*nonlinear, enclosure_active)
    active = radiating is not None and radiating.active
    if (radiant is not None or enclosure_active is not None) and prescribed:
        refuse_nonpositive(np.array([to_numpy(v) for v in prescribed.values()]), slice(None),
                           "prescribed_temperature")
    samples = measure.boundary_samples(
        scalar_boundary_samples(mesh, p, t, prescribed, outward_flux, convection, live=True),
        tags=[*(outward_flux or ()), *(convection or ())])  # the samples' order: flux tags first
    H, G, B, shifted_B = _scalar_boundary_system(samples, len(p), labels, anchors, constrained)
    if active:
        # A component held by radiation alone is anchored at the ambient temperature of its
        # first radiating sample (convection had no positive h there, so shifted_B is unchanged).
        for e, q in np.argwhere(radiating.emissivity > 0):
            c = labels[radiating.edges[e, 0]]
            if not constrained[c]:
                anchors[c] = float(radiating.ambient[e, q])
                constrained[c] = True
    missing = np.flatnonzero(~constrained)
    if len(missing):
        raise ValueError("each connected component requires prescribed_temperature or a positive convection "
                         "heat_transfer_coefficient (or a positive radiation emissivity); missing "
                         f"{missing.tolist()}")
    cells = np.asarray(mesh.triangles)
    element = kernels.p1_stiffness(mesh, k)
    if measure.axisymmetric:
        xp = live_namespace(element)
        element = element*xp.asarray(measure.cell_factor())[:, None, None]
    stiffness = forms.matrix(cells, cells, element, (len(p), len(p)))
    load = source_load(mesh, p, t, area, _element_source(heat_source, mesh), live=True, measure=measure)
    # One array library for everything from here on (NumPy objects stay as they are).
    xp = live_namespace(k, load, G, B, shifted_B, None if issparse(H) else H.values,
                        *anchors, *prescribed.values())
    k, load, G, B, shifted_B = (lift(xp, a) for a in (k, load, G, B, shifted_B))
    if radiating is not None and backend_of(xp) is not Backend.NUMPY:
        raise TypeError("radiation takes NumPy values only; a JAX or PyTorch input is not supported with it")
    if enclosure is not None and backend_of(xp) is not Backend.NUMPY:
        raise TypeError("enclosure_radiation takes NumPy values only; a JAX or PyTorch input is not supported "
                        "with it")
    if natural is not None and backend_of(xp) is not Backend.NUMPY:
        raise TypeError("natural_convection takes NumPy values only; a JAX or PyTorch input is not supported "
                        "with it")
    offsets = _offsets(xp, anchors)
    stiffness, H = _coo(xp, stiffness), _coo(xp, H)
    rhs = load+B-G
    shifted_rhs = load+shifted_B-G
    K_numbers, H_numbers = _numbers(stiffness), _numbers(H)
    if not all(np.all(np.isfinite(a)) for a in
               (K_numbers.data, H_numbers.data,
                *map(to_numpy, (load, G, B, shifted_B, rhs, shifted_rhs)))):
        raise ValueError("assembled heat system exceeds floating-point range")
    shifted_bc = {(node,): value-offsets[labels[node]] for node, value in prescribed.items()}
    history = None
    try:
        if active:
            increment, history = _radiating_increment(radiating, K_numbers, H_numbers, stiffness, H, xp,
                                                      to_numpy(offsets)[labels], shifted_rhs, shifted_bc,
                                                      prescribed, len(p))
        else:
            increment = core_solve.solve_dirichlet([stiffness, H], shifted_rhs, shifted_bc)
    except HeatNewtonError:              # RadiationNewtonError included
        raise
    except (RuntimeError, ValueError) as exc:
        raise ValueError("singular or ill-conditioned constrained heat system") from exc
    temperature = increment+offsets[labels]
    # K annihilates constants; H does not. shifted_B integrates h*(ambient-offset).
    # Evaluate derivatives and convection before restoring absolute temperature.
    convective = H.matvec(increment)-shifted_B
    residual = stiffness.matvec(increment)+convective-load+G
    radiative = None if radiating is None else radiating.outward(to_numpy(temperature))
    radiative_scale = 0.0
    if active:
        residual = residual+radiative
        radiative_scale = radiating.magnitude(to_numpy(temperature))
    natural_rate = None
    if natural is not None:
        natural_rate = natural.outward(to_numpy(temperature))
        if natural_active is not None:
            # radiating is the sum; report each term on its own
            radiative = None if radiant is None else radiant.outward(to_numpy(temperature))
            if radiative is None and radiation is not None:
                radiative = np.zeros(len(p))
    enclosure_rate = None
    if enclosure is not None:
        # radiating may be a sum; report each term on its own
        enclosure_rate = (enclosure.outward(to_numpy(temperature)) if enclosure_active is not None
                          else np.zeros(len(p)))
        radiative = None if surface is None else surface.outward(to_numpy(temperature))
    flux = -(k[:, None] if getattr(k, "ndim", 0) else k)*element_gradient(mesh, increment)
    numbers = {name: to_numpy(a) for name, a in (("temperature", temperature), ("residual", residual),
               ("flux", flux), ("convective", convective), ("increment", increment),
               ("shifted_rhs", shifted_rhs), ("load", load), ("G", G))}
    if not all(np.all(np.isfinite(numbers[a])) for a in ("temperature", "residual", "flux", "convective")):
        raise ValueError("nonfinite heat solution, residual or heat flux")
    nonlinear_total = radiating.outward(to_numpy(temperature)) if active else None
    fixed = np.array(sorted(prescribed), dtype=int)
    free = np.setdiff1d(np.arange(len(p)), fixed)
    scale = max(np.linalg.norm(abs(K_numbers+H_numbers)@abs(numbers["increment"])
                               + abs(numbers["shifted_rhs"]) + radiative_scale, np.inf),
                np.finfo(float).tiny)
    if len(free) and np.linalg.norm(numbers["residual"][free], np.inf) > 1e-10*scale:
        raise ValueError("heat solve failed the normalized free residual tolerance")
    reaction = np.zeros(len(p))
    reaction[fixed] = numbers["residual"][fixed]
    # each node's residual scale, for the rounding floor of the balance sums (galerkin._heat_balance)
    nodal_scale = (abs(K_numbers+H_numbers)@abs(numbers["increment"]) + abs(numbers["shifted_rhs"])
                   + radiative_scale)
    for component in range(count):
        nodes = labels == component
        if active:
            balance_scale = max(sum(np.sum(abs(a[nodes])) for a in
                                    (numbers["load"], reaction, numbers["G"], numbers["convective"],
                                     radiative_scale)), np.finfo(float).tiny)
            balance = np.sum((numbers["load"]+reaction-numbers["G"]-numbers["convective"]-nonlinear_total)[nodes])
        else:
            balance_scale = max(sum(np.sum(abs(a[nodes])) for a in
                                    (numbers["load"], reaction, numbers["G"], numbers["convective"])),
                                np.finfo(float).tiny)
            balance = np.sum((numbers["load"]+reaction-numbers["G"]-numbers["convective"])[nodes])
        if not balance_accepted(balance, balance_scale, float(np.sum(nodal_scale[nodes]))):
            raise ValueError("heat solve failed the normalized component heat balance tolerance")
    if is_live(residual):
        reaction = scatter_add(xp, len(p), fixed, residual[fixed])
    result = _steady_result(coordinate_system)(temperature, flux, load, reaction, residual, G, B, convective, rhs)
    if radiation is not None and radiative is not None:
        if result.coordinate_system == "axisymmetric":
            result.outward_radiative_heat_rate = radiative
        else:
            result.outward_radiative_heat_rate_per_depth = radiative
    if natural is not None:
        if result.coordinate_system == "axisymmetric":
            result.outward_natural_convective_heat_rate = natural_rate
        else:
            result.outward_natural_convective_heat_rate_per_depth = natural_rate
    if enclosure is not None:
        result.outward_enclosure_radiative_heat_rate_per_depth = enclosure_rate
    if radiating is not None or enclosure is not None:
        result.newton_residuals = None if history is None else tuple(history)
    return result


@dataclass
class EnclosureViewFactors:
    """View factors among the exterior edges of ``boundary_tags`` (planar, per metre of depth).

    ``edges`` (E,2) node pairs in the order of the tags and of their edges; ``surfaces`` the tag of
    each edge; ``perimeter`` (E,) edge lengths in m; ``view_factor`` (E,E), row i the fraction of the
    diffuse radiation leaving edge i (on its outward side) that reaches edge j first. Rows are computed
    independently, so reciprocity perimeter[i]*view_factor[i,j] = perimeter[j]*view_factor[j,i] holds
    to the accuracy of the rule (exactly for pairs nothing hides); the solve uses the symmetrized form.
    """
    edges: np.ndarray
    surfaces: tuple
    perimeter: np.ndarray
    view_factor: np.ndarray


def enclosure_view_factors(mesh, *, boundary_tags):
    """The ``EnclosureViewFactors`` of the exterior edges of ``boundary_tags`` (a sequence of edge tags).

    Every exterior edge of the mesh is opaque; at most 2000 edges (ValueError otherwise). See
    docs/packages/galerkin/enclosure_radiation.md.
    """
    from ._enclosure_radiation import check_size, exterior_edges, view_factor_lengths
    from .core.boundary import scalar_boundary_geometry
    if isinstance(boundary_tags, (str, bytes, Mapping)) or not hasattr(boundary_tags, "__iter__"):
        raise ValueError("boundary_tags must be a sequence of boundary edge tags")
    tags = list(boundary_tags)
    if not tags:
        raise ValueError("boundary_tags must name at least one boundary edge tag")
    p, t, *_ = triangle_geometry(mesh)
    geometry = scalar_boundary_geometry(mesh, p, t, {}, None, {tag: None for tag in tags},
                                        convection_name="boundary_tags")
    edges = np.concatenate([g[2] for g in geometry]).astype(int)
    surfaces = tuple(g[1] for g in geometry for _ in range(len(g[2])))
    check_size(len(edges))
    blockers = exterior_edges(p, t)
    oriented = {tuple(sorted(e)): e for e in map(tuple, blockers)}
    patches = np.array([oriented[tuple(sorted(e))] for e in map(tuple, edges)])
    lf = view_factor_lengths(p, patches, blockers)
    length = np.hypot(*(p[edges[:, 1]]-p[edges[:, 0]]).T)
    return EnclosureViewFactors(edges, surfaces, length, lf/length[:, None])


def _refuse_timed_radiation(radiation):
    """ValueError for a radiation value of a time-dependent form (one or three required parameters).

    A steady solve has no time; solve_transient_heat takes an ambient temperature that depends on
    time. Callbacks of the steady form take (position, outward_normal).
    """
    if not isinstance(radiation, Mapping):
        return
    for tag, condition in radiation.items():
        for value in (condition if isinstance(condition, (tuple, list)) else ()):
            if not callable(value):
                continue
            try:
                parameters = inspect.signature(value).parameters.values()
            except (TypeError, ValueError):
                continue
            required = [q for q in parameters if q.kind in (q.POSITIONAL_ONLY, q.POSITIONAL_OR_KEYWORD)
                        and q.default is q.empty]
            if len(required) in (1, 3):
                raise ValueError(f"radiation[{tag!r}] depends on time, which a steady solve has not; "
                                 "solve_transient_heat takes a time-dependent ambient temperature")


def _radiating_increment(radiating, K_numbers, H_numbers, stiffness, H, xp, offsets, shifted_rhs, shifted_bc,
                         prescribed, n):
    """(increment, Newton residual history) of the radiating steady solve on NumPy numbers.

    The first field solves the system with the radiation linearized at the ambient
    temperature (h_rad = 4 eps sigma T_amb^3); Newton's method on the exact tangent
    then solves (K+H) u - shifted_rhs + R(u + offsets) = 0 on the free nodes.
    """
    linear_matrix, linear_load = radiating.linearized()
    first = core_solve.solve_dirichlet([stiffness, H, _coo(xp, linear_matrix)],
                                       shifted_rhs+linear_load-linear_matrix@offsets, shifted_bc)
    base = K_numbers+H_numbers
    rhs = to_numpy(shifted_rhs)
    fixed = np.array(sorted(prescribed), dtype=int)
    free = np.setdiff1d(np.arange(n), fixed)

    def residual_of(u):
        return base@u-rhs+radiating.outward(u+offsets)

    def scale_of(u):
        return max(float(np.max(abs(base)@abs(u)+abs(rhs)+radiating.magnitude(u+offsets))),
                   np.finfo(float).tiny)

    def solve_increment(tangent, residual):
        correction = np.zeros(n)
        if len(free):
            system = (base+tangent)[free][:, free].tocsc()
            correction[free] = splu(system).solve(-residual[free])
        return correction

    step = getattr(radiating, "newton", None)     # natural convection: the shared loop, HeatNewtonError
    if step is not None:
        return step(offsets, to_numpy(first).copy(), fixed, free, residual_of, solve_increment, scale_of)
    return _radiation_newton(radiating, offsets, to_numpy(first).copy(), fixed, free, residual_of,
                             solve_increment, scale_of)
