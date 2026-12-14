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
from .core.checks import readonly_copy, real_array, real_value
from .core.loads import ElementSource, source_load
from .core.measure import ScalarMeasure
from .core import solve as core_solve
from .core.sparse import CooMatrix
from .core.triangles import triangle_geometry
from . import _heat_newton as _heat_newton_module
from ._heat_newton import HeatNewtonError, MaterialStateError, newton as _heat_newton
from ._natural_convection import NonlinearEdges, natural_convection_2d
from ._radiation import (RadiationNewtonError, newton as _radiation_newton, refuse_nonpositive,
                         surface_radiation)
from ._enclosure_radiation import enclosure_radiation as _enclosure_radiation
from ._heat_kernels import component_offsets as _offsets, scalar_boundary_system as _scalar_boundary_system
from ._public import ResultSurface, outward_from_inward, refuse_text

# Public names. Internal: the boundary system (galerkin._heat_kernels, re-exported by galerkin.kernels) and
# solve_steady_heat_outward, the outward-form body that galerkin's own callers use (outside __all__).
__all__ = ["SteadyHeatResult", "PlanarSteadyHeatResult", "AxisymmetricSteadyHeatResult", "solve_steady_heat",
           "ElementHeatSource", "RadiationNewtonError", "EnclosureViewFactors", "enclosure_view_factors",
           "ThermalConductivityModel", "HeatNewtonError"]


@dataclass(frozen=True)
class ThermalConductivityModel:
    """Vector k(T) callback in W/(m K) and its inclusive valid Kelvin interval.

    ``evaluate`` takes a read-only one-dimensional array of element-mean temperatures (K) and returns
    k > 0 of that shape; ``derivative`` (optional) returns dk/dT in W/(m K^2) on the same array. The
    solve evaluates k on each triangle's mean nodal temperature, once per triangle, after checking
    that its three nodes lie in ``temperature_range``; without ``derivative`` the Newton tangent uses
    central differences of ``evaluate`` (one-sided at the ends of the range). Callbacks must be
    deterministic and must not mutate their input. No clipping or extrapolation occurs.
    """
    evaluate: object
    temperature_range: tuple
    derivative: object = None

    def __post_init__(self):
        if not callable(self.evaluate):
            raise ValueError("evaluate must be a deterministic vector callback")
        if self.derivative is not None and not callable(self.derivative):
            raise ValueError("derivative must be None or a deterministic vector callback")
        bounds = real_array(self.temperature_range, "temperature_range")
        if bounds.shape != (2,) or not 0 <= bounds[0] < bounds[1]:
            raise ValueError("temperature_range requires 0 <= min < max in K")
        object.__setattr__(self, "temperature_range", tuple(map(float, bounds)))


def _has_model(conductivity):
    if isinstance(conductivity, ThermalConductivityModel):
        return True
    return isinstance(conductivity, Mapping) and any(isinstance(v, ThermalConductivityModel)
                                                     for v in conductivity.values())


#: central-difference step of dk/dT relative to max(1 K, |T|): eps**(1/3), the 2D Joule rule
_DIFFERENCE_STEP = np.finfo(float).eps**(1/3)


class _ConductivityLaw:
    """k(T) per triangle for a model or a region table of models and constants (NumPy)."""

    def __init__(self, mesh, conductivity):
        cells = np.asarray(mesh.triangles)
        self.cells = cells
        if isinstance(conductivity, Mapping):
            names = getattr(mesh, "region_names", None)
            regions = getattr(mesh, "regions", None)
            if names is None or regions is None:
                raise ValueError("thermal_conductivity per region needs mesh.regions and mesh.region_names")
            unknown = [k for k in conductivity if k not in names]
            missing = [n for n in names if n not in conductivity]
            if unknown or missing:
                raise ValueError(f"thermal_conductivity regions must match mesh.region_names exactly; missing "
                                 f"{missing}, unknown {unknown}")
            regions = np.asarray(regions)
            self.groups = [(name, regions == i, conductivity[name]) for i, name in enumerate(names)]
        else:
            self.groups = [("all", slice(None), conductivity)]
        for name, _cells, law in self.groups:
            if isinstance(law, ThermalConductivityModel):
                continue
            value = real_value(law, f"thermal_conductivity[{name!r}]")
            if is_live(value):
                raise TypeError("a thermal conductivity model takes NumPy values only; a JAX or PyTorch value "
                                "is not supported with it")
            if tuple(value.shape) != () or not np.isfinite(float(value)) or float(value) <= 0:
                raise ValueError(f"thermal_conductivity[{name!r}] must be a finite scalar > 0")

    def models(self):
        return [(name, law) for name, _c, law in self.groups if isinstance(law, ThermalConductivityModel)]

    def admissible(self, temperature):
        for _name, cells, law in self.groups:
            if isinstance(law, ThermalConductivityModel):
                values = temperature[self.cells[cells]]
                lo, hi = law.temperature_range
                if values.size and (np.any(values < lo) or np.any(values > hi)):
                    return False
        return True

    def _means(self, temperature, cells, name, law):
        values = temperature[self.cells[cells]]
        lo, hi = law.temperature_range
        if values.size and (not np.all(np.isfinite(values)) or np.any(values < lo) or np.any(values > hi)):
            raise MaterialStateError(f"thermal conductivity model {name!r}: temperature "
                                     f"[{np.min(values)!r}, {np.max(values)!r}] K outside [{lo!r}, {hi!r}] K")
        return values.mean(axis=1)

    @staticmethod
    def _checked(values, shape, what):
        try:
            out = real_array(values, what)
        except (TypeError, ValueError) as exc:
            raise MaterialStateError(f"{what}: {exc}") from exc
        if out.shape != shape or not np.all(np.isfinite(out)):
            raise MaterialStateError(f"{what} must be finite with shape {shape}")
        return out

    def values(self, temperature):
        """(M,) k at the element-mean temperatures."""
        k = np.empty(len(self.cells))
        for name, cells, law in self.groups:
            if not isinstance(law, ThermalConductivityModel):
                k[cells] = float(law)
                continue
            mean = self._means(temperature, cells, name, law)
            if not mean.size:
                continue
            out = self._checked(law.evaluate(readonly_copy(mean)), mean.shape,
                                f"thermal conductivity of model {name!r}")
            if np.any(out <= 0):
                raise MaterialStateError(f"thermal conductivity of model {name!r} must be > 0")
            k[cells] = out
        return k

    def slopes(self, temperature):
        """(M,) dk/dT at the element-mean temperatures (0 for a constant)."""
        d = np.zeros(len(self.cells))
        for name, cells, law in self.groups:
            if not isinstance(law, ThermalConductivityModel):
                continue
            mean = self._means(temperature, cells, name, law)
            if not mean.size:
                continue
            what = f"thermal conductivity derivative of model {name!r}"
            if law.derivative is not None:
                d[cells] = self._checked(law.derivative(readonly_copy(mean)), mean.shape, what)
                continue
            lo, hi = law.temperature_range
            step = _DIFFERENCE_STEP*np.maximum(1.0, np.abs(mean))
            up = np.minimum(mean+step, hi)
            down = np.maximum(mean-step, lo)
            k_up = self._checked(law.evaluate(readonly_copy(up)), mean.shape, what)
            k_down = self._checked(law.evaluate(readonly_copy(down)), mean.shape, what)
            d[cells] = (k_up-k_down)/(up-down)
        return d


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
    with every mesh.region_names entry; k may also be a ThermalConductivityModel
    (k(T) on each triangle's mean nodal temperature, alone or per region beside
    constants): the solve is then nonlinear, by Newton's method on the exact tangent
    from the linear solve at the mean prescribed temperature (galerkin._heat_newton,
    shared with radiation), and raises HeatNewtonError if it does not converge; NumPy
    values only, refused with motion; the result also carries thermal_conductivity
    (M,) and newton_residuals. See docs/packages/galerkin/thermal_nonlinear_conductivity.md.
    heat_source_density is Q in W/m^3: a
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
    law = None
    if _has_model(conductivity):
        if motion is not None:
            raise ValueError("a thermal conductivity model is not supported with motion (a shape derivative of "
                             "the nonlinear solve is not implemented)")
        law = _ConductivityLaw(mesh, conductivity)
    if motion is not None:
        from ._moving import solve_steady_heat_moving
        return solve_steady_heat_moving(mesh, motion, thermal_conductivity=conductivity,
                                        prescribed_temperature=dirichlet, heat_source_density=heat_source,
                                        outward_heat_flux=outward_flux, convection=convection,
                                        coordinate_system=coordinate_system)
    if law is None and not is_per_region(conductivity):
        k = real_value(conductivity, "thermal_conductivity")
        if tuple(k.shape) != () or to_numpy(k) <= 0:
            raise ValueError("thermal_conductivity must be a finite scalar > 0")
        k = k if is_live(k) else float(k)
    p, t, area, _boundary, count, labels = triangle_geometry(mesh)
    measure = ScalarMeasure(mesh, coordinate_system)
    if law is None and is_per_region(conductivity):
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
    unit = None
    if law is not None:
        k, unit = _model_start(law, mesh, measure, prescribed, anchors, constrained)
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
    if law is not None and backend_of(xp) is not Backend.NUMPY:
        raise TypeError("a thermal conductivity model takes NumPy values only; a JAX or PyTorch input is not "
                        "supported with it")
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
        if law is not None:
            increment, history = _model_increment(law, unit, cells, radiating if active else None, K_numbers,
                                                  H_numbers, stiffness, H, xp, to_numpy(offsets)[labels],
                                                  shifted_rhs, shifted_bc, prescribed, len(p),
                                                  radiant=radiant is not None)
            k = law.values(to_numpy(increment+offsets[labels]))
            stiffness = _coo(xp, forms.matrix(cells, cells, k[:, None, None]*unit, (len(p), len(p))))
            K_numbers = _numbers(stiffness)
        elif active:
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
    if law is not None:
        result.newton_residuals = tuple(history)
        result.thermal_conductivity = readonly_copy(k)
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


def _model_start(law, mesh, measure, prescribed, anchors, constrained):
    """``(k, unit)`` of a solve with a conductivity model: k (M,) at the start temperature T_s, and the
    element stiffness of k = 1 (with the axisymmetric 2 pi r factor). T_s is the mean of the prescribed
    temperatures, or without any the mean of the components' anchors (their first convection or
    radiation ambient). A prescribed temperature outside the range of a model whose triangle holds its
    node, or a T_s outside a model's range, is refused (ValueError)."""
    cells = law.cells
    for name, region, model in law.groups:
        if not isinstance(model, ThermalConductivityModel):
            continue
        lo, hi = model.temperature_range
        nodes = np.unique(cells[region])
        for node in nodes[np.isin(nodes, list(prescribed))].tolist():
            value = float(prescribed[node])
            if not lo <= value <= hi:
                raise ValueError(f"prescribed_temperature {value!r} K at node {node} lies outside the range "
                                 f"[{lo!r}, {hi!r}] K of thermal conductivity model {name!r}")
    values = [float(v) for v in prescribed.values()] or [float(a) for a, c in zip(anchors, constrained) if c]
    start = float(np.mean(values))
    try:
        k = law.values(np.full(len(mesh.nodes), start))
    except MaterialStateError as exc:
        raise ValueError(f"the start temperature {start!r} K (the mean of the prescribed temperatures, or of the "
                         f"ambient temperatures without any) is outside a model's range: {exc}") from None
    unit = kernels.p1_stiffness(mesh, 1.0)
    if measure.axisymmetric:
        unit = unit*np.asarray(measure.cell_factor())[:, None, None]
    return k, np.asarray(unit)


def _model_increment(law, unit, cells, radiating, K_numbers, H_numbers, stiffness, H, xp, offsets, shifted_rhs,
                     shifted_bc, prescribed, n, *, radiant=True):
    """(increment, Newton residual history) of a steady solve with a conductivity model (and the nonlinear edge
    terms, radiation and natural convection, when ``radiating`` is given; ``radiant`` says whether radiation is
    among them, which names the error), on NumPy numbers.

    The first field solves the linear system with k at the start temperature (``stiffness``) and, with
    radiation, the radiation linearized at the ambient temperature. Newton's method on the exact tangent
    of the discretization then solves K(k(T)) u + H u - shifted_rhs (+ R(u + offsets)) = 0 on the free
    nodes, k on each triangle's mean nodal temperature: the tangent is K(k) plus (dk/dT / 3) (E T) x 1
    per triangle, E the stiffness of k = 1 (galerkin._heat_newton)."""
    from scipy.sparse import coo_array
    blocks = [stiffness, H]
    load = shifted_rhs
    if radiating is not None:
        linear_matrix, linear_load = radiating.linearized()
        blocks.append(_coo(xp, linear_matrix))
        load = shifted_rhs+linear_load-linear_matrix@offsets
    first = core_solve.solve_dirichlet(blocks, load, shifted_bc)
    rows = np.repeat(cells, 3, axis=1).ravel()
    cols = np.tile(cells, (1, 3)).ravel()

    def assemble(local):
        return coo_array((local.ravel(), (rows, cols)), shape=(n, n)).tocsr()

    rhs = to_numpy(shifted_rhs)
    fixed = np.array(sorted(prescribed), dtype=int)
    free = np.setdiff1d(np.arange(n), fixed)

    def conduction(u):
        return assemble(law.values(u+offsets)[:, None, None]*unit)

    def residual_of(u):
        r = conduction(u)@u+H_numbers@u-rhs
        return r if radiating is None else r+radiating.outward(u+offsets)

    def scale_of(u):
        part = abs(conduction(u)+H_numbers)@abs(u)+abs(rhs)
        if radiating is not None:
            part = part+radiating.magnitude(u+offsets)
        return max(float(np.max(part)), np.finfo(float).tiny)

    def tangent_of(temperature):
        k = law.values(temperature)
        slope = law.slopes(temperature)
        flux = np.einsum("eij,ej->ei", unit, temperature[cells])
        local = k[:, None, None]*unit+(slope/3)[:, None, None]*flux[:, :, None]*np.ones((1, 1, 3))
        tangent = assemble(local)
        return tangent if radiating is None else tangent+radiating.tangent(temperature)

    def solve_increment(tangent, residual):
        correction = np.zeros(n)
        if len(free):
            correction[free] = splu((H_numbers+tangent)[free][:, free].tocsc()).solve(-residual[free])
        return correction

    def admissible(temperature):
        ok = law.admissible(temperature)
        return ok and (radiating is None or bool(np.all(temperature[radiating.nodes] > 0)))

    if radiating is None:
        error, subject = HeatNewtonError, "nonlinear heat solve"
        inadmissible = "Newton step keeps a node outside a thermal conductivity model's range"
    elif not radiant:
        # natural convection only: the error of its own solve (HeatNewtonError); its nodes are never halved
        error, subject = HeatNewtonError, "nonlinear heat solve with a thermal conductivity model"
        inadmissible = "Newton step keeps a node outside a thermal conductivity model's range"
    else:
        error, subject = RadiationNewtonError, "radiating heat solve with a thermal conductivity model"
        inadmissible = ("Newton step keeps a node outside a thermal conductivity model's range or a radiating "
                        "node at a nonpositive temperature")
    return _heat_newton(offsets, to_numpy(first).copy(), fixed, free, residual_of, solve_increment, scale_of,
                        tangent_of=tangent_of, admissible=admissible, subject=subject, inadmissible=inadmissible,
                        error=error, max_iterations=_heat_newton_module.MAX_ITERATIONS)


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
