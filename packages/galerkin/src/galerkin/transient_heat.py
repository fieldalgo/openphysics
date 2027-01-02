# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Consistent-mass backward-Euler heat histories on a fixed SI P1 mesh.

Explicit submodule only. See docs/packages/galerkin/transient_heat.md; conductivity, heat
capacity and a constant source may be piecewise constant on named mesh regions
(docs/packages/galerkin/multimaterial.md). Finite Kelvin values are
mathematical inputs, not a physical material-domain or positivity certificate.

Exterior edges may carry an inward heat flux and convection h*(T-T_amb) with the
steady solver's input forms and signs (docs/packages/galerkin/thermal_flux_robin.md).
Each value may also depend on time, as callback(time) or callback(position,
outward_normal, time); time-dependent data are sampled at the end of every
backward-Euler step, like prescribed-temperature and source callbacks. H is
assembled once unless h itself varies in time.

Material, source, Dirichlet, boundary and initial values may be JAX or PyTorch
values (callbacks may return them); the histories are then arrays of that
library and carry reverse-mode derivatives through every step (all steps are
kept). NumPy inputs compute exactly as before.

The public function takes keyword-only SI quantities under registry names, with the
inward heat flux (positive enters the body). It negates the inward values once and
calls the internal ``solve_transient_heat_outward`` (outside ``__all__``), which keeps
the outward form galerkin's own callers use (the moving-mesh solve).
"""
from dataclasses import dataclass, fields
import importlib
import inspect
import sys
from types import MappingProxyType
from collections.abc import Mapping

import numpy as np
from scipy.sparse import issparse
from .core.solve import splu

from .mesh import Mesh
from ._heat_balance import BALANCE_TOLERANCE, balance_accepted
from ._phase_change_regions import balance_kept as _shared_balance_kept
from .materials import is_per_region, region_index, region_property
from .core import forms, kernels
from .core import solve as core_solve
from .core.backend import Backend, backend_of, is_live, lift, live_namespace, scatter_add, to_numpy
from .core.boundary import evaluate_scalar_boundary, scalar_boundary_geometry
from .core.checks import real_array, real_value
from .core.loads import source_load
from .core.measure import ScalarMeasure
from .core.sparse import CooMatrix
from .core.triangles import triangle_geometry
from .postprocess import element_gradient
from ._heat_kernels import scalar_boundary_system as _scalar_boundary_system
from ._radiation import RadiationNewtonError, newton as _radiation_newton, refuse_nonpositive, surface_radiation
from . import _heat_newton as _heat_newton_module
from ._heat_newton import HeatNewtonError, MaterialStateError, newton as _heat_newton
from ._conductivity_law import ConductivityLaw as _ConductivityLaw, ThermalConductivityModel, has_model as _has_model
from ._public import ResultSurface, outward_from_inward, refuse_text

__all__ = ["TransientHeatStepError", "TransientHeatResult", "PlanarTransientHeatResult",
           "AxisymmetricTransientHeatResult", "solve_transient_heat", "RadiationNewtonError", "HeatNewtonError",
           "ThermalConductivityModel"]


class TransientHeatStepError(ValueError):
    """A chained sampling/solve/history failure; no successful partial result.

    ``time_index`` is the index into the requested times and ``time`` that time in s.
    """

    def __init__(self, time_index, *, time):
        refuse_text("time", time)
        self.time_index = int(time_index)
        self.time = float(time)
        super().__init__(
            f"transient heat failed at time index {self.time_index}, "
            f"time={self.time!r}")


def _refinement_rank(score, free_score):
    """The rank of a refinement candidate, smaller is better: its score, then its free residual. Near an ambient a
    first solve with a uniform error and its refinement can both score 1; the free residual then decides."""
    return (float(score), float(free_score))


def _balance_kept(imbalance, throughput, nodal_scale_sum, convective_level):
    """A component's heat balance holds: the heat solves' rule (galerkin._heat_balance.balance_accepted), or an
    imbalance within the rounding of the convection term's own summands and of the storage rate's (``convective_level``
    holds both here), the phase-change solves' shared rule (galerkin._phase_change_regions.balance_kept)."""
    return _shared_balance_kept(imbalance, throughput, nodal_scale_sum, convective_level, BALANCE_TOLERANCE,
                                accepted=balance_accepted)

def _scalar(value, name, positive=False):
    a = real_array(value, name)
    if a.shape != () or (positive and a <= 0):
        raise ValueError(f"{name} must be a finite {'positive ' if positive else ''}real scalar")
    return float(a)


def _value(value, name, positive=False):
    """``_scalar``, except that a JAX or PyTorch value stays live (as a 0-d array)."""
    if not is_live(value):
        return _scalar(value, name, positive)
    a = real_value(value, name)
    if tuple(a.shape) != () or (positive and to_numpy(a) <= 0):
        raise ValueError(f"{name} must be a finite {'positive ' if positive else ''}real scalar")
    return a


def _numbers(value):
    """NumPy numbers of a live value: a float for a scalar, else an array."""
    a = to_numpy(value)
    return float(a) if a.ndim == 0 else a


def _recorded(value):
    return value if is_live(value) else float(value)


def _finite(*arrays):
    if not all(np.all(np.isfinite(a)) for a in arrays):
        raise ValueError("derived transient heat data exceed finite numeric range")


def _owned(value, dtype):
    a = np.asarray(value, dtype=dtype)
    # Bytes backing owns a copy; no caller array or mutable mesh is retained.
    return np.frombuffer(a.tobytes(order="C"), dtype=dtype).reshape(a.shape)


_BOUNDARY_FORMS = ("callback(time) -> scalar", "callback(position, outward_normal) -> (Q,)",
                   "callback(position, outward_normal, time) -> (Q,)")
_TIMED = ("time", "field")


def _boundary_forms(data, name):
    """Classify every value of a boundary mapping: {tag: tuple of forms}.

    A value is "constant" (not callable), "static" (callback(position,
    outward_normal), sampled once, as in steady heat), "time" (callback(time)
    -> scalar) or "field" (callback(position, outward_normal, time) -> (Q,)),
    told apart by the number of required positional parameters. A callback with
    another count, a variadic positional parameter, two parameters one of which
    is named time/time_s, or no introspectable signature is refused here, before
    any sampling.
    """
    if data is None:
        return {}
    if not isinstance(data, Mapping):
        raise ValueError(f"{name} must map boundary edge tags to conditions")
    forms = {}
    for tag, condition in data.items():
        values = condition if isinstance(condition, (tuple, list)) else (condition,)
        kinds = []
        for value in values:
            if not callable(value):
                kinds.append("constant")
                continue
            try:
                parameters = list(inspect.signature(value).parameters.values())
            except (TypeError, ValueError):
                raise ValueError(
                    f"{name}[{tag!r}] callback has no introspectable signature; accepted forms: "
                    + ", ".join(_BOUNDARY_FORMS)) from None
            required = [p for p in parameters
                        if p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)
                        and p.default is p.empty]
            variadic = any(p.kind is p.VAR_POSITIONAL for p in parameters)
            misnamed = len(required) == 2 and any(p.name in ("time_s", "time") for p in required)
            if variadic or misnamed or len(required) not in (1, 2, 3):
                raise ValueError(
                    f"{name}[{tag!r}] callback must take exactly one of the forms "
                    + ", ".join(_BOUNDARY_FORMS)
                    + " (required positional parameters decide; a two-parameter callback "
                    "receives points and normals, never time)")
            kinds.append({1: "time", 2: "static", 3: "field"}[len(required)])
        forms[tag] = tuple(kinds)
    return forms


def _bound(data, forms, name, now):
    """``data`` with its time-dependent values evaluated (scalars) or bound (fields) at ``now``."""
    out = {}
    for tag, condition in data.items():
        sequence = isinstance(condition, (tuple, list))
        values = condition if sequence else (condition,)
        bound = []
        for value, kind in zip(values, forms[tag]):
            if kind == "time":
                bound.append(_value(value(now), f"{name}[{tag!r}] callback(time) value"))
            elif kind == "field":
                bound.append(lambda points, normals, value=value: value(points, normals, now))
            else:
                bound.append(value)
        out[tag] = tuple(bound) if sequence else bound[0]
    return out


def _coo(xp, matrix):
    """A CooMatrix with values in ``xp`` from a CooMatrix or a SciPy matrix."""
    if issparse(matrix):
        matrix = matrix.tocoo()
        return CooMatrix(matrix.row, matrix.col, lift(xp, matrix.data), matrix.shape)
    matrix = matrix.coalesce()
    return CooMatrix(matrix.rows, matrix.cols, lift(xp, matrix.values), matrix.shape)


def _scipy(matrix):
    """SciPy CSR numbers of a CooMatrix (as ``csr_array``) or of a SciPy sparse matrix or array."""
    if issparse(matrix):
        return matrix.tocsr()
    return CooMatrix(matrix.rows, matrix.cols, to_numpy(matrix.values), matrix.shape).to_scipy_array()


class TransientHeatResult(ResultSurface):
    """Base of the transient heat results: ``PlanarTransientHeatResult`` (``coordinate_system``
    "cartesian", nodal rates per metre of depth) and ``AxisymmetricTransientHeatResult``
    ("axisymmetric", rates and heat over the full revolution). Not constructed itself.

    Full copied read-only histories, O(Nt*(N+M)) memory, no downsampling. time (Nt,) s;
    node temperature (Nt,N) K; element heat_flux (Nt,M,2) W/m^2; the nodal generated
    heat rate (the source load, (Nt,N)), reaction, residual and heat storage rates
    ((Nt-1,N): no entry at t0); stored heat H and the thermal energy functional V
    ((Nt,), V in J K is NOT stored heat); prescribed_node_ids and their
    prescribed_temperature history (Nt,len) K; node_coordinates and triangles capture
    the mesh; thermal_conductivity and volumetric_heat_capacity are floats, or
    {region name: float} copies for per-region materials. The outward prescribed
    (G_n) and outward convective (C_n = H_n*T_n-B_n) heat rates are (Nt-1,N) step
    rates when inward_heat_flux or convection was given and None otherwise; the
    outward radiative heat rate (R_n, emissivity*sigma*(T_n^4-T_ambient^4) against each
    node's shape) is a (Nt-1,N) step rate when radiation was given and None otherwise;
    then storage_n = generated_n+reaction_n-G_n-C_n-R_n. newton_residuals holds, per
    step, the normalized free residuals of the Newton iterations of a radiating solve or of
    one with a thermal conductivity model (None otherwise). With a ThermalConductivityModel
    (alone or in the region table), thermal_conductivity is the (Nt,M) history of k W/(m K)
    on each triangle's mean nodal temperature, which the heat_flux history uses. ``.units`` maps every quantity field to its SI unit. Read-only
    arrays are not a cryptographic tamper/provenance guarantee.
    """

    def __post_init__(self):
        # JAX and PyTorch histories are kept as they are (they carry derivatives).
        integer = {"prescribed_node_ids", "triangles"}
        for f in fields(self):
            value = getattr(self, f.name)
            if isinstance(value, np.ndarray):
                dtype = np.dtype("<i8" if f.name in integer else "<f8")
                object.__setattr__(self, f.name, _owned(value, dtype))


_RATES = ("generated_heat_rate", "reaction_heat_rate", "residual_heat_rate", "heat_storage_rate",
          "outward_prescribed_heat_rate", "outward_convective_heat_rate", "outward_radiative_heat_rate")
_COMMON_UNITS = {"time": "s", "temperature": "K", "heat_flux": "W/m^2", "prescribed_temperature": "K",
                 "node_coordinates": "m", "thermal_conductivity": "W/(m K)",
                 "volumetric_heat_capacity": "J/(m^3 K)"}


@dataclass(frozen=True, eq=False)
class PlanarTransientHeatResult(TransientHeatResult):
    """A Cartesian (planar) transient heat history: nodal rates in W and heat in J per metre of depth.

    See ``TransientHeatResult``.
    """
    time: np.ndarray
    temperature: np.ndarray
    heat_flux: np.ndarray
    generated_heat_rate_per_depth: np.ndarray
    reaction_heat_rate_per_depth: np.ndarray
    residual_heat_rate_per_depth: np.ndarray
    heat_storage_rate_per_depth: np.ndarray
    stored_heat_per_depth: np.ndarray
    thermal_energy_functional_per_depth: np.ndarray
    prescribed_node_ids: np.ndarray
    prescribed_temperature: np.ndarray
    node_coordinates: np.ndarray
    triangles: np.ndarray
    thermal_conductivity: float | dict | np.ndarray
    volumetric_heat_capacity: float | dict
    outward_prescribed_heat_rate_per_depth: np.ndarray | None = None
    outward_convective_heat_rate_per_depth: np.ndarray | None = None
    outward_radiative_heat_rate_per_depth: np.ndarray | None = None
    newton_residuals: tuple | None = None

    coordinate_system = "cartesian"
    BASIS = "planar"
    UNITS = MappingProxyType({**_COMMON_UNITS, **{f"{name}_per_depth": "W/m" for name in _RATES},
                              "stored_heat_per_depth": "J/m", "thermal_energy_functional_per_depth": "J K/m"})


@dataclass(frozen=True, eq=False)
class AxisymmetricTransientHeatResult(TransientHeatResult):
    """An axisymmetric transient heat history: nodal rates in W and heat in J over the full revolution.

    See ``TransientHeatResult``. Its fields have no ``_per_depth``; asking for one raises
    AttributeError, which says why.
    """
    time: np.ndarray
    temperature: np.ndarray
    heat_flux: np.ndarray
    generated_heat_rate: np.ndarray
    reaction_heat_rate: np.ndarray
    residual_heat_rate: np.ndarray
    heat_storage_rate: np.ndarray
    stored_heat: np.ndarray
    thermal_energy_functional: np.ndarray
    prescribed_node_ids: np.ndarray
    prescribed_temperature: np.ndarray
    node_coordinates: np.ndarray
    triangles: np.ndarray
    thermal_conductivity: float | dict | np.ndarray
    volumetric_heat_capacity: float | dict
    outward_prescribed_heat_rate: np.ndarray | None = None
    outward_convective_heat_rate: np.ndarray | None = None
    outward_radiative_heat_rate: np.ndarray | None = None
    newton_residuals: tuple | None = None

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    UNITS = MappingProxyType({**_COMMON_UNITS, **{name: "W" for name in _RATES},
                              "stored_heat": "J", "thermal_energy_functional": "J K"})


def _transient_result(coordinate_system):
    """The result class of a solve in ``coordinate_system`` (validated by ScalarMeasure)."""
    return AxisymmetricTransientHeatResult if coordinate_system == "axisymmetric" else PlanarTransientHeatResult


def _element_matrices(mesh, k, capacity, measure):
    """Element (mass, stiffness) of ``measure``, in the coefficients' array libraries.

    Cartesian: the kernels of assemble_mass and assemble_stiffness, unchanged.
    Axisymmetric: the stiffness carries the exact cell factor 2*pi*r_centroid of
    its constant integrand (as steady heat), the mass the exact cubic moments
    of the linear radius (kernels.p1_mass_axisymmetric).
    """
    stiffness = kernels.p1_stiffness(mesh, k)
    if not measure.axisymmetric:
        return kernels.p1_mass(mesh, capacity), stiffness
    xp = live_namespace(stiffness)
    stiffness = stiffness*xp.asarray(measure.cell_factor())[:, None, None]
    return kernels.p1_mass_axisymmetric(mesh, capacity), stiffness


def _live_history(xp, mesh, k, capacity, initial, bc0, load0, times, steps, fixed, labels,
                  representatives, sample, advance, record, previous, checkpoint_every,
                  natural=None, measure=None):
    """Histories of a run with JAX or PyTorch inputs, in that library.

    Every step first runs on NumPy numbers (``advance``: refined and checked like
    a NumPy run). Its solution x0 then gets the adjoint correction
    x = x0 + A^{-1}(b - A x0): equal to x0 up to rounding, with exact derivatives
    with respect to every live input. That second pass has no checks, so it can
    be recomputed during the backward pass (``checkpoint_every``).
    ``natural`` is None or the Robin matrix H, assembled once (a time-dependent
    h is refused before this runs); ``sample`` then also returns the prescribed
    outward load and shifted ambient load of each step, which may vary in time.
    Returns temperature, flux, load, reaction, residual, storage, content,
    quadratic and Dirichlet histories, then with ``natural`` the prescribed
    outward load and convective outward histories.
    """
    n, cells = len(labels), np.asarray(mesh.triangles)
    try:
        def lifted(matrix):
            matrix = matrix.coalesce()
            return CooMatrix(matrix.rows, matrix.cols, lift(xp, matrix.values), matrix.shape)
        element_mass, element_stiffness = _element_matrices(mesh, k, capacity, measure)
        mass = lifted(forms.matrix(cells, cells, element_mass, (n, n)))
        stiffness = lifted(forms.matrix(cells, cells, element_stiffness, (n, n)))
        if not (np.array_equal(mass.rows, stiffness.rows) and np.array_equal(mass.cols, stiffness.cols)):
            raise ValueError("mass and stiffness patterns differ")
        k, initial = lift(xp, k), lift(xp, initial)
        offsets = initial[representatives][labels]
        if natural is not None:
            robin = _coo(xp, natural)
    except Exception as exc:
        raise TransientHeatStepError(0, time=times[0]) from exc

    def centered(values):
        return values-values[representatives][labels]

    def recorded(increment, load, bc, first=False):
        absolute = initial if first else increment+offsets
        mtemp = mass.matvec(absolute)
        flux = -(k[:, None] if k.ndim else k)*element_gradient(mesh, centered(increment))
        return absolute, flux, load, bc, xp.sum(mtemp), .5*(absolute@mtemp)

    def step_live(previous, step, bc, load, x0, outward_load=None, shifted_ambient=None):
        system = CooMatrix(mass.rows, mass.cols, mass.values/step+stiffness.values, (n, n))
        rhs = load+mass.matvec(previous)/step
        if natural is not None:
            system = system+robin
            rhs = rhs+shifted_ambient-outward_load
        x0 = lift(xp, x0)
        delta = core_solve.solve_dirichlet(
            system, rhs-system.matvec(x0),
            {tuple(fixed): bc-offsets[fixed]-x0[fixed]} if len(fixed) else {})
        current = x0+delta
        stored = mass.matvec((current-previous)/step)
        residual = stored+stiffness.matvec(centered(current))-load
        if natural is None:
            return current, (*recorded(current, load, bc), stored, residual,
                             scatter_add(xp, n, fixed, residual[fixed]))
        # H does not annihilate the component offset: C = H*u-shifted_B = H*T-B.
        convective = robin.matvec(current)-shifted_ambient
        residual = residual+convective+outward_load
        return current, (*recorded(current, load, bc), stored, residual,
                         scatter_add(xp, n, fixed, residual[fixed]), outward_load, convective)

    def block(previous, sizes, bcs, loads, x0s, *naturals):
        columns = []
        for step, bc, load, x0, *extra in zip(sizes, bcs, loads, x0s, *naturals):
            previous, out = step_live(previous, step, bc, load, x0, *extra)
            columns.append(out)
        return previous, tuple(xp.stack(column) for column in zip(*columns))

    # Pass 1: NumPy numbers, checks and step errors exactly as for NumPy inputs.
    data = []
    for index, step in enumerate(steps, start=1):
        try:
            bc, load, boundary = sample(index)
            bc_n, load_n = to_numpy(bc), to_numpy(load)
            boundary_n = None if boundary is None else (
                boundary[0], to_numpy(boundary[1]), to_numpy(boundary[2]))
            current = advance(previous, bc_n, load_n, step, boundary_n)[0]
            record(index, current, load_n, bc_n)
            previous = current.copy()
            entry = (float(step), lift(xp, bc, xp.float64), lift(xp, load), current)
            if natural is not None:
                entry += (lift(xp, boundary[1]), lift(xp, boundary[2]))
            data.append(entry)
        except Exception as exc:
            raise TransientHeatStepError(index, time=times[index]) from exc

    # Pass 2: derivatives, in blocks of checkpoint_every steps (one block by default).
    try:
        first = recorded(initial-offsets, lift(xp, load0), lift(xp, bc0, xp.float64), first=True)
        state, blocks = initial-offsets, []
        size = checkpoint_every or max(len(data), 1)
        for start in range(0, len(data), size):
            sizes, bcs, loads, x0s, *naturals = zip(*data[start:start+size])
            run = _checkpointed(xp, block, sizes) if checkpoint_every else (
                lambda prev, b, l, x, *nat, sizes=sizes: block(prev, sizes, b, l, x, *nat))
            state, columns = run(state, list(bcs), list(loads), list(x0s),
                                 *(list(column) for column in naturals))
            blocks.append(columns)
        nodal = [xp.concat([xp.stack([first[j]]), *(b[j] for b in blocks)]) for j in range(6)]
        stepped = [xp.concat([b[j] for b in blocks]) for j in range(6, 9 if natural is None else 11)]
    except Exception as exc:
        raise TransientHeatStepError(len(times)-1, time=times[-1]) from exc
    temperature, flux, loads, bcs, content, quadratic = nodal
    storage, residual, reaction = stepped[:3]
    return (temperature, flux, loads, reaction, residual, storage, content, quadratic, bcs,
            *stepped[3:])


def _checkpointed(xp, block, sizes):
    """``block`` for these step sizes, recomputed in the backward pass instead of stored."""
    def run(previous, bcs, loads, x0s, *naturals):
        return block(previous, sizes, bcs, loads, x0s, *naturals)
    if backend_of(xp) is Backend.JAX:
        return sys.modules["jax"].checkpoint(run)
    checkpoint = importlib.import_module("torch.utils.checkpoint").checkpoint   # torch is loaded
    return lambda *args: checkpoint(run, *args, use_reentrant=False)


def solve_transient_heat(mesh, *, thermal_conductivity, volumetric_heat_capacity, time, initial_temperature,
                         prescribed_temperature, heat_source_density=None, inward_heat_flux=None,
                         convection=None, radiation=None, checkpoint_every=None, coordinate_system="cartesian",
                         motion=None):
    """Solve c*dT/dt-div(k*grad T)=Q, backward Euler with consistent mass, in SI.

    thermal_conductivity k>0 W/(m K) and volumetric_heat_capacity c>0 J/(m^3 K),
    each a scalar or {region name: value} over mesh.region_names; time: explicit
    increasing nonnegative seconds (at least two); initial_temperature: finite
    (N,) K. Finite negative K and signed sources are allowed; no clamping,
    maximum principle or physical temperature validity is implied.
    prescribed_temperature: fixed integer node (exterior or interior) -> scalar
    K or callback(time). heat_source_density: Q, a scalar W/m^3 (or {region
    name: Q}) or callback(position, time)->exactly (Q,) W/m^3; None (the
    default) is no source. inward_heat_flux maps mesh.boundary_edges tags to the
    normal heat flux entering the body (W/m^2, positive in) and convection maps
    tags to (h, ambient) with h>=0 (W/(m^2 K), K), as in
    galerkin.thermal.solve_steady_heat. Each of them is a scalar, a
    callback(position, outward_normal)->exactly (Q,) sampled once, a
    callback(time)->scalar or a callback(position, outward_normal, time)
    ->exactly (Q,); the last two are sampled at time[0] for validation and then
    at the END of every step (like prescribed-temperature and source callbacks).
    The form is decided by the number of required positional parameters (the
    callbacks are called positionally); other signatures are refused before
    sampling. A time-dependent h is refused with JAX or PyTorch inputs.
    radiation maps tags to (emissivity, ambient_temperature) as in
    galerkin.thermal.solve_steady_heat (0<=emissivity<=1, ambient>0 K). The emissivity is a
    scalar or callback(position, outward_normal); the ambient temperature may also take the
    two time-dependent forms of the convection data, callback(time) -> scalar or
    callback(position, outward_normal, time) -> (Q,), sampled at the END of every step like
    them (a thermal cycle of the surroundings). The surface also loses
    emissivity*sigma*(T^4-ambient^4). Every backward-Euler step is then solved by
    Newton's method on the exact tangent from the previous state; a step that does not
    converge raises TransientHeatStepError from RadiationNewtonError. Radiation takes
    NumPy values only and is refused with motion; the initial temperature on radiating
    nodes and every prescribed temperature must then be > 0 K. With every emissivity 0
    the histories are those without radiation, bit for bit. See
    docs/packages/galerkin/thermal_radiation.md.
    thermal_conductivity may also be a galerkin.thermal.ThermalConductivityModel (alone or
    in the region table): k(T) on each triangle's mean nodal temperature, c constant; the
    result's thermal_conductivity is then the (Nt, M) history of k on the triangles.
    Every backward-Euler step is then solved by Newton's method on the exact tangent
    (galerkin._heat_newton) from the previous state, with radiation in the same Newton.
    An initial temperature outside a model's range raises TransientHeatStepError(0), a
    prescribed temperature outside it at step i TransientHeatStepError(i), both from
    ValueError; a step that does not converge raises TransientHeatStepError from
    HeatNewtonError (RadiationNewtonError with radiation). A model takes NumPy values only
    (a JAX or PyTorch input raises TypeError) and is refused with motion. See
    docs/packages/galerkin/thermal_nonlinear_conductivity.md.
    checkpoint_every, coordinate_system and motion are as below; an axisymmetric
    solve returns an AxisymmetricTransientHeatResult (rates in W and heat in J over
    the revolution), otherwise a PlanarTransientHeatResult (per metre of depth).
    motion=galerkin.shape.MeshMotion(design_velocity, t) moves the nodes.

    A str for a quantity raises TypeError (SI numbers only). The inward flux is
    negated once, as 0.0 - x (a callback's checked float result likewise), and the
    outward-form solve runs exactly as before; see galerkin._public.
    """
    outward_flux = outward_from_inward(inward_heat_flux, "inward_heat_flux")     # a non-mapping: ValueError
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity), ("time", time),
                        ("initial_temperature", initial_temperature),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection), ("radiation", radiation)):
        refuse_text(name, value)
    return solve_transient_heat_outward(
        mesh, conductivity=thermal_conductivity, volumetric_heat_capacity=volumetric_heat_capacity, time_s=time,
        initial_temperature_k=initial_temperature, dirichlet=prescribed_temperature,
        heat_source=0.0 if heat_source_density is None else heat_source_density,
        outward_flux=outward_flux, convection=convection, radiation=radiation,
        checkpoint_every=checkpoint_every, coordinate_system=coordinate_system, motion=motion)


def solve_transient_heat_outward(mesh, *, conductivity, volumetric_heat_capacity,
                          time_s, initial_temperature_k, dirichlet,
                          heat_source=0.0, outward_flux=None, convection=None, radiation=None,
                          checkpoint_every=None, coordinate_system="cartesian", motion=None):
    """Solve c*dT/dt-div(k*grad T)=Q, BE with consistent mass, SI units (the outward form).

    The body of solve_transient_heat before the galerkin step, for galerkin's own callers.

    k>0 W/(m K), c>0 J/(m^3 K), explicit increasing nonnegative seconds,
    finite initial (N,) K. Finite negative K and signed sources are allowed;
    no clamping, maximum principle or physical temperature validity is implied.
    dirichlet: fixed integer node (exterior or interior) -> scalar K or callback(time_s).
    Q: scalar W/m^3 or callback(points_m,time_s)->exactly(Q,) W/m^3.
    outward_flux maps mesh.boundary_edges tags to g (W/m^2), convection maps
    tags to (h, ambient) with h>=0 (W/(m^2 K), K): q.n = g+h*(T-ambient) as in
    galerkin.thermal.solve_steady_heat. Each of g, h and ambient is a scalar, a
    callback(points_m, outward_normals)->exactly (Q,) sampled once, a
    callback(time_s)->scalar or a callback(points_m, outward_normals, time_s)
    ->exactly (Q,); the last two are sampled at time_s[0] for validation and
    then at the END of every step (t_{n+1}, like Dirichlet and source
    callbacks). The form is decided by the number of required positional
    parameters; other signatures are refused before sampling. H is assembled
    once unless h varies in time; G and B are re-evaluated whenever any
    boundary value varies. Other edges are insulated; no anchor is required on
    a transient component. A time-dependent h is refused with JAX or PyTorch
    inputs (time-dependent g and ambient are supported there).
    k, c and a constant Q may each be {region name: value} over mesh.region_names.
    Pure callbacks/no concurrent input mutation. Time-local failures are chained
    with index/time, no partial result; external callback side effects persist.

    JAX or PyTorch inputs keep every step for the reverse pass by default.
    checkpoint_every=m (int >= 1) keeps only every m-th state and recomputes the
    steps between during the backward pass: less memory, more time. It does not
    change values and has no effect on NumPy inputs.

    coordinate_system="axisymmetric" interprets coordinates as (r,z), r>=0,
    and integrates the full revolution with the measure 2*pi*r as
    galerkin.thermal.solve_steady_heat: mass, stiffness, source and boundary
    samples are weighted (the consistent mass is the exact cubic moment of the
    linear radius), nodal rates and the heat content are then W and J over the
    revolution (result.nodal_rate_unit "W"; the field names keep their
    Cartesian spelling), the element flux stays W/m^2, Dirichlet data on the
    axis alone and nonzero flux or h on the axis are refused, and the axis
    needs no condition. The default is bit-for-bit the Cartesian solve.

    motion=galerkin.shape.MeshMotion(design_velocity, t) solves on the nodes X0 +
    t*design_velocity; the initial and Dirichlet temperatures move with their nodes and
    every history carries the derivative with respect to the JAX or PyTorch
    scalar t (docs/packages/galerkin/shape_derivative.md).

    radiation maps tags to (emissivity, ambient) as solve_transient_heat documents.
    """
    if motion is not None and radiation is not None:
        raise ValueError("radiation is not supported with motion (a shape derivative of the nonlinear "
                         "radiating solve is not implemented)")
    model = _has_model(conductivity)
    if motion is not None and model:
        raise ValueError("a thermal conductivity model is not supported with motion (a shape derivative of the "
                         "nonlinear solve is not implemented)")
    if motion is not None:
        from ._moving import solve_transient_heat_moving
        return solve_transient_heat_moving(
            mesh, motion, thermal_conductivity=conductivity, volumetric_heat_capacity=volumetric_heat_capacity,
            time=time_s, initial_temperature=initial_temperature_k, prescribed_temperature=dirichlet,
            heat_source_density=heat_source, outward_heat_flux=outward_flux, convection=convection,
            checkpoint_every=checkpoint_every, coordinate_system=coordinate_system)
    if checkpoint_every is not None and (
            isinstance(checkpoint_every, (bool, np.bool_))
            or not isinstance(checkpoint_every, (int, np.integer)) or checkpoint_every < 1):
        raise ValueError("checkpoint_every must be None or an integer >= 1")
    regional = [is_per_region(v) for v in (conductivity, volumetric_heat_capacity, heat_source)]
    k = conductivity if regional[0] or model else _value(conductivity, "thermal_conductivity", True)
    capacity = (volumetric_heat_capacity if regional[1]
                else _value(volumetric_heat_capacity, "volumetric_heat_capacity", True))
    times = real_array(time_s, "time").copy()
    if times.ndim != 1 or len(times) < 2 or np.any(times < 0):
        raise ValueError("time must be nonnegative 1D seconds with at least two entries")
    with np.errstate(over="ignore", invalid="ignore"):
        steps = np.diff(times)
    if not np.all(np.isfinite(steps)) or np.any(steps <= 0):
        raise ValueError("time differences must be finite and strictly positive")

    p, t, area, _exterior, count, labels = triangle_geometry(mesh)
    measure = ScalarMeasure(mesh, coordinate_system)
    p, t = p.copy(), t.copy()
    # Geometry is validated before Mesh can cast indices or repair orientation.
    record_k, record_c = k, capacity
    if any(regional):
        regions, names = region_index(mesh)
        private_mesh = Mesh(p.copy(), t.copy(), boundary={}, regions=regions.copy(),
                            region_names=list(names))
        # Validate before recording, so a bad value gets the labelled message.
        if regional[0] and not model:
            k = region_property(private_mesh, conductivity, "thermal_conductivity", positive=True,
                                live=True)
            record_k = {str(n): _recorded(conductivity[n]) for n in names}
        if regional[1]:
            capacity = region_property(private_mesh, volumetric_heat_capacity,
                                       "volumetric_heat_capacity", positive=True, live=True)
            record_c = {str(n): _recorded(volumetric_heat_capacity[n]) for n in names}
        if regional[2]:
            region_property(private_mesh, heat_source, "heat_source_density", live=True)
    else:
        private_mesh = Mesh(p.copy(), t.copy(), boundary={})
    law = None
    if model:
        # A live constant in the region table raises TypeError here, before any step.
        law = _ConductivityLaw(private_mesh, conductivity)
    # Boundary edge selections are copied as given, so natural-condition
    # sampling validates the caller's actual arrays, as steady heat does.
    private_mesh.boundary_edges = {tag: np.array(edges) for tag, edges in mesh.boundary_edges.items()}
    initial = real_value(initial_temperature_k, "initial_temperature")
    initial = initial if is_live(initial) else initial.copy()
    if tuple(initial.shape) != (len(p),):
        raise ValueError("initial_temperature must have exactly shape (N,)")
    if not isinstance(dirichlet, Mapping):
        raise ValueError("prescribed_temperature must map integer nodes to Kelvin values")
    conditions = {}
    for node, value in dirichlet.items():
        if (isinstance(node, (bool, np.bool_))
                or not isinstance(node, (int, np.integer))
                or not 0 <= node < len(p)):
            raise ValueError("prescribed_temperature nodes must be integer node indices inside the mesh's "
                             f"{len(p)} nodes")
        conditions[int(node)] = value if callable(value) else _value(value, "prescribed_temperature value")
    measure.check_axis_dirichlet(conditions)
    fixed = np.array(sorted(conditions), dtype=int)
    free = np.setdiff1d(np.arange(len(p)), fixed)
    source = (heat_source if callable(heat_source) or regional[2]
              else _value(heat_source, "heat_source_density"))
    flux_forms = _boundary_forms(outward_flux, "inward_heat_flux")
    convection_forms = _boundary_forms(convection, "convection")
    natural = outward_flux is not None or convection is not None
    # Static data are sampled once, exactly as before; H is reassembled per step
    # only when h itself varies in time, G and B whenever any value does.
    timed_h = any(kinds[:1] and kinds[0] in _TIMED for kinds in convection_forms.values())
    timed = timed_h or any(kind in _TIMED for forms_ in (flux_forms, convection_forms)
                           for kinds in forms_.values() for kind in kinds)
    # NumPy numbers of every live input drive the step and its checks; live values
    # only add derivatives (see _live_history).
    k_live, capacity_live, initial_live = k, capacity, initial
    k, capacity, initial = (_numbers(a) if is_live(a) else a for a in (k, capacity, initial))
    # One constant offset per component throughout the run, never a per-step
    # redefinition. K annihilates these constants; the mass derivative is zero.
    representatives = np.array([np.flatnonzero(labels == c)[0] for c in range(count)])
    natural_live = None

    def natural_system(now):
        """(H, G, shifted_B) of the boundary data sampled at ``now``, live if an input is.

        H does not annihilate the component offsets, so the ambient load is
        shifted by them as in steady heat: shifted_B integrates h*(ambient-offset
        of the component). The offsets are the initial temperatures throughout.
        """
        flux_now = None if outward_flux is None else _bound(outward_flux, flux_forms, "inward_heat_flux", now)
        convection_now = (None if convection is None
                          else _bound(convection, convection_forms, "convection", now))
        samples = measure.boundary_samples(
            evaluate_scalar_boundary(geometry, flux_now, convection_now, live=True),
            tags=[g[1] for g in geometry])
        anchors = [initial_live[r] for r in representatives]
        robin, outward, _, shifted = _scalar_boundary_system(samples, len(p), labels, anchors,
                                                            np.ones(count, dtype=bool))
        return robin, outward, shifted

    try:
        if law is not None:
            try:
                k = law.values(np.asarray(initial, dtype=float))
            except MaterialStateError as exc:
                raise ValueError(f"initial_temperature: {exc}") from exc
            unit = kernels.p1_stiffness(private_mesh, 1.0)
            if measure.axisymmetric:
                unit = unit*np.asarray(measure.cell_factor())[:, None, None]
            unit = np.asarray(unit)
            # One (Nt, M) history of k; the per-step stiffness is K(k) = sum k_e E_e.
            conductivity_history = np.empty((len(times), len(t)))
            record_k = conductivity_history
        element_mass, element_stiffness = _element_matrices(private_mesh, k, capacity, measure)
        cells = private_mesh.triangles
        mass = forms.matrix(cells, cells, element_mass, (len(p), len(p))).to_scipy_array()
        stiffness = forms.matrix(cells, cells, element_stiffness, (len(p), len(p))).to_scipy_array()
        _finite(mass.data, stiffness.data)
        if np.any(mass.diagonal() <= 0):
            raise ValueError("consistent mass lost positive diagonal at this numeric scale")
        offsets = initial[representatives][labels]
        with np.errstate(over="ignore", invalid="ignore"):
            initial_increment = initial-offsets
        _finite(initial_increment)
        if natural:
            # Edges are validated once; values are sampled here at times[0] and,
            # when they depend on time, again at the end of every step.
            geometry = scalar_boundary_geometry(private_mesh, p, t, conditions, outward_flux,
                                                convection)
            natural_live = natural_system(float(times[0]))
            robin_matrix = _scipy(natural_live[0])
            outward_load, shifted_ambient = (to_numpy(a) for a in natural_live[1:])
            _finite(robin_matrix.data, outward_load, shifted_ambient)
            boundary0 = (robin_matrix, outward_load, shifted_ambient)

        nt, n, cells = len(times), len(p), len(t)
        temperature = np.empty((nt, n))
        flux = np.empty((nt, cells, 2))
        loads = np.empty((nt, n))
        reactions = np.empty((nt-1, n))
        residuals = np.empty((nt-1, n))
        storage = np.empty((nt-1, n))
        content = np.empty(nt)
        quadratic = np.empty(nt)
        boundary_values = np.empty((nt, len(fixed)))
        convective_history = np.empty((nt-1, n)) if natural else None
        prescribed_history = np.empty((nt-1, n)) if natural else None
        radiation_forms = _boundary_forms(radiation, "radiation") if isinstance(radiation, Mapping) else {}
        for tag, kinds in radiation_forms.items():
            if kinds[:1] and kinds[0] in _TIMED:
                raise ValueError(f"radiation[{tag!r}] emissivity must not depend on time (a scalar or "
                                 "callback(position, outward_normal)); only the ambient temperature may")
        timed_radiation = any(kind in _TIMED for kinds in radiation_forms.values() for kind in kinds)

        def radiation_at(now):
            """The radiating edges with the ambient temperature sampled at ``now``."""
            bound = radiation if not timed_radiation else _bound(radiation, radiation_forms, "radiation", now)
            return surface_radiation(private_mesh, p, t, conditions, bound, measure)

        radiating = radiation_at(float(times[0]))
        rad_active = radiating is not None and radiating.active
        radiative_history = np.empty((nt-1, n)) if radiating is not None else None
        newton_history = []
        if rad_active:
            refuse_nonpositive(initial, radiating.nodes, "initial_temperature")
    except Exception as exc:
        raise TransientHeatStepError(0, time=times[0]) from exc

    def boundary_at(index):
        """(H as NumPy CSR, G, shifted_B) for the step ending at ``times[index]``.

        Static data return the values sampled at times[0]; time-dependent data
        are sampled at times[index]. H is reassembled only when h varies. The
        loads are live if an input is: the static case hands back the sampled
        G and shifted_B themselves (``natural_live``), not their NumPy copies in
        ``boundary0``, so the live history keeps its derivatives with respect to
        h, the ambient temperature and the prescribed flux.
        """
        if not natural:
            return None
        if not timed or index == 0:
            return (boundary0[0], natural_live[1], natural_live[2])
        robin, outward, shifted = natural_system(float(times[index]))
        robin = _scipy(robin) if timed_h else boundary0[0]
        _finite(robin.data, to_numpy(outward), to_numpy(shifted))
        return robin, outward, shifted

    def sample(index):
        """Dirichlet values, load and boundary data at ``times[index]``, live if an input is."""
        now = float(times[index])
        values = [_value(conditions[int(node)](now), "prescribed_temperature callback")
                  if callable(conditions[int(node)]) else conditions[int(node)]
                  for node in fixed]
        if any(is_live(v) for v in values):
            xp = live_namespace(*values)
            bc = xp.stack([lift(xp, v, xp.float64) for v in values])
        else:
            bc = np.array(values, dtype=float)
        load = source_load(
            private_mesh, p, t, area,
            (lambda points: real_value(source(points.copy(), now), "heat_source_density callback"))
            if callable(source) else source, live=True, measure=measure)
        _finite(to_numpy(bc), to_numpy(load))
        return bc, load, boundary_at(index)

    def centered(values):
        # Operator evaluation only: state and mass derivative retain their fixed
        # initial baseline. K and grad annihilate each component's constant.
        return values-values[representatives][labels]

    def record(index, increment, load, bc):
        absolute = increment+offsets
        # Preserve the caller's exact initial field, with no implicit projection.
        if index == 0:
            absolute = initial.copy()
        mtemp = mass@absolute
        temperature[index] = absolute
        k_now = k
        if law is not None:
            k_now = law.values(absolute)
            conductivity_history[index] = k_now
        flux[index] = -(k_now[:, None] if np.ndim(k_now) else k_now)*element_gradient(
            private_mesh, centered(increment))
        loads[index] = load
        boundary_values[index] = bc
        content[index] = np.sum(mtemp)
        quadratic[index] = .5*float(absolute@mtemp)
        _finite(temperature[index], flux[index], loads[index],
                content[index], quadratic[index])

    if law is not None:
        from scipy.sparse import coo_array
        rows = np.repeat(t, 3, axis=1).ravel()
        cols = np.tile(t, (1, 3)).ravel()

        def assemble(local):
            return coo_array((local.ravel(), (rows, cols)), shape=(len(p), len(p))).tocsr()

        def conduction(u):
            """K(k) at the absolute temperature u + offsets, k on each triangle's mean."""
            return assemble(law.values(u+offsets)[:, None, None]*unit)

        def conduction_tangent(temperature):
            """d(K(k(T)) T)/dT: K(k) plus (dk/dT / 3) (E T) x 1 per triangle (galerkin._heat_newton)."""
            values, slope = law.values(temperature), law.slopes(temperature)
            flux_e = np.einsum("eij,ej->ei", unit, temperature[t])
            return assemble(values[:, None, None]*unit+(slope/3)[:, None, None]*flux_e[:, :, None]*np.ones((1, 1, 3)))

        # The prescribed nodes of each model's triangles, checked at every step.
        model_fixed = []
        for name, region, law_ in law.models_with_cells():
            nodes = np.intersect1d(np.unique(t[region]), fixed)
            model_fixed.append((name, nodes, np.searchsorted(fixed, nodes), law_.temperature_range))

    def natural_outward(current, boundary):
        """(convective outward C=H*u-shifted_B, total natural outward C+G) of an increment u."""
        robin_matrix, outward_load, shifted_ambient = boundary
        convective = robin_matrix@current-shifted_ambient
        return convective, convective+outward_load

    absolute_mass, absolute_stiffness = abs(mass), abs(stiffness)
    last = {}

    def step_matrix(step, robin):
        """M/dt + K (+ H), kept while the step and H stay the same."""
        if not last or last["step"] != step or last["robin"] is not robin:
            system = mass/step+stiffness
            last.clear()
            last.update(step=step, robin=robin, system=system if robin is None else system+robin)
        return last["system"]

    def step_factor(system):
        """The coupling of the free rows of ``step_matrix``'s result to the fixed nodes and the factor of the free block."""
        if "factor" not in last:
            last["coupling"], last["factor"] = system[free][:, fixed], splu(system[free][:, free].tocsc())
        return last["coupling"], last["factor"]

    def advance(previous, bc, load, step, boundary=None):
        """One backward-Euler step on NumPy numbers, refined and checked.

        ``boundary`` is None or this step's NumPy (H, G, shifted_B). Returns
        (increment, storage, residual, reaction, convective outward or None).
        """
        # Full old M*T includes the old fixed-node contribution. Subtracting
        # full A_FC*d_new includes the new one; neither M_FC term is dropped.
        # Without natural data the system and loads are exactly the Dirichlet-only ones.
        system = step_matrix(step, boundary[0] if natural else None)
        forcing = load
        if natural:
            robin_matrix, outward_load, shifted_ambient = boundary
            forcing = load+shifted_ambient-outward_load
        rhs = forcing+(mass@previous)/step
        current = np.empty(n)
        current[fixed] = bc-offsets[fixed]
        _finite(system.data, rhs, current[fixed])
        steps_taken = None
        stiff = stiffness
        if law is not None:
            if rad_active:
                refuse_nonpositive(np.asarray(bc, dtype=float), slice(None), "prescribed_temperature")
            for name, nodes, positions, (lo, hi) in model_fixed:
                values = np.asarray(bc, dtype=float)[positions]
                outside = np.flatnonzero((values < lo) | (values > hi))
                if len(outside):
                    raise ValueError(f"prescribed_temperature {float(values[outside[0]])!r} K at node "
                                     f"{nodes[outside[0]]} lies outside the range [{lo!r}, {hi!r}] K of "
                                     f"thermal conductivity model {name!r}")
            start = previous.copy()
            start[fixed] = current[fixed]
            base = mass/step+robin_matrix if natural else mass/step

            def residual_of(u):
                r = (mass@((u-previous)/step)+conduction(u)@centered(u)
                     + (robin_matrix@u if natural else 0.0)-forcing)
                return r+radiating.outward(u+offsets) if rad_active else r

            def scale_of(u):
                part = (abs(mass)@abs((u-previous)/step)+abs(conduction(u))@abs(centered(u))
                        + (abs(robin_matrix)@abs(u) if natural else 0.0)+abs(forcing))
                if rad_active:
                    part = part+radiating.magnitude(u+offsets)
                return max(float(np.max(part)), np.finfo(float).tiny)

            def tangent_of(temperature):
                tangent = conduction_tangent(temperature)
                return tangent+radiating.tangent(temperature) if rad_active else tangent

            def solve_increment(tangent, residual):
                correction = np.zeros(n)
                if len(free):
                    correction[free] = splu((base+tangent)[free][:, free].tocsc()).solve(-residual[free])
                return correction

            def admissible(temperature):
                ok = law.admissible(temperature)
                return ok and (not rad_active or bool(np.all(temperature[radiating.nodes] > 0)))

            if rad_active:
                error, subject = RadiationNewtonError, "radiating transient heat step with a thermal conductivity model"
                inadmissible = ("Newton step keeps a node outside a thermal conductivity model's range or a "
                                "radiating node at a nonpositive temperature")
            else:
                error, subject = HeatNewtonError, "nonlinear transient heat step"
                inadmissible = "Newton step keeps a node outside a thermal conductivity model's range"
            current, steps_taken = _heat_newton(
                offsets, start, fixed, free, residual_of, solve_increment, scale_of, tangent_of=tangent_of,
                admissible=admissible, subject=subject, inadmissible=inadmissible, error=error,
                max_iterations=_heat_newton_module.MAX_ITERATIONS, softened=law.softened)
            stiff = conduction(current)
        elif rad_active:
            refuse_nonpositive(np.asarray(bc, dtype=float), slice(None), "prescribed_temperature")
            start = previous.copy()
            start[fixed] = current[fixed]

            def robin_part(u):
                return robin_matrix@u if natural else 0.0

            def residual_of(u):
                # The storage as M (u - previous)/dt and K on the centered field (K annihilates
                # each component's constant): no cancellation of large terms.
                return (mass@((u-previous)/step)+stiffness@centered(u)+robin_part(u)-forcing
                        + radiating.outward(u+offsets))

            def scale_of(u):
                robin_terms = abs(robin_matrix)@abs(u) if natural else 0.0
                return max(float(np.max(abs(mass)@abs((u-previous)/step)+abs(stiffness)@abs(centered(u))
                                        + robin_terms+abs(forcing)+radiating.magnitude(u+offsets))),
                           np.finfo(float).tiny)

            def solve_increment(tangent, residual):
                correction = np.zeros(n)
                if len(free):
                    correction[free] = splu((system+tangent)[free][:, free].tocsc()).solve(-residual[free])
                return correction
            current, steps_taken = _radiation_newton(radiating, offsets, start, fixed, free, residual_of,
                                                     solve_increment, scale_of)
        elif len(free):
            coupling, factor = step_factor(system)
            reduced_rhs = rhs[free]-coupling@current[fixed]
            _finite(reduced_rhs)
            current[free] = factor.solve(reduced_rhs)
            # Refine the same full BE equation with fixed boundary
            # correction zero. Do not stop on the wide original K|u| scale.
            # Retain the best physical residual of six fixed evaluations;
            # no exact-scenario substitution or mean overwrite is used.
            # Candidates are ranked by their score, then by their free residual: near an ambient the throughput is
            # itself rounding, a refined state and the first solve can both score 1, and the tie went to the first
            # solve (an uniform error of cond x eps x |u|, 7e-12 K on a steel square at its ambient).
            best = current.copy()
            best_score = _refinement_rank(np.inf, np.inf)
            for refinement in range(6):
                trial_rate = (current-previous)/step
                trial_storage = mass@trial_rate
                trial_spatial = stiffness@centered(current)
                trial_residual = trial_storage+trial_spatial-load
                physical_terms = (absolute_mass@abs(trial_rate)
                                  +absolute_stiffness@abs(centered(current))+abs(load))
                if natural:
                    trial_convective, trial_outward = natural_outward(current, boundary)
                    trial_residual = trial_residual+trial_outward
                    physical_terms = (physical_terms+abs(robin_matrix)@abs(current)
                                      +abs(shifted_ambient)+abs(outward_load))
                _finite(trial_rate, trial_storage, trial_spatial, trial_residual)
                _finite(physical_terms)
                physical_scale = max(float(np.max(physical_terms)), np.finfo(float).tiny)
                free_score = float(np.max(abs(trial_residual[free])))/physical_scale
                score = free_score
                for component in range(count):
                    selected = labels == component
                    trial_reaction = np.zeros(n)
                    trial_reaction[fixed] = trial_residual[fixed]
                    balance = float(np.sum((trial_storage-load-trial_reaction)[selected]))
                    balance_scale = max(float(np.sum(
                        (abs(trial_storage)+abs(load)+abs(trial_reaction))[selected])),
                        np.finfo(float).tiny)
                    if natural:
                        balance += float(np.sum(trial_outward[selected]))
                        balance_scale += float(np.sum(
                            (abs(trial_convective)+abs(outward_load))[selected]))
                    _finite(balance, balance_scale)
                    score = max(score, abs(balance)/balance_scale)
                _finite(score)
                if _refinement_rank(score, free_score) < best_score:
                    best_score = _refinement_rank(score, free_score)
                    best = current.copy()
                if refinement != 5:
                    correction = factor.solve(-trial_residual[free])
                    _finite(correction)
                    current[free] += correction
                    _finite(current)
            current = best
        rate = (current-previous)/step
        stored = mass@rate
        spatial = stiff@centered(current)
        residual = stored+spatial-load
        absolute = absolute_stiffness if stiff is stiffness else abs(stiff)
        terms = absolute_mass@abs(rate)+absolute@abs(current)+abs(load)
        # The rounding floor of the balance sums scales with the products the residual forms: the stiffness
        # multiplies the centered temperature, not the increment from the offset (galerkin._heat_balance).
        balance_terms = absolute_mass@abs(rate)+absolute@abs(centered(current))+abs(load)
        convective = None
        if natural:
            convective, outward = natural_outward(current, boundary)
            residual = residual+outward
            extra = abs(robin_matrix)@abs(current)+abs(shifted_ambient)+abs(outward_load)
            terms, balance_terms = terms+extra, balance_terms+extra
        radiative = None if radiating is None else radiating.outward(current+offsets)
        if rad_active:
            radiative_scale = radiating.magnitude(current+offsets)
            residual = residual+radiative
            terms, balance_terms = terms+radiative_scale, balance_terms+radiative_scale
        reaction = np.zeros(n)
        reaction[fixed] = residual[fixed]
        _finite(current, rate, stored, spatial, residual, reaction)
        _finite(terms)
        scale = max(float(np.max(terms)), np.finfo(float).tiny)
        if len(free) and np.max(np.abs(residual[free])) > 1e-10*scale:
            raise ValueError("transient solve failed normalized free residual tolerance")
        for component in range(count):
            selected = labels == component
            balance = np.sum((stored-load-reaction)[selected])
            balance_scale = max(float(np.sum(
                (abs(stored)+abs(load)+abs(reaction))[selected])),
                np.finfo(float).tiny)
            if natural:
                balance += np.sum(outward[selected])
                balance_scale += float(np.sum((abs(convective)+abs(outward_load))[selected]))
            if rad_active:
                balance += np.sum(radiative[selected])
                balance_scale += float(np.sum(radiative_scale[selected]))
            _finite(balance, balance_scale)
            # 1e-10 of the throughput plus the rounding floor of the sum, or the rounding of the convection term's own
            # summands, which a body relaxed to its ambient leaves however small its rates (galerkin._heat_balance),
            # and of the storage rate's: M (current - previous) / step differences two temperatures of nearly equal
            # size, so at an ambient it rounds at eps |M| (|current| + |previous|) / step, far above the convection
            # floor for short steps (a relaxed body refused its first step of 1 s; macOS a step of 5000 s)
            level = float(np.sum(extra[selected])) if natural else 0.0
            level += float(np.sum((absolute_mass@(abs(current)+abs(previous)))[selected]))/step
            if not _balance_kept(balance, balance_scale, float(np.sum(balance_terms[selected])), level):
                raise ValueError("transient solve failed component heat balance tolerance")
        if radiating is not None:
            radiative_history[len(newton_history)] = radiative
        if radiating is not None or law is not None:
            newton_history.append(None if steps_taken is None else tuple(steps_taken))
        return current, stored, residual, reaction, convective

    try:
        bc, load, _ = sample(0)
        live = any(is_live(a) for a in (k_live, capacity_live, initial_live, bc, load,
                                        *(natural_live[1:] if natural else ())))
        if not live:
            bc, load = to_numpy(bc), to_numpy(load)
        bound = 32*np.finfo(float).eps*np.maximum(
            1., np.maximum(np.abs(initial[fixed]), np.abs(to_numpy(bc))))
        if np.any(np.abs(initial[fixed]-to_numpy(bc)) > bound):
            raise ValueError("initial_temperature and prescribed_temperature differ at a prescribed node at the "
                             "first time (32 eps bound); no projection")
        previous = initial_increment.copy()
        record(0, previous, to_numpy(load), to_numpy(bc))
    except Exception as exc:
        raise TransientHeatStepError(0, time=times[0]) from exc
    if live and law is not None:
        raise TypeError("a thermal conductivity model takes NumPy values only; a JAX or PyTorch input is not "
                        "supported with it")
    if live and radiating is not None:
        raise TypeError("radiation takes NumPy values only; a JAX or PyTorch input is not supported with it")
    if live:
        if timed_h:
            raise ValueError(
                "time-dependent convection h (callback(time) or callback(position, "
                "outward_normal, time)) is not supported with JAX or PyTorch inputs: H would "
                "have to be reassembled inside the differentiated steps; use NumPy inputs, or "
                "keep h static and vary the ambient temperature and inward_heat_flux in time")
        history = _live_history(
            live_namespace(k_live, capacity_live, initial_live, bc, load,
                           *(natural_live[1:] if natural else ())), private_mesh,
            k_live, capacity_live, initial_live, bc, load, times, steps, fixed, labels,
            representatives, sample, advance, record, previous, checkpoint_every,
            natural_live[0] if natural else None, measure)
        try:
            return _transient_result(coordinate_system)(times, *history[:8], fixed, history[8], p, t,
                                                        record_k, record_c, *history[9:])
        except Exception as exc:
            raise TransientHeatStepError(nt-1, time=times[-1]) from exc

    for index, step in enumerate(steps, start=1):
        try:
            if timed_radiation and rad_active:
                # A time-dependent ambient temperature, at the end of the step (t_{n+1}), as every
                # time-dependent boundary value.
                radiating = radiation_at(float(times[index]))
            bc, load, boundary = sample(index)
            if is_live(bc) or is_live(load) or (
                    natural and any(is_live(a) for a in boundary[1:])):
                raise TypeError("a callback returned a JAX or PyTorch value after NumPy values "
                                "at time index 0; return one array library throughout")
            current, stored, residual, reaction, convective = advance(previous, bc, load, step,
                                                                     boundary)
            record(index, current, load, bc)
            storage[index-1] = stored
            residuals[index-1] = residual
            reactions[index-1] = reaction
            if natural:
                convective_history[index-1] = convective
                prescribed_history[index-1] = boundary[1]
            previous = current.copy()
        except Exception as exc:
            raise TransientHeatStepError(index, time=times[index]) from exc

    try:
        result = _transient_result(coordinate_system)
        radiative_fields = {}
        if radiating is not None:
            name = ("outward_radiative_heat_rate" if coordinate_system == "axisymmetric"
                    else "outward_radiative_heat_rate_per_depth")
            radiative_fields = {name: radiative_history,
                                "newton_residuals": tuple(newton_history) if rad_active else None}
        if law is not None:
            radiative_fields["newton_residuals"] = tuple(newton_history)
        if not natural:
            return result(
                times, temperature, flux, loads, reactions, residuals, storage,
                content, quadratic, fixed, boundary_values, p, t, record_k, record_c, **radiative_fields)
        return result(
            times, temperature, flux, loads, reactions, residuals, storage,
            content, quadratic, fixed, boundary_values, p, t, record_k, record_c,
            prescribed_history, convective_history, **radiative_fields)
    except Exception as exc:
        raise TransientHeatStepError(nt-1, time=times[-1]) from exc
