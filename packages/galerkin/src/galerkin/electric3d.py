# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady isotropic DC conduction on a tagged tetrahedral mesh."""

from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np
from scipy.sparse.csgraph import connected_components

from . import _spd_solve
from ._public import ResultSurface, refuse_text
from .assembly3d import assemble_stiffness_3d as _assemble_stiffness_3d
from .core.checks import readonly_copy, real_scalar
from ._tetra_materials import element_conductivity
from .core.solve import scipy_solve_dirichlet
from .core.tets import refuse_subnormal_volumes as _refuse_subnormal_volumes
from .core.tets import tet_gradients as _tet_gradients
from .mesh3d import Mesh3D

__all__ = ["SteadyElectric3DResult", "solve_steady_electric_3d"]

#: what ``preconditioner=None`` means: None, the factorization at every size, or "diagonal", the iteration of a large system
DEFAULT_PRECONDITIONER = None
#: the acceptance of an iterated potential (``_spd_solve``), the steady heat solve's
_CORRECTION_LIMIT = 1e-10


@dataclass(frozen=True)
class SteadyElectric3DResult(ResultSurface):
    """Nodal potential, tetrahedral fields and integrated terminal quantities in SI.

    Terminal current is positive into the conductor. Joule power is integrated
    over the tetrahedra and inward electric power is summed over the terminals.
    """

    mesh: Mesh3D
    electric_potential: np.ndarray
    electric_field: np.ndarray
    current_density: np.ndarray
    electrical_conductivity: np.ndarray
    joule_power_density: np.ndarray
    inward_current: Mapping[str, float]
    joule_power: float
    inward_electric_power: float
    _solver_path: object | None = field(default=None, repr=False, compare=False, kw_only=True)

    BASIS = "3d"
    UNITS = MappingProxyType({
        "electric_potential": "V", "electric_field": "V/m", "current_density": "A/m^2",
        "electrical_conductivity": "S/m", "joule_power_density": "W/m^3",
        "inward_current": "A", "joule_power": "W", "inward_electric_power": "W",
    })

    @property
    def solver_path(self):
        """What the linear solve did, ``{preconditioner, iterations, factorized}`` (read-only): the iteration's
        preconditioner ("diagonal" or "amg", None when nothing was iterated), its iterations over the terminals'
        solves, and whether a factorization solved the system."""
        return self._solver_path


def _terminals(mesh, values):
    name = "prescribed_electric_potential"
    if not isinstance(values, Mapping) or not values:
        raise ValueError(f"{name} must map at least one exterior face tag to volts")
    terminals = {}
    occupied = np.zeros(mesh.num_nodes, dtype=bool)
    for tag, value in values.items():
        faces = mesh.tagged_faces.get(tag)
        if faces is None or not len(faces):
            raise ValueError(f"terminal {tag!r} needs a nonempty exterior face tag")
        nodes = np.unique(faces)
        if np.any(occupied[nodes]):
            raise ValueError(f"terminal {tag!r} shares nodes with another terminal")
        occupied[nodes] = True
        terminals[tag] = (nodes, real_scalar(value, f"{name}[{tag!r}]"))
    return terminals, occupied


def solve_steady_electric_3d(mesh: Mesh3D, *, electrical_conductivity,
                             prescribed_electric_potential, preconditioner=None) -> SteadyElectric3DResult:
    """Solve div(-sigma grad V)=0 with P1 tetrahedra and metre coordinates.

    Set positive conductivity in S/m as a scalar, a table keyed by region
    name, or an array of shape (T,) in tetrahedron order.
    Prescribe scalar volts by nonempty exterior face tag. Terminal node sets
    must be disjoint and every connected component needs a terminal. The
    remaining faces are insulated through the natural boundary condition.

    Element arrays follow mesh.tets exactly. Pass joule_power_density (W/m^3)
    directly to the heat solver on the same mesh. This solver uses NumPy/SciPy.

    preconditioner: None (the default) factorizes the system. "diagonal" or "amg" solves a system of more than
    10,000 free potentials by conjugate gradients, accepted by a correction as in ``solve_steady_heat_3d``; when
    it is not accepted, or a check below refuses its result, the factorization decides. "amg" needs PyAMG
    (pip install "galerkin[amg]"; AMGUnavailableError without it). ``result.solver_path`` says what was done.
    """
    if not (preconditioner is None or (isinstance(preconditioner, str) and preconditioner in ("diagonal", "amg"))):
        raise ValueError('preconditioner must be None, "diagonal" or "amg"')
    if preconditioner is None:
        preconditioner = DEFAULT_PRECONDITIONER
    if preconditioner == "amg":
        from . import _amg
        _amg.require()
    refuse_text("electrical_conductivity", electrical_conductivity)
    refuse_text("prescribed_electric_potential", prescribed_electric_potential)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("solve_steady_electric_3d takes a galerkin.Mesh3D (use from_mesher)")
    mesh.check()
    if not mesh.num_tets or not np.all(np.isfinite(mesh.nodes)):
        raise ValueError("electric solve requires a nonempty mesh with finite coordinates")
    terminals, fixed = _terminals(mesh, prescribed_electric_potential)
    sigma = element_conductivity(mesh, electrical_conductivity)

    try:
        gradients, volumes = _tet_gradients(mesh)
    except np.linalg.LinAlgError as exc:
        raise ValueError("electric mesh has a singular tetrahedron") from exc
    if np.any(volumes <= 0) or not np.all(np.isfinite(volumes)):
        raise ValueError("electric mesh must have positive finite tetrahedron volumes")
    _refuse_subnormal_volumes(volumes)
    stiffness = _assemble_stiffness_3d(mesh, sigma)
    if not np.all(np.isfinite(stiffness.data)):
        raise ValueError("assembled electric stiffness exceeds floating-point range")

    # Assembly keeps the structural couplings, including explicitly stored zeros.
    count, labels = connected_components(stiffness, directed=False)
    anchors = np.flatnonzero(fixed)
    anchored, first = np.unique(labels[anchors], return_index=True)
    if len(anchored) != count:
        raise ValueError("each connected mesh component needs a prescribed electric potential")
    voltage = np.zeros(mesh.num_nodes)
    for nodes, value in terminals.values():
        voltage[nodes] = value
    # Remove the common voltage datum before computing gradients and reactions.
    offset = voltage[anchors[first]][labels]
    bc = {tuple(nodes): voltage[nodes] - offset[nodes] for nodes, _ in terminals.values()}
    increment = voltage - offset
    # A terminal held away from the datum stores potentials near its own value: once a poor
    # conductor in series carries a tiny current, the drop I R across the good conductor next to it
    # is below their resolution, and its reaction from K @ increment keeps an absolute rounding floor
    # of about eps sum |K| |increment|. Each such terminal's current therefore comes from a solve with
    # the datum at that terminal (the same fixed nodes, one factorization); the potential, the fields
    # and the currents of terminals at the datum are those of the increment solve.
    away = [tag for tag, (nodes, _) in terminals.items() if np.any(increment[nodes] != 0)]
    sets = [bc] + [{tuple(nodes): voltage[nodes] - terminals[tag][1] for nodes, _ in terminals.values()}
                   for tag in away]
    path = _spd_solve.SolverPath(preconditioner)

    def finish(solutions):
        increment = solutions[0]
        # an overflow here is named by the finite check below, so numpy does not warn about it first
        with np.errstate(over="ignore", invalid="ignore"):
            potential = np.where(fixed, voltage, increment + offset)
            residual = stiffness @ increment
            reaction = {tag: residual for tag in terminals}
            reaction.update({tag: stiffness @ own for tag, own in zip(away, solutions[1:])})
            current = {tag: float(reaction[tag][nodes].sum()) for tag, (nodes, _) in terminals.items()}
            local = increment[mesh.tets]
            electric = -np.einsum("ti,tij->tj", local[:, 1:] - local[:, :1], gradients[:, 1:])
            density = sigma[:, None] * electric
            heat = np.einsum("ti,ti->t", density, electric)
            dissipated = float(volumes @ heat)
            # sum of V_k I_k, V_k measured from the datum: terminals at the datum add nothing
            supplied = float(sum(increment[nodes] @ reaction[tag][nodes] for tag, (nodes, _) in terminals.items()))
        for value in (potential, residual, list(current.values()), electric, density, heat, dissipated, supplied):
            if not np.all(np.isfinite(value)):
                raise ValueError("electric solution or Joule power exceeds floating-point range")
        free_residual = np.max(np.abs(residual[~fixed]), initial=0.0)
        residual_scale = np.max(abs(stiffness) @ np.abs(increment))
        if free_residual > 1e-10 * residual_scale:
            raise ValueError("electric solve failed the normalized free residual tolerance")
        if abs(dissipated - supplied) > 1e-10 * max(dissipated, abs(supplied)):
            raise ValueError("electric solve failed discrete power balance")
        return SteadyElectric3DResult(
            mesh, *map(readonly_copy, (potential, electric, density, sigma, heat)),
            MappingProxyType(current), dissipated, supplied, _solver_path=path.report(),
        )

    if fixed.all():
        return finish([increment] + [voltage - terminals[tag][1] for tag in away])
    if preconditioner is not None and np.count_nonzero(~fixed) > _spd_solve.ITERATIVE_ABOVE:
        try:
            return finish(_iterated(stiffness, fixed, sets, preconditioner, path))
        except ValueError:                                # not accepted, or refused by a check: the factorization decides
            pass
    path.factorized = True
    try:
        cache = {}              # one factor of the free block, symmetric positive definite, for every set (the same fixed nodes)
        solutions = [scipy_solve_dirichlet(stiffness, np.zeros(mesh.num_nodes), d, factor=True, cache=cache, spd=True)
                     for d in sets]
    except ValueError as exc:
        raise ValueError("singular electric system") from exc
    return finish(solutions)


def _iterated(stiffness, fixed, sets, preconditioner, path):
    """The potentials for the terminal values ``sets`` by conjugate gradients, each accepted by a correction
    (``_spd_solve``); ValueError when one is not accepted. ``path`` counts the iterations."""
    free, held = np.flatnonzero(~fixed), np.flatnonzero(fixed)
    rows = stiffness.tocsr()[free]
    matrix, coupling = rows[:, free].tocsr(), rows[:, held]

    def build(matrix_exponent):
        from . import _amg
        scaled = matrix.copy()
        scaled.data = np.ldexp(scaled.data, -matrix_exponent)
        return _amg.preconditioner(scaled)

    def direct():
        raise ValueError("the iteration was not accepted")

    solver = _spd_solve.RepeatedSolve(matrix, direct, correction_limit=_CORRECTION_LIMIT,
                                      preconditioner=build if preconditioner == "amg" else None)
    out = []
    for values in sets:
        potential = np.zeros(stiffness.shape[0])
        for nodes, value in values.items():
            potential[list(nodes)] = value
        load = -(coupling @ potential[held])
        try:
            if np.any(load):
                potential[free] = solver.solve(load)
        finally:
            path.iterations = solver.iterations
        out.append(potential)
    return out
