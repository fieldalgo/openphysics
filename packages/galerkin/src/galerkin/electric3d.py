# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady isotropic DC conduction on a tagged tetrahedral mesh."""

from collections.abc import Mapping
from dataclasses import dataclass, field
from itertools import combinations
from types import MappingProxyType

import numpy as np
from scipy.sparse.csgraph import connected_components

from . import _spd_solve
from ._electrostatics3d_iterate import RESIDUAL, residual_excess
from ._floating_conductors import START as FLOATING_START
from ._floating_conductors import FloatingConductors, alike
from ._potential_differences import edge_differences, exact_differences
from ._public import ResultSurface, refuse_text
from .assembly3d import assemble_stiffness_3d as _assemble_stiffness_3d
from .core.checks import readonly_copy, real_scalar
from .core.dissection import elimination_work
from ._tetra_materials import element_conductivity
from .core.solve import scipy_solve_dirichlet
from .core.tets import refuse_subnormal_volumes as _refuse_subnormal_volumes
from .core.tets import tet_gradients as _tet_gradients
from .mesh3d import Mesh3D

__all__ = ["SteadyElectric3DResult", "solve_steady_electric_3d"]

#: the iteration of a large system without ``preconditioner``, where the factorization would take longer (``_iterates``)
DEFAULT_PRECONDITIONER = "diagonal"
#: the multiplications of the factorization (``elimination_work``) for each entry of the matrix, level of its graph and solve
#: from which the iteration is the default. A sheet or a wire, coiled or folded too, is factorized in little time and takes many
#: iterations, and every terminal away from the datum takes a solve more. On 44 bodies of 12,000 to 193,000 nodes (measured
#: 2026-12-31) the iteration took at least 1.3 times as long as the factorization up to 19, and at most 0.9 times from 33 on
_WORK = 25
#: the smallest current, a conductance times a potential difference, that has all its digits
_SMALLEST = np.finfo(float).tiny/np.finfo(float).eps
#: the acceptance of an iterated potential (``_spd_solve``), the steady heat solve's
_CORRECTION_LIMIT = 1e-10
#: corrections of ``_corrected`` at most; each leaves about (rounding x conductivity ratio) of the error
_CORRECTIONS = 20
#: the free residual, over the largest flux, at which they stop
_ENOUGH = 1e-12
#: the largest net current of the elements at a free node, over the largest sum of their magnitudes at one, that is accepted
#: without a correction: the current density is wrong by about as much. Where the potential's rounding makes the current of a good
#: conductor, its power is too small for the power balance to see
_NODE_CURRENT = 1e-10
#: conductivities further apart than _CONTRAST are looked at for a field, in one of the parts, of which the rounding of the
#: potential is more than _WEAK_FIELD
_CONTRAST, _WEAK_FIELD = 1e8, 1e-8


class _Imprecise(ValueError):
    """The potential is finite, but its free residual or its power balance is beyond the limit."""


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

    preconditioner: "diagonal" or "amg" solves a system of more than 10,000 free potentials by conjugate
    gradients, accepted by a correction as in ``solve_steady_heat_3d``; when it is not accepted, or a check below
    refuses its result, the factorization decides. "amg" needs PyAMG (pip install "galerkin[amg]";
    AMGUnavailableError without it). None (the default) is "diagonal" where the factorization would take longer,
    judged from the connections of the mesh alone: a sheet or a wire, coiled or folded too, and a problem of many
    terminals are factorized. ``result.solver_path`` says what was done.
    """
    return _solve(mesh, electrical_conductivity, prescribed_electric_potential, preconditioner,
                  DEFAULT_PRECONDITIONER)


def factorized_electric_3d(mesh, *, electrical_conductivity, prescribed_electric_potential):
    """``solve_steady_electric_3d`` by the factorization at every size, for a method whose own steps are factorized."""
    return _solve(mesh, electrical_conductivity, prescribed_electric_potential, None, None)


def _iterates(stiffness, increment, solves):
    """Whether the iteration is the default for ``solves`` solves of the matrix (``_WORK``). Not where the currents are of
    the size of the smallest numbers: the iteration would take their rounding for a solution."""
    if float(stiffness.data.max())*float(np.abs(increment).max()) < _SMALLEST:
        return False
    enough = _WORK*stiffness.nnz*solves
    work, depth = elimination_work(stiffness, enough)
    return work >= enough*depth


def _solve(mesh, electrical_conductivity, prescribed_electric_potential, preconditioner, default):
    """``solve_steady_electric_3d``; ``default``: the iteration without ``preconditioner``, or None."""
    if not (preconditioner is None or (isinstance(preconditioner, str) and preconditioner in ("diagonal", "amg"))):
        raise ValueError('preconditioner must be None, "diagonal" or "amg"')
    by_shape = preconditioner is None
    if by_shape:
        preconditioner = default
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

    def element_currents(parts):
        """The current out of every node into its tetrahedra, from the differences of ``parts`` along their edges. An entry of the
        assembled matrix would round what a good conductor adds to it by more than a poor one next to it adds."""
        weight, out = sigma*volumes, np.zeros(mesh.num_nodes)
        for a, b in combinations(range(4), 2):
            along = weight*np.einsum("tj,tj->t", gradients[:, a], gradients[:, b])*exact_differences(parts, mesh.tets[:, b], mesh.tets[:, a])
            out += np.bincount(mesh.tets[:, a], along, len(out)) - np.bincount(mesh.tets[:, b], along, len(out))
        return out

    def finish(solutions, by_differences=False):
        """The checked result of the potentials for ``sets``, or, ``by_differences``, of the arrays whose sum is the potential
        for the first of them: inside a good conductor its differences are below the rounding of the sum."""
        increment = sum(solutions) if by_differences else solutions[0]
        # an overflow here is named by the finite check below, so numpy does not warn about it first
        with np.errstate(over="ignore", invalid="ignore"):
            potential = np.where(fixed, voltage, increment + offset)
            if by_differences:
                residual = element_currents(solutions)
                reaction = dict.fromkeys(terminals, residual)
            else:
                residual = stiffness @ increment
                reaction = {tag: residual for tag in terminals}
                reaction.update({tag: stiffness @ own for tag, own in zip(away, solutions[1:])})
            current = {tag: float(reaction[tag][nodes].sum()) for tag, (nodes, _) in terminals.items()}
            drop = exact_differences(solutions, mesh.tets[:, 1:], mesh.tets[:, :1]) if by_differences else increment[mesh.tets[:, 1:]] - increment[mesh.tets[:, :1]]
            electric = -np.einsum("ti,tij->tj", drop, gradients[:, 1:])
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
            raise _Imprecise("electric solve failed the normalized free residual tolerance")
        if abs(dissipated - supplied) > 1e-10 * max(dissipated, abs(supplied)):
            raise _Imprecise("electric solve failed discrete power balance")
        # a corrected potential has met the same limit along the edges (_corrected), which thin elements do not round
        if not by_differences and _node_currents(mesh.tets, gradients, volumes, density, ~fixed) > _NODE_CURRENT:
            raise _Imprecise("electric solve left a net current at the nodes of a good conductor")
        return SteadyElectric3DResult(
            mesh, *map(readonly_copy, (potential, electric, density, sigma, heat)),
            MappingProxyType(current), dissipated, supplied, _solver_path=path.report(),
        )

    floating = FloatingConductors(mesh.tets, sigma, fixed)
    if floating.count:
        floating.prepare(gradients, volumes)

    def finished(solutions, solve):
        """``finish``; where it finds the potential imprecise, once more from differences of the corrected potential. A net
        current of a conductor that no terminal touches is below what those checks see: ``floating`` looks for it."""
        parts, result = [solutions[0]], None
        try:
            result, refusal = finish(solutions), None
        except _Imprecise as exc:
            refusal = str(exc)
            corrected = _corrected(stiffness, solutions[0], np.flatnonzero(~fixed), labels, solve, element_currents)
            if corrected is not None:
                parts = corrected
                try:
                    result, refusal = finish(parts, by_differences=True), None
                except _Imprecise as exc:
                    refusal = str(exc)
        if result is not None and floating.excess(parts) <= FLOATING_START and not weak(parts):
            return result
        if result is None and not floating.count and not weak(parts):
            raise ValueError(refusal)
        return finish_floating(parts, refusal)

    part_of = []

    def largest(values):
        """The largest of the elements' ``values`` in each part of ``alike``."""
        if not part_of:
            part_of.append(alike(mesh.tets, sigma, mesh.num_nodes))
        out = np.zeros(part_of[0].max() + 1)
        np.maximum.at(out, part_of[0], values)
        return out

    def field(parts):
        drop = exact_differences(parts, mesh.tets[:, 1:], mesh.tets[:, :1])
        return largest(np.linalg.norm(np.einsum("ti,tij->tj", drop, gradients[:, 1:]), axis=1))

    def weak(parts):
        """Whether the field in some part may be of the size that the rounding of the potential gives: that of a good
        conductor, a terminal's too, that passes on only what an insulator lets through."""
        if sigma.max() <= _CONTRAST*sigma.min() and floating.count < 2:         # one inside another has the ratio squared
            return False
        rounding = np.einsum("ti,ti->t", np.linalg.norm(gradients, axis=2), np.abs(sum(parts)[mesh.tets]))
        return bool(np.any(np.finfo(float).eps*largest(rounding) > _WEAK_FIELD*field(parts)))

    def finish_floating(parts, refusal):
        """The result with the potentials of the floating conductors solved for and the field in every part settled; it
        takes a factorization of its own."""
        if not path.factorized:
            raise ValueError("a conductor that no terminal touches needs a factorization")
        held, factor = np.concatenate([np.flatnonzero(fixed), floating.pins]), {}
        nodes, zeros = tuple(held.tolist()), np.zeros(len(held) - floating.count)

        def solve(rates, at_pins):
            return scipy_solve_dirichlet(stiffness, rates, {nodes: np.concatenate([zeros, at_pins])}, factor=True, cache=factor,
                                         spd=True)

        corrected = floating.corrected(parts, solve, element_currents, ~fixed, field)
        if corrected is None:
            raise ValueError(refusal or "electric solve did not settle the small current that an insulator lets through to a "
                             "conductor: their conductivities are too far apart for this mesh")
        try:
            return finish(corrected, by_differences=True)
        except _Imprecise as exc:
            raise ValueError(str(exc)) from None

    if fixed.all():
        return finish([increment] + [voltage - terminals[tag][1] for tag in away])
    if (preconditioner is not None and np.count_nonzero(~fixed) > _spd_solve.ITERATIVE_ABOVE
            and (not by_shape or _iterates(stiffness, increment, len(sets)))):
        try:
            return finished(*_iterated(stiffness, fixed, sets, preconditioner, path))
        except ValueError:                                # not accepted, or refused by a check: the factorization decides
            pass
    path.factorized = True
    try:
        cache = {}              # one factor of the free block, symmetric positive definite, for every set (the same fixed nodes)
        solutions = [scipy_solve_dirichlet(stiffness, np.zeros(mesh.num_nodes), d, factor=True, cache=cache, spd=True)
                     for d in sets]
    except ValueError as exc:
        raise ValueError("singular electric system") from exc
    return finished(solutions, lambda load: scipy_solve_dirichlet(stiffness, load, dict.fromkeys(bc, 0.0), factor=True, cache=cache,
                                                                  spd=True))


def _node_currents(tets, gradients, volumes, density, free):
    """The largest net current that the elements' ``density`` leaves at a ``free`` node, over the largest sum of magnitudes."""
    net, magnitudes = np.zeros(len(free)), np.zeros(len(free))
    for corner in range(4):
        entering = volumes*np.einsum("td,td->t", density, gradients[:, corner])
        net += np.bincount(tets[:, corner], entering, len(free))
        magnitudes += np.bincount(tets[:, corner], np.abs(entering), len(free))
    top = magnitudes.max()
    return np.max(np.abs(net[free]), initial=0.0)/top if top > 0 else 0.0


def _corrected(stiffness, increment, free, labels, solve, currents):
    """The arrays, ``increment`` and its corrections, whose sum meets the free residual limit of the electrostatic solve, or None.

    ``solve(load)`` is the solve that gave ``increment``, with every terminal at zero, and ``currents(parts)`` the residual of a
    sum of arrays from its potential differences, so it holds the small current through a good conductor that no terminal touches,
    which the product of the stiffness and the potential loses. The corrections stay apart: the difference of two close numbers
    is exact, but adding a correction to the potential, or to another one, would round it. They stop when they no longer
    lower the residual."""
    parts, best, differences = [increment], None, 0.0
    for _ in range(_CORRECTIONS + 1):
        differences = differences + edge_differences(stiffness, parts[-1])
        residual = currents(parts)
        excess = residual_excess(stiffness, 0.0, differences, residual, free, labels)
        if not np.isfinite(excess) or (best is not None and excess >= best[0]):
            break
        best = excess, list(parts)
        if excess <= _ENOUGH:
            break
        load = np.zeros_like(residual)
        load[free] = -residual[free]
        try:
            parts.append(solve(load))
        except ValueError:
            break
    return best[1] if best is not None and best[0] <= RESIDUAL else None


def _iterated(stiffness, fixed, sets, preconditioner, path):
    """``(potentials, solve)``: the potentials for the terminal values ``sets`` by conjugate gradients, each accepted by a
    correction (``_spd_solve``), and the same solve of a load with every terminal at zero; ValueError when one is not
    accepted. ``path`` counts the iterations."""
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

    def solve(load):
        out = np.zeros(stiffness.shape[0])
        try:
            if np.any(load[free]):
                out[free] = solver.solve(load[free])
        finally:
            path.iterations = solver.iterations
        return out

    out = []
    for values in sets:
        potential = np.zeros(stiffness.shape[0])
        for nodes, value in values.items():
            potential[list(nodes)] = value
        load = np.zeros_like(potential)
        load[free] = -(coupling @ potential[held])
        out.append(potential + solve(load))
    return out, solve
