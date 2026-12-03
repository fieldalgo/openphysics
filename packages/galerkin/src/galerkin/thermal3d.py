# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady P1 heat conduction on tetrahedral meshes with boundary data in SI.

The equation is -div(k grad T) = Q. Prescribe temperatures at exterior nodes
and flux or Robin data on tagged exterior triangles. Unspecified faces are
insulated. With Q constant on each tetrahedron the exact nodal load is Q V / 4.

See docs/packages/galerkin/thermal3d.md for the Mesh3D input and sign conventions.
The source load and the face-tag Dirichlet map live in the package-private
``galerkin._heat_kernels`` and are re-exported by ``galerkin.kernels``.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from .assembly3d import assemble_stiffness_3d as _assemble_stiffness_3d
from .core.tets import refuse_subnormal_volumes as _refuse_subnormal_volumes
from .core.tets import tet_gradients as _tet_gradients
from .mesh3d import Mesh3D
from .solver import solve_dirichlet as _solve_dirichlet
from ._heat_kernels import source_load_3d as _source_load_3d
from . import _spd_solve
from ._thermal3d import boundary_system, element_source, natural_faces, prescribed_nodes
from ._thermal_contact3d import contact_faces
from ._tetra_materials import region_property
from ._public import ResultSurface, refuse_text

# Public names. The source load and face-tag map are internal: galerkin.kernels re-exports them.
__all__ = ["SteadyHeat3DResult", "solve_steady_heat_3d"]

_RESIDUAL_TOLERANCE = 1e-10
_BALANCE_TOLERANCE = 1e-10
# The iteration's acceptance: a correction of at most this fraction of the largest temperature increment.
_CORRECTION_LIMIT = 1e-10


@dataclass(frozen=True, eq=False)
class SteadyHeat3DResult(ResultSurface):
    """temperature (N,) K, heat_flux (T, 3) W/m^2, the generated, reaction and residual heat rates (N,) W.

    thermal_conductivity and heat_source_density are the per-tetrahedron values used,
    in W/(m K) and W/m^3. Both outward boundary rate arrays are (N,) W.
    The reaction is positive into the domain and is zero at free nodes.
    The balance is generated plus reaction minus both outward rates, normalized
    by the sum of absolute nodal rates (<= 1e-10 or the solve raises).
    prescribed_node_ids are the fixed nodes. Rates are totals (W): asking for a
    ``*_per_depth`` field raises AttributeError, which says why. ``.units`` maps every
    quantity field to its SI unit.
    """
    temperature: np.ndarray
    heat_flux: np.ndarray
    generated_heat_rate: np.ndarray
    reaction_heat_rate: np.ndarray
    residual_heat_rate: np.ndarray
    thermal_conductivity: np.ndarray
    heat_source_density: np.ndarray
    relative_conservation_residual: float
    prescribed_node_ids: np.ndarray

    outward_prescribed_heat_rate: np.ndarray | None = None
    outward_convective_heat_rate: np.ndarray | None = None
    contact_heat_rate: np.ndarray | None = None

    BASIS = "3d"
    UNITS = MappingProxyType({"temperature": "K", "heat_flux": "W/m^2", "generated_heat_rate": "W",
                              "reaction_heat_rate": "W", "residual_heat_rate": "W",
                              "thermal_conductivity": "W/(m K)", "heat_source_density": "W/m^3",
                              "relative_conservation_residual": "1", "outward_prescribed_heat_rate": "W",
                              "outward_convective_heat_rate": "W", "contact_heat_rate": "W"})


def _reference_temperatures(count, labels, prescribed, samples):
    anchored = np.zeros(count, dtype=bool)
    offsets = np.zeros(count)
    for node, value in prescribed.items():
        component = labels[node]
        if not anchored[component]:
            offsets[component] = value
            anchored[component] = True
    for kind, faces, _, value in samples:
        if kind == "convection" and value[0] > 0:
            components = np.unique(labels[faces[:, 0]])
            unanchored = components[~anchored[components]]
            offsets[unanchored] = value[1]
            anchored[unanchored] = True
    return offsets, anchored


def _conductivity_regions(num_nodes, tets, pairs, k, links=None):
    """``(regions, labels)`` of the equal-conductivity node regions.

    A node takes the largest conductivity of its tetrahedra, and an edge joins two nodes of the same
    value: a node on an interface belongs to the stiffer side, and an edge between two regions lies
    only in tetrahedra of the lower conductivity. ``links`` (strong thermal contacts) join coincident
    traces the same way: linked nodes take the largest value among them and stay in one region, so a
    strong contact never carries a reference difference. Each region lies in one thermal component
    and one strongly linked contact region."""
    level = np.zeros(num_nodes)
    np.maximum.at(level, tets.ravel(), np.repeat(k, tets.shape[1]))
    if links is not None and links.nnz:
        groups, member = connected_components(links, directed=False)
        top = np.zeros(groups)
        np.maximum.at(top, member, level)
        level = top[member]
        joined = links.tocoo()
        pairs = np.vstack([pairs, np.column_stack([joined.row, joined.col])])
    same = pairs[level[pairs[:, 0]] == level[pairs[:, 1]]]
    graph = sp.coo_matrix((np.ones(len(same)), (same[:, 0], same[:, 1])), shape=(num_nodes,) * 2)
    return connected_components(graph, directed=False)


def _regional_references(split, labels, offsets, prescribed, samples=()):
    """Each region's reference temperature; None when that changes nothing.

    ``labels`` and ``offsets`` are the parent partition (components, or contact regions) and its
    references. A region takes its first prescribed value; in a parent without one (anchored by
    convection), the ambient of the first positive convection on the region; else the parent's
    reference. Also returns which regions have their own prescribed value and which are to be
    estimated after a refused solve: those without one, in a parent that has one or that holds
    several regions."""
    regions, local = split
    reference, own = _reference_temperatures(regions, local, prescribed, ())
    _, first = np.unique(local, return_index=True)
    parent = labels[first]
    held = np.zeros(len(offsets), dtype=bool)
    held[parent[own]] = True
    ambient, cooled = _reference_temperatures(regions, local, {}, samples)
    cooled &= ~held[parent]
    reference[cooled] = ambient[cooled]
    rest = ~own & ~cooled
    reference[rest] = offsets[parent[rest]]
    several = np.bincount(parent, minlength=len(offsets)) > 1
    estimated = ~own & (held[parent] | several[parent])
    if np.array_equal(reference[local], offsets[labels]) and not estimated.any():
        return None
    return local, reference, own, estimated


def _cross_region_rates(stiffness, node_reference):
    """``K T0`` from the off-diagonal entries, ``sum_j K_ij (T0_j - T0_i)``, and its absolute scale.

    Exact for a conductance matrix whose rows sum to zero; the terms are nonzero only on edges
    between regions, so no product of a large entry and a large temperature is formed."""
    coo = stiffness.tocoo()
    jump = node_reference[coo.col] - node_reference[coo.row]
    crossing = jump != 0
    rows, terms = coo.row[crossing], coo.data[crossing] * jump[crossing]
    n = len(node_reference)
    return np.bincount(rows, weights=terms, minlength=n), np.bincount(rows, weights=np.abs(terms), minlength=n)


def _convection_straddle(samples, node_reference):
    """``H T0`` minus what ``boundary_system`` already shifted, on convective triangles whose nodes
    have different references: ``h A / 12 (1 + I) (T0_f - T0_f[0])`` per triangle."""
    rates = np.zeros(len(node_reference))
    for kind, faces, area, value in samples:
        if kind != "convection" or value[0] == 0:
            continue
        jump = node_reference[faces] - node_reference[faces[:, :1]]
        mixed = np.any(jump != 0, axis=1)
        if mixed.any():
            jump = jump[mixed]
            np.add.at(rates, faces[mixed],
                      (value[0] * area[mixed] / 12)[:, None] * (jump + jump.sum(axis=1, keepdims=True)))
    return rates


def solve_steady_heat_3d(mesh: Mesh3D, *, thermal_conductivity, prescribed_temperature,
                         heat_source_density=None, motion=None, inward_heat_flux=None,
                         convection=None, thermal_contact_conductance=None) -> SteadyHeat3DResult:
    """Solve -div(k grad T) = Q with Dirichlet, flux and Robin boundaries.

    mesh: ``galerkin.Mesh3D`` in metres (``from_mesher`` of a meshine or gmshio
        mesh, or ``box_mesh``). Natural data use ``mesh.tagged_faces``.
    thermal_conductivity: finite k > 0 in W/(m K), or {region name: k} over every
        ``mesh.region_names`` entry.
    prescribed_temperature: {node index: temperature K}; every node must lie on the
        exterior boundary. Each component needs a fixed node or positive convection.
    heat_source_density: Q in W/m^3, {region name: Q}, or a callable taking the
        (T, 3) tetrahedron centroids (read-only) and returning (T,) values; None
        (the default) is no source. A (T,) array supplies one value per tetrahedron
        in mesh order.
    inward_heat_flux: {exterior face tag: W/m^2}, positive into the mesh.
    convection: {exterior face tag: (h W/(m^2 K), ambient K)}, with finite h >= 0.
        Flux and convection on the same face are additive. Unspecified faces are
        insulated. These options require a static mesh.
    thermal_contact_conductance: {(tag_a, tag_b): h} in W/(m² K) between
        separately numbered, exactly coincident exterior triangles on a static mesh.
        Positive h joins the thermal components; zero h insulates the traces.
        contact_heat_rate is nodal heat flow in W, positive out of each side.

    motion: ``galerkin.shape.MeshMotion(design_velocity=W, t=t)`` with W (N, 3) solves on
        the nodes X0 + t W and carries the derivative with respect to the JAX or PyTorch
        scalar t (a shape derivative; docs/packages/galerkin/shape_derivative.md). The
        inputs stay NumPy constants or region tables, or a source callback, which is called
        again at the live centroids and must compute with the JAX or PyTorch array it gets.

    NumPy only otherwise: JAX or PyTorch values raise TypeError, and so does a str for a
    quantity (SI numbers only). Raises ValueError on invalid input, a singular
    system, or a failed residual or heat-balance check.
    """
    return _solve_steady_heat_3d(
        mesh, iterate=True, thermal_conductivity=thermal_conductivity, prescribed_temperature=prescribed_temperature,
        heat_source_density=heat_source_density, motion=motion, inward_heat_flux=inward_heat_flux,
        convection=convection, thermal_contact_conductance=thermal_contact_conductance)


def _solve_steady_heat_3d(mesh, *, iterate, thermal_conductivity, prescribed_temperature, heat_source_density=None,
                          motion=None, inward_heat_flux=None, convection=None, thermal_contact_conductance=None):
    """``solve_steady_heat_3d``. ``iterate=False`` keeps the direct solve at every size: the base solve
    of the shape-derivative path (``_moving``) asks for it."""
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection), ("thermal_contact_conductance", thermal_contact_conductance)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("solve_steady_heat_3d takes a galerkin.Mesh3D (use from_mesher)")
    if motion is not None:
        if thermal_contact_conductance is not None and (
                not isinstance(thermal_contact_conductance, Mapping) or thermal_contact_conductance):
            raise ValueError("motion does not support thermal contact")
        if any(data is not None and (not isinstance(data, Mapping) or data)
               for data in (inward_heat_flux, convection)):
            raise ValueError("motion does not support 3D flux or convection boundary data")
        from ._moving import solve_steady_heat_3d_moving
        return solve_steady_heat_3d_moving(mesh, motion, thermal_conductivity=thermal_conductivity,
                                           prescribed_temperature=prescribed_temperature,
                                           heat_source_density=heat_source_density,
                                           direct_solve=lambda moved, **inputs: _solve_steady_heat_3d(
                                               moved, iterate=False, **inputs))
    _refuse_subnormal_volumes(mesh.volumes())
    k = region_property(mesh, thermal_conductivity, "thermal_conductivity", positive=True)
    source = element_source(mesh, 0.0 if heat_source_density is None else heat_source_density)
    exterior_faces = mesh.boundary_faces()
    prescribed = prescribed_nodes(mesh, exterior_faces, prescribed_temperature)
    fixed = np.array(sorted(prescribed), dtype=int)
    pairs = mesh.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])),
                          shape=(mesh.num_nodes,) * 2)
    samples = list(natural_faces(mesh, exterior_faces, prescribed, inward_heat_flux, convection))
    contact = contact_faces(mesh, thermal_contact_conductance, samples)
    thermal_graph = graph
    if contact is not None:
        _, body = connected_components(graph, directed=False)
        thermal_graph = graph + contact.graph(mesh.num_nodes, contact.weight > 0)
    count, labels = connected_components(thermal_graph, directed=False)
    # Solve for the increment from each component's reference temperature, as the 2D steady and
    # transient 3D solvers do. K annihilates constants, so the shift is exact; without it the
    # rounding of K T at T ~ 300 K (about eps |K| |T| per row) enters the reaction and can exceed
    # the balance gate for a small load (1e-7 W against 1e-15 W of rounding).
    offsets, anchored = _reference_temperatures(count, labels, prescribed, samples)
    if not anchored.all():
        raise ValueError("each connected component of the mesh needs a Dirichlet node or positive convection; "
                         f"components {np.flatnonzero(~anchored).tolist()} have neither")

    stiffness = _assemble_stiffness_3d(mesh, k).tocsr()
    regional = estimated = None
    contact_labels = contact_anchored = None
    if contact is not None:
        # Keep independent reference temperatures across weak interfaces. Their
        # small heat flow can coexist with nearly isothermal solids at different
        # reservoir temperatures. Strongly linked traces share a reference.
        links = contact.graph(mesh.num_nodes, contact.strong_faces(stiffness))
        regions, local = connected_components(graph + links, directed=False)
        reference, anchored = _reference_temperatures(regions, local, prescribed, samples)
        _, first = np.unique(local, return_index=True)
        reference[~anchored] = offsets[labels[first[~anchored]]]
        labels, offsets = local, reference
        contact_labels, contact_anchored = labels, anchored
    # One reference per component (or contact region) stores a stiff region's temperature as a large
    # increment (40 K over a 1e-7 K variation at a conductivity ratio of 1e8), and K u then cancels
    # about eps |K| |u| per row in the reaction and the balance. Each region of equal conductivity
    # with a prescribed node takes its first prescribed value instead, a region of a parent held only by
    # convection the ambient of its first convection; the others keep their parent's.
    # The terms between regions enter by _cross_region_rates; the contact solve keeps its own regions
    # and takes the nodal references. When nothing changes the solve is the one of before, bit for bit.
    refined = _regional_references(_conductivity_regions(mesh.num_nodes, mesh.tets, pairs, k,
                                                         None if contact is None else links),
                                   labels, offsets, prescribed, samples)
    if refined is not None:
        labels, offsets, regional, estimated = refined
    load = _source_load_3d(mesh, source)
    conduction = stiffness
    fixed_temperatures = [prescribed[node] for node in fixed]
    free = np.setdiff1d(np.arange(mesh.num_nodes), fixed)
    solved = {}

    def attempt(offsets):
        robin, outward, ambient = boundary_system(samples, labels, offsets)
        node_offsets = offsets[labels]
        rhs, stiffness = load, conduction
        if samples:
            rhs = load - outward + ambient
            stiffness = conduction + robin
        straddle = cross_scale = None
        if regional is not None:
            cross, cross_scale = _cross_region_rates(conduction, node_offsets)
            straddle = _convection_straddle(samples, node_offsets)
            rhs = rhs - cross - straddle
        if not (np.all(np.isfinite(stiffness.data)) and np.all(np.isfinite(rhs))):
            raise ValueError("assembled heat system exceeds floating-point range")
        fixed_values = {node: value - node_offsets[node] for node, value in prescribed.items()}

        def finish(increment, bulk_increment, contact_rate):
            temperature = increment + node_offsets
            temperature[fixed] = fixed_temperatures
            residual = stiffness @ bulk_increment - rhs
            if contact_rate is not None:
                residual += contact_rate
            if not (np.all(np.isfinite(temperature)) and np.all(np.isfinite(residual))):
                raise ValueError("nonfinite heat solution or residual")
            solved["temperature"] = temperature
            nodal_scale = abs(stiffness) @ np.abs(bulk_increment) + np.abs(rhs)
            if cross_scale is not None:
                nodal_scale += cross_scale
            if contact_rate is not None:
                nodal_scale += np.abs(contact_rate)
            scale = max(float(np.linalg.norm(nodal_scale, np.inf)), np.finfo(float).tiny)
            if len(free) and np.linalg.norm(residual[free], np.inf) > _RESIDUAL_TOLERANCE * scale:
                raise ValueError("heat solve failed the normalized free residual tolerance")
            reaction = np.zeros(mesh.num_nodes)
            reaction[fixed] = residual[fixed]
            convective = robin @ bulk_increment - ambient
            if straddle is not None:
                convective += straddle
            rates = (load, reaction, -outward, -convective)
            balance_scale = max(sum(float(np.abs(rate).sum()) for rate in rates), np.finfo(float).tiny)
            balance_error = abs(sum(float(rate.sum()) for rate in rates)) / balance_scale
            if not np.isfinite(balance_scale) or not np.isfinite(balance_error) or balance_error > _BALANCE_TOLERANCE:
                raise ValueError("heat solve failed the normalized heat balance tolerance")
            if contact_rate is not None:
                # Check each original solid before the links joined its thermal graph.
                # Internal contact rates cancel in the global balance above.
                local = (*rates, -contact_rate)
                imbalance = sum(np.bincount(body, weights=rate) for rate in local)
                throughput = sum(np.bincount(body, weights=np.abs(rate)) for rate in local)
                roundoff = 32 * np.finfo(float).eps * np.bincount(body, weights=nodal_scale)
                if (not np.all(np.isfinite(imbalance) & np.isfinite(throughput) & np.isfinite(roundoff))
                        or np.any(np.abs(imbalance) > _BALANCE_TOLERANCE * throughput + roundoff)):
                    raise ValueError("thermal contact failed the heat balance on a connected solid")
            gradients, _ = _tet_gradients(mesh)
            # The reference differences inside a tetrahedron are exact, and zero inside a region.
            local = bulk_increment[mesh.tets] + (node_offsets[mesh.tets] - node_offsets[mesh.tets[:, :1]])
            flux = -k[:, None] * np.einsum("tnd,tn->td", gradients, local)
            return SteadyHeat3DResult(temperature, flux, load, reaction, residual, k, source,
                                      balance_error, fixed, outward, convective, contact_rate)

        if contact is None and iterate and mesh.num_nodes - len(fixed_values) > _spd_solve.ITERATIVE_ABOVE:
            # Above _spd_solve.ITERATIVE_ABOVE free unknowns: conjugate gradients, accepted by a correction on
            # the recomputed residual (the rule is in _spd_solve). When the iteration is not accepted, or a
            # check below fails on its result, the direct solve of smaller systems follows and decides.
            accepted = _spd_solve.iterate_dirichlet(stiffness, rhs, fixed_values,
                                                    correction_limit=_CORRECTION_LIMIT)
            if accepted is not None:
                try:
                    return finish(accepted, accepted, None)
                except ValueError:
                    pass
        solved.clear()
        contact_rate = None
        try:
            if contact is None:
                increment = _solve_dirichlet(stiffness, rhs, fixed_values)
                bulk_increment = increment
            else:
                increment, bulk_increment, contact_rate = contact.solve(stiffness, rhs, fixed_values, links,
                                                                       node_offsets, contact_labels,
                                                                       contact_anchored)
        except (RuntimeError, ValueError) as exc:
            raise ValueError("singular or ill-conditioned constrained heat system") from exc
        return finish(increment, bulk_increment, contact_rate)

    try:
        return attempt(offsets)
    except ValueError:
        # Only a residual or balance refusal of a finite solution leaves its temperature here.
        if estimated is None or not estimated.any() or "temperature" not in solved:
            raise
    mean = np.bincount(labels, weights=solved["temperature"], minlength=len(offsets)) / np.bincount(
        labels, minlength=len(offsets))
    offsets = offsets.copy()
    offsets[estimated] = mean[estimated]
    return attempt(offsets)
