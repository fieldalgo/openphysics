# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Temperature in a long straight duct with a liquid-metal flow, where velocity and temperature are fully developed.

With a heat input that does not change along the duct the temperature is T = G z + T'(x, y) far from the inlet. Its
rise G per metre follows from the heat input and the flow rate, and T' solves on the section

    rho_c u G - div(k grad T') = Q.

The flow is a ``galerkin.mhd_duct`` result and is not changed by the heat. Q is its Joule and viscous heat and any
other source; solid walls conduct and make Joule heat too. P2 temperature on the flow's mesh, one linear solve.
Not covered: the thermal entry length (often longer than the duct), a wall kept at one temperature along the duct,
buoyancy, turbulence. Equations, limits and measured errors: docs/packages/galerkin/duct_heat.md.

SI units, NumPy values only.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.sparse import coo_array, csr_array
from scipy.sparse.linalg import splu

from . import _p2_geometry as _p2
from ._conjugate_heat_common import source_values
from ._mhd_heat import EDGE_SHAPES, EDGE_WEIGHTS
from ._public import ResultSurface, refuse_text
from .core.checks import finite_scalar, readonly_copy, refuse_live
from .core.quadrature import triangle_symmetric_rule
from .materials import region_property
from .mesh import Mesh
from .mhd_duct import MhdDuctResult

__all__ = ["DuctHeatResult", "solve_duct_heat"]

#: a net flow below this share of int rho_c |u| cannot carry the heat away
NET_FLOW = 1e-9
#: a heat below this share of all heats, or a temperature difference below it of the largest, is rounding
ROUNDING = 1e-11
_SIMPSON = np.array([1.0, 1.0, 4.0])/6


@dataclass(frozen=True)
class DuctHeatResult(ResultSurface):
    """The temperature of ``solve_duct_heat``; heat rates are per metre of duct length (``_per_depth``).

    ``temperature_rise`` (N + E,) K above the bulk temperature at the nodes, then at the midpoints of ``edges``. The
    bulk temperature is the mean over the section weighted with rho_c u; it grows by ``axial_temperature_gradient``
    K/m along +z. ``wall_temperature_rise`` {wall: K} is the mean along each exterior tag and along each interface of
    the liquid with a solid region ("interface with <region>"). ``maximum_wall_temperature_rise`` is the largest value
    where the liquid touches a wall, ``maximum_temperature_rise`` the largest of the section, both over the nodes and
    midpoints. ``nusselt_number`` is q D/(k dT): the mean heat flux q into the liquid through all its walls, the
    hydraulic diameter D of the flow, the liquid's mean k and the walls' mean temperature above the bulk;
    ``wall_nusselt_number`` {tag: value} is that of each exterior wall of the liquid that has a heat flux. Volume heat
    raises the wall too, so both can be negative or without meaning where it dominates; None where no net heat enters
    through the walls or dT is 0.
    ``heat_rate_per_depth`` {"walls", "source", "joule", "viscous", "thin walls": W/m} are the heat inputs, "joule"
    that of the solid walls included. ``relative_energy_balance`` is the gap between their sum and the heat the flow
    carries away, over the sum of their sizes.
    """

    mesh: Mesh
    edges: np.ndarray
    temperature_rise: np.ndarray
    axial_temperature_gradient: float
    wall_temperature_rise: Mapping
    maximum_wall_temperature_rise: float
    maximum_temperature_rise: float
    nusselt_number: float | None
    wall_nusselt_number: Mapping
    heat_rate_per_depth: Mapping
    relative_energy_balance: float

    BASIS = "planar"
    PER_DEPTH_KIND = "heat rates"
    UNITS = MappingProxyType({
        "temperature_rise": "K", "axial_temperature_gradient": "K/m", "wall_temperature_rise": "K",
        "maximum_wall_temperature_rise": "K", "maximum_temperature_rise": "K", "nusselt_number": "1",
        "wall_nusselt_number": "1", "heat_rate_per_depth": "W/m", "relative_energy_balance": "1"})


def _wall_conditions(boundary, known, flux, uniform):
    """({tag: W/m^2}, [(tags, W/m)]) after the checks: known walls, no symmetry side, one condition an edge.
    ``known`` are the mesh's tags."""
    for name, value in (("inward_heat_flux", flux), ("axially_uniform_heat", uniform)):
        refuse_text(name, value)
        if value is not None and not isinstance(value, Mapping):
            raise ValueError(f"{name} must map boundary edge tags to values")
    owner = {}

    def claim(tag, name):
        if tag not in boundary.members:
            raise ValueError(f"{name}: the tag {tag!r} must hold exterior edges only, at least one" if tag in known else
                             f"{name}: unknown boundary edge tag {tag!r}")
        rows = boundary.members[tag]
        if not np.all(boundary.no_slip[rows]):
            raise ValueError(f"{name}: {tag!r} " + ("is" if not np.any(boundary.no_slip[rows]) else "holds a part of")
                             + " a symmetry side of the flow; no heat crosses it")
        if tag in owner:
            raise ValueError(f"the tag {tag!r} has two thermal conditions: {owner[tag]} and {name}")
        shared = next((other for other in owner if len(np.intersect1d(boundary.members[other], rows))), None)
        if shared is not None:
            raise ValueError(f"the tags {shared!r} and {tag!r} share an edge and both have a thermal condition")
        owner[tag] = name
    fluxes, groups = {}, []
    for tag, value in (flux or {}).items():
        claim(tag, "inward_heat_flux")
        refuse_live(value, "inward_heat_flux")
        fluxes[tag] = finite_scalar(value, f"inward_heat_flux[{tag!r}]")
    for key, value in (uniform or {}).items():
        tags = (key,) if isinstance(key, str) else key
        if not isinstance(tags, tuple) or not tags or not all(isinstance(tag, str) for tag in tags):
            raise ValueError("axially_uniform_heat must map a boundary edge tag, or a tuple of them that share one "
                             "temperature, to W/m")
        for tag in tags:
            claim(tag, "axially_uniform_heat")
        refuse_live(value, "axially_uniform_heat")
        groups.append((tags, finite_scalar(value, f"axially_uniform_heat[{key!r}]")))
    return fluxes, groups


def _solve(matrix, load, index, size):
    """The solution of the singular system with the first unknown of the reduced set at 0."""
    reduce = csr_array((np.ones(len(index)), (np.arange(len(index)), index)), shape=(len(index), size))
    small, right = (reduce.T@matrix@reduce).tocsc()[1:, 1:], (reduce.T@load)[1:]
    factor = splu(small)
    value = factor.solve(right)
    value += factor.solve(right-small@value)
    return np.concatenate([[0.0], value])[index]


def solve_duct_heat(flow, *, thermal_conductivity, volumetric_heat_capacity, inward_heat_flux=None,
                    axially_uniform_heat=None, heat_source_density=None, joule_heating=True,
                    viscous_heating=True) -> DuctHeatResult:
    """Solve the fully developed temperature on the section of ``flow``, in SI.

    flow: an ``MhdDuctResult`` of ``galerkin.mhd_duct.solve_mhd_duct`` with a net flow rate.
    thermal_conductivity: W/(m K) > 0, a scalar or an exact region table, of the solid walls too.
    volumetric_heat_capacity: rho_c in J/(m^3 K) > 0 of the liquid, a scalar or a region table; one of a solid region
        is not used and may be left out.
    inward_heat_flux: {edge tag: W/m^2} entering the section, the same at every point of the tag. Negative cools.
    axially_uniform_heat: {edge tag or tuple of tags: W/m} entering per metre of duct through walls that have one
        temperature round the section, as a well conducting wall gives; the flux along them is a result.
    heat_source_density: W/m^3 besides the flow's own heat, as in ``galerkin.conjugate_heat``.
    joule_heating, viscous_heating: whether the flow's own heat counts; that of its thin and solid walls is Joule heat.

    Any other exterior edge is insulated, and so is a symmetry side of the flow. Raises TypeError for text and for JAX
    or PyTorch values and ValueError for other bad input. A wall whose temperature is the same all along the duct is
    another problem, in which T' decays along z, and has no key here.
    """
    if not isinstance(flow, MhdDuctResult):
        raise TypeError("flow must be the MhdDuctResult of galerkin.mhd_duct.solve_mhd_duct")
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("heat_source_density", heat_source_density)):
        refuse_text(name, value)
        refuse_live(value, name)
    for name, value in (("joule_heating", joule_heating), ("viscous_heating", viscous_heating)):
        if not isinstance(value, (bool, np.bool_)):
            raise ValueError(f"{name} must be True or False")
    record, mesh = flow.heat_record, flow.mesh
    boundary, liquid = record.boundary, record.liquid
    fluxes, groups = _wall_conditions(boundary, mesh.boundary_edges, inward_heat_flux, axially_uniform_heat)
    if isinstance(volumetric_heat_capacity, Mapping) and mesh.region_names is not None:
        solid = {mesh.region_names[k] for k in np.unique(np.asarray(mesh.regions)[~liquid]).tolist()}
        volumetric_heat_capacity = {**volumetric_heat_capacity, **dict.fromkeys(solid, 1.0)}
    conduction, capacity = (
        np.broadcast_to(np.asarray(region_property(mesh, value, name, positive=True), dtype=float), (len(liquid),))
        for value, name in ((thermal_conductivity, "thermal_conductivity"),
                            (volumetric_heat_capacity, "volumetric_heat_capacity")))

    space = _p2.space(mesh)
    cells, size = space.cells, space.size
    gradient, area, *_rest = _p2.affine_geometry(mesh)
    bary, rule = triangle_symmetric_rule(6)
    weights, shapes, slopes = area[:, None]*rule, _p2.basis(bary), _p2.basis_gradients(gradient, bary)
    points = np.einsum("qa,tad->tqd", bary, np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.triangles)])

    def assemble(density):
        """int density N_i over the section."""
        return np.bincount(cells.ravel(), np.einsum("tq,qi->ti", weights*density, shapes).ravel(), size)

    def on_edges(density):
        """int density N_i along the exterior edges, of (E, 3) values at the Gauss points."""
        local = boundary.length[:, None]*((density*EDGE_WEIGHTS)@EDGE_SHAPES)
        return np.bincount(boundary.edges.ravel(), local.ravel(), size)

    carried = capacity[:, None]*np.where(liquid[:, None], flow.axial_velocity[cells]@shapes.T, 0.0)
    advection, gross = assemble(carried), float(np.sum(weights*abs(carried)))
    net = float(np.sum(weights*carried))
    if not abs(net) > NET_FLOW*gross:
        raise ValueError("the flow has no net flow rate: it cannot carry the heat away, and no temperature is fully "
                         "developed")

    joule, viscous = record.densities(flow, own=True)
    if isinstance(heat_source_density, np.ndarray) and heat_source_density.ndim == 2:       # at conjugate_heat's points
        *_rest, places, rule, points = _p2.affine_geometry(mesh)
        measure, basis = area[:, None]*rule, _p2.basis(places)
    else:
        measure, basis = weights, shapes
    source = measure*source_values(mesh, heat_source_density, points)
    loads = {"source": np.bincount(cells.ravel(), np.einsum("tq,qi->ti", source, basis).ravel(), size),
             "joule": assemble(joule)*bool(joule_heating), "viscous": assemble(viscous)*bool(viscous_heating),
             "thin walls": on_edges(record.sheet_heat(flow))*bool(joule_heating)}
    given = np.zeros(len(boundary.edges))
    for tag, value in fluxes.items():
        given[boundary.members[tag]] = value
    loads["walls"] = on_edges(np.repeat(given[:, None], 3, axis=1))
    index, taken = np.arange(size), np.zeros(size, dtype=bool)             # unknowns of one group share one number
    for tags, value in groups:
        dofs = np.unique(boundary.edges[np.concatenate([boundary.members[tag] for tag in tags])])
        if np.any(taken[dofs]):
            raise ValueError(f"axially_uniform_heat: {tags} touches another group, which would then have the same "
                             "temperature; put the tags into one group with the heat of both")
        index[dofs], taken[dofs] = dofs[0], True
        loads["walls"][dofs[0]] += value
    rates = {name: float(loads[name].sum()) for name in ("walls", "source", "joule", "viscous", "thin walls")}
    axial = sum(rates.values())/net

    local = np.einsum("tqia,tqja,tq->tij", slopes, slopes, conduction[:, None]*weights, optimize=True)
    matrix = coo_array((local.ravel(), (np.repeat(cells, 6, axis=1).ravel(), np.tile(cells, (1, 6)).ravel())),
                       shape=(size, size)).tocsr()
    _names, index = np.unique(index, return_inverse=True)
    load = sum(loads.values())-axial*advection
    rise = _solve(matrix, load, index, int(index.max())+1)
    rise -= float(advection@rise)/net

    outside = boundary.no_slip
    sides = {tag: (boundary.edges[rows], boundary.length[rows]) for tag, rows in [
        *((tag, rows[boundary.no_slip[rows]]) for tag, rows in boundary.members.items()),
        *((tag, boundary.of(tag)) for tag in boundary.tags if tag not in boundary.members)] if len(rows)}
    inner = np.asarray(record.wall_labels[record.exterior_walls:], dtype=object)
    for name in dict.fromkeys(inner.tolist()):
        rows = record.exterior_walls+np.flatnonzero(inner == name)
        sides[name] = record.wall_edges[rows], record.wall_length[rows]
    wall_rise = {name: float(length@(rise[edges]@_SIMPSON)/length.sum()) for name, (edges, length) in sides.items()}

    liquid_area = float(area[liquid].sum())
    conductivity = float(conduction[liquid]@area[liquid])/liquid_area
    volume = float(source[liquid].sum())+float((weights[liquid]*(
        joule[liquid]*bool(joule_heating)+viscous[liquid]*bool(viscous_heating))).sum())
    wetted, gross, size_of_rise = float(record.wall_length.sum()), sum(map(abs, rates.values())), float(abs(rise).max())

    def nusselt(heat, perimeter, over):
        """None where the heat or the temperature difference is the rounding of a sum that cancels."""
        if abs(heat) <= ROUNDING*gross or abs(over) <= ROUNDING*size_of_rise:
            return None
        return float(heat/perimeter*flow.hydraulic_diameter/(conductivity*over))
    overall = nusselt(axial*net-volume, wetted, float(record.wall_length@(rise[record.wall_edges]@_SIMPSON))/wetted)
    sheet = boundary.length*(record.sheet_heat(flow)@EDGE_WEIGHTS)*bool(joule_heating)
    wall_nusselt, wet = {}, liquid[boundary.owner]
    for tags, heat in [((tag,), value*float(boundary.length[boundary.members[tag]].sum()))
                       for tag, value in fluxes.items()]+groups:
        rows = np.concatenate([boundary.members[tag] for tag in tags])
        heat = heat+float(sheet[rows].sum())
        if heat != 0 and np.all(wet[rows]):
            total = float(boundary.length[rows].sum())
            value = nusselt(heat, total, float(boundary.length[rows]@(rise[boundary.edges[rows]]@_SIMPSON))/total)
            wall_nusselt.update(dict.fromkeys(tags, value))
    scale = sum(abs(value) for value in rates.values())
    residual = float(np.sum(matrix@rise-load))
    return DuctHeatResult(
        mesh, readonly_copy(space.edges), readonly_copy(rise), float(axial), MappingProxyType(wall_rise),
        float(rise[record.wall_edges].max()), float(rise.max()), overall, MappingProxyType(wall_nusselt),
        MappingProxyType(rates), abs(residual)/scale if scale > 0 else 0.0)
