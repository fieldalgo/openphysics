# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Fully developed laminar flow of a liquid metal along a straight duct in a transverse magnetic field, steady.

Low magnetic Reynolds number (inductionless): the given field B is not changed by the currents. The unknowns on
the section are the axial velocity and the electric potential, both quadratic, in one symmetric form whose energy
balance is exact. Walls are insulating, thin conducting, solid (regions of the mesh) or perfectly conducting.
Hartmann layers of thickness sqrt(mu/sigma)/B and side layers must be resolved by the mesh: see
``rectangular_duct_mesh`` and ``MhdLayerWarning``. The flow is assumed laminar and fully developed whatever its
Reynolds number. Not covered: entry lengths, fields that change along the duct, turbulence, the induced field.
The temperature is ``galerkin.duct_heat``'s.
Equations, limits and measured errors: docs/packages/galerkin/mhd_duct.md.

SI units, NumPy values only. The axis is z = x cross y and the pressure gradient is positive when it drives the
flow along +z.
"""
from collections.abc import Mapping
from dataclasses import dataclass, field as _field
from types import MappingProxyType

import numpy as np
from scipy.sparse import block_array, coo_array, diags_array
from scipy.sparse.linalg import splu

from . import _p2_geometry as _p2
from ._mhd_duct_common import (ElementFields, duct_boundary, liquid_walls, sample_field, surface_matrix,
                               symmetry_potentials, wall_layers)
from ._mhd_heat import DuctHeat, HeatOfFlow, heat_rule, kept_field
from ._mhd_layers import MhdLayerWarning, warn_layers
from ._public import ResultSurface, refuse_text
from .core.checks import finite_scalar, positive_real, readonly_copy, refuse_live
from .core.triangles import triangle_geometry
from .materials import region_property
from .mesh import Mesh

__all__ = ["MhdDuctResult", "MhdLayerWarning", "rectangular_duct_mesh", "solve_mhd_duct"]

MAX_UNKNOWNS = 1_000_000
REFINEMENT_STEPS = 2


@dataclass(frozen=True)
class MhdDuctResult(HeatOfFlow, ResultSurface):
    """The flow of ``solve_mhd_duct``; currents and powers are per metre of duct length (``_per_depth``).

    ``axial_velocity`` and ``electric_potential`` (N + E,) at the nodes, then at the midpoints of ``edges``; with no
    prescribed potential the mean of the potential over the section is zero. ``current_density`` (M, 2) A/m^2 is the
    mean in each triangle. ``pressure_gradient`` is -dp/dz in Pa/m, positive when it drives the flow along +z.
    ``wall_edges`` (W, 2) with ``wall_tags`` are the exterior edges, counterclockwise, and
    ``wall_sheet_current_density`` (W,) A/m the current a thin wall carries along each. ``reaction_current_per_depth``
    {electrode: A/m} is positive into the fluid; a floating group, keyed by its tuple of tags, carries none.
    The powers satisfy pressure_gradient * volumetric_flow_rate + inward_electric_power_per_depth =
    viscous_dissipation_per_depth + joule_power_per_depth + wall_joule_power_per_depth.
    With solid regions the mean velocity, hydraulic diameter, viscosity and Hartmann number are the liquid's, and
    ``joule_power_per_depth`` is the liquid's; ``wall_joule_power_per_depth`` is that of the thin and the solid walls.
    ``hartmann_number`` uses the root mean square field, half the liquid's extent along the mean field, mirrored
    across the ``velocity_symmetry`` sides, and the mean properties; the rest is the modelled section's.
    ``hartmann_layer_cells`` and ``side_layer_cells`` {tag: cells across the layer, the smallest on the wall}: the layer
    thickness over the wall cell of the coarsest mesh with growth 1.4 that the cells through the layer fit.
    ``charge_imbalance`` is the largest net current of a triangle over the largest current through a triangle's edge:
    the potential conserves charge for every nodal test function, not triangle by triangle. It is often near 1 at large
    Hartmann numbers on good meshes and does not judge a mesh.
    ``heat_record`` holds what ``heat_source_density`` and ``galerkin.duct_heat`` need besides these fields.
    """

    mesh: Mesh
    edges: np.ndarray
    axial_velocity: np.ndarray
    electric_potential: np.ndarray
    current_density: np.ndarray
    pressure_gradient: float
    volumetric_flow_rate: float
    mean_axial_velocity: float
    hydraulic_diameter: float
    dynamic_viscosity: float
    mass_density: float | None
    wall_edges: np.ndarray
    wall_tags: tuple
    wall_sheet_current_density: np.ndarray
    reaction_current_per_depth: dict
    viscous_dissipation_per_depth: float
    joule_power_per_depth: float
    wall_joule_power_per_depth: float
    inward_electric_power_per_depth: float
    hartmann_number: float
    hartmann_layer_cells: dict
    side_layer_cells: dict
    charge_imbalance: float
    heat_record: DuctHeat = _field(repr=False, compare=False)

    BASIS = "planar"
    PER_DEPTH_KIND = "currents and powers"
    UNITS = MappingProxyType({
        "axial_velocity": "m/s", "electric_potential": "V", "current_density": "A/m^2", "pressure_gradient": "Pa/m",
        "volumetric_flow_rate": "m^3/s", "mean_axial_velocity": "m/s", "hydraulic_diameter": "m",
        "dynamic_viscosity": "Pa s", "mass_density": "kg/m^3", "wall_sheet_current_density": "A/m",
        "reaction_current_per_depth": "A/m", "viscous_dissipation_per_depth": "W/m", "joule_power_per_depth": "W/m",
        "wall_joule_power_per_depth": "W/m", "inward_electric_power_per_depth": "W/m", "hartmann_number": "1"})

    def pressure_drop(self, *, length):
        """Pressure drop in Pa over ``length`` m of fully developed duct."""
        refuse_text("length", length)
        return self.pressure_gradient*positive_real(length, "length")

    def _density(self, what):
        if self.mass_density is None:
            raise ValueError(f"the {what} needs mass_density in solve_mhd_duct")
        return self.mass_density

    def reynolds_number(self):
        """rho U D_h/mu with the mean velocity and the hydraulic diameter 4 area/(length of the no-slip walls)."""
        density = self._density("Reynolds number")
        return density*abs(self.mean_axial_velocity)*self.hydraulic_diameter/self.dynamic_viscosity

    def friction_factor(self):
        """Darcy friction factor 2 D_h (-dp/dz)/(rho U |U|), four times the Fanning factor."""
        density = self._density("friction factor")
        if self.mean_axial_velocity == 0:
            raise ValueError("the friction factor is undefined without flow")
        mean = self.mean_axial_velocity
        return 2*self.hydraulic_diameter*self.pressure_gradient/(density*mean*abs(mean))


def _graded(half, layer, fraction, largest):
    """Coordinates from a wall (0) to the centre (half): 5 layers of cells ``fraction``*layer, then growth by 1.4."""
    first = fraction*layer
    count = round(5/fraction)
    if count*first >= half or first >= largest:
        return np.linspace(0, half, int(np.ceil(half/min(first, largest)-1e-9))+1)
    widths = []
    size, left = first, half-count*first
    while left > 1e-12*half:
        size = min(1.4*size, largest)
        widths.append(size)
        left -= size
    widths = np.array(widths)*(half-count*first)/np.sum(widths)
    return np.concatenate([np.arange(count+1)*first, count*first+np.cumsum(widths)])


def rectangular_duct_mesh(*, width, height, hartmann_number, field_axis, refinements=0):
    """A rectangle centred on the origin with cells graded into the Hartmann and the side layers.

    width, height: extents in x and y, m.
    hartmann_number: |B| H sqrt(sigma/mu) with H the half extent along the field.
    field_axis: "x" or "y", the direction of the field; the walls across it get the Hartmann grading.
    refinements: how many times every triangle is cut in four.

    Cells are half a Hartmann layer (an eighth of a side layer) thick over five layers, then grow by 1.4 up to a
    tenth of the half extent. Edge tags "left", "right", "bottom", "top".
    """
    for name, value in (("width", width), ("height", height), ("hartmann_number", hartmann_number)):
        refuse_text(name, value)
    half = {"x": positive_real(width, "width")/2, "y": positive_real(height, "height")/2}
    if not isinstance(field_axis, str) or field_axis not in half:
        raise ValueError("field_axis must be 'x' or 'y'")
    ha = positive_real(hartmann_number, "hartmann_number")
    if isinstance(refinements, (bool, np.bool_)) or not isinstance(refinements, (int, np.integer)) or refinements < 0:
        raise ValueError("refinements must be an integer >= 0")
    along = half[field_axis]
    axes = {}
    for axis, extent in half.items():
        layer, fraction = (along/ha, 0.5) if axis == field_axis else (along/np.sqrt(ha), 0.125)
        x = _graded(extent, layer, fraction, 0.1*extent)
        x[-1] = extent
        for _ in range(int(refinements)):
            x = np.insert(x, np.arange(1, len(x)), (x[1:]+x[:-1])/2)
        axes[axis] = np.concatenate([x-extent, (extent-x)[-2::-1]])
    x, y = axes["x"], axes["y"]
    nx, ny = len(x), len(y)
    nodes = np.column_stack([np.tile(x, ny), np.repeat(y, nx)])
    index = np.arange(nx*ny).reshape(ny, nx)
    a, b, c, d = (part.ravel() for part in (index[:-1, :-1], index[:-1, 1:], index[1:, 1:], index[1:, :-1]))
    triangles = np.concatenate([np.column_stack([a, b, c]), np.column_stack([a, c, d])])
    sides = {"left": index[:, 0], "right": index[:, -1], "bottom": index[0], "top": index[-1]}
    return Mesh(nodes, triangles, sides, {tag: np.column_stack([line[:-1], line[1:]]) for tag, line in sides.items()})


def _mirrored(corners, points, boundary):
    """The ``corners`` and their images in the lines of the symmetry sides: the full section that they stand for."""
    sides = np.flatnonzero(~boundary.no_slip)
    if not len(sides):
        return corners
    normal, place = boundary.normal[sides], points[boundary.edges[sides, 2]]
    size = np.ptp(corners, axis=0).max()
    offset = np.sum(normal*(place-corners[0]), axis=1)
    _, first = np.unique(np.round(np.column_stack([normal, offset/size]), 6), axis=0, return_index=True)
    if len(first) > 4:                                       # a curved side mirrors nothing
        return corners
    for k in first:
        corners = np.concatenate([corners, corners-2*np.outer((corners-place[k])@normal[k], normal[k])])
    return corners


def _reduction(boundary, walls, size):
    """(index, given) over velocity then potential unknowns: the reduced unknown or -1, and the prescribed values."""
    index = np.zeros(2*size, dtype=int)
    given = np.zeros(2*size)
    index[walls.still] = -1
    groups, grounded = [], False
    for _label, dofs, value in boundary.electrodes:
        if value is None:
            groups.append(size+dofs)
        else:
            index[size+dofs], given[size+dofs], grounded = -1, value, True
    if not grounded:                                    # only differences of the potential matter: hold one unknown
        index[groups.pop(0) if groups else size] = -1
    for dofs in groups:
        index[dofs[1:]] = -2
    free = index == 0
    index[free] = np.arange(np.count_nonzero(free))
    for dofs in groups:
        index[dofs] = index[dofs[0]]
    return index, given, grounded


class ReducedFactor:
    """The factorized reduced symmetric positive definite system, for one full right-hand side after another.

    ``matrix`` is factorized; the refinement takes its residual from ``apply``, which loses less to rounding.
    """

    def __init__(self, matrix, apply, index):
        rows = np.flatnonzero(index >= 0)
        count = int(index.max())+1
        self.reduce = coo_array((np.ones(len(rows)), (rows, index[rows])), shape=(len(index), count)).tocsr()
        system = (self.reduce.T@matrix@self.reduce).tocsc()
        self.scale = 1/np.sqrt(system.diagonal())
        system = (diags_array(self.scale)@system@diags_array(self.scale)).tocsc()
        self.factor = splu(system, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
        self.apply = apply

    def solve(self, load):
        scale, reduce = self.scale, self.reduce
        x = scale*self.factor.solve(scale*(reduce.T@load))
        for _ in range(REFINEMENT_STEPS):
            x += scale*self.factor.solve(scale*(reduce.T@(load-self.apply(reduce@x))))
        return reduce@x


def _imbalance(cells, points, current):
    """Largest |net current| of a triangle over the largest |current| through one of its edges."""
    corner = points[cells[:, :3]]
    largest = 0.0
    total = np.zeros(len(cells))
    s, w = np.polynomial.legendre.leggauss(3)
    for k in range(3):
        a, b = corner[:, k], corner[:, (k+1) % 3]
        outward = np.column_stack([(b-a)[:, 1], -(b-a)[:, 0]])
        bary = np.zeros((3, 3))
        bary[:, k], bary[:, (k+1) % 3] = (1-s)/2, (1+s)/2
        flux = np.einsum("tqa,ta,q->t", current(bary), outward, w/2)
        total += flux
        largest = max(largest, float(np.abs(flux).max()))
    net = float(np.abs(total).max())
    return net/largest if largest > 0 else 0.0


class DuctFlow:
    """The section with its conditions and matrices; ``result`` makes the ``MhdDuctResult`` of a solution.

    A solution, a load and ``given``, the prescribed potentials, are (2 (N + E),): the axial velocity, then the
    potential. ``push`` is the load of a unit pressure gradient.
    """

    def __init__(self, mesh, dynamic_viscosity, electrical_conductivity, magnetic_flux_density, wall_sheet_conductance,
                 prescribed_electric_potential, floating_electrodes, velocity_symmetry, solid_regions, stacklevel):
        for name, value in (("dynamic_viscosity", dynamic_viscosity),
                            ("electrical_conductivity", electrical_conductivity)):
            refuse_text(name, value)
            refuse_live(value, name)
        p, t, area, _boundary, components, _labels = triangle_geometry(mesh)
        if components != 1:
            raise ValueError("the mesh must be connected")
        if isinstance(dynamic_viscosity, Mapping) and isinstance(solid_regions, (list, tuple)):
            dynamic_viscosity = {**{name: 1.0 for name in solid_regions}, **dynamic_viscosity}
        viscosity, conductivity = (
            np.broadcast_to(np.asarray(region_property(mesh, value, label, positive=True), dtype=float), (len(t),))
            for value, label in ((dynamic_viscosity, "dynamic_viscosity"),
                                 (electrical_conductivity, "electrical_conductivity")))
        space = _p2.space(mesh)
        size = space.size
        if 2*size > MAX_UNKNOWNS:
            raise ValueError(f"the system has {2*size} unknowns, above the direct-solve limit of {MAX_UNKNOWNS}")
        points = np.concatenate([p, p[space.edges].mean(axis=1)])
        boundary = duct_boundary(mesh, space, points, wall_sheet_conductance, prescribed_electric_potential,
                                 floating_electrodes, velocity_symmetry)
        boundary = symmetry_potentials(boundary, points, magnetic_flux_density)
        walls = liquid_walls(mesh, space, points, boundary, solid_regions)
        liquid = slice(None) if np.all(walls.liquid) else walls.liquid          # the whole section, without a copy
        fields = ElementFields(mesh, space, area, magnetic_flux_density)
        layers = wall_layers(mesh, walls, points, magnetic_flux_density, viscosity, conductivity)
        warn_layers(layers, stacklevel=stacklevel)

        velocity_block, force, supply, potential_block = fields.blocks(viscosity, conductivity)
        matrix = block_array([[velocity_block, force], [supply, potential_block+surface_matrix(boundary, size)]],
                             format="csr")
        section = fields.load()
        push = np.concatenate([section, np.zeros(size)])
        index, given, grounded = _reduction(boundary, walls, size)
        self.mesh, self.field, self.nodes, self.triangles, self.area = mesh, magnetic_flux_density, p, t, area
        self.space, self.size, self.points = space, size, points
        self.viscosity, self.conductivity, self.fields, self.layers = viscosity, conductivity, fields, layers
        self.boundary, self.walls, self.liquid = boundary, walls, liquid
        self.matrix, self.section, self.push = matrix, section, push
        self.index, self.given, self.grounded = index, given, grounded


    def apply(self, full):
        """The form at ``full``, through the element currents."""
        return self.fields.apply(full[:self.size], full[self.size:], self.viscosity, self.conductivity, self.boundary)

    def factor(self):
        return ReducedFactor(self.matrix, self.apply, self.index)

    def flow_rate(self, full):
        return float(self.section@full[:self.size])

    def result(self, solution, gradient, mass_density):
        mesh, p, t, area, magnetic_flux_density = self.mesh, self.nodes, self.triangles, self.area, self.field
        space, size, points, fields, layers = self.space, self.size, self.points, self.fields, self.layers
        viscosity, conductivity, boundary = self.viscosity, self.conductivity, self.boundary
        walls, liquid, section = self.walls, self.liquid, self.section
        velocity, potential = solution[:size].copy(), solution[size:].copy()
        reaction = self.apply(solution)[size:]
        total_area = float(area.sum())
        wetted = area[liquid]
        liquid_area = float(wetted.sum())
        if not self.grounded:
            potential -= float(section@potential)/total_area

        current = fields.current(velocity, potential, conductivity)
        shear = fields.slope(velocity)
        heating = fields.weights*np.sum(current**2, axis=-1)/conductivity[:, None]
        joule, solid_joule = float(np.sum(heating[liquid])), float(np.sum(heating[~walls.liquid]))
        viscous = float(np.sum(fields.weights*np.sum(shear**2, axis=-1)*viscosity[:, None]))
        slope = potential[boundary.edges]
        sheet_current = -boundary.conductance*(slope[:, 1]-slope[:, 0])/boundary.length
        currents = {label: float(reaction[dofs].sum()) for label, dofs, _value in boundary.electrodes}
        supplied = sum(value*currents[label] for label, _dofs, value in boundary.electrodes if value is not None)

        weights, flux_density = fields.weights[liquid]/liquid_area, fields.flux_density[liquid]
        mean_field = np.einsum("tqa,tq->a", flux_density, weights)
        rms = float(np.sqrt(np.sum(np.sum(flux_density**2, axis=-1)*weights)))
        direction = np.hypot(*mean_field)
        extent = np.sqrt(liquid_area)/2
        if direction > 0:
            extent = np.ptp(_mirrored(p[np.unique(t[liquid])], points, boundary)@(mean_field/direction))/2
        mean_viscosity = float(viscosity[liquid]@wetted)/liquid_area
        mean_conductivity = float(conductivity[liquid]@wetted)/liquid_area
        flow = float(section@velocity)

        slopes = _p2.affine_geometry(mesh)[0]

        def current_at(bary):
            gradients = _p2.basis_gradients(slopes, bary)
            motional = fields.motional_at(np.einsum("qa,tad->tqd", bary, p[t]))
            return conductivity[:, None, None]*((velocity[space.cells]@_p2.basis(bary).T)[..., None]*motional
                                                - np.einsum("tqia,ti->tqa", gradients, potential[space.cells]))

        given_field = tuple(kept_field(magnetic_flux_density, sample_field, places) for places in (
            fields.points, np.einsum("qa,tad->tqd", heat_rule(mesh), p[t])))
        return MhdDuctResult(
            mesh, readonly_copy(space.edges), readonly_copy(velocity), readonly_copy(potential),
            readonly_copy(np.einsum("tqa,tq->ta", current, fields.weights)/area[:, None]), float(gradient), flow,
            flow/liquid_area, 4*liquid_area/float(walls.length.sum()), mean_viscosity, mass_density,
            readonly_copy(boundary.edges[:, :2]), tuple(boundary.tags[k] for k in boundary.tag),
            readonly_copy(sheet_current), MappingProxyType(currents), viscous, joule,
            fields.sheet_power(potential, boundary)+solid_joule, float(supplied),
            rms*float(extent)*np.sqrt(mean_conductivity/mean_viscosity),
            MappingProxyType(layers.hartmann), MappingProxyType(layers.side),
            _imbalance(space.cells, points, current_at),
            DuctHeat(boundary, walls.liquid, walls.edges, tuple(walls.labels), walls.length,
                     int(np.sum(boundary.no_slip & walls.liquid[boundary.owner])), readonly_copy(viscosity),
                     readonly_copy(conductivity), given_field))


def solve_mhd_duct(mesh, *, dynamic_viscosity, electrical_conductivity, magnetic_flux_density, pressure_gradient=None,
                   volumetric_flow_rate=None, mass_density=None, wall_sheet_conductance=None,
                   prescribed_electric_potential=None, floating_electrodes=(), velocity_symmetry=(),
                   solid_regions=()) -> MhdDuctResult:
    """Solve the fully developed flow and the electric potential on the section ``mesh`` (metres), in SI.

    dynamic_viscosity (Pa s), electrical_conductivity (S/m): positive scalars or exact region tables.
    magnetic_flux_density: (Bx, By) in T, or a callback(x, y) -> (..., 2); the field must lie in the section.
    pressure_gradient: -dp/dz in Pa/m, positive along +z; or volumetric_flow_rate in m^3/s. Give exactly one.
    mass_density: kg/m^3, only for the Reynolds number and the friction factor.
    wall_sheet_conductance: {edge tag: S}, wall conductivity times wall thickness of a thin conducting wall, which
        carries current along itself, also round a corner into the next thin wall; 0 insulates.
    prescribed_electric_potential: {edge tag: V} of perfectly conducting walls joined to a source.
    floating_electrodes: groups of edge tags, each group one perfect conductor with no net current.
    velocity_symmetry: edge tags of straight sides where the section is mirrored: the velocity has zero normal
        derivative there instead of no slip. The field must cross such a side at a right angle or lie along it. Where
        it crosses, no current does, and the side takes no potential. Where it lies along the side, the side has a
        uniform potential, 0 if not given; give it (or let it float) with other prescribed potentials, an electrode
        that touches it or other such sides.
    solid_regions: names of mesh regions that are solid walls resolved in the mesh, with their own
        electrical_conductivity and no velocity; the liquid does not slip on them. A dynamic_viscosity table may
        leave them out, and a value there is not used. The conditions on their
        exterior edges are those of the walls' outside.

    Every other exterior edge is an insulating no-slip wall. Raises TypeError for text and for JAX or PyTorch values,
    ValueError for other bad input, and warns with ``MhdLayerWarning`` when a boundary layer has too few cells.
    """
    for name, value in (("pressure_gradient", pressure_gradient), ("volumetric_flow_rate", volumetric_flow_rate),
                        ("mass_density", mass_density)):
        refuse_text(name, value)
        refuse_live(value, name)
    if (pressure_gradient is None) == (volumetric_flow_rate is None):
        raise ValueError("give exactly one of pressure_gradient and volumetric_flow_rate")
    name, drive = (("pressure_gradient", pressure_gradient) if volumetric_flow_rate is None else
                   ("volumetric_flow_rate", volumetric_flow_rate))
    drive = finite_scalar(drive, name)
    if mass_density is not None:
        mass_density = positive_real(mass_density, "mass_density")
    duct = DuctFlow(mesh, dynamic_viscosity, electrical_conductivity, magnetic_flux_density, wall_sheet_conductance,
                    prescribed_electric_potential, floating_electrodes, velocity_symmetry, solid_regions, stacklevel=3)
    factor = duct.factor()
    driven, held = factor.solve(duct.push), factor.solve(-duct.apply(duct.given))
    held = held+duct.given
    flow_per_gradient, held_flow = duct.flow_rate(driven), duct.flow_rate(held)
    gradient = drive if volumetric_flow_rate is None else (drive-held_flow)/flow_per_gradient
    return duct.result(gradient*driven+held, gradient, mass_density)
