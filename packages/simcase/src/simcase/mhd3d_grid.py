# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The grid of a ``flow.mhd3d`` duct, its field, and the developed flow of a section (``simcase.mhd3d``).

A box-shaped duct along ``flow`` (0, 1 or 2) with ``low`` and ``high`` corners in metres. ``middle`` is that of the full
duct across the flow: a symmetry side, or the middle of the box. The magnetic layers are thin and long, so the cells
are flat boxes, each cut into six tetrahedra, and not the cells of near-equal sides that the 3D meshers make.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

#: the six sides of a box, (lower, upper) along x, y and z, as the extrude route of the 3D documents names them
SIDES = (("left", "right"), ("bottom", "top"), ("z0", "z1"))
#: growth from cell to cell away from a wall, and away from the end of a magnet along the flow
GROWTH, GROWTH_ALONG = 1.4, 1.1
#: the first cell of a side layer over its thickness
SIDE_FRACTION = 0.5
#: the cell at a magnet's end over H, and over the length of the transition of the field
END_CELL, END_CELL_FRINGE = 0.22, 0.1
#: cells across from a wall to the middle at least, and along a duct in a uniform field between the inner planes
LEAST_CELLS, UNIFORM_CELLS = 4, 6
#: how often the lines of a section are halved for its developed flow
HALVINGS = 2
#: cuts of the integral of the developed gradient, in transition lengths from the center of a magnet's end
PARTS = (-6, -2, 0, 2, 6)
#: decay length of the currents along the duct over the larger half width, and of the flow's own profile over Re D;
#: from ducts of 1:1 to 5:1 at Hartmann numbers 10 and 30 (docs/packages/simcase/mhd3d.md)
DECAY_CURRENTS, DECAY_INERTIA = 0.75, 0.0178


@dataclass(frozen=True)
class Duct:
    """The box, its symmetry sides and its field. ``field`` is a constant (3,) T or a ``MagnetEnd``."""

    flow: int
    low: np.ndarray
    high: np.ndarray
    symmetry: tuple                 # names of sides
    field: object

    @property
    def across(self):
        return [a for a in range(3) if a != self.flow]

    def middle(self, axis):
        lower, upper = (side in self.symmetry for side in SIDES[axis])
        return float(self.low[axis] if lower else self.high[axis] if upper else (self.low[axis]+self.high[axis])/2)

    def half(self, axis):
        """Half the full duct's extent across the flow."""
        return float(max(self.high[axis]-self.middle(axis), self.middle(axis)-self.low[axis]))

    def field_at(self, points):
        """(n, 3) T at (n, 3) points."""
        if isinstance(self.field, MagnetEnd):
            return self.field(points, self)
        return np.tile(np.asarray(self.field, dtype=float), (len(points), 1))

    def on_axis(self, place):
        """(3,) T on the axis of the full duct at ``place`` along the flow."""
        point = np.array([[self.middle(a) for a in range(3)]])
        point[0, self.flow] = place
        return self.field_at(point)[0]

    def along_field(self):
        """The axis across the flow that the field follows most: H is half the duct's extent along it."""
        if isinstance(self.field, MagnetEnd):
            return self.field.axis
        return max(self.across, key=lambda a: abs(self.field[a]))

    def largest_field(self):
        if not isinstance(self.field, MagnetEnd):
            return float(np.linalg.norm(self.field))
        s = np.linspace(self.low[self.flow], self.high[self.flow], 801)
        points = np.zeros((2*len(s), 3))
        points[:, self.flow] = np.tile(s, 2)
        for a in self.across:
            points[:, a] = self.middle(a)
        points[len(s):, self.field.axis] += self.half(self.field.axis)
        return float(np.linalg.norm(self.field_at(points), axis=1).max())


@dataclass(frozen=True)
class MagnetEnd:
    """B along ``axis`` changing from ``upstream`` to ``downstream`` T at ``center`` over the length ``transition``.

    With s along the flow from the center and t along ``axis`` from the duct's middle, B_t + i B_s = b(s + i t) with
    b(s) = (d + u)/2 + (d - u)/2 tanh(s/transition): free of divergence and curl. One component B_t(s) alone is not.
    """

    axis: int
    upstream: float
    downstream: float
    transition: float
    center: float

    def profile(self, z):
        return (self.downstream+self.upstream)/2+(self.downstream-self.upstream)/2*np.tanh(z/self.transition)

    def __call__(self, points, duct):
        s, t = points[:, duct.flow]-self.center, points[:, self.axis]-duct.middle(self.axis)
        value = self.profile(s+1j*t)
        out = np.zeros((len(points), 3))
        out[:, self.axis], out[:, duct.flow] = value.real, value.imag
        return out


def _from_wall(first, half):
    """The fewest cells from a wall to the middle that grow by GROWTH and start with at most ``first``."""
    cells = LEAST_CELLS
    while half*(GROWTH-1)/(GROWTH**cells-1) > first*(1+1e-12):
        cells += 1
    return cells


def _fractions(cells, ratio):
    """Growing cells of a unit length, the smallest first: (cells + 1,) places from 0 to 1."""
    out = np.concatenate([[0.0], np.cumsum(ratio**np.arange(cells))])
    return out/out[-1]


def section_cells(duct, viscosity, conductivity, refinement=1.0):
    """{axis across the flow: cells from each wall to the middle}."""
    delta = np.sqrt(viscosity/conductivity)/duct.largest_field()                          # H/Ha
    main, out = duct.along_field(), {}
    oblique = not isinstance(duct.field, MagnetEnd) and all(duct.field[a] != 0 for a in duct.across)
    for a in duct.across:
        first = delta if a == main or oblique else SIDE_FRACTION*np.sqrt(duct.half(main)*delta)
        least = _from_wall(first, duct.half(a))
        out[a] = (least, int(np.ceil(least*refinement-1e-9)))
    return out


def _across(duct, axis, cells):
    least, count = cells
    fractions = _fractions(count, GROWTH**(least/count))
    middle, half = duct.middle(axis), duct.half(axis)
    lower, upper = middle-half+half*fractions, middle+half-half*fractions[::-1]
    lower[-1] = upper[0] = middle
    sides = [side in duct.symmetry for side in SIDES[axis]]
    line = upper if sides[0] else lower if sides[1] else np.concatenate([lower, upper[1:]])
    line[0], line[-1] = duct.low[axis], duct.high[axis]
    return line


def inner_planes(duct):
    """The places one H inside each end, between which the pressure drop is given."""
    h = duct.half(duct.along_field())
    return float(duct.low[duct.flow]+h), float(duct.high[duct.flow]-h)


def _along(duct, refinement):
    f, h = duct.flow, duct.half(duct.along_field())
    low, high, (first, last) = duct.low[f], duct.high[f], inner_planes(duct)
    if not isinstance(duct.field, MagnetEnd):
        ends = int(np.ceil(refinement-1e-9))
        inner = int(np.ceil(UNIFORM_CELLS*refinement-1e-9))
        return np.concatenate([np.linspace(low, first, ends+1), np.linspace(first, last, inner+1)[1:],
                               np.linspace(last, high, ends+1)[1:]])
    cell, growth = min(END_CELL*h, END_CELL_FRINGE*duct.field.transition)/refinement, GROWTH_ALONG**(1/refinement)

    def outward(length):
        count = 1
        while cell*(growth**count-1)/(growth-1) < length*(1-1e-12):
            count += 1
        fractions = _fractions(count, growth)
        size = length*(fractions[-1]-fractions[-2])
        rest = max(1, int(np.ceil(h/size-1e-9)))
        return np.concatenate([length*fractions, length+h*np.arange(1, rest+1)/rest])
    center = duct.field.center
    line = np.concatenate([(center-outward(center-first))[:0:-1], center+outward(last-center)])
    line[0], line[-1] = low, high
    line[np.argmin(abs(line-first))], line[np.argmin(abs(line-last))] = first, last
    return line


def lines(duct, viscosity, conductivity, refinement=1.0):
    """The three lists of grid lines, x, y and z, in metres."""
    cells = section_cells(duct, viscosity, conductivity, refinement)
    return [_along(duct, refinement) if a == duct.flow else _across(duct, a, cells[a]) for a in range(3)]


def unknown_count(grid):
    """The unknowns of ``galerkin.mhd3d`` on the grid before the tetrahedra in the corners are split."""
    n = [len(line)-1 for line in grid]
    boxes, sides = np.prod(n), 4*(n[0]*n[1]+n[1]*n[2]+n[0]*n[2])
    return int(3*np.prod([2*k+1 for k in n])+np.prod([k+1 for k in n])+3*(24*boxes+sides)//2)


def box(grid, region):
    """The Mesh3D of the grid with one region, its faces tagged with the names of ``SIDES``."""
    from galerkin.mesh3d import Mesh3D, box_mesh
    n = [len(line)-1 for line in grid]
    plain = box_mesh(*map(float, n), *n)
    index = np.round(plain.nodes).astype(int)
    nodes = np.column_stack([line[index[:, a]] for a, line in enumerate(grid)])
    names = dict(zip(("x0", "x1", "y0", "y1", "z0", "z1"), sum(SIDES, ()), strict=True))
    return Mesh3D(nodes, plain.tets, regions=np.zeros(len(plain.tets), dtype=int), region_names=[region],
                  tagged_faces={names[tag]: faces for tag, faces in plain.tagged_faces.items()})


class Section:
    """The developed flow of the duct's section, from ``galerkin.mhd_duct`` on the halved lines of the grid.

    The corners and the edge midpoints of the duct's own end faces are vertices of this mesh, so the end velocity is
    read and not interpolated.
    """

    def __init__(self, duct, grid, viscosity, conductivity, electric, flow_rate):
        from galerkin.mesh import Mesh
        self.duct, self.flow_rate = duct, flow_rate
        # (first, second, flow) is right handed: the duct solver's liquid flows along first x second
        self.axes = [(duct.flow+1) % 3, (duct.flow+2) % 3]
        self.lines = []
        for a in self.axes:
            line = np.asarray(grid[a])
            for _ in range(HALVINGS):
                line = np.insert(line, np.arange(1, len(line)), (line[1:]+line[:-1])/2)
            self.lines.append(line)
        x, y = self.lines
        index = np.arange(len(x)*len(y)).reshape(len(y), len(x))
        a, b, c, d = (q.ravel() for q in (index[:-1, :-1], index[:-1, 1:], index[1:, 1:], index[1:, :-1]))
        triangles = np.concatenate([np.column_stack([a, b, c]), np.column_stack([a, c, d])])
        borders = [index[:, 0], index[:, -1], index[0], index[-1]]
        names = [*SIDES[self.axes[0]], *SIDES[self.axes[1]]]
        self.mesh = Mesh(np.column_stack([np.tile(x, len(y)), np.repeat(y, len(x))]), triangles,
                         dict(zip(names, borders, strict=True)),
                         {tag: np.column_stack([s[:-1], s[1:]]) for tag, s in zip(names, borders, strict=True)})
        self.arguments = dict(dynamic_viscosity=viscosity, electrical_conductivity=conductivity,
                              volumetric_flow_rate=flow_rate, velocity_symmetry=tuple(duct.symmetry), **electric)

    def solve(self, place):
        """The engine's result in the field on the axis at ``place`` along the flow, taken uniform over the section."""
        import warnings

        from galerkin.mhd_duct import MhdLayerWarning, solve_mhd_duct
        b = self.duct.on_axis(place)
        with warnings.catch_warnings():                    # the 3D grid's own warning speaks of the layers
            warnings.simplefilter("ignore", MhdLayerWarning)
            return solve_mhd_duct(self.mesh, magnetic_flux_density=(b[self.axes[0]], b[self.axes[1]]),
                                  **self.arguments)

    def velocity(self, solved, factor=1.0):
        """A callback of (n, 3) points: ``factor`` times the axial velocity, at the points of the end faces."""
        values = np.asarray(solved.axial_velocity)[:self.mesh.num_nodes]*factor

        def profile(points):
            places = [np.argmin(abs(line[None, :]-points[:, a][:, None]), axis=1)
                      for line, a in zip(self.lines, self.axes, strict=True)]
            out = np.zeros((len(points), 3))
            out[:, self.duct.flow] = values[places[1]*len(self.lines[0])+places[0]]
            return out
        return profile

    def gradient_between(self, start, stop, points=10):
        """Integral of -dp/ds of the developed flow in the local field on the axis from ``start`` to ``stop``, in Pa.

        By ``points`` Gauss points in each of the PARTS of a magnet's end between them and two in the rest, where the
        field has reached its limit. Points spread over the whole length miss the end in a long duct.
        """
        if not isinstance(self.duct.field, MagnetEnd):
            return (stop-start)*self.solve((start+stop)/2).pressure_gradient
        end = self.duct.field
        cuts = [start, *(s for s in (end.center+k*end.transition for k in PARTS) if start < s < stop), stop]
        total = 0.0
        for a, b in zip(cuts[:-1], cuts[1:], strict=True):
            far = abs((a+b)/2-end.center) > PARTS[-1]*end.transition
            t, w = np.polynomial.legendre.leggauss(2 if far else points)
            total += (b-a)/2*sum(wi*self.solve((a+b)/2+(b-a)/2*ti).pressure_gradient
                                 for wi, ti in zip(w, t, strict=True))
        return float(total)


def face_flow(quadratic, tag, profile, axis):
    """The flow through a face tag of the velocity that takes ``profile`` at the points of its quadratic faces."""
    faces = np.asarray(quadratic.tagged_faces[tag])
    corner = quadratic.nodes[faces[:, :3]]
    area = np.linalg.norm(np.cross(corner[:, 1]-corner[:, 0], corner[:, 2]-corner[:, 0]), axis=1)/2
    middle = profile(quadratic.nodes[faces[:, 3:]].reshape(-1, 3))[:, axis].reshape(-1, 3)
    return float(area@middle.mean(axis=1))


def mean_pressure(mesh, pressure, axis, place):
    """The mean of the vertex pressures over the mesh plane at ``place`` along ``axis``."""
    tets = np.asarray(mesh.tets)
    triangles = np.sort(np.concatenate([np.delete(tets, k, axis=1) for k in range(4)]), axis=1)
    triangles = np.unique(triangles[np.all(mesh.nodes[triangles][:, :, axis] == place, axis=1)], axis=0)
    corner = mesh.nodes[triangles]
    area = np.linalg.norm(np.cross(corner[:, 1]-corner[:, 0], corner[:, 2]-corner[:, 0]), axis=1)
    return float(area@np.asarray(pressure)[triangles].mean(axis=1)/area.sum())


def decay_lengths(duct, viscosity, conductivity, density, flow_rate, mean_velocity):
    """How far the flow at the inner planes needs to become the developed one, in m: (at the lower, at the upper end).

    The currents along the duct decay over DECAY_CURRENTS times the larger half width. With inertia the flow behind the
    magnet also has to form its own profile, over DECAY_INERTIA Re D, which the braking in the field shortens.
    """
    h, halves = duct.half(duct.along_field()), [duct.half(a) for a in duct.across]
    out = [DECAY_CURRENTS*max(halves)]*2
    if density:
        diameter, speed = 4*halves[0]*halves[1]/sum(halves), abs(mean_velocity)
        end = 1 if flow_rate > 0 else 0
        hartmann = np.linalg.norm(duct.on_axis(inner_planes(duct)[end]))*h*np.sqrt(conductivity/viscosity)
        own = 1/(viscosity/(DECAY_INERTIA*density*speed*diameter**2)+hartmann*viscosity/(density*speed*h**2))
        out[end] = max(out[end], own)
    return tuple(map(float, out))


def excess_gradients(duct, mesh, pressure, section):
    """The pressure gradient over the first cell inside each inner plane minus the developed one there, in Pa/m."""
    places, out = np.unique(mesh.nodes[:, duct.flow]), []
    planes = [v for v in places if np.count_nonzero(mesh.nodes[:, duct.flow] == v) > 8]      # not a split cell's centre
    for place, step in zip(inner_planes(duct), (1, -1), strict=True):
        k = int(np.argmin(abs(np.array(planes)-place)))
        start, stop = sorted((planes[k], planes[k+step]))
        drop = mean_pressure(mesh, pressure, duct.flow, start)-mean_pressure(mesh, pressure, duct.flow, stop)
        out.append(float((drop-section.gradient_between(start, stop, 2))/(stop-start)))
    return tuple(out)
