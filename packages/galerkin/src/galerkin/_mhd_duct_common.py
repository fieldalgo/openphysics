# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Boundary data and element integrals of fully developed inductionless MHD duct flow (package-private).

Unknowns: the axial velocity w and the potential phi, both P2. With b = e_z x B the current density is
sigma (w b - grad phi) and the axial Lorentz force -b . J, so both blocks come from one symmetric form.
"""
from collections.abc import Mapping
from dataclasses import dataclass, replace
import warnings

import numpy as np
from scipy.sparse import coo_array

from . import _p2_geometry as _p2
from ._mhd_layers import THROUGH, count_layers
from ._public import refuse_text
from .core.checks import finite_scalar, real_array, refuse_live
from .core.quadrature import triangle_symmetric_rule

__all__ = ["DuctBoundary", "ElementFields", "LiquidWalls", "duct_boundary", "liquid_walls", "sample_field",
           "surface_matrix", "symmetry_potentials", "wall_layers"]

UNTAGGED = "(untagged)"
#: int N_i' N_j' over an edge of length 1, for start, end, midpoint
_EDGE_STIFFNESS = np.array([[7.0, 1.0, -8.0], [1.0, 7.0, -8.0], [-8.0, -8.0, 16.0]])/3


@dataclass(frozen=True)
class DuctBoundary:
    """The exterior edges and their conditions.

    ``edges`` (E, 3) start, end and midpoint unknowns, counterclockwise; ``tag`` (E,) index into ``tags``;
    ``length`` (E,), ``normal`` (E, 2) outward, ``owner`` (E,) the triangle on the edge;
    ``no_slip`` (E,) bool; ``conductance`` (E,) S of the thin wall, 0 elsewhere; ``electrodes`` is a list of
    (label, unknowns, potential), the potential None for a floating group. Tags may share edges: ``tag`` gives each edge
    to one of them, the one with a condition first, and ``members`` {tag: rows} has all the edges of every tag that
    holds exterior edges only.
    """

    edges: np.ndarray
    tags: tuple
    tag: np.ndarray
    length: np.ndarray
    normal: np.ndarray
    owner: np.ndarray
    no_slip: np.ndarray
    conductance: np.ndarray
    electrodes: list
    members: dict

    def of(self, tag):
        return np.flatnonzero(self.tag == self.tags.index(tag))


def _table(value, name):
    if value is None:
        return {}
    refuse_text(name, value)
    if not isinstance(value, Mapping):
        raise ValueError(f"{name} must map boundary edge tags to values")
    out = {}
    for tag, item in value.items():
        refuse_live(item, name)
        out[tag] = finite_scalar(item, f"{name}[{tag!r}]")
    return out


def _tags(value, name, what="boundary edge tags"):
    if isinstance(value, str) or not isinstance(value, (list, tuple)) or not all(isinstance(t, str) for t in value):
        raise ValueError(f"{name} must be a tuple of {what}")
    return tuple(value)


def duct_boundary(mesh, space, points, conductance, potential, floating, symmetry):
    """Resolve the tagged conditions; an exterior edge without one is a no-slip insulating wall."""
    walls = _table(conductance, "wall_sheet_conductance")
    for tag, value in walls.items():
        if value < 0:
            raise ValueError(f"wall_sheet_conductance[{tag!r}] must be >= 0")
    fixed = _table(potential, "prescribed_electric_potential")
    if isinstance(floating, str) or not isinstance(floating, (list, tuple)):
        raise ValueError("floating_electrodes must be a tuple of tuples of boundary edge tags")
    groups = [_tags(group, "each group of floating_electrodes") for group in floating]
    if any(not group for group in groups):
        raise ValueError("a group of floating_electrodes is empty")
    symmetry = _tags(symmetry, "velocity_symmetry")

    cells, n = space.cells, space.nodes
    middle = cells[:, 3:].ravel()
    exterior = np.flatnonzero(np.bincount(middle-n, minlength=space.size-n)[middle-n] == 1)
    triangle, local = np.divmod(exterior, 3)
    edges = np.column_stack([cells[triangle, local], cells[triangle, (local+1) % 3], middle[exterior]])
    row = np.full(space.size, -1)
    row[edges[:, 2]] = np.arange(len(edges))

    names, owner, members = [], np.full(len(edges), -1), {}

    def rows(tag, name):
        if tag not in mesh.boundary_edges:
            raise ValueError(f"{name}: unknown boundary edge tag {tag!r}")
        pairs = np.asarray(mesh.boundary_edges[tag]).reshape(-1, 2)
        dofs = [space.edge_dof.get((int(min(a, b)), int(max(a, b))), -1) for a, b in pairs]
        found = np.array([row[d] if d >= 0 else -1 for d in dofs], dtype=int)
        if not len(found) or np.any(found < 0):
            raise ValueError(f"{name}: the tag {tag!r} must hold exterior edges only, at least one")
        return np.unique(found)

    electrical = {}
    for name, listed in (("wall_sheet_conductance", walls), ("prescribed_electric_potential", fixed),
                         ("floating_electrodes", [t for g in groups for t in g])):
        for tag in listed:
            if tag in electrical:
                raise ValueError(f"the tag {tag!r} has two electrical conditions: {electrical[tag]} and {name}")
            electrical[tag] = name
    for tag in [*electrical, *(t for t in symmetry if t not in electrical),
                *(t for t in mesh.boundary_edges if t not in electrical and t not in symmetry)]:
        conditioned = tag in electrical or tag in symmetry
        try:
            found = rows(tag, electrical.get(tag, "velocity_symmetry"))
        except ValueError:
            if conditioned:
                raise
            continue                            # an interior or empty tag without a condition here
        members[tag] = found
        taken = found[owner[found] >= 0]
        if len(taken) and conditioned:
            raise ValueError(f"the tags {names[owner[taken[0]]]!r} and {tag!r} share an edge")
        names.append(tag)
        owner[found[owner[found] < 0]] = len(names)-1
    if np.any(owner < 0):
        names.append(UNTAGGED)
        owner[owner < 0] = len(names)-1

    vector = points[edges[:, 1]]-points[edges[:, 0]]
    length = np.hypot(*vector.T)
    normal = np.column_stack([vector[:, 1], -vector[:, 0]])/length[:, None]
    sheet = np.zeros(len(edges))
    for tag, value in walls.items():
        sheet[owner == names.index(tag)] = value
    slip = np.isin(owner, [names.index(t) for t in symmetry])

    electrodes, held = [], {}
    for tags, value in [((t,), v) for t, v in fixed.items()]+[(g, None) for g in groups]:
        dofs = np.unique(edges[np.isin(owner, [names.index(t) for t in tags])])
        clash = [held[d] for d in dofs.tolist() if d in held]
        if any(value is None or other is None or other != value for other in clash):
            raise ValueError(f"the electrode {tags!r} touches another electrode at a different or floating potential")
        held.update(dict.fromkeys(dofs.tolist(), value))
        electrodes.append((tags if value is None else tags[0], dofs, value))
    return DuctBoundary(edges, tuple(names), owner, length, normal, triangle, ~slip, sheet, electrodes, members)


def symmetry_potentials(boundary, points, field):
    """The boundary with the electric condition that the field gives its symmetry sides; a contradiction is refused.

    On a line of symmetry the field is normal to it, and then no current crosses it, or lies along it, and then its
    potential is uniform.
    """
    name = "velocity_symmetry"
    sides = np.flatnonzero(~boundary.no_slip)
    if not len(sides) or np.all(~boundary.no_slip):                     # without any wall the solver refuses later
        return boundary
    labels = np.array(boundary.tags, dtype=object)[boundary.tag]
    if np.any(boundary.conductance[sides] > 0):
        tag = labels[sides[np.argmax(boundary.conductance[sides] > 0)]]
        raise ValueError(f"wall_sheet_conductance is given on the {name} side {tag!r}, which is no wall")
    size = np.ptp(points, axis=0).max()
    normal = boundary.normal[sides]
    offset = np.sum(normal*(points[boundary.edges[sides, 2]]-points[0]), axis=1)/size
    _, line = np.unique(np.round(np.column_stack([normal, offset]), 6), axis=0, return_inverse=True)
    along = []
    for k in range(line.max()+1):
        rows = sides[line.ravel() == k]
        tag, n, dofs = labels[rows[0]], boundary.normal[rows[0]], np.unique(boundary.edges[rows])
        b = sample_field(field, points[dofs])
        through, tangential = np.abs(b@n).max(), np.abs(b@[-n[1], n[0]]).max()
        largest = max(through, tangential)
        if min(through, tangential) > THROUGH*largest:
            raise ValueError(f"magnetic_flux_density has a part through and a part along the {name} side {tag!r}, up "
                             f"to {through:.3g} and {tangential:.3g} T: the flow is not symmetric. A symmetry side is "
                             "straight, and the field is normal to it or lies along it")
        on = [(e, np.isin(boundary.edges[rows], e[1]).all(axis=1)) for e in boundary.electrodes]
        partly = [e for e, held in on if held.any()]
        uniform = (np.any([held for _, held in on], axis=0).all() if on else False) and (
            len(partly) == 1 or None not in {e[2] for e in partly} and len({e[2] for e in partly}) == 1)
        if largest == 0:
            if np.any(sample_field(field, points) != 0):
                warnings.warn(f"the field is zero on the {name} side {tag!r}, which leaves open whether current "
                              f"crosses it: it is {'an electrode, as given' if partly else 'insulated'}", stacklevel=3)
        elif through > tangential and partly:
            raise ValueError(f"{partly[0][0]!r} is an electrode on the {name} side {tag!r}, which the field crosses: "
                             "by symmetry no current does, leave out its potential")
        elif tangential > through and partly and not uniform:
            raise ValueError(f"the {name} side {tag!r} lies along the field: by symmetry all of it has one uniform "
                             "potential")
        elif tangential > through and not partly:
            along.append((tag, dofs))
    if not along:
        return boundary
    touching = any(np.any(np.isin(e[1], along[0][1])) for e in boundary.electrodes)
    if len(along) > 1 or touching or any(value is not None for *_, value in boundary.electrodes):
        raise ValueError(f"the {name} side {along[0][0]!r} lies along the field and has a uniform potential, which "
                         "symmetry does not give where other potentials are prescribed, an electrode touches it or "
                         "other such sides exist: add it to prescribed_electric_potential or floating_electrodes")
    return replace(boundary, electrodes=[*boundary.electrodes, (*along[0], 0.0)])


def surface_matrix(boundary, size):
    """int S d_s phi d_s psi over the thin walls: the wall carries its current along itself."""
    rows = np.flatnonzero(boundary.conductance > 0)
    e = boundary.edges[rows]
    values = (boundary.conductance[rows]/boundary.length[rows])[:, None, None]*_EDGE_STIFFNESS
    return coo_array((values.ravel(), (np.repeat(e, 3, axis=1).ravel(), np.tile(e, (1, 3)).ravel())),
                     shape=(size, size)).tocsr()


def sample_field(value, points):
    """(..., 2) T at (..., 2) points from a constant (Bx, By) or a callback(x, y) -> (..., 2)."""
    refuse_text("magnetic_flux_density", value)
    raw = value(points[..., 0], points[..., 1]) if callable(value) else value
    out = real_array(raw, "magnetic_flux_density")
    if out.shape[-1:] != (2,) or (callable(value) and out.shape != points.shape) or (
            not callable(value) and out.shape != (2,)):
        raise ValueError("magnetic_flux_density must be (Bx, By) in the section, or a callback(x, y) -> (..., 2)")
    return np.broadcast_to(out, points.shape)


class ElementFields:
    """Basis, gradients and weights at the quadrature points of every triangle, and the two places of b = e_z x B.

    ``emf`` is the b of Ohm's law, J = sigma (w b - grad phi), and ``arm`` the b of the axial force -b . J: the same
    array, which makes the form symmetric.
    """

    def __init__(self, mesh, space, area, field):
        grad, _area, *_rest = _p2.affine_geometry(mesh)
        bary, weights = triangle_symmetric_rule(6)
        self.cells = space.cells
        self.size = space.size
        self.basis = _p2.basis(bary)
        self.gradient = _p2.basis_gradients(grad, bary)
        self.weights = area[:, None]*weights
        self.points = np.einsum("qa,tad->tqd", bary, np.asarray(mesh.nodes)[np.asarray(mesh.triangles)])
        self.flux_density = sample_field(field, self.points)
        self._field = field
        self.emf = self.arm = self.motional_at(self.points)

    def motional_at(self, points):
        """b = e_z x B at (..., 2) points."""
        value = sample_field(self._field, points)
        return np.stack([-value[..., 1], value[..., 0]], axis=-1)

    def matrix(self, element):
        c = self.cells
        return coo_array((element.ravel(), (np.repeat(c, 6, axis=1).ravel(), np.tile(c, (1, 6)).ravel())),
                         shape=(self.size, self.size)).tocsr()

    def blocks(self, viscosity, conductivity):
        """The velocity, velocity-potential, potential-velocity and potential blocks of the form."""
        g, n = self.gradient, self.basis
        stiffness = np.einsum("tqia,tqja,tq->tij", g, g, self.weights, optimize=True)
        drag = np.einsum("qi,qj,tq->tij", n, n, self.weights*np.sum(self.emf*self.arm, axis=-1), optimize=True)
        force, supply = (-np.einsum("qi,tqja,tqa,tq->tij", n, g, b, self.weights, optimize=True)
                         for b in (self.arm, self.emf))
        mu, sigma = viscosity[:, None, None], conductivity[:, None, None]
        return (self.matrix(mu*stiffness+sigma*drag), self.matrix(sigma*force), self.matrix(sigma*supply).T,
                self.matrix(sigma*stiffness))

    def load(self):
        """int N_i over the section."""
        return np.bincount(self.cells.ravel(), np.einsum("qi,tq->ti", self.basis, self.weights).ravel(), self.size)

    def slope(self, values):
        """(T, Q, 2) gradients, from differences: the potential is large where its slope is balanced by w b."""
        local = values[self.cells]
        return np.einsum("tqia,ti->tqa", self.gradient, local-local[:, :1])

    def current(self, velocity, potential, conductivity):
        """(T, Q, 2) current density at the quadrature points."""
        w = velocity[self.cells]@self.basis.T
        return conductivity[:, None, None]*(w[..., None]*self.emf-self.slope(potential))

    def apply(self, velocity, potential, viscosity, conductivity, boundary):
        """The symmetric form at a solution, through the element currents.

        The assembled matrix would lose the small current to rounding: in a core at Hartmann number Ha it is 1/Ha
        of the two terms it is the difference of, and flat cells make their products large.
        """
        weight = self.weights
        current = self.current(velocity, potential, conductivity)
        shear = self.slope(velocity)*viscosity[:, None, None]
        axial = (np.einsum("tqia,tqa,tq->ti", self.gradient, shear, weight, optimize=True)
                 + np.einsum("qi,tqa,tqa,tq->ti", self.basis, current, self.arm, weight, optimize=True))
        charge = -np.einsum("tqia,tqa,tq->ti", self.gradient, current, weight, optimize=True)
        cells = self.cells.ravel()
        ends = potential[boundary.edges]
        sheet = (boundary.conductance/boundary.length)[:, None]*((ends-ends[:, :1])@_EDGE_STIFFNESS)
        return np.concatenate([
            np.bincount(cells, axial.ravel(), self.size),
            (np.bincount(cells, charge.ravel(), self.size)
             + np.bincount(boundary.edges.ravel(), sheet.ravel(), self.size))])

    def sheet_power(self, potential, boundary):
        """Joule power of the thin walls."""
        ends = potential[boundary.edges]
        ends = ends-ends[:, :1]
        return float(np.sum(boundary.conductance/boundary.length*np.sum((ends@_EDGE_STIFFNESS)*ends, axis=1)))


@dataclass(frozen=True)
class LiquidWalls:
    """The edges where the liquid touches a wall, exterior or solid, seen from the liquid.

    ``liquid`` (T,) bool; ``edges`` (W, 3) unknowns; ``labels`` (W,) the exterior tag or "interface with <region>";
    ``normal`` (W, 2) out of the liquid; ``length`` (W,); ``owner`` (W,) the liquid triangle; ``still`` the
    unknowns of the velocity that are zero.
    """

    liquid: np.ndarray
    edges: np.ndarray
    labels: list
    normal: np.ndarray
    length: np.ndarray
    owner: np.ndarray
    still: np.ndarray


def _solid_triangles(mesh, solid_regions):
    names = _tags(solid_regions, "solid_regions", "mesh region names")
    if not names:
        return np.zeros(len(mesh.triangles), dtype=bool)
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("solid_regions needs a mesh with named regions")
    unknown = [name for name in names if name not in mesh.region_names]
    if unknown:
        raise ValueError(f"solid_regions: {unknown[0]!r} is not one of the mesh's regions {list(mesh.region_names)}")
    return np.isin(mesh.regions, [k for k, name in enumerate(mesh.region_names) if name in names])


def liquid_walls(mesh, space, points, boundary, solid_regions):
    """Where the velocity is zero: exterior walls of the liquid and its interfaces with the solid regions."""
    solid = _solid_triangles(mesh, solid_regions)
    if np.all(solid):
        raise ValueError("solid_regions covers the whole section: there is no liquid")
    wet = np.flatnonzero(boundary.no_slip & ~solid[boundary.owner])
    edges, normal = boundary.edges[wet], boundary.normal[wet]
    length, owner = boundary.length[wet], boundary.owner[wet]
    labels = [boundary.tags[k] for k in boundary.tag[wet]]
    still = [edges.ravel()]
    if np.any(solid):
        cells = space.cells
        beside = np.full(space.size, -1)
        beside[cells[solid, 3:]] = np.flatnonzero(solid)[:, None]
        triangle, local = np.nonzero(~solid[:, None] & (beside[cells[:, 3:]] >= 0))
        inner = np.column_stack([cells[triangle, local], cells[triangle, (local+1) % 3], cells[triangle, 3+local]])
        vector = points[inner[:, 1]]-points[inner[:, 0]]
        size = np.hypot(*vector.T)
        edges, owner = np.concatenate([edges, inner]), np.concatenate([owner, triangle])
        normal = np.concatenate([normal, np.column_stack([vector[:, 1], -vector[:, 0]])/size[:, None]])
        length = np.concatenate([length, size])
        labels += [f"interface with {mesh.region_names[mesh.regions[k]]}" for k in beside[inner[:, 2]]]
        still.append(cells[solid].ravel())
    if not len(edges):
        raise ValueError("velocity_symmetry covers the whole boundary: the flow has no wall")
    return LiquidWalls(~solid, edges, labels, normal, length, owner, np.concatenate(still))


def wall_layers(mesh, walls, points, field, viscosity, conductivity):
    """The ``LayerCells`` of the liquid's walls; ``viscosity`` and ``conductivity`` are per triangle.

    The layers and the extent along the field are those of the liquid: a line stops at a solid region.
    """
    triangles, nodes = np.asarray(mesh.triangles), np.asarray(mesh.nodes)
    corners, owner = walls.edges[:, :2], walls.owner
    if not np.all(walls.liquid):
        kept, inverse = np.unique(triangles[walls.liquid], return_inverse=True)
        place = np.full(len(nodes), -1)
        place[kept] = np.arange(len(kept))
        order = np.cumsum(walls.liquid)-1
        nodes, triangles = nodes[kept], inverse.reshape(-1, 3)
        corners, owner = place[corners], order[owner]
        viscosity, conductivity = viscosity[walls.liquid], conductivity[walls.liquid]
    b = sample_field(field, points[walls.edges[:, 2]])
    return count_layers(nodes, triangles, walls.labels, corners, walls.normal, owner, b, viscosity[owner],
                        conductivity[owner])
