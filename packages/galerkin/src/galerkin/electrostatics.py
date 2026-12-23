# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D electrostatics with conductors as node sets and a Maxwell capacitance matrix.

Solves ``-div(eps0 eps_r grad V) = rho`` on conforming P1 triangles per metre of
depth (planar), or over the full revolution of an (r, z) mesh with
``coordinate_system="axisymmetric"`` (the 2 pi r measure of galerkin.core.measure);
see docs/packages/galerkin/electrostatics.md and
docs/packages/galerkin/electrostatics_axisymmetric.md for the SI contract.
Conductors are node sets held at a potential (zero-thickness traces are interior
node lines), the exterior boundary away from a conductor is
insulated (zero normal D) and conductor charges are read from the assembled
reactions, so the energy and charge forms of the capacitance agree to solver
precision and are checked against each other.

The public functions take keyword-only SI registry names (``relative_permittivity``,
``free_charge_density``, ``reference_electric_potential``); a str for a quantity
raises TypeError. Their complex values follow exp(-i omega t): a lossy dielectric
is ``eps' (1 + i tan d)`` with ``Im >= 0``, accepted on the NumPy path only, and the
complex capacitance has a positive semidefinite loss matrix ``Im C``. The solve
itself computes in exp(+i omega t), its convention before the galerkin step: the
permittivity is converted once on entry (``galerkin._conventions.to_kernel``) and
every complex output once on exit (``to_public``), so the solve computes with the
doubles it computed with before. The relative permittivity (scalar or region
table), conductor potentials, reference potentials and the free charge density
may be JAX or PyTorch values; the results are then in that library and carry
derivatives.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
from typing import Any, NamedTuple

import numpy as np
from scipy.constants import epsilon_0

from .materials import element_values, region_index, region_property
from .mesh import Mesh
from .coupling import Field
from .core import forms, kernels
from .core import solve as core_solve
from .core.backend import (Backend, backend_of, is_live, lift, live_namespace, namespace,
                           scatter_add, to_numpy)
from .core.checks import readonly_copy, real_value
from .core.measure import ScalarMeasure
from .core.sparse import CooMatrix
from .core.triangles import triangle_geometry
from . import _electrostatics_p2 as p2
from ._electrostatics_common import (ROUTE_TOLERANCE as _ROUTE_TOLERANCE, conductors as _conductors,
                                     edge_differences, flux, gauges as _gauges, is_index as _is_index,
                                     permittivity_scalar as _permittivity_scalar)
from ._conventions import to_kernel, to_public
from ._public import ResultSurface, refuse_text

__all__ = ["ElementPermittivity", "ElectrostaticsResult", "AxisymmetricElectrostaticsResult",
           "solve_electrostatics", "capacitance_matrix"]

_MESH_MISMATCH = "element permittivity mesh geometry, ordering or regions do not match"


@dataclass(frozen=True, init=False)
class ElementPermittivity:
    """Positive finite relative permittivity per element, bound to an exact mesh geometry and order.

    The values are held in an element ``galerkin.coupling.Field`` (unit ``"1"``);
    they are real, so a lossy dielectric is given as a scalar or region table.
    """
    _field: Field

    def __init__(self, mesh, values):
        field = Field(mesh, values, location="element", unit="1", name="element permittivity")
        if np.any(field.values <= 0):
            raise ValueError("element permittivity must be strictly positive")
        object.__setattr__(self, "_field", field)

    @property
    def values(self):
        return self._field.values

    def on_mesh(self, mesh):
        return self._field.on_mesh(mesh, message=_MESH_MISMATCH)


@dataclass(frozen=True)
class ElectrostaticsResult(ResultSurface):
    """A planar electrostatic result: nodal volts, element V/m and C/m^2; charges and
    energy per metre of depth.

    Fields: electric_potential (N,) V; electric_field (M,2) V/m and
    electric_flux_density (M,2) C/m^2 (D = eps0 eps_r E) per element;
    relative_permittivity (M,); stored_energy_per_depth, V^T K V / 2 in J/m (no
    conjugate); the nodal charges in C/m: applied_charge_per_depth (the free charge
    density's load int rho phi_i), reaction_charge_per_depth (the charge on conductor
    nodes only, never at reference-potential gauges) and residual_charge_per_depth
    (K V - f at every node); conductor_node_ids, {name: sorted node ids};
    charge_per_depth, {name: C/m}, the reaction summed per conductor ("ground"
    included when a ground was given); free_charge_per_depth, the sum of the applied
    charge in C/m. Arrays are independent read-only snapshots in the returned mesh's
    order (or JAX/PyTorch arrays carrying derivatives). With a complex permittivity
    the potential, fields, charges and energy are complex, in exp(-i omega t).
    ``.units`` maps every quantity field to its SI unit.
    """
    mesh: Mesh
    electric_potential: np.ndarray
    electric_field: np.ndarray
    electric_flux_density: np.ndarray
    relative_permittivity: np.ndarray
    stored_energy_per_depth: float
    applied_charge_per_depth: np.ndarray
    reaction_charge_per_depth: np.ndarray
    residual_charge_per_depth: np.ndarray
    conductor_node_ids: dict
    charge_per_depth: dict
    free_charge_per_depth: float

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "charges and energies"
    UNITS = MappingProxyType({
        "electric_potential": "V", "electric_field": "V/m", "electric_flux_density": "C/m^2",
        "relative_permittivity": "1", "stored_energy_per_depth": "J/m", "applied_charge_per_depth": "C/m",
        "reaction_charge_per_depth": "C/m", "residual_charge_per_depth": "C/m", "charge_per_depth": "C/m",
        "free_charge_per_depth": "C/m"})


@dataclass(frozen=True)
class AxisymmetricElectrostaticsResult(ResultSurface):
    """An axisymmetric electrostatic result on an (r, z) mesh: nodal volts, element V/m and
    C/m^2; charges in C and energy in J over the full revolution.

    The fields are those of ``ElectrostaticsResult`` without ``_per_depth``:
    electric_potential (N,) V; electric_field (M,2) and electric_flux_density (M,2),
    the (r, z) components; relative_permittivity (M,); stored_energy, V^T K V / 2 in J
    with the 2 pi r measure in K; applied_charge, reaction_charge and residual_charge
    (N,) in C; conductor_node_ids; charge, {name: C}; free_charge in C. Asking for a
    ``_per_depth`` name raises AttributeError that says why. ``.units`` maps every
    quantity field to its SI unit.
    """
    mesh: Mesh
    electric_potential: np.ndarray
    electric_field: np.ndarray
    electric_flux_density: np.ndarray
    relative_permittivity: np.ndarray
    stored_energy: float
    applied_charge: np.ndarray
    reaction_charge: np.ndarray
    residual_charge: np.ndarray
    conductor_node_ids: dict
    charge: dict
    free_charge: float

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "charges and energies"
    UNITS = MappingProxyType({
        "electric_potential": "V", "electric_field": "V/m", "electric_flux_density": "C/m^2",
        "relative_permittivity": "1", "stored_energy": "J", "applied_charge": "C", "reaction_charge": "C",
        "residual_charge": "C", "charge": "C", "free_charge": "C"})


def _result_class(coordinate_system):
    """The result class of a solve in ``coordinate_system`` (validated by ScalarMeasure)."""
    return AxisymmetricElectrostaticsResult if coordinate_system == "axisymmetric" else ElectrostaticsResult


class _Raw(NamedTuple):
    """The outputs of ``_solve`` in the kernel convention, before ``to_public`` and the snapshots."""
    mesh: Mesh
    potential: Any
    electric_field: Any
    flux_density: Any
    permittivity: Any
    energy: Any
    load: Any
    reaction: Any
    residual: Any
    conductor_nodes: dict
    charge: dict
    total: Any
    full_potential: Any = None          # every P2 dof (element_order=2); None for P1
    parts: Any = None                   # two arrays whose sum is the potential less its component's offset


def _snapshot(mesh):
    copy = Mesh(mesh.nodes.copy(), mesh.triangles.copy(),
                {k: v.copy() for k, v in mesh.boundary.items()},
                {k: v.copy() for k, v in mesh.boundary_edges.items()},
                None if mesh.regions is None else mesh.regions.copy(), mesh.region_names)
    for a in [copy.nodes, copy.triangles, copy.regions,
              *copy.boundary.values(), *copy.boundary_edges.values()]:
        if a is not None:
            a.flags.writeable = False
    return copy


def _frozen(value):
    """A read-only NumPy copy; a JAX or PyTorch result is returned as it is."""
    return value if is_live(value) else readonly_copy(value)


def _number(value):
    """A 0-d NumPy result as a Python float or complex; a live value as it is."""
    if is_live(value):
        return value
    value = np.asarray(value)
    return complex(value) if value.dtype.kind == "c" else float(value)


# -- permittivity ---------------------------------------------------------------

def _relative_permittivity(mesh, value):
    """(M,) relative permittivity: NumPy float64 or complex128, or a live float64 array."""
    count = len(mesh.triangles)
    if isinstance(value, ElementPermittivity):
        return value.on_mesh(mesh)
    if isinstance(value, Mapping):
        regions, names = region_index(mesh)
        unknown = [k for k in value if k not in names]
        missing = [n for n in names if n not in value]
        if unknown or missing:
            raise ValueError("relative_permittivity regions must match mesh.region_names exactly; "
                             f"missing {missing}, unknown {unknown}")
        entries = [_permittivity_scalar(value[n], f"relative_permittivity in region {n!r}") for n in names]
        if any(is_live(e) for e in entries):
            xp = live_namespace(*entries)
            return xp.stack([lift(xp, e, xp.float64) for e in entries])[regions]
        return np.array(entries)[regions]
    scalar = _permittivity_scalar(value, "relative_permittivity")
    if is_live(scalar):
        return namespace(scalar).broadcast_to(scalar, (count,))
    return np.broadcast_to(np.asarray(scalar), (count,))


class _Stiffness:
    """``K = inner + outer``: the triangles' matrix, whose rows sum to zero, and the open boundary's block or None.

    ``numbers`` is K as a NumPy CSR array. The products take a potential as a sum of arrays (``parts``) and form the
    triangles' share from potential differences (``_electrostatics_common.flux``)."""

    def __init__(self, inner, outer):
        self.inner, self.outer = inner, outer
        self.total = inner if outer is None else inner + outer
        self.inner_numbers, self.outer_numbers = self._numbers(inner), None if outer is None else self._numbers(outer)
        self.numbers = self.inner_numbers if outer is None else self._numbers(self.total)

    @staticmethod
    def _numbers(matrix):
        numbers = CooMatrix(matrix.rows, matrix.cols, to_numpy(matrix.values), matrix.shape).to_scipy_array()
        if not np.all(np.isfinite(numbers.data)):
            raise ValueError("assembled electrostatic stiffness exceeds floating-point range")
        return numbers

    def product(self, parts):
        """``K sum(parts)`` of NumPy parts."""
        out = flux(self.inner_numbers, sum(edge_differences(self.inner_numbers, part) for part in parts))
        return out if self.outer is None else out + self.outer_numbers @ sum(parts)

    def magnitude(self, parts):
        """The sums of the magnitudes ``product`` adds, row by row."""
        differences = sum(edge_differences(self.inner_numbers, part) for part in parts)
        out = flux(abs(self.inner_numbers), abs(differences))
        return out if self.outer is None else out + abs(self.outer_numbers) @ abs(sum(parts))

    def live_product(self, xp, parts):
        """``product`` in the library ``xp``, with its derivative."""
        rows, cols = self.inner.rows, self.inner.cols
        parts = [lift(xp, part) for part in parts]
        differences = sum(part[cols] - part[rows] for part in parts)
        out = scatter_add(xp, self.inner.shape[0], rows, lift(xp, self.inner.values)*differences)
        return out if self.outer is None else out + self.outer.matvec(sum(parts))


def _stiffness(mesh, eps_r, xp, measure=None, open_boundary=None, space=None):
    """``int eps0 eps_r grad phi_j . grad phi_i``, with the open boundary's term, as a _Stiffness in ``xp``.

    With an axisymmetric ``measure`` the integrand carries 2 pi r; the P1 gradients are
    constant, so the centroid value of the linear r makes it exact. The Cartesian
    coefficient is exactly the one computed before the axisymmetric form."""
    cells = np.asarray(mesh.triangles)
    coefficient = lift(xp, eps_r) * epsilon_0
    if space is not None:                   # P2: the measure is inside the exact element integrals
        axisymmetric = measure is not None and measure.axisymmetric
        element = xp.reshape(coefficient, (-1, 1, 1))*xp.asarray(p2.stiffness_of(mesh, space, axisymmetric))
        inner = forms.matrix(space.cells, space.cells, element, (space.size, space.size))
    else:
        if measure is not None and measure.axisymmetric:
            coefficient = coefficient * xp.asarray(measure.cell_factor())
        inner = forms.matrix(cells, cells, kernels.p1_stiffness(mesh, coefficient),
                             (len(mesh.nodes), len(mesh.nodes)))
    return _Stiffness(inner, None if open_boundary is None else _open_stiffness(open_boundary, eps_r, xp))


def _local_gradient(basis, cells, parts):
    """The gradient of ``sum(parts)`` from its differences in each triangle; ``basis``: (T, ..., m, 2), per point."""
    local = sum(part[cells] - part[cells[:, :1]] for part in parts)
    if is_live(local):
        xp = namespace(local)
        return xp.einsum("t...id,ti->t...d", xp.asarray(basis), local)
    return np.einsum("t...id,ti->t...d", basis, local)


def _linear_basis_gradients(mesh):
    """(T, 3, 2) gradients of the P1 basis."""
    x, y = np.moveaxis(mesh.nodes[np.asarray(mesh.triangles)], 2, 0)
    twice = 2.0*mesh.areas()[:, None]
    return np.stack([np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], axis=1)/twice,
                     np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], axis=1)/twice], axis=2)


def _gradient(mesh, space, parts):
    """(T, 2) gradient of the potential ``sum(parts)``, constant for P1 and at the centroid for P2."""
    if space is None:
        return _local_gradient(_linear_basis_gradients(mesh), np.asarray(mesh.triangles), parts)
    return _local_gradient(p2.centroid_basis_gradients(mesh, space), space.cells, parts)


def _field_energies(mesh, eps_r, xp, measure, space, solutions):
    """(k, k) ``int eps0 eps_r grad V_i . grad V_j`` over the triangles, of k solutions given as parts: integrated from
    the element fields, so neither the stiffness nor a reaction enters."""
    if space is None:
        weights, basis = (mesh.areas()*measure.cell_factor())[:, None], _linear_basis_gradients(mesh)[:, None]
        cells = np.asarray(mesh.triangles)
    else:
        weights, basis = p2.integration_basis_gradients(mesh, space, measure.axisymmetric)
        cells = space.cells
    fields = [_local_gradient(basis, cells, [lift(xp, part) for part in parts]) for parts in solutions]
    density = lift(xp, eps_r)[:, None]*xp.asarray(weights)*epsilon_0                          # (T, points)
    return xp.stack([xp.stack([xp.sum(density*xp.sum(a*b, axis=2)) for b in fields]) for a in fields])


# -- conductors, gauges and charge ----------------------------------------------

def _charge_load(mesh, charge_density, measure=None, space=None):
    """Consistent P1 load ``int rho phi_i`` (C/m), centroid rule, NumPy or live.

    With an axisymmetric ``measure`` it is ``int rho phi_i 2 pi r`` (C), exact for rho
    constant on each triangle: ``2 pi rho A (r_1 + r_2 + r_3 + r_i) / 12``; a callback
    then receives (r, z) at the centroids."""
    count = len(mesh.triangles)
    if callable(charge_density):
        centroid = mesh.nodes[mesh.triangles].mean(axis=1)
        rho = real_value(charge_density(centroid[:, 0], centroid[:, 1]), "free_charge_density")
        if tuple(rho.shape) not in ((), (count,)):
            raise ValueError("free_charge_density callback must return a scalar or one value per triangle")
    else:
        rho = region_property(mesh, charge_density, "free_charge_density", live=True)
    rho = element_values(mesh, rho)
    cells = np.asarray(mesh.triangles)
    if space is not None:                   # P2: rho per triangle times the exact int phi_i (2 pi r)
        xp = live_namespace(rho)
        axisymmetric = measure is not None and measure.axisymmetric
        local = lift(xp, rho)[:, None]*xp.asarray(p2.load_of(mesh, space, axisymmetric))
        return forms.vector(space.cells, local, space.size)
    if measure is not None and measure.axisymmetric:
        radius = mesh.nodes[cells, 0]
        weights = 2*np.pi*mesh.areas()[:, None]*(radius.sum(axis=1)[:, None]+radius)/12.0
        xp = live_namespace(rho)
        local = lift(xp, rho)[:, None]*xp.asarray(weights)
        return forms.vector(cells, local, len(mesh.nodes))
    return forms.vector(cells, kernels.p1_load(mesh, rho), len(mesh.nodes), order="columns")


def _check_axis_conductors(nodes, sets):
    """Reject a conductor (or the ground) whose nodes all lie on the symmetry axis r = 0.

    A line on the axis has no surface in the revolution: its capacitance vanishes as
    the mesh is refined, so a discrete charge on it would be a mesh artifact."""
    for name, (ids, _) in sets.items():
        if np.all(nodes[ids, 0] == 0):
            label = "ground" if name == "ground" else f"conductor {name!r}"
            raise ValueError(f"{label} lies only on the symmetry axis r = 0, which has no surface in the "
                             "revolution; give it nodes with r > 0")


# -- open boundary ---------------------------------------------------------------

_OPEN_GEOMETRY_TOLERANCE = 1e-8
_GAUSS = np.polynomial.legendre.leggauss(8)


class _OpenBoundary(NamedTuple):
    """The exact Dirichlet-to-Neumann (DtN) block of a spherical open boundary.

    ``nodes`` the arc's node ids; ``block`` (B, B) NumPy, the DtN form per unit absolute
    permittivity in 1/m (times eps0 eps_out it is in C/V); ``elements`` the triangles
    along the arc, whose relative permittivity is the exterior one; ``size`` the mesh
    node count; ``radius``, ``center`` (z) and ``modes`` the Legendre degrees kept."""
    nodes: np.ndarray
    block: np.ndarray
    elements: np.ndarray
    size: int
    radius: float
    center: float
    modes: np.ndarray


def _legendre(nmax, x):
    """P_0..P_nmax at x, shape (nmax+1, *x.shape), by the three-term recurrence."""
    out = np.empty((nmax + 1, *np.shape(x)))
    out[0] = 1.0
    if nmax >= 1:
        out[1] = x
    for n in range(1, nmax):
        out[n + 1] = ((2*n + 1)*x*out[n] - n*out[n - 1])/(n + 1)
    return out


def _open_boundary(mesh, tag, prescribed, triangles, space=None):
    """Check ``open_boundary`` (an edge tag) and build its DtN block.

    The tagged edges must lie on one circle centred on the axis, r^2 + (z - c)^2 = R^2,
    and span the meridian from axis to axis (a full sphere) or from the axis to the
    plane z = c (a hemisphere). On a hemisphere the plane outside R is either
    insulated (the arc's node on the plane is free: even Legendre degrees) or grounded
    (that node is held at 0 V: odd degrees). The exterior is homogeneous and free of
    charge, so V = sum_n a_n (R/rho)^(n+1) P_n(cos theta) there and
    D.n = eps (n+1)/R V_n on the sphere, mode by mode. With
    c_n,i = int phi_i P_n dS (dS = 2 pi r ds) and V_n = (2n+1)/(4 pi R^2 f) c_n . V
    (f = 1 on a sphere, 1/2 on a hemisphere), the boundary term is
    eps sum_n (n+1)(2n+1)/(4 pi R^3 f) c_n c_n^T: symmetric, positive definite on the
    trace. Degrees up to the number of arc edges are kept (one per edge on a
    hemisphere), twice that with a P2 ``space``, whose arc trace is quadratic per edge
    (its dofs: the arc nodes and the arc edges' midpoint dofs)."""
    if isinstance(tag, (bytes, bytearray)) or not isinstance(tag, str):
        raise ValueError("open_boundary must be the tag of mesh.boundary_edges on the open sphere")
    if tag not in mesh.boundary_edges:
        raise ValueError(f"open_boundary {tag!r} is not a tag of mesh.boundary_edges")
    edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
    if not len(edges):
        raise ValueError(f"open_boundary {tag!r} has no edges")
    nodes = np.unique(edges)
    r, z = mesh.nodes[nodes, 0], mesh.nodes[nodes, 1]
    # r^2 + z^2 = 2 c z + (R^2 - c^2): linear least squares in c and R^2 - c^2.
    (twice_c, rest), *_ = np.linalg.lstsq(np.column_stack([z, np.ones_like(z)]), r**2 + z**2, rcond=None)
    center = twice_c/2
    radius = float(np.sqrt(rest + center**2)) if rest + center**2 > 0 else 0.0
    distance = np.hypot(r, z - center)
    if not radius > 0 or np.max(np.abs(distance - radius)) > _OPEN_GEOMETRY_TOLERANCE*radius:
        raise ValueError(f"open_boundary {tag!r} must lie on one circle centred on the axis r = 0")
    theta = np.arctan2(r, z - center)
    tol = 1e-6
    low, high = float(theta.min()), float(theta.max())
    on_plane = None
    if abs(low) < tol and abs(high - np.pi) < tol:
        parity, fraction = None, 1.0
    elif abs(low) < tol and abs(high - np.pi/2) < tol or abs(low - np.pi/2) < tol and abs(high - np.pi) < tol:
        on_plane = int(nodes[np.argmin(np.abs(theta - np.pi/2))])
        if on_plane in prescribed:
            if to_numpy(prescribed[on_plane]) != 0:
                raise ValueError("the node of open_boundary on the plane z = center must be free (an insulated "
                                 "plane) or at 0 V (a grounded plane)")
            parity = 1
        else:
            parity = 0
        fraction = 0.5
    else:
        raise ValueError(f"open_boundary {tag!r} must run from the axis to the axis (a sphere) or from the axis "
                         "to the plane through its centre (a hemisphere)")
    if len(edges) != len(nodes) - 1:
        raise ValueError(f"open_boundary {tag!r} must be one connected arc")
    held = [int(i) for i in nodes if int(i) in prescribed and int(i) != on_plane]
    if held:
        raise ValueError("open_boundary nodes must not be held at a potential (conductor, ground) except its "
                         "node on a grounded plane")
    count = len(edges)*(1 if space is None else 2)
    modes = np.arange(count + 1) if parity is None else np.arange(parity, 2*count + 1, 2)
    # Gauss points on each straight edge; the angle and radius of each point.
    x, w = _GAUSS
    s = (x + 1)/2
    a, b = mesh.nodes[edges[:, 0]], mesh.nodes[edges[:, 1]]
    points = a[:, None, :] + s[None, :, None]*(b - a)[:, None, :]
    length = np.linalg.norm(b - a, axis=1)[:, None]*np.ones_like(s)[None, :]
    if space is not None and space.moved:
        # A curved arc: the quadratic edge x(s) = sum N_k(s) x_k through its moved midpoint.
        middle = np.array([space.moved.get(space.edge_dof[(int(min(i, j)), int(max(i, j)))],
                                           (mesh.nodes[i] + mesh.nodes[j])/2) for i, j in edges])
        shape, slope = p2.edge_shape(s), np.stack([4*s - 3, 4*s - 1, 4 - 8*s])
        corners = np.stack([a, b, middle], axis=1)                                   # (E, 3, 2)
        points = np.einsum("kq,eka->eqa", shape, corners)
        length = np.linalg.norm(np.einsum("kq,eka->eqa", slope, corners), axis=2)
    weight = (w/2)[None, :]*length*2*np.pi*points[..., 0]                            # dS = 2 pi r ds
    cos_theta = (points[..., 1] - center)/np.hypot(points[..., 0], points[..., 1] - center)
    legendre = _legendre(int(modes.max()), cos_theta)[modes]                          # (K, E, Q)
    if space is None:
        dofs = nodes
        local = np.searchsorted(nodes, edges)
        shapes = (1 - s, s)
    else:
        middle = np.array([space.edge_dof[(int(min(i, j)), int(max(i, j)))] for i, j in edges])
        dofs = np.concatenate([nodes, np.sort(middle)])          # sorted: edge dofs follow the nodes
        local = np.searchsorted(dofs, np.column_stack([edges, middle]))
        shapes = tuple(p2.edge_shape(s))
    projection = np.zeros((len(modes), len(dofs)))
    for k, shape in enumerate(shapes):
        np.add.at(projection.T, local[:, k], np.einsum("keq,eq,q->ek", legendre, weight, shape))
    factor = (modes + 1)*(2*modes + 1)/(4*np.pi*radius**3*fraction)
    block = np.einsum("k,ki,kj->ij", factor, projection, projection)
    # The exterior permittivity: the triangles along the arc must share one value.
    sorted_edges = np.sort(edges, axis=1)
    tri = np.asarray(triangles)
    adjacent = []
    for pair in ((0, 1), (1, 2), (2, 0)):
        side = np.sort(tri[:, pair], axis=1)
        match = (side[:, None, :] == sorted_edges[None, :, :]).all(axis=2).any(axis=1)
        adjacent.extend(np.flatnonzero(match).tolist())
    return _OpenBoundary(dofs, block, np.array(sorted(set(adjacent))),
                         len(mesh.nodes) if space is None else space.size, radius, float(center),
                         modes)


def _open_stiffness(open_boundary, eps_r, xp):
    """eps0 eps_out times the DtN block, as a CooMatrix in ``xp`` (eps_out may be live)."""
    nodes = open_boundary.nodes
    rows = np.repeat(nodes, len(nodes))
    cols = np.tile(nodes, len(nodes))
    numbers = to_numpy(eps_r)[open_boundary.elements]
    if np.any(numbers != numbers[0]):
        raise ValueError("the exterior of open_boundary must be homogeneous: the triangles along it must share "
                         "one relative_permittivity")
    eps_out = lift(xp, eps_r)[int(open_boundary.elements[0])]*epsilon_0
    values = eps_out*xp.asarray(open_boundary.block.reshape(-1))
    return CooMatrix(rows, cols, values, (open_boundary.size, open_boundary.size))


# -- solve ----------------------------------------------------------------------

def _element_order(value):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value not in (1, 2):
        raise ValueError("element_order must be 1 (linear) or 2 (quadratic)")
    return int(value)


def _kernel_permittivity(value):
    """The public relative permittivity in the kernel convention: each complex scalar or region
    entry through ``to_kernel`` (real values, arrays and ElementPermittivity are unchanged)."""
    if isinstance(value, Mapping):
        return {name: to_kernel(entry) for name, entry in value.items()}
    return to_kernel(value)


def _refuse_text(relative_permittivity, conductors, free_charge_density=None, reference_electric_potential=None):
    for name, value in (("relative_permittivity", relative_permittivity), ("conductors", conductors),
                        ("free_charge_density", free_charge_density),
                        ("reference_electric_potential", reference_electric_potential)):
        refuse_text(name, value)


def solve_electrostatics(mesh, *, relative_permittivity, conductors, ground=None, free_charge_density=None,
                         reference_electric_potential=None, coordinate_system="cartesian", open_boundary=None,
                         element_order=1, curved_edges=None):
    """Solve ``-div(eps0 eps_r grad V) = rho`` on a conforming 2D P1 mesh in metres, in SI.

    relative_permittivity: eps_r: a scalar, an exact region-name table or a
        mesh-bound ElementPermittivity. Real values are > 0; complex values follow
        exp(-i omega t), ``eps' (1 + i tan d)`` with Re > 0 and Im >= 0 (loss), and
        are accepted on the NumPy path only. Bare element arrays remain invalid.
    conductors: ``{name: (node ids, volts)}`` node sets (any mesh nodes, so a
        zero-thickness trace is an interior node line), or a plain
        ``{node: volts}`` Dirichlet mapping whose charges are then reported
        per node. Conductors must not share nodes.
    ground: node ids held at 0 V, reported as conductor ``"ground"``.
    free_charge_density: free charge rho in C/m^3: scalar, region table or a
        callback ``(x, y) -> rho`` evaluated at the triangle centroids; None (the
        default) is no free charge.
    reference_electric_potential: node -> volts, exactly one gauge per connected
        component without a conductor; such a component must carry zero net
        free charge to 1e-12 relative to ``sum(abs(load))``.
    Exterior boundary not on a conductor is insulated (zero normal D).
    coordinate_system="axisymmetric" interprets the coordinates as (r, z), r >= 0,
    and integrates the full revolution with the 2 pi r measure; the symmetry axis
    r = 0 needs no condition (its regularity is natural) and a conductor or ground
    whose nodes all lie on the axis is rejected. A free_charge_density callback
    then receives (r, z).
    open_boundary (axisymmetric only): the tag of mesh.boundary_edges on a sphere
    r^2 + (z - c)^2 = R^2 (or a hemisphere ending on the plane z = c) outside which
    space is unbounded, homogeneous and free of charge, with V -> 0 at infinity.
    The exact Dirichlet-to-Neumann map of that exterior (a Legendre series) closes
    the problem, so no ground is needed; charges["infinity"] is the charge at
    infinity, minus the conductor and free charges. See
    docs/packages/galerkin/electrostatics_open_boundary.md.
    element_order: 1 (linear P1, the default) or 2 (quadratic P2 on straight-sided
    triangles: the unknowns are the nodes and the edge midpoints, and a conductor
    holds every edge between two of its own nodes). The result keeps its shape:
    potentials at the nodes, element fields at the triangle centroids, and the nodal
    charges with each edge's charge split between its endpoints, so conductor and
    free charge sums are exact. See docs/packages/galerkin/electrostatics_p2.md.
    curved_edges (element_order=2 only): {tag of mesh.boundary_edges: (center, radius)}
    in metres, the circle on which those edges lie; their midpoint nodes move onto it
    and the triangles along them become isoparametric (curved). "from-mesh" takes
    those circles from mesh.boundary_curves (a meshine mesh with Circle boundaries,
    through galerkin.from_mesher). None (the default) keeps every triangle
    straight-sided.

    Returns an ElectrostaticsResult (planar: charges and energy per metre of
    depth) or, axisymmetric, an AxisymmetricElectrostaticsResult (charges in C,
    energy in J). A str for a quantity raises TypeError (SI numbers only). The solve runs
    in exp(+i omega t); a complex permittivity is converted once on entry and every
    complex output once on exit (galerkin._conventions), so the result is in
    exp(-i omega t).
    """
    return solve_with_dofs(mesh, relative_permittivity=relative_permittivity, conductors=conductors, ground=ground,
                           free_charge_density=free_charge_density,
                           reference_electric_potential=reference_electric_potential,
                           coordinate_system=coordinate_system, open_boundary=open_boundary,
                           element_order=element_order, curved_edges=curved_edges)[0]


def solve_with_dofs(mesh, *, relative_permittivity, conductors, ground=None, free_charge_density=None,
                    reference_electric_potential=None, coordinate_system="cartesian", open_boundary=None,
                    element_order=1, curved_edges=None):
    """(the solve_electrostatics result, the potential at every degree of freedom in the kernel convention).

    Package-private, for galerkin.electrostatic_force: with element_order=2 the potentials include the edge
    midpoints, which the public result leaves out."""
    _refuse_text(relative_permittivity, conductors, free_charge_density, reference_electric_potential)
    raw = _solve(mesh, permittivity=_kernel_permittivity(relative_permittivity), conductors=conductors,
                 ground=ground, charge_density=0.0 if free_charge_density is None else free_charge_density,
                 reference_potential=reference_electric_potential, coordinate_system=coordinate_system,
                 open_boundary=open_boundary, element_order=element_order, curved_edges=curved_edges)
    result = _result_class(coordinate_system)(
        raw.mesh, *(_frozen(to_public(v)) for v in (raw.potential, raw.electric_field, raw.flux_density,
                                                    raw.permittivity)),
        to_public(raw.energy), *(_frozen(to_public(v)) for v in (raw.load, raw.reaction, raw.residual)),
        raw.conductor_nodes, {name: to_public(q) for name, q in raw.charge.items()}, to_public(raw.total))
    return result, raw.potential if raw.full_potential is None else raw.full_potential


def _solve(mesh, *, permittivity, conductors, ground, charge_density, reference_potential, shared=None,
           coordinate_system="cartesian", open_boundary=None, element_order=1, curved_edges=None):
    """The electrostatic solve in the kernel convention, exp(+i omega t): the body of
    solve_electrostatics before the galerkin step.

    ``permittivity`` is in that convention (Im <= 0 for loss); the raw outputs (mesh
    snapshot, potential, field, flux density, permittivity, energy, load, reaction,
    residual, conductor node ids, conductor charges, total free charge) are too.
    Only the public functions of this module call it, under the public names, so its
    messages use them.

    ``shared``: a dict kept by one caller across solves on the same mesh and
    permittivity (capacitance_matrix's columns). On NumPy the assembled stiffness
    and the SuperLU factor of its free block are made once and reused, which
    gives the numbers of separate solves; with JAX or PyTorch it is unused.
    """
    p, t, _area, _boundary, count, labels = triangle_geometry(mesh)
    n = len(p)
    measure = ScalarMeasure(mesh, coordinate_system)
    eps_r = _relative_permittivity(mesh, permittivity)
    sets = _conductors(conductors, ground, n)
    if measure.axisymmetric:
        _check_axis_conductors(p, sets)
    gauges = _gauges(reference_potential, n)
    space = None
    if curved_edges is not None and _element_order(element_order) != 2:
        raise ValueError("curved_edges needs element_order=2")
    if _element_order(element_order) == 2:
        # P2: the unknowns are the nodes and the edge midpoints; a conductor holds the edges
        # between its own nodes, and an edge belongs to its endpoints' component.
        space = p2.curve(p2.space(mesh), mesh, curved_edges)
        nodes_of = {name: nodes for name, (nodes, _) in sets.items()}
        sets = {name: (p2.extend(space, nodes), volts) for name, (nodes, volts) in sets.items()}
        labels = p2.labels(space, labels)
        n = space.size
    load = _charge_load(mesh, charge_density, measure, space)
    prescribed = {int(node): volts for nodes, volts in sets.values() for node in nodes}
    if space is not None and all(_is_index(k) for k in sets if k != "ground"):
        # A plain {node: volts} mapping is boundary data: an edge between two prescribed
        # nodes is held at their mean (the data's linear interpolation), not left free.
        held = np.zeros(space.nodes, dtype=bool)
        held[[k for k in prescribed if k < space.nodes]] = True
        for k in np.flatnonzero(held[space.edges[:, 0]] & held[space.edges[:, 1]]):
            i, j = (int(v) for v in space.edges[k])
            prescribed.setdefault(space.nodes + int(k), 0.5*(prescribed[i] + prescribed[j]))
    for node in gauges:
        if node in prescribed:
            raise ValueError("reference_electric_potential is unnecessary on a conductor node")
    anchored = np.zeros(count, dtype=bool)
    offsets = [0.0]*count
    for node, value in prescribed.items():
        if not anchored[labels[node]]:
            offsets[labels[node]] = value
            anchored[labels[node]] = True
    exterior = None
    if open_boundary is not None:
        if not measure.axisymmetric:
            raise ValueError("open_boundary needs coordinate_system='axisymmetric'")
        if "infinity" in sets:
            raise ValueError("'infinity' names the charge at infinity of an open_boundary; rename that conductor")
        exterior = _open_boundary(mesh, open_boundary, prescribed, t, space)
        # The DtN term does not annihilate constants: a component on the open boundary
        # is anchored by V = 0 at infinity and solved without an offset.
        for component in np.unique(labels[exterior.nodes]):
            anchored[component] = True
            offsets[component] = 0.0
    xp = live_namespace(eps_r, load, *prescribed.values(), *gauges.values())
    load_numbers = to_numpy(load)
    if not np.all(np.isfinite(load_numbers)):
        raise ValueError("assembled free charge exceeds floating-point range")
    for component in range(count):
        selected = [node for node in gauges if labels[node] == component]
        if anchored[component]:
            if selected:
                raise ValueError("reference_electric_potential is unnecessary on a conductor component")
        else:
            nodes = labels == component
            if abs(np.sum(load_numbers[nodes])) > 1e-12*np.sum(np.abs(load_numbers[nodes])):
                raise ValueError(f"incompatible net free charge on component {component} "
                                 "without a conductor")
            if len(selected) != 1:
                raise ValueError("exactly one reference_electric_potential node is required per component "
                                 "without a conductor")
            offsets[component] = gauges[selected[0]]
    if any(is_live(o) for o in offsets):
        offsets = xp.stack([lift(xp, o, xp.float64) for o in offsets])
    else:
        offsets = lift(xp, np.array(offsets, dtype=float))
    live = backend_of(xp) is not Backend.NUMPY
    shared = {} if shared is None or live else shared
    if "stiffness" not in shared:
        shared["stiffness"] = _stiffness(mesh, eps_r, xp, measure, exterior, space)
    stiffness = shared["stiffness"]
    bc = {(node,): value-offsets[labels[node]]
          for node, value in (prescribed | gauges).items()}
    held = {key: to_numpy(value) for key, value in bc.items()}
    try:
        # NumPy numbers in every library, with one factor: the solve, then one correction from the residual of the
        # potential differences. The potential stays the sum of the two arrays (see _electrostatics_common.flux).
        cache = shared.setdefault("factors", {})
        solution = core_solve.scipy_solve_dirichlet(stiffness.numbers, load_numbers, held, factor=True, cache=cache)
        correction = core_solve.scipy_solve_dirichlet(
            stiffness.numbers, load_numbers-stiffness.product([solution]), dict.fromkeys(held, 0.0),
            factor=True, cache=cache)
        # A live solve takes the numbers and adds the derivative. The correction is rounding: it has none.
        parts = (core_solve.solve_dirichlet(stiffness.total, lift(xp, load), bc, known=solution) if live
                 else solution, lift(xp, correction))
    except (RuntimeError, ValueError) as exc:
        raise ValueError("singular or ill-conditioned electrostatic system") from exc
    increment = parts[0]+parts[1]
    potential = increment+offsets[labels]
    residual = (stiffness.live_product(xp, parts) if live else stiffness.product(parts))-lift(xp, load)
    fixed = np.array(sorted(prescribed), dtype=int)
    free = np.setdiff1d(np.arange(n), fixed)  # Includes gauges: no hidden charge.
    increment_numbers, residual_numbers = to_numpy(increment), to_numpy(residual)
    # The size of the flux itself: smaller than |K| |V|, which grows with the permittivity whatever the flux.
    scale = max(np.max(stiffness.magnitude([solution, correction])+abs(load_numbers)), np.finfo(float).tiny)
    if not np.all(np.isfinite(to_numpy(potential))) or not np.all(np.isfinite(residual_numbers)):
        raise ValueError("nonfinite electrostatic solution or residual")
    if any(increment_numbers[node] != value for (node,), value in held.items()):
        raise ValueError("electrostatic solve moved a prescribed potential")
    if len(free) and np.max(abs(residual_numbers[free])) > 1e-10*scale:
        raise ValueError("electrostatic solve failed the normalized free residual tolerance")
    reaction = np.zeros(n, dtype=residual_numbers.dtype)
    reaction[fixed] = residual_numbers[fixed]
    # The charge leaving through the open boundary, (K_open V)_i: the stiffness rows of
    # the triangles sum to zero, so it closes each component's balance.
    outflow = np.zeros(n, dtype=residual_numbers.dtype)
    if exterior is not None:
        eps_out = to_numpy(eps_r)[exterior.elements[0]]*epsilon_0
        outflow[exterior.nodes] = eps_out*(exterior.block@increment_numbers[exterior.nodes])
    for component in range(count):
        nodes = labels == component
        balance_scale = max(np.sum(abs(reaction[nodes])+abs(load_numbers[nodes])+abs(outflow[nodes])),
                            np.finfo(float).tiny)
        if abs(np.sum(reaction[nodes])+np.sum(load_numbers[nodes])-np.sum(outflow[nodes])) > 1e-10*balance_scale:
            raise ValueError("electrostatic solve failed component charge balance")
    if is_live(residual):
        reaction = scatter_add(xp, n, fixed, residual[fixed])
    electric = -_gradient(mesh, space, parts)
    eps_abs = lift(xp, eps_r)*epsilon_0
    displacement = eps_abs[:, None]*electric
    energy = 0.5*(increment@(residual+lift(xp, load)))
    total = xp.sum(lift(xp, load))
    if not all(np.all(np.isfinite(to_numpy(v))) for v in (electric, displacement, energy)):
        raise ValueError("electrostatic fields or energy exceed floating-point range")
    charge = {name: _number(xp.sum(reaction[nodes])) for name, (nodes, _) in sets.items()}
    if exterior is not None:
        eps_out = lift(xp, eps_r)[int(exterior.elements[0])]*epsilon_0
        trace = increment[exterior.nodes] if is_live(increment) else increment_numbers[exterior.nodes]
        charge["infinity"] = _number(-eps_out*xp.sum(xp.asarray(exterior.block)@lift(xp, trace)))
    if space is None:
        conductor_nodes = {name: readonly_copy(nodes) for name, (nodes, _) in sets.items()}
        return _Raw(_snapshot(mesh), potential, electric, displacement, eps_r, _number(energy), load, reaction,
                    residual, conductor_nodes, charge, _number(total), parts=parts)
    # P2: the node potentials (the field's values there) and the nodal charges with each edge dof's
    # charge split between its endpoints; a conductor's charge is the sum over its nodes, which
    # holds every edge between them (and half of an edge held at the mean of two mapped nodes).
    conductor_nodes = {name: readonly_copy(nodes) for name, nodes in nodes_of.items()}
    nodal_reaction = p2.lump(space, reaction)
    charge = {**{name: _number(xp.sum(nodal_reaction[nodes])) for name, nodes in nodes_of.items()},
              **({"infinity": charge["infinity"]} if "infinity" in charge else {})}
    return _Raw(_snapshot(mesh), potential[:space.nodes], electric, displacement, eps_r, _number(energy),
                p2.lump(space, load), nodal_reaction, p2.lump(space, residual), conductor_nodes, charge,
                _number(total), potential, parts)


# -- capacitance ----------------------------------------------------------------

def capacitance_matrix(mesh, *, relative_permittivity, conductors, ground=None, coordinate_system="cartesian",
                       open_boundary=None, element_order=1, curved_edges=None):
    """Maxwell capacitance matrix per metre of depth (F/m, capacitance_per_depth) of the
    named conductors against ``ground``; with coordinate_system="axisymmetric" the
    capacitance (F) over the full revolution of an (r, z) mesh, as solve_electrostatics.

    relative_permittivity: as for solve_electrostatics. conductors: ``{name: node
    ids}`` in matrix order; ground: node ids at 0 V (required, nonempty). Column j
    is the solve with conductor j at 1 V and every other conductor and the ground
    at 0 V; entry (i, j) is the charge on conductor i (the reaction sum). The
    energy ``int E_i . D_j`` of the element fields is computed as well and must agree to
    ``1e-10`` of the largest charge entry (ValueError otherwise); the charge matrix
    is then symmetrised, ``(C + C^T)/2``, and returned. A complex permittivity
    ``eps' (1 + i tan d)`` (exp(-i omega t), NumPy only) gives a complex matrix whose
    loss matrix ``Im C`` is positive semidefinite (positive diagonal of ``Im C``);
    a live real permittivity (JAX or PyTorch) gives a matrix carrying its
    derivative. A str for a quantity raises TypeError. The matrix is computed in
    exp(+i omega t) and converted once on exit (galerkin._conventions).
    open_boundary (axisymmetric only, as for solve_electrostatics) puts the reference
    at infinity: ``ground`` may then be None, and the energy route includes the
    exterior energy of the boundary term. element_order=2 solves with P2 elements, as
    solve_electrostatics; the energy route then uses every P2 dof. curved_edges as for
    solve_electrostatics.
    """
    _refuse_text(relative_permittivity, conductors)
    permittivity = _kernel_permittivity(relative_permittivity)
    if (not isinstance(conductors, Mapping) or not conductors
            or not all(isinstance(k, str) for k in conductors)):
        raise ValueError("conductors must map at least one conductor name to its node ids")
    if "ground" in conductors:
        raise ValueError("'ground' is the name of the ground argument; rename that conductor")
    if ground is None and open_boundary is None:
        raise ValueError("capacitance_matrix needs ground node ids (or an open_boundary)")
    names = list(conductors)
    results = []
    # One stiffness and one factor of its free block serve every column's solve (NumPy).
    shared = {}
    for excited in names:
        spec = {name: (nodes, 1.0 if name == excited else 0.0) for name, nodes in conductors.items()}
        results.append(_solve(mesh, permittivity=permittivity, conductors=spec, ground=ground, charge_density=0.0,
                              reference_potential=None, shared=shared, coordinate_system=coordinate_system,
                              open_boundary=open_boundary, element_order=element_order,
                              curved_edges=curved_edges))
    eps_r = _relative_permittivity(mesh, permittivity)
    xp = live_namespace(eps_r)
    # The energy route's own assembly.
    if curved_edges is not None and _element_order(element_order) != 2:
        raise ValueError("curved_edges needs element_order=2")
    space = p2.curve(p2.space(mesh), mesh, curved_edges) if _element_order(element_order) == 2 else None
    exterior = None
    if open_boundary is not None:
        held = {int(i): 0.0 for nodes in [*conductors.values(), *([] if ground is None else [ground])]
                for i in np.asarray(nodes).reshape(-1)}
        if space is not None:
            held = {int(i): 0.0 for i in p2.extend(space, np.array(sorted(held), dtype=int))}
        exterior = _open_boundary(mesh, open_boundary, held, mesh.triangles, space)
    measure = ScalarMeasure(mesh, coordinate_system)
    energy = _field_energies(mesh, eps_r, xp, measure, space, [r.parts for r in results])
    if exterior is not None:                                                    # the energy beyond the boundary
        outer = _open_stiffness(exterior, eps_r, xp)
        whole = [sum(lift(xp, part) for part in r.parts) for r in results]
        outward = [outer.matvec(v) for v in whole]
        energy = energy + xp.stack([xp.stack([v @ w for w in outward]) for v in whole])
    charge = xp.stack([xp.stack([lift(xp, xp.asarray(r.charge[name])) for name in names])
                       for r in results], axis=1)
    energy_numbers, charge_numbers = to_numpy(energy), to_numpy(charge)
    scale = max(np.max(np.abs(charge_numbers)), np.finfo(float).tiny)
    if np.max(np.abs(energy_numbers-charge_numbers)) > _ROUTE_TOLERANCE*scale:
        raise ValueError("capacitance energy and charge routes disagree beyond 1e-10 of the "
                         "largest entry")
    return to_public(0.5*(charge+xp.matrix_transpose(charge)))
