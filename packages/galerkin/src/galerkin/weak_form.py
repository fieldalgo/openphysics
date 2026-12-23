# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""User-defined linear PDEs as weak forms: Lagrange spaces, bilinear and linear terms, assembly and solve.

Public module. It is unit-agnostic: the coefficients, sources and prescribed values are numbers in
whatever consistent units the PDE is written in, and the solution carries the units that makes the
form consistent. Import this submodule explicitly (``galerkin`` does not re-export it). See
docs/packages/galerkin/weak_form.md for the contract and a worked example.

A problem is a space, a list of bilinear terms, a list of linear terms and Dirichlet data (prescribed_values)::

    V = FunctionSpace(mesh, element_order=2)
    u = solve(V, [Diffusion(coefficient=k), Mass(coefficient=c)], [Source(coefficient=f)],
              prescribed_values={"left": 0.0}).values

- ``FunctionSpace``: continuous Lagrange P1 or P2 on a straight-sided ``galerkin.Mesh`` (triangles) or
  ``galerkin.Mesh3D`` (tetrahedra), scalar (``components=1``) or vector (``components`` = the mesh
  dimension). DOF numbering is part of the contract: P1 DOFs are the mesh nodes; P2 DOFs are the mesh
  nodes, then one DOF per unique mesh edge in the order of its sorted node pair (as the P2 solvers of
  galerkin number them); vector DOFs interleave by node, ``components * scalar_dof + component`` (as
  ``solve_elasticity`` and ``solve_elasticity_3d`` number them).
- Bilinear terms over the cells (u trial, v test; a dot sums the components of a vector field):
  ``Mass`` (c u.v, also the reaction term), ``Diffusion`` (grad v . K grad u for a scalar field;
  C[i, j, k, l] d_l u_k d_j v_i for a vector field) and ``Advection`` ((beta . grad u) v, scalar
  fields). On tagged boundary facets: ``BoundaryMass`` (h u.v, the matrix part of a Robin condition).
- Linear terms: ``Source`` (f.v over the cells) and ``BoundarySource`` (g.v on tagged boundary facets:
  a Neumann flux, or the right-hand side of a Robin condition).
- ``assemble_matrix``, ``assemble_vector`` and ``solve``.

Coefficients are a number, an array with one value per cell (or per facet for boundary terms), a
``{region name: value}`` mapping over every ``mesh.region_names`` entry (cell terms), or a callable that
receives the physical points as an (M, d) array and returns (M,) values, or (M, *shape) for a vector or
tensor coefficient. NumPy real float64 values only: a JAX or PyTorch value, a complex value or a str is
refused with TypeError.

P1 ``Mass`` and ``Diffusion`` with a cell-constant coefficient, and 2D P1 ``BoundaryMass`` with a constant
or per-facet one, use the closed-form element matrices of galerkin's own solvers, so their matrices are
those solvers' matrices bit for bit; every other term is integrated by quadrature of the lowest degree here
that is exact for a cell-constant coefficient (degree 6 on triangles and 5 on tetrahedra for a callable
one; boundary facets: 4-point Gauss–Legendre on edges, the 12-point Dunavant rule on faces).
"""
from __future__ import annotations

import weakref
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np
from scipy.sparse.linalg import splu

from .core import forms, kernels
from .core.checks import contains_live
from .core.solve import scipy_solve_dirichlet
from . import _amg, _lagrange, _spd_solve
from .mesh import refuse_untagged

__all__ = ["FunctionSpace", "Mass", "Diffusion", "Advection", "BoundaryMass", "Source", "BoundarySource",
           "WeakFormSolution", "assemble_matrix", "assemble_vector", "solve"]

#: the correction limit of the iterative solves of galerkin's 3D heat and elastic engines
_CORRECTION_LIMIT = 1e-10
#: the most entries of one element-pair product formed at once (cells are processed in chunks)
_CHUNK_ENTRIES = 2 ** 24
_SOLVERS = ("direct", "amg")

# Each FunctionSpace's cell data, kept beside it (a FunctionSpace holds only public attributes).
_GEOMETRY = weakref.WeakKeyDictionary()


# -- spaces -------------------------------------------------------------------------------------------

class FunctionSpace:
    """Continuous Lagrange P1 or P2 space on a triangle or tetrahedron mesh, scalar or vector.

    mesh: ``galerkin.Mesh`` (2D triangles) or ``galerkin.Mesh3D`` (3D tetrahedra), straight-sided.
    element_order: 1 (linear) or 2 (quadratic). components: 1 (scalar field) or the mesh dimension
    (vector field). The space is a snapshot of the mesh: change the mesh, build a new space.

    Attributes: ``mesh``, ``element_order``, ``components``, ``dimension`` (2 or 3), ``size`` (number of
    DOFs), ``cells`` ((cells, local DOFs) global DOF table, local index ``components * a + c`` for local
    scalar DOF a and component c) and ``points`` ((scalar DOFs, dimension) coordinates of the scalar
    DOFs: the nodes, then the edge midpoints for P2). The DOF numbering is in the module docstring.
    """

    def __init__(self, mesh, *, element_order=1, components=1):
        geometry = _lagrange.Geometry(mesh, _lagrange.check_order(element_order))
        if (isinstance(components, bool) or not isinstance(components, (int, np.integer))
                or components not in (1, geometry.dim)):
            raise ValueError(f"components must be 1 (scalar field) or {geometry.dim} (vector field on this mesh)")
        self.mesh = mesh
        self.element_order = geometry.order
        self.components = int(components)
        self.dimension = geometry.dim
        self.size = geometry.size * self.components
        self.cells = _vector_table(geometry.cells, self.components)
        self.points = geometry.points
        for array in (self.cells, self.points):
            array.flags.writeable = False
        _GEOMETRY[self] = geometry

    def boundary_dofs(self, tags):
        """Sorted global DOFs (all components) on the boundary facets of ``tags`` (one tag or several):
        ``mesh.boundary_edges`` in 2D, ``mesh.tagged_faces`` in 3D."""
        geometry = _GEOMETRY[self]
        scalar = np.unique(geometry.facet_cells(geometry.facets(tags, "tags")))
        return np.sort(_vector_table(scalar[:, None], self.components).ravel())


def _vector_table(table, components):
    """``components * table + c`` interleaved: (rows, local * components)."""
    table = np.asarray(table)
    if components == 1:
        return table.copy()
    return (components * table[:, :, None] + np.arange(components)).reshape(len(table), -1)


def _geometry(space):
    if not isinstance(space, FunctionSpace):
        raise TypeError("space must be a galerkin.weak_form.FunctionSpace")
    return _GEOMETRY[space]


# -- coefficients -------------------------------------------------------------------------------------

def _refuse(value, name):
    """TypeError for a str, a JAX or PyTorch value, or a complex value."""
    if isinstance(value, (str, bytes)):
        raise TypeError(f"{name}: a str is not a number")
    if contains_live(value):
        raise TypeError(f"{name}: galerkin.weak_form computes with NumPy; pass NumPy numbers, not JAX or "
                        "PyTorch values")
    if isinstance(value, Mapping):
        for item in value.values():
            _refuse(item, name)
        return
    if callable(value):
        return
    array = np.asarray(value)
    if array.dtype.kind in "SU":
        raise TypeError(f"{name}: a str is not a number")
    if array.dtype.kind == "c":
        raise TypeError(f"{name}: complex values are not supported (real float64 only)")
    if array.dtype.kind == "O":
        for item in array.ravel():
            _refuse(item, name)


def _real(value, name):
    _refuse(value, name)
    try:
        array = np.asarray(value, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be real numbers") from exc
    if not np.all(np.isfinite(array)):
        raise ValueError(f"{name} must be finite")
    return array


def _shapes(shapes, array, count, name):
    """The value shape of ``array`` among ``shapes`` and whether it is per item (count, *shape)."""
    for shape in shapes:
        if array.shape == shape:
            return shape, False
    for shape in shapes:
        if array.shape == (count, *shape):
            return shape, True
    wanted = " or ".join(str(s) for s in shapes)
    raise ValueError(f"{name} has shape {array.shape}: expected {wanted}, or one of them per item "
                     f"({count}, ...)")


class _Coefficient:
    """A coefficient checked against the value shapes a term accepts.

    ``constant``: True for a number, a per-item array or a region mapping (constant in each cell);
    then ``cellwise`` holds (items, *shape). A callable is evaluated at quadrature points."""

    def __init__(self, value, shapes, name):
        self.name, self.shapes, self.value = name, tuple(shapes), value
        _refuse(value, name)
        self.constant = not callable(value)
        if self.constant and not isinstance(value, Mapping):
            self.array = _real(value, name)
            if self.array.ndim == 0 or self.array.shape in self.shapes:
                self.shape, self.per_item = _shapes(self.shapes, self.array, -1, name)
            else:
                self.shape, self.per_item = None, True      # checked against the item count later

    def cellwise(self, mesh, count):
        """(count, *shape) values on cells (or facets: no region mapping)."""
        value = self.value
        if isinstance(value, Mapping):
            names = getattr(mesh, "region_names", None)
            regions = getattr(mesh, "regions", None)
            if names is None or regions is None:
                raise ValueError(f"{self.name}: a {{region name: value}} mapping needs a mesh with "
                                 "regions and region_names")
            if count != len(regions):
                raise ValueError(f"{self.name}: a region mapping applies to cells, not boundary facets")
            missing = [n for n in names if n not in value]
            extra = [k for k in value if k not in names]
            if missing or extra:
                raise ValueError(f"{self.name}: the region mapping must name every region of "
                                 f"mesh.region_names {list(names)}; missing {missing}, unknown {extra}")
            values = [_real(value[n], f"{self.name}[{n!r}]") for n in names]
            shape, _ = _shapes(self.shapes, values[0], 1, self.name)
            for v in values:
                if v.shape != shape:
                    raise ValueError(f"{self.name}: every region value must have the shape {shape}")
            self.shape = shape
            refuse_untagged(regions, "cells")
            return np.stack(values)[np.asarray(regions)]
        shape, per_item = _shapes(self.shapes, self.array, count, self.name)
        self.shape = shape
        if per_item:
            return self.array
        return np.broadcast_to(self.array, (count, *shape))

    def at(self, points):
        """(F, Q, *shape) values at physical points (F, Q, d)."""
        f, q, d = points.shape
        flat = np.ascontiguousarray(points.reshape(-1, d))
        flat.flags.writeable = False
        out = self.value(flat)
        array = _real(out, f"the values of {self.name}")
        for shape in self.shapes:
            if array.shape == (f * q, *shape):
                self.shape = shape
                return array.reshape(f, q, *shape)
        wanted = " or ".join(str((f * q, *s)) for s in self.shapes)
        raise ValueError(f"{self.name}: the callable returned shape {array.shape} for {f * q} points; "
                         f"expected {wanted}")


def _tags(boundary_tags):
    if isinstance(boundary_tags, str):
        return (boundary_tags,)
    if not isinstance(boundary_tags, Sequence) or not all(isinstance(t, str) for t in boundary_tags):
        raise ValueError("boundary_tags must be a tag name or a sequence of tag names")
    return tuple(boundary_tags)


# -- terms ----------------------------------------------------------------------------------------------

@dataclass(frozen=True, kw_only=True)
class Mass:
    """Bilinear term ``int c u.v`` over the cells: the mass, and the reaction term of a PDE.

    coefficient: c, a scalar (a number, per cell, a region mapping or a callable of points)."""
    coefficient: object = 1.0

    def __post_init__(self):
        _refuse(self.coefficient, "Mass coefficient")


@dataclass(frozen=True, kw_only=True)
class Diffusion:
    """Bilinear term ``int grad v . K grad u`` (scalar field) or ``int C[i,j,k,l] d_l u_k d_j v_i`` (vector).

    coefficient: for a scalar field K, a scalar or a (d, d) tensor (not necessarily symmetric); for a
    vector field C, a scalar (the Laplacian of each component) or a (d, d, d, d) tensor (linear
    elasticity: sigma_ij = C[i,j,k,l] d_l u_k). Any of these per cell, per region or as a callable."""
    coefficient: object = 1.0

    def __post_init__(self):
        _refuse(self.coefficient, "Diffusion coefficient")


@dataclass(frozen=True, kw_only=True)
class Advection:
    """Bilinear term ``int (beta . grad u) v`` over the cells, scalar fields only.

    coefficient: beta, a (d,) vector (constant, per cell (cells, d), per region or a callable)."""
    coefficient: object

    def __post_init__(self):
        _refuse(self.coefficient, "Advection coefficient")


@dataclass(frozen=True, kw_only=True)
class BoundaryMass:
    """Bilinear term ``int h u.v`` on the boundary facets of ``boundary_tags``: the Robin matrix part.

    coefficient: h, a number, one value per facet (in the order of the tags' facets concatenated) or a
    callable of points. boundary_tags: a tag of ``mesh.boundary_edges`` (2D) or ``mesh.tagged_faces``
    (3D), or a sequence of them."""
    coefficient: object
    boundary_tags: object

    def __post_init__(self):
        _refuse(self.coefficient, "BoundaryMass coefficient")
        object.__setattr__(self, "boundary_tags", _tags(self.boundary_tags))


@dataclass(frozen=True, kw_only=True)
class Source:
    """Linear term ``int f.v`` over the cells.

    coefficient: f, a scalar for a scalar field, a (d,) vector for a vector field (constant, per cell,
    per region or a callable of points)."""
    coefficient: object

    def __post_init__(self):
        _refuse(self.coefficient, "Source coefficient")


@dataclass(frozen=True, kw_only=True)
class BoundarySource:
    """Linear term ``int g.v`` on the boundary facets of ``boundary_tags``: a Neumann flux (g = K grad u .
    n for a diffusion term) or the right-hand side h u_ambient of a Robin condition.

    coefficient: g, a scalar for a scalar field, a (d,) vector for a vector field (a traction), as a
    number, per facet or a callable of points. boundary_tags as for BoundaryMass."""
    coefficient: object
    boundary_tags: object

    def __post_init__(self):
        _refuse(self.coefficient, "BoundarySource coefficient")
        object.__setattr__(self, "boundary_tags", _tags(self.boundary_tags))


_BILINEAR = (Mass, Diffusion, Advection, BoundaryMass)
_LINEAR = (Source, BoundarySource)


@dataclass(frozen=True)
class WeakFormSolution:
    """What ``solve`` returns.

    values: (size,) DOF values in the space's numbering (``values.reshape(-1, components)`` gives one row
    per scalar DOF of a vector field). solver: ``"direct"`` or ``"amg"``, as asked. iterations: conjugate
    gradient iterations (0 for the direct solve). fallback: True when ``"amg"`` was asked, the iteration was
    not accepted and the direct solve gave the values."""
    values: np.ndarray
    solver: str
    iterations: int = 0
    fallback: bool = False
    details: Mapping = field(default_factory=lambda: MappingProxyType({}))


# -- assembly -------------------------------------------------------------------------------------------

def _terms(terms, kinds, name):
    if isinstance(terms, kinds):
        terms = [terms]
    if isinstance(terms, (str, bytes)) or not isinstance(terms, Sequence):
        raise ValueError(f"{name} must be a term or a sequence of terms")
    terms = list(terms)
    for term in terms:
        if not isinstance(term, kinds):
            raise ValueError(f"{name}: {type(term).__name__} is not one of "
                             f"{', '.join(k.__name__ for k in kinds)}")
    return terms


def _degree(order, kind, constant, dim):
    """The rule degree for a term: exact for a cell-constant coefficient on affine cells."""
    if not constant:
        return _lagrange.MAX_DEGREE[dim]
    return {"mass": 2 * order, "diffusion": 2 * order - 2, "advection": 2 * order - 1, "source": order}[kind]


def _chunks(cells, per_cell):
    step = max(1, _CHUNK_ENTRIES // max(1, per_cell))
    return [slice(s, min(s + step, cells)) for s in range(0, cells, step)]


def _expand(element, components):
    """Scalar element matrices (T, a, b) as vector ones: E[t, m a + c, m b + e] = E[t, a, b] delta_ce."""
    if components == 1:
        return element
    t, a, b = element.shape
    eye = np.eye(components)
    return np.einsum("tab,ce->tacbe", element, eye).reshape(t, a * components, b * components)


def _cell_matrix(space, geometry, term):
    """Element matrices (T, local, local) of a cell term."""
    mesh, dim, order, m = space.mesh, geometry.dim, geometry.order, space.components
    cells = len(geometry.vertices)
    if isinstance(term, Mass):
        coefficient = _Coefficient(term.coefficient, [()], "Mass coefficient")
        if coefficient.constant:
            values = coefficient.cellwise(mesh, cells)
            if order == 1:
                c = float(coefficient.array) if (not isinstance(term.coefficient, Mapping)
                                                 and coefficient.array.ndim == 0) else values
                element = (kernels.p1_mass(mesh, c) if dim == 2 else kernels.tet_mass(mesh, c))
                return _expand(np.asarray(element), m)
        bary, weights = _lagrange.cell_rule(dim, _degree(order, "mass", coefficient.constant, dim))
        basis, _ = geometry.tabulate(bary)
        out = np.empty((cells, basis.shape[1], basis.shape[1]))
        for s in _chunks(cells, len(weights) * basis.shape[1] ** 2):
            c = values[s] if coefficient.constant else coefficient.at(geometry.physical(bary)[s])
            test = np.broadcast_to(basis, (s.stop - s.start, *basis.shape))
            out[s] = forms.integrate_bilinear(test, test, weights, geometry.measures[s], c)
        return _expand(out, m)
    if isinstance(term, Diffusion):
        shapes = [(), (dim, dim)] if m == 1 else [(), (dim, dim, dim, dim)]
        coefficient = _Coefficient(term.coefficient, shapes, "Diffusion coefficient")
        if coefficient.constant:
            values = coefficient.cellwise(mesh, cells)
            if order == 1 and m == 1:
                c = (float(coefficient.array) if (not isinstance(term.coefficient, Mapping)
                                                  and coefficient.array.ndim == 0) else values)
                return np.asarray(kernels.p1_stiffness(mesh, c) if dim == 2 else kernels.tet_stiffness(mesh, c))
        bary, weights = _lagrange.cell_rule(dim, _degree(order, "diffusion", coefficient.constant, dim))
        nl = len(_lagrange.basis(order, bary[:1], geometry.edges_local)[0][0])
        local = nl * m
        out = np.empty((cells, local, local))
        points = None if coefficient.constant else geometry.physical(bary)
        for s in _chunks(cells, len(weights) * local * local * m * dim):
            count = s.stop - s.start
            grads = np.einsum("qiv,tvd->tqid", _lagrange.basis(order, bary, geometry.edges_local)[1],
                              geometry.gradients[s])                              # (t, Q, nl, d)
            c = (np.broadcast_to(values[s][:, None], (count, len(weights), *coefficient.shape))
                 if coefficient.constant else coefficient.at(points[s]))
            if m == 1:
                if coefficient.shape == ():
                    out[s] = forms.integrate_bilinear(grads, grads, weights, geometry.measures[s], c)
                else:
                    flux = np.einsum("tqef,tqjf->tqje", c, grads)
                    out[s] = forms.integrate_bilinear(grads, flux, weights, geometry.measures[s])
                continue
            if coefficient.shape == ():
                scalar = forms.integrate_bilinear(grads, grads, weights, geometry.measures[s], c)
                out[s] = _expand(scalar, m)
                continue
            eye = np.eye(m)
            # test (a, i) has gradient row j: delta_{i i'} G[a, j]; trial (b, k): C[i', j, k, l] G[b, l]
            test = np.einsum("tqaj,ix->tqaixj", grads, eye).reshape(count, len(weights), local, m, dim)
            flux = np.einsum("tqxjkl,tqbl->tqbkxj", c, grads).reshape(count, len(weights), local, m, dim)
            out[s] = forms.integrate_bilinear(test, flux, weights, geometry.measures[s])
        return out
    # Advection
    if m != 1:
        raise ValueError("Advection applies to scalar fields (components=1) only")
    coefficient = _Coefficient(term.coefficient, [(dim,)], "Advection coefficient")
    values = coefficient.cellwise(mesh, cells) if coefficient.constant else None
    bary, weights = _lagrange.cell_rule(dim, _degree(order, "advection", coefficient.constant, dim))
    basis, derivs = _lagrange.basis(order, bary, geometry.edges_local)
    nl = basis.shape[1]
    out = np.empty((cells, nl, nl))
    points = None if coefficient.constant else geometry.physical(bary)
    for s in _chunks(cells, len(weights) * nl * nl * dim):
        count = s.stop - s.start
        grads = np.einsum("qiv,tvd->tqid", derivs, geometry.gradients[s])
        beta = (np.broadcast_to(values[s][:, None], (count, len(weights), dim)) if coefficient.constant
                else coefficient.at(points[s]))
        trial = np.einsum("tqd,tqjd->tqj", beta, grads)
        test = np.broadcast_to(basis, (count, *basis.shape))
        out[s] = forms.integrate_bilinear(test, trial, weights, geometry.measures[s])
    return out


def _boundary_matrix(space, geometry, term):
    """Facet scalar DOF table (F, local) and element matrices of a BoundaryMass term."""
    facets = geometry.facets(term.boundary_tags, "BoundaryMass boundary_tags")
    table = geometry.facet_cells(facets)
    coefficient = _Coefficient(term.coefficient, [()], "BoundaryMass coefficient")
    if isinstance(term.coefficient, Mapping):
        raise ValueError("BoundaryMass coefficient: a region mapping applies to cells; give a number, one "
                         "value per facet or a callable")
    if geometry.dim == 2 and geometry.order == 1 and coefficient.constant:
        values = coefficient.cellwise(space.mesh, len(facets))
        c = float(coefficient.array) if coefficient.array.ndim == 0 else values
        element = np.asarray(kernels.p1_boundary_mass(space.mesh, facets, c))
    else:
        basis, points, weights, measures = geometry.facet_tabulate(facets)
        c = (coefficient.cellwise(space.mesh, len(facets)) if coefficient.constant else coefficient.at(points))
        test = np.broadcast_to(basis, (len(facets), *basis.shape))
        element = forms.integrate_bilinear(test, test, weights, measures, c)
    return _vector_table(table, space.components), _expand(element, space.components)


def assemble_matrix(space, bilinear):
    """The global matrix of a list of bilinear terms (summed), as a SciPy ``csr_array`` (size, size).

    Row i is the test function of DOF i, column j the trial function of DOF j. A single P1 Mass or
    Diffusion term with a cell-constant coefficient gives the matrix of galerkin's assembly of the same
    kernel bit for bit."""
    geometry = _geometry(space)
    terms = _terms(bilinear, _BILINEAR, "bilinear")
    shape = (space.size, space.size)
    total = None
    for term in terms:
        if isinstance(term, BoundaryMass):
            table, element = _boundary_matrix(space, geometry, term)
        else:
            table, element = space.cells, _cell_matrix(space, geometry, term)
        part = forms.matrix(table, table, element, shape)
        total = part if total is None else total + part
    if total is None:
        total = forms.matrix(np.zeros((0, 1), dtype=int), np.zeros((0, 1), dtype=int), np.zeros((0, 1, 1)),
                             shape)
    matrix = total.to_scipy()
    if not np.all(np.isfinite(matrix.data)):
        raise ValueError("the assembled matrix exceeds floating-point range")
    return matrix


def _source_vector(space, geometry, term):
    dim, m, order = geometry.dim, space.components, geometry.order
    shapes = [()] if m == 1 else [(m,)]
    boundary = isinstance(term, BoundarySource)
    name = f"{type(term).__name__} coefficient"
    coefficient = _Coefficient(term.coefficient, shapes, name)
    if boundary:
        if isinstance(term.coefficient, Mapping):
            raise ValueError(f"{name}: a region mapping applies to cells; give a number, one value per "
                             "facet or a callable")
        facets = geometry.facets(term.boundary_tags, "BoundarySource boundary_tags")
        table = geometry.facet_cells(facets)
        basis, points, weights, measures = geometry.facet_tabulate(facets)
        count = len(facets)
    else:
        table = geometry.cells
        count = len(table)
        bary, weights = _lagrange.cell_rule(dim, _degree(order, "source", coefficient.constant, dim))
        basis, _ = geometry.tabulate(bary)
        measures = geometry.measures
        points = None if coefficient.constant else geometry.physical(bary)
    values = (coefficient.cellwise(space.mesh, count)[:, None] if coefficient.constant
              else coefficient.at(points))                                  # (F, 1 or Q, *shape)
    values = np.broadcast_to(values, (count, len(weights), *coefficient.shape))
    test = np.broadcast_to(basis, (count, *basis.shape))
    if m == 1:
        element = forms.integrate_linear(test, weights, measures, np.ascontiguousarray(values))
    else:
        parts = [forms.integrate_linear(test, weights, measures, np.ascontiguousarray(values[..., c]))
                 for c in range(m)]
        element = np.stack(parts, axis=2).reshape(count, -1)
    return _vector_table(table, m), element


def assemble_vector(space, linear):
    """The global right-hand side of a list of linear terms (summed), as a NumPy array (size,)."""
    geometry = _geometry(space)
    terms = _terms(linear, _LINEAR, "linear")
    out = np.zeros(space.size)
    for term in terms:
        table, element = _source_vector(space, geometry, term)
        out = out + forms.vector(table, element, space.size)
    if not np.all(np.isfinite(out)):
        raise ValueError("the assembled right-hand side exceeds floating-point range")
    return out


# -- Dirichlet data and solve ----------------------------------------------------------------------------

def _tag_dofs(geometry, tag):
    """Scalar DOFs of a tag: the DOFs of its facets, or (P1) the nodes of ``mesh.boundary[tag]``."""
    table = geometry.mesh.boundary_edges if geometry.dim == 2 else geometry.mesh.tagged_faces
    if tag in table:
        return np.unique(geometry.facet_cells(geometry.facets([tag], "prescribed_values")))
    nodes = getattr(geometry.mesh, "boundary", {})
    if tag in nodes:
        if geometry.order == 2:
            kind = "boundary_edges" if geometry.dim == 2 else "tagged_faces"
            raise ValueError(f"prescribed_values: tag {tag!r} names nodes only (mesh.boundary); a P2 space needs a "
                             f"facet tag of mesh.{kind}, which also holds the edge DOFs")
        return np.unique(np.asarray(nodes[tag], dtype=int))
    kind = "boundary_edges" if geometry.dim == 2 else "tagged_faces"
    raise ValueError(f"prescribed_values: unknown tag {tag!r}; mesh.{kind} has {sorted(table)} and mesh.boundary "
                     f"has {sorted(nodes)}")


def _prescribed(value, points, shape, name):
    if callable(value):
        out = _real(value(np.ascontiguousarray(points)), f"the values of {name}")
        if out.shape != (len(points), *shape):
            raise ValueError(f"{name}: the callable returned shape {out.shape}; expected "
                             f"{(len(points), *shape)}")
        return out
    out = _real(value, name)
    if out.shape != shape:
        raise ValueError(f"{name} must have shape {shape}, got {out.shape}")
    return np.broadcast_to(out, (len(points), *shape))


def _constraints(space, geometry, prescribed_values):
    """Fixed DOFs (sorted) and their values from a prescribed_values mapping (a later key overrides an earlier one)."""
    if prescribed_values is None:
        return np.zeros(0, dtype=int), np.zeros(0)
    if not isinstance(prescribed_values, Mapping):
        raise ValueError("prescribed_values must map tags, (tag, component) pairs or DOF indices to values")
    m = space.components
    values = {}
    points = geometry.points
    for key, value in prescribed_values.items():
        _refuse(value, f"prescribed_values[{key!r}]")
        if isinstance(key, (bool, np.bool_)):
            raise ValueError("prescribed_values keys must be tags, (tag, component) pairs or integer DOF indices")
        if isinstance(key, (int, np.integer)):
            if not 0 <= key < space.size:
                raise ValueError(f"prescribed_values DOF {key} is outside the space's {space.size} DOFs")
            if callable(value):
                raise ValueError("prescribed_values: a DOF index takes a number, not a callable")
            values[int(key)] = float(_prescribed(value, points[:1], (), f"prescribed_values[{key!r}]")[0])
            continue
        if isinstance(key, tuple) and len(key) == 2 and isinstance(key[0], str):
            tag, component = key
            if (m == 1 or isinstance(component, (bool, np.bool_)) or not isinstance(component, (int, np.integer))
                    or not 0 <= component < m):
                raise ValueError(f"prescribed_values key {key!r}: (tag, component) needs a vector space and a "
                                 f"component in [0, {m})")
            dofs = _tag_dofs(geometry, tag)
            given = _prescribed(value, points[dofs], (), f"prescribed_values[{key!r}]")
            values.update(zip((m * dofs + component).tolist(), given.tolist()))
            continue
        if isinstance(key, str):
            dofs = _tag_dofs(geometry, key)
            shape = () if m == 1 else (m,)
            given = _prescribed(value, points[dofs], shape, f"prescribed_values[{key!r}]")
            if m == 1:
                values.update(zip(dofs.tolist(), given.tolist()))
            else:
                for c in range(m):
                    values.update(zip((m * dofs + c).tolist(), given[:, c].tolist()))
            continue
        raise ValueError(f"prescribed_values key {key!r}: expected a tag, a (tag, component) pair or a DOF index")
    fixed = np.array(sorted(values), dtype=int)
    return fixed, np.array([values[d] for d in fixed.tolist()], dtype=float)


def _symmetric(matrix):
    difference = abs(matrix - matrix.T)
    largest = float(abs(matrix).max()) if matrix.nnz else 0.0
    return difference.nnz == 0 or float(difference.max()) <= 1e-12 * largest


def solve(space, bilinear, linear, *, prescribed_values=None, solver="direct"):
    """Solve ``a(u, v) = L(v)`` for every test function v that vanishes on the Dirichlet DOFs.

    bilinear, linear: terms (or lists of terms) as for assemble_matrix and assemble_vector.
    prescribed_values: a mapping from

    - a boundary tag (``mesh.boundary_edges`` or ``mesh.boundary`` in 2D, ``mesh.tagged_faces`` or
      ``mesh.boundary`` in 3D; a P2 space needs a facet tag) to a value: a number, or a callable of the
      DOF points (M, d) returning (M,) values; for a vector field a (d,) vector or (M, d) values;
    - a (tag, component) pair (vector fields) to a number or a callable returning (M,);
    - an integer DOF index to a number.

    The DOFs of a tag are those of its facets: nodes, and (P2) the edge DOFs, which take the value at the
    edge midpoint. A DOF named by several keys takes the value of the last. None: no Dirichlet DOF.

    solver: ``"direct"`` (SuperLU on the free block) or ``"amg"``: conjugate gradients with one
    smoothed-aggregation V-cycle as preconditioner (the optional PyAMG dependency, ``galerkin[amg]``),
    accepted by a correction of at most 1e-10 of the largest unknown, as galerkin's 3D heat and elastic
    solves do; a 3D vector field uses the rigid-body modes as near-null space. When the iteration is not
    accepted the direct solve gives the values (``fallback`` is then True). ``"amg"`` needs a symmetric
    form: an Advection term, or a matrix that is not symmetric, is refused with ValueError.

    Returns a WeakFormSolution.
    """
    geometry = _geometry(space)
    if not (isinstance(solver, str) and solver in _SOLVERS):
        raise ValueError('solver must be "direct" or "amg"')
    bilinear = _terms(bilinear, _BILINEAR, "bilinear")
    if solver == "amg" and any(isinstance(t, Advection) for t in bilinear):
        raise ValueError('solver="amg" needs a symmetric form; an Advection term is not symmetric')
    matrix = assemble_matrix(space, bilinear)
    load = assemble_vector(space, linear)
    fixed, prescribed = _constraints(space, geometry, prescribed_values)
    if solver == "direct":
        values = scipy_solve_dirichlet(matrix, load, {tuple(fixed.tolist()): prescribed} if len(fixed) else {},
                                       factor=True)
        return WeakFormSolution(values, "direct")
    if not _symmetric(matrix):
        raise ValueError('solver="amg" needs a symmetric form; the assembled matrix is not symmetric')
    _amg.require('solver="amg"')
    if space.components == 3:
        return _elastic_amg(space, matrix, load, fixed, prescribed)
    counts = {}
    values = _spd_solve.iterate_dirichlet(matrix, load, dict(zip(fixed.tolist(), prescribed.tolist())),
                                          correction_limit=_CORRECTION_LIMIT, counts=counts,
                                          preconditioner="amg")
    if values is None:
        values = scipy_solve_dirichlet(matrix, load, {tuple(fixed.tolist()): prescribed} if len(fixed) else {},
                                       factor=True)
        return WeakFormSolution(values, "amg", int(counts.get("iterations", 0)), True,
                                MappingProxyType(dict(counts)))
    return WeakFormSolution(values, "amg", int(counts.get("iterations", 0)), False, MappingProxyType(dict(counts)))


def _elastic_amg(space, matrix, load, fixed, prescribed):
    """The 3D vector solve: the elastic AMG hierarchy (rigid-body modes) inside galerkin's repeated solve."""
    size = space.size
    held = np.zeros(size, dtype=bool)
    held[fixed] = True
    free = np.flatnonzero(~held)
    values = np.zeros(size)
    values[fixed] = prescribed
    if not len(free):
        return WeakFormSolution(values, "amg")
    rows = matrix[free]
    block = rows[:, free].tocsr()
    rhs = load[free] - rows[:, fixed] @ prescribed
    coordinates = space.points

    def build(matrix_exponent):
        scaled = matrix.tocsr(copy=True)
        scaled.data = np.ldexp(scaled.data, -matrix_exponent)
        return _amg.elastic_preconditioner(scaled, held, coordinates)

    repeated = _spd_solve.RepeatedSolve(block, lambda: splu(block.tocsc()), correction_limit=_CORRECTION_LIMIT,
                                        preconditioner=build)
    values[free] = repeated.solve(rhs)
    return WeakFormSolution(values, "amg", int(repeated.iterations), bool(repeated.factorizations),
                            MappingProxyType(dict(repeated.last)))
