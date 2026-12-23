# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Package-private input checks of galerkin.viscoelastic_flow2d (registration section 5): the scalar inputs, the model,
the boundary data through galerkin's 2D Stokes setup, and the inflow conformation, which is required on every
prescribed-velocity tag with inflow and refused on any other tag.

A tag has inflow when one of its edges carries net inflow: int u . n ds < -1e-9 int |u| ds over the edge, n the
outward normal, from the prescribed values on the edge's P2 trace (5-point Gauss rule). A wall sliding along itself
is therefore no inflow, and an inflow that vanishes at the vertices is still one.
"""
from collections.abc import Mapping

import numpy as np

from . import _navier_stokes_common as _ns_common
from . import _stokes_common as _stokes
from .core.backend import is_live
from .core.checks import finite_scalar
from ._public import refuse_text

#: a conformation is accepted when it is symmetric to this relative tolerance (the stored value is symmetrized)
SYMMETRY_TOLERANCE = 1e-12
#: an edge is an inflow edge when its net prescribed flux is below -INFLOW_TOLERANCE times int |u| ds over it
INFLOW_TOLERANCE = 1e-9


def scalar(value, name, *, positive):
    """A finite real scalar, > 0 (positive) or >= 0."""
    if is_live(value):
        raise TypeError(f"{name}: galerkin.viscoelastic_flow2d takes NumPy values only")
    refuse_text(name, value)
    v = finite_scalar(value, name)
    if positive and not v > 0:
        raise ValueError(f"{name} must be a finite real scalar > 0")
    if not positive and not v >= 0:
        raise ValueError(f"{name} must be a finite real scalar >= 0")
    return v


def model(value, classes):
    """The model record, one of ``classes`` (galerkin.viscoelastic_flow2d's OldroydB and Giesekus)."""
    if not isinstance(value, classes):
        raise ValueError("model must be a galerkin.viscoelastic_flow2d.OldroydB or Giesekus record (one model on the whole "
                         "mesh)")
    return value


def options(element_order, coordinate_system):
    if coordinate_system == "axisymmetric":
        raise ValueError("coordinate_system='axisymmetric' is not offered by galerkin.viscoelastic_flow2d (planar flow per "
                         "metre of depth only): the hoop terms of the conformation equation are not implemented")
    if coordinate_system != "cartesian":
        raise ValueError("coordinate_system must be 'cartesian'")
    if isinstance(element_order, bool) or element_order != 2:
        raise ValueError("element_order must be 2 (Taylor–Hood P2 velocity, P1 pressure and conformation)")


def conformation_values(value, x, y, name):
    """(K, 2, 2) symmetric positive definite conformations at the points (x, y): a constant 2x2 matrix or a
    callback (x, y) -> (K, 2, 2), dimensionless. Refuses non-finite, non-symmetric and not positive definite values."""
    refuse_text(name, value)
    if is_live(value):
        raise TypeError(f"{name}: galerkin.viscoelastic_flow2d takes NumPy values only")
    if callable(value):
        out = np.asarray(value(np.asarray(x, dtype=float), np.asarray(y, dtype=float)))
        if out.shape != (len(x), 2, 2):
            raise ValueError(f"{name} must return an array of shape ({len(x)}, 2, 2) for {len(x)} points, "
                             f"got {out.shape}")
    else:
        out = np.asarray(value)
        if out.shape != (2, 2):
            raise ValueError(f"{name} must be a 2x2 matrix or a callback (x, y) -> (K, 2, 2), got shape {out.shape}")
        out = np.broadcast_to(out, (len(x), 2, 2))
    if out.dtype.kind not in "iuf":
        raise ValueError(f"{name} must hold real numbers")
    out = np.array(out, dtype=float)
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{name} must be finite")
    skew = np.abs(out[:, 0, 1] - out[:, 1, 0])
    if np.any(skew > SYMMETRY_TOLERANCE * np.max(np.abs(out), axis=(1, 2))):
        raise ValueError(f"{name} must be symmetric")
    out[:, 0, 1] = out[:, 1, 0] = 0.5 * (out[:, 0, 1] + out[:, 1, 0])
    det = out[:, 0, 0] * out[:, 1, 1] - out[:, 0, 1] ** 2
    if not (np.all(out[:, 0, 0] > 0) and np.all(det > 0)):
        raise ValueError(f"{name} must be positive definite (a conformation tensor)")
    return out


_GAUSS_S, _GAUSS_W = np.polynomial.legendre.leggauss(5)
_GAUSS_S, _GAUSS_W = (_GAUSS_S + 1) / 2, _GAUSS_W / 2


def edge_trace(values_a, values_b, values_mid):
    """The P2 trace of an edge field at the 5 Gauss points of edge_trace_points, (E, 5, 2), from its values at the
    two vertices and the midpoint, (E, 2) each."""
    s = _GAUSS_S[None, :, None]
    return ((1 - s) * (1 - 2 * s) * values_a[:, None] + s * (2 * s - 1) * values_b[:, None]
            + 4 * s * (1 - s) * values_mid[:, None])


def edge_trace_points():
    """The 5 Gauss points of edge_trace as edge parameters s in (0, 1)."""
    return _GAUSS_S.copy()


def _edge_inflow(problem, edges):
    """(E,) bool: the edges whose prescribed velocity carries net inflow, int u . n ds < -INFLOW_TOLERANCE int |u| ds
    (n the outward normal), by the 5-point Gauss rule on the P2 trace (vertices and midpoint). A wall that slides
    along itself carries no net flux and is no inflow, whatever the rounding of u . n; an inflow that vanishes at
    the vertices is still seen."""
    p = problem.coords[:problem.n1]
    d = p[edges[:, 1]] - p[edges[:, 0]]
    length = np.hypot(d[:, 0], d[:, 1])
    normal = np.column_stack([d[:, 1], -d[:, 0]]) / length[:, None]     # outward: the domain is on the left of a -> b
    held = problem.held
    mid = [problem.space.edge_dof[(min(a, b), max(a, b))] for a, b in edges.tolist()]
    u = edge_trace(np.array([held[n] for n in edges[:, 0].tolist()]),
                   np.array([held[n] for n in edges[:, 1].tolist()]), np.array([held[n] for n in mid]))
    un = np.einsum("bsc,bc->bs", u, normal)
    flux = length * (un @ _GAUSS_W)
    scale = length * (np.hypot(u[..., 0], u[..., 1]) @ _GAUSS_W)
    return flux < -INFLOW_TOLERANCE * scale


def inflow_tags(problem, prescribed):
    """The prescribed-velocity tags with an inflow edge (net inflow through it, _edge_inflow), in the given order."""
    if not prescribed:
        return []
    out = []
    for tag in prescribed:
        edges = problem.tag_edges(tag, "prescribed_velocity")
        if len(edges) and np.any(_edge_inflow(problem, edges)):
            out.append(tag)
    return out


def inflow(problem, prescribed, inflow_conformation):
    """{tag: (vertices, (K, 2, 2) conformations)} for every inflow tag, the vertices those of its inflow edges only
    (a wall or outflow edge in the same tag is not held); refuses a missing inflow tag, a tag without inflow, values
    that are not conformations, and a vertex that two inflow tags hold at different conformations."""
    tags = inflow_tags(problem, prescribed)
    given = {} if inflow_conformation is None else inflow_conformation
    if not isinstance(given, Mapping):
        raise ValueError("inflow_conformation must map boundary tags to conformations (2x2 or a callback)")
    missing = [t for t in tags if t not in given]
    if missing:
        raise ValueError(f"inflow_conformation is required on every prescribed-velocity tag with inflow; missing: "
                         f"{', '.join(repr(t) for t in missing)} (galerkin.viscoelastic_flow2d.channel_inflow_conformation "
                         "gives the fully developed channel value)")
    extra = [t for t in given if t not in tags]
    if extra:
        raise ValueError(f"inflow_conformation tag {extra[0]!r} is not a prescribed-velocity tag with inflow "
                         "(no edge of it carries net inflow)")
    p = problem.coords[:problem.n1]
    out = {}
    for tag in tags:
        edges = problem.tag_edges(tag, "inflow_conformation")
        vertices = np.unique(edges[_edge_inflow(problem, edges)].ravel())      # the inflow edges' vertices only
        out[tag] = (vertices, conformation_values(given[tag], p[vertices, 0], p[vertices, 1],
                                                  f"inflow_conformation[{tag!r}]"))
    _refuse_conflicts(out, p)
    return out


def _refuse_conflicts(out, p):
    """Refuses a vertex held by two inflow tags at conformations that differ by more than SYMMETRY_TOLERANCE times
    the larger norm, naming both tags and the vertex."""
    held = {}
    for tag, (vertices, values) in out.items():
        for v, c in zip(vertices.tolist(), values):
            if v not in held:
                held[v] = (tag, c)
                continue
            first, c0 = held[v]
            if np.max(np.abs(c - c0)) > SYMMETRY_TOLERANCE * max(np.max(np.abs(c)), np.max(np.abs(c0))):
                raise ValueError(f"inflow_conformation tags {first!r} and {tag!r} share the vertex {v} at "
                                 f"{p[v].tolist()} with different conformations ({c0.tolist()} and {c.tolist()}); "
                                 "give them one value there")


def prepare(mesh, *, model_record, model_classes, solvent_viscosity, mass_density, prescribed_velocity, traction,
            body_force_density, inflow_conformation, element_order, coordinate_system):
    """Every input check, in the order of the registration; returns (problem, model, eta_s, rho, inflow). The problem
    is galerkin._navier_stokes_common.NavierStokes with unit viscosity (its A is int 2 eps(u):eps(v)) and the mass
    density rho."""
    _stokes.refuse(prescribed_velocity=prescribed_velocity, traction=traction,
                   body_force_density=body_force_density)
    options(element_order, coordinate_system)
    record = model(model_record, model_classes)
    eta_s = scalar(solvent_viscosity, "solvent_viscosity", positive=True)
    rho = scalar(mass_density, "mass_density", positive=False)
    problem = _ns_common.NavierStokes(mesh, rho, 1.0, prescribed_velocity, traction, body_force_density)
    return problem, record, eta_s, rho, inflow(problem, prescribed_velocity, inflow_conformation)
