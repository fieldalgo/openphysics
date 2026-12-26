# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady isotropic electric conduction; see electric_steady2d.md for SI contracts.

Electrical conductivity (scalar or region table), prescribed and reference
potentials and the inward current density may be JAX or PyTorch values
(callbacks may return them); the result arrays are then in that library and
carry derivatives. NumPy inputs compute exactly as before.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from .materials import region_property, element_values
from .mesh import Mesh
from .coupling import Field
from .core import forms, kernels
from .core.backend import Backend, backend_of, is_live, lift, live_namespace, scatter_add, to_numpy
from .core.boundary import scalar_boundary_samples
from .core.checks import readonly_copy, real_value
from .core.triangles import triangle_geometry
from ._potential_differences import Stiffness, linear_basis_gradients, local_gradient, solve_in_parts
from ._public import ResultSurface, outward_from_inward, refuse_text

# Public names. Internal: solve_steady_electric_outward, the outward-form body that galerkin's own callers
# use (outside __all__).
__all__ = ["ElementConductivity", "SteadyElectricResult", "solve_steady_electric"]


_MESH_MISMATCH = "element conductivity mesh geometry, ordering or regions do not match"


@dataclass(frozen=True, init=False)
class ElementConductivity:
    """Positive finite element S/m bound to an exact mesh geometry and order.

    The values are held in an element ``galerkin.coupling.Field`` in S/m.
    """
    _field: Field

    def __init__(self, mesh, values):
        if not isinstance(mesh, Mesh):                    # a triangle mesh: a Field also takes tetrahedra
            raise ValueError("mesh must be a galerkin.mesh.Mesh")
        field = Field(mesh, values, location="element", unit="S/m", name="element conductivity")
        if np.any(field.values <= 0):
            raise ValueError("element conductivity must be strictly positive")
        object.__setattr__(self, "_field", field)

    @property
    def values(self):
        return self._field.values

    def on_mesh(self, mesh):
        return self._field.on_mesh(mesh, message=_MESH_MISMATCH)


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


@dataclass(frozen=True)
class SteadyElectricResult(ResultSurface):
    """A planar steady electric result: nodal volts, element V/m, A/m^2 and W/m^3;
    nodal and integrated rates are per metre of depth.

    Fields: electric_potential (N,) V; electric_field (M,2) V/m, current_density
    (M,2) A/m^2, electrical_conductivity (M,) S/m and joule_power_density (M,)
    W/m^3 per element; generated_heat_rate_per_depth (N,) W/m, the nodal Joule
    load; joule_power_per_depth, the dissipated power in W/m; the nodal currents
    in A/m: reaction_current_per_depth (injected at physical voltage nodes only,
    never gauges), outward_prescribed_current_per_depth (the prescribed current
    leaving the body) and residual_current_per_depth; and
    inward_electric_power_per_depth, the supplied power in W/m. Arrays are
    independent read-only snapshots in the returned mesh's order. ``.units`` maps
    every quantity field to its SI unit.
    """
    mesh: Mesh
    electric_potential: np.ndarray
    electric_field: np.ndarray
    current_density: np.ndarray
    electrical_conductivity: np.ndarray
    joule_power_density: np.ndarray
    generated_heat_rate_per_depth: np.ndarray
    joule_power_per_depth: float
    reaction_current_per_depth: np.ndarray
    outward_prescribed_current_per_depth: np.ndarray
    residual_current_per_depth: np.ndarray
    inward_electric_power_per_depth: float

    BASIS = "planar"
    UNITS = MappingProxyType({
        "electric_potential": "V", "electric_field": "V/m", "current_density": "A/m^2",
        "electrical_conductivity": "S/m", "joule_power_density": "W/m^3", "generated_heat_rate_per_depth": "W/m",
        "joule_power_per_depth": "W/m", "reaction_current_per_depth": "A/m",
        "outward_prescribed_current_per_depth": "A/m", "residual_current_per_depth": "A/m",
        "inward_electric_power_per_depth": "W/m"})


def _potentials(data, n, name, boundary=None):
    if not isinstance(data, Mapping):
        raise ValueError(f"{name} must map node indices to scalar volts")
    out = {}
    for node, value in data.items():
        if (isinstance(node, (bool, np.bool_))
                or not isinstance(node, (int, np.integer)) or not 0 <= node < n):
            raise ValueError(f"{name} node indices must be integers within the mesh")
        if boundary is not None and node not in boundary:
            raise ValueError(f"{name} node must lie on the exterior mesh boundary")
        v = real_value(value, name)
        if tuple(v.shape) != ():
            raise ValueError(f"{name} values must be scalar volts")
        out[int(node)] = v if is_live(v) else float(v)
    return out


def _frozen(value):
    """A read-only NumPy copy; a JAX or PyTorch result is returned as it is."""
    return value if is_live(value) else readonly_copy(value)


def solve_steady_electric(mesh, *, electrical_conductivity, prescribed_electric_potential,
                          inward_current_density=None, reference_electric_potential=None, motion=None):
    """Solve div(-sigma grad V)=0 on a conforming 2D P1 mesh in metres, in SI.

    electrical_conductivity: positive scalar, exact region-name table or
        mesh-bound ElementConductivity, S/m. Bare element arrays remain invalid.
    prescribed_electric_potential: exterior node -> scalar potential in V.
    inward_current_density: edge tag -> the normal current density entering the
        body in A/m^2 (positive in), a scalar or a callback(position,
        outward_normal) -> (Q,). Unspecified edges are insulated.
    reference_electric_potential: node -> volts, exactly one gauge per component
        without a prescribed potential. Each such component must have zero net
        imposed current to 1e-12 relative to integral(abs(J.n)); incompatible data
        is never repaired.
    motion: galerkin.shape.MeshMotion(design_velocity, t) solves on the nodes
        X0 + t*design_velocity and every result carries the derivative with respect
        to the JAX or PyTorch scalar t (a shape derivative); see
        docs/packages/galerkin/shape_derivative.md.

    Returns a SteadyElectricResult (planar: nodal currents and powers per metre of
    depth). A str for a quantity raises TypeError (SI numbers only). The inward
    current density is negated once, as 0.0 - x (a callback's checked float result
    likewise), and the outward-form solve runs exactly as before; see
    galerkin._public.
    """
    outward_current = outward_from_inward(inward_current_density, "inward_current_density")  # non-mapping: ValueError
    for name, value in (("electrical_conductivity", electrical_conductivity),
                        ("prescribed_electric_potential", prescribed_electric_potential),
                        ("inward_current_density", inward_current_density),
                        ("reference_electric_potential", reference_electric_potential)):
        refuse_text(name, value)
    return solve_steady_electric_outward(mesh, conductivity=electrical_conductivity,
                                         dirichlet=prescribed_electric_potential, outward_current=outward_current,
                                         reference_potential=reference_electric_potential, motion=motion)


def solve_steady_electric_outward(mesh, *, conductivity, dirichlet, outward_current=None,
                                  reference_potential=None, motion=None):
    """Solve div(-sigma grad V)=0 on a conforming 2D P1 mesh in metres (the outward form).

    The body of solve_steady_electric before the galerkin step, for galerkin's own callers.

    conductivity: positive scalar, exact region-name table or mesh-bound
        ElementConductivity, S/m. Bare element arrays remain invalid.
    dirichlet: exterior node -> scalar voltage in V.
    outward_current: edge tag -> scalar J.n in A/m², or callback
        (points_m, outward_normals) -> (Q,). Unspecified edges are insulated.
    reference_potential: node -> volts, exactly one gauge per component without
        Dirichlet support. Each such component must have zero net imposed current
        to 1e-12 relative to integral(abs(J.n)); incompatible data is never repaired.
    motion: galerkin.shape.MeshMotion(design_velocity, t) solves on the nodes
        X0 + t*design_velocity and every result carries the derivative with respect
        to the JAX or PyTorch scalar t (a shape derivative); see
        docs/packages/galerkin/shape_derivative.md.
    """
    if motion is not None:
        from ._moving import solve_steady_electric_moving
        return solve_steady_electric_moving(mesh, motion, electrical_conductivity=conductivity,
                                            prescribed_electric_potential=dirichlet,
                                            outward_current_density=outward_current,
                                            reference_electric_potential=reference_potential)
    p, t, area, boundary, count, labels = triangle_geometry(mesh)
    sigma = (conductivity.on_mesh(mesh) if isinstance(conductivity, ElementConductivity)
             else region_property(mesh, conductivity, "electrical_conductivity", positive=True, live=True))
    sigma = element_values(mesh, sigma)
    prescribed = _potentials(dirichlet, len(p), "prescribed_electric_potential", boundary)
    gauges = _potentials({} if reference_potential is None else reference_potential,
                         len(p), "reference_electric_potential")
    anchored = np.zeros(count, dtype=bool)
    offsets = [0.0]*count
    for node, value in prescribed.items():
        if not anchored[labels[node]]:
            offsets[labels[node]] = value
            anchored[labels[node]] = True
    # Only physical voltage constraints exclude natural edges; gauges do not.
    samples = scalar_boundary_samples(mesh, p, t, prescribed, outward_current, None, live=True,
                                      flux_name="inward_current_density",
                                      prescribed_name="prescribed_electric_potential")
    xp = live_namespace(sigma, *prescribed.values(), *gauges.values(), *(s[4][0] for s in samples))
    outward = lift(xp, np.zeros(len(p)))
    absolute_current = np.zeros(count)
    for _, edges, shape, weights, values in samples:
        local = xp.einsum("eq,qa,eq->ea", *(lift(xp, a) for a in (weights, shape, values[0])))
        outward = scatter_add(xp, len(p), edges.ravel(), xp.reshape(local, (-1,)), base=outward)
        np.add.at(absolute_current, labels[edges[:, 0]],
                  np.sum(weights*np.abs(to_numpy(values[0])), axis=1))
    outward_numbers = to_numpy(outward)
    if not np.all(np.isfinite(outward_numbers)) or not np.all(np.isfinite(absolute_current)):
        raise ValueError("assembled current exceeds floating-point range")
    for component in range(count):
        selected = [node for node in gauges if labels[node] == component]
        if anchored[component]:
            if selected:
                raise ValueError("reference_electric_potential is unnecessary on a component with a "
                                 "prescribed_electric_potential")
        else:
            net = np.sum(outward_numbers[labels == component])
            if abs(net) > 1e-12*absolute_current[component]:
                raise ValueError(f"incompatible inward_current_density on component {component}: a component "
                                 "without a prescribed_electric_potential needs zero net current")
            if len(selected) != 1:
                raise ValueError("exactly one reference_electric_potential node is required per component "
                                 "without a prescribed_electric_potential")
            offsets[component] = gauges[selected[0]]
    if any(is_live(o) for o in offsets):
        offsets = xp.stack([lift(xp, o, xp.float64) for o in offsets])
    else:
        offsets = lift(xp, np.array(offsets, dtype=float))
    sigma = lift(xp, sigma)
    cells = np.asarray(mesh.triangles)
    stiffness = Stiffness(forms.matrix(cells, cells, kernels.p1_stiffness(mesh, sigma), (len(p), len(p))),
                          what="electric")
    bc = {(node,): value-offsets[labels[node]]
          for node, value in (prescribed | gauges).items()}
    try:
        parts, residual, numbers, held = solve_in_parts(stiffness, xp, -outward, bc, {})
    except (RuntimeError, ValueError) as exc:
        raise ValueError("singular or ill-conditioned electric system") from exc
    increment = parts[0]+parts[1]
    potential = increment+offsets[labels]
    fixed = np.array(sorted(prescribed), dtype=int)
    free = np.setdiff1d(np.arange(len(p)), fixed)  # Includes gauges: no hidden current.
    increment_numbers, residual_numbers = to_numpy(increment), to_numpy(residual)
    # The size of the current itself: smaller than |K| |V|, which grows with the conductivity whatever the current.
    scale = max(np.max(stiffness.magnitude(numbers)+abs(outward_numbers)), np.finfo(float).tiny)
    if not np.all(np.isfinite(to_numpy(potential))) or not np.all(np.isfinite(residual_numbers)):
        raise ValueError("nonfinite electric solution or residual")
    if any(increment_numbers[node] != value for (node,), value in held.items()):
        raise ValueError("electric solve moved a prescribed potential")
    if len(free) and np.max(abs(residual_numbers[free])) > 1e-10*scale:
        raise ValueError("electric solve failed the normalized free residual tolerance")
    reaction = np.zeros(len(p))
    reaction[fixed] = residual_numbers[fixed]
    for component in range(count):
        nodes = labels == component
        balance_scale = max(np.sum(abs(reaction[nodes])+abs(outward_numbers[nodes])),
                            np.finfo(float).tiny)
        if abs(np.sum(reaction[nodes]-outward_numbers[nodes])) > 1e-10*balance_scale:
            raise ValueError("electric solve failed component current balance")
    if is_live(residual):
        reaction = scatter_add(xp, len(p), fixed, residual[fixed])
    electric = -local_gradient(linear_basis_gradients(mesh), cells, parts)
    current, heat, element_load = kernels.p1_joule(mesh, sigma, electric)
    load = forms.vector(cells, element_load, len(p), order="columns")
    power = lift(xp, area)@heat
    supplied = increment@(reaction-outward)
    if backend_of(xp) is Backend.NUMPY:
        power, supplied = float(power), float(supplied)
    power_number, supplied_number = float(to_numpy(power)), float(to_numpy(supplied))
    if not all(np.all(np.isfinite(to_numpy(v))) for v in (electric, current, heat, load, power, supplied)):
        raise ValueError("electric fields or Joule power exceed floating-point range")
    if abs(power_number-supplied_number) > 1e-10*max(abs(power_number), abs(supplied_number), np.finfo(float).tiny):
        raise ValueError("electric solve failed discrete power balance")
    return SteadyElectricResult(
        _snapshot(mesh), *map(_frozen, (potential, electric, current, sigma, heat, load)),
        power, *map(_frozen, (reaction, outward, residual)), supplied)
