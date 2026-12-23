# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shared material inputs for tetrahedral heat, elasticity and DC solvers."""
from collections.abc import Mapping

import numpy as np

from ._public import refuse_text
from .core.checks import contains_live, finite_scalar, positive_real, real_array
from .core.materials import evaluate_conductivity
from .mesh3d import Mesh3D
from ._wording import told_apart


def refuse_live_3d(value, name):
    if contains_live(value) or (isinstance(value, Mapping)
                                and any(contains_live(v) for v in value.values())):
        raise TypeError(f"{name}: this solver runs on NumPy and carries no derivative; "
                        "pass NumPy numbers")


def region_property(mesh, value, label, *, positive, elements=False):
    """(T,) float array from a scalar or {region name: scalar}; with ``elements`` also from a (T,) array in
    tetrahedron order (a property evaluated per tetrahedron, such as at its mean temperature)."""
    refuse_live_3d(value, label)
    if elements and isinstance(value, np.ndarray) and value.ndim == 1:
        values = np.array(value, dtype=float)
        if values.shape != (mesh.num_tets,) or not np.all(np.isfinite(values)):
            raise ValueError(f"{label} per tetrahedron must be finite with shape ({mesh.num_tets},)")
        if positive and np.any(values <= 0):
            raise ValueError(f"{label} must be > 0 on every tetrahedron")
        return values
    if isinstance(value, Mapping):
        if mesh.regions is None or mesh.region_names is None:
            raise ValueError(f"{label} per region needs mesh.regions and mesh.region_names")
        names = list(mesh.region_names)
        unknown = [k for k in value if k not in names]
        missing = [n for n in names if n not in value]
        if unknown or missing:
            raise ValueError(f"{label} regions must match mesh.region_names exactly; "
                             f"missing {missing}, unknown {unknown}")
        table = [finite_scalar(value[n], f"{label}[{n!r}]") for n in names]
        if positive and any(v <= 0 for v in table):
            raise ValueError(f"{label} must be > 0 in every region")
        return mesh.by_region(np.asarray(table, dtype=float))
    scalar = finite_scalar(value, label)
    if positive and scalar <= 0:
        raise ValueError(f"{label} must be a finite scalar > 0")
    return np.full(mesh.num_tets, scalar)


#: how far a conductivity tensor may be from its transpose, of its largest entry: rounding (as homogenize_conductivity)
SYMMETRY_TOLERANCE = 1e-12
#: a smallest eigenvalue up to this share of the largest entry is not told from 0: turning a tensor with a zero
#: principal value leaves one of a few 1e-16, of either sign
DEFINITE_TOLERANCE = 1e-12


def has_tensor(value):
    """Whether ``value``, or an entry of its region table, is a matrix: the tensor path of the 3D heat solves. Every
    other value, a wrong one too, takes the scalar path."""
    entries = value.values() if isinstance(value, Mapping) else (value,)
    return any(isinstance(entry, (list, tuple, np.ndarray)) and np.ndim(np.asarray(entry, dtype=object)) == 2
               or getattr(entry, "ndim", 0) == 2 for entry in entries)


def refuse_tensor(value, label, taker):
    """Refuse a tensor by name in a solve that takes scalars only."""
    if has_tensor(value):
        raise ValueError(f"{taker} takes a scalar {label} (alone or per region), not a tensor; solve_steady_heat_3d and "
                         "solve_transient_heat_3d take (3, 3) tensors")


def refuse_with_tensor(solve, options, conductivity):
    """Refuse the options a tensor conductivity is not taken with, and a conductivity model beside it."""
    from ._conductivity_law import has_model
    given = [name for name, value in options.items() if value is not None]
    if has_model(conductivity):
        given.append("a ThermalConductivityModel in another region")
    if given:
        raise ValueError(f"{solve}: a tensor thermal_conductivity is not taken with {', '.join(given)}")


def positive_tensor(value, label, unit):
    """One checked (3, 3) tensor: finite, symmetric to ``SYMMETRY_TOLERANCE`` and positive definite. The rounding
    asymmetry is averaged out."""
    tensor = real_array(value, label)
    if tensor.shape != (3, 3):
        raise ValueError(f"{label} must be a scalar or have shape (3, 3), got {tensor.shape}")
    if not np.isfinite(tensor).all():
        raise ValueError(f"{label} must contain finite values")
    size = float(np.max(np.abs(tensor)))
    gap = np.abs(tensor - tensor.T)
    if np.max(gap) > SYMMETRY_TOLERANCE * size:
        row, column = np.unravel_index(int(np.argmax(gap)), (3, 3))
        told = told_apart(tensor[row, column], tensor[column, row])
        raise ValueError(f"{label} must be symmetric: entry ({row}, {column}) is {told[0]} {unit} and "
                         f"({column}, {row}) is {told[1]} {unit}")
    tensor = tensor / 2 + tensor.T / 2
    lowest = float(np.linalg.eigvalsh(tensor / (size or 1.0))[0])
    if not lowest > DEFINITE_TOLERANCE:
        raise ValueError(f"{label} must be positive definite: its smallest eigenvalue is {lowest * size:.6g} {unit}, not "
                         f"above {DEFINITE_TOLERANCE:g} of its largest entry")
    return tensor


def conductivity_property(mesh, value, label="thermal_conductivity"):
    """``region_property`` of a positive conductivity, or (T, 3, 3) when ``has_tensor(value)``: one tensor, or a region
    table of tensors and scalars (a scalar k is k I)."""
    if not has_tensor(value):
        for where, entry in ([(f"{label}[{name!r}]", v) for name, v in value.items()] if isinstance(value, Mapping)
                             else [(label, value)]):
            if isinstance(entry, (list, tuple, np.ndarray)) and len(np.shape(entry)) == 1 and len(entry) == 3:
                raise ValueError(f"{where} is one number or a symmetric (3, 3) tensor, not three values; "
                                 "galerkin.anisotropic_material.principal_tensor(principal_values=...) makes the tensor from "
                                 "the values along three axes")
        return region_property(mesh, value, label, positive=True)
    refuse_live_3d(value, label)

    def one(entry, where):
        if np.ndim(entry) == 0:
            scalar = finite_scalar(entry, where)
            if scalar <= 0:
                raise ValueError(f"{where} must be > 0")
            return scalar * np.eye(3)
        return positive_tensor(entry, where, "W/(m K)")

    if not isinstance(value, Mapping):
        return np.broadcast_to(one(value, label), (mesh.num_tets, 3, 3))
    region_property(mesh, dict.fromkeys(value, 1.0), label, positive=True)       # the names
    return mesh.by_region(np.stack([one(value[n], f"{label}[{n!r}]") for n in mesh.region_names]))


def conductivity_level(k):
    """The scalar that groups regions of equal conductivity: k, or a tensor's largest eigenvalue."""
    return k if k.ndim == 1 else np.linalg.eigvalsh(k)[:, -1]


def conduction_flux(k, gradient):
    """-k grad T per tetrahedron, (T, 3)."""
    return -k[:, None] * gradient if k.ndim == 1 else -np.einsum("tde,te->td", k, gradient)


def _region_names(mesh, values):
    names = mesh.region_names
    if names is None or mesh.regions is None:
        raise ValueError("electrical_conductivity by region requires named tetrahedral regions")
    if set(values) != set(names):
        raise ValueError("electrical_conductivity keys must match mesh.region_names exactly")
    return names


def element_conductivity(mesh, values):
    name = "electrical_conductivity"
    if isinstance(values, Mapping):
        names = _region_names(mesh, values)
        return mesh.by_region([positive_real(values[key], f"{name}[{key!r}]") for key in names])
    if isinstance(values, (list, tuple, np.ndarray)):
        sigma = real_array(values, name)
        if sigma.shape != (mesh.num_tets,) or np.any(sigma <= 0):
            raise ValueError(f"{name} must have shape (T,) and contain positive values")
        return sigma
    return np.full(mesh.num_tets, positive_real(values, name))


def conductivity_at_temperature(mesh, electrical_conductivity, temperature):
    """Evaluate the DC material law on the tetrahedral means of nodal Kelvin values."""
    from .temperature_joule_heating import ConductivityModel

    refuse_text("electrical_conductivity", electrical_conductivity)
    refuse_text("temperature", temperature)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("conductivity evaluation takes a galerkin.Mesh3D")
    nodal = real_array(temperature, "temperature")
    if nodal.shape != (mesh.num_nodes,) or np.any(nodal < 0):
        raise ValueError("temperature must have shape (N,) and contain nonnegative Kelvin values")
    material = electrical_conductivity
    if isinstance(material, Mapping):
        names = _region_names(mesh, material)
        groups = ((name, mesh.regions == i, material[name]) for i, name in enumerate(names))
    else:
        groups = (("all", slice(None), material),)

    sigma = np.empty(mesh.num_tets)
    for name, cells, law in groups:
        if not isinstance(law, ConductivityModel):
            sigma[cells] = positive_real(law, f"electrical_conductivity[{name!r}]")
            continue
        values = nodal[mesh.tets[cells]]
        if not values.size:
            continue
        lo, hi = law.temperature_range
        if np.any((values < lo) | (values > hi)):
            raise ValueError(f"material {name!r}: temperature [{values.min()}, {values.max()}] K "
                             f"outside [{lo}, {hi}] K")
        sigma[cells] = evaluate_conductivity(law, np.sum(values / 4., axis=1), name)
    return sigma
