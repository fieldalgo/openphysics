# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Select the displacement space for static and prescribed-temperature solids."""
import numpy as np

from . import _anisotropic3d, _elasticity3d
from ._quadratic_elasticity3d import CurvedEquilibrium, QuadraticEquilibrium
from ._tetra_materials import region_property
from .core.checks import finite_scalar, real_array
from .curved_mesh3d import CurvedMesh3D
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

#: the ten-node meshes: one numbering, straight or curved edges
TEN_NODE = (QuadraticMesh3D, CurvedMesh3D)


def equilibrium(mesh, *, correction=False, **options):
    """The operator of ``mesh``. ``correction`` asks four-node tetrahedra for the one correction against the element
    stresses' residual that ten-node elements and bonded solids always take; there it changes nothing."""
    if isinstance(mesh, QuadraticMesh3D):
        return QuadraticEquilibrium(mesh, **options)
    if isinstance(mesh, CurvedMesh3D):
        return CurvedEquilibrium(mesh, **options)
    return _elasticity3d.ElasticEquilibrium(mesh, correction=correction, **options)


def factorization_question(mesh, value):
    """``{"before_factorization": value}`` for the operator of ten-node elements, or ``{}`` for None; ValueError on others."""
    if _elasticity3d.before_factorization_option(value) is None:
        return {}
    if not isinstance(mesh, TEN_NODE):
        raise ValueError("before_factorization is for ten-node tetrahedra (QuadraticMesh3D or CurvedMesh3D)")
    return {"before_factorization": value}


def temperature_field(mesh, temperature, time_count=None):
    if not isinstance(mesh, (Mesh3D, *TEN_NODE)):
        raise TypeError("3D thermoelasticity requires a Mesh3D, QuadraticMesh3D or CurvedMesh3D")
    counts = (mesh.num_nodes,)
    if isinstance(mesh, TEN_NODE):
        counts = (mesh.linear_mesh.num_nodes, mesh.num_nodes)
    prefix = () if time_count is None else (time_count,)
    shapes = [prefix + (count,) for count in counts]
    nodal = real_array(temperature, "temperature")
    if nodal.shape not in shapes:
        expected = " or ".join(map(str, shapes))
        raise ValueError(f"temperature must have shape {expected} in mesh node order")
    if np.any(nodal < 0):
        raise ValueError("temperature must be nonnegative in K")
    return nodal


def thermoelastic_snapshots(mesh, temperatures, *, stress_free_temperature, linear_expansion_coefficient,
                            thermal_strain=None, **options):
    reference, alpha, given = thermal_inputs(mesh, stress_free_temperature, linear_expansion_coefficient,
                                             thermal_strain, options.get("elasticity_tensor") is not None)
    system = equilibrium(mesh, **options)
    for nodal in temperatures:
        yield thermal_fields(system, mesh, nodal, reference, alpha, given)


def thermal_inputs(mesh, stress_free_temperature, linear_expansion_coefficient, thermal_strain, anisotropic=False):
    """``(reference, alpha, given)``: the checked reference temperature, expansion per tetrahedron and thermal
    strain per tetrahedron (None without one), read-only; the last two (T, 6) for an anisotropic solid."""
    quadratic = isinstance(mesh, TEN_NODE)
    linear = mesh.linear_mesh if quadratic else mesh
    reference = finite_scalar(stress_free_temperature, "stress_free_temperature")
    if reference < 0:
        raise ValueError("stress_free_temperature must be nonnegative in K")
    if anisotropic:
        if thermal_strain is not None and quadratic:
            raise ValueError("thermal_strain per tetrahedron applies to linear tetrahedra")
        alpha = _anisotropic3d.expansion_table(linear, linear_expansion_coefficient)
        return reference, alpha, None if thermal_strain is None else _anisotropic3d.given_strain(linear, thermal_strain)
    if _anisotropic3d.is_directional(linear_expansion_coefficient):
        raise ValueError("linear_expansion_coefficient by component needs elasticity_tensor: for an isotropic "
                         "stiffness pass galerkin.anisotropic_material.isotropic_elasticity_tensor(...) instead of "
                         "youngs_modulus and poisson_ratio")
    alpha = region_property(linear, linear_expansion_coefficient, "linear_expansion_coefficient", positive=False)
    alpha.flags.writeable = False
    given = None
    if thermal_strain is not None:
        if quadratic:
            raise ValueError("thermal_strain per tetrahedron applies to linear tetrahedra")
        given = np.array(thermal_strain, dtype=float)
        if given.shape != (linear.num_tets,) or not np.all(np.isfinite(given)):
            raise ValueError(f"thermal_strain must be finite with shape ({linear.num_tets},)")
        given.flags.writeable = False
    return reference, alpha, given


def free_strain(system, mesh, delta, coefficient):
    """Free strain of a nodal change ``delta`` in ``system``'s form: the element means of linear tetrahedra, (T,) or
    (T, 6), or the values at the ten nodes of quadratic ones."""
    if isinstance(mesh, TEN_NODE):
        return system.bulk.thermal_strain(delta, coefficient)
    with np.errstate(over="ignore", invalid="ignore"):
        mean = np.sum(delta[mesh.tets] / 4., axis=1)
        strain = coefficient * (mean if coefficient.ndim == 1 else mean[:, None])
    if not np.isfinite(strain).all():
        raise ValueError("thermal expansion strain exceeds floating-point range")
    return strain


def thermal_fields(system, mesh, nodal, reference, alpha, given):
    """The fields of ``system`` (an equilibrium of ``mesh``) at the nodal temperatures ``nodal``."""
    delta = nodal - reference
    delta.flags.writeable = False
    if given is not None:
        return system.fields(given, expansion=given)        # the section stress uses the given strain, not alpha
    return system.fields(free_strain(system, mesh, delta, alpha), temperature_delta=delta, expansion=alpha)
