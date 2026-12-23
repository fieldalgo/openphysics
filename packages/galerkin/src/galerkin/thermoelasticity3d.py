# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small-strain thermoelasticity, isotropic or anisotropic, from prescribed Mesh3D temperatures."""
from ._public import refuse_tagged_text, refuse_text
from . import _elasticity3d, _solid_elasticity3d
from .elasticity3d import Elasticity3DResult
from .mesh3d import Mesh3D
from .curved_mesh3d import CurvedMesh3D
from .quadratic_mesh3d import QuadraticMesh3D
from .slender_solid3d import warn_slender_solids

__all__ = ["ThermoelasticOperator3D", "solve_thermoelasticity_3d"]


def solve_thermoelasticity_3d(
    mesh, *, temperature, stress_free_temperature, linear_expansion_coefficient,
    youngs_modulus=None, poisson_ratio=None, elasticity_tensor=None, prescribed_displacement,
    body_force_density=None, traction=None,
    bonded_interfaces=None, interface_normal_stiffness=None, interface_tangential_stiffness=None,
    preconditioner="diagonal", direct_fallback=True, thermal_strain=None, correction=False,
):
    """Solve the 3D elastic problem with isotropic free expansion on linear or quadratic tetrahedra.

    Temperatures are nonnegative K in mesh node order, with a scalar reference.
    A quadratic solid accepts temperatures on the original vertices or all quadratic nodes.
    Expansion (1/K), Young's modulus (Pa) and Poisson's ratio can be scalars or
    tables keyed by material region name. The elastic solver takes component
    displacements in m, body-force densities in N/m³ and total tractions in Pa.
    Its result carries the total strain, physical stress and support reactions.
    bonded_interfaces is a sequence of exterior tag pairs with exactly matching
    triangles and separate node numbers. They share displacement and retain
    their original temperatures. Prescribe each tied displacement component on
    at most one copy. bond_force (N, 3) gives the net force in N on each copy.
    For a finite elastic interface, map the same ordered tag pairs to positive
    normal and tangential stiffnesses in Pa/m. Both copies can be prescribed
    independently. Each triangle uses its undeformed normal.
    preconditioner is "diagonal" (the default) or "amg", as for solve_elasticity_3d: "amg" changes
    only the preconditioner of the iteration above 10,000 free unknowns (pip install "galerkin[amg]");
    with the default direct_fallback=True, which systems are iterated is unchanged. "diagonal_then_amg"
    tries AMG only where the diagonal does not converge, before the direct solve.
    direct_fallback=False changes only a system of more than 10,000 free
    unknowns: it is solved by the iteration alone, whatever its reach from the
    supports, and a system the iteration does not accept (or cannot be given)
    is refused with ValueError instead of being factored.
    Young's modulus and Poisson's ratio may also be (T,) arrays, one value per tetrahedron. On linear
    tetrahedra, thermal_strain ((T,), dimensionless) gives each tetrahedron its isotropic thermal strain
    and replaces expansion times (mean temperature - reference), for an expansion that depends on
    temperature (the integral of an instantaneous coefficient); the temperatures are still checked.
    For an anisotropic solid give elasticity_tensor instead of the two moduli, as for solve_elasticity_3d.
    linear_expansion_coefficient may then also have six components (xx, yy, zz, yz, xz, xy, engineering
    shear, global axes), per region name, or (T, 6); a scalar is an isotropic expansion. thermal_strain
    may be (T,), isotropic, or (T, 6).
    """
    _elasticity3d.preconditioner_option(preconditioner)
    for name, value in (
        ("temperature", temperature), ("stress_free_temperature", stress_free_temperature),
        ("linear_expansion_coefficient", linear_expansion_coefficient),
        ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio), ("elasticity_tensor", elasticity_tensor),
        ("prescribed_displacement", prescribed_displacement), ("body_force_density", body_force_density),
        ("thermal_strain", thermal_strain),
    ):
        refuse_text(name, value)
    refuse_tagged_text("traction", traction)
    nodal = _solid_elasticity3d.temperature_field(mesh, temperature)
    fields, = _solid_elasticity3d.thermoelastic_snapshots(
        mesh, (nodal,), stress_free_temperature=stress_free_temperature,
        linear_expansion_coefficient=linear_expansion_coefficient, thermal_strain=thermal_strain,
        youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, elasticity_tensor=elasticity_tensor,
        prescribed_displacement=prescribed_displacement, body_force_density=body_force_density,
        traction=traction, bonded_interfaces=bonded_interfaces, interface_normal_stiffness=interface_normal_stiffness,
        interface_tangential_stiffness=interface_tangential_stiffness, preconditioner=preconditioner,
        direct_fallback=direct_fallback, correction=correction,
    )
    warn_slender_solids(mesh, prescribed_displacement)
    return Elasticity3DResult(**fields)


class ThermoelasticOperator3D:
    """One elastic operator of ``solve_thermoelasticity_3d`` for several temperature fields.

    The arguments are those of ``solve_thermoelasticity_3d`` without the thermal ones; the operator
    (assembled, its supports checked and, on the direct path, factored) is built once here. ``solve(...)``
    takes ``temperature``, ``stress_free_temperature``, ``linear_expansion_coefficient`` and
    ``thermal_strain`` and returns what ``solve_thermoelasticity_3d`` returns for the same arguments, to the
    last bit: on the direct path every solve uses the one factorization; above 10,000 free unknowns each
    solve is iterated as a new solve would be, and the direct factorization, built at the first solve that
    needs it, is kept for later ones. Use it when only the temperatures (or the thermal strain) change
    between solves, as in a coupled loop or at the saved times of a transient run.
    """

    def __init__(self, mesh, *, youngs_modulus=None, poisson_ratio=None, elasticity_tensor=None,
                 prescribed_displacement, body_force_density=None, traction=None, bonded_interfaces=None, interface_normal_stiffness=None,
                 interface_tangential_stiffness=None, preconditioner="diagonal", direct_fallback=True,
                 correction=False):
        _elasticity3d.preconditioner_option(preconditioner)
        for name, value in (
            ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
            ("elasticity_tensor", elasticity_tensor), ("prescribed_displacement", prescribed_displacement), ("body_force_density", body_force_density),
        ):
            refuse_text(name, value)
        refuse_tagged_text("traction", traction)
        if not isinstance(mesh, (Mesh3D, QuadraticMesh3D, CurvedMesh3D)):
            raise TypeError("3D thermoelasticity requires a Mesh3D, QuadraticMesh3D or CurvedMesh3D")
        self.mesh = mesh
        self._system = _solid_elasticity3d.equilibrium(
            mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, elasticity_tensor=elasticity_tensor,
            prescribed_displacement=prescribed_displacement, body_force_density=body_force_density,
            traction=traction, bonded_interfaces=bonded_interfaces,
            interface_normal_stiffness=interface_normal_stiffness,
            interface_tangential_stiffness=interface_tangential_stiffness, preconditioner=preconditioner,
            direct_fallback=direct_fallback, correction=correction)
        warn_slender_solids(mesh, prescribed_displacement)      # once an operator, not once a solve

    def solve(self, *, temperature, stress_free_temperature, linear_expansion_coefficient, thermal_strain=None):
        """``Elasticity3DResult`` at ``temperature``, equal to ``solve_thermoelasticity_3d`` with this
        operator's arguments."""
        for name, value in (
            ("temperature", temperature), ("stress_free_temperature", stress_free_temperature),
            ("linear_expansion_coefficient", linear_expansion_coefficient), ("thermal_strain", thermal_strain),
        ):
            refuse_text(name, value)
        nodal = _solid_elasticity3d.temperature_field(self.mesh, temperature)
        reference, alpha, given = _solid_elasticity3d.thermal_inputs(
            self.mesh, stress_free_temperature, linear_expansion_coefficient, thermal_strain,
            self._system.tensor is not None)
        restart = getattr(self._system.factor, "restart", None)
        if restart is not None:
            restart()                   # each solve iterates as a new one would; the built factor is kept
        return Elasticity3DResult(**_solid_elasticity3d.thermal_fields(self._system, self.mesh, nodal, reference,
                                                                       alpha, given))
