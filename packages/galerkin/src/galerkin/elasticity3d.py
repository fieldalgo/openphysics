# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small-strain linear elasticity, isotropic or anisotropic, on linear and quadratic tetrahedra in SI units."""
from dataclasses import dataclass, field
from types import MappingProxyType

import math
import time

import numpy as np

from . import _elasticity3d, _solid_elasticity3d, _spd_solve
from ._elasticity3d_live import live_leaves as _live_leaves
from ._elasticity3d_live import solve_elasticity_3d_live as _solve_live
from .mesh3d import Mesh3D
from .slender_solid3d import warn_slender_solids
from ._solid_section3d import measure_section
from ._public import ResultSurface, refuse_text
from .core.checks import real_array

__all__ = ["BondResultant3D", "SectionResultant3D", "Elasticity3DResult", "solve_elasticity_3d", "iteration_time_limit"]


def iteration_time_limit(*, duration=None):
    """A context manager: within it, the conjugate-gradient iteration of an elastic solve started in this thread
    (``solve_elasticity_3d`` and ``solve_thermoelasticity_3d``, every right-hand side of the solve) stops once its
    solve cannot end within ``duration`` (s) of entering it, by a lower bound on the time still needed. The iteration
    is then not accepted: the factorization follows, or with ``direct_fallback=False`` the ``ValueError`` says so and
    carries ``iteration_stopped`` ``{elapsed_s, at_least_s, iterations}``. The bound: every conjugate-gradient call
    after the first takes at least 0.6 of the first one's time, and a solve makes at least four calls (two
    right-hand sides, each solved and corrected at least once). ``duration`` None: no limit; nothing changes outside
    it, and a solve that ends in time is the same."""
    refuse_text("duration", duration)
    if duration is not None:
        duration = float(duration)
        if not math.isfinite(duration) or duration < 0.0:
            raise ValueError("duration must be finite and at least 0 s")
    return _spd_solve.deadline(None if duration is None else time.monotonic() + duration)


@dataclass(frozen=True, eq=False)
class BondResultant3D(ResultSurface):
    """Force on the selected bond side and its right-handed moment about position."""

    area: float
    outward_normal: np.ndarray
    force: np.ndarray
    normal_force: float
    tangential_force: np.ndarray
    moment: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({"area": "m^2", "outward_normal": "1", "force": "N",
                              "normal_force": "N", "tangential_force": "N", "moment": "N m"})


@dataclass(frozen=True, eq=False)
class SectionResultant3D(ResultSurface):
    """Integral of Cauchy traction on an oriented planar cross-section in undeformed coordinates."""

    area: float
    centroid: np.ndarray
    outward_normal: np.ndarray
    force: np.ndarray
    normal_force: float
    tangential_force: np.ndarray
    moment: np.ndarray
    bending_moment: np.ndarray
    torsional_moment: float

    BASIS = "3d"
    UNITS = MappingProxyType({"area": "m^2", "centroid": "m", "outward_normal": "1", "force": "N",
                              "normal_force": "N", "tangential_force": "N", "moment": "N m",
                              "bending_moment": "N m", "torsional_moment": "N m"})


@dataclass(frozen=True, eq=False)
class Elasticity3DResult(ResultSurface):
    """Nodal displacement (N, 3) and total element strain and stress (T, 3, 3).

    Quadratic solids report element-volume means for strain and stress.
    Force arrays are (N, 3) in N. Applied force includes body and surface loads.
    Residual force is internal minus applied force. Reaction force is the
    external support force on prescribed components. For a perfect or finite
    interface, bond_force gives the net force exerted on each original node by
    its neighbors. It is zero off the coupled traces and None without interfaces.
    """

    displacement: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    applied_force: np.ndarray
    reaction_force: np.ndarray
    residual_force: np.ndarray
    bond_force: np.ndarray | None = None
    _bond_sides: dict | None = field(default=None, repr=False, kw_only=True)
    _section_field: object | None = field(default=None, repr=False, kw_only=True)
    _solver_path: object | None = field(default=None, repr=False, kw_only=True)
    _refinement: str | None = field(default=None, repr=False, kw_only=True)
    _rounding: tuple | None = field(default=None, repr=False, kw_only=True)
    _large_deflection: object | None = field(default=None, repr=False, kw_only=True)

    BASIS = "3d"
    UNITS = MappingProxyType({"displacement": "m", "strain": "1", "stress": "Pa",
                              "applied_force": "N", "reaction_force": "N", "residual_force": "N", "bond_force": "N"})

    @property
    def solver_path(self):
        """What the solve did, ``{preconditioner, iterations, factorized}`` (read-only): the iteration's
        preconditioner ("diagonal" or "amg", None when nothing was iterated), its iterations over the solve's
        right-hand sides, and whether a factorization solved it. None where the solve does not report it."""
        return self._solver_path

    @property
    def refinement(self):
        """What became of the second solve, against the forces of the element stresses, that a bonded or ten-node call
        makes: "solved", "skipped" (ten-node tetrahedra, iterated: its forces were at most 1e-13 of the load's, what the
        load's own iteration may leave), or None where there is none."""
        return self._refinement

    @property
    def relative_rounding_estimate(self):
        """How far rounding can still have moved the displacement, relative to its largest component: the size of the
        last correction against the element stresses, or of those that would follow it where that is more. None where the solve makes no such estimate (an iterated solve
        on linear tetrahedra, one whose ``refinement`` is "skipped", a solve that carries derivatives): rounding was then
        not checked."""
        return None if self._rounding is None else self._rounding[0]

    @property
    def relative_strain_rounding_estimate(self):
        """As ``relative_rounding_estimate`` for the strain: the strain of the last correction relative to the largest
        strain among similar elements (one region, one connected body, sizes within a factor of two), the worst of these groups. A small
        part on a large body can have it large while the displacement's is small."""
        return None if self._rounding is None else self._rounding[1]

    @property
    def large_deflection(self):
        """The ``galerkin.large_deflection.LargeDeflection`` that ``estimate_large_deflection`` asked for, else None."""
        return self._large_deflection

    @property
    def displacement_order(self):
        """Polynomial order of the solved displacement field, when its solid mesh is available."""
        if self._section_field is None:
            return None
        return 1 if self._section_field.space.basis is None else 2

    @property
    def stress_field(self):
        """The solved stress inside the tetrahedra, ``stress_at(tetrahedra, barycentric)`` in Pa; None when not available."""
        return self._section_field

    def section_resultant(self, *, position, outward_normal, moment_origin=None, regions=None):
        """Integrate stress on the plane through position (m), oriented out of the negative side.

        The right-handed moment is about moment_origin (m), defaulting to position.
        Limit integration to one named material or a sequence of names using regions.
        """
        if self._section_field is None:
            raise ValueError("section_resultant requires a solved three-dimensional solid")
        values = measure_section(self._section_field.mesh, self._section_field.stress_at,
                                 position=position, outward_normal=outward_normal,
                                 moment_origin=moment_origin, regions=regions)
        return SectionResultant3D(**values)

    def bond_resultant(self, face_tag, *, position, face_indices=None):
        """Measure a planar side of a perfect or elastic interface at its original coordinates.

        Give the world-space moment reference position (3,) in m. face_indices
        selects distinct zero-based rows of mesh.tagged_faces[face_tag], in any
        order. Omit it to integrate the whole tag. For finite stiffness the
        result integrates the P1 traction and its moment over the selected
        triangles. On a perfect bond, each node contributes the fraction of
        its tributary area on the selected triangles, with its original nodal
        moment arm. For varying perfect-bond traction this approximates the
        continuum patch integrals. Perfect-bond triangles touching a shared
        bond junction have ambiguous pairwise forces and cannot be selected.
        """
        if not isinstance(face_tag, str) or self._bond_sides is None or face_tag not in self._bond_sides:
            raise ValueError("face_tag must name a side of a solved mechanical bond")
        refuse_text("position", position)
        reference = real_array(position, "position")
        if reference.shape != (3,):
            raise ValueError("position must be a Cartesian vector of three coordinates in metres")
        with np.errstate(over="ignore", invalid="ignore"):
            values = self._bond_sides[face_tag].measure(self.bond_force, reference, face_indices)
        return BondResultant3D(**values)


def _refuse_live_inputs(**inputs):
    for name, value in inputs.items():
        if _live_leaves(value):
            raise TypeError(f"{name}: a solve with elasticity_tensor runs on NumPy and carries no derivative; "
                            "pass NumPy numbers")


def solve_elasticity_3d(mesh, *, youngs_modulus=None, poisson_ratio=None, elasticity_tensor=None,
                        prescribed_displacement, body_force_density=None, traction=None, bonded_interfaces=None,
                        interface_normal_stiffness=None, interface_tangential_stiffness=None,
                        preconditioner="diagonal", direct_fallback=True, correction=False, first_pause=None, estimate_large_deflection=False,
                        before_factorization=None):
    """Solve static 3D elasticity on a Mesh3D or a straight-sided QuadraticMesh3D in metres.

    Give E in Pa and Poisson ratio in (-1, 0.5), as scalars or mappings from
    region names. For an anisotropic solid give elasticity_tensor instead: a symmetric positive
    definite (6, 6) stiffness in Pa on the global axes, a mapping of region names to such tensors, or
    (T, 6, 6) in tetrahedron order; components xx, yy, zz, yz, xz, xy with engineering shear strain
    (galerkin.anisotropic_material builds and rotates them). Prescribe displacement with {(node, component): metres},
    where the Cartesian components are indexed 0, 1, 2. Each disconnected
    component must have all six rigid modes constrained. Body force density
    is a constant Cartesian vector in N/m^3. Traction maps exterior face
    tags to constant Cartesian vectors in Pa or to callables
    field(points (Q, 3), outward_normals (Q, 3)) -> (Q, 3) in Pa, called once
    per tag and integrated with Dunavant's 12-point triangle rule, exact
    for polynomials of degree 6: the load is exact for a traction that is a
    polynomial of degree up to 5 on P1 faces and up to 4 on P2 faces. All
    quantities are SI numbers.
    For linear, reversible springs on matching split triangular surfaces,
    map each ordered tag pair to both a positive normal and a positive
    tangential stiffness in Pa/m. Their displacement difference sets the
    traction on each side, including constrained nodes. Other face pairs
    can share displacement exactly through bonded_interfaces.

    On a Mesh3D without interfaces, youngs_modulus, poisson_ratio, body_force_density, the traction
    values and the prescribed displacement values may be JAX or PyTorch values: the NumPy solve gives
    the numbers and every check, and one more solve in that library carries the derivatives
    (docs/packages/galerkin/differentiation.md). Elsewhere live values are refused (TypeError).

    preconditioner: "diagonal" (the default), "amg" or "diagonal_then_amg". Above 10,000 free unknowns, without a spring
    interface and on a body that does not reach far from its supports, the solve is conjugate gradients
    accepted by a correction, else the direct solve; "amg" preconditions those iterations with one
    smoothed-aggregation V-cycle from PyAMG with the six rigid-body modes as near-null space, instead
    of the diagonal (an optional dependency: pip install "galerkin[amg]"; AMGUnavailableError, an
    ImportError, without it). With the default direct_fallback=True, which systems are iterated,
    the acceptance rule and the direct fallback are the same. At or below 10,000 free unknowns, and on the other paths, it changes nothing. See
    docs/packages/galerkin/elasticity3d.md.

    direct_fallback=False changes only a system of more than 10,000 free
    unknowns: it is solved by the iteration alone, whatever its reach from the
    supports, and a system the iteration does not accept (or cannot be given)
    is refused with ValueError instead of being factored. The two combine:
    preconditioner="amg" with direct_fallback=False preconditions that iteration
    with AMG and still never factors.

    preconditioner="diagonal_then_amg" iterates with the diagonal and, only where that iteration does not
    converge within its cap, once more with AMG before the direct solve: a system the diagonal solves keeps
    its bits. It needs PyAMG as "amg" does.

    first_pause=(iterations, decide), on a Mesh3D, asks ``decide(norms, target)`` once, at that iteration of the
    first conjugate-gradient run of a system that is iterated, with the residual norms of its iterations so far and
    the norm the run must reach: True factors the system there (as a run that does not converge would be), anything
    else lets the iteration go on from where it is, to the same iterations and bits as without it. It is never asked
    where the system is factored at once, where that run ends before the iteration, or with direct_fallback=False.

    before_factorization, on ten-node elements, is a callable ``before_factorization(unknowns)`` asked right before
    a factorization of more than 10,000 free unknowns begins, for a caller that must know its memory first: False, and nothing
    is factored, as with direct_fallback=False from there on. With it, a body that reaches far from its supports and whose
    Cholesky factor is refused (a nearly singular system) is iterated before the general factorization, which takes
    more memory and time; without it that factorization follows at once. It is asked once: its answer also covers the
    general factorization after a refused Cholesky factor, whose larger memory a count of the Cholesky factor does not
    include. A system that cannot be iterated (a spring interface, or
    parts joined by less than a face) is factored without the question. A factorization that is accepted, and an
    iteration, keep their bits.

    correction=True corrects the solution of four-node tetrahedra once against the residual of its element
    stresses, taken in twice the working precision, with the same factorization or iteration: the second solve
    bonded solids always take and ten-node elements take unless the imbalance is already negligible. Its result differs from the uncorrected one at rounding level; on a
    stiff, nearly incompressible solid the residual left falls from about 1e-8 of the load to rounding.

    estimate_large_deflection=True also puts into the result's large_deflection what
    galerkin.large_deflection.estimate_large_deflection says of it, on the factor this solve has: far less than a call after it,
    which factors again. A function of the displacement (N, 3) may say whether to, True or False. For a Mesh3D without interfaces,
    an isotropic material, NumPy values and supports at zero; nothing else in the result changes.
    """
    _elasticity3d.preconditioner_option(preconditioner)
    _elasticity3d.pause_option(first_pause)
    if first_pause is not None and not isinstance(mesh, Mesh3D):
        raise ValueError("first_pause is for a Mesh3D (four-node tetrahedra)")
    asked = _solid_elasticity3d.factorization_question(mesh, before_factorization)
    if not (isinstance(estimate_large_deflection, bool) or callable(estimate_large_deflection)):
        raise TypeError("estimate_large_deflection must be True, False or a function of the displacement")
    refuse_text("elasticity_tensor", elasticity_tensor)
    if elasticity_tensor is not None:
        _refuse_live_inputs(elasticity_tensor=elasticity_tensor, prescribed_displacement=prescribed_displacement,
                            body_force_density=body_force_density, traction=traction)
    if (elasticity_tensor is None and isinstance(mesh, Mesh3D) and bonded_interfaces is None and interface_normal_stiffness is None
            and interface_tangential_stiffness is None
            and any(_live_leaves(value) for value in (youngs_modulus, poisson_ratio, prescribed_displacement,
                                                       body_force_density, traction))):
        if estimate_large_deflection:
            raise TypeError("estimate_large_deflection runs on NumPy and carries no derivative; pass NumPy numbers")
        # the live entry's NumPy solve keeps the caller's preconditioner and direct_fallback
        solve = lambda mesh, **inputs: solve_elasticity_3d(mesh, preconditioner=preconditioner,
                                                           direct_fallback=direct_fallback, correction=correction,
                                                           first_pause=first_pause, **inputs)
        return _solve_live(mesh, solve=solve, youngs_modulus=youngs_modulus,
                           poisson_ratio=poisson_ratio, prescribed_displacement=prescribed_displacement,
                           body_force_density=body_force_density, traction=traction)
    system = _solid_elasticity3d.equilibrium(
        mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, elasticity_tensor=elasticity_tensor,
        prescribed_displacement=prescribed_displacement, body_force_density=body_force_density,
        traction=traction, bonded_interfaces=bonded_interfaces, interface_normal_stiffness=interface_normal_stiffness,
        interface_tangential_stiffness=interface_tangential_stiffness, preconditioner=preconditioner,
        direct_fallback=direct_fallback, correction=correction, **asked, **({} if first_pause is None else
                                                                            {"first_pause": first_pause}))
    fields = system.fields()
    warn_slender_solids(mesh, prescribed_displacement)
    if not estimate_large_deflection:
        return Elasticity3DResult(**fields)
    if (not isinstance(mesh, Mesh3D) or elasticity_tensor is not None or system.tied_nodes is not None or system.spring is not None
            or any(float(value) for value in prescribed_displacement.values())):
        raise ValueError("estimate_large_deflection takes linear tetrahedra without interfaces, an isotropic material and supports "
                         "at zero")
    if estimate_large_deflection is True or estimate_large_deflection(fields["displacement"]):
        from .large_deflection import of_solution
        fields["_large_deflection"] = of_solution(system, fields["displacement"], youngs_modulus, poisson_ratio)
    return Elasticity3DResult(**fields)
