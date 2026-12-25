# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady P1 heat conduction on tetrahedral meshes with boundary data in SI.

The equation is -div(k grad T) = Q. Prescribe temperatures at exterior nodes
and flux or Robin data on tagged exterior triangles. Unspecified faces are
insulated. With Q constant on each tetrahedron the exact nodal load is Q V / 4.

See docs/packages/galerkin/thermal3d.md for the Mesh3D input and sign conventions.
The source load and the face-tag Dirichlet map live in the package-private
``galerkin._heat_kernels`` and are re-exported by ``galerkin.kernels``.
"""
from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from . import _temperature_bounds
from .assembly3d import assemble_stiffness_3d as _assemble_stiffness_3d
from ._heat_balance import FloorOnlyAcceptance, balance_decision
from ._heat_flux3d import temperature_correction
from .core.p1csr import edges as _p1_edges
from .core.tets import refuse_subnormal_volumes as _refuse_subnormal_volumes
from .core.tets import tet_gradients as _tet_gradients
from .mesh3d import Mesh3D
from .core.solve import scipy_solve_dirichlet as _scipy_solve_dirichlet
from ._heat_kernels import source_load_3d as _source_load_3d
from . import _spd_solve
from ._conductivity_law import ConductivityLaw, has_model
from ._heat_newton import HeatNewtonError
from ._radiation import RadiationNewtonError
from ._radiation3d import solve_steady_radiating as _solve_steady_radiating
from ._radiation3d import surface_radiation_3d as _surface_radiation_3d
from ._enclosure_radiation3d import EnclosureBalanceWarning
from ._enclosure_radiation3d import enclosure_radiation_3d as _enclosure_radiation_3d
from ._enclosure_radiation3d import warn_closure as _warn_closure
from ._natural_convection3d import NonlinearFaces as _NonlinearFaces
from ._natural_convection3d import natural_convection_3d as _natural_convection_3d
from ._thermal3d import boundary_system, element_source, natural_faces, prescribed_nodes
from ._thermal3d_live import live_leaves as _live_leaves
from ._thermal3d_live import solve_steady_heat_3d_live as _solve_live
from ._thermal3d import conductivity_regions as _conductivity_regions
from ._thermal3d import convection_straddle as _convection_straddle
from ._thermal3d import convective_subregions as _convective_subregions
from ._thermal3d import cross_region_rates as _cross_region_rates
from ._thermal3d import reference_temperatures as _reference_temperatures
from ._thermal3d import refuse_nonconservative as _refuse_nonconservative
from ._thermal3d import regional_references as _regional_references
from ._thermal3d import weighted_region_means as _weighted_region_means
from ._thermal_contact3d import contact_faces
from ._tetra_materials import conduction_flux, conductivity_level, conductivity_property, has_tensor, refuse_with_tensor, region_property
from ._public import ResultSurface, refuse_text


def _solve_dirichlet(K, f, dirichlet):
    """The direct solve of the steady heat system: ``solver.solve_dirichlet`` on NumPy data, the free
    block (conduction plus convection, symmetric positive definite) factored with a symmetric ordering and
    no pivoting (``core.solve.spd_options``)."""
    return _scipy_solve_dirichlet(K, f, dirichlet, spd=True)


# Public names. The source load and face-tag map are internal: galerkin.kernels re-exports them.
__all__ = ["SteadyHeat3DResult", "QuadraticSteadyHeat3DResult", "solve_steady_heat_3d", "HeatNewtonError", "RadiationNewtonError",
           "EnclosureViewFactors3D", "enclosure_view_factors_3d", "EnclosureBalanceWarning"]

_RESIDUAL_TOLERANCE = 1e-10
_BALANCE_TOLERANCE = 1e-10
# The iteration's acceptance: a correction of at most this fraction of the largest temperature increment.
_CORRECTION_LIMIT = 1e-10


@dataclass(frozen=True, eq=False)
class SteadyHeat3DResult(ResultSurface):
    """temperature (N,) K, heat_flux (T, 3) W/m^2, the generated, reaction and residual heat rates (N,) W.

    thermal_conductivity and heat_source_density are the per-tetrahedron values used,
    in W/(m K) and W/m^3; thermal_conductivity is (T, 3, 3) when a tensor was given. Both outward boundary rate arrays are (N,) W.
    The reaction is positive into the domain and is zero at free nodes.
    The balance is generated plus reaction minus both outward rates, normalized
    by the sum of absolute nodal rates (<= 1e-10 or the solve raises).
    prescribed_node_ids are the fixed nodes. outward_radiative_heat_rate (N,) W is the surface
    radiation emissivity*sigma*(T^4-T_ambient^4) against each node's shape (None without
    ``radiation``; then the balance subtracts it too), outward_natural_convective_heat_rate (N,) W
    the convection h0 |T - T_ambient|^n (T - T_ambient) of ``natural_convection`` (None without it;
    subtracted in the balance too), outward_enclosure_radiative_heat_rate (N,) W the net exchange of the
    ``enclosure_radiation`` faces with each other and their surroundings (None without it; subtracted in
    the balance too), and newton_residuals the Newton record of a radiating or naturally convecting solve
    (None otherwise). Rates are totals (W): asking for a
    ``*_per_depth`` field raises AttributeError, which says why. ``.units`` maps every
    quantity field to its SI unit.
    """
    temperature: np.ndarray
    heat_flux: np.ndarray
    generated_heat_rate: np.ndarray
    reaction_heat_rate: np.ndarray
    residual_heat_rate: np.ndarray
    thermal_conductivity: np.ndarray
    heat_source_density: np.ndarray
    relative_conservation_residual: float
    prescribed_node_ids: np.ndarray

    outward_prescribed_heat_rate: np.ndarray | None = None
    outward_convective_heat_rate: np.ndarray | None = None
    contact_heat_rate: np.ndarray | None = None
    outward_radiative_heat_rate: np.ndarray | None = None
    newton_residuals: tuple | None = None
    outward_natural_convective_heat_rate: np.ndarray | None = None
    outward_enclosure_radiative_heat_rate: np.ndarray | None = None
    temperature_bounds: dict | None = None
    _solver_path: object | None = field(default=None, repr=False, kw_only=True)

    BASIS = "3d"
    UNITS = MappingProxyType({"temperature": "K", "heat_flux": "W/m^2", "generated_heat_rate": "W",
                              "reaction_heat_rate": "W", "residual_heat_rate": "W",
                              "thermal_conductivity": "W/(m K)", "heat_source_density": "W/m^3",
                              "relative_conservation_residual": "1", "outward_prescribed_heat_rate": "W",
                              "outward_convective_heat_rate": "W", "contact_heat_rate": "W",
                              "outward_radiative_heat_rate": "W",
                              "outward_natural_convective_heat_rate": "W",
                              "outward_enclosure_radiative_heat_rate": "W"})

    @property
    def solver_path(self):
        """What the linear solve did, ``{preconditioner, iterations, factorized}`` (read-only): the iteration's
        preconditioner ("diagonal" or "amg", None when nothing was iterated), its iterations, and whether a
        factorization solved the system. None where the solve does not report it (a Newton solve, motion)."""
        return self._solver_path


def solve_steady_heat_3d(mesh: Mesh3D, *, thermal_conductivity, prescribed_temperature,
                         heat_source_density=None, motion=None, inward_heat_flux=None,
                         convection=None, thermal_contact_conductance=None, radiation=None,
                         natural_convection=None, preconditioner="diagonal",
                         enclosure_radiation=None, element_order=1, direct_fallback=True,
                         before_factorization=None) -> SteadyHeat3DResult:
    """Solve -div(k grad T) = Q with Dirichlet, flux and Robin boundaries.

    mesh: ``galerkin.Mesh3D`` in metres (``from_mesher`` of a meshine or gmshio
        mesh, or ``box_mesh``). Natural data use ``mesh.tagged_faces``.
    thermal_conductivity: finite k > 0 in W/(m K), or {region name: k} over every
        ``mesh.region_names`` entry. k may be a symmetric positive definite (3, 3) tensor on the global axes
        (``galerkin.anisotropic_material.principal_tensor`` makes one from the material axes), in a region
        table beside scalars. A tensor is taken by both element orders, with a heat source,
        inward_heat_flux, convection and either preconditioner; every other option is refused by name.
    prescribed_temperature: {node index: temperature K}; every node must lie on the
        exterior boundary. Each component needs a fixed node or positive convection.
    heat_source_density: Q in W/m^3, {region name: Q}, or a callable taking the
        (T, 3) tetrahedron centroids (read-only) and returning (T,) values; None
        (the default) is no source. A (T,) array supplies one value per tetrahedron
        in mesh order.
    inward_heat_flux: {exterior face tag: W/m^2}, positive into the mesh.
    convection: {exterior face tag: (h W/(m^2 K), ambient K)}, with finite h >= 0.
        Flux and convection on the same face are additive. Unspecified faces are
        insulated. These options require a static mesh.
    thermal_contact_conductance: {(tag_a, tag_b): h} in W/(m² K) between
        separately numbered, exactly coincident exterior triangles on a static mesh.
        Positive h joins the thermal components; zero h insulates the traces.
        contact_heat_rate is nodal heat flow in W, positive out of each side.
    radiation: {exterior face tag: (emissivity, ambient_temperature K)}, constants with
        0 <= emissivity <= 1 and ambient > 0 K: the faces also lose
        emissivity*sigma*(T^4-ambient^4) to their surroundings (sigma =
        scipy.constants.Stefan_Boltzmann; no view factors). With a positive emissivity the
        solve is Newton's method on the exact tangent with direct sparse solves, from the
        solution linearized at the ambient temperature (RadiationNewtonError, a RuntimeError,
        if it does not converge); prescribed temperatures must be > 0 K, and thermal contact
        and motion are refused. Every emissivity 0 gives the solve without radiation bit for
        bit. See docs/packages/galerkin/thermal_radiation.md.
    thermal_conductivity may also be a galerkin.thermal.ThermalConductivityModel, alone or per region
        beside constants: k(T) on each tetrahedron's mean nodal temperature, solved by Newton's
        method on the exact tangent with direct sparse solves (radiation and natural convection in
        the same solve), from the linear solve at the mean prescribed temperature; HeatNewtonError
        (RadiationNewtonError with radiation) if it does not converge; thermal contact and motion
        are refused. See docs/packages/galerkin/thermal_nonlinear_conductivity.md.
    natural_convection: {exterior face tag: (h0, ambient_temperature K) or (h0, ambient K, n)},
        constants with h0 >= 0 in W/(m^2 K^(1+n)) and 0 <= n <= 1 (default n = 1/4, laminar
        natural convection): the faces also lose h0 |T - ambient|^n (T - ambient). Solved with
        radiation's Newton (exact tangent, direct sparse solves), from the solution with the
        constant h0 * max(1 K, largest |T_D - ambient|)^n; HeatNewtonError (a RuntimeError; the
        base of RadiationNewtonError) if it does not converge. With radiation on the same or other faces both enter one Newton solve.
        Thermal contact and motion are refused; every h0 0 gives the solve without it bit for
        bit. See docs/packages/galerkin/thermal_radiation.md.
    enclosure_radiation: {exterior face tag: (emissivity, ambient_temperature K)}, constants as for
        radiation: the faces exchange grey diffuse radiation with each other across the empty space of the
        mesh (view factors with ray occlusion by every exterior face of the mesh) and with surroundings at
        the ambient temperature through what they do not see of each other. Solved with radiation's
        Newton method (in one solve with radiation, natural convection and a conductivity model);
        thermal contact and motion are refused; at most 3000 listed faces. Every emissivity 0 gives the
        solve without it bit for bit. EnclosureBalanceWarning if a closed or almost closed enclosure
        exchanges with its ambient temperature more than 3 % of what its faces exchange with each other.
        See docs/packages/galerkin/enclosure_radiation_3d.md.

    preconditioner: "diagonal" (the default) or "amg". Above 10,000 free unknowns, without
        thermal contact, radiation, natural convection or motion, the solve is conjugate
        gradients accepted by a correction, else the direct solve; "amg" preconditions those
        iterations with one smoothed-aggregation V-cycle from PyAMG instead of the diagonal
        (an optional dependency: pip install "galerkin[amg]"; AMGUnavailableError, an
        ImportError, without it). The acceptance rule and the direct fallback are the same.
        At or below 10,000 free unknowns, and on the other paths, it changes nothing. See
        docs/packages/galerkin/thermal3d.md.
    element_order: 1 (the default, linear tetrahedra) or 2 (ten-node tetrahedra on the straight-sided
        ``QuadraticMesh3D`` of ``mesh``, which must pass ``Mesh3D.check``). With 2 the solve takes
        thermal_conductivity and heat_source_density (constants, region tables or per-tetrahedron values),
        inward_heat_flux, convection and preconditioner; prescribed_temperature maps exterior face tags,
        or ten-node dofs (the mesh nodes, then one node per edge as ``QuadraticMesh3D.edges`` lists them),
        to K and fixes exactly the dofs it names (a tag fixes every vertex and edge node of its faces; a
        P1-style dict of vertices that names both ends of an exterior edge is refused, since it would leave
        the node between them free). Every other option, a conductivity model and JAX or PyTorch values are
        refused by name. It returns a ``QuadraticSteadyHeat3DResult``: the fields above on the mesh nodes
        (temperature at the vertices, rates lumped by halving each edge dof's value to its ends) and the
        same quantities on every ten-node dof. See docs/packages/galerkin/thermal3d.md.
    direct_fallback: True (the default) as above. False changes only a system of more than 10,000 free
        unknowns: an iteration that is not accepted raises ValueError ("... direct_fallback is off")
        instead of a factorization, whose memory grows as the unknowns to the power 4/3. It is for the
        linear solve on linear tetrahedra with NumPy inputs; radiation, natural convection, a conductivity
        model, thermal contact, a motion, live values and element_order=2 with False raise ValueError.
    before_factorization: None (the default), or with element_order=2 a callable ``before_factorization(free)``,
        called with the number of free dofs just before the factorization that follows an iteration whose result
        was not accepted (above 10,000 free dofs). What it raises ends the solve unchanged, and nothing is
        factored; a return lets the factorization go on, to the same bits as without it. A caller uses it to
        refuse a factorization that would not fit its memory. With element_order=1 it raises ValueError.
    motion: ``galerkin.shape.MeshMotion(design_velocity=W, t=t)`` with W (N, 3) solves on
        the nodes X0 + t W and carries the derivative with respect to the JAX or PyTorch
        scalar t (a shape derivative; docs/packages/galerkin/shape_derivative.md). The
        inputs stay NumPy constants or region tables, or a source callback, which is called
        again at the live centroids and must compute with the JAX or PyTorch array it gets.

    JAX or PyTorch values (docs/packages/galerkin/differentiation.md): thermal_conductivity,
        heat_source_density (a centroid callback may return them), the prescribed_temperature
        values, the inward_heat_flux values and both members of each convection pair. The numbers
        and every check come from the NumPy solve; one more solve in that library carries the
        derivatives (galerkin._thermal3d_live). Live values with radiation, natural_convection or
        thermal_contact_conductance raise TypeError, as do live data with a motion (only its t
        carries a derivative), and so does a str for a quantity
        (SI numbers only). Raises ValueError on invalid input, a singular system, or a failed
        residual or heat-balance check.
    """
    if not (type(element_order) is int and element_order in (1, 2)):
        raise ValueError("element_order must be 1 (linear) or 2 (quadratic)")
    if not isinstance(direct_fallback, bool):
        raise TypeError("direct_fallback must be True or False")
    if not direct_fallback:
        # conditions the iteration does not solve: refused by name, never factored
        other = [name for name, given in (
            ("element_order=2", element_order == 2), ("radiation", radiation is not None),
            ("natural_convection", natural_convection is not None),
            ("enclosure_radiation", enclosure_radiation is not None),
            ("a thermal conductivity model", has_model(thermal_conductivity)), ("motion", motion is not None),
            ("thermal_contact_conductance", bool(thermal_contact_conductance)),
            ("JAX or PyTorch values", any(_live_leaves(v) for v in (
                thermal_conductivity, prescribed_temperature, inward_heat_flux, convection)))) if given]
        if other:
            raise ValueError(f"direct_fallback=False does not take {' or '.join(other)}: that solve factorises")
    if has_tensor(thermal_conductivity):
        refuse_with_tensor("solve_steady_heat_3d", {
            "motion": motion,
            "thermal_contact_conductance": thermal_contact_conductance, "radiation": radiation,
            "natural_convection": natural_convection, "enclosure_radiation": enclosure_radiation}, thermal_conductivity)
    if before_factorization is not None and (element_order != 2 or not callable(before_factorization)):
        raise ValueError("before_factorization is a callable, for element_order=2")
    if element_order == 2:
        return _solve_quadratic(mesh, before_factorization=before_factorization, thermal_conductivity=thermal_conductivity,
                                prescribed_temperature=prescribed_temperature, heat_source_density=heat_source_density,
                                inward_heat_flux=inward_heat_flux, convection=convection, preconditioner=preconditioner,
                                refused={"motion": motion, "thermal_contact_conductance": thermal_contact_conductance,
                                         "radiation": radiation, "natural_convection": natural_convection,
                                         "enclosure_radiation": enclosure_radiation})
    if motion is None and callable(heat_source_density) and not isinstance(heat_source_density, Mapping) \
            and isinstance(mesh, Mesh3D):
        # called once, here, so that its values can say whether the solve is live
        centroids = mesh.nodes[mesh.tets].mean(axis=1)
        centroids.flags.writeable = False
        sampled = heat_source_density(centroids)
        heat_source_density = sampled if _live_leaves(sampled) else (lambda _centroids: sampled)
    data = dict(thermal_conductivity=thermal_conductivity, heat_source_density=heat_source_density,
                prescribed_temperature=prescribed_temperature, inward_heat_flux=inward_heat_flux,
                convection=convection)
    # with a motion, its own path refuses live data (only the motion's t carries a derivative there)
    live = [name for name, value in data.items() if _live_leaves(value)] if motion is None else []
    if live and has_tensor(thermal_conductivity):
        raise TypeError(f"solve_steady_heat_3d: JAX or PyTorch values ({', '.join(live)}) are not taken with a tensor "
                        "thermal_conductivity; pass NumPy numbers")
    if live:
        for name, value, why in (
                ("radiation", radiation, "its Newton solve is nonlinear in T"),
                ("natural_convection", natural_convection, "its Newton solve is nonlinear in T"),
                ("enclosure_radiation", enclosure_radiation, "its Newton solve is nonlinear in T"),
                ("thermal_contact_conductance", thermal_contact_conductance,
                 "the contact solve is not differentiated")):
            if value is not None and not (isinstance(value, Mapping) and not value):
                raise TypeError(f"solve_steady_heat_3d: JAX or PyTorch values ({', '.join(live)}) are not taken "
                                f"with {name}: {why}; pass NumPy numbers")
        if not isinstance(mesh, Mesh3D):
            raise TypeError("solve_steady_heat_3d takes a galerkin.Mesh3D (use from_mesher)")
        # the live entry's NumPy solve keeps the caller's preconditioner
        solve = lambda mesh, **inputs: _solve_steady_heat_3d(mesh, iterate=True, preconditioner=preconditioner,
                                                             **inputs)
        return _solve_live(mesh, solve=solve, **data)
    return _solve_steady_heat_3d(
        mesh, iterate=True, thermal_conductivity=thermal_conductivity, prescribed_temperature=prescribed_temperature,
        heat_source_density=heat_source_density, motion=motion, inward_heat_flux=inward_heat_flux,
        convection=convection, thermal_contact_conductance=thermal_contact_conductance, radiation=radiation,
        natural_convection=natural_convection, preconditioner=preconditioner,
        enclosure_radiation=enclosure_radiation, direct_fallback=direct_fallback)


@dataclass(frozen=True, eq=False)
class QuadraticSteadyHeat3DResult(SteadyHeat3DResult):
    """``solve_steady_heat_3d(..., element_order=2)``: the ``SteadyHeat3DResult`` fields on the mesh nodes
    (``temperature`` at the vertices; the nodal rates lumped by giving each edge dof's value half to each of
    its ends, which keeps every total; ``prescribed_node_ids`` the fixed vertices) and, on every dof of
    ``quadratic_mesh`` (the mesh nodes, then one node per edge), ``full_temperature`` and the ``full_*`` rates
    (W), with ``prescribed_dof_ids`` the fixed dofs. ``heat_flux`` is -k grad T at each tetrahedron's
    centroid."""
    UNITS = MappingProxyType({**SteadyHeat3DResult.UNITS, "full_temperature": "K", "full_generated_heat_rate": "W",
                              "full_reaction_heat_rate": "W", "full_residual_heat_rate": "W",
                              "full_outward_prescribed_heat_rate": "W", "full_outward_convective_heat_rate": "W"})

    quadratic_mesh: object = None
    full_temperature: np.ndarray | None = None
    full_generated_heat_rate: np.ndarray | None = None
    full_reaction_heat_rate: np.ndarray | None = None
    full_residual_heat_rate: np.ndarray | None = None
    full_outward_prescribed_heat_rate: np.ndarray | None = None
    full_outward_convective_heat_rate: np.ndarray | None = None
    prescribed_dof_ids: np.ndarray | None = None


def _solve_quadratic(mesh, *, thermal_conductivity, prescribed_temperature, heat_source_density, inward_heat_flux,
                     convection, preconditioner, refused, before_factorization=None):
    """``solve_steady_heat_3d(..., element_order=2)``: the ten-node solve (``galerkin._thermal3d_p2``)."""
    from . import _thermal3d_p2
    for name, value in refused.items():
        if value is not None:
            raise ValueError(f"solve_steady_heat_3d: element_order=2 does not take {name}")
    if has_model(thermal_conductivity):
        raise ValueError("solve_steady_heat_3d: element_order=2 does not take a thermal conductivity model")
    data = dict(thermal_conductivity=thermal_conductivity, heat_source_density=heat_source_density,
                prescribed_temperature=prescribed_temperature, inward_heat_flux=inward_heat_flux,
                convection=convection)
    live = [name for name, value in data.items() if _live_leaves(value)]
    if live:
        raise TypeError(f"solve_steady_heat_3d: element_order=2 does not take JAX or PyTorch values "
                        f"({', '.join(live)}); pass NumPy numbers")
    if not (isinstance(preconditioner, str) and preconditioner in ("diagonal", "amg")):
        raise ValueError('preconditioner must be "diagonal" or "amg"')
    heat = _thermal3d_p2.solve_steady_heat(mesh, preconditioner=preconditioner, before_factorization=before_factorization,
                                           **data)
    n = heat.space.linear_mesh.num_nodes
    fixed = np.asarray(heat.prescribed_dofs, dtype=int)
    return QuadraticSteadyHeat3DResult(
        temperature=heat.temperature, heat_flux=heat.heat_flux, generated_heat_rate=heat.generated_heat_rate,
        reaction_heat_rate=heat.reaction_heat_rate, residual_heat_rate=heat.residual_heat_rate,
        thermal_conductivity=heat.thermal_conductivity, heat_source_density=heat.heat_source_density,
        relative_conservation_residual=heat.relative_conservation_residual, prescribed_node_ids=fixed[fixed < n],
        outward_prescribed_heat_rate=heat.outward_prescribed_heat_rate,
        outward_convective_heat_rate=heat.outward_convective_heat_rate, quadratic_mesh=heat.space,
        full_temperature=heat.full_temperature, full_generated_heat_rate=heat.full_generated_heat_rate,
        full_reaction_heat_rate=heat.full_reaction_heat_rate, full_residual_heat_rate=heat.full_residual_heat_rate,
        full_outward_prescribed_heat_rate=heat.full_outward_prescribed_heat_rate,
        full_outward_convective_heat_rate=heat.full_outward_convective_heat_rate, prescribed_dof_ids=fixed,
        _solver_path=heat.solver_path)


def _solve_steady_heat_3d(mesh, *, iterate, thermal_conductivity, prescribed_temperature, heat_source_density=None,
                          motion=None, inward_heat_flux=None, convection=None, thermal_contact_conductance=None,
                          radiation=None, natural_convection=None, preconditioner="diagonal",
                          enclosure_radiation=None, direct_fallback=True):
    """``solve_steady_heat_3d``. ``iterate=False`` keeps the direct solve at every size: the base solve
    of the shape-derivative path (``_moving``) asks for it."""
    if not (isinstance(preconditioner, str) and preconditioner in ("diagonal", "amg")):
        raise ValueError('preconditioner must be "diagonal" or "amg"')
    if preconditioner == "amg":
        from . import _amg
        _amg.require()
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection), ("thermal_contact_conductance", thermal_contact_conductance),
                        ("radiation", radiation), ("natural_convection", natural_convection),
                        ("enclosure_radiation", enclosure_radiation)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("solve_steady_heat_3d takes a galerkin.Mesh3D (use from_mesher)")
    if has_model(thermal_conductivity):
        return _model_3d(mesh, thermal_conductivity, prescribed_temperature, heat_source_density, motion,
                         inward_heat_flux, convection, thermal_contact_conductance, radiation, natural_convection,
                         enclosure_radiation)
    if radiation is not None or natural_convection is not None or enclosure_radiation is not None:
        result = _radiating_3d(mesh, iterate, thermal_conductivity, prescribed_temperature, heat_source_density,
                               motion, inward_heat_flux, convection, thermal_contact_conductance, radiation,
                               natural_convection, enclosure_radiation)
        if result is not None:
            return result
        # every emissivity and h0 0: the solve without them, with zero rates for the terms given
        plain = _solve_steady_heat_3d(mesh, iterate=iterate, thermal_conductivity=thermal_conductivity,
                                      prescribed_temperature=prescribed_temperature,
                                      heat_source_density=heat_source_density, motion=motion,
                                      inward_heat_flux=inward_heat_flux, convection=convection,
                                      thermal_contact_conductance=thermal_contact_conductance,
                                      preconditioner=preconditioner)
        zeros = {}
        if radiation is not None:
            zeros["outward_radiative_heat_rate"] = np.zeros(mesh.num_nodes)
        if natural_convection is not None:
            zeros["outward_natural_convective_heat_rate"] = np.zeros(mesh.num_nodes)
        if enclosure_radiation is not None:
            zeros["outward_enclosure_radiative_heat_rate"] = np.zeros(mesh.num_nodes)
        return replace(plain, **zeros)
    if motion is not None:
        if thermal_contact_conductance is not None and (
                not isinstance(thermal_contact_conductance, Mapping) or thermal_contact_conductance):
            raise ValueError("motion does not support thermal contact")
        from ._moving import solve_steady_heat_3d_moving
        return solve_steady_heat_3d_moving(mesh, motion, thermal_conductivity=thermal_conductivity,
                                           prescribed_temperature=prescribed_temperature,
                                           heat_source_density=heat_source_density,
                                           inward_heat_flux=inward_heat_flux, convection=convection,
                                           direct_solve=lambda moved, **inputs: _solve_steady_heat_3d(
                                               moved, iterate=False, **inputs))
    _refuse_subnormal_volumes(mesh.volumes())
    k = conductivity_property(mesh, thermal_conductivity)
    source = element_source(mesh, 0.0 if heat_source_density is None else heat_source_density)
    exterior_faces = mesh.boundary_faces()
    prescribed = prescribed_nodes(mesh, exterior_faces, prescribed_temperature)
    fixed = np.array(sorted(prescribed), dtype=int)
    # Each node pair of a tetrahedron once (not the 6 T edge rows): the same connections, a fraction of
    # the memory on a large mesh.
    pairs = _p1_edges(mesh.tets, mesh.num_nodes)
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])),
                          shape=(mesh.num_nodes,) * 2)
    samples = list(natural_faces(mesh, exterior_faces, prescribed, inward_heat_flux, convection))
    contact = contact_faces(mesh, thermal_contact_conductance, samples)
    thermal_graph = graph
    if contact is not None:
        _, body = connected_components(graph, directed=False)
        thermal_graph = graph + contact.graph(mesh.num_nodes, contact.weight > 0)
    count, labels = connected_components(thermal_graph, directed=False)
    # Solve for the increment from each component's reference temperature, as the 2D steady and
    # transient 3D solvers do. K annihilates constants, so the shift is exact; without it the
    # rounding of K T at T ~ 300 K (about eps |K| |T| per row) enters the reaction and can exceed
    # the balance gate for a small load (1e-7 W against 1e-15 W of rounding).
    offsets, anchored = _reference_temperatures(count, labels, prescribed, samples)
    if not anchored.all():
        raise ValueError("each connected component of the mesh needs a Dirichlet node or positive convection; "
                         f"components {np.flatnonzero(~anchored).tolist()} have neither")

    stiffness = _assemble_stiffness_3d(mesh, k).tocsr()
    _refuse_nonconservative(stiffness)
    regional = None
    contact_labels = contact_anchored = None
    if contact is not None:
        # Keep independent reference temperatures across weak interfaces. Their
        # small heat flow can coexist with nearly isothermal solids at different
        # reservoir temperatures. Strongly linked traces share a reference.
        links = contact.graph(mesh.num_nodes, contact.strong_faces(stiffness))
        regions, local = connected_components(graph + links, directed=False)
        reference, anchored = _reference_temperatures(regions, local, prescribed, samples)
        _, first = np.unique(local, return_index=True)
        reference[~anchored] = offsets[labels[first[~anchored]]]
        labels, offsets = local, reference
        contact_labels, contact_anchored = labels, anchored
    # One reference per component (or contact region) stores a stiff region's temperature as a large
    # increment (40 K over a 1e-7 K variation at a conductivity ratio of 1e8), and K u then cancels
    # about eps |K| |u| per row in the reaction and the balance. Each region of equal conductivity
    # with a prescribed node takes its first prescribed value instead, a region of a parent held only by
    # convection the ambient of its first convection; the others keep their parent's.
    # The terms between regions enter by _cross_region_rates; the contact solve keeps its own regions
    # and takes the nodal references. When nothing changes the solve is the one of before, bit for bit.
    split = _conductivity_regions(mesh.num_nodes, mesh.tets, pairs, conductivity_level(k),
                                  None if contact is None else links)
    refined = _regional_references(split, labels, offsets, prescribed, samples)
    if refined is not None:
        labels, offsets, regional, _ = refined
    load = _source_load_3d(mesh, source)
    conduction = stiffness
    fixed_temperatures = [prescribed[node] for node in fixed]
    free = np.setdiff1d(np.arange(mesh.num_nodes), fixed)
    solved = {}
    path = _spd_solve.SolverPath(preconditioner)

    def attempt(labels, offsets, regional, final=False):
        robin, outward, ambient = boundary_system(samples, labels, offsets)
        node_offsets = offsets[labels]
        rhs, stiffness = load, conduction
        if samples:
            rhs = load - outward + ambient
            stiffness = conduction + robin
        straddle = cross_scale = None
        if regional is not None:
            cross, cross_scale = _cross_region_rates(conduction, node_offsets)
            straddle = _convection_straddle(samples, node_offsets)
            rhs = rhs - cross - straddle
        if not (np.all(np.isfinite(stiffness.data)) and np.all(np.isfinite(rhs))):
            raise ValueError("assembled heat system exceeds floating-point range")
        fixed_values = {node: value - node_offsets[node] for node, value in prescribed.items()}

        def finish(increment, bulk_increment, contact_rate, final, correct):
            temperature = increment + node_offsets
            temperature[fixed] = fixed_temperatures
            residual = stiffness @ bulk_increment - rhs
            if contact_rate is not None:
                residual += contact_rate
            if not (np.all(np.isfinite(temperature)) and np.all(np.isfinite(residual))):
                raise ValueError("nonfinite heat solution or residual")
            solved["temperature"], solved["reference"] = temperature, node_offsets
            nodal_scale = abs(stiffness) @ np.abs(bulk_increment) + np.abs(rhs)
            if cross_scale is not None:
                nodal_scale += cross_scale
            if contact_rate is not None:
                nodal_scale += np.abs(contact_rate)
            scale = max(float(np.linalg.norm(nodal_scale, np.inf)), np.finfo(float).tiny)
            if len(free) and np.linalg.norm(residual[free], np.inf) > _RESIDUAL_TOLERANCE * scale:
                raise ValueError("heat solve failed the normalized free residual tolerance")
            reaction = np.zeros(mesh.num_nodes)
            reaction[fixed] = residual[fixed]
            convective = robin @ bulk_increment - ambient
            if straddle is not None:
                convective += straddle
            rates = (load, reaction, -outward, -convective)
            balance_scale = max(sum(float(np.abs(rate).sum()) for rate in rates), np.finfo(float).tiny)
            solved["scale"] = balance_scale
            imbalance = sum(float(rate.sum()) for rate in rates)
            balance_error = abs(imbalance) / balance_scale
            # 1e-10 of the throughput; a refusal that would end the call also allows the rounding floor of the
            # sum, and one that another solve follows still leads to it (galerkin._heat_balance)
            decision = balance_decision(balance_error, balance_scale, imbalance, float(nodal_scale.sum()),
                                        _BALANCE_TOLERANCE)
            if decision is None:
                refused = ValueError("heat solve failed the normalized heat balance tolerance")
                # the normalized balance that failed: |sum of the nodal rates| / sum of their magnitudes
                refused.balance_error = float(balance_error)
                raise refused
            if contact_rate is not None:
                # Check each original solid before the links joined its thermal graph.
                # Internal contact rates cancel in the global balance above.
                local = (*rates, -contact_rate)
                imbalance = sum(np.bincount(body, weights=rate) for rate in local)
                throughput = sum(np.bincount(body, weights=np.abs(rate)) for rate in local)
                roundoff = 32 * np.finfo(float).eps * np.bincount(body, weights=nodal_scale)
                if (not np.all(np.isfinite(imbalance) & np.isfinite(throughput) & np.isfinite(roundoff))
                        or np.any(np.abs(imbalance) > _BALANCE_TOLERANCE * throughput + roundoff)):
                    raise ValueError("thermal contact failed the heat balance on a connected solid")
            gradients, _ = _tet_gradients(mesh)
            # The reference differences inside a tetrahedron are exact, and zero inside a region.
            local = bulk_increment[mesh.tets] + (node_offsets[mesh.tets] - node_offsets[mesh.tets[:, :1]])
            if contact is None:
                given = rhs if cross_scale is None else rhs + cross
                correction = temperature_correction(conduction, robin if samples else None, given, bulk_increment,
                                                    node_offsets, free, correct)
                if correction is not None:
                    local += correction[mesh.tets] - correction[mesh.tets[:, :1]]
            flux = conduction_flux(k, np.einsum("tnd,tn->td", gradients, local))
            result = SteadyHeat3DResult(temperature, flux, load, reaction, residual, k, source,
                                        balance_error, fixed, outward, convective, contact_rate,
                                        _solver_path=path.report())
            if decision == "floor" and not final:
                raise FloorOnlyAcceptance(result)
            return result

        if contact is None and iterate and mesh.num_nodes - len(fixed_values) > _spd_solve.ITERATIVE_ABOVE:
            # Above _spd_solve.ITERATIVE_ABOVE free unknowns: conjugate gradients, accepted by a correction on
            # the recomputed residual (the rule is in _spd_solve). When the iteration is not accepted, or a
            # check below fails on its result, the direct solve of smaller systems follows and decides.
            # the default call is the one of earlier releases; "amg" adds only the keyword
            extra = {} if preconditioner == "diagonal" else {"preconditioner": preconditioner}

            def iterated_correction(rates):
                change = _spd_solve.iterate_dirichlet(stiffness, rates, dict.fromkeys(fixed_values, 0.0),
                                                      correction_limit=_CORRECTION_LIMIT, **extra)
                if change is None:
                    raise ValueError("the correction of the heat solve was not accepted")
                return change

            accepted = _spd_solve.iterate_dirichlet(stiffness, rhs, fixed_values,
                                                    correction_limit=_CORRECTION_LIMIT, counts=path.counts, **extra)
            path.iterated()
            if accepted is not None:
                try:
                    return finish(accepted, accepted, None, False, iterated_correction)
                except ValueError:
                    pass
            if not direct_fallback:
                raise ValueError(f"the heat system of {mesh.num_nodes - len(fixed_values):,} unknowns was not solved: the "
                                 "iteration was not accepted, and direct_fallback is off, so nothing was factorised")
        solved.clear()
        path.factorized = True
        contact_rate, factor = None, {}

        def direct_correction(rates):
            return _scipy_solve_dirichlet(stiffness, rates, dict.fromkeys(fixed_values, 0.0), factor=True, cache=factor,
                                          spd=True)

        try:
            if contact is None:
                increment = _solve_dirichlet(stiffness, rhs, fixed_values)
                bulk_increment = increment
            else:
                increment, bulk_increment, contact_rate = contact.solve(stiffness, rhs, fixed_values, links,
                                                                       node_offsets, contact_labels,
                                                                       contact_anchored)
        except (RuntimeError, ValueError) as exc:
            raise ValueError("singular or ill-conditioned constrained heat system") from exc
        return finish(increment, bulk_increment, contact_rate, final, direct_correction)

    # A reference guessed before the solve (an ambient, a parent's value) can sit far from a region
    # held by convection, and one reference cannot serve a soft region whose faces a large h holds
    # at different ambients: K u and H u then round about eps (|K| + |H|) |u| per row. When that
    # bound reaches 1e-12 of the heat-rate scale, or the solve is refused with a finite temperature,
    # the solve is repeated once from that temperature: nodes whose convection row outweighs their
    # conduction row get regions of their own (_convective_subregions), and every region without a
    # prescribed value takes its mean weighted by the conductance rows sum_j |K_ij| + |H_ij|. The
    # second solve decides. Otherwise the solve is the one of before, bit for bit.
    convective = boundary_system(samples, labels, offsets)[0]
    conduction_row = np.asarray(abs(conduction).sum(axis=1)).ravel()
    convection_row = np.asarray(abs(convective).sum(axis=1)).ravel()
    weight = conduction_row + convection_row
    is_fixed = np.zeros(mesh.num_nodes, dtype=bool)
    is_fixed[fixed] = True

    def second_references():
        """The labels and references of the second solve; None when it would repeat the first."""
        count, local = _convective_subregions(split, conduction_row, convection_row, convective, is_fixed)
        reference, own = _reference_temperatures(count, local, prescribed, ())
        if own.all():
            return None
        mean = _weighted_region_means(local, solved["temperature"], weight, count)
        reference[~own] = mean[~own]
        return local, reference

    try:
        result = attempt(labels, offsets, regional)
    except ValueError as exc:
        # Only a residual or balance refusal of a finite solution leaves its temperature here. A balance that
        # only the rounding floor accepts ends the call when no second solve follows.
        if "temperature" not in solved or (resolved := second_references()) is None:
            if isinstance(exc, FloorOnlyAcceptance):
                return exc.result
            raise
        return attempt(*resolved, True, final=True)
    bound = np.finfo(float).eps * float(weight @ np.abs(solved["temperature"] - solved["reference"]))
    if bound <= 1e-12 * solved["scale"] or (resolved := second_references()) is None:
        return result
    return attempt(*resolved, True, final=True)


def _radiating_3d(mesh, iterate, thermal_conductivity, prescribed_temperature, heat_source_density, motion,
                  inward_heat_flux, convection, thermal_contact_conductance, radiation, natural_convection=None,
                  enclosure_radiation=None):
    """The radiating (or naturally convecting) steady solve, or None when every emissivity and h0 is 0
    (the plain solve then runs)."""
    given = [name for name, value in (("radiation", radiation), ("natural_convection", natural_convection),
                                      ("enclosure_radiation", enclosure_radiation)) if value is not None]
    what = " and ".join(given)
    if motion is not None:
        raise ValueError(f"{what} is not supported with motion (a shape derivative of the nonlinear "
                         "radiating solve is not implemented)")
    _refuse_subnormal_volumes(mesh.volumes())
    k = region_property(mesh, thermal_conductivity, "thermal_conductivity", positive=True)
    source = element_source(mesh, 0.0 if heat_source_density is None else heat_source_density)
    exterior_faces = mesh.boundary_faces()
    prescribed = prescribed_nodes(mesh, exterior_faces, prescribed_temperature)
    samples = list(natural_faces(mesh, exterior_faces, prescribed, inward_heat_flux, convection))
    radiant = _surface_radiation_3d(mesh, exterior_faces, prescribed, radiation)
    natural = _natural_convection_3d(mesh, exterior_faces, prescribed, natural_convection)
    enclosure = _enclosure_radiation_3d(mesh, exterior_faces, prescribed, enclosure_radiation)
    radiant = radiant if radiant is not None and radiant.active else None
    natural = natural if natural is not None and natural.active else None
    enclosure = enclosure if enclosure is not None and enclosure.active else None
    parts = [part for part in (radiant, natural, enclosure) if part is not None]
    if not parts:
        return None
    radiating = parts[0] if len(parts) == 1 else _NonlinearFaces(*parts)
    if thermal_contact_conductance is not None and (
            not isinstance(thermal_contact_conductance, Mapping) or thermal_contact_conductance):
        raise ValueError(f"{what} is not supported with thermal contact")
    if (radiant is not None or enclosure is not None) and any(value <= 0 for value in prescribed.values()):
        raise ValueError("radiation needs absolute temperatures > 0 K; prescribed_temperature gives "
                         f"{min(prescribed.values())!r} K")
    pairs = mesh.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(mesh.num_nodes,) * 2)
    count, labels = connected_components(graph, directed=False)
    offsets, anchored = _reference_temperatures(count, labels, prescribed, samples)
    stiffness = _assemble_stiffness_3d(mesh, k).tocsr()
    _refuse_nonconservative(stiffness)
    load = _source_load_3d(mesh, source)
    (temperature, flux, reaction, residual, outward, convective, radiative, balance_error, fixed,
     history) = _solve_steady_radiating(mesh, radiating, stiffness=stiffness, k=k, load=load, prescribed=prescribed,
                                        samples=samples, labels=labels, offsets=offsets, anchored=anchored,
                                        balance_tolerance=_BALANCE_TOLERANCE,
                                        residual_tolerance=_RESIDUAL_TOLERANCE, own_faces=enclosure is None)
    if enclosure is not None:
        _warn_closure(enclosure, temperature, stacklevel=5)           # the caller of solve_steady_heat_3d (through its bound check)
    if natural is None and enclosure is None and enclosure_radiation is None:
        return SteadyHeat3DResult(temperature, flux, load, reaction, residual, k, source, balance_error, fixed,
                                  outward, convective, None, radiative, history)
    return SteadyHeat3DResult(temperature, flux, load, reaction, residual, k, source, balance_error, fixed,
                              outward, convective, None, *_part_rates(mesh, temperature, radiant, natural, enclosure,
                                                                      radiation, natural_convection,
                                                                      enclosure_radiation, history))


def _part_rates(mesh, temperature, radiant, natural, enclosure, radiation, natural_convection, enclosure_radiation,
                history):
    """(radiative, history, natural, enclosure) rates of a result: zeros for a term given with nothing active,
    None for a term not given."""
    def rate(part, given):
        if part is not None:
            return part.outward(temperature)
        return None if given is None else np.zeros(mesh.num_nodes)
    return (rate(radiant, radiation), history, rate(natural, natural_convection),
            rate(enclosure, enclosure_radiation))


def _model_3d(mesh, thermal_conductivity, prescribed_temperature, heat_source_density, motion, inward_heat_flux,
              convection, thermal_contact_conductance, radiation, natural_convection, enclosure_radiation=None):
    """The steady solve with a thermal conductivity model (galerkin._conductivity_model3d), with radiation and
    natural convection, when given, in the same Newton solve."""
    from ._conductivity_model3d import solve_steady_model
    if motion is not None:
        raise ValueError("a thermal conductivity model is not supported with motion (a shape derivative of the "
                         "nonlinear solve is not implemented)")
    if thermal_contact_conductance is not None and (
            not isinstance(thermal_contact_conductance, Mapping) or thermal_contact_conductance):
        raise ValueError("a thermal conductivity model is not supported with thermal contact")
    _refuse_subnormal_volumes(mesh.volumes())
    law = ConductivityLaw(mesh, thermal_conductivity, cells=mesh.tets)
    source = element_source(mesh, 0.0 if heat_source_density is None else heat_source_density)
    exterior_faces = mesh.boundary_faces()
    prescribed = prescribed_nodes(mesh, exterior_faces, prescribed_temperature)
    samples = list(natural_faces(mesh, exterior_faces, prescribed, inward_heat_flux, convection))
    radiant = _surface_radiation_3d(mesh, exterior_faces, prescribed, radiation)
    natural = _natural_convection_3d(mesh, exterior_faces, prescribed, natural_convection)
    enclosure = _enclosure_radiation_3d(mesh, exterior_faces, prescribed, enclosure_radiation)
    radiant = radiant if radiant is not None and radiant.active else None
    natural = natural if natural is not None and natural.active else None
    enclosure = enclosure if enclosure is not None and enclosure.active else None
    parts = [part for part in (radiant, natural, enclosure) if part is not None]
    faces = None if not parts else (parts[0] if len(parts) == 1 else _NonlinearFaces(*parts))
    if (radiant is not None or enclosure is not None) and any(value <= 0 for value in prescribed.values()):
        raise ValueError("radiation needs absolute temperatures > 0 K; prescribed_temperature gives "
                         f"{min(prescribed.values())!r} K")
    pairs = mesh.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(mesh.num_nodes,) * 2)
    count, labels = connected_components(graph, directed=False)
    offsets, anchored = _reference_temperatures(count, labels, prescribed, samples)
    load = _source_load_3d(mesh, source)
    error = RadiationNewtonError if radiant is not None or enclosure is not None else HeatNewtonError
    (temperature, flux, k, reaction, residual, outward, convective, radiative, balance_error, fixed,
     history) = solve_steady_model(mesh, law, faces, load=load, prescribed=prescribed, samples=samples, labels=labels,
                                   offsets=offsets, anchored=anchored, balance_tolerance=_BALANCE_TOLERANCE,
                                   residual_tolerance=_RESIDUAL_TOLERANCE, error=error, own_faces=enclosure is None)
    if enclosure is not None:
        _warn_closure(enclosure, temperature, stacklevel=5)           # the caller of solve_steady_heat_3d (through its bound check)
    return SteadyHeat3DResult(temperature, flux, load, reaction, residual, k, source, balance_error, fixed,
                              outward, convective, None, *_part_rates(mesh, temperature, radiant, natural, enclosure,
                                                                      radiation, natural_convection,
                                                                      enclosure_radiation, history))


@dataclass(frozen=True, eq=False)
class EnclosureViewFactors3D:
    """View factors among the exterior triangles of ``boundary_tags``.

    ``faces`` (F,3) node triples wound outward, in the order of the tags and of their faces; ``surfaces``
    the tag of each face; ``area`` (F,) face areas in m^2; ``view_factor`` (F,F), row i the fraction of the
    diffuse radiation leaving face i (on its outward side) that reaches face j first. Rows are computed
    independently, so reciprocity area[i]*view_factor[i,j] = area[j]*view_factor[j,i] holds to the
    accuracy of the rule; the solve uses the symmetrized form.
    """
    faces: np.ndarray
    surfaces: tuple
    area: np.ndarray
    view_factor: np.ndarray


def enclosure_view_factors_3d(mesh: Mesh3D, *, boundary_tags) -> EnclosureViewFactors3D:
    """The ``EnclosureViewFactors3D`` of the exterior triangles of ``boundary_tags`` (a sequence of face tags).

    Every exterior triangle of the mesh is opaque; at most 3000 faces (ValueError otherwise). See
    docs/packages/galerkin/enclosure_radiation_3d.md.
    """
    from ._enclosure_radiation3d import view_factors
    if not isinstance(mesh, Mesh3D):
        raise TypeError("enclosure_view_factors_3d takes a galerkin.Mesh3D (use from_mesher)")
    if isinstance(boundary_tags, (str, bytes, Mapping)) or not hasattr(boundary_tags, "__iter__"):
        raise ValueError("boundary_tags must be a sequence of exterior face tags")
    tags = list(boundary_tags)
    if not tags:
        raise ValueError("boundary_tags must name at least one exterior face tag")
    faces, surfaces, area, af = view_factors(mesh, tags)
    return EnclosureViewFactors3D(faces, tuple(surfaces), area, af/area[:, None])


# after the solve, the temperature bound check and the heat warning of the convective faces (they change no number)
solve_steady_heat_3d = _temperature_bounds.checked(_temperature_bounds.steady_3d)(
    solve_steady_heat_3d)
