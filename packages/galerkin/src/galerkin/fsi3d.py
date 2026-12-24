# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady fluid–structure interaction in 3D: the flow of ``galerkin.navier_stokes3d`` around a hyperelastic solid
of ``galerkin.hyperelasticity3d`` (St. Venant–Kirchhoff by default), in SI units.

``solve_fsi_steady_3d`` takes one conforming tetrahedral mesh (``Mesh3D``) holding a fluid and a solid region and
iterates a partitioned Dirichlet–Neumann fixed point on the displacement d of the solid's interface vertices:

- d moves the fluid mesh: it is extended into the fluid by a P1 Laplace problem per component whose element
  stiffness is scaled by 1/volume (small cells near the interface move almost rigidly) or is uniform; the motion is
  zero on the other fluid boundaries, except in the components a prescribed velocity leaves free there (a slip
  plane such as ``(None, None, 0.0)`` lets the mesh slide in its plane). The fluid's P2 mesh is the lift of the
  moved vertices, so its interface edge midpoints take the mean of their end vertices: the fluid's interface
  position is the linear interpolation T of d;
- the steady flow is solved on the moved mesh, no-slip on the interface (the flow is steady, so the mesh velocity
  is zero);
- the force of the fluid on the interface is the discrete momentum residual at the fluid's interface P2 degrees of
  freedom (consistent nodal forces, as ``fluid_boundary_force_3d``), and each of these forces loads the solid's P2
  node at the same place (vertex to vertex, edge midpoint to edge midpoint), as the 2D coupling does. Handing the
  midpoint forces to the vertices instead (T^T) keeps the total force but turns a pressure into point loads at the
  vertices of the quadratic solid, whose consistent load of a uniform pressure is zero there;
- the solid is solved by ``solve_hyperelastic_3d`` on its region, lifted to a straight-sided ``QuadraticMesh3D``,
  with these loads as nodal forces;
- IQN-ILS (interface quasi-Newton with an inverse least-squares Jacobian, by default) or Aitken relaxation updates
  d until the relative change of d is at most ``relative_tolerance``.

``fluid_boundary_force_3d`` gives the force a ``NavierStokes3DResult`` exerts on boundary tags by the same residual.
See docs/packages/galerkin/fsi3d.md.
"""
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _fsi3d_common as _shared
from . import _navier_stokes3d_krylov as _krylov
from . import _pressure_error
from . import _stokes3d_adapter as _adapter
from . import _stokes3d_common as _common
from ._fsi3d_common import THIN_CELL_RATIO, region_submesh_3d  # noqa: F401  (public names of this module)
from ._fsi3d_common import (int_at_least as _int_at_least, orientation as _orientation, positive as _positive,
                            wall_share as _wall_share)
from ._public import ResultSurface
from .core.checks import readonly_copy
from .fsi import FsiConvergenceError
from .hyperelasticity3d import HyperelasticConvergenceError, NeoHookean3DResult, solve_hyperelastic_3d
from .mesh3d import Mesh3D
from .navier_stokes import NavierStokesConvergenceError
from .navier_stokes3d import NavierStokes3DResult, solve_navier_stokes_3d
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["FsiConvergenceError", "SteadyFsi3DResult", "fluid_boundary_force_3d", "region_submesh_3d",
           "solve_fsi_steady_3d"]

#: a "direct" flow solve above this many unknowns warns with the memory it is estimated to need
DIRECT_WARNING_UNKNOWNS = 150_000
#: the measured peak of a "direct" solve_navier_stokes_3d (unknowns, GiB) the estimate is scaled from
_DIRECT_MEMORY_RECORD = (115_700, 2.9)
#: the solid's Newton tolerance (solve_hyperelastic_3d's relative_tolerance)
SOLID_TOLERANCE = 1e-10
#: a converged moved fluid tetrahedron below this fraction of its reference volume warns
SQUEEZE_WARNING = 0.3
_FIRST_RELAXATION = 0.5             # the first update (IQN-ILS has no columns yet; Aitken's start)
_IQN_FILTER = 1e-3                  # IQN-ILS: drop columns whose R diagonal is below this fraction of the largest
_POINTS, _WEIGHTS = _common.duffy(4)  # exact for the convective term (degree 5) on affine tetrahedra
_CHUNK = 2048


# ============================================================================= the fluid force

def _momentum_residual(qmesh, velocity, pressure, rho, mu):
    """The assembled momentum residual (n2, 3) of a Taylor–Hood flow on ``qmesh``: row (a, i) holds
    int rho ((u . grad) u)_i phi_a + mu (d_j u_i + d_i u_j) d_j phi_a - p d_i phi_a (no body force), by the collapsed
    4 x 4 x 4 Gauss rule; and int rho (u . grad) u dx (3,) by the same points."""
    linear = qmesh.linear_mesh
    gradients, volumes = _adapter.geometry(linear)
    values, deriv = _adapter.tet10_basis(_POINTS)                       # (Q, 10), (Q, 10, 4)
    U = np.asarray(velocity, dtype=float)
    P = np.asarray(pressure, dtype=float)
    out = np.zeros((qmesh.num_nodes, 3))
    convective = np.zeros(3)
    for start in range(0, qmesh.num_tets, _CHUNK):
        sl = slice(start, start + _CHUNK)
        tets = qmesh.tets[sl]
        w = 6.0 * volumes[sl, None] * _WEIGHTS[None, :]                  # (t, Q)
        grad = np.einsum("qnk,tki->tqni", deriv, gradients[sl])          # (t, Q, 10, 3)
        local = U[tets]                                                  # (t, 10, 3)
        u = np.einsum("qn,tnc->tqc", values, local)
        gu = np.einsum("tqnj,tnc->tqcj", grad, local)                    # du_c/dx_j
        p = np.einsum("qk,tk->tq", _POINTS, P[linear.tets[sl]])
        conv = rho * np.einsum("tqj,tqcj->tqc", u, gu)
        sym = mu * (gu + np.swapaxes(gu, -1, -2))
        re = (np.einsum("tq,qn,tqc->tnc", w, values, conv) + np.einsum("tq,tqcj,tqnj->tnc", w, sym, grad)
              - np.einsum("tq,tq,tqnc->tnc", w, p, grad))
        np.add.at(out, tets, re)
        convective += np.einsum("tq,tqc->c", w, conv)
    return out, convective


def _tag_nodes(qmesh, tags):
    if isinstance(tags, str):
        tags = (tags,)
    if isinstance(tags, (bytes, Mapping)) or not isinstance(tags, Sequence) or not len(tags):
        raise ValueError("tags must be a face tag or a nonempty sequence of face tags")
    found = []
    for tag in tags:
        if tag not in qmesh.tagged_faces or not len(qmesh.tagged_faces[tag]):
            raise ValueError(f"tag {tag!r} is not a nonempty exterior face tag of the result's mesh")
        found.append(np.asarray(qmesh.tagged_faces[tag]).ravel())
    return np.unique(np.concatenate(found))


def fluid_boundary_force_3d(result, tags, *, mass_density, dynamic_viscosity):
    """The force (F_x, F_y, F_z) in N that the fluid of a ``NavierStokes3DResult`` exerts on the boundary ``tags``
    (a tag or a sequence): minus the sum of the discrete momentum residual tested with w = e_i on the P2 nodes of
    those faces (vertices and edge midpoints), consistent with the discrete solution. mass_density and
    dynamic_viscosity are the flow's constants (scalars). The residual has no body-force term: for a flow driven by
    a body force the result leaves out the body force's share on those nodes. On a face whose velocity is prescribed
    only in some components the free components' residual is the solver's own (about zero)."""
    if not isinstance(result, NavierStokes3DResult):
        raise ValueError("result must be a galerkin.navier_stokes3d.NavierStokes3DResult")
    rho = _positive(mass_density, "mass_density")
    mu = _positive(dynamic_viscosity, "dynamic_viscosity")
    nodes = _tag_nodes(result.mesh, tags)
    residual, _c = _momentum_residual(result.mesh, result.velocity, result.pressure, rho, mu)
    return -residual[nodes].sum(axis=0)


def _scaled(value, scale):
    """A prescribed velocity or traction multiplied by ``scale`` (None components stay None)."""
    if scale == 1.0:
        return value
    if callable(value):
        return lambda points, f=value: scale * np.asarray(f(points), dtype=float)
    return tuple(None if v is None else scale * float(v) for v in value)


def _traction_load(qmesh, traction):
    """The consistent load (n2, 3) of ``traction`` on the P2 nodes of ``qmesh``, as the flow solver assembles it."""
    shim = _common.Problem.__new__(_common.Problem)
    shim.mesh, shim.n2 = qmesh, qmesh.num_nodes
    return shim.traction_load(traction).reshape(-1, 3)


def estimated_direct_memory_gib(unknowns):
    """The memory (GiB) a "direct" flow solve of this many unknowns is estimated to need: the measured 2.9 GiB at
    115,700 unknowns scaled with the square of the unknowns (sparse LU fill of 3D meshes; a rough estimate)."""
    n, gib = _DIRECT_MEMORY_RECORD
    return gib * (unknowns / n) ** 2


# ============================================================================= the coupled problem

@dataclass(frozen=True, eq=False)
class SteadyFsi3DResult(ResultSurface):
    """A steady 3D fluid–structure equilibrium.

    flow: the ``NavierStokes3DResult`` on the deformed fluid mesh of the last iteration. solid: the
    ``NeoHookean3DResult`` of ``solve_hyperelastic_3d`` (whatever the model) on ``solid_mesh``, the straight-sided
    ``QuadraticMesh3D`` of the solid region in its reference configuration. fluid_mesh: the fluid region's
    ``Mesh3D`` in the reference configuration. fluid_node_map and solid_node_map: the parent node of each fluid and
    solid vertex. fluid_interface_nodes (M,) and fluid_interface_force (M, 3) N: the fluid's interface P2 nodes
    (vertices, then edge midpoints) and the force of the fluid on each (minus the momentum residual, less any
    traction load there); interface_nodes (M,): the solid's P2 nodes at the same places, and interface_force (M, 3) N
    the loads handed to them; coupling_history: the relative interface changes of the iterations of the last load
    step, load_step_histories those of every load step; smallest_volume_ratio: the smallest volume of a moved fluid
    tetrahedron over its reference volume."""
    flow: NavierStokes3DResult
    solid: NeoHookean3DResult
    solid_mesh: QuadraticMesh3D
    fluid_mesh: Mesh3D
    fluid_node_map: np.ndarray
    solid_node_map: np.ndarray
    interface_nodes: np.ndarray
    interface_force: np.ndarray
    fluid_interface_nodes: np.ndarray
    fluid_interface_force: np.ndarray
    coupling_history: tuple
    load_step_histories: tuple
    smallest_volume_ratio: float

    BASIS = "3d"
    UNITS = MappingProxyType({"interface_force": "N", "fluid_interface_force": "N", "coupling_history": "1",
                              "smallest_volume_ratio": "1"})


def _prepare(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity, youngs_modulus, poisson_ratio,
             prescribed_displacement, model=None, fluid_region="fluid", solid_region="solid", coupling="iqn-ils",
             relative_tolerance=1e-8, iteration_limit=50, mesh_stiffness="volume", solver="direct",
             schur_complement=None, traction=None):
    """The checks and set-up of ``solve_fsi_steady_3d``: (_Problem, (tolerance, limit, coupling))."""
    shared = _shared.prepare(mesh, mass_density=mass_density, dynamic_viscosity=dynamic_viscosity,
                             prescribed_velocity=prescribed_velocity, youngs_modulus=youngs_modulus,
                             poisson_ratio=poisson_ratio, prescribed_displacement=prescribed_displacement, model=model,
                             fluid_region=fluid_region, solid_region=solid_region, coupling=coupling,
                             relative_tolerance=relative_tolerance, iteration_limit=iteration_limit,
                             mesh_stiffness=mesh_stiffness, solver=solver, traction=traction, stacklevel=4)
    fluid_q, unknowns = shared.fluid_q, shared.unknowns
    if solver == "gmres":
        stretch = _krylov.cell_stretch(fluid_q)
        if stretch > _krylov.STRETCH_LIMIT:
            warnings.warn(f"the fluid mesh has a tetrahedron whose longest edge is {stretch:.3g} times its shortest "
                          f"(above {_krylov.STRETCH_LIMIT:g}); solve_navier_stokes_3d's solver='gmres' is not validated "
                          "on stretched cells and may stall in the first coupling iteration; solver='direct' is the "
                          "validated choice there", UserWarning, stacklevel=3)
    if solver == "direct" and unknowns > DIRECT_WARNING_UNKNOWNS:
        warnings.warn(f"the flow has {unknowns} unknowns and solver='direct'; its sparse LU is estimated to need about "
                      f"{estimated_direct_memory_gib(unknowns):.0f} GiB (scaled from 2.9 GiB measured at 115,700 "
                      "unknowns); solver='gmres' needs far less", ResourceWarning, stacklevel=3)
    return _Problem(shared.fluid, shared.fmap, shared.solid_q, shared.smap, shared.interface, shared.extension,
                    shared.held_solid, prescribed_velocity, shared.rho, shared.mu, youngs_modulus, poisson_ratio,
                    shared.model, solver, schur_complement, traction), (shared.tolerance, shared.limit, shared.coupling)


class _Problem:
    """One coupled problem after its checks: ``evaluate(d, flow)`` is one Dirichlet–Neumann pass from the interface
    displacement d (moved mesh, flow, transfer, solid)."""

    def __init__(self, fluid, fmap, solid_q, smap, interface, extension, held_solid, prescribed_velocity, rho, mu,
                 youngs_modulus, poisson_ratio, model, solver, schur_complement, traction=None):
        self.latest = _pressure_error.Latest()
        self.fluid, self.fmap, self.solid_q, self.smap = fluid, fmap, solid_q, smap
        self.interface, self.extension, self.held_solid = interface, extension, held_solid
        self.rho, self.mu, self.youngs_modulus, self.poisson_ratio, self.model = rho, mu, youngs_modulus, poisson_ratio, model
        self.solver, self.schur_complement = solver, schur_complement
        self.fluid_q_edges = QuadraticMesh3D(fluid).edges
        self.X0 = np.asarray(fluid.nodes, dtype=float)
        self.sign = np.sign(_orientation(self.X0, fluid.tets))
        self.extent = float(np.max(np.ptp(self.X0, axis=0)))
        self.velocity_bc = dict(prescribed_velocity)
        self.velocity_bc["interface"] = (0.0, 0.0, 0.0)
        self.traction = None if traction is None else dict(traction)
        self.positions = self.X0
        self.share_faces, self.share_held, self.share_tags = _shared.share_faces(QuadraticMesh3D(fluid), interface,
                                                                                 prescribed_velocity)

    def fluid_force(self, flow, traction):
        """The force (M, 3) of the fluid on the solid at the fluid's interface P2 nodes."""
        residual, _conv = _momentum_residual(flow.mesh, flow.velocity, flow.pressure, self.rho, self.mu)
        # an interface node on another face: the residual there is the reaction of the boundary around it, the
        # interface's share and the other face's. A traction face's share is its traction load (a face without data:
        # zero); a face with a prescribed velocity takes, in the components it holds, the integral of its discrete
        # traction (and zero, its natural traction, in a free one)
        if traction is not None:
            residual = residual - _traction_load(flow.mesh, traction)
        residual = residual - _wall_share(flow.mesh, flow.velocity, flow.pressure, self.mu, self.share_faces,
                                          self.share_held)
        return -residual[self.interface.nodes]

    def volume_ratio(self):
        """The smallest volume of a tetrahedron of the last moved fluid mesh over its reference volume."""
        return float(np.min(_orientation(self.positions, self.fluid.tets) / _orientation(self.X0, self.fluid.tets)))

    def evaluate(self, d, flow, k, history, scale=1.0, where=""):
        """(flow, fluid interface force, solid loads, solid result, new interface displacement) from d, with the
        inflow and the tractions multiplied by ``scale`` (a load step)."""
        fluid, interface = self.fluid, self.interface
        values = np.zeros((fluid.num_nodes, 3))
        values[interface.vertices] = d
        x = self.X0 + self.extension.motion(values)
        bad = np.flatnonzero(_orientation(x, fluid.tets) * self.sign <= 0)
        if len(bad):
            raise FsiConvergenceError(f"the moved fluid mesh inverts or collapses tetrahedron {int(bad[0])} of the "
                                      f"fluid region ({len(bad)} such) in coupling iteration {k}{where}", history)
        self.positions = x
        moved = Mesh3D(x, fluid.tets, tagged_faces=fluid.tagged_faces)
        velocity_bc = {tag: _scaled(v, scale) for tag, v in self.velocity_bc.items()}
        traction = None if self.traction is None else {tag: _scaled(v, scale) for tag, v in self.traction.items()}
        try:
            flow = self.latest(solve_navier_stokes_3d, moved, mass_density=self.rho, dynamic_viscosity=self.mu,
                               prescribed_velocity=velocity_bc, traction=traction,
                               initial_velocity=None if flow is None else np.asarray(flow.velocity),
                               solver=self.solver, schur_complement=self.schur_complement)
        except ValueError as error:
            if "two values" not in str(error):
                raise
            moved_by = float(np.max(np.linalg.norm(d, axis=1))) if len(d) else 0.0
            raise ValueError(f"coupling iteration {k}{where}: {error}. The node is an interface node that also lies on "
                             f"a fluid face with a prescribed velocity ({', '.join(map(repr, self.share_tags))}); the "
                             "interface is no-slip (its velocity is zero), and the velocity prescribed on that face, "
                             "evaluated where the solid has moved the node (the interface moves by up to "
                             f"{moved_by:.3g} m now), is not zero. Hold the solid's interface edge on that face "
                             "(prescribed_displacement), or prescribe a velocity there that is zero wherever the moving "
                             "interface can meet the face") from error
        except NavierStokesConvergenceError as error:
            text = (str(error).replace("a Reynolds-number continuation through initial_velocity may help",
                                       "a ramp of the inflow through load_steps may help")
                    .replace("gradually through initial_velocity", "gradually through load_steps"))
            raise FsiConvergenceError(f"the flow solve failed in coupling iteration {k}{where}: {text}",
                                      history) from error
        if not np.array_equal(flow.edges, self.fluid_q_edges):
            raise RuntimeError("the moved fluid mesh changed its P2 numbering")
        fluid_force = self.fluid_force(flow, traction)
        nodes, load = interface.transfer(fluid_force)
        force = {}
        for n, f in zip(np.asarray(nodes).tolist(), load):
            force[int(n)] = tuple(np.asarray(force.get(int(n), (0.0, 0.0, 0.0))) + f)
        try:
            sres = solve_hyperelastic_3d(self.solid_q, youngs_modulus=self.youngs_modulus,
                                         poisson_ratio=self.poisson_ratio, prescribed_displacement=self.held_solid,
                                         model=self.model, force=force, load_steps=1, relative_tolerance=SOLID_TOLERANCE,
                                         check_stability=False)
        except HyperelasticConvergenceError as error:
            raise FsiConvergenceError(f"the solid solve failed in coupling iteration {k}{where}: {error}; a ramp "
                                      "through load_steps may help", history) from error
        return flow, fluid_force, load, sres, np.asarray(sres.displacement)[interface.solid_vertices]


def solve_fsi_steady_3d(mesh, *, mass_density, dynamic_viscosity, prescribed_velocity, youngs_modulus, poisson_ratio,
                        prescribed_displacement, model=None, fluid_region="fluid", solid_region="solid",
                        coupling="iqn-ils", relative_tolerance=1e-8, iteration_limit=50, mesh_stiffness="volume",
                        solver="direct", schur_complement=None, traction=None, load_steps=1):
    """Steady 3D fluid–structure interaction on one conforming ``Mesh3D`` with a fluid and a solid region; returns a
    :class:`SteadyFsi3DResult`.

    mesh: a galerkin ``Mesh3D`` (for example ``galerkin.from_mesher`` of ``meshine.extrude``) with exactly the two
    regions ``fluid_region`` and ``solid_region``, sharing the nodes of their interface faces; every exterior face
    tagged, and no tag named "interface" (the coupling names the shared faces so).
    mass_density (kg/m^3) and dynamic_viscosity (Pa s): the fluid's constants. prescribed_velocity {tag: value}: the
    fluid's exterior face tags as in ``solve_navier_stokes_3d`` (a constant 3-vector, with None for a free component,
    or a callable of the points); the interface is no-slip; a fluid face without data is traction free
    (do-nothing); traction {tag: value} gives a fluid face the traction sigma n (Pa), as in ``solve_navier_stokes_3d``.
    A fluid whose every face holds its normal velocity (with the deforming solid closing the rest) is refused; a face
    with no data, a traction, or a free normal component (``(None, 0.0, 0.0)`` on a face normal to x) keeps it open.
    load_steps (1): the inflow and the tractions are ramped in this many equal steps, each coupled to the tolerance
    from the state of the step before (for a soft solid or a fast flow that fails from rest).
    youngs_modulus (Pa), poisson_ratio and model: the solid's material in ``solve_hyperelastic_3d`` (model None is
    ``StVenantKirchhoff()``, the law of the benchmarks; any of its models is accepted). prescribed_displacement
    {tag: (u_x, u_y, u_z)} in m on the solid's exterior face tags, None for a free component (for example
    ``(None, None, 0.0)`` on a plane-strain side); it holds every P2 node of those faces. The solid's Newton
    iteration runs to ``SOLID_TOLERANCE`` (1e-10) in one load step (halved by the solver when it fails). The fluid's
    interface P2 forces load the solid's P2 nodes at the same places.
    coupling: "iqn-ils" (default) or "aitken"; both start with the relaxation 0.5. relative_tolerance: the coupling
    stops when the change of the interface displacement is at most this fraction of its size (1e-8); after
    ``iteration_limit`` (50) updates FsiConvergenceError is raised with the change history, and no result.
    mesh_stiffness: "volume" (the extension's element stiffness 1/volume, default) or "uniform".
    solver and schur_complement: the flow's linear solver, as in ``solve_navier_stokes_3d``; a "direct" request
    above 150,000 unknowns warns (ResourceWarning) with the memory it is estimated to need, and "gmres" on a fluid
    mesh whose tetrahedra are stretched beyond the flow solver's validated edge ratio (4) warns (UserWarning) before
    the first solve.
    A moved fluid mesh that inverts a tetrahedron raises FsiConvergenceError naming it; a flow or solid solve that
    fails raises FsiConvergenceError with that error chained. Regions that share no
    interface, a third region, a tag "interface" and an enclosed fluid are refused (ValueError). A converged state
    whose moved fluid mesh has a tetrahedron squeezed below ``SQUEEZE_WARNING`` (0.3) of its reference volume warns
    (UserWarning)."""
    problem, (tolerance, limit, coupling) = _prepare(
        mesh, mass_density=mass_density, dynamic_viscosity=dynamic_viscosity, prescribed_velocity=prescribed_velocity,
        youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, prescribed_displacement=prescribed_displacement,
        model=model, fluid_region=fluid_region, solid_region=solid_region, coupling=coupling,
        relative_tolerance=relative_tolerance, iteration_limit=iteration_limit, mesh_stiffness=mesh_stiffness,
        solver=solver, schur_complement=schur_complement, traction=traction)
    steps = _int_at_least(load_steps, "load_steps", 1)
    interface = problem.interface
    d = np.zeros((len(interface.vertices), 3))
    flow, histories = None, []
    for step in range(1, steps + 1):
        where = "" if steps == 1 else f" of load step {step} of {steps}"
        flow, d, fluid_force, load, sres, history = _couple(problem, d, flow, step / steps, where, tolerance, limit,
                                                            coupling)
        histories.append(tuple(history))
    problem.latest.warn()
    ratio = problem.volume_ratio()
    if ratio < SQUEEZE_WARNING:
        warnings.warn(f"the converged fluid mesh squeezes a tetrahedron to {ratio:.3g} of its reference volume (below "
                      f"{SQUEEZE_WARNING:g}); the flow there is computed on badly shaped cells: refine near the "
                      "interface or use mesh_stiffness='volume'", UserWarning, stacklevel=2)
    return SteadyFsi3DResult(flow=flow, solid=sres, solid_mesh=problem.solid_q, fluid_mesh=problem.fluid,
                             fluid_node_map=readonly_copy(problem.fmap), solid_node_map=readonly_copy(problem.smap),
                             interface_nodes=readonly_copy(interface.solid_nodes),
                             interface_force=readonly_copy(load),
                             fluid_interface_nodes=readonly_copy(interface.nodes),
                             fluid_interface_force=readonly_copy(fluid_force), coupling_history=histories[-1],
                             load_step_histories=tuple(histories), smallest_volume_ratio=ratio)


def _couple(problem, d, flow, scale, where, tolerance, limit, coupling):
    """One load step: the Dirichlet–Neumann iteration from d to the tolerance."""
    history, res_hist, out_hist = [], [], []
    prev_r, omega = None, _FIRST_RELAXATION
    for k in range(limit + 1):
        flow, fluid_force, load, sres, out = problem.evaluate(d, flow, k, history, scale, where)
        r = (out - d).ravel()
        size = max(float(np.linalg.norm(out)), 1e-14 * problem.extent)
        change = float(np.linalg.norm(r)) / size
        history.append(change)
        if change <= tolerance:
            break
        if k == limit:
            raise FsiConvergenceError(f"the coupling did not converge in {limit} iterations{where} (last change "
                                      f"{change:.3e})", history)
        if coupling == "aitken":
            if prev_r is not None:
                dr = r - prev_r
                den = float(dr @ dr)
                if den > 0:
                    omega = -omega * float(prev_r @ dr) / den
            prev_r = r
            d = d + omega * (out - d)
            continue
        res_hist.append(r)
        out_hist.append(out.ravel())
        V = [res_hist[i] - res_hist[i - 1] for i in range(len(res_hist) - 1, 0, -1)][:len(r)]
        W = [out_hist[i] - out_hist[i - 1] for i in range(len(out_hist) - 1, 0, -1)][:len(r)]
        while V:
            Q, Rm = np.linalg.qr(np.stack(V, axis=1))
            diag = np.abs(np.diag(Rm))
            low = np.flatnonzero(diag < _IQN_FILTER * max(float(diag.max()), np.finfo(float).tiny))
            if not len(low):
                break
            del V[int(low.max())], W[int(low.max())]                   # the oldest offending column
        if V:
            d = (out.ravel() + np.stack(W, axis=1) @ np.linalg.solve(Rm, -(Q.T @ r))).reshape(d.shape)
        else:
            d = d + _FIRST_RELAXATION * (out - d)
    return flow, out, fluid_force, load, sres, history
