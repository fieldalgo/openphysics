# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D time-harmonic eddy currents (A*-V) on lowest-order Nedelec tetrahedra, and impedance.

Internal module, consistent units (SI here: metres, siemens per metre, ohms, henries): not part of
galerkin's public API. It computes in exp(+j omega t) (engineering convention: Z = R + j omega L);
a public surface would convert at its boundary (galerkin._conventions). See
docs/packages/galerkin/eddy_current_3d.md.

Equation, for the modified vector potential A (E = -j omega A - V grad phi0 in a driven conductor):

    curl(nu curl A) + j omega sigma A = -sigma V grad phi0,     nu = 1/(mu0 mu_r)

- phi0 is the unit-voltage DC potential of a solid conductor between two terminal face sets on flux
  walls (galerkin.magnetostatics3d.conduction_current_density); V is its terminal voltage. The
  conductor current is the variationally consistent I = int sigma (j omega A + V grad phi0) . grad phi0.
- Boundaries as in magnetostatics3d: flux walls carry n x A = n x A_wall (zero, or a given complex
  field); every other exterior face is natural (n x H = 0).
- Gauge: sigma j omega M removes the gradient kernel inside conductors, so a gradient is in the kernel
  of the whole operator only if its potential is constant on every connected (conductor + wall)
  group. The tree of magnetostatics3d is reused with the conducting tetrahedra's edges joined into
  those super nodes: the tree runs through air edges only, and every conductor edge is an unknown.
  No parameter. A stranded coil through a hole of the mesh is refused (galerkin._mesh_holes3d).

Excitations: k voltage-driven conductors give the admittance Y (I_j for V_k = 1) and Z = Y^-1;
alternatively, no driven conductor and a wall field (an applied AC field).

Stranded coils (sigma = 0 in their region, no eddy current): a given divergence-free current
density w per ampere (A/m^2 per A), loaded as I int w . W_e; flux linkage lambda = b_w . a and
V = R_dc I + j omega lambda (R_dc given; losses inside the strands are not modelled). Ports are
solved one column each -- solid conductors at 1 V, stranded coils at 1 A -- and the hybrid matrix
[I_solid; V_stranded] = H [V_solid; I_stranded] gives the impedance Z (every port current driven)
and Y = Z^-1 (every port voltage driven) by algebra: there is no bordered solve, and a
voltage-driven stranded coil is available only through Y = Z^-1. Y is omitted (None) when Z is
numerically singular, sigma_min(Z) <= 1e-10 sigma_max(Z): dependent ports, such as two coils on one
winding without resistance, have no voltage drive. port_coefficients maps port
currents or voltages to the column weights of the superposed field. The loss is
P = 1/2 int sigma |E|^2 with peak phasors. NumPy and SciPy only; sigma and mu_r real.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.constants import mu_0

from . import _mesh_holes3d, _return_path
from . import _eddy3d_motion
from ._coincident_faces3d import CoincidentBoundaryFacesWarning  # noqa: F401  (re-exported)
from ._coincident_faces3d import warn_coincident_boundary_faces
from ._eddy3d_motion import MovingConductorPecletWarning, Rotation, Translation  # noqa: F401  (re-exported)
from ._pivot_check import clearly_regular as _clearly_regular
from .core.checks import real_array
from .core.dissection import cross_section, dissected_factor, nested_dissection
from .core.spaces import EdgeSpace3D
from .core.tets import tet_gradients
from .edge3d import assemble_curlcurl_3d, assemble_edge_grad_3d, assemble_edge_mass_3d
from ._magnetostatics3d_common import EDGE_HEADS as _J
from ._magnetostatics3d_common import EDGE_TAILS as _I
from ._magnetostatics3d_common import check_driven_metal as _check_driven_metal
from ._magnetostatics3d_common import curls as _curls
from ._magnetostatics3d_common import current_load as _load
from ._magnetostatics3d_common import gauge as _gauge
from ._magnetostatics3d_common import region_mask as _region_mask
from ._magnetostatics3d_common import reluctivity as _nu
from ._magnetostatics3d_common import wall_faces as _wall_faces
from .magnetostatics3d import compatibility_residual, conduction_current_density
from .mesh3d import Mesh3D
from ._conductor_cells import ConductorLossWarning, cell_losses, excess_of, note_loss
from ._wave_cells import SkinDepthWarning, note_skin
from .core.solve import splu


def _conductivity(mesh, value):
    if isinstance(value, dict):
        raise TypeError("electrical_conductivity: a scalar or a per-tetrahedron array "
                        "(region_conductivity builds one from region names)")
    sigma = real_array(value, "electrical_conductivity")
    if sigma.ndim == 0:
        sigma = np.full(mesh.num_tets, float(sigma))
    if sigma.shape != (mesh.num_tets,):
        raise ValueError(f"electrical_conductivity must be a scalar or shape ({mesh.num_tets},), got "
                         f"{sigma.shape}")
    if np.any(sigma < 0):
        raise ValueError("electrical_conductivity must be >= 0")
    return sigma


def region_conductivity(mesh: Mesh3D, values: dict, default: float = 0.0) -> np.ndarray:
    """Per-tetrahedron sigma from {region name: sigma}; unnamed regions take ``default``."""
    sigma = np.full(mesh.num_tets, float(default))
    for name, v in values.items():
        sigma[_region_mask(mesh, name)] = float(v)
    return sigma


@dataclass(frozen=True)
class Conductor:
    """A voltage-driven solid conductor: region name(s) and (inflow, outflow) terminal faces.

    Refused: a terminal that shares nodes with the metal of another conductor, and undriven metal of other regions in
    contact with it that meets a flux wall. Metal in contact short of the walls carries a part of the current. Conductors
    joined only away from their terminals are coupled, the second terminals of all at one 0 V."""
    regions: object
    terminals: tuple


@dataclass(frozen=True)
class StrandedCoil:
    """A stranded coil: current density (T, 3) per ampere (vanishing where sigma > 0, to 1e-9 of its
    largest value) and DC resistance (ohm)."""
    current_density: object
    resistance: float = 0.0


@dataclass(frozen=True)
class EddyCurrent3DResult:
    """Fields per excitation (last axis k): A edge dofs (E, k) in Wb, B (T, 3, k) in T, loss (k,) W.

    Columns: the n solid conductors at V = 1 V, then the m stranded coils at I = 1 A, then the wall
    excitation if any. impedance (p, p) in ohm and admittance = impedance^-1 in S over the p = n + m
    ports (solid first); admittance is None when the impedance is numerically singular (dependent ports:
    sigma_min(Z) <= 1e-10 sigma_max(Z)), and a voltage drive is then refused; current (n, k) A of the solid conductors; electric (E, k) the edge dofs of
    E in V; hybrid (p, p) maps [V_solid; I_stranded] to [I_solid; V_stranded]; stranded_voltage
    (m, k) V; stranded_load (E, m) the loads b_w; compatibility of the stranded loads.
    exp(+j omega t).
    """
    mesh: Mesh3D
    space: EdgeSpace3D
    gauge: object
    angular_frequency: float
    vector_potential: np.ndarray
    electric_field: np.ndarray
    magnetic_flux_density: np.ndarray
    dissipated_power: np.ndarray
    current: np.ndarray
    admittance: np.ndarray | None
    impedance: np.ndarray
    potentials: np.ndarray        # (N, n) unit DC potentials phi0 of the driven conductors
    conductance: np.ndarray       # (E, E) sigma mass matrix, for post-processing
    stiffness: sp.csr_array
    hybrid: np.ndarray | None = None
    stranded_voltage: np.ndarray | None = None
    stranded_load: np.ndarray | None = None
    stranded_resistance: np.ndarray | None = None
    compatibility: float = 0.0
    solver_info: dict | None = None   # solver="hx-pcg": path, per-column iterations and corrections, levels
    # with motion: per moving body (b) and column (k); None without motion
    motion_info: dict | None = None
    lorentz_force: np.ndarray | None = None     # (b, 3, k) N: int J x B (omega = 0) or 1/2 Re int J x B* (omega > 0)
    lorentz_torque: np.ndarray | None = None    # (b, 3, k) N m about the axis point (rotation) or the origin
    body_loss: np.ndarray | None = None         # (b, k) W
    #: (k,) the estimated part by which the cells make the loss of the solid metal too high (inf: more than twofold); None at omega = 0 and with
    #: motion. It holds for metal up to about a skin depth thick; in thicker metal it is too strict and may be far too large
    loss_excess: np.ndarray | None = None


def solve_eddy_current_3d(mesh: Mesh3D, *, angular_frequency, electrical_conductivity,
                          relative_permeability=1.0, flux_walls=(), conductors=(),
                          stranded_coils=(), wall_vector_potential=None, tree="bfs",
                          space: EdgeSpace3D | None = None, solver="direct", motion=(),
                          accept_peclet=False) -> EddyCurrent3DResult:
    """curl(nu curl A) + j omega sigma A = -sigma V grad phi0; see the module docstring.

    conductors: Conductor entries driven one at a time at 1 V (the others at 0 V, i.e. shorted
    through their walls). stranded_coils: StrandedCoil entries driven one at a time at 1 A (the
    others open: no current). wall_vector_potential: callable (P, 3) -> complex (P, 3) in Wb/m, imposed
    on the flux walls for an extra excitation (appended after the conductor columns) with all
    conductors at 0 V. At least one excitation is required.

    solver: "direct" (default: the tree-cotree gauge and SuperLU) or "hx-pcg" (COCG on every
    edge off the flux walls with a real auxiliary-space preconditioner, galerkin._curl_iterate; needs the
    optional PyAMG dependency, galerkin[amg]). If any column is not accepted, every column is solved
    directly; ``solver_info`` says which ran.

    motion: Translation / Rotation entries (galerkin._eddy3d_motion): the sources are at rest and the conductor
    moves through the mesh, J = sigma (E + v x B); velocity in m/s, angular velocity in rad/s. The body's shape
    must not change under the motion. With omega > 0 the system gains the motional matrix (not symmetric: direct
    solve, COLAMD ordering); angular_frequency=0 solves the steady problem with a nodal potential in the conductors
    (A-phi; phi = 0 on flux walls). An element Peclet number mu sigma |v| h / 2 above 1 is refused unless
    accept_peclet=True (then MovingConductorPecletWarning). A zero velocity is no motion.

    SkinDepthWarning when the cells on a conductor's surface are higher than half its skin depth. ConductorLossWarning when the loss of a region
    is estimated to be more than 5 % too high (``loss_excess``), as in a sheet thinner than that depth in a field along it: with n cells through its
    thickness d, of length l along the current, its loss is about (1/n^2 + (l/d)^2)/2 too high. Not estimated with motion.
    """
    if solver not in ("direct", "hx-pcg"):
        raise ValueError(f'solver must be "direct" or "hx-pcg", got {solver!r}')
    if solver == "hx-pcg":
        from . import _amg
        _amg.require('solver="hx-pcg"')
    if not isinstance(mesh, Mesh3D):
        raise TypeError("mesh must be a galerkin Mesh3D")
    w = real_array(angular_frequency, "angular_frequency")
    if w.ndim != 0 or not w >= 0:
        raise ValueError("angular_frequency must be a real scalar >= 0 (0: steady, with or without motion)")
    w = float(w)
    sigma = _conductivity(mesh, electrical_conductivity)
    permeability, nu = _nu(mesh, relative_permeability)
    warn_coincident_boundary_faces(mesh)
    moving = None
    motion_info = None
    if motion is None or isinstance(motion, (str, bytes)):
        raise TypeError("motion must be a sequence of Translation / Rotation entries (() for none), got "
                        f"{type(motion).__name__}")
    if not isinstance(motion, (Translation, Rotation)):
        try:
            motion = tuple(motion)                   # a generator is read once, here
        except TypeError:
            raise TypeError("motion must be a sequence of Translation / Rotation entries (() for none), got "
                            f"{type(motion).__name__}") from None
    if isinstance(motion, (Translation, Rotation)) or len(motion):
        moving = _eddy3d_motion.check_motion(mesh, motion, sigma)
        pe = _eddy3d_motion.peclet_numbers(mesh, sigma, 1.0 / nu, moving)
        motion_info = _eddy3d_motion.peclet_check(mesh, pe, moving, accept_peclet)
        motion_info["interface_flux"] = list(moving.interface_flux)
        motion_info["formulation"] = "A-phi steady" if w == 0 else "A* time-harmonic"
        if moving.is_zero:
            moving = None                           # a zero velocity is no motion: bytes as without it
    if (moving is not None or w == 0) and solver != "direct":
        raise ValueError('solver="hx-pcg" takes neither motion nor angular_frequency=0 (the moving system is not '
                         'symmetric): use solver="direct"')
    if w == 0 and list(conductors):
        raise ValueError("angular_frequency=0 takes no voltage-driven conductors (a DC drive is magnetostatics' "
                         "conduction solve); drive stranded coils or a wall field")
    conductors = list(conductors)
    stranded = list(stranded_coils)
    if not conductors and not stranded and wall_vector_potential is None:
        raise ValueError("give at least one driven conductor, stranded coil or a wall_vector_potential")
    space = space or EdgeSpace3D(mesh)
    walls = _wall_faces(mesh, flux_walls)
    if moving is not None:
        import warnings
        crossing, worst = _eddy3d_motion.flux_wall_exits(mesh, moving, walls)
        source = np.zeros(mesh.num_tets, dtype=bool)                # where the source currents flow
        for c in stranded:
            if isinstance(c, StrandedCoil):
                J = real_array(c.current_density, "current_density")
                if J.shape == (mesh.num_tets, 3):
                    source |= np.any(J != 0, axis=1)
        for c in conductors:
            if isinstance(c, Conductor):
                source |= _region_mask(mesh, c.regions)
        cells = _eddy3d_motion.skin_cells(mesh, sigma, 1.0 / nu, moving, w, source)
        image = _eddy3d_motion.wall_image_estimate(mesh, moving, 1.0 / (mu_0 * nu), walls)
        motion_info.update(flux_wall_exits=crossing, skin_cells=cells, wall_image=image)
        if image > 0.03:
            warnings.warn(f"a moving permeable body is close to the flux walls: their image may change its magnetisation "
                          f"by about {image:.2g} (chi (radius/distance)^2); move the walls farther",
                          _eddy3d_motion.MovingConductorBoundaryWarning, stacklevel=2)
        if crossing:
            warnings.warn(f"a moving conductor crosses a flux wall on {crossing} faces (|v_hat . n| up to {worst:.3g}): "
                          "the wall pins the tangential A where the conductor carries its field out and a thin layer "
                          "forms there; leave those faces natural (n x H = 0) instead",
                          _eddy3d_motion.MovingConductorBoundaryWarning, stacklevel=2)
        if cells < 2.0:
            warnings.warn(f"a moving conductor's skin layer has {cells:.3g} cells (at least 2 are needed: a mesh with "
                          "Peclet numbers below 1 can still leave the layer across the thickness unresolved)",
                          _eddy3d_motion.MovingConductorBoundaryWarning, stacklevel=2)
    conducting = sigma > 0
    if w > 0:
        coarse = note_skin(mesh, sigma, permeability, w, stacklevel=2)
    merged = np.unique(space.tet_edges[conducting]) if conducting.any() else None
    if w == 0:                                   # steady: the magnetostatic gauge, phi carries the conductors
        merged = None
    gauge = _gauge(space, walls, tree, merged_edges=merged)
    if len(gauge.wall_edges):
        wall_nodes = np.unique(walls)
    else:
        wall_nodes = np.zeros(0, dtype=int)

    potentials, driven = [], {}
    for k, c in enumerate(conductors):
        if not isinstance(c, Conductor):
            raise TypeError("conductors must be Conductor(regions, terminals) entries")
        mask = _region_mask(mesh, c.regions)
        if not np.all(sigma[mask] > 0):
            raise ValueError(f"conductor {c.regions!r} has tetrahedra with zero conductivity")
        for f in c.terminals:
            if not np.isin(np.unique(np.asarray(f, dtype=int)), wall_nodes).all():
                raise ValueError("a driven conductor's terminals must lie on flux walls")
        driven[f"conductor {k} (region {c.regions!r})"] = (mask, c.terminals)
        _, info = conduction_current_density(mesh, c.regions, current=1.0, terminals=c.terminals)
        potentials.append(info["potential"])
    if driven:
        _check_driven_metal(mesh, sigma, walls, driven)
        one_way = _return_path.Walls(mesh, sigma, walls, driven).one_way
        if one_way:
            raise ValueError("no impedance exists: "
                             + _return_path.words(one_way, "model the return conductor as metal without an entry in conductors"))
    phi = np.stack(potentials, axis=1) if potentials else np.zeros((mesh.num_nodes, 0))
    d = (phi[space.edges[:, 1]] - phi[space.edges[:, 0]])        # (E, n): grad phi0 as edge dofs

    K = assemble_curlcurl_3d(space, nu).tocsr()
    Ms = assemble_edge_mass_3d(space, sigma).tocsr()
    S = (K + 1j * w * Ms).tocsr()
    n, m = len(conductors), len(stranded)
    ncol = n + m + (wall_vector_potential is not None)
    bw = np.zeros((space.num_edges, m))
    rdc = np.zeros(m)
    for k, c in enumerate(stranded):
        if not isinstance(c, StrandedCoil):
            raise TypeError("stranded_coils must be StrandedCoil(current_density, resistance) entries")
        J = real_array(c.current_density, "current_density")
        if J.shape != (mesh.num_tets, 3):
            raise ValueError(f"a stranded coil's current_density must be ({mesh.num_tets}, 3)")
        if np.abs(J[conducting]).max(initial=0.0) > 1e-9 * np.abs(J).max(initial=0.0):
            raise ValueError("a stranded coil's current density must vanish where sigma > 0")
        rdc[k] = float(real_array(c.resistance, "resistance"))
        if not np.isfinite(rdc[k]) or rdc[k] < 0:
            raise ValueError("a stranded coil's resistance must be finite and >= 0")
        bw[:, k] = _load(space, J)[:, 0]
    compat = max((compatibility_residual(gauge, bw[:, k]) for k in range(m)), default=0.0)
    if compat > 1e-10:
        raise ValueError(f"a stranded coil's current density is not divergence free on the mesh "
                         f"(compatibility {compat:.2e})")
    edges = _mesh_holes3d.regular_edges(space, gauge, {f"stranded coil {k}": bw[:, k] for k in range(m)},
                                        conducting=None if w == 0 else conducting)
    a = np.zeros((space.num_edges, ncol), dtype=complex)
    rhs_full = np.zeros((space.num_edges, ncol), dtype=complex)
    rhs_full[:, :n] = -(Ms @ d)                                 # V_k = 1 in column k
    rhs_full[:, n:n + m] = bw                                    # I_k = 1 A in column n + k
    if wall_vector_potential is not None:
        p = space.mesh.nodes
        lo, hi = p[space.edges[gauge.wall_edges, 0]], p[space.edges[gauge.wall_edges, 1]]
        dofs = np.zeros(len(gauge.wall_edges), dtype=complex)
        x, wq = np.polynomial.legendre.leggauss(6)
        for ti, wi in zip(0.5 * (x + 1.0), wq):
            F = np.asarray(wall_vector_potential(lo + ti * (hi - lo)), dtype=complex)
            dofs += 0.5 * wi * np.einsum("ed,ed->e", F, hi - lo)
        if not np.all(np.isfinite(dofs)):
            raise ValueError("wall_vector_potential returned values that are not finite on the flux walls")
        a[gauge.wall_edges, n + m] = dofs
    info = None
    C = None
    phi_s = None
    if moving is not None:
        C = _eddy3d_motion.motional_matrix(space, sigma, moving)
    if w == 0:
        a, phi_s = _solve_steady(space, gauge, K, C, sigma, a, rhs_full, walls, moving, edges)
    elif C is not None:
        S = (S - C).tocsr()
        cot = edges
        rhs = rhs_full[cot] - S[cot][:, gauge.wall_edges] @ a[gauge.wall_edges]
        Scc = S[cot][:, cot].tocsc()
        lu = splu(Scc, permc_spec=MOTION_ORDERING)
        a[cot] = lu.solve(rhs)
        if not np.all(np.isfinite(a)):
            raise ValueError("the cotree block is singular: the domain is not topologically trivial")
        _mesh_holes3d.checked(Scc, a[cot], rhs)
    elif solver == "hx-pcg":
        a, info = _solve_hx(space, gauge, K, Ms, S, w, a, rhs_full, sigma > 0, walls)
    if w == 0 or C is not None:
        pass
    elif info is None or info["path"] == "direct-fallback":
        cot = edges
        Scc = S[cot][:, cot].tocsc()
        rhs = rhs_full[cot] - S[cot][:, gauge.wall_edges] @ a[gauge.wall_edges]
        lu = _factor(Scc, mesh.nodes[space.edges[cot]].mean(axis=1))
        a[cot] = lu.solve(rhs)
        if not np.all(np.isfinite(a)):
            raise ValueError("the cotree block is singular: the domain is not topologically trivial")
        _mesh_holes3d.checked(Scc, a[cot], rhs)
    volts = np.zeros((n, ncol))
    volts[:, :n] = np.eye(n)
    e = -1j * w * a - d @ volts                                  # edge dofs of E (V)
    if phi_s is not None:                                        # steady: E = -grad phi
        e = -(phi_s[space.edges[:, 1]] - phi_s[space.edges[:, 0]])
    Me = Ms @ e
    current = -(d.T @ Me)                                        # I_j = int sigma E . (-grad phi0_j)
    if C is not None:                                            # J = sigma (E + v x B): + int sigma v x B . (-grad phi0)
        current = current - d.T @ (C @ a)
    amps = np.zeros((m, ncol))
    amps[:, n:n + m] = np.eye(m)
    vstr = rdc[:, None] * amps + 1j * w * (bw.T @ a)              # V = R_dc I + j omega lambda
    loss = 0.5 * np.real(np.einsum("ek,ek->k", np.conj(e), Me)) + 0.5 * (rdc[:, None] * amps ** 2).sum(0)
    H = np.vstack([current[:, :n + m], vstr[:, :n + m]])
    Z = _hybrid_to_impedance(H, n)
    Y = _admittance(Z)
    g, _ = tet_gradients(mesh)
    B = np.einsum("tek,ted->tdk", a[space.tet_edges], _curls(g, space.signs))
    extra = {} if motion_info is None else {"motion_info": motion_info}
    if moving is not None or w == 0:            # J = sigma (E + v x B); steady fields are DC (no factor 1/2)
        origins = moving.origins if moving is not None else ()
        body_loss, force, torque, conductor_loss = _eddy3d_motion.body_quantities(
            space, sigma, moving, a, e, origins, steady=(w == 0))
        loss = conductor_loss + (1.0 if w == 0 else 0.5) * (rdc[:, None] * amps ** 2).sum(0)
        if moving is not None:
            extra.update(lorentz_force=force, lorentz_torque=torque, body_loss=body_loss)
            mur = 1.0 / (mu_0 * nu)
            for b in range(len(moving.origins)):
                if np.any(np.abs(mur[moving.body == b] - 1.0) > 0.0):
                    import warnings
                    warnings.warn(f"motion[{b}] has relative permeability != 1: lorentz_force and lorentz_torque are "
                                  "int J x B only, without the force on the magnetisation", UserWarning, stacklevel=2)
    if w > 0 and moving is None and conducting.any():
        missing, own = cell_losses(mesh, sigma, w, _at_centroids(space, e), B)
        extra["loss_excess"] = excess_of(missing.sum(axis=0), own.sum(axis=0))
        # A region that the skin depth rule names has cells for which the estimate is no longer made.
        note_loss(mesh, missing, own, stacklevel=2, left_out=coarse)
    return EddyCurrent3DResult(mesh, space, gauge, w, a, e, B, loss, current, Y, Z, phi, Ms, K,
                               H, vstr, bw, rdc, compat, info, **extra)


#: SuperLU column ordering of the moving (not symmetric) systems that are not dissected (``_moving_factor``). The minimum-degree order of A + A^T halves the entries of a slow
#: plate, but partial pivoting undoes it on a fast thin disc: 40,444 unknowns took 29 s in this order and over 170 s in that one
MOTION_ORDERING = "COLAMD"


def _components(mesh, mask):
    """Connected components (by shared nodes) of the tetrahedra in ``mask``: node -> component id (-1 outside)."""
    from scipy.sparse.csgraph import connected_components
    tets = mesh.tets[mask]
    n = mesh.num_nodes
    comp = np.full(n, -1)
    if not len(tets):
        return comp
    r = np.repeat(tets[:, :1], 3, axis=1).ravel()
    c = tets[:, 1:].ravel()
    graph = sp.coo_array((np.ones(len(r)), (r, c)), shape=(n, n)).tocsr()
    _, lab = connected_components(graph, directed=False)
    nodes = np.unique(tets)
    _, comp[nodes] = np.unique(lab[nodes], return_inverse=True)
    return comp


def _solve_steady(space, gauge, K, C, sigma, a, rhs_full, walls, moving, edges):
    """omega = 0: A on the magnetostatic cotree (``edges``: one less per hole through the mesh), phi on the conductor
    nodes. phi is one constant on each connected flux wall (a wall is a perfect conductor, n x E = 0) and, as with
    omega > 0, separate walls float: they are not shorted to each other. In each connected group of conductors and the
    walls they touch one value is fixed (phi = 0 there). Real system, direct (``_moving_factor`` with motion); returns a and phi (N, k)."""
    from scipy.sparse.csgraph import connected_components
    mesh = space.mesh
    N = mesh.num_nodes
    D, L = _eddy3d_motion.steady_operators(space, sigma, moving)
    G = assemble_edge_grad_3d(space, sigma).tocsr()             # int sigma W_e . grad lam_n
    comp = _components(mesh, sigma > 0)
    wf = np.asarray(walls, dtype=int).reshape(-1, 3)
    wall_comp = np.full(N, -1)
    if len(wf):
        r = np.concatenate([wf[:, 0], wf[:, 1], wf[:, 2]])
        c = np.concatenate([wf[:, 1], wf[:, 2], wf[:, 0]])
        graph = sp.coo_array((np.ones(len(r)), (r, c)), shape=(N, N)).tocsr()
        _, lab = connected_components(graph, directed=False)
        wn = np.unique(wf)
        _, wall_comp[wn] = np.unique(lab[wn], return_inverse=True)
    nodes = np.flatnonzero(comp >= 0)
    # unknown of each conductor node: its own, or its wall's
    nw = int(wall_comp.max()) + 1
    index = np.full(N, -1)
    on_wall = nodes[wall_comp[nodes] >= 0]
    inner = nodes[wall_comp[nodes] < 0]
    used_walls = np.unique(wall_comp[on_wall])
    wall_index = np.full(max(nw, 1), -1)
    wall_index[used_walls] = np.arange(len(used_walls))
    index[on_wall] = wall_index[wall_comp[on_wall]]
    index[inner] = len(used_walls) + np.arange(len(inner))
    nu_ = len(used_walls) + len(inner)
    P = sp.csr_array((np.ones(len(nodes)), (nodes, index[nodes])), shape=(N, nu_))
    # one fixed value per connected group of conductors and walls
    groups = sp.coo_array((np.ones(len(nodes)), (index[nodes], comp[nodes])), shape=(nu_, int(comp.max()) + 1 if len(nodes) else 0))
    keep = np.ones(nu_, dtype=bool)
    if nu_:
        # the unknowns joined to their conductor, not to each other: that would hold the square of a conductor's nodes
        gl = connected_components(sp.block_array([[None, groups], [groups.T, None]]), directed=False)[1][:nu_]
        first = np.unique(gl, return_index=True)[1]
        keep[first] = False
    Pk = P[:, np.flatnonzero(keep)]
    cot, wl = edges, gauge.wall_edges
    A = (K - C).tocsr() if C is not None else K
    top = sp.hstack([A[cot][:, cot], (G @ Pk)[cot]])
    bottom = sp.hstack([(Pk.T @ D)[:, cot], -(Pk.T @ L @ Pk)])
    M = sp.vstack([top, bottom]).tocsc()
    rhs = np.vstack([rhs_full[cot] - A[cot][:, wl] @ a[wl], -((Pk.T @ D)[:, wl] @ a[wl])])
    of_edges = mesh.nodes[space.edges[cot]].mean(axis=1)
    of_nodes = mesh.nodes[nodes[np.unique(index[nodes], return_index=True)[1]][keep]]          # of a wall, one of its nodes
    solve = splu(M, permc_spec=MOTION_ORDERING).solve if moving is None else _moving_factor(M, np.vstack([of_edges, of_nodes]))
    sol = solve(rhs.real) + (1j * solve(rhs.imag) if np.any(rhs.imag) else 0.0)
    if not np.all(np.isfinite(sol)):
        raise ValueError("the steady A-phi system is singular: the domain is not topologically trivial")
    _mesh_holes3d.checked(M, sol, rhs)
    a = a.copy()
    a[gauge.free_edges] = 0.0
    a[cot] = sol[:len(cot)]
    phi = (Pk @ sol[len(cot):]).astype(a.dtype)
    return a, phi


#: The cotree block is factored in a nested-dissection order when the mesh has at least this many layers of edges and
#: this many couplings in a section (``core.dissection.cross_section``). Below, making the order takes longer than it
#: saves. Set on 20 meshes and judged on 14 others, flat, long and graded cells among them: none above lost more than
#: 0.1 s, and none below would have gained 1 s.
DISSECTION_LAYERS, DISSECTION_COUPLINGS = 14, 10500


def _dissects(matrix, points):
    layers, couplings = cross_section(matrix, points)
    return layers >= DISSECTION_LAYERS and couplings >= DISSECTION_COUPLINGS


def _factor(matrix, points):
    """The factor of the complex-symmetric cotree block, diagonal pivots preferred: in the nested-dissection order of
    the edge midpoints ``points`` (``core.dissection``), and on a small, thin or slender mesh, or when that factor
    fails its checks, in SuperLU's minimum-degree order without pivoting."""
    if _dissects(matrix, points):
        lu = dissected_factor(splu, matrix, points, accepted=_clearly_regular)
        if lu is not None:
            return lu
    return splu(matrix, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})


def _moving_factor(matrix, points):
    """The solve of a steady moving system, which is not symmetric in its values and nearly so in its pattern: with the factor in
    the nested-dissection order of its unknowns' ``points``, diagonal pivots preferred, and on a small, thin or slender mesh, or
    when that factor fails its checks, with SuperLU's column ordering and partial pivoting. On 18 systems of 5,928 to 79,989
    unknowns the first took 0.04 to 0.38 of the time of the second where that was above a second, and 0.15 to 0.57 of its entries (0.77 and 0.84 on two
    spheres turning at 800 and 3000 rad/s). Past that it can fail its checks, and the solve takes both times.

    The dissected factor is that of the system with its diagonal brought near 1 by powers of two, which changes no digit of the
    answer: the potential's rows are 1e-4 to 1e-6 of the edges', and the estimate of the condition would call the system singular.
    Its solves are refined once: at an element Peclet number of 20 to 30 the diagonal pivots cost the field three digits."""
    diagonal = np.abs(matrix.diagonal())
    if _dissects(matrix, points) and np.all(np.isfinite(diagonal) & (diagonal > 0)):
        scale = np.ldexp(1.0, -np.rint(np.log2(diagonal)/2).astype(int))
        scaled = (sp.diags_array(scale) @ matrix @ sp.diags_array(scale)).tocsc()
        pattern = (abs(scaled) + abs(scaled.T)).tocsc()
        lu = dissected_factor(splu, scaled, None, order=nested_dissection(pattern, points), accepted=_clearly_regular, refine=True)
        if lu is not None:
            return lambda b: scale[:, None]*lu.solve(scale[:, None]*b)
    return splu(matrix, permc_spec=MOTION_ORDERING).solve


def _solve_hx(space, gauge, K, Ms, S, w, a, rhs_full, conducting, walls):
    """(a, info): COCG with the auxiliary-space preconditioner on the free edges (galerkin._curl_iterate).
    info["path"] is "hx-pcg", or "direct-fallback" when any column is not accepted (a is then returned
    unchanged, with its wall values only, for the direct solve)."""
    from . import _curl_iterate
    free = gauge.free_edges
    wall_edges = gauge.wall_edges
    Sf = S[free][:, free].tocsr()
    Ar = (K + w * Ms).tocsr()[free][:, free].tocsr()
    rhs = rhs_full[free] - S[free][:, wall_edges] @ a[wall_edges]
    Pi = _curl_iterate.nodal_interpolation(space, free)
    mesh = space.mesh
    vertices = np.unique(mesh.tets[conducting]) if conducting.any() else np.zeros(0, dtype=int)
    if len(walls):
        vertices = np.setdiff1d(vertices, np.unique(walls))
    Gc = _curl_iterate.vertex_gradients(space, free, vertices) if len(vertices) else None
    g, _ = tet_gradients(mesh)
    curls = _curls(g, space.signs)

    def curl_of(x):
        full = np.zeros(space.num_edges, dtype=complex)
        full[free] = x
        return np.einsum("te,ted->td", full[space.tet_edges], curls)
    counts = {}
    x = _curl_iterate.solve_complex(Sf, Ar, rhs, curl_of, Pi=Pi, Gc=Gc, counts=counts,
                                    incidence=gauge.incidence)
    info = dict(counts, path="hx-pcg" if x is not None else "direct-fallback")
    if x is None:
        return a, info
    a = a.copy()
    a[free] = x
    G = gauge.incidence
    norm = np.linalg.norm(x, axis=0)
    info["kernel_component"] = float(np.max(np.linalg.norm(G.T @ x, axis=0) / np.where(norm > 0, norm, 1.0)))
    return a, info


#: Y = Z^-1 is omitted (None) when sigma_min(Z) <= this times sigma_max(Z): dependent ports (two coils on one
#: winding without resistance) make Z singular, and its inverse is then meaningless or refused by LAPACK
_ADMITTANCE_RCOND = 1e-10


def _admittance(Z):
    """Z^-1, or None when Z is not finite or numerically singular (``_ADMITTANCE_RCOND``); (0, 0) for no port."""
    if not Z.shape[0]:
        return np.zeros((0, 0), dtype=complex)
    if not np.all(np.isfinite(Z)):
        return None
    s = np.linalg.svd(Z, compute_uv=False)          # does not raise for a singular matrix
    if not s[0] > 0 or s[-1] <= _ADMITTANCE_RCOND * s[0]:
        return None
    return np.linalg.inv(Z)


def _hybrid_to_impedance(H, n):
    """Z over [solid; stranded] from H: [I_s; V_c] = H [V_s; I_c]."""
    p = H.shape[0]
    Hss, Hsc, Hcs, Hcc = H[:n, :n], H[:n, n:], H[n:, :n], H[n:, n:]
    Z = np.zeros((p, p), dtype=complex)
    if n:
        size = np.sqrt(np.abs(np.diag(Hss)))                     # conductors of any size weigh the same
        if n > 1 and np.all(size > 0):
            values = np.linalg.svd(Hss / np.outer(size, size), compute_uv=False)
            if values[-1] <= 1e-10 * values[0]:
                raise ValueError("the conductors are not independent: the current of one follows from the others' (such as "
                                 "one conductor given twice), so no impedance exists")
        inv = np.linalg.inv(Hss)
        Z[:n, :n] = inv
        Z[:n, n:] = -inv @ Hsc
        Z[n:, :n] = Hcs @ inv
        Z[n:, n:] = Hcc - Hcs @ inv @ Hsc
    else:
        Z[:, :] = Hcc
    return Z


def port_coefficients(result: EddyCurrent3DResult, *, currents=None, voltages=None) -> np.ndarray:
    """Column weights c (p,) of the field a @ c for given port currents or port voltages (p,),
    solid conductors first: [V_solid; I_stranded] from Z (currents) or Y (voltages). voltages raise
    ValueError when the result has no admittance (dependent ports)."""
    if (currents is None) == (voltages is None):
        raise ValueError("give exactly one of currents and voltages")
    n = result.current.shape[0]
    if currents is not None:
        I = np.asarray(currents, dtype=complex)
        V = result.impedance @ I
    else:
        if result.admittance is None:
            raise ValueError("the port impedance matrix is singular (dependent ports, e.g. two coils on one winding "
                             "without resistance): there is no admittance for a voltage drive; drive currents")
        V = np.asarray(voltages, dtype=complex)
        I = result.admittance @ V
    return np.concatenate([V[:n], I[n:]])


def port_values(result: EddyCurrent3DResult, coefficients) -> tuple:
    """(port currents (p,), port voltages (p,)) of the superposed field with column weights c."""
    c = np.asarray(coefficients, dtype=complex)
    n = result.current.shape[0]
    p = len(c)
    I_s = result.current[:, :p] @ c
    V_c = result.stranded_voltage[:, :p] @ c
    return np.concatenate([I_s, c[n:]]), np.concatenate([c[:n], V_c])


def impedance_error(result: EddyCurrent3DResult, coefficients, electrical_conductivity, relative_permeability) -> tuple:
    """(j omega int nu e_B . e_B dV, int sigma e_E . e_E dV): the two terms of an estimate of the mesh error of I^T Z I for the field
    with column weights ``coefficients``, at real port currents I.

    I^T Z I is a quadratic functional of the field, so its error is that functional of the field's error, without a conjugate. e is
    the difference between the field of a tetrahedron (B constant, E linear) and its averages at the nodes, over the tetrahedra of
    the same material. A field that the elements hold exactly, as the E of a sphere that turns with its axis, has none: what the facets
    of a curved surface cut off is not in it."""
    space, mesh, c = result.space, result.mesh, np.asarray(coefficients, dtype=complex)
    sigma, mu_r = np.asarray(electrical_conductivity, dtype=float), np.asarray(relative_permeability, dtype=float)
    g, volume = tet_gradients(mesh)
    tets, n = np.asarray(mesh.tets), mesh.num_nodes

    def integral(field, tet, weight, material):
        """int weight e . e dV of (T', 4, 3) corner values on the tetrahedra ``tet``."""
        _, kind = np.unique(material, axis=0, return_inverse=True)
        _, node = np.unique((kind.ravel()[:, None] * n + tets[tet]).ravel(), return_inverse=True)
        share = np.repeat(volume[tet], 4)
        total, node = np.bincount(node, share), node.reshape(-1, 4)
        square = np.zeros(len(tet), dtype=complex)
        for a in range(3):
            load = share * field[:, :, a].ravel()
            mean = (np.bincount(node.ravel(), load.real) + 1j * np.bincount(node.ravel(), load.imag)) / total
            e = mean[node] - field[:, :, a]
            square += np.sum(e * e, axis=1) + e.sum(axis=1) ** 2       # 20 times the mean of e^2, e linear
        return complex(np.sum(weight * volume[tet] * square) / 20.0)
    everywhere, metal = np.arange(len(tets)), np.flatnonzero(sigma > 0)
    flux = np.repeat((result.magnetic_flux_density[:, :, :len(c)] @ c)[:, None, :], 4, axis=1)
    magnetic = integral(flux, everywhere, 1.0 / (mu_0 * mu_r), np.column_stack([mu_r, sigma > 0]))
    dofs = (result.electric_field[:, :len(c)] @ c)[space.tet_edges[metal]] * space.signs[metal]
    corner = np.zeros((len(metal), 4, 3), dtype=complex)
    for e, (i, j) in enumerate(zip(_I, _J)):                          # lambda_i grad lambda_j - lambda_j grad lambda_i
        corner[:, i] += dofs[:, e, None] * g[metal, j]
        corner[:, j] -= dofs[:, e, None] * g[metal, i]
    return 1j * result.angular_frequency * magnetic, integral(corner, metal, sigma[metal], sigma[metal])


def electric_field_at_centroids(result: EddyCurrent3DResult) -> np.ndarray:
    """E (T, 3, k) at tetrahedron centroids from its edge dofs."""
    return _at_centroids(result.space, result.electric_field)


def _at_centroids(space, dofs):
    g, _ = tet_gradients(space.mesh)
    W = 0.25 * (g[:, _J, :] - g[:, _I, :]) * space.signs[:, :, None]
    return np.einsum("tek,ted->tdk", dofs[space.tet_edges], W)

