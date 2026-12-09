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
  No parameter; a singular cotree block raises (a domain with a hole).

Excitations: k voltage-driven conductors give the admittance Y (I_j for V_k = 1) and Z = Y^-1;
alternatively, no driven conductor and a wall field (an applied AC field). The loss is
P = 1/2 int sigma |E|^2 with peak phasors. NumPy and SciPy only; sigma and mu_r real.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .core.checks import real_array
from .core.spaces import EdgeSpace3D
from .core.tets import tet_gradients
from .edge3d import assemble_curlcurl_3d, assemble_edge_mass_3d
from ._magnetostatics3d_common import EDGE_HEADS as _J
from ._magnetostatics3d_common import EDGE_TAILS as _I
from ._magnetostatics3d_common import curls as _curls
from ._magnetostatics3d_common import gauge as _gauge
from ._magnetostatics3d_common import region_mask as _region_mask
from ._magnetostatics3d_common import reluctivity as _nu
from ._magnetostatics3d_common import wall_faces as _wall_faces
from .magnetostatics3d import conduction_current_density
from .mesh3d import Mesh3D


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
    """A voltage-driven solid conductor: region name(s) and (inflow, outflow) terminal faces."""
    regions: object
    terminals: tuple


@dataclass(frozen=True)
class EddyCurrent3DResult:
    """Fields per excitation (last axis k): A edge dofs (E, k) in Wb, B (T, 3, k) in T, loss (k,) W.

    admittance (n, n) in S and impedance = admittance^-1 in ohm for n driven conductors (columns:
    V_k = 1 V); current (n, k) A; electric (E, k) the edge dofs of E in V. exp(+j omega t).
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
    admittance: np.ndarray
    impedance: np.ndarray
    potentials: np.ndarray        # (N, n) unit DC potentials phi0 of the driven conductors
    conductance: np.ndarray       # (E, E) sigma mass matrix, for post-processing
    stiffness: sp.csr_array


def solve_eddy_current_3d(mesh: Mesh3D, *, angular_frequency, electrical_conductivity,
                          relative_permeability=1.0, flux_walls=(), conductors=(),
                          wall_vector_potential=None, tree="bfs",
                          space: EdgeSpace3D | None = None) -> EddyCurrent3DResult:
    """curl(nu curl A) + j omega sigma A = -sigma V grad phi0; see the module docstring.

    conductors: Conductor entries driven one at a time at 1 V (the others at 0 V, i.e. shorted
    through their walls). wall_vector_potential: callable (P, 3) -> complex (P, 3) in Wb/m, imposed
    on the flux walls for an extra excitation (appended after the conductor columns) with all
    conductors at 0 V. At least one excitation is required.
    """
    if not isinstance(mesh, Mesh3D):
        raise TypeError("mesh must be a galerkin Mesh3D")
    w = real_array(angular_frequency, "angular_frequency")
    if w.ndim != 0 or not w > 0:
        raise ValueError("angular_frequency must be a positive real scalar")
    w = float(w)
    sigma = _conductivity(mesh, electrical_conductivity)
    _, nu = _nu(mesh, relative_permeability)
    conductors = list(conductors)
    if not conductors and wall_vector_potential is None:
        raise ValueError("give at least one driven conductor or a wall_vector_potential")
    space = space or EdgeSpace3D(mesh)
    walls = _wall_faces(mesh, flux_walls)
    conducting = sigma > 0
    merged = np.unique(space.tet_edges[conducting]) if conducting.any() else None
    gauge = _gauge(space, walls, tree, merged_edges=merged)
    if len(gauge.wall_edges):
        wall_nodes = np.unique(walls)
    else:
        wall_nodes = np.zeros(0, dtype=int)

    potentials = []
    for c in conductors:
        if not isinstance(c, Conductor):
            raise TypeError("conductors must be Conductor(regions, terminals) entries")
        mask = _region_mask(mesh, c.regions)
        if not np.all(sigma[mask] > 0):
            raise ValueError(f"conductor {c.regions!r} has tetrahedra with zero conductivity")
        for f in c.terminals:
            if not np.isin(np.unique(np.asarray(f, dtype=int)), wall_nodes).all():
                raise ValueError("a driven conductor's terminals must lie on flux walls")
        _, info = conduction_current_density(mesh, c.regions, current=1.0, terminals=c.terminals)
        potentials.append(info["potential"])
    phi = np.stack(potentials, axis=1) if potentials else np.zeros((mesh.num_nodes, 0))
    d = (phi[space.edges[:, 1]] - phi[space.edges[:, 0]])        # (E, n): grad phi0 as edge dofs

    K = assemble_curlcurl_3d(space, nu).tocsr()
    Ms = assemble_edge_mass_3d(space, sigma).tocsr()
    S = (K + 1j * w * Ms).tocsr()
    n = len(conductors)
    ncol = n + (wall_vector_potential is not None)
    a = np.zeros((space.num_edges, ncol), dtype=complex)
    rhs_full = np.zeros((space.num_edges, ncol), dtype=complex)
    rhs_full[:, :n] = -(Ms @ d)                                 # V_k = 1 in column k
    if wall_vector_potential is not None:
        p = space.mesh.nodes
        lo, hi = p[space.edges[gauge.wall_edges, 0]], p[space.edges[gauge.wall_edges, 1]]
        dofs = np.zeros(len(gauge.wall_edges), dtype=complex)
        x, wq = np.polynomial.legendre.leggauss(6)
        for ti, wi in zip(0.5 * (x + 1.0), wq):
            F = np.asarray(wall_vector_potential(lo + ti * (hi - lo)), dtype=complex)
            dofs += 0.5 * wi * np.einsum("ed,ed->e", F, hi - lo)
        a[gauge.wall_edges, n] = dofs
    cot = gauge.cotree_edges
    rhs = rhs_full[cot] - S[cot][:, gauge.wall_edges] @ a[gauge.wall_edges]
    lu = spla.splu(S[cot][:, cot].tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                   options={"SymmetricMode": True})
    a[cot] = lu.solve(rhs)
    if not np.all(np.isfinite(a)):
        raise ValueError("the cotree block is singular: the domain is not topologically trivial")
    volts = np.zeros((n, ncol))
    volts[:, :n] = np.eye(n)
    e = -1j * w * a - d @ volts                                  # edge dofs of E (V)
    Me = Ms @ e
    current = -(d.T @ Me)                                        # I_j = int sigma E . (-grad phi0_j)
    loss = 0.5 * np.real(np.einsum("ek,ek->k", np.conj(e), Me))
    Y = current[:, :n]
    Z = np.linalg.inv(Y) if n else np.zeros((0, 0), dtype=complex)
    g, _ = tet_gradients(mesh)
    B = np.einsum("tek,ted->tdk", a[space.tet_edges], _curls(g, space.signs))
    return EddyCurrent3DResult(mesh, space, gauge, w, a, e, B, loss, current, Y, Z, phi, Ms, K)


def electric_field_at_centroids(result: EddyCurrent3DResult) -> np.ndarray:
    """E (T, 3, k) at tetrahedron centroids from its edge dofs."""
    g, _ = tet_gradients(result.mesh)
    W = 0.25 * (g[:, _J, :] - g[:, _I, :]) * result.space.signs[:, :, None]
    return np.einsum("tek,ted->tdk", result.electric_field[result.space.tet_edges], W)

