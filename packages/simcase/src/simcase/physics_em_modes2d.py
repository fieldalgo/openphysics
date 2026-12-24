# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""em.modes2d — guided modes of a waveguide cross-section.

Scalar formulation (P1 nodal):   (k0^2 M_eps - K) phi = beta^2 M phi,  n_eff = beta / k0
    Exact for TE modes of slab-like (1D) structures, an approximation for
    2D high-contrast cores. Boundary "pec" -> phi = 0, "pmc" -> natural (Neumann).

Vector formulation: mixed edge/nodal guided modes from galerkin. PEC fixes
    tangential E and E_z; PMC is natural. Passive complex permittivity uses
    exp(+i omega t-i beta z), hence Im eps <= 0. An exterior cladding index
    defines the real-index candidate interval; n_target explicitly selects
    nearby candidates instead (needed for metals). Neither proves confinement.
"""

from __future__ import annotations

import inspect

import numpy as np
import scipy.sparse.linalg as spla

from galerkin import Mesh, EdgeSpace
from galerkin.kernels import assemble_mass, assemble_stiffness, eval_edge_field, solve_modes

from ._pivots import pivot_index
from .fields import VectorField

def _takes_rng(solver) -> bool:
    """Whether ``solver`` has an ``rng`` parameter (SciPy's eigs and eigsh from 1.17)."""
    return "rng" in inspect.signature(solver).parameters


#: The answer for SciPy's eigs and eigsh as imported, checked once.
_TAKES_RNG = {name: _takes_rng(getattr(spla, name)) for name in ("eigs", "eigsh")}


def _arpack_rng(name):
    """``{"rng": np.random.default_rng(0)}`` when SciPy's ``name`` takes it, else ``{}``: ARPACK's
    restart vector after a breakdown is then seeded, so a search is reproducible on one build."""
    return {"rng": np.random.default_rng(0)} if _TAKES_RNG[name] else {}


def solve(mesh: Mesh, eps_tri: np.ndarray, wavelength: float, boundary: dict[str, str],
          num_modes: int = 1, formulation: str = "scalar", n_cladding: float | None = None,
          *, n_target: float | None = None, pml: dict | None = None, bend: dict | None = None, motion=None,
          on_search=None):
    """Relative fields and n_eff; wavelength and mesh use the same length unit.

    ``on_search`` (internal: the progress events of ``simcase.run``), when given, is called as
    ``on_search(k, n)`` right before search ``k`` of the ``n`` searches of this solve. It changes
    nothing that is computed.

    eps_tri uses the modal time convention (negative imaginary part for loss).
    Document materials are converted from physmat n+ik by the runner. Scalar
    fields have unit peak, vector fields unit maximum centroid magnitude.
    """
    eps_tri = np.asarray(eps_tri)
    if not np.isfinite(eps_tri).all():
        raise ValueError("vector modes require finite positive dielectric permittivity")
    if np.any(eps_tri.imag > 0):
        raise ValueError("passive modes use Im eps <= 0 with exp(+i omega t - i beta z)")
    lossy = bool(np.any(eps_tri.imag != 0))
    if not lossy:
        eps_tri = eps_tri.real
    if n_target is not None and (not np.isfinite(n_target) or n_target <= 0):
        raise ValueError("n_target must be finite and positive")
    if np.any(eps_tri.real <= 0) and n_target is None:
        raise ValueError("non-positive real permittivity requires explicit n_target candidate selection")
    if bend is not None and pml is None:
        raise ValueError("bend modes require PML")
    if pml is not None:
        from .physics_pml_modes import solve as solve_open
        return solve_open(mesh, eps_tri, wavelength, boundary, num_modes, formulation, n_target, pml, bend,
                          motion=motion, on_search=on_search)
    if motion is not None and (formulation != "vector" or pml is not None):
        raise ValueError("a mesh motion takes the vector formulation with closed boundaries")
    if on_search is not None:
        on_search(1, 1)                       # a closed window: one eigensolve
    if formulation == "vector":
        return _solve_vector(mesh, eps_tri, wavelength, boundary, num_modes, n_cladding, n_target, motion=motion)
    k0 = 2 * np.pi / wavelength
    K = assemble_stiffness(mesh, 1.0)
    M = assemble_mass(mesh, 1.0)
    Me = assemble_mass(mesh, eps_tri)
    A = (k0 ** 2 * Me - K).tocsc()

    pec_sides = [s for s, kind in boundary.items() if kind == "pec"]
    fixed = np.unique(np.concatenate([mesh.boundary[s] for s in pec_sides])) if pec_sides else np.zeros(0, int)
    free = np.setdiff1d(np.arange(mesh.num_nodes), fixed)
    A_f, M_f = A[free][:, free], M[free][:, free].tocsc()

    sigma = (k0 * n_target) ** 2 if n_target is not None else (k0 * np.sqrt(eps_tri.real.max())) ** 2
    k = min(num_modes, len(free) - 2)
    eigensolver = spla.eigs if lossy else spla.eigsh
    vals, vecs = eigensolver(A_f, k=k, M=M_f, sigma=sigma, which="LM",
                            v0=np.ones(len(free)), ncv=min(len(free), max(4 * k, 40)), maxiter=10000,
                            **_arpack_rng("eigs" if lossy else "eigsh"))
    order = np.argsort(-np.sqrt(vals.astype(complex)).real) if lossy else np.argsort(-vals)
    vals, vecs = vals[order], vecs[:, order]
    neff = (np.sqrt(vals.astype(complex)) if lossy else np.sqrt(np.maximum(vals, 0.0))) / k0
    guided = neff.real > np.sqrt(max(0., eps_tri.real.min()))
    fields = np.zeros((mesh.num_nodes, k), dtype=vecs.dtype)
    fields[free] = vecs
    # normalise each field to unit maximum with positive peak (lowest index on a tie)
    for j in range(k):
        i = pivot_index(fields[:, j])
        fields[:, j] /= fields[i, j]
    return {"neff": neff, "guided": guided, "fields": fields}


def _numbers(value):
    """The NumPy numbers of a JAX or PyTorch array, no derivative attached: the mode choice of a
    moving-mesh solve reads them (galerkin.core stays out of simcase)."""
    import sys
    torch = sys.modules.get("torch")
    if torch is not None and isinstance(value, torch.Tensor):
        return np.asarray(value.detach().cpu().tolist())     # a few indices; tolist needs no conjugate bit
    jax = sys.modules.get("jax")
    if jax is not None and isinstance(value, jax.Array):
        return np.asarray(jax.lax.stop_gradient(value))
    return np.asarray(value)


def _solve_vector(mesh, eps_tri, wavelength, boundary, num_modes, n_cladding, n_target=None, motion=None):
    """The vector modes of ``solve``. With ``motion`` (a galerkin MeshMotion of the nodes in the
    mesh's unit, internal: simcase.shape_derivative), the modes are chosen from the numbers as
    without it, and only the kept modes' ``neff`` is returned, live in the library of ``motion.t``."""
    if not np.isfinite(eps_tri).all() or (n_target is None and np.any(eps_tri.real <= 0)):
        raise ValueError("vector modes require finite positive dielectric permittivity")
    n_core = float(np.sqrt(max(0., eps_tri.real.max())))
    if n_cladding is None or not np.isfinite(n_cladding) or not 0 < n_cladding or (n_target is None and n_cladding >= n_core):
        raise ValueError("vector n_cladding must be positive and below the maximum material index")
    # A wavelength-sized coordinate system keeps mixed edge/nodal blocks equally
    # conditioned when the same physical document is expressed in nm, um or m.
    scaled = Mesh(mesh.nodes / wavelength, mesh.triangles.copy(), mesh.boundary, mesh.boundary_edges)
    pec_sides = [side for side, kind in boundary.items() if kind == "pec"]
    pec = np.unique(np.concatenate([mesh.boundary[s] for s in pec_sides])) if pec_sides else np.zeros(0, int)
    topology = EdgeSpace(scaled)
    edge_ids = {tuple(edge): i for i, edge in enumerate(topology.edges)}
    pec_edges = np.unique([edge_ids[tuple(sorted(edge))]
                           for side in pec_sides for edge in mesh.boundary_edges[side]]).astype(int)
    free_count = topology.num_edges + mesh.num_nodes - len(pec) - len(pec_edges)
    candidates = min(max(2 * num_modes, 6), free_count - 2)
    if candidates < 1:
        raise ValueError("mesh has too few unconstrained degrees of freedom for vector modes")
    scaled_motion = None
    if motion is not None:
        from galerkin.shape import MeshMotion
        # the solver mesh is the mesh over the wavelength, so its nodes move with W / wavelength
        scaled_motion = MeshMotion(design_velocity=np.asarray(motion.design_velocity, dtype=float) / wavelength,
                                   t=motion.t)
    neff, space, et, ez = solve_modes(scaled, eps_tri, 2 * np.pi, n_target=n_core if n_target is None else n_target,
                                     num_modes=candidates, pec_nodes=pec, pec_edges=pec_edges, motion=scaled_motion)
    if motion is not None:
        live, neff = neff, _numbers(neff)
    if n_target is None:
        keep = np.flatnonzero(np.isfinite(neff) & (neff.real > n_cladding) & (neff.real < n_core))[:num_modes]
    else:
        candidates = np.flatnonzero(np.isfinite(neff) & (neff.real > 0))
        keep = candidates[np.argsort(abs(neff[candidates] - n_target))[:num_modes]]
        keep = keep[np.argsort(-neff[keep].real)]
    # the first mode that the search found below the cladding: the walls may have pushed it there (mode_window)
    rejected = neff.real[np.isfinite(neff) & (neff.real > 0) & (neff.real <= n_cladding)] if n_target is None else []
    below = float(max(rejected)) if len(rejected) else None
    if not len(keep):
        from .mode_window import PUSHED, deficit
        why = "check the cladding index, mesh and computational domain"
        if below is not None:
            low = deficit(scaled.nodes, scaled.triangles, eps_tri, 2 * np.pi, n_cladding, below, boundary, "vector")
        if below is not None and low is not None:
            why = (f"the highest mode, at {below:.6g}, lies below the cladding index by {low:.2g} of what the walls alone would take from "
                   "it: " + ("the walls push it down, and in a larger box it may be guided" if low < PUSHED else
                             "it is a mode of the box, not of the guide; check the cladding index and the mesh, or the guide is cut off"))
        raise ValueError("no guided vector modes found between n_cladding and the maximum material index; " + why)
    if motion is not None:
        return {"neff": live[keep], "guided": np.ones(len(keep), dtype=bool)}
    neff, et, ez = neff[keep], et[keep], ez[keep]
    electric = np.empty((mesh.num_triangles, len(keep), 3), dtype=complex)
    for j in range(len(keep)):
        electric[:, j, :2] = eval_edge_field(space, et[j])
        electric[:, j, 2] = 1j * ez[j][mesh.triangles].mean(axis=1)
    norm = np.linalg.norm(electric, axis=2).max(axis=0)
    if not np.isfinite(norm).all() or np.any(norm == 0):
        raise ValueError("vector eigensolver returned a non-finite or zero field")
    field = VectorField(space.edges.copy(), et.T * wavelength / norm,
                        1j * ez.T / norm, electric / norm[None, :, None])
    return {"neff": neff, "guided": np.ones(len(keep), dtype=bool), "vector_field": field, "below": below}


def vector_pencil_residuals(mesh: Mesh, eps_tri: np.ndarray, wavelength: float, boundary: dict[str, str],
                            neff: np.ndarray, field: VectorField, *, pml=None, bend=None) -> np.ndarray:
    """Relative residual of each column as an eigenpair of the original vector pencil.

    Uses the same wavelength-scaled mesh, k0 = 2 pi and PEC constraints as the
    vector solve. For a raw column with effective index n, the pencil vector is
    proportional to x = [2 pi n * transverse / wavelength; -1j * longitudinal]
    (galerkin's e_t = beta E_t and e_z = -i E_z), and the residual is

        ||A x + beta^2 B x|| / (||A x|| + |beta^2| ||B x||)  on free DOFs.

    A diagnostic: a rotated mixture of eigenvectors with different eigenvalues
    is not an eigenvector of either value and has a large residual.
    """
    from galerkin.kernels import assemble_mode_system

    scaled = Mesh(mesh.nodes / wavelength, mesh.triangles.copy(), mesh.boundary, mesh.boundary_edges)
    coords = None
    if pml is not None:
        from .physics_pml_modes import coordinates
        coords = coordinates(mesh, pml, bend)
    A, B, space = assemble_mode_system(scaled, eps_tri, 2 * np.pi,
                                      coordinate_factors=None if coords is None else coords.factors)
    pec_sides = [side for side, kind in boundary.items() if kind == "pec"]
    pec = np.unique(np.concatenate([mesh.boundary[s] for s in pec_sides])) if pec_sides else np.zeros(0, int)
    edge_ids = {tuple(edge): i for i, edge in enumerate(space.edges)}
    pec_edges = np.unique([edge_ids[tuple(sorted(edge))]
                           for side in pec_sides for edge in mesh.boundary_edges[side]]).astype(int)
    fixed = np.concatenate([pec_edges, space.num_edges + pec])
    free = np.setdiff1d(np.arange(space.num_edges + mesh.num_nodes), fixed)
    A, B = A[free][:, free], B[free][:, free]
    residuals = []
    for j, n in enumerate(np.asarray(neff)):
        beta = 2 * np.pi * n
        longitudinal = field.longitudinal[:, j] * (1 if coords is None else coords.node_h)
        x = np.concatenate([beta * field.transverse[:, j] / wavelength, -1j * longitudinal])[free]
        ax, bx = A @ x, B @ x
        residuals.append(float(np.linalg.norm(ax + beta ** 2 * bx)
                               / (np.linalg.norm(ax) + abs(beta ** 2) * np.linalg.norm(bx))))
    return np.array(residuals)
