# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Conductor motion for the 3D eddy-current engine: the motion inputs, their checks and the motional matrix.

Package-private. In a fixed (Eulerian) frame a conductor moving with velocity v carries
J = sigma (E + v x B). The mesh does not move, so this holds only where the conductor's shape is invariant
under the motion:

- ``Translation(regions, velocity)``: a constant velocity (m/s). Every face between the moving body and the
  rest of the mesh must be parallel to the velocity (|v_hat . n| <= 1e-9); faces on the domain boundary are
  exempt (the body runs through the boundary).
- ``Rotation(regions, axis_point, axis_direction, angular_velocity)``: v(x) = Omega a_hat x (x - x0) (rad/s),
  for a body of revolution about that axis. Its faces on the domain boundary are checked too: a body cut by the
  boundary (half a cylinder on a symmetry plane through the axis) is refused. A facet of a surface of revolution has |v_hat . n| up to l_F/(2r) on a
  regular polygon prism and up to about l_F/(sqrt(3) r) on a triangle inscribed in a sphere (l_F the face's longest
  side, r the distance from the axis), so a face is accepted when max over its vertices |v . n| <= Omega l_F, i.e.
  |v_hat . n| <= 2 l_F/(2r), and in any case while |v_hat . n| <= 0.3 at its vertices off the axis (so a coarse cube,
  two triangles per face, is refused too). A body that is not of revolution (a cube, an eccentric or tilted axis)
  has |v_hat . n| of order 1 on faces much smaller than itself and is refused.

A moving body may not touch a conductor at rest or another motion, not even at an edge or a node (a sliding
contact): only air or a non-conducting region may separate them.

The shape check is a faceting tolerance, not a proof of symmetry: an axis offset of 0.15 of the radius or an elliptic
cross-section of axis ratio 1.15 can pass on a coarse mesh, and then the loss is 8 to 14 % off.

Registered criteria not met (docs/packages/galerkin/eddy_current_3d.md#moving-conductors): the slab at speed
(lift/drag 17 to 61 % off; the outer walls and the mesh), lift at low speed (a second-order quantity), the strip's
convergence orders and AC drag, the rotating sphere at a/delta = 2, TEAM problem 9b, the rotating permeable sphere
in a cubic box (mu_r 10, 50: the loss 21-25 % low, its box's walls too close) and the quadrature moment of the same sphere
inside a spherical wall (mu_r 10, 50); with the walls inside the reference its loss and in-phase moment agree to 2.1 %;
TEAM problem 30a at 400 rad/s, its Table II' field profile and its layer-thickness check at 200 rad/s.

The motional matrix C_ij = int sigma (v x curl W_j) . W_i dV, with v linear on each tetrahedron (exact for both
kinds), is integrated exactly: curl W_j is constant and int lam_k W_i dV = M_ka grad lam_b - M_kb grad lam_a,
M_kl = V (1 + delta_kl) / 20, for W_i = lam_a grad lam_b - lam_b grad lam_a. C annihilates gradients
(curl grad = 0). The element Peclet number is Pe_T = mu sigma |v|_T h_T / 2, |v|_T the largest vertex speed and
h_T the tetrahedron's extent along that vertex's velocity.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

from .core.checks import real_array
from .core.spaces import EdgeSpace3D
from .core.tets import tet_gradients
from ._magnetostatics3d_common import EDGE_HEADS as _J
from ._magnetostatics3d_common import EDGE_TAILS as _I
from ._magnetostatics3d_common import curls as _curls
from ._magnetostatics3d_common import region_mask as _region_mask
from .mesh3d import Mesh3D

TRANSLATION_TOLERANCE = 1e-9
#: a rotating body's face is refused when |v_hat . n| exceeds this at a vertex off the axis, however large the face
ROTATION_COSINE_LIMIT = 0.3

_FACES = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])      # face k is opposite vertex k


@dataclass(frozen=True)
class Translation:
    """A conducting body moving at a constant velocity (m/s, shape (3,))."""
    regions: object
    velocity: object


@dataclass(frozen=True)
class Rotation:
    """A conducting body of revolution rotating at ``angular_velocity`` (rad/s, right-handed about
    ``axis_direction``) about the axis through ``axis_point``."""
    regions: object
    axis_point: object
    axis_direction: object
    angular_velocity: float


@dataclass(frozen=True)
class Motion:
    """The checked motion of one mesh: per-tetrahedron vertex velocities and what was checked."""
    moving: np.ndarray            # (T,) bool: tetrahedra of a moving body
    body: np.ndarray              # (T,) int: index of the motion entry, -1 where at rest
    vertex_velocity: np.ndarray   # (T, 4, 3) m/s, zero where at rest
    interface_flux: list          # per entry: the largest |v . n| ratio found on its interface faces
    is_zero: bool                 # every velocity is exactly zero: the motional assembly is skipped
    origins: tuple = ()           # per entry: the torque origin (the axis point; the origin for a translation)
    rotating: tuple = ()          # per entry: True for a Rotation, False for a Translation


def _vector(value, name):
    v = real_array(value, name)
    if v.shape != (3,) or not np.all(np.isfinite(v)):
        raise ValueError(f"{name} must be three finite numbers, got shape {v.shape}")
    return v.astype(float)


def _interface(mesh: Mesh3D, mask: np.ndarray, boundary=False):
    """Faces between the tetrahedra of ``mask`` and the others, with ``boundary`` also the body's faces on the domain
    boundary: (F, 3) node triples, wound with the outward normal of the masked side."""
    inside = np.flatnonzero(mask)
    if not len(inside):
        return np.zeros((0, 3), dtype=int)
    t = mesh.tets
    own = t[inside][:, _FACES].reshape(-1, 3)                       # faces of the body, 4 per tetrahedron
    opposite = t[inside].reshape(-1)                                # the vertex opposite each of them
    key_own = np.sort(own, axis=1)
    every = np.sort(t[:, _FACES].reshape(-1, 3), axis=1)
    owner = np.repeat(np.arange(mesh.num_tets), 4)
    # a face of the body is interior to the body if another body tetrahedron has it; on the interface if a
    # tetrahedron outside the body has it; on the domain boundary otherwise.
    n = mesh.num_nodes
    k_every = (every[:, 0].astype(np.int64) * n + every[:, 1]) * n + every[:, 2]
    k_own = (key_own[:, 0].astype(np.int64) * n + key_own[:, 1]) * n + key_own[:, 2]
    outside_keys = np.unique(k_every[~mask[owner]])
    hit = np.isin(k_own, outside_keys)
    if boundary:
        keys, counts = np.unique(k_every, return_counts=True)
        hit = hit | np.isin(k_own, keys[counts == 1])
    faces, apex = own[hit], opposite[hit]
    p = mesh.nodes
    normal = np.cross(p[faces[:, 1]] - p[faces[:, 0]], p[faces[:, 2]] - p[faces[:, 0]])
    flip = np.einsum("fd,fd->f", normal, p[faces[:, 0]] - p[apex]) < 0     # make it point away from the apex
    faces[flip] = faces[flip][:, [0, 2, 1]]
    return faces


def _neighbours(mesh: Mesh3D, mask: np.ndarray) -> np.ndarray:
    """(T,) bool: tetrahedra outside ``mask`` that share a node (so also an edge or a face) with one inside it."""
    touched = np.zeros(mesh.num_nodes, dtype=bool)
    touched[mesh.tets[mask].reshape(-1)] = True
    return touched[mesh.tets].any(axis=1) & ~mask


def _rotation_ratios(q: np.ndarray, w: np.ndarray, x0: np.ndarray):
    """For faces q (F, 3, 3) of a body rotating at w (rad/s vector) about x0: (max |v . n| over the vertices /
    (Omega l_F), the largest |v_hat . n| at the vertices off the axis). A face is accepted while the first is <= 1
    and the second <= ROTATION_COSINE_LIMIT."""
    omega = float(np.linalg.norm(w))
    n = np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0])
    n /= np.linalg.norm(n, axis=1)[:, None]
    vk = np.abs(np.einsum("fkd,fd->fk", np.cross(w, q - x0), n))           # |v . n| at the vertices
    h = np.max(np.linalg.norm(q - q[:, [1, 2, 0]], axis=2), axis=1)
    arm = np.linalg.norm(np.cross(w / omega, q - x0), axis=2)              # distance from the axis
    with np.errstate(divide="ignore", invalid="ignore"):
        cosine = np.where(arm > 0, vk / (omega * arm), 0.0).max(axis=1)
    return vk.max(axis=1) / (omega * h), cosine


def check_motion(mesh: Mesh3D, motion, sigma: np.ndarray) -> Motion:
    """Validate ``motion`` (a sequence of Translation / Rotation) against the mesh and the conductivity.

    Raises TypeError or ValueError, naming the entry, for: an entry of another type; a region with zero
    conductivity in it; regions of two entries that overlap; a non-finite velocity, axis point or angular
    velocity; an axis of zero length; a sliding contact with another conductor; a shape that changes under the motion (an interface face beyond the
    tolerances of the module docstring, naming the worst face's centroid and its |v . n| ratio).
    """
    if isinstance(motion, (Translation, Rotation)):
        raise TypeError("motion must be a sequence of Translation / Rotation entries, not a single entry")
    entries = list(motion)
    T = mesh.num_tets
    body = np.full(T, -1)
    vel = np.zeros((T, 4, 3))
    fluxes = []
    origins = []
    p = mesh.nodes
    for k, m in enumerate(entries):
        if not isinstance(m, (Translation, Rotation)):
            raise TypeError(f"motion[{k}] must be a Translation or a Rotation, got {type(m).__name__}")
        mask = _region_mask(mesh, m.regions)
        if not mask.any():
            raise ValueError(f"motion[{k}] ({m.regions!r}) has no tetrahedra")
        if np.any(sigma[mask] <= 0):
            raise ValueError(f"motion[{k}] ({m.regions!r}) has tetrahedra with zero conductivity: only "
                             "conductors move")
        if np.any(body[mask] >= 0):
            raise ValueError(f"motion[{k}] ({m.regions!r}) overlaps motion[{int(body[mask].max())}]")
        body[mask] = k
        faces = _interface(mesh, mask)
        if np.any(_neighbours(mesh, mask) & (sigma > 0)):
            raise ValueError(f"motion[{k}] ({m.regions!r}) touches conducting tetrahedra outside it (a shared face, "
                             "edge or node: a sliding contact with a conductor at rest or with another motion is not "
                             "supported): put them in the same motion entry or separate them by air")
        x = p[mesh.tets[mask]]                                      # (n, 4, 3)
        if isinstance(m, Rotation):
            faces = _interface(mesh, mask, boundary=True)           # a rotating body's cut faces are checked too
        if isinstance(m, Translation):
            v = _vector(m.velocity, f"motion[{k}].velocity")
            vel[mask] = v
            origins.append(np.zeros(3))
            speed = float(np.linalg.norm(v))
            ratio = np.zeros(len(faces))
            if speed > 0 and len(faces):
                n = np.cross(p[faces[:, 1]] - p[faces[:, 0]], p[faces[:, 2]] - p[faces[:, 0]])
                n /= np.linalg.norm(n, axis=1)[:, None]
                ratio = np.abs(n @ (v / speed))
            limit = np.full(len(faces), TRANSLATION_TOLERANCE)
        else:
            x0 = _vector(m.axis_point, f"motion[{k}].axis_point")
            axis = _vector(m.axis_direction, f"motion[{k}].axis_direction")
            length = float(np.linalg.norm(axis))
            if not length > 0:
                raise ValueError(f"motion[{k}].axis_direction has zero length")
            omega = float(real_array(m.angular_velocity, f"motion[{k}].angular_velocity"))
            if not np.isfinite(omega):
                raise ValueError(f"motion[{k}].angular_velocity must be finite")
            w = omega * axis / length
            vel[mask] = np.cross(w, x - x0)
            origins.append(x0)
            ratio = np.zeros(len(faces))
            limit = np.zeros(len(faces))
            if omega != 0 and len(faces):
                ratio, cosine = _rotation_ratios(p[faces], w, x0)   # accepted while ratio <= 1
                limit = np.ones(len(faces))
                coarse = cosine > ROTATION_COSINE_LIMIT                # |v_hat . n| > 0.3: refused whatever the size
                ratio = np.where(coarse, np.maximum(ratio, 1.0 + cosine), ratio)
        worst = int(np.argmax(ratio - limit)) if len(faces) else -1
        if worst >= 0 and ratio[worst] > limit[worst]:
            c = p[faces[worst]].mean(axis=0)
            what = ("|v_hat . n|" if isinstance(m, Translation) else "max |v . n| / (Omega h_F)")
            raise ValueError(f"motion[{k}] ({m.regions!r}): the body's shape changes under the motion: the face "
                             f"at {np.array2string(c, precision=4)} has {what} = {ratio[worst]:.3g} > "
                             f"{limit[worst]:.3g}. A translating body must have a constant cross-section along "
                             "the velocity or end on the domain boundary; a rotating body must be a body of "
                             "revolution about the axis")
        fluxes.append(float(ratio.max(initial=0.0)))
    moving = body >= 0
    rotating = tuple(isinstance(m, Rotation) for m in entries)
    return Motion(moving, body, vel, fluxes, bool(not np.any(vel)), tuple(origins), rotating)


def motional_matrix(space: EdgeSpace3D, sigma: np.ndarray, motion: Motion) -> sp.csr_array:
    """C_ij = int sigma (v x curl W_j) . W_i dV over the moving tetrahedra (exact), (E, E), real."""
    mesh = space.mesh
    t = np.flatnonzero(motion.moving)
    E = space.num_edges
    if not len(t):
        return sp.csr_array((E, E))
    g, vol = tet_gradients(mesh)
    g, vol = g[t], vol[t]
    s = space.signs[t]
    c = _curls(g, s)                                               # (n, 6, 3) curl W_j
    v = motion.vertex_velocity[t]                                  # (n, 4, 3)
    M = (vol / 20.0)[:, None, None] * (np.ones((4, 4)) + np.eye(4))   # (n, 4, 4)
    # int lam_k W_i = M_k,tail grad lam_head - M_k,head grad lam_tail (times the edge sign): (n, 4, 6, 3)
    Lw = (M[:, :, _I, None] * g[:, None, _J, :] - M[:, :, _J, None] * g[:, None, _I, :]) * s[:, None, :, None]
    # (v_k x c_j) . Lw_ki summed over k
    vxc = np.cross(v[:, :, None, :], c[:, None, :, :])             # (n, 4, 6, 3): v_k x c_j
    local = sigma[t][:, None, None] * np.einsum("tkjd,tkid->tij", vxc, Lw)   # (n, 6 rows i, 6 cols j)
    te = space.tet_edges[t]
    rows = np.repeat(te, 6, axis=1).ravel()
    cols = np.tile(te, (1, 6)).ravel()
    out = sp.coo_array((local.ravel(), (rows, cols)), shape=(E, E)).tocsr()
    out.sum_duplicates()
    return out


def peclet_numbers(mesh: Mesh3D, sigma: np.ndarray, mu: np.ndarray, motion: Motion) -> np.ndarray:
    """Pe_T = mu sigma |v|_T h_T / 2 per tetrahedron (0 at rest); mu in H/m per tetrahedron."""
    pe = np.zeros(mesh.num_tets)
    t = np.flatnonzero(motion.moving)
    if not len(t):
        return pe
    v = motion.vertex_velocity[t]
    speed = np.linalg.norm(v, axis=2)
    k = np.argmax(speed, axis=1)
    vmax = speed[np.arange(len(t)), k]
    ok = vmax > 0
    direction = np.zeros((len(t), 3))
    direction[ok] = v[np.arange(len(t)), k][ok] / vmax[ok, None]
    x = mesh.nodes[mesh.tets[t]]                                   # (n, 4, 3)
    proj = np.einsum("tkd,td->tk", x, direction)
    h = proj.max(axis=1) - proj.min(axis=1)
    pe[t] = mu[t] * sigma[t] * vmax * h / 2.0
    return pe


class MovingConductorPecletWarning(UserWarning):
    """A moving conductor solved with element Peclet numbers above 1 (``accept_peclet=True``)."""


def peclet_check(mesh: Mesh3D, pe: np.ndarray, motion: Motion, accept: bool) -> dict:
    """Refuse max Pe > 1 unless ``accept``; then warn. Returns the numbers for ``motion_info``."""
    import warnings
    worst = float(pe.max(initial=0.0))
    above = int(np.count_nonzero(pe > 1.0))
    info = {"peclet_max": worst, "peclet_above_one": above, "peclet_accepted": bool(above and accept)}
    if above:
        t = int(np.argmax(pe))
        text = (f"moving conductor: the element Peclet number mu sigma |v| h / 2 reaches {worst:.3g} "
                f"({above} of {int(np.count_nonzero(motion.moving))} moving tetrahedra above 1; the worst at "
                f"{np.array2string(mesh.nodes[mesh.tets[t]].mean(axis=0), precision=4)}): the Galerkin solution "
                f"oscillates and its drag can be far off while other quantities look converged. Refine along the "
                f"motion by a factor {worst:.3g} there")
        if not accept:
            raise ValueError(text + ", or pass accept_peclet=True to solve anyway")
        warnings.warn(text, MovingConductorPecletWarning, stacklevel=3)
    return info


def steady_operators(space: EdgeSpace3D, sigma: np.ndarray, motion: Motion | None):
    """The node operators of the steady (omega = 0) A-phi system over all nodes, exact:
    D_nj = int sigma (v x curl W_j) . grad lam_n dV (N, E) and L_nm = int sigma grad lam_n . grad lam_m dV (N, N)."""
    mesh = space.mesh
    N, E = mesh.num_nodes, space.num_edges
    t = np.flatnonzero(sigma > 0)
    g, vol = tet_gradients(mesh)
    g, vol, s = g[t], vol[t], space.signs[t]
    w = (sigma[t] * vol)
    L = np.einsum("t,tad,tbd->tab", w, g, g)
    rows = np.repeat(mesh.tets[t], 4, axis=1).ravel()
    cols = np.tile(mesh.tets[t], (1, 4)).ravel()
    Lm = sp.coo_array((L.ravel(), (rows, cols)), shape=(N, N)).tocsr()
    Lm.sum_duplicates()
    if motion is None or motion.is_zero:
        return sp.csr_array((N, E)), Lm
    vbar = motion.vertex_velocity[t].mean(axis=1)                    # int v dV = V v(centroid): v is linear
    c = _curls(g, s)
    vxc = np.cross(vbar[:, None, :], c)                              # (n, 6, 3)
    D = np.einsum("t,tad,tjd->taj", w, g, vxc)                       # (n, 4 nodes, 6 edges)
    rows = np.repeat(mesh.tets[t], 6, axis=1).ravel()
    cols = np.tile(space.tet_edges[t], (1, 4)).ravel()
    Dm = sp.coo_array((D.ravel(), (rows, cols)), shape=(N, E)).tocsr()
    Dm.sum_duplicates()
    return Dm, Lm


def body_quantities(space: EdgeSpace3D, sigma: np.ndarray, motion: Motion, a: np.ndarray, e: np.ndarray,
                    origins, steady: bool):
    """Per moving body and column: loss, Lorentz force and Lorentz torque (about ``origins[k]``), and the loss of
    every conducting tetrahedron, all with J = sigma (E + v x B) and the degree-2 four-point rule (exact: J and the
    lever arm are linear on each tetrahedron). ``steady``: real DC fields (no factor 1/2); otherwise peak phasors,
    time averages 1/2 Re(...)."""
    mesh = space.mesh
    t = np.flatnonzero(sigma > 0)
    nb = len(origins)
    k = a.shape[1]
    loss_all = np.zeros(k)
    force = np.zeros((nb, 3, k))
    torque = np.zeros((nb, 3, k))
    loss = np.zeros((nb, k))
    if not len(t):
        return loss, force, torque, loss_all
    g, vol = tet_gradients(mesh)
    g, vol, s = g[t], vol[t], space.signs[t]
    te = space.tet_edges[t]
    B = np.einsum("tek,ted->tdk", a[te], _curls(g, s))                # (n, 3, k), constant per tetrahedron
    x = mesh.nodes[mesh.tets[t]]
    v = motion.vertex_velocity[t] if motion is not None else np.zeros((len(t), 4, 3))
    body = motion.body[t] if motion is not None else np.full(len(t), -1)
    factor = 1.0 if steady else 0.5
    rule = np.full((4, 4), 0.1381966011250105) + np.eye(4) * (0.5854101966249685 - 0.1381966011250105)
    for lam in rule:
        W = (lam[_I][None, :, None] * g[:, _J, :] - lam[_J][None, :, None] * g[:, _I, :]) * s[:, :, None]
        E = np.einsum("tek,ted->tdk", e[te], W)                      # (n, 3, k)
        vq = np.einsum("k,tkd->td", lam, v)
        J = sigma[t][:, None, None] * (E + np.cross(vq[:, :, None], B, axis=1))
        q = 0.25 * vol
        p = q[:, None] * np.real(np.einsum("tdk,tdk->tk", J, np.conj(J))) / sigma[t][:, None]
        loss_all += factor * p.sum(axis=0)
        JxB = np.real(np.cross(J, np.conj(B), axis=1))               # (n, 3, k)
        xq = np.einsum("k,tkd->td", lam, x)
        for b in range(nb):
            sel = body == b
            if not sel.any():
                continue
            loss[b] += factor * p[sel].sum(axis=0)
            force[b] += factor * np.einsum("t,tdk->dk", q[sel], JxB[sel])
            arm = xq[sel] - origins[b]
            torque[b] += factor * np.einsum("t,tdk->dk", q[sel], np.cross(arm[:, :, None], JxB[sel], axis=1))
    return loss, force, torque, loss_all


def flux_wall_exits(mesh: Mesh3D, motion: Motion, wall_faces: np.ndarray, tolerance=TRANSLATION_TOLERANCE):
    """Faces of a moving body on flux walls that the motion crosses: (count, the largest |v_hat . n|). A translating
    body's face crosses when |v_hat . n| > tolerance; a rotating body's face when it fails the faceting tolerance of
    the shape check (max |v . n| > Omega l_F at its vertices, or |v_hat . n| > ROTATION_COSINE_LIMIT), so the
    faceted side of a body of revolution sliding along a wall is not reported. A flux wall there pins the tangential A where the conductor carries its field
    out, and a thin layer forms; a natural boundary (n x H = 0) does not."""
    if not len(wall_faces) or not motion.moving.any():
        return 0, 0.0
    n = mesh.num_nodes
    wf = np.sort(np.asarray(wall_faces, dtype=int), axis=1)
    wkey = (wf[:, 0].astype(np.int64) * n + wf[:, 1]) * n + wf[:, 2]
    t = np.flatnonzero(motion.moving)
    own = mesh.tets[t][:, _FACES].reshape(-1, 3)
    key = np.sort(own, axis=1)
    k = (key[:, 0].astype(np.int64) * n + key[:, 1]) * n + key[:, 2]
    on = np.isin(k, wkey)
    if not on.any():
        return 0, 0.0
    faces = own[on]
    tet_of = np.repeat(t, 4)[on]
    p = mesh.nodes[faces]
    normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    v = motion.vertex_velocity[tet_of].mean(axis=1)
    speed = np.linalg.norm(v, axis=1)
    safe = np.where(speed > 0, speed, 1.0)
    c = np.where(speed > 0, np.abs(np.einsum("fd,fd->f", normal, v)) / safe, 0.0)
    crosses = c > tolerance
    entry = motion.body[tet_of]
    for b in np.unique(entry):
        if not (b < len(motion.rotating) and motion.rotating[b]):
            continue
        sel = entry == b
        x0 = motion.origins[b]
        # the rotation vector from two vertex velocities: v = w x (x - x0) on the body
        tb = tet_of[sel][0]
        w = _rotation_vector(mesh.nodes[mesh.tets[tb]] - x0, motion.vertex_velocity[tb])
        if not np.any(w):
            crosses[sel] = False
            continue
        ratio, cosine = _rotation_ratios(p[sel], w, x0)
        crosses[sel] = (ratio > 1.0) | (cosine > ROTATION_COSINE_LIMIT)
        c[sel] = np.where(crosses[sel], c[sel], 0.0)
    return int(np.count_nonzero(crosses)), float(c[crosses].max(initial=0.0))


def _rotation_vector(r: np.ndarray, v: np.ndarray) -> np.ndarray:
    """w with v_k = w x r_k for the four vertices of one tetrahedron (least squares; exact for a rigid rotation)."""
    # w x r = -[r]_x w: stack the cross-product matrices
    A = np.zeros((len(r) * 3, 3))
    for k, x in enumerate(r):
        A[3 * k:3 * k + 3] = -np.array([[0, -x[2], x[1]], [x[2], 0, -x[0]], [-x[1], x[0], 0]])
    w, *_ = np.linalg.lstsq(A, v.reshape(-1), rcond=None)
    return w


def skin_cells(mesh: Mesh3D, sigma: np.ndarray, mu: np.ndarray, motion: Motion, omega: float,
               source: np.ndarray | None = None) -> float:
    """The smallest number of cells per estimated skin layer in the moving conductors. The layer is the smaller of
    sqrt(2/(omega mu sigma)) (omega > 0) and the motional layer sqrt(L 2/(mu sigma |v|)), with L the time a point
    of the body spends under the source times |v|: for a translation the extent along v of the source (``source``,
    (T,) bool: the tetrahedra carrying a source current, outside the moving bodies) and of the body, whichever is
    shorter, the body's alone without a source tetrahedron (a wall field); for a rotation the body's largest
    extent. A cell is a tetrahedron's longest edge. inf at rest."""
    t = np.flatnonzero(motion.moving)
    if not len(t):
        return float("inf")
    x = mesh.nodes[mesh.tets[t]]
    h = np.max(np.linalg.norm(x[:, [0, 0, 0, 1, 1, 2]] - x[:, [1, 2, 3, 2, 3, 3]], axis=2), axis=1)
    speed = np.linalg.norm(motion.vertex_velocity[t], axis=2).max(axis=1)
    depth = np.full(len(t), np.inf)
    if omega > 0:
        depth = np.sqrt(2.0 / (omega * mu[t] * sigma[t]))
    for b in np.unique(motion.body[t]):
        sel = motion.body[t] == b
        v = motion.vertex_velocity[t[sel]].reshape(-1, 3)
        vmax = float(np.linalg.norm(v, axis=1).max())
        if vmax == 0:
            continue
        pts = mesh.nodes[np.unique(mesh.tets[t[sel]])]
        rotating = b < len(motion.rotating) and motion.rotating[b]
        if not rotating:                                            # a translation: the extent along v
            v_hat = v[0] / np.linalg.norm(v[0])
            L = float(np.ptp(pts @ v_hat))
            if source is not None and np.any(source & ~motion.moving):
                spts = mesh.nodes[np.unique(mesh.tets[source & ~motion.moving])]
                L = min(L, float(np.ptp(spts @ v_hat)))
        else:                                                       # a rotation: the body's largest extent
            L = float(np.max(np.ptp(pts, axis=0)))
        moving_speed = np.where(speed[sel] > 0, speed[sel], np.inf)
        layer = np.sqrt(L * 2.0 / (mu[t[sel]] * sigma[t[sel]] * moving_speed))
        depth[sel] = np.minimum(depth[sel], layer)
    return float(np.min(depth / h))


class MovingConductorBoundaryWarning(UserWarning):
    """A moving conductor crosses a flux wall (a natural boundary is the condition there), or its skin layer has
    fewer than two cells."""


def wall_image_estimate(mesh: Mesh3D, motion: Motion, mur: np.ndarray, wall_faces: np.ndarray) -> float:
    """The largest, over the moving bodies with mu_r != 1, of chi (rho / d)^2: chi = (mu_r - 1)/(mu_r + 2) (the body's
    mean mu_r), rho half the body's largest extent, d the distance from its centre to the nearest flux-wall node.
    It estimates how much the walls' image changes the body's magnetisation; on a rotating mu_r = 50 sphere in a cubic
    box (walls at 2a, 3a, 4a from the centre) it gives 0.24, 0.10, 0.06 against measured loss errors of 0.26, 0.11,
    0.07. 0 without such a body or without walls."""
    if not len(wall_faces):
        return 0.0
    walls = mesh.nodes[np.unique(np.asarray(wall_faces, dtype=int))]
    worst = 0.0
    for b in np.unique(motion.body[motion.moving]):
        sel = motion.body == b
        mean_mur = float(np.mean(mur[sel]))
        if abs(mean_mur - 1.0) < 1e-12:
            continue
        pts = mesh.nodes[np.unique(mesh.tets[sel])]
        centre = 0.5 * (pts.min(axis=0) + pts.max(axis=0))
        rho = 0.5 * float(np.max(np.ptp(pts, axis=0)))
        d = float(np.min(np.linalg.norm(walls - centre, axis=1)))
        chi = abs(mean_mur - 1.0) / (mean_mur + 2.0)
        worst = max(worst, chi * (rho / d) ** 2 if d > 0 else np.inf)
    return worst
