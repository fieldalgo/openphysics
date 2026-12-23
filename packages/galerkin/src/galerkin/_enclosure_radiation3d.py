# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Radiation exchange between grey diffuse exterior triangles of tetrahedral heat meshes (package-private).

The 3D counterpart of ``galerkin._enclosure_radiation``. Every exterior triangle of the tags in
``enclosure_radiation`` is a patch of constant radiosity that emits on its outward side (out of the
solid); every exterior triangle of the mesh, listed or not, is opaque.

View factors. ``view_factor_areas`` returns A_i F_ij. Each triangle of a pair is first clipped exactly to
the half-space in front of the other's plane. The inner integral is exact: the factor from a point x with
unit normal n to a polygon in front of it is (1/2 pi) sum_k gamma_k n . u_k over its edges (Lambert), with
gamma_k the angle the edge subtends at x and u_k the unit normal of the plane through x and the edge. The
outer integral over the clipped source takes Radon's seven-point rule on an adaptive subdivision: a
sub-triangle is split in four while its diameter exceeds ``SPLIT_RATIO`` of its distance to the target, at
most ``MAX_DEPTH`` times (pairs that touch). Occlusion is ray-based: the candidate blockers of a pair are
the exterior triangles whose bounding spheres meet the capsule around the segment joining the two clipped
polygons' centroids (radius: the larger of their bounding radii), not the pair's own two, and whose plane and
edge planes do not leave both polygons on one side (exact tests). With candidates, each polygon is split into
``PIECES`` sub-triangles per triangle of its fan and a ray joins every pair of piece centroids (hits strictly
inside a candidate, strictly between the ends). If every ray is clear the pair keeps the unoccluded factor;
otherwise A_i F_ij is the sum over the source pieces (Radon's rule) and the visible target pieces of the exact
point-to-piece factors. The two directions of a pair are computed independently; the solve uses the
symmetrized (A F + (A F)^T)/2.

Radiosity, irradiation, the nodal rates and their exact tangent are ``EnclosureRadiation``'s (facets of
three nodes, Radon's rule, exact for the quartic of a linear face temperature).
"""
import warnings
from collections.abc import Mapping

import numpy as np
from scipy.sparse import csr_array
from scipy.sparse.csgraph import connected_components

from ._enclosure_radiation import SIGMA, EnclosureRadiation
from ._radiation3d import RULE_POINTS, RULE_WEIGHTS
from ._tetra_materials import refuse_live_3d
from ._thermal3d import fully_prescribed_tag
from .core.checks import finite_scalar

__all__ = ["MAX_DEPTH", "MAX_FACES", "PIECES", "SPLIT_RATIO", "EnclosureBalanceWarning", "EnclosureRadiation3D",
           "check_size", "closure_balance", "enclosure_radiation_3d", "view_factor_areas", "warn_closure"]

SPLIT_RATIO = 0.25        # split a source sub-triangle while diameter > SPLIT_RATIO * distance (registered)
MAX_DEPTH = 6             # at most this many four-way splits (registered)
PIECES = 16               # sub-triangles of each polygon of a pair with candidate blockers (registered)
MAX_FACES = 3000          # listed faces at most: O(P^2) pairs (about an hour at 2560), a dense P x P Newton block
_REL = 1e-12              # relative geometric tolerance (of the mesh size)
# EnclosureBalanceWarning (registered): see warn_closure
_EXACT_ROWS = 1e-6        # raw row sums this close to 1 belong to a closed cavity with nothing hidden
_CLOSED = 0.02            # largest open fraction of a group of faces taken as closed but for the discretisation
_LARGE_LOSS = 0.03        # heat exchanged with the ambient over the heat exchanged between the faces
_ISOTHERMAL = 0.01        # of the emission: the least exchange the loss is compared with


class EnclosureBalanceWarning(UserWarning):
    """An almost closed enclosure exchanges, with its ambient temperature, heat that is not small against the
    heat its surfaces exchange with each other: a real small opening, or the error of the view factors."""


def check_size(count):
    """ValueError when more than MAX_FACES faces are listed (before any view-factor work)."""
    if count > MAX_FACES:
        raise ValueError(f"enclosure radiation takes at most {MAX_FACES} listed faces; {count} were given "
                         "(the view factors cost O(P^2) pairs and the Newton tangent has a dense P x P block)")


# --- geometry ---------------------------------------------------------------------------------------

def _clip(polygons, origin, normal, tol):
    """(J,4,3) triangles or quadrilaterals (a repeated last vertex pads a triangle) clipped to
    normal . (x - origin) >= 0 against one or J planes; (J,4,3) padded polygons and a mask of the nonempty.

    A triangle clipped by a plane has at most four vertices; the input is a triangle (padded)."""
    tri = polygons[:, :3]
    d = np.einsum("jvk,jk->jv", tri-np.broadcast_to(origin, (len(tri), 3))[:, None, :],
                  np.broadcast_to(normal, (len(tri), 3)))
    keep = d.max(axis=1) > tol
    out = np.repeat(tri[:, 2:3], 4, axis=1).copy()
    out[:, :3] = tri
    inside = d >= 0
    count = inside.sum(axis=1)
    partial = keep & (count < 3)
    for j in np.flatnonzero(partial):
        vertices = []
        for k in range(3):
            a, b = tri[j, k], tri[j, (k+1) % 3]
            da, db = d[j, k], d[j, (k+1) % 3]
            if da >= 0:
                vertices.append(a)
            if (da >= 0) != (db >= 0):
                vertices.append(a+(b-a)*(da/(da-db)))
        while len(vertices) < 4:
            vertices.append(vertices[-1])
        out[j] = vertices[:4]
    return out, keep


def _fan(polygons):
    """(J,4,3) padded polygons -> (J,2,3,3) the triangles (v0, v1, v2) and (v0, v2, v3)."""
    return np.stack([polygons[:, [0, 1, 2]], polygons[:, [0, 2, 3]]], axis=1)


def _area(tri):
    return 0.5*np.linalg.norm(np.cross(tri[..., 1, :]-tri[..., 0, :], tri[..., 2, :]-tri[..., 0, :]), axis=-1)


def _point_polygon(x, n, polygon):
    """(Q,) factors from the points x (Q,3) with unit normals n (Q,3) or (3,) to the polygons (Q,V,3) in
    front of them (repeated vertices allowed): (1/2 pi) |sum_k gamma_k n . u_k|."""
    r = polygon-x[:, None, :]
    s = np.roll(r, -1, axis=1)
    c = np.cross(r, s)
    norm = np.linalg.norm(c, axis=-1)
    gamma = np.arctan2(norm, np.einsum("qvk,qvk->qv", r, s))
    with np.errstate(divide="ignore", invalid="ignore"):
        term = np.where(norm > 0, gamma*np.einsum("qvk,qk->qv", c, np.broadcast_to(n, x.shape))/norm, 0.0)
    return np.abs(term.sum(axis=1))/(2*np.pi)


def _point_triangle_distance(x, tri):
    """(Q,) distances from the points x (Q,3) to the triangles tri (Q,3,3)."""
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    ab, ac = b-a, c-a
    normal = np.cross(ab, ac)
    nn = np.einsum("qk,qk->q", normal, normal)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = np.einsum("qk,qk->q", x-a, normal)/nn
        foot = x-t[:, None]*normal
        # barycentric coordinates of the foot
        v0, v1, v2 = ab, ac, foot-a
        d00, d01, d11 = (np.einsum("qk,qk->q", v0, v0), np.einsum("qk,qk->q", v0, v1),
                         np.einsum("qk,qk->q", v1, v1))
        d20, d21 = np.einsum("qk,qk->q", v2, v0), np.einsum("qk,qk->q", v2, v1)
        den = d00*d11-d01*d01
        v = (d11*d20-d01*d21)/den
        w = (d00*d21-d01*d20)/den
        inside = (nn > 0) & (v >= 0) & (w >= 0) & (v+w <= 1)          # NaN (a degenerate triangle): False
    plane = np.abs(t)*np.sqrt(nn)
    best = np.full(len(x), np.inf)
    for p, q in ((a, b), (b, c), (c, a)):
        e = q-p
        ee = np.einsum("qk,qk->q", e, e)
        with np.errstate(divide="ignore", invalid="ignore"):
            u = np.clip(np.where(ee > 0, np.einsum("qk,qk->q", x-p, e)/ee, 0.0), 0.0, 1.0)
        best = np.minimum(best, np.linalg.norm(x-(p+u[:, None]*e), axis=1))
    return np.where(inside, plane, best)


def _split(tri):
    """(K,3,3) triangles -> (4K,3,3) by their edge midpoints."""
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    ab, bc, ca = (a+b)/2, (b+c)/2, (c+a)/2
    return np.stack([np.stack([a, ab, ca], 1), np.stack([ab, b, bc], 1), np.stack([ca, bc, c], 1),
                     np.stack([ab, bc, ca], 1)], axis=1).reshape(-1, 3, 3)


def _outer_points(source, target, tol):
    """Quadrature of the clipped sources over the pairs: (pair index, points, weights).

    ``source`` and ``target`` are (J,4,3) padded polygons; each source triangle of the fan is split while
    its diameter exceeds SPLIT_RATIO of its distance to the target (both triangles of its fan)."""
    tri = _fan(source).reshape(-1, 3, 3)
    pair = np.repeat(np.arange(len(source)), 2)
    live = _area(tri) > tol*tol
    tri, pair = tri[live], pair[live]
    target_fan = _fan(target)
    pairs, points, weights = [], [], []
    for depth in range(MAX_DEPTH+1):
        if not len(tri):
            break
        centroid = tri.mean(axis=1)
        radius = np.max(np.linalg.norm(tri-centroid[:, None, :], axis=-1), axis=1)
        gap = np.minimum(_point_triangle_distance(centroid, target_fan[pair, 0]),
                         _point_triangle_distance(centroid, target_fan[pair, 1]))-radius
        accept = (2*radius <= SPLIT_RATIO*gap) | (depth == MAX_DEPTH)
        done = tri[accept]
        if len(done):
            pairs.append(np.repeat(pair[accept], len(RULE_WEIGHTS)))
            points.append(np.einsum("qa,kad->kqd", RULE_POINTS, done).reshape(-1, 3))
            weights.append((_area(done)[:, None]*RULE_WEIGHTS[None, :]).ravel())
        tri = _split(tri[~accept])
        pair = np.repeat(pair[~accept], 4)
    if not pairs:
        return np.zeros(0, dtype=int), np.zeros((0, 3)), np.zeros(0)
    return np.concatenate(pairs), np.concatenate(points), np.concatenate(weights)


def _pieces(polygons):
    """(M,32,3,3) sub-triangles of (M,4,3) padded polygons: each triangle of the fan split twice (16 each;
    the second fan triangle of a triangle is degenerate) and (M,) how many fan triangles are real (1 or 2)."""
    fan = _fan(polygons)
    tri = _split(_split(fan.reshape(-1, 3, 3))).reshape(len(polygons), 2*PIECES, 3, 3)
    return tri, 1+(_area(fan[:, 1]) > 0)


def _blocked(origins, ends, entry_pair, blockers, tol):
    """(M,Ns,Nt) whether the segments from each origin (M,Ns,3) to each end (M,Nt,3) of a pair meet a
    triangle strictly inside and strictly between their ends; the candidate (pair, triangle) entries are
    ``entry_pair`` (E,), sorted, with the triangles ``blockers`` (E,3,3).

    A segment meets the triangle's plane where the signed distances d_o, d_e of its ends (of opposite signs)
    give t = d_o/(d_o - d_e); there the edge functions of the triangle, affine in the point, are
    (1 - t) g(origin) + t g(end), all positive inside."""
    M, Ns, Nt = len(origins), origins.shape[1], ends.shape[1]
    hit = np.zeros((M, Ns, Nt), dtype=bool)
    normal = np.cross(blockers[:, 1]-blockers[:, 0], blockers[:, 2]-blockers[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    edges = np.roll(blockers, -1, axis=1)-blockers                                    # (E,3,3)
    inward = np.cross(normal[:, None, :], edges)                                       # (E,3,3), in-plane
    chunk = max(1, 2**17//(Ns*Nt))
    for start in range(0, len(entry_pair), chunk):
        m = entry_pair[start:start+chunk]
        b, n, w = blockers[start:start+chunk], normal[start:start+chunk], inward[start:start+chunk]
        o, e = origins[m], ends[m]
        do = np.einsum("kad,kd->ka", o-b[:, None, 0], n)                                # (K,Ns)
        de = np.einsum("kad,kd->ka", e-b[:, None, 0], n)                                # (K,Nt)
        go = np.einsum("kavd,kvd->kav", o[:, :, None, :]-b[:, None, :, :], w)           # (K,Ns,3)
        ge = np.einsum("kavd,kvd->kav", e[:, :, None, :]-b[:, None, :, :], w)           # (K,Nt,3)
        cross = ((do[:, :, None] > tol) & (de[:, None, :] < -tol)) | ((do[:, :, None] < -tol) & (de[:, None, :] > tol))
        with np.errstate(divide="ignore", invalid="ignore"):
            t = do[:, :, None]/(do[:, :, None]-de[:, None, :])                          # (K,Ns,Nt)
        inside = cross
        with np.errstate(invalid="ignore"):                    # t is NaN only where ``cross`` is False
            for v in range(3):
                g = go[:, :, None, v]*(1-t)+ge[:, None, :, v]*t
                inside = inside & (g > 0)
        first = np.flatnonzero(np.r_[True, m[1:] != m[:-1]])
        hit[m[first]] |= np.logical_or.reduceat(inside, first, axis=0)
    return hit


def _occluded(source, target, normal, entry_pair, blockers, tol):
    """(M,) A F of the pairs with candidate blockers by piecewise visibility, NaN where every ray is clear."""
    out = np.full(len(source), np.nan)
    spieces, scount = _pieces(source)
    tpieces, tcount = _pieces(target)
    q = len(RULE_WEIGHTS)
    for ns in (1, 2):
        for nt in (1, 2):
            group = np.flatnonzero((scount == ns) & (tcount == nt))
            if not len(group):
                continue
            local = np.full(len(source), -1)
            local[group] = np.arange(len(group))
            keep = local[entry_pair] >= 0
            S, T = spieces[group, :PIECES*ns], tpieces[group, :PIECES*nt]
            hidden = _blocked(S.mean(axis=2), T.mean(axis=2), local[entry_pair[keep]], blockers[keep], tol)
            for g in np.flatnonzero(hidden.any(axis=(1, 2))):
                points = np.einsum("qa,kad->kqd", RULE_POINTS, S[g]).reshape(-1, 3)
                weights = (_area(S[g])[:, None]*RULE_WEIGHTS[None, :]).ravel()
                sub = _point_polygon(np.repeat(points, T.shape[1], axis=0), normal,
                                     np.tile(T[g], (len(points), 1, 1))).reshape(len(points), T.shape[1])
                visible = np.repeat(~hidden[g], q, axis=0)
                out[group[g]] = float(weights@np.sum(np.where(visible, sub, 0.0), axis=1))
    return out


def view_factor_areas(nodes, patches, blockers, *, occlusion=True):
    """(P,P) A_i F_ij for the outward-wound patches (P,3) among the opaque outward-wound ``blockers`` (B,3).

    Row i is computed from patch i (not symmetrized). ``occlusion=False`` ignores the blockers (a check of
    the tests).
    """
    p = np.asarray(nodes, dtype=float)
    patches = np.asarray(patches, dtype=int)
    blockers = np.asarray(blockers, dtype=int)
    tri = p[patches]
    normal = np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    scale = float(np.max(np.ptp(p, axis=0))) if len(p) else 1.0
    tol = _REL*scale
    padded = np.concatenate([tri, tri[:, 2:3]], axis=1)                       # (P,4,3)
    block = p[blockers]
    block_centre = block.mean(axis=1)
    block_radius = np.max(np.linalg.norm(block-block_centre[:, None, :], axis=-1), axis=1)
    block_normal = np.cross(block[:, 1]-block[:, 0], block[:, 2]-block[:, 0])
    block_normal /= np.linalg.norm(block_normal, axis=1)[:, None]
    block_inward = np.cross(block_normal[:, None, :], np.roll(block, -1, axis=1)-block)        # (B,3,3)
    index = {tuple(sorted(f)): k for k, f in enumerate(map(tuple, blockers))}
    own = np.array([index.get(tuple(sorted(f)), -1) for f in map(tuple, patches)])
    P = len(patches)
    af = np.zeros((P, P))
    for i in range(P):
        others = np.flatnonzero(np.arange(P) != i)
        target, ok_t = _clip(padded[others], tri[i, 0], normal[i], tol)
        source, ok_s = _clip(np.broadcast_to(padded[i], (len(others), 4, 3)), tri[others, 0], normal[others], tol)
        ok = ok_t & ok_s
        others, target, source = others[ok], target[ok], source[ok]
        if not len(others):
            continue
        pair, x, w = _outer_points(source, target, tol)
        factor = _point_polygon(x, normal[i], target[pair])
        occluded = np.full(len(others), np.nan)
        if occlusion and len(blockers):
            sc, tc = source.mean(axis=1), target.mean(axis=1)
            reach = np.maximum(np.max(np.linalg.norm(source-sc[:, None], axis=-1), axis=1),
                               np.max(np.linalg.norm(target-tc[:, None], axis=-1), axis=1))
            axis = tc-sc
            length2 = np.einsum("jk,jk->j", axis, axis)
            rel = block_centre[None, :, :]-sc[:, None, :]                       # (J,B,3)
            u = np.clip(np.einsum("jbk,jk->jb", rel, axis)/length2[:, None], 0.0, 1.0)
            dist = np.linalg.norm(rel-u[..., None]*axis[:, None, :], axis=-1)
            near = dist <= reach[:, None]+block_radius[None, :]+tol
            if own[i] >= 0:
                near[:, own[i]] = False
            target_own = own[others]
            has = target_own >= 0
            near[np.flatnonzero(has), target_own[has]] = False
            # a segment between the two polygons crosses a blocker only if they are not on one side of its plane
            jm, bk = np.nonzero(near)
            corners = np.concatenate([source[jm], target[jm]], axis=1)                       # (K,8,3)
            side = np.einsum("kvd,kd->kv", corners-block[bk, :1], block_normal[bk])
            crossing = (side.max(axis=1) > tol) & (side.min(axis=1) < -tol)
            # nor if every corner is outside one edge of the triangle (the edge functions are affine)
            edge = block_inward[bk]                                                         # (K,3,3)
            g = np.einsum("kcvd,kvd->kcv", corners[:, :, None, :]-block[bk][:, None, :, :], edge)
            crossing &= np.all(g.max(axis=1) > 0, axis=1)
            near[jm, bk] = crossing
            jm, bk = np.nonzero(near)
            if len(jm):
                occluded = _occluded(source, target, normal[i], jm, block[bk], tol)
        af[i, others] = np.where(np.isnan(occluded), np.bincount(pair, weights=w*factor, minlength=len(others)),
                                 occluded)
    return af


class EnclosureRadiation3D(EnclosureRadiation):
    """The radiating triangles of one solve, with the interface of ``galerkin._radiation3d.SurfaceRadiation3D``.

    ``faces`` (F,3), ``emissivity`` and ``ambient`` (F,7) (constants per face); ``af`` the raw (F,F) A_i F_ij;
    ``tags`` the tag of each face (None: one tag).
    """

    def __init__(self, n, faces, area, emissivity, ambient, af, tags=None):
        faces = np.asarray(faces, dtype=int)
        weights = area[:, None]*RULE_WEIGHTS[None, :]
        q = len(RULE_WEIGHTS)
        super().__init__(n, faces, RULE_POINTS, weights, np.repeat(emissivity[:, None], q, axis=1),
                         np.repeat(ambient[:, None], q, axis=1), af)
        self.faces = faces
        self.area = area
        self.tags = [""]*len(faces) if tags is None else list(tags)


def closure_balance(enclosure, temperature):
    """What each group of faces that see each other exchanges with its ambient, at the solved temperature.

    A list of dicts, one per group: ``open_fraction`` (of the group's area; negative when row sums exceed 1),
    ``row_defect`` (largest |1 - row sum| before symmetrization), ``row_sums`` (smallest and largest that the solve
    used) and, in W, ``lost`` and ``gained`` (to and from the ambient, summed per tag), ``exchanged`` (between the
    faces) and ``emitted``.
    """
    area, open_fraction = enclosure.area, enclosure.open_fraction
    J, G = enclosure.radiosity(temperature), enclosure.irradiation(temperature)
    ambient = area*open_fraction*(J-SIGMA*enclosure.ambient[:, 0]**4)
    between = np.abs(area*(J-G)-ambient)
    emitted = area*enclosure.eps*enclosure.emission(temperature)
    defect = np.abs(1.0-enclosure.lf.sum(axis=1)/area)
    _names, tag = np.unique(enclosure.tags, return_inverse=True)
    count, group = connected_components(csr_array(enclosure.view_factor > 0), directed=False)
    out = []
    for g in range(count):
        at = np.flatnonzero(group == g)
        net = np.bincount(tag[at], weights=ambient[at])
        out.append({"open_fraction": float(open_fraction[at]@area[at]/area[at].sum()),
                    "row_defect": float(defect[at].max()),
                    "row_sums": (float(1.0-open_fraction[at].max()), float(1.0-open_fraction[at].min())),
                    "lost": float(net[net > 0].sum()), "gained": float(-net[net < 0].sum()),
                    "exchanged": 0.5*float(between[at].sum()), "emitted": float(emitted[at].sum())})
    return out


def warn_closure(enclosure, temperature, *, stacklevel):
    """``EnclosureBalanceWarning`` for the group of faces with the largest loss among those that are closed but for
    at most ``_CLOSED`` of their view, whose raw row sums are not exact, and whose exchange with the ambient exceeds
    ``_LARGE_LOSS`` of the exchange between them (of ``_ISOTHERMAL`` of their emission if that is larger)."""
    worst, largest = None, _LARGE_LOSS
    for b in closure_balance(enclosure, temperature):
        if b["row_defect"] <= _EXACT_ROWS or b["open_fraction"] > _CLOSED:
            continue
        scale = max(b["exchanged"], _ISOTHERMAL*b["emitted"])
        ratio = (b["lost"]+b["gained"])/scale if scale > 0 else 0.0
        if ratio > largest:
            worst, largest = b, ratio
    if worst is None:
        return
    b, (low, high) = worst, worst["row_sums"]
    lost, gained, exchanged = b["lost"], b["gained"], b["exchanged"]
    heat = " and ".join(f"{what} {value:.3g} W {where}" for value, what, where in (
        (lost, "lose", "to"), (gained, "take", "from")) if value > 0.01*(lost+gained))
    share = (f", {(lost+gained)/exchanged:.0%} of" if lost+gained < 10*exchanged
             else ", more than ten times")
    above = (", and a sum above 1 is impossible: that part is an error of the view factors" if high > 1+_EXACT_ROWS
             else "")
    warnings.warn(
        f"enclosure_radiation: the view factors of faces that see each other add up to {1-b['open_fraction']:.2%} of a "
        f"closed enclosure (row sums {low:.4f} to {high:.4f}{above}). Through the difference they {heat} their "
        f"ambient_temperature{share} the {exchanged:.3g} W they exchange with each other. Is there a real opening "
        "this small? If not, this heat is an error of the view factors of partly hidden faces: use smaller faces "
        "there, or an ambient_temperature close to the temperature of the surfaces",
        EnclosureBalanceWarning, stacklevel=stacklevel+1)


def _faces(mesh, mapping, prescribed, exterior):
    """Validated (faces, tags, emissivity, ambient) of ``mapping`` (validated as ``radiation`` is)."""
    used = set()
    faces_all, tags, eps_all, ambient_all = [], [], [], []
    for tag, value in mapping.items():
        label = f"enclosure_radiation on {tag!r}"
        if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
            raise ValueError(f"{label} needs a nonempty exterior face tag")
        faces = np.asarray(mesh.tagged_faces[tag])
        effective = False
        for face in np.sort(faces, axis=1):
            key = tuple(int(i) for i in face)
            if key not in exterior:
                raise ValueError(f"{label} includes a non-exterior face")
            if key in used:
                raise ValueError(f"{label} includes a duplicate face")
            effective = effective or prescribed is None or not all(node in prescribed for node in key)
            used.add(key)
        if not effective:
            raise ValueError(fully_prescribed_tag(label))
        if prescribed is not None:
            refuse_live_3d(value, label)
            if isinstance(value, (str, bytes, Mapping)) or not isinstance(value, (tuple, list)) or len(value) != 2:
                raise ValueError(f"{label} must be an (emissivity, ambient_temperature) pair")
            if callable(value[0]) or callable(value[1]):
                raise ValueError(f"{label} takes constants (callbacks are not supported in enclosure_radiation)")
            emissivity = finite_scalar(value[0], f"{label} emissivity")
            ambient = finite_scalar(value[1], f"{label} ambient temperature")
            if not 0 <= emissivity <= 1:
                raise ValueError(f"{label} emissivity must lie in [0, 1]")
            if ambient <= 0:
                raise ValueError(f"{label} ambient temperature must be an absolute temperature > 0 K")
        else:
            emissivity = ambient = np.nan
        faces_all.append(faces)
        tags.extend([tag]*len(faces))
        eps_all.append(np.full(len(faces), emissivity))
        ambient_all.append(np.full(len(faces), ambient))
    return np.concatenate(faces_all), tags, np.concatenate(eps_all), np.concatenate(ambient_all)


def oriented(mesh, faces):
    """(F,3) ``faces`` wound outward (as ``mesh.outward_boundary_faces``), the (B,3) exterior faces and areas."""
    blockers = mesh.outward_boundary_faces()
    wound = {tuple(sorted(f)): f for f in map(tuple, blockers)}
    patches = np.array([wound[tuple(sorted(int(i) for i in f))] for f in faces], dtype=int).reshape(-1, 3)
    points = mesh.nodes[patches]
    area = 0.5*np.linalg.norm(np.cross(points[:, 1]-points[:, 0], points[:, 2]-points[:, 0]), axis=1)
    if not np.all(np.isfinite(area) & (area > 0)):
        raise ValueError("enclosure_radiation requires finite, positive face areas")
    return patches, blockers, area


def enclosure_radiation_3d(mesh, exterior_faces, prescribed, mapping):
    """The validated ``EnclosureRadiation3D`` of the ``enclosure_radiation`` mapping, or None.

    Faces are validated as ``radiation``'s are (nonempty exterior tag, no duplicate face within the mapping,
    not every triangle of a tag fully prescribed); values are constant finite scalars, 0 <= emissivity <= 1
    and ambient temperature > 0 K.
    """
    if mapping is None:
        return None
    if not isinstance(mapping, Mapping):
        raise ValueError("enclosure_radiation must map exterior face tags to (emissivity, ambient_temperature) "
                         "pairs")
    if not mapping:
        return None
    exterior = {tuple(face) for face in np.sort(exterior_faces, axis=1)}
    faces, tags, eps, ambient = _faces(mesh, mapping, prescribed, exterior)
    check_size(len(faces))
    patches, blockers, area = oriented(mesh, faces)
    af = view_factor_areas(mesh.nodes, patches, blockers) if np.any(eps > 0) else np.zeros((len(faces),) * 2)
    return EnclosureRadiation3D(mesh.num_nodes, patches, area, eps, ambient, af, tags)


def view_factors(mesh, tags):
    """(faces, tags, area, A F) of the listed face tags (validated as exterior, nonempty, no duplicates)."""
    exterior = {tuple(face) for face in np.sort(mesh.boundary_faces(), axis=1)}
    faces, names, _eps, _ambient = _faces(mesh, {tag: None for tag in tags}, None, exterior)
    check_size(len(faces))
    patches, blockers, area = oriented(mesh, faces)
    return patches, names, area, view_factor_areas(mesh.nodes, patches, blockers)
