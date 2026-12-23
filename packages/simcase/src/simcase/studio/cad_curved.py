# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The nodes of second-order elements whose edges follow the CAD's round faces (cad_document_v16.md section 17.3).

``place`` puts the middle node of every edge that has a point of the exact geometry at that point, and moves the nodes
inside the body near the edges that bend, so that no element folds: an elastic solve on the layers of elements round those
that folded or nearly did, one layer, then two and three where one is not enough. That solve knows nothing of folding and
may spoil an element or two; the inner nodes of those are then placed one by one (``_settle``). Where nothing folded before, the move is kept only if the smallest value of
the whole mesh rises by it. The skin's vertices never move. Every
element is then proved: the twenty Bernstein coefficients of its Jacobian determinant, a cubic, are positive, and with them
the determinant everywhere in it.

A face that cannot follow its geometry goes back as a whole, with its rim, to straight edges: one straight edge beside
curved ones changes the face's area more than no curved edge at all. ``straight_faces`` lists it and every face that shares
such an edge.

The mesh is the one the mesher made, before contacts split its nodes, so both sides of a contact get the same nodes.
"""
import functools
import itertools

import numpy as np

#: an element is moved when its Jacobian, over the straight element's, falls below this somewhere on the cubic lattice
POOR = 0.2
#: the most layers of elements round such an element whose inner nodes move
RINGS = 3
#: placing nodes one by one: the value every element round a node is worth reaching, the rounds over the elements that
#: fold, and the trial places in all, so that a hopeless mesh costs seconds
ENOUGH = 0.1
ROUNDS = 20
TRIALS = 100_000
#: the local order of the edge nodes of a ten-node tetrahedron, after its four vertices
EDGES = np.array([(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)])
_CHUNK = 4096
_LATTICE = np.array([p for p in itertools.product(range(4), repeat=4) if sum(p) == 3])


class Placed:
    """``nodes`` (N, 3) after moving, ``edges`` (E, 2) sorted, ``edge_nodes`` (E, 3), ``straight_faces`` (the list of
    section 17.3) and ``moved`` ``{rings, vertices, edge_nodes, least_jacobian}``."""

    def __init__(self, nodes, edges, edge_nodes, straight_faces, moved):
        self.nodes, self.edges, self.edge_nodes = nodes, edges, edge_nodes
        self.straight_faces, self.moved = straight_faces, moved

    def middles(self, pairs):
        """The middle nodes of the edges ``pairs`` (K, 2), in either direction."""
        n = len(self.nodes)
        pairs = np.sort(np.asarray(pairs, dtype=np.int64), axis=1)
        code, want = self.edges[:, 0] * n + self.edges[:, 1], pairs[:, 0] * n + pairs[:, 1]
        at = np.minimum(np.searchsorted(code, want), len(code) - 1)
        if not np.array_equal(code[at], want):
            raise ValueError("an edge is not one of the mesh")
        return self.edge_nodes[at]


def _derivatives(bary):
    """(Q, 10, 3): the derivatives of the ten shape functions along the reference coordinates."""
    deriv = np.zeros((len(bary), 10, 4))
    deriv[:, np.arange(4), np.arange(4)] = 4 * bary - 1
    for k, (i, j) in enumerate(EDGES):
        deriv[:, 4 + k, i], deriv[:, 4 + k, j] = 4 * bary[:, j], 4 * bary[:, i]
    return deriv @ np.vstack((-np.ones(3), np.eye(3)))


def _cubics(bary):
    factor = np.array([6 / np.prod([(1, 1, 2, 6)[k] for k in p]) for p in _LATTICE.tolist()])
    return factor * np.prod(bary[:, None, :] ** _LATTICE[None], axis=2)


@functools.cache
def _tables():
    """The ten-node derivatives on the lattice, and the matrix from a cubic's values there to its Bernstein coefficients."""
    return _derivatives(_LATTICE / 3), np.linalg.inv(_cubics(_LATTICE / 3))


def _det(a):
    """Determinants of (..., 3, 3) by the explicit formula."""
    return (a[..., 0, 0] * (a[..., 1, 1] * a[..., 2, 2] - a[..., 1, 2] * a[..., 2, 1])
            - a[..., 0, 1] * (a[..., 1, 0] * a[..., 2, 2] - a[..., 1, 2] * a[..., 2, 0])
            + a[..., 0, 2] * (a[..., 1, 0] * a[..., 2, 1] - a[..., 1, 1] * a[..., 2, 0]))


def jacobians(points, ten):
    """``(lattice, bernstein)``, (T,) each: the least Jacobian determinant on the twenty lattice points and the least of
    its twenty Bernstein coefficients, over the determinant of the straight element on the same vertices; both -inf
    where that element has no volume."""
    lattice, bernstein = np.empty(len(ten)), np.empty(len(ten))
    for first in range(0, len(ten), _CHUNK):
        s = slice(first, first + _CHUNK)
        lattice[s], bernstein[s] = _least(points[ten[s]])
    return lattice, bernstein


def _least(p):
    """``jacobians`` of elements given by their nodes ``p`` (T, 10, 3)."""
    derivatives, to_bernstein = _tables()
    # (T, 3, Q x 3) by one matrix product, then (T, Q, 3, 3)
    det = _det((p.swapaxes(1, 2) @ derivatives.transpose(1, 0, 2).reshape(10, -1)).reshape(len(p), 3, -1, 3).swapaxes(1, 2))
    straight = _det((p[:, 1:4] - p[:, :1]).swapaxes(-1, -2))
    scale = np.where(straight > 0, straight, np.inf)
    # term by term, not ``det @ to_bernstein.T``: a matrix product may round an element's row differently with other
    # elements beside it, and _settle compares what it finds for a few with what is found for all
    bernstein = det[:, :1] * to_bernstein[:, 0]
    for k in range(1, det.shape[1]):
        bernstein += det[:, k, None] * to_bernstein[:, k]
    return (np.where(straight > 0, det.min(axis=1) / scale, -np.inf),
            np.where(straight > 0, bernstein.min(axis=1) / scale, -np.inf))


def _folded_triangles(nodes, triangles, middle):
    """Which skin triangles, their edges curved, are folded at a corner: the curved triangle's normal there does not
    point to the side of the flat triangle's. No place of the nodes inside helps such a triangle. ``middle``: the
    middle nodes (F, 3, 3) of the edges 01, 12 and 20."""
    p = nodes[triangles]
    flat = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    out = np.zeros(len(triangles), dtype=bool)
    for k in range(3):
        a, b, c = p[:, k], p[:, (k + 1) % 3], p[:, (k + 2) % 3]
        # the tangents at corner k of the curved edges to the next corner and to the one before
        ahead, back = 4 * middle[:, k] - 3 * a - b, 4 * middle[:, (k + 2) % 3] - 3 * a - c
        out |= ~(np.einsum("ij,ij->i", np.cross(ahead, back), flat) > 0)
    return out


def _stiffness(p):
    """(T, 30, 30) of straight ten-node elements with vertices ``p`` (T, 4, 3): an elastic solid whose stiffness is one
    over the square of the element's volume, so that small elements keep their shape and large ones give way."""
    edges = (p[:, 1:4] - p[:, :1]).swapaxes(-1, -2)
    inverse = np.linalg.inv(edges)
    a, b = 0.5854101966249685, 0.1381966011250105
    out = np.zeros((len(p), 30, 30))
    for deriv in _derivatives(np.full((4, 4), b) + (a - b) * np.eye(4)):
        g = deriv @ inverse                                                       # (T, 10, 3)
        dot = np.einsum("tni,tmi->tnm", g, g)
        out += (np.einsum("tnj,tmi->tnimj", g, g) + 2 * np.einsum("tni,tmj->tnimj", g, g)
                + np.einsum("tnm,ij->tnimj", dot, np.eye(3))).reshape(len(p), 30, 30)
    return out / 4


def _move(flat, target, ten, poor, fixed, rings):
    """``target`` with the free nodes of ``rings`` layers of elements round the elements ``poor`` moved as an elastic body
    whose skin goes from ``flat`` to ``target``."""
    import scipy.sparse as sp
    from scipy.sparse.linalg import LinearOperator, cg
    inside = poor.copy()
    for _ in range(rings):
        near = np.zeros(len(flat), dtype=bool)
        near[ten[inside, :4]] = True
        inside = near[ten[:, :4]].any(axis=1)
    free = np.zeros(len(flat), dtype=bool)
    free[ten[inside]] = True
    free[ten[~inside]] = False
    free &= ~fixed
    count = int(free.sum())
    if not count:
        return target
    index = np.full(len(flat), -1)
    index[free] = np.arange(count)
    shift, elements = target - flat, ten[inside]
    rhs, matrix = np.zeros(3 * count), sp.csr_matrix((3 * count, 3 * count))
    for first in range(0, len(elements), _CHUNK):
        t = elements[first:first + _CHUNK]
        local = _stiffness(flat[t[:, :4]])
        dof = np.where(index[t] < 0, -1, 3 * index[t])[:, :, None] + np.where(index[t] < 0, 0, 1)[:, :, None] * np.arange(3)
        dof = dof.reshape(len(t), 30)
        load = -np.einsum("tab,tb->ta", local, shift[t].reshape(len(t), 30) * (dof < 0))
        np.add.at(rhs, dof[dof >= 0], load[dof >= 0])
        row, col = np.repeat(dof, 30, axis=1), np.tile(dof, (1, 30))
        both = (row >= 0) & (col >= 0)
        matrix = matrix + sp.csr_matrix((local.reshape(len(t), 900)[both], (row[both], col[both])), matrix.shape)
    inverse = 1 / matrix.diagonal()
    size = np.abs(rhs).max()
    if size == 0:
        return target
    moved, info = cg(matrix, rhs / size, rtol=1e-8, maxiter=5000,
                     M=LinearOperator(matrix.shape, matvec=lambda v: inverse * np.ravel(v)))
    out = target.copy()
    if info == 0:                                   # not converged: the nodes stay, and the proof decides
        out[free] = flat[free] + size * moved.reshape(-1, 3)
    return out


_AROUND = np.array([d for d in itertools.product((-1.0, 0.0, 1.0), repeat=3) if any(d)])
_AROUND /= np.sqrt((_AROUND ** 2).sum(axis=1))[:, None]


def _settle(points, ten, fixed, proof):
    """``points`` with the free nodes of the elements that fold placed one by one, and the least Bernstein coefficients
    (``proof``, as ``jacobians`` gives them) there. A node tries the 26 directions round it, in steps that halve, and a vertex
    takes the free nodes of its edges half the way. Rounds take turns between two aims, since each alone can get
    stuck: a larger least coefficient of the elements round the node, and a smaller sum of what they lack to ENOUGH."""
    points, proof, vertices = points.copy(), proof.copy(), ten[:, :4].max() + 1
    order = np.argsort(ten.ravel(), kind="stable")
    first = np.searchsorted(ten.ravel()[order], np.arange(len(points) + 1))

    def star(node):
        return order[first[node]:first[node + 1]] // 10
    trials, idle = 0, 0
    for turn in range(ROUNDS):
        bad = np.flatnonzero(~(proof > 0))
        if not len(bad) or idle == 2 or trials > TRIALS:
            break
        idle += 1
        for element in bad[np.argsort(proof[bad], kind="stable")].tolist():
            size = np.ptp(points[ten[element]], axis=0).max()
            for node in ten[element][~fixed[ten[element]]].tolist():
                group, share = [node], [1.0]
                if node < vertices:
                    for t in ten[star(node)]:
                        corner = int(np.flatnonzero(t == node)[0])
                        for k, ends in enumerate(EDGES.tolist()):
                            if corner in ends and not fixed[t[4 + k]] and t[4 + k] not in group:
                                group.append(int(t[4 + k]))
                                share.append(0.5)
                near = np.unique(np.concatenate([star(g) for g in group]))
                share, elements = np.array(share)[:, None], ten[near]

                part = np.zeros((*elements.shape, 1))                       # how far each corner of each element goes along
                for g, along in zip(group, share[:, 0]):
                    part[elements == g] = along

                def worth(steps):
                    """The aim's value with the group moved by each of ``steps`` (K, 3)."""
                    trial = points[elements] + steps[:, None, None] * part
                    least = _least(trial.reshape(-1, 10, 3))[1].reshape(len(steps), -1)
                    if turn % 2 == 0:
                        return least.min(axis=1)
                    return -np.maximum(ENOUGH - np.maximum(least, -1e3), 0).sum(axis=1)
                now, step = worth(np.zeros((1, 3)))[0], size / 4
                while step > size / 300 and now < (ENOUGH if turn % 2 == 0 else 0) and trials <= TRIALS:
                    values = worth(step * _AROUND)
                    trials += len(_AROUND)
                    best = int(values.argmax())
                    if values[best] > now + 1e-9:
                        points[group] += step * _AROUND[best] * share
                        now, idle = values[best], 0
                    else:
                        step /= 2
                proof[near] = jacobians(points, elements)[1]
    return points, proof


def place(nodes, cells, faces, edge_points, round_faces):
    """``Placed``: the nodes of the ten-node mesh of ``nodes`` (N, 3) and ``cells`` (T, 4, positive orientation) that
    follows the exact geometry.

    ``faces`` ``{tag: (F, 3)}`` holds every triangle on a face or a contact area, ``edge_points`` is
    ``(pairs (P, 2), points (P, 3))``, the exact point of an edge's middle, not a number where the geometry gives none,
    and ``round_faces`` the tags of the faces that are not planar. Lengths in one unit, which the answer keeps."""
    nodes, cells = np.asarray(nodes, dtype=float), np.asarray(cells, dtype=np.int64)
    n = len(nodes)
    edges = np.unique(np.sort(cells[:, EDGES].reshape(-1, 2), axis=1), axis=0)
    code = edges[:, 0] * n + edges[:, 1]

    def find(pairs):
        pairs = np.sort(np.asarray(pairs, dtype=np.int64).reshape(-1, 2), axis=1)
        want = pairs[:, 0] * n + pairs[:, 1]
        at = np.minimum(np.searchsorted(code, want), len(code) - 1)
        if not np.array_equal(code[at], want):
            raise ValueError("an edge of a face is not an edge of the mesh")
        return at
    ten = np.column_stack((cells, n + find(cells[:, EDGES].reshape(-1, 2)).reshape(-1, 6)))
    flat = np.vstack((nodes, 0.5 * (nodes[edges[:, 0]] + nodes[edges[:, 1]])))
    pairs, points = np.asarray(edge_points[0], dtype=np.int64).reshape(-1, 2), np.asarray(edge_points[1], dtype=float).reshape(-1, 3)
    at = find(pairs)
    exact = np.full((len(edges), 3), np.nan)
    exact[at] = points
    listed = np.zeros(len(edges), dtype=bool)
    listed[at] = True
    known = listed & np.isfinite(exact).all(axis=1)
    faces = {t: np.asarray(f, dtype=np.int64).reshape(-1, 3) for t, f in faces.items()}
    sides = {t: find(f[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)).reshape(-1, 3) for t, f in faces.items()}   # edges 01, 12, 20
    round_faces = {t for t in round_faces if t in faces}
    owners = {}
    for t in sorted(faces, key=lambda t: t not in round_faces):          # a round face before the plane beside it
        for e in np.unique(sides[t][listed[sides[t]]]).tolist():
            owners.setdefault(e, []).append(t)
    fixed = np.zeros(len(flat), dtype=bool)
    for t, f in faces.items():
        fixed[f], fixed[n + sides[t]] = True, True

    straight = {}

    def give_up(bad_edges, reason="fold"):
        """Marks the faces of ``bad_edges`` straight: the round ones, or the planar ones of an edge no round face has."""
        new = set()
        for e in bad_edges:
            mine = [t for t in owners.get(e, ()) if t in round_faces] or owners.get(e, ())
            new.update(t for t in mine if t not in straight)
        straight.update((t, reason) for t in faces if t in new)
        return bool(new)

    give_up(np.flatnonzero(listed & ~known).tolist(), "no_point")
    while True:
        bent = known.copy()
        for t in straight:
            bent[sides[t]] = False
        target = flat.copy()
        target[n:][bent] = exact[bent]
        folded = []
        for t, f in faces.items():
            touched = np.flatnonzero(bent[sides[t]].any(axis=1))
            if len(touched):
                bad = touched[_folded_triangles(nodes, f[touched], target[n + sides[t][touched]])]
                folded += [e for e in np.unique(sides[t][bad]).tolist() if bent[e]]
        if folded and give_up(folded):
            continue
        out, rings = target, 0
        lattice, proof = jacobians(out, ten)
        poor = (lattice < POOR) | ~(proof > 0)
        if poor.any():
            before = proof
            for rings in range(1, RINGS + 1):
                out = _move(flat, target, ten, poor, fixed, rings)
                _, proof = jacobians(out, ten)
                if not (proof > 0).all():
                    out, proof = _settle(out, ten, fixed, proof)
                if (proof > 0).all():
                    break
            if (before > 0).all() and not proof.min() > before.min():
                # nothing folded before the move: it is kept only if the smallest value of the whole mesh rises, whatever
                # it does to other elements
                out, proof, rings = target, before, 0
        wrong = np.flatnonzero(~(proof > 0))
        if not len(wrong):
            break
        own = np.unique(ten[wrong, 4:] - n)
        if give_up([e for e in own.tolist() if bent[e]]):
            continue
        # an element inside, between faces: those whose bent edges touch it, else all that are left
        touching = np.isin(edges, ten[wrong, :4]).any(axis=1) & bent
        if not give_up(np.flatnonzero(touching).tolist()) and not give_up(np.flatnonzero(bent).tolist()):
            raise ValueError("an element of the straight mesh has no volume")      # nothing is bent any more

    report = []
    for t in faces:
        off = (listed & ~bent)[sides[t]].any(axis=1)
        if off.any():
            whole = t in straight
            report.append(dict(face=t, kept="straight" if whole else "partly", reason=straight.get(t, "rim"),
                               triangles=int(len(off) if whole else off.sum())))
    shifted = ~fixed & (out != flat).any(axis=1)
    moved = dict(rings=int(rings), vertices=int(shifted[:n].sum()), edge_nodes=int(shifted[n:].sum()),
                 least_jacobian=float(proof.min()))
    return Placed(out[:n], edges, out[n:], report, moved)
