# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Contact between the touching bodies of a part: a feasibility study (no gate, no public API).

Two elastic bodies touch on faces whose meshes match node for node (a coincident pair at each place), press without
pulling, without friction, with small sliding and an initial gap of 0. Unknowns: the displacement u (linear, quadratic
straight-sided or quadratic with curved edges) and a pressure p, linear on the contact faces, at their vertices. With n
the normal out of the first body, psi_i the vertex hat and G the matrix of the weighted gaps,

    g_i = integral of psi_i (u_2 - u_1) . n,   K u = f + G^T p,   g >= 0,  p >= 0,  p_i g_i = 0,

solved by the primal-dual active set (a set A of pressed vertices: g = 0 on A, p = 0 off it). Each set is one symmetric
indefinite system, factored on the dense fronts of a pattern that holds every contact vertex, each pressure in the same
group as the two nodes it couples (``galerkin.core.cholesky.IndefiniteFactor``); below, "the whole system".

Criteria, written before any run. One that is not met is reported as it is.

Q1 size (first order, two stacked boxes meshed by the CAD route's mesher, and ``galerkin.contact3d`` on the same mesh)
  1a  the whole system's pressures equal contact3d's within 1e-6 of the largest pressure, with the same active set;
  1b  a route is usable for CAD sizes if 10,000 touching vertices and 300,000 unknowns take at most 8,192 MB and 900 s;
  1c  reported, no threshold: time and peak memory of both routes against unknowns and touching vertices.
Q2 second order
  2a  patch test, two stacked blocks under uniform pressure: every p_i within 1e-9 of it, both orders;
  2b  smooth manufactured pressure: observed orders on the last two meshes, quadratic: displacement L2 >= 2.7, energy
      >= 1.8, pressure L2 >= 1.5; linear: 1.8, 0.9, 1.0;
  2c  no oscillation: on the finest mesh the largest difference between the error at an interior vertex and the mean
      error of its neighbours is at most 1 % of the largest pressure;
  2d  controls, to say why: quadratic pressure on quadratic displacement, and node-to-node forces at every quadratic node.
Q3 bodies held by supports and contact together
  3a  the rigid motions left are found before any solve from supports and contact alone: the right number and kind on
      every listed case, as built and turned by an arbitrary rotation, the smallest singular value of a held motion
      at least 1e6 times the largest of a free one;
  3b  a body held only by contact in the pressed direction gives the closed solution within 1e-8;
  3c  a load that pulls a body off is told from one that holds it, before any solve.
Q4 curved faces (a core in a ring of the same radius under outside pressure: the interface pressure is uniform, Lame)
  4a  with 32 edges round the circle the vertex pressures are within 5 % of the closed value, by order and by normal
      (the facet's, the mean of the facets at a vertex, the true cylinder's);
  4b  reported: whether a round pin's turning in its hole is found as free, by normal.
Q5 lift-off (a plate pressed at its middle on a block: its ends rise)
  5a  at most 20 iterations on every mesh, no cycle, from both starts (every vertex pressed; none);
  5b  both starts end at the same set; ten times the load gives the same set and ten times the pressures within 1e-8.

Added after the first runs, and why: the round part's mesh is now rings of points triangulated in the plane (squares taken
to circles, the first one, leave flat corners on the circle, and the quality is listed); an uneven spacing round the circle in 4b (equal facets cancel by symmetry and hid
what the facet normal does); in 3c a support that leaves the tilt free (the first one held it); 3d, a loose body pressed
off its middle so that part of its face lifts, with the closed sums of force and moment within 1e-8, and the same set and
pressures with and without the ground within 1e-6; 3e, a block in a corner under equal pressure on its free faces (every
contact pressure equal to it within 1e-9), with one pressure per face at a vertex of two faces, and with one for both;

a third route, one Cholesky factor of K + r G^T W^-1 G kept for every set and the pressures found by GMRES (``Once``), in Q1,
with 3f and 5d, its sets and pressures against the whole system's; 5e, ``pin``, a round pin pushed sideways in its hole.

3g (``held``): the check over every body at once: two and three blocks stacked and held only at their sides (one free
motion, all moving along z), three and four on a held base (none free, each contact carrying the load); 3h: a block between
two walls pressed down with nu 0 (the walls touch without pressing) and 0.3, beside one wall with no sideways load, a load
away from the wall and toward it: the test after the solve (``after``), the load's balance by pressures (``presses``), the
switching rule with and without a floor on the pressure, and the whole system's factor.

Third round, criteria written before its runs (2027-01-01):

3i  second order by iteration (``iterate``): the matrix of ``Once``, K + r G^T W^-1 G at order 2, solved by conjugate
    gradients preconditioned by the cycle the second-order structural solve uses (``galerkin._amg``'s two-level cycle:
    a block Gauss-Seidel sweep on the ten-node matrix around smoothed aggregation on the vertex field), inside Once's
    GMRES on the pressures. Warm start: each set's pressures start from the last set's (as in Once), and each inner
    solve starts from the projection of its right side on the inner solutions kept so far, against a start from zero.
    The inner tolerance is the outer one times 1e-2, at least 1e-13.
    a) plates_1k at order 2 (301,635 unknowns): the same active set as Once with the factor, pressures within 1e-8 of
       the largest;
    b) usable within 8 GB: at most 8,192 MB peak and 900 s at about 300,000 unknowns; then the same at about 820,000
       (plates_3k at order 2), run only if b) holds at 300,000;
    c) reported: inner iterations per solve, solves, set-up and iteration time, with and without the kept start.
    Where b) is not met it is said so, with what a count before the solve would have to refuse.
5g  lift-off at CAD size (``liftoff``; labelled 4b when written, a label Q4's pin question already had): q1's
    tilted press on plates_3k and plates_10k at order 1, and the same plates with the upper one held by no support along
    z but by the contact, pressed on its top off its middle (part of the face lifts): at most 50 sets on each, from
    every vertex pressed. Reported, no threshold: the sets and the changes per set against the touching vertices, and
    what the limit should grow with.
5f  normals from the CAD mesh (``normals``): for a cylinder, a cone, a sphere and a free-form face meshed by the CAD
    route, what the mesh and the worker's reply carry from which a normal at a contact point can be had, and that
    normal's angle to the exact one at the quadrature points of the contact triangles; both sides of a pair taking the
    slave face's. Analytic faces: at most 1e-9 rad from their parameters. Free-form: reported.

Added after the third round's first runs, and why: 5f measures angles by atan2 of the cross and dot products (arccos of
the dot product has a floor of about 1.5e-8 rad in double precision, which hid the fits' accuracy); 5g builds the engine's
bodies with every exterior face tagged, as Mesh3D requires, and takes the engine from another checkout
(``STUDY_PACKAGES``); the runs of 3i and 5g print their progress to stderr, and 5g on plates_10k runs the study's route
alone (run with the engine it passed the 1,800 s cap of its first run without a line); 5g on plates_3k once more with
every set solved to the tight tolerance, to see whether the rough solves add sets.

Fourth round, criteria written before its runs (2027-01-01): an outer loop that does not move the set one front at a
time (``Bound``). With a slack s >= 0 for the gaps, the equality G u + g0 = s is kept by an augmented Lagrangian
(multipliers lam, weight r W^-1, the factor of Once's K + r G^T W^-1 G kept for every step); for fixed lam the
displacement is eliminated by that factor and the slacks solve a convex quadratic programme with bounds s >= 0 by
modified proportioning with reduced gradient projections (MPRGP: conjugate gradient steps on the free slacks, expansion
steps along the projected gradient, proportioning steps when the chopped gradient dominates); lam is then updated and
r raised when the gaps fall too slowly (SMALBE). Each step of the programme is one solve with the factor.
6a  plates_10k, the upper plate held along z by the contact alone (5g's case): it ends, and its pressures are within
    1e-8 of the largest of the exact answer (the active set's pressures from Once run without a set limit);
6b  its time at most 3 times that of Once on the tilted press of both plates held on the same mesh (Q1's case);
6c  its factor solves on plates_10k at most 2 times those on plates_1k (10.5 times the contact vertices);
6d  the cases that end today give the same sets and pressures within 1e-8 of the largest: 5g on plates_1k and
    plates_3k, Q1's tilted press on plates_1k, 3h's walls (the touching-only walls at nu = 0 included, which must end
    with those points touching and not pressing).
Time box: one implementation and one round of its settings (r, the expansion step, the tolerances); what 6a to 6d reach
then is reported before anything is built on it.

Added after the fourth round's first runs, and why: the polish by Once from the set found (the first design) was left
off, since Once's GMRES took 550 solves at r times 10 and did not converge at r times 100, and the bound loop was run to
a gap of 1e-12 of the largest displacement instead; the set given to a polish is the slacks at their bound with a
pressure above 1e-9 of the largest (the multipliers alone left 942 vertices where 568 press); plates_10k was run without
its reference and with a 3,600 s cap, since plates_3k already showed the time.

Fifth round, criteria written before its runs (2027-01-01): Once's GMRES on the pressures preconditioned from the right
by a lumped inverse of its operator, as FETI's lumped preconditioner: on the pressing vertices (1/r) W^-1 D S D^T W^-1,
D the relative normal motion at each vertex (its hat-weighted normal) and S Once's matrix; on the others 1/w. Each GMRES
starts from the last set's pressures (the correction to them is what it solves).
7a  the plate held along z by the contact alone (5g's case) on plates_3k and plates_10k: at most 20 GMRES steps per set
    on the mean; the same sets and pressures within 1e-8 of the largest as Once without it on plates_3k (5g's tight
    run); on plates_10k, where that run did not end, the answer checked on itself: equilibrium of the free components,
    pressures not negative, no gap below -1e-9 of the largest displacement, p g at most 1e-9 of max p times max |g|.
7b  no loss on the held bodies: Q1's tilted press on plates_3k and plates_10k with no more solves than without it and
    the same sets and pressures within 1e-8.
7c  reported, no threshold, in the same runs: (a) passing sets to 1e-2 while more than 1 % of the vertices change, then
    1e-4, the last 1e-11; (b) the first set taken from the same case on the next coarser plates mesh (each vertex
    pressing when its nearest vertex there pressed): sets, solves and time of each.
Half a day at most; what is reached then is reported.

Added after the fifth round's first runs, and why: the lumped preconditioner made the solves more, with S or K and with
or without the identity term, so the spectrum of the pressure operator was computed on plates_1k's final set (it lies in
the open vertices' rows, I - r W^-1/2 G S^-1 G^T W^-1/2, smallest eigenvalue about 7e-4 / r, and not in the pressing
ones); a coarse correction from the rigid motions held by contact alone (``precondition(..., "coarse")``) and the weight
of r were then measured; the study's Once runs plates_10k with a limit of 200 sets; the check on itself of plates_10k's
answer starts from its set at r times 0.1 (at r times 1, from that set and cold, GMRES did not converge in 600 steps).

Sixth round, criteria written before its runs (2027-01-01): second order at CAD size with the iterative inner solve
of 3i (conjugate gradients with the order-2 structural solve's two-level cycle, the kept start), now with the weight of
the gaps chosen as the engine chooses it (r times 0.1 where a rigid motion is held by contact alone) and started from the
first-order answer on the same vertices (its set, and its pressures as GMRES's first pressures).
8a  plates_1k at order 2 (301,635 unknowns), the tilted press (Q1's case, both plates held) and the plate held along z
    by the contact alone (5g's case): the same sets as the direct factor where it ran (the tilted press, 3i) and
    pressures within 1e-8 of the largest; the contact-held one checked on itself (equilibrium of the free components,
    no negative pressure, no gap below -1e-9 of the largest displacement, p g at most 1e-9 of max p times max |g|);
8b  at most 8,192 MB peak and 900 s, as 3i registered, on each; then plates_3k at order 2 (about 820,000 unknowns)
    reported, run only where 8b holds on plates_1k;
8c  reported: sets, inner solves, conjugate-gradient iterations, set-up, first-order and iteration time, with and
    without the first-order start; and the peak against the unknowns and the ten-node matrix's entries.

Added after the sixth round's first runs, and why: the tilted press started from the first-order answer was run once
more with four threads (OPENPHYSICS_GALERKIN_THREADS and OMP_NUM_THREADS at 4), for the time model.

Seventh round, criteria written before its runs (2027-01-01): no nesting at order 2. For each set A, u and the pressures
p_A together from the saddle system [S_A  -G_A^T; -G_A  0], S_A = K + r G_A^T W_A^-1 G_A (only the set's rows added, so
the rows off the set drop out and p is 0 there), by MINRES with the block preconditioner diag(one two-level cycle of 3i
built on S_A, W_A / r on the pressures: the augmentation makes the pressures' Schur complement G_A S_A^-1 G_A^T close to
W_A / r); the cycle is built again for each set (its set-up was 2.3 to 2.8 s in the sixth round). The set's loop, the
floor (1e-9), the rough (1e-4) and final (1e-11) tolerances, r (times 0.1 where a rigid motion is held by contact alone)
and the first-order start are the sixth round's; off the set the sign is that of r g / w, as Once's. Each MINRES step is
one cycle. S with every row added and r g / w unknowns off the set is not run: its pressures' block on the open rows is
fifth round's, smallest eigenvalue about 7e-4 / r.
9a  plates_1k at order 2, the tilted press started from the first-order answer: the same set as the sixth round's nested
    answer (plates_1k_second_0_1) and pressures within 1e-8 of the largest; the true residuals at the sixth round's
    acceptance: equilibrium of the free components within 1e-9 of the largest of f and G^T p, no negative pressure,
    no gap below -1e-9 of the largest displacement, p g at most 1e-9 of max p times max |g|;
9b  at most 600 MINRES steps in all its sets; if not, the way is dropped, and 9c is not run;
9c  where 9a and 9b hold, the plate held along z by the contact alone (r times 0.1) against plates_1k_second_1_1, the
    same tests as 9a;
9d  reported: steps per set, set-up, iteration and whole time, peak, against the sixth round's 1,048 s and 2,486 s.
At most three hours for the round, the code included.

Added after test runs on a small mesh (plates_dev: stacked(8, 8, 4) over 40 x 40 x 4 mm, 1,536 tetrahedra, no registered
case) and before any registered run, and why: the system is scaled on both sides by (diag(S_A)^-1/2, (r / w)^1/2), which
leaves MINRES's steps the same but not scipy's test (unscaled it stopped at a true residual of 1e-2); and the final
tolerance is 1e-13 in MINRES's own norm, since at 1e-11 the contact-held case's equilibrium was 1.1e-8 and its pressures
2.9e-8 from the nested answer (1e-12: 1.9e-9; 1e-13: 1.5e-10 and 1.7e-10). The criteria are unchanged.
Added after the seventh round's runs, and why: 9c was not met (pressures 2.1e-8 from the nested answer), so the
contact-held plate is run once more with a final tolerance of 1e-14, reported only; it does not count for 9c.
And beside it, also reported only: the final tolerance back at 1e-11, then corrections by the same MINRES (to 1e-6)
on the true residuals of both blocks until the equilibrium of the free components is within 1e-11 of the largest of
the load and G^T p and the set's gaps within 1e-11 of the largest displacement (``Saddle.refine``; on plates_dev the
contact-held case took 3 rounds and 410 steps, pressures 3.9e-11 from the nested answer).

Eighth round, criteria written before its runs (2027-01-01): the seventh round's saddle solve at first order, for
bodies held by contact. For each set the same saddle system with S_A of the four-node stiffness, S_A preconditioned
either by a Cholesky factor of S_A made for each set or by one V-cycle of galerkin._amg.elastic_preconditioner built
for each set, whichever takes less whole time on plates_3k's plate held by contact alone (no registered case; both
reported); the engine's start (every vertex pressed, no first-order start), r times 0.1, rough 1e-4, final 1e-11, then
Saddle.refine to 1e-11.
10a plates_10k, the plate held along z by the contact alone (14,117 contact vertices): the same set as the fifth
    round's answer (w_plates_10k_1_0.1) and pressures within 1e-8 of the largest; equilibrium of the free components
    within 1e-9 of the largest of f and G^T p, no negative pressure, no gap below -1e-9 of the largest displacement,
    p g at most 1e-9 of max p times max |g|. That reference and its own check from its set differed by 1.66e-8 (fifth
    round): a difference between 1e-8 and that is still reported as not met, with this noted;
10b the whole solve, set-up and every factorization or cycle included, at most 450 s on one thread (half of a CAD
    study's 900 s), against the 1,461 s of the nested solve;
10c reported: sets, steps per set, set-up, iteration and whole time, peak.
Where 10a and 10b hold the engine takes it at first order for bodies held by contact only; bodies held by supports keep
today's route to the bit.

Added after the eighth round's runs, and why: 10a's pressures were 3.6e-8 from the fifth round's with the same set and
residuals of 1.9e-13, so ``check10`` takes the fifth round's pressures on its own set to a displacement by one factor
of S_A and measures the set's gaps (reported only; the verdict stands).

Ninth round, criteria written before its runs (2027-01-01): the eighth round's saddle solve at first order with one
factor kept across sets. S_A of the first set is factored; that factor preconditions S_A of the following sets (the
same MINRES, the same scaling, start, r times 0.1, rough 1e-4, final 1e-11, refinement to 1e-11), and S_A is factored
again before the next set only when the steps of the last solve exceed the steps of the first solve at that tolerance
after the last factor by more than the factor's time over the mean time of a step (when the extra steps cost more than
one factorization). The reference for plates_10k is now the solution on 10a's set (the fifth round's set, the same) by
one factor of that set's S_A and MINRES refined to 1e-11 (``reference11``): 10a's answer left its gaps at 8.5e-15 and
the fifth round's at 2.5e-11 of the largest displacement (check10), so the fifth round's is the less accurate one;
10a's own answer was not saved, and its set's solution is what it converged to.
11a plates_10k, the plate held along z by the contact alone: 10a's set, pressures within 1e-8 of the largest from the
    reference, and the true-residual tests of 10a;
11b plates_10k whole solve at most 900 s on one thread;
11c plates_3k and plates_1k, the same case: the fifth round's sets and the true-residual tests of 10a (pressures
    against the fifth round's reported), and a solve (S_A's matrices, factors and MINRES) no slower than the fifth
    round's solve at r times 0.1 on the same plates (98.8 s and 22.2 s: Once's factor and its sets); where slower on
    one or both, it is for use only above the contact vertices of the larger of those that are slower (4,115 or
    1,347).
If 11a or 11b fails, today's route stays and the round ends.

Usage: python studies/contact_between_parts.py {q1|q2|q3|q4|q5|check} [options]; one JSON line per record.
Steel, E 200 GPa and nu 0.3, except where a case says otherwise.
"""
import argparse
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

E, NU = 2e11, 0.3
LAME = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))
#: local edges of a tetrahedron and of a triangle, in the order of the quadratic nodes after the vertices
TET_EDGES = np.array([[0, 1], [1, 2], [0, 2], [0, 3], [1, 3], [2, 3]])
TRI_EDGES = np.array([[0, 1], [1, 2], [0, 2]])


def say(**row):
    row["peak_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
    print(json.dumps(row, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x)), flush=True)


# ---- shapes and rules ------------------------------------------------------------------------------------------------

def _gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def triangle_rule(n=4):
    """Barycentric points and weights (sum 1) by the collapsed product rule, exact to degree 2 n - 2."""
    x, w = _gauss(n)
    a, b = np.meshgrid(x, x, indexing="ij")
    l1, l2 = a.ravel(), (b * (1 - a)).ravel()
    return np.column_stack([1 - l1 - l2, l1, l2]), (2 * np.outer(w, w) * (1 - a)).ravel()


def tetrahedron_rule(n):
    if n == 1:
        return np.full((1, 4), 0.25), np.ones(1)
    x, w = _gauss(n)
    a, b, c = np.meshgrid(x, x, x, indexing="ij")
    l1, l2, l3 = a.ravel(), (b * (1 - a)).ravel(), (c * (1 - a) * (1 - b)).ravel()
    weight = 6 * np.einsum("i,j,k->ijk", w, w, w) * (1 - a) ** 2 * (1 - b)
    return np.column_stack([1 - l1 - l2 - l3, l1, l2, l3]), weight.ravel()


def shapes(bary, order, edges):
    """(points, nodes) values and (points, nodes, corners) derivatives by the barycentric coordinates."""
    k = bary.shape[1]
    if order == 1:
        return bary, np.broadcast_to(np.eye(k), (len(bary), k, k))
    i, j = edges.T
    value = np.column_stack([bary * (2 * bary - 1), 4 * bary[:, i] * bary[:, j]])
    slope = np.zeros((len(bary), k + len(edges), k))
    slope[:, range(k), range(k)] = 4 * bary - 1
    slope[:, range(k, k + len(edges)), i] = 4 * bary[:, j]
    slope[:, range(k, k + len(edges)), j] = 4 * bary[:, i]
    return value, slope


# ---- the model: bodies apart, matched contact faces ------------------------------------------------------------------

class Model:
    """Bodies of a mesh whose tetrahedra of different ``regions`` share nodes on their contact faces, taken apart.

    order 1 or 2; bend(points, ends) -> points: where the middle nodes of a curved mesh go (None: straight)."""

    def __init__(self, nodes, tets, regions, order=1, bend=None, young=None, poisson=NU):
        self.lame = E * poisson / ((1 + poisson) * (1 - 2 * poisson)), E / (2 * (1 + poisson))
        self.young = None if young is None else np.asarray(young, float)[np.asarray(regions)] / E
        nodes, tets, regions = np.asarray(nodes, float), np.asarray(tets), np.asarray(regions)
        count = len(nodes)
        keys, cells = np.unique(regions[:, None] * count + tets, return_inverse=True)
        cells = cells.reshape(tets.shape)
        self.vertices, self.order, self.regions = len(keys), order, regions
        self.x, self.place, self.body = nodes[keys % count], keys % count, keys // count
        faces = np.concatenate([cells[:, f] for f in ([1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1])])
        home = np.tile(np.arange(len(cells)), 4)
        _, first, again = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
        self.outer, home = faces[first[again == 1]], home[first[again == 1]]          # wound outward below
        opposite = self.x[cells[home]].mean(axis=1)
        p = self.x[self.outer]
        inward = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p.mean(axis=1) - opposite) < 0
        self.outer[inward] = self.outer[inward][:, [0, 2, 1]]
        # contact faces: outer faces of two bodies at the same three places; the body of the lower number is the first
        at = np.sort(self.place[self.outer], axis=1)
        order_ = np.lexsort([self.body[self.outer[:, 0]], *at.T])
        same = np.flatnonzero(np.all(at[order_][1:] == at[order_][:-1], axis=1))
        one, two = order_[same], order_[same + 1]
        self.first = self.outer[one]
        twin = {(b, pl): i for i, (b, pl) in enumerate(zip(self.body.tolist(), self.place.tolist()))}
        other = self.body[self.outer[two][:, 0]]
        self.second = np.array([[twin[(int(b), int(pl))] for pl in self.place[t]] for b, t in zip(other, self.first)],
                               dtype=int).reshape(-1, 3)
        self.free_faces = np.setdiff1d(np.arange(len(self.outer)), np.concatenate([one, two]))
        self.cells = cells
        if order == 2:
            ends = np.sort(cells[:, TET_EDGES].reshape(-1, 2), axis=1)
            self.ends, number = np.unique(ends, axis=0, return_inverse=True)
            self.cells = np.column_stack([cells, number.reshape(-1, 6) + self.vertices])
            middle = self.x[self.ends].mean(axis=1)
            if bend is not None:
                middle = bend(middle, self.x[self.ends])
            self.x = np.vstack([self.x, middle])
            self.body = np.concatenate([self.body, self.body[self.ends[:, 0]]])
            pair = np.sort(self.place[self.ends], axis=1)
            _, where = np.unique(pair, axis=0, return_inverse=True)
            self.place = np.concatenate([self.place, where.ravel() + count])
        self.curved = bend is not None and order == 2
        self.size = 3 * len(self.x)

    def lift(self, triangles):
        """The nodes of these triangles at the model's order."""
        if self.order == 1:
            return triangles
        pairs = np.sort(triangles[:, TRI_EDGES].reshape(-1, 2), axis=1)
        key = self.ends[:, 0] * self.vertices + self.ends[:, 1]
        return np.column_stack([triangles, np.searchsorted(key, pairs[:, 0] * self.vertices + pairs[:, 1]).reshape(-1, 3)
                                + self.vertices])

    def _maps(self, bary, cells):
        value, slope = shapes(bary, self.order, TET_EDGES)
        local = slope[:, :, 1:] - slope[:, :, :1]                                     # by the three free coordinates
        jac = np.einsum("qna,eni->qeia", local, self.x[cells])
        return value, np.einsum("qna,qeai->qeni", local, np.linalg.inv(jac)), np.linalg.det(jac) / 6

    def stiffness(self, block=20000):
        rule = tetrahedron_rule(1 if self.order == 1 else 4 if self.curved else 3)
        lam, mu = self.lame
        total = sp.csr_matrix((self.size, self.size))
        for s in range(0, len(self.cells), block):
            cells = self.cells[s:s + block]
            _, grad, vol = self._maps(rule[0], cells)
            w = rule[1][:, None] * np.abs(vol) * (1.0 if self.young is None else self.young[s:s + block])
            n = cells.shape[1]
            gg = np.einsum("qe,qeni,qemj->enimj", w, grad, grad, optimize=True)
            trace = np.einsum("enimi->enm", gg)
            ke = lam * gg + mu * np.swapaxes(gg, 2, 4)
            for i in range(3):
                ke[:, :, i, :, i] += mu * trace
            dof = (3 * cells[:, :, None] + np.arange(3)).reshape(len(cells), -1)
            rows = np.repeat(dof, 3 * n, axis=1).ravel()
            cols = np.tile(dof, (1, 3 * n)).ravel()
            total = total + sp.coo_matrix((ke.reshape(len(cells), -1).ravel(), (rows, cols)), shape=total.shape).tocsr()
        return total

    def load(self, body_force=None, faces=None, traction=None):
        """The load of ``body_force(points)`` and of ``traction(points, normals)`` on these outward triangles."""
        f = np.zeros((len(self.x), 3))
        if body_force is not None:
            bary, w = tetrahedron_rule(4)
            value, _, vol = self._maps(bary, self.cells)
            for q in range(len(w)):
                at = np.einsum("n,eni->ei", value[q], self.x[self.cells])
                part = np.einsum("e,ei,n->eni", w[q] * np.abs(vol[q]), body_force(at), value[q])
                np.add.at(f, self.cells, part)
        if traction is not None:
            tri = self.lift(self.outer[faces])
            value, weight, normal, at = self.surface(tri)
            np.add.at(f, tri, np.einsum("qe,qei,qn->eni", weight, traction(at, normal), value))
        return f.ravel()

    def surface(self, tri, n=5):
        """Shape values (q, nodes), area weights (q, e), unit normals and points (q, e, 3) on triangles of this order."""
        bary, w = triangle_rule(n)
        value, slope = shapes(bary, self.order, TRI_EDGES)
        local = slope[:, :, 1:] - slope[:, :, :1]
        t = np.einsum("qna,eni->qeia", local, self.x[tri])
        cross = np.cross(t[..., 0], t[..., 1])
        size = np.linalg.norm(cross, axis=-1)
        return value, w[:, None] * size / 2, cross / size[..., None], np.einsum("qn,eni->qei", value, self.x[tri])


def box(lengths, cells, origin=(0, 0, 0)):
    from galerkin.mesh3d import box_mesh
    mesh = box_mesh(*lengths, *cells)
    return np.asarray(mesh.nodes) + np.asarray(origin), np.asarray(mesh.tets)


def stacked(nx, ny, nz, lx=1.0, ly=1.0, lz=1.0):
    """One box cut at half its height into two bodies, the upper one (0) the first: its normal points down."""
    nodes, tets = box((lx, ly, lz), (nx, ny, nz), (0, 0, -lz / 2))
    return nodes, tets, (nodes[tets][:, :, 2].mean(axis=1) < 0).astype(int)


# ---- contact ---------------------------------------------------------------------------------------------------------

class Contact:
    """G of a model's contact faces; normal "facet", "mean" (of the facets at a vertex) or a function of the points.

    pressure "vertex" (linear), "quadratic" (at every quadratic node) or "nodes" (node-to-node forces). apart: a vertex
    on two faces that meet at an edge has a pressure for each (faces joined where they turn by less than 40 degrees)."""

    def __init__(self, model, normal="facet", pressure="vertex", apart=True):
        one, two = model.lift(model.first), model.lift(model.second)
        value, weight, n, at = model.surface(one)
        if callable(normal):
            n = normal(at, n)
        elif normal == "mean":
            mean = np.zeros((model.vertices, 3))
            area = np.einsum("qe,qei->ei", weight, n)
            for k in range(3):
                np.add.at(mean, model.first[:, k], area)
            mean /= np.maximum(np.linalg.norm(mean, axis=1, keepdims=True), 1e-300)
            bary = triangle_rule(5)[0]
            n = np.einsum("qk,eki->qei", bary, mean[model.first])
            n /= np.linalg.norm(n, axis=-1, keepdims=True)
        bary = triangle_rule(5)[0]
        hat, carriers = (bary, model.first) if pressure == "vertex" else (value, one)
        side = _smooth(model, model.first) if apart else np.zeros(len(one), dtype=int)
        keys, row = np.unique(side[:, None] * len(model.x) + carriers, return_inverse=True)
        self.at, row = keys % len(model.x), row.reshape(carriers.shape)
        if pressure == "nodes":                                                       # u_2 = u_1 along n at each node
            mean = np.zeros((len(self.at), 3))
            np.add.at(mean, row, np.einsum("qe,qei->ei", weight, n)[:, None])
            self.weight = np.ones(len(self.at))
            mean /= np.linalg.norm(mean, axis=1, keepdims=True)
            twin = np.zeros(len(self.at), dtype=int)
            twin[row] = two
            rows = np.repeat(np.arange(len(self.at)), 3)
            dof = lambda v: (3 * v[:, None] + np.arange(3)).ravel()                  # noqa: E731
            self.G = (sp.coo_matrix((mean.ravel(), (rows, dof(twin))), shape=(len(self.at), model.size))
                      - sp.coo_matrix((mean.ravel(), (rows, dof(self.at))), shape=(len(self.at), model.size))).tocsr()
        else:
            part = np.einsum("qe,qa,qn,qei->eani", weight, hat, value, n, optimize=True)
            rows = np.broadcast_to(row[:, :, None, None], part.shape).ravel()
            G = 0
            for sign, tri in ((-1, one), (1, two)):
                cols = np.broadcast_to((3 * tri[:, :, None] + np.arange(3))[:, None], part.shape).ravel()
                G = G + sign * sp.coo_matrix((part.ravel(), (rows, cols)), shape=(len(self.at), model.size)).tocsr()
            self.G = G
            self.weight = np.zeros(len(self.at))
            np.add.at(self.weight, row, np.einsum("qe,qa->ea", weight, hat))
        self.row, self.hat, self.area, self.points = row, hat, weight, at


def _smooth(model, faces, angle=40.0):
    """The number of the smooth piece of each contact face: joined over an edge where they turn by less than ``angle``."""
    p = model.x[faces]
    n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    edges = np.sort(faces[:, TRI_EDGES].reshape(-1, 2), axis=1)
    home = np.repeat(np.arange(len(faces)), 3)
    order = np.lexsort(edges.T)
    same = np.all(edges[order][1:] == edges[order][:-1], axis=1)
    a, b = home[order][:-1][same], home[order][1:][same]
    near = np.einsum("ij,ij->i", n[a], n[b]) > np.cos(np.radians(angle))
    return sp.csgraph.connected_components(sp.coo_matrix((np.ones(near.sum()), (a[near], b[near])), shape=(len(faces),) * 2), directed=False)[1]


class Cycle(RuntimeError):
    pass


class Whole:
    """The active-set solve by one indefinite factor of the whole system per set.

    ground: a share of the mean diagonal added to K for bodies that a passing set leaves loose; the last set is then
    iterated to the system without it."""

    def __init__(self, model, K, contact, fixed, ground=0.0):
        from galerkin.core.cholesky import Fronts
        size, G = model.size, contact.G
        self.free = np.setdiff1d(np.arange(size), fixed)
        self.K, self.G = K, G
        Gf = G[:, self.free].tocsr()
        self.able = np.asarray(abs(Gf).sum(axis=1)).ravel() > 1e-9 * np.maximum(contact.weight, 1e-300)
        Kf = K[self.free][:, self.free].tocsr()
        size_ = np.abs(Gf.data)
        self.scale = Kf.diagonal().mean() / np.median(size_[size_ > 1e-9 * size_.max()])   # not the entries that only round
        m, n = G.shape[0], len(self.free)
        self.n, self.m = n, m
        pattern = sp.bmat([[_ones(Kf), _ones(Gf).T], [_ones(Gf), sp.identity(m)]], format="csc")
        pattern = (pattern + pattern.T).tocsc()
        pattern.sort_indices()
        node = np.concatenate([self.free // 3, contact.at])
        self.points, self.group = model.x[node], np.unique(model.place[node], return_inverse=True)[1].ravel()
        self.pattern = pattern
        start = time.perf_counter()
        self.fronts = Fronts(pattern, self.points, self.group)
        self.order_s = time.perf_counter() - start
        self.Kf, self.Gf = Kf, Gf
        self.add = ground * Kf.diagonal().mean()
        self.factor_s, self.factors = 0.0, 0

    def _factor(self, active):
        from galerkin.core.cholesky import IndefiniteFactor
        on = sp.diags(active.astype(float))
        K = self.Kf + self.add * sp.identity(self.n) if self.add else self.Kf
        C = -self.scale * (on @ self.Gf)
        off = sp.diags(np.where(active, 0.0, self.Kf.diagonal().mean()))
        S = sp.bmat([[K, C.T], [C, off]], format="csc")
        full = sp.csc_matrix((np.zeros(self.pattern.nnz), self.pattern.indices, self.pattern.indptr), shape=self.pattern.shape)
        column = np.repeat(np.arange(S.shape[0], dtype=np.int64), np.diff(S.indptr))
        home = np.repeat(np.arange(S.shape[0], dtype=np.int64), np.diff(full.indptr)) * S.shape[0] + full.indices
        full.data[np.searchsorted(home, column * S.shape[0] + S.indices)] = S.data
        start = time.perf_counter()
        self.lu = IndefiniteFactor(full, fronts=self.fronts)
        self.factor_s += time.perf_counter() - start
        self.factors += 1

    def solve(self, f, values, fixed, start="all", limit=50, log=None):
        """(u, p, active, iterations)."""
        u = np.zeros(self.K.shape[0])
        u[fixed] = values
        right = (f - self.K @ u)[self.free]
        gap0 = self.G @ u
        active = self.able.copy() if start == "all" else np.zeros(self.m, bool)
        contact_scale = 0.0
        seen = [active.copy()]
        for iteration in range(1, limit + 1):
            self._factor(active)
            b = np.concatenate([right, np.where(active, self.scale * gap0, 0.0)])
            x = self.lu.solve(b)
            if self.add:                                                              # to the system without the ground
                for _ in range(200):
                    new = self.lu.solve(b + np.concatenate([self.add * x[:self.n], np.zeros(self.m)]))
                    done = np.linalg.norm(new - x) <= 1e-13 * np.linalg.norm(new)
                    x = new
                    if done:
                        break
            p = self.scale * x[self.n:] * active
            g = gap0 + self.Gf @ x[:self.n]
            contact_scale = (abs(self.Gf) @ np.abs(x[:self.n])).max()
            new = np.where(active, p > 0, g < -1e-13 * contact_scale) & self.able  # one of the two is 0 on a solved set
            if log is not None:
                log.append(int(np.sum(new != active)))
            if np.array_equal(new, active):
                u[self.free] = x[:self.n]
                return u, p, active, iteration
            if any(np.array_equal(new, old) for old in seen):
                raise Cycle(f"the set of iteration {iteration} was seen before")
            seen.append(new.copy())
            active = new
        raise Cycle(f"no end within {limit} iterations")


class Once:
    """The same active set from one Cholesky factor of K + r G^T W^-1 G, r a stiffness per length, W the vertices' areas.

    With y = p on the set and r g / w off it, u = (that matrix)^-1 (f + G^T y): the unknowns are y alone, found by GMRES
    with a solve per step. The matrix is positive definite where supports and every contact pressed hold the bodies."""

    def __init__(self, model, K, contact, fixed, weight=1.0):
        from galerkin.core.cholesky import Fronts
        self.free = np.setdiff1d(np.arange(model.size), fixed)
        self.G, self.w, self.K = contact.G, contact.weight, K
        self.Gf = contact.G[:, self.free].tocsr()
        self.able = np.asarray(abs(self.Gf).sum(axis=1)).ravel() > 1e-9 * contact.weight
        Kf = K[self.free][:, self.free]
        on = self.Gf[self.able]
        per = np.asarray((on.multiply(on)).sum(axis=0)).ravel()
        touched = per > 1e-18 * per.max()
        self.r = weight * Kf.diagonal()[touched].mean() / np.median(contact.weight)
        S = (Kf + self.r * (on.T @ sp.diags(1 / self.w[self.able]) @ on)).tocsc()
        S.sum_duplicates()
        S.sort_indices()
        from galerkin._structural_eigen import _with_transpose
        S = _with_transpose(S)                                                        # an entry that rounds to 0 on one side only
        node = self.free // 3
        self.S, self.Kf = S, Kf.tocsr()
        start = time.perf_counter()
        self.lu = Fronts(S, model.x[node], np.unique(model.place[node], return_inverse=True)[1].ravel()).factor(S)
        self.factor_s, self.solves, self.factors = time.perf_counter() - start, 0, 1

    def precondition(self, model, contact, which="K"):
        """7: the lumped inverse of the pressing rows' operator, I + (1/r) W^-1/2 D K D^T W^-1/2 in the scaled pressures, D the
        relative normal motion at each vertex along its hat-weighted normal; it is used by ``solve`` when set."""
        twin = {}
        for a, b in zip(model.first.ravel().tolist(), model.second.ravel().tolist()):
            twin[a] = b
        at = contact.at
        rows = np.arange(len(at))
        own = np.asarray(contact.G[rows[:, None], 3 * at[:, None] + np.arange(3)].todense())   # -int psi_i phi_i n
        normal = -own / np.linalg.norm(own, axis=1, keepdims=True)
        other = np.array([twin[int(a)] for a in at])
        r3 = np.repeat(rows, 3)
        D = (sp.coo_matrix((normal.ravel(), (r3, (3 * other[:, None] + np.arange(3)).ravel())), shape=(len(at), model.size))
             - sp.coo_matrix((normal.ravel(), (r3, (3 * at[:, None] + np.arange(3)).ravel())), shape=(len(at), model.size))).tocsr()
        self.D = D[:, self.free].tocsr()
        self.lumped_matrix = self.Kf if which == "K" else self.S
        self.which = which
        if which == "coarse":                                                          # the rigid motions left to contact
            R = rigid(model, contact, np.setdiff1d(np.arange(model.size), self.free))["basis"]
            self.U = (contact.G @ R)[self.able] / np.sqrt(contact.weight[self.able])[:, None] if R.shape[1] else None

    def solve(self, f, values, fixed, start="all", limit=60, log=None, tolerance=1e-11, rough=1e-4, floor=0.0, loose=None,
              y0=None):
        u = np.zeros(self.K.shape[0])
        u[fixed] = values
        right, gap0 = (f - self.K @ u)[self.free], self.G @ u
        on, w, r = np.flatnonzero(self.able), self.w, self.r
        # with a held gap0 the added term acts on the whole gap: its constant part goes to the load
        base = self.lu.solve(right - r * (self.Gf[on].T @ (gap0[on] / w[on])))
        g_base = (gap0 + self.Gf @ base)[on]
        active = self.able[on].copy() if isinstance(start, str) else np.asarray(start, bool)[on]   # 6: a given set
        size = np.sqrt(w[on])                                                         # symmetric scaling of y and the gaps
        y = np.zeros(len(on)) if y0 is None else np.asarray(y0, float)[on]            # 8: a first-order start
        seen, now = [active.copy()], rough                                            # passing sets are solved roughly
        for iteration in range(1, limit + 1):
            getattr(self.lu, "tolerance", lambda t: None)(now)                       # 3i: the inner solves' tolerance
            def act(z):
                self.solves += 1
                g = self.Gf[on] @ self.lu.solve(self.Gf[on].T @ (z / size))
                return np.where(active, r * g, w[on] * z / size - r * g) / size
            b = np.where(active, -r * g_base, r * g_base) / size
            tol = now if loose is None or now <= tolerance or not log or log[-1] <= 0.01 * len(on) else loose
            if getattr(self, "D", None) is None:
                z, info = spla.gmres(spla.LinearOperator((len(on),) * 2, matvec=act, dtype=float), b, x0=y * size, rtol=tol,
                                     atol=0.0, restart=200, maxiter=3)
            else:                                                                      # 7: from the right, on the correction
                Don = self.D[on]
                if self.which == "coarse":
                    U = self.U
                    if U is None:
                        lumped = lambda v: v                                            # noqa: E731
                    else:
                        AU = np.column_stack([act(U[:, j]) for j in range(U.shape[1])])
                        E = U.T @ AU
                        lumped = lambda v, U=U, E=E: v + U @ np.linalg.solve(E, U.T @ v)   # noqa: E731
                else:
                    def lumped(v, active=active):
                        va = np.where(active, v, 0.0)
                        pa = (Don.T @ (va / size))
                        out = va + (Don @ (self.lumped_matrix @ pa)) / size / r             # I + (1/r) lumped inverse
                        return np.where(active, out, v)
                z0 = y * size
                res = b - act(z0)
                self.solves -= 1
                op = spla.LinearOperator((len(on),) * 2, matvec=lambda v: act(lumped(v)), dtype=float)
                v, info = spla.gmres(op, res, rtol=tol * np.linalg.norm(b) / max(np.linalg.norm(res), 1e-300), atol=0.0,
                                     restart=200, maxiter=3)
                z = z0 + lumped(v)
            if info:
                raise Cycle("GMRES did not reach its tolerance")
            y = z / size
            cut = floor * max(np.abs(y).max(), 1e-300)
            new = np.where(active, y > cut, y < -cut)                                      # off the set y is the gap's sign
            if log is not None:
                log.append(int(np.sum(new != active)))
                print(json.dumps(dict(set=iteration, changes=log[-1], solves=self.solves)), file=sys.stderr, flush=True)
            if now > tolerance and any(np.array_equal(new, old) for old in seen):     # an end or a cycle of rough solves
                seen, now = [active.copy()], tolerance
                continue
            if np.array_equal(new, active):
                getattr(self.lu, "tolerance", lambda t: None)(tolerance)
                x = base + self.lu.solve(self.Gf[on].T @ y)
                u[self.free] = x
                p, out = np.zeros(len(w)), np.zeros(len(w), bool)
                p[on], out[on] = np.where(active, y, 0.0), active
                return u, p, out, iteration
            if any(np.array_equal(new, old) for old in seen):
                raise Cycle(f"the set of iteration {iteration} was seen before")
            seen.append(new.copy())
            active = new
        raise Cycle(f"no end within {limit} iterations")


class Bound(Once):
    """6: the gaps kept by an augmented Lagrangian with slacks s >= 0 (SMALBE), each programme in s solved by MPRGP, on
    Once's factor; the set found is then solved exactly by Once's loop started from it.

    In t = s / sqrt(w) (w the vertices' areas) the programme's matrix is I - r W^-1/2 G S^-1 G^T W^-1/2 (times r),
    whose eigenvalues lie in [0, 1]: MPRGP's expansion step is ``step`` (below 2)."""

    def bound(self, f, values, fixed, tolerance=1e-10, outer=200, step=1.9, gamma=1.0, log=None):
        u = np.zeros(self.K.shape[0])
        u[fixed] = values
        right, gap0 = (f - self.K @ u)[self.free], self.G @ u
        on, w, r = np.flatnonzero(self.able), self.w[self.able], self.r
        Gon = self.Gf[on]
        root = np.sqrt(w)
        self.solves = 0

        def S_inv(b):
            self.solves += 1
            return self.lu.solve(b)
        lam = np.zeros(len(on))
        t = np.zeros(len(on))                                                          # every gap closed at the start

        def pieces(lam):
            # u = u0 + r S^-1 G^T W^-1 s; in t: gradient of the programme (divided by r) at t, and its matrix on d
            x0 = S_inv(right + Gon.T @ lam - r * (Gon.T @ (gap0[on] / w)))
            b = -(lam / r - (Gon @ x0 + gap0[on]) / w) * root                           # A t - b = grad / r in t
            return x0, b

        def A(d):
            return d - r * (Gon @ S_inv(Gon.T @ (d / root))) / root
        steps, violation = 0, None
        for k in range(1, outer + 1):
            x0, b = pieces(lam)
            g = A(t) - b

            def parts(t, g):
                free = t > 0
                return np.where(free, g, 0.0), np.where(free, 0.0, np.minimum(g, 0.0))
            phi, beta = parts(t, g)
            p = phi.copy()
            scale = max(np.linalg.norm(b), 1e-300) if k == 1 else scale
            # the programme to a tenth of the last constraint's violation, at least to the final tolerance
            eps = max(tolerance * scale, 1e-2 * scale if violation is None else 0.1 * violation)
            for _ in range(20000):
                if np.linalg.norm(phi + beta) <= eps:
                    break
                reduced = np.where(t > 0, np.minimum(t / step, phi), 0.0)
                if beta @ beta <= gamma ** 2 * (reduced @ phi):
                    Ap = A(p)
                    pAp = p @ Ap
                    if pAp <= 0:
                        break
                    a_cg = (g @ p) / pAp
                    move = p > 0
                    a_f = np.min(t[move] / p[move]) if move.any() else np.inf
                    if a_cg <= a_f:
                        t = t - a_cg * p
                        g = g - a_cg * Ap
                        phi, beta = parts(t, g)
                        p = phi - (phi @ Ap) / pAp * p
                    else:                                                              # expansion
                        t = t - a_f * p
                        g = g - a_f * Ap
                        phi, _ = parts(t, g)
                        t = np.maximum(t - step * phi, 0.0)
                        g = A(t) - b
                        phi, beta = parts(t, g)
                        p = phi.copy()
                else:                                                                  # proportioning
                    d = beta
                    Ad = A(d)
                    a = (d @ g) / (d @ Ad)
                    t = t - a * d
                    g = g - a * Ad
                    phi, beta = parts(t, g)
                    p = phi.copy()
            steps += 1
            # the constraint and the multipliers
            x = x0 + r * S_inv(Gon.T @ (t * root / w))
            c = Gon @ x + gap0[on] - t * root                                            # G u + g0 - s
            lam = lam - r * c / w
            violation = np.linalg.norm(root * c / w)
            gap = np.abs(c / w).max() / max(np.abs(x).max(), 1e-300)
            if log is not None:
                log.append(dict(outer=k, solves=self.solves, gap=float(gap), pressing=int((lam > 0).sum())))
                print(json.dumps(log[-1]), file=sys.stderr, flush=True)
            if gap <= tolerance:
                break
        p_full = np.zeros(len(self.w))
        p_full[on] = lam
        active = np.zeros(len(self.w), bool)
        active[on] = (t == 0) & (lam > 1e-9 * max(lam.max(), 1e-300))                  # at the bound and pressing
        return p_full, active, steps


class Inner:
    """3i: x = S^-1 b by conjugate gradients with the two-level cycle of the second-order structural solve, each solve
    started from the projection of b on the solutions kept so far (kept in an S-orthonormal basis, at most ``keep``)."""

    def __init__(self, model, S_full, fixed, kept=True, keep=100):
        from galerkin import _amg
        held = np.zeros(model.size, bool)
        held[fixed] = True
        self.free = np.flatnonzero(~held)
        start = time.perf_counter()
        interpolation = _amg.vertex_interpolation(model.ends, model.vertices)
        self.cycle, self.levels = _amg.two_level_elastic_preconditioner(S_full, held, model.x, interpolation)
        self.S = S_full[self.free][:, self.free].tocsr()
        self.setup_s = time.perf_counter() - start
        self.kept, self.keep, self.X = kept, keep, np.zeros((len(self.free), 0))
        self.rtol, self.counts, self.iterate_s = 1e-13, [], 0.0

    def tolerance(self, outer):
        self.rtol = max(outer * 1e-2, 1e-13)

    def solve(self, b):
        start = time.perf_counter()
        x0 = self.X @ (self.X.T @ b) if self.kept and self.X.shape[1] else None
        count = [0]

        def step(_):
            count[0] += 1
        M = spla.LinearOperator(self.S.shape, matvec=self.cycle, dtype=float)
        x, info = spla.cg(self.S, b, x0=x0, rtol=self.rtol, atol=0.0, maxiter=2000, M=M, callback=step)
        if info:
            raise Cycle(f"conjugate gradients did not reach {self.rtol:.0e} in 2000 iterations")
        self.counts.append(count[0])
        if len(self.counts) % 10 == 0:                                                # progress, for runs that are stopped
            print(json.dumps(dict(progress=len(self.counts), inner=int(np.sum(self.counts)), rtol=self.rtol,
                                  s=round(self.iterate_s + time.perf_counter() - start, 1))), file=sys.stderr, flush=True)
        if self.kept:
            v = x - self.X @ (self.X.T @ (self.S @ x)) if self.X.shape[1] else x.copy()
            norm = np.sqrt(v @ (self.S @ v))
            if norm > 1e-12 * np.sqrt(x @ (self.S @ x)):
                self.X = np.column_stack([self.X[:, -(self.keep - 1):] if self.X.shape[1] >= self.keep else self.X, v / norm])
        self.iterate_s += time.perf_counter() - start
        return x


class Iterated(Once):
    """3i: Once with its factor replaced by ``Inner``."""

    def __init__(self, model, K, contact, fixed, kept=True, weight=1.0):
        self.free = np.setdiff1d(np.arange(model.size), fixed)
        self.G, self.w, self.K = contact.G, contact.weight, K
        self.Gf = contact.G[:, self.free].tocsr()
        self.able = np.asarray(abs(self.Gf).sum(axis=1)).ravel() > 1e-9 * contact.weight
        Kf = K[self.free][:, self.free]
        on = self.Gf[self.able]
        per = np.asarray((on.multiply(on)).sum(axis=0)).ravel()
        touched = per > 1e-18 * per.max()
        self.r = weight * Kf.diagonal()[touched].mean() / np.median(contact.weight)
        G_on = contact.G[self.able]
        S_full = (K + self.r * (G_on.T @ sp.diags(1 / self.w[self.able]) @ G_on)).tocsr()
        self.lu = Inner(model, S_full, fixed, kept)
        self.factor_s, self.solves, self.factors = self.lu.setup_s, 0, 0


def iterate(path, kept=1):
    """3i: one solve of q1's tilted press at order 2 by ``Iterated``, against Once's saved pressures when there are."""
    data = np.load(path)
    model = Model(data["nodes"], data["tets"], data["regions"], 2)
    x = model.x
    top, bottom = x[:, 2] > x[:, 2].max() - 1e-9, x[:, 2] < x[:, 2].min() + 1e-9
    fixed = dofs(np.flatnonzero(top | bottom), 0, 1, 2)
    move = np.zeros((len(x), 3))
    move[top, 2] = -1e-6 * (x[top, 0] / x[:, 0].max() - 0.4)
    kept = int(kept)
    row = dict(question="3i", part=Path(path).stem, kept=bool(kept), unknowns=model.size - len(fixed))
    start = time.perf_counter()
    try:
        contact = Contact(model)
        K = model.stiffness()
        built = time.perf_counter()
        system = Iterated(model, K, contact, fixed, bool(kept))
        log = []
        u, p, active, turns = system.solve(np.zeros(model.size), move.ravel()[fixed], fixed, log=log)
        inner = system.lu
        counts = np.array(inner.counts)
        row.update(touching=len(p), iterations=turns, changes=log, pressed=int(active.sum()), solves=len(counts),
                   inner_total=int(counts.sum()), inner_mean=float(counts.mean()), inner_max=int(counts.max()),
                   inner_first=counts[:5].tolist(), inner_last=counts[-5:].tolist(), levels=inner.levels,
                   assemble_s=round(built - start, 1), setup_s=round(inner.setup_s, 1), iterate_s=round(inner.iterate_s, 1))
        saved = Path(f"{path[:-4]}_once_2.npz")
        if saved.exists():
            ref = np.load(saved)
            row.update(same_set=bool(np.array_equal(ref["active"], active)), difference=float(np.abs(ref["p"] - p).max() / ref["p"].max()))
        say(**row, s=round(time.perf_counter() - start, 1))
    except (ValueError, Cycle, MemoryError) as exc:
        say(**row, failed=f"{type(exc).__name__}: {exc}"[:300], s=round(time.perf_counter() - start, 1))


def liftoff(path, engine=1, exact=0):
    """5g: the upper plate held along z by the contact alone (in-plane by planes at x = 0 and y = 0 of it, the lower
    plate held at its bottom), pressed on the part of its top within 30 % of its length from x = 0: the study's Once
    route (its sets and changes) and galerkin.matched_contact3d on the same mesh (its time and memory)."""
    data = np.load(path)
    model = Model(data["nodes"], data["tets"], data["regions"], 1)
    x = model.x
    lo, hi = x.min(axis=0), x.max(axis=0)
    upper = model.body == model.body[np.argmax(x[:, 2])]
    bottom = x[:, 2] < lo[2] + 1e-9
    fixed = np.unique(np.concatenate([dofs(np.flatnonzero(bottom), 0, 1, 2), dofs(np.flatnonzero(upper & (x[:, 0] < lo[0] + 1e-9)), 0),
                                      dofs(np.flatnonzero(upper & (x[:, 1] < lo[1] + 1e-9)), 1)]))
    top = np.array([i for i in model.free_faces if np.all(x[model.outer[i]][:, 2] > hi[2] - 1e-9)
                    and x[model.outer[i]][:, 0].mean() < lo[0] + 0.3 * (hi[0] - lo[0])])
    f = model.load(None, top, lambda P, N: -1e6 * N)
    row = dict(question="5g", part=Path(path).stem, unknowns=model.size - len(fixed))
    start = time.perf_counter()
    contact = Contact(model)
    K = model.stiffness()
    found = rigid(model, contact, fixed)
    s = found["values"]
    row.update(vertices=contact.G.shape[0], free_before=int(np.sum(s <= 1e-9 * s[0])), balanced=presses(contact, found["basis"], f),
               check_s=round(time.perf_counter() - start, 1))
    log = []
    try:
        one = Once(model, K, contact, fixed)
        u, p, active, turns = one.solve(f, np.zeros(len(fixed)), fixed, log=log, floor=1e-9, **(dict(rough=1e-11) if int(exact) else {}))
        left = after(model, contact, fixed, u, p, f)
        say(**row, route="once", exact=bool(int(exact)), iterations=turns, changes=log, pressed=int(active.sum()), solves=one.solves,
            after_free=left["free"], s=round(time.perf_counter() - start, 1))
    except (ValueError, Cycle, MemoryError) as exc:
        say(**row, route="once", exact=bool(int(exact)), changes=log, failed=f"{type(exc).__name__}: {exc}"[:300])
        return
    if not int(engine):
        return
    # the engine on the same mesh: each body its own Mesh3D, the contact faces tagged on both sides
    from galerkin.contact3d import ContactPair3D, ElasticBody3D
    from galerkin.matched_contact3d import solve_matched_contact_3d
    from galerkin.mesh3d import Mesh3D
    bodies, number = [], np.zeros(len(x), int)
    held = np.zeros(model.size, bool)
    held[fixed] = True
    slave = int(model.body[model.first[0, 0]])
    for b in (0, 1):
        nodes = np.flatnonzero(model.body == b)
        number[nodes] = np.arange(len(nodes))
    for b in (0, 1):
        nodes = np.flatnonzero(model.body == b)
        tags = {"touch": number[model.first if b == slave else model.second[:, [0, 2, 1]]]}
        mine = top[model.body[model.outer[top][:, 0]] == b]
        if len(mine):
            tags["load"] = number[model.outer[mine]]
        rest = np.setdiff1d(model.free_faces, mine)
        tags["rest"] = number[model.outer[rest[model.body[model.outer[rest][:, 0]] == b]]]
        hold = {(int(number[n]), c): 0.0 for n in nodes for c in range(3) if held[3 * n + c]}
        bodies.append(ElasticBody3D(Mesh3D(x[nodes], number[model.cells[model.body[model.cells[:, 0]] == b]], tagged_faces=tags),
                                    youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=hold,
                                    traction={"load": (0.0, 0.0, -1e6)} if len(mine) else None))
    begun = time.perf_counter()
    try:
        r = solve_matched_contact_3d(bodies, [ContactPair3D((slave, "touch"), (1 - slave, "touch"))])
        c = r.contact[0]
        where = np.flatnonzero(model.body == slave)[c.nodes]
        mine_p = np.zeros(len(x))
        mine_p[where] = c.contact_pressure
        say(**row, route="engine", iterations=r.iterations, pressed=int(c.pressing.sum()),
            difference=float(np.abs(mine_p[contact.at] - p).max() / p.max()), s=round(time.perf_counter() - begun, 1))
    except (ValueError, RuntimeError, MemoryError) as exc:
        say(**row, route="engine", failed=f"{type(exc).__name__}: {exc}"[:300], s=round(time.perf_counter() - begun, 1))


def _plates(path, held_by_contact, order=1):
    """5g's model: the plates of ``path`` at order 1, either both held (q1's tilted press) or the upper one held along z
    by the contact alone and pressed off its middle. (model, fixed, f, values)."""
    data = np.load(path)
    model = Model(data["nodes"], data["tets"], data["regions"], order)
    x = model.x
    lo, hi = x.min(axis=0), x.max(axis=0)
    if not held_by_contact:
        top, bottom = x[:, 2] > hi[2] - 1e-9, x[:, 2] < lo[2] + 1e-9
        fixed = dofs(np.flatnonzero(top | bottom), 0, 1, 2)
        move = np.zeros((len(x), 3))
        move[top, 2] = -1e-6 * (x[top, 0] / x[:, 0].max() - 0.4)
        return model, fixed, np.zeros(model.size), move.ravel()[fixed]
    upper = model.body == model.body[np.argmax(x[:, 2])]
    bottom = x[:, 2] < lo[2] + 1e-9
    fixed = np.unique(np.concatenate([dofs(np.flatnonzero(bottom), 0, 1, 2), dofs(np.flatnonzero(upper & (x[:, 0] < lo[0] + 1e-9)), 0),
                                      dofs(np.flatnonzero(upper & (x[:, 1] < lo[1] + 1e-9)), 1)]))
    top = np.array([i for i in model.free_faces if np.all(x[model.outer[i]][:, 2] > hi[2] - 1e-9)
                    and x[model.outer[i]][:, 0].mean() < lo[0] + 0.3 * (hi[0] - lo[0])])
    return model, fixed, model.load(None, top, lambda P, N: -1e6 * N), np.zeros(len(fixed))


def bounded(path, held_by_contact=1, weight=10, reference=0, digits=10, polish=1):
    """6: ``Bound`` with r times ``weight``, then Once from the set it found (the polish); with ``reference`` also Once
    from every vertex pressed without a set limit, against which the pressures are compared."""
    model, fixed, f, values = _plates(path, int(held_by_contact))
    contact, K = Contact(model), model.stiffness()
    row = dict(question="6", part=Path(path).stem, held_by_contact=bool(int(held_by_contact)), weight=int(weight),
               unknowns=model.size - len(fixed), vertices=contact.G.shape[0])
    start = time.perf_counter()
    b = Bound(model, K, contact, fixed, float(weight))
    factored = time.perf_counter()
    log = []
    pb, ab, steps = b.bound(f, values, fixed, tolerance=10.0 ** -int(digits), log=log)
    found = time.perf_counter()
    bound_solves = b.solves
    b.solves = 0
    changes = []
    if int(polish):
        u, p, active, turns = b.solve(f, values, fixed, start=ab, log=changes, floor=1e-9)
    else:
        p, active, turns = pb, ab, 0
    row.update(digits=int(digits), outer=steps, bound_solves=bound_solves, polish_sets=turns, polish_changes=changes, polish_solves=b.solves,
               factor_s=round(factored - start, 1), bound_s=round(found - factored, 1), s=round(time.perf_counter() - start, 1),
               bound_difference=float(np.abs(pb - p).max() / p.max()), pressed=int(active.sum()),
               last=log[-1] if log else None)
    if int(reference):
        one = Once(model, K, contact, fixed)
        began, changes = time.perf_counter(), []
        try:
            _, q, same, sets = one.solve(f, values, fixed, limit=400, log=changes, floor=1e-9)
            row.update(reference_sets=sets, reference_solves=one.solves, reference_s=round(time.perf_counter() - began, 1),
                       same_set=bool(np.array_equal(same, active)), difference=float(np.abs(q - p).max() / q.max()))
        except (ValueError, Cycle) as exc:
            row.update(reference_failed=f"{type(exc).__name__}: {exc}"[:200])
    say(**row)


def pressure(path, held_by_contact=1, percent=100, variant=0, coarse=""):
    """7: Once on 5g's plates with r times ``percent`` / 100; variant 0 plain, 1 the lumped inverse (I + K form),
    2 the coarse correction from the rigid motions held by contact alone, 3 passing sets to 1e-2 while more than 1 % of
    the vertices change, 4 the first set from the same case on ``coarse`` (another plates file)."""
    from scipy.spatial import cKDTree

    def run(path, start="all", loose=None, which=None):
        model, fixed, f, values = _plates(path, int(held_by_contact))
        contact, K = Contact(model), model.stiffness()
        one = Once(model, K, contact, fixed, int(percent) / 100)
        if which:
            one.precondition(model, contact, which)
        began, log = time.perf_counter(), []
        u, p, active, sets = one.solve(f, values, fixed, floor=1e-9, log=log, start=start, loose=loose, limit=200)
        return model, contact, p, active, dict(sets=sets, solves=one.solves, per_set=round(one.solves / sets, 1),
                                               s=round(time.perf_counter() - began, 1), changes=log)
    variant, start, extra = int(variant), "all", {}
    if variant == 4:
        cm, cc, _, cact, crow = run(coarse)
        model = Model(*(np.load(path)[k] for k in ("nodes", "tets", "regions")), 1)
        start = cact[cKDTree(cm.x[cc.at]).query(model.x[Contact(model).at])[1]]
        extra = dict(coarse_s=crow["s"])
    _, _, p, active, row = run(path, start=start, loose=1e-2 if variant == 3 else None,
                               which={1: "K", 2: "coarse"}.get(variant))
    np.savez(f"{path[:-4]}_pressure_{held_by_contact}_{percent}_{variant}.npz", p=p, active=active)
    say(question="7", part=Path(path).stem, held_by_contact=bool(int(held_by_contact)), weight=int(percent) / 100,
        variant=variant, **row, **extra)


def second(path, held_by_contact=0, start1=1):
    """8: order 2 on 5g's plates by ``Iterated`` (3i's inner solve, the kept start), r times 0.1 where a rigid motion is
    held by contact alone, started from the first-order answer on the same vertices when ``start1``."""
    held_by_contact, start1 = int(held_by_contact), int(start1)
    weight = 0.1 if held_by_contact else 1.0
    row = dict(question="8", part=Path(path).stem, held_by_contact=bool(held_by_contact), start1=bool(start1), weight=weight)
    began = time.perf_counter()
    start, y0 = "all", None
    if start1:
        m1, fixed1, f1, values1 = _plates(path, held_by_contact, 1)
        c1, K1 = Contact(m1), m1.stiffness()
        one = Once(m1, K1, c1, fixed1, weight)
        log1 = []
        _, p1, a1, sets1 = one.solve(f1, values1, fixed1, floor=1e-9, log=log1, limit=200)
        row.update(first_order_sets=sets1, first_order_solves=one.solves, first_order_s=round(time.perf_counter() - began, 1))
        first = {int(a): k for k, a in enumerate(c1.at)}
        del one, K1, m1
    t = time.perf_counter()
    model, fixed, f, values = _plates(path, held_by_contact, 2)
    contact, K = Contact(model), model.stiffness()
    row.update(unknowns=model.size - len(fixed), vertices=contact.G.shape[0], matrix_entries=int(K.nnz), assemble_s=round(time.perf_counter() - t, 1))
    if start1:
        index = np.array([first[int(a)] for a in contact.at])
        start, y0 = a1[index], p1[index]
    system = Iterated(model, K, contact, fixed, True, weight)
    log = []
    try:
        u, p, active, sets = system.solve(f, values, fixed, start=start, y0=y0, log=log, floor=1e-9, limit=200)
    except (ValueError, Cycle, MemoryError) as exc:
        say(**row, failed=f"{type(exc).__name__}: {exc}"[:300], s=round(time.perf_counter() - began, 1))
        return
    counts = np.array(system.lu.counts)
    freed = np.setdiff1d(np.arange(model.size), fixed)
    residual = (K @ u - f - contact.G.T @ p)[freed]
    g = contact.G @ u / contact.weight
    row.update(sets=sets, changes=log, solves=len(counts), inner_total=int(counts.sum()), inner_mean=float(counts.mean()),
               setup_s=round(system.lu.setup_s, 1), iterate_s=round(system.lu.iterate_s, 1), pressed=int(active.sum()),
               equilibrium=float(np.abs(residual).max() / max(np.abs(f[freed]).max(), np.abs(contact.G.T @ p).max())),
               min_pressure=float(p.min() / p.max()), min_gap=float(g.min() / np.abs(u).max()),
               complementarity=float(np.abs(p * g).max() / (p.max() * np.abs(g).max())))
    saved = Path(f"{path[:-4]}_once_2.npz")
    if not held_by_contact and saved.exists():
        ref = np.load(saved)
        row.update(same_set=bool(np.array_equal(ref["active"], active)), difference=float(np.abs(ref["p"] - p).max() / ref["p"].max()))
    np.savez(f"{path[:-4]}_second_{held_by_contact}_{start1}.npz", p=p, active=active)
    say(**row, s=round(time.perf_counter() - began, 1))


class Saddle:
    """9: for each set A, u and p_A together from [S_A -G_A^T; -G_A 0] by MINRES with diag(a two-level cycle of S_A,
    W_A / r) as its preconditioner; S_A = K + r G_A^T W_A^-1 G_A, the cycle built again for each set."""

    def __init__(self, model, K, contact, fixed, weight=1.0, inner="cycle"):
        self.model, self.K, self.fixed, self.inner = model, K.tocsr(), fixed, inner
        self.free = np.setdiff1d(np.arange(model.size), fixed)
        self.G, self.w = contact.G.tocsr(), contact.weight
        self.Gf = self.G[:, self.free].tocsr()
        self.able = np.asarray(abs(self.Gf).sum(axis=1)).ravel() > 1e-9 * contact.weight
        Kf = self.K[self.free][:, self.free]
        on = self.Gf[self.able]
        per = np.asarray((on.multiply(on)).sum(axis=0)).ravel()
        touched = per > 1e-18 * per.max()
        self.r = weight * Kf.diagonal()[touched].mean() / np.median(contact.weight)
        self.held = np.zeros(model.size, bool)
        self.held[fixed] = True
        from galerkin import _amg
        self.interpolation = _amg.vertex_interpolation(model.ends, model.vertices) if model.order == 2 else None
        self.steps, self.setup_s, self.iterate_s, self.refinements = [], 0.0, 0.0, []
        self.kept, self.refactor, self.factors, self.factor_s, self.baseline = None, True, 0, 0.0, {}   # 11

    def _system(self, rows):
        from galerkin import _amg
        start = time.perf_counter()
        GA = self.G[rows]
        S_full = (self.K + self.r * (GA.T @ sp.diags(1 / self.w[rows]) @ GA)).tocsr()
        S = S_full[self.free][:, self.free].tocsr()
        if self.model.order == 2:
            cycle, _ = _amg.two_level_elastic_preconditioner(S_full, self.held, self.model.x, self.interpolation)
        elif self.inner == "kept":                                                    # 11: one factor kept across sets
            if self.refactor:
                from galerkin.core.cholesky import Fronts
                from galerkin._structural_eigen import _with_transpose
                began = time.perf_counter()
                Sc = S.tocsc()
                Sc.sum_duplicates()
                Sc.sort_indices()
                Sc = _with_transpose(Sc)
                node = self.free // 3
                self.kept = None
                self.kept = Fronts(Sc, self.model.x[node], np.unique(self.model.place[node], return_inverse=True)[1].ravel()).factor(Sc)
                self.factor_s, self.factors, self.refactor, self.baseline = time.perf_counter() - began, self.factors + 1, False, {}
            cycle = self.kept.solve
        elif self.inner == "cycle":                                                   # 10: one V-cycle at first order
            cycle, _ = _amg.elastic_preconditioner(S_full, self.held, self.model.x)
        else:                                                                           # 10: a factor of S_A
            from galerkin.core.cholesky import Fronts
            from galerkin._structural_eigen import _with_transpose
            Sc = S.tocsc()
            Sc.sum_duplicates()
            Sc.sort_indices()
            Sc = _with_transpose(Sc)
            node = self.free // 3
            cycle = Fronts(Sc, self.model.x[node], np.unique(self.model.place[node], return_inverse=True)[1].ravel()).factor(Sc).solve
        del S_full
        self.setup_s += time.perf_counter() - start
        return S, GA[:, self.free].tocsr(), cycle

    def _solve(self, rows, right, gap0, x0, rtol):
        S, GA, cycle = self._system(rows)
        self.last = (rows, (S, GA, cycle))
        n, m, r, w = S.shape[0], len(rows), self.r, self.w[rows]
        # scaled on both sides by D = (diag(S)^-1/2, (r / w)^1/2): the same Krylov steps, but scipy's MINRES reached its
        # test at a true residual of 1e-2 unscaled (a test run on a small mesh)
        du, dp = 1 / np.sqrt(S.diagonal()), np.sqrt(r / w)
        D = np.concatenate([du, dp])
        rhs = D * np.concatenate([right - r * (GA.T @ (gap0[rows] / w)), gap0[rows]])
        x0 = x0 / D

        def matvec(v):
            u, p = du * v[:n], dp * v[n:]
            return D * np.concatenate([S @ u - GA.T @ p, -(GA @ u)])

        def precondition(v):
            return np.concatenate([cycle(v[:n] / du) / du, v[n:]])
        count = [0]

        def step(_):
            count[0] += 1
        start = time.perf_counter()
        A = spla.LinearOperator((n + m,) * 2, matvec=matvec, dtype=float)
        M = spla.LinearOperator((n + m,) * 2, matvec=precondition, dtype=float)
        x, info = spla.minres(A, rhs, x0=x0, rtol=rtol, maxiter=5000, M=M, callback=step)
        spent = time.perf_counter() - start
        self.iterate_s += spent
        self.steps.append(count[0])
        if self.inner == "kept" and self.model.order == 1 and count[0]:               # 11: the rule to factor again
            if rtol not in self.baseline:
                self.baseline[rtol] = count[0]
            elif (count[0] - self.baseline[rtol]) * spent / count[0] > self.factor_s:
                self.refactor = True
        print(json.dumps(dict(set=len(self.steps), rows=m, steps=count[0], rtol=rtol, info=int(info),
                              s=round(self.iterate_s, 1))), file=sys.stderr, flush=True)
        if info:
            raise Cycle(f"MINRES did not reach {rtol:.0e} in 5000 steps")
        x = D * x
        return x[:n], x[n:]

    def refine(self, right, gap0, x, pA, target, rtol=1e-6, rounds=30):
        """(a) after the seventh round: corrections by the same MINRES (to ``rtol``) on the true residuals of both blocks
        until the equilibrium of the free components is within ``target`` of the largest of the load and G^T p and the
        set's gaps within ``target`` of the largest displacement."""
        rows, (S, GA, cycle) = self.last
        w, r = self.w[rows], self.r
        b = np.concatenate([right - r * (GA.T @ (gap0[rows] / w)), gap0[rows]])
        n = S.shape[0]
        for k in range(rounds + 1):
            ru = b[:n] - (S @ x - GA.T @ pA)
            rp = b[n:] + GA @ x
            eq = np.abs(ru).max() / max(np.abs(right).max(), np.abs(GA.T @ pA).max())
            gap = np.abs(rp / w).max() / max(np.abs(x).max(), 1e-300)
            self.refinements.append(dict(round=k, equilibrium=float(eq), gap=float(gap)))
            print(json.dumps(self.refinements[-1]), file=sys.stderr, flush=True)
            if eq <= target and gap <= target:
                return x, pA
            if k == rounds:
                raise Cycle(f"refinement did not reach {target:.0e} in {rounds} rounds")
            dx, dp = self._correction(ru, rp, rtol)
            x, pA = x + dx, pA + dp

    def _correction(self, ru, rp, rtol):
        rows, (S, GA, cycle) = self.last
        n, m, r, w = S.shape[0], len(rows), self.r, self.w[rows]
        du, dp = 1 / np.sqrt(S.diagonal()), np.sqrt(r / w)
        D = np.concatenate([du, dp])

        def matvec(v):
            u, p = du * v[:n], dp * v[n:]
            return D * np.concatenate([S @ u - GA.T @ p, -(GA @ u)])

        def precondition(v):
            return np.concatenate([cycle(v[:n] / du) / du, v[n:]])
        count = [0]

        def step(_):
            count[0] += 1
        start = time.perf_counter()
        A = spla.LinearOperator((n + m,) * 2, matvec=matvec, dtype=float)
        M = spla.LinearOperator((n + m,) * 2, matvec=precondition, dtype=float)
        y, info = spla.minres(A, D * np.concatenate([ru, rp]), rtol=rtol, maxiter=5000, M=M, callback=step)
        self.iterate_s += time.perf_counter() - start
        self.steps.append(count[0])
        if info:
            raise Cycle(f"MINRES did not reach {rtol:.0e} in 5000 steps")
        y = D * y
        return y[:n], y[n:]

    def solve(self, f, values, fixed, start="all", y0=None, limit=200, log=None, tolerance=1e-11, rough=1e-4, floor=1e-9,
              refine=None):
        u = np.zeros(self.K.shape[0])
        u[fixed] = values
        right, gap0 = (f - self.K @ u)[self.free], self.G @ u
        on, w, r = np.flatnonzero(self.able), self.w, self.r
        active = self.able[on].copy() if isinstance(start, str) else np.asarray(start, bool)[on]
        p_all = np.zeros(len(w)) if y0 is None else np.where(np.asarray(y0, float) > 0, y0, 0.0)
        x = np.zeros(len(self.free))
        seen, now = [active.copy()], rough
        for iteration in range(1, limit + 1):
            rows = on[active]
            x, pA = self._solve(rows, right, gap0, np.concatenate([x, p_all[rows]]), now)
            p_all = np.zeros(len(w))
            p_all[rows] = pA
            g = (gap0 + self.Gf @ x)[on]
            y = np.where(active, p_all[on], r * g / w[on])
            cut = floor * max(np.abs(y).max(), 1e-300)
            new = np.where(active, y > cut, y < -cut)
            if log is not None:
                log.append(int(np.sum(new != active)))
            if now > tolerance and any(np.array_equal(new, old) for old in seen):
                seen, now = [active.copy()], tolerance
                continue
            if np.array_equal(new, active):
                if refine:
                    x, pA = self.refine(right, gap0, x, pA, refine)
                    p_all[rows] = pA
                u[self.free] = x
                out = np.zeros(len(w), bool)
                out[on] = active
                return u, p_all, out, iteration
            if any(np.array_equal(new, old) for old in seen):
                raise Cycle(f"the set of iteration {iteration} was seen before")
            seen.append(new.copy())
            active = new
        raise Cycle(f"no end within {limit} iterations")


def saddle(path, held_by_contact=0, final=13, refine=0):
    """9: order 2 on 5g's plates by ``Saddle``, started from the first-order answer on the same vertices as in 8."""
    held_by_contact = int(held_by_contact)
    weight = 0.1 if held_by_contact else 1.0
    row = dict(question="9", part=Path(path).stem, held_by_contact=bool(held_by_contact), weight=weight, final=10.0 ** -int(final),
               refine=10.0 ** -int(refine) if int(refine) else None)
    began = time.perf_counter()
    m1, fixed1, f1, values1 = _plates(path, held_by_contact, 1)
    c1, K1 = Contact(m1), m1.stiffness()
    one = Once(m1, K1, c1, fixed1, weight)
    _, p1, a1, sets1 = one.solve(f1, values1, fixed1, floor=1e-9, log=[], limit=200)
    row.update(first_order_sets=sets1, first_order_s=round(time.perf_counter() - began, 1))
    first = {int(a): k for k, a in enumerate(c1.at)}
    del one, K1, m1
    t = time.perf_counter()
    model, fixed, f, values = _plates(path, held_by_contact, 2)
    contact, K = Contact(model), model.stiffness()
    row.update(unknowns=model.size - len(fixed), vertices=contact.G.shape[0], assemble_s=round(time.perf_counter() - t, 1))
    index = np.array([first[int(a)] for a in contact.at])
    system = Saddle(model, K, contact, fixed, weight)
    log = []
    try:
        u, p, active, sets = system.solve(f, values, fixed, start=a1[index], y0=p1[index], log=log, tolerance=10.0 ** -int(final),
                                          refine=10.0 ** -int(refine) if int(refine) else None)
    except (ValueError, Cycle, MemoryError) as exc:
        say(**row, failed=f"{type(exc).__name__}: {exc}"[:300], steps=system.steps, s=round(time.perf_counter() - began, 1))
        return
    freed = np.setdiff1d(np.arange(model.size), fixed)
    residual = (K @ u - f - contact.G.T @ p)[freed]
    g = contact.G @ u / contact.weight
    row.update(refinements=system.refinements)
    row.update(sets=sets, changes=log, steps=system.steps, steps_total=int(np.sum(system.steps)), pressed=int(active.sum()),
               setup_s=round(system.setup_s, 1), iterate_s=round(system.iterate_s, 1),
               equilibrium=float(np.abs(residual).max() / max(np.abs(f[freed]).max(), np.abs(contact.G.T @ p).max())),
               min_pressure=float(p.min() / p.max()), min_gap=float(g.min() / np.abs(u).max()),
               complementarity=float(np.abs(p * g).max() / (p.max() * np.abs(g).max())))
    saved = Path(f"{path[:-4]}_second_{held_by_contact}_1.npz")
    if saved.exists():
        ref = np.load(saved)
        row.update(same_set=bool(np.array_equal(ref["active"], active)), difference=float(np.abs(ref["p"] - p).max() / ref["p"].max()))
    np.savez(f"{path[:-4]}_saddle_{held_by_contact}.npz", p=p, active=active)
    say(**row, s=round(time.perf_counter() - began, 1))


def saddle1(path, inner="cycle"):
    """10: the saddle solve at first order on 5g's plate held along z by the contact alone, from every vertex pressed, r
    times 0.1, refined to 1e-11, S_A preconditioned by ``inner`` ("cycle" or "factor"), against the fifth round's
    answer at r times 0.1 (w_<plates>_1_0.1)."""
    row = dict(question="10", part=Path(path).stem, inner=inner)
    began = time.perf_counter()
    model, fixed, f, values = _plates(path, 1, 1)
    contact, K = Contact(model), model.stiffness()
    row.update(unknowns=model.size - len(fixed), vertices=contact.G.shape[0], assemble_s=round(time.perf_counter() - began, 1))
    t = time.perf_counter()
    system = Saddle(model, K, contact, fixed, 0.1, inner)
    log = []
    try:
        u, p, active, sets = system.solve(f, values, fixed, log=log, refine=1e-11)
    except (ValueError, Cycle, MemoryError) as exc:
        say(**row, failed=f"{type(exc).__name__}: {exc}"[:300], steps=system.steps, s=round(time.perf_counter() - t, 1))
        return
    solve_s = time.perf_counter() - t
    freed = np.setdiff1d(np.arange(model.size), fixed)
    residual = (K @ u - f - contact.G.T @ p)[freed]
    g = contact.G @ u / contact.weight
    row.update(sets=sets, changes=log, steps=system.steps, steps_total=int(np.sum(system.steps)), pressed=int(active.sum()),
               refinements=system.refinements, setup_s=round(system.setup_s, 1), iterate_s=round(system.iterate_s, 1),
               solve_s=round(solve_s, 1),
               equilibrium=float(np.abs(residual).max() / max(np.abs(f[freed]).max(), np.abs(contact.G.T @ p).max())),
               min_pressure=float(p.min() / p.max()), min_gap=float(g.min() / np.abs(u).max()),
               complementarity=float(np.abs(p * g).max() / (p.max() * np.abs(g).max())))
    row.update(factors=system.factors)
    for name, saved in (("", Path(path).with_name(f"w_{Path(path).stem}_1_0.1.npz")),
                        ("_reference11", Path(f"{path[:-4]}_reference11.npz"))):
        if saved.exists():
            ref = np.load(saved)
            row.update({f"same_set{name}": bool(np.array_equal(ref["active"], active)),
                        f"difference{name}": float(np.abs(ref["p"] - p).max() / ref["p"].max())})
    np.savez(f"{path[:-4]}_saddle1.npz", p=p, active=active)
    say(**row, s=round(time.perf_counter() - began, 1))


def reference11(path):
    """11: the reference on 10a's set (the fifth round's) of 5g's plate held by contact alone: one factor of the set's
    S_A, MINRES to 1e-11 from zero, then Saddle.refine to 1e-11; saved as <plates>_reference11.npz."""
    model, fixed, f, values = _plates(path, 1, 1)
    contact, K = Contact(model), model.stiffness()
    system = Saddle(model, K, contact, fixed, 0.1, "factor")
    ref = np.load(Path(path).with_name(f"w_{Path(path).stem}_1_0.1.npz"))
    rows = np.flatnonzero(ref["active"])
    u = np.zeros(model.size)
    u[fixed] = values
    right, gap0 = (f - K @ u)[system.free], contact.G @ u
    began = time.perf_counter()
    x, pA = system._solve(rows, right, gap0, np.zeros(len(system.free) + len(rows)), 1e-11)
    x, pA = system.refine(right, gap0, x, pA, 1e-11)
    p = np.zeros(len(contact.weight))
    p[rows] = pA
    np.savez(f"{path[:-4]}_reference11.npz", p=p, active=ref["active"])
    say(question="reference11", part=Path(path).stem, steps=system.steps, refinements=system.refinements,
        difference_fifth=float(np.abs(p - ref["p"]).max() / ref["p"].max()), min_pressure=float(p.min() / p.max()),
        s=round(time.perf_counter() - began, 1))


def check10(path):
    """(after the eighth round, reported only) on the fifth round's set of 5g's plate held by contact alone: for the
    fifth round's pressures and for 10a's, u = S_A^-1 (the load + G_A^T p) by one factor of S_A, then the gaps of the
    set, the one residual left once equilibrium holds exactly: the smaller is the closer answer of that set."""
    from galerkin.core.cholesky import Fronts
    from galerkin._structural_eigen import _with_transpose
    model, fixed, f, values = _plates(path, 1, 1)
    contact, K = Contact(model), model.stiffness()
    system = Saddle(model, K, contact, fixed, 0.1, "factor")
    ref = np.load(Path(path).with_name(f"w_{Path(path).stem}_1_0.1.npz"))
    saved = Path(f"{path[:-4]}_saddle1.npz")
    mine = np.load(saved) if saved.exists() else None
    rows = np.flatnonzero(ref["active"])
    free, r, w = system.free, system.r, contact.weight[rows]
    u0 = np.zeros(model.size)
    u0[fixed] = values
    right, gap0 = (f - K @ u0)[free], contact.G @ u0
    GA = contact.G[rows][:, free].tocsr()
    S = (K[free][:, free] + r * (GA.T @ sp.diags(1 / w) @ GA)).tocsc()
    S.sum_duplicates()
    S.sort_indices()
    S = _with_transpose(S)
    node = free // 3
    lu = Fronts(S, model.x[node], np.unique(model.place[node], return_inverse=True)[1].ravel()).factor(S)
    row = dict(question="check10", part=Path(path).stem)
    if mine is not None:
        row.update(same_set=bool(np.array_equal(ref["active"], mine["active"])),
                   difference=float(np.abs(ref["p"] - mine["p"]).max() / ref["p"].max()))
    for name, p in (("fifth_round", ref["p"]),) + ((("tenth_a", mine["p"]),) if mine is not None else ()):
        u = lu.solve(right - r * (GA.T @ (gap0[rows] / w)) + GA.T @ p[rows])
        row[f"gap_{name}"] = float(np.abs((GA @ u + gap0[rows]) / w).max() / np.abs(u).max())
    say(**row)


def engine2(path, held_by_contact=0):
    """(b) galerkin.matched_contact3d itself at order 2 without a factor (before_factorization answering False) on 5g's
    plates, against the sixth round's nested answer (plates_*_second_<held>_1): sets, pressures, time."""
    from scipy.spatial import cKDTree
    from galerkin.contact3d import ContactPair3D, ElasticBody3D
    from galerkin.matched_contact3d import solve_matched_contact_3d
    from galerkin.mesh3d import Mesh3D
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    held_by_contact = int(held_by_contact)
    model, fixed, f, values = _plates(path, held_by_contact, 1)
    m2, fixed2, _, values2 = _plates(path, held_by_contact, 2)
    x = model.x
    lo, hi = x.min(axis=0), x.max(axis=0)
    top = np.array([i for i in model.free_faces if np.all(x[model.outer[i]][:, 2] > hi[2] - 1e-9)
                    and x[model.outer[i]][:, 0].mean() < lo[0] + 0.3 * (hi[0] - lo[0])]) if held_by_contact else np.zeros(0, int)
    number = np.zeros(len(x), int)
    slave = int(model.body[model.first[0, 0]])
    for b in (0, 1):
        nodes = np.flatnonzero(model.body == b)
        number[nodes] = np.arange(len(nodes))
    bodies = []
    for b in (0, 1):
        nodes = np.flatnonzero(model.body == b)
        tags = {"touch": number[model.first if b == slave else model.second[:, [0, 2, 1]]]}
        mine = top[model.body[model.outer[top][:, 0]] == b] if len(top) else top
        if len(mine):
            tags["load"] = number[model.outer[mine]]
        rest = np.setdiff1d(model.free_faces, mine)
        tags["rest"] = number[model.outer[rest[model.body[model.outer[rest][:, 0]] == b]]]
        mesh = QuadraticMesh3D(Mesh3D(x[nodes], number[model.cells[model.body[model.cells[:, 0]] == b]], tagged_faces=tags))
        # the supports of the order-2 model (edge nodes included), found by position
        near = cKDTree(np.asarray(mesh.nodes))
        hold = {}
        for dof, v in zip(fixed2, values2):
            n2 = dof // 3
            if m2.body[n2] != b:
                continue
            dist, k = near.query(m2.x[n2])
            assert dist < 1e-12
            hold[(int(k), int(dof % 3))] = float(v)
        bodies.append(ElasticBody3D(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=hold,
                                    traction={"load": (0.0, 0.0, -1e6)} if len(mine) else None))
    del model
    row = dict(question="engine2", part=Path(path).stem, held_by_contact=bool(held_by_contact))
    asked = []
    row["before_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)   # the peak before the solve
    begun = time.perf_counter()
    try:
        r = solve_matched_contact_3d(bodies, [ContactPair3D((slave, "touch"), (1 - slave, "touch"))],
                                     before_factorization=lambda n: asked.append(n) or False)
    except (ValueError, RuntimeError, MemoryError) as exc:
        say(**row, failed=f"{type(exc).__name__}: {exc}"[:300], s=round(time.perf_counter() - begun, 1))
        return
    row.update(s=round(time.perf_counter() - begun, 1), unknowns=asked[0] if asked else None, sets=r.iterations,
               factorized=r.factorized, inner_iterations=r.inner_iterations)
    c = r.contact[0]
    c2 = Contact(m2)
    ref = np.load(f"{path[:-4]}_second_{held_by_contact}_1.npz")
    d, k = cKDTree(c.coordinates).query(m2.x[c2.at])
    p = c.contact_pressure[k]
    row.update(matched=float(d.max()), pressed=int(c.pressing.sum()), same_set=bool(np.array_equal(c.pressing[k], ref["active"])),
               difference=float(np.abs(p - ref["p"]).max() / ref["p"].max()), complementarity=r.complementarity_residual)
    say(**row)


# ---- 5f: normals from the CAD mesh -----------------------------------------------------------------------------------

def _fit(kind, points, facets):
    """The surface of ``kind`` through ``points`` (mm), started from the facet normals ``facets``, by Gauss-Newton on the
    distances: a function of points giving the unit normal (the sign left to the caller) and the largest distance."""
    from scipy.optimize import least_squares
    c0 = points.mean(axis=0)
    if kind == "sphere":
        A = np.column_stack([2 * points, np.ones(len(points))])
        sol = np.linalg.lstsq(A, (points ** 2).sum(axis=1), rcond=None)[0]
        centre = sol[:3]
        res = least_squares(lambda q: np.linalg.norm(points - q[:3], axis=1) - q[3],
                            np.concatenate([centre, [np.sqrt(sol[3] + centre @ centre)]]), xtol=1e-15, ftol=1e-15, gtol=1e-15)
        centre = res.x[:3]
        return (lambda x: (x - centre) / np.linalg.norm(x - centre, axis=1, keepdims=True)), float(np.abs(res.fun).max())
    if kind == "cylinder":
        axis = np.linalg.svd(facets)[2][-1]                                           # facet normals are across the axis
        def distances(q):
            a = q[:3] / np.linalg.norm(q[:3])
            d = points - q[3:6]
            return np.linalg.norm(d - np.outer(d @ a, a), axis=1) - q[6]
        d = points - c0
        radius = np.linalg.norm(d - np.outer(d @ axis, axis), axis=1).mean()
        res = least_squares(distances, np.concatenate([axis, c0, [radius]]), xtol=1e-15, ftol=1e-15, gtol=1e-15)
        a, base = res.x[:3] / np.linalg.norm(res.x[:3]), res.x[3:6]

        def normal(x):
            d = x - base
            d = d - np.outer(d @ a, a)
            return d / np.linalg.norm(d, axis=1, keepdims=True)
        return normal, float(np.abs(res.fun).max())
    raise ValueError(kind)


def _cone(points, facets, centres):
    """A cone through ``points`` (mm): apex, axis and half angle from the facet planes (normal ``facets`` through
    ``centres``), refined by Gauss-Newton on the distances; (normal function, largest distance)."""
    from scipy.optimize import least_squares
    m = np.column_stack([facets, -np.ones(len(facets))])
    v = np.linalg.svd(m)[2][-1]
    axis = v[:3] / np.linalg.norm(v[:3])
    apex = np.linalg.lstsq(facets, np.einsum("ij,ij->i", facets, centres), rcond=None)[0]
    d = points - apex
    angle = np.arccos(np.clip(np.abs(d @ axis) / np.linalg.norm(d, axis=1), 0, 1)).mean()
    if np.mean(d @ axis) < 0:
        axis = -axis

    def distances(q):
        a = q[3:6] / np.linalg.norm(q[3:6])
        d = points - q[:3]
        along = d @ a
        across = np.linalg.norm(d - np.outer(along, a), axis=1)
        return across * np.cos(q[6]) - along * np.sin(q[6])                          # signed distance to the cone
    res = least_squares(distances, np.concatenate([apex, axis, [angle]]), xtol=1e-15, ftol=1e-15, gtol=1e-15)
    apex, a, half = res.x[:3], res.x[3:6] / np.linalg.norm(res.x[3:6]), res.x[6]

    def normal(x):
        d = x - apex
        along = d @ a
        radial = d - np.outer(along, a)
        radial /= np.linalg.norm(radial, axis=1, keepdims=True)
        n = radial * np.cos(half) - np.outer(np.ones(len(x)), a) * np.sin(half)
        return n / np.linalg.norm(n, axis=1, keepdims=True)
    return normal, float(np.abs(res.fun).max())


def _quadratic_normals(p6, bary):
    """Unit normals of the quadratic triangles through six points each (3 vertices, then the points of edges 01, 12,
    20) at barycentric points ``bary``: (q, t, 3)."""
    _, slope = shapes(bary, 2, TRI_EDGES)
    local = slope[:, :, 1:] - slope[:, :, :1]
    t = np.einsum("qna,eni->qeia", local, p6)
    n = np.cross(t[..., 0], t[..., 1])
    return n / np.linalg.norm(n, axis=-1, keepdims=True)


def normals():
    """5f: the normals a contact point can get from the CAD mesh and the worker's reply, against the exact ones."""
    root = Path(__file__).resolve().parents[1]
    sys.path[:0] = [str(root / "tests" / "simcase"), str(root / "tests" / "_support")]
    import cad_enclosure_docs as docs
    from cad_revolved_lines import frustum
    from simcase.studio import cad_mesh, cad_replay

    def step(side):
        import subprocess, os
        text, _ = frustum(side=side, ends=side)
        worker = os.environ["OPENPHYSICS_CAD_WORKER"]
        listed = json.loads(subprocess.run([worker, "--step-list"], input=json.dumps(dict(protocol=8, text=text)).encode(),
                                           capture_output=True, timeout=600, check=True).stdout)
        [solid] = listed["solids"]
        sha256, size = cad_replay.text_digest(text)
        return dict(format="openphysics-cad", version=16, name="part", unit="mm", next_id=3,
                    files=[dict(id="file1", name="part", sha256=sha256, bytes=size, text=text)], workplanes=[], materials=[],
                    bodies=[], interfaces=[], conditions=[], studies=[],
                    commands=[dict(op="import", id="import1", file="file1", body="body2", item=solid["item"], occurrence=solid["occurrence"])])

    def contact(d, pair):
        d = cad_replay.upgrade(d)["document"]
        d["interfaces"] = [{"bodies": list(pair), "state": "separated"}]
        return d
    # exact normals (outward of the first body of the pair, or of the solid), at points near the surface
    radial = lambda x: np.column_stack([x[:, 0], x[:, 1], np.zeros(len(x))]) / np.hypot(x[:, 0], x[:, 1])[:, None]   # noqa: E731
    slope = 2.0 / 10.0                                                                  # the frustum: r from 5 to 3 over 10 mm
    cone = lambda x: (radial(x) + [0, 0, slope]) / np.sqrt(1 + slope ** 2)             # noqa: E731
    cases = {"cylinder": (lambda: contact(docs.pipe_with_core(), ("body3", "body8")), "~body3|body8", radial),
             "sphere": (lambda: contact(docs.sphere_in_sphere(), ("body3", "body6")), "~body3|body6", lambda x: x / np.linalg.norm(x, axis=1, keepdims=True)),
             "cone": (lambda: step("analytic"), None, cone),
             "free-form": (lambda: step("spline"), None, cone)}
    bary, _ = triangle_rule(5)
    for name, (make, tag, exact) in cases.items():
        for h in (1.0, 0.5):
            start = time.perf_counter()
            d = make()
            prepared, refusal = cad_mesh.prepare(d, h, edge_points=True)
            if refusal:
                say(question="5f", case=name, h=h, refused=refusal)
                continue
            made = cad_mesh.build(prepared["solid"], d, prepared["settings"])
            curved = {c["tag"]: c for c in prepared["solid"]["plc"]["curved"]}
            face = tag if tag is not None else max((t for t, c in curved.items() if c["surface"] != "plane"), key=lambda t: curved[t]["triangles"])
            kind = curved[face]["surface"]
            x = np.asarray(made["nodes_m"]) * 1e3
            tri = np.asarray(made["faces"][face])
            ep = made["edge_points"]
            key = {tuple(e): k for k, e in enumerate(np.sort(np.asarray(ep["edges"]), axis=1).tolist())}
            pts = np.asarray(ep["points_m"]) * 1e3
            mids = np.full((len(tri), 3, 3), np.nan)
            for j, (a, b) in enumerate(((0, 1), (1, 2), (2, 0))):
                for i, t in enumerate(tri):
                    k = key.get(tuple(sorted((int(t[a]), int(t[b])))))
                    if k is not None:
                        mids[i, j] = pts[k]
            missing = int(np.isnan(mids).any(axis=2).sum())
            p = x[tri]
            facet = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
            facet /= np.linalg.norm(facet, axis=1, keepdims=True)
            q = np.einsum("qk,tki->qti", bary, p)                                       # quadrature points on the flat triangles
            ref = exact(q.reshape(-1, 3)).reshape(q.shape)
            sign = np.sign(np.einsum("qti,ti->qt", ref, facet))
            ref = ref * sign[..., None]
            angle = lambda n: float(np.arctan2(np.linalg.norm(np.cross(n, ref), axis=-1), np.abs(np.einsum("qti,qti->qt", n, ref))).max())   # noqa: E731
            row = dict(question="5f", case=name, h=h, face=face, surface=kind, triangles=len(tri), edge_points_missing=missing,
                       facet=angle(np.broadcast_to(facet, q.shape)))
            if not missing:
                row["quadratic"] = angle(_quadratic_normals(np.concatenate([p, mids], axis=1), bary))
            cloud = np.concatenate([x[np.unique(tri)], mids[~np.isnan(mids).any(axis=2)]])
            try:
                if kind in ("cylinder", "sphere"):
                    normal, far = _fit(kind, cloud, facet)
                elif kind == "cone":
                    normal, far = _cone(cloud, facet, p.mean(axis=1))
                else:
                    normal = None
                if normal is not None:
                    row.update(fitted=angle(normal(q.reshape(-1, 3)).reshape(q.shape)), fit_distance_mm=far)
            except Exception as exc:                                                    # noqa: BLE001 - a study reports it
                row["fit_failed"] = f"{type(exc).__name__}: {exc}"[:200]
            say(**row, s=round(time.perf_counter() - start, 1))


def _ones(matrix):
    matrix = matrix.tocsr()
    return sp.csr_matrix((np.ones(matrix.nnz), matrix.indices, matrix.indptr), shape=matrix.shape)


# ---- rigid motions ---------------------------------------------------------------------------------------------------

def rigid(model, contact, fixed):
    """What supports and contact leave free: a dict of the singular values of the held and the free motions (relative to
    the largest), the free motions as (body, turn (3,), shift at the body's middle (3,)) and the basis.

    Each body's six motions are scaled to one unit at its size; the supports take some away on that body, then the
    weighted mean gaps of every contact vertex join the bodies, both ways (a pressed contact)."""
    bodies = np.unique(model.body)
    basis, owners = [], []
    for b in bodies:
        nodes = np.flatnonzero(model.body == b)
        x = model.x[nodes]
        middle, size = x.mean(axis=0), np.linalg.norm(np.ptp(x, axis=0)) / 2
        R = np.zeros((model.size, 6))
        for k in range(3):
            R[3 * nodes + k, k] = 1.0
            turn = np.cross(np.eye(3)[k], (x - middle) / size)
            for i in range(3):
                R[3 * nodes + i, 3 + k] = turn[:, i]
        held = np.intersect1d(fixed, (3 * nodes[:, None] + np.arange(3)).ravel())
        if len(held):
            s, V = _values(R[held] / np.sqrt(len(held)))
            R = R @ V[s <= 1e-9 * max(s[0], 1e-300)].T
        basis.append(R)
        owners += [(int(b), middle, size)] * R.shape[1]
    R = np.column_stack(basis)
    if not R.shape[1]:
        return dict(held=[], free=[], motions=[], basis=R)
    C = sp.diags(1 / contact.weight) @ contact.G @ R / np.sqrt(len(contact.weight))
    s, V = _values(C)
    return dict(values=s / max(s[0], 1e-300), V=V, basis=R)


def _values(A):
    """Every singular value (zeros for missing rows) and right vector of a matrix of few columns."""
    if A.shape[0] > A.shape[1]:
        A = np.linalg.qr(A, mode="r")
    _, s, V = np.linalg.svd(A, full_matrices=True)
    return np.concatenate([s, np.zeros(A.shape[1] - len(s))]), V


def motion(model, field):
    """(body, turn about its middle per unit, shift of its middle) of each body of a rigid field, the largest first."""
    out = []
    for b in np.unique(model.body):
        nodes = np.flatnonzero(model.body == b)
        x, v = model.x[nodes], field.reshape(-1, 3)[nodes]
        middle = x.mean(axis=0)
        A = np.zeros((3 * len(nodes), 6))
        for k in range(3):
            A[k::3, k] = 1
            A[:, 3 + k] = np.cross(np.eye(3)[k], x - middle).ravel()
        q = np.linalg.lstsq(A, v.ravel(), rcond=None)[0]
        out.append((int(b), q[3:] * np.linalg.norm(np.ptp(x, axis=0)) / 2, q[:3]))
    return sorted(out, key=lambda r: -np.linalg.norm(np.concatenate(r[1:])))


def presses(contact, basis, f):
    """Whether pressures p >= 0 exist that balance the load ``f`` on the rigid motions in ``basis``: a linear programme."""
    from scipy.optimize import linprog
    A, b = (basis.T @ contact.G.T), -(basis.T @ f)
    size = max(np.abs(b).max(), 1e-300)
    scale = np.abs(A).max()
    done = linprog(np.ones(A.shape[1]), A_eq=np.asarray(A) / scale, b_eq=b / size, bounds=(0, None), method="highs")
    return bool(done.status == 0)


# ---- the questions ---------------------------------------------------------------------------------------------------

def dofs(nodes, *components):
    return (3 * np.asarray(nodes)[:, None] + np.asarray(components)).ravel()


def check():
    """The study's own stiffness against the engine's, both orders."""
    from galerkin._solid_operators3d import SolidOperators
    from galerkin.mesh3d import Mesh3D
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    nodes, tets = box((1.0, 0.7, 0.5), (3, 3, 3))
    for order in (1, 2):
        mesh = Mesh3D(nodes, tets) if order == 1 else QuadraticMesh3D.from_mesh(Mesh3D(nodes, tets))
        model = Model(nodes, tets, np.zeros(len(tets), int), order)
        K = SolidOperators(mesh, E, NU, 1.0).stiffness
        match = np.array([np.argmin(np.linalg.norm(model.x - x, axis=1)) for x in np.asarray(mesh.nodes)])
        mine = model.stiffness()[dofs(match, 0, 1, 2)][:, dofs(match, 0, 1, 2)]
        say(question="check", order=order, unknowns=model.size, largest_difference=abs(mine - K).max() / abs(K).max())


def exact():
    """A smooth field that leaves no shear on z = 0 and presses it: (u, gradient, stress, body force, pressure)."""
    import sympy as sy
    x, y, z = sy.symbols("x y z")
    u = [sy.Rational(1, 10) * sy.sin(x) * sy.cos(y) * sy.cos(sy.pi * z), sy.Rational(1, 10) * sy.cos(x) * sy.sin(y) * sy.cos(sy.pi * z),
         -sy.sin(z) * (1 + sy.cos(sy.pi * x) * sy.cos(sy.pi * y) / 2)]
    grad = sy.Matrix(3, 3, lambda i, j: sy.diff(u[i], (x, y, z)[j])) * sy.Float("1e-3")
    lam, mu = LAME
    strain = (grad + grad.T) / 2
    stress = lam * strain.trace() * sy.eye(3) + 2 * mu * strain
    force = [-sum(sy.diff(stress[i, j], (x, y, z)[j]) for j in range(3)) for i in range(3)]

    def of(parts):
        fs = [sy.lambdify((x, y, z), e, "numpy") for e in parts]
        return lambda P: np.stack([np.broadcast_to(np.asarray(g(P[..., 0], P[..., 1], P[..., 2]), float), P.shape[:-1]) for g in fs], axis=-1)
    return of([e * sy.Float("1e-3") for e in u]), of(list(grad)), of(list(stress)), of(force), of([-stress[2, 2]])


def q2():
    for order in (1, 2):                                                              # 2a
        for pressure in ("vertex", "nodes") + (("quadratic",) if order == 2 else ()):
            model = Model(*stacked(4, 4, 4), order)
            contact = Contact(model, pressure=pressure)
            x = model.x
            top, bottom = np.flatnonzero(x[:, 2] > 0.5 - 1e-9), np.flatnonzero(x[:, 2] < -0.5 + 1e-9)
            fixed = np.unique(np.concatenate([dofs(top, 2), dofs(bottom, 2), dofs(np.flatnonzero(x[:, 0] < 1e-9), 0),
                                              dofs(np.flatnonzero(x[:, 1] < 1e-9), 1)]))
            values = np.where(np.isin(fixed, dofs(top, 2)), -1e-3, 0.0)
            want = E * 1e-3
            try:
                u, p, active, turns = Whole(model, model.stiffness(), contact, fixed).solve(np.zeros(model.size), values, fixed)
            except Cycle as exc:
                say(question="2a", order=order, pressure=pressure, failed=str(exc))
                continue
            error = None if pressure == "nodes" else np.abs(p / want - 1).max()
            say(question="2a", order=order, pressure=pressure, iterations=turns, pressed=int(active.sum()), vertices=len(p), worst=error,
                lowest=float(p.min() / np.abs(p).max()),
                displacement=np.abs(u.reshape(-1, 3)[:, 2] + 1e-3 * (x[:, 2] + 0.5)).max() / 1e-3)
    u_, grad_, stress_, force_, pressure_ = exact()
    for order, ladder in ((1, (4, 8, 16, 24)), (2, (2, 4, 8, 12))):                   # 2b, 2c, 2d
        for pressure in ("vertex",) + (("quadratic",) if order == 2 else ()):
            last = None
            for n in ladder:
                model = Model(*stacked(n, n, n), order)
                contact = Contact(model, pressure=pressure)
                x = model.x
                ends = np.flatnonzero(np.abs(np.abs(x[:, 2]) - 0.5) < 1e-9)
                fixed = np.sort(dofs(ends, 0, 1, 2))
                side = np.array([i for i in model.free_faces if np.ptp(x[model.outer[i]][:, 2]) > 1e-9])
                traction = lambda P, N: np.einsum("qeij,qej->qei", stress_(P).reshape(*P.shape, 3), N)      # noqa: E731
                f = model.load(force_, side, traction)
                start = time.perf_counter()
                system = Whole(model, model.stiffness(), contact, fixed)
                try:
                    u, p, active, turns = system.solve(f, u_(x).ravel()[fixed], fixed)
                except Cycle as exc:
                    say(question="2b", order=order, pressure=pressure, cells=n, failed=str(exc))
                    last = None
                    continue
                bary, w = tetrahedron_rule(4)
                value, gradient, vol = model._maps(bary, model.cells)
                U = u.reshape(-1, 3)[model.cells]
                at = np.einsum("qn,eni->qei", value, x[model.cells])
                e0 = np.einsum("qn,eni->qei", value, U) - u_(at)
                e1 = np.einsum("qenj,eni->qeij", gradient, U) - grad_(at).reshape(*at.shape, 3)
                ew = w[:, None] * np.abs(vol)
                eps = (e1 + np.swapaxes(e1, 2, 3)) / 2
                energy = np.einsum("qe,qe->", ew, LAME[0] * np.trace(eps, axis1=2, axis2=3) ** 2 + 2 * LAME[1] * np.sum(eps ** 2, axis=(2, 3)))
                ph = np.einsum("qa,ea->qe", contact.hat, p[contact.row])
                pe = pressure_(contact.points)[..., 0]
                errors = np.array([np.sqrt(np.einsum("qe,qei->", ew, e0 ** 2)), np.sqrt(energy),
                                   np.sqrt(np.sum(contact.area * (ph - pe) ** 2) / np.sum(contact.area * pe ** 2))])
                e = p - pressure_(x[contact.at])[:, 0]
                links = sp.coo_matrix((np.ones(6 * len(contact.row)), (contact.row[:, [0, 1, 2, 1, 2, 0]].ravel(),
                                                                      contact.row[:, [1, 2, 0, 0, 1, 2]].ravel())), shape=(len(p),) * 2).tocsr()
                links.data[:] = 1
                mean = (links @ e) / np.asarray(links.sum(axis=1)).ravel()
                inside = np.all((x[contact.at][:, :2] > 1e-9) & (x[contact.at][:, :2] < 1 - 1e-9), axis=1)
                row = dict(question="2b", order=order, pressure=pressure, cells=n, unknowns=model.size, iterations=turns,
                           all_pressed=bool(active.all()), errors=[float(v) for v in errors], worst_vertex=np.abs(e).max() / pe.max(),
                           worst_inside=np.abs(e[inside]).max() / pe.max(), jump=np.abs(e - mean)[inside].max() / pe.max(), s=round(time.perf_counter() - start, 1))
                if last is not None:
                    row["orders"] = [float(v) for v in np.log(last[1] / errors) / np.log(n / last[0])]
                last = (n, errors)
                say(**row)


def turned(nodes, tets, regions, turn):
    if not turn:
        return nodes, tets, regions
    from scipy.spatial.transform import Rotation
    return nodes @ Rotation.from_rotvec([0.7, -1.1, 0.4]).as_matrix().T, tets, regions


def round_part(n, nz, radius=1.0, outside=2.0, length=0.5, uneven=0.0):
    """A core of ``radius`` in a ring to ``outside``, 8 n edges round the circle between them: rings of points
    triangulated in the plane, then extruded in ``nz`` layers of prisms cut in three.
    uneven: the spacing round the circles varies by about this share."""
    from scipy.spatial import Delaunay
    edges = 8 * n
    h = 2 * np.pi * radius / edges
    inner = max(1, round(radius / h))
    radii = [radius * k / inner for k in range(1, inner + 1)]
    outer = max(1, round(np.log(outside / radius) / np.log(1 + 2 * np.pi / edges)))
    radii += [radius * (outside / radius) ** (k / outer) for k in range(1, outer + 1)]
    plane = [np.zeros((1, 2))]
    for k, r in enumerate(radii):
        count = edges if r >= radius * (1 - 1e-12) else max(6, round(2 * np.pi * r / h))
        angle = 2 * np.pi * (np.arange(count) + (0.5 * ((len(radii) - 1 - k) % 2) if k else 0.0)) / count
        angle = angle + uneven / (3 * n) * (np.sin(3 * n * angle + 1.0) + np.sin(5 * angle)) / 2
        plane.append(r * np.column_stack([np.cos(angle), np.sin(angle)]))
    plane = np.vstack(plane)
    tri = Delaunay(plane).simplices
    p = plane[tri]
    flat = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / np.max(np.linalg.norm(p - np.roll(p, 1, axis=1), axis=2), axis=1) ** 2
    tri = np.sort(tri[flat > 1e-6], axis=1)                                          # sorted: neighbours cut a prism's side alike
    size = len(plane)
    nodes = np.vstack([np.column_stack([plane, np.full(size, length * k / nz)]) for k in range(nz + 1)])
    tets = np.vstack([np.column_stack(c) for k in range(nz) for A, B in [(tri + k * size, tri + (k + 1) * size)]
                      for c in ((A[:, 0], A[:, 1], A[:, 2], B[:, 2]), (A[:, 0], A[:, 1], B[:, 1], B[:, 2]), (A[:, 0], B[:, 0], B[:, 1], B[:, 2]))])
    far = np.linalg.norm(nodes[:, :2], axis=1)[tets].max(axis=1)
    return nodes, tets, (far > radius * (1 + 1e-9)).astype(int)


def quality(model):
    """The smallest normalized shape of the straight tetrahedra, 1 for a regular one: 6 sqrt(2) volume / (rms edge)^3."""
    p = model.x[model.cells[:, :4]]
    volume = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / 6
    edge = np.sqrt(np.mean(np.sum((p[:, TET_EDGES[:, 0]] - p[:, TET_EDGES[:, 1]]) ** 2, axis=2), axis=1))
    return float((6 * np.sqrt(2) * volume / edge ** 3).min())


def circle(radii):
    """Middle nodes of edges whose two ends lie on a cylinder of these radii go onto it."""
    def bend(middle, ends):
        r = np.linalg.norm(ends[:, :, :2], axis=2)
        out = middle.copy()
        for radius in radii:
            on = np.all(np.abs(r - radius) < 1e-9, axis=1)
            out[on, :2] *= radius / np.linalg.norm(middle[on, :2], axis=1, keepdims=True)
        return out
    return bend


def radial(points, normals):
    out = points * np.array([1.0, 1.0, 0.0])
    out /= np.linalg.norm(out, axis=-1, keepdims=True)
    return out * np.sign(np.sum(out * normals, axis=-1, keepdims=True))


def q3():
    def blocks(solid, n=3):
        """A 3 x 3 x 3 grid of unit blocks: ``solid(i, j, k)`` the region of each, None for no material."""
        nodes, tets = box((3.0, 3.0, 3.0), (3 * n,) * 3)
        cell = np.floor(nodes[tets].mean(axis=1) + 1e-9).astype(int)
        region = np.array([-1 if (r := solid(*c)) is None else r for c in cell])
        keep = region >= 0
        used, number = np.unique(tets[keep], return_inverse=True)
        return nodes[used], number.reshape(-1, 4), region[keep]
    middle = lambda i, j, k: (i, j, k) == (1, 1, 1)                                    # noqa: E731
    floor = lambda k: 1 if k == 0 else None                                          # noqa: E731
    cases = {
        "block on a flat face": (blocks(lambda i, j, k: 0 if middle(i, j, k) else floor(k)), 3),
        "block in a slot": (blocks(lambda i, j, k: 0 if middle(i, j, k) else 1 if k == 0 or (k == 1 and i != 1) else None), 1),
        "block in a corner": (blocks(lambda i, j, k: 0 if middle(i, j, k) else 1 if k == 0 or (k == 1 and (i == 0 or j == 0)) else None), 0),
        "block in a pocket": (blocks(lambda i, j, k: 0 if middle(i, j, k) else 1 if k <= 1 else None), 0),
        "two blocks stacked loose": (blocks(lambda i, j, k: 0 if middle(i, j, k) else 2 if (i, j, k) == (1, 1, 2) else floor(k)), 6),
    }
    for name, (mesh, want) in cases.items():                                          # 3a
        for turn in (False, True):
            for order in (1, 2):
                model = Model(*turned(*mesh, turn), order)
                fixed = dofs(np.flatnonzero(model.body == 1), 0, 1, 2)
                found = rigid(model, Contact(model), fixed)
                s = found["values"]
                free = [motion(model, found["basis"] @ v)[0] for v in found["V"][len(s) - want:]] if want else []
                say(question="3a", case=name, turned=turn, order=order, want=want, held=float(s[len(s) - want - 1]),
                    loose=float(s[len(s) - want]) if want else None,
                    motions=[dict(body=b, turn=np.round(t, 6), shift=np.round(m, 6)) for b, t, m in free] if not turn else None)
    for normal in ("facet", "mean", "true"):                                          # 4b
        for order, curved in ((1, False), (2, False), (2, True)):
            for n, uneven in ((2, 0.0), (4, 0.0), (2, 0.3), (4, 0.3), (8, 0.3)):
                model = Model(*round_part(n, 2, uneven=uneven), order, circle((1.0,)) if curved else None)
                fixed = dofs(np.flatnonzero(model.body == 1), 0, 1, 2)
                s = rigid(model, Contact(model, radial if normal == "true" else normal), fixed)["values"]
                say(question="4b", normal=normal, order=order, curved=curved, edges=8 * n, uneven=uneven, smallest=[float(v) for v in s[-3:]])
    for order in (1, 2):                                                              # 3b
        for loose in (0, 1):
            for ground in (0.0, 1e-6):
                model = Model(*stacked(4, 4, 4), order)
                x = model.x
                plane = np.flatnonzero(np.abs(x[:, 2]) > 0.5 - 1e-9)
                held = plane[model.body[plane] != loose]
                faces = np.array([i for i in model.free_faces if model.body[model.outer[i][0]] == loose
                                  and np.all(np.abs(x[model.outer[i]][:, 2]) > 0.5 - 1e-9)])
                fixed = np.unique(np.concatenate([dofs(held, 2), dofs(np.flatnonzero(x[:, 0] < 1e-9), 0), dofs(np.flatnonzero(x[:, 1] < 1e-9), 1)]))
                f = model.load(None, faces, lambda P, N: -1e6 * N)
                contact = Contact(model)
                row = dict(question="3b", order=order, body_without_support=loose, ground=ground)
                try:
                    u, p, active, turns = Whole(model, model.stiffness(), contact, fixed, ground).solve(f, np.zeros(len(fixed)), fixed)
                    say(**row, iterations=turns, worst=np.abs(p / 1e6 - 1).max())
                except (ValueError, Cycle) as exc:
                    say(**row, failed=f"{type(exc).__name__}: {exc}")
    for order in (1, 2):                                                              # 3c, 3d
        model = Model(*stacked(8, 8, 8), order)
        x = model.x
        up, down = model.body == 0, model.body == 1
        low = up & (np.abs(x[:, 2]) < 1e-9)                                             # no hold against a tilt: turned about z = 0
        fixed = np.unique(np.concatenate([dofs(np.flatnonzero(down & (x[:, 2] < -0.5 + 1e-9)), 0, 1, 2),
                                          dofs(np.flatnonzero(low & (x[:, 0] < 1e-9)), 0), dofs(np.flatnonzero(low & (x[:, 1] < 1e-9)), 1)]))
        contact = Contact(model)
        found = rigid(model, contact, fixed)
        top = np.array([i for i in model.free_faces if np.all(x[model.outer[i]][:, 2] > 0.5 - 1e-9)])
        for at in (0.5, 0.7, 0.9, 1.1):                                                  # the force's place along x
            f = model.load(None, top, lambda P, N: -1e6 * N * (1 + 12 * (at - 0.5) * (P[..., :1] - 0.5)))
            row = dict(order=order, at=at, motions=found["basis"].shape[1])
            say(question="3c", **row, holds=presses(contact, found["basis"], f), pulled=presses(contact, found["basis"], -f))
            first = None
            for ground in (0.0, 1e-6, 1e-4) if at < 1 else ():
                try:
                    log = []
                    system = Whole(model, model.stiffness(), contact, fixed, ground)
                    u, p, active, turns = system.solve(f, np.zeros(len(fixed)), fixed, log=log)
                    first = first or (p, active)
                    if not ground:
                        one = Once(model, model.stiffness(), contact, fixed)
                        v, q, same, steps = one.solve(f, np.zeros(len(fixed)), fixed)
                        say(question="3f", **row, iterations=steps, solves=one.solves, same_set=bool(np.array_equal(same, active)),
                            difference=np.abs(p - q).max() / p.max(), displacement=np.abs(u - v).max() / np.abs(u).max(),
                            **after(model, contact, fixed, v, q, f))
                    moment = np.sum(contact.weight * p * 0) + np.sum((contact.G.T @ p).reshape(-1, 3)[up][:, 2] * x[up][:, 0]) / 1e6
                    say(question="3d", ground=ground, **row, iterations=turns, changes=log, pressed=int(active.sum()), vertices=len(p),
                        force=abs(np.sum(contact.weight * p) / 1e6 - 1), moment=abs(moment - at), same_set=bool(np.array_equal(active, first[1])),
                        difference=np.abs(p - first[0]).max() / p.max())
                except (ValueError, Cycle) as exc:
                    say(question="3d", ground=ground, **row, changes=log, failed=f"{type(exc).__name__}: {exc}")
    corner = cases["block in a corner"][0]
    for order in (1, 2):                                                              # 3e
        for apart in (True, False):
            model = Model(*corner, order)
            fixed = dofs(np.flatnonzero(model.body == 1), 0, 1, 2)
            faces = np.array([i for i in model.free_faces if model.body[model.outer[i][0]] == 0])
            f = model.load(None, faces, lambda P, N: -1e6 * N)
            try:
                u, p, active, turns = Whole(model, model.stiffness(), Contact(model, apart=apart), fixed).solve(f, np.zeros(len(fixed)), fixed)
                say(question="3e", order=order, apart=apart, iterations=turns, worst=np.abs(p / 1e6 - 1).max())
            except (ValueError, Cycle) as exc:
                say(question="3e", order=order, apart=apart, failed=f"{type(exc).__name__}: {exc}")


def q4():
    Ec, Er, P, a, b = 2e10, 2e11, 1e6, 1.0, 2.0
    k = (1 + NU) * a / (b ** 2 - a ** 2) / Er
    # core u = -q a (1 + nu)(1 - 2 nu) / Ec; ring u = k ((q a^2 - P b^2)(1 - 2 nu) + (q - P) b^2)
    q = k * P * b ** 2 * (2 - 2 * NU) / (k * (a ** 2 * (1 - 2 * NU) + b ** 2) + a * (1 + NU) * (1 - 2 * NU) / Ec)
    for order, curved in ((1, False), (2, False), (2, True)):
        for normal in ("facet", "mean", "true"):
            for n in (1, 2, 4, 8, 16) if order == 1 else (1, 2, 4, 8):
                model = Model(*round_part(n, 1, a, b, 0.25), order, circle((a, b)) if curved else None, young=(Ec, Er))
                x = model.x
                contact = Contact(model, radial if normal == "true" else normal)
                r = np.linalg.norm(x[:, :2], axis=1)
                rim = r > b - 1e-9
                core = np.flatnonzero((model.body == 0) & (r > 1e-9) & (np.abs(x[:, 1]) < 1e-9) & (x[:, 0] > 0))
                fixed = np.unique(np.concatenate([np.arange(2, model.size, 3), dofs(np.flatnonzero(rim & (np.abs(x[:, 0]) < 1e-9)), 0),
                                                  dofs(np.flatnonzero(rim & (np.abs(x[:, 1]) < 1e-9)), 1), dofs(core[:1], 1)]))   # no turning
                faces = np.array([i for i in model.free_faces if np.all(np.linalg.norm(x[model.outer[i]][:, :2], axis=1) > b - 1e-9)
                                  and np.ptp(x[model.outer[i]][:, 2]) > 1e-9])
                f = model.load(None, faces, lambda Y, N: -P * N)
                left = rigid(model, contact, fixed)
                assert not left["basis"].shape[1] or left["values"][-1] > 1e-6, "the supports leave a rigid motion"
                row = dict(question="4a", order=order, curved=curved, normal=normal, edges=8 * n, unknowns=model.size, quality=quality(model))
                try:
                    u, p, active, turns = Whole(model, model.stiffness(), contact, fixed).solve(f, np.zeros(len(fixed)), fixed)
                    say(**row, iterations=turns, all_pressed=bool(active.all()), closed=q, worst=np.abs(p / q - 1).max(),
                        mean=float(np.sum(contact.weight * p) / np.sum(contact.weight) / q - 1), rms=float(np.sqrt(np.sum(contact.weight * (p / q - 1) ** 2) / np.sum(contact.weight))))
                except (ValueError, Cycle) as exc:
                    say(**row, failed=f"{type(exc).__name__}: {exc}")


def q5():
    for order, ladder in ((1, (16, 32, 64, 96)), (2, (16, 32, 48))):
        for nx in ladder:
            nz = 3 * nx // 16
            nodes, tets = box((4.0, 0.25, 1.5), (nx, max(1, nx // 16), nz), (-2, 0, -1))
            regions = (nodes[tets][:, :, 2].mean(axis=1) < 0).astype(int)
            model = Model(nodes, tets, regions, order)
            x = model.x
            fixed = np.unique(np.concatenate([dofs(np.flatnonzero(x[:, 2] < -1 + 1e-9), 0, 1, 2), dofs(np.flatnonzero(np.abs(x[:, 0]) < 1e-9), 0),
                                              dofs(np.flatnonzero((x[:, 1] < 1e-9) | (x[:, 1] > 0.25 - 1e-9)), 1)]))
            faces = np.array([i for i in model.free_faces if np.all(x[model.outer[i]][:, 2] > 0.5 - 1e-9) and np.all(np.abs(x[model.outer[i]][:, 0]) < 0.25 + 1e-9)])
            f = model.load(None, faces, lambda P, N: -1e6 * N)
            contact, K, sets = Contact(model), model.stiffness(), []
            for start, ground, times in (("all", 0.0, 1), ("all", 1e-6, 1), ("none", 1e-6, 1), ("all", 0.0, 10)):
                log, begun = [], time.perf_counter()
                row = dict(question="5", order=order, cells=nx, unknowns=model.size, vertices=contact.G.shape[0], start=start, ground=ground, load=times)
                try:
                    system = Whole(model, K, contact, fixed, ground)
                    u, p, active, turns = system.solve(times * f, np.zeros(len(fixed)), fixed, start, log=log)
                except (ValueError, Cycle) as exc:
                    say(**row, failed=f"{type(exc).__name__}: {exc}", changes=log)
                    continue
                sets.append((active, p / times))
                if start == "all" and not ground and times == 1:
                    one, log_, begun_ = Once(model, K, contact, fixed), [], time.perf_counter()
                    try:
                        v, q, same, steps = one.solve(f, np.zeros(len(fixed)), fixed, log=log_)
                        say(question="5d", order=order, cells=nx, iterations=steps, changes=log_, solves=one.solves, same_set=bool(np.array_equal(same, active)),
                            difference=np.abs(p - q).max() / p.max(), s=round(time.perf_counter() - begun_, 1))
                    except (ValueError, Cycle) as exc:
                        say(question="5d", order=order, cells=nx, changes=log_, failed=f"{type(exc).__name__}: {exc}")
                across = np.abs(x[contact.at][active][:, 0]).max()
                say(**row, iterations=turns, changes=log, pressed=int(active.sum()), half_width=across,
                    same_set=bool(np.array_equal(active, sets[0][0])), pressure_difference=np.abs(sets[0][1] - p / times).max() / p.max() * times,
                    balance=abs(np.sum(p * contact.weight) / abs(times * f.reshape(-1, 3)[:, 2].sum()) - 1), s=round(time.perf_counter() - begun, 1))


def after(model, contact, fixed, u, p, f, touch=1e-9):
    """The test after a solve: the rigid motions of every body together that move no supported component, no pressing
    vertex along its normal and close no vertex that still touches (gap within ``touch`` of the largest displacement),
    as (free dimension, one way, the load does work along a free motion, smallest touching and largest open gap shares)."""
    from scipy.optimize import linprog
    found = rigid(model, contact, fixed)
    R = found["basis"]
    if not R.shape[1]:
        return dict(free=0, one_way=False, lifts=False)
    rows = sp.diags(1 / contact.weight) @ contact.G
    g = rows @ u
    scale = np.abs(u).max()
    press = p > 0
    touching = ~press & (np.abs(g) <= touch * scale)
    C = np.asarray((rows @ R))
    N = R.shape[1]
    Z = np.eye(N)
    if press.any():
        s, V = _values(C[press])
        Z = V[s <= 1e-9 * max(s[0], 1e-300)].T
    out = dict(pressing=int(press.sum()), touching=int(touching.sum()), open=int((~press & ~touching).sum()),
               touching_gap=float(np.abs(g[touching]).max() / scale) if touching.any() else None,
               open_gap=float(np.abs(g[~press & ~touching]).min() / scale) if (~press & ~touching).any() else None)
    if not Z.shape[1]:
        return dict(out, free=0, one_way=False, lifts=False)
    A = C[touching] @ Z
    both = Z.shape[1]
    if len(A):
        s, V = _values(A)
        both = int(np.sum(s <= 1e-9 * max(s[0], 1e-300)))
    # a one-way motion: A z >= 0 with some component > 0, the box keeping it bounded
    one_way = False
    if len(A):
        done = linprog(-A.sum(axis=0), A_ub=np.vstack([-A, A]), b_ub=np.concatenate([np.zeros(len(A)), np.ones(len(A))]),
                       bounds=(-1e3, 1e3), method="highs")
        one_way = bool(done.status == 0 and -done.fun > 1e-9)
    work = (R @ Z).T @ f
    lifts = False
    if both or one_way:
        cone = np.vstack([-A]) if len(A) else np.zeros((0, Z.shape[1]))
        done = linprog(-work, A_ub=cone if len(cone) else None, b_ub=np.zeros(len(cone)) if len(cone) else None,
                       bounds=(-1, 1), method="highs")
        lifts = bool(done.status == 0 and -done.fun > 1e-9 * np.abs(f).max() * np.abs(R).max())
    return dict(out, free=both + int(one_way and not both), one_way=one_way and not both, lifts=lifts)


def held():
    """3g and 3h, added after the coordinator's points: the holding check over every body at once, and the test after
    the solve with touching vertices."""
    def column(count, base):
        """``count`` blocks of 1 x 1 x 1 stacked along z, 4 cells a side; with ``base`` the lowest is held whole."""
        nodes, tets = box((1.0, 1.0, float(count)), (4, 4, 4 * count))
        level = np.floor(nodes[tets][:, :, 2].mean(axis=1)).astype(int)
        return nodes, tets, count - 1 - level                                             # the top block is body 0
    for count, base in ((2, False), (3, False), (3, True), (4, True)):
        for order in (1, 2):
            model = Model(*column(count, base), order)
            x = model.x
            bottom = model.body == count - 1
            sides = np.concatenate([dofs(np.flatnonzero(~(bottom & base) & (x[:, 0] < 1e-9)), 0), dofs(np.flatnonzero(~(bottom & base) & (x[:, 1] < 1e-9)), 1)])
            fixed = np.unique(np.concatenate([sides, dofs(np.flatnonzero(bottom), 0, 1, 2) if base else []]).astype(int))
            contact = Contact(model)
            found = rigid(model, contact, fixed)
            s = found["values"]
            free = int(np.sum(s <= 1e-9 * s[0])) if len(s) else 0
            moves = [motion(model, found["basis"] @ v) for v in found["V"][len(s) - free:]] if free else []
            row = dict(question="3g", blocks=count, base=base, order=order, free=free, largest_free=float(s[len(s) - free]) if free else None,
                       smallest_held=float(s[len(s) - free - 1]), moves=[[(b, np.round(m, 6).tolist()) for b, t, m in mv if np.linalg.norm(m) + np.linalg.norm(t) > 1e-9] for mv in moves])
            if base:
                top = np.array([i for i in model.free_faces if np.all(x[model.outer[i]][:, 2] > count - 1e-9)])
                f = model.load(None, top, lambda P, N: -1e6 * N)
                one = Once(model, model.stiffness(), contact, fixed)
                u, p, active, turns = one.solve(f, np.zeros(len(fixed)), fixed)
                force = [float(np.sum((contact.G.T @ (p * (np.abs(x[contact.at][:, 2] - k) < 1e-9))).reshape(-1, 3)[model.body == count - 1 - k][:, 2]) / 1e6) for k in range(1, count)]
                row.update(iterations=turns, forces=force)
            say(**row)
    def walls(which, order, poisson, push):
        nodes, tets = box((3.0, 1.0, 2.0), (12, 4, 8))
        c = nodes[tets].mean(axis=1)
        region = np.where(c[:, 2] < 1, 1, np.where((c[:, 0] > 1) & (c[:, 0] < 2), 0, np.where((c[:, 0] < 1) & (0 in which) | (c[:, 0] > 2) & (1 in which), 1, -1)))
        keep = region >= 0
        used, number = np.unique(tets[keep], return_inverse=True)
        model = Model(nodes[used], number.reshape(-1, 4), region[keep], order, poisson=poisson)
        x = model.x
        block = model.body == 0
        fixed = np.unique(np.concatenate([dofs(np.flatnonzero(model.body == 1), 0, 1, 2),
                                          dofs(np.flatnonzero(block & ((x[:, 1] < 1e-9) | (x[:, 1] > 1 - 1e-9))), 1)]))
        top = np.array([i for i in model.free_faces if model.body[model.outer[i][0]] == 0 and np.all(x[model.outer[i]][:, 2] > 2 - 1e-9)])
        f = model.load(None, top, lambda P, N: -1e6 * N) + model.load(lambda P: np.tile([push, 0.0, 0.0], (len(P), 1))) * np.repeat(block, 3)
        return model, fixed, f
    for which, push in (((0, 1), 0.0), ((0,), 0.0), ((0,), 1e6), ((0,), -1e6)):
        for order in (1, 2):
            for poisson in (0.0, 0.3):
                model, fixed, f = walls(which, order, poisson, push)
                contact = Contact(model)
                found = rigid(model, contact, fixed)
                row = dict(question="3h", walls=len(which), push=push, order=order, poisson=poisson, before=int(np.sum(found["values"] <= 1e-9 * found["values"][0])),
                           balanced=presses(contact, found["basis"], f))
                for floor in (0.0, 1e-9):
                    log = []
                    try:
                        one = Once(model, model.stiffness(), contact, fixed)
                        u, p, active, turns = one.solve(f, np.zeros(len(fixed)), fixed, log=log, floor=floor)
                        x = model.x[contact.at]
                        wall = (np.abs(x[:, 0] - 1) < 1e-9) | (np.abs(x[:, 0] - 2) < 1e-9)
                        wall &= x[:, 2] > 1 + 1e-9
                        side = (contact.G.T @ p).reshape(-1, 3)[model.body == 0][:, 0].sum()   # only the walls take x: no friction
                        say(**row, floor=floor, iterations=turns, changes=log, wall_pressure=float(np.abs(p[wall]).max() / p.max()),
                            wall_force=float(-side / f.reshape(-1, 3)[model.body == 0][:, 0].sum()) if push else float(side / p.max()),
                            **after(model, contact, fixed, u, p, f))
                    except (ValueError, Cycle) as exc:
                        say(**row, floor=floor, changes=log, failed=f"{type(exc).__name__}: {exc}")
                    try:
                        Whole(model, model.stiffness(), contact, fixed).solve(f, np.zeros(len(fixed)), fixed)
                        say(**row, route="whole", solved=True)
                    except (ValueError, Cycle) as exc:
                        say(**row, route="whole", failed=f"{type(exc).__name__}: {exc}"[:120])


def pin():
    """5e: a pin pushed sideways in a hole of its own radius, held by the hole alone in the plane (its turning and its
    length held by single nodes): about half of the round face must open."""
    for order, curved, sizes in ((1, False, (4, 8, 16)), (2, False, (2, 4, 8)), (2, True, (2, 4, 8))):
        for normal in ("facet", "true"):
            for n in sizes:
                model = Model(*round_part(n, 1, 1.0, 3.0, 2 * np.pi / (8 * n), uneven=0.3), order, circle((1.0, 3.0)) if curved else None)
                x, contact = model.x, None
                contact = Contact(model, radial if normal == "true" else normal)
                r = np.linalg.norm(x[:, :2], axis=1)
                centre = np.flatnonzero((model.body == 0) & (r < 1e-9))
                off = np.flatnonzero((model.body == 0) & (r > 0.05) & (r < 0.95))
                off = off[np.argmin(np.abs(x[off][:, 1]))]
                fixed = np.unique(np.concatenate([np.arange(2, model.size, 3), dofs(np.flatnonzero(r > 3 - 1e-9), 0, 1), dofs(centre[:1], 1), [3 * off + 1]]))
                f = np.zeros((len(x), 3))
                full = model.load(lambda P: np.where(np.linalg.norm(P[:, :2], axis=1, keepdims=True) < 1, [[1e6, 0.0, 0.0]], 0.0))
                f = full * np.repeat(model.body == 0, 3)
                row = dict(question="5e", order=order, curved=curved, normal=normal, edges=8 * n, unknowns=model.size, vertices=contact.G.shape[0])
                K = model.stiffness()
                for route in (Whole, Once):
                    log = []
                    try:
                        u, p, active, turns = route(model, K, contact, fixed).solve(f, np.zeros(len(fixed)), fixed, log=log)
                        push = (contact.G.T @ p).reshape(-1, 3)[model.body == 0].sum(axis=0)
                        angle = np.degrees(np.abs(np.arctan2(x[contact.at][:, 1], x[contact.at][:, 0])))
                        say(**row, route=route.__name__, iterations=turns, changes=log, pressed=int(active.sum()), last_angle=angle[active].max(),
                            **(after(model, contact, fixed, u, p, f) if route is Once else {}),
                            push=-push[0] / f[::3].sum() if f[::3].sum() else None, highest=p.max() / (f[::3].sum() / (2 * np.ptp(x[:, 2]))))
                    except (ValueError, Cycle) as exc:
                        say(**row, route=route.__name__, changes=log, failed=f"{type(exc).__name__}: {exc}")


#: two plates of 40 x 40 mm, one on the other: thickness of each and mesh size in mm
PLATES = {"1k": (10.0, 1.35), "3k": (5.0, 0.78), "10k": (2.2, 0.43)}


def mesh(out):
    """The plates meshed by the CAD route's worker and mesher, saved as ``out``/plates_<name>.npz (nodes in m)."""
    root = Path(__file__).resolve().parents[1]
    sys.path[:0] = [str(root / "tests" / "simcase"), str(root / "tests" / "_support")]
    import cad_enclosure_docs as docs
    from simcase.studio import cad_mesh, cad_replay
    for name, (t, h) in PLATES.items():
        start = time.perf_counter()
        doc = cad_replay.upgrade(docs.doc([docs.rect("s1", "XY", 0, 0, 40, 40, "A"), docs.ext("e2", "s1", "body3", "new", t),
                                           docs.rect("s4", "wp10", 0, 0, 40, 40, "B"), docs.ext("e5", "s4", "body6", "new", t)], [docs.wp(10, t)]))["document"]
        prepared, refusal = cad_mesh.prepare(doc, h)
        if refusal:
            say(question="mesh", name=name, refused=refusal)
            continue
        made = cad_mesh.build(prepared["solid"], doc, prepared["settings"])
        np.savez(Path(out) / f"plates_{name}.npz", nodes=made["nodes_m"], tets=made["tetrahedra"], regions=made["regions"])
        say(question="mesh", name=name, tetrahedra=len(made["tetrahedra"]), s=round(time.perf_counter() - start, 1))


def q1(path, route, order=1):
    """One solve in this process: the lower plate's bottom held, the upper one's top moved down by a tilted plane, so that
    a part of the faces presses and the rest opens. route: "whole", "once" or "contact3d"."""
    data = np.load(path)
    model = Model(data["nodes"], data["tets"], data["regions"], order)
    x = model.x
    top, bottom = x[:, 2] > x[:, 2].max() - 1e-9, x[:, 2] < x[:, 2].min() + 1e-9
    fixed = dofs(np.flatnonzero(top | bottom), 0, 1, 2)
    move = np.zeros((len(x), 3))
    move[top, 2] = -1e-6 * (x[top, 0] / x[:, 0].max() - 0.4)
    values = move.ravel()[fixed]
    row = dict(question="1", part=Path(path).stem, route=route, order=order, unknowns=model.size - len(fixed))
    held = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    start = time.perf_counter()
    try:
        if route == "contact3d":
            from galerkin.contact3d import ContactPair3D, ElasticBody3D, solve_frictionless_contact_3d
            from galerkin.mesh3d import Mesh3D
            bodies, number = [], np.zeros(len(x), int)
            for b in (0, 1):
                nodes = np.flatnonzero(model.body == b)
                number[nodes] = np.arange(len(nodes))
                tri = number[model.first if model.body[model.first[0, 0]] == b else model.second[:, [0, 2, 1]]]
                hold = {(int(number[n]), c): float(move[n, c]) for n in nodes[(top | bottom)[nodes]] for c in range(3)}
                rest = model.outer[model.free_faces]
                tags = {"touch": tri, "rest": number[rest[model.body[rest[:, 0]] == b]]}
                bodies.append(ElasticBody3D(Mesh3D(x[nodes], number[model.cells[model.body[model.cells[:, 0]] == b]], tagged_faces=tags),
                                            youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=hold))
            r = solve_frictionless_contact_3d(bodies, [ContactPair3D((0, "touch"), (1, "touch"))])
            surface = r.contact[0]
            where = np.flatnonzero(model.body == 0)[surface.nodes]
            order_ = np.argsort(where)
            p, active, turns = surface.contact_pressure[order_], np.isin(surface.nodes, surface.active)[order_], r.iterations
            extra = {}
        else:
            contact = Contact(model)
            K = model.stiffness()
            row["vertices"] = contact.G.shape[0]
            system = (Whole if route == "whole" else Once)(model, K, contact, fixed)
            log = []
            u, p, active, turns = system.solve(np.zeros(model.size), values, fixed, log=log)
            residual = (K @ u - contact.G.T @ p)[np.setdiff1d(np.arange(model.size), fixed)]
            extra = dict(changes=log, factor_s=round(system.factor_s, 1), factors=system.factors, solves=getattr(system, "solves", None),
                         ordering_s=round(getattr(system, "order_s", 0.0), 1), residual=np.abs(residual).max() / np.abs(contact.G.T @ p).max())
        np.savez(f"{path[:-4]}_{route}_{order}.npz", p=p, active=active)
        say(**row, touching=len(p), iterations=turns, pressed=int(active.sum()), s=round(time.perf_counter() - start, 1), before_mb=round(held), **extra)
    except (ValueError, Cycle, MemoryError) as exc:
        say(**row, failed=f"{type(exc).__name__}: {exc}"[:300], s=round(time.perf_counter() - start, 1))


if __name__ == "__main__":
    import os                                                                         # STUDY_PACKAGES: another checkout's packages
    sys.path[:0] = [str(p) for p in sorted((Path(os.environ.get("STUDY_PACKAGES", Path(__file__).resolve().parents[1] / "packages"))).glob("*/src"))]
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("question", choices=["check", "mesh", "pin", "held", "q1", "q2", "q3", "q4", "q5", "iterate", "liftoff", "normals", "bounded", "pressure", "second", "saddle", "engine2", "saddle1", "check10", "reference11"])
    parser.add_argument("more", nargs="*", help="mesh OUT; q1 PLATES.npz whole|once|contact3d [1|2]")
    given = parser.parse_args()
    more = given.more[:2] + [int(v) for v in given.more[2:]]
    globals()[given.question](*more)
