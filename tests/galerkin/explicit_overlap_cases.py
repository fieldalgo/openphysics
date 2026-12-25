"""Cases of the undeclared overlap warning (registration UW, 2026-12-24, version 2 and its review).

Bodies thrown at each other with no contact declared between the faces that meet move rigidly (no load, no force,
F = I): x = X + v t exactly. The expected first warning is found here by brute force at the run's own step times:
every exterior node of every body, its depth below each other body's surface and its limit, with no skip and no
search boxes, and with point-in-element and point-to-triangle written out apart from the engine's."""

from __future__ import annotations

import warnings

import numpy as np

from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import Mesh3D, box_mesh
from explicit_pair_contact_cases import join

E, NU, RHO = 1e6, 0.3, 1000.0
DEPTH = 0.25


# -- the brute force -----------------------------------------------------------------------------------------------

def bodies(mesh):
    """The connected part of each node, by repeated relabelling over the elements."""
    label = np.arange(mesh.num_nodes)
    tets = np.asarray(mesh.tets)
    while True:
        low = label[tets].min(axis=1)
        new = label.copy()
        np.minimum.at(new, tets.ravel(), np.repeat(low, 4))
        new = new[new]
        if np.array_equal(new, label):
            break
        label = new
    _, label = np.unique(label, return_inverse=True)
    return label


def exterior(tets):
    """The faces of one element only, with the element's fourth vertex."""
    faces, opposite = {}, {}
    for t in np.asarray(tets):
        for i in range(4):
            f = tuple(np.delete(t, i))
            key = tuple(sorted(f))
            if key in faces:
                del faces[key]
            else:
                faces[key] = f
                opposite[key] = t[i]
    keys = list(faces)
    return np.array([faces[k] for k in keys]), np.array([opposite[k] for k in keys])


def point_triangle_distance(p, a, b, c):
    """Distance from p (3,) to each triangle (F, 3): the plane where the projection falls inside, else the nearest
    of the three sides."""
    n = np.cross(b - a, c - a)
    n /= np.linalg.norm(n, axis=1)[:, None]
    h = np.einsum("ij,ij->i", p - a, n)
    q = p - h[:, None]*n
    inside = np.ones(len(a), dtype=bool)
    for u, w in ((a, b), (b, c), (c, a)):
        inside &= np.einsum("ij,ij->i", np.cross(w - u, q - u), n) >= 0
    best = np.where(inside, np.abs(h), np.inf)
    for u, w in ((a, b), (b, c), (c, a)):
        s = np.clip(np.einsum("ij,ij->i", p - u, w - u)/np.einsum("ij,ij->i", w - u, w - u), 0.0, 1.0)
        best = np.minimum(best, np.linalg.norm(p - (u + s[:, None]*(w - u)), axis=1))
    return best


class Brute:
    """The overlaps of a mesh's bodies at any positions, by brute force."""

    def __init__(self, mesh, rigid=None):
        self.mesh = mesh
        self.label = bodies(mesh)
        tets = np.asarray(mesh.tets)
        owner = self.label[tets[:, 0]]
        self.parts = []
        for b in range(self.label.max() + 1):
            t = tets[owner == b]
            if rigid is not None and not np.all(rigid[t]):
                t = t[:0]
            f, o = exterior(t) if len(t) else (np.zeros((0, 3), int), np.zeros(0, int))
            self.parts.append((t, f, o, np.unique(f)))

    def name(self, b):
        """The engine's name of body b when it carries face tags (every case here does)."""
        tags = sorted(k for k, f in self.mesh.tagged_faces.items() if len(f) and np.all(self.label[np.ravel(f)] == b))
        return "the body with face tag" + ("s " if len(tags) > 1 else " ") + ", ".join(repr(k) for k in tags)

    def overlaps(self, x, skip=None):
        """{(node, body): (depth, limit)} for every exterior node inside another body's elements."""
        out = {}
        for b, (t, f, o, _) in enumerate(self.parts):
            if not len(t):
                continue
            corners = x[t]
            m = np.stack([corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0],
                          corners[:, 3] - corners[:, 0]], axis=2)
            minv = np.linalg.inv(m)
            a, bb, c, d = x[f[:, 0]], x[f[:, 1]], x[f[:, 2]], x[o]
            edges = np.min([np.linalg.norm(bb - a, axis=1), np.linalg.norm(c - bb, axis=1),
                            np.linalg.norm(a - c, axis=1)], axis=0)
            n = np.cross(bb - a, c - a)
            height = np.abs(np.einsum("ij,ij->i", d - a, n))/np.linalg.norm(n, axis=1)
            reference = np.minimum(edges, height)
            lo, hi = x[t].reshape(-1, 3).min(axis=0), x[t].reshape(-1, 3).max(axis=0)
            for a_ in range(len(self.parts)):
                if a_ == b:
                    continue
                cand = self.parts[a_][3]
                cand = cand[np.all((x[cand] >= lo - 1e-12) & (x[cand] <= hi + 1e-12), axis=1)]
                inside = []
                for chunk in np.array_split(cand, max(1, len(cand)*len(t)//200000)):
                    lam = np.einsum("tij,ptj->pti", minv, x[chunk][:, None, :] - corners[None, :, 0])
                    bary = np.concatenate([1 - lam.sum(axis=2, keepdims=True), lam], axis=2)
                    inside.extend(chunk[np.any(np.all(bary > -1e-9, axis=2), axis=1)])
                for k in inside:
                    if skip is not None and (int(k), b) in skip:
                        continue
                    dist = point_triangle_distance(x[k], a, bb, c)
                    near = np.flatnonzero(dist <= dist.min()*(1 + 1e-12))
                    out[(int(k), b)] = (float(dist.min()), DEPTH*float(np.min(reference[near])))
        return out

    def first(self, positions, times):
        """The first step time at which a node is deeper than its limit beyond its starting depth (kept while it stays
        inside): (time, node,
        bodies (of the node, entered), depth, limit), or None; and the starting overlaps above their limit."""
        start = self.overlaps(positions(times[0]))
        d0 = {key: d for key, (d, _) in start.items()}
        above = {key: v for key, v in start.items() if v[0] > v[1]}
        last, found = None, None
        for t in times[1:]:
            x = positions(t)
            if last is None or not np.array_equal(x, last):
                found, last = self.overlaps(x), x
            # a starting depth holds only while the node stays inside (from the review)
            d0 = {key: d for key, d in d0.items() if key in found}
            hits = [(d - lim, key, d, lim) for key, (d, lim) in found.items() if d - d0.get(key, 0.0) > lim]
            if hits:
                _, (k, b), d, lim = max(hits)
                return (float(t), k, (self.name(int(self.label[k])), self.name(b)), d, lim), above
        return None, above


# -- running -------------------------------------------------------------------------------------------------------

def kept(times):
    """The step times a run kept: a rollback starts again from a checked state, so a step time not above the one
    before drops every earlier step at or after it."""
    out = []
    for t in times:
        while out and out[-1] >= t:
            out.pop()
        out.append(t)
    return out


def run(mesh, v0, time, contact=None, **extra):
    """The run, its kept step times, and its UndeclaredContactWarnings (start notes and passings apart)."""
    steps = []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        error = None
        try:
            ed._solve(mesh, youngs_modulus=extra.pop("e", E), poisson_ratio=NU, mass_density=RHO, time=time,
                      initial_velocity=v0, contact=contact, _hook=lambda t, u, v: steps.append(float(t)), **extra)
        except ed.ExplicitDynamicsError as exc:
            error = exc
    found = [w.message for w in caught if isinstance(w.message, ed.UndeclaredContactWarning)]
    return dict(steps=np.array(kept(steps)), start=[w for w in found if w.start],
                passing=[w for w in found if not w.start], error=error, all_steps=len(steps))


def judge(mesh, v0, time, contact=None, rigid=None, **extra):
    """The run against the brute force: (the run's dict, the expected first passing, the expected start overlaps).
    The bodies move rigidly at v0; rigid (a node mask) limits the brute force to the bodies that do (the others are
    left out, as nodes that never overlap)."""
    out = run(mesh, v0, time, contact=contact, **extra)
    x0 = mesh.nodes
    times = np.r_[time[0], out["steps"]]
    brute = Brute(mesh, rigid)
    expected, above = brute.first(lambda t: x0 + v0*(t - time[0]), times)
    return out, expected, above


def agrees(out, expected, names=None):
    """Whether the run's first passing is the brute force's: the same step, bodies, depth and limit (1e-9; among
    nodes of equal depth the node named may differ)."""
    if expected is None:
        return not out["passing"]
    if not out["passing"]:
        return False
    w = min(out["passing"], key=lambda m: m.time)
    t, _, names, d, lim = expected
    return (w.time == t and w.bodies == names and abs(w.depth - d) <= 1e-9*d and abs(w.limit - lim) <= 1e-9*lim)


# -- UW1: a block thrown at a face nobody tagged ---------------------------------------------------------------------

def thrown_block(n, kind):
    """UW1: a 10 mm cube in n^3 cells at 1 m/s toward the x = 30 mm side face of a 30 mm block in 6^3 cells, 0.11 mm
    away, entering at least 5 mm from that face's edges. kind "head-on" or "oblique" (30 degrees from the normal,
    sliding in +y) with no contact, or "declared elsewhere" (head-on, a pair between the two top faces)."""
    cube = box_mesh(0.01, 0.01, 0.01, n, n, n)
    block = box_mesh(0.03, 0.03, 0.03, 6, 6, 6)
    mesh, offs = join((block, (0, 0, 0), "k"), (cube, (0.03011, 0.0075, 0.01), "c"))
    v0 = np.zeros((mesh.num_nodes, 3))
    angle = np.radians(30.0) if kind == "oblique" else 0.0
    v0[offs[1]:] = [-np.cos(angle), np.sin(angle), 0.0]
    contact = {("k_z1", "c_z1"): ed.SurfacePair3D()} if kind == "declared elsewhere" else None
    return mesh, v0, np.linspace(0.0, 2e-3, 11), contact


def closed_form_first(n):
    """UW1(a) at n = 2, by hand: both bodies' cells are 5 mm, so every face's reference is the same and the first
    node to count does so at t* = (gap + L)/v, L = DEPTH times that reference."""
    cube = box_mesh(0.01, 0.01, 0.01, n, n, n)
    f, o = exterior(cube.tets)
    x = cube.nodes
    a, b, c, d = x[f[:, 0]], x[f[:, 1]], x[f[:, 2]], x[o]
    nrm = np.cross(b - a, c - a)
    height = np.abs(np.einsum("ij,ij->i", d - a, nrm))/np.linalg.norm(nrm, axis=1)
    edges = np.min([np.linalg.norm(b - a, axis=1), np.linalg.norm(c - b, axis=1), np.linalg.norm(a - c, axis=1)],
                   axis=0)
    return (0.00011 + DEPTH*float(np.min(np.minimum(edges, height))))/1.0


# -- UW2: thin and fast bodies --------------------------------------------------------------------------------------

def plate(shift):
    """A plate 20 x 20 x 1 mm in one element through its thickness, 4 mm cells in plane."""
    return box_mesh(0.02, 0.02, 0.001, 5, 5, 1), shift


def thin_through_block(moving):
    """UW2(a) moving "plate": a plate 1 mm thick at 30 m/s down through a block 30 x 30 x 20 mm in 5 mm cells,
    starting 0.11 mm above it; outputs 2 ms apart, so it passes fully through between two outputs. (b) "block": the
    block thrown up through the plate at the same speed."""
    p, shift = plate((0.005, 0.005, 0.02011))
    block = box_mesh(0.03, 0.03, 0.02, 6, 6, 4)
    mesh, offs = join((block, (0, 0, 0), "k"), (p, shift, "p"))
    v0 = np.zeros((mesh.num_nodes, 3))
    if moving == "plate":
        v0[offs[1]:, 2] = -30.0
    else:
        v0[:offs[1], 2] = 30.0
    return mesh, v0, np.array([0.0, 2e-3]), None


#: UW2(c): the fixed step and speed at which a plate moves twice its thickness per step
FAST = dict(dt=1e-6, speed=2000.0, thickness=0.001)


def plates_faster_than_a_step(gap):
    """UW2(c): two plates of UW2(a), parallel, the upper offset by half a cell in plane, thrown face-on down through
    the lower at v dt = 2T (a fixed step of 1 us at 2000 m/s), gap between them. Returns the case and the step."""
    lower, _ = plate((0.0, 0.0, 0.0))
    upper, _ = plate((0.0, 0.0, 0.0))
    t = FAST["thickness"]
    mesh, offs = join((lower, (0, 0, 0), "l"), (upper, (0.002, 0.002, t + gap), "u"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[offs[1]:, 2] = -FAST["speed"]
    return mesh, v0, np.array([0.0, 4*FAST["dt"]]), None


# -- UW3: silent at a curved fit -------------------------------------------------------------------------------------

def _tube(ro, wall, nr, nt, length=0.02, nz=4):
    from explicit_self_contact_cases import tube_mesh
    return tube_mesh(ro=ro, wall=wall, length=length, nr=nr, nt=nt, nz=nz)


R = 0.01


def sagitta(nt, r=R):
    return r*(1 - np.cos(np.pi/nt))


def cylinders(kind, declared):
    """UW3: a tube of outer radius R (wall 5 mm in 2 cells, 16 facets round) in a tube of inner radius R (wall 5 mm,
    24 facets); kind "touching" (both on R) or "press-fit" (the inner's radius larger by half the smaller sagitta).
    "flat": two blocks touching on a face, 3 x 3 cells on 4 x 4. declared: a pair on the interface. At rest."""
    if kind == "flat":
        lower = box_mesh(0.012, 0.012, 0.006, 3, 3, 2)
        upper = box_mesh(0.012, 0.012, 0.006, 4, 4, 2)
        mesh, _ = join((lower, (0, 0, 0), "a"), (upper, (0, 0, 0.006), "b"))
        pair = ("a_z1", "b_z0")
    else:
        delta = 0.5*min(sagitta(16), sagitta(24)) if kind == "press-fit" else 0.0
        inner = _tube(R + delta, 0.005, 2, 16)
        outer = _tube(R + 0.005, 0.005, 2, 24)
        mesh, _ = join((inner, (0, 0, 0), "i"), (outer, (0, 0, 0), "o"))
        pair = ("i_outer_ends", "o_inner")
    v0 = np.zeros((mesh.num_nodes, 3))
    contact = {pair: ed.SurfacePair3D()} if declared else None
    return mesh, v0, np.linspace(0.0, 2e-3, 21), contact


def liner(way, push):
    """UW3, from the review: a sleeve 0.5 mm thick in one element on a shaft of radius R (wall 5 mm, 2 cells). way
    "coarse sleeve": 16 facets on the sleeve, 48 on the shaft (the shaft's nodes lie up to the sleeve's sagitta,
    0.19 mm, inside the thin sleeve, above its limit); "coarse shaft": 48 on the sleeve, 16 on the shaft. push: the
    sleeve moved sideways by this much over the run (rigidly, 2 ms)."""
    coarse, fine = 16, 48
    sleeve = _tube(R + 0.0005, 0.0005, 1, coarse if way == "coarse sleeve" else fine)
    shaft = _tube(R, 0.005, 2, fine if way == "coarse sleeve" else coarse)
    mesh, offs = join((shaft, (0, 0, 0), "s"), (sleeve, (0, 0, 0), "l"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[offs[1]:, 0] = push/2e-3
    return mesh, v0, np.linspace(0.0, 2e-3, 11), None


# -- UW9: a run that ends early ---------------------------------------------------------------------------------------

def ends_early():
    """UW9: the head-on block of UW1 at n = 2, and beside them a third cube, 5 mm in 2^3 cells, whose x = 0 face is
    held while the rest is thrown at it at 30 m/s: it inverts and ends the run. The rigid two are judged by the
    brute force over the steps kept."""
    mesh, v0, time, _ = thrown_block(2, "head-on")
    crush = box_mesh(0.005, 0.005, 0.005, 2, 2, 2)
    base = mesh.num_nodes
    whole, offs = join((mesh, (0, 0, 0), "m"), (crush, (0.0, 0.05, 0.0), "x"))
    v = np.zeros((whole.num_nodes, 3))
    v[:base] = v0
    held = base + np.flatnonzero(np.isclose(crush.nodes[:, 0], 0.0))
    v[base:, 0] = -30.0
    v[held] = 0.0
    rigid = np.zeros(whole.num_nodes, dtype=bool)
    rigid[:base] = True
    pd = {(int(k), j): 0.0 for k in held for j in range(3)}
    return whole, v, np.linspace(0.0, 2e-3, 11), rigid, pd


# -- the skip and a pair that lets go ---------------------------------------------------------------------------------

def released_past_the_rim(pressure=3e3, penalty=0.01, along=0.5):
    """From the review: a 10 mm cube in 2^3 cells pushed down by a pressure on its top into a block 30 x 30 x 10 mm in
    6 x 6 x 2 cells (held at its bottom), through a soft pair (contact_penalty_factor penalty) on the block's top
    faces left of x = 15 mm only, while sliding in +x at along: its nodes sink past their limit while paired, then pass
    the tag's edge, lose their face and stay inside."""
    cube = box_mesh(0.01, 0.01, 0.01, 2, 2, 2)
    block = box_mesh(0.03, 0.03, 0.01, 6, 6, 2)
    mesh, offs = join((block, (0, 0, 0), "k"), (cube, (0.003, 0.01, 0.01001), "c"))
    top = mesh.tagged_faces["k_z1"]
    left = mesh.nodes[top].mean(axis=1)[:, 0] < 0.015
    tags = {k: f for k, f in mesh.tagged_faces.items() if k != "k_z1"}
    tags.update(rim=top[left], beyond=top[~left])
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=tags)
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[offs[1]:, 0] = along
    held = np.unique(mesh.tagged_faces["k_z0"])
    extra = dict(contact_penalty_factor=penalty, traction={"c_z1": (0.0, 0.0, -pressure)},
                 prescribed_displacement={(int(k), j): 0.0 for k in held for j in range(3)})
    return mesh, v0, np.linspace(0.0, 0.012, 25), {("rim", "c_z0"): ed.SurfacePair3D()}, extra


def let_go_in_place():
    """The skip at a status change, held still: a 10 mm cube in 2^3 cells sunk 2 mm into the top of a 30 mm block in
    6^3 cells. Its bottom nodes are first in formed pairs (left out), then let go at the same positions. Returns the
    nodes counted at the two calls of the check."""
    from galerkin import _pair_contact as pcm
    cube = box_mesh(0.01, 0.01, 0.01, 2, 2, 2)
    block = box_mesh(0.03, 0.03, 0.03, 6, 6, 6)
    mesh, offs = join((block, (0, 0, 0), "k"), (cube, (0.01, 0.01, 0.028), "c"))
    label = bodies(mesh)
    check = pcm.UndeclaredOverlap(mesh, label)
    x = mesh.nodes.copy()
    bottom = offs[1] + np.flatnonzero(np.isclose(cube.nodes[:, 2], 0.0))
    formed = np.sort(label[0]*mesh.num_nodes + bottom)
    check.begin(x - [0.0, 0.0, 0.0021], formed)          # the start: apart
    held = check.step(x, formed)
    let_go = check.step(x, np.zeros(0, dtype=np.int64))
    return held, let_go


# -- UW4: a body folding onto itself, no self-contact ---------------------------------------------------------------

def u_fold():
    """UW4: SC1's U (5 mm cells) with no contact at all, its arms closing at 3 m/s each until they have passed 2.5
    mm into each other: one body, which the check does not test against itself."""
    from explicit_self_contact_cases import U, TOL, u_full
    nodes, tets = u_full(U["h"])
    mesh = Mesh3D(nodes, tets)
    x = mesh.nodes
    v0 = np.zeros_like(x)
    v0[(x[:, 0] <= 0.01 + TOL) & (x[:, 2] > 0.01 + TOL), 0] = U["speed"]
    v0[(x[:, 0] >= 0.02 - TOL) & (x[:, 2] > 0.01 + TOL), 0] = -U["speed"]
    return mesh, v0, np.linspace(0.0, 2.5*0.005/U["speed"], 11), None


def leaves_and_comes_back():
    """From the review: a starting depth is an allowance only while the node stays inside. A 10 mm cube in 2^3 cells
    whose bottom nodes start 0.9 of their limit deep in the top of a 30 mm block in 6^3 cells; then lifted clear;
    then sunk again to 1.2 limits, below the old allowance (1.9) but above the limit. Returns the counts of the
    three calls and the limit."""
    from galerkin import _pair_contact as pcm
    cube = box_mesh(0.01, 0.01, 0.01, 2, 2, 2)
    block = box_mesh(0.03, 0.03, 0.03, 6, 6, 6)
    mesh, offs = join((block, (0, 0, 0), "k"), (cube, (0.01, 0.01, 0.03), "c"))
    label = bodies(mesh)
    x = mesh.nodes.copy()
    found = Brute(mesh).overlaps(x - [0.0, 0.0, 1e-4])
    limit = min(lim for (k, b), (d, lim) in found.items() if k >= offs[1])
    check = pcm.UndeclaredOverlap(mesh, label)
    cube_nodes = np.arange(offs[1], mesh.num_nodes)

    def at(depth):
        y = x.copy()
        y[cube_nodes, 2] -= depth
        return y
    check.begin(at(0.9*limit), None)
    counts = [len(check.step(at(0.9*limit), None)), len(check.step(at(-1e-3), None)),
              len(check.step(at(1.2*limit), None))]
    return counts, limit


# -- the skip against a check at every step, by direct calls (from the review) -----------------------------------

def skip_against_full(mesh, positions, formed=None):
    """The first hit of UndeclaredOverlap with the skip and with a check at every step, over the positions (a list
    of (N, 3)) and the formed keys per position (or None): [(step, node, body, depth, limit) or None] * 2."""
    from galerkin import _pair_contact as pcm
    label = bodies(mesh)
    out = []
    saved = pcm.OVERLAP_SKIP
    try:
        for skip in (True, False):
            pcm.OVERLAP_SKIP = skip
            check = pcm.UndeclaredOverlap(mesh, label)
            check.begin(positions[0], None if formed is None else formed[0])
            first = None
            for i, x in enumerate(positions[1:], start=1):
                hits = check.step(x, None if formed is None else formed[i])
                if hits:
                    k, b, d, lim = max(hits, key=lambda h: h[2] - h[3])
                    first = (i, k, b, d, lim)
                    break
            out.append(first)
    finally:
        pcm.OVERLAP_SKIP = saved
    return out


def graded(n, small=0.05, large=0.5):
    """Node lines of n cells growing geometrically from small to large."""
    sizes = small*(large/small)**(np.arange(n)/(n - 1))
    return np.r_[0.0, np.cumsum(sizes)]


def into_a_graded_block(seed, steps=80):
    """From the review: a cube 0.3 in 3^3 cells thrown into a block of 8^3 cells graded from 0.05 to 0.5 (made-up
    units), at a seeded place and direction, rigidly; the positions of every step."""
    rng = np.random.default_rng(seed)
    unit = box_mesh(1.0, 1.0, 1.0, 8, 8, 8)
    line = graded(8)
    nodes = np.stack([np.interp(unit.nodes[:, j], np.linspace(0, 1, 9), line) for j in range(3)], axis=1)
    block = Mesh3D(nodes, unit.tets)
    cube = box_mesh(0.3, 0.3, 0.3, 3, 3, 3)
    size = line[-1]
    start = np.array([rng.uniform(0.0, size - 0.3), rng.uniform(0.0, size - 0.3), size + 0.01])
    mesh, offs = join((block, (0, 0, 0), "k"), (cube, start, "c"))
    v = np.array([rng.uniform(-0.3, 0.3), rng.uniform(-0.3, 0.3), -1.0])
    v *= 0.004/np.linalg.norm(v)
    move = np.zeros((mesh.num_nodes, 3))
    move[offs[1]:] = v
    return mesh, [mesh.nodes + i*move for i in range(steps)]


def let_go_outside(depth=0.009):
    """From the review: a cube 0.08 in one cell over a cube 1.0 in 10^3 cells, both moving, placed within one cell of
    the lower so that no node of the lower lies under it. Held by pairs with its bottom nodes depth deep at the first
    check, it is drawn apart until they are 0.0002 outside, let go there, and pushed back in. Returns the mesh, the
    positions and the formed keys per position."""
    lower = box_mesh(1.0, 1.0, 1.0, 10, 10, 10)
    upper = box_mesh(0.08, 0.08, 0.08, 1, 1, 1)
    mesh, offs = join((lower, (0, 0, 0), "l"), (upper, (0.41, 0.41, 1.0), "u"))
    label = bodies(mesh)
    bottom = offs[1] + np.flatnonzero(np.isclose(upper.nodes[:, 2], 0.0))
    held = np.sort(label[0]*mesh.num_nodes + bottom)
    none = np.zeros(0, dtype=np.int64)

    def at(gap):
        """Bottom nodes at gap above the lower cube's top (negative: inside), each body moving half of it."""
        x = mesh.nodes.copy()
        x[offs[1]:, 2] += 0.5*gap
        x[:offs[1], 2] -= 0.5*gap
        return x
    path = [-depth] + list(np.linspace(-depth, 0.0002, 6)[1:]) + list(np.linspace(0.0002, -0.2, 200)[1:])
    formed = [held if g < 0.0002 and i < 6 else none for i, g in enumerate(path)]
    return mesh, [at(g) for g in path], formed
