"""The cases of the crossing-warning registration XW (2026-12-24, version 2 and its review): X plates (XW1), a bar
through a block (XW2) and the review's correct runs that must stay silent (XW3(c)). Each returns whether an
EdgeCrossingWarning was raised, with the first output it names."""

from __future__ import annotations

import re
import warnings

import numpy as np

from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import Mesh3D, box_mesh
from explicit_pair_contact_cases import join
from explicit_self_contact_cases import skin_mesh


def depth_below(points, x, tri):
    """The largest, over points (P, 3), of the distance to the nearest of the triangles tri (F, 3) at x."""
    from galerkin._pair_contact import closest_points
    a, b, c = x[tri[:, 0]], x[tri[:, 1]], x[tri[:, 2]]
    best = 0.0
    for p in points:
        q = np.broadcast_to(p, a.shape)
        w, _ = closest_points(q, a, b, c)
        xc = w[:, :1]*a + w[:, 1:2]*b + w[:, 2:]*c
        best = max(best, float(np.min(np.linalg.norm(q - xc, axis=1))))
    return best


E, NU, RHO = 1e6, 0.3, 1000.0


def _run(mesh, contact, v0, time, held=(), keep=False, **extra):
    """The run and whether it warned, with the first output named by the warning (None if silent)."""
    pd = {(int(k), j): 0.0 for k in held for j in range(3)}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            result = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=extra.pop("e", E), poisson_ratio=NU,
                                                   mass_density=RHO, time=time, initial_velocity=v0, contact=contact,
                                                   prescribed_displacement=pd or None, safety_factor=0.5, **extra)
            stopped = None
        except ed.ExplicitDynamicsError as exc:
            result, stopped = None, str(exc)
    first = None
    for w in caught:
        if isinstance(w.message, ed.EdgeCrossingWarning):
            m = re.search(r"t = ([0-9.e+-]+) s", str(w.message))
            first = float(m.group(1)) if m else 0.0
            break
    out = dict(warned=first is not None, first=first, stopped=stopped)
    if keep:
        out["result"] = result
    return out


def _as(mode, mesh, tags):
    """The mesh and contact for mode "pair" (tags (a faces, b faces)), "self" (one tag over the skin) or "none" (no
    contact: the bodies pass through each other)."""
    if mode == "none":
        return mesh, None
    if mode == "self":
        return skin_mesh(mesh.nodes, mesh.tets), {("skin", "skin"): ed.SurfacePair3D()}
    a, b = tags
    m = Mesh3D(mesh.nodes, mesh.tets, tagged_faces={"a": a, "b": b})
    return m, {("a", "b"): ed.SurfacePair3D()}


def _skins(mesh, offsets):
    """The exterior faces of each part of a joined mesh (parts start at offsets)."""
    from explicit_self_contact_cases import exterior
    ext = exterior(mesh.nodes, mesh.tets)
    owner = np.searchsorted(np.asarray(offsets), ext[:, 0], side="right") - 1
    return [ext[owner == i] for i in range(len(offsets))]


# -- XW1: X plates --------------------------------------------------------------------------------------------------

def true_overlap(mesh, x, samples=9):
    """The deepest point of either body inside the other at x: its nodes and points along its edges (samples per
    edge, the ends included), each inside an element of the other body, measured to that body's exterior faces.
    Crossing plates can pass through each other with no node inside, so the edges count too. Written apart from the
    engine (explicit_overlap_cases' point-in-element and point-to-triangle)."""
    import explicit_overlap_cases as oc
    label = oc.bodies(mesh)
    tets = np.asarray(mesh.tets)
    owner = label[tets[:, 0]]
    deepest = 0.0
    for b in range(label.max() + 1):
        t = tets[owner == b]
        faces, _ = oc.exterior(t)
        corners = x[t]
        minv = np.linalg.inv(np.stack([corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0],
                                       corners[:, 3] - corners[:, 0]], axis=2))
        other = tets[owner != b]
        edges = np.unique(np.sort(np.concatenate([other[:, [i, j]] for i in range(4) for j in range(i + 1, 4)]), axis=1),
                          axis=0)
        w = np.linspace(0.0, 1.0, samples)
        points = (x[edges[:, 0]][:, None, :]*(1 - w)[None, :, None] + x[edges[:, 1]][:, None, :]*w[None, :, None])
        points = points.reshape(-1, 3)
        lo, hi = corners.reshape(-1, 3).min(axis=0), corners.reshape(-1, 3).max(axis=0)
        points = points[np.all((points > lo) & (points < hi), axis=1)]
        for p in points:
            lam = np.einsum("tij,tj->ti", minv, p - corners[:, 0])
            bary = np.concatenate([1 - lam.sum(axis=1, keepdims=True), lam], axis=1)
            if np.any(np.all(bary > -1e-12, axis=1)):
                d = float(np.min(oc.point_triangle_distance(p, x[faces[:, 0]], x[faces[:, 1]], x[faces[:, 2]])))
                deepest = max(deepest, d)
    return deepest


def x_plates(cells, offset, mode, gap=1e-4, outputs=22):
    """XW1: two plates 40 x 40 x 4 mm one element thick crossing at right angles: the lower in the xz plane
    (x 0..40, y -2..2, z 0..40, held at z = 0), the upper in the yz plane above it, falling at 1 m/s; cells across
    each plate's width and height; the crossing moved by offset of a cell in x and in y. Warns before the plates
    have passed by half their thickness (2 mm)? mode "none" runs them with no contact. Measured at the end:
    passed, how far the upper plate's lowest node over the lower plate's footprint lies below its top; overlap, the
    true overlap of the two (true_overlap); and, as recorded before 2027-01-02, passed_anywhere, the lowest upper
    node anywhere, which also counts the upper plate bending down beside the lower one."""
    h = 0.04/cells
    lower = box_mesh(0.04, 0.004, 0.04, cells, 1, cells)
    upper = box_mesh(0.004, 0.04, 0.04, 1, cells, cells)
    # the crossing offset of a cell from a node line of each plate: in x from the lower plate's node line at or
    # below its middle, in y from the upper plate's node line at or below its middle (y = 0 there at offset 0)
    base = h*np.floor(0.02/h + 1e-9)
    cx = base + offset*h
    cy = (0.02 - base) - offset*h
    mesh, offs = join((lower, (0.0, -0.002, 0.0), "l"), (upper, (cx - 0.002, cy - 0.02, 0.04 + gap), "u"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[offs[1]:, 2] = -1.0
    held = np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))
    m, contact = _as(mode, mesh, _skins(mesh, offs))
    end = (gap + 0.002)/1.0
    out = _run(m, contact, v0, np.linspace(0.0, end, outputs), held, keep=True)
    r = out.pop("result")
    if r is not None:
        x = mesh.nodes + r.displacement[-1]
        upper = x[offs[1]:]
        over = (np.abs(upper[:, 1]) <= 0.002) & (upper[:, 0] >= 0.0) & (upper[:, 0] <= 0.04)
        out["passed"] = float(0.04 - np.min(upper[over, 2])) if over.any() else float("nan")
        out["passed_anywhere"] = float(0.04 - np.min(upper[:, 2]))
        out["overlap"] = true_overlap(mesh, x)
    return out


# -- XW2: a bar through a block ------------------------------------------------------------------------------------

def bar_through_block(seed, mode, gap=1e-4, outputs=27):
    """XW2: a square bar of one cell (5 mm, 10 cells long) at 1 m/s through a block 30 x 30 x 30 mm in 6 x 6 x 6
    cells held at its bottom; placement seed: offset in x and y within the block's top and a tilt up to 10 degrees.
    Returns None if the start is refused, else whether it warned before the tip passed 5 mm."""
    from scipy.spatial.transform import Rotation
    rng = np.random.default_rng(seed)
    bar = box_mesh(0.005, 0.005, 0.05, 1, 1, 10)
    p = bar.nodes - [0.0025, 0.0025, 0.0]
    axis = rng.normal(size=3)
    axis[2] = 0.0
    axis /= np.linalg.norm(axis)
    p = Rotation.from_rotvec(np.radians(rng.uniform(0, 10))*axis).apply(p)
    p[:, :2] += 0.015 + rng.uniform(-0.007, 0.007, size=2)
    p[:, 2] += 0.03 + gap - p[:, 2].min()
    block = box_mesh(0.03, 0.03, 0.03, 6, 6, 6)
    mesh, offs = join((block, (0, 0, 0), "k"), (Mesh3D(p, bar.tets, tagged_faces=bar.tagged_faces), (0, 0, 0), "b"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[offs[1]:, 2] = -1.0
    held = np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))
    m, contact = _as(mode, mesh, _skins(mesh, offs))
    end = (gap + 0.005)/1.0
    try:
        out = _run(m, contact, v0, np.linspace(0.0, end, outputs), held, keep=True)
    except ValueError:
        return None
    r = out.pop("result")
    if r is not None:
        # how far the bar's lowest node went below the block's top at the end
        out["passed"] = float(0.03 - np.min(mesh.nodes[offs[1]:, 2] + r.displacement[-1, offs[1]:, 2]))
    return out


# -- XW3(c): the review's correct runs -------------------------------------------------------------------------------

def coarse_fine(a, b, below, mode):
    """Box (0.03, 0.03, 0.01) in a x a x 1 cells and box (0.01, 0.01, 0.004) in b/3 x b/3 x 2 cells moved by 11.3 mm
    in x and y, 0.2 mm above (or below) the first, closing at 3 m/s; to 2.5 ms in 61 outputs."""
    big = box_mesh(0.03, 0.03, 0.01, a, a, 1)
    small = box_mesh(0.01, 0.01, 0.004, b//3, b//3, 2)
    z = -0.004 - 2e-4 if below else 0.01 + 2e-4
    mesh, offs = join((big, (0, 0, 0), "g"), (small, (0.0113, 0.0113, z), "s"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[offs[1]:, 2] = 3.0 if below else -3.0
    held = np.flatnonzero(np.isclose(mesh.nodes[:offs[1], 2], 0.01 if below else 0.0))
    m, contact = _as(mode, mesh, _skins(mesh, offs))
    return _run(m, contact, v0, np.linspace(0.0, 2.5e-3, 61), held)


DROPS = ("none", "x45", "x80", "x88", "xy32", "corner")


def drop(rotation, mode):
    """The block box_mesh(0.04, 0.04, 0.02, 8, 8, 4) held at z = 0; the cube box_mesh(0.01, 0.01, 0.01, 4, 4, 4)
    centred, rotated, raised so that its lowest node is 0.2 mm above the block, moved by 20.3 mm in x and y, at
    (0.3, 0, -1) m/s; to 2.5 ms in 21 outputs."""
    from scipy.spatial.transform import Rotation
    cube = box_mesh(0.01, 0.01, 0.01, 4, 4, 4)
    p = cube.nodes - 0.005
    rot = {"none": Rotation.identity(), "x45": Rotation.from_euler("x", 45, degrees=True),
           "x80": Rotation.from_euler("x", 80, degrees=True), "x88": Rotation.from_euler("x", 88, degrees=True),
           "xy32": Rotation.from_euler("xy", [3, 2], degrees=True),
           "corner": Rotation.align_vectors([[0, 0, -1]], [[-1, -1, -1]])[0]}[rotation]
    p = rot.apply(p)
    p[:, 2] += 0.02 + 2e-4 - p[:, 2].min()
    p[:, :2] += 0.0203
    block = box_mesh(0.04, 0.04, 0.02, 8, 8, 4)
    mesh, offs = join((block, (0, 0, 0), "k"), (Mesh3D(p, cube.tets, tagged_faces=cube.tagged_faces), (0, 0, 0), "c"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[offs[1]:] = [0.3, 0.0, -1.0]
    held = np.flatnonzero(np.isclose(mesh.nodes[:offs[1], 2], 0.0))
    m, contact = _as(mode, mesh, _skins(mesh, offs))
    return _run(m, contact, v0, np.linspace(0.0, 2.5e-3, 21), held)


SLIDES = (("over", 0.012, 0.0101, (4.0, 0.0, -1.0)), ("side", -0.0103, 0.0092, (2.0, 0.0, 0.0)),
          ("side", -0.0103, 0.00975, (2.0, 0.0, 0.0)))


def slide(index, mode):
    """Box (0.02, 0.01, 0.01) in 8 x 4 x 4 (held at z = 0) and box (0.01, 0.008, 0.01) in 4 x 4 x 4 at y = 1 mm:
    over the edge at x = 12 mm, z = 10.1 mm, (4, 0, -1) m/s; side-on at x = -10.3 mm, z = 9.2 or 9.75 mm, (2, 0, 0)
    m/s; to 3 ms in 21 outputs."""
    _, x0, z0, v = SLIDES[index]
    big = box_mesh(0.02, 0.01, 0.01, 8, 4, 4)
    small = box_mesh(0.01, 0.008, 0.01, 4, 4, 4)
    mesh, offs = join((big, (0, 0, 0), "g"), (small, (x0, 0.001, z0), "s"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[offs[1]:] = v
    held = np.flatnonzero(np.isclose(mesh.nodes[:offs[1], 2], 0.0))
    m, contact = _as(mode, mesh, _skins(mesh, offs))
    return _run(m, contact, v0, np.linspace(0.0, 3e-3, 21), held)


def sheets():
    """Three loose sheets box_mesh(0.05, 0.05, 0.001, 10, 10, 1), sheet i moved by (0.7 i, 0.4 i, 1.3 i) mm, sheet
    0 at +1 m/s in z, sheet 2 at -1 m/s; one tag over all three; to 3 ms in 61 outputs."""
    parts = [(box_mesh(0.05, 0.05, 0.001, 10, 10, 1), (0.0007*i, 0.0004*i, 0.0013*i), f"s{i}") for i in range(3)]
    mesh, offs = join(*parts)
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[offs[0]:offs[1], 2] = 1.0
    v0[offs[2]:, 2] = -1.0
    m = skin_mesh(mesh.nodes, mesh.tets)
    return _run(m, {("skin", "skin"): ed.SurfacePair3D()}, v0, np.linspace(0.0, 3e-3, 61))


def bent_corner(cells=12, record=False):
    """A sheet 0.06 x 0.06 x 0.0015 in cells x cells x 1, E 2e5, bent along the diagonal from the corner (0, 0):
    flat to s = 40 mm, an arc of radius 4.5 mm through 165 degrees, then straight; the straight part at -3 m/s in
    z; nodes with s < 40 mm held in x and y, with s < 24 mm also in z; to 6 ms in 61 outputs. record: also the
    largest depth of a skin node of the bent part (s > 40 mm + the arc) inside an element of the flat part, below
    its surface, over the outputs, against the reference length (the decision rule of the review)."""
    m = box_mesh(0.06, 0.06, 0.0015, cells, cells, 1)
    x = m.nodes.copy()
    d = np.array([1.0, 1.0, 0.0])/np.sqrt(2)
    s = x @ d
    lateral = x - np.outer(s, d)
    s0, r, angle = 0.04, 0.0045, np.radians(165)
    arc = r*angle
    out = x.copy()
    z = x[:, 2]
    for k in range(len(x)):
        if s[k] <= s0:
            continue
        u = s[k] - s0
        rr = r - z[k]                      # bend up about an axis r above the sheet's bottom
        if u <= arc:
            th = u/r
            along, up = s0 + rr*np.sin(th), r - rr*np.cos(th)
        else:
            th = angle
            along = s0 + rr*np.sin(th) - (u - arc)*np.cos(np.pi - th)
            up = r - rr*np.cos(th) + (u - arc)*np.sin(np.pi - th)
        out[k] = lateral[k, :] + along*d + [0.0, 0.0, up]
        out[k, 2] = up
    mesh = skin_mesh(out, m.tets)
    v0 = np.zeros_like(out)
    straight = s > s0 + arc
    v0[straight, 2] = -3.0
    pd = {}
    for k in np.flatnonzero(s < s0):
        pd[(int(k), 0)] = pd[(int(k), 1)] = 0.0
        if s[k] < 0.024:
            pd[(int(k), 2)] = 0.0
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            r_ = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=2e5, poisson_ratio=NU, mass_density=RHO,
                                               time=np.linspace(0.0, 6e-3, 61), initial_velocity=v0,
                                               prescribed_displacement=pd, safety_factor=0.5,
                                               contact={("skin", "skin"): ed.SurfacePair3D()})
            stopped = None
        except ed.ExplicitDynamicsError as exc:
            r_, stopped = exc.result, str(exc)
    warned = any(isinstance(w.message, ed.EdgeCrossingWarning) for w in caught)
    out_ = dict(warned=warned, stopped=stopped)
    if record and r_ is not None:
        from galerkin import _pair_contact as pcm
        flat_tets = m.tets[np.all(s[m.tets] <= s0, axis=1)]
        bent_nodes = np.flatnonzero(s > s0 + arc)
        faces = np.unique(mesh.tagged_faces["skin"], axis=0)
        flat_faces = faces[np.all(s[faces] <= s0, axis=1)]
        ref = 0.0015
        deepest = 0.0
        for u in r_.displacement:
            xx = out + u
            inside = pcm.nodes_inside(xx, flat_tets, bent_nodes)
            if len(inside):
                depth = depth_below(xx[bent_nodes[inside]], xx, flat_faces)
                deepest = max(deepest, depth)
        out_["deepest"] = deepest
        out_["reference"] = ref
    return out_


def bar_across_block(seed, mode, outputs=21):
    """Post hoc (after XW2 turned out to test contact, not crossings): a square bar 3 x 3 mm of ONE element along its
    50 mm, standing through a block 30 x 30 x 30 mm in 6 x 6 x 6 cells (held at its bottom) with both its ends
    outside (z from -10 to 40 mm), in a cell column of the block (within 0.5 mm of its centre, a tilt up to 2
    degrees: no node of either inside the other), moving sideways at 1 m/s in x for 2 ms: its edges pass through
    the block between its nodes from the start. Returns None if the start is refused, else whether it warned."""
    from scipy.spatial.transform import Rotation
    rng = np.random.default_rng(seed)
    bar = box_mesh(0.003, 0.003, 0.05, 1, 1, 1)
    p = bar.nodes - [0.0015, 0.0015, 0.025]
    axis = rng.normal(size=3)
    axis[2] = 0.0
    axis /= np.linalg.norm(axis)
    p = Rotation.from_rotvec(np.radians(rng.uniform(0, 2))*axis).apply(p)
    cx, cy = 0.005*rng.integers(1, 5) + 0.0025, 0.005*rng.integers(1, 5) + 0.0025
    p += [cx + rng.uniform(-5e-4, 5e-4), cy + rng.uniform(-5e-4, 5e-4), 0.015]
    block = box_mesh(0.03, 0.03, 0.03, 6, 6, 6)
    mesh, offs = join((block, (0, 0, 0), "k"), (Mesh3D(p, bar.tets, tagged_faces=bar.tagged_faces), (0, 0, 0), "b"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[offs[1]:, 0] = 1.0
    held = np.flatnonzero(np.isclose(mesh.nodes[:, 2], 0.0))
    m, contact = _as(mode, mesh, _skins(mesh, offs))
    try:
        return _run(m, contact, v0, np.linspace(0.0, 2e-3, outputs), held)
    except ValueError:
        return None


def bar_end_in_block(mode):
    """From the review: a bar 2 x 2 x 20 mm of one element above a block 20 mm in 2 x 2 x 2 cells, the contact built
    at that apart state, then the bar moved down 10.1 mm so that its lower nodes lie inside the block with no pair:
    its four upright edges reach into the block through a single crossing each. Returns the crossings per pass."""
    from galerkin import _pair_contact as pcm
    from explicit_self_contact_cases import exterior
    block = box_mesh(0.02, 0.02, 0.02, 2, 2, 2)
    bar = box_mesh(0.002, 0.002, 0.02, 1, 1, 1)
    mesh, offs = join((block, (0, 0, 0), "k"), (bar, (0.0061, 0.0072, 0.0201), "b"))
    mass = np.ones(mesh.num_nodes)
    if mode == "self":
        contact = pcm.PairContact(mesh, mass, {}, 1.0, 1.0, {"skin": (exterior(mesh.nodes, mesh.tets), 0.0)})
    else:
        a, b = _skins(mesh, offs)
        contact = pcm.PairContact(Mesh3D(mesh.nodes, mesh.tets, tagged_faces={"a": a, "b": b}), mass,
                                  {("a", "b"): 0.0}, 1.0, 1.0)
    x = mesh.nodes.copy()
    x[offs[1]:, 2] -= 0.0101
    return contact.crossings(x, np.full(len(contact.node), pcm.NONE))
