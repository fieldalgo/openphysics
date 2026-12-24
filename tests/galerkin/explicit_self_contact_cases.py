"""The cases of the self-contact registration (SC, 2026-12-24, version 3 and its final amendments), shared by the
tests: the U and its half model (SC1), the no-false-contact bodies (SC3), the thrown tube and its slab reference
(SC4), the refusals and stops (SC5), the crossing beams as one tag and as one body (SC8) and the folded strip
(SC9). Each returns plain numbers, the result and the warnings."""

from __future__ import annotations

import warnings

import numpy as np

from galerkin import _pair_contact as pcm
from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import Mesh3D, box_mesh

TOL = 1e-9


def exterior(nodes, tets):
    """The outward-wound exterior triangles of tetrahedra (positively oriented)."""
    faces = np.concatenate([tets[:, [1, 2, 3]], tets[:, [0, 3, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 1]]])
    key = np.sort(faces, axis=1)
    _, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    return faces[counts[inverse.ravel()] == 1]


def compact(nodes, tets):
    """The nodes used by tets, renumbered."""
    used = np.unique(tets)
    remap = -np.ones(len(nodes), dtype=int)
    remap[used] = np.arange(len(used))
    return nodes[used], remap[tets]


def skin_mesh(nodes, tets, extra=None):
    """A Mesh3D whose whole exterior is the tag "skin" (and extra tags {name: faces} besides, which must then not
    overlap: they are carved out of the skin)."""
    ext = exterior(nodes, tets)
    tags = {}
    if extra:
        used = np.zeros(len(ext), dtype=bool)
        keys = {tuple(sorted(f)): i for i, f in enumerate(ext)}
        for name, faces in extra.items():
            idx = [keys[tuple(sorted(f))] for f in faces]
            used[idx] = True
            tags[name] = ext[idx]
        ext = ext[~used]
    tags["skin"] = ext
    return Mesh3D(nodes, tets, tagged_faces=tags)


def selector(mesh, predicate):
    """The exterior faces of mesh whose centroids satisfy predicate (F, 3) -> bool."""
    ext = exterior(mesh.nodes, mesh.tets)
    return ext[predicate(mesh.nodes[ext].mean(axis=1))]


# -- SC1: the U and its half model ----------------------------------------------------------------------------------

U = dict(e=1e6, nu=0.3, rho=1000.0, speed=3.0, h=0.0025)


def u_half(h=U["h"]):
    """The left half of the U: x in [0, 15] mm, y in [0, 5] mm, z in [0, 30] mm; the arm x <= 10 mm above z = 10 mm."""
    nx, ny, nz = int(round(0.015/h)), max(1, int(round(0.005/h))), int(round(0.03/h))
    box = box_mesh(0.015, 0.005, 0.03, nx, ny, nz)
    centre = box.nodes[box.tets].mean(axis=1)
    keep = ~((centre[:, 0] > 0.01) & (centre[:, 2] > 0.01))
    return compact(box.nodes, box.tets[keep])


def u_full(h=U["h"]):
    """The U built by mirroring the left half about x = 15 mm (tetrahedra reflected and reoriented, the nodes on
    the cut merged). Returns nodes, tets."""
    nodes, tets = u_half(h)
    mirror = nodes.copy()
    mirror[:, 0] = 0.03 - mirror[:, 0]
    on_cut = np.isclose(nodes[:, 0], 0.015, atol=TOL)
    index = np.arange(len(nodes)) + len(nodes)
    index[on_cut] = np.flatnonzero(on_cut)                      # the cut nodes are the left half's
    right = index[tets][:, [0, 2, 1, 3]]                         # reflected: two vertices swapped
    all_nodes = np.concatenate([nodes, mirror])
    return compact(all_nodes, np.concatenate([tets, right]))


def u_runs(h=U["h"], outputs=201):
    """SC1: the full U with self-contact on its whole skin (kappa 1), and the half model with its cut face held in
    x and the arm's inner face against a rigid plane at x = 15 mm (kappa 2), both at safety_factor 0.5; the arms
    closing at 3 m/s each, frictionless. Returns the numbers of SC1 (a) to (d) and the R6 margin."""
    q = U
    end = 2.5*(0.005/q["speed"])
    t = np.linspace(0.0, end, outputs)
    nodes, tets = u_full(h)
    full = skin_mesh(nodes, tets)
    x = full.nodes
    left = x[:, 0] < 0.015 - TOL
    arm_l = (x[:, 0] <= 0.01 + TOL) & (x[:, 2] > 0.01 + TOL)
    arm_r = (x[:, 0] >= 0.02 - TOL) & (x[:, 2] > 0.01 + TOL)
    v0 = np.zeros_like(x)
    v0[arm_l, 0], v0[arm_r, 0] = q["speed"], -q["speed"]
    with warnings.catch_warnings(record=True) as caught_full:
        warnings.simplefilter("always")
        rf = ed.solve_explicit_dynamics_3d(full, youngs_modulus=q["e"], poisson_ratio=q["nu"], mass_density=q["rho"],
                                           time=t, initial_velocity=v0, safety_factor=0.5,
                                           contact={("skin", "skin"): ed.SurfacePair3D()})
    hn, ht = u_half(h)
    inner = lambda c: (np.abs(c[:, 0] - 0.01) < TOL) & (c[:, 2] > 0.01)
    half = skin_mesh(hn, ht, extra={"inner": selector(Mesh3D(hn, ht), inner)})
    xh = half.nodes
    vh = np.zeros_like(xh)
    vh[(xh[:, 0] <= 0.01 + TOL) & (xh[:, 2] > 0.01 + TOL), 0] = q["speed"]
    cut = np.flatnonzero(np.isclose(xh[:, 0], 0.015, atol=TOL))
    with warnings.catch_warnings(record=True) as caught_half:
        warnings.simplefilter("always")
        rh = ed.solve_explicit_dynamics_3d(half, youngs_modulus=q["e"], poisson_ratio=q["nu"], mass_density=q["rho"],
                                           time=t, initial_velocity=vh, safety_factor=0.5, contact_penalty_factor=2.0,
                                           prescribed_displacement={(int(k), 0): 0.0 for k in cut},
                                           contact={"inner": ed.RigidPlane3D([0.015, 0.0, 0.0], [-1.0, 0.0, 0.0])})
    m_f = ed._Body(full, q["e"], q["nu"], q["rho"], None).mass
    m_h = ed._Body(half, q["e"], q["nu"], q["rho"], None).mass
    left_h = xh[:, 0] < 0.015 - TOL
    p_f = (rf.velocity[:, left, 0]*m_f[left]).sum(axis=1)
    p_h = (rh.velocity[:, left_h, 0]*m_h[left_h]).sum(axis=1)

    def window(p):
        change = p - p[0]
        total = change[np.argmax(np.abs(change))]
        frac = change/total
        return float(t[np.argmax(frac >= 0.05)]), float(t[np.argmax(frac >= 0.95)]), float(total)
    t5f, t95f, df = window(p_f)
    t5h, t95h, dh = window(p_h)
    arm_lh = (xh[:, 0] <= 0.01 + TOL) & (xh[:, 2] > 0.01 + TOL)
    v_f = float((m_f[arm_l]*rf.velocity[-1, arm_l, 0]).sum()/m_f[arm_l].sum())
    v_h = float((m_h[arm_lh]*rh.velocity[-1, arm_lh, 0]).sum()/m_h[arm_lh].sum())
    scale = float(m_f @ np.linalg.norm(v0, axis=1))
    # R6: the largest relative approach in one step (6 m/s times the largest step) against FIRST_DEPTH of the
    # smallest reference length of the inner faces
    tag = pcm._Tag(selector(full, lambda c: (np.abs(c[:, 0] - 0.01) < TOL) | (np.abs(c[:, 0] - 0.02) < TOL)),
                   full.num_nodes, full.tets)
    reference = float(tag.frame(full.nodes)[3].min())
    return dict(change_full=df, change_half=dh, window_full=t95f - t5f, window_half=t95h - t5h, v_full=v_f, v_half=v_h,
                momentum=float(np.max(np.abs(rf.linear_momentum - rf.linear_momentum[0])))/scale,
                approach=2*q["speed"]*float(np.max(rf.time_step)), margin=0.5*pcm.FIRST_DEPTH*reference,
                energy_full=rf.largest_energy_balance_error/rf.energy_scale, steps=(rf.step_count, rh.step_count),
                warnings=sorted({type(w.message).__name__ for w in caught_full}), result=rf, half=rh)


# -- SC3: no false contact ----------------------------------------------------------------------------------------

def _count_pairs():
    """A spy on PairContact.step that counts the formed self-contact slots over the run; returns (counter, undo)."""
    seen = [0]
    orig = pcm.PairContact.step

    def spy(self, u0, u1, state, *more):
        out = orig(self, u0, u1, state, *more)
        seen[0] = max(seen[0], int(np.count_nonzero(out[0]["status"] == pcm.PAIRED)))
        return out
    pcm.PairContact.step = spy
    return seen, lambda: setattr(pcm.PairContact, "step", orig)


def no_false_contact(mesh, clamp, v0, end, outputs=41, e=1e7, nu=0.3, rho=1000.0, contact_tag="skin"):
    """The run with self-contact on contact_tag and the same run without contact: the largest number of formed
    slots, max |u - u_nc| over max |u_nc|, and both results."""
    pd = {(int(k), c): 0.0 for k in clamp for c in range(3)}
    kw = dict(youngs_modulus=e, poisson_ratio=nu, mass_density=rho, time=np.linspace(0.0, end, outputs),
              initial_velocity=v0, prescribed_displacement=pd)
    seen, undo = _count_pairs()
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            r = ed.solve_explicit_dynamics_3d(mesh, contact={(contact_tag, contact_tag): ed.SurfacePair3D()}, **kw)
    finally:
        undo()
    r0 = ed.solve_explicit_dynamics_3d(mesh, **kw)
    diff = float(np.max(np.abs(r.displacement - r0.displacement))/np.max(np.abs(r0.displacement)))
    return dict(formed=seen[0], difference=diff, result=r, plain=r0,
                warnings=sorted({type(w.message).__name__ for w in caught}))


def cantilever(graded=False):
    """SC3(a)/(b): 100 x 10 x 10 mm in 20 x 2 x 2 cells (graded: 20 x 2 x 4 cells along z with a cell ratio of 5,
    by a power law), clamped at x = 0, the tip thrown at 1 m/s in z (v_z = x/L)."""
    if graded:
        m = box_mesh(0.1, 0.01, 0.01, 20, 2, 4)
        ratio = 5.0
        r = ratio**(1/3)
        edges = np.cumsum([0.0] + [r**i for i in range(4)])
        edges = 0.01*edges/edges[-1]
        levels = np.round(m.nodes[:, 2]/0.0025).astype(int)
        m.nodes[:, 2] = edges[levels]
    else:
        m = box_mesh(0.1, 0.01, 0.01, 20, 2, 2)
    mesh = skin_mesh(m.nodes, m.tets)
    v0 = np.zeros_like(mesh.nodes)
    v0[:, 2] = mesh.nodes[:, 0]/0.1
    clamp = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))
    c = np.sqrt(1e7*0.7/(1.3*0.4)/1000.0)
    return no_false_contact(mesh, clamp, v0, end=2*0.1/c*4)


def plate():
    """SC3(c): a plate one element thick, 50 x 50 x 2 mm in 5 x 5 x 1 cells (edges 5 times its thickness), clamped
    on x = 0 and thrown at 1 m/s in z on the other edge (v_z = x/L): it bends."""
    m = box_mesh(0.05, 0.05, 0.002, 5, 5, 1)
    mesh = skin_mesh(m.nodes, m.tets)
    v0 = np.zeros_like(mesh.nodes)
    v0[:, 2] = mesh.nodes[:, 0]/0.05
    clamp = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))
    return no_false_contact(mesh, clamp, v0, end=5e-3)


def l_block():
    """SC3(d): an L-shaped block at rest, 4 x 2 x 4 cells of 5 mm with the cells x >= 2, z >= 2 removed (two legs
    of 2 x 2 x 2 cells and their corner), at least 100 steps. Returns the steps, the largest contact force and the
    largest number of formed slots."""
    box = box_mesh(0.02, 0.01, 0.02, 4, 2, 4)
    centre = box.nodes[box.tets].mean(axis=1)
    nodes, tets = compact(box.nodes, box.tets[~((centre[:, 0] > 0.01) & (centre[:, 2] > 0.01))])
    mesh = skin_mesh(nodes, tets)
    c = np.sqrt(1e7*0.7/(1.3*0.4)/1000.0)
    seen, undo = _count_pairs()
    try:
        r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=1e7, poisson_ratio=0.3, mass_density=1000.0,
                                          time=np.linspace(0.0, 200*0.005/c, 11),
                                          contact={("skin", "skin"): ed.SurfacePair3D()})
    finally:
        undo()
    return dict(steps=r.step_count, force=float(np.max(np.abs(r.contact_force))), formed=seen[0])


# -- SC4: the tube thrown flat, and its slab reference -------------------------------------------------------------

TUBE = dict(e=1e5, nu=0.3, rho=1000.0, speed=3.0, ro=0.01, wall=0.001, length=0.02, kappa=4.0, safety=0.5)


def tube_mesh(ro=TUBE["ro"], wall=TUBE["wall"], length=TUBE["length"], nr=2, nt=32, nz=8):
    """A tube: 2 cells through the wall, 32 around, 8 along (3,072 tetrahedra); tags "inner" and "outer_ends"."""
    b = box_mesh(1.0, 1.0, 1.0, nr, nt, nz)
    a, s, c = b.nodes.T
    seam = np.isclose(s, 1.0)
    key = {(round(p*nr), round(q*nz)): k for k, (p, t, q) in enumerate(b.nodes) if np.isclose(t, 0.0)}
    remap = np.arange(len(a))
    for k in np.flatnonzero(seam):
        remap[k] = key[(round(a[k]*nr), round(c[k]*nz))]
    keep = ~seam
    new = -np.ones(len(a), dtype=int)
    new[keep] = np.arange(keep.sum())
    idx = new[remap]
    r = ro - wall + a*wall
    th = 2*np.pi*s
    x = np.stack([r*np.cos(th), r*np.sin(th), length*c], axis=1)[keep]
    tags = {"inner": idx[b.tagged_faces["x0"]],
            "outer_ends": idx[np.concatenate([b.tagged_faces[t] for t in ("x1", "z0", "z1")])]}
    return Mesh3D(x, idx[b.tets], tagged_faces=tags)


def tube(self_contact=True):
    """SC4: the tube's halves y > 0 and y < 0 thrown at each other at 3 m/s each, no planes, to 1.5 x 9 mm / 3 m/s;
    self-contact on the inner face at kappa 4 and safety_factor 0.5 (or none: the control). Returns the smallest
    separation of mirrored inner nodes, the energy error over the scale, the warnings and the R6 margin."""
    q = TUBE
    mesh = tube_mesh()
    x = mesh.nodes
    v0 = np.zeros_like(x)
    v0[x[:, 1] > TOL, 1] = -q["speed"]
    v0[x[:, 1] < -TOL, 1] = q["speed"]
    inner = np.unique(mesh.tagged_faces["inner"])
    up = inner[x[inner, 1] > TOL]
    where = {tuple(np.round(x[k]*[1, -1, 1], 12)): k for k in inner}
    partner = np.array([where[tuple(np.round(x[k], 12))] for k in up])
    end = 1.5*(q["ro"] - q["wall"])/q["speed"]
    kw = dict(youngs_modulus=q["e"], poisson_ratio=q["nu"], mass_density=q["rho"], time=np.linspace(0.0, end, 61),
              initial_velocity=v0, safety_factor=q["safety"])
    if self_contact:
        kw.update(contact={("inner", "inner"): ed.SurfacePair3D()}, contact_penalty_factor=q["kappa"])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = ed.solve_explicit_dynamics_3d(mesh, **kw)
    y = x[:, 1] + r.displacement[:, :, 1]
    separation = float(np.min(y[:, up] - y[:, partner]))
    tag = pcm._Tag(mesh.tagged_faces["inner"], mesh.num_nodes, mesh.tets)
    reference = float(tag.frame(x)[3].min())
    return dict(separation=separation, energy=r.largest_energy_balance_error/r.energy_scale,
                warnings=sorted({type(w.message).__name__ for w in caught}), steps=r.step_count,
                approach=2*q["speed"]*float(np.max(r.time_step)), margin=0.5*pcm.FIRST_DEPTH*reference, result=r)


def slabs():
    """SC4's reference: two slabs like the tube's walls (1 mm thick in 2 cells, faces 1.77 x 2.5 mm: 2 x 1 cells of
    the wall's in-plane size), declared as a pair, closing at 3 m/s each at kappa 4 and safety_factor 0.5. Returns
    the smallest gap."""
    q = TUBE
    ct = 2*np.pi*(q["ro"] - q["wall"])/32
    cz = q["length"]/8
    lower = box_mesh(8*ct, 4*cz, q["wall"], 8, 4, 2)
    upper = box_mesh(8*ct, 4*cz, q["wall"], 8, 4, 2)
    from explicit_pair_contact_cases import join
    mesh, (_, ob) = join((lower, (0, 0, 0), "l"), (upper, (0, 0, q["wall"] + 1e-5), "u"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:ob, 2], v0[ob:, 2] = q["speed"], -q["speed"]
    c = np.sqrt(q["e"]*(1 - q["nu"])/((1 + q["nu"])*(1 - 2*q["nu"]))/q["rho"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=q["e"], poisson_ratio=q["nu"], mass_density=q["rho"],
                                          time=np.linspace(0.0, 1e-5/(2*q["speed"]) + 6*q["wall"]/c, 121),
                                          initial_velocity=v0, safety_factor=q["safety"],
                                          contact_penalty_factor=q["kappa"],
                                          contact={("l_z1", "u_z0"): ed.SurfacePair3D()})
    return dict(gap=float(np.nanmin(r.minimum_gap)), result=r)


# -- SC5: refusals and stops --------------------------------------------------------------------------------------

def narrow_u(h=U["h"]):
    """A U whose arms are one cell apart: x in [0, 22.5] mm, the slot 10 < x < 12.5 mm above z = 10 mm."""
    box = box_mesh(0.0225, 0.005, 0.03, int(round(0.0225/h)), max(1, int(round(0.005/h))), int(round(0.03/h)))
    centre = box.nodes[box.tets].mean(axis=1)
    keep = ~((centre[:, 0] > 0.01) & (centre[:, 0] < 0.0125) & (centre[:, 2] > 0.01))
    nodes, tets = compact(box.nodes, box.tets[keep])
    return skin_mesh(nodes, tets)


def overlapping_start(cells):
    """SC5(a): the narrow U with its right arm bent over by an initial displacement so that its tip overlaps the
    left arm by cells of a cell (u_x = -(2.5 mm + cells h) (z - 10 mm)/20 mm on the right arm). Returns the
    refusal's text (or None if the run started)."""
    h = U["h"]
    mesh = narrow_u(h)
    x = mesh.nodes
    u0 = np.zeros_like(x)
    right = (x[:, 0] >= 0.0125 - TOL) & (x[:, 2] > 0.01 + TOL)
    u0[right, 0] = -(h + cells*h)*(x[right, 2] - 0.01)/0.02
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=U["e"], poisson_ratio=U["nu"], mass_density=U["rho"],
                                          time=[0.0, 1e-6], initial_displacement=u0,
                                          contact={("skin", "skin"): ed.SurfacePair3D()})
    except ValueError as exc:
        return str(exc)
    return None


def thrown_u(speed, gap_steps=None, kappa=1.0, end_factor=2.5):
    """SC5(b)/(c): the U of SC1 (full, 2.5 mm cells) with its arms thrown at speed each. gap_steps puts the arms'
    inner faces that many relative approaches of one step apart (the arms moved in by an initial displacement;
    the step is the run's stable step). Returns the error text (or None) and the result."""
    nodes, tets = u_full()
    mesh = skin_mesh(nodes, tets)
    x = mesh.nodes
    arm_l = (x[:, 0] <= 0.01 + TOL) & (x[:, 2] > 0.01 + TOL)
    arm_r = (x[:, 0] >= 0.02 - TOL) & (x[:, 2] > 0.01 + TOL)
    v0 = np.zeros_like(x)
    v0[arm_l, 0], v0[arm_r, 0] = speed, -speed
    kw = dict(youngs_modulus=U["e"], poisson_ratio=U["nu"], mass_density=U["rho"], initial_velocity=v0,
              contact={("skin", "skin"): ed.SurfacePair3D()}, contact_penalty_factor=kappa)
    u0 = None
    end = end_factor*0.005/speed
    if gap_steps is not None:
        dt = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=U["e"], poisson_ratio=U["nu"], mass_density=U["rho"],
                                           time=[0.0, 1e-9]).stable_time_step[0]
        d = 2*speed*0.9*dt
        u0 = np.zeros_like(x)
        shift = 0.005 - 0.5*gap_steps*d
        u0[arm_l, 0], u0[arm_r, 0] = shift*(x[arm_l, 2] - 0.01)/0.02, -shift*(x[arm_r, 2] - 0.01)/0.02
        kw["initial_displacement"] = u0
        end = 50*dt
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            r = ed.solve_explicit_dynamics_3d(mesh, time=np.linspace(0.0, end, 21), **kw)
        return None, r, sorted({type(w.message).__name__ for w in caught})
    except ed.ExplicitDynamicsError as exc:
        return str(exc), None, []


# -- SC8: edge crossings of one tag and of one body ------------------------------------------------------------------

def crossing_beams(speed=1.0, outputs=31, end=0.03):
    """SC8(a): the V2 beams (100 x 10 x 10 mm in 20 mm cells, the upper 0.1 mm above the lower and falling at speed
    across it) with self-contact on one tag holding both skins. Returns the warnings and the result."""
    from explicit_pair_contact_cases import join
    lower = box_mesh(0.1, 0.01, 0.01, 5, 1, 1)
    upper = box_mesh(0.01, 0.1, 0.01, 1, 5, 1)
    mesh, (_, ob) = join((lower, (0, 0.045, 0), "l"), (upper, (0.045, 0, 0.01 + 1e-4), "u"))
    m = skin_mesh(mesh.nodes, mesh.tets)
    v0 = np.zeros((m.num_nodes, 3))
    v0[ob:, 2] = -speed
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = ed.solve_explicit_dynamics_3d(m, youngs_modulus=1e7, poisson_ratio=0.3, mass_density=1000.0,
                                          time=np.linspace(0.0, end, outputs), initial_velocity=v0,
                                          contact={("skin", "skin"): ed.SurfacePair3D()})
    return dict(warnings=list(caught), result=r)


# -- SC9: the folded strip ------------------------------------------------------------------------------------------

STRIP = dict(e=1e5, nu=0.3, rho=1000.0, speed=None, length=0.1, width=0.01, thickness=0.002)


def strip(end_speed, self_contact=True, e=STRIP["e"], end=None, outputs=81):
    """SC9: a strip flat in the reference mesh, 100 x 10 x 2 mm in 40 x 4 x 2 cells, its halves turned about the
    mid line x = 50 mm, z = 2 mm at the angular speed end_speed/50 mm (opposite senses), so that their top faces
    close on each other; self-contact on the whole skin (or none: the control). Returns the smallest separation of
    mirrored top nodes (x_right - x_left: negative once they have crossed) and the energy error."""
    q = STRIP
    m = box_mesh(q["length"], q["width"], q["thickness"], 40, 4, 2)
    mesh = skin_mesh(m.nodes, m.tets)
    x = mesh.nodes
    omega = end_speed/(q["length"]/2)
    r = x - [q["length"]/2, 0.0, q["thickness"]]
    side = np.where(x[:, 0] < q["length"]/2 - TOL, 1.0, np.where(x[:, 0] > q["length"]/2 + TOL, -1.0, 0.0))
    v0 = np.zeros_like(x)
    v0[:, 0] = side*omega*r[:, 2]
    v0[:, 2] = -side*omega*r[:, 0]
    top = np.flatnonzero(np.isclose(x[:, 2], q["thickness"]) & (x[:, 0] < q["length"]/2 - TOL))
    where = {tuple(np.round(x[k], 12)): k for k in range(len(x))}
    partner = np.array([where[tuple(np.round([q["length"] - x[k, 0], x[k, 1], x[k, 2]], 12))] for k in top])
    if end is None:
        end = 1.2*np.pi/omega
    kw = dict(youngs_modulus=e, poisson_ratio=q["nu"], mass_density=q["rho"], time=np.linspace(0.0, end, outputs),
              initial_velocity=v0)
    if self_contact:
        kw["contact"] = {("skin", "skin"): ed.SurfacePair3D()}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        res = ed.solve_explicit_dynamics_3d(mesh, **kw)
    xx = x[:, 0] + res.displacement[:, :, 0]
    zz = x[:, 2] + res.displacement[:, :, 2]
    # the top nodes of the left half above the fold's start: their mirrored partners, by symmetry about x = 50 mm
    separation = xx[:, partner] - xx[:, top]
    lifted = zz[:, top] > 3*q["thickness"]
    sep = float(np.min(np.where(lifted, separation, np.inf))) if lifted.any() else np.inf
    return dict(separation=sep, energy=res.largest_energy_balance_error/res.energy_scale, steps=res.step_count,
                warnings=sorted({type(w.message).__name__ for w in caught}), result=res)


def strip_slabs(speed):
    """SC9's reference: two slabs of the strip's section (2 mm thick in 2 cells, 2.5 mm cells in plane, 10 x 10 mm),
    declared as a pair, closing at speed each at kappa 1. Returns the smallest gap."""
    from explicit_pair_contact_cases import join
    q = STRIP
    lower = box_mesh(0.01, 0.01, q["thickness"], 4, 4, 2)
    upper = box_mesh(0.01, 0.01, q["thickness"], 4, 4, 2)
    mesh, (_, ob) = join((lower, (0, 0, 0), "l"), (upper, (0, 0, q["thickness"] + 1e-5), "u"))
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:ob, 2], v0[ob:, 2] = speed, -speed
    c = np.sqrt(q["e"]*(1 - q["nu"])/((1 + q["nu"])*(1 - 2*q["nu"]))/q["rho"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=q["e"], poisson_ratio=q["nu"], mass_density=q["rho"],
                                          time=np.linspace(0.0, 1e-5/(2*speed) + 6*q["thickness"]/c, 121),
                                          initial_velocity=v0, contact={("l_z1", "u_z0"): ed.SurfacePair3D()})
    return float(np.nanmin(r.minimum_gap))


def fine_on_coarse(shape, press=0.0016, kappa=0.02, outputs=41):
    """SC3, the case added by version 3: a block of 1 mm cells (3 x 3 x 3 mm, over the middle of a 5 mm face, so
    that no node of the face below lies under it) pressed into the top face of a block below (15 x 15 x 10 mm in
    3 x 3 x 2 cells), both in one self-contact tag (two bodies in one tag take the
    one-body path), so deep (kappa 0.02, pressed 1.6 mm) that a pressed node is about as near its own surface as
    the face it crossed. The fine block's bottom is slightly dished (shape +1: its middle 0.05 mm higher) or domed
    (-1: its rim 0.05 mm higher). Returns the share of the fine bottom nodes over the face paired with a triangle of
    the block below at the deepest press, and that depth."""
    from explicit_pair_contact_cases import join
    coarse = box_mesh(0.015, 0.015, 0.01, 3, 3, 2)
    fine = box_mesh(0.003, 0.003, 0.003, 3, 3, 3)
    fx = fine.nodes
    d2 = ((fx[:, 0] - 0.0015)**2 + (fx[:, 1] - 0.0015)**2)/(2*0.0015**2)
    bottom = np.isclose(fx[:, 2], 0.0)
    lift = np.where(shape > 0, 1.0 - d2, d2)*5e-5
    fx[:, 2] += np.where(bottom, lift, 0.0)*(1.0 - fx[:, 2]/0.003)
    mesh, (_, of) = join((coarse, (0, 0, 0), "c"), (fine, (0.006, 0.006, 0.01 + 1e-5), "f"))
    m = skin_mesh(mesh.nodes, mesh.tets)
    x = m.nodes
    top = np.flatnonzero(np.isclose(x[:, 2], 0.01 + 1e-5 + 0.003))
    held = np.flatnonzero(np.isclose(x[:, 2], 0.0))
    c = np.sqrt(1e6*0.7/(1.3*0.4)/1000.0)
    end = 40*0.01/c
    pd = {(int(k), j): 0.0 for k in held for j in range(3)}
    ramp = lambda t, end=end: -press*min(t/(0.8*end), 1.0)
    for k in top:
        pd[(int(k), 2)] = ramp
    fb = np.flatnonzero((np.arange(len(x)) >= of) & np.isclose(x[:, 2], 0.01 + 1e-5, atol=6e-5))
    record = []
    orig = pcm.PairContact.step

    def spy(self, u0, u1, state, *more):
        out = orig(self, u0, u1, state, *more)
        st = out[0]
        slots = np.flatnonzero(np.isin(self.node, fb))
        on_coarse = (st["status"][slots] == pcm.PAIRED) & np.all(st["masters"][slots] < of, axis=1)
        depth = -float(np.min(st["gap"][slots][st["status"][slots] == pcm.PAIRED], initial=0.0))
        record.append((depth, float(np.mean(on_coarse))))
        return out
    pcm.PairContact.step = spy
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ed.solve_explicit_dynamics_3d(m, youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1000.0,
                                          time=np.linspace(0.0, end, outputs), prescribed_displacement=pd,
                                          contact_penalty_factor=kappa,
                                          contact={("skin", "skin"): ed.SurfacePair3D()})
    finally:
        pcm.PairContact.step = orig
    depth, share = max(record)
    return dict(depth=depth, share=share, last_share=record[-1][1])


def blade(t0, squeeze=0.0, outputs=16):
    """A review's case: a blade 50 x 10 mm one element thick, its thickness t0 + 5.8 mm x/L, in 8 x 2 x 1 even
    cells, clamped at the thick end x = L; it touches nothing. squeeze: the thin end's top and bottom nodes start
    toward each other at that speed. Returns the start's refusal (or None), the largest number of formed slots
    and max |u - u_nc| over max |u_nc|, with self-contact on its whole skin."""
    m = box_mesh(0.05, 0.01, 1.0, 8, 2, 1)
    x = m.nodes
    x[:, 2] = x[:, 2]*(t0 + 0.0058*x[:, 0]/0.05)
    mesh = skin_mesh(x, m.tets)
    x = mesh.nodes
    v0 = np.zeros_like(x)
    tip = np.isclose(x[:, 0], 0.0)
    v0[tip & (x[:, 2] > 1e-12), 2] = -squeeze
    v0[tip & (x[:, 2] <= 1e-12), 2] = squeeze
    clamp = np.flatnonzero(np.isclose(x[:, 0], 0.05))
    c = np.sqrt(1e7*0.7/(1.3*0.4)/1000.0)
    try:
        r = no_false_contact(mesh, clamp, v0, end=1.5*0.05/c, outputs=outputs)
    except ValueError as exc:
        return dict(refused=str(exc), formed=None, difference=None)
    return dict(refused=None, formed=r["formed"], difference=r["difference"], warnings=r["warnings"])


# -- HO: held-out cases (registered after the review, before any run; not used to set the constants) ----------------

def cube_drop(orientation, self_contact=True, offset=(0.0013, 0.0007)):
    """HO: a 10 mm cube in 2 x 2 x 2 cells dropped at 1 m/s onto a block 30 x 30 x 10 mm in 6 x 6 x 2 cells held on
    its bottom, 0.1 mm above it at its lowest point; orientation "flat", "tilted" (3 degrees about x, then y),
    "edge" (45 degrees about x) or "corner" (45 about x, then 35.26 about y). Self-contact on one tag holding both
    skins, or the declared pair (cube skin, block top). Returns the cube's final mean z-velocity and the energy
    error over the scale."""
    from scipy.spatial.transform import Rotation
    from explicit_pair_contact_cases import join
    angles = {"flat": [], "tilted": [("x", 3.0), ("y", 3.0)], "edge": [("x", 45.0)],
              "corner": [("x", 45.0), ("y", 35.26)]}[orientation]
    cube = box_mesh(0.01, 0.01, 0.01, 2, 2, 2)
    p = cube.nodes - 0.005
    for axis, deg in angles:
        p = Rotation.from_euler(axis, deg, degrees=True).apply(p)
    p[:, 0] += 0.015 + offset[0]
    p[:, 1] += 0.015 + offset[1]
    p[:, 2] += 0.01 + 1e-4 - p[:, 2].min()
    cube = Mesh3D(p, cube.tets, tagged_faces=cube.tagged_faces)
    block = box_mesh(0.03, 0.03, 0.01, 6, 6, 2)
    mesh, (_, oc) = join((block, (0, 0, 0), "b"), (cube, (0, 0, 0), "c"))
    x = mesh.nodes
    v0 = np.zeros_like(x)
    v0[oc:, 2] = -1.0
    held = np.flatnonzero(np.isclose(x[:, 2], 0.0))
    if self_contact:
        m = skin_mesh(x, mesh.tets)
        contact = {("skin", "skin"): ed.SurfacePair3D()}
    else:
        cube_skin = np.concatenate([mesh.tagged_faces[f"c_{f}"] for f in ("x0", "x1", "y0", "y1", "z0", "z1")])
        tags = {k: v for k, v in mesh.tagged_faces.items() if k.startswith("b_")}
        tags["cube"] = cube_skin
        m = Mesh3D(x, mesh.tets, tagged_faces=tags)
        contact = {("cube", "b_z1"): ed.SurfacePair3D()}
    c = np.sqrt(1e7*0.7/(1.3*0.4)/1000.0)
    last = [None]
    orig = pcm.PairContact.step

    def spy(self, u0, u1, state, *more):
        out = orig(self, u0, u1, state, *more)
        last[0] = int(np.count_nonzero(out[0]["status"] == pcm.PAIRED))
        return out
    pcm.PairContact.step = spy
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = ed.solve_explicit_dynamics_3d(m, youngs_modulus=1e7, poisson_ratio=0.3, mass_density=1000.0,
                                              time=np.linspace(0.0, 1e-4 + 30*0.01/c, 61), initial_velocity=v0,
                                              prescribed_displacement={(int(k), j): 0.0 for k in held
                                                                       for j in range(3)},
                                              contact=contact)
    finally:
        pcm.PairContact.step = orig
    mass = ed._Body(m, 1e7, 0.3, 1000.0, None).mass
    vz = float((mass[oc:]*r.velocity[-1, oc:, 2]).sum()/mass[oc:].sum())
    return dict(vz=vz, energy=r.largest_energy_balance_error/r.energy_scale, formed_at_end=last[0])


def blade_bending(old_rule_check=False):
    """The review's blade that formed three false pairs on the first self-contact commit: the blade of blade() with
    its section symmetric about z = 0 (t = 0.25 mm + 5.8 mm x/L), E 1e6, safety_factor 0.5, to 1 ms in 61 outputs,
    v_z = (1 - x/L) - 2 sign(z) on the first two rows of nodes (x < 7 mm), clamped at x = L. Returns the largest
    number of formed slots, max |u - u_nc| over max |u_nc| and the energy error over the scale."""
    m = box_mesh(0.05, 0.01, 1.0, 8, 2, 1)
    x = m.nodes
    t = 0.00025 + 0.0058*x[:, 0]/0.05
    x[:, 2] = (x[:, 2] - 0.5)*t
    mesh = skin_mesh(x, m.tets)
    x = mesh.nodes
    v0 = np.zeros_like(x)
    v0[:, 2] = (1.0 - x[:, 0]/0.05) - 2.0*np.sign(x[:, 2])*(x[:, 0] < 0.007)
    clamp = np.flatnonzero(np.isclose(x[:, 0], 0.05))
    pd = {(int(k), c): 0.0 for k in clamp for c in range(3)}
    kw = dict(youngs_modulus=1e6, poisson_ratio=0.3, mass_density=1000.0, time=np.linspace(0.0, 1e-3, 61),
              initial_velocity=v0, prescribed_displacement=pd, safety_factor=0.5)
    seen, undo = _count_pairs()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = ed.solve_explicit_dynamics_3d(mesh, contact={("skin", "skin"): ed.SurfacePair3D()}, **kw)
    finally:
        undo()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r0 = ed.solve_explicit_dynamics_3d(mesh, **kw)
    diff = float(np.max(np.abs(r.displacement - r0.displacement))/np.max(np.abs(r0.displacement)))
    return dict(formed=seen[0], difference=diff, energy=r.largest_energy_balance_error/r.energy_scale)
