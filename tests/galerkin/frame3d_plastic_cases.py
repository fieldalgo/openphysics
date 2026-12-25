# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent checks of galerkin.frame3d.solve_frame_plastic_3d, built from the member geometry alone (no engine
stiffness): the static theorem as a linear program, the kinematic work of the mode, the yield condition at collapse
and a virtual-work check of the state at collapse. Test code only; scipy's linprog (HiGHS) is the LP solver.

Basic forces of a beam, section values on the +x̂ face (local axes): N, T, M_y(0), M_z(0), M_y(L), M_z(L); then
V_z = (M_y(L) − M_y(0))/L and V_y = −(M_z(L) − M_z(0))/L. The forces the nodes apply to the member are −(N, V_y,
V_z), −(T, M_y(0), M_z(0)) at the start and (N, V_y, V_z), (T, M_y(L), M_z(L)) at the end; nodal equilibrium
says the load on a node is the sum of the forces it applies to its members, in global axes, at every free unknown.
"""
import math

import numpy as np
from scipy.optimize import linprog

COMPONENTS = ("ux", "uy", "uz", "rx", "ry", "rz")


def axes(nodes, member):
    """Rows x̂, ŷ, ẑ (global axes) and the length, from the nodes and the orientation vector."""
    d = np.asarray(nodes[member.end], float) - np.asarray(nodes[member.start], float)
    length = float(np.linalg.norm(d))
    ex = d / length
    if member.kind == "truss":
        o = np.eye(3)[int(np.argmin(np.abs(ex)))]
    else:
        o = np.asarray(member.orientation, float)
    ey = o - (o @ ex) * ex
    ey /= np.linalg.norm(ey)
    return np.array([ex, ey, np.cross(ex, ey)]), length


def held_mask(held, n):
    out = np.zeros((n, 6), bool)
    for node, comps in (held or {}).items():
        if comps == "clamped":
            comps = COMPONENTS
        elif comps == "pinned":
            comps = COMPONENTS[:3]
        elif isinstance(comps, str):
            comps = (comps,)
        for c in comps:
            out[node, COMPONENTS.index(c)] = True
    return out


def end_loads(member_axes, length):
    """(12, 6) map of the basic forces (N, T, My0, Mz0, MyL, MzL) to the local end forces on the member."""
    t = np.zeros((12, 6))
    vy = np.array([0, 0, 0, 1, 0, -1]) / length      # V_y = (M_z(0) − M_z(L))/L
    vz = np.array([0, 0, -1, 0, 1, 0]) / length      # V_z = (M_y(L) − M_y(0))/L
    n = np.eye(6)[0]
    t[0], t[1], t[2] = -n, -vy, -vz
    t[3], t[4], t[5] = -np.eye(6)[1], -np.eye(6)[2], -np.eye(6)[3]
    t[6], t[7], t[8] = n, vy, vz
    t[9], t[10], t[11] = np.eye(6)[1], np.eye(6)[4], np.eye(6)[5]
    return t


def equilibrium(nodes, members, held, force, moment=None):
    """(B, p, rows, caps): B (rows, 6 M) maps the basic forces to the loads at the free unknowns, p the given load
    there; caps (6 M,) the bound of each basic force (inf: free; 0: released or absent)."""
    nodes = np.asarray(nodes, float)
    n, m = len(nodes), len(members)
    rotations = np.zeros(n, bool)
    for mbr in members:
        if mbr.kind == "beam":
            rotations[[mbr.start, mbr.end]] = True
    hm = held_mask(held, n)
    rows = [(a, c) for a in range(n) for c in range(6) if not hm[a, c] and (c < 3 or rotations[a])]
    index = {rc: k for k, rc in enumerate(rows)}
    b = np.zeros((len(rows), 6 * m))
    for i, mbr in enumerate(members):
        r, length = axes(nodes, mbr)
        t = end_loads(r, length)
        for e, node in enumerate((mbr.start, mbr.end)):
            for blk in range(2):
                g = r.T @ t[6 * e + 3 * blk:6 * e + 3 * blk + 3]           # (3, 6) global
                for c in range(3):
                    key = (node, 3 * blk + c)
                    if key in index:
                        b[index[key], 6 * i:6 * i + 6] += g[c]
    p = np.zeros(len(rows))
    for loads, off in ((force or {}, 0), (moment or {}, 3)):
        for node, v in loads.items():
            for c in range(3):
                if (node, off + c) in index:
                    p[index[(node, off + c)]] += v[c]
    return b, p, rows


def capacities(members, plastic_moment):
    """(6 M,) bounds of the basic forces: inf free, 0 for a released or absent one, else the capacity."""
    caps = np.full(6 * len(members), np.inf)
    for i, mbr in enumerate(members):
        cap = plastic_moment.get(i, (None, None, None))
        rel = set(mbr.released)
        if mbr.kind == "truss":
            caps[6 * i + 1:6 * i + 6] = 0.0
            continue
        if ("ux", "start") in rel or ("ux", "end") in rel:
            caps[6 * i] = 0.0
        for slot, (comp, value) in enumerate(zip(("rx", "ry", "rz"), cap)):
            if value is not None:
                if slot == 0:
                    caps[6 * i + 1] = value
                else:
                    caps[6 * i + 1 + slot] = value
                    caps[6 * i + 3 + slot] = value
        if ("rx", "start") in rel or ("rx", "end") in rel:
            caps[6 * i + 1] = 0.0
        for slot, comp in ((2, "ry"), (3, "rz")):
            if (comp, "start") in rel:
                caps[6 * i + slot] = 0.0
            if (comp, "end") in rel:
                caps[6 * i + slot + 2] = 0.0
    return caps


def lp_collapse(nodes, members, held, force, plastic_moment, moment=None):
    """``(λ_polished, λ_lp, q)``: the static theorem's largest λ by HiGHS (feasibility tolerances 1e-10), then
    polished: the active constraints set on their bounds and the rest solved with λ as a linear system."""
    b, p, _ = equilibrium(nodes, members, held, force, moment)
    caps = capacities(members, plastic_moment)
    keep = np.flatnonzero(caps > 0)
    a = b[:, keep]
    c_keep = caps[keep]
    # scale the columns (moments by the largest capacity, λ to the moment columns' size), then the rows
    ms = float(np.max(c_keep[np.isfinite(c_keep)]))
    a_full = np.hstack([a, -p[:, None]])
    col = np.linalg.norm(a_full, axis=0)
    scale = np.full(a_full.shape[1], ms)
    typical = float(np.median(col[:-1][col[:-1] > 0])) * ms
    scale[-1] = typical / col[-1]
    a_s = a_full * scale[None, :]
    rown = np.linalg.norm(a_s, axis=1)
    rown[rown == 0] = 1.0
    a_s = a_s / rown[:, None]
    bounds = [(-cv / s, cv / s) if math.isfinite(cv) else (None, None) for cv, s in zip(c_keep, scale[:-1])]
    bounds.append((0, None))
    cost = np.zeros(a_s.shape[1])
    cost[-1] = -1.0
    res = linprog(cost, A_eq=a_s, b_eq=np.zeros(a_s.shape[0]), bounds=bounds, method="highs",
                  options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10})
    assert res.status == 0, res.message
    x = res.x * scale
    lam_lp, q = float(x[-1]), x[:-1]
    finite = np.isfinite(c_keep)
    active = finite & (np.abs(q) >= c_keep * (1.0 - 1e-6))
    fixed_q = np.zeros(len(q))
    fixed_q[active] = np.sign(q[active]) * c_keep[active]
    free_cols = np.flatnonzero(~active)
    sys = np.hstack([a[:, free_cols], -p[:, None]])
    rhs = -a[:, active] @ fixed_q[active]
    sol, *_ = np.linalg.lstsq(sys, rhs, rcond=None)
    # λ is determined when no null vector of the system moves it
    _, sv, vt = np.linalg.svd(sys)
    tol = sv[0] * max(sys.shape) * np.finfo(float).eps * 1e3
    null = vt[np.concatenate([sv, np.zeros(vt.shape[0] - len(sv))]) <= tol]
    assert np.all(np.abs(null[:, -1]) < 1e-8), "the active set does not determine λ"
    assert np.linalg.norm(sys @ sol - rhs) <= 1e-9 * max(np.linalg.norm(rhs), 1.0), "inconsistent active set"
    return float(sol[-1]), lam_lp, q


def active_hinges(result):
    """{(member, end index, component index): sign} of the hinges active at collapse, replayed from the events."""
    active = {}
    for ev in result.events:
        key = (ev.member, ("start", "end").index(ev.end), ("rx", "ry", "rz").index(ev.component))
        if ev.kind == "hinge":
            active[key] = ev.sign
        else:
            active.pop(key)
    return active


def section_moment(result, key, event=-1):
    i, e, c = key
    if c == 0:
        return float(result.torsional_moment[event, i])
    return float(result.bending_moment[event, i, e, c - 1])


def kinematic(result, force, plastic_moment, moment=None):
    """(external work λ_c f·φ, Σ capacity × |θ_p| of the active hinges, smallest sign product M θ_p / largest)."""
    mode = result.mechanism
    work = sum(float(np.dot(v, mode.displacement[a])) for a, v in force.items())
    work += sum(float(np.dot(v, mode.rotation[a])) for a, v in (moment or {}).items())
    work *= result.load_factor
    internal, prods = 0.0, []
    for key, sign in active_hinges(result).items():
        cap = plastic_moment[key[0]][key[2]]
        theta = float(mode.plastic_rotation[key[0], key[1], key[2]])
        internal += cap * abs(theta)
        prods.append(section_moment(result, key) * theta)
    prods = np.array(prods)
    worst = float(np.min(prods) / np.max(np.abs(prods))) if len(prods) and np.max(np.abs(prods)) > 0 else 0.0
    return work, internal, worst


def yield_check(result, plastic_moment, members):
    """(largest |component|/capacity − 1 over every end, largest |1 − |M|/capacity| of the active hinges, smallest
    normalized M θ_p of the active hinges in the mode)."""
    over = -np.inf
    for i in range(len(members)):
        cap = plastic_moment.get(i, (None, None, None))
        for c in range(3):
            if cap[c] is None:
                continue
            ends = (0,) if c == 0 else (0, 1)
            for e in ends:
                over = max(over, abs(section_moment(result, (i, e, c))) / cap[c] - 1.0)
    at, prods = 0.0, []
    for key, sign in active_hinges(result).items():
        cap = plastic_moment[key[0]][key[2]]
        mval = section_moment(result, key)
        at = max(at, abs(abs(mval) / cap - 1.0))
        prods.append(mval * float(result.mechanism.plastic_rotation[key]))
    prods = np.array(prods)
    worst = float(np.min(prods) / np.max(np.abs(prods))) if len(prods) and np.max(np.abs(prods)) > 0 else 0.0
    return over, at, worst


def virtual_work(result, nodes, members, held, virtual, solve_frame_3d):
    """Relative gap of P*·U = Σ elastic deformation work + Σ M* θ_p at collapse, for the virtual nodal loads
    ``virtual`` = (force, moment) dicts. M* comes from solve_frame_3d of the elastic frame under P* (an equilibrium
    field); the deformation work from each member's end forces and its flexibility (EA, GJ, EI, κGA, length)."""
    vf, vm = virtual
    star = solve_frame_3d(nodes, members, held=held, force=vf, moment=vm, stations=2)
    nodes = np.asarray(nodes, float)
    lhs = sum(float(np.dot(v, result.displacement[-1, a])) for a, v in vf.items())
    lhs += sum(float(np.dot(v, result.rotation[-1, a])) for a, v in vm.items())
    elastic, plastic = 0.0, 0.0
    for i, mbr in enumerate(members):
        _, length = axes(nodes, mbr)
        sec = mbr.section
        ea = mbr.youngs_modulus * sec.cross_section_area
        n_real = 0.5 * (result.normal_force[-1, i, 0] + result.normal_force[-1, i, 1])
        elastic += n_real * float(star.normal_force[i, 0]) * length / ea
        if mbr.kind == "truss":
            continue
        g = mbr.shear_modulus
        gj = g * sec.torsion_constant
        eiy, eiz = (mbr.youngs_modulus * v for v in sec.second_moment_of_area)
        gay, gaz = (k * g * sec.cross_section_area for k in sec.shear_correction_factor)
        elastic += result.torsional_moment[-1, i] * float(star.torsional_moment[i, 0]) * length / gj
        for c, ei in ((0, eiy), (1, eiz)):
            a0, a1 = result.bending_moment[-1, i, 0, c], result.bending_moment[-1, i, 1, c]
            b0, b1 = star.bending_moment[i, 0, c], star.bending_moment[i, -1, c]
            elastic += length / 6.0 * (2 * a0 * b0 + a0 * b1 + a1 * b0 + 2 * a1 * b1) / ei
        vz, vz_s = ((result.bending_moment[-1, i, 1, 0] - result.bending_moment[-1, i, 0, 0]) / length,
                    (star.bending_moment[i, -1, 0] - star.bending_moment[i, 0, 0]) / length)
        vy, vy_s = (-(result.bending_moment[-1, i, 1, 1] - result.bending_moment[-1, i, 0, 1]) / length,
                    -(star.bending_moment[i, -1, 1] - star.bending_moment[i, 0, 1]) / length)
        elastic += length * (vy * vy_s / gay + vz * vz_s / gaz)
        for e in (0, 1):
            for c in range(3):
                theta = result.plastic_rotation[-1, i, e, c]
                if theta == 0:
                    continue
                mstar = (float(star.torsional_moment[i, 0]) if c == 0
                         else float(star.bending_moment[i, 0 if e == 0 else -1, c - 1]))
                plastic += mstar * theta
    rhs = elastic + plastic
    return abs(lhs - rhs) / abs(lhs), lhs, rhs


def random_virtual(rng, nodes, members, held):
    """Random nodal forces and moments (unit scale) at the free unknowns."""
    n = len(nodes)
    hm = held_mask(held, n)
    rotations = np.zeros(n, bool)
    for mbr in members:
        if mbr.kind == "beam":
            rotations[[mbr.start, mbr.end]] = True
    vf, vm = {}, {}
    for a in range(n):
        f = rng.standard_normal(3) * ~hm[a, :3]
        mo = rng.standard_normal(3) * ~hm[a, 3:] * rotations[a]
        if np.any(f):
            vf[a] = tuple(f)
        if np.any(mo):
            vm[a] = tuple(mo)
    return vf, vm


# ---------------------------------------------------------------------------------------------- test frames

def _members(raw, section, youngs_modulus=210e9, shear_modulus=81e9):
    from galerkin.frame3d import Member
    return [Member(a, b, section=section, youngs_modulus=youngs_modulus, shear_modulus=shear_modulus, orientation=o)
            for a, b, o in raw]


def planar_orientation(nodes, a, b):
    d = np.asarray(nodes[b], float) - np.asarray(nodes[a], float)
    d /= np.linalg.norm(d)
    return (float(-d[1]), float(d[0]), 0.0)


def two_bay_portal(section):
    """Two bays (6 m, 4 m) and two storeys (4 m, 3.5 m) in the x-y plane, beams with a midspan node, unequal M_p."""
    xs, ys = (0.0, 6.0, 10.0), (0.0, 4.0, 7.5)
    nodes, index = [], {}
    for k, y in enumerate(ys):
        for j, x in enumerate(xs):
            index[(k, j)] = len(nodes)
            nodes.append((x, y, 0.0))
    raw, caps, force = [], {}, {}
    mp = (1.0e5, 1.4e5, 0.8e5, 1.2e5, 1.6e5, 0.9e5, 1.1e5)
    for k in (1, 2):
        for j in range(3):
            a, b = index[(k - 1, j)], index[(k, j)]
            raw.append((a, b, planar_orientation(nodes, a, b)))
        for j in range(2):
            m = len(nodes)
            nodes.append(((xs[j] + xs[j + 1]) / 2, ys[k], 0.0))
            a, b = index[(k, j)], index[(k, j + 1)]
            raw += [(a, m, planar_orientation(nodes, a, m)), (m, b, planar_orientation(nodes, m, b))]
            force[m] = (0.0, -1.0e4 * (1.5 if j == 0 else 0.8), 0.0)
        force[index[(k, 0)]] = (0.4e4 * k, 0.0, 0.0)
    plastic = {i: (None, None, mp[i % len(mp)]) for i in range(len(raw))}
    held = {a: ("uz", "rx", "ry") for a in range(len(nodes))}
    for j in range(3):
        held[index[(0, j)]] = "clamped"
    return np.array(nodes), _members(raw, section), held, force, plastic


def grid(section, nx=3, ny=3, spacing=(4.0, 3.0)):
    """nx beams along x and ny along y crossing in the plane z = 0, ends clamped and pinned alternately; -z forces at
    the crossings; T_p, M_py and M_pz of each beam differ."""
    a, b = spacing
    nodes, index = [], {}
    for i in range(1, ny + 1):
        for j in range(1, nx + 1):
            index[("c", i, j)] = len(nodes)
            nodes.append((j * a, i * b, 0.0))
    ends = []
    for i in range(1, ny + 1):
        for side, x in (("w", 0.0), ("e", (nx + 1) * a)):
            index[(side, i)] = len(nodes)
            ends.append(len(nodes))
            nodes.append((x, i * b, 0.0))
    for j in range(1, nx + 1):
        for side, y in (("s", 0.0), ("n", (ny + 1) * b)):
            index[(side, j)] = len(nodes)
            ends.append(len(nodes))
            nodes.append((j * a, y, 0.0))
    held = {node: ("clamped" if k % 3 else "pinned") for k, node in enumerate(ends)}
    raw, plastic = [], {}
    beam = 0
    for i in range(1, ny + 1):
        chain = [index[("w", i)]] + [index[("c", i, j)] for j in range(1, nx + 1)] + [index[("e", i)]]
        for p, q in zip(chain[:-1], chain[1:]):
            plastic[len(raw)] = (0.4e5 + 0.1e5 * beam, 1.0e5 + 0.15e5 * beam, 2.0e5)
            raw.append((p, q, (0.0, 1.0, 0.0)))
        beam += 1
    for j in range(1, nx + 1):
        chain = [index[("s", j)]] + [index[("c", i, j)] for i in range(1, ny + 1)] + [index[("n", j)]]
        for p, q in zip(chain[:-1], chain[1:]):
            plastic[len(raw)] = (0.6e5 - 0.05e5 * beam, 1.3e5 - 0.1e5 * beam, 2.0e5)
            raw.append((p, q, (-1.0, 0.0, 0.0)))
        beam += 1
    force = {index[("c", i, j)]: (0.0, 0.0, -1.0e4 * (0.5 + 0.2 * ((i * 7 + j * 3) % 5)))
             for i in range(1, ny + 1) for j in range(1, nx + 1)}
    return np.array(nodes), _members(raw, section), held, force, plastic


def space_frame(section):
    """One storey, 2 x 1 bays, clamped feet, columns turned about z, beams with midspan nodes, 3D forces."""
    xs, ys, h = (0.0, 5.0, 9.0), (0.0, 6.0), 3.5
    nodes, index = [], {}
    for z in (0.0, h):
        for i, x in enumerate(xs):
            for j, y in enumerate(ys):
                index[(z > 0, i, j)] = len(nodes)
                nodes.append((x, y, z))
    raw, plastic, force = [], {}, {}
    turn = 0.0
    for i in range(3):
        for j in range(2):
            turn += 0.55
            plastic[len(raw)] = (0.5e5 + 0.05e5 * i, 1.2e5 - 0.1e5 * j, 0.9e5 + 0.1e5 * i)
            raw.append((index[(False, i, j)], index[(True, i, j)], (math.cos(turn), math.sin(turn), 0.0)))
    spans = [((True, i, j), (True, i + 1, j)) for i in range(2) for j in range(2)]
    spans += [((True, i, 0), (True, i, 1)) for i in range(3)]
    for k, (pa, pb) in enumerate(spans):
        a, b = index[pa], index[pb]
        m = len(nodes)
        nodes.append(tuple((np.array(nodes[a]) + np.array(nodes[b])) / 2))
        cap = (0.6e5 + 0.03e5 * k, 1.5e5 - 0.05e5 * k, 1.0e5 + 0.04e5 * k)
        for p, q in ((a, m), (m, b)):
            plastic[len(raw)] = cap
            raw.append((p, q, (0.0, 0.0, 1.0)))
        force[m] = (0.1e4 * (k % 3 - 1), 0.05e4 * (k % 2), -1.0e4 * (1.0 + 0.2 * k))
    for i in range(3):
        for j in range(2):
            force[index[(True, i, j)]] = (0.3e4 + 0.1e4 * i, -0.2e4 + 0.15e4 * j, -0.5e4)
    held = {index[(False, i, j)]: "clamped" for i in range(3) for j in range(2)}
    return np.array(nodes), _members(raw, section), held, force, plastic


def pitched_portal(section, rise=2.0, h_load=0.6e4):
    """Span 12 m, eaves 4 m, rafters with a node at midlength, M_p of the columns 1.2 x the rafters'."""
    nodes = np.array([(0.0, 0.0, 0.0), (0.0, 4.0, 0.0), (3.0, 4.0 + rise / 2, 0.0), (6.0, 4.0 + rise, 0.0),
                      (9.0, 4.0 + rise / 2, 0.0), (12.0, 4.0, 0.0), (12.0, 0.0, 0.0)])
    raw = [(a, a + 1, planar_orientation(nodes, a, a + 1)) for a in range(6)]
    plastic = {i: (None, None, 1.2e5 if i in (0, 5) else 1.0e5) for i in range(6)}
    held = {a: ("uz", "rx", "ry") for a in range(7)}
    held[0] = held[6] = "clamped"
    force = {1: (h_load, 0.0, 0.0), 2: (0.0, -1.0e4, 0.0), 3: (0.0, -1.0e4, 0.0), 4: (0.0, -1.0e4, 0.0)}
    return nodes, _members(raw, section), held, force, plastic


def frame_from_data(data):
    """(nodes, members, held, force, plastic) of a frame record (the generator's plain data)."""
    from galerkin.frame3d import Member, i_section, rectangle_section
    members, plastic = [], {}
    for k, m in enumerate(data["members"]):
        s = dict(m["section"])
        kind = s.pop("kind")
        sec = i_section(poisson_ratio=0.3, **s) if kind == "i" else rectangle_section(poisson_ratio=0.3, **s)
        members.append(Member(m["start"], m["end"], section=sec, youngs_modulus=210e9, shear_modulus=81e9,
                              orientation=tuple(m["orientation"])))
        plastic[k] = tuple(m["capacity"])
    held = {int(a): (v if isinstance(v, str) else tuple(v)) for a, v in data["held"].items()}
    force = {int(a): tuple(v) for a, v in data["force"].items()}
    return np.array(data["nodes"], float), members, held, force, plastic


def review_frame(data):
    """(nodes, members, kwargs, lp_force) of a frame of tests/galerkin/data/frame3d_plastic_review_frames.json:
    members of odd index are I sections, of even index rectangles; line_members carry (0, 0, −3e3) N/m in global
    axes; lp_force adds q L/2 of each line load to its end nodes (the statics of the LP, whose end moments are
    unknowns)."""
    from galerkin.frame3d import Member, i_section, rectangle_section
    nodes = np.array(data["nodes"], float)
    rect = rectangle_section(width=0.1, height=0.2, poisson_ratio=0.3)
    i_sec = i_section(height=0.3, flange_width=0.15, flange_thickness=0.012, web_thickness=0.008, poisson_ratio=0.3)
    members = [Member(a, b, section=i_sec if k % 2 else rect, youngs_modulus=210e9, shear_modulus=81e9,
                      orientation=tuple(o)) for k, ((a, b), o) in enumerate(zip(data["members"], data["orientation"]))]
    plastic = {k: tuple(c) for k, c in enumerate(data["plastic_moment"]) if any(v is not None for v in c)}
    held = {int(a): v for a, v in data["held"].items()}
    force = {int(a): tuple(v) for a, v in data["force"].items()}
    q = np.array([0.0, 0.0, -3e3])
    kwargs = {"held": held, "force": force, "plastic_moment": plastic}
    lp_force = {a: np.array(v) for a, v in force.items()}
    if data["line_members"]:
        kwargs["line_force_density"] = {int(k): tuple(q) for k in data["line_members"]}
        for k in data["line_members"]:
            a, b = data["members"][k]
            half = q * float(np.linalg.norm(nodes[b] - nodes[a])) / 2
            for node in (a, b):
                lp_force[node] = lp_force.get(node, np.zeros(3)) + half
    return nodes, members, kwargs, {a: tuple(v) for a, v in lp_force.items()}
