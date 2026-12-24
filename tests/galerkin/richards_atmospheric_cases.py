# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The cases of the atmospheric boundary and the water level of galerkin.richards (test_richards_atmospheric.py and
the slow cases in test_richards_convergence.py), and the checks they share.

The Gardner column G (alpha 1 1/m, Ks 1e-5 m/s, theta 0.06-0.40, bottom h = 0, top one atmospheric tag), the dam D
(2 x 1 m, levels 1.0 and 0.2 m, Gardner theta 0.05-0.40) and the closed forms (G2)-(G4) of the registration's
section 7 and 8. The checks AM2 and AM3 assemble the residual themselves (P1, lumped storage, the element K the mean
of its nodal K), from the soils of richards_references.py; they do not call the engine's assembly.
"""
import math

import numpy as np
from scipy.optimize import brentq

import richards_cases as rc
import richards_references as rr
from galerkin.mesh import rectangle_mesh
from galerkin.richards import AtmosphericBoundary, ExponentialGardner, solve_richards, solve_steady_richards

DOWN = (0.0, -1.0)
KS = 1e-5
G_SOIL = ExponentialGardner(residual_water_content=0.06, saturated_water_content=0.40, gardner_alpha=1.0,
                            saturated_hydraulic_conductivity=KS)
G_REF = rr.GardnerSoil(0.06, 0.40, 1.0, KS)
UNIT = (0.40 - 0.06) / (1.0 * KS)             # 34000 s, the time unit of G
CELIA_KS = 9.22e-5
HEAD_TOLERANCE = 1e-8
TOL_H = 10 * HEAD_TOLERANCE
EPS = np.finfo(float).eps


def emax(length, alpha=1.0):
    """(G3) E_max/Ks = 1/(e^(alpha L) - 1): the largest steady evaporation from a water table at depth L."""
    return 1.0 / math.expm1(alpha * length)


def g2_head(z, estar, alpha=1.0):
    """(G2) the steady head under the upward flux E* Ks above a water table at z = 0."""
    return np.log((1.0 + estar) * np.exp(-alpha * np.asarray(z)) - estar) / alpha


def g4_rate(length, critical, alpha=1.0):
    """(G4) the steady evaporation E/Ks with the surface held at the critical head."""
    return -math.expm1(alpha * (critical + length)) / math.expm1(alpha * length)


def order(e1, e2, ratio=2.0):
    return math.log(e1 / e2) / math.log(ratio)


def atm(q, critical=None, ponding=None):
    return AtmosphericBoundary(potential_inward_volumetric_flux=q, critical_pressure_head=critical,
                               ponding_pressure_head=ponding)


def gardner_d(alpha, ks=KS):
    return ExponentialGardner(residual_water_content=0.05, saturated_water_content=0.40, gardner_alpha=alpha,
                              saturated_hydraulic_conductivity=ks)


# -- the column G ------------------------------------------------------------------------------------------------

def steady_column(length, nz, q, critical=None, ponding=None, iteration_limit=100):
    mesh = rc.strip(length, nz)
    r = solve_steady_richards(mesh, soil=G_SOIL, gravity_direction=DOWN, prescribed_pressure_head={"bottom": 0.0},
                              atmospheric_boundary={"top": atm(q, critical, ponding)},
                              initial_pressure_head=-mesh.nodes[:, 1], iteration_limit=iteration_limit)
    return mesh, r


def column_run(nz, per_unit, units, q, critical=None, solver="newton", initial=None, length=2.0):
    """G under the potential q from t = 0, nz cells, dt = 1/per_unit unit, to ``units`` units; h0 = -z or given."""
    mesh = rc.strip(length, nz)
    t = UNIT * np.arange(int(round(units * per_unit)) + 1) / per_unit
    h0 = -mesh.nodes[:, 1] if initial is None else initial
    r = solve_richards(mesh, soil=G_SOIL, gravity_direction=DOWN, time=t, initial_pressure_head=h0,
                       prescribed_pressure_head={"bottom": 0.0}, atmospheric_boundary={"top": atm(q, critical)},
                       nonlinear_solver=solver)
    return mesh, r


def forced_run(nz, per_unit, steps, q, solver="newton"):
    """The same column under the plain inward flux q (the forced potential) for ``steps`` steps."""
    mesh = rc.strip(2.0, nz)
    t = UNIT * np.arange(steps + 1) / per_unit
    return solve_richards(mesh, soil=G_SOIL, gravity_direction=DOWN, time=t, initial_pressure_head=-mesh.nodes[:, 1],
                          prescribed_pressure_head={"bottom": 0.0}, inward_volumetric_flux={"top": q},
                          nonlinear_solver=solver)


def series_root(q, target, low=0.1, high=0.3, length=2.0):
    """The time (units) at which Kr at the surface of the Srivastava-Yeh column reaches ``target`` (the series of
    the engine tests' references, 400 terms)."""
    column = rr.SrivastavaYehColumn(G_REF, length, 0.0, q)

    def gap(T):
        return float(column.relative_conductivity(np.array([length]), T * UNIT)[0]) - target
    return brentq(gap, low, high, xtol=1e-14, rtol=1e-14)


def first_switches(result, tag="top"):
    """{node position: first step whose state differs from the initial one} of an atmospheric tag."""
    st = np.asarray(result.atmospheric_state[tag])
    out = {}
    for j in range(st.shape[1]):
        changed = np.nonzero(st[:, j] != st[0, j])[0]
        out[j] = int(changed[0]) if len(changed) else None
    return out


def crossing_time(forced, node, limit, sign):
    """The time (units) at which the forced run's head at ``node`` crosses ``limit``, linear between steps."""
    h = np.asarray(forced.pressure_head)[:, node]
    t = np.asarray(forced.time)
    k = int(np.nonzero(sign * (h - limit) > 0)[0][0])
    return (t[k - 1] + (limit - h[k - 1]) / (h[k] - h[k - 1]) * (t[k] - t[k - 1])) / UNIT


# -- the dam D -------------------------------------------------------------------------------------------------

def level_dam(alpha, nx=80, ny=40, rain=None, length=2.0, height=1.0, upstream=1.0, downstream=0.2, ks=KS,
              angle=0.0):
    """D steady: levels left and right, the top atmospheric with ``rain`` (None: no top tag)."""
    mesh = rectangle_mesh(length, height, nx, ny)
    g = DOWN
    if angle:
        mesh, g = rc.rotated(mesh, angle)
    extra = {} if rain is None else {"atmospheric_boundary": {"top": atm(rain)}}
    r = solve_steady_richards(mesh, soil=gardner_d(alpha, ks), gravity_direction=g,
                              water_level_elevation={"left": upstream, "right": downstream}, **extra)
    return mesh, r


def exit_height(mesh, result, x):
    """The highest active seepage node of the water-level tag 'right' (the face x), or None."""
    nodes = np.asarray(result.seepage_nodes["right"])
    active = np.asarray(result.seepage_active["right"], dtype=bool)
    face = [n for n, a in zip(nodes.tolist(), active.tolist()) if a and np.isclose(mesh.nodes[n, 0], x)]
    return max((float(mesh.nodes[n, 1]) for n in face), default=None)


def kirchhoff_discharge(mesh, h, alpha, length, ks=KS):
    soil = rr.GardnerSoil(0.05, 0.40, alpha, ks)
    out = []
    for x in (0.0, length):
        face = np.nonzero(np.isclose(mesh.nodes[:, 0], x))[0]
        face = face[np.argsort(mesh.nodes[face, 1])]
        out.append(np.trapezoid(soil.kirchhoff_potential(h[face]), mesh.nodes[face, 1]))
    return (out[0] - out[1]) / length


class Pulse:
    """Rain 0.5 Ks for 2 h, then 0, with its exact integral (AS3)."""
    rate, end = 0.5 * KS, 7200.0

    def integral(self, points, normals, t0, t1):
        return np.full(len(points), self.rate * max(0.0, min(t1, self.end) - min(t0, self.end)))


# -- the test's own assembly (AM2, AM3) --------------------------------------------------------------------------

class Assembly:
    """The residual R_i of the P1 lumped scheme, assembled here: sum_e K_e (k^e h - g^e)_i + m_i (W_i - W_i^old)/dt
    - b_i, with K_e the mean of the element's nodal K, and the rows' absolute size A of the stopping floor."""

    def __init__(self, mesh, soil, gravity):
        self.mesh, self.soil = mesh, soil
        self.nodes = np.asarray(mesh.nodes, dtype=float)
        self.tris = np.asarray(mesh.triangles, dtype=int)
        self.g = np.asarray(gravity, dtype=float)
        p = self.nodes[self.tris]
        d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
        det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
        self.area = 0.5 * np.abs(det)
        # gradients of the barycentric functions
        grad = np.empty((len(self.tris), 3, 2))
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            grad[:, i, 0] = (p[:, j, 1] - p[:, k, 1]) / det
            grad[:, i, 1] = (p[:, k, 0] - p[:, j, 0]) / det
        self.stiff = self.area[:, None, None] * np.einsum("tid,tjd->tij", grad, grad)
        self.gload = self.area[:, None] * np.einsum("tid,d->ti", grad, self.g)
        self.mass = np.bincount(self.tris.ravel(), weights=np.repeat(self.area / 3.0, 3), minlength=len(self.nodes))
        self.z = -(self.nodes @ self.g)

    def scatter(self, local):
        return np.bincount(self.tris.ravel(), weights=np.asarray(local).ravel(), minlength=len(self.nodes))

    def edge_load(self, tag, q):
        """(N,) nodal load of a constant inward flux q (m/s) on the tag's edges: q x length / 2 at each end."""
        edges = np.asarray(self.mesh.boundary_edges[tag], dtype=int)
        length = np.linalg.norm(self.nodes[edges[:, 1]] - self.nodes[edges[:, 0]], axis=1)
        out = np.zeros(len(self.nodes))
        np.add.at(out, edges[:, 0], q * length / 2)
        np.add.at(out, edges[:, 1], q * length / 2)
        return out

    def residual(self, h, h_old=None, dt=None, load=0.0):
        K = self.soil.conductivity(h)[self.tris].mean(axis=1)
        e = np.einsum("tij,tj->ti", self.stiff, h[self.tris]) - self.gload
        R = self.scatter(K[:, None] * e) - load
        conduction = self.scatter(K[:, None] * np.einsum("tij,tj->ti", np.abs(self.stiff), np.abs(h[self.tris])))
        gravity = np.abs(self.scatter(K[:, None] * self.gload))
        if dt is None:
            return R, conduction + gravity
        W, W_old = self.soil.water_content(h), self.soil.water_content(h_old)
        R = R + self.mass * (W - W_old) / dt
        return R, dt * (conduction + gravity) + self.mass * np.abs(W)

    def stored(self, h):
        return float(np.sum(self.mass * self.soil.water_content(h)))


def held_mask(result, k, mesh, fixed=()):
    """(N,) bool of the rows held at instant k (index or None when steady): ``fixed`` nodes (prescribed heads),
    water-level held nodes, active seepage nodes and ponded or limited atmospheric nodes."""
    n = len(mesh.nodes)
    mask = np.zeros(n, dtype=bool)
    mask[list(fixed)] = True

    def at(a):
        a = np.asarray(a)
        return a if k is None else a[k]
    for tag, nodes in result.water_level_nodes.items():
        mask[np.asarray(nodes)[at(result.water_level_held[tag])]] = True
    for tag, nodes in result.seepage_nodes.items():
        mask[np.asarray(nodes)[at(result.seepage_active[tag]).astype(bool)]] = True
    for tag, nodes in result.atmospheric_nodes.items():
        mask[np.asarray(nodes)[at(result.atmospheric_state[tag]) != 0]] = True
    return mask


def rate_bound(result, k, assembly, h, A, free, residual_tolerance=1e-10):
    """rb of the switching rule, from the result's rates and the test's own A: max(residual_tolerance x S,
    100 eps x A over the free rows) / dt, S = |dW| + dt (sum |tag rate| + sum over atmospheric tags of |runoff| +
    |unmet|) (steady: without dW and dt)."""
    def at(v):
        return float(np.asarray(v) if k is None else np.asarray(v)[k])
    rates = sum(abs(at(v)) for v in result.outward_flow_rate_per_depth.values())
    extra = sum(abs(at(result.runoff_rate_per_depth[t])) + abs(at(result.unmet_evaporation_rate_per_depth[t]))
                for t in result.atmospheric_nodes)
    floor = 100.0 * EPS * float(np.sum(A[free]))
    if k is None:
        return max(residual_tolerance * (rates + extra), floor)
    dt = float(result.time[k] - result.time[k - 1])
    dW = assembly.stored(h[k]) - assembly.stored(h[k - 1])
    return max(residual_tolerance * (abs(dW) + dt * (rates + extra)), floor) / dt


def complementarity(result, mesh, soil, gravity, loads, fixed=(), limits=None):
    """AM3 (2.3 (7)) at every node and instant, from the test's own assembly: the largest violation of each
    inequality (<= 0 holds; the head entries are |h - limit|, 0 holds). ``loads(k)`` gives (b, other load) for
    instant k (None when steady); ``limits``: {tag: (h_crit, h_pond)}. Instants solved in substeps are skipped and
    counted (``skipped``)."""
    asm = Assembly(mesh, soil, gravity)
    worst = {"flux_upper": -np.inf, "flux_lower": -np.inf, "ponded_head": 0.0, "ponded_rate": -np.inf,
             "limited_head": 0.0, "limited_rate": -np.inf, "limited_b": -np.inf, "seep_inactive": -np.inf,
             "seep_active_head": 0.0, "seep_rate": -np.inf, "skipped": 0}
    steady = not hasattr(result, "time")
    H = np.asarray(result.pressure_head)
    instants = [None] if steady else range(1, len(result.time))
    for k in instants:
        if not steady and int(result.substeps[k]) > 1:
            worst["skipped"] += 1
            continue
        b, other = loads(k)
        if steady:
            h = H
            R, A = asm.residual(h, load=b + other)
        else:
            h = H[k]
            R, A = asm.residual(h, H[k - 1], float(result.time[k] - result.time[k - 1]), load=b + other)
        free = ~held_mask(result, k, mesh, fixed)
        rb = rate_bound(result, k, asm, H, A, free)
        for tag, nodes in result.atmospheric_nodes.items():
            nodes = np.asarray(nodes)
            s = np.asarray(result.atmospheric_state[tag])
            s = s if steady else s[k]
            crit, pond = limits[tag]
            held = np.zeros(len(nodes), dtype=bool)
            for ltag, lnodes in result.water_level_nodes.items():
                lh = np.asarray(result.water_level_held[ltag])
                lh = lh if steady else lh[k]
                held |= np.isin(nodes, np.asarray(lnodes)[lh])
            f, po, li = nodes[(s == 0) & ~held], nodes[s == 1], nodes[s == -1]
            if len(f):
                worst["flux_upper"] = max(worst["flux_upper"], float(np.max(h[f] - pond - TOL_H)))
                neg = f[b[f] < 0]
                if len(neg):
                    worst["flux_lower"] = max(worst["flux_lower"], float(np.max(crit - TOL_H - h[neg])))
            if len(po):
                worst["ponded_head"] = max(worst["ponded_head"], float(np.max(np.abs(h[po] - pond))))
                worst["ponded_rate"] = max(worst["ponded_rate"], float(np.max((R[po] - 10 * rb) / rb)))
            if len(li):
                worst["limited_head"] = max(worst["limited_head"], float(np.max(np.abs(h[li] - crit))))
                worst["limited_rate"] = max(worst["limited_rate"], float(np.max((-10 * rb - R[li]) / rb)))
                worst["limited_b"] = max(worst["limited_b"], float(np.max(b[li])))
        for tag, nodes in result.seepage_nodes.items():
            nodes = np.asarray(nodes)
            a = np.asarray(result.seepage_active[tag], dtype=bool)
            a = a if steady else a[k]
            free_nodes = nodes[free[nodes]]
            if len(free_nodes):
                worst["seep_inactive"] = max(worst["seep_inactive"], float(np.max(h[free_nodes] - TOL_H)))
            act = nodes[a]
            if len(act):
                worst["seep_active_head"] = max(worst["seep_active_head"], float(np.max(np.abs(h[act]))))
                worst["seep_rate"] = max(worst["seep_rate"], float(np.max((R[act] - 10 * rb) / rb)))
    return worst


def assert_complementarity(worst):
    """Each inequality of 2.3 (7) as written: the ponded and limited heads exact, every margin <= 0, b < 0 where
    limited, no instant skipped."""
    assert worst["ponded_head"] == 0.0 and worst["limited_head"] == 0.0 and worst["seep_active_head"] == 0.0, worst
    for key in ("flux_upper", "flux_lower", "ponded_rate", "limited_rate", "seep_inactive", "seep_rate"):
        assert worst[key] <= 0.0, (key, worst)
    assert worst["limited_b"] < 0.0 or worst["limited_b"] == -np.inf, worst
    assert worst["skipped"] == 0, worst


def surface_balance(result, mesh, soil, gravity, loads, fixed=(), potential_exact=None):
    """AM2 per step from the test's own assembly: |dW - dt (sum potential - sum runoff + sum unmet + other inflows)|
    over the step scale |dW| + dt (sum |potential| + |runoff| + |unmet| + |other|), with every term from the
    assembly of the step's end state (runoff -R_i at ponded, unmet R_i at limited, other inflows R_i at held rows
    and the other loads; ``fixed``, the prescribed-head nodes); and the largest relative difference of the engine's
    potential from ``potential_exact(k)`` ({tag: rate}), if given. Returns (worst balance, worst potential)."""
    asm = Assembly(mesh, soil, gravity)
    H = np.asarray(result.pressure_head)
    worst = worst_potential = 0.0
    for k in range(1, len(result.time)):
        dt = float(result.time[k] - result.time[k - 1])
        b, other = loads(k)
        R, _ = asm.residual(H[k], H[k - 1], dt, load=b + other)
        held = held_mask(result, k, mesh, fixed)
        potential = runoff = unmet = 0.0
        atm_nodes = set()
        for tag, nodes in result.atmospheric_nodes.items():
            nodes = np.asarray(nodes)
            s = np.asarray(result.atmospheric_state[tag])[k]
            runoff += float(np.sum(-R[nodes[s == 1]]))
            unmet += float(np.sum(R[nodes[s == -1]]))
            atm_nodes |= set(nodes[s != 0].tolist())
        potential = float(np.sum(b))
        rows = [n for n in np.nonzero(held)[0].tolist() if n not in atm_nodes]
        reaction = float(np.sum(R[rows]))
        inflow = potential - runoff + unmet + reaction + float(np.sum(other))
        dW = asm.stored(H[k]) - asm.stored(H[k - 1])
        scale = abs(dW) + dt * (abs(potential) + abs(runoff) + abs(unmet) + float(np.sum(np.abs(R[rows])))
                                + float(np.sum(np.abs(other))))
        worst = max(worst, abs(dW - dt * inflow) / scale if scale > 0 else 0.0)
        if potential_exact is not None:
            for tag, exact in potential_exact(k).items():
                got = float(result.potential_inflow_rate_per_depth[tag][k])
                worst_potential = max(worst_potential, abs(got - exact) / abs(exact) if exact else abs(got))
    return worst, worst_potential


def m1(result):
    return float(np.max(np.abs(result.mass_balance_residual)))


def m2(result):
    """|W_end - W_0 - sum dt x net inflow| / sum dt x (sum of |tag rate| + |runoff| + |unmet|) (2.7)."""
    dt = np.diff(result.time)
    rates = np.array([np.asarray(v)[1:] for v in result.outward_flow_rate_per_depth.values()])
    extra = sum(np.abs(np.asarray(result.runoff_rate_per_depth[t])[1:])
                + np.abs(np.asarray(result.unmet_evaporation_rate_per_depth[t])[1:])
                for t in result.atmospheric_nodes)
    exchanged = float(np.sum(dt * (np.abs(rates).sum(axis=0) + extra)))
    w = np.asarray(result.stored_water_per_depth)
    return abs(w[-1] - w[0] + math.fsum(dt * rates.sum(axis=0))) / exchanged


def column_loads(mesh, q_of_step):
    """loads(k) for a column whose only load is the top atmospheric tag with the step's mean potential q."""
    asm = Assembly(mesh, G_REF, DOWN)
    zero = np.zeros(len(mesh.nodes))

    def loads(k):
        return asm.edge_load("top", q_of_step(k)), zero
    return loads


# -- the checks of AE4 and AP1, shared by the default gates and the slow Picard runs --------------------------------

L = 2.0
E = emax(L)                         # 0.156518 Ks
COLUMN_LIMITS = {"top": (-150.0, 0.0)}


def report(record_property, key, value):
    record_property(key, value)
    print(key, value)


def ae4_marks_error(mesh, r, per_unit):
    column = rr.SrivastavaYehColumn(G_REF, L, 0.0, -2 * E * KS)
    z = mesh.nodes[:, 1]
    worst = 0.0
    for mark in np.round(np.arange(1, 11) * 0.01, 4):
        k = int(round(mark * per_unit))
        worst = max(worst, float(np.max(np.abs(np.asarray(r.pressure_head)[k] - column.pressure_head(z, r.time[k])))))
    return worst


def ae4_switch(mesh, r, per_unit, solver="newton"):
    """(first step, its forced crossing t_d, lag of the other nodes in units) and the per-node checks of (c)."""
    first = first_switches(r)
    nodes = np.asarray(r.atmospheric_nodes["top"])
    steps = [first[j] for j in range(len(nodes))]
    assert all(s is not None for s in steps)
    j0 = int(np.argmin(steps))
    forced = forced_run(len(mesh.nodes) // 2 - 1, per_unit, max(steps) + 3, -2 * E * KS, solver)
    td = crossing_time(forced, nodes[j0], -5.0, -1)
    t = np.asarray(r.time) / UNIT
    assert t[steps[j0] - 1] < td <= t[steps[j0]]                                       # (b) the first node
    lag = (max(steps) - min(steps)) / per_unit
    assert lag <= 0.03                                                                 # the others within 0.03
    st = np.asarray(r.atmospheric_state["top"])
    H = np.asarray(r.pressure_head)
    for j, n in enumerate(nodes.tolist()):                                             # (c) per node
        assert int(np.sum(st[1:, j] != st[:-1, j])) == 1 and st[-1, j] == -1
        assert np.all(H[steps[j]:, n] == -5.0)
    return steps[j0], td, lag


def ae4_checks(mesh, r, per_unit, record_property, key):
    loads = column_loads(mesh, lambda k: -2 * E * KS)
    bottom = np.nonzero(np.isclose(mesh.nodes[:, 1], 0.0))[0]
    worst = complementarity(r, mesh, G_REF, DOWN, loads, bottom, {"top": (-5.0, 0.0)})
    assert_complementarity(worst)                                                   # AM3
    balance, _ = surface_balance(r, mesh, G_REF, DOWN, loads, bottom)
    assert m1(r) <= 1e-9 and m2(r) <= 1e-9 and balance <= 1e-9                   # (g), AM1, AM2
    report(record_property, key, {"m1": m1(r), "m2": m2(r), "am2": balance,
                                  "passes_max": int(np.max(r.seepage_passes)), "iterations_max":
                                  int(np.max(r.iterations)), "substeps_max": int(np.max(r.substeps))})


def ae4_branches(mesh, r, per_unit, record_property, key):
    """(e) rain 0.1 Ks and (f) -0.1 E_max from the state at the end of ``r``: every limited node is flux from the
    first step after."""
    for label, q in (("e", 0.1 * KS), ("f", -0.1 * E * KS)):
        m2_, r2 = column_run(len(mesh.nodes) // 2 - 1, per_unit, 10 / per_unit, q, critical=-5.0,
                                initial=np.asarray(r.pressure_head)[-1])
        st = np.asarray(r2.atmospheric_state["top"])
        assert np.all(st[0] == -1) and np.all(st[1:] == 0), (label, st[:3])
        report(record_property, f"{key}_{label}", {"passes": [int(v) for v in r2.seepage_passes[1:4]],
                                                   "m1": m1(r2)})


def ap1_checks(mesh, r, per_unit, record_property, key, solver="newton"):
    first = first_switches(r)
    nodes = np.asarray(r.atmospheric_nodes["top"])
    steps = [first[j] for j in range(len(nodes))]
    assert len(set(steps)) == 1 and steps[0] is not None
    step = steps[0]
    forced = forced_run(len(mesh.nodes) // 2 - 1, per_unit, step + 3, 2 * KS, solver)
    t = np.asarray(r.time) / UNIT
    tds = [crossing_time(forced, n, 0.0, 1) for n in nodes.tolist()]
    assert all(t[step - 1] < td <= t[step] for td in tds)                              # (a)
    H = np.asarray(r.pressure_head)
    assert np.all(H[step:][:, nodes] == 0.0)                                           # (b) h_top = 0 exactly
    st = np.asarray(r.atmospheric_state["top"])
    assert np.all(st[step:] == 1)
    loads = column_loads(mesh, lambda k: 2 * KS)
    bottom = np.nonzero(np.isclose(mesh.nodes[:, 1], 0.0))[0]
    worst = complementarity(r, mesh, G_REF, DOWN, loads, bottom, COLUMN_LIMITS)
    assert_complementarity(worst)                                                   # (b) runoff >= -10 rb, AM3
    balance, _ = surface_balance(r, mesh, G_REF, DOWN, loads, bottom)
    assert m1(r) <= 1e-9 and m2(r) <= 1e-9 and balance <= 1e-9
    assert r.warnings == ()
    report(record_property, key, {"step": step, "t_d": tds, "m1": m1(r), "m2": m2(r), "am2": balance,
                                  "ponded_rate_margin": worst["ponded_rate"],
                                  "iterations_max": int(np.max(r.iterations)),
                                  "passes_max": int(np.max(r.seepage_passes))})
    return float(np.mean(tds))
