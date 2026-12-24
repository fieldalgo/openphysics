# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered cases of the 3D phase-change engine (galerkin.phase_change3d), shared by
tests/galerkin/test_phase_change3d.py and studies/phase_change3d_heavy.py.

Each builder returns the inputs of one registered case; each ``*_run`` solves it and returns its measured quantities.
The references are independent of the engine: the Neumann similarity solutions of tests/galerkin/test_phase_change.py
and test_phase_change_regions.py, a front-fixing Chebyshev solution of the freezing sphere (the registration's code,
NumPy/SciPy only), and the stored 0D recursions of tests/galerkin/phase_change3d_zero_d.json (written by
studies/phase_change3d_reference_zero_d.py).
"""
import functools
import json
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import BarycentricInterpolator
from scipy.optimize import brentq
from scipy.special import erf
from scipy.integrate import solve_ivp

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.phase_change3d import solve_phase_change_heat_3d

import test_phase_change as single
import test_phase_change_regions as twod_regions

HERE = Path(__file__).resolve().parent
TM = single.TM


def lumped_weights(mesh, select=None):
    """sum of V/4 per node over the (selected) tetrahedra, from the vertex coordinates (independent of the engine)."""
    tets = mesh.tets if select is None else mesh.tets[select]
    p = mesh.nodes[tets]
    vol = np.abs(np.einsum("ti,ti->t", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6.0
    return np.bincount(tets.ravel(), weights=np.repeat(vol / 4.0, 4), minlength=mesh.num_nodes)


def with_regions(mesh, index, names):
    return Mesh3D(mesh.nodes, mesh.tets, mesh.boundary, regions=np.asarray(index, dtype=int), region_names=names,
                  tagged_faces=mesh.tagged_faces)


def rel(a, b):
    """max|a - b| / (max b - min b), the registration's rel(X, Y)."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b)) / np.ptp(b))


def material(ks, cs, kl, cl, latent, solidus, liquidus):
    return {"thermal_conductivity": {"solid": ks, "liquid": kl},
            "volumetric_heat_capacity": {"solid": cs, "liquid": cl}, "volumetric_latent_heat": latent,
            "solidus_temperature": solidus, "liquidus_temperature": liquidus}


# ---- A: reductions ------------------------------------------------------------------------------------------------

A_INERT = {"thermal_conductivity": 2.0, "volumetric_heat_capacity": 3.0}
#: 10 unequal steps (the registration fixes their count and that they are unequal, not their sizes)
A_TIMES = np.concatenate([[0.0], np.cumsum(0.02 * 1.3 ** np.arange(10))])


def a1_inputs(radiation=False):
    """A1 (A3 with radiation): box_mesh(1,1,1,6,6,6), x0 at 300 K, convection on x1 (h 10, 280 K), 50 W/m^2 into y0,
    1e3 W/m^3; A3 adds radiation on z1 (0.8, 250 K) and starts at 300 + 100 x (300 to 400 K)."""
    mesh = box_mesh(1.0, 1.0, 1.0, 6, 6, 6)
    x = mesh.nodes[:, 0]
    T0 = 300.0 + 100.0 * x if radiation else np.full(mesh.num_nodes, 300.0)
    fixed = {int(i): 300.0 for i in mesh.boundary["x0"]}
    common = dict(time=A_TIMES, initial_temperature=T0, prescribed_temperature=fixed, heat_source_density=1e3,
                  inward_heat_flux={"y0": 50.0}, convection={"x1": (10.0, 280.0)})
    if radiation:
        common["radiation"] = {"z1": (0.8, 250.0)}
    return mesh, common


def dense_backward_euler(mesh, common, k=2.0, c=3.0):
    """An independent lumped backward Euler: own barycentric-gradient stiffness, V/4 weights, h A/12 (1 + delta)
    face mass, q A/3 loads, numpy.linalg.solve on the free block (dense)."""
    n = mesh.num_nodes
    K = np.zeros((n, n))
    w = np.zeros(n)
    for tet in mesh.tets:
        p = mesh.nodes[tet]
        A = np.c_[np.ones(4), p]
        grads = np.linalg.inv(A)[1:, :]                      # (3, 4)
        V = abs(np.linalg.det(A)) / 6.0
        K[np.ix_(tet, tet)] += k * V * grads.T @ grads
        w[tet] += V / 4.0
    H = np.zeros((n, n))
    b = np.zeros(n)

    def faces(tag):
        f = mesh.tagged_faces[tag]
        p = mesh.nodes[f]
        return f, 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    for tag, (h, Ta) in common["convection"].items():
        f, area = faces(tag)
        for tri, a in zip(f, area):
            H[np.ix_(tri, tri)] += h * a / 12.0 * (np.ones((3, 3)) + np.eye(3))
            b[tri] += h * Ta * a / 3.0
    for tag, q in common["inward_heat_flux"].items():
        f, area = faces(tag)
        for tri, a in zip(f, area):
            b[tri] += q * a / 3.0
    b += common["heat_source_density"] * w
    fixed = np.array(sorted(common["prescribed_temperature"]))
    free = np.setdiff1d(np.arange(n), fixed)
    T = np.array(common["initial_temperature"], dtype=float)
    out = [T.copy()]
    for dt in np.diff(common["time"]):
        A = np.diag(c * w / dt) + K + H
        rhs = c * w / dt * T + b
        Tn = T.copy()
        Tn[fixed] = [common["prescribed_temperature"][i] for i in fixed]
        rhs_f = rhs[free] - A[np.ix_(free, fixed)] @ Tn[fixed]
        Tn[free] = np.linalg.solve(A[np.ix_(free, free)], rhs_f)
        T = Tn
        out.append(T.copy())
    return np.array(out)


A4_MATERIAL = material(2.0, 1.5, 1.0, 1.0, 10.0, TM, TM)


def a4_run(width):
    """A4: insulated box_mesh(1,1,1,4,4,4), uniform source from 263.15 K (H = -15) to H = 29 in 60 steps of 1/60 s."""
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    mat = dict(A4_MATERIAL, solidus_temperature=TM - width / 2, liquidus_temperature=TM + width / 2)
    times = np.linspace(0.0, 1.0, 61)
    Q = 44.0
    r = solve_phase_change_heat_3d(mesh, regions={"domain": mat}, time=times,
                                   initial_temperature=np.full(mesh.num_nodes, 263.15), prescribed_temperature={},
                                   heat_source_density=Q)
    H0 = 1.5 * (263.15 - mat["solidus_temperature"])
    exact = H0 + Q * times
    H = r.volumetric_enthalpy
    worst = float(np.max(np.abs(H - exact[:, None]) / np.abs(exact)[:, None]))
    spread = float(np.max(np.ptp(H, axis=1) / np.abs(H).max(axis=1)))
    return dict(result=r, relative=worst, spread=spread, iterations=r.iteration_count)


def zero_d():
    return json.loads((HERE / "phase_change3d_zero_d.json").read_text())


A5_MATERIAL = {"thermal_conductivity": 1000.0, "volumetric_heat_capacity": 2e6, "volumetric_latent_heat": 3e8,
               "solidus_temperature": 268.15, "liquidus_temperature": 273.15}


def a56_run(case):
    """A5 (convection h 10, 253.15 K) or A6 (radiation 0.9, 200 K) on all six faces of a 1 cm cube (box_mesh 4^3),
    from 278.15 K, 200 equal steps of the stored reference's t_end / 200, against the stored 0D recursion."""
    ref = zero_d()[case]
    mesh = box_mesh(0.01, 0.01, 0.01, 4, 4, 4)
    tags = ("x0", "x1", "y0", "y1", "z0", "z1")
    boundary = ({"convection": {t: (10.0, 253.15) for t in tags}} if case == "A5"
                else {"radiation": {t: (0.9, 200.0) for t in tags}})
    times = np.linspace(0.0, ref["t_end"], ref["steps"] + 1)
    r = solve_phase_change_heat_3d(mesh, regions={"domain": A5_MATERIAL}, time=times,
                                   initial_temperature=np.full(mesh.num_nodes, 278.15), prescribed_temperature={},
                                   **boundary)
    w = lumped_weights(mesh)
    f = r.liquid_fraction @ w / w.sum()
    T = r.temperature @ w / w.sum()
    f0 = np.array([row["f"] for row in ref["rows"]])
    T0 = np.array([row["T"] for row in ref["rows"]])
    ambient = 253.15 if case == "A5" else 200.0
    return dict(result=r, f=float(np.max(np.abs(f - f0))), T=float(np.max(np.abs(T - T0)) / (278.15 - ambient)),
                frozen=float(f[-1]))


# ---- B: the Neumann solution along a perturbed bar ------------------------------------------------------------------

B_MATERIAL = material(single.TWO.ks, single.TWO.cs, single.TWO.kl, single.TWO.cl, single.TWO.L, TM, TM)


def perturbed_bar(nx, amplitude=0.2):
    """box_mesh(4, 0.25, 0.25, nx, nx/16, nx/16) with every node not on an exterior face moved by a uniform random
    vector with components up to amplitude h (numpy default generator, seed 0, drawn (count, 3) in node order)."""
    base = box_mesh(4.0, 0.25, 0.25, nx, nx // 16, nx // 16)
    h = 4.0 / nx
    inner = np.setdiff1d(np.arange(base.num_nodes), np.unique(base.boundary_faces()))
    nodes = base.nodes.copy()
    rng = np.random.default_rng(0)
    nodes[inner] += rng.uniform(-amplitude * h, amplitude * h, size=(len(inner), 3))
    mesh = Mesh3D(nodes, base.tets, base.boundary, regions=base.regions, region_names=base.region_names,
                  tagged_faces=base.tagged_faces)
    return mesh


def bar_mesh(nx):
    """The B mesh: amplitude 0.2 h, or 0.1 h if a volume is not positive (recorded)."""
    mesh = perturbed_bar(nx, 0.2)
    if np.all(lumped_weights(mesh) > 0) and _volumes_positive(mesh):
        return mesh, 0.2
    return perturbed_bar(nx, 0.1), 0.1


def _volumes_positive(mesh):
    p = mesh.nodes[mesh.tets]
    det = np.einsum("ti,ti->t", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))
    return bool(np.all(det > 0) or np.all(det < 0))


def b_run(nx, stored_steps=None, **options):
    mesh, amplitude = bar_mesh(nx)
    ref = single.TWO
    x = mesh.nodes[:, 0]
    wall = mesh.boundary["x0"]
    T0 = ref.temperature(x, single.T0)
    T0[wall] = single.TW
    times = np.linspace(single.T0, single.T1, 2 * nx + 1)
    r = solve_phase_change_heat_3d(mesh, regions={"domain": B_MATERIAL}, time=times, initial_temperature=T0,
                                   prescribed_temperature={int(i): single.TW for i in wall},
                                   stored_steps=stored_steps, **options)
    w = lumped_weights(mesh)
    area = 0.25 * 0.25
    s = ref.front(single.T1)
    ell = float(r.liquid_fraction[-1] @ w / area)
    exact = ref.temperature(x, single.T1)
    err = r.temperature[-1] - exact
    wall_heat = float(np.sum(r.total_reaction_heat_rate * np.diff(times))) / area
    planes = np.round(base_x(nx), 12)
    spread = 0.0
    T = r.temperature[-1]
    for key in np.unique(planes):
        sel = planes == key
        spread = max(spread, float(np.ptp(T[sel])))
    return dict(result=r, mesh=mesh, amplitude=amplitude, e_s=abs(ell - s) / s,
                l2=float(np.sqrt((w * err ** 2).sum() / w.sum()) / (single.TW - single.TI)),
                max=float(np.abs(err).max() / (single.TW - single.TI)),
                wall=abs(wall_heat - ref.wall_heat(single.T0, single.T1)) / ref.wall_heat(single.T0, single.T1),
                plane_spread=spread / (single.TW - single.TI))


def base_x(nx):
    """The unperturbed x of the B mesh's nodes (the planes before the move)."""
    return box_mesh(4.0, 0.25, 0.25, nx, nx // 16, nx // 16).nodes[:, 0]


# ---- C1: the 2D solver on an extruded bar ---------------------------------------------------------------------------

C1_TABLE = {"temperature": [273.0, 278.15, 284.0], "value": [1.0, 1.2, 0.9]}


def c1_case(case):
    """(material, wall, far end value, reference, one-material allowed) of C1 (i), (ii), (iii). (ii) holds x = 4 m at
    T_m - 1e-6 K: both engines refuse a prescribed value equal to an isothermal melting temperature."""
    if case == "i":
        return B_MATERIAL, single.TW, single.TI, single.TWO, True
    if case == "ii":
        ref = single.ONE
        return material(ref.ks, ref.cs, ref.kl, ref.cl, ref.L, TM, TM), single.TW, TM - 1e-6, ref, True
    mat = dict(B_MATERIAL, solidus_temperature=TM - 0.2, liquidus_temperature=TM + 0.2)
    mat["thermal_conductivity"] = {"solid": single.TWO.ks, "liquid": C1_TABLE}
    return mat, single.TW, single.TI, single.TWO, False


def _initial(ref, x, far, length=4.0):
    T = ref.temperature(x, single.T0)
    T[np.isclose(x, 0.0)] = single.TW
    T[np.isclose(x, length)] = far
    return T


def c1_runs(n, case, floors):
    """The four C1 runs of one case: 2D region, 2D one-material (where allowed), 3D n x 1 x 1 and n x 2 x 2.
    ``floors`` is a list that receives, per run, the floor activity of every normalized residual (see
    test_phase_change3d.FloorWatch)."""
    from galerkin.mesh import Mesh, rectangle_mesh
    from galerkin.phase_change import solve_phase_change_heat, solve_phase_change_heat_regions
    mat, wall, far, ref, one_material = c1_case(case)
    times = np.linspace(single.T0, single.T1, 2 * n + 1)
    out = {}
    strip = rectangle_mesh(4.0, 4.0 / n, n, 1)
    x2 = strip.nodes[:, 0]
    fixed2 = {int(i): wall for i in strip.boundary["left"]}
    fixed2.update({int(i): far for i in strip.boundary["right"]})
    regions2 = Mesh(strip.nodes, strip.triangles, strip.boundary, strip.boundary_edges,
                    regions=np.zeros(strip.num_triangles, int), region_names=["domain"])
    with floors.watch("2d"):
        out["2d"] = solve_phase_change_heat_regions(regions2, regions={"domain": mat}, time=times,
                                                    initial_temperature=_initial(ref, x2, far),
                                                    prescribed_temperature=fixed2)
    out["x2"] = x2
    if one_material:
        out["2d_one"] = solve_phase_change_heat(strip, **mat, time=times, initial_temperature=_initial(ref, x2, far),
                                                prescribed_temperature=fixed2)
    for label, (b, m) in (("3d_1", (4.0 / n, 1)), ("3d_2", (8.0 / n, 2))):
        mesh = box_mesh(4.0, b, b, n, m, m)
        x = mesh.nodes[:, 0]
        fixed = {int(i): wall for i in mesh.boundary["x0"]}
        fixed.update({int(i): far for i in mesh.boundary["x1"]})
        with floors.watch(label):
            out[label] = solve_phase_change_heat_3d(mesh, regions={"domain": mat}, time=times,
                                                    initial_temperature=_initial(ref, x, far),
                                                    prescribed_temperature=fixed)
        out["x" + label] = x
    out["scale"] = wall - (TM if case == "ii" else single.TI)
    return out


def c1_compare(out, floors):
    """The C1 quantities of each 3D run against the 2D region run (and rel(T) against the one-material run)."""
    two = out["2d"]
    x2 = out["x2"]
    bottom = np.isclose(two.node_coordinates[:, 1], 0.0)
    order = np.argsort(x2[bottom])
    xs, idx = x2[bottom][order], np.flatnonzero(bottom)[order]
    rows = {}
    for label in ("3d_1", "3d_2"):
        r = out[label]
        x = out["x" + label]
        j = idx[np.searchsorted(xs, x - 1e-12)]                  # the 2D node at each 3D node's x
        T2, H2, f2 = two.temperature[:, j], two.volumetric_enthalpy[:, j], two.liquid_fraction[:, j]
        planes = np.round(x, 12)
        spread = 0.0
        for key in np.unique(planes):
            sel = planes == key
            spread = max(spread, float(np.max(np.ptp(r.temperature[:, sel], axis=1))))
        counted = floors.counted("2d", two, label, r)
        same = [two.iteration_count[k] == r.iteration_count[k] for k in counted]
        row = dict(rel_T=rel(r.temperature, T2), rel_H=rel(r.volumetric_enthalpy, H2),
                   df=float(np.max(np.abs(r.liquid_fraction - f2))), spread=spread / out["scale"],
                   counted=len(counted), steps=len(r.iteration_count),
                   equal_iterations=float(np.mean(same)) if same else float("nan"),
                   excluded=sorted(set(range(len(r.iteration_count))) - set(counted)))
        if "2d_one" in out:
            one = out["2d_one"]
            row["rel_T_one"] = rel(r.temperature, one.temperature[:, j])
        rows[label] = row
    return rows


# ---- S: the freezing sphere -----------------------------------------------------------------------------------------

S_R, S_K, S_C, S_L, S_TW = 1.0, 1.0, 1.0, 20.0, 263.15
S_DT = TM - S_TW
S_TIMES = (0.0108976229, 0.1417712466, 0.2694391883)        # t(0.9 R), t(0.6 R), t(0.4 R), registration section 8
S_RATES = (1230.34257741, 222.50331980, 113.57134742)       # outward surface heat rate of the whole sphere, W
S_FROZEN = (1 - 0.9 ** 3, 1 - 0.6 ** 3, 1 - 0.4 ** 3)
S_MATERIAL = material(S_K, S_C, S_K, S_C, S_L, TM, TM)


def _cheb(N):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    cc = np.r_[2, np.ones(N - 1), 2] * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(cc, 1 / cc) / (dX + np.eye(N + 1))
    D -= np.diag(D.sum(axis=1))
    return D, x


@functools.lru_cache(maxsize=None)
def sphere_reference(N=16, delta0=1e-4):
    """The registration's front-fixing (Landau) Chebyshev solution of one-phase inward freezing: returns
    profile(r, t) in K for t up to t(0.4 R) (r on [0, R]; the liquid core at T_m)."""
    alpha = S_K / S_C
    Ste = S_C * S_DT / S_L
    lam = brentq(lambda v: v * math.exp(v * v) * math.erf(v) - Ste / math.sqrt(math.pi), 1e-9, 3, xtol=1e-15)
    D, x = _cheb(N)
    xi = (x + 1) / 2
    D1 = 2 * D
    D2 = D1 @ D1
    wR = S_R * (-S_DT)
    ts = (delta0 / (2 * lam)) ** 2 / alpha
    s0 = S_R - delta0
    r = s0 + xi * delta0
    w0 = r * (-S_DT) * (1 - erf((S_R - r) / (2 * math.sqrt(alpha * ts))) / math.erf(lam))
    inner = slice(1, N)

    def rhs(t, y):
        s = y[-1]
        d = S_R - s
        w = np.r_[wR, y[:-1], 0.0]
        wx = D1 @ w
        sdot = S_K * wx[N] / (S_L * s * d)
        dw = alpha * (D2 @ w) / d ** 2 + sdot * (1 - xi) / d * wx
        return np.r_[dw[inner], sdot]
    ev = lambda t, y: y[-1] - 0.39 * S_R  # noqa: E731
    ev.terminal = True
    sol = solve_ivp(rhs, (ts, 5.0), np.r_[w0[inner], s0], method="Radau", rtol=1e-12, atol=1e-13, events=ev,
                    dense_output=True)

    def profile(radius, t):
        y = sol.sol(t)
        s = y[-1]
        w = np.r_[wR, y[:-1], 0.0]
        interp = BarycentricInterpolator(xi, w)
        radius = np.asarray(radius, dtype=float)
        shell = radius > s
        out = np.full(radius.shape, TM)
        out[shell] = TM + interp((radius[shell] - s) / (S_R - s)) / radius[shell]
        return out, s
    return profile


def octant_mesh(n):
    """box_mesh(1,1,1,n,n,n) mapped by x -> x |x|_inf / |x|_2 onto the octant of the unit ball (the origin stays)."""
    base = box_mesh(1.0, 1.0, 1.0, n, n, n)
    p = base.nodes
    norm2 = np.linalg.norm(p, axis=1)
    scale = np.where(norm2 > 0, np.max(np.abs(p), axis=1) / np.where(norm2 > 0, norm2, 1.0), 0.0)
    mesh = Mesh3D(p * scale[:, None], base.tets, base.boundary, regions=base.regions,
                  region_names=base.region_names, tagged_faces=base.tagged_faces)
    mesh.check()
    return mesh


def s_times(n):
    t0, t1, t2 = S_TIMES
    return np.concatenate([np.linspace(t0, t1, n + 1), np.linspace(t1, t2, n + 1)[1:]])


def s_inputs(n, mushy=None, radiate=False, split=False):
    mesh = octant_mesh(n)
    radius = np.linalg.norm(mesh.nodes, axis=1)
    profile = sphere_reference()
    T0, _ = profile(radius, S_TIMES[0])
    T0 = np.where(T0 == TM, TM + 1e-4, T0)               # the core just above T_m (a node at T_m starts solid)
    outer = np.unique(np.concatenate([mesh.boundary[t] for t in ("x1", "y1", "z1")]))
    mat = dict(S_MATERIAL)
    if mushy is not None:
        mat.update(solidus_temperature=TM - mushy / 2, liquidus_temperature=TM + mushy / 2)
    common = dict(time=s_times(n))
    if radiate:
        common.update(prescribed_temperature={}, radiation={t: (0.9, 200.0) for t in ("x1", "y1", "z1")})
    else:
        T0[outer] = S_TW
        common.update(prescribed_temperature={int(i): S_TW for i in outer})
    common["initial_temperature"] = T0
    if split:
        centroid = mesh.nodes[mesh.tets].mean(axis=1)[:, 0]
        mesh = with_regions(mesh, (centroid > 0.4).astype(int), ["a", "b"])
        return mesh, {"a": mat, "b": mat}, common
    return mesh, {"domain": mat}, common


def s_run(n, **options):
    mesh, regions, common = s_inputs(n)
    r = solve_phase_change_heat_3d(mesh, regions=regions, **common, **options)
    return dict(result=r, mesh=mesh, **s_measure(mesh, r, n))


def s_measure(mesh, r, n):
    profile = sphere_reference()
    radius = np.linalg.norm(mesh.nodes, axis=1)
    w = lumped_weights(mesh)
    out = {}
    stored = list(r.stored_time_index)
    for label, k, t, frozen, rate in (("t1", n, S_TIMES[1], S_FROZEN[1], S_RATES[1]),
                                      ("t2", 2 * n, S_TIMES[2], S_FROZEN[2], S_RATES[2])):
        if k not in stored:
            continue
        row = stored.index(k)
        f = r.liquid_fraction[row]
        Fh = float(w @ (1 - f) / w.sum())
        exact, _ = profile(radius, t)
        err = r.temperature[row] - exact
        surface = -8.0 * float(r.total_reaction_heat_rate[k - 1])
        out[label] = dict(e_V=abs(Fh - frozen) / frozen, l2=float(np.sqrt(w @ err ** 2 / w.sum()) / S_DT),
                          max=float(np.abs(err).max() / S_DT), rate=abs(surface - rate) / rate, F_h=Fh)
    return out


# ---- R: regions ----------------------------------------------------------------------------------------------------

def contact_inputs(cells_per_half):
    """R2/R3: box_mesh(12, b, b, 2 n, 1, 1) shifted to [-6, 6], b = 6 / n; substrate x < 0, PCM x > 0, insulated; the
    shared plane starts at T_c."""
    half = twod_regions.HALF
    b = half / cells_per_half
    base = box_mesh(2 * half, b, b, 2 * cells_per_half, 1, 1)
    nodes = base.nodes.copy()
    nodes[:, 0] -= half
    centroid = nodes[base.tets].mean(axis=1)[:, 0]
    mesh = Mesh3D(nodes, base.tets, base.boundary, regions=(centroid > 0).astype(int),
                  region_names=["substrate", "pcm"], tagged_faces=base.tagged_faces)
    x = nodes[:, 0]
    T0 = np.where(x < 0, twod_regions.TW, twod_regions.TI)
    T0[np.isclose(x, 0.0)] = twod_regions.CONTACT.Tc
    return mesh, b, T0


def contact_run(cells_per_half, steps):
    mesh, b, T0 = contact_inputs(cells_per_half)
    r = solve_phase_change_heat_3d(mesh, regions={"substrate": twod_regions.SUBSTRATE, "pcm": twod_regions.PCM},
                                   time=np.linspace(0.0, twod_regions.T_END, steps + 1), initial_temperature=T0,
                                   prescribed_temperature={})
    x = mesh.nodes[:, 0]
    interface = np.isclose(x, 0.0)
    T, exact = r.temperature[-1], twod_regions.CONTACT.temperature(x, twod_regions.T_END)
    s = twod_regions.CONTACT.front(twod_regions.T_END)
    w = lumped_weights(mesh)
    TW, TI, TM2 = twod_regions.TW, twod_regions.TI, twod_regions.TM
    ell = float(r.melted_volume[-1, 1] / b ** 2)
    return dict(result=r, mesh=mesh, e_s=abs(ell - s) / s,
                Tc=abs(float(T[interface].mean()) - twod_regions.CONTACT.Tc) / (TW - TM2),
                l2=float(np.sqrt((w * (T - exact) ** 2).sum() / w.sum()) / (TW - TI)),
                max=float(np.abs(T - exact).max() / (TW - TI)),
                interface_spread=float(np.max(np.ptp(r.temperature[:, interface], axis=1))))


def layers_run(n):
    """R4: two inert layers with three-point k(T) tables between fixed walls, one step of 1e8 s, Kuhn bar n x 1 x 1."""
    L, split = twod_regions.LENGTH, twod_regions.SPLIT
    base = box_mesh(L, L / n, L / n, n, 1, 1)
    centroid = base.nodes[base.tets].mean(axis=1)[:, 0]
    mesh = with_regions(base, (centroid > split).astype(int), ["a", "b"])
    x = mesh.nodes[:, 0]
    fixed = {int(i): twod_regions.T_LEFT for i in mesh.boundary["x0"]}
    fixed.update({int(i): twod_regions.T_RIGHT for i in mesh.boundary["x1"]})
    T0 = twod_regions.T_LEFT + (twod_regions.T_RIGHT - twod_regions.T_LEFT) * x / L
    r = solve_phase_change_heat_3d(
        mesh, regions={"a": {"thermal_conductivity": twod_regions.LAYER_A, "volumetric_heat_capacity": 1.0},
                       "b": {"thermal_conductivity": twod_regions.LAYER_B, "volumetric_heat_capacity": 2.0}},
        time=[0.0, 1e8], initial_temperature=T0, prescribed_temperature=fixed)
    exact = twod_regions._layers_exact(x)
    return dict(result=r, error=float(np.abs(r.temperature[-1] - exact).max()
                                      / (twod_regions.T_LEFT - twod_regions.T_RIGHT)))


# ---- C2: a genuinely 2D problem on a one-layer slab ----------------------------------------------------------------

C2_MATERIAL = material(2.2, 1.9e6, 0.6, 4.2e6, 3.0e8, TM, TM)


def c2_runs(n, layers=1):
    """C2: a 0.1 m square of water-like illustrative values from 278.15 K, convection (500, 253.15 K) on the left and
    bottom, 100 steps of 36 s; 2D rectangle_mesh(0.1, 0.1, n, n) against 3D box_mesh(0.1, 0.1, d, n, n, layers),
    d = 0.1/n per layer."""
    from galerkin.mesh import rectangle_mesh
    from galerkin.phase_change import solve_phase_change_heat_regions
    from galerkin.mesh import Mesh
    times = np.linspace(0.0, 3600.0, 101)
    sq = rectangle_mesh(0.1, 0.1, n, n)
    sq = Mesh(sq.nodes, sq.triangles, sq.boundary, sq.boundary_edges, regions=np.zeros(sq.num_triangles, int),
              region_names=["domain"])
    two = solve_phase_change_heat_regions(sq, regions={"domain": C2_MATERIAL}, time=times,
                                          initial_temperature=np.full(sq.num_nodes, 278.15), prescribed_temperature={},
                                          convection={"left": (500.0, 253.15), "bottom": (500.0, 253.15)})
    depth = 0.1 / n * layers
    mesh = box_mesh(0.1, 0.1, depth, n, n, layers)
    three = solve_phase_change_heat_3d(mesh, regions={"domain": C2_MATERIAL}, time=times,
                                       initial_temperature=np.full(mesh.num_nodes, 278.15), prescribed_temperature={},
                                       convection={"x0": (500.0, 253.15), "y0": (500.0, 253.15)})
    w3 = lumped_weights(mesh)
    key2 = {(round(x, 12), round(y, 12)): i for i, (x, y) in enumerate(sq.nodes)}
    j = np.array([key2[(round(x, 12), round(y, 12))] for x, y, _ in mesh.nodes])
    err = three.temperature[-1] - two.temperature[-1][j]
    l2 = float(np.sqrt(w3 @ err ** 2 / w3.sum()) / 25.0)
    w2 = twod_regions.lumped_weights(sq)
    frozen3 = float(w3 @ (1 - three.liquid_fraction[-1]) / depth)
    frozen2 = float(w2 @ (1 - two.liquid_fraction[-1]))
    columns = {}
    for i, key in enumerate(j):
        columns.setdefault(int(key), []).append(i)
    zspread = max(float(np.ptp(three.temperature[-1][c])) for c in columns.values())
    return dict(two=two, three=three, l2=l2, frozen=abs(frozen3 - frozen2) / frozen2, z_spread=zspread,
                frozen2=frozen2, T2=two.temperature[-1], nodes2=sq.nodes)


class FloorWatch:
    """Records, for every normalized residual of a region solve (2D or 3D, both through
    galerkin._phase_change_regions.floored_ratio), whether the rounding floor set its scale; then aligns the records
    with each step's residual history (a 'no descent' entry repeats the previous value and has no record)."""

    def __init__(self):
        self.records = {}

    def watch(self, label):
        import contextlib
        import galerkin._phase_change_regions as regions_module
        from galerkin import _rounding_floor

        @contextlib.contextmanager
        def scope():
            original = regions_module.floored_ratio
            records = []

            def recorded(residual, scale, absolute, tolerance):
                value = original(residual, scale, absolute, tolerance)
                floor = _rounding_floor.FACTOR * float(np.finfo(float).eps) / float(tolerance) * float(np.max(absolute))
                records.append((value, bool(floor > float(np.max(scale)))))
                return value
            regions_module.floored_ratio = recorded
            try:
                yield
            finally:
                regions_module.floored_ratio = original
                self.records[label] = records
        return scope()

    def steps(self, label, result):
        """Per step (final residual, any floor active)."""
        records = self.records[label]
        p = 0
        out = []
        for norms in result.newton_residuals:
            active = False
            for v in norms:
                if p < len(records) and records[p][0] == v:
                    active = active or records[p][1]
                    p += 1
            out.append((float(norms[-1]), active))
        return out

    def counted(self, label_a, result_a, label_b, result_b):
        a, b = self.steps(label_a, result_a), self.steps(label_b, result_b)
        return [k for k, ((ra, fa), (rb, fb)) in enumerate(zip(a, b))
                if ra <= 1e-12 and rb <= 1e-12 and not fa and not fb]
