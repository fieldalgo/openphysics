# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The cases and the scoring of the step-check registration (galerkin.richards ``step_check``).

The generators are those of the development study (two soils side by side, sharp-front columns, ponding rain,
seepage boxes); the held-out set is drawn at the seeds stated before the code (20261230 and 20261231), and six
cases the generators cannot make are written out (off_generator). Scoring: the error of the returned (halved) run
against the reference at 1/16 of the asked-for steps, admitted by 1/8 at a fifth of the class limit (1/8 against
1/4 where only 1/8 runs); the change of a quantity is its largest over the asked-for instants; floors as the
engine's (STEP_CHECK_FLOOR, STEP_CHECK_DEPTH_FLOOR).
"""
import numpy as np

from galerkin import richards
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.richards import AtmosphericBoundary, RichardsConvergenceError, VanGenuchtenMualem, solve_richards

#: Carsel and Parrish (1988), and the reviewer's silt: theta_r, theta_s, alpha (1/m), n, Ks (m/s)
CP = {"sand": (0.045, 0.43, 14.5, 2.68, 8.25e-5), "loam": (0.078, 0.43, 3.6, 1.56, 2.89e-6),
      "siltloam": (0.067, 0.45, 2.0, 1.41, 1.25e-6), "clayloam": (0.095, 0.41, 1.9, 1.31, 7.22e-7),
      "clay": (0.068, 0.38, 0.8, 1.09, 5.56e-7), "silt": (0.034, 0.46, 1.6, 1.37, 6.94e-7)}
TWO_SOIL = {"clay": (0.068, 0.38, 0.8, 1.09, 5.56e-7), "silt": (0.034, 0.46, 1.6, 1.37, 6.94e-7),
            "sand": (0.045, 0.43, 14.5, 2.68, 8.25e-5)}


def soil(name, table=CP, air_entry_head=None):
    tr, ts, a, n, ks = table[name]
    return VanGenuchtenMualem(residual_water_content=tr, saturated_water_content=ts, van_genuchten_alpha=a,
                              van_genuchten_exponent=n, saturated_hydraulic_conductivity=ks,
                              air_entry_head=air_entry_head)


def split(w, h, nx, ny):
    m = rectangle_mesh(w, h, nx, ny)
    c = m.nodes[m.triangles].mean(axis=1)
    return Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, regions=np.where(c[:, 0] < w / 2, 0, 1),
                region_names=["a", "b"])


def two_soil(count, seed):
    """Two soils of clay, silt and sand side by side, rain or a flux of 0.3-4 Ks of the less conductive one, a
    bottom head, 6 steps, 5 halvings (the generator of the rescue study, unchanged)."""
    rng = np.random.default_rng(seed)
    out = []
    names = list(TWO_SOIL)
    for _ in range(count):
        w, h = rng.uniform(0.2, 1.5), rng.uniform(0.5, 1.5)
        nx, ny = int(rng.integers(2, 7)), int(rng.integers(15, 31))
        a, b = (names[int(i)] for i in rng.integers(0, 3, 2))
        ks = min(TWO_SOIL[a][4], TWO_SOIL[b][4])
        q = float(rng.uniform(0.3, 4.0)) * ks
        kw = dict(soil={"a": soil(a, TWO_SOIL), "b": soil(b, TWO_SOIL)}, gravity_direction=(0, -1),
                  time=np.linspace(0, float(rng.choice([3600.0, 21600.0, 86400.0])), 7),
                  initial_pressure_head=float(rng.uniform(-1.5, -0.1)),
                  prescribed_pressure_head={"bottom": float(rng.uniform(-1.0, -0.1))}, step_halvings=5)
        if rng.uniform() < 0.5:
            kw["atmospheric_boundary"] = {"top": AtmosphericBoundary(potential_inward_volumetric_flux=q)}
        else:
            kw["inward_volumetric_flux"] = {"top": q}
        out.append(("two-soil", split(w, h, nx, ny), kw))
    return out


def columns(rng, count):
    out = []
    for _ in range(count):
        name = str(rng.choice(["sand", "loam", "siltloam", "clayloam", "silt", "clay"]))
        L = float(rng.choice([1.0, 2.0]))
        end = float(rng.choice([3600.0, 4 * 3600.0, 12 * 3600.0]))
        kw = dict(soil=soil(name), gravity_direction=(0, -1), time=np.linspace(0, end, 7),
                  initial_pressure_head=float(rng.uniform(-5.0, -0.5)), prescribed_pressure_head={"top": 0.0},
                  free_drainage=("bottom",), step_halvings=5)
        out.append(("column", rectangle_mesh(L / 40, L, 1, 40), kw))
    return out


def ponding(rng, count):
    out = []
    for _ in range(count):
        name = str(rng.choice(["loam", "siltloam", "clayloam", "silt", "clay"]))
        wide = rng.uniform() < 0.5
        mesh = rectangle_mesh(1.0, 1.0, 4, 20) if wide else rectangle_mesh(0.05, 1.0, 1, 40)
        q = float(rng.uniform(1.5, 6.0)) * CP[name][4]
        end = float(rng.choice([3600.0, 6 * 3600.0, 24 * 3600.0]))
        kw = dict(soil=soil(name), gravity_direction=(0, -1), time=np.linspace(0, end, 7),
                  initial_pressure_head=float(rng.uniform(-3.0, -0.3)), free_drainage=("bottom",), step_halvings=5,
                  atmospheric_boundary={"top": AtmosphericBoundary(potential_inward_volumetric_flux=q)})
        out.append(("ponding", mesh, kw))
    return out


def seepage(rng, count):
    out = []
    for _ in range(count):
        name = str(rng.choice(["sand", "loam", "siltloam", "silt"]))
        zw = float(rng.uniform(0.3, 0.7))
        q = float(rng.uniform(0.3, 2.0)) * CP[name][4]
        end = float(rng.choice([6 * 3600.0, 24 * 3600.0, 3 * 86400.0]))
        kw = dict(soil=soil(name), gravity_direction=(0, -1), time=np.linspace(0, end, 7),
                  initial_pressure_head=lambda p, zw=zw: zw - p[:, 1], water_level_elevation={"left": zw},
                  seepage_face=("right",), step_halvings=5,
                  atmospheric_boundary={"top": AtmosphericBoundary(potential_inward_volumetric_flux=q)})
        out.append(("seepage", rectangle_mesh(2.0, 1.0, 10, 10), kw))
    return out


def held_out():
    """The held-out set of the registration: 60 two-soil cases at seed 20261230; 12 columns, 12 ponding and 8 seepage
    cases at seed 20261231."""
    rng = np.random.default_rng(20261231)
    return two_soil(60, 20261230) + columns(rng, 12) + ponding(rng, 12) + seepage(rng, 8)


def off_generator():
    """The six cases the generators cannot make (registration, section 3), as written there."""
    out = []
    # 1. an air-entry clay column
    out.append(("air-entry clay", rectangle_mesh(1.0 / 40, 1.0, 1, 40),
                dict(soil=soil("clay", air_entry_head=-0.02), gravity_direction=(0, -1),
                     time=np.linspace(0, 12 * 3600.0, 7), initial_pressure_head=-3.0,
                     prescribed_pressure_head={"top": 0.0}, free_drainage=("bottom",), step_halvings=5)))
    # 2. evaporation out of the top of a silt column over a water table at its bottom
    out.append(("evaporation", rectangle_mesh(1.0 / 40, 1.0, 1, 40),
                dict(soil=soil("silt"), gravity_direction=(0, -1), time=np.linspace(0, 10 * 86400.0, 7),
                     initial_pressure_head=lambda p: -p[:, 1], prescribed_pressure_head={"bottom": 0.0},
                     step_halvings=5, atmospheric_boundary={"top": AtmosphericBoundary(
                         potential_inward_volumetric_flux=-5e-3 / 86400.0)})))
    # 3. a falling water level on the left of a 2 x 1 m box
    T = 86400.0
    out.append(("falling level", rectangle_mesh(2.0, 1.0, 10, 10),
                dict(soil=soil("loam"), gravity_direction=(0, -1), time=np.linspace(0, T, 7),
                     initial_pressure_head=lambda p: 0.7 - p[:, 1],
                     water_level_elevation={"left": lambda t: 0.7 - 0.4 * t / T}, seepage_face=("right",),
                     step_halvings=5, atmospheric_boundary={"top": AtmosphericBoundary(
                         potential_inward_volumetric_flux=0.3 * CP["loam"][4])})))
    # 4. an unstructured mesh: interior nodes moved by up to 0.2 h
    base = rectangle_mesh(1.0, 1.0, 8, 8)
    nodes = np.asarray(base.nodes, dtype=float).copy()
    rng = np.random.default_rng(20261232)
    inner = (nodes[:, 0] > 1e-12) & (nodes[:, 0] < 1 - 1e-12) & (nodes[:, 1] > 1e-12) & (nodes[:, 1] < 1 - 1e-12)
    nodes[inner] += rng.uniform(-0.2, 0.2, size=(int(inner.sum()), 2)) / 8
    mesh = Mesh(nodes, base.triangles, base.boundary, base.boundary_edges)
    out.append(("unstructured", mesh,
                dict(soil=soil("loam"), gravity_direction=(0, -1), time=np.linspace(0, 6 * 3600.0, 7),
                     initial_pressure_head=-1.0, free_drainage=("bottom",), step_halvings=5,
                     atmospheric_boundary={"top": AtmosphericBoundary(
                         potential_inward_volumetric_flux=2.0 * CP["loam"][4])})))
    # 5. a tilted two-soil body: loam over sand, gravity turned by 30 degrees
    m = rectangle_mesh(1.0, 1.0, 6, 12)
    c = m.nodes[m.triangles].mean(axis=1)
    mesh = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, regions=np.where(c[:, 1] > 0.5, 0, 1),
                region_names=["upper", "lower"])
    g = (np.sin(np.radians(30.0)), -np.cos(np.radians(30.0)))
    out.append(("tilted", mesh,
                dict(soil={"upper": soil("loam"), "lower": soil("sand")}, gravity_direction=g,
                     time=np.linspace(0, 6 * 3600.0, 7), initial_pressure_head=-1.0,
                     inward_volumetric_flux={"top": CP["loam"][4]}, free_drainage=("bottom",), step_halvings=5)))
    # 6. a rain table on a silt loam column: 0, then 3 Ks between 2 h and 4 h
    ks = CP["siltloam"][4]

    def rain(points, normals, t):
        return np.full(len(points), 3.0 * ks if 7200.0 <= t < 14400.0 else 0.0)
    out.append(("rain table", rectangle_mesh(1.0 / 40, 1.0, 1, 40),
                dict(soil=soil("siltloam"), gravity_direction=(0, -1), time=np.linspace(0, 12 * 3600.0, 7),
                     initial_pressure_head=-1.0, free_drainage=("bottom",), step_halvings=5,
                     atmospheric_boundary={"top": AtmosphericBoundary(potential_inward_volumetric_flux=rain)})))
    return out


def grid(kw, steps):
    t = np.asarray(kw["time"], dtype=float)
    return np.linspace(t[0], t[-1], steps + 1)


def series(mesh, kw, steps):
    """The quantities at the asked-for instants of a run on `steps` equal steps (a multiple of len(time) - 1), or
    None if refused."""
    n = len(kw["time"]) - 1
    try:
        r = solve_richards(mesh, **dict(kw, time=grid(kw, steps)))
    except RichardsConvergenceError:
        return None
    q = richards._step_quantities(mesh, kw["soil"], kw["gravity_direction"], r)
    return {k: v[::steps // n] for k, v in q.items()}


def judged(mesh, kw):
    """(result with step_check, {quantity: (class, error of the returned run, estimate)}, reference used)."""
    n = len(kw["time"]) - 1
    try:
        checked = solve_richards(mesh, step_check=True, **kw)
    except RichardsConvergenceError as exc:
        return None, {"refused": str(exc)}, None
    r16, r8 = series(mesh, kw, 16 * n), series(mesh, kw, 8 * n)
    if r16 is not None and r8 is not None:
        ref, check, used = r16, r8, "1/16 against 1/8"
    elif r8 is not None:
        ref, check, used = r8, series(mesh, kw, 4 * n), "1/8 against 1/4"
    else:
        return checked, {}, "not judged"
    returned = richards._step_quantities(mesh, kw["soil"], kw["gravity_direction"], checked)
    returned = {k: v[0::2] for k, v in returned.items()}
    est = checked.step_check["estimates"]
    out = {}
    for k, v in returned.items():
        e = est.get(k)
        if isinstance(e, str) or e is None or k not in ref:
            out[k] = ("no verdict", None, e)
            continue
        R = ref[k]
        change = float(np.max(np.abs(R - R[0])))
        err = float(np.max(np.abs(v - R))) / change
        ref_err = None if check is None or k not in check else float(np.max(np.abs(check[k] - R))) / change
        if err > 0.05:
            cls, lim = "bad", 0.01
        elif err < 0.02:
            cls, lim = "good", 0.004
        else:
            out[k] = ("between", err, e)
            continue
        if ref_err is None or ref_err > lim:
            out[k] = ("no verdict", err, e)
            continue
        out[k] = (cls, err, e)
    return checked, out, used


def _layered(L, upper, lower):
    m = rectangle_mesh(L / 40, L, 1, 40)
    y = m.nodes[m.triangles].mean(axis=1)[:, 1]
    return Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, regions=np.where(y > L / 2, 0, 1),
                region_names=["upper", "lower"]), {"upper": soil(upper), "lower": soil(lower)}


def sn1_candidates(count=300, seed=20261233):
    """The candidates of gate SN1 of the amendment after review, in order, alternating the two families:
    (a) one soil of CP, a ponding head of 0-0.1 m on top, a closed or free-drainage bottom, from -5 to -0.5 m,
    L in {0.5, 1, 2} m, 6 h or 24 h, 6 or 12 steps; (b) two layers (upper and lower soil of CP, split at half), h = 0
    on top, free drainage, from -3 to -0.3 m, L in {0.5, 1} m, 1, 6 or 24 h, 6 steps. 1 x 40 cells, L/40 wide,
    8 halvings."""
    rng = np.random.default_rng(seed)
    names = list(CP)
    out = []
    for k in range(count):
        if k % 2 == 0:
            name = names[int(rng.integers(0, len(names)))]
            L = float(rng.choice([0.5, 1.0, 2.0]))
            kw = dict(soil=soil(name), gravity_direction=(0, -1),
                      time=np.linspace(0, float(rng.choice([6 * 3600.0, 86400.0])), int(rng.choice([6, 12])) + 1),
                      initial_pressure_head=float(rng.uniform(-5.0, -0.5)),
                      prescribed_pressure_head={"top": float(rng.uniform(0.0, 0.1))}, step_halvings=8)
            if rng.uniform() < 0.5:
                kw["free_drainage"] = ("bottom",)
            out.append((f"ponded {name}", rectangle_mesh(L / 40, L, 1, 40), kw))
        else:
            a, b = (names[int(i)] for i in rng.integers(0, len(names), 2))
            L = float(rng.choice([0.5, 1.0]))
            mesh, soils = _layered(L, a, b)
            kw = dict(soil=soils, gravity_direction=(0, -1),
                      time=np.linspace(0, float(rng.choice([3600.0, 6 * 3600.0, 86400.0])), 7),
                      initial_pressure_head=float(rng.uniform(-3.0, -0.3)), prescribed_pressure_head={"top": 0.0},
                      free_drainage=("bottom",), step_halvings=8)
            out.append((f"{a} over {b}", mesh, kw))
    return out
