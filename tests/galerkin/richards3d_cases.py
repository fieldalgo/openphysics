# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered cases of galerkin.richards3d (gates of test_richards3d.py and test_richards3d_convergence.py).

Each builder returns the engine's result with what its gates compare; runs shared by several gates are cached per
process. ``box_mesh`` with ``diagonals="uniform"``, ``g_hat = (0, 0, -1)``, Newton, lumped mass and
``residual_tolerance`` 1e-10 unless stated. A column is one cell across with cubic cells; a layer is
``box_mesh(a, a/n, L, n, 1, n)``, compared with ``rectangle_mesh(a, L, n, n)`` through (x, y, z) -> (x, z).
Every builder takes ``engine`` (the module galerkin.richards3d, or a scratch copy of it with a fault injected,
``injected``). The references are in richards3d_references.py (3D) and richards_references.py (2D, 1D).
"""
from functools import lru_cache
import math
from pathlib import Path
import types

import numpy as np

import richards3d_references as r3
import richards_references as rr
import richards_cases as rc
from galerkin import richards3d
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.richards import solve_richards, solve_steady_richards
from galerkin.richards3d import ExponentialGardner, VanGenuchtenMualem

DOWN = (0.0, 0.0, -1.0)
ENGINE = richards3d


def injected(*replacements):
    """A scratch copy of galerkin.richards3d with ``(old, new)`` text replacements, each found exactly once: the
    registration's fault injections (section 7). The copy is a module of package galerkin; the product file is
    not changed."""
    source = Path(richards3d.__file__).read_text(encoding="utf-8")
    for old, new in replacements:
        if source.count(old) != 1:
            raise AssertionError(f"injection text found {source.count(old)} times: {old!r}")
        source = source.replace(old, new)
    module = types.ModuleType("galerkin._richards3d_injected")
    module.__package__ = "galerkin"
    module.__file__ = richards3d.__file__
    exec(compile(source, "<galerkin.richards3d, fault injected>", "exec"), module.__dict__)
    return module


def gardner(soil):
    return ExponentialGardner(residual_water_content=soil.residual_water_content,
                              saturated_water_content=soil.saturated_water_content, gardner_alpha=soil.alpha,
                              saturated_hydraulic_conductivity=soil.saturated_conductivity)


def with_regions(mesh, upper):
    """The mesh with two regions, "lower" and "upper" (``upper(centroids)`` -> bool per tetrahedron)."""
    c = mesh.nodes[mesh.tets].mean(axis=1)
    return Mesh3D(mesh.nodes, mesh.tets, mesh.boundary, np.asarray(upper(c), dtype=int), ["lower", "upper"],
                  mesh.tagged_faces)


def with_tags(mesh, tags):
    return Mesh3D(mesh.nodes, mesh.tets, None, mesh.regions, mesh.region_names, tags)


def column_mesh(length, nz, cells=1):
    dz = length / nz
    return box_mesh(cells * dz, cells * dz, length, cells, cells, nz)


def level_mean(mesh, values):
    """(z levels, the mean of ``values`` over the nodes of each level)."""
    z = mesh.nodes[:, 2]
    levels = np.unique(np.round(z, 12))
    idx = np.searchsorted(levels, np.round(z, 12))
    counts = np.bincount(idx)
    values = np.asarray(values)
    return levels, np.stack([np.bincount(idx, weights=v, minlength=len(levels)) / counts
                             for v in values.reshape(-1, len(z))]).reshape(values.shape[:-1] + (len(levels),))


def rotation(angles_deg=(30.0, 20.0, 45.0)):
    """R = Rz(a) Ry(b) Rx(c): the Euler angles (30, 20, 45) degrees of ROT, intrinsic z-y'-x''."""
    a, b, c = (math.radians(v) for v in angles_deg)
    rz = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
    ry = np.array([[math.cos(b), 0, math.sin(b)], [0, 1, 0], [-math.sin(b), 0, math.cos(b)]])
    rx = np.array([[1, 0, 0], [0, math.cos(c), -math.sin(c)], [0, math.sin(c), math.cos(c)]])
    return rz @ ry @ rx


def rotated(mesh, R):
    """The mesh turned by R (x -> R x), with its tags and regions, and the turned g_hat."""
    return (Mesh3D(mesh.nodes @ R.T, mesh.tets, mesh.boundary, mesh.regions, mesh.region_names, mesh.tagged_faces),
            tuple(R @ np.array(DOWN)))


# -- soils ----------------------------------------------------------------------------------------------------------

CELIA = rc.CELIA
FD_SOIL = rc.FD_SOIL                                  # Gardner alpha 1, Ks 1e-5, theta 0.06-0.40
CLAY = VanGenuchtenMualem(residual_water_content=0.068, saturated_water_content=0.38, van_genuchten_alpha=0.8,
                          van_genuchten_exponent=1.09, saturated_hydraulic_conductivity=0.048 / 86400.0,
                          pore_connectivity=0.5, air_entry_head=-0.02)
CLAY_PLAIN = VanGenuchtenMualem(residual_water_content=0.068, saturated_water_content=0.38, van_genuchten_alpha=0.8,
                                van_genuchten_exponent=1.09, saturated_hydraulic_conductivity=0.048 / 86400.0,
                                pore_connectivity=0.5)
TRACY = r3.tracy_case()
TRACY_X = r3.tracy_case(r3.MODES_X)
TRACY_2D = rr.tracy_case(-2.0)
TRACY_SOIL = gardner(TRACY_2D.soil())
TAU = TRACY.slowest_decay_time
PHILIP = r3.PhilipPointSource()
PHILIP_SOIL = ExponentialGardner(residual_water_content=0.05, saturated_water_content=0.40, gardner_alpha=2.0,
                                 saturated_hydraulic_conductivity=1e-5)


# -- 6.1 exact states ------------------------------------------------------------------------------------------------

def tilted_gravity(from_down_deg=20.0, azimuth_deg=30.0):
    t, p = math.radians(from_down_deg), math.radians(azimuth_deg)
    return (math.sin(t) * math.cos(p), math.sin(t) * math.sin(p), -math.cos(t))


@lru_cache(maxsize=None)
def rest(soil_name, gravity, solver, engine=ENGINE):
    """EX1: the closed 1 m box at 4 x 4 x 4, 24 steps of 1 h, from the hydrostatic h = -0.5 + g_hat . x."""
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    if soil_name == "two regions":
        mesh = with_regions(mesh, lambda c: c[:, 2] > 0.5)
        soil = {"lower": FD_SOIL, "upper": CELIA}
    else:
        soil = {"celia": CELIA, "clay": CLAY}[soil_name]
    h0 = -0.5 + mesh.nodes @ np.asarray(gravity)
    r = engine.solve_richards_3d(mesh, soil=soil, gravity_direction=gravity, time=3600.0 * np.arange(25),
                                 initial_pressure_head=h0, nonlinear_solver=solver)
    return mesh, r, h0


EX2_INFLOW = 0.5e-5


@lru_cache(maxsize=None)
def unit_gradient(guess, engine=ENGINE):
    """EX2: 0.5 x 0.5 x 2 m at 2 x 2 x 8, inflow 0.5 Ks on z1, free drainage on z0, steady."""
    mesh = box_mesh(0.5, 0.5, 2.0, 2, 2, 8)
    r = engine.solve_steady_richards_3d(mesh, soil=FD_SOIL, gravity_direction=DOWN,
                                        inward_volumetric_flux={"z1": EX2_INFLOW}, free_drainage=("z0",),
                                        initial_pressure_head=guess)
    return mesh, r


EX2T_UNIT = (0.40 - 0.06) / (1.0 * 1e-5)


@lru_cache(maxsize=None)
def unit_gradient_transient(engine=ENGINE):
    """EX2T: EX2 from h = -2 m, dt = 0.2 units, 600 steps."""
    mesh = box_mesh(0.5, 0.5, 2.0, 2, 2, 8)
    r = engine.solve_richards_3d(mesh, soil=FD_SOIL, gravity_direction=DOWN, time=EX2T_UNIT * 0.2 * np.arange(601),
                                 initial_pressure_head=-2.0, inward_volumetric_flux={"z1": EX2_INFLOW},
                                 free_drainage=("z0",))
    return mesh, r


TILT_30 = (math.sin(math.radians(30.0)), 0.0, -math.cos(math.radians(30.0)))


@lru_cache(maxsize=None)
def unit_gradient_tilted(guess, engine=ENGINE):
    """EX2R: EX2 with g_hat 30 degrees in x-z: flux K* (-g_hat . n) on z1 and x0, free drainage on z0 and x1."""
    mesh = box_mesh(0.5, 0.5, 2.0, 2, 2, 8)
    g = np.array(TILT_30)
    flux = {"z1": EX2_INFLOW * float(-g @ [0, 0, 1]), "x0": EX2_INFLOW * float(-g @ [-1, 0, 0])}
    r = engine.solve_steady_richards_3d(mesh, soil=FD_SOIL, gravity_direction=TILT_30, inward_volumetric_flux=flux,
                                        free_drainage=("z0", "x1"), initial_pressure_head=guess)
    return mesh, r


@lru_cache(maxsize=None)
def water_table(engine=ENGINE):
    """EX3: 1 m box at 4 x 4 x 8, Celia soil, h = 0 on z0, steady from the guess -0.5 m."""
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 8)
    r = engine.solve_steady_richards_3d(mesh, soil=CELIA, gravity_direction=DOWN,
                                        prescribed_pressure_head={"z0": 0.0}, initial_pressure_head=-0.5)
    return mesh, r


def perturbed_box(n=3, amount=0.2, seed=20261224):
    """A 1 m box at n^3 whose nodes off the x and y faces move in x and y by up to ``amount`` of a cell."""
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    nodes = mesh.nodes.copy()
    rng = np.random.default_rng(seed)
    move = rng.uniform(-amount, amount, size=(len(nodes), 2)) / n
    for axis in (0, 1):
        inner = (nodes[:, axis] > 1e-12) & (nodes[:, axis] < 1 - 1e-12)
        nodes[inner, axis] += move[inner, axis]
    return Mesh3D(nodes, mesh.tets, mesh.boundary, mesh.regions, mesh.region_names, mesh.tagged_faces)


def fx_flux(points, normals):
    x, y = points[:, 0], points[:, 1]
    return 1e-6 * (1 + x + x ** 2 * y + 3 * x ** 4 + y ** 4 - x ** 2 * y ** 2)


FX_EXACT = 1e-6 * (1 + 1 / 2 + 1 / 6 + 3 / 5 + 1 / 5 - 1 / 9)


@lru_cache(maxsize=None)
def face_rule(engine=ENGINE):
    """FX (a): the polynomial flux on the top of the perturbed box, steady with h = -1 m on z0."""
    mesh = perturbed_box()
    r = engine.solve_steady_richards_3d(mesh, soil=FD_SOIL, gravity_direction=DOWN,
                                        prescribed_pressure_head={"z0": -1.0}, inward_volumetric_flux={"z1": fx_flux})
    return mesh, r


FX_T = 10 * 3600.0


def fx_time_poly(t):
    s = t / FX_T
    return EX2_INFLOW * (0.3 + 0.4 * s - 0.9 * s ** 2 + 2.0 * s ** 3 - 1.5 * s ** 4 + 0.6 * s ** 5)


def fx_time_integral(t0, t1):
    def prim(t):
        s = t / FX_T
        return EX2_INFLOW * FX_T * (0.3 * s + 0.2 * s ** 2 - 0.3 * s ** 3 + 0.5 * s ** 4 - 0.3 * s ** 5 + 0.1 * s ** 6)
    return prim(t1) - prim(t0)


@lru_cache(maxsize=None)
def time_rule(engine=ENGINE):
    """FX (b): a flux polynomial of degree 5 in t, a callback (points, normals, t), on EX2's top, 10 steps."""
    mesh = box_mesh(0.5, 0.5, 2.0, 2, 2, 8)
    r = engine.solve_richards_3d(mesh, soil=FD_SOIL, gravity_direction=DOWN, time=np.linspace(0.0, FX_T, 11),
                                 initial_pressure_head=math.log(0.5),
                                 inward_volumetric_flux={"z1": lambda p, n, t: np.full(len(p), fx_time_poly(t))},
                                 free_drainage=("z0",))
    return mesh, r


SAT_KS = {"lower": 1e-5, "upper": 4e-5}


def sat_soils():
    return {k: ExponentialGardner(residual_water_content=0.05, saturated_water_content=0.40, gardner_alpha=1.0,
                                  saturated_hydraulic_conductivity=v) for k, v in SAT_KS.items()}


def sat_head_data():
    return {"x0": lambda p: 5.0 + 0.3 * np.sin(np.pi * p[:, 1]) * np.cos(np.pi * p[:, 2]) - p[:, 2],
            "x1": lambda p: 4.0 - p[:, 2]}


def sat_mesh():
    return with_regions(box_mesh(1.0, 1.0, 1.0, 8, 8, 8), lambda c: c[:, 2] > 0.5)


def sat_held(mesh):
    """{node: H} of the held nodes (x0 and x1), H = h + z."""
    out = {}
    for tag, fn in sat_head_data().items():
        nodes = np.unique(mesh.tagged_faces[tag])
        for n, v in zip(nodes.tolist(), fn(mesh.nodes[nodes])):
            out[n] = float(v + mesh.nodes[n, 2])
    return out


@lru_cache(maxsize=None)
def saturated_steady(engine=ENGINE):
    mesh = sat_mesh()
    r = engine.solve_steady_richards_3d(mesh, soil=sat_soils(), gravity_direction=DOWN,
                                        prescribed_pressure_head=sat_head_data())
    return mesh, r


@lru_cache(maxsize=None)
def saturated_transient(engine=ENGINE):
    mesh = sat_mesh()
    H0 = np.full(mesh.num_nodes, 4.5)
    for n, v in sat_held(mesh).items():
        H0[n] = v
    h0 = H0 - mesh.nodes[:, 2]
    r = engine.solve_richards_3d(mesh, soil=sat_soils(), gravity_direction=DOWN, time=100.0 * np.arange(11),
                                 initial_pressure_head=h0, prescribed_pressure_head=sat_head_data(),
                                 specific_storage=1e-4, mass="consistent")
    return mesh, r, H0


# -- 6.2 closed forms ------------------------------------------------------------------------------------------------

def tracy_mesh(n, jitter=0.0):
    mesh = box_mesh(10.0, 10.0, 10.0, n, n, n)
    if not jitter:
        return mesh
    # TRSj: every interior node moved by its own draw of up to `jitter` of a cell in each direction (seed 20261224 at
    # every n; post hoc: the first reading, one vector for all nodes, sheared only the cells next to the faces)
    nodes = mesh.nodes.copy()
    idx = r3.grid_index(nodes, (n, n, n), (10.0, 10.0, 10.0))
    inner = np.all((idx > 0) & (idx < n), axis=1)
    rng = np.random.default_rng(20261224)
    nodes[inner] += rng.uniform(-jitter, jitter, size=(int(inner.sum()), 3)) * (10.0 / n)
    return Mesh3D(nodes, mesh.tets, mesh.boundary, mesh.regions, mesh.region_names, mesh.tagged_faces)


def tracy_data(case=TRACY, R=None):
    if R is None:
        return {"z1": lambda p: case.top_head(p[:, 0], p[:, 1]), "z0": case.reference_head}
    return {"z1": lambda p: case.top_head(*(p @ R)[:, :2].T), "z0": case.reference_head}


@lru_cache(maxsize=None)
def tracy_steady(n, jitter=0.0, rotate=False, engine=ENGINE):
    mesh = tracy_mesh(n, jitter)
    nodes0 = mesh.nodes
    g, R = DOWN, None
    if rotate:
        R = rotation()
        mesh, g = rotated(mesh, R)
    r = engine.solve_steady_richards_3d(mesh, soil=TRACY_SOIL, gravity_direction=g,
                                        prescribed_pressure_head=tracy_data(TRACY, R))
    exact = TRACY.pressure_head(*nodes0.T)
    e = r.pressure_head - exact
    # TRSj: the grid L2 on the node indices of the unmoved grid (the moved nodes keep their weights)
    l2 = r3.grid_l2(box_mesh(10.0, 10.0, 10.0, n, n, n).nodes, e, (n, n, n), (10.0,) * 3)
    return mesh, r, {"l2": l2, "max": float(np.max(np.abs(e))), "inflow": -float(r.outward_flow_rate["z1"])}


@lru_cache(maxsize=None)
def tracy_transient(n, divisions, engine=ENGINE):
    """From h = h_r with the top nodes at their boundary value, dt = tau/divisions, to tau."""
    mesh = tracy_mesh(n)
    h0 = np.full(mesh.num_nodes, TRACY.reference_head)
    top = np.isclose(mesh.nodes[:, 2], 10.0)
    h0[top] = TRACY.top_head(mesh.nodes[top, 0], mesh.nodes[top, 1])
    t = TAU * np.arange(divisions + 1) / divisions
    r = engine.solve_richards_3d(mesh, soil=TRACY_SOIL, gravity_direction=DOWN, time=t, initial_pressure_head=h0,
                                 prescribed_pressure_head=tracy_data())
    out = {}
    for frac in (0.2, 1.0):
        k = int(round(frac * divisions))
        e = r.pressure_head[k] - TRACY.pressure_head(*mesh.nodes.T, t[k])
        out[frac] = (r3.grid_l2(mesh.nodes, e, (n, n, n), (10.0,) * 3), float(np.max(np.abs(e))))
    return mesh, r, out


@lru_cache(maxsize=None)
def philip(n, engine=ENGINE):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    head = {tag: (lambda p: PHILIP.pressure_head(p[:, 0], p[:, 1], p[:, 2])) for tag in ("x0", "x1", "y0", "y1", "z0")}
    r = engine.solve_steady_richards_3d(mesh, soil=PHILIP_SOIL, gravity_direction=DOWN, prescribed_pressure_head=head,
                                        inward_volumetric_flux={"z1": PHILIP.inward_flux})
    e = r.pressure_head - PHILIP.pressure_head(*mesh.nodes.T)
    return mesh, r, {"l2": r3.grid_l2(mesh.nodes, e, (n, n, n), (1.0,) * 3), "max": float(np.max(np.abs(e))),
                     "inflow": -float(r.outward_flow_rate["z1"])}


# -- 6.3 3D against 2D ----------------------------------------------------------------------------------------------

LAYER_TAGS = {"x0": "left", "x1": "right", "z0": "bottom", "z1": "top"}


def layer_mesh(a, length, n):
    return box_mesh(a, a / n, length, n, 1, n)


def to_2d(mesh3, mesh2):
    """(N3,) the 2D node at (x, z) of each 3D node."""
    key = {(round(x, 9), round(z, 9)): k for k, (x, z) in enumerate(mesh2.nodes)}
    return np.array([key[(round(x, 9), round(z, 9))] for x, _y, z in mesh3.nodes])


def eqs_head(p):
    x, z = p[:, 0], p[:, -1]
    return 30.0 + 0.5 * x + np.sin(0.3 * x) * np.cosh(0.3 * z) - z


@lru_cache(maxsize=None)
def saturated_layer(engine=ENGINE):
    """EQS: the saturated layer (n = 8, a = L = 10 m) against the 2D engine."""
    m3, m2 = layer_mesh(10.0, 10.0, 8), rectangle_mesh(10.0, 10.0, 8, 8)
    soil = ExponentialGardner(residual_water_content=0.05, saturated_water_content=0.40, gardner_alpha=1.0,
                              saturated_hydraulic_conductivity=1e-5)
    r3d = engine.solve_steady_richards_3d(m3, soil=soil, gravity_direction=DOWN,
                                          prescribed_pressure_head={t: eqs_head for t in LAYER_TAGS})
    r2d = solve_steady_richards(m2, soil=soil, gravity_direction=(0.0, -1.0),
                                prescribed_pressure_head={t: eqs_head for t in LAYER_TAGS.values()})
    return m3, m2, r3d, r2d, 10.0 / 8


@lru_cache(maxsize=None)
def tracy_layer(n, engine=ENGINE):
    """EQL: the x-only Tracy steady case on the layer against the 2D engine at the same n."""
    m3, m2 = layer_mesh(10.0, 10.0, n), rectangle_mesh(10.0, 10.0, n, n)
    r3d = engine.solve_steady_richards_3d(m3, soil=TRACY_SOIL, gravity_direction=DOWN,
                                          prescribed_pressure_head={"z1": lambda p: TRACY_2D.top_head(p[:, 0]),
                                                                    "z0": TRACY_2D.reference_head})
    r2d = rc.tracy_steady(-2.0, n)[0]
    e = r3d.pressure_head - TRACY_2D.pressure_head(m3.nodes[:, 0], m3.nodes[:, 2])
    l2 = r3.grid_l2(m3.nodes, e, (n, 1, n), (10.0, 10.0 / n, 10.0))
    return m3, m2, r3d, r2d, l2


@lru_cache(maxsize=None)
def tracy_layer_transient(n=16, divisions=100, engine=ENGINE):
    """EQT: the x-only transient on the layer, dt = tau/100, against the 2D engine."""
    m3, m2 = layer_mesh(10.0, 10.0, n), rectangle_mesh(10.0, 10.0, n, n)
    t = TAU * np.arange(divisions + 1) / divisions
    data3 = {"z1": lambda p: TRACY_2D.top_head(p[:, 0]), "z0": TRACY_2D.reference_head}
    h3 = np.full(m3.num_nodes, TRACY_2D.reference_head)
    top = np.isclose(m3.nodes[:, 2], 10.0)
    h3[top] = TRACY_2D.top_head(m3.nodes[top, 0])
    r3d = engine.solve_richards_3d(m3, soil=TRACY_SOIL, gravity_direction=DOWN, time=t, initial_pressure_head=h3,
                                   prescribed_pressure_head=data3)
    h2 = np.full(m2.num_nodes, TRACY_2D.reference_head)
    top2 = np.isclose(m2.nodes[:, 1], 10.0)
    h2[top2] = TRACY_2D.top_head(m2.nodes[top2, 0])
    r2d = solve_richards(m2, soil=TRACY_SOIL, gravity_direction=(0.0, -1.0), time=t, initial_pressure_head=h2,
                         prescribed_pressure_head={"top": lambda p: TRACY_2D.top_head(p[:, 0]),
                                                   "bottom": TRACY_2D.reference_head})
    out = {}
    for frac in (0.2, 1.0):
        k = int(round(frac * divisions))
        e = r3d.pressure_head[k] - TRACY_2D.pressure_head(m3.nodes[:, 0], m3.nodes[:, 2], t[k])
        out[frac] = r3.grid_l2(m3.nodes, e, (n, 1, n), (10.0, 10.0 / n, 10.0))
    return m3, m2, r3d, r2d, out


@lru_cache(maxsize=None)
def celia(cells=1, nz=200, dt=600.0, mass="lumped", solver="newton", engine=ENGINE):
    """CEL: the Celia case on a 1 m column, dz = 5 mm, dt = 600 s, one day (``cells`` across)."""
    mesh = column_mesh(1.0, nz, cells)
    h0 = np.where(np.isclose(mesh.nodes[:, 2], 1.0), -0.75, -10.0)
    t = np.arange(0, round(86400 / dt) + 1) * dt
    r = engine.solve_richards_3d(mesh, soil=CELIA, gravity_direction=DOWN, time=t, initial_pressure_head=h0,
                                 prescribed_pressure_head={"z1": -0.75, "z0": -10.0}, mass=mass,
                                 nonlinear_solver=solver)
    return mesh, r, (cells / nz) ** 2


@lru_cache(maxsize=None)
def wetting_corner(cells, drained=True, engine=ENGINE):
    """MON2: 0.5 Ks onto the corner quarter of the top of a 1 m box (Gardner alpha 4 1/m), free drainage on z0,
    from a uniform -2 m, 48 steps of 1 h. theta 0.06-0.40 and Ks 1e-5 m/s are EX2's (not named by the
    registration). drained=False closes the bottom: the reviewer's addition, reported only."""
    mesh = box_mesh(1.0, 1.0, 1.0, cells, cells, cells)
    top = mesh.tagged_faces["z1"]
    c = mesh.nodes[top].mean(axis=1)
    corner = (c[:, 0] < 0.5) & (c[:, 1] < 0.5)
    tags = {k: v for k, v in mesh.tagged_faces.items() if k != "z1"}
    tags["patch"], tags["z1_dry"] = top[corner], top[~corner]
    mesh = with_tags(mesh, tags)
    soil = ExponentialGardner(residual_water_content=0.06, saturated_water_content=0.40, gardner_alpha=4.0,
                              saturated_hydraulic_conductivity=1e-5)
    r = engine.solve_richards_3d(mesh, soil=soil, gravity_direction=DOWN, time=3600.0 * np.arange(49),
                                 initial_pressure_head=-2.0, inward_volumetric_flux={"patch": 0.5e-5},
                                 free_drainage=("z0",) if drained else ())
    return mesh, r


# -- 6.4 columns ------------------------------------------------------------------------------------------------------

SY = rr.SY_COLUMN
SY_SOIL = gardner(rr.SY_SOIL)
SY_UNIT = SY.soil.time_unit()
SY_MARKS = (0.25, 1.0, 4.0)


@lru_cache(maxsize=None)
def sy_run(nz, solver="newton", rotate=False, end=4.0, engine=ENGINE):
    """SY on a column of nz cubic cells, dt = (25/nz)^2/100 units, to ``end`` units; errors at SY_MARKS."""
    mesh = column_mesh(SY.length, nz)
    steps_per_unit = round(100 * (nz / 25) ** 2)
    t = SY_UNIT * np.arange(0, round(end * steps_per_unit) + 1) / steps_per_unit
    z = mesh.nodes[:, 2].copy()
    g = DOWN
    if rotate:
        mesh, g = rotated(mesh, rotation())
    r = engine.solve_richards_3d(mesh, soil=SY_SOIL, gravity_direction=g, time=t, initial_pressure_head=SY.initial_head(z),
                                 prescribed_pressure_head={"z0": 0.0}, inward_volumetric_flux={"z1": SY.flux},
                                 nonlinear_solver=solver)
    errors = []
    for mark in SY_MARKS:
        if mark > end:
            continue
        k = int(round(mark * steps_per_unit))
        errors.append(float(np.max(np.abs(r.pressure_head[k] - SY.pressure_head(z, t[k])))))
    return mesh, r, errors


LAY_LAYERS = rc.LAY_LAYERS
LAY_FLUX = rc.LAY_FLUX


@lru_cache(maxsize=None)
def layered(nz, engine=ENGINE):
    mesh = with_regions(column_mesh(2.0, nz), lambda c: c[:, 2] > 1.0)
    r = engine.solve_steady_richards_3d(mesh, soil={"lower": gardner(rc.LAY_LOWER), "upper": gardner(rc.LAY_UPPER)},
                                        gravity_direction=DOWN, prescribed_pressure_head={"z0": 0.0},
                                        inward_volumetric_flux={"z1": LAY_FLUX})
    z = mesh.nodes[:, 2]
    error = float(np.max(np.abs(r.pressure_head - rr.layered_steady_head(LAY_LAYERS, LAY_FLUX, z))))
    return mesh, r, error, (2.0 / nz) ** 2


@lru_cache(maxsize=None)
def lysimeter(nz=100, end_units=80, prescribed_base=False, engine=ENGINE):
    """SP1: L = 10 m, Gardner alpha 1, from -5 m, top 0.5 Ks, a seepage base, dt = 1/50 unit, to 80 units.
    ``prescribed_base`` holds the base at h = 0 instead (injection I8: no switching)."""
    mesh = column_mesh(10.0, nz)
    t = SY_UNIT * np.arange(0, end_units * 50 + 1) / 50
    base = dict(prescribed_pressure_head={"z0": 0.0}) if prescribed_base else dict(seepage_face=("z0",))
    r = engine.solve_richards_3d(mesh, soil=SY_SOIL, gravity_direction=DOWN, time=t, initial_pressure_head=-5.0,
                                 inward_volumetric_flux={"z1": 0.5e-5}, **base)
    return mesh, r, (10.0 / nz) ** 2


# -- 6.5 seepage -----------------------------------------------------------------------------------------------------

DAM = rc.DAM                     # length 2.0, height 1.2, upstream 1.0, downstream 0.2


def dam_soil(alpha):
    return ExponentialGardner(residual_water_content=0.05, saturated_water_content=0.40, gardner_alpha=alpha,
                              saturated_hydraulic_conductivity=1e-5)


def dam_mesh(nx, ny, nz, width, pool_width=None):
    """The dam box 2.0 x width x 1.2: x0 split into the upstream pool (face centroid z < 1, and y < pool_width when
    given) and the rest; x1 into the downstream pool (z < 0.2) and the seepage tag."""
    m = box_mesh(DAM["length"], width, DAM["height"], nx, ny, nz)
    tags = {k: v for k, v in m.tagged_faces.items() if k not in ("x0", "x1")}
    x0, x1 = m.tagged_faces["x0"], m.tagged_faces["x1"]
    c0, c1 = m.nodes[x0].mean(axis=1), m.nodes[x1].mean(axis=1)
    pool = c0[:, 2] < DAM["upstream"]
    if pool_width is not None:
        pool &= c0[:, 1] < pool_width
    tags["upstream"], tags["x0_dry"] = x0[pool], x0[~pool]
    tags["downstream"], tags["seepage"] = x1[c1[:, 2] < DAM["downstream"]], x1[c1[:, 2] > DAM["downstream"]]
    return with_tags(m, tags)


@lru_cache(maxsize=None)
def dam(alpha, nx, ny, nz, width, pool_width=None, engine=ENGINE):
    mesh = dam_mesh(nx, ny, nz, width, pool_width)
    r = engine.solve_steady_richards_3d(mesh, soil=dam_soil(alpha), gravity_direction=DOWN, seepage_face=("seepage",),
                                        prescribed_pressure_head={"upstream": lambda p: DAM["upstream"] - p[:, 2],
                                                                  "downstream": lambda p: DAM["downstream"] - p[:, 2]})
    return mesh, r


def dam_measures(mesh, r, alpha, shape, width):
    h = np.asarray(r.pressure_head)
    q = -float(r.outward_flow_rate["upstream"])
    lengths = (DAM["length"], width, DAM["height"])
    identity = r3.kirchhoff_discharge_3d(mesh.nodes, h, shape, lengths, alpha, 1e-5)
    soil = rr.GardnerSoil(0.05, 0.40, alpha, 1e-5)
    res = r3.steady_residual(mesh.nodes, mesh.tets, h, soil.conductivity)
    nodes = np.asarray(r.seepage_nodes["seepage"])
    scale = sum(abs(v) for v in r.outward_flow_rate.values())
    on = h[nodes] == 0.0
    d_state = bool(np.all(h[nodes][~on] <= 10 * 1e-8) and np.all(-res[nodes][on] >= -10 * 1e-10 * scale))
    flagged = np.asarray(r.seepage_active["seepage"])
    a_reported = bool(np.all(h[nodes][~flagged] <= 1e-7) and np.all(h[nodes][flagged] == 0.0))
    return {"Q": q, "identity_defect": abs(identity / q - 1), "a_reported": a_reported, "d_state": d_state,
            "active_nodes": int(on.sum())}
