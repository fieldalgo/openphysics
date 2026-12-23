# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered cases of galerkin.richards (gates of test_richards.py and test_richards_convergence.py).

Each builder returns the engine's result with what the gate compares it with; runs shared by several gates are
cached per process. Strips are one element across and dz wide on every level (amendment 1, 12.1). z is up and
g_hat = (0, -1). The analytical references are in richards_references.py.
"""
from functools import lru_cache
import math

import numpy as np

import richards_references as rr
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.richards import ExponentialGardner, VanGenuchtenMualem, solve_richards, solve_steady_richards

DOWN = (0.0, -1.0)


def gardner(soil):
    return ExponentialGardner(residual_water_content=soil.residual_water_content,
                              saturated_water_content=soil.saturated_water_content, gardner_alpha=soil.alpha,
                              saturated_hydraulic_conductivity=soil.saturated_conductivity)


CELIA = VanGenuchtenMualem(residual_water_content=0.102, saturated_water_content=0.368, van_genuchten_alpha=3.35,
                           van_genuchten_exponent=2.0, saturated_hydraulic_conductivity=9.22e-5, pore_connectivity=0.5)
SY_SOIL = gardner(rr.SY_SOIL)


def strip(length, nz, regions=None):
    """A column [0, dz] x [0, length], one element across; ``regions`` (z -> bool upper) gives two regions."""
    m = rectangle_mesh(length / nz, length, 1, nz)
    if regions is None:
        return m
    c = m.nodes[m.triangles].mean(axis=1)
    return Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, regions(c[:, 1]).astype(int), ["lower", "upper"])


def column(mesh, values):
    """Values at the left nodes of a strip, sorted by z, with those z."""
    left = np.nonzero(np.isclose(mesh.nodes[:, 0], 0.0))[0]
    order = np.argsort(mesh.nodes[left, 1])
    return mesh.nodes[left[order], 1], np.asarray(values)[..., left[order]]


def grid_l2(mesh, error, n):
    """Trapezoid-weighted nodal RMS on rectangle_mesh(a, a, n, n)."""
    w = np.ones((n + 1, n + 1))
    w[0, :] *= 0.5
    w[-1, :] *= 0.5
    w[:, 0] *= 0.5
    w[:, -1] *= 0.5
    return float(math.sqrt(np.sum((w / w.sum()).ravel() * np.asarray(error) ** 2)))


# -- FD, FDT, LAY -------------------------------------------------------------------------------------------------

FD_SOIL = ExponentialGardner(residual_water_content=0.06, saturated_water_content=0.40, gardner_alpha=1.0,
                             saturated_hydraulic_conductivity=1e-5)


def free_drainage_steady(nz):
    mesh = strip(2.0, nz)
    width = 2.0 / nz
    r = solve_steady_richards(mesh, soil=FD_SOIL, gravity_direction=DOWN, inward_volumetric_flux={"top": 0.5e-5},
                              free_drainage=("bottom",), initial_pressure_head=-1.0)
    return mesh, r, width


@lru_cache(maxsize=None)
def free_drainage_transient(nz=40):
    mesh = strip(2.0, nz)
    unit = (0.40 - 0.06) / (1.0 * 1e-5)
    t = unit * 0.05 * np.arange(0, 1201)
    r = solve_richards(mesh, soil=FD_SOIL, gravity_direction=DOWN, time=t, initial_pressure_head=-2.0,
                       inward_volumetric_flux={"top": 0.5e-5}, free_drainage=("bottom",))
    return mesh, r, 2.0 / nz


LAY_LOWER = rr.GardnerSoil(0.05, 0.40, 2.0, 1.0e-5)
LAY_UPPER = rr.GardnerSoil(0.05, 0.40, 0.5, 2.0e-6)
LAY_LAYERS = [(1.0, LAY_LOWER), (2.0, LAY_UPPER)]
LAY_FLUX = 1.0e-6


@lru_cache(maxsize=None)
def layered(nz):
    mesh = strip(2.0, nz, regions=lambda z: z > 1.0)
    r = solve_steady_richards(mesh, soil={"lower": gardner(LAY_LOWER), "upper": gardner(LAY_UPPER)},
                              gravity_direction=DOWN, prescribed_pressure_head={"bottom": 0.0},
                              inward_volumetric_flux={"top": LAY_FLUX})
    z, h = column(mesh, r.pressure_head)
    return mesh, r, float(np.max(np.abs(h - rr.layered_steady_head(LAY_LAYERS, LAY_FLUX, z)))), 2.0 / nz


# -- SY, SYt, ROT -------------------------------------------------------------------------------------------------

SY = rr.SY_COLUMN
SY_UNIT = SY.soil.time_unit()
SY_MARKS = (0.25, 1.0, 4.0)


def rotated(mesh, angle):
    c, s = math.cos(angle), math.sin(angle)
    nodes = mesh.nodes @ np.array([[c, s], [-s, c]])
    return Mesh(nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges), (s, -c)


@lru_cache(maxsize=None)
def sy_run(nz, steps_per_unit=None, angle=0.0, solver="picard"):
    """SY on a strip of nz cells; dt = (25/nz)^2/100 units unless steps_per_unit is given; errors at SY_MARKS."""
    mesh = strip(SY.length, nz)
    steps_per_unit = round(100 * (nz / 25) ** 2) if steps_per_unit is None else steps_per_unit
    t = SY_UNIT * np.arange(0, 4 * steps_per_unit + 1) / steps_per_unit
    z = mesh.nodes[:, 1].copy()
    g = DOWN
    if angle:
        mesh, g = rotated(mesh, angle)
    r = solve_richards(mesh, soil=SY_SOIL, gravity_direction=g, time=t, initial_pressure_head=SY.initial_head(z),
                       prescribed_pressure_head={"bottom": 0.0}, inward_volumetric_flux={"top": SY.flux},
                       nonlinear_solver=solver)
    errors = []
    for mark in SY_MARKS:
        k = int(round(mark * steps_per_unit))
        errors.append(float(np.max(np.abs(r.pressure_head[k] - SY.pressure_head(z, t[k])))))
    return mesh, r, errors


# -- Tracy ---------------------------------------------------------------------------------------------------------

def tracy_mesh(n):
    return rectangle_mesh(10.0, 10.0, n, n)


def _tracy_data(case):
    return {"top": lambda p: case.top_head(p[:, 0]), "bottom": case.reference_head}


@lru_cache(maxsize=None)
def tracy_steady(reference_head, n):
    case = rr.tracy_case(reference_head)
    mesh = tracy_mesh(n)
    r = solve_steady_richards(mesh, soil=gardner(case.soil()), gravity_direction=DOWN,
                              prescribed_pressure_head=_tracy_data(case))
    x, z = mesh.nodes[:, 0], mesh.nodes[:, 1]
    exact = case.pressure_head(x, z)
    e = r.pressure_head - exact
    ek = np.exp(case.alpha * r.pressure_head) - np.exp(case.alpha * exact)
    return r, {"l2": grid_l2(mesh, e, n), "max": float(np.max(np.abs(e))), "l2_kr": grid_l2(mesh, ek, n)}


@lru_cache(maxsize=None)
def tracy_transient(n, divisions, solver="picard"):
    """The smooth case from h = h_r (top nodes at their boundary value), dt = tau/divisions, to tau."""
    case = rr.tracy_case(-2.0)
    tau = case.slowest_decay_time
    mesh = tracy_mesh(n)
    h0 = np.full(mesh.num_nodes, case.reference_head)
    top = np.isclose(mesh.nodes[:, 1], 10.0)
    h0[top] = case.top_head(mesh.nodes[top, 0])
    t = tau * np.arange(0, divisions + 1) / divisions
    r = solve_richards(mesh, soil=gardner(case.soil()), gravity_direction=DOWN, time=t, initial_pressure_head=h0,
                       prescribed_pressure_head=_tracy_data(case), nonlinear_solver=solver)
    out = {}
    for frac in (0.2, 1.0):
        k = int(round(frac * divisions))
        out[frac] = grid_l2(mesh, r.pressure_head[k] - case.pressure_head(mesh.nodes[:, 0], mesh.nodes[:, 1], t[k]),
                            n)
    return mesh, r, out


# -- Celia ---------------------------------------------------------------------------------------------------------

@lru_cache(maxsize=None)
def celia(solver="picard", mass="lumped", nz=200, dt=600.0):
    mesh = strip(1.0, nz)
    h0 = np.where(np.isclose(mesh.nodes[:, 1], 1.0), -0.75, -10.0)
    t = np.arange(0, round(86400 / dt) + 1) * dt
    r = solve_richards(mesh, soil=CELIA, gravity_direction=DOWN, time=t, initial_pressure_head=h0,
                       prescribed_pressure_head={"top": -0.75, "bottom": -10.0}, nonlinear_solver=solver, mass=mass)
    return mesh, r, 1.0 / nz


# -- seepage ---------------------------------------------------------------------------------------------------------

@lru_cache(maxsize=None)
def lysimeter(nz=100):
    mesh = strip(10.0, nz)
    unit = SY_UNIT
    t = unit * np.arange(0, 80 * 50 + 1) / 50
    r = solve_richards(mesh, soil=SY_SOIL, gravity_direction=DOWN, time=t, initial_pressure_head=-5.0,
                       inward_volumetric_flux={"top": 0.5e-5}, seepage_face=("bottom",))
    return mesh, r, 10.0 / nz


DAM = {"length": 2.0, "height": 1.2, "upstream": 1.0, "downstream": 0.2}


def dam_mesh(nx, ny):
    m = rectangle_mesh(DAM["length"], DAM["height"], nx, ny)
    tags = {k: v for k, v in m.boundary_edges.items() if k in ("top", "bottom")}
    left, right = m.boundary_edges["left"], m.boundary_edges["right"]
    mid_l = m.nodes[left].mean(axis=1)[:, 1]
    mid_r = m.nodes[right].mean(axis=1)[:, 1]
    tags["upstream"] = left[mid_l < DAM["upstream"]]
    tags["left_dry"] = left[mid_l > DAM["upstream"]]
    tags["downstream"] = right[mid_r < DAM["downstream"]]
    tags["seepage"] = right[mid_r > DAM["downstream"]]
    return Mesh(m.nodes, m.triangles, m.boundary, tags)


@lru_cache(maxsize=None)
def dam(alpha, nx=80, ny=48):
    mesh = dam_mesh(nx, ny)
    soil = ExponentialGardner(residual_water_content=0.05, saturated_water_content=0.40, gardner_alpha=alpha,
                              saturated_hydraulic_conductivity=1e-5)
    r = solve_steady_richards(mesh, soil=soil, gravity_direction=DOWN, seepage_face=("seepage",),
                              prescribed_pressure_head={"upstream": lambda p: DAM["upstream"] - p[:, 1],
                                                        "downstream": lambda p: DAM["downstream"] - p[:, 1]})
    return mesh, r, soil


def kirchhoff_discharge(mesh, h, alpha, ks=1e-5):
    """(1/L)[int Phi(h(0, z)) dz - int Phi(h(L, z)) dz], trapezoid over the face nodes."""
    soil = rr.GardnerSoil(0.05, 0.40, alpha, ks)
    out = []
    for x in (0.0, DAM["length"]):
        face = np.nonzero(np.isclose(mesh.nodes[:, 0], x))[0]
        face = face[np.argsort(mesh.nodes[face, 1])]
        out.append(np.trapezoid(soil.kirchhoff_potential(h[face]), mesh.nodes[face, 1]))
    return (out[0] - out[1]) / DAM["length"]


# -- VG2D ------------------------------------------------------------------------------------------------------------

@lru_cache(maxsize=None)
def vg2d(solver):
    m = rectangle_mesh(1.0, 0.6, 40, 24)
    top = m.boundary_edges["top"]
    mid = m.nodes[top].mean(axis=1)[:, 0]
    tags = {k: v for k, v in m.boundary_edges.items() if k != "top"}
    tags["patch"] = top[np.abs(mid - 0.5) <= 0.1]
    tags["top_dry"] = top[np.abs(mid - 0.5) > 0.1]
    mesh = Mesh(m.nodes, m.triangles, m.boundary, tags)
    t = 300.0 * np.arange(0, 25)
    r = solve_richards(mesh, soil=CELIA, gravity_direction=DOWN, time=t, initial_pressure_head=-2.0,
                       inward_volumetric_flux={"patch": 0.1 * 9.22e-5}, free_drainage=("bottom",),
                       nonlinear_solver=solver)
    return mesh, r


# -- balances -------------------------------------------------------------------------------------------------------

def m2(result):
    """|W_end - W_0 - sum dt x net inflow| / sum dt x sum of |tag rate|."""
    dt = np.diff(result.time)
    rates = np.array([np.asarray(v)[1:] for v in result.outward_flow_rate_per_depth.values()])
    net_in = -rates.sum(axis=0)
    exchanged = float(np.sum(dt * np.abs(rates).sum(axis=0)))
    w = np.asarray(result.stored_water_per_depth)
    return abs(w[-1] - w[0] - math.fsum(dt * net_in)) / exchanged


def large_step_residuals(result, limit=1e-6):
    s = np.abs(np.asarray(result.mass_balance_step_residual))
    return [(int(k), float(s[k])) for k in np.nonzero(s > limit)[0]]
