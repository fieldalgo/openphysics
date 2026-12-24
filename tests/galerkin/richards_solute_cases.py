# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered cases of galerkin.richards_solute (test_richards_solute.py and test_richards_solute_convergence.py).

UG is the unit-gradient Gardner column (h = -1 m is the exact steady state, in the P1 space); G the Gardner column of
the atmospheric gates; C the Celia soil; D the 2 x 1 m dam. Strips are one element across; z is up and
g_hat = (0, -1). Runs shared by several gates are cached per process.
"""
from functools import lru_cache
import math

import numpy as np

from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.richards import AtmosphericBoundary, ExponentialGardner, VanGenuchtenMualem, solve_steady_richards
from galerkin.richards_solute import Solute, solve_richards_solute

DOWN = (0.0, -1.0)
KS = 1e-5
G_SOIL = ExponentialGardner(residual_water_content=0.06, saturated_water_content=0.40, gardner_alpha=1.0,
                            saturated_hydraulic_conductivity=KS)
UNIT = (0.40 - 0.06) / KS                       # 34000 s
CELIA_KS = 9.22e-5
CELIA = VanGenuchtenMualem(residual_water_content=0.102, saturated_water_content=0.368, van_genuchten_alpha=3.35,
                           van_genuchten_exponent=2.0, saturated_hydraulic_conductivity=CELIA_KS,
                           pore_connectivity=0.5)
UG_Q = KS * math.exp(-1.0)
UG_THETA = 0.06 + 0.34 * math.exp(-1.0)
UG_V = UG_Q / UG_THETA
AL, AT, DW = 0.02, 0.002, 2e-9
UG_DM = DW * UG_THETA ** (7.0 / 3.0) / 0.40 ** 2
UG_D = AL * UG_V + UG_DM
RHO, KD = 1500.0, 1e-4
EPS = np.finfo(float).eps

#: the uniform-concentration solute of 15.1: every term on
UNIFORM = Solute(name="u", diffusion_coefficient=DW, longitudinal_dispersivity=AL, transverse_dispersivity=AT,
                 distribution_coefficient=KD)
ISO = Solute(name="u", diffusion_coefficient=DW, longitudinal_dispersivity=0.02, transverse_dispersivity=0.02)
UG_SOLUTE = Solute(name="u", diffusion_coefficient=DW, longitudinal_dispersivity=AL, transverse_dispersivity=AT)


def strip(length, nz):
    return rectangle_mesh(length / nz, length, 1, nz)


def atm(q, critical=None, ponding=None):
    return AtmosphericBoundary(potential_inward_volumetric_flux=q, critical_pressure_head=critical,
                               ponding_pressure_head=ponding)


def gardner_d(alpha=10.0):
    return ExponentialGardner(residual_water_content=0.05, saturated_water_content=0.40, gardner_alpha=alpha,
                              saturated_hydraulic_conductivity=KS)


def emax(length):
    return 1.0 / math.expm1(length)


def order(e1, e2):
    return math.log(e1 / e2) / math.log(2.0)


def rms(v):
    return float(np.sqrt(np.mean(np.asarray(v) ** 2)))


# -- flows --------------------------------------------------------------------------------------------------------

def tu1_flow(iteration_limit=100):
    m = strip(1.0, 50)
    t = np.arange(0, 49) * 1800.0
    rain = lambda p, n, tt: np.full(len(p), 0.5 * CELIA_KS if tt < 21600.0 else 0.0)
    return m, dict(soil=CELIA, gravity_direction=DOWN, time=t, initial_pressure_head=-1.0,
                   inward_volumetric_flux={"top": rain}, free_drainage=("bottom",), iteration_limit=iteration_limit)


def tu2_flow():
    m = strip(2.0, 50)
    t = np.arange(0, 401) * (UNIT / 100)
    q = lambda p, n, tt: np.full(len(p), 2 * KS if tt < 3 * UNIT else 0.0)
    bottom = lambda p, tt: np.full(len(p), 0.0 if tt <= 3 * UNIT * (1 + 1e-12) else 2.5)
    return m, dict(soil=G_SOIL, gravity_direction=DOWN, time=t, initial_pressure_head=-m.nodes[:, 1],
                   prescribed_pressure_head={"bottom": bottom}, atmospheric_boundary={"top": atm(q)})


class Pulse:
    """Rain 0.5 Ks for 2 h, then 0, with its exact integral (AS3)."""
    rate, end = 0.5 * KS, 7200.0

    def integral(self, points, normals, t0, t1):
        return np.full(len(points), self.rate * max(0.0, min(t1, self.end) - min(t0, self.end)))


@lru_cache(maxsize=None)
def _dam_steady(atmospheric):
    m = rectangle_mesh(2.0, 1.0, 80, 40)
    extra = {"atmospheric_boundary": {"top": atm(0.0)}} if atmospheric else {}
    s = solve_steady_richards(m, soil=gardner_d(), gravity_direction=DOWN,
                              water_level_elevation={"left": 1.0, "right": 0.2}, **extra)
    return m, np.asarray(s.pressure_head)


def tu3_flow():
    m, h0 = _dam_steady(True)
    return m, dict(soil=gardner_d(), gravity_direction=DOWN, time=np.arange(0, 49) * 300.0, initial_pressure_head=h0,
                   water_level_elevation={"left": 1.0, "right": 0.2}, atmospheric_boundary={"top": atm(Pulse())})


def tu4_flow():
    m, h0 = _dam_steady(False)
    right = lambda tt: 0.2 + 0.4 * min(tt / 6000.0, 1.0)
    return m, dict(soil=gardner_d(), gravity_direction=DOWN, time=np.arange(0, 21) * 600.0, initial_pressure_head=h0,
                   water_level_elevation={"left": 1.0, "right": right}, specific_storage=1e-3)


def ug_flow(nz, dt, end):
    m = strip(1.0, nz)
    t = np.arange(0, int(round(end / dt)) + 1) * dt
    return m, dict(soil=G_SOIL, gravity_direction=DOWN, time=t, initial_pressure_head=-1.0,
                   inward_volumetric_flux={"top": UG_Q}, free_drainage=("bottom",))


def te_flow(case):
    m = strip(1.0, 50)
    q = -2 * emax(1.0) * KS
    steps = 201 if case == "TE1" else 2001
    extra = {} if case == "TE1" else {"prescribed_pressure_head": {"bottom": 0.0}}
    return m, dict(soil=G_SOIL, gravity_direction=DOWN, time=np.arange(0, steps) * UNIT / 100,
                   initial_pressure_head=-m.nodes[:, 1], atmospheric_boundary={"top": atm(q, -5.0)}, **extra)


def strip_value(px):
    d = np.abs(np.asarray(px) - 0.5)
    return np.where(np.isclose(d, 0.1, atol=1e-12), 0.5, np.where(d < 0.1, 1.0, 0.0))


def tw_flow(nx, ny, dt, end=43200.0, mesh=None):
    m = rectangle_mesh(1.0, 2.0, nx, ny) if mesh is None else mesh
    t = np.arange(0, int(round(end / dt)) + 1) * dt
    return m, dict(soil=G_SOIL, gravity_direction=DOWN, time=t, initial_pressure_head=-1.0,
                   inward_volumetric_flux={"top": UG_Q}, free_drainage=("bottom",))


def tw_run(m, kw, aL=AL, aT=AT, advection="upwind", courant=None):
    sol = Solute(name="u", diffusion_coefficient=DW, longitudinal_dispersivity=aL, transverse_dispersivity=aT)
    return solve_richards_solute(m, solutes=(sol,), initial_concentration={"u": 0.0},
                                 prescribed_concentration={"top": {"u": lambda p, t: strip_value(p[:, 0])}},
                                 advection=advection, maximum_courant_number=courant, **kw)


def rotated(mesh, degrees):
    a = math.radians(degrees)
    rot = np.array([[math.cos(a), math.sin(a)], [-math.sin(a), math.cos(a)]])
    return Mesh(mesh.nodes @ rot, mesh.triangles, mesh.boundary, mesh.boundary_edges), rot


def stored_water(result, mesh, soil):
    """(S+1, N) lumped storage sum_e |e|/3 W_e(h_i) of a one-soil mesh (no S_s), assembled here."""
    nodes, tris = np.asarray(mesh.nodes), np.asarray(mesh.triangles)
    p = nodes[tris]
    area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                        - (p[:, 1, 1] - p[:, 0, 1]) * (p[:, 2, 0] - p[:, 0, 0]))
    mass = np.bincount(tris.ravel(), weights=np.repeat(area / 3.0, 3), minlength=len(nodes))
    return np.array([mass * soil.water_content(pressure_head=h) for h in np.asarray(result.flow.pressure_head)])
