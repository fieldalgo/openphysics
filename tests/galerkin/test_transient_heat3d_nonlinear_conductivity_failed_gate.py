# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The registered transient 3D k(T) gate that failed, in full (registered 2026-12-07 before the results).

- X3 time order: box_mesh(1, 1, 1, 8, 8, 8), T = 300 + 50 sin(pi x) sin(pi y) sin(pi z) (1 + sin(t / 200 s)),
  exponential k, c 1e6, 300 K on every face, 0 - 400 s, dt = 400/8, /16, /32, /64, the source sampled by the solver at
  each interval's midpoint; d_j = max|T_dt - T_dt/2| at 400 s: log2(d1/d2) and log2(d2/d3) each >= 0.9. Measured
  0.28 and 0.74 (d = 0.087, 0.072, 0.043 K).
This file fails; it is kept as its own commit outside the landing batch (the coordinating session's rule for
failed gates). Do not change the numbers here.
"""

import math

import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.thermal import ThermalConductivityModel
from galerkin.transient_heat3d import solve_transient_heat_3d

K0, B, T0, C = 10.0, 2e-3, 300.0, 1e6
EXPONENTIAL = ThermalConductivityModel(lambda t: K0*np.exp(B*(t-T0)), (200.0, 900.0),
                                       derivative=lambda t: K0*B*np.exp(B*(t-T0)))


def final(intervals):
    mesh = box_mesh(1.0, 1.0, 1.0, 8, 8, 8)
    cx, cy, cz = mesh.nodes[mesh.tets].mean(axis=1).T
    sx, sy, sz = np.sin(np.pi*cx), np.sin(np.pi*cy), np.sin(np.pi*cz)

    def amplitude(t):
        return 50*(1+np.sin(t/200))

    def source(t):
        a, s = amplitude(t), sx*sy*sz
        temp = T0+a*s
        gradient2 = (a*np.pi)**2*((np.cos(np.pi*cx)*sy*sz)**2+(sx*np.cos(np.pi*cy)*sz)**2+(sx*sy*np.cos(np.pi*cz))**2)
        k = K0*np.exp(B*(temp-T0))
        return C*50*np.cos(t/200)/200*s-B*k*gradient2+k*3*np.pi**2*a*s

    x, y, z = mesh.nodes.T
    boundary = np.flatnonzero(np.any((mesh.nodes == 0) | (mesh.nodes == 1.0), axis=1))
    result = solve_transient_heat_3d(
        mesh, thermal_conductivity=EXPONENTIAL, volumetric_heat_capacity=C, time=np.linspace(0.0, 400.0, intervals+1),
        initial_temperature=T0+amplitude(0.0)*np.sin(np.pi*x)*np.sin(np.pi*y)*np.sin(np.pi*z),
        prescribed_temperature={int(i): T0 for i in boundary}, heat_source_density=source)
    return result.temperature[-1]


def test_x3_time_order():
    finals = [final(d) for d in (8, 16, 32, 64)]
    d = [float(np.max(np.abs(a-b))) for a, b in zip(finals, finals[1:])]
    assert all(math.log2(a/b) >= 0.9 for a, b in zip(d, d[1:])), d
