# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Phase change by the enthalpy method, solved with galerkin and scikit-fem on the same mesh.

Gate P8 of tests/galerkin/test_phase_change.py (registered 2026-12-16): the two-phase Neumann problem of P7
on the distorted strip n_x = 64 (4 x 0.25 m, interior nodes moved up to 0.2 h, numpy default_rng(7)), the
first 20 of its 128 steps. scikit-fem assembles the stiffness of k = 1 and the lumped mass from its own P1
basis; the enthalpy, temperature and Kirchhoff laws are written here, and the nonlinear system of every
step is solved by a different iteration, a linear relaxation (M/dt + mu K1) dH = -R with mu the largest
du/dH, until the temperature increment is <= 1e-13 K. The discrete problem is monotone, so its solution is
unique and the two must agree: temperatures within 1e-9 of the temperature scale, enthalpy within 1e-9 L.
Measured 5.1e-14 and 2.9e-12. Code-to-code evidence written by the same author as the engine; the
analytical gates are in test_phase_change.py.
"""
import numpy as np
import pytest
from crosscheck import Stopwatch, emit, make_record, observable, require_tool
from scipy.linalg import lu_factor, lu_solve

from galerkin.phase_change import solve_phase_change_heat
from test_phase_change import TM, TW, TWO, distorted_strip

SAME = 1e-9
STEPS = 20


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _reference(skfem, mesh, times):
    from skfem.models.poisson import laplace, mass
    m = skfem.MeshTri(mesh.nodes.T.copy(), np.asarray(mesh.triangles).T.copy())
    basis = skfem.Basis(m, skfem.ElementTriP1())
    stiffness = laplace.assemble(basis).toarray()
    lumped = np.asarray(mass.assemble(basis).sum(axis=1)).ravel()
    ks, kl, cs, cl, latent = TWO.ks, TWO.kl, TWO.cs, TWO.cl, TWO.L

    def enthalpy(T):
        return np.where(T <= TM, cs * (T - TM), latent + cl * (T - TM))

    def temperature(H):
        return np.where(H <= 0, TM + H / cs, np.where(H >= latent, TM + (H - latent) / cl, TM))

    def kirchhoff(H):
        return np.where(H <= 0, ks, kl) * (temperature(H) - TM)

    x = mesh.nodes[:, 0]
    left = np.array(sorted(int(i) for i in mesh.boundary["left"]))
    free = np.setdiff1d(np.arange(len(x)), left)
    H = enthalpy(TWO.temperature(x, times[0]))
    mu = max(ks, kl) / min(cs, cl)
    history, iterations = [H.copy()], 0
    for t_old, t in zip(times, times[1:]):
        old = H.copy()
        H[left] = enthalpy(np.full(len(left), TW))
        factor = lu_factor((np.diag(lumped / (t - t_old)) + mu * stiffness)[np.ix_(free, free)])
        for _ in range(20000):
            residual = lumped / (t - t_old) * (H - old) + stiffness @ kirchhoff(H)
            before = temperature(H)
            H[free] += lu_solve(factor, -residual[free])
            iterations = max(iterations, _ + 1)
            if np.abs(temperature(H) - before).max() <= 1e-13:
                break
        history.append(H.copy())
    history = np.array(history)
    return temperature(history), history, iterations


def test_p8_same_discretization(skfem):
    mesh = distorted_strip(64)
    times = np.linspace(0.01, 0.25, 129)[:STEPS + 1]
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve_phase_change_heat(
            mesh, thermal_conductivity={"solid": TWO.ks, "liquid": TWO.kl},
            volumetric_heat_capacity={"solid": TWO.cs, "liquid": TWO.cl}, volumetric_latent_heat=TWO.L,
            solidus_temperature=TM, liquidus_temperature=TM, time=times,
            initial_temperature=TWO.temperature(mesh.nodes[:, 0], times[0]),
            prescribed_temperature={int(i): TW for i in mesh.boundary["left"]})
    with clock("reference"):
        temperature, enthalpy, iterations = _reference(skfem, mesh, times)
    t_diff = float(np.abs(ours.temperature - temperature).max()) / TWO.scale()
    h_diff = float(np.abs(ours.volumetric_enthalpy - enthalpy).max()) / TWO.L
    assert t_diff <= SAME and h_diff <= SAME
    emit(make_record(
        case="heat-p1-phase-change-enthalpy",
        analytical_acceptance="tests/galerkin/test_phase_change.py (docs/packages/galerkin/phase_change.md)",
        stopwatch=clock,
        physics="2D transient heat conduction with isothermal solid-liquid phase change (enthalpy method)",
        api="galerkin.phase_change.solve_phase_change_heat",
        discretization="P1 triangles, nodal enthalpy, Kirchhoff stiffness, lumped mass, backward Euler, "
                       "semismooth Newton",
        tool="scikit-fem", tool_discretization="ElementTriP1 laplace and row-summed mass, own enthalpy laws, "
                                               "linear relaxation",
        matched=["same nodes and triangles (distorted 4 x 0.25 m strip, 64 x 4 cells, rng seed 7)",
                 "k 2 / 1 W/(m K), c 1.5 / 1 J/(m^3 K) solid / liquid, L 10 J/m^3, T_m 273.15 K",
                 "283.15 K on the left edge, the exact Neumann field at 0.01 s, 20 steps of 1.875e-3 s"],
        not_matched=[f"nonlinear solve: galerkin semismooth Newton, the reference a linear relaxation "
                     f"(at most {iterations} iterations per step); the discrete solution is unique"],
        observables=[observable("nodal temperature", "K", "max difference over T_w - T_i", t_diff, SAME),
                     observable("nodal enthalpy", "J/m^3", "max difference over L", h_diff, SAME)]))
