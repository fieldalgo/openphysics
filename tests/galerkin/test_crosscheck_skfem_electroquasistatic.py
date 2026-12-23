# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent scikit-fem reference for galerkin's electroquasistatic solves (C9), at moderate contrast.

Registered before the code: conductivities within a factor 1e3 of each other, the same mesh and P1 space, the
materials classified by scikit-fem's own cell centroids. The potential at one frequency and the admittance agree to
1e-9, one backward-Euler step to 1e-10 of the applied voltage. A whole run of 320 SDIRK2 steps over two relaxation
times agrees with SciPy's Radau (rtol 1e-10) on the scikit-fem matrices to 1e-5 of the applied voltage.
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0
from scipy.integrate import solve_ivp

from crosscheck import Stopwatch, emit, make_record, observable, require_tool
from electroquasistatic_cases import floating_block
from galerkin.electroquasistatic import (admittance_matrix, solve_harmonic_electroquasistatic,
                                         solve_transient_electroquasistatic)
from galerkin.electroquasistatic3d import (admittance_matrix_3d, solve_harmonic_electroquasistatic_3d,
                                           solve_transient_electroquasistatic_3d)

SIGMA, EPS = (1e-14, 1e-11), (4.0, 2.0)                 # the block, the surroundings: still relaxing after two tau


def skfem_matrices(sk, mesh, dimension, limits):
    """(conduction K, capacitance C) with the materials taken from scikit-fem's cell centroids."""
    from skfem.helpers import dot, grad
    if dimension == 2:
        refmesh, element = sk.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy(), sort_t=False), sk.ElementTriP1()
    else:
        refmesh, element = sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy(), sort_t=False), sk.ElementTetP1()
    basis = sk.Basis(refmesh, element)
    centre = refmesh.p[:, refmesh.t].mean(axis=1)
    h, last = limits
    block = np.all((centre > h) & (centre < 1 - h), axis=0) & (centre[-1] < last)

    @sk.BilinearForm
    def form(u, v, w):
        return w.k * dot(grad(u), grad(v))

    def assemble(values):
        return form.assemble(basis, k=np.broadcast_to(np.where(block, *values)[:, None], basis.dx.shape)).tocsr()
    return assemble(SIGMA), epsilon_0 * assemble(EPS), refmesh.p[-1]


@pytest.mark.parametrize("dimension", [2, 3])
def test_c9_same_mesh_harmonic_and_transient(dimension):
    sk = require_tool("scikit-fem")
    clock = Stopwatch()
    n = 8 if dimension == 2 else 5
    mesh, block, bottom, top = floating_block(dimension, n)
    kw = dict(relative_permittivity=np.where(block, *EPS), electrical_conductivity=np.where(block, *SIGMA))
    tau = epsilon_0 * EPS[1] / SIGMA[1]
    f, dt, time = 1 / (2 * np.pi * tau), 0.1 * tau, np.linspace(0, 2 * tau, 321)
    harmonic, matrix, transient = (
        (solve_harmonic_electroquasistatic, admittance_matrix, solve_transient_electroquasistatic) if dimension == 2
        else (solve_harmonic_electroquasistatic_3d, admittance_matrix_3d, solve_transient_electroquasistatic_3d))
    with clock("openphysics"):
        phasor = harmonic(mesh, frequency=f, conductors={"top": (top, 1.0)}, ground=bottom, **kw).electric_potential
        y = matrix(mesh, frequency=f, conductors={"top": top}, ground=bottom, **kw)[0, 0]
        step = transient(mesh, time=[0.0, dt], conductors={"top": (top, 1.0)}, ground=bottom,
                         time_integration="backward_euler", **kw).electric_potential
        run = transient(mesh, time=time, conductors={"top": (top, 1.0)}, ground=bottom, **kw).electric_potential
    with clock("reference"):
        K, C, height = skfem_matrices(sk, mesh, dimension, (1.0 / n, 0.5 + 1.0 / n))
        volts = (np.abs(height - 1.0) < 1e-12) * 1.0
        held = np.flatnonzero((np.abs(height) < 1e-12) | (volts > 0))
        zero = np.zeros(len(volts))
        A = K - 2j * np.pi * f * C
        ref_phasor = sk.solve(*sk.condense(A, zero.astype(complex), x=volts.astype(complex), D=held))
        ref_y = (A @ ref_phasor)[volts > 0].sum()
        start = sk.solve(*sk.condense(C, zero, x=volts, D=held))
        ref_step = sk.solve(*sk.condense(C + dt * K, C @ start, x=volts, D=held))
        free = np.setdiff1d(np.arange(len(volts)), held)
        rate = -np.linalg.solve(C[free][:, free].toarray(), K[free].toarray())        # small dense systems
        ref_run = volts.copy()
        ref_run[free] = solve_ivp(lambda t, v: tau * (rate[:, free] @ v + rate @ volts), (0, 2.0), start[free],
                                  method="Radau", jac=tau * rate[:, free], rtol=1e-10, atol=1e-13).y[:, -1]
    checks = [
        observable("potential at one frequency", "V", "max nodal difference, 1 V applied",
                   float(np.max(np.abs(phasor - ref_phasor))), 1e-9),
        observable("admittance", "S/m" if dimension == 2 else "S", "relative difference",
                   float(abs(y / ref_y - 1)), 1e-9),
        observable("potential after one backward-Euler step", "V", "max nodal difference, 1 V applied",
                   float(np.max(np.abs(step[1] - ref_step))), 1e-10),
        observable("potential after two relaxation times", "V", "max nodal difference to Radau, 1 V applied",
                   float(np.max(np.abs(run[-1] - ref_run))), 1e-5)]
    for check in checks:
        print("C9", dimension, check)
    emit(make_record(
        case=f"electroquasistatic-block-{dimension}d", physics="electroquasistatics, one frequency and in time",
        api="galerkin.electroquasistatic" + ("" if dimension == 2 else "3d"), discretization="P1, same mesh",
        tool="scikit-fem", tool_discretization="P1 on the same mesh, condense and solve; SciPy Radau in time",
        matched=["mesh", "element (P1)", "material values"],
        not_matched=["materials classified by scikit-fem's cell centroids", "electrodes found by height",
                     "nodal unknowns", "solver", "time integration of the whole run"],
        observables=checks, analytical_acceptance="tests/galerkin/test_electroquasistatic.py", stopwatch=clock))
    assert all(check["passed"] for check in checks), checks
