# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.explicit_dynamics3d against an independent assembly (scikit-fem) with a leapfrog written here.

Criterion C12 of docs/packages/galerkin/explicit_dynamics3d.md; the other criteria are in
test_explicit_dynamics3d.py.
"""
import numpy as np
import pytest

from explicit_dynamics_cases import _lame, body_of
from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import box_mesh


def skfem_comparison(n=3, steps=400, speed=2.0):
    """Same mesh and step: the engine against scikit-fem's own P1 assembly of the Neo-Hookean internal force with
    the central-difference loop written below; x0 held, an initial transverse velocity growing along x."""
    skfem = pytest.importorskip("skfem")
    from skfem.helpers import grad, ddot
    mesh = box_mesh(1.0, 0.2, 0.2, 5*n, n, n)
    E, nu, rho = 1e6, 0.3, 1000.0
    mu, lam = _lame(E, nu)
    m = skfem.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy())
    basis = skfem.Basis(m, skfem.ElementVector(skfem.ElementTetP1()), intorder=1)

    @skfem.LinearForm
    def internal(v, w):
        F = np.array(grad(w["u"]), copy=True)
        for i in range(3):
            F[i, i] += 1
        J = (F[0, 0]*(F[1, 1]*F[2, 2] - F[1, 2]*F[2, 1]) - F[0, 1]*(F[1, 0]*F[2, 2] - F[1, 2]*F[2, 0])
             + F[0, 2]*(F[1, 0]*F[2, 1] - F[1, 1]*F[2, 0]))
        inv = np.zeros_like(F)
        inv[0, 0] = F[1, 1]*F[2, 2] - F[1, 2]*F[2, 1]
        inv[0, 1] = F[0, 2]*F[2, 1] - F[0, 1]*F[2, 2]
        inv[0, 2] = F[0, 1]*F[1, 2] - F[0, 2]*F[1, 1]
        inv[1, 0] = F[1, 2]*F[2, 0] - F[1, 0]*F[2, 2]
        inv[1, 1] = F[0, 0]*F[2, 2] - F[0, 2]*F[2, 0]
        inv[1, 2] = F[0, 2]*F[1, 0] - F[0, 0]*F[1, 2]
        inv[2, 0] = F[1, 0]*F[2, 1] - F[1, 1]*F[2, 0]
        inv[2, 1] = F[0, 1]*F[2, 0] - F[0, 0]*F[2, 1]
        inv[2, 2] = F[0, 0]*F[1, 1] - F[0, 1]*F[1, 0]
        inv = inv/J
        FiT = np.einsum("ij...->ji...", inv)
        P = mu*(F - FiT) + lam*np.log(J)*FiT
        return ddot(P, grad(v))

    @skfem.BilinearForm
    def mass_form(u, v, w):
        return rho*(u[0]*v[0] + u[1]*v[1] + u[2]*v[2])

    lumped = np.asarray(mass_form.assemble(basis).sum(axis=1)).ravel()
    X = mesh.nodes
    v0 = np.zeros_like(X)
    v0[:, 1] = speed*X[:, 0]
    x0 = np.flatnonzero(np.isclose(X[:, 0], 0.0))
    held = basis.get_dofs(lambda x: np.isclose(x[0], 0.0)).all()
    engine_body = body_of(mesh, E, nu, rho)
    dt = 0.9*engine_body.stable_step(np.zeros((engine_body.n, 3)))
    times = np.arange(steps + 1)*dt
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=nu, mass_density=rho,
                                      time=times[::max(1, steps//10)], time_step=dt, initial_velocity=v0,
                                      prescribed_displacement={(int(k), c): 0.0 for k in x0 for c in (0, 1, 2)})
    # the test's own leapfrog on scikit-fem's DOF ordering
    order = basis.nodal_dofs.T                                   # (N, 3) dof index of node k, component c
    u = np.zeros(basis.N)
    v = np.zeros(basis.N)
    v[order] = v0
    v[held] = 0.0

    def force(u):
        return internal.assemble(basis, u=basis.interpolate(u))

    f = force(u)
    rows = []
    for i in range(1, steps + 1):
        vh = v - 0.5*dt*f/lumped
        vh[held] = 0.0
        u = u + dt*vh
        f = force(u)
        v = vh - 0.5*dt*f/lumped
        v[held] = 0.0
        if i % max(1, steps//10) == 0:
            rows.append(u[order].copy())
    ours = r.displacement[1:]
    ref = np.array(rows)
    peak = float(np.max(np.abs(ref)))
    return dict(steps=steps, dt=dt, rel=float(np.max(np.abs(ours - ref))/peak), peak_displacement=peak,
                max_shear=float(speed*steps*dt))


def test_c12_scikit_fem_assembly_with_an_independent_leapfrog():
    row = skfem_comparison(3, 400)
    assert row["peak_displacement"] > 0.2          # finite strain: the tip moves tens of per cent of the length
    assert row["rel"] <= 1e-12, row
