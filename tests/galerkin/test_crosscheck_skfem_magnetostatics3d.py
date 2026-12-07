# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent Nedelec curl-curl reference for the 3D magnetostatic toroid (case T1).

scikit-fem assembles the same lowest-order Nedelec problem on the same tetrahedra with its own
element (ElementTetN0), its own quadrature and a different gauge: a small mass regularisation
``eps M`` on every free edge instead of galerkin's tree-cotree split. The source is the same
discrete field, the edge interpolant of the toroid's H-field T, entered in the weak form
``(T_h, curl v)``, which is compatible for any T_h, while galerkin forms ``(curl T_h, v)``; the two
agree because T_h vanishes on the flux walls. The regularisation moves the inductance by O(eps)
relative; with eps = 1e-10 (times nu / box size squared) that is far below the gate.
"""
import numpy as np
from scipy.constants import mu_0

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.magnetostatics3d import curl_current_density, solve_magnetostatics_3d
from galerkin.mesh3d import box_mesh

A, B, C, T, H, CURRENT = 0.2, 0.5, 0.6, 0.1, 0.6, 1.0
WALLS = ["x0", "x1", "y0", "y1", "z0", "z1"]


def _ramp_r(r):
    return np.where(r < A, (r / A) ** 2, np.where(r <= B, 1.0,
                    np.where(r < C, (C * C - r * r) / (C * C - B * B), 0.0)))


def _ramp_z(z):
    return np.clip(np.minimum((z + T) / T, (H + T - z) / T), 0.0, 1.0)


def toroid_field(p):
    """T = psi / (2 pi r) phi_hat with psi = I f(r) g(z): the exact H of the toroid (A/m)."""
    x, y, z = p[:, 0], p[:, 1], p[:, 2]
    r2 = x * x + y * y
    with np.errstate(invalid="ignore", divide="ignore"):
        s = np.where(r2 > 1e-30, CURRENT * _ramp_r(np.sqrt(r2)) * _ramp_z(z) / (2 * np.pi * r2),
                     CURRENT * _ramp_z(z) / (2 * np.pi * A * A))
    return np.stack([-y * s, x * s, 0.0 * s], axis=1)


def toroid_mesh(n):
    mesh = box_mesh(1.4, 1.4, 1.0, n, n, round(n / 1.4))
    mesh.nodes[:] -= np.array([0.7, 0.7, 0.2])
    return mesh


def test_magnetostatic_toroid_against_skfem():
    sk = require_tool("scikit-fem")
    from skfem.helpers import curl, dot

    mesh = toroid_mesh(8)
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve_magnetostatics_3d(mesh, current_density=curl_current_density(mesh, toroid_field),
                                       flux_walls=WALLS)
    inductance = ours.source_work / CURRENT ** 2
    with clock("reference"):
        refmesh = sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy())
        basis = sk.Basis(refmesh, sk.ElementTetN0())
        p, edges = refmesh.p, refmesh.edges
        x, w = np.polynomial.legendre.leggauss(6)
        dofs = np.zeros(basis.N)
        for xi, wi in zip(0.5 * (x + 1.0), w):
            d = (p[:, edges[1]] - p[:, edges[0]]).T
            dofs += 0.5 * wi * np.einsum("ed,ed->e", toroid_field(p[:, edges[0]].T + xi * d), d)
        nu = 1.0 / mu_0
        eps = 1e-10 * nu / 1.4 ** 2

        @sk.BilinearForm
        def curlcurl(u, v, _):
            return nu * dot(curl(u), curl(v))

        @sk.BilinearForm
        def mass(u, v, _):
            return dot(u, v)

        @sk.LinearForm
        def source(v, w):
            return dot(w.t, curl(v))

        K = curlcurl.assemble(basis)
        f = source.assemble(basis, t=basis.interpolate(dofs))
        wall = basis.get_dofs().all()
        a = sk.solve(*sk.condense(K + eps * mass.assemble(basis), f, D=wall))
        reference = float(f @ a) / CURRENT ** 2
        energy = float(a @ (K @ a)) / CURRENT ** 2
        flux = basis.interpolate(a)
        bfield = np.asarray(curl(flux))[:, :, 0].T

    assert inductance > 0.5 * mu_0 / (2 * np.pi) * 0.6 * np.log(B / A)   # a non-trivial field
    emit(make_record(
        case="magnetostatics3d-toroid-T1",
        physics="3D magnetostatics, curl(nu curl A) = J",
        api="galerkin.magnetostatics3d.solve_magnetostatics_3d",
        discretization="lowest-order Nedelec tetrahedra, tree-cotree gauge",
        tool="scikit-fem",
        tool_discretization="ElementTetN0 with eps-mass regularisation",
        matched=["same SI nodes and tetrahedra", "same edge interpolant of the source field T",
                 "flux walls on the whole box (n x A = 0)"],
        not_matched=["gauge: eps M regularisation (O(eps) bias) instead of tree-cotree",
                     "source form (T_h, curl v) instead of (curl T_h, v)"],
        stopwatch=clock,
        analytical_acceptance="tests/galerkin/test_magnetostatics3d.py",
        observables=[observable(name, unit, "max relative difference",
                                relative_difference(actual, expected), 1e-6)
                     for name, unit, actual, expected in [
                         ("inductance (linkage)", "H", inductance, reference),
                         ("inductance (energy)", "H", 2 * ours.magnetic_energy / CURRENT ** 2, energy),
                         ("flux density", "T", ours.magnetic_flux_density, bfield),
                     ]],
    ))
