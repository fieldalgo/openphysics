# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent Nedelec reference for the 3D eddy-current wire (case E2, a/delta = 3, coarse mesh).

scikit-fem assembles the same A*-V problem on the same tetrahedra with ElementTetN0, its own
quadrature, its own DC potential (ElementTetP1 Laplace in the wire, terminals found by coordinate)
and a different gauge: eps M on the air edges instead of galerkin's air tree. The impedance is
Z = 1 / I with I = int sigma E . (-grad phi0) at V = 1. eps = 1e-10 nu / b^2 moves Z by far less
than the gate.
"""
import numpy as np
import pytest
from scipy.constants import mu_0

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.eddy_current3d import Conductor, region_conductivity, solve_eddy_current_3d
from magnetostatics3d_cases import faces_between, gmsh_command, wire_mesh

SIGMA, A, B = 5.8e7, 0.01, 0.03


@pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
def test_eddy_current_wire_against_skfem():
    sk = require_tool("scikit-fem")
    from skfem.helpers import curl, dot, grad

    delta = A / 3.0
    skin = delta / 4
    mesh = wire_mesh(A, B, skin, skin, A / 3, 1)
    omega = 2 / (mu_0 * SIGMA * delta ** 2)
    term = (faces_between(mesh, "z0", 0, A), faces_between(mesh, "z1", 0, A))
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve_eddy_current_3d(mesh, angular_frequency=omega,
                                     electrical_conductivity=region_conductivity(mesh, {"wire": SIGMA}),
                                     flux_walls=["z0", "z1", "side"], conductors=[Conductor("wire", term)])
    with clock("reference"):
        refmesh = sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy())
        centre = refmesh.p[:, refmesh.t].mean(axis=1)
        wire = np.hypot(centre[0], centre[1]) < A
        sigma = np.where(wire, SIGMA, 0.0)
        nu = 1.0 / mu_0
        eps = 1e-10 * nu / B ** 2
        # DC potential in the wire: P1 Laplace on the wire's own submesh, 1 on z = 0, 0 on z = top
        p1 = sk.Basis(refmesh, sk.ElementTetP1())

        @sk.BilinearForm
        def lap(u, v, w):
            return w.s * dot(grad(u), grad(v))

        s_wire = np.broadcast_to(wire.astype(float)[:, None], p1.dx.shape)
        Kp = lap.assemble(p1, s=s_wire)
        top = refmesh.p[2].max()
        in_wire = np.zeros(refmesh.p.shape[1], dtype=bool)
        in_wire[np.unique(refmesh.t[:, wire])] = True
        bottom = np.flatnonzero(in_wire & np.isclose(refmesh.p[2], 0.0))
        upper = np.flatnonzero(in_wire & np.isclose(refmesh.p[2], top))
        outside = np.flatnonzero(~in_wire)
        phi = np.zeros(refmesh.p.shape[1])
        phi[bottom] = 1.0
        D = np.concatenate([bottom, upper, outside])
        phi = sk.solve(*sk.condense(Kp, np.zeros_like(phi), x=phi, D=D))

        basis = sk.Basis(refmesh, sk.ElementTetN0())
        edges = refmesh.edges
        d = phi[edges[1]] - phi[edges[0]]               # grad phi0 as N0 dofs (edge line integrals)

        @sk.BilinearForm
        def curlcurl(u, v, _):
            return nu * dot(curl(u), curl(v))

        @sk.BilinearForm
        def mass(u, v, w):
            return w.c * dot(u, v)

        K = curlcurl.assemble(basis)
        Ms = mass.assemble(basis, c=np.broadcast_to(sigma[:, None], basis.dx.shape))
        Mair = mass.assemble(basis, c=np.broadcast_to((~wire).astype(float)[:, None], basis.dx.shape))
        S = (K + 1j * omega * Ms + eps * Mair).tocsr()
        rhs = -(Ms @ d).astype(complex)
        mid = refmesh.p[:, edges].mean(axis=1)
        on_wall = np.isclose(mid[2], 0.0) | np.isclose(mid[2], top)
        on_wall &= np.isclose(refmesh.p[2, edges[0]], refmesh.p[2, edges[1]])
        side = np.isclose(np.hypot(refmesh.p[0, edges[0]], refmesh.p[1, edges[0]]), B, rtol=1e-6) & \
            np.isclose(np.hypot(refmesh.p[0, edges[1]], refmesh.p[1, edges[1]]), B, rtol=1e-6)
        walls = np.flatnonzero(on_wall | side)
        a = sk.solve(*sk.condense(S, rhs, D=walls))
        e = -1j * omega * a - d
        current = -(d @ (Ms @ e))
        impedance = 1.0 / current
        loss = 0.5 * np.real(np.conj(e) @ (Ms @ e))

    assert abs(impedance.real) > 0
    emit(make_record(
        case="eddy-current3d-wire-E2",
        physics="3D time-harmonic eddy currents, A*-V, exp(+j omega t)",
        api="galerkin.eddy_current3d.solve_eddy_current_3d",
        discretization="lowest-order Nedelec tetrahedra, air tree-cotree gauge",
        tool="scikit-fem",
        tool_discretization="ElementTetN0 with eps M on air edges; ElementTetP1 DC potential",
        matched=["same SI nodes and tetrahedra", "wire, walls and terminals classified by coordinates"],
        not_matched=["gauge: eps M on air (O(eps) bias) instead of the air tree"],
        stopwatch=clock,
        analytical_acceptance="tests/galerkin/test_eddy_current3d.py",
        observables=[observable(name, unit, "max relative difference",
                                relative_difference(actual, expected), 1e-6)
                     for name, unit, actual, expected in [
                         ("resistance", "ohm", ours.impedance[0, 0].real, impedance.real),
                         ("reactance", "ohm", ours.impedance[0, 0].imag, impedance.imag),
                         ("dissipated power", "W", ours.dissipated_power[0], loss),
                     ]],
    ))
