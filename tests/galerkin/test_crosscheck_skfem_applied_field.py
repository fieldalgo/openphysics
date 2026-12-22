# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent scikit-fem forms, assembly and solve of eddy currents in a uniform applied field, same mesh (F13).

Pre-registered (docs/packages/galerkin/eddy_current.md). scikit-fem assembles its own P1 forms; planar, the potentials and the
conductors' longitudinal fields are solved here as one monolithic system (no elimination), and the wall values are the
applied field's potential written here. Same discretization, so the results must agree to 1e-10.
"""
import numpy as np
import scipy.sparse as sp
from scipy.constants import mu_0
from scipy.sparse.linalg import splu

import applied_field_cases as cases
import eddy_current_cases as planar_cases
from applied_field_cases import A, SIGMA
from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.eddy_current import solve_eddy_current
from galerkin.eddy_current_axisymmetric import solve_axisymmetric_eddy_current


def _record(case, api, observables, clock, matched):
    emit(make_record(case=case, physics="2D time-harmonic eddy currents in a uniform applied field", api=api,
                     discretization="P1 triangles", tool="scikit-fem", tool_discretization="ElementTriP1",
                     matched=["same mesh coordinates/connectivity; independent forms and solve",
                              "the applied field's potential on the flux walls", *matched],
                     not_matched=[], observables=observables, stopwatch=clock,
                     analytical_acceptance="tests/galerkin/test_eddy_current_applied_field.py"))


def test_two_bars_with_currents_in_an_applied_field():
    sk = require_tool("scikit-fem")
    from skfem.helpers import dot, grad

    mesh = planar_cases.strips_mesh(0.1e-3, 0)
    f = planar_cases.frequency_for(0.1e-3)
    omega = 2 * np.pi * f
    current, field = np.array([3 - 1j, -2.0]), np.array([0.02 - 0.01j, 0.03j])
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve_eddy_current(mesh, frequency=f, electrical_conductivity={"strip0": SIGMA, "strip1": SIGMA / 2, "air": 0.0},
                                  conductors={"left": "strip0", "right": "strip1"},
                                  current={"left": current[0], "right": current[1]},
                                  relative_permeability={"strip0": 1.0, "strip1": 20.0, "air": 1.0},
                                  prescribed_magnetic_vector_potential={"box": 0.0}, applied_magnetic_flux_density=field)
    with clock("reference"):
        basis = sk.Basis(sk.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy()), sk.ElementTriP1())
        regions = np.asarray(mesh.regions)
        sigma, mu_r = np.array([SIGMA, SIGMA / 2, 0.0])[regions], np.array([1.0, 20.0, 1.0])[regions]
        values = lambda v: np.repeat(v[:, None], basis.X.shape[1], axis=1)             # noqa: E731
        stiffness = sk.BilinearForm(lambda u, v, w: w.nu * dot(grad(u), grad(v))).assemble(basis, nu=values(1 / (mu_0 * mu_r)))
        mass = sk.BilinearForm(lambda u, v, w: w.sigma * u * v).assemble(basis, sigma=values(sigma))
        load = np.column_stack([sk.LinearForm(lambda v, w: w.sigma * v).assemble(
            basis, sigma=values(np.where(regions == k, sigma, 0.0))) for k in (0, 1)])
        # exp(-i omega t) throughout: S = K - i omega M, I = D E + i omega Q^T A
        operator = (stiffness - 1j * omega * mass).tocsr()
        box = mesh.boundary["box"]
        free = np.setdiff1d(np.arange(basis.N), box)
        a = np.zeros(basis.N, dtype=complex)
        a[box] = field[0] * mesh.nodes[box, 1] - field[1] * mesh.nodes[box, 0]
        system = sp.bmat([[operator[free][:, free], -load[free]],
                          [1j * omega * load[free].T, np.diag(load.sum(axis=0))]]).tocsc()
        solution = splu(system).solve(np.concatenate([-operator[free][:, box] @ a[box], current]))
        a[free], e = solution[:len(free)], solution[len(free):]
        recovered = load.sum(axis=0) * e + 1j * omega * (load.T @ a)
    pairs = [("vector potential", "Wb/m", ours.magnetic_vector_potential, a),
             ("electric field", "V/m", np.array(list(ours.electric_field.values())), e),
             ("current", "A", np.array(list(ours.current.values())), recovered)]
    _record("eddy-current-applied-field-two-bars", "galerkin.eddy_current.solve_eddy_current",
            [observable(n, u, "max relative difference", relative_difference(x, y), 1e-10) for n, u, x, y in pairs], clock,
            ["net currents imposed as rows of one monolithic system"])


def test_sphere_in_an_axial_field():
    sk = require_tool("scikit-fem")
    from skfem.helpers import grad

    mesh = cases.sphere_mesh(A, 4 * A, 0.3 * A, 0)
    f = cases.omega_of(0.3) / (2 * np.pi)
    omega = 2 * np.pi * f
    clock = Stopwatch()
    with clock("openphysics"):
        ours = solve_axisymmetric_eddy_current(mesh, frequency=f, electrical_conductivity={"body": SIGMA, "air": 0.0}, coils={},
                                               current={}, prescribed_magnetic_vector_potential={"outer": 0.0},
                                               applied_magnetic_flux_density=(0.0, 1.0))
    with clock("reference"):
        # A/r is singular at the axis: integrate each element's form on 8 x 8 subtriangles, as the coil crosscheck does
        from skfem.quadrature import get_quadrature
        from skfem.refdom import RefTri
        n = 8
        x0, w0 = get_quadrature(RefTri, 19)
        corners = [(i, j, 1) for i in range(n) for j in range(n - i)] + [(i, j, -1) for i in range(1, n) for j in range(1, n - i + 1)]
        points = np.concatenate([(np.array([[i], [j]]) + s * x0) / n for i, j, s in corners], axis=1)
        weights = np.tile(w0 / n ** 2, len(corners))
        assert abs(weights.sum() - 0.5) <= 1e-13 and points.min() >= 0 and points.sum(axis=0).max() <= 1
        basis = sk.Basis(sk.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy()), sk.ElementTriP1(), quadrature=(points, weights))
        sigma = np.repeat(np.where(np.asarray(mesh.regions) == 0, SIGMA, 0.0)[:, None], len(weights), axis=1)

        def curl_curl(u, v, w):
            r = w.x[0]
            axial = lambda q: grad(q)[0] + q / r                                    # noqa: E731
            return 2 * np.pi * r / mu_0 * (grad(u)[1] * grad(v)[1] + axial(u) * axial(v))

        stiffness = sk.BilinearForm(curl_curl).assemble(basis)
        mass = sk.BilinearForm(lambda u, v, w: 2 * np.pi * w.x[0] * w.sigma * u * v).assemble(basis, sigma=sigma)
        operator = (stiffness - 1j * omega * mass).tocsr()
        fixed = np.union1d(mesh.boundary["outer"], np.flatnonzero(mesh.nodes[:, 0] == 0))
        free = np.setdiff1d(np.arange(basis.N), fixed)
        a = np.zeros(basis.N, dtype=complex)
        a[fixed] = mesh.nodes[fixed, 0] / 2
        a[free] = splu(operator[free][:, free].tocsc()).solve(-operator[free][:, fixed] @ a[fixed])
    _record("eddy-current-applied-field-sphere", "galerkin.eddy_current_axisymmetric.solve_axisymmetric_eddy_current",
            [observable("vector potential", "Wb/m", "max relative difference",
                        relative_difference(ours.magnetic_vector_potential, a), 1e-10)], clock,
            ["A = 0 on the axis; A/r by quadrature on subtriangles"])
