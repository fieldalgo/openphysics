# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent multiplier equilibrium for the heated, perfectly bonded two-layer stack."""
from pathlib import Path

import numpy as np
from scipy.sparse import bmat, csr_matrix
from scipy.sparse.linalg import splu

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool


def _reference(sk, mesh, temperatures):
    from skfem.helpers import ddot, div, eye, sym_grad
    from skfem.models.elasticity import lame_parameters, linear_elasticity, linear_stress
    from skfem.models.poisson import unit_load

    ref = sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy(), sort_t=False)
    scalar = sk.Basis(ref, sk.ElementTetP1())
    vector = sk.Basis(ref, sk.ElementVector(sk.ElementTetP1()), quadrature=scalar.quadrature)
    # Substrate below, heater above. Each has its own temperature on the bond plane.
    heater = mesh.nodes[mesh.tets, 2].mean(axis=1) > .0015
    young = np.where(heater, 130e9, 300e9)[:, None]
    nu = np.where(heater, .28, .22)[:, None]
    alpha = np.where(heater, 2.6e-6, 7e-6)[:, None]
    lam, mu = lame_parameters(young, nu)
    stiffness = linear_elasticity(lam, mu).assemble(vector)

    @sk.LinearForm
    def eigenstrain_load(v, w):
        return (3 * lam + 2 * mu) * alpha * w.rise * div(v)

    @sk.LinearForm
    def stress_force(v, w):
        return ddot(w.stress, sym_grad(v))

    substrate_nodes = np.unique(mesh.tets[~heater])
    heater_nodes = np.unique(mesh.tets[heater])

    def sorted_trace(nodes):
        face = nodes[np.isclose(mesh.nodes[nodes, 2], .0015)]
        return face[np.lexsort((mesh.nodes[face, 1], mesh.nodes[face, 0]))]

    substrate_face, heater_face = sorted_trace(substrate_nodes), sorted_trace(heater_nodes)
    np.testing.assert_array_equal(mesh.nodes[substrate_face], mesh.nodes[heater_face])
    # One Lagrange multiplier per component of a matching node pair.
    heater_dofs = vector.nodal_dofs[:, heater_face].ravel()
    substrate_dofs = vector.nodal_dofs[:, substrate_face].ravel()
    rows = np.arange(len(heater_dofs))
    jump = csr_matrix((np.repeat([1., -1.], len(rows)), (np.tile(rows, 2), np.r_[heater_dofs, substrate_dofs])),
                      shape=(len(rows), vector.N))
    clamp = substrate_nodes[np.isclose(mesh.nodes[substrate_nodes, 0], 0.)]
    fixed = vector.nodal_dofs[:, clamp].ravel()
    free = np.setdiff1d(np.arange(vector.N), fixed)
    # Scaling puts the constraint rows on the elastic stiffness scale.
    scale = np.median(stiffness.diagonal())
    constraints = scale * jump[:, free]
    solver = splu(bmat([[stiffness[free][:, free], constraints.T], [constraints, None]], format="csc"))

    def fields(solution, eigenstrain):
        u = np.zeros(vector.N)
        u[free] = solution[:len(free)]
        sigma = linear_stress(lam, mu)(sym_grad(vector.interpolate(u)) - eigenstrain)
        internal = stress_force.assemble(vector, stress=sigma)
        # K u + J^T lambda = f, hence the bond exerts -J^T lambda.
        bond = -scale * (jump.T @ solution[len(free):])
        return u, sigma, internal, bond

    def integral_weights(facets):
        return unit_load.assemble(sk.FacetBasis(ref, sk.ElementTetP1(), facets=facets))

    tip = substrate_nodes[np.isclose(mesh.nodes[substrate_nodes, 0], .01)]
    tip_facets = np.flatnonzero(np.isin(ref.facets, tip).all(axis=0))
    tip_weights = integral_weights(tip_facets)[tip]
    bond_facets = np.flatnonzero(np.isin(ref.facets, heater_face).all(axis=0))
    half = mesh.nodes[ref.facets[:, bond_facets], 0].mean(axis=0) > .005
    patch = integral_weights(bond_facets[half])[heater_face] / integral_weights(bond_facets)[heater_face]

    snapshots = []
    for temperature in temperatures:
        rise = scalar.interpolate(temperature - 300.)
        load = eigenstrain_load.assemble(vector, rise=rise)
        solution = solver.solve(np.r_[load[free], np.zeros(len(rows))])
        eigenstrain = eye(alpha * rise, 3)
        # Use stress quadrature for iterative refinement: the small vertical
        # resultant is sensitive to roundoff in the saddle-point factorization.
        for _ in range(2):
            u, _, internal, bond = fields(solution, eigenstrain)
            correction = np.r_[(bond - internal)[free], -scale * (jump @ u)]
            solution += solver.solve(correction)
        u, sigma, internal, bond = fields(solution, eigenstrain)
        reaction = np.zeros(vector.N)
        reaction[fixed] = (internal - bond)[fixed]
        stress = ((sigma * scalar.dx).sum(axis=-1) / scalar.dx.sum(axis=-1)).transpose(2, 0, 1)
        displacement = u[vector.nodal_dofs].T
        bond_force = bond[vector.nodal_dofs].T
        snapshots.append((displacement, stress, bond_force, reaction[vector.nodal_dofs].T,
                          tip_weights @ displacement[tip, 2] / tip_weights.sum(), patch @ bond_force[heater_face]))
    return snapshots, (substrate_nodes, heater_nodes)


def test_bonded_heater_pulse_against_skfem(monkeypatch):
    sk = require_tool("scikit-fem")
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2] / "examples" / "galerkin"))
    from bonded_heater_3d import measure_bonded_heater, solve_bonded_heater

    clock = Stopwatch()
    time = np.arange(33) / 16
    indices = [8, 16, 32]
    with clock("openphysics"):
        mesh, coupled, history = solve_bonded_heater(time, sample_indices=indices)
        tip, patch = measure_bonded_heater(mesh, history)
    with clock("reference"):
        snapshots, bodies = _reference(sk, mesh, coupled.heat.temperature[indices])

    comparisons = []
    np.testing.assert_array_equal(history.time, time[indices])
    power = [step.inward_electric_power for step in coupled.electric]
    np.testing.assert_allclose(power, np.where(time[:-1] < 1., 2., 0.), rtol=1e-10, atol=1e-12)
    for t, state, tip_z, patch_force, reference in zip(history.time, history.steps, tip, patch, snapshots):
        u, stress, bond, reaction, expected_tip, expected_patch = reference
        for name, unit, value, expected in (
                ("displacement", "m", state.displacement, u), ("element mean stress", "Pa", state.stress, stress),
                ("signed nodal bond force", "N", state.bond_force, bond),
                ("support reaction", "N", state.reaction_force, reaction),
                ("area-mean tip z displacement", "m", tip_z, expected_tip),
                ("free-half heater axial force", "N", patch_force[0], expected_patch[0]),
                ("free-half heater vertical force", "N", patch_force[2], expected_patch[2])):
            comparisons.append(observable(f"{name} at {t:g} s", unit, "max relative difference",
                                          relative_difference(value, expected), 1e-9))
        for label, nodes in zip(("substrate", "heater"), bodies):
            external = state.reaction_force[nodes] + state.bond_force[nodes]
            force_scale = np.linalg.norm(bond[nodes], axis=1).sum()
            net_force = np.linalg.norm(external.sum(axis=0))
            net_moment = np.linalg.norm(np.cross(mesh.nodes[nodes], external).sum(axis=0))
            comparisons.append(observable(f"{label} force balance at {t:g} s", "1", "net force / bond load",
                                          net_force / force_scale, 1e-10))
            comparisons.append(observable(f"{label} moment balance at {t:g} s", "1",
                                          "net moment / (length times bond load)", net_moment / (.01 * force_scale),
                                          1e-10))
    emit(make_record(
        case="bonded-thermoelastic-heater-pulse-3d", physics="Quasistatic flexure of a bonded heater on a substrate",
        api="galerkin.transient_thermoelasticity3d.solve_thermoelasticity_history_3d",
        discretization="P1 tetrahedra with shared displacement on bonded traces",
        tool="scikit-fem", tool_discretization="ElementVector(ElementTetP1) and nodal Lagrange multipliers",
        matched=["same mesh and split-node temperatures from the example's electrical and transient heat solves",
                 "the substrate root is clamped, and each material has its own thermal expansion and elastic constants",
                 "area-mean substrate end displacement and signed heater-side forces over the free half of the bond"],
        not_matched=["the reference independently integrates elastic stiffness, thermal load and constraints",
                     "OpenPhysics timing includes the electrical and thermal histories shared by both mechanics solves"],
        analytical_acceptance="tests/galerkin/test_bonded_thermoelasticity3d.py", stopwatch=clock,
        observables=comparisons))
