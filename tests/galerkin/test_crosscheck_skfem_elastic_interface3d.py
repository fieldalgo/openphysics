# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent mixed displacement/traction solution for a tilted finite-stiffness heater interface."""
from pathlib import Path

import numpy as np
from scipy.sparse import bmat, csr_matrix
from scipy.sparse.linalg import splu

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.mesh3d import Mesh3D
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d


def _mixed_reference(sk, mesh, base, temperatures, origin):
    from skfem.helpers import ddot, div, dot, eye, sym_grad
    from skfem.models.elasticity import lame_parameters, linear_elasticity, linear_stress
    from skfem.models.poisson import unit_load

    ref = sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy(), sort_t=False)
    scalar = sk.Basis(ref, sk.ElementTetP1())
    element = sk.ElementVector(sk.ElementTetP1())
    vector = sk.Basis(ref, element, quadrature=scalar.quadrature)
    heater = base.nodes[base.tets, 2].mean(axis=1) > .0015
    lam, mu = lame_parameters(np.where(heater, 130e9, 300e9)[:, None], np.where(heater, .28, .22)[:, None])
    alpha = np.where(heater, 2.6e-6, 7e-6)[:, None]
    stiffness = linear_elasticity(lam, mu).assemble(vector)

    @sk.LinearForm
    def thermal_load(v, w):
        return (3 * lam + 2 * mu) * alpha * w.rise * div(v)

    @sk.LinearForm
    def stress_force(v, w):
        return ddot(w.stress, sym_grad(v))

    def trace(material):
        nodes = np.unique(base.tets[material])
        nodes = nodes[np.isclose(base.nodes[nodes, 2], .0015)]
        return nodes[np.lexsort((base.nodes[nodes, 1], base.nodes[nodes, 0]))]

    top, bottom = trace(heater), trace(~heater)
    np.testing.assert_array_equal(mesh.nodes[top], mesh.nodes[bottom])
    upper = vector.nodal_dofs.T[top].ravel()
    lower = vector.nodal_dofs.T[bottom].ravel()
    rows = np.arange(len(upper))
    jump = csr_matrix((np.repeat([1., -1.], len(rows)), (np.tile(rows, 2), np.r_[upper, lower])),
                      shape=(len(rows), vector.N))
    facets = np.flatnonzero(np.isin(ref.facets, top).all(axis=0))
    face = sk.FacetBasis(ref, element, facets=facets, intorder=4)

    @sk.BilinearForm
    def surface_work(p, v, w):
        return dot(p, v)

    @sk.BilinearForm
    def surface_compliance(p, q, w):
        # Independent stress-like unknown p, with normal and transverse compliances in m/Pa.
        pn, qn = dot(p, w.n), dot(q, w.n)
        return pn * qn / 4.8e12 + (dot(p, q) - pn * qn) / 1.6e12

    mass = surface_work.assemble(face)[upper][:, upper]
    compliance = surface_compliance.assemble(face)[upper][:, upper]
    coupling = mass @ jump
    clamp = base.boundary["substrate_x0"]
    fixed = vector.nodal_dofs[:, clamp].ravel()
    free = np.setdiff1d(np.arange(vector.N), fixed)
    scale = np.sqrt(np.median(stiffness.diagonal()) / np.median(compliance.diagonal()))
    offdiag = scale * coupling[:, free]
    factor = splu(bmat([[stiffness[free][:, free], offdiag.T],
                        [offdiag, -(scale**2) * compliance]], format="csc"))

    def facet_weights(ids):
        return unit_load.assemble(sk.FacetBasis(ref, sk.ElementTetP1(), facets=ids, intorder=4))

    patch_facets = facets[base.nodes[ref.facets[:, facets], 0].mean(axis=0) > .005]
    facet_area = facet_weights(facets)[top]
    patch_area = facet_weights(patch_facets)[top]
    patch = sk.FacetBasis(ref, element, facets=patch_facets, intorder=4)
    moment_arms = patch.global_coordinates().transpose(1, 2, 0) - origin
    tip_nodes = base.boundary["substrate_x1"]
    tip_facets = np.flatnonzero(np.isin(ref.facets, tip_nodes).all(axis=0))
    tip_weights = facet_weights(tip_facets)[tip_nodes]

    def fields(state, eigenstrain):
        coeff = np.zeros(vector.N)
        coeff[free] = state[:len(free)]
        traction = scale * state[len(free):]
        sigma = linear_stress(lam, mu)(sym_grad(vector.interpolate(coeff)) - eigenstrain)
        internal = stress_force.assemble(vector, stress=sigma)
        # Interface forces on heater and substrate are -M_face p and +M_face p.
        bond = -(coupling.T @ traction)
        return coeff, traction, sigma, internal, bond

    results = []
    for temperature in temperatures:
        rise = scalar.interpolate(temperature - 300.)
        eigenstrain = eye(alpha * rise, 3)
        load = thermal_load.assemble(vector, rise=rise)
        state = factor.solve(np.r_[load[free], np.zeros(len(rows))])
        for _ in range(2):
            coeff, traction, _, internal, bond = fields(state, eigenstrain)
            compatibility = compliance @ traction - mass @ (jump @ coeff)
            state += factor.solve(np.r_[(bond - internal)[free], scale * compatibility])
        coeff, traction, sigma, internal, bond = fields(state, eigenstrain)
        force = bond[vector.nodal_dofs].T
        u = coeff[vector.nodal_dofs].T
        reaction = np.zeros(vector.N)
        reaction[fixed] = (internal - bond)[fixed]
        gap = u[top] - u[bottom]
        traction_field = np.zeros(vector.N)
        traction_field[upper] = traction
        on_heater = -patch.interpolate(traction_field).transpose(1, 2, 0)
        patch_force = np.einsum("fqi,fq->i", on_heater, patch.dx)
        moment = np.einsum("fqi,fq->i", np.cross(moment_arms, on_heater), patch.dx)
        results.append(dict(u=u, stress=((sigma * scalar.dx).sum(axis=-1) / scalar.dx.sum(axis=-1)).transpose(2, 0, 1),
                            bond=force, reaction=reaction[vector.nodal_dofs].T, gap=gap,
                            mean_gap=patch_area @ gap / patch_area.sum(), force=patch_force, moment=moment,
                            tip=tip_weights @ u[tip_nodes] / tip_weights.sum(),
                            energy=.5 * traction @ (compliance @ traction),
                            lumping_difference=relative_difference(-facet_area[:, None] * traction.reshape(-1, 3),
                                                                   force[top])))
    return results, top, bottom


def test_finite_interface_heater_against_mixed_traction_reference(monkeypatch):
    sk = require_tool("scikit-fem")
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2] / "examples" / "galerkin"))
    from bonded_heater_3d import BOND_CUT_CENTER, CONTACT, EXPANSION, POISSON_RATIO, YOUNGS_MODULUS, measure_heater_patch
    from elastic_interface_heater_3d import mean_patch_jump, solve_heater_interfaces

    time = np.arange(33) / 16
    indices = [8, 16, 20, 32]
    # Rigid rotation tilts the contact normal into all three Cartesian components.
    rotation = np.array([[1., 2., 2.], [2., 1., -2.], [-2., 2., -1.]]) / 3.
    clock = Stopwatch()
    with clock("openphysics"):
        base, temperatures, power, finite, perfect = solve_heater_interfaces(time, sample_indices=indices)
        mesh = Mesh3D(base.nodes @ rotation.T, base.tets.copy(), regions=base.regions.copy(),
                      region_names=base.region_names, tagged_faces=base.tagged_faces)
        fixed = {(n, a): 0. for n in base.boundary["substrate_x0"] for a in range(3)}
        tilted = solve_thermoelasticity_history_3d(
            mesh, time=time, sample_indices=indices, temperature=temperatures, stress_free_temperature=300.,
            linear_expansion_coefficient=EXPANSION, youngs_modulus=YOUNGS_MODULUS, poisson_ratio=POISSON_RATIO,
            prescribed_displacement=fixed, interface_normal_stiffness={CONTACT: 4.8e12},
            interface_tangential_stiffness={CONTACT: 1.6e12})
        tip, loads = measure_heater_patch(base, finite)
        mean_gap = mean_patch_jump(base, finite)
    with clock("reference"):
        results, top, bottom = _mixed_reference(sk, mesh, base, temperatures[indices], rotation @ BOND_CUT_CENTER)

    np.testing.assert_array_equal(mean_patch_jump(base, perfect), 0.)
    np.testing.assert_allclose(np.diff(time) @ power, 2., atol=1e-11, rtol=0.)
    assert min(r["lumping_difference"] for r in results) > .01
    patch = np.flatnonzero(base.nodes[base.tagged_faces[CONTACT[0]], 0].mean(axis=1) > .005)
    origin = rotation @ BOND_CUT_CENTER
    checks = []
    for i, r in enumerate(results):
        state = tilted.steps[i]
        force = loads[i].force @ rotation.T
        tilted_load = state.bond_resultant(CONTACT[0], position=origin, face_indices=patch)
        np.testing.assert_allclose(tilted_load.outward_normal, -rotation[:, 2], atol=1e-14, rtol=0.)
        gap = state.displacement[top] - state.displacement[bottom]
        energy = -.5 * np.sum(state.bond_force[top] * gap)
        expected_gap = r["mean_gap"] @ rotation
        np.testing.assert_allclose(loads[i].normal_force, loads[i].area * 4.8e12 * mean_gap[i, 2], rtol=1e-10)
        np.testing.assert_allclose(loads[i].tangential_force[:2], -loads[i].area * 1.6e12 * mean_gap[i, :2],
                                   rtol=1e-10)
        for name, unit, value, expected in (
                ("tilted nodal displacement", "m", state.displacement, r["u"]),
                ("element mean stress", "Pa", state.stress, r["stress"]),
                ("signed nodal interface forces", "N", state.bond_force, r["bond"]),
                ("support reactions", "N", state.reaction_force, r["reaction"]),
                ("interface displacement jump", "m", gap, r["gap"]),
                ("elastic energy of the interface", "J", energy, r["energy"]),
                ("substrate tip z displacement", "m", tip[i], r["tip"] @ rotation[:, 2]),
                ("free-half signed slip toward the tip", "m", mean_gap[i, 0], expected_gap[0]),
                ("free-half signed opening", "m", mean_gap[i, 2], expected_gap[2]),
                ("free-half heater force", "N", force, r["force"]),
                ("free-half heater normal force", "N", loads[i].normal_force, -(r["force"] @ rotation[:, 2])),
                ("free-half heater moment", "N m", loads[i].moment @ rotation.T, r["moment"]),
                ("tilted patch force", "N", tilted_load.force, r["force"]),
                ("tilted patch moment", "N m", tilted_load.moment, r["moment"])):
            checks.append(observable(f"{name} at {tilted.time[i]:g} s", unit, "max relative difference",
                                     relative_difference(value, expected), 1e-9))
    emit(make_record(
        case="elastic-interface-heater-mixed-3d", physics="Reversible normal and tangential elastic interface",
        api="galerkin.transient_thermoelasticity3d.solve_thermoelasticity_history_3d",
        discretization="P1 tetrahedra with distinct displacements on matched P1 interface triangles",
        tool="scikit-fem", tool_discretization="P1 displacement and independent P1 interface traction",
        matched=["same heater, substrate, pulse temperatures, clamp and assumed interface stiffnesses",
                 "three-component rotation of the assembly and degree-four facet quadrature",
                 "surface traction integrated over the free half for force and moment, area-mean displacement jumps"],
        not_matched=["mixed reference integrates a traction compliance operator and solves for traction and displacement",
                     "the mechanical solvers share the electrothermal histories"],
        analytical_acceptance="tests/galerkin/test_elastic_interface3d.py", stopwatch=clock, observables=checks))
