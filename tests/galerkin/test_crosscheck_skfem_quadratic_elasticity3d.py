# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent mixed quadratic displacement/traction reference on two heated elastic solids."""
import numpy as np
import pytest
from scipy.sparse import bmat, csr_matrix
from scipy.sparse.linalg import splu

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.mesh3d import Mesh3D
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d
from test_bonded_thermoelasticity3d import BOND, layer_pair


ROTATION = np.array([[1., 2., 2.], [2., 1., -2.], [-2., 2., -1.]]) / 3.
YOUNG = np.array([75e9, 115e9])
POISSON = np.array([.27, .19])
EXPANSION = np.array([15e-6, 6e-6])
KN, KT = 4.2e12, 1.3e12
BODY = np.array([6e6, -3e6, 8e6])  # N/m³
TRACTION = np.array([.5e6, .2e6, -.35e6])  # Pa


def _rise(x, upper, amplitude):
    # x has leading Cartesian axis, in the rotated world frame. This is a distinct
    # quadratic field in each material, with a jump at the geometric interface.
    a, b, c = x / .025
    return amplitude * (20 + 7 * a - 3 * b + 5 * c + 9 * a * c + 12 * b**2 + upper * (17 - 12 * a * b))


def _reference(sk, mesh, patch_vertices, origin, perfect, amplitudes):
    from skfem.helpers import ddot, div, dot, eye, sym_grad
    from skfem.models.elasticity import lame_parameters, linear_elasticity, linear_stress

    lin = mesh.linear_mesh
    ref = sk.MeshTet(lin.nodes.T.copy(), lin.tets.T.copy(), sort_t=False)
    scalar = sk.Basis(ref, sk.ElementTetP2(), intorder=5)
    element = sk.ElementVector(sk.ElementTetP2())
    vec = sk.Basis(ref, element, quadrature=scalar.quadrature)
    # Match edge DOFs by endpoint IDs; a location lookup alone would merge the two traces.
    edge_id = {tuple(pair): i for i, pair in enumerate(ref.edges.T)}
    edge_order = [edge_id[tuple(e)] for e in mesh.edges]
    ids = np.r_[scalar.nodal_dofs[0], scalar.edge_dofs[0, edge_order]]
    components = np.asarray(vec.split_indices())
    nodal = components[:, ids].T
    np.testing.assert_allclose(scalar.doflocs[:, ids].T, mesh.nodes, atol=1e-15)

    def facets(tris):
        wanted = {tuple(sorted(tri)) for tri in tris}
        return np.array([i for i, tri in enumerate(ref.facets.T) if tuple(tri) in wanted])

    def facetbasis(tris):
        return sk.FacetBasis(ref, element, facets=facets(tris), intorder=5)

    def sorted_trace(tris):
        dofs = scalar.get_dofs(facets=facets(tris)).all()
        xyz = scalar.doflocs[:, dofs].round(14)
        return dofs[np.lexsort((xyz[2], xyz[1], xyz[0]))]

    face = facetbasis(lin.tagged_faces[BOND[1]])
    measured = facetbasis(patch_vertices)
    traces = [sorted_trace(lin.tagged_faces[tag]) for tag in BOND]
    np.testing.assert_allclose(scalar.doflocs[:, traces[0]], scalar.doflocs[:, traces[1]], atol=1e-15)
    lower, upper = (components[:, tr].T.ravel() for tr in traces)
    row = np.arange(len(upper))
    jump = csr_matrix((np.r_[np.ones(len(row)), -np.ones(len(row))], (np.tile(row, 2), np.r_[upper, lower])),
                      shape=(len(row), vec.N))
    material = lin.regions[:, None]
    lam, mu = lame_parameters(YOUNG[material], POISSON[material])
    alpha = EXPANSION[material]
    bulk = linear_elasticity(lam, mu).assemble(vec)

    @sk.BilinearForm
    def trace_work(p, v, w):
        return dot(p, v)

    @sk.BilinearForm
    def compliance_form(p, q, w):
        pn, qn = dot(p, w.n), dot(q, w.n)
        return pn * qn / KN + (dot(p, q) - pn * qn) / KT

    @sk.LinearForm
    def external(v, w):
        return dot(w.load, v)

    @sk.LinearForm
    def eigenstrain(v, w):
        return (3 * lam + 2 * mu) * alpha * w.rise * div(v)

    @sk.LinearForm
    def internal(v, w):
        return ddot(w.sigma, sym_grad(v))

    mass = trace_work.assemble(face)[upper][:, upper]
    compliance = compliance_form.assemble(face)[upper][:, upper] if not perfect else csr_matrix(mass.shape)
    coupling = mass @ jump
    fixed = vec.get_dofs(facets=facets(lin.tagged_faces["lower_x0"])).all()
    free = np.setdiff1d(np.arange(vec.N), fixed)
    # Balance the dimensions of the saddle matrix. Its extra unknown is a
    # quadratic traction (Pa), with positive p exerting -p on the upper solid.
    scale = np.median(bulk.diagonal()) / np.median(mass.diagonal())
    offdiag = scale * coupling[:, free]
    factor = splu(bmat([[bulk[free][:, free], offdiag.T],
                        [offdiag, -scale**2 * compliance]], format="csc"))
    applied = external.assemble(vec, load=BODY[:, None, None]) + external.assemble(
        facetbasis(lin.tagged_faces["upper_z1"]), load=TRACTION[:, None, None])
    results = []
    for amplitude in amplitudes:
        rise = _rise(vec.global_coordinates(), material, amplitude)
        load = applied + eigenstrain.assemble(vec, rise=rise)
        state = factor.solve(np.r_[load[free], np.zeros(len(row))])
        for step in range(3):
            coeff = np.zeros(vec.N)
            coeff[free] = state[:len(free)]
            p = scale * state[len(free):]
            strain = sym_grad(vec.interpolate(coeff))
            sigma = linear_stress(lam, mu)(strain - eye(alpha * rise, 3))
            body_residual = internal.assemble(vec, sigma=sigma) - applied
            bond = -(coupling.T @ p)
            if step < 2:
                state += factor.solve(np.r_[(bond - body_residual)[free],
                                            scale * (compliance @ p - coupling @ coeff)])
        reaction = np.zeros(vec.N)
        reaction[fixed] = (body_residual - bond)[fixed]
        field = np.zeros(vec.N)
        field[upper] = p
        traction = -measured.interpolate(field).transpose(1, 2, 0)
        arms = measured.global_coordinates().transpose(1, 2, 0) - origin
        force = np.einsum("fqi,fq->i", traction, measured.dx)
        moment = np.einsum("fqi,fq->i", np.cross(arms, traction), measured.dx)

        def mean(field):
            return ((field * vec.dx).sum(axis=-1) / vec.dx.sum(axis=-1)).transpose(2, 0, 1)

        results.append((coeff[nodal], mean(strain), mean(sigma), applied[nodal], reaction[nodal], bond[nodal],
                        force, moment))
    return results


@pytest.mark.parametrize("perfect", [False, True], ids=["finite", "perfect"])
def test_quadratic_mixed_thermoelastic_solids(perfect):
    sk = require_tool("scikit-fem")
    base = layer_pair(.04, .023, [.009, .006], 2, 1, 1)
    faces = dict(base.tagged_faces)
    # Reverse tag row order and cycle corner order on one side of the split.
    faces[BOND[0]] = np.roll(faces[BOND[0]][::-1], 1, axis=1)
    lin = Mesh3D(base.nodes @ ROTATION.T, base.tets, regions=base.regions, region_names=base.region_names,
                 tagged_faces=faces)
    mesh = QuadraticMesh3D.from_mesh(lin)
    upper = np.zeros(mesh.num_nodes, dtype=bool)
    upper[mesh.tets[lin.regions == 1].ravel()] = True
    amplitudes = np.array([.25, 1., .8, .1])
    time = np.array([0., .4, 1., 2.])
    indices = [0, 1, 3]
    origin = ROTATION @ np.array([.012, .003, .002])
    delta = ROTATION @ np.array([-.002, .006, .004])
    # Continuous multiplier traction is measured over the whole perfect tag.
    # Finite-law tractions are resolved pointwise and are integrated on two selected triangles.
    def patch(tag):
        tri = faces[tag]
        return np.arange(len(tri)) if perfect else np.flatnonzero(base.nodes[tri, 0].mean(axis=1) > .02)

    rows = patch(BOND[1])
    boundary = {"bonded_interfaces": [BOND]} if perfect else {
        "interface_normal_stiffness": {BOND: KN}, "interface_tangential_stiffness": {BOND: KT}}
    temperature = 300. + np.array([_rise(mesh.nodes.T, upper, a) for a in amplitudes])
    clock = Stopwatch()
    with clock("openphysics"):
        result = solve_thermoelasticity_history_3d(
            mesh, time=time, sample_indices=indices, temperature=temperature, stress_free_temperature=300.,
            youngs_modulus=dict(zip(lin.region_names, YOUNG)), poisson_ratio=dict(zip(lin.region_names, POISSON)),
            linear_expansion_coefficient=dict(zip(lin.region_names, EXPANSION)), body_force_density=BODY,
            traction={"upper_z1": TRACTION},
            prescribed_displacement={(n, a): 0. for n in mesh.boundary["lower_x0"] for a in range(3)}, **boundary)
    with clock("reference"):
        snapshots = _reference(sk, mesh, faces[BOND[1]][rows], origin, perfect, amplitudes[indices])
    assert result.sample_indices == tuple(indices)
    np.testing.assert_array_equal(result.time, time[indices])
    comparisons = []
    for t, state, expected in zip(result.time, result.steps, snapshots):
        u, strain, stress, applied, reaction, bond, force, moment = expected
        measured = state.bond_resultant(BOND[1], position=origin, face_indices=rows)
        other = state.bond_resultant(BOND[0], position=origin, face_indices=patch(BOND[0]))
        shifted = state.bond_resultant(BOND[1], position=origin + delta, face_indices=rows)
        np.testing.assert_allclose(measured.outward_normal, -ROTATION[:, 2], rtol=0., atol=1e-13)
        for name, unit, actual, target in (
            ("nodal displacement", "m", state.displacement, u), ("mean strain", "1", state.strain, strain),
            ("mean stress", "Pa", state.stress, stress), ("applied nodal force", "N", state.applied_force, applied),
            ("support reactions", "N", state.reaction_force, reaction), ("nodal bond forces", "N", state.bond_force, bond),
            ("force on upper solid", "N", measured.force, force), ("moment on upper solid", "N m", measured.moment, moment),
            ("normal force on upper solid", "N", measured.normal_force, -ROTATION[:, 2] @ force),
            ("opposing lower force", "N", other.force, -force), ("opposing lower moment", "N m", other.moment, -moment),
            ("shifted moment", "N m", shifted.moment, moment - np.cross(delta, force)),
        ):
            comparisons.append(observable(f"{name} at {t:g} s", unit, "max relative difference",
                                          relative_difference(actual, target), 1e-9))
        for body in (upper, ~upper):
            external = (state.applied_force + state.reaction_force + state.bond_force)[body]
            scale = np.linalg.norm(external, axis=1).sum()
            assert np.linalg.norm(external.sum(axis=0)) <= scale * 1e-10
            assert np.linalg.norm(np.cross(mesh.nodes[body] - origin, external).sum(axis=0)) <= .05 * scale * 1e-10
    model = "perfect" if perfect else "finite"
    emit(make_record(
        case=f"quadratic-{model}-bonded-solids-3d", physics="Quasistatic elasticity of two heated, joined solids",
        api="galerkin.transient_thermoelasticity3d.solve_thermoelasticity_history_3d",
        discretization="Straight Tet10 solids with six-node triangular interfaces",
        tool="scikit-fem", tool_discretization="Vector ElementTetP2 with independent P2 surface traction",
        matched=["elastic and thermal expansion constants, mechanical loading and support on original geometry",
                 "quadratic temperatures prescribed separately on each material at three selected times"],
        not_matched=["reference evaluates the temperature polynomial directly at volume quadrature points",
                     "mixed traction equilibrium uses independent volume and face integration of order five"],
        analytical_acceptance="tests/galerkin/test_quadratic_elasticity3d.py", observables=comparisons, stopwatch=clock))
