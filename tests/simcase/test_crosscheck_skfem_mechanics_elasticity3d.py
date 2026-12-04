# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent scikit-fem reference for ``mechanics.elasticity3d`` on the 3D view card.

The card ``model3d-via-stack.json`` ("Via in a layer stack", um): silicon 0-2 and 3-4, oxide 2-3 and a
copper via x, y in [4, 6] through the oxide, over a 10 x 10 footprint, meshed at 40 um (meshloom route),
z0 fixed. Three cases, one load each: a traction (1, 0.3, -0.2) MPa on x1; a gauge pressure 2 MPa on
x1; a body force (0, 0, -1e9) N/m^3.

Pre-registered (2026-12-04, before any measurement): scikit-fem ``ElementVector(ElementTetP1)``
assembles its own stiffness and load on our mesh, with each tetrahedron's Lame parameters taken from
the card by an independent classification (the tetrahedron's centroid against the card's layers and
via box), the surface load on the facets found by coordinate (x = 10 um) and the outward normal of
that plane, and Dirichlet on the nodes at z = 0. Gates: the nodal displacement, the stress of every
tetrahedron and the reaction (nodal, and summed over z0) agree within 1e-9 of their largest entry.
The mesh has fewer than 10,000 free unknowns, so galerkin solves directly.
"""

import numpy as np
import pytest

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402

import model3d_fixtures as fx  # noqa: E402

UM = 1e-6
#: (E Pa, nu) of the card's three materials
SILICON, OXIDE, COPPER = (170e9, 0.28), (70e9, 0.17), (120e9, 0.34)
LOADS = {
    "traction": {"traction": {"x1": ["1 MPa", "0.3 MPa", "-0.2 MPa"]}},
    "pressure": {"gauge_pressure": {"x1": "2 MPa"}},
    "body_force": {"body_force_density": ["0 N/m^3", "0 N/m^3", "-1e9 N/m^3"]},
}
SURFACE = {"traction": np.array([1e6, 0.3e6, -0.2e6]), "pressure": np.array([-2e6, 0.0, 0.0]),
           "body_force": None}                       # the pressure as -p n, n = +x on x1
BODY = {"traction": None, "pressure": None, "body_force": np.array([0.0, 0.0, -1e9])}
GATE = 1e-9


def _document(case):
    data = fx.card()
    data["name"] = f"Via in a layer stack, {case}"
    data["mesh"] = {"element_size": "40 um"}
    data["materials"] = {"silicon": {"youngs_modulus": "170 GPa", "poisson_ratio": 0.28},
                         "silicon_dioxide": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.17},
                         "copper": {"youngs_modulus": "120 GPa", "poisson_ratio": 0.34}}
    data["physics"] = {"load": {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"}, **LOADS[case]}}
    return data


def test_the_card_is_the_registered_case():
    comp = fx.card()["geometry"]["components"]["stack3d"]
    assert comp["length_unit"] == "um"
    assert {k: comp["domain"][k] for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")} == {
        "xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 4}


def _lame(centroids):
    """Per tetrahedron (lambda, mu) from its centroid (m): the via box, the oxide layer, else silicon."""
    x, y, z = centroids.T / UM
    via = (x > 4) & (x < 6) & (y > 4) & (y < 6) & (z > 2) & (z < 3)
    oxide = (z > 2) & (z < 3) & ~via
    e = np.where(via, COPPER[0], np.where(oxide, OXIDE[0], SILICON[0]))
    nu = np.where(via, COPPER[1], np.where(oxide, OXIDE[1], SILICON[1]))
    return e * nu / ((1 + nu) * (1 - 2 * nu)), e / (2 * (1 + nu))


def _skfem(sk, nodes, tets, surface, body):
    from skfem.helpers import ddot, dot, sym_grad, trace
    mesh = sk.MeshTet(nodes.T.copy(), tets.T.copy(), sort_t=False)
    element = sk.ElementVector(sk.ElementTetP1())
    basis = sk.Basis(mesh, element)
    lam, mu = _lame(nodes[tets].mean(axis=1))
    nqp = basis.X.shape[1]

    @sk.BilinearForm
    def stiffness(u, v, w):
        return 2 * w.mu * ddot(sym_grad(u), sym_grad(v)) + w.lam * trace(sym_grad(u)) * trace(sym_grad(v))

    matrix = stiffness.assemble(basis, lam=np.repeat(lam[:, None], nqp, axis=1),
                                mu=np.repeat(mu[:, None], nqp, axis=1))
    load = np.zeros(matrix.shape[0])
    if body is not None:
        @sk.LinearForm
        def body_load(v, w):
            return dot(body[:, None, None], v)
        load += body_load.assemble(basis)
    if surface is not None:
        x_max = nodes[:, 0].max()
        facets = mesh.facets_satisfying(lambda p: np.isclose(p[0], x_max, rtol=0, atol=1e-9 * x_max))
        face_basis = sk.FacetBasis(mesh, element, facets=facets)

        @sk.LinearForm
        def surface_load(v, w):
            return dot(surface[:, None, None], v)
        load += surface_load.assemble(face_basis)
    held = np.flatnonzero(nodes[:, 2] == 0.0)
    fixed_dofs = basis.nodal_dofs[:, held].ravel()
    u = sk.solve(*sk.condense(matrix, load, D=fixed_dofs))
    gradient = basis.interpolate(u).grad[:, :, :, 0].transpose(2, 0, 1)
    strain = (gradient + gradient.swapaxes(1, 2)) / 2
    stress = 2 * mu[:, None, None] * strain + (lam * np.trace(strain, axis1=1, axis2=2))[:, None, None] * np.eye(3)
    residual = matrix @ u - load
    reaction = np.zeros_like(residual)
    reaction[fixed_dofs] = residual[fixed_dofs]
    return u[basis.nodal_dofs].T, stress, reaction[basis.nodal_dofs].T, held


@pytest.mark.parametrize("case", list(LOADS))
def test_skfem_same_mesh(case):
    sk = require_tool("scikit-fem")
    clock = Stopwatch()
    with clock("openphysics"):
        ours = run(Document.from_dict(_document(case)), verbose=False)
    free = 3 * ours.mesh.num_nodes - len(ours.arrays()["prescribed_components"])
    assert ours.route == "meshloom" and free < 10_000
    nodes, tets = np.asarray(ours.mesh.nodes, dtype=float), np.asarray(ours.mesh.tets)
    with clock("reference"):
        u, stress, reaction, held = _skfem(sk, nodes, tets, SURFACE[case], BODY[case])
    assert set(held.tolist()) == set(np.unique(ours.mesh.tagged_faces["z0"]).tolist())
    by_support = np.asarray(ours.summary()["reaction_force_by_support"]["z0"]["values"])
    total = reaction.sum(axis=0)
    observables = [
        observable("nodal displacement", "m", "max abs diff / max abs", relative_difference(ours.displacement, u), GATE),
        observable("tetrahedron stress", "Pa", "max abs diff / max abs", relative_difference(ours.stress, stress), GATE),
        observable("nodal reaction", "N", "max abs diff / max abs",
                   relative_difference(ours.reaction_force, reaction), GATE),
        observable("reaction on z0", "N", "max abs diff / max abs", relative_difference(by_support, total), GATE)]
    emit(make_record(
        case=f"mechanics-elasticity3d-card1-{case}-40um", physics="static linear elasticity, mechanics.elasticity3d",
        api="simcase.run (mechanics.elasticity3d)", discretization=f"P1 tetrahedra, {ours.route} route",
        tool="scikit-fem", tool_discretization="ElementVector(ElementTetP1) on the same mesh",
        matched=["mesh (nodes, tetrahedra)", "element (vector P1)", "per-tetrahedron E and nu", "load",
                 "Dirichlet nodes"],
        not_matched=["E and nu classified by centroid, independently of simcase's region mapping",
                     "loaded facets and Dirichlet nodes found by coordinate, not by simcase's tags",
                     "the pressure written as a traction by hand", "linear solver"],
        observables=observables,
        analytical_acceptance="tests/simcase/test_mechanics_elasticity3d.py (ME2, ME3, the cube, ME4)",
        stopwatch=clock))
    for item in observables:
        assert item["passed"], item
