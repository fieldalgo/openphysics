# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent scikit-fem reference for ``mechanics.modes3d`` on the 3D view card.

The card ``model3d-via-stack.json`` ("Via in a layer stack", um), meshed at 40 um (meshloom route), z0
fixed, six modes; silicon (170 GPa, 0.28, 2330 kg/m^3), oxide (70 GPa, 0.17, 2200) and the copper via
(120 GPa, 0.34, 8960). The card is square and its via central, so some frequencies come in pairs.

Pre-registered (2026-12-04, before any measurement): scikit-fem ``ElementVector(ElementTetP1)``
assembles its own stiffness and consistent mass on our mesh, with each tetrahedron's E, nu and rho taken
from its centroid against the card's layers and via box, and the held nodes found by coordinate (z = 0).
Gates: the frequencies within 1e-9 relative; our shapes orthonormal under scikit-fem's mass matrix within
1e-10; within each cluster of frequencies (relative gap below 1e-6) the smallest singular value of
Phi_ref^T M Phi_ours at least 1 - 1e-8; and each mode's equilibrium with scikit-fem's K and M,
|K phi - lambda M phi| / |lambda M phi|, at most 1e-8. The mesh has fewer than 10,000 free unknowns.
"""

import numpy as np
import pytest
from scipy.linalg import eigh

from crosscheck import Stopwatch, emit, make_record, observable, require_tool

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402

import model3d_fixtures as fx  # noqa: E402

UM = 1e-6
SILICON, OXIDE, COPPER = (170e9, 0.28, 2330.0), (70e9, 0.17, 2200.0), (120e9, 0.34, 8960.0)
COUNT = 6
CLUSTER = 1e-6


def _document():
    data = fx.card()
    data["name"] = "Via in a layer stack, modes"
    data["mesh"] = {"element_size": "40 um"}
    data["materials"] = {m: {"youngs_modulus": f"{e / 1e9:g} GPa", "poisson_ratio": nu,
                             "mass_density": f"{rho!r} kg/m^3"}
                         for m, (e, nu, rho) in {"silicon": SILICON, "silicon_dioxide": OXIDE, "copper": COPPER}.items()}
    data["physics"] = {"modes": {"type": "mechanics.modes3d", "supports": {"z0": "fixed"}, "mode_count": COUNT}}
    return data


def _materials(centroids):
    """Per tetrahedron (lambda, mu, rho) from its centroid (m): the via box, the oxide layer, else silicon."""
    x, y, z = centroids.T / UM
    via = (x > 4) & (x < 6) & (y > 4) & (y < 6) & (z > 2) & (z < 3)
    oxide = (z > 2) & (z < 3) & ~via
    pick = [np.where(via, COPPER[i], np.where(oxide, OXIDE[i], SILICON[i])) for i in range(3)]
    e, nu, rho = pick
    return e * nu / ((1 + nu) * (1 - 2 * nu)), e / (2 * (1 + nu)), rho


def _clusters(f):
    groups, start = [], 0
    for i in range(1, len(f) + 1):
        if i == len(f) or f[i] - f[i - 1] > CLUSTER * f[i]:
            groups.append(list(range(start, i)))
            start = i
    return groups


def test_skfem_same_mesh_modes():
    sk = require_tool("scikit-fem")
    from skfem.helpers import ddot, dot, sym_grad, trace
    clock = Stopwatch()
    with clock("openphysics"):
        ours = run(Document.from_dict(_document()), verbose=False)
    assert ours.route == "meshloom"
    nodes, tets = np.asarray(ours.mesh.nodes, dtype=float), np.asarray(ours.mesh.tets)
    held = np.flatnonzero(nodes[:, 2] == 0.0)
    assert set(held.tolist()) == set(np.unique(ours.mesh.tagged_faces["z0"]).tolist())
    with clock("reference"):
        mesh = sk.MeshTet(nodes.T.copy(), tets.T.copy(), sort_t=False)
        basis = sk.Basis(mesh, sk.ElementVector(sk.ElementTetP1()))
        lam, mu, rho = _materials(nodes[tets].mean(axis=1))
        nqp = basis.X.shape[1]

        @sk.BilinearForm
        def stiffness(u, v, w):
            return 2 * w.mu * ddot(sym_grad(u), sym_grad(v)) + w.lam * trace(sym_grad(u)) * trace(sym_grad(v))

        @sk.BilinearForm
        def mass(u, v, w):
            return w.rho * dot(u, v)

        def per_element(a):
            return np.repeat(a[:, None], nqp, axis=1)
        k_full = stiffness.assemble(basis, lam=per_element(lam), mu=per_element(mu))
        m_full = mass.assemble(basis, rho=per_element(rho))
        free = np.setdiff1d(np.arange(basis.N), basis.nodal_dofs[:, held].ravel())
        assert free.size < 10_000
        k = k_full[free][:, free].toarray()
        m = m_full[free][:, free].toarray()
        values, reference = eigh(k, m, subset_by_index=(0, COUNT - 1))
    frequency = np.sqrt(values) / (2 * np.pi)
    shapes = np.empty((basis.N, COUNT))
    shapes[basis.nodal_dofs.T] = ours.mass_normalized_displacement.transpose(1, 2, 0)
    shapes = shapes[free]
    gram = shapes.T @ m @ shapes
    clusters = _clusters(frequency)
    worst_subspace = 0.0
    for group in clusters:
        sigma = np.linalg.svd(reference[:, group].T @ m @ shapes[:, group], compute_uv=False)
        worst_subspace = max(worst_subspace, float(1 - sigma.min()))
    lam_ours = (2 * np.pi * ours.frequency) ** 2
    equilibrium = np.linalg.norm(k @ shapes - (m @ shapes) * lam_ours, axis=0) / np.linalg.norm((m @ shapes) * lam_ours,
                                                                                               axis=0)
    observables = [
        observable("frequencies", "Hz", "max relative difference",
                   float(np.max(np.abs(ours.frequency / frequency - 1))), 1e-9),
        observable("mass orthonormality", "1", "max |Phi^T M Phi - I|", float(np.abs(gram - np.eye(COUNT)).max()), 1e-10),
        observable("mode subspaces", "1", "1 - smallest singular value per cluster", worst_subspace, 1e-8),
        observable("equilibrium", "1", "max |K phi - lambda M phi| / |lambda M phi|", float(equilibrium.max()), 1e-8)]
    print("clusters", clusters, "frequencies", ours.frequency)
    emit(make_record(
        case="mechanics-modes3d-card1-40um", physics="undamped structural modes, mechanics.modes3d",
        api="simcase.run (mechanics.modes3d)", discretization=f"P1 tetrahedra, consistent mass, {ours.route} route",
        tool="scikit-fem", tool_discretization="ElementVector(ElementTetP1), consistent mass, scipy eigh on the same mesh",
        matched=["mesh (nodes, tetrahedra)", "element (vector P1)", "consistent mass", "per-tetrahedron E, nu, rho",
                 "held nodes"],
        not_matched=["E, nu and rho classified by centroid, independently of simcase's region mapping",
                     "held nodes found by coordinate, not by simcase's tags", "dense eigensolver"],
        observables=observables,
        analytical_acceptance="tests/simcase/test_mechanics_modes3d.py (FE3, FE4, FE5)",
        stopwatch=clock))
    for item in observables:
        assert item["passed"], item
