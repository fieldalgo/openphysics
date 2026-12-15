# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.thermoelastic3d`` at ``element_order: 2`` against scikit-fem's ten-node tetrahedra (TQ4).

Registered before the implementation (2026-12-15). scikit-fem 12.0.2 (BSD-3-Clause, a test-only tool, as in
``test_crosscheck_skfem_thermoelastic3d.py``) assembles on the run's own mesh:

- the heat stage with ``ElementTetP2``: k and Q per tetrahedron classified by coordinates, the fixed faces found
  by coordinates (every P2 dof of the face held), convection and inward flux with its own facet forms;
- the solid with ``ElementVector(ElementTetP2)``: lambda and mu per tetrahedron and the thermal load of its own
  P2 temperature (quadrature of order 4), supports by coordinates on every P2 dof of their faces.

Dofs are matched by coordinates. Cases: XS1-P2 (card 1 at 40 um), XS2-P2 (the powered bar at 25 mm), XS4-P2
(card 2 at 0.1 m) and L3 (the three-layer stack of TQ3 at 0.5 mm). XS4-P2 (23,427 tetrahedra, 109,287 unknowns)
takes about 6 minutes on one thread, over a test file's two minutes, so it runs from
``studies/thermoelastic3d_p2.py card2`` with this file's ``_xs`` (met when it was run on 2026-12-15; largest
gated figure 1.3e-11, the z0 heat rate). Gate 1e-9 with
``crosscheck.relative_difference``-style max |a - b| / max |b|, for T and u at every dof, the volume-mean stress
of each tetrahedron, each support's reaction (supports sharing held dofs: the reference recovers its own six-node
boundary traction from the P2 facet mass matrix and integrates it per face), each fixed-temperature name's heat
rate, and the convective and flux heat rates (normalised by the generated heat plus |q A|).
"""
import copy

import numpy as np
import pytest

from crosscheck import Stopwatch, emit, make_record, observable, require_tool

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402
import test_crosscheck_skfem_thermoelastic3d as XS  # noqa: E402
import test_mechanics_thermoelastic3d as TS  # noqa: E402
import test_mechanics_thermoelastic3d_p2 as P2  # noqa: E402

GATE = 1e-9
T_REF = 300.0


def _p2(doc):
    doc = copy.deepcopy(doc)
    next(iter(doc["physics"].values()))["element_order"] = 2
    return doc


def _facets(skmesh, nodes, name):
    _ids, k, target = XS._face_nodes(nodes, name)
    return np.flatnonzero(np.all(skmesh.p[k, skmesh.facets] == target, axis=0)), k


def _heat(sk, skmesh, nodes, kappa, source, physics):
    from skfem.helpers import dot, grad
    from skfem.models.poisson import mass, unit_load

    basis = sk.Basis(skmesh, sk.ElementTetP2(), intorder=4)

    @sk.BilinearForm
    def conduction(u, v, w):
        return w["k"] * dot(grad(u), grad(v))

    @sk.LinearForm
    def load(v, w):
        return w["q"] * v

    stiffness = conduction.assemble(basis, k=XS._per_element(basis, kappa))
    rhs = load.assemble(basis, q=XS._per_element(basis, source))
    generated = float(rhs.sum())
    convective, flux_in = [], 0.0
    for name, c in physics.get("convection", {}).items():
        h, ambient = (float(c[key].split()[0]) for key in ("heat_transfer_coefficient", "ambient_temperature"))
        fbasis = sk.FacetBasis(skmesh, sk.ElementTetP2(), facets=_facets(skmesh, nodes, name)[0], intorder=4)
        face_mass, face_load = h * mass.assemble(fbasis), h * ambient * unit_load.assemble(fbasis)
        stiffness, rhs = stiffness + face_mass, rhs + face_load
        convective.append((face_mass, face_load))
    for name, value in physics.get("inward_heat_flux", {}).items():
        fbasis = sk.FacetBasis(skmesh, sk.ElementTetP2(), facets=_facets(skmesh, nodes, name)[0], intorder=4)
        face_load = float(value.split()[0]) * unit_load.assemble(fbasis)
        rhs = rhs + face_load
        flux_in += float(face_load.sum())
    fixed, by_name = {}, {}
    for name, value in physics.get("prescribed_temperature", {}).items():
        dofs = basis.get_dofs(_facets(skmesh, nodes, name)[0]).all()
        by_name[name] = dofs
        fixed.update(dict.fromkeys(dofs.tolist(), float(value.split()[0])))
    dofs = np.array(sorted(fixed))
    x = np.zeros(basis.N)
    x[dofs] = [fixed[d] for d in dofs]
    temperature = sk.solve(*sk.condense(stiffness, rhs, x=x, D=dofs))
    reaction = stiffness @ temperature - rhs
    rates = {name: float(reaction[d].sum()) for name, d in by_name.items()}
    outward_convective = float(sum((m @ temperature).sum() - f.sum() for m, f in convective))
    return basis, temperature, rates, outward_convective, generated, flux_in


def _solid(sk, skmesh, nodes, scalar, temperature, young, poisson, alpha, supports):
    from skfem.helpers import ddot, sym_grad, trace
    from skfem.models.poisson import mass, unit_load

    basis = sk.Basis(skmesh, sk.ElementVector(sk.ElementTetP2()), intorder=4)
    lam = young * poisson / ((1 + poisson) * (1 - 2 * poisson))
    mu = young / (2 * (1 + poisson))
    tbasis = basis.with_element(sk.ElementTetP2())
    rise = np.asarray(tbasis.interpolate(temperature)) - T_REF             # (T, Q) at the quadrature points
    pressure = ((3 * lam + 2 * mu) * alpha)[:, None] * rise

    @sk.BilinearForm
    def elastic(u, v, w):
        eu, ev = sym_grad(u), sym_grad(v)
        return w["lam"] * trace(eu) * trace(ev) + 2 * w["mu"] * ddot(eu, ev)

    @sk.LinearForm
    def thermal(v, w):
        return w["p"] * trace(sym_grad(v))

    stiffness = elastic.assemble(basis, lam=XS._per_element(basis, lam), mu=XS._per_element(basis, mu))
    rhs = thermal.assemble(basis, p=pressure)
    split = basis.split_indices()                                     # component c of scalar dof i
    held, faces = set(), {}
    for name, kind in supports.items():
        facets, k = _facets(skmesh, nodes, name)
        axes = (0, 1, 2) if kind == "fixed" else (k,)
        sdofs = scalar.get_dofs(facets).all()
        faces[name] = facets, axes, sdofs
        held.update((int(d), c) for d in sdofs for c in axes)
    D = np.array(sorted(int(split[c][d]) for d, c in held))
    u = sk.solve(*sk.condense(stiffness, rhs, D=D))
    residual = stiffness @ u - rhs
    reactions = {name: np.zeros(3) for name in faces}
    for c in range(3):
        active = {n: f for n, f in faces.items() if c in f[1]}
        if not active:
            continue
        r = residual[split[c]]
        alld = np.concatenate([f[2] for f in active.values()])
        if np.unique(alld).size == alld.size:
            for n, f in active.items():
                reactions[n][c] = float(r[f[2]].sum())
            continue
        shared = np.unique(alld)
        fb = {n: sk.FacetBasis(skmesh, sk.ElementTetP2(), facets=f[0], intorder=4) for n, f in active.items()}
        matrix = sum(mass.assemble(b) for b in fb.values())
        traction = sk.solve(matrix[shared][:, shared], r[shared])
        for n, b in fb.items():
            reactions[n][c] = float(unit_load.assemble(b)[shared] @ traction)
    displacement = np.stack([u[split[c]] for c in range(3)], axis=1)
    field = basis.interpolate(u)
    g = np.moveaxis(field.grad, (0, 1), (-2, -1))                     # (T, Q, 3, 3) du_i/dx_j
    strain = 0.5 * (g + np.swapaxes(g, -1, -2))
    eye = np.eye(3)
    stress_q = (lam[:, None, None, None] * np.trace(strain, axis1=-2, axis2=-1)[..., None, None] * eye
                + 2 * mu[:, None, None, None] * strain - pressure[..., None, None] * eye)
    dx = basis.dx                                                    # (T, Q)
    stress = np.einsum("tq,tqij->tij", dx, stress_q) / dx.sum(axis=1)[:, None, None]
    return displacement, stress, reactions


def _match(ours_points, doflocs):
    """index into the reference's dofs of each of our points (exact coordinates, metres)."""
    from scipy.spatial import cKDTree
    dist, index = cKDTree(doflocs.T).query(ours_points)
    scale = np.abs(ours_points).max()
    assert dist.max() <= 1e-12 * scale, dist.max()
    assert np.unique(index).size == len(index)
    return index


def _l3_classes(nodes, tets, mesh=None):
    z = nodes[tets].mean(axis=1)[:, 2]
    layer = np.clip(np.searchsorted(np.cumsum([l[5] for l in P2.L3]), z), 0, 2)
    return tuple(np.array([P2.L3[i][j] for i in layer]) for j in (0, 1, 2, 3, 4))


def _xs(case, doc, classes):
    sk = require_tool("scikit-fem")
    clock = Stopwatch()
    with clock("openphysics"):
        ours = run(Document.from_dict(_p2(doc)), verbose=False)
    assert ours.summary()["element_order"] == 2
    nodes, tets = np.asarray(ours.mesh.nodes), np.asarray(ours.mesh.tets)
    physics = next(iter(doc["physics"].values()))
    kappa, young, poisson, alpha, source = classes(nodes, tets, ours.mesh)
    with clock("reference"):
        skmesh = sk.MeshTet(np.ascontiguousarray(nodes.T), np.ascontiguousarray(tets.T), sort_t=False)
        scalar, temperature, rates, convective, generated, flux_in = _heat(sk, skmesh, nodes, kappa, source, physics)
        displacement, stress, reactions = _solid(sk, skmesh, nodes, scalar, temperature, young, poisson, alpha,
                                                 physics["supports"])
    index = _match(np.asarray(ours.node_coordinates), scalar.doflocs)
    rel = lambda a, b: float(np.max(np.abs(np.asarray(a) - b)) / np.max(np.abs(b)))  # noqa: E731
    summary = ours.summary()
    ours_reactions = {k: np.asarray(v["values"]) for k, v in summary["reaction_force_by_support"].items()}
    assert set(ours_reactions) == set(reactions)
    rmax = max(float(np.abs(r).max()) for r in reactions.values())
    heat_scale = generated + abs(flux_in)
    observables = [
        observable("temperature at every P2 dof", "K", "max abs diff / max abs",
                   rel(ours.temperature, temperature[index]), GATE),
        observable("displacement at every P2 dof", "m", "max abs diff / max abs",
                   rel(ours.displacement, displacement[index]), GATE),
        observable("volume-mean stress per tetrahedron (9 entries)", "Pa", "max abs diff / max abs",
                   rel(ours.stress, stress), GATE)]
    for name, r in reactions.items():
        observables.append(observable(f"reaction force of support {name}", "N", "max component abs diff / max |R|",
                                      float(np.max(np.abs(ours_reactions[name] - r))) / rmax, GATE))
    ours_rates = summary["reaction_heat_rate_by_boundary"]
    for name, rate in rates.items():
        observables.append(observable(f"reaction heat rate on {name}", "W", "abs diff / (generated + |q A|)",
                                      abs(ours_rates[name]["value"] - rate) / heat_scale, GATE))
    if physics.get("convection"):
        observables.append(observable("outward convective heat rate", "W", "abs diff / (generated + |q A|)",
                                      abs(summary["outward_convective_heat_rate"]["value"] - convective) / heat_scale,
                                      GATE))
    if physics.get("inward_heat_flux"):
        observables.append(observable("outward prescribed (flux) heat rate", "W", "abs diff / |q A|",
                                      abs(summary["outward_prescribed_heat_rate"]["value"] + flux_in) / abs(flux_in),
                                      GATE))
    for o in observables:
        print(f"{case}: {o['name']}: {o['value']:.3e}")
    emit(make_record(
        case=case, physics="steady heat then thermal stress, mechanics.thermoelastic3d, element_order 2",
        api="simcase.run (mechanics.thermoelastic3d, element_order 2)",
        discretization=f"ten-node tetrahedra (heat and solid), {ours.route} route",
        tool="scikit-fem",
        tool_discretization="ElementTetP2 heat and ElementVector(ElementTetP2) elasticity on the same mesh",
        matched=["mesh", "element (P2)", "per-tetrahedron k, Q, E, nu and alpha", "P2 thermal strain",
                 "fixed and held faces (every P2 dof)", "reaction sign and support attribution"],
        not_matched=["coefficients classified independently of simcase's region mapping",
                     "supports and faces found by coordinate", "the reference solid uses its own temperature",
                     "the reference recovers its own six-node boundary traction", "linear solver"],
        observables=observables, analytical_acceptance="tests/simcase/test_mechanics_thermoelastic3d_p2.py (TQ1-TQ3)",
        stopwatch=clock))
    for o in observables:
        assert o["value"] <= o["gate"], (o["name"], o["value"])


def test_xs1_p2_card1_fixed_and_rollers_against_skfem():
    _xs("thermoelastic3d-p2-card1-fixed-rollers", TS.card1(), XS._card1_classes)


def test_xs2_p2_powered_bar_rollers_against_skfem():
    _xs("thermoelastic3d-p2-powered-bar-25mm", TS._bar("25 mm"), XS._bar_classes)


def test_l3_p2_three_layer_stack_against_skfem():
    doc, _tags = P2.layered(P2.L3, "meshloom", 0.5)
    _xs("thermoelastic3d-p2-three-layer-stack", doc, _l3_classes)
