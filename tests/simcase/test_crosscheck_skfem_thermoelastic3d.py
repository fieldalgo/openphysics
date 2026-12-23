# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent scikit-fem cross-checks for ``mechanics.thermoelastic3d`` (XS).

Same discretization (pre-registered 2026-11-29, before measuring, on
c29a40f): scikit-fem assembles the heat stage (``ElementTetP1``
stiffness, source and convection facet terms) and the solid stage (``ElementVector(ElementTetP1)``
elasticity with lambda and mu per tetrahedron, and the thermal load) on our mesh, and solves both
with its own solver. The solid uses the reference's own temperature, so the chain is independent.
Coefficients come from the document by an independent classification (card 1: the tetrahedron's
centroid against the card's layers and via box; the bar: one material). Dirichlet nodes, held
components and convection facets come from coordinates. The gate is the repo's same-discretization
gate, 1e-9 relative (docs/reference-comparisons.md).

Engine facts the comparison relies on, read from the engine's docs and code before the first run:
- the free strain is alpha (mean T - Tref) I with mean T the average of the tetrahedron's four
  nodal values (docs/packages/galerkin/thermoelasticity3d.md). For P1, eps(v) is constant on a
  tetrahedron, so the reference's load integral of (3 lambda + 2 mu) alpha dT div v is exact with
  dT the tetrahedron mean of the reference's own nodal T minus Tref.
- stress is tension positive, sigma = lambda tr(eps) I + 2 mu eps - (3 lambda + 2 mu) alpha dT I.
- a fixed support holds all three components of its nodes; a roller holds the component normal to
  its plane face (docs/packages/simcase/mechanics_thermoelastic3d.md). Both hold zero.
- ``reaction_force`` is the force the support exerts on the body, positive along each axis:
  the residual K u - f (f including the thermal load) at the held components, so K u = f + R
  (galerkin ``_elasticity3d.fields``; ``simcase.mechanics3d.REACTION_SIGN``). Each (node,
  component) counts under the first support in document order that holds it.
  This describes the original comparison on c29a40f.

XS1(c), re-registered 2026-12-04 before the v3 reference measurement: recover a scalar P1
traction for each held component by solving the boundary mass system on the supporting faces
using the independent elastic residual. Integrate it on each support to allocate shared-node
forces. Retain the maximum absolute component difference divided by the largest absolute
reference support component, with a limit of 1e-9. Keep the original failure in the record.

Cases:
- XS1: TS1's card 1 plus solid mechanics at 40 um (meshloom route): z0 fixed, x0 and y0 rollers;
  300 K on z0, convection 1000 W/(m^2 K) to 300 K on z1, 1e15 W/m^3 in the via.
- XS2: TS3's powered bar at 25 mm (extrude route), nu = 0, rollers on all six faces.
- XS3: card 1 as XS1 with only the 3-2-1 roller set: x0, y0 and z0 rollers.
Gated, 1e-9: nodal u (relative to max |u|); per-tetrahedron stress, all nine entries (relative
to max |sigma|); each support's reaction components (relative to the largest |R| over all
supports and components); nodal T; each prescribed_temperature name's reaction heat rate and the
outward convective heat rate (relative to the generated heat).
Reported only: the total reaction of each tool against zero (the thermal load is self-equilibrated),
relative to max |R|; and for XS2 the stress difference relative to max |sigma_zz|.

Result (2026-11-29, on c29a40f): XS1 and XS2 pass every gate (<= 8.5e-13). XS3's gate (c) FAILED as
registered: each support's net reaction is zero by statics there, so its normaliser is round-off;
u and stress agreed to 1.4e-13. Re-registered after that result, before measuring, as XS3-n: at
every held (node, component) |R_ours - R_ref| / max held |R_ref| <= 1e-9, and in each tool every
support's summed reaction <= 1e-12 x that tool's largest nodal |R|. XS3's (c) is now reported only;
the same nodal comparison is reported for XS1 and XS2.

XS4 (pre-registered 2026-11-29 after XS1-XS3, before measuring): card 2's geometry on the builder
route at 0.1 m (slab k 1, E 70 GPa, nu 0.3, alpha 10 ppm/K; copper k 100, E 120 GPa, nu 0.34,
alpha 17 ppm/K), z0 at 300 K, 100 W/m^2 into z1, no source, z0 fixed and z1 roller; gated as XS
(a)-(d) plus the flux rate |outward_prescribed_ours + q A_ref| / |q A_ref| <= 1e-9; the nodal
reactions are reported. Before XS4's first run (a decision of 2026-11-29) the normaliser
of (d)'s heat-rate gates was corrected from the generated heat to generated + |q A|: the generated
heat is zero in a source-free case, so the registered normaliser could not be evaluated. XS1-XS3
have no flux, so their normaliser and values are unchanged.

XS5: one steel cube is held on x0 and a second touches it on an edge or at one point.
The run must refuse one and three free motions respectively. Assemble the P1 stiffness with
scikit-fem on the same tetrahedra, eliminate x0, and count eigenvalues of the symmetric free
block within n * machine epsilon * spectral radius of zero (the standard numerical rank scale).
"""
import copy

import numpy as np
import pytest

from crosscheck import Stopwatch, emit, make_record, observable, require_tool

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, build_thermal3d_mesh, run  # noqa: E402
import test_joule_steady3d as J  # noqa: E402
import test_mechanics_thermoelastic3d as TS  # noqa: E402

GATE = 1e-9
UM = 1e-6
T_REF = 300.0
AXIS = {"x": 0, "y": 1, "z": 2}
#: outer face name -> (axis, which end): the card's tags and the extrude route's
FACES = {"x0": ("x", 0), "x1": ("x", 1), "y0": ("y", 0), "y1": ("y", 1), "z0": ("z", 0), "z1": ("z", 1),
         "left": ("x", 0), "right": ("x", 1), "bottom": ("y", 0), "top": ("y", 1)}


def _skfem():
    sk = require_tool("scikit-fem")
    return sk


def _per_element(basis, values):
    return np.repeat(np.asarray(values, dtype=float)[:, None], basis.X.shape[-1], axis=1)


def _face_nodes(nodes, name):
    axis, end = FACES[name]
    k = AXIS[axis]
    target = nodes[:, k].max() if end else nodes[:, k].min()
    return np.flatnonzero(nodes[:, k] == target), k, target


# ----------------------------------------------------------------------------- the reference

def _heat(sk, skmesh, nodes, kappa, source, physics):
    from skfem.helpers import dot, grad
    from skfem.models.poisson import mass, unit_load

    basis = sk.Basis(skmesh, sk.ElementTetP1())

    @sk.BilinearForm
    def conduction(u, v, w):
        return w["k"] * dot(grad(u), grad(v))

    @sk.LinearForm
    def load(v, w):
        return w["q"] * v

    stiffness = conduction.assemble(basis, k=_per_element(basis, kappa))
    rhs = load.assemble(basis, q=_per_element(basis, source))
    generated = float(rhs.sum())
    convective = []
    for name, c in physics.get("convection", {}).items():
        h, ambient = (float(c[key].split()[0]) for key in ("heat_transfer_coefficient", "ambient_temperature"))
        _ids, k, target = _face_nodes(nodes, name)
        facets = np.flatnonzero(np.all(skmesh.p[k, skmesh.facets] == target, axis=0))
        fbasis = sk.FacetBasis(skmesh, sk.ElementTetP1(), facets=facets)
        face_mass, face_load = h * mass.assemble(fbasis), h * ambient * unit_load.assemble(fbasis)
        stiffness, rhs = stiffness + face_mass, rhs + face_load
        convective.append((face_mass, face_load))
    flux_in = 0.0                                                  # XS4: q int v on the face, into the body
    for name, value in physics.get("inward_heat_flux", {}).items():
        _ids, k, target = _face_nodes(nodes, name)
        facets = np.flatnonzero(np.all(skmesh.p[k, skmesh.facets] == target, axis=0))
        face_load = float(value.split()[0]) * unit_load.assemble(sk.FacetBasis(skmesh, sk.ElementTetP1(),
                                                                                 facets=facets))
        rhs = rhs + face_load
        flux_in += float(face_load.sum())
    fixed = {}
    for name, value in physics.get("prescribed_temperature", {}).items():
        ids, _k, _t = _face_nodes(nodes, name)
        fixed.update(dict.fromkeys(ids.tolist(), float(value.split()[0])))
    dofs = np.array(sorted(fixed))
    x = np.zeros(len(nodes))
    x[dofs] = [fixed[d] for d in dofs]
    temperature = sk.solve(*sk.condense(stiffness, rhs, x=x, D=dofs))
    reaction = stiffness @ temperature - rhs                       # into the body at the fixed nodes
    rates, seen = {}, set()
    for name in physics.get("prescribed_temperature", {}):
        ids, _k, _t = _face_nodes(nodes, name)
        mine = [n for n in ids.tolist() if n not in seen]
        seen.update(mine)
        rates[name] = float(reaction[mine].sum())
    outward_convective = float(sum((m @ temperature).sum() - f.sum() for m, f in convective))
    return temperature, rates, outward_convective, generated, flux_in


def _support_reactions(sk, skmesh, faces, residual):
    """Integrate the independently recovered traction on each support, in newtons."""
    from skfem.models.poisson import mass, unit_load

    forces = {name: np.zeros(3) for name in faces}
    for component in range(3):
        active = {name: ids for name, (ids, axes) in faces.items() if component in axes}
        if not active:
            continue
        nodes = {name: np.unique(skmesh.facets[:, ids]) for name, ids in active.items()}
        all_nodes = np.concatenate(list(nodes.values()))
        held = np.unique(all_nodes)
        if held.size == all_nodes.size:
            for name, ids in nodes.items():
                forces[name][component] = sum(residual[component, ids])
            continue
        bases = {name: sk.FacetBasis(skmesh, sk.ElementTetP1(), facets=ids)
                 for name, ids in active.items()}
        matrix = sum(mass.assemble(basis) for basis in bases.values())
        traction = sk.solve(matrix[held][:, held], residual[component, held])
        for name, basis in bases.items():
            forces[name][component] = unit_load.assemble(basis)[held] @ traction
    return forces


def _solid(sk, skmesh, nodes, tets, temperature, young, poisson, alpha, supports):
    from skfem.helpers import ddot, sym_grad, trace

    basis = sk.Basis(skmesh, sk.ElementVector(sk.ElementTetP1()))
    lam = young * poisson / ((1 + poisson) * (1 - 2 * poisson))
    mu = young / (2 * (1 + poisson))
    rise = temperature[tets].mean(axis=1) - T_REF                  # the tetrahedron mean of the nodal T
    pressure = (3 * lam + 2 * mu) * alpha * rise

    @sk.BilinearForm
    def elastic(u, v, w):
        eu, ev = sym_grad(u), sym_grad(v)
        return w["lam"] * trace(eu) * trace(ev) + 2 * w["mu"] * ddot(eu, ev)

    @sk.LinearForm
    def thermal(v, w):
        return w["p"] * trace(sym_grad(v))

    stiffness = elastic.assemble(basis, lam=_per_element(basis, lam), mu=_per_element(basis, mu))
    rhs = thermal.assemble(basis, p=_per_element(basis, pressure))
    held_pairs = set()
    faces = {}
    for name, kind in supports.items():
        ids, k, target = _face_nodes(nodes, name)
        axes = (0, 1, 2) if kind == "fixed" else (k,)
        facets = np.flatnonzero(np.all(skmesh.p[k, skmesh.facets] == target, axis=0))
        faces[name] = facets, axes
        held_pairs.update((node, c) for node in ids for c in axes)
    held = np.array(sorted(int(basis.nodal_dofs[c, n]) for n, c in held_pairs))
    u = sk.solve(*sk.condense(stiffness, rhs, D=held))
    residual = stiffness @ u - rhs
    reactions = _support_reactions(sk, skmesh, faces, residual[basis.nodal_dofs])
    displacement = np.stack([u[basis.nodal_dofs[c]] for c in range(3)], axis=1)
    grad = np.moveaxis(basis.interpolate(u).grad[:, :, :, 0], 2, 0)   # (T, 3, 3), du_i/dx_j
    strain = 0.5 * (grad + np.swapaxes(grad, 1, 2))
    eye = np.eye(3)
    stress = (lam[:, None, None] * np.trace(strain, axis1=1, axis2=2)[:, None, None] * eye
              + 2 * mu[:, None, None] * strain - pressure[:, None, None] * eye)
    nodal = {pair: float(residual[basis.nodal_dofs[pair[1], pair[0]]]) for pair in sorted(held_pairs)}
    return displacement, stress, reactions, nodal


# ----------------------------------------------------------------------------- the comparison

def _card1_classes(nodes, tets, mesh=None):
    """(k, E, nu, alpha, Q) per tetrahedron from its centroid and the card's layers and via box."""
    x, y, z = (nodes[tets].mean(axis=1) / UM).T
    oxide = (z > 2) & (z < 3)
    via = oxide & (x > 4) & (x < 6) & (y > 4) & (y < 6)
    material = np.where(via, "copper", np.where(oxide, "silicon_dioxide", "silicon"))
    k, e, nu, a = (np.array([TS.CARD_MATERIALS[m][i] for m in material]) for i in range(4))
    return k, e, nu, a, np.where(via, 1e15, 0.0)


def _bar_classes(nodes, tets, mesh=None):
    n = len(tets)
    return (np.full(n, TS.K3), np.full(n, TS.E3), np.zeros(n), np.full(n, TS.ALPHA3), np.full(n, TS.Q))


def _xs(case, doc, classes, *, support_gate=GATE, nodal_gate=None):
    sk = _skfem()
    clock = Stopwatch()
    with clock("openphysics"):
        ours = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    nodes, tets = np.asarray(ours.mesh.nodes), np.asarray(ours.mesh.tets)
    physics = next(iter(doc["physics"].values()))
    kappa, young, poisson, alpha, source = classes(nodes, tets, ours.mesh)
    with clock("reference"):
        skmesh = sk.MeshTet(np.ascontiguousarray(nodes.T), np.ascontiguousarray(tets.T), sort_t=False)
        temperature, rates, convective, generated, flux_in = _heat(sk, skmesh, nodes, kappa, source, physics)
        displacement, stress, reactions, nodal = _solid(sk, skmesh, nodes, tets, temperature, young, poisson, alpha,
                                                 physics["supports"])
    heat_scale = generated + abs(flux_in)                          # = generated in XS1-XS3 (no flux)
    summary = ours.summary()
    ours_reactions = {k: np.asarray(v["values"]) for k, v in summary["reaction_force_by_support"].items()}
    assert set(ours_reactions) == set(reactions)
    rmax = max(float(np.abs(r).max()) for r in reactions.values())
    rel = lambda a, b: float(np.max(np.abs(np.asarray(a) - b)) / np.max(np.abs(b)))  # noqa: E731
    observables = [
        observable("nodal displacement", "m", "max abs diff / max abs", rel(ours.displacement, displacement), GATE),
        observable("stress per tetrahedron (9 entries)", "Pa", "max abs diff / max abs", rel(ours.stress, stress), GATE)]
    for name, r in reactions.items():
        observables.append(observable(f"reaction force of support {name}", "N", "max component abs diff / max |R|",
                                      float(np.max(np.abs(ours_reactions[name] - r))) / rmax, support_gate))
    # XS3-n (re-registered 2026-11-29 after XS3's (c) failed): the nodal reactions at every held
    # (node, component), and in each tool every support's sum against its largest nodal reaction.
    pairs = sorted(nodal)
    ours_nodal = np.asarray(ours.solid.reaction_force)[[n for n, _ in pairs], [c for _, c in pairs]]
    ref_nodal = np.array([nodal[pair] for pair in pairs])
    observables.append(observable("nodal reaction at every held component", "N",
                                  "max abs diff / max held |R_ref|", rel(ours_nodal, ref_nodal), nodal_gate))
    if nodal_gate is not None:
        for tool, by_support, scale in (("openphysics", ours_reactions, np.abs(ours_nodal).max()),
                                        ("scikit-fem", reactions, np.abs(ref_nodal).max())):
            for name, r in by_support.items():
                observables.append(observable(f"summed reaction of support {name}, {tool} (zero by statics)", "N",
                                              "max |component| / that tool's max nodal |R|",
                                              float(np.abs(r).max() / scale), 1e-12))
    observables.append(observable("nodal temperature", "K", "max abs diff / max abs",
                                  rel(ours.temperature, temperature), GATE))
    ours_rates = summary["reaction_heat_rate_by_boundary"]
    for name, rate in rates.items():
        mine = ours_rates[name]["value"] if isinstance(ours_rates[name], dict) else ours_rates[name]
        observables.append(observable(f"reaction heat rate on {name}", "W", "abs diff / (generated + |q A|)",
                                      abs(mine - rate) / heat_scale, GATE))
    if physics.get("convection"):
        theirs = summary["outward_convective_heat_rate"]
        theirs = theirs["value"] if isinstance(theirs, dict) else theirs
        observables.append(observable("outward convective heat rate", "W", "abs diff / (generated + |q A|)",
                                      abs(theirs - convective) / heat_scale, GATE))
    if physics.get("inward_heat_flux"):
        theirs = summary["outward_prescribed_heat_rate"]
        theirs = theirs["value"] if isinstance(theirs, dict) else theirs
        observables.append(observable("outward prescribed (flux) heat rate", "W", "abs diff / |q A|",
                                      abs(theirs + flux_in) / abs(flux_in), GATE))
    observables.append(observable("total reaction, openphysics", "N", "max |sum R| / max |R|",
                                  float(np.abs(sum(ours_reactions.values())).max()) / rmax))
    observables.append(observable("total reaction, scikit-fem", "N", "max |sum R| / max |R|",
                                  float(np.abs(sum(reactions.values())).max()) / rmax))
    if case.startswith("thermoelastic3d-powered-bar"):
        observables.append(observable("stress per tetrahedron, relative to max |sigma_zz|", "Pa",
                                      "max abs diff / max |sigma_zz|",
                                      float(np.max(np.abs(ours.stress - stress)) / np.max(np.abs(stress[:, 2, 2])))))
    for o in observables:
        print(f"{case}: {o['name']}: {o['value']:.3e}")
    emit(make_record(
        case=case, physics="steady heat then thermal stress, mechanics.thermoelastic3d",
        api="simcase.run (mechanics.thermoelastic3d)",
        discretization=f"P1 tetrahedra (heat and solid), {ours.route} route",
        tool="scikit-fem",
        tool_discretization="ElementTetP1 heat and ElementVector(ElementTetP1) elasticity on the same mesh",
        matched=["mesh", "element (P1)", "per-tetrahedron k, Q, E, nu and alpha", "tetrahedron-mean thermal strain",
                 "Dirichlet nodes and values", "held components", "reaction sign and support attribution"],
        not_matched=["coefficients classified independently of simcase's region mapping",
                     "supports and faces found by coordinate", "the reference solid uses its own temperature",
                     "linear solver"],
        observables=observables, analytical_acceptance="tests/simcase/test_mechanics_thermoelastic3d.py (TS2, TS3)",
        stopwatch=clock))


def test_xs_cases_are_the_registered_ones():
    doc = TS.card1()
    stack, via = doc["geometry"]["components"]["stack3d"]["features"]
    assert [(layer["thickness"], layer["material"]) for layer in stack["layers"]] == [
        (2, "silicon"), (1, "silicon_dioxide"), (1, "silicon")]
    assert {k: via[k] for k in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax", "material")} == {
        "xmin": 4, "xmax": 6, "ymin": 4, "ymax": 6, "zmin": 2, "zmax": 3, "material": "copper"}
    assert doc["mesh"]["element_size"] == "40 um"
    bar = TS._bar("25 mm")["physics"]["s"]
    assert bar["heat_source_density"] == "1000 W/m^3" and set(bar["supports"].values()) == {"roller"}


def test_xs1_card1_fixed_and_rollers_against_skfem():
    _xs("thermoelastic3d-card1-fixed-rollers", TS.card1(), _card1_classes)


def test_xs2_powered_bar_rollers_against_skfem():
    _xs("thermoelastic3d-powered-bar-25mm", TS._bar("25 mm"), _bar_classes)


def test_xs3_card1_three_rollers_against_skfem():
    # The registered per-support gate (c) FAILED here (x0 1.198e+00, y0 6.484e-01, z0 3.194e-01,
    # 2026-11-29): with one roller per axis and a self-equilibrated thermal load every support's net
    # reaction is zero by statics, so its normaliser max |R_ref| (about 4e-20 N) is round-off. By an
    # after-result decision (c) is reported only for XS3, and XS3-n gates the nodal
    # reactions (1e-9) and each tool's support sums against its largest nodal reaction (1e-12).
    _xs("thermoelastic3d-card1-3-2-1-rollers", TS.card1({"x0": "roller", "y0": "roller", "z0": "roller"}),
        _card1_classes, support_gate=None, nodal_gate=GATE)


# ----------------------------------------------------------------------------- XS4

XS4_MATERIALS = {"slab": (1.0, 70e9, 0.3, 10e-6), "copper": (100.0, 120e9, 0.34, 17e-6)}


def xs4():
    """Card 2's geometry (model3d-via-slab-3d.json) on the builder route at 0.1 m, z0 at 300 K,
    100 W/m^2 into z1, stress free at 300 K, z0 fixed and z1 roller."""
    doc = J.card2()
    doc["name"] = "Copper via through a slab, thermal stress"
    doc["materials"] = TS._materials(XS4_MATERIALS)
    doc["physics"] = {"stress": {"type": TS.KIND, "stress_free_temperature": "300 K",
                                 "prescribed_temperature": {"z0": "300 K"},
                                 "inward_heat_flux": {"z1": "100 W/m^2"},
                                 "supports": {"z0": "fixed", "z1": "roller"}}}
    return doc


def _card2_classes(nodes, tets, mesh):
    comp = J.card2()["geometry"]["components"]["c"]
    feature = {f["name"]: f["material"] for f in comp["features"]}
    names = [feature.get(name, comp["background"]["material"]) for name in mesh.region_names]
    material = [names[r] for r in np.asarray(mesh.regions)]
    k, e, nu, a = (np.array([XS4_MATERIALS[m][i] for m in material]) for i in range(4))
    return k, e, nu, a, np.zeros(len(tets))


def test_xs4_card2_builder_route_with_an_inward_flux_against_skfem():
    # Pre-registered 2026-11-29 after XS1-XS3, before measuring. Signs: as XS (reaction force = the
    # force the support exerts on the body; reaction heat rate into the body); the summary's
    # outward_prescribed_heat_rate is outward positive, -q A for an inward flux.
    doc = xs4()
    assert doc["mesh"]["element_size"] == "0.1 m"
    _xs("thermoelastic3d-card2-builder-inward-flux", doc, _card2_classes)


@pytest.mark.parametrize(("boxes", "modes", "motions"), [(TS.EDGE, 1, "rotation about z"),
                                                         (TS.CORNER, 3, "rotation about x, y and z")], ids=["edge", "point"])
def test_xs5_contact_free_modes_against_skfem(boxes, modes, motions):
    sk = _skfem()
    from skfem.models.elasticity import lame_parameters, linear_elasticity

    data = TS._boxes(boxes, {"x0": "fixed"})
    mesh = build_thermal3d_mesh(copy.deepcopy(data)).mesh
    clock = Stopwatch()
    with clock("openphysics"):
        with pytest.raises(DocumentError) as caught:
            run(Document.from_dict(data), verbose=False)
    assert (caught.value.code, caught.value.path) == ("E-CONTRACT", "physics.s.supports")
    assert str(caught.value).endswith(TS.touch(modes, motions))
    with clock("reference"):
        skmesh = sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy(), sort_t=False)
        basis = sk.Basis(skmesh, sk.ElementVector(sk.ElementTetP1()))
        stiffness = linear_elasticity(*lame_parameters(TS.E2, TS.NU2)).assemble(basis)
        x0, _, _ = _face_nodes(mesh.nodes, "x0")
        free = basis.complement_dofs(basis.nodal_dofs[:, x0].ravel())
        eig = np.linalg.eigvalsh(stiffness[free][:, free].toarray())
        tolerance = len(free) * np.finfo(float).eps * np.abs(eig).max()
        assert eig.min() >= -tolerance
        nullity = np.count_nonzero(np.abs(eig) <= tolerance)
    emit(make_record(
        case=f"thermoelastic3d-contact-{modes}-free-modes", physics="linear elasticity: rigid motions",
        api="simcase.run (mechanics.thermoelastic3d)", discretization="P1 tetrahedra, x0 fixed",
        tool="scikit-fem", tool_discretization="ElementVector(ElementTetP1), symmetric free stiffness spectrum",
        matched=["tetrahedra", "material", "fixed x0 face"], not_matched=["test for rigid motion"],
        observables=[observable("free modes", "1", "absolute count difference", abs(nullity - modes), 0)],
        analytical_acceptance="one rigid rotation about an edge; three rigid rotations about a point",
        stopwatch=clock))
