# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent scikit-fem cross-checks for joule.steady3d (XJ) and thermal.transient3d (XT).

Same discretization (pre-registered with the coordinator, 2026-11-29, before measuring): scikit-fem
assembles its own P1 stiffness, consistent mass, loads and facet terms on our mesh and solves with
its own solver. Coefficients come from the document by an independent classification (card 1: the
tetrahedron's centroid against the card's boxes and layers; card 2: the mesh region's feature in the
document; the stack: the centroid's z). Dirichlet nodes and convection facets come from coordinates.
The gate is the repo's same-discretization gate, 1e-9 relative (docs/reference-comparisons.md).

Engine facts the comparison relies on, read from the code:
- joule.steady3d solves P1 DC conduction, then steady heat with ``heat_source_density`` =
  ``joule_power_density``, one value per tetrahedron. For P1, sigma |grad V|^2 is constant per
  tetrahedron, so any quadrature of order >= 1 integrates it against P1 exactly.
- thermal.transient3d (galerkin.transient_heat3d) is backward Euler with the CONSISTENT P1 capacity
  matrix (``assemble_mass_3d``), not a lumped one: (M/dt + K) T_{n+1} = M/dt T_n + f_n. The source
  window is evaluated once per interval at its midpoint, so it is on exactly for the intervals inside
  [t_on, t_off]. scikit-fem's ``mass`` form is the consistent mass too.

Cases:
- XJ1: card 2 at 0.1 m (builder route) with CARD2_PHYSICS (1 V on z0, 0 V on z1, 300 K on z0,
  convection h = 20 W/(m^2 K) at 300 K on z1), sigma 100 (via) and 1 S/m (slab).
- XJ2: the three-layer extrude stack of test_joule_steady3d at h = 0.8 mm (1 V on z0, 0 V on z1,
  300 K on z0, other faces insulated).
  Gated: nodal V; per-tetrahedron joule_power_density; nodal T; each terminal's inward current
  (relative to max |I|); the z0 reaction heat rate and the convective outward rate (relative to the
  generated Joule power).
- XT1: card 1 at 40 um with CARD_CAPACITY, 300 K on z0, 1e12 W/m^3 in Si (top) over [1e-4, 5e-4] s,
  times (0, 1e-4, 2e-4, 5e-4, 1e-3) (TH1's card1-meshloom case).
- XT2: TH2's insulated pulse on card 1: 4 c W/m^3 per region over [0.25, 1] s, times
  (0, 0.25, 0.75, 1, 1.5, 2), every face insulated.
  Gated: the whole temperature history (relative to max |T|); stored_heat at each time; per
  interval the generated rate and (XT1) the z0 reaction rate, relative to max |generated|.
  Reported only: the history difference relative to the largest rise max |T - 300 K|.
- XT3 and XT4 (pre-registered 2026-11-29 after XT1 and XT2, before measuring): thermal.transient3d
  with inward_heat_flux and convection. XT3: card 1 at 40 um (meshloom route), 300 K on z0,
  inward_heat_flux 1e6 W/m^2 on z1, convection h = 1e4 W/(m^2 K) to 300 K on x1, and XT1's pulse
  and times. XT4: the E1 stack (extrude route) at 0.8 mm with no fixed face, convection h = 50
  W/(m^2 K) to 300 K on z1 (the only anchor), inward_heat_flux 1e3 W/m^2 on z0, and E1's core
  source, window and times. The reference adds the facet mass h M_f to the matrix and
  h T_a int v + q int v (on the facets found by coordinate) to the right-hand side.
  Gated: the temperature history; stored heat; per interval the generated, outward prescribed
  (flux) and outward convective rates and (XT3) the z0 reaction rate, each relative to the largest
  |generated + flux in| over the intervals. Reported only: the history difference relative to the
  largest rise.
  Sign conventions, from galerkin's TransientHeat3DResult and _thermal3d (read before the first
  run): generation and reaction are positive into the body; ``outward_prescribed_heat_rate`` is
  outward positive, -q int v on a flux face, so an inward flux gives a negative rate;
  ``outward_convective_heat_rate`` is h int (T - T_a) v at the interval-end temperature, outward
  positive. The reference uses the same signs.
"""
import numpy as np
import pytest

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402
import test_joule_steady3d as J  # noqa: E402
import test_thermal_transient3d as TT  # noqa: E402

GATE = 1e-9
EPS = 2.220446e-16
UM = 1e-6


def _skfem():
    sk = require_tool("scikit-fem")
    from skfem.models.poisson import laplace, mass, unit_load
    return sk, laplace, mass, unit_load


def _assemble(sk, form, basis, coefficient):
    """sum over the distinct values c of c * form on the tetrahedra holding c."""
    out = None
    for value in np.unique(coefficient):
        part = value * form.assemble(basis.with_elements(np.flatnonzero(coefficient == value)))
        out = part if out is None else out + part
    return out


def _load(sk, basis, density):
    """int q v over the mesh with q constant per tetrahedron (exact for P1)."""
    @sk.LinearForm
    def form(v, w):
        return w["q"] * v
    q = np.repeat(np.asarray(density, dtype=float)[:, None], basis.X.shape[-1], axis=1)
    return form.assemble(basis, q=q)


def _solve_dirichlet(sk, matrix, rhs, fixed):
    dofs = np.array(sorted(fixed))
    x = np.zeros(matrix.shape[0])
    x[dofs] = [fixed[d] for d in dofs]
    return sk.solve(*sk.condense(matrix, rhs, x=x, D=dofs))


def _mesh(sk, mesh):
    nodes, tets = np.asarray(mesh.nodes), np.asarray(mesh.tets)
    return nodes, tets, sk.MeshTet(np.ascontiguousarray(nodes.T), np.ascontiguousarray(tets.T), sort_t=False)


def _centroids(nodes, tets):
    return nodes[tets].mean(axis=1)


# ----------------------------------------------------------------------------- XJ, joule.steady3d

def _card2_coefficients(doc, mesh):
    comp = doc["geometry"]["components"]["c"]
    feature = {f["name"]: f["material"] for f in comp["features"]}
    material = [feature.get(name, comp["background"]["material"]) for name in mesh.region_names]
    value = lambda key: np.array([float(doc["materials"][m][key].split()[0]) for m in material])  # noqa: E731
    regions = np.asarray(mesh.regions)
    return value("electrical_conductivity")[regions], value("thermal_conductivity")[regions]


def _stack_coefficients(doc, nodes, tets):
    z = _centroids(nodes, tets)[:, 2] * 1e3                     # mm
    bounds, names = np.cumsum([0.0] + J.THICKNESS_MM), list(J.SIGMA)   # layer i uses material names[i]
    layer = np.searchsorted(bounds, z) - 1
    material = [doc["materials"][names[i]] for i in layer]
    return (np.array([float(m["electrical_conductivity"].split()[0]) for m in material]),
            np.array([float(m["thermal_conductivity"].split()[0]) for m in material]))


def _xj(case, doc, coefficients, top, convection=None, inward_flux=None):
    sk, laplace, mass, unit_load = _skfem()
    clock = Stopwatch()
    with clock("openphysics"):
        ours = run(Document.from_dict(doc), verbose=False)
    nodes, tets, skmesh = _mesh(sk, ours.mesh)
    sigma, kappa = coefficients(nodes, tets, ours.mesh)
    bottom_nodes = np.flatnonzero(nodes[:, 2] == 0.0)
    top_nodes = np.flatnonzero(nodes[:, 2] == top)
    with clock("reference"):
        basis = sk.Basis(skmesh, sk.ElementTetP1())
        k_sigma = _assemble(sk, laplace, basis, sigma)
        fixed_v = {**dict.fromkeys(bottom_nodes.tolist(), 1.0), **dict.fromkeys(top_nodes.tolist(), 0.0)}
        potential = _solve_dirichlet(sk, k_sigma, np.zeros(len(nodes)), fixed_v)
        current = k_sigma @ potential                            # current into the body at the fixed nodes
        grad = basis.interpolate(potential).grad[:, :, 0]          # constant per tetrahedron for P1
        joule = sigma * np.einsum("ie,ie->e", grad, grad)
        k_heat = _assemble(sk, laplace, basis, kappa)
        rhs = _load(sk, basis, joule)
        convective_load = None
        if convection is not None:
            h, ambient = convection
            facets = np.flatnonzero(np.all(skmesh.p[2, skmesh.facets] == top, axis=0))
            fbasis = sk.FacetBasis(skmesh, sk.ElementTetP1(), facets=facets)
            k_heat = k_heat + h * mass.assemble(fbasis)
            convective_load = h * ambient * unit_load.assemble(fbasis)
            rhs = rhs + convective_load
        flux_load = None
        if inward_flux is not None:                              # q on the z1 facets, into the body
            facets = np.flatnonzero(np.all(skmesh.p[2, skmesh.facets] == top, axis=0))
            flux_load = inward_flux * unit_load.assemble(sk.FacetBasis(skmesh, sk.ElementTetP1(), facets=facets))
            rhs = rhs + flux_load
        temperature = _solve_dirichlet(sk, k_heat, rhs, dict.fromkeys(bottom_nodes.tolist(), 300.0))
        reaction = k_heat @ temperature - rhs
    balance = ours.balance()
    generated = float(np.sum(_load(sk, basis, joule)))
    terminal = balance["inward_current"]
    mine_current = {"z0": float(current[bottom_nodes].sum()), "z1": float(current[top_nodes].sum())}
    imax = max(abs(v) for v in mine_current.values())
    observables = [
        observable("nodal electric potential", "V", "max abs diff / max abs",
                   relative_difference(ours.electric_potential, potential), GATE),
        observable("joule power density per tetrahedron", "W/m^3", "max abs diff / max abs",
                   relative_difference(ours.joule_power_density, joule), GATE),
        observable("nodal temperature", "K", "max abs diff / max abs",
                   relative_difference(ours.temperature, temperature), GATE)]
    for key in ("z0", "z1"):
        observables.append(observable(f"inward current at {key}", "A", "abs diff / max |I|",
                                      abs(terminal[key] - mine_current[key]) / imax, GATE))
    observables.append(observable("reaction heat rate on z0", "W", "abs diff / generated power",
                                  abs(balance["reaction_heat_rate_by_boundary"]["z0"]
                                      - float(reaction[bottom_nodes].sum())) / generated, GATE))
    if convection is not None:
        mine_convective = float(convection[0] * (mass.assemble(fbasis) @ temperature).sum()
                                - convective_load.sum())
        observables.append(observable("outward convective heat rate on z1", "W", "abs diff / generated power",
                                      abs(balance["outward_convective_heat_rate"] - mine_convective) / generated,
                                      GATE))
    if inward_flux is not None:
        applied = float(flux_load.sum())                          # q A, into the body
        observables.append(observable("applied (inward flux) heat rate on z1", "W",
                                      "abs diff / (generated power + |q A|)",
                                      abs(balance["applied_heat_rate"] - applied) / (generated + abs(applied)), GATE))
        observables.append(observable("heat balance, openphysics", "W", "|imbalance| / (generated + |q A|)",
                                      abs(balance["heat_rate_imbalance"]) / (generated + abs(applied))))
        observables.append(observable("heat balance, scikit-fem", "W", "|imbalance| / (generated + |q A|)",
                                      abs(-float(reaction[bottom_nodes].sum()) - generated - applied)
                                      / (generated + abs(applied))))
    for o in observables:
        print(f"{case}: {o['name']}: {o['value']:.3e}")
    emit(make_record(
        case=case, physics="steady Joule heating, joule.steady3d", api="simcase.run (joule.steady3d)",
        discretization=f"P1 tetrahedra, {ours.route} route; electric then heat",
        tool="scikit-fem", tool_discretization="ElementTetP1 on the same mesh; per-tetrahedron sigma|grad V|^2 source",
        matched=["mesh", "element (P1)", "per-tetrahedron sigma, k and Joule source", "Dirichlet nodes and values",
                 "convection facets"],
        not_matched=["coefficients classified independently of simcase's region mapping",
                     "Dirichlet nodes and facets found by coordinate", "linear solver"],
        observables=observables, analytical_acceptance="tests/simcase/test_joule_steady3d.py", stopwatch=clock))


def test_xj1_card2_joule_against_skfem():
    doc = J.card2()
    assert doc["mesh"]["element_size"] == "0.1 m"

    def coefficients(nodes, tets, mesh):
        return _card2_coefficients(doc, mesh)
    conv = doc["physics"]["joule"]["convection"]["z1"]
    _xj("joule-steady3d-card2-0.1m", doc, coefficients, top=1.0,
        convection=(float(conv["heat_transfer_coefficient"].split()[0]),
                    float(conv["ambient_temperature"].split()[0])))


def test_xj3_three_layer_stack_with_an_inward_flux_against_skfem():
    # Pre-registered 2026-11-29 after XJ1/XJ2, before measuring. Signs, from joule3d.balance():
    # applied_heat_rate = -sum(outward_prescribed_heat_rate), positive into the body; the reaction
    # is positive into the body; the reference's flux load q int v is into the body.
    physics = {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
               "prescribed_temperature": {"z0": "300 K"}, "inward_heat_flux": {"z1": "500 W/m^2"}}
    doc = J.layered(0.8, physics=physics)

    def coefficients(nodes, tets, mesh):
        return _stack_coefficients(doc, nodes, tets)
    _xj("joule-steady3d-stack-0.8mm-inward-flux", doc, coefficients, top=2.5e-3, inward_flux=500.0)


def test_xj2_three_layer_stack_joule_against_skfem():
    doc = J.layered(0.8)

    def coefficients(nodes, tets, mesh):
        return _stack_coefficients(doc, nodes, tets)
    _xj("joule-steady3d-stack-0.8mm", doc, coefficients, top=2.5e-3)


# ----------------------------------------------------------------------------- XT, thermal.transient3d

K_CARD1 = {"Si": 130.0, "SiO2": 1.4, "Si (top)": 130.0, "Cu": 400.0}


def _card1_regions(nodes, tets):
    """'Si', 'SiO2', 'Si (top)' or 'Cu' per tetrahedron, from its centroid and the card's geometry."""
    x, y, z = (_centroids(nodes, tets) / UM).T
    out = np.where(z < 500, "Si", np.where(z < 510, "SiO2", "Si (top)")).astype(object)
    via = (np.abs(x - 100) < 10) & (np.abs(y - 100) < 10) & (z > 500) & (z < 510)
    out[via] = "Cu"
    return out


def _capacity(name):
    return float(TT.CARD_CAPACITY[name].split()[0])


def _reaction_observables(case, ours, ref, sums, scale, scale_name):
    """The z0 reaction heat rate per interval, re-registered 2026-11-29 (coordinator's after-result
    decision after XJT1, so the three transient reaction gates read alike): |R_ours - R_ref| <=
    max(1e-9 scale, 10 eps S) per interval, S the sum over the fixed nodes' rows of the absolute
    values of the terms of (M/dt + K + H) T - b from the reference's own matrices; ``scale`` is the
    case's registered normaliser. Was: max |R_ours - R_ref| / scale <= 1e-9, now reported."""
    diff = np.abs(np.asarray(ours) - np.asarray(ref))
    allowed = np.maximum(GATE * scale, 10 * EPS * np.asarray(sums))
    for i, (d, s_i) in enumerate(zip(diff, sums)):
        print(f"{case}: interval {i}: S {s_i:.4e} W, floor eps S {EPS * s_i:.3e} W, |R_ours - R_ref| {d:.3e} W")
    return [observable(f"z0 reaction heat rate per interval, against max(1e-9 {scale_name}, 10 eps S)", "W",
                       f"max over intervals of |diff| / max(1e-9 {scale_name}, 10 eps S)",
                       float(np.max(diff / allowed)), 1.0),
            observable("z0 reaction heat rate per interval (the registered ratio, now reported)", "W",
                       f"max abs diff / {scale_name}", float(diff.max()) / scale)]


def _xt(case, doc, source_of, window, fixed_bottom):
    sk, laplace, mass, _unit_load = _skfem()
    clock = Stopwatch()
    with clock("openphysics"):
        ours = run(Document.from_dict(doc), verbose=False)
    nodes, tets, skmesh = _mesh(sk, ours.mesh)
    materials = _card1_regions(nodes, tets)
    kappa = np.array([K_CARD1[m] for m in materials])
    capacity = np.array([_capacity(m) for m in materials])
    q = np.array([source_of(m) for m in materials])
    times = np.asarray(doc["study"]["time"]["values"], dtype=float)
    bottom = np.flatnonzero(nodes[:, 2] == 0.0)
    with clock("reference"):
        basis = sk.Basis(skmesh, sk.ElementTetP1())
        k = _assemble(sk, laplace, basis, kappa)
        m = _assemble(sk, mass, basis, capacity)
        f_on = _load(sk, basis, q)
        history = [np.full(len(nodes), 300.0)]
        generated, reactions, sums = [], [], []
        for t0, t1 in zip(times[:-1], times[1:]):
            dt = t1 - t0
            f = f_on if (window[0] <= t0 and t1 <= window[1]) else np.zeros(len(nodes))
            a = m / dt + k
            b = m @ history[-1] / dt + f
            if fixed_bottom:
                new = _solve_dirichlet(sk, a, b, dict.fromkeys(bottom.tolist(), 300.0))
            else:
                new = sk.solve(a, b)
            residual = m @ (new - history[-1]) / dt + k @ new - f   # heat the constraint must supply
            history.append(new)
            generated.append(float(f.sum()))
            reactions.append(float(residual[bottom].sum()) if fixed_bottom else 0.0)   # into the body
            sums.append(float((abs(a) @ np.abs(new))[bottom].sum() + np.abs(b)[bottom].sum()))
        history = np.array(history)
        stored = np.array([float((m @ h).sum()) for h in history])
    ours_t = np.asarray(ours.temperature)
    arrays = ours.arrays()
    gmax = max(abs(g) for g in generated)
    observables = [
        observable("temperature history", "K", "max abs diff / max abs", relative_difference(ours_t, history), GATE),
        observable("stored heat at each time", "J", "max abs diff / max abs",
                   relative_difference(np.asarray(ours.stored_heat), stored), GATE),
        observable("generated heat rate per interval", "W", "max abs diff / max generated",
                   float(np.max(np.abs(arrays["generated_heat_rate"].sum(axis=1) - generated))) / gmax, GATE)]
    if fixed_bottom:
        observables += _reaction_observables(case, arrays["reaction_heat_rate"].sum(axis=1), reactions, sums, gmax,
                                             "max generated")
    rise = float(np.max(np.abs(history - 300.0)))
    reported = float(np.max(np.abs(ours_t - history))) / rise
    observables.append(observable("temperature history, relative to the largest rise", "K",
                                  "max abs diff / max |T - 300 K|", reported))
    for o in observables:
        print(f"{case}: {o['name']}: {o['value']:.3e}")
    emit(make_record(
        case=case, physics="transient heat conduction, thermal.transient3d", api="simcase.run (thermal.transient3d)",
        discretization=f"P1 tetrahedra, consistent capacity, backward Euler, {ours.route} route",
        tool="scikit-fem", tool_discretization="ElementTetP1 consistent mass and stiffness, backward Euler in the test",
        matched=["mesh", "element (P1)", "consistent capacity matrix", "backward Euler on the same times",
                 "per-tetrahedron k, c and Q", "source window per interval", "Dirichlet nodes and values"],
        not_matched=["coefficients classified independently of simcase's region mapping",
                     "Dirichlet nodes found by coordinate", "linear solver"],
        observables=observables, analytical_acceptance="tests/simcase/test_thermal_transient3d.py (TH2, TH3)",
        stopwatch=clock))


def test_xt1_card1_pulse_with_a_fixed_face_against_skfem():
    physics = {"type": "thermal.transient3d", "initial_temperature": "300 K",
               "prescribed_temperature": {"z0": "300 K"}, "heat_source_density": {"Si (top)": "1e12 W/m^3"},
               "heat_source_window": ["0.0001 s", "0.0005 s"]}
    doc = TT.card(physics=physics)
    assert doc["mesh"]["element_size"] == "40 um"
    _xt("thermal-transient3d-card1-fixed", doc, lambda m: 1e12 if m == "Si (top)" else 0.0, (1e-4, 5e-4), True)


def test_xt2_card1_insulated_pulse_against_skfem():
    physics = {"type": "thermal.transient3d", "initial_temperature": "300 K",
               "heat_source_density": {r: f"{4 * c!r} W/m^3" for r, c in
                                       {"Si": 1.66e6, "SiO2": 1.75e6, "Si (top)": 1.66e6, "via": 3.45e6}.items()},
               "heat_source_window": ["0.25 s", "1 s"]}
    doc = TT.card(physics=physics, times=[0, 0.25, 0.75, 1, 1.5, 2])
    _xt("thermal-transient3d-card1-insulated", doc, lambda m: 4 * _capacity(m), (0.25, 1.0), False)


# ----------------------------------------------------------------------------- XT3, XT4

FACE_AXIS = {"x0": (0, 0), "x1": (0, 1), "y0": (1, 0), "y1": (1, 1), "z0": (2, 0), "z1": (2, 1)}


def _e1_classes(nodes, tets, mesh=None):
    """(k, c, q) per tetrahedron of the E1 stack from its centroid z: lower 0-1, core 1-1.5, upper 1.5-2.5 mm."""
    z = _centroids(nodes, tets)[:, 2] * 1e3
    material = np.where(z < 1.0, "lower", np.where(z < 1.5, "core", "upper"))
    return (np.array([TT.E1_K[m] for m in material]), np.array([TT.E1_C[m] for m in material]),
            np.where(material == "core", 2e5, 0.0))


def _card1_classes(nodes, tets, mesh=None):
    materials = _card1_regions(nodes, tets)
    return (np.array([K_CARD1[m] for m in materials]), np.array([_capacity(m) for m in materials]),
            np.where(materials == "Si (top)", 1e12, 0.0))


def _facet_basis(sk, skmesh, nodes, name):
    k, end = FACE_AXIS[name]
    target = nodes[:, k].max() if end else nodes[:, k].min()
    facets = np.flatnonzero(np.all(skmesh.p[k, skmesh.facets] == target, axis=0))
    return sk.FacetBasis(skmesh, sk.ElementTetP1(), facets=facets), np.flatnonzero(nodes[:, k] == target)


def _xt_natural(case, doc, classes, window, fixed, fluxes, convection):
    sk, laplace, mass, unit_load = _skfem()
    clock = Stopwatch()
    with clock("openphysics"):
        ours = run(Document.from_dict(doc), verbose=False)
    nodes, tets, skmesh = _mesh(sk, ours.mesh)
    kappa, capacity, q = classes(nodes, tets, ours.mesh)
    times = np.asarray(doc["study"]["time"]["values"], dtype=float)
    with clock("reference"):
        basis = sk.Basis(skmesh, sk.ElementTetP1())
        k = _assemble(sk, laplace, basis, kappa)
        m = _assemble(sk, mass, basis, capacity)
        f_on = _load(sk, basis, q)
        flux_load = np.zeros(len(nodes))
        for name, value in fluxes.items():
            fb, _ids = _facet_basis(sk, skmesh, nodes, name)
            flux_load = flux_load + value * unit_load.assemble(fb)
        robin = None
        ambient = np.zeros(len(nodes))
        for name, (h, t_a) in convection.items():
            fb, _ids = _facet_basis(sk, skmesh, nodes, name)
            part = h * mass.assemble(fb)
            robin = part if robin is None else robin + part
            ambient = ambient + h * t_a * unit_load.assemble(fb)
        fixed_nodes = np.array([], dtype=int)
        for name in fixed:
            _fb, ids = _facet_basis(sk, skmesh, nodes, name)
            fixed_nodes = np.union1d(fixed_nodes, ids)
        history = [np.full(len(nodes), 300.0)]
        generated, prescribed, convective, reactions, inflow, sums = [], [], [], [], [], []
        for t0, t1 in zip(times[:-1], times[1:]):
            dt = t1 - t0
            f = f_on if (window[0] <= t0 and t1 <= window[1]) else np.zeros(len(nodes))
            a = m / dt + k + robin
            b = m @ history[-1] / dt + f + flux_load + ambient
            if len(fixed_nodes):
                new = _solve_dirichlet(sk, a, b, dict.fromkeys(fixed_nodes.tolist(), 300.0))
            else:
                new = sk.solve(a, b)
            residual = a @ new - b                                  # into the body at the fixed nodes
            history.append(new)
            generated.append(float(f.sum()))
            prescribed.append(-float(flux_load.sum()))              # outward positive
            convective.append(float((robin @ new).sum() - ambient.sum()))
            reactions.append(float(residual[fixed_nodes].sum()))
            sums.append(float((abs(a) @ np.abs(new))[fixed_nodes].sum() + np.abs(b)[fixed_nodes].sum()))
            inflow.append(abs(float(f.sum()) + float(flux_load.sum())))
        history = np.array(history)
        stored = np.array([float((m @ h).sum()) for h in history])
    arrays = ours.arrays()
    scale = max(inflow)
    per_interval = lambda key, ref: float(np.max(np.abs(arrays[key].sum(axis=1) - np.asarray(ref)))) / scale  # noqa: E731
    observables = [
        observable("temperature history", "K", "max abs diff / max abs",
                   relative_difference(np.asarray(ours.temperature), history), GATE),
        observable("stored heat at each time", "J", "max abs diff / max abs",
                   relative_difference(np.asarray(ours.stored_heat), stored), GATE),
        observable("generated heat rate per interval", "W", "max abs diff / max |generated + flux in|",
                   per_interval("generated_heat_rate", generated), GATE),
        observable("outward prescribed (flux) heat rate per interval", "W", "max abs diff / max |generated + flux in|",
                   per_interval("outward_prescribed_heat_rate", prescribed), GATE),
        observable("outward convective heat rate per interval", "W", "max abs diff / max |generated + flux in|",
                   per_interval("outward_convective_heat_rate", convective), GATE)]
    if fixed:
        observables += _reaction_observables(case, arrays["reaction_heat_rate"].sum(axis=1), reactions, sums, scale,
                                             "max |generated + flux in|")
    observables.append(observable("temperature history, relative to the largest rise", "K",
                                  "max abs diff / max |T - 300 K|",
                                  float(np.max(np.abs(np.asarray(ours.temperature) - history)))
                                  / float(np.max(np.abs(history - 300.0)))))
    for o in observables:
        print(f"{case}: {o['name']}: {o['value']:.3e}")
    emit(make_record(
        case=case, physics="transient heat conduction with flux and convection, thermal.transient3d",
        api="simcase.run (thermal.transient3d)",
        discretization=f"P1 tetrahedra, consistent capacity, backward Euler, {ours.route} route",
        tool="scikit-fem",
        tool_discretization="ElementTetP1 consistent mass, stiffness and facet mass, backward Euler in the test",
        matched=["mesh", "element (P1)", "consistent capacity matrix", "backward Euler on the same times",
                 "per-tetrahedron k, c and Q", "source window per interval", "flux and convection facets",
                 "Dirichlet nodes and values"],
        not_matched=["coefficients classified independently of simcase's region mapping",
                     "faces and Dirichlet nodes found by coordinate", "linear solver"],
        observables=observables, analytical_acceptance="tests/simcase/test_thermal_transient3d.py (TH2-TH5)",
        stopwatch=clock))


def test_xt3_card1_with_flux_and_convection_against_skfem():
    physics = {"type": "thermal.transient3d", "initial_temperature": "300 K",
               "prescribed_temperature": {"z0": "300 K"}, "heat_source_density": {"Si (top)": "1e12 W/m^3"},
               "heat_source_window": ["0.0001 s", "0.0005 s"], "inward_heat_flux": {"z1": "1e6 W/m^2"},
               "convection": {"x1": {"heat_transfer_coefficient": "1e4 W/(m^2 K)", "ambient_temperature": "300 K"}}}
    doc = TT.card(physics=physics)
    assert doc["mesh"]["element_size"] == "40 um"
    _xt_natural("thermal-transient3d-card1-flux-convection", doc, _card1_classes, (1e-4, 5e-4), ["z0"],
                {"z1": 1e6}, {"x1": (1e4, 300.0)})


def test_xt4_e1_stack_anchored_by_convection_only_against_skfem():
    physics = {"type": "thermal.transient3d", "initial_temperature": "300 K",
               "heat_source_density": {"core": "2e5 W/m^3"}, "heat_source_window": ["0.5 s", "2 s"],
               "inward_heat_flux": {"z0": "1e3 W/m^2"},
               "convection": {"z1": {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "300 K"}}}
    doc = TT.e1(physics=physics)
    assert doc["mesh"]["element_size"] == "0.8 mm" and doc["study"]["time"]["values"] == [0, 0.5, 1, 2, 4]
    _xt_natural("thermal-transient3d-e1-flux-convection-only", doc, _e1_classes, (0.5, 2.0), [],
                {"z0": 1e3}, {"z1": (50.0, 300.0)})


# ----------------------------------------------------------------------------- XT5

XT5_CAPACITY = {"copper": 3.45e6, "slab": 1.66e6}


def _card2_transient_classes(nodes, tets, mesh):
    """(k, c, q) per tetrahedron of card 2 from the mesh region's feature in the document."""
    comp = J.card2()["geometry"]["components"]["c"]
    feature = {f["name"]: f["material"] for f in comp["features"]}
    names = [feature.get(name, comp["background"]["material"]) for name in mesh.region_names]
    material = [names[r] for r in np.asarray(mesh.regions)]
    kappa = {"copper": 100.0, "slab": 1.0}
    return (np.array([kappa[m] for m in material]), np.array([XT5_CAPACITY[m] for m in material]),
            np.array([1e3 if m == "copper" else 0.0 for m in material]))


def xt5():
    doc = J.card2()
    doc["name"] = "Copper via through a slab (3D transient)"
    for m, c in XT5_CAPACITY.items():
        doc["materials"][m] = {"thermal_conductivity": doc["materials"][m]["thermal_conductivity"],
                               "volumetric_heat_capacity": f"{c} J/(m^3 K)"}
    doc["physics"] = {"heat": {"type": "thermal.transient3d", "initial_temperature": "300 K",
                               "prescribed_temperature": {"z0": "300 K"}, "heat_source_density": {"via": "1e3 W/m^3"},
                               "heat_source_window": ["0 s", "0.5 s"],
                               "convection": {"z1": {"heat_transfer_coefficient": "20 W/(m^2 K)",
                                                     "ambient_temperature": "300 K"}}}}
    doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 0.25, 0.5, 1, 2]}}
    return doc


def test_xt5_card2_builder_route_with_off_intervals_against_skfem():
    # Pre-registered 2026-11-29 after XT1-XT4, before measuring; the denominator of every gate is
    # nonzero here (max generated from the on intervals, S from the capacity terms), and the
    # off intervals' zero generation is compared against that global scale, not divided by itself.
    # Signs as XT3: generation and reaction into the body, convective rate outward.
    doc = xt5()
    assert doc["mesh"]["element_size"] == "0.1 m"
    assert {f["name"]: f["material"] for f in doc["geometry"]["components"]["c"]["features"]} == {"via": "copper"}
    _xt_natural("thermal-transient3d-card2-builder-window", doc, _card2_transient_classes, (0.0, 0.5), ["z0"],
                {}, {"z1": (20.0, 300.0)})
