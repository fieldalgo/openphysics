# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent scikit-fem cross-checks for ``joule.transient3d`` (XJT).

Same discretization (pre-registered with the coordinator, 2026-11-29, before measuring): scikit-fem
assembles, on our mesh, its own P1 electric operator (the sigma-weighted Laplacian) and heat operators
(consistent capacity, stiffness, convection facet mass and ambient load). The test runs backward Euler
and its own Picard iteration. Coefficients come from the document by an independent classification
(card 2: the mesh region's feature; the bar: one material). Terminal, Dirichlet and convection
nodes and facets are found by coordinate. The gate is the repo's same-discretization gate, 1e-9
relative (docs/reference-comparisons.md).

Engine facts the comparison relies on, read from docs/packages/simcase/joule_transient3d.md and
docs/packages/galerkin/transient_joule_heat3d.md before the first run:
- each interval is backward Euler on the interval-end temperature, with the consistent capacity
  matrix: (M/dt + K + H) T_{n+1} = M/dt T_n + f(J.E) + h T_a int v;
- an interval whose midpoint lies in ``electric_potential_window`` takes the prescribed potentials;
  every other interval holds every fixed-potential face at 0 V (no current, no Joule heat);
- sigma(T) = sigma_ref / (1 + alpha (Tbar - T_ref)), with Tbar the tetrahedron's mean nodal
  interval-end temperature; the Joule density is sigma |grad V|^2 per tetrahedron;
- the engine's Picard (relaxation 0.5 by default) stops on the undamped temperature change
  (``temperature_tolerance``) and the relative conductivity change (``relative_tolerance``,
  default 1e-10). Its stored electric field is the one used in the interval's heat solve.
- signs: inward current is positive into the model; generation and reaction are positive into the
  body; the convective rate is outward positive.
The test's own Picard is undamped and runs to |dT| <= 1e-12 K and a relative sigma change <= 1e-13.
The engine runs at the tolerances written in each document (temperature_tolerance 1e-10 K, relative
1e-10). Both converge to the same discrete fixed point, and their difference is bounded by those
tolerances.

Cases:
- XJT1: card 2 at 0.1 m (builder route), constant sigma 100 (via) and 1 S/m (slab), capacity copper
  3.45e6 and slab 1.66e6 J/(m^3 K), 1 V on z0 and 0 V on z1, 300 K on z0, convection
  h = 20 W/(m^2 K) to 300 K on z1, window [0, 0.5] s on the times (0, 0.25, 0.5, 1, 2) s, so the
  last two intervals are off. The problem is linear.
- XJT2: the documented insulated sigma(T) bar (the JSON of joule_transient3d.md: extrude route,
  2 V, linear_resistivity sigma_ref = 10 S/m, alpha = 0.25 1/K, window [0, 1] s, times (0, 0.25,
  0.5, 0.75, 1, 1.5, 2) s, temperature_tolerance 1e-10 K).
- XJT3 (a two-layer sigma(T) bar with convection) was registered only if #491's tests define it.
  They do not (they define a single-layer cooled bar and a two-layer constant-sigma rod), so it is
  not run.
Gated, 1e-9 relative: (a) the T history (relative to max |T|); (b) the potential per interval
(relative to max |V|); (c) the per-tetrahedron Joule density per interval (relative to its
maximum); (d) the inward current per terminal per interval (relative to max |I|); (e) stored heat
at each time; (f) per interval the generated, convective and reaction heat rates (relative to the
largest generated rate).
Reported only: the history difference relative to the largest rise; the iteration counts of both
tools; each tool's stored conductivity against the model at its own interval-end temperature.
"""
import copy

import numpy as np
import pytest

from crosscheck import Stopwatch, emit, make_record, observable, require_tool

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402
import test_joule_steady3d as J  # noqa: E402
import test_joule_transient3d as JT  # noqa: E402

GATE = 1e-9
EPS = 2.220446e-16
T_TOL, SIGMA_TOL, PICARD_LIMIT = 1e-12, 1e-13, 200
FACE_AXIS = {"x0": (0, 0), "x1": (0, 1), "y0": (1, 0), "y1": (1, 1), "z0": (2, 0), "z1": (2, 1)}


def _per_element(basis, values):
    return np.repeat(np.asarray(values, dtype=float)[:, None], basis.X.shape[-1], axis=1)


def _face(sk, skmesh, nodes, name):
    k, end = FACE_AXIS[name]
    target = nodes[:, k].max() if end else nodes[:, k].min()
    facets = np.flatnonzero(np.all(skmesh.p[k, skmesh.facets] == target, axis=0))
    return np.flatnonzero(nodes[:, k] == target), facets


def _value(text):
    return float(str(text).split()[0])


def _sigma_model(spec, n):
    """sigma(Tbar) per tetrahedron from a document conductivity: a constant or linear_resistivity."""
    if isinstance(spec, dict):
        ref, t_ref, alpha = (_value(spec[k]) for k in ("reference_conductivity", "reference_temperature",
                                                       "resistivity_temperature_coefficient"))
        return lambda tbar: ref / (1 + alpha * (tbar - t_ref))
    value = _value(spec)
    return lambda tbar: np.full(n, value)


def _xjt(case, doc, classes):
    sk = require_tool("scikit-fem")
    from skfem.helpers import dot, grad
    from skfem.models.poisson import mass, unit_load

    clock = Stopwatch()
    with clock("openphysics"):
        ours = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    nodes, tets = np.asarray(ours.mesh.nodes), np.asarray(ours.mesh.tets)
    physics = next(iter(doc["physics"].values()))
    sigma_of, kappa, capacity = classes(doc, ours.mesh, nodes, tets)
    times = np.asarray(doc["study"]["time"]["values"], dtype=float)
    window = [_value(t) for t in physics.get("electric_potential_window", [times[0], times[-1]])]
    with clock("reference"):
        skmesh = sk.MeshTet(np.ascontiguousarray(nodes.T), np.ascontiguousarray(tets.T), sort_t=False)
        basis = sk.Basis(skmesh, sk.ElementTetP1())

        @sk.BilinearForm
        def weighted(u, v, w):
            return w["c"] * dot(grad(u), grad(v))

        @sk.BilinearForm
        def weighted_mass(u, v, w):
            return w["c"] * u * v

        @sk.LinearForm
        def load(v, w):
            return w["q"] * v

        k = weighted.assemble(basis, c=_per_element(basis, kappa))
        m = weighted_mass.assemble(basis, c=_per_element(basis, capacity))
        robin = 0 * m
        ambient = np.zeros(len(nodes))
        for name, c in physics.get("convection", {}).items():
            h, t_a = _value(c["heat_transfer_coefficient"]), _value(c["ambient_temperature"])
            _ids, facets = _face(sk, skmesh, nodes, name)
            fb = sk.FacetBasis(skmesh, sk.ElementTetP1(), facets=facets)
            robin = robin + h * mass.assemble(fb)
            ambient = ambient + h * t_a * unit_load.assemble(fb)
        fixed = {}
        for name, value in physics.get("prescribed_temperature", {}).items():
            ids, _f = _face(sk, skmesh, nodes, name)
            fixed.update(dict.fromkeys(ids.tolist(), _value(value)))
        fixed_nodes = np.array(sorted(fixed), dtype=int)
        terminals = {name: (_face(sk, skmesh, nodes, name)[0], _value(v))
                     for name, v in physics["prescribed_electric_potential"].items()}
        electric_nodes = np.array(sorted(set().union(*(set(ids.tolist()) for ids, _v in terminals.values()))))

        def electric(sigma, on):
            ke = weighted.assemble(basis, c=_per_element(basis, sigma))
            x = np.zeros(len(nodes))
            for ids, v in terminals.values():
                x[ids] = v if on else 0.0
            potential = sk.solve(*sk.condense(ke, np.zeros(len(nodes)), x=x, D=electric_nodes))
            g = basis.interpolate(potential).grad[:, :, 0]
            current = ke @ potential                               # into the body at the terminal nodes
            return potential, sigma * np.einsum("ie,ie->e", g, g), {n: float(current[ids].sum())
                                                                    for n, (ids, _v) in terminals.items()}

        history = [np.full(len(nodes), _value(physics["initial_temperature"]))]
        potentials, densities, currents, counts, generated, convective, reactions, sigmas, sums = ([] for _ in range(9))
        for t0, t1 in zip(times[:-1], times[1:]):
            dt = t1 - t0
            on = window[0] <= 0.5 * (t0 + t1) <= window[1]
            a = m / dt + k + robin
            trial = history[-1]
            for count in range(1, PICARD_LIMIT + 1):
                sigma = sigma_of(trial[tets].mean(axis=1))
                potential, density, current = electric(sigma, on)
                f = load.assemble(basis, q=_per_element(basis, density))
                b = m @ history[-1] / dt + f + ambient
                if len(fixed_nodes):
                    x = np.zeros(len(nodes))
                    x[fixed_nodes] = [fixed[n] for n in fixed_nodes]
                    new = sk.solve(*sk.condense(a, b, x=x, D=fixed_nodes))
                else:
                    new = sk.solve(a, b)
                sigma_new = sigma_of(new[tets].mean(axis=1))
                change = float(np.max(np.abs(sigma_new - sigma) / np.maximum(sigma_new, sigma)))
                if float(np.max(np.abs(new - trial))) <= T_TOL and change <= SIGMA_TOL:
                    break
                trial = new
            else:
                raise AssertionError(f"{case}: the reference Picard did not converge on [{t0}, {t1}]")
            residual = a @ new - b
            history.append(new)
            potentials.append(potential)
            densities.append(density)
            currents.append(current)
            counts.append(count)
            generated.append(float(f.sum()))
            convective.append(float((robin @ new).sum() - ambient.sum()))
            reactions.append(float(residual[fixed_nodes].sum()) if len(fixed_nodes) else 0.0)
            # S: the absolute values of the residual's terms on the fixed nodes' rows
            sums.append(float((abs(a) @ np.abs(new))[fixed_nodes].sum() + np.abs(b)[fixed_nodes].sum()))
            sigmas.append(sigma)
        history = np.array(history)
        stored = np.array([float((m @ h).sum()) for h in history])
    arrays = ours.arrays()
    rel = lambda a, b: float(np.max(np.abs(np.asarray(a) - b)) / np.max(np.abs(b)))  # noqa: E731
    ours_current = ours.inward_current()
    imax = max(abs(c[n]) for c in currents for n in c)
    gmax = max(abs(g) for g in generated)
    per_interval = lambda key, ref: float(np.max(np.abs(arrays[key].sum(axis=1) - np.asarray(ref)))) / gmax  # noqa: E731
    observables = [
        observable("temperature history", "K", "max abs diff / max abs", rel(ours.temperature, history), GATE),
        observable("electric potential per interval", "V", "max abs diff / max abs",
                   rel(arrays["electric_potential"], np.array(potentials)), GATE),
        observable("joule power density per tetrahedron per interval", "W/m^3", "max abs diff / max abs",
                   rel(arrays["joule_power_density"], np.array(densities)), GATE)]
    for name in terminals:
        observables.append(observable(f"inward current at {name} per interval", "A", "max abs diff / max |I|",
                                      float(np.max(np.abs(np.asarray(ours_current[name])
                                                          - [c[name] for c in currents]))) / imax, GATE))
    observables += [
        observable("stored heat at each time", "J", "max abs diff / max abs",
                   rel(arrays["stored_heat"], stored), GATE),
        observable("generated heat rate per interval", "W", "max abs diff / max generated",
                   per_interval("generated_heat_rate", generated), GATE),
        observable("outward convective heat rate per interval", "W", "max abs diff / max generated",
                   per_interval("outward_convective_heat_rate", convective), GATE),
        *_reaction_observables(case, arrays["reaction_heat_rate"].sum(axis=1), reactions, sums, gmax,
                               floored=bool(len(fixed_nodes))),
        observable("temperature history, relative to the largest rise", "K", "max abs diff / max rise",
                   float(np.max(np.abs(np.asarray(ours.temperature) - history))
                         / np.max(np.abs(history - history[0]))))]
    end_tbar = np.asarray(ours.temperature)[1:][:, tets].mean(axis=2)
    ours_sigma = np.asarray(arrays["electrical_conductivity"])
    model_ours = np.array([sigma_of(t) for t in end_tbar])
    model_ref = np.array([sigma_of(h[tets].mean(axis=1)) for h in history[1:]])
    observables += [
        observable("stored conductivity against the model at its end T, openphysics", "S/m", "max relative",
                   float(np.max(np.abs(ours_sigma - model_ours) / model_ours))),
        observable("stored conductivity against the model at its end T, scikit-fem", "S/m", "max relative",
                   float(np.max(np.abs(np.array(sigmas) - model_ref) / model_ref)))]
    print(f"{case}: iteration counts openphysics {np.asarray(arrays['iteration_count']).tolist()}, "
          f"scikit-fem {counts}")
    for o in observables:
        print(f"{case}: {o['name']}: {o['value']:.3e}")
    emit(make_record(
        case=case, physics="transient Joule heating, joule.transient3d", api="simcase.run (joule.transient3d)",
        discretization=f"P1 tetrahedra, consistent capacity, backward Euler, Picard on sigma(T), {ours.route} route",
        tool="scikit-fem",
        tool_discretization="ElementTetP1 electric and heat operators on the same mesh; backward Euler and an "
                            "undamped Picard in the test",
        matched=["mesh", "element (P1)", "consistent capacity matrix", "backward Euler on the same times",
                 "per-tetrahedron k, c and sigma(Tbar)", "electric window per interval midpoint",
                 "terminal, Dirichlet and convection nodes"],
        not_matched=["coefficients classified independently of simcase's region mapping",
                     "faces found by coordinate", "Picard path (undamped, tighter tolerance)", "linear solver"],
        observables=observables, analytical_acceptance="tests/simcase/test_joule_transient3d.py (JH7)",
        stopwatch=clock))


def _reaction_observables(case, ours, ref, sums, gmax, *, floored):
    """The per-interval reaction heat rate. With a prescribed-temperature face (re-registered 2026-11-29
    after XJT1, coordinator's after-result decision): |R_ours - R_ref| <= max(1e-9 max generated,
    10 eps S) per interval, S the sum over the fixed nodes' rows of the absolute values of the terms
    of (M/dt + K + H) T - b from the reference's own matrices. Was: max |R_ours - R_ref| / max generated
    <= 1e-9, which XJT1 passed at 2.685e-10 below its own round-off floor of about 2.5e-9."""
    diff = np.abs(np.asarray(ours) - np.asarray(ref))
    ratio = float(diff.max()) / gmax
    if not floored:
        return [observable("reaction heat rate per interval", "W", "max abs diff / max generated", ratio, GATE)]
    allowed = np.maximum(GATE * gmax, 10 * EPS * np.asarray(sums))
    for i, (d, s_i) in enumerate(zip(diff, sums)):
        print(f"{case}: interval {i}: S {s_i:.4e} W, floor eps S {EPS * s_i:.3e} W, |R_ours - R_ref| {d:.3e} W")
    return [observable("reaction heat rate per interval, against max(1e-9 max generated, 10 eps S)", "W",
                       "max over intervals of |diff| / max(1e-9 max generated, 10 eps S)",
                       float(np.max(diff / allowed)), 1.0),
            observable("reaction heat rate per interval (the registered ratio, now reported)", "W",
                       "max abs diff / max generated", ratio)]


def _card2_classes(doc, mesh, nodes, tets):
    sigma, kappa = _card2(doc, mesh)
    return (lambda tbar: sigma), kappa, _card2_capacity(doc, mesh)


def _card2_materials(doc, mesh):
    comp = doc["geometry"]["components"]["c"]
    feature = {f["name"]: f["material"] for f in comp["features"]}
    names = [feature.get(name, comp["background"]["material"]) for name in mesh.region_names]
    return [names[r] for r in np.asarray(mesh.regions)]


def _card2(doc, mesh):
    material = _card2_materials(doc, mesh)
    return (np.array([_value(doc["materials"][m]["electrical_conductivity"]) for m in material]),
            np.array([_value(doc["materials"][m]["thermal_conductivity"]) for m in material]))


def _card2_capacity(doc, mesh):
    return np.array([_value(doc["materials"][m]["volumetric_heat_capacity"]) for m in _card2_materials(doc, mesh)])


def _bar_classes(doc, mesh, nodes, tets):
    rod = doc["materials"]["rod"]
    n = len(tets)
    return (_sigma_model(rod["electrical_conductivity"], n), np.full(n, _value(rod["thermal_conductivity"])),
            np.full(n, _value(rod["volumetric_heat_capacity"])))


def xjt1():
    physics = {"type": "joule.transient3d", "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
               "initial_temperature": "300 K", "prescribed_temperature": {"z0": "300 K"},
               "convection": {"z1": {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}},
               "electric_potential_window": ["0 s", "0.5 s"],
               "iteration": {"temperature_tolerance": "1e-10 K", "relative_tolerance": 1e-10}}
    doc = J.card2(physics=physics)
    doc["materials"]["copper"]["volumetric_heat_capacity"] = "3.45e6 J/(m^3 K)"
    doc["materials"]["slab"]["volumetric_heat_capacity"] = "1.66e6 J/(m^3 K)"
    doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 0.25, 0.5, 1, 2]}}
    return doc


def xjt2():
    """The JSON at the top of docs/packages/simcase/joule_transient3d.md."""
    physics = {"type": "joule.transient3d", "prescribed_electric_potential": {"z0": "2 V", "z1": "0 V"},
               "initial_temperature": "300 K", "electric_potential_window": ["0 s", "1 s"],
               "iteration": {"temperature_tolerance": "1e-10 K"}}
    doc = JT.bar(physics=physics)
    doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 0.25, 0.5, 0.75, 1, 1.5, 2]}}
    return doc


def test_xjt_cases_are_the_registered_ones():
    doc = xjt1()
    assert doc["mesh"]["element_size"] == "0.1 m"
    assert {m: doc["materials"][m]["electrical_conductivity"] for m in ("copper", "slab")} == {
        "copper": "100 S/m", "slab": "1 S/m"}
    bar = xjt2()
    rod = bar["materials"]["rod"]
    assert rod["electrical_conductivity"] == {
        "model": "linear_resistivity", "reference_conductivity": "10.0 S/m", "reference_temperature": "300 K",
        "resistivity_temperature_coefficient": "0.25 1/K", "valid": {"temperature": ["298 K", "320 K"]}}
    assert (rod["thermal_conductivity"], rod["volumetric_heat_capacity"]) == ("2.0 W/(m K)", "1000.0 J/(m^3 K)")
    assert bar["mesh"]["element_size"] == "0.025 m"
    domain = bar["geometry"]["components"]["bar"]["domain"]
    assert (domain["xmax"], domain["ymax"], domain["zmax"]) == (0.05, 0.05, 0.2)


def test_xjt1_card2_linear_with_an_off_interval_against_skfem():
    _xjt("joule-transient3d-card2-window", xjt1(), _card2_classes)


def test_xjt2_documented_sigma_t_bar_against_skfem():
    _xjt("joule-transient3d-documented-bar", xjt2(), _bar_classes)
