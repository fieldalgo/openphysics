# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The structure of a coupled chain on ten-node tetrahedra: ``mechanics.thermoelastic3d`` with ``element_order`` 2 in a
multiphysics document, at a coupled temperature and under the force of a fluid.

Checks registered before the code (docs/packages/simcase/multiphysics_document.md):

- T1: ``element_order`` 1 is the document without the key. (Against main: in the page.)
- T2: bit for bit ``galerkin.solve_thermoelasticity_3d`` on the ``QuadraticMesh3D`` of the same mesh, called here.
- T3: a linear temperature on five rollers, which quadratic displacements hold. T4: a parabolic one, by convergence.
- T5: the strip of the fluid's force; T6: a thinner one with a single element through its thickness.
- T7: a constant pressure against the same as a traction. T9: the force and the reactions with a real flow. (T8: at the engine,
  tests/galerkin/test_fluid_load3d.py.)
- T10: the bound on the size. T11: refusals and words. T12: damaged on purpose.
"""

import copy
import functools
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import test_multiphysics_cooled_solid3d as cooled  # noqa: E402
import test_multiphysics_fluid_force3d as force  # noqa: E402

from simcase import Document, DocumentError, coupled_structure_p2, fluid_load3d, mechanics3d, run  # noqa: E402

E, NU, ALPHA, T0 = cooled.E, cooled.NU, cooled.ALPHA, cooled.T0
#: the deflection of the strip of T5 on 27-node hexahedra, as a share of beam theory with its shear
HEXAHEDRA = 0.9773


def quadratic(document, order=2):
    d = copy.deepcopy(document)
    d["physics"]["structure"]["element_order"] = order
    return d


def solved(document):
    return run(Document.from_dict(copy.deepcopy(document)), verbose=False)


def near(a, b, tolerance):
    return float(np.abs(np.asarray(a) - np.asarray(b)).max()) <= tolerance * float(np.abs(np.asarray(b)).max())


# ----------------------------------------------------------------------------- T1, T2

def test_t1_order_1_is_the_document_without_the_key():
    plain = solved(cooled.stacked("extrude", cooled.PLATE, cooled.STILL, cooled.FIVE, 1.0)).results["structure"]
    one = solved(quadratic(cooled.stacked("extrude", cooled.PLATE, cooled.STILL, cooled.FIVE, 1.0), 1)).results["structure"]
    a, b = plain.arrays(), one.arrays()
    assert list(a) == list(b) and all(a[k].tobytes() == b[k].tobytes() for k in a)
    assert set(one.summary()) - set(plain.summary()) == {"element_order"}


@functools.lru_cache(maxsize=None)
def real_flow(order, route="extrude"):
    """A plate under moving water, warmed and pressed."""
    base = cooled.stacked(route, cooled.PLATE, cooled.heated(route), cooled.FIVE, 0.5, width=2)
    return solved(quadratic(force.with_force(base, "3 bar", uniform=False), order))


def test_t2_the_python_route_bit_for_bit(result=None):
    result = result or real_flow(2)
    from galerkin import QuadraticMesh3D
    from galerkin.kernels import NodalLoad
    from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
    r = result.results["structure"]
    mesh = QuadraticMesh3D(r.mesh)
    heat = result.results["cooling"]
    # the temperature of every ten-node dof, found by its place among the heat solve's own nodes and midpoints
    whole = np.asarray(heat.mesh.nodes)
    places = np.concatenate([whole, whole[np.asarray(heat.heat.edges)].mean(axis=1)])
    from scipy.spatial import cKDTree
    gap, at = cKDTree(places).query(mesh.nodes)
    assert gap.max() < 1e-12
    temperature = np.asarray(heat.heat.temperature)[at]
    assert np.array_equal(temperature, r.temperature)
    held = {(int(n), c): 0.0 for key, c in (("left", 0), ("right", 0), ("bottom", 1), ("top", 1), ("z0", 2))
            for n in np.unique(mesh.tagged_faces[key])}
    solid = solve_thermoelasticity_3d(mesh, temperature=temperature, stress_free_temperature=T0, linear_expansion_coefficient=ALPHA,
                                      youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=dict(sorted(held.items())),
                                      traction={"interface": NodalLoad(r.solid.applied_force)})
    for name in ("displacement", "stress", "strain", "reaction_force"):
        assert np.asarray(getattr(solid, name)).tobytes() == np.asarray(getattr(r.solid, name)).tobytes()


# ----------------------------------------------------------------------------- T3, T4

@pytest.mark.parametrize("route", cooled.ROUTES)
def test_t3_a_linear_temperature_is_exact(route):
    r = solved(quadratic(cooled.stacked(route, cooled.PLATE, cooled.STILL, cooled.FIVE, 1.0))).results["structure"]
    x = np.asarray(r.node_coordinates)
    slope = (cooled.T_INTERFACE - 400.0) / cooled.THICK
    u = np.zeros_like(x)
    u[:, 2] = ALPHA * (1 + NU) / (1 - NU) * ((400.0 - T0) * x[:, 2] + slope * x[:, 2] ** 2 / 2)
    centre = np.asarray(r.mesh.nodes)[np.asarray(r.mesh.tets)].mean(axis=1)[:, 2]
    s = np.zeros((len(centre), 3, 3))
    s[:, 0, 0] = s[:, 1, 1] = -E * ALPHA * (400.0 - T0 + slope * centre) / (1 - NU)
    assert near(r.displacement, u, 1e-8) and near(r.stress, s, 1e-7)


SOURCE = 4e8                                               # W/m^3: a rise of 10 K in the plate


def parabolic(h, order=2):
    """The plate insulated above, held below at 300 K, with a uniform source: theta = Q (t z - z^2/2)/k."""
    still = {"element_order": order, "flow": {"model": "flow.stokes3d", "prescribed_velocity": {"{z1}": cooled._v(0.0)}},
             "prescribed_temperature": {"{z0}": "300 K"}, "heat_source_density": {"metal": f"{SOURCE!r} W/m^3"}}
    return solved(quadratic(cooled.stacked("extrude", cooled.PLATE, still, cooled.FIVE, h, width=1))).results["structure"]


def stress_error(r):
    """Root mean square over the volume of the error of each element's mean stress, over the largest exact stress."""
    t, k = cooled.THICK, cooled.K_SOLID
    a, b = 0.585410196624968, 0.138196601125011
    points = np.array([[a if i == j else b for j in range(4)] for i in range(4)])
    z = np.einsum("qk,tk->tq", points, np.asarray(r.mesh.nodes)[np.asarray(r.mesh.tets)][:, :, 2])
    theta = (SOURCE * (t * z - z**2 / 2) / k).mean(axis=1)
    s = np.zeros((len(theta), 3, 3))
    s[:, 0, 0] = s[:, 1, 1] = -E * ALPHA * theta / (1 - NU)
    v = cooled._volumes(r.mesh)
    return math.sqrt(float(np.sum(v * ((np.asarray(r.stress) - s) ** 2).sum(axis=(1, 2)))) / v.sum()) / (
        E * ALPHA * SOURCE * t**2 / (2 * k) / (1 - NU))


def test_t4_a_parabolic_temperature_converges_and_comes_with_its_midpoints():
    found = [parabolic(h) for h in (1.0, 0.5, 0.25)]
    errors = [stress_error(r) for r in found]
    print("T4", errors, [math.log2(a / b) for a, b in zip(errors, errors[1:])])
    assert math.log2(errors[1] / errors[2]) >= 1.8
    assert all(r.summary()["temperature_between_vertices"] == "quadratic" for r in found)
    # the vertices alone keep the order but not the accuracy, so the coupling carries the midpoints
    linear = [stress_error(r) for r in (parabolic(h, order=1) for h in (1.0, 0.5))]
    print("T4, a linear temperature", linear)
    assert linear[1] > 2 * errors[1]


# ----------------------------------------------------------------------------- T5, T6, T7

def middle(r):
    x = np.asarray(r.mesh.nodes)
    at = (np.abs(x[:, 0] - 2e-3) < 1e-9) & (x[:, 2] < 1e-9)
    return -float(np.asarray(r.displacement)[:len(x)][at, 2].mean())


@pytest.mark.parametrize("h, tolerance", [(0.2, 0.02), (0.1, 0.005)])
def test_t5_the_strip_that_linear_cells_hold_too_stiff(h, tolerance):
    result = solved(quadratic(force.strip(h)))
    share = middle(result.results["structure"]) / force.strip_theory()
    print("T5", h, share)
    assert abs(share / HEXAHEDRA - 1) <= tolerance
    assert "W-P1-LOCKING" not in [d.code for d in result.doc.diagnostics]


def thin_strip():
    """4 mm between clamped ends, 0.1 mm thick and wide, one element through it, under still water at 2 bar."""
    return force.with_force(cooled.stacked("extrude", [("plate", 0.1, "metal"), ("water", 0.1, "water")], cooled.STILL, [], 0.1, width=0.1),
                            supports={"left": "fixed", "right": "fixed", "bottom": "roller", "top": "roller"})


def test_t6_a_thin_plate_with_one_element_through_it():
    length, thick, q = 4e-3, 0.1e-3, 2e5
    theory = (q * length**4 * 12 * (1 - NU**2) / (384 * E * thick**3)
              + q * length**2 / (8 * 5 / 6 * E / (2 * (1 + NU)) * thick))
    share = [middle(solved(quadratic(thin_strip(), order)).results["structure"]) / theory for order in (1, 2)]
    print("T6", share)
    assert abs(share[1] - 1) <= 0.02


def test_t7_a_constant_pressure_is_the_traction():
    from galerkin import QuadraticMesh3D
    from galerkin.elasticity3d import solve_elasticity_3d
    held = {"left": "fixed", "right": "fixed"}
    r = solved(quadratic(force.with_force(cooled.stacked("extrude", cooled.PLATE, cooled.STILL, [], 0.5), supports=held))).results["structure"]
    mesh = QuadraticMesh3D(r.mesh)
    fixed = {(int(n), c): 0.0 for key in held for n in np.unique(mesh.tagged_faces[key]) for c in range(3)}
    twin = solve_elasticity_3d(mesh, youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=fixed,
                               traction={"interface": (0.0, 0.0, -2e5)})
    assert near(r.displacement, twin.displacement, 1e-9) and near(r.stress, twin.stress, 1e-9)


# ----------------------------------------------------------------------------- T9, T10, T11

def test_t9_the_force_and_the_reactions(two=None):
    one, two = real_flow(1).results["structure"], two or real_flow(2).results["structure"]
    a, b = (np.array(r.summary()["fluid_load"]["force"]["values"]) for r in (one, two))
    applied = np.asarray(two.solid.applied_force)
    scale = np.abs(applied).sum()
    assert np.array_equal(a, b) and np.abs(applied.sum(axis=0) - b).max() <= 1e-8 * scale
    assert np.abs(np.asarray(two.solid.reaction_force).sum(axis=0) + b).max() <= 1e-8 * np.abs(two.solid.reaction_force).sum()
    by_support = sum(two.reaction_force_by_support().values())
    assert np.abs(by_support + b).max() <= 1e-8 * np.abs(two.solid.reaction_force).sum()
    # the moment about the corner of the plate, too: what a wrong share between corners and midpoints would change
    turn = [np.cross(np.asarray(r.node_coordinates), np.asarray(r.solid.applied_force)).sum(axis=0) for r in (one, two)]
    assert np.abs(turn[0] - turn[1]).max() <= 1e-8 * scale * cooled.SIDE


def test_t10_a_mesh_over_the_bound_is_refused_before_the_solve(monkeypatch):
    monkeypatch.setattr(mechanics3d, "MAXIMUM_UNKNOWNS_P2", 1000)
    monkeypatch.setattr(mechanics3d, "_elastic_p2", lambda *a: pytest.fail("the structure was solved"))
    found = cooled._errors(quadratic(cooled.stacked("extrude", cooled.PLATE, cooled.STILL, cooled.FIVE, 1.0)))
    assert [(c, p) for c, p, _m in found] == [("E-MESH-COUNT", "mesh.element_size")]
    assert "displacement unknowns at element_order 2; the limit is 1,000" in found[0][2]


def test_t11_words():
    r = real_flow(2).results["structure"]
    summary, nodes = r.summary(), len(r.node_coordinates)
    assert summary["element_order"] == 2 and summary["mesh"]["quadratic_nodes"] == nodes > summary["mesh"]["nodes"]
    assert summary["field_layout"] == "thermoelastic3d-coupled-p2-node-tet-regions-v1"
    arrays = r.arrays()
    assert arrays["tetrahedra"].shape[1] == 10
    assert all(len(arrays[k]) == nodes for k in ("node_coordinates", "temperature", "displacement", "applied_force", "reaction_force"))
    assert "element_order 2 (ten-node tetrahedra)" in r.doc.summary()
    assert any("the temperature is quadratic between the vertices" in line for line in r.log)


def test_t11_refusals():
    d = quadratic(cooled.stacked("extrude", cooled.PLATE, cooled.STILL, cooled.FIVE, 1.0))
    hexahedra = copy.deepcopy(d)
    hexahedra["mesh"]["element_type"] = "hexahedron"
    assert ("E-CONTRACT", "mesh.element_type") in [f[:2] for f in cooled._errors(hexahedra)]
    for order in (0, 3, 1.5, "2", True):
        assert "physics.structure.element_order" in [f[1] for f in cooled._errors(quadratic(d, order))]


def told(document, order):
    """(the structure's result or None, the codes of a refusal or of the warnings) at ``order``."""
    d = Document.from_dict(quadratic(document, order))
    try:
        result = run(d, verbose=False).results["structure"]
    except DocumentError as error:
        return None, {(x.code, x.path) for x in error.diagnostics}
    return result, {(x.code, x.path) for x in d.diagnostics if x.code.startswith("W-")}


def held_plate(**structure):
    d = cooled.stacked("extrude", cooled.PLATE, cooled.STILL, cooled.FIVE, 1.0)
    d["physics"]["structure"].update(structure)
    return d


def free():
    return held_plate(supports={"bottom": "roller"})


def below_0_k():
    d = held_plate()
    d["physics"]["cooling"].update(prescribed_temperature={"z1": "300 K"}, inward_heat_flux={"z0": "-1e7 W/m^2"})
    return d


@pytest.mark.parametrize("document, code", [(free, ("E-CONTRACT", "physics.structure.supports")),
                                            (below_0_k, ("E-DOMAIN", "physics.structure"))])
def test_t11_both_orders_refuse_the_same(document, code):
    assert [told(document(), order) for order in (1, 2)] == [(None, {code})] * 2


def test_t11_both_orders_refuse_a_solution_out_of_balance(monkeypatch):
    monkeypatch.setattr(mechanics3d, "RESIDUAL_TOLERANCE", -1.0)
    for order in (1, 2):
        found, codes = told(held_plate(), order)
        assert found is None and codes == {("E-CONTRACT", "physics.structure")}


def test_t11_both_orders_warn_of_a_large_strain():
    d = held_plate()
    d["materials"]["metal"]["linear_expansion_coefficient"] = "5e-2 1/K"
    one, two = (told(d, order)[1] for order in (1, 2))
    assert one == two and "W-SMALL-STRAIN" in {c for c, _p in two}


def test_t11_a_thin_wall_that_stretches_and_closes_its_passage():
    d = thin_strip()
    d["physics"]["structure"]["system_gauge_pressure"] = "20 bar"
    found, codes = told(d, 2)
    assert {"W-SMALL-STRAIN", "W-CHANNEL-DEFORMED"} <= {c for c, _p in codes}
    assert found.summary()["fluid_load"]["largest_passage_width_change"] == pytest.approx(
        found.maximum_displacement / 0.1e-3, rel=0.01)


def test_t11_a_linear_heat_solve_is_told_as_one():
    from simcase import examples
    found = told(examples.document("multiphysics_joule_thermoelastic_bar3d"), 2)[0]
    assert found.summary()["temperature_between_vertices"] == "linear"
    assert any("the temperature is linear between the vertices" in line for line in found.log)
    assert real_flow(2).results["structure"].summary()["temperature_between_vertices"] == "quadratic"


def test_t11_what_the_shared_steps_are_given(monkeypatch):
    """The chosen preconditioner reaches the elastic solve, and the slender solids are looked for on the ten-node mesh."""
    from galerkin import QuadraticMesh3D, thermoelasticity3d

    from simcase import mesh3d_locking
    solve, warn, seen = thermoelasticity3d.solve_thermoelasticity_3d, mesh3d_locking.warn, {}

    def solving(mesh, **given):
        seen["preconditioner"] = given.get("preconditioner")
        return solve(mesh, **given)

    def warning(doc, mesh, fixed, *rest, **words):
        seen["mesh"], seen["held"] = mesh, set(fixed)
        return warn(doc, mesh, fixed, *rest, **words)
    monkeypatch.setattr(thermoelasticity3d, "solve_thermoelasticity_3d", solving)
    monkeypatch.setattr(mesh3d_locking, "warn", warning)
    found = told(held_plate(preconditioner="amg"), 2)[0]
    assert seen["preconditioner"] == "amg" and isinstance(seen["mesh"], QuadraticMesh3D)
    assert max(node for node, _c in seen["held"]) >= found.mesh.num_nodes              # midpoints are held too


def test_studio_says_that_it_does_not_run_it():
    from simcase import examples
    from simcase.studio import multiphysics_api
    tree = examples.document("multiphysics_joule_thermoelastic_bar3d")
    assert multiphysics_api.studio_refusal(tree) is None
    tree["physics"]["structure"]["element_order"] = 2
    assert "draws four-node tetrahedra, and physics.structure.element_order is 2" in multiphysics_api.studio_refusal(tree)


# ----------------------------------------------------------------------------- T12

def corner_load_only(patch):
    """The forces at the vertices of the linear structure on the ten-node faces."""
    original = fluid_load3d.load

    def damaged(part, field, level, interface, quadratic=None):
        from galerkin.kernels import NodalLoad
        found = original(part, field, level, interface)
        nodal = np.zeros((quadratic.num_nodes, 3))
        nodal[:len(part.nodes)] = found.traction[interface].force
        return fluid_load3d.Load({interface: NodalLoad(nodal)}, found.force, found.pressure_force, found.level, found.level_force,
                                 found.passage)
    patch.setattr(fluid_load3d, "load", damaged)


def level_shared_as_on_a_linear_face(patch):
    """The constant pressure at the corners of the ten-node faces, the flow's force as it should be."""
    original = fluid_load3d.load

    def damaged(part, field, level, interface, quadratic=None):
        from galerkin.kernels import NodalLoad
        flow, pressed = original(part, field, 0.0, interface, quadratic), original(part, field, level, interface)
        nodal = flow.traction[interface].force.copy()
        nodal[:len(part.nodes)] += pressed.traction[interface].force - np.asarray(field.values)
        return fluid_load3d.Load({interface: NodalLoad(nodal)}, pressed.force, pressed.pressure_force, pressed.level,
                                 pressed.level_force, pressed.passage)
    patch.setattr(fluid_load3d, "load", damaged)


def midpoint_forces_dropped(patch):
    original = fluid_load3d.NodeVectors.transferred

    def damaged(self, *args, **kwargs):
        found = original(self, *args, **kwargs)
        corner, ends, midpoint = found.ten_node
        found.ten_node = corner, ends, 0 * midpoint
        return found
    patch.setattr(fluid_load3d.NodeVectors, "transferred", damaged)


def supports_at_vertices(patch):
    original = mechanics3d.support_inputs
    patch.setattr(mechanics3d, "support_inputs", lambda doc, mesh, built, quadratic=None, **k: original(doc, mesh, built, **k))


def mean_temperature(patch):
    """One temperature, the mean, at every vertex and midpoint."""
    original = coupled_structure_p2.temperatures

    def damaged(field, mesh):
        found, carried = original(field, mesh)
        return np.full_like(found, np.mean(found)), carried
    patch.setattr(coupled_structure_p2, "temperatures", damaged)


def midpoint_temperatures_dropped(patch):
    original = coupled_structure_p2.temperatures
    patch.setattr(coupled_structure_p2, "temperatures", lambda field, mesh: (original(
        cooled_field(field), mesh)[0], True))


def cooled_field(field):
    """The temperature without its midpoints."""
    return type("Vertices", (), {"values": field.values})()


def the_python_route_of_a_new_run():
    test_t2_the_python_route_bit_for_bit(real_flow.__wrapped__(2))


def the_force_of_a_real_flow():
    test_t9_the_force_and_the_reactions(real_flow.__wrapped__(2).results["structure"])


@pytest.mark.parametrize("damage, check", [
    (corner_load_only, test_t7_a_constant_pressure_is_the_traction),
    (level_shared_as_on_a_linear_face, test_t7_a_constant_pressure_is_the_traction),
    (supports_at_vertices, test_t7_a_constant_pressure_is_the_traction),
    (midpoint_forces_dropped, the_force_of_a_real_flow),
    (mean_temperature, the_python_route_of_a_new_run),
    (midpoint_temperatures_dropped, the_python_route_of_a_new_run),
])
def test_t12_damaged_on_purpose(damage, check, monkeypatch):
    damage(monkeypatch)
    with pytest.raises(AssertionError):
        check()
