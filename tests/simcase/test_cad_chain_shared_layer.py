# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The one-way chain of the CAD studies goes through the shared coupling layer.

A thermo-structural study over a joule study solves electric conduction, heat and structure one after the other.
Where two consecutive solves share a mesh of first-order elements, the Joule power density of each tetrahedron and
the node temperature are handed over by ``simcase.carry_field3d``, which is galerkin's ``Field`` and ``transfer``
(``same_mesh``): the layer a multiphysics document uses for its 3D chain (test_multiphysics_chain3d.py).

That no record changes is not shown here: the replies of the acceptance cases were compared before and after the
change, byte for byte. This file holds the numbers and the calls.

Checks fixed before the code:

- CC1: ``carry_field3d`` gives the values back unchanged, read-only, and refuses what the layer refuses: values that
  are not finite or of another shape, and a mesh that differs in a node, a tetrahedron or a region.
- CC2: one solve of the chain calls the layer's ``transfer`` (the one ``simcase.transfer3d`` holds, which is
  ``galerkin.coupling.transfer``) exactly twice, for W/m^3 per tetrahedron and then K per node; a joule study alone
  calls it once. The solve is the one the study's child process runs, called here with what the child was handed.
- CC3: on the mesh of the chain's record, ``solve_steady_electric_3d``, ``solve_steady_heat_3d`` and
  ``solve_thermoelasticity_3d`` of galerkin, which the three members of a multiphysics document call, chained by
  ``Field`` and ``transfer``, give the record's temperature and displacement bit for bit, and its von Mises stress
  by the record's formula, sqrt(3/2 s:s). At h = 2, 1 and 0.5 mm.
- CC4: the bar of the document chain (0.1 V along 20 mm, both ends at 300 K, held between two walls): 25 A and 2.5 W
  within 1e-9; the reaction converges to E alpha A sigma V^2 / (12 k) = 1000 N, order at least 1.5 on the last
  pair. The registered second half, that the document's reaction and the study's differ by no more than their two
  errors, is the triangle inequality and holds for any two numbers: it is not asserted; the differences are
  printed beside the document's own errors.

Added after the fault study and the review: a mesh that is not of tetrahedra and two meshes whose region numbers
differ are refused (CC1); the next solve takes what the layer gives back, in both studies (CC2); over a coupled joule
loop only the temperature goes one way (CC2); a joule study alone gives the temperature of the first two solves bit
for bit (CC3).

The tests of CC2 to CC4 need the CAD worker and the compiled mesher; without them they are skipped, not passed.
"""

import base64
import copy
import functools
import json
import math

import numpy as np
import pytest

import simcase
from simcase.studio import cad_memory, cad_mesh, cad_reuse, cad_study
from test_studio_cad_study import LEFT, RIGHT, POTENTIALS, Jobs, document, material, native  # noqa: F401
import test_studio_cad_thermoelastic as te

SIGMA, VOLTS, K = 1e5, 0.1, 10.0                    # S/m, V, W/(m K): the plate's material and the potentials
E, ALPHA, T0 = 2e11, 1.2e-5, 300.0                  # Pa, 1/K, K
AREA = 0.010 * 0.005                                # m^2: the plate is 20 x 10 x 5 mm, the current along x
EXACT = E * ALPHA * AREA * SIGMA * VOLTS ** 2 / (12 * K)
SIZES = (2.0, 1.0, 0.5)                             # mm
ENDS = [dict(id="bc94", kind="fixed_temperature", kelvin=T0, faces=[LEFT, RIGHT])]
WALLS = [te.symmetry(81, LEFT), te.symmetry(82, RIGHT), te.symmetry(83, te.BOTTOM, te.START)]


# ----------------------------------------------------------------------------- CC1 (no CAD worker)

def _box():
    from galerkin.mesh3d import box_mesh
    return box_mesh(1.0, 1.0, 1.0, 2, 2, 2)


def test_cc1_the_function_is_the_layers_field_and_transfer():
    import galerkin.coupling
    from simcase import transfer3d
    assert "carry_field3d" in simcase.__all__ and simcase.carry_field3d is transfer3d.carry_field3d
    assert transfer3d.transfer is galerkin.coupling.transfer and transfer3d.Field is galerkin.coupling.Field


@pytest.mark.parametrize("location,unit", [("node", "K"), ("element", "W/m^3")])
def test_cc1_the_values_come_back_unchanged_and_read_only(location, unit):
    mesh = _box()
    count = mesh.num_nodes if location == "node" else mesh.num_tets
    values = np.linspace(300.0, 400.0, count) ** 1.5
    carried = simcase.carry_field3d(mesh, values, mesh, location=location, unit=unit)
    assert carried.dtype == np.float64 and carried.tobytes() == values.tobytes()
    assert not carried.flags.writeable and carried is not values
    again = simcase.carry_field3d(mesh, values, _box(), location=location, unit=unit)     # an equal mesh, another object
    assert again.tobytes() == values.tobytes()


def test_cc1_what_the_layer_refuses_is_refused():
    from galerkin.mesh3d import Mesh3D
    plain = _box()
    nodes, tets = np.array(plain.nodes), np.array(plain.tets)
    mesh = Mesh3D(nodes, tets, regions=np.zeros(len(tets), dtype=int), region_names=["solid"])
    heat = np.full(mesh.num_tets, 2.5e6)
    for bad in (np.append(heat, 1.0), np.where(np.arange(len(heat)) == 3, np.nan, heat),
                np.where(np.arange(len(heat)) == 3, np.inf, heat)):
        with pytest.raises(ValueError, match="must be finite real shape"):
            simcase.carry_field3d(mesh, bad, mesh, location="element", unit="W/m^3", name="joule_power_density")
    with pytest.raises(ValueError, match="location must be one of"):
        simcase.carry_field3d(mesh, heat, mesh, location="cell", unit="W/m^3")
    for unit in ("", None, 3):
        with pytest.raises(ValueError, match="unit must be a nonempty SI unit string"):
            simcase.carry_field3d(mesh, heat, mesh, location="element", unit=unit)
    with pytest.raises(ValueError, match="must be finite real shape"):          # one value per node is not one per tetrahedron
        simcase.carry_field3d(mesh, np.full(mesh.num_nodes, 300.0), mesh, location="element", unit="K")
    moved = nodes.copy()
    moved[5, 0] += 1e-12
    swapped = tets.copy()
    swapped[[0, 1]] = swapped[[1, 0]]
    regions = np.zeros(len(tets), dtype=int)
    elsewhere = regions.copy()
    elsewhere[7] = 1                                    # one tetrahedron in the other region, the names the same
    two = Mesh3D(nodes, tets, regions=regions, region_names=["solid", "other"])
    for near, other in ((mesh, Mesh3D(moved, tets, regions=regions, region_names=["solid"])),
                        (mesh, Mesh3D(nodes, swapped, regions=regions, region_names=["solid"])),
                        (mesh, Mesh3D(nodes, tets, regions=regions, region_names=["other"])),
                        (two, Mesh3D(nodes, tets, regions=elsewhere, region_names=["solid", "other"]))):
        with pytest.raises(ValueError, match="field mesh does not match"):
            simcase.carry_field3d(near, heat, other, location="element", unit="W/m^3")
    assert simcase.carry_field3d(two, heat, two, location="element", unit="W/m^3").tobytes() == heat.tobytes()


def test_cc1_a_mesh_that_is_not_of_tetrahedra_is_refused():
    from galerkin.mesh import rectangle_mesh
    triangles, mesh = rectangle_mesh(1.0, 1.0, 2, 2), _box()
    words = "carry_field3d takes two meshes of four-node tetrahedra"
    with pytest.raises(ValueError, match=words):
        simcase.carry_field3d(triangles, np.ones(triangles.num_triangles), triangles, location="element", unit="W/m^3")
    with pytest.raises(ValueError, match=words):
        simcase.carry_field3d(mesh, np.ones(mesh.num_nodes), triangles, location="node", unit="K")


# ----------------------------------------------------------------------------- the studies

def chain(joule=None):
    """The bar between two walls: a thermo-structural study over a joule study, one way."""
    doc = dict(document("plate", copy.deepcopy(POTENTIALS) + copy.deepcopy(ENDS) + copy.deepcopy(WALLS),
                        dict(kind="thermo_structural", reference_kelvin=T0, heat="study98"),
                        materials=[material(young_modulus=E, poisson_ratio=0.0, thermal_expansion=ALPHA)]), version=14)
    doc["studies"].append(dict(dict(id="study98", name="Joule", kind="joule"), **(joule or {})))
    return doc


def joule_alone():
    return dict(document("plate", copy.deepcopy(POTENTIALS) + copy.deepcopy(ENDS), dict(kind="joule")), version=14)


def run(doc, h):
    cad_reuse.STORE.clear()
    cad_mesh._cache.clear()
    reply = cad_study.run(doc, "study99", h, None, jobs=Jobs(), reuse=False)
    assert reply["ok"], reply
    return reply["record"]


@functools.lru_cache(maxsize=None)
def _record(h):
    return run(chain(), h)


def _array(text, dtype, width=None):
    out = np.frombuffer(base64.b64decode(text), dtype=dtype)
    return out if width is None else out.reshape(-1, width)


# ----------------------------------------------------------------------------- CC2

def _handed_to_the_child(monkeypatch, doc, h):
    """``[volume mesh, inputs, reuse plan]``: what one run of ``doc`` writes to its solve child."""
    original, seen = cad_memory.popen, []

    def popen(*args, **kwargs):
        process = original(*args, **kwargs)
        communicate = process.communicate

        def recorded(input=None, **named):
            seen.append(input)
            return communicate(input, **named)
        process.communicate = recorded
        return process
    monkeypatch.setattr(cad_memory, "popen", popen)
    record = run(doc, h)
    monkeypatch.setattr(cad_memory, "popen", original)
    (payload,) = [s for s in seen if s is not None]
    return json.loads(payload), record


def _counted(monkeypatch):
    from simcase import transfer3d
    real, calls = transfer3d.transfer, []

    def transfer(field, mesh, **named):
        out = real(field, mesh, **named)
        calls.append((field.location, field.unit, len(field.values), out.values.tobytes() == field.values.tobytes()))
        return out
    monkeypatch.setattr(transfer3d, "transfer", transfer)
    return calls


def test_cc2_one_solve_of_the_chain_calls_the_layer_twice(native, monkeypatch):
    payload, record = _handed_to_the_child(monkeypatch, chain(), 2.0)
    volume_mesh, inputs = payload[0], payload[1]
    calls = _counted(monkeypatch)
    answer = cad_study.solve(volume_mesh, inputs)
    nodes = len(_array(record["field"]["nodes_m"], "<f8", 3))
    tetrahedra = len(_array(record["field"]["tetrahedra"], "<u4", 4))
    assert calls == [("element", "W/m^3", tetrahedra, True), ("node", "K", nodes, True)]
    # the solve called here is the child's: the same field as the record's, byte for byte
    assert answer["field"]["temperature_k"] == record["field"]["temperature_k"]
    assert answer["field"]["displacement_m"] == record["field"]["displacement_m"]


def test_cc2_a_joule_study_alone_calls_the_layer_once(native, monkeypatch):
    payload, record = _handed_to_the_child(monkeypatch, joule_alone(), 2.0)
    calls = _counted(monkeypatch)
    answer = cad_study.solve(payload[0], payload[1])
    assert calls == [("element", "W/m^3", len(_array(record["field"]["tetrahedra"], "<u4", 4)), True)]
    assert answer["field"]["temperature_k"] == record["field"]["temperature_k"]


def test_cc2_the_next_solve_takes_what_the_layer_gives_back(native, monkeypatch):
    """A layer that doubled the heat and warmed the temperature by 10 K: the heat solve generates twice the watts and
    each wall pushes back E alpha A times 10 K more than for the doubled heat alone."""
    from galerkin.coupling import Field
    from simcase import transfer3d
    payload, record = _handed_to_the_child(monkeypatch, chain(), 2.0)
    real = transfer3d.transfer

    def altered(doubled, warmer):
        def transfer(field, mesh, **named):
            out = real(field, mesh, **named)
            change = (2.0 * out.values if doubled else out.values) if field.location == "element" else out.values + warmer
            return Field(mesh, change, location=out.location, unit=out.unit)
        return transfer

    def solved(doubled, warmer):
        monkeypatch.setattr(transfer3d, "transfer", altered(doubled, warmer))
        values = cad_study.solve(copy.deepcopy(payload[0]), copy.deepcopy(payload[1]))["values"]
        monkeypatch.setattr(transfer3d, "transfer", real)
        (body,) = values["heat"]["bodies"].values()
        return body["generated_w"], values["structure"]["reactions_n"]["bc81"][0]
    watts, reaction = solved(False, 0.0)
    (body,) = record["values"]["heat"]["bodies"].values()
    assert watts == body["generated_w"] == pytest.approx(2.5, rel=1e-9)
    assert reaction == record["values"]["structure"]["reactions_n"]["bc81"][0]
    twice, pushed = solved(True, 0.0)
    assert twice == pytest.approx(2.0 * watts, rel=1e-12) and pushed == pytest.approx(2.0 * reaction, rel=1e-9)
    _same, warmed = solved(True, 10.0)
    assert warmed - pushed == pytest.approx(E * ALPHA * AREA * 10.0, rel=1e-9)


def test_cc2_the_heat_solve_of_a_joule_study_takes_what_the_layer_gives_back(native, monkeypatch):
    from galerkin.coupling import Field
    from simcase import transfer3d
    payload, record = _handed_to_the_child(monkeypatch, joule_alone(), 2.0)
    real = transfer3d.transfer

    def watts(factor):
        def transfer(field, mesh, **named):
            out = real(field, mesh, **named)
            return Field(mesh, factor * out.values, location=out.location, unit=out.unit)
        monkeypatch.setattr(transfer3d, "transfer", transfer)
        values = cad_study.solve(copy.deepcopy(payload[0]), copy.deepcopy(payload[1]))["values"]
        monkeypatch.setattr(transfer3d, "transfer", real)
        (body,) = values["heat"]["bodies"].values()
        return body["generated_w"]
    (body,) = record["values"]["heat"]["bodies"].values()
    assert watts(1.0) == body["generated_w"] == pytest.approx(2.5, rel=1e-9)
    assert watts(3.0) == pytest.approx(7.5, rel=1e-9)


def test_cc2_over_a_coupled_joule_loop_only_the_temperature_goes_one_way(native, monkeypatch):
    """With a table of sigma the electric and heat parts iterate in the layer's loop; the structure still reads the
    temperature one way."""
    table = dict(kelvin=[250.0, 500.0], values=[SIGMA, 0.8 * SIGMA])
    doc = chain()
    doc["materials"][0]["electrical_conductivity"] = table
    payload, _record_ = _handed_to_the_child(monkeypatch, doc, 2.0)
    calls = _counted(monkeypatch)
    cad_study.solve(payload[0], payload[1])
    assert [(c[0], c[1], c[3]) for c in calls] == [("node", "K", True)]


# ----------------------------------------------------------------------------- CC3

def _axis(nodes, triangles):
    """The axis a plane face is normal to."""
    spread = np.ptp(nodes[np.unique(triangles)], axis=0)
    axis = int(np.argmin(spread))
    assert spread[axis] <= 1e-12 * spread.max()
    return axis


def _conduction_and_heat(field):
    """``(mesh, nodes, faces, body, heat)``: the electric and the heat solve of a document's members on the mesh of a
    record's ``field``, the Joule power density carried by the layer."""
    from galerkin.coupling import Field, transfer
    from galerkin.electric3d import solve_steady_electric_3d
    from galerkin.thermal3d import solve_steady_heat_3d
    nodes = _array(field["nodes_m"], "<f8", 3)
    faces = {tag: _array(packed, "<u4", 3).astype(np.int64) for tag, packed in field["boundary_faces"].items()}
    mesh = simcase.mesh3d_from_mesher(dict(nodes=nodes, tetrahedra=_array(field["tetrahedra"], "<u4", 4).astype(np.int64),
                                           regions=_array(field["regions"], "<u4").astype(np.int64),
                                           region_names=field["region_names"], boundary_faces=faces))
    (body,) = field["region_names"]
    electric = solve_steady_electric_3d(mesh, electrical_conductivity={body: SIGMA},
                                        prescribed_electric_potential={LEFT: VOLTS, RIGHT: 0.0})
    source = transfer(Field(mesh, electric.joule_power_density, location="element", unit="W/m^3"), mesh)
    heat = solve_steady_heat_3d(mesh, thermal_conductivity={body: K}, heat_source_density=source.values,
                                prescribed_temperature={int(n): T0 for tag in (LEFT, RIGHT) for n in np.unique(faces[tag])})
    return mesh, nodes, faces, body, heat


def test_cc3_a_joule_study_alone_gives_the_temperature_of_the_two_solves(native):
    field = run(joule_alone(), 2.0)["field"]
    heat = _conduction_and_heat(field)[-1]
    assert np.array_equal(np.asarray(heat.temperature), _array(field["temperature_k"], "<f8"))
    assert float(np.max(heat.temperature)) - T0 > 12.0


@pytest.mark.parametrize("h", SIZES)
def test_cc3_the_solves_of_a_document_chained_by_the_layer_give_the_record(native, h):
    from galerkin.coupling import Field, transfer
    from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
    field = _record(h)["field"]
    mesh, nodes, faces, body, heat = _conduction_and_heat(field)
    temperature = transfer(Field(mesh, heat.temperature, location="node", unit="K"), mesh)
    held = {(int(node), _axis(nodes, faces[tag])): 0.0
            for tag in (LEFT, RIGHT, te.BOTTOM, te.START) for node in np.unique(faces[tag])}
    solid = solve_thermoelasticity_3d(mesh, temperature=temperature.values, stress_free_temperature=T0,
                                      linear_expansion_coefficient={body: ALPHA}, youngs_modulus={body: E},
                                      poisson_ratio={body: 0.0}, prescribed_displacement=held)
    assert np.array_equal(np.asarray(heat.temperature), _array(field["temperature_k"], "<f8"))
    assert np.array_equal(np.asarray(solid.displacement), _array(field["displacement_m"], "<f8", 3))
    stress = np.asarray(solid.stress)                                   # (E, 3, 3)
    deviator = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3.0
    von_mises = np.sqrt(1.5 * np.einsum("tij,tij->t", deviator, deviator))
    assert np.array_equal(von_mises, _array(field["von_mises_pa"], "<f8"))
    assert float(np.max(heat.temperature)) - T0 > 12.0                  # a heated bar: 12.5 K at the middle


# ----------------------------------------------------------------------------- CC4

def test_cc4_the_bar_between_two_walls_converges_to_the_closed_form_of_the_document_chain(native, record_property):
    errors, reactions = [], []
    for h in SIZES:
        values = _record(h)["values"]
        amps = values["electric"]["conditions"]
        assert amps["bc91"]["a"] == pytest.approx(25.0, rel=1e-9) and amps["bc92"]["a"] == pytest.approx(-25.0, rel=1e-9)
        assert values["electric"]["power_w"] == pytest.approx(2.5, rel=1e-9)
        left, right = values["structure"]["reactions_n"]["bc81"][0], values["structure"]["reactions_n"]["bc82"][0]
        assert left == pytest.approx(-right, rel=1e-9) and left > 0
        reactions.append(left)
        errors.append(abs(left - EXACT))
    assert EXACT == pytest.approx(1000.0, rel=1e-12)
    order = math.log2(errors[-2] / errors[-1])
    record_property("cc4_reaction_errors_newton", errors)
    print(f"CC4 reaction (CAD study): errors {errors} N, order on the last pair {order}")
    assert errors[0] > errors[1] > errors[2] and order >= 1.5
    # the same bar as a multiphysics document, on its own meshes (its convergence is MC3 of test_multiphysics_chain3d)
    import test_multiphysics_chain3d as document_chain
    assert document_chain.E * document_chain.ALPHA * document_chain.AREA * document_chain.SIGMA \
        * document_chain.VOLTS ** 2 / (12 * document_chain.K) == EXACT            # one closed form for both
    theirs = [float(document_chain._chain("extrude", h).results["structure"].reaction_force_by_support()["z0"][2])
              for h in document_chain.SIZES]
    apart = [abs(a - b) for a, b in zip(theirs, reactions)]
    record_property("cc4_document_minus_study_newton", apart)
    print(f"CC4 document against study: {apart} N apart at their three sizes; the document's errors "
          f"{[abs(t - EXACT) for t in theirs]} N")
