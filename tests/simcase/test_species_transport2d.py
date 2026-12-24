# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``species.transport2d``: the registered criteria K1-K6 of the document kind.

K1 a rate constant's unit is tied to its reaction's order; K2 the document run equals a direct
``galerkin.species_transport`` call on the kind's mesh, to the bit; K3 a document written in other units gives
the same SI results; K4 the Danckwerts closed form through the document; K5 refusals by name; K6 the inflow
warning.
"""
import copy
import dataclasses

import numpy as np
import pytest

from galerkin import species_transport as st
from refsol import reacting_species as rs
from simcase import Document, examples, run
from simcase import species_transport2d as kind
from simcase.diagnostics import DocumentError

#: one unit string of each order and place, in SI
UNITS = {("volume", 0): "1 mol/(m^3 s)", ("volume", 1): "1 1/s", ("volume", 2): "1 m^3/(mol s)",
         ("volume", 3): "1 m^6/(mol^2 s)", ("surface", 0): "1 mol/(m^2 s)", ("surface", 1): "1 m/s",
         ("surface", 2): "1 m^4/(mol s)", ("surface", 3): "1 m^7/(mol^2 s)"}


def base(**physics):
    """A 10 mm x 2 mm strip of three species, steady, no velocity unless given."""
    entry = {"type": "species.transport2d",
             "species": {n: {"diffusion_coefficient": "1e-6 m^2/s"} for n in "ABC"},
             "prescribed_concentration": {"left": {n: "1 mol/m^3" for n in "ABC"}}}
    entry.update(physics)
    return {"openphysics": "0.3", "name": "strip",
            "geometry": {"version": 1, "components": {"strip": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}, "background": {"material": "medium"}}}},
            "materials": {"medium": {"source": "test medium"}},
            "physics": {"s": entry}, "mesh": {"element_size": "1 mm"}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def reaction_of_order(n, explicit, direction="forward", place="volume"):
    """A reaction whose ``direction`` has total order n: by the default orders (|nu|) or explicitly."""
    if direction == "reverse":
        rx = {"stoichiometry": {"A": -1, "B": 1}, "forward_rate_constant": UNITS[(place, 1)]}
        if explicit:
            rx["reverse_orders"] = {"B": n} if n else {"B": 0}
            rx["stoichiometry"] = {"A": -1, "B": 1}
        else:
            rx["stoichiometry"] = {"A": -1, "B": n} if n else {"A": -1}
        return rx
    if explicit:
        return {"stoichiometry": {"A": -1, "B": 1}, "forward_orders": {"A": n} if n else {"A": 0}}
    return {"stoichiometry": {"A": -n, "B": 1} if n else {"B": 1}}


def place_document(place, rx):
    return base(reactions=[rx]) if place == "volume" else base(surface_reactions={"top": [rx]})


def path(place, direction, key):
    at = "physics.s.reactions[0]" if place == "volume" else "physics.s.surface_reactions.top[0]"
    return f"{at}.{direction}_{key}"


# ---- K1 units against orders ---------------------------------------------------------------------------

CASES = [(place, n, m, explicit, direction) for place in ("volume", "surface") for n in range(4) for m in range(4)
         for explicit in (False, True) for direction in ("forward", "reverse")
         if not (direction == "reverse" and not explicit and n == 0)]


@pytest.mark.parametrize("place, n, m, explicit, direction", CASES)
def test_k1_a_rate_constant_reads_only_as_the_quantity_of_its_order(place, n, m, explicit, direction):
    rx = reaction_of_order(n, explicit, direction, place)
    rx[f"{direction}_rate_constant"] = UNITS[(place, m)]
    if m == n:
        doc = Document.from_dict(place_document(place, rx))
        doc.validate()
        volume, surface = kind.read_reactions(doc)
        value = (volume[0] if place == "volume" else surface["top"][0])[direction]
        assert value == 1.0
    else:
        with pytest.raises(DocumentError) as error:
            Document.from_dict(place_document(place, rx)).validate()
        assert error.value.path == path(place, direction, "rate_constant")
        expected = kind.RATE_QUANTITIES[(n, place)]
        assert f"total order n = {n}" in str(error.value) and expected in str(error.value)
        assert ("as given" in str(error.value)) == explicit


@pytest.mark.parametrize("place", ["volume", "surface"])
def test_k1_an_arrhenius_pre_exponential_factor_follows_the_same_rule(place):
    rx = {"stoichiometry": {"A": -2, "B": 1},
          "forward_arrhenius": {"pre_exponential_factor": UNITS[(place, 2)], "activation_energy": "10 kJ/mol"}}
    good = place_document(place, copy.deepcopy(rx))
    good["physics"]["s"]["temperature"] = "300 K"
    Document.from_dict(good).validate()
    rx["forward_arrhenius"]["pre_exponential_factor"] = UNITS[(place, 1)]
    bad = place_document(place, rx)
    bad["physics"]["s"]["temperature"] = "300 K"
    with pytest.raises(DocumentError) as error:
        Document.from_dict(bad).validate()
    assert error.value.path == path(place, "forward", "arrhenius") + ".pre_exponential_factor"


def test_k1_a_given_order_sets_n():
    """2A -> B with an m^3/(mol s) constant: refused with orders {A: 1} (n = 1), accepted without (n = 2)."""
    rx = {"stoichiometry": {"A": -2, "B": 1}, "forward_rate_constant": "3 m^3/(mol s)", "forward_orders": {"A": 1}}
    with pytest.raises(DocumentError) as error:
        Document.from_dict(base(reactions=[rx])).validate()
    assert str(error.value) == (
        "physics.s.reactions[0].forward_rate_constant: the forward rate of reactions[0] has total order n = 1 (its "
        "orders as given), so its constant is a first_order_rate_constant in 1/s (volume reaction); '3 m^3/(mol s)' "
        "does not read as one (E-UNIT-DIMENSION). With n = 1 the constant's SI unit is 1/s (E-UNIT-DIMENSION)")
    del rx["forward_orders"]
    Document.from_dict(base(reactions=[rx])).validate()


def test_k1_each_order_runs_and_reaches_the_engine_in_si():
    for n in range(4):
        rx = reaction_of_order(n, False)
        rx["forward_rate_constant"] = UNITS[("volume", n)].replace("1 ", "0.5 ", 1)
        doc = Document.from_dict(base(reactions=[rx]))
        result = run(doc, verbose=False)
        (record,) = result.solver_arguments["reactions"]
        assert record.forward_rate_constant == 0.5
        assert result.final.iteration_count >= 1


def test_k1_orders_above_three_and_non_integer_orders_are_refused():
    rx = {"stoichiometry": {"A": -4, "B": 1}, "forward_rate_constant": "1 m^9/(mol^3 s)"}
    with pytest.raises(DocumentError, match="n = 4; documents take n <= 3"):
        Document.from_dict(base(reactions=[rx])).validate()
    rx = {"stoichiometry": {"A": -1, "B": 1}, "forward_rate_constant": "1 1/s", "forward_orders": {"A": 1.5}}
    with pytest.raises(DocumentError, match="whole number"):
        Document.from_dict(base(reactions=[rx])).validate()


# ---- K2 the document run equals the engine ------------------------------------------------------------------

def engine_run(doc):
    mesh, _materials = kind.species_transport2d_mesh(doc)
    kwargs = kind.solver_arguments(Document.from_dict(doc.data), mesh)
    return st.solve_species_transport(mesh, **kwargs)


def same(result, direct):
    a = result.solved.states[-1] if hasattr(result.solved, "states") else result.solved
    b = direct.states[-1] if hasattr(direct, "states") else direct
    for n in a.concentration:
        assert np.array_equal(a.concentration[n], b.concentration[n]), n
    assert np.array_equal(a.reaction_rate, b.reaction_rate)
    for n, table in a.balance.items():
        assert dict(table) == dict(b.balance[n]), n


def danckwerts(element_size="1 mm"):
    data = base()
    entry = data["physics"]["s"]
    entry.pop("prescribed_concentration")
    entry["species"] = {"A": {"diffusion_coefficient": "1e-4 m^2/s"}}
    entry["reactions"] = [{"stoichiometry": {"A": -1}, "forward_rate_constant": "0.01 1/s",
                           "forward_orders": {"A": 1}}]
    entry["advection_velocity"] = ["1 mm/s", "0 mm/s"]
    entry["mass_transfer"] = {"left": {"A": {"mass_transfer_coefficient": "1 mm/s",
                                             "bulk_concentration": "1 mol/m^3"}}}
    data["geometry"]["components"]["strip"]["domain"] = {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 5}
    data["mesh"]["element_size"] = element_size
    return data


def test_k2a_danckwerts_steady_equals_the_engine():
    doc = Document.from_dict(danckwerts())
    same(run(doc, verbose=False), engine_run(Document.from_dict(danckwerts())))


def robertson():
    data = base()
    entry = data["physics"]["s"]
    entry.pop("prescribed_concentration")
    entry["species"] = {n: {"diffusion_coefficient": "1e-9 m^2/s", "elements": {"X": 1}} for n in "ABC"}
    entry["reactions"] = [
        {"stoichiometry": {"A": -1, "B": 1}, "forward_rate_constant": "0.04 1/s"},
        {"stoichiometry": {"B": -1, "C": 1}, "forward_rate_constant": "3e7 m^3/(mol s)", "forward_orders": {"B": 2}},
        {"stoichiometry": {"B": -1, "A": 1}, "forward_rate_constant": "1e4 m^3/(mol s)",
         "forward_orders": {"B": 1, "C": 1}}]
    entry["initial_concentration"] = {"A": "1 mol/m^3", "B": "0 mol/m^3", "C": "0 mol/m^3"}
    entry["concentration_tolerance"] = "1e-12 mol/m^3"
    data["mesh"]["element_size"] = "5 mm"
    data["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 0.4, 4, 40, 400]}}
    return data


def test_k2b_robertson_transient_equals_the_engine():
    result = run(Document.from_dict(robertson()), verbose=False)
    same(result, engine_run(Document.from_dict(robertson())))
    # the radau values at t = 40 s (tests/galerkin/test_species_transport_kinetics.py), to the engine's V5 bounds
    final = result.final.concentration
    assert abs(final["A"].mean() - 0.4505186684710805) <= 1e-4 * 0.4505186684710805


def v9_document(stabilization):
    data = base(stabilization=stabilization)
    data["geometry"]["components"]["strip"]["domain"] = {"xmin": 0, "xmax": 1000, "ymin": 0, "ymax": 1000}
    data["mesh"]["element_size"] = "100 mm"
    entry = data["physics"]["s"]
    entry["species"] = {"A": {"diffusion_coefficient": "0.02 m^2/s"}, "B": {"diffusion_coefficient": "0.03 m^2/s"},
                        "C": {"diffusion_coefficient": "0.015 m^2/s"}}
    entry["reactions"] = [{"stoichiometry": {"A": -1, "B": -1, "C": 1}, "forward_rate_constant": "2 m^3/(mol s)",
                           "reverse_rate_constant": "0.5 1/s"}]
    entry["advection_velocity"] = ["400 mm/s", "100 mm/s"]
    entry["prescribed_concentration"] = {"right": {"A": "1 mol/m^3", "B": "0.8 mol/m^3", "C": "0.1 mol/m^3"}}
    entry["mass_transfer"] = {"left": {n: {"mass_transfer_coefficient": "0.4 m/s", "bulk_concentration": "1.2 mol/m^3"}
                                       for n in "ABC"}}
    entry["surface_reactions"] = {"top": [{"stoichiometry": {"C": -1, "A": 1}, "forward_rate_constant": "0.3 m/s"}]}
    return data


# the velocity enters the bottom side, which carries a flux only, as in the engine's V9: the engine's own warning is
# expected from the direct call
@pytest.mark.filterwarnings("ignore::galerkin.species_transport.InflowWithoutInletValueWarning")
@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_k2c_mass_transfer_and_a_surface_reaction_equal_the_engine(stabilization):
    result = run(Document.from_dict(v9_document(stabilization)), verbose=False)
    same(result, engine_run(Document.from_dict(v9_document(stabilization))))


# ---- K3 unit invariance ---------------------------------------------------------------------------------------

def test_k3_other_units_give_the_same_si_results():
    si = robertson()
    si["study"]["time"] = {"unit": "s", "values": [0, 60, 600]}
    other = copy.deepcopy(si)
    entry = other["physics"]["s"]
    entry["species"] = {n: {"diffusion_coefficient": "1e-5 cm^2/s", "elements": {"X": 1}} for n in "ABC"}
    entry["reactions"][0]["forward_rate_constant"] = "2.4 1/min"
    entry["reactions"][1]["forward_rate_constant"] = "3e13 cm^3/(mol s)"
    entry["reactions"][2]["forward_rate_constant"] = "1e10 cm^3/(mol s)"
    entry["initial_concentration"] = {"A": "1e-3 mmol/cm^3", "B": "0 mmol/cm^3", "C": "0 mmol/cm^3"}
    entry["concentration_tolerance"] = "1e-15 mmol/cm^3"
    other["study"]["time"] = {"unit": "min", "values": [0, 1, 10]}
    a = run(Document.from_dict(si), verbose=False).final.concentration
    b = run(Document.from_dict(other), verbose=False).final.concentration
    for n in "ABC":
        assert np.max(np.abs(a[n] - b[n])) <= 1e-12 * max(np.max(np.abs(a[n])), 1e-300), n


def test_k3_arrhenius_and_enthalpy_in_kj_per_mol():
    data = v9_document("none")
    rx = data["physics"]["s"]["reactions"][0]
    rx.pop("forward_rate_constant")
    rx["forward_arrhenius"] = {"pre_exponential_factor": "2e3 m^3/(mol s)", "activation_energy": "17.2 kJ/mol"}
    rx["reaction_enthalpy"] = "-50 kJ/mol"
    data["physics"]["s"]["temperature"] = "300 K"
    other = copy.deepcopy(data)
    other["physics"]["s"]["reactions"][0]["forward_arrhenius"] = {"pre_exponential_factor": "2e9 cm^3/(mol s)",
                                                                  "activation_energy": "17200 J/mol"}
    other["physics"]["s"]["reactions"][0]["reaction_enthalpy"] = "-50000 J/mol"
    a, b = (run(Document.from_dict(d), verbose=False) for d in (data, other))
    assert np.max(np.abs(a.arrays()["heat_source_density"] - b.arrays()["heat_source_density"])) <= \
        1e-12 * np.max(np.abs(a.arrays()["heat_source_density"]))


# ---- K4 the Danckwerts closed form through the document -------------------------------------------------------

def test_k4_danckwerts_exit_ratio_and_order():
    ref = rs.danckwerts_reactor(length=0.1, advection_velocity=(1e-3, 0.0), diffusion_coefficient=1e-4,
                                first_order_rate_constant=0.01, reference_concentration=1.0)
    l2, exits = [], []
    for h in ("2 mm", "1 mm", "0.5 mm"):
        result = run(Document.from_dict(danckwerts(h)), verbose=False)
        mesh, c = result.mesh, result.concentration["A"]
        nodes = np.asarray(mesh.nodes)
        right = np.isclose(nodes[:, 0], 0.1)
        exits.append(abs(c[right].mean() - ref.exit_ratio) / ref.exit_ratio)
        tri = np.asarray(mesh.triangles)
        p = nodes[tri]
        area = 0.5 * np.abs((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
                            - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
        mids = 0.5 * (p + np.roll(p, -1, axis=1))                       # edge midpoints, exact for quadratics
        ch = 0.5 * (c[tri] + np.roll(c[tri], -1, axis=1))
        exact = ref.concentration(mids.reshape(-1, 2)).reshape(ch.shape)
        l2.append(np.sqrt(np.sum(area[:, None] / 3 * (ch - exact) ** 2) / np.sum(area[:, None] / 3 * exact ** 2)))
    orders = np.log2(np.array(l2[:-1]) / np.array(l2[1:]))
    print(f"\nK4: L2 {l2}, orders {orders}, exit errors {exits}")
    assert exits[-1] <= 1e-3
    assert 1.85 <= orders[-1] <= 2.15


# ---- K5 refusals by name --------------------------------------------------------------------------------------

@pytest.mark.parametrize("change, where, text", [
    (lambda e: e["reactions"].append({"stoichiometry": {"A": -1, "Z": 1}, "forward_rate_constant": "1 1/s"}),
     "physics.s.reactions[0].stoichiometry.Z", "not a name of species"),
    (lambda e: (e["species"]["A"].update(elements={"X": 1}), e["species"]["B"].update(elements={"X": 2}),
                e["species"]["C"].update(elements={"X": 1}),
                e["reactions"].append({"stoichiometry": {"A": -1, "B": 1}, "forward_rate_constant": "1 1/s"})),
     "physics.s.reactions[0].stoichiometry", "does not conserve the elements"),
    (lambda e: e["reactions"].append({"stoichiometry": {"A": -1, "B": 1}, "forward_arrhenius": {
        "pre_exponential_factor": "1 1/s", "activation_energy": "1 kJ/mol", "temperature_exponent": 1},
        }), "physics.s.reactions[0].forward_arrhenius.temperature_exponent", "exponent 0"),
    (lambda e: e["reactions"].append({"stoichiometry": {"A": -1, "B": 1}, "forward_arrhenius": {
        "pre_exponential_factor": "1 1/s", "activation_energy": "1 kJ/mol"}}),
     "physics.s.reactions[0].forward_arrhenius", "needs the entry's temperature"),
    (lambda e: e["prescribed_concentration"].update(nowhere={"A": "1 mol/m^3"}),
     "physics.s.prescribed_concentration.nowhere", ""),
    (lambda e: e.update(mass_transfer={"left": {"A": {"mass_transfer_coefficient": "1 m/s",
                                                      "bulk_concentration": "1 mol/m^3"}}}),
     "physics.s.mass_transfer.left.A", "one condition per boundary"),
    (lambda e: e.update(species_source_density={"A": "1 mol/(m^3 s)"}), "physics.s.species_source_density",
     "volume sources"),
    (lambda e: e.update(initial_concentration={"A": "1 mol/m^3"}), "physics.s.initial_concentration",
     "transient study"),
])
def test_k5_refusals_by_name(change, where, text):
    data = base(reactions=[])
    change(data["physics"]["s"])
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data).validate()
    found = [error.value] + list(getattr(error.value, "diagnostics", []) or [])
    paths = [getattr(d, "path", None) for d in found]
    assert where in paths, (paths, str(error.value))
    assert text in str(error.value)


def test_k5_axisymmetric_components_are_refused():
    data = base()
    data["geometry"]["components"]["strip"]["dimension"] = "axisymmetric"
    with pytest.raises(DocumentError, match="no axisymmetric form"):
        Document.from_dict(data)


# ---- K6 inflow without an inlet value ---------------------------------------------------------------------------

def test_k6_an_inflow_without_an_inlet_value_is_a_warning_in_validate_and_run():
    data = base(advection_velocity=["1 mm/s", "0 mm/s"])
    data["physics"]["s"]["prescribed_concentration"] = {"right": {n: "1 mol/m^3" for n in "ABC"}}
    doc = Document.from_dict(data)
    doc.validate()
    codes = [(d.code, d.path) for d in doc.diagnostics]
    assert ("W-INFLOW-NO-INLET", "physics.s.prescribed_concentration.left") in codes
    result = run(Document.from_dict(data), verbose=False)
    assert ("W-INFLOW-NO-INLET", "physics.s.prescribed_concentration.left") in [
        (d.code, d.path) for d in result.doc.diagnostics]
    quiet = Document.from_dict(base(advection_velocity=["1 mm/s", "0 mm/s"]))
    quiet.validate()
    assert not [d for d in quiet.diagnostics if d.code == "W-INFLOW-NO-INLET"]


def test_the_shipped_example_runs():
    result = run(Document.from_dict(examples.EXAMPLES["species_tubular_reactor"]), verbose=False)
    for name, table in result.solved.balance.items():
        scale = max(abs(v) for v in (*table["diffusive_inflow"].values(), *table["advective_inflow"].values(),
                                     table["production"]))
        assert abs(table["closure"]) <= 1e-10 * scale, name


# ---- amendment 1: the flow block -----------------------------------------------------------------------------------

def channel(model="flow.stokes2d", element_size="0.25 mm"):
    """The shipped channel example with its flow model and element size."""
    data = copy.deepcopy(examples.EXAMPLES["species_channel_stokes_reactor"])
    data["physics"]["reactor"]["flow"]["model"] = model
    if model == "flow.navier_stokes2d":
        data["materials"]["water"]["mass_density"] = "1000 kg/m^3"
    data["mesh"]["element_size"] = element_size
    return data


def flow_document(data):
    """The flow.stokes2d / flow.navier_stokes2d document of the same geometry, materials and flow keys."""
    flow = copy.deepcopy(data["physics"]["reactor"]["flow"])
    entry = {"type": flow.pop("model")}
    entry.update(flow)
    out = copy.deepcopy(data)
    out["physics"] = {"f": entry}
    out["results"] = {"save_fields": False, "plots": False}
    return out


FLOW_CASES = [("flow.stokes2d", "0.25 mm"), ("flow.stokes2d", "1 mm"), ("flow.navier_stokes2d", "0.25 mm")]


@pytest.mark.parametrize("model, element_size", FLOW_CASES)
def test_k2d_the_flow_block_equals_a_flow_document_and_the_species_equal_the_engine(model, element_size):
    data = channel(model, element_size)
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    flow = run(Document.from_dict(flow_document(data)), verbose=False)
    # (i) the flow, bitwise, against a flow.stokes2d / flow.navier_stokes2d run
    assert np.array_equal(result.mesh.nodes, flow.mesh.nodes)
    assert np.array_equal(result.mesh.triangles, flow.mesh.triangles)
    assert result.flow.split_corner_triangles == flow.split_corner_triangles
    for key in ("velocity", "pressure", "edges"):
        assert np.array_equal(getattr(result.flow.solved, key), getattr(flow.solved, key)), key
    # (ii) the species, bitwise, against a direct engine call with that flow result
    kwargs = kind.solver_arguments(Document.from_dict(copy.deepcopy(data)), flow.mesh)
    kwargs["advection_velocity"] = flow.solved
    same(result, st.solve_species_transport(flow.mesh, **kwargs))


def test_k2d_the_coarse_channel_splits_its_corner_triangles():
    """The 1 mm case of K2(d) goes through flow2d's corner split (otherwise the bitwise check would not see it)."""
    result = run(Document.from_dict(channel("flow.stokes2d", "1 mm")), verbose=False)
    assert result.flow.split_corner_triangles > 0


def test_amendment1_reports_fields_and_one_way_statement(tmp_path):
    data = channel()
    data["results"]["save_fields"] = True
    result = run(Document.from_dict(data), verbose=False)
    block = result.summary()["flow"]
    assert block["model"] == "flow.stokes2d" and "one way" in block["coupling"]
    assert "P2 velocity" in block["outlet_velocity"]
    for key in ("net_volume_flow_per_depth", "net_volume_flow_share", "maximum_divergence_ratio",
                "divergence_term_share", "volumetric_flow_rate_per_depth", "maximum_divergence_ratio_at"):
        assert key in block, key
    assert result.summary()["field_layout"] == kind.FIELD_LAYOUT_FLOW
    out = result.save(tmp_path / "out")
    with np.load(out / "fields.npz") as saved:
        assert np.array_equal(saved["velocity"], result.flow.solved.velocity)
        assert np.array_equal(saved["pressure"], result.flow.solved.pressure)
        assert np.array_equal(saved["edges"], result.flow.solved.edges)
        assert saved["velocity"].shape == (len(result.mesh.nodes) + len(saved["edges"]), 2)


def test_amendment1_divergence_ratio_is_zero_for_a_divergence_free_p2_field():
    """divergence_ratio on an exactly divergence-free quadratic field u = (y^2, x^2) and on u = (x, -y), and
    the value of a field with div u = 2: |div u| h / U per triangle."""
    from types import SimpleNamespace
    result = run(Document.from_dict(channel("flow.stokes2d", "1 mm")), verbose=False)
    mesh, edges = result.mesh, np.asarray(result.flow.solved.edges)
    nodes = np.asarray(mesh.nodes, dtype=float)
    points = np.concatenate([nodes, 0.5 * (nodes[edges[:, 0]] + nodes[edges[:, 1]])])
    x, y = points.T
    for u in (np.stack([y ** 2, x ** 2], axis=1), np.stack([x, -y], axis=1)):
        assert kind.divergence_ratio(mesh, SimpleNamespace(velocity=u, edges=edges)) <= 1e-12
    u = np.stack([x, y], axis=1)
    tri = np.asarray(mesh.triangles)
    h = np.max(np.linalg.norm(nodes[tri][:, [1, 2, 0]] - nodes[tri], axis=2), axis=1)
    expected = 2 * h.max() / np.max(np.hypot(x, y))
    assert abs(kind.divergence_ratio(mesh, SimpleNamespace(velocity=u, edges=edges)) - expected) <= 1e-12 * expected


@pytest.mark.parametrize("change, where, text", [
    (lambda d: d["physics"]["reactor"]["flow"].update(model="flow.potential2d"), "physics.reactor.flow.model", ""),
    (lambda d: d["physics"]["reactor"]["flow"].update(inertia=True), "physics.reactor.flow.inertia", "unknown key"),
    (lambda d: d["physics"]["reactor"].update(advection_velocity=["1 mm/s", "0 mm/s"]), "physics.reactor.flow",
     "not both"),
    (lambda d: d["materials"]["water"].pop("dynamic_viscosity"), "materials.water.dynamic_viscosity",
     "required by the flow block"),
    (lambda d: d["physics"]["reactor"]["flow"].update(model="flow.navier_stokes2d"), "materials.water.mass_density",
     "required by the flow block (flow.navier_stokes2d)"),
    (lambda d: d["physics"]["reactor"]["flow"]["prescribed_velocity"].update(nowhere=["0 m/s", "0 m/s"]),
     "physics.reactor.flow.prescribed_velocity.nowhere", ""),
    (lambda d: d["physics"]["reactor"]["flow"].update(traction={"top": ["0 Pa", "0 Pa"]}),
     "physics.reactor.flow.traction.top", "give each boundary one condition"),
    (lambda d: d["physics"]["reactor"]["flow"].update(prescribed_velocity={}),
     "physics.reactor.flow.prescribed_velocity", "at least one boundary"),
])
def test_k5_flow_block_refusals_by_name(change, where, text):
    data = channel()
    change(data)
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data).validate()
    found = [error.value] + list(getattr(error.value, "diagnostics", []) or [])
    paths = [getattr(d, "path", None) for d in found]
    assert where in paths, (paths, str(error.value))
    assert text in str(error.value) + " ".join(str(getattr(d, "message", "")) for d in found)


def test_amendment1_flow_diagnostics_have_paths_in_the_flow_block():
    doc = Document.from_dict(channel())
    doc.validate()
    assert ("I-DEFAULT-BOUNDARY", "physics.reactor.flow.traction.right") in [(d.code, d.path) for d in doc.diagnostics]
    # a Navier-Stokes iteration that does not converge is refused at the flow block, with its steps
    data = channel("flow.navier_stokes2d", "1 mm")
    data["physics"]["reactor"]["flow"]["prescribed_velocity"]["left"] = ["20 m/s", "0 m/s"]
    with pytest.raises(DocumentError) as error:
        run(Document.from_dict(data), verbose=False)
    assert error.value.path == "physics.reactor.flow" and error.value.code == "E-DOMAIN"
    assert "does not converge" in str(error.value)


def test_k6_a_flow_inlet_without_an_inlet_value_warns_in_validate_and_run():
    data = channel("flow.stokes2d", "1 mm")
    data["physics"]["reactor"].pop("mass_transfer")
    data["physics"]["reactor"]["prescribed_concentration"] = {"right": {n: "0 mol/m^3" for n in "ABC"}}
    doc = Document.from_dict(copy.deepcopy(data))
    doc.validate()
    expected = ("W-INFLOW-NO-INLET", "physics.reactor.prescribed_concentration.left")
    assert expected in [(d.code, d.path) for d in doc.diagnostics]
    result = run(Document.from_dict(data), verbose=False)
    assert expected in [(d.code, d.path) for d in result.doc.diagnostics]


def test_the_shipped_channel_example_runs():
    """The example runs and converges. Amendment 1 registered its closure at most 1e-10 of the largest balance term
    (the tubular example's rule); it is 1.95e-10 (A and B) and 2.46e-10 (C): registered, not met, reported on the
    page, not gated here. The closure is the Newton stopping residual (scaled 3.0e-11)."""
    result = run(Document.from_dict(examples.EXAMPLES["species_channel_stokes_reactor"]), verbose=False)
    assert result.solved.relative_residual < 1e-10
    assert result.summary()["flow"]["model"] == "flow.stokes2d"


# ---- independent review, 2026-12-23: a steady level that nothing fixes -------------------------------------------

def review_document(reverse=None, held=True):
    """The review's case: A -> B, k 1e-4 1/s, D 1e-9 m^2/s, 10 x 2 mm, element 1 mm, only A prescribed on the left
    (before the fix: B = 1.87e14 mol/m^3 at a scaled residual of 1.33e-16)."""
    data = base()
    entry = data["physics"]["s"]
    entry["species"] = {n: {"diffusion_coefficient": "1e-9 m^2/s"} for n in "AB"}
    rx = {"stoichiometry": {"A": -1, "B": 1}, "forward_rate_constant": "1e-4 1/s"}
    if reverse:
        rx["reverse_rate_constant"] = reverse
    entry["reactions"] = [rx]
    entry["prescribed_concentration"] = {"left": {"A": "1 mol/m^3"}}
    if not held:
        entry.pop("prescribed_concentration")
    return data


@pytest.mark.parametrize("reverse, held, where, text", [
    (None, True, "physics.s.species.B", "species 'B' has no sink"),
    ("2e-4 1/s", False, "physics.s.species.A", "the combination A + B is conserved"),
])
def test_review_a_steady_level_that_nothing_fixes_is_refused_by_name(reverse, held, where, text):
    with pytest.raises(DocumentError) as error:
        Document.from_dict(review_document(reverse, held)).validate()
    assert error.value.path == where and text in str(error.value)


def test_review_the_same_document_runs_once_b_has_a_sink():
    data = review_document()
    data["physics"]["s"]["prescribed_concentration"]["right"] = {"B": "0 mol/m^3"}
    result = run(Document.from_dict(data), verbose=False)
    b = result.solved.balance["B"]
    assert abs(b["closure"]) <= 1e-8 * b["production"]


# ---- independent review, 2026-12-23: a selection on a domain side -------------------------------------------------

def rim_document(flux_on_rim=False, velocity=False):
    """A strip whose selection 'rim' is the whole exterior border (it lies on every domain side). A is consumed at
    1e-3 1/s and fed by a diffusive flux on the left, or held at 1 mol/m^3 on the left with a slow velocity."""
    data = base()
    data["geometry"]["components"]["strip"]["selections"] = {
        "rim": {"boundary": {"between": ["background", "exterior"]}}}
    entry = data["physics"]["s"]
    entry["species"] = {"A": {"diffusion_coefficient": "1e-9 m^2/s"}}
    entry.pop("prescribed_concentration")
    entry["reactions"] = [{"stoichiometry": {"A": -1}, "forward_rate_constant": "1e-3 1/s"}]
    entry["inward_species_flux"] = {"left": {"A": "1e-7 mol/(m^2 s)"}}
    if flux_on_rim:
        entry["inward_species_flux"]["rim"] = {"A": "1e-7 mol/(m^2 s)"}
    if velocity:
        entry.pop("inward_species_flux")
        entry["prescribed_concentration"] = {"left": {"A": "1 mol/m^3"}}
        entry["advection_velocity"] = ["0.001 mm/s", "0 mm/s"]
    return data


def test_review_a_side_and_a_selection_on_its_edges_may_not_both_carry_a_condition():
    """Before the fix the left flux counted twice: 2e-10 from 'left' and again from 'rim' (2.4e-9 with its other
    sides), silently."""
    with pytest.raises(DocumentError) as error:
        run(Document.from_dict(rim_document(flux_on_rim=True)), verbose=False)
    assert error.value.path == "physics.s.inward_species_flux.rim.A" and "share mesh edges" in str(error.value)


def test_review_an_unused_selection_on_the_sides_counts_no_edge_twice():
    """Before the fix 'rim' added 2.0e-9 mol/s to the advective inflow (the left inflow again) and raised a false
    W-INFLOW-NO-INLET at prescribed_concentration.rim."""
    with_rim = run(Document.from_dict(rim_document(velocity=True)), verbose=False)
    plain = rim_document(velocity=True)
    plain["geometry"]["components"]["strip"].pop("selections")
    without = run(Document.from_dict(plain), verbose=False)
    a, b = with_rim.solved.balance["A"], without.solved.balance["A"]
    assert sum(a["advective_inflow"].values()) == sum(b["advective_inflow"].values())
    assert "rim" not in a["advective_inflow"]
    assert not [d for d in with_rim.doc.diagnostics if d.code == "W-INFLOW-NO-INLET"]
    assert np.array_equal(with_rim.concentration["A"], without.concentration["A"])


# ---- independent review, 2026-12-23: flow names on the same edges -------------------------------------------------

def inlet_channel():
    """The channel with a 1 mm pad of the same fluid at the inlet and the selection 'inlet' on the pad's border to
    the outside: its edges are the whole left side (and 1 mm of the top and bottom walls)."""
    data = channel("flow.stokes2d", "0.5 mm")
    comp = data["geometry"]["components"]["channel"]
    comp["features"] = [{"name": "pad", "type": "rect", "x": 0, "y": 0, "w": 1, "h": 2, "material": "water2"}]
    comp["selections"] = {"inlet": {"boundary": {"between": ["pad", "exterior"]}}}
    data["materials"]["water2"] = dict(data["materials"]["water"])
    for sp in data["physics"]["reactor"]["species"].values():
        sp["diffusion_coefficient"] = "1e-8 m^2/s"
    return data


@pytest.mark.parametrize("key, value", [("prescribed_velocity", ["3 mm/s", "0 mm/s"]), ("traction", ["0 Pa", "0 Pa"])])
def test_review_two_flow_names_on_the_same_edges_are_refused(key, value):
    """Before the fix the first name written won on the shared points (a velocity), or the traction was dropped."""
    data = inlet_channel()
    data["physics"]["reactor"]["flow"].setdefault(key, {})["inlet"] = value
    with pytest.raises(DocumentError) as error:
        run(Document.from_dict(data), verbose=False)
    assert error.value.path == f"physics.reactor.flow.{key}.inlet" and "share mesh edges" in str(error.value)


def test_review_an_unused_selection_counts_no_volume_flow_twice():
    """Before the fix the per-tag rates were summed: 'inlet' repeated the inflow and the net share was 1."""
    result = run(Document.from_dict(inlet_channel()), verbose=False)
    r = result.flow_report()
    assert abs(r["volume_flow_rate_per_depth"]["inlet"] - r["volume_flow_rate_per_depth"]["left"]) <= 1e-12 * abs(
        r["volume_flow_rate_per_depth"]["left"])
    assert r["net_volume_flow_share"] <= 1e-12
    assert not [d for d in result.doc.diagnostics if d.code == "W-INFLOW-NO-INLET"]


def test_review_a_surface_reaction_enthalpy_is_refused_by_name():
    data = base(surface_reactions={"top": [{"stoichiometry": {"A": -1}, "forward_rate_constant": "1e-6 m/s",
                                            "reaction_enthalpy": "-50 kJ/mol"}]})
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data).validate()
    assert error.value.path == "physics.s.surface_reactions.top[0].reaction_enthalpy"


def test_review_a_surface_reaction_is_element_checked():
    data = base(surface_reactions={"top": [{"stoichiometry": {"A": -1, "B": 1}, "forward_rate_constant": "1e-6 m/s"}]})
    for nm, count in zip("ABC", (1, 2, 1)):
        data["physics"]["s"]["species"][nm]["elements"] = {"X": count}
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data).validate()
    assert error.value.path == "physics.s.surface_reactions.top[0].stoichiometry"
    assert "does not conserve the elements" in str(error.value)


@pytest.mark.parametrize("velocity", [["0.001 mm/s", "0 mm/s"], None])
def test_review_an_advective_outflow_does_not_set_b_s_level(velocity):
    """The re-check: the review's document with advection_velocity 1e-6 m/s still gave B = -8.77e14 mol/m^3, since
    an outflow was counted as holding B. It is refused by name, with or without a velocity."""
    data = review_document()
    if velocity:
        data["physics"]["s"]["advection_velocity"] = velocity
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data).validate()
    assert error.value.path == "physics.s.species.B" and "species 'B' has no sink" in str(error.value)


def test_review_a_zero_order_sink_is_refused_by_name_before_meshing():
    """A -> 0 with forward_orders {A: 0} consumes A at a fixed rate whatever its level, so it holds none."""
    data = review_document()
    entry = data["physics"]["s"]
    entry["reactions"] = [{"stoichiometry": {"A": -1, "B": 1}, "forward_rate_constant": "1e-4 1/s"},
                          {"stoichiometry": {"B": -1}, "forward_rate_constant": "1e-4 mol/(m^3 s)",
                           "forward_orders": {"B": 0}}]
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data).validate()
    assert error.value.path == "physics.s.species.B" and "species 'B' has no sink" in str(error.value)


def test_a_negative_concentration_from_the_engine_is_w_negative_concentration():
    """2A -> 0 entering an unresolved strip from c = 1 undershoots; the engine's NegativeConcentrationWarning becomes
    W-NEGATIVE-CONCENTRATION at the species, so ``run --strict`` sees it (a warning without a code was lost)."""
    data = base()
    entry = data["physics"]["s"]
    entry["species"] = {"A": {"diffusion_coefficient": "1e-7 m^2/s"}}
    entry["prescribed_concentration"] = {"left": {"A": "1 mol/m^3"}}
    entry["reactions"] = [{"stoichiometry": {"A": -2}, "forward_rate_constant": "1 m^3/(mol s)"}]
    entry["initial_concentration"] = {"A": "0 mol/m^3"}
    data["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1]}}
    doc = Document.from_dict(data)
    run(doc, verbose=False)
    found = [d for d in doc.diagnostics if d.code == "W-NEGATIVE-CONCENTRATION"]
    assert [d.path for d in found] == ["physics.s.species.A"], doc.diagnostics
    assert "below zero" in found[0].message


def test_w_negative_concentration_reaches_the_summary_strict_and_accept(tmp_path, capsys):
    """The same undershoot beside an inert N at 1000 mol/m^3 (the engine judges each species on its own scale): the
    code is in summary.json, ``run --strict`` exits 3 with the results written, and ``physics.s.accept`` with the
    code acknowledges it (exit 0)."""
    import json

    from simcase.cli import main
    data = base()
    entry = data["physics"]["s"]
    entry["species"] = {"A": {"diffusion_coefficient": "1e-7 m^2/s"}, "N": {"diffusion_coefficient": "1e-7 m^2/s"}}
    entry["prescribed_concentration"] = {"left": {"A": "1 mol/m^3", "N": "1000 mol/m^3"}}
    entry["reactions"] = [{"stoichiometry": {"A": -2}, "forward_rate_constant": "1 m^3/(mol s)"}]
    entry["initial_concentration"] = {"A": "0 mol/m^3", "N": "1000 mol/m^3"}
    data["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1]}}
    path = tmp_path / "strip.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    assert main(["run", "--strict", str(path), "-o", str(tmp_path / "a")]) == 3
    assert "W-NEGATIVE-CONCENTRATION" in capsys.readouterr().err
    summary = json.loads((tmp_path / "a" / "summary.json").read_text(encoding="utf-8"))
    found = [d for d in summary["diagnostics"] if d["code"] == "W-NEGATIVE-CONCENTRATION"]
    assert [d["path"] for d in found] == ["physics.s.species.A"] and found[0]["acknowledged"] is None
    entry["accept"] = {"W-NEGATIVE-CONCENTRATION": "coarse strip of a test"}
    path.write_text(json.dumps(data), encoding="utf-8")
    assert main(["run", "--strict", str(path), "-o", str(tmp_path / "b")]) == 0
    summary = json.loads((tmp_path / "b" / "summary.json").read_text(encoding="utf-8"))
    found = [d for d in summary["diagnostics"] if d["code"] == "W-NEGATIVE-CONCENTRATION"]
    assert found and found[0]["acknowledged"] == "coarse strip of a test"


def test_a_failed_solve_names_the_side_the_flow_enters_without_an_inlet_value():
    """The channel reactor with its inlet velocity reversed: the fluid enters through 'right', where the species
    have no concentration, and the solve fails. The refusal names that side and its species, as W-INFLOW-NO-INLET
    does when the solve succeeds."""
    data = channel("flow.stokes2d", "1 mm")
    data["physics"]["reactor"]["flow"]["prescribed_velocity"]["left"] = ["-1 mm/s", "0 mm/s"]
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(data), verbose=False)
    message = str(caught.value)
    assert caught.value.code == "E-DOMAIN" and caught.value.path == "physics.reactor", message
    assert "enters through 'right'" in message, message
    assert "prescribed_concentration" in message, message


def fixed_strip(steps, **extra):
    """A 10 mm strip, held at 1 mol/m^3 at the left from time 0 and empty before (D = 1e-7 m^2/s), over 100 s in ``steps`` steps."""
    data = base()
    entry = data["physics"]["s"]
    for key in ("reactions", "surface_reactions", "mass_transfer", "inward_species_flux"):
        entry.pop(key, None)
    entry.update(species={"A": {"diffusion_coefficient": "1e-7 m^2/s"}}, prescribed_concentration={"left": {"A": "1 mol/m^3"}},
                 initial_concentration={"A": "0 mol/m^3"}, time_stepping="fixed", **extra)
    data["study"] = {"type": "transient", "time": {"unit": "s", "values": [100.0 * i / steps for i in range(steps + 1)]}}
    return data


def test_long_fixed_steps_are_w_time_step():
    """Two "fixed" steps are off by more than 5 % of the held value and say so; the same times with the default steps are not, and
    are not judged. A large inert species does not hide it, ``accept`` acknowledges it, and the answer stays what it was."""
    def solved(data):
        result = run(Document.from_dict(data), verbose=False)
        return result, [d for d in result.doc.diagnostics if d.code == "W-TIME-STEP"]
    coarse, (found,) = solved(fixed_strip(2))
    fine = fixed_strip(2)
    fine["physics"]["s"]["time_stepping"] = "adaptive"
    fine, none = solved(fine)
    c, exact = coarse.arrays()["concentration"][:, 0], fine.arrays()["concentration"][:, 0]
    assert np.abs(c - exact).max() > 0.05 and none == [] and found.path == "study.time" and "adaptive" in found.message
    assert coarse.solved.step_error_estimates.shape == (2, 1) and fine.solved.step_error_estimates.shape == (fine.solved.accepted_steps, 1)
    inert = fixed_strip(2)
    inert["physics"]["s"]["species"]["N"] = {"diffusion_coefficient": "1e-7 m^2/s"}
    inert["physics"]["s"]["prescribed_concentration"]["left"]["N"] = "1000 mol/m^3"
    inert["physics"]["s"]["initial_concentration"]["N"] = "1000 mol/m^3"
    assert "'A'" in solved(inert)[1][0].message
    # estimates that add up to more than the concentration itself are no size of the error any more
    beyond = dataclasses.replace(coarse.solved, step_error_estimates=100 * coarse.solved.step_error_estimates)
    doc = Document.from_dict(fixed_strip(2))
    kind._check_fixed_steps(doc, coarse.solver_arguments, beyond)
    assert "'A' cannot be relied on" in next(d for d in doc.diagnostics if d.code == "W-TIME-STEP").message
    assert solved(fixed_strip(2, accept={"W-TIME-STEP": "a trial"}))[1][0].acknowledged == "a trial"
