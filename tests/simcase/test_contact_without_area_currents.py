# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``W-CONTACT-WITHOUT-AREA`` in the kinds whose current is not that of a plain conduction: electroquasistatics at a frequency and
through times, the section of a liquid-metal duct, and electrochemistry. Two squares of a checkerboard meet at a point (along an edge in 3D)
between two electrodes, so that all of the current goes over it: the share that is found must be 1, whatever the current is made of.
What counts as a contact and where the limits are is tested in ``test_contact_without_area.py``."""

import copy
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, contact_without_area, run  # noqa: E402

CODE, E0 = contact_without_area.CODE, 8.8541878188e-12
ENDS = {"bottom": "1 V", "top": "0 V"}
LIQUID = {"dynamic_viscosity": "4.5e-4 Pa s"}


def checkerboard(materials, entry, dimension="2d", h=0.5, study=None, wide=0.0):
    """Squares a and b of 1 mm from corner to corner among c and d; ``wide``: b comes so much over the corner. ``materials`` of the good
    and the poor pair."""
    squares = (("c", 1, 0), ("d", 0, 1), ("a", 0, 0), ("b", 1 - wide, 1))
    good, poor = materials
    three = dimension == "3d"
    features = [{"name": n, "type": "box" if three else "rect", "material": "poor" if n in "cd" else "good",
                 **({"xmin": x, "xmax": x + 1 + (wide if n == "b" else 0), "ymin": y, "ymax": y + 1, "zmin": 0, "zmax": 0.5} if three else
                    {"x": x, "y": y, "w": 1 + (wide if n == "b" else 0), "h": 1})} for n, x, y in squares]
    component = {"dimension": dimension, "length_unit": "mm", "background": {"material": "good"}, "features": features,
                 "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 2, **({"zmin": 0, "zmax": 0.5} if three else {})}}
    if dimension == "2d":
        component["depth"] = "1 m"
    return {"openphysics": "0.3", "name": "corner", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"good": good, "poor": poor}, "mesh": {"element_size": f"{h} mm"}, "physics": {"p": entry},
            "study": study or {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def conductors(ratio):
    return [{"relative_permittivity": 1, "electrical_conductivity": f"{s!r} S/m"} for s in (1.0, 1.0 / ratio)]


def dielectrics(ratio):
    return [{"relative_permittivity": ratio}, {"relative_permittivity": 1}]


def harmonic(materials, hertz, dimension="2d", **more):
    kind = "em.electroquasistatic" + ("3d" if dimension == "3d" else "2d")
    ends = {"y0": "1 V", "y1": "0 V"} if dimension == "3d" else ENDS
    return checkerboard(materials, {"type": kind, "prescribed_electric_potential": ends,
                                    "frequency": {"unit": "Hz", "values": hertz}}, dimension, **more)


def transient(materials, tau, dimension="2d", **more):
    kind = "em.transient_electroquasistatic" + ("3d" if dimension == "3d" else "2d")
    ends = {"y0": "1 V", "y1": "0 V"} if dimension == "3d" else ENDS
    study = {"type": "transient", "time": {"unit": "s", "values": [tau * k for k in range(7)]}}
    return checkerboard(materials, {"type": kind, "prescribed_electric_potential": ends}, dimension, study=study, **more)


def duct(ratio, **more):
    return checkerboard([{**LIQUID, "electrical_conductivity": "3e6 S/m"}, {"electrical_conductivity": f"{3e6 / ratio!r} S/m"}],
                        {"type": "flow.mhd_duct2d", "magnetic_flux_density": ["0 T", "0.05 T"], "pressure_gradient": "1 Pa/m",
                         "solid_regions": ["c", "d"], "prescribed_electric_potential": {"bottom": "1 mV", "top": "0 V"}}, **more)


def heated_duct(ratio, **more):
    document = duct(ratio, **more)
    for material in document["materials"].values():
        material["thermal_conductivity"] = "50 W/(m K)"
    document["materials"]["good"]["volumetric_heat_capacity"] = "2.1e6 J/(m^3 K)"
    document["physics"]["p"].update({"type": "thermal.mhd_duct2d", "inward_heat_flux": {"right": "1e4 W/m^2"}, "flow_heat": False})
    return document


def secondary(ratio, **more):
    return checkerboard([{"electrical_conductivity": f"{s!r} S/m"} for s in (1.0, 1.0 / ratio)], {
        "type": "electrochemistry.secondary2d", "temperature": "298.15 K", "prescribed_electric_potential": {"top": "0 V"},
        "electrodes": {"bottom": {"exchange_current_density": "100 A/m^2", "electrode_potential": "0.1 V", "kinetics": "butler-volmer"}}}, **more)


def tertiary(ratio, **more):
    """A salt whose ions diffuse at different speeds, with a difference of concentration as well as of potential: 54 % of the current of
    the potential is carried against the diffusion."""
    ions = {name: {"charge_number": z, "diffusion_coefficient": f"{d} m^2/s"} for name, z, d in (("M", 1, 1e-9), ("A", -1, 3e-9))}
    bulk = {tag: {"concentration": {"M": c, "A": c}, "electric_potential": v}
            for tag, c, v in (("bottom", "100 mol/m^3", "20 mV"), ("top", "50 mol/m^3", "0 V"))}
    return checkerboard([{}, {}], {
        "type": "electrochemistry.tertiary2d", "temperature": "298.15 K", "transport": "nernst-planck", "species": ions,
        "eliminated_species": "A", "bulk": bulk,
        "porous_media": {n: {"porosity": 0.5, "effective_transport_factor": 1.0 if n in "ab" else 1.0 / ratio} for n in "abcd"}}, **more)


def porous(ratio, **more):
    """The solid of four porous electrodes between two collectors, in one electrolyte; the reaction is next to nothing."""
    return checkerboard([{"electrical_conductivity": "1 S/m"}] * 2, {
        "type": "electrochemistry.secondary2d", "temperature": "298.15 K", "prescribed_electric_potential": {"left": "0.05 V"},
        "prescribed_electrode_potential": {"bottom": "0.1 V", "top": "0 V"},
        "porous_electrodes": {n: {"specific_interfacial_area": "1 1/m", "electrical_conductivity": f"{100.0 if n in 'ab' else 100.0 / ratio!r} S/m",
                                  "reaction": {"exchange_current_density": "1e-3 A/m^2", "kinetics": "linear"}} for n in "abcd"}}, **more)


#: name: (document of a ratio, the ratio where all but a hundredth goes over the contact)
KINDS = {
    "conductors at a frequency": (lambda q, **k: harmonic(conductors(q), [1.0, 50.0], **k), 1e5),
    "dielectrics at a frequency": (lambda q, **k: harmonic(dielectrics(q), [1e6], **k), 1e5),
    "axisymmetric": (lambda q, **k: harmonic(conductors(q), [1.0], "axisymmetric", **k), 1e5),
    "3D at a frequency": (lambda q, **k: harmonic(conductors(q), [1.0], "3d", **k), 1e5),
    "conductors in time": (lambda q, **k: transient(conductors(q), 1e3 * E0, **k), 1e5),
    "dielectrics in time": (lambda q, **k: transient(dielectrics(q), 1.0, **k), 1e5),
    "3D in time": (lambda q, **k: transient(conductors(q), 1e3 * E0, "3d", **k), 1e5),
    "duct": (duct, 1e5),
    "heated duct": (heated_duct, 1e5),
    "secondary": (secondary, 1e5),
    "tertiary": (tertiary, 1e5),
    "porous solid": (porous, 1e5),
}


def solved(document):
    return run(Document.from_dict(copy.deepcopy(document)), verbose=False)


def told(result):
    return [d for d in result.doc.diagnostics if d.code == CODE]


@pytest.fixture
def judged(monkeypatch):
    """``[(share, what the worst node away from the terminals lacks of a balance, as a share of the largest terminal current, that
    current)]`` of every current that the judgement was asked about."""
    found, real = [], contact_without_area.Contacts.weight

    def weight(self, conductivity, density, terminals, **more):
        out = real(self, conductivity, density, terminals, **more)
        if out is None:                     # a step in which nothing flows
            return None
        brought = self.nodal(density)
        net = np.zeros(self.n, dtype=brought.dtype)
        np.add.at(net, self.cells, brought)
        current = max(abs(net[np.unique(nodes)].sum()) for nodes in terminals.values())
        for nodes in terminals.values():
            net[np.unique(nodes)] = 0
        found.append((out[0], abs(net).max() / current, current))
        return out
    monkeypatch.setattr(contact_without_area.Contacts, "weight", weight)
    return found


@pytest.mark.parametrize("kind", KINDS)
def test_the_current_between_two_electrodes_goes_over_the_corner_and_is_told(kind, judged):
    document, ratio = KINDS[kind]
    result = solved(document(ratio))
    (note,) = told(result)
    assert note.severity == "warning" and note.path.startswith("physics.p")
    place = "along an edge or at a point near (0.001, 0.001, " if "3D" in kind else "at a point near (0.001, 0.001) m"
    assert f"the conductors a and b meet only {place}" in note.message
    assert max(share for share, _lack, _current in judged) == pytest.approx(1.0, abs=0.01)
    # the whole current was handed over, with what diffuses, is induced or displaced; the solid's goes into the electrolyte a little
    assert max(lack for _share, lack, _current in judged) < (1e-3 if kind == "porous solid" else 1e-9)


@pytest.mark.parametrize("kind", KINDS)
def test_squares_that_overlap_or_a_pair_that_conducts_a_tenth_as_well_say_nothing(kind):
    document, ratio = KINDS[kind]
    assert not told(solved(document(ratio, wide=0.5)))
    assert not told(solved(document(10.0)))


def test_a_conductor_and_its_dielectric_part_at_the_modulus():
    """At 20 times the modulus of sigma - i omega eps the two do not part: 18 is silent and 22 told, a conductor among dielectrics."""
    omega = 2 * math.pi * 1e3
    for factor, warned in ((18.0, False), (22.0, True)):
        pair = [{"relative_permittivity": 1, "electrical_conductivity": f"{omega * E0 * math.sqrt(factor ** 2 - 1)!r} S/m"},
                {"relative_permittivity": 1}]
        assert len(told(solved(harmonic(pair, [1e3])))) == warned


def test_the_current_of_ions_holds_their_diffusion(judged):
    """In a salt the currents of the potential and of the diffusion balance each by itself, so only the total tells that both are in."""
    result = solved(tertiary(1e5))
    assert judged[0][2] == pytest.approx(abs(result.solved.inward_current_per_depth["bottom"]), rel=1e-9)


def test_what_is_kept_for_one_conductivity_is_not_used_for_another():
    """The two pairs of squares take turns as the good ones on one mesh: each answer is that of a fresh look."""
    result = solved(harmonic(conductors(1e5), [1.0]))
    mesh, contacts = result.mesh, contact_without_area.Contacts(result.mesh)
    good = np.isin(np.asarray(mesh.region_names)[np.asarray(mesh.regions)], ["a", "b"])
    p = np.asarray(mesh.nodes)
    terminals = {name: np.flatnonzero(abs(p[:, 1] - y) < 1e-9) for name, y in (("bottom", 0.0), ("top", 2e-3))}
    field = -np.asarray(result.solved[0].current_density) / np.where(good, 1.0, 1e-5)[:, None]
    for which in (good, ~good, good):
        sigma = np.where(which, 1.0, 1e-5)
        fresh, kept = (c.weight(sigma, sigma[:, None] * field, terminals) for c in (contact_without_area.Contacts(mesh), contacts))
        assert fresh[:3] == kept[:3] and np.array_equal(fresh[3], kept[3])
        one, two = (c._scales(which, {"bottom": 1.0, "top": 2.0}, terminals, None) for c in (contact_without_area.Contacts(mesh), contacts))
        assert np.array_equal(one, two)


def test_steps_too_short_for_the_conduction_say_nothing():
    """Two conductors apart by 1e5 with one permittivity, in steps of a thousandth of the better one's relaxation time: the displacement
    current passes everywhere alike."""
    assert not told(solved(transient(conductors(1e5), 1e-3 * E0)))


def test_the_worst_frequency_and_the_worst_step_are_named():
    """A conductor of 1e-6 S/m among dielectrics of its own permittivity: it stands out 30 times at 600 Hz, and in a step of
    0.26 ms, and far more at 10 Hz and in a longer step."""
    pair = [{"relative_permittivity": 1, "electrical_conductivity": "1e-6 S/m"}, {"relative_permittivity": 1}]
    (note,) = told(solved(harmonic(pair, [10.0, 600.0])))
    assert note.message.endswith("Of the frequencies it is worst at 10 Hz")
    document = transient(pair, 1.0)
    document["study"]["time"]["values"] = [0.0, 2.6e-4, 1e-2, 1.0003e-2]
    (note,) = told(solved(document))
    assert note.message.endswith("Of the instants looked at it is worst from 0.00026 to 0.01 s")


@pytest.mark.parametrize("on, most", [(range(17), None), (range(9, 15), None), (range(9, 15), 6)])
def test_a_voltage_that_is_on_between_the_instants_looked_at(on, most):
    """The checkerboard has an electrode of its own beside a bar that is fed all the time. Steps 9 to 14 are none of 0, 1, 2, 4, 8 and 16:
    the one in which an electrode moves its largest charge is looked at too, for each electrode, as the bar's and that of the return can be
    elsewhere: in step ``most`` the bar has ten times the voltage."""
    times = [float(k) for k in range(17)]
    document = transient(conductors(1e7), 1.0)
    document["study"]["time"]["values"] = times
    component = document["geometry"]["components"]["c"]
    component["domain"]["xmax"], component["background"]["material"] = 5, "poor"
    component["features"] += [{"name": f"bar{k}", "type": "rect", "x": 3.5, "y": k, "w": 1, "h": 1, "material": "good"} for k in (0, 1)]
    component["boundary_tags"] = [{"tag": tag, "select": {"boundary": {"between": [one, "exterior"]}}}
                                  for tag, one in (("fed", "a"), ("always", "bar0"), ("back", {"any": ["b", "bar1"]}))]
    document["physics"]["p"]["prescribed_electric_potential"] = {"back": "0 V", **{
        tag: {"waveform": "table", "time": {"unit": "s", "values": times}, "values": {"unit": "V", "values": volts}}
        for tag, volts in (("always", [10.0 if k == most else 1.0 for k in range(17)]), ("fed", [float(k in on) for k in range(17)]))}}
    (note,) = told(solved(document))
    assert "the conductors a and b" in note.message


@pytest.mark.parametrize("kind", ["axisymmetric", "3D at a frequency"])
def test_the_charge_of_a_terminal_is_what_all_cells_bring_to_its_nodes(kind):
    from simcase._contact_currents import _Largest
    result = solved(KINDS[kind][0](1e5))
    contacts, density = contact_without_area.Contacts(result.mesh), np.asarray(result.solved[0].current_density).real
    (name, (nodes, _volts)), *_ = result.solver_arguments["conductors"].items()
    net = np.bincount(contacts.cells.ravel(), contacts.nodal(density).ravel(), contacts.n)[np.unique(nodes)].sum()
    assert _Largest(contacts, {name: nodes}).see(1, 3.0, None, density) == pytest.approx(3.0 * abs(net), rel=1e-12)


def test_an_instant_that_moves_next_to_nothing_is_left_out(monkeypatch):
    """Step 1 moves a uniform current, a little of it over the corner; step 2 a thousandth of that, all of it over the corner."""
    from simcase._contact_currents import Steps
    result = solved(harmonic(conductors(1e5), [1.0]))
    mesh = result.mesh
    steps = Steps(mesh, {**result.solver_arguments, "time": [0.0, 1.0, 2.0]})
    corner = np.asarray(result.solved[0].current_density).real
    uniform = np.zeros_like(corner)
    uniform[:, 1] = corner[:, 1].mean()
    said = []
    monkeypatch.setattr(contact_without_area, "_tell", lambda doc, found, when: said.append(when))
    for size, worst in ((1e-3, "0 to 1 s"), (1.0, "1 to 2 s")):
        steps.found, steps.contacts, steps.largest = {}, None, None
        steps.watch(1, 1.0, uniform)
        steps.watch(2, 1.0, size * corner)
        steps.flag(result.doc, [0.0, 1.0, 2.0])
        assert said.pop().endswith(f"it is worst from {worst}")


def test_a_current_that_goes_round_in_a_duct_is_told(judged):
    """No electrode has a net current: the field drives it over the corner and back through the one electrode that joins both ends."""
    document = duct(1e5, h=0.25)
    entry = document["physics"]["p"]
    del entry["prescribed_electric_potential"]
    entry["floating_electrodes"] = [["bottom", "top"]]
    assert len(told(solved(document))) == 1
    assert 0.05 < judged[0][0] < 0.5                                            # of what goes round, most stays within a square


@pytest.mark.parametrize("bottom", [{}, {"wall_sheet_conductance": {"bottom": "3e3 S"}}])
def test_a_thin_wall_joins_what_meets_on_it(bottom):
    """Two triangles of liquid meet at a point of the bottom; a thin wall there carries the current from one to the other."""
    document = duct(1e5, h=0.25)
    component = document["geometry"]["components"]["c"]
    component["features"] = [{"name": "c", "type": "polygon", "material": "poor", "points": [[1, 0], [2, 1], [2, 2], [0, 2], [0, 1]]}]
    entry = document["physics"]["p"]
    entry.update({"solid_regions": ["c"], "prescribed_electric_potential": {"left": "1 mV", "right": "0 V"}})
    entry.update(bottom)
    assert len(told(solved(document))) == (not bottom)


def test_the_steps_of_an_electrochemical_history_that_are_looked_at(monkeypatch):
    """1, 2, 4 and the last, 7, and the long step 3, in which the terminals move their largest charge."""
    from simcase import _contact_currents
    document, seen, real = tertiary(1e5), [], _contact_currents._worst
    document["physics"]["p"]["initial_concentration"] = {"M": "100 mol/m^3", "A": "100 mol/m^3"}
    document["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1, 2, 102, 103, 104, 105, 106]}}
    monkeypatch.setattr(_contact_currents, "_worst",
                        lambda doc, contacts, cases, *rest: seen.append([c[0] for c in cases]) or real(doc, contacts, cases, *rest))
    (note,) = told(solved(document))
    assert seen == [[1, 2, 3, 4, 7]] and "Of the instants looked at it is worst at" in note.message


@pytest.mark.parametrize("kind", ["conductors at a frequency", "3D in time", "duct", "secondary"])
def test_accept_acknowledges_it_and_no_answer_moves(kind, monkeypatch):
    document, ratio = KINDS[kind]
    document = document(ratio)
    document["physics"]["p"]["accept"] = {CODE: "known"}
    result = solved(document)
    (note,) = told(result)
    assert note.acknowledged
    del document["physics"]["p"]["accept"]
    monkeypatch.setattr(contact_without_area.Contacts, "weight", lambda *a, **k: None)
    plain = solved(document)
    assert not told(plain)
    one, other = (getattr(r.solved, "electric_potential", None) if not isinstance(r.solved, (list, tuple)) else r.solved[0].electric_potential
                  for r in (result, plain))
    assert np.array_equal(one, other)
