# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONTACT-WITHOUT-AREA`` where a conductor meets a terminal along an edge or at a point only (electric_steady3d.md): the terminal
lies on a neighbour that conducts more than 20 times less, and the elements let the good conductor draw from its end.

Two blocks of 1 mm one on the other, ``low`` with the terminal on its left side and ``high``, whose left side is free. The
current must go through ``low`` into ``high``, and with ``high`` much better it goes in over the corner instead."""
import copy

import numpy as np
import pytest

from simcase import Document, contact_without_area, run

CODE = contact_without_area.CODE
GOOD = 1e6


def blocks(ratio, kind="electric.steady2d", hot="low", h=0.25, potentials=True, **entry):
    """``low`` conducts ``ratio`` times less than ``high``; the other terminal is the right side of ``high``."""
    three = not kind.endswith("2d")
    size = {"zmin": 0, "zmax": 0.5} if three else {}
    left, right = (".x0", ".x1") if three else (".left", ".right")
    shape = lambda name, y: {"name": name, "material": name, **(
        {"type": "box", "xmin": 0, "xmax": 1, "ymin": y, "ymax": y + 1, **size} if three else {"type": "rect", "x": 0, "y": y, "w": 1, "h": 1})}
    component = {"dimension": "3d" if three else "2d", "length_unit": "mm", "background": {"material": "low"}, "features": [shape("low", 0), shape("high", 1)],
                 "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 2, **size},
                 "selections": {"hot": {"boundary": {"provenance": hot + left}}, "cold": {"boundary": {"provenance": "high" + right}}}}
    if not three:
        component["depth"] = "1 mm"
    fixed = {"hot": "1 mV", "cold": "0 V"} if potentials else {"cold": "0 V"}
    return {"openphysics": "0.3", "name": "terminal", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {name: {"electrical_conductivity": f"{sigma!r} S/m"} for name, sigma in (("low", GOOD / ratio), ("high", GOOD))},
            "mesh": {"element_size": f"{h} mm"}, "physics": {"p": {"type": kind, "prescribed_electric_potential": fixed, **entry}}}


def told(document):
    result = run(Document.from_dict(copy.deepcopy(document)), verbose=False)
    return [d for d in result.doc.diagnostics if d.code == CODE], result


@pytest.mark.parametrize("kind, side, how", [("electric.steady2d", "side", "at a point"), ("electric.steady3d", "face", "along an edge or at a point")])
def test_a_conductor_at_the_end_of_a_terminal_is_told(kind, side, how):
    (note,), _ = told(blocks(1e3, kind))
    for words in (f"the conductor high and the boundary hot meet only {how} near (0, 0.001", "do not use the currents",
                  f"Let the boundary take a {side} of the conductor there, or end before it"):
        assert words in note.message
    # with a side of its own there the same conductor draws through it, and below 20 times the two are one conductor
    assert not told(blocks(1e3, kind, hot="high"))[0]
    assert not told(blocks(10, kind))[0]


def test_what_is_told_is_what_the_current_loses_when_the_corner_is_parted():
    """The corner node gets a copy for the good conductor, which is not held: the current that is left is that through ``low``."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    document = blocks(1e3)
    seen, real = [], contact_without_area.Contacts.weight
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(contact_without_area.Contacts, "weight", lambda *a, **k: seen.append((a, real(*a, **k))) or seen[-1][1])
        told(document)
    (contacts, sigma, _density, terminals), found = seen[0]
    x, cells = np.asarray(contacts.mesh.nodes), np.asarray(contacts.mesh.triangles).astype(int)

    def current(x, cells, hot, cold):
        edge = x[cells[:, [2, 0, 1]]] - x[cells[:, [1, 2, 0]]]
        area = np.abs(edge[:, 0, 0] * edge[:, 1, 1] - edge[:, 0, 1] * edge[:, 1, 0]) / 2
        local = np.einsum("tad,tbd->tab", edge, edge) * (sigma / (4 * area))[:, None, None]
        K = coo_matrix((local.ravel(), (np.repeat(cells, 3, axis=1).ravel(), np.tile(cells, (1, 3)).ravel())), shape=(len(x), len(x))).tocsr()
        v = np.zeros(len(x))
        v[hot] = 1e-3
        free = np.setdiff1d(np.arange(len(x)), np.concatenate([hot, cold]))
        v[free] = spsolve(K[free][:, free], -(K[free] @ v))
        return (K @ v)[hot].sum()
    hot, cold = (np.unique(terminals[name]) for name in ("hot", "cold"))
    whole = current(x, cells, hot, cold)
    corner = int(np.flatnonzero(np.hypot(x[:, 0], x[:, 1] - 1e-3) < 1e-12)[0])
    good = sigma > GOOD / 2
    parted = cells.copy()
    parted[good & (cells == corner).any(axis=1)] = np.where(cells == corner, len(x), cells)[good & (cells == corner).any(axis=1)]
    through = current(np.vstack([x, x[corner]]), parted, hot, cold)
    share, one, other, at, name = found
    assert (one, other, name) == ("high", "high", "hot") and at == pytest.approx([0, 1e-3], abs=1e-12)
    assert share > 0.9 and 1 - through / whole == pytest.approx(share, abs=0.02)


@pytest.mark.parametrize("kind, entry, materials", [
    ("electric.steady2d", dict(potentials=False, inward_current_density={"hot": "1e3 A/m^2"}), {}),
    ("joule.temperature2d", dict(prescribed_temperature={"hot": "300 K"}, initial_temperature="300 K", iteration={"temperature_tolerance": "1e-6 K"}),
     {"thermal_conductivity": "50 W/(m K)"}),
    ("joule.transient3d", dict(prescribed_temperature={"hot": "300 K"}, initial_temperature="300 K", iteration={"temperature_tolerance": "1e-6 K"}),
     {"thermal_conductivity": "50 W/(m K)", "volumetric_heat_capacity": "2e6 J/(m^3 K)"}),
    ("thermoelectric.steady3d", dict(prescribed_temperature={"hot": "300 K", "cold": "300 K"}, initial_temperature="300 K",
                                     iteration={"temperature_tolerance": "1e-6 K"}),
     {"thermal_conductivity": "50 W/(m K)", "seebeck_coefficient": "1e-6 V/K"}),
    ("electrochemistry.secondary2d", dict(temperature="298.15 K"), {}),
    ("em.electroquasistatic2d", dict(frequency={"unit": "Hz", "values": [50]}), {"relative_permittivity": 1}),
    ("em.transient_electroquasistatic2d", {}, {"relative_permittivity": 1})])
def test_every_way_a_document_asks_looks_at_its_terminals(kind, entry, materials):
    document = blocks(1e3, kind, **entry)
    for name, material in document["materials"].items():
        material.update(materials)
        if kind == "joule.temperature2d":
            sigma = material["electrical_conductivity"]
            material["electrical_conductivity"] = {"model": "linear_resistivity", "reference_conductivity": sigma, "reference_temperature": "300 K",
                                                   "resistivity_temperature_coefficient": "4e-3 1/K", "valid": {"temperature": ["250 K", "900 K"]}}
    if "transient" in kind:
        document["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1, 2]}}
    (note,), _ = told(document)
    assert "the conductor high and the boundary hot meet only" in note.message


def test_of_a_terminal_and_a_conductor_that_which_passes_more_is_named():
    """All the current goes from ``high`` over the far corner to ``last``, and a little less of it from the terminal to ``high``."""
    document = blocks(1e3)
    component = document["geometry"]["components"]["c"]
    component["domain"].update(xmax=2, ymax=3)
    component["background"]["material"] = "none"
    component["features"].append({"type": "rect", "name": "last", "material": "high", "x": 1, "y": 2, "w": 1, "h": 1})
    component["selections"]["cold"] = {"boundary": {"provenance": "last.right"}}
    document["materials"]["none"] = {"electrical_conductivity": "1e-6 S/m"}
    (note,), _ = told(document)
    assert note.message.startswith("the conductors high and last meet only at a point near (0.001, 0.002) m")


def test_a_side_between_two_terminals_is_a_side_on_one():
    """Two triangles of one conductor, the corner of the first belonging to the other terminal: both have a side on a terminal."""
    from types import SimpleNamespace
    mesh = SimpleNamespace(nodes=np.array([[0, 0], [1, 0], [2, 0], [0, 1.0], [2, 1]]), num_nodes=5, region_names=["a", "b"],
                           triangles=np.array([[0, 1, 3], [1, 2, 4]]), regions=np.array([0, 1]))
    contacts = contact_without_area.Contacts(mesh)
    (level, *_), ends = contacts.levels(np.ones(2)), {"one": [0, 1], "two": [2]}
    assert not len(contacts._bare(level, ends)[2])
    assert contacts._bare(level, {"one": [1]})[3].tolist() == [1, 1] and contacts.none(np.ones(2), ends) is contacts.none(np.ones(2))
    assert not len(contacts._bare(level, {"one": [1]}, skip=[1])[2])
    # a side between two cells of a conductor is no side on the terminal that holds its ends
    pair = contact_without_area.Contacts(SimpleNamespace(nodes=mesh.nodes[[0, 1, 3, 4]], num_nodes=4, region_names=["a"],
                                                         triangles=np.array([[0, 1, 2], [0, 1, 3]]), regions=np.zeros(2, dtype=int)))
    assert pair._bare(pair.levels(np.ones(2))[0], {"one": [0, 1]})[3].tolist() == [0, 1]
