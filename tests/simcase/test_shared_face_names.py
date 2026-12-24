# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One face under two names: the mesh's own tag (``z0``) and the name a document gives it (``domain.z0``, a selection).

A solver mesh tags every outer face once, so a named face has to leave the tag that held it. Registered before the
fix (2026-12-23):

- N1: a boundary named by the mesh tag, by ``domain.*`` and by a selection gives the same numbers, difference 0, for
  convection, heat flux and prescribed temperature at element_order 1 and 2 (order 2 refused the last two names).
- N3: a surface charge on part of a face with a traction leaves the traction whole: the support reaction is minus the
  traction times its area, and the fields are the sum of the two loads alone, both within 1e-9 (that part's traction was dropped).
- N4: two names that give one face two values are refused with E-CONTRACT at the second name's path.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, run  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
STEEL = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "linear_expansion_coefficient": "12 ppm/K",
         "thermal_conductivity": "10 W/(m K)", "source": "test"}
FILM = {"heat_transfer_coefficient": "100 W/(m^2 K)", "ambient_temperature": "300 K"}
NAMES = {"tag": ("x0", "x1", "z0", "z1"), "domain": ("domain.x0", "domain.x1", "domain.z0", "domain.z1"),
         "selection": ("west", "east", "floor", "roof")}


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def block(entry, material=STEEL):
    """A 2 x 1 x 1 mm block at 0.5 mm; ``ends`` is its z1 (2 mm^2) and x1 (1 mm^2) faces."""
    data = example("buckling_column")
    pick = {"west": "domain.x0", "east": "domain.x1", "floor": "domain.z0", "roof": "domain.z1",
            "ends": {"any": ["domain.z1", "domain.x1"]}}
    data["geometry"]["components"] = {"block": {
        "dimension": "3d", "length_unit": "mm", "background": {"material": "m"}, "features": [],
        "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
        "selections": {name: {"boundary": chosen} for name, chosen in pick.items()}}}
    data["materials"], data["physics"], data["mesh"] = {"m": material}, {"p": entry}, {"element_size": "0.5 mm"}
    return data


def solve(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def same_arrays(results):
    first, *others = [r.arrays() for r in results]
    assert first
    for other in others:
        assert first.keys() == other.keys()
        for key in first:
            assert np.array_equal(np.asarray(first[key]), np.asarray(other[key])), key


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("condition", ["convection", "inward_heat_flux", "prescribed_temperature"])
def test_n1_a_thermoelastic_face_has_one_result_under_its_three_names(condition, order):
    results = []
    for west, east, floor, _roof in NAMES.values():
        entry = {"type": "mechanics.thermoelastic3d", "element_order": order, "stress_free_temperature": "300 K",
                 "supports": {east: "fixed"}, "prescribed_temperature": {west: "400 K"}}
        if condition == "prescribed_temperature":
            entry[condition][east] = "300 K"
        else:
            entry[condition] = {floor: FILM if condition == "convection" else "1000 W/m^2"}
        results.append(solve(block(entry)))
    same_arrays(results)


@pytest.mark.parametrize("order", [1, 2])
def test_n1_the_heat_of_a_buckling_prestress_has_one_result_under_its_three_names(order):
    same_arrays([solve(block({
        "type": "mechanics.buckling3d", "element_order": order, "supports": {west: "fixed"}, "mode_count": 1,
        "gauge_pressure": {east: "100 MPa"}, "stress_free_temperature": "300 K",
        "prescribed_temperature": {west: "301 K"}, "convection": {floor: FILM},
        "inward_heat_flux": {roof: "100 W/m^2"}})) for west, east, floor, roof in NAMES.values()])


def piezo(traction=None, charge=None):
    material = next(iter(example("piezoelectric_bimorph")["materials"].values()))
    entry = {"type": "piezoelectric.static3d", "supports": {"x0": "fixed"}, "electric_potential": {"z0": "0 V"}}
    if traction:
        entry["traction"] = {traction: ["1 kPa", "0 Pa", "0 Pa"]}
    if charge:
        entry["surface_charge_density"] = {name: "1e-6 C/m^2" for name in charge}
    return block(entry, material)


@pytest.mark.parametrize("traction, charge, area", [
    ("ends", ["roof"], 3e-6), ("ends", ["z1"], 3e-6), ("ends", ["roof", "x1"], 3e-6), ("ends", ["ends"], 3e-6),
    ("z1", ["ends"], 2e-6), ("domain.z1", ["roof"], 2e-6), ("z1", ["domain.z1"], 2e-6)])
def test_n3_a_surface_charge_leaves_the_traction_of_its_faces_whole(traction, charge, area):
    both, pulled, charged = (solve(piezo(*loads)) for loads in ((traction, charge), (traction, None), (None, charge)))
    fields = [r.arrays() for r in (both, pulled, charged)]
    force = np.asarray(fields[0]["reaction_force"]).sum(axis=0)
    assert np.abs(force - [-1e3 * area, 0, 0]).max() <= 1e-9 * 1e3 * area
    for key in ("displacement", "electric_potential", "stress"):
        whole, a, b = (np.asarray(f[key]) for f in fields)
        assert np.abs(whole - a - b).max() <= 1e-9 * max(np.abs(a).max(), np.abs(b).max()), key


def driven(ports, absorbing):
    data = example("em_driven3d_dielectric_slab")
    data["physics"]["guide"].update(ports=ports, absorbing=absorbing)
    return data


@pytest.mark.parametrize("data, path, words", [
    (piezo(None, ["ends", "roof"]), "physics.p.surface_charge_density.roof", "'roof' shares mesh faces with 'ends'"),
    (piezo("ends", ["z1", "roof"]), "physics.p.surface_charge_density.roof", "'roof' shares mesh faces with 'z1'"),
    (driven(["port_in", "z0"], []), "physics.guide.ports[1]", "'z0' shares mesh faces with 'port_in'"),
    (driven(["port_in", "z1"], ["port_out"]), "physics.guide.absorbing[0]",
     "'port_out' shares mesh faces with 'z1'")])
def test_n4_one_face_with_two_values_is_refused(data, path, words):
    with pytest.raises(DocumentError) as caught:
        solve(data)
    assert (caught.value.code, caught.value.path) == ("E-CONTRACT", path)
    assert words in str(caught.value)


@pytest.mark.parametrize("first, second", [("roof", "ends"), ("z1", "roof"), ("ends", "z1")])
def test_names_that_share_a_face_of_a_driven_piezoelectric_body_are_refused_with_the_way_out(first, second):
    data = piezo(first, [second])
    material = data["materials"]["m"]
    material["mass_density"] = "7500 kg/m^3"
    data["physics"]["p"].update(type="piezoelectric.harmonic3d", frequency="1 kHz")
    with pytest.raises(DocumentError) as caught:
        solve(data)
    assert caught.value.code == "E-CONTRACT"
    words = str(caught.value)
    assert first in words and second in words and "name the shared faces by one boundary" in words
    assert "tagged more than once" not in words
