# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Imported STEP files taken through import, replay, mesh and solve, against closed forms.

The files were written by truck-modeling 0.6.0 and truck-stepio 0.3.0 (Apache-2.0), a kernel independent of the
CAD worker's. They name no solid, state no AP schema the reader knows and write the tube's walls as surfaces of
revolution. The bounds were fixed before the first run: those of the drawn cases TE4 and EL5 of the structure
corpus at the same element size over thickness.

The tests need the CAD worker and the compiled mesher; without them they are skipped, not passed.
"""
from pathlib import Path

import numpy as np
import pytest

from simcase.studio import cad_replay, cad_study

import cad_worker
from test_cad_structure_runner import Jobs, Record

HERE = Path(__file__).parent
STEP = HERE / "data" / "cad_step"
PACKAGE = HERE.parents[1] / "examples" / "simcase" / "chip_package_quarter.step"
STUDY = "study99"


@pytest.fixture
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


class Imported:
    """A document holding every solid of a STEP file, its bodies named in the listing's order."""

    def __init__(self, path, names):
        text = path.read_bytes().decode("utf-8")
        listing = cad_replay.step_list(path.name, text)
        assert listing["ok"] and [s["closed"] for s in listing["solids"]] == [True] * len(names), listing
        sha256, size = cad_replay.text_digest(text)
        self.body = {name: f"body{i}" for i, name in enumerate(names)}
        self.doc = {"format": "openphysics-cad", "version": 15, "name": path.stem, "unit": "mm", "next_id": 100,
                    "files": [dict(id="file90", name=path.name, sha256=sha256, bytes=size, text=text)], "workplanes": [],
                    "commands": [dict(op="import", id=f"import{i}", file="file90", body=f"body{i}", item=s["item"],
                                      occurrence=s["occurrence"]) for i, s in enumerate(listing["solids"])],
                    "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}
        reply = cad_replay.replay(self.doc)
        assert reply["ok"], reply
        self.tables = {b["id"]: b["face_table"] for b in (reply.get("solid") or reply)["bodies"]}

    def material(self, name, source=None, **props):
        mid = f"mat{len(self.doc['materials'])}"
        self.doc["materials"].append(dict(id=mid, name=mid, **props))
        self.doc["bodies"].append(dict(body=self.body[name], material=mid, **({"heat_source_density": source} if source else {})))

    def faces(self, name, pick):
        out = [f["reference"] for f in self.tables[self.body[name]] if pick(f)]
        assert out
        return out

    def plane(self, names, axis, value):
        return [r for n in names for r in self.faces(
            n, lambda f: f["surface"] == "plane" and abs(f["centroid_mm"][axis] - value) < 1e-9)]

    def condition(self, kind, faces, **values):
        self.doc["conditions"].append(dict(id=f"bc{len(self.doc['conditions'])}", kind=kind, **values, faces=faces, unresolved=[]))

    def run(self, h_mm, **study):
        doc = dict(self.doc, studies=[dict(id=STUDY, name="Study", **study)])
        reply = cad_study.run(doc, STUDY, h_mm, None, jobs=Jobs())
        assert reply.get("ok"), {k: reply.get(k) for k in ("code", "params", "refused")}
        return Record(reply["record"], doc)


def test_an_imported_two_layer_strip_bends_as_timoshenko_says(native):
    """Quarter strip, 20 x 2.5 mm, two 1 mm layers, 150 K below its stress-free temperature; a soft post under the
    centre holds z. Timoshenko's end deflection is 0.232500 mm; at h 0.25 mm the P1 result is 4 % low."""
    m = Imported(STEP / "truck_two_layer_strip.step", ["post", "lower", "upper"])
    layers = ("lower", "upper")
    for name, young, alpha in (("post", 1e8, 15e-6), ("lower", 130e9, 2.6e-6), ("upper", 26e9, 15e-6)):
        m.material(name, thermal_conductivity=100.0, density=2000.0, specific_heat=900.0, young_modulus=young,
                   poisson_ratio=0.25, thermal_expansion=alpha)
    end, root = m.plane(layers, 0, 20.0), m.plane(layers, 0, 0.0)
    m.condition("fixed_temperature", end, kelvin=298.15)
    m.condition("symmetry", root)
    m.condition("symmetry", m.plane(layers, 1, 0.0))
    m.condition("displacement", m.plane(["post"], 2, -0.2), dz=0)
    rec = m.run(0.25, kind="thermo_structural", reference_kelvin=448.15)
    # equal layers t = 1 mm: kappa = 24 (a2 - a1) dT / (h (14 + n + 1/n)), n = E1/E2 = 5, h = 2 mm
    kappa = 24 * (15e-6 - 2.6e-6) * 150.0 / (2e-3 * (14 + 5 + 1 / 5))
    target = kappa * 0.02 ** 2 / 2
    assert target == pytest.approx(0.2325e-3, rel=1e-12)
    deflection = rec.face_mean(end)[2] - rec.face_mean(root)[2]
    assert abs(deflection - target) <= 0.0533 * target


def test_an_imported_tube_under_pressure_meets_lame(native):
    """A quarter tube (radii 10 and 15 mm, 8 mm long, open ends) under 100 MPa: u_r(a) = 0.0145 mm."""
    m = Imported(STEP / "truck_quarter_tube.step", ["tube"])
    m.material("tube", thermal_conductivity=10.0, density=2000.0, specific_heat=900.0, young_modulus=200e9, poisson_ratio=0.3)
    for axis in range(3):
        m.condition("symmetry", m.plane(["tube"], axis, 0.0))
    bore = m.faces("tube", lambda f: f["surface"] != "plane" and np.hypot(*f["centroid_mm"][:2]) < 11)
    m.condition("pressure", bore, pa=100e6)
    rec = m.run(0.5, kind="structural")
    r = np.hypot(rec.nodes[:, 0], rec.nodes[:, 1])
    ur = (rec.u[:, 0] * rec.nodes[:, 0] + rec.u[:, 1] * rec.nodes[:, 1]) / r
    a, b, p, young, nu = 0.010, 0.015, 100e6, 200e9, 0.3
    c = p * a * a / (b * b - a * a)
    exact = ((1 - nu) * c * r + (1 + nu) * c * b * b / r) / young
    at_bore = 0.0145e-3
    assert abs(ur[rec.face_nodes(bore)].mean() - at_bore) <= 0.00301 * at_bore
    assert np.abs(ur - exact).max() <= 0.00623 * at_bore


def test_the_example_package_solves_with_its_heat_and_forces_balanced(native):
    """The package of the imported part guide at its first element size: all 2 W / 4 of the quarter leaves through the
    two cooled faces, and the post under the centre, the only support along z, carries nothing."""
    m = Imported(PACKAGE, ["post", "substrate", "attach", "die", "mould"])
    layers = ("substrate", "attach", "die", "mould")
    for name, k, young, nu, alpha in (("post", 0.01, 1e8, 0.25, 15e-6), ("substrate", 15.0, 26e9, 0.25, 15e-6),
                                      ("attach", 1.5, 3e9, 0.35, 60e-6), ("die", 130.0, 130e9, 0.28, 2.8e-6),
                                      ("mould", 0.9, 20e9, 0.30, 10e-6)):
        m.material(name, source=2.0 / (8 * 8 * 0.3e-9) if name == "die" else None, thermal_conductivity=k, density=2000.0,
                   specific_heat=900.0, young_modulus=young, poisson_ratio=nu, thermal_expansion=alpha)
    m.condition("convection", m.plane(["mould"], 2, 1.6), coefficient=50.0, ambient_kelvin=298.15)
    m.condition("convection", m.plane(["substrate"], 2, 0.0), coefficient=800.0, ambient_kelvin=298.15)
    for axis in (0, 1):
        m.condition("symmetry", m.plane(layers, axis, 0.0))
    m.condition("displacement", m.plane(["post"], 2, -0.2), dz=0)
    rec = m.run(0.5, kind="thermo_structural", reference_kelvin=448.15)
    assert sum(rec.heat["conditions_w"].values()) == pytest.approx(0.5, rel=1e-9)
    assert abs(rec.structure["reactions_n"]["bc4"][2]) <= 1e-9 * rec.structure["thermal_force_n"]
