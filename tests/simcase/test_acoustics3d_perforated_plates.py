# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``perforated_plates`` in ``acoustics.pressure3d`` documents: the gates D1 to D3 and D9 to D12 registered before the code was written.

References: the closed form of a plate before a cavity, the same plate in a planar document, and direct engine calls."""
import json
from pathlib import Path

import numpy as np
import pytest

from galerkin.acoustics3d import solve_acoustic_pressure_3d
from galerkin.kernels import cut_along_interfaces_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.porous_acoustics import JohnsonChampouxAllard
from porous_reference import Foam
from simcase import Document, build_thermal3d_mesh, run, solve_acoustics3d
from simcase import _perforated_plates as plates
from simcase import acoustics3d
from simcase.diagnostics import DocumentError
from test_acoustics_perforated_plates import AIR, by_hand, edited, in_tube, lined, solve

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
SOUND, MM = "physics.sound", 1e-3
PLATE, LAYERS = f"{SOUND}.perforated_plates.plate", "geometry.components.tube.features.0.layers"


def tube(changes=None):
    return edited(json.loads((EXAMPLES / "perforated_tube_3d.json").read_text(encoding="utf-8")), changes or {})


def foamed(contact, side=1, changes=None):
    """The tube with foam on one side of the plate."""
    foam = json.loads((EXAMPLES / "porous_impedance_tube.json").read_text(encoding="utf-8"))["materials"]["foam"]
    entry = {"model": "johnson_champoux_allard", "gas": "air", "ambient_temperature": "293.15 K"}
    return tube({"materials.foam": foam, "materials.air_behind": None, f"{LAYERS}.1.material": "foam", f"{SOUND}.porous_regions": {"foam": entry},
                 f"{PLATE}.between": ["air", "foam"][::side], f"{PLATE}.porous_contact": contact, f"{SOUND}.frequency.values": [500, 2000],
                 f"{PLATE}.hole_diameter": "0.5 mm", f"{PLATE}.open_area_ratio": 0.04, "mesh.element_size": "2 mm", **(changes or {})})


def codes(tree):
    result = solve(tree)
    return [(d.code, d.path) for d in result.doc.diagnostics if d.code.startswith("W-")]


def refused(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree).validate()
    return caught.value


# ---- D1 the document run is the engine call ------------------------------------------------------------------

def engine_call(result, tree, f, plate, **more):
    """The engine on the document's own mesh before the cut, tagged here."""
    mesh = build_thermal3d_mesh(Document.from_dict(tree))
    (pair, faces), = mesh.interfaces.items()
    whole = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names, tagged_faces=mesh.tagged_faces,
                   interior_faces={"holes": faces})
    return whole, solve_acoustic_pressure_3d(whole, frequency=f, mass_density=AIR.rho, speed_of_sound=AIR.c,
                                             outward_normal_velocity={"z0": -1e-3}, interior_impedances={"holes": plate}, **more)


@pytest.mark.parametrize("kind", ["tube", "foam"])
def test_d1_the_documents_are_direct_engine_calls(kind, tmp_path):
    foam = {"foam": JohnsonChampouxAllard(**Foam().arguments(AIR))}
    tree, plate, more = ((tube(), by_hand(3e-4, 5e-4, 0.01), {}) if kind == "tube" else
                         (foamed(True), by_hand(5e-4, 5e-4, 0.04, porous_contact=True), dict(porous_regions=foam)))
    result = solve(tree)
    for j, f in enumerate(result.frequency):
        whole, direct = engine_call(result, tree, float(f), plate, **more)
        assert direct.acoustic_pressure.tobytes() == result.acoustic_pressure[j].tobytes()
        assert direct.cells.tobytes() == result.mesh.tets.tobytes() and whole.nodes[direct.node_origin].tobytes() == result.mesh.nodes.tobytes()
        row = result.summary()["frequencies"][j]["perforated_plates"]["plate"]
        z = row["interior_transfer_impedance"]
        assert complex(z["re"], z["im"]) == direct.interior_transfer_impedance["holes"]
        assert row["interior_impedance_dissipation"] == {"value": direct.interior_impedance_dissipation["holes"], "unit": "W"}
        one, two = direct.interior_impedance_faces["holes"]
        jump = np.abs(direct.acoustic_pressure[one] - direct.acoustic_pressure[two]).max()
        assert row["hole_particle_velocity"]["value"] == pytest.approx(jump / abs(complex(z["re"], z["im"])) / plate.open_area_ratio, rel=1e-12)
        assert row["hole_particle_velocity_limit"]["value"] == plates.velocity_limit(
            {"hole_diameter": plate.hole_diameter, "plate_thickness": 5e-4, "open_area_ratio": plate.open_area_ratio, "hole_ends": "computed_sharp_edges",
             "porous_contact": None}, float(f), dict(mass_density=AIR.rho, dynamic_viscosity=AIR.eta))
    # D11: the saved files hold both sides of the plate
    result.save(tmp_path / "out")
    held = np.load(next((tmp_path / "out").glob("*.npz")))
    assert held["acoustic_pressure"].tobytes() == result.acoustic_pressure.tobytes()
    assert held["node_coordinates"].shape[0] == held["acoustic_pressure"].shape[1] == len(direct.node_origin) > whole.num_nodes
    assert sorted(result.mesh.tagged_faces) == sorted(whole.tagged_faces) and result.mesh.interior_faces == {}
    again = solve_acoustics3d(Document.from_dict(tree), build_thermal3d_mesh(Document.from_dict(tree)), verbose=False)
    assert again.acoustic_pressure.tobytes() == result.acoustic_pressure.tobytes()


# ---- D2, D3 the closed form and the planar document ----------------------------------------------------------

def test_d2_absorption_against_the_closed_form():
    off = {}
    for size in ("6 mm", "3 mm"):
        off[size] = []
        for row in solve(tube({"mesh.element_size": size})).summary()["frequencies"]:
            f = row["frequency"]["value"]
            expected, _ = in_tube(by_hand(3e-4, 5e-4, 0.01), f)
            off[size].append(abs(row["sound_absorption_coefficient"]["value"] / expected - 1))
    print({k: f"{max(v):.1e}" for k, v in off.items()})
    assert max(off["3 mm"]) <= 1e-2 and max(off["6 mm"]) >= 3 * max(off["3 mm"])


@pytest.mark.parametrize("contact", [True, False])
def test_d3_the_plate_of_a_planar_document(contact):
    flat = solve(lined({f"{SOUND}.frequency.values": [500, 2000], f"{SOUND}.perforated_plates.facing": {
        "hole_diameter": "0.5 mm", "plate_thickness": "0.5 mm", "open_area_ratio": 0.04, "hole_ends": "computed_sharp_edges", "porous_contact": contact}}))
    for side in (1, -1):
        solid = solve(foamed(contact, side))
        for a, b in zip(flat.summary()["frequencies"], solid.summary()["frequencies"]):
            za, zb = (complex(r["re"], r["im"]) for r in (a["perforated_plates"]["facing"]["interior_transfer_impedance"],
                                                         b["perforated_plates"]["plate"]["interior_transfer_impedance"]))
            assert abs(za / zb - 1) <= 1e-12


# ---- D9 units ---------------------------------------------------------------------------------------------------

def test_d9_metres_and_a_given_spacing():
    given = solve(tube({f"{PLATE}.hole_diameter": "300 um", f"{PLATE}.plate_thickness": "0.0005 m", f"{PLATE}.open_area_ratio": None,
                        f"{PLATE}.hole_spacing": f"{float(0.3 * np.sqrt(np.pi / 4 / 0.01))!r} mm", f"{PLATE}.hole_pattern": "square"}))
    np.testing.assert_allclose(given.acoustic_pressure, solve(tube()).acoustic_pressure, rtol=1e-10)


# ---- D10 refusals and warnings ----------------------------------------------------------------------------------

@pytest.mark.parametrize("changes,code,path,text", [
    ({f"{PLATE}.between": None}, "E-KEY-MISSING", f"{PLATE}.between", ""),
    ({f"{PLATE}.between": ["air"]}, "E-CONTRACT", f"{PLATE}.between", "two different regions"),
    ({f"{PLATE}.between": ["air", "air"]}, "E-CONTRACT", f"{PLATE}.between", "second material record"),
    ({f"{PLATE}.between": ["air", "water"]}, "E-SELECTION-UNKNOWN", f"{PLATE}.between", "'water' is not a region"),
    ({f"{SOUND}.perforated_plates.other": {"between": ["air_behind", "air"], "hole_diameter": "1 mm", "plate_thickness": "1 mm", "open_area_ratio": 0.02,
                                           "hole_ends": "computed_sharp_edges"}}, "E-CONTRACT", f"{SOUND}.perforated_plates.other.between", "one plate or screen lies at one place"),
    ({"materials.air.dynamic_viscosity": None}, "E-PROPERTY-MISSING", "materials.air.dynamic_viscosity", "holes of plate 'plate'"),
    ({"materials.air_behind.mass_density": "1.3 kg/m^3"}, "E-CONTRACT", f"{PLATE}.between", "differ in mass_density"),
    ({f"{PLATE}.porous_contact": True}, "E-CONTRACT", f"{PLATE}.porous_contact", "no porous region"),
    ({f"{PLATE}.open_area_ratio": 0.081}, "E-DOMAIN", f"{PLATE}.open_area_ratio", "checked up to 0.08"),
    ({f"{SOUND}.narrow_ducts": {"air": {"cross_section": "circle", "radius": "1 mm", "ambient_temperature": "293.15 K"}}}, "E-CONTRACT", f"{PLATE}.between",
     "narrow_ducts"),
])
def test_d10_refusals(changes, code, path, text):
    found = refused(tube(changes))
    assert (found.code, found.path) == (code, path) and text in str(found)


def test_d10_more_refusals():
    found = refused(edited(foamed(True), {f"{PLATE}.porous_contact": None}))
    assert (found.code, found.path) == ("E-KEY-MISSING", f"{PLATE}.porous_contact")
    found = refused(edited(json.loads((EXAMPLES / "perforated_absorber.json").read_text(encoding="utf-8")), {f"{PLATE}.between": ["cavity", "background"]}))
    assert (found.code, found.path) == ("E-CONTRACT", f"{PLATE}.between") and "belongs to acoustics.pressure3d" in str(found)
    modes = json.loads((EXAMPLES / "acoustic_box_modes.json").read_text(encoding="utf-8"))
    (name,) = modes["physics"]
    modes["physics"][name]["perforated_plates"] = {}
    assert refused(modes).path == f"physics.{name}.perforated_plates"
    # layers apart: the regions exist and do not touch
    apart = tube({f"{LAYERS}.1.thickness": 25, "materials.air_between": tube()["materials"]["air"]})
    apart["geometry"]["components"]["tube"]["features"][0]["layers"].insert(1, {"name": "between", "thickness": 25, "material": "air_between"})
    with pytest.raises(DocumentError, match="share no face") as caught:
        solve(apart)
    assert (caught.value.code, caught.value.path) == ("E-SELECTION-UNKNOWN", f"{PLATE}.between")


def test_d10_the_doubled_nodes_count(monkeypatch):
    doc = Document.from_dict(tube({"mesh.element_size": "6 mm"}))
    built = build_thermal3d_mesh(doc)
    nodes = built.num_nodes
    both = solve(tube({"mesh.element_size": "6 mm"})).mesh.num_nodes
    assert both == nodes + 13
    monkeypatch.setattr(acoustics3d, "MAXIMUM_UNKNOWNS", both)
    acoustics3d.check_acoustics3d(doc, built)
    monkeypatch.setattr(acoustics3d, "MAXIMUM_UNKNOWNS", both - 1)
    for call in (acoustics3d.check_acoustics3d, solve_acoustics3d):
        with pytest.raises(DocumentError) as caught:
            call(doc, built)
        assert caught.value.code == "E-MESH-COUNT" and f"{both:,} nodes" in str(caught.value)


def test_d10_warnings_and_their_acceptance():
    level, reach = ("W-PERFORATED-PLATE-LEVEL", PLATE), ("W-PERFORATED-PLATE-RANGE", PLATE)
    base = {"mesh.element_size": "6 mm"}
    assert codes(tube(base)) == []
    # 0.0657 m/s per mm/s at 250 Hz against a limit of 0.958
    row = solve(tube(base)).summary()["frequencies"]
    most = min(r["perforated_plates"]["plate"]["hole_particle_velocity_limit"]["value"] / r["perforated_plates"]["plate"]["hole_particle_velocity"]["value"]
               for r in row)
    for factor, told in ((0.999, []), (1.001, [level])):
        assert codes(tube({**base, f"{SOUND}.outward_normal_velocity.z0": f"{-most * factor!r} mm/s"})) == told
    # three spacings of 2.659 mm across: 7.976 mm
    for width, told in ((7.98, []), (7.97, [reach])):
        assert codes(tube({**base, "geometry.components.tube.domain.xmax": width, "geometry.components.tube.domain.ymax": width})) == told
    kept = solve(tube({**base, "geometry.components.tube.domain.xmax": 7.9, "geometry.components.tube.domain.ymax": 7.9,
                       f"{PLATE}.accept": {"W-PERFORATED-PLATE-RANGE": "a sample"}}))
    assert {d.code: d.acknowledged for d in kept.doc.diagnostics if d.severity == "warning"} == {"W-PERFORATED-PLATE-RANGE": "a sample"}


# ---- D12 a plate that ends in the gas ---------------------------------------------------------------------------

def three_regions(second):
    """A box of 40 mm: region one below 20 mm; above it region two where x < ``second``, else region three."""
    box = box_mesh(*(40 * MM,) * 3, 4, 4, 4)
    c = box.nodes[box.tets].mean(axis=1)
    regions = np.where(c[:, 2] < 20 * MM, 0, np.where(c[:, 0] < second, 1, 2))
    faces, count = box.faces()
    level = np.isclose(box.nodes[faces][:, :, 2], 20 * MM).all(axis=1) & (count == 2)
    x = box.nodes[faces].mean(axis=1)[:, 0]
    return Mesh3D(box.nodes, box.tets, regions=regions, region_names=["one", "two", "three"], tagged_faces=box.tagged_faces,
                  interfaces={("one", "two"): faces[level & (x < second)], ("one", "three"): faces[level & (x > second)]})


def test_d12_a_rim_in_the_gas():
    entry = {"hole_diameter": 3e-4, "plate_thickness": 5e-4, "open_area_ratio": 0.01, "hole_ends": "computed_sharp_edges"}
    left, right = {**entry, "between": ["two", "one"]}, {**entry, "between": ["one", "three"]}

    def told(second, **given):
        doc, p = Document.from_dict(tube()), {"perforated_plates": given}
        doc.validate()
        before = len(doc.diagnostics)
        mesh = plates.tagged3d(three_regions(second), p, SOUND)
        plates.check_shape3d(doc, mesh, p, SOUND)
        return [(d.code, d.path) for d in doc.diagnostics[before:]], mesh, doc
    rim = lambda name: ("W-PERFORATED-PLATE-RIM", f"{SOUND}.perforated_plates.{name}")
    found, _mesh, doc = told(20 * MM, left=left)
    assert found == [rim("left")] and "40 mm of its rim" in str(doc.diagnostics[-1].message)
    assert told(41 * MM, left=left)[0] == []                                                      # from wall to wall
    found, mesh, _doc = told(20 * MM, left=left, right=right)                                     # two plates that meet
    assert found == []
    cut = cut_along_interfaces_3d(mesh, None, ["plate:left", "plate:right"], "test")
    assert cut.linear.num_nodes == mesh.num_nodes + 25


def test_the_summary_repeats_the_plate():
    result = solve(tube({"mesh.element_size": "6 mm"}))
    said = result.summary()["perforated_plates"]["plate"]
    assert said["between"] == ["air", "air_behind"] and said["open_area_ratio"]["value"] == 0.01 and said["hole_pattern"] == "square"
    assert "perforated plates plate" in "\n".join(result.log)
