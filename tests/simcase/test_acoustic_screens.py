# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``acoustic_screens`` in ``acoustics.thermoviscous2d`` and ``acoustics.pressure3d`` documents: the gates D1, D4 and D7 to D11 registered
before the code was written.

The reference is the motion of the screen itself, solved as numbers: the pressure difference moves its mass and drives gas through it."""
import json
from pathlib import Path

import numpy as np
import pytest

from galerkin.acoustics3d import solve_acoustic_pressure_3d
from galerkin.mesh import Mesh
from galerkin.mesh3d import Mesh3D
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics
from simcase import Document, build_thermal3d_mesh, examples, run
from simcase.acoustics_thermoviscous2d import thermoviscous2d_mesh
from simcase.diagnostics import DocumentError
from test_acoustics_perforated_plates import AIR, edited, lined

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
SOUND, MM, ZC = "physics.sound", 1e-3, AIR.rho * AIR.c
CLOTH = f"{SOUND}.acoustic_screens.cloth"
R, M = "specific_acoustic_impedance", "surface_mass_density"
KINDS = {"cloth held still": {R: "400 Pa s/m"}, "limp cloth": {R: "400 Pa s/m", M: "0.1 kg/m^2"}, "film": {M: "0.2 kg/m^2"}}
KNOWN = {"cloth held still": (0.1172, 0.4843, 0.8673, 0.9997), "limp cloth": (0.0127, 0.3428, 0.9304, 0.9654), "film": (0, 0, 0, 0)}


def flat(entry=None, changes=None):
    return edited(examples.EXAMPLES["screen_absorber"], {**({} if entry is None else {CLOTH: entry}), **(changes or {})})


def solid(entry, changes=None):
    tree = json.loads((EXAMPLES / "perforated_tube_3d.json").read_text(encoding="utf-8"))
    return edited(tree, {f"{SOUND}.perforated_plates": None, CLOTH: {"between": ["air", "air_behind"], **entry},
                         f"{SOUND}.frequency.values": [200, 500, 1000, 1716], **(changes or {})})


def solve(tree):
    return run(Document.from_dict(tree), verbose=False)


def numbers(entry):
    return tuple(None if key not in entry else float(entry[key].split()[0]) for key in (R, M))


def screen(entry, frequency):
    """(Z, absorption 50 mm before a wall, power lost in the screen per area and per |v|^2 of the gas) from the screen's own motion: unknowns
    v (gas), v_s (screen) and the pressure difference 1."""
    (r, m), w = numbers(entry), 2 * np.pi * frequency
    if m is None:
        through, moved = 1 / r, 0.0
    else:
        moved = 1 / (-1j * w * m)                                             # m dv_s/dt = p1 - p2
        through = moved + (0.0 if r is None else 1 / r)                       # R (v - v_s) = p1 - p2
    z = 1 / through
    total = z + 1j * ZC / np.tan(w / AIR.c * 50 * MM)
    return z, 1 - abs((total - ZC) / (total + ZC)) ** 2, 0.0 if r is None else 0.5 * r * abs((through - moved) / through) ** 2


@pytest.mark.parametrize("kind", KINDS)
def test_d4_against_the_motion_of_the_screen(kind):
    entry = KINDS[kind]
    for tree, limit, dimension in ((flat(entry), 1e-3, 2), (solid(entry), 1e-2, 3)):
        for row, known in zip(solve(tree).summary()["frequencies"], KNOWN[kind]):
            f = row["frequency"]["value"]
            z, expected, _lost = screen(entry, f)
            said = row["acoustic_screens"]["cloth"]
            got = said["interior_transfer_impedance"]
            assert abs(complex(got["re"], got["im"]) / z - 1) <= 1e-12
            print(f"{kind} {dimension}D {f:g} Hz {abs(row['sound_absorption_coefficient']['value'] - expected):.1e}")
            assert row["sound_absorption_coefficient"]["value"] == pytest.approx(expected, abs=limit)
            assert expected == pytest.approx(known, abs=6e-5)


def test_d4_the_power_lost_in_the_screen():
    """The example's slip walls lose nothing, so all that is absorbed is lost in the cloth."""
    entry = KINDS["limp cloth"]
    for row in solve(flat(entry)).summary()["frequencies"]:
        f, x = row["frequency"]["value"], 50 * MM
        _z, _a, per = screen(entry, f)
        end = row["boundaries"]["left"]
        p, v = (complex(end[key]["re"], end[key]["im"]) for key in ("mean_acoustic_pressure", "mean_outward_normal_velocity"))
        k = 2 * np.pi * f / AIR.c
        there = -v * np.cos(k * x) + 1j * p / ZC * np.sin(k * x)               # the velocity 50 mm further on
        lost = row["acoustic_screens"]["cloth"]["interior_impedance_dissipation_per_depth"]["value"]
        assert lost == pytest.approx(per * abs(there) ** 2 * 20 * MM, rel=1e-3)
        assert lost == pytest.approx(row["acoustic_input_power_per_depth"]["value"], rel=1e-10)          # D8


def test_d7_a_film_that_rests_on_a_limp_absorber():
    """The film lies on the foam and is not glued to it: 0.688 at 367 Hz in the registration, where a bonded one gives 0.962."""
    foam = dict(zip(("porosity", "airflow_resistivity", "tortuosity", "viscous_characteristic_length", "thermal_characteristic_length", "frame_mass_density"),
                    (0.97, "57000 Pa s/m^2", 1.54, "24.6 um", "73.8 um", "46 kg/m^3")))
    changes = {"materials.foam": foam, "geometry.components.tube.features.0.material": "foam", f"{SOUND}.frequency.values": [367], "mesh.element_size": "3 mm",
               f"{SOUND}.porous_regions": {"cavity": {"model": "johnson_champoux_allard", "gas": "air"}}}
    result = solve(flat({M: "0.5 kg/m^2"}, changes))
    assert result.summary()["frequencies"][0]["sound_absorption_coefficient"]["value"] == pytest.approx(0.6880, abs=1e-3)
    told = lambda r: [(d.code, d.path) for d in r.doc.diagnostics if d.severity == "warning"]
    assert told(result) == [("W-POROUS-FRAME", f"{SOUND}.porous_regions.cavity")]
    # -Im Z / Re Z of the pair is R / (omega m): a mass from 10 on
    w = 2 * np.pi * 367 * 0.05
    for r, count in ((10.01 * w, 1), (9.99 * w, 0)):
        assert len(told(solve(flat({R: f"{float(r)!r} Pa s/m", M: "0.05 kg/m^2"}, changes)))) == count
    kept = solve(flat({M: "0.5 kg/m^2"}, {**changes, f"{SOUND}.porous_regions.cavity.accept": {"W-POROUS-FRAME": "it rests"}}))
    assert [d.acknowledged for d in kept.doc.diagnostics if d.severity == "warning"] == ["it rests"]


def test_d1_the_documents_are_direct_engine_calls(tmp_path):
    entry = KINDS["limp cloth"]
    tree = flat(entry)
    result, mesh = solve(tree), thermoviscous2d_mesh(Document.from_dict(tree))[0]
    clean = Mesh(mesh.nodes, mesh.triangles, {}, {**mesh.boundary_edges, "cloth": mesh.selection_edges["cloth"]}, mesh.regions, mesh.region_names)
    for j, f in enumerate(result.frequency):
        z = 1 / (1 / 400 + 1 / (-2j * np.pi * f * 0.1))
        direct = solve_boundary_layer_acoustics(clean, **{**AIR.arguments(True), "frequency": f}, prescribed_acoustic_pressure={"left": 1.0},
                                                slip_walls=("bottom", "top", "right"), interior_impedances={"cloth": z})
        assert direct.acoustic_pressure.tobytes() == result.acoustic_pressure[j].tobytes()
    tree = solid(entry)
    result, mesh = solve(tree), build_thermal3d_mesh(Document.from_dict(tree))
    (faces,) = mesh.interfaces.values()
    whole = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names, tagged_faces=mesh.tagged_faces, interior_faces={"c": faces})
    for j, f in enumerate(result.frequency):
        direct = solve_acoustic_pressure_3d(whole, frequency=float(f), mass_density=AIR.rho, speed_of_sound=AIR.c, outward_normal_velocity={"z0": -1e-3},
                                            interior_impedances={"c": 1 / (1 / 400 + 1 / (-2j * np.pi * f * 0.1))})
        assert direct.acoustic_pressure.tobytes() == result.acoustic_pressure[j].tobytes()
        assert result.summary()["frequencies"][j]["acoustic_screens"]["cloth"]["interior_impedance_dissipation"]["value"] == direct.interior_impedance_dissipation["c"]
    result.save(tmp_path / "out")
    held = np.load(next((tmp_path / "out").glob("*.npz")))
    assert held["node_coordinates"].shape[0] == held["acoustic_pressure"].shape[1] == len(direct.node_origin)
    said = result.summary()["acoustic_screens"]["cloth"]
    assert said == {"between": ["air", "air_behind"], R: {"value": 400.0, "unit": "Pa s/m"}, M: {"value": 0.1, "unit": "kg/m^2"}}


def test_a_plate_and_a_screen_in_one_document():
    """The facing of the silencer, and a cloth across its inlet: each in its own place, with its own share of the loss."""
    tree = lined({f"{SOUND}.frequency.values": [500]})
    duct = tree["geometry"]["components"]["silencer"]
    duct["features"].append({"name": "inlet", "type": "rect", "x": duct["domain"]["xmin"], "y": duct["domain"]["ymin"], "w": 20, "h": 20, "material": "air"})
    duct["selections"]["cloth"] = {"boundary": {"between": ["inlet", "background"]}}
    tree["physics"]["sound"]["acoustic_screens"] = {"cloth": KINDS["cloth held still"]}
    result = solve(tree)
    row = result.summary()["frequencies"][0]
    share = {key: row[key][name]["interior_impedance_dissipation_per_depth"]["value"] for key, name in (("perforated_plates", "facing"), ("acoustic_screens", "cloth"))}
    parts = [row[key + "_per_depth"]["value"] for key in ("viscous_dissipation", "thermal_dissipation", "impedance_absorbed_power", "porous_dissipation")]
    assert min(share.values()) > 0 and sum(parts) + sum(share.values()) == pytest.approx(row["acoustic_input_power_per_depth"]["value"], rel=1e-10)
    assert any(" + plates " in line and " + screens " in line for line in result.log)


def test_d9_units():
    base = solve(flat()).acoustic_pressure
    other = solve(flat({R: "400 Pa s/m", M: "100 g/m^2"})).acoustic_pressure
    np.testing.assert_allclose(other, base, rtol=1e-10)


@pytest.mark.parametrize("tree,code,path,text", [
    (flat({}), "E-KEY-MISSING", CLOTH, "or both"),
    (flat({R: "0 Pa s/m"}), "E-DOMAIN", f"{CLOTH}.{R}", "above 0"),
    (flat({M: "-1 kg/m^2"}), "E-DOMAIN", f"{CLOTH}.{M}", "must be > 0"),
    (flat({R: "400 Pa s/m", "between": ["cavity", "background"]}), "E-CONTRACT", f"{CLOTH}.between", "belongs to acoustics.pressure3d"),
    (flat(changes={CLOTH: None, f"{SOUND}.acoustic_screens.right": {R: "400 Pa s/m"}}), "E-CONTRACT", f"{SOUND}.acoustic_screens.right", "takes specific_acoustic_impedance"),
    (flat(changes={f"{SOUND}.wall_model": "resolved"}), "E-CONTRACT", f"{SOUND}.acoustic_screens", "boundary_layer"),
    (flat(changes={f"{SOUND}.perforated_plates.cloth": {"hole_diameter": "0.3 mm", "plate_thickness": "0.5 mm", "open_area_ratio": 0.01,
                                                        "hole_ends": "computed_sharp_edges"}}), "E-CONTRACT", CLOTH, "one plate or screen lies at one place"),
    (edited(solid({R: "400 Pa s/m"}), {f"{CLOTH}.between": None}), "E-KEY-MISSING", f"{CLOTH}.between", "between"),
    (solid({R: "400 Pa s/m", "between": ["air", "sea"]}), "E-SELECTION-UNKNOWN", f"{CLOTH}.between", "'sea' is not a region"),
])
def test_d10_refusals(tree, code, path, text):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree).validate()
    assert (caught.value.code, caught.value.path) == (code, path) and text in str(caught.value)


def test_d10_no_screen_in_the_modes_document():
    modes = json.loads((EXAMPLES / "acoustic_box_modes.json").read_text(encoding="utf-8"))
    (name,) = modes["physics"]
    modes["physics"][name]["acoustic_screens"] = {}
    with pytest.raises(DocumentError, match="screens belong to acoustics.pressure3d"):
        Document.from_dict(modes).validate()
