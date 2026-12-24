# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``"frame": "moving"``, ``frame_mounting`` and ``bonded_sheets`` in ``acoustics.thermoviscous2d`` documents: the gates D1, D5 to
D11 and D13 registered before the code was written. Reference: Biot's displacement form (tests/_support/moving_frame_reference.py)."""
import json
from pathlib import Path

import numpy as np
import pytest

from galerkin.mesh import Mesh
from galerkin.porous_acoustics import JohnsonChampouxAllard, MovingFrame
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics
from moving_frame_reference import STIFF, layer
from simcase import Document, examples, run
from simcase import acoustics_thermoviscous2d as kind
from simcase.diagnostics import DocumentError
from test_acoustics_perforated_plates import AIR, edited

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
SOUND, MM, ZC = "physics.sound", 1e-3, AIR.rho * AIR.c
FOAM, LINING, MOUNT, SHEET = "materials.foam", f"{SOUND}.porous_regions.lining", f"{SOUND}.frame_mounting", f"{SOUND}.bonded_sheets"
FRAME = ("frame_youngs_modulus", "poisson_ratio", "mechanical_loss_factor")
RIGID = JohnsonChampouxAllard(**STIFF.foam.with_(frame=None).arguments(AIR))
MOVING = MovingFrame(absorber=RIGID, frame_mass_density=46.0, frame_youngs_modulus=214e3, poisson_ratio=0.3, mechanical_loss_factor=0.115)


def film(changes=None):
    return edited(examples.EXAMPLES["bonded_film_absorber"], changes or {})


def bare(changes=None):
    return film({SHEET: None, **(changes or {})})


def vibrating(changes=None):
    """The foam's wall moves at 1 mm/s; the other end takes the sound."""
    return bare({f"{SOUND}.prescribed_acoustic_pressure": None, f"{SOUND}.absorption": None, f"{SOUND}.slip_walls": ["bottom", "top"],
                 f"{SOUND}.outward_normal_velocity": {"right": "1 mm/s"}, f"{SOUND}.specific_acoustic_impedance": {"left": f"{ZC!r} Pa s/m"}, **(changes or {})})


def corner(mounting):
    """A block of foam in the corner of a duct, on two walls that both hold it."""
    return edited(film(), {"geometry.components.tube.features.0": {"name": "lining", "type": "rect", "x": 60, "y": 0, "w": 40, "h": 10, "material": "foam"},
                           "geometry.components.tube.selections": None, SHEET: None, MOUNT: {"right": "bonded", "bottom": mounting}})


def solve(tree):
    return run(Document.from_dict(tree), verbose=False)


def warned(tree):
    doc = Document.from_dict(tree)
    doc.validate()
    return [(d.code, d.path) for d in doc.diagnostics if not d.acknowledged]


def closed(frequency, sheet=None):
    air = AIR.at(frequency=frequency)
    z, _u = layer(STIFF, 50 * MM, air, film=sheet)
    return 1 - abs((z - ZC) / (z + ZC)) ** 2


# ---- D5, D7 closed forms --------------------------------------------------------------------------------------

@pytest.mark.parametrize("tree,sheet,known", [(bare(), None, (0.2643, 0.2849, 0.7515)), (film(), 0.5, (0.0416, 0.9623, 0.2351))])
def test_d5_d7_absorption(tree, sheet, known):
    for row, number in zip(solve(tree).summary()["frequencies"], known):
        expected = closed(row["frequency"]["value"], sheet)
        print(f"{row['sound_absorption_coefficient']['value'] - expected:.1e}")
        assert row["sound_absorption_coefficient"]["value"] == pytest.approx(expected, abs=1e-3) and expected == pytest.approx(number, abs=6e-5)


def test_d5_a_wall_that_vibrates():
    result = solve(vibrating())
    assert not [d for d in result.doc.diagnostics if d.code.startswith("W-")]   # the frame follows: nothing to warn of
    for row, known in zip(result.summary()["frequencies"], (0.729, 8.403, -1.408)):
        p = row["boundaries"]["left"]["mean_acoustic_pressure"]
        level = 20 * np.log10(abs(complex(p["re"], p["im"])) / ZC / 1e-3)
        expected = 10 * np.log10(layer(STIFF, 50 * MM, AIR.at(frequency=row["frequency"]["value"]), wall=True))
        print(f"{level - expected:.1e} dB")
        assert level == pytest.approx(expected, abs=0.02) and expected == pytest.approx(known, abs=6e-4)
    limp = {f"{LINING}.frame": "limp", MOUNT: None}
    assert [d.code for d in solve(vibrating(limp)).doc.diagnostics if d.code.startswith("W-")] == ["W-POROUS-FRAME"]


# ---- D1, D13 the engine ----------------------------------------------------------------------------------------

def engine_call(tree, result, f, **arguments):
    mesh = kind.thermoviscous2d_mesh(Document.from_dict(tree))[0]
    clean = Mesh(mesh.nodes, mesh.triangles, {}, {**mesh.boundary_edges, **(mesh.selection_edges or {})}, mesh.regions, mesh.region_names)
    return solve_boundary_layer_acoustics(clean, **{**AIR.arguments(True), "frequency": f}, prescribed_acoustic_pressure={"left": 1.0},
                                          slip_walls=("bottom", "top", "right"), porous_regions={"lining": MOVING}, **arguments)


def same(direct, result, j):
    assert direct.acoustic_pressure.tobytes() == result.acoustic_pressure[j].tobytes()
    assert direct.frame_displacement.tobytes() == result.arrays()["frame_displacement"][j].tobytes()
    row = result.summary()["frequencies"][j]
    assert row["frame_dissipation_per_depth"] == {"value": direct.frame_dissipation_per_depth, "unit": "W/m"}
    lost = sum(row[f"{key}_per_depth"]["value"] for key in ("viscous_dissipation", "thermal_dissipation", "impedance_absorbed_power", "porous_dissipation"))
    assert lost == pytest.approx(row["acoustic_input_power_per_depth"]["value"], rel=1e-10)              # D8


def test_d1_the_document_is_the_engine_call(tmp_path):
    result = solve(film())
    for j, f in enumerate(result.frequency):
        same(engine_call(film(), result, f, bonded_walls=("right",), sliding_walls=("bottom", "top"), surface_mass_density={"face": 0.5}), result, j)
    result.save(tmp_path / "out")                                                                        # D11
    held = np.load(tmp_path / "out" / "fields.npz")
    assert held["frame_displacement"].tobytes() == result.arrays()["frame_displacement"].tobytes()
    assert np.isnan(held["frame_displacement"]).any() and "NaN" not in (tmp_path / "out" / "summary.json").read_text(encoding="utf-8")
    said = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert said["frame_mounting"] == {"right": "bonded", "bottom": "sliding", "top": "sliding"}
    assert said["bonded_sheets"] == {"face": {"surface_mass_density": {"value": 0.5, "unit": "kg/m^2"}}}
    lining = said["porous_regions"]["lining"]
    assert lining["frame"] == "moving" and lining["frame_youngs_modulus"] == {"value": 214e3, "unit": "Pa"} and lining["frame_mass_density"]["value"] == 46.0
    assert any("(frame " in line for line in result.log)


def test_d13_a_corner_that_is_glued_or_slides():
    kept = {}
    for mounting in ("bonded", "sliding"):
        kept[mounting] = result = solve(corner(mounting))
        walls = {"bonded": dict(bonded_walls=("right", "bottom")), "sliding": dict(bonded_walls=("right",), sliding_walls=("bottom",))}[mounting]
        for j, f in enumerate(result.frequency):
            same(engine_call(corner(mounting), result, f, **walls), result, j)
    a, b = (kept[m].acoustic_pressure[1] for m in ("bonded", "sliding"))
    assert np.linalg.norm(a - b) > 1e-3 * np.linalg.norm(a)


# ---- A8 round tubes ---------------------------------------------------------------------------------------------

def tube(changes=None):
    """The foam with its film at the end of a tube of 20 mm radius, the axis along z."""
    return edited(film(), {"geometry.components.tube.dimension": "axisymmetric", "geometry.components.tube.depth": None,
                           "geometry.components.tube.domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 100},
                           "geometry.components.tube.features.0": {"name": "lining", "type": "rect", "x": 0, "y": 50, "w": 20, "h": 50, "material": "foam"},
                           f"{SOUND}.prescribed_acoustic_pressure": {"bottom": "1 Pa"}, f"{SOUND}.slip_walls": ["right", "top"], f"{SOUND}.absorption": {"at": "bottom"},
                           MOUNT: {"top": "bonded", "right": "sliding"}, **(changes or {})})


@pytest.mark.parametrize("sheet", [None, 0.5])
def test_a8_a_round_tube_against_the_closed_form_and_the_engine(sheet):
    tree = tube() if sheet else tube({SHEET: None})
    result = solve(tree)
    mesh = kind.thermoviscous2d_mesh(Document.from_dict(tree))[0]
    clean = Mesh(mesh.nodes, mesh.triangles, {}, {**mesh.boundary_edges, **(mesh.selection_edges or {})}, mesh.regions, mesh.region_names)
    assert result.field_specs()["frame_displacement"]["components"] == ["r", "z"]
    for j, row in enumerate(result.summary()["frequencies"]):
        f = row["frequency"]["value"]
        assert row["sound_absorption_coefficient"]["value"] == pytest.approx(closed(f, sheet), abs=1e-3)
        direct = solve_boundary_layer_acoustics(clean, **{**AIR.arguments(True), "frequency": f}, coordinate_system="axisymmetric",
                                                prescribed_acoustic_pressure={"bottom": 1.0}, slip_walls=("right", "top"), porous_regions={"lining": MOVING},
                                                bonded_walls=("top",), sliding_walls=("right",), surface_mass_density=sheet and {"face": sheet})
        assert direct.acoustic_pressure.tobytes() == result.acoustic_pressure[j].tobytes()
        assert direct.frame_displacement.tobytes() == result.arrays()["frame_displacement"][j].tobytes()
        assert row["frame_dissipation"] == {"value": direct.frame_dissipation, "unit": "W"} and "frame_dissipation_per_depth" not in row


def test_a8_a_plug_glued_to_its_tube_and_the_axis():
    glued, sliding = (solve(tube({SHEET: None, f"{MOUNT}.right": how})).summary()["frequencies"][1]["sound_absorption_coefficient"]["value"] for how in ("bonded", "sliding"))
    assert abs(glued - sliding) > 0.05
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tube({f"{MOUNT}.axis": "sliding"})).validate()
    assert caught.value.path == f"{MOUNT}.axis" and "axis" in str(caught.value)
    with pytest.raises(DocumentError, match="'right'") as caught:                       # the axis is not among the walls that are missing
        Document.from_dict(tube({MOUNT: {"top": "bonded"}})).validate()
    assert caught.value.path == MOUNT and "axis" not in str(caught.value)


# ---- D6 rigid and limp written out -------------------------------------------------------------------------------

def test_d6_the_frames_that_were_there():
    base = {MOUNT: None, SHEET: None, **{f"{FOAM}.{key}": None for key in FRAME}}
    for frame, before in (("limp", {f"{LINING}.frame": None}), ("rigid", {f"{LINING}.frame": None, f"{FOAM}.frame_mass_density": None})):
        old = solve(film({**base, **before})).acoustic_pressure
        assert solve(film({**base, f"{LINING}.frame": frame})).acoustic_pressure.tobytes() == old.tobytes()
        # the frame's stiffness in the material alone changes nothing, and is reported
        tree = film({MOUNT: None, SHEET: None, f"{LINING}.frame": None if frame == "limp" else frame})
        result = solve(tree)
        assert result.acoustic_pressure.tobytes() == old.tobytes()
        unused = {d.path for d in result.doc.diagnostics if d.code == "I-UNUSED-PROPERTY"}
        assert unused == {f"{FOAM}.{key}" for key in FRAME + (("frame_mass_density",) if frame == "rigid" else ())}


# ---- D9 units ------------------------------------------------------------------------------------------------------

def test_d9_units():
    other = solve(film({f"{FOAM}.frame_youngs_modulus": "0.214 MPa", f"{FOAM}.frame_mass_density": "0.046 g/cm^3", f"{SHEET}.face.surface_mass_density": "500 g/m^2"}))
    np.testing.assert_allclose(other.acoustic_pressure, solve(film()).acoustic_pressure, rtol=1e-10)


# ---- D10 refusals and warnings --------------------------------------------------------------------------------------

@pytest.mark.parametrize("changes,code,path,text", [
    ({MOUNT: None}, "E-KEY-MISSING", MOUNT, "'bottom', 'right', 'top'"),
    ({f"{MOUNT}.top": None}, "E-KEY-MISSING", MOUNT, "(on 'top')"),
    ({f"{MOUNT}.left": "bonded"}, "E-CONTRACT", f"{MOUNT}.left", "no moving frame touches"),
    ({f"{MOUNT}.face": "bonded"}, "E-CONTRACT", f"{MOUNT}.face", "exterior"),
    ({f"{MOUNT}.nowhere": "bonded"}, "E-SELECTION-UNKNOWN", f"{MOUNT}.nowhere", "not a boundary name"),
    ({f"{LINING}.model": "delany_bazley_miki"}, "E-CONTRACT", f"{LINING}.frame", "johnson_champoux_allard"),
    ({f"{LINING}.frame": None}, "E-CONTRACT", MOUNT, "there is none"),
    ({f"{LINING}.frame": "limp", MOUNT: None}, "E-CONTRACT", SHEET, "there is none"),
    ({f"{FOAM}.frame_youngs_modulus": None}, "E-PROPERTY-MISSING", f"{FOAM}.frame_youngs_modulus", "needs frame_youngs_modulus"),
    ({f"{FOAM}.mechanical_loss_factor": None}, "E-PROPERTY-MISSING", f"{FOAM}.mechanical_loss_factor", ""),
    ({f"{FOAM}.frame_mass_density": None}, "E-PROPERTY-MISSING", f"{FOAM}.frame_mass_density", ""),
    ({f"{LINING}.frame": "limp", f"{FOAM}.frame_mass_density": None, MOUNT: None, SHEET: None}, "E-PROPERTY-MISSING", f"{FOAM}.frame_mass_density", "limp"),
    ({f"{FOAM}.youngs_modulus": "214 MPa"}, "E-CONTRACT", f"{FOAM}.youngs_modulus", "is frame_youngs_modulus"),
    ({f"{FOAM}.poisson_ratio": 0.451}, "E-DOMAIN", f"{FOAM}.poisson_ratio", "0 to 0.45"),
    ({f"{FOAM}.poisson_ratio": -0.01}, "E-DOMAIN", f"{FOAM}.poisson_ratio", "0 to 0.45"),
    ({f"{FOAM}.frame_mass_density": "1.2 kg/m^3"}, "E-DOMAIN", f"{FOAM}.frame_mass_density", "below the gas's"),
    ({SHEET: {"right": {"surface_mass_density": "0.5 kg/m^2"}}}, "E-SELECTION-UNKNOWN", f"{SHEET}.right", "between two regions"),
    ({f"{SHEET}.face": {}}, "E-KEY-MISSING", f"{SHEET}.face.surface_mass_density", ""),
    ({SHEET: None, f"{SOUND}.acoustic_screens": {"face": {"surface_mass_density": "0.5 kg/m^2"}}}, "E-CONTRACT", f"{SOUND}.acoustic_screens.face", "goes into bonded_sheets"),
    ({f"{SOUND}.wall_model": "resolved"}, "E-CONTRACT", f"{SOUND}.porous_regions", "boundary_layer"),
    ({f"{SOUND}.slip_walls": ["bottom", "top"], f"{SOUND}.specific_acoustic_impedance": {"right": "400 Pa s/m"}}, "E-CONTRACT", f"{MOUNT}.right", "the frame is free"),
])
def test_d10_refusals(changes, code, path, text):
    with pytest.raises(DocumentError) as caught:
        tree = film(changes)
        Document.from_dict(tree).validate()
    assert (caught.value.code, caught.value.path) == (code, path) and text in str(caught.value)


def test_d10_an_end_that_leaves_the_frame_free_needs_no_mounting():
    tree = bare({f"{SOUND}.slip_walls": ["bottom", "top"], f"{SOUND}.specific_acoustic_impedance": {"right": "400 Pa s/m"}, f"{MOUNT}.right": None})
    assert solve(tree).summary()["frequencies"][0]["impedance_absorbed_power_per_depth"]["value"] > 0


def test_d10_after_meshing():
    """Two glued walls, one of which moves; the bound counts the displacement."""
    tree = vibrating({f"{MOUNT}.bottom": "bonded"})
    with pytest.raises(DocumentError, match="different displacements") as caught:
        solve(tree)
    assert caught.value.path == MOUNT


def test_d10_the_bound_counts_the_displacement(monkeypatch):
    result = solve(bare())
    nodes, moved = result.acoustic_pressure.shape[1], np.count_nonzero(~np.isnan(result.arrays()["frame_displacement"][0, :, 0].real))
    monkeypatch.setattr(kind, "MAXIMUM_UNKNOWNS", nodes + 2 * moved)
    solve(bare())
    monkeypatch.setattr(kind, "MAXIMUM_UNKNOWNS", nodes + 2 * moved - 1)
    with pytest.raises(DocumentError) as caught:
        solve(bare())
    assert caught.value.code == "E-MESH-COUNT"


def test_d10_warnings():
    assert solve(film()).doc.diagnostics.of_severity("warning") == []
    off = ("W-MAGNITUDE", f"{FOAM}.frame_youngs_modulus")
    limit = 1e4 * (1 - 0.97 + 0.005)
    for changes, told in (({f"{FOAM}.frame_youngs_modulus": "1 kPa"}, []), ({f"{FOAM}.frame_youngs_modulus": "0.99 kPa"}, [off]),
                          ({f"{FOAM}.frame_youngs_modulus": "10 MPa"}, []), ({f"{FOAM}.frame_youngs_modulus": "214 MPa"}, [off]),
                          ({f"{FOAM}.frame_mass_density": f"{limit * 0.999!r} kg/m^3"}, []),
                          ({f"{FOAM}.frame_mass_density": "1100 kg/m^3"}, [("W-POROUS-RANGE", LINING)])):
        assert warned(film(changes)) == told, changes
    # the shear wave has 1/|k| = 6.6 mm at 1000 Hz
    mesh = lambda size: [(d.code, "slowest wave" in str(d.message)) for d in solve(bare({"mesh.element_size": size, f"{SOUND}.frequency.values": [1000]})).doc.diagnostics]
    assert mesh("3.5 mm") == [] and mesh("8 mm") == [("W-POROUS-MESH", True)]


def test_d10_three_dimensions():
    tree = json.loads((EXAMPLES / "porous_impedance_tube.json").read_text(encoding="utf-8"))
    for changes, path in (({f"{SOUND}.porous_regions.foam.frame": "moving"}, f"{SOUND}.porous_regions.foam.frame"),
                          ({f"{SOUND}.frame_mounting": {"z1": "bonded"}}, f"{SOUND}.frame_mounting"), ({f"{SOUND}.bonded_sheets": {}}, f"{SOUND}.bonded_sheets")):
        with pytest.raises(DocumentError, match="3D solver has no moving frame") as caught:
            Document.from_dict(edited(tree, changes)).validate()
        assert caught.value.path == path
    changes = {f"materials.foam.{key}": value for key, value in zip(FRAME, ("2 MPa", 0.3, 0.1))}
    doc = Document.from_dict(edited(tree, changes))
    doc.validate()
    assert {d.path for d in doc.diagnostics if d.code == "I-UNUSED-PROPERTY"} == {f"materials.foam.{key}" for key in FRAME}


def test_the_shipped_example():
    assert json.loads((EXAMPLES / "bonded_film_absorber.json").read_text(encoding="utf-8")) == film()
