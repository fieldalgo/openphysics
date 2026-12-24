# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``frame_contact``: a cloth or a perforated plate on an absorber whose frame moves, in planar, axisymmetric and 3D documents: gate C4, registered
before the code was written. Reference: Biot's displacement form of a covered layer (tests/_support/moving_frame_reference.py)."""
import copy

import numpy as np
import pytest

from galerkin.perforated_plates import PerforatedPlate
from moving_frame_reference import STIFF, layer
from simcase import Document
from simcase.diagnostics import DocumentError
import test_acoustics_moving_frame as flat
import test_acoustics_moving_frame_3d as solid
from test_acoustics_moving_frame import AIR, FOAM, MM, MOUNT, SHEET, SOUND, ZC, film, solve
from test_acoustics_perforated_plates import edited

CLOTH = {"specific_acoustic_impedance": "400 Pa s/m", "surface_mass_density": "0.1 kg/m^2", "frame_contact": "bonded"}
HOLES = {"hole_diameter": "1 mm", "plate_thickness": "1 mm", "open_area_ratio": 0.05, "hole_ends": "given_factors", "end_resistance_factor": 4.0,
         "end_mass_factor": 0.85}
SCREENS, PLATES = f"{SOUND}.acoustic_screens", f"{SOUND}.perforated_plates"


def plate(how):
    return {**HOLES, "frame_contact": how}


def covers(name, between=None):
    """{how: the document's changes} of a cloth and of a plate in both contacts, on the frame in place of the film."""
    where = {} if between is None else {"between": between}
    return {"cloth": {SHEET: None, SCREENS: {name: {**CLOTH, **where}}}, "bonded": {SHEET: None, PLATES: {name: {**plate("bonded"), **where}}},
            "gap": {SHEET: None, PLATES: {name: {**plate("gap"), **where}}}}


def absorbed(how, frequency, resistance=None):
    """Closed form; the plate's impedance is the engine's own, whose checks are elsewhere, with the pores behind it where it touches."""
    air = AIR.at(frequency=frequency)
    options = dict(cloth=(400.0, 0.1)) if how == "cloth" else dict(plate=resistance, glued=how == "bonded")
    z, _u = layer(STIFF, 50 * MM, air, **options)
    return 1 - abs((z - ZC) / (z + ZC)) ** 2


def told(row, how, name):
    """(absorption, impedance, loss) of one frequency of a summary."""
    entry = row["acoustic_screens" if how == "cloth" else "perforated_plates"][name]
    z = entry["interior_transfer_impedance"]
    loss = next(v["value"] for k, v in entry.items() if k.startswith("interior_impedance_dissipation"))
    return row["sound_absorption_coefficient"]["value"], complex(z["re"], z["im"]), loss


@pytest.mark.parametrize("how", ["cloth", "bonded", "gap"])
def test_the_absorption_under_a_cover(how):
    known = []
    for tree in (film(covers("face")[how]), edited(flat.tube(), covers("face")[how])):
        result = solve(tree)
        for row in result.summary()["frequencies"]:
            f = row["frequency"]["value"]
            a, z, loss = told(row, how, "face")
            assert a == pytest.approx(absorbed(how, f, z), abs=1e-3) and loss > 0
            assert how != "cloth" or z == 400.0
            known.append(a)
        assert not [d for d in result.doc.diagnostics if d.code == "W-POROUS-FRAME"]                       # the frame moves with it: nothing to warn of
        said = result.summary()["acoustic_screens" if how == "cloth" else "perforated_plates"]["face"]
        assert said["frame_contact"] == ("bonded" if how == "cloth" else how) and "porous_contact" not in said
    assert known[:3] == pytest.approx(known[3:], abs=1e-3)


@pytest.mark.parametrize("how", ["cloth", "bonded", "gap"])
def test_the_document_is_the_engine_call(how):
    tree = film(covers("face")[how])
    result = solve(tree)
    if how == "cloth":
        cover = dict(interior_impedances={"face": 400.0}, surface_mass_density={"face": 0.1}, frame_contact={"face": "carried"})
    else:
        cover = dict(interior_impedances={"face": PerforatedPlate(hole_diameter=1e-3, plate_thickness=1e-3, open_area_ratio=0.05, dynamic_viscosity=AIR.eta,
                                                                  end_resistance_factor=4.0, end_mass_factor=0.85, porous_contact=how == "bonded")}, frame_contact={"face": how})
    for j, f in enumerate(result.frequency):
        direct = flat.engine_call(tree, result, f, bonded_walls=("right",), sliding_walls=("bottom", "top"), **cover)
        assert direct.acoustic_pressure.tobytes() == result.acoustic_pressure[j].tobytes()
        assert direct.frame_displacement.tobytes() == result.arrays()["frame_displacement"][j].tobytes()


@pytest.mark.parametrize("how", ["cloth", "bonded", "gap"])
def test_in_3d(how):
    result = solid.solve(solid.tube({key: value for key, value in covers("cover", ["gas", "foam"])[how].items() if value is not None}))
    (row,) = result.summary()["frequencies"]
    a, z, loss = told(row, how, "cover")
    assert a == pytest.approx(absorbed(how, 367.0, z), abs=5e-3) and loss > 0
    u, height = result.arrays()["frame_displacement"][0], result.mesh.nodes[:, 2]
    face = np.abs(height - 50 * MM) < 1e-9
    frame = ~np.isnan(u[:, 2].real)
    assert (face & frame).sum() == (face & ~frame).sum() > 0
    assert (np.abs(u[face & frame]).max() == 0) == (how == "bonded")                                      # the plate holds it


AT = {"cloth": f"{SCREENS}.face", "plate": f"{PLATES}.face"}


@pytest.mark.parametrize("changes,code,path,text", [
    ({SCREENS: {"face": {k: v for k, v in CLOTH.items() if k != "frame_contact"}}}, "E-KEY-MISSING", f"{AT['cloth']}.frame_contact", "glued to it and moves with it"),
    ({SCREENS: {"face": {**CLOTH, "frame_contact": "gap"}}}, "E-CONTRACT", f"{AT['cloth']}.frame_contact", "is drawn with its gap"),
    ({SCREENS: {"face": {"surface_mass_density": "0.1 kg/m^2", "frame_contact": "bonded"}}}, "E-CONTRACT", AT["cloth"], "goes into bonded_sheets"),
    ({SCREENS: {"face": {**CLOTH, "frame_contact": "glued"}}}, "E-VALUE-FORM", f"{AT['cloth']}.frame_contact", "glued"),
    ({PLATES: {"face": HOLES}}, "E-KEY-MISSING", f"{AT['plate']}.frame_contact", '"gap" for one at rest'),
    ({PLATES: {"face": {**plate("gap"), "porous_contact": False}}}, "E-CONTRACT", f"{AT['plate']}.porous_contact", "frame_contact says it"),
    ({PLATES: {"face": plate("bonded")}, SCREENS: {"face": CLOTH}}, "E-CONTRACT", None, "share a part"),
    ({PLATES: {"face": plate("bonded")}, SHEET: {"face": {"surface_mass_density": "0.5 kg/m^2"}}}, "E-CONTRACT", None, "share a part"),
    ({PLATES: {"face": plate("bonded")}, f"{SOUND}.porous_regions.lining.frame": "rigid", MOUNT: None}, "E-CONTRACT", f"{AT['plate']}.frame_contact", 'no region with "frame": "moving"'),
    ({SCREENS: {"face": CLOTH}, f"{SOUND}.porous_regions.lining.frame": "limp", MOUNT: None}, "E-CONTRACT", f"{AT['cloth']}.frame_contact", 'no region with "frame": "moving"'),
])
def test_what_is_refused(changes, code, path, text):
    with pytest.raises(DocumentError, match=text) as caught:
        solve(film({SHEET: None, **copy.deepcopy(changes)}))
    assert caught.value.code == code and (path is None or caught.value.path == path)


def test_a_plate_on_a_frame_at_rest_keeps_its_porous_contact():
    tree = film({SHEET: None, MOUNT: None, f"{SOUND}.porous_regions.lining.frame": "rigid", PLATES: {"face": {**HOLES, "porous_contact": True}}})
    doc = Document.from_dict(tree)
    doc.validate()
    assert solve(tree).summary()["perforated_plates"]["face"]["porous_contact"] is True


def test_narrow_holes_on_a_bonded_plate_are_noted_and_not_before_a_gap():
    said = {}
    for how in ("bonded", "gap"):
        doc = Document.from_dict(film({SHEET: None, PLATES: {"face": {**plate(how), "hole_diameter": "0.08 mm"}}}))
        doc.validate()
        said[how] = [d for d in doc.diagnostics if "meets single pores" in str(d.message)]
    assert len(said["bonded"]) == 1 and not said["gap"] and FOAM
