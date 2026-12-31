# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""P2-19 (units and naming batch): Studio reads every document from the request's raw bytes and
writes it back as authored.

- an unchanged authored document (every shipped example a Studio route accepts, none of which
  spells a string escape) comes back with every key, string and number as written: the reply's
  document is the file's text without its insignificant whitespace, byte for byte;
- a number keeps its written digits, beyond what a double holds;
- ``/api/validate`` returns every diagnostic ``simcase.reader.check`` gives (errors, warnings and
  notes), for an accepted and for a refused document;
- the output of every JS document builder (dumped by ``studio_document_builders.cjs``) validates
  in Python with zero errors.

The route-boundary refusals (duplicate keys, ``NaN``, ``Infinity``, malformed and non-UTF-8 text,
the UTF-8 byte order mark) are in ``test_studio_security.py``. Saved projects (versions 1-5
refused by name), sessions (version 6, coordinates as quantity strings) and the CSV tables
(``name [unit]`` headers, SI values) are checked by the cjs suite
(``studio_workspace_height.cjs``, ``studio_workspace_heat.cjs``, ``studio_workspace_notebook.cjs``,
``studio_workspace_shapes.cjs``, ``studio_workspace_profile.cjs``,
``studio_workspace_optical_study.cjs``).
"""

import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

pytest.importorskip("fastapi", reason="install the Studio extra: pip install 'simcase[studio]'")
from fastapi.testclient import TestClient  # noqa: E402

import simcase  # noqa: E402
from simcase import evaluate_geometry, parse_geometry, reader  # noqa: E402
from simcase.studio import server  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
JSON_BODY = {"content-type": "application/json"}
HEADLESS = {"electric.steady2d", "joule.steady2d", "joule.temperature2d", "mechanics.elasticity2d",
            "mechanics.thermoelastic2d", "em.eddy_current_axisymmetric", "em.tm0_axisymmetric",
            "thermal.transient3d", "mechanics.thermoelastic3d",
            "joule.steady3d", "joule.transient3d", "electric.steady3d", "mechanics.hygrothermal3d",
            "mechanics.buckling3d", "mechanics.harmonic3d", "mechanics.transient3d",
            "mechanics.transient_thermoelastic3d",
            "flow.stokes2d",
            "flow.navier_stokes2d",
            "em.electrostatics2d",
            "em.magnetostatics2d",
            "flow.stokes3d",
            "flow.navier_stokes3d",
            "em.electrostatics3d",
            "mechanics.plasticity3d", "mechanics.hyperelasticity3d", "mechanics.contact3d",
            "mechanics.finite_strain_plasticity3d",
            # the 2D contact kind: the 2D physics page checks it through /api/physics2d/check
            "mechanics.contact2d",
            "mechanics.vibroacoustic3d", "mechanics.vibroacoustic_exterior3d", "piezoelectric.static3d", "acoustics.pressure3d", "acoustics.modes3d",
            "em.induction_heating3d", "piezoelectric.modes3d",
            "piezoelectric.harmonic3d", "em.magnetostatics3d", "em.eddy_current3d",
            "em.driven3d", "mechanics.topology3d", "em.transient_eddy2d", "em.transient_eddy3d", "em.moving_conductor3d",
            # the electrochemistry kinds: the 2D physics page checks them through /api/physics2d/check
            "electrochemistry.secondary2d", "electrochemistry.tertiary2d",
            "mechanics.frame3d", "mechanics.frame_modes3d", "mechanics.frame_buckling3d",
            "mechanics.response_spectrum3d", "mechanics.random_vibration3d",
            # the large-displacement frame kind is a document for the command line and the API (Studio later)
            "mechanics.frame_large_displacement3d",
            "thermal.conjugate2d", "thermal.conjugate3d",
            "thermal.buoyant2d", "thermal.transient_buoyant2d", "thermal.low_mach_buoyant2d",
            "mechanics.prestressed_modes3d",
"em.charged_particles3d", "flow.particles3d", "em.rays3d",
"mechanics.prestressed_harmonic3d",
            "mechanics.cyclic_modes3d", "mechanics.cyclic_elasticity3d",
            "mechanics.plate_modes2d", "mechanics.plate_buckling2d", "mechanics.shell_modes3d",
            "mechanics.shell_buckling3d",
            # the 2D magnetics page checks these through /api/magnetics2d/check, outside this round trip
            "em.rotating_machine2d", "em.rotating_machine_static2d",
            "em.eddy_current2d", "em.induction_heating_axisymmetric",
            # the plates-and-shells page checks these through /api/shell/check, outside this round trip
            "mechanics.plate2d", "mechanics.shell3d", "mechanics.shell_large_displacement3d",
            # the porous-media kinds are documents for the command line and the API (simcase.porous2d)
            "flow.darcy2d", "flow.darcy_transient2d", "mechanics.poroelasticity2d",
            "mechanics.homogenization3d", "thermal.homogenization3d",
            # the 2D physics page checks these through /api/physics2d/check, outside this round trip
            "mechanics.homogenization2d", "thermal.homogenization2d", "mechanics.topology2d",
            "mechanics.cohesive2d", "mechanics.cohesive3d", "mechanics.crack3d",
            # the thermoelectric kinds are documents for the command line and the API (simcase.thermoelectric3d)
            "thermoelectric.steady3d", "thermoelectric.transient3d",
            # the transient flow kinds are documents for the command line and the API (simcase.transient_flow)
            "flow.transient_navier_stokes2d", "flow.transient_navier_stokes3d",
            # the semiconductor kind: the 2D physics page checks it through /api/physics2d/check, outside this round trip
            "semiconductor.steady2d",
            # the phase-change kind is a document for the command line and the API (simcase.phase_change2d)
            "thermal.phase_change2d", "thermal.buoyant2d",
            # the state-space kinds are documents for the command line and the API (simcase.state_space_documents)
            "thermal.state_space3d", "mechanics.state_space3d",
            # the 3D run page checks the explicit dynamics kind through /api/model3d/check, outside this round trip
            "mechanics.explicit_dynamics3d",
            # the species kind: the 2D physics page checks it through /api/physics2d/check, outside this round trip
            "species.transport2d",
            # phase-field fracture documents are for the command line and the API (simcase.mechanics_fracture2d)
            "mechanics.phase_field_fracture2d", "mechanics.laminate_damage2d",
            # 3D phase-field fracture documents are for the command line and the API (simcase.mechanics_fracture3d)
            "mechanics.phase_field_fracture3d",
            # thin film documents are for the command line and the API (simcase.thin_film2d)
            "flow.thin_film2d",
            # conduction and radiation in a medium: the command line and the API (simcase.participating_radiation2d)
            "thermal.participating_radiation2d",
            # thermoviscous acoustics: the 2D physics page checks the boundary-layer model through /api/physics2d/check,
            # outside this round trip; the resolved model is for the command line and the API
            "acoustics.thermoviscous2d",
            # fluid–structure documents are for the command line and the API (simcase.fsi2d)
            "fsi.steady2d", "fsi.transient2d",
            # variably saturated flow documents are for the command line and the API (simcase.richards2d)
            "flow.richards2d",
            # compressible flow documents are for the command line and the API (simcase.compressible_flow2d)
            "flow.compressible2d",
            # liquid metals in a magnetic field: no Studio page yet (simcase.mhd2d, simcase.mhd3d,
            # simcase.mhd_duct_heat2d)
            "flow.mhd_duct2d", "flow.mhd2d", "thermal.mhd_duct2d",
            # the 2D physics page checks it through /api/physics2d/check, outside this round trip
            "flow.mhd3d", "em.electrostatic_actuation2d",
            # electroquasistatics documents are for the command line and the API
            "em.transient_electroquasistatic2d", "em.electroquasistatic2d",
            "em.transient_electroquasistatic3d", "em.electroquasistatic3d",
            # a lubricated contact: Python and the command line only (simcase.elastohydrodynamic_contact)
            "mechanics.elastohydrodynamic_contact",
            # transient conjugate heat documents are for the command line and the API
            "thermal.transient_conjugate2d",
            # 3D natural convection documents are for the command line and the API (simcase.buoyant3d)
            "thermal.buoyant3d"}


@pytest.fixture
def client(monkeypatch):
    monkeypatch.setattr(server, "run", lambda *a, **k: pytest.fail("a check started a solve"))
    return TestClient(server.app)


def _without_whitespace(text: str) -> str:
    """JSON text without the whitespace between tokens (strings unchanged)."""
    out, inside, i = [], False, 0
    while i < len(text):
        ch = text[i]
        if inside:
            out.append(ch)
            if ch == "\\":
                out.append(text[i + 1])
                i += 1
            elif ch == '"':
                inside = False
        elif ch == '"':
            inside = True
            out.append(ch)
        elif ch not in " \t\r\n":
            out.append(ch)
        i += 1
    return "".join(out)


def _route(tree):
    """The Studio validation route of a document and its envelope, or None for a headless type."""
    types = {p.get("type") for p in tree["physics"].values()}
    if types & HEADLESS:
        return None
    if "thermal.steady2d" in types:
        return "/api/thermal/validate", True
    if "thermal.transient2d" in types:
        return "/api/thermal/transient/validate", True
    return "/api/validate", False


def _post(client, path, doc_bytes: bytes, tagged: bool):
    tail = b',"client_revision":1,"request_seq":1}' if tagged else b"}"
    return client.post(path, content=b'{"doc":' + doc_bytes + tail, headers=JSON_BODY)


def _studio_examples():
    out = []
    for path in sorted(EXAMPLES.glob("*.json")):
        tree, found = reader.parse(path.read_bytes())
        assert tree is not None and not found, path.name
        if _route(tree) is not None:
            out.append(path.name)
    return out


STUDIO_EXAMPLES = _studio_examples()
OPTICAL_EXAMPLES = [name for name in STUDIO_EXAMPLES
                    if _route(reader.parse((EXAMPLES / name).read_bytes())[0])[0] == "/api/validate"]


def test_the_round_trip_covers_the_studio_examples():
    # every em.modes2d, em.cavity3d, heat, moisture, rotating component and 3D structure example has a Studio validation route
    assert len(STUDIO_EXAMPLES) == 38 and len(OPTICAL_EXAMPLES) == 27, STUDIO_EXAMPLES
    assert {"soi_strip.json", "cavity_box.json", "thermal_regions.json",
            "transient_thermal_uniform.json"} <= set(STUDIO_EXAMPLES)


@pytest.mark.parametrize("name", STUDIO_EXAMPLES)
def test_an_unchanged_authored_document_round_trips_byte_identical(client, name):
    raw = (EXAMPLES / name).read_bytes()
    tree, _ = reader.parse(raw)
    path, tagged = _route(tree)
    r = _post(client, path, raw, tagged)                   # the file as authored, whitespace and all
    assert r.status_code in (200, 400), r.text
    reply, found = reader.parse(r.content)
    assert not found
    if not reply["ok"]:
        # Studio's transient page shows prescribed-temperature and insulated sides only, and its
        # thermal page one thermal.steady2d entry (a multiphysics document is not a Studio page yet)
        assert name in ("transient_thermal_boundary.json", "multiphysics_heated_slab.json")
        assert reply["error"]["code"] == "unsupported_physics"
        return
    authored = _without_whitespace(raw.decode("utf-8"))
    assert ('"doc":' + authored + ',"diagnostics":').encode("utf-8") in r.content
    assert reply["doc"] == tree


def test_a_number_keeps_its_written_digits(client):
    text = (EXAMPLES / "soi_strip.json").read_text(encoding="utf-8")
    assert text.count('"effective_index_threshold": 1.45,') == 1
    written = "1.4500000000000000000000001"                   # no double holds these digits
    text = text.replace('"effective_index_threshold": 1.45,', f'"effective_index_threshold": {written},')
    r = _post(client, "/api/validate", text.encode("utf-8"), False)
    assert r.status_code == 200 and r.json()["ok"] is True, r.text
    assert f'"effective_index_threshold":{written},'.encode() in r.content
    assert reader.parse(r.content)[0]["doc"] == reader.parse(text.encode("utf-8"))[0]


@pytest.mark.parametrize("name", OPTICAL_EXAMPLES)
def test_validate_returns_every_diagnostic_of_an_accepted_document(client, name):
    raw = (EXAMPLES / name).read_bytes()
    tree, _ = reader.parse(raw)
    doc, expected = reader.check(tree)
    assert doc is not None
    reply = _post(client, "/api/validate", raw, False).json()
    assert reply["ok"] is True
    assert reply["diagnostics"] == json.loads(json.dumps([d.as_dict() for d in expected]))


def test_validate_returns_every_diagnostic_of_a_refused_document(client):
    tree, _ = reader.parse((EXAMPLES / "soi_strip.json").read_bytes())
    tree["physics"]["em1"]["vacuum_wavelength"] = "1.55 K"            # a dimension error
    tree["physics"]["em1"]["mode_cuont"] = 2                           # an unknown key
    tree["geometry"]["shapes"][0]["w"] = 0.5000001                    # off the pm grid: a warning
    tree["geometry"]["shapes"][0]["material"] = "physmat:Si3N4"         # an assumed datum: a note
    doc, expected = reader.check(tree)
    assert doc is None
    assert sorted(d.severity for d in expected) == ["error", "error", "info", "warning"], expected
    body = reader.dumps({"doc": tree}, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    reply = client.post("/api/validate", content=body, headers=JSON_BODY).json()
    assert reply["ok"] is False and "doc" not in reply
    assert reply["diagnostics"] == json.loads(json.dumps([d.as_dict() for d in expected]))
    for d in expected:
        if d.severity == "error":
            assert d.message in reply["error"]


def _builder_documents(tmp_path):
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is not installed; the cjs suite runs the builders itself")
    dump = tmp_path / "builders.json"
    static = Path(simcase.__file__).resolve().parent / "studio" / "static"     # the imported package's
    env = {**os.environ, "OPENPHYSICS_STUDIO_BUILDER_DUMP": str(dump), "OPENPHYSICS_STUDIO_STATIC": str(static)}
    done = subprocess.run([node, "--test", str(ROOT / "tests" / "simcase" / "studio_document_builders.cjs")],
                          capture_output=True, text=True, encoding="utf-8", env=env, cwd=ROOT)
    assert done.returncode == 0, done.stdout + done.stderr
    return json.loads(dump.read_text(encoding="utf-8"))


def test_every_js_builder_output_validates_in_python(tmp_path):
    docs = _builder_documents(tmp_path)
    # the heat plate (3), the Joule regions (2), the optical study (3) and the geometry lab (new,
    # 2 starters, 2 edits)
    assert len(docs) == 13, sorted(docs)
    for label, text in docs.items():
        doc, found = reader.check(text)                    # the text as the page sends it
        errors = [d for d in found if d.severity == "error"]
        if label in ("geometry lab new document", "geometry lab edited number"):
            # the lab's own new document is geometry only (the lab runs no physics, geometry_lab.md):
            # the geometry reader that `python -m simcase geometry` and the lab's route use refuses
            # nothing, and the whole-document reader names only the physics block it leaves out
            evaluate_geometry(parse_geometry(reader.parse(text)[0]))
            assert [(d.code, d.path) for d in errors] == [("E-KEY-MISSING", "physics")], label
            continue
        assert doc is not None and errors == [], (label, errors)


@pytest.mark.parametrize("name", ["coil_cylinder_impedance.json", "tm0_coax_slab.json"])
def test_the_axisymmetric_em_examples_are_refused_by_studio_by_name(client, name):
    reply = _post(client, "/api/validate", (EXAMPLES / name).read_bytes(), False).json()
    assert reply["ok"] is False and "is headless Python/CLI only" in reply["error"], reply
    assert reply["diagnostics"][0]["path"].endswith(".type")
