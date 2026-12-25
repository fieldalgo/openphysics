# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""/api/validate's refusal of a headless document carries a coded diagnostic, its words unchanged.

Every other refused /api/validate reply carries ``diagnostics`` with a code and a path; the refusal of a
format 0.3 document whose physics Studio does not take (headless Python/CLI kinds) carried only its
``error`` sentence. It now also carries one ``E-CONTRACT`` diagnostic at ``physics.<name>.type`` whose
message is that sentence. The ``error`` string is byte-identical to what it was.
"""
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
HEADLESS = {"thermal_slab": "thermal.steady2d", "transient_thermal_regions": "thermal.transient2d",
            "electric_rectangle": "electric.steady2d", "joule_rectangle": "joule.steady2d",
            "joule_temperature": "joule.temperature2d", "elastic_plate": "mechanics.elasticity2d",
            "thermoelastic_bar": "mechanics.thermoelastic2d",
            "response_spectrum_cantilever": "mechanics.response_spectrum3d",
            "random_vibration_cantilever": "mechanics.random_vibration3d",
            "prestressed_harmonic_tension_bar": "mechanics.prestressed_harmonic3d",
            "thermoelectric_generator_leg": "thermoelectric.steady3d",
            "thermoelectric_pulse_cooling": "thermoelectric.transient3d",
            "phase_field_edge_crack": "mechanics.phase_field_fracture2d",
            "laminate_damage_strip": "mechanics.laminate_damage2d",
            "fsi_flap_steady": "fsi.steady2d", "richards_rain_ditch": "flow.richards2d",
            "compressible_wedge_oblique_shock": "flow.compressible2d", "mhd_duct_thick_walls": "flow.mhd_duct2d",
            "mhd_pump2d": "flow.mhd2d", "mhd_magnet_exit3d": "flow.mhd3d",
            "mhd_duct_heat_entry": "thermal.mhd_duct2d",
            "shell_roof_snap_through": "mechanics.shell_large_displacement3d",
            "prestressed_modes_tension_bar": "mechanics.prestressed_modes3d",
            "rotating_overhung_rotor": "mechanics.rotating_modes3d",
            "rotating_blade_oblique": "mechanics.rotating_modes3d",
            "cyclic_fan_modes": "mechanics.cyclic_modes3d",
            "cyclic_heated_ring_modes": "mechanics.cyclic_modes3d",
            "cyclic_fan_blade_force": "mechanics.cyclic_elasticity3d"}


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    return TestClient(server.app, raise_server_exceptions=False)


@pytest.mark.parametrize("example,kind", sorted(HEADLESS.items()))
def test_the_headless_refusal_is_coded_at_the_entry_s_type(client, example, kind):
    raw = (ROOT / "examples/simcase" / f"{example}.json").read_bytes()
    doc = json.loads(raw)
    name = next(n for n, p in doc["physics"].items() if p.get("type") == kind)
    reply = client.post("/api/validate", content=b'{"doc": ' + raw + b"}", headers={"Content-Type": "application/json"})
    assert reply.status_code == 200
    body = reply.json()
    error = f"Studio unsupported: {kind} is headless Python/CLI only"
    assert body["ok"] is False and body["error"] == error            # the words as before, byte for byte
    assert set(body) == {"ok", "error", "diagnostics"}
    assert [(d["code"], d["severity"], d["path"], d["message"]) for d in body["diagnostics"]] == [
        ("E-CONTRACT", "error", f"physics.{name}.type", error)]
    # the reply bytes hold the error exactly as written before this change
    assert b'"error":"' + error.encode() + b'"' in reply.content


def test_a_name_that_needs_quoting_is_quoted_in_the_path(client):
    doc = json.loads((ROOT / "examples/simcase/thermal_slab.json").read_text(encoding="utf-8"))
    (old, entry), = doc["physics"].items()
    doc["physics"] = {"heat 1": entry}
    body = client.post("/api/validate", json={"doc": doc}).json()
    assert body["ok"] is False and body["diagnostics"][0]["path"] == 'physics["heat 1"].type'
