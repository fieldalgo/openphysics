# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The documents and run records that the page's checks of natural frequencies under load read.

``model3d-prestressed-unstable-run-record.json``: a bar pressed past the load that buckles it on its static supports.
``model3d-prestressed-released-run-record.json``: ten-node elements, a warmed bar let go at one wall. The bars are 10 mm
by 14 mm, so that no two bending modes share a
frequency, and the loads are on no symmetry plane, so that no two nodes share the largest displacement. ``test_studio_prestressed_modes3d.py`` checks that the records
are the route's. ``python tests/simcase/studio_prestressed3d_fixtures.py`` writes them, on purpose only."""
import json
import time
from pathlib import Path

FIXTURES = Path(__file__).parent / "studio_session_fixtures"
EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "prestressed_modes_tension_bar.json"


def _bar(length, **entry):
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    component = data["geometry"]["components"]["bar"]
    component["domain"].update(ymax=14, zmax=length)
    component["features"][0]["layers"][0]["thickness"] = length
    data["physics"]["bar"] = {"type": "mechanics.prestressed_modes3d", "mode_count": 3, **entry}
    data["mesh"]["element_size"] = "10 mm"
    return data


def unstable():
    return _bar(60, supports={"z0": "fixed", "z1": "fixed"}, prestress_supports={"z0": "fixed"},
                traction={"z1": ["40 MPa", "20 MPa", "-8 GPa"]}, element_order=1)


def released():
    data = _bar(40, supports={"z0": "fixed"}, prestress_supports={"z0": "fixed", "z1": "fixed"}, element_order=2,
                gauge_pressure={"left": "2 MPa"}, stress_free_temperature="300 K",
                prescribed_temperature={"z0": "340 K", "z1": "340 K"})
    data["materials"]["steel"].update(thermal_conductivity="50 W/(m K)", linear_expansion_coefficient="12e-6 1/K")
    return data


CASES = {"model3d-prestressed-unstable-run-record.json": (unstable, "h3d-0000000b0001", "W-PRESTRESS-UNSTABLE"),
         "model3d-prestressed-released-run-record.json": (released, "h3d-0000000b0002", "W-PRESTRESS-SUPPORT-RELEASED")}


def main():
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    client = TestClient(app)
    for name, (make, run_id, _code) in CASES.items():
        found = client.post("/api/model3d/run", json={"doc": make()}).json()["run"]
        while (status := client.get(f"/api/model3d/runs/{found}").json())["status"] == "running":
            time.sleep(0.05)
        assert status["status"] == "done", status["error"]
        text = client.get(f"/api/model3d/runs/{found}/record").text.replace(found, run_id)
        (FIXTURES / name).write_text(text, encoding="utf-8")
        print(name, len(text), [w["code"] for w in json.loads(text)["warnings"]])
    model3d_api.jobs.shutdown()


if __name__ == "__main__":
    main()
