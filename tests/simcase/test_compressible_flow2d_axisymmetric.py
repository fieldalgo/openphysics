# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""flow.compressible2d with an axisymmetric component ((r, z), no swirl, totals over the full revolution): a uniform
Mach 2 pipe keeps its state and gives the exact totals, the symmetry axis takes no condition, and the inputs that
would put gas through the axis are refused (axisymmetric registration, section 4)."""
import copy
import math

import numpy as np
import pytest

from simcase import Document, run
from simcase.diagnostics import DocumentError

G, R = 1.4, 287.05
RHO = 1e5 / (R * 300.0)
A = math.sqrt(G * R * 300.0)
W = 2.0 * A
STATE = {"mass_density": f"{RHO!r} kg/m^3", "velocity": ["0 m/s", f"{W!r} m/s"], "pressure": "100000 Pa"}
INFLOW = {"mass_density": STATE["mass_density"], "prescribed_velocity": STATE["velocity"], "pressure": "100000 Pa"}


def pipe(**entry):
    """A pipe of radius 0.25 m and length 0.5 m on the axis, uniform Mach 2 air in through z = 0 and out at z = 0.5."""
    e = {"initial": STATE, "supersonic_inflow": {"bottom": INFLOW}, "supersonic_outflow": ["top"],
         "slip_wall": ["right"], "end_time": f"{11 * 0.5 / (W + A)!r} s"}
    e.update(entry)
    return {"openphysics": "0.3", "name": "pipe",
            "geometry": {"version": 1, "components": {"pipe": {
                "dimension": "axisymmetric", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": 0.25, "ymin": 0, "ymax": 0.5},
                "background": {"material": "air"}, "features": []}}},
            "materials": {"air": {"heat_capacity_ratio": 1.4, "specific_gas_constant": "287.05 J/(kg K)",
                                  "source": "calorically perfect air"}},
            "physics": {"gas": {"type": "flow.compressible2d", **e}}, "mesh": {"element_size": "62.5 mm"},
            "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


@pytest.fixture(scope="module")
def solved():
    d = Document.from_dict(pipe())
    d.validate()
    return d, run(d, verbose=False)


def test_a_uniform_pipe_keeps_its_state_and_gives_the_totals_over_the_revolution(solved):
    d, r = solved
    s = r.summary()
    area = math.pi * 0.25 ** 2
    assert s["coordinate_system"] == "axisymmetric" and r.field_layout == "compressible-axisymmetric-p0-v1"
    assert s["boundary_mass_flow"]["bottom"]["mean"]["unit"] == "kg/s"
    assert s["boundary_mass_flow"]["bottom"]["mean"]["value"] == pytest.approx(-RHO * W * area, rel=1e-12)
    assert s["boundary_mass_flow"]["top"]["mean"]["value"] == pytest.approx(RHO * W * area, rel=1e-12)
    assert s["boundary_force"]["top"]["values"][1] == pytest.approx((RHO * W * W + 1e5) * area, rel=1e-12)
    assert s["boundary_force"]["top"]["values"][0] == 0.0
    assert "boundary_impulse" in s and "boundary_mass_flow_per_depth" not in s
    assert s["boundary_mean_pressure"]["top"]["value"] == pytest.approx(1e5, rel=1e-12)
    assert s["steady_state"]["settled"] is True and s["steady_state"]["inflow_shocked"] is False
    assert r.inflow_mass_flow_ratio("bottom") == pytest.approx(1.0, rel=1e-9)     # weighted by 2 pi r ds
    assert r.solved.shocked_inflow_edges_at_end_by_tag["bottom"][0] == 0
    sol = r.solved
    assert max(float(np.max(np.abs(sol.pressure[-1] / 1e5 - 1))), float(np.max(np.abs(sol.density[-1] / RHO - 1)))) \
        <= 1e-12
    assert r.field_specs()["velocity"]["components"] == ["r", "z"]
    assert "axis" in s["mesh"]["boundary_tags"] and "axis" not in s["conditions"]
    assert [x.code for x in d.diagnostics] == ["I-EXPLICIT-COST"]
    assert any("over the revolution" in line for line in r.log)


@pytest.mark.parametrize("change, path, code", [
    ({"slip_wall": ["right", "axis"]}, "physics.gas.slip_wall[1]", "E-CONTRACT"),
    ({"supersonic_inflow": {"bottom": {**INFLOW, "prescribed_velocity": ["10 m/s", f"{W!r} m/s"]}}},
     "physics.gas.supersonic_inflow.bottom.prescribed_velocity", "E-INFLOW-DIRECTION"),
    ({"supersonic_inflow": None, "supersonic_outflow": ["top"], "subsonic_inflow": {
        "bottom": {"total_pressure": "200000 Pa", "total_temperature": "300 K", "flow_direction": [0.1, 1]}}},
     "physics.gas.subsonic_inflow.bottom.flow_direction", "E-INFLOW-DIRECTION"),
])
def test_what_would_put_gas_through_the_axis_is_refused(change, path, code):
    doc = pipe(**change)
    if doc["physics"]["gas"].get("supersonic_inflow") is None:
        doc["physics"]["gas"].pop("supersonic_inflow")
    with pytest.raises(DocumentError) as info:
        Document.from_dict(doc).validate()
    assert (info.value.code, info.value.path) == (code, path)


def test_a_periodic_pair_translates_along_z_only():
    doc = pipe(supersonic_inflow=None, supersonic_outflow=None,
               periodic=[{"tags": ["bottom", "top"], "translation": ["0.1 m", "0.5 m"]}])
    for key in ("supersonic_inflow", "supersonic_outflow"):
        doc["physics"]["gas"].pop(key)
    with pytest.raises(DocumentError) as info:
        Document.from_dict(doc).validate()
    assert (info.value.code, info.value.path) == ("E-DOMAIN", "physics.gas.periodic[0].translation")
    ok = copy.deepcopy(doc)
    ok["physics"]["gas"]["periodic"][0]["translation"] = ["0 m", "0.5 m"]
    Document.from_dict(ok).validate()


def test_the_summary_text_names_the_coordinates():
    from simcase.compressible_flow2d import summary_text
    d = Document.from_dict(pipe())
    text = summary_text(d)
    assert "axisymmetric (r, z), totals over the full revolution" in text
    assert "compressible-axisymmetric-p0-v1" in text


@pytest.mark.slow
@pytest.mark.parametrize("name, codes", [("compressible_cone_taylor_maccoll", {"I-EXPLICIT-COST"}),
                                         ("compressible_conical_nozzle", {"I-EXPLICIT-COST", "I-STARTUP-MISUSE"})])
def test_the_axisymmetric_examples_run_settled_with_their_codes(name, codes):
    # coarse meshes to see the shape (the page says so): settled, no warning, the mass flow balanced over the revolution
    from simcase import examples
    d = Document.from_dict(copy.deepcopy(examples.EXAMPLES[name]))
    r = run(d, verbose=False)
    s = r.summary()
    assert {x.code for x in d.diagnostics} == codes
    assert s["steady_state"]["settled"] is True and s["coordinate_system"] == "axisymmetric"
    flows = {t: v["mean"]["value"] for t, v in s["boundary_mass_flow"].items()}
    inflow = -min(flows.values())
    assert abs(sum(flows.values())) <= 1e-3 * inflow
    if name == "compressible_conical_nozzle":
        choked = math.pi * 0.1 ** 2 * 5e5 * math.sqrt(G / (R * 300.0)) * (2 / (G + 1)) ** ((G + 1) / (2 * (G - 1)))
        assert inflow == pytest.approx(choked, rel=2e-2)         # -0.86 % on this mesh
    else:
        assert inflow == pytest.approx(1.1612 * 694.44 * math.pi * 1.0, rel=1e-9)   # its inflow through z = 0, r <= 1 m


@pytest.mark.slow
def test_the_wall_words_of_an_axisymmetric_run_that_still_changes():
    """The W-NOT-STEADY wall words read the totals over the revolution (they read the planar per-depth records and
    raised AttributeError before)."""
    import json
    from pathlib import Path
    d = json.loads((Path(__file__).resolve().parents[2] / "examples/simcase/compressible_cone_taylor_maccoll.json")
                   .read_text(encoding="utf-8"))
    d["physics"]["gas"]["end_time"] = "0.002 s"                  # a sixth of the example's: still changing
    r = run(Document.from_dict(d), verbose=False)
    found = [x for x in r.doc.diagnostics if x.code == "W-NOT-STEADY"]
    assert found and "still changing" in found[0].message
    assert "per metre of depth" not in found[0].message
