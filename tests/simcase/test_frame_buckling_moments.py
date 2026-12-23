# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.frame_buckling3d`` with loads that bend the frame: the L-shaped strip of Code_Aster SSLL105 (published:
0.680 N and 1.088 N) as a document, equal to the engine's call to the last bit; and Studio's record of the warnings."""
import numpy as np
import pytest
from galerkin.frame3d import Member, rectangle_section, solve_frame_buckling_3d
from simcase import Document, run



def strip(force=(-1, 0, 0), **entry):
    return {"openphysics": "0.3", "name": "L-shaped strip",
            "materials": {"alloy": {"youngs_modulus": "71240 MPa", "poisson_ratio": 0.31}},
            "geometry": {"frame": {
                "version": 1,
                "length_unit": "mm", "nodes": {"A": [0, 0, 0], "B": [240, 0, 0], "C": [240, -240, 0]},
                "sections": {"strip": {"shape": "rectangle", "width": "30 mm", "height": "0.6 mm"}},
                "members": {name: {"start": a, "end": b, "section": "strip", "material": "alloy",
                                   "orientation": [1, 1, 0]}
                            for name, a, b in (("foot", "A", "B"), ("arm", "B", "C"))},
                "subdivision_count": 10}},
            "physics": {"frame": {"type": "mechanics.frame_buckling3d", "held": {"A": ["clamped"]}, "mode_count": 1,
                                  "nodal_loads": [{"node": "C", "force": {"unit": "N", "values": list(force)}}],
                                  **entry}}}


@pytest.mark.parametrize("sign, published", [(-1, 0.680), (1, 1.088)])
def test_the_strip_buckles_sideways(sign, published):
    result = run(Document.from_dict(strip((sign, 0, 0))), verbose=False)
    assert result.solved.load_factor[0] == pytest.approx(published, rel=0.02)
    assert result.summary()["load_factor"]["values"][0] == result.solved.load_factor[0]
    assert not [d for d in result.doc.diagnostics if d.severity == "warning"]


def test_d1_the_document_is_the_engine_s_call():
    result = run(Document.from_dict(strip()), verbose=False)
    model = result.model
    section = rectangle_section(width=30e-3, height=0.6e-3, poisson_ratio=0.31)
    members = [Member(m.start, m.end, section=section, youngs_modulus=71240e6, shear_modulus=71240e6/(2*1.31),
                      orientation=(1, 1, 0)) for m in model.members]
    direct = solve_frame_buckling_3d(model.nodes, members, held={0: "clamped"},
                                     force={model.node_index["C"]: (-1.0, 0, 0)}, mode_count=1)
    for name in ("load_factor", "buckling_displacement", "buckling_rotation", "torsion_energy_fraction"):
        assert np.array_equal(getattr(result.solved, name), getattr(direct, name)), name


def test_the_summaries_say_what_is_left_out():
    document = Document.from_dict(strip())
    assert "loads act on the members' axes" in document.summary()
    note = run(document, verbose=False).summary()["load_factor_note"]
    assert "top flange" in note and "snaps through" in note and "4.0 %" in note


def test_studio_keeps_the_warnings_of_a_run():
    pytest.importorskip("fastapi")
    from simcase.studio import frame_runs, run_warnings
    document = strip()
    assert "warnings" not in frame_runs.record_body(run(Document.from_dict(document), verbose=False))
    document["materials"]["alloy"]["youngs_modulus"] = "1e20 Pa"
    body = frame_runs.record_body(run(Document.from_dict(document), verbose=False))
    assert [w["code"] for w in body["warnings"]] == ["W-MAGNITUDE"] and run_warnings.KEYS == tuple(body["warnings"][0])
