# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A version 7 document runs heat as a version 6 document does (cad_document_v7.md section 11):
the document is the only source of materials and heat sources, and it is not upgraded in memory.
These tests stop before the worker; a version 7 replay needs the protocol 6 worker."""
import pytest

from simcase.studio import cad_heat, cad_mesh


def document(version, **more):
    doc = {"format": "openphysics-cad", "version": version, "name": "m", "unit": "mm", "next_id": 3}
    if version == 7:
        doc["files"] = []
    doc.update(workplanes=[], commands=[], materials=[], bodies=[], interfaces=[], conditions=[])
    doc.update(more)
    return doc


class Jobs:
    def claim_slot(self, run_id):
        pytest.fail("the run reached the solver")


@pytest.mark.parametrize("field", ["conductivity", "heat_source_density"])
@pytest.mark.parametrize("version", [6, 7])
def test_the_request_cannot_carry_materials_or_sources(version, field):
    reply = cad_heat.run(document(version), h_mm=1, **{field: 10}, jobs=Jobs())
    assert reply["code"] == "CAD_SCHEMA" and reply["path"] == "/" + field
    assert reply["refused"] == f"A version {version} document carries its own materials and heat sources."


@pytest.mark.parametrize("version", [6, 7])
def test_an_unresolved_condition_blocks_the_run(version):
    condition = {"id": "bc2", "kind": "fixed_temperature", "kelvin": 300, "faces": [],
                 "unresolved": [{"face": "body1/import2/face/31", "reason": "deleted"}]}
    reply = cad_heat.unresolved_refusal(document(version, conditions=[condition]))
    assert reply["code"] == "CAD_UNRESOLVED" and reply["condition"] == "bc2"
    assert reply["face"] == "body1/import2/face/31"


@pytest.mark.parametrize("version", [6, 7])
def test_the_document_is_meshed_as_written(monkeypatch, version):
    seen = {}

    def no_upgrade(doc):
        pytest.fail("a version 6 or 7 document was upgraded in memory")

    def prepare(doc, h_mm=None, curve_tolerance_mm=None, model=None):
        seen.update(doc=doc, model=model)
        return None, {"ok": False, "code": "STUB", "refused": "stop"}
    monkeypatch.setattr(cad_heat, "upgrade_to_v6", no_upgrade)
    monkeypatch.setattr(cad_mesh, "prepare", prepare)
    doc = document(version)
    assert cad_heat.run(doc, h_mm=1, jobs=Jobs())["code"] == "STUB"
    assert seen["doc"] is doc and seen["model"] is doc


def test_a_version_5_run_still_takes_its_conductivity():
    assert cad_heat._request_refusal({"version": 5}, cad_heat.ABSENT, cad_heat.ABSENT)["code"] == "CAD_HEAT_K"
    assert cad_heat._request_refusal({"version": 5}, 10, cad_heat.ABSENT) is None
