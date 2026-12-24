# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the two checks before meshing found is kept for the next run on the same mesh (cad_stage7d2.md section 6).

``cad_mesh._counts`` keeps that no two bodies nearly touch (near_contact_gap) and the expected tetrahedra
(estimate_tetrahedra), under the mesh key's identity and what else the two read. Each test counts the calls that
work them out: a kept answer makes none, and anything either one reads makes both again. A refusal is never
kept, and the limits are compared each time.

The tests need the CAD worker and the compiled mesher; without them they are skipped, not passed.
"""
import copy
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import cad_enclosure_docs as D  # noqa: E402
import cad_worker  # noqa: E402

from simcase.studio import cad_limits, cad_mesh, cad_reuse  # noqa: E402

H = 2.0


@pytest.fixture(autouse=True)
def calls(monkeypatch):
    """The names of the checks worked out, in order."""
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")
    cad_mesh._counts.clear()
    made = []
    for name in ("near_contact_gap", "estimate_tetrahedra"):
        monkeypatch.setattr(cad_mesh, name, lambda *a, _f=getattr(cad_mesh, name), _n=name: made.append(_n) or _f(*a))
    yield made
    cad_mesh._counts.clear()


BOTH = ["near_contact_gap", "estimate_tetrahedra"]


def model(case):
    """The construction as a version 7 document, which has materials and mesh sizes of bodies."""
    return dict(D.CASES[case](), version=7, materials=[], bodies=[], interfaces=[], files=[])


def checks(doc, h=H, tol=None):
    prepared, refusal = cad_mesh.prepare(copy.deepcopy(doc), h, tol)
    if refusal:
        return refusal
    return cad_mesh.limits_before_meshing(prepared, (cad_limits.solve_kinds(None), 0))


def test_the_same_model_is_checked_once(calls):
    doc = model("box_in_box")
    first = checks(doc)
    assert first[1] is None and calls == BOTH
    assert checks(doc) == first and calls == BOTH
    cad_reuse.clear()
    assert checks(doc) == first and calls == BOTH * 2


def test_what_neither_check_reads_takes_the_kept_answer(calls):
    doc = model("box_in_box")
    first = checks(doc)
    doc["name"] = "Another name"
    doc["materials"] = [dict(id="mat90", name="k", thermal_conductivity=2.0)]
    doc["bodies"] = [dict(body="body3", material="mat90")]
    assert checks(doc) == first and calls == BOTH


def sized(doc, size=1.5):
    doc["bodies"] = [dict(body="body3", mesh_size=size)]


@pytest.mark.parametrize("change", ["h", "curve tolerance", "body size", "body size by one bit", "body"])
def test_what_a_check_reads_misses_the_kept_answer(calls, change):
    doc = model("box_in_sphere" if change == "curve tolerance" else "box_in_box")
    if change == "body size by one bit":
        sized(doc)
    checks(doc)
    kept = len(cad_mesh._counts)
    assert calls == BOTH and kept == 1
    h, tol = H, None
    if change == "h":
        h = math.nextafter(H, 3)
    elif change == "curve tolerance":
        tol = 0.05
    elif change == "body size":
        sized(doc)
    elif change == "body size by one bit":
        sized(doc, math.nextafter(1.5, 2))
    else:
        doc = model("two_parts_in_box")
    checks(doc, h, tol)
    assert calls == BOTH * 2


@pytest.mark.parametrize("name", ["GAP_FRACTION", "GAP_SAMPLES", "THIN_SIZE", "THIN_FLOOR", "LOCKED_THIN_TETRAHEDRA",
                                  "SURFACE_GRADING_TETRAHEDRA", "TETRAHEDRA_PER_VOLUME", "ADAPTER_VERSION"])
def test_each_number_of_the_checks_is_in_the_key(calls, monkeypatch, name):
    doc = model("box_in_box")
    checks(doc)
    monkeypatch.setattr(cad_mesh, name, getattr(cad_mesh, name) * 2)
    checks(doc)
    assert calls == BOTH * 2


@pytest.mark.parametrize("what", ["volume", "box", "contact"])
def test_what_the_mesh_key_leaves_out_is_in_the_key(calls, what):
    """The estimate reads each body's exact volume and box, and a mesh_size face the contacts it lies in; the mesh
    key has none of the three."""
    prepared, refusal = cad_mesh.prepare(model("box_in_box"), H, None)
    assert refusal is None, refusal
    solid = copy.deepcopy(prepared["solid"])
    measure = solid["bodies"][0]["measure"]
    if what == "volume":
        measure["volume"] *= 2
    elif what == "box":
        measure["bbox"]["max"][0] += 1
    else:
        solid["contacts"][0]["faces"] = []
    other = dict(prepared, solid=solid)
    assert cad_mesh.mesh_key(other) == cad_mesh.mesh_key(prepared)
    assert cad_mesh._counts_key(other) != cad_mesh._counts_key(prepared)
    a, b = cad_mesh.limits_before_meshing(prepared), cad_mesh.limits_before_meshing(other)
    assert calls == BOTH + ["estimate_tetrahedra"] and (what != "volume" or b[0] > a[0])


def test_a_gap_is_refused_anew_each_time(calls):
    doc = D.part_smaller(d=0.1)
    first = checks(doc)
    assert first["code"] == "CAD_MESH_UNSUPPORTED" and first["params"]["reason"] == "gap", first
    assert checks(doc) == first and calls == ["near_contact_gap"] * 2 and not cad_mesh._counts


def test_the_limits_are_those_of_now(calls, monkeypatch):
    """No limit is kept: a lower one refuses a model whose counts are kept, with the numbers of a server that keeps
    nothing, and the old one accepts it again."""
    doc = model("box_in_box")
    first = checks(doc)
    # the mesh route's element limit is the heat and electric one (cad_document_v16.md section 24)
    for module, name, value, reason in ((cad_mesh, "HEAT_ELECTRIC_LIMIT", 10, "elements"),
                                        (cad_limits, "limit_mb", lambda: 100, "memory")):
        with monkeypatch.context() as m:
            m.setattr(module, name, value)
            kept = checks(doc)
            assert calls == BOTH
            cad_mesh._counts.clear()
            assert kept == checks(doc) and kept[1]["params"]["reason"] == reason, kept
        calls.clear()
        cad_mesh._counts.clear()
        assert checks(doc) == first and checks(doc) == first and calls == BOTH
        calls[:] = BOTH


def test_an_estimate_over_the_element_limit_is_not_kept(calls):
    doc = model("box_in_box")
    first = checks(doc, 0.05)
    assert first[1]["params"]["reason"] == "elements", first
    assert checks(doc, 0.05) == first and calls == ["near_contact_gap", "estimate_tetrahedra", "estimate_tetrahedra"]


def test_the_answers_kept_are_bounded(calls, monkeypatch):
    monkeypatch.setattr(cad_mesh, "COUNTS_KEPT", 2)
    doc = model("box_in_box")
    for h in (2.0, 2.1, 2.2):
        checks(doc, h)
    assert len(cad_mesh._counts) == 2
    calls.clear()
    checks(doc, 2.2)
    assert not calls
    checks(doc, 2.0)
    assert calls == BOTH
