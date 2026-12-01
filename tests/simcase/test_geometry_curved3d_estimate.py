# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Thin curved pieces in the element estimate, and meshloom's errors with a path (review of #487, finding 3).

The general route's estimate (T = 6.3 sum(V / s^3)) saw prism gaps only, so a 1 um tall disk at h 1 mm was
estimated at 680 tetrahedra and ran meshloom to its point cap (318 s, then an uncoded RefineError). The
estimate now adds the curved pieces' thin terms: each cylinder (t = min(height, 2r)), the gap between a cap
and the next level beyond it, each annulus between nested cylinders (t = the radial gap) and each sphere and
spherical shell (t = 2r, or the radial gap), counted with s = min(h, 1.2 t) as the prism route counts thin
gaps. The estimate and its E-MESH-ESTIMATE refusal come before the region points, so a piece too thin for its
size is refused as thin, cheaply, first. meshloom's errors carry the path of the latest feature their facets
name.

The registered design also had a floor of 6 tetrahedra per hand-off point. It contradicted G-T3: P6 coax at
h 0.2 went from 1855.5 to 3024 (built: 1992 tetrahedra, 504 hand-off points). G-T3 is recorded FAILED for
that design; the floor was dropped after that result (2026-11-29), and the gates below are those of the thin
terms alone, each run once.

Gates (pre-registered 2026-11-29, before measuring):

- G-T1: the 1 um tall disk and the 1 um annulus at h 1 mm are refused with E-MESH-ESTIMATE before meshing:
  meshloom is not called (monkeypatched to raise).
- G-T2: for the 0.1 and 0.01 mm tall disks, which mesh, estimate / tetrahedra lies in [0.25, 4]. A miss is
  recorded failed; nothing is retuned.
- G-T3: the estimate equals its recorded value on G1c's 25 PR seeds, the SCOPE cases and P6 at h 0.2
  (``geometry3d_slice5_estimates.json``, written by
  ``python tests/simcase/test_geometry_curved3d_estimate.py --record``), exactly: a pin, so that any change
  to the estimate on these documents is seen and recorded on purpose. When the thin terms came, it showed
  them leaving these documents (no curved piece thinner than 1.2 h) unchanged. It was recorded again with
  the sampled surfaces' grading term (2026-12-01; before: blob e2827c89), which moves 33 of the 35, once all
  35 documents meshed within built / new estimate in [0.5, 2.0] (0.762-1.311; before 1.006-1.475).
"""

import json
import sys
from pathlib import Path

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent))
import test_geometry_curved3d as T  # noqa: E402
import test_geometry_curved3d_digests as D  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402
from simcase.geometry_engine3d import _prepare, build_mesh3d  # noqa: E402

ESTIMATES = Path(__file__).with_name("geometry3d_slice5_estimates.json")
DOMAIN = (0, 6, 0, 6, 0, 3)


def disk(t_mm):
    """The reviewer's case: a cylinder r 1 mm, t tall, on a box, at h 1 mm."""
    feats = [T._box("blk", 0, 6, 0, 6, 0, 1, "m1"), T._cyl("via", 3, 3, 1, 1, 1 + t_mm, "cu")]
    return T.s1.doc(feats, domain=DOMAIN, background="bg", size="1 mm")


def annulus(gap_mm):
    feats = [T._cyl("ring", 3, 3, 1 + gap_mm, 0, 1, "m1"), T._cyl("core", 3, 3, 1, 0, 1, "cu")]
    return T.s1.doc(feats, domain=DOMAIN, background="bg", size="1 mm")


@pytest.mark.parametrize("make", [lambda: disk(0.001), lambda: annulus(0.001)], ids=["1 um disk", "1 um annulus"])
def test_g_t1_a_thin_curved_piece_is_refused_before_meshing(make, monkeypatch):
    def no_meshing(*a, **k):
        raise AssertionError("meshloom was called")
    monkeypatch.setattr(meshloom, "generate3d", no_meshing)
    with pytest.raises(GeometryError) as err:
        build_mesh3d(make())
    assert (err.value.code, err.value.path) == ("E-MESH-ESTIMATE", "mesh.element_count_limit")


@pytest.mark.parametrize("t_mm", [0.1, 0.01])
def test_g_t2_the_estimate_is_within_a_factor_4_of_the_mesh(t_mm, record_property):
    result = build_mesh3d(disk(t_mm))
    ratio = result.estimate / len(result.mesh.tets)
    record_property("estimate", result.estimate)
    record_property("tets", len(result.mesh.tets))
    record_property("ratio", ratio)
    assert 0.25 <= ratio <= 4, (result.estimate, len(result.mesh.tets))


def _estimate(doc):
    return _prepare(doc)[2].estimate


NAMES = list(D.documents())


@pytest.mark.parametrize("name", NAMES)
def test_g_t3_the_estimate_matches_its_record(name):
    recorded = json.loads(ESTIMATES.read_text(encoding="utf-8"))
    assert _estimate(D.documents()[name]) == recorded[name], name


def test_a_meshloom_error_names_the_feature_path(monkeypatch):
    """meshloom's errors carry the path of the latest feature their facets name (path None before)."""
    def refine(points, facets, *a, **k):
        raise meshloom.RefineError(f"refinement could not meet the bound near facet {len(facets) - 1}")
    monkeypatch.setattr(meshloom, "generate3d", refine)
    with pytest.raises(GeometryError) as err:
        build_mesh3d(disk(0.5))
    assert err.value.code == "E-CONTRACT"
    assert err.value.path is not None and err.value.path.startswith("geometry.components.c"), err.value.path
    assert "meshloom RefineError" in str(err.value)


if __name__ == "__main__" and sys.argv[1:] == ["--record"]:
    out = {name: _estimate(doc) for name, doc in D.documents().items()}
    ESTIMATES.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print(len(out), "estimates recorded")
