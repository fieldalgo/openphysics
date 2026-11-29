# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Region points that cannot fail (review of #487, finding 1).

meshloom needs one interior point per bounded region. ``geometry_curved3d._atom_point`` tries fixed
candidates; a regular odd via array covers all five (x, y) candidates of a grid rectangle and the route
ended with "internal: no interior point found". The fix keeps those candidates first (so every document
where they succeed is bit-identical, G-RP2 in test_geometry_curved3d_digests.py) and then searches:
gap midpoints between neighbouring obstacles, then an exact, pruned dyadic walk with a stated box cap.

Gates (pre-registered with the coordinator, 2026-11-29, before measuring):

- G-RP1: n x n via arrays, n = 2..7, through (z 0..2 mm) and blind (z 0..1 mm), d / pitch 0.1, 0.3, 0.5,
  0.7, 0.9, in a two-layer stack and in a plain background block (pitch 0.4 mm, h 0.2 mm, a domain of n pitches square and 2 mm, which the array fills):
  every document meshes with G1c's (a) 0 wrong-region tetrahedra against the oracle and (b2) <= 1e-12.
  Pull requests run n = 3 and 5 at d / pitch 0.9; geometry3d-full runs all 120.
- G-RP3: the reviewer's documents (a 5 x 5 array in a two-layer stack, through and blind; 3 x 3 at pitch 2
  mm; 5 x 5 in a background block) mesh, and estimate_mesh3d answers.
- G-RP4: n = 5 arrays at d / pitch 0.99 and 0.999 (through and blind), and one array whose single shifted
  via leaves a gap of 1e-4 of the pitch: each meshes with (a) 0 and (b2) <= 1e-12, or is refused with the
  coded words within the box cap. No wall-clock assertion.
The boxes visited and the depth reached are recorded (``record_property``) for every document.
"""

import os
import sys
from fractions import Fraction
from pathlib import Path

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent))
import test_geometry_curved3d as T  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402
from simcase.geometry_engine3d import build_mesh3d  # noqa: E402

FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
PITCH = Fraction(2, 5)                                  # mm
FRACTIONS = ["0.1", "0.3", "0.5", "0.7", "0.9"]
CAP_WORDS = "no interior point found within"


def _mm(v):
    v = Fraction(v)
    return int(v) if v.denominator == 1 else float(v)


def array(n, frac, *, blind=False, host="stack", shift=None):
    r = Fraction(frac) * PITCH / 2
    vias = []
    for i in range(n):
        for j in range(n):
            cx, cy = (i + Fraction(1, 2)) * PITCH, (j + Fraction(1, 2)) * PITCH
            if shift is not None and (i, j) == (0, 0):
                cx += shift
            vias.append(T._cyl(f"v{i}_{j}", _mm(cx), _mm(cy), _mm(r), 0, 1 if blind else 2, "cu"))
    side = _mm(n * PITCH)
    stack = [T._box("a", 0, side, 0, side, 0, 1, "m1"), T._box("b", 0, side, 0, side, 1, 2, "m2")]
    feats = (stack if host == "stack" else []) + vias
    return feats, "bg", (side, side, 2)


def _checked(feats, bg, grid, record_property, monkeypatch):
    """The array fills its domain (n pitches square), as the reviewer's arrays fill theirs, so every fixed
    candidate of the one grid rectangle can lie in a disk. G1c's oracle reads the module's GRID."""
    monkeypatch.setattr(T, "GRID", grid)
    assert T.allowed(feats)
    d = T.s1.doc(feats, domain=(0, grid[0], 0, grid[1], 0, grid[2]), background=bg, size="0.2 mm")
    result = build_mesh3d(d)
    search = getattr(result.complex, "point_search", [])
    record_property("searches", len(search))
    record_property("boxes", max((s["boxes"] for s in search), default=0))
    record_property("depth", max((s["depth"] for s in search), default=0))
    met = T.g1c_metrics(result, feats, bg)
    record_property("wrong", met["wrong"])
    record_property("b2", met["b2"])
    assert met["wrong"] == 0 and met["b2"] <= 1e-12, met
    return result


RP1 = [(n, f, blind, host) for host in ("stack", "block") for blind in (False, True) for n in range(2, 8)
       for f in FRACTIONS]
RP1_PR = [(n, "0.9", blind, host) for host in ("stack", "block") for blind in (False, True) for n in (3, 5)]


@pytest.mark.parametrize("n, frac, blind, host", RP1 if FULL else RP1_PR)
def test_g_rp1_via_arrays_mesh_against_the_oracle(n, frac, blind, host, record_property, monkeypatch):
    _checked(*array(n, frac, blind=blind, host=host), record_property, monkeypatch)


def _reviewer(name):
    """The reviewer's documents (mm): 10 x 10 x 2 with layers a/b, 25 cylinders at 1..9, r 0.5."""
    layers = {"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "a", "thickness": 1, "material": "m1"}, {"name": "b", "thickness": 1, "material": "m2"}]}
    if name == "3 x 3 at pitch 2 in a 6 mm stack":
        vias = [T._cyl(f"v{i}{j}", 1 + 2 * i, 1 + 2 * j, 0.5, 0, 2, "cu") for i in range(3) for j in range(3)]
        return T.s1.doc([layers] + vias, domain=(0, 6, 0, 6, 0, 2), background="bg", size="0.5 mm")
    z1 = 1 if name.startswith("blind") else 2
    vias = [T._cyl(f"v{i}{j}", 1 + 2 * i, 1 + 2 * j, 0.5, 0, z1, "cu") for i in range(5) for j in range(5)]
    feats = vias if name == "5 x 5 in a background block" else [layers] + vias
    return T.s1.doc(feats, domain=(0, 10, 0, 10, 0, 2), background="bg", size="0.5 mm")


@pytest.mark.parametrize("name", ["5 x 5 through a two-layer stack", "blind 5 x 5 in a two-layer stack",
                                  "3 x 3 at pitch 2 in a 6 mm stack", "5 x 5 in a background block"])
def test_g_rp3_the_reviewer_s_documents_mesh_and_are_estimated(name, record_property):
    from simcase import estimate_mesh3d
    d = _reviewer(name)
    estimate = estimate_mesh3d(d)
    assert estimate is not None
    result = build_mesh3d(d)
    record_property("tets", len(result.mesh.tets))
    assert len(result.mesh.tets) > 0


RP4 = [(f, blind) for f in ("0.99", "0.999") for blind in (False, True)]


def _meshes_or_is_refused_within_the_cap(feats, bg, grid, record_property, monkeypatch):
    try:
        _checked(feats, bg, grid, record_property, monkeypatch)
    except GeometryError as err:
        record_property("refused", str(err))
        assert err.code == "E-CONTRACT" and CAP_WORDS in str(err), str(err)
        assert err.path is not None


@pytest.mark.parametrize("frac, blind", RP4)
def test_g_rp4_nearly_touching_arrays(frac, blind, record_property, monkeypatch):
    _meshes_or_is_refused_within_the_cap(*array(5, frac, blind=blind), record_property, monkeypatch)


def test_g_rp4_one_gap_of_1e_4_pitch(record_property, monkeypatch):
    # d / pitch 0.9: neighbours 0.04 mm apart; shifting v0_0 by +0.04 - 1e-4 pitch leaves a 4e-5 mm gap
    shift = PITCH / 10 - PITCH / 10000
    _meshes_or_is_refused_within_the_cap(*array(5, "0.9", shift=shift), record_property, monkeypatch)
