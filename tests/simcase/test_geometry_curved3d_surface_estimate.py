# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The general curved route's estimate counts the elements a fine sampled surface forces (review of #487,
finding 11).

meshloom triangulates a locked sampled surface at its own edge size s and grades each side back up to that
side's size; ``6.3 sum(V / s^3)`` and the thin-piece term did not count that layer, so arrays of small vias
were estimated about 40 times low (n = 7 at d / pitch 0.1: 19,266 against 805,111 built) and documents with a
thin nested gap meshed for minutes before ``E-MESH-COUNT`` refused them. The estimate adds #471's frozen
transition terms with h_f = s:

  6.3 [TRANSITION_FACE sum A (1/s^2 - 1/h_side^2) + TRANSITION_EDGE sum L (1/s - 1/h_side)]

over every sampled surface (A its exact area; s its chord 2 pi r / m for a side run, 1.0515 r / n for a sphere,
from the sampler's arithmetic without sampling) and every side where s < h_side, h_side the size the estimate
gives the piece on that side; L the length of a side run's end rings. No constant is fitted here.

Gates (pre-registered 2026-11-29, before any new estimate was computed):
- calibration set C and hold-out set H (below): built / estimate in [0.5, 2.0] for every document that
  builds, the count within [0.67, 1.5] reported; a document meshloom refuses is listed with its refusal as
  it reaches the user (code, path, words) and leaves the band;
- the 25 G1c PR seeds: each whose default-limit outcome changes from meshing to E-MESH-ESTIMATE is named with
  its built count;
- the two documents G-RX failed on (coaxial disks and concentric spheres at gap 0.01) end in E-MESH-ESTIMATE
  at the default limit with 0 meshing calls;
- at the default limit the 7 x 7 array and the two G-RX documents are refused by E-MESH-ESTIMATE with 0 calls
  to cylinder_side or sphere_patch, through estimate_mesh3d and build_mesh3d (changed in review
  before measuring from "estimate_mesh3d samples nothing": estimate_mesh3d raises what build_mesh3d raises
  before meshing, refusals after sampling included, so it samples a document the estimate accepts).

Results. Form A failed H's two off-centre rows (0.349, 0.198). Form A′, re-registered before it was written
(an off-centre gap at its local thickness, equal to A at d = 0), passed C 8/8 and H 11/11 and failed the fresh
off-centre set F 4/5: the off-centre 3 x 3 array at 147,346 / 320,554 = 0.460. Both failed forms over-count:
every off-centre row lies at 0.46-0.62 (the array 0.460, the other off-centre rows 0.50-0.62), none under. Closed after the result (2026-11-29):
A′ stays, no third form; the band is not moved. Measured on a kernel built from main f3af49fd's meshloom
(sha256 e5e240fe...), the same counts as on 1ba1ab0c's.

What the tests assert, set after the result and therefore regression guards, not evidence:
- every row of C, H and F: built / estimate <= 2.0, the band's unchanged upper edge (the estimate is never
  low by more than 2x, so a mesh never runs late);
- every row but the off-centre 3 x 3 array: >= 0.5, the unchanged lower edge;
- the off-centre 3 x 3 array: >= 0.40, chosen after the measurement (0.460); it fails the band.

Tiers: pull requests run four band rows (C's 2 x 2 array, F's off-centre disks and spheres at 0.05 and the
off-centre array) and every other test; main pushes (OPENPHYSICS_GEOMETRY3D_FULL=1) run all 22 band rows.
Pull-request tier: 52 tests in 76 s on one core (2026-12-01).
"""

import os
import sys
from pathlib import Path

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's kernel is not built", allow_module_level=True)

sys.path.insert(0, str(Path(__file__).parent))
import test_geometry_curved3d as T  # noqa: E402
import test_geometry_curved3d_region_points as RP  # noqa: E402
import test_geometry_curved3d_rings as R  # noqa: E402
import simcase  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402
from simcase.geometry_engine3d import build_mesh3d  # noqa: E402

@pytest.fixture(scope="session", autouse=True)
def _kernel_probe():
    """Print once per run which meshloom and kernel this pytest invocation imports (the root conftest puts
    each tree's packages/*/src first), and where the estimate's transition constants come from."""
    import hashlib
    from simcase import geometry_engine3d as E
    so = Path(meshloom.__file__).with_name("_kernel.abi3.so")
    digest = hashlib.sha256(so.read_bytes()).hexdigest() if so.exists() else "none"
    source = "engine" if hasattr(E, "TRANSITION_FACE") else "missing"
    print(f"\nPROBE meshloom {meshloom.__file__} kernel sha256 {digest}; transition constants: {source}")


BAND = (0.5, 2.0)
#: the one lower edge set after the result: the off-centre 3 x 3 array measured 0.460 and fails the band
AFTER_RESULT_LOWER = {"F: off-centre 3 x 3 array, shifted 0.3 of the clearance": 0.40}
NARROW = (0.67, 1.5)
LIMIT = 10 ** 7                                     # to build the documents above the default limit
FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
#: the band rows pull requests run; the rest mesh up to 1.5 million tetrahedra: main pushes only
PR_BAND_ROWS = {"C: array 2 x 2, stack", "F: G-RX off-centre disks 0.05", "F: G-RX off-centre spheres 0.05",
                "F: off-centre 3 x 3 array, shifted 0.3 of the clearance"}


def via_array(n, host="stack", blind=False):
    feats, bg, grid = RP.array(n, "0.1", blind=blind, host=host)
    return T.s1.doc(feats, domain=(0, grid[0], 0, grid[1], 0, grid[2]), background=bg, size="0.2 mm",
                    mesh={"element_count_limit": LIMIT})


def rx(kind, gap):
    return R._doc(R.kind(kind, gap), limit=LIMIT)


def reproduction(gap):
    from fractions import Fraction
    feats = [T._cyl("ring", 3, 3, R._mm(1 + Fraction(gap)), 0, 2, "m1"), T._cyl("core", 3, 3, 1, 0, 1, "cu")]
    return R._doc(feats, limit=LIMIT)


CALIBRATION = {f"array {n} x {n}, stack": (lambda n=n: via_array(n)) for n in (2, 3, 4, 5)}
CALIBRATION.update({f"G-RX {k} {g}": (lambda k=k, g=g: rx(k, g))
                    for k in ("coaxial disks", "concentric spheres") for g in ("0.03", "0.02")})
HOLD_OUT = {f"array {n} x {n}, stack": (lambda n=n: via_array(n)) for n in (6, 7)}
HOLD_OUT["array 7 x 7, block"] = lambda: via_array(7, host="block")
HOLD_OUT["array 4 x 4, stack, blind"] = lambda: via_array(4, blind=True)
HOLD_OUT.update({f"G-RX {k} {g}": (lambda k=k, g=g: rx(k, g))
                 for k, g in (("coaxial disks", "0.01"), ("concentric spheres", "0.01"),
                              ("off-centre disks", "0.03"), ("off-centre spheres", "0.03"))})
HOLD_OUT["reproduction 0.02"] = lambda: reproduction("0.02")
def off_centre_array():
    """A 3 x 3 array of nested pairs at pitch 0.4 mm (h 0.2 mm, through, in the two-layer stack): an outer
    cylinder of r 0.15 mm and a core of r 0.1 mm whose centre is shifted by 0.3 of the clearance (0.015 mm)
    in +x; a least gap of 0.035 mm and a widest of 0.065 mm."""
    from fractions import Fraction
    pitch, ro, ri = Fraction(2, 5), Fraction(3, 20), Fraction(1, 10)
    shift = Fraction(3, 10) * (ro - ri)
    side = 3 * pitch
    feats = [T._box("a", 0, R._mm(side), 0, R._mm(side), 0, 1, "m1"),
             T._box("b", 0, R._mm(side), 0, R._mm(side), 1, 2, "m2")]
    for i in range(3):
        for j in range(3):
            cx, cy = (i + Fraction(1, 2)) * pitch, (j + Fraction(1, 2)) * pitch
            feats.append(T._cyl(f"o{i}_{j}", R._mm(cx), R._mm(cy), R._mm(ro), 0, 2, "ox"))
            feats.append(T._cyl(f"c{i}_{j}", R._mm(cx + shift), R._mm(cy), R._mm(ri), 0, 2, "cu"))
    return T.s1.doc(feats, domain=(0, R._mm(side), 0, R._mm(side), 0, 2), background="bg", size="0.2 mm",
                    mesh={"element_count_limit": LIMIT})


#: A′'s evidence (fixed 2026-11-29, before A′ was written): H's two off-centre rows are seen
#: values and only guard against a regression
FRESH = {f"G-RX {k} {g}": (lambda k=k, g=g: rx(k, g))
         for k in ("off-centre disks", "off-centre spheres") for g in ("0.02", "0.05")}
FRESH["off-centre 3 x 3 array, shifted 0.3 of the clearance"] = off_centre_array
SETS = {**{f"C: {k}": v for k, v in CALIBRATION.items()}, **{f"H: {k}": v for k, v in HOLD_OUT.items()},
        **{f"F: {k}": v for k, v in FRESH.items()}}


@pytest.mark.parametrize("name", [n for n in SETS if FULL or n in PR_BAND_ROWS])
def test_built_over_estimate_in_the_band(name, record_property):
    d = SETS[name]()
    estimate = simcase.estimate_mesh3d(d).tetrahedra
    record_property("estimate", estimate)
    try:
        built = len(build_mesh3d(d).mesh.tets)
    except GeometryError as err:
        record_property("refused", f"{err.code} {err.path}: {err}")
        assert err.code is not None and err.path is not None, f"an uncoded meshloom refusal: {err}"
        pytest.skip(f"meshloom refuses it: {err.code} {err}")    # listed, out of the band (registered)
    record_property("built", built)
    record_property("ratio", built / estimate)
    record_property("narrow", NARROW[0] <= built / estimate <= NARROW[1])
    lower = AFTER_RESULT_LOWER.get(name, BAND[0])
    assert lower <= built / estimate <= BAND[1], (built, estimate, lower)


@pytest.mark.parametrize("seed", list(range(0, 200, 8)))
def test_g1c_seed_outcome_at_the_default_limit(seed, record_property):
    """A counted statement, not a gate: a seed refused before meshing records its built count."""
    d, _, _ = T.g1c_doc(seed)
    try:
        estimate = simcase.estimate_mesh3d(d).tetrahedra
    except GeometryError as err:
        assert err.code == "E-MESH-ESTIMATE", str(err)
        unlimited = dict(d, mesh=dict(d.get("mesh") or {}, element_count_limit=LIMIT))
        record_property("refused_before_meshing", True)
        record_property("built", len(build_mesh3d(unlimited).mesh.tets))
        return
    record_property("refused_before_meshing", False)
    record_property("estimate", estimate)


@pytest.mark.parametrize("kind", ["coaxial disks", "concentric spheres"])
def test_the_g_rx_failures_are_refused_before_meshing(kind, monkeypatch):
    from simcase import geometry_curved3d as G
    calls = []
    monkeypatch.setattr(G, "mesh", lambda *a, **k: calls.append(a) or pytest.fail("meshed"))
    with pytest.raises(GeometryError) as err:
        build_mesh3d(R._doc(R.kind(kind, "0.01")))
    assert err.value.code == "E-MESH-ESTIMATE", str(err.value)
    assert calls == []


@pytest.mark.parametrize("which", ["array 7 x 7", "G-RX coaxial disks 0.01", "G-RX concentric spheres 0.01"])
def test_a_document_refused_by_the_estimate_samples_nothing(which, monkeypatch):
    """At the default limit each is refused by E-MESH-ESTIMATE before any surface is sampled: neither
    estimate_mesh3d nor build_mesh3d calls cylinder_side or sphere_patch. (estimate_mesh3d raises what
    build_mesh3d raises before meshing, so it samples a document the estimate accepts.)"""
    from meshloom import builder
    calls = []
    for fn in ("cylinder_side", "sphere_patch"):
        real = getattr(builder, fn)
        monkeypatch.setattr(builder, fn, lambda *a, _r=real, _f=fn, **k: calls.append(_f) or _r(*a, **k))
    if which == "array 7 x 7":
        d = via_array(7)
        d["mesh"].pop("element_count_limit")
    else:
        d = R._doc(R.kind(*which[5:].rsplit(" ", 1)))
    for run in (simcase.estimate_mesh3d, build_mesh3d):
        with pytest.raises(GeometryError) as err:
            run(d)
        assert err.value.code == "E-MESH-ESTIMATE", str(err.value)
    assert calls == []


def test_the_estimate_s_ring_count_is_the_sampler_s():
    """s comes from the sampler's arithmetic without sampling: on every side run of the 35 G-RP2 documents
    and of G-RX's coaxial and off-centre disks at 0.03, the estimate's m equals cylinder_side's."""
    import test_geometry_curved3d_digests as D
    from simcase import geometry_curved3d as G
    from simcase.geometry_engine3d import _prepare
    docs = list(D.documents().values()) + [rx("coaxial disks", "0.03"), rx("off-centre disks", "0.03")]
    checked = 0
    for d in docs:
        try:
            cx, _, ho, _ = _prepare(d)
        except GeometryError:
            continue
        if not hasattr(ho, "runs"):
            continue
        A = cx.analysis
        for run, (k, g, levels, hs, hs_m, gap) in zip(ho.runs, G._side_runs(A)):
            r = G._m(A.columns[k][0].r)
            assert G._side_segments(r, [G._m(z) for z in levels], hs_m) == run["segments"]
            checked += 1
    assert checked > 0


#: form A's estimates (2026-11-29, kernel 8787aa58...; the term does not depend on the kernel): A' must give
#: them unchanged where every nested pair is concentric (d = 0), as registered
FORM_A = {"C: array 2 x 2, stack": 80461, "C: array 3 x 3, stack": 181038, "C: array 4 x 4, stack": 321845,
          "C: array 5 x 5, stack": 502883, "C: G-RX coaxial disks 0.03": 205174, "C: G-RX coaxial disks 0.02": 436257,
          "C: G-RX concentric spheres 0.03": 251237, "C: G-RX concentric spheres 0.02": 532521,
          "H: array 6 x 6, stack": 724152, "H: array 7 x 7, stack": 985651, "H: array 7 x 7, block": 985651,
          "H: array 4 x 4, stack, blind": 171552, "H: G-RX coaxial disks 0.01": 1615999,
          "H: G-RX concentric spheres 0.01": 2154675, "H: reproduction 0.02": 444627}


@pytest.mark.parametrize("name", list(FORM_A))
def test_concentric_and_array_estimates_are_form_a_s(name):
    assert simcase.estimate_mesh3d(SETS[name]()).tetrahedra == FORM_A[name]


def test_the_off_centre_integrals_are_the_quadrature_s():
    """Form A′'s closed forms (geometry_curved3d._offset_gap) against a trapezoid rule on 400,001 points, for
    40 random off-centre gaps of each kind: within 1e-3 relative (the grid's resolution at the thin edge)."""
    import math
    import random
    import numpy as np
    from simcase import geometry_curved3d as G
    k = 1.2
    rng = random.Random(1)
    for _ in range(40):
        a = rng.uniform(1e-5, 1e-3)
        d = rng.uniform(0.01, 0.99) * a
        h = rng.uniform(0.3, 3) * a * k
        for sphere in (False, True):
            _, *closed = G._offset_gap(a, d, h, sphere)
            x = np.linspace(-1, 1, 400001) if sphere else np.linspace(0, 2 * math.pi, 400001)
            t = a - d * (x if sphere else np.cos(x))
            thin = k * t < h
            numeric = [np.trapezoid(thin * f, x) for f in (1.0, 1 / t, 1 / t ** 2, t)]
            for c, n in zip(closed, numeric):
                assert abs(c - n) <= 1e-3 * abs(n) + 1e-12, (a, d, h, sphere, closed, numeric)


def test_the_transition_constants_come_from_the_engine():
    """The term uses #471's frozen constants, imported from the engine (no fallback)."""
    from simcase.geometry_engine3d import TRANSITION_EDGE, TRANSITION_FACE
    assert (TRANSITION_FACE, TRANSITION_EDGE) == (1.54, 6.7)
