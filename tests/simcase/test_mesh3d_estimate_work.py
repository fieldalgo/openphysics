# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The work of the 3D estimate under a distance grading is bounded (stage 5; meshloom route).

The grading's term of the estimate is a quadrature over cells cut until each is no larger than the
grading's size in it (``mesh3d_grading.excess``). Its cost is linear in the cells, about 10 us and
0.65 kB each (2026-11-29, Linux), and a document far over its limit used to pay for all of them:
card 1 with its oxide graded 1 / 40 / 150 um is refused at about 2.9 million tetrahedra after 21 s
and 1.4 GiB (found by the independent review of the grading series).

Two rules bound it (decided 2026-11-29, fixed before the code):

- The cell limit: at most ``QUADRATURE_CELLS_PER_LIMIT`` = 2.5 times ``mesh.element_count_limit``
  cells are integrated (the largest cells / estimate of the registered documents is 2.227). It
  scales with the document's own limit: a caller that raises the limit raises the work bound.
- The certified stop: once a lower bound of the estimate is over the limit the count stops and the
  refusal says "at least N" (``E-MESH-ESTIMATE``; ``lower_bound`` True on the error).

Gates:

- W1: for every registered grading document the engine's estimate equals the full count bit for
  bit, the cells are under the cell limit and the stop is not taken.
- W2: the three over-limit documents of the review (card 1: oxide 1 / 40 / 150 and 0.5 / 40 / 150 um,
  via 0.35 / 40 / 200 um) are refused with ``E-MESH-ESTIMATE``; at most the cell limit is integrated;
  a number from the stop is quoted as "at least N" in the accepted words and is over the limit; a
  refusal without the stop keeps the old words bit for bit. The number after "at least" is the bound
  the count held when it stopped, recomputed here level by level.
- W3: the size function is evaluated at no more than 25 times the cell limit points.
- W4: a document under its limit is never stopped: with each registered document's limit lowered
  to just above its estimate, the estimate is returned in full, bit for bit.
- W5, soundness of the stop: with the stop switched off (``mesh3d_grading.EARLY_STOP``, tests only)
  and no cell limit, the full estimate is at least every "at least N", which is over the limit: on
  the documents of W2 (main tier) and on a seeded family of 64 over-limit graded documents
  (8 on pull requests), at least 50 of which must take the stop. 0 violations. The full count of
  the oxide graded 0.5 / 40 / 150 um takes 164 s and 7.9 GiB with no cell limit, too much for a
  test: it was run once (19,977,964 tetrahedra, Linux, 2026-11-29) and is held here as that number;
  the other two are integrated in full on the main tier (26 s and 1.3 GiB for the larger).
- B1, the bound itself: for seeded cells of a graded document, the lower bound a cell is given is
  at most the integrand at 200 seeded points of the cell times its volume.

CPU seconds and peak memory of the three documents are reported by the commit, not gated.
"""
import copy
import json
import os
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import build_mesh3d, estimate_mesh3d, mesh3d_grading  # noqa: E402
from simcase import geometry_engine3d as engine  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402

import test_mesh3d_distance_grading as distance_tests  # noqa: E402
import test_mesh3d_estimate_grading as estimate_tests  # noqa: E402
from test_mesh3d_estimate_grading import SMALL, box, card1, cube, grading  # noqa: E402

FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"
PER_VOLUME = engine.TETRAHEDRA_PER_VOLUME
OLD = ("component {name!r}: about {n} tetrahedra from the element sizes (T = 6.3 sum(V/s^3), s the element size, "
       "smaller in thin layers and gaps); the limit is {limit} (mesh.element_count_limit)")
NEW = ("component {name!r}: at least {n} tetrahedra from the element sizes (T = 6.3 sum(V/s^3), s the element size, "
       "smaller in thin layers and gaps; the count stopped once it was certainly over the limit); the limit is "
       "{limit} (mesh.element_count_limit)")
REGISTERED = {
    "K1": cube([box("b", 190, 210)], [grading({"feature": "b"}, 3, 60, 60)], edge=400, size="60 um"),
    "card via 2": card1({"feature": "via"}, 2, 40, 200),
    "card via 1.5": card1({"feature": "via"}, 1.5, 40, 200),
    "card via 1": card1({"feature": "via"}, 1, 40, 200),
    "card SiO2 3/40/150": card1("SiO2", 3, 40, 150),
    "D6": cube([box("a", 40, 60), box("b", 340, 360), box("r", 190, 210, element_size="4 um")],
               [grading("a", 4, 40, 200), grading("b", 5, 40, 200)], edge=400),
    "SMALL": SMALL, "GRADED": distance_tests.GRADED, "DETERMINISM": distance_tests.DETERMINISM,
    "coarse near": estimate_tests.coarse_near(20),
}
OVER = {"oxide 1": card1("SiO2", 1, 40, 150), "oxide 0.5": card1("SiO2", 0.5, 40, 150),
        "via 0.35": card1({"feature": "via"}, 0.35, 40, 200)}


def parts(document):
    """(complex, region sizes, gradings, the estimate without the gradings, component, limit)."""
    model = engine.parse(document)
    comp = engine._pick(model, None)
    opts = engine._mesh_options(document, comp)
    cx = engine._evaluate(comp, through_meshloom=False)
    h, base = engine._sizes(cx, comp, opts)
    sizes = h if isinstance(h, dict) else dict.fromkeys((c.region for c in cx.cells if not c.void), h)
    return cx, sizes, mesh3d_grading.resolve(cx, comp, opts["gradings"]), base, comp, opts["element_count_limit"]


def full_estimate(document) -> float:
    cx, sizes, gradings, base, _comp, _limit = parts(document)
    return base + PER_VOLUME * mesh3d_grading.excess(cx, sizes, gradings, max_cells=None)


def watched(monkeypatch):
    """Record what the engine's own call of the quadrature returns, and the points it evaluates."""
    seen = {"values": [], "points": 0}
    real_excess, real_size = mesh3d_grading.excess, mesh3d_grading.size_at

    def excess(*args, **kwargs):
        seen["kwargs"] = kwargs
        seen["values"].append(real_excess(*args, **kwargs))
        return seen["values"][-1]

    def size_at(points, gradings):
        seen["points"] += len(np.asarray(points).reshape(-1, 3))
        return real_size(points, gradings)
    monkeypatch.setattr(mesh3d_grading, "excess", excess)
    monkeypatch.setattr(mesh3d_grading, "size_at", size_at)
    return seen


def with_limit(document, limit):
    out = copy.deepcopy(document)
    out["mesh"]["element_count_limit"] = int(limit)
    return out


# ----------------------------------------------------------------------------- W1, W4


#: the estimates of the registered documents as numbers (2026-12-01), so that a change of the count
#: that moves them is seen even when the engine and the full count move together: the quadrature's
#: rule for cutting a cell, its bounds, the model's constants, the base estimate
PINNED = {
    "K1": 10490.334695369651,
    "card via 2": 33785.77182649806,
    "card via 1.5": 46775.90886041992,
    "card via 1": 83118.7528984281,
    "card SiO2 3/40/150": 173704.49262739572,
    "D6": 31010.602254468842,
    "SMALL": 14818.285695006414,
    "GRADED": 2840.4070899312737,
    "DETERMINISM": 7256.790477329096,
    "coarse near": 41957.252037735394,
}


@pytest.mark.parametrize("name", list(REGISTERED))
def test_p1_the_registered_estimates_are_these_numbers(name):
    """Within 1e-9 relative (the sums may differ in their last bits between processors). A cell cut
    by its smallest sample alone, without the slope term, moves card 1 graded from its via at 1 um
    from 83118.75 to 83111.74, 8e-5 relative, and passed every other test."""
    assert engine._prepare(REGISTERED[name])[2].estimate == pytest.approx(PINNED[name], rel=1e-9, abs=0)


@pytest.mark.parametrize("name", list(REGISTERED))
def test_w1_w4_a_document_under_its_limit_is_counted_in_full(name, monkeypatch):
    document = REGISTERED[name]
    whole = full_estimate(document)
    seen = watched(monkeypatch)
    for doc in (document, with_limit(document, np.ceil(whole) + 1)):          # W1, then W4
        limit = doc["mesh"].get("element_count_limit", 600000)
        assert engine._prepare(doc)[2].estimate == whole                      # bit for bit
        value = seen["values"][-1]
        assert not value.lower_bound and not value.capped
        assert seen["kwargs"]["max_cells"] == int(mesh3d_grading.QUADRATURE_CELLS_PER_LIMIT * limit)
        assert value.cells < seen["kwargs"]["max_cells"] and value.most <= seen["kwargs"]["max_cells"]
    assert estimate_mesh3d(document).tetrahedra == round(whole)


# ----------------------------------------------------------------------------- W2, W3


def refusal(document, call=estimate_mesh3d):
    with pytest.raises(GeometryError) as err:
        call(document)
    assert (err.value.code, err.value.path) == ("E-MESH-ESTIMATE", "mesh.element_count_limit")
    return err.value


def held_at_the_stop(document):
    """The bound the count holds level by level until it is over the limit, from the quadrature
    called here with a recording predicate: (the last sum, the sums before it)."""
    cx, sizes, gradings, base, _comp, limit = parts(document)
    sums = []

    def over(value):
        sums.append(value)
        return base + PER_VOLUME * value > limit
    out = mesh3d_grading.excess(cx, sizes, gradings, certainly_over=over,
                                max_cells=int(mesh3d_grading.QUADRATURE_CELLS_PER_LIMIT * limit))
    return out, base, sums


def check_over_limit(document, monkeypatch):
    limit = document["mesh"].get("element_count_limit", 600000)
    cap = int(mesh3d_grading.QUADRATURE_CELLS_PER_LIMIT * limit)
    seen = watched(monkeypatch)
    monkeypatch.setattr(meshloom, "generate3d", lambda *a, **k: pytest.fail("meshed"))
    error = refusal(document)
    value = seen["values"][-1]
    assert value.cells <= cap                                                   # W2: the cell limit
    assert seen["points"] <= 25 * cap                                           # W3
    assert error.tetrahedra > limit and error.lower_bound == value.lower_bound
    name = next(iter(document["geometry"]["components"]))
    words = (NEW if value.lower_bound else OLD).format(name=name, n=error.tetrahedra, limit=limit)
    assert str(error) == words
    assert str(refusal(document, build_mesh3d)) == words
    monkeypatch.undo()
    if value.lower_bound:                       # the number is the bound held at the stop, level by level
        out, base, sums = held_at_the_stop(document)
        assert out.lower_bound and float(out) == sums[-1] == float(value)
        assert error.tetrahedra == int(f"{base + PER_VOLUME * sums[-1]:.0f}")
        assert all(base + PER_VOLUME * s <= limit for s in sums[:-1]) and sums == sorted(sums)
    return error, value


def test_w2_a_small_document_far_over_its_limit_is_stopped_and_says_at_least(monkeypatch):
    whole = full_estimate(SMALL)
    document = with_limit(SMALL, whole / 6)
    error, value = check_over_limit(document, monkeypatch)
    assert value.lower_bound and "at least" in str(error) and "about" not in str(error)
    assert error.tetrahedra <= whole                                            # W5 on this one


def test_w2_a_refusal_without_the_stop_keeps_the_old_words(monkeypatch):
    whole = full_estimate(SMALL)
    document = with_limit(SMALL, round(whole) - 1)                               # barely over: nothing to certify
    error, value = check_over_limit(document, monkeypatch)
    assert not value.lower_bound and error.tetrahedra == round(whole)
    # and with the stop switched off, a document far over its limit reads "about": the cell limit
    # (2.5 x its small limit) ends the refinement, so the number is the coarse count, not the full one
    monkeypatch.setattr(mesh3d_grading, "EARLY_STOP", False)
    far = with_limit(SMALL, whole / 6)
    seen = watched(monkeypatch)
    error = refusal(far)
    assert seen["values"][-1].capped and not error.lower_bound
    assert str(error) == OLD.format(name="c", n=error.tetrahedra, limit=int(whole / 6))


def test_w2_a_document_without_a_grading_keeps_the_old_words():
    plain = with_limit(cube([box("b", 90, 110)], [], size="10 um"), 1000)
    error = refusal(plain)
    assert not error.lower_bound and str(error) == OLD.format(name="c", n=error.tetrahedra, limit=1000)
    assert f"about {error.tetrahedra} tetrahedra" in str(error)


@pytest.mark.parametrize("name", list(OVER))
def test_w2_w3_the_reviews_over_limit_documents(name, monkeypatch):
    error, value = check_over_limit(OVER[name], monkeypatch)
    print(f"{name}: {str(error).split(' tetrahedra')[0].split(': ')[1]}; cells {value.cells}, "
          f"lower bound {value.lower_bound}, capped {value.capped}")


# ----------------------------------------------------------------------------- W5


def family():
    """64 seeded graded cubes with a limit well under their full estimate."""
    rng = np.random.default_rng(11)
    out = []
    for _ in range(64):
        lo = rng.uniform(20, 150, 3).round(1)
        edge = round(float(rng.uniform(6, 30)), 1)
        near, distance = round(float(rng.uniform(1.5, 6)), 2), round(float(rng.uniform(30, 200)))
        feature = {"name": "b", "type": "box", "material": "m",
                   **{f"{a}min": float(v) for a, v in zip("xyz", lo)},
                   **{f"{a}max": float(v + edge) for a, v in zip("xyz", lo)}}
        out.append((cube([feature], [grading("b", near, 40, distance)]), float(rng.choice([2.5, 4, 8, 20]))))
    return out


@pytest.mark.parametrize("index", range(64 if FULL else 8))
def test_w5_at_least_n_is_at_most_the_full_estimate(index):
    document, ratio = family()[index]
    whole = full_estimate(document)
    limit = int(whole / ratio)
    document = with_limit(document, limit)
    error = refusal(document)
    assert error.tetrahedra > limit
    if error.lower_bound:
        assert error.tetrahedra <= whole, (limit, error.tetrahedra, whole)
    else:                                       # not certified: the full count, or the cell limit's coarse one
        out, base, _sums = held_at_the_stop(document)
        assert out.capped or error.tetrahedra == round(whole)


def test_w5_most_of_the_family_takes_the_stop():
    taken = 0
    for document, ratio in family():
        out, _base, _sums = held_at_the_stop(with_limit(document, int(full_estimate(document) / ratio)))
        taken += bool(out.lower_bound)
    print(f"W5 family: the stop was taken in {taken} of 64")
    assert taken >= 50


# A stored value, not re-run in CI: the full count of the oxide graded 0.5 / 40 / 150 um with neither
# work bound. Produced by `python studies/mesh3d_estimate_work_cost.py "oxide 0.5" --full`
# ("about 19977964", 164 s CPU, 7.9 GiB; Linux, Python 3.12.3, numpy 2.5.4, 2026-11-29; the
# estimate does not call the mesher, so no kernel enters it). It goes stale with any change that
# moves a registered estimate (the model's constants, the quadrature, the base estimate): re-run then.
FULL_OXIDE_HALF_MICRON = 19_977_964


def test_w5_the_finest_review_document_against_its_recorded_full_estimate():
    error = refusal(OVER["oxide 0.5"])
    assert error.lower_bound and 600000 < error.tetrahedra <= FULL_OXIDE_HALF_MICRON


if FULL:
    @pytest.mark.slow
    @pytest.mark.parametrize("name", ["oxide 1", "via 0.35"])
    def test_w5_the_reviews_documents_against_their_full_estimates(name, monkeypatch):
        error = refusal(OVER[name])
        whole = full_estimate(OVER[name])
        print(f"{name}: refused at {'at least' if error.lower_bound else 'about'} {error.tetrahedra}; "
              f"the full estimate is {whole:.0f}")
        assert error.tetrahedra > 600000
        if error.lower_bound:
            assert error.tetrahedra <= whole


# ----------------------------------------------------------------------------- B1


def test_b1_a_cells_bound_is_under_the_integrand_everywhere_in_it():
    document = cube([box("b", 90, 110), {"name": "sheet", "type": "box", "material": "m", "xmin": 0, "xmax": 200,
                                         "ymin": 0, "ymax": 200, "zmin": 120, "zmax": 123}],
                    [grading("b", 2, 40, 120)])
    cx, sizes, gradings, _base, _comp, _limit = parts(document)
    counted = mesh3d_grading.capped(gradings)
    c = mesh3d_grading.FIELD_SIZE_FACTOR
    blocks = mesh3d_grading._grid_blocks(cx, sizes)
    h = np.array([b[2] for b in blocks])
    slope = c * max(abs(g.far - g.near) / g.distance for g in counted)
    ceiling = c * min(max(g.near, g.far) for g in counted)
    rng = np.random.default_rng(3)
    positive = 0
    for _ in range(300):
        owner = int(rng.integers(len(blocks)))
        lo0, hi0 = np.array(blocks[owner][0]), np.array(blocks[owner][1])
        a, b = np.sort(rng.random((2, 3)) ** 3, axis=0) if rng.random() < 0.5 else np.sort(rng.random((2, 3)), axis=0)
        lo, hi = lo0 + a * (hi0 - lo0), lo0 + b * (hi0 - lo0)
        if np.any(hi - lo <= 0):
            continue
        centre, edge = 0.5 * (lo + hi), hi - lo
        upper = min(c * mesh3d_grading.size_at(centre[None], counted)[0] + slope * 0.5 * np.linalg.norm(edge), ceiling)
        lower = mesh3d_grading._base_lower(blocks, np.array([owner]), centre[None], 0.5 * edge[None], h)[0]
        least = max(0.0, 1 / upper ** 3 - 1 / lower ** 3) if lower > upper else 0.0
        points = lo + rng.random((200, 3)) * edge
        s0 = mesh3d_grading._base_size(blocks, np.full(200, owner), points, h)
        graded = c * mesh3d_grading.size_at(points, counted)
        assert np.all(graded <= upper * (1 + 1e-12)) and np.all(s0 >= lower * (1 - 1e-12))
        integrand = 1 / np.minimum(s0, graded) ** 3 - 1 / s0 ** 3
        assert np.all(integrand >= least * (1 - 1e-9)), (owner, lo, hi)
        positive += least > 0
    assert positive >= 30                       # the bound is not trivially zero
