# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A sweep against refusing correct contact runs (cad_document_v17.md section 11.8): the contact shapes of
cad_contact_shapes.py, each at three mesh sizes and at order 1, order 2 and order 2 with curved elements.

Each combination runs the study as Studio does, its solve child in this process, up to the engine's asking the last
pair for its normals: every normal the section 11.8 checks judge before the solve has then been judged, and the run is
stopped there (``Asked``), before any factorization. A combination passes when nothing refused it. Once per shape the
run is solved to its end and must pass every check of section 11.8 after the solve too. The tests need the CAD worker
and the compiled mesher; without them they are skipped, not passed."""
import json
import math
import types

import pytest
import cad_worker

import cad_contact_shapes as shapes

from simcase.studio import cad_study

#: three mesh sizes per shape, mm, coarse to fine
SIZES = {"tilted_plane": (10.0, 5.0, 3.0), "rotated_instances": (10.0, 5.0, 2.5), "shallow_arc": (5.0, 3.0, 2.0),
         "narrow_band_pin": (10.0, 5.0, 2.5), "cone_tip": (6.0, 1.5, 0.6),
         "whole_cone_tip": (6.0, 3.0, 1.5), "whole_drill_tip": (6.0, 3.0, 1.5), "whole_narrow_band_pin": (10.0, 5.0, 2.5),
         "tiny_fillet_R3": (4.0, 3.0, 2.0), "tiny_fillet_R5": (4.0, 3.0, 2.0), "tiny_fillet_R6": (4.0, 3.0, 2.0),
         "large_fillet_coarse": ((8.0, 3.0), (4.0, 1.0), 2.0), "wide_pin_R200": (40.0, 20.0, 10.0), "small_fillet": (10.0, 5.0, 2.5),
         "ball_seat": (5.0, 3.0, 1.5), "torus": (4.0, 2.0, 1.0), "free_form": (6.0, 3.0, 1.5),
         "round_rim_disc": (10.0, 5.0, 2.5), "round_rim_washer": (5.0, 3.0, 2.0)}
ORDERS = (1, 2, "curved")
#: sizes where curved elements are refused before the contact (CAD_ELEMENT_SHAPE: an element would fold at this size
#: and curve tolerance, version 16 section 17, a limit of the curved elements, not of the contact), left out at that
#: order only; the quarter pin R5 with its 0.02 mm fillet is refused so at every size tried (h 2 to 4 mm, the
#: default curve tolerance and 0.02 mm: the symmetry faces' rims), so it runs at orders 1 and 2
NOT_CURVED = {("large_fillet_coarse", (8.0, 3.0))}
STRAIGHT_ONLY = {"tiny_fillet_R5"}


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


class Asked(BaseException):
    """Raised once the engine has asked every pair's normals: not an Exception, so that no handler of the run takes
    it for a failure."""


@pytest.fixture(scope="module")
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


@pytest.fixture
def in_process(monkeypatch):
    """The study's solve child run in this process, so that the stand-ins set here reach the contact solve; every other
    child (the memory count's referee) as before."""
    from simcase.studio import cad_memory, cad_structure_p2
    real = cad_memory.popen

    def popen(args, limit, **kw):
        if cad_study.__spec__.name not in args:
            return real(args, limit, **kw)

        def communicate(data, timeout=None):
            return json.dumps(cad_study._reply(*json.loads(data))).encode(), b""
        return types.SimpleNamespace(communicate=communicate, returncode=0, kill=lambda: None)
    monkeypatch.setattr(cad_memory, "popen", popen)
    monkeypatch.setattr(cad_structure_p2, "_solve_deadline", None)    # the child's deadline ends with the test


def _size(h):
    """``(h, curve tolerance)`` of a SIZES entry: a number, or a pair with the curve tolerance in mm."""
    return tuple(h) if isinstance(h, tuple) else (h, None)


def normals_only(monkeypatch, doc, h):
    """The run of ``doc`` at ``h`` up to the engine's asking the last pair for its normals: ``("asked", fits)``, with
    the reason each fitted face took its facets' normals (None where its fit is used), or the run's refusal."""
    import galerkin.matched_contact3d as engine
    from simcase.studio import cad_structure
    real, fit = engine.solve_matched_contact_3d, cad_structure.face_normals
    fits = []

    def face_normals(entry):
        got = fit(entry)
        if entry.get("surface", "plane") != "plane":
            fits.append((entry["surface"], got[1]))
        return got

    def solve(bodies, pairs, *, normals=None, **kwargs):
        normals = list(normals)
        last = normals[-1]

        def asked(*args, **kw):
            last(*args, **kw)
            raise Asked
        asked.takes_faces = getattr(last, "takes_faces", False)
        normals[-1] = asked
        return real(bodies, pairs, normals=normals, **kwargs)
    monkeypatch.setattr(engine, "solve_matched_contact_3d", solve)
    monkeypatch.setattr(cad_structure, "face_normals", face_normals)
    try:
        out = cad_study.run(doc, shapes.STUDY, *_size(h), jobs=Jobs(), reuse=False)
    except Asked:
        return "asked", fits
    finally:
        monkeypatch.setattr(engine, "solve_matched_contact_3d", real)
        monkeypatch.setattr(cad_structure, "face_normals", fit)
    return dict(code=out.get("code"), params=out.get("params"), refused=out.get("refused")), fits


@pytest.mark.parametrize("shape, order", [(shape, order) for shape in sorted(SIZES) for order in ORDERS
                                          if not (order == "curved" and shape in STRAIGHT_ONLY)])
def test_no_correct_contact_run_is_refused_before_its_solve(native, in_process, monkeypatch, shape, order):
    """Every shape, size and order reaches its solve: no check of section 11.8 before the solve refuses it. A fitted
    face keeps its fit (its points fix its normal, section 11.5) on every analytic shape; the free-form face has none."""
    failed = []
    doc, _ = shapes.SHAPES[shape](order)
    for h in SIZES[shape]:
        if order == "curved" and (shape, h) in NOT_CURVED:
            continue
        got, fits = normals_only(monkeypatch, doc, h)
        if got != "asked":
            failed.append((h, got))
        elif shape != "free_form" and any(reason is not None for _, reason in fits):
            failed.append((h, fits))
    assert not failed, failed


SOLVED = {"tilted_plane": (5.0, 2), "rotated_instances": (5.0, 1), "shallow_arc": (2.0, "curved"),
          "narrow_band_pin": (5.0, 1), "cone_tip": (1.5, 1),
          "whole_cone_tip": (3.0, 1), "whole_drill_tip": (3.0, 2), "whole_narrow_band_pin": (5.0, "curved"),
          "tiny_fillet_R3": (2.0, 2), "tiny_fillet_R5": (2.0, 1), "tiny_fillet_R6": (2.0, 1),
          "large_fillet_coarse": ((8.0, 3.0), 2), "wide_pin_R200": (20.0, 1), "small_fillet": (5.0, 2), "ball_seat": (3.0, "curved"),
          "torus": (2.0, 1), "free_form": (3.0, 2), "round_rim_disc": (5.0, "curved"), "round_rim_washer": (2.0, "curved")}


@pytest.mark.parametrize("shape", sorted(SOLVED))
def test_each_shape_solves_and_passes_the_checks_after_its_solve(native, shape):
    """One size and order per shape solved to its end: it passes every check of section 11.8 (the tilted plane's
    normal force is its load over the cosine of its angle)."""
    h, order = SOLVED[shape]
    doc, load = shapes.SHAPES[shape](order)
    out = cad_study.run(doc, shapes.STUDY, *_size(h), jobs=Jobs(), reuse=False)
    assert out.get("ok"), {k: out.get(k) for k in ("code", "params", "refused")}
    values = out["record"]["values"]
    (contact,) = values["contacts"].values()
    if load is not None:
        assert contact["force_n"][1] == pytest.approx(load, rel=1e-9)
    if "pin" in shape or "fillet" in shape:          # statics: the block is loaded through the contact alone along z
        (fixed,) = [c["id"] for c in doc["conditions"] if c["kind"] == "fixed"]
        assert abs(contact["force_n"][2]) == pytest.approx(abs(values["reactions_n"][fixed][2]), rel=1e-9)


@pytest.mark.parametrize("theta", [5.0, 20.0, 45.0, 60.0])
@pytest.mark.parametrize("order", [1, 2])
def test_blocks_meeting_on_a_tilted_plane_carry_the_load_over_the_cosine(native, order, theta):
    """Section 11.8 compares a plane's normals exactly, to rounding: two blocks meeting on a plane tilted by theta, 200
    N down on the upper one held along x, solved at h 3 mm; the pair carries the 200 N, its normal force 200 /
    cos(theta) (frictionless statics)."""
    import math
    doc, load = shapes.tilted_plane(order, theta)
    out = cad_study.run(doc, shapes.STUDY, 3.0, jobs=Jobs(), reuse=False)
    assert out.get("ok"), {k: out.get(k) for k in ("code", "params", "refused")}
    (contact,) = out["record"]["values"]["contacts"].values()
    assert contact["force_n"][1] == pytest.approx(load, rel=1e-9)
    assert contact["normal_force_n"] == pytest.approx(load / math.cos(math.radians(theta)), rel=1e-9)


#: slender whole cones whose apex slivers lie past a right angle from the surface (section 11.5): the registered
#: slender cone in a seat 4 mm wider, and the review's cone of radius 0.3 mm, 2 mm long, with a 2 mm collar
SLENDER = {"slender_cone_wide_seat": dict(r=0.5, height=3.0, neck=0.5, wider=4.0, load_n=7.853981633974483),
           "slender_cone_r03": dict(r=0.3, height=2.0, neck=2.0, wider=4.0, load_n=1.8)}


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("given", ["load", "push"])
@pytest.mark.parametrize("shape", sorted(SLENDER))
def test_a_slender_cone_balances_its_load_through_its_normal_force(native, shape, given, order):
    """Section 11.5: every point of the cone takes the cone's own normal, the slivers at its apex too (a point there
    can lie more than 120 degrees from its triangle, where the triangle's normal threw the statics off by up to 0.7 %);
    N sin(alpha) equals the contact's force along the axis within 1e-9 of it, under a load (then also the load applied)
    and with the top pushed down 1 um, at h 1 mm."""
    kw = dict(SLENDER[shape])
    load = kw.pop("load_n")
    doc, _ = shapes.slender_cone(order, **kw, **(dict(load_n=load) if given == "load" else dict(push_mm=1e-3)))
    out = cad_study.run(doc, shapes.STUDY, 1.0, jobs=Jobs(), reuse=False)
    assert out.get("ok"), {k: out.get(k) for k in ("code", "params", "refused")}
    values = out["record"]["values"]
    c = values["contacts"]["~body3|body8"]
    along = abs(c["force_n"][1])
    sine = math.sin(math.atan(kw["r"] / kw["height"]))
    assert abs(c["normal_force_n"] * sine - along) <= 1e-9 * along, (c["normal_force_n"] * sine, along)
    if given == "load":
        applied = -sum(v[1] for v in values["loads_n"].values())
        assert abs(along - applied) <= 1e-9 * applied, (along, applied)


@pytest.mark.parametrize("h", [1.5, 1.25])
def test_a_tube_pressed_into_a_ring_held_at_the_same_end_settles(native, h):
    """Section 11.5: a tube pressed into a ring from inside, both held at y = 0, where the contact's bottom rows have
    both sides nearly held and their pressures are hardly decided: at order 1 the active sets came back (refused
    contact_settle at h 1.5 and 1.25 mm). From the cycle the set of the least energy is taken, solved and judged as any
    other, and the run settles; its normal force is the one a single change at a time also reached (79.797 and
    78.382 N), so the answer does not depend on the way to the set."""
    doc, _ = shapes.tube_in_ring(1)
    out = cad_study.run(doc, shapes.STUDY, h, jobs=Jobs(), reuse=False)
    assert out.get("ok"), {k: out.get(k) for k in ("code", "params", "refused")}
    c = out["record"]["values"]["contacts"]["~body3|body8"]
    want = {1.5: 79.79721598, 1.25: 78.38155949}[h]
    assert abs(c["normal_force_n"] - want) <= 1e-7 * want, c["normal_force_n"]


def test_a_contact_that_does_not_settle_is_refused_with_the_sets_it_tried(native, in_process, monkeypatch):
    """Sections 11.5 and 11.9: a run whose active sets do not settle, here with the set limit at 1 and no least-energy
    set to take, is refused contact_settle with the number of sets it tried (galerkin's active_set_history; it was
    always null)."""
    import galerkin.matched_contact3d as matched
    from simcase.studio import cad_structure_p2
    monkeypatch.setattr(cad_structure_p2, "_solve_deadline", None)
    monkeypatch.setattr(matched, "SET_LIMIT", 1)
    monkeypatch.setattr(matched._Once, "_least", lambda *args, **kwargs: None)
    doc, _ = shapes.tube_in_ring(1)
    out = cad_study.run(doc, shapes.STUDY, 2.0, jobs=Jobs(), reuse=False)
    assert out.get("code") == "CAD_STRUCTURE", {k: out.get(k) for k in ("ok", "code", "params")}
    assert out["params"] == dict(reason="contact_settle", iterations=1), out["params"]
