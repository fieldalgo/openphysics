# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""`--plc --h-list=<h>,<h>,...`: one replay, then one reply line per size, in the list's order.

Each line is byte for byte the reply of `--plc --h-mm=<h>` asked alone, with the same other options: a PLC, a
refusal of that size's sampling, or a refusal before the sampling (which then stands on every size's line). The
documents are the NIST FTC-11 import (cone bands beside smaller faces), a revolved ring with a 0.1 mm fillet sampled
with its edge points, two discs stacked as an assembly and two boxes that overlap. With the import cache, a size whose
reply is kept comes from the cache and the others from the one replay, still in the list's order. Studio's
`cad_replay.replay(..., h_list=[...])` returns one result per size, each what `h_mm` set to that size returns. The tests
that run the worker need the pinned CAD worker; without it they are skipped, not passed.
"""
import json
import os
import subprocess

import pytest
import cad_worker
import cad_enclosure_docs as E
import test_cad_plc_pinned as P

from simcase.studio import cad_replay


@pytest.fixture(scope="module")
def worker():
    found = cad_worker.worker_path()
    if not found:
        pytest.skip("Pinned CAD worker required")
    return found


def ask(worker, doc, args, cache=None):
    """The worker's raw reply to `doc` with `args`, its import cache at `cache` (none when `None`)."""
    env = {k: v for k, v in os.environ.items() if k not in ("OPENPHYSICS_CAD_STEP_CACHE", cad_replay.CACHE_BUDGET_ENV)}
    if cache is not None:
        env["OPENPHYSICS_CAD_STEP_CACHE"] = str(cache)
    raw, refused = cad_replay._encoded(doc)
    assert refused is None
    return subprocess.run([worker, *args], input=raw, capture_output=True, check=True, env=env, timeout=300).stdout


def lines(out):
    """The reply lines of a worker's output, each with its newline."""
    assert out.endswith(b"\n")
    return [line + b"\n" for line in out[:-1].split(b"\n")]


def listed(sizes):
    return "--h-list=" + ",".join(repr(h) for h in sizes)


def boxes(top_z):
    """A version 5 document of two 10 x 10 x 4 mm boxes, the second one's base at `top_z`."""
    return E.doc([E.rect("s1", "XY", 0, 0, 10, 10, "A"), E.ext("e2", "s1", "body3", "new", 4),
                  E.rect("s4", "wp1", 0, 0, 10, 10, "B"), E.ext("e5", "s4", "body6", "new", 4)], [E.wp(1, top_z)])


def stacked_assembly():
    """Two instances of a cylinder of radius 5 mm and height 4 mm, one on the other, each fixed."""
    commands = [E.circle("s1", "XY", 0, 0, 5, "A"), E.ext("e2", "s1", "body3", "new", 4)]
    definition = {"id": "partdef1", "name": "Disc", "next_id": 100, "files": [], "workplanes": [], "commands": commands}
    return {"format": "openphysics-cad", "version": 16, "kind": "assembly", "name": "Stacked", "unit": "mm",
            "next_id": 300, "parts": [definition],
            "instances": [{"id": "inst90", "part": "partdef1", "placement": {"translation": [0, 0, 0]}},
                          {"id": "inst91", "part": "partdef1", "placement": {"translation": [0, 0, 4]}}],
            "constraints": [{"id": "ac1", "kind": "fixed", "instance": "inst90"},
                            {"id": "ac2", "kind": "fixed", "instance": "inst91"}],
            "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}


CASES = {
    "ftc11": (lambda: P.imported("nist/nist_ftc_11_asme1_rb.stp", 189), P.CASES["ftc11_rb"][1], []),
    "fillet_ring": (P.ring, 1.0, ["--curve-tolerance-mm=0.05", "--edge-points"]),
    "stacked_assembly": (stacked_assembly, 2.0, []),
}


@pytest.mark.parametrize("case", sorted(CASES))
def test_each_size_s_line_is_the_reply_asked_alone(worker, case):
    make, h, options = CASES[case]
    doc, sizes = make(), [2 * h, h, h / 2]
    alone = [ask(worker, doc, ["--plc", f"--h-mm={s!r}", *options]) for s in sizes]
    together = lines(ask(worker, doc, ["--plc", listed(sizes), *options]))
    assert together == alone
    replies = [json.loads(line) for line in together]
    assert all(r["ok"] for r in replies)
    # the sizes are answered, not one answer repeated: a smaller size samples the curved faces as finely or more
    # (where the curve tolerance rules, alike), and the smallest more finely than the largest
    counts = [len(r["plc"]["vertices_mm"]) for r in replies]
    assert counts[0] <= counts[1] <= counts[2] and counts[0] < counts[2], counts


def test_kept_sizes_and_replayed_sizes_come_in_the_list_s_order(worker, tmp_path):
    make, h, _ = CASES["ftc11"]
    doc, sizes = make(), [2 * h, h, h / 2]
    alone = [ask(worker, doc, ["--plc", f"--h-mm={s!r}"]) for s in sizes]
    # the middle size is kept first; the list then takes it from the cache and replays for the other two
    assert ask(worker, doc, ["--plc", f"--h-mm={sizes[1]!r}"], cache=tmp_path) == alone[1]
    assert len(list(tmp_path.rglob("*.plc.json"))) == 1
    assert lines(ask(worker, doc, ["--plc", listed(sizes)], cache=tmp_path)) == alone
    # every size is kept now, each under its own request, and gives the same reply from the cache
    assert len(list(tmp_path.rglob("*.plc.json"))) == 3
    assert [ask(worker, doc, ["--plc", f"--h-mm={s!r}"], cache=tmp_path) for s in sizes] == alone
    assert lines(ask(worker, doc, ["--plc", listed(sizes)], cache=tmp_path)) == alone


def test_a_refusal_before_the_sampling_stands_on_every_size_s_line(worker):
    doc = boxes(2)
    alone = ask(worker, doc, ["--plc", "--h-mm=2.0"])
    assert json.loads(alone)["params"]["reason"] == "overlap"
    assert ask(worker, doc, ["--plc", "--h-mm=1.0"]) == alone
    assert lines(ask(worker, doc, ["--plc", "--h-list=2.0,1.0,0.5"])) == [alone] * 3


@pytest.mark.parametrize("args, message", [
    (["--h-list=2.0,1.0", "--h-mm=1.0"], "--h-list takes the place of --h-mm"),
    (["--h-mm=1.0", "--h-list=2.0"], "--h-list takes the place of --h-mm"),
    (["--h-list=2.0,0"], "--h-list must be positive"),
    (["--h-list=2.0,,1.0"], "--h-list must be a number"),
    (["--h-list=2.0,inf"], "--h-list must be positive"),
    ([listed([1.0 + k for k in range(17)])], "--h-list takes at most 16 sizes"),
    (["--h-list=2.0,0.5", "--curve-tolerance-mm=1.0"], "--curve-tolerance-mm must be at most --h-mm"),
])
def test_the_list_s_own_refusals_are_one_line_before_the_document_is_read(worker, args, message):
    out = subprocess.run([worker, "--plc", *args], input=b"not a document", capture_output=True, check=True,
                         timeout=60).stdout
    reply = json.loads(out)
    assert out.count(b"\n") == 1
    assert (reply["ok"], reply["code"], reply["refused"]) == (False, "CAD_WORKER", message)


def test_studio_s_replay_gives_one_result_per_size_as_asked_alone(worker, monkeypatch):
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", worker)
    make, h, _ = CASES["fillet_ring"]
    doc, sizes = make(), [2 * h, h, h / 2]
    alone = [cad_replay.replay(doc, for_mesh=True, h_mm=s, edge_points=True) for s in sizes]
    assert all(r["ok"] for r in alone)
    assert cad_replay.replay(doc, for_mesh=True, h_list=sizes, edge_points=True) == alone
    # a refusal before the sampling stands on every size
    overlap = cad_replay.replay(boxes(2), for_mesh=True, h_mm=2.0)
    assert overlap["code"] == "CAD_MESH_UNSUPPORTED"
    assert cad_replay.replay(boxes(2), for_mesh=True, h_list=[2.0, 1.0]) == [overlap] * 2


@pytest.mark.parametrize("options, count", [
    (dict(for_mesh=True, h_list=[]), 1), (dict(for_mesh=True, h_list=[1.0] * 17), 1),
    (dict(for_mesh=True, h_list=["1"]), 1), (dict(for_mesh=True, h_list=[True]), 1), (dict(for_mesh=True, h_list=1.0), 1),
    (dict(h_list=[2.0, 1.0]), 2), (dict(for_mesh=True, h_mm=1.0, h_list=[2.0, 1.0]), 2),
])
def test_studio_s_replay_refuses_a_list_that_is_not_1_to_16_sizes_for_a_mesh(options, count):
    out = cad_replay.replay(P.ring(), **options)
    assert out == [{"ok": False, "code": "CAD_SCHEMA", "path": "/h_list",
                    "refused": "h_list is 1 to 16 sizes in mm, for a mesh, in place of h_mm."}] * count


def test_studio_s_replay_passes_the_worker_s_own_refusal_to_every_size(worker, monkeypatch):
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", worker)
    out = cad_replay.replay(P.ring(), for_mesh=True, h_list=[2.0, 0.5], curve_tolerance_mm=1.0)
    assert out == [{"ok": False, "code": "CAD_WORKER", "refused": "--curve-tolerance-mm must be at most --h-mm"}] * 2


def test_a_size_without_the_time_for_a_sampling_it_needs_is_refused_on_its_own_line(worker, monkeypatch):
    """The request has one time limit (cad_document_v16.md section 10). A size whose sampling calls for another one
    without the time for it is refused CAD_WORKER timeout, during sampling, on its own line; the sizes before it keep
    their answers. The narrow cone band of test_studio_cad_cone_band is laid again at h 20.3 mm and not at 1 or 0.3 mm.
    The worker's test switch OPENPHYSICS_CAD_TEST_NO_SECOND_SAMPLING (never set by Studio) leaves no time for a second
    sampling and none of the sizes racing the clock, so 1 and 0.3 are answered and 20.3, asked last, is refused."""
    import test_studio_cad_cone_band as band
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", worker)
    doc, sizes = band.document(), [1.0, 0.3, 20.3]
    monkeypatch.setenv("OPENPHYSICS_CAD_TEST_NO_SECOND_SAMPLING", "1")
    alone = [ask(worker, doc, ["--plc", f"--h-mm={s!r}"]) for s in sizes]
    assert lines(ask(worker, doc, ["--plc", listed(sizes)])) == alone
    assert all(json.loads(line)["ok"] for line in alone[:2])
    refused = json.loads(alone[2])
    assert (refused["ok"], refused["code"], refused["params"]) == (False, "CAD_WORKER", {"reason": "timeout", "during": "sampling"})
    # without the switch every size is answered, the first two as they were
    monkeypatch.delenv("OPENPHYSICS_CAD_TEST_NO_SECOND_SAMPLING")
    answered = lines(ask(worker, doc, ["--plc", listed(sizes)]))
    assert answered[:2] == alone[:2] and json.loads(answered[2])["ok"]


def test_a_request_with_no_time_left_refuses_every_size_by_name(worker, monkeypatch):
    """Under the test's own sampling limit of 0 s (OPENPHYSICS_CAD_TEST_SAMPLING_LIMIT_S, never set by Studio) a
    sampling stops at once (the limit less the time kept after sampling) and each size's line is the named refusal,
    byte for byte the single-size reply under the same limit."""
    import test_studio_cad_cone_band as band
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", worker)
    doc, sizes = band.document(), [20.3, 1.0, 0.3]
    monkeypatch.setenv("OPENPHYSICS_CAD_TEST_SAMPLING_LIMIT_S", "0")
    alone = [ask(worker, doc, ["--plc", f"--h-mm={s!r}"]) for s in sizes]
    assert lines(ask(worker, doc, ["--plc", listed(sizes)])) == alone
    for line in alone:
        reply = json.loads(line)
        assert (reply["ok"], reply["code"], reply["params"]) == (False, "CAD_WORKER", {"reason": "timeout", "during": "sampling"})


def test_the_server_never_passes_the_test_s_sampling_limit_to_the_worker(worker, monkeypatch):
    """A server whose environment happens to hold the test's sampling limit answers as any other: worker_env leaves
    it out, so Studio's replay of the cone band at 20.3 mm is answered, not refused for time."""
    import test_studio_cad_cone_band as band
    monkeypatch.setenv("OPENPHYSICS_CAD_WORKER", worker)
    monkeypatch.setenv("OPENPHYSICS_CAD_TEST_SAMPLING_LIMIT_S", "0")
    assert "OPENPHYSICS_CAD_TEST_SAMPLING_LIMIT_S" not in cad_replay.worker_env(60.0)
    monkeypatch.setenv("OPENPHYSICS_CAD_TEST_NO_SECOND_SAMPLING", "1")
    assert "OPENPHYSICS_CAD_TEST_NO_SECOND_SAMPLING" not in cad_replay.worker_env(60.0)
    reply = cad_replay.replay(band.document(), for_mesh=True, h_mm=20.3)
    assert reply["ok"], {k: reply.get(k) for k in ("code", "params")}
