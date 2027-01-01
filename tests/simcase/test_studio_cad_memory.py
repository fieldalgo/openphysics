# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The solve child's memory limit (simcase.studio.cad_memory): on this system (Linux, Windows, macOS) a watchdog
refuses a child whose resident memory passes the limit, with CAD_RESULT_LIMIT memory and no record; a child under
its limit finishes; with the watchdog off, the backstop (Linux RLIMIT_AS, Windows Job Object) refuses a runaway
allocation, and a failed allocation inside numpy's linear algebra raises MemoryError instead of aborting.

Each child is started with ``cad_memory.popen`` and enforces the limit with ``cad_memory.enter_child``, as the
solve children do. The limit is set from the child's own resident baseline after the imports plus a headroom, so
the tests do not depend on the machine's memory. The backend is the running system's: the same tests run each
backend on its own CI runner.
"""
import json
import subprocess
import sys
import textwrap

import pytest

from simcase.studio import cad_memory

from test_studio_cad_study import native  # noqa: F401

PRELUDE = """
import json, sys
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from simcase.studio import cad_memory
warm, watch = sys.argv[2] == "1", sys.argv[3] == "1"
limit = cad_memory.enter_child(cad_memory.emit_refusal_line(int(sys.argv[1])), warm=warm, watch=watch)
def done(**extra):
    print(json.dumps(dict(ok=True, resident_mb=cad_memory.resident_mb(), **extra)), flush=True)
def refused():
    answer = cad_memory.memory_error_refusal(limit) or dict(ok=False, code="CAD_HEAT", refused="MemoryError")
    print(json.dumps(answer), flush=True)
"""


def child(body, limit_mb, warm=True, watch=True):
    """Run ``body`` (after PRELUDE) in a limited child; its last stdout line as JSON, its return code, its
    stderr."""
    code = PRELUDE + textwrap.dedent(body)
    args = [sys.executable, "-c", code, str(int(limit_mb)), str(int(warm)), str(int(watch))]
    proc = cad_memory.popen(args, limit_mb, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    stdout, stderr = proc.communicate(b"", timeout=600)
    lines = [line for line in stdout.decode().splitlines() if line.strip()]
    return (json.loads(lines[-1]) if lines else None), proc.returncode, stderr.decode()


@pytest.fixture(scope="module")
def baseline():
    """A child's resident memory after its imports and the warm-up, with a large limit, in MB."""
    answer, code, err = child("done()", 1 << 20)
    assert code == 0 and answer["ok"], err
    return answer["resident_mb"]


def has_backstop():
    return cad_memory.backstop_mb(1000) is not None


def at_threshold(limit):
    """The least peak a refusal by the watchdog can state: it stops above the threshold, and ``peak_mb`` is given to 0.1 MB."""
    return round(cad_memory.threshold_mb(limit), 1)


def test_the_backend_is_known_on_the_supported_systems():
    assert cad_memory.backend() in ("linux", "windows", "macos")
    assert cad_memory.backend("linux") == "linux" and cad_memory.backend("win32") == "windows"
    assert cad_memory.backend("darwin") == "macos" and cad_memory.backend("sunos5") is None


def test_the_threshold_and_the_backstop_follow_the_limit():
    assert cad_memory.threshold_mb(150) == pytest.approx(142.5)              # 5 % of the limit
    assert cad_memory.threshold_mb(8192) == pytest.approx(8192 - 409.6)
    assert cad_memory.threshold_mb(20000) == pytest.approx(20000 - 512)        # at most 512 MB
    assert cad_memory.backstop_mb(8192, "linux", unbacked=430) == pytest.approx(3 * 8192 + 64 + 430)
    assert cad_memory.backstop_mb(8192, "win32") == pytest.approx(3 * 8192 + 64 + 512)
    assert cad_memory.backstop_mb(8192, "darwin") is None
    assert cad_memory.WATCHDOG_POLL_S == 0.02


def test_a_child_under_its_limit_finishes(baseline):
    answer, code, err = child("""
        blocks = [np.ones(10 * 2**20 // 8) for _ in range(10)]          # 100 MB
        done(total=float(sum(b.sum() for b in blocks)))
    """, baseline + 400)
    assert code == 0 and answer["ok"], (answer, err)


def test_the_watchdog_refuses_a_child_that_allocates_past_its_limit(baseline, record_property):
    """50 MB steps 50 ms apart: the watchdog (a 20 ms poll) refuses within one step past its threshold. The
    overshoot over the limit is recorded."""
    limit = int(baseline + 300)
    answer, code, err = child("""
        import time
        blocks = []
        for _ in range(200):                                            # up to 10 GB in 50 MB steps
            blocks.append(np.ones(50 * 2**20 // 8))
            time.sleep(0.05)
        done()
    """, limit)
    assert code == 0, (code, err)
    assert answer["code"] == "CAD_RESULT_LIMIT" and "record" not in answer, answer
    p = answer["params"]
    assert list(p) == ["reason", "limit", "mechanism", "peak_mb"] and p["reason"] == "memory"
    assert p["limit"] == limit and p["mechanism"] == cad_memory.WATCHDOGS[cad_memory.backend()]
    record_property("overshoot_mb", round(p["peak_mb"] - limit, 1))
    assert at_threshold(limit) <= p["peak_mb"] <= cad_memory.threshold_mb(limit) + 50 + 5, p


def test_the_backstop_refuses_a_runaway_allocation_without_the_watchdog(baseline):
    """macOS has no backstop: there the watchdog is the only limit, and this test checks that it has none."""
    if not has_backstop():
        assert cad_memory.backend() == "macos" and cad_memory.backstop_mb(1000) is None
        return
    answer, code, err = child("""
        blocks = []
        try:
            for _ in range(400):                                        # up to 20 GB in 50 MB steps
                blocks.append(np.ones(50 * 2**20 // 8))
            done()
        except MemoryError:
            refused()
    """, baseline + 100, watch=False)
    assert code == 0, (code, err)
    assert answer["code"] == "CAD_RESULT_LIMIT", answer
    assert answer["params"]["mechanism"] == cad_memory.BACKSTOPS[cad_memory.backend()]
    assert answer["params"]["peak_mb"] > baseline + 100                         # the watchdog would have refused


def test_a_superlu_factorization_that_outgrows_the_limit_is_refused(baseline):
    """A 3D Laplacian on 40^3 nodes, whose SuperLU fill needs several hundred MB, limited to 150 MB above the
    child's baseline."""
    answer, code, err = child("""
        n = 40
        I, e = sp.identity(n), np.ones(n)
        T = sp.diags([-e[:-1], 2 * e, -e[:-1]], [-1, 0, 1])
        A = (sp.kron(sp.kron(T, I), I) + sp.kron(sp.kron(I, T), I) + sp.kron(sp.kron(I, I), T)).tocsc()
        try:
            lu = splu(A)
            done(nnz=int(lu.nnz))
        except MemoryError:
            refused()
    """, baseline + 150)
    assert code == 0, (code, err)
    assert answer["code"] == "CAD_RESULT_LIMIT" and answer["params"]["reason"] == "memory", answer


@pytest.mark.parametrize("operation", ["matmul", "solve", "eigh"])
def test_a_failed_allocation_in_numpy_linear_algebra_raises_instead_of_aborting(baseline, operation):
    """Under the backstop alone, matrices that fit and an operation whose result or workspace does not: the child
    must raise MemoryError and answer, not be killed by an abort in BLAS or LAPACK (a signal would show as a
    negative return code). Without a backstop (macOS) the watchdog refuses it."""
    answer, code, err = child(f"""
        op = {operation!r}
        try:
            # 10000 for the product: at 8000 the matrix and its product (1 GB) fit Windows's backstop of the job
            # object (3 x 213 + 576 MB here), and the loop ended without a refusal there
            for size in (1000, 2000, 3000, 4000, 6000, 8000) + ((10000,) if op == "matmul" else ()):
                a = np.random.default_rng(0).random((size, size))
                if op == "matmul":
                    r = a @ a.T
                elif op == "solve":
                    r = np.linalg.solve(a + size * np.eye(size), np.ones((size, size)))
                else:
                    r = np.linalg.eigh(a + a.T)[0]
                del a, r
            done()
        except MemoryError:
            refused()
    """, baseline + 160, watch=not has_backstop())
    assert code == 0, (f"the child ended with code {code} instead of answering", err[-2000:])
    assert answer["code"] == "CAD_RESULT_LIMIT", answer


FILL_THEN_BLAS = """
    keep = []
    try:
        while True:
            keep.append(np.ones(8 * 2**20 // 8))                           # fill the backstop in 8 MB steps
    except MemoryError:
        keep.pop(); keep.pop()                                              # about 16 MB of headroom
    try:
        for n in (800, 1500, 2500):
            a = np.random.default_rng(0).random((n, n)); r = a @ a; del a, r
        done(after="blas")
    except MemoryError:
        refused()
"""


def test_blas_after_the_backstop_is_reached_raises_because_its_buffers_were_made_first(baseline):
    """The finding behind ``enter_child``'s warm-up: scipy's OpenBLAS allocates its per-thread buffers at the
    first threaded BLAS call and exits the process when that fails. A child that fills its backstop with arrays
    and only then multiplies matrices must still answer (the buffers were made before the backstop)."""
    if not has_backstop():
        assert cad_memory.backend() == "macos"
        return
    answer, code, err = child(FILL_THEN_BLAS, baseline + 120, watch=False)
    assert "Memory allocation still failed" not in err, err[-500:]
    assert code == 0 and answer["code"] == "CAD_RESULT_LIMIT", (code, answer, err[-500:])


def test_a_child_whose_blas_could_not_allocate_is_refused_by_its_parent(baseline):
    """Without the warm-up, the child that fills its backstop and then multiplies matrices is ended by OpenBLAS
    (exit code 1 and its message); the parent's ``child_failure`` maps exactly that to the refusal, peak unknown.
    On Linux (scipy's OpenBLAS, measured) the child must end this way; on Windows, whose BLAS may not end the
    process, it may answer the refusal itself."""
    if not has_backstop():
        assert cad_memory.backend() == "macos"
        return
    limit = int(baseline + 120)
    answer, code, err = child(FILL_THEN_BLAS, limit, warm=False, watch=False)
    if answer is None or cad_memory.backend() == "linux":
        assert code == 1 and cad_memory.BLAS_ALLOCATION_FAILURE.decode() in err, (code, err[-500:])
        mapped = cad_memory.child_failure(code, err.encode(), limit)
        assert mapped["code"] == "CAD_RESULT_LIMIT" and mapped["params"]["limit"] == limit
        assert mapped["params"]["mechanism"] is None and mapped["params"]["peak_mb"] is None
    else:
        assert code == 0 and answer["code"] == "CAD_RESULT_LIMIT", (code, answer, err[-500:])


def test_only_the_blas_exit_of_a_limited_child_is_mapped_to_the_refusal():
    message = b"OpenBLAS error: Memory allocation still failed after 10 retries, giving up.\n"
    assert cad_memory.child_failure(1, message, 8192)["params"] == dict(reason="memory", limit=8192, mechanism=None,
                                                                       peak_mb=None)     # the child ended
    assert cad_memory.child_failure(1, b"Traceback ...", 8192) is None
    assert cad_memory.child_failure(1, b"warning\n  " + message, 8192) is not None           # the whole line
    longer = b"note: OpenBLAS error: Memory allocation still failed after 10 retries, giving up.\n"
    other = b"OpenBLAS error: Memory allocation still failed after 5 retries, giving up.\n"
    assert cad_memory.child_failure(1, longer, 8192) is None and cad_memory.child_failure(1, other, 8192) is None
    assert cad_memory.child_failure(0, message, 8192) is None
    assert cad_memory.child_failure(2, message, 8192) is None and cad_memory.child_failure(-9, message, 8192) is None
    assert cad_memory.child_failure(1, message, None) is None


def test_the_linux_backstop_adds_the_address_space_the_child_reserved_but_has_not_touched(baseline):
    """RLIMIT_AS is the backstop of the limit plus the unbacked address space when it applied (the libraries and
    thread stacks), so that a limit just above the resident baseline does not refuse the child at once."""
    answer, code, err = child("""
        soft = None
        if cad_memory.backend() == "linux":            # no resource module on Windows
            import resource
            soft = resource.getrlimit(resource.RLIMIT_AS)[0]
        done(soft=soft, unbacked=cad_memory.unbacked_mb())
    """, baseline + 50)
    assert code == 0 and answer["ok"], (answer, err[-500:])
    if cad_memory.backend() == "linux":
        assert answer["unbacked"] > 0
        bare = cad_memory.backstop_mb(int(baseline + 50), "linux") * 2**20
        assert bare < answer["soft"] <= bare + (answer["unbacked"] + 64) * 2**20
    else:
        assert answer["unbacked"] == 0.0


def test_a_cad_solve_child_whose_factorization_outgrows_its_limit_is_refused(native):
    """The real solve child (``python -m simcase.studio.cad_study``) on a plate cantilever at h 0.5 mm (43,127
    tetrahedra, a SuperLU factor of 33.4M entries, about 500 MB): limited to 150 MB above its own baseline, the
    watchdog refuses it with CAD_RESULT_LIMIT memory and no record; with a large limit it solves."""
    import os
    from simcase.studio import cad_mesh, cad_study
    from test_studio_cad_study import LEFT, RIGHT, Jobs, document, material
    cond = [dict(id="bc81", kind="fixed", faces=[LEFT]),
            dict(id="bc82", kind="force", fx=0.0, fy=0.0, fz=-1e3, faces=[RIGHT])]
    doc = dict(document("plate", cond, dict(kind="structural"),
                        materials=[material(young_modulus=2e11, poisson_ratio=0.3)]), version=14)
    checked = cad_study.check(doc, "study99", 0.5, None)
    built = cad_mesh.mesh(dict(checked["prepared"], doc=checked["model"]), jobs=Jobs(),
                          solve=cad_study.solve_profile(checked))
    payload = json.dumps([built["volume_mesh"], cad_study.plain(cad_study.inputs_of(checked))]).encode()

    def solve(limit_mb):
        proc = cad_memory.popen([sys.executable, "-m", "simcase.studio.cad_study"], limit_mb, stdin=subprocess.PIPE,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)})
        out, err = proc.communicate(payload, timeout=600)
        return proc.returncode, json.loads(out) if out.strip() else None, err.decode()

    base, _, _ = child("""
        import simcase.studio.cad_study, galerkin.elasticity3d
        done()
    """, 1 << 20)
    code, answer, err = solve(int(base["resident_mb"]) + 150)
    assert code == 0, (code, err[-500:])
    assert answer["code"] == "CAD_RESULT_LIMIT" and answer["params"]["reason"] == "memory", answer
    assert answer["params"]["mechanism"] == cad_memory.WATCHDOGS[cad_memory.backend()]
    assert answer["params"]["peak_mb"] > 0 and "record" not in answer
    code, answer, err = solve(1 << 20)
    assert code == 0 and "refused" not in answer and answer["measured"]["factors"]["structure"]["count"] == 1, err[-500:]


def test_a_first_order_structure_that_passes_the_estimate_and_outgrows_the_limit_is_stopped_and_says_why(native, monkeypatch):
    """Through the job route, the last fence of cad_document_v16.md section 21.2: the estimate takes a first-order
    structure's memory at 1.2 times the count, so a run whose count is too low can start. The plate cantilever of the
    test above (43,127 tetrahedra, about 500 MB) under a limit of 300 MB, its checks before and after meshing replaced here so
    that it starts: the watchdog stops the solve, and the answer names the memory, the limit and the peak, with no record."""
    from simcase.studio import cad_limits, cad_runs
    from test_studio_cad_study import LEFT, RIGHT, document, material
    from test_studio_cad_sweep_job import Jobs, finish
    doc = dict(document("plate", [dict(id="bc81", kind="fixed", faces=[LEFT]),
                                  dict(id="bc82", kind="force", fx=0.0, fy=0.0, fz=-1e3, faces=[RIGHT])], dict(kind="structural"),
                        materials=[material(young_modulus=2e11, poisson_ratio=0.3)]), version=14)
    limit = 300
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, str(limit))
    monkeypatch.setattr(cad_limits, "before_meshing_refusal", lambda *a, **k: None)
    monkeypatch.setattr(cad_limits, "after_meshing_refusal", lambda *a, **k: None)
    runs = cad_runs.CadRuns(Jobs())
    view = finish(runs, runs.start(doc, "study99", 0.5), timeout=600)
    assert view["status"] == "refused" and view["code"] == "CAD_RESULT_LIMIT" and "record" not in view, view.get("code")
    p = view["params"]
    assert p["reason"] == "memory" and p["limit"] == limit and p["peak_mb"] >= at_threshold(limit)
    assert p["mechanism"] == cad_memory.WATCHDOGS[cad_memory.backend()]
    assert "memory" in view["refused"] and str(limit) in view["refused"], view["refused"]


def test_a_run_without_a_setting_has_one_limit_in_the_server_and_its_solve(native, monkeypatch):
    """cad_document_v16.md section 31, on a computer read as 4,000 MB: the estimate, the watchdog and the solve child's own
    reading, which decides whether to factor, all have 3,000 MB, by the direct route and as a job."""
    from simcase.studio import cad_limits, cad_runs, cad_study, cad_worker_memory
    from test_studio_cad_study import LEFT, RIGHT, document, material
    from test_studio_cad_sweep_job import Jobs, finish
    doc = dict(document("plate", [dict(id="bc81", kind="fixed", faces=[LEFT]),
                                  dict(id="bc82", kind="force", fx=0.0, fy=0.0, fz=-1e3, faces=[RIGHT])], dict(kind="structural"),
                        materials=[material(young_modulus=2e11, poisson_ratio=0.3)]), version=14)
    monkeypatch.delenv(cad_limits.LIMIT_VARIABLE, raising=False)
    monkeypatch.setattr(cad_worker_memory, "memory_mb", lambda: 4000.0)
    cad_limits.default_limit_mb.cache_clear()
    started, real = [], cad_memory.popen

    def popen(args, limit_mb, **kwargs):
        started.append((limit_mb, kwargs["env"][cad_limits.LIMIT_VARIABLE]))
        return real(args, limit_mb, **kwargs)
    monkeypatch.setattr(cad_memory, "popen", popen)
    try:
        assert cad_study.estimate(doc, "study99", 4.0)["limits"]["memory_mb"] == 3000
        assert cad_study.run(doc, "study99", 4.0, jobs=Jobs())["ok"]
        runs = cad_runs.CadRuns(Jobs())
        assert finish(runs, runs.start(doc, "study99", 4.0), timeout=600)["status"] == "done"
    finally:
        cad_limits.default_limit_mb.cache_clear()
    assert started == [(3000, "3000")] * 2


def test_a_memory_error_is_the_backstops_refusal_and_the_generic_failure_without_one():
    """A MemoryError in a solve child is refused as the backstop's (Linux, Windows); macOS has no backstop, so
    the watchdog did not fire and the MemoryError stays the generic failure (None here)."""
    linux = cad_memory.memory_error_refusal(800, "linux")
    assert linux["code"] == "CAD_RESULT_LIMIT" and linux["params"]["mechanism"] == "rlimit_as"
    assert linux["params"]["limit"] == 800
    assert cad_memory.memory_error_refusal(800, "win32")["params"]["mechanism"] == "job_object"
    assert cad_memory.memory_error_refusal(800, "darwin") is None


@pytest.mark.parametrize("order", [1, 2])
def test_a_factorization_superlu_cannot_allocate_is_the_memory_refusal(native, monkeypatch, order):
    """SuperLU reports some failed allocations as SystemError("gstrf was called with invalid arguments"); the child
    ended with it unnamed. Another SystemError is not called memory."""
    import galerkin._elasticity3d as elastic
    from simcase.studio import cad_mesh, cad_study
    from test_studio_cad_study import LEFT, RIGHT, Jobs, document, material
    study = dict(kind="structural", **({"element_order": 2} if order == 2 else {}))
    doc = dict(document("plate", [dict(id="bc81", kind="fixed", faces=[LEFT]),
                                  dict(id="bc82", kind="force", fx=0.0, fy=0.0, fz=-1e3, faces=[RIGHT])], study,
                        materials=[material(young_modulus=2e11, poisson_ratio=0.3)]), version=16)
    checked = cad_study.check(doc, "study99", 4.0, None)
    built = cad_mesh.mesh(dict(checked["prepared"], doc=checked["model"]), jobs=Jobs(),
                          solve=cad_study.solve_profile(checked))
    given = (built["volume_mesh"], cad_study.plain(cad_study.inputs_of(checked)))

    def full(matrix, **options):
        raise SystemError(message)
    monkeypatch.setattr(elastic, "_scipy_splu", full)
    monkeypatch.setattr(cad_memory, "backend", lambda platform=None: "linux")
    message = "gstrf was called with invalid arguments"
    answer = cad_study._reply(*given, limit_mb=8192)
    assert answer["code"] == "CAD_RESULT_LIMIT", answer
    assert (answer["params"]["reason"], answer["params"]["limit"]) == ("memory", 8192)
    message = "something else"
    with pytest.raises(SystemError, match="something else"):
        cad_study._reply(*given, limit_mb=8192)


@pytest.mark.slow
def test_the_watchdog_refuses_a_job_route_run_whose_solve_outgrows_the_limit(native, monkeypatch, record_property):
    """Through the job route: a 10 mm cube at h 0.28 mm (227,789 tetrahedra) heated for one time step, whose matrix is
    factored once. (Until 2026-12-31 it was an electric cube; one of this size is now solved by iteration in much less
    memory, as steady heat is.) The resident memory rises from about 315 MB to about 555 MB during the factorization
    (measured on Linux with a 4,096 MB limit: one factorization, 24.0 million entries). The calibrated checks before and after
    meshing (which would refuse it first) are replaced here, in this test only, so that the solve child runs.
    At a 460 MB limit the watchdog (threshold 437 MB) refuses it with no record: the resident memory stays above
    437 MB for about two thirds of the factorization, many polls, so the refusal does not depend on a poll landing in one
    of the short allocation spikes, as it would with a threshold above that end. The overshoot past the limit is
    recorded."""
    import copy as _copy
    from simcase.studio import cad_limits, cad_runs
    from test_studio_cad_study import FIXTURES, LEFT, RIGHT, document
    from test_studio_cad_sweep_job import Jobs, finish
    fixture = _copy.deepcopy(FIXTURES["plate"])
    for command in fixture["commands"]:
        if command["op"] == "sketch":
            for c in command["constraints"]:
                if c["id"] in ("width", "height"):
                    c["value"] = 10
        elif command["op"] == "extrude":
            command["depth"] = 10
    FIXTURES["cube10"] = fixture
    try:
        doc = document("cube10", [dict(id="bc91", kind="fixed_temperature", kelvin=300.0, faces=[LEFT]),
                                  dict(id="bc92", kind="fixed_temperature", kelvin=400.0, faces=[RIGHT])],
                       dict(kind="transient_heat", initial_kelvin=300.0, time=dict(end_s=1.0, steps=1)))
    finally:
        del FIXTURES["cube10"]
    limit = 460
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, str(limit))
    monkeypatch.setattr(cad_limits, "before_meshing_refusal", lambda *a, **k: None)
    monkeypatch.setattr(cad_limits, "after_meshing_refusal", lambda *a, **k: None)
    runs = cad_runs.CadRuns(Jobs())
    view = finish(runs, runs.start(doc, "study99", 0.28), timeout=1800)
    assert view["status"] == "refused" and "record" not in view, {k: v for k, v in view.items() if k != "record"}
    p = view["params"]
    assert p["reason"] == "memory" and p["limit"] == limit
    assert p["mechanism"] == cad_memory.WATCHDOGS[cad_memory.backend()] and p["peak_mb"] >= at_threshold(limit)
    record_property("overshoot_mb", round(p["peak_mb"] - limit, 1))
