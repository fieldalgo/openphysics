# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""tests/_support/process_memory.py: a child that dies without a reply is reported at once.

On Windows the spawned children of the 3D elasticity studies imported the POSIX-only
``resource`` module outside their ``try`` and died silently; the parent, still holding the
child's end of the pipe, waited for its two-hour ``poll``. These cases exercise the same paths
on every OS.
"""

import os
import subprocess
import sys
import time

import numpy as np
import pytest

from process_memory import child_env, limit_address_space, peak_rss_bytes, spawn_call


def _reply(value, conn):
    conn.send(("ok", value))


def _exit_silently(conn):
    os._exit(3)


def _import_a_missing_module(conn):
    import a_module_that_does_not_exist  # noqa: F401 - as `import resource` on Windows
    conn.send(("ok", None))


def _sleep(conn):
    time.sleep(60)


def test_a_reply_comes_back():
    assert spawn_call(_reply, (12,)) == (("ok", 12), 0)


def test_a_child_that_exits_without_a_reply_is_reported_at_once():
    t0 = time.perf_counter()
    reply, code = spawn_call(_exit_silently, timeout=600)
    assert reply == ("error", "the child exited with code 3 without a reply") and code == 3
    assert time.perf_counter() - t0 < 60


def test_a_child_that_fails_to_import_is_reported_at_once():
    t0 = time.perf_counter()
    reply, code = spawn_call(_import_a_missing_module, timeout=600)
    assert reply[0] == "error" and "without a reply" in reply[1] and code == 1
    assert time.perf_counter() - t0 < 60


def test_a_silent_child_is_killed_after_the_timeout():
    reply, code = spawn_call(_sleep, timeout=2)
    assert reply == ("error", "no reply in 2 s; the child was killed") and code != 0


def test_the_peak_is_in_bytes():
    assert 10 * 2 ** 20 < peak_rss_bytes() < 2 ** 40


@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="only Linux passes the parent's peak on")
def test_a_started_child_does_not_report_its_parents_peak():
    held = np.ones(300 * 2 ** 20 // 8)                                    # this process holds 300 MiB
    code = ("import resource; from process_memory import peak_rss_bytes; "
            "print(peak_rss_bytes(), resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024)")
    out = subprocess.run([sys.executable, "-c", code], env=child_env(), capture_output=True, text=True, check=True)
    own, inherited = map(int, out.stdout.split())
    assert own < 100 * 2 ** 20 < held.nbytes <= inherited
    assert peak_rss_bytes() >= held.nbytes


def _limited_child_without_resource(conn):
    """The elasticity studies' child as it runs where ``resource`` does not exist (Windows)."""
    sys.modules["resource"] = None
    try:
        limit_address_space(2 ** 40)
        conn.send(("ok", "ran without the limit"))
    except BaseException as exc:  # noqa: BLE001 - reported, as the studies' children do
        conn.send(("error", f"{type(exc).__name__}: {exc}"))


def test_without_resource_a_limited_run_is_refused_not_run_unlimited():
    reply, code = spawn_call(_limited_child_without_resource)
    assert reply == ("error", f"OSError: no address-space limit on {sys.platform}: the resource module is POSIX only")
    assert code == 0


def test_the_limit_is_set_or_refused():
    try:
        import resource
    except ImportError:
        try:
            limit_address_space(2 ** 40)
        except OSError as exc:
            assert "POSIX only" in str(exc)
        else:
            raise AssertionError("limit_address_space did not refuse")
        return
    hard = resource.getrlimit(resource.RLIMIT_AS)[1]
    limit = 2 ** 40 if hard == resource.RLIM_INFINITY else hard
    assert spawn_call(_limit_then_read, (limit,)) == (("ok", (limit, limit)), 0)


def _limit_then_read(limit, conn):
    import resource
    limit_address_space(limit)
    conn.send(("ok", resource.getrlimit(resource.RLIMIT_AS)))


def test_a_python_c_child_imports_the_helper():
    out = subprocess.run([sys.executable, "-c", "from process_memory import peak_rss_bytes; print(peak_rss_bytes())"],
                         capture_output=True, text=True, timeout=300, env=child_env(), check=False)
    assert out.returncode == 0, out.stderr
    assert int(out.stdout) > 0
