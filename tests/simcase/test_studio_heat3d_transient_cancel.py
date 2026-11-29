# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""TH7 (T1, main tier): Cancel a 3D transient run 3 s into its solve, on a real Studio server.

Pre-registered (Studio 3D physics draft §5; fixed before implementation, never loosened): a transient
run whose solve is estimated at >= 60 s is cancelled 3 s after its solve child starts. The child has
exited 2 s after Cancel, the run keeps nothing (cancelled, no result, no file left in the server's
temporary directory) and the server's RSS stays within 50 MB of its RSS before the run.

The solve: the TH3 heater-pulse bar on the extrude route at h = 2.1 mm (105,633 nodes) with 150 study
times (1/16 s apart). Its whole solve took 211 s on the development container (``mesh 2.9 s solve
211.3 s``, measured once while writing this check); galerkin's solve gives no estimate of its own, so
that measurement is the estimate. Its mesh is made first (the Mesh route), so the run's solve step
starts at once.

Collected only with ``OPENPHYSICS_STUDIO_W8=1`` (validate.yml's studio-mesh3d-w8 job, Linux: it reads
/proc), as W8 is. This file is self-contained: that job copies it out of the checkout.
"""
import json
import os
import socket
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

SOLVE_MEASURED_S = 211.3


def bar():
    return {"openphysics": "0.3", "name": "Heater pulse in a bar",
            "materials": {"bar": {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "1000 J/(m^3 K)"}},
            "geometry": {"version": 1, "components": {"bar": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": 0.05, "ymin": 0, "ymax": 0.05, "zmin": 0, "zmax": 0.2},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0,
                              "layers": [{"name": "rod", "thickness": 0.2, "material": "bar"}]}]}}},
            "physics": {"heat": {"type": "thermal.transient3d", "initial_temperature": "300 K",
                                 "prescribed_temperature": {"z0": "300 K", "z1": "300 K"},
                                 "heat_source_density": "1000 W/m^3", "heat_source_window": ["1 s", "3 s"]}},
            "study": {"type": "transient", "time": {"unit": "s", "values": [i / 16 for i in range(150)]}},
            "mesh": {"element_size": "0.0021 m"}}


def _call(url, body=None):
    data = None if body is None else json.dumps(body).encode("utf-8")
    method = "POST" if body is not None or url.endswith("/cancel") else "GET"
    req = urllib.request.Request(url, data=data, method=method, headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))


def _children(pid: int) -> set[int]:
    out = set()
    for task in Path(f"/proc/{pid}/task").iterdir():
        for child in (task / "children").read_text(encoding="ascii").split():
            try:
                cmdline = Path(f"/proc/{child}/cmdline").read_bytes()
            except FileNotFoundError:
                continue
            if b"resource_tracker" not in cmdline:
                out.add(int(child))
    return out


def _alive(pid: int) -> bool:
    try:
        state = Path(f"/proc/{pid}/stat").read_text(encoding="ascii").rsplit(")", 1)[1].split()[0]
    except FileNotFoundError:
        return False
    return state != "Z"


def _rss_mb(pid: int) -> float:
    for line in Path(f"/proc/{pid}/status").read_text(encoding="ascii").splitlines():
        if line.startswith("VmRSS:"):
            return int(line.split()[1]) / 1024
    raise AssertionError("no VmRSS")


def th7_cancel_a_transient_run_in_its_solve_on_a_real_server(tmp_path):
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    log = open(tmp_path / "server.log", "w", encoding="utf-8")
    scratch = tmp_path / "tmp"
    scratch.mkdir()
    env = {**os.environ, "TMPDIR": str(scratch)}
    server = subprocess.Popen([sys.executable, "-m", "simcase.studio", "--port", str(port), "--no-browser"],
                              stdout=log, stderr=subprocess.STDOUT, env=env)
    base = f"http://127.0.0.1:{port}"
    try:
        t0 = time.monotonic()
        while True:
            try:
                urllib.request.urlopen(base + "/api/model3d/display", timeout=5).read()
                break
            except OSError:
                assert server.poll() is None and time.monotonic() - t0 < 60, "the server did not start"
                time.sleep(0.2)
        doc = bar()
        job = _call(base + "/api/model3d/mesh", {"doc": doc})["job"]
        t0 = time.monotonic()
        while (status := _call(f"{base}/api/model3d/jobs/{job}"))["status"] == "running":
            assert time.monotonic() - t0 < 300, status
            time.sleep(0.2)
        assert status["status"] == "done", status
        while _children(server.pid):                        # the mesh child has gone
            assert time.monotonic() - t0 < 300
            time.sleep(0.1)
        rss_before = _rss_mb(server.pid)
        reply = _call(base + "/api/model3d/run", {"doc": doc})
        assert reply["reused"], reply
        run = reply["run"]
        children, started = set(), None
        while started is None or time.monotonic() - started < 3.0:
            found = _children(server.pid)
            if found and started is None:
                started = time.monotonic()                  # the solve child is there: 3 s from now
            children |= found
            assert time.monotonic() - t0 < 600, "the solve child did not start"
            time.sleep(0.05)
        status = _call(f"{base}/api/model3d/runs/{run}")
        assert status["status"] == "running" and status["step"] == "solve", status
        assert len(children) == 1, children
        (child,) = children
        _call(f"{base}/api/model3d/runs/{run}/cancel")
        cancelled_at = time.monotonic()
        while _alive(child) and time.monotonic() - cancelled_at < 2.0:
            time.sleep(0.02)
        exited = not _alive(child)
        status = _call(f"{base}/api/model3d/runs/{run}")
        try:
            urllib.request.urlopen(f"{base}/api/model3d/runs/{run}/values", timeout=10)
            kept = True
        except urllib.error.HTTPError as exc:
            kept = exc.code != 409
        time.sleep(1.0)
        rss_after = _rss_mb(server.pid)
        record = {"solve_measured_s": SOLVE_MEASURED_S, "exited_within_2_s": exited, "status": status["status"],
                  "has_result": status["has_result"], "kept": kept,
                  "files_left": sorted(p.name for p in scratch.iterdir()),
                  "rss_before_mb": round(rss_before, 1), "rss_after_mb": round(rss_after, 1),
                  "rss_growth_mb": round(rss_after - rss_before, 1)}
        print("TH7", json.dumps(record))
        assert exited and status["status"] == "cancelled" and not status["has_result"] and not kept
        assert record["files_left"] == []
        assert rss_after - rss_before <= 50.0
    finally:
        server.terminate()
        try:
            server.wait(10)
        except subprocess.TimeoutExpired:
            server.kill()
        log.close()


def test_th7_s_solve_is_one_a_run_takes():
    """Always collected (the installed-package runs need a result from every file): TH7's document is a
    thermal.transient3d document Studio reads, within the 200 times and the 2e7 values a run keeps."""
    from simcase import Document
    from simcase.thermal_transient3d import MAXIMUM_TIMES, MAXIMUM_VALUES
    doc = Document.from_dict(bar())
    times = doc.si["study"]["time"]
    assert len(times) == 150 <= MAXIMUM_TIMES and 150 * 105_633 <= MAXIMUM_VALUES
    assert doc.sole_physics()[1]["type"] == "thermal.transient3d"


# TH7 runs on main pushes and manual dispatch only (validate.yml's studio-mesh3d-w8 job, Linux: it reads
# /proc). Elsewhere it is not collected, rather than skipped: the installed-package runs fail on any skip.
if os.environ.get("OPENPHYSICS_STUDIO_W8") == "1":
    test_th7_cancel_a_transient_run_in_its_solve_on_a_real_server = th7_cancel_a_transient_run_in_its_solve_on_a_real_server
