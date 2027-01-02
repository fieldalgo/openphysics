# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A multiphysics sweep that solves again only what changed, and its points in worker processes.

Pre-registered checks (docs/packages/simcase/multiphysics_document.md):

- P1: every point equals the single document, bit for bit, without workers and with 1 or more.
- P3: what the flow reads makes it solved again, one change at a time; what it does not read does not.
- P4: the warnings of a flow used again are told at every point, and no later point changes the kept answer.
- F1 to F4: the factor of the heat matrix is used again where the matrix is the same, byte for byte, and only there.
- P5: a refused point, a worker that ends, a callback that raises, and a sweep whose process is killed.

The busbar here has elements of 1 mm; the measured checks at the registered sizes are in the docs.
"""

import copy
import json
import multiprocessing
import os
import signal
import subprocess
import sys
import time
import warnings
from functools import wraps
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, _solve_store, conjugate_heat3d, multiphysics, multiphysics_sweep, points
from simcase.cli import main
from simcase.reader import display_path

from test_multiphysics_sweep import assert_same, bar, by_hand, read, solved, strip, voltage

LEFT = ["physics", "current", "prescribed_electric_potential", "left"]
INLET = "stack.air.domain.x0"


def busbar(h="1 mm"):
    tree = read("examples/simcase/multiphysics_cooled_busbar3d.json")
    tree["mesh"]["element_size"] = h
    return tree


def fed_back(h="1 mm"):
    """The busbar whose conductivity follows its temperature, in an accepted loop."""
    tree = read("examples/simcase/multiphysics_cooled_busbar_feedback3d.json")
    tree["mesh"]["element_size"] = h
    return tree


def sweep(tree, keys, unit, values):
    return {**copy.deepcopy(tree), "study": {"type": "sweep", "parameter": ".".join(keys),
                                             "values": {"unit": unit, "values": list(values)}}}


@pytest.fixture
def flows(monkeypatch):
    """The flows that were solved: one entry for each call of the engine."""
    calls, real = [], conjugate_heat3d._flow_solver

    def counted(model):
        solver = real(model)

        @wraps(solver)
        def call(*arguments, **options):
            calls.append(model)
            return solver(*arguments, **options)
        return call
    monkeypatch.setattr(conjugate_heat3d, "_flow_solver", counted)
    return calls


def _bytes(flow):
    return [np.asarray(a).tobytes() for a in (flow.velocity, flow.pressure)]


def test_p1_p4_a_voltage_solves_the_flow_once_and_changes_no_point(flows, tmp_path, monkeypatch):
    kept, real = [], _solve_store.once

    def once(stage, reads, compute):
        answer = real(stage, reads, compute)
        if stage == "flow":
            kept.append((answer, _bytes(answer)))
        return answer
    monkeypatch.setattr(_solve_store, "once", once)
    solved(sweep(busbar(), LEFT, "mV", [1, 2]), tmp_path / "sweep")
    assert len(flows) == 1 and len(kept) == 2
    assert all(answer is kept[0][0] and _bytes(answer) == kept[0][1] for answer, _ in kept)
    solved(by_hand(busbar(), LEFT, "2 mV")).save(tmp_path / "alone")
    assert_same(tmp_path / "alone", tmp_path / "sweep" / "point_0001", models=False)


def _flow(tree):
    return tree["physics"]["cooling"]["flow"]


CHANGES = {
    "inlet velocity": (lambda t: _flow(t)["prescribed_velocity"].update({INLET: ["0.4 m/s", "0 m/s", "0 m/s"]}), True),
    "outlet traction": (lambda t: _flow(t)["traction"].update({"stack.air.domain.x1": ["0.01 Pa", "0 Pa", "0 Pa"]}), True),
    "body force": (lambda t: _flow(t).update(body_force_density=["0.1 N/m^3", "0 N/m^3", "0 N/m^3"]), True),
    "viscosity": (lambda t: t["materials"]["air"].update(dynamic_viscosity="1.9e-5 Pa s"), True),
    "density": (lambda t: t["materials"]["air"].update(mass_density="1.2 kg/m^3"), True),
    "flow model": (lambda t: _flow(t).update(model="flow.stokes3d"), True),
    "mesh size": (lambda t: t["mesh"].update(element_size="1.3 mm"), True),
    "geometry": (lambda t: t["geometry"]["components"]["busbar"]["domain"].update(ymax=4.1), True),
    "voltage": (lambda t: t["physics"]["current"]["prescribed_electric_potential"].update(left="1 mV"), False),
    "inlet temperature": (lambda t: t["physics"]["cooling"]["prescribed_temperature"].update({INLET: "301 K"}), False),
    "air's conductivity": (lambda t: t["materials"]["air"].update(thermal_conductivity="0.027 W/(m K)"), False),
    # the same flow in a loop, and the loop set otherwise
    "a loop": (lambda t: t.update(fed_back()), False),
    "loop settings": (lambda t: (t.update(fed_back()), t["study"]["loops"][0].update(relaxation=0.8, max_iterations=40)), False),
    "stress-free temperature": (lambda t: t["physics"]["structure"].update(stress_free_temperature="299 K"), False),
}


@pytest.fixture(scope="module")
def first():
    """What a sweep keeps after its first point, the busbar as it is."""
    store = _solve_store.Store()
    with _solve_store.using(store):
        multiphysics.run(Document.from_dict(busbar()), verbose=False)
    return store


@pytest.mark.parametrize("change", CHANGES)
def test_p3_the_flow_is_solved_again_exactly_when_what_it_reads_changed(change, first, monkeypatch):
    flows = []
    edit, again = CHANGES[change]
    tree = busbar()
    edit(tree)
    store = _solve_store.Store()
    store.kept.update(first.kept)

    class Solved(Exception):
        pass
    kept = first.kept["flow"][2]

    def ended(doc, path, function, *arguments):
        assert function(*arguments) is kept
        raise Solved

    real = conjugate_heat3d._flow_solver

    def asked(model):
        @wraps(real(model))
        def call(mesh, **options):
            flows.append(options)
            raise Solved
        return call
    # the point is ended at its flow: what a flow that is solved again gives is that of a document solved alone
    monkeypatch.setattr(conjugate_heat3d.flow3d, "solve_noting_pressure", ended)
    monkeypatch.setattr(conjugate_heat3d, "_flow_solver", asked)
    with _solve_store.using(store), pytest.raises(Solved):
        multiphysics.run(Document.from_dict(tree), verbose=False)
    assert len(flows) == (1 if again else 0)


def test_p3_the_settings_of_the_flow_s_solver_are_part_of_what_it_reads(monkeypatch):
    calls = []

    def solver(mesh, *, viscosity, tolerance=1e-9):
        calls.append(tolerance)
        return object()

    def tighter(mesh, *, viscosity, tolerance=1e-12):
        return solver(mesh, viscosity=viscosity, tolerance=tolerance)
    with _solve_store.using(_solve_store.Store()):
        for function, options in ((solver, {}), (solver, {}), (tighter, {}), (tighter, {}), (tighter, {"tolerance": 1e-10})):
            monkeypatch.setattr(conjugate_heat3d, "_flow_solver", lambda model, f=function: f)
            conjugate_heat3d.solve_flow("flow.stokes3d", None, {"viscosity": 1.0, **options})
    assert calls == [1e-9, 1e-12, 1e-10]


def test_p3_a_moved_node_and_a_velocity_at_one_point_are_read(monkeypatch):
    """What the sweeps above change together with something else, each alone."""
    from galerkin import Mesh3D, QuadraticMesh3D
    from simcase.flow3d import _callback
    calls = []

    def solver(mesh, *, prescribed_velocity):
        calls.append(mesh)
        return object()
    monkeypatch.setattr(conjugate_heat3d, "_flow_solver", lambda model: solver)

    def solve(height=1.0, point=(0.0, 0.0, 0.0), speed=1.0):
        mesh = Mesh3D(np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, height]], float), np.array([[0, 1, 2, 3]]))
        velocity = _callback((1.0, 0.0, 0.0), {point: (speed, 0.0, 0.0)})
        conjugate_heat3d.solve_flow("flow.stokes3d", QuadraticMesh3D(mesh), {"prescribed_velocity": {"x0": velocity}})
    with _solve_store.using(_solve_store.Store()):
        for count, changed in ((1, {}), (1, {}), (2, {"height": 1.5}), (3, {}), (4, {"point": (1.0, 0.0, 0.0)}), (5, {}),
                               (6, {"speed": 2.0})):
            solve(**changed)
            assert len(calls) == count, changed


def test_p3_a_mesh_is_made_again_for_another_text_and_other_coupled_inputs(monkeypatch):
    from simcase import thermal3d
    bars = [Document.from_dict(tree).views["heat"] for tree in (bar(route="meshloom"),) * 2 + (bar(2.0, "meshloom"),)]
    with _solve_store.using(_solve_store.Store()):
        one, same, other = (thermal3d.build(view)[0] for view in bars)
        assert one is same and len(other.nodes) != len(one.nodes)
    views = [Document.from_dict(busbar()).views["cooling"] for _ in range(2)]
    made, real = [], conjugate_heat3d.prepare
    monkeypatch.setattr(conjugate_heat3d, "prepare", lambda doc: made.append(doc) or real(doc))
    with _solve_store.using(_solve_store.Store()):
        for view in views:
            conjugate_heat3d._prepared(view)
        assert len(made) == 1
        views[1]._resolution = copy.copy(views[1]._resolution)
        views[1]._resolution.coupled_inputs = frozenset()
        conjugate_heat3d._prepared(views[1])
        assert len(made) == 2


def test_what_cannot_be_read_is_solved_again_and_a_failure_is_not_kept():
    calls = []
    with _solve_store.using(_solve_store.Store()):
        for reads in (lambda x: x, object(), np.array([object()]), {"a": lambda x: x}):
            for _ in range(2):
                _solve_store.once("s", reads, lambda: calls.append(0))
        assert len(calls) == 8

        def failing():
            calls.append(1)
            raise ValueError("no")
        for _ in range(2):
            with pytest.raises(ValueError, match="no"):
                _solve_store.once("s", 1, failing)
        assert calls[8:] == [1, 1]
    values = [0, 0.0, -0.0, False, "0", b"0", None, [0], (0,), {0: 0}, np.zeros(1), np.ones(1), np.zeros(1, int), np.zeros((1, 1)), [[], 0],
              [[0]], float("nan")]
    assert len({_solve_store.digest(v) for v in values}) == len(values)


@pytest.mark.parametrize("hooked", [False, True])
def test_p4_a_warning_is_given_with_every_use(hooked):
    from simcase.engine_warnings import _HOOK
    seen = []

    def compute():
        warnings.warn("coarse", RuntimeWarning, stacklevel=1)
        return 1
    with warnings.catch_warnings(record=True) as caught, _solve_store.using(_solve_store.Store()):
        warnings.simplefilter("always")
        if hooked:
            _HOOK.open(lambda message, *rest: seen.append(message))
        try:
            for _ in range(3):
                assert _solve_store.once("s", 1, compute) == 1
        finally:
            if hooked:
                _HOOK.close()
    assert [str(w) for w in (seen if hooked else [c.message for c in caught])] == ["coarse"] * 3


@pytest.fixture
def factors(monkeypatch):
    """The heat matrices that were factored."""
    from galerkin import conjugate_heat3d as engine
    found, real = [], engine.splu
    monkeypatch.setattr(engine, "splu", lambda matrix, **options: found.append(matrix) or real(matrix, **options))
    return found


@pytest.mark.parametrize("keys, unit, values, count", [
    (LEFT, "mV", [1, 2, 3], 1),
    (["physics", "cooling", "prescribed_temperature", INLET], "K", [300, 310], 1),
    (["physics", "cooling", "flow", "prescribed_velocity", INLET, 0], "m/s", [0.5, 0.4], 2),
    (["materials", "copper", "thermal_conductivity"], "W/(m K)", [400, 380], 2),
    (["materials", "air", "volumetric_heat_capacity"], "J/(m^3 K)", [1100, 1200], 2),
    (["materials", "copper", "electrical_conductivity"], "S/m", [58000000, 50000000], 1)])
def test_f1_a_sweep_factors_the_heat_matrix_again_only_when_it_changed(keys, unit, values, count, factors, tmp_path):
    """Whatever is swept, the last point is that of the document solved alone, bit for bit."""
    solved(sweep(busbar(), [display_path(keys)], unit, values), tmp_path / "sweep")
    assert len(factors) == count
    last = f"{values[-1]} {unit}"
    if keys[-1] == 0:
        keys, last = keys[:-1], [last, "0 m/s", "0 m/s"]
    solved(by_hand(busbar(), keys, last)).save(tmp_path / "alone")
    assert_same(tmp_path / "alone", tmp_path / "sweep" / f"point_{len(values) - 1:04d}", models=False)


def test_f2_a_changed_material_is_never_solved_with_the_matrix_before(factors):
    """Each value alone, one after the other in one store: a new factor, and the temperature of a run that keeps nothing."""
    edits = {"copper": lambda t: t["materials"]["copper"].update(thermal_conductivity="380 W/(m K)"),
             "air": lambda t: t["materials"]["air"].update(thermal_conductivity="0.027 W/(m K)"),
             "its heat capacity": lambda t: t["materials"]["air"].update(volumetric_heat_capacity="1200 J/(m^3 K)")}

    def temperature(tree):
        return multiphysics.run(Document.from_dict(tree), verbose=False).results["cooling"].heat.temperature.tobytes()
    seen = set()
    store = _solve_store.Store()
    with _solve_store.using(store):
        seen.add(temperature(busbar()))
    for name, edit in edits.items():
        tree = busbar()
        edit(tree)
        factors.clear()
        with _solve_store.using(store):
            kept = temperature(tree)
        assert len(factors) == 1, name
        assert kept == temperature(tree) and kept not in seen, name
        seen.add(kept)


def test_f3_a_factor_is_let_go_before_a_flow_is_solved_again(monkeypatch):
    """Not held beside it: the temperature in another flow needs another factor."""
    store, held = _solve_store.Store(), []
    monkeypatch.setattr(conjugate_heat3d, "_flow_solver", lambda model: lambda mesh, *, viscosity: held.append(len(store.factors.held)))
    _solve_store.release()                                      # nothing is kept outside a store
    with _solve_store.using(store):
        for viscosity in (1.0, 1.0, 2.0):
            store.factors.held["conjugate heat"] = (b"", None)
            conjugate_heat3d.solve_flow("flow.stokes3d", None, {"viscosity": viscosity})
            held.append(len(store.factors.held))
    assert held == [0, 0, 1, 0, 0]


def test_f4_the_warnings_of_two_heat_solves_at_once_stay_apart():
    import threading
    from simcase.conjugate_common import solve_heat
    shown, meet, out = warnings.showwarning, threading.Barrier(2, timeout=60), {}

    class Outside(UserWarning):
        def __init__(self, outside):
            super().__init__(outside)
            self.outside = outside

    def solve(mesh):
        meet.wait()
        warnings.warn(Outside(mesh), stacklevel=1)
        meet.wait()
        return mesh
    threads = [threading.Thread(target=lambda name=name: out.update({name: solve_heat(solve, Outside, name)})) for name in ("a", "b")]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert out == {"a": ("a", "a"), "b": ("b", "b")} and warnings.showwarning is shown


def _quiet(folder):
    """A sweep's own files without what depends on which process solved a point before."""
    summary = read(folder / "summary.json")
    summary.pop("timing")
    for point in summary["study"]["points"]:
        point.pop("reused", None)
    return summary, (folder / "sweep.csv").read_text(encoding="utf-8")


def _points(folder):
    return sorted(p.name for p in folder.iterdir() if p.is_dir())


@pytest.fixture(scope="module")
def alone(tmp_path_factory):
    out = tmp_path_factory.mktemp("alone") / "o"
    solved(voltage(strip(), values=(0.05, 0.1, 0.15, 0.2)), out)
    return out


def _assert_same_sweep(one, two, but=()):
    assert _points(one) == sorted(_points(two) + [f"point_{i:04d}" for i in but])
    for name in _points(two):
        assert_same(one / name, two / name)
    if not but:
        assert _quiet(one) == _quiet(two)


def _in_workers(out, on_event=None, workers=2, tree=None):
    doc = Document.from_dict(tree or voltage(strip(), values=(0.05, 0.1, 0.15, 0.2)))
    return multiphysics.run(doc, verbose=False, outdir=out, workers=workers, on_event=on_event)


def test_p1_a_loop_in_a_sweep_solves_the_flow_once_and_workers_change_no_point(flows, tmp_path):
    """That a point of such a sweep is the document written by hand is K12's, in test_multiphysics_cooled_conductor_feedback."""
    tree = fed_back("1.3 mm")
    loops = tree["study"]["loops"]
    loops[0]["tolerance"]["value"] = "0.1 K"           # the flow's reuse does not depend on how far the loop goes
    tree = sweep(tree, LEFT, "mV", [1.5, 2.5])
    tree["study"]["loops"] = loops
    solved(tree, tmp_path / "one")
    assert len(flows) == 1
    for i in range(2):                                 # the loops ran: each passes through the heat solve several times
        assert read(tmp_path / "one" / f"point_{i:04d}" / "summary.json")["loops"][0]["iterations"] > 2
    _in_workers(tmp_path / "two", tree=tree)
    _assert_same_sweep(tmp_path / "one", tmp_path / "two")


def _ending(monkeypatch, point, times):
    """Kill the worker that gets ``point``, the first ``times`` times."""
    give, left = points._give, [times]

    def killing(w, queue, tasks, *rest):
        give(w, queue, tasks, *rest)
        if w.index is not None and tasks[w.index]["index"] == point and left[0]:
            left[0] -= 1
            w.process.kill()
    monkeypatch.setattr(points, "_give", killing)


def test_p1_workers_write_what_one_process_writes(alone, tmp_path, monkeypatch):
    events = []
    _ending(monkeypatch, 2, 1)                         # and a worker that ends once costs nothing but time
    _in_workers(tmp_path / "o", events.append)
    _assert_same_sweep(alone, tmp_path / "o")
    started = [e for e in events if e["event"] == "point_started"]
    assert sorted(e["point"] for e in started) == [0, 1, 2, 3]
    assert started[0] == {"event": "point_started", "point": 0, "points": 4, "authored": "0.05 V"}
    finished = {e["point"]: e for e in events if e["event"] == "point_finished"}
    assert [finished[i]["entry"] for i in range(4)] == read(tmp_path / "o" / "summary.json")["study"]["points"]
    assert {e["event"] for e in events} <= {"point_started", "point_finished", "points_running"}
    log = (tmp_path / "o" / "log.txt").read_text(encoding="utf-8").splitlines()
    assert [line for line in log if line.startswith("point")] == [
        f"point {i} of 4: {v}" for i, v in enumerate(("0.05 V", "0.1 V", "0.15 V", "0.2 V"))]


def test_p5_a_point_whose_worker_ends_twice_is_refused_and_says_what_to_do(alone, tmp_path, monkeypatch):
    _ending(monkeypatch, 1, 2)
    result = _in_workers(tmp_path / "o")
    assert result.refused == [1]
    message = result.points[1]["message"]
    assert "ended without a result 2 times" in message and "memory may have been too small" in message
    assert "fewer workers" in message
    _assert_same_sweep(alone, tmp_path / "o", but=[1])


@pytest.mark.parametrize("failures", [1, 2])
def test_p5_a_point_that_finds_no_memory_in_a_worker_is_solved_once_more_then_refused(failures, tmp_path, monkeypatch):
    """The worker's function in this process, where its solve can be made to fail."""
    doc = Document.from_dict(voltage(strip(), values=(0.05, 0.1)))
    real, left = multiphysics_sweep._solve_point, [failures]

    def solve(job, i, state):
        if i == 1 and left[0]:
            left[0] -= 1
            (tmp_path / "o" / "point_0001.partial").mkdir()
            state.store.kept["old"] = None
            raise MemoryError("Unable to allocate 9 GiB")
        assert "old" not in state.store.kept
        return real(job, i, state)
    monkeypatch.setattr(multiphysics_sweep, "_solve_point", solve)
    monkeypatch.setattr(multiphysics_sweep, "_WORKER", {"token": None})
    answers = []

    class Pool:
        def __init__(self, workers, runner):
            self.workers = workers

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            pass

        def run(self, tasks, max_nodes, finish, started, waiting):
            for k, task in enumerate(tasks):
                started(k)
                answers.append(multiphysics_sweep._point_in_worker(task))
                finish({"index": k, "status": "ok", "summary": answers[-1]})
    monkeypatch.setattr(points, "WorkerPool", Pool)
    result = multiphysics.run(doc, verbose=False, outdir=tmp_path / "o", workers=2)
    assert left == [0]
    if failures == 1:
        assert [p["status"] for p in result.points] == ["done", "done"]
        return
    assert [p["status"] for p in result.points] == ["done", "refused"] and _points(tmp_path / "o") == ["point_0000"]
    assert "2 times for lack of memory (MemoryError: Unable to allocate 9 GiB)" in result.points[1]["message"]
    assert "larger elements" in result.points[1]["message"]
    assert "fewer workers" in multiphysics_sweep._memory_words(2)


def test_p5_without_workers_a_lack_of_memory_ends_the_sweep(tmp_path, monkeypatch):
    def solve(*arguments):
        raise MemoryError
    monkeypatch.setattr(multiphysics_sweep, "_solve_point", solve)
    with pytest.raises(MemoryError):
        multiphysics.run(Document.from_dict(voltage(strip())), verbose=False, outdir=tmp_path / "o")


def test_p5_an_exception_of_the_callback_ends_the_workers(alone, tmp_path):
    class Stop(Exception):
        pass
    stop = Stop("enough")

    def on_event(event):
        if event["event"] == "point_finished" and event["point"]:
            raise stop
    with pytest.raises(Stop) as raised:
        _in_workers(tmp_path / "o", on_event)
    assert raised.value is stop and not multiprocessing.active_children()
    status = [p["status"] for p in read(tmp_path / "o" / "summary.json")["study"]["points"]]
    assert sorted(status) == ["cancelled", "cancelled", "done", "done"]
    assert _points(tmp_path / "o") == [f"point_{i:04d}" for i, s in enumerate(status) if s == "done"]
    for name in _points(tmp_path / "o"):
        assert_same(alone / name, tmp_path / "o" / name)


@pytest.mark.skipif(not hasattr(signal, "SIGKILL"), reason="the signal is POSIX's")
def test_p5_no_worker_outlives_a_killed_sweep(tmp_path):
    model, script = tmp_path / "m.json", tmp_path / "s.py"
    model.write_text(json.dumps(voltage(strip(0.02), values=[0.01 * k for k in range(1, 60)])), encoding="utf-8")
    script.write_text(f"""
import multiprocessing
from simcase import Document, multiphysics
def told(event):
    if event["event"] == "point_started" and event["point"] == 2:
        print(*(p.pid for p in multiprocessing.active_children()), flush=True)
if __name__ == "__main__":
    multiphysics.run(Document.load({str(model)!r}), verbose=False, outdir={str(tmp_path / "o")!r}, workers=2, on_event=told)
""", encoding="utf-8")
    with subprocess.Popen([sys.executable, str(script)], stdout=subprocess.PIPE, text=True,
                          env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)}) as sweeping:
        workers = [int(pid) for pid in sweeping.stdout.readline().split()]
        sweeping.kill()
    assert len(workers) == 2

    def alive(pid):
        if sys.platform == "win32":                    # there os.kill(pid, 0) asks nothing: it sends Ctrl-C
            said = subprocess.run(["tasklist", "/NH", "/FI", f"PID eq {pid}"], capture_output=True, text=True, check=True).stdout
            return str(pid) in said
        try:
            # one that nobody waits for (a container without an init) stays as a zombie
            return Path(f"/proc/{pid}/stat").read_text().rpartition(")")[2].split()[0] != "Z"
        except OSError:
            pass
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            return False
        return not Path("/proc/self/stat").exists()
    until = time.monotonic() + 20
    while any(map(alive, workers)) and time.monotonic() < until:
        time.sleep(0.05)
    assert not any(map(alive, workers))


def test_the_memory_bounds_the_workers(monkeypatch):
    from simcase import available_memory
    events = []
    sweeping = multiphysics_sweep._Sweep(Document.from_dict(voltage(strip())), False, events.append, None)
    memory = {"peak": 1000, "now": 400}
    for available, fit in ((600, 1), (100, 1), (1600, 2), (2599, 2), (9000, 4), (None, 4)):
        monkeypatch.setattr(available_memory, "available_bytes", lambda a=available: a)
        assert sweeping.fitting(4, memory) == fit, available
    assert events[2] == {"event": "workers_reduced", "asked": 4, "workers": 2, "peak_bytes": 1000, "available_bytes": 1600}
    assert len(events) == 4 and len([line for line in sweeping.result.log if "of 4 workers" in line]) == 4
    now, peak = available_memory.resident_bytes()
    if sys.platform.startswith("linux"):
        assert 0 < now <= peak


def test_workers_are_a_saved_sweep_s_only(tmp_path, capsys):
    doc = Document.from_dict(voltage(strip()))
    with pytest.raises(ValueError, match="workers needs outdir"):
        multiphysics.run(doc, verbose=False, workers=2)
    with pytest.raises(ValueError, match="on_result"):
        multiphysics.run(doc, verbose=False, workers=2, outdir=tmp_path / "o", on_result=print)
    with pytest.raises(ValueError, match="positive integer"):
        multiphysics.run(doc, verbose=False, workers=0, outdir=tmp_path / "o")
    with pytest.raises(ValueError, match="sweep only"):
        multiphysics.run(Document.from_dict(strip()), verbose=False, workers=2)
    single = tmp_path / "single.json"
    single.write_text(json.dumps(strip()), encoding="utf-8")
    capsys.readouterr()
    assert main(["run", str(single), "-o", str(tmp_path / "o"), "--workers", "2"]) == 2
    assert "sweep" in capsys.readouterr().err
    assert not (tmp_path / "o").exists()


def test_inner_events_name_their_point_and_an_entry_comes_with_its_end():
    events = []
    multiphysics.run(Document.from_dict(voltage(strip(), values=(0.1, 0.2))), verbose=False, on_event=events.append)
    inner = [e for e in events if e["event"].startswith("physics")]
    ahead = [e for e in inner if e["event"] == "physics_preparing"]
    assert [e["point"] for e in inner if e not in ahead] == [0] * 6 + [1] * 6
    assert [(e["point"], e["physics"]) for e in ahead] == [(0, "structure"), (1, "structure")]
    assert list(inner[0]) == ["event", "physics", "point"]
    ends = [e for e in events if e["event"] == "point_finished"]
    assert [e["entry"]["value"] for e in ends] == [0.1, 0.2] and list(ends[0]) == [
        "event", "point", "points", "status", "seconds", "entry"]


def test_the_quantity_a_sweep_can_vary():
    tree = strip()
    value, quantity = multiphysics_sweep.swept_quantity(tree, "physics.dc.prescribed_electric_potential.right")
    assert value == tree["physics"]["dc"]["prescribed_electric_potential"]["right"] and quantity == "prescribed_electric_potential"
    assert multiphysics_sweep.swept_quantity(tree, "physics.dc.type") is None
    assert multiphysics_sweep.swept_quantity(tree, "mesh.element_size") is None
