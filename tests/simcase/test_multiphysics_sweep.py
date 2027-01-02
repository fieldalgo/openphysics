# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A sweep of a multiphysics document: one value of one physics, several points, each a document of its own.

Pre-registered checks (fixed before the sweep was written; docs/packages/simcase/multiphysics_document.md):

- S1: every point equals the single document with that value written by hand, bit for bit: the 2D chain, the 3D
  chain on both mesh routes, heat -> optical modes.
- S2, S3, S4: closed forms of a bar heated by its own current, at 0.05, 0.1 and 0.2 V. With q = sigma (V/L)^2,
  -k theta'' = q and theta = 0 at both ends: theta = sigma V^2 x (L - x) / (2 k L^2), its largest value
  sigma V^2 / (8 k) and its mean sigma V^2 / (12 k), both without L. Two walls hold the bar with
  E alpha A mean(theta); a strip held through its plane has the mean sigma_zz = -E alpha mean(theta) / (1 - nu).
- S5: the modes of a slab at a uniform 310 K against the dispersion of a slab between PEC walls, over the wavelength.
- S6: the order of the values changes no point.
- S7: physics that the value does not reach are solved once, and the points stay those of S1.
- S8: a loop in a sweep: converged points at their fixed point, a diverging one refused, the next one solved.
- S9: refused points, an interrupt, a defect, a failing save, a folder that exists: words, status, files.
- S10: the command line, ``save`` and ``outdir`` write the same.
- S11: with ``outdir`` the result of a point is let go before the next one.
- S12: a single document's run is what it was (the tests of the chains and of heat -> modes, unchanged).
"""

import copy
import csv
import gc
import io
import json
import math
import warnings
import weakref

import numpy as np
import pytest
from scipy.optimize import brentq

from simcase import Document, DocumentError, multiphysics, registry, run
from simcase.cli import main

from multiphysics_fixtures import heated_slab, relay_document, relay_kind

VOLTS = (0.05, 0.1, 0.2)
SIGMA, K, E, ALPHA = 1e5, 10.0, 2e11, 1.2e-5                       # the 3D bar
LENGTH, AREA = 0.02, 0.01 * 0.005


def read(path):
    with open(path, encoding="utf-8") as stream:
        return json.load(stream)


def strip(h=0.1):
    tree = read("examples/simcase/multiphysics_joule_thermoelastic_strip.json")
    tree["mesh"]["element_size"] = f"{h} mm"
    return tree


def bar(h=2.5, route="extrude"):
    tree = read("examples/simcase/multiphysics_joule_thermoelastic_bar3d.json")
    tree["mesh"]["element_size"] = f"{h} mm"
    if route == "meshloom":
        block = tree["geometry"]["components"]["bar"]
        block["features"] = [{"name": "bar", "type": "box", "xmin": 0, "xmax": 20, "ymin": 0, "ymax": 10, "zmin": 0,
                              "zmax": 5, "material": "alloy"}]
        names = {"left": "x0", "right": "x1", "bottom": "y0"}
        for entry in tree["physics"].values():
            for key in ("prescribed_electric_potential", "prescribed_temperature", "supports"):
                if key in entry:
                    entry[key] = {names.get(k, k): v for k, v in entry[key].items()}
    return tree


def swept(tree, parameter, unit, values, **study):
    data = list(values) if unit is None else {"unit": unit, "values": list(values)}
    return {**copy.deepcopy(tree), "study": {"type": "sweep", "parameter": parameter, "values": data, **study}}


def voltage(tree, side="right", values=VOLTS):
    return swept(tree, f"physics.dc.prescribed_electric_potential.{side}", "V", values)


def by_hand(tree, keys, text):
    """The single document with one value written by hand; nothing of ``simcase.sweep`` is used."""
    tree = copy.deepcopy(tree)
    node = tree
    for key in keys[:-1]:
        node = node[key]
    assert keys[-1] in node
    node[keys[-1]] = text
    tree["study"] = {"type": "single"}
    return tree


def timeless(value):
    if isinstance(value, dict):
        return {k: timeless(v) for k, v in value.items() if k != "timing"}
    return [timeless(v) for v in value] if isinstance(value, list) else value


def assert_same(one, two, models=True):
    """Two result folders: the same files, the same bytes in every array, the same text but for times."""
    files = sorted(str(p.relative_to(one)) for p in one.rglob("*") if p.is_file())
    assert files == sorted(str(p.relative_to(two)) for p in two.rglob("*") if p.is_file())
    assert any(f.endswith("fields.npz") for f in files)
    for name in files:
        if name.endswith(".npz"):
            with np.load(one / name) as a, np.load(two / name) as b:
                assert sorted(a) == sorted(b)
                for key in a:
                    if key == "metadata_json":
                        assert timeless(json.loads(str(a[key]))) == timeless(json.loads(str(b[key]))), name
                    else:
                        assert a[key].dtype == b[key].dtype and a[key].shape == b[key].shape, (name, key)
                        assert a[key].tobytes() == b[key].tobytes(), (name, key)
        elif name.endswith(".json") and (models or not name.endswith("model.json")):
            assert timeless(read(one / name)) == timeless(read(two / name)), name


def solved(tree, out=None):
    return multiphysics.run(Document.from_dict(tree), verbose=False, outdir=out)


CASES = {
    "strip": (strip, lambda t: voltage(t), ["physics", "dc", "prescribed_electric_potential", "right"],
              ["0.05 V", "0.1 V", "0.2 V"]),
    "bar": (bar, lambda t: voltage(t, "left"), ["physics", "dc", "prescribed_electric_potential", "left"],
            ["0.05 V", "0.1 V", "0.2 V"]),
    "bar, meshloom": (lambda: bar(route="meshloom"), lambda t: voltage(t, "x0"),
                      ["physics", "dc", "prescribed_electric_potential", "x0"], ["0.05 V", "0.1 V", "0.2 V"]),
    "slab, temperature": (heated_slab, lambda t: swept(t, "physics.heat1.prescribed_temperature.top", "K", [310, 330]),
                          ["physics", "heat1", "prescribed_temperature", "top"], ["310 K", "330 K"]),
    # S7: a later physics is swept, so the ones before it are used again
    "slab, wavelength": (heated_slab, lambda t: swept(t, "physics.modes1.vacuum_wavelength", "um", [1.5, 1.6]),
                         ["physics", "modes1", "vacuum_wavelength"], ["1.5 um", "1.6 um"]),
    "bar, stress-free temperature": (bar, lambda t: swept(t, "physics.structure.stress_free_temperature", "K",
                                                          [290, 295]),
                                     ["physics", "structure", "stress_free_temperature"], ["290 K", "295 K"]),
}
REUSED = {"slab, wavelength": ["heat1"], "bar, stress-free temperature": ["dc", "heat"]}


@pytest.mark.parametrize("case", CASES)
def test_s1_s7_every_point_is_the_document_written_by_hand(case, tmp_path):
    base, sweep, keys, texts = CASES[case]
    if "meshloom" in case and not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    found = solved(sweep(base()), tmp_path / "sweep")
    assert [p["status"] for p in found.points] == ["done"] * len(texts)
    for i, text in enumerate(texts):
        assert found.points[i]["authored"] == text
        assert found.points[i]["reused"] == (REUSED.get(case, []) if i else [])
        alone = run(Document.from_dict(by_hand(base(), keys, text)), verbose=False).save(tmp_path / f"alone{i}")
        assert_same(tmp_path / "sweep" / f"point_{i:04d}", alone)


def _axial(folder, name, key):
    with np.load(folder / name / "fields.npz") as data:
        return np.array(data["node_coordinates"])[:, 0], np.array(data[key])


def _rise_error(folder, volts, sigma, k, length):
    x, temperature = _axial(folder, "heat", "temperature")
    largest = sigma * volts ** 2 / (8 * k)
    exact = sigma * volts ** 2 * x * (length - x) / (2 * k * length ** 2)
    return temperature - 300.0, float(np.abs(temperature - 300.0 - exact).max()) / largest


def _proportional(fields, tolerance):
    scaled = [f / v ** 2 for f, v in zip(fields, VOLTS)]
    size = np.abs(scaled[1]).max()
    assert max(np.abs(s - scaled[1]).max() for s in scaled) <= tolerance * size


def _wall(point):
    (value,) = [v for n, v, u in point["summary"] if n == "structure/reaction_force_by_support/left/0" and u == "N"]
    return value


def test_s2_s3_the_temperature_and_the_wall_force_follow_the_voltage_squared(tmp_path):
    found = solved(voltage(bar(1.25), "left"), tmp_path / "o")
    rises = []
    for i, volts in enumerate(VOLTS):
        rise, error = _rise_error(tmp_path / "o" / f"point_{i:04d}", volts, SIGMA, K, LENGTH)
        assert error <= 1e-2
        rises.append(rise)
    assert [SIGMA * v ** 2 / (8 * K) for v in VOLTS] == pytest.approx([3.125, 12.5, 50.0])
    _proportional(rises, 1e-9)
    force = [_wall(p) for p in found.points]
    assert force == pytest.approx([250.0, 1000.0, 4000.0], rel=1e-2)
    _proportional([np.array([f]) for f in force], 1e-8)


def test_s3_the_wall_force_converges_at_every_point(tmp_path):
    errors = []
    for i, h in enumerate((2.5, 1.25, 0.625)):
        found = solved(voltage(bar(h), "left"), tmp_path / str(i))
        errors.append([abs(_wall(p) - E * ALPHA * AREA * SIGMA * v ** 2 / (12 * K)) for p, v in zip(found.points, VOLTS)])
    for coarse, middle, fine in zip(*errors):
        assert coarse > middle > fine
        assert math.log2(middle / fine) >= 1.5


def test_s4_the_strip_s_temperature_and_mean_stress_converge_at_every_point(tmp_path):
    sigma, k, length, young, alpha, nu = 1000.0, 2.0, 1e-3, 1e10, 1e-5, 0.25
    rise_errors, stress_errors = [], []
    for i, h in enumerate((0.1, 0.05, 0.025)):
        solved(voltage(strip(h)), tmp_path / str(i))
        rises, rise_row, stress_row = [], [], []
        for j, volts in enumerate(VOLTS):
            folder = tmp_path / str(i) / f"point_{j:04d}"
            rise, error = _rise_error(folder, volts, sigma, k, length)
            rises.append(rise)
            rise_row.append(error)
            with np.load(folder / "structure" / "fields.npz") as data:
                p = data["node_coordinates"][data["triangles"]]
                a, b = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
                area = np.abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])
                mean = float(np.average(data["stress_zz"], weights=area))
            exact = -young * alpha * sigma * volts ** 2 / (12 * k * (1 - nu))
            stress_row.append(abs(mean / exact - 1))
        _proportional(rises, 1e-9)
        rise_errors.append(rise_row)
        stress_errors.append(stress_row)
    for errors, limit in ((rise_errors, 5e-3), (stress_errors, 1e-2)):
        for coarse, middle, fine in zip(*errors):
            assert coarse > middle > fine and fine <= limit
            assert math.log2(middle / fine) >= 1.5


def _slab_index(wavelength):
    """TE0 of the 310 K slab of 0.22 um between PEC walls 1.2 um below and 0.98 um above it, lengths in um."""
    k0, core, clad = 2 * math.pi / wavelength, 3.48 + 1.8e-4 * 10, 1.444 + 1.0e-5 * 10

    def mismatch(n):
        k, g = k0 * math.sqrt(core ** 2 - n ** 2), k0 * math.sqrt(n ** 2 - clad ** 2)
        return k * 0.22 - math.atan(g / math.tanh(g * 1.2) / k) - math.atan(g / math.tanh(g * 0.98) / k)
    return brentq(mismatch, clad + 1e-12, core - 1e-12, xtol=1e-15)


WAVELENGTHS = (1.50, 1.55, 1.60)


def _slab_errors(h, out):
    found = solved(swept(heated_slab(h), "physics.modes1.vacuum_wavelength", "um", WAVELENGTHS), out)
    index = [[v for n, v, _ in p["summary"] if n == "modes1/effective_index/0/0"][0] for p in found.points]
    return [abs(n / _slab_index(w) - 1) for n, w in zip(index, WAVELENGTHS)]


def test_s5_the_modes_follow_the_dispersion_of_the_slab(tmp_path):
    assert max(_slab_errors(0.04, tmp_path / "a")) <= 3e-3
    assert max(_slab_errors(0.02, tmp_path / "b")) <= 1e-3


def test_s5_the_modes_converge_with_order_two(tmp_path):
    errors = [_slab_errors(h, tmp_path / str(h)) for h in (0.04, 0.02, 0.01)]
    for coarse, middle, fine in zip(*errors):
        assert 1.8 <= math.log2(coarse / middle) <= 2.2
        assert 1.8 <= math.log2(middle / fine) <= 2.2


@pytest.mark.parametrize("case", ["strip", "slab, wavelength"])
def test_s6_the_order_of_the_values_changes_no_point(case, tmp_path):
    base, sweep, _, texts = CASES[case]
    tree = sweep(base())
    solved(tree, tmp_path / "up")
    tree["study"]["values"]["values"].reverse()
    down = solved(tree, tmp_path / "down")
    assert [p["authored"] for p in down.points] == texts[::-1]
    for i in range(len(texts)):
        assert_same(tmp_path / "up" / f"point_{i:04d}", tmp_path / "down" / f"point_{len(texts) - 1 - i:04d}")


# -- test-local kinds ------------------------------------------------------------------------------

@pytest.fixture
def relays(monkeypatch):
    calls = []
    kind = relay_kind(calls=calls)
    monkeypatch.setitem(registry._KINDS, kind.name, kind)
    return calls


def test_s7_a_physics_the_value_does_not_reach_is_solved_once(relays):
    tree = relay_document({"a": ("test.relay", 1, 300), "b": ("test.relay", 1, 1), "c": ("test.relay", 2, 1),
                           "aside": ("test.relay", 1, 5)}, {"ab": ("a.y", "b.x"), "bc": ("b.y", "c.x")})
    found = solved(swept(tree, "physics.b.offset", "K", [1, 2, 3]))
    names = [name for name, _ in relays]
    assert (names.count("a"), names.count("aside"), names.count("b"), names.count("c")) == (1, 1, 3, 3)
    assert [p["reused"] for p in found.points] == [[], ["a", "aside"], ["a", "aside"]]
    for i, offset in enumerate((1, 2, 3)):
        assert found.results[i].results["c"].y == pytest.approx(2 * (300 + offset) + 1, abs=1e-12)
        assert set(found.results[i].couplings) == {"ab", "bc"}
        assert found.results[i].results["a"] is found.results[0].results["a"]


@pytest.mark.parametrize("case", REUSED)
def test_s7_the_views_of_the_physics_used_again_are_the_same_at_every_point(case):
    """Why their answer may be used again without a look at each point."""
    base, _, keys, texts = CASES[case]
    points = [Document.from_dict(by_hand(base(), keys, text)) for text in texts]
    for name in REUSED[case]:
        assert len({p.views[name].canonical_json() for p in points}) == 1
    assert len({p.views[keys[1]].canonical_json() for p in points}) == len(texts)


def test_s7_a_warning_of_a_physics_used_again_is_told_at_every_point(monkeypatch):
    """The solve warns and its result holds a copy of the view, so the warning is on the view alone."""
    kind = relay_kind()
    solve = kind.coupling.solve

    def warning(state, inputs, verbose):
        result, produced = solve(state, inputs, verbose)
        result.doc = state.view.copy()
        if state.name == "a":
            warnings.warn("the relay a is coarse", UserWarning, stacklevel=1)
        return result, produced
    object.__setattr__(kind.coupling, "solve", warning)
    monkeypatch.setitem(registry._KINDS, kind.name, kind)
    tree = relay_document({"a": ("test.relay", 1, 300), "b": ("test.relay", 1, 301)}, {"ab": ("a.y", "b.x")})
    found = solved(swept(tree, "physics.b.offset", "K", [301, 302]))
    assert found.points[1]["reused"] == ["a"]
    told = [[(d.code, d.path, d.message) for d in found.results[i].doc.diagnostics if d.severity == "warning"] for i in (0, 1)]
    assert told[0] == told[1] == [("W-ENGINE", "physics.a", "UserWarning: the relay a is coarse")]


def _loop(gain=0.5, **over):
    loop = {"physics": ["a", "b"], "method": "fixed_point",
            "tolerance": {"port": "a.y", "norm": "max_abs", "value": "1e-9 K"}, "max_iterations": 60,
            "relaxation": 1.0, **over}
    return relay_document({"a": ("test.relay", gain, 1), "b": ("test.relay", 0.5, 2)},
                          {"ab": ("a.y", "b.x"), "ba": ("b.y", "a.x")}, [loop])


def test_s8_a_point_whose_loop_diverges_is_refused_and_the_next_one_runs(relays, tmp_path):
    tree = _loop()
    found = solved(swept(tree, "physics.a.gain", None, [0.5, 4, 1], loops=tree["study"]["loops"]))
    assert [p["status"] for p in found.points] == ["done", "refused", "done"]
    bad = found.points[1]
    assert (bad["code"], bad["path"]) == ("E-LOOP-DIVERGED", "study.loops")
    assert "did not converge in 60 iterations" in bad["message"]
    for i, gain in ((0, 0.5), (2, 1.0)):
        contraction = gain * 0.5                       # y_a = gain (0.5 y_a + 2) + 1
        exact = (2 * gain + 1) / (1 - contraction)
        bound = 1e-9 / (1 - contraction) + 1e-12       # |x - x*| <= |G(x) - x| / (1 - contraction)
        assert np.abs(found.results[i].results["a"].y - exact).max() <= bound
        assert found.results[i].loops[0]["converged"] is True
    assert sorted(found.results) == [0, 2]


def test_s8_a_loop_the_value_does_not_reach_is_solved_once(relays):
    tree = _loop()
    tree["physics"]["after"] = {"type": "test.relay", "gain": 1, "offset": "3 K"}
    tree["couplings"]["out"] = {"from": "b.y", "to": "after.x", "transfer": "same_mesh"}
    found = solved(swept(tree, "physics.after.offset", "K", [1, 2], loops=tree["study"]["loops"]))
    assert found.points[1]["reused"] == ["a", "b"]
    assert [name for name, _ in relays].count("after") == 2
    assert found.results[0].loops == found.results[1].loops and len(found.results[1].loops) == 1


# -- failures ---------------------------------------------------------------------------------------

def _failing(at, exc, kind="electric.steady2d"):
    """The dc entry's solve raises ``exc`` at the calls ``at`` (from 0)."""
    hook, calls = registry.kind_of_type(kind).coupling, []
    solve = hook.solve

    def failing(*arguments):
        calls.append(None)
        if len(calls) - 1 in at:
            raise exc
        return solve(*arguments)
    object.__setattr__(hook, "solve", failing)
    return lambda: object.__setattr__(hook, "solve", solve)


@pytest.fixture
def failing():
    undo = []
    yield lambda *a, **k: undo.append(_failing(*a, **k))
    for one in undo:
        one()


def _write(tree, path):
    path.write_text(json.dumps(tree), encoding="utf-8")
    return str(path)


def _names(folder):
    return sorted(p.name for p in folder.iterdir())


TOP = ["log.txt", "model.json", "summary.json", "sweep.csv"]


@pytest.mark.parametrize("exc, code", [(DocumentError("dc: no answer", path="physics.dc", code="E-DOMAIN"), "E-DOMAIN"),
                                       (ValueError("singular"), None), (RuntimeError("no convergence"), None)])
def test_s9_a_refused_point_does_not_stop_the_sweep(exc, code, failing, tmp_path, capsys):
    failing({1}, exc)
    out = tmp_path / "o"
    assert main(["run", _write(voltage(strip()), tmp_path / "d.json"), "-o", str(out), "--quiet"]) == 2
    err = capsys.readouterr().err
    assert f"point 1 (0.1 V) refused: {exc}" in err or "point 1 (0.1) refused" in err
    summary = read(out / "summary.json")
    assert [p["status"] for p in summary["study"]["points"]] == ["done", "refused", "done"]
    assert summary["study"]["points"][1]["code"] == code and summary["complete"] is True
    assert _names(out) == sorted([*TOP, "point_0000", "point_0002"])
    rows = list(csv.reader(io.StringIO((out / "sweep.csv").read_text(encoding="utf-8"))))
    assert rows[0][:3] == ["value [V]", "status", "code"]
    assert [r[:3] for r in rows[1:]] == [["0.05", "done", ""], ["0.1", "refused", code or ""], ["0.2", "done", ""]]
    assert not any(rows[2][3:])


def test_s9_a_sweep_whose_every_point_is_refused_is_written(failing, tmp_path):
    failing({0, 1, 2}, ValueError("singular"))
    found = solved(voltage(strip()), tmp_path / "o")
    assert found.refused == [0, 1, 2] and _names(tmp_path / "o") == TOP


@pytest.mark.parametrize("exc", [KeyboardInterrupt(), MemoryError(), KeyError("a defect"), TypeError("a defect"),
                                 NotImplementedError("a defect")])
def test_s9_an_interrupt_and_a_defect_end_the_sweep_and_keep_what_was_solved(exc, failing, tmp_path):
    failing({1}, exc)
    with pytest.raises(type(exc)):
        solved(voltage(strip()), tmp_path / "o")
    summary = read(tmp_path / "o" / "summary.json")
    assert [p["status"] for p in summary["study"]["points"]] == ["done", "cancelled", "cancelled"]
    assert summary["complete"] is False
    assert _names(tmp_path / "o") == sorted([*TOP, "point_0000"])


def test_s9_a_point_that_cannot_be_saved_ends_the_sweep(monkeypatch, tmp_path):
    save = multiphysics.MultiphysicsRunResult.save

    def full(self, outdir):
        if outdir.name.startswith("point_0001"):
            outdir.mkdir(parents=True)
            raise OSError("No space left on device")
        return save(self, outdir)
    monkeypatch.setattr(multiphysics.MultiphysicsRunResult, "save", full)
    with pytest.raises(OSError, match="No space left"):
        solved(voltage(strip()), tmp_path / "o")
    assert [p["status"] for p in read(tmp_path / "o" / "summary.json")["study"]["points"]] == [
        "done", "cancelled", "cancelled"]
    # a half-written point has a name that is no point's
    assert _names(tmp_path / "o") == sorted([*TOP, "point_0000", "point_0001.partial"])


def test_s9_an_existing_folder_is_refused_and_left_as_it_was(tmp_path, capsys):
    """As a single run from the command line: nothing of a longer earlier sweep can be read as a point."""
    out = tmp_path / "o"
    first = solved(voltage(strip()), out)
    before = {p: p.read_bytes() for p in out.rglob("*") if p.is_file()}
    shorter = voltage(strip(), values=(0.3,))
    assert main(["run", _write(shorter, tmp_path / "d.json"), "-o", str(out), "--quiet"]) == 1
    assert "output already exists" in capsys.readouterr().err
    with pytest.raises(FileExistsError):
        solved(shorter, out)
    with pytest.raises(FileExistsError):
        solved(shorter).save(out)
    assert {p: p.read_bytes() for p in out.rglob("*") if p.is_file()} == before
    assert first.save(out) == out                      # already there
    with pytest.raises(ValueError, match="not in memory"):
        first.save(tmp_path / "elsewhere")


def test_s10_the_command_line_python_and_outdir_write_the_same(tmp_path):
    tree = swept(heated_slab(), "physics.modes1.vacuum_wavelength", "um", [1.5, 1.6])
    path = _write(tree, tmp_path / "d.json")
    assert main(["run", path, "-o", str(tmp_path / "cli"), "--quiet"]) == 0
    solved(tree, tmp_path / "outdir")
    run(Document.load(path), verbose=False).save(tmp_path / "saved")
    assert_same(tmp_path / "cli", tmp_path / "outdir")
    assert_same(tmp_path / "cli", tmp_path / "saved")
    summary = read(tmp_path / "cli" / "summary.json")
    assert summary["result"] == "multiphysics-run-v1"
    assert not {"physics", "couplings", "loops"} & set(summary)
    assert [p["folder"] for p in summary["study"]["points"]] == ["point_0000", "point_0001"]
    assert summary["study"]["values"] == {"unit": "m", "values": [1.5e-6, 1.6e-6]}
    told = [d for d in summary["diagnostics"] if d["code"] == "I-MODES-NOT-MATCHED"]
    assert len(told) == 1 and told[0]["severity"] == "info" and told[0]["path"] == "physics.modes1"


@pytest.mark.parametrize("name", ["on_event", "on_result"])
def test_s9_an_exception_of_a_callback_ends_the_sweep(name):
    def stop(*arguments):
        if name == "on_result" or arguments[0]["event"] == "physics_started":
            raise ValueError("the caller stops")
    with pytest.raises(ValueError, match="the caller stops"):
        multiphysics.run(Document.from_dict(voltage(strip())), verbose=False, **{name: stop})


@pytest.mark.parametrize("points", [2, 12])
def test_s11_the_result_of_a_point_is_let_go(points, monkeypatch, tmp_path):
    alive, most = weakref.WeakSet(), []
    make = multiphysics.MultiphysicsRunResult.__init__

    def counted(self, *a, **k):
        make(self, *a, **k)
        alive.add(self)
        gc.collect()
        most.append(len(alive))
    monkeypatch.setattr(multiphysics.MultiphysicsRunResult, "__init__", counted)
    monkeypatch.setattr(multiphysics.MultiphysicsRunResult, "__hash__", object.__hash__, raising=False)
    found = solved(voltage(strip(), values=[0.01 * (i + 1) for i in range(points)]), tmp_path / "o")
    gc.collect()
    assert len(most) == points and max(most) == 1 and len(alive) == 0 and found.results == {}


# -- reading ------------------------------------------------------------------------------------------

def errors(tree):
    try:
        Document.from_dict(tree)
    except DocumentError as exc:
        return [(d.code, d.path) for d in exc.diagnostics if d.severity == "error"]
    return []


RIGHT = "physics.dc.prescribed_electric_potential.right"


@pytest.mark.parametrize("parameter, values, expected", [
    (RIGHT, None, ("E-KEY-MISSING", "study.values")),
    (RIGHT, {"unit": "V", "values": []}, ("E-VALUE-FORM", "study.values")),
    (RIGHT, {"unit": "V", "values": [0.1, 0.10]}, ("E-VALUE-FORM", "study.values[1]")),
    (RIGHT, [0.1, 0.2], ("E-UNIT-MISSING", "study.values")),
    (RIGHT, {"values": [0.1, 0.2]}, ("E-UNIT-MISSING", "study.values")),
    (RIGHT, {"unit": "K", "values": [0.1, 0.2]}, ("E-UNIT-DIMENSION", "study.values.unit")),
    (RIGHT, {"unit": "V", "values": [0.1, math.inf]}, ("E-JSON", "study.values.values[1]")),
    (RIGHT, {"unit": "V", "values": [0.1, "much"]}, ("E-VALUE-FORM", "study.values[1]")),
    (RIGHT, {"unit": "V", "values": list(range(1, 1002))}, ("E-VALUE-FORM", "study.values")),
    (RIGHT, {"unit": "V", "from": 0, "to": 1, "count": 3}, ("E-KEY-UNKNOWN", "study.values.count")),
    (RIGHT, 0.1, ("E-VALUE-FORM", "study.values")),
    ("physics.ac.prescribed_electric_potential.right", {"unit": "V", "values": [1]}, ("E-CONTRACT", "study.parameter")),
    ("physics.dc.no_such_key", {"unit": "V", "values": [1]}, ("E-CONTRACT", "study.parameter")),
    ("physics.dc.prescribed_electric_potential", {"unit": "V", "values": [1]}, ("E-CONTRACT", "study.parameter")),
    ("physics.structure.plane", ["stress", "strain"], ("E-CONTRACT", "study.parameter")),
    ("materials.strip", {"unit": "S/m", "values": [1]}, ("E-CONTRACT", "study.parameter")),
    ("materials.strip.no_such_key", {"unit": "S/m", "values": [1]}, ("E-CONTRACT", "study.parameter")),
    ("geometry.parameters.w.value", {"unit": "mm", "values": [1]}, ("E-CONTRACT", "study.parameter")),
    ("mesh.element_size", {"unit": "mm", "values": [1]}, ("E-CONTRACT", "study.parameter")),
    # a value the physics refuses names its point, before anything is solved
    ("physics.heat.prescribed_temperature.left", {"unit": "K", "values": [300, -5]}, ("E-DOMAIN", "study.values[1]")),
    ("materials.strip.electrical_conductivity", {"unit": "S/m", "values": [1000, -1]}, ("E-DOMAIN", "study.values[1]")),
])
def test_refusals_before_anything_is_solved(parameter, values, expected):
    tree = {**strip(), "study": {"type": "sweep", "parameter": parameter, "values": values}}
    if values is None:
        del tree["study"]["values"]
    assert expected in errors(tree)


def test_a_value_its_kind_refuses_names_the_point_and_a_count_is_written_whole():
    tree = swept(heated_slab(), "physics.modes1.mode_count", None, [1, 0])
    with pytest.raises(DocumentError, match=r"point 1 \(0\): expected at least one mode") as caught:
        Document.from_dict(tree)
    assert (caught.value.code, caught.value.path) == ("E-DOMAIN", "study.values[1]")
    values = Document.from_dict(swept(heated_slab(), "physics.modes1.mode_count", None, [1, 2])).si["study"]["values"]
    assert values == [1, 2] and all(type(v) is int for v in values)


def test_the_value_of_an_annotated_quantity_can_be_swept():
    tree = strip()
    tree["physics"]["structure"]["stress_free_temperature"] = {"value": "300 K", "accept": {"W-MAGNITUDE": "known"}}
    doc = Document.from_dict(swept(tree, "physics.structure.stress_free_temperature.value", "degC", [20, 30]))
    assert doc.si["study"]["values"] == [293.15, 303.15]


@pytest.mark.parametrize("name", ["=dc", "@dc", "\tdc", "\rdc", "+dc", "-dc"])
def test_no_header_of_sweep_csv_can_start_a_formula(name):
    """A header starts with a physics name, so a spreadsheet would read such a name as a formula: it is refused."""
    tree = json.loads(json.dumps(strip()).replace('"dc', json.dumps(name)[:-1]))
    assert name in tree["physics"]
    for study in ({"type": "single"}, {"type": "sweep", "parameter": f"physics.{name}.prescribed_electric_potential.right",
                                       "values": {"unit": "V", "values": [0.1]}}):
        assert any(code == "E-CONTRACT" and path.startswith("physics") for code, path in errors({**tree, "study": study}))


def test_every_cell_of_sweep_csv_starts_as_written_by_simcase(tmp_path):
    found = solved(swept(strip(), "physics.structure.stress_free_temperature", "K", [290, 310]), tmp_path / "o")
    head, *rows = csv.reader(io.StringIO((tmp_path / "o" / "sweep.csv").read_text(encoding="utf-8")))
    assert head[:3] == ["value [K]", "status", "code"]
    assert all(h.split("/")[0] in ("dc", "heat", "structure") for h in head[3:])
    for row, point in zip(rows, found.points):
        assert row[1:3] == [point["status"], ""]
        assert [float(c) for c in (row[0], *row[3:])] == [point["value"], *(v for _, v, _ in point["summary"])]


def _said(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree)
    (found,) = [d for d in caught.value.diagnostics if d.severity == "error"]
    return found.code, found.path, found.message


def test_a_value_with_its_accept_says_how_it_can_be_swept():
    accept = {"accept": {"W-MAGNITUDE": "known"}}
    tree = strip()
    tree["physics"]["structure"]["stress_free_temperature"] = {"value": "300 K", **accept}
    path = "physics.structure.stress_free_temperature"
    code, where, words = _said(swept(tree, path, "K", [290, 310]))
    assert (code, where) == ("E-CONTRACT", "study.parameter") and f"is swept as '{path}.value'" in words
    assert errors(swept(tree, path + ".value", "K", [290, 310])) == []
    # under a name the value alone can be swept, and its accept is written in the entry
    tree = strip()
    tree["physics"]["dc"]["prescribed_electric_potential"]["right"] = {"value": "0.2 V", **accept}
    code, where, words = _said(voltage(tree))
    assert (code, where) == ("E-CONTRACT", "study.parameter") and "its accept in physics.dc.accept" in words
    tree = strip()
    tree["physics"]["dc"].update(accept)
    assert errors(voltage(tree)) == []


def test_values_that_each_carry_a_unit_say_where_the_unit_goes():
    for values in (["0.1 V", "200 mV"], [0.1, 0.2], {"values": [0.1, 0.2]}):
        code, where, words = _said({**strip(), "study": {"type": "sweep", "parameter": RIGHT, "values": values}})
        assert (code, where) == ("E-UNIT-MISSING", "study.values")
        assert "one unit, written once beside the numbers and not in each value" in words and '"values": [1, 2]}' in words


def test_a_sweep_reads_no_tracking():
    tree = swept(heated_slab(), "physics.modes1.vacuum_wavelength", "um", [1.5, 1.55, 1.6], tracking={})
    assert errors(tree) == [("E-CONTRACT", "study.tracking")]


def test_outdir_is_a_sweep_s_only(tmp_path):
    with pytest.raises(ValueError, match="sweep only"):
        solved(strip(), tmp_path / "o")


def test_a_warning_of_a_point_names_the_point_once(tmp_path, capsys):
    """A strip too coarse for the heat of its current: W-SOURCE-RESOLUTION at every point."""
    tree = voltage(strip(0.3))
    path = _write(tree, tmp_path / "d.json")
    assert main(["run", path, "-o", str(tmp_path / "o"), "--quiet", "--strict"]) == 3
    assert "W-SOURCE-RESOLUTION" in capsys.readouterr().err
    summary = read(tmp_path / "o" / "summary.json")
    told = [d for d in summary["diagnostics"] if d["code"] == "W-SOURCE-RESOLUTION"]
    assert len(told) == 1 and told[0]["path"] == "physics.heat.heat_source_density"
    assert told[0]["message"].startswith("point 0 (0.05 V): ")
    assert [d["code"] for d in summary["diagnostics"] if d["severity"] == "warning"] == ["W-SOURCE-RESOLUTION"]


def test_the_events_of_a_sweep_name_the_point():
    events = []
    multiphysics.run(Document.from_dict(voltage(strip(), values=(0.1, 0.2))), verbose=False, on_event=events.append)
    assert [(e["event"], e["point"], e["points"]) for e in events if e["event"].startswith("point")] == [
        ("point_started", 0, 2), ("point_finished", 0, 2), ("point_started", 1, 2), ("point_finished", 1, 2)]
    assert [e["physics"] for e in events if e["event"] == "physics_started"] == ["dc", "heat", "structure"] * 2
