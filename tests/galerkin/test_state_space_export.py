# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""State-space models as files (galerkin.state_space_export): the registered gates D12 and D13 and the refusals.

D13 compiles the generated C with ``cc`` on Linux and macOS, against the declarations below. Windows has no ``cc``: these tests are not defined
there. Every platform reads the numbers back out of the C text.
Gate D14, validation and simulation of the units by FMPy, is a study outside these tests (docs/packages/galerkin/state_space_export.md).
"""
import ctypes
import json
import re
import subprocess
import sys
import warnings
import zipfile
from dataclasses import fields, replace
from types import MappingProxyType
from xml.etree import ElementTree

import mpmath
import numpy as np
import pytest
from scipy import io

from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.state_space3d import AmbientTemperatureInput, HeatFluxInput, MeanTemperatureOutput, StateSpaceRangeWarning, reduce_heat_3d
from galerkin import state_space_export
from galerkin.mesh3d import box_mesh
from galerkin.state_space_export import export_fmu, load_state_space, save_state_space
from galerkin.structural_state_space3d import (PointDisplacementOutput, RigidInterface, StructuralStateSpaceModel, TractionInput,
                                               join_state_space, reduce_structure_3d)


@pytest.fixture(scope="module")
def models():
    """A heat model, a free bar with rigid modes and a clamped one without interfaces."""
    slab = box_mesh(0.1, 0.02, 0.02, 10, 2, 2)
    bar = box_mesh(0.3, 0.03, 0.02, 6, 1, 1)
    bar = QuadraticMesh3D(bar)
    metal = dict(youngs_modulus=70e9, poisson_ratio=0.33, mass_density=2700.0, mode_count=4)
    return {
        "heat": reduce_heat_3d(slab, thermal_conductivity=2.0, volumetric_heat_capacity=1e6, time_range=(20.0, 1e5), initial_temperature=310.0,
                               inputs={"flux <1> & \"µ\"": HeatFluxInput("x1"), "air": AmbientTemperatureInput("x0", heat_transfer_coefficient=40.0)},
                               outputs={"hot": MeanTemperatureOutput(faces="x1"), "cold": MeanTemperatureOutput(faces="x0")}),
        "free": reduce_structure_3d(bar, rigid_interfaces={"a": RigidInterface("x0"), "b": RigidInterface("x1")}, modal_damping_ratio=0.02, **metal),
        "clamped": reduce_structure_3d(bar, rigid_interfaces={}, inputs={"push": TractionInput("z1", direction=(0, 0, 1))},
                                       outputs={"tip": PointDisplacementOutput(position=(0.3, 0, 0), direction=(0, 0, 1))},
                                       prescribed_displacement={(int(n), c): 0.0 for n in bar.boundary["x0"] for c in range(3)},
                                       mass_proportional_damping_coefficient=50.0, **metal)}


def history(model, steps=200, seed=3):
    """(time, inputs, outputs) with uneven steps from far below to far above the time constants."""
    rng = np.random.default_rng(seed)
    low, high = (0, 4) if hasattr(model, "decay_rate") else (-7, -1)
    time = np.concatenate([[0.0], np.cumsum(10 ** rng.uniform(low, high, steps))])
    table = rng.standard_normal((steps + 1, len(model.input_names)))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", StateSpaceRangeWarning)
        return time, table, model.simulate(time=time, inputs=dict(zip(model.input_names, table.T)), hold=True).output


# ---- D12 ------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("suffix", [".npz", ".mat"])
@pytest.mark.parametrize("kind", ["heat", "free", "clamped"])
def test_d12_a_file_gives_the_model_back_bit_for_bit(models, tmp_path, kind, suffix):
    model, path = models[kind], tmp_path / f"model{suffix}"
    save_state_space(model, path)
    again = load_state_space(path)
    assert type(again) is type(model)
    (tmp_path / "plain").touch()
    assert path.stat().st_mode == (tmp_path / "plain").stat().st_mode
    for item in fields(model):
        old, new = getattr(model, item.name), getattr(again, item.name)
        if item.name in ("_shapes", "_offset", "mode_shapes"):
            assert new is None
        elif item.name == "interface_position":
            assert list(old) == list(new) and all(np.array_equal(old[k], new[k]) for k in old)
        elif isinstance(old, np.ndarray):
            assert old.shape == new.shape and old.tobytes() == new.tobytes(), item.name
        else:
            assert old == new, item.name
    np.testing.assert_array_equal(history(model)[2], history(again)[2])
    if kind == "free":
        # A part read back can be joined.
        assert join_state_space({"p": again, "q": model}, connections=[("p.b", "q.b")], modal_damping_ratio=0.02).rigid_mode_count == 6
    with pytest.raises(ValueError, match="without its mesh shapes"):
        again.rebuild(np.zeros(again.order))


def changed(path, target, *, seal=True, **change):
    """A copy of an archive with other entries; None removes one, and ``metadata`` updates the JSON text. ``seal`` renews the checksum."""
    with np.load(path) as archive:
        entries = {name: archive[name] for name in archive.files}
    for name, value in change.items():
        if name == "metadata" and isinstance(value, dict):
            entries[name] = json.dumps({**json.loads(str(entries[name])), **value})
        elif value is None:
            del entries[name]
        else:
            entries[name] = value
    text = str(entries.get("metadata", ""))
    if seal and text.startswith("{") and len(text) > 1 and all(np.asarray(v).dtype.kind == "f" for k, v in entries.items() if k != "metadata"):
        metadata = json.loads(text)
        arrays = {name: np.asarray(value) for name, value in entries.items() if name != "metadata"}
        entries["metadata"] = json.dumps({**metadata, "sha256": state_space_export._fingerprint(metadata, arrays)})
    np.savez(target, **entries)
    return target


class Payload:
    def __reduce__(self):
        return (print, ("a file ran code",))


def test_d12_files_that_are_refused(models, tmp_path, capsys):
    good = tmp_path / "good.npz"
    save_state_space(models["heat"], good)
    rate = models["heat"].decay_rate
    for change, text in ((dict(metadata={"version": 2}), "version 2 of the format and this galerkin reads version 1"),
                         (dict(metadata={"format": "other"}), "its format is not"), (dict(metadata={"kind": "sound"}), "'sound' is unknown"),
                         (dict(metadata=np.array("{")), "not JSON"), (dict(metadata=None), "'metadata' is missing"),
                         (dict(metadata={"input_names": ["one", 2]}), "list of texts"), (dict(metadata={"input_units": ["K"]}), "differ in number"),
                         (dict(decay_rate=None), r"missing entries \['decay_rate'\]"), (dict(more=np.zeros(1)), r"unknown entries \['more'\]"),
                         (dict(decay_rate=rate[:-1]), "has the shape"), (dict(decay_rate=-rate), "not positive"),
                         (dict(decay_rate=rate * np.nan), "not finite"), (dict(decay_rate=rate.astype(complex)), "real numbers"),
                         (dict(decay_rate=np.array([Payload()], dtype=object)), "cannot be read")):
        with pytest.raises(ValueError, match=text):
            load_state_space(changed(good, tmp_path / "bad.npz", **change))
    save_state_space(models["free"], good)
    free = models["free"]
    twice = [free.input_names[0], *free.input_names[:-1]]
    for change, text in ((dict(rigid_mode_count=np.array(2.5)), "rigid_mode_count is no count"),
                         (dict(rigid_mode_count=np.array(9.0)), "does not match the frequencies that are 0"),
                         (dict(rigid_mode_count=np.array(3.0)), "does not match the frequencies that are 0"),
                         (dict(frequency_limit=np.array(0.0)), "must be positive"), (dict(metadata={"input_names": twice}), "holds a name twice"),
                         (dict(metadata={"output_units": ["furlong"] * 12}), r"unknown units \['furlong'\]"),
                         (dict(metadata={"interface_names": ["a", "c"]}), "'c' has no six inputs"),
                         (dict(metadata={"input_names": list(free.input_names[::-1])}), "'a' has no six inputs"),
                         (dict(metadata=np.array("[" * 100000)), "not JSON")):
        with pytest.raises(ValueError, match=text):
            load_state_space(changed(good, tmp_path / "bad.npz", **change))
    # Without a new checksum any change shows.
    gain = free.input_matrix.copy()
    gain[0, 0] = np.nextafter(gain[0, 0], 1.0)
    for change in (dict(input_matrix=gain), dict(metadata={"input_names": list(free.input_names[::-1])})):
        with pytest.raises(ValueError, match="do not match their checksum"):
            load_state_space(changed(good, tmp_path / "bad.npz", seal=False, **change))
    save_state_space(models["heat"], good)
    with pytest.raises(ValueError, match="a shortest and a longer positive time"):
        load_state_space(changed(good, tmp_path / "bad.npz", time_range=np.array([1e5, 20.0])))
    cells = io.loadmat(_saved(models["heat"], tmp_path / "good.mat"))
    cells = {name: value for name, value in cells.items() if not name.startswith("__")}
    cells["decay_rate"] = np.array([["a", 1.0]], dtype=object)
    io.savemat(tmp_path / "bad.mat", cells)
    with pytest.raises(ValueError, match="'decay_rate' must hold real numbers"):
        load_state_space(tmp_path / "bad.mat")
    (tmp_path / "noise.npz").write_bytes(b"not an archive")
    with pytest.raises(ValueError, match="cannot be read"):
        load_state_space(tmp_path / "noise.npz")
    with pytest.raises(FileNotFoundError):
        load_state_space(tmp_path / "none.npz")
    for call in (lambda: save_state_space(models["heat"], "model.txt"), lambda: load_state_space("model.pkl")):
        with pytest.raises(ValueError, match=r"must end in .npz"):
            call()
    with pytest.raises(TypeError, match="must be a StateSpaceModel"):
        save_state_space({"a": 1}, good)
    assert "a file ran code" not in capsys.readouterr().out


def _saved(model, path):
    save_state_space(model, path)
    return path


# ---- D13 ------------------------------------------------------------------------------------------------------------

def unit(model, path, **options):
    """(description, build description, name of the source, source) of an exported unit."""
    start = {name: 300.0 for name, u in zip(model.input_names, model.input_units) if u == "K"}
    export_fmu(model, path, **{"model_name": "part 1", "input_start": start, **options})
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        assert len(names) == 3 and names[:2] == ["modelDescription.xml", "sources/buildDescription.xml"]
        return (*(ElementTree.fromstring(archive.read(name)) for name in names[:2]), names[2], archive.read(names[2]).decode())


@pytest.mark.parametrize("kind", ["heat", "free", "clamped"])
def test_d13_every_number_of_the_c_text_is_that_of_the_model(models, tmp_path, kind):
    model = models[kind]
    source = unit(model, tmp_path / "part.fmu")[3]
    tables = {}
    for name, size, body in re.findall(r"static const double (\w+)((?:\[\d+\])+) = (\{.*?\});\n", source, flags=re.S):
        shape = [int(n) for n in re.findall(r"\d+", size)]
        tables[name] = np.array([float(x) for x in re.findall(r"[-+\d.e]+", body)]).reshape(shape)
    expected = {"input_matrix": model.input_matrix, "output_matrix": model.output_matrix}
    if kind == "heat":
        expected |= {"decay_rate": model.decay_rate, "output_offset": model.output_offset, "initial_state": model.initial_state,
                     "input_start": np.array([0.0, 300.0])}
    else:
        expected |= {"stiffness": (2 * np.pi * model.natural_frequency) ** 2, "damping_rate": model.damping_rate,
                     "output_offset": np.zeros(len(model.output_names)), "initial_state": np.zeros(model.order),
                     "input_start": np.zeros(len(model.input_names))}
    assert set(tables) == set(expected)
    for name, value in expected.items():
        assert tables[name].shape == value.shape and np.array_equal(tables[name], value), name


def test_the_description_names_everything_and_belongs_to_the_code(models, tmp_path):
    model = models["heat"]
    description, build, name, source = unit(model, tmp_path / "part.fmu")
    assert description.get("fmiVersion") == "3.0" and description.find("CoSimulation").get("modelIdentifier") == "part_1"
    assert name == "sources/part_1.c" and build.find(".//SourceFile").get("name") == "part_1.c"
    assert f'#define TOKEN "{description.get("instantiationToken")}"' in source and "@" not in source
    variables = description.find("ModelVariables")
    assert [v.get("name") for v in variables] == ["time", *model.input_names, *model.output_names]
    assert [int(v.get("valueReference")) for v in variables] == list(range(len(variables)))
    assert {u.get("name") for u in description.find("UnitDefinitions")} == {"W/m^2", "K"}
    assert (tmp_path / "part.fmu").read_bytes() == (unit(model, tmp_path / "again.fmu"), (tmp_path / "again.fmu").read_bytes())[1]
    other = unit(model, tmp_path / "other.fmu", input_start={"air": 301.0})[0]
    assert other.get("instantiationToken") != description.get("instantiationToken")


@pytest.mark.parametrize("suffix", [".npz", ".mat"])
@pytest.mark.parametrize("kind", ["heat", "free"])
def test_notes_travel_into_every_file_and_stay_text(models, tmp_path, kind, suffix):
    notes = ("W-ONE: 40 % too stiff & <unchecked>, 확인함", "ends */ int bad; /* @DATA@ @ID@ here")
    model = replace(models[kind], notes=notes)
    found = load_state_space(_saved(model, tmp_path / f"part{suffix}"))
    assert found.notes == notes and np.array_equal(found.input_matrix, model.input_matrix)
    description, _build, _name, source = unit(found, tmp_path / "part.fmu")
    assert all(note in description.get("description") for note in notes)
    comment = source[:source.index("*/")]
    assert notes[0] in comment and "ends * / int bad; / * @DATA@ @ID@ here" in comment and "int bad" not in source[len(comment):]
    # Without notes the files are as before: no entry in the metadata.
    plain = _saved(models[kind], tmp_path / "plain.npz")
    assert "notes" not in json.loads(str(np.load(plain)["metadata"])) and load_state_space(plain).notes == ()
    for bad in ("one text", ("two\nlines",), ("",), (1,)):
        with pytest.raises(ValueError, match="notes of a model"):
            save_state_space(replace(model, notes=bad), tmp_path / "bad.npz")


def test_a_joined_model_keeps_the_notes_of_its_bodies(models):
    bar = replace(models["free"], notes=("W-ONE: stiff",))
    joined = join_state_space({"left": bar, "right": models["free"]}, connections=[("left.b", "right.b")], modal_damping_ratio=0.02)
    assert joined.notes == ("left: W-ONE: stiff",)


def test_units_that_are_refused(models, tmp_path):
    heat, good = models["heat"], dict(model_name="part", input_start={"air": 300.0})
    for model, path, change, text in ((heat, "a.fmu", dict(version="2.0"), "'2.0' of FMI is not supported"), (heat, "a.zip", {}, "must end in .fmu"),
                                      (heat, "a.fmu", dict(model_name=" "), "printable text"), (heat, "a.fmu", dict(model_name="x" * 70000), "at most 100 characters, got 70000"), (heat, "a.fmu", dict(input_start=None), r"\['air'\]: they would start at 0 K"),
                                      (heat, "a.fmu", dict(input_start={"wind": 1.0}), r"names \['wind'\]"),
                                      (heat, "a.fmu", dict(input_start={"air": "300"}), "input_start"),
                                      (replace(heat, output_names=("air", "cold")), "a.fmu", {}, r"used twice: \['air'\]"),
                                      (replace(heat, output_names=("time", "cold")), "a.fmu", {}, r"used twice: \['time'\]")):
        with pytest.raises(ValueError, match=text):
            export_fmu(model, tmp_path / path, **{**good, **change})
    assert not list(tmp_path.iterdir())


#: the types of FMI 3.0 that the generated code uses, enough to compile it here; a tool brings the headers of the standard
DECLARATIONS = """
#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#define fmi3Version "3.0"
#define fmi3True true
#define fmi3False false
typedef void *fmi3Instance, *fmi3InstanceEnvironment, *fmi3FMUState;
typedef uint32_t fmi3ValueReference;
typedef float fmi3Float32; typedef double fmi3Float64;
typedef int8_t fmi3Int8; typedef int16_t fmi3Int16; typedef int32_t fmi3Int32; typedef int64_t fmi3Int64;
typedef uint8_t fmi3UInt8, fmi3Byte; typedef uint16_t fmi3UInt16; typedef uint32_t fmi3UInt32; typedef uint64_t fmi3UInt64;
typedef bool fmi3Boolean, fmi3Clock;
typedef const char *fmi3String; typedef const uint8_t *fmi3Binary;
typedef enum { fmi3OK, fmi3Warning, fmi3Discard, fmi3Error, fmi3Fatal } fmi3Status;
typedef enum { fmi3Independent, fmi3Constant } fmi3DependencyKind;
typedef enum { fmi3IntervalNotYetKnown, fmi3IntervalUnchanged, fmi3IntervalChanged } fmi3IntervalQualifier;
typedef void (*fmi3LogMessageCallback)(fmi3InstanceEnvironment, fmi3Status, fmi3String, fmi3String);
typedef void (*fmi3IntermediateUpdateCallback)(void);
typedef void (*fmi3ClockUpdateCallback)(void);
typedef void (*fmi3LockPreemptionCallback)(void);
typedef void (*fmi3UnlockPreemptionCallback)(void);
"""


class Unit:
    """An exported unit, compiled here and driven through the functions of FMI."""

    def __init__(self, model, folder):
        folder.mkdir()
        description, _, _, source = unit(model, folder / "part.fmu")
        (folder / "fmi3Functions.h").write_text(DECLARATIONS)
        (folder / "part.c").write_text(source)
        subprocess.run(["cc", "-std=c99", "-O2", "-Wall", "-Wextra", "-Werror", "-shared", "-fPIC", "-o", folder / "part.so", folder / "part.c", "-lm"],
                       check=True)
        self.c = ctypes.CDLL(str(folder / "part.so"))
        self.c.fmi3InstantiateCoSimulation.restype = ctypes.c_void_p
        self.logged = []
        self.callback = ctypes.CFUNCTYPE(None, ctypes.c_void_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_char_p)(
            lambda environment, status, category, text: self.logged.append(text.decode()))
        self.token = description.get("instantiationToken").encode()
        self.me = ctypes.c_void_p(self.start(self.token))
        self.inputs = np.arange(1, 1 + len(model.input_names), dtype=np.uint32)
        self.outputs = len(self.inputs) + np.arange(1, 1 + len(model.output_names), dtype=np.uint32)

    def start(self, token):
        off = ctypes.c_bool(False)
        return self.c.fmi3InstantiateCoSimulation(b"a", token, None, off, off, off, off, None, ctypes.c_size_t(0), None, self.callback, None)

    def move(self, call, references, values):
        size = ctypes.c_size_t(len(references))
        return call(self.me, references.ctypes.data_as(ctypes.c_void_p), size, values.ctypes.data_as(ctypes.c_void_p), size)

    def get(self, references):
        values = np.empty(len(references))
        assert self.move(self.c.fmi3GetFloat64, references, values) == 0
        return values

    def step(self, time, size):
        flags = [ctypes.byref(ctypes.c_bool()) for _ in range(3)]
        reached = ctypes.c_double()
        status = self.c.fmi3DoStep(self.me, ctypes.c_double(time), ctypes.c_double(size), ctypes.c_bool(False), *flags, ctypes.byref(reached))
        return status, reached.value

    def run(self, time, table):
        rows = [self.get(self.outputs)]
        for i, size in enumerate(np.diff(time)):
            assert self.move(self.c.fmi3SetFloat64, self.inputs, np.ascontiguousarray(table[i], dtype=float)) == 0
            assert self.step(time[i], size)[0] == 0
            rows.append(self.get(self.outputs))
        return np.array(rows)


def exact_step(square, rate, step, forces):
    """Displacement after each step of length ``step`` from rest under constant forces, with 40 digits."""
    with mpmath.workdps(40):
        system = mpmath.matrix(3)
        system[0, 1], system[1, 0], system[1, 1], system[1, 2] = 1, -mpmath.mpf(square), -mpmath.mpf(rate), 1
        power, q, v, out = mpmath.expm(system * mpmath.mpf(step)), mpmath.mpf(0), mpmath.mpf(0), []
        for force in forces:
            q, v = (power[i, 0] * q + power[i, 1] * v + power[i, 2] * mpmath.mpf(force) for i in range(2))
            out.append(float(q))
    return out


# The C text itself is the same on every platform.
if sys.platform != "win32":
    @pytest.mark.parametrize("kind", ["heat", "free", "clamped"])
    def test_d13_the_compiled_c_code_gives_the_simulated_history(models, tmp_path, kind):
        model = models[kind]
        time, table, expected = history(model)
        compiled = Unit(model, tmp_path / "unit")
        got = compiled.run(time, table)
        error = (np.abs(got - expected).max(axis=0) / np.ptp(expected, axis=0)).max()
        print(kind, "error", error)
        assert error <= 1e-12
        compiled.c.fmi3Reset(compiled.me)
        np.testing.assert_array_equal(compiled.run(time, table), got)

    def test_d13_single_modes_of_every_kind_against_40_digits(tmp_path):
        """Rigid with and without damping, light, critical, nearly critical and heavy damping, for short and long steps."""
        cases = [(0.0, 0.0), (0.0, 3.0), (1.0, 0.0), (1.0, 0.04), (1.0, 2.0), (1.0, 2.0 + 1e-9), (1.0, 2.0 - 1e-9), (1.0, 2.2), (1.0, 50.0), (1e-10, 1.0),
                 (1e6, 1.0), (1e-6, 1e-9)]
        frequency, rate = np.sqrt([k for k, _ in cases]) / (2 * np.pi), np.array([c for _, c in cases])
        count = len(cases)
        names = tuple(f"y{i}" for i in range(count))
        model = StructuralStateSpaceModel(frequency, rate, np.ones((count, 1)), np.eye(count), 0, ("f",), ("N",), names, ("m",) * count,
                                          MappingProxyType({}), 1e6, 1.0, np.empty(0), np.zeros((count, 1)))
        worst = 0.0
        compiled = Unit(model, tmp_path / "unit")
        for step in (1e-6, 1e-3, 0.05, 0.14, 0.2, 0.29, 0.31, 1.0, 7.0, 300.0):
            forces = np.array([1.0, 1.0, -0.5])
            compiled.c.fmi3Reset(compiled.me)
            got = compiled.run(step * np.arange(4), forces[:, None])[1:]
            squares = (2 * np.pi * frequency) ** 2
            exact = np.array([exact_step(k, c, step, forces) for k, c in zip(squares, rate)]).T
            error = np.abs(got - exact).max(axis=0) / np.abs(exact).max(axis=0)
            worst = max(worst, error.max())
            assert error.max() <= 1e-12, (step, cases[int(error.argmax())], error.max())
        print("worst", worst)

    def test_the_stop_time_holds_and_ends_with_a_reset(models, tmp_path):
        """The standard: a step past stopTime returns an error. Times that a tool adds up must still reach it."""
        compiled = Unit(models["free"], tmp_path / "unit")

        def set_up(stop, defined):
            assert compiled.c.fmi3EnterInitializationMode(compiled.me, False, ctypes.c_double(0), ctypes.c_double(0), ctypes.c_bool(defined),
                                                          ctypes.c_double(stop)) == 0
            assert compiled.c.fmi3ExitInitializationMode(compiled.me) == 0
        set_up(100.0, True)
        time = 0.0
        for _ in range(1000):
            assert compiled.step(time, 0.1)[0] == 0
            time += 0.1
        assert time != 100.0
        before = compiled.get(compiled.outputs)
        assert compiled.step(time, 0.1) == (3, pytest.approx(100.0)) and "after the stop time" in compiled.logged[-1]
        np.testing.assert_array_equal(compiled.get(compiled.outputs), before)
        assert compiled.step(time, 1e-9)[0] == 3
        compiled.c.fmi3Reset(compiled.me)
        set_up(10.0, False)
        assert compiled.step(0.0, 1000.0) == (0, 1000.0)

    def test_misuse_of_a_unit_is_reported(models, tmp_path):
        compiled = Unit(models["heat"], tmp_path / "unit")
        assert compiled.start(b"{other}") is None and "wrong instantiationToken" in compiled.logged[-1]
        assert compiled.move(compiled.c.fmi3SetFloat64, compiled.outputs, np.zeros(2)) == 3 and "only inputs" in compiled.logged[-1]
        assert compiled.move(compiled.c.fmi3GetFloat64, np.array([99], dtype=np.uint32), np.zeros(1)) == 3 and "unknown value" in compiled.logged[-1]
        assert compiled.step(0.0, 0.0)[0] == 3 and "must be positive" in compiled.logged[-1]
        assert compiled.c.fmi3GetFMUState(compiled.me, None) == 3 and "fmi3GetFMUState is not supported" in compiled.logged[-1]
        assert compiled.step(0.0, 7.0) == (0, 7.0)
        for start in (0.0, 5.0, 7.1, np.nan):      # neither back nor ahead
            assert compiled.step(start, 1.0) == (3, 7.0) and "must start at the time that the unit has reached" in compiled.logged[-1]
        assert compiled.step(7.0 * (1 + 1e-12), 1.0)[0] == 0      # rounding of the tool's own clock
        compiled.c.fmi3Reset(compiled.me)
        assert compiled.step(0.0, 1e5)[0] == compiled.step(1e5, 1e-5)[0] == 0 and compiled.step(1e5, 1e-5)[0] == 3      # a repeated tiny step
        compiled.c.fmi3Reset(compiled.me)
        assert compiled.step(0.0, 7.0)[0] == compiled.step(7.0, 1.0)[0] == 0
        compiled.move(compiled.c.fmi3SetFloat64, compiled.inputs, np.array([5.0, 300.0]))
        for wrong in (np.nan, np.inf, -np.inf):
            assert compiled.move(compiled.c.fmi3SetFloat64, compiled.inputs, np.array([wrong, 400.0])) == 3 and "not a finite number" in compiled.logged[-1]
        kept = np.zeros(2)
        assert compiled.move(compiled.c.fmi3GetFloat64, compiled.inputs, kept) == 0 and kept.tolist() == [5.0, 300.0]
        assert compiled.step(8.0, 1.0)[0] == 0
        compiled.c.fmi3FreeInstance(compiled.me)


def test_a_failed_write_leaves_the_old_file(models, tmp_path, monkeypatch):
    path, unit_path = tmp_path / "model.npz", tmp_path / "part.fmu"
    save_state_space(models["free"], path)
    export_fmu(models["free"], unit_path, model_name="part")
    before = path.read_bytes(), unit_path.read_bytes()

    def broken(file, *args, **kwargs):
        file.write(b"half")
        raise OSError("disk full")

    monkeypatch.setattr(np, "savez", broken)
    with pytest.raises(OSError, match="disk full"):
        save_state_space(models["heat"], path)
    monkeypatch.setattr(zipfile.ZipFile, "writestr", lambda self, *args: (_ for _ in ()).throw(OSError("disk full")))
    with pytest.raises(OSError, match="disk full"):
        export_fmu(models["clamped"], unit_path, model_name="other")
    assert (path.read_bytes(), unit_path.read_bytes()) == before and len(list(tmp_path.iterdir())) == 2
