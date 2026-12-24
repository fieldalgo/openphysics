# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""State-space models as FMI 2.0 units (galerkin.state_space_export.export_fmu, version="2.0"): the gates E2 to E4 and E9 to E17, registered on
2026-12-24 before the code.

The compiled tests run with ``cc`` on Linux and macOS against the declarations below; Windows has no ``cc``. The standard's own headers and schemas and
FMPy were used in a study (docs/packages/galerkin/state_space_export.md).
"""
import ctypes
import re
import subprocess
import sys
import zipfile
from xml.etree import ElementTree

import numpy as np
import pytest
import test_state_space_export as first
from test_state_space_export import history, models  # noqa: F401  (a fixture)

from galerkin import _fmu2_source, _fmu_source
from galerkin.state_space_export import export_fmu

KINDS = ["heat", "free", "clamped"]


def unit(model, path, **options):
    """(description, C text, notes) of an exported FMI 2.0 unit."""
    start = {name: 300.0 for name, u in zip(model.input_names, model.input_units) if u == "K"}
    export_fmu(model, path, **{"model_name": "part 1", "input_start": start, "version": "2.0", **options})
    with zipfile.ZipFile(path) as archive:
        assert archive.namelist() == ["modelDescription.xml", "documentation/index.html", "sources/part_1.c"]
        description, notes, source = (archive.read(name).decode() for name in archive.namelist())
    return ElementTree.fromstring(description), source, notes


@pytest.mark.parametrize("kind", KINDS)
def test_e2_the_numbers_and_their_use_are_those_of_the_other_version(models, tmp_path, kind):  # noqa: F811
    """The tables of FMI 3.0, whose every number is compared with the model elsewhere, and the same functions that use them."""
    source, other = unit(models[kind], tmp_path / "2.fmu")[1], first.unit(models[kind], tmp_path / "3.fmu")[3]

    def tables(text):
        return re.findall(r"static const double .*?\};\n", text, flags=re.S)
    assert tables(source) == tables(other) and len(tables(source)) == (6 if kind == "heat" else 7)
    step = _fmu_source.HEAT_STEP if kind == "heat" else _fmu_source.STRUCTURE_STEP
    for part in (step.strip(), _fmu_source.RESTART, _fmu_source.OUTPUT):
        assert part in source and part in other


@pytest.mark.parametrize("kind", KINDS)
def test_e9_the_description(models, tmp_path, kind):  # noqa: F811
    model = models[kind]
    description, source, notes = unit(model, tmp_path / "part.fmu")
    assert description.get("fmiVersion") == "2.0" and f'#define TOKEN "{description.get("guid")}"' in source and "@" not in source + notes
    assert "#ifndef FMI2_OVERRIDE_FUNCTION_PREFIX\n#define FMI2_FUNCTION_PREFIX part_1_\n#endif\n#include \"fmi2Functions.h\"\n" in source
    # Exactly these flags; every other one has the default of the standard, "false" or 0.
    simulation = description.find("CoSimulation")
    assert simulation.attrib == {"modelIdentifier": "part_1", "canHandleVariableCommunicationStepSize": "true", "canNotUseMemoryManagementFunctions": "true"}
    assert [f.get("name") for f in simulation.findall("SourceFiles/File")] == ["part_1.c"]
    variables = list(description.find("ModelVariables"))
    names = ["time", *model.input_names, *model.output_names]
    causes = ["independent"] + ["input"] * len(model.input_names) + ["output"] * len(model.output_names)
    assert [v.get("name") for v in variables] == names and [v.get("causality") for v in variables] == causes
    assert [v.get("valueReference") for v in variables] == [str(i) for i in range(len(names))]
    assert [v.find("Real").get("start") is not None for v in variables] == [c == "input" for c in causes]
    assert [v.find("Real").get("unit") for v in variables] == [None, *model.input_units, *model.output_units]
    for element in ("Outputs", "InitialUnknowns"):
        unknowns = description.findall(f"ModelStructure/{element}/Unknown")
        # Positions count from 1.
        assert [variables[int(u.get("index")) - 1].get("name") for u in unknowns] == list(model.output_names)
        assert all(u.get("dependencies") == "" for u in unknowns)
    other = first.unit(model, tmp_path / "3.fmu")[0]
    assert ElementTree.tostring(description.find("UnitDefinitions")) == ElementTree.tostring(other.find("UnitDefinitions"))
    if kind == "heat":      # E16
        assert variables[2].find("Real").get("start") == "300.0"
        with pytest.raises(ValueError, match="they would start at 0 K"):
            unit(model, tmp_path / "cold.fmu", input_start=None)


def test_the_texts_for_the_logger_are_plain():
    """They are formats of printf, in which "#" is special as well."""
    texts = re.findall(r'"([^"\n]* [^"\n]*)"', _fmu2_source.SOURCE[len(_fmu_source.COMMENT):])
    assert len(texts) > 8 and not any("%" in text or "#" in text for text in texts)


def test_the_build_notes_name_the_model_as_text(models, tmp_path):  # noqa: F811
    path = tmp_path / "part.fmu"
    export_fmu(models["free"], path, model_name="a<b> & @ID@", version="2.0")
    with zipfile.ZipFile(path) as archive:
        notes = archive.read("documentation/index.html").decode()
        assert "sources/a_b_____ID_.c" in archive.namelist()
    assert "<h1>a&lt;b&gt; &amp; @ID@</h1>" in notes and "sources/a_b_____ID_.c -lm" in notes


#: the types of FMI 2.0 that the generated code uses, written for this test; a tool brings the headers of the standard
DECLARATIONS = """
#include <stddef.h>
#define fmi2TypesPlatform "default"
#define fmi2Version "2.0"
#define fmi2True 1
#define fmi2False 0
#ifdef FMI2_FUNCTION_PREFIX
#error "a shared library has no prefix"
#endif
typedef void *fmi2Component, *fmi2ComponentEnvironment, *fmi2FMUstate;
typedef unsigned int fmi2ValueReference;
typedef double fmi2Real; typedef int fmi2Integer; typedef int fmi2Boolean; typedef const char *fmi2String; typedef char fmi2Byte;
typedef enum { fmi2OK, fmi2Warning, fmi2Discard, fmi2Error, fmi2Fatal, fmi2Pending } fmi2Status;
typedef enum { fmi2ModelExchange, fmi2CoSimulation } fmi2Type;
typedef enum { fmi2DoStepStatus, fmi2PendingStatus, fmi2LastSuccessfulTime, fmi2Terminated } fmi2StatusKind;
typedef void (*fmi2CallbackLogger)(fmi2ComponentEnvironment, fmi2String, fmi2Status, fmi2String, fmi2String, ...);
typedef struct {
    fmi2CallbackLogger logger;
    void *(*allocateMemory)(size_t, size_t);
    void (*freeMemory)(void *);
    void (*stepFinished)(fmi2ComponentEnvironment, fmi2Status);
    fmi2ComponentEnvironment componentEnvironment;
} fmi2CallbackFunctions;
typedef struct { fmi2Boolean flags[5]; fmi2Real nextEventTime; } fmi2EventInfo;
"""
OK, DISCARD, ERROR = 0, 2, 3
LOGGER = ctypes.CFUNCTYPE(None, ctypes.c_void_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_char_p)


class Callbacks(ctypes.Structure):
    _fields_ = [("logger", LOGGER), ("allocate", ctypes.c_void_p), ("free", ctypes.c_void_p), ("finished", ctypes.c_void_p), ("environment", ctypes.c_void_p)]


def compiled(model, folder):
    """(the library, its guid) of an exported unit."""
    folder.mkdir()
    description, source, _ = unit(model, folder / "part.fmu")
    (folder / "fmi2Functions.h").write_text(DECLARATIONS)
    (folder / "part.c").write_text(source)
    subprocess.run(["cc", "-std=c99", "-O2", "-Wall", "-Wextra", "-Werror", "-DFMI2_OVERRIDE_FUNCTION_PREFIX", "-shared", "-fPIC", "-o", folder / "part.so",
                    folder / "part.c", "-lm"], check=True)
    library = ctypes.CDLL(str(folder / "part.so"))
    library.fmi2Instantiate.restype = ctypes.c_void_p
    return library, description.get("guid").encode()


class Instance:
    """One instance, driven through the functions of FMI 2.0 with the interface of the ``Unit`` of the other version."""

    def __init__(self, library, guid, model, name=b"a", logs=True):
        self.c, self.logged = library, []
        self.callback = LOGGER(lambda environment, name, status, category, text: self.logged.append((name.decode(), text.decode())))
        self.me = ctypes.c_void_p(self.start(guid, name=name, logs=logs))
        assert self.me.value
        self.inputs = np.arange(1, 1 + len(model.input_names), dtype=np.uint32)
        self.outputs = len(self.inputs) + np.arange(1, 1 + len(model.output_names), dtype=np.uint32)

    def start(self, guid, kind=1, name=b"a", logs=True):
        """Instantiate with strings and callbacks that are overwritten as soon as the call has returned."""
        callbacks = Callbacks(self.callback if logs else LOGGER())
        texts = [ctypes.create_string_buffer(text) for text in (name, guid)]
        found = self.c.fmi2Instantiate(texts[0], kind, texts[1], b"", ctypes.byref(callbacks), 0, 0)
        for text in texts:
            text.raw = b"?" * len(text)
        ctypes.memset(ctypes.byref(callbacks), 0x55, ctypes.sizeof(callbacks))
        return found

    def move(self, call, references, values):
        references = np.asarray(references, dtype=np.uint32)
        return call(self.me, references.ctypes.data_as(ctypes.c_void_p), ctypes.c_size_t(len(references)), values.ctypes.data_as(ctypes.c_void_p))

    def get(self, references):
        values = np.empty(len(references))
        assert self.move(self.c.fmi2GetReal, references, values) == OK
        return values

    def set(self, values):
        return self.move(self.c.fmi2SetReal, self.inputs, np.array(values, dtype=float))

    def set_up(self, stop, defined=True, start=0.0):
        assert self.c.fmi2SetupExperiment(self.me, 0, ctypes.c_double(0), ctypes.c_double(start), int(defined), ctypes.c_double(stop)) == OK
        assert self.c.fmi2EnterInitializationMode(self.me) == OK and self.c.fmi2ExitInitializationMode(self.me) == OK

    def step(self, time, size):
        return self.c.fmi2DoStep(self.me, ctypes.c_double(time), ctypes.c_double(size), 1)

    def run(self, time, table):
        rows = [self.get(self.outputs)]
        for i, size in enumerate(np.diff(time)):
            assert self.set(table[i]) == OK and self.step(time[i], size) == OK
            rows.append(self.get(self.outputs))
        return np.array(rows)


# The C text itself is the same on every platform.
if sys.platform != "win32":
    @pytest.mark.parametrize("kind", KINDS)
    def test_e3_e4_e12_the_simulated_history(models, tmp_path, kind):  # noqa: F811
        model = models[kind]
        library, guid = compiled(model, tmp_path / "unit")
        time, table, expected = history(model)
        one = Instance(library, guid, model)
        one.set_up(time[-1])
        got = one.run(time, table)
        # A constant output is judged against its size.
        scale = np.where(np.ptp(expected, axis=0) > 0, np.ptp(expected, axis=0), np.abs(expected).max(axis=0))
        error = np.abs(got - expected).max(axis=0)
        print(kind, "error", (error / scale).max())
        assert np.all(error <= 1e-12 * scale)
        np.testing.assert_array_equal(got, first.Unit(model, tmp_path / "other").run(time, table))
        # Two instances in turn, one of them used before and reset; both have their inputs before either steps.
        assert one.c.fmi2Reset(one.me) == OK
        two = Instance(library, guid, model, b"b")
        alone = Instance(library, guid, model).run(time, table[::-1])
        rows = [(one.get(one.outputs), two.get(two.outputs))]
        for i, size in enumerate(np.diff(time)):
            assert one.set(table[i]) == two.set(table[::-1][i]) == OK
            assert one.step(time[i], size) == two.step(time[i], size) == OK
            rows.append((one.get(one.outputs), two.get(two.outputs)))
        np.testing.assert_array_equal(np.array(rows)[:, 0], got)
        np.testing.assert_array_equal(np.array(rows)[:, 1], alone)

    def test_e10_e11_e16_e17_use_and_misuse(models, tmp_path):  # noqa: F811
        model = models["heat"]
        library, guid = compiled(model, tmp_path / "unit")
        one = Instance(library, guid, model, b"100 % of #1")
        assert ctypes.string_at(ctypes.CFUNCTYPE(ctypes.c_char_p)(("fmi2GetVersion", library))()) == b"2.0"
        assert one.start(b"{other}") is None and one.start(guid, kind=0) is None
        assert one.logged == [("a", "wrong fmuGUID, or Model Exchange was asked for")] * 2
        assert library.fmi2Instantiate(b"a", 1, guid, b"", None, 0, 0) is None
        library.fmi2FreeInstance(None)

        def start_values():
            return one.get(one.inputs).tolist() == [0.0, 300.0] and one.get(one.outputs) == pytest.approx([310.0, 310.0])
        assert start_values()
        one.set_up(50.0)
        assert one.set([10.0, 290.0]) == OK and one.step(0.0, 5.0) == OK
        before = one.get(np.arange(5))
        real = library.fmi2SetReal, library.fmi2GetReal
        for call, text in ((lambda: one.move(real[0], one.outputs, np.zeros(2)), "only inputs can be set"), (lambda: one.move(real[1], [99], np.zeros(1)), "unknown value reference"),
                           (lambda: one.step(5.0, 0.0), "must be positive"), (lambda: one.step(5.0, np.nan), "must be positive"),
                           (lambda: one.step(5.0, 45.1), "after the stop time"),
                           (lambda: one.step(0.0, 5.0), "must start at the time"), (lambda: one.step(1000.0, 5.0), "must start at the time"),
                           (lambda: one.set([np.nan, 300.0]), "not a finite number"), (lambda: one.set([20.0, np.inf]), "not a finite number"),
                           (lambda: one.move(real[0], [1, 3], np.array([77.0, 0.0])), "only inputs can be set")):
            assert call() == ERROR and one.logged[-1][0] == "100 % of #1" and text in one.logged[-1][1]
            np.testing.assert_array_equal(one.get(np.arange(5)), before)
        # What the model does not have, one of each group and all of Model Exchange.
        none, count = ctypes.c_void_p(), len(one.logged)
        for name in ("GetFMUstate", "SetFMUstate", "FreeFMUstate", "SerializedFMUstateSize", "SerializeFMUstate", "DeSerializeFMUstate", "GetDirectionalDerivative",
                     "SetRealInputDerivatives", "GetRealOutputDerivatives", "CancelStep", "EnterEventMode", "NewDiscreteStates", "EnterContinuousTimeMode",
                     "CompletedIntegratorStep", "SetContinuousStates", "GetDerivatives", "GetEventIndicators", "GetContinuousStates", "GetNominalsOfContinuousStates"):
            assert getattr(library, f"fmi2{name}")(one.me, *[none] * 7) == ERROR and one.logged[-1][1] == f"fmi2{name} is not supported by this model"
        assert library.fmi2SetTime(one.me, ctypes.c_double(1.0)) == ERROR and len(one.logged) == count + 20
        for side in ("Get", "Set"):
            for kind in ("Integer", "Boolean", "String"):
                call = getattr(library, f"fmi2{side}{kind}")
                assert call(one.me, none, ctypes.c_size_t(0), none) == OK and call(one.me, none, ctypes.c_size_t(1), none) == ERROR
        value, flag = ctypes.c_double(), ctypes.c_int(7)
        assert library.fmi2GetRealStatus(one.me, 2, ctypes.byref(value)) == OK and value.value == 5.0
        assert library.fmi2GetBooleanStatus(one.me, 3, ctypes.byref(flag)) == OK and flag.value == 0
        for name in ("", "Real", "Integer", "Boolean", "String"):
            assert getattr(library, f"fmi2Get{name}Status")(one.me, 0, none) == DISCARD
        # None of this has stopped the unit.
        assert one.step(5.0, 45.0) == OK and one.get([0])[0] == 50.0
        assert library.fmi2Reset(one.me) == OK and start_values() and one.step(0.0, 1.0) == OK
        assert library.fmi2Terminate(one.me) == OK
        library.fmi2FreeInstance(one.me)
        silent = Instance(library, guid, model, logs=False)
        assert silent.step(0.0, 0.0) == ERROR and not silent.logged

    def test_e13_e15_the_stop_time(models, tmp_path):  # noqa: F811
        library, guid = compiled(models["free"], tmp_path / "unit")
        one, time = Instance(library, guid, models["free"]), 0.0
        one.set_up(100.0)
        for _ in range(1000):
            assert one.step(time, 0.1) == OK
            time += 0.1
        assert time != 100.0 and one.step(time, 0.1) == ERROR
        assert library.fmi2Reset(one.me) == OK
        one.set_up(10.0)
        assert one.step(0.0, 11.0) == ERROR
        assert library.fmi2Reset(one.me) == OK
        one.set_up(10.0, False)
        assert one.step(0.0, 1000.0) == OK

    def test_both_versions_refuse_the_same_calls(models, tmp_path):  # noqa: F811
        """The same calls, right and wrong, on a unit of each version: the same answers, words and values after every one."""
        model = models["free"]
        library, guid = compiled(model, tmp_path / "2")
        two, three = Instance(library, guid, model), first.Unit(model, tmp_path / "3")
        three.c.fmi3EnterInitializationMode(three.me, False, ctypes.c_double(0), ctypes.c_double(0), ctypes.c_bool(True), ctypes.c_double(2e6))
        two.set_up(2e6)
        everything = np.arange(25, dtype=np.uint32)

        def both(two_call, three_call):
            logs = len(two.logged), len(three.logged)
            answers = two_call(), three_call()
            said = [text[1].partition(": ")[2] for text in two.logged[logs[0]:]], [text.partition(": ")[2] for text in three.logged[logs[1]:]]
            assert answers[0] == answers[1] and said[0] == said[1] and len(said[0]) == (answers[0] != OK)
            np.testing.assert_array_equal(two.get(everything), three.get(everything))
            words.extend(said[0])
            return answers[0]
        words = []

        def put(references, values):
            references, values = np.array(references, dtype=np.uint32), np.array(values, dtype=float)
            return both(lambda: two.move(two.c.fmi2SetReal, references, values), lambda: three.move(three.c.fmi3SetFloat64, references, values))

        def step(time, size):
            return both(lambda: two.step(time, size), lambda: three.step(time, size)[0])
        calls = [(put, [1, 2], [10.0, 290.0], OK), (step, 0.0, 5.0, OK), (step, 0.0, 5.0, ERROR), (step, 1000.0, 5.0, ERROR), (step, np.nan, 5.0, ERROR),
                 (step, 5.0, 0.0, ERROR), (step, 5.0, -1.0, ERROR), (step, 5.0, np.nan, ERROR), (step, 5.0, np.inf, ERROR), (step, 5.0, 2e6, ERROR),
                 (put, [1, 2], [np.nan, 1.0], ERROR), (put, [1, 2], [1.0, -np.inf], ERROR), (put, [1, 13], [77.0, 1.0], ERROR), (put, [1, 0], [77.0, 1.0], ERROR),
                 (put, [1, 99], [77.0, 1.0], ERROR), (step, 5.0 * (1 + 1e-12), 5.0, OK), (put, [1], [1e300], OK), (step, 10.0, 1e6, ERROR), (put, [1], [0.0], OK), (step, 10.0, 1.0, ERROR)]
        for call, a, b, wanted in calls:
            assert call(a, b) == wanted, (call.__name__, a, b)
        # A state that is not finite stops the unit until the reset.
        assert "check the inputs" in words[-2] and "reset the unit" in words[-1]
        assert both(lambda: two.c.fmi2Reset(two.me), lambda: three.c.fmi3Reset(three.me)) == OK and step(0.0, 1.0) == OK
