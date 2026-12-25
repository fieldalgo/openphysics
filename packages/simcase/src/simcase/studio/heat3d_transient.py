# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D transient heat run (T1): what ``heat3d_runs`` adds for a ``thermal.transient3d`` document.

- Reading (``read``): Studio's guards in Studio's words, then the engine's reader. The guards are
  checked first: at most 200 study times, increasing; heat capacity of every material 1e3 to 1e8
  J/(m³ K); a uniform initial temperature of 1 to 2000 K. The engine's refusals that Studio words
  differently are mapped by code and path (``_studio_words``); the others keep the engine's words.
- Size (``size_refusal``): study times × mesh nodes is at most ``MAXIMUM_VALUES`` (the values a run
  keeps). With the component's mesh kept the check comes before any process; otherwise after the
  mesh step and before the solve child.
- Solving (``child``, which the moisture kinds use too, with their own ``write`` and ``held_from``):
  ``simcase.solve_transient_thermal3d`` in a spawn child, on the kept mesh read
  back with ``simcase.mesh3d_from_arrays``, so Cancel ends it (galerkin's solve has no step
  callback). The child writes the time, the temperature history (S × N), the stored heat and the
  engine summary under fixed names in a directory the parent made; the parent reads them back
  (``Held``) and removes the directory.
- Answers at a study time: the surface map, the cut and the probe take the index of a study time
  (``time``; ``"all"`` gives the probe's series), never an interpolated time.
"""

from __future__ import annotations

import copy
import json
import re
import sys
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from simcase import Document, DocumentError, GeometryError, mesh3d_from_arrays, quantities, reader, solve_with_warnings
from simcase.resolve import listed_times

from . import run_kinds

PHYSICS = "thermal.transient3d"
#: the engine's caps (simcase.thermal_transient3d.MAXIMUM_TIMES and MAXIMUM_VALUES; a check keeps them equal)
MAXIMUM_TIMES = 200
MAXIMUM_VALUES = 20_000_000
#: Studio's guards (engine: positive heat capacity; any initial temperature)
CAPACITY_RANGE = (1e3, 1e8)
INITIAL_RANGE = (1.0, 2000.0)
#: surface maps a record keeps: the first and last time and up to ten more
MAXIMUM_FRAMES = 12
#: bytes of finished transient runs the server holds; over it the oldest goes (set from PX5)
HELD_BYTES = 512 * 2 ** 20
#: the files the solve child writes: fixed names only
ARRAYS = ("time", "temperature", "stored_heat")
SUMMARY = "summary.json"
MESH = "mesh.npz"

TOO_MANY = "The study has {count} times; the 3D transient run takes at most {limit} times."
NOT_INCREASING = "Study times must increase; {later} comes after {earlier}."
CAPACITY = "Heat capacity of {material} is {value} J/(m³ K); Studio takes {low} to {high}."
INITIAL = "Initial temperature {value} K is outside {low} to {high} K."
NO_CAPACITY = "Heat capacity is missing for {material} (Materials)."
WINDOW = "{sources} {turns} {side} at {time}, which is not a study time; add it to the times."
OVER = ("{times} times × {nodes:,} nodes is over the {limit:,} values a run keeps; use fewer times or a "
        "coarser mesh.")
RECOMPUTE = "Recompute this run to show t = {time}."
GONE = "Recompute this run; the server no longer holds its results."
_WINDOW_PATH = re.compile(r"physics\.[^.]+\.heat_source_window\[([01])\]")
_UNITS = (("s", 1.0), ("ms", 1e-3), ("µs", 1e-6), ("ns", 1e-9))


def _e(value: float) -> str:
    """A power of ten as the guards' words write it: 1e3, 1e8."""
    return re.sub(r"e([+-])0*(\d)", lambda m: "e" + ("-" if m.group(1) == "-" else "") + m.group(2),
                  format(float(value), ".0e"))


def _g(value: float) -> str:
    """``value`` in at most six significant digits, exponents without a plus sign or leading zero."""
    text = format(float(value), ".6g")
    return re.sub(r"e([+-])0*(\d)", lambda m: "e" + ("-" if m.group(1) == "-" else "") + m.group(2), text)


def display_unit(times) -> tuple[str, float]:
    """The study's display unit: the largest of s, ms, µs and ns in which its last time is at least 1."""
    top = max((abs(float(t)) for t in times), default=0.0)
    for name, scale in _UNITS:
        if top >= scale:
            return name, scale
    return _UNITS[-1]


def show_time(t: float, times) -> str:
    """A time in the study's display unit, as "1.5 ms"."""
    name, scale = display_unit(times)
    return f"{_g(float(t) / scale)} {name}"


def _si(value, name, unit=None):
    """The SI float of a document value (a quantity string, a value object, or a number in ``unit``)."""
    if isinstance(value, dict) and "value" in value:
        value, unit = value["value"], value.get("unit", unit)
    if unit is not None and not isinstance(value, str):
        value = f"{value} {unit}"
    with warnings.catch_warnings():         # a guard reads values the guards themselves judge (W-MAGNITUDE)
        warnings.simplefilter("ignore")
        return float(quantities.q(value, name))


def _resolved(doc: dict):
    """What Studio's guards read from the authored document, in SI (simcase's public ``quantities``),
    before the kind's own reader: ``{"study": {"time"}, "materials", "physics"}``; a value that does not
    read is left out (the engine's reader then gives its refusal)."""
    if not isinstance(doc, dict):
        return None
    out = {"study": {}, "materials": {}, "physics": {}}
    times = (doc.get("study") or {}).get("time") if isinstance(doc.get("study"), dict) else None
    try:
        if isinstance(times, dict):
            out["study"]["time"] = [_si(v, "time", times.get("unit")) for v in listed_times(times)]
        elif isinstance(times, list):
            out["study"]["time"] = [_si(v, "time") for v in times]
    except Exception:       # the engine's reader gives the refusal
        pass
    for name, spec in (doc.get("materials") or {}).items():
        if isinstance(spec, dict) and "volumetric_heat_capacity" in spec:
            try:
                out["materials"][name] = {"volumetric_heat_capacity": _si(spec["volumetric_heat_capacity"],
                                                                          "volumetric_heat_capacity")}
            except Exception:
                pass
    for name, p in (doc.get("physics") or {}).items():
        if not isinstance(p, dict):
            continue
        read = {"heat_source_density": p.get("heat_source_density")}
        for key, quantity in (("initial_temperature", "initial_temperature"),):
            try:
                if key in p:
                    read[key] = _si(p[key], quantity)
            except Exception:
                pass
        try:
            if isinstance(p.get("heat_source_window"), list):
                read["heat_source_window"] = [_si(v, "time") for v in p["heat_source_window"]]
        except Exception:
            pass
        out["physics"][name] = read
    return out


def _guards(si) -> tuple[str, str] | None:
    """Studio's own refusal of the resolved document, ``(words, code)``, or None."""
    try:
        times = [float(t) for t in si["study"]["time"]]
    except (KeyError, TypeError, ValueError):
        times = None
    if times is not None:
        if len(times) > MAXIMUM_TIMES:
            return TOO_MANY.format(count=len(times), limit=MAXIMUM_TIMES), "E-CONTRACT"
        for a, b in zip(times, times[1:]):
            if not b > a:
                return NOT_INCREASING.format(later=show_time(b, times), earlier=show_time(a, times)), "E-CONTRACT"
    for name, spec in (si.get("materials") or {}).items():
        value = spec.get("volumetric_heat_capacity") if isinstance(spec, dict) else None
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            if not CAPACITY_RANGE[0] <= float(value) <= CAPACITY_RANGE[1]:
                return CAPACITY.format(material=name, value=_g(value), low=_e(CAPACITY_RANGE[0]),
                                       high=_e(CAPACITY_RANGE[1])), "E-CONTRACT"
    physics = si.get("physics") or {}
    for p in physics.values():
        value = p.get("initial_temperature") if isinstance(p, dict) else None
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            if not INITIAL_RANGE[0] <= float(value) <= INITIAL_RANGE[1]:
                return INITIAL.format(value=_g(value), low=_g(INITIAL_RANGE[0]), high=_g(INITIAL_RANGE[1])), "E-CONTRACT"
    return None


def _studio_words(exc: DocumentError, si) -> str | None:
    """The Studio words of an engine refusal Studio words differently, or None to keep the engine's."""
    code, path = getattr(exc, "code", None), str(getattr(exc, "path", None) or "")
    if code == "E-PROPERTY-MISSING" and path.startswith("materials.") and path.endswith(".volumetric_heat_capacity"):
        return NO_CAPACITY.format(material=path[len("materials."):-len(".volumetric_heat_capacity")])
    found = _WINDOW_PATH.fullmatch(path)
    if found and "is not a study time" in str(exc) and si is not None:
        try:
            (p,) = [p for p in si["physics"].values() if isinstance(p, dict)]
            t = float(p["heat_source_window"][int(found.group(1))])
            times = [float(v) for v in si["study"]["time"]]
        except (KeyError, TypeError, ValueError, IndexError):
            return None
        source = p.get("heat_source_density")
        count = len(source) if isinstance(source, dict) else 1
        sources = "Heat source 1" if count == 1 else f"Heat sources 1 to {count}"
        return WINDOW.format(sources=sources, turns="turns" if count == 1 else "turn",
                             side="on" if found.group(1) == "0" else "off", time=show_time(t, times))
    return None


def read(doc: dict, refused) -> None:
    """Read a ``thermal.transient3d`` document as Run does: Studio's guards, then the engine's reader;
    ``refused(status, words, code=...)`` builds the refusal."""
    si = _resolved(doc)
    if si is not None:
        found = _guards(si)
        if found is not None:
            raise refused(400, found[0], code=found[1])
    try:
        Document.from_dict(copy.deepcopy(doc))
    except DocumentError as exc:
        raise refused(400, _studio_words(exc, si) or str(exc), code=getattr(exc, "code", None)) from exc


def time_count(doc: dict) -> int:
    return len(Document.from_dict(copy.deepcopy(doc)).si["study"]["time"])


def size_refusal(doc: dict, nodes: int) -> str | None:
    """Studio's words when study times × mesh nodes is over the values a run keeps, or None."""
    times = time_count(doc)
    if times * int(nodes) > MAXIMUM_VALUES:
        return OVER.format(times=times, nodes=int(nodes), limit=MAXIMUM_VALUES)
    return None


# ----------------------------------------------------------------------------- the child

def child(doc: dict, component: str, workdir: str, conn) -> None:
    """The solve child: read the kept mesh back, solve, write the history and the summary."""
    out = Path(workdir)
    answers = run_kinds.for_document(doc).answers
    try:
        with np.load(out / MESH, allow_pickle=False) as f:
            arrays = {k: f[k] for k in f.files}
        mesh = mesh3d_from_arrays(arrays, doc, component)
        conn.send(("step", "solving"))
        result = solve_with_warnings(run_kinds.for_document(doc).solver, Document.from_dict(copy.deepcopy(doc)), mesh,
                                       verbose=False)
        conn.send(("step", "writing"))
        (answers or _THIS).write(out, result)
        conn.send(("done", None))
    except (DocumentError, GeometryError) as exc:
        if hasattr(answers, "child_refusal") and isinstance(exc, DocumentError):     # the kind's own words
            conn.send(("error", answers.child_refusal(doc, exc)))
            return
        conn.send(("error", {"message": str(exc), "code": getattr(exc, "code", None),
                             "path": getattr(exc, "path", None)}))
    except ValueError as exc:
        conn.send(("error", {"message": str(exc), "code": None, "value_error": True}))
    except Exception as exc:  # the parent logs it; the page gets the fixed message
        conn.send(("error", {"message": None, "detail": f"{type(exc).__name__}: {exc}"}))
    finally:
        conn.close()


def write(out: Path, result) -> None:
    """The files of a finished solve, under the names ``held_from`` reads."""
    write_arrays(out, {name: getattr(result, name) for name in ARRAYS}, result.summary())


def write_arrays(out: Path, arrays: dict, summary: dict) -> None:
    for name, value in arrays.items():
        np.save(out / f"{name}.npy", np.asarray(value, dtype=np.float64), allow_pickle=False)
    (out / SUMMARY).write_text(reader.dumps(summary, ensure_ascii=True, allow_nan=False), encoding="utf-8")


_THIS = sys.modules[__name__]


@dataclass
class Held:
    """A finished transient run's results on the server: the mesh (metres), the study times, the
    temperature history (S × N), the stored heat and the engine summary."""
    mesh: object = field(repr=False)
    time: np.ndarray = field(repr=False)
    temperature: np.ndarray = field(repr=False)
    stored_heat: np.ndarray = field(repr=False)
    summary: dict = field(repr=False)
    HELD_TIMES = True                           # answers at study times (heat3d_runs)

    @property
    def nbytes(self) -> int:
        return int(self.temperature.nbytes + self.time.nbytes + self.stored_heat.nbytes
                   + np.asarray(self.mesh.nodes).nbytes + np.asarray(self.mesh.tets).nbytes)


def held_from(workdir: str, mesh_arrays: dict, doc: dict, component: str) -> Held:
    out = Path(workdir)
    arrays = {name: np.load(out / f"{name}.npy", allow_pickle=False) for name in ARRAYS}
    summary = json.loads((out / SUMMARY).read_text(encoding="utf-8"))
    mesh = mesh3d_from_arrays(mesh_arrays, doc, component)
    return Held(getattr(mesh, "mesh", mesh), arrays["time"], arrays["temperature"], arrays["stored_heat"], summary)


def held_of(result) -> Held:
    """``Held`` of a ``simcase.solve_transient_thermal3d`` result (the direct path a check compares with)."""
    return Held(result.mesh, np.asarray(result.time, dtype=np.float64),
                np.asarray(result.temperature, dtype=np.float64), np.asarray(result.stored_heat, dtype=np.float64),
                json.loads(reader.dumps(result.summary(), ensure_ascii=True, allow_nan=False)))


def values(summary: dict, studio: dict) -> dict:
    """The run's values: the engine summary's keys unchanged (without its wall-clock ``timing``), the
    Studio keys (run, component, document_sha256) and ``mesh`` as the engine's mesh counts with
    Studio's mesh keys (route, reuse, key and the mesh job's stats)."""
    out = {k: v for k, v in summary.items() if k != "timing"}
    out["mesh"] = {**(summary.get("mesh") or {}), **studio.pop("mesh")}
    return {**studio, **out}


def time_index(held_times, value, *, allow_all=False):
    """A study time's index from a request (an integer, or ``"all"`` when allowed); refusal words or the index."""
    count = len(held_times)
    if allow_all and value == "all":
        return "all"
    if isinstance(value, str) and re.fullmatch(r"[0-9]+", value):
        value = int(value)
    if isinstance(value, bool) or not isinstance(value, int) or not 0 <= value < count:
        extra = ' or "all"' if allow_all else ""
        raise ValueError(f"time: the index of a study time, 0 to {count - 1}{extra}")
    return value


def interpolate(bary: np.ndarray, corner_values: np.ndarray) -> float:
    """The P1 interpolant from a tetrahedron's corner values, summed in corner order (the same bits for
    a row of the series and for one time); a constant is answered exactly."""
    v = [float(x) for x in np.asarray(corner_values, dtype=np.float64)]
    if all(x == v[0] for x in v):
        return v[0]
    b = [float(x) for x in bary]
    return b[0] * v[0] + b[1] * v[1] + b[2] * v[2] + b[3] * v[3]
