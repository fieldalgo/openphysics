# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio "Reduced model" run: what ``heat3d_runs`` adds for a ``thermal.state_space3d`` or ``mechanics.state_space3d``
document. The kinds' answers module (``run_kinds.RunKind.answers``).

- Reading and the check on a kept mesh: the engine's reader and ``simcase.check_state_space3d``, in the engine's words,
  code and path (``wave3d_common``). ``solve_check`` adds the time estimate.
- Solving: ``simcase.solve_state_space3d`` on the kept mesh in a spawn child that Cancel ends (``child``). The child writes
  the three model files and one field per input; ``held_from`` reads them, and the model back from the archive.
- The menu (``MODES = True``) is the inputs, in the order of the model. The field of an input is the steady answer to one
  unit of it: the change of temperature (K), or the size of the displacement (m). A body that can move freely has no
  steady answer: its field is then its lowest elastic mode, scaled to 1, the same for every input (``values["view"]``).
- Values: the engine summary (states, range, estimates per pair, warnings), and the units of every curve.
- Curves (``curve``): heat, the change of an output after a unit step of an input, over the time range of the model;
  structures, the complex amplitude per unit input, up to the frequency limit. The points never leave the range.
- Exports: ``state_space.npz``, ``.mat`` and ``.fmu``, the files of ``simcase.run`` and of its command.
- The record (``state-space3d-run-v1``) keeps the values, the field of every input at the surface and the curves, when
  there are at most ``RECORD_PAIRS`` pairs; not the model.
"""

from __future__ import annotations

import copy
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

import simcase
from simcase import Document, DocumentError, state_space_documents

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

THERMAL, MECHANICS = "thermal.state_space3d", "mechanics.state_space3d"
RECORD = "state-space3d-run-v1"
HEAT = False
MODES = True
ERROR_PATH = True
FIELDS = {"temperature_change": ("nodes", "K", "temperature_change_K"),
          "displacement_magnitude": ("nodes", "m", "displacement_magnitude_m"),
          "mode_shape_magnitude": ("nodes", "relative", "mode_shape_magnitude")}
RECORD_FIELDS = ()
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: temperature_change, displacement_magnitude or mode_shape_magnitude, as values.view names it"
NO_TEMPERATURE = "a reduced model run has no temperature of its own; its field is the change per unit of an input"
INPUT_WORDS = "input: 1 to {count}"
OUTPUT_WORDS = "output: 1 to {count}"
MODEL_FILES = tuple(f"state_space.{kind}" for kind in state_space_documents.MODEL_FILES)
EXPORTS = MODEL_FILES
NO_SUCH_EXPORT = "no such export: state_space.npz, state_space.mat, state_space.fmu, cut.csv, surface.csv or run.json"
MEDIA = {"npz": "application/zip", "mat": "application/x-matlab-data", "fmu": "application/zip"}
#: points of a curve, and the most pairs whose curves a record keeps
CURVE_POINTS, RECORD_PAIRS = 200, 100
#: seconds for a mesh of the reference size: (slender, solid cube), and the growth; measured on one core
SOLVE_SECONDS = {THERMAL: (46_656, 100.0, 368.0, 2.1), MECHANICS: (46_875, 72.0, 393.0, 2.2)}
#: a run whose estimate's slow end is above this asks once before it solves
CONFIRM_SECONDS = 120.0

read = w.read
studio_words = w.studio_words


def kind_of(doc) -> str:
    return next(iter((doc.get("physics") or {}).values()))["type"]


# ----------------------------------------------------------------------------- before the solve

def estimate(kind: str, size: int) -> dict:
    """The time before the solve: from a slender part to a solid block of ``size`` nodes or displacement components."""
    reference, fast, slow, power = SOLVE_SECONDS[kind]
    factor = (size / reference) ** power
    return {"size": int(size), "size_unit": "nodes" if kind == THERMAL else "displacement components",
            "seconds_low": round(fast * factor, 1), "seconds_high": round(slow * factor, 1),
            "confirm": slow * factor > CONFIRM_SECONDS, "note": "estimate from runs measured on one machine"}


def solve_check(doc: dict, mesh) -> tuple[None, dict]:
    """The estimate on the kept mesh, before the child starts; the engine's refusals pass through."""
    return None, estimate(kind_of(doc), simcase.check_state_space3d(Document.from_dict(copy.deepcopy(doc)), mesh))


def check_on_mesh(doc: dict, mesh, refused) -> None:
    w.check_with(simcase.check_state_space3d, doc, mesh, refused)


# ----------------------------------------------------------------------------- the child and the held result

def fields_of(model, nodes: int) -> tuple[str, np.ndarray]:
    """``(name of the field, (input, node) values)`` of a model that still has its mesh shapes, on the mesh's vertices."""
    if hasattr(model, "decay_rate"):
        steady = (model.input_matrix / model.decay_rate[:, None]).T
        return "temperature_change", model.rebuild(steady) - model.rebuild(np.zeros(model.order))
    count = len(model.natural_frequency)
    if model.rigid_mode_count:
        state = np.zeros(2 * count)
        state[model.rigid_mode_count] = 1.0
        size = np.linalg.norm(model.rebuild(state)[:nodes], axis=1)
        return "mode_shape_magnitude", np.tile(size / size.max(), (len(model.input_names), 1))
    steady = np.zeros((len(model.input_names), 2 * count))
    steady[:, :count] = (model.input_matrix / (2 * np.pi * model.natural_frequency[:, None]) ** 2).T
    return "displacement_magnitude", np.linalg.norm(model.rebuild(steady)[:, :nodes], axis=2)


def write_result(result, out: Path) -> None:
    """The model files, the fields and the summary of a run, in ``out``."""
    result.save(out / "result")
    for name in MODEL_FILES:
        if not (out / "result" / name).exists():
            state_space_documents.write_model(out / "result", name.rsplit(".", 1)[1])
    name, values = fields_of(result.model, int(result.mesh.num_nodes))
    np.savez(out / "fields.npz", name=np.array(name), values=values)


def child(doc: dict, component: str, workdir: str, conn) -> None:
    """The solve child: read the kept mesh back, reduce, write (``held_from`` reads it)."""
    out = Path(workdir)
    try:
        with np.load(out / "mesh.npz", allow_pickle=False) as f:
            arrays = {k: f[k] for k in f.files}
        mesh = simcase.mesh3d_from_arrays(arrays, doc, component)
        conn.send(("step", "solving"))
        result = simcase.solve_state_space3d(Document.from_dict(copy.deepcopy(doc)), mesh, verbose=False)
        conn.send(("step", "writing"))
        write_result(result, out)
        conn.send(("done", None))
    except DocumentError as exc:
        words, code, path = w.refusal(exc)
        conn.send(("error", {"message": words, "code": code, "path": path}))
    except ValueError as exc:
        conn.send(("error", {"message": str(exc), "code": None, "value_error": True}))
    except Exception as exc:  # the parent logs it; the page gets the fixed message
        conn.send(("error", {"message": None, "detail": f"{type(exc).__name__}: {exc}"}))
    finally:
        conn.close()


@dataclass
class Held:
    """A finished run on the server: the mesh (metres), the model without its mesh shapes, its files, the fields."""
    mesh: object
    model: object
    summary: dict
    files: dict
    field: str
    fields: np.ndarray


def held_from(workdir: str, mesh_arrays: dict, doc: dict, component: str) -> Held:
    from galerkin.state_space_export import load_state_space
    out = Path(workdir)
    mesh = simcase.mesh3d_from_arrays(mesh_arrays, doc, component)
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        name, values = str(f["name"]), f["values"]
    return Held(getattr(mesh, "mesh", mesh), load_state_space(out / "result" / "state_space.npz"),
                json.loads((out / "result" / "summary.json").read_text(encoding="utf-8")),
                {n: (out / "result" / n).read_bytes() for n in MODEL_FILES}, name, values)


# ----------------------------------------------------------------------------- answers

class InputView:
    """The field of one input, as the field functions read it."""

    def __init__(self, held: Held, entry: int):
        self.mesh, self.mode, self.field = held.mesh, entry, held.field
        self.name = held.model.input_names[entry - 1]
        self.unit = held.model.input_units[entry - 1]
        self.values = held.fields[entry - 1]


def at_mode(held: Held, value) -> InputView:
    return InputView(held, w.entry_of(len(held.model.input_names), value, INPUT_WORDS))


def field_of(value) -> str | None:
    """A known field, or None: the run's own (``default_field``)."""
    if value is not None and value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value


def default_field(result) -> str:
    return result.field


def check_field(result, field: str) -> None:
    if field != result.field:
        raise ValueError(f"field: this run has {result.field}")


def curve_units(model, output: int, entry: int) -> tuple[str, str]:
    """``(unit of the horizontal axis, unit of the vertical one)`` of a pair (0-based)."""
    unit = model.input_units[entry]
    unit = f"({unit})" if "/" in unit or "*" in unit else unit
    return "s" if hasattr(model, "decay_rate") else "Hz", f"{model.output_units[output]}/{unit}"


def axis_points(model) -> np.ndarray:
    """The points of every curve of a model, inside its range and including its ends."""
    if hasattr(model, "decay_rate"):
        points = np.geomspace(*model.time_range, CURVE_POINTS)
        points[[0, -1]] = model.time_range
        return points
    limit = model.frequency_limit
    natural = np.asarray(model.natural_frequency)[model.rigid_mode_count:]
    points = np.geomspace(limit / 1000, limit, CURVE_POINTS)
    points[-1] = limit
    damped = natural[(np.asarray(model.damping_rate)[model.rigid_mode_count:] > 0) & (natural <= limit) & (natural >= points[0])]
    points = np.union1d(points, damped)                      # the peaks themselves; without damping they are infinite
    return points[~np.isin(points, natural[~np.isin(natural, damped)])]


def curves(model, pairs) -> np.ndarray:
    """(pair, point) values at ``axis_points`` of the (output, input) ``pairs`` (0-based): real for heat, complex else."""
    at = axis_points(model)
    outputs, entries = np.array(pairs, dtype=int).reshape(-1, 2).T
    if hasattr(model, "decay_rate"):
        rise = -np.expm1(-model.decay_rate[:, None] * at) / model.decay_rate[:, None]
        return np.einsum("pn,np,nt->pt", model.output_matrix[outputs], model.input_matrix[:, entries], rise)
    return model.frequency_response(frequency=at)[outputs, entries]


def curve(held: Held, output, entry) -> dict:
    """The curve of one pair (1-based numbers, as the table shows them) with its axes and units."""
    model = held.model
    o = w.entry_of(len(model.output_names), output, OUTPUT_WORDS) - 1
    i = w.entry_of(len(model.input_names), entry, INPUT_WORDS) - 1
    horizontal, vertical = curve_units(model, o, i)
    values = curves(model, [(o, i)])[0]
    out = {"output": model.output_names[o], "input": model.input_names[i],
           "at": {"values": axis_points(model).tolist(), "unit": horizontal}}
    if np.iscomplexobj(values):
        out.update(response="frequency", magnitude={"values": np.abs(values).tolist(), "unit": vertical},
                   phase={"values": np.degrees(np.angle(values)).tolist(), "unit": "deg"}, time_convention="exp(-i omega t)")
    else:
        out.update(response="step", change={"values": values.tolist(), "unit": vertical})
    return out


def values(held: Held, run, base: dict, mesh: dict) -> dict:
    """The engine's summary without its wall-clock timing and document echoes, then the view and Studio's mesh keys."""
    skipped = ("timing", "resolved_inputs", "defaults_applied", "mesh", "diagnostics", "extent")
    unit = FIELDS[held.field][1]
    return {**base, **{k: v for k, v in held.summary.items() if k not in skipped},
            "view": {"field": held.field, "unit": unit, "per_input": held.field != "mode_shape_magnitude"},
            "model_files": list(MODEL_FILES), "mesh": {**(held.summary.get("mesh") or {}), **mesh}}


def node_values(view: InputView, field: str | None) -> np.ndarray:
    if field is not None and field != view.field:
        raise KeyError(field)
    return view.values


def tet_values(view: InputView, field: str) -> np.ndarray:            # the fields live on the nodes
    raise KeyError(field)


def probe_values(view: InputView, mesh, found) -> dict:
    value = float(found.barycentric @ view.values[mesh.tets[found.tetrahedron]])
    return {"input": view.name, view.field: {"value": value, "unit": FIELDS[view.field][1]}}


def header_lines(view: InputView) -> list[str]:
    per = "lowest elastic mode, scaled to 1" if view.field == "mode_shape_magnitude" else f"steady answer to 1 {view.unit}"
    return [f"# input: {view.name} ({per})"]


def export(run, name: str, _header) -> tuple[bytes, str, str]:
    """A model file as the child wrote it."""
    suffix = name.rsplit(".", 1)[1]
    return run.result.files[name], MEDIA[suffix], f"{run.id}-{name}"


def record_menu(held: Held, kept, _tri_tets) -> tuple[dict, dict]:
    """Every input's field at the surface nodes with its range, and the curves of a model with few enough pairs."""
    model = held.model
    at_surface = held.fields[:, np.asarray(kept.surface["surface_nodes"], dtype=np.int64)]
    unit = FIELDS[held.field][1]
    extra = {"input_field_name": held.field, "input_field_min": {"values": at_surface.min(axis=1).tolist(), "unit": unit},
             "input_field_max": {"values": at_surface.max(axis=1).tolist(), "unit": unit}}
    pairs = [(o, i) for o in range(len(model.output_names)) for i in range(len(model.input_names))]
    if len(pairs) <= RECORD_PAIRS:
        extra["curves"] = [curve(held, o + 1, i + 1) for o, i in pairs]
    return {"input_fields": at_surface.astype(np.float32)}, extra
