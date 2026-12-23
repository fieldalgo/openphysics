# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Parameter fitting: document values fitted to measured data by weighted least squares.

    from simcase import fit
    result = fit({"model": "slab.json",
                  "parameters": [{"name": "k", "path": "materials.wall.thermal_conductivity",
                                  "lower": "0.5 W/(m K)", "upper": "10 W/(m K)", "start": "1 W/(m K)"}],
                  "data": [{"name": "T1", "result": "derived.T[0]", "value": 312.4, "unit": "K",
                            "sigma": 0.05}]})
    result.status, result.parameters[0]["value"], result.parameters[0]["interval"]

Each run is a sweep point (``simcase.sweep_point``): the model document with each parameter's leaf
replaced by a quantity text in the unit its bounds are written in, read by the public reader and run as
the optimizer runs a point (``optimization._run_point``). A model may instead be a Python callable that
maps ``{name: SI float}`` to ``{result: number or list}``.

The residual of a data row is r_i = (y_model,i - y_i) / sigma_i in SI, and the fit minimizes
1/2 sum r_i^2 with ``scipy.optimize.least_squares`` (trust-region reflective) on the parameters scaled to
[0, 1] between their bounds. The Jacobian is by finite differences in the scaled coordinates. Its step
comes from a stated output noise level (``jacobian.output_noise``; by default the largest
``relative_tolerance`` of the document's physics, 1e-12 for a direct solve, the machine epsilon for a
callable): sqrt(noise) forward, noise^(1/3) central. All the runs of one Jacobian go to the worker pool
together.

At the optimum the covariance is the linearized one: (J^T J)^-1 with sigma given, s^2 (J^T J)^-1 with
s^2 = 2 cost / (m - n) without. The singular values of the Jacobian with unit-length columns, against a
threshold that grows with the step's noise (max(1e-6, noise / step)), say what the data cannot determine.
A parameter at a bound (the bound active, or nearer than the step) gets no interval, and the others' intervals are
conditional on it. The goodness of fit (the reduced chi-square and its probability with sigma, the residual
standard deviation without) is returned, and a probability below 0.01 is said in the report. A geometry
parameter is refused (it remeshes, so the residual jumps). A failed run ends the fit with ``run_failed``; no penalty value replaces it.

docs/packages/simcase/fit.md has the rules.
"""

from __future__ import annotations

import copy
import csv
import json
import math
import re
import time
from dataclasses import dataclass, field
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable

from physmat import units

from .diagnostics import DocumentError

__all__ = ["fit", "FitResult", "FitError", "fit_check", "fit_parameter", "fit_difference_points", "fit_read",
           "SCHEMES", "STATUSES", "FORMAT"]

FORMAT = "simcase-fit-v1"
#: finite-difference schemes of the Jacobian
SCHEMES = ("forward", "central")
#: how a fit ends
STATUSES = ("converged", "not_converged", "run_failed")
DEFAULT_LEVEL = 0.95
#: the floor of the not-determined threshold: a direction whose singular value is below the threshold times
#: the largest is not determined by the data
NOT_DETERMINED = 1e-6
#: the threshold is at least this many times the relative noise of a difference column, output_noise / step
NOISE_FACTOR = 1
#: a parameter whose column norm (scaled coordinates) is at most this times the column noise is not determined
#: (a difference holds the noise of two runs, sqrt 2, and a norm of noise scatters, about 2)
COLUMN_NOISE_FACTOR = 3
#: a parameter whose weight in a direction that is not determined is above this is in that direction
DIRECTION_WEIGHT = 1e-3
#: a pair whose correlation exceeds this in magnitude is reported as strongly correlated
STRONG_CORRELATION = 0.99
#: the output noise of a document whose kinds state no relative solver tolerance: a direct solve on a fixed mesh
DIRECT_NOISE = 1e-12
#: the output noise taken for a relative_tolerance slot that states no default
UNSTATED_TOLERANCE = 1e-6
#: a data mean more than this many spreads from zero takes the step from the noise relative to the spread
OFFSET_RATIO = 10
#: a parameter is at a bound only within this fraction of its range from it
AT_BOUND = 1e-6
#: a fit is converged only when the Gauss-Newton step at its optimum is at most this many standard errors
CONVERGED_STEP = 0.1
#: with sigma given, a chi-square probability below this puts MISFIT_WORDS in the report
MISFIT_PROBABILITY = 0.01
MISFIT_WORDS = "the residuals are larger than sigma explains; the intervals assume that the model is right"
#: the float64 machine epsilon: a callable's output noise, and the floor of every noise level
EPS = 2.220446049250313e-16
#: the largest step, in the scaled coordinates
MAX_STEP = 0.1
#: the largest output noise the spec may state
MAX_NOISE = 0.1
#: ftol, xtol and gtol of least_squares when the spec gives none
TOLERANCE = 1e-8

_SPEC_KEYS = {"model", "parameters", "data", "level", "absolute_sigma", "jacobian", "starts", "max_evaluations",
              "tolerance", "max_nodes"}
_PARAMETER_KEYS = {"name", "path", "lower", "upper", "start"}
_ROW_KEYS = {"name", "result", "value", "unit", "sigma"}
_CSV_KEYS = {"csv", "result"}
#: the columns a data CSV may have (name and value required; result when data.result is not given)
_CSV_COLUMNS = ("name", "value", "unit", "sigma", "result")
_JACOBIAN_KEYS = {"scheme", "output_noise", "step"}
_RESULT = re.compile(r"^([^\[\]]+)((?:\[\d+\])*)$")


class FitError(DocumentError):
    """A spec the fit cannot run, named by its path in the spec (``parameters[0].upper``)."""

    def __init__(self, path: str, message: str, code: str = "E-CONTRACT", line: int | None = None):
        super().__init__(f"{path}: {message}" if path else message, path=path or None, code=code)
        self.spec_path = path
        #: for a row read from a CSV file, its line in the file (blank lines counted), else None
        self.line = line


def _at_line(exc: FitError, line: int | None) -> FitError:
    if exc.line is None:
        exc.line = line
    return exc


class _Stop(Exception):
    """Ends the search from inside the residual: a failed run or a spent budget."""

    def __init__(self, status: str, message: str):
        super().__init__(message)
        self.status = status


def _require(value, kind, path: str, what: str):
    if not isinstance(value, kind) or isinstance(value, bool) and kind is not bool:
        raise FitError(path, f"must be {what}")
    return value


def _keys(entry: dict, allowed: set, path: str) -> None:
    unknown = sorted(set(entry) - allowed)
    if unknown:
        raise FitError(path, f"has unknown keys {unknown}; it takes {sorted(allowed)}")


def _number(value, path: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise FitError(path, f"must be a finite number; got {value!r}")
    return float(value)


def _words(exc: BaseException) -> str:
    """An optimizer or uncertainty refusal's message without its leading path."""
    return str(exc).split(": ", 1)[-1] if getattr(exc, "spec_path", "") else str(exc)


# -- the spec: model and parameters -----------------------------------------------------------------

def _load(spec, model):
    from .optimization import MAX_NODES
    base = None
    if isinstance(spec, (str, Path)):
        path = Path(spec)
        try:
            spec = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise FitError("", f"cannot read the spec {str(path)!r}: {exc}") from None
        base = path.parent
    _require(spec, dict, "", "an object (the spec)")
    _keys(spec, _SPEC_KEYS, "spec")
    if model is None:
        if "model" not in spec:
            raise FitError("model", "is missing: name the model document")
        model = spec["model"]
        if isinstance(model, str) and base is not None:
            model = base / model
    elif "model" in spec:
        raise FitError("model", "is given twice: in the spec and as an argument")
    max_nodes = spec.get("max_nodes", MAX_NODES)
    if max_nodes is not None and (isinstance(max_nodes, bool) or not isinstance(max_nodes, int) or max_nodes < 1):
        raise FitError("max_nodes", "must be a positive integer, or null for no node limit")
    if callable(model) and not isinstance(model, (str, Path)) and not hasattr(model, "data"):
        return spec, None, model, max_nodes, base
    if isinstance(model, (str, Path)):
        try:
            model = json.loads(Path(model).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise FitError("model", f"cannot read {str(model)!r}: {exc}") from None
    if hasattr(model, "data") and not isinstance(model, dict):
        model = model.data
    _require(model, dict, "model", "a document (an object) or a callable")
    return spec, copy.deepcopy(model), None, max_nodes, base


@dataclass
class _Parameter:
    name: str
    path: str | None          # None for a callable model
    quantity: str | None
    unit: str                 # the unit the bounds are written in ("1" for a callable's numbers)
    lower: Fraction           # SI, exact
    upper: Fraction
    start: Fraction
    lower_number: Fraction    # in ``unit``, exact
    upper_number: Fraction

    @property
    def range(self) -> float:
        return float(self.upper - self.lower)

    def si(self, u: float) -> Fraction:
        return self.lower + Fraction(u) * (self.upper - self.lower)

    def scaled(self, si: Fraction) -> float:
        return float((si - self.lower) / (self.upper - self.lower))

    def per_si(self) -> Fraction:
        """Numbers in ``unit`` per SI unit (a difference)."""
        return (self.upper_number - self.lower_number) / (self.upper - self.lower)

    def in_unit(self, si: Fraction) -> Fraction:
        return self.lower_number + (si - self.lower) * self.per_si()

    def text(self, si: Fraction) -> str:
        from .optimization import shortest_text
        text = shortest_text(self.in_unit(si), self.unit, self.quantity, float(si))
        if text is None:
            raise FitError(f"parameters.{self.name}", f"no text in {self.unit} reads back as {float(si)!r}")
        return text


def _geometry_refusal(where: str, path: str):
    raise FitError(f"{where}.path", f"{path!r} is a geometry value: changing it remeshes the model, so the residual "
                                    "jumps between neighbouring values and the finite-difference Jacobian is not "
                                    "meaningful; fit takes physics and material values in this version",
                   code="E-CONTRACT")


def _bounds_of_callable(entry: dict, where: str) -> tuple[Fraction, Fraction, Fraction]:
    lower = _number(entry["lower"], f"{where}.lower")
    upper = _number(entry["upper"], f"{where}.upper")
    if not lower < upper:
        raise FitError(where, f"lower {entry['lower']!r} must be below upper {entry['upper']!r}")
    start = _number(entry["start"], f"{where}.start") if "start" in entry else (lower + upper) / 2
    if not lower <= start <= upper:
        raise FitError(f"{where}.start", f"{entry['start']!r} is outside [{entry['lower']}, {entry['upper']}]")
    return Fraction(lower), Fraction(upper), Fraction(start)


def _parameters(spec: dict, tree: dict | None) -> list[_Parameter]:
    from .optimization import OptimizationError, _convert, tree_value
    from .sweep import sweep_point
    from .uncertainty_analysis import UncertaintyError, _resolve
    entries = _require(spec.get("parameters"), list, "parameters", "a non-empty list of parameters")
    if not entries:
        raise FitError("parameters", "must name at least one parameter")
    out, names, leaves = [], set(), {}
    for i, entry in enumerate(entries):
        where = f"parameters[{i}]"
        _require(entry, dict, where, "an object")
        _keys(entry, _PARAMETER_KEYS, where)
        name = _require(entry.get("name"), str, f"{where}.name", "a name")
        if name in names:
            raise FitError(f"{where}.name", f"repeats the parameter name {name!r}")
        names.add(name)
        for bound in ("lower", "upper"):
            if bound not in entry:
                raise FitError(f"{where}.{bound}", "is missing: every parameter needs both bounds")
        if tree is None:
            if "path" in entry:
                raise FitError(f"{where}.path", "a callable model's parameters have no document path")
            lower, upper, start = _bounds_of_callable(entry, where)
            out.append(_Parameter(name, None, None, "1", lower, upper, start, lower, upper))
            continue
        path = _require(entry.get("path"), str, f"{where}.path", "a dotted document path")
        if re.match(r"[^.\[]*", path).group(0) == "geometry":
            _geometry_refusal(where, path)
        try:
            leaf, quantity = _resolve(tree, path, f"{where}.path")
        except UncertaintyError as exc:
            raise FitError(f"{where}.path", _words(exc)) from None
        if leaf in leaves:
            raise FitError(f"{where}.path", f"parameter {name!r} and parameter {leaves[leaf]!r} name the same value "
                                            "of the model")
        leaves[leaf] = name
        try:
            current = tree_value(tree, path)
        except (KeyError, IndexError, TypeError, ValueError):
            current = None
        try:
            if current is not None:
                sweep_point(tree, path, current, check=False)
            lower = _convert(entry["lower"], quantity, f"{where}.lower")
            upper = _convert(entry["upper"], quantity, f"{where}.upper")
            if lower.unit_text != upper.unit_text:
                raise FitError(f"{where}.upper", f"is written in {upper.unit_text!r}, the lower bound in "
                                                 f"{lower.unit_text!r}; write both bounds in one unit")
            if not lower.exact < upper.exact:
                raise FitError(where, f"lower {entry['lower']!r} must be below upper {entry['upper']!r}")
            start_text = entry.get("start", current)
            if start_text is None:
                raise FitError(f"{where}.start", "is missing and the document's value cannot be read")
            start = _convert(start_text if isinstance(start_text, str) else str(start_text), quantity,
                             f"{where}.start")
        except OptimizationError as exc:
            raise FitError(exc.spec_path or f"{where}.path", _words(exc)) from None
        except DocumentError as exc:
            if isinstance(exc, FitError):
                raise
            raise FitError(f"{where}.path", str(exc)) from None
        if not lower.exact <= start.exact <= upper.exact:
            raise FitError(f"{where}.start", f"{start_text!r} is outside [{entry['lower']}, {entry['upper']}]")
        out.append(_Parameter(name, path, quantity, lower.unit_text, Fraction(lower.exact), Fraction(upper.exact),
                              Fraction(start.exact), units.exact_number(lower.number_text),
                              units.exact_number(upper.number_text)))
    return out


# -- the spec: data ---------------------------------------------------------------------------------

@dataclass
class _Row:
    name: str
    result: str
    value: float
    unit: str | None
    sigma: float | None
    value_si: float | None = None
    sigma_si: float | None = None
    unit_si: str | None = None
    line: int | None = None              # its line in a CSV file


def _csv_rows(entry: dict, base) -> list[dict]:
    _keys(entry, _CSV_KEYS, "data")
    path = Path(_require(entry.get("csv"), str, "data.csv", "the path of a CSV file"))
    if base is not None and not path.is_absolute():
        path = base / path
    try:
        with path.open(newline="", encoding="utf-8-sig") as f:      # a leading byte-order mark is taken
            reader = csv.DictReader(f)
            table, lines = [], []
            for record in reader:
                table.append(record)
                lines.append(reader.line_num)
            header = list(reader.fieldnames or [])
    except OSError as exc:
        raise FitError("data.csv", f"cannot read {str(path)!r}: {exc}") from None
    except UnicodeDecodeError as exc:
        raise FitError("data.csv", f"{str(path)!r} is not UTF-8 text (byte {exc.start}: "
                                   f"{exc.object[exc.start:exc.start + 1]!r}); save the CSV file as UTF-8",
                       code="E-CONTRACT") from None
    repeated = [c for i, c in enumerate(header) if c in header[:i]]
    if repeated:
        raise FitError("data.csv", f"repeats the column {repeated[0]!r}; give each column once", code="E-CONTRACT")
    unknown = [c for c in header if c not in _CSV_COLUMNS]
    if unknown:
        raise FitError("data.csv", f"has an unknown column {unknown[0]!r}; the columns are "
                                   f"{', '.join(_CSV_COLUMNS)}, written exactly", code="E-CONTRACT")
    listed = entry.get("result")
    rows = []
    for i, line in enumerate(table):
        where = f"data.csv[{i}]"
        if None in line.values():
            given = sum(v is not None for v in line.values())
            raise FitError(where, f"line {lines[i]} has {given} of the header's {len(header)} fields",
                           line=lines[i])
        if None in line or not {"name", "value"} <= set(line):
            raise FitError(where, "a CSV row has the columns name,value,unit,sigma (and result when data.result is "
                                  "not given)", line=lines[i])
        try:
            if "_" in line["value"] or "_" in (line.get("sigma") or ""):
                raise ValueError("an underscore")                # float() would read "3_339" as 3339
            value = float(line["value"])
            sigma = float(line["sigma"]) if (line.get("sigma") or "").strip() else None
        except ValueError:
            raise FitError(where, f"value {line.get('value')!r} or sigma {line.get('sigma')!r} is not a number",
                           line=lines[i]) from None
        result = (line.get("result") or "").strip() or (f"{listed}[{i}]" if isinstance(listed, str) else None)
        if result is None:
            raise FitError(where, "has no result: give a result column or data.result (a summary list)",
                           line=lines[i])
        row = {"name": line["name"], "result": result, "value": value}
        if (line.get("unit") or "").strip():
            row["unit"] = line["unit"].strip()
        if sigma is not None:
            row["sigma"] = sigma
        rows.append(row)
    return rows, lines


def _rows(spec: dict, callable_model: bool, base) -> list[_Row]:
    data = spec.get("data")
    lines = None
    if isinstance(data, dict):
        data, lines = _csv_rows(data, base)
    entries = _require(data, list, "data", "a non-empty list of rows, or {\"csv\": path}")
    if not entries:
        raise FitError("data", "must hold at least one row")
    out, names = [], set()
    for i, entry in enumerate(entries):
        try:
            out.append(_row(entry, i, names, callable_model))
        except FitError as exc:
            raise _at_line(exc, None if lines is None else lines[i]) from None
        out[-1].line = None if lines is None else lines[i]
    given = [r.sigma is not None for r in out]
    if any(given) and not all(given):
        missing = given.index(False)
        raise FitError(f"data[{missing}].sigma", "is missing: give sigma on every row or on none",
                       line=out[missing].line)
    return out


def _row(entry, i: int, names: set, callable_model: bool) -> _Row:
    where = f"data[{i}]"
    _require(entry, dict, where, "an object")
    _keys(entry, _ROW_KEYS, where)
    name = _require(entry.get("name"), str, f"{where}.name", "a name")
    if name in names:
        raise FitError(f"{where}.name", f"repeats the row name {name!r}")
    names.add(name)
    result = _require(entry.get("result"), str, f"{where}.result", "a summary path (path or path[i])")
    if not _RESULT.match(result):
        raise FitError(f"{where}.result", f"{result!r} is not a dotted path with optional [index] parts")
    value = _number(entry.get("value"), f"{where}.value")
    unit = entry.get("unit")
    if unit is not None:
        _require(unit, str, f"{where}.unit", "a unit text")
        if callable_model and unit != "1":
            raise FitError(f"{where}.unit", "a callable model's data are numbers in SI; give no unit")
    sigma = None
    if "sigma" in entry:
        sigma = _number(entry["sigma"], f"{where}.sigma")
        if not sigma > 0:
            raise FitError(f"{where}.sigma", "must be above 0")
    return _Row(name, result, value, unit, sigma)


def _settings(spec: dict, parameters: list, rows: list) -> dict:
    level = spec.get("level", DEFAULT_LEVEL)
    if isinstance(level, bool) or not isinstance(level, (int, float)) or not 0 < level < 1:
        raise FitError("level", f"must be a number between 0 and 1; got {level!r}")
    has_sigma = rows[0].sigma is not None
    absolute = spec.get("absolute_sigma", has_sigma)
    _require(absolute, bool, "absolute_sigma", "true or false")
    if absolute and not has_sigma:
        raise FitError("absolute_sigma", "is true, but the rows give no sigma")
    m, n = len(rows), len(parameters)
    if m < n or (not absolute and m <= n):
        raise FitError("data", f"{m} row(s) for {n} parameter(s): "
                       + ("at least as many rows as parameters are needed" if absolute else
                          "more rows than parameters are needed to estimate the noise scale"))
    tolerance = spec.get("tolerance", TOLERANCE)
    if isinstance(tolerance, bool) or not isinstance(tolerance, (int, float)) or not 0 < tolerance < 1:
        raise FitError("tolerance", "must be a number between 0 and 1 (ftol, xtol and gtol of least_squares)")
    budget = spec.get("max_evaluations", 100 * (n + 1))
    if isinstance(budget, bool) or not isinstance(budget, int) or budget < n + 1:
        raise FitError("max_evaluations", f"must be an integer of at least {n + 1} (one Jacobian)")
    return {"level": float(level), "absolute": absolute, "tolerance": float(tolerance), "budget": budget}


def _jacobian(spec: dict, tree: dict | None) -> dict:
    entry = spec.get("jacobian", {})
    _require(entry, dict, "jacobian", "an object {\"scheme\", \"output_noise\", \"step\"}")
    _keys(entry, _JACOBIAN_KEYS, "jacobian")
    scheme = entry.get("scheme", "forward")
    if scheme not in SCHEMES:
        raise FitError("jacobian.scheme", f"{scheme!r} is not one of {list(SCHEMES)}")
    if "output_noise" in entry:
        noise = _number(entry["output_noise"], "jacobian.output_noise")
        if not 0 < noise <= MAX_NOISE:
            raise FitError("jacobian.output_noise", f"must be in (0, {MAX_NOISE}] (a relative noise level)")
        source = "jacobian.output_noise"
    elif tree is None:
        noise, source = EPS, "the machine epsilon (a callable model)"
    else:
        noise, source = _document_noise(tree)
    noise = max(noise, EPS)
    floor, power = (EPS ** 0.5, 0.5) if scheme == "forward" else (EPS ** (1 / 3), 1 / 3)
    if "step" in entry:
        step = _number(entry["step"], "jacobian.step")
        if not 0 < step <= MAX_STEP:
            raise FitError("jacobian.step", f"must be in (0, {MAX_STEP}] (a fraction of each parameter's range)")
        rule = "jacobian.step"
    else:
        step = min(max(noise ** power, floor), MAX_STEP)
        rule = "sqrt(output_noise)" if scheme == "forward" else "output_noise^(1/3)"
    rounding = "output_noise" not in entry and (tree is None or source.startswith("a direct solve"))
    return {"scheme": scheme, "step": step, "output_noise": noise, "noise_source": source, "rule": rule,
            "explicit_step": "step" in entry, "rounding": rounding, "offset_ratio": None}


def _settle_step(jac: dict, model: "_Model") -> None:
    """Once the data are bound (the first run): when the noise is the default rounding level (the machine epsilon
    of a callable, or a document's direct solve) and the data mean lies more than OFFSET_RATIO spreads from zero,
    that rounding (relative to the output's size) is large against the output's variation, so the step is taken
    from the noise times rms / spread of the data. A stated step, a stated noise and a solver tolerance are kept."""
    if jac.get("settled"):
        return
    jac["settled"] = True
    ratio = model.offset_ratio
    if jac["explicit_step"] or not jac["rounding"] or ratio is None or not ratio > OFFSET_RATIO:
        return
    floor, power = (EPS ** 0.5, 0.5) if jac["scheme"] == "forward" else (EPS ** (1 / 3), 1 / 3)
    jac["step"] = min(max((jac["output_noise"] * ratio) ** power, floor), MAX_STEP)
    jac["offset_ratio"] = ratio
    jac["rule"] += f" of output_noise x rms/spread of the data ({ratio:.3g}: a large offset)"


def _document_noise(tree: dict) -> tuple[float, str]:
    """The largest relative solver tolerance of the document's physics (written, else its slot's default)."""
    from .registry import kind_of_type
    found = []
    for entry_name, entry in sorted((tree.get("physics") or {}).items()):
        kind_name = entry.get("type") if isinstance(entry, dict) else None
        kind = kind_of_type(kind_name) if isinstance(kind_name, str) else None
        for slot in (kind.slots or ()) if kind is not None else ():
            if slot.get("quantity") != "relative_tolerance":
                continue
            m = re.match(r"^physics\.\*\{([^}]*)\}\.(.+)$", slot.get("pattern", ""))
            if not m or kind_name not in m.group(1).split(","):
                continue
            keys = m.group(2).split(".")
            node: Any = entry
            for key in keys:
                node = node.get(key) if isinstance(node, dict) else None
            path = f"physics.{entry_name}.{m.group(2)}"
            if node is not None:
                try:
                    found.append((float(node), path))
                    continue
                except (TypeError, ValueError):
                    pass
            default = slot.get("default")
            if default is None:
                found.append((UNSTATED_TOLERANCE, f"{path} (no value and no stated default)"))
            else:
                found.append((float(default), f"{path} (the kind's default)"))
    if not found:
        return DIRECT_NOISE, "a direct solve (no relative_tolerance in the document's physics)"
    return max(found, key=lambda t: t[0])


# -- reading results --------------------------------------------------------------------------------

def _plain(value):
    """A callable's returned value as JSON-like data (arrays to lists, NumPy scalars to floats)."""
    if hasattr(value, "tolist"):
        return value.tolist()
    if isinstance(value, dict):
        return {k: _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    return value


def _read(summary: dict, path: str, where: str) -> tuple[float, str]:
    """(value, unit) at a result path: a scalar ``{value, unit}`` or bare number, or one entry
    (``path[i]``, ``path[i][j]``) of a list, a ``{value: [...], unit}`` or a ``{values: [...], unit}``."""
    m = _RESULT.match(path)
    base, indices = m.group(1), [int(i) for i in re.findall(r"\[(\d+)\]", m.group(2))]
    node: Any = summary
    for key in base.split("."):
        if not isinstance(node, dict) or key not in node:
            raise FitError(where, f"{path!r} is not in the run's results")
        node = node[key]
    unit = None
    if indices and isinstance(node, dict) and "unit" in node and ("value" in node or "values" in node):
        unit = node["unit"]
        node = node["value"] if "value" in node else node["values"]
    for i in indices:
        if not isinstance(node, list) or i >= len(node):
            raise FitError(where, f"{path!r}: entry {i} is not in a list of the run's results")
        node = node[i]
    if isinstance(node, dict) and set(node) >= {"value", "unit"}:
        unit, node = node["unit"], node["value"]
    if isinstance(node, bool) or not isinstance(node, (int, float)):
        raise FitError(where, f"{path!r} is not one scalar value; it is a {type(node).__name__}")
    unit = "1" if unit is None else unit
    if not isinstance(unit, str):
        raise FitError(where, f"{path!r} has no unit text")
    return float(node), unit


def _bind(rows: list[_Row], summary: dict, document: bool) -> None:
    """Each row's value and sigma in the SI unit its result is recorded in (at the first run)."""
    for i, row in enumerate(rows):
        try:
            _bind_row(i, row, summary, document)
        except FitError as exc:
            raise _at_line(exc, row.line) from None


def _bind_row(i: int, row: "_Row", summary: dict, document: bool) -> None:
    from .optimization import _quantities_for
    from .uncertainty_analysis import UncertaintyError, _affine
    _, unit_si = _read(summary, row.result, f"data[{i}].result")
    row.unit_si = unit_si
    if row.unit is None or row.unit == unit_si or not document:
        row.value_si, row.sigma_si = row.value, row.sigma
        return
    base = _RESULT.match(row.result).group(1)
    values, scales = set(), set()
    for quantity in _quantities_for(unit_si, base):
        read = units.convert(f"{row.value!r} {row.unit}", quantity)
        if read.ok and units.quantity(quantity).unit == unit_si:
            values.add(read.value)
            try:
                scales.add(float(_affine(row.unit, quantity, f"data[{i}].unit")[0]))
            except UncertaintyError:
                pass
    if not values or len(scales) != 1:
        raise FitError(f"data[{i}].unit", f"{row.unit!r} is not a unit of the quantity {row.result!r} is "
                                          f"recorded in ({unit_si!r})")
    if len(values) > 1:
        raise FitError(f"data[{i}].unit", f"{row.value!r} {row.unit} reads as more than one value in "
                                          f"{unit_si!r} (an offset unit); write the row in {unit_si}")
    row.value_si = values.pop()
    row.sigma_si = None if row.sigma is None else row.sigma * scales.pop()


# -- finite differences ------------------------------------------------------------------------------

def _steps(x0, h, num_steps: int, scheme: str, lb, ub):
    """(steps, one_sided) at ``x0`` in the box [lb, ub], by the rule of SciPy's finite differences
    (``scipy.optimize._numdiff``): a one-sided step that leaves the box turns round, or when neither way
    fits, takes the larger side; a central step that does not fit becomes one-sided, and shrinks only
    when it has to."""
    import numpy as np
    h = np.array(h, dtype=float)
    if scheme == "1-sided":
        one_sided = np.ones(h.shape, dtype=bool)
    else:
        h = np.abs(h)
        one_sided = np.zeros(h.shape, dtype=bool)
    total = h * num_steps
    out = h.copy()
    below, above = x0 - lb, ub - x0
    if scheme == "1-sided":
        x = x0 + total
        leaves = (x < lb) | (x > ub)
        fits = np.abs(total) <= np.maximum(below, above)
        out[leaves & fits] *= -1
        up = (above >= below) & ~fits
        out[up] = above[up] / num_steps
        down = (above < below) & ~fits
        out[down] = -below[down] / num_steps
    else:
        central = (below >= total) & (above >= total)
        up = (above >= below) & ~central
        out[up] = np.minimum(h[up], 0.5 * above[up] / num_steps)
        one_sided[up] = True
        down = (above < below) & ~central
        out[down] = -np.minimum(h[down], 0.5 * below[down] / num_steps)
        one_sided[down] = True
        least = np.minimum(above, below) / num_steps
        shrunk = ~central & (np.abs(out) <= least)
        out[shrunk] = least[shrunk]
        one_sided[shrunk] = False
    return out, one_sided


def _difference_points(x0, step: float, scheme: str):
    """The points one Jacobian at ``x0`` (scaled) needs, and how to combine them: ``(points, combine)``,
    where ``combine(f0, values)`` gives the Jacobian columns."""
    import numpy as np
    n = len(x0)
    lb, ub = np.zeros(n), np.ones(n)
    if scheme == "forward":
        h, _ = _steps(x0, np.full(n, step), 1, "1-sided", lb, ub)
        points = []
        for i in range(n):
            x = np.copy(x0)
            x[i] = x0[i] + h[i]
            points.append(x)

        def combine(f0, values):
            return np.column_stack([(values[i] - f0) / ((x0[i] + h[i]) - x0[i]) for i in range(n)])
        return points, combine
    h, one_sided = _steps(x0, np.full(n, step), 1, "2-sided", lb, ub)
    points = []
    for i in range(n):
        x1, x2 = np.copy(x0), np.copy(x0)
        if one_sided[i]:
            x1[i], x2[i] = x0[i] + h[i], x0[i] + 2 * h[i]
        else:
            x1[i], x2[i] = x0[i] - h[i], x0[i] + h[i]
        points += [x1, x2]

    def combine(f0, values):
        cols = []
        for i in range(n):
            f1, f2 = values[2 * i], values[2 * i + 1]
            lo, hi = points[2 * i], points[2 * i + 1]
            if one_sided[i]:
                cols.append((-3.0 * f0 + 4 * f1 - f2) / (hi[i] - x0[i]))
            else:
                cols.append((f2 - f1) / (hi[i] - lo[i]))
        return np.column_stack(cols)
    return points, combine


# -- the model --------------------------------------------------------------------------------------

class _Model:
    """Runs points (scaled parameter vectors) and returns their residual vectors; counts the runs."""

    def __init__(self, tree, function, parameters, rows, max_nodes, workers, absolute):
        self.tree, self.function, self.parameters, self.rows = tree, function, parameters, rows
        self.max_nodes, self.workers, self.absolute = max_nodes, workers, absolute
        self.cache: dict[tuple, Any] = {}
        self.history: list[dict] = []
        self.runs = 0
        self.run_seconds = 0.0
        self.bound = False
        #: called with (point, summary or None) after each document run (``fit``'s ``on_run``)
        self.on_run = None
        #: without sigma, every residual is divided by this data scale: the spread of the data in SI (their rms when
        #: they do not spread, else 1); 1 with sigma
        self.data_scale = 1.0
        #: rms / spread of the data in SI (None when they do not spread): how far their mean is from zero
        self.offset_ratio = None
        self.pool = None
        self.budget = None
        self.start = 0

    @staticmethod
    def key(u) -> tuple:
        return tuple(float(x) for x in u)

    def values(self, key) -> dict:
        return {p.name: p.si(x) for p, x in zip(self.parameters, key)}

    def point(self, key) -> dict:
        from .sweep import sweep_point
        point = self.tree
        for p, x in zip(self.parameters, key):
            point = sweep_point(point, p.path, p.text(p.si(x)), check=False)
        return point

    def residual(self, results: dict, document: bool):
        import numpy as np
        if not self.bound:
            _bind(self.rows, results, document)
            self.bound = True
            if self.rows[0].sigma_si is None:
                values = np.array([r.value_si for r in self.rows])
                spread = float(np.sqrt(np.mean((values - values.mean()) ** 2)))
                rms = float(np.sqrt(np.mean(values ** 2)))
                self.data_scale = next((v for v in (spread, rms) if v > 0 and math.isfinite(v)), 1.0)
            values = np.array([r.value_si for r in self.rows])
            spread = float(np.sqrt(np.mean((values - values.mean()) ** 2)))
            if spread > 0 and math.isfinite(spread):
                self.offset_ratio = float(np.sqrt(np.mean(values ** 2))) / spread
        model = np.empty(len(self.rows))
        for i, row in enumerate(self.rows):
            try:
                value, unit = _read(results, row.result, f"data[{i}].result")
            except FitError as exc:
                raise _at_line(exc, row.line) from None
            if document and unit != row.unit_si:
                raise FitError(f"data[{i}].result", f"{row.result!r} is recorded in {unit!r}, at the first run in "
                                                    f"{row.unit_si!r}", line=row.line)
            model[i] = value
        data = np.array([r.value_si for r in self.rows])
        sigma = np.array([self.data_scale if r.sigma_si is None else r.sigma_si for r in self.rows])
        return model, (model - data) / sigma

    def evaluate(self, us: list) -> list:
        """The residual vectors of the scaled points ``us``, in their order; new points run together."""
        import numpy as np
        keys = [self.key(u) for u in us]
        new = []
        for k in keys:
            if k not in self.cache and k not in new:
                new.append(k)
        if new:
            if self.budget is not None and self.runs + len(new) > self.budget:
                raise _Stop("not_converged", f"the run budget of {self.budget} runs was spent")
            began = time.perf_counter()
            got = self._run(new)
            self.run_seconds += time.perf_counter() - began
            for k, (status, value) in zip(new, got):
                record = {"index": len(self.history), "start": self.start, "scaled": list(k),
                          "values": {p.name: float(s) for p, s in zip(self.parameters, self.values(k).values())},
                          "status": status, "cost": None}
                self.history.append(record)
                self.runs += 1
                if status != "ok":
                    record["error"] = value
                    raise _Stop("run_failed", f"run {record['index']} failed: {value}")
                model, r = self.residual(value, self.function is None)
                if not np.all(np.isfinite(model)):
                    bad = self.rows[int(np.flatnonzero(~np.isfinite(model))[0])]
                    record["status"], record["error"] = "failed", f"the result {bad.result} is not finite"
                    raise _Stop("run_failed", f"run {record['index']} failed: {record['error']}")
                record["cost"] = float(0.5 * r @ r) * self.data_scale ** 2
                self.cache[k] = (model, r)
        return [self.cache[k][1] for k in keys]

    def _run(self, keys: list) -> list:
        """[(status, results or words)] of each key, in key order."""
        if self.function is not None:
            out = []
            for k in keys:
                values = {name: float(v) for name, v in self.values(k).items()}
                try:
                    out.append(("ok", _plain(self.function(values))))
                except Exception as exc:              # noqa: BLE001 - recorded and reported, never hidden
                    out.append(("failed", f"{type(exc).__name__}: {exc}"))
                if out[-1][0] == "ok" and not isinstance(out[-1][1], dict):
                    out[-1] = ("failed", f"the callable returned {type(out[-1][1]).__name__}, not a mapping of results")
            return out
        points = [self.point(k) for k in keys]
        if self.workers is None:
            from . import optimization
            out = []
            for point in points:
                try:
                    out.append(("ok", optimization._run_point(point, self.max_nodes)))
                except Exception as exc:              # noqa: BLE001 - recorded and reported, never hidden
                    out.append(("failed", f"{type(exc).__name__}: {exc}"))
                if self.on_run is not None:
                    self.on_run(point, out[-1][1] if out[-1][0] == "ok" else None)
            return out
        from .points import WorkerPool
        if self.pool is None:
            self.pool = WorkerPool(self.workers)
        found: list = [None] * len(points)

        def finish(entry: dict) -> None:
            found[entry["index"]] = ("ok", entry["summary"]) if entry["status"] == "ok" else ("failed", entry["error"])
        self.pool.run(points, self.max_nodes, finish)
        if self.on_run is not None:
            for point, (status, value) in zip(points, found):
                self.on_run(point, value if status == "ok" else None)
        return found

    def close(self) -> None:
        if self.pool is not None:
            self.pool.close()
            self.pool = None


# -- the search -------------------------------------------------------------------------------------

def _search(model: _Model, start, settings: dict, jac: dict) -> dict:
    """One least-squares search from ``start`` (scaled)."""
    import numpy as np
    from scipy.optimize import least_squares
    jacobians: dict[tuple, Any] = {}

    def fun(u):
        return model.evaluate([u])[0]

    def jacobian(u):
        u = np.asarray(u, dtype=float)
        key = model.key(u)
        if key not in jacobians:
            _settle_step(jac, model)
            points, combine = _difference_points(u, jac["step"], jac["scheme"])
            got = model.evaluate([u, *points])
            jacobians[key] = combine(got[0], got[1:])
        return jacobians[key]

    runs_before = model.runs
    model.budget = runs_before + settings["budget"]
    tol = settings["tolerance"]
    stopped, found = None, None
    try:
        found = least_squares(fun, np.asarray(start, dtype=float), jac=jacobian, bounds=(0.0, 1.0), method="trf",
                              ftol=tol, xtol=tol, gtol=tol, x_scale=1.0, max_nfev=settings["budget"])
    except _Stop as stop:
        stopped = stop
    finally:
        model.budget = None
    if stopped is not None:
        return {"status": stopped.status, "message": str(stopped), "x": None, "cost": None,
                "runs": model.runs - runs_before, "scipy": None, "jacobians": jacobians}
    status = "converged" if found.status > 0 else "not_converged"
    return {"status": status, "message": f"scipy least_squares: {found.message}", "x": np.asarray(found.x),
            "cost": float(found.cost) * model.data_scale ** 2, "active": [int(a) for a in found.active_mask],
            "runs": model.runs - runs_before, "jacobians": jacobians,
            "scipy": {"status": int(found.status), "message": str(found.message), "nfev": int(found.nfev),
                      "njev": int(found.njev or 0), "optimality": float(found.optimality)}}


def _bound_side(p: _Parameter, u: float, gradient: float, curvature: float) -> int:
    """-1 or 1 when the parameter at scaled ``u`` is at its lower or upper bound, else 0. At a bound: the cost
    ``gradient`` (J^T r in SI) points out of the box at the nearer bound, and the one-parameter Newton move
    |gradient| / ``curvature`` (curvature = ||J_j||^2, the others held) is at least the distance to it. At an
    interior optimum that move is about 0, so neither a near nor a far bound alone decides."""
    theta = p.si(u)
    below, above = float(theta - p.lower), float(p.upper - theta)
    lower_side = below <= above
    distance = below if lower_side else above
    outward = gradient > 0 if lower_side else gradient < 0
    if distance > AT_BOUND * float(p.upper - p.lower):
        return 0                                      # not there: a move that would reach it is the search unfinished
    if not outward or not curvature > 0 or abs(gradient) / curvature < distance:
        return 0
    return -1 if lower_side else 1


def _drift(parameters, x, directions) -> dict:
    """{name: the largest shift, in SI, of a parameter outside an undetermined direction when the fit moves along
    that direction across the box} (the interval of the move that keeps every parameter within its bounds)."""
    names = [p.name for p in parameters]
    theta = [float(p.si(float(u))) for p, u in zip(parameters, x)]
    out: dict = {}
    for d in directions:
        if len(d["parameters"]) < 2:
            continue
        w = [d["si"].get(name, 0.0) for name in names]
        low, high = -math.inf, math.inf
        for k, p in enumerate(parameters):
            if w[k] == 0:
                continue
            a, b = (float(p.lower) - theta[k]) / w[k], (float(p.upper) - theta[k]) / w[k]
            low, high = max(low, min(a, b)), min(high, max(a, b))
        if not high > low:
            continue
        for j, name in enumerate(names):
            if name not in d["parameters"] and w[j] != 0:
                out[name] = max(out.get(name, 0.0), abs(w[j]) * (high - low))
    return out


def _covariance(J, free: list, norms, r, absolute: bool):
    """(covariance in SI of the ``free`` columns, s^2 or None), the columns scaled to unit length for the solve."""
    import numpy as np
    Jn = J[:, free] / norms[free]
    cov = np.linalg.inv(Jn.T @ Jn) / np.outer(norms[free], norms[free])
    if absolute:
        return cov, None
    scale = float(r @ r / (len(r) - len(free)))
    return cov * scale, scale


def _unseen(model: _Model, parameters, best: dict, unc: dict, jac: dict) -> str | None:
    """Why a fit with a column that is zero or noise is not converged, or None. That column is taken again with the
    step x10, x100, ... up to 0.1 of the range: when the data then see the parameter, the search could not; when
    they never do and no parameter moved from its start, the point is flat and other starts are the way out."""
    import numpy as np
    invisible = unc.get("invisible") or []
    if not invisible:
        return None
    x = np.asarray(best["x"], dtype=float)
    ranges = np.array([p.range for p in parameters])
    floor = unc["identifiability"]["column_noise"]
    h = jac["step"] * 10
    while h <= MAX_STEP * (1 + 1e-12):
        points, combine = _difference_points(x, h, jac["scheme"])
        got = model.evaluate([x, *points])
        J = combine(got[0], got[1:])
        for j in invisible:
            if np.linalg.norm(J[:, j]) > COLUMN_NOISE_FACTOR * floor * jac["step"] / h and np.linalg.norm(J[:, j]) > 0:
                return (f"the data see {parameters[j].name} with a step of {h:.3g} but not at {jac['step']:.3g}; fit again "
                        f"with jacobian.step {h:.3g} or other starts")
        h *= 10
    if np.array_equal(x, np.asarray(best["point"], dtype=float)):
        names = ", ".join(parameters[j].name for j in invisible)
        return f"{names} {'is' if len(invisible) == 1 else 'are'} not visible at this point; try other starts"
    return None


def _polish(model: _Model, best: dict, parameters, jacobian_at, rounds: int = 3) -> None:
    """Gauss-Newton steps from the search's end, the parameters at a bound set on it and held: trust-region
    reflective stops short of a bound it approaches, and a step from there reaches the constrained optimum (for a
    linear model, exactly). A step is kept only when it lowers the cost; the search's own runs budget holds."""
    import numpy as np
    x = np.asarray(best["x"], dtype=float)
    ranges = np.array([p.range for p in parameters])
    for _ in range(rounds):
        _, r = model.cache[model.key(x)]
        J = jacobian_at(x) / ranges
        norms = np.linalg.norm(J, axis=0)
        gradient = J.T @ r
        sides = [_bound_side(p, float(u), float(g), float(c ** 2)) for p, u, g, c in zip(parameters, x, gradient, norms)]
        trial = x.copy()
        for j, side in enumerate(sides):
            if side:
                trial[j] = 0.0 if side < 0 else 1.0
        free = [j for j, side in enumerate(sides) if side == 0 and norms[j] > 0]
        if free:
            fixed_r = model.evaluate([trial])[0] if any(sides) else r
            Jf = J[:, free] / norms[free]
            step = np.linalg.lstsq(Jf, -fixed_r, rcond=None)[0] / norms[free] / ranges[free]
            trial[free] = np.clip(trial[free] + step, 0.0, 1.0)
        if model.key(trial) == model.key(x):
            return
        new = model.evaluate([trial])[0]
        if not float(new @ new) < float(r @ r):
            return
        x = trial
        best["x"] = x
        best["polished"] = best.get("polished", 0) + 1     # the start's own cost stays the search's


def _uncertainty(model: _Model, parameters, rows, x, active, jacobian_at, settings: dict, jac: dict) -> dict:
    """The linearized covariance, intervals and identifiability at the optimum ``x`` (scaled)."""
    import numpy as np
    from scipy import stats
    n, m = len(parameters), len(rows)
    names = [p.name for p in parameters]
    model_values, r = model.cache[model.key(x)]
    ranges = np.array([p.range for p in parameters])
    J = jacobian_at(x) / ranges                       # of r in the SI parameters
    norms = np.linalg.norm(J, axis=0)
    tau = max(NOT_DETERMINED, NOISE_FACTOR * jac["output_noise"] / jac["step"])
    out = {"covariance": [[None] * n for _ in range(n)], "correlation": [[None] * n for _ in range(n)],
           "singular_values": [], "not_determined": [], "strongly_correlated": [], "standard_error": [None] * n,
           "in_undetermined": set(), "side": [0] * n, "conditional_on": [], "scale": None, "quantile": None,
           "sigma": "absolute" if settings["absolute"] else "estimated",
           "identifiability": {"matrix": "the Jacobian in SI with unit-length columns", "ratio": None,
                               "threshold": tau, "output_noise": jac["output_noise"], "step": jac["step"],
                               "factor": NOISE_FACTOR, "floor": NOT_DETERMINED}}
    # the noise of a difference column, ε |y_i / σ_i| / h per row in the scaled coordinates: a column whose norm is
    # no larger is noise, whatever the singular values say (a large output offset hides an unused parameter)
    weights = np.array([model.data_scale if row.sigma_si is None else row.sigma_si for row in rows])
    floor = jac["output_noise"] * float(np.linalg.norm(model_values / weights)) / jac["step"]
    scaled_norms = norms * ranges
    out["identifiability"]["column_noise"] = floor
    out["invisible"] = [j for j in range(n) if not (norms[j] > 0 and scaled_norms[j] > COLUMN_NOISE_FACTOR * floor)]
    live = [j for j in range(n) if norms[j] > 0 and scaled_norms[j] > COLUMN_NOISE_FACTOR * floor]
    for j in range(n):
        if j not in live:                             # the data do not see it, or only the noise of its column
            out["in_undetermined"].add(names[j])
            out["not_determined"].append({"ratio": 0.0 if norms[j] == 0 else float(scaled_norms[j] / floor),
                                          "threshold": tau, "column_noise": floor, "scaled": {names[j]: 1.0},
                                          "si": {names[j]: 1.0}, "parameters": [names[j]]})
    if live:
        _, s, vt = np.linalg.svd(J[:, live] / norms[live], full_matrices=False)
        out["singular_values"] = [float(v) for v in s]
        out["identifiability"]["ratio"] = float(s[-1] / s[0])
        for k in np.flatnonzero(s < tau * s[0]):
            v = vt[k]
            v = v * (1.0 if v[np.argmax(np.abs(v))] >= 0 else -1.0)
            w = v / norms[live]
            w = w / np.linalg.norm(w)
            members = [names[live[j]] for j in range(len(live)) if abs(v[j]) > DIRECTION_WEIGHT]
            out["in_undetermined"].update(members)
            out["not_determined"].append({"ratio": float(s[k] / s[0]), "threshold": tau,
                                          "scaled": {names[live[j]]: float(v[j]) for j in range(len(live))},
                                          "si": {names[live[j]]: float(w[j]) for j in range(len(live))},
                                          "parameters": members})
    determined = [j for j in range(n) if names[j] not in out["in_undetermined"]]
    gradient = J.T @ r                                # of the cost, in SI: positive where it falls downward
    for j in range(n):
        side = _bound_side(parameters[j], float(x[j]), float(gradient[j]), float(norms[j] ** 2))
        out["side"][j] = side
    # a parameter outside an undetermined direction can still move with it, by a small weight: when moving along
    # the direction across the box shifts it by more than its standard error, its interval would be tight and wrong
    drift = _drift(parameters, x, out["not_determined"])
    trial = [j for j in range(n) if names[j] not in out["in_undetermined"] and out["side"][j] == 0]
    if drift and trial:
        provisional = _covariance(J, trial, norms, r, settings["absolute"])[0]
        for a, j in enumerate(trial):
            if drift.get(names[j], 0.0) > math.sqrt(provisional[a, a]):
                out["in_undetermined"].add(names[j])
    withheld = [j for j in range(n) if names[j] in out["in_undetermined"] or out["side"][j] != 0]
    free = [j for j in range(n) if j not in withheld]
    out["conditional_on"] = [names[j] for j in withheld]
    out["dof"] = m - len(free)
    if settings["absolute"]:
        out["quantile"] = float(stats.norm.ppf(0.5 + settings["level"] / 2))
    elif out["dof"] > 0:
        out["quantile"] = float(stats.t.ppf(0.5 + settings["level"] / 2, out["dof"]))
    chi_square = float(r @ r)
    dof = out["dof"]
    if settings["absolute"]:
        out["goodness_of_fit"] = {
            "dof": dof, "chi_square": chi_square,
            "reduced_chi_square": chi_square / dof if dof > 0 else None,
            "probability": float(stats.chi2.sf(chi_square, dof)) if dof > 0 else None,
            "residual_standard_deviation": None}
    else:
        out["goodness_of_fit"] = {"dof": dof, "chi_square": None, "reduced_chi_square": None, "probability": None,
                                  "residual_standard_deviation": model.data_scale * math.sqrt(chi_square / dof)
                                  if dof > 0 else None}
    if not free:
        return out
    cov, out["scale"] = _covariance(J, free, norms, r, settings["absolute"])
    if out["scale"] is not None:
        out["scale"] *= model.data_scale ** 2           # s^2 in the data's units (the covariance needs no change)
    # the Gauss-Newton step from the optimum, the parameters at a bound held: a search that stopped early leaves
    # a step that is not small against the standard errors
    step = np.linalg.lstsq(J[:, free] / norms[free], -r, rcond=None)[0] / norms[free]
    # a step is small when it is within 0.1 standard error, or within the difference step (the output-noise level):
    # with exact data every standard error is about 0
    allowed = [max(CONVERGED_STEP * math.sqrt(max(cov[a, a], 0.0)), jac["step"] * ranges[free[a]])
               for a in range(len(free))]
    worst = max(range(len(free)), key=lambda a: abs(step[a]) / allowed[a] if allowed[a] > 0 else 0.0)
    if abs(step[worst]) > allowed[worst] and cov[worst, worst] > 0:
        out["stopped_early"] = (f"the search stopped before the optimum: the Gauss-Newton step there is "
                                f"{abs(step[worst]) / math.sqrt(cov[worst, worst]):.3g} standard errors of "
                                f"{names[free[worst]]}")
    for a in range(len(free)):
        for b in range(len(free)):
            out["covariance"][free[a]][free[b]] = float(cov[a, b])
    for a in range(len(free)):
        out["standard_error"][free[a]] = math.sqrt(cov[a, a])
    for a in range(len(free)):
        for b in range(len(free)):
            sa, sb = out["standard_error"][free[a]], out["standard_error"][free[b]]
            rho = float(cov[a, b] / (sa * sb)) if sa > 0 and sb > 0 else None
            out["correlation"][free[a]][free[b]] = rho
            if a < b and rho is not None and abs(rho) > STRONG_CORRELATION:
                out["strongly_correlated"].append({"pair": [names[free[a]], names[free[b]]], "correlation": rho})
    return out


# -- the result -------------------------------------------------------------------------------------

@dataclass
class FitResult:
    """How the fit ended, each parameter with its uncertainty, and every run, as JSON data."""
    status: str
    message: str
    parameters: list[dict]
    covariance: list | None
    correlation: list | None
    singular_values: list
    not_determined: list
    strongly_correlated: list
    residuals: list[dict]
    cost: float | None
    level: float
    sigma: str
    dof: int | None
    scale: float | None
    quantile: float | None
    conditional_on: list
    jacobian: dict
    starts: list[dict]
    evaluations: int
    history: list[dict]
    timings: dict = field(compare=False)
    document: dict | None = field(default=None, repr=False)
    #: the ratio judged, its threshold and what the threshold came from
    identifiability: dict = field(default_factory=dict)
    #: dof, chi_square, reduced_chi_square and probability (sigma given) or residual_standard_deviation
    goodness_of_fit: dict | None = None
    #: "with an estimate at a bound the interval is not a 95 % one" (the fit's level), or None
    interval_warning: str | None = None

    @property
    def converged(self) -> bool:
        return self.status == "converged"

    def as_dict(self) -> dict:
        return {"format": FORMAT, "status": self.status, "message": self.message, "parameters": self.parameters,
                "covariance": self.covariance, "correlation": self.correlation,
                "singular_values": self.singular_values, "not_determined": self.not_determined,
                "strongly_correlated": self.strongly_correlated, "conditional_on": self.conditional_on,
                "residuals": self.residuals, "cost": self.cost, "level": self.level, "sigma": self.sigma,
                "dof": self.dof, "scale": self.scale, "quantile": self.quantile, "jacobian": self.jacobian,
                "identifiability": self.identifiability, "goodness_of_fit": self.goodness_of_fit,
                "interval_warning": self.interval_warning, "starts": self.starts, "evaluations": self.evaluations,
                "history": self.history, "timings": self.timings}

    def save(self, out) -> Path:
        """Write fit.json and, for a document model with an optimum, the fitted document as model.json."""
        from . import Document
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        (out / "fit.json").write_text(json.dumps(self.as_dict(), indent=2, allow_nan=False) + "\n", encoding="utf-8")
        if self.document is not None:
            Document.from_dict(self.document).save(out / "model.json")
        return out

    def report(self) -> str:
        j = self.jacobian
        lines = [f"fit {self.status} after {self.evaluations} run(s): {self.message}",
                 f"  finite differences: {j['scheme']}, step {j['step']:.3g} of each parameter's range "
                 f"({j['rule']}; output noise {j['output_noise']:.3g} from {j['noise_source']})"]
        for p in self.parameters:
            if p["value"] is None:
                continue
            unit = "" if p["unit"] == "1" else f" {p['unit']}"
            line = f"  {p['name']} = {p['value']:.10g}{unit}"
            if p["standard_error"] is not None:
                line += f" ± {p['standard_error']:.3g} (standard error)"
            if p["interval"] is not None:
                line += f", {self.level:.0%} interval [{p['interval'][0]:.10g}, {p['interval'][1]:.10g}]"
            if p["flags"]:
                line += f"; {'; '.join(p['flags'])}"
            lines.append(line)
        gof = self.goodness_of_fit
        if gof is not None and gof["reduced_chi_square"] is not None:
            lines.append(f"  goodness of fit: chi-square {gof['chi_square']:.6g} with {gof['dof']} degrees of freedom, "
                         f"reduced {gof['reduced_chi_square']:.4g}, probability {gof['probability']:.3g}")
            if gof["probability"] < MISFIT_PROBABILITY:
                lines.append(f"  {MISFIT_WORDS}")
        elif gof is not None and gof["residual_standard_deviation"] is not None:
            lines.append(f"  goodness of fit: residual standard deviation s = {gof['residual_standard_deviation']:.6g} "
                         f"with {gof['dof']} degrees of freedom")
        idf = self.identifiability
        if idf.get("ratio") is not None:
            lines.append(f"  identifiability: singular value ratio {idf['ratio']:.3g} of the unit-column Jacobian, "
                         f"threshold {idf['threshold']:.3g} (max({idf['floor']:g}, {idf['factor']} x output noise / "
                         f"step))")
        if self.interval_warning is not None:
            lines.append(f"  {self.interval_warning}")
        if self.conditional_on:
            lines.append(f"  the others' covariance is conditional on {', '.join(self.conditional_on)} held at the "
                         "fitted value")
        for d in self.not_determined:
            combo = " + ".join(f"{v:.3g} {k}" for k, v in d["scaled"].items())
            lines.append(f"  not determined by the data: {combo} (scaled; singular value ratio {d['ratio']:.2g})")
        for c in self.strongly_correlated:
            lines.append(f"  strongly correlated: {c['pair'][0]} and {c['pair'][1]} (rho = {c['correlation']:.6f})")
        if self.cost is not None:
            lines.append(f"  cost = {self.cost:.6g}, {len(self.residuals)} row(s), sigma {self.sigma}"
                         + (f", s^2 = {self.scale:.6g} with {self.dof} degrees of freedom" if self.scale is not None
                            else ""))
        if len(self.starts) > 1:
            for st in self.starts:
                cost = "-" if st["cost"] is None else f"{st['cost']:.6g}"
                lines.append(f"  start {st['start']}: {st['status']}, cost {cost}, {st['runs']} run(s)")
        return "\n".join(lines)


# -- the driver -------------------------------------------------------------------------------------

def fit(spec, model=None, workers=None, on_run=None) -> FitResult:
    """Fit the parameters ``spec`` describes to its data (a dict, or a JSON file whose ``model`` and data
    CSV are relative to it).

    ``model`` (a document dict, a ``Document``, a path or a callable ``f({name: SI float}) -> {result:
    number or list}``) replaces the spec's ``model``. Raises ``FitError`` (a ``DocumentError``) for a spec
    it cannot run, before any run, and for a data row whose result the first run does not hold as a
    scalar (at that run).

    ``workers``: None runs every point here; N runs each Jacobian's points (and every other run) in N
    worker processes (``simcase.run_points``), with the same result bit for bit as a serial run at one
    BLAS thread. A callable model is evaluated here and takes no workers."""
    import numpy as np
    from .optimization import OptimizationError, _starts
    from .points import check_workers
    began = time.perf_counter()
    try:
        workers = check_workers(workers)
    except DocumentError as exc:
        raise FitError("workers", str(exc).split(": ", 1)[-1]) from None
    spec, tree, function, max_nodes, base = _load(spec, model)
    if workers is not None and function is not None:
        raise FitError("workers", "a callable model is evaluated in this process; workers run document models only")
    parameters = _parameters(spec, tree)
    rows = _rows(spec, function is not None, base)
    settings = _settings(spec, parameters, rows)
    jac = _jacobian(spec, tree)
    try:
        starts = _starts(spec, len(parameters))
    except OptimizationError as exc:
        raise FitError(exc.spec_path, _words(exc)) from None
    first = [p.scaled(p.start) for p in parameters]
    points = [first] + (starts[2] if starts is not None else [])
    m = _Model(tree, function, parameters, rows, max_nodes, workers, settings["absolute"])
    m.on_run = on_run
    searches = []
    try:
        for i, u in enumerate(points):
            m.start = i
            found = _search(m, u, settings, jac)
            found["start"] = i
            found["point"] = [float(x) for x in u]
            searches.append(found)
            if found["status"] == "run_failed":
                break
        best = None
        candidates = [s for s in searches if s["x"] is not None]
        if candidates and not any(s["status"] == "run_failed" for s in searches):
            best = min(candidates, key=lambda s: (s["cost"], s["start"]))
        uncertainty = None
        if best is not None and best["status"] == "converged":
            def jacobian_at(x):
                key = m.key(x)
                if key not in best["jacobians"]:
                    pts, combine = _difference_points(np.asarray(x, dtype=float), jac["step"], jac["scheme"])
                    got = m.evaluate([x, *pts])
                    best["jacobians"][key] = combine(got[0], got[1:])
                return best["jacobians"][key]
            try:
                _polish(m, best, parameters, jacobian_at)
            except _Stop as stop:
                best["status"], best["message"] = stop.status, str(stop)
        if best is not None and best["status"] == "converged":
            uncertainty = _uncertainty(m, parameters, rows, best["x"], best["active"], jacobian_at, settings, jac)
            unseen = _unseen(m, parameters, best, uncertainty, jac)
            if unseen:
                uncertainty["stopped_early"] = unseen
            if uncertainty.get("stopped_early"):
                best["status"], best["message"] = "not_converged", uncertainty["stopped_early"]
                uncertainty = None
    finally:
        m.close()
    return _result(m, parameters, rows, settings, jac, searches, best, uncertainty, began)


def _result(m: _Model, parameters, rows, settings, jac, searches, best, unc, began) -> FitResult:
    failed = next((s for s in searches if s["status"] == "run_failed"), None)
    if failed is not None:
        status, message = "run_failed", (f"start {failed['start']}: " if len(searches) > 1 else "") + failed["message"]
    elif best is None:
        last = searches[-1]
        status, message = last["status"], last["message"]
    else:
        status = best["status"]
        message = (f"start {best['start']}: " if len(searches) > 1 else "") + best["message"]
        if status != "converged":
            message += "; no uncertainty is given for a fit that did not converge"
    out_params, residuals, document, cost = [], [], None, None
    warning = None
    if unc is not None:
        at_bound = any(side != 0 for side in unc["side"])
        if at_bound:
            warning = f"with an estimate at a bound the interval is not a {settings['level'] * 100:g} % one"
    x = best["x"] if best is not None and failed is None else None
    for j, p in enumerate(parameters):
        entry = {"name": p.name, "path": p.path, "unit": p.unit, "value": None, "value_si": None, "text": None,
                 "standard_error": None, "standard_error_si": None, "interval": None, "interval_si": None,
                 "at_bound": None, "conditional_on": [], "interval_warning": None, "interval_reaches": [],
                 "flags": []}
        if x is not None:
            si = p.si(float(x[j]))
            entry["value_si"] = float(si)
            entry["value"] = float(p.in_unit(si))
            entry["text"] = p.text(si) if p.path is not None else None
            if unc is not None:
                side = unc["side"][j]
                if side != 0:
                    entry["at_bound"] = "lower" if side < 0 else "upper"
                    entry["flags"].append(f"at the {entry['at_bound']} bound")
                if p.name in unc["in_undetermined"]:
                    entry["flags"].append("not determined")
                se = unc["standard_error"][j]
                if se is not None:
                    scale = float(p.per_si())
                    entry["standard_error_si"] = se
                    entry["standard_error"] = se * abs(scale)
                    if unc["quantile"] is not None:
                        half = unc["quantile"] * se
                        entry["interval_si"] = [float(si) - half, float(si) + half]
                        ends = sorted([entry["value"] - half * scale, entry["value"] + half * scale])
                        entry["interval"] = ends
                        entry["interval_warning"] = warning
                        for end, side_name, beyond in ((0, "lower", entry["interval_si"][0] < float(p.lower)),
                                                       (1, "upper", entry["interval_si"][1] > float(p.upper))):
                            if beyond and entry["at_bound"] is None:
                                entry["interval_reaches"].append(side_name)
                                entry["flags"].append(f"interval reaches the {side_name} bound")
                        if 2 * half > p.range:
                            entry["flags"].append("not determined within the bounds")
                for c in unc["strongly_correlated"]:
                    if p.name in c["pair"]:
                        other = c["pair"][1] if c["pair"][0] == p.name else c["pair"][0]
                        entry["flags"].append(f"strongly correlated with {other}")
                if se is not None and unc["conditional_on"]:
                    entry["conditional_on"] = list(unc["conditional_on"])
                    entry["flags"].append(f"conditional on {', '.join(unc['conditional_on'])}")
        out_params.append(entry)
    if x is not None:
        model_values, r = m.cache[m.key(x)]
        r = r * m.data_scale                             # in the data's units without sigma
        cost = float(0.5 * r @ r)
        for i, row in enumerate(rows):
            residuals.append({"name": row.name, "result": row.result, "unit": row.unit_si or "1",
                              "data": row.value_si, "sigma": row.sigma_si, "model": float(model_values[i]),
                              "residual": float(r[i])})
        if m.tree is not None:
            document = m.point(m.key(x))
    starts = [{"start": s["start"], "point": s["point"], "status": s["status"], "message": s["message"],
               "cost": s["cost"], "runs": s["runs"], "scipy": s["scipy"]} for s in searches]
    total = time.perf_counter() - began
    return FitResult(status, message, out_params,
                     None if unc is None else unc["covariance"], None if unc is None else unc["correlation"],
                     [] if unc is None else unc["singular_values"], [] if unc is None else unc["not_determined"],
                     [] if unc is None else unc["strongly_correlated"], residuals, cost, settings["level"],
                     "absolute" if settings["absolute"] else "estimated",
                     None if unc is None else unc["dof"], None if unc is None else unc["scale"],
                     None if unc is None else unc["quantile"], [] if unc is None else unc["conditional_on"],
                     dict(jac), starts, m.runs, m.history,
                     {"total_seconds": total, "run_seconds": m.run_seconds}, document,
                     {} if unc is None else unc["identifiability"], None if unc is None else unc["goodness_of_fit"], warning)


# -- the public helpers of a fit's checks and differences (the Studio page uses only these) -----------------

def fit_check(spec, model=None) -> dict:
    """The fit's own checks of ``spec`` (and its data file) without a run: ``{"rows": m, "parameters": [...]}``,
    each parameter with ``name``, ``path``, ``unit``, ``quantity``, ``lower``, ``upper`` (SI), ``range`` and the
    maps ``si(u)``, ``scaled(si)``, ``text(si)`` between the scaled box and the document; or ``FitError`` at its
    path, as ``fit`` would refuse it before any run."""
    from .optimization import OptimizationError, _starts
    spec, tree, _function, _nodes, base = _load(spec, model)
    parameters = _parameters(spec, tree)
    rows = _rows(spec, tree is None, base)
    _settings(spec, parameters, rows)
    _jacobian(spec, tree)
    try:
        _starts(spec, len(parameters))
    except OptimizationError as exc:
        raise FitError(exc.spec_path, _words(exc)) from None
    return {"rows": len(rows), "parameters": parameters}


def fit_parameter(tree: dict, path: str) -> dict | None:
    """A document leaf as a fit parameter: ``{"value": its text, "quantity": the quantity it is read as or None,
    "refusal": None or the DocumentError ``fit`` refuses the path with (a geometry value, a leaf the sweep
    refuses, a value without a known quantity; a FitError at ``parameters[0].path``)}``; ``None`` when the path
    holds no value. The bounds are not judged (the leaf's own value is both)."""
    from .optimization import tree_value
    from .uncertainty_analysis import UncertaintyError, _resolve
    try:
        value = tree_value(tree, path)
    except (KeyError, IndexError, TypeError, ValueError):
        return None
    text = value if isinstance(value, str) else repr(value)
    out = {"value": text, "quantity": None, "refusal": None}
    try:
        _parameters({"parameters": [{"name": "p", "path": path, "lower": text, "upper": text}]}, tree)
    except FitError as exc:
        if exc.spec_path.endswith(".path"):
            out["refusal"] = exc
    except DocumentError as exc:
        out["refusal"] = exc
    if out["refusal"] is None:
        try:
            out["quantity"] = _resolve(tree, path, "parameters[0].path")[1]
        except (UncertaintyError, DocumentError):
            pass
    return out


def fit_difference_points(x0, step: float, scheme: str):
    """``(points, combine, one_sided)`` of one Jacobian at the scaled point ``x0``, by the fit's own rule (SciPy's
    steps, at the bounds of the box [0, 1]): ``combine(f0, values)`` gives the columns; ``one_sided[j]`` says
    whether column j is a one-sided difference (always so for ``"forward"``)."""
    import numpy as np
    x0 = np.asarray(x0, dtype=float)
    points, combine = _difference_points(x0, step, scheme)
    if scheme == "forward":
        one_sided = np.ones(len(x0), dtype=bool)
    else:
        _h, one_sided = _steps(x0, np.full(len(x0), step), 1, "2-sided", np.zeros(len(x0)), np.ones(len(x0)))
    return points, combine, one_sided


def fit_read(summary: dict, result: str) -> tuple[float, str]:
    """``(value, unit)`` of a data row's ``result`` path in a run's summary, as the fit reads it."""
    return _read(summary, result, "result")
