# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Design optimization: document parameters as design variables, summary values as objectives.

    from simcase import optimize
    result = optimize({"model": "slab.json",
                       "variables": [{"name": "L", "path": "geometry.parameters.L.value",
                                      "lower": "1 mm", "upper": "50 mm", "start": "10 mm"}],
                       "objective": {"variable": "L", "goal": "minimize"},
                       "constraints": [{"result": "maximum_temperature", "upper": "350 K"}]})
    result.status, result.optimum["variables"]["L"], len(result.history)

Each evaluation is a sweep point (``simcase.sweep_point``): the model document with each variable's
leaf replaced by a quantity text in the unit its bounds are written in, read by the public reader
and run by ``simcase.run``. Objective and constraint values are read from the run's
``summary.json`` (a ``{value, unit}`` entry at a dotted path) or are a variable itself. The
variables are scaled to [0, 1] between their bounds, computed exactly in SI, so a model written
in mm and one written in m are optimized identically. scipy's COBYLA, SLSQP (finite differences)
or Nelder-Mead search the scaled box; none of them draws random numbers, and this module draws
none.

The result says how the search ended: ``converged``, ``not_converged`` (the evaluation budget was
spent, or scipy reported no success, for example when a remeshed objective is too noisy for a
finite-difference step), ``infeasible`` (no evaluated point meets the constraints) or
``run_failed`` (a run raised; the driver stops there and records the error, it never substitutes a
penalty value). A spec it cannot run is refused with ``OptimizationError`` before any run.

docs/packages/simcase/optimization.md has the rules.
"""

from __future__ import annotations

import copy
import json
import math
import tempfile
from dataclasses import dataclass, field
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
from typing import Any

from physmat import units

from .diagnostics import DocumentError

__all__ = ["optimize", "OptimizationResult", "OptimizationError", "METHODS", "STATUSES"]

#: the scipy methods the driver runs; each is in scipy >= 1.11 (simcase's floor) with bounds
METHODS = ("COBYLA", "SLSQP", "Nelder-Mead")
#: how a search ends
STATUSES = ("converged", "not_converged", "infeasible", "run_failed")
#: the evaluation budget when the spec gives none
MAX_EVALUATIONS = 100
#: the stopping tolerance in the scaled [0, 1] coordinates when the spec gives none
TOLERANCE = 1e-6
#: a constraint is met when its violation is at most this fraction of its bound's magnitude (1 for 0)
CONSTRAINT_TOLERANCE = 1e-9

#: the node limit (``run(max_nodes=)``) each design point of a region model runs under, unless the spec's
#: ``max_nodes`` gives another or null. A slab whose width shrinks far below the element size needs ever more
#: boundary vertices and Delaunay time per refinement round; the limit ends such a point with MeshLimitError.
MAX_NODES = 50_000

_SPEC_KEYS = {"model", "variables", "objective", "constraints", "method", "max_evaluations", "tolerance",
              "max_nodes"}
_VARIABLE_KEYS = {"name", "path", "lower", "upper", "start"}
_OBJECTIVE_KEYS = {"variable", "result", "target", "goal", "quantity"}
_CONSTRAINT_KEYS = {"result", "lower", "upper", "quantity"}
_GOALS = ("minimize", "maximize")


class OptimizationError(DocumentError):
    """A spec the driver cannot run, named by its path in the spec (``variables[0].upper``)."""

    def __init__(self, path: str, message: str):
        super().__init__(f"{path}: {message}" if path else message)
        self.spec_path = path


class _Stop(Exception):
    """Ends the scipy search from inside the objective: a failed run or a spent budget."""

    def __init__(self, status: str, message: str):
        super().__init__(message)
        self.status = status


# -- the spec ---------------------------------------------------------------------------------------

def _require(value, kind, path: str, what: str):
    if not isinstance(value, kind) or isinstance(value, bool) and kind is not bool:
        raise OptimizationError(path, f"must be {what}")
    return value


def _keys(entry: dict, allowed: set, path: str) -> None:
    unknown = sorted(set(entry) - allowed)
    if unknown:
        raise OptimizationError(path, f"has unknown keys {unknown}; it takes {sorted(allowed)}")


@dataclass
class _Variable:
    name: str
    path: str
    quantity: str
    unit: str            # the unit the bounds are written in: each point is written in it
    lower: Fraction      # SI, exact
    upper: Fraction
    start: Fraction
    lower_number: Fraction   # in ``unit``, exact
    upper_number: Fraction

    def si(self, u: float) -> Fraction:
        return self.lower + Fraction(u) * (self.upper - self.lower)

    def scaled(self, si: Fraction) -> float:
        return float((si - self.lower) / (self.upper - self.lower))

    def text(self, si: Fraction) -> str:
        """The shortest quantity text in ``unit`` that the reader reads as float(si)."""
        in_unit = self.lower_number + (si - self.lower) * (self.upper_number - self.lower_number) / (
            self.upper - self.lower)
        text = shortest_text(in_unit, self.unit, self.quantity, float(si))
        if text is None:
            raise OptimizationError(f"variables.{self.name}", f"no text in {self.unit} reads back as {float(si)!r}")
        return text


def shortest_text(in_unit: Fraction, unit: str, quantity: str, target: float) -> str | None:
    """The shortest decimal text of ``in_unit`` (a number in ``unit``) that the reader reads as the SI
    float ``target``, or None. Shared by the optimizer and the uncertainty driver."""
    for digits in range(1, 40):
        with localcontext() as context:
            context.prec = digits
            number = +Decimal(in_unit.numerator) / Decimal(in_unit.denominator)
        text = f"{_decimal_text(number)} {unit}"
        read = units.convert(text, quantity)
        if read.ok and read.value == target:
            return text
    return None


def _decimal_text(d: Decimal) -> str:
    text = format(d.normalize(), "f") if -7 <= d.adjusted() <= 15 else format(d.normalize(), "e")
    return "0" if text in ("-0", "0E+0") else text.replace("E", "e").replace("e+", "e")


def _quantity_of(tree: dict, path: str) -> str:
    """The registry quantity a sweepable leaf is read as."""
    keys = path.split(".")
    if keys[0] == "geometry" and len(keys) > 1:
        return "length"
    from .registry import kind_of_type
    from .slots import table_for
    entry = tree.get("physics", {}).get(keys[1]) if len(keys) > 2 else None
    kind = kind_of_type(entry.get("type")) if isinstance(entry, dict) and isinstance(entry.get("type"), str) else None
    if kind is None or kind.slots is None:
        raise OptimizationError("", f"{path}: its physics kind reads no format 0.3 slots, so its quantity is unknown")
    found = table_for(kind).match(keys, tree)
    if len(found) != 1 or not found[0].get("quantity"):
        raise OptimizationError("", f"{path} is not one quantity of its physics kind")
    return found[0]["quantity"]


def _convert(text, quantity: str, path: str) -> units.Conversion:
    if not isinstance(text, str):
        raise OptimizationError(path, f"must be a quantity text such as \"10 mm\"; got {text!r}")
    read = units.convert(text, quantity, path=path)
    if not read.ok:
        raise OptimizationError(path, f"{read.error.message} ({read.error.code})")
    if not math.isfinite(read.value):
        raise OptimizationError(path, f"{text!r} is not finite")
    return read


def _variables(spec: dict, tree: dict) -> list[_Variable]:
    from .sweep import sweep_point
    entries = _require(spec.get("variables"), list, "variables", "a non-empty list of variables")
    if not entries:
        raise OptimizationError("variables", "must name at least one variable")
    out, names = [], set()
    for i, entry in enumerate(entries):
        where = f"variables[{i}]"
        _require(entry, dict, where, "an object")
        _keys(entry, _VARIABLE_KEYS, where)
        name = _require(entry.get("name"), str, f"{where}.name", "a name")
        if name in names:
            raise OptimizationError(f"{where}.name", f"repeats the variable name {name!r}")
        names.add(name)
        path = _require(entry.get("path"), str, f"{where}.path", "a dotted document path")
        for bound in ("lower", "upper"):
            if bound not in entry:
                raise OptimizationError(f"{where}.{bound}", "is missing: every variable needs both bounds")
        if path.split(".")[0] == "materials":
            # sweep_point takes material properties (for the uncertainty driver); the optimizer does not, as
            # before: its variables are geometry parameters and physics quantities
            raise OptimizationError(f"{where}.path", f"only a geometry parameter or a physics quantity can be "
                                                     f"swept; {path!r} is neither")
        try:
            current = tree_value(tree, path)
        except (KeyError, IndexError, TypeError, ValueError):
            raise OptimizationError(f"{where}.path", f"{path!r} names nothing in the model") from None
        try:
            sweep_point(tree, path, current, check=False)
        except DocumentError as exc:
            raise OptimizationError(f"{where}.path", str(exc)) from None
        quantity = _quantity_of(tree, path)
        lower = _convert(entry["lower"], quantity, f"{where}.lower")
        upper = _convert(entry["upper"], quantity, f"{where}.upper")
        if lower.unit_text != upper.unit_text:
            raise OptimizationError(f"{where}.upper", f"is written in {upper.unit_text!r}, the lower bound in "
                                                      f"{lower.unit_text!r}; write both bounds in one unit")
        if not lower.exact < upper.exact:
            raise OptimizationError(where, f"lower {entry['lower']!r} must be below upper {entry['upper']!r}")
        start_text = entry.get("start", current)
        start = _convert(start_text if isinstance(start_text, str) else str(start_text), quantity, f"{where}.start")
        if not lower.exact <= start.exact <= upper.exact:
            raise OptimizationError(f"{where}.start", f"{start_text!r} is outside [{entry['lower']}, {entry['upper']}]")
        out.append(_Variable(name, path, quantity, lower.unit_text, lower.exact, upper.exact, start.exact,
                             units.exact_number(lower.number_text), units.exact_number(upper.number_text)))
    return out


def tree_value(tree: dict, path: str):
    """The authored leaf at a dotted path (a name or an index per segment)."""
    node: Any = tree
    for key in path.split("."):
        node = node[int(key)] if isinstance(node, list) else node[key]
    return node


@dataclass
class _Measure:
    label: str
    variable: str | None
    result: str | None
    quantity: str | None
    lower: float | None = None
    upper: float | None = None
    target: float | None = None
    texts: dict = field(default_factory=dict)


def _objective(spec: dict, variables: list[_Variable]) -> tuple[_Measure, str]:
    entry = _require(spec.get("objective"), dict, "objective", "an object")
    _keys(entry, _OBJECTIVE_KEYS, "objective")
    goal = entry.get("goal", "minimize")
    if goal not in _GOALS:
        raise OptimizationError("objective.goal", f"{goal!r} is not one of {list(_GOALS)}")
    if ("variable" in entry) == ("result" in entry):
        raise OptimizationError("objective", "names exactly one of 'variable' or 'result'")
    if "variable" in entry:
        if "target" in entry:
            raise OptimizationError("objective.target", "applies to a result objective only")
        names = [v.name for v in variables]
        if entry["variable"] not in names:
            raise OptimizationError("objective.variable", f"{entry['variable']!r} is not one of {names}")
        return _Measure("objective", entry["variable"], None, None), goal
    result = _require(entry["result"], str, "objective.result", "a dotted path of summary.json")
    measure = _Measure("objective", None, result, entry.get("quantity"))
    if "target" in entry:
        measure.texts["target"] = _require(entry["target"], str, "objective.target", "a quantity text")
        if goal != "minimize":
            raise OptimizationError("objective.goal", "a target objective minimizes the squared miss; give no goal")
    return measure, goal


def _constraints(spec: dict) -> list[_Measure]:
    entries = spec.get("constraints", [])
    _require(entries, list, "constraints", "a list")
    out = []
    for i, entry in enumerate(entries):
        where = f"constraints[{i}]"
        _require(entry, dict, where, "an object")
        _keys(entry, _CONSTRAINT_KEYS, where)
        result = _require(entry.get("result"), str, f"{where}.result", "a dotted path of summary.json")
        if "lower" not in entry and "upper" not in entry:
            raise OptimizationError(where, "needs a 'lower' or an 'upper' bound")
        measure = _Measure(where, None, result, entry.get("quantity"))
        for bound in ("lower", "upper"):
            if bound in entry:
                measure.texts[bound] = _require(entry[bound], str, f"{where}.{bound}", "a quantity text")
        out.append(measure)
    return out


def _bind(measure: _Measure, unit: str, where: str) -> None:
    """Convert a measure's bound and target texts into the SI unit its result is recorded in."""
    if not measure.texts:
        return
    candidates = [measure.quantity] if measure.quantity else _quantities_for(unit, measure.result)
    for key, text in measure.texts.items():
        values = set()
        for quantity in candidates:
            read = units.convert(text, quantity)
            if read.ok and units.quantity(quantity).unit == unit:
                values.add(read.value)
        if not values:
            raise OptimizationError(f"{where}.{key}", f"{text!r} is not a quantity in {unit!r}, the unit "
                                                      f"{measure.result!r} is recorded in")
        if len(values) > 1:
            raise OptimizationError(f"{where}.{key}", f"{text!r} reads as more than one value in {unit!r} "
                                                      f"(an offset unit); name the quantity with 'quantity'")
        setattr(measure, key, values.pop())


def _quantities_for(unit: str, path: str) -> list[str]:
    """Registry quantities whose SI unit is ``unit``, the one the path's last name contains first."""
    matching = [n for n in units.names() if units.quantity(n).unit == unit]
    last = path.split(".")[-1]
    named = [n for n in matching if n in last]
    return named or matching


# -- reading results --------------------------------------------------------------------------------

def _scalar(summary: dict, path: str, where: str) -> tuple[float, str]:
    node: Any = summary
    for key in path.split("."):
        if not isinstance(node, dict) or key not in node:
            raise OptimizationError(where, f"{path!r} is not in the run's summary.json")
        node = node[key]
    if isinstance(node, dict) and set(node) >= {"value", "unit"}:
        value, unit = node["value"], node["unit"]
    elif isinstance(node, (int, float)) and not isinstance(node, bool):
        value, unit = node, "1"
    else:
        raise OptimizationError(where, f"{path!r} is not one scalar value with its unit; it is a "
                                       f"{type(node).__name__}")
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not isinstance(unit, str):
        raise OptimizationError(where, f"{path!r} is not one scalar value with its unit")
    return float(value), unit


def _run_point(point: dict, max_nodes: int | None = MAX_NODES) -> dict:
    """Read and run one design point; its summary.json as data. A region model runs under the node
    limit ``max_nodes`` (None: none); ``run`` takes mesh limits for region documents only."""
    from . import Document, run
    from .mesh_limits import _is_region_document
    limits = {} if max_nodes is None or not _is_region_document(point) else {"max_nodes": max_nodes}
    result = run(Document.from_dict(point), verbose=False, **limits)
    with tempfile.TemporaryDirectory() as folder:
        out = Path(folder) / "run"
        result.save(out)
        return json.loads((out / "summary.json").read_text(encoding="utf-8"))


# -- the result ------------------------------------------------------------------------------------

@dataclass
class OptimizationResult:
    """How the search ended, the optimum and every evaluation, as JSON data."""
    status: str
    message: str
    method: str
    goal: str
    optimum: dict | None
    history: list[dict]
    scipy: dict
    model: dict = field(repr=False, default_factory=dict)

    @property
    def evaluations(self) -> int:
        return len(self.history)

    @property
    def converged(self) -> bool:
        return self.status == "converged"

    def as_dict(self) -> dict:
        return {"status": self.status, "message": self.message, "method": self.method, "goal": self.goal,
                "evaluations": self.evaluations, "optimum": self.optimum, "history": self.history,
                "scipy": self.scipy}

    def save(self, out) -> Path:
        """Write optimization.json and, when there is an optimum, its document as model.json."""
        from . import Document
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        (out / "optimization.json").write_text(json.dumps(self.as_dict(), indent=2, allow_nan=False) + "\n",
                                               encoding="utf-8")
        if self.optimum is not None:
            Document.from_dict(self.optimum["document"]).save(out / "model.json")
        return out

    def report(self) -> str:
        lines = [f"optimization {self.status} after {self.evaluations} evaluation(s) ({self.method}, "
                 f"{self.goal}): {self.message}"]
        if self.optimum is not None:
            for name, text in self.optimum["texts"].items():
                lines.append(f"  {name} = {text}")
            if self.optimum.get("objective") is not None:
                lines.append(f"  objective = {self.optimum['objective']!r}")
            for label, value in self.optimum.get("constraints", {}).items():
                lines.append(f"  {label} = {value!r}")
        failed = [h for h in self.history if h["status"] == "failed"]
        for h in failed:
            lines.append(f"  evaluation {h['index']} failed: {h['error']}")
        return "\n".join(lines)


# -- the driver -------------------------------------------------------------------------------------

def _load(spec, model) -> tuple[dict, dict]:
    base = None
    if isinstance(spec, (str, Path)):
        path = Path(spec)
        try:
            spec = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:                 # not JSON, or not UTF-8
            raise OptimizationError("", f"cannot read the spec {str(path)!r}: {exc}") from None
        base = path.parent
    _require(spec, dict, "", "an object (the spec)")
    _keys(spec, _SPEC_KEYS, "spec")
    if model is None:
        if "model" not in spec:
            raise OptimizationError("model", "is missing: name the model document")
        model = spec["model"]
        if isinstance(model, str) and base is not None:
            model = base / model
    elif "model" in spec:
        raise OptimizationError("model", "is given twice: in the spec and as an argument")
    if isinstance(model, (str, Path)):
        try:
            model = json.loads(Path(model).read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:                 # not JSON, or not UTF-8
            raise OptimizationError("model", f"cannot read {str(model)!r}: {exc}") from None
    if hasattr(model, "data") and not isinstance(model, dict):
        model = model.data
    _require(model, dict, "model", "a document (an object)")
    return spec, copy.deepcopy(model)


def optimize(spec, model=None) -> OptimizationResult:
    """Run the optimization ``spec`` describes (a dict, or a JSON file whose ``model`` is relative to it).

    ``model`` (a document dict, a ``Document`` or a path) replaces the spec's ``model``. Raises
    ``OptimizationError`` (a ``DocumentError``) for a spec it cannot run, before any run, and for
    an objective or constraint path that the first run's summary does not hold as a scalar."""
    import numpy as np
    from scipy import optimize as scipy_optimize
    from .sweep import sweep_point

    spec, tree = _load(spec, model)
    method = spec.get("method", "COBYLA")
    if method not in METHODS:
        raise OptimizationError("method", f"{method!r} is not one of {list(METHODS)}")
    budget = spec.get("max_evaluations", MAX_EVALUATIONS)
    if not isinstance(budget, int) or isinstance(budget, bool) or budget < 1:
        raise OptimizationError("max_evaluations", "must be a positive integer")
    tolerance = spec.get("tolerance", TOLERANCE)
    if isinstance(tolerance, bool) or not isinstance(tolerance, (int, float)) or not 0 < tolerance < 1:
        raise OptimizationError("tolerance", "must be a number between 0 and 1 (in scaled coordinates)")
    max_nodes = spec.get("max_nodes", MAX_NODES)
    if max_nodes is not None and (isinstance(max_nodes, bool) or not isinstance(max_nodes, int) or max_nodes < 1):
        raise OptimizationError("max_nodes", "must be a positive integer, or null for no node limit")
    variables = _variables(spec, tree)
    objective, goal = _objective(spec, variables)
    constraints = _constraints(spec)
    if method == "Nelder-Mead" and constraints:
        raise OptimizationError("method", "Nelder-Mead takes no constraints; use COBYLA or SLSQP")
    sign = -1.0 if goal == "maximize" else 1.0
    history: list[dict] = []
    cache: dict[tuple, dict] = {}
    bound = [False]

    def evaluate(u) -> dict:
        key = tuple(float(x) for x in np.clip(np.asarray(u, dtype=float), 0.0, 1.0))
        if key in cache:
            return cache[key]
        if len(history) >= budget:
            raise _Stop("not_converged", f"the evaluation budget of {budget} runs was spent")
        si = [v.si(x) for v, x in zip(variables, key)]
        texts = {v.name: v.text(s) for v, s in zip(variables, si)}
        point = tree
        for v in variables:
            point = sweep_point(point, v.path, texts[v.name], check=False)
        record = {"index": len(history), "scaled": list(key), "variables": {v.name: float(s) for v, s in
                                                                            zip(variables, si)},
                  "texts": texts, "objective": None, "constraints": {}, "feasible": None, "status": "ok",
                  "error": None}
        history.append(record)
        try:
            summary = _run_point(point, max_nodes)
        except Exception as exc:                       # noqa: BLE001 - recorded and reported, never hidden
            record["status"], record["error"] = "failed", f"{type(exc).__name__}: {exc}"
            raise _Stop("run_failed", f"evaluation {record['index']} failed: {record['error']}") from exc
        if not bound[0]:
            for m in [objective, *constraints]:
                if m.result is not None:
                    _scalar(summary, m.result, m.label)
                    _bind(m, _scalar(summary, m.result, m.label)[1], m.label)
            bound[0] = True
        if objective.variable is not None:
            value = record["variables"][objective.variable]
        else:
            value, _ = _scalar(summary, objective.result, "objective")
        record["result_objective"] = value
        if objective.target is not None:
            scale = abs(objective.target) if objective.target != 0 else 1.0
            record["objective"] = ((value - objective.target) / scale) ** 2
        else:
            record["objective"] = value
        feasible = True
        for c in constraints:
            v, _ = _scalar(summary, c.result, c.label)
            record["constraints"][c.label] = v
            for limit, over in ((c.upper, lambda v, b: v - b), (c.lower, lambda v, b: b - v)):
                if limit is not None and over(v, limit) > CONSTRAINT_TOLERANCE * max(abs(limit), 1.0):
                    feasible = False
        record["feasible"] = feasible
        cache[key] = record
        return record

    def fun(u):
        return sign * evaluate(u)["objective"]

    def constraint_functions():
        # which bounds a constraint has is known from the spec; their values in the result's unit are
        # bound at the first run (``_bind``), so each function reads its limit when it is called
        out = []
        for c in constraints:
            for side, direction in (("upper", -1.0), ("lower", 1.0)):
                if side not in c.texts:
                    continue

                def g(u, c=c, side=side, direction=direction):
                    value = evaluate(u)["constraints"][c.label]
                    limit = getattr(c, side)
                    return direction * (value - limit) / max(abs(limit), 1.0)
                out.append({"type": "ineq", "fun": g})
        return out

    start = np.array([v.scaled(v.start) for v in variables])
    bounds = [(0.0, 1.0)] * len(variables)
    # the run budget is counted here (``evaluate`` stops at it); scipy's own limits, which also count
    # repeated points the cache answers, are set well above it so that they do not end the search first
    calls = max(1000, 10 * budget)
    if method == "COBYLA":
        options = {"maxiter": calls, "rhobeg": 0.25, "tol": tolerance}
        kwargs = {"constraints": constraint_functions(), "options": options, "bounds": bounds}
    elif method == "SLSQP":
        kwargs = {"constraints": constraint_functions(), "bounds": bounds,
                  "options": {"maxiter": calls, "ftol": tolerance * 1e-4}}
    else:
        kwargs = {"bounds": bounds, "options": {"maxfev": calls, "maxiter": calls, "xatol": tolerance,
                                                "fatol": tolerance * 1e-4}}
    stopped = None
    scipy_info = {"success": None, "status": None, "message": None, "nit": None}
    try:
        found = scipy_optimize.minimize(fun, start, method=method, **kwargs)
        scipy_info = {"success": bool(found.success), "status": int(found.status), "message": str(found.message),
                      "nit": int(getattr(found, "nit", 0) or 0)}
    except _Stop as stop:
        stopped = stop

    feasible = [h for h in history if h["status"] == "ok" and h["feasible"]]
    best = min(feasible, key=lambda h: (sign * h["objective"], h["index"])) if feasible else None
    if stopped is not None:
        status, message = stopped.status, str(stopped)
    elif best is None:
        status, message = "infeasible", "no evaluated point meets the constraints"
    elif not scipy_info["success"]:
        status, message = "not_converged", f"scipy {method}: {scipy_info['message']}"
    else:
        status, message = "converged", f"scipy {method}: {scipy_info['message']}"
    optimum = None
    if best is not None:
        point = tree
        for v in variables:
            point = sweep_point(point, v.path, best["texts"][v.name], check=False)
        optimum = {"index": best["index"], "variables": dict(best["variables"]), "texts": dict(best["texts"]),
                   "objective": best.get("result_objective"), "constraints": dict(best["constraints"]),
                   "document": point}
    return OptimizationResult(status, message, method, goal, optimum, history, scipy_info, model=tree)
