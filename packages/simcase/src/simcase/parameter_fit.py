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
import hashlib
import json
import math
import re
import time
from dataclasses import dataclass, field
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from typing import Any, Callable

from physmat import units

from .diagnostics import DocumentError

__all__ = ["fit", "FitResult", "FitError", "fit_check", "fit_parameter", "fit_difference_points", "fit_read",
           "SCHEMES", "STATUSES", "FORMAT"]

FORMAT = "simcase-fit-v1"
#: the result format of a fit to several curves, or with points left out
FORMAT_V2 = "simcase-fit-v2"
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
#: at the optimum, the step of parameter j is h x max(|value_j|, VALUE_STEP_FLOOR x range_j) in SI (amendment 5,
#: section 3): relative to the value, not to the bounds
VALUE_STEP_FLOOR = 1e-3
#: the chi-square probe (amendment 5, section 2; 5a): a move of PROBE_T predicted standard deviations along each
#: weakest direction must raise chi^2 by at least its prediction / PROBE_FACTOR; at least PROBE_MIN_STEPS steps long
PROBE_T = 2.0
PROBE_FACTOR = 4.0
PROBE_MIN_STEPS = 10.0
#: a rise below PROBE_NOISE x (output noise x |model / w|)^2 counts as no rise
PROBE_NOISE = 100.0
#: (post hoc, addendum 5c) a move whose predicted rise is below PROBE_LIFT x that floor is lengthened to it
PROBE_LIFT = 100.0
#: with sigma given, a chi-square probability below this puts MISFIT_WORDS in the report
MISFIT_PROBABILITY = 0.01
MISFIT_WORDS = "the residuals are larger than sigma explains; the intervals assume that the model is right"
#: with sigma given, a chi-square probability above this puts TOO_GOOD_WORDS in the report
TOO_GOOD_PROBABILITY = 0.9999
TOO_GOOD_WORDS = ("the residuals are far smaller than sigma says (probability {p:.6g}): check sigma; a decimal comma "
                  "in a CSV field splits a number into value and sigma")
#: the fewest rows a curve needs for the runs test on its residual signs, and for the explained fraction
RUNS_ROWS = 10
EXPLAINED_ROWS = 3
#: the words after a misfit flag of the residuals' order or size (with sigma or without)
MISFIT_TAIL = "a local minimum or a wrong model; try other starts"
#: the float64 machine epsilon: a callable's output noise, and the floor of every noise level
EPS = 2.220446049250313e-16
#: the largest step, in the scaled coordinates
MAX_STEP = 0.1
#: the largest output noise the spec may state
MAX_NOISE = 0.1
#: ftol, xtol and gtol of least_squares when the spec gives none
TOLERANCE = 1e-8
#: a curve whose effective degrees of freedom are below this takes the pooled noise scale (no sigma)
POOLED_DOF = 3
#: with two curves or more, a parameter a curve is linear in gets the secant over this fraction of its range
LINEAR_STEP = 0.1
#: a second difference within this many times the output noise of the three runs' outputs counts as linear
LINEAR_FACTOR = 64
#: the relative rounding allowed when a curve's effective dof is compared with POOLED_DOF (3 computed as 2.9999...)
DOF_ROUNDING = 1e-9
#: the flag of a parameter that the curves together determine and no curve alone does
JOINT_FLAG = "determined only by the curves together"


#: a parameter one curve determines is named at that curve when the other curves check it only to a standard error
#: more than this many times larger (amendment 6, as changed by 6a)
ONE_CURVE_FACTOR = 10.0


def one_curve_flag(curve: str, name: str, factor: float | None = None) -> str:
    """The flag of a parameter that one curve alone determines and the other curves check only to a standard error
    ``factor`` times larger; None (or infinite) when they do not check it at all."""
    if factor is None or not math.isfinite(factor):
        return f"only curve '{curve}' determines {name}; nothing else in these data checks it"
    return (f"only curve '{curve}' determines {name} well; the other curves check it only to a standard error "
            f"{float(f'{factor:.2g}'):g} times larger")


def _flag_scale(model: "_Model", Jf, r, rows, tau: float, fallback: float) -> float:
    """A curve's noise scale for the one-curve factor only, without sigma (fit amendment 6c, R1): its rows' residuals
    projected off its own Jacobian columns, SSR / (n - rank), so that another curve's error in the shared parameters
    does not inflate it; the fit's scale when n - rank <= 0. The intervals keep the fit's scales."""
    ssr, n, rank = _own_fit(model, Jf, r, rows, tau)
    return ssr / (n - rank) if n > rank and ssr > 0 else fallback


def _split_standard_error(X, j: int, rows, tau: float) -> float:
    """SE of parameter j from the other curves (amendment 6a): the rows ``rows`` take their own copy of j, every other
    row keeps j, every other parameter is shared; j's standard error from that split information with amendment 5e's
    truncation, or inf when j is then not determined. X: the noise-scaled Jacobian (rows / their noise SD)."""
    import numpy as np
    Xs = np.hstack([X, np.zeros((X.shape[0], 1))])
    Xs[rows, -1] = X[rows, j]
    Xs[rows, j] = 0.0
    norms = np.linalg.norm(Xs, axis=0)
    if norms[j] == 0:
        return math.inf
    cols = [k for k in range(Xs.shape[1]) if norms[k] > 0]
    A, _, dropped = _truncated(Xs[:, cols] / norms[cols], tau)
    a = cols.index(j)
    if dropped.size and float(np.max(np.abs(dropped[:, a]))) > DIRECTION_WEIGHT:
        return math.inf
    return float(math.sqrt(A[a, a]) / norms[j])


def _own_standard_error(X, j: int, rows, takes, tau: float) -> float:
    """SE of parameter j from one curve's rows alone, over the parameters it takes, with amendment 5e's truncation."""
    import numpy as np
    cols = [k for k in takes if np.linalg.norm(X[rows, k]) > 0]
    Xc = X[rows][:, cols]
    norms = np.linalg.norm(Xc, axis=0)
    A, _, _ = _truncated(Xc / norms, tau)
    a = cols.index(j)
    return float(math.sqrt(A[a, a]) / norms[a])


#: the warning of a row that another curve of the same document holds with the same result, value, unit and sigma
REPEATED_ROWS = "W-FIT-REPEATED-ROWS"
#: the longest reason a left-out point may give
MAX_REASON = 200
#: the curve name of the current form (model and data) in a simcase-fit-v2 result
DATA_CURVE = "data"
#: the code of a fit that strict ends at a run with an unacknowledged warning
STRICT_CODE = "E-FIT-STRICT"
#: the warning of a curve whose residuals are correlated in row order (Durbin-Watson, the fit's own null; registration
#: and amendment 1 of the correlated-residuals study)
SERIAL_CODE = "W-FIT-CORRELATED"
#: the fewest rows and effective degrees of freedom of a curve the test is made on
SERIAL_ROWS = 10
SERIAL_DOF = 5.0
#: a curve whose residuals' RMS is at most this many times its output noise (eps |y_model|, RMS) is not tested
SERIAL_FLOOR = 10.0
#: above this many rows in all the probability comes from the moments of d (a beta law on [0, 4]), not Imhof's integral
SERIAL_EXACT_ROWS = 2000
#: the absolute error Imhof's integral must reach, or the probability is not given
SERIAL_ERROR = 1e-6
#: the mark of each interval when a curve is flagged
CORRELATED_WARNING = "too narrow if the residuals are correlated (W-FIT-CORRELATED)"
#: the sentence of a flagged curve (amendment 1, item 8: both causes; no claim that it is the noise)
SERIAL_WORDS = ("the residuals{of} are correlated in row order (Durbin–Watson d = {d:.3g}, lag-1 correlation about "
                "{phi:.2g}, p = {p:.2g}): either the noise is correlated or the model misses a smooth trend in the "
                "data; the intervals assume independent residuals and a right model, and are too narrow then")
#: said beside every tested curve (amendment 1, item 3)
SERIAL_TAIL_WORDS = ("only positive correlation is tested; negative correlation would make the intervals too wide, "
                     "not too narrow")
#: a document fit's words on what its interval leaves out
INTERVAL_NOTE = ("the interval counts the data's noise only; mesh and time-step error are not in it; fit again on a "
                 "finer mesh (and with a smaller time step) and compare")

_SPEC_KEYS = {"model", "parameters", "data", "level", "absolute_sigma", "jacobian", "starts", "max_evaluations",
              "tolerance", "max_nodes", "curves", "left_out", "accept"}
#: the fit's own warning codes, which accept ({code: reason}) acknowledges (fit amendment 6c)
FIT_WARNINGS = (SERIAL_CODE, REPEATED_ROWS)
_CURVE_KEYS = {"name", "model", "case", "data", "sigma", "weight", "parameters", "left_out", "accept"}
_LEFT_KEYS = {"row", "reason"}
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
        #: a strict fit's finished result (``E-FIT-STRICT``: the fit ran to its end, then refused), else None
        self.result = None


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
    several = "curves" in spec
    if several and "data" in spec:
        raise FitError("curves", "is given beside data: give each curve its own data, or use model and data "
                                 "without curves")
    if model is None:
        if "model" not in spec and not several:
            raise FitError("model", "is missing: name the model document")
        model = spec.get("model")
        if isinstance(model, str) and base is not None:
            model = base / model
    elif "model" in spec:
        raise FitError("model", "is given twice: in the spec and as an argument")
    max_nodes = spec.get("max_nodes", MAX_NODES)
    if max_nodes is not None and (isinstance(max_nodes, bool) or not isinstance(max_nodes, int) or max_nodes < 1):
        raise FitError("max_nodes", "must be a positive integer, or null for no node limit")
    if model is None:
        return spec, None, None, max_nodes, base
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
    #: a dimensionless document leaf: written into the document as a bare number, not a text
    bare: bool = False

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

    def text(self, si: Fraction):
        from .optimization import shortest_text
        if self.bare:
            return float(si)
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


_DIMENSIONLESS = "is dimensionless, so its value is a bare JSON number"


def _bound(value, quantity: str, path: str):
    """A bound or start as ``units.convert`` reads it. A dimensionless quantity (a Poisson ratio) takes a bare number
    or a numeric string ("0.1"), read as the same number; a quantity text for any other quantity."""
    from .optimization import OptimizationError, _convert
    if isinstance(value, bool):
        raise OptimizationError(path, f"must be a number or a quantity text; got {value!r}")
    if isinstance(value, (int, float)):
        if not math.isfinite(value):
            raise OptimizationError(path, f"{value!r} is not finite")
        read = units.convert(value, quantity, path=path)
        if not read.ok:
            raise OptimizationError(path, f"{read.error.message} ({read.error.code})")
        return read
    try:
        return _convert(value, quantity, path)
    except OptimizationError as exc:
        if not isinstance(value, str) or _DIMENSIONLESS not in str(exc):
            raise
    text = value.strip()
    if "_" in text:
        raise OptimizationError(path, f"{value!r}: a number with an underscore is refused")
    try:
        number = float(text)
    except ValueError:
        raise OptimizationError(path, f"{value!r} is not a number") from None
    if not math.isfinite(number):
        raise OptimizationError(path, f"{value!r} is not finite")
    read = units.convert(number, quantity, path=path)
    if not read.ok:
        raise OptimizationError(path, f"{read.error.message} ({read.error.code})")
    return read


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
            lower = _bound(entry["lower"], quantity, f"{where}.lower")
            upper = _bound(entry["upper"], quantity, f"{where}.upper")
            if lower.unit_text != upper.unit_text:
                raise FitError(f"{where}.upper", f"is written in {upper.unit_text!r}, the lower bound in "
                                                 f"{lower.unit_text!r}; write both bounds in one unit")
            if not lower.exact < upper.exact:
                raise FitError(where, f"lower {entry['lower']!r} must be below upper {entry['upper']!r}")
            start_text = entry.get("start", current)
            if start_text is None:
                raise FitError(f"{where}.start", "is missing and the document's value cannot be read")
            start = _bound(start_text, quantity, f"{where}.start")
        except OptimizationError as exc:
            raise FitError(exc.spec_path or f"{where}.path", _words(exc)) from None
        except DocumentError as exc:
            if isinstance(exc, FitError):
                raise
            raise FitError(f"{where}.path", str(exc)) from None
        if not lower.exact <= start.exact <= upper.exact:
            raise FitError(f"{where}.start", f"{start_text!r} is outside [{entry['lower']}, {entry['upper']}]")
        out.append(_Parameter(name, path, quantity, lower.unit_text or "1", Fraction(lower.exact), Fraction(upper.exact),
                              Fraction(start.exact), units.exact_number(lower.number_text),
                              units.exact_number(upper.number_text), lower.unit_text is None))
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
    index: int = 0                       # its place among the rows given (left-out rows included)
    prefix: str = ""                     # its curve's path in the spec ("curves[c]." or "")
    sigma_unit: str | None = None        # the unit of a curve's sigma, when it differs from the row's unit
    listed: str | None = None            # the summary list (data.result) this CSV row is an entry of, by its place

    @property
    def where(self) -> str:
        return f"{self.prefix}data[{self.index}]"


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
    lines, listed = None, None
    if isinstance(data, dict):
        listed = data.get("result") if isinstance(data.get("result"), str) else None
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
        out[-1].index = i
        if listed is not None and out[-1].result == f"{listed}[{i}]":
            out[-1].listed = listed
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


def _settings(spec: dict, parameters: list, rows: list, per_jacobian: int | None = None) -> dict:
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
    per = n + 1 if per_jacobian is None else per_jacobian
    budget = spec.get("max_evaluations", 100 * per)
    if isinstance(budget, bool) or not isinstance(budget, int) or budget < per:
        raise FitError("max_evaluations", f"must be an integer of at least {per} (one Jacobian)")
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


#: the kinds whose run is one direct linear solve (or one per time step) for constant properties; checked by the tests
#: (each kind of the registry in exactly one of the two sets; a direct kind's example reaches no iterative solver)
DIRECT_KINDS = frozenset({
    "electric.steady2d", "joule.steady2d", "mechanics.elasticity2d", "mechanics.thermoelastic2d", "thermal.steady2d",
    "thermal.transient2d", "em.electrostatics2d", "flow.stokes2d", "mechanics.frame3d",
    "mechanics.plate2d"})
#: every other kind: an iterative, nonlinear or eigenvalue solve, or not checked; with no stated tolerance its output
#: noise is assumed to be UNSTATED_TOLERANCE
ASSUMED_KINDS = frozenset({
    "acoustics.modes3d", "acoustics.pressure3d", "acoustics.thermoviscous2d", "electrochemistry.secondary2d",
    "electrochemistry.tertiary2d", "em.cavity3d", "em.driven3d", "em.eddy_current3d", "em.eddy_current_axisymmetric",
    "em.electrostatics3d",
    "em.induction_heating3d", "em.magnetostatics2d", "em.magnetostatics3d", "em.modes2d", "em.rotating_machine2d",
    "em.rotating_machine_static2d", "em.tm0_axisymmetric", "em.transient_eddy2d", "em.transient_eddy3d",
    "flow.darcy2d", "flow.darcy_transient2d", "flow.navier_stokes2d", "flow.navier_stokes3d", "flow.stokes3d",
    "flow.thin_film2d", "flow.transient_navier_stokes2d", "flow.transient_navier_stokes3d", "fsi.steady2d",
    "fsi.transient2d", "joule.steady3d", "joule.temperature2d", "joule.transient3d", "mechanics.buckling3d",
    "mechanics.contact2d", "mechanics.contact3d", "mechanics.elasticity3d", "mechanics.explicit_dynamics3d",
    "mechanics.finite_strain_plasticity3d", "mechanics.frame_buckling3d", "mechanics.frame_modes3d",
    "mechanics.harmonic3d", "mechanics.hyperelasticity3d", "mechanics.modes3d", "mechanics.phase_field_fracture2d",
    "mechanics.plasticity3d", "mechanics.poroelasticity2d", "mechanics.shell3d", "mechanics.thermoelastic3d",
    "mechanics.topology3d", "mechanics.transient3d", "mechanics.transient_thermoelastic3d", "mechanics.vibroacoustic3d",
    "piezoelectric.harmonic3d", "piezoelectric.modes3d", "piezoelectric.static3d", "semiconductor.steady2d",
    "species.transport2d", "thermal.buoyant2d", "thermal.conjugate2d", "thermal.conjugate3d",
    "thermal.participating_radiation2d", "thermal.phase_change2d", "thermal.steady3d", "thermal.transient3d",
    # kinds registered after the list above was checked: not checked for a direct solve, so assumed
    "em.moving_conductor3d", "flow.compressible2d", "flow.mhd2d", "flow.mhd_duct2d", "flow.richards2d",
    "mechanics.homogenization2d", "mechanics.homogenization3d", "mechanics.laminate_damage2d",
    "mechanics.random_vibration3d", "mechanics.response_spectrum3d", "mechanics.topology2d", "thermal.homogenization2d",
    "thermal.homogenization3d", "thermal.low_mach_buoyant2d", "thermal.transient_buoyant2d", "thermoelectric.steady3d", "thermoelectric.transient3d",
    "em.charged_particles3d", "em.electroquasistatic2d", "em.electroquasistatic3d", "em.electrostatic_actuation2d",
    "em.rays3d", "em.transient_electroquasistatic2d", "em.transient_electroquasistatic3d", "flow.particles3d",
    "mechanics.cohesive2d", "mechanics.frame_large_displacement3d", "mechanics.hygrothermal3d",
    "mechanics.prestressed_modes3d", "mechanics.rotating_modes3d", "mechanics.shell_large_displacement3d",
    "mechanics.state_space3d", "moisture.transient3d", "thermal.state_space3d", "flow.mhd3d", "thermal.mhd_duct2d",
    "mechanics.elastohydrodynamic_contact", "thermal.phase_change3d", "mechanics.cyclic_modes3d",
    "mechanics.cyclic_elasticity3d",
    "em.eddy_current2d", "em.induction_heating_axisymmetric",
    "mechanics.phase_field_fracture3d",
    "mechanics.cohesive3d", "mechanics.crack3d", "mechanics.prestressed_harmonic3d",
    "mechanics.plate_buckling2d", "mechanics.plate_modes2d", "mechanics.shell_buckling3d", "mechanics.shell_modes3d",
    "mechanics.vibroacoustic_exterior3d", "electric.steady3d", "thermal.transient_conjugate2d",
    "thermal.buoyant3d"})
#: the noise source of a kind without a stated tolerance that is not a direct kind
ASSUMED_WORDS = "an iterative or nonlinear solve with no stated tolerance (assumed 1e-6)"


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
    for entry_name, entry in sorted((tree.get("physics") or {}).items()):
        kind_name = entry.get("type") if isinstance(entry, dict) else None
        if not isinstance(kind_name, str) or any(path.startswith(f"physics.{entry_name}.") for _, path in found):
            continue
        if kind_name in DIRECT_KINDS:
            continue
        found.append((UNSTATED_TOLERANCE, f"physics.{entry_name} ({kind_name}): {ASSUMED_WORDS}"))
    if not found:
        return DIRECT_NOISE, "a direct solve (no relative_tolerance in the document's physics)"
    return max(found, key=lambda t: t[0])


# -- the spec: curves -------------------------------------------------------------------------------

def _moved(exc: FitError, prefix: str) -> FitError:
    """The refusal ``exc`` at its path inside ``prefix`` (``curves[1].``), its words, code and line kept."""
    path = f"{prefix}{exc.spec_path}" if exc.spec_path else prefix.rstrip(".")
    return FitError(path, _words(exc), code=exc.code, line=exc.line)


def _model_of(model, where: str, base):
    """(tree, function) of a model given as a document dict, a ``Document``, a path or a callable."""
    if callable(model) and not isinstance(model, (str, Path)) and not hasattr(model, "data"):
        return None, model
    if isinstance(model, (str, Path)):
        path = Path(model)
        if base is not None and not path.is_absolute():
            path = base / path
        try:
            model = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise FitError(where, f"cannot read {str(path)!r}: {exc}") from None
    if hasattr(model, "data") and not isinstance(model, dict):
        model = model.data
    _require(model, dict, where, "a document (an object) or a callable")
    return copy.deepcopy(model), None


@dataclass
class _Curve:
    """One measured curve: its model (a document after its load case, or a callable), its rows, its weight and the
    parameters its model takes."""
    name: str
    index: int
    prefix: str                       # "" in the current form, else "curves[c]."
    tree: dict | None
    function: Any
    rows: list                        # the rows fitted
    left: list                        # the rows left out
    reasons: dict                     # row name -> the reason it is left out
    weight: float = 1.0
    takes: list = field(default_factory=list)      # the indices of the parameters its model takes
    paths: dict = field(default_factory=dict)      # parameter index -> its path in this curve's document
    raw_parameters: Any = None
    csv: str | None = None
    noise: float = EPS
    noise_source: str = ""
    rounding: bool = True
    data_scale: float = 1.0
    offset_ratio: float | None = None
    bound: bool = False

    def sub(self, key: tuple) -> tuple:
        return tuple(key[j] for j in self.takes)


def _left_out(entries, rows: list, where: str) -> tuple[list, list, dict]:
    """(rows fitted, rows left out, {name: reason}) of a ``left_out`` list."""
    if entries is None:
        return rows, [], {}
    _require(entries, list, where, "a list of {\"row\", \"reason\"}")
    names = {r.name for r in rows}
    reasons: dict = {}
    for k, entry in enumerate(entries):
        at = f"{where}[{k}]"
        _require(entry, dict, at, "an object {\"row\", \"reason\"}")
        _keys(entry, _LEFT_KEYS, at)
        row = _require(entry.get("row"), str, f"{at}.row", "the name of a data row")
        if row not in names:
            raise FitError(f"{at}.row", f"{row!r} is not a row of the data")
        if row in reasons:
            raise FitError(f"{at}.row", f"leaves {row!r} out twice")
        reason = entry.get("reason")
        if not isinstance(reason, str) or not reason.strip():
            raise FitError(f"{at}.reason", "is missing or empty: say why the point is left out")
        if len(reason) > MAX_REASON:
            raise FitError(f"{at}.reason", f"has {len(reason)} characters; give at most {MAX_REASON}")
        if any(ord(ch) < 32 or ord(ch) == 127 for ch in reason):
            raise FitError(f"{at}.reason", "must be one line of text")
        reasons[row] = reason
    fitted = [r for r in rows if r.name not in reasons]
    if not fitted:
        raise FitError(where, "leaves every row out; a curve needs at least one row in the fit")
    return fitted, [r for r in rows if r.name in reasons], reasons


def _identity(curve: _Curve):
    if curve.function is not None:
        return ("callable", id(curve.function))
    return ("document", json.dumps(curve.tree, sort_keys=True, default=str))


def _row_key(row: _Row) -> tuple:
    return (row.result, row.value, row.unit, row.sigma)


def _curve_sigma(entry: dict, rows: list, where: str, callable_model: bool) -> None:
    if "sigma" not in entry:
        return
    if any(r.sigma is not None for r in rows):
        raise FitError(f"{where}.sigma", "is given beside the rows' own sigma; give one of them")
    value = entry["sigma"]
    unit = None
    if isinstance(value, str) and not callable_model:
        m = re.match(r"^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(.*?)\s*$", value)
        if not m:
            raise FitError(f"{where}.sigma", f"{value!r} is not a number with a unit")
        number, unit = float(m.group(1)), (m.group(2) or None)
    else:
        number = _number(value, f"{where}.sigma")
    if not number > 0:
        raise FitError(f"{where}.sigma", "must be above 0")
    for r in rows:
        if unit is not None and r.unit is not None and r.unit != unit:
            raise FitError(f"{where}.sigma", f"is written in {unit!r}, row {r.name!r} in {r.unit!r}; write sigma in "
                                             "the rows' unit")
        r.sigma = number
        if unit is not None and r.unit is None:
            r.sigma_unit = unit


def _curves(spec: dict, tree, function, base) -> tuple[list, list]:
    """(the curves, the warnings) of a spec: the current form's one curve, or the spec's ``curves``."""
    from .sweep import sweep_point
    if "curves" not in spec:
        rows = _rows(spec, function is not None, base)
        fitted, left, reasons = _left_out(spec.get("left_out"), rows, "left_out")
        return [_Curve(DATA_CURVE, 0, "", tree, function, fitted, left, reasons)], []
    entries = _require(spec.get("curves"), list, "curves", "a non-empty list of curves")
    if not entries:
        raise FitError("curves", "must hold at least one curve")
    curves, names, files, warnings = [], set(), {}, []
    kinds = None
    for c, entry in enumerate(entries):
        where = f"curves[{c}]"
        _require(entry, dict, where, "an object (a curve)")
        _keys(entry, _CURVE_KEYS, where)
        name = _require(entry.get("name"), str, f"{where}.name", "a name")
        if not 1 <= len(name) <= 64:
            raise FitError(f"{where}.name", "must have 1 to 64 characters")
        if name in names:
            raise FitError(f"{where}.name", f"repeats the curve name {name!r}")
        names.add(name)
        if "model" in entry:
            ctree, cfunction = _model_of(entry["model"], f"{where}.model", base)
        elif tree is not None or function is not None:
            ctree, cfunction = copy.deepcopy(tree), function
        else:
            raise FitError(f"{where}.model", "is missing: give the curve a model, or give the spec one")
        kind = "callable" if cfunction is not None else "document"
        if kinds is None:
            kinds = kind
        elif kind != kinds:
            raise FitError(f"{where}.model", f"is a {kind}, curves[0]'s a {kinds}: the curves' models are all "
                                             "documents or all callables")
        if "case" in entry:
            case = entry["case"]
            if cfunction is not None:
                raise FitError(f"{where}.case", "a callable model takes no load case")
            _require(case, dict, f"{where}.case", "an object {leaf path: value}")
            for path, text in case.items():
                try:
                    ctree = sweep_point(ctree, path, text)
                except DocumentError as exc:
                    raise FitError(f"{where}.case.{path}", _words(exc)) from None
        data = entry.get("data")
        try:
            rows = _rows({"data": data}, cfunction is not None, base)
        except FitError as exc:
            raise _moved(exc, f"{where}.") from None
        for r in rows:
            r.prefix = f"{where}."
        _curve_sigma(entry, rows, where, cfunction is not None)
        weight = entry.get("weight", 1)
        if isinstance(weight, bool) or not isinstance(weight, (int, float)) or not math.isfinite(weight) \
                or not weight > 0:
            raise FitError(f"{where}.weight", f"must be a finite number above 0; got {weight!r}")
        fitted, left, reasons = _left_out(entry.get("left_out"), rows, f"{where}.left_out")
        curve = _Curve(name, c, f"{where}.", ctree, cfunction, fitted, left, reasons, float(weight),
                       raw_parameters=entry.get("parameters"))
        if isinstance(data, dict) and isinstance(data.get("csv"), str):
            path = Path(data["csv"])
            if base is not None and not path.is_absolute():
                path = base / path
            try:
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
            except OSError:
                digest = None
            for key in (str(path.resolve()), digest):
                if key is not None and key in files:
                    raise FitError(f"{where}.data.csv", f"is the file of curves[{files[key]}] (the same path or the "
                                                        "same bytes); give each curve its own measurements")
            for key in (str(path.resolve()), digest):
                if key is not None:
                    files[key] = c
            curve.csv = str(path)
        curves.append(curve)
    sigma = [all(r.sigma is not None for r in cv.rows + cv.left) for cv in curves]
    for c, given in enumerate(sigma):
        if given != sigma[0]:
            raise FitError(f"curves[{c}].sigma", "give sigma for every curve or for none")
    for c, curve in enumerate(curves):
        ident = _identity(curve)
        for a in range(c):
            if _identity(curves[a]) != ident:
                continue
            mine, theirs = [_row_key(r) for r in curve.rows + curve.left], [_row_key(r) for r in
                                                                            curves[a].rows + curves[a].left]
            if mine == theirs:
                raise FitError(f"curves[{c}]", f"equals curves[{a}] (the same model and the same rows): a copy, not a "
                                               "repeat; give it once")
            for r in curve.rows + curve.left:
                twin = next((t for t in curves[a].rows + curves[a].left if _row_key(t) == _row_key(r)), None)
                if twin is not None:
                    warnings.append({"code": REPEATED_ROWS, "path": r.where,
                                     "message": f"the same measurement as {twin.where} ({twin.name!r} of curve "
                                                f"{curves[a].name!r}): check that it is a repeat and not a copy"})
    return curves, warnings


def _takes(spec: dict, curves: list, parameters: list) -> None:
    """Each curve's parameters and their paths in its document; a parameter that no curve takes is refused."""
    names = [p.name for p in parameters]
    for curve in curves:
        raw = curve.raw_parameters
        where = f"{curve.prefix}parameters"
        if raw is None:
            curve.takes = list(range(len(parameters)))
            curve.paths = {j: p.path for j, p in enumerate(parameters)}
        elif isinstance(raw, list) and not isinstance(raw, bool):
            curve.takes, curve.paths = [], {}
            for k, name in enumerate(raw):
                if not isinstance(name, str) or name not in names:
                    raise FitError(f"{where}[{k}]", f"{name!r} is not a parameter of the spec")
                j = names.index(name)
                if j in curve.takes:
                    raise FitError(f"{where}[{k}]", f"names {name!r} twice")
                curve.takes.append(j)
                curve.paths[j] = parameters[j].path
            curve.takes.sort()
        elif isinstance(raw, dict):
            if curve.function is not None:
                raise FitError(where, "a callable model takes its parameters by name: give a list of names")
            curve.takes, curve.paths = [], {}
            for name, path in raw.items():
                if name not in names:
                    raise FitError(f"{where}.{name}", f"{name!r} is not a parameter of the spec")
                _require(path, str, f"{where}.{name}", "a dotted document path")
                curve.takes.append(names.index(name))
                curve.paths[names.index(name)] = path
            curve.takes.sort()
            seen: dict = {}
            for j, path in curve.paths.items():
                if path in seen:
                    raise FitError(where, f"maps {names[seen[path]]!r} and {names[j]!r} to the same value {path!r}")
                seen[path] = j
        else:
            raise FitError(where, "must be a list of parameter names or an object {name: path}")
    for j, p in enumerate(parameters):
        if not any(j in curve.takes for curve in curves):
            raise FitError(f"parameters[{j}]", f"{p.name!r} is used by no curve: name it in a curve's parameters, "
                                               "or remove it")


def _curve_parameters(spec: dict, curves: list) -> list:
    """The spec's parameters, each read in the documents of the curves that take it."""
    from .optimization import tree_value
    from .sweep import sweep_point
    from .uncertainty_analysis import UncertaintyError, _resolve
    entries = _require(spec.get("parameters"), list, "parameters", "a non-empty list of parameters")
    if curves[0].function is not None:
        parameters = _parameters(spec, None)
        _takes(spec, curves, parameters)
        return parameters
    if not entries:
        raise FitError("parameters", "must name at least one parameter")
    names = []
    for i, entry in enumerate(entries):
        _require(entry, dict, f"parameters[{i}]", "an object")
        name = entry.get("name")
        if isinstance(name, str) and name in names:
            raise FitError(f"parameters[{i}].name", f"repeats the parameter name {name!r}")
        names.append(name)
    stand_ins = [_Parameter(n if isinstance(n, str) else "", e.get("path"), None, "1", Fraction(0), Fraction(1),
                            Fraction(0), Fraction(0), Fraction(1)) for n, e in zip(names, entries)]
    _takes(spec, curves, stand_ins)
    parameters = []
    for i, entry in enumerate(entries):
        takers = [cv for cv in curves if i in cv.takes]
        for cv in takers:
            if cv.paths[i] is None:
                raise FitError(f"parameters[{i}].path", "is missing: give the parameter a path, or map it in each "
                                                        "curve's parameters")
        first = takers[0]
        one = dict(entry, path=first.paths[i])
        try:
            p = _parameters({"parameters": [one]}, first.tree)[0]
        except FitError as exc:
            path = exc.spec_path.replace("parameters[0]", f"parameters[{i}]", 1)
            raise FitError(path, _words(exc), code=exc.code, line=exc.line) from None
        p.path = entry.get("path", first.paths[i])
        values = set()
        for cv in takers:
            path = cv.paths[i]
            at = f"{cv.prefix}parameters.{p.name}" if cv.raw_parameters is not None else f"parameters[{i}].path"
            if re.match(r"[^.\[]*", path).group(0) == "geometry":
                try:
                    _geometry_refusal("parameter", path)
                except FitError as exc:
                    raise FitError(at, _words(exc)) from None
            try:
                _, quantity = _resolve(cv.tree, path, at)
            except UncertaintyError as exc:
                raise FitError(at, f"in curve {cv.name!r}: {_words(exc)}") from None
            if quantity != p.quantity:
                raise FitError(at, f"in curve {cv.name!r} {path!r} is a {quantity}, in curve {first.name!r} a "
                                   f"{p.quantity}")
            try:
                current = tree_value(cv.tree, path)
            except (KeyError, IndexError, TypeError, ValueError):
                current = None
            try:
                if current is not None:
                    sweep_point(cv.tree, path, current, check=False)
            except DocumentError as exc:
                raise FitError(at, f"in curve {cv.name!r}: {_words(exc)}") from None
            values.add(json.dumps(current))
        if "start" not in entry and len(values) > 1:
            raise FitError(f"parameters[{i}].start", "is missing and the curves' documents hold different values; "
                                                     "give a start")
        parameters.append(p)
    return parameters


def _case_conflicts(spec: dict, curves: list, parameters: list) -> None:
    """One value of a curve's document is set once: by one key of its ``case`` or by one parameter, however the paths are
    written."""
    from .sweep import _spellings
    if "curves" not in spec:
        return
    for c, cv in enumerate(curves):
        if cv.tree is None:
            continue

        def leaf(path):
            return tuple(_spellings(cv.tree, path)[0])
        case = {}
        for path in spec["curves"][c].get("case") or {}:
            first = case.setdefault(leaf(path), path)
            if first != path:
                raise FitError(f"{cv.prefix}case.{path}", f"names the same value of the model as {first!r} of this case")
        fitted = {}
        for j in cv.takes:
            at = leaf(cv.paths[j])
            if at in case:
                raise FitError(f"{cv.prefix}case.{case[at]}", f"sets the value that parameter {parameters[j].name!r} fits")
            if at in fitted:
                raise FitError(f"{cv.prefix}parameters", f"parameter {parameters[j].name!r} and parameter "
                                                         f"{parameters[fitted[at]].name!r} name the same value of the model")
            fitted[at] = j


def _curve_jacobian(spec: dict, curves: list) -> dict:
    """The Jacobian settings; with several curves, the output noise is the largest of the curves'."""
    if len(curves) == 1 and "curves" not in spec:
        jac = _jacobian(spec, curves[0].tree)
        curves[0].noise, curves[0].rounding = jac["output_noise"], jac["rounding"]
        curves[0].noise_source = jac["noise_source"]
        return jac
    each = [_jacobian(spec, cv.tree) for cv in curves]
    for cv, jac in zip(curves, each):
        cv.noise, cv.rounding, cv.noise_source = jac["output_noise"], jac["rounding"], jac["noise_source"]
    c = max(range(len(curves)), key=lambda k: (each[k]["output_noise"], -k))
    jac = dict(each[c])
    if len(curves) > 1 and "output_noise" not in (spec.get("jacobian") or {}):
        jac["noise_source"] = f"curves[{c}]: {each[c]['noise_source']}"
    if len(curves) > 1:
        jac["rule"] += ("; two curves or more: the secant over 0.1 of the range where a curve is linear in a parameter, "
                        "else a central difference with the curve's own step")
    return jac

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


@lru_cache(maxsize=4096)
def _result_place(path: str) -> tuple:
    """The keys and the list indices of a result path; every run of a fit reads the same ones."""
    m = _RESULT.match(path)
    return tuple(m.group(1).split(".")), tuple(int(i) for i in re.findall(r"\[(\d+)\]", m.group(2)))


def _read(summary: dict, path: str, where: str) -> tuple[float, str]:
    """(value, unit) at a result path: a scalar ``{value, unit}`` or bare number, or one entry
    (``path[i]``, ``path[i][j]``) of a list, a ``{value: [...], unit}`` or a ``{values: [...], unit}``."""
    keys, indices = _result_place(path)
    node: Any = summary
    for key in keys:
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


def _list_length(summary: dict, path: str) -> int | None:
    node: Any = summary
    for key in path.split("."):
        node = node.get(key) if isinstance(node, dict) else None
    if isinstance(node, dict) and "value" in node:
        node = node["value"]
    return len(node) if isinstance(node, list) else None


def _listed_counts(rows: list[_Row], summary: dict) -> None:
    """The CSV rows that are the entries of a summary list by their place: as many as the list has (at the first
    run), so a row lost or added does not shift every row after it."""
    listed = {}
    for row in rows:
        if row.listed is not None:
            listed.setdefault((row.prefix, row.listed), []).append(row)
    for (prefix, path), found in listed.items():
        length = _list_length(summary, path)
        if length is not None and length != len(found):
            raise FitError(f"{prefix}data.csv", f"has {len(found)} rows for the {length} values of {path!r}; a row "
                                                 "lost or added shifts every row after it; give one row per value, in "
                                                 "order", code="E-CONTRACT")


def _bind(rows: list[_Row], summary: dict, document: bool) -> None:
    """Each row's value and sigma in the SI unit its result is recorded in (at the first run)."""
    for row in rows:
        try:
            _bind_row(row.where, row, summary, document)
        except FitError as exc:
            raise _at_line(exc, row.line) from None


def _bind_row(where: str, row: "_Row", summary: dict, document: bool) -> None:
    from .optimization import _quantities_for
    from .uncertainty_analysis import UncertaintyError, _affine
    _, unit_si = _read(summary, row.result, f"{where}.result")
    row.unit_si = unit_si
    if document and row.sigma_unit is not None and row.unit is None and row.sigma_unit != unit_si:
        raise FitError(f"{row.prefix}sigma", f"is written in {row.sigma_unit!r}, but {row.result!r} is recorded in "
                                             f"{unit_si!r} and the row gives no unit; write the rows' unit")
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
                scales.add(float(_affine(row.unit, quantity, f"{where}.unit")[0]))
            except UncertaintyError:
                pass
    if not values or len(scales) != 1:
        raise FitError(f"{where}.unit", f"{row.unit!r} is not a unit of the quantity {row.result!r} is "
                                          f"recorded in ({unit_si!r})")
    if len(values) > 1:
        raise FitError(f"{where}.unit", f"{row.value!r} {row.unit} reads as more than one value in "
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
    """Runs points (scaled parameter vectors) and returns their residual vectors; counts the runs. Each curve runs at
    its own parameters, so a point that moves only a parameter a curve does not take reuses that curve's run."""

    def __init__(self, curves, parameters, max_nodes, workers, absolute):
        self.curves, self.parameters = curves, parameters
        self.rows = [r for cv in curves for r in cv.rows]
        self.single = len(curves) == 1 and curves[0].weight == 1.0
        self.tree, self.function = curves[0].tree, curves[0].function
        self.max_nodes, self.workers, self.absolute = max_nodes, workers, absolute
        self.cache: dict[tuple, Any] = {}
        #: (curve index, its own scaled parameters) -> (model values, residuals, left-out values)
        self.runs_of: dict[tuple, Any] = {}
        #: point key -> [left-out values of each curve]
        self.left_values: dict[tuple, list] = {}
        self.history: list[dict] = []
        self.runs = 0
        self.run_seconds = 0.0
        #: called with (point, summary or None) after each document run (``fit``'s ``on_run``)
        self.on_run = None
        self.pool = None
        self.budget = None
        self.start = 0
        #: a simcase-fit-v2 result: several curves, or points left out
        self.v2 = False
        self.warnings: list = []
        self.spec_keys: set = set()
        #: (curve index, parameter index) -> whether that curve's residuals are linear in that parameter
        self.linear: dict = {}
        #: {point key: the same, as tested at a fitted point} (amendment 3a), and the Jacobians taken there
        self.final_linear: dict = {}
        self.final_jacobians: dict = {}
        #: (code, path) -> the warning of a document run: its message, acknowledgement and the runs that gave it
        self.run_warnings: dict = {}
        #: (curve index, its own scaled parameters) -> the (code, path) keys of that run's warnings
        self.warnings_of: dict = {}
        #: end the fit at a run that gives an unacknowledged warning (``fit``'s ``strict``)
        self.strict = False

    @property
    def data_scale(self) -> float:
        """Without sigma, the one curve's residuals are divided by this data scale: the spread of its data in SI (their
        rms when they do not spread, else 1); 1 with sigma."""
        return self.curves[0].data_scale

    @property
    def offset_ratio(self):
        """rms / spread of the data in SI (None when they do not spread): the largest over the curves whose noise is
        the rounding default."""
        if len(self.curves) == 1:
            return self.curves[0].offset_ratio
        found = [cv.offset_ratio for cv in self.curves if cv.rounding and cv.offset_ratio is not None]
        return max(found) if found else None

    def row_scale(self):
        """Each fitted row's divisor in SI: its sigma, or its curve's data scale."""
        import numpy as np
        return np.array([cv.data_scale if r.sigma_si is None else r.sigma_si for cv in self.curves for r in cv.rows])

    def row_weight(self):
        import numpy as np
        return np.array([cv.weight for cv in self.curves for _ in cv.rows])

    def row_curve(self):
        import numpy as np
        return np.array([cv.index for cv in self.curves for _ in cv.rows])

    def cost_of(self, r, scipy_cost=None) -> float:
        """The cost of the residual vector ``r``, in the data's units without sigma (each curve's in its own)."""
        if len(self.curves) == 1:
            base = float(scipy_cost) if scipy_cost is not None else float(0.5 * r @ r)
            return base * self.curves[0].data_scale ** 2
        total, at = 0.0, 0
        for cv in self.curves:
            part = r[at:at + len(cv.rows)]
            at += len(cv.rows)
            total += float(0.5 * part @ part) * cv.data_scale ** 2
        return total

    @staticmethod
    def key(u) -> tuple:
        return tuple(float(x) for x in u)

    def values(self, key, curve=None) -> dict:
        if curve is None:
            return {p.name: p.si(x) for p, x in zip(self.parameters, key)}
        return {self.parameters[j].name: self.parameters[j].si(key[j]) for j in curve.takes}

    def point(self, key, curve=None) -> dict:
        from .sweep import sweep_point
        curve = self.curves[0] if curve is None else curve
        point = curve.tree
        for j in curve.takes:
            p = self.parameters[j]
            point = sweep_point(point, curve.paths[j], p.text(p.si(key[j])), check=False)
        return point

    def residual(self, curve, results: dict, document: bool):
        import numpy as np
        if not curve.bound:
            _listed_counts(curve.rows + curve.left, results)
            _bind(curve.rows, results, document)
            _bind(curve.left, results, document)
            curve.bound = True
            if curve.rows[0].sigma_si is None:
                values = np.array([r.value_si for r in curve.rows])
                spread = float(np.sqrt(np.mean((values - values.mean()) ** 2)))
                rms = float(np.sqrt(np.mean(values ** 2)))
                curve.data_scale = next((v for v in (spread, rms) if v > 0 and math.isfinite(v)), 1.0)
            values = np.array([r.value_si for r in curve.rows])
            spread = float(np.sqrt(np.mean((values - values.mean()) ** 2)))
            if spread > 0 and math.isfinite(spread):
                curve.offset_ratio = float(np.sqrt(np.mean(values ** 2))) / spread
        model = self._read(curve.rows, results, document)
        left = self._read(curve.left, results, document)
        data = np.array([r.value_si for r in curve.rows])
        sigma = np.array([curve.data_scale if r.sigma_si is None else r.sigma_si for r in curve.rows])
        r = (model - data) / sigma
        if curve.weight != 1.0:
            r = r * math.sqrt(curve.weight)
        return model, r, left

    @staticmethod
    def _read(rows, results, document):
        import numpy as np
        model = np.empty(len(rows))
        for i, row in enumerate(rows):
            try:
                value, unit = _read(results, row.result, f"{row.where}.result")
            except FitError as exc:
                raise _at_line(exc, row.line) from None
            if document and unit != row.unit_si:
                raise FitError(f"{row.where}.result", f"{row.result!r} is recorded in {unit!r}, at the first run in "
                                                      f"{row.unit_si!r}", line=row.line)
            model[i] = value
        return model

    def evaluate(self, us: list) -> list:
        """The residual vectors of the scaled points ``us``, in their order; new runs go together, by curve and
        then by point."""
        import numpy as np
        keys = [self.key(u) for u in us]
        new = []                                    # (curve, its own key, the point key that first asks for it)
        for cv in self.curves:
            for k in keys:
                if k in self.cache:
                    continue
                pair = (cv.index, cv.sub(k))
                if pair not in self.runs_of and all((n[0].index, n[1]) != pair for n in new):
                    new.append((cv, pair[1], k))
        self._execute(new)
        for k in keys:
            if k in self.cache:
                continue
            parts = [self.runs_of[(cv.index, cv.sub(k))] for cv in self.curves]
            if len(parts) == 1:
                self.cache[k] = (parts[0][0], parts[0][1])
            else:
                self.cache[k] = (np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts]))
            self.left_values[k] = [p[2] for p in parts]
        return [self.cache[k][1] for k in keys]

    def _execute(self, new: list) -> None:
        """Run the (curve, its own key, point key) triples ``new`` together, in their order, recording each run."""
        import numpy as np
        if new:
            if self.budget is not None and self.runs + len(new) > self.budget:
                raise _Stop("not_converged", f"the run budget of {self.budget} runs was spent")
            began = time.perf_counter()
            got = self._run(new)
            self.run_seconds += time.perf_counter() - began
            several = len(self.curves) > 1
            for (cv, sub, k), (status, value) in zip(new, got):
                record = {"index": len(self.history), "start": self.start, "scaled": list(k),
                          "values": {p: float(s) for p, s in self.values(k, cv if several else None).items()},
                          "status": status, "cost": None}
                if several:
                    record["curve"] = cv.name
                self.history.append(record)
                self.runs += 1
                if status != "ok":
                    record["error"] = value
                    raise _Stop("run_failed", f"run {record['index']} failed: {value}"
                                + (f" (curve {cv.name!r})" if several else ""))
                model, r, left = self.residual(cv, value, cv.function is None)
                if not np.all(np.isfinite(model)):
                    bad = cv.rows[int(np.flatnonzero(~np.isfinite(model))[0])]
                    record["status"], record["error"] = "failed", f"the result {bad.result} is not finite"
                    raise _Stop("run_failed", f"run {record['index']} failed: {record['error']}")
                record["cost"] = float(0.5 * r @ r) * cv.data_scale ** 2
                self.runs_of[(cv.index, sub)] = (model, r, left)
                if cv.function is None:
                    self._warnings(cv, sub, value, record["index"])

    def _warnings(self, cv, sub, summary: dict, index: int) -> None:
        """Record the warnings of a document run (a strict fit refuses them at its end, amendment 6)."""
        keys = []
        for d in summary.get("diagnostics") or []:
            if not isinstance(d, dict) or d.get("severity") != "warning" or not isinstance(d.get("code"), str):
                continue
            key = (d["code"], str(d.get("path") or ""))
            if key not in keys:
                keys.append(key)
            entry = self.run_warnings.setdefault(key, {"code": key[0], "path": key[1], "message": str(d.get("message")),
                                                       "acknowledged": d.get("acknowledged"), "runs": 0})
            entry["runs"] += 1
        self.warnings_of[(cv.index, sub)] = keys

    def warnings_list(self, x) -> list:
        """The run warnings, sorted by code and path, each marked whether a run at the point ``x`` gave it."""
        last = set()
        if x is not None:
            k = self.key(x)
            for cv in self.curves:
                last.update(self.warnings_of.get((cv.index, cv.sub(k)), []))
        return [dict(self.run_warnings[key], last_run=key in last) for key in sorted(self.run_warnings)]

    def curve_runs(self, pairs: list) -> list:
        """(model values, residuals) of each (curve, scaled point): only that curve runs, new runs together."""
        new = []
        for cv, u in pairs:
            k = self.key(u)
            pair = (cv.index, cv.sub(k))
            if pair not in self.runs_of and all((n[0].index, n[1]) != pair for n in new):
                new.append((cv, pair[1], k))
        self._execute(new)
        return [self.runs_of[(cv.index, cv.sub(self.key(u)))][:2] for cv, u in pairs]

    def several_jacobian(self, u, jac: dict, retest: bool = False, factors=None):
        """With two curves or more (amendment 3): column j of curve c is the secant over 0.1 of the range when c is
        linear in parameter j (tested by a second difference: once, at the search's first Jacobian; and again at
        this point when ``retest``, for the polish and the uncertainty, amendment 3a), else a central difference
        with c's own step."""
        import numpy as np
        u = np.asarray(u, dtype=float)
        r0 = self.evaluate([u])[0]
        n = len(u)
        J = np.zeros((len(r0), n))
        at, spans = 0, {}
        for cv in self.curves:
            spans[cv.index] = slice(at, at + len(cv.rows))
            at += len(cv.rows)

        def moved(j, t):
            v = u.copy()
            v[j] = v[j] + t
            return v

        def secant(j):
            sign = 1.0 if u[j] <= 0.5 else -1.0
            return sign * min(LINEAR_STEP, max(u[j], 1 - u[j]) / 2)
        linear = {} if retest else self.linear
        test = [(cv, j) for cv in self.curves for j in cv.takes if (cv.index, j) not in linear]
        if test:
            got = self.curve_runs([(cv, moved(j, f * secant(j))) for cv, j in test for f in (1, 2)])
            for t, (cv, j) in enumerate(test):
                y0, z0 = self.curve_runs([(cv, u)])[0]
                (y1, z1), (y2, z2) = got[2 * t], got[2 * t + 1]
                scale = np.sqrt(cv.weight) / np.array([cv.data_scale if r.sigma_si is None else r.sigma_si
                                                       for r in cv.rows])
                tol = LINEAR_FACTOR * max(cv.noise, EPS) * (np.abs(y0) + np.abs(y1) + np.abs(y2)) * scale
                linear[(cv.index, j)] = bool(np.all(np.abs(z2 - 2 * z1 + z0) <= tol))
        if retest:
            self.final_linear[self.key(u)] = dict(linear)
        plan = []
        for cv in self.curves:
            ratio = max(1.0, cv.offset_ratio or 1.0)
            h_curve = min(max((cv.noise * ratio) ** (1 / 3), EPS ** (1 / 3)), MAX_STEP)
            for j in cv.takes:
                h = h_curve if factors is None else h_curve * float(factors[j])
                if linear[(cv.index, j)]:
                    t = secant(j)
                    plan.append((cv, j, "secant", t, [moved(j, t)]))
                elif u[j] - h < 0:
                    plan.append((cv, j, "forward3", h, [moved(j, h), moved(j, 2 * h)]))
                elif u[j] + h > 1:
                    plan.append((cv, j, "backward3", h, [moved(j, -h), moved(j, -2 * h)]))
                else:
                    plan.append((cv, j, "central", h, [moved(j, h), moved(j, -h)]))
        got = self.curve_runs([(cv, v) for cv, _j, _k, _t, pts in plan for v in pts])
        at = 0
        for cv, j, kind, t, pts in plan:
            f = [got[at + i][1] for i in range(len(pts))]
            at += len(pts)
            f0 = self.curve_runs([(cv, u)])[0][1]
            if kind == "secant":
                col = (f[0] - f0) / t
            elif kind == "central":
                col = (f[0] - f[1]) / (2 * t)
            elif kind == "forward3":
                col = (-3 * f0 + 4 * f[0] - f[1]) / (2 * t)
            else:
                col = (3 * f0 - 4 * f[0] + f[1]) / (2 * t)
            J[spans[cv.index], j] = col
        return J

    def _run(self, new: list) -> list:
        """[(status, results or words)] of each (curve, key, point), in that order."""
        if self.curves[0].function is not None:
            out = []
            for cv, _sub, k in new:
                values = {name: float(v) for name, v in self.values(k, cv).items()}
                try:
                    out.append(("ok", _plain(cv.function(values))))
                except Exception as exc:              # noqa: BLE001 - recorded and reported, never hidden
                    out.append(("failed", f"{type(exc).__name__}: {exc}"))
                if out[-1][0] == "ok" and not isinstance(out[-1][1], dict):
                    out[-1] = ("failed", f"the callable returned {type(out[-1][1]).__name__}, not a mapping of results")
            return out
        points = [self.point(k, cv) for cv, _sub, k in new]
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
            if len(model.curves) > 1:
                jacobians[key] = model.several_jacobian(u, jac)
            else:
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
            "cost": (model.cost_of(None, found.cost) if len(model.curves) == 1 else
                     model.cost_of(model.evaluate([found.x])[0])), "active": [int(a) for a in found.active_mask],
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


def _truncated(Jn, tau: float):
    """(the inverse of Jn^T Jn over the singular directions of Jn at or above tau x s_max, the number kept, the dropped
    directions as rows) for unit-length columns Jn (amendment 5e)."""
    import numpy as np
    _, s, vt = np.linalg.svd(Jn, full_matrices=False)
    keep = s >= tau * s[0] if s.size else np.zeros(0, dtype=bool)
    A = (vt[keep].T / s[keep] ** 2) @ vt[keep]
    return A, int(keep.sum()), vt[~keep]


def _normal_inverse(J, free: list, norms, support, tau):
    """(the inverse normal matrix of the ``free`` unit columns, the rank it carries, the columns it was taken over).
    With ``support`` (the free parameters plus the members of the dropped directions, amendment 5e) the inverse is
    the truncated one over the support, so only the dropped directions are held; else the plain inverse."""
    import numpy as np
    if support is not None and tau is not None and set(support) != set(free):
        cols = list(support)
        A, rank, _ = _truncated(J[:, cols] / norms[cols], tau)
        idx = [cols.index(j) for j in free]
        return A, rank, cols, idx
    Jn = J[:, free] / norms[free]
    return np.linalg.inv(Jn.T @ Jn), len(free), list(free), list(range(len(free)))


def _covariance(J, free: list, norms, r, absolute: bool, support=None, tau=None):
    """(covariance in SI of the ``free`` columns, s^2 or None), the columns scaled to unit length for the solve; with
    ``support`` and ``tau`` only the dropped directions of the support are held (amendment 5e)."""
    import numpy as np
    A, rank, _cols, idx = _normal_inverse(J, free, norms, support, tau)
    cov = A[np.ix_(idx, idx)] / np.outer(norms[free], norms[free])
    if absolute:
        return cov, None
    scale = float(r @ r / (len(r) - rank))
    return cov * scale, scale


def _multi_covariance(model: "_Model", J, free: list, norms, r, absolute: bool, support=None, tau=None):
    """(covariance in SI of the ``free`` columns, the pooled s^2 or None, {dof, scale, kind, nu}) with several
    curves or a weight other than 1. With sigma absolute the weights are emphasis: the sandwich
    (J_s^T W J_s)^-1 (J_s^T W^2 J_s) (J_s^T W J_s)^-1, or (J_s^T J_s)^-1 when every weight is equal. With the scale
    estimated each curve takes its own noise scale from its effective degrees of freedom (the pooled one below
    POOLED_DOF), in the sandwich, and each parameter its Welch-Satterthwaite degrees of freedom."""
    import numpy as np
    w = model.row_weight()
    sw = np.sqrt(w)
    A, nf, cols, idx = _normal_inverse(J, free, norms, support, tau)     # nf: the rank carried (amendment 5e)
    m = len(r)
    Jn = J[:, cols] / norms[cols]
    outer = np.outer(norms[cols], norms[cols])
    pick = np.ix_(idx, idx)
    rc = model.row_curve()
    # P maps the sigma-scaled data to the fitted values: J_s (J^T J)^-1 J^T sqrt(W), J_s = J / sqrt(w) by row
    P = (Jn / sw[:, None]) @ A @ (Jn.T * sw[None, :])
    M = np.eye(m) - P
    dof_rows = np.sum(M * M, axis=1)
    dof = [float(np.sum(dof_rows[rc == cv.index])) for cv in model.curves]
    extra = {"dof": dof, "scale": None, "kind": None, "nu": None}
    if absolute:
        if np.all(w == w[0]):
            cov = A / outer if w[0] == 1.0 else A / outer * float(w[0])
        else:
            cov = (A @ (Jn.T @ (Jn * w[:, None])) @ A) / outer
        return cov[pick], None, extra
    pooled = float(r @ r / (m - nf))
    if len(model.curves) == 1:
        extra.update(scale=[pooled / model.curves[0].weight], kind=["own"], nu=[float(m - nf)] * len(free))
        return (A / outer * pooled)[pick], pooled, extra
    e2 = (r / sw) ** 2
    var = np.empty(m)
    kinds, scales = [], []
    for cv, d in zip(model.curves, dof):
        rows = rc == cv.index
        if d >= POOLED_DOF * (1 - DOF_ROUNDING):      # an integer dof computed with rounding still counts
            s2, kind = float(np.sum(e2[rows]) / d), "own"
        else:
            s2, kind = pooled / cv.weight, "pooled"
        var[rows] = s2
        kinds.append(kind)
        scales.append(s2)
    extra.update(scale=scales, kind=kinds)
    if all(k == "pooled" for k in kinds):
        extra["nu"] = [float(m - nf)] * len(free)
        return (A / outer * pooled)[pick], pooled, extra
    wv = w * var
    cov = (A @ (Jn.T @ (Jn * wv[:, None])) @ A) / outer
    groups, dofs = [], []
    pooled_rows = np.zeros(m, dtype=bool)
    for cv, d, kind in zip(model.curves, dof, kinds):
        rows = rc == cv.index
        if kind == "own":
            groups.append(rows)
            dofs.append(d)
        else:
            pooled_rows |= rows
    if pooled_rows.any():
        groups.append(pooled_rows)
        dofs.append(float(m - nf))
    parts = np.array([np.diag(A @ (Jn[g].T @ (Jn[g] * wv[g][:, None])) @ A)[idx] for g in groups])
    nu = parts.sum(axis=0) ** 2 / np.sum(parts ** 2 / np.array(dofs)[:, None], axis=0)
    extra["nu"] = [float(v) for v in nu]
    return cov[pick], pooled, extra


def _least(A, b, tau: float):
    """(min ||b + A d||^2, the rank of A by the not-determined rule on unit columns, the min-norm d in A's units)."""
    import numpy as np
    norms = np.linalg.norm(A, axis=0) if A.size else np.zeros(A.shape[1])
    cols = [j for j in range(A.shape[1]) if norms[j] > 0]
    d = np.zeros(A.shape[1])
    if not cols or A.shape[0] == 0:
        return float(b @ b), 0, d, norms
    U, s, Vt = np.linalg.svd(A[:, cols] / norms[cols], full_matrices=False)
    k = int(np.sum(s >= tau * s[0]))
    proj = U[:, :k].T @ b
    rest = b - U[:, :k] @ proj
    d[cols] = -(Vt[:k].T @ (proj / s[:k])) / norms[cols]
    return float(rest @ rest), k, d, norms


def _curve_blocks(model: "_Model", parameters, J, r, model_values, unc: dict, settings: dict, jac: dict, free: list,
                  extra) -> list:
    """Each curve's own identifiability, goodness of fit and (with several curves) its disagreement with the
    others, at the optimum; nothing here changes the estimates."""
    import numpy as np
    from scipy import stats
    names = [p.name for p in parameters]
    ranges = np.array([p.range for p in parameters])
    w = model.row_weight()
    sw = np.sqrt(w)
    rc = model.row_curve()
    scale_rows = model.row_scale()
    absolute = settings["absolute"]
    several = len(model.curves) > 1
    m, nf = len(r), len(free)
    blocks = []
    for cv in model.curves:
        rows = rc == cv.index
        mc = int(rows.sum())
        block = {"name": cv.name, "weight": cv.weight, "rows": mc, "left_out": len(cv.left),
                 "parameters": [names[j] for j in cv.takes], "output_noise": cv.noise,
                 "noise_source": cv.noise_source,
                 "data_scale": cv.data_scale if cv.rows[0].sigma_si is None else None}
        # the curve alone: its rows and its parameters' columns, the fit's rules
        tau = max(NOT_DETERMINED, NOISE_FACTOR * cv.noise / jac["step"])
        floor = cv.noise * float(np.linalg.norm(sw[rows] * model_values[rows] / scale_rows[rows])) / jac["step"]
        Jc = J[rows][:, cv.takes]
        nc = np.linalg.norm(Jc, axis=0)
        scaled = nc * ranges[cv.takes]
        live = [k for k in range(len(cv.takes)) if nc[k] > 0 and scaled[k] > COLUMN_NOISE_FACTOR * floor]
        found, unseen = [], set()
        for k in range(len(cv.takes)):
            if k not in live:
                name = names[cv.takes[k]]
                unseen.add(name)
                found.append({"ratio": 0.0 if nc[k] == 0 else float(scaled[k] / floor), "threshold": tau,
                              "column_noise": floor, "scaled": {name: 1.0}, "parameters": [name]})
        if live:
            _, s, vt = np.linalg.svd(Jc[:, live] / nc[live], full_matrices=False)
            for k in np.flatnonzero(s < tau * s[0]):
                v = vt[k]
                v = v * (1.0 if v[np.argmax(np.abs(v))] >= 0 else -1.0)
                si = v / nc[live]
                si = si / np.linalg.norm(si)
                members = [names[cv.takes[live[i]]] for i in range(len(live)) if abs(v[i]) > DIRECTION_WEIGHT]
                unseen.update(members)
                found.append({"ratio": float(s[k] / s[0]), "threshold": tau,
                              "scaled": {names[cv.takes[live[i]]]: float(v[i]) for i in range(len(live))},
                              "si": {names[cv.takes[live[i]]]: float(si[i]) for i in range(len(live))},
                              "parameters": members})
        block["not_determined"] = found
        block["unseen"] = sorted(unseen)
        block["visible"] = [names[cv.takes[k]] for k in live]
        dof_c = (float(m - nf) if extra is None else extra["dof"][cv.index]) if nf else float(mc)
        if absolute:
            ru = r[rows] / sw[rows]
            chi = float(ru @ ru)
            block["goodness_of_fit"] = {"dof": dof_c, "chi_square": chi,
                                        "reduced_chi_square": chi / dof_c if dof_c > 0 else None,
                                        "probability": float(stats.chi2.sf(chi, dof_c)) if dof_c > 0 else None,
                                        "residual_standard_deviation": None}
            block["noise_scale"] = None
        else:
            if extra is not None and extra.get("scale") is not None:
                s2, kind = extra["scale"][cv.index], extra["kind"][cv.index]
            elif dof_c > 0:
                s2, kind = float(r @ r / (m - nf)) / cv.weight if m > nf else None, "own"
            else:
                s2, kind = None, None
            block["goodness_of_fit"] = {"dof": dof_c, "chi_square": None, "reduced_chi_square": None,
                                        "probability": None,
                                        "residual_standard_deviation": None if s2 is None else
                                        math.sqrt(s2) * cv.data_scale}
            block["noise_scale"] = kind
        block["disagreement"] = None
        blocks.append(block)
    if not several or not free:
        return blocks
    tau = unc["identifiability"]["threshold"]
    Jf = J[:, free]
    # a parameter that a curve determines alone, and that the other curves check only to a standard error more
    # than ONE_CURVE_FACTOR times larger: a wrong load or calibration of that curve moves it almost unchecked
    # (amendment 6, SE_add as changed by 6a: the other curves' standard error with that curve given its own copy of
    # the parameter and every other parameter shared)
    unc["one_curve"] = {}
    v = np.ones(m) if absolute or extra is None or extra.get("scale") is None else \
        np.array([_flag_scale(model, Jf, r, rc == cv.index, tau, extra["scale"][cv.index]) for cv in model.curves])[rc]
    X = (Jf / sw[:, None]) / np.sqrt(v)[:, None]
    for a, j in enumerate(free):
        alone = [cv for cv, b in zip(model.curves, blocks) if j in cv.takes and names[j] not in b["unseen"]]
        if not alone:
            continue
        own = {cv.name: _own_standard_error(X, a, rc == cv.index, [free.index(k) for k in cv.takes if k in free],
                                            tau) for cv in alone}
        best = min(alone, key=lambda cv: (own[cv.name], cv.index))
        se_add = _split_standard_error(X, a, rc == best.index, tau)
        factor = se_add / own[best.name]
        if factor > ONE_CURVE_FACTOR:
            unc["one_curve"][names[j]] = {"curve": best.name, "factor": None if math.isinf(factor) else factor}
    _, _, d_all, _ = _least(Jf, r, tau)
    pooled = frozenset(cv.index for cv, b in zip(model.curves, blocks) if b.get("noise_scale") == "pooled")
    first = {}
    for cv in model.curves:
        others = [g.index for g in model.curves if g.index != cv.index]
        entry = _leave_one_out(model, Jf, r, cv, others, tau, absolute, pooled)
        _, _, d_o, norms_o = _least(Jf[rc != cv.index], r[rc != cv.index], tau)
        entry["shift_without"] = {}
        for a, j in enumerate(free):
            se = unc["standard_error"][j]
            entry["shift_without"][names[j]] = None if norms_o[a] == 0 or not se else float((d_o[a] - d_all[a]) / se)
        entry["holm"] = None
        first[cv.index] = entry
    # Holm step-down with removal: the smallest probability of the active curves against alpha / (K - round); a
    # flagged curve leaves the reference set, and the others are tested again without it
    active = [cv.index for cv in model.curves]
    tests = first
    for step in range(len(model.curves)):
        if len(active) < 2:
            break
        if step:
            tests = {c: _leave_one_out(model, Jf, r, model.curves[c], [g for g in active if g != c], tau, absolute,
                                       pooled) for c in active}
        found = [(tests[c]["probability"], c) for c in active if tests[c]["testable"]]
        if not found:
            break
        p, c = min(found)
        threshold = MISFIT_PROBABILITY / (len(model.curves) - step)
        if not p < threshold:
            break
        first[c]["holm"] = {"round": step, "threshold": threshold, "probability": p}
        active.remove(c)
    for cv, block in zip(model.curves, blocks):
        block["disagreement"] = first[cv.index]
    return blocks


def _orthonormal(A, tau: float):
    """An orthonormal basis of col(A), its rank by the not-determined rule on A's unit columns (zero columns dropped)."""
    import numpy as np
    if A.size == 0:
        return np.zeros((A.shape[0], 0))
    norms = np.linalg.norm(A, axis=0)
    keep = norms > 0
    if not keep.any():
        return np.zeros((A.shape[0], 0))
    U, s, _ = np.linalg.svd(A[:, keep] / norms[keep], full_matrices=False)
    return U[:, :int(np.sum(s >= tau * s[0]))]


def _own_fit(model: "_Model", Jn, r, rows, tau: float):
    """(residual sum of squares, rows, rank) of one curve at its own fit (unweighted as in the test, the tau rule)."""
    import numpy as np
    sw = np.sqrt(model.row_weight())[rows]
    X = Jn[rows] / sw[:, None]
    y = r[rows] / sw
    H = _orthonormal(X, tau)
    u = y - H @ (H.T @ y)
    return float(u @ u), int(rows.sum()), int(H.shape[1])


def _leave_one_out(model: "_Model", Jf, r, cv, others: list, tau: float, absolute: bool,
                   pooled_curves=frozenset()) -> dict:
    """Curve ``cv`` against the fit of the curves ``others`` (amendment 3): its residuals at the others' estimate, in
    the directions the others determine, against their covariance and its own noise. With sigma a chi-square test
    (exact for a linear model); without sigma a Welch-type F test, its degrees of freedom by Welch-Satterthwaite on
    the trace."""
    import numpy as np
    from scipy import stats
    w = model.row_weight()
    sw = np.sqrt(w)
    rc = model.row_curve()
    rows = rc == cv.index
    orows = np.isin(rc, others)
    mc = int(rows.sum())
    entry = {"test": "chi-square" if absolute else "F", "statistic": None, "dof": None, "dof_others": None,
             "probability": None, "testable": False, "reason": None, "against": [model.curves[g].name for g in others]}
    norms = np.linalg.norm(Jf, axis=0)
    norms = np.where(norms > 0, norms, 1.0)
    Jn = Jf / norms
    Jo, ro = Jn[orows], r[orows]
    if Jo.shape[0] == 0:
        entry["reason"] = "no other curve"
        return entry
    U, s, Vt = np.linalg.svd(Jo, full_matrices=False)
    ko = int(np.sum(s >= tau * s[0])) if s.size and s[0] > 0 else 0
    Uk, sk, R = U[:, :ko], s[:ko], Vt[:ko].T
    N = Vt[ko:].T if ko < Vt.shape[0] else np.zeros((Jn.shape[1], 0))
    if Vt.shape[0] < Jn.shape[1]:                     # fewer rows than columns: complete the null space
        full = np.linalg.svd(Jo, full_matrices=True)[2]
        N = full[ko:].T
    delta = -R @ ((Uk.T @ ro) / sk) if ko else np.zeros(Jn.shape[1])
    Xc = Jn[rows] / sw[rows][:, None]
    e = r[rows] / sw[rows] + Xc @ delta
    Hb = _orthonormal(Xc, tau)
    Nb = _orthonormal(Xc @ N, tau) if N.shape[1] else np.zeros((mc, 0))
    # B: an orthonormal basis of col(Xc) minus col(Xc N)
    if Hb.shape[1]:
        rest = Hb - Nb @ (Nb.T @ Hb) if Nb.shape[1] else Hb
        Ub, sb, _ = np.linalg.svd(rest, full_matrices=False)
        B = Ub[:, sb > 0.5]                               # a projector's directions: singular values 1 or 0
    else:
        B = np.zeros((mc, 0))
    k = B.shape[1]
    dof_self = mc - Hb.shape[1]
    u = e - Hb @ (Hb.T @ e)
    own = float(u @ u)
    # amendment 4a, section 3: q lies in the directions c's own fit determines; those it does not are removed
    if Xc.size:
        cn = np.linalg.norm(Xc, axis=0)
        sc = np.linalg.svd(Xc[:, cn > 0] / cn[cn > 0], compute_uv=False) if (cn > 0).any() else np.zeros(0)
        full = int(np.sum(sc > sc[0] * 1e-12)) if sc.size else 0
    else:
        full = 0
    entry["k_removed"] = int(full - Hb.shape[1])
    # the others' covariance of delta in the R directions, and each other curve's part of it
    JoR = Uk * sk                                     # Jo R
    ainv = 1.0 / sk ** 2
    ocurves = [model.curves[g] for g in others]
    orc = rc[orows]
    if absolute:
        var = np.ones(int(orows.sum()))
        groups = [(orc == g.index, None) for g in ocurves]
    else:
        e_o = (ro + Jo @ delta) / sw[orows]
        wo = w[orows]
        sw_o = sw[orows]
        P = (JoR / sw_o[:, None]) @ np.diag(ainv) @ (JoR.T * sw_o[None, :])
        M = np.eye(len(ro)) - P
        dof_rows = np.sum(M * M, axis=1)
        m_o = len(ro)
        pooled = float(np.sum(wo * e_o ** 2) / (m_o - ko)) if m_o > ko else None
        var = np.empty(m_o)
        groups, pooled_rows = [], np.zeros(m_o, dtype=bool)
        for g in ocurves:
            grows = orc == g.index
            d = float(np.sum(dof_rows[grows]))
            if d >= POOLED_DOF * (1 - DOF_ROUNDING):
                var[grows] = float(np.sum(e_o[grows] ** 2) / d)
                groups.append((grows, d))
            else:
                var[grows] = (pooled if pooled is not None else 0.0) / g.weight
                pooled_rows |= grows
        if pooled_rows.any():
            groups.append((pooled_rows, float(m_o - ko)))
        wv = wo * var
    XR = Xc @ R
    BX = B.T @ XR                                     # k x ko

    def part(mask):
        weights = (np.ones(int(orows.sum())) if absolute else wv) * mask
        if absolute:
            weights = w[orows] * mask
        mid = JoR.T @ (JoR * weights[:, None])
        C = (ainv[:, None] * mid) * ainv[None, :]
        return BX @ C @ BX.T
    V_o = part(np.ones(int(orows.sum()), dtype=bool)) if ko else np.zeros((k, k))
    q = B.T @ e
    if absolute:
        entry["dof"] = int(k + dof_self)
        if k + dof_self <= 0:
            entry["reason"] = f"curve {cv.name!r} alone determines as many directions as it has rows"
            return entry
        # amendment 4: the difference only, with k degrees of freedom; c's own misfit is reported on its own
        entry["own"] = {"statistic": own, "dof": int(dof_self),
                        "probability": float(stats.chi2.sf(own, dof_self)) if dof_self > 0 else None}
        if k < 1:
            entry["dof"] = 0
            entry["reason"] = f"the other curves determine no direction curve {cv.name!r} sees"
            return entry
        V = np.eye(k) + V_o
        Q = float(q @ np.linalg.solve(V, q))
        entry.update(statistic=Q, dof=int(k), testable=True, probability=float(stats.chi2.sf(Q, k)))
        return entry
    if cv.index in pooled_curves:
        # amendment 4a, section 2: the pooled scale by extra sum of squares over every curve on it, each at its own fit
        # the fit's pooled scale is r.r / (m - n_free) over every row, so every curve shares it (amendment 4b)
        sums = [_own_fit(model, Jn, r, rc == g.index, tau) for g in model.curves]
        own_dof = float(sum(n_j - r_j for _, n_j, r_j in sums))
        if not own_dof > 0:
            names_p = ", ".join(g.name for g in model.curves)
            entry["reason"] = f"the curves on the pooled scale ({names_p}) leave no degrees of freedom"
            return entry
        s2 = float(sum(rss for rss, n_j, r_j in sums if n_j > r_j)) / own_dof
        entry["scale"] = "pooled"
    else:
        own_dof = float(dof_self)
        s2 = own / dof_self if dof_self >= 1 else None
        entry["scale"] = "own"
    if k < 1 or own_dof < 1:
        entry["reason"] = (f"curve {cv.name!r} cannot estimate its own noise" if own_dof < 1 else
                           f"the other curves determine no direction curve {cv.name!r} sees")
        return entry
    if not (s2 is not None and s2 > 0):
        entry["reason"] = f"curve {cv.name!r} fits its own rows exactly; its noise is not estimated"
        return entry
    V = s2 * np.eye(k) + V_o
    Vinv = np.linalg.inv(V)
    T = float(q @ Vinv @ q) / k
    terms = [(float(np.trace(Vinv * s2)), own_dof)]
    for mask, d in groups:
        terms.append((float(np.trace(Vinv @ part(mask))), d))
    if any(d <= 0 for t, d in terms if t > 0):
        entry["reason"] = "a group of the test leaves no degrees of freedom"
        return entry
    nu = k ** 2 / sum(t ** 2 / d for t, d in terms if t > 0)
    entry.update(statistic=T, dof=int(k), dof_others=float(nu), testable=True,
                 probability=float(stats.f.sf(T, k, nu)))
    return entry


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


def _probe(model: "_Model", parameters, x, J, r, model_values, trial: list, out: dict, settings: dict,
           jac: dict, support=None, hold=None) -> None:
    """The chi-square probe (amendment 5, section 2, with 5a): along each eigen-direction of the correlation of the
    determined free parameters ``trial``, weakest first, move by PROBE_T predicted standard deviations (at least
    PROBE_MIN_STEPS difference steps; shortened to the box) and compare chi^2's rise with ||J d||^2. A direction whose
    rise is below the prediction / PROBE_FACTOR on a tested side, or that cannot move either way, makes its members
    not determined; probing stops at the first direction that passes. At most two runs per direction."""
    import numpy as np
    names = [p.name for p in parameters]
    ranges = np.array([p.range for p in parameters])
    began = time.perf_counter()
    cov = (_covariance(J, trial, np.linalg.norm(J, axis=0), r, settings["absolute"], support, hold)[0]
           if model.single else
           _multi_covariance(model, J, trial, np.linalg.norm(J, axis=0), r, settings["absolute"], support, hold)[0])
    se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    record = out["identifiability"].setdefault("probe", [])
    out["identifiability"]["probe_rule"] = {"t": PROBE_T, "factor": PROBE_FACTOR, "min_steps": PROBE_MIN_STEPS,
                                            "noise": PROBE_NOISE}
    if model.single:
        weights = np.array([model.data_scale if row.sigma_si is None else row.sigma_si for row in model.rows])
    else:
        weights = np.array([cv.data_scale if row.sigma_si is None else row.sigma_si
                            for cv in model.curves for row in cv.rows]) / np.sqrt(model.row_weight())
    floor = PROBE_NOISE * (jac["output_noise"] * float(np.linalg.norm(model_values / weights))) ** 2
    base = float(r @ r)
    safe = np.where(se > 0, se, 1.0)
    rho = cov / np.outer(safe, safe)
    values, vectors = np.linalg.eigh(rho)
    order = np.argsort(values)[::-1]
    x = np.asarray(x, dtype=float)
    runs_before = model.runs
    for k in order:
        u = vectors[:, k] * (1.0 if vectors[np.argmax(np.abs(vectors[:, k])), k] >= 0 else -1.0)
        move_si = np.zeros(len(parameters))
        for a, j in enumerate(trial):
            move_si[j] = PROBE_T * math.sqrt(max(values[k], 0.0)) * se[a] * u[a]
        move = move_si / ranges                       # scaled
        if not np.any(move):
            for a, j in enumerate(trial):
                move[j] = u[a] * PROBE_MIN_STEPS * jac["step"]
        # (post hoc, addendum 5c) lengthen the move only until its predicted rise is PROBE_LIFT x the noise floor
        rise = float(np.sum((J @ (move * ranges)) ** 2))
        target = PROBE_LIFT * floor
        if 0 < rise < target:
            move = move * math.sqrt(target / rise)
        members = [names[j] for a, j in enumerate(trial) if abs(u[a]) > DIRECTION_WEIGHT]
        sides, verdict = [], "pass"
        for sign in (1.0, -1.0):
            d = sign * move
            # the largest fraction of the move that stays in the box [0, 1]
            fraction = 1.0
            for j in range(len(d)):
                if d[j] > 0:
                    fraction = min(fraction, (1.0 - x[j]) / d[j])
                elif d[j] < 0:
                    fraction = min(fraction, (0.0 - x[j]) / d[j])
            fraction = max(fraction, 0.0)
            if fraction <= 0.0:
                sides.append({"sign": sign, "fraction": 0.0, "tested": False})
                continue
            point = np.clip(x + fraction * d, 0.0, 1.0)
            step_si = (point - x) * ranges
            predicted = float(np.sum((J @ step_si) ** 2))
            got = model.evaluate([point])[0]
            observed = float(got @ got) - base
            risen = observed if observed > floor else 0.0
            ok = risen >= predicted / PROBE_FACTOR
            sides.append({"sign": sign, "fraction": fraction, "tested": True, "predicted": predicted,
                          "observed": observed, "pass": ok, "steep": observed > PROBE_FACTOR * predicted,
                          "point": [float(v) for v in point]})
            if not ok:
                verdict = "fail"
        tested = [s for s in sides if s["tested"]]
        if not tested:
            verdict = "fail"
        # (post hoc, addendum 5c) chi^2 falls along the move by more than its predicted rise / PROBE_FACTOR: the
        # search stopped before the optimum
        fall = [s for s in tested if s["observed"] < -s["predicted"] / PROBE_FACTOR]
        if fall and "stopped_early" not in out:
            better = min(fall, key=lambda s: s["observed"])
            at = ", ".join(f"{p.name} = {_start_text(p, better['point'][j])}" for j, p in enumerate(parameters))
            out["stopped_early"] = (f"the search stopped before the optimum: chi^2 falls by {-better['observed']:.3g} "
                                    f"along {', '.join(members)} (the probe); fit again from the better point the "
                                    f"probe found: {at}, or with narrower bounds")
        record.append({"direction": {names[j]: float(u[a]) for a, j in enumerate(trial)}, "t": PROBE_T,
                       "sides": sides, "verdict": verdict, "members": members})
        if verdict == "pass":
            break
        out["in_undetermined"].update(members)
        worst = min(tested, key=lambda s: s["observed"] / s["predicted"] if s["predicted"] > 0 else 0.0) if tested \
            else None
        words = ("chi^2 rises by {o:.3g} instead of {p:.3g} along {names}: the data do not determine them separately"
                 .format(o=worst["observed"], p=worst["predicted"], names=", ".join(members)) if worst is not None
                 else f"{', '.join(members)} cannot move either way within the bounds: not determined")
        out["not_determined"].append({"ratio": None if worst is None or worst["predicted"] <= 0 else
                                      float(worst["observed"] / worst["predicted"]), "threshold": 1.0 / PROBE_FACTOR,
                                      "probe": words, "parameters": members,
                                      "scaled": {names[j]: float(u[a]) for a, j in enumerate(trial)},
                                      "si": {names[j]: float(u[a]) for a, j in enumerate(trial)}})
    out["identifiability"]["probe_runs"] = model.runs - runs_before
    model.probe_seconds = getattr(model, "probe_seconds", 0.0) + time.perf_counter() - began


def _start_text(p: "_Parameter", u: float) -> str:
    """A parameter's value at the scaled point ``u`` as a spec's start would take it."""
    si = p.si(u)
    if p.path is None or p.bare:
        return f"{float(si):.10g}"
    return repr(p.text(si))


def _value_factors(parameters, x):
    """max(|value_j| / range_j, VALUE_STEP_FLOOR) of each parameter at the scaled point ``x``."""
    import numpy as np
    return np.array([max(abs(float(p.si(float(x[j])))) / p.range, VALUE_STEP_FLOOR) for j, p in enumerate(parameters)])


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
    if model.single:
        weights = np.array([model.data_scale if row.sigma_si is None else row.sigma_si for row in rows])
        floor = jac["output_noise"] * float(np.linalg.norm(model_values / weights)) / jac["step"]
    else:                                             # each curve's own noise, in its weighted rows
        weighted = np.sqrt(model.row_weight()) * model_values / model.row_scale()
        rc = model.row_curve()
        floor = math.sqrt(sum((cv.noise * float(np.linalg.norm(weighted[rc == cv.index])) / jac["step"]) ** 2
                              for cv in model.curves))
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
    # amendment 5e: only the dropped directions of the visible parameters not at a bound are held; a parameter with
    # a component above DIRECTION_WEIGHT in one of them is not determined, every other one takes its marginal
    # covariance from the truncated inverse
    support = [j for j in live if out["side"][j] == 0]
    hold, rank = None, None
    if support:
        _, kept, dropped = _truncated(J[:, support] / norms[support], tau)
        if len(dropped):
            hold, rank = tau, kept
            for v in dropped:
                out["in_undetermined"].update(names[j] for a, j in enumerate(support) if abs(v[a]) > DIRECTION_WEIGHT)
    out["identifiability"]["held"] = "the dropped directions" if hold is not None else "the parameters"
    # a parameter outside an undetermined direction can still move with it, by a small weight: when moving along
    # the direction across the box shifts it by more than its standard error, its interval would be tight and wrong
    drift = _drift(parameters, x, out["not_determined"])
    trial = [j for j in range(n) if names[j] not in out["in_undetermined"] and out["side"][j] == 0]
    if drift and trial:
        # the drift is judged against the standard error with every member held (the conservative one, amendment 5e)
        provisional = (_covariance(J, trial, norms, r, settings["absolute"])[0] if model.single else
                       _multi_covariance(model, J, trial, norms, r, settings["absolute"])[0])
        for a, j in enumerate(trial):
            if drift.get(names[j], 0.0) > math.sqrt(provisional[a, a]):
                out["in_undetermined"].add(names[j])
    trial = [j for j in range(n) if names[j] not in out["in_undetermined"] and out["side"][j] == 0]
    if trial:
        _probe(model, parameters, x, J, r, model_values, trial, out, settings, jac, support, hold)
    withheld = [j for j in range(n) if names[j] in out["in_undetermined"] or out["side"][j] != 0]
    free = [j for j in range(n) if j not in withheld]
    # with only the dropped directions held, the members are not held: no interval is conditional on them
    out["conditional_on"] = [names[j] for j in withheld if hold is None or out["side"][j] != 0]
    out["dof"] = m - (rank if hold is not None else len(free))
    extra = None
    if free and not model.single:
        cov, pooled, extra = _multi_covariance(model, J, free, norms, r, settings["absolute"], support, hold)
        if settings["absolute"] and not np.all(model.row_weight() == model.row_weight()[0]):
            out["dof"] = float(sum(extra["dof"]))
    out["extra"] = extra
    if settings["absolute"]:
        out["quantile"] = float(stats.norm.ppf(0.5 + settings["level"] / 2))
    elif out["dof"] > 0:
        out["quantile"] = float(stats.t.ppf(0.5 + settings["level"] / 2, out["dof"]))
    out["quantiles"] = [out["quantile"]] * n
    if extra is not None and not settings["absolute"] and extra.get("nu") is not None:
        qs = [float(stats.t.ppf(0.5 + settings["level"] / 2, v)) for v in extra["nu"]]
        for a, j in enumerate(free):
            out["quantiles"][j] = qs[a]
        if any(q != qs[0] for q in qs):
            out["quantile"] = None
    chi_square = float(r @ r)
    dof = out["dof"]
    if not model.single and settings["absolute"]:
        ru = r / np.sqrt(model.row_weight())
        chi_square = float(ru @ ru)
    if settings["absolute"]:
        out["goodness_of_fit"] = {
            "dof": dof, "chi_square": chi_square,
            "reduced_chi_square": chi_square / dof if dof > 0 else None,
            "probability": float(stats.chi2.sf(chi_square, dof)) if dof > 0 else None,
            "residual_standard_deviation": None}
    else:
        rsd = None
        if dof > 0 and model.single:
            rsd = model.data_scale * math.sqrt(chi_square / dof)
        elif dof > 0 and len(model.curves) == 1:
            rsd = model.data_scale * math.sqrt(chi_square / model.curves[0].weight / dof)
        out["goodness_of_fit"] = {"dof": dof, "chi_square": None, "reduced_chi_square": None, "probability": None,
                                  "residual_standard_deviation": rsd}
    if not free:
        out["serial"] = _serial(model, rows, J, support, norms, tau, r, model_values, extra, settings, jac)
        if model.v2:
            out["curves"] = _curve_blocks(model, parameters, J, r, model_values, out, settings, jac, free, extra)
        return out
    if model.single:
        cov, out["scale"] = _covariance(J, free, norms, r, settings["absolute"], support, hold)
        if out["scale"] is not None:
            out["scale"] *= model.data_scale ** 2       # s^2 in the data's units (the covariance needs no change)
    else:
        out["scale"] = (None if pooled is None or len(model.curves) > 1 else
                        pooled / model.curves[0].weight * model.data_scale ** 2)
    # the Gauss-Newton step from the optimum, the parameters at a bound held: a search that stopped early leaves
    # a step that is not small against the standard errors
    step = np.linalg.lstsq(J[:, free] / norms[free], -r, rcond=None)[0] / norms[free]
    # a step is small when it is within 0.1 standard error, or within the difference step (the output-noise level):
    # with exact data every standard error is about 0
    steps = jac.get("covariance_steps") or [jac["step"]] * n
    allowed = [max(CONVERGED_STEP * math.sqrt(max(cov[a, a], 0.0)), steps[free[a]] * ranges[free[a]])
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
    out["serial"] = _serial(model, rows, J, support, norms, tau, r, model_values, extra, settings, jac)
    if model.v2:
        out["curves"] = _curve_blocks(model, parameters, J, r, model_values, out, settings, jac, free, extra)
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
    #: FORMAT, or FORMAT_V2 for several curves or points left out
    format: str = FORMAT
    #: (v2) each curve: its rows, weight, parameters, noise, identifiability, goodness of fit and disagreement
    curves: list = field(default_factory=list)
    #: (v2) each point left out: its curve, row, line, value, reason, and the model there at the optimum
    left_out: list = field(default_factory=list)
    #: (v2) the curves that do not agree with each other (not "the curves to drop"): Holm's step-down with three
    #: curves or more; with two curves both, since two curves cannot tell which one is wrong (amendment 4a)
    disagreeing: list = field(default_factory=list)
    #: (v2) {code, path, message} of each warning (W-FIT-REPEATED-ROWS)
    warnings: list = field(default_factory=list)
    #: (v2, several curves) each document curve's fitted document, in curve order (None for a callable)
    documents: list = field(default_factory=list, repr=False)
    #: each warning of the document runs: {code, path, message, acknowledged, runs, last_run} (amendment 5)
    run_warnings: list = field(default_factory=list)
    #: INTERVAL_NOTE for a document model, else None
    interval_note: str | None = None
    #: (v2, sigma given) the model fits none of the curves by itself; said instead of any disagreement (amendment 4)
    misfit_all: bool = False

    def unacknowledged(self) -> list:
        """The codes of the last run's unacknowledged warnings, each once, in order."""
        out = []
        for w in self.run_warnings:
            if w["last_run"] and w["acknowledged"] is None and w["code"] not in out:
                out.append(w["code"])
        return out

    @property
    def converged(self) -> bool:
        return self.status == "converged"

    def as_dict(self) -> dict:
        out = {"format": FORMAT, "status": self.status, "message": self.message, "parameters": self.parameters,
                "covariance": self.covariance, "correlation": self.correlation,
                "singular_values": self.singular_values, "not_determined": self.not_determined,
                "strongly_correlated": self.strongly_correlated, "conditional_on": self.conditional_on,
                "residuals": self.residuals, "cost": self.cost, "level": self.level, "sigma": self.sigma,
                "dof": self.dof, "scale": self.scale, "quantile": self.quantile, "jacobian": self.jacobian,
                "identifiability": self.identifiability, "goodness_of_fit": self.goodness_of_fit,
                "interval_warning": self.interval_warning, "interval_note": self.interval_note,
                "run_warnings": self.run_warnings, "starts": self.starts, "evaluations": self.evaluations,
                "history": self.history, "timings": self.timings}
        if self.format == FORMAT_V2:
            out["format"] = FORMAT_V2
            out.update(curves=self.curves, left_out=self.left_out, disagreeing=self.disagreeing,
                       warnings=self.warnings, misfit_all=self.misfit_all)
        elif self.warnings:                           # W-FIT-CORRELATED of the current form
            out["warnings"] = self.warnings
        return out

    def save(self, out) -> Path:
        """Write fit.json and, for a document model with an optimum, the fitted document as model.json."""
        from . import Document
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        (out / "fit.json").write_text(json.dumps(self.as_dict(), indent=2, allow_nan=False) + "\n", encoding="utf-8")
        if self.document is not None:
            Document.from_dict(self.document).save(out / "model.json")
        for k, document in enumerate(self.documents if len(self.curves) > 1 or self.document is None else []):
            if document is not None:
                Document.from_dict(document).save(out / f"curve-{k}.json")
        return out

    def report(self) -> str:
        j = self.jacobian
        lines = [f"fit {self.status} after {self.evaluations} run(s): {self.message}",
                 f"  finite differences: {j['scheme']}, step {j['step']:.3g} of each parameter's range "
                 f"({j['rule']}; output noise {j['output_noise']:.3g} from {j['noise_source']})"]
        for w in self.run_warnings:
            said = "unacknowledged" if w["acknowledged"] is None else f"acknowledged: {w['acknowledged']}"
            lines.append(f"  run warning {w['code']} at {w['path']} ({said}), in {w['runs']} of {self.evaluations} "
                         f"run(s){', the last run included' if w['last_run'] else ', not in the last run'}: "
                         f"{w['message']}")
        beside = self.unacknowledged()
        for p in self.parameters:
            if p["value"] is None:
                continue
            unit = "" if p["unit"] == "1" else f" {p['unit']}"
            line = f"  {p['name']} = {p['value']:.10g}{unit}"
            if p["standard_error"] is not None:
                line += f" ± {p['standard_error']:.3g} (standard error)"
            if p["interval"] is not None:
                line += f", {self.level:.0%} interval [{p['interval'][0]:.10g}, {p['interval'][1]:.10g}]"
            if beside:
                line += f" (unacknowledged in the last run: {', '.join(beside)})"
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
        for words in (gof or {}).get("misfit") or []:
            lines.append(f"  {words}")
        if (gof or {}).get("sigma_check"):
            lines.append(f"  {gof['sigma_check']}")
        if self.format != FORMAT_V2:
            lines.extend(warning_lines(self.warnings))
        if self.serial_tested():
            lines.append(f"  {SERIAL_TAIL_WORDS}")
        if self.format == FORMAT_V2:
            lines.append(f"  {left_out_line(self.left_out, len(self.residuals), len(self.curves) > 1)}")
        idf = self.identifiability
        if idf.get("ratio") is not None:
            lines.append(f"  identifiability: singular value ratio {idf['ratio']:.3g} of the unit-column Jacobian, "
                         f"threshold {idf['threshold']:.3g} (max({idf['floor']:g}, {idf['factor']} x output noise / "
                         f"step))")
        if self.interval_warning is not None:
            lines.append(f"  {self.interval_warning}")
        if self.interval_note is not None:
            lines.append(f"  {self.interval_note}")
        if self.conditional_on:
            lines.append(f"  the others' covariance is conditional on {', '.join(self.conditional_on)} held at the "
                         "fitted value")
        for d in self.not_determined:
            if d.get("probe"):
                lines.append(f"  not determined by the data: {d['probe']}")
                continue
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
        if self.format == FORMAT_V2:
            lines.extend(self._curve_lines())
        return "\n".join(lines)

    def _curve_lines(self) -> list:
        lines = []
        several = len(self.curves) > 1
        for cv in self.curves if several else []:
            gof = cv.get("goodness_of_fit") or {}
            line = f"  curve {cv['name']}: {cv['rows']} row(s), weight {cv['weight']:g}"
            if gof.get("reduced_chi_square") is not None:
                line += (f", chi-square {gof['chi_square']:.6g} with {gof['dof']:.4g} effective degrees of freedom, "
                         f"probability {gof['probability']:.3g}")
            elif gof.get("residual_standard_deviation") is not None:
                line += (f", residual standard deviation {gof['residual_standard_deviation']:.6g} with "
                         f"{gof['dof']:.4g} effective degrees of freedom ({cv['noise_scale']} noise scale)")
            lines.append(line)
            if cv.get("noise_scale") == "pooled":
                lines.append(f"  {pooled_words(cv['name'], gof['dof'])}")
            for words in gof.get("misfit") or []:
                lines.append(f"    curve {cv['name']}: {words}")
            if gof.get("sigma_check"):
                lines.append(f"    curve {cv['name']}: {gof['sigma_check']}")
            for d in cv.get("not_determined") or []:
                combo = " + ".join(f"{v:.3g} {k}" for k, v in d["scaled"].items())
                lines.append(f"    curve {cv['name']} alone does not determine {combo}")
            dis = cv.get("disagreement")
            if dis is not None and dis["testable"]:
                lines.append(f"    against the other curves: {dis['test']} {dis['statistic']:.4g}, "
                             f"probability {dis['probability']:.3g}")
            elif dis is not None:
                lines.append(f"    against the other curves: not testable ({dis['reason']})")
        for cv in self.curves if several else []:
            own = (cv.get("disagreement") or {}).get("own")
            if own and own.get("probability") is not None and own["probability"] < MISFIT_PROBABILITY:
                lines.append(f"  curve {cv['name']}: the model does not fit this curve by itself (probability "
                             f"{own['probability']:.3g})")
        if self.misfit_all:
            ps = ", ".join(f"{cv['name']} {cv['disagreement']['own']['probability']:.3g}" for cv in self.curves)
            lines.append(f"  {NO_CURVE_WORDS.format(probabilities=ps)}")
        elif len(self.curves) == 2 and len(self.disagreeing) == 2:
            ps = [cv["disagreement"]["probability"] for cv in self.curves
                  if cv["disagreement"]["probability"] is not None]
            lines.append(f"  {pair_words(self.disagreeing[0], self.disagreeing[1], min(ps))}")
        else:
            for name in self.disagreeing:
                p = next(cv for cv in self.curves if cv["name"] == name)["disagreement"]["probability"]
                lines.append(f"  {disagree_words(name, p)}")
        lines.extend(warning_lines(self.warnings))
        return lines

    def serial_tested(self) -> bool:
        """Whether any curve's residuals were tested for correlation in row order."""
        gofs = [self.goodness_of_fit] + [cv.get("goodness_of_fit") for cv in self.curves]
        return any(((g or {}).get("correlation") or {}).get("tested") for g in gofs)


def warning_lines(warnings: list) -> list:
    """The report's line of each of the fit's own warnings, with its acknowledgement when the spec gives one."""
    out = []
    for w in warnings:
        said = f" (acknowledged: {w['acknowledged']})" if w.get("acknowledged") else ""
        out.append(f"  warning {w['code']} at {w['path']}{said}: {w['message']}")
    return out


def left_out_line(left_out: list, fitted: int, several: bool) -> str:
    """The report's line of the points left out: which, how many of all the rows given, and why."""
    total = fitted + len(left_out)
    if not left_out:
        return f"left out: none of {total} points"
    items = []
    for e in left_out:
        name = f"{e['curve']}/{e['name']}" if several else e["name"]
        where = f" (line {e['line']})" if e.get("line") is not None else ""
        items.append(f"{name}{where}: {e['reason']}")
    return f"left out: {len(left_out)} of {total} points (not in the fit): " + "; ".join(items)


def pooled_words(name: str, dof: float) -> str:
    return (f"curve {name} has {dof:.3g} effective degrees of freedom (fewer than {POOLED_DOF}): it takes the pooled "
            "noise scale")


NO_CURVE_WORDS = ("the model fits none of the curves by itself (probabilities {probabilities}): the model is wrong for "
                  "all of them, or sigma is understated")


def pair_words(a: str, b: str, probability: float) -> str:
    return (f"curves {a} and {b} disagree (probability {probability:.3g}): with two curves the data cannot tell which "
            "one is wrong")


def disagree_words(name: str, probability: float) -> str:
    return (f"curve {name} disagrees with the other curves (probability {probability:.3g}): the estimates combine "
            "data that do not agree")


# -- the driver -------------------------------------------------------------------------------------

def _prepare(spec, model, workers=None):
    """The fit's checks before any run: (spec, curves, parameters, rows, settings, jacobian, max_nodes, warnings)."""
    spec, tree, function, max_nodes, base = _load(spec, model)
    if "curves" not in spec:
        if workers is not None and function is not None:
            raise FitError("workers", "a callable model is evaluated in this process; workers run document models only")
        parameters = _parameters(spec, tree)
        curves, warnings = _curves(spec, tree, function, base)
        curves[0].takes = list(range(len(parameters)))
        curves[0].paths = {j: p.path for j, p in enumerate(parameters)}
    else:
        curves, warnings = _curves(spec, tree, function, base)
        if workers is not None and curves[0].function is not None:
            raise FitError("workers", "a callable model is evaluated in this process; workers run document models only")
        parameters = _curve_parameters(spec, curves)
        _case_conflicts(spec, curves, parameters)
    rows = [r for cv in curves for r in cv.rows]
    settings = _settings(spec, parameters, rows, sum(len(cv.takes) + 1 for cv in curves))
    settings["accept"] = _accept(spec, curves, "curves" in spec)
    jac = _curve_jacobian(spec, curves)
    _acknowledge_rows(warnings, curves, settings["accept"], "curves" in spec)
    return spec, curves, parameters, rows, settings, jac, max_nodes, warnings


def _strict_models(m) -> list:
    """The general strict rule's check of each curve's document: [(code, path, where)] of its warnings nobody
    acknowledged (and assumed library data). A strict fit refuses them after it has finished (amendment 6)."""
    from . import Document
    from .diagnostics import STRICT_INFOS, exit_code
    out = []
    for cv in m.curves:
        if cv.tree is None:
            continue
        found = list(Document.from_dict(cv.tree).diagnostics)
        if exit_code(found, True) != 3:
            continue
        where = "the model" + (f" of curve {cv.name!r}" if len(m.curves) > 1 else "")
        out += [(d.code, d.path or "", where) for d in found
                if (d.severity == "warning" and d.acknowledged is None) or d.code in STRICT_INFOS]
    return out


def _strict_refusal(result: "FitResult", documents: list) -> FitError | None:
    """``E-FIT-STRICT`` carrying the finished ``result``, when a model document, a run or the fit gave a warning nobody
    acknowledged: each code once at its path, with where it came from and how many runs gave it (fit amendments 6
    and 6c)."""
    found: dict = {}                                   # (code, path) -> [sources]
    for code, path, where in documents:
        found.setdefault((code, path), [])
        if where not in found[(code, path)]:
            found[(code, path)].append(where)
    for w in result.run_warnings:
        if w.get("acknowledged") is None:
            found.setdefault((w["code"], w["path"]), []).append(f"{w['runs']} run{'s' if w['runs'] != 1 else ''}")
    said = [f"{code} at {path} ({'; '.join(where)})" for (code, path), where in found.items()]
    first = next(iter(found))[1] if found else None
    for w in result.warnings:
        if w.get("acknowledged") is None:
            first = first if first is not None else (w.get("path") or "").removesuffix(".data")
            said.append(f"{w['code']} at {w.get('path') or 'data'} (the fit): {w['message']}")
    if not said:
        return None
    error = FitError(first or "data", "the fit finished, then strict refused its unacknowledged warnings: "
                     + "; ".join(said) + "; acknowledge each with accept (in the document for the model's and the "
                     "runs' warnings, in the spec for the fit's own), or fit without strict", STRICT_CODE)
    error.result = result
    return error

def _accept_map(entry, at: str) -> dict:
    """{code: reason} of one ``accept`` mapping, in the shared form of a physics entry's ``accept``, for the fit's own
    warnings (``FIT_WARNINGS``; fit amendment 6c adds W-FIT-REPEATED-ROWS to W-FIT-CORRELATED)."""
    if entry is None:
        return {}
    _require(entry, dict, at, f"{{code: reason}}, as a physics entry's accept: {{\"{SERIAL_CODE}\": \"why\"}}")
    out = {}
    for code, reason in entry.items():
        if code not in FIT_WARNINGS:
            raise FitError(f"{at}.{code}", f"the fit acknowledges only {' and '.join(FIT_WARNINGS)}; got {code!r} (a "
                                           "document run's warning is acknowledged with accept in the document)")
        if reason is None:
            continue
        if not isinstance(reason, str) or not reason.strip() or len(reason) > MAX_REASON:
            raise FitError(f"{at}.{code}", f"must say why, in 1 to {MAX_REASON} characters")
        out[code] = reason
    return out


def _accept(spec: dict, curves: list, several: bool) -> dict:
    """{curve name, or None for every curve: {code: reason}}: the fit's own warnings it acknowledges, from the spec's
    ``accept`` (every curve) and, with several curves, each curve's own ``accept``. Both take the shared form of a
    physics entry's ``accept``, ``{code: reason}``."""
    out: dict = {}
    found = _accept_map(spec.get("accept"), "accept")
    if found:
        out[None] = found
    if several:
        for c, (cv, entry) in enumerate(zip(curves, spec["curves"])):
            found = _accept_map(entry.get("accept"), f"curves[{c}].accept")
            if found:
                out[cv.name] = found
    return out


def accepted(accept: dict, curve, code: str):
    """The reason that acknowledges ``code`` for ``curve`` (a curve's own accept first, then the spec's), or None."""
    return (accept.get(curve) or {}).get(code, (accept.get(None) or {}).get(code))


def _acknowledge_rows(warnings: list, curves: list, accept: dict, several: bool) -> None:
    """A repeated row's warning takes the reason its own curve's accept, or the spec's, gives (fit amendment 6c)."""
    for w in warnings:
        if w["code"] != REPEATED_ROWS:
            continue
        found = re.match(r"curves\[(\d+)\]", w["path"])
        curve = curves[int(found.group(1))].name if found and several else None
        reason = accepted(accept, curve, REPEATED_ROWS)
        if reason is not None:
            w["acknowledged"] = reason

def fit(spec, model=None, workers=None, on_run=None, strict=False) -> FitResult:
    """Fit the parameters ``spec`` describes to its data (a dict, or a JSON file whose ``model`` and data
    CSV are relative to it).

    ``model`` (a document dict, a ``Document``, a path or a callable ``f({name: SI float}) -> {result:
    number or list}``) replaces the spec's ``model``. Raises ``FitError`` (a ``DocumentError``) for a spec
    it cannot run, before any run, and for a data row whose result the first run does not hold as a
    scalar (at that run).

    ``workers``: None runs every point here; N runs each Jacobian's points (and every other run) in N
    worker processes (``simcase.run_points``), with the same result bit for bit as a serial run at one
    BLAS thread. A callable model is evaluated here and takes no workers.

    Every warning of a document run is in the result's ``run_warnings``. ``strict`` follows the general strict rule:
    the fit runs to its end as without strict, then a warning that a model document, a run or the fit gave and
    nobody acknowledged (``accept``) raises ``FitError`` (code ``E-FIT-STRICT``), which carries the finished result as
    ``.result``."""
    import numpy as np
    from .optimization import OptimizationError, _starts
    from .points import check_workers
    began = time.perf_counter()
    if not isinstance(strict, bool):
        raise FitError("strict", f"strict is true or false; got {strict!r}")
    try:
        workers = check_workers(workers)
    except DocumentError as exc:
        raise FitError("workers", str(exc).split(": ", 1)[-1]) from None
    spec, curves, parameters, rows, settings, jac, max_nodes, warnings = _prepare(spec, model, workers)
    try:
        starts = _starts(spec, len(parameters))
    except OptimizationError as exc:
        raise FitError(exc.spec_path, _words(exc)) from None
    first = [p.scaled(p.start) for p in parameters]
    points = [first] + (starts[2] if starts is not None else [])
    m = _Model(curves, parameters, max_nodes, workers, settings["absolute"])
    m.v2 = "curves" in spec or "left_out" in spec
    m.spec_keys = set(spec)
    m.warnings = warnings
    m.on_run = on_run
    m.strict = strict
    documents = _strict_models(m) if strict else []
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
                if len(m.curves) > 1:                     # at the fitted point: linearity tested again there
                    if key not in m.final_jacobians:
                        m.final_jacobians[key] = m.several_jacobian(x, jac, retest=True)
                    return m.final_jacobians[key]
                if key not in best["jacobians"]:
                    pts, combine = _difference_points(np.asarray(x, dtype=float), jac["step"], jac["scheme"])
                    got = m.evaluate([x, *pts])
                    best["jacobians"][key] = combine(got[0], got[1:])
                return best["jacobians"][key]
            try:
                _polish(m, best, parameters, jacobian_at)
            except _Stop as stop:
                best["status"], best["message"] = stop.status, str(stop)

            def jacobian_final(x):
                """At the optimum, each step relative to the parameter's value (amendment 5, section 3)."""
                factors = _value_factors(parameters, x)
                jac["covariance_steps"] = [float(jac["step"] * f) for f in factors]
                key = ("value", m.key(x))
                if len(m.curves) > 1:
                    if key not in m.final_jacobians:
                        m.final_jacobians[key] = m.several_jacobian(x, jac, retest=True, factors=factors)
                    return m.final_jacobians[key]
                if key not in best["jacobians"]:
                    pts, combine = _difference_points(np.asarray(x, dtype=float), jac["step"] * factors, jac["scheme"])
                    got = m.evaluate([x, *pts])
                    best["jacobians"][key] = combine(got[0], got[1:])
                return best["jacobians"][key]
        if best is not None and best["status"] == "converged":
            try:
                uncertainty = _uncertainty(m, parameters, rows, best["x"], best["active"], jacobian_final, settings,
                                           jac)
            except _Stop as stop:
                best["status"], best["message"] = stop.status, str(stop)
                uncertainty = None
        if best is not None and best["status"] == "converged" and uncertainty is not None:
            unseen = _unseen(m, parameters, best, uncertainty, jac)
            if unseen:
                uncertainty["stopped_early"] = unseen
            if uncertainty.get("stopped_early"):
                best["status"], best["message"] = "not_converged", uncertainty["stopped_early"]
                uncertainty = None
    finally:
        m.close()
    at = m.final_linear.get(m.key(best["x"])) if best is not None and best.get("x") is not None else None
    if len(m.curves) > 1 and at is not None:
        jac["linear"] = {cv.name: [parameters[j].name for j in cv.takes if at.get((cv.index, j))] for cv in m.curves}
    result = _result(m, parameters, rows, settings, jac, searches, best, uncertainty, began)
    refusal = _strict_refusal(result, documents) if strict else None
    if refusal is not None:
        raise refusal
    return result


def _misfit(data, sigma, model) -> dict:
    """The runs test on the residual signs (two-sided, normal approximation; rows in their order) and the explained
    fraction R² = 1 - sum w r^2 / sum w (y - ybar_w)^2 (w = 1/sigma^2, or 1) of one curve, and their words."""
    import numpy as np
    from scipy import stats
    data, model = np.asarray(data, dtype=float), np.asarray(model, dtype=float)
    w = np.ones(data.size) if sigma is None else 1.0 / np.asarray(sigma, dtype=float) ** 2
    r = model - data
    out = {"runs": None, "explained": None, "words": []}
    signs = np.sign(r)
    signs = signs[signs != 0]
    n1, n2 = int(np.sum(signs > 0)), int(np.sum(signs < 0))
    if r.size >= RUNS_ROWS and n1 and n2:
        n = n1 + n2
        count = 1 + int(np.sum(signs[1:] != signs[:-1]))
        expected = 2 * n1 * n2 / n + 1
        variance = 2 * n1 * n2 * (2 * n1 * n2 - n) / (n * n * (n - 1))
        p = float(2 * stats.norm.sf(abs(count - expected) / math.sqrt(variance))) if variance > 0 else 1.0
        out["runs"] = {"runs": count, "expected": expected, "probability": p}
        if p < MISFIT_PROBABILITY:
            out["words"].append(f"the residuals' signs are not in random order (runs test: {count} runs, "
                                f"{expected:.3g} expected, p = {p:.3g}): {MISFIT_TAIL}")
    mean = float(np.sum(w * data) / np.sum(w))
    total = float(np.sum(w * (data - mean) ** 2))
    if r.size >= EXPLAINED_ROWS and total > 0:
        explained = 1.0 - float(np.sum(w * r ** 2)) / total
        out["explained"] = explained
        if explained <= 0:
            out["words"].append(f"the model at the fitted values is no closer to the data than their mean (explained "
                                f"fraction R² = {explained:.3g}): {MISFIT_TAIL}")
    return out


# -- correlated residuals: Durbin-Watson with the fit's own null (registration and amendment 1 of the study) ------

def _imhof(lam) -> float | None:
    """P(sum lam_k chi2_1 <= 0) by Imhof's integral; None when the integral does not reach SERIAL_ERROR."""
    import warnings as _w
    import numpy as np
    from scipy import integrate
    lam = np.asarray(lam, dtype=float)
    top = float(np.max(np.abs(lam))) if lam.size else 0.0
    if top == 0.0:
        return None
    lam = lam / top
    lam = lam[np.abs(lam) > 1e-14]
    if lam.min() >= 0:
        return 0.0
    if lam.max() <= 0:
        return 1.0

    def f(u):
        if u == 0.0:
            return 0.5 * float(np.sum(lam))
        theta = 0.5 * float(np.sum(np.arctan(lam * u)))
        log_rho = 0.25 * float(np.sum(np.log1p((lam * u) ** 2)))
        return 0.0 if log_rho > 700 else math.sin(theta) / (u * math.exp(log_rho))
    with _w.catch_warnings():
        _w.simplefilter("error", integrate.IntegrationWarning)
        try:
            value, error = integrate.quad(f, 0.0, math.inf, limit=1000, epsabs=SERIAL_ERROR / 10, epsrel=0.0)
        except integrate.IntegrationWarning:
            return None
    if not error <= SERIAL_ERROR:
        return None
    return float(min(1.0, max(0.0, 0.5 - value / math.pi)))


def _difference(x):
    """D x for the first-difference matrix D ((n-1) x n) of the rows, column by column."""
    return x[1:] - x[:-1]


def _serial_basis(sigma):
    """(G = L^T A L, the eigenvalues s of sigma kept, or the eigenvalues of G when sigma is a projection) for
    sigma = L L^T, L = Q sqrt(s) over the eigenvalues above 1e-10 of the largest."""
    import numpy as np
    s, q = np.linalg.eigh(sigma)
    keep = s > 1e-10 * s.max()
    L = q[:, keep] * np.sqrt(s[keep])
    DL = _difference(L)
    G = DL.T @ DL
    if np.allclose(s[keep], 1.0, rtol=0.0, atol=1e-9):    # a projection: the eigenvalues of G - d I are mu - d
        return G, s[keep], np.linalg.eigvalsh(0.5 * (G + G.T))
    return G, s[keep], None


def _serial_exact(sigma, d: float, basis=None) -> float | None:
    """P(e^T A e <= d e^T e) for e ~ N(0, sigma) (A = D^T D): the eigenvalues of L^T (A - d I) L, sigma = L L^T."""
    import numpy as np
    G, s, mu = _serial_basis(sigma) if basis is None else basis
    if mu is not None:
        return _imhof(mu - d)
    B = G - d * np.diag(s)
    return _imhof(np.linalg.eigvalsh(0.5 * (B + B.T)))


def _serial_moments(Dc, U, W, H, d: float) -> float:
    """The same probability from the first two moments of d (a beta law on [0, 4]), for sigma = Dc + Z C Z^T with
    Z = [U, W], C = [[H, -I], [-I, 0]], from traces only (no n x n matrix)."""
    import numpy as np
    from scipy import sparse, stats
    n, k = U.shape
    main = np.full(n, 2.0)
    main[0] = main[-1] = 1.0
    A = sparse.diags([main, -np.ones(n - 1), -np.ones(n - 1)], [0, 1, -1], format="csr")
    I = sparse.identity(n, format="csr")
    Dm = sparse.diags(Dc, format="csr")
    Z = np.hstack([U, W])
    C = np.block([[H, -np.eye(k)], [-np.eye(k), np.zeros((k, k))]])

    def tr1(X):
        return float((X @ Dm).diagonal().sum() + np.trace(C @ (Z.T @ (X @ Z))))

    def tr2(X, Y):
        XDY, YDX = X @ Dm @ Y, Y @ Dm @ X
        return float((XDY @ Dm).diagonal().sum() + np.trace(C @ (Z.T @ (YDX @ Z)))
                     + np.trace(C @ (Z.T @ (XDY @ Z))) + np.trace(C @ (Z.T @ (Y @ Z)) @ C @ (Z.T @ (X @ Z))))
    mu_n, mu_d = tr1(A), tr1(I)
    var_n, var_d = 2 * tr2(A, A), 2 * tr2(I, I)
    # E d = E N / E D and E d^2 = E N^2 / E D^2: exact when sigma is a projection (d is then independent of D)
    mean = mu_n / mu_d
    second = (var_n + mu_n ** 2) / (var_d + mu_d ** 2)
    var = second - mean ** 2
    m1, v = mean / 4, var / 16
    if not (0 < m1 < 1 and v > 0):
        return 1.0 if d >= mean else 0.0
    c = m1 * (1 - m1) / v - 1
    return float(stats.beta.cdf(d / 4, m1 * c, (1 - m1) * c))


def _serial(model: "_Model", rows, J, support: list, norms, tau: float, r, model_values, extra, settings: dict,
            jac: dict, moments: bool | None = None) -> list:
    """Each curve's Durbin-Watson test in row order against the fit's own linearized null, with Holm's step-down over
    the tested curves; {curve, order, d, phi, probability, method, tested, reason, flagged} each. The null projects
    onto the columns the fit moves at the optimum: the visible parameters not at a bound (``support``), their
    directions below ``tau`` dropped (amendment 5e's truncation)."""
    import numpy as np
    m = len(r)
    if model.single:
        sw, var = np.ones(m), np.ones(m)
    else:
        sw = np.sqrt(model.row_weight())
        var = np.ones(m)
        if extra is not None and extra.get("scale") is not None and not settings["absolute"]:
            rc0 = model.row_curve()
            for cv, s2 in zip(model.curves, extra["scale"]):
                var[rc0 == cv.index] = s2
    u = r / sw
    if support:
        cols = list(support)
        Jn = J[:, cols] / norms[cols]
        A = _truncated(Jn, tau)[0]
        U = (Jn / sw[:, None]) @ A                    # the fit's projection P = U V^T (sigma-scaled rows)
        V = Jn * sw[:, None]
    else:
        U = V = np.zeros((m, 0))
    H = V.T @ (V * var[:, None])
    y = np.array([row.value_si for row in rows])
    rc = model.row_curve()
    exact = (m <= SERIAL_EXACT_ROWS) if moments is None else not moments
    # amendment 4: with two curves or more each curve is judged on its own Jacobian. Its residuals are projected off
    # its own columns, where another curve's pull on a shared parameter lies, and the null is that projection's
    # complement: exact for white noise of any scale, with no noise scale estimated.
    own = len(model.curves) > 1
    Xall = (J[:, list(support)] / norms[list(support)]) / sw[:, None] if own and support else None
    out = []
    for cv in model.curves:
        idx = np.flatnonzero(rc == cv.index)
        entry = {"curve": cv.name, "order": "rows", "d": None, "phi": None, "probability": None,
                 "method": "exact" if exact else "moments", "tested": False, "reason": None, "flagged": False}
        out.append(entry)
        e = u[idx]
        n = idx.size
        if own:
            Q = _orthonormal(Xall[idx], tau) if Xall is not None else np.zeros((n, 0))
            e = e - Q @ (Q.T @ e)
            dof = float(n - Q.shape[1])
        else:
            dof = float(n - np.sum(U[idx] * V[idx]))
        noise = jac["output_noise"] if model.single else cv.noise
        rms = float(np.sqrt(np.mean((model_values[idx] - y[idx]) ** 2))) if n else 0.0
        floor = noise * float(np.sqrt(np.mean(model_values[idx] ** 2))) if n else 0.0
        if n < SERIAL_ROWS:
            entry["reason"] = f"fewer than {SERIAL_ROWS} rows"
            continue
        if dof < SERIAL_DOF:
            entry["reason"] = f"fewer than {SERIAL_DOF:g} degrees of freedom"
            continue
        if not rms > SERIAL_FLOOR * floor:
            entry["reason"] = "the residuals are at the model's output noise"
            continue
        d = float(np.sum(_difference(e) ** 2) / np.sum(e ** 2))
        entry.update(d=d, phi=1.0 - d / 2)
        Uc, Wc, Dc = U[idx], V[idx] * var[idx][:, None], var[idx]
        if own:                                       # sigma = I - Q Q^T = D - W U^T - U W^T + U H U^T
            Uc, Wc, Dc = Q, Q, np.ones(n)
        if own and exact:
            p = _serial_exact(np.eye(n) - Q @ Q.T, d)
        elif own:
            p = _serial_moments(Dc, Uc, Wc, np.eye(Q.shape[1]), d)
        elif exact:
            sigma = np.diag(Dc) - Wc @ Uc.T - Uc @ Wc.T + Uc @ H @ Uc.T
            p = _serial_exact(0.5 * (sigma + sigma.T), d)
        else:
            p = _serial_moments(Dc, Uc, Wc, H, d)
        if p is None:
            entry["reason"] = "the probability did not converge"
            continue
        entry.update(probability=p, tested=True)
    tested = sorted((e["probability"], k) for k, e in enumerate(out) if e["tested"])
    for rank, (p, k) in enumerate(tested):              # Holm's step-down at MISFIT_PROBABILITY over the tested curves
        if p < MISFIT_PROBABILITY / (len(tested) - rank):
            out[k]["flagged"] = True
        else:
            break
    return out


def serial_words(entry: dict, several: bool) -> str:
    """The sentence of a flagged curve (SERIAL_WORDS)."""
    return SERIAL_WORDS.format(of=f" of curve {entry['curve']}" if several else "", d=entry["d"], phi=entry["phi"],
                               p=entry["probability"])


def _result(m: _Model, parameters, rows, settings, jac, searches, best, unc, began) -> FitResult:
    import numpy as np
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
    serial = (unc or {}).get("serial") or []
    several = len(m.curves) > 1
    serial_warnings = []
    for c, entry in enumerate(serial):
        if entry["flagged"]:
            reason = accepted(settings.get("accept", {}), entry["curve"] if several else None, SERIAL_CODE)
            serial_warnings.append({"code": SERIAL_CODE, "path": f"curves[{c}].data" if several else "data",
                                    "message": serial_words(entry, several), "acknowledged": reason})
    if serial_warnings:                               # amendment 1, item 6: the intervals are marked too
        warning = CORRELATED_WARNING if warning is None else f"{warning}; {CORRELATED_WARNING}"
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
                elif len(m.curves) > 1 and unc.get("curves") and all(
                        p.name in b["unseen"] for cv, b in zip(m.curves, unc["curves"]) if j in cv.takes):
                    entry["flags"].append(JOINT_FLAG)
                elif p.name in unc.get("one_curve", {}):
                    named = unc["one_curve"][p.name]
                    entry["flags"].append(one_curve_flag(named["curve"], p.name, named["factor"]))
                    entry["one_curve"] = dict(named)          # factor None: the other curves do not check it
                se = unc["standard_error"][j]
                q = unc["quantiles"][j] if "quantiles" in unc else unc["quantile"]
                if m.v2:
                    entry["quantile"] = q if se is not None else None
                    nu = (unc.get("extra") or {}).get("nu")
                    free = [k for k in range(len(parameters)) if unc["standard_error"][k] is not None]
                    entry["dof"] = (None if se is None else nu[free.index(j)] if nu is not None and
                                    not settings["absolute"] else unc["dof"] if not settings["absolute"] else None)
                if se is not None:
                    scale = float(p.per_si())
                    entry["standard_error_si"] = se
                    entry["standard_error"] = se * abs(scale)
                    if q is not None:
                        half = q * se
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
    left_out, documents, disagreeing = [], [], []
    misfit_all = False
    if x is not None:
        model_values, r = m.cache[m.key(x)]
        if m.single:
            r = r * m.data_scale                         # in the data's units without sigma
            cost = float(0.5 * r @ r)
        else:
            cost = m.cost_of(r)
            r = r / np.sqrt(m.row_weight()) * np.array([cv.data_scale for cv in m.curves for _ in cv.rows])
        curve_of = [cv.name for cv in m.curves for _ in cv.rows]
        for i, row in enumerate(rows):
            residuals.append({"name": row.name, "result": row.result, "unit": row.unit_si or "1",
                              "data": row.value_si, "sigma": row.sigma_si, "model": float(model_values[i]),
                              "residual": float(r[i])})
            if m.v2:
                residuals[-1]["curve"] = curve_of[i]
        if "curves" not in m.spec_keys and m.tree is not None:
            document = m.point(m.key(x))
        elif "curves" in m.spec_keys:
            documents = [None if cv.tree is None else m.point(m.key(x), cv) for cv in m.curves]
    if m.v2:
        values = m.left_values.get(m.key(x)) if x is not None else None
        for c, cv in enumerate(m.curves):
            for k, row in enumerate(cv.left):
                model = None if values is None else float(values[c][k])
                residual = None
                if model is not None:
                    residual = (model - row.value_si) / row.sigma_si if row.sigma_si is not None else model - row.value_si
                left_out.append({"curve": cv.name, "name": row.name, "line": row.line, "result": row.result,
                                 "value": row.value, "unit": row.unit, "sigma": row.sigma, "value_si": row.value_si,
                                 "sigma_si": row.sigma_si, "unit_si": row.unit_si, "reason": cv.reasons[row.name],
                                 "model": model, "residual": residual})
    blocks = []
    if m.v2:
        blocks = unc["curves"] if unc is not None and "curves" in unc else [
            {"name": cv.name, "weight": cv.weight, "rows": len(cv.rows), "left_out": len(cv.left),
             "parameters": [parameters[j].name for j in cv.takes], "output_noise": cv.noise,
             "noise_source": cv.noise_source, "data_scale": None, "not_determined": [], "goodness_of_fit": None,
             "noise_scale": None, "disagreement": None} for cv in m.curves]
        flagged = [(b["disagreement"]["holm"]["round"], b["name"]) for b in blocks
                   if b.get("disagreement") and b["disagreement"].get("holm")]
        disagreeing.extend(name for _, name in sorted(flagged))
        # amendment 4a: with two curves the data cannot tell which one is wrong, so both are listed
        if len(m.curves) == 2 and disagreeing:
            disagreeing[:] = [cv.name for cv in m.curves]
        # amendment 4: with sigma, when the model fits no curve by itself, that is said instead of any disagreement
        owns = [b["disagreement"].get("own") for b in blocks if b.get("disagreement")]
        if (len(m.curves) > 1 and owns and len(owns) == len(m.curves)
                and all(o is not None and o["probability"] is not None and o["probability"] < MISFIT_PROBABILITY
                        for o in owns)):
            misfit_all = True
            disagreeing.clear()
        if unc is not None:
            for d in unc["not_determined"]:
                if len(d["parameters"]) == 1 and len(d.get("scaled", {})) == 1:
                    name = d["parameters"][0]
                    d["seen_by"] = [b["name"] for b in blocks if name in b.get("visible", [])]
    if unc is not None and unc.get("goodness_of_fit") is not None and residuals:
        place = 0
        for c, cv in enumerate(m.curves):
            part = residuals[place:place + len(cv.rows)]
            place += len(cv.rows)
            found = _misfit([e["data"] for e in part], None if part[0]["sigma"] is None else
                            [e["sigma"] for e in part], [e["model"] for e in part])
            if len(m.curves) == 1:
                unc["goodness_of_fit"].update(runs=found["runs"], explained=found["explained"], misfit=found["words"])
            elif c < len(blocks) and blocks[c].get("goodness_of_fit") is not None:
                blocks[c]["goodness_of_fit"].update(runs=found["runs"], explained=found["explained"],
                                                    misfit=found["words"])
        for c, entry in enumerate(serial):
            shown = {k: v for k, v in entry.items() if k != "curve"}
            if len(m.curves) == 1:
                unc["goodness_of_fit"]["correlation"] = shown
            elif c < len(blocks) and blocks[c].get("goodness_of_fit") is not None:
                blocks[c]["goodness_of_fit"]["correlation"] = shown
        for gof in [unc["goodness_of_fit"]] + [b["goodness_of_fit"] for b in blocks if b.get("goodness_of_fit")]:
            p = gof.get("probability")
            gof["sigma_check"] = TOO_GOOD_WORDS.format(p=p) if p is not None and p > TOO_GOOD_PROBABILITY else None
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
                     {"total_seconds": total, "run_seconds": m.run_seconds,
                      "probe": getattr(m, "probe_seconds", 0.0)}, document,
                     {} if unc is None else unc["identifiability"], None if unc is None else unc["goodness_of_fit"], warning,
                     FORMAT_V2 if m.v2 else FORMAT, blocks, left_out, disagreeing, list(m.warnings) + serial_warnings, documents,
                     m.warnings_list(x), INTERVAL_NOTE if any(cv.function is None for cv in m.curves) else None,
                     misfit_all)


# -- the public helpers of a fit's checks and differences (the Studio page uses only these) -----------------

def fit_check(spec, model=None) -> dict:
    """The fit's own checks of ``spec`` (and its data files) without a run: ``{"rows": m, "parameters": [...],
    "curves": [...], "jacobian": {...}, "warnings": [...]}``, each parameter with ``name``, ``path``, ``unit``,
    ``quantity``, ``lower``, ``upper`` (SI), ``range`` and the maps ``si(u)``, ``scaled(si)``, ``text(si)`` between
    the scaled box and the document; each curve with its ``name``, ``rows`` (fitted), ``left_out``, ``weight`` and
    ``parameters``; or ``FitError`` at its path, as ``fit`` would refuse it before any run."""
    from .optimization import OptimizationError, _starts
    spec, curves, parameters, rows, _settings_, jac, _nodes, warnings = _prepare(spec, model)
    try:
        _starts(spec, len(parameters))
    except OptimizationError as exc:
        raise FitError(exc.spec_path, _words(exc)) from None
    return {"rows": len(rows), "parameters": parameters,
            "curves": [{"name": cv.name, "rows": len(cv.rows), "left_out": len(cv.left), "weight": cv.weight,
                        "parameters": [parameters[j].name for j in cv.takes]} for cv in curves],
            "jacobian": {k: jac[k] for k in ("scheme", "step", "output_noise", "noise_source", "rule")},
            "warnings": list(warnings)}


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
