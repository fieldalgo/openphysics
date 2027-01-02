# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Uncertainty and sensitivity analysis: inputs with distributions, statistics and Sobol indices of outputs.

    from simcase import uncertainty, uncertainty_plan
    spec = {"model": "slab.json",
            "inputs": [{"name": "q", "path": "physics.heat1.inward_heat_flux.right",
                        "distribution": {"type": "lognormal", "median": "1e5 W/m^2", "sigma_log": 0.1}}],
            "outputs": [{"name": "T_max", "result": "maximum_temperature"}],
            "design": {"method": "sobol", "samples": 256, "replicates": 8, "seed": 1}}
    uncertainty_plan(spec)["total"]                 # the runs, before any run
    result = uncertainty(spec, out="uq")            # uq/uncertainty.json, uq/samples.jsonl
    result.statistics["T_max"]["mean"]              # {"value": ..., "interval": [lo, hi]}

A sample is a sweep point (``simcase.sweep_point``): the model document with each input's leaf replaced
by a quantity text, read by the public reader and run as the optimizer runs a point
(``optimization._run_point``); outputs are scalar entries of the run's ``summary.json``
(``optimization._scalar``). A model may instead be a Python callable that maps ``{name: SI array}`` to
``{output: array}``: everything but the evaluation is the same code.

Inputs are independent. A value is drawn in SI (each distribution's parameters converted exactly to
SI, then ``scipy.stats`` ``ppf`` of a design point in (0, 1)) and written as the shortest decimal text in
the input's unit that the reader reads back as that SI float. A spread (``std``) written in an offset
temperature unit is a difference (2 degC is 2 K).

The design is R independent replicates of a Latin hypercube or a scrambled Sobol sequence
(``scipy.stats.qmc``), their seeds spawned from one integer. Every interval is a Student t interval
over the replicate estimates. Sobol indices use the Saltelli 2010 layout (matrices A, B and AB_i,
N (d + 2) runs per replicate), the outputs centred by their replicate mean over all those rows, the
first-order estimator of Saltelli 2010 and the total estimator of Jansen, both divided by the
variance (ddof 0) of the A and B rows: SALib 1.6.0's computation. Morris screening (bounded inputs)
uses r one-at-a-time trajectories on a p-level grid; an elementary effect is
(y at the higher level - y at the lower) / delta, delta = p / (2 (p - 1)).

A failed sample is never dropped silently: it is listed by number and reason. With ``failures``
``"report"`` (the default) the statistics of its output are withheld; with ``"exclude"`` they use the
successful samples (a Sobol block or a Morris trajectory with a failed run is excluded whole) and say
that they are conditional on the run succeeding.

docs/packages/simcase/uncertainty.md has the rules.
"""

from __future__ import annotations

import copy
import hashlib
import inspect
import json
import math
import os
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable

from physmat import units

from .diagnostics import DocumentError, count_codes, summary_warnings

__all__ = ["uncertainty", "uncertainty_plan", "UncertaintyResult", "UncertaintyError", "DISTRIBUTIONS",
           "METHODS", "FORMAT"]

FORMAT = "simcase-uncertainty-v1"
#: the report's format when the spec has a surrogate (the uncertainty-propagation study); a spec without one keeps v1
FORMAT_V2 = "simcase-uncertainty-v2"
SAMPLES_FORMAT = "simcase-uncertainty-samples-v1"
#: each distribution's parameters, in the order they are written
DISTRIBUTIONS = {"normal": ("mean", "std"), "lognormal": ("median", "sigma_log"), "uniform": ("lower", "upper"),
                 "triangular": ("lower", "mode", "upper"), "truncated_normal": ("mean", "std", "lower", "upper")}
#: the parameters that are spreads: a difference of the input's quantity
SPREADS = ("std",)
#: the parameters that are plain numbers whatever the input's unit
NUMBERS = ("sigma_log",)
#: inputs of bounded support, the ones Morris screening takes
BOUNDED = ("uniform", "triangular", "truncated_normal")
METHODS = ("latin_hypercube", "sobol")
FAILURES = ("report", "exclude")
#: the smallest probability mass a truncated normal may keep
MIN_MASS = 1e-6
#: the fewest successful samples (or Sobol blocks, or Morris trajectories) a replicate's estimate takes
MIN_PER_REPLICATE = 2
#: an output whose standard deviation in a replicate is at most this many machine epsilons times its
#: largest magnitude varies only at round-off; its Sobol indices are withheld (max|y|, not the mean, so
#: an output centred on zero that does vary is not caught)
ROUND_OFF_MULTIPLE = 1024
ROUND_OFF = ROUND_OFF_MULTIPLE * 2.220446049250313e-16
DEFAULT_REPLICATES = 8
DEFAULT_CONFIDENCE = 0.95
DEFAULT_MAX_RUNS = 20_000
DEFAULT_QUANTILES = (0.05, 0.5, 0.95)
MORRIS_LEVELS = 4
CONDITIONAL = "conditional on the run succeeding: {k} of {n} samples failed and are excluded"
RULE_OF_THREE = ("no sample exceeds the threshold; the upper limit 3 / (N R) is a conservative figure from the rule "
                 "of three (which assumes independent samples), not an exact bound for this design")
RULE_OF_THREE_ALL = ("every sample exceeds the threshold; the lower limit 1 - 3 / (N R) is a conservative figure from "
                     "the rule of three (which assumes independent samples), not an exact bound for this design")
ONE_SAMPLE = ("every replicate counts the same number of samples above the threshold, so the replicates give no "
              "spread; the interval is the wider of one sample either side (+-1/N for N samples per replicate) and "
              "the Clopper-Pearson interval of all N R samples: conservative, and computed as if the samples were "
              "independent")

_SPEC_KEYS = {"model", "inputs", "outputs", "design", "analysis", "failures", "max_runs", "max_nodes", "surrogate"}
_SURROGATE_KEYS = {"method", "step"}
SURROGATE_METHODS = ("delta",)
#: the flag of a surrogate that curves within its steps, or that disagrees with the samples
SURROGATE_CODE = "W-UNCERTAINTY-SURROGATE"
#: a curvature ratio above this flags the surrogate (registration 3.2; amendment 1, item 1)
CURVATURE_LIMIT = 0.1
#: the mean of the surrogate disagrees with the samples' by more than this many sampling SDs (amendment 3: plain, not sqrt d)
MEAN_FLOOR = 0.1
#: the SD of the surrogate disagrees with the samples' by more than this fraction (registration 3.3)
SD_FLOOR = 0.05
#: the outer step in SDs: max(OUTER_STEP, OUTER_STEP h), reduced at the support (amendment 3a); an odd check needs t >= 1.1 h
OUTER_STEP = 1.5
OUTER_MIN = 1.1
#: the odd-curvature ratio above which the surrogate is flagged (amendment 3: a 5 % change of the slope at h = 1)
ODD_LIMIT = 0.04
#: the mean's bias, in SDs, and the inflation of the SD by the curvatures together, above which it is flagged
BIAS_LIMIT = 0.1
INFLATION_LIMIT = 0.05
FLAG_WORDS = ("the delta method's mean and standard deviation are first-order: the output curves within ±{h:g} σ of "
              "the inputs (curvature ratio {r:.3g} over one standard deviation along {direction}, above {limit:g}); its "
              "mean is biased and its spread can be off; sample the inputs")
BIAS_WORDS = ("the mean is biased by about {b:.2g} standard deviations of the output (the second differences add up)"
              "{skew}; sample the inputs")
INFLATION_WORDS = ("the curvatures together widen the output by about {p:.0f} % beyond the delta method's standard "
                   "deviation{skew}; sample the inputs")
ODD_WORDS = ("the output's slope changes between ±{h:g} σ and ±{t:.3g} σ along {direction} (odd-curvature ratio "
             "{r:.3g}, above {limit:g}): the standard deviation can be far off; sample the inputs")
NOT_MADE_WORDS = "the odd-curvature check along {direction} could not be made: a step beyond ±{h:g} σ leaves its support"
SKEW_WORDS = " (an estimate: {names} {verb} skewed)"
SUPPORT_WORDS = "the step μ ± {h:g} σ of {name} leaves its distribution's support"
FLAT_WORDS = "the output does not vary at the surrogate's points"
NO_SLOPE_WORDS = "the slope at the centre is zero, so the delta method gives no spread; sample the inputs"
FAILED_WORDS = "a surrogate run failed ({roles}); the surrogate is withheld"
DISAGREE_WORDS = "the delta method disagrees with the samples: {which}"
RANK_WORDS = "the surrogate and the samples rank {a} and {b} differently"
NORMAL_NOTE = "the central {level:g} % interval of the output if the output is normal (an assumption, not an estimate)"
_INPUT_KEYS = {"name", "path", "distribution"}
_OUTPUT_KEYS = {"name", "result"}
_DESIGN_KEYS = {"method", "samples", "replicates", "seed"}
_ANALYSIS_KEYS = {"sobol_indices", "morris", "quantiles", "exceedance", "confidence"}
_MORRIS_KEYS = {"trajectories", "levels"}

#: called after each recorded sample with its index (tests use it to interrupt a run); None: nothing
_after_sample: Callable[[int], None] | None = None


class UncertaintyError(DocumentError):
    """A spec the driver cannot run, named by its path in the spec (``inputs[0].distribution.std``)."""

    def __init__(self, path: str, message: str):
        super().__init__(f"{path}: {message}" if path else message)
        self.spec_path = path


def _require(value, kind, path: str, what: str):
    if not isinstance(value, kind) or isinstance(value, bool) and kind is not bool:
        raise UncertaintyError(path, f"must be {what}")
    return value


def _keys(entry: dict, allowed: set, path: str) -> None:
    unknown = sorted(set(entry) - allowed)
    if "correlation" in unknown:
        raise UncertaintyError(f"{path}.correlation" if path else "correlation",
                               "inputs are independent in this version; a correlation is not taken")
    if unknown:
        raise UncertaintyError(path, f"has unknown keys {unknown}; it takes {sorted(allowed)}")


def _number(value, path: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise UncertaintyError(path, f"must be a finite number; got {value!r}")
    return float(value)


# -- inputs ------------------------------------------------------------------------------------------

@dataclass
class _Input:
    name: str
    path: str | None              # None for a callable model
    quantity: str | None
    unit: str                     # the unit the parameters are written in ("1" for a callable's numbers)
    kind: str
    params: dict                  # SI floats
    scale: Fraction = Fraction(1)     # SI = scale * x + offset, x a number in ``unit``
    offset: Fraction = Fraction(0)

    def frozen(self):
        from scipy import stats
        p = self.params
        if self.kind == "normal":
            return stats.norm(loc=p["mean"], scale=p["std"])
        if self.kind == "lognormal":
            return stats.lognorm(s=p["sigma_log"], scale=p["median"])
        if self.kind == "uniform":
            return stats.uniform(loc=p["lower"], scale=p["upper"] - p["lower"])
        if self.kind == "triangular":
            width = p["upper"] - p["lower"]
            return stats.triang(c=(p["mode"] - p["lower"]) / width, loc=p["lower"], scale=width)
        return stats.truncnorm(a=(p["lower"] - p["mean"]) / p["std"], b=(p["upper"] - p["mean"]) / p["std"],
                               loc=p["mean"], scale=p["std"])

    def text(self, si: float) -> str | None:
        """The shortest text in ``unit`` that the reader reads as ``si`` (None for a callable's input)."""
        if self.path is None:
            return None
        from decimal import Decimal
        from .optimization import _decimal_text, shortest_text
        in_unit = (Fraction(si) - self.offset) / self.scale
        written = shortest_text(in_unit, self.unit, self.quantity, si)
        if written is None:
            # no text reads back: the quantity's own range refuses the value (a negative conductivity), so
            # the reader refuses the point too and the sample fails in the reader's words
            written = f"{_decimal_text(Decimal(repr(float(in_unit))))} {self.unit}"
        return written

    def describe(self) -> dict:
        return {"name": self.name, "path": self.path, "type": self.kind, "unit": self.unit,
                "parameters_si": dict(self.params)}

    def moments(self) -> tuple[float, float]:
        """(mean, standard deviation) in SI, from the family's closed form."""
        frozen = self.frozen()
        return float(frozen.mean()), float(frozen.std())

    def inside(self, value: float) -> bool:
        """Whether ``value`` lies inside the open support of the distribution."""
        low, high = self.frozen().support()
        return bool(low < value < high)


def _affine(unit: str, quantity: str, where: str) -> tuple[Fraction, Fraction]:
    """(scale, offset) of ``unit``: SI = scale * x + offset, exactly."""
    # two points the quantity's own range takes (a temperature, for one, has no 0 K)
    one, two = units.convert(f"1 {unit}", quantity), units.convert(f"2 {unit}", quantity)
    if not (one.ok and two.ok):
        raise UncertaintyError(where, f"{unit!r} is not a unit of {quantity}")
    scale = Fraction(two.exact) - Fraction(one.exact)
    return scale, Fraction(one.exact) - scale


def _parameter(raw, quantity: str | None, where: str, spread: bool, affine=None):
    """(SI value, unit text) of one parameter: a quantity text for a document input, a number for a
    callable's; a spread in an offset unit is a difference."""
    if quantity is None:
        return _number(raw, where), "1"
    if not isinstance(raw, str):
        raise UncertaintyError(where, f"must be a quantity text such as \"2 mm\"; got {raw!r}")
    read = units.convert(raw, quantity, path=where)
    if not read.ok:
        raise UncertaintyError(where, f"{read.error.message} ({read.error.code})")
    if not math.isfinite(read.value):
        raise UncertaintyError(where, f"{raw!r} is not finite")
    if spread:
        scale, _offset = _affine(read.unit_text, quantity, where)
        value = scale * units.exact_number(read.number_text)
        return float(value), read.unit_text
    return float(Fraction(read.exact)), read.unit_text


def _inputs(spec: dict, tree: dict | None) -> list[_Input]:
    entries = _require(spec.get("inputs"), list, "inputs", "a non-empty list of inputs")
    if not entries:
        raise UncertaintyError("inputs", "must name at least one input")
    out, names, leaves = [], set(), {}
    for i, entry in enumerate(entries):
        where = f"inputs[{i}]"
        _require(entry, dict, where, "an object")
        _keys(entry, _INPUT_KEYS, where)
        name = _require(entry.get("name"), str, f"{where}.name", "a name")
        if name in names:
            raise UncertaintyError(f"{where}.name", f"repeats the input name {name!r}")
        names.add(name)
        dist = _require(entry.get("distribution"), dict, f"{where}.distribution", "an object with a type")
        kind = dist.get("type")
        if kind not in DISTRIBUTIONS:
            raise UncertaintyError(f"{where}.distribution.type",
                                   f"{kind!r} is not one of {', '.join(DISTRIBUTIONS)}")
        wanted = DISTRIBUTIONS[kind]
        extra = sorted(set(dist) - set(wanted) - {"type"})
        missing = [k for k in wanted if k not in dist]
        if extra or missing:
            raise UncertaintyError(f"{where}.distribution", f"a {kind} input takes {', '.join(wanted)}"
                                   + (f"; missing {', '.join(missing)}" if missing else "")
                                   + (f"; unknown {', '.join(extra)}" if extra else ""))
        quantity = None
        path = entry.get("path")
        if tree is not None:
            path = _require(path, str, f"{where}.path", "a dotted document path")
            leaf, quantity = _resolve(tree, path, f"{where}.path")
            if leaf in leaves:
                first, first_path = leaves[leaf]
                raise UncertaintyError(f"{where}.path", f"input {name!r} ({path!r}) and input {first!r} "
                                       f"({first_path!r}) name the same value of the model; one value takes one "
                                       "input")
            leaves[leaf] = (name, path)
        elif path is not None:
            raise UncertaintyError(f"{where}.path", "a callable model's inputs have no document path")
        params, unit_texts = {}, {}
        for key in wanted:
            pw = f"{where}.distribution.{key}"
            if key in NUMBERS:
                params[key] = _number(dist[key], pw)
                continue
            params[key], unit_texts[key] = _parameter(dist[key], quantity, pw, key in SPREADS)
        if len(set(unit_texts.values())) > 1:
            raise UncertaintyError(f"{where}.distribution", "writes its parameters in "
                                   f"{', '.join(sorted(set(unit_texts.values())))}; write them in one unit")
        unit = next(iter(unit_texts.values()), "1")
        scale, offset = (Fraction(1), Fraction(0)) if quantity is None else _affine(unit, quantity, where)
        if kind == "lognormal" and offset != 0:
            raise UncertaintyError(f"{where}.distribution", f"a lognormal input in {unit} (an offset unit) is not "
                                   "taken: ln of an offset temperature is not meant; write it in K")
        _check(kind, params, f"{where}.distribution")
        out.append(_Input(name, path, quantity, unit, kind, params, scale, offset))
    return out


def _resolve(tree: dict, path: str, where: str) -> tuple[tuple, str]:
    """(the leaf's identity, its registry quantity) by the sweep's own path rule, so two spellings of
    one leaf are one leaf (a boundary name with dots, the reader's quoted spelling)."""
    from .sweep import _leaf, _material_slot, _spellings, about_a_vector, leaf_slot
    if not _spellings(tree, path) and not about_a_vector(tree, path):      # of a vector, _leaf gives the path to write
        raise UncertaintyError(where, f"{path!r} names nothing in the model")
    try:
        holder, key = _leaf(tree, path)
    except DocumentError as exc:
        raise UncertaintyError(where, str(exc)) from None
    keys = _spellings(tree, path)[0]
    if keys[0] == "geometry":
        quantity = "length"
    elif keys[0] == "materials":
        slot = _material_slot(tree, keys)
        quantity = slot.get("quantity") if slot else None
    elif leaf_slot(tree, keys) is not None:
        quantity = leaf_slot(tree, keys)["quantity"]
    else:
        from .registry import kind_of_type
        from .slots import table_for
        entry = tree.get("physics", {}).get(keys[1])
        kind = kind_of_type(entry.get("type")) if isinstance(entry, dict) and isinstance(entry.get("type"), str) \
            else None
        found = table_for(kind).match(keys, tree) if kind is not None and kind.slots is not None else []
        quantity = found[0].get("quantity") if len(found) == 1 else None
    if not quantity:
        raise UncertaintyError(where, f"{path!r}: the quantity this value is read as is not known (its physics "
                                      "kind reads no format 0.3 slots)")
    return (id(holder), key), quantity


def _check(kind: str, p: dict, where: str) -> None:
    from scipy import stats
    for key in ("std", "sigma_log"):
        if key in p and not p[key] > 0:
            raise UncertaintyError(f"{where}.{key}", "must be above 0")
    if kind == "lognormal" and not p["median"] > 0:
        raise UncertaintyError(f"{where}.median", "must be above 0 (in SI)")
    if "lower" in p and not p["lower"] < p["upper"]:
        raise UncertaintyError(f"{where}.upper", "must be above lower")
    if kind == "triangular" and not p["lower"] <= p["mode"] <= p["upper"]:
        raise UncertaintyError(f"{where}.mode", "must be within [lower, upper]")
    if kind == "truncated_normal":
        a, b = (p["lower"] - p["mean"]) / p["std"], (p["upper"] - p["mean"]) / p["std"]
        mass = float(stats.norm.cdf(b) - stats.norm.cdf(a))
        if not mass >= MIN_MASS:
            raise UncertaintyError(where, f"the truncation keeps {mass:.3g} of the probability; at least {MIN_MASS} "
                                   "is needed")


# -- outputs, design, analysis -----------------------------------------------------------------------

@dataclass
class _Output:
    name: str
    result: str | None             # summary path (None for a callable)
    unit: str = "1"


def _outputs(spec: dict, callable_model: bool) -> list[_Output]:
    entries = _require(spec.get("outputs"), list, "outputs", "a non-empty list of outputs")
    if not entries:
        raise UncertaintyError("outputs", "must name at least one output")
    out, names = [], set()
    for i, entry in enumerate(entries):
        where = f"outputs[{i}]"
        _require(entry, dict, where, "an object")
        _keys(entry, _OUTPUT_KEYS, where)
        name = _require(entry.get("name"), str, f"{where}.name", "a name")
        if name in names:
            raise UncertaintyError(f"{where}.name", f"repeats the output name {name!r}")
        names.add(name)
        result = entry.get("result")
        if callable_model:
            if result is not None:
                raise UncertaintyError(f"{where}.result", "a callable model names its outputs; give no result path")
        else:
            result = _require(result, str, f"{where}.result", "a dotted path into the run's summary.json")
        out.append(_Output(name, result))
    return out


@dataclass
class _Design:
    method: str
    samples: int
    replicates: int
    seed: int


@dataclass
class _Surrogate:
    method: str
    step: float


def _surrogate(spec: dict) -> _Surrogate | None:
    """The spec's surrogate (the delta method, registration 3.2), or None."""
    s = spec.get("surrogate")
    if s is None:
        return None
    _require(s, dict, "surrogate", "an object {\"method\": \"delta\", \"step\": h}")
    _keys(s, _SURROGATE_KEYS, "surrogate")
    if s.get("method") not in SURROGATE_METHODS:
        raise UncertaintyError("surrogate.method", f"{s.get('method')!r} is not one of {', '.join(SURROGATE_METHODS)}")
    h = _number(s.get("step", 1.0), "surrogate.step")
    if not 0 < h <= 2:
        raise UncertaintyError("surrogate.step", f"must be in (0, 2] standard deviations; got {h!r}")
    return _Surrogate(s["method"], h)


def _design(spec: dict) -> _Design | None:
    if spec.get("design") is None and spec.get("surrogate") is not None:
        return None                                   # the surrogate alone: no sampling
    d = _require(spec.get("design"), dict, "design", "an object with method, samples and seed")
    _keys(d, _DESIGN_KEYS, "design")
    method = d.get("method")
    if method not in METHODS:
        raise UncertaintyError("design.method", f"{method!r} is not one of {', '.join(METHODS)}")
    samples = d.get("samples")
    if isinstance(samples, bool) or not isinstance(samples, int) or samples < 2:
        raise UncertaintyError("design.samples", "must be an integer of at least 2")
    if method == "sobol" and samples & (samples - 1):
        raise UncertaintyError("design.samples", f"{samples} is not a power of 2; a Sobol design takes 2, 4, 8, ...")
    replicates = d.get("replicates", DEFAULT_REPLICATES)
    if isinstance(replicates, bool) or not isinstance(replicates, int) or replicates < 2:
        raise UncertaintyError("design.replicates", "must be an integer of at least 2 (the intervals need two)")
    seed = d.get("seed")
    if isinstance(seed, bool) or not isinstance(seed, int) or seed < 0:
        raise UncertaintyError("design.seed", "must be a non-negative integer")
    return _Design(method, samples, replicates, seed)


@dataclass
class _Analysis:
    sobol_indices: bool
    morris: dict | None
    quantiles: tuple
    exceedance: dict
    confidence: float


def _analysis(spec: dict, outputs: list[_Output], inputs: list[_Input]) -> _Analysis:
    a = spec.get("analysis", {})
    _require(a, dict, "analysis", "an object")
    _keys(a, _ANALYSIS_KEYS, "analysis")
    sobol = a.get("sobol_indices", False)
    _require(sobol, bool, "analysis.sobol_indices", "true or false")
    morris = a.get("morris")
    if morris is not None:
        _require(morris, dict, "analysis.morris", "an object with trajectories (and levels), or null")
        _keys(morris, _MORRIS_KEYS, "analysis.morris")
        r = morris.get("trajectories")
        if isinstance(r, bool) or not isinstance(r, int) or r < 2:
            raise UncertaintyError("analysis.morris.trajectories", "must be an integer of at least 2")
        p = morris.get("levels", MORRIS_LEVELS)
        if isinstance(p, bool) or not isinstance(p, int) or p < 2 or p % 2:
            raise UncertaintyError("analysis.morris.levels", "must be an even integer of at least 2")
        for x in inputs:
            if x.kind not in BOUNDED:
                raise UncertaintyError("analysis.morris", f"input {x.name!r} is {x.kind} (unbounded); Morris takes "
                                       f"bounded inputs only: {', '.join(BOUNDED)}")
        morris = {"trajectories": r, "levels": p}
    quantiles = a.get("quantiles", list(DEFAULT_QUANTILES))
    _require(quantiles, list, "analysis.quantiles", "a list of probabilities")
    for i, q in enumerate(quantiles):
        if not 0 < _number(q, f"analysis.quantiles[{i}]") < 1:
            raise UncertaintyError(f"analysis.quantiles[{i}]", "must be between 0 and 1")
    confidence = _number(a.get("confidence", DEFAULT_CONFIDENCE), "analysis.confidence")
    if not 0 < confidence < 1:
        raise UncertaintyError("analysis.confidence", "must be between 0 and 1")
    exceedance = a.get("exceedance", {})
    _require(exceedance, dict, "analysis.exceedance", "an object {output: threshold}")
    known = {o.name for o in outputs}
    for name in exceedance:
        if name not in known:
            raise UncertaintyError(f"analysis.exceedance.{name}", f"names no output; the outputs are {sorted(known)}")
    return _Analysis(sobol, morris, tuple(float(q) for q in quantiles), dict(exceedance), confidence)


# -- the plan and the design points ------------------------------------------------------------------

def _parts(design: _Design, analysis: _Analysis, d: int) -> list[tuple[str, int]]:
    """(part, rows per replicate) in run order; Morris is one block of its own."""
    if analysis.sobol_indices:
        return [("A", design.samples), ("B", design.samples)] + [(f"AB{i}", design.samples) for i in range(d)]
    return [("moments", design.samples)]


def _plan(design: _Design | None, analysis: _Analysis, d: int, surrogate: _Surrogate | None = None,
          n_outputs: int = 1) -> dict:
    per = sum(n for _, n in _parts(design, analysis, d)) if design is not None else 0
    plan = {"replicates": design.replicates if design is not None else 0, "per_replicate": per,
            "sampling": per * (design.replicates if design is not None else 0)}
    plan["morris"] = analysis.morris["trajectories"] * (d + 1) if analysis.morris else 0
    plan["total"] = plan["sampling"] + plan["morris"]
    if surrogate is not None:                         # at most: an output's direction points are skipped when withheld
        plan["surrogate"] = surrogate_runs(d, n_outputs)
        plan["total"] += plan["surrogate"]
    return plan


def surrogate_runs(d: int, n_outputs: int) -> int:
    """The surrogate's runs: the centre and four per input (at h and at the outer step), and four along each output's
    direction; for one input the direction is the input's axis, so its points are reused (amendments 1 and 3a)."""
    return 4 * d + 1 + (4 * n_outputs if d > 1 else 0)


def _engine(kind: str, dim: int, rng):
    from scipy.stats import qmc
    cls = qmc.Sobol if kind == "sobol" else qmc.LatinHypercube
    arg = "rng" if "rng" in inspect.signature(cls.__init__).parameters else "seed"
    return cls(dim, **({"scramble": True} if kind == "sobol" else {}), **{arg: rng})


def _units(design: _Design, analysis: _Analysis, d: int):
    """The design points in (0, 1), in run order: replicate by replicate, part by part, row by row, as
    columns ``{"u", "part", "replicate", "row", "parts"}``; and the Morris trajectories
    ``[(trajectory, step, u, changed input or None, +1/-1)]``."""
    import numpy as np
    seeds = np.random.SeedSequence(design.seed).spawn(design.replicates + 1)
    n = design.samples
    parts = [p for p, _ in _parts(design, analysis, d)]
    blocks = []
    for r in range(design.replicates):
        rng = np.random.default_rng(seeds[r])
        dim = 2 * d if analysis.sobol_indices else d
        engine = _engine(design.method, dim, rng)
        x = engine.random_base2(int(math.log2(n))) if design.method == "sobol" else engine.random(n)
        if analysis.sobol_indices:
            a, b = x[:, :d], x[:, d:]
            blocks.extend([a, b])
            for i in range(d):
                ab = a.copy()
                ab[:, i] = b[:, i]
                blocks.append(ab)
        else:
            blocks.append(x)
    per = len(parts) * n
    total = per * design.replicates
    k = np.arange(total)
    rows = {"u": np.concatenate(blocks).reshape(total, d), "replicate": k // per, "part": (k % per) // n,
            "row": k % n, "parts": parts}
    morris = []
    if analysis.morris:
        rng = np.random.default_rng(seeds[-1])
        p, r = analysis.morris["levels"], analysis.morris["trajectories"]
        delta = p / (2 * (p - 1))
        grid = np.arange(p) / (p - 1)
        for t in range(r):
            x = rng.choice(grid, size=d)
            order = rng.permutation(d)
            morris.append((t, 0, x.copy(), None, 0))
            for s, i in enumerate(order, start=1):
                step = delta if x[i] + delta <= 1 + 1e-12 else -delta
                x = x.copy()
                x[i] = min(max(x[i] + step, 0.0), 1.0)
                morris.append((t, s, x.copy(), int(i), 1 if step > 0 else -1))
    return rows, morris


# -- evaluation --------------------------------------------------------------------------------------

def _si_values(inputs: list[_Input], u):
    """SI values of design points ``u`` (n x d): each input's ppf, in SI."""
    import numpy as np
    u = np.atleast_2d(np.asarray(u, dtype=np.float64))
    return {x.name: np.asarray(x.frozen().ppf(u[:, i]), dtype=np.float64) for i, x in enumerate(inputs)}


@dataclass
class _Model:
    tree: dict | None
    function: Callable | None
    max_nodes: int | None
    digest: str


def _load(spec, model) -> tuple[dict, _Model]:
    from .optimization import MAX_NODES
    base = None
    if isinstance(spec, (str, Path)):
        path = Path(spec)
        try:
            spec = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:                 # not JSON, or not UTF-8
            raise UncertaintyError("", f"cannot read the spec {str(path)!r}: {exc}") from None
        base = path.parent
    _require(spec, dict, "", "an object (the spec)")
    _keys(spec, _SPEC_KEYS, "")
    if model is None:
        if "model" not in spec:
            raise UncertaintyError("model", "is missing: name the model document")
        model = spec["model"]
        if isinstance(model, str) and base is not None:
            model = base / model
    elif "model" in spec:
        raise UncertaintyError("model", "is given twice: in the spec and as an argument")
    max_nodes = spec.get("max_nodes", MAX_NODES)
    if max_nodes is not None and (isinstance(max_nodes, bool) or not isinstance(max_nodes, int) or max_nodes < 1):
        raise UncertaintyError("max_nodes", "must be a positive integer, or null for no node limit")
    if callable(model) and not isinstance(model, (str, Path)) and not hasattr(model, "data"):
        name = getattr(model, "__qualname__", type(model).__name__)
        return spec, _Model(None, model, max_nodes, hashlib.sha256(f"callable {name}".encode()).hexdigest())
    if isinstance(model, (str, Path)):
        try:
            model = json.loads(Path(model).read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:                 # not JSON, or not UTF-8
            raise UncertaintyError("model", f"cannot read {str(model)!r}: {exc}") from None
    if hasattr(model, "data") and not isinstance(model, dict):
        model = model.data
    _require(model, dict, "model", "a document (an object) or a callable")
    tree = copy.deepcopy(model)
    return spec, _Model(tree, None, max_nodes, _digest(tree))


def _canonical(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False, default=str)


def _digest(value) -> str:
    return hashlib.sha256(_canonical(value).encode("utf-8")).hexdigest()


def _evaluate_document(model: _Model, inputs, outputs, values: dict, k: int, bound: dict):
    """(outputs {name: float}, error None, the run's open warning codes) or (None, words, []) of design row ``k``."""
    from .optimization import _run_point
    try:
        summary = _run_point(_document_point(model, inputs, values), model.max_nodes)
    except Exception as exc:                          # noqa: BLE001 - recorded and reported, never hidden
        return None, f"{type(exc).__name__}: {exc}", []
    return _read_outputs(summary, outputs, bound), None, summary_warnings(summary)


def _document_point(model: _Model, inputs, values: dict) -> dict:
    """The model with each input's text written at its leaf."""
    from .sweep import sweep_point
    point = model.tree
    for x in inputs:
        point = sweep_point(point, x.path, values[x.name]["text"], check=False)
    return point


def _read_outputs(summary: dict, outputs, bound: dict) -> dict:
    """{output: float} from a run's summary; the first run binds each output's unit."""
    from .optimization import _scalar
    got = {}
    for o in outputs:
        value, unit = _scalar_or_refuse(_scalar, summary, o)
        if o.name not in bound:
            bound[o.name] = unit
        got[o.name] = value
    return got


def _scalar_or_refuse(read, summary, o):
    from .optimization import OptimizationError
    try:
        return read(summary, o.result, f"outputs.{o.name}")
    except OptimizationError as exc:
        raise UncertaintyError(f"outputs.{o.name}", str(exc).split(": ", 1)[-1]) from None


def _evaluate_function(model: _Model, outputs, si: dict):
    """Outputs of all rows at once {name: array}, with per-row errors {row: words} when the call
    raises or returns a non-finite value: the rows are then evaluated one by one."""
    import numpy as np
    n = len(next(iter(si.values())))

    def call(values):
        got = model.function(values)
        if not isinstance(got, dict) or set(got) != {o.name for o in outputs}:
            raise UncertaintyError("outputs", f"the callable returned {sorted(got) if isinstance(got, dict) else got!r}; "
                                   f"the outputs are {[o.name for o in outputs]}")
        return {k: np.broadcast_to(np.asarray(v, dtype=np.float64), (len(next(iter(values.values()))),))
                for k, v in got.items()}
    try:
        got = call(si)
        if all(np.isfinite(v).all() for v in got.values()):
            return got, {}
    except UncertaintyError:
        raise
    except Exception:                                 # noqa: BLE001 - found row by row below
        pass
    got = {o.name: np.full(n, np.nan) for o in outputs}
    errors = {}
    for j in range(n):
        try:
            one = call({k: v[j:j + 1] for k, v in si.items()})
        except UncertaintyError:
            raise
        except Exception as exc:                      # noqa: BLE001 - recorded and reported, never hidden
            errors[j] = f"{type(exc).__name__}: {exc}"
            continue
        bad = [k for k, v in one.items() if not np.isfinite(v[0])]
        if bad:
            errors[j] = f"the output {bad[0]} is not finite"
            continue
        for k, v in one.items():
            got[k][j] = v[0]
    return got, errors


# -- statistics --------------------------------------------------------------------------------------

def _interval(estimates, confidence: float) -> dict:
    """Mean of the replicate estimates and its Student t interval."""
    import numpy as np
    from scipy import stats
    e = np.asarray(estimates, dtype=np.float64)
    m = float(e.mean())
    half = float(stats.t.ppf(0.5 + confidence / 2, len(e) - 1) * e.std(ddof=1) / math.sqrt(len(e)))
    return {"value": m, "interval": [m - half, m + half], "replicates": [float(v) for v in e]}


def _beyond(q: float, n: int) -> str | None:
    """Why the quantile q is withheld for n samples per replicate, or None: Hazen's plotting positions (k - 0.5)/n run
    from 1/(2n) to 1 - 1/(2n), and a q outside them would return the smallest or largest sample. Exact in rationals."""
    f, edge = Fraction(repr(q)), Fraction(1, 2 * n)
    if edge <= f <= 1 - edge:
        return None
    needed = math.ceil(1 / (2 * min(f, 1 - f)))
    outer = 1 - edge if f > Fraction(1, 2) else edge
    return (f"q = {q!r} lies beyond the outermost plotting position {float(outer)!r} of N = {n} samples per "
            f"replicate (the smallest replicate); it needs at least {needed} samples per replicate")


def _beside(q: float, n: int) -> str | None:
    """Why the interval of the quantile q is withheld for n samples per replicate, or None: for
    1/(2n) <= min(q, 1 - q) < 3/(2n) the estimate interpolates with the outermost sample and is biased, and more
    replicates only narrow the interval around it (amendment 1, R3). Exact in rationals."""
    f = Fraction(repr(q))
    m = min(f, 1 - f)
    if m >= Fraction(3, 2 * n):
        return None
    needed = math.ceil(3 / (2 * m))
    return (f"q = {q!r} uses the outermost samples of N = {n} per replicate (the smallest replicate), so the estimate "
            f"is biased; an interval needs at least {needed} samples per replicate")


def _quantile(per_replicate: list, q: float, c: float) -> dict:
    import numpy as np
    n = min(len(y) for y in per_replicate)
    why = _beyond(q, n)
    if why is not None:
        return {"value": None, "interval": None, "replicates": None, "withheld": why}
    found = _interval([np.quantile(y, q, method="hazen") for y in per_replicate], c)
    beside = _beside(q, n)
    if beside is not None:
        found["interval"] = None
        found["interval_withheld"] = beside
    return found


def _moments(per_replicate: list, analysis: _Analysis, threshold, unit: str, n_rows: int) -> dict:
    """Statistics of one output from the replicate samples ``[array]``."""
    c = analysis.confidence
    out = {"unit": unit, "mean": _interval([y.mean() for y in per_replicate], c),
           "std": _interval([y.std(ddof=0) for y in per_replicate], c),
           "quantiles": {repr(q): _quantile(per_replicate, q, c) for q in analysis.quantiles}}
    if threshold is not None:
        fractions = [float((y > threshold[0]).mean()) for y in per_replicate]
        found = _interval(fractions, c)
        if found["interval"] is not None:
            found["interval"] = [max(0.0, found["interval"][0]), min(1.0, found["interval"][1])]
        if not any(fractions):
            found = {"value": 0.0, "interval": [0.0, 3.0 / n_rows], "replicates": fractions, "note": RULE_OF_THREE}
        elif all(f == 1.0 for f in fractions):       # amendment 1: the mirror of the rule of three
            found = {"value": 1.0, "interval": [1.0 - 3.0 / n_rows, 1.0], "replicates": fractions,
                     "note": RULE_OF_THREE_ALL}
        elif len(set(fractions)) == 1:              # amendment 1, R4
            from scipy import stats
            step = 1.0 / min(len(y) for y in per_replicate)
            p = fractions[0]
            k = int(sum(int((y > threshold[0]).sum()) for y in per_replicate))
            alpha = 1.0 - c
            cp = (float(stats.beta.ppf(alpha / 2, k, n_rows - k + 1)), float(stats.beta.ppf(1 - alpha / 2, k + 1,
                                                                                            n_rows - k)))
            found = {"value": p, "interval": [max(0.0, min(p - step, cp[0])), min(1.0, max(p + step, cp[1]))],
                     "replicates": fractions, "note": ONE_SAMPLE}
        out["exceedance"] = {"threshold": threshold[1], **found}
    return out


class _Withheld(Exception):
    """A statistic that the samples cannot define; its words go into the report in its place."""


def _too_few(counts: list, what: str):
    """The words for a replicate with fewer than MIN_PER_REPLICATE successful samples, or None."""
    for r, c in enumerate(counts):
        if c < MIN_PER_REPLICATE:
            return (f"replicate {r} has {c} successful {what}; each replicate needs at least {MIN_PER_REPLICATE} "
                    f"(per replicate: {counts})")
    return None


def _indices(blocks: list, d: int, confidence: float) -> dict:
    """First-order and total Sobol indices of one output from each replicate's
    ``(yA, yB, [yAB_i])`` (rows excluded already)."""
    import numpy as np
    first, total = [[] for _ in range(d)], [[] for _ in range(d)]
    for r, (ya, yb, yab) in enumerate(blocks):
        centre = np.concatenate([ya, yb, *yab]).mean()
        a, b = ya - centre, yb - centre
        v = np.concatenate([a, b]).var(ddof=0)
        if not v > 0:
            raise _Withheld(f"the output's variance is zero in replicate {r}, so its indices are not defined")
        scale = float(np.max(np.abs(np.concatenate([ya, yb, *yab]))))
        if math.sqrt(v) <= ROUND_OFF * scale:
            raise _Withheld(f"the output varies only at round-off in replicate {r} (std {math.sqrt(v):.3g} <= "
                            f"{ROUND_OFF_MULTIPLE} eps max|y| = {ROUND_OFF * scale:.3g}), so its indices are not "
                            "defined")
        for i in range(d):
            ab = yab[i] - centre
            first[i].append(float(np.mean(b * (ab - a)) / v))
            total[i].append(float(0.5 * np.mean((a - ab) ** 2) / v))
    return {i: {"first": _interval(first[i], confidence), "total": _interval(total[i], confidence)}
            for i in range(d)}


def _morris(effects: list, names: list) -> dict:
    import numpy as np
    out = {}
    for i, name in enumerate(names):
        e = np.asarray(effects[i], dtype=np.float64)
        out[name] = {"mu": float(e.mean()), "mu_star": float(np.abs(e).mean()),
                     "sigma": float(e.std(ddof=1)) if len(e) > 1 else None, "trajectories": int(len(e))}
    return out


# -- the result --------------------------------------------------------------------------------------

class UncertaintyResult:
    """The plan, the failures, the statistics and the indices; every sample on request (``samples``),
    and the report as JSON data (``as_dict``, ``save``)."""

    def __init__(self, status, plan, failures, statistics, sobol_indices, morris, head, samples_of, count):
        self.status, self.plan, self.failures = status, plan, failures
        self.statistics, self.sobol_indices, self.morris = statistics, sobol_indices, morris
        self._head, self._samples_of, self.count = head, samples_of, count
        self._samples = None

    @property
    def samples(self) -> list[dict]:
        if self._samples is None:
            self._samples = self._samples_of()
        return self._samples

    @property
    def warnings(self) -> dict[str, int]:
        """{code: how many samples raised it}: the runs' warnings nobody acknowledged."""
        return dict(self._head.get("warnings", {}))

    @property
    def surrogate(self) -> dict:
        """{output: the delta method's estimates, flag and words, or {"withheld": words}} (a spec with a surrogate)."""
        return dict(self._head.get("surrogate", {}))

    @property
    def ranking(self) -> dict:
        """{output: {"surrogate": [...], "sampling": [...], "disagreements": [...]}}: the inputs by contribution."""
        return dict(self._head.get("ranking", {}))

    def as_dict(self) -> dict:
        return {**self._head, "samples": self.samples}

    def save(self, out) -> Path:
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        text = json.dumps(self.as_dict(), indent=1, allow_nan=False) + "\n"
        target, temporary = out / "uncertainty.json", out / "uncertainty.json.tmp"
        try:                                          # whole or not at all: an interrupt leaves no half file
            temporary.write_text(text, encoding="utf-8", newline="\n")      # the same bytes on Windows (no CRLF)
            os.replace(temporary, target)
        finally:
            temporary.unlink(missing_ok=True)
        return out

    def report(self) -> str:
        lines = [f"uncertainty {self.status}: {self.count} samples, {len(self.failures)} failed"]
        for name, s in self.statistics.items():
            if "withheld" in s:
                lines.append(f"  {name}: statistics withheld ({s['withheld']})")
                continue
            m, sd = s["mean"], s["std"]
            lines.append(f"  {name}: mean {m['value']:.6g} {s['unit']} [{m['interval'][0]:.6g}, {m['interval'][1]:.6g}], "
                         f"std {sd['value']:.6g}")
            if "note" in s:
                lines.append(f"    ({s['note']})")
            for q, entry in s.get("quantiles", {}).items():
                if entry.get("withheld"):
                    lines.append(f"    quantile {q} withheld ({entry['withheld']})")
                elif entry.get("interval_withheld"):
                    lines.append(f"    quantile {q} {entry['value']:.6g}, interval withheld "
                                 f"({entry['interval_withheld']})")
            if "exceedance" in s:
                e = s["exceedance"]
                line = (f"    P({name} > {e['threshold']}) {e['value']:.6g} [{e['interval'][0]:.6g}, "
                        f"{e['interval'][1]:.6g}]")
                lines.append(line + (f" ({e['note']})" if "note" in e else ""))
        for name, by_input in self.sobol_indices.items():
            if "withheld" in by_input:
                lines.append(f"  {name}: Sobol indices withheld ({by_input['withheld']})")
            for x, v in by_input.items():
                if isinstance(v, dict):
                    lines.append(f"  {name} / {x}: S {v['first']['value']:.4f}, S_T {v['total']['value']:.4f}")
        lines.extend(surrogate_lines(self._head))
        for code, count in self.warnings.items():
            if code == SURROGATE_CODE:
                lines.append(f"  {code} (unacknowledged) for {count} output(s)")
                continue
            lines.append(f"  {code} (unacknowledged) in {count} sample(s)")
        for f in self.failures:
            lines.append(f"  sample {f['index']} failed: {f['error']}")
        return "\n".join(lines)


def surrogate_lines(head: dict) -> list:
    """The report's lines of the surrogate, its check against the samples and the ranking (v2)."""
    lines = []
    units = {o["name"]: o["unit"] for o in head.get("outputs", [])}
    for name, s in head.get("surrogate", {}).items():
        unit = "" if units.get(name, "1") == "1" else f" {units[name]}"
        if "withheld" in s:
            lines.append(f"  {name}: delta method withheld ({s['withheld']})")
            continue
        notes = "".join(f"; {n}" for n in s.get("notes", []))
        lines.append(f"  {name}: delta method: mean {s['mean']:.6g}{unit}, std {s['std']:.6g}, interval "
                     f"[{s['interval'][0]:.6g}, {s['interval'][1]:.6g}] ({s['interval_note']}){notes}")
        for words in s["words"]:
            lines.append(f"    {words}")
    for name, c in head.get("surrogate_check", {}).items():
        lines.append(f"  {name}: delta against the samples: std ratio {c['std_ratio']:.4g}, mean shift "
                     f"{c['mean_shift_sd']:.3g} sampling standard deviations")
        if c["words"]:
            lines.append(f"    {c['words']}")
    for name, r in head.get("ranking", {}).items():
        for key, value, what in (("surrogate", "share", "first-order shares, delta method"),
                                 ("sampling", "first", "first-order Sobol indices")):
            if key in r:
                items = ", ".join(f"{e['input']} {e[value]:.2f}" + (" (not separated from "
                                  f"{' and '.join(e['not_separated'])})" if e["not_separated"] else "") for e in r[key])
                lines.append(f"  {name}: {items} ({what})")
        for words in r.get("disagreements", []):
            lines.append(f"    {words}")
    return lines


# -- the driver --------------------------------------------------------------------------------------

def _prepare(spec, model):
    spec, m = _load(spec, model)
    inputs = _inputs(spec, m.tree)
    outputs = _outputs(spec, m.function is not None)
    surrogate = _surrogate(spec)
    design = _design(spec)
    analysis = _analysis(spec, outputs, inputs)
    if design is None and (analysis.sobol_indices or analysis.morris or analysis.exceedance):
        raise UncertaintyError("analysis", "Sobol indices, Morris screening and exceedance need a design; the "
                                           "surrogate alone gives the mean, the standard deviation and the shares")
    failures = spec.get("failures", "report")
    if failures not in FAILURES:
        raise UncertaintyError("failures", f"{failures!r} is not one of {', '.join(FAILURES)}")
    max_runs = spec.get("max_runs", DEFAULT_MAX_RUNS)
    if isinstance(max_runs, bool) or not isinstance(max_runs, int) or max_runs < 1:
        raise UncertaintyError("max_runs", "must be a positive integer")
    plan = _plan(design, analysis, len(inputs), surrogate, len(outputs))
    if plan["total"] > max_runs:
        parts = f"{plan['sampling']} sampling runs ({plan['replicates']} replicates of {plan['per_replicate']})"
        if plan["morris"]:
            parts += f" and {plan['morris']} Morris runs"
        raise UncertaintyError("max_runs", f"the plan needs {plan['total']} runs: {parts}; the limit is {max_runs}")
    if m.function is None:
        for name, text in analysis.exceedance.items():
            _require(text, str, f"analysis.exceedance.{name}", "a quantity text such as \"350 K\"")
    else:
        for name, value in analysis.exceedance.items():
            _number(value, f"analysis.exceedance.{name}")
    return spec, m, inputs, outputs, design, analysis, failures, plan, surrogate


def uncertainty_plan(spec, model=None) -> dict:
    """The run budget of ``spec``, before any run: runs per replicate, sampling, Morris, total.
    Raises ``UncertaintyError`` for a spec the driver would refuse."""
    _spec, _m, _inputs_, _outputs_, _design_, _analysis_, _failures, plan, _surrogate_ = _prepare(spec, model)
    return plan


def _threshold(text, unit: str, name: str, result_path: str):
    """The exceedance threshold in the output's unit: (value, text)."""
    from .optimization import _quantities_for
    if not isinstance(text, str):
        return float(text), repr(text)
    for quantity in _quantities_for(unit, result_path):
        read = units.convert(text, quantity)
        if read.ok:
            return float(read.value), text
    raise UncertaintyError(f"analysis.exceedance.{name}", f"{text!r} is not a value in {unit}, the output's unit")


def uncertainty(spec, model=None, out=None, resume: bool = False, workers=None) -> UncertaintyResult:
    """Run the analysis ``spec`` describes (a dict, or a JSON file whose ``model`` is relative to it).

    ``model`` (a document dict, a ``Document``, a path or a callable) replaces the spec's ``model``.
    ``out``: a folder for ``samples.jsonl`` (written as the samples finish) and ``uncertainty.json``;
    ``resume``: continue the samples recorded there. Raises ``UncertaintyError`` for a spec it cannot
    run, before any run (an output path the first run's summary does not hold: after that run).

    ``workers``: None runs a document's samples here, one after another; N runs them in N worker
    processes (``simcase.run_points``), with the same report byte for byte. It is not part of the
    spec, so a run stopped with one number of workers resumes with another. A callable model is
    evaluated here in one call and takes no workers."""
    import numpy as np
    from .points import check_workers
    try:
        workers = check_workers(workers)
    except DocumentError as exc:
        raise UncertaintyError("workers", str(exc).split(": ", 1)[-1]) from None
    spec, m, inputs, outputs, design, analysis, failures_mode, plan, surrogate = _prepare(spec, model)
    if workers is not None and m.function is not None:
        raise UncertaintyError("workers", "a callable model is evaluated in this process in one call; workers run "
                                          "document models only")
    d = len(inputs)
    spec_digest = _digest({"spec": {k: v for k, v in spec.items() if k != "model"}, "model": m.digest})
    if design is not None:
        rows, morris_rows = _units(design, analysis, d)
    else:
        rows, morris_rows = {"u": np.zeros((0, d)), "replicate": np.zeros(0, dtype=np.int64),
                             "part": np.zeros(0, dtype=np.int64), "row": np.zeros(0, dtype=np.int64), "parts": []}, []
    sampling = len(rows["u"])
    u = np.concatenate([rows["u"], np.array([t[2] for t in morris_rows], dtype=np.float64).reshape(-1, d)])
    designed = len(u)
    si = _si_values(inputs, u)
    # the surrogate's points (registration 3.2): the centre and mu +- h sigma along each input, after the design's
    roles: list[str] = []
    steps: dict = {}                                  # the step of each surrogate point, in SDs
    support = None
    moments = {x.name: x.moments() for x in inputs}
    if surrogate is not None:
        h = surrogate.step
        for x in inputs:
            mu, sd = moments[x.name]
            if not (x.inside(mu - h * sd) and x.inside(mu + h * sd)):
                support = SUPPORT_WORDS.format(h=h, name=x.name)
                break
        if support is None:
            first = [[moments[x.name][0] for x in inputs]]
            roles.append("centre")
            for i, x in enumerate(inputs):
                outer = _outer_step(h, lambda s, x=x: x.inside(moments[x.name][0] + s * moments[x.name][1])
                                    and x.inside(moments[x.name][0] - s * moments[x.name][1]))
                for s, mark in ((h, ""), (outer, "+")):
                    if s is None:
                        continue
                    for sign in (1, -1):
                        point = list(first[0])
                        point[i] = moments[x.name][0] + sign * s * moments[x.name][1]
                        first.append(point)
                        roles.append(f"{x.name}{'+' if sign > 0 else '-'}{mark if sign > 0 else mark.replace('+', '-')}")
                        steps[roles[-1]] = s
            extra = np.array(first, dtype=np.float64)
            for j, x in enumerate(inputs):
                si[x.name] = np.concatenate([si[x.name], extra[:, j]])
    count = designed + len(roles)
    texts = ({x.name: [x.text(float(v)) for v in si[x.name]] for x in inputs} if m.function is None else None)
    ok = np.zeros(count, dtype=bool)
    y = {o.name: np.full(count, np.nan) for o in outputs}
    errors: dict[int, str] = {}
    warned: dict[int, list] = {}                      # the open warning codes of the runs that raised any
    bound: dict = {} if m.function is None else {o.name: "1" for o in outputs}

    def where(k: int) -> dict:
        if k < sampling:
            return {"part": rows["parts"][rows["part"][k]], "replicate": int(rows["replicate"][k]),
                    "row": int(rows["row"][k])}
        if k >= designed:
            return {"part": "surrogate", "role": roles[k - designed]}
        t = morris_rows[k - sampling]
        return {"part": "morris", "trajectory": t[0], "step": t[1]}

    def sample(k: int) -> dict:
        values = {x.name: {"si": float(si[x.name][k]), **({"text": texts[x.name][k]} if texts else {})}
                  for x in inputs}
        out_ = {"index": k, **where(k), "inputs": values}
        if k in warned:
            out_["warnings"] = warned[k]
        if ok[k]:
            out_.update(status="ok", outputs={o.name: float(y[o.name][k]) for o in outputs},
                        units={o.name: bound[o.name] for o in outputs})
        else:
            out_.update(status="failed", error=errors[k])
        return out_

    checked: set = set()

    def check_thresholds(_ignored) -> None:
        """An exceedance threshold is read as soon as its output's unit is bound (the first successful
        run), so a threshold in a wrong unit is refused before the other runs."""
        for o in outputs:
            if o.name in analysis.exceedance and o.name in bound and o.name not in checked:
                if m.function is None:
                    _threshold(analysis.exceedance[o.name], bound[o.name], o.name, o.result or "")
                checked.add(o.name)

    def record(k: int, got, error, codes=()) -> None:
        if codes:
            warned[k] = list(codes)
        if error is None:
            ok[k] = True
            for o in outputs:
                y[o.name][k] = got[o.name]
        else:
            errors[k] = error

    done: set[int] = set()
    deferred: list = []                               # recorded points along an output's direction, checked later
    log = None
    versions = _versions()
    head = None
    log_path = None
    if out is not None:
        folder = Path(out)
        folder.mkdir(parents=True, exist_ok=True)
        log_path = folder / "samples.jsonl"
        header = {"format": SAMPLES_FORMAT, "spec_sha256": spec_digest, "numpy": versions["numpy"],
                  "scipy": versions["scipy"]}
        if not resume and log_path.exists() and log_path.read_bytes().count(b"\n") > 1:
            raise UncertaintyError("out", f"{log_path} already holds samples; continue them with resume=True "
                                   "(--resume), or start again in another folder (or after deleting that file)")
        kept_lines, keep_bytes = _read_log(log_path) if resume and log_path.exists() else (None, 0)
        if kept_lines:
            head = kept_lines[0][1]
            if head.get("format") != SAMPLES_FORMAT or head.get("spec_sha256") != spec_digest:
                raise UncertaintyError("resume", f"{log_path} holds samples of another spec (sha256 "
                                       f"{head.get('spec_sha256')}); this spec is {spec_digest}")
            for number, kept in kept_lines[1:]:
                if (isinstance(kept, dict) and kept.get("part") == "surrogate"
                        and str(kept.get("role", ""))[:3] in ("g+:", "g-:", "o+:", "o-:")):
                    deferred.append((number, kept))
                    continue
                k = _check_kept(kept, number, log_path, count, done, where, inputs, si, outputs, head, versions)
                keep(k, kept, record, bound, outputs)
                done.add(k)
            with log_path.open("r+b") as f:           # drop an incomplete last line before appending
                f.truncate(keep_bytes)
            log = log_path.open("a", encoding="utf-8", newline="\n")
        else:
            log = log_path.open("w", encoding="utf-8", newline="\n")     # one LF per line on Windows too
            log.write(json.dumps(header) + "\n")
            log.flush()
    check_thresholds(set())

    def run(ks) -> None:
        """Run the rows ``ks`` that are not recorded yet, in order, each logged as it finishes."""
        if m.function is None and workers is not None:
            todo = [k for k in ks if k not in done]
            points, rows_of = [], []
            for k in todo:
                values = {x.name: {"text": texts[x.name][k]} for x in inputs}
                try:
                    points.append(_document_point(m, inputs, values))
                    rows_of.append(k)
                except Exception as exc:              # noqa: BLE001 - recorded and reported, never hidden
                    record(k, None, f"{type(exc).__name__}: {exc}")
                    if log is not None:
                        log.write(json.dumps(sample(k), allow_nan=False) + "\n")
                        log.flush()

            def arrived(entry) -> None:
                k = rows_of[entry["index"]]
                if entry["status"] == "ok":
                    record(k, _read_outputs(entry["summary"], outputs, bound), None,
                           summary_warnings(entry["summary"]))
                else:
                    record(k, None, entry["error"])
                if log is not None:
                    log.write(json.dumps(sample(k), allow_nan=False) + "\n")
                    log.flush()
                check_thresholds(None)
                if _after_sample is not None:
                    _after_sample(k)
            if points:
                from .points import run_points
                run_points(points, workers=workers, max_nodes=m.max_nodes, on_result=arrived)
        elif m.function is None:
            for k in ks:
                if k in done:
                    continue
                values = {x.name: {"text": texts[x.name][k]} for x in inputs}
                record(k, *_evaluate_document(m, inputs, outputs, values, k, bound))
                if log is not None:
                    log.write(json.dumps(sample(k), allow_nan=False) + "\n")
                    log.flush()
                check_thresholds(None)
                if _after_sample is not None:
                    _after_sample(k)
        else:
            todo = np.array([k for k in ks if k not in done], dtype=np.int64)
            if len(todo):
                got, failed = _evaluate_function(m, outputs, {x.name: si[x.name][todo] for x in inputs})
                good = np.ones(len(todo), dtype=bool)
                for j, words in failed.items():
                    good[j] = False
                    errors[int(todo[j])] = words
                ok[todo[good]] = True
                for o in outputs:
                    y[o.name][todo[good]] = got[o.name][good]
                if log is not None:
                    for k in todo:
                        log.write(json.dumps(sample(int(k)), allow_nan=False) + "\n")
                    log.flush()
                if _after_sample is not None:
                    _after_sample(int(todo[-1]))

    try:
        run(range(count))
        # the two points along each output's own direction (registration 3.2), once the first 2d + 1 have run
        if roles and d > 1:
            centre = designed
            at = {role: designed + j for j, role in enumerate(roles)}
            first_ok = all(ok[k] for k in at.values())
            directions = {}
            if first_ok:
                h = surrogate.step
                for o in outputs:
                    values = y[o.name][[at[r] for r in roles]]
                    jac = np.array([(y[o.name][at[f"{x.name}+"]] - y[o.name][at[f"{x.name}-"]])
                                    / (2 * h * moments[x.name][1]) for x in inputs])
                    sds = np.array([moments[x.name][1] for x in inputs])
                    lin = float(np.sqrt(np.sum((jac * sds) ** 2)))
                    if lin > 0 and not _flat(values):
                        directions[o.name] = jac * sds ** 2 / lin
            new = []
            for o in outputs:
                if o.name not in directions:
                    continue
                delta_ = directions[o.name]

                def fits(s, delta_=delta_):
                    return all(x.inside(moments[x.name][0] + s * delta_[i]) and x.inside(moments[x.name][0] - s * delta_[i])
                               for i, x in enumerate(inputs))
                outer = _outer_step(surrogate.step, fits)
                for s, mark in ((surrogate.step, "g"), (outer, "o")):
                    if s is None:
                        continue
                    for sign in (1, -1):
                        point = [moments[x.name][0] + sign * s * delta_[i] for i, x in enumerate(inputs)]
                        new.append(point)
                        roles.append(f"{mark}{'+' if sign > 0 else '-'}:{o.name}")
                        steps[roles[-1]] = s
            if new:
                extra = np.array(new, dtype=np.float64)
                for j, x in enumerate(inputs):
                    si[x.name] = np.concatenate([si[x.name], extra[:, j]])
                    if texts is not None:
                        texts[x.name].extend(x.text(float(v)) for v in extra[:, j])
                grown = len(new)
                ok = np.concatenate([ok, np.zeros(grown, dtype=bool)])
                for o in outputs:
                    y[o.name] = np.concatenate([y[o.name], np.full(grown, np.nan)])
                start, count = count, count + grown
                for number, kept in deferred:
                    k = _check_kept(kept, number, log_path, count, done, where, inputs, si, outputs, head, versions)
                    keep(k, kept, record, bound, outputs)
                    done.add(k)
                run(range(start, count))
            elif deferred:
                number, kept = deferred[0]
                _check_kept(kept, number, log_path, count, done, where, inputs, si, outputs, head, versions)
        elif deferred:
            number, kept = deferred[0]
            _check_kept(kept, number, log_path, count, done, where, inputs, si, outputs, head, versions)
    finally:
        if log is not None:
            log.close()
    for o in outputs:
        o.unit = bound.get(o.name, "1")

    failures = [{"index": k, **where(k), "error": errors[k]} for k in sorted(errors)]
    if design is not None:
        statistics, sobol, morris = _analyse(ok, y, sampling, rows, morris_rows, inputs, outputs, design, analysis,
                                             failures_mode, m)
    else:
        statistics, sobol, morris = {}, {}, {}
    status = "complete" if not failures else "failed_samples"
    head_ = {"format": FORMAT if surrogate is None else FORMAT_V2, "status": status,
             "spec": {k: v for k, v in spec.items() if k != "model"},
             "spec_sha256": spec_digest, "model_sha256": m.digest, "plan": plan,
             "inputs": [x.describe() for x in inputs], "outputs": [{"name": o.name, "result": o.result,
                                                                    "unit": o.unit} for o in outputs],
             "design": None if design is None else {"method": design.method, "samples": design.samples,
                                                    "replicates": design.replicates, "seed": design.seed},
             "failures_mode": failures_mode, "statistics": statistics, "sobol_indices": sobol, "morris": morris,
             "failures": failures, "versions": versions}
    flags = 0
    if surrogate is not None:
        found = _delta(y, ok, designed, roles, steps, inputs, outputs, moments, surrogate, support, analysis.confidence)
        checks = _surrogate_check(found, statistics, d) if design is not None else {}
        ranking = _ranking(found, sobol, inputs, outputs)
        head_.update(surrogate=found, ranking=ranking)
        if checks:
            head_["surrogate_check"] = checks
        flags = len({n for n, s in found.items() if s.get("flagged")} | {n for n, c in checks.items() if c["disagrees"]})
    if warned or flags:
        codes = count_codes(warned.values()) if warned else {}
        if flags:
            codes[SURROGATE_CODE] = codes.get(SURROGATE_CODE, 0) + flags
        head_["warnings"] = codes
    total = count
    result = UncertaintyResult(status, plan, failures, statistics, sobol, morris, head_,
                               lambda: [sample(k) for k in range(total)], total)
    if out is not None:
        result.save(out)
    return result


def keep(k: int, kept: dict, record, bound: dict, outputs) -> None:
    """Take a recorded row of samples.jsonl as this run's (resume)."""
    if kept["status"] == "ok":
        record(k, kept["outputs"], None, kept.get("warnings", ()))
        for o in outputs:
            bound.setdefault(o.name, kept["units"][o.name])
    else:
        record(k, None, kept["error"])


def _flat(values) -> bool:
    """Whether outputs vary only at round-off (main's rule: SD at most ROUND_OFF max|y|) or not at all."""
    import numpy as np
    values = np.asarray(values, dtype=np.float64)
    scale = float(np.max(np.abs(values))) if values.size else 0.0
    return not float(values.std(ddof=0)) > ROUND_OFF * scale


def _outer_step(h: float, fits):
    """The outer step max(OUTER_STEP, OUTER_STEP h) in SDs, reduced to the largest that ``fits`` (bisection to 1e-6 h),
    or None when no step of at least OUTER_MIN h fits (amendment 3a)."""
    top = max(OUTER_STEP, OUTER_STEP * h)
    if fits(top):
        return top
    low, high = h, top
    if not fits(low):
        return None
    while high - low > 1e-6 * h:
        mid = 0.5 * (low + high)
        low, high = (mid, high) if fits(mid) else (low, mid)
    return low if low >= OUTER_MIN * h else None


def _key(direction: str) -> str:
    """A reason's direction as the record's key: an input's name, or ``output_direction``."""
    return "output_direction" if direction == "the output's direction" else direction


def _skewed(x) -> bool:
    """Whether an input's distribution is skewed, so that the bias and inflation estimates assume too much."""
    p = x.params
    if x.kind == "lognormal":
        return True
    if x.kind == "triangular":
        return p["mode"] != 0.5 * (p["lower"] + p["upper"])
    if x.kind == "truncated_normal":
        return p["mean"] - p["lower"] != p["upper"] - p["mean"]
    return False


def _delta(y, ok, designed, roles, steps, inputs, outputs, moments, surrogate, support, confidence) -> dict:
    """The delta method's estimates of each output (registration 3.2; amendments 1, 3 and 3a): mean f(mu), the
    variance sum J_i^2 sigma_i^2, the shares, the normal interval, and the flag with its reasons; or the words of a
    refusal."""
    import numpy as np
    from scipy import stats
    h = surrogate.step
    d = len(inputs)
    out = {}
    names = [x.name for x in inputs]
    sds = np.array([moments[x][1] for x in names])
    z = float(stats.norm.ppf(0.5 + confidence / 2))
    at = {role: designed + j for j, role in enumerate(roles)}
    skewed = [x.name for x in inputs if _skewed(x)]
    skew = (SKEW_WORDS.format(names=" and ".join(skewed), verb="is" if len(skewed) == 1 else "are")
            if skewed else "")
    first = [r for r in roles if ":" not in r]
    for o in outputs:
        if support is not None:
            out[o.name] = {"withheld": support}
            continue
        bad = [r for r in first if not ok[at[r]]]
        if bad:
            out[o.name] = {"withheld": FAILED_WORDS.format(roles=", ".join(bad))}
            continue
        v = lambda role: float(y[o.name][at[role]])                     # noqa: E731
        f0 = v("centre")
        plus = np.array([v(f"{x}+") for x in names])
        minus = np.array([v(f"{x}-") for x in names])
        jac = (plus - minus) / (2 * h * sds)
        lin = float(np.sqrt(np.sum((jac * sds) ** 2)))
        if _flat([v(r) for r in first]):
            out[o.name] = {"withheld": FLAT_WORDS}
            continue
        if not lin > 0:                 # it varies, but not to first order (an even output at its centre)
            out[o.name] = {"withheld": NO_SLOPE_WORDS}
            continue
        second = plus + minus - 2 * f0
        ratio = [0.0 if s == 0 else float(abs(s) / (2 * h * h * lin)) for s in second]
        outer, odd, outer_steps = {}, {}, {}
        for i, x in enumerate(names):
            if f"{x}++" not in at:
                outer[x], odd[x], outer_steps[x] = None, None, None
                continue
            t = steps[f"{x}++"]
            fp, fm = v(f"{x}++"), v(f"{x}--")
            s2 = fp + fm - 2 * f0
            outer[x] = 0.0 if s2 == 0 else abs(s2) / (2 * t * t * lin)
            slope_t = (fp - fm) / (2 * t * sds[i])
            diff = abs(slope_t - jac[i])
            odd[x] = 0.0 if diff == 0 else float(diff * sds[i] / ((t * t - h * h) * lin))
            outer_steps[x] = t
        if d == 1:
            r_g, r_g_outer, odd_g, t_g = ratio[0], outer[names[0]], odd[names[0]], outer_steps[names[0]]
        else:
            gp, gm = f"g+:{o.name}", f"g-:{o.name}"
            if gp not in at or not (ok[at[gp]] and ok[at[gm]]):
                out[o.name] = {"withheld": FAILED_WORDS.format(roles=", ".join(r for r in (gp, gm) if r in at
                                                                              and not ok[at[r]]) or "the output's direction")}
                continue
            s = abs(v(gp) + v(gm) - 2 * f0)
            r_g = 0.0 if s == 0 else s / (2 * h * h * lin)
            op, om = f"o+:{o.name}", f"o-:{o.name}"
            if op in at:
                if not (ok[at[op]] and ok[at[om]]):
                    out[o.name] = {"withheld": FAILED_WORDS.format(roles=", ".join(r for r in (op, om) if not ok[at[r]]))}
                    continue
                t_g = steps[op]
                s = abs(v(op) + v(om) - 2 * f0)
                r_g_outer = 0.0 if s == 0 else s / (2 * t_g * t_g * lin)
                slope_h, slope_t = (v(gp) - v(gm)) / (2 * h), (v(op) - v(om)) / (2 * t_g)
                if slope_h == 0:
                    out[o.name] = {"withheld": FLAT_WORDS}
                    continue
                diff = abs(slope_t - slope_h)
                odd_g = 0.0 if diff == 0 else diff / ((t_g * t_g - h * h) * abs(slope_h))
            else:
                t_g, r_g_outer, odd_g = None, None, None
        bias = float(np.sum(second) / (2 * h * h * lin))
        inflation = math.sqrt(1 + 2 * sum(r * r for r in ratio)) - 1
        words, reasons, notes = [], [], []
        curvature = [(ratio[i], names[i], h) for i in range(d)] + [(r_g, "the output's direction", h)]
        curvature += [(outer[x], x, outer_steps[x]) for x in names if outer[x] is not None]
        if r_g_outer is not None:
            curvature.append((r_g_outer, "the output's direction", t_g))
        top = max(curvature, key=lambda c: c[0])
        if top[0] > CURVATURE_LIMIT:
            reasons.append({"reason": "curvature", "value": top[0], "direction": _key(top[1]), "step": top[2]})
            words.append(FLAG_WORDS.format(h=top[2], r=top[0], direction=top[1], limit=CURVATURE_LIMIT))
        if abs(bias) > BIAS_LIMIT:
            reasons.append({"reason": "bias", "value": bias, "estimate": bool(skewed), "skewed": skewed})
            words.append(BIAS_WORDS.format(b=bias, skew=skew))
        if inflation > INFLATION_LIMIT:
            reasons.append({"reason": "inflation", "value": inflation, "estimate": bool(skewed), "skewed": skewed})
            words.append(INFLATION_WORDS.format(p=100 * inflation, skew=skew))
        odds = [(odd[x], x, outer_steps[x]) for x in names if odd[x] is not None]
        if d > 1 and odd_g is not None:
            odds.append((odd_g, "the output's direction", t_g))
        if odds:
            worst = max(odds, key=lambda c: c[0])
            if worst[0] > ODD_LIMIT:
                reasons.append({"reason": "odd", "value": worst[0], "direction": _key(worst[1]), "step": worst[2]})
                words.append(ODD_WORDS.format(h=h, t=worst[2], direction=worst[1], r=worst[0], limit=ODD_LIMIT))
        for x in names:
            if odd[x] is None:
                notes.append(NOT_MADE_WORDS.format(direction=x, h=h))
        if d > 1 and odd_g is None:
            notes.append(NOT_MADE_WORDS.format(direction="the output's direction", h=h))
        level = confidence * 100
        out[o.name] = {"method": "delta", "step": h, "mean": f0, "std": lin, "interval": [f0 - z * lin, f0 + z * lin],
                       "interval_note": NORMAL_NOTE.format(level=level),
                       "jacobian": {x: float(j) for x, j in zip(names, jac)},
                       "shares": {x: float(s) for x, s in zip(names, (jac * sds) ** 2 / lin ** 2)},
                       "curvature": {**{x: r for x, r in zip(names, ratio)}, "output_direction": float(r_g),
                                     "outer": {**outer, "output_direction": r_g_outer},
                                     "bias": bias, "inflation": inflation,
                                     "odd": {**odd, "output_direction": odd_g},
                                     "steps": {**outer_steps, "output_direction": t_g}},
                       "flagged": bool(reasons), "reasons": reasons, "words": words, "notes": notes,
                       "runs": sum(1 for r in roles if ":" not in r or r.endswith(f":{o.name}"))}
    return out


def _surrogate_check(found: dict, statistics: dict, d: int) -> dict:
    """The surrogate against the samples, per output (registration 3.3; amendment 1, item 2)."""
    out = {}
    for name, s in found.items():
        st = statistics.get(name, {})
        if "withheld" in s or "mean" not in st:
            continue
        mean, sd = st["mean"], st["std"]
        which = []
        shift = (s["mean"] - mean["value"]) / sd["value"] if sd["value"] > 0 else math.inf
        if not mean["interval"][0] <= s["mean"] <= mean["interval"][1] and abs(shift) > MEAN_FLOOR:
            which.append("mean")
        ratio = s["std"] / sd["value"] if sd["value"] > 0 else math.inf
        if not sd["interval"][0] <= s["std"] <= sd["interval"][1] and abs(ratio - 1) > SD_FLOOR:
            which.append("std")
        out[name] = {"std_ratio": ratio, "mean_shift_sd": shift, "disagrees": which,
                     "words": DISAGREE_WORDS.format(which=" and ".join(which)) if which else None}
    return out


def _ranking(found: dict, sobol: dict, inputs, outputs) -> dict:
    """The inputs of each output by their share (surrogate) and by S_i (samples), descending; neighbours whose S_i
    intervals overlap (or whose shares agree within 1e-9) are "not separated"; and the pairs the two rank
    differently."""
    names = [x.name for x in inputs]
    out = {}
    for o in outputs:
        entry = {}
        s = found.get(o.name, {})
        if "shares" in s:
            order = sorted(names, key=lambda x: (-s["shares"][x], names.index(x)))
            items = [{"input": x, "share": s["shares"][x], "not_separated": []} for x in order]
            for a, b in zip(items, items[1:]):
                if abs(a["share"] - b["share"]) <= 1e-9 * max(abs(a["share"]), abs(b["share"])):
                    a["not_separated"].append(b["input"])
                    b["not_separated"].append(a["input"])
            entry["surrogate"] = items
        idx = sobol.get(o.name, {})
        if idx and "withheld" not in idx and all(x in idx for x in names):
            order = sorted(names, key=lambda x: (-idx[x]["first"]["value"], names.index(x)))
            items = [{"input": x, "first": idx[x]["first"]["value"], "interval": idx[x]["first"]["interval"],
                      "not_separated": []} for x in order]
            for a, b in zip(items, items[1:]):
                if a["interval"][0] <= b["interval"][1] and b["interval"][0] <= a["interval"][1]:
                    a["not_separated"].append(b["input"])
                    b["not_separated"].append(a["input"])
            entry["sampling"] = items
        if "surrogate" in entry and "sampling" in entry:
            rank_s = {e["input"]: k for k, e in enumerate(entry["surrogate"])}
            rank_m = {e["input"]: k for k, e in enumerate(entry["sampling"])}
            sep_s = {(e["input"], n) for e in entry["surrogate"] for n in e["not_separated"]}
            sep_m = {(e["input"], n) for e in entry["sampling"] for n in e["not_separated"]}
            words = []
            for i, a in enumerate(names):
                for b in names[i + 1:]:
                    if (a, b) in sep_s or (a, b) in sep_m:
                        continue
                    if (rank_s[a] < rank_s[b]) != (rank_m[a] < rank_m[b]):
                        words.append(RANK_WORDS.format(a=a, b=b))
            entry["disagreements"] = words
        out[o.name] = entry
    return out


def _read_log(path: Path) -> tuple[list, int]:
    """The complete lines of ``samples.jsonl`` as ``[(line number, record)]`` and the byte length they
    take. A last line without its newline (a run killed while writing it) is dropped, and its sample
    runs again; a broken line before it is refused by its number."""
    data = path.read_bytes()
    end = data.rfind(b"\n") + 1                    # 0 when no line is complete
    lines = []
    for number, raw in enumerate(data[:end].split(b"\n")[:-1], start=1):
        if not raw.strip():
            continue
        try:
            lines.append((number, json.loads(raw.decode("utf-8"))))
        except (UnicodeDecodeError, json.JSONDecodeError) as exc:
            raise UncertaintyError("resume", f"{path} line {number} is not a complete record; only an incomplete "
                                   "last line is dropped on resume") from None
    if lines and lines[0][0] != 1:
        raise UncertaintyError("resume", f"{path} line 1 is not the header")
    return lines, end


def _check_kept(kept, number, path, count, done, where, inputs, si, outputs, head, versions) -> int:
    """The design row a recorded line belongs to, once its row and inputs are this design's own."""
    def refuse(why: str):
        raise UncertaintyError("resume", f"{path} line {number}: {why}. The samples were recorded with numpy "
                               f"{head.get('numpy', 'unknown')} and scipy {head.get('scipy', 'unknown')}; this "
                               f"run has numpy {versions['numpy']} and scipy {versions['scipy']}")
    k = kept.get("index") if isinstance(kept, dict) else None
    if isinstance(k, bool) or not isinstance(k, int) or not 0 <= k < count:
        refuse(f"index {k!r} is not a row of this design (0 to {count - 1})")
    if k in done:
        refuse(f"row {k} is recorded twice")
    here = where(k)
    if any(kept.get(key) != value for key, value in here.items()):
        refuse(f"row {k} is recorded as {({key: kept.get(key) for key in here})}, and this design has "
               f"{here} there")
    recorded = kept.get("inputs")
    if not isinstance(recorded, dict) or set(recorded) != {x.name for x in inputs}:
        refuse(f"row {k} records the inputs {sorted(recorded) if isinstance(recorded, dict) else recorded!r}")
    for x in inputs:
        value = recorded[x.name].get("si") if isinstance(recorded[x.name], dict) else None
        if value != float(si[x.name][k]):
            refuse(f"row {k} records {x.name} = {value!r} (SI), and this design draws {float(si[x.name][k])!r}")
    status = kept.get("status")
    if status == "ok":
        if not isinstance(kept.get("outputs"), dict) or set(kept["outputs"]) != {o.name for o in outputs} \
                or not isinstance(kept.get("units"), dict):
            refuse(f"row {k} does not record the outputs {[o.name for o in outputs]}")
    elif status != "failed" or not isinstance(kept.get("error"), str):
        refuse(f"row {k} has no status ok or failed with its words")
    return k


def _versions() -> dict:
    import numpy
    import scipy
    return {"numpy": numpy.__version__, "scipy": scipy.__version__, "format": FORMAT}


def _analyse(ok, y, sampling, rows, morris_rows, inputs, outputs, design, analysis, failures_mode, m):
    import numpy as np
    d = len(inputs)
    n = design.samples
    parts = rows["parts"]
    per = len(parts) * n

    def at(part: str, r: int):
        start = r * per + parts.index(part) * n
        return np.arange(start, start + n)

    statistics, sobol, morris = {}, {}, {}
    moment_part = "A" if analysis.sobol_indices else "moments"
    failed_sampling = int((~ok[:sampling]).sum())
    for o in outputs:
        threshold = None
        if o.name in analysis.exceedance:
            threshold = (_threshold(analysis.exceedance[o.name], o.unit, o.name, o.result or "")
                         if m.function is None else (float(analysis.exceedance[o.name]),
                                                     repr(analysis.exceedance[o.name])))
        if failed_sampling and failures_mode == "report":
            statistics[o.name] = {"unit": o.unit, "withheld": f"{failed_sampling} samples failed"}
            if analysis.sobol_indices:
                sobol[o.name] = {"withheld": f"{failed_sampling} samples failed"}
            continue
        values = y[o.name]
        per_replicate, used = [], 0
        for r in range(design.replicates):
            ks = at(moment_part, r)
            ks = ks[ok[ks]]
            used += len(ks)
            per_replicate.append(values[ks])
        counts = [len(v) for v in per_replicate]
        few = _too_few(counts, "samples")
        if few:
            stats_o = {"unit": o.unit, "withheld": few}
        else:
            stats_o = _moments(per_replicate, analysis, threshold, o.unit, used)
        if failed_sampling:
            stats_o["conditional_on_success"] = True
            stats_o["note"] = CONDITIONAL.format(k=n * design.replicates - used, n=n * design.replicates)
        stats_o["samples"] = used
        stats_o["samples_per_replicate"] = counts
        statistics[o.name] = stats_o
        if analysis.sobol_indices:
            blocks, excluded = [], 0
            for r in range(design.replicates):
                good = np.ones(n, dtype=bool)
                for p in parts:
                    good &= ok[at(p, r)]
                excluded += int(n - good.sum())
                take = lambda p: values[at(p, r)[good]]  # noqa: E731
                blocks.append((take("A"), take("B"), [take(f"AB{i}") for i in range(d)]))
            block_counts = [len(b[0]) for b in blocks]
            try:
                few = _too_few(block_counts, "blocks")
                if few:
                    raise _Withheld(few)
                found = _indices(blocks, d, analysis.confidence)
                entry = {x.name: found[i] for i, x in enumerate(inputs)}
            except _Withheld as why:
                entry = {"withheld": str(why)}
            entry["blocks_per_replicate"] = block_counts
            if excluded:
                entry["excluded_blocks"] = excluded
                entry["note"] = CONDITIONAL.format(k=excluded, n=n * design.replicates).replace("samples", "blocks")
                entry["conditional_on_success"] = True
            sobol[o.name] = entry
    if analysis.morris:
        p = analysis.morris["levels"]
        delta = p / (2 * (p - 1))
        trajectories: dict[int, list] = {}
        for j, t in enumerate(morris_rows):
            trajectories.setdefault(t[0], []).append((sampling + j, t))
        for o in outputs:
            effects = [[] for _ in range(d)]
            dropped = 0
            for _t, steps in sorted(trajectories.items()):
                if not all(ok[k] for k, _ in steps):
                    dropped += 1
                    continue
                for (k0, _s0), (k1, s1) in zip(steps, steps[1:]):
                    y0, y1 = float(y[o.name][k0]), float(y[o.name][k1])
                    effects[s1[3]].append((y1 - y0) / delta if s1[4] > 0 else (y0 - y1) / delta)
            if dropped and failures_mode == "report":
                morris[o.name] = {"withheld": f"{dropped} trajectories have a failed run"}
                continue
            complete = len(trajectories) - dropped
            if complete < MIN_PER_REPLICATE:
                morris[o.name] = {"withheld": f"{complete} trajectories ran completely; at least "
                                              f"{MIN_PER_REPLICATE} are needed", "excluded_trajectories": dropped}
                continue
            morris[o.name] = _morris(effects, [x.name for x in inputs])
            if dropped:
                morris[o.name]["excluded_trajectories"] = dropped
                morris[o.name]["conditional_on_success"] = True
    return statistics, sobol, morris
