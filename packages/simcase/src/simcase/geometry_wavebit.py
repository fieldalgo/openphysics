# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Geometry document version 1 -> a Wavebit RCWA stack (stage 3, first lowering; experimental).

``rcwa_stack(document, materials=..., above=..., below=...)`` reads one ``3d`` component that
holds one ``layers`` feature and returns the ``wavebit.rcwa.Stack`` and ``wavebit.Units`` that
describe the same structure as a periodic cell:

- the component's x-y domain is the cell, an axis-aligned rectangle, and its centre is Wavebit's
  origin (Wavebit measures shapes from the centre of the cell);
- the layers are taken bottom to top, as the document lists them from ``z0``; a slab layer is a
  uniform layer, a footprint layer one layer whose background is the footprint's background and
  whose regions are the footprint's features in list order (the document's later-wins rule is
  Wavebit's painting order), each with the layer's ``map`` applied;
- ``rect`` is a ``Rectangle``, ``circle`` a ``Circle``, ``polygon`` a ``Polygon`` and ``trapezoid``
  a four-vertex ``Polygon`` (Wavebit has no in-plane trapezoid);
- every length is converted once, from the exact picometre count (derived values such as a
  rectangle's centre are computed exactly first), to ``length_unit``.

What the document does not hold yet is passed in: ``materials`` maps each material name the
structure uses to a Wavebit material, and ``above`` and ``below`` name the half-space media over
the last layer and under the first (the contract reserves ``above`` and ``below`` for them).

Refused by name, never lowered silently (``GeometryError``, ``E-CONTRACT`` at the path):

- a feature that reaches past the cell: version 1 clips a feature at the domain, a periodic cell
  would wrap it, and the two differ (``periodic`` is reserved);
- ``path`` and ``segment`` features, footprints finalized with ``imprint``, void (a null
  material), a material name missing from ``materials``;
- a component that is not ``3d``, or holds anything but one ``layers`` feature, or whose z range
  is not exactly the stack's.

``rcwa_job`` binds the lowered stack to an excitation and numerics written with Wavebit into a
portable ``wavebit.Job`` (``wavebit.job/v2``), and ``run_job`` runs a job in a separate Python
process and returns Wavebit's own run record (``wavebit.run/v2``). Neither adds a document kind,
a provider, a Studio page or a record format to OpenPhysics: the excitation, numerics and outputs
are Wavebit's vocabulary, and the record is Wavebit's.

``wavebit`` is no simcase dependency: it is imported when a function is called, and its absence
is a refusal that says how to install it. Everything before that import is the standard library.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any, Mapping

from .geometry_document import Component, GeometryError, GeometryModel, parse

CODE = "E-CONTRACT"

#: picometres per Wavebit length unit (``wavebit.Units(length=...)`` takes exactly these)
WAVEBIT_UNITS = {"m": 10 ** 12, "mm": 10 ** 9, "um": 10 ** 6, "nm": 10 ** 3}

#: the Wavebit unit a component's ``length_unit`` is lowered to when none is asked for
DEFAULT_UNIT = {"pm": "nm", "Angstrom": "nm", "nm": "nm", "um": "um", "mil": "um", "mm": "mm",
                "cm": "mm", "in": "mm", "m": "m"}


@dataclass(frozen=True)
class RcwaStack:
    """A lowered component: the Wavebit declarations and the document names behind them.

    ``stack`` is a ``wavebit.rcwa.Stack`` and ``units`` a ``wavebit.Units``; put them in an
    ``rcwa.Problem`` with an excitation. ``layers`` are the document's layer names, bottom to
    top, in the order of ``stack.layers``; ``regions[i]`` are the ids of the footprint features
    behind ``stack.layers[i].regions``, in painting order (empty for a slab layer)."""

    stack: Any
    units: Any
    component: str
    length_unit: str
    layers: tuple
    regions: tuple


def _refuse(message: str, path: str):
    raise GeometryError(message, path=path, code=CODE)


def need_wavebit():
    """``wavebit``, or the refusal by name when it is not installed (it is no simcase dependency)."""
    try:
        import wavebit
        from wavebit import rcwa
    except ModuleNotFoundError as exc:
        if exc.name != "wavebit":
            raise
        raise GeometryError("lowering a component to a Wavebit RCWA stack needs wavebit, which is not "
                            "installed (pip install wavebit)", path="geometry", code=CODE) from None
    return wavebit, rcwa


def _model(document) -> GeometryModel:
    if isinstance(document, GeometryModel):
        return document
    held = getattr(document, "geometry_model", None)
    if isinstance(held, GeometryModel):
        return held
    if isinstance(document, dict):
        return parse(document)
    raise TypeError("rcwa_stack takes a format 0.3 document (a dict), a simcase.Document with a "
                    "version 1 geometry block, or a parsed GeometryModel")


def _pick(model: GeometryModel, component) -> Component:
    if component is None:
        used = {lay["footprint"] for c in model.components.values() for f in c.features
                if f.type == "layers" for lay in f.data["layers"] if "footprint" in lay}
        free = [name for name in model.components if name not in used]
        if len(free) != 1:
            _refuse(f"name the component to lower: {sorted(model.components)} "
                    f"({len(free)} of them are not used as a footprint)", "geometry.components")
        component = free[0]
    if component not in model.components:
        _refuse(f"no component {component!r}", "geometry.components")
    return model.components[component]


def _inside(lo, hi, dom_lo, dom_hi) -> bool:
    return dom_lo <= lo and hi <= dom_hi


def _region_shape(f, dom: dict, centre, unit, path: str, footprint: str):
    """``make(rcwa)`` building the Wavebit shape of one footprint feature, after the exact checks that
    the feature is one a layer takes and lies in the cell."""
    d = f.data
    cx0, cy0 = centre
    if f.type == "rect":
        xs, ys = (d["x"], d["x"] + d["w"]), (d["y"], d["y"] + d["h"])
        make = lambda rcwa: rcwa.Rectangle(                                              # noqa: E731
            size=(unit(d["w"]), unit(d["h"])),
            center=(unit(Fraction(2 * d["x"] + d["w"], 2) - cx0), unit(Fraction(2 * d["y"] + d["h"], 2) - cy0)))
    elif f.type == "circle":
        xs, ys = (d["cx"] - d["r"], d["cx"] + d["r"]), (d["cy"] - d["r"], d["cy"] + d["r"])
        make = lambda rcwa: rcwa.Circle(radius=unit(d["r"]),                             # noqa: E731
                                   center=(unit(d["cx"] - cx0), unit(d["cy"] - cy0)))
    elif f.type == "polygon":
        points = d["points"]
        xs = (min(p[0] for p in points), max(p[0] for p in points))
        ys = (min(p[1] for p in points), max(p[1] for p in points))
        make = lambda rcwa: rcwa.Polygon(                                                # noqa: E731
            vertices=tuple((unit(p[0] - cx0), unit(p[1] - cy0)) for p in points))
    elif f.type == "trapezoid":
        half, half_top = Fraction(d["w"], 2), Fraction(d["w_top"], 2)
        corners = ((d["cx"] - half, d["y"]), (d["cx"] + half, d["y"]),
                   (d["cx"] + half_top, d["y"] + d["h"]), (d["cx"] - half_top, d["y"] + d["h"]))
        xs = (min(c[0] for c in corners), max(c[0] for c in corners))
        ys = (d["y"], d["y"] + d["h"])
        make = lambda rcwa: rcwa.Polygon(                                                # noqa: E731
            vertices=tuple((unit(x - cx0), unit(y - cy0)) for x, y in corners))
    else:
        _refuse(f"footprint {footprint!r}: feature {f.name!r} is a {f.type}, which a Wavebit layer does not "
                "take (rect, circle, polygon and trapezoid are lowered)", path)
    if not (_inside(*xs, dom["xmin"], dom["xmax"]) and _inside(*ys, dom["ymin"], dom["ymax"])):
        _refuse(f"footprint {footprint!r}: feature {f.name!r} reaches past the cell; version 1 clips it at the "
                "domain and a periodic cell would wrap it, which are different structures ('periodic' is "
                "reserved). Keep the feature inside the domain", path)
    return make


def rcwa_stack(document, *, materials: Mapping[str, Any], above: str, below: str,
               component: str | None = None, length_unit: str | None = None) -> RcwaStack:
    """Lower one ``3d`` component of a version 1 geometry document to a Wavebit RCWA stack.

    ``document`` is a format 0.3 document (a dict), a ``simcase.Document`` or a parsed
    ``GeometryModel``. ``materials`` maps material names to Wavebit materials; ``above`` and
    ``below`` are the names of the half-space media over and under the stack. ``component`` may be
    left out when exactly one component is not used as a footprint. ``length_unit`` is the Wavebit
    unit (``m``, ``mm``, ``um`` or ``nm``) of the returned lengths; by default the component's own
    unit, or the nearest of those four (``pm`` and ``Angstrom`` give ``nm``).

    Returns an :class:`RcwaStack`. See the module text for what is lowered and what is refused."""
    model = _model(document)
    comp = _pick(model, component)
    base = f"geometry.components.{comp.name}"
    if comp.dimension != "3d":
        _refuse(f"component {comp.name!r} is {comp.dimension}; an RCWA stack is lowered from a 3d component "
                "holding one layers feature", f"{base}.dimension")
    for i, f in enumerate(comp.features):
        if f.type != "layers":
            _refuse(f"component {comp.name!r}: feature {f.name!r} is a {f.type}; only a layers feature is "
                    "lowered to an RCWA stack so far", f"{base}.features[{i}]")
    if len(comp.features) != 1:
        _refuse(f"component {comp.name!r} holds {len(comp.features)} layers features; an RCWA stack is lowered "
                "from exactly one", f"{base}.features")
    stack_feature = comp.features[0]
    fpath = f"{base}.features[0]"
    entries = stack_feature.data["layers"]
    z0 = stack_feature.data["z0"]
    top_level = z0 + sum(lay["thickness"] for lay in entries)
    dom = comp.domain
    if dom["zmin"] != z0 or dom["zmax"] != top_level:
        _refuse(f"component {comp.name!r}: its z range must be exactly the stack's (z0 to the top of the last "
                "layer); the media beyond it are the above and below arguments. Write a slab layer for any "
                "space the domain holds beside the stack", f"{base}.domain")

    if length_unit is None:
        length_unit = DEFAULT_UNIT[comp.length_unit]
    if length_unit not in WAVEBIT_UNITS:
        raise ValueError(f"length_unit must be one of {sorted(WAVEBIT_UNITS)}, not {length_unit!r}")
    per = WAVEBIT_UNITS[length_unit]

    def unit(k) -> float:
        return float(Fraction(k) / per)

    def material(name, path: str):
        if name is None:
            _refuse("void (a null material) has no medium for Wavebit; name a material", path)
        if name not in materials:
            _refuse(f"material {name!r} has no Wavebit material; give it in the materials argument", path)
        return materials[name]

    centre = (Fraction(dom["xmin"] + dom["xmax"], 2), Fraction(dom["ymin"] + dom["ymax"], 2))
    period = (unit(dom["xmax"] - dom["xmin"]), unit(dom["ymax"] - dom["ymin"]))
    top = material(above, "above")
    bottom = material(below, "below")
    # every refusal that needs no Wavebit comes first: the geometry is checked before the import
    plans = []
    for i, lay in enumerate(entries):
        lp = f"{fpath}.layers[{i}]"
        if "material" in lay:
            plans.append((lay, material(lay["material"], f"{lp}.material"), None, ()))
            continue
        fp = model.components[lay["footprint"]]
        fbase = f"geometry.components.{fp.name}"
        if fp.finalize != "later_wins":
            _refuse(f"footprint {fp.name!r} is finalized with {fp.finalize!r}; a Wavebit layer is painted "
                    "later-wins", f"{fbase}.finalize")
        mapped = lay["map"] or {}

        def of(region, own, path, mapped=mapped):
            return material(mapped[region][0] if region in mapped else own, path)

        if "material" not in fp.background and "background" not in mapped:
            _refuse(f"footprint {fp.name!r} has no background material; give one, or map 'background' in "
                    "the layer", f"{fbase}.background")
        background = of("background", fp.background.get("material"), f"{fbase}.background.material")
        regions = []
        for j, f in enumerate(fp.features):                  # the feature's kind and place, then its medium
            make = _region_shape(f, dom, centre, unit, f"{fbase}.features[{j}]", fp.name)
            regions.append((f, of(f.region, f.material, f"{fbase}.features[{j}].material"), make))
        plans.append((lay, background, fp, regions))

    wavebit, rcwa = need_wavebit()
    layers, names, ids = [], [], []
    for lay, background, fp, regions in plans:
        built = tuple(rcwa.Region(geometry=make(rcwa), material=medium) for _, medium, make in regions)
        layers.append(rcwa.Layer(thickness=unit(lay["thickness"]), background=background, regions=built))
        names.append(lay["name"])
        ids.append(tuple(f.id for f, _, _ in regions))
    stack = rcwa.Stack(period=period, layers=tuple(layers), top=top, bottom=bottom)
    return RcwaStack(stack=stack, units=wavebit.Units(length=length_unit), component=comp.name,
                     length_unit=length_unit, layers=tuple(names), regions=tuple(ids))


# ----------------------------------------------------------------------------- jobs and runs

#: What the separate process runs: the job arrives on standard input, the record goes to argv[1],
#: argv[2] is the directory this process imported wavebit from, so that both run the same Wavebit, and
#: argv[3] says whether the record keeps a copy of Wavebit's source ("1") or only its identity ("0").
#: A failure keeps its traceback on standard error and ends it with one JSON line: the error's type
#: and its whole message (Wavebit's messages span several lines).
_WORKER = ("import json, sys, traceback\n"
           "sys.path.insert(0, sys.argv[2])\n"
           "try:\n"
           "    from wavebit import Job\n"
           "    from wavebit.records import run_recorded\n"
           "    job = Job.from_json(sys.stdin.read())\n"
           "    run_recorded(job, sys.argv[1], include_source=sys.argv[3] == '1')\n"
           "except Exception as exc:\n"
           "    traceback.print_exc()\n"
           "    print(json.dumps({'error': type(exc).__name__, 'message': str(exc)}), file=sys.stderr)\n"
           "    sys.exit(1)\n")


class RcwaRunError(RuntimeError):
    """The separate process that ran a Wavebit job did not finish with a record.

    ``returncode`` is the process's exit code, or ``None`` when it was stopped at ``timeout``;
    ``stderr`` is what it wrote to standard error (the traceback, then the error as one JSON line);
    ``path`` is the record directory that was asked for."""

    def __init__(self, message: str, *, returncode, stderr: str, path):
        super().__init__(message)
        self.returncode = returncode
        self.stderr = stderr
        self.path = path


def rcwa_job(document, *, materials: Mapping[str, Any], above: str, below: str, excitation, numerics,
             outputs=None, execution=None, component: str | None = None, length_unit: str | None = None):
    """A portable ``wavebit.Job`` for one ``3d`` component of a version 1 geometry document.

    The stack is ``rcwa_stack``'s (same arguments, same refusals, all before anything else).
    ``excitation`` is a ``wavebit.rcwa.Excitation`` whose wavelengths are in the returned job's
    length unit (``job.problem.units``), ``numerics`` a ``wavebit.rcwa.Numerics``; ``outputs``
    (``wavebit.rcwa.Outputs``) and ``execution`` (``wavebit.Execution``) default to Wavebit's.
    Wavebit validates what it is given and its errors pass through unchanged.

    ``job.to_json()`` is the ``wavebit.job/v2`` text; ``wavebit.run(job)`` solves it in this
    process, and :func:`run_job` in a separate one."""
    lowered = rcwa_stack(document, materials=materials, above=above, below=below, component=component,
                         length_unit=length_unit)
    wavebit, rcwa = need_wavebit()
    given = {} if outputs is None else {"outputs": outputs}
    problem = rcwa.Problem(stack=lowered.stack, units=lowered.units, excitation=excitation, **given)
    return wavebit.Job(solver="rcwa", problem=problem, numerics=numerics,
                       **({} if execution is None else {"execution": execution}))


def run_job(job, path, *, timeout: float | None = None, include_source: bool = True):
    """Run a ``wavebit.Job`` in a separate Python process and return its run record.

    The process is this interpreter (``sys.executable``) running
    ``wavebit.records.run_recorded`` from the Wavebit this process imported: the job goes in on standard input as its ``wavebit.job/v2``
    text, and the record (``wavebit.run/v2``: the job, the outputs, the environment and the
    identity of Wavebit's source) is written to the new directory ``path``. The record is then
    read back and verified with ``wavebit.records.load_run`` and returned (a
    ``wavebit.records.RunRecord``). ``include_source`` is ``run_recorded``'s: by default the record
    also keeps a copy of Wavebit's source (about 2 MB with Wavebit 0.0.6); ``False`` keeps only
    its identity.

    ``path`` must not exist: a ``FileExistsError`` is raised before any process starts, and
    nothing there is touched. ``timeout`` (seconds) stops the process; a stopped or failed process
    raises :class:`RcwaRunError` with the exit code and what the process wrote. Wavebit creates
    the directory only after the solve, so a failed solve leaves none; an interrupted write can
    leave a directory without ``manifest.json``, which is never deleted here."""
    wavebit, _ = need_wavebit()
    if not isinstance(job, wavebit.Job):
        raise TypeError("run_job takes a wavebit.Job (rcwa_job makes one from a geometry document)")
    if type(include_source) is not bool:
        raise TypeError("include_source is True or False")
    target = Path(path)
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"{target}: a run record is written to a new directory; this path exists")
    from wavebit.records import load_run
    text = job.to_json()
    command = [sys.executable, "-c", _WORKER, str(target), str(Path(wavebit.__file__).resolve().parents[1]),
               "1" if include_source else "0"]
    try:
        done = subprocess.run(command, input=text, capture_output=True, text=True, encoding="utf-8",
                              errors="replace", timeout=timeout,
                              env={**os.environ, "PYTHONIOENCODING": "utf-8"})
    except subprocess.TimeoutExpired as exc:
        stderr = exc.stderr if isinstance(exc.stderr, str) else (exc.stderr or b"").decode("utf-8", "replace")
        raise RcwaRunError(f"the Wavebit job did not finish within {timeout} s and was stopped; "
                           f"{_left(target)}", returncode=None, stderr=stderr, path=target) from None
    if done.returncode != 0:
        raise RcwaRunError(f"the Wavebit job failed in its process (exit code {done.returncode}): "
                           f"{_said(done.stderr)}; {_left(target)}", returncode=done.returncode,
                           stderr=done.stderr, path=target)
    return load_run(target)


def _said(stderr: str) -> str:
    """The failure in the process's own words: the worker's closing JSON line, else the last line."""
    last = next((line for line in reversed(stderr.splitlines()) if line.strip()), "")
    try:
        told = json.loads(last)
        return f"{told['error']}: {told['message']}"
    except (ValueError, TypeError, KeyError):
        return last.strip() or "it wrote no message"


def _left(target: Path) -> str:
    if not target.exists():
        return f"no record was written to {target}"
    return f"{target} exists and holds no complete record unless it has manifest.json; it was not deleted"
