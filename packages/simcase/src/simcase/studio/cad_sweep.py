# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Sweep points, record summaries and tables of Studio CAD runs (cad_document_v12.md sections 5 and 10).

The server's twins of Studio's functions, which are the reference: ``sweep_point`` of
``cadSweepPoint``, ``record_summary`` of ``cadRecordSummary``, and ``summary_csv``, ``sweep_csv`` and
``time_series_csv`` of ``cadSummaryCsv``, ``cadSweepCsv`` and ``cadTimeSeriesCsv``. Both are tested on the
same registered fixtures; the rules that make them agree are those of section 10 (the order of names, the
last entry of a transient list, ``magnitude`` as ``sqrt(x*x + y*y + z*z)``, ``-0`` written ``0``, and numbers
written as ECMAScript's ``Number::toString`` writes them).
"""
import copy
import math
from decimal import Decimal

from simcase import export as _export

#: a refusal with code and params, shared with the exports (simcase.export.Refused)
Refused = _export.Refused

#: section 4 (versions 6, 10 and 11): a material's properties in the writers' order, after id and name
MATERIAL_ORDER = ("thermal_conductivity", "density", "specific_heat", "electrical_conductivity", "young_modulus",
                  "poisson_ratio", "thermal_expansion")
#: version 6 section 4: a body entry's keys in the writers' order
BODY_ORDER = ("body", "material", "heat_source_density", "mesh_size")
THERMAL = ("fixed_temperature", "convection", "heat_flux")
SUPPORTS = ("fixed", "displacement", "symmetry")
LOADS = ("pressure", "force")


# ---- section 5: a sweep's point ---------------------------------------------------------------------------

def _ordered(entry, key, value, order, head):
    """``entry`` with ``key`` set to ``value``, keys in ``head`` then ``order`` then any others."""
    out = dict(entry, **{key: value})
    first = [k for k in head if k in out] + [k for k in order if k in out and k not in head]
    return {k: out[k] for k in first + [k for k in out if k not in first]}


def _commands(doc, parameter):
    """The commands a dimension or feature parameter names: the document's, or in an assembly those of the
    part definition ``parameter["part"]`` (cad_document_v13.md section 10)."""
    if doc.get("kind") == "assembly":
        return next(d for d in doc["parts"] if d["id"] == parameter["part"])["commands"]
    return doc["commands"]


def sweep_point(doc, sweep, k):
    """The document of point ``k`` of ``sweep`` (a study entry of kind ``sweep``): ``doc`` with
    ``sweep["values"][k]`` written to the parameter's field and every other key unchanged. In an assembly a
    dimension or feature parameter names its part definition (``part``) and changes every instance of it;
    a ``body`` parameter names the body entry as written, ``<instance>:<body>`` or
    ``<part definition>:<body>`` (version 13 section 10)."""
    value = sweep["values"][k]
    p = sweep["parameter"]
    out = copy.deepcopy(doc)
    if p.get("key") == "count":
        value = int(value)
    if p["kind"] == "dimension":
        sketch = next(c for c in _commands(out, p) if c.get("op") == "sketch" and c["id"] == p["sketch"])
        next(c for c in sketch["constraints"] if c["id"] == p["constraint"])["value"] = value
    elif p["kind"] == "feature":
        command = next(c for c in _commands(out, p) if c.get("id") == p["feature"])
        if p["key"] in ("pitch", "turns") and isinstance(command.get("path"), dict) and p["key"] in command["path"]:
            command["path"][p["key"]] = value
        else:
            command[p["key"]] = value
    elif p["kind"] == "material":
        out["materials"] = [_ordered(m, p["key"], value, MATERIAL_ORDER, ("id", "name")) if m["id"] == p["material"]
                            else m for m in out["materials"]]
    elif p["kind"] == "condition":
        next(c for c in out["conditions"] if c["id"] == p["condition"])[p["key"]] = value
    elif p["kind"] == "body":
        out["bodies"] = [_ordered(b, p["key"], value, BODY_ORDER, ()) if b["body"] == p["body"] else b
                         for b in out["bodies"]]
    else:
        raise ValueError(f"unknown sweep parameter kind {p['kind']!r}")
    return out


# ---- section 10: a record's summary -----------------------------------------------------------------------

def _last(value):
    return value[-1] if isinstance(value, list) else value


def _number(value):
    value = float(value)
    if not math.isfinite(value):
        raise ValueError(f"a summary holds no NaN or infinity, got {value!r}")
    return 0.0 if value == 0 else value                    # -0 is written 0


def _ids(doc, kinds, present):
    """Condition IDs of ``kinds`` in the document's order, those ``present`` holds."""
    return [c["id"] for c in doc.get("conditions", []) if c.get("kind", "fixed_temperature") in kinds
            and c["id"] in present]


def _heat(doc, v):
    bodies = v["bodies"]
    out = [("maximum_k", max(_last(b["maximum_k"]) for b in bodies.values())),
           ("minimum_k", min(_last(b["minimum_k"]) for b in bodies.values()))]
    out += [(f"conditions_w/{c}", _last(v["conditions_w"][c])) for c in _ids(doc, THERMAL, v["conditions_w"])]
    out += [(f"interfaces_w/{t}", _last(e["w"])) for t, e in v["interfaces"].items()]
    for b, e in bodies.items():
        out += [(f"bodies/{b}/minimum_k", _last(e["minimum_k"])), (f"bodies/{b}/maximum_k", _last(e["maximum_k"]))]
    out.append(("balance_w", _last(v["balance_w"])))
    return out


def _electric(doc, v):
    out = []
    potentials = [c for c in doc.get("conditions", []) if c.get("kind") == "potential"]
    if len(potentials) == 2 and float(potentials[0]["volts"]) != float(potentials[1]["volts"]):
        first, second = potentials
        out.append(("resistance_ohm", (float(first["volts"]) - float(second["volts"])) / v["conditions"][first["id"]]["a"]))
    out.append(("power_w", v["power_w"]))
    out += [(f"conditions_a/{c}", v["conditions"][c]["a"]) for c in _ids(doc, ("potential",), v["conditions"])]
    out += [(f"interfaces_a/{t}", e["a"]) for t, e in v["interfaces"].items()]
    for b, e in v["bodies"].items():
        out += [(f"bodies/{b}/minimum_v", e["minimum_v"]), (f"bodies/{b}/maximum_v", e["maximum_v"])]
    return out


def _structure(doc, v):
    bodies = v["bodies"]
    out = [("max_displacement_mm", max(b["max_displacement_mm"] for b in bodies.values())),
           ("max_von_mises_pa", max(b["max_von_mises_pa"] for b in bodies.values()))]
    for s in _ids(doc, SUPPORTS, v["reactions_n"]):
        x, y, z = (float(c) for c in v["reactions_n"][s])
        out += [(f"reactions_n/{s}/x", x), (f"reactions_n/{s}/y", y), (f"reactions_n/{s}/z", z),
                (f"reactions_n/{s}/magnitude", math.sqrt(x * x + y * y + z * z))]
    for load in _ids(doc, LOADS, v["loads_n"]):
        x, y, z = v["loads_n"][load]
        out += [(f"loads_n/{load}/x", x), (f"loads_n/{load}/y", y), (f"loads_n/{load}/z", z)]
    out += [(f"overlaps_mm/{t}", e["max_overlap_mm"]) for t, e in v["overlaps"].items()]
    # cad_document_v17.md section 11.8: each pair in contact that touches, after the overlaps
    out += [(f"contacts/{t}/{k}", e[k]) for t, e in v.get("contacts", {}).items()
            for k in ("normal_force_n", "area_mm2", "max_pressure_pa", "max_gap_mm")]
    for b, e in bodies.items():
        out += [(f"bodies/{b}/{k}", e[k]) for k in ("max_displacement_mm", "max_von_mises_pa", "min_principal_pa",
                                                    "max_principal_pa")]
    out.append(("load_work_j", v["load_work_j"]))
    return out


#: cad_document_v13.md section 10: the result names before the rates of held faces were read from the assembled
#: residual, each read as the name that replaced it (same shape; the values are read as written)
EARLIER = {"cad-steady-heat-v3": "cad-steady-heat-v4", "cad-transient-heat-v1": "cad-transient-heat-v2",
           "cad-electric-v1": "cad-electric-v2", "cad-joule-v1": "cad-joule-v2",
           "cad-structural-v1": "cad-structural-v2", "cad-sweep-v1": "cad-sweep-v2"}


def current_name(result):
    """A record's result name as the current one: an earlier name of ``EARLIER`` reads as its successor."""
    return EARLIER.get(result, result)


def _coupling(c):
    """cad_document_v14.md section 10: ``coupling/iterations`` after the heat part, the count of a steady run and
    the largest per-interval count of a transient one."""
    if not c:
        return []
    n = c["iterations"]
    return [("coupling/iterations", max(n) if isinstance(n, list) else n)]


def _strain(v):
    """Section 10: the thermal strain extremes of a ``cad-structural-v3`` structure part, after it."""
    return [("thermal_strain_min", v["thermal_strain_min"]), ("thermal_strain_max", v["thermal_strain_max"])] \
        if "thermal_strain_min" in v else []


def _flat(noted, v):
    """cad_document_v16.md section 22, last: for a record's ``flat_maxima``, the largest von Mises stress without the
    near-flat elements of the noted bodies, of the whole model when its own largest is a noted body's, then of each one."""
    if not noted:
        return []
    without = {b: e["max_von_mises_without_flat_pa"] for b, e in noted["bodies"].items()
               if "max_von_mises_without_flat_pa" in e}
    listed = {b: e["max_von_mises_pa"] for b, e in v["bodies"].items()}
    # a noted body with no other element has no such value, and then the whole model has none either
    whole = max((without.get(b) if b in noted["bodies"] else x for b, x in listed.items()), default=None) \
        if set(noted["bodies"]) == set(without) else None
    out = [("max_von_mises_without_flat_pa", whole)] if whole is not None and whole < max(listed.values()) else []
    return out + [(f"bodies/{b}/max_von_mises_without_flat_pa", x) for b, x in without.items()]


def record_summary(record):
    """The summary of a CAD run record: ``[name, value]`` pairs in section 10's order. A record of an
    earlier result name is summarized as one of the name that replaced it."""
    doc, v, result = record["document"], record["values"], current_name(record["result"])
    if result in ("cad-steady-heat-v4", "cad-transient-heat-v2"):
        parts = _heat(doc, v)
    elif result == "cad-electric-v2":
        parts = _electric(doc, v)
    elif result in ("cad-joule-v2", "cad-joule-v3"):
        parts = _electric(doc, v["electric"]) + _heat(doc, v["heat"]) + _coupling(v.get("coupling"))
    elif result in ("cad-structural-v2", "cad-structural-v3"):
        if "structure" in v:
            parts = (_electric(doc, v["electric"]) if "electric" in v else []) + _heat(doc, v["heat"]) + \
                _coupling(v.get("coupling")) + _structure(doc, v["structure"]) + _strain(v["structure"])
        else:
            parts = _structure(doc, v)
        parts += _flat(record.get("flat_maxima"), v.get("structure", v))
    elif result == "cad-modes-v1":
        # cad_document_v17.md section 4: each frequency by its place in the list, then the solved bodies' mass
        parts = [(f"mode_{i + 1}_hz", m["frequency_hz"]) for i, m in enumerate(v["modes"])] + [("mass_kg", v["mass_kg"])]
    elif result == "cad-buckling-v1":
        # cad_document_v17.md section 17.7: each factor by its place in the list, then the stress at the first
        parts = [(f"factor_{i + 1}", f["load_factor"]) for i, f in enumerate(v["factors"])] + \
            [("stress_at_factor_1_pa", v["factors"][0]["stress_at_factor_pa"])]
    else:
        raise ValueError(f"no summary for a {result!r} record")
    if "contacts_without_area" in record:                # cad_document_v17.md section 13
        parts = [*parts, ("contact_without_area_share", record["contacts_without_area"]["share"])]
    # cad_document_v16.md section 15.5: the study's element_order first, when the document gives it
    study = next((s for s in doc.get("studies", []) if isinstance(s, dict) and s.get("id") == record.get("study")), None)
    if study is not None and "element_order" in study:
        parts = [("element_order", study["element_order"]), *parts]
    elif record.get("study") is None and (record.get("mesh") or {}).get("element_order") == 2:
        parts = [("element_order", 2), *parts]       # section 28.4: a steady heat run at order 2
    return [[name, _number(value)] for name, value in parts]


#: section 10: a summary name's unit from the suffix of its quantity part
UNITS = (("_mm2", "mm\u00b2"), ("_ohm", "\u03a9"), ("_mm", "mm"), ("_pa", "Pa"), ("_k", "K"), ("_w", "W"), ("_a", "A"), ("_v", "V"),
         ("_n", "N"), ("_j", "J"), ("_hz", "Hz"), ("_kg", "kg"))


def summary_unit(name):
    """``cadSummaryUnit``: the unit of a summary name, set by its quantity part, which is the third part of
    ``bodies/<body>/<quantity>`` and of ``contacts/<tag>/<quantity>`` (cad_document_v17.md section 11.8), and the first
    part of every other name (``conditions_w/<id>``, ``reactions_n/<support>/x``); None for a name without a known
    suffix."""
    parts = name.split("/")
    quantity = parts[2] if parts[0] in ("bodies", "contacts") and len(parts) >= 3 else parts[0]
    for suffix, unit in UNITS:
        if quantity.endswith(suffix):
            return unit
    return None


# ---- section 10: tables -----------------------------------------------------------------------------------

def js_number(value):
    """``value`` as ECMAScript's ``Number::toString`` writes it (the shortest round-trip digits)."""
    value = float(value)
    if value == 0:
        return "0"
    if math.isnan(value):
        return "NaN"
    if math.isinf(value):
        return "Infinity" if value > 0 else "-Infinity"
    sign = "-" if value < 0 else ""
    mantissa, _, exponent = repr(abs(value)).partition("e")
    whole, _, fraction = mantissa.partition(".")
    digits = (whole + fraction).lstrip("0")
    # value = 0.<digits> x 10^n with digits the shortest round-trip digits (repr gives them)
    n = len(whole.lstrip("0")) if whole.strip("0") else -(len(fraction) - len(fraction.lstrip("0")))
    n += int(exponent or 0)
    digits = digits.rstrip("0") or "0"
    k = len(digits)
    if k <= n <= 21:
        return sign + digits + "0" * (n - k)
    if 0 < n <= 21:
        return sign + digits[:n] + "." + digits[n:]
    if -6 < n <= 0:
        return sign + "0." + "0" * (-n) + digits
    e = n - 1
    body = digits[0] + ("." + digits[1:] if k > 1 else "")
    return sign + body + "e" + ("+" if e > 0 else "-") + str(abs(e))


def _cell(value):
    """One CSV cell as ``cadSweepCsv`` writes it: a number (also a ``Decimal`` of the request reader, which keeps
    the digits as written: ``2.50``, ``1E-7``) as ECMAScript writes the double it parses to, else its text."""
    if value is None:
        return ""
    number = isinstance(value, (int, float, Decimal)) and not isinstance(value, bool)
    text = js_number(value) if number else str(value)
    if any(c in text for c in ',"\r\n'):
        return '"' + text.replace('"', '""') + '"'
    return text


def _csv(rows):
    return "".join(",".join(_cell(c) for c in row) + "\n" for row in rows)


def summary_csv(record):
    """``cadSummaryCsv``: the columns ``name,value``, one row per summary pair."""
    return _csv([["name", "value"], *record_summary(record)])


def sweep_csv(record):
    """``cadSweepCsv``: ``value,status,code`` and every summary name of any point, first-seen order."""
    points = record["values"]["points"]
    names = []
    for p in points:
        for name, _ in p.get("summary", []):
            if name not in names:
                names.append(name)
    rows = [["value", "status", "code", *names]]
    for p in points:
        values = dict(p.get("summary", []))
        rows.append([p["value"], p["status"], p.get("code"), *[values.get(n) for n in names]])
    return _csv(rows)


def time_series_csv(record):
    """``cadTimeSeriesCsv`` of a transient heat part: ``time_s``, each thermal condition's rate over the
    interval ending at the row's time (empty in the first row), and each body's ``minimum_k``,
    ``maximum_k`` and ``stored_j``. A record without one: ``Refused`` ``CAD_EXPORT`` ``maps``, as
    ``cadTimeSeriesCsv`` throws."""
    v = record["values"]
    heat = v["heat"] if "heat" in v else v
    if "times_s" not in heat:
        raise Refused("CAD_EXPORT", "This run has no time series.", reason="maps")
    doc = record["document"]
    conditions = _ids(doc, THERMAL, heat["conditions_w"])
    header = ["time_s", *[f"conditions_w/{c}" for c in conditions]]
    for b in heat["bodies"]:
        header += [f"bodies/{b}/minimum_k", f"bodies/{b}/maximum_k", f"bodies/{b}/stored_j"]
    rows = [header]
    for i, t in enumerate(heat["times_s"]):
        row = [t, *[heat["conditions_w"][c][i - 1] if i else None for c in conditions]]
        for e in heat["bodies"].values():
            row += [e["minimum_k"][i], e["maximum_k"][i], e["stored_j"][i]]
        rows.append(row)
    return _csv(rows)
