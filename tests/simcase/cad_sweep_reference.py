# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent reading of contract version 12 sections 5 and 10 (cad_document_v12.md): a sweep point's
document, a record's summary and the CSV tables, written from the contract's text alone, importing nothing
of Studio's record module or the server's.

It makes the expected outputs of the twin fixtures (cad_sweep_twins.json) that Studio's JavaScript
(cadSweepPoint, cadRecordSummary, cadSummaryCsv, cadSweepCsv, cadTimeSeriesCsv) and the server's Python
must both give, bit for bit."""
import copy
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from cad_export_readers import js_number  # noqa: E402

THERMAL = ("fixed_temperature", "convection", "heat_flux")
ELECTRIC = ("potential",)
SUPPORTS = ("fixed", "displacement", "symmetry")
LOADS = ("pressure", "force")
MATERIAL_ORDER = ("id", "name", "thermal_conductivity", "density", "specific_heat", "electrical_conductivity",
                  "young_modulus", "poisson_ratio", "thermal_expansion")
BODY_ORDER = ("body", "material", "heat_source_density", "mesh_size")


# ---- section 5: a sweep point -----------------------------------------------------------------------

def _insert(entry, key, value, order):
    """entry with key set to value, a new key placed in the writers' order."""
    if key in entry:
        entry[key] = value
        return entry
    rank = {k: i for i, k in enumerate(order)}
    out = {}
    placed = False
    for k, v in entry.items():
        if not placed and rank.get(k, len(order)) > rank[key]:
            out[key] = value
            placed = True
        out[k] = v
    if not placed:
        out[key] = value
    return out


def sweep_point(doc, sweep_id, k):
    """The document with the k-th value of the sweep written to its parameter's field, every other key
    unchanged, the sweep entry included."""
    out = copy.deepcopy(doc)
    (sweep,) = [s for s in out["studies"] if s["id"] == sweep_id]
    p, value = sweep["parameter"], sweep["values"][k]
    kind = p["kind"]
    if kind == "dimension":
        (sketch,) = [c for c in out["commands"] if c["op"] == "sketch" and c["id"] == p["sketch"]]
        (con,) = [c for c in sketch["constraints"] if c["id"] == p["constraint"]]
        con["value"] = value
    elif kind == "feature":
        (cmd,) = [c for c in out["commands"] if c["id"] == p["feature"]]
        cmd[p["key"]] = value
    elif kind == "material":
        i = [j for j, m in enumerate(out["materials"]) if m["id"] == p["material"]][0]
        out["materials"][i] = _insert(out["materials"][i], p["key"], value, MATERIAL_ORDER)
    elif kind == "condition":
        (cond,) = [c for c in out["conditions"] if c["id"] == p["condition"]]
        cond[p["key"]] = value
    elif kind == "body":
        i = [j for j, b in enumerate(out["bodies"]) if b["body"] == p["body"]][0]
        out["bodies"][i] = _insert(out["bodies"][i], p["key"], value, BODY_ORDER)
    else:
        raise ValueError(kind)
    return out


# ---- section 10: the summary --------------------------------------------------------------------------

def _last(v):
    return v[-1] if isinstance(v, list) else v


def _zero(v):
    v = float(v)
    if v != v or v in (math.inf, -math.inf):
        raise ValueError("a summary holds no NaN or infinity")
    return 0.0 if v == 0 else v


def _conditions(doc, kinds):
    return [c for c in doc["conditions"] if c["kind"] in kinds]


def heat_part(doc, v):
    bodies = list(v["bodies"])
    lo = [_last(v["bodies"][b]["minimum_k"]) for b in bodies]
    hi = [_last(v["bodies"][b]["maximum_k"]) for b in bodies]
    out = [["maximum_k", max(hi)], ["minimum_k", min(lo)]]
    for c in _conditions(doc, THERMAL):
        out.append([f"conditions_w/{c['id']}", _last(v["conditions_w"][c["id"]])])
    for tag, entry in v["interfaces"].items():
        out.append([f"interfaces_w/{tag}", _last(entry["w"])])
    for b, a, z in zip(bodies, lo, hi):
        out += [[f"bodies/{b}/minimum_k", a], [f"bodies/{b}/maximum_k", z]]
    out.append(["balance_w", _last(v["balance_w"])])
    return out


def electric_part(doc, v):
    out = []
    potentials = _conditions(doc, ELECTRIC)
    if len(potentials) == 2 and potentials[0]["volts"] != potentials[1]["volts"]:
        first, second = potentials
        out.append(["resistance_ohm", (first["volts"] - second["volts"]) / v["conditions"][first["id"]]["a"]])
    out.append(["power_w", v["power_w"]])
    for c in potentials:
        out.append([f"conditions_a/{c['id']}", v["conditions"][c["id"]]["a"]])
    for tag, entry in v["interfaces"].items():
        out.append([f"interfaces_a/{tag}", entry["a"]])
    for b, entry in v["bodies"].items():
        if "minimum_v" in entry:
            out += [[f"bodies/{b}/minimum_v", entry["minimum_v"]], [f"bodies/{b}/maximum_v", entry["maximum_v"]]]
    return out


def structure_part(doc, v):
    bodies = list(v["bodies"])
    out = [["max_displacement_mm", max(v["bodies"][b]["max_displacement_mm"] for b in bodies)],
           ["max_von_mises_pa", max(v["bodies"][b]["max_von_mises_pa"] for b in bodies)]]
    for c in _conditions(doc, SUPPORTS):
        x, y, z = v["reactions_n"][c["id"]]
        out += [[f"reactions_n/{c['id']}/x", x], [f"reactions_n/{c['id']}/y", y], [f"reactions_n/{c['id']}/z", z],
                [f"reactions_n/{c['id']}/magnitude", math.sqrt(x * x + y * y + z * z)]]
    for c in _conditions(doc, LOADS):
        x, y, z = v["loads_n"][c["id"]]
        out += [[f"loads_n/{c['id']}/x", x], [f"loads_n/{c['id']}/y", y], [f"loads_n/{c['id']}/z", z]]
    for tag, entry in v["overlaps"].items():
        out.append([f"overlaps_mm/{tag}", entry["max_overlap_mm"]])
    for b in bodies:
        e = v["bodies"][b]
        out += [[f"bodies/{b}/{k}", e[k]] for k in ("max_displacement_mm", "max_von_mises_pa", "min_principal_pa",
                                                     "max_principal_pa")]
    out.append(["load_work_j", v["load_work_j"]])
    return out


def record_summary(record):
    """cadRecordSummary: the [name, value] pairs of a record, in the contract's order."""
    doc, v, result = record["document"], record["values"], record["result"]
    # cad_document_v13.md section 10: an earlier result name reads as the one that replaced it
    result = {"cad-steady-heat-v3": "cad-steady-heat-v4", "cad-transient-heat-v1": "cad-transient-heat-v2",
              "cad-electric-v1": "cad-electric-v2", "cad-joule-v1": "cad-joule-v2",
              "cad-structural-v1": "cad-structural-v2"}.get(result, result)
    if result in ("cad-steady-heat-v4", "cad-transient-heat-v2"):
        out = heat_part(doc, v)
    elif result == "cad-electric-v2":
        out = electric_part(doc, v)
    elif result == "cad-joule-v2":
        out = electric_part(doc, v["electric"]) + heat_part(doc, v["heat"])
    elif result == "cad-structural-v2":
        if "structure" in v:
            out = (electric_part(doc, v["electric"]) if "electric" in v else []) + heat_part(doc, v["heat"]) \
                + structure_part(doc, v["structure"])
        else:
            out = structure_part(doc, v)
    else:
        raise ValueError(result)
    return [[name, _zero(value)] for name, value in out]


# ---- section 10: the tables -------------------------------------------------------------------------

def _cell(text):
    if any(ch in text for ch in ',"\n\r'):
        return '"' + text.replace('"', '""') + '"'
    return text


def _row(cells):
    return ",".join(_cell(c) for c in cells) + "\n"


def summary_csv(record):
    return _row(["name", "value"]) + "".join(_row([n, js_number(v)]) for n, v in record_summary(record))


def sweep_csv(record):
    points = record["values"]["points"]
    names = []
    for p in points:
        for n, _ in p.get("summary") or []:
            if n not in names:
                names.append(n)
    out = _row(["value", "status", "code"] + names)
    for p in points:
        values = dict(p.get("summary") or [])
        out += _row([js_number(p["value"]), p["status"], p.get("code") or ""]
                    + [js_number(values[n]) if n in values else "" for n in names])
    return out


def _heat_values(record):
    v = record["values"]
    if "times_s" in v:
        return v
    if "heat" in v and "times_s" in v["heat"]:
        return v["heat"]
    raise ValueError("no transient heat part")


def time_series_csv(record):
    doc, v = record["document"], _heat_values(record)
    conds = [c["id"] for c in _conditions(doc, THERMAL)]
    bodies = list(v["bodies"])
    header = ["time_s"] + [f"conditions_w/{c}" for c in conds]
    for b in bodies:
        header += [f"bodies/{b}/minimum_k", f"bodies/{b}/maximum_k", f"bodies/{b}/stored_j"]
    out = _row(header)
    for i, t in enumerate(v["times_s"]):
        cells = [js_number(t)] + [js_number(v["conditions_w"][c][i - 1]) if i else "" for c in conds]
        for b in bodies:
            e = v["bodies"][b]
            cells += [js_number(e["minimum_k"][i]), js_number(e["maximum_k"][i]), js_number(e["stored_j"][i])]
        out += _row(cells)
    return out


UNITS = (("_ohm", "Ω"), ("_mm", "mm"), ("_pa", "Pa"), ("_k", "K"), ("_w", "W"), ("_a", "A"), ("_v", "V"), ("_n", "N"),
         ("_j", "J"))


def summary_unit(name):
    """cadSummaryUnit: the unit of a summary name's quantity part, the third part of bodies/<body>/<quantity>
    and the first part otherwise (contract version 12 section 10, d7f494aa)."""
    parts = name.split("/")
    quantity = parts[2] if parts[0] == "bodies" and len(parts) >= 3 else parts[0]
    for suffix, unit in UNITS:
        if quantity.endswith(suffix):
            return unit
    raise ValueError(f"no unit for {name!r}")
