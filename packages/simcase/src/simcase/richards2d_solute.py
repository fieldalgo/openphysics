# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The ``solute`` block of ``flow.richards2d``: dissolved solutes carried by the flow (galerkin.richards_solute).

A document without ``solute`` is unchanged. With it, the transient study runs ``solve_richards_solute`` with the
flow's keywords; the flow's summary and fields stay as they are and the block adds a ``solute`` summary row per
species and a ``concentration`` field with a component per species. See docs/packages/simcase/richards2d.md#solutes.
"""
import math

import numpy as np

from . import em_axisymmetric as common

KEY = "solute"
TYPE = "flow.richards2d"
SPECIES_QUANTITIES = ("diffusion_coefficient", "longitudinal_dispersivity", "transverse_dispersivity",
                      "distribution_coefficient", "liquid_first_order_rate_constant",
                      "sorbed_first_order_rate_constant")
#: keys refused by name with the key to write (R72)
REFUSED_SPECIES_KEYS = {
    "retardation_factor": "give distribution_coefficient and the physics entry's bulk_mass_density; the retardation "
                          "follows from the water content",
    "dispersivity": "give longitudinal_dispersivity and transverse_dispersivity",
    "tortuosity": "the Millington-Quirk factor is computed from the water content and the soil's theta_s",
    "decay_rate": "give liquid_first_order_rate_constant or sorbed_first_order_rate_constant (the phase that decays)",
    "porosity": "the soil's saturated_water_content is the porosity",
}
#: W-RICHARDS-STEP-PEAK on a concentration table: the hidden solute load over the load of the study (amendment 3)
STEP_HIDDEN_LOAD_SHARE = 0.01


def _refuse(message, path=None, code="E-CONTRACT"):
    common.refuse(message, path, code)


def slots(p):
    """The slots of the block under the physics pattern ``p`` (data only)."""
    s = f"{p}.{KEY}"
    out = [{"pattern": s, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{s}.species", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": f"{s}.species.*", "kind": "structural", "forms": ["OBJECT"]}]
    out += [{"pattern": f"{s}.species.*.{q}", "kind": "quantity", "quantity": q, "forms": ["QS"]}
            for q in SPECIES_QUANTITIES]
    out += [{"pattern": f"{s}.species.*.{k}", "kind": "refused", "code": "E-KEY-UNKNOWN",
             "message": f"{k} is not a key of a solute species: {why}"} for k, why in REFUSED_SPECIES_KEYS.items()]
    out += [{"pattern": f"{s}.initial_concentration", "kind": "structural", "forms": ["OBJECT"], "required": True},
            {"pattern": f"{s}.initial_concentration.*", "kind": "quantity", "quantity": "initial_concentration",
             "forms": ["QS"]},
            {"pattern": f"{s}.inflow_concentration", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{s}.inflow_concentration.*", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{s}.inflow_concentration.*.*", "kind": "quantity", "quantity": "inflow_concentration",
             "forms": ["QS", "AV", "OBJECT"]},
            {"pattern": f"{s}.inflow_concentration.*.*.waveform", "kind": "enum", "values": ["table"],
             "required": True},
            {"pattern": f"{s}.inflow_concentration.*.*.time", "kind": "quantity", "quantity": "time",
             "forms": ["TA"], "required": True},
            {"pattern": f"{s}.inflow_concentration.*.*.values", "kind": "quantity",
             "quantity": "inflow_concentration", "forms": ["TA"], "required": True},
            {"pattern": f"{s}.prescribed_concentration", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{s}.prescribed_concentration.*", "kind": "structural", "forms": ["OBJECT"]},
            {"pattern": f"{s}.prescribed_concentration.*.*", "kind": "quantity",
             "quantity": "prescribed_concentration", "forms": ["QS"]},
            {"pattern": f"{s}.advection", "kind": "enum", "values": ["upwind", "central"]},
            {"pattern": f"{p}.bulk_mass_density", "kind": "quantity", "quantity": "bulk_mass_density",
             "forms": ["QS"]}]
    return out


def _is_table(v):
    return isinstance(v, dict)


def _table(spec):
    return np.asarray(spec["time"], dtype=float), np.asarray(spec["values"], dtype=float)


def validate(doc, p, path, steady):
    """The block's refusals R62-R73 that need no mesh (the registry and the slots hold the units and domains)."""
    if KEY not in p:
        if p.get("bulk_mass_density") is not None:
            _refuse(f"{path}.bulk_mass_density: a bulk density is a key of the solute block's soils; give a solute "
                    "block or leave it out", f"{path}.bulk_mass_density")
        return
    at = f"{path}.{KEY}"
    if steady:
        _refuse(f"{at}: the solute is transported in a transient study only (a steady transport is not offered)", at)
    block = p[KEY]
    species = block.get("species") or {}
    if not species:
        _refuse(f"{at}.species: give at least one solute species", f"{at}.species", "E-KEY-MISSING")
    names = list(species)
    init = block.get("initial_concentration") or {}
    for n in names:
        if n not in init:
            _refuse(f"{at}.initial_concentration: give the initial concentration of {n!r}",
                    f"{at}.initial_concentration", "E-KEY-MISSING")
    for n in init:
        if n not in names:
            _refuse(f"{at}.initial_concentration.{n}: {n!r} is not a species of the block",
                    f"{at}.initial_concentration.{n}", "E-SELECTION-UNKNOWN")
    if any(float(s.get("distribution_coefficient", 0.0) or 0.0) > 0 for s in species.values()) \
            and p.get("bulk_mass_density") is None:
        _refuse(f"{at}.species: a distribution_coefficient > 0 needs the physics entry's bulk_mass_density (kg/m^3)",
                f"{at}.species", "E-KEY-MISSING")
    kinds = {}
    for key in ("prescribed_pressure_head", "inward_volumetric_flux", "rainfall_rate", "atmospheric_boundary",
                "water_level_elevation"):
        for b in (p.get(key) or {}):
            kinds[b] = key
    for key in ("free_drainage", "seepage_face"):
        for b in (p.get(key) or []):
            kinds[b] = key
    inflow = block.get("inflow_concentration") or {}
    prescribed = block.get("prescribed_concentration") or {}
    for mapping, key in ((inflow, "inflow_concentration"), (prescribed, "prescribed_concentration")):
        for b, per in mapping.items():
            if b not in kinds:
                _refuse(f"{at}.{key}.{b}: {b!r} is not a boundary name of the physics entry", f"{at}.{key}.{b}",
                        "E-SELECTION-UNKNOWN")
            for n in per:
                if n not in names:
                    _refuse(f"{at}.{key}.{b}.{n}: {n!r} is not a species of the block", f"{at}.{key}.{b}.{n}",
                            "E-SELECTION-UNKNOWN")
    for b, per in inflow.items():
        if kinds[b] in ("free_drainage", "seepage_face"):
            _refuse(f"{at}.inflow_concentration.{b}: no water enters through the {kinds[b]} name {b!r}",
                    f"{at}.inflow_concentration.{b}")
        for n in per:
            if n in prescribed.get(b, {}):
                _refuse(f"{at}.prescribed_concentration.{b}.{n}: {n!r} on {b!r} has an inflow_concentration too; "
                        "give one of them", f"{at}.prescribed_concentration.{b}.{n}")
    # a concentration is an amount per volume of water: >= 0 (post hoc, review N1)
    for key, mapping in (("initial_concentration", {"": init}), ("inflow_concentration", inflow),
                         ("prescribed_concentration", prescribed)):
        for b, per in mapping.items():
            for n, v in per.items():
                values = _table(v)[1] if _is_table(v) else np.array([float(v)])
                if np.any(values < 0):
                    where = f"{at}.{key}.{b}.{n}" if b else f"{at}.{key}.{n}"
                    _refuse(f"{where}: a concentration is >= 0 mol/m^3 (got {float(np.min(values)):g})", where,
                            "E-DOMAIN")
    for b, kind in kinds.items():
        if not _takes_water(p, b, kind):
            continue
        for n in names:
            if n not in inflow.get(b, {}) and n not in prescribed.get(b, {}):
                _refuse(f"{at}.inflow_concentration.{b}: water can enter through {b!r}; give the concentration of "
                        f"{n!r} it carries (0 for clean water)", f"{at}.inflow_concentration", "E-KEY-MISSING")


def _takes_water(p, b, kind):
    if kind in ("prescribed_pressure_head", "water_level_elevation", "rainfall_rate"):
        return True
    if kind == "inward_volumetric_flux":
        v = p["inward_volumetric_flux"][b]
        return _is_table(v) or float(v) > 0
    if kind == "atmospheric_boundary":
        rain = p["atmospheric_boundary"][b].get("rainfall_rate", 0.0)
        return _is_table(rain) or float(rain) > 0
    return False


def notes(doc, p, path, note):
    """I-RICHARDS-SOLUTE-WITHDRAWAL: an inward-flux name whose value is outward in a document with a solute block."""
    if KEY not in p:
        return
    for b, v in (p.get("inward_volumetric_flux") or {}).items():
        outward = bool(np.any(_table(v)[1] < 0)) if _is_table(v) else float(v) < 0
        if outward:
            note(doc, "I-RICHARDS-SOLUTE-WITHDRAWAL", f"{path}.inward_volumetric_flux.{b}",
                 f"inward_volumetric_flux {b!r} takes water out: the solute leaves with that water at the resident "
                 "concentration; evaporation, which leaves the solute behind, belongs in atmospheric_boundary")


class TableConcentration:
    """A concentration table: its value at t, held at both ends, and its exact integral over [t0, t1], which the
    engine takes as the step mean (post hoc, review: a 3-point rule missed or multiplied a pulse inside a step)."""

    def __init__(self, spec):
        self.t, self.v = _table(spec)

    def __call__(self, x):
        return float(np.interp(float(x), self.t, self.v))

    def integral(self, t0, t1):
        return _product_integral(self.t, self.v, np.array([t0]), np.array([1.0]), float(t0), float(t1))


def _step_mean_callback(spec):
    if not _is_table(spec):
        return float(spec)
    return TableConcentration(spec)


def arguments(doc, p, gravity, atmospheric_potential):
    """The keywords of solve_richards_solute beyond the flow's."""
    from galerkin.richards_solute import Solute
    block = p[KEY]
    solutes = []
    for n, s in block["species"].items():
        kw = {q: float(s[q]) for q in SPECIES_QUANTITIES if s.get(q) is not None}
        solutes.append(Solute(name=n, **kw))
    out = {"solutes": tuple(solutes),
           "initial_concentration": {n: float(v) for n, v in block["initial_concentration"].items()},
           "inflow_concentration": {b: {n: _step_mean_callback(v) for n, v in per.items()}
                                    for b, per in (block.get("inflow_concentration") or {}).items()},
           "prescribed_concentration": {b: {n: float(v) for n, v in per.items()}
                                        for b, per in (block.get("prescribed_concentration") or {}).items()},
           "advection": block.get("advection", "upwind")}
    if p.get("bulk_mass_density") is not None:
        out["bulk_mass_density"] = float(p["bulk_mass_density"])
    rain = {}
    for b, entry in (p.get("atmospheric_boundary") or {}).items():
        part = entry.get("rainfall_rate", 0.0)
        rain[b] = (0.0 if not _is_table(part) and float(part) == 0.0
                   else atmospheric_potential({"rainfall_rate": part}, gravity))
    if rain:
        out["atmospheric_rain"] = rain
    return out


def _product_integral(ta, va, tb, vb, t0, t1):
    """Exact integral over [t0, t1] of the product of two piecewise-linear functions (held at both ends)."""
    knots = np.unique(np.concatenate([[t0, t1], ta[(ta > t0) & (ta < t1)], tb[(tb > t0) & (tb < t1)]]))
    total = 0.0
    for a, b in zip(knots[:-1], knots[1:]):
        m = 0.5 * (a + b)
        fa, fm, fb = (np.interp(x, ta, va) * np.interp(x, tb, vb) for x in (a, m, b))
        total += (b - a) * (fa + 4 * fm + fb) / 6.0
    return float(total)


def hidden_load(c_spec, q_spec, times):
    """(per-step |int c q dt - dt c_mean q_mean|, the study's int c q dt) of a concentration and a water table."""
    tc, vc = _table(c_spec) if _is_table(c_spec) else (np.array([times[0]]), np.array([float(c_spec)]))
    tq, vq = _table(q_spec) if _is_table(q_spec) else (np.array([times[0]]), np.array([float(q_spec)]))
    ones = (np.array([times[0]]), np.array([1.0]))
    hidden = []
    for t0, t1 in zip(times[:-1], times[1:]):
        dt = t1 - t0
        cq = _product_integral(tc, vc, tq, vq, t0, t1)
        cm = _product_integral(tc, vc, *ones, t0, t1) / dt
        qm = _product_integral(tq, vq, *ones, t0, t1) / dt
        hidden.append(abs(cq - dt * cm * qm))
    return np.array(hidden), _product_integral(tc, vc, tq, vq, times[0], times[-1])


def check_concentration_tables(doc, p, path, note, rain_factor_of):
    """W-RICHARDS-STEP-PEAK at a concentration table whose hidden solute load is above STEP_HIDDEN_LOAD_SHARE of
    its load (amendment 2, A2.0): only where the name's water inflow is itself a table (a constant one hides
    nothing)."""
    if KEY not in p:
        return
    times = [float(v) for v in doc.si["study"]["time"]]
    for b, per in (p[KEY].get("inflow_concentration") or {}).items():
        if b in (p.get("inward_volumetric_flux") or {}):
            q = p["inward_volumetric_flux"][b]
        elif b in (p.get("rainfall_rate") or {}):
            q = p["rainfall_rate"][b]
        elif b in (p.get("atmospheric_boundary") or {}):
            q = p["atmospheric_boundary"][b].get("rainfall_rate", 0.0)
        else:
            continue
        if not _is_table(q):
            continue
        for n, c in per.items():
            if not _is_table(c):
                continue
            hidden, total = hidden_load(c, q, times)
            if total > 0 and float(np.sum(hidden)) > STEP_HIDDEN_LOAD_SHARE * abs(total):
                k = int(np.argmax(hidden)) + 1
                note(doc, "W-RICHARDS-STEP-PEAK", f"{path}.{KEY}.inflow_concentration.{b}.{n}",
                     f"the concentration table of {n!r} on {b!r} and its water table vary together inside the "
                     f"study's steps: the step means hide {float(np.sum(hidden)) / abs(total):.3g} of the solute load "
                     f"(most in step {k}, to t = {times[k]:g} s); put study times at the tables' times there")


def solute_notes(doc, result, path, note):
    """The diagnostics of a solved block: I-RICHARDS-SOLUTE-SUBSTEPS, W-RICHARDS-SOLUTE-DISPERSION (also at an
    evaporating surface), W-RICHARDS-SOLUTE-RANGE and W-RICHARDS-SOLUTE-NEGATIVE."""
    from galerkin.richards_solute import EVAPORATION_LAYER_SENTENCE, NUMERICAL_DISPERSION_RATIO_LIMIT, RANGE_SENTENCE
    from galerkin.species_transport import NEGATIVE_CONCENTRATION_TOLERANCE
    at = f"{path}.{KEY}"
    steps = np.asarray(result.transport_substeps)
    if len(steps) > 1 and int(steps[1:].max()) > 1:
        note(doc, "I-RICHARDS-SOLUTE-SUBSTEPS", at,
             f"the solute took up to {int(steps[1:].max())} transport substeps in one study step (Courant limit 1)")
    rl = float(np.max(result.maximum_numerical_dispersion_ratio))
    rt = float(np.max(result.maximum_transverse_numerical_dispersion_ratio))
    if max(rl, rt) > NUMERICAL_DISPERSION_RATIO_LIMIT:
        which = "along" if rl >= rt else "across"
        note(doc, "W-RICHARDS-SOLUTE-DISPERSION", at,
             f"the ratio of numerical to physical dispersion {which} the flow reaches {max(rl, rt):.3g} (longitudinal "
             f"{rl:.3g}, transverse {rt:.3g}, counted where the concentration varies across the flow), above "
             f"{NUMERICAL_DISPERSION_RATIO_LIMIT:g}: a front spreads about {100 * (math.sqrt(1 + max(rl, rt)) - 1):.0f} % "
             f"wider {which} the flow than it should; refine the mesh or shorten the steps")
    for sentence in result.warnings:
        named = [n for n in result.concentration if f"{n!r}" in sentence]
        where = f"{at}.species.{named[0]}" if named else at
        if sentence.startswith(EVAPORATION_LAYER_SENTENCE):
            note(doc, "W-RICHARDS-SOLUTE-DISPERSION", where, sentence)
        elif sentence.startswith(RANGE_SENTENCE):
            note(doc, "W-RICHARDS-SOLUTE-RANGE", where, sentence)
    for n, c in result.concentration.items():
        a = np.asarray(c)
        finite = a[np.isfinite(a)]
        own = float(np.max(np.abs(finite))) if finite.size else 0.0
        low = float(np.min(finite)) if finite.size else 0.0
        if low < -max(NEGATIVE_CONCENTRATION_TOLERANCE * own, 64 * np.finfo(float).eps * own):
            note(doc, "W-RICHARDS-SOLUTE-NEGATIVE", f"{at}.species.{n}",
                 f"the concentration of {n!r} falls to {low:.3g} mol/m^3 (its largest {own:.3g}); nothing is clipped")


def summary(result, vo, ta):
    """The ``solute`` summary row: per species the engine's arrays, unchanged."""
    out = {}
    for n in result.concentration:
        dep = np.asarray(result.deposited_species_per_depth[n]).sum(axis=1)
        out[n] = {
            "stored_species_amount": ta(result.stored_species_per_depth[n], "stored_species_per_depth"),
            "deposited_species_amount": ta(dep, "deposited_species_per_depth"),
            "inward_species_rate_per_depth": {t: ta(v, "inward_species_rate_per_depth")
                                              for t, v in result.inward_species_rate_per_depth[n].items()},
            "runoff_species_rate_per_depth": {t: ta(v, "runoff_species_rate_per_depth")
                                              for t, v in result.runoff_species_rate_per_depth[n].items()},
            "rejected_species_rate_per_depth": {t: ta(v, "rejected_species_rate_per_depth")
                                                for t, v in result.rejected_species_rate_per_depth[n].items()},
            "decay_species_rate_per_depth": ta(result.decay_species_rate_per_depth[n],
                                               "decay_species_rate_per_depth"),
            "residual_species_rate_per_depth": ta(result.residual_species_rate_per_depth[n],
                                                  "residual_species_rate_per_depth"),
            "relative_species_balance": ta(result.relative_species_balance[n], "relative_species_balance"),
            "cumulative_relative_species_balance": vo(float(result.cumulative_relative_species_balance[n]),
                                                      "cumulative_relative_species_balance"),
            "minimum_concentration": ta(result.minimum_concentration[n], "minimum_concentration"),
            "maximum_concentration": ta(result.maximum_concentration[n], "maximum_concentration"),
            "negative_node_count": [int(k) for k in result.negative_node_count[n]],
            "molecular_diffusion": ("none (diffusion_coefficient not given)" if not result.molecular_diffusion[n]
                                    else "Millington-Quirk"),
        }
    return {"species": out, "transport_substep_count": [int(k) for k in result.transport_substeps],
            "maximum_courant_number": ta(result.maximum_courant_number, "maximum_courant_number"),
            "maximum_numerical_dispersion_ratio": ta(result.maximum_numerical_dispersion_ratio,
                                                     "maximum_numerical_dispersion_ratio"),
            "maximum_transverse_numerical_dispersion_ratio": ta(
                result.maximum_transverse_numerical_dispersion_ratio, "maximum_transverse_numerical_dispersion_ratio"),
            "engine_warnings": list(result.warnings)}


def field_arrays(result):
    """``concentration`` (K, species, N), the species in the block's order, as other species kinds save it."""
    return {"concentration": np.stack([np.asarray(c, dtype=float) for c in result.concentration.values()], axis=1)}


def log_line(result):
    parts = []
    for n in result.concentration:
        m = np.asarray(result.stored_species_per_depth[n])
        parts.append(f"{n}: stored {m[0]:.6g} -> {m[-1]:.6g} mol/m, SM2 "
                     f"{float(result.cumulative_relative_species_balance[n]):.2g}")
    return "solute: " + "; ".join(parts) if parts else ""

