# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``results.fatigue``: the fatigue life of each tetrahedron from the stress history a run stores.

Post-processing of the two 3D types whose results hold the stress at every study time:
``mechanics.transient_thermoelastic3d`` (thermal cycles) and ``mechanics.transient3d`` (vibration). The stress
tensors become one signed scalar per tetrahedron and time (``galerkin.fatigue.equivalent_stress``), and each region's
histories are counted and summed over its material's Basquin curve (``galerkin.fatigue.basquin_damage``: rainflow, then
Miner's sum, with an optional mean stress correction). The engine's numbers are saved unchanged.

The history is the stored study times and nothing between them. Without ``results.fatigue`` a run is what it was.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .diagnostics import DocumentError

WHERE = "results.fatigue"
#: the physics types whose results hold a stress history
TYPES = ("mechanics.transient_thermoelastic3d", "mechanics.transient3d")
MEASURES = ("signed_von_mises", "maximum_principal")
#: the document's names of the corrections; "none" is the engine's None
CORRECTIONS = ("none", "goodman", "gerber", "swt")
#: the corrections that read ultimate_tensile_strength
STRENGTH_CORRECTIONS = ("goodman", "gerber")
CURVE_KEYS = ("fatigue_strength_coefficient", "fatigue_strength_exponent")
STRENGTH_KEY = "ultimate_tensile_strength"
MATERIAL_KEYS = CURVE_KEYS + (STRENGTH_KEY,)
#: the most stress values (tetrahedra x study times) one document counts: the count is a Python loop, measured at 0.6 to
#: 4.4 microseconds a value
MAXIMUM_VALUES = 20_000_000
#: how many cycles of the worst tetrahedron the summary lists, the most damaging first
LISTED_CYCLES = 20
UNBOUNDED = "W-FATIGUE-UNBOUNDED"
#: the measure misses a part of the stress range: counted along the largest change of the stress, the same history
#: damages as a stress more than SIGN_CHANGE higher would
SIGN = "W-FATIGUE-SIGN"
SIGN_CHANGE = 0.05
#: the arrays a run with results.fatigue adds, after its own: name -> (registry quantity, location)
FIELDS = {"miner_sum": ("miner_sum", "tetrahedra"), "repeats_to_failure": ("repeats_to_failure", "tetrahedra")}


def _refuse(message, path=WHERE, code="E-CONTRACT"):
    raise DocumentError(f"{path}: {message}", path=path, code=code)


def slots() -> list[dict]:
    """The rows of ``results.fatigue``; a document of another physics type is refused by name."""
    return [{"pattern": WHERE, "kind": "structural", "forms": ["OBJECT"], "read_types": list(TYPES),
             "unread_message": f"{WHERE} reads a stored stress history, which only {' and '.join(TYPES)} have"},
            {"pattern": f"{WHERE}.periodic", "kind": "bool", "required": True},
            {"pattern": f"{WHERE}.equivalent_stress_measure", "kind": "enum", "values": list(MEASURES),
             "required": True},
            {"pattern": f"{WHERE}.mean_stress_correction", "kind": "enum", "values": list(CORRECTIONS),
             "required": True}]


def requested(doc):
    """The document's ``results.fatigue``, or None."""
    return (doc.si.get("results") or {}).get("fatigue")


def validate(doc, plan) -> None:
    """Refuse fatigue constants no one asked for, and a request whose materials do not give what it needs."""
    spec, materials = requested(doc), doc.si["materials"]
    if spec is None:
        for name, record in materials.items():
            for key in MATERIAL_KEYS:
                if key in record:
                    _refuse(f"read by {WHERE} only, which this document does not ask for", f"materials.{name}.{key}")
        return
    correction = spec["mean_stress_correction"]
    needs_strength = correction in STRENGTH_CORRECTIONS
    for name in dict.fromkeys(plan.regions.values()):
        record = materials[name]
        for key in CURVE_KEYS + ((STRENGTH_KEY,) if needs_strength else ()):
            if key not in record:
                why = f'mean_stress_correction "{correction}"' if key == STRENGTH_KEY else WHERE
                _refuse(f"{name} gives no {key}; {why} needs it for every material of the mesh",
                        f"materials.{name}.{key}", "E-PROPERTY-MISSING")
        if STRENGTH_KEY in record and not needs_strength:
            _refuse(f'used only by mean_stress_correction "goodman" and "gerber", not by "{correction}"',
                    f"materials.{name}.{STRENGTH_KEY}")


def summary_lines(doc) -> list[str]:
    """The document summary's line about the request; none without one."""
    spec = requested(doc)
    if spec is None:
        return []
    return [f"  fatigue: {'one period of a repeating history' if spec['periodic'] else 'the history once'}, "
            f"{spec['equivalent_stress_measure']}, mean stress correction {spec['mean_stress_correction']}"]


def check_size(doc, mesh, times) -> None:
    if requested(doc) is None:
        return
    values = int(times) * int(mesh.num_tets)
    if values > MAXIMUM_VALUES:
        _refuse(f"{int(times):,} study times on {int(mesh.num_tets):,} tetrahedra are {values:,} stress values to count, "
                f"above {MAXIMUM_VALUES:,}; give fewer study times or a coarser mesh", WHERE, "E-DOMAIN")


@dataclass
class FatigueLife:
    """Miner's sum and the repeats to failure of every tetrahedron (T,), and the counted cycles and their damage of the
    worst one (``cycles``, a ``galerkin.fatigue.RainflowCycles``; its indices are study-time indices)."""

    spec: dict
    miner_sum: np.ndarray
    repeats_to_failure: np.ndarray
    tetrahedron: int
    cycles: object
    cycle_damage: np.ndarray

    @property
    def unbounded(self) -> int:
        """How many tetrahedra have an infinite sum: a mean stress at or above the ultimate tensile strength, or a sum
        beyond the largest floating-point number."""
        return int(np.count_nonzero(np.isinf(self.miner_sum)))

    def arrays(self) -> dict:
        return {"miner_sum": self.miner_sum, "repeats_to_failure": self.repeats_to_failure}

    def line(self) -> str:
        worst = float(self.miner_sum[self.tetrahedron])
        repeats = float(self.repeats_to_failure[self.tetrahedron])
        return (f"fatigue: largest Miner sum {worst:.6g} per {'period' if self.spec['periodic'] else 'history'}, "
                f"{repeats:.6g} repeats to failure, tetrahedron {self.tetrahedron}")

    def summary(self, doc, mesh, time) -> dict:
        from .results_common import tagged_array as ta, value_object as vo
        regions, t = np.asarray(mesh.regions), self.tetrahedron
        finite = self.miner_sum[np.isfinite(self.miner_sum)]
        order = np.argsort(-self.cycle_damage, kind="stable")[:LISTED_CYCLES]
        c = self.cycles
        by_region = {r: (float(self.miner_sum[regions == j].max(initial=0.0)),
                         float(self.repeats_to_failure[regions == j].min(initial=np.inf)))
                     for j, r in enumerate(mesh.region_names)}
        return {**{key: self.spec[key] for key in ("periodic", "equivalent_stress_measure", "mean_stress_correction")},
                "maximum_miner_sum": vo(float(self.miner_sum[t]), "miner_sum"),
                "minimum_repeats_to_failure": vo(float(self.repeats_to_failure[t]), "repeats_to_failure"),
                "tetrahedron": t, "region": mesh.region_names[int(regions[t])],
                "centroid": ta(np.asarray(mesh.nodes)[np.asarray(mesh.tets)[t]].mean(axis=0).tolist(), "position"),
                "by_region": {r: {"maximum_miner_sum": vo(d, "miner_sum"),
                                  "minimum_repeats_to_failure": vo(n, "repeats_to_failure")}
                              for r, (d, n) in by_region.items()},
                "unbounded_tetrahedra": self.unbounded,
                "largest_bounded_miner_sum": vo(float(finite.max()) if finite.size else np.nan, "miner_sum"),
                "counted_cycles": int(len(c.count)),
                "largest_cycles": [{"stress_range": vo(c.range[i], "stress"), "mean_stress": vo(c.mean[i], "stress"),
                                    "count": float(c.count[i]), "damage": vo(self.cycle_damage[i], "miner_sum"),
                                    "times": ta([time[c.start_index[i]], time[c.end_index[i]]], "time")}
                                   for i in order]}


def region_damage(doc, mesh, table, number, history):
    """``galerkin.fatigue.FatigueDamage`` of the scalar histories (S, P) of tetrahedra in region ``number``."""
    from galerkin.fatigue import basquin_damage
    spec, record = requested(doc), doc.si["materials"][table[mesh.region_names[number]]]
    return basquin_damage(
        stress=history, periodic=spec["periodic"],
        mean_stress_correction=None if spec["mean_stress_correction"] == "none" else spec["mean_stress_correction"],
        ultimate_tensile_strength=float(record[STRENGTH_KEY]) if STRENGTH_KEY in record else None,
        **{key: float(record[key]) for key in CURVE_KEYS})


def damage_by_region(doc, mesh, table, stress):
    """``(tetrahedra, galerkin.fatigue.FatigueDamage)`` of each region of the stress history ``stress`` (S, T, 3, 3)."""
    from galerkin.fatigue import equivalent_stress
    regions = np.asarray(mesh.regions)
    history = equivalent_stress(stress=np.asarray(stress, dtype=float), measure=requested(doc)["equivalent_stress_measure"])
    for j in range(len(mesh.region_names)):
        columns = np.flatnonzero(regions == j)
        if columns.size:
            yield columns, region_damage(doc, mesh, table, j, history[:, columns])


def _warn_missed_range(doc, mesh, table, stress, largest_sum) -> None:
    """``W-FATIGUE-SIGN`` when ``galerkin.fatigue.reference_stress`` finds more damage than the measure asked for.
    ``largest_sum`` is {region index: the largest Miner sum counted}."""
    from galerkin.fatigue import equivalent_stress, reference_stress
    from physmat.units import Diagnostic

    from .diagnostics import acknowledge
    measure, stress = requested(doc)["equivalent_stress_measure"], np.asarray(stress, dtype=float)
    followed = reference_stress(stress=stress, measure=measure)
    wider = np.ptp(followed, axis=0) > (1 + SIGN_CHANGE) * np.ptp(equivalent_stress(stress=stress, measure=measure), axis=0)
    regions, worst = np.asarray(mesh.regions), None         # (stress ratio, region, Miner sum as counted, as followed)
    for j, counted in largest_sum.items():
        columns = np.flatnonzero(wider & (regions == j))
        if not columns.size:
            continue
        region = mesh.region_names[j]
        largest = float(region_damage(doc, mesh, table, j, followed[:, columns]).miner_sum.max())
        exponent = float(doc.si["materials"][table[region]]["fatigue_strength_exponent"])
        with np.errstate(over="ignore"):
            ratio = np.inf if counted == 0 < largest else (
                float(np.float64(largest / counted) ** -exponent) if largest > counted else 1.0)
        if worst is None or ratio > worst[0]:
            worst = (ratio, region, counted, largest)
    if worst is None or not worst[0] > 1 + SIGN_CHANGE:
        return
    _ratio, region, counted, largest = worst
    principal = measure == "maximum_principal"
    found = Diagnostic(SIGN, f"{WHERE}.equivalent_stress_measure", (
        f"{measure} misses a part of the stress range "
        f"({'it reads compression as 0' if principal else 'it reads both senses of a shear as positive, and a constant stress hides a part'}): in region {region} the "
        f"largest Miner sum is {counted:.3g}, and {largest:.3g} counted along the largest change of the stress; the "
        "life can be far too long. "
        + ('Compare "signed_von_mises"' if principal else
           "Neither measure follows this history; count it with galerkin.fatigue.reference_stress")))
    name = next(iter(doc.si["physics"]))
    reason = ((doc.data.get("physics") or {}).get(name, {}).get("accept") or {}).get(SIGN)
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


def fatigue_life(doc, mesh, table, stress) -> FatigueLife | None:
    """``FatigueLife`` of the stress history ``stress`` (S, T, 3, 3), or None when the document does not ask.
    ``table`` is {region: material name}. An infinite Miner sum is reported (``W-FATIGUE-UNBOUNDED``)."""
    spec = requested(doc)
    if spec is None:
        return None
    from physmat.units import Diagnostic
    materials, regions = doc.si["materials"], np.asarray(mesh.regions)
    correction = None if spec["mean_stress_correction"] == "none" else spec["mean_stress_correction"]
    total, repeats, per_region = np.zeros(len(regions)), np.full(len(regions), np.inf), {}
    static = 0                                      # the infinite sums that come from the mean stress
    for columns, damage in damage_by_region(doc, mesh, table, stress):
        j = int(regions[columns[0]])
        record = materials[table[mesh.region_names[j]]]
        total[columns], repeats[columns] = damage.miner_sum, damage.repeats_to_failure
        k = int(np.argmax(damage.miner_sum))
        if correction in STRENGTH_CORRECTIONS:
            strength = float(record[STRENGTH_KEY])
            static += sum(bool(np.any(damage.cycles[i].mean >= strength))
                          for i in np.flatnonzero(np.isinf(damage.miner_sum)))
        per_region[j] = (int(columns[k]), damage.cycles[k], damage.cycle_damage[k])
    worst = int(np.argmax(total))
    _t, cycles, cycle_damage = per_region[int(regions[worst])]
    life = FatigueLife(dict(spec), total, repeats, worst, cycles, np.asarray(cycle_damage))
    _warn_missed_range(doc, mesh, table, stress, {j: float(total[column]) for j, (column, _c, _d) in per_region.items()})
    if static:
        doc.diagnostics.append(Diagnostic(UNBOUNDED, WHERE, (
            f"the mean stress of a cycle reaches the ultimate tensile strength in {static} of {len(regions)} "
            "tetrahedra: their Miner sum is infinite (null in the summary), a static failure rather than fatigue")))
    if life.unbounded > static:
        doc.diagnostics.append(Diagnostic(UNBOUNDED, WHERE, (
            f"the Miner sum exceeds the largest floating-point number in {life.unbounded - static} of {len(regions)} "
            "tetrahedra and is infinite there (null in the summary): the stress is far above the S-N curve; check "
            "fatigue_strength_coefficient, fatigue_strength_exponent and the loads")))
    return life
