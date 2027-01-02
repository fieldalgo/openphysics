# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The electric and the structural history of a transient study of a multiphysics document (``multiphysics_transient``): what
each entry saves in its folder. The heat is a ``thermal.transient3d`` result as it is."""
from __future__ import annotations

import time as clock

import numpy as np

from physmat.units import Diagnostic

from . import anisotropic3d, mechanics3d as m3, mechanics_transient3d as mt3, stress_maxima, thermal3d as t3
from .diagnostics import DocumentError, report_late
from .joule3d import (CURRENT_SIGN, ELECTRIC, ELECTRIC_HISTORY, TRANSIENT_FIELDS, Joule3DRunResult, _conductivity_value,
                      _electric_balance, _Rows)

__all__ = ["ElectricHistory3DRunResult", "StressHistory3DRunResult", "Structure", "electric_history", "stress_history"]

RESULT_FORMAT_ELECTRIC = "electric.steady3d-history-v1"
FIELD_LAYOUT_ELECTRIC = "electric3d-p1-node-tet-regions-history-v1"
RESULT_FORMAT_STRESS = "mechanics.thermoelastic3d-history-v1"
FIELD_LAYOUT_STRESS = "thermoelastic3d-p1-node-tet-regions-history-v1"
CODE = "W-PEAK-BETWEEN-TIMES"
#: a larger stress found at a time whose field is not kept is told above this share of the largest kept one
TOLD = 0.01
#: the most study times at which the structure is solved only to look for a larger stress, and the most of their neighbours
CHECKS, NEIGHBOURS = 3, 2


def _mesh_summary(result, doc, mesh, route, extra=lambda material: {}):
    from . import results_common
    table, volume = t3._region_materials(doc, mesh), mesh.volumes()
    result.update({
        "mesh_route": route, "region_names": list(mesh.region_names),
        "regions": {r: {"material": table[r], "tetrahedra": int(np.sum(mesh.regions == i)),
                        "volume": results_common.value_object(float(volume[mesh.regions == i].sum()), "volume"), **extra(table[r])}
                    for i, r in enumerate(mesh.region_names)},
        "materials": results_common.material_summary(doc.si["materials"]),
        "mesh": {"nodes": int(mesh.num_nodes), "tetrahedra": int(mesh.num_tets), "boundary_tags": sorted(mesh.tagged_faces)}})
    return table


# -- the current ---------------------------------------------------------------------------------

class ElectricHistory3DRunResult:
    """The steady conduction solve of every interval of a transient study: ``electric`` holds one ``SteadyElectric3DResult`` an
    interval (the same object where nothing changed), ``time`` the study times. Arrays and signs are those of ``joule.transient3d``."""

    result_format, field_layout = RESULT_FORMAT_ELECTRIC, FIELD_LAYOUT_ELECTRIC

    def __init__(self, doc, state, mesh_time, times, electric, terminals, electric_on, window, iterations, seconds):
        self.doc, self.mesh, self.route, self.built = doc, state.mesh, state.route, state.built
        self.time, self.electric, self.terminals = np.asarray(times, dtype=float), list(electric), terminals
        self.electric_on, self.window = np.asarray(electric_on, dtype=bool), window
        self.iteration_count = None if iterations is None else np.asarray(iterations, dtype=np.int64)
        self.timings, self.log = {"mesh": mesh_time, "solve": seconds}, []

    def _potentials(self) -> dict:
        (p,) = self.doc.si["physics"].values()
        return {k: float(v) for k, v in p["prescribed_electric_potential"].items()}

    def inward_current(self) -> dict:
        """``{key: (S - 1,) A}``, positive into the model, one value per interval."""
        return {k: np.array([float(e.inward_current[k]) for e in self.electric]) for k in self._potentials()}

    def joule_power(self):
        return np.array([float(e.joule_power) for e in self.electric])

    def inward_electric_power(self):
        return np.array([float(e.inward_electric_power) for e in self.electric])

    def _array_items(self):
        held = {n: v for key, v in self._potentials().items() for n in np.unique(self.terminals[key]).tolist()}
        held = dict(sorted(held.items()))
        yield "node_coordinates", np.asarray(self.mesh.nodes, dtype=float)
        yield "tetrahedra", np.asarray(self.mesh.tets, dtype=np.int64)
        yield "tetrahedron_regions", np.asarray(self.mesh.regions, dtype=np.int64)
        yield "time", self.time
        for key in ELECTRIC_HISTORY:
            yield key, _Rows((len(self.electric), *np.shape(getattr(self.electric[0], key))), (getattr(e, key) for e in self.electric))
        if self.iteration_count is not None:
            yield "iteration_count", self.iteration_count
        yield "electric_on", self.electric_on.astype(np.int64)
        yield "electric_prescribed_node_ids", np.array(list(held), dtype=np.int64)
        yield "prescribed_electric_potential", np.array(list(held.values()), dtype=float)

    def arrays(self) -> dict:
        return {k: np.stack([np.asarray(row, dtype=float) for row in a.rows]) if isinstance(a, _Rows) else a
                for k, a in self._array_items()}

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array
        doc = self.doc
        (name, p), = doc.si["physics"].items()
        fields = {k: {"quantity": TRANSIENT_FIELDS[k][0], "location": TRANSIENT_FIELDS[k][1], "shape": list(a.shape),
                      "time_axis": TRANSIENT_FIELDS[k][2], "components": TRANSIENT_FIELDS[k][3]} for k, a in self._array_items()}
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": ELECTRIC,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
                  **results_common.field_maps(fields)}
        _mesh_summary(result, doc, self.mesh, self.route, lambda material: {
            "electrical_conductivity": _conductivity_value(doc.si["materials"][material]["electrical_conductivity"])})
        result.update({"current_sign": CURRENT_SIGN, "study": {"type": "transient", "time": ta(self.time.tolist(), "time")},
                       "time": ta(self.time.tolist(), "time"),
                       "prescribed_electric_potential": {k: vo(v, "prescribed_electric_potential")
                                                         for k, v in self._potentials().items()}})
        if self.window is not None:
            result["electric_potential_window"] = ta(self.window, "time")
        current, power, given = self.inward_current(), self.joule_power(), self.inward_electric_power()
        on = np.flatnonzero(self.electric_on)
        balance = {"electric_on": [int(x) for x in self.electric_on],
                   "inward_current": {k: ta(v.tolist(), "inward_current") for k, v in current.items()}}
        if len(current) == 2:
            balances = [_electric_balance(self.electric[j], self._potentials()) for j in on]
            balance["interval_index"] = on.tolist()
            balance["potential_difference"] = ta([b["potential_difference"] for b in balances], "electric_potential")
            if all("resistance" in b for b in balances):
                balance["resistance"] = ta([b["resistance"] for b in balances], "resistance")
        balance["inward_electric_power"] = ta(given.tolist(), "inward_electric_power")
        balance["joule_power"] = ta(power.tolist(), "joule_power")
        balance["current_imbalance"] = ta(np.sum(list(current.values()), axis=0).tolist(), "current_imbalance")
        balance["electric_power_imbalance"] = ta((given - power).tolist(), "electric_power_imbalance")
        if self.iteration_count is not None:
            balance["iteration_count"] = [int(n) for n in self.iteration_count]
        result["balance"] = balance
        dt = np.diff(self.time)
        result["totals"] = {"joule_energy": vo(float(dt @ power), "stored_heat"),
                            "inward_electric_energy": vo(float(dt @ given), "stored_heat")}
        results_common.dumps_summary(result)
        return result

    save = Joule3DRunResult.save


def electric_history(current, times, electric, iterations, temperature):
    """The result of ``current`` (``multiphysics_transient._Current``) from the solution of every interval, with the notes that
    ``electric.steady3d`` gives on one: on the interval of the largest power. ``temperature`` (S, N): where its conductivity was
    evaluated, or None."""
    from . import conductivity_resolution, contact_without_area, current_resolution
    from ._preconditioner import default_lines, solver_lines
    from .joule3d import held_nodes
    from .thermal import log_lines_03
    doc, state = current.doc, current.state
    midpoints = 0.5 * (times[:-1] + times[1:])
    made = ElectricHistory3DRunResult(doc, state, state.mesh_time, times, electric, current.terminals,
                                      [current.on(m) for m in midpoints.tolist()], current.window, iterations, current.seconds)
    power = made.joule_power()
    k = int(np.argmax(power))
    strongest = electric[k]
    contacts = contact_without_area.flag(doc, state.mesh, strongest.electrical_conductivity, strongest.current_density, current.terminals)
    current_resolution.flag(doc, state.mesh, strongest, held_nodes(current.terminals), sides=contacts)
    if temperature is not None:
        conductivity_resolution.flag_electrical(doc, state.mesh, current.laws, strongest.electric_field,
                                                np.asarray(temperature[k + 1], dtype=float), t3._region_materials(doc, state.mesh))
    printed = [doc.summary(), f"current in {len(electric)} intervals: largest joule_power {power[k]:.6g} W, from {times[k]:g} to "
               f"{times[k + 1]:g} s, with inward_current "
               + ", ".join(f"{key} {v[k]:.6g} A" for key, v in made.inward_current().items())]
    asked = doc.sole_physics()[1].get("preconditioner")
    path = dict(strongest.solver_path)
    printed += default_lines(strongest.solver_path, "electric") if asked is None else solver_lines({"requested": asked, **path}, "electric")
    made.log = log_lines_03(doc, printed)
    made.summary()
    return made


# -- the structure -------------------------------------------------------------------------------

class StressHistory3DRunResult:
    """The quasi-static solves of a transient study: ``solids`` holds one ``Elasticity3DResult`` for each of ``time``, the times of
    ``study.structure_time``. ``displacement`` (S, N, 3), ``stress`` and ``strain`` (S, T, 3, 3), ``von_mises_stress`` (S, T),
    ``reaction_force`` (S, N, 3) and ``temperature`` (S, N) are stacked on request. ``search`` is what was found at other times."""

    result_format, field_layout = RESULT_FORMAT_STRESS, FIELD_LAYOUT_STRESS
    fields = {k: mt3.FIELDS[k] for k in (
        "node_coordinates", "tetrahedra", "tetrahedron_regions", "time", "temperature", "displacement", "strain", "stress",
        "von_mises_stress", "reaction_force", "prescribed_node_ids", "prescribed_components")}
    reaction_force_by_support = mt3.TransientThermoelastic3DRunResult.reaction_force_by_support

    def __init__(self, doc, state, study_times, at, temperatures, solids, supports, axes, search, seconds):
        self.doc, self.mesh, self.route, self.built = doc, state.mesh, state.route, state.built
        self.study_times, self.time = np.asarray(study_times, dtype=float), np.asarray(study_times, dtype=float)[at]
        self.temperatures, self.solids, self.supports, self.axes, self.search = temperatures, solids, supports, axes, search
        self.timings, self.log = {"mesh": state.mesh_time, "solve": seconds}, []
        self.von_mises_stress = np.stack([m3.von_mises(s.stress) for s in solids])

    @property
    def temperature(self):
        return np.stack(self.temperatures)

    def _stacked(self, name):
        return np.stack([np.asarray(getattr(s, name), dtype=float) for s in self.solids])

    displacement = property(lambda self: self._stacked("displacement"))
    strain = property(lambda self: self._stacked("strain"))
    stress = property(lambda self: self._stacked("stress"))
    reaction_force = property(lambda self: self._stacked("reaction_force"))

    @property
    def node_coordinates(self):
        return self.mesh.nodes

    @property
    def tetrahedra(self):
        return self.mesh.tets

    def _array_items(self):
        def rows(values):
            return _Rows((len(values), *np.shape(values[0])), iter(values))
        dofs = sorted(pair for pairs in self.supports.values() for pair in pairs)
        yield "node_coordinates", np.asarray(self.mesh.nodes, dtype=float)
        yield "tetrahedra", np.asarray(self.mesh.tets, dtype=np.int64)
        yield "tetrahedron_regions", np.asarray(self.mesh.regions, dtype=np.int64)
        yield "time", self.time
        yield "temperature", rows(self.temperatures)
        for key in ("displacement", "strain", "stress"):
            yield key, rows([getattr(s, key) for s in self.solids])
        yield "von_mises_stress", self.von_mises_stress
        yield "reaction_force", rows([s.reaction_force for s in self.solids])
        yield "prescribed_node_ids", np.array([n for n, _ in dofs], dtype=np.int64)
        yield "prescribed_components", np.array([c for _, c in dofs], dtype=np.int64)

    arrays = ElectricHistory3DRunResult.arrays

    def peak(self) -> tuple:
        """``(Pa, its index in time, its tetrahedron)`` of the largest von Mises stress at the times of the result."""
        k, t = np.unravel_index(int(np.argmax(self.von_mises_stress)), self.von_mises_stress.shape)
        return float(self.von_mises_stress[k, t]), int(k), int(t)

    def summary(self) -> dict:
        from . import results_common
        vo, ta = results_common.value_object, results_common.tagged_array

        def rows(values, quantity):
            return {"unit": ta([0.0], quantity)["unit"], "values": [ta(v, quantity)["values"] for v in values]}

        def place(t):
            return {"tetrahedron": int(t), "region": self.mesh.region_names[int(np.asarray(self.mesh.regions)[t])],
                    "centroid": ta(self.mesh.nodes[self.mesh.tets[t]].mean(axis=0).tolist(), "position")}
        doc, vm = self.doc, self.von_mises_stress
        (name, p), = doc.si["physics"].items()
        fields = {k: {"quantity": self.fields[k][0], "location": self.fields[k][1], "shape": list(a.shape),
                      "time_axis": self.fields[k][2], "components": self.fields[k][3]} for k, a in self._array_items()}
        result = {"name": doc.si["name"], "physics_name": name, "physics_type": m3.PHYSICS,
                  **results_common.envelope(doc, result_format=self.result_format, field_layout=self.field_layout,
                                            timing_=results_common.timing(self.timings["mesh"], self.timings["solve"])),
                  **results_common.field_maps(fields)}
        table = _mesh_summary(result, doc, self.mesh, self.route)
        result.update({"study": {"type": "transient", "time": ta(self.study_times.tolist(), "time"),
                                 "structure_time": ta(self.time.tolist(), "time")},
                       "time": ta(self.time.tolist(), "time"),
                       "stress_free_temperature": vo(p["stress_free_temperature"], "stress_free_temperature"),
                       "supports": dict(p["supports"]), **anisotropic3d.summary_entries(doc, table),
                       "prescribed_dofs": sum(len(pairs) for pairs in self.supports.values())})
        if "preconditioner" in p:
            result["solver"] = m3.solver_report(doc, self.solids[self.peak()[1]])
        result["minimum_temperature"] = ta([float(np.min(t)) for t in self.temperatures], "minimum_temperature")
        result["maximum_temperature"] = ta([float(np.max(t)) for t in self.temperatures], "maximum_temperature")
        result["maximum_displacement"] = ta([float(np.linalg.norm(s.displacement, axis=1).max()) for s in self.solids],
                                            "maximum_displacement")
        result["maximum_von_mises_stress"] = ta(vm.max(axis=1).tolist(), "maximum_von_mises_stress")
        regions = np.asarray(self.mesh.regions)
        result["maximum_von_mises_stress_by_region"] = {
            r: ta(vm[:, regions == j].max(axis=1, initial=0.0).tolist(), "maximum_von_mises_stress")
            for j, r in enumerate(self.mesh.region_names)}
        value, k, t = self.peak()
        result["peak_von_mises_stress"] = {"value": vo(value, "maximum_von_mises_stress"), "time": vo(float(self.time[k]), "time"),
                                           **place(t)}
        found = self.search
        result["peak_search"] = {
            "study_times_without_the_structure": len(self.study_times) - len(self.time),
            "finished": not found.open,
            "not_excluded": [{"time": vo(float(self.study_times[i]), "time"), "upper_estimate": vo(v, "maximum_von_mises_stress")}
                             for i, v in found.open.items()],
            "checked": [{"time": vo(float(self.study_times[i]), "time"), "maximum_von_mises_stress": vo(v, "maximum_von_mises_stress"),
                         **place(at)} for i, (v, at) in sorted(found.checked.items())],
            "between_study_times": None if found.apex is None else {
                "estimate": vo(found.apex[0], "maximum_von_mises_stress"), "time": vo(found.apex[1], "time"), **place(found.apex[2])}}
        result["reaction_force_by_support"] = {key: rows(v.tolist(), "reaction_force")
                                               for key, v in self.reaction_force_by_support().items()}
        result["reaction_force"] = rows([np.asarray(s.reaction_force).sum(axis=0).tolist() for s in self.solids], "reaction_force")
        free = np.ones((self.mesh.num_nodes, 3), dtype=bool)
        for pairs in self.supports.values():
            for n, c in pairs:
                free[n, c] = False
        result["maximum_residual_force"] = ta([float(np.abs(np.asarray(s.residual_force))[free].max(initial=0.0))
                                               for s in self.solids], "maximum_residual_force")
        result["rounding"] = m3.rounding_summary(self.solids)
        result["reaction_sign"] = m3.REACTION_SIGN
        results_common.dumps_summary(result)
        return result

    save = Joule3DRunResult.save


class _Search:
    """Where else the stress is larger than at the solved times.

    The thermal stress is linear in the temperature, and the von Mises stress a norm of it. So at a study time without the
    structure it is at most that on the straight line between the solved times beside it, plus the stress of the temperature's
    departure from that line; and at most the stress of the departure from the stress-free temperature. ``Departure`` stands for
    those two stresses. The times of the largest such bound are solved, one after another and at most ``CHECKS``, while one exceeds the
    largest stress found. Then the largest one's two neighbours (solved too if need be) give a parabola of every tetrahedron's
    stress, whose apex is the estimate between study times; a peak at a time where the heat is switched is a corner and takes
    none. ``open``: the times whose bound is still more than ``TOLD`` above the largest stress found, with that bound."""

    def __init__(self, times, at, temperatures, solved, solve, departure, switches):
        self.times, self.temperatures, self.solve = np.asarray(times, dtype=float), temperatures, solve
        self.departure = departure
        self.stresses = dict(zip(at, solved))
        self.kept, self.checked, self.apex = set(at), {}, None
        for _ in range(CHECKS):
            bounds = self._bounds()
            if not bounds or max(bounds.values()) <= self._largest()[0]:
                break
            self._add(max(bounds, key=bounds.get))
        self._between(switches)
        self.open = {k: v for k, v in sorted(self._bounds().items()) if v > (1 + TOLD) * self._largest()[0]}

    def _largest(self):
        k = max(self.stresses, key=lambda k: (float(self.stresses[k].max()), -k))
        return float(self.stresses[k].max()), k, int(np.argmax(self.stresses[k]))

    def _add(self, k):
        self.stresses[k] = self.solve(k)
        self.checked[k] = float(self.stresses[k].max()), int(np.argmax(self.stresses[k]))

    def _bounds(self) -> dict:
        known, T, t = sorted(self.stresses), self.temperatures, self.times
        largest = {k: float(self.stresses[k].max()) for k in known}
        out = {}
        for k in set(range(len(t))) - set(known):
            i = int(np.searchsorted(known, k))
            a, b = known[max(i - 1, 0)], known[min(i, len(known) - 1)]
            w = 0.0 if a == b else (t[k] - t[a]) / (t[b] - t[a])
            line, height = (1 - w) * T[a] + w * T[b], (1 - w) * largest[a] + w * largest[b]
            out[k] = min(height + self.departure(T[k], line), self.departure(T[k]))
        return out

    def _between(self, switches):
        for _ in range(NEIGHBOURS + 1):
            _value, k, _t = self._largest()
            if k in (0, len(self.times) - 1) or self.times[k] in switches:
                return
            missing = [n for n in (k - 1, k + 1) if n not in self.stresses]
            if not missing:
                break
            self._add(missing[0])
        else:
            return
        t0, t1, t2 = self.times[k - 1:k + 2]
        y0, y1, y2 = (self.stresses[n] for n in (k - 1, k, k + 1))
        rise, fall = (y1 - y0) / (t1 - t0), (y2 - y1) / (t2 - t1)
        bend = (fall - rise) / (t2 - t0)
        down = bend < 0
        apex = np.full(len(y1), t1)
        apex[down] = np.clip(0.5 * (t0 + t1) - 0.5 * rise[down] / bend[down], t0, t2)
        height = y0 + (apex - t0) * rise + (apex - t0) * (apex - t1) * bend
        t = int(np.argmax(height))
        self.apex = float(height[t]), float(apex[t]), t

    def tell(self, doc, name, kept):
        """``W-PEAK-BETWEEN-TIMES`` where a stress found at another time is above the largest of the result's times by more than
        ``TOLD``, or may be: the search ended with times whose bound is still that much above the largest stress found."""
        value, k, _t = self._largest()
        path = "study.structure_time"
        if value > (1 + TOLD) * kept:
            report_late(doc, Diagnostic(CODE, path, (
                f"{name}: the largest von Mises stress at the times of the structure is {kept:.4g} Pa, but at {self.times[k]:g} s, a "
                f"study time where its fields are not kept, it is {value:.4g} Pa, {100 * (value / kept - 1) if kept else 100:.3g} % "
                f"more. Add {self.times[k]:g} s to study.structure_time, or remove the key: the structure is then solved at every "
                "study time" + (f". A still larger one is not excluded at {len(self.open)} study time(s), listed under peak_search"
                                if self.open else ""))))
        elif self.open:
            j = max(self.open, key=self.open.get)
            report_late(doc, Diagnostic(CODE, path, (
                f"{name}: a larger stress may have been missed. The largest von Mises stress found is {value:.4g} Pa at {self.times[k]:g} s, "
                f"but the structure was not solved at {len(self.open)} study time{'s' if len(self.open) > 1 else ''} where the "
                f"temperature leaves room for a larger one, by an upper estimate up to {self.open[j]:.4g} Pa at {self.times[j]:g} s. Remove "
                f"study.structure_time to solve the structure at every study time, or add {self.times[j]:g} s to it")))
        if self.apex is not None and self.apex[0] > (1 + TOLD) * max(value, kept):
            report_late(doc, Diagnostic(CODE, "study.time", (
                f"{name}: the largest von Mises stress found at a study time is {value:.4g} Pa at {self.times[k]:g} s, but a parabola "
                f"through that time and its two neighbours reaches {self.apex[0]:.4g} Pa at {self.apex[1]:.4g} s, "
                f"{100 * (self.apex[0] / value - 1):.3g} % more: the peak lies between study times. Add study times around "
                f"{self.apex[1]:.4g} s")))


class _Departure:
    """``self(T, line)``: an estimate, Pa, of the largest von Mises stress that the difference of two node temperatures makes, for
    ``line`` None the difference from the stress-free temperature. A fully held solid one kelvin warmer has |C alpha|, for an isotropic
    one E alpha / (1 - 2 nu). The estimate is the smaller of that of the stiffest region times the largest difference anywhere, and
    the sum over the regions of each one's own times its own largest difference: a hot soft part so counts by its own stiffness."""

    def __init__(self, mesh, mech):
        regions, tets = np.asarray(mesh.regions), np.asarray(mesh.tets)
        self.free = float(mech["stress_free_temperature"])
        self.parts = [(self._per_kelvin(mech, name), np.unique(tets[regions == i]))
                      for i, name in enumerate(mesh.region_names) if np.any(regions == i)]

    @staticmethod
    def _per_kelvin(mech, region) -> float:
        alpha = mech["linear_expansion_coefficient"][region]
        if "elasticity_tensor" not in mech:
            return abs(mech["youngs_modulus"][region] * alpha / (1 - 2 * mech["poisson_ratio"][region]))
        strain = np.asarray(alpha, dtype=float)
        strain = strain if strain.ndim else np.array([float(alpha)] * 3 + [0.0] * 3)
        return float(np.abs(np.asarray(mech["elasticity_tensor"][region], dtype=float) @ strain).max())

    def __call__(self, temperature, line=None):
        apart = np.abs(temperature - (self.free if line is None else line))
        own = [(stiff, float(apart[nodes].max())) for stiff, nodes in self.parts]
        return min(max(stiff for stiff, _ in own) * max(kelvin for _, kelvin in own), sum(stiff * kelvin for stiff, kelvin in own))


class Structure:
    """The structural entry ``name`` of ``doc`` before its solves: its mesh, supports and material, with the refusals that need no
    temperature. ``count``: how many times are stored."""

    def __init__(self, doc, name, count):
        self.state, self.name = m3._coupling_prepare(doc, name), name
        self.doc, self.mesh = self.state.document(), self.state.mesh
        self.how = m3.preconditioned(self.doc)
        self.doc.diagnostics.extend(t3.mesh_diagnostics(self.doc, self.mesh, self.state.route, self.state.built))
        m3.check_size(self.mesh, comp=self.doc.component)
        mt3.check_output_size(self.doc, self.mesh, count=count)
        self.fixed, self.supports, self.axes = m3.support_inputs(self.doc, self.mesh, self.state.built)
        m3.check_rigid_motions(self.doc, self.mesh, self.fixed, self.state.route)
        self.mech = m3.mechanics_inputs(self.doc, self.mesh, self.fixed)


def stress_history(structure, times, at, temperature_at, temperatures, switches):
    """Solve the ``Structure`` at the study times ``at`` (indices of ``times``) and look for a larger stress elsewhere.
    ``temperature_at(k)``: the temperature of study time ``k`` as the coupling carries it; ``switches``: the times at which the heat
    is switched."""
    from .mesh3d_locking import reported
    return reported(_stress_history)(structure, times, at, temperature_at, temperatures, switches)


def _stress_history(structure, times, at, temperature_at, temperatures, switches):
    from . import _small_strain, _stiff_cells, _thermal_buckling
    from .thermal import log_lines_03
    doc, mesh, name, mech = structure.doc, structure.mesh, structure.name, structure.mech
    started = clock.perf_counter()
    coldest = float(temperatures.min())
    if coldest < 0:
        raise DocumentError(f"physics.{name}: the coupled temperature falls to {coldest:.6g} K, below 0 K; check the physics that "
                            "gives it", path=f"physics.{name}", code="E-DOMAIN")
    _operator, solve = mt3.quasi_static(name, mesh, mech, structure.fixed, **structure.how)
    carried = [temperature_at(k) for k in at]
    solids = [solve(T) for T in carried]
    search = _Search(times, at, temperatures, [m3.von_mises(s.stress) for s in solids],
                     lambda k: m3.von_mises(solve(temperature_at(k)).stress), _Departure(mesh, mech), switches)
    made = StressHistory3DRunResult(doc, structure.state, times, at, carried, solids, structure.supports, structure.axes, search, clock.perf_counter() - started)
    value, k, t = made.peak()
    _stiff_cells.note(doc, mesh, solids[k], mech, "mesh.element_size", None, scale=_stiff_cells.thermal_stress(mech, carried[k]))
    widest = max(solids, key=lambda s: float(np.abs(s.displacement).max()))
    _small_strain.note_cells(doc, mesh.nodes, mesh.tets, widest.displacement)
    stress_maxima.note(doc, mesh, mech, made.von_mises_stress[k])
    search.tell(doc, name, value)
    _thermal_buckling.note_history(doc, mesh, f"physics.{name}", times, temperatures, {i: s.stress for i, s in zip(at, solids)}, mech,
                                   lambda i: solve(temperature_at(i)).stress)
    checked = ("" if not search.checked else f"; also solved at {', '.join(f'{times[i]:g}' for i in sorted(search.checked))} s to look "
               f"for a larger one: {max(v for v, _ in search.checked.values()):.6g} Pa at most")
    between = "" if search.apex is None else f"; between study times at most about {search.apex[0]:.6g} Pa, at {search.apex[1]:.6g} s"
    between += (f"; the search did not finish: a larger one is not excluded at {len(search.open)} study time(s)" if search.open else "")
    printed = [doc.summary(),
               f"structure at {len(at)} of {len(times)} study times; temperature {coldest:.6g} K to {float(temperatures.max()):.6g} K",
               f"largest von Mises stress {value:.6g} Pa at t = {made.time[k]:.6g} s, tetrahedron {t}{checked}{between}",
               *m3.rounding_lines(m3.rounding_summary(solids)), *m3.solver_lines(m3.solver_report(doc, solids[k]))]
    made.log = log_lines_03(doc, printed)
    made.timings["solve"] = clock.perf_counter() - started
    made.summary()
    return made
