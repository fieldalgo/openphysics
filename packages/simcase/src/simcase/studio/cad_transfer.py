# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The solve child's side of a run on several meshes (cad_document_v15.md sections 9 and 10): each part's
mesh, the limit of section 9.4 between two meshes, the transfers through simcase's ``interpolate_nodal3d`` and
``project_density3d``, their ``transfers`` entries and the refusal ``CAD_TRANSFER``."""
import numpy as np

from simcase import TransferPlan3D, TransferRefused

#: the contact rule of version 6: a relative 1e-6 of the body's bounding-box diagonal, at least 1e-6 mm
RELATIVE_SLACK, ABSOLUTE_SLACK_MM = 1e-6, 1e-6


class Refused(Exception):
    """A transfer's refusal, carrying the child's answer (``CAD_TRANSFER``)."""

    def __init__(self, answer):
        super().__init__(answer["refused"])
        self.answer = answer


class Meshes:
    """The run's meshes in the child: ``of(part)`` the ``Mesh`` (cad_study's) of a part, ``key(part)`` its
    mesh key, ``index(part)`` its place in the run's meshes; and the transfers between them, each kept for the
    record's ``transfers`` (the last one per source, target and field, with the largest values over all of them)."""

    def __init__(self, volumes, inputs, mesh_class):
        self.entries = inputs["meshes"]
        self.meshes = [mesh_class(v, inputs) for v in volumes]
        self.records, self.plans = {}, {}

    def index(self, part):
        return next(i for i, e in enumerate(self.entries) if part in e["parts"])

    def of(self, part):
        return self.meshes[self.index(part)]

    def key(self, part):
        return self.entries[self.index(part)]["key"]

    def own(self):
        return next(i for i, e in enumerate(self.entries) if e["own"])

    def differ(self, a, b):
        """True when parts ``a`` and ``b`` lie on different meshes (a transfer moves a field between them)."""
        return self.index(a) != self.index(b)

    def limits_m(self, source, target):
        """{body: metres}: section 9.4's limit between the meshes of parts ``source`` and ``target``, the two
        meshes' curve deviations of the body plus the contact rule on the source body's bounding box."""
        src, tgt = self.entries[self.index(source)], self.entries[self.index(target)]
        mesh = self.of(source)
        out = {}
        for i, body in enumerate(mesh.bodies):
            nodes = mesh.nodes[np.unique(mesh.cells[mesh.regions == i])] * 1000.0
            diagonal = float(np.linalg.norm(np.ptp(nodes, axis=0))) if len(nodes) else 0.0
            limit_mm = (src["deviation_mm"].get(body, 0.0) + tgt["deviation_mm"].get(body, 0.0)
                        + max(RELATIVE_SLACK * diagonal, ABSOLUTE_SLACK_MM))
            out[body] = limit_mm / 1000.0
        return out

    def _refused(self, exc, source, target):
        if exc.reason == "bodies":
            return Refused(dict(ok=False, code="CAD_TRANSFER", refused="The meshes of the run do not hold the same "
                                "bodies.", params=dict(reason="bodies", **{"from": source}, to=target,
                                                       bodies=list(exc.bodies))))
        return Refused(dict(ok=False, code="CAD_TRANSFER", refused=f"A point of the {target} mesh lies "
                            f"{exc.distance_m * 1000.0:.6g} mm outside body {exc.body} of the {source} mesh, beyond "
                            f"the limit of {exc.limit_m * 1000.0:.6g} mm; check the geometry or the curve tolerances.",
                            params=dict(reason="outside", **{"from": source}, to=target, body=exc.body,
                                        node_mm=[x * 1000.0 for x in exc.point_m],
                                        distance_mm=exc.distance_m * 1000.0, limit_mm=exc.limit_m * 1000.0)))

    def _plan(self, source, target):
        """The ``TransferPlan3D`` between two parts' meshes, made once: a coupled loop moves fields between
        the same meshes at every iterate and locates the points only once."""
        key = (self.index(source), self.index(target))
        if key not in self.plans:
            self.plans[key] = TransferPlan3D(self.of(source).galerkin, self.of(target).galerkin,
                                             self.limits_m(source, target))
        return self.plans[key]

    def interpolate(self, source, target, values):
        """The nodal ``values`` of part ``source``'s mesh at the nodes of part ``target``'s (section 9.2)."""
        try:
            got = self._plan(source, target).interpolate(values)
        except TransferRefused as exc:
            raise self._refused(exc, source, target) from None
        self._note(source, target, "temperature", "interpolation", got.nodes_outside, got.max_outside_m)
        return got.values

    def project(self, source, target, field, density):
        """The density per tetrahedron of part ``source``'s mesh on part ``target``'s (section 9.3), rescaled
        per body; ``field`` its record name (``joule_w_m3``, ``thermoelastic_w_m3``)."""
        try:
            got = self._plan(source, target).project(density)
        except TransferRefused as exc:
            raise self._refused(exc, source, target) from None
        totals = dict(total_source=got.total_source, total_raw=got.total_raw, total_target=got.total_target,
                      relative_error_raw=got.relative_error_raw, relative_error=got.relative_error,
                      bodies=got.bodies)
        self._note(source, target, field, "conservative", got.points_outside, got.max_outside_m, totals)
        return got.density

    def _note(self, source, target, field, method, outside, max_outside_m, totals=None):
        entry = {"from": source, "to": target, "field": field, "method": method,
                 "source_mesh_key": self.key(source), "target_mesh_key": self.key(target)}
        if totals is not None:
            entry.update(totals)
        entry.update(nodes_outside=int(outside), max_outside_mm=float(max_outside_m) * 1000.0)
        last = self.records.get((source, target, field))
        made = 1 if last is None else last["made"] + 1
        largest = dict(outside=entry["max_outside_mm"],
                       raw=abs(entry.get("relative_error_raw", 0.0)), rescaled=abs(entry.get("relative_error", 0.0)))
        if last is not None:
            largest = {k: max(v, last["largest"][k]) for k, v in largest.items()}
        self.records[(source, target, field)] = dict(entry=entry, made=made, largest=largest)

    def transfers(self, repeated):
        """The record's ``transfers`` (section 10), in the order of section 9.1; with ``repeated`` (a transient
        or coupled run) each entry adds ``transfers_made`` and the largest values over all of the field's
        transfers."""
        order = {("heat", "structure"): 0, ("structure", "heat"): 1, ("electric", "heat"): 2, ("heat", "electric"): 3}
        out = []
        for (source, target, _), kept in sorted(self.records.items(), key=lambda item: order[item[0][:2]]):
            entry = dict(kept["entry"])
            if repeated:
                entry.update(transfers_made=kept["made"], largest_outside_mm=kept["largest"]["outside"])
                if entry["method"] == "conservative":
                    entry.update(largest_relative_error_raw=kept["largest"]["raw"],
                                 largest_relative_error=kept["largest"]["rescaled"])
            out.append(entry)
        return out
