# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Partial recompute (cad_stage7d2.md): what a run takes from earlier runs and what it keeps for later ones.

The server keeps, besides its meshes (cad_mesh), the results of the solve units that feed another one way
(section 2): the electric unit of a ``joule`` study without a table of sigma, the electric and heat units
of a ``thermo_structural`` study whose heat is not in a coupled loop, a coupled ``joule`` loop that feeds a
``thermo_structural`` study's structure one way (as one unit), and the field transfers between their meshes
(version 15 section 9). Each is kept under its key (section 3), the SHA-256 of a canonical JSON form of
what the unit reads, in the server's process, at most ``BUDGET_BYTES`` of arrays, the entry used least
recently dropped first (section 6). The last unit of a run, a coupled loop that holds the structure or is the run's last unit, and a
factorization are not kept.

The parent (``plan``) computes the keys, hands the child the kept entries, takes back what the child computed
and writes ``measured.reuse`` (section 5); the child (``Kept``) takes an entry only when its stored key and its
arrays' shapes are those its key implies, and otherwise computes, so that reuse never fails a run. A reused
unit gives the arrays and values a full run would compute from the same inputs: the record is the same, byte
for byte, apart from ``run`` and ``measured`` (section 4).
"""
import base64
import hashlib
import json
import threading
import time
from collections import OrderedDict

import numpy as np

#: section 6 (the user's answer to Q5): kept solve results and transfers, by the bytes of their arrays
BUDGET_BYTES = 1 << 30
#: the units of a run, in the order of their dependence (version 15 section 8)
ORDER = ("electric", "heat", "structure")


def digest(obj):
    """The SHA-256 of ``obj``'s canonical JSON form (sorted keys, no spaces), as the mesh key is made."""
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def versions():
    """The versions that can change a solve's result (section 3.3)."""
    import importlib.metadata
    import scipy
    return dict(simcase=importlib.metadata.version("simcase"), galerkin=importlib.metadata.version("galerkin"),
                numpy=np.__version__, scipy=scipy.__version__)


def pack(values):
    return base64.b64encode(np.ascontiguousarray(values, dtype="<f8").tobytes()).decode("ascii")


def unpack(text):
    return np.frombuffer(base64.b64decode(text), dtype="<f8").copy()


def _array_bytes(entry):
    """The bytes of an entry's arrays (their base64 text decoded)."""
    return sum(len(v) * 3 // 4 - (2 if v.endswith("==") else 1 if v.endswith("=") else 0)
               for v in entry.get("arrays", {}).values())


class Store:
    """The kept entries of the server's process: ``{key: entry}``, the least recently used dropped first beyond
    ``budget`` bytes of arrays. A run reads entries and adds new ones; it never changes one."""

    def __init__(self, budget=BUDGET_BYTES):
        self.budget, self.entries, self.size = budget, OrderedDict(), 0
        self.lock = threading.Lock()

    def get(self, key):
        with self.lock:
            entry = self.entries.get(key)
            if entry is not None:
                self.entries.move_to_end(key)
            return entry

    def put(self, key, entry):
        size = _array_bytes(entry)
        with self.lock:
            if key in self.entries:
                self.size -= _array_bytes(self.entries.pop(key))
            if size > self.budget:
                return
            self.entries[key] = entry
            self.size += size
            while self.size > self.budget:
                _, dropped = self.entries.popitem(last=False)
                self.size -= _array_bytes(dropped)

    def clear(self):
        with self.lock:
            self.entries.clear()
            self.size = 0


STORE = Store()


# ---- the parent: keys, the child's share, measured.reuse ---------------------------------------------------

def _units(inputs):
    """``(units, loop)``: the run's solve units in order and the parts in a coupled loop (one unit, never kept).
    A unit is ``(name, kept)``, ``kept`` True for a unit that feeds another one way."""
    from . import cad_structure, cad_study
    kind = inputs["kind"]
    if kind == "thermo_structural":
        heat_study = inputs["heat_study"]
        heat_inputs = dict(inputs, study=heat_study, kind=heat_study["kind"])
        if cad_structure.thermoelastic(inputs["study"], heat_study if heat_study["kind"] != "steady_heat" else None):
            return [("coupled", False)], ("electric", "heat", "structure") if "electric" in inputs else \
                ("heat", "structure")
        if cad_study.coupled_joule(heat_inputs):
            # a coupled joule loop feeding the structure one way: one unit, kept (the coordinator's scope of
            # 2026-12-17); the structure reads its last temperature only
            return [("coupled", True), ("structure", False)], ("electric", "heat")
        upstream = [("electric", True)] if "electric" in inputs else []
        return upstream + [("heat", True), ("structure", False)], ()
    if kind == "structural":
        return [("structure", False)], ()
    if kind == "joule":
        if cad_study.coupled_joule(inputs):
            return [("coupled", False)], ("electric", "heat")
        return [("electric", True), ("heat", False)], ()
    if kind == "electric":
        return [("electric", False)], ()
    return [("heat", False)], ()


def _unit_inputs(name, inputs):
    """What the solve unit ``name`` reads of the child's inputs (section 3.3): its part's fields with the
    interface states that split its mesh's nodes."""
    heat = inputs["heat"]
    split = dict(contacts=heat["contacts"], bonded=heat["bonded"])
    if name == "electric":
        return dict(split, electric=inputs["electric"])
    if name in ("heat", "coupled"):
        study = inputs.get("heat_study", inputs["study"])
        rest = {k: v for k, v in inputs.items() if k not in ("structure", "study", "kind", "meshes", "electric",
                                                            "heat_study")}
        out = dict(rest, study=study, kind=study["kind"])
        if name == "coupled" and "electric" in inputs:
            out["electric"] = inputs["electric"]
        return out
    return {k: v for k, v in inputs.items() if k != "meshes"}


def _transfers(units, part_key, loop=()):
    """The transfers between the kept units' meshes, ``[(name, source, target, field, method)]`` in the record's
    order (version 15 section 9.1); ``source`` is the unit that gives the field (a loop's transfers between
    its own meshes are part of the loop)."""
    names = [n for n, _ in units]
    out = []
    heat = "coupled" if "heat" in loop and "structure" not in loop else "heat"
    if heat in names and "structure" in names and part_key["heat"] != part_key["structure"]:
        out.append(("heat>structure", heat, "structure", "temperature", "interpolation"))
    if "electric" in names and "heat" in names and part_key["electric"] != part_key["heat"]:
        out.append(("electric>heat", "electric", "heat", "joule_w_m3", "conservative"))
    return out


class Plan:
    """A run's reuse, made by the parent before the child starts: the keys, the entries the child may take,
    and, once the child answered, the kept entries and ``measured.reuse``."""

    def __init__(self, inputs, mesh_keys, part_key, meshes_reused, enabled=True, store=None, units=None):
        self.enabled, self.store = enabled, STORE if store is None else store
        self.mesh_keys, self.meshes_reused, self.part_key = mesh_keys, meshes_reused, part_key
        self.units, self.loop = _units(inputs) if units is None else (units, ())
        depth = {p: m.get("depth_mm") for m in inputs.get("meshes", []) for p in m["parts"]}
        self.transfers = _transfers(self.units, part_key, self.loop)
        v = versions()
        self.keys, self.kept_names = {}, []
        for i, (name, kept) in enumerate(self.units):
            upstream = {u: self.keys[u] for u, _ in self.units[:i]}
            if name == "coupled":
                # a kept loop's key holds what the loop reads (its parts' inputs and meshes); a loop that is
                # the run's last unit is keyed over all the inputs
                read = _unit_inputs("coupled", inputs) if kept else {k: x for k, x in inputs.items() if k != "meshes"}
                self.keys[name] = digest(dict(unit=name, meshes={p: part_key[p] for p in self.loop}, inputs=read,
                                              upstream=upstream, versions=v))
            else:
                read = inputs if units is not None else _unit_inputs(name, inputs)
                self.keys[name] = digest(dict(unit=name, mesh=part_key[name], inputs=read, upstream=upstream,
                                              versions=v))
            if kept:
                self.kept_names.append(name)
        for name, source, target, field, method in self.transfers:
            part = "heat" if source == "coupled" else source          # a loop gives its heat part's field
            # the two meshes' depth bounds (version 15 section 9.4) come from their PLCs, which their keys
            # hold; they are named too, so that a bound set apart from the PLC cannot take a kept transfer
            self.keys[name] = digest(dict(transfer=[source, target], source=self.keys[source],
                                          meshes=[part_key[part], part_key[target]], field=field, method=method,
                                          depth_mm=[depth.get(part), depth.get(target)], simcase=v["simcase"]))
            self.kept_names.append(name)

    def child(self):
        """The child's share: the key of every kept unit and transfer, and the entries kept under them (none
        when the run reuses nothing)."""
        entries = {}
        if self.enabled:
            for name in self.kept_names:
                entry = self.store.get(self.keys[name])
                if entry is not None:
                    entries[name] = entry
        return dict(keys={n: self.keys[n] for n in self.kept_names}, entries=entries)

    def finish(self, answer, factors=None):
        """Keep what the child computed and return ``measured.reuse`` (section 5). Pops the child's ``reuse``.
        ``factors`` is the child's ``measured.factors``: each part that factored a system in this run adds a
        ``factorization`` stage, never kept across runs (Q3)."""
        child = answer.pop("reuse", None) or dict(status={}, kept={})
        for name, entry in child.get("kept", {}).items():
            if name in self.kept_names and entry.get("key") == self.keys[name]:
                self.store.put(self.keys[name], entry)
        status = child.get("status", {})
        reused, recomputed = [], []
        for i, key in enumerate(self.mesh_keys):
            if not self.enabled:
                recomputed.append(dict(stage="mesh", of=str(i), reason="disabled"))
            elif self.meshes_reused[i] is not None:
                reused.append(dict(stage="mesh", of=str(i), key=key, saved_s=self.meshes_reused[i]))
            else:
                recomputed.append(dict(stage="mesh", of=str(i), reason="no_entry"))
        # a stage depends on the stages before it in section 2's order: its mesh, the units it receives from
        # and the transfers into it; a recomputed mesh makes the units on it ``upstream``
        fresh = {f"mesh:{i}" for i, r in enumerate(self.meshes_reused) if r is None or not self.enabled}
        on = lambda part: [f"mesh:{self.mesh_keys.index(self.part_key[p])}"
                           for p in (self.loop if part == "coupled" else (part,))]
        stages = [(n, "solve") for n, _ in self.units]
        for t in self.transfers:
            stages.insert([n for n, _ in stages].index(t[2]), (t[0], "transfer"))
        for name, stage in stages:
            of = name if stage == "solve" else str([t[0] for t in self.transfers].index(name))
            got = status.get(name)
            if not self.enabled:
                recomputed.append(dict(stage=stage, of=of, reason="disabled"))
            elif name not in self.kept_names:
                recomputed.append(dict(stage=stage, of=of, reason="not_kept"))
            elif got is not None and got.get("reused"):
                reused.append(dict(stage=stage, of=of, key=self.keys[name], saved_s=got["saved_s"]))
            else:
                if stage == "solve":
                    before = [n for n, _ in self.units[:[n for n, _ in self.units].index(name)]]
                    depends = [*on(name), *before, *(t[0] for t in self.transfers if t[2] == name)]
                else:
                    t = next(t for t in self.transfers if t[0] == name)
                    depends = [t[1], *on("heat" if t[1] == "coupled" else t[1]), *on(t[2])]
                reason = "check_failed" if got is not None and got.get("check_failed") else \
                    "upstream" if fresh & set(depends) else "no_entry"
                recomputed.append(dict(stage=stage, of=of, reason=reason))
                fresh.add(name)
            if stage == "solve":
                for part in ([p for p in ORDER if p in self.loop] if name == "coupled" else [name]):
                    if (factors or {}).get(part, {}).get("count", 0) > 0:
                        recomputed.append(dict(stage="factorization", of=part,
                                               reason="not_kept" if self.enabled else "disabled"))
        units = {n: self.keys[n] for n, _ in self.units}
        keys = dict(meshes=list(self.mesh_keys), units=units, transfers=[self.keys[t[0]] for t in self.transfers])
        return dict(keys=keys, reused=reused, recomputed=recomputed)


def plan(inputs, meshed, enabled=True, store=None):
    """The ``Plan`` of a meshed run (``cad_study.mesh_run``'s answer)."""
    from . import cad_mesh
    built = [m["built"] for m in meshed["meshes"]] if meshed.get("meshes") else [meshed["built"]]
    parts = [m["parts"] for m in meshed["meshes"]] if meshed.get("meshes") else [list(ORDER)]
    mesh_keys = [b["key"] for b in built]
    part_key = {p: b["key"] for b, ps in zip(built, parts) for p in ps}
    reused = [(cad_mesh.seconds_of(b["key"]) or 0.0) if b.get("reused") else None for b in built]
    return Plan(inputs, mesh_keys, part_key, reused, enabled=enabled, store=store)


def steady(inputs, built, enabled=True, store=None):
    """The ``Plan`` of the version 6 steady heat route (cad_heat.run): one mesh and the heat, its last unit."""
    from . import cad_mesh
    reused = [(cad_mesh.seconds_of(built["key"]) or 0.0) if built.get("reused") else None]
    return Plan(inputs, [built["key"]], {"heat": built["key"]}, reused, enabled=enabled, store=store,
                units=[("heat", False)])


def clear():
    """Drop every kept result and transfer, and every kept mesh (cad_mesh)."""
    from . import cad_mesh
    STORE.clear()
    with cad_mesh._lock:
        cad_mesh._cache.clear()
        cad_mesh._seconds.clear()


# ---- the child: taking and keeping entries -----------------------------------------------------------------

class Kept:
    """The child's side: ``take(name, check)`` an entry whose stored key is the run's and whose arrays pass
    ``check`` (else None, the unit computed as in a full run); ``keep(name, arrays, data, seconds)`` what the run
    computed, returned to the parent with each unit's status."""

    def __init__(self, share=None):
        share = share or {}
        self.keys, self.entries = share.get("keys", {}), share.get("entries", {})
        self.status, self.kept = {}, {}

    def take(self, name, check=None):
        entry = self.entries.get(name)
        if name not in self.keys or entry is None:
            return None
        try:
            arrays = {k: unpack(v) for k, v in entry["arrays"].items()}
            ok = entry.get("key") == self.keys[name] and (check is None or check(arrays, entry["data"]))
        except (KeyError, TypeError, ValueError):
            ok = False
        if not ok:
            self.status[name] = dict(reused=False, check_failed=True)
            return None
        self.status[name] = dict(reused=True, saved_s=entry["seconds"])
        return dict(arrays=arrays, data=entry["data"])

    def keep(self, name, arrays, data, seconds):
        if name not in self.keys:
            return
        self.status.setdefault(name, dict(reused=False))
        self.kept[name] = dict(key=self.keys[name], of=name, seconds=round(float(seconds), 3),
                               arrays={k: pack(v) for k, v in arrays.items()}, data=data)

    def answer(self):
        return dict(status=self.status, kept=self.kept)


class Timer:
    def __init__(self):
        self.start = time.perf_counter()

    def seconds(self):
        return time.perf_counter() - self.start
