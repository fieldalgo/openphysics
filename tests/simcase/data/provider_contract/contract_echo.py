# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A test-only third-party provider, written against the published provider contract (protocol 1).

Two kinds. ``contract.echo`` reads format 0.3 documents with ``count`` (a mode_count) and
``temperature`` (K); its run returns ``count``, twice the temperature in kelvin and the number
of progress events it sent (it takes ``simcase.run``'s ``on_event``). ``contract.sum`` is
declared to cover the rest of the manifest (a worker process, grid ports, a summed input).
"""
import json
from pathlib import Path

from simcase import DocumentError, registry


class EchoResult:
    def __init__(self, count, temperature, events):
        self.values = {"count": count, "doubled_temperature": 2.0 * temperature, "events": events}

    def save(self, out):
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        (out / "summary.json").write_text(json.dumps(self.values, sort_keys=True), encoding="utf-8")


def _physics(doc):
    (entry,) = doc.si["physics"].values()
    return entry


def _validate(doc):
    count = _physics(doc).get("count")
    if not isinstance(count, int) or count < 0:
        raise DocumentError("physics.p.count must be a non-negative count")


def _run(doc, verbose=True, on_event=None):
    entry = _physics(doc)
    count, temperature = entry["count"], entry["temperature"]
    for step in range(count):
        if on_event is not None:
            on_event({"event": "echo_step", "step": step + 1, "steps": count})
    return EchoResult(count, temperature, count if on_event is not None else 0)


def _summary(doc):
    entry = _physics(doc)
    return f"contract echo: count {entry['count']}, temperature {entry['temperature']!r} K"


SLOTS = (
    {"pattern": "physics.*{contract.echo}.type", "kind": "enum", "values": ["contract.echo"], "required": True},
    {"pattern": "physics.*{contract.echo}.count", "kind": "quantity", "quantity": "mode_count", "forms": ["BC"]},
    {"pattern": "physics.*{contract.echo}.temperature", "kind": "quantity", "quantity": "temperature",
     "forms": ["BC"]},
    {"pattern": "study", "kind": "override", "default": {"type": "single"},
     "default_reason": "structural default of contract.echo"},
)

ECHO = registry.PhysicsKind(name="contract.echo", types=frozenset({"contract.echo"}), precedence=70,
                            validate=_validate, run=_run, summary=_summary, result_types=(EchoResult,),
                            accepts_on_event=True, slots=SLOTS)
SUM = registry.PhysicsKind(name="contract.sum", types=frozenset({"contract.sum"}), precedence=71,
                           validate=_validate, run=_run, summary=_summary, result_types=(EchoResult,))


def _port(name, direction, quantity, unit, location, combine=None):
    port = {"name": name, "direction": direction, "quantity": quantity, "unit": unit, "location": location}
    if combine is not None:
        port["combine"] = combine
    return port


class Provider:
    name = "contract-echo"
    version = "1.2.3"
    protocol = 1

    def kinds(self):
        return (ECHO, SUM)

    def manifest(self):
        return {"kinds": {
            "contract.echo": {
                "types": ["contract.echo"], "field": "test", "engine": "contract-echo", "process": "in_process",
                "ports": [_port("count", "input", "mode_count", "1", "scalar", "single"),
                          _port("temperature", "output", "temperature", "K", "node"),
                          _port("heat_flux", "output", "heat_flux", "W/m^2", "element")],
                "ui": {"label": "Contract echo", "group": "Tests", "count_range": [0, 10]}},
            "contract.sum": {
                "types": ["contract.sum"], "field": "test", "engine": "contract-echo", "process": "worker",
                "ports": [_port("temperature_in", "input", "temperature", "K", "grid", "sum"),
                          _port("temperature", "output", "temperature", "K", "grid")]},
        }}


def provider():
    return Provider()
