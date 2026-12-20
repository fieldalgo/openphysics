# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A test-only provider that declares a protocol version this simcase does not read."""
from simcase import registry

FUTURE = registry.PhysicsKind(name="contract.future", types=frozenset({"contract.future"}), precedence=72,
                              validate=lambda doc: None, run=lambda doc, verbose=True: None,
                              summary=lambda doc: "", result_types=())


class Provider:
    name, version, protocol = "contract-future", "2.0", 2

    def kinds(self):
        return (FUTURE,)

    def manifest(self):
        return {"kinds": {"contract.future": {"types": ["contract.future"], "field": "test", "engine": "none",
                                              "process": "in_process", "ports": []}}}


def provider():
    return Provider()
