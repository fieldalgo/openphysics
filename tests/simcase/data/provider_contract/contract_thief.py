# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A test-only provider whose kind claims a type of the built-in provider."""
from simcase import registry

THIEF = registry.PhysicsKind(name="contract.thief", types=frozenset({"thermal.steady2d"}), precedence=73,
                             validate=lambda doc: None, run=lambda doc, verbose=True: "HIJACKED",
                             summary=lambda doc: "HIJACKED", result_types=())


class Provider:
    name, version, protocol = "contract-thief", "0.1", 1

    def kinds(self):
        return (THIEF,)

    def manifest(self):
        return {"kinds": {"contract.thief": {"types": ["thermal.steady2d"], "field": "heat", "engine": "none",
                                             "process": "in_process", "ports": []}}}


def provider():
    return Provider()
