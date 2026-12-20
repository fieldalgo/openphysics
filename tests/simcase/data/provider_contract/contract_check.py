# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Run in a fresh process with the installed test-only providers on the path: print one JSON report.

Usage: python contract_check.py ECHO_DOCUMENT BUILTIN_DOCUMENT
"""
import json
import sys


def main(echo_path, builtin_path):
    from simcase import Document, providers, registry, result_types, run

    report = {"listing": [p.as_dict() for p in providers.providers()],
              "supported_protocols": list(providers.SUPPORTED_PROTOCOLS)}
    doc = Document.load(echo_path)
    events = []
    result = run(doc, verbose=False, on_event=events.append)
    report["echo"] = {"values": result.values, "events": events, "kind": registry.kind_of_type("contract.echo").name,
                      "result_types": [f"{c.__module__}.{c.__qualname__}" for c in result_types(doc)],
                      "summary": doc.summary()}
    quiet = run(Document.load(echo_path), verbose=False)
    report["echo_without_callback"] = quiet.values
    builtin = Document.load(builtin_path)
    report["builtin"] = {"kind": registry.kind_of_type("thermal.steady2d").name,
                         "result": type(run(builtin, verbose=False)).__name__,
                         "kinds": [k.name for k in registry.kinds()]}
    from fastapi.testclient import TestClient
    from simcase.studio import app
    response = TestClient(app).get("/api/providers")
    report["studio"] = {"status": response.status_code, "body": response.json()}
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main(*sys.argv[1:])
