# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.run`` of an acoustics document, solved once per document in a test process and shared by the 2D
acoustics page's tests and the split-route export tests (each reads the result; none changes it)."""
from __future__ import annotations

import copy
import json

from simcase import Document, run

_RUNS: dict = {}


def run_once(doc: dict):
    key = json.dumps(doc, sort_keys=True)
    if key not in _RUNS:
        _RUNS[key] = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    return _RUNS[key]
