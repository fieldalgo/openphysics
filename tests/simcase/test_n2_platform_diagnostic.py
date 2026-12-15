"""Diagnostic only (not for landing): write the N2 display arrays of this platform to an artifact.

The N2 test compares fingerprints; this file records, for every N2 document without a raised circle,
which fingerprint parts differ (JUnit property) and saves the drawn arrays to
``.validation/n2-arrays-<platform>.npz`` so they can be compared element by element with Linux's.
It asserts nothing about the arrays.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import test_geometry_display3d_fixes as F  # noqa: E402


def test_n2_diagnostic_arrays(record_property, request):
    prints = F.D_curved.read_fingerprints(F.D_curved.FINGERPRINTS)["n2"]
    arrays, parts = {}, {}
    for key, d in F.n2_documents(F.FULL).items():
        D = F.shapes_of(d)
        if F._raised(D):
            continue
        parts[key] = {p: [list(map(str, m)) for m in bad]
                      for p, bad in F.D_curved.fingerprints_differ(D, prints[key], measures=False).items()}
        for i, f in enumerate(D.faces):
            arrays[f"{key}/{i}/names"] = np.array(list(f.names))
            for a in ("vertices", "triangles", "edges"):
                arrays[f"{key}/{i}/{a}"] = np.asarray(getattr(f, a))
    out = Path(request.config.rootpath) / ".validation"
    out.mkdir(exist_ok=True)
    np.savez_compressed(out / f"n2-arrays-{sys.platform}.npz", **arrays)
    (out / f"n2-parts-{sys.platform}.json").write_text(json.dumps(parts, indent=1), encoding="utf-8")
    record_property("n2_documents", len(parts))
    record_property("n2_fingerprint_parts_differing", json.dumps({k: sorted(v) for k, v in parts.items() if v}))
    assert parts
