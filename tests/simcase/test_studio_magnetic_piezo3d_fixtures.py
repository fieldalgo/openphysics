# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The magnetic and piezoelectric run record fixtures are the run route's records (M2, F1), solved on stored meshes.

studio_session_fixtures/model3d-magnetostatics-run-record.json, model3d-eddy-current-run-record.json,
model3d-piezo-modes-run-record.json and model3d-piezo-harmonic-run-record.json are the /record of the documents
(a)-(d) of model3d-magnetic-piezo-documents.json, solved on the stored meshes beside them (``model3d-<name>-mesh.npz``: the
mesh job's own files, made once on Linux), which the test puts in the kept meshes through the job's reader so that
Run reuses them. ``write`` made them once; a fixture is never regenerated silently.

Pre-registered rules (those of test_studio_structure3d_fixtures.py): exact apart from solve results; a solve-derived
float64 within 1e-9 of its scale; a solve-derived float32 array within 1e-6 of its largest entry. The packed
per-entry arrays are compared field by field: a magnitude, a level or a temperature by the float32 rule; a phase
(degrees) modulo 360 within 1e-6 of 180 degrees where it has a value, and with no value (NaN) at the same entries
(a phase has none where its modulus is below 1e-6 of the field's largest; a level none where |p| = 0).
"""
import base64
import copy
import json
import re
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase.studio import app, model3d_api  # noqa: E402

import studio_nonlinear3d_fixtures as fx  # noqa: E402
import test_studio_nonlinear3d_fixtures as nf  # noqa: E402
import test_studio_structure3d_fixtures as rules  # noqa: E402

FIXTURES = Path(__file__).parent / "studio_session_fixtures"
DOCUMENTS = json.loads((FIXTURES / "model3d-magnetic-piezo-documents.json").read_text(encoding="utf-8"))
CASES = {"model3d-magnetostatics-run-record.json": ("magnetostatics", "h3d-00000000b001"),
         "model3d-eddy-current-run-record.json": ("eddy", "h3d-00000000b002"),
         "model3d-piezo-modes-run-record.json": ("piezo_modes", "h3d-00000000c001"),
         "model3d-piezo-harmonic-run-record.json": ("piezo_harmonic", "h3d-00000000c002")}
#: packed per-entry arrays: name -> the kind of each packed field, in order
PACKED = {"frequency_fields": ("float32", "float32", "phase")}
#: single solve-derived float32 arrays of these records (beside the rules' own)
SINGLE = ("values", "magnetic_flux_density_magnitude", "magnetic_flux_density_x", "magnetic_flux_density_y",
          "magnetic_flux_density_z", "magnetic_field_magnitude", "relative_permeability", "current_density_magnitude",
          "joule_power_density", "mode_shapes")
F32 = rules.F32


def make(name):
    return lambda: copy.deepcopy(DOCUMENTS[CASES[name][0]])


@pytest.fixture
def client():
    model3d_api.jobs.kept.clear()                # order-independent, as fixed in 2ac4ab3ed: clear before as well
    model3d_api.runs.runs.clear()
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def _f32(text):
    return np.frombuffer(base64.b64decode(text), dtype="<f4").astype(np.float64)


def _float32(x, y):
    top = float(np.abs(y).max(initial=0.0))
    d = float(np.abs(x - y).max(initial=0.0))
    return d / top if top else d


def _phase(x, y):
    if not np.array_equal(np.isnan(x), np.isnan(y)):
        return np.inf
    keep = ~np.isnan(y)
    d = (x[keep] - y[keep] + 180.0) % 360.0 - 180.0
    return float(np.abs(d).max(initial=0.0)) / 180.0


def _level(x, y):
    if not np.array_equal(np.isnan(x), np.isnan(y)):
        return np.inf
    keep = ~np.isnan(y)
    return _float32(x[keep], y[keep])


_RULE_SCALE = rules._scale


def _scale(path, record):
    """The rules' scales, and (post hoc, 2026-12-20, found when the fixtures first ran under five kernels) the scale of
    a quantity that is at round-off level in these records: a field's minimum is on the scale of the field's largest
    value (a field whose smallest value is 1.9e-7 T of a 1.4 T field differed by 3e-9 of itself); a relative
    correction is on the scale of 1, as a relative residual is."""
    m = re.fullmatch(r"\.surface\.minimum\.value", path)
    if m:
        return abs(record["surface"]["maximum"]["value"])
    m = re.fullmatch(r"\.surface\.(\w+)_min\.values\[(\d+)\]", path)
    if m:
        top = record["surface"][f"{m.group(1)}_max"]["values"][int(m.group(2))]
        return abs(top) if top is not None else 0.0
    m = re.fullmatch(r"\.surface\.(\w+)_min\.value", path)
    if m:
        return abs(record["surface"][f"{m.group(1)}_max"]["value"])
    if path.endswith("relative_correction") or ".electromechanical_coupling_factor." in path:
        return 1.0
    return _RULE_SCALE(path, record)


def _solve_counts(a, b, problems):
    """Post hoc (2026-12-20): Newton's iteration count is a solve result that the kernel's rounding decides (8 under
    SkylakeX, 10 under Prescott for the Fröhlich rod); both runs must converge (relative residual <= 1e-10), and the
    count is compared no further. A piezoelectric coupling factor k = sqrt(1 - (fr/fa)^2) of an uncoupled mode is the
    square root of a round-off difference (6.7e-8 against 0); it is compared as k^2 on the scale of 1."""
    for rec in (a, b):
        newton = rec["values"].get("newton")
        if newton is not None:
            if newton["relative_residual"] > 1e-10:
                problems.append((".values.newton.relative_residual", "not converged", newton["relative_residual"]))
            newton.pop("iterations")
        for mode in rec["values"].get("modes", []):
            k = mode.get("electromechanical_coupling_factor")
            if isinstance(k, dict):
                mode["electromechanical_coupling_factor"] = {**k, "value": k["value"] ** 2, "squared": True}


def compare(fresh, kept):
    """``(problems, worst)``: the rules' comparison of everything but this module's solve arrays, then those."""
    a, b = copy.deepcopy(fresh), copy.deepcopy(kept)
    problems, worst = [], {"f64": 0.0, "f32": 0.0}
    _solve_counts(a, b, problems)
    pulled = {}
    for name in list(b["surface"]):
        if name in PACKED or name in SINGLE:
            pulled[name] = (a["surface"].pop(name, None), b["surface"].pop(name))
    saved, rules._scale = rules._scale, _scale
    try:
        rules._compare(a, b, "", b, problems, worst)
    finally:
        rules._scale = saved
    rule = {"float32": _float32, "phase": _phase, "level": _level}
    for name, (x, y) in pulled.items():
        if x is None:
            problems.append((name, "missing"))
            continue
        x, y = _f32(x), _f32(y)
        if x.shape != y.shape:
            problems.append((name, "shape", x.shape, y.shape))
            continue
        if name in SINGLE:
            error = _float32(x, y)
            worst["f32"] = max(worst["f32"], error)
            if error > F32:
                problems.append((name, "float32", error))
            continue
        kinds = PACKED[name]
        entries = len(b["values"]["frequencies"])
        x, y = x.reshape(entries, len(kinds), -1), y.reshape(entries, len(kinds), -1)
        for k, kind in enumerate(kinds):
            error = rule[kind](x[:, k, :].ravel(), y[:, k, :].ravel())
            worst["f32"] = max(worst["f32"], error)
            if error > F32:
                problems.append((f"{name}[{k}]", kind, error))
    return problems, worst


@pytest.mark.parametrize("name", list(CASES))
def test_the_fixture_is_the_route_s_record(client, name):
    fresh = nf.fresh_record(client, make(name), CASES[name][1], fx.mesh_path(name))
    kept = json.loads((FIXTURES / name).read_text(encoding="utf-8"))
    problems, worst = compare(fresh, kept)
    print(f"{name}: exact apart from solve rounding {not problems}; largest solve difference "
          f"{worst['f64']:.3g} (float64, of its scale), {worst['f32']:.3g} (float32 arrays, of their largest entry)")
    assert problems == [], problems[:10]


def write():
    """Make the stored meshes and the fixtures once (Linux): ``python tests/simcase/test_studio_magnetic_piezo3d_fixtures.py``."""
    client = TestClient(app)
    try:
        for name in CASES:
            fx.write_mesh(make(name)(), fx.mesh_path(name))
            record = nf.fresh_record(client, make(name), CASES[name][1], fx.mesh_path(name))
            (FIXTURES / name).write_text(json.dumps(record, ensure_ascii=True, allow_nan=False, separators=(",", ":")),
                                         encoding="utf-8")
            model3d_api.jobs.kept.clear()
            model3d_api.runs.runs.clear()
    finally:
        model3d_api.runs.shutdown()
        model3d_api.jobs.shutdown()


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).parent))
    write()
