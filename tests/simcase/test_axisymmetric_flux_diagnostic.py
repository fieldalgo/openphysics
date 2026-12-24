# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-AXISYMMETRIC-FLUX`` of the three axisymmetric magnetic document kinds; the estimate itself is galerkin's
(tests/galerkin/test_axisymmetric_flux_warning.py)."""
import json
import warnings

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402

CODE = "W-AXISYMMETRIC-FLUX"
COIL = {"region": "winding", "turn_count": 10}
KINDS = {
    "em.magnetostatics2d": ({"conductors": {"coil": {"region": "winding", "current": "2 A"}}}, None),
    "em.eddy_current_axisymmetric": ({"coils": {"coil": COIL}, "frequency": {"unit": "Hz", "values": [0, 50]}}, None),
    "em.transient_eddy2d": ({"coils": {"coil": {**COIL, "current": "1 A"}}},
                            {"type": "transient", "time": {"unit": "ms", "values": [0, 1, 2, 3, 4]}}),
}


def solenoid(kind, permeability, size="0.5 mm"):
    """A long solenoid (r 6 to 8 mm) with a rod of radius 5 mm."""
    physics, study = KINDS[kind]
    doc = {"openphysics": "0.3", "name": "solenoid with a core", "geometry": {"version": 1, "components": {"coil": {
        "dimension": "axisymmetric", "length_unit": "mm", "domain": {"xmin": 0, "xmax": 9.6, "ymin": 0, "ymax": 4},
        "background": {"material": "air"}, "features": [
            {"name": "rod", "type": "rect", "x": 0, "y": 0, "w": 5, "h": 4, "material": "iron"},
            {"name": "winding", "type": "rect", "x": 6, "y": 0, "w": 2, "h": 4, "material": "air"}]}}},
        "materials": {"air": {}, "iron": {"relative_permeability": permeability}},
        "physics": {"field": {"type": kind, **physics}}, "mesh": {"element_size": size}}
    return doc if study is None else {**doc, "study": study}


@pytest.mark.parametrize("kind", KINDS)
def test_a_mesh_that_loses_the_flux_of_a_core_is_said_at_the_physics_entry(kind, tmp_path):
    with warnings.catch_warnings():
        warnings.simplefilter("error")                              # the engine's own warning does not come through
        result = run(Document.from_dict(solenoid(kind, 1000)), verbose=False)
        fine = run(Document.from_dict(solenoid(kind, 10)), verbose=False)
    said = [d for d in result.doc.diagnostics if d.code == CODE]
    assert len(said) == 1 and said[0].path == "physics.field"
    assert "makes up 1" in said[0].message and "region 'background'" in said[0].message and "times smaller" in said[0].message
    assert not any(d.code == CODE for d in fine.doc.diagnostics)
    result.save(tmp_path / "out")
    assert CODE in json.dumps(json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8")))


def test_another_warning_of_the_engine_is_passed_on(monkeypatch):
    import galerkin.magnetostatics as engine
    solve = engine.solve_magnetostatics

    def loud(*args, **kwargs):
        warnings.warn("something else", RuntimeWarning, stacklevel=2)
        return solve(*args, **kwargs)
    monkeypatch.setattr(engine, "solve_magnetostatics", loud)
    with pytest.warns(RuntimeWarning, match="something else"):
        result = run(Document.from_dict(solenoid("em.magnetostatics2d", 1000)), verbose=False)
    assert [d.code for d in result.doc.diagnostics if d.code == CODE] == [CODE]
    assert np.isfinite(result.solved.magnetic_energy)
