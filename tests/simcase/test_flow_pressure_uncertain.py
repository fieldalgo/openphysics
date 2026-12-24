# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-PRESSURE-UNCERTAIN`` of the flow documents: galerkin's estimate that rounding leaves the pressure uncertain is a
diagnostic of the run, in the summary, the saved fields and the Studio record; a well-conditioned flow has none."""
import numpy as np
import pytest

from galerkin import _pressure_error
from simcase import Document, run

CODE = "W-PRESSURE-UNCERTAIN"
REST = ["0 m/s", "0 m/s"]


#: the thick fluid's viscosity over the thin one's; its pressure is right to about 1e-7
CONTRAST = 1e10


@pytest.fixture
def strict(monkeypatch):
    """The engine reports from 1e-10 on: a contrast that does cross its own limit is close to being refused."""
    monkeypatch.setattr(_pressure_error, "LEVEL", 1e-10)


def layers(contrast=CONTRAST):
    """A thin fluid, driven by a lid, on one ``contrast`` times as viscous."""
    upper = {"name": "upper", "type": "rect", "x": 0, "y": 5, "w": 10, "h": 5, "material": "thin"}
    return {"openphysics": "0.3", "name": "layers",
            "geometry": {"version": 1, "components": {"tank": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10},
                "background": {"material": "thick"}, "features": [upper]}}},
            "materials": {"thin": {"dynamic_viscosity": "1 Pa s"}, "thick": {"dynamic_viscosity": f"{contrast!r} Pa s"}},
            "physics": {"flow": {"type": "flow.stokes2d", "prescribed_velocity": {
                "left": REST, "right": REST, "bottom": REST, "top": ["1 mm/s", "0 m/s"]}}},
            "mesh": {"element_size": "1 mm"}, "results": {"save_fields": True}}


def codes(result):
    return [d.code for d in result.doc.diagnostics if d.severity == "warning"]


def test_a_flow_within_the_limit_has_none_and_saves_its_largest_estimate_only(tmp_path):
    result = run(Document.from_dict(layers()), verbose=False)
    assert CODE not in codes(result) and 0 < result.summary()["maximum_pressure_error_estimate"]["value"]
    result.save(tmp_path / "out")
    with np.load(tmp_path / "out" / "fields.npz") as fields:
        assert "pressure" in fields and "pressure_error_estimate" not in fields


def test_a_contrast_that_crosses_the_engine_s_own_limit_is_reported():
    """The review's case, no limit lowered: the summary, the log and the Studio's list of warnings."""
    from simcase.studio import run_warnings
    result = run(Document.from_dict(layers(1e13)), verbose=False)
    assert CODE in codes(result) and CODE in [d["code"] for d in result.summary()["diagnostics"]]
    assert CODE in [w["code"] for w in run_warnings.of(result)]


def test_the_warning_is_a_diagnostic_and_the_estimate_is_saved(strict, tmp_path, recwarn):
    uncertain = run(Document.from_dict(layers()), verbose=False)
    assert codes(uncertain).count(CODE) == 1
    assert not [w for w in recwarn if "uncertain" in str(w.message)]                 # said once, as the diagnostic
    found, = [d for d in uncertain.summary()["diagnostics"] if d["code"] == CODE]
    assert found["path"] == "physics.flow" and "region 'background'" in found["message"]
    summary = uncertain.summary()
    largest = summary["maximum_pressure_error_estimate"]
    assert largest["unit"] == "Pa"
    uncertain.save(tmp_path / "out")
    with np.load(tmp_path / "out" / "fields.npz") as fields:
        assert fields["pressure_error_estimate"].shape == fields["pressure"].shape
        assert np.max(np.abs(fields["pressure_error_estimate"])) == largest["value"]


def test_running_a_document_again_says_it_once(strict):
    document = Document.from_dict(layers())
    for _ in range(2):
        result = run(document, verbose=False)
    assert codes(result).count(CODE) == 1


def test_the_studio_page_shows_it(strict):
    """The page's value rows; the record takes every warning of the document's diagnostics (test_studio_run_warnings)."""
    pytest.importorskip("fastapi")
    from simcase.studio import physics2d_flow, run_warnings
    result = run(Document.from_dict(layers()), verbose=False)
    assert [row for row in physics2d_flow.record(result)["values"] if row[0] == "Warning" and "uncertain" in row[1]]
    assert CODE in [w["code"] for w in run_warnings.of(result)]


def test_an_iterative_solve_has_no_estimate_and_its_summary_no_entry(monkeypatch):
    """A document's 3D flow is a direct solve; the slow duct test puts MINRES in its place, which keeps no factors."""
    import json
    from pathlib import Path
    from galerkin import stokes3d
    import simcase
    path = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "flow_duct_stokes3d.json"
    document = json.loads(path.read_text())
    document["mesh"]["element_size"] = "0.5 mm"
    direct = stokes3d.solve_stokes_3d
    monkeypatch.setattr(stokes3d, "solve_stokes_3d", lambda problem, **k: direct(problem, **{**k, "solver": "minres"}))
    result = simcase.run(Document.from_dict(document), verbose=False)
    assert result.solved.pressure_error_estimate is None
    assert "maximum_pressure_error_estimate" not in result.summary() and CODE not in codes(result)


@pytest.mark.parametrize("name", ["conjugate_chip_channel", "conjugate_block_duct3d", "species_channel_stokes_reactor",
                                  "fsi_flap_steady"])
def test_a_flow_inside_another_document_says_it_too(name, monkeypatch, recwarn):
    """Once each, also where a coupling solves the flow again and again, and not as a Python warning."""
    import json
    from pathlib import Path
    monkeypatch.setattr(_pressure_error, "LEVEL", 1e-16)
    document = json.loads((Path(__file__).resolve().parents[2] / "examples" / "simcase" / f"{name}.json").read_text())
    if name == "conjugate_block_duct3d":
        document["mesh"]["element_size"] = "4 mm"                                 # a few seconds
    result = run(Document.from_dict(document), verbose=False)
    assert codes(result).count(CODE) == 1 and CODE in [d["code"] for d in result.summary()["diagnostics"]]
    assert not [w for w in recwarn if "pressure is uncertain" in str(w.message)]


#: kinds that print the warning after their own lines, from Python and from the command line
PRINT_IT_THEMSELVES = ("flow_duct_stokes3d", "fsi_flap_steady", "conjugate_block_duct3d")


@pytest.mark.parametrize("name, size", [("flow_stokes2d", None), ("flow_duct_stokes3d", "0.5 mm"), ("fsi_flap_steady", None),
                                        ("conjugate_chip_channel", None), ("conjugate_block_duct3d", "4 mm"),
                                        ("species_channel_stokes_reactor", None)])
def test_the_command_line_prints_it_once_and_strict_ends_with_3(name, size, monkeypatch, tmp_path, capsys):
    import json
    from pathlib import Path
    from simcase import cli
    monkeypatch.setattr(_pressure_error, "LEVEL", 1e-16)
    path = Path(__file__).resolve().parents[2] / "examples" / "simcase" / f"{name}.json"
    document = layers() if name == "flow_stokes2d" else json.loads(path.read_text())
    if size:
        document["mesh"]["element_size"] = size
    (tmp_path / "case.json").write_text(json.dumps(document))
    code = cli.main(["run", str(tmp_path / "case.json"), "--out", str(tmp_path / "out"), "--strict"])
    printed = capsys.readouterr()
    if "materials.rubber" in printed.err + printed.out and code == 3 and not (tmp_path / "out").exists():
        code = cli.main(["run", str(tmp_path / "case.json"), "--out", str(tmp_path / "out")])        # its soft rubber warns before
        printed = capsys.readouterr()
        assert code == 0
    else:
        assert code == 3 and "W-PRESSURE-UNCERTAIN" in printed.err
    told = printed.out.count("warning W-PRESSURE-UNCERTAIN")
    if name in PRINT_IT_THEMSELVES:
        assert told == 1
    else:                      # these print it with the document's summary after the solve, as every diagnostic
        assert printed.out.partition("warnings raised by the run:")[2].count("warning W-PRESSURE-UNCERTAIN") == 1


@pytest.mark.parametrize("name, size", list(zip(PRINT_IT_THEMSELVES, ("0.5 mm", None, "4 mm"))))
def test_a_run_from_python_prints_it_once(name, size, monkeypatch, capsys):
    import json
    from pathlib import Path
    monkeypatch.setattr(_pressure_error, "LEVEL", 1e-16)
    document = json.loads((Path(__file__).resolve().parents[2] / "examples" / "simcase" / f"{name}.json").read_text())
    if size:
        document["mesh"]["element_size"] = size
    run(Document.from_dict(document))
    assert capsys.readouterr().out.count("warning W-PRESSURE-UNCERTAIN") == 1
