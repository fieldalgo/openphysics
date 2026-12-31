# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Stage 3, run adapter: a geometry document as a ``wavebit.Job``, run in a separate process.

Pre-registered (2026-12-31; fixed before implementation):
- J1: ``rcwa_job(...).to_json()`` equals, byte for byte, the ``to_json()`` of the same job written by
  hand in Wavebit with literal numbers (a circle with a notch; three layers with two maps), and so
  does ``key``.
- J2: the per-order reflectance and transmittance in the record ``run_job`` returns differ by exactly
  0 from ``wavebit.run`` of the same job in this process.
- J3: the job in the record is the job that was given; the record says that
  ``wavebit.records.run_recorded`` executed it; an existing path is refused before any process
  starts and nothing in it is touched.
- J4: each failure by name: a process that ends with a nonzero code (the code and Wavebit's message),
  a timeout (the process is stopped and no record directory appears), Wavebit not installed.
- J5: a geometry refusal comes from ``rcwa_job``, before any process or file.
- J6 is ``test_execution_line.py``, unchanged: no kind, type, Studio page or record format is added.
"""

import sys

import numpy as np
import pytest

from simcase.geometry_document import GeometryError
from simcase.geometry_wavebit import RcwaRunError, rcwa_job, run_job

wavebit = pytest.importorskip("wavebit")
from wavebit import rcwa  # noqa: E402

EPSILON = {"air": 1.0, "SiO2": 1.45 ** 2, "TiO2": 2.4 ** 2, "Si3N4": 2.0 ** 2, "resist": 1.6 ** 2}
MATERIALS = {name: wavebit.Material(epsilon=value) for name, value in EPSILON.items()}
PILLAR = [{"name": "pillar", "type": "circle", "cx": 0, "cy": 0, "r": 100, "material": "TiO2"},
          {"name": "notch", "type": "rect", "x": 40, "y": -30, "w": 100, "h": 60, "material": "air"}]
ONE_LAYER = [{"name": "pillars", "thickness": 600, "footprint": "cell"}]
THREE_LAYERS = [{"name": "buffer", "thickness": 80, "material": "Si3N4"},
                {"name": "lower", "thickness": 300, "footprint": "cell",
                 "map": {"pillar": "Si3N4", "background": "resist"}},
                {"name": "upper", "thickness": 250, "footprint": "cell", "map": {"notch": "resist"}}]


def _document(features, layers):
    domain = {"xmin": -225, "xmax": 225, "ymin": -225, "ymax": 225}
    return {"openphysics": "0.3", "geometry": {"version": 1, "components": {
        "cell": {"dimension": "2d", "length_unit": "nm", "depth": None, "domain": domain,
                 "background": {"material": "air"}, "features": features},
        "meta": {"dimension": "3d", "length_unit": "nm",
                 "domain": {**domain, "zmin": 0, "zmax": sum(lay["thickness"] for lay in layers)},
                 "background": {"material": "air"},
                 "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": layers}]}}}}


def _excitation():
    return rcwa.Excitation(wavelength=633.0, sources=(rcwa.PlaneWave(polarization="s"),))


def _job(layers=ONE_LAYER, orders=(2, 2), **given):
    return rcwa_job(_document(PILLAR, layers), materials=MATERIALS, above="air", below="SiO2",
                    excitation=_excitation(), numerics=rcwa.Numerics(orders=orders), **given)


def _hand(layers):
    """The same job written in Wavebit with literal numbers; shares no code with the lowering."""
    m = MATERIALS
    built = [rcwa.Layer(thickness=t, background=m[bg],
                        regions=[rcwa.Region(geometry=g, material=m[name]) for g, name in regions])
             for t, bg, regions in layers]
    stack = rcwa.Stack(period=(450.0, 450.0), layers=built, top=m["air"], bottom=m["SiO2"])
    problem = rcwa.Problem(stack=stack, units=wavebit.Units(length="nm"), excitation=_excitation())
    return wavebit.Job(solver="rcwa", problem=problem, numerics=rcwa.Numerics(orders=(2, 2)))


def _shapes():
    return rcwa.Circle(radius=100.0, center=(0.0, 0.0)), rcwa.Rectangle(size=(100.0, 60.0), center=(90.0, 0.0))


def test_j1_the_job_is_the_hand_written_job_byte_for_byte():
    circle, notch = _shapes()
    one = _hand([(600.0, "air", [(circle, "TiO2"), (notch, "air")])])
    assert _job().to_json() == one.to_json() and _job().key == one.key
    three = _hand([(80.0, "Si3N4", []),
                   (300.0, "resist", [(circle, "Si3N4"), (notch, "air")]),
                   (250.0, "air", [(circle, "TiO2"), (notch, "resist")])])
    assert _job(THREE_LAYERS).to_json() == three.to_json() and _job(THREE_LAYERS).key == three.key
    assert '"schema":"wavebit.job/v2"' in one.to_json()


def test_outputs_and_execution_are_wavebit_s_and_pass_through():
    job = _job(outputs=rcwa.Outputs(scattering=True), execution=wavebit.Execution(precision="single"))
    assert job.problem.outputs == rcwa.Outputs(scattering=True)
    assert job.execution == wavebit.Execution(precision="single")
    assert _job().problem.outputs == rcwa.Outputs() and _job().execution == wavebit.Execution()


def test_j2_j3_a_separate_process_gives_the_record_of_the_same_solve(tmp_path):
    job = _job()
    record = run_job(job, tmp_path / "run", timeout=600)
    here = wavebit.run(job)
    R = np.asarray(record.outputs["reflected"]["efficiency"])
    T = np.asarray(record.outputs["transmitted"]["efficiency"])
    assert R.shape == np.asarray(here.R).shape == (1, 5, 5)
    assert float(np.abs(R - np.asarray(here.R)).max()) == 0.0                          # J2
    assert float(np.abs(T - np.asarray(here.T)).max()) == 0.0
    assert abs(float(R.sum() + T.sum()) - 1.0) <= 1e-10
    assert record.job.to_json() == job.to_json()                                       # J3
    assert record.manifest["association"] == "executed by wavebit.records.run_recorded"
    assert record.manifest["schema"] == "wavebit.run/v2" and record.manifest["job_key"] == job.key
    assert (tmp_path / "run" / "manifest.json").is_file() and (tmp_path / "run" / "source.zip").is_file()
    # without the source copy the record is the same solve, and still names the source it ran
    light = run_job(job, tmp_path / "light", timeout=600, include_source=False)
    assert not (tmp_path / "light" / "source.zip").exists()
    assert np.array_equal(np.asarray(light.outputs["reflected"]["efficiency"]), R)
    assert light.manifest["source"]["identity"] == record.manifest["source"]["identity"]


def test_j3_an_existing_path_is_refused_before_any_process(tmp_path, monkeypatch):
    kept = tmp_path / "run"
    kept.mkdir()
    (kept / "mine.txt").write_text("keep", encoding="utf-8")
    monkeypatch.setattr("subprocess.run", lambda *a, **k: pytest.fail("a process was started"))
    with pytest.raises(FileExistsError, match="run"):
        run_job(_job(), kept)
    assert sorted(p.name for p in kept.iterdir()) == ["mine.txt"]
    assert (kept / "mine.txt").read_text(encoding="utf-8") == "keep"


def test_j4_a_job_wavebit_refuses_at_the_solve_fails_by_name(tmp_path):
    air, high = MATERIALS["air"], MATERIALS["TiO2"]
    # two rectangles that overlap only through the periodic copy: Wavebit builds the job and refuses the solve
    regions = [rcwa.Region(geometry=rcwa.Rectangle(size=(300.0, 100.0), center=(150.0, 0.0)), material=high),
               rcwa.Region(geometry=rcwa.Rectangle(size=(100.0, 100.0), center=(-150.0, 0.0)), material=high)]
    stack = rcwa.Stack(period=(400.0, 400.0), top=air, bottom=air,
                       layers=[rcwa.Layer(thickness=100.0, background=air, regions=regions)])
    job = wavebit.Job(solver="rcwa", numerics=rcwa.Numerics(orders=(1, 1)), problem=rcwa.Problem(
        stack=stack, units=wavebit.Units(length="nm"), excitation=_excitation()))
    with pytest.raises(RcwaRunError) as caught:
        run_job(job, tmp_path / "run", timeout=600)
    error = caught.value
    assert error.returncode == 1 and error.path == tmp_path / "run"
    assert "exit code 1" in str(error) and "ValidationError: " in str(error)
    assert "overlap only across the x period boundary" in str(error)           # the head of Wavebit's message
    assert "which carries the wrap" in str(error)                               # and its last line
    assert "Traceback" in error.stderr and "no record was written" in str(error)
    assert not (tmp_path / "run").exists()


def test_j4_a_timeout_stops_the_process_and_leaves_no_record(tmp_path):
    with pytest.raises(RcwaRunError) as caught:
        run_job(_job(orders=(6, 6)), tmp_path / "run", timeout=0.05)
    error = caught.value
    assert error.returncode is None and "0.05 s" in str(error) and "no record was written" in str(error)
    assert not (tmp_path / "run").exists()


def test_j4_without_wavebit_both_refuse_by_name(tmp_path, monkeypatch):
    job = _job()
    monkeypatch.setitem(sys.modules, "wavebit", None)
    with pytest.raises(GeometryError, match="pip install wavebit"):
        run_job(job, tmp_path / "run")
    with pytest.raises(GeometryError, match="pip install wavebit"):
        _job()
    assert not (tmp_path / "run").exists()


def test_run_job_takes_a_job(tmp_path):
    with pytest.raises(TypeError, match="wavebit.Job"):
        run_job(_document(PILLAR, ONE_LAYER), tmp_path / "run")
    with pytest.raises(TypeError, match="include_source"):
        run_job(_job(), tmp_path / "run", include_source="no")
    assert not (tmp_path / "run").exists()


def test_j5_a_geometry_refusal_comes_first(tmp_path, monkeypatch):
    monkeypatch.setattr("subprocess.run", lambda *a, **k: pytest.fail("a process was started"))
    outside = [{"name": "pillar", "type": "circle", "cx": 200, "cy": 0, "r": 100, "material": "TiO2"}]
    with pytest.raises(GeometryError) as caught:
        rcwa_job(_document(outside, ONE_LAYER), materials=MATERIALS, above="air", below="SiO2",
                 excitation=_excitation(), numerics=rcwa.Numerics(orders=(2, 2)))
    assert caught.value.code == "E-CONTRACT" and caught.value.path == "geometry.components.cell.features[0]"
    assert list(tmp_path.iterdir()) == []


def test_a_process_that_dies_without_a_word_is_still_named(tmp_path, monkeypatch):
    monkeypatch.setattr("simcase.geometry_wavebit._WORKER", "import sys\nsys.exit(7)\n")
    with pytest.raises(RcwaRunError) as caught:
        run_job(_job(), tmp_path / "run", timeout=600)
    assert caught.value.returncode == 7 and "exit code 7" in str(caught.value)
    assert "it wrote no message" in str(caught.value) and not (tmp_path / "run").exists()
