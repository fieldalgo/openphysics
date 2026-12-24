# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``response_points`` of mechanics.harmonic3d and mechanics.transient3d (docs/packages/simcase/mechanics_harmonic3d.md,
mechanics_transient3d.md)."""

import cmath
import copy
import csv
import hashlib
import math

import numpy as np
import pytest

import simcase
from simcase import Document
from simcase import mechanics3d as m3
from simcase.diagnostics import DocumentError
from simcase.thermal3d import build_thermal3d_mesh

E, RHO, LENGTH, PULL = 200e9, 8000.0, 0.1, 1e6
SPEED = math.sqrt(E / RHO)      # 5000 m/s
ALPHA = 4000.0


def rod(kind, order=1, points=None, size="5 mm", **entry):
    """A rod along x, held at one end, guided on two sides and pulled at the other; with nu = 0 it moves along x only."""
    physics = {"type": kind, "supports": {"left": "fixed", "bottom": "roller", "z0": "roller"},
               "traction": {"right": [f"{PULL} Pa", "0 Pa", "0 Pa"]}, "element_order": order, **entry}
    if points is not None:
        physics["response_points"] = points
    if kind == m3.HARMONIC:
        physics.setdefault("frequency", {"unit": "Hz", "values": [3000.0, 9000.0]})
        study = {"type": "single"}
    else:
        study = {"type": "transient", "time": {"unit": "us", "values": np.linspace(0, 40, 81).tolist()}}
    return {"openphysics": "0.3", "name": "rod",
            "geometry": {"version": 1, "components": {"rod": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 5, "zmin": 0, "zmax": 5},
                "background": {"material": None},
                "features": [{"name": "rod", "type": "layers", "z0": 0,
                              "layers": [{"name": "rod", "thickness": 5, "material": "m"}]}]}}},
            "materials": {"m": {"youngs_modulus": f"{E} Pa", "poisson_ratio": 0.0, "mass_density": f"{RHO} kg/m^3"}},
            "physics": {"p": physics}, "mesh": {"element_size": size}, "study": study}


END = {"end": ["100 mm", "0 mm", "0 mm"]}
KINDS = (m3.HARMONIC, m3.TRANSIENT)


def solved(data):
    return simcase.run(Document.from_dict(data), verbose=False)


def rows(folder):
    with open(folder / "response_points.csv", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def digest(result):
    out = hashlib.sha256()
    for key, a in result.arrays().items():
        out.update(key.encode() + np.ascontiguousarray(a).tobytes())
    return out.hexdigest()


@pytest.mark.parametrize("kind", KINDS)
def test_p1_points_change_no_field_and_without_them_no_file_is_written(kind, tmp_path):
    plain, named = solved(rod(kind)), solved(rod(kind, points=END))
    assert digest(plain) == digest(named)
    plain.save(tmp_path / "plain")
    named.save(tmp_path / "named")
    assert not (tmp_path / "plain" / "response_points.csv").exists()
    assert (tmp_path / "named" / "response_points.csv").exists()
    a, b = plain.summary(), named.summary()
    assert set(b) - set(a) == {"response_points"}


@pytest.mark.parametrize("order", (1, 2))
@pytest.mark.parametrize("kind", KINDS)
def test_p2_the_summary_and_the_csv_hold_the_values_of_the_node(kind, order, tmp_path):
    points = {**END, "held, corner": ["0 mm", "0 mm", "0 mm"]}
    result = solved(rod(kind, order, points))
    result.save(tmp_path / "out")
    summary, table = result.summary()["response_points"], rows(tmp_path / "out")
    assert list(summary) == list(points)
    arrays = result.arrays()
    for name, entry in summary.items():
        node, at = entry["node"], entry["position"]["values"]
        assert at == arrays["node_coordinates"][node].tolist() and entry["distance"]["value"] <= 1e-10
        mine = [r for r in table if r["point"] == name]
        u = arrays["displacement"][:, node]
        if kind == m3.HARMONIC:
            assert [float(r["frequency_Hz"]) for r in mine] == arrays["frequency"].tolist()
            for r, value, amplitude, saved in zip(mine, u, entry["displacement_amplitude"]["values"],
                                                  entry["displacement"]):
                assert (saved["re"], saved["im"]) == (value.real.tolist(), value.imag.tolist())
                assert float(r["displacement_amplitude_m"]) == amplitude
                assert [float(r[f"displacement_{a}_amplitude_m"]) for a in "xyz"] == np.abs(value).tolist()
        else:
            assert [float(r["time_s"]) for r in mine] == arrays["time"].tolist()
            for what, unit in (("displacement", "m"), ("velocity", "m_per_s"), ("acceleration", "m_per_s2")):
                read = [[float(r[f"{what}_{a}_{unit}"]) for a in "xyz"] for r in mine]
                assert read == arrays[what][:, node].tolist()
            size = np.linalg.norm(u, axis=1)
            assert entry["maximum_displacement_magnitude"]["value"] == size.max()
            assert entry["time_of_maximum"]["value"] == arrays["time"][size.argmax()]


@pytest.mark.parametrize("kind", KINDS)
def test_p3_a_point_is_a_node_or_is_refused_before_the_solve(kind, monkeypatch):
    mesh = build_thermal3d_mesh(Document.from_dict(rod(kind)))
    a, b = mesh.nodes[mesh.tets[0, 0]], mesh.nodes[mesh.tets[0, 1]]
    points = {"middle": {"unit": "m", "values": ((a + b) / 2).tolist()}}
    entry = solved(rod(kind, 2, points)).summary()["response_points"]["middle"]
    assert entry["node"] >= mesh.num_nodes
    from galerkin import structural_harmonic3d, structural_transient3d

    def never(*_args, **_kwargs):
        raise AssertionError("the solve started")
    monkeypatch.setattr(structural_harmonic3d, "solve_structural_harmonic_3d", never)
    monkeypatch.setattr(structural_transient3d, "solve_structural_transient_3d", never)
    check = m3.check_harmonic3d if kind == m3.HARMONIC else m3.check_transient3d
    for call in (lambda d: solved(d), lambda d: check(Document.from_dict(d), mesh)):
        with pytest.raises(DocumentError) as err:
            call(rod(kind, 1, points))
        assert (err.value.code, err.value.path) == ("E-DOMAIN", "physics.p.response_points.middle")
        assert "no mesh node is at this point; the nearest is at [" in str(err.value)


def test_p4_harmonic_the_end_of_a_damped_rod(tmp_path):
    result = solved(rod(m3.HARMONIC, 2, END, mass_proportional_damping_coefficient=f"{ALPHA} 1/s"))
    result.save(tmp_path / "out")
    for r in rows(tmp_path / "out"):
        omega = 2 * math.pi * float(r["frequency_Hz"])
        k = cmath.sqrt(RHO * (omega ** 2 + 1j * omega * ALPHA) / E)      # exp(-i omega t)
        exact = PULL * cmath.tan(k * LENGTH) / (E * k)
        amplitude = float(r["displacement_x_amplitude_m"]) / abs(exact) - 1
        phase = float(r["displacement_x_phase_deg"]) - math.degrees(cmath.phase(exact))
        print(f"P4 {r['frequency_Hz']} Hz: amplitude {amplitude:.2e}, phase {phase:.2e} deg of "
              f"{math.degrees(cmath.phase(exact)):.3f}")
        assert abs(amplitude) <= 1e-4 and abs(phase) <= 0.01
        assert float(r["displacement_x_phase_deg"]) > 0      # it lags the load


def test_p4_transient_the_end_of_a_rod_before_the_reflection_returns(tmp_path):
    data = rod(m3.TRANSIENT, 2, END)
    data["study"]["time"]["values"] = np.linspace(0, 40, 161).tolist()      # 0.5 us steps smear the front: 1.09 %
    result = solved(data)
    result.save(tmp_path / "out")
    row = [r for r in rows(tmp_path / "out") if float(r["time_s"]) <= 2 * LENGTH / SPEED - 1e-12][-1]
    exact = PULL * SPEED * float(row["time_s"]) / E
    error = float(row["displacement_x_m"]) / exact - 1
    print(f"P4 transient at {row['time_s']} s: {error:.2e}")
    assert abs(error) <= 0.01


@pytest.mark.parametrize("kind", KINDS)
def test_p5_refusals(kind):
    for entry, code, path, words in (
            ({"response_nodes": [1]}, "E-CONTRACT", "physics.p.response_nodes", f"{kind} takes response_points"),
            ({"response_points": {"end": ["1 mm", "2 mm"]}}, "E-VALUE-FORM", "physics.p.response_points.end",
             "three entries")):
        data = rod(kind)
        data["physics"]["p"].update(copy.deepcopy(entry))
        with pytest.raises(DocumentError) as err:
            solved(data)
        assert (err.value.code, err.value.path) == (code, path) and words in str(err.value)


# -- P5: through the command line (review P1: `simcase run` read extra_files as a list of names) ----------------------

def _cli(data, tmp_path, *flags):
    import json
    from simcase import cli
    model = tmp_path / "model.json"
    model.write_text(json.dumps(data), encoding="utf-8")
    out = tmp_path / "out"
    return cli.main(["run", str(model), "-o", str(out), "-q", *flags]), out


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("points", [None, END], ids=["without", "with"])
def test_p5_simcase_run_exits_0_and_names_the_files(kind, points, tmp_path, capsys):
    code, out = _cli(rod(kind, points=points), tmp_path)
    closing = [line for line in capsys.readouterr().out.splitlines() if line.startswith("results written to")]
    assert code == 0 and len(closing) == 1, closing
    assert ("response_points.csv" in closing[0]) == (points is not None), closing
    assert (out / "response_points.csv").exists() == (points is not None)


def test_p5_a_run_warning_under_strict_exits_3_with_the_results_written(tmp_path, capsys):
    # three study times over 40 us: far fewer than 10 steps per period of the rod's motion (W-FEW-TIME-STEPS, a warning
    # the run raises), so --strict gives 3 after the results are written
    data = rod(m3.TRANSIENT, points=END)
    data["study"]["time"]["values"] = [0.0, 20.0, 40.0]
    code, out = _cli(data, tmp_path, "--strict")
    assert code == 3 and "W-FEW-TIME-STEPS" in capsys.readouterr().err
    assert (out / "summary.json").exists() and (out / "response_points.csv").exists()


def test_p5_random_vibration_through_the_command_line_exits_0(tmp_path, capsys):
    import json
    from pathlib import Path
    data = json.loads((Path(__file__).resolve().parents[2] / "examples" / "simcase" / "random_vibration_cantilever.json")
                      .read_text(encoding="utf-8"))
    del data["physics"]["shaker"]["element_order"]               # the linear mesh, as its own tests run it
    code, _out = _cli(data, tmp_path)
    assert code == 0 and "results written to" in capsys.readouterr().out
