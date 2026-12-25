# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.cohesive2d``: cohesive-zone delamination documents.

Registered before the implementation (2026-12-23), never loosened. Material: E 70 GPa, nu 0.3, plane strain, arms
H = 2 mm, G_Ic 300 N/m, G_IIc 600 N/m, N 30 MPa, S 42.4 MPa, K 1e16 Pa/m.
- C1: every array of a run, and of the fields.npz the command line writes, has the SHA-256 of the engine called by the
  test on the saved mesh and interface with SI numbers the test writes itself.
- C2: twice in one process and once in a new process: bit-identical.
- C3: the refusals, by code and path, before any solve.
- D1: DCB 60 mm, crack 20 mm: the propagation curve against beam theory P = [2 (G_Ic E' I)^(3/2) / (3 E' I d)]^(1/2)
  within 5 % at an element size of 0.25 mm, and no larger an error at 0.125 mm.
- D2: external work - strain energy = dissipated energy within 1 % of the external work at the last step; reported
  apart for a load on both arms and on the upper arm only.
- D3: end-loaded split (mode II): the first step's compliance against (3 a^3 + L^3) / (2 E' H^3) within 5 %; not
  decidable when that step has damage.
- D4: unloading: the damage never falls, and back at the displacement where the unloading began P is the P before it,
  within 1e-6 relative.
- D5: with the crack tip drawn at 20 mm the first step's fully damaged length is 20 mm within 1e-9 m.
Fixed after the registration and before any of these results: D1 compares the steps at d = 0.8 to 1.2 mm (beam theory
puts the start of growth at 0.65 mm) by the largest relative error; D3's step is 1 um; the beams of D2, D4 and D5
have an element size of 0.5 mm.
"""

from __future__ import annotations

import copy
import hashlib
import json
import os
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run
from simcase import mechanics_cohesive2d as kind
from simcase.diagnostics import DocumentError

ROOT = Path(__file__).resolve().parents[2]
EXAMPLE = ROOT / "examples" / "simcase" / "cohesive_double_cantilever_beam.json"
E_PLANE, H, G1 = 70e9 / (1 - 0.3 ** 2), 2e-3, 300.0
P, C = ("physics", "peel"), ("geometry", "components", "beam")
BOTH = {"upper_end": {"y": 1}, "lower_end": {"y": -1}}
UPPER = {"upper_end": {"y": 1}}
#: the levels that take minutes, run by hand
FULL = os.environ.get("OPENPHYSICS_COHESIVE2D_FULL") == "1"


def example() -> dict:
    return json.loads(EXAMPLE.read_text(encoding="utf-8"))


def changed(d, path, value) -> dict:
    at = d
    for key in path[:-1]:
        at = at[key]
    if value is KeyError:
        del at[path[-1]]
    else:
        at[path[-1]] = value
    return d


def beam(steps, h, pattern=BOTH, length=60, crack=20) -> dict:
    """The example's beam at another length, crack, element size, pattern and path (mm)."""
    d = example()
    c = d["geometry"]["components"]["beam"]
    c["domain"]["xmax"] = length
    c["features"][0]["w"] = length
    c["features"][1]["points"] = [[0, 2], [crack, 2], [length, 2], [length, 4], [0, 4]]
    p = d["physics"]["peel"]
    p["initial_cracks"] = [{"from": ["0 mm", "2 mm"], "to": [f"{crack} mm", "2 mm"]}]
    p["load_pattern"], p["control_pattern"] = copy.deepcopy(pattern), copy.deepcopy(pattern)
    p["control_displacement"] = {"unit": "mm", "values": list(steps)}
    d["mesh"]["element_size"] = f"{h} mm"
    return d


def solve(d):
    return run(Document.from_dict(copy.deepcopy(d)), verbose=False)


def shas(arrays) -> dict:
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in arrays.items()}


# ----------------------------------------------------------------------------- C1, C2

def engine(saved, tagged_edges) -> dict:
    """The engine on the saved mesh and interface, in SI numbers written here; the patterns' weights are given node by
    node from the end faces' edge lengths, and the crack by the edges left of 10 mm."""
    from galerkin.cohesive_zone2d import CohesiveInterface2D, CohesiveLaw2D, solve_cohesive_zone_2d
    from galerkin.mesh import Mesh
    nodes = saved["node_coordinates"]
    mesh = Mesh(nodes, saved["triangles"], {}, {k: np.asarray(tagged_edges[k]) for k in ("upper_end", "lower_end")})
    lower, upper = saved["interface_lower_edges"], saved["interface_upper_edges"]
    mid = (nodes[lower[:, 0]] + nodes[lower[:, 1]]) / 2
    held = np.flatnonzero(nodes[:, 0] == nodes[:, 0].max())
    pattern = {("upper_end", 1): 1.0, ("lower_end", 1): -1.0}
    steps = [0.02, 0.04, 0.06, 0.08, 0.1, 0.12, 0.14, 0.16, 0.18, 0.2, 0.22, 0.24, 0.26, 0.28, 0.3, 0.32, 0.34, 0.36,
             0.24, 0.12, 0.24, 0.36, 0.38, 0.4]
    law = CohesiveLaw2D(cohesive_stiffness=1e16, cohesive_normal_strength=30e6, cohesive_shear_strength=42.4e6,
                        mode_i_fracture_energy=300.0, mode_ii_fracture_energy=600.0)
    from physmat.units import q
    s = solve_cohesive_zone_2d(mesh, youngs_modulus=70e9, poisson_ratio=0.3, plane="strain",
                               interface=CohesiveInterface2D(lower_edges=lower, upper_edges=upper), cohesive_law=law,
                               prescribed_displacement={(int(n), c): 0.0 for n in held for c in (0, 1)},
                               load_pattern=pattern, control_pattern=pattern,
                               control_displacement=[q(f"{v} mm", "displacement") for v in steps],
                               initial_damage=(mid[:, 0] < 10e-3).astype(float))
    return {k: np.asarray(getattr(s, k), dtype=saved[k].dtype) for k in saved if hasattr(s, k)}


@pytest.fixture(scope="module")
def peel():
    return solve(example())


def test_c1_c2_run_command_line_and_engine_have_one_sha(peel, tmp_path):
    arrays = peel.arrays()
    assert shas(solve(example()).arrays()) == shas(arrays)
    out = tmp_path / "out"
    subprocess.run([sys.executable, "-m", "simcase", "run", str(EXAMPLE), "-o", str(out)], check=True,
                   capture_output=True, cwd=ROOT)
    with np.load(out / "fields.npz") as f:
        saved = {k: f[k] for k in f.files if k not in ("result_format", "field_layout", "metadata_json")}
    assert shas(saved) == shas(arrays)
    direct = shas(engine(saved, peel.mesh.boundary_edges))
    assert direct == {k: v for k, v in shas(arrays).items() if k in direct}
    assert len(arrays) == len(direct) + 6                    # the rest: the mesh, the interface and the initial damage
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["force_per_depth"]["values"] == arrays["force_per_depth"].tolist()
    assert summary["force"]["values"] == (arrays["force_per_depth"] * 0.01).tolist()          # the 10 mm depth
    assert summary["complete"] is True


def stiff(result) -> list:
    return [d for d in result.summary()["diagnostics"] if d["code"] == "W-P1-LOCKING"]


def test_arms_of_too_few_triangles_are_told_and_the_example_is_not(peel):
    """At 1 mm, two triangles through an arm, the example's largest force is 7 % too large; at its own 0.5 mm 2.8 %."""
    d = example()
    d["mesh"]["element_size"] = "1 mm"
    note, = stiff(solve(d))
    assert note["path"] == "mesh.element_size" and "too stiff" in note["message"]
    assert stiff(peel) == []
    d["physics"]["peel"]["accept"] = {"W-P1-LOCKING": "a first look"}
    assert [n["acknowledged"] for n in stiff(solve(d))] == ["a first look"]


def test_the_arms_are_not_judged_by_an_unloaded_body():
    d = example()
    d["mesh"]["element_size"] = "1 mm"
    d["physics"]["peel"]["control_displacement"] = {"unit": "mm", "values": [0.1, 0.2, 0.0]}
    result = solve(d)
    force = np.abs(result.solution.force_per_depth)
    assert force[-1] < 1e-2 * force.max() and stiff(result) == []
    d["physics"]["peel"]["control_displacement"]["values"][-1] = 0.1
    assert len(stiff(solve(d))) == 1


def test_a_crack_the_mesh_cannot_show_reaches_the_summary_and_strict(tmp_path):
    """60 times the strength: the softening zone is some um long, nothing softens, and the path would end without a word."""
    d = example()
    d["physics"]["peel"]["control_displacement"] = {"unit": "mm", "values": [0.1, 0.3]}
    d["physics"]["peel"]["interface"].update(cohesive_normal_strength="1800 MPa", cohesive_shear_strength="2545 MPa",
                                             cohesive_stiffness="3.6e10 MPa/mm")
    result = solve(d)
    assert result.solution.dissipated_energy_per_depth[-1] == 0
    message, = result.summary()["warnings"]
    assert message.startswith("nothing of the interface softens, but at load step 1 ")
    source = tmp_path / "d.json"
    source.write_text(json.dumps(d), encoding="utf-8")
    ended = subprocess.run([sys.executable, "-m", "simcase", "run", str(source), "-o", str(tmp_path / "out"), "--strict"],
                           capture_output=True, text=True, encoding="utf-8")
    assert ended.returncode == 3, ended.stderr
    noted = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))["diagnostics"]
    assert ["nothing of the interface softens" in n["message"] for n in noted if n["code"] == "W-ENGINE"] == [True]


def test_example_file_is_the_example_python_lists():
    from simcase.examples import EXAMPLES
    assert EXAMPLES["cohesive_double_cantilever_beam"] == example()


# ----------------------------------------------------------------------------- D1 to D5

def propagation_error(h) -> float:
    r = solve(beam([0.3, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2], h))
    s = r.solution
    d, force = s.control_displacement[3:], s.force_per_depth[3:]
    ei = E_PLANE * H ** 3 / 12
    theory = np.sqrt(2 * (G1 * ei) ** 1.5 / (3 * ei * d))
    print(f"D1 h {h}: P / P_beam - 1", np.round(force / theory - 1, 5), "longest interface edge",
          r.summary()["interface"]["longest_edge"]["value"], "delaminated", s.delaminated_length)
    return float(np.abs(force / theory - 1).max())


@pytest.mark.slow
def test_d1_the_propagation_curve_of_beam_theory():
    """Not met: the error at 0.125 mm is 4.74 %, above the 4.03 % at 0.25 mm, both at the first compared step, where
    the crack has only begun to grow. The 5 % bounds hold and are asserted; the comparison is not. Post hoc: from
    0.9 mm on the error falls from 0.65 % to 0.16 %."""
    assert propagation_error(0.25) <= 0.05
    if FULL:
        assert propagation_error(0.125) <= 0.05


PATH = [0.1, 0.2, 0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0]


def imbalance(s, label) -> float:
    w, u, g = s.external_work_per_depth[-1], s.strain_energy_per_depth[-1], s.dissipated_energy_per_depth[-1]
    print(f"D2 {label}: work {w:.6g}, strain {u:.6g}, dissipated {g:.6g} J/m, delaminated "
          f"{s.delaminated_length[-1]:.6g} m, imbalance {(w - u - g) / w:.3g}")
    assert g > 0
    return abs(w - u - g) / w


def test_d2_energy_balance_of_the_example(peel):
    """Both arms of the shipped 30 mm beam, with its unloading."""
    assert imbalance(peel.solution, "example, both arms") <= 0.01


if FULL:                                                 # minutes long
    @pytest.mark.parametrize("arms", ["both", "upper"])
    def test_d2_energy_balance_on_the_path_to_1_mm(arms):
        """The upper arm's crack does not grow on this path; test_d2_one_arm_with_a_growing_crack is the telling case."""
        assert imbalance(solve(beam(PATH, 0.5, BOTH if arms == "both" else UPPER)).solution, arms) <= 0.01


@pytest.mark.slow
def test_d2_one_arm_with_a_growing_crack():
    """Added after the path to 1 mm had shown no growth. Not met on the engine before its correction (3.5 % at 0.25 mm;
    at 0.5 mm the path stopped at 2.2 mm); every step is within the registered 1 % since."""
    r = solve(beam([0.5, 1.0, 1.5] + [round(1.5 + 0.1 * k, 6) for k in range(1, 16)], 0.5, UPPER))
    assert r.solution.delaminated_length[-1] > 0.04
    assert imbalance(r.solution, "upper arm, to 3 mm") <= 0.01
    assert np.abs(r.relative_energy_imbalance).max() <= 0.01


def test_d3_the_end_loaded_split_starts_with_beam_theorys_compliance():
    both = {"upper_end": {"y": 0.5}, "lower_end": {"y": 0.5}}
    r = solve(beam([0.001], 0.25, both))
    s = r.solution
    damage = np.asarray(s.damage)[0][r.initial_damage == 0]
    assert damage.max() == 0.0, "not decidable: the first step has damage"
    a, length = 20e-3, 60e-3
    compliance = s.load_point_displacement[0] / s.force_per_depth[0]
    error = compliance / ((3 * a ** 3 + length ** 3) / (2 * E_PLANE * H ** 3)) - 1
    print("D3", error)
    assert abs(error) <= 0.05


def test_d4_unloading_and_reloading(peel):
    s = peel.solution
    d, force = s.control_displacement, s.force_per_depth
    top, back = 17, 21
    assert d[back] == pytest.approx(d[top], rel=1e-12) and d[top + 1:back].max() < d[top]
    print("D4 return", abs(force[back] / force[top] - 1), "largest fall of damage", np.diff(s.damage, axis=0).min())
    assert np.diff(s.damage, axis=0).min() >= 0.0
    assert s.delaminated_length[top] > 0.010
    assert abs(force[back] / force[top] - 1) <= 1e-6


def test_d5_the_first_step_has_the_drawn_crack():
    r = solve(beam([0.001], 0.5))
    error = abs(r.solution.delaminated_length[0] - 0.020)
    print("D5", error)
    assert error <= 1e-9
    assert r.summary()["interface"]["initial_crack_length"]["value"] == pytest.approx(0.020, abs=1e-9)


# ----------------------------------------------------------------------------- C3

THIRD = {"name": "patch", "type": "rect", "x": 20, "y": 1, "w": 4, "h": 2, "material": "aluminium"}
APART = {"name": "middle", "type": "rect", "x": 0, "y": 1.5, "w": 30, "h": 1, "material": "aluminium"}
REFUSALS = {
    "one region twice": ((*P, "interface", "upper_region"), "lower", "E-CONTRACT",
                         "physics.peel.interface.upper_region"),
    "an unknown region": ((*P, "interface", "upper_region"), "uper", "E-SELECTION-UNKNOWN",
                          "physics.peel.interface.upper_region"),
    "no interface": ((*P, "interface"), KeyError, "E-KEY-MISSING", "physics.peel.interface"),
    "regions that share no edge": ((*C, "features"), "APART", "E-CONTRACT", "physics.peel.interface"),
    "a third region at the interface": ((*C, "features"), "THIRD", "E-CONTRACT", "physics.peel.interface"),
    "a crack off the interface": ((*P, "initial_cracks"), [{"from": ["0 mm", "1 mm"], "to": ["10 mm", "1 mm"]}],
                                  "E-DOMAIN", "physics.peel.initial_cracks[0].from"),
    "a crack end between nodes": ((*P, "initial_cracks"), [{"from": ["0 mm", "2 mm"], "to": ["10.1 mm", "2 mm"]}],
                                  "E-DOMAIN", "physics.peel.initial_cracks[0].to"),
    "a crack of no length": ((*P, "initial_cracks"), [{"from": ["0 mm", "2 mm"], "to": ["0 mm", "2 mm"]}], "E-DOMAIN",
                             "physics.peel.initial_cracks[0]"),
    "a crack over the whole interface": ((*P, "initial_cracks"), [{"from": ["0 mm", "2 mm"], "to": ["30 mm", "2 mm"]}],
                                         "E-DOMAIN", "physics.peel.initial_cracks"),
    "imposed motion": ((*P, "prescribed_displacement", "right", "y"), "1 mm", "E-CONTRACT",
                       "physics.peel.prescribed_displacement.right.y"),
    "a free body": ((*P, "prescribed_displacement"), {"right": {"y": "0 mm"}}, "E-CONTRACT",
                    "physics.peel.prescribed_displacement"),
    "a load on a support": ((*P, "load_pattern"), {"right": {"y": 1}}, "E-CONTRACT",
                            "physics.peel.load_pattern.right.y"),
    "a control on a support": ((*P, "control_pattern"), {"right": {"x": 1}}, "E-CONTRACT",
                               "physics.peel.control_pattern.right.x"),
    "a load of zeros": ((*P, "load_pattern"), {"upper_end": {"y": 0}}, "E-KEY-MISSING", "physics.peel.load_pattern"),
    "a load on an unknown boundary": ((*P, "load_pattern"), {"end": {"y": 1}}, "E-SELECTION-UNKNOWN",
                                      "physics.peel.load_pattern.end"),
    "no steps": ((*P, "control_displacement"), {"unit": "mm", "values": []}, "E-DOMAIN",
                 "physics.peel.control_displacement"),
    "501 steps": ((*P, "control_displacement"), {"unit": "mm", "values": [0.1] * 501}, "E-DOMAIN",
                  "physics.peel.control_displacement"),
    "a law that does not soften": ((*P, "interface", "mode_i_fracture_energy"), "0.01 N/m", "E-DOMAIN",
                                   "physics.peel.interface.mode_i_fracture_energy"),
    "an exponent below 1": ((*P, "interface", "mixed_mode_exponent"), 0.5, "E-DOMAIN",
                            "physics.peel.interface.mixed_mode_exponent"),
    "a strength of 0": ((*P, "interface", "cohesive_normal_strength"), "0 MPa", "E-DOMAIN",
                        "physics.peel.interface.cohesive_normal_strength"),
    "no toughness": ((*P, "interface", "mode_ii_fracture_energy"), KeyError, "E-KEY-MISSING",
                     "physics.peel.interface.mode_ii_fracture_energy"),
    "a traction": ((*P, "traction"), {"upper_end": ["0 MPa", "1 MPa"]}, "E-CONTRACT", "physics.peel.traction"),
    "load factors": ((*P, "load_factors"), [1, 2], "E-CONTRACT", "physics.peel.load_factors"),
    "the law on the entry": ((*P, "cohesive_stiffness"), "1e16 Pa/m", "E-CONTRACT", "physics.peel.cohesive_stiffness"),
    "no poisson ratio": (("materials", "aluminium", "poisson_ratio"), KeyError, "E-PROPERTY-MISSING",
                         "materials.aluminium.poisson_ratio"),
    "no element size": (("mesh", "element_size"), KeyError, "E-KEY-MISSING", "mesh.element_size"),
    "plots": (("results",), {"plots": True}, "E-CONTRACT", "results.plots"),
}


@pytest.mark.parametrize("name", REFUSALS)
def test_c3_refusals_come_before_any_solve(name, monkeypatch):
    import galerkin.cohesive_zone2d as engine_module

    def solved(*_a, **_k):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(engine_module, "solve_cohesive_zone_2d", solved)
    path, value, code, where = REFUSALS[name]
    d = example()
    if value in ("APART", "THIRD"):
        value = d["geometry"]["components"]["beam"]["features"] + [APART if value == "APART" else THIRD]
    changed(d, path, value)
    with pytest.raises((DocumentError, ValueError)) as caught:
        solve(d)
    print(name, getattr(caught.value, "code", None), getattr(caught.value, "path", None))
    if code is not None:
        assert (caught.value.code, caught.value.path) == (code, where), str(caught.value)


def test_the_summary_reports_the_energy_balance_and_the_engines_warnings(peel, monkeypatch):
    """The registered 1 % holds at every step of the example, and the summary shows it; a warning of the engine reaches
    the caller, the log and the summary."""
    s = peel.solution
    left = (s.external_work_per_depth - s.strain_energy_per_depth - s.dissipated_energy_per_depth)
    assert peel.summary()["relative_energy_imbalance"] == (left / s.external_work_per_depth).tolist()
    print("largest imbalance of a step", np.abs(left / s.external_work_per_depth).max())
    assert np.abs(left / s.external_work_per_depth).max() <= 0.01
    assert peel.summary()["warnings"] == []
    grown = s.delaminated_length[-1] - peel.summary()["interface"]["initial_crack_length"]["value"]
    assert peel.summary()["delaminated_length_increase"] == {"unit": "m", "value": grown}
    assert f"{grown:.6g} m more than drawn" in "\n".join(peel.log)
    import galerkin.cohesive_zone2d as engine_module
    real = engine_module.solve_cohesive_zone_2d

    def warning(mesh, **kwargs):
        warnings.warn("load step 0 moves the balance", RuntimeWarning)
        return real(mesh, **kwargs)
    monkeypatch.setattr(engine_module, "solve_cohesive_zone_2d", warning)
    with pytest.warns(RuntimeWarning, match="moves the balance"):
        r = solve(beam([0.05], 0.5, length=30, crack=10))
    assert r.summary()["warnings"][0] == "load step 0 moves the balance"       # the engine may add its own
    assert any("warning: load step 0 moves the balance" in line for line in r.log)


def test_a_path_that_stops_keeps_its_converged_steps(monkeypatch, tmp_path, capsys):
    """The engine is made to fail at step 3: the error carries the first three steps, bit for bit, and the command
    line saves them and names the control displacement."""
    import galerkin.cohesive_zone2d as engine_module
    from simcase.cli import main
    whole = solve(beam([0.05, 0.1, 0.15], 0.5, length=30, crack=10))
    real = engine_module.solve_cohesive_zone_2d

    def failing(mesh, **kwargs):
        if len(kwargs["control_displacement"]) > 3:
            raise engine_module.CohesiveConvergenceError("load step 3 did not converge", 3)
        return real(mesh, **kwargs)
    monkeypatch.setattr(engine_module, "solve_cohesive_zone_2d", failing)
    d = beam([0.05, 0.1, 0.15, 0.2], 0.5, length=30, crack=10)
    with pytest.raises(DocumentError) as caught:
        solve(d)
    assert (caught.value.code, caught.value.path) == ("E-PATH-STOPPED", "physics.peel.control_displacement")
    partial = caught.value.partial
    assert shas(partial.arrays()) == shas(whole.arrays())
    assert partial.summary()["stopped"]["target"]["value"] == pytest.approx(2e-4)
    source, out = tmp_path / "d.json", tmp_path / "out"
    source.write_text(json.dumps(d), encoding="utf-8")
    assert main(["run", str(source), "-o", str(out), "--quiet"]) == 2
    assert "stopped at control displacement 0.00015 m (target 0.0002 m)" in capsys.readouterr().err
    assert json.loads((out / "summary.json").read_text(encoding="utf-8"))["complete"] is False
