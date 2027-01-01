# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.state_space3d`` documents: the gates E1, E2 and E4-E8 of the registration of 2026-12-23, fixed before the code.

- E1: the kind equals ``reduce_structure_3d`` called directly on the same mesh, every array bit for bit.
- E2: lengths in mm and in m, and names in another order: 1e-9 relative, matched by name.
- E4: with linear tetrahedra and no interface, the static response against ``mechanics.elasticity3d`` (1e-6) and the
  harmonic one against ``mechanics.harmonic3d`` (1 % of the largest response).
- E5: the saved archives hold the numbers of the run.
- E6: each refusal with code and path, before any solve.
- E7: each warning, unacknowledged and acknowledged, in the summary, the archives and the FMU.
- E8: the model serves the asked frequency with at most twice the modes needed; one mode fewer does not serve it.
"""
import copy
import json
import zipfile
from dataclasses import replace

import numpy as np
import pytest

from galerkin import QuadraticMesh3D
from galerkin import structural_state_space3d as engine
from galerkin.state_space_export import load_state_space
from simcase import Document, DocumentError, build_thermal3d_mesh, run
from simcase import mechanics_state_space3d as kind
from simcase.cli import main
from simcase.examples import EXAMPLES

EXAMPLE = EXAMPLES["state_space_arm"]
METAL = dict(youngs_modulus={"aluminium": 70e9}, poisson_ratio={"aluminium": 0.33}, mass_density={"aluminium": 2700.0})
ARM = "physics.arm"
PUSH, = EXAMPLE["physics"]["arm"]["inputs"].values()
MIDDLE, = EXAMPLE["physics"]["arm"]["outputs"].values()
TIP = EXAMPLE["physics"]["arm"]["interfaces"]["tip"]
ARRAYS = ("natural_frequency", "damping_rate", "input_matrix", "output_matrix", "checked_frequency", "estimated_relative_error")


def document(**physics):
    """The example with entries of its physics replaced (None removes one)."""
    out = copy.deepcopy(EXAMPLE)
    for key, value in physics.items():
        if value is None:
            out["physics"]["arm"].pop(key)
        else:
            out["physics"]["arm"][key] = value
    return out


def solve(tree):
    return run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def same_model(found, wanted):
    assert found.input_names == wanted.input_names and found.output_names == wanted.output_names
    assert found.frequency_limit == wanted.frequency_limit and found.rigid_mode_count == wanted.rigid_mode_count
    for name in ARRAYS:
        assert np.array_equal(getattr(found, name), getattr(wanted, name)), name
    for key, value in wanted.interface_position.items():
        assert np.array_equal(found.interface_position[key], value)


@pytest.fixture(scope="module")
def example():
    return solve(EXAMPLE)


@pytest.fixture(scope="module")
def mesh():
    return build_thermal3d_mesh(copy.deepcopy(EXAMPLE))


# ---- E1 -------------------------------------------------------------------------------------------------------------

def held(mesh, tag):
    return {(int(n), c): 0.0 for n in np.unique(mesh.tagged_faces[tag]) for c in range(3)}


def direct(mesh, count, **more):
    quadratic = QuadraticMesh3D(mesh)
    return engine.reduce_structure_3d(
        quadratic, prescribed_displacement=dict(sorted(held(quadratic, "left").items())), mode_count=count, modal_damping_ratio=0.02,
        rigid_interfaces={"tip": engine.RigidInterface("right", position=(0.1, 0.01, 0.0025))},
        inputs={"push": engine.TractionInput("z1", direction=(0, 0, -1))},
        outputs={"middle": engine.PointDisplacementOutput(position=(0.05, 0.01, 0.005), direction=(0, 0, 1))}, **{**METAL, **more})


def test_e1_the_kind_equals_the_engine_called_directly(example, mesh):
    same_model(example.model, direct(mesh, example.mode_count))


def test_e1_a_free_meshed_body_with_two_interfaces():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    tree = document(supports=None, modal_damping_ratio=None, stiffness_proportional_damping_coefficient="1e-6 s",
                    mass_proportional_damping_coefficient="5 1/s", frequency_limit="3 kHz",
                    interfaces={"a": {"boundary": "x0"}, "b": {"boundary": "pad"}},
                    inputs={"weight": {"type": "body_force", "direction": [0, 0, -2]},
                            "inertia": {"type": "body_force", "direction": [1, 0, 0], "region": "boss"}}, outputs=None)
    component = tree["geometry"]["components"]["arm"]
    component["domain"]["zmax"] = 15
    component["features"] = [
        {"name": "arm", "type": "box", "xmin": 0, "xmax": 100, "ymin": 0, "ymax": 20, "zmin": 0, "zmax": 5, "material": "aluminium",
         "region": "arm"},
        {"name": "boss", "type": "box", "xmin": 80, "xmax": 100, "ymin": 0, "ymax": 20, "zmin": 5, "zmax": 15, "material": "aluminium",
         "region": "boss"}]
    component["selections"] = {"pad": {"boundary": "boss.z1"}}
    tree["mesh"]["element_size"] = "10 mm"
    found = solve(tree)
    values = {key: {"arm": value["aluminium"], "boss": value["aluminium"]} for key, value in METAL.items()}
    wanted = engine.reduce_structure_3d(
        QuadraticMesh3D(found.mesh), rigid_interfaces={"a": engine.RigidInterface("x0"), "b": engine.RigidInterface("pad")},
        mode_count=found.mode_count, mass_proportional_damping_coefficient=5.0, stiffness_proportional_damping_coefficient=1e-6,
        inputs={"weight": engine.BodyForceInput(direction=(0, 0, -2)), "inertia": engine.BodyForceInput(direction=(1, 0, 0), region="boss")},
        **values)
    assert found.route == "meshloom" and found.model.rigid_mode_count == 6
    same_model(found.model, wanted)
    # The rigid body moves as Newton says: the mass from the volume, the pad in the middle of its faces.
    mass = 2700.0 * (0.1 * 0.02 * 0.005 + 0.02 * 0.02 * 0.01)
    rigid = found.model.input_matrix[:6, [0, 1, 2]] @ [0, 1.0, 0]
    assert rigid @ rigid >= 1 / mass * (1 - 1e-9)
    assert np.allclose(found.model.interface_position["b"], [0.09, 0.01, 0.015], atol=1e-12)


# ---- E2 -------------------------------------------------------------------------------------------------------------

def test_e2_units_and_the_order_of_names_do_not_matter():
    first = document(inputs={**EXAMPLE["physics"]["arm"]["inputs"], "weight": {"type": "body_force", "direction": [0, 0, -1]}},
                     outputs={**EXAMPLE["physics"]["arm"]["outputs"],
                              "side": {"type": "displacement", "position": ["50 mm", "20 mm", "2.5 mm"], "direction": [0, 1, 0]}})
    second = copy.deepcopy(first)
    component = second["geometry"]["components"]["arm"]
    component["length_unit"] = "m"
    component["domain"] = {"xmin": 0, "xmax": 0.1, "ymin": 0, "ymax": 0.02, "zmin": 0, "zmax": 0.005}
    component["features"][0]["layers"][0]["thickness"] = 0.005
    second["mesh"]["element_size"] = "0.005 m"
    arm = second["physics"]["arm"]
    arm["interfaces"]["tip"]["position"] = ["0.1 m", "0.01 m", "0.0025 m"]
    arm["outputs"]["middle"]["position"] = ["0.05 m", "0.01 m", "0.005 m"]
    arm["outputs"]["side"]["position"] = ["0.05 m", "0.02 m", "0.0025 m"]
    arm["frequency_limit"] = "2000 Hz"
    arm["inputs"], arm["outputs"] = (dict(reversed(arm[key].items())) for key in ("inputs", "outputs"))
    one, two = solve(first).model, solve(second).model
    assert one.input_names != two.input_names and one.frequency_limit == pytest.approx(two.frequency_limit, rel=1e-9)
    frequency = np.linspace(0, 2000, 9)
    a, b = one.frequency_response(frequency=frequency), two.frequency_response(frequency=frequency)
    rows, columns = ([names.index(n) for n in wanted] for names, wanted in
                     ((two.output_names, one.output_names), (two.input_names, one.input_names)))
    b = b[np.ix_(rows, columns)]
    # Relative to how strongly each input and output responds to anything: many pairs are zero by symmetry.
    size = np.abs(a).max(axis=2)
    scale = np.minimum(size.max(axis=1, keepdims=True), size.max(axis=0, keepdims=True))
    print("E2", np.max(np.abs(a - b).max(axis=2) / scale))
    assert np.all(np.abs(a - b).max(axis=2) <= 1e-9 * scale)


# ---- E4 -------------------------------------------------------------------------------------------------------------

def test_e4_static_and_harmonic_responses_agree_with_the_full_kinds(mesh):
    damping = {"mass_proportional_damping_coefficient": "20 1/s", "stiffness_proportional_damping_coefficient": "1e-6 s"}
    place = np.argmin(np.linalg.norm(mesh.nodes - [0.05, 0.01, 0.005], axis=1))
    middle = {**MIDDLE, "position": [f"{x!r} m" for x in mesh.nodes[place].tolist()]}      # a node of the mesh
    found = solve(document(interfaces=None, modal_damping_ratio=None, element_order=1, frequency_limit="900 Hz", outputs={"middle": middle}, **damping))
    model = found.model
    assert found.unknowns == 3 * mesh.num_nodes

    def full(physics):
        tree = copy.deepcopy(EXAMPLE)
        tree["physics"] = {"arm": {"supports": {"left": "fixed"}, "traction": {"z1": ["0 Pa", "0 Pa", "-1 kPa"]}, **physics}}
        tree["results"] = {"plots": False}
        return solve(tree)

    static = full({"type": "mechanics.elasticity3d"}).displacement[place, 2]
    assert abs(1e3 * model.frequency_response(frequency=0.0)[0, 0, 0] / static - 1) <= 1e-6
    # From rest to the limit, and the resonance itself.
    frequency = sorted([50.0, 200.0, 500.0, 800.0, model.frequency_limit, float(model.natural_frequency[0])])
    wanted = full({"type": "mechanics.harmonic3d", "frequency": {"unit": "Hz", "values": frequency}, **damping}).displacement[:, place, 2]
    error = np.abs(1e3 * model.frequency_response(frequency=frequency)[0, 0] - wanted).max() / np.abs(wanted).max()
    print("E4 harmonic", error)
    assert error <= 1e-2


# ---- E5 -------------------------------------------------------------------------------------------------------------

def test_e5_the_files_hold_the_model_of_the_run(example, tmp_path):
    folder = example.save(tmp_path / "result")
    assert sorted(p.name for p in folder.iterdir()) == ["log.txt", "model.json", "state_space.fmu", "state_space.mat",
                                                        "state_space.npz", "summary.json"]
    for name in ("state_space.npz", "state_space.mat"):
        same_model(load_state_space(folder / name), example.model)
    summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    assert [r["name"] for r in summary["inputs"]] == list(example.model.input_names)
    assert [r["unit"] for r in summary["inputs"]] == ["N"] * 3 + ["N*m"] * 3 + ["Pa"]
    assert summary["inputs"][0]["interface"] == "tip" and summary["outputs"][-1]["position"]["values"] == [0.05, 0.01, 0.005]
    assert summary["frequency_limit"]["asked"]["value"] == 2000.0
    assert summary["frequency_limit"]["served"]["value"] == example.model.frequency_limit
    assert summary["natural_frequency"]["values"] == [f for f in example.model.natural_frequency if f <= example.model.frequency_limit]


# ---- E6 -------------------------------------------------------------------------------------------------------------



def inputs(**more):
    return document(inputs={"push": PUSH, **more})


def outputs(**more):
    return document(outputs={"middle": MIDDLE, **more})


REFUSED = {
    "unknown input type": (inputs(x={"type": "torque"}), "E-VALUE-FORM", "inputs.x.type"),
    "motion as input": (inputs(x={"type": "prescribed_displacement"}), "E-CONTRACT", "inputs.x.type"),
    "stress as output": (outputs(x={"type": "stress"}), "E-CONTRACT", "outputs.x.type"),
    "unknown boundary": (inputs(x={**PUSH, "boundary": "lid"}), "E-SELECTION-UNKNOWN", "inputs.x.boundary"),
    "unknown interface boundary": (document(interfaces={"tip": {"boundary": "lid"}}), "E-SELECTION-UNKNOWN", "interfaces.tip.boundary"),
    "unknown support": (document(supports={"lid": "fixed"}), "E-SELECTION-UNKNOWN", "supports.lid"),
    "unknown region": (inputs(x={"type": "body_force", "direction": [0, 0, 1], "region": "lid"}), "E-SELECTION-UNKNOWN", "inputs.x.region"),
    "a name twice": (outputs(tip=MIDDLE), "E-CONTRACT", "outputs.tip"),
    "a point in a name": (outputs(**{"tip.x": MIDDLE}), "E-CONTRACT", "outputs.tip.x"),
    "the name time": (inputs(time=PUSH), "E-CONTRACT", "inputs.time"),
    "no input": (document(interfaces=None, inputs={}), "E-KEY-MISSING", "inputs"),
    "no output": (document(interfaces=None, outputs={}), "E-KEY-MISSING", "outputs"),
    "nothing holds the body": (document(interfaces=None, supports={}), "E-KEY-MISSING", "supports"),
    "too few supports": (document(interfaces=None, supports={"left": "roller"}), "E-CONTRACT", "supports"),
    "a point outside": (outputs(x={**MIDDLE, "position": ["0 mm", "0 mm", "6 mm"]}), "E-SELECTION-UNKNOWN", "outputs.x.position"),
    "two components": (inputs(x={**PUSH, "direction": [0, 1]}), "E-VALUE-FORM", "inputs.x.direction"),
    "zero direction": (inputs(x={**PUSH, "direction": [0, 0, 0]}), "E-DOMAIN", "inputs.x.direction"),
    "support on an interface": (document(supports={"left": "fixed", "right": "roller"}), "E-CONTRACT", "interfaces.tip.boundary"),
    "interface beside a support": (document(interfaces={"tip": {"boundary": "top"}}), "E-CONTRACT", "interfaces.tip.boundary"),
    "interfaces that share nodes": (document(supports={}, interfaces={"a": {"boundary": "right"}, "b": {"boundary": "top"}}), "E-CONTRACT",
                                    "interfaces.b.boundary"),
    "one face as two interfaces": (document(interfaces={"tip": TIP, "b": TIP}), "E-CONTRACT", "interfaces.b.boundary"),
    "traction on a fixed face": (inputs(x={**PUSH, "boundary": "left"}), "E-CONTRACT", "inputs.x.boundary"),
    "both kinds of damping": (document(mass_proportional_damping_coefficient="1 1/s"), "E-CONTRACT", "modal_damping_ratio"),
    "damping of one": (document(modal_damping_ratio=1), "E-DOMAIN", "modal_damping_ratio"),
    "mode_count": (document(mode_count=5), "E-CONTRACT", "mode_count"),
    "no frequency limit": (document(frequency_limit=None), "E-KEY-MISSING", "frequency_limit"),
    "a limit of zero": (document(frequency_limit="0 Hz"), "E-DOMAIN", "frequency_limit"),
    "a constant load": (document(gauge_pressure={"z1": "1 Pa"}), "E-CONTRACT", "gauge_pressure"),
    "51 inputs": (inputs(**{f"x{i}": PUSH for i in range(44)}), "E-CONTRACT", "inputs"),
    "201 outputs": (outputs(**{f"x{i}": MIDDLE for i in range(194)}), "E-CONTRACT", "outputs"),
}


@pytest.mark.parametrize("case", list(REFUSED))
def test_e6_refusals_name_the_place_before_any_solve(case, monkeypatch):
    from galerkin import _state_space3d, _structural_eigen
    monkeypatch.setattr(kind, "modes_needed", lambda *a: pytest.fail("modes were computed"))
    monkeypatch.setattr(_state_space3d, "factor", lambda matrix: pytest.fail("a matrix was factored"))
    monkeypatch.setattr(_structural_eigen, "lowest_modes", lambda *a: pytest.fail("modes were computed"))
    tree, code, place = REFUSED[case]
    with pytest.raises(DocumentError) as error:
        solve(tree)
    found = [(d.code, d.path) for d in error.value.diagnostics] or [(error.value.code, error.value.path)]
    print(case, found, str(error.value)[:230])
    assert len(found) == 1 and found[0][0] == code
    assert found[0][1].replace('["', ".").replace('"]', "").startswith(f"{ARM}.{place}")


@pytest.mark.parametrize("support", ["fixed", "roller"])
def test_e6_a_traction_and_a_support_on_the_same_faces_under_two_names(support, monkeypatch):
    """The same traction under the name of the support is refused by the names; under another name it was solved."""
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    monkeypatch.setattr(kind, "modes_needed", lambda *a: pytest.fail("modes were computed"))
    tree = document(supports={"x1": "fixed", "x0": support}, interfaces=None,
                    inputs={"pull": {"type": "traction", "boundary": "foot", "direction": [0, 1, 0]}})
    component = tree["geometry"]["components"]["arm"]
    component["features"] = [{"name": "arm", "type": "box", "xmin": 0, "xmax": 100, "ymin": 0, "ymax": 20, "zmin": 0, "zmax": 5,
                              "material": "aluminium"}]
    component["selections"] = {"foot": {"boundary": "domain.x0"}}
    tree["mesh"]["element_size"] = "10 mm"
    with pytest.raises(DocumentError, match=rf"(\d+) of the \1 faces of foot belong to the support x0 \({support}\)") as error:
        solve(tree)
    assert (error.value.code, error.value.path) == ("E-CONTRACT", f"{ARM}.inputs.pull.boundary")


def test_e6_the_size_bound(monkeypatch):
    monkeypatch.setattr(kind, "MAXIMUM_UNKNOWNS", 6000)
    # the count is the mesh's (6,201 on Linux; macOS's Qhull, with fused multiply-adds, meshes otherwise: 6,165)
    with pytest.raises(DocumentError, match=r"([\d,]+) nodes x 3 = ([\d,]+) displacement components; .* at most 6,000") \
            as error:
        solve(EXAMPLE)
    import re
    found = re.search(r"([\d,]+) nodes x 3 = ([\d,]+) displacement components", str(error.value))
    nodes, components = (int(v.replace(",", "")) for v in found.groups())
    assert components == 3 * nodes > 6000
    assert (error.value.code, error.value.path) == ("E-MESH-COUNT", "mesh.element_size")


# ---- E7 -------------------------------------------------------------------------------------------------------------

def warned(reasons=None, **physics):
    return document(**physics) if reasons is None else document(accept=reasons, **physics)


def strip(length, reasons=None):
    """A steel-ruler-like strip, 40 mm by 1 mm."""
    # 20 Hz take 21 modes: with so many the lowest resonance, where the estimate is large, is not among the five worst.
    tree = warned(reasons, frequency_limit="20 Hz", outputs=None, interfaces={"tip": {"boundary": "right"}})
    component = tree["geometry"]["components"]["arm"]
    component["domain"].update(xmax=length, ymax=40, zmax=1)
    component["features"][0]["layers"][0]["thickness"] = 1
    tree["mesh"]["element_size"] = "40 mm"
    return tree


#: a document and the key of its physics that each of its warnings names
CASES = {"element_order 1": (lambda *reasons: warned(*reasons, element_order=1), {"W-P1-LOCKING": "element_order"}),
         "a strip of 4 m": (lambda *reasons: strip(4000, *reasons), {"W-FREQUENCY-ROUNDING": None, "W-MODEL-ERROR": "frequency_limit"})}


@pytest.mark.parametrize("reason", [None, "checked against a test */"])
@pytest.mark.parametrize("case", list(CASES))
def test_e7_every_warning_travels_into_every_file(case, reason, tmp_path):
    make, codes = CASES[case]
    result = solve(make(*[] if reason is None else [dict.fromkeys(codes, reason)]))
    folder = result.save(tmp_path / "result")
    for name in ("state_space.npz", "state_space.mat"):
        assert load_state_space(folder / name).notes == result.model.notes
    for code, key in codes.items():
        (found,) = [d for d in result.doc.diagnostics if d.code == code]
        assert found.acknowledged == reason and found.path == (ARM if key is None else f"{ARM}.{key}")
        (note,) = [n for n in result.model.notes if n.startswith(code)]
        assert note.endswith(f"(acknowledged: {reason})") == (reason is not None)
        assert note in json.loads((folder / "summary.json").read_text(encoding="utf-8"))["warnings"]
        with zipfile.ZipFile(folder / "state_space.fmu") as unit:
            assert note[:60] in unit.read("modelDescription.xml").decode()


def test_an_output_that_cannot_move_and_an_input_that_moves_nothing(tmp_path):
    """Both ended in a bare ValueError about nan after the whole reduction (review of 2026-12-23)."""
    result = solve(document(interfaces=None, supports={"left": "fixed", "z0": "roller"},
                            inputs={"push": {**PUSH, "direction": [1, 0, 0]}, "lift": {"type": "traction", "boundary": "z0", "direction": [0, 0, 1]}},
                            outputs={"middle": {**MIDDLE, "direction": [1, 0, 0]}, "root": {**MIDDLE, "position": ["0 mm", "10 mm", "2.5 mm"]}}))
    found = [d for d in result.doc.diagnostics if d.severity == "warning"]
    assert [(d.code, d.path) for d in found] == [("W-NO-EFFECT", f"{ARM}.inputs.lift"), ("W-NO-EFFECT", f"{ARM}.outputs.root")]
    assert found[0].message.startswith("input lift: ") and found[1].message.startswith("output root: ")
    errors = np.asarray(result.model.estimated_relative_error)
    assert 0 < errors[0, 0] < 1e-4 and np.all(errors[1] == 0) and np.all(errors[:, 1] == 0)
    assert np.all(result.model.input_matrix[:, 1] == 0) and np.all(result.model.output_matrix[1] == 0)
    assert len(json.loads((result.save(tmp_path / "result") / "summary.json").read_text(encoding="utf-8"))["warnings"]) == 2


def test_an_undamped_model_is_checked_with_a_trial_damping(example):
    """Its resonances were not checked at all (review of 2026-12-23)."""
    result = solve(document(modal_damping_ratio=None))
    assert "trial_damping_ratio" not in example.summary() and result.summary()["trial_damping_ratio"] == 0.02
    assert np.all(result.model.damping_rate == 0) and result.model.notes == ()
    assert result.model.checked_frequency[0] == pytest.approx(result.model.natural_frequency[0], rel=1e-12)
    tree = strip(4000)
    del tree["physics"]["arm"]["modal_damping_ratio"]
    (found,) = [d for d in solve(tree).doc.diagnostics if d.code == "W-MODEL-ERROR"]
    assert "no damping; the estimate uses a trial damping ratio of 2%" in found.message


@pytest.mark.parametrize("reason", [None, "compared with a hand calculation"])
def test_strict_refuses_a_large_estimated_error_without_a_reason(reason, tmp_path, capsys):
    tree = strip(4000, None if reason is None else {"W-MODEL-ERROR": reason, "W-FREQUENCY-ROUNDING": reason})
    (tmp_path / "strip.json").write_text(json.dumps(tree), encoding="utf-8")
    code = main(["run", str(tmp_path / "strip.json"), "--strict", "-o", str(tmp_path / "result")])
    assert code == (3 if reason is None else 0)
    assert ("W-MODEL-ERROR" in capsys.readouterr().err) == (reason is None)


def test_an_error_that_is_no_number_is_refused(example):
    broken = replace(example.model, estimated_relative_error=np.where(np.eye(7), np.nan, 0.0))
    with pytest.raises(DocumentError, match="could not be estimated") as error:
        kind._engine_warnings(example.doc.copy(), "arm", [], broken)
    assert error.value.path == ARM


def test_a_clean_model_has_no_warning(example):
    assert example.model.notes == () and example.model.estimated_relative_error.max() < 1e-4


# ---- E8 -------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("limit", [100.0, 5000.0, pytest.param(30000.0, marks=pytest.mark.slow)])
def test_e8_the_asked_frequency_is_served_with_the_fewest_modes(limit, mesh):
    result = solve(document(frequency_limit=f"{limit} Hz"))
    print("E8", limit, result.mode_count, result.model.frequency_limit)
    assert result.model.frequency_limit >= limit
    if result.mode_count > 1:
        assert direct(mesh, result.mode_count - 1).frequency_limit < limit


def test_e8_the_cap_says_how_far_it_reached(monkeypatch):
    monkeypatch.setattr(kind, "MAXIMUM_MODES", 8)
    with pytest.raises(DocumentError, match=r"30000 Hz needs more than 8 modes; 8 serve up to \d+") as error:
        solve(document(frequency_limit="30 kHz"))
    assert (error.value.code, error.value.path) == ("E-DOMAIN", f"{ARM}.frequency_limit")
