# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The guided engine examples (docs/gallery.md, "Guided examples") run with --quick, draw their picture
and stay physically plausible. The bounds guard against a broken example; they are not acceptance gates."""
from pathlib import Path
import runpy

from PIL import Image
import pytest

ROOT = Path(__file__).resolve().parents[2]


def quick(name, tmp_path, folder="galerkin", options=("--quick",)):
    picture = tmp_path / f"{name}.png"
    module = runpy.run_path(str(ROOT / "examples" / folder / f"{name}.py"))
    results = module["main"]([*options, "--output", str(picture)])
    with Image.open(picture) as image:
        assert image.format == "PNG" and min(image.size) > 300
    return results


def test_chip_cooling_channel(tmp_path):
    (values,) = quick("chip_cooling_channel", tmp_path)
    assert values["pressure_drop"] == pytest.approx(12 * 1.8e-5 * 0.5 * 0.060 / 0.008**2, rel=1e-8)
    assert values["chip_temperature_rise"] == pytest.approx(27.31, rel=0.01)  # the finest mesh of the guide
    assert 9.9 < values["outlet_heat_rate_per_depth"] < 10.0


def test_induction_heated_rod(tmp_path):
    (values,) = quick("induction_heated_rod", tmp_path)
    assert values["outward_heat_rate"] == pytest.approx(values["joule_power"], rel=1e-9)
    assert values["joule_power"] == pytest.approx(110.9, rel=0.02)  # the finest mesh of the guide
    assert values["maximum_temperature"] - 300 == pytest.approx(541.6, rel=0.01)


def test_cantilever_layout_quick_run_is_marked_unconverged(tmp_path, capsys):
    (values,) = quick("cantilever_layout", tmp_path)
    assert not values["converged"] and "NOT CONVERGED" in capsys.readouterr().out
    assert values["volume_fraction"] == pytest.approx(0.4, abs=1e-6)
    assert values["final_compliance"] < 0.5 * values["initial_compliance"]


def test_magnet_motor_torque(tmp_path):
    (values,) = quick("magnet_motor_torque", tmp_path)
    assert values["maximum_torque"] == pytest.approx(0.2272, rel=0.01)  # the finest mesh of the guide
    assert values["difference"] < 0.01  # against the slope of the flux linkage
    assert values["cogging_torque"] < 1e-9


def test_muffler_transmission_loss(tmp_path):
    values = quick("muffler_transmission_loss", tmp_path)
    assert abs(values["difference"]).max() < 0.5  # dB, all three frequencies are well below the first cross mode
    assert values["transmission_loss"][1] < 0.2  # a chamber half a wave long lets the sound pass


def test_freezing_front(tmp_path):
    (values,) = quick("freezing_front", tmp_path)
    assert abs(values["relative_front_error"]) < 0.005
    assert values["maximum_temperature_error"] < 0.5  # K, of a 15 K range


def test_roller_contact(tmp_path):
    (values,) = quick("roller_contact", tmp_path)
    assert values["force_per_depth"] == pytest.approx(238.0e3, rel=0.03)  # the finest mesh of the guide
    assert values["support_force_per_depth"] == pytest.approx(values["force_per_depth"], rel=1e-8)
    assert values["peak_pressure"] == pytest.approx(values["hertz_peak"], rel=0.05)


def test_coupled_traces(tmp_path):
    values = quick("coupled_traces", tmp_path)
    (level,) = values["levels"]
    assert level["self"] == pytest.approx(122.1e-12, rel=0.05)  # the finest mesh of the guide
    assert level["mutual"] > 0 and level["to_ground"] > 0
    assert values["coupling"][1] < 0.5 * values["coupling"][0]


def test_shaft_spin_up(tmp_path):
    (values,) = quick("shaft_spin_up", tmp_path)
    early, _, late = values["errors"]  # shares of the shaft's speed
    assert early < 0.08 and late < 0.02


def test_soft_strip_bending(tmp_path):
    (values,) = quick("soft_strip_bending", tmp_path)
    assert values["tip_drop"][-1] == pytest.approx(values["beam_tip_drop"], rel=0.02)
    assert values["linear_tip_drop"] > 0.100  # linear theory drops the tip by more than the strip's length
    assert values["support_force"] == pytest.approx(0.075, rel=1e-6)


def test_heated_strip_modes(tmp_path):
    (values,) = quick("heated_strip_modes", tmp_path)
    assert values["buckled"] == 0  # every temperature lies below buckling
    assert values["frequency"] == pytest.approx(values["beam"], rel=0.05)
    assert values["buckling_warming"] == pytest.approx(27.42, rel=0.04)  # the thin beam


def test_spinning_blade(tmp_path):
    (values,) = quick("spinning_blade", tmp_path)
    assert values["frequency"][:, 0] == pytest.approx(values["beam"], rel=0.03)
    assert values["crossing"][2] == pytest.approx(53.1, rel=0.03)  # turns/s, the finest mesh of the guide
    assert values["growth"] < 1e-3


def test_beam_pull_in(tmp_path):
    (values,) = quick("beam_pull_in", tmp_path)
    assert values["pull_in_voltage"] == pytest.approx(135.5, rel=0.01)  # the finest mesh of the guide
    assert values["usable_voltage"] == pytest.approx(values["pull_in_voltage"], rel=1e-9)


def test_beam_pull_in_mesh_follows_the_gap(monkeypatch):
    """The beam keeps its thickness when a reader changes GAP: its surface must stay a mesh line."""
    monkeypatch.syspath_prepend(str(ROOT / "examples" / "galerkin"))
    import beam_pull_in as example
    monkeypatch.setattr(example, "GAP", 0.5e-6)
    mesh = example.beam_mesh(0)
    beam = mesh.areas()[mesh.regions == mesh.region_names.index("solid")].sum()
    assert beam == pytest.approx(example.LENGTH * example.THICKNESS, rel=1e-12)


def test_graded_rod_lens(tmp_path):
    (values,) = quick("graded_rod_lens", tmp_path)
    assert values["lost"] == 0
    assert values["largest_error"] < 5e-6  # m, of a focus 0.6 to 0.8 mm behind the rod


def test_chip_stack(tmp_path):
    values = quick("chip_stack", tmp_path, "simcase", options=())
    assert values["by_hand"][-1] == pytest.approx(348.5897, abs=1e-3)
    assert values["hottest"] == pytest.approx(348.63, abs=0.01)
    assert values["summary"]["outward_convective_heat_rate"]["value"] == pytest.approx(20.0, rel=1e-9)
    assert not [d for d in values["summary"]["diagnostics"] if d["code"].startswith("W-")]


def test_elastic_arm(tmp_path):
    values = quick("elastic_arm", tmp_path, "simcase", options=())
    assert values["theory"] == pytest.approx(103.648e-6, rel=1e-6)
    assert values["tip"] == pytest.approx(99.5e-6, rel=5e-3)               # 4 % below beam theory, as the guide says
    assert values["stress"] == pytest.approx(22.3e6, rel=0.01)
    assert values["support"] == pytest.approx([0.0, 0.0, 40.0], abs=1e-6) and values["warnings"] == []


def test_chip_warmup(tmp_path):
    values = quick("chip_warmup", tmp_path, "simcase", options=())
    assert values["table"][5.0] == pytest.approx((334.61, 343.09, 335.57, 344.16), abs=0.01)
    assert values["table"][12.0] == pytest.approx((339.65, 348.31, 339.80, 348.39), abs=0.01)
    assert values["warnings"] == [] and values["even_warnings"] == ["W-TIME-STEP"]


def test_bimetal_strip(tmp_path):
    values = quick("bimetal_strip", tmp_path, "simcase", options=())
    assert values["theory"] == pytest.approx(203.636e-6, rel=1e-5)
    assert values["tip"] == pytest.approx(211.1e-6, rel=2e-3)               # above it, as the guide explains
    assert values["stress"] == pytest.approx([-8.0e6, 17.6e6, -18.9e6, -3.8e6], abs=0.1e6)
    assert values["stress"] == pytest.approx(values["wide"], abs=1.2e6) and values["warnings"] == []


def test_arm_modes(tmp_path):
    values = quick("arm_modes", tmp_path, "simcase", options=())
    assert values["kinds"] == ["sideways", "up and down", "sideways", "twist", "up and down", "sideways"]
    assert values["frequency"] == pytest.approx([512.0, 1263.5, 3172.3, 6448.3, 7411.1, 8733.0], rel=1e-3)
    assert values["theory"] == pytest.approx([509.6, 1274.0, 3193.7, 6280.1, 7984.3, 8942.5], rel=1e-4)
    assert values["warnings"] == []


def test_current_strip(tmp_path):
    values = quick("current_strip", tmp_path, "simcase", options=())
    assert values["current"] == pytest.approx(232.0, rel=1e-9) and values["power"] == pytest.approx(9.28, rel=1e-9)
    assert values["by_hand"] == pytest.approx(329.7436, abs=1e-3) and values["steady"] == pytest.approx(329.75, abs=0.01)
    assert values["table"][10.0] == pytest.approx((319.22, 319.68), abs=0.01)
    assert values["table"][60.0] == pytest.approx((301.32, 301.04), abs=0.01) and values["warnings"] == []


def test_damp_strip(tmp_path):
    values = quick("damp_strip", tmp_path, "simcase", options=())
    run, hand = zip(*values["uptake"][1:])
    assert run == pytest.approx([0.335, 0.655, 0.817, 0.959, 0.998], abs=1e-3) and run == pytest.approx(hand, abs=4e-3)
    run, hand = zip(*values["tip"])
    assert run == pytest.approx([10.96e-6, 12.68e-6], rel=3e-3) and hand == pytest.approx([10.55e-6, 12.19e-6], rel=1e-3)
    assert values["warnings"] == []


def test_via_cell(tmp_path):
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    values = quick("via_cell", tmp_path, "simcase", options=())
    assert values["by_hand"][0.3] == pytest.approx((0.3456, 27.846), rel=1e-3)
    for diameter, (across, along) in {0.3: (0.348, 27.32), 0.6: (0.540, 109.54)}.items():
        assert values["found"][diameter] == pytest.approx((across, along), rel=5e-3)
    assert values["warnings"] == []


def test_busbar_losses(tmp_path):
    values = quick("busbar_losses", tmp_path, "simcase")
    assert values["ratio"][0] == pytest.approx(1.0, abs=1e-3)                     # 50 Hz: a direct current's loss
    assert values["ratio"][2] == pytest.approx(1.233, rel=0.01)                   # 2 kHz, the fine mesh of the guide
    assert values["ratio"][-1] == pytest.approx(3.600, rel=0.03) and values["warnings"] == []


def test_charging_insulation(tmp_path):
    values = quick("charging_insulation", tmp_path, "simcase", options=())
    assert values["relaxation_time"] == pytest.approx(18.85e-3, rel=1e-3)
    assert values["board_voltage"][[0, -1]] == pytest.approx([333.3, 966.7], abs=0.1)
    assert values["difference"] < 0.5                                             # V, against the formula
