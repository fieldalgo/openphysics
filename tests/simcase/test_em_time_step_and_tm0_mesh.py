# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-TIME-STEP`` of sine-driven em.transient_eddy3d and ``W-WAVELENGTH-MESH`` of em.tm0_axisymmetric. The registered judgements are
in docs/packages/simcase/em_transient_eddy3d.md and em_axisymmetric.md."""
import copy
import json
from pathlib import Path
import re
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.constants import epsilon_0, mu_0

from em_axisymmetric_documents import component, document, rect
from refsol import axisymmetric_tm0 as ref
from simcase import Document, cli, run
from simcase.em_tm0_axisymmetric import scattering_error

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def solved(data, code):
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == code]


# -- the time step ------------------------------------------------------------------------------------------

def rod(steps, scheme="bdf2", periods=3):
    """The rod in a solenoid of transient_eddy3d_rod_step, driven by a sine at which the rod is 0.7 skin depths thick."""
    data = example("transient_eddy3d_rod_step")
    entry = next(iter(data["physics"].values()))
    (coil,) = entry["coils"].values()
    entry.pop("backward_euler_steps", None)
    entry["time_integration"] = scheme
    coil["current"] = {"waveform": "sine", "amplitude": "10 A", "frequency": "2000 Hz", "phase": "0 deg"}
    data["study"] = {"type": "transient", "time": {"unit": "s", "values": np.linspace(0, periods / 2000, periods * steps + 1).tolist()}}
    return data


def last_period(result, steps):
    time = np.asarray(result.time)[-steps:]
    voltage = 2 / steps * np.sum(result.voltage[-steps:, 0] * np.exp(-2j * np.pi * 2000 * time))
    return result.joule_power[-steps:].mean(), voltage


@pytest.mark.parametrize("scheme, needed", [("bdf2", 23), ("backward_euler", 63)])
def test_long_steps_are_reported_and_the_advised_number_mends_it(scheme, needed):
    pytest.importorskip("meshloom")
    loss, voltage = last_period(solved(rod(160), "W-TIME-STEP")[0], 160)
    result, found = solved(rod(12, scheme), "W-TIME-STEP")
    off = lambda r, n: max(abs(last_period(r, n)[0] / loss - 1), abs(last_period(r, n)[1] / voltage - 1))  # noqa: E731
    assert off(result, 12) > 0.05 and len(found) == 1 and found[0].path == "study.time"
    assert re.search(r"Take (\d+) or more a period", found[0].message)[1] == str(needed)
    result, found = solved(rod(needed, scheme), "W-TIME-STEP")
    assert not found and off(result, needed) < 0.05


def test_a_voltage_through_a_resistance_needs_more_steps_with_backward_euler():
    """The current is off as well, and the loss in the rod follows its square: 63 steps leave it 0.05 off or more."""
    pytest.importorskip("meshloom")

    def driven(steps, scheme="backward_euler"):
        data = rod(steps, scheme)
        (coil,) = next(iter(data["physics"].values()))["coils"].values()
        coil["voltage"], coil["resistance"] = {**coil.pop("current"), "amplitude": "1 V", "phase": "90 deg"}, "0.5 mOhm"
        result, found = solved(data, "W-TIME-STEP")
        current = np.asarray(result.current_density)[-steps:]
        return np.einsum("ktd,ktd,t->", current, current, result.mesh.volumes()) / steps, found
    exact, _found = driven(160, "bdf2")
    coarse, found = driven(30)
    assert abs(coarse / exact - 1) > 0.1 and "Take 106 or more a period" in found[0].message
    assert driven(63)[1]
    fine, found = driven(106)
    assert not found and abs(fine / exact - 1) < 0.05
    assert not driven(23, "bdf2")[1]


@pytest.mark.parametrize("name", ["transient_eddy3d_coaxial_line_sine", "transient_eddy3d_rod_step"])
def test_shipped_transients_are_quiet(name):
    pytest.importorskip("meshloom")
    assert not solved(example(name), "W-TIME-STEP")[1]


# -- the mesh of a TM0 document -----------------------------------------------------------------------------

def step(size):
    """A line 0.2 to 0.5 mm for 2 mm, then 0.2 to 1.0 mm for 2 mm, at 150 GHz."""
    physics = {"type": "em.tm0_axisymmetric", "frequency": "150 GHz", "ports": ["bottom", "top"]}
    return document(physics, component((0.2, 1.0, 0.0, 4.0), [rect("face", 0.5, 0.0, 0.5, 2.0, None)], background="air"),
                    {"air": {}}, size)


def test_a_coarse_line_is_reported_and_the_advised_size_mends_it():
    exact = ref.coax_step(position=(2e-4, 5e-4, 1e-3), frequency=1.5e11, terms=100, length=(2e-3, 2e-3)).scattering_parameter
    off = lambda r: abs(r.scattering_parameter[0] - exact).max()  # noqa: E731
    result, found = solved(step("0.3 mm"), "W-WAVELENGTH-MESH")
    assert off(result) > 0.05 and len(found) == 1 and found[0].path == "mesh.element_size"
    size = float(re.search(r"try ([\d.e+-]+) m or less", found[0].message)[1])
    result, found = solved(step(f"{1e3 * size:.6g} mm"), "W-WAVELENGTH-MESH")
    assert not found and off(result) < 0.05
    assert not solved(example("tm0_coax_slab"), "W-WAVELENGTH-MESH")[1]


def test_the_estimate_is_the_functional_of_the_nodal_differences():
    """Two triangles of a square at r = 10 to 11 with H = 1 and 3: the averages are 1, 2, 2, 3. A second region has none."""
    nodes = np.array([[10, 0], [11, 0], [10, 1], [11, 1.0]])
    mesh = SimpleNamespace(nodes=nodes, triangles=np.array([[0, 1, 2], [1, 3, 2]]), regions=np.array([0, 0]), region_names=["a"])
    fields = SimpleNamespace(mesh=mesh, frequency=np.array([1e9]), ports=("p",), incident_power=np.ones((1, 1)),
                             magnetic_field=np.array([[[1.0, 3.0]]]) + 0j, electric_field=np.zeros((1, 1, 2, 2), complex))
    # the differences are (0, 1, 1) and (-1, 0, -1) at the corners: int e^2 dA = A (sum e^2 + (sum e)^2) / 12 = 0.25 each
    volume = 2 * np.pi * (31 / 3 + 32 / 3) * 0.5
    expected = 2 * np.pi * 1e9 / 4 * mu_0 * 2.0 * volume * (2 + 4) / 12
    assert scattering_error(fields, {"a": 1.0}, {"a": 2.0})[0, 0, 0] == pytest.approx(expected, rel=1e-12)
    fields.electric_field[0, 0, :, 0] = [1.0, 3.0]
    fields.magnetic_field[:] = 0.0
    assert scattering_error(fields, {"a": 3.0}, {"a": 2.0})[0, 0, 0] == pytest.approx(expected * 3 * epsilon_0 / (2 * mu_0))
    mesh.regions, mesh.region_names = np.array([0, 1]), ["a", "b"]
    assert scattering_error(fields, {"a": 1.0, "b": 1.0}, {"a": 1.0, "b": 1.0}).max() == 0.0


def test_strict_stops_on_it_and_accept_lets_it_pass(tmp_path, capsys):
    accepted = step("0.3 mm")
    next(iter(accepted["physics"].values()))["accept"] = {"W-WAVELENGTH-MESH": "a first look"}
    for name, data, status in (("coarse", step("0.3 mm"), 3), ("accepted", accepted, 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        assert cli.main(["run", str(path), "-o", str(tmp_path / name), "--strict"]) == status
        assert ("W-WAVELENGTH-MESH" in capsys.readouterr().err) == (status == 3)
