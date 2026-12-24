# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SKIN-DEPTH`` of the 3D eddy-current documents, against the closed form of a round wire. The registered judgement on
random rods is in docs/packages/simcase/em_magnetic3d.md."""
import copy
import json
from pathlib import Path
import re
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.constants import mu_0
from scipy.special import jv

pytest.importorskip("meshloom")
from simcase import Document, cli, run  # noqa: E402
from simcase.skin_depth import loss_error, loss_weighted_ratio  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
SKIN = "W-SKIN-DEPTH"
RADIUS, HEIGHT, SIGMA = 1e-3, 0.5e-3, 5.8e7


def example(name, frequency=None):
    data = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    if frequency is not None:
        next(iter(data["physics"].values()))["frequency"] = f"{frequency!r} Hz"
    return data


def solved(data):
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == SKIN]


def resistance(frequency):
    k = np.sqrt(-2j * np.pi * frequency * mu_0 * SIGMA)
    return (HEIGHT * k * jv(0, k * RADIUS) / (2 * np.pi * RADIUS * SIGMA * jv(1, k * RADIUS))).real


def test_the_ratio_counts_elements_by_their_loss():
    """Two copies of the corner tetrahedron, sides 1 and sqrt 2: h^2 = 1.5. The second, ten times as large, has no loss."""
    corner = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1.0]])
    mesh = SimpleNamespace(nodes=np.vstack([corner, 10 * corner + 20]), tets=np.arange(8).reshape(2, 4), regions=np.array([0, 1]),
                           region_names=["wire", "core"])
    omega = 2.0 / (mu_0 * 3.0)                                               # delta = 1 with sigma mu_r = 3
    q, region, count, length = loss_weighted_ratio(mesh, np.array([3.0, 1.5]), np.array([1.0, 2.0]), omega, np.array([5.0, 0.0]))
    assert (q, region) == (pytest.approx(1.5), "wire") and length == pytest.approx(1.5 ** 0.5)
    assert count == pytest.approx(1 / 1.5 ** 0.5)
    q, region, *_ = loss_weighted_ratio(mesh, np.array([3.0, 1.5]), np.array([1.0, 2.0]), omega, np.array([1000.0, 1.0]))
    assert q == pytest.approx((1.5 + 150.0) / 2) and region == "core"        # its volume is 1000 times the other's
    assert loss_weighted_ratio(mesh, np.zeros(2), np.ones(2), omega, np.zeros(2))[0] == 0.0


def test_a_coarse_wire_is_reported_and_the_advised_size_mends_it():
    frequency = 1.5e5                                                        # the radius is 5.9 skin depths
    data = example("eddy_current_coaxial_line", frequency)
    result, found = solved(data)
    off = lambda r: r.resistance_inductance()[0][0, 0] / resistance(frequency) - 1  # noqa: E731
    assert off(result) > 0.05 and len(found) == 1
    assert found[0].path == "mesh.element_size" and "region 'rod'" in found[0].message
    size = float(re.search(r"Try elements of ([\d.e+-]+) m", found[0].message)[1])
    rod = next(f for f in next(iter(data["geometry"]["components"].values()))["features"] if f["id"] == "rod")
    rod["element_size"] = f"{1e3 * size:.6g} mm"
    result, found = solved(data)
    assert not found and abs(off(result)) < 0.05


def ball(size, permeability=1.0, frequency="2000 Hz"):
    """A copper sphere of 1 mm in a solenoid, at 2 kHz: the skin depth is 1.5 mm for mu_r = 1."""
    round_ = lambda name, kind, r, z, material, **more: {"id": name, "name": name, "type": kind, "cx": 0, "cy": 0, "r": r,  # noqa: E731
                                                         "material": material, **z, **more}
    wall = {"type": "box", "id": "air", "name": "air", "xmin": -3.4, "xmax": 3.4, "ymin": -3.4, "ymax": 3.4, "zmin": -2.2, "zmax": 2.2,
            "material": "air"}
    ends = {"zmin": -1.4, "zmax": 1.4}
    return {"openphysics": "0.3", "name": "ball", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "domain": {k: v for k, v in wall.items() if k[1:] in ("min", "max")},
        "background": {"material": None}, "features": [
            wall, round_("winding", "cylinder", 2.4, ends, "air", element_size="0.5 mm"), round_("gap", "cylinder", 1.8, ends, "air"),
            round_("ball", "sphere", 1.0, {"cz": 0}, "metal", element_size=size)]}}},
        "materials": {"air": {}, "metal": {"electrical_conductivity": f"{SIGMA!r} S/m", "relative_permeability": permeability}},
        "physics": {"p": {"type": "em.eddy_current3d", "frequency": frequency, "coils": {"s": {
            "type": "solenoid", "center": ["0 mm", "0 mm"], "inner_radius": "1.8 mm", "outer_radius": "2.4 mm", "zmin": "-1.4 mm",
            "zmax": "1.4 mm", "turns": 3, "current": "10 A"}}}},
        "mesh": {"element_size": "0.7 mm"}, "results": {"save_fields": False, "plots": False}}


def test_a_coarse_iron_ball_is_reported_though_its_skin_is_deep():
    """At 100 Hz and mu_r = 30 the ball is 0.8 skin depths in radius: its elements are short against that, but not for its field."""
    data = lambda size: ball(size, 30.0, "100 Hz")  # noqa: E731
    fine = solved(data("0.16 mm"))[0].resistance_inductance()[0][0, 0]
    result, found = solved(data("1 mm"))
    inputs = result.inputs
    off = result.resistance_inductance()[0][0, 0] / fine - 1
    said = loss_error(result.eddy_current, inputs.currents, inputs.electrical_conductivity, inputs.relative_permeability)
    assert off < -0.1 and len(found) == 1 and "the shape of the conductor" in found[0].message
    assert said > 0.05 and said / -off < 2.0


def test_the_volume_of_a_ball_is_left_to_its_own_warning():
    """A copper ball turns with its field exactly: only its volume is wrong, which W-CURVED-VOLUME says. galerkin's own note, of the
    cells on the surface alone, stays."""
    result, found = solved(ball("1 mm"))
    assert not [d for d in found if "carries its loss" in d.message] and "W-CURVED-VOLUME" in {d.code for d in result.doc.diagnostics}


def test_a_size_over_the_limit_of_elements_is_not_given():
    from simcase.skin_depth import warn_skin_depth
    result, _found = solved(ball("1 mm"))
    inputs, doc = result.inputs, Document.from_dict(ball("1 mm"))
    for limit, words in ((600_000, "Try elements of"), (result.mesh.num_tets + 1, "em.eddy_current_axisymmetric")):
        doc = Document.from_dict(ball("1 mm"))
        doc.si["mesh"]["element_count_limit"] = limit
        warn_skin_depth(doc, result.mesh, inputs.electrical_conductivity, inputs.relative_permeability, 4000 * np.pi,
                        result.loss_density, 0.5)
        message, = [d.message for d in doc.diagnostics if d.code == SKIN]
        assert words in message


def test_the_impedance_error_is_quadratic_and_zero_for_a_uniform_field():
    """A uniform B has no jumps; twice the current has four times the error; E is counted in metal alone."""
    from galerkin.eddy_current3d import impedance_error
    result, _found = solved(example("eddy_current_coaxial_line"))
    eddy, inputs = result.eddy_current, result.inputs
    sigma, mu_r = inputs.electrical_conductivity, inputs.relative_permeability
    one, two = (np.array(impedance_error(eddy, np.array([k]), sigma, mu_r)) for k in (1.0, 2.0))
    assert two == pytest.approx(4 * one, rel=1e-12) and np.all(np.abs(one) > 0)
    even = SimpleNamespace(space=eddy.space, mesh=eddy.mesh, angular_frequency=eddy.angular_frequency,
                           magnetic_flux_density=np.ones_like(eddy.magnetic_flux_density), electric_field=0 * eddy.electric_field)
    assert np.abs(impedance_error(even, np.array([1.0]), sigma, mu_r)).max() < 1e-20 * abs(1 / mu_0)


@pytest.mark.parametrize("name", ["eddy_current_coaxial_line", "induction_rod_in_solenoid", "transient_eddy3d_rod_step"])
def test_shipped_examples_are_quiet(name):
    assert not solved(example(name))[1]


def test_the_other_kinds_at_a_high_frequency():
    assert solved(example("induction_rod_in_solenoid", 3e5))[1]
    data = example("transient_eddy3d_coaxial_line_sine")
    (entry,) = data["physics"].values()
    (drive,) = [c["current"] for c in entry["conductors"].values()]
    factor = 3e5 / float(drive["frequency"].split()[0])
    drive["frequency"] = "300000 Hz"
    times = data["study"]["time"]
    times["values"] = [v / factor for v in times["values"]][:21]
    assert solved(data)[1]


def test_strict_stops_on_it_and_accept_lets_it_pass(tmp_path, capsys):
    coarse, accepted = (example("eddy_current_coaxial_line", 1.5e5) for _ in range(2))
    next(iter(accepted["physics"].values()))["accept"] = {SKIN: "a first look"}
    for name, data, status in (("coarse", coarse, 3), ("accepted", accepted, 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        assert cli.main(["run", str(path), "-o", str(tmp_path / name), "--strict"]) == status
        assert (SKIN in capsys.readouterr().err) == (status == 3)
