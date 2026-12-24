# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``piezoelectric.modes3d``: resonance (terminal shorted) and antiresonance (terminal open) frequencies of a
piezoelectric 3d component, and the effective coupling of each index pair.

The type connects a document to ``galerkin.piezoelectric3d.solve_piezoelectric_modes_3d``, whose physics its own tests
check. Checks registered before the implementation (2026-12-20):

- I1: the example through ``simcase.run`` against two direct engine calls built by this test (P1 and P2): SHA-256 of
  every array equal; also on the ``mesh3d_from_arrays`` read-back. I2: mm against m within 1e-10.
- TM1, TM2: the thickness mode of a laterally rolled column against f_a = v^D / (2t), the k_t relation for f_r and
  k_t^2 = e33^2 / (c33^D eps33^S), all written here; convergence orders P2 >= 3.5, P1 >= 1.8.
- LE33, LE31 (model-tolerance checks: 1D slender-bar limits, looser bounds): f_a or f_r within 1 % and k33 within 2 %,
  k31 within 3 % of the static coupling.
- PA: the pairing rule on constructed shapes and the summary's words; RF: refusals before any solve; RE: the engine's
  mode-count refusal mapped; SE: explain; S: the saved files.
"""
import copy
import functools
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import epsilon_0
from scipy.optimize import brentq

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.piezoelectric3d  # noqa: E402
from galerkin.piezoelectric3d import solve_piezoelectric_modes_3d  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_piezoelectric_modes3d,  # noqa: E402
                     mesh3d_from_arrays, mesh3d_to_arrays, run, solve_piezoelectric_modes3d)
from simcase.piezoelectric_dynamic3d import AMBIGUOUS, PAIRED, RIGID, pair_modes  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EXAMPLE = ROOT / "examples" / "simcase" / "piezo_thickness_resonator.json"
RHO = 7500.0
C = np.array([139, 77.8, 74.3, 0, 0, 0, 77.8, 139, 74.3, 0, 0, 0, 74.3, 74.3, 115, 0, 0, 0, 0, 0, 0, 25.6, 0, 0, 0, 0,
              0, 0, 25.6, 0, 0, 0, 0, 0, 0, 30.6], dtype=float).reshape(6, 6) * 1e9
E = np.array([0, 0, 0, 0, 12.7, 0, 0, 0, 0, 12.7, 0, 0, -5.2, -5.2, 15.1, 0, 0, 0], dtype=float).reshape(3, 6)
EPS_R = np.diag([730.0, 730.0, 635.0])
T = 1e-3


def resonator(**physics):
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    entry = data["physics"]["thickness"]
    for key, value in physics.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def sized(data, h_mm, order):
    data["mesh"]["element_size"] = f"{h_mm!r} mm"
    data["physics"]["thickness"]["element_order"] = order
    return data


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(np.asarray(a, dtype=float))
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def _modes_sha(r):
    return _sha(r.dof_coordinates, r.frequency, r.mass_normalized_displacement, r.mass_normalized_electric_potential,
                r.relative_residual, *[r.electrode_potential[k] for k in sorted(r.electrode_potential)])


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value


@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.piezoelectric3d, "solve_piezoelectric_modes_3d", boom)


@pytest.fixture(scope="module")
def example():
    return run(Document.from_dict(resonator()), verbose=False)


# ----------------------------------------------------------------------------- closed forms (written here)

def thickness_closed_form(t=T):
    eps33 = EPS_R[2, 2] * epsilon_0
    c33d = C[2, 2] + E[2, 2] ** 2 / eps33
    fa = math.sqrt(c33d / RHO) / (2 * t)
    kt2 = E[2, 2] ** 2 / (c33d * eps33)
    def relation(fr):
        return math.pi / 2 * fr / fa * math.tan(math.pi / 2 * (fa - fr) / fa) - kt2
    fr = brentq(relation, 0.5 * fa, fa * (1 - 1e-15), xtol=1e-300, rtol=4 * np.finfo(float).eps, maxiter=500)
    return fr, fa, math.sqrt(kt2)


def kt_from(fr, fa):
    return math.sqrt(math.pi / 2 * fr / fa * math.tan(math.pi / 2 * (fa - fr) / fa))


def compliance_form():
    """s^E, d and eps^T (absolute) from the e-form constants."""
    s = np.linalg.inv(C)
    d = E @ s
    eps_s = EPS_R * epsilon_0
    return s, d, eps_s + d @ E.T


# ----------------------------------------------------------------------------- I1, I2

def direct_calls(data):
    mesh = build_thermal3d_mesh(data)
    order = data["physics"]["thickness"].get("element_order", 1)
    regions = list(mesh.region_names)
    base = dict(elasticity_tensor={r: C for r in regions}, piezoelectric_stress_coefficient={r: E for r in regions},
                relative_permittivity={r: EPS_R for r in regions}, mass_density={r: RHO for r in regions},
                prescribed_displacement={"left": (0.0, None, None), "right": (0.0, None, None),
                                         "bottom": (None, 0.0, None), "top": (None, 0.0, None)},
                mode_count=2, element_order=order)
    short = solve_piezoelectric_modes_3d(mesh, electrodes={"z0": ("z0", 0.0), "z1": ("z1", 0.0)}, **base)
    open_ = solve_piezoelectric_modes_3d(mesh, electrodes={"z0": ("z0", 0.0), "z1": ("z1", None)}, **base)
    return mesh, short, open_


@pytest.mark.parametrize("order", [1, 2])
def test_i1_the_example_equals_two_direct_engine_calls_bit_for_bit(order, example):
    data = resonator(element_order=order)
    result = example if order == 2 else run(Document.from_dict(data), verbose=False)
    mesh, short, open_ = direct_calls(data)
    assert _modes_sha(result.short) == _modes_sha(short) and _modes_sha(result.open) == _modes_sha(open_)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    again = solve_piezoelectric_modes3d(Document.from_dict(data), back, verbose=False)
    assert _modes_sha(again.short) == _modes_sha(short) and _modes_sha(again.open) == _modes_sha(open_)


def in_metres(data):
    comp = data["geometry"]["components"]["column"]
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    comp["features"][0]["layers"][0]["thickness"] /= 1000
    data["mesh"]["element_size"] = "0.0000625 m"
    return data


def test_i2_the_same_body_in_metres_gives_the_same_frequencies(example):
    metres = run(Document.from_dict(in_metres(resonator())), verbose=False)
    for a, b in ((metres.resonant_frequency, example.resonant_frequency),
                 (metres.antiresonant_frequency, example.antiresonant_frequency)):
        assert np.max(np.abs(a - b)) <= 1e-10 * np.max(np.abs(b))
    assert abs(metres.coupling_squared[1] - example.coupling_squared[1]) <= 1e-10 * example.coupling_squared[1]


# ----------------------------------------------------------------------------- TM1, TM2

@functools.lru_cache(maxsize=None)
def thickness_errors(h_mm, order):
    result = run(Document.from_dict(sized(resonator(), h_mm, order)), verbose=False)
    fr, fa, kt = thickness_closed_form()
    assert result.status.tolist() == [RIGID, PAIRED]
    got_r, got_a = float(result.resonant_frequency[1]), float(result.antiresonant_frequency[1])
    return result, abs(got_r - fr) / fr, abs(got_a - fa) / fa


def test_tm1_the_ten_node_thickness_mode_matches_the_closed_form():
    result, err_r, err_a = thickness_errors(0.0625, 2)
    fr, fa, kt = thickness_closed_form()
    assert err_r <= 1e-6 and err_a <= 1e-6, (err_r, err_a)
    keff = math.sqrt(1 - (fr / fa) ** 2)
    assert abs(math.sqrt(result.coupling_squared[1]) - keff) <= 1e-5 * keff
    got = kt_from(float(result.resonant_frequency[1]), float(result.antiresonant_frequency[1]))
    assert abs(got - kt) <= 1e-5 * kt, (got, kt)


def test_tm1_the_linear_thickness_mode_is_within_1e_3():
    _result, err_r, err_a = thickness_errors(1 / 64, 1)
    assert err_r <= 1e-3 and err_a <= 1e-3, (err_r, err_a)


@pytest.mark.parametrize("order,sizes,minimum", [(2, (0.25, 0.125, 0.0625), 3.5), (1, (1 / 16, 1 / 32, 1 / 64), 1.8)])
def test_tm2_the_thickness_mode_converges_at_the_expected_order(order, sizes, minimum):
    errors = [thickness_errors(h, order)[1:] for h in sizes]
    for k in range(2):                                   # resonance, antiresonance
        e = [row[k] for row in errors]
        assert e[0] > e[1] > e[2], e
        assert math.log(e[1] / e[2]) / math.log(2) >= minimum, e


# ----------------------------------------------------------------------------- LE33, LE31 (model-tolerance checks)

def bar(length_axis):
    data = resonator(mode_count=4 if length_axis == "z" else 14, element_order=2,
                     supports={"left": "roller", "bottom": "roller"})
    comp = data["geometry"]["components"]["column"]
    if length_axis == "z":                               # a quarter of a 2 x 2 x 10 mm bar (symmetry rollers), end electrodes
        comp["domain"] = {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 10}
        comp["features"][0]["layers"][0]["thickness"] = 10
        data["mesh"]["element_size"] = "0.5 mm"
    else:                                                # a quarter of a 20 x 2 x 0.5 mm bar (symmetry rollers), electrodes on the z faces
        comp["domain"] = {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 0.5}
        comp["features"][0]["layers"][0]["thickness"] = 0.5
        data["mesh"]["element_size"] = "0.25 mm"
    return data


def length_mode(result, axis):
    shapes = np.asarray(result.short.mass_normalized_displacement)
    share = (shapes[:, :, axis] ** 2).sum(axis=1) / np.maximum((shapes ** 2).sum(axis=(1, 2)), 1e-300)
    candidates = [k for k in range(len(share)) if result.status[k] != RIGID and share[k] > 0.8]
    assert candidates, share
    return candidates[0]


def test_le33_the_length_mode_of_an_end_electroded_bar():
    result = run(Document.from_dict(bar("z")), verbose=False)
    k = length_mode(result, 2)
    assert result.status[k] == PAIRED
    s, d, eps_t = compliance_form()
    s33d = s[2, 2] - d[2, 2] ** 2 / eps_t[2, 2]
    fa = 1 / (2 * 0.010 * math.sqrt(RHO * s33d))
    k33 = math.sqrt(d[2, 2] ** 2 / (s[2, 2] * eps_t[2, 2]))
    got_k = kt_from(float(result.resonant_frequency[k]), float(result.antiresonant_frequency[k]))
    assert abs(float(result.antiresonant_frequency[k]) - fa) <= 0.01 * fa
    assert abs(got_k - k33) <= 0.02 * k33, (got_k, k33)


def test_le31_the_length_mode_of_a_bar_electroded_on_its_faces():
    result = run(Document.from_dict(bar("x")), verbose=False)
    k = length_mode(result, 0)
    assert result.status[k] == PAIRED
    s, d, eps_t = compliance_form()
    fr = 1 / (2 * 0.020 * math.sqrt(RHO * s[0, 0]))
    k31 = math.sqrt(d[2, 0] ** 2 / (s[0, 0] * eps_t[2, 2]))
    f_r, f_a = float(result.resonant_frequency[k]), float(result.antiresonant_frequency[k])
    ratio = math.pi / 2 * f_a / f_r * math.tan(math.pi / 2 * (f_a - f_r) / f_r)
    got_k = math.sqrt(ratio / (1 + ratio))
    assert abs(f_r - fr) <= 0.01 * fr
    assert abs(got_k - k31) <= 0.03 * k31, (got_k, k31)


# ----------------------------------------------------------------------------- PA

def test_pa_the_pairing_rule_on_constructed_shapes():
    rng = np.random.default_rng(0)
    a, b, c = np.linalg.qr(rng.standard_normal((15, 3)))[0].T
    shapes = np.stack([a, b, c])
    mac, status, k2, partner, _ = pair_modes(shapes, shapes, [0.0, 2.0, 3.0], [0.0, 2.5, 3.2])
    assert status.tolist() == [RIGID, PAIRED, PAIRED] and np.allclose(mac, 1.0, rtol=0, atol=1e-15) and partner.tolist() == [0, 1, 2]
    assert abs(k2[1] - (1 - 0.8 ** 2)) <= 1e-15 and k2[0] == 0
    # The first mode rises past the two others when the terminal opens.
    mac, status, k2, partner, _ = pair_modes(shapes, np.stack([b, c, a]), [1.0, 1.1, 1.2], [1.1, 1.2, 1.3])
    assert partner.tolist() == [2, 0, 1] and status.tolist() == [PAIRED]*3 and np.allclose(k2, [1 - 1/1.69, 0, 0], atol=1e-15)
    # A shape that no open-circuit mode has, and one whose only partner is lower than it.
    d = np.linalg.qr(np.column_stack([a, b, c, rng.standard_normal(15)]))[0][:, 3]
    _, status, k2, _, _ = pair_modes(shapes, np.stack([b, c, d]), [1.0, 1.1, 1.2], [1.1, 1.2, 1.3])
    assert status.tolist() == [AMBIGUOUS, PAIRED, PAIRED] and k2[0] == 0
    assert pair_modes(shapes[:1], shapes[:1], [2.0], [1.9])[1].tolist() == [AMBIGUOUS]


def test_pa_modes_of_one_frequency_are_taken_together():
    """Any rotation of the two shapes is as good; a third, coupled mode keeps its own partner."""
    a, b, c = np.linalg.qr(np.random.default_rng(1).standard_normal((15, 3)))[0].T
    turned = np.stack([(a + b)/np.sqrt(2), (a - b)/np.sqrt(2), c])
    mac, status, k2, _, _ = pair_modes(np.stack([a, b, c]), turned, [1.0, 1.0, 1.5], [1.0, 1.0, 1.8])
    assert status.tolist() == [PAIRED]*3 and np.allclose(mac, 1.0, atol=1e-12) and np.allclose(k2, [0, 0, 1 - (1.5/1.8)**2], atol=1e-12)
    # With a coupled mode of another frequency they stay apart.
    assert pair_modes(np.stack([a, b, c]), turned, [1.0, 1.0, 1.5], [1.0, 1.1, 1.8])[1].tolist() == [AMBIGUOUS, AMBIGUOUS, PAIRED]


def _disc(mode_count, diameter=10.0, thickness=2.0, size=1.0):
    data = resonator(supports=None)
    radius = diameter/2
    data["geometry"]["components"] = {"disc": {
        "dimension": "3d", "length_unit": "mm", "domain": {"xmin": -1.2*radius, "xmax": 1.2*radius, "ymin": -1.2*radius, "ymax": 1.2*radius,
                                                           "zmin": 0, "zmax": thickness}, "background": {"material": None},
        "features": [{"name": "plate", "type": "cylinder", "cx": 0, "cy": 0, "r": radius, "zmin": 0, "zmax": thickness, "axis": "z",
                      "material": "pzt4"}]}}
    data["physics"]["thickness"].update(ground_electrodes=["plate.bottom"], terminal_electrode="plate.top", mode_count=mode_count)
    data["mesh"] = {"element_size": f"{size} mm"}
    return run(Document.from_dict(data), verbose=False)


def test_oq2_the_radial_mode_of_a_disc_finds_its_partner():
    """It passes two modes when the terminal opens; paired by order it had no coupling factor."""
    result = _disc(24)
    [radial] = np.flatnonzero(result.coupling_squared > 0.05)
    assert result.resonant_frequency[radial] == pytest.approx(225.65e3, rel=1e-3) and result.partner[radial] == radial + 2
    assert result.antiresonant_frequency[radial] == pytest.approx(263.5e3, rel=1e-3) and result.mac[radial] > 0.97
    assert not np.any(result.status == AMBIGUOUS)
    few = _disc(20)
    assert few.status[19] == AMBIGUOUS and few.summary()["modes"][19]["reason"].endswith("raise mode_count")
    assert any("20: f_r" in line and "raise mode_count" in line for line in few.log)


def test_a_mode_without_a_partner_says_the_right_cause():
    """A thick disc: modes that a coupled one pushed down, a mode that mixes with others, and no advice to raise mode_count for either."""
    result = _disc(40, thickness=5.0, size=1.2)
    reasons = {k: result.unpaired_reason(k) for k in np.flatnonzero(result.status == AMBIGUOUS)}
    lower = [k for k in reasons if result.mac[k] > 0.9]
    assert lower and all("% below it" in reasons[k] and result.antiresonant_frequency[k] < result.resonant_frequency[k] for k in lower)
    mixed = [k for k in reasons if k not in lower]
    assert mixed and all("mixes this mode with others" in reasons[k] and "raise" not in reasons[k] for k in mixed)


@pytest.mark.parametrize("count", [2, 6])
def test_a_rigid_motion_has_no_coupling_factor(count):
    """All modes are rigid, so the largest frequency is rounding as well: it gave k_eff up to 1.000 at 0 Hz."""
    result = _disc(count, size=1.2)
    assert result.status.tolist() == [RIGID]*count and not np.any(result.coupling_squared)
    assert all(m["electromechanical_coupling_factor"] is None and "raise mode_count" in m["reason"] for m in result.summary()["modes"])


def test_a_softly_held_body_has_no_rigid_motion():
    """A PZT block on a layer of 100 Pa: its six lowest modes, a few Hz, are real, because the clamped layer holds it. Free, they are rigid motions."""
    data = resonator()
    box = lambda name, z0, z1, material: {"name": name, "type": "box", "xmin": 0, "xmax": 5, "ymin": 0, "ymax": 5, "zmin": z0, "zmax": z1,      # noqa: E731
                                          "material": material}
    data["geometry"]["components"] = {"part": {"dimension": "3d", "length_unit": "mm", "background": {"material": None},
        "domain": {"xmin": 0, "xmax": 5, "ymin": 0, "ymax": 5, "zmin": -1, "zmax": 2}, "features": [box("layer", -1, 0, "soft"), box("block", 0, 2, "pzt4")]}}
    soft = np.diag([134.6]*3 + [38.5]*3)
    soft[:3, :3] += 57.7 - 57.7*np.eye(3)
    data["materials"]["soft"] = {"elasticity_tensor": {"unit": "Pa", "values": soft.ravel().tolist()}, "mass_density": "1000 kg/m^3",
                                 "piezoelectric_stress_coefficient": {"unit": "C/m^2", "values": [0]*18}, "relative_permittivity": {"values": [3, 0, 0, 0, 3, 0, 0, 0, 3]}}
    [entry] = data["physics"].values()
    entry.update(ground_electrodes=["block.x0"], terminal_electrode="block.x1", mode_count=3, element_order=1, supports={"layer.z0": "fixed"})
    data["mesh"] = {"element_size": "1 mm"}
    held = run(Document.from_dict(data), verbose=False)
    assert RIGID not in held.status and 1 < held.resonant_frequency[0] < 20
    entry["supports"] = {"layer.z0": "roller"}
    assert run(Document.from_dict(data), verbose=False).status[0] == RIGID


@pytest.mark.slow
def test_oq2_a_thin_disc_against_the_plane_stress_solution():
    """Radial mode of a thin disc: eta J0(eta) = (1 - s) J1(eta) shorted; ((1 - s) J1 - eta J0)/((1 + s) J1) = kp^2/(1 - kp^2) open."""
    from scipy.optimize import brentq
    from scipy.special import j0, j1
    material = resonator()["materials"]["pzt4"]
    c = 1e9*np.reshape(material["elasticity_tensor"]["values"], (6, 6))
    e = np.reshape(material["piezoelectric_stress_coefficient"]["values"], (3, 6))
    s = np.linalg.inv(c)
    d31, eps = (e @ s)[2, 0], material["relative_permittivity"]["values"][8]*8.8541878128e-12 + e[2] @ s @ e[2]
    ratio, planar = -s[0, 1]/s[0, 0], 2*d31**2/((s[0, 0] + s[0, 1])*eps)
    shorted = brentq(lambda x: x*j0(x) - (1 - ratio)*j1(x), 1.5, 2.4)
    opened = brentq(lambda x: ((1 - ratio)*j1(x) - x*j0(x))/((1 + ratio)*j1(x)) - planar/(1 - planar), shorted + 1e-9, 3.8)
    result = _disc(50, 15.0, 1.0, 1.2)
    [radial] = np.flatnonzero(result.coupling_squared > 0.05)
    exact = shorted/(np.pi*15e-3)/np.sqrt(7500*s[0, 0]*(1 - ratio**2))
    assert result.resonant_frequency[radial] == pytest.approx(exact, rel=0.02)
    assert np.sqrt(result.coupling_squared[radial]) == pytest.approx(np.sqrt(1 - (shorted/opened)**2), rel=0.02)


def test_pa_the_summary_reports_every_pair_with_its_mac(example):
    modes = example.summary()["modes"]
    assert [m["pairing"] for m in modes] == ["rigid-body mode", "paired"]
    assert modes[0]["electromechanical_coupling_factor"] is None and "rigid-body" in modes[0]["reason"]
    assert all(0 <= m["modal_assurance_criterion"] <= 1 for m in modes)
    assert modes[1]["electromechanical_coupling_factor"]["unit"] == "1"


# ----------------------------------------------------------------------------- RF, RE

REFUSED = [
    ("frequency", "1 MHz", "E-CONTRACT", "piezoelectric.harmonic3d"),
    ("electric_potential", {"z1": "1 V"}, "E-CONTRACT", "terminal_electrode"),
    ("traction", {"z1": ["0 Pa", "0 Pa", "1 Pa"]}, "E-CONTRACT", "no loads"),
    ("loss_factor", 0.01, "E-CONTRACT", "lossless"),
    ("mass_proportional_damping_coefficient", "1 1/s", "E-CONTRACT", "lossless"),
    ("prescribed_displacement", {"z0": ["0 m", "0 m", "0 m"]}, "E-CONTRACT", "supports"),
    ("mass_density", "7500 kg/m^3", "E-CONTRACT", "materials.<m>"),
    ("stress_free_temperature", "293 K", "E-CONTRACT", "no heat"),
]


@pytest.mark.parametrize("key,value,code,words", REFUSED, ids=[r[0] for r in REFUSED])
def test_keys_the_type_does_not_take_are_refused_by_name(key, value, code, words, no_solve):
    err = _refusal(lambda: Document.from_dict(resonator(**{key: value})))
    path = f"physics.thickness.{key}"
    assert (err.code, err.path) == (code, path)
    assert words in str(err) and str(err).count(path) == 1


VALIDATION = [
    ({"mode_count": 0}, "E-DOMAIN", "physics.thickness.mode_count"),
    ({"mode_count": 101}, "E-DOMAIN", "physics.thickness.mode_count"),
    ({"ground_electrodes": []}, "E-KEY-MISSING", "physics.thickness.ground_electrodes"),
    ({"terminal_electrode": None}, "E-KEY-MISSING", "physics.thickness.terminal_electrode"),
    ({"terminal_electrode": "z0"}, "E-CONTRACT", "physics.thickness.terminal_electrode"),
    ({"floating_electrodes": ["z1"]}, "E-CONTRACT", "physics.thickness.terminal_electrode"),
    ({"terminal_electrode": "inside"}, "E-SELECTION-UNKNOWN", "physics.thickness.terminal_electrode"),
    ({"ground_electrodes": ["z0", "z0"]}, "E-CONTRACT", "physics.thickness.ground_electrodes[1]"),
]


@pytest.mark.parametrize("physics,code,path", VALIDATION, ids=[str(i) for i in range(len(VALIDATION))])
def test_documents_out_of_contract_are_refused_before_the_solve(physics, code, path, no_solve):
    err = _refusal(lambda: Document.from_dict(resonator(**physics)).validate())
    assert (err.code, err.path) == (code, path)
    assert str(err).count(path) == 1


def test_a_material_without_mass_density_is_refused(no_solve):
    data = resonator()
    del data["materials"]["pzt4"]["mass_density"]
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert (err.code, err.path) == ("E-PROPERTY-MISSING", "materials.pzt4.mass_density")


def test_more_modes_than_free_components_is_e_domain_at_mode_count():
    data = resonator(mode_count=100, element_order=1)
    data["mesh"]["element_size"] = "1 mm"
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", "physics.thickness.mode_count")
    assert "mode_count must not exceed" in str(err)


# ----------------------------------------------------------------------------- SE, S

def test_explain_lists_the_inputs_with_their_si_values(tmp_path):
    path = tmp_path / "doc.json"
    path.write_text(json.dumps(resonator()), encoding="utf-8")
    out = subprocess.run([sys.executable, "-m", "simcase", "explain", str(path)], capture_output=True, text=True,
                         cwd=ROOT)
    assert out.returncode == 0, out.stderr
    text = out.stdout
    # explain lists quantities and enums (selection names are not rows): the mode count, the density in SI, the
    # element order and the default of the floating-electrode list
    for words in ("physics.thickness.mode_count: 2 = 2", "materials.pzt4.mass_density: 7500 kg/m^3 = 7500.0 kg/m^3",
                  "physics.thickness.element_order: 2", "physics.thickness.floating_electrodes: default []"):
        assert words in text, (words, text[:3000])


def test_the_saved_files(example, tmp_path):
    out = example.save(tmp_path / "out")
    summary = json.loads((Path(out) / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "piezoelectric.modes3d-result-v1"
    assert summary["field_layout"] == "piezoelectric-modes3d-p2-node-tet-regions-v1"
    assert summary["field_units"]["resonant_frequency"] == "Hz"
    assert summary["field_units"]["modal_assurance_criterion"] == "1"
    assert summary["pairing"] == {"rule": "shape", "mac_threshold": 0.9, "rigid_fraction": 1e-6}
    with np.load(Path(out) / "fields.npz") as z:
        assert z["resonant_frequency"].shape == (2,) and z["pairing_status"].tolist() == [RIGID, PAIRED]
        assert z["mass_normalized_displacement"].shape == (2, example.quadratic.num_nodes, 3)


def test_the_check_answers_as_run_and_refuses_other_types():
    data = resonator()
    mesh = build_thermal3d_mesh(data)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert check_piezoelectric_modes3d(data, back) is None
    other = copy.deepcopy(data)
    other["physics"]["thickness"] = {"type": "piezoelectric.static3d", "supports": {"z0": "fixed"},
                                     "electric_potential": {"z0": "0 V"}}
    del other["materials"]["pzt4"]["mass_density"]
    err = _refusal(lambda: check_piezoelectric_modes3d(other, back))
    assert err.code == "E-CONTRACT" and "piezoelectric.modes3d document" in str(err)


# ----------------------------------------------------------------------------- post hoc (2026-12-20)

def test_post_hoc_each_region_keeps_its_own_mass_density():
    # added after the registered error injection "one region's density for all" passed the registered checks
    # (every registered document has one material): a two-layer column whose upper layer is denser, against direct
    # engine calls with a density per region
    data = resonator(mode_count=3)
    data["materials"]["dense"] = {**data["materials"]["pzt4"], "mass_density": "9000 kg/m^3"}
    data["geometry"]["components"]["column"]["features"][0]["layers"] = [
        {"name": "lower", "thickness": 0.5, "material": "pzt4"},
        {"name": "upper", "thickness": 0.5, "material": "dense"}]
    result = run(Document.from_dict(data), verbose=False)
    mesh = build_thermal3d_mesh(data)
    from simcase import thermal3d
    table = thermal3d._region_materials(Document.from_dict(data), mesh)
    assert sorted(table.values()) == ["dense", "pzt4"]
    regions = list(mesh.region_names)
    density = {r: 9000.0 if table[r] == "dense" else RHO for r in regions}
    base = dict(elasticity_tensor={r: C for r in regions}, piezoelectric_stress_coefficient={r: E for r in regions},
                relative_permittivity={r: EPS_R for r in regions}, mass_density=density,
                prescribed_displacement={"left": (0.0, None, None), "right": (0.0, None, None),
                                         "bottom": (None, 0.0, None), "top": (None, 0.0, None)},
                mode_count=3, element_order=2)
    short = solve_piezoelectric_modes_3d(mesh, electrodes={"z0": ("z0", 0.0), "z1": ("z1", 0.0)}, **base)
    assert _modes_sha(result.short) == _modes_sha(short)


# ----------------------------------------------------------------------------- RF, registered rows added after b4f4ae3

@pytest.mark.parametrize("change,path", [
    (lambda d: d.update(results={"plots": True}), "results.plots"),
    (lambda d: d.update(study={"type": "sweep"}), "study.type"),
], ids=["plots", "study"])
def test_registered_document_refusals(change, path, no_solve):
    data = resonator()
    change(data)
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert (err.code, err.path) == ("E-CONTRACT", path)
    assert str(err).count(path) == 1
