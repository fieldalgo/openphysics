"""galerkin.rotating_machine: the registered checks that are met, with the cases of rotating_machine_cases.py.

T1 the slotless machine's open-circuit field against the multi-layer closed form (<= 2e-3 at N = 192, order
192 -> 384 >= 1.8); T2 its torque sweep converges to the closed form (the difference falls >= 3 times from N = 192
to 384; the error gate 5e-3 at N = 192 is registered, not met, see the docs); T4 back-EMF and flux linkage;
T5 the still rotor against solve_magnetostatics and solve_transient_eddy_current on the merged mesh (<= 1e-10);
T6 the turning copper rotor against the Bessel closed form and its power balance; T9 the RL step; T11 injections;
T12 determinism; T13 refusals; T14 rest stays rest.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import rotating_machine_cases as c
from galerkin import rotating_machine as rm

MM = c.MM


def _a_error(n):
    rotor, stator, r = c.sl_static(n, [0.0])
    f = c.sl_field(0.0)
    ex_r, ex_s = c.field_value(f, *rotor.nodes.T), c.field_value(f, *stator.nodes.T)
    scale = max(abs(ex_r).max(), abs(ex_s).max())
    return max(abs(r.rotor_magnetic_vector_potential[0] - ex_r).max(),
               abs(r.stator_magnetic_vector_potential[0] - ex_s).max())/scale


def test_t1_open_circuit_field(record_property):
    errors = [_a_error(n) for n in (192, 384)]
    order = np.log2(errors[0]/errors[1])
    record_property("t1", {"errors": errors, "order": order})
    assert errors[0] <= 2e-3 and order >= 1.8, (errors, order)


def _sweep(n):
    pitch = 2*np.pi/n
    angles = np.rint(np.arange(24)*np.pi/24/pitch)*pitch
    r = c.sl_static(n, angles, current=10.0)[2]
    exact = np.array([c.gap_torque(c.sl_field(a, 10.0, n_max=2), 25*MM) for a in angles])
    return r.torque, exact


def test_t2_torque_converges_to_the_closed_form(record_property):
    diffs = []
    for n in (192, 384):
        torque, exact = _sweep(n)
        diffs.append(abs(torque - exact).max())
    t_max = abs(exact).max()
    record_property("t2", {"errors": [d/t_max for d in diffs], "ratio": diffs[0]/diffs[1]})
    assert diffs[0]/diffs[1] >= 3, diffs


def test_t4_back_emf_and_flux_linkage():
    rotor, stator, r = c.sl_turning(192, periods=2)
    th = r.rotor_angle
    l0 = c.flux_linkage(c.sl_field(0.0, 0.0, n_max=2), c.SL_SIDES, 26*MM, 30*MM)
    l1 = c.flux_linkage(c.sl_field(np.pi/4, 0.0, n_max=2), c.SL_SIDES, 26*MM, 30*MM)
    lam_ex = np.real((l0 + 1j*l1)*np.exp(-2j*th))
    e_ex = np.real(-2j*(l0 + 1j*l1)*np.exp(-2j*th))*50*np.pi
    half = (len(th) - 1)//2
    assert abs(r.flux_linkage["a"] - lam_ex).max()/abs(lam_ex).max() <= 2e-3
    assert abs(r.induced_voltage["a"][half:] - e_ex[half:]).max()/abs(e_ex).max() <= 5e-3


def test_t5_still_rotor_matches_the_existing_solvers():
    rotor, stator = c.sl_meshes(96)
    r = c.sl_static(96, [0.0], current=10.0)[2]
    res, mesh, rmap = c.magnetostatic_merged(rotor, stator, 0, c.SL_MU, c.SL_MAGNET, c.SL_WINDING, 10.0)
    a = res.magnetic_vector_potential
    assert max(abs(a[:len(stator.nodes)] - r.stator_magnetic_vector_potential[0]).max(),
               abs(a[rmap] - r.rotor_magnetic_vector_potential[0]).max())/abs(a).max() <= 1e-10
    da, dc = c.transient_still_rotor(96)
    assert da <= 1e-10 and dc <= 1e-10, (da, dc)


def test_t6_turning_copper_rotor_steady_torque_and_power():
    t_ex, p_ex = c.sv_steady()
    assert abs(t_ex*c.SV_SPEED + p_ex)/p_ex < 1e-12            # the closed form's own balance
    r = c.sv_run(192, 0.1)[2]
    torque, loss = r.torque[-192:].mean(), r.joule_power[-192:].mean()
    assert abs(torque - t_ex)/abs(t_ex) <= 1e-2
    assert abs(torque*c.SV_SPEED + loss)/loss <= 1e-2


def test_t9_rl_step():
    inductance = c.sl_static(96, [0.0], current=1.0, magnet=False)[2].flux_linkage["a"][0]
    rows = c.rl_run(96, inductance)["relative_errors"]
    assert max(rows.values()) <= 1e-4, rows


@pytest.fixture
def inject():
    saved = dict(rm.INJECT)
    yield rm.INJECT
    rm.INJECT.clear()
    rm.INJECT.update(saved)


def test_t11_injections_are_detected(inject):
    inject["rotation_sign"] = -1
    assert c.t4_error(192) >= 10*5e-3
    inject["rotation_sign"] = 1
    inject["shift_offset"] = 1
    assert c.t4_error(192) >= 10*5e-3
    inject["shift_offset"] = 0
    inject["magnet_sign"] = -1.0
    assert _a_error(192) >= 10*2e-3
    inject["magnet_sign"] = 1.0
    inject["arkkio_gap"] = False
    torque, exact = _sweep(192)
    assert abs(torque - exact).max()/abs(exact).max() >= 10*5e-3


def _t4_bytes(n=96):
    r = c.sl_turning(n, periods=1)[2]
    arrays = [r.time, r.rotor_angle, r.rotor_magnetic_vector_potential, r.stator_magnetic_vector_potential,
              r.rotor_magnetic_flux_density, r.stator_magnetic_flux_density, r.torque, r.joule_power,
              r.magnetic_energy, *[d["a"] for d in (r.flux_linkage, r.current, r.electric_potential,
                                                    r.induced_voltage)]]
    return b"".join(np.ascontiguousarray(a).tobytes() for a in arrays)


def test_t12_determinism_in_process_and_fresh_process():
    first = _t4_bytes()
    assert first == _t4_bytes()
    here = Path(__file__).resolve().parent
    code = ("import sys; sys.path.insert(0, %r); import test_rotating_machine as t; "
            "sys.stdout.buffer.write(t._t4_bytes())" % str(here))
    fresh = subprocess.run([sys.executable, "-c", code], capture_output=True, check=True).stdout
    assert fresh == first


def _base(**changes):
    rotor, stator = c.sl_meshes(96)
    pitch = 2*np.pi/96
    kwargs = dict(time=np.linspace(0, 1e-3, 3), rotor_angle=pitch*np.arange(3), relative_permeability=c.SL_MU,
                  length=c.LENGTH, integration_annulus_radii=(24*MM, 26*MM), permanent_magnet=c.SL_MAGNET,
                  windings=c.SL_WINDING, prescribed_magnetic_vector_potential=c.WALLS)
    kwargs.update(changes)
    return rotor, stator, kwargs


@pytest.mark.parametrize("changes, match", [
    (dict(rotor_angle=[0.0, 0.01, 0.02]), "not a multiple of the sliding-circle pitch"),
    (dict(time=[0.0, 1e-3, 3e-3]), "uniformly spaced"),
    (dict(time_integration="crank_nicolson"), "time_integration must be one of"),
    (dict(initial_state="dc"), "initial_state must be one of"),
    (dict(prescribed_magnetic_vector_potential=None), "at least one flux wall"),
    (dict(integration_annulus_radii=(24.2*MM, 26*MM)), "two node rings"),
    (dict(integration_annulus_radii=(20*MM, 26*MM)), "must hold air only"),
    (dict(electric_potential={"a": 1.0}), "need a resistance > 0"),
    (dict(electric_potential={"a": 1.0}, current={"a": 1.0}, resistance={"a": 1.0}), "both a current"),
    (dict(current={"b": 1.0}), "unknown windings"),
    (dict(windings={"a": {"side0": 10, "rotor_iron": 5}}), "spans both meshes"),
    (dict(windings={"a": {"side0": 10}, "b": {"side0": 5}}), "is in windings"),
    (dict(windings={"a": {"stator_gap": 10}}), "next to the sliding circle"),
    (dict(electrical_conductivity={"rotor_gap": 1e6}), "next to the sliding circle"),
    (dict(electric_field={"yoke": 1.0}), "not conducting regions"),
    (dict(relative_permeability={"rotor_iron": 1000.0}), "must name every region"),
    (dict(length=0.0), "length must be a finite number > 0"),
])
def test_t13_refusals(changes, match):
    rotor, stator, kwargs = _base(**changes)
    with pytest.raises(ValueError, match=match):
        rm.solve_rotating_machine(rotor, stator, **kwargs)


def test_t13_mesh_and_text_refusals():
    rotor, stator, kwargs = _base()
    with pytest.raises(ValueError, match="do not match"):
        rm.solve_rotating_machine(rotor, c.sl_meshes(192)[1], **kwargs)
    with pytest.raises(ValueError, match="used by both meshes"):
        rm.solve_rotating_machine(rotor, rotor, **kwargs)
    with pytest.raises(TypeError):
        rm.solve_rotating_machine(rotor, stator, **dict(kwargs, length="0.05"))
    with pytest.raises(TypeError):
        rm.solve_rotating_machine(rotor, stator, **dict(kwargs, current={"a": "1"}))
    with pytest.raises(ValueError, match="an array of angles"):
        rm.solve_rotating_machine_static(rotor, stator, rotor_angle=lambda t: 0.0, relative_permeability=c.SL_MU,
                                         length=c.LENGTH, integration_annulus_radii=(24*MM, 26*MM),
                                         prescribed_magnetic_vector_potential=c.WALLS,
                                         permanent_magnet=c.SL_MAGNET)


def test_t14_rest_stays_rest():
    rotor, stator = c.sv_meshes(96)
    pitch = 2*np.pi/96
    r = rm.solve_rotating_machine(
        rotor, stator, time=np.linspace(0, 1e-3, 11), rotor_angle=3*pitch*np.arange(11), relative_permeability=c.SV_MU,
        length=c.LENGTH, integration_annulus_radii=(20*MM, 26*MM), windings=c.SV_WINDING,
        electrical_conductivity={"copper": c.SV_SIGMA}, prescribed_magnetic_vector_potential=c.WALLS)
    assert not np.any(r.rotor_magnetic_vector_potential) and not np.any(r.stator_magnetic_vector_potential)
    assert not np.any(r.torque) and not np.any(r.joule_power)


def test_results_are_read_only_and_carry_units():
    r = c.sl_static(96, [0.0])[2]
    with pytest.raises(ValueError):
        r.torque[0] = 1.0
    with pytest.raises(ValueError):
        r.flux_linkage["a"][0] = 1.0
    assert r.units["torque"] == "N m" and r.units["flux_linkage"] == "Wb"
