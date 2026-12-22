# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.circuit_eddy_current against closed forms, identities and the existing solvers (criteria registered before
the code; E0 is the unedited test files of galerkin.transient_eddy_current, E11 and E12 are in
test_crosscheck_circuit_eddy_current.py).

E1 the existing transient solvers; E2-E4 the series RLC closed forms and time orders; E5 the inductance's mesh
convergence; E6, E7 a copper core against its residue series; E8, E9 the transformer against its equivalent circuit;
E10 the sinusoidal steady state against the frequency-domain impedances; E13 the scheme's exact power identity; E14
the physical energy balance; E15 Kirchhoff's laws; E16 injected faults; E17 determinism; E18 refusals; E19 rest.
Cases in circuit_eddy_cases.py.
"""
import hashlib
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import circuit_eddy_cases as c
import transient_eddy_cases as eddy
from galerkin import circuit_eddy_current as cec
from galerkin import transient_eddy_current as te
from galerkin.circuit_eddy_current import (Capacitor, Circuit, CurrentSource, FieldBranch, Inductor, Resistor,
                                           VoltageSource, solve_circuit_axisymmetric_eddy_current,
                                           solve_circuit_eddy_current)

RLC_CASES = {"under": (0.1, 1.0, None), "critical": (1.0, 1.0, None), "over": (3.0, 1.0, None),
             "discharge": (0.1, 0.0, 1.0)}
RLC_GATES = {"under": 2e-4, "critical": 5e-4, "over": 3e-3, "discharge": 2e-4}


def _largest(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)))/np.max(np.abs(b)))


# -- E1 --------------------------------------------------------------------------------------------------------------

def test_e1_agrees_with_the_existing_solvers(record_property):
    rows = {}
    old, _, _ = eddy.rl()
    mesh, sigma, coils = eddy.coil_mesh(False)
    base = dict(time=old.time, electrical_conductivity=sigma, coils=coils,
                prescribed_magnetic_vector_potential=eddy.AXIS_WALLS)
    new = solve_circuit_axisymmetric_eddy_current(mesh, **base, circuit=Circuit([
        VoltageSource("v", "a", "0", electric_potential=1.0), Resistor("r", "a", "b", resistance=0.1),
        FieldBranch("coil", "b", "0")]))
    rows["coil by voltage"] = [_largest(new.current["coil"], old.current["coil"]),
                               _largest(new.magnetic_vector_potential, old.magnetic_vector_potential)]
    mesh, sigma, coils = eddy.coil_mesh(True, 30)
    w = 2*np.pi*eddy.G_FREQUENCY
    base = dict(time=np.linspace(0, 2/eddy.G_FREQUENCY, 201), electrical_conductivity=sigma, coils=coils,
                prescribed_magnetic_vector_potential=eddy.AXIS_WALLS)
    old = te.solve_transient_axisymmetric_eddy_current(mesh, **base, current={"coil": lambda s: np.cos(w*s)})
    new = solve_circuit_axisymmetric_eddy_current(mesh, **base, circuit=Circuit([
        CurrentSource("i", "0", "a", current=lambda s: np.cos(w*s)), FieldBranch("coil", "a", "0")]))
    rows["coil by current"] = [_largest(new.electric_potential["coil"], old.electric_potential["coil"]),
                               _largest(new.magnetic_vector_potential, old.magnetic_vector_potential),
                               _largest(new.joule_power, old.joule_power),
                               _largest(new.current_density, old.current_density)]
    w = 2*np.pi*eddy.F_FREQUENCY
    mesh, conductors, old = eddy.bars(100, 2, 40)
    base = dict(time=old.time, length=c.LENGTH, electrical_conductivity=eddy.SIGMA, conductors=conductors,
                prescribed_magnetic_vector_potential=eddy.WALLS)
    new = solve_circuit_eddy_current(mesh, **base, circuit=Circuit([
        CurrentSource("i", "0", "x", current=lambda s: np.cos(w*s)), FieldBranch("a", "x", "y"),
        FieldBranch("b", "0", "y")]))
    rows["bars by current"] = [_largest(new.electric_potential[n]/c.LENGTH, old.electric_field[n]) for n in "ab"] + [
        _largest(new.magnetic_vector_potential, old.magnetic_vector_potential),
        _largest(new.joule_power/c.LENGTH, old.joule_power_per_depth)]
    drive = {"a": lambda s: 0.01*np.cos(w*s), "b": lambda s: -0.02*np.sin(w*s)}
    _, _, old = eddy.bars(100, 2, 40, drive=dict(electric_field=drive))
    new = solve_circuit_eddy_current(mesh, **base, circuit=Circuit([
        VoltageSource("va", "x", "0", electric_potential=lambda s: c.LENGTH*drive["a"](s)),
        VoltageSource("vb", "y", "0", electric_potential=lambda s: c.LENGTH*drive["b"](s)),
        FieldBranch("a", "x", "0"), FieldBranch("b", "y", "0")]))
    rows["bars by voltage"] = [_largest(new.current[n], old.current[n]) for n in "ab"] + [
        _largest(new.magnetic_vector_potential, old.magnetic_vector_potential)]
    record_property("e1", rows)
    assert max(max(r) for r in rows.values()) <= 1e-10, rows


# -- E2, E3, E4 ------------------------------------------------------------------------------------------------------

def _rlc_errors(case, steps, scheme="bdf2"):
    damping, volts, charge = RLC_CASES[case]
    r = c.solenoid(64, c.series_rlc(damping, volts, charge), c.rlc_time(steps), scheme=scheme)
    i, u = c.rlc_exact(r.time, volts, c.resistance(damping), c.magnetostatic_inductance(64), c.CAPACITANCE,
                       charge or 0.0)
    return _largest(r.current["w"], i), float(np.max(np.abs(r.electric_potential["c"] - u)))


@pytest.mark.parametrize("case", RLC_CASES)
def test_e2_e3_e4_series_rlc(case, record_property):
    coarse, fine = _rlc_errors(case, 1600), _rlc_errors(case, 3200)
    order = np.log2(coarse[0]/fine[0])
    record_property("e2-e4", {"case": case, "1600": coarse, "3200": fine, "order": order})
    assert coarse[0] <= RLC_GATES[case] and coarse[1] <= 2e-4 and order >= 1.8, (coarse, order)


def test_e4_backward_euler_order(record_property):
    order = np.log2(_rlc_errors("under", 1600, "backward_euler")[0]/_rlc_errors("under", 3200, "backward_euler")[0])
    record_property("e4", order)
    assert order >= 0.9, order


# -- E5, E6, E7 ------------------------------------------------------------------------------------------------------

def test_e5_inductance_converges_to_the_exact_value(record_property):
    errors = []
    for nx in (32, 64, 128):
        r = c.solenoid(nx, [CurrentSource("i", "0", "a", current=1.0), FieldBranch("w", "a", "0")], [0.0, 1.0])
        errors.append(abs(r.flux_linkage["w"][-1]/r.current["w"][-1]/c.L_EXACT - 1))
    orders = np.log2(np.array(errors[:-1])/errors[1:])
    record_property("e5", {"errors": errors, "orders": orders.tolist()})
    assert errors[1] <= 2e-4 and min(orders) >= 1.9, (errors, orders)


def _core_errors(nx, steps):
    r = c.core_resistance()
    t = np.linspace(0.0, 0.5*c.TAU, steps + 1)
    run = c.solenoid(nx, [VoltageSource("v", "a", "0", electric_potential=1.0), Resistor("r", "a", "b", resistance=r),
                          FieldBranch("w", "b", "0")], t, core=True)
    k = np.rint(np.array([0.02, 0.05, 0.1, 0.2, 0.5])*c.TAU/t[1]).astype(int)
    exact = c.core_current_exact(t[k], r)
    return np.abs(run.current["w"][k] - exact)/exact


def test_e6_e7_copper_core_against_the_exact_transient(record_property):
    errors = _core_errors(128, 1000)
    coarse, fine = _core_errors(32, 4000)[1], _core_errors(64, 4000)[1]
    order = np.log2(coarse/fine)
    record_property("e6-e7", {"errors": errors.tolist(), "0.05 tau": [coarse, fine], "order": order})
    assert np.max(errors) <= 2e-4 and order >= 1.8, (errors, order)


# -- E8, E9 ----------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def transformer():
    return c.transformer_setup()


@pytest.mark.parametrize("load", ["r", pytest.param("rc", marks=pytest.mark.slow)])
def test_e8_transformer_against_its_equivalent_circuit(load, transformer, record_property):
    errors = []
    for steps in (1000, 2000):
        tau, r = c.transformer(load, steps, transformer)
        exact = c.transformer_exact(load, r.time, transformer[3])
        k = np.rint(np.array([0.1, 0.5, 1.0, 3.0])*tau/r.time[1]).astype(int)
        got = np.stack([r.current["p"], r.current["s"]], axis=1)
        errors.append(float(np.max(np.abs(got[k] - exact[k])/np.max(np.abs(exact), axis=0))))
    order = np.log2(errors[0]/errors[1])
    record_property("e8", {"load": load, "errors": errors, "order": order})
    assert errors[1] <= 5e-5 and order >= 1.8, (errors, order)


def test_e9_open_secondary(transformer, record_property):
    _, r = c.transformer("open", 500, transformer)
    m = transformer[3]
    induced = m[0, 1]/m[0, 0]*(1.0 - c.R_PRIMARY*r.current["p"][1:])
    row = [_largest(r.electric_potential["s"][1:], induced),
           float(np.max(np.abs(r.current["s"]))/np.max(np.abs(r.current["p"])))]
    record_property("e9", row)
    assert row[0] <= 1e-9 and row[1] <= 1e-12, row


# -- E10 and the power checks ----------------------------------------------------------------------------------------

def _check_identity(identity):
    """E13: the summed and the largest step residual, and no step whose dissipation (by subtraction) is negative."""
    assert max(max(v[:2]) for v in identity.values()) <= 1e-11 and min(v[2] for v in identity.values()) >= -1e-14, \
        identity


@pytest.mark.parametrize("name", [pytest.param("plate", marks=pytest.mark.slow), "bars"])
def test_e10_e13_steady_state_and_power_identity(name, record_property):
    case = {"plate": c.plate, "bars": c.bars}[name]
    coarse, _ = case(100)
    fine, r = case(200)
    energy = (c.axisymmetric_energy(eddy.coil_mesh(True)[0]) if name == "plate"
              else c.planar_energy(eddy.bars_mesh(40)[0]))
    roles = dict(capacitors=("c",), dissipative=("source", "r"))
    identity = {"bdf2": c.power_identity(r, energy, "bdf2", **roles)}
    _, r = case(100, periods=2, scheme="backward_euler")
    identity["backward_euler"] = c.power_identity(r, energy, "backward_euler", **roles)
    record_property("e10-e13", {"case": name, "errors": [coarse, fine], "identity": identity})
    assert fine <= 1e-3 and coarse/fine >= 3.5, (coarse, fine)
    _check_identity(identity)


@pytest.mark.parametrize("scheme", ["bdf2", "backward_euler"])
def test_e13_e14_e15_balances(scheme, record_property):
    rlc = c.solenoid(64, c.series_rlc(0.1), c.rlc_time(800), core=True, scheme=scheme)
    mixed = c.mixed(scheme=scheme)
    identity = {"rlc": c.power_identity(rlc, c.planar_energy(c.solenoid_mesh(64)), scheme, capacitors=("c",),
                                        dissipative=("source", "r")),
                "mixed": c.power_identity(mixed, c.planar_energy(c.solenoid_mesh(32)), scheme, capacitors=("c1",),
                                          dissipative=("source", "drive", "r1", "r2", "r3"))}
    dt = rlc.time[1]

    def trapezoid(y):
        return dt*(np.sum(y) - 0.5*(y[0] + y[-1]))
    stored = rlc.magnetic_energy + rlc.stored_energy["c"]
    lost = trapezoid(rlc.electric_power["source"] + rlc.electric_power["r"] + rlc.joule_power)
    balance = abs(lost + stored[-1])/np.max(stored)
    circuit = {"source": ("a", "0"), "r1": ("a", "b"), "w": ("b", "c"), "c1": ("c", "0"), "l1": ("c", "d"),
               "r2": ("d", "0"), "drive": ("0", "e"), "w2": ("e", "0"), "r3": ("e", "0"), "core": ("0", "0")}
    top = max(np.max(np.abs(i)) for i in mixed.current.values())
    nodes = {n: sum(mixed.current[e]*((p == n) - (q == n)) for e, (p, q) in circuit.items()) for n in "0abcde"}
    current_sum = max(float(np.max(np.abs(v[1:]))) for v in nodes.values())/top
    v = mixed.node_electric_potential
    voltage = max(float(np.max(np.abs(mixed.electric_potential[e] - (v[p] - v[q]))[1:]))
                  for e, (p, q) in circuit.items())/max(np.max(np.abs(x)) for x in v.values())
    record_property("e13-e15", {"scheme": scheme, "identity": identity, "balance": balance,
                                "kirchhoff": [current_sum, voltage]})
    _check_identity(identity)
    assert scheme != "bdf2" or balance <= 1e-3, balance
    assert max(current_sum, voltage) <= 1e-10, (current_sum, voltage)


# -- E16 -------------------------------------------------------------------------------------------------------------

def _or_refused(check):
    """The measured error, or infinity when the faulty system is refused as unsolvable or not finite."""
    try:
        with np.errstate(all="ignore"):
            return check()
    except ValueError as exc:
        assert "not finite" in str(exc) or "could not be solved" in str(exc) or "no unique solution" in str(exc), exc
        return np.inf


def _mixed_identity():
    return c.power_identity(c.mixed(), c.planar_energy(c.solenoid_mesh(32)), "bdf2", capacitors=("c1",),
                            dissipative=("source", "drive", "r1", "r2", "r3"))[0]


def test_e16_injected_faults_are_detected(monkeypatch, record_property):
    rows = {}

    def with_fault(module, name, value, check):
        with monkeypatch.context() as patch:
            patch.setitem(module.INJECT, name, value)
            return _or_refused(check)
    rows["linkage sign / E2"] = with_fault(cec, "linkage_sign", -1.0, lambda: _rlc_errors("under", 1600)[0])/2e-4
    rows["length / E2"] = with_fault(cec, "linkage_length", False, lambda: _rlc_errors("under", 1600)[0])/2e-4
    rows["capacitor history / E2"] = with_fault(cec, "capacitor_history", 0.0,
                                                lambda: _rlc_errors("under", 1600)[0])/2e-4
    rows["inductor history / E13"] = with_fault(cec, "inductor_history", 0.0, _mixed_identity)/1e-11
    rows["solid induced current / E10"] = with_fault(cec, "solid_induced_current", 0.0, lambda: c.bars(200)[0])/1e-3
    with monkeypatch.context() as patch:
        patch.setitem(te.INJECT, "bdf2", 1.45)
        coarse, fine = (_or_refused(lambda n=n: _rlc_errors("under", n)[0]) for n in (1600, 3200))
    wrong_order = -np.inf if not np.isfinite(fine) else np.log2(coarse/fine)
    record_property("e16", {**rows, "bdf2 1.45 order": wrong_order})
    assert min(rows.values()) >= 10 and wrong_order < 1.5, (rows, wrong_order)


# -- E17 -------------------------------------------------------------------------------------------------------------

def _digest(result):
    h = hashlib.sha256()
    for name in result.units:
        value = getattr(result, name)
        for key, array in (sorted(value.items()) if hasattr(value, "items") else [("", value)]):
            h.update(f"{name}/{key}".encode() + np.ascontiguousarray(array).tobytes())
    return h.hexdigest()


def test_e17_identical_bytes():
    first = _digest(c.mixed())
    assert _digest(c.mixed()) == first
    here = Path(__file__).parent
    code = ("import sys; sys.path[:0] = [%r]\nimport circuit_eddy_cases as c, test_circuit_eddy_current as t\n"
            "print(t._digest(c.mixed()))" % str(here))
    done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, cwd=here.parents[1],
                          env=_child_environment())
    assert done.returncode == 0, done.stderr
    assert done.stdout.split()[-1] == first


def _child_environment():
    import os
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(p for p in sys.path if p)
    return env


# -- E18 -------------------------------------------------------------------------------------------------------------

V1 = VoltageSource("v", "a", "0", electric_potential=1.0)
R1 = Resistor("r", "a", "b", resistance=1.0)
W1 = FieldBranch("w", "b", "0")


@pytest.mark.parametrize("elements, match", [
    ([], "nonempty sequence"),
    ("abc", "sequence of circuit elements"),
    ([V1, R1, W1, Resistor("r", "b", "0", resistance=1.0)], "are repeated"),
    ([VoltageSource("v", "a", "x", electric_potential=1.0), Resistor("r", "a", "x", resistance=1.0)],
     "no element is connected to the ground"),
    ([V1, R1, W1, FieldBranch("s", "d", "e"), Resistor("load", "d", "e", resistance=1.0)],
     r"\['d', 'e'\] have no path to the ground .*isolated secondary"),
    ([V1, Resistor("r", "a", "0", resistance=1.0), CurrentSource("i", "a", "d", current=1.0),
      Resistor("q", "d", "e", resistance=1.0)], r"only the current sources \['i'\] connect nodes \['d', 'e'\]"),
    ([V1, VoltageSource("u", "a", "b", electric_potential=1.0), VoltageSource("x", "b", "0", electric_potential=0.0)],
     r"the voltage sources \['x', 'v', 'u'\] form a loop"),
])
def test_e18_circuit_structure(elements, match):
    with pytest.raises(ValueError, match=match):
        Circuit(elements)


@pytest.mark.parametrize("make, error, match", [
    (lambda: Resistor("r", "a", "b", resistance=0.0), ValueError, "finite number > 0"),
    (lambda: Inductor("l", "a", "b", inductance=-1.0), ValueError, "finite number > 0"),
    (lambda: Capacitor("c", "a", "b", capacitance=float("nan")), ValueError, "finite number > 0"),
    (lambda: Capacitor("c", "a", "b", capacitance=1.0, electric_potential=float("inf")), ValueError, "finite number"),
    (lambda: Resistor("r", "a", "b", resistance=True), ValueError, "finite number > 0"),
    (lambda: Resistor("r", "a", "b", resistance="1"), TypeError, "SI numbers only"),
    (lambda: VoltageSource("v", "a", "b", electric_potential="1 V"), TypeError, "SI numbers only"),
    (lambda: CurrentSource("i", "a", "b", current=float("nan")), ValueError, "finite real number"),
    (lambda: Resistor("r", "a", "a", resistance=1.0), ValueError, "both terminals"),
    (lambda: Resistor("", "a", "b", resistance=1.0), ValueError, "nonempty string"),
    (lambda: Resistor("r", 1, "b", resistance=1.0), ValueError, "nonempty string"),
])
def test_e18_elements(make, error, match):
    with pytest.raises(error, match=match):
        make()


def _planar(**changes):
    kwargs = dict(time=np.linspace(0, 1e-3, 4), length=1.0, circuit=Circuit([V1, R1, W1]),
                  windings={"w": {"winding": 10.0}}, prescribed_magnetic_vector_potential=c.WALL)
    kwargs.update(changes)
    return solve_circuit_eddy_current(c.solenoid_mesh(8), **kwargs)


@pytest.mark.parametrize("changes, error, match", [
    (dict(time=[0.0, 1e-3, 3e-3]), ValueError, "uniformly spaced"),
    (dict(length=0.0), ValueError, "finite number > 0"),
    (dict(length="1 m"), TypeError, "SI numbers only"),
    (dict(circuit=[V1, R1, W1]), ValueError, "must be a galerkin.circuit_eddy_current.Circuit"),
    (dict(circuit=Circuit([V1, R1, FieldBranch("z", "b", "0")])), ValueError, "name no winding"),
    (dict(windings={"w": {"winding": 10.0}, "u": {"gap": 1.0}}), ValueError, "have no FieldBranch"),
    (dict(windings={"w": {"nowhere": 10.0}}), ValueError, "not in mesh.region_names"),
    (dict(windings={"w": {"winding": 0.0}}), ValueError, "nonzero number of turns"),
    (dict(windings={"w": {"core": 1.0}}, conductors={"m": "core"}, electrical_conductivity=1e7,
          circuit=Circuit([V1, R1, W1, FieldBranch("m", "0", "0")])), ValueError, "belongs to a solid conductor"),
    (dict(electrical_conductivity=1e7), ValueError, "for the solid conductors"),
    (dict(conductors={"m": "core"}), ValueError, "electrical_conductivity is required"),
    (dict(prescribed_magnetic_vector_potential=None), ValueError, "a return path is required"),
    (dict(time_integration="crank_nicolson"), ValueError, "time_integration must be one of"),
    (dict(circuit=Circuit([VoltageSource("v", "a", "0", electric_potential=lambda t: float("nan")), R1, W1])),
     ValueError, "finite real number at t ="),
])
def test_e18_planar_refusals(changes, error, match):
    with pytest.raises(error, match=match):
        _planar(**changes)


def test_e18_axisymmetric_refusals():
    mesh, sigma, coils = eddy.coil_mesh(True, 12)
    base = dict(time=np.linspace(0, 1e-3, 3), electrical_conductivity=sigma, coils=coils,
                prescribed_magnetic_vector_potential=eddy.AXIS_WALLS,
                circuit=Circuit([V1, R1, FieldBranch("coil", "b", "0")]))
    solve_circuit_axisymmetric_eddy_current(mesh, **base)
    with pytest.raises(ValueError, match="0 in the coils"):
        solve_circuit_axisymmetric_eddy_current(mesh, **dict(base, electrical_conductivity=dict(sigma, coil=1.0)))
    with pytest.raises(ValueError, match="have no FieldBranch"):
        solve_circuit_axisymmetric_eddy_current(mesh, **dict(base, circuit=Circuit([V1, Resistor(
            "r", "a", "0", resistance=1.0)])))


def test_e18_perfectly_coupled_loop_is_refused_by_name():
    pair = {"w": {"winding": 10.0}, "u": {"winding": 10.0}}
    with pytest.raises(ValueError, match="no unique solution; it is singular in 'w', 'u'.*add a resistance"):
        _planar(windings=pair, circuit=Circuit([V1, R1, W1, FieldBranch("u", "b", "0")]))
    r = _planar(windings=pair, circuit=Circuit([V1, R1, W1, FieldBranch("u", "b", "d"),
                                                Resistor("small", "d", "0", resistance=1e-3)]))
    assert np.all(np.isfinite(r.current["w"])) and r.current["w"][-1] > r.current["u"][-1]


# -- E19 -------------------------------------------------------------------------------------------------------------

def test_e19_rest_stays_rest():
    r = c.solenoid(16, [VoltageSource("v", "a", "0", electric_potential=0.0), Resistor("r", "a", "b", resistance=1.0),
                        FieldBranch("w", "b", "c"), Capacitor("c", "c", "0", capacitance=1e-6),
                        Inductor("l", "c", "0", inductance=1e-3)], np.linspace(0, 1e-3, 11), core=True)
    assert not np.any(r.magnetic_vector_potential)
    assert not any(np.any(v) for v in (*r.current.values(), *r.electric_potential.values()))


def test_results_are_read_only_and_carry_units():
    r = _planar()
    for array in (r.magnetic_vector_potential, r.current["w"], r.node_electric_potential["a"], r.electric_power["v"]):
        with pytest.raises(ValueError):
            array[0] = 1.0
    assert r.units["flux_linkage"] == "Wb" and r.units["electric_power"] == "W"
    assert set(r.flux_linkage) == {"w"} and r.stored_energy == {}
    assert r.electric_power["v"][-1] < 0 < r.electric_power["r"][-1]


@pytest.mark.parametrize("scheme, start, later", [("bdf2", [1.0, -0.5, 0.0], [1.5, -0.5, 0.0]),
                                                  ("backward_euler", [1.0, 0.0, 0.0], [1.0, 0.0, 0.0])])
def test_impulses_of_an_ideal_step_as_documented(scheme, start, later):
    """A voltage step on a capacitor and a current step into a winding, in units of C V/dt and L I/dt (docs, Limits)."""
    dt = 1e-5
    time = np.arange(9)*dt

    def step(t):
        return float(t > 3.5*dt)
    for source, first, expected in ((1.0, 1, start), (step, 4, later)):
        r = c.solenoid(8, [VoltageSource("v", "a", "0", electric_potential=source),
                           Capacitor("c", "a", "0", capacitance=c.CAPACITANCE),
                           CurrentSource("i", "0", "x", current=source), FieldBranch("w", "x", "0")], time, scheme=scheme)
        charge = r.current["c"][first:first + 3]*dt/c.CAPACITANCE
        flux = r.electric_potential["w"][first:first + 3]*dt/r.flux_linkage["w"][-1]
        np.testing.assert_allclose(charge, expected, atol=1e-9)
        np.testing.assert_allclose(flux, expected, atol=1e-9)
        np.testing.assert_allclose(r.electric_potential["c"][first:], 1.0, rtol=1e-12)
