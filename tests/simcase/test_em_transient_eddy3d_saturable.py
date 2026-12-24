# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.transient_eddy3d`` with saturable iron (``bh_model``): the checks S1-S13 registered before the implementation
(2026-12-22, four amendments before the code).

The example is an iron rod (Frohlich, mu_i 1000, B_s 1.6 T, sigma 0) in the long solenoid of the kind's other
examples, the coil driven by 10 V through 0.5 Ohm. With sigma = 0 the field is magnetostatic at every step and uniform
in the rod, so the flux linkage has a closed form lambda(i), written here, and the circuit equation
d lambda/dt = V - R i(lambda) is solved here by SciPy. S2 and S3 had their thresholds set after a probe of the method
on this document; the other checks are exact or blind.
"""
import copy
import functools
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import mu_0
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.transient_eddy_current3d
from galerkin.eddy_current3d import StrandedCoil
from galerkin.magnetostatics import FrohlichBH
from galerkin.magnetostatics3d import curl_current_density
from galerkin.transient_eddy_current3d import solve_transient_eddy_current_3d
from simcase import (
    Document,
    DocumentError,
    build_thermal3d_mesh,
    mesh3d_from_arrays,
    mesh3d_to_arrays,
    run,
    solve_transient_eddy3d,
)

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
INRUSH = EXAMPLES / "transient_eddy3d_saturable_rod_inrush.json"
LINEAR = (EXAMPLES / "transient_eddy3d_rod_step.json", EXAMPLES / "transient_eddy3d_coaxial_line_sine.json")
A, B_IN, C_OUT, HEIGHT = 1e-3, 1.5e-3, 2e-3, 0.5e-3
MUI, BS, VOLTS, OHMS = 1000.0, 1.6, 10.0, 0.5
SIZES = (0.5, 0.354, 0.25)                      # mesh.element_size (mm) of L0-L2, the rod at half of it
P = "physics.field"
C = f"{P}.coils.solenoid"


def _load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(np.asarray(a))
        h.update(str(a.dtype).encode())
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value


@functools.cache
def _solved(text):
    return run(Document.from_dict(json.loads(text)), verbose=False)


def result(data):
    return _solved(json.dumps(data, sort_keys=True))


def sized(data, level):
    data["mesh"]["element_size"] = f"{SIZES[level]!r} mm"
    data["geometry"]["components"]["coax"]["features"][3]["element_size"] = f"{SIZES[level] / 2!r} mm"
    return data


def registered_inrush(steps=200):
    """The document that S2 and S3 were registered on: the example until 2026-12-24, 200 steps to 3 tau0 = 47.5 us, with
    four of them on the inrush."""
    data = _load(INRUSH)
    data["study"]["time"] = {"unit": "s", "values": [0.0, 4.7458905450620384e-05]}
    return with_steps(data, steps)


def with_steps(data, steps):
    t = np.linspace(0.0, data["study"]["time"]["values"][-1] * {"s": 1.0, "us": 1e-6}[data["study"]["time"]["unit"]], steps + 1)
    data["study"]["time"] = {"unit": "s", "values": [float(v) for v in t]}
    return data


# ----------------------------------------------------------------------------- the closed form, written here

def b_of_h(h):
    """Frohlich: B = mu0 H + H / (a + b |H|), a = 1 / (mu0 (mu_i - 1)), b = 1 / B_s."""
    a, b = 1.0 / (mu_0 * (MUI - 1.0)), 1.0 / BS
    return mu_0 * h + h / (a + b * abs(h))


RAMP = quad(lambda r: ((C_OUT - r) / (C_OUT - B_IN)) ** 2 * 2 * np.pi * r, B_IN, C_OUT, epsrel=1e-13)[0]


def flux_linkage(i):
    """lambda(i) of the infinite solenoid (one turn over the height, the winding's linear ramp tau(r))."""
    hf = i / HEIGHT
    return np.pi * A * A * b_of_h(hf) + mu_0 * hf * (np.pi * (B_IN ** 2 - A * A) + RAMP)


def current_of(lam):
    return brentq(lambda i: flux_linkage(i) - lam, -1e6, 1e6, xtol=1e-15)


def circuit(t):
    """lambda(t) of d lambda/dt = V - R i(lambda) from rest (LSODA, rtol 1e-11)."""
    sol = solve_ivp(lambda _t, y: [VOLTS - OHMS * current_of(y[0])], (0, t[-1]), [0.0], method="LSODA", rtol=1e-11,
                    atol=1e-18, t_eval=t, max_step=t[1] - t[0])
    return sol.y[0]


def linkage_of(r):
    return np.asarray(r.solved.vector_potential) @ np.asarray(r.solved.coil_load)[:, 0]


def inrush_errors(r):
    lam_h, lam = linkage_of(r), circuit(r.time)
    i_ref = np.array([current_of(v) for v in lam])
    return {"lambda": float(np.max(np.abs(lam_h - lam)) / np.max(np.abs(lam))),
            "current": float(np.max(np.abs(r.current[:, 0] - i_ref)) / np.max(np.abs(i_ref))),
            "end": float(lam_h[-1] / flux_linkage(r.current[-1, 0]) - 1)}


# ----------------------------------------------------------------------------- S1: the direct engine call

def winding():
    def field(p):
        r = np.hypot(p[:, 0], p[:, 1])
        tau = np.clip((C_OUT - r) / (C_OUT - B_IN), 0.0, 1.0)
        inside = ((p[:, 2] >= 0.0) & (p[:, 2] <= HEIGHT)).astype(float)
        out = np.zeros_like(p)
        out[:, 2] = 1 / HEIGHT * tau * inside
        return out
    return field


def direct(data, mesh=None, **kw):
    if mesh is None:
        built = build_thermal3d_mesh(data)
        mesh = getattr(built, "mesh", built)
    t = np.asarray(Document.from_dict(data).si["study"]["time"], dtype=float)
    return solve_transient_eddy_current_3d(
        mesh, time=t, electrical_conductivity=np.zeros(mesh.num_tets), relative_permeability=np.ones(mesh.num_tets),
        stranded_coils=[StrandedCoil(curl_current_density(mesh, winding()), OHMS)], coil_voltage={0: VOLTS},
        magnetic_material={"rod": FrohlichBH(initial_relative_permeability=MUI, saturation_flux_density=BS)}, **kw)


def engine_sha(e):
    return _sha(e.vector_potential, e.magnetic_flux_density, e.coil_current, e.coil_voltage, e.joule_power,
                e.magnetic_energy, e.magnetic_coenergy, e.newton_iterations)


@pytest.fixture(scope="module")
def example():
    return run(Document.load(str(INRUSH)), verbose=False)


def test_s1_the_example_equals_the_direct_engine_call(example):
    data = _load(INRUSH)
    reference = engine_sha(direct(data))
    assert engine_sha(example.solved) == reference
    back = mesh3d_from_arrays(mesh3d_to_arrays(build_thermal3d_mesh(data), data), data)
    assert engine_sha(solve_transient_eddy3d(Document.from_dict(data), back).solved) == reference


# ----------------------------------------------------------------------------- S2, S3: inrush against the circuit

def test_the_example_resolves_the_inrush(example):
    """The current rises to V/R = 20 A in 1 us and never exceeds it. Until 2026-12-24 the example gave 22.1 A."""
    errors = inrush_errors(example)
    assert errors["lambda"] <= 1e-2 and errors["current"] <= 2e-2
    assert example.current.max() == pytest.approx(VOLTS / OHMS, rel=1e-3)


def test_s2_s3_the_inrush_against_the_circuit_equation(record_property):
    errors = inrush_errors(result(registered_inrush()))
    record_property("S2_S3_L0_200", errors)
    assert errors["lambda"] <= 6e-2                             # S2 at 200 steps (probe 2.9e-2)
    assert abs(errors["end"]) <= 2e-2                           # S3 at L0 (probe -7.5e-3)


@pytest.mark.slow
def test_s2_the_flux_linkage_converges_in_time(record_property):
    errors = [inrush_errors(result(registered_inrush(n)))["lambda"] for n in (100, 200, 400)]
    record_property("S2", errors)
    assert errors[0] > errors[1] > errors[2]


@pytest.mark.slow
def test_s3_the_mesh_error_decreases(record_property):
    ends = [inrush_errors(result(registered_inrush()))["end"]] + [
        inrush_errors(result(sized(registered_inrush(), lev)))["end"] for lev in (1, 2)]
    record_property("S3", ends)
    assert abs(ends[0]) <= 2e-2 and abs(ends[0]) > abs(ends[1]) > abs(ends[2])


# ----------------------------------------------------------------------------- S5: the DC limit

@pytest.mark.slow
def test_s5_a_conducting_rod_reaches_the_magnetostatic_kind(record_property):
    sigma = 2e6
    tau = mu_0 * MUI * sigma * A * A / 5.78
    data = _load(INRUSH)
    data["materials"]["iron"]["electrical_conductivity"] = f"{sigma!r} S/m"
    coil = data["physics"]["field"]["coils"]["solenoid"]
    for key in ("voltage", "resistance"):
        del coil[key]
    coil["current"] = "20 A"
    data["physics"]["field"]["backward_euler_steps"] = 2
    data["study"]["time"] = {"unit": "s", "values": [float(v) for v in np.linspace(0, 30 * tau, 301)]}
    r = result(data)
    static = copy.deepcopy(data)
    static["physics"]["field"] = {"type": "em.magnetostatics3d", "coils": {"solenoid": coil}}
    static["materials"]["iron"].pop("electrical_conductivity")
    static.pop("study")
    s = run(Document.from_dict(static), verbose=False)
    dB = float(np.max(np.abs(r.magnetic_flux_density[-1] - s.magnetic_flux_density))
               / np.max(np.abs(s.magnetic_flux_density)))
    record_property("S5", dB)
    assert dB <= 1e-8


# ----------------------------------------------------------------------------- S6: the new results

def test_s6_the_saturable_iron_results(example, record_property):
    rod = np.asarray(example.mesh.regions) == list(example.mesh.region_names).index("rod")
    peak = np.max(np.linalg.norm(example.magnetic_flux_density[:, rod], axis=2), axis=1)
    assert np.array_equal(example.maximum_magnetic_flux_density, peak)
    assert example.iteration_count[0] == 0 and np.all(example.iteration_count[1:] >= 1)
    lam, i = linkage_of(example)[-1], example.current[-1, 0]
    closure = float((example.magnetic_coenergy[-1] + example.magnetic_energy[-1]) / (lam * i) - 1)
    record_property("S6", {"closure": closure, "peak": float(peak.max()),
                           "newton": int(example.iteration_count.max())})
    assert abs(closure) <= 1e-8
    arrays = example.arrays()
    for name in ("magnetic_coenergy", "iteration_count", "maximum_magnetic_flux_density"):
        assert arrays[name].shape == (len(example.time),), name
    summary = example.summary()
    iron = summary["saturable_iron"]
    assert iron["regions"] == ["rod"] and iron["largest_iteration_count"] == int(example.iteration_count.max())
    assert summary["field_units"]["maximum_magnetic_flux_density"] == "T"
    assert summary["field_units"]["magnetic_coenergy"] == "J"


def test_s6b_the_peak_is_taken_over_the_iron_only(record_property):
    # post hoc (amendment 5): a case whose largest |B| lies outside the iron, so that the iron's peak and the mesh's
    # differ; a weak curve in the outer shell (outside the winding, r 2-3 mm; a strong one would carry the return
    # flux), the rod air, 20 A for a few steps
    data = with_steps(_load(INRUSH), 4)
    features = data["geometry"]["components"]["coax"]["features"]
    features[0]["material"], features[3]["material"] = "iron", "air"
    data["materials"]["iron"]["bh_model"] = {"type": "frohlich", "initial_relative_permeability": 1.5,
                                             "saturation_flux_density": "0.01 T"}
    coil = data["physics"]["field"]["coils"]["solenoid"]
    for key in ("voltage", "resistance"):
        del coil[key]
    coil["current"] = "20 A"
    data["physics"]["field"]["backward_euler_steps"] = 2
    r = result(data)
    shell = np.asarray(r.mesh.regions) == list(r.mesh.region_names).index("shell")
    norms = np.linalg.norm(r.magnetic_flux_density, axis=2)
    iron, everywhere = norms[:, shell].max(axis=1), norms.max(axis=1)
    record_property("S6b", {"iron": float(iron.max()), "mesh": float(everywhere.max())})
    assert np.all(iron[1:] < 0.1 * everywhere[1:])
    assert np.array_equal(r.maximum_magnetic_flux_density, iron)


def test_s6_a_linear_document_keeps_its_arrays_and_summary():
    r = run(Document.load(str(LINEAR[0])), verbose=False)
    assert r.magnetic_coenergy is None and r.iteration_count is None and r.maximum_magnetic_flux_density is None
    assert set(r.arrays()) == {"node_coordinates", "tetrahedra", "tetrahedron_regions", "relative_permeability",
                               "electrical_conductivity", "time", "magnetic_flux_density", "current_density",
                               "current", "electric_potential", "joule_power", "magnetic_energy"}
    summary = r.summary()
    assert "saturable_iron" not in summary and "backward_euler_steps" not in summary
    assert set(summary) >= {"source_work_at_end", "relative_energy_balance"}


# ----------------------------------------------------------------------------- S7: refusals

@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.transient_eddy_current3d, "solve_transient_eddy_current_3d", boom)


M = "materials.iron"
REFUSALS = [  # (iron material changes, physics changes, code, path)
    ({"relative_permeability": 2}, {}, "E-CONTRACT", f"{M}.relative_permeability"),
    ({"bh_model": {"type": "langevin"}}, {}, "E-VALUE-FORM", f"{M}.bh_model.type"),
    ({"bh_model": {"type": "frohlich", "initial_relative_permeability": 1000}}, {}, "E-KEY-MISSING",
     f"{M}.bh_model.saturation_flux_density"),
    ({"bh_model": {"type": "table", "magnetic_flux_density": {"unit": "T", "values": [0, 1, 0.5]},
                   "magnetic_field": {"unit": "A/m", "values": [0, 100, 200]}}}, {}, "E-DOMAIN", f"{M}.bh_model"),
    ({"remanent_flux_density": ["0 T", "0 T", "1 T"]}, {}, "E-CONTRACT", f"{M}.remanent_flux_density"),
    ({}, {"backward_euler_steps": 0}, "E-DOMAIN", f"{P}.backward_euler_steps"),
    ({}, {"backward_euler_steps": 201}, "E-DOMAIN", f"{P}.backward_euler_steps"),
]


@pytest.mark.parametrize("material,physics,code,path", REFUSALS, ids=[str(i) for i in range(len(REFUSALS))])
def test_s7_s12_refusals(material, physics, code, path, no_solve):
    data = _load(INRUSH)
    data["materials"]["iron"].update(copy.deepcopy(material))
    data["physics"]["field"].update(physics)
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == (code, path), str(err)


@pytest.mark.parametrize("value,code", [(1.5, "E-DOMAIN"), (True, "E-VALUE-FORM")])
def test_s12_a_count_that_is_not_an_integer_is_refused(value, code, no_solve):
    # the document layer refuses it as it refuses every count (amendment 1 named E-CONTRACT for a fraction)
    data = _load(INRUSH)
    data["physics"]["field"]["backward_euler_steps"] = value
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == (code, f"{P}.backward_euler_steps")


# ----------------------------------------------------------------------------- S8: the current-step warning

def warnings_of(data):
    doc = Document.from_dict(data)
    doc.validate()
    return [(d.code, d.path) for d in doc.diagnostics if d.code == "W-CURRENT-STEP"]


def current_document(current, **physics):
    data = _load(INRUSH)
    coil = data["physics"]["field"]["coils"]["solenoid"]
    for key in ("voltage", "resistance"):
        del coil[key]
    coil["current"] = current
    data["physics"]["field"].update(physics)
    return data


def test_s8_the_current_step_warning():
    assert warnings_of(current_document("20 A")) == [("W-CURRENT-STEP", f"{C}.current")]
    doc = Document.from_dict(current_document("20 A"))
    doc.validate()
    message = next(d.message for d in doc.diagnostics if d.code == "W-CURRENT-STEP")
    assert f"{P}.backward_euler_steps to 2" in message
    doc = Document.from_dict(current_document("20 A", accept={"W-CURRENT-STEP": "a step on purpose"}))
    doc.validate()
    assert [d.acknowledged for d in doc.diagnostics if d.code == "W-CURRENT-STEP"] == ["a step on purpose"]
    sine = {"waveform": "sine", "amplitude": "20 A", "frequency": "1 kHz"}
    ramp = {"waveform": "table", "time": {"unit": "s", "values": [0, 1e-5]}, "values": {"unit": "A", "values": [0, 20]}}
    assert warnings_of(current_document({**sine, "phase": "0.5 rad"})) == [("W-CURRENT-STEP", f"{C}.current")]
    for quiet in (_load(INRUSH), current_document(sine), current_document(ramp),
                  current_document("20 A", backward_euler_steps=2),
                  current_document("20 A", time_integration="backward_euler")):
        assert warnings_of(quiet) == []


def test_s8b_a_current_step_into_conducting_saturating_iron():
    conducting = current_document("20 A", backward_euler_steps=2)
    conducting["materials"]["iron"]["electrical_conductivity"] = "2e6 S/m"
    doc = Document.from_dict(conducting)
    doc.validate()
    found = [d for d in doc.diagnostics if d.code == "W-CURRENT-STEP"]
    assert [d.path for d in found] == [f"{C}.current"]
    assert "short ramp" in found[0].message and "backward_euler_steps to 2" not in found[0].message
    both = current_document("20 A")
    both["materials"]["iron"]["electrical_conductivity"] = "2e6 S/m"
    doc = Document.from_dict(both)
    doc.validate()
    (one,) = [d for d in doc.diagnostics if d.code == "W-CURRENT-STEP"]
    assert "backward_euler_steps to 2" in one.message and "short ramp" in one.message
    assert warnings_of(current_document("20 A", backward_euler_steps=2)) == []
    ramp = current_document({"waveform": "table", "time": {"unit": "s", "values": [0, 1e-5]},
                             "values": {"unit": "A", "values": [0, 20]}})
    ramp["materials"]["iron"]["electrical_conductivity"] = "2e6 S/m"
    assert warnings_of(ramp) == []


# ----------------------------------------------------------------------------- S13: the energy balance

def test_s13_the_energy_balance_in_the_summary(example, record_property):
    summary = example.summary()
    work = float(example.solved.source_work[-1])
    loss = float(np.trapezoid(example.joule_power, example.time))
    expected = (work - example.magnetic_energy[-1] - loss) / float(np.max(np.abs(example.solved.source_work)))
    balance = summary["relative_energy_balance"]["value"]
    record_property("S13", balance)
    assert summary["source_work_at_end"]["value"] == work
    assert abs(balance - expected) <= 1e-12
    assert abs(balance) <= 1e-2


# ----------------------------------------------------------------------------- S9, S12: explain, fix, the key

def test_s9_explain_and_fix(example, tmp_path, capsys):
    from simcase.cli import main
    data = _load(INRUSH)
    data["materials"]["iron"]["bh_model"]["saturation_flux_density"] = "1600mT"
    path = tmp_path / "inrush.json"
    path.write_text(json.dumps(data, indent=1), encoding="utf-8")
    assert main(["fix", "--in-place", str(path)]) == 0
    fixed = json.loads(path.read_text(encoding="utf-8"))
    assert fixed["materials"]["iron"]["bh_model"]["saturation_flux_density"] == "1600 mT"
    capsys.readouterr()
    assert main(["explain", "--json", str(path)]) == 0
    rows = {r["path"]: r for r in json.loads(capsys.readouterr().out)}
    assert rows[f"{M}.bh_model.saturation_flux_density"]["value"] == pytest.approx(1.6, rel=1e-15)
    assert rows[f"{M}.bh_model.initial_relative_permeability"]["value"] == 1000
    assert engine_sha(run(Document.from_dict(fixed), verbose=False).solved) == engine_sha(example.solved)


def test_s12_backward_euler_steps_reaches_the_engine():
    data = with_steps(_load(INRUSH), 40)
    data["physics"]["field"]["backward_euler_steps"] = 2
    r = result(data)
    assert r.summary()["backward_euler_steps"] == 2 and r.solved.backward_euler_steps == 2
    assert engine_sha(r.solved) == engine_sha(direct(data, backward_euler_steps=2))
    assert engine_sha(r.solved) != engine_sha(direct(data))


# ----------------------------------------------------------------------------- a Newton that stops

def test_a_saturable_newton_that_stops_is_refused_as_stopped_at_its_step(monkeypatch):
    """Registered 2026-12-23: the engine's saturable-iron Newton raises ValueError naming the step and time when it
    stops, which the kind gave as E-CONTRACT ("refused the document"). It is E-SOLVE-STOPPED at the physics entry,
    with the engine's words and one next step. Forced by tolerances the iteration cannot reach."""
    import galerkin._magnetostatics3d_common as common
    monkeypatch.setattr(common, "NEWTON_TOLERANCE", 0.0)
    monkeypatch.setattr(galerkin.transient_eddy_current3d, "NEWTON_FLOOR", 0.0)
    data = with_steps(sized(_load(INRUSH), 0), 2)
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(data), verbose=False)
    e, name = caught.value, next(iter(data["physics"]))
    assert e.code == "E-SOLVE-STOPPED" and e.path == f"physics.{name}", (e.code, e.path, str(e))
    assert f"physics.{name}: the saturable-iron Newton of the em.transient_eddy3d solve stopped; no result is " \
           "returned. The engine: step 1 (t = " in str(e), str(e)
    assert "Newton did not reach a free residual of 0" in str(e), str(e)
    assert str(e).endswith("Next step: take more study times around that time (a smaller time step), so that the "
                           "step starts nearer its solution"), str(e)


def test_the_stop_words_are_told_from_a_refusal_of_the_inputs():
    from simcase.em_transient_eddy3d import _stopped
    assert _stopped("step 3 (t = 0.001 s): Newton did not reach a free residual of 1e-10")
    assert _stopped("step 2 (t = 0.0005 s): nonfinite residual at Newton iteration 4")
    assert _stopped("the line search found no decrease of the energy after 30 halvings at Newton iteration 7")
    assert not _stopped("the cotree block is singular: the domain is not topologically trivial")
    assert not _stopped("step 1 (t = 0.001 s): the coil current is not finite")
