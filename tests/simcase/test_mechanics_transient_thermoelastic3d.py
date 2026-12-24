# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.transient_thermoelastic3d``: transient heat, then quasi-static thermal stress (the registered checks).

Registered before the implementation (2026-12-15); the scikit-fem comparison (TT4) is
``test_crosscheck_skfem_transient_thermoelastic3d.py``.

Case T. The box of ``test_mechanics_thermoelastic3d_p2.py``'s L1 (2 x 2 x 4 mm steel, k 50 W/(m K), E 200 GPa,
nu 0.3, alpha 12 ppm/K) with volumetric heat capacity C = 3.6e6 J/(m^3 K), initial 300 K, T = 300 K on z0, z1
insulated, rollers on x0, x1, y0, y1 and z0, stress free at 300 K, a uniform source Q = 2e8 W/m^3 from t = 0. With
kappa = k / C, tau = H^2 / kappa = 1.152 s and lambda_n = (2n - 1) pi / (2H):

    theta(z, t) = Q / k (H z - z^2 / 2) - sum_n b_n sin(lambda_n z) exp(-kappa lambda_n^2 t),  b_n = 2 Q / (k H lambda_n^3)

Derivation: theta_s = Q / k (H z - z^2 / 2) is the steady solution (theta_s(0) = 0, theta_s'(H) = 0); the rest
solves the source-free equation with theta(0) = 0, theta'(H) = 0, whose modes are sin(lambda_n z), and starts at
-theta_s. Integrating by parts twice with theta_s(0) = theta_s'(H) = 0 and theta_s'' = -Q / k gives
(2 / H) int_0^H theta_s sin(lambda_n z) dz = 2 Q / (k H lambda_n^3). Truncated after N = 400 terms the omitted
terms are at most (32 / pi^3) sum_{n > N} (2n - 1)^-3 = 4.0e-7 of the steady maximum Q H^2 / (2 k) at any z and
t >= 0 (each |sin| <= 1, each exponential <= 1), so below 1e-6. Window case Tw: the source on in [0, 0.3 tau],
theta_w(t) = theta(t) - theta(t - 0.3 tau) after it (superposition). The solid at each time is case L's closed form
with this theta: sigma_xx = sigma_yy = -E alpha theta / (1 - nu), sigma_zz = 0,
u_z = int_0^z alpha theta (1 + nu) / (1 - nu) dz (the series integrated term by term), F_x(x0) = -int sigma_xx dA.

Gates (registered): TT0 the temperatures of ``thermal.transient3d`` on the same heat keys, to the bit; TT1 one path
(galerkin called directly; the mesh and its read-back); TT2 at {0.05, 0.1, 0.2, 0.5, 1} tau, h = 0.25 mm,
dt = tau / 160, both routes: e_T <= 2e-2, e_sigma <= 5e-2, e_u <= 2e-2, e_F <= 2e-2, and on the extrude route the
least-squares slope of e_T(0.2 tau) and e_sigma(0.2 tau) against dt = tau / 20 ... tau / 160 >= 0.8; TT2w the window
(e_T <= 2e-2 and e_sigma <= 5e-2 at 0.2, 0.5 and 1 tau; at 0.5 tau case T's stress differs from Tw's by more than
10 e_sigma); TT3 the steady limit (the last of 41 times up to 50 tau against ``mechanics.thermoelastic3d``:
u, sigma and reactions within 1e-6); TT5 zero load gives exact zeros; TT6 refusals; TT7 one factorization. Gates not
met at the verdict are listed in ``NOT_MET`` with their values and printed, not asserted.
"""
import copy
import hashlib
import io
import json

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import (Document, DocumentError, build_thermal3d_mesh, mesh3d_from_arrays, mesh3d_to_arrays,  # noqa: E402
                     run)

import test_mechanics_thermoelastic3d as TS  # noqa: E402
import test_mechanics_thermoelastic3d_p2 as P2  # noqa: E402

KIND = "mechanics.transient_thermoelastic3d"
K, E, NU, ALPHA, Q, H = 50.0, 200e9, 0.3, 12e-6, 2e8, 4e-3
C = 3.6e6
TAU = H * H * C / K
TERMS = 400
TIMES_OF_INTEREST = (0.05, 0.1, 0.2, 0.5, 1.0)
CARD_CAPACITY = {"silicon": 1.66e6, "silicon_dioxide": 1.75e6, "copper": 3.45e6}
#: (check, route): the value measured at the verdict for a registered gate it did not meet; printed, not asserted
NOT_MET = {("TT2 slope e_sigma(0.2 tau)", "extrude"): 0.262}


class Series:
    """Case T (``window`` None) or Tw (the source off after ``window`` s)."""

    def __init__(self, window=None, terms=TERMS):
        n = np.arange(1, terms + 1)
        self.lam = (2 * n - 1) * np.pi / (2 * H)
        self.b = 2 * Q / (K * H * self.lam ** 3)
        self.window = window
        self.c1 = ALPHA * (1 + NU) / (1 - NU)

    def _on(self, z, t, integral):
        z = np.asarray(z, dtype=float)[..., None]
        decay = np.exp(-K / C * self.lam ** 2 * t)
        if integral:
            steady = Q / K * (H * z[..., 0] ** 2 / 2 - z[..., 0] ** 3 / 6)
            return steady - (self.b * decay * (1 - np.cos(self.lam * z)) / self.lam).sum(axis=-1)
        return Q / K * (H * z[..., 0] - z[..., 0] ** 2 / 2) - (self.b * decay * np.sin(self.lam * z)).sum(axis=-1)

    def _value(self, z, t, integral=False):
        out = self._on(z, t, integral)
        if self.window is not None and t > self.window:
            out = out - self._on(z, t - self.window, integral)
        return out

    def theta(self, z, t):
        return self._value(z, t)

    def uz(self, z, t):
        return self.c1 * self._value(z, t, integral=True)

    def side_force(self, t, width=P2.WIDTH):
        return E * ALPHA / (1 - NU) * width * float(self._value(np.array([H]), t, integral=True)[0])


def test_the_series_checks_itself():
    s = Series()
    z = np.linspace(0, H, 4001)
    dz = z[1] - z[0]
    for t in (0.05 * TAU, 0.2 * TAU, TAU):
        dt = 1e-6 * TAU
        theta = s.theta(z, t)
        rate = (s.theta(z, t + dt) - s.theta(z, t - dt)) / (2 * dt)
        laplace = np.gradient(np.gradient(theta, dz), dz)
        residual = C * rate - K * laplace - Q
        assert np.abs(residual[3:-3]).max() <= 1e-6 * Q * 50              # finite differences of the series
        assert abs(theta[0]) <= 1e-12 * theta.max()
        assert abs((theta[-1] - theta[-2]) / dz) <= 1e-3 * Q * H / K
        du = np.gradient(s.uz(z, t), dz)[2:-2]
        assert np.abs(du - s.c1 * theta[2:-2]).max() <= 1e-6 * s.c1 * theta.max()
    assert np.abs(s.theta(z, 0.0)).max() <= 1e-6 * Q * H * H / (2 * K)
    n = np.arange(TERMS + 1, 200_000)
    assert 32 / np.pi ** 3 * np.sum((2 * n - 1.0) ** -3) <= 1e-6


# ----------------------------------------------------------------------------- documents

def case_t(route, size_mm, times, window=None):
    doc, tags = P2.layered(P2.L1, route, size_mm)
    p = doc["physics"]["s"]
    p.update(type=KIND, initial_temperature="300 K")
    p.pop("convection")
    p["heat_source_density"] = f"{Q:g} W/m^3"
    if window is not None:
        p["heat_source_window"] = [f"{window[0]!r} s", f"{window[1]!r} s"]
    doc["materials"]["m0"]["volumetric_heat_capacity"] = f"{C:g} J/(m^3 K)"
    doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [float(t) for t in times]}}
    return doc, tags


def uniform(steps, end=TAU):
    return [end * i / steps for i in range(steps + 1)]


def heat_only(doc):
    out = copy.deepcopy(doc)
    p = next(iter(out["physics"].values()))
    for key in ("stress_free_temperature", "supports"):
        p.pop(key)
    p["type"] = "thermal.transient3d"
    out["materials"] = {m: {k: v for k, v in spec.items() if k in ("thermal_conductivity", "volumetric_heat_capacity")}
                        for m, spec in out["materials"].items()}
    return out


def card1_transient(times=None):
    doc = TS.card1()
    p = doc["physics"]["stress"]
    p.update(type=KIND, initial_temperature="300 K", heat_source_window=["0.0001 s", "0.0005 s"])
    for m, c in CARD_CAPACITY.items():
        doc["materials"][m]["volumetric_heat_capacity"] = f"{c:g} J/(m^3 K)"
    doc["study"] = {"type": "transient", "time": {"unit": "s", "values": times or
                                                 [0, 1e-5, 2e-5, 5e-5, 1e-4, 1.5e-4, 2e-4, 3e-4, 4e-4, 5e-4, 7e-4, 1e-3]}}
    return doc


# ----------------------------------------------------------------------------- errors

def errors(result, tags, series, indices):
    """{time index: (e_T, e_u, e_sigma, e_F)} at the requested study times."""
    x = np.asarray(result.node_coordinates)
    mesh = result.mesh
    bary, weights = P2._tet_rule()
    points = np.einsum("pa,tad->tpd", bary, mesh.nodes[mesh.tets])
    volume = mesh.volumes()
    out = {}
    grid = np.linspace(0.0, H, 20001)          # the series on a grid of 0.2 um, interpolated (error ~1e-9 of the rise)
    for k in indices:
        t = float(result.time[k])
        on_grid = series.theta(grid, t)
        theta = np.interp(x[:, 2], grid, on_grid)
        rise = on_grid.max()
        e_t = np.abs(result.temperature[k] - 300.0 - theta).max() / rise
        uz = np.interp(x[:, 2], grid, series.uz(grid, t))
        u = np.zeros_like(x)
        u[:, 2] = uz
        e_u = np.abs(result.displacement[k] - u).max() / np.abs(uz).max()
        sxx = -E * ALPHA / (1 - NU) * (np.interp(points[..., 2], grid, on_grid) @ weights)
        exact = np.zeros((mesh.num_tets, 3, 3))
        exact[:, 0, 0] = exact[:, 1, 1] = sxx
        diff = result.stress[k] - exact
        e_s = np.sqrt((volume * (diff ** 2).sum(axis=(1, 2))).sum() / (volume * (exact ** 2).sum(axis=(1, 2))).sum())
        f = series.side_force(t)
        want = {tags["x0"]: [f, 0, 0], tags["x1"]: [-f, 0, 0], tags["y0"]: [0, f, 0], tags["y1"]: [0, -f, 0],
                tags["z0"]: [0, 0, 0]}
        got = result.reaction_force_by_support()
        e_f = max(np.abs(got[key][k] - v).max() for key, v in want.items()) / abs(f)
        out[k] = (e_t, e_u, e_s, e_f)
    return out


def gate(name, route, value, ok):
    print(f"{name} {route} = {value:.4g}: {'met' if ok else 'registered, not met'}")
    if (name, route) not in NOT_MET:
        assert ok, (name, route, value)


# ----------------------------------------------------------------------------- TT0, TT1

def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes())
    return h.hexdigest()


@pytest.mark.parametrize("which", ["card1", "case T"])
def test_tt0_the_temperatures_are_thermal_transient3d_to_the_bit(which):
    doc = card1_transient() if which == "card1" else case_t("meshloom", 0.5, uniform(20))[0]
    ours = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    heat = run(Document.from_dict(heat_only(doc)), verbose=False)
    assert _sha(ours.temperature) == _sha(heat.temperature)
    assert _sha(ours.heat.reaction_heat_rate) == _sha(heat.reaction_heat_rate)
    assert np.array_equal(ours.time, heat.time)


def test_tt1_one_path_galerkin_directly_and_the_mesh_read_back():
    from galerkin.thermoelasticity3d import ThermoelasticOperator3D, solve_thermoelasticity_3d
    from galerkin.transient_heat3d import solve_transient_heat_3d
    from simcase.mechanics_transient3d import solve_transient_thermoelastic3d
    doc = card1_transient()
    result = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    built = build_thermal3d_mesh(copy.deepcopy(doc))
    mesh = built.mesh
    names = mesh.region_names
    material = {"silicon": "silicon", "silicon_dioxide": "silicon_dioxide", "via": "copper"}
    k, e, nu, alpha = ({r: TS.CARD_MATERIALS[material[r]][i] for r in names} for i in range(4))
    times = np.array(doc["study"]["time"]["values"], dtype=float)
    z0 = np.unique(mesh.tagged_faces["z0"])

    def source(midpoint):
        on = 1e-4 < midpoint < 5e-4
        return {r: (1e15 if (r == "via" and on) else 0.0) for r in names}
    heat = solve_transient_heat_3d(mesh, thermal_conductivity=k,
                                   volumetric_heat_capacity={r: CARD_CAPACITY[material[r]] for r in names},
                                   time=times, initial_temperature=np.full(mesh.num_nodes, 300.0),
                                   prescribed_temperature={int(n): 300.0 for n in z0}, heat_source_density=source,
                                   convection={"z1": (1000.0, 300.0)})
    assert _sha(heat.temperature) == _sha(result.temperature)
    fixed = {(int(n), c): 0.0 for n in z0 for c in range(3)}
    fixed.update({(int(n), 0): 0.0 for n in np.unique(mesh.tagged_faces["x0"])})
    fixed.update({(int(n), 1): 0.0 for n in np.unique(mesh.tagged_faces["y0"])})
    fixed = dict(sorted(fixed.items()))
    op = ThermoelasticOperator3D(mesh, youngs_modulus=e, poisson_ratio=nu, prescribed_displacement=fixed)
    for i, temperature in enumerate(heat.temperature):
        solid = op.solve(temperature=temperature, stress_free_temperature=300.0, linear_expansion_coefficient=alpha)
        fresh = solve_thermoelasticity_3d(mesh, temperature=temperature, stress_free_temperature=300.0,
                                          linear_expansion_coefficient=alpha, youngs_modulus=e, poisson_ratio=nu,
                                          prescribed_displacement=fixed)
        want = _sha(solid.displacement, solid.stress, solid.reaction_force)
        assert want == _sha(fresh.displacement, fresh.stress, fresh.reaction_force)
        assert want == _sha(result.displacement[i], result.stress[i], result.reaction_force[i])
    buf = io.BytesIO()
    np.savez(buf, **mesh3d_to_arrays(built, copy.deepcopy(doc)))
    buf.seek(0)
    with np.load(buf) as f:
        back = mesh3d_from_arrays({key: f[key] for key in f.files}, copy.deepcopy(doc))
    for m in (built, back):
        other = solve_transient_thermoelastic3d(Document.from_dict(copy.deepcopy(doc)), m, verbose=False)
        assert _sha(other.temperature, other.displacement, other.stress, other.reaction_force) == \
            _sha(result.temperature, result.displacement, result.stress, result.reaction_force)
        assert {k: v for k, v in other.summary().items() if k != "timing"} == \
            {k: v for k, v in result.summary().items() if k != "timing"}


# ----------------------------------------------------------------------------- TT2, TT2w

_RUNS = {}


def _case(route, steps, window=None):
    key = (route, steps, window)
    if key not in _RUNS:
        doc, tags = case_t(route, 0.25, uniform(steps), window)
        _RUNS[key] = (run(Document.from_dict(doc), verbose=False), tags)
    return _RUNS[key]


@pytest.mark.parametrize("route", P2.ROUTES)
def test_tt2_case_t_against_the_series_at_five_times(route):
    result, tags = _case(route, 160)
    found = errors(result, tags, Series(), [round(f * 160) for f in TIMES_OF_INTEREST])
    for k, (e_t, e_u, e_s, e_f) in found.items():
        print("TT2", route, f"t = {k / 160:g} tau", json.dumps({"eT": e_t, "eu": e_u, "es": e_s, "eF": e_f}))
        gate(f"TT2 e_T({k / 160:g} tau)", route, e_t, e_t <= 2e-2)
        gate(f"TT2 e_sigma({k / 160:g} tau)", route, e_s, e_s <= 5e-2)
        gate(f"TT2 e_u({k / 160:g} tau)", route, e_u, e_u <= 2e-2)
        gate(f"TT2 e_F({k / 160:g} tau)", route, e_f, e_f <= 2e-2)


def test_tt2_time_convergence_on_the_extrude_route():
    rows = []
    for steps in (20, 40, 80, 160):
        result, tags = _case("extrude", steps)
        e_t, _e_u, e_s, _e_f = errors(result, tags, Series(), [steps // 5])[steps // 5]
        rows.append((TAU / steps, e_t, e_s))
        print("TT2 dt", steps, e_t, e_s)
    dt = np.log([r[0] for r in rows])
    for i, name in ((1, "e_T"), (2, "e_sigma")):
        slope = float(np.polyfit(dt, np.log([r[i] for r in rows]), 1)[0])
        gate(f"TT2 slope {name}(0.2 tau)", "extrude", slope, slope >= 0.8)


def test_tt2_time_order_on_one_mesh():
    """Registered after TT2's stress slope, measured against the closed form, was hidden by the spatial error: the
    differences of runs with dt and dt / 2 on the same mesh at 0.2 tau, relative to the finest run's largest
    magnitude (temperature rise, stress), fall by a ratio whose log2 lies in [0.8, 1.2]. It does not detect a stress
    taken one step behind the temperature (orders 0.989 and 0.995); TT1 and TT2 do."""
    fields = []
    for steps in (20, 40, 80, 160):
        result, _ = _case("extrude", steps)
        fields.append((result.temperature[steps // 5] - 300.0, result.stress[steps // 5]))
    for i, name in ((0, "T"), (1, "sigma")):
        size = np.abs(fields[-1][i]).max()
        gaps = [np.abs(a[i] - b[i]).max() / size for a, b in zip(fields[:-1], fields[1:])]
        orders = np.log2(np.array(gaps[:-1]) / np.array(gaps[1:]))
        print("TT2 same mesh", name, gaps, orders)
        assert np.all((orders >= 0.8) & (orders <= 1.2)), (name, gaps, orders)


def test_tt2w_the_source_window():
    window = (0.0, 0.3 * TAU)
    windowed, tags = _case("extrude", 160, window)
    always, _ = _case("extrude", 160)
    found = errors(windowed, tags, Series(window=0.3 * TAU), [32, 80, 160])
    for k, (e_t, _e_u, e_s, _e_f) in found.items():
        print("TT2w", f"t = {k / 160:g} tau", e_t, e_s)
        gate(f"TT2w e_T({k / 160:g} tau)", "extrude", e_t, e_t <= 2e-2)
        gate(f"TT2w e_sigma({k / 160:g} tau)", "extrude", e_s, e_s <= 5e-2)
    gap = np.abs(always.stress[80] - windowed.stress[80]).max() / np.abs(windowed.stress[80]).max()
    gate("TT2w window effect at 0.5 tau / e_sigma", "extrude", gap / found[80][2], gap > 10 * found[80][2])


# ----------------------------------------------------------------------------- TT3

def _geometric(end):
    return [0.0] + [float(v) for v in np.geomspace(1e-3 * end / 50, end, 40)]


def _steady(doc):
    out = copy.deepcopy(doc)
    p = next(iter(out["physics"].values()))
    for key in ("initial_temperature", "heat_source_window"):
        p.pop(key, None)
    p["type"] = "mechanics.thermoelastic3d"
    out.pop("study")
    for spec in out["materials"].values():
        spec.pop("volumetric_heat_capacity")
    return out


@pytest.mark.parametrize("which", ["case T", "card1"])
def test_tt3_the_last_state_is_the_steady_kind(which):
    if which == "case T":
        doc, _tags = case_t("meshloom", 0.5, _geometric(50 * TAU))
    else:
        doc = card1_transient(_geometric(50 * (4e-6) ** 2 * max(CARD_CAPACITY[m] / TS.CARD_MATERIALS[m][0]
                                                               for m in CARD_CAPACITY)))
        doc["physics"]["stress"].pop("heat_source_window")
    transient = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    steady = run(Document.from_dict(_steady(doc)), verbose=False)
    assert np.array_equal(transient.mesh.nodes, steady.mesh.nodes)
    u = np.abs(transient.displacement[-1] - steady.displacement).max() / np.abs(steady.displacement).max()
    s = np.abs(transient.stress[-1] - steady.stress).max() / np.abs(steady.stress).max()
    forces = steady.reaction_force_by_support()
    largest = max(np.abs(v).max() for v in forces.values())
    f = max(np.abs(transient.reaction_force_by_support()[k][-1] - v).max() for k, v in forces.items()) / largest
    print("TT3", which, u, s, f)
    gate(f"TT3 {which} u", "meshloom", u, u <= 1e-6)
    gate(f"TT3 {which} sigma", "meshloom", s, s <= 1e-6)
    gate(f"TT3 {which} reactions", "meshloom", f, f <= 1e-6)


# ----------------------------------------------------------------------------- TT5, TT6, TT7

def test_tt5_no_load_gives_exact_zeros():
    doc, _tags = case_t("meshloom", 0.5, uniform(5))
    doc["physics"]["s"].pop("heat_source_density")
    result = run(Document.from_dict(doc), verbose=False)
    assert not np.any(result.displacement) and not np.any(result.stress) and not np.any(result.reaction_force)
    assert all(not np.any(v) for v in result.reaction_force_by_support().values())


def _refused(doc):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    codes = [(d.code, d.path) for d in (err.value.diagnostics or [])] + [(err.value.code, err.value.path)]
    return err.value, codes


def test_tt6_refusals_before_any_solve(monkeypatch):
    import galerkin.transient_heat3d as gh
    monkeypatch.setattr(gh, "solve_transient_heat_3d", lambda *a, **k: pytest.fail("solved"))
    base, _tags = case_t("meshloom", 0.5, uniform(5))
    doc = copy.deepcopy(base)
    doc["physics"]["s"]["element_order"] = 2
    _exc, codes = _refused(doc)
    assert ("E-CONTRACT", "physics.s.element_order") in codes, codes
    doc = copy.deepcopy(base)
    doc["physics"]["s"]["supports"]["nowhere"] = "fixed"
    _exc, codes = _refused(doc)
    assert any(p == "physics.s.supports.nowhere" for _c, p in codes), codes
    doc = copy.deepcopy(base)
    doc["physics"]["s"]["supports"] = {"z0": "roller"}
    exc, codes = _refused(doc)
    assert ("E-CONTRACT", "physics.s.supports") in codes and "free to move or turn in 3 independent ways" in str(exc)
    doc = copy.deepcopy(base)
    del doc["materials"]["m0"]["youngs_modulus"]
    _exc, codes = _refused(doc)
    assert any(c == "E-PROPERTY-MISSING" for c, _p in codes), codes
    doc = copy.deepcopy(base)
    doc["study"] = {"type": "single"}
    _exc, codes = _refused(doc)
    assert codes
    doc = copy.deepcopy(base)
    doc["physics"]["s"]["inward_heat_flux"] = {"z1": "1 W/m^2", "nowhere": "1 W/m^2"}
    exc, codes = _refused(doc)
    assert any(p == "physics.s.inward_heat_flux.nowhere" for _c, p in codes), codes
    assert "thermal.transient3d" not in str(exc)
    import simcase.mechanics_transient3d as mt
    monkeypatch.setattr(mt, "MAXIMUM_SOLID_VALUES", 1000)
    exc, codes = _refused(card1_transient())
    assert ("E-MESH-COUNT", "mesh.element_size") in codes
    assert "stored displacement, reaction, strain and stress values; the limit is 1,000" in str(exc)


def test_tt7_the_elastic_stage_factors_once(monkeypatch):
    import galerkin._elasticity3d as el
    count = []
    inner = el._definite_factor
    monkeypatch.setattr(el, "_definite_factor", lambda operator, dissected: count.append(1) or inner(operator, dissected))
    result, _tags = _case("extrude", 160)
    count.clear()
    doc, _tags = case_t("extrude", 0.25, uniform(160))
    again = run(Document.from_dict(doc), verbose=False)
    print("TT7 factorizations", len(count), "times", len(again.time))
    assert len(count) == 1
    assert _sha(again.stress) == _sha(result.stress)
