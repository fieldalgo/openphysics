# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Phase change over several material regions (galerkin.phase_change.solve_phase_change_heat_regions).

Registered on 2026-12-22 before the region code (R1-R6, both OpenBLAS kernels):
- R1 one region equals the single-material solve within 1e-12 relative (P1, P2, P4 cases).
- R2 contact melting: a hot inert substrate against a solid phase-change material, against the similarity
  solution (erfc in the substrate, erf in the liquid, erfc in the solid, a constant contact temperature T_c, a front
  2 lambda sqrt(alpha_l t)), written here from the closed form. n = 400 cells per half, 800 steps to 0.25 s, lumped
  mass: front e_s <= 1e-2, T_c within 1e-2 of (T_w - T_m), temperature L2 <= 5e-3 and nodal max <= 2e-2 of
  (T_w - T_i). n = 100 and 200 are reported. Reported too: one interface node's mixture law written out by hand
  (H, T and f), and a node shared by two regions with different melting temperatures.
- R3 per step, the heat entering the two regions sums to zero within 1e-12 of the step's largest region rate.
- R4 k(T) tables, two inert layers between fixed walls at steady state: nodal max <= 1e-4 of the wall difference at
  n = 200, pairwise orders >= 1.8 at n = 50, 100, 200.
- R5 two inert regions, consistent mass, against solve_transient_heat with the same region tables: 1e-10.
- R6 refusals.
"""
import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import erf, erfc

from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.phase_change import (PhaseChangeConvergenceError, solve_phase_change_heat,
                                   solve_phase_change_heat_regions)
from galerkin.transient_heat import solve_transient_heat

import test_phase_change as single

TM, TI, TW = 273.15, 263.15, 300.0
KW, CW = 4.0, 2.0
KS, CS, KL, CL, L = 2.0, 1.5, 1.0, 1.0, 10.0
PCM = {"thermal_conductivity": {"solid": KS, "liquid": KL}, "volumetric_heat_capacity": {"solid": CS, "liquid": CL},
       "volumetric_latent_heat": L, "solidus_temperature": TM, "liquidus_temperature": TM}
SUBSTRATE = {"thermal_conductivity": KW, "volumetric_heat_capacity": CW}


def lumped_weights(mesh, select=None):
    w = np.zeros(mesh.num_nodes)
    tri = mesh.triangles if select is None else mesh.triangles[select]
    area = mesh.areas() if select is None else mesh.areas()[select]
    np.add.at(w, tri.ravel(), np.repeat(area / 3.0, 3))
    return w


def with_regions(mesh, index, names):
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, regions=index, region_names=names)


# ---- R2: contact melting, the similarity solution from its closed form ------------------------------------------

class Contact:
    """Hot inert substrate (x < 0) against a solid PCM (x > 0), isothermal melting at TM."""

    def __init__(self):
        self.aw, self.as_, self.al = KW / CW, KS / CS, KL / CL
        self.nu = np.sqrt(self.al / self.as_)
        self.ew, self.el = np.sqrt(KW * CW), np.sqrt(KL * CL)
        self.lam = brentq(self._stefan, 1e-6, 5.0)
        self.Tc = self._contact(self.lam)

    def _contact(self, lam):              # interface flux continuity
        b = self.el / erf(lam)
        return (self.ew * TW + b * TM) / (self.ew + b)

    def _stefan(self, lam):               # L ds/dt = q_liquid - q_solid at the front
        Tc = self._contact(lam)
        q_l = KL * (Tc - TM) * np.exp(-lam**2) / (erf(lam) * np.sqrt(np.pi * self.al))
        q_s = KS * (TM - TI) * np.exp(-(lam * self.nu)**2) / (erfc(lam * self.nu) * np.sqrt(np.pi * self.as_))
        return L * lam * np.sqrt(self.al) - (q_l - q_s)

    def front(self, t):
        return 2.0 * self.lam * np.sqrt(self.al * t)

    def temperature(self, x, t):
        s = self.front(t)
        substrate = self.Tc + (TW - self.Tc) * erf(-x / (2 * np.sqrt(self.aw * t)))
        liquid = self.Tc + (TM - self.Tc) * erf(x / (2 * np.sqrt(self.al * t))) / erf(self.lam)
        solid = TI + (TM - TI) * erfc(x / (2 * np.sqrt(self.as_ * t))) / erfc(self.lam * self.nu)
        return np.where(x < 0, substrate, np.where(x < s, liquid, solid))


CONTACT = Contact()
HALF, T_END = 6.0, 0.25


def contact_mesh(n):
    base = rectangle_mesh(2 * HALF, HALF / n, 2 * n, 1)
    nodes = base.nodes.copy()
    nodes[:, 0] -= HALF
    centroid = nodes[base.triangles].mean(axis=1)[:, 0]
    mesh = Mesh(nodes, base.triangles, base.boundary, base.boundary_edges, regions=(centroid > 0).astype(int),
                region_names=["substrate", "pcm"])
    return mesh, HALF / n


def contact(n, steps):
    mesh, height = contact_mesh(n)
    x = mesh.nodes[:, 0]
    interface = np.isclose(x, 0.0)
    T0 = np.where(x < 0, TW, TI)
    T0[interface] = CONTACT.Tc              # the shared node starts at the contact temperature
    r = solve_phase_change_heat_regions(mesh, regions={"substrate": SUBSTRATE, "pcm": PCM},
                                        time=np.linspace(0.0, T_END, steps + 1), initial_temperature=T0,
                                        prescribed_temperature={})
    w = lumped_weights(mesh)
    T, exact = r.temperature[-1], CONTACT.temperature(x, T_END)
    s = CONTACT.front(T_END)
    ell = float(r.melted_area[-1, 1] / height)
    return dict(result=r, mesh=mesh, e_s=abs(ell - s) / s,
                Tc=abs(float(T[interface].mean()) - CONTACT.Tc) / (TW - TM),
                l2=float(np.sqrt((w * (T - exact)**2).sum() / w.sum()) / (TW - TI)),
                max=float(np.abs(T - exact).max() / (TW - TI)))


def test_contact_reference_satisfies_its_interface_and_stefan_conditions():
    t, eps = 0.1, 1e-7
    c = CONTACT
    q_sub = -KW * (c.temperature(np.array([0.0]), t)[0] - c.temperature(np.array([-eps]), t)[0]) / eps
    q_liq = -KL * (c.temperature(np.array([eps]), t)[0] - c.temperature(np.array([0.0]), t)[0]) / eps
    assert q_sub == pytest.approx(q_liq, rel=1e-5)
    s = c.front(t)
    latent = L * c.lam * np.sqrt(c.al / t)
    liquid = (c.temperature(np.array([s - eps]), t)[0] - TM) / eps
    solid = (c.temperature(np.array([s + eps]), t)[0] - TM) / eps
    assert latent == pytest.approx(KL * liquid + KS * solid, rel=1e-5)
    assert all(8 * np.sqrt(a * T_END) <= HALF for a in (c.aw, c.as_, c.al))


@pytest.mark.slow
def test_r2_contact_melting_against_the_similarity_solution(record_property):
    runs = {n: contact(n, 2 * n) for n in (100, 200, 400)}
    for n, run in runs.items():
        print(f"R2 n={n}: e_s {run['e_s']:.3e}, T_c {run['Tc']:.3e}, L2 {run['l2']:.3e}, max {run['max']:.3e}, "
              f"iterations {int(run['result'].iteration_count.sum())}")
        record_property(f"r2_n{n}", {k: run[k] for k in ("e_s", "Tc", "l2", "max")})
    finest = runs[400]
    assert finest["e_s"] <= 1e-2 and finest["Tc"] <= 1e-2
    assert finest["l2"] <= 5e-3 and finest["max"] <= 2e-2


def test_r3_heat_entering_the_two_regions_sums_to_zero(record_property):
    """R3. Insulated ends, so each region's storage rate is the heat entering it through the interface.

    As first run, each rate was the difference of the region's stored-heat totals between saved times: 2.09e-12 of
    the step's largest rate (registered, not met in that form). Cause, measured: the totals are about 1e4 times a
    step's change, and every node's region enthalpy was rebuilt from T. Post hoc: a node inside one region keeps its
    own enthalpy (the totals form now gives 5.4e-13), and the rate is taken per node, sum_i w_i^r (H_r,i - H_r,i
    old)/dt, the region's own storage term; that form is asserted here at the registered 1e-12.
    """
    from galerkin._phase_change_regions import NodeLaw, RegionLaw
    run = contact(100, 200)
    r, mesh = run["result"], run["mesh"]
    stored = r.latent_heat_per_depth + r.sensible_heat_per_depth          # (Nt, 2) per region
    dt = np.diff(r.time)
    totals = np.diff(stored, axis=0) / dt[:, None]
    record_property("r3_totals_form", float(np.max(np.abs(totals.sum(axis=1)) / np.abs(totals).max(axis=1))))
    W = np.array([lumped_weights(mesh, mesh.regions == k) for k in range(2)])
    substrate_nodes = np.unique(mesh.triangles[mesh.regions == 0])
    laws = [RegionLaw("substrate", SUBSTRATE, float(np.mean(r.temperature[0][substrate_nodes]))),
            RegionLaw("pcm", PCM, None)]
    node = NodeLaw(laws, W)
    H = [node.region_enthalpy(h, t)[0] for h, t in zip(r.volumetric_enthalpy, r.temperature)]
    entering = np.array([(W * (H[i + 1] - H[i])).sum(axis=1) / dt[i] for i in range(len(dt))])
    largest = np.abs(entering).max(axis=1)
    worst = float(np.max(np.abs(entering.sum(axis=1)) / largest))
    print(f"R3: per-node form {worst:.2e}")
    record_property("r3_per_node_form", worst)
    assert worst <= 1e-12
    assert np.all(entering[:, 0] < 0) and np.all(entering[:, 1] > 0)    # the substrate gives, the PCM takes
    assert np.allclose(stored.sum(axis=1), r.stored_heat_per_depth, rtol=1e-12, atol=0)


def test_r2_interface_node_mixture_law_by_hand():
    """One interface node of the contact mesh: its H(T) written out from the two lumped shares, then inverted."""
    from galerkin._phase_change_regions import NodeLaw, RegionLaw
    mesh, _ = contact_mesh(4)
    x = mesh.nodes[:, 0]
    i = int(np.flatnonzero(np.isclose(x, 0.0))[0])
    w_sub = lumped_weights(mesh, mesh.regions == 0)
    w_pcm = lumped_weights(mesh, mesh.regions == 1)
    a_sub, a_pcm = w_sub[i] / (w_sub[i] + w_pcm[i]), w_pcm[i] / (w_sub[i] + w_pcm[i])
    t_ref = 290.0
    laws = [RegionLaw("substrate", SUBSTRATE, t_ref), RegionLaw("pcm", PCM, None)]
    node = NodeLaw(laws, np.array([w_sub, w_pcm]))

    def by_hand(T):                        # H_bar(T) off the plateau, and the plateau's two ends at TM
        h_sub = CW * (T - t_ref)
        h_pcm = CS * (T - TM) if T < TM else L + CL * (T - TM)
        return a_sub * h_sub + a_pcm * h_pcm

    lo, hi = a_sub * CW * (TM - t_ref), a_sub * CW * (TM - t_ref) + a_pcm * L
    for T in (260.0, 270.0, 280.0, 300.0):
        H = np.zeros(mesh.num_nodes)
        H[i] = by_hand(T)
        T_back = node.temperature(H)[0][i]
        assert T_back == pytest.approx(T, abs=1e-12)
    for share in (0.0, 0.25, 0.5, 1.0):
        H = np.zeros(mesh.num_nodes)
        H[i] = lo + share * (hi - lo)
        T_at, dT = node.temperature(H)
        assert T_at[i] == TM
        f = node.fractions(H, T_at)
        assert f[1, i] == pytest.approx(share, abs=1e-14) and f[0, i] == 0.0
        if 0.0 < share < 1.0:
            assert dT[i] == 0.0


def test_r2_a_node_between_two_melting_temperatures():
    """Two isothermal regions with different T_m meet at one node: two plateaus in its H(T), both inverted."""
    from galerkin._phase_change_regions import NodeLaw, RegionLaw
    mesh = rectangle_mesh(2.0, 0.5, 4, 1)
    centroid = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0]
    index = (centroid > 1.0).astype(int)
    a = dict(PCM, solidus_temperature=270.0, liquidus_temperature=270.0)
    b = dict(PCM, volumetric_latent_heat=20.0, solidus_temperature=280.0, liquidus_temperature=280.0)
    laws = [RegionLaw("a", a, None), RegionLaw("b", b, None)]
    wa, wb = lumped_weights(mesh, index == 0), lumped_weights(mesh, index == 1)
    node = NodeLaw(laws, np.array([wa, wb]))
    i = int(np.flatnonzero(np.isclose(mesh.nodes[:, 0], 1.0))[0])
    sa, sb = wa[i] / (wa[i] + wb[i]), wb[i] / (wa[i] + wb[i])
    assert node.count[i] == 2
    # a's plateau starts at H_bar = sb * H_b(270) and is sa * 10 high; b's starts at sa * (10 + CL * 10)
    start_a = sb * CS * (270.0 - 280.0)
    start_b = sa * (10.0 + CL * 10.0)
    for start, height, Tm, region in ((start_a, sa * 10.0, 270.0, 0), (start_b, sb * 20.0, 280.0, 1)):
        H = np.zeros(mesh.num_nodes)
        H[i] = start + 0.5 * height
        T, _ = node.temperature(H)
        assert T[i] == pytest.approx(Tm, abs=0)
        assert node.fractions(H, T)[region, i] == pytest.approx(0.5, abs=1e-14)
    r = solve_phase_change_heat_regions(with_regions(mesh, index, ["a", "b"]), regions={"a": a, "b": b},
                                        time=np.linspace(0.0, 0.5, 21),
                                        initial_temperature=np.full(mesh.num_nodes, 260.0), prescribed_temperature={},
                                        inward_heat_flux={"left": 60.0, "right": 60.0})
    assert np.all(np.isfinite(r.temperature)) and r.latent_heat_per_depth[-1].sum() > 0


# ---- R1: one region = the single-material solve -------------------------------------------------------------------

def _neumann_two_phase(n):
    mesh, _height = single.strip(4.0, n)
    x = mesh.nodes[:, 0]
    ref = single.TWO
    common = dict(time=np.linspace(single.T0, single.T1, 2 * n + 1), initial_temperature=ref.temperature(x, single.T0),
                  prescribed_temperature={int(i): single.TW for i in mesh.boundary["left"]})
    material = dict(thermal_conductivity={"solid": ref.ks, "liquid": ref.kl},
                    volumetric_heat_capacity={"solid": ref.cs, "liquid": ref.cl}, volumetric_latent_heat=ref.L,
                    solidus_temperature=single.TM, liquidus_temperature=single.TM)
    return mesh, material, common


def _one_region_cases():
    m2, mat2, com2 = _neumann_two_phase(200)
    one = rectangle_mesh(1.0, 1.0 / 100, 100, 1)
    x = one.nodes[:, 0]
    ref1 = single.ONE
    mat1 = dict(thermal_conductivity=ref1.kl, volumetric_heat_capacity=ref1.cl, volumetric_latent_heat=ref1.L,
                solidus_temperature=single.TM, liquidus_temperature=single.TM)
    com1 = dict(time=np.linspace(single.T0, single.T1, 201), initial_temperature=ref1.temperature(x, single.T0),
                prescribed_temperature={int(i): single.TW for i in one.boundary["left"]})
    p4 = rectangle_mesh(1.0, 0.5, 8, 4)
    mat4 = dict(thermal_conductivity={"solid": 2.0, "liquid": 1.0}, volumetric_heat_capacity={"solid": 1.5, "liquid": 1.0},
                volumetric_latent_heat=10.0, solidus_temperature=TM, liquidus_temperature=TM)
    com4 = dict(time=np.linspace(0.0, 1.0, 21), initial_temperature=np.full(p4.num_nodes, 270.0),
                prescribed_temperature={}, heat_source_density=30.0, inward_heat_flux={"top": 20.0},
                convection={"right": (5.0, 293.15)})
    return {"P1": (one, mat1, com1), "P2": (m2, mat2, com2), "P4": (p4, mat4, com4)}


@pytest.mark.parametrize("case", ["P1", "P2", "P4"])
def test_r1_one_region_equals_the_single_material_solve(case):
    mesh, material, common = _one_region_cases()[case]
    single = solve_phase_change_heat(mesh, **material, **common)
    region = solve_phase_change_heat_regions(with_regions(mesh, np.zeros(mesh.num_triangles, int), ["pcm"]),
                                             regions={"pcm": material}, **common)
    for name in ("temperature", "volumetric_enthalpy", "liquid_fraction", "heat_flux", "reaction_heat_rate_per_depth",
                 "heat_storage_rate_per_depth", "stored_heat_per_depth"):
        a, b = getattr(single, name), getattr(region, name)
        assert np.abs(a - b).max() <= 1e-12 * np.abs(a).max(), name
    assert region.latent_heat_per_depth.shape == (len(common["time"]), 1)
    assert np.allclose(region.latent_heat_per_depth[:, 0] + region.sensible_heat_per_depth[:, 0],
                       region.stored_heat_per_depth, rtol=1e-12, atol=1e-12 * np.abs(region.stored_heat_per_depth).max())


# ---- R4: k(T) tables, two inert layers at steady state ------------------------------------------------------------

LAYER_A = {"temperature": [250.0, 300.0, 400.0], "value": [3.0, 2.0, 2.5]}
LAYER_B = {"temperature": [250.0, 350.0, 400.0], "value": [0.5, 1.0, 0.8]}
T_LEFT, T_RIGHT, LENGTH, SPLIT = 380.0, 260.0, 1.0, 0.4


def _table_integral(table, a, b):
    """integral of the piecewise-linear table from a to b, by the trapezoid rule on the merged points (exact)."""
    T, k = np.array(table["temperature"]), np.array(table["value"])
    lo, hi = min(a, b), max(a, b)
    pts = np.unique(np.concatenate([[lo, hi], T[(T > lo) & (T < hi)]]))
    vals = np.interp(pts, T, k)
    out = float(np.sum(0.5 * (vals[1:] + vals[:-1]) * np.diff(pts)))
    return out if b >= a else -out


def _layers_exact(x):
    def flux_mismatch(Tc):
        q = _table_integral(LAYER_A, Tc, T_LEFT) / SPLIT
        return _table_integral(LAYER_B, T_RIGHT, Tc) - q * (LENGTH - SPLIT)
    Tc = brentq(flux_mismatch, T_RIGHT, T_LEFT)
    q = _table_integral(LAYER_A, Tc, T_LEFT) / SPLIT
    out = np.empty_like(x)
    for j, xj in enumerate(x):
        if xj <= SPLIT:
            out[j] = brentq(lambda T, xj=xj: _table_integral(LAYER_A, T, T_LEFT) - q * xj, T_RIGHT - 1, T_LEFT + 1)
        else:
            out[j] = brentq(lambda T, xj=xj: _table_integral(LAYER_B, T, Tc) - q * (xj - SPLIT), T_RIGHT - 1, T_LEFT + 1)
    return out


def _layers(n):
    mesh = rectangle_mesh(LENGTH, LENGTH / n, n, 1)
    centroid = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0]
    mesh = with_regions(mesh, (centroid > SPLIT).astype(int), ["a", "b"])
    x = mesh.nodes[:, 0]
    fixed = {int(i): T_LEFT for i in mesh.boundary["left"]}
    fixed.update({int(i): T_RIGHT for i in mesh.boundary["right"]})
    T0 = T_LEFT + (T_RIGHT - T_LEFT) * x / LENGTH
    r = solve_phase_change_heat_regions(
        mesh, regions={"a": {"thermal_conductivity": LAYER_A, "volumetric_heat_capacity": 1.0},
                       "b": {"thermal_conductivity": LAYER_B, "volumetric_heat_capacity": 2.0}},
        time=[0.0, 1e8], initial_temperature=T0, prescribed_temperature=fixed)   # one step: storage ~1e-8 of conduction
    return float(np.abs(r.temperature[-1] - _layers_exact(x)).max() / (T_LEFT - T_RIGHT))


def test_r4_two_layers_with_tabled_conductivity_at_steady_state(record_property):
    """R4. Steady state is one backward-Euler step of 1e8 s from the linear field. As first written the run took two
    such steps; the second began at the converged state (normalized residual 4.8e-13) and failed the solve's heat
    balance check (5.3e-9 against 1e-10), the stopping-test weakness recorded on the engine page. The run was
    changed after that (post hoc); the gate was not. In 1D the P1 Kirchhoff solution of layered steady conduction
    is nodally exact, so the errors are rounding and the registered orders (>= 1.8) are reported, not asserted."""
    errors = [_layers(n) for n in (50, 100, 200)]
    orders = [float(np.log2(a / b)) if b > 0 else float("inf") for a, b in zip(errors, errors[1:])]
    print(f"R4: nodal max errors {errors}, orders {orders}")
    record_property("r4_errors", errors)
    record_property("r4_orders", orders)
    assert errors[-1] <= 1e-4


# ---- R5: zero latent heat with regions = transient heat ------------------------------------------------------------

def test_r5_two_inert_regions_with_consistent_mass_match_transient_heat():
    mesh = rectangle_mesh(1.0, 1.0, 6, 6)
    centroid = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0]
    mesh = with_regions(mesh, (centroid > 0.5).astype(int), ["left_part", "right_part"])
    left = [int(i) for i in mesh.boundary["left"]]
    common = dict(time=np.linspace(0.0, 1.0, 11), initial_temperature=np.full(mesh.num_nodes, 300.0),
                  prescribed_temperature={i: (lambda t: 300.0 + 5.0 * t) for i in left}, heat_source_density=30.0,
                  inward_heat_flux={"top": 20.0}, convection={"right": (5.0, 290.0)})
    reference = solve_transient_heat(mesh, thermal_conductivity={"left_part": 2.0, "right_part": 7.0},
                                     volumetric_heat_capacity={"left_part": 3.0, "right_part": 1.5}, **common)
    ours = solve_phase_change_heat_regions(
        mesh, regions={"left_part": {"thermal_conductivity": 2.0, "volumetric_heat_capacity": 3.0},
                       "right_part": {"thermal_conductivity": 7.0, "volumetric_heat_capacity": 1.5}},
        lumped_mass=False, **common)
    span = reference.temperature.max() - reference.temperature.min()
    assert np.abs(ours.temperature - reference.temperature).max() <= 1e-10 * span
    assert ours.iteration_count.max() <= 2


# ---- R6: refusals --------------------------------------------------------------------------------------------------

def _two_region_call(**changes):
    mesh, _ = contact_mesh(4)
    x = mesh.nodes[:, 0]
    kw = dict(regions={"substrate": SUBSTRATE, "pcm": PCM}, time=[0.0, 0.01],
              initial_temperature=np.where(x < 0, TW, TI), prescribed_temperature={})
    kw.update(changes)
    return mesh, kw


@pytest.mark.parametrize("changes, message", [
    (dict(regions={"substrate": SUBSTRATE}), "missing ['pcm']"),
    (dict(regions={"substrate": SUBSTRATE, "pcm": PCM, "extra": SUBSTRATE}), "unknown ['extra']"),
    (dict(regions={"substrate": dict(SUBSTRATE, colour=1), "pcm": PCM}), "unknown keys ['colour']"),
    (dict(regions={"substrate": {"thermal_conductivity": KW}, "pcm": PCM}), "needs volumetric_heat_capacity"),
    (dict(regions={"substrate": dict(SUBSTRATE, volumetric_latent_heat=5.0), "pcm": PCM}),
     "a latent heat needs solidus_temperature and liquidus_temperature"),
    (dict(regions={"substrate": dict(SUBSTRATE, thermal_conductivity={"solid": 1.0, "liquid": 2.0}), "pcm": PCM}),
     "has one phase"),
    (dict(regions={"substrate": SUBSTRATE, "pcm": dict(PCM, solidus_temperature=274.0, liquidus_temperature=273.0)}),
     "exceeds liquidus_temperature"),
    (dict(regions={"substrate": {"thermal_conductivity": {"temperature": [300.0, 250.0], "value": [1.0, 2.0]},
                                 "volumetric_heat_capacity": CW}, "pcm": PCM}), "strictly increasing"),
    (dict(regions={"substrate": {"thermal_conductivity": {"temperature": [250.0, 350.0], "value": [1.0, 0.0]},
                                 "volumetric_heat_capacity": CW}, "pcm": PCM}), "must be > 0"),
    (dict(regions={"substrate": SUBSTRATE, "pcm": dict(PCM, thermal_conductivity={
        "solid": {"temperature": [200.0, 260.0], "value": [2.0, 2.0]}, "liquid": KL})}), "below the solidus"),
    (dict(lumped_mass=False), "lumped_mass=False is refused with regions"),
])
def test_r6_refusals_before_the_solve(changes, message):
    mesh, kw = _two_region_call(**changes)
    with pytest.raises(ValueError, match=message.replace("[", r"\[").replace("]", r"\]").replace("(", r"\(")):
        solve_phase_change_heat_regions(mesh, **kw)


def test_r6_a_table_left_during_the_run_is_refused_with_region_and_temperature():
    table = {"temperature": [250.0, 301.0], "value": [4.0, 4.0]}
    mesh, kw = _two_region_call(regions={"substrate": {"thermal_conductivity": table, "volumetric_heat_capacity": CW},
                                         "pcm": PCM}, initial_temperature=None)
    x = mesh.nodes[:, 0]
    kw["initial_temperature"] = np.where(x < 0, 300.0, TI)
    kw["inward_heat_flux"] = {"left": 1e4}
    kw["time"] = [0.0, 0.5]
    with pytest.raises((ValueError, PhaseChangeConvergenceError), match="substrate"):
        solve_phase_change_heat_regions(mesh, **kw)


def test_r6_a_mesh_without_regions_and_a_prescribed_melting_temperature_are_refused():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    with pytest.raises(ValueError, match="needs mesh.regions"):
        solve_phase_change_heat_regions(mesh, regions={"pcm": PCM}, time=[0.0, 1.0],
                                        initial_temperature=np.full(9, 260.0), prescribed_temperature={})
    meshr, kw = _two_region_call()
    node = int(np.flatnonzero(np.isclose(meshr.nodes[:, 0], HALF))[0])
    kw["initial_temperature"][node] = TM
    kw["prescribed_temperature"] = {node: TM}
    with pytest.raises(ValueError, match="equals an isothermal melting temperature"):
        solve_phase_change_heat_regions(meshr, **kw)


def test_result_fields_are_registry_or_structural_names():
    import api_scan
    from dataclasses import fields
    from galerkin import phase_change
    rules = api_scan.load_rules()
    cls = phase_change.PhaseChangeRegionsHeatResult
    registry_fields = []
    for f in fields(cls):
        structural = api_scan.structural_entry(f.name, cls.__module__, rules)
        quantity = rules.registry.get(f.name)
        assert structural is not None or quantity is not None, f.name
        if structural is None:
            assert "result" in quantity[0], f.name
            registry_fields.append(f.name)
    assert set(cls.UNITS) == set(registry_fields)
    assert all(rules.registry[name][1] == unit for name, unit in cls.UNITS.items())


# ---- the start by region (registered 2026-12-22 for the kind's K2b, amendment 1) -----------------------------------

def _start(mesh, by_region, steps=1, t_end=1e-3, **extra):
    return solve_phase_change_heat_regions(mesh, regions={"substrate": SUBSTRATE, "pcm": PCM},
                                           time=np.linspace(0.0, t_end, steps + 1), initial_temperature=by_region,
                                           prescribed_temperature=extra.pop("prescribed_temperature", {}), **extra)


def _own_heat(mesh, by_region):
    """sum over regions of sum_i w_i^r H_r(T_r), each region at its own temperature (H zero at the PCM's solidus and
    at the substrate's own initial temperature)."""
    w_s, w_p = lumped_weights(mesh, mesh.regions == 0), lumped_weights(mesh, mesh.regions == 1)
    T_p = by_region["pcm"]
    h_p = CS * (T_p - TM) if T_p < TM else L + CL * (T_p - TM)
    return w_s * 0.0, w_p * h_p


def test_start_by_region_sets_each_node_from_its_regions_own_heat():
    mesh, _ = contact_mesh(4)
    w_s, w_p = lumped_weights(mesh, mesh.regions == 0), lumped_weights(mesh, mesh.regions == 1)
    shared = np.flatnonzero((w_s > 0) & (w_p > 0))
    by_region = {"substrate": TW, "pcm": TI}
    r = _start(mesh, by_region)
    a_p = w_p / (w_s + w_p)
    expected = a_p * CS * (TI - TM)                       # the substrate's own H is zero at its own temperature
    assert np.allclose(r.volumetric_enthalpy[0][shared], expected[shared], rtol=1e-12, atol=0)
    heat_s, heat_p = _own_heat(mesh, by_region)
    total = heat_s.sum() + heat_p.sum()
    assert abs(r.stored_heat_per_depth[0] - total) <= 1e-12 * abs(total)


def test_start_by_region_keeps_a_half_melted_shared_node_and_its_heat(record_property):
    """K2b (ii): the substrate at 300 K and the PCM at 258.583 K put shared node 4 (a third substrate, two thirds PCM)
    half way across the plateau; the temperatures were chosen by evaluating the mixture law only."""
    mesh, _ = contact_mesh(4)
    w_s, w_p = lumped_weights(mesh, mesh.regions == 0), lumped_weights(mesh, mesh.regions == 1)
    shared = np.flatnonzero((w_s > 0) & (w_p > 0))
    by_region = {"substrate": TW, "pcm": 258.583333333333}
    r = _start(mesh, by_region, steps=1)
    i = 4
    assert i in shared
    assert r.temperature[0][i] == TM
    fraction = r.liquid_fraction[0][i]
    record_property("plateau_fraction", float(fraction))
    assert 0.45 < fraction < 0.55
    heat_s, heat_p = _own_heat(mesh, by_region)
    total = heat_s.sum() + heat_p.sum()
    assert abs(r.stored_heat_per_depth[0] - total) <= 1e-12 * abs(total)
    # per region on unshared nodes, each region's own heat; at shared nodes the start moves heat between regions
    unshared = np.ones(mesh.num_nodes, dtype=bool)
    unshared[shared] = False
    stored0 = r.latent_heat_per_depth[0] + r.sensible_heat_per_depth[0]
    w = np.array([w_s, w_p])
    from galerkin._phase_change_regions import NodeLaw, RegionLaw
    laws = [RegionLaw("substrate", SUBSTRATE, TW), RegionLaw("pcm", PCM, None)]
    Hr, _ = NodeLaw(laws, w).region_enthalpy(r.volumetric_enthalpy[0], r.temperature[0])
    for k, own in enumerate((heat_s, heat_p)):
        on_unshared = float(np.sum(w[k][unshared] * Hr[k][unshared]))
        assert abs(on_unshared - own[unshared].sum()) <= 1e-12 * max(abs(own[unshared].sum()), 1.0)
    moved = stored0 - np.array([heat_s.sum(), heat_p.sum()])
    print(f"heat moved between regions at the shared nodes at t0 (J/m): substrate {moved[0]:+.6e}, pcm {moved[1]:+.6e}")
    record_property("moved_heat", moved.tolist())
    assert abs(moved.sum()) <= 1e-12 * abs(total)
    # one step from that start keeps the step balance
    S, F = r.heat_storage_rate_per_depth[0], r.generated_heat_rate_per_depth[1]
    assert abs(S.sum() - F.sum()) <= 1e-12 * (np.abs(S).sum() + np.abs(F).sum())


def test_a_start_from_temperatures_alone_loses_the_melted_share():
    """Injection for K2b: the same start built from the nodal temperatures (the half-melted node at T_m, lower
    side) misses the regions' own heat."""
    mesh, _ = contact_mesh(4)
    by_region = {"substrate": TW, "pcm": 258.583333333333}
    r = _start(mesh, by_region)
    heat_s, heat_p = _own_heat(mesh, by_region)
    total = heat_s.sum() + heat_p.sum()
    from_T = solve_phase_change_heat_regions(mesh, regions={"substrate": dict(SUBSTRATE), "pcm": PCM},
                                             time=[0.0, 1e-3], initial_temperature=r.temperature[0],
                                             prescribed_temperature={})
    assert abs(from_T.stored_heat_per_depth[0] - total) > 1e-12 * abs(total)


def test_start_by_region_refusals():
    mesh, _ = contact_mesh(4)
    with pytest.raises(ValueError, match=r"missing \['pcm'\]"):
        _start(mesh, {"substrate": TW})
    with pytest.raises(ValueError, match="equals its isothermal melting temperature"):
        _start(mesh, {"substrate": TW, "pcm": TM})


def test_a_wall_across_an_interface_needs_every_region_at_the_wall_value():
    """Amendment 1, A2: at time[0] a prescribed node shared by regions must agree with every region's start."""
    mesh, _ = contact_mesh(4)
    bottom = {int(i): 280.0 for i in mesh.boundary["bottom"]}
    with pytest.raises(ValueError, match="shared by regions"):
        _start(mesh, {"substrate": TW, "pcm": TI}, prescribed_temperature=bottom)
    r = _start(mesh, {"substrate": 280.0, "pcm": 280.0}, prescribed_temperature=bottom)
    assert np.all(np.isfinite(r.temperature))


# ---- review findings 1-3 in the region solve -------------------------------------------------------------------------

ICE = {"thermal_conductivity": {"solid": 2.22, "liquid": 0.56}, "volumetric_heat_capacity": {"solid": 1.93e6,
                                                                                           "liquid": 4.2e6},
       "volumetric_latent_heat": 3.06e8, "solidus_temperature": 273.15, "liquidus_temperature": 273.15}


def test_regions_an_ordinary_ice_block_melts_without_hitting_the_iteration_cap():
    """The review's ice block (5 cm at 263.15 K, wall at 283.15 K, 68,304 s) as two regions of the same ice: with a
    cap of 50 iterations it stopped in its first step."""
    n, steps = 50, 50
    base = rectangle_mesh(0.05, 0.05 / n, n, 1)
    centroid = base.nodes[base.triangles].mean(axis=1)[:, 0]
    mesh = with_regions(base, (centroid > 0.02).astype(int), ["near", "far"])
    times = np.linspace(0.0, 68304.0, steps + 1)
    wall = {float(t): (263.15 if i == 0 else 283.15) for i, t in enumerate(times)}
    r = solve_phase_change_heat_regions(
        mesh, regions={"near": ICE, "far": ICE}, time=times, initial_temperature=np.full(mesh.num_nodes, 263.15),
        prescribed_temperature={int(i): (lambda t: wall[float(t)]) for i in mesh.boundary["left"]})
    melted = float(r.melted_area[-1].sum()) / (0.05 / n)
    assert int(r.iteration_count.max()) > 50
    assert 0.0485 <= melted <= 0.0488


def test_regions_a_step_that_starts_converged_by_its_residual_iterates_until_its_balance_holds():
    """R4's two layers in two steps of 1e8 s: the second step began at a normalized residual of 4.8e-13 and failed
    the balance check (5.3e-9 against 1e-10). It now iterates and runs."""
    mesh = rectangle_mesh(LENGTH, LENGTH / 50, 50, 1)
    centroid = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0]
    mesh = with_regions(mesh, (centroid > SPLIT).astype(int), ["a", "b"])
    x = mesh.nodes[:, 0]
    fixed = {int(i): T_LEFT for i in mesh.boundary["left"]}
    fixed.update({int(i): T_RIGHT for i in mesh.boundary["right"]})
    r = solve_phase_change_heat_regions(
        mesh, regions={"a": {"thermal_conductivity": LAYER_A, "volumetric_heat_capacity": 1.0},
                       "b": {"thermal_conductivity": LAYER_B, "volumetric_heat_capacity": 2.0}},
        time=[0.0, 1e8, 2e8], initial_temperature=T_LEFT + (T_RIGHT - T_LEFT) * x / LENGTH,
        prescribed_temperature=fixed)
    assert int(r.iteration_count[1]) >= 1
    assert float(np.abs(r.temperature[-1] - _layers_exact(x)).max() / (T_LEFT - T_RIGHT)) <= 1e-4


def test_regions_overlapping_flux_tags_are_refused():
    mesh, _ = contact_mesh(4)
    edges = dict(mesh.boundary_edges)
    edges["wall"] = np.asarray(mesh.boundary_edges["left"])
    twin = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, edges, regions=mesh.regions, region_names=mesh.region_names)
    with pytest.raises(ValueError, match="duplicate inward_heat_flux edge"):
        solve_phase_change_heat_regions(twin, regions={"substrate": SUBSTRATE, "pcm": PCM}, time=[0.0, 1e-3],
                                        initial_temperature=np.full(mesh.num_nodes, TI), prescribed_temperature={},
                                        inward_heat_flux={"left": 1.0, "wall": 1.0})
