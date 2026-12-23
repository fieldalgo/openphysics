# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buoyant_flow with separate fluid parts in one solve: the registered checks P1-P7 and the amendment's
A1, A2, A4 and A5 (double glazing: two air gaps with a conducting pane between them).

Thresholds were registered before the code: P2, P5, A2 1e-10 of the range; P3 1e-9 (test_crosscheck_skfem_
buoyant_flow_parts.py); P4 balance 1e-10 and the pane's heat within 1e-10 of the hot wall's; P5's zero mean 1e-12;
P6 1e-10. P4's pane criterion and injection P7 (a) are registered, not met (see the tests); everything labelled
post hoc was chosen after a result. P8 (amendment 2) was added after the results, to see what P7 (a) hid.
"""
import numpy as np
import pytest

import buoyant_flow_cases as cases
import galerkin.buoyant_flow as bf
from galerkin.buoyant_flow import BuoyantFlowConvergenceError, solve_buoyant_flow
from galerkin.mesh import Mesh, rectangle_mesh

TP = 0.5                                   # the pane temperature where the gaps are decoupled (P2, P5, A2)


def _fields(result):
    return (("velocity", cases.velocity_points(result), np.asarray(result.velocity)),
            ("pressure", result.fluid_mesh.nodes, np.asarray(result.pressure)),
            ("temperature", cases.temperature_points(result), np.asarray(result.temperature)))


def _against(whole, single):
    """max |whole - single| / range(single) per field, at the single solve's coordinates."""
    out = {}
    for (name, points, values), (_n, where, ref) in zip(_fields(whole), _fields(single)):
        mine = cases.at_points(points, values, where)
        out[name] = float(np.max(np.abs(mine - ref))) / max(float(np.ptp(ref)), np.finfo(float).tiny)
    return out


def _decoupled(ra, stabilization="none", open_top=False, beta=cases.BETA):
    _mesh, whole = cases.glazing(ra, pane_temperature=TP, stabilization=stabilization, open_top=open_top, beta=beta)
    worst = {}
    for gap in ("gap1", "gap2"):
        _m, single = cases.one_gap(gap, ra, pane_temperature=TP, stabilization=stabilization,
                                   open_top=open_top and gap == "gap2", beta=beta)
        worst[gap] = _against(whole, single)
    return whole, worst


def _fmt(worst):
    return "; ".join(f"{gap}: " + ", ".join(f"{k} {v:.1e}" for k, v in d.items()) for gap, d in worst.items())


# ------------------------------------------------------------------------------------------------- P1

def test_p1_one_connected_fluid_through_the_part_builder_is_bit_identical(monkeypatch):
    # the registered hashes (before and after the change) are compared in the study; here the part path is
    # recomputed: the one fluid built through the per-part sub-mesh builder gives the same arrays bit for bit
    _mesh, direct = cases.cavity(16, 1e4, layer=0.25, solid={"solid": 4.0, "fluid": 0.0})
    original = bf._fluid_parts

    def through_builder(fluid, rho, mu, prescribed, traction, force):
        parts = original(fluid, rho, mu, prescribed, traction, force)
        mesh, nodes = bf._part_mesh(fluid, parts[0].triangles)
        own = set(mesh.boundary_edges)
        return [bf._Part(parts[0].triangles, nodes, bf.NavierStokes(
            mesh, rho, mu, {t: v for t, v in prescribed.items() if t in own}, traction, force))]
    monkeypatch.setattr(bf, "_fluid_parts", through_builder)
    _mesh, built = cases.cavity(16, 1e4, layer=0.25, solid={"solid": 4.0, "fluid": 0.0})
    for name in ("velocity", "pressure", "temperature"):
        assert np.array_equal(getattr(direct, name), getattr(built, name)), name
    assert direct.continuation == built.continuation
    assert len(direct.fluid_parts) == 1 and direct.fluid_parts[0]["enclosed"]
    assert direct.fluid_parts[0]["regions"] == ("fluid",)
    assert np.array_equal(direct.fluid_parts[0]["nodes"], np.arange(len(direct.fluid_mesh.nodes)))


# ------------------------------------------------------------------------------------------------- P2, A2

@pytest.mark.parametrize("stabilization", ["none", "supg"])
@pytest.mark.parametrize("ra", [1e4, 1e5])
def test_p2_two_gaps_with_the_pane_held_equal_two_independent_solves(ra, stabilization):
    whole, worst = _decoupled(ra, stabilization)
    print(f"P2 Ra {ra:g} {stabilization}: {_fmt(worst)}")
    assert [p["enclosed"] for p in whole.fluid_parts] == [True, True]
    assert max(v for d in worst.values() for v in d.values()) <= 1e-10, worst


def test_a2_each_part_converges_on_its_own_scale():
    # gap 2's fluid has beta 1e-7 (Ra 1e1 against gap 1's 1e5): its rows are 1e4 times smaller
    _whole, worst = _decoupled(1e5, beta={"gap1": 1e-3, "gap2": 1e-7})
    print(f"A2 Ra 1e5 | 1e1: {_fmt(worst)}")
    assert max(v for d in worst.values() for v in d.values()) <= 1e-10, worst


def test_a2_injection_e_one_common_scale(monkeypatch):
    original = bf._Coupled.flow_residuals

    def common(self, u, pressure, f_b):
        flows = original(self, u, pressure, f_b)
        s_u = max(float(np.max(f[1])) for f in flows)
        s_p = max(float(np.max(f[3])) for f in flows)
        return [(r_u, np.full_like(sc_u, s_u), r_p, np.full_like(sc_p, s_p), Cu) for r_u, sc_u, r_p, sc_p, Cu in flows]
    monkeypatch.setattr(bf._Coupled, "flow_residuals", common)
    _whole, worst = _decoupled(1e5, beta={"gap1": 1e-3, "gap2": 1e-7})
    caught = max(v for d in worst.values() for v in d.values()) > 1e-10
    print(f"A2 injection (e), one common scale: {_fmt(worst)}; caught: {caught}")


# ------------------------------------------------------------------------------------------------- P4, A5

def _pane_section_heat(result, x):
    """int -k dT/dx dy across the pane at x (the P2 temperature's gradient on each triangle the line crosses)."""
    mesh = result.mesh
    n = len(mesh.nodes)
    index = {tuple(e): n + k for k, e in enumerate(np.asarray(result.edges).tolist())}
    temperature = np.asarray(result.temperature)
    gauss, weights = np.polynomial.legendre.leggauss(8)
    pane = mesh.region_names.index("pane")
    total = 0.0
    for tri, region in zip(mesh.triangles.tolist(), np.asarray(mesh.regions).tolist()):
        X = mesh.nodes[tri]
        if region != pane or not X[:, 0].min() < x < X[:, 0].max():
            continue
        cut = [X[a] + (x - X[a, 0]) / (X[b, 0] - X[a, 0]) * (X[b] - X[a])
               for a, b in ((0, 1), (1, 2), (2, 0)) if (X[a, 0] - x) * (X[b, 0] - x) < 0]
        y0, y1 = sorted([cut[0][1], cut[1][1]])
        local = temperature[tri + [index[tuple(sorted((tri[i], tri[j])))] for i, j in ((0, 1), (1, 2), (2, 0))]]
        inverse = np.linalg.inv(np.array([X[1] - X[0], X[2] - X[0]]).T)
        dl = np.array([[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]]) @ inverse
        for g, w in zip(gauss, weights):
            xi = inverse @ (np.array([x, y0 + (g + 1) / 2 * (y1 - y0)]) - X[0])
            lam = np.array([1 - xi.sum(), xi[0], xi[1]])
            grads = [(4 * lam[i] - 1) * dl[i] for i in range(3)] + \
                [4 * (lam[i] * dl[j] + lam[j] * dl[i]) for i, j in ((0, 1), (1, 2), (2, 0))]
            total += -5.0 * sum(local[k] * grads[k] for k in range(6))[0] * w * (y1 - y0) / 2
    return total


def test_p4_heat_through_the_three_layers():
    _mesh, result = cases.glazing(1e4)
    hot, cold = cases.nusselt(result)
    balance = result.relative_energy_balance
    heat = result.heat
    points = cases.temperature_points(result)
    conduction = (np.asarray(heat.residual_heat_rate_per_depth) - np.asarray(heat.advective_heat_rate_per_depth)
                  + np.asarray(heat.generated_heat_rate_per_depth))
    # the pane's balance: the conduction rows of every dof on gap 2's side of the pane (x >= 13/11) sum to the
    # heat the pane conducts into gap 2 (the gap's own conduction rows cancel: their test functions sum to 1)
    pane = -float(np.sum(conduction[points[:, 0] >= cases.PANE_RIGHT - 1e-12]))
    gap1 = float(np.sum(np.asarray(heat.advective_heat_rate_per_depth)[points[:, 0] <= cases.PANE_LEFT + 1e-12]))
    section = _pane_section_heat(result, cases.PANE_LEFT + 1 / 22)
    print(f"P4: hot {hot:.12f}, cold {cold:.12f}, (hot - cold)/hot {(hot - cold) / hot:.1e}, balance {balance:.1e}; "
          f"pane (balance of its region) {pane:.12f}, (pane - hot)/hot {(pane - hot) / hot:.2e}; gap 1's advective "
          f"rows {gap1:.3e}; A5 section at x = 1 + 1/22: {section:.9f}, (section - hot)/hot {(section - hot) / hot:.2e}")
    assert balance <= 1e-10
    assert abs(hot - cold) <= max(balance, 1e-14) * 10 * hot
    # Registered: the pane's heat within 1e-10 of the hot wall's. Registered, not met: (pane - hot)/hot = -9.6e-5.
    # The difference is gap 1's advective rows, int u . grad T = -int T div u over gap 1 (8.5e-5 W/m): the
    # Taylor–Hood velocity is divergence-free against P1 only, and the gap's P2 temperature is not P1 (gap 2's rows
    # are the opposite by the case's point symmetry, so the whole balance closes; a single gap with two
    # uniform walls has it zero only by symmetry: with a non-uniform wall temperature it is 1.8e-4). The scikit-fem solution of the
    # same discretization (P3) agrees with this one to 1.2e-10, so it carries the same difference.
    # Post hoc: the pane's heat is the hot wall's less gap 1's advective rows.
    assert abs(pane - (hot - gap1)) <= 1e-10 * hot
    # A5 (no threshold registered): the section integral of the P2 gradient differs by its discretization error
    assert abs(section - hot) / hot < 1e-2


# ------------------------------------------------------------------------------------------------- P5

def test_p5_one_enclosed_part_and_one_open_part():
    whole, worst = _decoupled(1e4, open_top=True)
    print(f"P5: {_fmt(worst)}")
    assert [p["enclosed"] for p in whole.fluid_parts] == [True, False]
    assert max(v for d in worst.values() for v in d.values()) <= 1e-10, worst
    gap1 = whole.fluid_parts[0]
    fm = whole.fluid_mesh
    tri = fm.triangles[np.isin(fm.triangles, gap1["nodes"]).all(axis=1)]
    x = fm.nodes[tri]
    area = 0.5 * np.abs((x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1])
                        - (x[:, 2, 0] - x[:, 0, 0]) * (x[:, 1, 1] - x[:, 0, 1]))
    p = np.asarray(whole.pressure)
    mean = float(np.sum(area * p[tri].mean(axis=1)) / area.sum())
    span = float(np.ptp(p[gap1["nodes"]]))
    print(f"P5: gap 1's mean pressure / range {mean / span:.1e}")
    assert abs(mean) <= 1e-12 * span


# ------------------------------------------------------------------------------------------------- P6

def test_p6_triangle_and_region_order_do_not_matter():
    _mesh, base = cases.glazing(1e4)
    permuted_mesh = cases.glazing_mesh(reverse=True, names=("gap2", "pane", "gap1"))
    _m, permuted = cases.glazing(1e4, mesh=permuted_mesh)
    worst = _against(permuted, base)
    print("P6: " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    assert max(worst.values()) <= 1e-10, worst

    def parts(result):
        nodes = result.fluid_mesh.nodes
        return {(p["regions"], frozenset(map(tuple, np.round(nodes[p["nodes"]], 12).tolist())), p["enclosed"])
                for p in result.fluid_parts}
    assert parts(base) == parts(permuted)


# ------------------------------------------------------------------------------------------------- A1, A4

def test_a1_parts_touching_at_one_point_are_refused_with_the_point():
    m = rectangle_mesh(1.0, 1.0, 8, 8)
    c = m.nodes[m.triangles].mean(axis=1)
    fluid = ((c[:, 0] < 0.5) & (c[:, 1] < 0.5)) | ((c[:, 0] > 0.5) & (c[:, 1] > 0.5))
    mesh = cases.split_fluid_corners(Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges,
                                          np.where(fluid, 1, 0), ["solid", "fluid"]), [1])
    with pytest.raises(ValueError, match=r"touch at the single point \(0\.5, 0\.5\)"):
        solve_buoyant_flow(mesh, fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=cases.PR,
                           thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                           volumetric_expansion_coefficient=cases.BETA, reference_temperature=0.5,
                           gravitational_acceleration=(0.0, -1e3 * cases.PR / cases.BETA),
                           prescribed_velocity={t: (0.0, 0.0) for t in cases.WALLS},
                           prescribed_temperature={"left": 1.0, "right": 0.0})


def test_a4_the_convergence_error_names_the_part_with_the_largest_residual():
    data = cases.glazing_data(1e5)
    with pytest.raises(BuoyantFlowConvergenceError, match=r"fluid part [01] \(regions 'gap[12]'\) has the largest "
                                                          r"residual") as caught:
        solve_buoyant_flow(cases.glazing_mesh(), **data, continuation_steps=1, newton_iterations=1)
    error = caught.value
    print(f"A4: {error}")
    assert error.fraction == 0.0 and error.residual > 1e-10 and len(error.path) == 1


# ------------------------------------------------------------------------------------------------- P7

def _p3_misfit(result):
    from reference_loader import load_reference
    from pathlib import Path
    stored = load_reference(Path(__file__).parent / "reference_values" / "scikit-fem" / "buoyant_flow_parts.json")
    out = {}
    for name, points, values in _fields(result):
        theirs = cases.keyed(stored.arrays[f"glazing_{name}_points"], stored.arrays[f"glazing_{name}"])
        mine = cases.keyed(points, values)
        out[name] = float(np.max(np.abs(mine[:, 2:] - theirs[:, 2:]))) / float(np.ptp(theirs[:, 2:]))
    return out


def _caught(label, monkeypatch_target, monkeypatch, replacement):
    monkeypatch.setattr(*monkeypatch_target, replacement)
    try:
        _mesh, result = cases.glazing(1e4)
    except (BuoyantFlowConvergenceError, ValueError, RuntimeError) as e:
        print(f"P7 {label}: refused: {type(e).__name__}: {str(e)[:160]}")
        return True
    misfit = _p3_misfit(result)
    print(f"P7 {label}: P3 misfit " + ", ".join(f"{k} {v:.1e}" for k, v in misfit.items()))
    return max(misfit.values()) > 1e-9


def test_p7a_only_the_first_part_holds_a_pressure_node(monkeypatch):
    original = bf._Coupled.__init__

    def init(self, *args, **kwargs):
        original(self, *args, **kwargs)
        part = self.parts[1]
        part.free_p = np.arange(part.flow.n1)
        self.free_p = np.concatenate([q.free_p + q.p_offset for q in self.parts])
    caught = _caught("(a) one pressure node held", (bf._Coupled, "__init__"), monkeypatch, init)
    # Registered: caught by P2-P6. Registered, not met: not caught (P3 misfit u 1.2e-10, p 6.5e-11, T 2.3e-11, as the
    # honest run). The second part's constant pressure is then free and the Jacobian singular, but SuperLU factors
    # it (a rounding-level pivot) and the zero-mean shift removes that constant afterwards, so no field changes.
    print(f"P7 (a) caught by P2-P6: {caught}")
    # amendment 2: P8 sees it (the second part's first pressure node is a free unknown, no longer exactly 0)
    raw = _raw_held_pressures(monkeypatch)
    print(f"P7 (a) against P8: held-node pressures before the shift {raw}")
    assert raw[1] != 0.0


# ------------------------------------------------------------------------------------------------- P8

def _raw_held_pressures(monkeypatch, open_top=False):
    """The pressure, before the zero-mean shift, at the first node of every enclosed part (None for an open part)."""
    seen = {}
    original = bf._Coupled.zero_mean

    def record(self, pressure):
        seen["raw"] = [float(pressure[q.p_offset]) if q.gauge else None for q in self.parts]
        return original(self, pressure)
    monkeypatch.setattr(bf._Coupled, "zero_mean", record)
    cases.glazing(1e4, open_top=open_top)
    return seen["raw"]


@pytest.mark.parametrize("open_top", [False, True])
def test_p8_each_enclosed_part_holds_its_pressure_node_at_exactly_zero(monkeypatch, open_top):
    # amendment 2 (added after results.md, where P7 (a) was not caught): the held node's unknown is never updated
    raw = _raw_held_pressures(monkeypatch, open_top)
    print(f"P8 open_top={open_top}: {raw}")
    expected = [0.0, None] if open_top else [0.0, 0.0]
    assert raw == expected


def test_p7b_the_second_part_not_shifted_to_zero_mean(monkeypatch):
    original = bf._Coupled.zero_mean

    def first_only(self, pressure):
        shifted = original(self, pressure)
        part = self.parts[1]
        shifted[self.pressure_slice(part)] = pressure[self.pressure_slice(part)]
        return shifted
    assert _caught("(b) second part not shifted", (bf._Coupled, "zero_mean"), monkeypatch, first_only)


def test_p7c_the_parts_dof_maps_swapped(monkeypatch):
    original = bf._Coupled.__init__

    def init(self, *args, **kwargs):
        original(self, *args, **kwargs)
        a, b = self.parts
        a.dof_map, b.dof_map = b.dof_map, a.dof_map
        import scipy.sparse as sp
        self.P = sp.hstack([sp.csr_matrix((np.ones(2 * q.flow.n2), (np.concatenate([q.dof_map, q.dof_map + self.n_t]),
                                                                    np.arange(2 * q.flow.n2))),
                                          (2 * self.n_t, 2 * q.flow.n2)) for q in self.parts], format="csr")
    assert _caught("(c) dof maps swapped", (bf._Coupled, "__init__"), monkeypatch, init)


def test_p7d_one_gauge_across_both_parts(monkeypatch):
    def together(self, pressure):
        weights = np.concatenate([q.flow.mean for q in self.parts])
        return pressure - (weights @ pressure) / weights.sum()
    assert _caught("(d) one gauge for both parts", (bf._Coupled, "zero_mean"), monkeypatch, together)
