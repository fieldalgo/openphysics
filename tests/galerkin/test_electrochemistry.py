# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.electrochemistry against closed forms: the registered cases EC1-EC8 and the EC9 report
(docs/packages/galerkin/electrochemistry_validation.md). Thresholds are the pre-registered ones; the cases and the
references are in electrochemistry_cases.py. Only EC6 (Cottrell, about 90 s) is marked slow."""
import functools

import numpy as np
import pytest

import electrochemistry_cases as C
from galerkin import rectangle_mesh
from galerkin import electrochemistry as E

cached = functools.lru_cache(maxsize=None)


@cached
def ec1():
    return C.ec1()


def test_ec1_primary_eccentric_cylinders():
    o = ec1()
    assert o["I_err"][-1] <= 1e-3 and C.order(o["I_err"]) >= 1.8, o["I_err"]
    assert o["phi_err"][-1] <= 1e-3 and C.order(o["phi_err"]) >= 1.8, o["phi_err"]
    assert o["density_err"][-1] <= 2e-2 and C.order(o["density_err"]) >= 1.0, o["density_err"]
    assert o["ratio_err"][-1] <= 1e-2, o["ratio_err"]
    assert max(o["charge"]) <= 1e-9, o["charge"]  # EC7b


@pytest.mark.parametrize("wagner", [0.1, 1.0, 10.0])
def test_ec2_linear_kinetics_annulus(wagner):
    o = C.ec2(wagner)
    assert o["I_err"][-1] <= 1e-3 and C.order(o["I_err"]) >= 1.8, o["I_err"]


@pytest.mark.parametrize("fV", C.EC3_POTENTIALS)
def test_ec3_butler_volmer_annulus(fV):
    o = C.ec3(fV)
    assert o["I_err"][-1] <= 1e-3 and C.order(o["I_err"]) >= 1.8, o["I_err"]
    assert max(o["charge"]) <= 1e-9, o["charge"]  # EC7b
    assert max(o["iterations"]) <= E.NEWTON_MAX_ITERATIONS


@cached
def ec4():
    return C.ec4()


def test_ec4a_butler_volmer_curve():
    o = ec4()
    assert len(o["curve"]) == 40
    assert max(e for _, e, _ in o["curve"]) <= 1e-8, o["curve"]
    assert o["zero"] <= 1e-8  # |i_h| / i_0 at f V = 0 (amendment 1)


def test_ec4b_linear_limit():
    assert all(e <= 2e-3 for _, e in ec4()["linear"]), ec4()["linear"]


def test_ec4c_tafel_slopes():
    t = ec4()["tafel"]
    assert abs(t["anodic"] / C.EC4_AA - 1) <= 1e-3, t
    assert abs(t["cathodic"] / C.EC4_AC - 1) <= 1e-3, t


@cached
def ec5(mode):
    return C.ec5(mode)


@pytest.mark.parametrize("mode", ["supporting", "binary"])
def test_ec5_limiting_current(mode):
    o = ec5(mode)
    assert len(o["curve"]) == len(C.EC5_CATHODIC) + len(C.EC5_ANODIC) - 1
    assert max(e for _, e in o["curve"]) <= 1e-4, o["curve"]
    assert o["zero"] <= 1e-4  # |i_h| / |i_lim| at f V = 0 (amendment 1)
    assert 0.999 <= o["limit"] <= 1 + 1e-6, o["limit"]
    assert o["c_err"] <= 1e-4, o["c_err"]
    if mode == "binary":
        assert o["order"] >= 1.8, o["order_errors"]
        assert o["phi_err"] <= 1e-3, o["phi_err"]
        assert max(o["neutrality"]) <= 1e-12  # EC7c
    assert max(i for _, i in o["iterations"]) <= E.NEWTON_MAX_ITERATIONS


@cached
def ec6():
    return C.ec6()


@pytest.mark.slow
def test_ec6_cottrell():
    o = ec6()
    assert C.order(o["T"]) >= 1.8 and C.order(o["T4"]) >= 1.8, o
    assert o["T"][-1] <= 1e-3 and o["T4"][-1] <= 2e-3, o
    assert C.order(o["dt"]) >= 0.9, o["dt"]
    assert o["conservation"] <= 1e-10, o["conservation"]  # EC7a


def test_ec7_binary_transient_conservation():
    o = C.ec7_binary_transient()
    assert o["M"] <= 1e-10 and o["X"] <= 1e-10, o  # EC7a
    assert o["neutrality"] <= 1e-12, o  # EC7c


def test_ec8_manufactured_binary():
    o = C.ec8()
    for key in ("c_L2", "phi_L2"):
        assert o[key][-1] <= 1e-3 and C.order(o[key]) >= 1.8, (key, o[key])
    for key in ("c_H1", "phi_H1"):
        assert C.order(o[key]) >= 0.9, (key, o[key])
    assert max(o["neutrality"]) <= 1e-12  # EC7c


def test_ec9_report_charge_balance():
    for row in C.ec9():
        assert max(row["charge"]) <= 1e-9, row["charge"]  # EC7b; the rest of EC9 is reported, not graded


# -- inputs -------------------------------------------------------------------------------------------------
def _strip():
    return rectangle_mesh(1e-3, 1e-4, 8, 1)


def test_refuses_unbalanced_electrode_and_non_neutral_bulk():
    sp = [E.Species(name="M", charge_number=2, diffusion_coefficient=1e-9),
          E.Species(name="X", charge_number=-1, diffusion_coefficient=2e-9)]
    rx = E.ElectrodeReaction(electrode_potential=0.0, exchange_current_density=1.0, electrons=1,
                             stoichiometry={"M": 1.0})
    bulk = {"right": E.ElectrolyteBulk(concentration={"M": 1.0, "X": 2.0}, electric_potential=0.0)}
    with pytest.raises(ValueError, match="electrons"):
        E.solve_tertiary_current_distribution(_strip(), species=sp, temperature=298.15, bulk=bulk,
                                              electrodes={"left": rx})
    with pytest.raises(ValueError, match="electroneutral"):
        E.solve_tertiary_current_distribution(
            _strip(), species=sp, temperature=298.15,
            bulk={"right": E.ElectrolyteBulk(concentration={"M": 1.0, "X": 1.0}, electric_potential=0.0)})


def test_refuses_bad_scalars_and_tags():
    with pytest.raises(ValueError, match="electrical_conductivity"):
        E.solve_secondary_current_distribution(_strip(), electrical_conductivity=-1.0, temperature=298.15,
                                               prescribed_electric_potential={"left": 0.0})
    with pytest.raises(TypeError):
        E.solve_secondary_current_distribution(_strip(), electrical_conductivity="1", temperature=298.15,
                                               prescribed_electric_potential={"left": 0.0})
    with pytest.raises(ValueError, match="unknown edge tag"):
        E.solve_secondary_current_distribution(_strip(), electrical_conductivity=1.0, temperature=298.15,
                                               prescribed_electric_potential={"nowhere": 0.0})


def test_results_are_read_only():
    r = E.solve_secondary_current_distribution(_strip(), electrical_conductivity=1.0, temperature=298.15,
                                               prescribed_electric_potential={"left": 1.0, "right": 0.0})
    with pytest.raises(ValueError):
        np.asarray(r.electric_potential)[0] = 1.0
    with pytest.raises(TypeError):
        r.inward_current_per_depth["left"] = 0.0
    assert abs(r.inward_current_per_depth["left"] + r.inward_current_per_depth["right"]) <= 1e-12 * abs(r.inward_current_per_depth["left"])


def test_electroneutrality_with_two_anions():
    """Added after the registered injection run (post hoc): injection j6, electroneutrality written with |z_i|,
    equals the correct elimination for every two-ion electrolyte, so no registered case could show it. With two
    anions it breaks electroneutrality at once (0.4 of the largest concentration)."""
    m = rectangle_mesh(C.EC5_DELTA, C.EC5_DELTA / 10, 64, 1)
    sp = [E.Species(name="M", charge_number=2, diffusion_coefficient=1e-9),
          E.Species(name="Y", charge_number=-1, diffusion_coefficient=1.5e-9),
          E.Species(name="X", charge_number=-1, diffusion_coefficient=2e-9)]
    rx = E.ElectrodeReaction(electrode_potential=-2 / C.f, exchange_current_density=10.0, electrons=2,
                             stoichiometry={"M": 1.0}, cathodic_orders={"M": 1.0},
                             reference_concentration={"M": 100.0})
    r = E.solve_tertiary_current_distribution(
        m, species=sp, temperature=C.T, electrodes={"left": rx},
        bulk={"right": E.ElectrolyteBulk(concentration={"M": 100.0, "Y": 50.0, "X": 150.0}, electric_potential=0.0)})
    c = {k: np.asarray(v) for k, v in r.concentration.items()}
    assert np.abs(2 * c["M"] - c["Y"] - c["X"]).max() <= 1e-12 * np.abs(c["X"]).max()
    assert abs(sum(r.inward_current_per_depth.values())) <= 1e-9 * abs(r.inward_current_per_depth["left"])


@pytest.mark.parametrize("fV", [-4.0, -1.0, 1.0])
def test_three_ion_nernst_layer(fV):
    """Added after the registered runs (post hoc): a Nernst layer with three ions, M (z = +2, reacting), K (+1) and
    Y (-2), none of the registered cases. Closed form, p = f phi with p = 0 in the bulk: the inert ions have zero
    flux, so c_K = c_Kb e^-p and c_Y = c_Yb e^2p; electroneutrality gives c_M = A(p) = (2 c_Yb e^2p - c_Kb e^-p)/2;
    the cation flux is N = -D (A' + 2A) p' = -D dG/dx with G(p) = 2 c_Yb e^2p + c_Kb e^-p / 2, so
    N = -(D/delta) [G(0) - G(p0)]; p0 solves 2 F N = BV(V - p0/f; A(p0)/A(0))."""
    import math
    from scipy.optimize import brentq
    D, delta, cK, cY = 1e-9, C.EC5_DELTA, 50.0, 100.0
    A = lambda p: (2 * cY * math.exp(2 * p) - cK * math.exp(-p)) / 2
    G = lambda p: 2 * cY * math.exp(2 * p) + cK * math.exp(-p) / 2
    cb = A(0.0)
    i0 = 0.1 * 2 * C.F * D * cb / delta

    def g(p0):
        i_flux = 2 * C.F * (-(D / delta) * (G(0.0) - G(p0)))
        eta = fV / C.f - p0 / C.f
        return i_flux - i0 * (math.exp(0.5 * C.f * eta) - A(p0) / cb * math.exp(-0.5 * C.f * eta))

    lo = math.log(cK / (2 * cY)) / 3 + 1e-12  # A(p) > 0 above this
    grid = [lo + k * (8.0 - lo) / 4000 for k in range(4001)]
    pairs = [(a, b) for a, b in zip(grid, grid[1:]) if g(a) * g(b) <= 0]
    assert len(pairs) == 1
    p0 = brentq(g, *pairs[0], xtol=1e-15, rtol=1e-14)
    i_exact = 2 * C.F * (-(D / delta) * (G(0.0) - G(p0)))
    sp = [E.Species(name="M", charge_number=2, diffusion_coefficient=D),
          E.Species(name="K", charge_number=1, diffusion_coefficient=1.5 * D),
          E.Species(name="Y", charge_number=-2, diffusion_coefficient=0.8 * D)]
    rx = E.ElectrodeReaction(electrode_potential=fV / C.f, exchange_current_density=i0, electrons=2,
                             stoichiometry={"M": 1.0}, cathodic_orders={"M": 1.0}, reference_concentration={"M": cb})
    errs = []
    for nx in (64, 128):
        m = rectangle_mesh(delta, delta / 10, nx, 1)
        r = E.solve_tertiary_current_distribution(
            m, species=sp, temperature=C.T, electrodes={"left": rx},
            bulk={"right": E.ElectrolyteBulk(concentration={"M": cb, "K": cK, "Y": cY}, electric_potential=0.0)})
        errs.append(abs(r.inward_current_per_depth["left"] / (delta / 10) / i_exact - 1))
    assert errs[-1] <= 1e-6 and C.order(errs) >= 1.8, errs
