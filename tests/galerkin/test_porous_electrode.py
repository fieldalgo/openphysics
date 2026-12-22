# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Porous-electrode validation EP1-EP6 (docs/packages/galerkin/electrochemistry.md, section Validation), with the API
checks of PorousElectrode and PorousMedium. Thresholds are the pre-registered ones."""
import functools
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import porous_electrode_cases as P  # noqa: E402
from electrochemistry_cases import order  # noqa: E402

from galerkin import electrochemistry as E  # noqa: E402
from galerkin.mesh import layered_rectangle_mesh  # noqa: E402

ep1 = functools.cache(P.ep1)
ep2 = functools.cache(P.ep2)
ep3 = functools.cache(P.ep3)
ep5 = functools.cache(P.ep5)
ep6a = functools.cache(P.ep6a)
ep6b = functools.cache(P.ep6b)
ep6c = functools.cache(P.ep6c)

EP1_CASES = [(nu, r) for nu in P.EP1_NU for r in P.EP1_RATIO]


@pytest.mark.parametrize("nu,ratio", EP1_CASES, ids=[f"nu{nu:g}-ratio{r:g}" for nu, r in EP1_CASES])
def test_ep1_linear_kinetics(nu, ratio):
    o = ep1(nu, ratio)
    assert o["eta"][-1] <= 1e-3 and order(o["eta"]) >= 1.8, o["eta"]
    assert o["phi2_0"][-1] <= 1e-4 and order(o["phi2_0"]) >= 1.8, o["phi2_0"]
    assert max(o["reaction"]) <= 1e-9, o["reaction"]


@pytest.mark.parametrize("delta", P.EP2_DELTA)
def test_ep2_tafel_limit(delta):
    o = ep2(delta)
    assert max(o["f_eta_max"]) <= -15.0, o["f_eta_max"]  # the anodic term is below e^-15 of the cathodic
    assert o["f_eta"][-1] <= 1e-3 and order(o["f_eta"]) >= 1.8, o["f_eta"]
    assert o["i2"][-1] <= 1e-3, o["i2"]


def test_ep3_separator_in_series():
    o = ep3()
    assert o["eta"][-1] <= 1e-3 and order(o["eta"]) >= 1.8, o["eta"]
    assert o["phi2_0"][-1] <= 1e-4 and order(o["phi2_0"]) >= 1.8, o["phi2_0"]
    assert o["phi2_interface"][-1] <= 1e-4, o["phi2_interface"]
    assert max(o["reaction"]) <= 1e-9, o["reaction"]


def test_ep4_current_split_and_conservation():
    """The solid current leaving at the collector (from the residual) and the reaction integral each equal the
    electrolyte current entering, to 1e-9 of it; for EP5 the two phase balances with the manufactured sources."""
    runs = [ep1(nu, r) for nu, r in EP1_CASES] + [ep2(d) for d in P.EP2_DELTA] + [ep3()]
    worst = max(max(max(o["collector"]), max(o["reaction"])) for o in runs)
    assert worst <= 1e-9, worst
    o = ep5()
    assert max(o["solid_balance"]) <= 1e-9 and max(o["electrolyte_balance"]) <= 1e-9, o


def test_ep5_manufactured_2d():
    o = ep5()
    for key in ("phi1", "phi2"):
        l2, h1 = o[key + "_L2"], o[key + "_H1"]
        assert order(l2) >= 1.8 and l2[-1] <= 1e-3, (key, l2)
        assert order(h1) >= 0.9, (key, h1)


@pytest.mark.parametrize("factor", P.EP6A_FACTORS)
def test_ep6a_effective_diffusivity(factor):
    o = ep6a(factor)
    assert o["flux"] <= 1e-9 and o["flux_out"] <= 1e-9, o


def test_ep6b_manufactured_three_ions():
    o = ep6b()
    for key in ("M", "X", "Y", "phi1", "phi2"):
        l2, h1 = o[key + "_L2"], o[key + "_H1"]
        assert order(l2) >= 1.8 and l2[-1] <= 1e-3, (key, l2)
        assert order(h1) >= 0.9, (key, h1)


def test_ep6c_transient_conservation():
    o = ep6c()
    assert max(o["conservation"].values()) <= 1e-10, o["conservation"]
    assert o["depletion"] > 0.01, o  # the step does move the concentrations


def test_ep6d_electroneutrality():
    worst = max([ep6a(f)["neutrality"] for f in P.EP6A_FACTORS] + ep6b()["neutrality"] + [ep6c()["neutrality"]])
    assert worst <= 1e-12, worst


# -- API --------------------------------------------------------------------------------------------------------
def _cell(nx=8):
    return layered_rectangle_mesh([1e-4, 2e-4], 1e-5, nx, 1, region_names=["separator", "electrode"])


def _pe(**kw):
    args = dict(specific_interfacial_area=1e5, electrical_conductivity=10.0,
                reaction=E.ElectrodeReaction(exchange_current_density=1.0, kinetics="linear"))
    args.update(kw)
    return E.PorousElectrode(**args)


def test_porous_api_refusals():
    with pytest.raises(ValueError, match="no electrode_potential"):
        _pe(reaction=E.ElectrodeReaction(exchange_current_density=1.0, electrode_potential=0.1))
    with pytest.raises(ValueError, match=r"\(0, 1\]"):
        _pe(porosity=1.5)
    with pytest.raises(ValueError, match=r"\(0, 1\]"):
        E.PorousMedium(effective_transport_factor=0.0)
    with pytest.raises(TypeError):
        _pe(reaction=None)
    m = _cell()
    common = dict(electrical_conductivity={"separator": 3.0, "electrode": 1.0}, temperature=298.15,
                  inward_current_density={"left": 1.0})
    with pytest.raises(ValueError, match="unknown region"):
        E.solve_secondary_current_distribution(m, porous_regions={"cathode": _pe()},
                                               prescribed_electrode_potential={"right": 0.0}, **common)
    with pytest.raises(ValueError, match="must lie on a porous electrode"):
        E.solve_secondary_current_distribution(m, porous_regions={"electrode": _pe()},
                                               prescribed_electrode_potential={"left": 0.0}, **common)
    with pytest.raises(ValueError, match="needs a porous electrode"):
        E.solve_secondary_current_distribution(m, prescribed_electrode_potential={"right": 0.0},
                                               prescribed_electric_potential={"right": 0.0}, **common)
    with pytest.raises(ValueError, match="PorousMedium only scales species transport"):
        E.solve_secondary_current_distribution(m, porous_regions={"separator": E.PorousMedium(porosity=0.5)},
                                               prescribed_electric_potential={"right": 0.0}, **common)
    with pytest.raises(ValueError, match="electrode_potential"):
        E.solve_secondary_current_distribution(
            m, electrodes={"right": E.ElectrodeReaction(exchange_current_density=1.0)}, **common)
    with pytest.raises(ValueError, match="no value given"):
        E.solve_secondary_current_distribution(m, electrical_conductivity={"electrode": 1.0}, temperature=298.15,
                                               prescribed_electric_potential={"right": 0.0})
    with pytest.raises(ValueError, match="carried by the species"):
        E.solve_tertiary_current_distribution(
            m, species=P.ep6_species(), temperature=298.15,
            bulk={"left": E.ElectrolyteBulk(concentration=P.EP6C_C)}, inward_current_density={"right": 1.0})


def test_porous_result_fields():
    m = _cell()
    r = E.solve_secondary_current_distribution(
        m, electrical_conductivity={"separator": 3.0, "electrode": 1.0}, temperature=298.15,
        porous_regions={"electrode": _pe()}, prescribed_electrode_potential={"right": 0.0},
        inward_current_density={"left": 10.0})
    phi1 = np.asarray(r.electrode_potential)
    sep = m.nodes[:, 0] < 1e-4 - 1e-12
    assert np.all(np.isnan(phi1[sep])) and not np.any(np.isnan(phi1[~sep]))
    assert set(r.faradaic_current_per_depth) == {"electrode"}
    h = 1e-5
    assert r.inward_current_per_depth["left"] == pytest.approx(10.0 * h, rel=1e-12)
    assert r.inward_current_per_depth["right"] == pytest.approx(-10.0 * h, rel=1e-9)
    assert r.UNITS["electrode_potential"] == "V" and r.UNITS["faradaic_current_per_depth"] == "A/m"
    plain = E.solve_secondary_current_distribution(
        m, electrical_conductivity=1.0, temperature=298.15, prescribed_electric_potential={"left": 0.0},
        inward_current_density={"right": 1.0})
    assert plain.electrode_potential is None and dict(plain.faradaic_current_per_depth) == {}
