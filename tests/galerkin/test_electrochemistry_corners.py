# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Boundary currents and species rates where two tags of different kinds meet at a corner node.

Each row's residual at a node is shared only among the tags that prescribe that row: the charge (potential) row among
the tags that prescribe the potential, each species row among the tags that prescribe that species. A tag reports no
rate for a species it does not prescribe, and no current where it does not prescribe the potential (the natural
condition there passes none). Every configuration pairs different kinds of tags at the unit square's four corners;
the current and each species balance to 1e-12 of the largest term.
"""
import numpy as np
import pytest

from galerkin import rectangle_mesh
from galerkin import electrochemistry as E

T = 298.15
SIDES = ("left", "bottom", "right", "top")
FLUX = {"O": 2e-7, "R": -1e-7, "M": 1e-7, "X": 2e-7}  # inward species flux on an "F" side, mol/(m^2 s)
J_IN = 3.0  # inward current density on a "J" side, A/m^2
W = 1e-3  # the square's side, m


def _mesh():
    return rectangle_mesh(W, W, 6, 6)


def _supporting(config):
    """config: kind per side among P (potential), Bphi (bulk with potential), B0 (bulk), E (electrode), F (species
    flux), J (current density), C_O, C_R, C_OR (prescribed concentrations)."""
    species = [E.Species(name="O", charge_number=0, diffusion_coefficient=1e-9),
               E.Species(name="R", charge_number=0, diffusion_coefficient=2e-9)]
    kw = dict(bulk={}, electrodes={}, prescribed_concentration={}, prescribed_electric_potential={},
              inward_species_flux={}, inward_current_density={})
    for side, kind in zip(SIDES, config):
        if kind in ("Bphi", "B0"):
            kw["bulk"][side] = E.ElectrolyteBulk(concentration={"O": 10.0, "R": 4.0},
                                                 electric_potential=0.0 if kind == "Bphi" else None)
        elif kind == "P":
            kw["prescribed_electric_potential"][side] = 0.0
        elif kind == "E":
            kw["electrodes"][side] = E.ElectrodeReaction(
                electrode_potential=-0.05, exchange_current_density=1.0, stoichiometry={"O": -1.0, "R": 1.0},
                cathodic_orders={"O": 1.0}, anodic_orders={"R": 1.0},
                reference_concentration={"O": 10.0, "R": 4.0})
        elif kind == "F":
            kw["inward_species_flux"][side] = {"O": FLUX["O"], "R": FLUX["R"]}
        elif kind == "J":
            kw["inward_current_density"][side] = J_IN
        elif kind.startswith("C_"):
            kw["prescribed_concentration"][side] = {nm: {"O": 7.0, "R": 3.0}[nm] for nm in kind[2:]}
    r = E.solve_tertiary_current_distribution(
        _mesh(), species=species, temperature=T, transport="supporting-electrolyte", electrical_conductivity=1.0,
        initial_concentration={"O": 10.0, "R": 4.0}, **kw)
    return r, kw, ("O", "R")


def _nernst_planck(config):
    species = [E.Species(name="M", charge_number=2, diffusion_coefficient=0.7e-9),
               E.Species(name="X", charge_number=-1, diffusion_coefficient=2e-9)]
    kw = dict(bulk={}, electrodes={}, prescribed_electric_potential={}, inward_species_flux={})
    for side, kind in zip(SIDES, config):
        if kind in ("Bphi", "B0"):
            kw["bulk"][side] = E.ElectrolyteBulk(concentration={"M": 10.0, "X": 20.0},
                                                 electric_potential=0.0 if kind == "Bphi" else None)
        elif kind in ("P", "P+"):
            kw["prescribed_electric_potential"][side] = 0.0 if kind == "P" else 0.01
        elif kind == "E":
            kw["electrodes"][side] = E.ElectrodeReaction(
                electrode_potential=-0.02, exchange_current_density=1.0, electrons=2, stoichiometry={"M": 1.0},
                cathodic_orders={"M": 1.0}, reference_concentration={"M": 10.0})
        elif kind == "F":
            kw["inward_species_flux"][side] = {"M": FLUX["M"], "X": 2 * FLUX["M"]}  # electroneutral pair
    r = E.solve_tertiary_current_distribution(_mesh(), species=species, temperature=T, **kw)
    return r, kw, ("M", "X")


SUPPORTING = [("E", "C_O", "Bphi", "C_R"), ("P", "B0", "J", "C_OR"), ("Bphi", "F", "B0", "E"),
              ("P", "C_O", "E", "Bphi"), ("C_O", "C_R", "Bphi", "E"), ("J", "C_OR", "P", "F"),
              ("C_OR", "Bphi", "C_O", "B0")]
NERNST_PLANCK = [("E", "B0", "Bphi", "F"), ("P", "Bphi", "E", "B0"), ("B0", "P", "F", "E"),
                 ("Bphi", "B0", "P+", "B0")]
#: one uniform state at one potential: nothing drives a current or a flux
AT_REST = ("Bphi", "B0", "P", "B0")


def _check(r, kw, names, config):
    I = r.inward_current_per_depth
    total = sum(I.values())
    scale = max(abs(v) for v in I.values())
    assert abs(total) <= 1e-12 * scale, (config, dict(I))
    rates = r.inward_species_rate_per_depth
    for nm in names:
        given = sum(q[nm] * W for q in kw["inward_species_flux"].values() if nm in q)
        terms = [rates[t][nm] for t in rates] + [given]
        assert abs(sum(terms)) <= 1e-12 * max(abs(v) for v in terms), (config, nm,
                                                                         {t: dict(v) for t, v in rates.items()})
    # a tag that does not prescribe a row reports nothing through it
    for side, kind in zip(SIDES, config):
        if kind.startswith("C_"):
            for nm in names:
                if nm not in kind[2:]:
                    assert rates[side][nm] == 0.0, (config, side, nm)
            assert I[side] == 0.0, (config, side)
        if kind == "B0":
            assert I[side] == 0.0, (config, side)


@pytest.mark.parametrize("config", SUPPORTING, ids=["-".join(c) for c in SUPPORTING])
def test_corner_sharing_supporting_electrolyte(config):
    _check(*_supporting(config), config)


@pytest.mark.parametrize("config", NERNST_PLANCK, ids=["-".join(c) for c in NERNST_PLANCK])
def test_corner_sharing_nernst_planck(config):
    _check(*_nernst_planck(config), config)


def test_nothing_flows_at_rest():
    """Every current and species rate is zero in exact arithmetic, so there is no largest term to compare with
    (macOS on ARM computed -6e-36 A/m); they are compared with F z^2 D c and D c, the scales of migration and
    diffusion."""
    r, _, names = _nernst_planck(AT_REST)
    diffusion = 2e-9 * 20.0  # D c of X, mol/(m s)
    assert max(abs(v) for v in r.inward_current_per_depth.values()) <= 1e-12 * 96485.33212 * diffusion
    assert max(abs(rate[nm]) for rate in r.inward_species_rate_per_depth.values() for nm in names) <= 1e-12 * diffusion


def test_concentration_tag_at_a_potential_corner():
    """The reported case: a prescribed-concentration top meeting a bulk-with-potential right (supporting
    electrolyte); before the fix the corner's share of the current went to the concentration tag and was lost
    (12.5 % imbalance)."""
    m = rectangle_mesh(1e-3, 0.25e-3, 8, 2)
    species = [E.Species(name="O", charge_number=0, diffusion_coefficient=1e-9)]
    rx = E.ElectrodeReaction(electrode_potential=0.05, exchange_current_density=1.0, stoichiometry={"O": -1.0})
    r = E.solve_tertiary_current_distribution(
        m, species=species, temperature=T, transport="supporting-electrolyte", electrical_conductivity=1.0,
        bulk={"right": E.ElectrolyteBulk(concentration={"O": 10.0}, electric_potential=0.0)},
        electrodes={"left": rx}, prescribed_concentration={"top": {"O": 5.0}})
    I = r.inward_current_per_depth
    assert abs(I["left"] + I["right"]) <= 1e-12 * abs(I["left"]) and I["top"] == 0.0, dict(I)
