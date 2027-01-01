# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Range warnings of the phase-change documents (``thermal.phase_change2d`` and ``thermal.phase_change3d``).

The record check that both kinds share (``materials.<m>.phase_change``) warns, never refuses:

- ``W-MAGNITUDE`` on a phase's ``volumetric_heat_capacity`` outside [1e5, 1e7] J/(m^3 K) and on
  ``volumetric_latent_heat`` outside [2e6, 2e10] J/m^3 (0 passes): a value per mass written per volume;
- ``W-CELSIUS-AS-KELVIN`` on every absolute temperature of the document written in K or mK below 150 K (the
  melting, solidus and liquidus temperatures, the initial temperature, the prescribed values, each value of a list
  per study time, the ambient temperatures), once per path: the document-wide rule adds none where this one warned.

Each is acknowledged on its value, ``{"value": ..., "accept": {"<code>": "<reason>"}}``. The criteria, registered
before the code (docs/packages/simcase/thermal_phase_change2d.md#range-warnings):

- R1: every physmat material with a density and a specific heat, over the temperatures its tables cover: rho c of
  each solid or liquid lies in [1e5, 1e7] (23 materials; dry air, a gas, is listed and not counted).
- R1b: the sourced table ``TABLE`` below: per volume, 0 warnings; the values per mass written in the volumetric
  slots all warn, except boron's latent heat (about 4.6e6 J/kg), which is asserted to pass.
- R3: the slips are caught at their paths, in both kinds; each side of each bound.
- R4: an accept on the value acknowledges each code, and ``validate --strict`` exits 0; without it, 3.
- R2 and R5 are the repository's own documents and the old tests (``test_thermal_phase_change2d*.py``,
  ``test_phase_change3d_kind.py``), with the accepts the deliberate benchmark values need.
"""
from __future__ import annotations

import copy
import json
import math

import pytest

from simcase import Document
from simcase.cli import main

PC2, PC3 = "thermal.phase_change2d", "thermal.phase_change3d"
KINDS = (PC2, PC3)
CODES = ("W-MAGNITUDE", "W-CELSIUS-AS-KELVIN")
AT = "materials.pcm.phase_change"
REASON = "checked: the value is meant"


# ----------------------------------------------------------------------------- documents

def record(cs="1.8e6 J/(m^3 K)", cl="2.0e6 J/(m^3 K)", latent="2e8 J/m^3", **melt):
    melt = melt or {"melting_temperature": "300 K"}
    return {"source": "values of the test", "phase_change": {
        "solid": {"thermal_conductivity": "0.3 W/(m K)", "volumetric_heat_capacity": cs},
        "liquid": {"thermal_conductivity": "0.2 W/(m K)", "volumetric_heat_capacity": cl},
        "volumetric_latent_heat": latent, **melt}}


def document(kind, rec, initial="290 K", wall=None, ambient=None, radiation=None, inert=None):
    """A small document of ``kind`` with the phase-change material ``pcm``: ``wall`` a prescribed value or list on one
    side, ``ambient`` a convection ambient on another, ``radiation`` a radiation ambient (3D only), ``inert`` an
    inert record for a box inside the block (3D only)."""
    sides = ("left", "right") if kind == PC2 else ("x0", "x1")
    entry = {"type": kind, "initial_temperature": initial}
    if wall is not None:
        entry["prescribed_temperature"] = {sides[0]: wall}
    if ambient is not None:
        entry["convection"] = {sides[1]: {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": ambient}}
    materials = {"pcm": rec}
    study = {"type": "transient", "time": {"unit": "s", "values": [0, 1]}}
    if kind == PC2:
        entry["material"] = "pcm"
        return {"openphysics": "0.3", "name": "ranges", "geometry": {"length_unit": "mm", "depth": None,
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}}, "materials": materials,
                "physics": {"pc": entry}, "mesh": {"subdivision_count": [10, 2]}, "study": study}
    if radiation is not None:
        entry["radiation"] = {"z1": {"emissivity": 0.5, "ambient_temperature": radiation}}
    comp = {"dimension": "3d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10,
                                                               "zmin": 0, "zmax": 10},
            "background": {"material": "pcm"}}
    if inert is not None:
        materials["gap"] = inert
        comp["features"] = [{"name": "gap", "type": "box", "xmin": 3, "xmax": 7, "ymin": 3, "ymax": 7, "zmin": 3,
                             "zmax": 7, "material": "gap"}]
    return {"openphysics": "0.3", "name": "ranges", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": materials, "physics": {"pc": entry}, "mesh": {"element_size": "5 mm"}, "study": study}


def found(tree):
    """``[(code, path, acknowledged)]`` of the range codes of a validated document."""
    doc = Document.from_dict(copy.deepcopy(tree))
    doc.validate()
    assert not doc.diagnostics.errors, doc.diagnostics.errors
    return [(d.code, d.path, d.acknowledged) for d in doc.diagnostics if d.code in CODES]


def at(tree, code):
    return [p for c, p, _a in found(tree) if c == code]


def accepted(value, code):
    return {"value": value, "accept": {code: REASON}}


# ----------------------------------------------------------------------------- R1: physmat

def physmat_heat_capacities():
    """``{name: (lowest, highest rho c over the temperatures its tables cover)}`` of every physmat material with a
    density and a specific heat."""
    import numpy as np
    import physmat
    names = list(dict.fromkeys(physmat.names() + physmat.thermomechanical_names()
                               + physmat.temperature_table_names() + physmat.nonlinear_names()
                               + physmat.electrical_names()))
    out = {}
    for name in names:
        props = physmat.material(name).properties
        if not isinstance(props, dict) or "density" not in props or "specific_heat" not in props:
            continue
        ranges = [getattr(props[k].value, "range_k", None) for k in ("density", "specific_heat")]
        ranges = [r for r in ranges if r is not None]
        if not ranges:
            temperatures = [293.15]
        else:
            lo, hi = max(r[0] for r in ranges), min(r[1] for r in ranges)
            points = {lo, hi}
            for k in ("density", "specific_heat"):
                points |= {t for t in getattr(props[k].value, "temperature", ()) if lo <= t <= hi}
            points |= set(np.linspace(lo, hi, 21).tolist())
            temperatures = sorted(points)
        m = physmat.material(name)
        values = [m.property("density", temperature=t) * m.property("specific_heat", temperature=t)
                  for t in temperatures]
        out[name] = (float(min(values)), float(max(values)))
    return out


GASES = ("dry_air", "dry_air_vs_temperature")


def test_r1_physmat_solids_and_liquids_lie_in_the_heat_capacity_range():
    found_ = physmat_heat_capacities()
    condensed = {n: v for n, v in found_.items() if n not in GASES}
    assert len(condensed) == 23, sorted(condensed)
    outside = {n: v for n, v in condensed.items() if not (1e5 <= v[0] and v[1] <= 1e7)}
    assert outside == {}
    assert min(v[0] for v in condensed.values()) == pytest.approx(1.62e6, rel=0.01)       # tin
    assert max(v[1] for v in condensed.values()) == pytest.approx(4.20e6, rel=0.01)       # water
    for gas in GASES:                                    # listed, not counted: a gas is no phase-change material
        assert found_[gas][1] < 1e5
    # through the check itself: the lowest and highest of each, as a phase's heat capacity
    for name, (lo, hi) in condensed.items():
        tree = document(PC2, record(f"{lo!r} J/(m^3 K)", f"{hi!r} J/(m^3 K)"))
        assert found(tree) == [], name


# ----------------------------------------------------------------------------- R1b: a sourced table

#: Each row: densities (kg/m^3) of the solid and the liquid, the latent heat of melting per mass (J/kg), the heat
#: capacities per mass (J/(kg K)) of the solid and the liquid, and the melting temperature (K), each value with its
#: sources (the first is the one used; a second where one exists). Molar values are divided by the molar mass the
#: first source gives. "JANAF" is the NIST-JANAF Thermochemical Tables (Chase 1998) as the NIST Chemistry WebBook's
#: Shomate parameters: Cp of the solid at 298.15 K (or at the melting point where stated) and of the liquid at the
#: melting point, and the enthalpy of fusion as H(liquid) - H(solid) at the melting point; "Wikipedia" is the
#: element's or compound's English article (infobox), read 2026-12. A row's own composition (moist ground, the
#: wallboard) is the arithmetic of its constituents' sourced values, written out.
WIKI = "Wikipedia, infobox"
JANAF = "NIST-JANAF (Chase 1998), Shomate parameters in the NIST Chemistry WebBook"

CS_M, HG_M, LI_M, K_M, GA_M = 0.13290545, 0.200592, 0.00694, 0.0390983, 0.069723
SI_M, W_M, B_M, N2_M, AR_M, H2_M = 0.028085, 0.18384, 0.01081, 0.0280134, 0.039948, 0.00201588
LIF_M, NANO3_M, C18_M = 0.025939, 0.0849947, 0.2544943
#: n-octadecane, a paraffin wax: Faden et al., "Review of thermophysical property data of octadecane for
#: phase-change studies", Materials 12 (2019) 2974, Appendix A.1 fits at the melting point 301.13 K
WAX = {"rho_s": (867.91, "Faden et al. 2019, Eq. A5"),
       "rho_l": (979.83 - 0.6742 * 301.13, "Faden et al. 2019, Eq. A7 at 301.13 K"),
       "L": (236.98e3, "Faden et al. 2019, Eq. A3", "NIST WebBook 61.706 kJ/mol (Messerly et al. 1967): 242.5 kJ/kg"),
       "c_s": ((-1.0291 + 0.009797 * 301.13) * 1e3, "Faden et al. 2019, Eq. A9 at 301.13 K",
               "NIST WebBook 485.64 J/(mol K) at 298.15 K (Messerly et al. 1967): 1908 J/(kg K)"),
       "c_l": ((3.2467 - 0.008861 * 301.13 + 1.82147e-5 * 301.13 ** 2) * 1e3, "Faden et al. 2019, Eq. A11 at 301.13 K",
               "NIST WebBook 564.4 J/(mol K) at 300 K (Parks et al. 1949): 2218 J/(kg K)"),
       "T": (301.13, "Faden et al. 2019, Eq. A1", "NIST WebBook 301.0 K")}
#: soil constituents, de Vries (1963) as tabulated in the Daisy technical manual, ch. 5, Table 5.1
MINERAL, ICE_DV, WATER_DV = (2650, 750), (920, 2050), (1000, 4192)
AIR_DV = (1.25, 1005)
#: moist ground, 2 % ice by volume: 60 % clay minerals and 38 % air by volume (a composition of the test); thawed,
#: the ice is 1.84 % water and the air takes the rest
GROUND_V = {"mineral": 0.60, "ice": 0.02, "air": 0.38}
GROUND_RHO = GROUND_V["mineral"] * MINERAL[0] + GROUND_V["ice"] * ICE_DV[0] + GROUND_V["air"] * AIR_DV[0]
GROUND_WATER = GROUND_V["ice"] * ICE_DV[0] / WATER_DV[0]
GROUND_CS = (GROUND_V["mineral"] * MINERAL[0] * MINERAL[1] + GROUND_V["ice"] * ICE_DV[0] * ICE_DV[1]
             + GROUND_V["air"] * AIR_DV[0] * AIR_DV[1]) / GROUND_RHO
GROUND_CL = (GROUND_V["mineral"] * MINERAL[0] * MINERAL[1] + GROUND_WATER * WATER_DV[0] * WATER_DV[1]
             + (1 - GROUND_V["mineral"] - GROUND_WATER) * AIR_DV[0] * AIR_DV[1]) / GROUND_RHO
ICE_L = 333.55e3                              # J/kg, Wikipedia "Enthalpy of fusion", water
#: gypsum wallboard, Gypsum Association GA-235-10: 1/2 in (12.7 mm) board 9.8 kg/m^2, specific heat 1090 J/(kg K)
#: (from the ASHRAE Handbook of Fundamentals). With 10 % wax by mass in its pores: the density is the board's over
#: 0.9, and the latent heat and the heat capacities per mass are the mass-weighted sums
BOARD_RHO, BOARD_C = 9.8 / 0.0127, 1090.0
WALLBOARD_RHO = BOARD_RHO / 0.9

TABLE = {
    "caesium": {"rho_s": (1886, WIKI + " (20 C)"), "rho_l": (1843, WIKI + " (liquid at the m.p.)"),
                "L": (2.09e3 / CS_M, WIKI + " 2.09 kJ/mol", JANAF + ": 2.087 kJ/mol"),
                "c_s": (32.210 / CS_M, WIKI + " 32.210 J/(mol K)", JANAF + ": 32.24 J/(mol K)"),
                "c_l": (32.40 / CS_M, JANAF + ": 32.40 J/(mol K) at 301.55 K"),
                "T": (301.7, WIKI, JANAF + ": 301.55 K")},
    "mercury": {"rho_s": (HG_M / 14.1423e-6, "Vukalovich, Fokin and Yakovlev, NASA technical translation (NTRS "
                                             "19690024820): 14.1423 cm^3/mol at the m.p.", WIKI + " 14.184 g/cm^3"),
                "rho_l": (13545.854, "Holman and ten Seldam, J. Phys. Chem. Ref. Data 23, 807 (1994), at 293.15 K",
                          WIKI + " 13.546 g/cm^3"),
                "L": (2.29e3 / HG_M, WIKI + " 2.29 kJ/mol", "WebElements 2.29 kJ/mol"),
                "c_s": (28.484 / HG_M, "Vukalovich, Fokin and Yakovlev (NTRS 19690024820): 28.484 J/(mol K) at "
                                       "the m.p."),
                "c_l": (27.89 / HG_M, "Holman and ten Seldam 1994, Table 15, 298.15 K", "WebElements 27.98 J/(mol K)"),
                "T": (234.3210, WIKI, "Vukalovich et al.: 234.28 K")},
    "lithium": {"rho_s": (533.4, WIKI + " (20 C)"), "rho_l": (512, WIKI + " (liquid at the m.p.)"),
                "L": (3.00e3 / LI_M, WIKI + " 3.00 kJ/mol", JANAF + ": 3.000 kJ/mol"),
                "c_s": (24.860 / LI_M, WIKI + " 24.860 J/(mol K)", JANAF + ": 24.63 J/(mol K)"),
                "c_l": (30.39 / LI_M, JANAF + ": 30.39 J/(mol K) at 453.69 K"),
                "T": (453.65, WIKI, JANAF + ": 453.69 K")},
    "potassium": {"rho_s": (859.0, WIKI + " (20 C)"), "rho_l": (829.48, WIKI + " (liquid at the m.p.)"),
                  "L": (2.33e3 / K_M, WIKI + " 2.33 kJ/mol", JANAF + ": 2.335 kJ/mol"),
                  "c_s": (29.6 / K_M, WIKI + " 29.6 J/(mol K)", JANAF + ": 29.56 J/(mol K)"),
                  "c_l": (32.22 / K_M, JANAF + ": 32.22 J/(mol K) at 336.35 K"),
                  "T": (336.7, WIKI, JANAF + ": 336.35 K")},
    "gallium": {"rho_s": (5907, WIKI + " (20 C)"), "rho_l": (6095, WIKI + " (liquid at the m.p.)"),
                "L": (5.59e3 / GA_M, WIKI + " 5.59 kJ/mol", JANAF + ": 5.595 kJ/mol"),
                "c_s": (25.86 / GA_M, WIKI + " 25.86 J/(mol K)", JANAF + ": 26.04 J/(mol K)"),
                "c_l": (28.45 / GA_M, JANAF + ": 28.45 J/(mol K) at 302.92 K"),
                "T": (302.9146, WIKI)},
    "a paraffin wax (n-octadecane)": {
                "rho_s": WAX["rho_s"], "rho_l": WAX["rho_l"], "L": WAX["L"], "c_s": WAX["c_s"], "c_l": WAX["c_l"],
                "T": WAX["T"]},
    "ice and water": {"rho_s": (916.7, "Wikipedia, Ice: 0.9167 g/cm^3 at 0 C", "de Vries 1963 (Daisy Table 5.1): 920"),
                      "rho_l": (999.84, "Thiesen 1904 (physmat liquid_water_vs_temperature) at 273.15 K"),
                      "L": (ICE_L, "Wikipedia, Enthalpy of fusion: 333.55 J/g", "Wikipedia, Ice: about 80 cal/g"),
                      "c_s": (0.5057 * 4184, "Wikipedia, Ice: 0.5057 cal/(g K) at 0 C",
                              "de Vries 1963 (Daisy Table 5.1): 2050 J/(kg K)"),
                      "c_l": (4202.2, "Osborne, Stimson and Ginnings 1939 (physmat liquid_water_vs_temperature) at "
                                      "278.15 K", "de Vries 1963 (Daisy Table 5.1): 4192 J/(kg K) at 10 C"),
                      "T": (273.15, "the ice point")},
    "NaNO3": {"rho_s": (2257, WIKI, "D'Aguanno et al., Sci. Rep. 8 (2018) 10485: experiment 2.257 g/cm^3"),
              "rho_l": ((2.1247 - 7.15e-4 * 306) * 1e3, "Bauer and Bonk, Int. J. Thermophys. (2018), Table 1 (after "
                                                        "Janz): 2.1247 - 7.15e-4 T/C g/cm^3 at 306 C"),
              "L": (178e3, WIKI + " 178 J/g", "Durth et al., Sol. Energy (2019), Table 6: 191.3 J/g"),
              "c_s": (93.05 / NANO3_M, WIKI + " 93.05 J/(mol K)"),
              "c_l": (1614.9, "Durth et al. 2019, Table 5 (modulated DSC): 1.6149 J/(g K)",
                      "D'Aguanno et al. 2018: 1.805 J/(g K) (molecular dynamics)"),
              "T": (581, WIKI, "D'Aguanno et al. 2018: experiment 581 K")},
    "LiF": {"rho_s": (2635, WIKI), "rho_l": ((2.294 - 0.441e-3 * 1121.3) * 1e3, "Janz and Tomkins, J. Phys. Chem. "
                                                                              "Ref. Data 12, 591 (1983), Table 39, 0 %"),
            "L": (27.06e3 / LIF_M, JANAF + ": 27.06 kJ/mol at 1121.3 K"),
            "c_s": (1507, WIKI + " 1.507 J/(g K)", JANAF + ": 41.89 J/(mol K)"),
            "c_l": (64.18 / LIF_M, JANAF + ": 64.18 J/(mol K)"),
            "T": (1121.3, JANAF, WIKI + " 1118 K")},
    "silicon": {"rho_s": (2329.085, WIKI + " (20 C)"), "rho_l": (2570, WIKI + " (liquid at the m.p.)"),
                "L": (50.21e3 / SI_M, WIKI + " 50.21 kJ/mol", JANAF + ": 50.21 kJ/mol"),
                "c_s": (19.789 / SI_M, WIKI + " 19.789 J/(mol K)", JANAF + ": 19.99 J/(mol K)"),
                "c_l": (27.20 / SI_M, JANAF + ": 27.20 J/(mol K)"),
                "T": (1687, WIKI, JANAF + ": 1685 K")},
    "tungsten": {"rho_s": (19254, WIKI + " (20 C)"), "rho_l": (17600, WIKI + " (liquid at the m.p.)"),
                 "L": (52.31e3 / W_M, WIKI + " 52.31 kJ/mol", JANAF + ": 35.39 kJ/mol (the two differ)"),
                 "c_s": (24.27 / W_M, WIKI + " 24.27 J/(mol K)", JANAF + ": 24.31 J/(mol K)"),
                 "c_l": (35.56 / W_M, JANAF + ": 35.56 J/(mol K)"),
                 "T": (3695, WIKI, JANAF + ": 3680 K")},
    "boron": {"rho_s": (2350, "Wikipedia, Allotropes of boron: beta-rhombohedral 2.35 g/cm^3"),
              "rho_l": (2080, WIKI + " (liquid at the m.p.)"),
              "L": (50.2e3 / B_M, WIKI + " 50.2 kJ/mol", JANAF + ": 50.21 kJ/mol"),
              "c_s": (11.087 / B_M, WIKI + " 11.087 J/(mol K)", JANAF + ": 11.22 J/(mol K)"),
              "c_l": (31.75 / B_M, JANAF + ": 31.75 J/(mol K)"),
              "T": (2349, WIKI, JANAF + ": 2350 K")},
    "nitrogen": {"rho_s": (0.0134 * 63.151 ** 2 - 0.6981 * 63.151 + 1038.1, "Trowbridge et al. 2016 fit, as given in "
                                                                          "Wikipedia, Solid nitrogen, at 63.151 K"),
                 "rho_l": (30.957 * N2_M * 1e3, "Span et al., J. Phys. Chem. Ref. Data 29, 1361 (2000), saturated "
                                                "liquid at 63.151 K: 30.957 mol/dm^3"),
                 "L": (25.8e3, "Engineering ToolBox, Nitrogen: 25800 J/kg", WIKI + " 0.72 kJ/mol"),
                 "c_s": (926.91 * math.exp(0.0093 * 63.151), "Trowbridge et al. 2016 fit, as given in Wikipedia, "
                                                             "Solid nitrogen, at 63.151 K"),
                 "c_l": (56.03 / N2_M, "Span et al. 2000, saturated liquid at 63.151 K: 56.03 J/(mol K)"),
                 "T": (63.151, "Span et al. 2000 (triple point)", WIKI + " 63.23 K (m.p.)")},
    "argon": {"rho_s": (1623.9, "arXiv:1504.00633, triple-point solid density 1.6239 g/cm^3"),
              "rho_l": (1416.77, "Tegeler, Span and Wagner, J. Phys. Chem. Ref. Data 28, 779 (1999), saturated "
                                 "liquid at 83.8058 K", "arXiv:1504.00633: 1.41680 g/cm^3"),
              "L": (284.5 * 4.184 / AR_M, "Flubacher, Leadbetter and Morrison, Proc. Phys. Soc. 78 (1961): 284.5 "
                                          "cal/mol", WIKI + " 1.18 kJ/mol"),
              "c_s": (30.35 / AR_M, "Maltby et al., equation of state for solid argon (after Flubacher et al.): "
                                    "30.35 J/(mol K) at 70 K, below the 83.8 K melting point"),
              "c_l": (1115.7, "Tegeler et al. 1999, saturated liquid at 83.8058 K: 1.1157 kJ/(kg K)"),
              "T": (83.8058, "Tegeler et al. 1999 (triple point, ITS-90)")},
    "hydrogen": {"rho_s": (86, "Wikipedia, Solid hydrogen: 0.086 g/cm^3", "arXiv:2211.06518: 0.086 g/cm^3"),
                 "rho_l": (H2_M / 26.17e-6, "NBS Monograph 94 (Roder et al. 1965), Table IX, parahydrogen saturated "
                                            "liquid at 13.803 K: 26.17 cm^3/mol", "arXiv:2211.06518: 0.07691 g/cm^3"),
                 "L": (28.03 * 4.184 / H2_M, "NBS Monograph 94: 28.03 cal/mol at 13.803 K",
                       "J. Chem. Phys. (1965), heat of fusion of solid parahydrogen: 28.04 cal/mol"),
                 # not found tabulated: the Debye T^3 law with theta = 122 K (Roberts and Daunt, J. Low Temp. Phys.
                 # 1972) at 13.803 K, 2.82 J/(mol K); it is a lower bound (NBS Monograph 94's solid entropy, 1.647
                 # J/(mol K) to 13.803 K, gives 4.94 under the same law)
                 "c_s": (12 * math.pi ** 4 / 5 * 8.314462618 * (13.803 / 122) ** 3 / H2_M,
                         "derived: Debye T^3 law, theta 122 K (Roberts and Daunt 1972), at 13.803 K"),
                 "c_l": (13.13 / H2_M, "NBS Monograph 94, Table IX: 13.13 J/(mol K) at 13.803 K"),
                 "T": (13.803, "NBS Monograph 94 (parahydrogen triple point)", WIKI + " 14.01 K")},
    "moist ground (2 % ice by volume)": {
                 "rho_s": (GROUND_RHO, "composition of the test; de Vries 1963 (Daisy Table 5.1) densities"),
                 "rho_l": (GROUND_RHO, "the same mass and volume, thawed"),
                 "L": (GROUND_V["ice"] * ICE_DV[0] * ICE_L / GROUND_RHO, "2 % ice of 920 kg/m^3 at 333.55 J/g"),
                 "c_s": (GROUND_CS, "de Vries 1963 (Daisy Table 5.1): volume-weighted rho c"),
                 "c_l": (GROUND_CL, "de Vries 1963 (Daisy Table 5.1): volume-weighted rho c"),
                 "T": (273.15, "the ice point")},
    "a wallboard with 10 % wax by mass": {
                 "rho_s": (WALLBOARD_RHO, "GA-235-10: 9.8 kg/m^2 at 12.7 mm, over 0.9"),
                 "rho_l": (WALLBOARD_RHO, "the same"),
                 "L": (0.1 * WAX["L"][0], "10 % of the wax's (Faden et al. 2019)"),
                 "c_s": (0.9 * BOARD_C + 0.1 * WAX["c_s"][0], "GA-235-10 1090 J/(kg K) and the wax's, by mass"),
                 "c_l": (0.9 * BOARD_C + 0.1 * WAX["c_l"][0], "GA-235-10 1090 J/(kg K) and the wax's, by mass"),
                 "T": WAX["T"]},
}
#: the one value per mass that the latent heat range does not catch, asserted, not hidden
PASSES_PER_MASS = {("boron", "L")}


def per_volume(row):
    """``(rho_s c_s, rho_l c_l, rho_s L)``."""
    return row["rho_s"][0] * row["c_s"][0], row["rho_l"][0] * row["c_l"][0], row["rho_s"][0] * row["L"][0]


def table_document(row, kind, cs, cl, latent):
    """The row's record at its own melting temperature, starting 1 K below; a cryogenic one accepts
    W-CELSIUS-AS-KELVIN on both values (they are meant)."""
    t = row["T"][0]

    def temperature(value):
        text = f"{value!r} K"
        return accepted(text, "W-CELSIUS-AS-KELVIN") if value < 150 else text
    rec = record(f"{cs!r} J/(m^3 K)", f"{cl!r} J/(m^3 K)", f"{latent!r} J/m^3",
                 melting_temperature=temperature(t))
    return document(kind, rec, initial=temperature(t - 1))


def test_r1b_every_value_has_a_source_and_the_table_uses_more_than_one():
    firsts = set()
    for name, row in TABLE.items():
        assert set(row) == {"rho_s", "rho_l", "L", "c_s", "c_l", "T"}, name
        for key, entry in row.items():
            assert len(entry) >= 2 and all(isinstance(s, str) and s for s in entry[1:]), (name, key)
            assert math.isfinite(entry[0]) and entry[0] > 0, (name, key)
            firsts.add(entry[1].split(",")[0].split(" ")[0])
    assert len(TABLE) == 17 and len(firsts) >= 5
    # the products the registration names, by order of magnitude
    assert per_volume(TABLE["caesium"])[2] == pytest.approx(3.0e7, rel=0.05)
    assert per_volume(TABLE["boron"])[2] == pytest.approx(1.09e10, rel=0.02)
    assert per_volume(TABLE["ice and water"])[2] == pytest.approx(3.06e8, rel=0.01)
    assert 2e6 < per_volume(TABLE["hydrogen"])[2] < 1e7
    assert 2e6 < per_volume(TABLE["moist ground (2 % ice by volume)"])[2] < 1e7
    assert TABLE["boron"]["L"][0] == pytest.approx(4.64e6, rel=0.01)


@pytest.mark.parametrize("name", list(TABLE))
def test_r1b_per_volume_no_warning(name):
    row = TABLE[name]
    cs, cl, latent = per_volume(row)
    assert 1e5 <= cs <= 1e7 and 1e5 <= cl <= 1e7 and 2e6 <= latent <= 2e10, (cs, cl, latent)
    for kind in KINDS:
        got = found(table_document(row, kind, cs, cl, latent))
        assert [g for g in got if g[0] == "W-MAGNITUDE"] == [], (kind, got)
        assert all(g[2] == REASON for g in got), got                     # only the accepted cryogenic values


@pytest.mark.parametrize("name", list(TABLE))
def test_r1b_per_mass_in_the_volumetric_slot_warns(name):
    row = TABLE[name]
    got = at(table_document(row, PC2, row["c_s"][0], row["c_l"][0], row["L"][0]), "W-MAGNITUDE")
    expected = {f"{AT}.solid.volumetric_heat_capacity", f"{AT}.liquid.volumetric_heat_capacity",
                f"{AT}.volumetric_latent_heat"}
    if (name, "L") in PASSES_PER_MASS:
        expected.remove(f"{AT}.volumetric_latent_heat")
        assert 2e6 < row["L"][0] < 2e10
    assert sorted(got) == sorted(expected)


# ----------------------------------------------------------------------------- R3: the slips

@pytest.mark.parametrize("kind", KINDS)
def test_r3_a_heat_capacity_per_mass_warns(kind):
    tree = document(kind, record(cs="2000 J/(m^3 K)"))
    assert at(tree, "W-MAGNITUDE") == [f"{AT}.solid.volumetric_heat_capacity"]
    doc = Document.from_dict(tree)
    message = next(d.message for d in doc.diagnostics if d.code == "W-MAGNITUDE")
    assert "100000 to 1e+07 J/(m^3 K)" in message and "density" in message and '"accept"' in message


@pytest.mark.parametrize("kind", KINDS)
def test_r3_a_latent_heat_per_mass_warns(kind):
    assert at(document(kind, record(latent="2e5 J/m^3")), "W-MAGNITUDE") == [f"{AT}.volumetric_latent_heat"]


@pytest.mark.parametrize("kind", KINDS)
def test_r3_celsius_throughout_warns_at_every_low_value(kind):
    """Melting at 50 K, the rest of the document in Celsius values written as K."""
    tree = document(kind, record(melting_temperature="50 K"), initial="20 K",
                    wall={"unit": "K", "values": [20, 80]}, ambient="25 K",
                    radiation="22 K" if kind == PC3 else None)
    got = at(tree, "W-CELSIUS-AS-KELVIN")
    expected = [f"{AT}.melting_temperature", "physics.pc.initial_temperature",
                f"physics.pc.prescribed_temperature.{'left' if kind == PC2 else 'x0'}",
                f"physics.pc.convection.{'right' if kind == PC2 else 'x1'}.ambient_temperature"]
    if kind == PC3:
        expected.append("physics.pc.radiation.z1.ambient_temperature")
    assert sorted(got) == sorted(expected)


@pytest.mark.parametrize("kind", KINDS)
def test_r3_a_solder_in_celsius_warns_at_its_start(kind):
    """Melting at 183, a start at 25 and a heater (a convection ambient) at 220, all written as K: no value reaches 250 K (the document-wide
    rule says nothing) and the melting point is above 150 K; the start at 25 K warns."""
    tree = document(kind, record(melting_temperature="183 K"), initial="25 K", ambient="220 K")
    assert at(tree, "W-CELSIUS-AS-KELVIN") == ["physics.pc.initial_temperature"]


@pytest.mark.parametrize("kind", KINDS)
def test_r3_one_warning_at_a_path_both_rules_hit(kind):
    tree = document(kind, record(), initial="25 K", ambient="300 K")
    got = [g for g in found(tree) if g[0] == "W-CELSIUS-AS-KELVIN"]
    assert [g[1] for g in got] == ["physics.pc.initial_temperature"]
    doc = Document.from_dict(tree)
    message = next(d.message for d in doc.diagnostics if d.code == "W-CELSIUS-AS-KELVIN")
    assert "cryogenic" in message and "25 degC" in message                       # the kind's own words


@pytest.mark.parametrize("kind", KINDS)
def test_r3_a_list_per_time_is_checked_value_by_value(kind):
    side = "left" if kind == PC2 else "x0"
    tree = document(kind, record(), initial="290 K", wall={"unit": "K", "values": [290, 120]})
    assert at(tree, "W-CELSIUS-AS-KELVIN") == [f"physics.pc.prescribed_temperature.{side}"]
    message = next(d.message for d in Document.from_dict(tree).diagnostics if d.code == "W-CELSIUS-AS-KELVIN")
    assert "values[1] = 120 K" in message
    tree = document(kind, record(), initial="290 K", wall={"unit": "degC", "values": [16.85, -153.15]})
    assert at(tree, "W-CELSIUS-AS-KELVIN") == []                                   # written in degC: meant


def test_r3_initial_temperatures_per_region_are_checked_one_by_one():
    tree = document(PC3, record(), initial={"background": "290 K", "gap": "20 K"},
                    inert={"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": "2e6 J/(m^3 K)"})
    assert at(tree, "W-CELSIUS-AS-KELVIN") == ["physics.pc.initial_temperature.gap"]


BOUNDS = [
    # (slot, value, warns)
    ("cs", "1e5 J/(m^3 K)", False), ("cs", "99999 J/(m^3 K)", True),
    ("cs", "1e7 J/(m^3 K)", False), ("cs", "1.00001e7 J/(m^3 K)", True),
    ("cl", "0.1 MJ/(m^3 K)", False), ("cl", "0.0999 MJ/(m^3 K)", True),
    ("latent", "2e6 J/m^3", False), ("latent", "1.99999e6 J/m^3", True),
    ("latent", "2e10 J/m^3", False), ("latent", "2.00001e10 J/m^3", True),
    ("latent", "0 J/m^3", False), ("latent", "1 J/m^3", True),
    ("T", "150 K", False), ("T", "149.999 K", True), ("T", "150000 mK", False), ("T", "149999 mK", True),
]


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("slot, value, warns", BOUNDS)
def test_r3_each_side_of_each_bound(kind, slot, value, warns):
    if slot == "T":
        tree = document(kind, record(melting_temperature="300 K"), initial=value)
        path, code = "physics.pc.initial_temperature", "W-CELSIUS-AS-KELVIN"
    else:
        tree = document(kind, record(**{slot: value}))
        path = {"cs": f"{AT}.solid.volumetric_heat_capacity", "cl": f"{AT}.liquid.volumetric_heat_capacity",
                "latent": f"{AT}.volumetric_latent_heat"}[slot]
        code = "W-MAGNITUDE"
    assert at(tree, code) == ([path] if warns else [])


@pytest.mark.parametrize("kind", KINDS)
def test_r3_a_mushy_range_is_checked_at_both_ends(kind):
    tree = document(kind, record(solidus_temperature="40 K", liquidus_temperature="45 K"), initial="30 K")
    assert sorted(at(tree, "W-CELSIUS-AS-KELVIN")) == sorted(
        [f"{AT}.solidus_temperature", f"{AT}.liquidus_temperature", "physics.pc.initial_temperature"])


def test_r3_an_inert_region_is_not_checked():
    """An inert region may be a gas: air at about 1.2e3 J/(m^3 K) gives no warning."""
    air = {"thermal_conductivity": "0.026 W/(m K)", "volumetric_heat_capacity": "1.2e3 J/(m^3 K)"}
    tree = document(PC3, record(), inert=air)
    assert found(tree) == []


def test_r3_the_other_kinds_keep_the_document_wide_rule():
    """A thermal.transient3d document has no kind rule: below 150 K, only beside a value of at least 250 K."""
    tree = document(PC3, record(), initial="25 K", ambient="300 K")
    entry = tree["physics"]["pc"]
    tree["materials"]["pcm"] = {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": "2e6 J/(m^3 K)"}
    entry["type"] = "thermal.transient3d"
    doc = Document.from_dict(tree)
    got = [d for d in doc.diagnostics if d.code == "W-CELSIUS-AS-KELVIN"]
    assert [d.path for d in got] == ["physics.pc.initial_temperature"] and "250 K" in got[0].message


# ----------------------------------------------------------------------------- R4: acknowledgement

def validate_strict(tree, tmp_path, name):
    path = tmp_path / f"{name}.json"
    path.write_text(json.dumps(tree), encoding="utf-8")
    return main(["validate", "--strict", str(path)])


NITROGEN = TABLE["nitrogen"]


def nitrogen(accept_melting, accept_start):
    """A correct nitrogen document: melting at 63.151 K, a start at 60 K (both below 150 K and meant)."""
    cs, cl, latent = per_volume(NITROGEN)
    melt, start = "63.151 K", "60 K"
    rec = record(f"{cs!r} J/(m^3 K)", f"{cl!r} J/(m^3 K)", f"{latent!r} J/m^3",
                 melting_temperature=accepted(melt, "W-CELSIUS-AS-KELVIN") if accept_melting else melt)
    rec["source"] = "Span et al. 2000 and Trowbridge et al. 2016 (tests/simcase/test_phase_change_ranges.py, TABLE)"
    return rec, accepted(start, "W-CELSIUS-AS-KELVIN") if accept_start else start


@pytest.mark.parametrize("kind", KINDS)
def test_r4_magnitude_on_a_latent_heat_is_acknowledged_on_its_value(kind, tmp_path, capsys):
    plain = document(kind, record(latent="2e5 J/m^3"))
    assert validate_strict(plain, tmp_path, "plain") == 3
    ok = document(kind, record(latent=accepted("2e5 J/m^3", "W-MAGNITUDE")))
    assert found(ok) == [("W-MAGNITUDE", f"{AT}.volumetric_latent_heat.value", REASON)]
    assert validate_strict(ok, tmp_path, "accepted") == 0
    # the physics entry's accept does not reach a value's warning (as for the reader's): it is noted
    entry = document(kind, record(latent="2e5 J/m^3"))
    entry["physics"]["pc"]["accept"] = {"W-MAGNITUDE": REASON}
    doc = Document.from_dict(entry)
    assert [d.acknowledged for d in doc.diagnostics if d.code == "W-MAGNITUDE"] == [None]
    assert any(d.code == "I-ACCEPT-UNUSED" for d in doc.diagnostics)
    capsys.readouterr()


@pytest.mark.parametrize("kind", KINDS)
def test_r4_celsius_on_a_nitrogen_document_is_acknowledged_on_each_value(kind, tmp_path, capsys):
    for melting, start, code in ((True, True, 0), (False, False, 3), (True, False, 3), (False, True, 3)):
        rec, initial = nitrogen(melting, start)
        tree = document(kind, rec, initial=initial)
        got = found(tree)
        assert sorted(g[1].removesuffix(".value") for g in got) == [f"{AT}.melting_temperature",
                                                                    "physics.pc.initial_temperature"]
        assert all((g[2] == REASON) == g[1].endswith(".value") for g in got)
        assert validate_strict(tree, tmp_path, f"n2_{melting}_{start}") == code, (melting, start)
    capsys.readouterr()


def test_r4_the_warnings_are_never_refusals(tmp_path, capsys):
    tree = document(PC2, record(cs="2000 J/(m^3 K)", latent="2e5 J/m^3"), initial="25 K")
    path = tmp_path / "slips.json"
    path.write_text(json.dumps(tree), encoding="utf-8")
    assert main(["validate", str(path)]) == 0
    capsys.readouterr()


def test_r4_a_second_validation_adds_no_second_warning():
    doc = Document.from_dict(document(PC3, record(cs="2000 J/(m^3 K)", latent="2e5 J/m^3"), initial="25 K",
                                      ambient="300 K"))
    before = [(d.code, d.path) for d in doc.diagnostics if d.code in CODES]
    doc.validate()
    doc.validate()
    assert [(d.code, d.path) for d in doc.diagnostics if d.code in CODES] == before
    assert len(before) == 3 and len(set(before)) == 3


# ----------------------------------------------------------------------------- R2: the repository's documents

def repository_documents():
    """Every phase-change document of the repository: the examples (files and builders), the 3D user-pass files and
    the test builders of the two kinds, with the zero-latent-heat document of D5."""
    from pathlib import Path

    from simcase import examples
    import test_phase_change3d_kind as pc3
    import test_thermal_phase_change2d as pc2
    import test_thermal_phase_change2d_regions as regions
    root = Path(__file__).resolve().parents[2]
    out = {}
    for path in sorted([*root.glob("examples/**/*.json"), *root.glob("tests/simcase/phase_change3d_documents/*.json")]):
        tree = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(tree, dict) and any(isinstance(p, dict) and p.get("type") in KINDS
                                          for p in (tree.get("physics") or {}).values()):
            out[path.relative_to(root).as_posix()] = tree
    for name, tree in examples.EXAMPLES.items():
        if any(isinstance(p, dict) and p.get("type") in KINDS for p in (tree.get("physics") or {}).values()):
            out[f"examples.EXAMPLES[{name}]"] = tree
    zero = pc2.d1_doc()
    zero["materials"]["pcm"]["phase_change"]["volumetric_latent_heat"] = "0 J/m^3"
    out.update({"strip si": pc2.strip(20, 4), "strip mm": pc2.strip(20, 4, unit_set="mm"), "d1": pc2.d1_doc(),
                "d1 mushy": pc2.d1_doc(True), "d8": pc2.d8_doc(4, False)[0], "d8 mushy": pc2.d8_doc(4, True)[0],
                "zero latent heat": zero, "k2 regions": regions.k2_doc(0.05, 0.1, 4),
                "k1": pc3.k1_data(), "k1 consistent": pc3.k1_data(True), "k2": pc3.k2_data(0.01),
                "k3": pc3.k3_data(8), "k10": pc3.k10_data()})
    return out


#: the new warnings R2 found, each a value set on purpose and accepted beside it: the latent heat of 10 J/m^3 of the
#: two nondimensional benchmarks (the Neumann strip, its example and builders; the contact-melting document)
ON_PURPOSE = {f"{AT}.volumetric_latent_heat.value"}


def test_r2_the_repositorys_documents_give_no_open_range_warning():
    seen = {}
    for name, tree in repository_documents().items():
        doc = Document.from_dict(copy.deepcopy(tree))
        doc.validate()
        for d in doc.diagnostics:
            if d.code == "W-CELSIUS-AS-KELVIN" or (d.code == "W-MAGNITUDE" and "phase_change" in d.path
                                                   and "outside the range of" in d.message
                                                   and "usual range" not in d.message):
                seen.setdefault(name, []).append((d.code, d.path, d.acknowledged))
    assert all(a is not None for found_ in seen.values() for _c, _p, a in found_), seen
    assert {p for found_ in seen.values() for _c, p, _a in found_} == ON_PURPOSE
    assert {"examples/simcase/phase_change_neumann_strip.json", "strip si", "strip mm", "k2 regions"} <= set(seen)
    assert "zero latent heat" not in seen
