# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""physmat.units: quantity registry and exact unit converter.

Pre-registered checks R1..R12 (fixed before the implementation; never weakened):

R1  exactness: every menu unit of every quantity converts sample decimals to
    float(Fraction(text) * exact factor) (+ the degC offset) bit for bit; "200 GPa",
    "200000 MPa" and "2e11 Pa" give the same double; "25 degC" == 298.15.
R2  no quantity menu holds two spellings equal under str.casefold().
R3  the frozen spelling table equals the generator output byte for byte; the generator
    is deterministic.
R4  every entry of the character alias map is covered by a table-driven test.
R5  every known-refused entry yields its code and its reading.
R6  degC only as the whole unit of an absolute temperature: in a compound
    E-DEGC-NOT-ABSOLUTE with a meaning-preserving K fix; for a difference quantity a
    suggestion only, never a fix.
R7  thermal_conductivity "58 MS/m" -> E-UNIT-DIMENSION naming electrical_conductivity.
R8  "1e400 Pa" and "1e-330 m" -> E-DOMAIN.
R9  physmat.units imports only the standard library (works with numpy and scipy blocked).
R10 q() returns an SI float and q_array() an SI list; a bare number only for a
    dimensionless quantity.
R11 registry self-checks: each canonical unit is on its menu; every menu unit has the
    quantity's dimension.
R12 the existing tests/physmat tests pass unchanged.

The test_p2_* tests check the registry additions and converter API of the step-2 specification
(R-1..R-32 of its section 6) that belong to physmat; their expected values are written from that
specification and from the refractiveindex.info records, not read from quantities.json.

The exact factors below are an independent table written from the SI definitions
(exact 2019 SI e, international inch and pound-force, 101325 Pa atmosphere, 40-digit pi),
not read from the registry. Float comparisons are exact on purpose: every expected value
is one correctly rounded division of the same rational number.
"""

from __future__ import annotations

import ast
import json
import math
import os
import re
import struct
import subprocess
import sys
import unicodedata
from decimal import ROUND_DOWN, Context, Decimal, localcontext
from fractions import Fraction
from importlib import resources
from pathlib import Path

import pytest

from physmat import units
from physmat.units import UnitError, UnitWarning, convert, length_to_pm, q, q_array

F = Fraction
PI_40 = F("3.141592653589793238462643383279502884197")
INCH = F("0.0254")
LBF = F("4.4482216152605")
PSI = LBF / INCH ** 2
EV = F("1.602176634e-19")

D = {"L": "L", "M": "M", "T": "T", "TH": "Theta", "I": "I", "1": "", "Hz": "T-1", "N": "M L T-2", "Pa": "M L-1 T-2",
     "J": "M L2 T-2", "W": "M L2 T-3", "V": "M L2 T-3 I-1", "Ohm": "M L2 T-3 I-2", "S": "M-1 L-2 T3 I2",
     "F": "M-1 L-2 T4 I2", "H": "M L2 T-2 I-2", "C": "I T", "mol": "N", "Tesla": "M T-2 I-1", "Wb": "M L2 T-2 I-1",
     "dB": "dB"}
# symbol: (exact factor to coherent SI, dimension key, angle exponent)
SYMBOLS = {}
for _prefix, _f in (("p", "1e-12"), ("n", "1e-9"), ("u", "1e-6"), ("m", "1e-3"), ("c", "1e-2"), ("", "1"),
                    ("k", "1e3")):
    SYMBOLS[_prefix + "m"] = (F(_f), "L", 0)
SYMBOLS.update({"Angstrom": (F("1e-10"), "L", 0), "in": (INCH, "L", 0), "mil": (INCH / 1000, "L", 0),
                "mg": (F("1e-6"), "M", 0), "g": (F("1e-3"), "M", 0), "kg": (F(1), "M", 0),
                "fs": (F("1e-15"), "T", 0), "ps": (F("1e-12"), "T", 0), "ns": (F("1e-9"), "T", 0),
                "us": (F("1e-6"), "T", 0), "ms": (F("1e-3"), "T", 0), "s": (F(1), "T", 0), "min": (F(60), "T", 0),
                "h": (F(3600), "T", 0), "day": (F(86400), "T", 0), "mK": (F("1e-3"), "TH", 0), "K": (F(1), "TH", 0), "degC": (F(1), "TH", 0),
                "uA": (F("1e-6"), "I", 0), "mA": (F("1e-3"), "I", 0), "A": (F(1), "I", 0), "kA": (F(1000), "I", 0),
                "urad": (F("1e-6"), "1", 1), "mrad": (F("1e-3"), "1", 1), "rad": (F(1), "1", 1),
                "deg": (PI_40 / 180, "1", 1), "rpm": (PI_40 / 30, "Hz", 1), "Hz": (F(1), "Hz", 0), "kHz": (F(10**3), "Hz", 0),
                "MHz": (F(10**6), "Hz", 0), "GHz": (F(10**9), "Hz", 0), "THz": (F(10**12), "Hz", 0),
                "mN": (F("1e-3"), "N", 0), "N": (F(1), "N", 0), "kN": (F(1000), "N", 0),
                "Pa": (F(1), "Pa", 0), "kPa": (F(10**3), "Pa", 0), "hPa": (F(100), "Pa", 0),
                "MPa": (F(10**6), "Pa", 0), "GPa": (F(10**9), "Pa", 0), "bar": (F(10**5), "Pa", 0),
                "mbar": (F(100), "Pa", 0), "atm": (F(101325), "Pa", 0), "psi": (PSI, "Pa", 0),
                "ksi": (PSI * 1000, "Pa", 0), "barg": (F(10**5), "Pa", 0),
                "psig": (PSI, "Pa", 0), "bara": (F(10**5), "Pa", 0), "psia": (PSI, "Pa", 0),
                "meV": (EV / 1000, "J", 0), "eV": (EV, "J", 0), "mJ": (F("1e-3"), "J", 0), "J": (F(1), "J", 0),
                "kJ": (F(1000), "J", 0), "MJ": (F(10**6), "J", 0), "1": (F(1), "1", 0), "%": (F(1, 100), "1", 0),
                "ppm": (F(1, 10**6), "1", 0), "dB": (F(1), "dB", 0), "mol": (F(1), "mol", 0),
                "mmol": (F(1, 1000), "mol", 0),
                "mT": (F("1e-3"), "Tesla", 0), "T": (F(1), "Tesla", 0), "Wb": (F(1), "Wb", 0)})
for _base, _key, _prefixes in (("W", "W", "p n u m _ k"), ("V", "V", "u m _ k"), ("Ohm", "Ohm", "n u m _ k"),
                               ("S", "S", "u m _ k M"), ("F", "F", "f p n u _"), ("H", "H", "p n u m _"),
                               ("C", "C", "p n u m _")):
    for _p in _prefixes.split():
        _scale = {"f": "1e-15", "p": "1e-12", "n": "1e-9", "u": "1e-6", "m": "1e-3", "_": "1", "k": "1e3",
                  "M": "1e6"}[_p]
        SYMBOLS[("" if _p == "_" else _p) + _base] = (F(_scale), _key, 0)


def dim_of(key: str) -> dict:
    out = {}
    for item in D[key].split():
        name = item.rstrip("-0123456789")
        out[name] = int(item[len(name):] or 1)
    return out


def parse_unit(text: str) -> list[tuple[str, int | Fraction]]:
    """Independent reading of a canonical unit: [(symbol or integer, signed exponent)]; a
    half-integer exponent is written in parentheses (``1/m^(3/2)``)."""
    bar = re.search(r"/(?![0-9]+\))", text)                 # not the fraction of an exponent, kg^(1/2)
    num, den = (text, "") if bar is None else (text[:bar.start()], text[bar.end():])
    if den.startswith("("):
        den = den[1:-1]
    factors = []
    for sign, part in ((1, num), (-1, den)):
        if sign == 1 and part == "1":
            continue
        for item in part.split():
            sym, _, exp = item.partition("^")
            power = F(exp[1:-1]) if exp.startswith("(") else int(exp or 1)
            factors.append((sym, sign * power))
    return factors


def exact_power(f: Fraction, exp: int | Fraction) -> Fraction:
    """f**exp exactly; a half-integer power occurs on a factor of 1 (m^(1/2)) and on the two of the stress intensity
    units, whose roots are the first 40 digits (``decimal`` here, an integer square root in the generator)."""
    if F(exp).denominator == 1:
        return f ** int(exp)
    if f == 1:
        return F(1)
    assert (f, exp) in {(F(1, 1000), F(-3, 2)), (F(127, 5000), F(1, 2))}, (f, exp)      # N/mm^(3/2), psi in^(1/2)
    square = f ** int(2 * exp)
    with localcontext(prec=90):
        root = (Decimal(square.numerator) / square.denominator).sqrt()
    return F(Context(prec=40, rounding=ROUND_DOWN).plus(root))


def expected_unit(text: str) -> tuple[Fraction, dict, int]:
    """Exact factor, dimension and angle exponent of a canonical unit from the independent table."""
    factor, dim, angle = F(1), {}, 0
    for sym, exp in parse_unit(text):
        if sym.isdigit():
            factor *= exact_power(F(int(sym)), exp)
            continue
        f, key, a = SYMBOLS[sym]
        factor *= exact_power(f, exp)
        angle += a * exp
        for k, v in dim_of(key).items():
            dim[k] = dim.get(k, 0) + v * exp
    return factor, {k: v for k, v in dim.items() if v}, angle


def bits(x: float) -> bytes:
    return struct.pack("<d", x)


def registry() -> dict:
    return json.loads(resources.files("physmat").joinpath("quantities.json").read_text(encoding="utf-8"))


def tables() -> dict:
    return json.loads(resources.files("physmat").joinpath("unit_tables.json").read_text(encoding="utf-8"))


BASES = sorted(registry()["quantities"])
# Menu units whose factor equals the canonical one: degC differs by its offset, the rest are
# other spellings of factor 1 (mA/mm = A/m).
SAME_FACTOR = {"degC", "mA/mm", "mJ/mm", "mOhm/mm", "mW/mm"}
SAMPLES = ["0", "1", "0.1", "0.3", "2.5", "-2.5", "12.75", "1e-3", "7e-7", "-3.75e-4", "123456.789", "6.02e23"]


def exact_bound(text: str, canonical: str) -> Fraction:
    number, _, unit = text.partition(" ")
    if not unit:
        return F(number)
    return F(number) * expected_unit(unit)[0] / expected_unit(canonical)[0]


def in_domain(v: Fraction, domain: dict | None, canonical: str) -> bool:
    for key, text in (domain or {}).items():
        b = exact_bound(text, canonical)
        if not {"min": v >= b, "min_exclusive": v > b, "max": v <= b, "max_exclusive": v < b}[key]:
            return False
    return True


# ---- R1 exactness ---------------------------------------------------------------------------------

@pytest.mark.parametrize("base", BASES)
def test_r1_every_menu_unit_converts_exactly(base):
    entry = registry()["quantities"][base]
    canonical = entry["unit"]
    c_factor = expected_unit(canonical)[0]
    for unit in entry["menu"]:
        factor = expected_unit(unit)[0]
        offset = F(27315, 100) if unit == "degC" else F(0)
        if unit not in ("1", canonical):
            # Not vacuous: a unit with the canonical factor is one of these reviewed identities.
            assert factor != c_factor or unit in SAME_FACTOR, unit
        for text in SAMPLES:
            value = Decimal(text) if unit == "1" else f"{text} {unit}"
            got = convert(value, base)
            exact = (F(text) * factor + offset) / c_factor
            integer = "." not in text and "e" not in text
            if entry["kind"] == "count" and not integer or not in_domain(exact, entry["domain"], canonical):
                assert got.error is not None and got.error.code == "E-DOMAIN", (base, value, got)
                continue
            assert got.ok, (base, value, got.error)
            assert bits(got.value) == bits(float(exact)), (base, value, got.value, float(exact))
            assert got.exact == exact


def test_r1_same_value_from_different_units_is_bit_identical():
    a, b, c = q("200 GPa", "youngs_modulus"), q("200000 MPa", "youngs_modulus"), q("2e11 Pa", "youngs_modulus")
    assert bits(a) == bits(b) == bits(c) == bits(2e11)
    assert q("25 degC", "temperature") == 298.15 == float(F(29815, 100))
    assert q("25 degC", "ambient_temperature") == q("298.15 K", "ambient_temperature")
    assert q("12 ppm/K", "linear_expansion_coefficient") == q("1.2e-5 1/K", "linear_expansion_coefficient") \
        == q("12 um/(m K)", "linear_expansion_coefficient")
    assert q("1550 nm", "vacuum_wavelength") == 1.55e-06 == q("1.55 um", "vacuum_wavelength")
    assert q("10 MPa", "gauge_pressure") == 1e7
    assert q("180 deg", "rotation") == math.pi
    assert q("2 dB/(180 deg)", "bend_loss") == 1.0       # rational, never through pi


def test_r1_registry_factors_match_the_independent_table():
    t = tables()
    for unit, rec in t["units"].items():
        factor, dim, angle = expected_unit(unit)
        assert F(rec["factor"]) == factor, unit
        assert rec["dimension"] == dim, unit
        assert rec["angle"] == angle, unit
        assert ("offset" in rec) == (unit == "degC")
    assert F(t["units"]["degC"]["offset"]) == F("273.15")
    assert F(t["units"]["psi"]["factor"]) == F(44482216152605, 6451600000)
    assert set(SYMBOLS) == set(registry()["symbols"])          # the closed symbol list, entry by entry


def test_r1_float_inputs_are_read_as_their_decimal_text():
    # A Python float in a tagged array means its shortest repr, as the JSON text does.
    assert q_array({"unit": "nm", "values": [0.1]}, "length") == [float(F("0.1") * F("1e-9"))]
    assert q_array({"unit": "nm", "values": [Decimal("0.1")]}, "length") == q_array({"unit": "nm", "values": [0.1]},
                                                                                        "length")


# ---- R2 case collisions --------------------------------------------------------------------------

def test_r2_no_menu_holds_two_spellings_equal_under_casefold():
    t = tables()
    by_unit = {}
    for s, u in t["spellings"].items():
        by_unit.setdefault(u, []).append(s)
    for base, entry in registry()["quantities"].items():
        seen = {}
        for unit in entry["menu"]:
            for s in by_unit.get(unit, []):
                assert seen.setdefault(s.casefold(), s) == s, (base, seen[s.casefold()], s)


def test_r2_case_slips_are_named_not_converted():
    err = convert("10 mPa", "youngs_modulus").error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and "millipascal" in err.message
    assert [s.value for s in err.suggestions][0] == "10 MPa"
    err = convert("10 mS/m", "electrical_conductivity").error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and "S/m kS/m MS/m S/cm" in err.message
    assert err.suggestions[0].value == "10 MS/m" and err.suggestions[0].si_after == 1e7
    err = convert("2 MW", "heat_rate").error
    assert "megawatt" in err.message and {s.value for s in err.suggestions} == {"2 mW", "2000 kW"}
    assert "MS/m" in units.menu("electrical_conductivity") and "mS/m" not in units.menu("electrical_conductivity")


# ---- R3 frozen tables ----------------------------------------------------------------------------

def test_r3_frozen_tables_equal_the_generator_output_byte_for_byte():
    frozen = resources.files("physmat").joinpath("unit_tables.json").read_bytes()
    assert units.generate_tables().encode("utf-8") == frozen
    assert units.generate_tables() == units.generate_tables()


def test_r3_generator_is_deterministic_across_hash_seeds(tmp_path):
    src = str(Path(units.__file__).resolve().parents[1])
    code = ("import sys; sys.path.insert(0, sys.argv[1]); import physmat.units as u; "
            "sys.stdout.buffer.write(u.generate_tables().encode('utf-8'))")
    outputs = []
    for seed in ("0", "1", "4242"):
        env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "PYTHONHASHSEED", "PYTHONSTARTUP")}
        env["PYTHONHASHSEED"] = seed
        run = subprocess.run([sys.executable, "-B", "-c", code, src], cwd=tmp_path, env=env, capture_output=True,
                             timeout=300, check=True)
        outputs.append(run.stdout)
    frozen = resources.files("physmat").joinpath("unit_tables.json").read_bytes()
    assert outputs[0] == outputs[1] == outputs[2] == frozen


def test_r3_spelling_grammar():
    s = tables()["spellings"]
    for text in ("W/(m K)", "W/(m*K)", "W/m/K", "W m^-1 K^-1", "W/(K m)", "W*m^-1*K^-1"):
        assert s[text] == "W/(m K)", text
    for text in ("W/mK", "W/m K", "W/m^2 K", "Nm", "Ohmm", "J/kgK", "kWh"):
        assert text not in s and tables()["refused"][text]["code"] == "E-UNIT-AMBIGUOUS", text
    assert "1" not in s                                      # dimensionless values are bare numbers
    readings = {r["unit"] for r in tables()["refused"]["W/mK"]["readings"]}
    assert readings == {"W/(m K)", "W/mK"}                   # metre kelvin, or per millikelvin


# ---- R4 character aliases -------------------------------------------------------------------------

ALIASES = [  # (characters, replacement, sample, quantity, ASCII equivalent)
    ("\u00b5", "u", "3 \u00b5m", "length", "3 um"),
    ("\u03bc", "u", "3 \u03bcm", "length", "3 um"),
    ("\u03a9", "Ohm", "5 k\u03a9", "resistance", "5 kOhm"),
    ("\u2126", "Ohm", "5 k\u2126", "resistance", "5 kOhm"),
    ("\u00c5", "Angstrom", "5 \u00c5", "length", "5 Angstrom"),
    ("\u212b", "Angstrom", "5 \u212b", "length", "5 Angstrom"),
    ("\u212a", "K", "300 \u212a", "temperature", "300 K"),
    ("\u00b0C", "degC", "25 \u00b0C", "temperature", "25 degC"),
    ("\u2103", "degC", "25 \u2103", "temperature", "25 degC"),
    ("\u00b0", "deg", "8 \u00b0", "incidence_angle", "8 deg"),
    ("\u339a", "nm", "220 \u339a", "length", "220 nm"),
    ("\u339b", "um", "3 \u339b", "length", "3 um"),
    ("\u339c", "mm", "3 \u339c", "length", "3 mm"),
    ("\u339d", "cm", "3 \u339d", "length", "3 cm"),
    ("\u339e", "km", "3 \u339e", "length", "3 km"),
    ("\u339f", "mm^2", "4 \u339f", "area", "4 mm^2"),
    ("\u33a0", "cm^2", "4 \u33a0", "area", "4 cm^2"),
    ("\u33a1", "m^2", "4 \u33a1", "area", "4 m^2"),
    ("\u2212", "-", "\u22125 MPa", "traction", "-5 MPa"),
    ("\u00b7", " ", "148 W/(m\u00b7K)", "thermal_conductivity", "148 W/(m K)"),
    ("\u22c5", " ", "148 W/(m\u22c5K)", "thermal_conductivity", "148 W/(m K)"),
]
SUPERSCRIPTS = {"\u2070": "0", "\u00b9": "1", "\u00b2": "2", "\u00b3": "3", "\u2074": "4", "\u2075": "5",
                "\u2076": "6", "\u2077": "7", "\u2078": "8", "\u2079": "9", "\u207b": "-"}
SPACES = ["\u00a0", "\u2007", "\u2009", "\u200a", "\u202f"]


def test_r4_the_alias_map_is_exactly_the_tested_table():
    reg = registry()
    assert [tuple(p) for p in reg["character_aliases"]] == [(a, b) for a, b, *_ in ALIASES]
    assert reg["superscripts"] == SUPERSCRIPTS
    assert reg["spaces"] == SPACES
    assert [unicodedata.name(c) for c in "\u339a\u33a1"] == ["SQUARE NM", "SQUARE M SQUARED"]


@pytest.mark.parametrize("chars, replacement, sample, name, ascii_text", ALIASES)
def test_r4_each_character_alias(chars, replacement, sample, name, ascii_text):
    assert units.normalize(sample) == ascii_text
    assert bits(q(sample, name)) == bits(q(ascii_text, name))


@pytest.mark.parametrize("char", sorted(SUPERSCRIPTS))
def test_r4_each_superscript(char):
    assert units.normalize(f"1 m{char}") == f"1 m^{SUPERSCRIPTS[char]}"


def test_r4_superscript_units_convert():
    assert q("2 m\u00b2", "area") == 2.0 and q("1 mm\u00b3", "volume") == 1e-9
    assert q("10 W m\u207b\u00b2 K\u207b\u00b9", "heat_transfer_coefficient") == 10.0
    assert units.normalize("1 m\u00b9\u2070") == "1 m^10"
    assert q("1e\u22123 m", "length") == 1e-3                    # U+2212 in an exponent


@pytest.mark.parametrize("space", SPACES)
def test_r4_each_space(space):
    assert units.normalize(f"5{space}mm") == "5 mm"
    assert q(f"148{space}W/(m{space}K)", "thermal_conductivity") == 148.0


def test_r4_no_unicode_normalisation_and_attached_forms():
    assert units.normalize("4 m\u00b2") == "4 m^2"              # NFKC would give "m2", which is refused
    assert convert("4 m2", "area").error.code == "E-UNIT-NOT-ACCEPTED"
    assert convert("\uff15 mm", "length").error.code == "E-UNIT-UNKNOWN"   # fullwidth digit is not mapped
    assert units.normalize("5   mm") == "5 mm" and units.normalize(" 5 mm ") == "5 mm"
    for attached, spaced in (("40%", "40 %"), ("25\u00b0C", "25 degC"), ("8\u00b0", "8 deg"), ("\u22125\u00b0C", "-5 degC")):
        assert units.normalize(attached) == spaced
    assert q("40%", "relative_humidity") == 0.4 and q("25\u00b0C", "temperature") == 298.15
    assert q("25 \u2103", "temperature") == 298.15 and q("220 \u339a", "length") == 2.2e-07
    # Only the three attached forms of 3.1: "25\u2103" is a glued unit, refused with a fix that keeps the value.
    assert units.normalize("25\u2103") == "25degC"
    err = convert("25\u2103", "temperature").error
    assert err.code == "E-UNIT-UNKNOWN" and err.fix.value == "25 degC" and q(err.fix.value, "temperature") == 298.15


# ---- R5 known-refused list -------------------------------------------------------------------------

def test_r5_every_known_refused_entry_yields_its_code_and_reading():
    t, reg = tables(), registry()
    dims = {base: {k: v for k, v in e["dimension"].items() if v} for base, e in reg["quantities"].items()}
    orphans = []
    for spelling, entry in sorted(t["refused"].items()):
        text = f"1 {spelling}"
        if entry["code"] == "E-UNIT-AMBIGUOUS":
            err = convert(text, "length").error
            assert err.code == "E-UNIT-AMBIGUOUS", spelling
            assert entry["readings"] and all(r["unit"] in err.message for r in entry["readings"]), spelling
            assert err.fix is None
            continue
        dim = t["units"][entry["fix"]]["dimension"] if "fix" in entry else entry["dimension"]
        taker = next((b for b in sorted(dims) if dims[b] == dim), None)
        if taker is None:                                       # no quantity of this dimension: rule 6 first
            err = convert(text, "temperature" if dim != {"Theta": 1} else "length").error
            assert err.code == "E-UNIT-DIMENSION", spelling
            orphans.append(spelling)
        else:
            err = convert(text, taker).error
            assert err.code == entry["code"], (spelling, taker, err)
        assert entry["reading"] in err.message, (spelling, err.message)
    # Only symbols of dimensions no registry quantity has yet are orphans: mass, amount, tesla, weber,
    # henry and siemens (whole dimension vectors, exponents included).
    allowed = [{"M": 1}, {"N": 1}, {"M": 1, "T": -2, "I": -1}, {"M": 1, "L": 2, "T": -2, "I": -1},
               {"M": 1, "L": 2, "T": -2, "I": -2}, {"M": -1, "L": -2, "T": 3, "I": 2}]
    assert orphans and all(t["refused"][s]["dimension"] in allowed for s in orphans), orphans


# Every spelling 3.2 names in the known-refused list, pinned to the design (not read from the tables):
# (text, quantity, code, words of the reading, fix or None).
DESIGN_REFUSED = [
    ("10 mPa", "youngs_modulus", "E-UNIT-NOT-ACCEPTED", "millipascal", None),
    ("1 Mm", "length", "E-UNIT-NOT-ACCEPTED", "megametre", None),
    ("1 MW", "heat_rate", "E-UNIT-NOT-ACCEPTED", "megawatt", None),
    ("1 MV", "electric_potential", "E-UNIT-NOT-ACCEPTED", "megavolt", None),
    ("1 MA", "current", "E-UNIT-NOT-ACCEPTED", "megaampere", None),
    ("1 MOhm", "resistance", "E-UNIT-NOT-ACCEPTED", "megaohm", None),
    ("1 dam", "length", "E-UNIT-NOT-ACCEPTED", "decametre", None),
    ("1 Tm", "length", "E-UNIT-NOT-ACCEPTED", "terametre", None),
    ("1 W/(m degC)", "thermal_conductivity", "E-DEGC-NOT-ABSOLUTE", "W/(m K) written with degC", "1 W/(m K)"),
    ("1 ppm/degC", "linear_expansion_coefficient", "E-DEGC-NOT-ABSOLUTE", "ppm/K written with degC", "1 ppm/K"),
    ("1 1/degC", "thermo_optic_coefficient", "E-DEGC-NOT-ABSOLUTE", "1/K written with degC", "1 1/K"),
    ("1 J/(kg degC)", "specific_heat_capacity", "E-DEGC-NOT-ABSOLUTE", "J/(kg K) written with degC", "1 J/(kg K)"),
    ("1 W/(m^2 degC)", "heat_transfer_coefficient", "E-DEGC-NOT-ABSOLUTE", "W/(m^2 K) written with degC",
     "1 W/(m^2 K)"),
    ("77 degF", "temperature", "E-UNIT-NOT-ACCEPTED", "Fahrenheit", None),
    ("30 Mpsi", "youngs_modulus", "E-UNIT-NOT-ACCEPTED", "megapound-force", None),
    ("1 R", "temperature", "E-UNIT-NOT-ACCEPTED", "Rankine", None),
    ("1 Np", "bend_loss", "E-UNIT-NOT-ACCEPTED", "neper", None),
    ("1 Np/m", "propagation_loss", "E-UNIT-NOT-ACCEPTED", "8.686 dB/m", None),
    ("1 Btu", "photon_energy", "E-UNIT-NOT-ACCEPTED", "British thermal unit", None),
    ("1 kgf/mm^2", "youngs_modulus", "E-UNIT-NOT-ACCEPTED", "kilogram-force per square millimetre", None),
    ("1 oz", "length", "E-UNIT-DIMENSION", "ounce", None),                 # no mass quantity yet: rule 6
    ("4 m2", "area", "E-UNIT-NOT-ACCEPTED", "m^2 written without ^", "4 m^2"),
    ("4 m3", "volume", "E-UNIT-NOT-ACCEPTED", "m^3 written without ^", "4 m^3"),
    ("4 um2", "area", "E-UNIT-NOT-ACCEPTED", "um^2 written without ^", "4 um^2"),
    ("5 W/m K", "thermal_conductivity", "E-UNIT-AMBIGUOUS", "W/(m K)", None),
    ("5 W/m^2 K", "heat_transfer_coefficient", "E-UNIT-AMBIGUOUS", "W/(m^2 K)", None),
    ("5 W/mK", "thermal_conductivity", "E-UNIT-AMBIGUOUS", "per millikelvin", None),
    ("5 J/kgK", "specific_heat_capacity", "E-UNIT-AMBIGUOUS", "J/(kg K)", None),
    ("5 Nm", "length", "E-UNIT-AMBIGUOUS", "newton metre", None),
    ("5 Ohmm", "electrical_resistivity", "E-UNIT-AMBIGUOUS", "ohm metre", None),
    ("5 kWh", "stored_energy", "E-UNIT-AMBIGUOUS", "kilowatt hour", None),
    # degC inside an a/b c or run-together form: ambiguous first (rule 5), with the K readings and a degC note
    ("4186 J/kg degC", "specific_heat_capacity", "E-UNIT-AMBIGUOUS", "J/(kg K)", None),
    ("4186 J/kg\u00b0C", "specific_heat_capacity", "E-UNIT-AMBIGUOUS", "J/(kg K)", None),
    ("4186 J/kg\u00b7\u00b0C", "specific_heat_capacity", "E-UNIT-AMBIGUOUS", "J/(kg K)", None),
    ("398 W/m\u00b0C", "thermal_conductivity", "E-UNIT-AMBIGUOUS", "W/(m K)", None),
    ("398 W/mdegC", "thermal_conductivity", "E-UNIT-AMBIGUOUS", "W/(m K)", None),
    ("10 W/m^2\u00b0C", "heat_transfer_coefficient", "E-UNIT-AMBIGUOUS", "W/(m^2 K)", None),
    ("2 bara", "gauge_pressure", "E-ABSOLUTE-AS-LOAD", "bar absolute", None),
    ("2 psia", "gauge_pressure", "E-ABSOLUTE-AS-LOAD", "pound-force per square inch absolute", None),
    # case look-alikes of menu compounds are refused by name too
    ("1 MW/(m K)", "thermal_conductivity", "E-UNIT-NOT-ACCEPTED", "megawatt per metre kelvin", None),
    ("1 MOhm/mm", "resistance_per_length", "E-UNIT-NOT-ACCEPTED", "megaohm per millimetre", None),
]


@pytest.mark.parametrize("text, name, code, reading, fixed", DESIGN_REFUSED)
def test_r5_spellings_named_by_the_design(text, name, code, reading, fixed):
    err = convert(text, name).error
    assert err is not None and err.code == code, (text, err)
    assert reading in err.message, (text, err.message)
    assert (err.fix and err.fix.value) == fixed, (text, err.fix)
    if code == "E-UNIT-AMBIGUOUS" and ("degC" in text or "\u00b0" in text):
        assert "degC is not used inside a compound unit; write K" in err.message


def test_r5_unknown_spellings_with_degc_say_so():
    err = convert("5 kW/(m degC)", "thermal_conductivity").error             # in neither list: rule 4
    assert err.code == "E-UNIT-UNKNOWN" and "degC is never used inside a compound unit" in err.message


def test_r5_examples():
    err = convert("10 mPa", "youngs_modulus").error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and "millipascal" in err.message
    err = convert("3 MOhm", "resistance").error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and "megaohm" in err.message
    assert "megametre" in convert("1 Mm", "length").error.message
    err = convert("77 degF", "temperature").error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and "Fahrenheit" in err.message
    assert err.suggestions[0].value == "298.15 K" and err.suggestions[0].si_after == 298.15
    err = convert("1 Np/m", "propagation_loss").error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and "8.686 dB" in err.message
    err = convert("4 m2", "area").error
    assert err.fix.value == "4 m^2"
    err = convert("5 W/m K", "heat_transfer_coefficient").error
    assert err.code == "E-UNIT-AMBIGUOUS" and "W K/m" in err.message and err.fix is None
    assert "nanometre" in convert("5 Nm", "length").error.message


# ---- R6 degC kind -----------------------------------------------------------------------------------

def _k_compounds():
    reg = registry()
    for base, e in reg["quantities"].items():
        for unit in e["menu"]:
            if unit != "K" and "K" in [s for s, _ in parse_unit(unit)]:
                yield base, unit


def test_r6_degc_inside_any_compound_is_refused_with_a_meaning_preserving_fix():
    seen = 0
    for base, unit in _k_compounds():
        written = re.sub(r"(?<![A-Za-z])K(?![A-Za-z])", "degC", unit)
        assert "degC" in written and written != unit
        err = convert(f"12 {written}", base).error
        assert err.code == "E-DEGC-NOT-ABSOLUTE", (base, written)
        assert err.fix is not None and err.fix.value == f"12 {unit}", (base, written)
        assert err.suggestions == ()
        fixed = convert(err.fix.value, base)                    # the fix keeps the number and the meaning
        assert fixed.ok and fixed.exact == 12 * expected_unit(unit)[0] / expected_unit(e_unit(base))[0]
        seen += 1
    assert seen >= 15
    assert convert("12 ppm/\u00b0C", "linear_expansion_coefficient").error.fix.value == "12 ppm/K"
    assert convert("148 W/(m\u00b7\u00b0C)", "thermal_conductivity").error.fix.value == "148 W/(m K)"
    assert convert("5 degC/m", "temperature_gradient").error.fix.value == "5 K/m"


def e_unit(base: str) -> str:
    return registry()["quantities"][base]["unit"]


def test_r6_degc_for_a_difference_is_a_suggestion_never_a_fix():
    reg = registry()
    differences = [b for b, e in reg["quantities"].items()
                   if e["kind"] == "difference" and e["dimension"] == {"Theta": 1}]
    assert set(differences) >= {"temperature_difference", "temperature_rise", "temperature_change",
                                "temperature_tolerance"}
    for base in differences:
        err = convert("0.001 degC", base).error
        assert err.code == "E-DEGC-NOT-ABSOLUTE" and err.fix is None, base
        (s,) = err.suggestions
        assert s.value == "0.001 K" and s.si_after == 0.001 and s.si_before == float(F("0.001") + F("273.15"))
    with pytest.raises(UnitError) as info:
        q_array({"unit": "degC", "values": [1, 2]}, "temperature_rise")
    assert info.value.code == "E-DEGC-NOT-ABSOLUTE" and info.value.diagnostic.fix is None
    assert info.value.diagnostic.suggestions[0].value == "K"


def test_r6_degc_is_the_whole_unit_of_every_absolute_temperature():
    absolute = [n for n in units.names() if units.quantity(n).kind == "absolute"]
    assert {"temperature", "ambient_temperature", "reference_temperature", "initial_temperature",
            "stress_free_temperature"} <= set(absolute)
    for name in absolute:
        assert q("25 degC", name) == 298.15
    assert q_array({"unit": "degC", "values": [0, 25]}, "temperature") == [273.15, 298.15]


# ---- R7 dimension ------------------------------------------------------------------------------------

def test_r7_dimension_mismatch_names_the_quantity_that_takes_the_unit():
    err = convert("58 MS/m", "thermal_conductivity").error
    assert err.code == "E-UNIT-DIMENSION" and "electrical_conductivity" in err.message
    assert "Did you mean electrical_conductivity?" in err.message
    err = convert("398 W/(m K)", "electrical_conductivity").error
    assert err.code == "E-UNIT-DIMENSION" and "Did you mean thermal_conductivity?" in err.message
    # 3.8: a frequency in vacuum_wavelength hints frequency; the spectral keys hint each other.
    for text, name, hint in (("1550 THz", "vacuum_wavelength", "frequency"), ("1550 nm", "frequency", "vacuum_wavelength"),
                             ("2 eV", "vacuum_wavelength", "photon_energy"), ("5 mm", "temperature", "length"),
                             ("193 THz", "photon_energy", "frequency"), ("6451.6 1/cm", "frequency", "vacuum_wavenumber"),
                             ("25 degC", "length", "temperature"), ("10 mV", "current", "electric_potential")):
        err = convert(text, name).error
        assert err.code == "E-UNIT-DIMENSION" and err.message.endswith(f"Did you mean {hint}?"), (text, err.message)


def test_r7_hints_never_name_model_parameters_or_quantities_that_refuse_the_unit():
    never = ("lower_corner_frequency", "upper_corner_frequency", "reference_frequency", "plasma_energy",
             "damping_energy", "resonance_energy", "air_wavelength", "reference_conductivity", "reference_resistivity")
    for text, name in (("1550 THz", "vacuum_wavelength"), ("2 eV", "length"), ("1550 nm", "frequency"),
                       ("58 MS/m", "length"), ("1 Ohm m", "length")):
        msg = convert(text, name).error.message
        assert not any(n in msg for n in never), (text, msg)
    # A refused spelling is never "a unit of" anything, and no hint is offered for it.
    for text, name, dimension_of in (("5 MW", "thermal_conductivity", "heat_rate"), ("1 Np/m", "length",
                                                                                   "propagation_loss")):
        msg = convert(text, name).error.message
        assert f"which has the dimension of {dimension_of}" in msg and "a unit of" not in msg and "Did you mean" \
            not in msg, msg
    # Angles count: dB and Np are not bend_loss units (bend_loss is a loss per angle). dB is a unit of transmission_loss
    # (a result of acoustics.thermoviscous2d; no quantity took it until then), which is named and never suggested.
    for text, name, takers in (("3 dB", "propagation_loss", "a unit of sound_power_level or transmission_loss;"),
                               ("3 Np", "propagation_loss", "which has the dimension of sound_power_level or transmission_loss;"),
                               ("3 dB", "poisson_ratio", "a unit of sound_power_level or transmission_loss;")):
        msg = convert(text, name).error.message
        assert "bend_loss" not in msg and "Did you mean" not in msg and takers in msg, msg


# ---- R8 range ------------------------------------------------------------------------------------------

def test_r8_out_of_range_values_are_refused():
    for text, name in (("1e400 Pa", "youngs_modulus"), ("-1e400 Pa", "traction"), ("1e-330 m", "length"),
                       ("1e-330 m", "depth"), ("1e999999999 Pa", "traction"), ("1e-999999999 m", "length"),
                       ("1e999999999999999999999 Pa", "gauge_pressure"), ("-1e-999999999999999999999 Pa", "traction")):
        err = convert(text, name).error
        assert err is not None and err.code == "E-DOMAIN", (text, name)
    assert q("0e999999999999999999999 Pa", "traction") == 0.0          # zero is zero, whatever its exponent
    for value in (Decimal("1e999999999999999999"), Decimal("1e-999999999999999999"), 10 ** 5000, F(10 ** 5000),
                  F(1, 10 ** 5000)):
        assert convert(value, "poisson_ratio").error.code == "E-DOMAIN"
    assert length_to_pm("1e999999999999999999999", "mm").error.code == "E-DOMAIN"
    assert length_to_pm(10 ** 5000, "mm").error.code == "E-DOMAIN"
    with pytest.raises(UnitError) as info:
        q_array({"unit": "nm", "values": [10 ** 5000]}, "length")
    assert info.value.code == "E-DOMAIN"
    for value in (Decimal("1e400"), Decimal("1e-320"), float("inf"), float("nan"), Decimal("NaN"), 10 ** 400):
        assert convert(value, "relative_permittivity").error.code == "E-DOMAIN", value
    assert q("1.7e308 Pa", "traction") == 1.7e308 and q("1e-300 m", "length") == 1e-300
    assert q("0 m", "length") == 0.0
    assert length_to_pm("1e7 m").error.code == "E-DOMAIN" and length_to_pm("9e6 m").picometres == 9 * 10 ** 18
    # The int64 grid holds -2^63 .. 2^63 - 1 pm.
    assert length_to_pm(-(2 ** 63), "pm").picometres == -(2 ** 63)
    assert length_to_pm("-9223372.036854775808 m").picometres == -(2 ** 63)
    assert length_to_pm(2 ** 63 - 1, "pm").picometres == 2 ** 63 - 1
    assert length_to_pm(2 ** 63, "pm").error.code == "E-DOMAIN" and length_to_pm(-(2 ** 63) - 1, "pm").error


# ---- R9 standard library only --------------------------------------------------------------------------

def test_r9_imports_only_the_standard_library():
    for module in ("units.py", "_unit_tables.py"):
        tree = ast.parse(Path(units.__file__).with_name(module).read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                roots = [a.name.split(".")[0] for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                roots = [] if node.level else [node.module.split(".")[0]]
            else:
                continue
            assert all(r in sys.stdlib_module_names or r == "__future__" for r in roots), (module, roots)


def test_r9_units_work_with_numpy_and_scipy_blocked(tmp_path):
    src = str(Path(units.__file__).resolve().parents[1])
    code = r"""
import sys
sys.path.insert(0, sys.argv[1])
class Block:
    def find_spec(self, name, path=None, target=None):
        if name.split(".")[0] in ("numpy", "scipy"):
            raise ImportError("blocked: " + name)
sys.meta_path.insert(0, Block())
import physmat.units as u
assert u.q("200 GPa", "youngs_modulus") == 2e11
assert u.q_array({"unit": "nm", "values": [1550]}, "vacuum_wavelength") == [1.55e-06]
assert u.generate_tables() == u._read(u.TABLES_FILE)
loaded = sorted(m for m in sys.modules if m.split(".")[0] in ("numpy", "scipy"))
first_party = sorted(m for m in sys.modules if m.split(".")[0] == "physmat")
assert not loaded, loaded
assert first_party == ["physmat", "physmat._unit_tables", "physmat.units"], first_party
print("ok")
"""
    run = subprocess.run([sys.executable, "-I", "-B", "-c", code, src], cwd=tmp_path, capture_output=True, text=True,
                         timeout=300)
    assert run.returncode == 0 and run.stdout.strip() == "ok", run.stderr


# ---- R10 q and q_array -----------------------------------------------------------------------------------

def test_r10_q_returns_an_si_float_and_q_array_an_si_list():
    value = q("200 GPa", "youngs_modulus")
    assert type(value) is float and value == 2e11
    out = q_array({"unit": "nm", "values": [1500, 1525, 1550]}, "vacuum_wavelength")
    assert type(out) is list and all(type(x) is float for x in out) and out == [1.5e-06, 1.525e-06, 1.55e-06]
    assert q_array({"values": [3.48, 3.47]}, "refractive_index") == [3.48, 3.47]
    assert q_array(["0 MPa", "-5 MPa"], "traction") == [0.0, -5e6]
    assert q_array({"unit": "GPa", "values": [[200, 80], [80, 200]]}, "elasticity_tensor") == [[2e11, 8e10],
                                                                                                [8e10, 2e11]]
    assert q_array({"unit": "%", "values": [40, 50]}, "relative_humidity") == [0.4, 0.5]
    assert type(q(3, "mode_count")) is float and q(3, "mode_count") == 3.0


def test_r10_bare_numbers_only_for_dimensionless_quantities():
    for name in units.names():
        qo = units.quantity(name)
        got = convert(1, name)
        if "1" in qo.menu:                                      # accepted as a value; its domain may still refuse 1
            assert dict(qo.dimension) == {}, name
            assert got.value == 1.0 if got.ok else got.error.code == "E-DOMAIN", name
        else:
            assert got.error.code == "E-UNIT-MISSING", name
    assert q(0.3, "poisson_ratio") == 0.3
    # A bare number is a JSON number: a string holding only a number is refused, with the number as the fix.
    for text, name, fixed in (("0.3", "poisson_ratio", 0.3), ("40", "relative_humidity", 40), ("2", "mode_count", 2),
                              ("2e1", "mode_count", 20), (" 5 ", "pml_order", 5)):
        err = convert(text, name).error
        assert err.code == "E-UNIT-UNKNOWN" and err.fix.value == fixed and type(err.fix.value) is type(fixed), text
        assert convert(err.fix.value, name).exact == convert(Decimal(text.strip()), name).exact or name == "mode_count"
    for text, name in (("2.5", "mode_count"), ("1e400", "poisson_ratio"), ("1e-330", "poisson_ratio")):
        err = convert(text, name).error
        assert err.code == "E-UNIT-UNKNOWN" and err.fix is None, text
    for value, name in ((200000, "youngs_modulus"), ("200000", "youngs_modulus"), (0, "electric_potential"),
                        (5, "rotation"), (Decimal("1.5"), "vacuum_wavelength")):
        with pytest.raises(UnitError) as info:
            q(value, name)
        assert info.value.code == "E-UNIT-MISSING"
    with pytest.raises(UnitError) as info:
        q_array({"values": [1, 2]}, "length")
    assert info.value.code == "E-UNIT-MISSING" and info.value.diagnostic.path == "values[0]"
    with pytest.raises(TypeError):
        q(True, "poisson_ratio")
    with pytest.raises(TypeError):
        q_array({"unit": "nm", "values": ["1500"]}, "length")


def test_r10_counts_are_integers():
    assert q(2, "mode_count") == 2.0 and q(Decimal("2"), "mode_count") == 2.0
    for value in (2.5, Decimal("2.5"), -1):
        err = convert(value, "mode_count").error
        assert err.code == "E-DOMAIN" and err.fix is None, value
    # The right whole number written as something other than an integer literal: E-DOMAIN with the integer as fix.
    for value, fixed in ((2.0, 2), (Decimal("2.0"), 2), (Decimal("5E+1"), 50), (F(5), 5)):
        err = convert(value, "mode_count").error
        assert err.code == "E-DOMAIN" and err.fix.value == fixed and type(err.fix.value) is int, value
        assert "not written as an integer literal" in err.message and "not a whole number" not in err.message
        assert q(err.fix.value, "mode_count") == float(fixed)
    assert convert("2", "mode_count").error.fix.value == 2
    assert convert(0, "pml_order").error.code == "E-DOMAIN"


# ---- R11 registry self-checks ------------------------------------------------------------------------------

def test_r11_canonical_unit_on_menu_and_menu_units_have_the_quantity_dimension():
    for base, e in registry()["quantities"].items():
        assert e["unit"] in e["menu"], base
        want = {k: v for k, v in e["dimension"].items() if v}
        for unit in e["menu"]:
            assert expected_unit(unit)[1] == want, (base, unit)
        assert expected_unit(e["unit"])[0] == 1 or e["unit"] in ("dB/(90 deg)",), base   # coherent SI


def test_r11_registry_vocabularies_and_names():
    reg = registry()
    for base, e in reg["quantities"].items():
        assert e["kind"] in {"ordinary", "absolute", "difference", "fraction", "count"}
        assert set(e["rank"]) <= {"scalar", "vector", "tensor", "matrix"}
        assert set(e["places"]) <= {"document", "material", "api", "result"}
        assert e["description"]["en"] and e["description"]["ko"], base
        if e["kind"] in ("fraction", "count"):
            assert e["dimension"] == {} and "1" in e["menu"]
        if e["kind"] == "fraction":
            assert e["domain"] in ({"min": "0", "max": "1"}, {"min_exclusive": "0", "max": "1"})
    names = set(units.names())
    assert set(reg["quantities"]) <= names
    for name in ("ambient_temperature", "stress_free_temperature", "maximum_temperature", "inward_heat_flux",
                 "outward_heat_rate_per_depth", "generated_heat_rate", "inward_current_per_depth",
                 "maximum_von_mises_stress", "stress_xy", "displacement_x", "strain_hoop", "reference_conductivity"):
        assert name in names, name
    for name in ("conductivity", "young_modulus", "temperature_maximum", "ambient_maximum_temperature", "E", "k0"):
        assert name not in names, name
    assert units.quantity("ambient_temperature").kind == "absolute"
    assert units.quantity("inward_heat_flux").unit == "W/m^2"
    for name in ("thermal_conductivity", "electrical_conductivity", "youngs_modulus", "linear_expansion_coefficient",
                 "thermo_optic_coefficient", "vacuum_wavelength", "gauge_pressure", "absolute_pressure"):
        assert name in reg["quantities"]
    for e in reg["quantities"].values():                        # every 1/K quantity has a lower |value| bound
        if e["unit"] == "1/K":
            assert e["band"] and ("abs_min" in e["band"] or e["band"].get("abs_range", [None])[0]), e


def test_r11_menus_from_the_starter_registry():
    assert units.menu("youngs_modulus") == ("Pa", "kPa", "MPa", "GPa", "psi", "ksi")
    assert units.menu("gauge_pressure") == ("Pa", "kPa", "MPa", "GPa", "bar", "mbar", "psi", "ksi", "barg", "psig")
    assert units.menu("absolute_pressure") == ("Pa", "kPa", "hPa", "bar", "mbar", "atm", "bara", "psia")
    assert units.menu("temperature") == ("K", "mK", "degC")
    assert units.menu("temperature_difference") == ("K", "mK")
    assert units.menu("electrical_conductivity") == ("S/m", "kS/m", "MS/m", "S/cm")
    assert units.menu("thermal_conductivity") == ("W/(m K)", "mW/(m K)", "W/(cm K)")
    assert units.menu("linear_expansion_coefficient") == ("1/K", "ppm/K", "um/(m K)")
    assert units.menu("vacuum_wavenumber") == ("1/cm", "1/m")
    assert units.menu("vacuum_angular_wavenumber") == ("rad/m", "rad/um")
    assert units.menu("relative_humidity") == ("1", "%")
    assert units.LENGTH_UNITS == ("pm", "nm", "Angstrom", "um", "mm", "cm", "m", "in", "mil")
    assert "hPa" in units.menu("vapor_pressure") and "atm" not in units.menu("gauge_pressure")
    err = convert("6451.6 1/cm", "vacuum_angular_wavenumber").error     # disjoint wavenumber menus
    assert err.code == "E-UNIT-NOT-ACCEPTED" and "vacuum_wavenumber" in err.message and err.suggestions == ()
    assert q("6451.6 1/cm", "vacuum_wavenumber") == 645160.0


# ---- R12 existing physmat tests ------------------------------------------------------------------------------

# The galerkin step (L1 commit 3) replaced the micrometre API by the SI surface of its spec section 4.2: the
# model classes and the micrometre and electronvolt helpers are internal (physmat.kernels), with no aliases.
PUBLIC = ["material", "names", "thermomechanical_names", "temperature_table_names", "nonlinear_names",
          "electrical_names", "MagnetizationCurve", "OgdenConstants", "Material", "Property", "OutOfRange", "ciddor_air", "metal_thermal_conductivity",
          "MINIMUM_TEMPERATURE", "constant_model", "sellmeier_model", "rii", "__version__"]


def test_r12_public_physmat_api_is_pinned():
    import importlib

    import physmat
    assert set(PUBLIC) <= set(physmat.__all__) and set(physmat.__all__) - set(PUBLIC) == {"units"}
    modules = {"Material": "_material", "Property": "_material", "material": "_api", "names": "_api",
               "thermomechanical_names": "_api", "temperature_table_names": "_api", "nonlinear_names": "_api",
               "electrical_names": "_api", "MagnetizationCurve": "_nonlinear", "OgdenConstants": "_nonlinear",
               "ciddor_air": "_api", "metal_thermal_conductivity": "_api", "constant_model": "_api",
               "sellmeier_model": "_api", "OutOfRange": "dispersion", "MINIMUM_TEMPERATURE": "thermal"}
    for name in PUBLIC:
        value = getattr(physmat, name)
        assert name in dir(physmat)
        if name in modules:
            assert value is getattr(importlib.import_module(f"physmat.{modules[name]}"), name)
    assert physmat._material.Material is physmat.Material
    assert physmat.material("Si").name == "Si"                     # the function: the module is physmat._material
    assert physmat.material("Si").refractive_index(vacuum_wavelength=1.55e-6).real == pytest.approx(3.4777, abs=2e-4)
    for gone in ("get", "constant", "standard_air", "CiddorAir", "Constant", "Sellmeier", "ev_to_um", "um_to_ev",
                 "fit_drude_lorentz", "HustLankford", "kernels"):
        assert gone not in physmat.__all__, gone
    with pytest.raises(AttributeError):
        physmat.get
    with pytest.raises(AttributeError):
        physmat.no_such_name


def test_r12_existing_physmat_tests_pass_unchanged():
    here = Path(__file__).resolve().parent
    files = [str(here / f) for f in ("test_air.py", "test_conductivity_temperature.py", "test_physmat.py")]
    command = [sys.executable, "-B"] + (["-I"] if sys.flags.isolated else []) + ["-m", "pytest", "-q", "-p",
                                                                                "no:cacheprovider", *files]
    run = subprocess.run(command, cwd=here.parents[1], capture_output=True, text=True, timeout=900)
    assert run.returncode == 0, run.stdout[-4000:] + run.stderr[-4000:]
    assert " passed" in run.stdout and " failed" not in run.stdout


# ---- precedence: one test per rule ------------------------------------------------------------------------------

def test_precedence_rule_3_unit_missing_before_domain():
    assert convert(-5, "mass_density").error.code == "E-UNIT-MISSING"
    assert convert(Decimal("1e400"), "length").error.code == "E-UNIT-MISSING"


def test_precedence_rule_4_unknown_spelling_with_case_suggestion():
    err = convert("10 Mpa", "youngs_modulus").error
    assert err.code == "E-UNIT-UNKNOWN" and err.fix is None
    assert [s.value for s in err.suggestions] == ["10 MPa"] and err.suggestions[0].si_before is None
    assert convert("5 furlong", "length").error.code == "E-UNIT-UNKNOWN"


def test_precedence_rule_5_ambiguity_before_dimension():
    assert convert("5 W/mK", "youngs_modulus").error.code == "E-UNIT-AMBIGUOUS"


def test_precedence_rule_6_dimension_before_degc_and_refusals():
    assert convert("12 ppm/degC", "youngs_modulus").error.code == "E-UNIT-DIMENSION"
    assert convert("5 degC", "length").error.code == "E-UNIT-DIMENSION"
    assert convert("5 MW", "thermal_conductivity").error.code == "E-UNIT-DIMENSION"


def test_precedence_rule_7_degc_before_menu():
    assert convert("5 degC", "temperature_difference").error.code == "E-DEGC-NOT-ABSOLUTE"
    assert convert("5 degC^-1", "thermo_optic_coefficient").error.code == "E-DEGC-NOT-ABSOLUTE"


def test_precedence_rule_8_known_refused_before_menu():
    err = convert("10 mPa", "gauge_pressure").error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and "millipascal" in err.message
    err = convert("2 bara", "gauge_pressure").error
    assert err.code == "E-ABSOLUTE-AS-LOAD" and err.fix is None
    assert convert("2 psia", "gauge_pressure").error.code == "E-ABSOLUTE-AS-LOAD"
    assert q("1.2 bara", "absolute_pressure") == 1.2e5


def test_precedence_rule_9_accepted_spelling_off_the_menu():
    err = convert("1 atm", "gauge_pressure").error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and "Pa kPa MPa GPa bar mbar psi ksi barg psig" in err.message
    assert convert("5 hPa", "youngs_modulus").error.code == "E-UNIT-NOT-ACCEPTED"


def test_precedence_rule_10_range_before_domain():
    err = convert("1e-330 m", "depth").error                   # > 0 holds exactly, the double does not
    assert err.code == "E-DOMAIN" and "1e-300" in err.message


def test_precedence_rule_11_domain_before_band():
    assert convert("-5 GPa", "youngs_modulus").error.code == "E-DOMAIN"
    assert convert(0.5, "poisson_ratio").error.code == "E-DOMAIN"
    assert convert("-300 degC", "temperature").error.code == "E-DOMAIN"
    assert convert("36 deg", "minimum_angle").error.code == "E-DOMAIN" and q("35 deg", "minimum_angle") > 0
    err = convert(40, "relative_humidity").error
    assert err.code == "E-DOMAIN" and err.suggestions[0].value == "40 %" and err.suggestions[0].si_after == 0.4


def test_precedence_rule_12_band_warns_and_keeps_the_value():
    c = convert("210000 Pa", "youngs_modulus")
    assert c.ok and c.value == 210000.0 and [d.code for d in c.diagnostics] == ["W-MAGNITUDE"]
    assert "210000 MPa" in [s.value for s in c.diagnostics[0].suggestions]
    with pytest.warns(UnitWarning, match="W-MAGNITUDE"):
        assert q("210000 Pa", "youngs_modulus") == 210000.0


def test_each_path_gets_exactly_one_error():
    for text, name in (("10 mpa", "youngs_modulus"), ("1e400 mPa", "gauge_pressure"), ("12 ppm/degC", "length"),
                       ("2eV", "photon_energy"), ("10mPa", "gauge_pressure")):
        c = convert(text, name)
        assert [d.severity for d in c.diagnostics] == ["error"], text


# ---- diagnostics: codes, fixes, suggestions, messages --------------------------------------------------------------

def test_diagnostic_codes_are_the_closed_list_with_en_and_ko_text():
    codes = units.DIAGNOSTIC_CODES
    # 58 codes of the design, plus the 8 of the document reader (R-1): E-FORMAT, E-JSON, E-VALUE-FORM,
    # E-MATERIAL-UNKNOWN, E-CONTRACT, W-SHAPE-DROPPED, W-PIECE-DROPPED, I-MESH-CONTROL-RAISED,
    # E-LOOP-DIVERGED of multiphysics loops (D2), and E-3D-COMBINATION, I-MESH-ESTIMATE and
    # I-SURFACE-SAMPLED of the 3D route through meshloom (geometry stage 5), E-MESH-COUNT, the
    # count of a built 3D mesh over mesh.element_count_limit, I-THIN-LAYER, a 3d region with fewer
    # than two elements through its thickness, I-STEP-SIZES of thermal.transient3d, I-NO-CURRENT of
    # joule.steady3d, joule.transient3d and electric.steady3d (every fixed potential equal), and
    # I-MESH-GRADING-CAPPED, a 3d distance grading meshed with a longer distance (parent + 1), and
    # W-NEGATIVE-CONCENTRATION of the electrochemistry2d kind (a solved concentration below zero).
    # I-NODE-ON-MEMBER of simcase's frame documents, a node on a member it does not join (76 until then), and
    # E-PATH-STOPPED and W-P1-LOCKING of mechanics.finite_strain_plasticity3d (a stopped load path; linear tetrahedra
    # locking): 77 until then. W-MESHER-MISSING of simcase validate (a 3d component that needs meshloom, not installed).
    # W-MODES-INCOMPLETE of simcase's mechanics.response_spectrum3d and
    # mechanics.random_vibration3d (the modes leave out mass or the end of the band): 80 until then.
    # W-FATIGUE-UNBOUNDED of results.fatigue (an infinite Miner sum): 81 until then.
    # W-LAMINAR-LIMIT of flow.navier_stokes2d (a pipe or channel above the laminar range) and
    # W-PRESCRIBED-FLOW of the 2D flow kinds (the solved flow rate is off the prescribed one): 82 until then.
    # W-LAMINAR-LIMIT also of thermal.conjugate2d (the transient kind's check, shared; no new code, the counts stay).
    # W-RADIATION-THIN, -LAYER, -NEGATIVE and -ENGINE of thermal.participating_radiation2d: 103 and 33 until then.
    # W-BOUNDARY-LAYER-MESH and W-BOUNDARY-LAYER-RANGE of acoustics.thermoviscous2d (walls not resolved; the wall
    # condition near its limits): 103 and 33 until then.
    # W-BOUNDARY-LAYER-MESH, W-BOUNDARY-LAYER-RANGE and W-TRANSMISSION-END of acoustics.thermoviscous2d (walls not
    # resolved; the wall condition near its limits; a reflecting end): 103 and 33 until then.
    # W-STRENGTH-LOW, W-LAMINATE-ENGINE, W-DEFLECTION-LARGE and W-ULTIMATE-LOAD-MESH of simcase's laminate documents:
    # 103 and 33 until then.
    # E-DEPENDENCY-MISSING and W-DIRECT-SOLVE-COST of the 3D flow documents (an optional package missing; a direct
    # solve estimated to take long): 123, 52 and 49 until then.
    # locking): 77 until then.
    # The conjugate heat kinds add W-CELL-PECLET-UNSTABILIZED, W-CELL-PECLET-P1-SUPG (the engine's documented
    # Peclet limits) and W-BACKFLOW-TEMPERATURE (fluid entering where no temperature is given): 79 and 20 until then;
    # W-ENERGY-BALANCE (a relative energy balance above 1e-2): 82 and 23 until then;
    # W-CURRENT-STEP of em.transient_eddy3d (a current step from rest under BDF2 started after one backward-Euler
    # step): 83 and 24 until then.
    # E-BIAS-LENGTHS, E-CONTACT-MATERIAL, E-CONTACT-SPAN, E-HETEROJUNCTION, E-SHAPE, E-SOLVE-STOPPED, E-STATISTICS,
    # E-UNREAD, E-VALUE and W-DEGENERATE of semiconductor.steady2d: 84, 41 and 25 until then.
    # W-PHASE-STEP of thermal.phase_change2d (many nodes melting or freezing completely within one step): 94 and 26
    # until then.
    # I-EXPLICIT-COST, W-EXPLICIT-COST, E-EXPLICIT-COST, W-EXPLICIT-ENERGY-BALANCE and W-PENETRATION of
    # mechanics.explicit_dynamics3d: 95, 50, 27 and 18 until then.
    # W-INFLOW-NO-INLET of species.transport2d (the velocity enters where a species has no inlet value): 100 and 30
    # until then.
    # W-RESOLUTION of mechanics.phase_field_fracture2d (a mesh or a damaged triangle longer than half the length
    # scale): 101 and 31 until then.
    # E-CONTINUATION-STOPPED, W-NON-BOUSSINESQ, W-TURBULENCE-LIKELY, I-CONTINUATION and I-LIBRARY-TEMPERATURE of
    # thermal.buoyant2d, and W-REST-ABOVE-ONSET (a fluid heated from below at rest above onset): 100, 51, 30 and 19
    # until then.
    # W-FSI-INTERFACE-POWER and I-FSI-THIN-SOLID of fsi.transient2d and fsi.steady2d (the two sides' interface powers
    # part; a solid one triangle thick): 102, 32 and 19 until then.
    # W-CONTACT-SPHERE-SIZE of mechanics.explicit_dynamics3d (a rigid sphere smaller than twice its faces' median
    # edge): 100 and 30 until then.
    # I-CHECKED-AT-RUN of simcase validate (a thermal.phase_change2d check that needs the mesh, made by run): 123 and
    # 22 until then.
    # W-CONTACT-RESOLUTION and W-CONTACT-STEP of mechanics.explicit_dynamics3d (the engine's contact warnings at the
    # document's paths): 124 and 49 until then.
    # W-ROUNDING-RESOLUTION of thermal.buoyant2d (temperature differences below the rounding of their absolute
    # level): 126 and 51 until then.
    # W-DEBYE-MESH of semiconductor.steady2d (a region's cell spacing above its extrinsic Debye length): 127 and 52
    # until then.
    # I-CIRCLE-SIDES of the region documents (a circle meshed with the fewest sides, 16): 128 and 23 until then.
    # W-FORCE-BALANCE of mechanics.shell3d and mechanics.plate2d (supports and loads disagree): 133 and 57 until then.
    # W-CONTACT-LARGE-SLIDING, W-CONTACT-NO-PAIRED and W-CONTACT-CIRCLE-SIDES of mechanics.contact2d (the run's
    # warnings, also refused by --strict): 134 and 58 until then.
    # W-RICHARDS-PONDING, W-RICHARDS-FRONT and I-RICHARDS-SUBSTEPS of flow.richards2d (an infiltration that raises the
    # head above zero on an upward-facing surface; a front resolved by too few elements; steps solved in substeps):
    # 137, 61 and 24 until then.
    # W-RICHARDS-HEAD-NOT-LEVEL of flow.richards2d (one pressure head held along a side that is not level): 140 and 63
    # until then.
    # W-RICHARDS-FRONT withdrawn (no single-run measure judged the front's resolution reliably): 141 and 64 until then.
    # W-RICHARDS-RESOLUTION of flow.richards2d (the opt-in refined-run check changes the infiltration by over 5 %): 140
    # and 63 until then.
    # I-RICHARDS-FRONT-NOT-JUDGED and I-RICHARDS-RAIN-SIDEWAYS of flow.richards2d (water into unsaturated soil without
    # the resolution check; rain on an edge along gravity): 141 and 25 until then.
    # I-FIRST-STEP-RESTARTED of the transient electrochemistry documents (the first step solved from the steady
    # start): 143 and 27 until then.
    # W-STEP-HALVES-DISAGREE of the same documents (the first step against two half steps): 144 and 64 warnings until
    # then.
    # W-BUOYANT-ENGINE of thermal.buoyant2d (an engine warning without a code of its own): 145 and 65 until then.
    # W-INPUT-JUMP, W-HEAT-DEFECT, W-NEWTON-RESIDUAL, E-STEP-STOPPED, I-RUN-ESTIMATE and E-RUN-ESTIMATE of
    # thermal.transient_buoyant2d (a jump of a time-dependent input; the heat defect and Newton's residual of a step;
    # a step that did not converge; the run estimate and its bounds): 146, 52, 66 and 28 until then.
    # E-INFLOW-DIRECTION, E-INFLOW-SUBSONIC, E-EXTRAPOLATED-INFLOW, W-INFLOW-SUBSONIC-EDGES, W-EXTRAPOLATED-INFLOW,
    # W-OUTFLOW-PRESSURE-IGNORED, W-OUTFLOW-BACKFLOW, W-INFLOW-CLIPPED, W-LOW-MACH, W-SHORT-END-TIME and
    # W-WEAK-SHOCK-LIMITER of flow.compressible2d (misuse of the in- and outflow conditions, low Mach number, a short
    # steady run, a weak jump under the default limiter): 152, 54 and 69 until then.
    # W-OUTFLOW-SHOCK-HELD of flow.compressible2d (the engine's warning that a driven shock may be held at the exit):
    # 163 and 77 until then.
    # W-MOVING-PECLET, W-MOVING-FLUX-WALL-EXIT, W-MOVING-SKIN-CELLS, W-MOVING-LORENTZ-ONLY, W-MOVING-WALL-IMAGE and
    # W-MOVING-ENGINE of em.moving_conductor3d (the moving-conductor engine's warnings): 164 and 78 until then.
    # W-MOVING-COINCIDENT-FACES of em.moving_conductor3d (boundary faces that share no nodes): 170 and 84 until
    # then.
    # W-COIL-RESOLUTION of the 3D coil kinds (a winding the mesh does not resolve): 171 and 85 until then.
    # W-MOVING-BODIES of em.moving_conductor3d (one motion region of several bodies): 172 and 86 until then.
    # W-MOVING-RESOLUTION of em.moving_conductor3d (motion not resolved on the mesh): 173 and 87 until then.
    # Seven warnings and I-FIRST-DAMAGE-AT-HOLE of mechanics.laminate_damage2d: 174, 88 and 29 until then.
    # W-MHD-HARTMANN-LAYER, W-MHD-SIDE-LAYER, W-MHD-TURBULENT, W-MHD-WALL and W-MHD-ENGINE of flow.mhd_duct2d and
    # flow.mhd2d: 182 and 95 until then.
    # I-LAYER-CLIPPED (a 3d component of one layers feature whose domain cuts a layer or leaves it out): 145 and 28
    # until then.
    # W-WAVELENGTH-MESH of em.driven3d (elements too long for the wavelength): 188 and 100 until then.
    # W-TEMPERATURE-OUTSIDE-DATA of the conjugate heat and buoyant kinds (a solved temperature outside its data): 187 and 100 until then.
    # W-TEMPERATURE-OUTSIDE-DATA of the conjugate heat and buoyant kinds (a solved temperature outside its data): 137 and 61 until then.
    # W-TEMPERATURE-OUTSIDE-DATA of the conjugate heat and buoyant kinds (a solved temperature outside its data): 188 and 101 until then.
    # W-CONTACT-MISSED of mechanics.contact2d and contact3d (a contact between the slave nodes): 188 and 101 until then.
    # W-CONTACT-COARSE of mechanics.contact2d and contact3d (a patch of too few nodes): 188 and 101 until then.
    # W-TEMPERATURE-OUTSIDE-DATA of the conjugate heat and buoyant kinds (a solved temperature outside its data): 138 and 62 until then.
    # W-CONTACT-MISSED of mechanics.contact2d and contact3d (a contact between the slave nodes): 138 and 62 until then.
    # W-CONTACT-COARSE of mechanics.contact2d and contact3d (a patch of too few nodes): 138 and 62 until then.
    # W-TEMPERATURE-OUTSIDE-DATA of the conjugate heat and buoyant kinds (a solved temperature outside its data): 190 and 103 until then.
    # W-CONTACT-MISSED of mechanics.contact2d and contact3d (a contact between the slave nodes): 190 and 103 until then.
    # W-CONTACT-COARSE of mechanics.contact2d and contact3d (a patch of too few nodes): 190 and 103 until then.
    # W-ENCLOSURE-BALANCE of thermal.steady3d (a closed enclosure that loses heat): 190 and 103 until then.
    # W-TEMPERATURE-OUTSIDE-DATA of the conjugate heat and buoyant kinds (a solved temperature outside its data): 140 and 64 until then.
    # W-CONTACT-MISSED of mechanics.contact2d and contact3d (a contact between the slave nodes): 140 and 64 until then.
    # W-CONTACT-COARSE of mechanics.contact2d and contact3d (a patch of too few nodes): 140 and 64 until then.
    # W-ENCLOSURE-BALANCE of thermal.steady3d (a closed enclosure that loses heat): 140 and 64 until then.
    # W-TEMPERATURE-OUTSIDE-DATA of the conjugate heat and buoyant kinds (a solved temperature outside its data): 191 and 104 until then.
    # W-CONTACT-MISSED of mechanics.contact2d and contact3d (a contact between the slave nodes): 191 and 104 until then.
    # W-CONTACT-COARSE of mechanics.contact2d and contact3d (a patch of too few nodes): 191 and 104 until then.
    # W-ENCLOSURE-BALANCE of thermal.steady3d (a closed enclosure that loses heat): 191 and 104 until then.
    # W-CELLS-ACROSS of the 3D flow kinds (too few cells across a passage): 191 and 104 until then.
    # W-CELLS-ACROSS of the 3D flow kinds (too few cells across a passage): 141 and 65 until then.
    # W-SMALL-STRAIN of the linear mechanics kinds and W-FEW-TIME-STEPS of mechanics.transient3d: 192 and 105 until then.
    # W-ITERATIVE-STRETCHED-CELLS of the 3D flow kinds (an iterative solve on cells stretched beyond the engine's
    # limit): 196 and 108 until then.
    # limit): 125 and 50 until then.
    # W-ITERATIVE-VISCOSITY-CONTRAST of the 3D flow kinds (an iterative solve across a viscosity ratio of 1e7 or more):
    # 197 and 109 until then.
    # W-ITERATIVE-VISCOSITY-CONTRAST of the 3D flow kinds (an iterative solve across a viscosity ratio of 1e6 or more):
    # 126 and 51 until then.
    # W-MESH-CHANGE of results.mesh_check (a large change between two grids): 198 and 110 until then.
    # W-MESH-CHANGE of results.mesh_check (a large change between two meshes) and W-PEAK-UNBOUNDED of the same key (the
    # largest stress or heat flux at a point without an upper limit): 129 and 53 until then.
    # W-EXPLICIT-PLASTIC-SHOCK of mechanics.explicit_dynamics3d (a velocity step above the Hugoniot elastic limit's
    # particle velocity in a J2 plasticity run): 129 and 53 until then.
    # W-SECTOR-ODD-CELLS of em.rotating_machine2d and em.rotating_machine_static2d (a sector or gap of an odd number
    # of cells): 201 and 113 until then.
    # W-THIN-FILM of flow.thin_film2d (its warnings were in the summary only, without a diagnostic): 182 and 95 until
    # then.
    # W-ENGINE (any engine warning without a code), W-ROTOR-STEP, W-LENGTH-SCALE and W-STATIC-MODES of
    # simcase.engine_warnings: 183 and 96 until then.
    # W-THIN-FILM of flow.thin_film2d (its warnings were in the summary only, without a diagnostic): 187 and 100 until
    # simcase.engine_warnings: 188 and 101 until then.
    # W-MESH-SLIVERS (slivers next to cylinder sides with aligned rings): 208 and 119 until then.
    # W-FREQUENCY-ROUNDING and W-MODEL-ERROR of mechanics.state_space3d (a slender body; the estimated error of the
    # reduced model): 209 and 61 until then.
    # reduced model): 187 and 100 until then. W-NO-EFFECT of the same kind (an input or output that supports hold): 211 and 122.
    # reduced model): 187 and 100 until then. W-NO-EFFECT of the same kind (an input or output that supports hold): 189 and 102.
    # I-RESONANCES-UNCHECKED of the same kind (no damping): 212 and 23 until then.
    # W-LOAD-ABOVE-LIMIT, W-PATH-JUMP and W-YIELD-EXCEEDED of mechanics.frame_large_displacement3d (a limit point below
    # the full load; a load-controlled step that jumped; an elastic fibre stress past yield): 137 and 61 until then.
    # W-COARSE-COMPRESSED-MEMBER of the same kind (a compressed beam in fewer elements than
    # galerkin.frame3d.BUCKLING_ELEMENTS_PER_MEMBER): 215 and 126 until then.
    # galerkin.frame3d.BUCKLING_ELEMENTS_PER_MEMBER): 140 and 64 until then.
    # W-CRITICAL-POINT-PASSED of the same kind (critical-point indicators that changed under load control): 141 and 65
    # until then.
    # W-CRITICAL-POINT-UNPLACED of the same kind (a critical point the engine could not place, with its bracket): 142
    # and 66 until then.
    # W-FRAME-ENGINE of the same kind (any other warning of the frame engine, its text verbatim): 143 and 67 until then.
    # W-BIFURCATION-BELOW-LOAD of the same kind (a bifurcation below the full load): 219 and 130 until then.
    # W-BIFURCATION-BELOW-LOAD of the same kind (a bifurcation below the full load): 144 and 68 until then.
    # W-PATH-END-UNSTABLE and W-PATH-BRANCH-UNSURE of the same kind (an arc-length path that ends on an unstable
    # state; an arc-length step at the minimum arc length that fails the branch-continuity test): 220 and 131 until
    # then.
    # W-CONTACT-FACING, W-CONTACT-OUTSIDE-FACE and I-CONTACT-NOT-TOUCHED of mechanics.explicit_dynamics3d (a contact
    # face that does not face its surface, the body passing behind it outside the face, a surface never touched): 187,
    # 100 and 30 until then.
    # I-DEFAULT-AXES of the 3D solids (an orthotropic region without material axes): 84 until then.
    # W-STEP-UNBOUNDED of the moisture documents (no maximum time step): 85 until then.
    # W-FILTER-RADIUS of the topology kinds (a filter that reaches almost no neighbour): 86 until then.
    # W-ACTUATION-EARLY-INSTABILITY, W-ACTUATION-CORNERS, W-ACTUATION-MESH-MODES, W-ACTUATION-ABOVE-LIMIT and W-ACTUATION-NEAR-LIMIT of simcase's
    # em.electrostatic_actuation2d (the voltage an actuated electrode survives): 87 until then.
    # W-TRACE-LIMITED of simcase's tracing documents, a trace stopped at a limit or outside its model's range: 91 until
    # then.
    # then. W-PRESTRESS-SUPPORT-RELEASED and W-PRESTRESS-UNSTABLE of mechanics.prestressed_modes3d (a hold of the static
    # solve that is let go; a static state that has buckled on its own supports): 93 until then.
    # W-LARGE-STATIC-DEFORMATION of mechanics.rotating_modes3d (the static shape is outside the chosen form's range): 95.
    # W-BENDING-BUCKLING of mechanics.frame_buckling3d (moments whose geometric terms the solve leaves out): 111 until then.
    # W-ACTUATION-UNJUDGED-MOTION of em.electrostatic_actuation2d (a motion the mesh is too coarse to judge): 150 and 73 until then.
    # W-LOW-MACH-HEAT-BALANCE of galerkin.low_mach_buoyant_flow (an energy balance above 1e-3 on a coarse mesh): 240
    # and 149 until then.
    # W-LOW-MACH-GAS-DENSITY of the same (an ideal-gas density outside 0.01 to 100 kg/m^3): 241 and 150 until then.
    # I-RICHARDS-ATMOSPHERIC-LIMIT of flow.richards2d (an atmospheric name held at its ponding or critical head): 242
    # and 33 until then.
    # W-RICHARDS-STEP-PEAK, W-RICHARDS-SIGN-CHANGE, W-RICHARDS-EVAPORATION-RESOLUTION, I-RICHARDS-LEVEL-START and
    # I-RICHARDS-EVAPORATION-RESOLUTION of flow.richards2d (a table peak inside a step; rain minus evaporation changing
    # sign inside a step; the evaporation limit on thick surface elements; a level that starts away from the initial
    # state): 243, 151 and 34 until then.
    # W-RICHARDS-RUNOFF-NOT-JUDGED of flow.richards2d (an atmospheric name that ran off without the resolution check):
    # 248 and 154 until then.
    # W-POROUS-RANGE, W-POROUS-MESH and W-ABSORPTION-PLANE-WAVE of porous absorbers in acoustic documents: 164 and 78
    # W-PERFORATED-PLATE-RANGE and W-PERFORATED-PLATE-LEVEL of perforated plates in acoustic documents: 132 and 56 until then.
    # W-POROUS-FRAME of the same documents: 131 and 56 until then.
    # W-PERFORATED-PLATE-RIM of perforated plates in 3D acoustic documents: 135 and 59 until then.
    # W-BAND-RESOLUTION of one-third octave bands in acoustic documents: 194 and 107 until then.
    # W-TRANSIENT-OVERSHOOT of the transient heat documents (a temperature outside the range conduction allows): 240 and 149 until then.
    # W-SOURCE-RESOLUTION of the steady heat documents (a heated layer about one element thick): 241 and 150 until then.
    # W-CONDUCTIVITY-RESOLUTION of the steady heat documents (a temperature table steeper than the elements): 242 and 151 until then.
    # W-TIME-STEP of the transient heat documents (steps too long for the history): 243 and 152 until then.
    # W-CONVECTION-CORNER of the heat kinds (elements too long for the convection beside a fixed temperature): 244 and 153 until then.
    # W-FRAME-SUBDIVISION of the frame documents (too few parts for the modes asked for): 187 and 100 until then.
    # W-FRAME-SUBDIVISION and W-FRAME-LARGE-DISPLACEMENT of the frame documents (too few parts for the modes asked
    # for; a linear answer the deformed frame changes): 187 and 100 until then.
    # W-FRAME-SUBDIVISION, W-FRAME-LARGE-DISPLACEMENT and W-NODE-ON-MEMBER of the frame documents (too few parts for
    # the modes asked for; a linear answer the deformed frame changes; a node on a member it does not join): 187 and
    # 100 until then.
    # the modes asked for; a linear answer the deformed frame changes; a node on a member it does not join): 189 and
    # 101 until then.
    # W-FRAME-SUBDIVISION and W-NODE-ON-MEMBER of the frame documents (too few parts for the modes asked for; a node on
    # a member it does not join): 210 and 121 until then.
    # a member it does not join): 237 and 147 until then.
    # W-AXISYMMETRIC-FLUX of the axisymmetric magnetic kinds: 240 and 149 until then.
    # I-ACCEPT-UNUSED of simcase (an accept that does not reach the warning it names): 247 and 33 until then.
    # W-MOVING-AXIAL-FIELD of em.moving_conductor3d (a loss of the mesh in the field along the axis): 240 and 149 until then.
    # W-PORT-NEAR of em.driven3d (higher modes reach a port): 241 and 150 until then.
    # W-CRACK-GRID of the edge crack of mechanics.elasticity2d (a grid too coarse for its K_I): 240 and 149 until then.
    # W-CRACK-FACES-OVERLAP of the same crack (loads that close it): 241 and 150 until then.
    # W-WAVEFORM-SAMPLING, W-POTENTIAL-JUMP, W-CHARGE-REVERSAL and W-QUASISTATIC of the electroquasistatics documents: 249
    # until then.
    # W-MESH-GRADING-UNUSED of the document reader (mesh.grading that no physics reads): 99 and 31 until then.
    # W-MESH-INPUT-UNUSED of the document reader (a mesh input without effect): 99 and 31 until then.
    # W-PRESCRIBED-INFLOW of species.transport2d (an inlet that meets another one's concentration at a corner): 120 and
    # 49 until then.
    # W-POTENTIAL-JUMP of the electrostatic and electrochemistry kinds (two potentials that meet without a gap): 121 and
    # 50 until then.
    # W-CONCENTRATION-JUMP of species.transport2d and electrochemistry.tertiary2d (two concentrations that meet without
    # a gap): 123 and 52 until then.
    # W-PRESSURE-UNCERTAIN of the flow documents (rounding leaves the pressure or a force uncertain): 154 and 77 until then.
    # W-MOVING-THIN of em.moving_conductor3d (too few elements through a moving region): 278 and 183 until then.
    # W-INLET-CONDUCTION of the conjugate heat kinds (an inlet's temperature that conducts much of the heat): 279 and 184 until then.
    # W-INLET-TEMPERATURE of the same kinds (fluid that enters partly at a solid's temperature): 275 and 180 until then.
    # W-FIT-REPEATED-ROWS of simcase.fit (a row that two curves of one model hold alike): 281 and 186 until then.
    # W-FIT-REPEATED-ROWS of simcase.fit (a row that two curves of one model hold alike): 274 and 179 until then.
    # E-FIT-STRICT of simcase.fit (a strict fit's run with an unacknowledged warning): 282 and 58 until then.
    # I-MHD-FIELD-IDLE and I-MHD-FIELD-ALONG-FLOW of flow.mhd2d (a field that does not brake): 283 and 37 until then.
    # W-LOAD-STEP, W-CRACK-CLOSING and W-BAND-LOCKING of mechanics.phase_field_fracture2d (a crack that jumped more
    # than 2 l in a step that raised the load; a crack pressed shut with a split that drops its contact; a broken band
    # carrying a traction a frictionless crack cannot): 285 and 187 until then.
    # W-STOICHIOMETRY-SIGN, W-REACTION-NO-SPECIES and W-REACTION-CONCENTRATION-INDEPENDENT of the tertiary
    # electrochemistry documents (a reaction's sign, species or concentration dependence probably not the one meant):
    # 288 and 190 until then.
    # 278 and 183 until then.
    # W-STEP-ERROR-ESTIMATE of the transient electrochemistry documents (a step-doubling estimate above its
    # threshold): 291 and 193 until then.
    # threshold): 281 and 186 until then.
    # W-ELECTRONS-MISMATCH of the tertiary electrochemistry documents (sum z nu differs from the electron number in the
    # supporting-electrolyte mode): 292 and 194 until then.
    # supporting-electrolyte mode): 282 and 187 until then.
    # W-LAYER-UNRESOLVED of the transient electrochemistry documents (cells at an electrode larger than sqrt(D t)
    # while its species change): 293 and 195 until then.
    # W-PATH-DOUBLED-BACK of the same kind (an arc-length state that came back to an earlier state after leaving it):
    # 294 and 196 until then.
    # 274 and 179 until then.
    # W-LIMIT-POINT-CONTRADICTED of the same kind (an arc-length path whose own states contradict its placed limit
    # points, L3): 295 and 197 until then.
    # points, L3): 275 and 180 until then.
    # I-PATH-CLOSED-LOOP of the same kind (a return of an arc-length path confirmed with half the step as a closed
    # loop of the equilibrium path): 296 codes and 39 infos until then.
    # loop of the equilibrium path): 276 codes and 37 infos until then.
    # I-LIMIT-POINT-UNPLACED of the same kind (two placed limit points of the same class in a row, with the extremum
    # between them not placed): 297 codes and 40 infos until then.
    # between them not placed): 276 codes and 37 infos until then.
    # W-AVALANCHE-BREAKDOWN of semiconductor.steady2d (a point past avalanche breakdown, after the solve): 274 and 179
    # until then.
    # W-AVALANCHE-CONTACT and W-AVALANCHE-MESH of semiconductor.steady2d (the element generation's reach-through and
    # mesh checks, after the solve): 298 and 199 until then.
    # I-RICHARDS-SOLUTE-SUBSTEPS, I-RICHARDS-SOLUTE-WITHDRAWAL, W-RICHARDS-SOLUTE-DISPERSION and
    # W-RICHARDS-SOLUTE-NEGATIVE of flow.richards2d's solute block: 300, 201 and 40 until then.
    # W-RICHARDS-SOLUTE-RANGE of the same block (its review): 304 and 203 until then.
    # W-SKIN-DEPTH (raised by the 2D eddy-current kinds before, now by the 3D ones too) and W-ABSORBING-GUIDE of em.driven3d: 305 and 204
    # W-FIT-CORRELATED of simcase.fit (residuals correlated in row order): 307 and 206 until then.
    # W-CONTACT-ROTATION of mechanics.contact3d (a body of a large-sliding run that turned or bent beyond the
    # small-strain limits): 308 and 207 until then.
    # W-PRESSURE-DROP-MESH of the conjugate heat kinds (a mean pressure without a limit): 309 and 208 until then.
    # small-strain limits): 285 and 187 until then.
    # W-CONTACT-SURFACE-EDGE of mechanics.contact3d (a slave node beside its rigid surface, behind its continuation):
    # 310 and 209 until then.
    # W-MHD-END-FIELD, W-MHD-FACTORIZATION and W-MHD-MEMORY of flow.mhd3d: 311 and 210 until then.
    # W-MHD-END-FIELD, W-MHD-SHORT-DUCT, W-MHD-FACTORIZATION and W-MHD-MEMORY of flow.mhd3d: 274 and 179 until then.
    # Seven warnings and I-EHL-SPIKE of mechanics.elastohydrodynamic_contact: 315, 214 and 42 until then.
    # W-OPEN-REFERENCE of the buoyant kinds (open boundaries across a height along g with fluid entering away from
    # the reference temperature): 323 and 221 until then.
    # E-SOLVE and W-PHASE-INEXACT of thermal.phase_change3d (a step that did not converge; a step that took an inexact
    # Newton direction): 274, 58 and 179 until then.
    # W-PHASE-BOUNDS of thermal.phase_change3d (a temperature outside the start, prescribed and ambient range): 276 and
    # 223 until then.
    # 180 until then.
    # I-PHASE-CONDUCTION-ONLY of thermal.phase_change3d (a melt modelled by conduction alone): 327 and 43 until then.
    # I-PHASE-CONDUCTION-ONLY of thermal.phase_change3d (a melt modelled by conduction alone): 277 and 37 until then.
    # I-PHASE-HEAT-STEP and I-PHASE-NOT-REACHED of thermal.phase_change3d (the largest step's share of the heat moved at
    # the nodes; a melting range never reached): 328 and 44 until then.
    # W-FORCE-PAST-PEAK, W-UNSTABLE-BEFORE-LOAD and W-FACET-ROTATION of mechanics.shell_large_displacement3d (a pushing force that
    # peaks; temperatures that buckle the shell; a mesh too coarse for its turning): 330 and 224 until then.
    # E-NAME-FORMULA of simcase (a point, port, contact or coil name a spreadsheet reads as a formula): 309 and 59
    # until then.
    # W-UNCERTAINTY-SURROGATE of simcase.uncertainty (the delta method's flag): 334 and 227 until then.
    # W-CORIOLIS-LEFT-OUT, W-NEAR-BUCKLING, W-SPEED-REFUSED and W-OPEN-CUT of a wheel solved from one sector
    # (mechanics.cyclic_modes3d): 335 and 228 until then.
    # W-SKIN-DEPTH (raised by the 2D eddy-current kinds before, now by the 3D ones too) and W-ABSORBING-GUIDE of em.driven3d: 281 and 186
    # W-LARGE-STATIC-DEFORMATION of mechanics.rotating_modes3d (the static shape is outside the chosen form's range): 95 until
    # then. W-ITERATION-LIMIT of the topology kinds (an optimization that stopped before it converged): 96 until then.
    # W-SKIN-DEPTH of simcase's time-harmonic eddy-current documents and W-PERIODIC-STATE and W-WAVEFORM-SAMPLING of
    # their core loss: 97 until then.
    # W-ITERATION-LIMIT itself came to this list with the 2D physics page: 160 and 82 until then.
    # E-INTERRUPTED-CURRENT, W-DIODE-CHATTER and W-CIRCUIT-IMPULSE of a document's circuit: 157 until then.
    # W-EHL-HEAT and I-EHL-HEAT-UNUSED of mechanics.elastohydrodynamic_contact: 330, 224 and 46 until then.
    # W-CONDUCTOR-LOSS-MESH of the 3D eddy-current kinds (cells that make the loss of a sheet too high): 330 and 224 until then.
    # I-, W- and E-PHASE-FIELD-STORAGE, I- and W-PHASE-FIELD-COST, W-STRENGTH, W-POISSON and W-PHASE-FIELD-ENGINE of
    # mechanics.phase_field_fracture3d (the saved size and run cost before the solve; the engine's warnings): 330,
    # 60, 224 and 46 until then.
    # W-P2-THIN-PLATE of the 3D structure kinds (ten-node tetrahedra too long for a thin plate): 160 until then.
    # W-MESH-ASPECT of the hexahedral grids of simcase (two faces that nearly coincide): 161 until then.
    # W-CELL-MEAN-STRESS of those grids (few cells across a body that bends): 103 until then.
    # W-JOINT-OPENS, W-BOLT-PUSHES and I-JOINT-UNCHECKED of the bolts and joints of mechanics.elasticity3d: 163 until then.
    # W-CRACK-END, W-CRACK-TUBES, W-CRACK-GROWTH-SCALE and W-CRACK-LENGTHS of mechanics.crack3d: 281 and 184 until then.
    # W-JOINT-SLIPS of the bolted joints of mechanics.elasticity3d (more shear than friction may hold): 285 and 188 until then.
    # W-EDGE-ORDER and I-MESH-CONDUCTOR-EDGES of em.driven3d (conductors inside the guide): 330, 224 and 46 until then.
    # W-LOW-MACH-SPEED, W-LOW-MACH-HYDROSTATIC, W-LOW-MACH-RANGE and I-RADIATION-LEFT-OUT of thermal.low_mach_buoyant2d:
    # 339, 232 and 46 until then.
    # E-MHD-CRITICAL-HEATING and the five W-MHD- warnings of thermal.mhd_duct2d (heat in a liquid-metal duct): 339, 61 and
    # 232 until then.
    # E-MESH-FILE, E-MESH-UNJOINED and W-MESH-UNJOINED of geometry.mesh_file: 339, 61 and 232 until then.
    # W-LOAD-ON-SUPPORT of mechanics.shell_buckling3d (an edge force on a component that its support holds): 166 until then.
    # I-SELECTION-EMPTY (what an optional selection lets match nothing): 281 and 37 until then.
    # I-TIME-STEP-NO-VERDICT and I-TIME-STEP-CHECK-OFF of the phase-change kinds' time-step check: 343 and 46 until
    # then.
    # I-STARTUP-MISUSE, W-NOT-STEADY and W-INFLOW-SHOCKED of flow.compressible2d's steady runs (a shock reached a
    # supersonic inflow): 383, 262 and 55 until then.
    # W-LAYER-RETURN of em.driven3d (the matched layer sends part of the wave back): 332 and 225 until then.
    # W-LAMINATION-THICK of the core loss (sheets thicker than the skin depth): 168 and 89 until then.
    # W-CONTACT-PRESSURE of mechanics.contact2d and contact3d (enough elements for the force, not for the pressure): 240 and 149.
    # W-SKIN-DEPTH also of the 3D eddy-current documents: no new code.
    # W-SKIN-DEPTH of the 3D eddy-current documents (elements too long for the skin depth): 242 and 151 until then.
    # W-CONCENTRATION-LAYER and W-CONCENTRATION-RANGE of species.transport2d (a layer thinner than the elements hold; a
    # concentration outside the given ones): 226 and 136 until then.
    # W-MEAN-DILATATION-SOFT of mechanics.finite_strain_plasticity3d (too few ten-node elements through a bending
    # thickness): 249 and 155 until then.
    # I-CORNER-MAXIMA of the flow documents (the mesh sets the largest pressure at a velocity jump): 270 and 37 until then.
    # W-CLOSE-MODES of mechanics.response_spectrum3d (SRSS of close natural frequencies) and W-FATIGUE-SIGN of
    # results.fatigue (an equivalent stress that misses a part of the range): 271 and 176 until then.
    # W-RIGID-MODES of mechanics.response_spectrum3d (rigid modes combined as unrelated): 273 and 178 until then.
    # W-PLATE-MESH of mechanics.plate2d (a mesh too coarse, or cells too long, for the answer): 266 and 171 until then.
    # W-SELECTION-VOID (faces on void left out of a selection): 271 and 176 until then.
    # W-CURVED-VOLUME (a cylinder or sphere that its mesh makes over 2 % smaller): 272 and 177 until then.
    # W-LOAD-STEPS of mechanics.plasticity3d (too few load factors on a plastic path): 278 and 182 until then.
    # W-EXPOSURE-MESH of the moisture documents (an uptake the mesh does not resolve yet): 279 and 183 until then.
    # W-CELL-MESH of the homogenization documents (a cell too coarse for its tensor): 280 and 184 until then.
    # W-THERMAL-RUNAWAY of the steady Joule documents (no steady state at the voltage or current): 281 and 185 until then.
    # W-DESIGN-UNIFORM of the topology kinds (a design still almost uniform): 322 and 222 until then.
    # W-RESONANCE-SKIPPED and I-RESONANCE-SKIPPED of mechanics.harmonic3d (a peak between the frequencies): 281, 185 and 38 until then.
    # W-ROUNDING-UNCERTAIN of mechanics.harmonic3d and mechanics.transient3d (rounding beside a resonance): 283 and 186 until then.
    # I-SUDDEN-CHANGE of the transient porous-media documents (the first instant after a sudden change): 281 and 38 until then.
    # Seven warnings of mechanics.vibroacoustic_exterior3d, the engine's own: 289 and 192 until then.
    # W-CHARGE-TIME-STEP and W-FIELD-RESOLUTION of the electroquasistatics documents: 282 and 186 until then.
    # W-METAL-START of the same documents: 284 and 188 until then.
    # W-TORQUE-MESH of the rotating machines: 282 and 186 until then.
    # W-SATURATION of the magnetic documents (a constant permeability above 2 T): 312 and 214 until then.
    # W-MATERIAL-PAIR of simcase.material_pairs (properties no ordinary material has together): 312 and 214 until then.
    # W-TOP-IS-A-SIDE (a stack of layers whose sides may be meant as its ends): 289 and 192 until then.
    # W-MODE-WINDOW of em.modes2d (a box whose walls press on a mode): 312 and 214 until then.
    # W-REGION-COVERED, I-REGION-COVERED and I-SHAPE-CLIPPED (a 2D shape larger than, or as large as, its domain): 312, 214
    # and 39 until then.
    # W-FSI-SOLID-CELLS and W-FSI-FLUID-CELLS of fsi.steady2d (too few cells in the solid or the fluid): 312 and 214 until then.
    # I-FSI-BALANCED-LOAD of fsi.steady2d (loads on a solid's sides that almost cancel): 314 and 39 until then.
    # W-CHARGE-NOT-JUDGED of em.electrostatics3d (a conductor whose charge the mesh was not judged for): 341 and 238 until then.
    # W-GEOMETRY-GAP (a very thin strip between two shapes of a 2D component): 342 and 239 until then.
    # W-PLATE-THICK of mechanics.plate2d (a plate too thick for the length between its held sides): 343 and 240 until then.
    # W-RICHARDS-FRONT-RESOLUTION of flow.richards2d (elements too high for the depth of the wet soil): 344 and 241 until then.
    # W-LAYER-SHEAR of the plates and shells of layers (a shear correction factor that the layers do not have): 345 and 242 until then.
    # W-FACE-WRINKLING of the same documents (stiff layers that buckle on a soft one in short waves): 346 and 243 until then.
    # W-UNSTABLE-EQUILIBRIUM of mechanics.hyperelasticity3d (a shape the body would leave): 347 and 244 until then.
    # W-CHECK-FAILED (a check that solves again after the run failed): 348 and 245 until then.
    # W-SHALLOW-DEPTH of the 2D flow documents (a depth that is not many times the width): 349 and 246 until then.
    # I-VERY-HOT of the heat documents of solids (an answer above 4000 K): 348 and 44 until then.
    # W-RESPONSE-MESH of mechanics.vibroacoustic_exterior3d (a mesh that moves the response): 341 and 238 until then.
    # W-SHELL-MESH of the shell documents (cells too long around the curve): 344 and 241 until then.
    # W-SHELL-THICK of the same documents (pressure on a thick shell acts on its middle surface): 345 and 242 until then.
    # W-POINT-STRESS of plates and shells (the largest stress at a point force): 346 and 243 until then.
    # I-CRACK-RUN of mechanics.phase_field_fracture2d (a peak of the reaction between two load factors): 347 and 44 until then.
    # W-PLASTIC-BIFURCATION of mechanics.finite_strain_plasticity3d (a path past a load where the body can turn aside): 348 and 245 until then.
    # W-ACTUATION-MESH of em.electrostatic_actuation2d: 346 and 243 until then.
    # W-FSI-ENERGY of fsi.transient2d (the engine's energy check: energy that no load supplied): 447 and 317 until then.
    # W-HEAT-CAPACITY-RANGE, W-TEMPERATURE-EXCURSION, W-LOAD-RESOLUTION and W-ADVECTED-REGIONS of the transient
    # conjugate heat documents: 447 and 317 until then; and I-INITIAL-JUMP of the same documents: 64 infos until then.
    # I-INLET-UNSETTLED of the same documents (a last output before the run settles): 452 and 65 until then.
    # W-RICHARDS-STEP-ERROR and I-RICHARDS-STEP-NOT-JUDGED of flow.richards2d's step check: 447, 317 and 64 until then.
    # I-MODES-NOT-MATCHED of a multiphysics sweep with optical modes: 458 and 68 until then.
    # W-CONTACT-WITHOUT-AREA of the conduction, Joule and thermoelectric documents (conductors that meet along an edge only): 459 and 324 until then.
    # W-OPEN-BOUNDARY, W-THERMAL-LAYER, W-HYDROSTATIC-LOAD and I-ITERATIVE-SOLVE of thermal.buoyant3d (fluid faces left
    # open, wall cells thicker than the thermal layer, a pressure-balanced load filling the momentum scale, the coupled
    # system solved with GMRES by size): 460, 325 and 69 until then.
    # I-MESH-CHECK-OFF of thermal.buoyant3d (its mesh check not made): 464 and 70 until then.
    # I-REST-BETWEEN-ONSETS of thermal.buoyant3d (a box of unequal widths at rest below its own mesh's onset): 465
    # and 71 until then.
    # W-CREEPING-INERTIA of flow.stokes2d and flow.stokes3d (the inertia a creeping flow leaves out): 466 and 328 until then.
    # W-STAGNATION-LOW of flow.compressible2d (a stagnation region in front of a wall below the total pressure an
    # inviscid gas fed through the shock keeps): 467 and 329 until then.
    # W-FSI-TIME-STEP, W-FSI-TIME-STEP-UNCHECKED, I-FSI-TIME-STEP-NOT-CHECKED and I-FSI-TIME-STEP-RINGING of
    # fsi.transient2d's time-step check: 468, 330 and 72 until then.
    # W-CURRENT-RESOLUTION of the steady conduction and Joule documents (a current that turns faster than the elements): 472 and 332 until then.
    # W-FLOW-BROKE-UP of flow.compressible2d (a run found broken up at some step that came back by the end): 473 and
    # 333 until then.
    # W-CHANNEL-DEFORMED of a multiphysics document (a part that deforms the passage of its fluid): 474 and 334 until then.
    # W-PEAK-BETWEEN-TIMES of a transient multiphysics study (a stress peak outside the saved times): 475 and 335 until then.
    # W-CONTACT-FACETS of a CAD structural study (curved contact faces solved with their triangles' directions on
    # straight second-order elements): 476 and 336 until then.
    # W-THERMAL-BUCKLING of mechanics.thermoelastic3d (a thin part that buckles below its temperature): 477 and 337 until then.
    # W-SEPARATED-COARSE of the CAD studies (a separated pair the mesh does not part on more than 10 % of its area):
    # 478 and 338 until then.
    # W-EDGE-STRESS of static plates and shells (a stress or reserve factor read beside a side): 479 and 339 until then.
    # W-AVALANCHE-SHARP-CORNER, I-AVALANCHE-SHARP-CORNER and W-AVALANCHE-CORNER-UNCHECKED of semiconductor.steady2d (an
    # ionising junction corner of the rect doping, after the solve, and the check that failed): 480, 340 and 74 until then.
    assert len(codes) == 483
    assert sum(1 for c in codes.values() if c["severity"] == "error") == 66
    assert sum(1 for c in codes.values() if c["severity"] == "warning") == 342
    assert sum(1 for c in codes.values() if c["severity"] == "info") == 75
    for code, c in codes.items():
        assert code.startswith({"error": "E-", "warning": "W-", "info": "I-"}[c["severity"]])
        assert c["en"] and c["ko"]
    raised = {code for code, c in codes.items() if "physmat.units" in c.get("raised_by", ())}
    assert raised == {"E-KEY-UNKNOWN", "E-KEY-MISSING", "E-UNIT-MISSING", "E-UNIT-UNKNOWN", "E-UNIT-AMBIGUOUS",
                      "E-UNIT-DIMENSION", "E-UNIT-NOT-ACCEPTED", "E-DEGC-NOT-ABSOLUTE", "E-ABSOLUTE-AS-LOAD",
                      "E-DOMAIN", "W-MAGNITUDE", "W-GAUGE-ATMOSPHERIC", "W-PM-ROUNDING", "I-PM-ROUNDING",
                      "E-VALUE-FORM", "E-GAIN"}


def test_every_code_the_converter_raises_has_a_trigger():
    triggers = {
        "E-KEY-UNKNOWN": lambda: _raised(lambda: units.quantity("E")),
        "E-KEY-MISSING": lambda: _raised(lambda: q_array({"unit": "nm"}, "length")),
        "E-UNIT-MISSING": lambda: convert(5, "length").error,
        "E-UNIT-UNKNOWN": lambda: convert("5 furlong", "length").error,
        "E-UNIT-AMBIGUOUS": lambda: convert("5 Ohmm", "electrical_resistivity").error,
        "E-UNIT-DIMENSION": lambda: convert("5 V", "length").error,
        "E-UNIT-NOT-ACCEPTED": lambda: convert("5 Mm", "length").error,
        "E-DEGC-NOT-ABSOLUTE": lambda: convert("5 1/degC", "thermo_optic_coefficient").error,
        "E-ABSOLUTE-AS-LOAD": lambda: convert("2 bara", "gauge_pressure").error,
        "E-DOMAIN": lambda: convert("-1 K", "temperature").error,
        "W-MAGNITUDE": lambda: convert("12 1/K", "linear_expansion_coefficient").diagnostics[0],
        "W-GAUGE-ATMOSPHERIC": lambda: convert("1 bar", "gauge_pressure").diagnostics[0],
        "W-PM-ROUNDING": lambda: length_to_pm("0.0005 nm").diagnostics[0],
        "I-PM-ROUNDING": lambda: length_to_pm("0.30000000000000004 nm").diagnostics[0],
        "E-VALUE-FORM": lambda: units.convert_complex([4.0, 0.04], "relative_permittivity").error,
        "E-GAIN": lambda: units.convert_complex({"re": 4.0, "im": -0.04}, "relative_permittivity").error,
    }
    for code, trigger in triggers.items():
        assert trigger().code == code, code


def _raised(fn):
    with pytest.raises(UnitError) as info:
        fn()
    return info.value.diagnostic


def test_fixes_keep_the_value_and_suggestions_show_both_values():
    for text, name, fixed in (("2eV", "photon_energy", "2 eV"), ("25K", "temperature", "25 K"),
                              ("5 W/m2", "heat_flux", "5 W/m^2"), ("12 ppm/degC", "linear_expansion_coefficient",
                                                                   "12 ppm/K"), ("10mm", "length", "10 mm"),
                              ("3 W m-1 K-1", "thermal_conductivity", "3 W/(m K)")):
        err = convert(text, name).error
        assert err.fix is not None and err.fix.value == fixed and err.suggestions == (), text
        assert convert(fixed, name).ok
        assert err.fix.patch("/a/b") == {"op": "replace", "path": "/a/b", "value": fixed}
    err = convert("10mPa", "gauge_pressure").error             # glued and refused: the refusal wins
    assert err.code == "E-UNIT-NOT-ACCEPTED" and "space" in err.message and err.suggestions[0].value == "10 MPa"
    s = convert("10 mPa", "gauge_pressure").error.suggestions[0]
    assert (s.value, s.si_before, s.si_after, s.unit) == ("10 MPa", 0.01, 1e7, "Pa")
    for text, name in (("10 mPa", "youngs_modulus"), ("0.001 degC", "temperature_tolerance"),
                       ("5 W/mK", "thermal_conductivity"), ("10 mS/m", "electrical_conductivity")):
        assert convert(text, name).error.fix is None, text      # meaning may change: never a fix


def test_message_style():
    err = convert("10 mPa", "gauge_pressure", path="physics.solid.conditions.bore.gauge_pressure").error
    text = str(err)
    assert text.splitlines()[0] == "error E-UNIT-NOT-ACCEPTED at physics.solid.conditions.bore.gauge_pressure"
    assert '"10 mPa"' in text and "millipascal" in text and "Pa kPa MPa GPa bar mbar psi ksi barg psig" in text
    assert 'Suggestion (not applied automatically): "10 MPa" (1e7 Pa; as written 0.01 Pa)' in text
    d = err.as_dict()
    assert set(d) == {"code", "severity", "path", "message", "fix", "suggestions", "acknowledged"}
    assert d["severity"] == "error" and d["acknowledged"] is None
    assert str(convert("12 ppm/degC", "linear_expansion_coefficient").error).endswith(
        'Fix (keeps the value): "12 ppm/K"')
    err = convert("200000", "youngs_modulus", path="materials.steel.youngs_modulus").error
    assert str(err).startswith("error E-UNIT-MISSING at materials.steel.youngs_modulus\n  200000 has no unit.")


def test_number_grammar():
    for text in (".5 mm", "5. mm", "1,5 mm", "1 000 mm", "mm", "", "five mm", "5 mm extra"):
        assert convert(text, "length").error.code == "E-UNIT-UNKNOWN", text
    assert "leading digit" in convert(".5 mm", "length").error.message
    assert q("+5 mm", "length") == 0.005 and q("1E3 mm", "length") == 1.0 and q("-0 mm", "length") == 0.0


def test_quantity_lookup():
    with pytest.raises(UnitError) as info:
        units.quantity("E")
    assert info.value.code == "E-KEY-UNKNOWN" and "youngs_modulus" in str(info.value)
    msg = _raised(lambda: units.quantity("conductivity")).message
    assert "thermal_conductivity" in msg and "electrical_conductivity" in msg
    assert "vapor_pressure" in _raised(lambda: units.quantity("vapour_pressure")).message
    assert "youngs_modulus" in _raised(lambda: units.quantity("young_modulus")).message
    qo = units.quantity("youngs_modulus")
    assert (qo.unit, qo.kind, dict(qo.dimension), qo.bare) == ("Pa", "ordinary", {"M": 1, "L": -1, "T": -2}, False)
    assert units.quantity("poisson_ratio").bare and units.quantity("stress_xy").base == "stress"
    with pytest.raises(TypeError):
        units.quantity(None)


def test_bands():
    def codes(text, name):
        return [d.code for d in convert(text, name).diagnostics]
    assert codes("1.2e-5 ppm/K", "linear_expansion_coefficient") == ["W-MAGNITUDE"]     # double conversion
    assert codes("0.00393 ppm/K", "resistivity_temperature_coefficient") == ["W-MAGNITUDE"]
    assert codes("1.8e-4 ppm/K", "thermo_optic_coefficient") == ["W-MAGNITUDE"]
    assert codes("12 1/K", "linear_expansion_coefficient") == ["W-MAGNITUDE"]
    assert codes("0 1/K", "linear_expansion_coefficient") == []                         # exact zero is exempt
    assert codes("12 ppm/K", "linear_expansion_coefficient") == []
    assert codes("0.4 %", "relative_humidity") == ["W-MAGNITUDE"] and codes("0 %", "relative_humidity") == []
    assert codes(0.004, "relative_humidity") == [] and codes("40 %", "relative_humidity") == []
    assert codes(-0.1, "poisson_ratio") == ["W-MAGNITUDE"]
    assert codes("0 S/m", "electrical_conductivity") == []
    err = convert("1.2e-5 ppm/K", "linear_expansion_coefficient").diagnostics[0]
    assert "1/K written with ppm/K" in err.message and err.suggestions[0].value == "1.2e-5 1/K"
    assert convert("0.4 %", "relative_humidity").diagnostics[0].suggestions[0].value == 0.4


def test_gauge_pressure_near_atmospheric_warns():
    for text in ("1 bar", "100 kPa", "0.1 MPa", "14.5 psi", "101325 Pa", "14.7 psi"):
        assert [d.code for d in convert(text, "gauge_pressure").diagnostics] == ["W-GAUGE-ATMOSPHERIC"], text
    assert convert("10 MPa", "gauge_pressure").diagnostics == ()
    assert convert("1 bar", "absolute_pressure").diagnostics == ()


def test_q_array_forms_and_errors():
    with pytest.raises(UnitError) as info:
        q_array({"unit": "nm", "values": [1], "scale": 2}, "length")
    assert info.value.code == "E-KEY-UNKNOWN"
    with pytest.raises(UnitError) as info:
        q_array({"unit": "1", "values": [0.3]}, "poisson_ratio")
    assert info.value.code == "E-UNIT-NOT-ACCEPTED"
    with pytest.raises(UnitError) as info:
        q_array({"unit": "mPa", "values": [1, 2]}, "gauge_pressure")
    assert info.value.code == "E-UNIT-NOT-ACCEPTED" and info.value.diagnostic.path == "unit"
    assert info.value.diagnostic.suggestions[0].value == "MPa"
    with pytest.raises(UnitError) as info:
        q_array({"unit": "GPa", "values": [200, -1]}, "youngs_modulus", path="materials.x.youngs_modulus")
    assert info.value.code == "E-DOMAIN" and info.value.diagnostic.path == "materials.x.youngs_modulus.values[1]"
    assert q_array({"unit": "\u00b5m", "values": [1]}, "length") == [1e-06]
    with pytest.warns(UnitWarning):
        assert q_array({"unit": "Pa", "values": [210000]}, "youngs_modulus") == [210000.0]


def test_length_to_pm_grid():
    g = length_to_pm(100, "mm")
    assert g.picometres == 100 * 10 ** 9 and g.diagnostics == () and g.metres == 0.1 == float("0.1")
    assert length_to_pm("100", "mm").picometres == g.picometres
    assert length_to_pm(220, "nm").picometres == length_to_pm("0.22 um").picometres == 220_000
    assert length_to_pm(1, "in").picometres == 25_400_000_000 and length_to_pm(1, "mil").picometres == 25_400_000
    assert length_to_pm(1, "Angstrom").picometres == 100 and length_to_pm("1 km").picometres == 10 ** 15
    assert length_to_pm("0.0005 nm").picometres == 0 and length_to_pm("0.0015 nm").picometres == 2   # half to even
    assert length_to_pm("0.0025 nm").picometres == 2 and length_to_pm("-0.0015 nm").picometres == -2
    w = length_to_pm("0.0015 nm").diagnostics[0]
    assert w.code == "W-PM-ROUNDING" and "1.5 pm" in w.message and "2 pm" in w.message and "0.5 pm" in w.message
    i = length_to_pm(0.30000000000000004, "nm").diagnostics[0]
    assert i.code == "I-PM-ROUNDING" and length_to_pm(0.30000000000000004, "nm").picometres == 300
    assert length_to_pm(5, "km").error.code == "E-UNIT-NOT-ACCEPTED"       # km is not a length_unit
    assert length_to_pm(5).error.code == "E-UNIT-MISSING"
    assert length_to_pm("5 GPa").error.code == "E-UNIT-DIMENSION"
    assert units.pm_to_m(100_000_000_000) == 0.1 and units.pm_to_m(-1) == -1e-12


def test_format_round_trips():
    assert units.format(2e11, "youngs_modulus", "GPa") == "200 GPa"
    assert units.format(298.15, "temperature", "degC") == "25 degC"
    assert units.format(1.55e-06, "vacuum_wavelength", "nm") == "1550 nm"
    assert units.format(0.3, "poisson_ratio") == "0.3" and units.format(0.4, "relative_humidity", "%") == "40 %"
    for value, name, unit in ((0.1 + 0.2, "length", "mm"), (1 / 3, "length", "in"), (math.pi / 7, "rotation", "deg"),
                              (2.7e-5, "linear_expansion_coefficient", "ppm/K"), (310.0, "temperature", "degC")):
        assert q(units.format(value, name, unit), name) == value, (value, unit)
    with pytest.raises(UnitError):
        units.format(1.0, "youngs_modulus", "mPa")


def test_registry_files_are_package_data():
    for name in ("quantities.json", "unit_tables.json"):
        data = resources.files("physmat").joinpath(name).read_bytes()
        assert data.endswith(b"\n") and b"\r\n" not in data
    assert tables()["format"] == "physmat.unit_tables/v1" and registry()["format"] == "physmat.quantities/v1"


def test_main_check_entry_point(capsys):
    assert units._main(["--check", "youngs_modulus"]) == 0
    assert "youngs_modulus" in capsys.readouterr().out


# ---- review follow-ups: menus pinned to the design, forms, numbers, formatting ------------------------------------

L_MENU = ("pm", "nm", "Angstrom", "um", "mm", "cm", "m", "km", "in", "mil")
TIME = ("fs", "ps", "ns", "us", "ms", "s", "min", "h")
HZ = ("Hz", "kHz", "MHz", "GHz", "THz")
MODULUS = ("Pa", "kPa", "MPa", "GPa", "psi", "ksi")   # no Mpsi: founder decision 2026-11-09
STRESS = ("Pa", "kPa", "MPa", "GPa", "psi", "ksi")
PER_K = ("1/K", "ppm/K")
ENERGY_EV = ("meV", "eV")
W_M3 = ("W/m^3", "W/cm^3", "W/mm^3", "W/um^3", "mW/um^3")
W_M = ("W/m", "W/mm", "mW/mm", "mW/um")
POWER = ("nW", "uW", "mW", "W", "kW")
SIGMA = ("S/m", "kS/m", "MS/m", "S/cm")
RHO = ("Ohm m", "Ohm cm", "mOhm cm", "uOhm cm", "nOhm m")
BARE = ("1",)


def _menus(names: str, menu: tuple) -> dict:
    return {n: menu for n in names.split()}


# The starter registry of design 4.8, written from its tables (not read from quantities.json).
DESIGN_MENUS = {
    **_menus("length position depth sheet_thickness element_size refinement_distance expected_extent perimeter "
             "line_length beam_waist_radius mode_field_diameter bend_radius pml_thickness", L_MENU),
    **_menus("element_growth_rate circle_segment_count subdivision_count layer_division_count emissivity "
             "relative_permittivity loss_tangent relative_permeability huray_surface_ratio poisson_ratio "
             "refractive_index effective_index group_index target_effective_index high_frequency_relative_permittivity "
             "drude_strength overlap_threshold mode_tracking_threshold degeneracy_tolerance pml_strength pml_order "
             "pml_minimum_physical_fraction residual_resistivity_ratio relative_tolerance relaxation_factor "
             "coverage_factor mode_count iteration_limit iteration_count element_count_limit mode_index sweep_index",
             BARE),
    "minimum_angle": ("deg", "rad"), **_menus("rotation incidence_angle", ("deg", "rad", "mrad", "urad")),
    **_menus("area meridional_area", ("nm^2", "um^2", "mm^2", "cm^2", "m^2")),
    "volume": ("um^3", "mm^3", "cm^3", "m^3"),
    "temperature": ("K", "mK", "degC"),
    **_menus("temperature_difference temperature_rise temperature_change temperature_tolerance", ("K", "mK")),
    "temperature_gradient": ("K/m", "K/mm", "K/um"),
    "thermal_conductivity": ("W/(m K)", "mW/(m K)", "W/(cm K)"),
    "mass_density": ("kg/m^3", "g/cm^3"),
    "specific_heat_capacity": ("J/(kg K)", "kJ/(kg K)", "J/(g K)"),
    "volumetric_heat_capacity": ("J/(m^3 K)", "MJ/(m^3 K)", "J/(cm^3 K)"),
    **_menus("heat_source_density joule_power_density", W_M3),
    **_menus("heat_rate joule_power", POWER),
    **_menus("heat_rate_per_depth joule_power_per_depth heat_rate_per_depth_tolerance", W_M),
    "heat_flux": ("W/m^2", "kW/m^2", "W/cm^2", "W/mm^2", "mW/mm^2"),
    **_menus("heat_transfer_coefficient thermal_contact_conductance", ("W/(m^2 K)", "kW/(m^2 K)", "W/(cm^2 K)")),
    **_menus("time time_step duration output_times", TIME),
    "electric_potential": ("uV", "mV", "V", "kV"), "electric_potential_tolerance": ("uV", "mV", "V"),
    **_menus("electrical_conductivity reference_conductivity", SIGMA),
    **_menus("electrical_resistivity reference_resistivity", RHO),
    **_menus("resistivity_temperature_coefficient conductivity_temperature_coefficient volumetric_expansion_coefficient "
             "isobaric_expansion_coefficient thermo_optic_coefficient", PER_K),
    **_menus("current axial_current", ("uA", "mA", "A", "kA")),
    "current_per_depth": ("A/m", "A/mm", "mA/mm"), "sheet_current_density": ("A/m", "A/mm"),
    "current_density": ("A/m^2", "A/mm^2", "A/cm^2", "A/um^2", "mA/um^2"),
    "electric_field": ("V/m", "V/mm", "V/um", "kV/mm", "kV/cm"),
    "resistance": ("nOhm", "uOhm", "mOhm", "Ohm", "kOhm"),
    **_menus("characteristic_impedance reference_impedance reactance", ("mOhm", "Ohm", "kOhm")),
    "free_charge_density": ("C/m^3", "C/cm^3"),
    "capacitance_per_length": ("pF/m", "nF/m", "pF/cm", "pF/mm"),
    "inductance_per_length": ("nH/m", "uH/m", "nH/mm", "nH/cm"),
    "resistance_per_length": ("Ohm/m", "mOhm/mm", "Ohm/mm", "Ohm/cm"),
    "conductance_per_length": ("S/m", "mS/m", "uS/m"),
    **_menus("frequency target_frequency reference_frequency lower_corner_frequency upper_corner_frequency", HZ),
    **_menus("huray_sphere_radius rms_roughness", ("nm", "um")),
    **_menus("youngs_modulus shear_modulus bulk_modulus", MODULUS),
    "elasticity_tensor": ("GPa", "MPa", "Pa"),
    **_menus("linear_expansion_coefficient mean_linear_expansion_coefficient", ("1/K", "ppm/K", "um/(m K)")),
    "displacement": ("pm", "nm", "um", "mm", "m", "in", "mil"),
    "gauge_pressure": ("Pa", "kPa", "MPa", "GPa", "bar", "mbar", "psi", "ksi", "barg", "psig"),
    **_menus("traction stress von_mises_stress", STRESS),
    "body_force_density": ("N/m^3", "kN/m^3", "N/mm^3"), "gravitational_acceleration": ("m/s^2",),
    **_menus("strain elastic_strain thermal_strain engineering_shear_strain_xy", ("1", "ppm")),
    **_menus("interface_normal_stiffness interface_tangential_stiffness", ("Pa/m", "MPa/mm", "GPa/mm")),
    **_menus("force reaction_force bond_force normal_force tangential_force force_tolerance", ("mN", "N", "kN")),
    "outward_normal": BARE,
    **_menus("moment bending_moment torsional_moment moment_tolerance", ("N mm", "N m")),
    **_menus("centroid moment_origin", L_MENU),
    **_menus("force_per_depth reaction_force_per_depth", ("N/m", "N/mm", "kN/m")),
    "velocity": ("mm/s", "m/s"), "acceleration": ("mm/s^2", "m/s^2"),
    **_menus("kinetic_energy dissipated_energy external_work", ("mJ", "J", "kJ")),
    "strain_energy": ("mJ", "J", "kJ"), "strain_energy_per_depth": ("J/m", "mJ/mm"),
    "vacuum_wavelength": ("nm", "um", "m"), "air_wavelength": ("nm", "um"),
    **_menus("photon_energy plasma_energy damping_energy resonance_energy", ENERGY_EV),
    "vacuum_wavenumber": ("1/cm", "1/m"), "vacuum_angular_wavenumber": ("rad/m", "rad/um"),
    "propagation_loss": ("dB/m", "dB/cm", "dB/mm"), "bend_loss": ("dB/(90 deg)", "dB/(180 deg)"),
    "mass_proportional_damping_coefficient": ("1/s",), "stiffness_proportional_damping_coefficient": ("s",),
    "phase_shift": ("rad", "deg", "mrad"),
    **_menus("confinement_factor overlap coupling_efficiency te_polarization_fraction relative_humidity", ("1", "%")),
    "co2_mole_fraction": ("1", "ppm", "%"),
    "absolute_pressure": ("Pa", "kPa", "hPa", "bar", "mbar", "atm", "bara", "psia"),
    "vapor_pressure": ("Pa", "kPa", "hPa"),
}
# Reviewed additions: the canonical unit, put on the menus where 4.8 leaves it out, so that R11
# (each canonical unit is on its menu) holds. Recorded in docs/packages/physmat/units.md.
CANONICAL_ADDED = {"capacitance_per_length": "F/m", "inductance_per_length": "H/m", "huray_sphere_radius": "m",
                   "rms_roughness": "m", "air_wavelength": "m", "photon_energy": "J", "plasma_energy": "J",
                   "damping_energy": "J", "resonance_energy": "J"}
# Output rows of 4.8 with no menu ("—"): the canonical unit only.
OUTPUT_ONLY = {"mass_normalized_displacement": "1/kg^(1/2)", "node_coordinates": "m", "stored_heat": "J", "stored_heat_per_depth": "J/m", "heat_storage_rate": "W",
               "heat_storage_rate_per_depth": "W/m", "contact_heat_rate": "W", "radiative_heat_rate": "W", "natural_convective_heat_rate": "W", "natural_convective_heat_rate_per_depth": "W/m", "enclosure_radiative_heat_rate_per_depth": "W/m",
               "enclosure_radiative_heat_rate": "W",
               "radiative_heat_rate_per_depth": "W/m", "thermal_energy_functional": "J K",
               "thermal_energy_functional_per_depth": "J K/m", "thermal_diffusivity": "m^2/s",
               "conductance_per_depth": "S/m", "permittivity": "F/m", "charge": "C", "charge_per_depth": "C/m",
               "capacitance_per_depth": "F/m", "stored_energy": "J", "stored_energy_per_depth": "J/m",
               "scattering_parameter": "1", "skin_depth": "m", "phase_shift_per_depth": "rad/m",
               "pi_phase_shift_power": "W", "mode_power": "W", "effective_area": "m^2", "magnetic_field": "A/m",
               "resonant_frequency": "Hz", "quality_factor": "1", "wavenumber_squared": "1/m^2",
               "relative_residual": "1", "relative_conservation_residual": "1", "largest_gross_heat_rate": "W",
               "transferred_power": "W",
               "transferred_power_per_depth": "W/m", "wall_time": "s",
               **{f"{w}_heat_rate{d}": "W" + d.replace("_per_depth", "/m")
                  for w in ("applied", "reaction", "residual", "convective", "prescribed") for d in ("", "_per_depth")}}


# Phase-2 registry additions (spec section 6, R-7..R-22), written from the spec's table, not read
# from quantities.json: inputs with their menus, and output-only entries with their canonical unit.
PHASE2_MENUS = {
    "constant": BARE, "strength": BARE, "resonance_wavelength": ("nm", "um", "m"),
    "resonance_wavelength_squared": ("nm^2", "um^2", "m^2"), "effective_index_threshold": BARE,
    "bend_origin": L_MENU, "search_mode_count": BARE, "mode_tracking_margin_threshold": BARE,
    "cluster_span_tolerance": BARE, "cluster_gap_threshold": BARE,
}
PHASE2_OUTPUT_ONLY = {
    **{f"{base}{d}": unit + d.replace("_per_depth", "/m")
       for base, unit in (("heat_rate_imbalance", "W"), ("current_imbalance", "A"), ("electric_power_imbalance", "W"),
                          ("force_imbalance", "N"), ("reaction_current", "A"), ("prescribed_current", "A"),
                          ("residual_current", "A"), ("electric_power", "W"), ("applied_force", "N"),
                          ("applied_body_force", "N"), ("applied_traction_force", "N"),
                          ("thermal_equivalent_force", "N"), ("residual_force", "N"),
                          ("stiffness_energy_functional", "J"))
       for d in ("", "_per_depth")},
    "relative_electrical_conductivity_change": "1", "triangle_angle": "rad", "returned_mode_count": "1",
    "relative_residual_threshold": "1", "physical_l2_fraction": "1", "pml_l2_fraction": "1",
    "engineering_shear_elastic_strain_xy": "1", "engineering_shear_thermal_strain_xy": "1",
    "mode_field": "1", "electric_field_line_integral": "V", "mode_field_square_integral": "m^2",
    "field_overlap": "m^2", "unnormalized_electric_field": "1", "unnormalized_electric_field_line_integral": "m",
    "mass_normalized_electric_field": "1/m^(3/2)", "mass_normalized_electric_field_line_integral": "1/m^(1/2)",
}
# Phase-3 registry additions of landing L2 (galerkin step spec 4.1 and rule R(3); L2 commit 5), written
# from the commit's table, not read from quantities.json: inputs with their menus, and output-only entries
# with their canonical unit. The role words reference (electric_potential) and initial (time) add no base.
PHASE3_MENUS = {
    "design_velocity": L_MENU, "thickness": L_MENU, "angular_frequency": ("rad/s",), "curvature": ("1/m",),
    "decay_rate": ("1/s",), "displacement_gradient": BARE,
}
PHASE3_OUTPUT_ONLY = {"strain_energy_density": "J/m^3"}
# Phase-3 registry additions of landing L3 (galerkin step spec 4.1; L3 commit 9), written from the commit's
# table: the cavity inputs and the electrostatics outputs. effective_index (in DESIGN_MENUS),
# unnormalized_electric_field and unnormalized_electric_field_line_integral (in PHASE2_OUTPUT_ONLY) gain an api
# place there.
PHASE3_L3_MENUS = {"box_size": L_MENU, "lower_corner_position": L_MENU, "upper_corner_position": L_MENU,
                   "frequency_limit": HZ}
PHASE3_L3_OUTPUT_ONLY = {"electric_flux_density": "C/m^2", "applied_charge_per_depth": "C/m",
                         "reaction_charge_per_depth": "C/m", "residual_charge_per_depth": "C/m",
                         "free_charge_per_depth": "C/m"}
#: output entries that also have an api place (P3_L3_NAMES and P3_L3_CAVITY_API pin their places); their menu is
#: still checked. resonant_frequency and wavenumber_squared gain theirs in L3 commit 12b0.
OUTPUT_AND_API = ("membrane_force_per_width", "moment_per_width",   # also the section loads of galerkin.laminate_failure
                  "unnormalized_electric_field", "unnormalized_electric_field_line_integral", "resonant_frequency",
                  "wavenumber_squared", "magnetic_field",       # magnetic_field: the H column of a BHCurve table
                  "surface_charge_density",                     # also a boundary charge load of galerkin.piezoelectric
                  "plastic_strain",                             # also the history of galerkin.fatigue.coffin_manson_damage
                  "load_factor",                                # also the load history of galerkin.crack_growth
                  "electrode_potential",                        # also the applied potential of galerkin.electrochemistry
                  "pressure",                                   # also the boundary and initial pressures of galerkin.compressible_flow
                  "extensional_stiffness", "deflection",        # also the plate solution of galerkin.large_deflection
                  "strain_energy",                              # likewise
                  "applied_force",                              # also the loads of galerkin.plastic_locking
                  "equivalent_plastic_strain")                  # also the strain column of an explicit TabularHardening
# The registry addition of L3 commit 11d0 (spec rule R(3), map M3 Q18's first name): the fiber core and
# scattering cylinder radii.
PHASE3_L3_RADIUS_MENUS = {"radius": L_MENU}
# The registry addition of the single-point group index (results.group_index.wavelength_step), written from
# that commit's table.
GROUP_INDEX_MENUS = {"wavelength_step": ("pm", "nm", "um", "m")}
# The registry addition of the open-boundary search (physics.*.pml.pml_search_mode_count), a count.
PML_SEARCH_MENUS = {"pml_search_mode_count": ("1",)}
# The registry addition of axisymmetric electrostatics: the totals over the revolution of the nodal and free
# charges (the axisymmetric counterparts of PHASE3_L3_OUTPUT_ONLY's _per_depth charges).
AXISYMMETRIC_CHARGE_OUTPUT_ONLY = {"applied_charge": "C", "reaction_charge": "C", "residual_charge": "C",
                                   "free_charge": "C"}
# The registry addition of 2D magnetostatics (galerkin.magnetostatics): the out-of-plane vector potential (an
# input with the roles reference and prescribed), the flux density and the inductance matrices with their menus,
# and the stored energies, output only.
MAGNETOSTATICS_MENUS = {"magnetic_vector_potential": ("Wb/m",), "magnetic_flux_density": ("mT", "T"),
                        "inductance": ("nH", "uH", "mH", "H"), "inductance_per_depth": ("nH/m", "uH/m", "H/m")}
MAGNETOSTATICS_OUTPUT_ONLY = {"magnetic_energy": "J", "magnetic_energy_per_depth": "J/m"}
# The registry addition of 2D eddy currents: the complex series impedance per unit length Z' = R' - i omega L'.
EDDY_CURRENT_MENUS = {"impedance_per_length": ("Ohm/m", "mOhm/mm", "Ohm/mm")}
APPLIED_FIELD_MENUS = {"applied_magnetic_flux_density": ("mT", "T")}
# The capacitor of a document's circuit (em.transient_eddy2d): an input with its menu, also an output matrix.
CIRCUIT_MENUS = {"capacitance": ("pF", "nF", "uF", "F")}
CIRCUIT_OUTPUT_ONLY = {"element_current": "A", "element_electric_potential": "V", "element_electric_power": "W",
                       "node_electric_potential": "V", "numerical_dissipation": "J"}
# galerkin.core_loss: the loss densities (reference_ role for the three given ones), the exponents and the output gap.
# kW/m^3 is how the data sheets of ferrites write it (added 2026-12-23).
LOSS_DENSITIES = ("W/m^3", "kW/m^3", "W/cm^3")
CORE_LOSS_MENUS = {"core_loss_density": LOSS_DENSITIES, "hysteresis_loss_density": LOSS_DENSITIES,
                   "excess_loss_density": LOSS_DENSITIES, "frequency_exponent": ("1",),
                   "flux_density_exponent": ("1",)}
CORE_LOSS_OUTPUT_ONLY = {"classical_loss_density": "W/m^3", "periodicity_gap": "1",
                         "core_loss": "W", "core_loss_per_depth": "W/m"}      # the totals of simcase's core_loss block
# The registry addition of nonlinear magnetostatics: the B-H model inputs, the secant inductances and the
# coenergies, flux linkages and Newton records (output only).
NONLINEAR_MAGNETOSTATICS_MENUS = {"saturation_flux_density": ("mT", "T"), "initial_relative_permeability": ("1",),
                                  "secant_inductance": ("nH", "uH", "mH", "H"),
                                  "secant_inductance_per_depth": ("nH/m", "uH/m", "H/m")}
NONLINEAR_MAGNETOSTATICS_OUTPUT_ONLY = {"magnetic_coenergy": "J", "magnetic_coenergy_per_depth": "J/m",
                                        "flux_linkage": "Wb", "flux_linkage_per_depth": "Wb/m",
                                        "relative_update": "1", "line_search_fraction": "1"}
# The simcase natural convection input: the exponent n of h = h_ref (|dT| / dT_ref)^n (dimensionless, [0, 1]).
NATURAL_CONVECTION_MENUS = {"natural_convection_exponent": BARE}
# The registry addition of axisymmetric eddy currents: the coil impedance matrix Z = R - i omega L (output only).
AXISYMMETRIC_EDDY_OUTPUT_ONLY = {"impedance": "Ohm"}
# The registry addition of simcase's axisymmetric eddy-current documents: the turns of a stranded coil.
AXISYMMETRIC_EDDY_DOCUMENT_MENUS = {"turn_count": ("1",)}
# The registry addition of diodes and switches in circuits: the resistance of the blocking or open state.
CIRCUIT_SWITCHING_MENUS = {"blocking_resistance": ("Ohm", "kOhm")}
# The registry addition of galerkin.thermoviscous_acoustics: the bulk viscosity, and its powers and layer measures.
THERMOVISCOUS_MENUS = {"bulk_viscosity": ("Pa s",)}
THERMOVISCOUS_OUTPUT_ONLY = {"thermal_dissipation": "W", "thermal_dissipation_per_depth": "W/m",
                             "acoustic_input_power": "W", "acoustic_input_power_per_depth": "W/m",
                             "impedance_absorbed_power": "W", "impedance_absorbed_power_per_depth": "W/m",
                             "viscous_boundary_layer_thickness": "m", "thermal_boundary_layer_thickness": "m",
                             "boundary_layer_resolution": "1", "boundary_layer_end_resolution": "1",
                             "acoustic_volume_velocity": "m^3/s", "acoustic_volume_velocity_per_depth": "m^2/s",
                             "pressure_transfer_ratio": "1", "power_transmission_coefficient": "1",
                             "transmission_loss": "dB"}
# The registry addition of galerkin.porous_acoustics: the parameters of a porous absorber and the power lost in it.
POROUS_MENUS = {"airflow_resistivity": ("Pa s/m^2", "kPa s/m^2"), "tortuosity": BARE,
                "viscous_characteristic_length": ("um", "mm", "m"), "thermal_characteristic_length": ("um", "mm", "m"),
                "static_thermal_permeability": ("m^2",), "frame_mass_density": ("kg/m^3", "g/cm^3")}
POROUS_OUTPUT_ONLY = {"porous_dissipation": "W", "porous_dissipation_per_depth": "W/m",
                      "sound_absorption_coefficient": "1"}
# The registry addition of the moving frame of galerkin.porous_acoustics.
MOVING_FRAME_MENUS = {"frame_youngs_modulus": ("Pa", "kPa", "MPa"), "surface_mass_density": ("kg/m^2", "g/m^2")}
# The registry addition of one-third octave bands in simcase's acoustic documents.
ACOUSTIC_BAND_MENUS = {"frequencies_per_band": BARE}
# The registry addition of galerkin.lithium_ion: the cell inputs and the results with a menu of their own.
LITHIUM_ION_MENUS = {"particle_radius": ("nm", "um", "mm", "m"), "active_material_volume_fraction": BARE,
                     "bruggeman_exponent": BARE, "intercalation_rate_constant": ("A m^(5/2)/mol^(3/2)",),
                     "electrode_stoichiometry": BARE, "transference_number": BARE, "thermodynamic_factor": BARE,
                     "lower_voltage_cut_off": ("mV", "V"), "open_circuit_potential": ("mV", "V"),
                     "cell_voltage": ("mV", "V"), "interfacial_current_density": ("A/m^2", "mA/cm^2"),
                     "voltage_step_error_estimate": ("mV", "V"), "radial_voltage_error_estimate": ("mV", "V")}
LITHIUM_ION_OUTPUT_ONLY = {"discharged_capacity": "C/m^2", "usable_capacity": "C/m^2", "c_rate": "1",
                           "particle_surface_concentration": "mol/m^3", "particle_concentration": "mol/m^3",
                           "lithium_amount_per_area": "mol/m^2", "radial_concentration_error_estimate": "mol/m^3"}
MOVING_FRAME_OUTPUT_ONLY = {"frame_displacement": "m", "frame_dissipation": "W", "frame_dissipation_per_depth": "W/m"}
# The registry addition of galerkin.layered_acoustics.
LAYERED_MENUS = {"incidence_angle_limit": ("deg", "rad", "mrad", "urad"), "azimuth_angle": ("deg", "rad", "mrad", "urad"), "coincidence_frequency": ("Hz", "kHz")}
LAYERED_OUTPUT_ONLY = {"thomasson_sound_absorption_coefficient": "1"}
# The registry addition of galerkin.acoustics3d.solve_acoustic_sample_3d.
SAMPLE_OUTPUT_ONLY = {"equivalent_absorption_area": "m^2", "equivalent_scattering_area": "m^2"}
# The registry addition of galerkin.frame3d's plastic hinges: the capacities of a member (inputs) and the plastic
# rotations and largest normal force of a run (outputs).
FRAME_PLASTIC_MENUS = {"plastic_moment": ("N mm", "N m", "kN m"), "squash_load": ("N", "kN")}
FRAME_PLASTIC_OUTPUT_ONLY = {"plastic_rotation": "rad", "largest_normal_force": "N"}
# The registry addition of galerkin.perforated_plates and interior impedances.
PLATE_HOLE_MENUS = {"hole_diameter": ("um", "mm", "m"), "plate_thickness": ("um", "mm", "m"), "open_area_ratio": BARE,
                    "end_resistance_factor": BARE, "end_mass_factor": BARE, "perforation_constant": BARE, "hole_spacing": ("um", "mm", "m")}
PLATE_HOLE_OUTPUT_ONLY = {"interior_impedance_dissipation": "W", "interior_impedance_dissipation_per_depth": "W/m",
                          "interior_transfer_impedance": "Pa s/m", "hole_particle_velocity": "m/s",
                          "hole_particle_velocity_limit": "m/s"}
# The registry addition of galerkin.adaptive: the node limit and marking fraction of the adaptive loop, and the
# per-solve record and estimate it returns (output only).
ADAPTIVE_MENUS = {"node_count_limit": ("1",), "marking_fraction": ("1",)}
ADAPTIVE_OUTPUT_ONLY = {"relative_error_estimate": "1", "error_indicator_share": "1", "mesh_node_count": "1",
                        "degree_of_freedom_count": "1", "marked_element_count": "1", "mesh_wall_time": "s",
                        "solve_wall_time": "s", "estimate_wall_time": "s"}


# The registry addition of galerkin's 2D Coulomb friction contact (an api input and a result).
FRICTION_MENUS = {"friction_coefficient": ("1",)}


# The registry addition of galerkin.turbulent_heat (2026-12-23).
TURBULENT_HEAT_MENUS = {"turbulent_prandtl_number": ("1",)}


# The registry addition of galerkin's Garofalo creep law (material constants).
CREEP_MENUS = {"creep_coefficient": ("1/s",), "creep_stress_scale": ("1/Pa", "1/MPa"),
               "creep_stress_exponent": ("1",), "activation_energy": ("J/mol", "kJ/mol")}


# The registry addition of galerkin.plasticity3d: the J2 yield stress and the linear hardening moduli (material constants).
PLASTICITY_MENUS = {name: ("Pa", "kPa", "MPa", "GPa", "psi", "ksi")
                    for name in ("yield_stress", "isotropic_hardening_modulus", "kinematic_hardening_modulus")}
# The registry addition of simcase's mechanics.plasticity3d documents: the plastic state it saves (outputs).
PLASTICITY_DOCUMENT_OUTPUT_ONLY = {"plastic_strain": "1", "equivalent_plastic_strain": "1", "back_stress": "Pa"}
# and the load factors of its path (a document key)
PLASTICITY_DOCUMENT_MENUS = {"load_path_factor": ("1",)}
# The registry addition of simcase's mechanics.hyperelasticity3d documents: its finite-strain outputs and the number
# of load steps (a document key).
HYPERELASTICITY_DOCUMENT_OUTPUT_ONLY = {"deformation_gradient": "1", "volume_ratio": "1",
                                        "first_piola_kirchhoff_stress": "Pa", "second_piola_kirchhoff_stress": "Pa"}
HYPERELASTICITY_DOCUMENT_MENUS = {"load_step_count": ("1",)}
# The registry addition of galerkin.hyperelasticity3d's compressible Mooney-Rivlin model (an api input).
HYPERELASTIC_MODEL_MENUS = {"c01_fraction": ("1",)}
# The registry additions of galerkin.fatigue (api inputs of the Basquin and Coffin-Manson damage sums).
# The registry additions of galerkin.rans (api inputs; the working variable is also a result).
RANS_MENUS = {"spalart_allmaras_working_variable": ("m^2/s",), "spalart_allmaras_source": ("m^2/s^2",),
              # galerkin.rans_sst: k and omega (api, result), and the solved unknown omega^(-1/2) (a result)
              "turbulent_kinetic_energy": ("m^2/s^2",), "specific_dissipation_rate": ("1/s",)}
RANS_OUTPUT_ONLY = {"inverse_root_dissipation_rate": "s^(1/2)"}
# The registry addition of galerkin.rotating_machine (an api input and a result).
ROTATING_MACHINE_MENUS = {"rotor_angle": ("deg", "rad"),
                          # simcase's rotating_machine2d kind: the rotor torque and the induced winding voltage (results)
                          "torque": ("N mm", "N m"), "induced_voltage": ("mV", "V")}
# The registry additions of galerkin.level_set (api inputs; the level set is also a result, with an initial_ role).
LEVEL_SET_MENUS = {"level_set": ("mm", "m"), "surface_tension": ("mN/m", "N/m"), "advection_velocity": ("mm/s", "m/s")}
# The registry additions of galerkin.particle_tracing (api inputs).
PARTICLE_MENUS = {"particle_charge": ("C",), "particle_mass": ("kg",), "particle_diameter": L_MENU,
                  "particle_density": ("kg/m^3", "g/cm^3")}
PARTICLE_OUTPUT_ONLY = {"particle_speed": "m/s", "step_rotation": "rad", "step_velocity_change": "m/s",
                        "steps_per_relaxation_time": "1", "particle_reynolds_number": "1"}  # simcase's tracing documents
# The registry additions of galerkin.ray_tracing (ray_direction and path_length are also results).
RAY_MENUS = {"ray_direction": BARE, "step_length": L_MENU, "path_length": L_MENU}
RAY_OUTPUT_ONLY = {"optical_path_length": "m", "path_position": "m"}
# galerkin.level_set's Navier slip and Marangoni options (api inputs).
WETTING_MARANGONI_MENUS = {"navier_slip": ("nm", "um", "mm", "m"), "contact_angle": ("deg", "rad"),
                           "surface_tension_temperature_derivative": ("mN/(m K)", "N/(m K)")}
# The registry additions of galerkin.electrochemistry (api inputs; concentration is also a result, with initial_,
# prescribed_ and reference_ roles; species_flux has the inward_ direction) and its output species_rate_per_depth.
# simcase's electrochemistry2d kind adds a second unit to concentration (mmol/cm^3, which is mol/L), the diffusion
# coefficient, the species flux and the interfacial area.
ELECTROCHEMISTRY_MENUS = {"concentration": ("mol/m^3", "mmol/cm^3"), "diffusion_coefficient": ("cm^2/s", "m^2/s"),
                          "species_flux": ("mol/(m^2 s)", "mol/(cm^2 s)"), "species_source_density": ("mol/(m^3 s)",),
                          "exchange_current_density": ("A/m^2", "mA/cm^2", "A/cm^2"),
                          "anodic_transfer_coefficient": ("1",), "cathodic_transfer_coefficient": ("1",),
                          "charge_number": ("1",), "equilibrium_potential": ("mV", "V"),
                          # porous electrodes
                          "porosity": ("1",), "effective_transport_factor": ("1",),
                          "specific_interfacial_area": ("1/m", "1/cm"), "current_source_density": ("A/m^3",)}
ELECTROCHEMISTRY_OUTPUT_ONLY = {"species_rate_per_depth": "mol/(m s)", "faradaic_current_per_depth": "A/m",
                                "cell_peclet_number": "1", "rounding_floor_excess": "1"}
# The registry additions of simcase's electrochemistry2d kind: the document inputs of an electrode reaction and the
# overpotential and balance results.
ELECTROCHEMISTRY_DOCUMENT_MENUS = {"stoichiometric_number": ("1",), "reaction_order": ("1",),
                                   "electron_number": ("1",), "overpotential": ("mV", "V"),
                                   "electrode_potential": ("mV", "V")}
# The registry additions of simcase's flow.navier_stokes2d: the Reynolds number of a pipe or channel (results).
DUCT_FLOW_MENUS = {"hydraulic_diameter": ("um", "mm", "cm", "m", "in"), "reynolds_number": ("1",)}
ELECTROCHEMISTRY_DOCUMENT_OUTPUT_ONLY = {"relative_charge_balance": "1", "relative_species_balance": "1"}
# The registry additions of galerkin.moisture3d (api inputs; the concentration is also a result, with a saturated_
# role) and its outputs (inward_moisture_mass_rate has the inward_ direction).
MOISTURE_MENUS = {"moisture_concentration": ("kg/m^3",), "hygroscopic_expansion_coefficient": ("m^3/kg",)}
# The orthotropic record of simcase's plates, shells and 3D solids (document): its ratios may exceed 0.5.
ORTHOTROPIC_DOCUMENT_MENUS = {"orthotropic_poisson_ratio": ("1",)}
MOISTURE_OUTPUT_ONLY = {"moisture_mass": "kg", "exposure_mass": "kg", "moisture_mass_rate": "kg/s"}
# The registry addition of refsol.reacting_species (api input of its first-order closed forms).
REACTING_SPECIES_MENUS = {"first_order_rate_constant": ("1/s", "1/min"),
                          # galerkin.species_transport (api inputs; concentration gains the bulk_ role)
                          "mass_transfer_coefficient": ("m/s", "cm/s", "mm/s"), "reaction_enthalpy": ("J/mol", "kJ/mol"),
                          "concentration_tolerance": ("mol/m^3", "mmol/cm^3"),
                          # its time-step bound and the times no step crosses (api inputs; time menus)
                          "time_step_limit": ("fs", "ps", "ns", "us", "ms", "s", "min", "h"),
                          "breakpoint_times": ("fs", "ps", "ns", "us", "ms", "s", "min", "h"),
                          # simcase's species.transport2d: one rate-constant quantity per total order and place
                          "zeroth_order_rate_constant": ("mol/(m^3 s)", "mmol/(cm^3 s)"),
                          "second_order_rate_constant": ("m^3/(mol s)", "cm^3/(mol s)"),
                          "third_order_rate_constant": ("m^6/(mol^2 s)", "cm^6/(mol^2 s)"),
                          "surface_zeroth_order_rate_constant": ("mol/(m^2 s)", "mol/(cm^2 s)"),
                          "surface_first_order_rate_constant": ("m/s", "cm/s"),
                          "surface_second_order_rate_constant": ("m^4/(mol s)", "cm^4/(mol s)"),
                          "surface_third_order_rate_constant": ("m^7/(mol^2 s)", "cm^7/(mol^2 s)")}
# simcase's species.transport2d saves each reaction's rate per unit volume (output only).
REACTING_SPECIES_OUTPUT_ONLY = {"reaction_rate_density": "mol/(m^3 s)",
                                # galerkin.species_transport's count of steps the time-data probe cut
                                "probe_cut_steps": "1"}
# The registry additions of galerkin.compressible_flow (api inputs; pressure and mass_density gain the initial_ role).
# total_pressure takes the menu of pressure (simcase's flow.compressible2d review).
COMPRESSIBLE_FLOW_MENUS = {"heat_capacity_ratio": ("1",), "specific_gas_constant": ("J/(kg K)", "kJ/(kg K)"),
                           "total_pressure": ("Pa", "kPa", "MPa", "bar", "psi"), "total_temperature": ("K", "mK", "degC"),
                           "end_time": ("us", "ms", "s"), "courant_number": ("1",), "translation": ("mm", "m"),
                           "sutherland_temperature": ("K",), "prandtl_number": ("1",), "mass_flux": ("kg/(m^2 s)",)}
# simcase's flow.compressible2d: the direction of a subsonic inflow and the two limits of a run (document places).
COMPRESSIBLE_FLOW_DOCUMENT_MENUS = {"flow_direction": ("1",), "maximum_cell_steps": ("1",), "maximum_steps": ("1",)}
# simcase's flow.compressible2d saves the Mach number and the density residual, and sums the boundary impulse
# (output only).
COMPRESSIBLE_FLOW_OUTPUT_ONLY = {"mach_number": "1", "density_residual": "kg/(m^3 s)",
                                 "boundary_impulse_per_depth": "N s/m", "step_time": "s", "step_signal_speed": "m/s", "boundary_pressure_integral_per_depth": "N/m",
                                 "boundary_mass_flow_per_depth": "kg/(s m)", "boundary_force_per_depth": "N/m",
                                 "boundary_impulse": "N s", "boundary_mass_flow": "kg/s", "boundary_force": "N",
                                 "boundary_pressure_integral": "N"}
# The registry additions of galerkin.response_spectrum3d (api inputs of a design spectrum and its missing-mass term).
RESPONSE_SPECTRUM_MENUS = {"period": ("s", "ms"), "spectral_acceleration": ("mm/s^2", "m/s^2"),
                           "spectral_displacement": ("um", "mm", "m", "in"),
                           "zero_period_acceleration": ("mm/s^2", "m/s^2")}
FATIGUE_MENUS = {"fatigue_strength_coefficient": ("Pa", "kPa", "MPa", "GPa", "psi", "ksi"),
                 "fatigue_strength_exponent": ("1",), "fatigue_ductility_coefficient": ("1",),
                 "fatigue_ductility_exponent": ("1",),
                 "ultimate_tensile_strength": ("Pa", "kPa", "MPa", "GPa", "psi", "ksi")}
# The registry addition of physmat's hyperelastic constants (OgdenConstants.uniaxial_nominal_stress): an api input.
NONLINEAR_MATERIAL_MENUS = {"stretch": ("1",)}
#: the Ogden terms of simcase's mechanics.hyperelasticity3d model key
HYPERELASTIC_DOCUMENT_MENUS = {"ogden_relative_weight": ("1",), "ogden_exponent": ("1",)}
# The registry addition of simcase's mechanics.contact3d documents: the contact outputs and the normal of a rigid
# plane (a document key); gap gains the result place.
CONTACT_DOCUMENT_OUTPUT_ONLY = {"contact_pressure": "Pa", "contact_force": "N", "contact_area": "m^2"}
CONTACT_DOCUMENT_MENUS = {"normal_direction": ("1",)}
#: the outputs of simcase's mechanics.contact2d documents: the nodal contact force per depth and the friction fields
CONTACT2D_DOCUMENT_OUTPUT_ONLY = {"contact_force_per_depth": "N/m", "tangential_traction": "Pa", "slip": "m",
                                  "slip_increment": "m"}
# The registry addition of simcase's mechanics.plate2d and mechanics.shell3d documents: a laminated shell's material
# axis (a document direction); thickness, radius and shear_correction_factor gain the document place.
SHELL_DOCUMENT_MENUS = {"material_axis": ("1",)}
# The registry addition of simcase's mechanics.finite_strain_plasticity3d documents: the plastic metric Cp^-1 they
# save (a result).
FINITE_PLASTICITY_DOCUMENT_MENUS = {"inverse_plastic_right_cauchy_green": ("1",)}
# The registry addition of simcase's mechanics.frame_large_displacement3d documents: the end forces and moments of
# each member per state, and the load factor of each critical point (results).
FRAME_LARGE_DISPLACEMENT_MENUS = {"end_force": ("mN", "N", "kN"), "end_moment": ("N mm", "N m"),
                                  "critical_point_load_factor": ("1",),
                                  "critical_point_displacement": ("pm", "nm", "um", "mm", "m", "in", "mil"),
                                  "negative_eigenvalue_count": ("1",)}
#: galerkin.thin_film: the inputs of a liquid or gas film, and its outputs
THIN_FILM_MENUS = {**dict.fromkeys(("pressure", "cavitation_pressure"), ("Pa", "kPa", "MPa", "bar", "psi")), "film_fraction": ("1",), "film_gap_rate": ("m/s",), "accommodation_coefficient": ("1",),
                   "mean_free_path": ("pm", "nm", "Angstrom", "um", "mm", "cm", "m", "km", "in", "mil")}
THIN_FILM_OUTPUT_ONLY = {"film_friction_force": "N", "film_stiffness": "N/m", "film_damping_coefficient": "N s/m",
                         "sommerfeld_number": "1"}
#: simcase's flow.thin_film2d documents: the journal's clearance and eccentricity, the gradient of a linear gap and the attitude angle
THIN_FILM_DOCUMENT_MENUS = {"radial_clearance": L_MENU, "eccentricity_ratio": ("1",), "gap_gradient": ("1",), "attitude_angle": ("deg", "rad")}
#: galerkin.elastohydrodynamic: the inputs of a lubricated line contact, and its outputs
EHL_MENUS = {"reduced_radius": L_MENU, "inlet_length": L_MENU, "pressure_viscosity_coefficient": ("1/Pa",),
             "temperature_viscosity_coefficient": ("1/K",)}   # the last for the heat
#: the registry additions of simcase's mechanics.elastohydrodynamic_contact documents
EHL_DOCUMENT_MENUS = {"radius_of_curvature": L_MENU, "kinematic_viscosity": ("m^2/s", "mm^2/s"), "contact_load": ("mN", "N", "kN"),
                      "grid_node_count": ("1",)}
EHL_DOCUMENT_OUTPUT_ONLY = {"film_parameter": "1", "film_friction_coefficient": "1", "slide_to_roll_ratio": "1",
                            "surface_temperature_rise": "K", "column_position": "m", "layer_position": "1"}
EHL_OUTPUT_ONLY = {"hertz_pressure": "Pa", "film_friction_force_per_depth": "N/m"}
# The registry additions of galerkin's Chaboche and Drucker-Prager solvers: the hardening constants of the first, the
# angles and cohesion of the second (all api, material properties of
# simcase's mechanics.plasticity3d, and echoed in its results).
# The registry addition of galerkin.participating_radiation.
PARTICIPATING_RADIATION_MENUS = {"absorption_coefficient": ("1/m", "1/cm"), "scattering_coefficient": ("1/m", "1/cm"),
                                 "radiative_heat_source_density": ("W/m^3", "W/cm^3", "W/mm^3"),
                                 "polar_direction_count": ("1",), "azimuthal_direction_count": ("1",)}
PARTICIPATING_RADIATION_OUTPUT_ONLY = {"incident_radiation": "W/m^2", "radiative_heat_flux": "W/m^2",
                                       "wall_radiative_heat_rate_per_depth": "W/m"}
# The registry addition of galerkin.laminate_failure: the strengths of a ply and the shape parameters of the
# Tsai-Wu and Puck criteria.
LAMINATE_FAILURE_MENUS = {
    **{name: ("Pa", "kPa", "MPa", "GPa", "psi", "ksi") for name in (
        "longitudinal_tensile_strength", "longitudinal_compressive_strength", "transverse_tensile_strength",
        "transverse_compressive_strength", "in_plane_shear_strength", "transverse_shear_strength")},
    "tsai_wu_interaction": ("1",), "shear_inclination_tension": ("1",), "shear_inclination_compression": ("1",),
    "matrix_stiffness_retention": ("1",), "fiber_stiffness_retention": ("1",), "load_factor_window": ("1",)}
# The registry addition of galerkin.laminate_crack_band: a ply's fracture energies, the number of teeth and the end of
# the path (api), and its results.
CRACK_BAND_MENUS = {**{f"{name}_fracture_energy": ("N/m", "kN/m", "kJ/m^2") for name in (
    "fiber_tension", "fiber_compression", "matrix_tension", "matrix_compression", "shear")},
    "tooth_count": ("1",), "end_load_ratio": ("1",)}
CRACK_BAND_OUTPUT_ONLY = {"load_carried": "1", "released_energy": "J", "fiber_damage": "1", "matrix_damage": "1",
                          "size_ratio": "1", "intact_load": "J", "strength_factor": "1",
                          "parallel_cracks": "1"}   # the last of simcase's mechanics.laminate_damage2d
SHELL_PATH_MENUS = {
    **{name: ("pm", "nm", "Angstrom", "um", "mm", "cm", "m", "km", "in", "mil") for name in (
        "imperfection_amplitude", "largest_step")},
    "first_load_factor_step": ("1",), "stop_load_factor": ("1",), "largest_facet_rotation": ("deg", "rad")}
SHELL_PATH_OUTPUT_ONLY = {"prescribed_value_work": "J", "prescribed_value_stiffness": "J", "unstable_from": "1", "highest_stable_load_factor": "1", "largest_strain": "1"}
LAMINATE_FAILURE_OUTPUT_ONLY = {"failure_index": "1", "mechanical_reserve_factor": "1",
                                "first_ply_load_factor": "1", "ultimate_load_factor": "1"}
SHELL_SUPPORT_OUTPUT_ONLY = {"support_force": "N", "support_moment": "N m"}
FRACTURE_ANGLE_MENUS = {"fracture_angle": ("deg", "rad")}

PLASTIC_MODELS_MENUS = {
    **dict.fromkeys(("back_stress_modulus", "isotropic_saturation_stress", "cohesion", "cohesion_hardening_modulus"),
                    ("Pa", "kPa", "MPa", "GPa", "psi", "ksi")),
    **dict.fromkeys(("back_stress_recovery", "isotropic_saturation_rate"), ("1",)),
    **dict.fromkeys(("friction_angle", "dilation_angle"), ("deg", "rad"))}
# The registry additions of galerkin.thermoelectric3d: api inputs, the Seebeck coefficient a result and a material
# property of simcase's thermoelectric documents as well.
THERMOELECTRIC_MENUS = {"seebeck_coefficient": ("V/K", "mV/K", "uV/K"),
                        "electrical_contact_conductance": ("S/m^2", "S/cm^2")}
#: the outputs of simcase's mechanics.response_spectrum3d and mechanics.random_vibration3d documents and of their
#: fatigue post-processing (results.fatigue)
STRUCTURAL_DYNAMICS_DOCUMENT_OUTPUT_ONLY = {
    "participation_factor": "kg^(1/2)", "effective_mass": "kg", "effective_mass_ratio": "1",
    "modal_coordinate": "kg^(1/2) m", "base_shear": "N", "displacement_spectral_density": "m^2/Hz",
    "acceleration_spectral_density": "m^2/s^3", "miner_sum": "1", "repeats_to_failure": "1"}
#: the registry addition of the rigid_response of galerkin.response_spectrum3d and its simcase documents
RIGID_RESPONSE_MENUS = {"rigid_response_coefficient": ("1",)}
#: the registry addition of simcase's em.transient_eddy3d documents: the backward-Euler steps before BDF2 starts
TRANSIENT_EDDY3D_MENUS = {"backward_euler_step_count": ("1",)}
#: the outputs of simcase's em.transient_eddy3d documents: the sources' work and the relative energy balance
TRANSIENT_EDDY3D_OUTPUT_ONLY = {"source_work": "J", "relative_energy_balance": "1"}
#: the registry additions of simcase's em.moving_conductor3d documents: the rotation axis (document) and the torque of
#: the Lorentz force (result, a vector about a point)
MOVING_CONDUCTOR3D_MENUS = {"axis_direction": ("1",), "lorentz_torque": ("N mm", "N m")}
#: the outputs of simcase's em.moving_conductor3d documents: the Lorentz force and the element magnetic Peclet number
MOVING_CONDUCTOR3D_OUTPUT_ONLY = {"lorentz_force": "N", "magnetic_peclet_number": "1"}
# The registry additions of galerkin.mhd_duct (the Hartmann number is also a result), and the flow rate of
# refsol.stokes, which this solver also takes.
MHD_DUCT_MENUS = {"wall_sheet_conductance": ("S",), "hartmann_number": ("1",), "volumetric_flow_rate": ("m^3/s",),
                  "grid_refinement": ("1",)}
#: galerkin.duct_heat: the heat per metre of duct through walls of one temperature, and what it returns
DUCT_HEAT_MENUS = {"axially_uniform_heat": ("W/m",), "inlet_temperature": ("K", "mK", "degC"),
                   "bulk_temperature": ("K", "mK", "degC"), "wall_temperature": ("K", "mK", "degC"),
                   "axial_gravitational_acceleration": ("m/s^2",)}                          # galerkin.duct_buoyancy
DUCT_HEAT_OUTPUT_ONLY = {"axial_temperature_gradient": "K/m", "wall_temperature_rise": "K", "nusselt_number": "1",
                         "wall_nusselt_number": "1",
                         "peclet_number": "1", "developed_length": "m"}
MHD_FLOW_MENUS = {"spanwise_electric_field": ("V/m",)}            # galerkin.mhd (api, result)
MHD_FLOW_OUTPUT_ONLY = {"wall_joule_power": "W"}                    # galerkin.mhd3d
MHD_DUCT_OUTPUT_ONLY = {"axial_velocity": "m/s", "wall_sheet_current_density": "A/m",
                        "wall_joule_power_per_depth": "W/m"}
#: simcase's mechanics.cyclic_modes3d documents: the number of sectors and the harmonic index, and what the Coriolis force does
CYCLIC_MODES_MENUS = {"sector_count": ("1",), "harmonic_index": ("1",)}
CYCLIC_MODES_OUTPUT_ONLY = {"coriolis_shift": "Hz", "relative_coriolis_size": "1"}
#: simcase's mechanics.rotating_modes3d documents: the rotation axis and the number of critical speeds (document keys),
#: and the outputs of the modes of a spinning body
ROTATING_MODES_MENUS = {"rotation_axis": ("1",), "critical_speed_count": ("1",)}
ROTATING_MODES_OUTPUT_ONLY = {"growth_rate": "1/s", "whirl": "1", "critical_angular_velocity": "rad/s",
                              "critical_displacement": "1"}
#: the outputs of simcase's piezoelectric.modes3d documents: the coupling of a resonance/antiresonance pair and the
#: modal assurance criterion of its shapes
PIEZO_MODES_DOCUMENT_OUTPUT_ONLY = {"electromechanical_coupling_factor": "1", "modal_assurance_criterion": "1"}
#: the output of simcase's piezoelectric.harmonic3d documents: the admittance of the driven electrode
PIEZO_HARMONIC_DOCUMENT_OUTPUT_ONLY = {"admittance": "S"}
#: the registry additions of galerkin.explicit_dynamics3d: the stable-step estimate and the energy balance error
#: (results), the step safety factor (api) and the momentum and impulse vectors (output-only)
EXPLICIT_DYNAMICS_MENUS = {"stable_time_step": ("ns", "us", "ms", "s"), "energy_balance_error": ("mJ", "J", "kJ"),
                           "safety_factor": ("1",)}
EXPLICIT_DYNAMICS_OUTPUT_ONLY = {"linear_momentum": "kg m/s", "angular_momentum": "kg m^2/s", "impulse": "N s"}
#: the outputs of galerkin's transient Navier-Stokes engines and simcase's transient flow documents: the force a
#: flow exerts on a boundary with a prescribed velocity, per depth in 2D
TRANSIENT_FLOW_OUTPUT_ONLY = {"wall_force": "N", "wall_force_per_depth": "N/m"}
#: the registry additions of explicit-dynamics contact: the penalty and friction energies and the work of the rigid
#: surfaces (results) and the penalty factor (api)
EXPLICIT_CONTACT_MENUS = {"contact_energy": ("mJ", "J", "kJ"), "frictional_dissipated_energy": ("mJ", "J", "kJ"),
                          "rigid_surface_work": ("mJ", "J", "kJ"), "contact_penalty_factor": ("1",)}
#: simcase's mechanics.explicit_dynamics3d documents: the element-step limit of a run (document)
EXPLICIT_DOCUMENT_MENUS = {"maximum_element_steps": ("1",)}
#: simcase's mechanics.phase_field_fracture3d documents: the largest saved fields of a run (document)
FRACTURE3D_DOCUMENT_MENUS = {"maximum_saved_bytes": ("1",)}
FRACTURE3D_DOCUMENT_OUTPUT_ONLY = {"damage_history": "1", "displacement_history": "m"}
#: the contact step cap of explicit dynamics: its limit (api) and the omega_c dt of the step used (result)
EXPLICIT_CONTACT_CAP_MENUS = {"contact_step_limit": ("1",), "contact_step_product": ("1",)}
#: the registry additions of explicit-dynamics J2 plasticity: the flow stress of a hardening table, the Voce
#: saturation stress and rate (api) and the plastic work (result)
EXPLICIT_PLASTICITY_MENUS = {"flow_stress": ("Pa", "kPa", "MPa", "GPa", "psi", "ksi"),
                             "saturation_stress": ("Pa", "kPa", "MPa", "GPa", "psi", "ksi"),
                             "saturation_rate": ("1",), "plastic_dissipated_energy": ("mJ", "J", "kJ")}
#: galerkin.state_space3d: the times between which a reduced model must be accurate (api and result)
STATE_SPACE_MENUS = {"time_range": ("us", "ms", "s", "min", "h"), "load_direction": ("1",)}
#: contact between deformable bodies in explicit dynamics: the Gershgorin frequency of the pair springs (result)
EXPLICIT_PAIR_CONTACT_MENUS = {"contact_frequency": ("rad/s",)}
#: bulk viscosity in explicit dynamics: its two factors (document, api) and its dissipated work (result)
EXPLICIT_BULK_VISCOSITY_MENUS = {"linear_bulk_viscosity_coefficient": ("1",),
                                 "quadratic_bulk_viscosity_coefficient": ("1",),
                                 "viscous_dissipated_energy": ("mJ", "J", "kJ")}
#: the energy balance warning of explicit dynamics: the largest error over the steps, its time and the energy scale
EXPLICIT_ENERGY_CHECK_MENUS = {"largest_energy_balance_error": ("mJ", "J", "kJ"),
                               "largest_energy_balance_error_time": ("ns", "us", "ms", "s"),
                               "energy_scale": ("mJ", "J", "kJ")}
#: explicit dynamics: the impulse of the contact forces alone (result), for the averaged contact force
EXPLICIT_CONTACT_IMPULSE_OUTPUT_ONLY = {"contact_impulse": "N s"}
#: galerkin.piezoelectric3d's harmonic loss: the mechanical loss factor (material and api)
PIEZO_LOSS_MENUS = {"mechanical_loss_factor": ("1",)}
#: galerkin.topology_optimization3d: the compliance of a solid and its design derivative (output only)
TOPOLOGY3D_OUTPUT_ONLY = {"compliance": "J", "compliance_sensitivity": "J"}
# The registry additions of galerkin.richards: the pressure head (prescribed_ and initial_ roles), the soil-law
# parameters, the specific storage, the gravity direction and the two stopping tolerances.
# The hydrology units of flow.richards2d documents: cm of head on pressure_head and head_tolerance, and mm/day,
# cm/day and m/day on the saturated hydraulic conductivity (and on volumetric_flux and rainfall_rate below).
RICHARDS_MENUS = {"pressure_head": ("cm", "m"), "head_tolerance": ("cm", "m"), "residual_tolerance": ("1",),
                  "specific_storage": ("1/m",), "gravity_direction": ("1",), "residual_water_content": ("1",),
                  "saturated_water_content": ("1",),
                  "saturated_hydraulic_conductivity": ("mm/day", "cm/day", "m/day", "m/s"),
                  "van_genuchten_alpha": ("1/m", "1/cm"), "van_genuchten_exponent": ("1",), "pore_connectivity": ("1",),
                  "gardner_alpha": ("1/m", "1/cm")}
# simcase's flow.richards2d documents: the rain rate (a document input in mm/h, mm/day, cm/day, m/day or m/s), the
# water content, the degree of saturation and the cumulative inflow of a boundary (outputs); the two soil alphas take
# 1/cm as well.
# The air-entry form of the van Genuchten-Mualem law (its registration): the air-entry head, in cm or m.
# The water level of the atmospheric registration: elevation, signed, along -gravity from the origin (post hoc).
RICHARDS_DOCUMENT_MENUS = {"rainfall_rate": ("mm/h", "mm/day", "cm/day", "m/day", "m/s"), "air_entry_head": ("cm", "m"),
                           "elevation": ("cm", "m")}
RICHARDS_DOCUMENT_OUTPUT_ONLY = {"water_content": "1", "degree_of_saturation": "1", "cumulative_inflow_per_depth": "m^2",
                                 "hydraulic_head": "m"}   # hydraulic_head: the pressure head plus the elevation
#: galerkin.richards_solute: the dispersivity (longitudinal_, transverse_) and the distribution coefficient (inputs),
#: the stored and deposited amounts and the two numerical-dispersion ratios (outputs)
SOLUTE_MENUS = {"dispersivity": ("m", "cm", "mm"), "distribution_coefficient": ("m^3/kg", "cm^3/g")}
SOLUTE_OUTPUT_ONLY = {"stored_species_per_depth": "mol/m", "deposited_species_per_depth": "mol/m",
                      "numerical_dispersion_ratio": "1", "transverse_numerical_dispersion_ratio": "1"}
#: galerkin.topology_optimization3d's MMA step: the optimality residual (output) and its stop tolerance (api)
TOPOLOGY_MMA_OUTPUT_ONLY = {"optimality_residual": "1"}
TOPOLOGY_MMA_MENUS = {"optimality_tolerance": ("1",)}
# The registry additions of refsol.poroelasticity (and galerkin's porous flow and poroelasticity): the Biot
# material inputs and the pore pressure (an output with display units).
POROELASTICITY_MENUS = {"permeability": ("m^2",), "biot_coefficient": ("1",), "storage_coefficient": ("1/Pa",),
                        "pore_pressure": ("Pa", "kPa", "MPa"),
                        # the day units: flow.richards2d; mm/h: its atmospheric evaporation potential
                        "volumetric_flux": ("mm/h", "mm/day", "cm/day", "m/day", "m/s"),
                        "fluid_source_density": ("1/s",), "fluid_mass_density": ("kg/m^3",)}
POROELASTICITY_OUTPUT_ONLY = {"darcy_velocity": "m/s", "effective_stress": "Pa", "total_stress": "Pa",
                              "volumetric_strain": "1", "fluid_content": "1", "fluid_source_rate_per_depth": "m^2/s",
                              "fluid_volume_per_depth": "m^2", "balance_residual": "1", "fluid_balance_residual": "1",
                              "force_balance_residual": "1"}
# The registry addition of galerkin.fsi's transient coupling: the solid's density and its velocity (initial_ role),
# beside the fluid's mass_density and velocity.
FSI_MENUS = {"solid_mass_density": ("kg/m^3",), "solid_velocity": ("m/s",), "spectral_radius": ("1",)}

# The registry addition of galerkin.frame3d: section dimensions and the torsion constant, the line force density,
# section forces and nodal moments (outputs), and the mode outputs.
FRAME_MENUS = {"width": ('um', 'mm', 'cm', 'm', 'in'), "height": ('um', 'mm', 'cm', 'm', 'in'), "tube_outer_radius": ('um', 'mm', 'cm', 'm', 'in'), "tube_inner_radius": ('um', 'mm', 'cm', 'm', 'in'), "flange_width": ('um', 'mm', 'cm', 'm', 'in'),
               "flange_thickness": ('um', 'mm', 'cm', 'm', 'in'), "web_thickness": ('um', 'mm', 'cm', 'm', 'in'), "torsion_constant": ("mm^4", "cm^4", "m^4"),
               "line_force_density": ("N/m", "N/mm", "kN/m"), "shear_force": ("N", "kN"),
               "reaction_moment": ("N mm", "N m", "kN m"), "applied_moment": ("N mm", "N m", "kN m"),
               "normal_stress": ("Pa", "kPa", "MPa", "GPa")}
FRAME_OUTPUT_ONLY = {"torsion_energy_fraction": "1", "mode_displacement": "1", "mode_rotation": "1/m",
                     "buckling_rotation": "1/m", "modal_mass": "kg"}
# simcase's frame documents: the station fields along a member (results), the orientation and the station count
# (document).
FRAME_DOCUMENT_MENUS = {"station_displacement": ("um", "mm", "m"), "station_rotation": ("rad", "mrad", "deg"),
                        "orientation_vector": ("1",), "station_count": ("1",)}
# galerkin.frame3d's elastic springs: the stiffnesses (api, document) and the spring forces and moments (results).
FRAME_SPRING_MENUS = {"spring_force": ("N", "kN"), "spring_moment": ("N mm", "N m", "kN m"),
                      "translational_spring_stiffness": ("N/m", "N/mm", "kN/m", "kN/mm"),
                      "rotational_spring_stiffness": ("N m", "kN m")}
# galerkin.structural_connections3d: pretension sections and point masses; its springs use the two stiffnesses above.
CONNECTION_MENUS = {"axial_force": ("mN", "N", "kN"),
                    "adjustment": ("pm", "nm", "Angstrom", "um", "mm", "cm", "m", "km", "in", "mil"),
                    "mass": ("kg",), "rotational_inertia": ("kg m^2",)}

# The registry additions of galerkin.semiconductor (drift-diffusion inputs and outputs).
SEMICONDUCTOR_MENUS = {
    "intrinsic_carrier_concentration": ("1/m^3", "1/cm^3"), "donor_concentration": ("1/m^3", "1/cm^3"),
    "acceptor_concentration": ("1/m^3", "1/cm^3"), "electron_concentration": ("1/m^3", "1/cm^3"),
    "hole_concentration": ("1/m^3", "1/cm^3"), "electron_mobility": ("m^2/(V s)", "cm^2/(V s)"),
    "hole_mobility": ("m^2/(V s)", "cm^2/(V s)"), "electron_lifetime": ("ns", "us", "ms", "s"),
    "hole_lifetime": ("ns", "us", "ms", "s"), "electron_auger_coefficient": ("m^6/s", "cm^6/s"),
    "hole_auger_coefficient": ("m^6/s", "cm^6/s"), "recombination_rate": ("1/(m^3 s)", "1/(cm^3 s)"),
    "electron_quasi_fermi_potential": ("mV", "V"), "hole_quasi_fermi_potential": ("mV", "V"),
    "work_function_difference": ("mV", "V"), "gate_work_function_from_midgap": ("mV", "V"), "bias_step": ("mV", "V"),
    "electron_current_per_depth": ("A/m", "mA/mm"), "hole_current_per_depth": ("A/m", "mA/mm"),
    "electron_impact_ionisation_coefficient": ("1/m", "1/cm"), "hole_impact_ionisation_coefficient": ("1/m", "1/cm"),
    "electron_impact_ionisation_critical_field": ("V/m", "kV/cm"),
    "hole_impact_ionisation_critical_field": ("V/m", "kV/cm")}

# The registry addition of galerkin.phase_field_fracture2d: the toughness, the regularisation length, the
# residual stiffness and the staggered stopping rule (api), and the regularised surface energy (output).
PHASE_FIELD_MENUS = {"critical_energy_release_rate": ("N/m", "kN/m", "kJ/m^2"), "length_scale": L_MENU, "residual_stiffness": ("1",),
                     "damage_tolerance": ("1",), "energy_tolerance": ("1",), "staggered_iteration_limit": ("1",)}
# simcase's mechanics.phase_field_fracture2d documents add kN/m and kJ/m^2 to the toughness menu and the depth total
# fracture_energy (output).
PHASE_FIELD_OUTPUT_ONLY = {"fracture_energy_per_depth": "J/m", "fracture_energy": "J"}
#: simcase's fsi.transient2d documents: the fluid's kinetic energy, its outflow flux, the two sides' interface
#: powers and the given loads' power, per metre of depth (results)
FSI_DOCUMENT_OUTPUT_ONLY = {"kinetic_energy_per_depth": "J/m", "kinetic_energy_flux_per_depth": "W/m",
                            "interface_power_per_depth": "W/m", "load_power_per_depth": "W/m"}
#: galerkin's 3D flow results: the iterative linear solve's iteration counts and true relative residual (results)
FLOW3D_LINEAR_OUTPUT_ONLY = {"linear_iterations": "1", "linear_relative_residual": "1"}
# galerkin.low_mach_buoyant_flow: the thermodynamic pressure of an enclosed ideal-gas part (the menu of absolute_pressure).
LOW_MACH_MENUS = {"thermodynamic_pressure": ("Pa", "kPa", "hPa", "bar", "mbar", "atm", "bara", "psia")}
#: simcase's thermal.low_mach_buoyant2d: the mass of an enclosed part of the gas (results)
LOW_MACH_DOCUMENT_OUTPUT_ONLY = {"mass_per_depth": "kg/m"}


# The registry addition of refsol.buckling: column and plate geometry, the shear correction factor, the load ratio
# and the critical loads (output).
BUCKLING_MENUS = {"second_moment_of_area": ("mm^4", "cm^4", "m^4"), "cross_section_area": ("mm^2", "cm^2", "m^2"),
                  "shear_correction_factor": ("1",), "load_ratio": ("1",), "half_wave_count": ("1",)}
BUCKLING_OUTPUT_ONLY = {"critical_force": "N", "critical_force_per_length": "N/m", "plate_buckling_coefficient": "1"}
# The registry addition of refsol.stokes: the viscosity, duct and wall loads, the fluid pressure and flow outputs.
# moment_per_depth is the same entry as the planar magnetostatic moment (output, N m/m).
STOKES_MENUS = {"dynamic_viscosity": ("Pa s",), "pressure_gradient": ("Pa/m",), "wall_velocity": ("mm/s", "m/s"),
                "angular_velocity": ("deg/s", "rpm", "rad/s"), "characteristic_velocity": ("mm/s", "m/s")}
STOKES_OUTPUT_ONLY = {"volumetric_flow_rate_per_depth": "m^2/s",
                      "wall_shear_stress": "Pa", "moment_per_depth": "N", "pressure_error_estimate": "Pa"}
# The registry addition of galerkin.stokes: the viscous dissipation (output) and the prescribed_ role of velocity.
GALERKIN_STOKES_OUTPUT_ONLY = {"viscous_dissipation_per_depth": "W/m"}
# The registry addition of galerkin.acoustics3d: the complex acoustic pressure (input with the role prescribed,
# and output), the speed of sound, the outward normal velocity of a boundary and the specific acoustic impedance.
ACOUSTICS_MENUS = {"acoustic_pressure": ("Pa", "kPa"), "speed_of_sound": ("m/s",), "normal_velocity": ("mm/s", "m/s"),
                   "specific_acoustic_impedance": ("Pa s/m",)}
# The registry addition of refsol.acoustics: outputs of the closed forms and of the dispersion analysis.
ACOUSTICS_OUTPUT_ONLY = {"particle_velocity": "m/s", "reflection_coefficient": "1", "acoustic_wavenumber": "rad/m",
                         "discrete_wavenumber": "rad/m", "relative_phase_error": "1", "accumulated_phase_error": "rad"}
STOKES3D_OUTPUT_ONLY = {"viscous_dissipation": "W"}


# The registry addition of refsol.piezoelectric: material constants of a piezoelectric (e-form and the strain-charge
# datasheet form) and its outputs.
PIEZO_MENUS = {"piezoelectric_stress_coefficient": ("C/m^2",), "piezoelectric_strain_coefficient": ("C/N",),
               "elastic_compliance": ("m^2/N",)}
PIEZO_OUTPUT_ONLY = {"surface_charge_density": "C/m^2", "electromechanical_coupling_squared": "1",
                     "antiresonant_frequency": "Hz"}
# The registry addition of galerkin.piezoelectric: the electrode potential (output; a floating electrode's is solved).
# (electrode_potential moved to ELECTROCHEMISTRY_DOCUMENT_MENUS when simcase's electrochemistry2d kind gave it mV
# and a document place)
GALERKIN_PIEZO_OUTPUT_ONLY = {}

# The registry addition of refsol.permanent_magnet_3d: the linear recoil magnet's constants and its moment output.
PERMANENT_MAGNET_MENUS = {"remanent_flux_density": ("mT", "T"), "recoil_relative_permeability": ("1",)}
PERMANENT_MAGNET_OUTPUT_ONLY = {"magnetic_moment": "A m^2"}

# The registry addition of galerkin.fracture: the crack-tip inputs (direction, annulus radii) and its outputs.
FRACTURE_MENUS = {"crack_direction": ("1",), "integration_annulus_radii": ('pm', 'nm', 'Angstrom', 'um', 'mm', 'cm', 'm', 'km', 'in', 'mil')}
FRACTURE_OUTPUT_ONLY = {"j_integral": "N/m", "opening_stress_intensity_factor": "N/m^(3/2)",
                        "sliding_stress_intensity_factor": "N/m^(3/2)", "energy_release_rate": "N/m"}
# The registry addition of galerkin.fracture3d and galerkin.crack_growth: K_III and the Paris-law inputs.
K_MENU = ("N/m^(3/2)", "MPa m^(1/2)", "N/mm^(3/2)", "psi in^(1/2)", "ksi in^(1/2)")
CRACK_GROWTH_MENUS = {"stress_intensity_factor": K_MENU,
                      "front_averaging_length": ('pm', 'nm', 'Angstrom', 'um', 'mm', 'cm', 'm', 'km', 'in', 'mil'),
                      "crack_length": ('pm', 'nm', 'Angstrom', 'um', 'mm', 'cm', 'm', 'km', 'in', 'mil'),
                      "reference_growth_rate": ('pm', 'nm', 'Angstrom', 'um', 'mm', 'cm', 'm', 'km', 'in', 'mil'),
                      "reference_stress_intensity_range": K_MENU, "paris_exponent": ("1",),
                      "threshold_stress_intensity_range": K_MENU, "fracture_toughness": K_MENU,
                      "walker_exponent": ("1",), "load_repeats": ("1",),
                      "surface_growth_ratio": ("1",)}
FRACTURE3D_OUTPUT_ONLY = {"tearing_stress_intensity_factor": "N/m^(3/2)",
                          "front_position": "m", "front_arc_length": "m"}    # simcase's mechanics.crack3d documents


# The registry addition of refsol.view_factors_2d: the geometry of 2D view factors and the view factor (output).
VIEW_FACTOR_MENUS = {"gap": L_MENU, "separation": L_MENU, "offset": L_MENU, "arc_angle": ("deg", "rad"),
                     "included_angle": ("deg", "rad")}
VIEW_FACTOR_OUTPUT_ONLY = {"view_factor": "1"}


# The registry addition of the acoustics3d box PML: its peak absorption rate sigma_max.
ACOUSTICS_PML_MENUS = {"pml_absorption_rate": ("1/s",)}


# The registry addition of galerkin.buckling3d: the prestress supports (input) and the load factor and mode (outputs).
GALERKIN_BUCKLING_MENUS = {"prestress_displacement": ("pm", "nm", "um", "mm", "m", "in", "mil")}
GALERKIN_BUCKLING_OUTPUT_ONLY = {"load_factor": "1", "reversed_load_factor": "1", "buckling_displacement": "1"}


# The registry addition of galerkin.coupling.transfer3d (CAD stage 7d): the outside distance limit of a field
# transfer between tetrahedral meshes (cad_document_v15.md section 9.4), an api length.
TRANSFER_MENUS = {"outside_distance_limit": L_MENU}


# The registry addition of galerkin.topology_optimization: the design inputs (api; volume_fraction and design_density
# also results) and the filtered density, compliance and its sensitivity it returns (output only).
TOPOLOGY_MENUS = {"volume_fraction": BARE, "design_density": BARE, "filter_radius": L_MENU,
                  "penalization_exponent": BARE, "minimum_stiffness_ratio": BARE, "move_limit": BARE}
TOPOLOGY_OUTPUT_ONLY = {"filtered_density": "1", "compliance_per_depth": "J/m",
                        "compliance_sensitivity_per_depth": "J/m"}

# The registry addition of galerkin.phase_change (enthalpy method): the latent heat and the solidus and liquidus
# temperatures (material, api and result) and the outputs liquid_fraction and volumetric_enthalpy.
PHASE_CHANGE_MENUS = {"volumetric_latent_heat": ("J/m^3", "MJ/m^3"), "solidus_temperature": ("K", "mK", "degC"),
                      "liquidus_temperature": ("K", "mK", "degC")}
# simcase's mechanics.vibroacoustic_exterior3d documents: the direction of an incident wave, the powers and the level.
EXTERIOR_VIBROACOUSTIC_MENUS = {"propagation_direction": ("1",)}
EXTERIOR_VIBROACOUSTIC_OUTPUT_ONLY = {"input_power": "W", "dissipated_power": "W", "sound_power_level": "dB",
                                     "observation_point_coordinates": "m", "observation_point_pressure": "Pa"}
PHASE_CHANGE_OUTPUT_ONLY = {"liquid_fraction": "1", "volumetric_enthalpy": "J/m^3"}
# simcase's thermal.phase_change2d documents: the latent and sensible parts of the stored heat and the melted area
# and its length (results).
PHASE_CHANGE_DOCUMENT_MENUS = {"latent_heat_per_depth": ("J/m",), "sensible_heat_per_depth": ("J/m",),
                               "melted_area": ("mm^2", "cm^2", "m^2"), "melted_length": ("um", "mm", "cm", "m")}
# simcase's thermal.phase_change3d documents: per region the latent and sensible parts of the stored heat and the
# melted volume, and per step the scale of the heat balance and the inexact Newton directions (results).
PHASE_CHANGE3D_DOCUMENT_MENUS = {"latent_heat": ("J", "kJ"), "sensible_heat": ("J", "kJ"),
                                 "melted_volume": ("mm^3", "cm^3", "m^3")}
PHASE_CHANGE3D_DOCUMENT_OUTPUT_ONLY = {"heat_rate_magnitude": "W", "inexact_directions": "1"}

# The registry addition of galerkin.random_vibration3d: the base-acceleration PSD (api and result), the modal
# damping ratio (api and result) and the excitation direction (api).
RANDOM_VIBRATION_MENUS = {"base_acceleration_spectral_density": ("m^2/s^3",), "modal_damping_ratio": ("1",),
                          "excitation_direction": ("1",)}

# The registry addition of galerkin.stress_optic: the isotropic strain-optic coefficients (material and api).
STRESS_OPTIC_MENUS = {"photoelastic_p11": ("1",), "photoelastic_p12": ("1",)}

# The registry addition of galerkin.cohesive_zone2d: the cohesive law and load-path inputs, and its outputs.
_COHESIVE_PA = ("Pa", "kPa", "MPa", "GPa", "psi", "ksi")
COHESIVE_MENUS = {"cohesive_stiffness": ("Pa/m", "MPa/mm", "GPa/mm"), "cohesive_normal_strength": _COHESIVE_PA,
                  "cohesive_shear_strength": _COHESIVE_PA, "mode_i_fracture_energy": ("N/m",),
                  "mode_ii_fracture_energy": ("N/m",), "mixed_mode_exponent": ("1",),
                  "control_displacement": L_MENU, "damage": ("1",), "interface_separation": L_MENU,
                  "interface_traction": _COHESIVE_PA, "load_point_displacement": L_MENU,
                  "delaminated_length": L_MENU, "process_zone_length": L_MENU,
                  "delaminated_area": ("m^2",), "process_zone_area": ("m^2",),
                  "dissipated_energy_per_depth": ("J/m", "mJ/mm"), "external_work_per_depth": ("J/m", "mJ/mm"),
                  "substep_count": ("1",), "dissipation_control_substep_count": ("1",),
                  # simcase's mechanics.cohesive2d documents: the weights of the load and control patterns
                  "load_pattern_weight": ("1",),
                  # simcase's mechanics.cohesive3d documents: the front in strips across the width
                  "strip_count": ("1",), "delaminated_length_increase": L_MENU,
                  "delaminated_area_increase": ("m^2",), "front_spread": L_MENU, "strip_edges": L_MENU,
                  "softening_zone_element_count": ("1",)}


TM0_OUTPUT_ONLY = {"input_impedance": "Ohm", "propagation_constant": "1/m", "incident_power": "W",
                   "radiated_power": "W", "higher_mode_error": "1", "higher_mode_attenuation_constant": "1/m"}


# The registry addition of galerkin.non_newtonian: the viscosity-law parameters, the shear rate and the output
# equivalent_stress.
NON_NEWTONIAN_MENUS = {"shear_rate": ("1/s",), "equivalent_stress": ("Pa", "kPa", "MPa"),
                       "zero_shear_viscosity": ("Pa s",), "infinite_shear_viscosity": ("Pa s",),
                       "plastic_viscosity": ("Pa s",), "flow_behavior_index": ("1",), "transition_exponent": ("1",),
                       "rate_exponent": ("1",), "time_constant": ("us", "ms", "s"),
                       "regularization_time": ("us", "ms", "s"), "activation_temperature": ("K",)}
# The registry addition of galerkin.viscoelastic_flow2d: the viscoelastic model parameters and the channel inflow
# helper's mean velocity and wall coordinate.
VISCOELASTIC_FLOW_MENUS = {"polymer_viscosity": ("Pa s",), "solvent_viscosity": ("Pa s",),
                           "relaxation_time": ("us", "ms", "s"), "mobility_factor": ("1",),
                           "mean_velocity": ("mm/s", "m/s"), "wall_coordinate": ("mm", "m")}


# The registry addition of galerkin.mindlin_plate: the plate outputs (all output-only places).
PLATE_MENUS = {"deflection": ("pm", "nm", "um", "mm", "m", "in", "mil"),
               "shear_force_per_width": ("N/m", "N/mm", "kN/m"),
               "membrane_force_per_width": ("N/m", "N/mm", "kN/m")}
PLATE_OUTPUT_ONLY = {"moment_per_width": "N", "transverse_shear_strain": "1", "extensional_stiffness": "N/m",
                     "coupling_stiffness": "N", "bending_stiffness": "N m", "transverse_shear_stiffness": "N/m"}


# Design menus amended later, each with its reason: time takes day for the study times of flow.richards2d documents
# (the other time menus keep the design's).
DESIGN_AMENDMENTS = {"time": TIME + ("day",)}
# simcase's em.electrostatic_actuation2d documents: the surface displacement over the gap (a document key and a result) and the
# force on the electrode (a result).
ACTUATION_MENUS = {"travel": ("1",), "electric_force_per_depth": ("N/m", "N/mm", "kN/m"),
                   # galerkin.electrostatic_actuation3d
                   "initial_stress": ("Pa", "kPa", "MPa", "GPa")}

# The registry addition of the 2D semiconductor small-signal AC analysis (all outputs).
SMALL_SIGNAL_MENUS = {"corner_frequency": ("Hz", "kHz", "MHz", "GHz", "THz")}
SMALL_SIGNAL_OUTPUT_ONLY = {"admittance_per_depth": "S/m", "small_signal_conductance_per_depth": "S/m",
                            "admittance_rounding_scale_per_depth": "S/m", "weighted_admittance_per_depth": "S/m",
                            "weighted_admittance_rounding_scale_per_depth": "S/m",
                            "quasi_static_conductance_per_depth": "S/m", "quasi_static_capacitance_per_depth": "F/m"}


def test_r11_every_menu_equals_the_design_table():
    tables = (DESIGN_MENUS, OUTPUT_ONLY, EXTERIOR_VIBROACOUSTIC_MENUS, EXTERIOR_VIBROACOUSTIC_OUTPUT_ONLY, PHASE2_MENUS, PHASE2_OUTPUT_ONLY, PHASE3_MENUS, PHASE3_OUTPUT_ONLY,
              PHASE3_L3_MENUS, PHASE3_L3_OUTPUT_ONLY, PHASE3_L3_RADIUS_MENUS, GROUP_INDEX_MENUS, PML_SEARCH_MENUS,
              AXISYMMETRIC_CHARGE_OUTPUT_ONLY, MAGNETOSTATICS_MENUS, MAGNETOSTATICS_OUTPUT_ONLY, EDDY_CURRENT_MENUS,
              NONLINEAR_MAGNETOSTATICS_MENUS, NONLINEAR_MAGNETOSTATICS_OUTPUT_ONLY, BUCKLING_MENUS,
              BUCKLING_OUTPUT_ONLY, STOKES_MENUS, STOKES_OUTPUT_ONLY,
              GALERKIN_STOKES_OUTPUT_ONLY, PIEZO_MENUS, PIEZO_OUTPUT_ONLY, PERMANENT_MAGNET_MENUS,
              PERMANENT_MAGNET_OUTPUT_ONLY, ACOUSTICS_MENUS, ACOUSTICS_OUTPUT_ONLY, FRACTURE_MENUS,
              CRACK_GROWTH_MENUS, FRACTURE3D_OUTPUT_ONLY,
              FRACTURE_OUTPUT_ONLY, VIEW_FACTOR_MENUS, VIEW_FACTOR_OUTPUT_ONLY,
              ACOUSTICS_PML_MENUS, STOKES3D_OUTPUT_ONLY,
              GALERKIN_PIEZO_OUTPUT_ONLY, NATURAL_CONVECTION_MENUS, GALERKIN_BUCKLING_MENUS,
              GALERKIN_BUCKLING_OUTPUT_ONLY, TM0_OUTPUT_ONLY, AXISYMMETRIC_EDDY_OUTPUT_ONLY, CREEP_MENUS,
              AXISYMMETRIC_EDDY_DOCUMENT_MENUS, CIRCUIT_SWITCHING_MENUS, FRICTION_MENUS, PLATE_MENUS,
              PLATE_OUTPUT_ONLY, PLASTICITY_MENUS,
              ADAPTIVE_MENUS, ADAPTIVE_OUTPUT_ONLY, TRANSFER_MENUS, TOPOLOGY_MENUS, TOPOLOGY_OUTPUT_ONLY,
              PHASE_CHANGE_MENUS, PHASE_CHANGE_OUTPUT_ONLY, RANDOM_VIBRATION_MENUS, STRESS_OPTIC_MENUS,
              COHESIVE_MENUS, PLASTICITY_DOCUMENT_OUTPUT_ONLY, PLASTICITY_DOCUMENT_MENUS,
              HYPERELASTICITY_DOCUMENT_OUTPUT_ONLY, HYPERELASTICITY_DOCUMENT_MENUS, CONTACT_DOCUMENT_OUTPUT_ONLY,
              CONTACT_DOCUMENT_MENUS, CONTACT2D_DOCUMENT_OUTPUT_ONLY, HYPERELASTIC_MODEL_MENUS, FATIGUE_MENUS, RESPONSE_SPECTRUM_MENUS,
              NONLINEAR_MATERIAL_MENUS, HYPERELASTIC_DOCUMENT_MENUS, PIEZO_MODES_DOCUMENT_OUTPUT_ONLY,
              PIEZO_HARMONIC_DOCUMENT_OUTPUT_ONLY, PIEZO_LOSS_MENUS, TOPOLOGY3D_OUTPUT_ONLY, RANS_MENUS, RANS_OUTPUT_ONLY,
              ROTATING_MACHINE_MENUS, LEVEL_SET_MENUS, WETTING_MARANGONI_MENUS, TOPOLOGY_MMA_OUTPUT_ONLY,
              TOPOLOGY_MMA_MENUS,
              ELECTROCHEMISTRY_MENUS, ELECTROCHEMISTRY_OUTPUT_ONLY, SHELL_DOCUMENT_MENUS,
              ELECTROCHEMISTRY_DOCUMENT_MENUS, ELECTROCHEMISTRY_DOCUMENT_OUTPUT_ONLY, POROELASTICITY_MENUS,
              POROELASTICITY_OUTPUT_ONLY, FRAME_MENUS, FRAME_OUTPUT_ONLY, NON_NEWTONIAN_MENUS, REACTING_SPECIES_MENUS,
              EXPLICIT_DYNAMICS_MENUS,
              EXPLICIT_DYNAMICS_OUTPUT_ONLY,
              SEMICONDUCTOR_MENUS,
              FRAME_DOCUMENT_MENUS,
              FINITE_PLASTICITY_DOCUMENT_MENUS,
              PARTICLE_MENUS,
              RAY_MENUS,
              RAY_OUTPUT_ONLY,
              APPLIED_FIELD_MENUS, CIRCUIT_MENUS, CIRCUIT_OUTPUT_ONLY,
              CORE_LOSS_MENUS,
              CORE_LOSS_OUTPUT_ONLY,
              PLASTIC_MODELS_MENUS,
              PARTICLE_OUTPUT_ONLY,
              THERMOELECTRIC_MENUS,
              MOISTURE_MENUS,
              MOISTURE_OUTPUT_ONLY,
              STRUCTURAL_DYNAMICS_DOCUMENT_OUTPUT_ONLY,
              DUCT_FLOW_MENUS,
              FRAME_SPRING_MENUS,
              TRANSIENT_FLOW_OUTPUT_ONLY,
              EXPLICIT_CONTACT_MENUS,
              TRANSIENT_EDDY3D_MENUS,
              TRANSIENT_EDDY3D_OUTPUT_ONLY,
              EXPLICIT_CONTACT_CAP_MENUS,
              PHASE_CHANGE_DOCUMENT_MENUS,
              FSI_MENUS,
              EXPLICIT_DOCUMENT_MENUS,
              COMPRESSIBLE_FLOW_MENUS,
              REACTING_SPECIES_OUTPUT_ONLY,
              PHASE_FIELD_MENUS,
              PHASE_FIELD_OUTPUT_ONLY,
              PARTICIPATING_RADIATION_MENUS,
              PARTICIPATING_RADIATION_OUTPUT_ONLY,
              LAMINATE_FAILURE_MENUS,
              LAMINATE_FAILURE_OUTPUT_ONLY,
              CRACK_BAND_MENUS,
              CRACK_BAND_OUTPUT_ONLY,
              SHELL_PATH_MENUS,
              SHELL_PATH_OUTPUT_ONLY,
              FRACTURE_ANGLE_MENUS,
              THIN_FILM_MENUS,
              VISCOELASTIC_FLOW_MENUS,
              SHELL_SUPPORT_OUTPUT_ONLY,
              TURBULENT_HEAT_MENUS,
              THIN_FILM_OUTPUT_ONLY, THIN_FILM_DOCUMENT_MENUS, THERMOVISCOUS_MENUS, THERMOVISCOUS_OUTPUT_ONLY,
              EXPLICIT_PLASTICITY_MENUS, FSI_DOCUMENT_OUTPUT_ONLY, RICHARDS_MENUS, RICHARDS_DOCUMENT_MENUS,
              RICHARDS_DOCUMENT_OUTPUT_ONLY, COMPRESSIBLE_FLOW_DOCUMENT_MENUS, COMPRESSIBLE_FLOW_OUTPUT_ONLY,
              MOVING_CONDUCTOR3D_MENUS, MOVING_CONDUCTOR3D_OUTPUT_ONLY, MHD_DUCT_MENUS, MHD_DUCT_OUTPUT_ONLY,
              DUCT_HEAT_MENUS, DUCT_HEAT_OUTPUT_ONLY, MHD_FLOW_MENUS, MHD_FLOW_OUTPUT_ONLY,
              FLOW3D_LINEAR_OUTPUT_ONLY, STATE_SPACE_MENUS, FRAME_LARGE_DISPLACEMENT_MENUS,
              EXPLICIT_PAIR_CONTACT_MENUS, EXPLICIT_BULK_VISCOSITY_MENUS, EXPLICIT_ENERGY_CHECK_MENUS,
              EHL_MENUS, EHL_OUTPUT_ONLY, EXPLICIT_CONTACT_IMPULSE_OUTPUT_ONLY, ORTHOTROPIC_DOCUMENT_MENUS,
              ACTUATION_MENUS, ROTATING_MODES_MENUS, ROTATING_MODES_OUTPUT_ONLY, CYCLIC_MODES_MENUS, CYCLIC_MODES_OUTPUT_ONLY, LOW_MACH_MENUS,
              LOW_MACH_DOCUMENT_OUTPUT_ONLY,
              SMALL_SIGNAL_MENUS, SMALL_SIGNAL_OUTPUT_ONLY, POROUS_MENUS, POROUS_OUTPUT_ONLY, PLATE_HOLE_MENUS,
              PLATE_HOLE_OUTPUT_ONLY, MOVING_FRAME_OUTPUT_ONLY, MOVING_FRAME_MENUS, ACOUSTIC_BAND_MENUS,
              LAYERED_MENUS, LAYERED_OUTPUT_ONLY, SOLUTE_MENUS, SOLUTE_OUTPUT_ONLY, EHL_DOCUMENT_MENUS,
              EHL_DOCUMENT_OUTPUT_ONLY, PHASE_CHANGE3D_DOCUMENT_MENUS, PHASE_CHANGE3D_DOCUMENT_OUTPUT_ONLY,
              SAMPLE_OUTPUT_ONLY,
              FRAME_PLASTIC_MENUS, FRAME_PLASTIC_OUTPUT_ONLY,
              FRACTURE3D_DOCUMENT_MENUS, FRACTURE3D_DOCUMENT_OUTPUT_ONLY,
              CONNECTION_MENUS,
              LITHIUM_ION_MENUS, LITHIUM_ION_OUTPUT_ONLY,
              RIGID_RESPONSE_MENUS)
    assert set().union(*tables) == set(BASES) and sum(len(t) for t in tables) == len(BASES)
    for base, menu in {**DESIGN_MENUS, **PHASE2_MENUS, **PHASE3_MENUS, **PHASE3_L3_MENUS,
                       **PHASE3_L3_RADIUS_MENUS, **GROUP_INDEX_MENUS, **PML_SEARCH_MENUS, **MAGNETOSTATICS_MENUS,
                       **EDDY_CURRENT_MENUS, **NONLINEAR_MAGNETOSTATICS_MENUS, **BUCKLING_MENUS,
                       **STOKES_MENUS, **PIEZO_MENUS, **PERMANENT_MAGNET_MENUS, **ACOUSTICS_MENUS,
                       **CRACK_GROWTH_MENUS,
                       **FRACTURE_MENUS, **VIEW_FACTOR_MENUS, **ACOUSTICS_PML_MENUS,
                       **NATURAL_CONVECTION_MENUS, **GALERKIN_BUCKLING_MENUS, **CREEP_MENUS,
                       **AXISYMMETRIC_EDDY_DOCUMENT_MENUS, **CIRCUIT_SWITCHING_MENUS, **FRICTION_MENUS, **PLATE_MENUS,
                       **PLASTICITY_MENUS, **ADAPTIVE_MENUS, **TRANSFER_MENUS, **TOPOLOGY_MENUS,
                       **PHASE_CHANGE_MENUS, **RANDOM_VIBRATION_MENUS, **STRESS_OPTIC_MENUS,
                       **COHESIVE_MENUS, **PLASTICITY_DOCUMENT_MENUS,
                       **HYPERELASTICITY_DOCUMENT_MENUS, **CONTACT_DOCUMENT_MENUS, **SHELL_DOCUMENT_MENUS,
                       **HYPERELASTIC_MODEL_MENUS, **FATIGUE_MENUS, **RESPONSE_SPECTRUM_MENUS,
                       **NONLINEAR_MATERIAL_MENUS, **HYPERELASTIC_DOCUMENT_MENUS, **PIEZO_LOSS_MENUS,
                       **RANS_MENUS, **ROTATING_MACHINE_MENUS, **LEVEL_SET_MENUS, **TOPOLOGY_MMA_MENUS,
                       **ELECTROCHEMISTRY_MENUS, **ELECTROCHEMISTRY_DOCUMENT_MENUS, **POROELASTICITY_MENUS,
                       **FRAME_MENUS, **NON_NEWTONIAN_MENUS, **VISCOELASTIC_FLOW_MENUS, **REACTING_SPECIES_MENUS,
                       **EXPLICIT_DYNAMICS_MENUS, **SEMICONDUCTOR_MENUS,
                       **FRAME_DOCUMENT_MENUS, **FINITE_PLASTICITY_DOCUMENT_MENUS, **PARTICLE_MENUS, **RAY_MENUS,
                       **APPLIED_FIELD_MENUS, **CIRCUIT_MENUS,
                       **CORE_LOSS_MENUS,
                       **PLASTIC_MODELS_MENUS,
                       **THERMOELECTRIC_MENUS,
                       **MOISTURE_MENUS,
                       **FRAME_SPRING_MENUS,
                       **EXPLICIT_CONTACT_MENUS,
                       **TRANSIENT_EDDY3D_MENUS,
                       **PHASE_CHANGE_DOCUMENT_MENUS,
                       **FSI_MENUS,
                       **EXPLICIT_DOCUMENT_MENUS,
                       **COMPRESSIBLE_FLOW_MENUS,
                       **EXPLICIT_CONTACT_CAP_MENUS,
                       **PHASE_FIELD_MENUS,
                       **PARTICIPATING_RADIATION_MENUS,
                       **LAMINATE_FAILURE_MENUS,
                       **CRACK_BAND_MENUS,
                       **SHELL_PATH_MENUS,
                       **FRACTURE_ANGLE_MENUS,
                       **THIN_FILM_MENUS, **THIN_FILM_DOCUMENT_MENUS, **THERMOVISCOUS_MENUS,
                       **EXPLICIT_PLASTICITY_MENUS, **RICHARDS_MENUS, **RICHARDS_DOCUMENT_MENUS,
                       **DESIGN_AMENDMENTS, **COMPRESSIBLE_FLOW_DOCUMENT_MENUS, **MOVING_CONDUCTOR3D_MENUS,
                       **MHD_DUCT_MENUS, **MHD_FLOW_MENUS, **DUCT_HEAT_MENUS, **STATE_SPACE_MENUS,
                       **FRAME_LARGE_DISPLACEMENT_MENUS, **EXPLICIT_PAIR_CONTACT_MENUS,
                       **EXPLICIT_BULK_VISCOSITY_MENUS, **EXPLICIT_ENERGY_CHECK_MENUS, **EHL_MENUS,
                       **ORTHOTROPIC_DOCUMENT_MENUS, **ROTATING_MODES_MENUS, **CYCLIC_MODES_MENUS, **LOW_MACH_MENUS,
                       **SMALL_SIGNAL_MENUS, **POROUS_MENUS, **PLATE_HOLE_MENUS, **MOVING_FRAME_MENUS,
                       **ACOUSTIC_BAND_MENUS, **LAYERED_MENUS, **SOLUTE_MENUS, **EHL_DOCUMENT_MENUS,
                       **PHASE_CHANGE3D_DOCUMENT_MENUS,
                       **FRAME_PLASTIC_MENUS,
                       **FRACTURE3D_DOCUMENT_MENUS,
                       **CONNECTION_MENUS,
                       **LITHIUM_ION_MENUS}.items():
        want = menu + ((CANONICAL_ADDED[base],) if base in CANONICAL_ADDED else ())
        assert units.menu(base) == want, (base, units.menu(base), want)
    for base, menu in DESIGN_AMENDMENTS.items():            # an amendment only adds units to a design menu
        assert menu[:len(DESIGN_MENUS[base])] == DESIGN_MENUS[base], base
    for base, unit in CANONICAL_ADDED.items():
        assert units.quantity(base).unit == unit and unit not in DESIGN_MENUS[base], base
    for base, unit in {**OUTPUT_ONLY, **RAY_OUTPUT_ONLY, **PARTICIPATING_RADIATION_OUTPUT_ONLY, **MHD_DUCT_OUTPUT_ONLY, **DUCT_HEAT_OUTPUT_ONLY, **MHD_FLOW_OUTPUT_ONLY, **PHASE2_OUTPUT_ONLY, **PHASE3_OUTPUT_ONLY, **PHASE3_L3_OUTPUT_ONLY,
                       **AXISYMMETRIC_CHARGE_OUTPUT_ONLY, **MAGNETOSTATICS_OUTPUT_ONLY,
                       **NONLINEAR_MAGNETOSTATICS_OUTPUT_ONLY, **BUCKLING_OUTPUT_ONLY,
                       **STOKES_OUTPUT_ONLY,
                       **GALERKIN_STOKES_OUTPUT_ONLY, **PIEZO_OUTPUT_ONLY, **PERMANENT_MAGNET_OUTPUT_ONLY,
                       **FRACTURE_OUTPUT_ONLY,
                       **VIEW_FACTOR_OUTPUT_ONLY,
                       **STOKES3D_OUTPUT_ONLY,
                       **THERMOVISCOUS_OUTPUT_ONLY, **POROUS_OUTPUT_ONLY, **LAYERED_OUTPUT_ONLY, **SAMPLE_OUTPUT_ONLY, **PLATE_HOLE_OUTPUT_ONLY, **MOVING_FRAME_OUTPUT_ONLY,
                       **FRACTURE3D_OUTPUT_ONLY,
                       **GALERKIN_PIEZO_OUTPUT_ONLY, **GALERKIN_BUCKLING_OUTPUT_ONLY, **TM0_OUTPUT_ONLY, **AXISYMMETRIC_EDDY_OUTPUT_ONLY,
                       **PLATE_OUTPUT_ONLY, **ADAPTIVE_OUTPUT_ONLY, **TOPOLOGY_OUTPUT_ONLY,
                       **PHASE_CHANGE_OUTPUT_ONLY, **PLASTICITY_DOCUMENT_OUTPUT_ONLY,
                       **HYPERELASTICITY_DOCUMENT_OUTPUT_ONLY, **CONTACT_DOCUMENT_OUTPUT_ONLY,
                       **CONTACT2D_DOCUMENT_OUTPUT_ONLY, **PIEZO_MODES_DOCUMENT_OUTPUT_ONLY, **PIEZO_HARMONIC_DOCUMENT_OUTPUT_ONLY,
                       **TOPOLOGY3D_OUTPUT_ONLY, **TOPOLOGY_MMA_OUTPUT_ONLY, **ELECTROCHEMISTRY_OUTPUT_ONLY,
                       **ELECTROCHEMISTRY_DOCUMENT_OUTPUT_ONLY, **POROELASTICITY_OUTPUT_ONLY, **FRAME_OUTPUT_ONLY,
                       **EXPLICIT_DYNAMICS_OUTPUT_ONLY,
                       **MOISTURE_OUTPUT_ONLY,
                       **STRUCTURAL_DYNAMICS_DOCUMENT_OUTPUT_ONLY,
                       **TRANSIENT_FLOW_OUTPUT_ONLY,
                       **TRANSIENT_EDDY3D_OUTPUT_ONLY,
                       **PHASE_FIELD_OUTPUT_ONLY,
                       **LAMINATE_FAILURE_OUTPUT_ONLY,
                       **CRACK_BAND_OUTPUT_ONLY,
                       **SHELL_PATH_OUTPUT_ONLY,
                       **FSI_DOCUMENT_OUTPUT_ONLY,
                       **SHELL_SUPPORT_OUTPUT_ONLY,
                       **RICHARDS_DOCUMENT_OUTPUT_ONLY,
                       **COMPRESSIBLE_FLOW_OUTPUT_ONLY,
                       **MOVING_CONDUCTOR3D_OUTPUT_ONLY,
                       **FLOW3D_LINEAR_OUTPUT_ONLY,
                       **EXPLICIT_CONTACT_IMPULSE_OUTPUT_ONLY,
                       **ROTATING_MODES_OUTPUT_ONLY, **CYCLIC_MODES_OUTPUT_ONLY,
                       **SMALL_SIGNAL_OUTPUT_ONLY, **SOLUTE_OUTPUT_ONLY, **PHASE_CHANGE3D_DOCUMENT_OUTPUT_ONLY,
                       **FRAME_PLASTIC_OUTPUT_ONLY, **FRACTURE3D_DOCUMENT_OUTPUT_ONLY,
                       **LITHIUM_ION_OUTPUT_ONLY,
                       **LOW_MACH_DOCUMENT_OUTPUT_ONLY}.items():
        assert units.menu(base) == (unit,), (base, units.menu(base), unit)
        assert units.quantity(base).places == ("result",) or base in OUTPUT_AND_API, base


def test_harmonic_phasors_and_static_mechanics_summaries():
    for name in ("traction", "body_force_density", "stress", "stress_xx", "displacement", "reaction_force"):
        assert units.quantity(name).complex
    for name in ("maximum_stress", "minimum_stress", "maximum_displacement", "prescribed_displacement"):
        assert not units.quantity(name).complex
    for name in ("mass_proportional_damping_coefficient", "stiffness_proportional_damping_coefficient"):
        assert units.quantity(name).places == ("document", "api", "result")  # mechanics.harmonic3d
        assert convert(f"-1 {units.quantity(name).unit}", name).error.code == "E-DOMAIN"


def test_r11_statistic_names_of_results():
    for name in ("minimum_overlap", "maximum_overlap", "mean_overlap", "maximum_temperature"):
        assert name in units.names() and units.quantity(name).base == name.split("_", 1)[1]
    assert "minimum_overlap_threshold" not in units.names()           # a threshold takes no statistic (4.2)


def test_q_array_string_lists_are_short_vectors():
    assert q_array(["1 m", "2 m", "3 m"], "position") == [1.0, 2.0, 3.0]
    for bad in (["1 m"] * 4, [["1 m"], ["2 m"]], ["1 m"] * 10):
        with pytest.raises(TypeError, match="at most 3 components"):
            q_array(bad, "position")
    assert q_array({"unit": "m", "values": [1] * 10}, "position") == [1.0] * 10
    with pytest.raises(TypeError, match=r"tagged array \{'values': \[...\]\}"):       # no unit for a bare number
        q_array([1, 2, 3, 4], "load_factor")


def test_gauge_and_absolute_marked_pressures_are_not_reexpressed():
    for text in ("2 barg", "2 psig"):
        err = convert(text, "absolute_pressure").error
        assert err.code == "E-UNIT-NOT-ACCEPTED" and err.suggestions == () and "gauge pressure" in err.message, text
    assert convert("2 bara", "youngs_modulus").error.suggestions == ()
    assert q("2 barg", "gauge_pressure") == 2e5 and q("1.2 bara", "absolute_pressure") == 1.2e5


def test_numpy_scalars_and_arrays():
    np = pytest.importorskip("numpy")
    assert q(np.float64(0.3), "poisson_ratio") == 0.3 and type(q(np.float64(0.3), "poisson_ratio")) is float
    assert q(np.float32(0.25), "poisson_ratio") == 0.25                 # read as its exact double
    assert q(np.float32(0.3), "poisson_ratio") == float(np.float32(0.3))
    assert q(np.int64(2), "mode_count") == 2.0
    assert convert(np.float64(1550.0), "length").error.code == "E-UNIT-MISSING"
    assert convert(np.float64(2.0), "mode_count").error.fix.value == 2
    data = np.array([1500.0, 1550.0])
    for values in (data, list(data), data.reshape(1, 2)):
        out = q_array({"unit": "nm", "values": values}, "vacuum_wavelength")
        assert out in ([1.5e-06, 1.55e-06], [[1.5e-06, 1.55e-06]])
    assert length_to_pm(np.float64(0.1), "mm").picometres == 100_000_000
    assert units.pm_to_m(np.int64(100_000_000_000)) == 0.1
    with pytest.raises(TypeError):
        q(np.bool_(True), "poisson_ratio")


def test_pm_to_m_takes_integers_only():
    assert units.pm_to_m(-1) == -1e-12 and units.pm_to_m(2 ** 63 - 1) == float(F(2 ** 63 - 1, 10 ** 12))
    for bad in (2.9, 0.5, "12", True, F(3), Decimal(3)):
        with pytest.raises(TypeError):
            units.pm_to_m(bad)


def _suggestion_corpus():
    numbers = ("1", "0.001", "123456.789", "7", "2.5e-4", "3e5")
    t = tables()
    by_dim = {}                                  # only spellings of the quantity's dimension get suggestions
    for spelling, entry in t["refused"].items():
        if entry["code"] != "E-UNIT-AMBIGUOUS":
            dim = t["units"][entry["fix"]]["dimension"] if "fix" in entry else entry["dimension"]
            by_dim.setdefault(json.dumps(dim, sort_keys=True), []).append(spelling)
    for spelling, unit in t["spellings"].items():
        if spelling == unit or spelling.casefold() != spelling:
            by_dim.setdefault(json.dumps(t["units"][unit]["dimension"], sort_keys=True), []).append(spelling)
    for base in BASES:
        qo = units.quantity(base)
        dim = json.dumps({k: v for k, v in qo.dimension.items() if v}, sort_keys=True)
        texts = [f"{n} {s}" for s in by_dim.get(dim, []) for n in numbers]
        texts += [f"{n} {s.swapcase()}" for s in by_dim.get(dim, []) for n in numbers[:2]]   # case slips
        for text in texts:
            err = convert(text, base).error
            for d in (err,) if err else convert(text, base).diagnostics:
                yield from ((qo, s) for s in d.suggestions if s.si_after is not None)


def test_every_suggestion_converts_to_its_si_after():
    checked = 0
    for qo, s in _suggestion_corpus():
        read = units._parse(s.value, qo, "") if isinstance(s.value, str) else None
        if read is None:
            got = float(units._bare_number(s.value)[0])
        else:
            assert not isinstance(read, units.Diagnostic), (qo.name, s)
            got = float(units._to_canonical(read.number, read.unit or "1", qo))
        assert bits(got) == bits(s.si_after), (qo.name, s)
        checked += 1
    assert checked > 5000


def test_formatting_ignores_the_callers_decimal_context():
    import decimal
    with decimal.localcontext() as ctx:
        ctx.prec = 5
        ctx.traps[decimal.Inexact] = True
        ctx.traps[decimal.Rounded] = True
        assert units.format(0.30000000000000004, "poisson_ratio") == "0.30000000000000004"
        assert units.format(1.2345678912345e-6, "vacuum_wavelength", "nm") == "1234.5678912345 nm"
        s = convert("123456.789 mPa", "youngs_modulus").error.suggestions
        assert [x.value for x in s] == ["123456.789 MPa", "123.456789 Pa"]
        w = length_to_pm("300000000.0000000000004 pm").diagnostics[0]
        assert "300000000.0000000000004 pm" in w.message and "-4e-13 pm" in w.message


def test_format_round_trips_on_every_menu_unit():
    values = (1.0, 0.1 + 0.2, 1 / 3, 2.0 ** -40, 6.02214076e23, 1.5e308, 1.7976931348623157e308, 1e-300, 298.15,
              1.0336557535322433e-22)
    for base in BASES:
        qo = units.quantity(base)
        for unit in qo.menu:
            for x in values:
                text = units.format(x, base, unit)
                number = text if unit == "1" else text.rsplit(" " + unit, 1)[0]
                assert units.normalize(text) == text and (unit == "1" or text.endswith(" " + unit))
                got = float(units._to_canonical(F(Decimal(number)), unit, qo))
                assert bits(got) == bits(x), (base, unit, x, text)
    assert units.format(1.0336557535322433e-22, "temperature", "degC").startswith("-273.149999999999999999999")


def test_long_numbers_are_converted_quickly():
    import time
    start = time.perf_counter()
    err = convert("1." + "3" * 100000 + " mPa", "youngs_modulus").error
    assert err.code == "E-DOMAIN" and time.perf_counter() - start < 10    # 14 s before the fix
    assert err.message == "a number with 100,000 digits after its point; at most 4,300 are read on each side"
    start = time.perf_counter()                 # at the digit bound the number is read and the unit is what is refused
    err = convert("1." + "3" * 4300 + " mPa", "youngs_modulus").error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and time.perf_counter() - start < 10


def test_quantity_objects_are_read_only():
    qo = units.quantity("shear_modulus")
    with pytest.raises(TypeError):
        qo.band["abs_range"][0] = "1e12"
    with pytest.raises(TypeError):
        qo.band["abs_range"] = ["1e12", None]
    with pytest.raises(TypeError):
        qo.domain["min_exclusive"] = "-1"
    assert convert("200 GPa", "shear_modulus").diagnostics == ()


def test_case_look_alikes_name_every_reading():
    err = convert("1 ms/m", "electrical_conductivity").error
    assert err.code == "E-UNIT-UNKNOWN" and [s.value for s in err.suggestions] == ["1 MS/m"]
    assert "MS/m (megasiemens per metre, 1e6 S/m, on the menu)" in err.message
    assert "mS/m (millisiemens per metre, 0.001 S/m, not on the electrical_conductivity menu)" in err.message
    err = convert("1 mpa", "youngs_modulus").error
    assert "MPa (megapascal, 1e6 Pa, on the menu)" in err.message and "mPa (millipascal, 0.001 Pa, refused)" in \
        err.message
    err = convert("1 MW/(m K)", "thermal_conductivity").error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and "megawatt per metre kelvin" in err.message
    assert [(s.value, s.si_before, s.si_after) for s in err.suggestions][0] == ("1 mW/(m K)", 1e6, 1e-3)
    assert "Equal to" not in convert("1 Mm", "length").error.message      # a refused spelling: its own reading


def test_regeneration_repairs_a_broken_table(tmp_path):
    src = Path(units.__file__).resolve().parent
    copy = tmp_path / "physmat"
    copy.mkdir()
    for name in ("__init__.py", "_unit_tables.py", "units.py", "quantities.json"):
        (copy / name).write_bytes((src / name).read_bytes())
    (copy / "unit_tables.json").write_bytes(b"<<<<<<< HEAD\n" + (src / "unit_tables.json").read_bytes())
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "PYTHONSTARTUP")}
    env["PYTHONPATH"] = str(tmp_path)
    command = [sys.executable, "-B", "-m", "physmat._unit_tables"]
    assert subprocess.run(command + ["--check"], cwd=tmp_path, env=env, capture_output=True, timeout=300).returncode == 1
    subprocess.run(command + ["--write"], cwd=tmp_path, env=env, capture_output=True, timeout=300, check=True)
    assert (copy / "unit_tables.json").read_bytes() == (src / "unit_tables.json").read_bytes()
    run = subprocess.run([sys.executable, "-B", "-m", "physmat.units", "--check"], cwd=tmp_path, env=env,
                         capture_output=True, timeout=300)
    assert run.returncode == 0, run.stdout + run.stderr


def test_star_import_keeps_builtins_and_physmat_names():
    assert "format" not in units.__all__ and "names" not in units.__all__
    namespace = {}
    exec("from physmat.units import *", namespace)
    assert "format" not in namespace and "names" not in namespace and "q" in namespace


# ---- phase-2 registry additions and converter API (units and naming, step 2; spec section 6) ----------------------
# Expected values below are written from the spec's R-items, not read from quantities.json.

def test_p2_r1_reader_diagnostic_codes():
    want = {"E-FORMAT": "error", "E-JSON": "error", "E-VALUE-FORM": "error", "E-MATERIAL-UNKNOWN": "error",
            "E-CONTRACT": "error", "W-SHAPE-DROPPED": "warning", "W-PIECE-DROPPED": "warning",
            "I-MESH-CONTROL-RAISED": "info"}
    for code, severity in want.items():
        c = units.DIAGNOSTIC_CODES[code]
        assert c["severity"] == severity and c["en"] and c["ko"], code
        assert units.Diagnostic(code, "a.b", "text").as_dict()["severity"] == severity


def _names(text: str) -> list[str]:
    return text.split()


P2_NAMES = {  # name: (canonical unit, places) for every name R-2..R-22 makes legal
    **{n: ("K", ("document", "material", "api", "result")) for n in _names("prescribed_temperature")},
    "prescribed_electric_potential": ("V", ("document", "api", "result")),
    "prescribed_displacement": ("m", ("document", "api", "result")),
    "evaluation_temperature": ("K", ("api", "result")),
    **{f"{w}_{b}{d}": ("W/m" if d else "W", ("result",))
       for w, b in (("outward", "prescribed_heat_rate"), ("outward", "convective_heat_rate"),
                    ("outward", "reaction_heat_rate"), ("ambient", "convective_heat_rate"),
                    ("maximum", "residual_heat_rate"), ("inward", "electric_power"))
       for d in ("", "_per_depth")},
    **{f"{b}{d}": (u + ("/m" if d else ""), ("result",))
       for b, u in (("heat_rate_imbalance", "W"), ("current_imbalance", "A"), ("electric_power_imbalance", "W"),
                    ("force_imbalance", "N"), ("reaction_current", "A"), ("outward_prescribed_current", "A"),
                    ("residual_current", "A"), ("maximum_residual_current", "A"), ("applied_force", "N"),
                    ("applied_body_force", "N"), ("applied_traction_force", "N"), ("thermal_equivalent_force", "N"),
                    ("residual_force", "N"), ("maximum_residual_force", "N"), ("stiffness_energy_functional", "J"))
       for d in ("", "_per_depth")},
    "applied_force": ("N", ("api", "result")),                          # also the loads of galerkin.plastic_locking
    "relative_electrical_conductivity_change": ("1", ("result",)),
    # the four Sellmeier names gained an api place in L1 commit 3 (physmat.sellmeier_model)
    **{n: ("1", ("material", "api")) for n in _names("strength constant")},
    "resonance_wavelength": ("m", ("material", "api")), "resonance_wavelength_squared": ("m^2", ("material", "api")),
    "effective_index_threshold": ("1", ("document", "api", "result")),
    "bend_origin": ("m", ("document", "api")),
    "minimum_triangle_angle": ("rad", ("result",)),
    "search_mode_count": ("1", ("document", "api", "result")), "returned_mode_count": ("1", ("result",)),
    **{n: ("1", ("document", "api", "result"))
       for n in _names("mode_tracking_margin_threshold cluster_span_tolerance cluster_gap_threshold")},
    **{n: ("1", ("result",)) for n in _names("relative_residual_threshold physical_l2_fraction pml_l2_fraction "
                                             "mean_group_index "
                                             "engineering_shear_elastic_strain_xy "
                                             "engineering_shear_thermal_strain_xy")},
    "maximum_displacement": ("m", ("document", "api", "result")),
    # these four gained an api place in L3 commit 9 of the galerkin step (the public mode functions)
    "mean_effective_index": ("1", ("api", "result")),
    "unnormalized_mode_field": ("1", ("result",)), "unnormalized_electric_field": ("1", ("api", "result")),
    "unnormalized_electric_field_z": ("1", ("api", "result")),
    "unnormalized_electric_field_line_integral": ("m", ("api", "result")),
    "unnormalized_mode_power": ("W", ("result",)),
    "unnormalized_mode_field_square_integral": ("m^2", ("result",)), "unnormalized_field_overlap": ("m^2", ("result",)),
    "mass_normalized_electric_field": ("1/m^(3/2)", ("result",)),
    "mass_normalized_electric_field_line_integral": ("1/m^(1/2)", ("result",)),
}


def test_p2_names_are_legal_with_their_unit_and_places():
    names = set(units.names())
    for name, (unit, places) in P2_NAMES.items():
        assert name in names, name
        qo = units.quantity(name)
        assert (qo.unit, qo.places) == (unit, places), (name, qo.unit, qo.places)
    for name in ("unnormalized_electric_field_x", "evaluation_heat_rate", "prescribed_current_per_depth_x",
                 "maximum_maximum_displacement", "outward_ambient_convective_heat_rate", "node_count", "element_count",
                 "joule_heat_rate_per_depth", "minimum_principal_squared", "near_element_size"):
        assert name not in names, name                      # spec section 6, "not added"
    # registry pin follows the addition: 242 entries and 367 names until L2 commit 5 of the galerkin step
    # added the 7 bases and 2 role names of P3_L2_NAMES, 249 and 376 until L3 commit 9 added the 9 bases of
    # P3_L3_NAMES, 258 and 385 until L3 commit 11d0 added radius (P3_L3_RADIUS), 259 and 386 until the mode
    # TE fraction added te_polarization_fraction (a result fraction), 260 and 387 until the single-point group
    # index added wavelength_step (the step of results.group_index), 261 and 388 until the open-boundary
    # search added pml_search_mode_count; structural modes then added mass_normalized_displacement.
    # Frequency response adds two Rayleigh coefficients; thermal contact adds conductance and nodal heat rate.
    # Axisymmetric electrostatics adds the 4 bases of AXISYMMETRIC_CHARGE_OUTPUT_ONLY.
    # thermal.transient3d's relative residual adds largest_gross_heat_rate (W, output only): 287 and 420 until then.
    # 2D magnetostatics adds the 6 bases of MAGNETOSTATICS_MENUS and MAGNETOSTATICS_OUTPUT_ONLY and the 2 role names
    # reference_ and prescribed_magnetic_vector_potential: 290 and 423 until then. 2D eddy currents add
    # impedance_per_length (EDDY_CURRENT_MENUS): 296 and 431 until then. Nonlinear magnetostatics adds the 10 bases
    # of NONLINEAR_MAGNETOSTATICS_MENUS and NONLINEAR_MAGNETOSTATICS_OUTPUT_ONLY: 297 and 432 until then.
    # Surface radiation adds radiative_heat_rate and its per-depth base (output only, each with an outward name):
    # 307 and 442 until then.
    # Natural convection (merged in the batch) adds natural_convective_heat_rate (output only, with its
    # outward name): 309 and 446 until then.
    # Natural convection in 2D (merged in the batch) adds natural_convective_heat_rate_per_depth (output
    # only, with its outward name): 310 and 448 until then. The simcase natural convection input adds
    # natural_convection_exponent (NATURAL_CONVECTION_MENUS): 311 and 450 until then.
    assert (units.quantity("bond_force").unit, units.quantity("bond_force").places) == ("N", ("result",))
    gross = units.quantity("largest_gross_heat_rate")
    assert (gross.unit, gross.places, dict(gross.domain)) == ("W", ("result",), {"min": "0"})
    # refsol.buckling adds second_moment_of_area, cross_section_area, shear_correction_factor, load_ratio and the
    # outputs critical_force, critical_force_per_length, plate_buckling_coefficient, half_wave_count; refsol.stokes
    # adds pressure, dynamic_viscosity, volumetric_flow_rate(_per_depth), wall_shear_stress, pressure_gradient,
    # wall_velocity, angular_velocity, characteristic_velocity and moment_per_depth: 311 and 450 before both.
    # galerkin.stokes adds viscous_dissipation_per_depth and the role name prescribed_velocity: 329 and 468
    # until then.
    # refsol.piezoelectric adds piezoelectric_stress_coefficient, piezoelectric_strain_coefficient,
    # elastic_compliance and the outputs surface_charge_density, electromechanical_coupling_squared and
    # antiresonant_frequency: 330 and 470 until then.
    # refsol.permanent_magnet_3d adds remanent_flux_density, recoil_relative_permeability and magnetic_moment: 336 and 476 until then.
    # galerkin.acoustics3d adds acoustic_pressure (with prescribed_), speed_of_sound, normal_velocity (with
    # outward_) and specific_acoustic_impedance: 339 and 479 until then.
    # refsol.acoustics adds the outputs particle_velocity, reflection_coefficient, acoustic_wavenumber,
    # discrete_wavenumber, relative_phase_error and accumulated_phase_error: 343 and 485 until then.
    assert units.quantity("acoustic_pressure").complex and units.quantity("specific_acoustic_impedance").complex
    assert units.q("1 Pa s/m", "specific_acoustic_impedance") == 1.0
    # galerkin.fracture adds crack_direction, integration_annulus_radii and the outputs j_integral,
    # opening_stress_intensity_factor, sliding_stress_intensity_factor and energy_release_rate: 349 and 491 until then.
    # refsol.view_factors_2d adds gap, separation, offset, arc_angle, included_angle and view_factor (output only):
    # 355 and 497 until then.
    # The acoustics3d box PML adds pml_absorption_rate: 361 and 503 until then.
    assert units.q("2 1/s", "pml_absorption_rate") == 2.0
    # galerkin.stokes3d adds the output viscous_dissipation: 362 and 504 until then.
    # galerkin.piezoelectric adds electrode_potential (output) and the api place of surface_charge_density:
    # 363 and 505 until then.
    # galerkin enclosure radiation adds enclosure_radiative_heat_rate_per_depth (output only, with its
    # outward name): 364 and 506 until then.
    # simcase thermal natural convection adds natural_convection_exponent: 365 and 508 until then.
    # galerkin.buckling3d adds the input prestress_displacement and the outputs load_factor and
    # buckling_displacement: 366 and 509 until then.
    # Axisymmetric TM0 adds the 4 bases of TM0_OUTPUT_ONLY: 369 and 512 until then.
    # Axisymmetric eddy currents add impedance (AXISYMMETRIC_EDDY_OUTPUT_ONLY): 373 and 516 until then.
    # galerkin's Garofalo creep law adds creep_coefficient, creep_stress_scale,
    # creep_stress_exponent and activation_energy (material and api places): 374 and 517 until then.
    for name, unit in (("creep_coefficient", "1/s"), ("creep_stress_scale", "1/Pa"),
                       ("creep_stress_exponent", "1"), ("activation_energy", "J/mol")):
        assert units.quantity(name).unit == unit and {"material", "api"} <= set(units.quantity(name).places)
    assert units.quantity("activation_energy").places == ("document", "material", "api")   # since species.transport2d
    assert units.q("0.0356 1/MPa", "creep_stress_scale") == 3.56e-08
    assert units.q("67.9 kJ/mol", "activation_energy") == 67900.0
    # galerkin 3D enclosure radiation adds enclosure_radiative_heat_rate (output only, with its outward
    # name) and simcase's axisymmetric eddy-current documents add turn_count (a document count): 378 and
    # 521 until then.
    assert (units.quantity("turn_count").kind, units.quantity("turn_count").places) == ("count", ("document",))
    # galerkin's 2D Coulomb friction contact adds friction_coefficient (api and result): 380 and 524 until then.
    # simcase's mechanics.contact3d documents add its document place (see the end of this test).
    assert units.quantity("friction_coefficient").unit == "1"
    # galerkin.mindlin_plate adds the plate outputs deflection, moment_per_width, shear_force_per_width and
    # transverse_shear_strain (PLATE_MENUS, PLATE_OUTPUT_ONLY) and the result place of rotation: 381 and 525 until then.
    assert units.quantity("rotation").places == ("document", "api", "result")
    # galerkin.laminated_plate adds the outputs extensional_stiffness, coupling_stiffness, bending_stiffness,
    # transverse_shear_stiffness and membrane_force_per_width: 385 and 529 until then.
    # galerkin.plasticity3d adds yield_stress, isotropic_hardening_modulus and kinematic_hardening_modulus
    # (material and api places): 390 and 534 until then. simcase's mechanics.plasticity3d summaries echo them,
    # which adds the result place.
    for name in ("yield_stress", "isotropic_hardening_modulus", "kinematic_hardening_modulus"):
        assert (units.quantity(name).unit, units.quantity(name).places) == ("Pa", ("material", "api", "result"))
    assert units.q("250 MPa", "yield_stress") == 2.5e8
    # galerkin.adaptive adds node_count_limit and marking_fraction (api) and the 8 bases of ADAPTIVE_OUTPUT_ONLY:
    # 393 and 537 until then.
    for name in ADAPTIVE_MENUS:
        assert units.quantity(name).places == ("document", "api"), name
    # galerkin.coupling.transfer3d adds outside_distance_limit (an api length): 403 and 547 until then.
    assert (units.quantity("outside_distance_limit").unit, units.quantity("outside_distance_limit").places) == \
        ("m", ("api",))
    # galerkin.topology_optimization adds the 6 bases of TOPOLOGY_MENUS (api; volume_fraction and design_density also
    # results) and the 3 of TOPOLOGY_OUTPUT_ONLY: 404 and 548 until then.
    # simcase's mechanics.topology3d documents set volume_fraction, filter_radius, penalization_exponent,
    # minimum_stiffness_ratio and move_limit (document places); its summary echoes filter_radius (a result place)
    assert units.quantity("design_density").places == ("api", "result")
    assert units.quantity("volume_fraction").places == ("document", "api", "result")
    assert units.quantity("filter_radius").places == ("document", "api", "result")
    for name in ("penalization_exponent", "minimum_stiffness_ratio", "move_limit"):
        assert units.quantity(name).places == ("document", "api"), name
    # galerkin.phase_change adds volumetric_latent_heat, solidus_temperature, liquidus_temperature (material, api and
    # result) and the outputs liquid_fraction and volumetric_enthalpy: 413 and 557 until then (404 and 548 before both).
    for name in PHASE_CHANGE_MENUS:
        assert units.quantity(name).places == ("material", "api", "result"), name
    # galerkin.random_vibration3d adds base_acceleration_spectral_density and modal_damping_ratio (api and
    # result) and excitation_direction (api): 418 and 562 until then (404 and 548 before all three additions).
    assert (units.quantity("base_acceleration_spectral_density").unit,
            units.quantity("base_acceleration_spectral_density").places) == ("m^2/s^3", ("document", "api", "result"))
    # galerkin.stress_optic adds photoelastic_p11 and photoelastic_p12 (material, api): 421 and 565 until then
    # (404 and 548 before the four additions).
    for name in STRESS_OPTIC_MENUS:
        assert (units.quantity(name).unit, units.quantity(name).places) == ("1", ("material", "api")), name
        # galerkin.cohesive_zone2d adds the cohesive law inputs cohesive_stiffness, cohesive_normal_strength,
    # cohesive_shear_strength, mode_i_fracture_energy, mode_ii_fracture_energy and mixed_mode_exponent (api),
    # control_displacement, damage (with initial_damage and mean_damage) and interface_separation (api and
    # result) and the outputs interface_traction, load_point_displacement, delaminated_length,
    # process_zone_length, dissipated_energy_per_depth, external_work_per_depth, substep_count and
    # dissipation_control_substep_count: 423 and 567
    # until then.
    for name in ("cohesive_stiffness", "cohesive_normal_strength", "mode_i_fracture_energy", "mixed_mode_exponent"):
        # simcase's mechanics.cohesive2d documents add the document and result places, and a
        # document place of control_displacement
        assert units.quantity(name).places == ("document", "api", "result"), name
    assert (units.quantity("cohesive_stiffness").unit, units.quantity("mode_ii_fracture_energy").unit) == ("Pa/m", "N/m")
    assert units.quantity("initial_damage").places == ("api", "result") and units.quantity("damage").kind == "fraction"
    assert units.q("30 MPa", "cohesive_normal_strength") == 3e7 and units.q("1e7 GPa/mm", "cohesive_stiffness") == 1e19
    # simcase's mechanics.plasticity3d documents add plastic_strain, equivalent_plastic_strain (with
    # maximum_equivalent_plastic_strain) and back_stress (results) and load_path_factor (document): 440 and 586
    # until then.
    assert units.quantity("load_path_factor").places == ("document",)
    # simcase's mechanics.hyperelasticity3d documents add deformation_gradient, volume_ratio (with its maximum and
    # minimum), first_piola_kirchhoff_stress and second_piola_kirchhoff_stress (results) and load_step_count
    # (document): 444 and 591 until then.
    assert units.quantity("load_step_count").kind == "count"
    # simcase's mechanics.contact3d documents add contact_pressure (with maximum_contact_pressure), contact_force and
    # contact_area (results) and normal_direction (document), and the result place of gap: 449 and 598 until then.
    assert units.quantity("gap").places == ("document", "api", "result")
    # galerkin.hyperelasticity3d's MooneyRivlin adds c01_fraction (api): 453 and 603 until then.
    assert units.quantity("c01_fraction").kind == "fraction"
    # galerkin.fatigue adds fatigue_strength_coefficient, fatigue_strength_exponent, fatigue_ductility_coefficient,
    # fatigue_ductility_exponent and ultimate_tensile_strength (api), and the api place of plastic_strain: 454 and
    # 604 until then.
    assert units.quantity("plastic_strain").places == ("api", "result")
    assert units.quantity("fatigue_strength_exponent").domain == {"max_exclusive": "0"}
    # physmat's OgdenConstants.uniaxial_nominal_stress adds stretch (api): 459 and 609 until then.
    assert units.quantity("stretch").places == ("api",) and units.quantity("stretch").unit == "1"
    # simcase's mechanics.contact3d friction and mechanics.hyperelasticity3d model keys add the document place of
    # friction_coefficient and c01_fraction, and ogden_relative_weight and ogden_exponent (document): 460 and 610
    # until then.
    assert units.quantity("friction_coefficient").places == ("document", "api", "result")
    assert units.quantity("c01_fraction").places == ("document", "api")
    for name in ("ogden_relative_weight", "ogden_exponent"):
        assert (units.quantity(name).unit, units.quantity(name).places) == ("1", ("document",)), name
    # galerkin.response_spectrum3d adds period, spectral_acceleration, spectral_displacement and
    # zero_period_acceleration (api): 462 and 612 until then.
    for name in RESPONSE_SPECTRUM_MENUS:       # the document places came with mechanics.response_spectrum3d (below)
        assert "api" in units.quantity(name).places, name
    # simcase's piezoelectric.modes3d documents add electromechanical_coupling_factor and modal_assurance_criterion
    # (results): 466 and 616 until then.
    for name in ("electromechanical_coupling_factor", "modal_assurance_criterion"):
        assert (units.quantity(name).unit, units.quantity(name).places) == ("1", ("result",)), name
    # simcase's piezoelectric.harmonic3d documents add admittance (a complex result): 468 and 618 until then.
    assert (units.quantity("admittance").unit, units.quantity("admittance").complex) == ("S", True)
    # galerkin.piezoelectric3d's harmonic loss adds mechanical_loss_factor (material, api): 469 and 619 until then.
    # The summary of an acoustic run with a porous frame that moves repeats the frame's factor (result).
    assert units.quantity("mechanical_loss_factor").places == ("material", "api", "result")
    # simcase's em.magnetostatics3d B-H tables add the document place of magnetic_field (the H column).
    assert units.quantity("magnetic_field").places == ("document", "api", "result")
    # galerkin.topology_optimization3d adds the outputs compliance and compliance_sensitivity: 470 and 620 until then.
    # galerkin.rans adds spalart_allmaras_working_variable (api, result; initial_ and prescribed_ roles) and
    # spalart_allmaras_source (api): 472 and 622 until then.
    assert units.quantity("spalart_allmaras_working_variable").places == ("api", "result")
    assert units.quantity("spalart_allmaras_source").places == ("api",)
    # galerkin.acoustics3d's transient solve adds the initial_ role of acoustic_pressure (real): 626 names until then.
    initial = units.quantity("initial_acoustic_pressure")
    assert (initial.unit, initial.complex, "api" in initial.places) == ("Pa", False, True)
    # galerkin.rotating_machine adds rotor_angle (api, result): 474 and 627 until then.
    # galerkin.level_set adds level_set (api, result; initial_ role), surface_tension and advection_velocity (api):
    # 475 and 628 until then.
    assert units.quantity("level_set").places == ("api", "result")
    assert units.quantity("surface_tension").places == ("api",)
    assert "api" in units.quantity("advection_velocity").places   # document too since species.transport2d
    # galerkin.topology_optimization3d's MMA step adds optimality_residual (output) and optimality_tolerance
    # (api): 478 and 632 until then.
    # galerkin.electrochemistry adds concentration (api, result; initial_, prescribed_ and reference_ roles),
    # diffusion_coefficient, species_flux (inward_), species_source_density, exchange_current_density, the anodic and
    # cathodic transfer coefficients, charge_number, equilibrium_potential (api), species_rate_per_depth (result,
    # inward_) and the api place of electrode_potential: 480 and 634 until then.
    # (simcase's electrochemistry2d kind later adds the document place, below)
    assert units.quantity("prescribed_concentration").places == ("document", "api", "result")
    assert units.quantity("inward_species_flux").unit == "mol/(m^2 s)"
    assert units.quantity("electrode_potential").places == ("document", "api", "result")
    # its porous electrodes add porosity, effective_transport_factor, specific_interfacial_area,
    # current_source_density (api), faradaic_current_per_depth (result) and the prescribed_ role of
    # electrode_potential: 490 and 649 until then.
    assert units.quantity("prescribed_electrode_potential").places == ("document", "api", "result")
    assert units.quantity("faradaic_current_per_depth").places == ("result",)
    # simcase's mechanics.plate2d and mechanics.shell3d documents add material_axis (document) and the document place
    # of thickness, radius and shear_correction_factor (thickness also the result place): 495 and 655 until then.
    assert units.quantity("material_axis").places == ("document",) and units.quantity("material_axis").unit == "1"
    for name in ("thickness", "radius", "shear_correction_factor"):
        assert "document" in units.quantity(name).places, name
    # simcase's rotating_machine2d kind writes rotor angles, sector angles, the rotor speed and the torque band in
    # documents (document places; angular_velocity takes deg/s too) and adds torque and induced_voltage (results):
    # 496 and 656 until then.
    assert units.quantity("rotor_angle").places == ("document", "api", "result")
    for name in ("arc_angle", "radius"):
        assert units.quantity(name).places == ("document", "api"), name
    # em.moving_conductor3d's summary repeats a rotation's angular velocity: it is a result too
    assert units.quantity("angular_velocity").places == ("document", "api", "result")
    assert {"document", "api"} <= set(units.quantity("angular_velocity").places)     # and a result later, below
    assert units.quantity("torque").places == ("result",) and units.quantity("induced_voltage").places == ("result",)
    # its convection adds cell_peclet_number (result, with the maximum_ statistic): 498 and 658 until then.
    assert units.quantity("maximum_cell_peclet_number").places == ("result",)
    # simcase's electrochemistry2d kind gives the document place to the engine's inputs and to electrical_conductivity
    # (a porous electrode's solid phase in a physics entry), the minimum_ and maximum_ statistics to concentration,
    # and adds stoichiometric_number, reaction_order, electron_number (document), overpotential (result, maximum_),
    # relative_charge_balance and relative_species_balance (results): 499 and 660 until then.
    for name in ("concentration", "diffusion_coefficient", "species_flux", "exchange_current_density",
                 "anodic_transfer_coefficient", "cathodic_transfer_coefficient", "charge_number",
                 "equilibrium_potential", "electrode_potential", "porosity", "effective_transport_factor",
                 "specific_interfacial_area", "electrical_conductivity", "stoichiometric_number", "reaction_order",
                 "electron_number"):
        assert "document" in units.quantity(name).places, name
    assert units.quantity("electron_number").kind == "count"
    assert units.quantity("maximum_overpotential").places == ("result",)
    assert {"minimum_concentration", "maximum_concentration"} <= names
    # refsol.poroelasticity adds permeability, biot_coefficient and storage_coefficient (api) and pore_pressure
    # (output): 505 and 669 until then.
    # galerkin's porous flow and poroelasticity add the bases of POROELASTICITY_MENUS and POROELASTICITY_OUTPUT_ONLY,
    # the roles prescribed_ and initial_pore_pressure and the outward_ direction of volumetric_flow_rate_per_depth:
    # 509 and 673 until then.
    # galerkin.frame3d adds 18 entries (section dimensions, torsion_constant, line_force_density, section forces,
    # nodal moments and the mode outputs; FRAME_MENUS, FRAME_OUTPUT_ONLY) and an api place for moment: 522 and 691
    # until then.
    # The connections of simcase's 3D solids give moment, axial_force, adjustment, mass and rotational_inertia a place in
    # documents.
    for name in ("moment", "axial_force", "adjustment", "mass"):
        assert units.quantity(name).places == ("document", "api", "result"), name
    assert units.quantity("rotational_inertia").places == ("document", "api")
    # galerkin.non_newtonian adds shear_rate (api, result; reference_ role), equivalent_stress (output), the
    # viscosity-law parameters zero_shear_viscosity, infinite_shear_viscosity, plastic_viscosity, flow_behavior_index,
    # transition_exponent, rate_exponent, time_constant, regularization_time and activation_temperature (material,
    # api), and the reference_, minimum_ and maximum_ roles of dynamic_viscosity: 540 and 709 until then.
    for name, unit in (("shear_rate", "1/s"), ("zero_shear_viscosity", "Pa s"), ("flow_behavior_index", "1"),
                       ("regularization_time", "s"), ("activation_temperature", "K")):
        assert units.quantity(name).unit == unit
    assert units.quantity("equivalent_stress").places == ("result",)
    assert units.quantity("minimum_dynamic_viscosity").unit == "Pa s"
    assert units.q("2 ms", "time_constant") == 0.002
    # refsol.reacting_species adds first_order_rate_constant (api): 551 and 724 until then.
    assert units.quantity("first_order_rate_constant").unit == "1/s"
    assert "api" in units.quantity("first_order_rate_constant").places   # document too since species.transport2d
    # simcase's porous kinds add the document place of pore_pressure, volumetric_flux and fluid_source_density
    # and the mean_ statistic of displacement (mean_displacement and its components, results): 552 and 725 until
    # then.
    for name in ("prescribed_pore_pressure", "initial_pore_pressure", "inward_volumetric_flux", "fluid_source_density"):
        assert "document" in units.quantity(name).places, name
    assert units.quantity("mean_displacement").unit == "m"
    # galerkin.explicit_dynamics3d adds the six bases of EXPLICIT_DYNAMICS_MENUS and EXPLICIT_DYNAMICS_OUTPUT_ONLY:
    # 552 and 730 until then.
    # galerkin.semiconductor adds the 18 bases of SEMICONDUCTOR_MENUS and the inward_ names of its two carrier
    # currents: 558 and 736 until then.
    for name in ("inward_electron_current_per_depth", "inward_hole_current_per_depth"):
        assert units.quantity(name).places == ("result",), name
    assert units.quantity("electron_mobility").places == ("material", "api")
    assert units.q("1400 cm^2/(V s)", "electron_mobility") == 0.14
    assert units.q("1e16 1/cm^3", "donor_concentration") == 1e22
    # simcase's frame documents add station_displacement and station_rotation (results), orientation_vector and
    # station_count (document; FRAME_DOCUMENT_MENUS), the maximum_ statistic of normal_stress, and document places
    # for the section dimensions, torsion_constant, line_force_density and applied_moment: 576 and 756 until then.
    for name in ("width", "flange_thickness", "cross_section_area", "second_moment_of_area", "torsion_constant",
                 "line_force_density", "applied_moment"):
        assert "document" in units.quantity(name).places, name
    assert units.quantity("maximum_normal_stress").places == ("result",)
    # simcase's mechanics.finite_strain_plasticity3d documents save the plastic metric inverse_plastic_right_cauchy_green
    # (a result): 580 and 761 until then.
    assert units.quantity("inverse_plastic_right_cauchy_green").places == ("result",)
    # galerkin.particle_tracing adds particle_charge, particle_mass, particle_diameter and particle_density (api):
    # 581 and 762 until then.
    for name in PARTICLE_MENUS:
        assert "api" in units.quantity(name).places, name
    # galerkin.ray_tracing adds ray_direction, path_length (api, result; maximum_ statistic), step_length (api) and
    # optical_path_length (result): 585 and 766 until then.
    assert "api" in units.quantity("maximum_path_length").places
    assert units.quantity("optical_path_length").places == ("result",)
    # galerkin's 2D and axisymmetric eddy currents add applied_magnetic_flux_density (api, complex vector): 589 and
    # 771 until then. simcase's em.eddy_current2d documents read it.
    applied = units.quantity("applied_magnetic_flux_density")
    assert (applied.unit, applied.places, applied.rank, applied.complex) == ("T", ("document", "api"), ("vector",), True)
    # galerkin.core_loss adds core_loss_density, hysteresis_loss_density and excess_loss_density (api, result; reference_
    # role), classical_loss_density and periodicity_gap (results), frequency_exponent and flux_density_exponent (api) and
    # the reference_ role of magnetic_flux_density: 590 and 772 until then.
    for name in ("core_loss_density", "reference_hysteresis_loss_density", "reference_excess_loss_density"):
        assert (units.quantity(name).unit, "api" in units.quantity(name).places) == ("W/m^3", True), name
    assert units.quantity("reference_magnetic_flux_density").unit == "T"
    # galerkin's Chaboche and Drucker-Prager solvers take eight new quantities: 597 and 783 until then.
    for name in PLASTIC_MODELS_MENUS:
        assert units.quantity(name).places == ("material", "api", "result"), name
    # galerkin.circuit_eddy_current's diodes and switches add blocking_resistance (api): 605 and 791 until then.
    assert units.quantity("blocking_resistance").places == ("document", "api")
    # galerkin.thermoelectric3d takes the Seebeck coefficient and the electrical contact conductance: 606 and
    # 792 until then.
    assert units.quantity("seebeck_coefficient").places == ("material", "document", "api", "result")
    assert units.quantity("electrical_contact_conductance").places == ("document", "api", "result")
    # galerkin.moisture3d adds moisture_concentration (api, result; saturated_ role), hygroscopic_expansion_coefficient
    # (api), moisture_mass, exposure_mass and moisture_mass_rate (results; inward_ rate), and three roles of
    # relative_humidity, now also a result: 606 and 792 until then.
    assert units.quantity("saturated_moisture_concentration").unit == "kg/m^3"
    assert "result" in units.quantity("relative_humidity").places
    # galerkin.plate_shell_buckling adds reversed_load_factor (a result) and the api place of membrane_force_per_width:
    # 606 and 792 until then.
    assert units.quantity("reversed_load_factor").places == ("result",)
    # (simcase's mechanics.plate_buckling2d documents add the document place of membrane_force_per_width)
    assert units.quantity("membrane_force_per_width").places == ("document", "api", "result")
    # simcase's mechanics.response_spectrum3d and mechanics.random_vibration3d documents and results.fatigue add nine
    # results (STRUCTURAL_DYNAMICS_DOCUMENT_OUTPUT_ONLY), document places for the base excitation, the spectra and
    # the modal damping, and material places for the S-N constants: 606 and 792 until then.
    for name in ("excitation_direction", "period", "spectral_acceleration", "spectral_displacement",
                 "zero_period_acceleration", "modal_damping_ratio"):
        assert units.quantity(name).places == ("document", "api", "result"), name
    for name in ("fatigue_strength_coefficient", "fatigue_strength_exponent", "ultimate_tensile_strength"):
        assert units.quantity(name).places == ("material", "api", "result"), name
    # The modal parts, the missing-mass parts and the RMS of a field are role words of the field's own quantity.
    for name, unit in (("modal_displacement", "m"), ("modal_frequency", "Hz"),
                       ("missing_mass_stress", "Pa"), ("modal_base_shear", "N"),
                       ("cumulative_effective_mass_ratio", "1"), ("rms_acceleration", "m/s^2")):
        assert units.quantity(name).unit == unit and not units.quantity(name).complex, name
    # flow.navier_stokes2d reports the Reynolds number of a pipe or channel: 606 and 792 until then.
    for name in ("hydraulic_diameter", "reynolds_number"):
        assert units.quantity(name).places == ("result",), name
    # galerkin.frame3d's springs add translational_spring_stiffness and rotational_spring_stiffness (document, api)
    # and spring_force and spring_moment (results; FRAME_SPRING_MENUS): 581 and 762 until then.
    assert units.quantity("rotational_spring_stiffness").places == ("document", "api")
    # galerkin's transient Navier-Stokes boundary fields and simcase's transient flow documents add wall_force and
    # wall_force_per_depth (results): 585 and 766 until then.
    assert units.quantity("wall_force").places == ("result",) and units.quantity("wall_force").unit == "N"
    assert units.quantity("wall_force_per_depth").unit == "N/m"
    # explicit-dynamics contact adds the four bases of EXPLICIT_CONTACT_MENUS and the statistic name minimum_gap:
    # 587 and 768 until then.
    # simcase's em.transient_eddy3d documents add backward_euler_step_count (document; TRANSIENT_EDDY3D_MENUS), the
    # maximum_ statistic of magnetic_flux_density, and source_work and relative_energy_balance (results): 591 and 773
    # until then.
    assert units.quantity("backward_euler_step_count").places == ("document",)
    assert "result" in units.quantity("maximum_magnetic_flux_density").places
    assert units.quantity("source_work").places == units.quantity("relative_energy_balance").places == ("result",)
    # simcase's mechanics.contact2d documents add contact_force_per_depth, tangential_traction, slip and
    # slip_increment (results): 594 and 777 until then.
    for name, unit in (("contact_force_per_depth", "N/m"), ("tangential_traction", "Pa"), ("slip", "m"),
                       ("slip_increment", "m")):
        assert (units.quantity(name).unit, units.quantity(name).places) == (unit, ("result",)), name
    # simcase's thermal.phase_change2d documents save latent_heat_per_depth, sensible_heat_per_depth, melted_area and
    # melted_length (results): 598 and 781 until then.
    for name in ("latent_heat_per_depth", "sensible_heat_per_depth", "melted_area", "melted_length"):
        assert units.quantity(name).places == ("result",), name
    # galerkin.species_transport adds mass_transfer_coefficient, reaction_enthalpy, concentration_tolerance (api)
    # and the bulk_ role of concentration: 602 and 785 until then.
    assert units.quantity("bulk_concentration").unit == "mol/m^3"
    # galerkin.fsi's transient coupling adds solid_mass_density (material, api) and solid_velocity (api, with the
    # initial_ role): 605 and 789 until then.
    assert units.quantity("solid_mass_density").unit == "kg/m^3"
    assert units.quantity("initial_solid_velocity").unit == "m/s"
    # simcase's mechanics.explicit_dynamics3d documents add maximum_element_steps (document;
    # EXPLICIT_DOCUMENT_MENUS): 607 and 792 until then.
    # galerkin.compressible_flow adds heat_capacity_ratio, specific_gas_constant, total_pressure, total_temperature,
    # end_time, courant_number and translation (api), the api place and initial_ role of pressure and the initial_
    # role of mass_density: 608 and 793 until then.
    for name in COMPRESSIBLE_FLOW_MENUS:
        assert "api" in units.quantity(name).places, name   # material or document places since flow.compressible2d
    assert units.quantity("initial_pressure").places == ("document", "api", "result")
    assert "api" in units.quantity("initial_mass_density").places
    # generalized-alpha for galerkin.fsi's solid adds spectral_radius (api): 615 and 802 until then.
    assert units.quantity("spectral_radius").unit == "1"
    # the contact step cap of explicit dynamics adds contact_step_limit (api) and contact_step_product (result):
    # 619 and 807 until then.
    # simcase's species.transport2d adds the zeroth-, second- and third-order rate constants and the four surface
    # ones (document, api) and the document place of the first-order constant, mass_transfer_coefficient,
    # reaction_enthalpy, activation_energy, concentration_tolerance and advection_velocity: 618 and 805 until then.
    for name in ("first_order_rate_constant", "mass_transfer_coefficient", "reaction_enthalpy",
                 "concentration_tolerance", "second_order_rate_constant",
                 "surface_first_order_rate_constant"):
        assert units.quantity(name).places == ("document", "api"), name
    assert units.quantity("third_order_rate_constant").unit == "m^6/(mol^2 s)"
    assert units.quantity("reaction_rate_density").places == ("result",)
    # galerkin.phase_field_fracture2d adds critical_energy_release_rate, length_scale, residual_stiffness,
    # damage_tolerance, energy_tolerance and staggered_iteration_limit (api) and fracture_energy_per_depth (output):
    # 626 and 813 until then.
    assert units.quantity("fracture_energy_per_depth").places == ("result",)
    # simcase's mechanics.phase_field_fracture2d documents add the depth total fracture_energy (a result) and document
    # places for length_scale, residual_stiffness, damage_tolerance, energy_tolerance and staggered_iteration_limit
    # (critical_energy_release_rate becomes a material property): 633 and 820 until then.
    assert units.quantity("fracture_energy").places == ("result",)
    assert "material" in units.quantity("critical_energy_release_rate").places
    for name in ("length_scale", "residual_stiffness", "damage_tolerance", "energy_tolerance",
                 "staggered_iteration_limit"):
        assert "document" in units.quantity(name).places, name
    # the Boussinesq buoyancy of a fluid adds isobaric_expansion_coefficient (material, api, result): 659 and 851
    # until then.
    assert units.quantity("isobaric_expansion_coefficient").band["range"] == ("-1e-4", "2e-2")
    # galerkin.participating_radiation adds the three bases of PARTICIPATING_RADIATION_MENUS (api; the heat source also
    # a result) and the three of PARTICIPATING_RADIATION_OUTPUT_ONLY: 659 and 851 until then.
    # simcase's thermal.participating_radiation2d adds polar_direction_count and azimuthal_direction_count (document) and
    # the material and document places of the two coefficients: 665 and 857 until then.
    for name in ("absorption_coefficient", "scattering_coefficient"):
        assert units.quantity(name).places == ("material", "document", "api"), name
    assert units.quantity("radiative_heat_source_density").places == ("api", "result")
    assert units.q("2 1/cm", "absorption_coefficient") == 200.0
    # galerkin.laminate_failure adds six ply strengths, tsai_wu_interaction and Puck's two inclinations and the two
    # stiffness retentions (api), failure_index, mechanical_reserve_factor, fracture_angle and the first-ply and
    # ultimate load factors (results), and the api place of membrane_force_per_width and
    # moment_per_width: 659 and 851 until then.
    # simcase's laminate documents add the document place of every one of them.
    for name in LAMINATE_FAILURE_MENUS:
        assert units.quantity(name).places == ("document", "api"), name
    # (the document place of membrane_force_per_width is simcase's mechanics.plate_buckling2d, above)
    assert units.quantity("moment_per_width").places == ("api", "result")
    # galerkin.laminate_failure.solve_progressive_shell adds load_factor_window (api): 675 and 867 until then.
    # galerkin.thin_film adds eight quantities, pressure's api place and prescribed_ role, and wall_velocity's vector rank: 659 and 851
    for name in ("cavitation_pressure", "film_gap_rate", "mean_free_path", "accommodation_coefficient", "prescribed_film_fraction",
                 "initial_film_fraction", "prescribed_pressure"):
        assert "api" in units.quantity(name).places, name
    for name in ("film_friction_force", "film_stiffness", "film_damping_coefficient"):
        assert units.quantity(name).places == ("result",), name
    # simcase's flow.thin_film2d documents add radial_clearance, eccentricity_ratio, gap_gradient, attitude_angle and sommerfeld_number, the
    # document places of the engine's inputs, and kPa, MPa, bar and psi for pressure and cavitation_pressure: 667 and 862 until then.
    for name in ("radial_clearance", "eccentricity_ratio", "gap_gradient", "prescribed_pressure", "wall_velocity", "mean_free_path"):
        assert "document" in units.quantity(name).places, name
    assert units.quantity("attitude_angle").places == units.quantity("sommerfeld_number").places == ("result",)
    # galerkin.thermoviscous_acoustics adds bulk_viscosity (material, api) and nine results: 660 and 852 until then.
    assert units.quantity("bulk_viscosity").places == ("material", "api")
    for name in THERMOVISCOUS_OUTPUT_ONLY:
        assert units.quantity(name).places == ("result",), name
    # explicit-dynamics J2 plasticity adds the four bases of EXPLICIT_PLASTICITY_MENUS, and equivalent_plastic_strain
    # gains the api place (the strain column of TabularHardening): 659 and 851 until then.
    # simcase's mechanics.explicit_dynamics3d documents read a material's J2 hardening: equivalent_plastic_strain,
    # flow_stress (its flow_stress_table), saturation_stress and saturation_rate gain the material place ("api",
    # "result" and "api" until then).
    assert units.quantity("equivalent_plastic_strain").places == ("material", "api", "result")
    for name in ("flow_stress", "saturation_stress", "saturation_rate"):
        assert units.quantity(name).places == ("material", "api"), name
    # galerkin.thermoviscous_acoustics adds bulk_viscosity (material, api) and fifteen results: 660 and 852 until then.
    # simcase's fsi.steady2d and fsi.transient2d documents add kinetic_energy_per_depth, kinetic_energy_flux_per_depth
    # and interface_power_per_depth (results) and the document place of spectral_radius: 634 and 821 until then.
    # and load_power_per_depth (the energy check's load power, a result) with W-FSI-ENERGY.
    for name in ("kinetic_energy_per_depth", "kinetic_energy_flux_per_depth", "interface_power_per_depth",
                 "load_power_per_depth"):
        assert units.quantity(name).places == ("result",), name
    assert units.quantity("spectral_radius").places == ("document", "api")
    # simcase's semiconductor.steady2d documents name the gate's work function from the intrinsic level,
    # gate_work_function_from_midgap (a document place; work_function_difference stays the engine keyword):
    # 721 and 916 until then.
    assert units.quantity("gate_work_function_from_midgap").places == ("document",)
    # galerkin.shell adds support_force and support_moment (results): 741 and 993 until then.
    # galerkin.species_transport bounds its steps and takes the times no step crosses (time_step_limit,
    # breakpoint_times; api): 743 and 995 until then.
    assert units.quantity("breakpoint_times").places == ("api",)
    # galerkin.richards adds the 12 bases of RICHARDS_MENUS and the roles prescribed_ and initial_pressure_head:
    # 745 and 997 until then.
    assert {"prescribed_pressure_head", "initial_pressure_head"} <= names
    # simcase's flow.richards2d documents add rainfall_rate (a document input), water_content, degree_of_saturation and
    # cumulative_inflow_per_depth (results) and the statistic maximum_pressure_head; pressure_head, gravity_direction,
    # head_tolerance and residual_tolerance gain the document place: 757 and 1011 until then.
    assert "maximum_pressure_head" in names and units.quantity("pressure_head").places == ("document", "api", "result")
    for name in ("gravity_direction", "head_tolerance", "residual_tolerance"):
        assert units.quantity(name).places == ("document", "api"), name
    # the air-entry form of the van Genuchten-Mualem law adds air_entry_head (a material and api name): 761 and 1016
    # until then.
    assert units.quantity("air_entry_head").places == ("material", "api")
    # galerkin.electrochemistry reports the rounding floor of its current rows over their scale,
    # rounding_floor_excess (a result place): 762 and 1017 until then.
    assert units.quantity("rounding_floor_excess").places == ("result",)
    # the viscous stage of galerkin.compressible_flow adds sutherland_temperature and prandtl_number (api): 745 and
    # 1018 until then.
    # 997 until then; its mass-flux inlet adds mass_flux (api): 765 and 1020 until then.
    # simcase's flow.compressible2d adds flow_direction, maximum_cell_steps and maximum_steps (document) and
    # mach_number, density_residual and boundary_impulse_per_depth (results); heat_capacity_ratio and
    # specific_gas_constant gain the material place, total_pressure, total_temperature, end_time, courant_number and
    # translation the document place, and courant_number its upper bound 1: 748 and 1000 until then.
    for name in ("heat_capacity_ratio", "specific_gas_constant"):
        assert units.quantity(name).places == ("material", "api"), name
    for name in ("total_pressure", "total_temperature"):
        assert units.quantity(name).places == ("document", "api"), name
    # the result place: flow.richards2d's solute row reports maximum_courant_number
    assert units.quantity("courant_number").places == ("document", "api", "result")
    # translation gains the result place with mechanics.contact3d's large sliding (a rigid surface's translation in
    # every row of the path result): ("document", "api") until then.
    assert units.quantity("translation").places == ("document", "api", "result")
    assert units.quantity("end_time").places == ("document", "api", "result")   # result: the tracing documents
    for name in COMPRESSIBLE_FLOW_DOCUMENT_MENUS:
        assert units.quantity(name).places == ("document",), name
    for name in COMPRESSIBLE_FLOW_OUTPUT_ONLY:
        assert units.quantity(name).places == ("result",), name
    # simcase's em.moving_conductor3d documents add axis_direction (document), lorentz_force, lorentz_torque and
    # magnetic_peclet_number (results): 745 and 997 until then.
    assert units.quantity("axis_direction").places == ("document",)
    for name in ("lorentz_force", "lorentz_torque", "magnetic_peclet_number"):
        assert units.quantity(name).places == ("result",), name
    # galerkin.laminate_crack_band adds the five fracture energies of a ply, tooth_count and end_load_ratio (api) and
    # load_carried, released_energy, fiber_damage, matrix_damage, size_ratio, strength_factor and intact_load (results): 776
    # and 1031 until then.
    # simcase's mechanics.laminate_damage2d documents add the document place of the seven inputs and the result
    # parallel_cracks: 790 and 1045 until then.
    for name in CRACK_BAND_MENUS:
        assert units.quantity(name).places == ("document", "api"), name
    # galerkin.mhd_duct adds the first two bases of MHD_DUCT_MENUS and the three of MHD_DUCT_OUTPUT_ONLY (axial_velocity also as
    # a mean), the result place of pressure_gradient and the api place of volumetric_flow_rate: 791 and 1046 until then.
    # The document place of these two and of the next two came with flow.mhd_duct2d and flow.mhd2d.
    for name in ("pressure_gradient", "volumetric_flow_rate"):
        assert units.quantity(name).places == ("document", "api", "result")
    for name in ("wall_sheet_conductance", "spanwise_electric_field"):
        assert "document" in units.quantity(name).places
    # galerkin.mhd adds spanwise_electric_field (api, result): 796 and 1052 until then.
    assert units.quantity("spanwise_electric_field").places == ("document", "api", "result")
    # the thin walls of galerkin.mhd3d add wall_joule_power (result): 797 and 1053 until then.
    # galerkin.property_laws takes the prandtl_number (band 0.6 to 1e4) and the sutherland_temperature that
    # galerkin.compressible_flow registered; S = 0 is a law, so its lower bound is inclusive.
    for name in ("prandtl_number", "sutherland_temperature"):
        assert units.quantity(name).places == ("material", "api"), name       # material: thermal.low_mach_buoyant2d
    assert units.quantity("prandtl_number").unit == "1" and units.quantity("sutherland_temperature").unit == "K"
    # galerkin.species_transport's result reports the bound of each output interval and the steps the time-data probe
    # cut (result): 798 and 1054 until then
    assert units.quantity("time_step_limit").places == ("api", "result")
    assert units.quantity("probe_cut_steps").places == ("result",)
    # galerkin's 3D flow results add linear_iterations and linear_relative_residual (results): 721 and 916 until then.
    assert units.quantity("linear_iterations").places == ("result",)
    # galerkin.duct_heat adds the five bases of its tables, two of them also as a maximum with temperature_rise: 798 and
    # 1054 until then.
    assert units.quantity("maximum_temperature_rise").unit == units.quantity("maximum_wall_temperature_rise").unit == "K"
    # galerkin.state_space3d adds time_range (api, result): 798 and 1054 until then.
    assert units.quantity("time_range").places == ("api", "result")
    # simcase's mechanics.state_space3d documents add load_direction (document) and the document place of
    # modal_damping_ratio: 807 and 1065 until then.
    assert units.quantity("load_direction").places == ("document",)
    assert units.quantity("modal_damping_ratio").places == ("document", "api", "result")
    # simcase's mechanics.frame_large_displacement3d documents add end_force, end_moment and
    # critical_point_load_factor (results): 745 and 997 until then.
    for name in ("end_force", "end_moment", "critical_point_load_factor"):
        assert units.quantity(name).places == ("result",), name
    # and critical_point_displacement, the nodal displacement at each critical point (a result): 811 and 811 until
    # then.
    assert units.quantity("critical_point_displacement").places == ("result",)
    # and negative_eigenvalue_count, the number of negative eigenvalues of the symmetric tangent at each state, -1
    # where not determined (a result): 812 and 812 until then.
    assert units.quantity("negative_eigenvalue_count").places == ("result",)
    # contact between deformable bodies in explicit dynamics adds contact_frequency (result): 798 and 1054 until then.
    assert units.quantity("contact_frequency").places == ("result",)
    # bulk viscosity in explicit dynamics adds linear_bulk_viscosity_coefficient and
    # quadratic_bulk_viscosity_coefficient (api; document too since artificial_viscosity) and viscous_dissipated_energy (result): 799 and 1055 until then.
    assert units.quantity("viscous_dissipated_energy").places == ("result",)
    assert units.quantity("linear_bulk_viscosity_coefficient").places == ("document", "api")
    assert units.quantity("quadratic_bulk_viscosity_coefficient").places == ("document", "api")
    # the energy balance warning of explicit dynamics adds largest_energy_balance_error, its time and energy_scale
    # (results): 802 and 1058 until then.
    assert units.quantity("energy_scale").places == ("result",)
    # galerkin.elastohydrodynamic adds reduced_radius, inlet_length and pressure_viscosity_coefficient (api),
    # hertz_pressure and film_friction_force_per_depth (results): 799 and 1055 until then.
    assert units.quantity("hertz_pressure").places == ("result",) != units.quantity("reduced_radius").places
    # explicit dynamics adds contact_impulse (result), the averaged contact force of the documents: 805 and 1061 until
    # then.
    assert units.quantity("contact_impulse").places == ("result",)
    # simcase's orthotropic records add orthotropic_poisson_ratio (document): 625 and 868 until then.
    # galerkin.cohesive_zone3d adds delaminated_area and process_zone_area (results): 625 and 868 until then.
    assert units.quantity("delaminated_area").places == ("result",)
    # simcase's mechanics.cohesive2d documents add load_pattern_weight (document): 628 and 871 until then.
    assert units.quantity("load_pattern_weight").places == ("document",)
    # galerkin.cohesive_zone3d adds softening_zone_element_count (result): 629 and 872 until then.
    assert units.quantity("softening_zone_element_count").places == ("result",)
    # simcase's em.electrostatic_actuation2d documents take maximum_travel and report travel: 628 and 871 until then.
    assert units.quantity("maximum_travel").places == ("document", "result") and units.quantity("travel").unit == "1"
    # simcase's tracing documents add PARTICLE_OUTPUT_ONLY and path_position (results) and document places for the
    # particles' properties, advection_velocity, ray_direction and path_length: 631 and 875 until then.
    for name in PARTICLE_MENUS:
        assert units.quantity(name).places == ("document", "api"), name
    for name in ("advection_velocity", "ray_direction", "maximum_path_length"):
        assert units.quantity(name).places == ("document", "api", "result"), name
    for name in PARTICLE_OUTPUT_ONLY:
        assert units.quantity(name).places == ("result",), name
    # mechanics.rotating_modes3d adds six entries, the result place of angular_velocity, and complex modes: 638 and
    # 882 until then.
    assert units.quantity("angular_velocity").places == ("document", "api", "result")
    assert units.quantity("mass_normalized_displacement").complex
    # the saved arrays of em.electrostatic_actuation2d: its curve, and the modes with and without a voltage. 638 and 882 until then.
    for name, unit in {"curve_electric_potential": "V", "curve_travel": "1", "curve_charge_per_depth": "C/m",
                       "curve_electric_force_per_depth": "N/m", "electric_force_per_depth": "N/m", "unbiased_frequency": "Hz"}.items():
        assert "document" not in units.quantity(name).places and units.quantity(name).unit == unit, name
    assert units.quantity("modal_electric_potential").unit == "V"
    # galerkin.low_mach_buoyant_flow adds thermodynamic_pressure (Pa; api, result) and the role word fill, which names
    # its fill state fill_absolute_pressure and fill_temperature (api): 845 and 1110 until then.
    assert units.quantity("thermodynamic_pressure").unit == "Pa"
    assert units.quantity("thermodynamic_pressure").places == ("document", "api", "result")
    for name, base in (("fill_absolute_pressure", "absolute_pressure"), ("fill_temperature", "temperature")):
        assert units.quantity(name).unit == units.quantity(base).unit and "api" in units.quantity(name).places, name
    # galerkin.semiconductor's small-signal analysis adds the eight bases of SMALL_SIGNAL_MENUS and
    # SMALL_SIGNAL_OUTPUT_ONLY (all outputs): 846 and 1113 until then.
    assert units.quantity("corner_frequency").places == ("result",)
    # the atmospheric boundary and the water level of galerkin.richards add the role words critical_ and ponding_ of
    # pressure_head, the direction word potential_inward_ of volumetric_flux and the role word water_level_ of height
    # (no new base): 854 and 1121 until then.
    for name in ("critical_pressure_head", "ponding_pressure_head", "potential_inward_volumetric_flux"):
        assert "api" in units.quantity(name).places, name
    assert units.quantity("potential_inward_volumetric_flux").rank == ("scalar",)
    # simcase's flow.richards2d atmospheric and water-level documents add the direction word potential_outward_ of
    # volumetric_flux (the evaporation potential, a document input) and mm/h on its menu, and on existing result bases
    # potential_inward_ and the roles runoff_, unmet_evaporation_ and seepage_ of volumetric_flow_rate_per_depth and
    # runoff_ of fluid_volume_per_depth (no new base): 854 and 1125 until then.
    assert "document" in units.quantity("potential_outward_volumetric_flux").places
    for name in ("potential_inward_volumetric_flow_rate_per_depth", "runoff_volumetric_flow_rate_per_depth",
                 "unmet_evaporation_volumetric_flow_rate_per_depth", "seepage_volumetric_flow_rate_per_depth",
                 "runoff_fluid_volume_per_depth"):
        assert units.quantity(name).places == ("result",), name
    # Post hoc (review): the engine's level is the role word water_level_ of the new signed base elevation (m, cm; no
    # domain, measured along -gravity from the origin), since height's domain refused a level at or below the origin:
    # 854 and 1131 until then.
    assert units.quantity("water_level_elevation").places == ("document", "api")
    assert units.quantity("elevation").domain is None and convert("-2.5 m", "water_level_elevation").value == -2.5
    # flow.richards2d's level key follows (water_level_elevation; water_level_height is refused with a hint), and
    # height loses the role water_level_: 855 and 1133 until then.
    assert "water_level_height" not in names
    # galerkin.porous_acoustics adds six material parameters and two results, simcase its
    # documents' sound_absorption_coefficient (a result) and the material and result places of porosity: 772 and 1027 until then.
    for name in POROUS_MENUS:                            # a result place too: a 3D summary echoes the materials
        assert units.quantity(name).places == ("material", "api", "result"), name
    assert units.quantity("porosity").places == ("material", "document", "api", "result")
    for name in POROUS_OUTPUT_ONLY:
        assert units.quantity(name).places == ("result",), name
    # galerkin.perforated_plates adds six parameters and interior impedances three results: 731 and 926 until then.
    # simcase's perforated_plates adds the spacing of the holes and two velocities, and takes the plate's own
    # parameters in documents, whose summary echoes them: 740 and 935 until then.
    for name in PLATE_HOLE_MENUS:
        assert units.quantity(name).places == {"perforation_constant": ("api",), "hole_spacing": ("document", "result")}.get(
            name, ("document", "api", "result")), name
    for name in (*PLATE_HOLE_OUTPUT_ONLY, *MOVING_FRAME_OUTPUT_ONLY):
        assert units.quantity(name).places == ("result",), name
    # the moving frame of a porous absorber adds two results and the mass per area of a sheet: 743 and 938 until then.
    assert units.quantity("surface_mass_density").places == ("document", "api", "result")
    # the moving frame of a porous absorber adds three results, the mass per area of a sheet and its own Young's modulus: 743 and 938 until then.
    assert units.quantity("frame_youngs_modulus").places == ("material", "api", "result")
    # one-third octave bands add the number of frequencies in each: 824 and 1080 until then.
    assert (units.quantity("frequencies_per_band").kind, units.quantity("frequencies_per_band").places) == ("count", ("document", "result"))
    # higher_mode_error and higher_mode_attenuation_constant of galerkin's ports: 845 and 1110 until then.
    # galerkin's transient electroquasistatics takes the initial value of electric_potential and of
    # free_charge_density: 845 and 1110 until then.
    for name, unit in (("initial_electric_potential", "V"), ("initial_free_charge_density", "C/m^3")):
        assert units.quantity(name).unit == unit and "api" in units.quantity(name).places, name
    # simcase's electroquasistatics documents save admittance_per_depth (small-signal analysis has it too), the loss of each region, the free charge of each
    # interface (its positive and negative parts too) and the smallest and largest potential of each region: 845 and 1112
    # until then.
    for name, unit in {"region_joule_power": "W", "region_joule_power_per_depth": "W/m", "interface_free_charge": "C",
                       "interface_free_charge_per_depth": "C/m", "interface_positive_free_charge": "C",
                       "interface_negative_free_charge_per_depth": "C/m"}.items():
        assert units.quantity(name).places == ("result",) and units.quantity(name).unit == unit, name
    assert units.quantity("minimum_electric_potential").unit == units.quantity("maximum_electric_potential").unit == "V"
    assert units.quantity("admittance_per_depth").complex
    # galerkin's flow solves add pressure_error_estimate (a result, with the maximum_ statistic): 764 and 1023 until then.
    assert units.quantity("maximum_pressure_error_estimate").places == ("result",)
    # galerkin.layered_acoustics adds two angles and the coincidence frequency of a plate, and the estimate named after Thomasson: 884 and 1173
    # until then.
    for name in LAYERED_MENUS:
        assert units.quantity(name).places == ("api",), name
    # galerkin.shell_path adds imperfection_amplitude, first_load_factor_step, largest_step and stop_load_factor (api) and
    # unstable_from, highest_stable_load_factor, largest_strain and largest_facet_rotation (results): 889 and 1179 until then.
    for name in SHELL_PATH_MENUS:
        # simcase's mechanics.shell_large_displacement3d reads and reports the amplitude
        assert units.quantity(name).places == {"largest_facet_rotation": ("result",),
                                               "imperfection_amplitude": ("document", "api", "result")}.get(name, ("api",)), name
    # solve_duct_heat_entry of galerkin.duct_heat adds five bases, one of them also as a maximum: 897 and 1187 until then.
    # flow.richards2d saves hydraulic_head (result): 902 and 1193 until then.
    # galerkin.semiconductor's impact ionisation adds the four Chynoweth coefficients (material, api): 884 and 1173
    assert units.quantity("electron_impact_ionisation_critical_field").places == ("material", "api")
    assert units.q("1231 kV/cm", "electron_impact_ionisation_critical_field") == 1.231e8
    # galerkin.richards_solute adds the bases dispersivity, distribution_coefficient, stored_species_per_depth,
    # deposited_species_per_depth, numerical_dispersion_ratio and transverse_numerical_dispersion_ratio, the roles
    # inflow_ (concentration), bulk_ (mass_density), liquid_ and sorbed_ (first_order_rate_constant), runoff_,
    # rejected_, decay_ and residual_ (species_rate_per_depth), cumulative_ (relative_species_balance) and the
    # statistic maximum_ of courant_number: 884 and 1173 until then.
    for name in ("longitudinal_dispersivity", "transverse_dispersivity", "distribution_coefficient",
                 "inflow_concentration", "bulk_mass_density", "liquid_first_order_rate_constant",
                 "sorbed_first_order_rate_constant", "maximum_courant_number"):
        assert "api" in units.quantity(name).places, name
    # galerkin.elastohydrodynamic's line contact with heat adds temperature_viscosity_coefficient (api): 913 and 1218 until then.
    assert units.quantity("temperature_viscosity_coefficient").places == ("material", "api", "result")
    # simcase's flow.mhd3d documents scale the kind's own grid with grid_refinement (document): 914 and 1219 until then.
    assert units.quantity("grid_refinement").places == ("document",)
    # simcase's mechanics.elastohydrodynamic_contact documents add the 10 bases of EHL_DOCUMENT_MENUS and
    # EHL_DOCUMENT_OUTPUT_ONLY, and give inlet_length and pressure_viscosity_coefficient the places of a document:
    # 915 and 1220 until then.
    assert units.quantity("inlet_length").places == ("document", "api")
    assert units.quantity("pressure_viscosity_coefficient").places == ("material", "api", "result")
    assert units.quantity("reduced_radius").places == ("api", "result")
    # simcase's thermal.phase_change3d documents save latent_heat, sensible_heat and melted_volume per region and
    # heat_rate_magnitude and inexact_directions per step (results): 884 and 1173 until then.
    for name in (*PHASE_CHANGE3D_DOCUMENT_MENUS, *PHASE_CHANGE3D_DOCUMENT_OUTPUT_ONLY):
        assert units.quantity(name).places == ("result",), name
    # galerkin.viscoelastic_flow2d adds polymer_viscosity, solvent_viscosity, relaxation_time, mobility_factor,
    # mean_velocity and wall_coordinate: 927 and 1232 until then.
    for name in VISCOELASTIC_FLOW_MENUS:
        assert "api" in units.quantity(name).places, name
    # galerkin.shell_path adds prescribed_value_work and prescribed_value_stiffness (results): 933 and 1238 until then.
    # mechanics.cyclic_modes3d adds sector_count, harmonic_index, coriolis_shift and relative_coriolis_size: 935 and 1240 until then.
    assert units.quantity("harmonic_index").places == ("document", "api", "result")
    # galerkin.acoustics3d.solve_acoustic_sample_3d adds two areas: 939 and 1244 until then.
    # galerkin.duct_buoyancy adds axial_gravitational_acceleration: 941 and 1246 until then.
    assert units.quantity("axial_gravitational_acceleration").places == ("document", "api")  # thermal.mhd_duct2d
    # galerkin.fracture3d and galerkin.crack_growth add CRACK_GROWTH_MENUS (api), tearing_stress_intensity_factor (a
    # result) and an api place for load_factor: 889 and 1179 until then.
    # results.crack_growth of simcase's mechanics.crack3d reads them: ("api", "result") and ("api",) until then.
    assert units.quantity("load_factor").places == ("document", "api", "result") == units.quantity("crack_length").places
    assert units.quantity("load_repeats").places == ("api", "result")
    for name in ("fracture_toughness", "threshold_stress_intensity_range", "reference_stress_intensity_range",
                 "reference_growth_rate", "paris_exponent", "walker_exponent"):
        assert units.quantity(name).places == ("material", "api"), name
    # simcase's core_loss block adds the totals core_loss and core_loss_per_depth (results) and document places for the
    # loss-law coefficients: 656 and 906 until then.
    for name in ("reference_core_loss_density", "frequency_exponent", "flux_density_exponent"):
        assert "document" in units.quantity(name).places, name
    # The circuit of em.transient_eddy2d adds the 5 bases of CIRCUIT_OUTPUT_ONLY: 777 and 1036 until then.
    # galerkin.frame3d's plastic hinges add plastic_moment and squash_load (api) and plastic_rotation and
    # largest_normal_force (results; FRAME_PLASTIC_MENUS, FRAME_PLASTIC_OUTPUT_ONLY): 963 and 1269 until then.
    for name in FRAME_PLASTIC_MENUS:
        assert units.quantity(name).places == ("api",), name
    # simcase's mechanics.phase_field_fracture3d documents add maximum_saved_bytes (document;
    # FRACTURE3D_DOCUMENT_MENUS): 967 and 1273 until then.
    assert units.quantity("maximum_saved_bytes").places == ("document",)
    # The histories that kind saves add damage_history and displacement_history (results): 968 and 1274 until then.
    for name in ("damage_history", "displacement_history"):
        assert units.quantity(name).places == ("result",), name
    # simcase's mechanics.crack3d documents add front_position and front_arc_length (results): 656 and 906 until then.
    # galerkin.structural_connections3d adds the four bases of CONNECTION_MENUS: 784 and 1045 until then.
    # simcase's mechanics.cohesive3d documents add the front's five names: 660 and 912 until then.
    assert units.quantity("strip_count").places == ("document",)
    for name in ("delaminated_length_increase", "delaminated_area_increase", "front_spread", "strip_edges"):
        assert units.quantity(name).places == ("result",), name
    # results.crack_growth of a surface crack adds surface_growth_ratio (a document key): 793 and 1054 until then.
    assert units.quantity("surface_growth_ratio").places == ("document",)
    # The static solution under a vibration (mechanics.prestressed_harmonic3d) is a role word, "static": 1055 names until then.
    assert units.quantity("static_displacement").unit == "m" and units.quantity("static_stress").unit == "Pa"
    # galerkin.lithium_ion adds 18 entries (the cell inputs particle_radius, active_material_volume_fraction,
    # bruggeman_exponent, intercalation_rate_constant, electrode_stoichiometry with initial_electrode_stoichiometry,
    # transference_number, thermodynamic_factor, lower_voltage_cut_off and open_circuit_potential, and 9 results
    # with maximum_voltage_step_error_estimate) and a result place of exchange_current_density: 982 and 1303 until then.
    assert units.quantity("intercalation_rate_constant").unit == "A m^(5/2)/mol^(3/2)"
    assert units.quantity("initial_electrode_stoichiometry").places == ("api",)
    assert units.quantity("maximum_voltage_step_error_estimate").places == ("result",)
    assert "result" in units.quantity("exchange_current_density").places
    # galerkin.phase_field_ductile2d continues a run from an earlier plastic state: initial_plastic_strain and
    # initial_equivalent_plastic_strain (the initial role of plastic_strain and equivalent_plastic_strain): 1233 until then.
    assert units.quantity("initial_plastic_strain").places == ("api", "result")
    # simcase's thermal.low_mach_buoyant2d adds mass_per_depth (result, also with the role fill_): 1000 and 1325 until then.
    assert units.quantity("mass_per_depth").places == units.quantity("fill_mass_per_depth").places == ("result",)
    # simcase's thermal.mhd_duct2d documents take it, and inlet_temperature, too.
    assert units.quantity("axial_gravitational_acceleration").places == ("document", "api")
    assert units.quantity("inlet_temperature").places == ("document", "api")
    # galerkin.rans_sst adds turbulent_kinetic_energy and specific_dissipation_rate (api, result; initial_ and prescribed_ roles) and
    # inverse_root_dissipation_rate (result): 1001 and 1327 until then.
    for name, unit in (("turbulent_kinetic_energy", "m^2/s^2"), ("specific_dissipation_rate", "1/s")):
        assert units.quantity(name).places == ("api", "result") and units.quantity(f"prescribed_{name}").unit == unit, name
    assert units.quantity("inverse_root_dissipation_rate").unit == "s^(1/2)"
    # galerkin.compressible_flow's per-step records add step_time, boundary_mass_flow_per_depth,
    # boundary_force_per_depth, step_signal_speed and boundary_pressure_integral_per_depth (results): 1004 and 1334
    # until then.
    assert units.quantity("step_signal_speed").places == ("result",)
    # galerkin.turbulent_heat adds turbulent_prandtl_number (api and result places): 1009 and 1339 until then.
    assert units.quantity("turbulent_prandtl_number").places == ("api", "result")
    # the radial estimate of galerkin.lithium_ion adds radial_voltage_error_estimate and
    # radial_concentration_error_estimate (results): 1010 and 1340 until then.
    assert units.quantity("radial_voltage_error_estimate").places == ("result",)
    # initial_stress of galerkin.electrostatic_actuation3d: 794 and 1070 until then.
    assert units.quantity("initial_stress").places == ("api",) and units.quantity("initial_stress").rank == ("tensor",)
    # the rigid response of a response spectrum adds rigid_response_coefficient (api, result): 857 and 1146 until then.
    assert units.quantity("rigid_response_coefficient").places == ("api", "result")
    # simcase's mechanics.vibroacoustic_exterior3d documents add 6 bases: 889 and 1194 until then.
    # The stress at the corners of a hexahedron (corner_stress of simcase's hexahedra) is a role word, "corner", with its
    # nine components: 1232 until then.
    assert units.quantity("corner_stress").unit == "Pa" and "document" not in units.quantity("corner_stress").places
    # load_power_per_depth of simcase's fsi.transient2d (the energy check's load power): 1020 and 1360 until then.
    # the axisymmetric form of galerkin.compressible_flow adds boundary_impulse, boundary_mass_flow, boundary_force and
    # boundary_pressure_integral (results, over the revolution): 1021 and 1361 until then.
    # galerkin.level_set's Navier slip, Marangoni and contact-angle options add navier_slip,
    # surface_tension_temperature_derivative and contact_angle (api): 1025 and 1365 until then.
    assert units.quantity("navier_slip").unit == "m"
    assert units.quantity("surface_tension_temperature_derivative").unit == "N/(m K)"
    assert units.quantity("contact_angle").unit == "rad"
    assert len(units._ENTRIES) == 1028 and len(names) == 1368


P3_L2_NAMES = {  # name: (canonical unit, places) for every name L2 commit 5 of the galerkin step makes legal
    "reference_electric_potential": ("V", ("document", "api", "result")),
    "initial_time": ("s", ("document", "api", "result")),
    "design_velocity": ("m", ("api", "result")),
    "angular_frequency": ("rad/s", ("api",)),
    "curvature": ("1/m", ("api", "result")),
    "decay_rate": ("1/s", ("api", "result")),
    # the document and result places: simcase's plate and shell documents (their summaries echo the plies)
    "thickness": ("m", ("document", "api", "result")),
    "displacement_gradient": ("1", ("api", "result")),
    "strain_energy_density": ("J/m^3", ("result",)),
}


def test_p3_l2_names_are_legal_with_their_unit_and_places():
    names = set(units.names())
    for name, (unit, places) in P3_L2_NAMES.items():
        assert name in names, name
        qo = units.quantity(name)
        assert (qo.unit, qo.places) == (unit, places), (name, qo.unit, qo.places)
    assert units.quantity("reference_electric_potential").base == "electric_potential"
    assert units.quantity("initial_time").base == "time" and units.quantity("initial_time").kind == "ordinary"
    assert units.quantity("design_velocity").rank == ("vector",) and units.quantity("thickness").rank == ("scalar",)
    assert units.quantity("displacement_gradient").rank == ("tensor",)
    # not added in L2 commit 5 (radius, also listed here then, is added by L3 commit 11d0: P3_L3_RADIUS)
    # (initial_electric_potential, listed too, by galerkin's transient electroquasistatics)
    for name in ("reference_time", "inner_radius", "energy_density",
                 "heat_flux_rate", "inward_heat_flux_rate", "electric_potential_difference"):
        assert name not in names, name
    assert q("2 ms", "initial_time") == 0.002 and q("1 mV", "reference_electric_potential") == 1e-3
    assert q("3 um", "thickness") == 3e-6 and convert("0 m", "thickness").error.code == "E-DOMAIN"
    assert q("4 rad/s", "angular_frequency") == 4.0 and q("0.5 1/s", "decay_rate") == 0.5


P3_L3_NAMES = {  # name: (canonical unit, places) for every name L3 commit 9 of the galerkin step makes legal or places
    "box_size": ("m", ("api",)),
    "lower_corner_position": ("m", ("api",)),
    "upper_corner_position": ("m", ("api",)),
    "frequency_limit": ("Hz", ("api",)),
    "electric_flux_density": ("C/m^2", ("result",)),
    "applied_charge_per_depth": ("C/m", ("result",)),
    "reaction_charge_per_depth": ("C/m", ("result",)),
    "residual_charge_per_depth": ("C/m", ("result",)),
    "free_charge_per_depth": ("C/m", ("result",)),
    "effective_index": ("1", ("api", "result")),
    "unnormalized_electric_field_line_integral": ("m", ("api", "result")),
    "unnormalized_electric_field_z": ("1", ("api", "result")),
}


def test_p3_l3_names_are_legal_with_their_unit_and_places():
    names = set(units.names())
    for name, (unit, places) in P3_L3_NAMES.items():
        assert name in names, name
        qo = units.quantity(name)
        assert (qo.unit, qo.places) == (unit, places), (name, qo.unit, qo.places)
    for name in ("box_size", "lower_corner_position", "upper_corner_position", "electric_flux_density"):
        assert units.quantity(name).rank == ("vector",), name
    assert units.quantity("electric_flux_density").complex and units.quantity("electric_flux_density").base == \
        "electric_flux_density"
    assert units.quantity("unnormalized_electric_field_z").base == "unnormalized_electric_field"
    assert "Im >= 0 is loss" in units.quantity("effective_index").sign["en"]
    # design 4.2: maximum_ is only a result statistic, so the enumeration ceiling is frequency_limit
    # not added in L3 commit 9 (radius, also listed here then, is added by L3 commit 11d0: P3_L3_RADIUS)
    for name in ("maximum_frequency", "electric_displacement_field", "total_free_charge",
                 "box_length", "maximum_box_size", "inward_charge_per_depth"):
        assert name not in names, name
    assert q("3 mm", "box_size") == 0.003 and convert("0 m", "box_size").error.code == "E-DOMAIN"
    assert q("2 GHz", "frequency_limit") == 2e9 and convert("0 Hz", "frequency_limit").error.code == "E-DOMAIN"
    assert q("-2 um", "lower_corner_position") == -2e-6
    assert q("1 C/m^2", "electric_flux_density") == 1.0 and convert("1 C/m2", "electric_flux_density").error.fix


P3_L3_RADIUS = {"radius": ("m", ("document", "api"))}  # document place: simcase's shell surfaces and machine torque_band  # name: (canonical unit, places), the name L3 commit 11d0 makes legal


def test_p3_l3_radius_is_legal_with_its_unit_and_places():
    names = set(units.names())
    for name, (unit, places) in P3_L3_RADIUS.items():
        assert name in names, name
        qo = units.quantity(name)
        assert (qo.unit, qo.places) == (unit, places), (name, qo.unit, qo.places)
    qo = units.quantity("radius")
    assert qo.base == "radius" and qo.rank == ("scalar",) and qo.kind == "ordinary" and not qo.complex
    assert dict(qo.dimension) == {"L": 1} and units.menu("radius") == L_MENU
    assert "radius" in units.display_groups()["length"]["quantities"]
    assert qo.description["en"] == "A radius: a step-index fiber's core, a cylinder's." and qo.description["ko"]
    # map M3 Q18 offered radius or length: the registry keeps one name for the quantity, no role or statistic
    for name in ("core_radius", "cylinder_radius", "minimum_radius", "maximum_radius", "radius_limit"):
        assert name not in names, name                      # not added in L3 commit 11d0
    assert q("4 um", "radius") == 4e-6 and q("0.5 mm", "radius") == 0.0005
    assert convert("0 m", "radius").error.code == "E-DOMAIN" and convert("-1 um", "radius").error.code == "E-DOMAIN"
    assert convert("4 s", "radius").error.code == "E-UNIT-DIMENSION"


# L3 commit 12b0: the api places that refsol.material_cavity's closed forms need (quality_factor takes a
# resonant_frequency, complex_frequency_from_eigenvalue and uniformly_filled_eigenvalue a wavenumber_squared), as
# L1 commit 3 gave the Sellmeier names theirs. name: (canonical unit, places); nothing else about them changes.
P3_L3_CAVITY_API = {"resonant_frequency": ("Hz", ("api", "result")), "wavenumber_squared": ("1/m^2", ("api", "result"))}


def test_p3_l3_cavity_closed_form_arguments_have_an_api_place():
    for name, (unit, places) in P3_L3_CAVITY_API.items():
        qo = units.quantity(name)
        assert (qo.unit, qo.places) == (unit, places), (name, qo.unit, qo.places)
        assert qo.base == name and qo.rank == ("scalar",) and qo.kind == "ordinary" and qo.complex, name
        assert qo.domain is None and units.menu(name) == (unit,), name           # an output's menu: the unit only
        assert qo.description["en"].endswith(
            "(output; also an argument of the material cavity closed forms of galerkin-refsol)."), name
        assert qo.description["ko"].endswith("(출력. galerkin-refsol 재료 공진기 닫힌 형식 해의 인수이기도 함)."), name
    assert dict(units.quantity("resonant_frequency").dimension) == {"T": -1}
    assert dict(units.quantity("wavenumber_squared").dimension) == {"L": -2}
    assert "Im < 0 decays" in units.quantity("resonant_frequency").sign["en"]
    assert units.quantity("wavenumber_squared").sign is None
    assert units.quantity("quality_factor").places == ("result",)          # a closed form returns it, none takes it
    assert q("1.5e8 Hz", "resonant_frequency") == 1.5e8 and q("2 1/m^2", "wavenumber_squared") == 2.0
    assert convert("1 GHz", "resonant_frequency").error.code == "E-UNIT-NOT-ACCEPTED"   # the menu is unchanged


def test_p2_r2_r5_temperatures_and_potentials():
    for name in ("prescribed_temperature", "evaluation_temperature"):
        qo = units.quantity(name)
        assert qo.kind == "absolute" and q("25 degC", name) == 298.15
        assert convert("0 K", name).error.code == "E-DOMAIN"
    assert q("1 mV", "prescribed_electric_potential") == 1e-3
    assert q("0 mm", "prescribed_displacement_x") == 0.0
    reg = registry()
    assert reg["output_only_words"] == ["evaluation", "unnormalized", "mass_normalized", "missing_mass", "static", "cumulative",
                                        "curve", "unbiased", "corner", "region", "interface", "interface_positive",
                                        "interface_negative"]
    assert set(reg["output_only_words"]) <= set(reg["qualifier_words"]["role"])


def test_p2_r11_sellmeier_parameters():
    for name in ("constant", "strength", "resonance_wavelength", "resonance_wavelength_squared"):
        qo = units.quantity(name)
        assert dict(qo.scope) == {"quantity": "refractive_index", "model": "sellmeier"} \
            and qo.places == ("material", "api")                     # api: physmat.sellmeier_model (L1 commit 3)
    assert units.menu("resonance_wavelength") == ("nm", "um", "m")
    assert units.menu("resonance_wavelength_squared") == ("nm^2", "um^2", "m^2")
    assert convert(-0.1, "strength").error.code == "E-DOMAIN" and q(0, "strength") == 0.0
    assert [d.code for d in convert(0.5, "constant").diagnostics] == ["W-MAGNITUDE"]
    assert ">= 1" in convert(0.5, "constant").diagnostics[0].message
    assert convert(1, "constant").diagnostics == () and convert(2.1, "constant").diagnostics == ()
    # C in um^2 and lambda in um give the same exact SI values as the micrometre coefficients physmat uses.
    c = convert("0.0684043 um^2", "resonance_wavelength_squared")
    assert c.exact == F("0.0684043") / 10 ** 12 and bits(c.value) == bits(float(F("0.0684043e-12")))
    assert q("68.4043 nm", "resonance_wavelength") == float(F("68.4043e-9"))
    err = convert("0.0684043 um2", "resonance_wavelength_squared").error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and err.fix.value == "0.0684043 um^2"
    # Model parameters are never named in a dimension hint.
    for text, name in (("1550 nm", "frequency"), ("5 mm", "temperature"), ("1 um^2", "length")):
        msg = convert(text, name).error.message
        assert "resonance_wavelength" not in msg and "strength" not in msg, msg


def test_p2_r12_to_r17_inputs_and_domains():
    assert convert(0, "effective_index_threshold").error.code == "E-DOMAIN" and q(1.45, "effective_index_threshold")
    assert q("-5 um", "bend_origin") == -5e-6 and q("0 mm", "bend_origin") == 0.0
    assert units.menu("bend_origin") == L_MENU
    assert units.quantity("minimum_triangle_angle").unit == "rad"
    assert convert(0, "mode_tracking_margin_threshold").error.code == "E-DOMAIN"
    assert q(1, "mode_tracking_margin_threshold") == 1.0 and convert(1.5, "mode_tracking_margin_threshold").error
    for name in ("cluster_span_tolerance", "cluster_gap_threshold", "relative_residual_threshold"):
        assert convert(0, name).error.code == "E-DOMAIN" and q(1e-8, name) == 1e-8
    assert q(6, "search_mode_count") == 6.0 and convert(0, "search_mode_count").error.code == "E-DOMAIN"
    assert convert(2.0, "returned_mode_count").error.fix.value == 2
    assert convert("0 Hz", "target_frequency").error.code == "E-DOMAIN" and q("250 MHz", "target_frequency") == 2.5e8
    assert units.quantity("subdivision_count").rank == ("vector",)


def test_p2_r20_r21_statistic_definitions_and_ranks():
    d = units.quantity("maximum_displacement")
    assert "Euclidean norm" in d.definition["en"] and d.definition["ko"] and d.rank == ("scalar",)
    s = units.quantity("maximum_stress")
    assert "largest absolute in-plane cartesian" in s.definition["en"].lower() and s.rank == ("scalar",)
    assert units.quantity("maximum_residual_force_per_depth").rank == ("scalar",)
    assert units.quantity("displacement").rank == ("vector",) and units.quantity("displacement").definition is None
    assert units.quantity("maximum_temperature").definition is None


def test_p2_r22_half_power_output_units_are_exact():
    for unit, exponent in (("1/m^(1/2)", -0.5), ("1/m^(3/2)", -1.5)):
        rec = tables()["units"][unit]
        assert rec["dimension"] == {"L": exponent} and rec["factor"] == "1" and rec["angle"] == 0
    name = "mass_normalized_electric_field_line_integral"
    for text in ("2.5 1/m^(1/2)", "2.5 m^(-1/2)"):
        c = convert(text, name)
        assert c.ok and c.exact == F(5, 2) and c.text == "2.5 1/m^(1/2)", text
    assert convert("2.5 1/m(1/2)", name).error.code == "E-UNIT-UNKNOWN"     # no "written without ^" entry
    assert units.format(0.1, "mass_normalized_electric_field", "1/m^(3/2)") == "0.1 1/m^(3/2)"
    inputs = {u for e in registry()["quantities"].values() if {"document", "material"} & set(e["places"])
              for u in e["menu"]}
    assert not {"1/m^(1/2)", "1/m^(3/2)"} & inputs                       # on no input menu
    assert units.quantity("mode_power").base == "mode_power" == units.quantity("unnormalized_mode_power").base


@pytest.mark.parametrize("unit, square", [
    ("N/mm^(3/2)", F(1000) ** 3), ("psi in^(1/2)", F(8896443230521, 1290320000) ** 2 * F(127, 5000)),
    ("ksi in^(1/2)", F(8896443230521, 1290320) ** 2 * F(127, 5000)), ("MPa m^(1/2)", F(10) ** 12)])
def test_stress_intensity_units_have_the_nearest_factor(unit, square):
    """The factor squared is the square of the exact one to 39 digits, never above it, and what a document is converted
    to is the double nearest to the irrational product: its square lies between those of the neighbours' midpoints."""
    factor = F(tables()["units"][unit]["factor"])
    assert 0 <= 1 - factor ** 2 / square < F(1, 10 ** 38)
    for text in ("1", "3", "5.5", "24.7", "1e-3", "123456.789", "0.1", "7e11"):
        got = convert(f"{text} {unit}", "fracture_toughness").value
        exact = F(text) ** 2 * square
        below, above = (F(math.nextafter(got, to)) for to in (0.0, math.inf))
        assert ((below + F(got)) / 2) ** 2 < exact < ((above + F(got)) / 2) ** 2 or F(got) ** 2 == exact, (text, got)


@pytest.mark.parametrize("text, right", [
    ("MPa sqrt(m)", "MPa m^(1/2)"), ("MPa*sqrt(m)", "MPa m^(1/2)"), ("MPa m^0.5", "MPa m^(1/2)"),
    ("MPa m^1/2", "MPa m^(1/2)"), ("MPa\u221am", "MPa m^(1/2)"), ("MPa\u00b7\u221am", "MPa m^(1/2)"),
    ("ksi sqrt(in)", "ksi in^(1/2)"), ("ksi\u221ain", "ksi in^(1/2)"), ("psi in^0.5", "psi in^(1/2)"),
    ("N/mm^1.5", "N/mm^(3/2)"), ("N mm^-1.5", "N/mm^(3/2)"), ("N/m^1.5", "N/m^(3/2)")])
def test_a_half_power_is_read_in_one_form_and_the_others_name_it(text, right):
    got = convert(f"30 {text}", "fracture_toughness")
    assert got.error.code == "E-UNIT-NOT-ACCEPTED" and got.error.fix.value == f"30 {right}"
    assert right in got.error.message and "^(1/2)" in got.error.message
    assert convert(got.error.fix.value, "fracture_toughness").ok


def test_other_half_powers_stay_refused():
    for text, words in (("30 MPa mm^(1/2)", "millimetre"), ("30 GPa m^(1/2)", "gigapascal"),
                        ("30 ksi m^(1/2)", "not a unit spelling"), ("30 N/cm^(3/2)", "centimetre")):
        error = convert(text, "fracture_toughness").error
        assert error is not None and words in error.message, (text, error)
    assert not convert("30 ksi in^(1/2)", "opening_stress_intensity_factor").ok           # a result: N/m^(3/2) only


def test_p2_r24_display_group_length():
    groups = units.display_groups()
    g = groups["length"]
    assert tuple(g["menu"]) == units.LENGTH_UNITS and g["shape_numbers"] is True
    want = sorted(n for n in units.names() if dict(units.quantity(n).dimension) == {"L": 1})
    assert list(g["quantities"]) == want
    assert {"length", "depth", "element_size", "vacuum_wavelength", "displacement", "node_coordinates",
            "bend_origin", "pml_thickness", "position"} <= set(want) and "area" not in want
    with pytest.raises(TypeError):
        groups["length"]["menu"] = ("m",)


def test_p2_r25_number_and_unit_text():
    cases = [("30 deg", "minimum_angle", "30", "deg"), ("28.5 °", "minimum_angle", "28.5", "deg"),
             ("148 W·m⁻¹·K⁻¹", "thermal_conductivity", "148", "W m^-1 K^-1"),
             ("25°C", "temperature", "25", "degC"), ("1 µm", "length", "1", "um")]
    for text, name, number, unit in cases:
        c = convert(text, name)
        assert c.ok and (c.number_text, c.unit_text) == (number, unit), (text, c)
    for value, number in ((0.3, "0.3"), (Decimal("0.30"), "0.30"), (2, "2")):
        c = convert(value, "poisson_ratio" if value != 2 else "mode_count")
        assert (c.number_text, c.unit_text) == (number, None)
    assert (convert("1e400 Pa", "traction").number_text, convert("1e400 Pa", "traction").unit_text) == ("1e400", "Pa")
    assert convert("5 furlong", "length").number_text is None                  # refused before the number is read
    # H3: the authored degree number goes to the mesher, not degrees(radians): 30 and 28.5 do not round-trip.
    for text in ("30 deg", "28.5 deg"):
        c = convert(text, "minimum_angle")
        assert float(F(c.number_text)) == float(text.split()[0]) and math.degrees(c.value) != float(c.number_text)


def test_p2_r25_convert_array_reports_every_entry():
    a = units.convert_array({"unit": "nm", "values": [1500, -1, "x", True, [1550, 10 ** 5000]]}, "vacuum_wavelength",
                            path="study.values")
    assert a.values == [1.5e-06, None, None, None, [1.55e-06, None]] and a.unit == "m" and a.unit_text == "nm"
    assert [(d.code, d.path) for d in a.diagnostics] == [
        ("E-DOMAIN", "study.values.values[1]"), ("E-VALUE-FORM", "study.values.values[2]"),
        ("E-VALUE-FORM", "study.values.values[3]"), ("E-DOMAIN", "study.values.values[4][1]")]
    assert len(a.entries) == 6 and a.error.code == "E-DOMAIN" and not a.ok
    w = units.convert_array({"unit": "Pa", "values": [210000, 2e11]}, "youngs_modulus")
    assert w.ok and w.values == [210000.0, 2e11] and [d.code for d in w.diagnostics] == ["W-MAGNITUDE"]
    assert units.convert_array({"unit": "µm", "values": [1]}, "length").unit_text == "um"
    assert units.convert_array({"unit": "µm", "values": [1]}, "length").entries[0].unit_text == "um"
    for values, code, path in (({"unit": "Mm", "values": [1]}, "E-UNIT-NOT-ACCEPTED", "unit"),
                               ({"unit": "nm"}, "E-KEY-MISSING", "values"),
                               ({"unit": "nm", "values": [1], "x": 1}, "E-KEY-UNKNOWN", "x"),
                               ({"unit": 5, "values": [1]}, "E-VALUE-FORM", "unit"),
                               ({"unit": "nm", "values": 5}, "E-VALUE-FORM", "values"),
                               (["1 m"] * 4, "E-VALUE-FORM", ""), (5, "E-VALUE-FORM", ""),
                               ([True], "E-VALUE-FORM", "[0]"), ({"values": ["1"]}, "E-VALUE-FORM", "values[0]")):
        a = units.convert_array(values, "position")
        assert a.error.code == code and a.error.path == path, (values, a.diagnostics)
    with pytest.raises(UnitError):
        units.convert_array([1], "no_such_quantity")


def test_p2_r25_q_array_keeps_its_contract():
    # q_array is convert_array that raises: TypeError for a value form, UnitError for the first error.
    for values, name in (({"unit": "nm", "values": [1500, 1550]}, "vacuum_wavelength"),
                         (["0 MPa", "-5 MPa"], "traction"), ({"values": [3.48, 3.47]}, "refractive_index"),
                         ({"unit": "GPa", "values": [[200, 80]]}, "elasticity_tensor")):
        assert q_array(values, name) == units.convert_array(values, name).values
    with pytest.raises(TypeError, match="bare numbers"):
        q_array({"unit": "nm", "values": [10 ** 5000, "1"]}, "length")      # a form error wins, as before
    with pytest.raises(TypeError, match="not bool"):
        q_array([True], "position")
    with pytest.raises(UnitError) as info:
        q_array({"unit": "nm", "values": [-1, 10 ** 5000]}, "vacuum_wavelength")
    assert info.value.diagnostic.path == "values[0]"


def test_p2_r25_is_quantity_text():
    for text, want in (("0.5 um", True), ("10 mPa", True), ("25 degC", True), ("40%", True), ("220 ㎚", True),
                       ("5 W/mK", True), ("1 MW/m^3", True), ("w/2", False), ("220 nm + gap", False), ("0.5", False),
                       ("0.5um", False), ("2 furlong", False), ("", False), (0.5, False), (None, False)):
        assert units.is_quantity_text(text) is want, text


P2_COMPOUNDS = [  # (text, quantity, reading, SI value as written)
    ("5 MW/m^3", "heat_source_density", "megawatt per cubic metre", 5e6),
    ("10 mW/(m^2 K)", "heat_transfer_coefficient", "milliwatt per square metre kelvin", 0.01),
    ("2 V/cm", "electric_field", "volt per centimetre", 200.0),
    ("1 MV/m", "electric_field", "megavolt per metre", 1e6),
    ("1 mS/cm", "electrical_conductivity", "millisiemens per centimetre", 0.1),
    ("2 kA/m^2", "current_density", "kiloampere per square metre", 2000.0),
    ("1 W/(mm K)", "thermal_conductivity", "watt per millimetre kelvin", 1000.0),
    ("4 g/m^3", "mass_density", "gram per cubic metre", 0.004),
    ("3 km^2", "area", "square kilometre", 3e6),
    ("5 1/mm", "vacuum_wavenumber", "per millimetre", 5000.0),
]


@pytest.mark.parametrize("text, name, reading, si", P2_COMPOUNDS)
def test_p2_r25_compound_refusals_name_their_reading(text, name, reading, si):
    err = convert(text, name).error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and reading in err.message, err
    assert f"As written it is {units._num(si)}" in err.message, err.message
    for s in err.suggestions:                                    # re-expressions keep the value
        assert s.si_after == si or s.si_before == si, s


def test_kilowatts_per_cubic_metre_and_watts_per_kilogram():
    """kW/m^3 is a unit of the core-loss densities since 2026-12-23. A heat source still refuses it with its reading, its
    value and the same value in a menu unit, now in the words for a unit of another menu."""
    err = convert("3 kW/m^3", "heat_source_density").error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and "kilowatt per cubic metre (3000 W/m^3)" in err.message
    assert [(s.value, s.si_before, s.si_after) for s in err.suggestions] == [("3000 W/m^3", 3000.0, 3000.0)]
    for name in ("core_loss_density", "hysteresis_loss_density", "excess_loss_density"):
        assert convert("3 kW/m^3", name).value == convert("3000 W/m^3", name).value == 3000.0
        err = convert("1.3 W/kg", name).error
        assert err.code == "E-UNIT-DIMENSION" and err.message.count("mass density") == 1, err.message
        assert "dimension of" not in err.message
        for unit in ("W kg^-1", "mW/g", "kW/kg", "W/g", "W/lb"):
            assert "mass density" in convert(f"1.3 {unit}", name).error.message, unit
    for text, name in (("5 W/kg", "length"), ("5 kW/m^3", "length")):              # what does not help is not said
        message = convert(text, name).error.message
        assert "mass density" not in message and "core_loss" not in message and "hysteresis" not in message
    assert "dimension of heat_source_density" in convert("5 kW/m^3", "thermal_conductivity").error.message


def _render(factors: list) -> str:
    num = [(s, e) for s, e in factors if e > 0]
    den = [(s, -e) for s, e in factors if e < 0]

    def one(s, e):
        return s if e == 1 else f"{s}^{e}" if F(e).denominator == 1 else f"{s}^({e})"
    head = " ".join(one(*f) for f in num) or "1"
    if not den:
        return head
    return f"{head}/{one(*den[0])}" if len(den) == 1 else f"{head}/({' '.join(one(*f) for f in den)})"


def test_p2_r25_every_re_prefixed_input_compound_is_read():
    """One factor of an input-menu compound in another common prefix is accepted or refused by name, never
    E-UNIT-UNKNOWN (kelvin and degC factors excepted; "c" only on the metre)."""
    reg = registry()
    prefixable, prefixes = set(reg["prefixable"]), sorted(reg["prefixes"], key=len, reverse=True)

    def split(sym):
        for p in prefixes:
            if sym.startswith(p) and sym[len(p):] in prefixable:
                return p, sym[len(p):]
        return "", sym
    checked = 0
    for name, e in reg["quantities"].items():
        if not {"document", "material"} & set(e["places"]):
            continue
        for unit in e["menu"]:
            factors = parse_unit(unit)
            if not factors or any(s.isdigit() for s, _ in factors) or (len(factors) == 1 and factors[0][1] == 1):
                continue                                    # a bare symbol: its prefixes are refused as symbols
            for i, (sym, exp) in enumerate(factors):
                base = split(sym)[1]
                if base in ("K", "degC"):
                    continue
                for p in ("", "p", "n", "u", "m", "k", "M", "G") + (("c",) if base == "m" else ()):
                    other = p + base
                    if other == sym or split(other) != (p, base) or (other not in SYMBOLS and base not in prefixable):
                        continue
                    text = _render([(other, x) if j == i else (s, x) for j, (s, x) in enumerate(factors)])
                    got = convert(f"1 {text}", name)
                    assert got.ok or got.error.code == "E-UNIT-NOT-ACCEPTED", (name, text, got.error)
                    checked += 1
    assert checked > 1000


def test_p2_r26_sign_sentences():
    listed = _names("inward_heat_flux inward_current_density outward_heat_rate outward_heat_rate_per_depth "
                    "outward_current outward_current_per_depth heat_flux gauge_pressure traction refractive_index "
                    "relative_permittivity effective_index resonant_frequency propagation_loss bend_loss")
    listed += [f"{b}{d}" for b in ("reaction_heat_rate", "reaction_current", "reaction_force",
                                   "outward_prescribed_heat_rate", "outward_convective_heat_rate",
                                   "ambient_convective_heat_rate", "generated_heat_rate", "applied_heat_rate",
                                   "applied_force", "inward_electric_power") for d in ("", "_per_depth")]
    for name in listed:
        sign = units.quantity(name).sign
        assert sign is not None and sign["en"] and sign["ko"], name
    # Every name with a direction word carries its sentence, which says which way is positive.
    for name in units.names():
        word = name.split("_", 1)[0]
        if word in ("inward", "outward"):
            sign = units.quantity(name).sign
            assert sign is not None, name
            assert ("enters the body" if word == "inward" else "leaves the body") in sign["en"], name
    assert "k >= 0 is loss" in units.quantity("refractive_index").sign["en"]
    assert "Im >= 0 is loss" in units.quantity("relative_permittivity").sign["en"]
    assert "Im >= 0 is loss" in units.quantity("effective_index").sign["en"]
    assert "Im < 0 decays" in units.quantity("resonant_frequency").sign["en"]
    assert "pushes into the body" in units.quantity("gauge_pressure").sign["en"]
    assert "enters the body" in units.quantity("ambient_convective_heat_rate").sign["en"]    # Q7 (b)
    assert units.quantity("temperature").sign is None


def test_p2_r27_r28_descriptions_and_normal_components():
    assert "Re eps_r |E|^2" in units.quantity("confinement_factor").description["en"]
    for name in ("inward_heat_flux", "outward_heat_flux", "inward_current_density"):
        assert units.quantity(name).rank == ("scalar",), name
    assert units.quantity("heat_flux").rank == ("vector",) and units.quantity("current_density").rank == ("vector",)


def test_p2_r31_echoed_inputs_are_results():
    for name in _names("heat_transfer_coefficient heat_source_density stress_free_temperature body_force_density "
                       "traction gauge_pressure prescribed_displacement vacuum_wavelength target_frequency mode_count "
                       "pml_thickness pml_strength pml_order pml_minimum_physical_fraction mode_tracking_threshold "
                       "mode_tracking_margin_threshold degeneracy_tolerance cluster_span_tolerance "
                       "cluster_gap_threshold search_mode_count effective_index_threshold beam_waist_radius position "
                       "thermal_conductivity volumetric_heat_capacity electrical_conductivity youngs_modulus "
                       "poisson_ratio linear_expansion_coefficient relative_permittivity relative_permeability"):
        assert "result" in units.quantity(name).places, name


def test_p2_r32_did_you_mean_hints():
    for key, names in (("n_eff", ("effective_index", "target_effective_index")), ("neff", ("effective_index",)),
                       ("alpha", ("linear_expansion_coefficient",)), ("E", ("youngs_modulus",)),
                       ("k0", ("vacuum_angular_wavenumber",)), ("lambda0", ("vacuum_wavelength",)),
                       ("wl", ("vacuum_wavelength",)), ("eps_r", ("relative_permittivity",)),
                       ("sigma", ("electrical_conductivity",))):
        msg = _raised(lambda: units.quantity(key)).message
        assert all(n in msg for n in names), (key, msg)


def test_p2_r30_convert_complex_forms():
    cc = units.convert_complex
    c = cc({"re": 4.0, "im": 0.04}, "relative_permittivity", path="materials.slab.relative_permittivity")
    assert c.ok and c.value == complex(4.0, 0.04) and c.exact == (F(4), F("0.04")) and c.form == "re_im"
    c = cc({"n": Decimal("3.48"), "k": Decimal("0.01")}, "refractive_index")
    assert c.ok and c.value == complex(3.48, 0.01) and c.form == "n_k"
    for value, name, want in ((1.45, "refractive_index", complex(1.45, 0)), (4, "relative_permittivity", 4 + 0j),
                              (Decimal("1"), "relative_permeability", 1 + 0j), ({"re": -20.0, "im": 1.2},
                                                                                 "relative_permittivity", -20 + 1.2j)):
        c = cc(value, name)
        assert c.ok and c.value == want and type(c.value) is complex, (value, c)
    assert cc(1.45, "refractive_index").form == "real" and cc(1.45, "refractive_index").exact == (F("1.45"), F(0))
    # A dimensional complex quantity takes a quantity string; a real quantity takes the real forms only.
    assert cc("50 Ohm", "characteristic_impedance").value == 50 + 0j
    assert cc(0.3, "poisson_ratio").value == 0.3 + 0j


def test_p2_r30_gain_and_refusals():
    cc = units.convert_complex
    err = cc({"re": 4.0, "im": -0.04}, "relative_permittivity", path="m.eps").error
    assert err.code == "E-GAIN" and err.path == "m.eps.im" and "exp(+j omega t)" in err.message and err.fix is None
    assert err.suggestions[0].value == 0.04 and err.suggestions[0].si_after == 0.04
    err = cc({"n": 3.48, "k": -0.002}, "refractive_index", path="m.n").error
    assert err.code == "E-GAIN" and err.path == "m.n.k" and "k = -0.002" in err.message
    assert cc({"re": 1.0, "im": -0.5}, "relative_permeability").error.code == "E-GAIN"
    ok = cc({"re": 4.0, "im": -0.04}, "relative_permittivity", allow_gain=True)
    assert ok.ok and ok.value == complex(4.0, -0.04)
    assert cc({"re": 4.0, "im": -0.0}, "relative_permittivity").ok          # -0 is zero, not gain
    for value, name, code, path in (
            ([4.0, -0.04], "relative_permittivity", "E-VALUE-FORM", ""),
            ((3.48, 0.01), "refractive_index", "E-VALUE-FORM", ""),
            ({"re": 3.48, "im": 0.01}, "refractive_index", "E-VALUE-FORM", ""),
            ({"n": 2.0, "k": 0.0}, "relative_permittivity", "E-VALUE-FORM", ""),
            ({"re": 50, "im": 1}, "characteristic_impedance", "E-VALUE-FORM", ""),
            ({"re": 1, "im": 0}, "poisson_ratio", "E-VALUE-FORM", ""),
            (True, "relative_permittivity", "E-VALUE-FORM", ""), (None, "refractive_index", "E-VALUE-FORM", ""),
            ({"re": 4.0}, "relative_permittivity", "E-KEY-MISSING", "im"),
            ({"n": 3.48}, "refractive_index", "E-KEY-MISSING", "k"),
            ({"re": 4.0, "im": 0.0, "allow_gain": True}, "relative_permittivity", "E-KEY-UNKNOWN", "allow_gain"),
            ({"n": 0, "k": 0}, "refractive_index", "E-DOMAIN", "n"),
            ({"re": "4", "im": 0}, "relative_permittivity", "E-UNIT-UNKNOWN", "re"),
            ({"re": 4, "im": "0.04"}, "relative_permittivity", "E-UNIT-UNKNOWN", "im"),
            ({"re": 4, "im": [0.04]}, "relative_permittivity", "E-VALUE-FORM", "im"),
            ({"re": 4, "im": 1e400}, "relative_permittivity", "E-DOMAIN", "im"),
            ("4 1", "relative_permittivity", "E-UNIT-NOT-ACCEPTED", "")):
        err = cc(value, name).error
        assert err is not None and (err.code, err.path) == (code, path), (value, name, err)
    assert cc({"re": 4, "im": "0.04"}, "relative_permittivity").error.fix.value == 0.04
    assert [d.code for d in cc({"n": 200, "k": 0}, "refractive_index").diagnostics] == ["W-MAGNITUDE"]
    with pytest.raises(UnitError):
        cc(1.0, "no_such_quantity")


# Library datum (R-29): the temperature each refractiveindex.info record states (pinned revision of
# tools/rii-revision.txt, read 2026-11-09), or "assumed" where it says "room temperature" or nothing.
LIBRARY_DATUM = {"standard_air": 288.15, "SiO2": 293.15, "Si": 299.15, "Si_visible": 300.0, "GaAs": 295.15,
                 "Ge": 295.0, "Al2O3": 293.15, "MgF2": 292.15, "CaF2": 297.15, "LiNbO3": 294.15, "H2O": 298.15,
                 "Si3N4": None, "InP": None, "TiO2": None, "Au": None, "Ag": None, "Cu": None, "Al": None}


def test_p2_r29_library_datum():
    pytest.importorskip("numpy")
    import physmat
    assert set(physmat.names()) == set(LIBRARY_DATUM) | {"vacuum"}
    for name, datum in LIBRARY_DATUM.items():
        m = physmat.material(name)
        assert m.datum_temperature == datum and m.datum_assumed is (datum is None), name
    vacuum = physmat.material("vacuum")                              # exact at every temperature: nothing assumed
    assert vacuum.datum_temperature is None and vacuum.datum_assumed is False
    air = dict(absolute_pressure=101325.0, relative_humidity=0.0, co2_mole_fraction=450e-6)
    assert physmat.ciddor_air(temperature=298.15, **air).datum_temperature == 298.15    # 25 C
    assert physmat.ciddor_air(temperature=288.15, **air).datum_temperature == 288.15    # Ciddor's standard 15 C
    own = physmat.Material("n=1.5", physmat.constant_model(refractive_index=1.5))
    assert own.datum_temperature is None and not own.datum_assumed


def test_p2_generator_refuses_broken_name_fields():
    from physmat import _unit_tables

    def broken(edit):
        src = registry()
        edit(src)
        with pytest.raises(ValueError):
            _unit_tables.build(src)
    broken(lambda s: s["quantities"]["heat_flux"]["sign"].update({"outward_heat_rate": {"en": "x", "ko": "x"}}))
    broken(lambda s: s["quantities"]["heat_flux"]["sign"].update({"inward_heat_flux": {"en": "x"}}))
    broken(lambda s: s["quantities"]["stress"]["statistic_definitions"].update({"stress_xx": {"en": "x", "ko": "x"}}))
    broken(lambda s: s["quantities"]["stress"]["name_complex"].update({"maximum_stress": "no"}))
    broken(lambda s: s["quantities"]["heat_flux"]["name_rank"].update({"inward_heat_flux": ["field"]}))
    broken(lambda s: s["quantities"]["constant"].update({"hint": True}))
    broken(lambda s: s["quantities"]["constant"].update({"scope": {"quantity": "no_such", "model": "sellmeier"}}))
    broken(lambda s: s["quantities"]["unnormalized_electric_field"].update({"places": ["document", "result"]}))
    # an irrational factor is taken on the menus of the four stress intensity names only, and there only while no other
    # quantity uses the unit; "mm^(1/2)" of another quantity stays refused, also when it is dimensionally right
    broken(lambda s: s["quantities"]["mode_field_square_integral"].update({"unit": "mm^(1/2)", "menu": ["mm^(1/2)"]}))
    broken(lambda s: s["quantities"]["mass_normalized_electric_field_line_integral"].update(
        {"menu": ["1/m^(1/2)", "1/mm^(1/2)"]}))
    for unit in ("N/mm^(3/2)", "ksi in^(1/2)"):
        broken(lambda s: s["quantities"]["opening_stress_intensity_factor"].update({"menu": ["N/m^(3/2)", unit]}))
    broken(lambda s: s["display_groups"]["length"].update({"menu": ["m", "s"]}))
    broken(lambda s: s["output_only_words"].append("sideways"))
    # "static" is a word of outputs, but part of the name of a porous absorber's k0', which a material gives
    broken(lambda s: s["quantities"].update({"static_porosity": s["quantities"]["static_thermal_permeability"]}))


def test_rpm_is_a_unit_of_angular_velocity_and_never_a_frequency():
    """3000 rpm is 100 pi rad/s, not 3000 or 50 Hz: neither side takes the other's units."""
    assert q("3000 rpm", "angular_velocity") == q("18000 deg/s", "angular_velocity") == 100 * math.pi
    assert q("-60 rpm", "angular_velocity") == -2 * math.pi
    for name in ("frequency", "resonant_frequency", "angular_frequency"):
        error = convert("3000 rpm", name).error
        assert error.code == "E-UNIT-NOT-ACCEPTED" and "rpm is a unit of angular_velocity" in str(error), name
    for text in ("50 Hz", "50 1/s"):
        error = convert(text, "angular_velocity").error
        assert error.code == "E-UNIT-NOT-ACCEPTED" and "Accepted: deg/s rpm rad/s" in str(error), text
    for text in ("3000 RPM", "3 krpm", "50 rps"):
        assert convert(text, "angular_velocity").error.code == "E-UNIT-UNKNOWN", text
    takers = [n for n in units.names() if "rpm" in (units.quantity(n).menu or ())]
    assert takers and all(units.quantity(n).unit == "rad/s" for n in takers), takers


# ---- hydrology units of flow.richards2d documents ------------------------------------------------------------------

# Exact factors written from the definitions, not read from the registry: 1 day = 86400 s, 1 cm = 1/100 m.
HYDROLOGY = {"cm": F(1, 100), "day": F(86400), "mm/day": F(1, 1000) / 86400, "cm/day": F(1, 100) / 86400,
             "m/day": F(1, 86400)}
HYDROLOGY_NAMES = {"cm": ("pressure_head", "prescribed_pressure_head", "initial_pressure_head", "maximum_pressure_head",
                          "head_tolerance"),
                   "day": ("time",),
                   **{u: ("volumetric_flux", "inward_volumetric_flux", "rainfall_rate",
                          "saturated_hydraulic_conductivity") for u in ("mm/day", "cm/day", "m/day")}}


@pytest.mark.parametrize("unit", sorted(HYDROLOGY))
def test_hydrology_units_convert_exactly_on_each_richards_quantity(unit):
    for name in HYDROLOGY_NAMES[unit]:
        assert unit in units.menu(name), (unit, name)
        for number in ("1", "0.25", "-50" if "head" in name and "tolerance" not in name else "50", "17.5", "1e-3"):
            got = convert(f"{number} {unit}", name)
            assert got.ok and got.unit_text == unit, (unit, name, got.diagnostics)
            want = F(number) * HYDROLOGY[unit]
            assert got.exact == want and got.value == float(want), (unit, name, number)
    assert q("1 day", "time") == 86400.0 and q("-50 cm", "initial_pressure_head") == -0.5
    assert q("240 mm/day", "rainfall_rate") == q("10 mm/h", "rainfall_rate")       # both exactly 1/360000 m/s


def test_hydrology_units_keep_every_other_menu_and_spelling():
    for name in ("time_step", "duration", "output_times"):                       # day is for times, not steps
        assert units.menu(name) == TIME, name
    assert "cm" not in units.menu("pore_pressure") and "day" not in units.menu("time_constant")
    for text, name in (("1 m day^-1", "volumetric_flux"), ("1 mm*day^-1", "rainfall_rate")):
        assert convert(text, name).ok, text                                     # the grammar's other spellings
    err = convert("1 day", "time_step").error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and "day is a unit of time" in err.message
    err = convert("1 day", "length").error
    assert err.code == "E-UNIT-DIMENSION" and err.message.endswith("Did you mean time?")


@pytest.mark.parametrize("text, name, reading", [
    ("1 d", "time", "write day (d is also the deci prefix)"), ("1 mm/d", "rainfall_rate", "write mm/day"),
    ("1 cm/d", "saturated_hydraulic_conductivity", "write cm/day"), ("1 m/d", "volumetric_flux", "write m/day"),
    ("1 km/day", "volumetric_flux", "kilometre per day"), ("1 Mm/day", "rainfall_rate", "megametre per day"),
])
def test_hydrology_spellings_refused_by_reading(text, name, reading):
    err = convert(text, name).error
    assert err.code == "E-UNIT-NOT-ACCEPTED" and reading in err.message and err.fix is None, (text, err)
    assert all(convert(s.value, name).value == s.si_after for s in err.suggestions), text
