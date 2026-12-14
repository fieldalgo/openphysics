# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A version-1 geometry's bare numbers and expression literals are bounded on their text.

``geometry_document._number`` (a bare JSON or Python number) and the expression parser's ``_atom``
(a literal inside an expression) built ``Fraction(...)`` of the literal before the grid range check,
so the time grew with the exponent: ``"xmax": 1e4000000`` took 1.8 s and ``1e999999999`` gave no
answer within 20 s on /api/multiphysics/validate, /api/geometry-lab/evaluate and /api/model3d/check.
Both now read the literal with ``physmat.units.exact_number`` (the quantity reader's bound: a power
of ten within +-1000), and one outside is refused with E-DOMAIN "<path>: <raw> is far outside the pm
grid", the quantity path's words. 1e300 to 1e1000 are read as before and refused by the grid range.

The gate is counted, not timed: ``Fraction`` in geometry_document and physmat.units raises for an
oversized literal, so a test that builds one fails at once.
"""
import copy
import json
import re
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import pytest

from simcase import GeometryError, geometry_document, parse_geometry
from physmat import units

STATIC = Path(geometry_document.__file__).parent / "studio" / "static"
CARD = json.loads((STATIC / "model3d-layer-stack-3d.json").read_text(encoding="utf-8"))
FAR = "is far outside the pm grid"
DOUBLE = "is far outside the range of a double; no value can be stored."    # a parameter's bare number, a ratio
GRID = "is outside the grid range |k| < 2^63 pm"
DIGITS = 4300      # Python's int() string limit: what Fraction(text) read before the literal bound


def _oversized(arg) -> bool:
    if not isinstance(arg, (str, Decimal, float)):
        return False                      # Fractions and ints: built from values already read
    if isinstance(arg, (str, Decimal)) and max(map(len, re.findall(r"[0-9]+", str(arg))), default=0) > DIGITS:
        return True                       # a digit run longer than the digit bound: an int() of it is the cost
    text = str(arg).strip().lower()
    if "e" not in text:
        return False
    try:
        return abs(int(text.split("e", 1)[1].lstrip("+"))) > 1000
    except ValueError:
        return False


@pytest.fixture(autouse=True)
def guarded(monkeypatch):
    """Fraction that raises for an oversized literal, in the two modules that read one. A Decimal of such
    a literal is cheap (it keeps the exponent); the cost is the Fraction's integer, 10 ** exponent."""
    for module in (geometry_document, units):
        def fraction(*args, _real=module.Fraction):
            if any(_oversized(a) for a in args):
                raise AssertionError(f"Fraction built for an oversized literal {str(args)[:60]!r}")
            return _real(*args)
        monkeypatch.setattr(module, "Fraction", fraction)



def doc_with(path, value):
    d = copy.deepcopy(CARD)
    cur = d
    for k in path[:-1]:
        cur = cur[k]
    cur[path[-1]] = value
    return d


XMAX = ["geometry", "components", "stack3d", "domain", "xmax"]


def refusal(doc):
    with pytest.raises(GeometryError) as exc:
        parse_geometry(doc)
    return exc.value


@pytest.mark.parametrize("value,raw", [(Decimal("1E+999999999"), "1E+999999999"),
                                       (Decimal("-1E+999999999"), "-1E+999999999"),
                                       (Decimal("1E-999999999"), "1E-999999999"),
                                       (Decimal("1E+1001"), "1E+1001")])
def test_a_bare_number_out_of_the_bound_is_far_outside(value, raw):
    e = refusal(doc_with(XMAX, value))
    assert e.code == "E-DOMAIN" and str(e) == f"geometry.components.stack3d.domain.xmax: {raw} {FAR}"


@pytest.mark.parametrize("text", ["1e4000000", "1e400000 * 1e400000", "2 * (1e999999999)", "100 - 1e-999999999"])
def test_a_literal_in_an_expression_out_of_the_bound_is_far_outside(text):
    e = refusal(doc_with(XMAX, text))
    assert e.code == "E-DOMAIN" and str(e) == f'geometry.components.stack3d.domain.xmax: "{text}" {FAR}'


def test_a_ratio_parameter_s_value_out_of_the_bound_is_far_outside():
    d = copy.deepcopy(CARD)
    d["geometry"]["parameters"]["k"] = {"kind": "ratio", "value": Decimal("1E+999999999")}
    d["geometry"]["parameters"]["k2"] = {"kind": "ratio", "value": "3 * 1e999999999"}
    d["geometry"]["components"]["stack3d"]["domain"]["xmax"] = "200 * k / k2"
    e = refusal(d)
    assert e.code == "E-DOMAIN" and str(e) == f"geometry.parameters.k.value: 1E+999999999 {DOUBLE}"


@pytest.mark.parametrize("value", [Decimal("1E+300"), Decimal("1E+999"), Decimal("1E+1000"), "1e1000", 1e308])
def test_the_bound_s_inside_is_read_and_refused_by_the_grid_range_as_before(value):
    e = refusal(doc_with(XMAX, value))
    assert e.code == "E-DOMAIN" and GRID in str(e)


def test_a_python_float_inf_keeps_its_words():
    e = refusal(doc_with(XMAX, float("inf")))
    assert e.code == "E-JSON" and str(e) == "geometry.components.stack3d.domain.xmax: inf is not finite"


def test_accepted_values_are_read_as_before():
    # the card as shipped, a float, an int, a small exponent and an expression with literals
    for value in (200, 200.0, Decimal("200"), Decimal("2E+2"), "2e2", "100 + 1e2", Decimal("200.0000000000000000001"),
                  "١٢٠", "１２０", "1٢0"):
        parse_geometry(doc_with(XMAX, value))
    # non-ASCII decimal digits in an expression keep the value Fraction gave them
    key = "geometry.components.stack3d.domain.xmax"
    assert {v: parse_geometry(doc_with(XMAX, v)).pm_values[key] for v in ("١٢٠", "１２０", "120")} == \
        {"١٢٠": 120_000_000, "１２０": 120_000_000, "120": 120_000_000}
    parse_geometry(CARD)


@pytest.mark.parametrize("route", ["/api/geometry-lab/evaluate", "/api/model3d/check"])
def test_a_long_decimal_text_is_refused_on_the_routes(route):
    # the reproduction: a 320,002-character xmax (0.111...) was read in full on the batch tip, 171 s on the check
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    client = TestClient(server.app, raise_server_exceptions=False)
    reply = client.post(route, json={"doc": doc_with(XMAX, "0." + "1" * 320000), "component": "stack3d"})
    assert reply.status_code == 200 and reply.json()["ok"] is False
    assert reply.json()["refused"] == _digits_words(320000, "after") and len(reply.text) < 500


def test_the_three_routes_answer_the_refusal():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    client = TestClient(server.app, raise_server_exceptions=False)
    body = json.dumps({"doc": doc_with(XMAX, "__V__"), "component": "stack3d"}).replace('"__V__"', "1e999999999")
    for route in ("/api/geometry-lab/evaluate", "/api/model3d/check"):
        reply = client.post(route, content=body.encode(), headers={"Content-Type": "application/json"}).json()
        assert reply["ok"] is False and reply["refused"] == f"geometry.components.stack3d.domain.xmax: 1E+999999999 {FAR}", (route, reply)
    mp = client.get("/api/multiphysics/template").json()
    mp = mp.get("doc", mp)
    mp_text = json.dumps({"doc": mp})
    component = next(iter(mp["geometry"]["components"]))
    tree = json.loads(mp_text)
    tree["doc"]["geometry"]["components"][component]["domain"]["xmax"] = "__V__"
    reply = client.post("/api/multiphysics/validate", content=json.dumps(tree).replace('"__V__"', "1e999999999").encode(),
                        headers={"Content-Type": "application/json"}).json()
    assert reply["ok"] is False and any(d["code"] == "E-DOMAIN" and FAR in d["message"] for d in reply["diagnostics"]), reply


# ---- the digit bound: a literal's digit runs, before and after its point, at most DIGITS each ------------

def _digits_words(n, where):
    return (f"geometry.components.stack3d.domain.xmax: a number with {n:,} digits {where} its point; "
            f"at most {DIGITS:,} are read on each side")


@pytest.mark.parametrize("text", ["0." + "1" * DIGITS, "0." + "0" * 999 + "1" * (DIGITS - 999), "1" * 3 + "." + "1" * DIGITS])
def test_a_literal_just_inside_the_digit_bound_is_read(text):
    try:                                                     # read: the card takes it, or the domain refuses it
        parse_geometry(doc_with(XMAX, text))
    except GeometryError as e:
        assert "digits" not in str(e) and "far outside" not in str(e), str(e)[:120]


@pytest.mark.parametrize("text,n,where", [("0." + "1" * (DIGITS + 1), DIGITS + 1, "after"),
                                          ("0." + "1" * 320000, 320000, "after"),
                                          ("1" * (DIGITS + 1), DIGITS + 1, "before"),
                                          ("2 * 0." + "1" * (DIGITS + 1), DIGITS + 1, "after")],
                         # short ids: pytest puts the test id in PYTEST_CURRENT_TEST, and Windows refuses
                         # an environment variable over 32,767 characters
                         ids=["0.1x4301", "0.1x320000", "1x4301", "2*0.1x4301"])
def test_a_literal_over_the_digit_bound_is_refused_before_any_conversion(text, n, where):
    e = refusal(doc_with(XMAX, text))
    assert e.code == "E-DOMAIN" and str(e) == _digits_words(n, where)


def test_the_digit_bound_is_physmat_s_and_a_value_error():
    with pytest.raises(units.LiteralTooLong) as e:
        units.exact_number("0." + "1" * (DIGITS + 1))
    assert isinstance(e.value, ValueError) and (e.value.digits, e.value.limit, e.value.side) == (DIGITS + 1, DIGITS, "after")
    assert units.exact_number("0." + "1" * DIGITS) == Fraction("0." + "1" * DIGITS)


# ---- a ratio parameter's range refusal, and an oversized Python int: no bare exception -----------------

def ranged(value, lo=0, hi=1):
    d = copy.deepcopy(CARD)
    d["geometry"]["parameters"]["r"] = {"kind": "ratio", "value": value, "range": [lo, hi]}
    return d


@pytest.mark.parametrize("value", ["1e400", Decimal("1E+400"), "1e1000", Decimal("1E+1000"), "-1e1000"])
def test_a_ratio_value_outside_its_range_is_refused_in_words_whatever_its_size(value):
    # a value beyond a double has no double to print: refused as such, at the value's path
    e = refusal(ranged(value))
    assert e.code == "E-DOMAIN" and e.path == "geometry.parameters.r.value"
    assert str(e) == "geometry.parameters.r: value is far outside the range of a double; no value can be stored."


def test_a_ratio_value_of_the_python_float_1e1000_is_not_finite():
    e = refusal(ranged(1e1000))       # the Python float 1e1000 is inf: E-JSON, as before
    assert e.code == "E-JSON"


@pytest.mark.parametrize("value,old", [(2, "2.0"), (Decimal("0.5") * -1, "-0.5"), ("3 / 2", "1.5")])
def test_a_range_refusal_of_an_ordinary_ratio_names_its_value_path(value, old):
    assert str(refusal(ranged(value))) == f"geometry.parameters.r.value: value {old} is outside its range [0.0, 1.0]"


def test_an_oversized_python_int_is_refused_by_its_size_not_its_digits():
    # a shape number; a parameter's integer reaches the resolver as it is (test_resolve_number_range.py)
    e = refusal(doc_with(XMAX, 10 ** 5000))
    assert e.code == "E-DOMAIN" and "an integer of 16610 bits is far outside the pm grid" in str(e)


# ---- what a refusal repeats of the request: at most SHOWN characters, never a Python repr ----------------

LONG = "2 * " + "1" * 60 + "e4000"            # 69 characters
BIG = Decimal("9" * 60 + "E+2000")              # its text "9.99…E+2059", 67 characters


@pytest.mark.parametrize("value,shown", [
    ("1e4000000", '"1e4000000"'),
    (LONG, '"' + LONG[:40] + '…" (69 characters)'),
    (Decimal("1E+1001"), "1E+1001"),
    (BIG, str(BIG)[:40] + "… (67 characters)"),
])
def test_the_far_outside_refusal_shows_at_most_forty_characters_of_its_input(value, shown):
    e = refusal(doc_with(XMAX, value))
    assert str(e) == f"geometry.components.stack3d.domain.xmax: {shown} {FAR}"


@pytest.mark.parametrize("text", ["1 +", "(1 + 2", "1 / 0", "1 $ 2"])
def test_an_expression_refusal_quotes_a_long_expression_cut(text):
    long = text + " " * 0 + " + 0" * 20000
    with pytest.raises(GeometryError) as e:
        parse_geometry(doc_with(XMAX, long if text != "1 +" else "0" + " + 0" * 20000 + " +"))
    assert len(str(e.value)) < 300 and "characters)" in str(e.value) and "'" not in str(e.value).split(":", 1)[1][:3]


def test_a_320_000_character_literal_far_outside_gets_a_short_reply():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    client = TestClient(server.app, raise_server_exceptions=False)
    reply = client.post("/api/model3d/check", json={"doc": doc_with(XMAX, "1" * 3 + "e" + "9" * 6 + " + 0" * 80000)})
    assert reply.status_code == 200 and len(reply.text) < 500, len(reply.text)


# ---- a ratio built by an expression far beyond a double: refused before its range is printed -------------

BEYOND = "is far outside the range of a double; no value can be stored."


@pytest.mark.parametrize("k", [999, 1000])
def test_a_ratio_product_beyond_a_double_is_refused_before_the_range_compare(k):
    # "1e1000 * ... * 1e1000" (k factors) is 1e(1000 k): the range refusal printed it through Decimal, which
    # cost seconds and, past 1e999999, ended in a bare decimal.Overflow
    # since the exact-arithmetic bound (MAX_EXACT_BITS), the product is refused while it is computed, at its
    # tenth factor (1e10000 needs 33,220 bits), before the range compare
    d = ranged(" * ".join(["1e1000"] * k))
    e = refusal(d)
    assert e.code == "E-DOMAIN" and e.path == "geometry.parameters.r.value"
    assert str(e).startswith('geometry.parameters.r.value: a value inside "1e1000 * 1e1000 * ')
    assert str(e).endswith(" needs more than 32,768 bits in its numerator or denominator; "
                           "the reader computes exactly and stops there")


def test_a_length_product_beyond_a_double_is_refused_the_same_way():
    d = copy.deepcopy(CARD)
    d["geometry"]["parameters"]["q"] = {"kind": "length", "value": "t_ox * " + " * ".join(["1e1000"] * 1000),
                                       "range": ["0 um", "1 um"]}
    e = refusal(d)
    assert e.code == "E-DOMAIN" and e.path == "geometry.parameters.q.value"
    assert "needs more than 32,768 bits" in str(e)          # refused while computed, as the ratio above


def test_a_range_bound_beyond_a_double_is_named_at_its_own_path():
    # the value 5 is outside [-1e1000, 1]: its lower bound has no double to print, and is named
    e = refusal(ranged(5, lo="0 - 1e1000", hi=1))
    assert e.path == "geometry.parameters.r.range[0]" and str(e) == f"geometry.parameters.r: range[0] {BEYOND}"


# ---- the two other refusals that repeated request text: a wrong value form and an unknown key -------------

def test_a_value_of_the_wrong_form_is_shown_cut():
    e = refusal(doc_with(XMAX, [1] * 100000))
    assert e.code == "E-VALUE-FORM" and len(str(e)) < 200 and "(300,000 characters)" in str(e)
    assert str(e).startswith("geometry.components.stack3d.domain.xmax: expected a number, got [1, 1, 1")


def test_a_python_fraction_over_the_digit_limit_is_shown_by_its_size():
    e = refusal(doc_with(XMAX, Fraction(10 ** 5000 + 1, 3)))
    assert e.code == "E-VALUE-FORM" and "a fraction of about 2^" in str(e) and len(str(e)) < 200


def test_an_unknown_key_is_shown_cut():
    d = copy.deepcopy(CARD)
    d["geometry"]["components"]["stack3d"]["k" * 100000] = 1
    e = refusal(d)
    assert e.code == "E-KEY-UNKNOWN" and len(str(e)) < 200
    assert str(e) == f'geometry.components.stack3d: unknown key "{"k" * 40}…" (100,000 characters)'


@pytest.mark.parametrize("route", ["/api/geometry-lab/evaluate", "/api/model3d/check"])
def test_the_routes_answer_those_refusals_short(route):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    client = TestClient(server.app, raise_server_exceptions=False)
    reply = client.post(route, json={"doc": doc_with(XMAX, [1] * 100000), "component": "stack3d"})
    assert reply.status_code == 200 and reply.json()["ok"] is False and len(reply.text) < 600, len(reply.text)
