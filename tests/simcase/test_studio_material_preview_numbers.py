# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The material preview reads its numbers from the body's text, bounded, before pydantic.

FastAPI read the body with ``json.loads``: ``1e400`` became ``inf`` and ``NaN`` a float ``nan``, so
``point_count`` 1e400, 1e999999999, NaN and Infinity answered 500 (pydantic's 422 for a non-finite
input could not be written as JSON), and a wavelength bound of 1e400 read "material physmat:Si has no
data in [inf, 2e-06] m". The route now reads the body with ``simcase.reader.parse`` (exact numbers;
NaN and Infinity refused) and each number with ``heat3d_runs.bounded_number``, the reader of the 3D
routes, so no float inf or nan is built. Every body it cannot use answers 422, as before, in the
``detail`` list shape of a validation error.
"""
import math

import pytest

OUT_OF_RANGE = "the number is out of range (at most 64 characters, with a power of ten from -300 to 300)"
BASE = '{"name": "physmat:Si", "vacuum_wavelength_minimum": %s, "vacuum_wavelength_maximum": %s, "point_count": %s}'


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app, raise_server_exceptions=False)


def post(client, minimum="4e-7", maximum="2e-6", count="100"):
    return client.post("/api/materials/preview", content=(BASE % (minimum, maximum, count)).encode(),
                       headers={"Content-Type": "application/json"})


def detail(reply):
    assert reply.status_code == 422, reply.text
    body = reply.json()["detail"]
    assert isinstance(body, list) and len(body) == 1
    return body[0]


@pytest.mark.parametrize("count", ["1e400", "1e999999999", "-1e400", "9" * 999])
def test_a_count_out_of_the_bounded_range_is_422_out_of_range(client, count):
    d = detail(post(client, count=count))
    assert d["loc"] == ["body", "point_count"] and d["msg"] == "point_count: " + OUT_OF_RANGE


@pytest.mark.parametrize("constant", ["NaN", "Infinity", "-Infinity"])
def test_a_non_finite_constant_is_422_not_readable_json(client, constant):
    for reply in (post(client, count=constant), post(client, minimum=constant), post(client, maximum=constant)):
        d = detail(reply)
        assert d["type"] == "json_invalid" and d["loc"] == ["body", 0]
        assert d["msg"] == f"the request is not readable JSON: {constant} is not JSON; a document holds finite numbers only"


@pytest.mark.parametrize("field,minimum,maximum", [("vacuum_wavelength_minimum", "1e400", "2e-6"),
                                                   ("vacuum_wavelength_maximum", "4e-7", "1e400"),
                                                   ("vacuum_wavelength_maximum", "4e-7", "1e999999999")])
def test_a_wavelength_bound_out_of_range_is_422_and_never_reads_inf(client, field, minimum, maximum):
    reply = post(client, minimum=minimum, maximum=maximum)
    d = detail(reply)
    assert d["loc"] == ["body", field] and d["msg"] == f"{field}: " + OUT_OF_RANGE
    assert "inf" not in reply.text and "nan" not in reply.text


def test_the_handler_never_receives_a_non_finite_float(client):
    # preview_request is what the route hands its body to: a MaterialPreview or the 422 reply, never a model
    # holding inf or nan
    from simcase.studio import server
    bodies = [("1e400", "2e-6", "100"), ("4e-7", "1e400", "100"), ("4e-7", "2e-6", "1e400"), ("NaN", "2e-6", "100"),
              ("4e-7", "Infinity", "100"), ("4e-7", "2e-6", "NaN"), ("-1e400", "2e-6", "100"), ("4e-7", "2e-6", "100")]
    models = []
    for minimum, maximum, count in bodies:
        model, refusal = server.preview_request((BASE % (minimum, maximum, count)).encode())
        assert (model is None) != (refusal is None)
        if model is not None:
            models.append(model)
            assert math.isfinite(model.vacuum_wavelength_minimum) and math.isfinite(model.vacuum_wavelength_maximum)
            assert isinstance(model.point_count, int)
        else:
            assert refusal.status_code == 422
    assert len(models) == 1 and models[0].point_count == 100
    reply = post(client)
    assert reply.status_code == 200 and len(reply.json()["vacuum_wavelength"]["values"]) == 100


def test_unusable_bodies_keep_their_422(client):
    # wrong types and the count's range words are as before; a body of spaces is unreadable JSON
    assert detail(post(client, count='"x"'))["loc"] == ["body", "point_count"]
    assert post(client, count="5000000").json()["detail"] == (
        "point_count is the number of wavelengths to sample, from 2 to 10000; 5000000 was asked")
    assert detail(client.post("/api/materials/preview", content=b"   ", headers={"Content-Type": "application/json"}))["type"] == "json_invalid"


# ---- strings, null, the threadpool and a long count -------------------------------------------------------

@pytest.mark.parametrize("field", ["vacuum_wavelength_minimum", "vacuum_wavelength_maximum"])
@pytest.mark.parametrize("text", ['"inf"', '"-inf"', '"Infinity"', '"-Infinity"', '"NaN"', '"nan"', '"1e400"', '"-1e400"'])
def test_a_wavelength_written_as_a_non_finite_string_is_422_and_never_inf(client, field, text):
    from simcase.studio import server
    minimum, maximum = (text, "2e-6") if field == "vacuum_wavelength_minimum" else ("4e-7", text)
    model, refusal = server.preview_request((BASE % (minimum, maximum, "100")).encode())
    assert model is None and refusal.status_code == 422
    d = detail(post(client, minimum=minimum, maximum=maximum))
    assert d["loc"] == ["body", field] and d["type"] == "finite_number"
    assert d["msg"] == "Input should be a finite number"


def test_a_wavelength_written_as_a_finite_string_is_read_as_before(client):
    reply = post(client, minimum='"4e-7"', maximum='"2e-6"')
    assert reply.status_code == 200 and len(reply.json()["vacuum_wavelength"]["values"]) == 100


def test_a_body_of_null_is_answered_in_true_words(client):
    reply = client.post("/api/materials/preview", content=b"null", headers={"Content-Type": "application/json"})
    d = detail(reply)
    assert d["loc"] == ["body"] and d["type"] == "model_type"
    assert d["msg"] == "Input should be a valid dictionary or instance of MaterialPreview"


def test_the_material_is_evaluated_in_the_threadpool(client, monkeypatch):
    # the body is read on the event loop; the physmat evaluation runs in run_in_threadpool, off the loop
    import threading
    import physmat
    from simcase.studio import server
    loop_thread, seen = [], []
    real = physmat.material

    def material(name):
        seen.append(threading.current_thread().name)
        return real(name)
    monkeypatch.setattr(server.physmat, "material", material)
    real_body = server.preview_request
    monkeypatch.setattr(server, "preview_request", lambda raw: loop_thread.append(threading.current_thread().name) or real_body(raw))
    assert post(client).status_code == 200
    assert seen and loop_thread and seen[0] != loop_thread[0]


@pytest.mark.parametrize("count,shown", [("5000000", "5000000"), ("1e300", "a number of 301 digits"),
                                         ("-1e300", "a number of 301 digits"), ("1" * 16, "a number of 16 digits"),
                                         ("1" * 15, "1" * 15)])
def test_the_count_range_refusal_never_prints_a_long_integer(client, count, shown):
    reply = post(client, count=count)
    assert reply.status_code == 422 and reply.json()["detail"] == (
        f"point_count is the number of wavelengths to sample, from 2 to 10000; {shown} was asked")


@pytest.mark.parametrize("field", ["vacuum_wavelength_minimum", "vacuum_wavelength_maximum", "point_count", "name"])
def test_a_long_string_is_not_repeated_whole(client, field):
    # pydantic's 422 carries the input: a 320,000-character string came back whole (320,131 bytes)
    body = {"name": "physmat:Si", field: "1" * 320000} if field != "name" else {"name": 7, "point_count": "x" * 320000}
    reply = client.post("/api/materials/preview", json=body)
    assert reply.status_code == 422 and len(reply.text) < 600, len(reply.text)
    long = [d["input"] for d in reply.json()["detail"] if isinstance(d.get("input"), str) and len(d["input"]) > 80]
    assert long and all(x.endswith("… (320,000 characters)") and len(x) == 80 + len("… (320,000 characters)") for x in long)


def test_a_short_input_is_still_shown_whole(client):
    reply = client.post("/api/materials/preview", json={"name": "physmat:Si", "point_count": "abc"})
    assert detail(reply)["input"] == "abc"


# ---- any long input, and a long material name, are cut in what the route returns ------------------------

S = "9" * 320000


@pytest.mark.parametrize("body,kind", [({"material": S}, "missing"), ([S], "model_type"), ({"name": {"a": S}}, "string_type")])
def test_an_input_that_is_not_a_short_string_is_cut_on_its_json_text(client, body, kind):
    import json
    reply = client.post("/api/materials/preview", json=body)
    d = detail(reply)
    text = json.dumps(body["name"] if kind == "string_type" else body)
    assert d["type"] == kind and len(reply.text) < 700, len(reply.text)
    assert d["input"] == f"{text[:80]}… ({len(text):,} characters)"


@pytest.mark.parametrize("body", [{"material": "x"}, ["x"], {"name": {"a": "x"}}])
def test_a_short_input_of_any_kind_is_shown_as_before(client, body):
    d = detail(client.post("/api/materials/preview", json=body))
    assert d["input"] == (body["name"] if isinstance(body, dict) and "name" in body else body)


@pytest.mark.parametrize("name,shown", [(S, "'" + S[:80] + "…' (320,000 characters)"),
                                        ("physmat:" + S, None)],
                         # short ids: PYTEST_CURRENT_TEST holds the id, and Windows caps a variable at 32,767
                         ids=["plain", "physmat"])
def test_a_long_material_name_is_cut_in_the_404(client, name, shown):
    reply = client.post("/api/materials/preview", json={"name": name})
    assert reply.status_code == 404 and len(reply.text) < 700, len(reply.text)
    words = reply.json()["detail"]
    if shown is not None:
        assert words == f'{shown}: a library material is written "physmat:<Name>"'
    else:
        assert words.startswith(f"\"unknown material '{S[:80]}…' (320,000 characters); names are exact")


@pytest.mark.parametrize("name,words", [("Si", "'Si': a library material is written \"physmat:<Name>\""),
                                        ("physmat:Nope", None)])
def test_a_short_material_name_keeps_its_404(client, name, words):
    reply = client.post("/api/materials/preview", json={"name": name})
    assert reply.status_code == 404
    if words is not None:
        assert reply.json()["detail"] == words
    else:
        assert reply.json()["detail"].startswith("\"unknown material 'Nope'; names are exact")
