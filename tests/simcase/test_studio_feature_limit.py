# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio takes at most MAX_FEATURES_PER_COMPONENT features in a 2D or axisymmetric version 1 component.

Evaluating a component costs about n^2 for disjoint features and more when they overlap: 256 overlapping
circles took 524 s on /api/multiphysics/validate and 128 took 123 s. The limit is 64, by the rule fixed before
measuring (any synchronous check-equivalent over 60 s at 256 -> 128 -> 64). Studio's document body reader
(``bodies.read_envelope``) refuses a component with more features than the limit, by the raw list's length,
before any document is read or any geometry evaluated. The heat and Joule routes keep their own region bound
of 64 shapes (``geometry_limit_exceeded``, 413), which comes first there. Python and the CLI are not bounded.
The walk ignores a body of any other shape, which is left to the readers as before; it reads the geometry
version as the reader does (1, 1.0 and true are version 1).
"""
import copy
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
#: the installed package's Studio documents (the installed suite copies tests and examples, not package sources)
STATIC = Path(__import__("simcase").__file__).resolve().parent / "studio" / "static"
LIMIT = 64           # simcase.studio.limits.MAX_FEATURES_PER_COMPONENT, imported in the tests below


def load(rel):
    """A copied file under the suite root, or a Studio document of the installed package (static/<name>)."""
    base, rel = (STATIC, rel.removeprefix("static/")) if rel.startswith("static/") else (ROOT, rel)
    return json.loads((base / rel).read_text(encoding="utf-8"))


def heat_view():
    d = copy.deepcopy(load("static/multiphysics-template.json"))
    d["openphysics"] = "0.3"
    d["physics"] = {k: v for k, v in d["physics"].items() if v.get("type") == "thermal.steady2d"}
    d.pop("couplings", None)
    for m in d.get("materials", {}).values():
        for k in ("thermo_optic_coefficient", "reference_temperature"):
            m.pop(k, None)
    return d


def transient_view():
    d = heat_view()
    for p in d["physics"].values():
        p["type"] = "thermal.transient2d"
        p["initial_temperature"] = "300 K"
    for m in d.get("materials", {}).values():
        m.setdefault("volumetric_heat_capacity", "1.6e6 J/(m^3 K)")
    d["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1, 2]}}
    return d


def model3d_with_2d():
    d = load("static/model3d-layer-stack-3d.json")
    xs = load("static/multiphysics-template.json")["geometry"]["components"]["xs"]
    d["geometry"]["components"]["xs"] = xs
    return d


def thermal_body(doc):
    return {"doc": doc, "client_revision": 3, "request_seq": 5}


ENVELOPE = [  # (route, document, component holding the features, extra envelope keys)
    ("/api/validate", lambda: load("examples/simcase/geometry_v1_soi_strip.json"), "xs", {}),
    ("/api/mesh", lambda: load("examples/simcase/geometry_v1_soi_strip.json"), "xs", {}),
    ("/api/run", lambda: load("examples/simcase/geometry_v1_soi_strip.json"), "xs", {}),
    ("/api/multiphysics/validate", lambda: load("static/multiphysics-template.json"), "xs", {}),
    ("/api/multiphysics/run", lambda: load("static/multiphysics-template.json"), "xs", {}),
    ("/api/geometry-lab/evaluate", lambda: load("static/multiphysics-template.json"), "xs", {"component": "xs"}),
] + [(r, model3d_with_2d, "xs", {}) for r in ("/api/model3d/display", "/api/model3d/section", "/api/model3d/check",
                                            "/api/model3d/selection", "/api/model3d/mesh/estimate", "/api/model3d/mesh",
                                            "/api/model3d/run")]
THERMAL = [("/api/thermal/validate", heat_view, "xs"), ("/api/thermal/run", heat_view, "xs"),
           ("/api/thermal/transient/validate", transient_view, "xs"), ("/api/thermal/transient/run", transient_view, "xs"),
           ("/api/joule/validate", lambda: load("examples/simcase/joule_temperature_regions.json"), "strip"),
           ("/api/joule/run", lambda: load("examples/simcase/joule_temperature_regions.json"), "strip")]
WORDS = "component {c!r}: {n} features; Studio takes at most 64 per component."


def with_features(doc, comp, n):
    d = copy.deepcopy(doc)
    feats = d["geometry"]["components"][comp]["features"]
    first = feats[0]
    feats += [dict(copy.deepcopy(first), name=f"q{i}") for i in range(n - len(feats))]
    assert len(feats) == n
    return d


@pytest.fixture(scope="module")
def server():
    pytest.importorskip("fastapi")
    from simcase.studio import server
    return server


@pytest.fixture
def client(server):
    from fastapi.testclient import TestClient
    return TestClient(server.app, raise_server_exceptions=False)


@pytest.fixture
def evaluations(monkeypatch):
    from simcase import geometry_engine, registry
    calls = []
    real = geometry_engine.evaluate_component
    monkeypatch.setattr(geometry_engine, "evaluate_component", lambda comp, *a, **k: calls.append(comp.name) or real(comp, *a, **k))
    import dataclasses
    for kind in registry.kinds():        # no solve runs at 256: every runner refuses at once
        monkeypatch.setitem(registry._KINDS, kind.name, dataclasses.replace(kind, run=lambda *a, **k: (_ for _ in ()).throw(RuntimeError("no solve in this test"))))
    return calls


def post(client, route, doc, extra, thermal):
    body = thermal_body(doc) if thermal else {"doc": doc, **extra}
    return client.post(route, content=json.dumps(body).encode(), headers={"Content-Type": "application/json"})


CASES = [(r, d, c, e, False) for r, d, c, e in ENVELOPE]


@pytest.mark.parametrize("route,doc,comp,extra,thermal", CASES, ids=[c[0] for c in CASES])
def test_over_the_limit_is_refused_before_any_evaluation(client, evaluations, route, doc, comp, extra, thermal):
    reply = post(client, route, with_features(doc(), comp, LIMIT + 1), extra, thermal)
    words = WORDS.format(c=comp, n=LIMIT + 1)
    path = f"geometry.components.{comp}.features"
    assert evaluations == [], (route, reply.status_code, reply.text[:300])
    body = reply.json()
    assert reply.status_code == 400
    assert body["detail"] == words
    assert [{k: d[k] for k in ("code", "severity", "path", "message")} for d in body["diagnostics"]] == [
        {"code": "E-DOMAIN", "severity": "error", "path": path, "message": words}]


@pytest.mark.parametrize("route,doc,comp,extra,thermal", CASES, ids=[c[0] for c in CASES])
def test_at_the_limit_is_answered(client, evaluations, route, doc, comp, extra, thermal):
    reply = post(client, route, with_features(doc(), comp, LIMIT), extra, thermal)
    assert reply.status_code != 500, (route, reply.text[:300])
    assert "Studio takes at most" not in reply.text, route
    finish(client, reply)


def finish(client, reply):
    """Wait for a job the reply started (the optical or multiphysics run) to end inside the test, while its
    solvers are still replaced: a job thread left running wrote to stdout after the interpreter began to
    exit, and pytest then ended with status 120."""
    import time
    job = reply.json().get("job") if reply.status_code == 200 else None
    if not isinstance(job, str):
        return
    url = f"/api/multiphysics/jobs/{job}" if job.startswith("mp-") else f"/api/jobs/{job}"
    t0 = time.time()
    while client.get(url).json().get("status") in ("running", "queued", "starting"):
        assert time.time() - t0 < 120, (url, "still running")
        time.sleep(0.1)


def test_the_constant_and_its_dimensions():
    from simcase.studio import limits
    assert limits.MAX_FEATURES_PER_COMPONENT == LIMIT
    assert limits.BOUNDED_DIMENSIONS == frozenset({"2d", "axisymmetric"})


def test_axisymmetric_is_bounded_and_3d_is_not():
    from simcase.studio import limits
    d = with_features(load("static/multiphysics-template.json"), "xs", LIMIT + 1)
    d["geometry"]["components"]["xs"]["dimension"] = "axisymmetric"
    assert limits.feature_count_refusal(d) == ("geometry.components.xs.features", WORDS.format(c="xs", n=LIMIT + 1))
    d["geometry"]["components"]["xs"]["dimension"] = "3d"
    assert limits.feature_count_refusal(d) is None


def _shapes(doc, comp):
    """Bodies whose shape is wrong at one step of the walk; each keeps 300 features where it can."""
    g = lambda d: d["geometry"]
    c = lambda d: d["geometry"]["components"][comp]
    out = []

    def case(name, change):
        d = with_features(doc, comp, 300)
        change(d)
        out.append((name, d))
    case("geometry missing", lambda d: d.pop("geometry"))
    case("geometry a list", lambda d: d.__setitem__("geometry", [g(d)]))
    case("geometry a string", lambda d: d.__setitem__("geometry", "x"))
    case("components missing", lambda d: g(d).pop("components"))
    case("components a list", lambda d: g(d).__setitem__("components", [c(d)]))
    case("a component a list", lambda d: g(d)["components"].__setitem__(comp, [c(d)]))
    case("a component a number", lambda d: g(d)["components"].__setitem__(comp, 3))
    case("features missing", lambda d: c(d).pop("features"))
    case("features an object", lambda d: c(d).__setitem__("features", {"a": c(d)["features"][0]}))
    case("features a string", lambda d: c(d).__setitem__("features", "x" * 300))
    case("version missing", lambda d: g(d).pop("version"))
    case("version a string", lambda d: g(d).__setitem__("version", "1"))
    case("version 2", lambda d: g(d).__setitem__("version", 2))
    case("dimension missing", lambda d: c(d).pop("dimension"))
    case("dimension a number", lambda d: c(d).__setitem__("dimension", 2))
    case("dimension a list", lambda d: c(d).__setitem__("dimension", ["2d"]))
    return out


SHAPE_ROUTES = [("/api/multiphysics/validate", "static/multiphysics-template.json", False),
                ("/api/validate", "examples/simcase/geometry_v1_soi_strip.json", False)]


@pytest.mark.parametrize("route,rel,thermal", SHAPE_ROUTES)
def test_bodies_of_another_shape_are_left_to_the_readers(client, monkeypatch, route, rel, thermal):
    from simcase.studio import limits
    doc = heat_view() if rel is None else load(rel)
    shapes = _shapes(doc, "xs")
    assert len(shapes) >= 8
    for name, d in shapes:
        assert limits.feature_count_refusal(d) is None, name
    with_check = [post(client, route, d, {}, thermal) for _, d in shapes]
    monkeypatch.setattr(limits, "feature_count_refusal", lambda tree: None)  # both readers call it through the module
    without = [post(client, route, d, {}, thermal) for _, d in shapes]
    for (name, _), a, b in zip(shapes, with_check, without):
        assert (a.status_code, a.content) == (b.status_code, b.content), name


@pytest.mark.parametrize("key,shown", [("a'b", '"a\'b"'), ('a"b', '"a\\"b"'), ("a\\b", '"a\\\\b"'),
                                       ("\u00fc", '"\\u00fc"'), ("a\u0007", '"a\\u0007"'), ("xs\n", '"xs\\n"')])
def test_any_key_is_bounded_and_quoted_unambiguously(client, evaluations, key, shown):
    # "xs\n" passes the reader's component name rule (ID_RE ends in $, which matches before a final
    # newline), so the bound cannot leave odd names to the reader: every key is counted, and a key
    # that is not plain is shown as a JSON string
    from simcase.studio import limits
    d = with_features(load("static/multiphysics-template.json"), "xs", LIMIT + 1)
    comps = d["geometry"]["components"]
    comps[key] = comps.pop("xs")
    words = f"component {shown}: {LIMIT + 1} features; Studio takes at most {LIMIT} per component."
    assert limits.feature_count_refusal(d)[1] == words
    reply = post(client, "/api/multiphysics/validate", d, {}, False)
    assert reply.status_code == 400 and reply.json()["detail"] == words and evaluations == []


def test_a_plain_key_is_shown_in_single_quotes():
    from simcase.studio import limits
    for key in ("xs", "A_b-9", "_" + "z" * 63):
        assert limits.quoted_name(key) == f"'{key}'" == repr(key)


@pytest.mark.parametrize("version", [1, 1.0, True])
def test_the_version_is_read_as_the_reader_reads_it(version):
    # the reader takes 1.0 and true as version 1 (geometry_document._Reader: version != 1 refuses), as the 3D bound does
    from simcase.studio import limits
    d = with_features(load("static/multiphysics-template.json"), "xs", LIMIT + 1)
    d["geometry"]["version"] = version
    assert limits.feature_count_refusal(d) == ("geometry.components.xs.features", WORDS.format(c="xs", n=LIMIT + 1))


@pytest.mark.parametrize("count", [LIMIT + 1, 257])
@pytest.mark.parametrize("route,doc,comp", THERMAL, ids=[c[0] for c in THERMAL])
def test_the_heat_and_joule_routes_keep_their_region_bound_first(client, evaluations, route, doc, comp, count):
    # their own bound of 64 shapes (thermal_regions_api.RegionLimits.max_shapes) answers, never the words above
    reply = post(client, route, with_features(doc(), comp, count), {}, True)
    assert evaluations == [], (route, reply.text[:300])
    assert reply.status_code == 413, (route, reply.status_code, reply.text[:300])
    error = reply.json()["error"]
    assert error["code"] == "geometry_limit_exceeded" and f"has {count} shapes" in error["message"], error
    assert "Studio takes at most" not in reply.text


@pytest.mark.parametrize("route,doc,comp", THERMAL, ids=[c[0] for c in THERMAL])
def test_the_heat_and_joule_routes_answer_at_the_limit(client, evaluations, route, doc, comp):
    reply = post(client, route, with_features(doc(), comp, LIMIT), {}, True)
    assert reply.status_code != 500 and "geometry_limit_exceeded" not in reply.text, (route, reply.text[:300])


def test_the_heat_and_joule_reader_does_not_call_the_feature_bound(client, monkeypatch):
    from simcase.studio import limits

    def forbidden(_tree):
        raise AssertionError("the heat and Joule reader called the feature bound")
    monkeypatch.setattr(limits, "feature_count_refusal", forbidden)
    for route, doc, comp in THERMAL:
        reply = post(client, route, with_features(doc(), comp, LIMIT + 1), {}, True)
        assert reply.status_code == 413, (route, reply.text[:300])
