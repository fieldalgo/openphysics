# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The currents and the heat between bodies that meet three or more at an edge (cad_document_v17.md section 14): every body
balances, the rates come to those of an independent solve, and Studio's reader takes such a record and one without a current.

The references are finite volumes in the plane, of cells of 1/40 to 1/640 mm and extrapolated, that share no code with Studio:
a T and a square of blocks of 1 mm, 0.25 mm thick, at 1e6 S/m, with 1 mV on the left side."""
import json
import math
import subprocess
from pathlib import Path

import numpy as np
import pytest

import test_studio_cad_study as cad
from simcase.studio import cad_heat, cad_reuse, cad_study
from test_studio_cad_contact_area import TABLE, blocks, record_of
from test_studio_cad_study import native  # noqa: F401

STATIC = Path(cad_study.__file__).parent / "static"
T = [(0, 1, 0, 2), (1, 2, 0, 1), (1, 2, 1, 2)]
SQUARE = [(0, 1, 0, 1), (1, 2, 1, 2), (1, 2, 0, 1), (0, 1, 1, 2)]
REFERENCE = {"T": {"~body3|body6": 0.1166868, "~body3|body9": 0.0882243, "~body6|body9": -0.0882243},
             "square": {"~body3|body9": 0.0850793, "~body3|body12": 0.0850793, "~body6|body9": -0.0850793, "~body6|body12": -0.0850793}}
PLACES = {"T": T, "square": SQUARE}


@pytest.fixture(autouse=True)
def nothing_kept():
    cad_reuse.STORE.clear()
    yield
    cad_reuse.STORE.clear()


def joined(places, study, monkeypatch, sigma=1e6):
    """The blocks ``places``, bonded where they touch, with an electrode on the left of the first and the right of the second."""
    model, made = blocks(places)
    monkeypatch.setitem(cad.FIXTURES, "blocks", model)
    ends = [made[0][1]["left"], made[1][1]["right"]]
    conditions = [dict(id=f"bc9{i + 1}", kind="potential", volts=v, faces=[face]) for i, (face, v) in enumerate(zip(ends, (1e-3, 0.0)))]
    if study["kind"] != "electric":
        conditions.append(dict(id="bc94", kind="fixed_temperature", kelvin=300.0, faces=ends))
    return dict(cad.document("blocks", conditions, study, materials=[cad.material(electrical_conductivity=sigma)],
                             bodies=[dict(body=body, material="mat90") for body, _ in made]), version=17)


def imbalance(values, key):
    """The largest sum over a body of what leaves it through its faces and contacts, less what it makes, over that of the sizes."""
    terms = {b: [-v["generated_w"]] if key == "w" else [] for b, v in values["bodies"].items()}
    for face, rate in values["outward_" + key].items():
        terms[face.split("/")[0]].append(rate)
    for tag, entry in values["interfaces"].items():
        for body, sign in zip(tag[1:].split("|"), (1, -1)):
            terms[body].append(sign * entry[key])
    return max(abs(math.fsum(x)) / sum(map(abs, x)) for x in terms.values())


def error(values, key, name):
    return max(abs(values["interfaces"][tag][key] / rate - 1) for tag, rate in REFERENCE[name].items())


def read(records):
    script = f"""import {{isCadStudyRecord,isCadHeatRecord}} from {json.dumps((STATIC / 'workspace-cad-heat-record.mjs').as_uri())};
      import fs from 'node:fs'; console.log(JSON.stringify(JSON.parse(fs.readFileSync(0,'utf8')).map(r=>!!(isCadStudyRecord(r)||isCadHeatRecord(r)))));"""
    try:
        done = subprocess.run(["node", "--input-type=module", "-e", script], capture_output=True, text=True, timeout=120,
                              input=json.dumps([{k: v for k, v in r.items() if k != "measured"} for r in records]))
    except FileNotFoundError:
        pytest.skip("Node.js required")
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


@pytest.mark.parametrize("name", PLACES)
def test_the_currents_between_bodies_around_an_edge(native, monkeypatch, name):  # noqa: F811
    """One way and with a conductivity that follows the temperature, beside the heat of the same run."""
    doc = joined(PLACES[name], dict(kind="joule"), monkeypatch)
    coarse, fine = record_of(doc), record_of(doc, 0.25)
    loop = record_of(joined(PLACES[name], dict(kind="joule"), monkeypatch, sigma=TABLE))
    for record in (coarse, fine, loop):
        assert imbalance(record["values"]["electric"], "a") <= 1e-12 and imbalance(record["values"]["heat"], "w") <= 1e-9
    errors = [error(record["values"]["electric"], "a", name) for record in (coarse, fine)]
    assert errors[1] < 0.75 * errors[0] and errors[1] < 0.045                                     # 0.064 and 0.041 on the square
    assert read([coarse, fine, loop]) == [True] * 3


@pytest.mark.parametrize("name", PLACES)
def test_an_electrode_on_two_bodies_beside_a_third(native, monkeypatch, name):  # noqa: F811
    """1 mV on the tops of two blocks, 0 V under another: the nodes at the top of the edge are the electrode's, and the block without
    it there takes its current through them too. Left out, it was 1.2 % of the current of the T, and 2.5 % of the square's."""
    doc = joined(PLACES[name], dict(kind="joule"), monkeypatch)
    face = lambda n, side: f"body{3 * n}/extrude{3 * n - 1}/sketch{3 * n - 2}/{side}"
    top, under = [face(1, "end"), face(2, "end")], [face(3, "start")]
    doc["conditions"] = [dict(id="bc91", kind="potential", volts=1e-3, faces=top, unresolved=[]),
                         dict(id="bc92", kind="potential", volts=0.0, faces=under, unresolved=[]),
                         dict(id="bc93", kind="fixed_temperature", kelvin=310.0, faces=top, unresolved=[]),
                         dict(id="bc94", kind="fixed_temperature", kelvin=300.0, faces=under, unresolved=[])]
    record = record_of(doc)
    electric, heat = record["values"]["electric"], record["values"]["heat"]
    joule = math.fsum(b["joule_w"] for b in electric["bodies"].values())
    assert imbalance(electric, "a") <= 1e-12 and imbalance(heat, "w") <= 1e-9
    assert electric["power_w"] == pytest.approx(joule, rel=1e-12) and abs(electric["balance_a"]) <= 1e-12 * joule / 1e-3
    assert abs(heat["balance_w"]) <= 1e-9 * sum(map(abs, heat["conditions_w"].values()))
    assert electric["conditions"]["bc91"]["a"] == pytest.approx(-electric["conditions"]["bc92"]["a"], rel=1e-12) and read([record]) == [True]


@pytest.mark.parametrize("order", [1, 2])
def test_the_heat_between_bodies_around_an_edge(native, monkeypatch, order):  # noqa: F811
    """1 K where the voltage was, at 1000 W/(m K): the same numbers in W. At second order the error at 0.5 mm is under 2 %."""
    doc = joined(T, dict(kind="electric"), monkeypatch)
    ends = [c["faces"] for c in doc["conditions"]]
    doc = dict(doc, studies=[], materials=[cad.material(thermal_conductivity=1e3)], conditions=[
        dict(id=f"bc9{i}", kind="fixed_temperature", kelvin=k, faces=faces, unresolved=[]) for i, (k, faces) in enumerate(zip((301.0, 300.0), ends))])
    reply = cad_heat.run(doc, h_mm=0.5, jobs=cad.Jobs(), **(dict(element_order=2) if order == 2 else {}))
    assert reply["ok"], reply
    values = reply["record"]["values"]
    assert imbalance(values, "w") <= 1e-9 and error(values, "w", "T") < (0.02 if order == 2 else 0.055)
    assert read([reply["record"]]) == [True]


def test_a_run_without_a_current_is_read_and_a_false_one_is_not(native, monkeypatch):  # noqa: F811
    """Two blocks that touch at a corner only pass nothing but rounding."""
    record = record_of(joined(SQUARE[:2], dict(kind="electric"), monkeypatch))
    values = record["values"]
    size = 1e6 * 1e-3 * (0.5e-9) ** (1 / 3)                                                         # sigma V L
    assert abs(values["conditions"]["bc91"]["a"]) < 1e-15 * size
    off = json.loads(json.dumps(record))
    face = next(f for f in off["values"]["outward_a"] if f.endswith("-low"))
    off["values"]["outward_a"][face] += 1e-9 * size
    off["values"]["balance_a"] += 1e-9 * size
    assert read([record, off]) == [True, False]


def around(edges, n=4):
    """Contacts that meet at the line x = y = 0, z from 0 to 1: one half plane of side 1 to each angle of ``edges``, as triangles
    of ``n`` by ``n`` squares on common nodes, and the thirds of their areas."""
    nodes, number, faces = [], {}, {}

    def node(angle, i, k):
        key = (angle if i else None, i, k)
        if key not in number:
            number[key] = len(nodes)
            nodes.append((i / n * math.cos(angle), i / n * math.sin(angle), k / n))
        return number[key]
    for tag, angle in edges.items():
        faces[tag] = np.array([t for i in range(n) for k in range(n) for c in [[node(angle, i + a, k + b) for a, b in ((0, 0), (1, 0), (1, 1), (0, 1))]]
                               for t in ([c[0], c[1], c[2]], [c[0], c[2], c[3]])])
    return len(nodes), {tag: (f, np.full(f.shape, 0.5 / n**2 / 3), np.full(f.shape, 0.5 / n**2 / 6)) for tag, f in faces.items()}


@pytest.mark.parametrize("edges", [
    {"~a|b": 0.0, "~a|c": 2.0, "~b|c": 4.0},                                         # a ring of three
    {"~a|b": 0.0, "~b|c": 1.5, "~c|d": 3.0, "~a|d": 4.5},                            # a ring of four
    {"~a|b": 0.0, "~a|c": 2.0}], ids=["three", "four", "no ring"])
def test_a_uniform_flux_is_met_exactly_and_any_other_balances(edges):
    """What leaves the bodies at the line is given by their sum over their contacts only; the flux density beside it says the rest."""
    size, parts = around(edges)
    flux = np.array([0.7, -1.3])
    out = {b: np.zeros(size) for tag in edges for b in tag[1:].split("|")}
    exact = {}
    for tag, angle in edges.items():
        faces, load, _ = parts[tag]
        first, second = tag[1:].split("|")
        normal = np.array([-math.sin(angle), math.cos(angle)]) @ flux
        exact[tag] = normal
        flow = np.bincount(faces.ravel(), weights=load.ravel() * normal, minlength=size)
        out[first] += flow
        out[second] -= flow
    free = np.zeros(size, dtype=bool)
    assert cad_heat.meeting_contacts({t: p[0] for t, p in parts.items()}, size) == list(edges)
    assert cad_heat.meeting_rates(parts, out, free) == pytest.approx(exact, abs=1e-13)
    # any other outflow that adds up to nothing at every node: each body's contacts give what leaves it
    line = np.flatnonzero(np.bincount(np.concatenate([np.unique(p[0]) for p in parts.values()])) > 1)
    some = np.random.default_rng(1).normal(size=(len(out), len(line)))
    for b, x in zip(out, some - some.mean(axis=0)):
        out[b][line] += x
    rates = cad_heat.meeting_rates(parts, out, free)
    for b, total in out.items():
        assert sum(r * (b == t[1:].split("|")[0]) - r * (b == t[1:].split("|")[1]) for t, r in rates.items()) == pytest.approx(total.sum(), abs=1e-12)
