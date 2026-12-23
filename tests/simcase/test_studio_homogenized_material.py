# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A periodic cell's result as a material of the open document in Studio (``material_api``).

Criteria fixed on 2026-12-23 before the implementation (docs/packages/simcase/studio_3d.md), here:
- HS3: the entry from the two files is, letter for letter, what ``simcase material`` prints;
- HS4: the document Studio adds it to is the one ``simcase material --into`` writes;
- HS6: every refusal in the command line's words, and the document as it was;
- HS8: an untrusted archive: large, pickled, foreign or oddly named members are refused without being unpacked, and
  nothing is written to disk.
"""
from __future__ import annotations

import copy
import io
import json
import struct
import subprocess
import sys
import tracemalloc
import zipfile
from pathlib import Path

import numpy as np
import pytest
from fastapi.testclient import TestClient

from simcase import Document, cli, run
from simcase.studio import app, material_api

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import test_effective_material as em  # noqa: E402
import test_effective_thermoelastic as et  # noqa: E402

FILES, ADD = "/api/model3d/material/files", "/api/model3d/material/add"
PART = et.heated((2, 2, 3), et.BLOCK, 1, (*et.SIDES, "z0"), table={"glue": et.materials()["soft"]})


@pytest.fixture(scope="module")
def client():
    with TestClient(app) as cl:
        yield cl


@pytest.fixture(scope="module")
def folders(tmp_path_factory):
    """Saved results: a layer cell with expansion and conductivity (k left out), one of one conductivity, a 2D cell."""
    out = {}
    one = {m: {**et.materials()["soft"], "poisson_ratio": nu} for m, nu in (("stiff", 0.2), ("soft", 0.4))}
    flat = json.loads((em.EXAMPLES / "homogenization_fiber_composite.json").read_text(encoding="utf-8"))
    for name, doc in {"layers": et.cell(), "whole": et.cell(materials=one), "flat": flat}.items():
        out[name] = tmp_path_factory.mktemp("cells") / name
        run(Document.from_dict(doc), verbose=False).save(out[name])
    return out


def body(summary: bytes, fields: bytes) -> bytes:
    return b'{"summary_bytes":%d}\n' % len(summary) + summary + fields


def files_of(folder) -> list:
    return [(Path(folder) / n).read_bytes() for n in ("summary.json", "fields.npz")]


def send(client, summary, fields):
    return client.post(FILES, content=body(summary, fields), headers={"Content-Type": "application/octet-stream"})


def command(*arguments):
    done = subprocess.run([sys.executable, "-m", "simcase", "material", *map(str, arguments)], capture_output=True,
                          text=True, encoding="utf-8")
    return done.returncode, done.stdout, done.stderr


@pytest.mark.parametrize("name", ["layers", "whole"])
def test_hs3_hs4_the_entry_and_the_document_of_the_command_line(client, folders, tmp_path, name):
    reply = send(client, *files_of(folders[name]))
    assert reply.status_code == 200 and reply.headers["cache-control"] == "no-store"
    got = reply.json()
    code, out, err = command(folders[name])
    assert code == 0 and got["text"] + "\n" == out and got["material"] == json.loads(out)
    assert (f"note: {got['omitted']}\n" if got["omitted"] else "") == err
    assert got["omitted"] is None and isinstance(got["material"]["thermal_conductivity"], str if name == "whole" else list)
    model, new = tmp_path / "model.json", tmp_path / "new.json"
    # numbers keep their digits as written through the route, as they do through the command
    text = json.dumps(PART).replace('"poisson_ratio": 0.4', '"poisson_ratio": 0.400')
    model.write_text(text, encoding="utf-8")
    assert command(folders[name], "--into", model, "--name", "board", "-o", new)[0] == 0
    sent = '{"doc": %s, "name": "board", "material": %s}' % (text, got["text"])
    added = client.post(ADD, content=sent, headers={"Content-Type": "application/json"})
    assert added.status_code == 200 and added.json() == {"doc": json.loads(new.read_text(encoding="utf-8")), "omitted": None}
    assert '"poisson_ratio":0.400' in added.text


def test_hk8_hk9_a_document_that_reads_one_conductivity(client, folders, tmp_path):
    """Three values are left out of it, with the command line's document and words."""
    model, new = tmp_path / "model.json", tmp_path / "new.json"
    doc = {**copy.deepcopy(PART), "physics": {"p": {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"}}}}
    model.write_text(json.dumps(doc), encoding="utf-8")
    code, _out, err = command(folders["layers"], "--into", model, "--name", "board", "-o", new)
    kept = send(client, *files_of(folders["layers"])).json()["material"]
    added = client.post(ADD, json={"doc": doc, "name": "board", "material": kept}).json()
    assert code == 0 and added["doc"] == json.loads(new.read_text(encoding="utf-8"))
    assert err == f"note: {added['omitted']}\n" and "does not read three values" in added["omitted"]
    assert "thermal_conductivity" not in added["doc"]["materials"]["board"]
    doc["physics"]["p"] = {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}
    model.write_text(json.dumps(doc), encoding="utf-8")
    code, _out, err = command(folders["layers"], "--into", model, "--name", "board", "-o", tmp_path / "none.json")
    reply = client.post(ADD, json={"doc": doc, "name": "board", "material": kept})
    assert (code, reply.status_code) == (2, 400) and err == f"error: {reply.json()['detail']}\n"
    assert "does not read the cell's orthotropic stiffness" in err and not (tmp_path / "none.json").exists()


# --------------------------------------------------------------------------- HS6

def saved_heat(tensor) -> list:
    """The two files of a conductivity result."""
    data = io.BytesIO()
    np.savez(data, thermal_conductivity=np.asarray(tensor, dtype=float))
    return [json.dumps(em.Result(np.asarray(tensor, dtype=float), em.CONDUCTIVITY).summary()).encode(), data.getvalue()]


def saved(tensor, alpha=None) -> list:
    """The two files of a result with the given tensors."""
    summary = et.Result(tensor, alpha)._summary | {"physics_type": "mechanics.homogenization3d"}
    data, arrays = io.BytesIO(), {"elasticity_tensor": np.asarray(tensor, dtype=float)}
    if alpha is not None:
        arrays["linear_expansion_coefficient"] = np.asarray(alpha, dtype=float)
    np.savez(data, **arrays)
    return [json.dumps(summary).encode(), data.getvalue()]


def turned():
    r = em.rotation(np.random.default_rng(3))
    tensor = em.rotate_elasticity_tensor(elasticity_tensor=em.PLY, orientation=r)
    return tensor / 2 + tensor.T / 2


def test_hs6_refusals_of_a_result_are_the_command_lines(client, folders, tmp_path, capsys):
    whole = files_of(folders["layers"])
    cases = {"coupled": saved(em.coupled(0, 3, 0.3)), "turned": saved(turned()),
             "sheared": saved(em.PLY, [1e-5, 2e-5, 3e-5, 1e-5, 0, 0]), "2d": files_of(folders["flat"]),
             "coupled heat": saved_heat([[2.0, 0.5, 0], [0.5, 1, 0], [0, 0, 1]]),
             "cut": [whole[0], whole[1][:len(whole[1]) // 2]], "empty": [whole[0], b""],
             "no summary": [b"{", whole[1]], "other": saved(em.PLY)}
    summary = json.loads(cases["other"][0])
    summary["elasticity_tensor"][0]["values"][0] *= 2
    cases["other"][0] = json.dumps(summary).encode()
    words = {}
    for name, (summary, fields) in cases.items():
        folder = tmp_path / name
        folder.mkdir()
        (folder / "summary.json").write_bytes(summary)
        (folder / "fields.npz").write_bytes(fields)
        assert cli.main(["material", str(folder)]) == 2
        said = capsys.readouterr().err.strip().removeprefix("error: ")
        reply = send(client, summary, fields)
        words[name] = reply.json()["detail"]
        assert reply.status_code == 400 and words[name] == said.replace(str(folder), "the result", 1), name
    assert "turned axes" in words["turned"] and "shears" in words["sheared"] and "one layer" in words["2d"]
    assert "k(x, y) = 0.5 W/(m K)" in words["coupled heat"]
    assert "do not hold the same" in words["other"] and words["cut"] == words["empty"]


def test_hs6_refusals_of_a_document_are_the_command_lines(client, folders, tmp_path, capsys):
    material = send(client, *files_of(folders["layers"])).json()["material"]
    old = {**copy.deepcopy(PART), "openphysics": "0.2"}
    for name, doc in (("glue", PART), ("", PART), ("board", old)):
        model = tmp_path / "model.json"
        model.write_text(json.dumps(doc), encoding="utf-8")
        assert cli.main(["material", str(folders["layers"]), "--into", str(model), "--name", name, "-o",
                         str(tmp_path / "new.json")]) == 2
        said = capsys.readouterr().err.splitlines()[-1].removeprefix("error: ")
        reply = client.post(ADD, json={"doc": doc, "name": name, "material": material})
        assert reply.status_code == 400 and reply.json()["detail"] == said
        assert not (tmp_path / "new.json").exists()
    for wrong in ({"name": 3, "material": material}, {"name": "a", "material": "steel"}, {"name": "a"}):
        assert client.post(ADD, json={"doc": PART, **wrong}).status_code == 400


# --------------------------------------------------------------------------- HS8

def archive(members, compression=zipfile.ZIP_DEFLATED) -> bytes:
    data = io.BytesIO()
    with zipfile.ZipFile(data, "w", compression) as z:
        for name, content in members:
            z.writestr(name, content)
    return data.getvalue()


def npy(array, **options) -> bytes:
    data = io.BytesIO()
    np.save(data, array, **options)
    return data.getvalue()


def claims(shape) -> bytes:
    """An array file whose header claims ``shape`` and that holds nothing."""
    data = io.BytesIO()
    np.lib.format.write_array_header_1_0(data, {"descr": "<f8", "fortran_order": False, "shape": shape})
    return data.getvalue()


def test_hs8_an_untrusted_archive(client, folders, tmp_path, monkeypatch):
    summary, fields = files_of(folders["layers"])
    tensor = npy(em.PLY)
    bomb = archive([("elasticity_tensor.npy", bytes(300 * 2 ** 20))])
    assert len(bomb) < 2 ** 20
    lying = bytearray(bomb)                               # the directory says the member is small
    at = lying.rfind(b"PK\1\2")
    struct.pack_into("<L", lying, at + 24, 416)
    many = archive([(f"{i}.npy", b"") for i in range(2000)])
    unread = {"a large tensor": bomb, "a member that lies about its size": bytes(lying),
              "a claimed shape": archive([("elasticity_tensor.npy", claims((10 ** 6, 10 ** 6)))]),
              "a pickle": archive([("elasticity_tensor.npy", npy(np.array([{"a": 1}], dtype=object), allow_pickle=True))]),
              "another compression": archive([("elasticity_tensor.npy", tensor)], zipfile.ZIP_LZMA),
              "a comment": fields[:-2] + b"\1\0x"}
    foreign = {"another array": archive([("elasticity_tensor.npy", tensor), ("extra.npy", tensor)]),
               "a path": archive([("../elasticity_tensor.npy", tensor)]),
               "an absolute path": archive([("/elasticity_tensor.npy", tensor)]),
               "a bare file": archive([("elasticity_tensor", tensor)]), "many entries": many,
               "a directory elsewhere": b"x" + fields}
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("tempfile.tempdir", str(tmp_path))
    tracemalloc.start()
    try:
        for cases, message in ((unread, "the result: no elasticity_tensor in fields.npz"),
                               (foreign, "is not the file of a homogenization result")):
            for name, data in cases.items():
                tracemalloc.reset_peak()
                before = tracemalloc.get_traced_memory()[0]
                reply = send(client, summary, data)
                assert reply.status_code == 400 and message in reply.json()["detail"], name
                assert tracemalloc.get_traced_memory()[1] - before < 100 * 2 ** 20, name
    finally:
        tracemalloc.stop()
    assert list(tmp_path.iterdir()) == []


def test_hs8_arrays_of_another_kind_and_summaries_that_cannot_be_shown(client, folders, tmp_path):
    """Each is answered with the refusal, never with a server error, and without making the array it claims."""
    for name, content in em.FOREIGN_ARRAYS.items():
        em.with_array(folders["whole"], tmp_path, "elasticity_tensor", content)
        tracemalloc.start()
        try:
            r = send(client, *files_of(tmp_path))
            assert tracemalloc.get_traced_memory()[1] < 20 * 2 ** 20, name
        finally:
            tracemalloc.stop()
        assert r.status_code == 400 and "no elasticity_tensor in fields.npz" in r.json()["detail"], name
    for name in ("text", "another shape"):
        em.with_array(folders["whole"], tmp_path, "linear_expansion_coefficient", em.FOREIGN_ARRAYS[name])
        assert send(client, *files_of(tmp_path)).status_code == 400
    summary, fields = files_of(folders["whole"])
    for key in ("name", "physics_type"):
        half = json.dumps({**json.loads(summary), key: "\ud800"}).encode()
        r = send(client, half, fields)
        assert r.status_code == 400 and "no readable summary.json" in r.json()["detail"]


def test_hs8_the_request_itself(client, folders, monkeypatch):
    summary, fields = files_of(folders["layers"])
    whole = body(summary, fields)
    for wrong in (b"", b"{}\n" + whole, b'{"summary_bytes":-1}\n', b'{"summary_bytes":true}\nx', b'{"summary_bytes":9}\nx',
                  b'{"summary_bytes":1e0}\nx', b"[1]\n", summary + fields):
        reply = client.post(FILES, content=wrong)
        assert reply.status_code == 400 and reply.json()["detail"] == material_api.NOT_FRAMED, wrong[:30]
    monkeypatch.setattr(material_api, "FILES_BYTES", len(whole) - 1)
    assert client.post(FILES, content=whole).status_code == 413                       # said before
    assert client.post(FILES, content=iter([whole[:100], whole[100:]])).status_code == 413     # and while reading
    monkeypatch.setattr(material_api, "FILES_BYTES", len(whole))
    assert client.post(FILES, content=whole).status_code == 200
    assert client.post(FILES, content=whole, headers={"Origin": "http://evil.example"}).status_code == 403
