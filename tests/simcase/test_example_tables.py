# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The supported-documents tables name every shipped example under its physics type.

`python -m simcase example <name>` prints the documents of ``examples.names()``;
the package README and its English and Korean documentation pages list them in a
table so a reader can find them. Field-layout IDs are internal and not checked.
The installed-package run has no ``packages/`` tree; there the README is read
from the installed distribution's long description, which carries the same table.
"""
from importlib import metadata
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

from simcase import cli, examples
from simcase.schema import Document, DocumentError

ROOT = Path(__file__).resolve().parents[2]
PAGES = [
    "packages/simcase/README.md",
    "docs/packages/simcase/overview.md",
    "docs/locales/ko/pages/packages/simcase/overview.md",
]
HEADERS = ("| Physics type |", "| 물리 유형 |")
CODE = re.compile(r"`([^`]+)`")


def physics_type(doc):
    (entry,) = doc["physics"].values()
    return entry["type"]


def page_text(page):
    path = ROOT / page
    if path.exists() or page != PAGES[0]:
        return path.read_text(encoding="utf-8")
    return metadata.metadata("simcase").get_payload()


def table_rows(page):
    lines = page_text(page).splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith(HEADERS))
    rows = []
    for line in lines[start + 2:]:
        if not line.startswith("|"):
            break
        cells = [cell.strip() for cell in re.split(r"(?<!\\)\|", line.strip("|"))]          # \| is a bar in the text
        rows.append((CODE.findall(cells[0])[0], CODE.findall(cells[2])))
    return rows


@pytest.mark.parametrize("page", PAGES)
def test_every_example_is_listed_once_under_its_physics_type(page):
    listed = {}
    for kind, names in table_rows(page):
        for name in names:
            assert name not in listed, f"{page}: {name} listed twice"
            listed[name] = kind
    single = {name for name in examples.names() if len(examples.document(name)["physics"]) == 1}
    assert set(listed) == single, page                            # the multiphysics examples have their own pages
    for name, kind in listed.items():
        assert physics_type(examples.document(name)) == kind, f"{page}: {name}"


@pytest.mark.parametrize("page", PAGES)
def test_the_dagger_marks_the_examples_that_need_meshloom(page):
    marked = set(re.findall(r"`([a-z0-9_]+)` †", page_text(page)))
    assert marked == {name for name, _types, _text, needs in examples.table() if "meshloom" in needs}


@pytest.mark.parametrize("name", examples.names())
def test_example_file_matches_the_printed_example(name):
    path = ROOT / "examples" / "simcase" / f"{name}.json"
    assert json.loads(path.read_text(encoding="utf-8")) == examples.document(name)


def test_every_example_file_is_printed_and_packed():
    """Run ``python tools/pack_examples.py --write`` after changing or adding a file of examples/simcase."""
    assert {path.stem for path in (ROOT / "examples" / "simcase").glob("*.json")} == set(examples.names())
    if (ROOT / "packages" / "simcase").exists():  # the installed-package run has no packages/ tree and no such tool
        tool = ROOT / "tools" / "pack_examples.py"
        checked = subprocess.run([sys.executable, str(tool), "--check"], capture_output=True, text=True)
        assert checked.returncode == 0, checked.stdout + checked.stderr


def test_the_command_lists_names_and_refuses(capsys):
    assert cli.main(["example", "--list"]) == 0
    lines = capsys.readouterr().out.splitlines()
    assert [line.split()[0] for line in lines] == examples.names()
    assert "mechanics.buckling3d" in next(line for line in lines if line.startswith("buckling_column "))
    assert cli.main(["example", "buckling_column"]) == 0
    assert json.loads(capsys.readouterr().out) == examples.document("buckling_column")
    for arguments, words in ((["buckling_colum"], "did you mean buckling_column"), ([], "or --list"),
                             (["buckling_column", "--list"], "or --list")):
        with pytest.raises(SystemExit) as stopped:
            cli.main(["example", *arguments])
        assert stopped.value.code == 2 and words in capsys.readouterr().err


def test_a_document_is_a_copy():
    examples.document("buckling_column")["name"] = "changed"
    assert examples.document("buckling_column")["name"] != "changed"


def test_the_list_says_what_a_run_needs(capsys):
    """The crack documents mesh their body themselves, and the GMRES flow needs pyamg."""
    assert cli.main(["example", "--list"]) == 0
    lines = {line.split()[0]: line for line in capsys.readouterr().out.splitlines()}
    assert "[needs" not in lines["surface_crack_plate"] and "[needs" not in lines["flow_duct_navier_stokes3d"]
    assert lines["flow_duct_navier_stokes3d_gmres"].endswith("[needs pyamg]")
    assert lines["bolted_plates"].endswith("[needs meshloom]")


def test_every_example_has_a_description():
    assert not [name for name, _types, text, _needs in examples.table() if " " not in text]


def test_the_command_writes_a_file_that_reads_back(tmp_path, capsys):
    target = tmp_path / "column.json"
    assert cli.main(["example", "buckling_column", "-o", str(target)]) == 0
    assert "written to" in capsys.readouterr().out
    assert json.loads(target.read_bytes().decode("utf-8")) == examples.document("buckling_column")
    assert cli.main(["validate", str(target)]) == 0
    assert cli.main(["example", "buckling_column", "-o", str(tmp_path / "missing" / "x.json")]) == 2
    capsys.readouterr()
    with pytest.raises(SystemExit):
        cli.main(["example", "--list", "-o", str(target)])


@pytest.mark.parametrize("encoding, words", [("utf-16", "save it as UTF-8"), ("cp949", "save the document as UTF-8")])
def test_a_file_that_is_not_utf8_is_refused_by_name(tmp_path, capsys, encoding, words):
    """``>`` in Windows PowerShell 5.1 writes UTF-16 with a byte order mark."""
    data = {**examples.document("thermal_slab"), "name": "\ud310"}
    path = tmp_path / "model.json"
    path.write_bytes(json.dumps(data, ensure_ascii=False).encode(encoding))
    for command in ("validate", "run", "explain", "fix", "geometry"):
        assert cli.main([command, str(path)]) in (1, 2), command
        shown = capsys.readouterr()
        assert words in shown.out + shown.err, command
    with pytest.raises(DocumentError, match=words):
        Document.load(path)
    for command in ("optimize", "uncertainty"):
        assert cli.main([command, str(path)]) == 2 and "cannot read the spec" in capsys.readouterr().err
