# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The way of a first user from a library material, or a homogenized one, to a solved document.

The guide (docs/modeling/materials.md) and the homogenization page are followed as printed, in both languages:
the table of physics types that take a library name is the slot table's, the code blocks run, and the answers stated
there are closed forms or what the run gives.
"""
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, DocumentError, run
from simcase.materials import library_names

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
GUIDES = [ROOT / "docs/modeling/materials.md", ROOT / "docs/locales/ko/pages/modeling/materials.md"]
CELL_PAGES = [ROOT / "docs/packages/simcase/homogenization.md",
              ROOT / "docs/locales/ko/pages/packages/simcase/homogenization.md"]


def wall(material):
    tree = json.loads((EXAMPLES / "layered_wall.json").read_text(encoding="utf-8"))
    tree["geometry"]["shapes"][0]["material"] = material
    return tree


def refusal(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree).validate()
    return caught.value


def simcase(*args, cwd):
    return subprocess.run([sys.executable, "-m", "simcase", *map(str, args)], capture_output=True, text=True,
                          encoding="utf-8", cwd=cwd)


def slot_rows(node):
    if isinstance(node, dict):
        if node.get("library") == "any":
            yield node
        for value in node.values():
            yield from slot_rows(value)
    elif isinstance(node, list):
        for value in node:
            yield from slot_rows(value)


@pytest.mark.parametrize("page", GUIDES, ids=["en", "ko"])
def test_the_table_of_the_guide_is_what_the_documents_take(page):
    import simcase
    table = json.loads((Path(simcase.__file__).parent / "slot_table.json").read_text(encoding="utf-8"))
    taken = {}
    for row in slot_rows(table):
        for physics in row["reads"]:
            taken[physics] = set(row.get("library_properties") or row["reads"][physics])
    told = {}
    for line in page.read_text(encoding="utf-8").splitlines():
        cells = [c.strip() for c in line.strip("|").split("|")]
        if len(cells) == 2 and re.fullmatch(r"(`[a-z]+\.\w+`(, )?)+", cells[0]):
            for physics in re.findall(r"`([^`]+)`", cells[0]):
                told[physics] = set(re.findall(r"`([^`]+)`", cells[1]))
    assert told == taken


@pytest.mark.parametrize("page", GUIDES, ids=["en", "ko"])
def test_the_code_and_commands_of_the_guide(page, tmp_path, capsys):
    text = page.read_text(encoding="utf-8")
    exec(next(b for b in re.findall(r"```python\n(.*?)```", text, re.S) if "thermomechanical_names" in b), {})  # noqa: S102
    assert "thermal_conductivity 396.9 W/(m K)" in capsys.readouterr().out
    model = json.loads((EXAMPLES / "elastic_regions.json").read_text(encoding="utf-8"))
    (tmp_path / "model.json").write_text(json.dumps(model), encoding="utf-8")
    lines = next(b for b in re.findall(r"```sh\n(.*?)```", text, re.S) if "--for" in b).splitlines()
    done = [simcase(*line.split()[3:], cwd=tmp_path) for line in lines]
    assert [d.returncode for d in done] == [0, 0], done
    # the page's physics is 3D; the entry has the same two numbers for this 2D document
    tree = json.loads((tmp_path / "model_with_copper.json").read_text(encoding="utf-8"))
    assert tree["materials"].pop("cu") == json.loads(done[0].stdout) and tree == model
    joule = next(b for b in re.findall(r"```sh\n(.*?)```", text, re.S) if "copper_electrical" in b)
    done = simcase(*joule.split()[3:], cwd=tmp_path)
    assert done.returncode == 0 and set(json.loads(done.stdout)) == {"thermal_conductivity", "electrical_conductivity", "source"}


def test_the_wall_of_the_guide_with_copper_by_name():
    result = run(Document.from_dict(wall("physmat:copper")))
    flux = 50.0 / (0.01 / 396.9 + 0.03 / 1.0 + 1 / 50.0)
    right = 300.0 + flux / 50.0
    assert f"{right:.3f}" == "319.990"
    assert float(np.min(result.temperature)) == pytest.approx(right, abs=1e-8)


@pytest.mark.parametrize("word, names", [("steel", ["stainless_steel_304", "structural_steel"]), ("water", ["liquid_water"]),
                                         ("Steel", ["stainless_steel_304", "structural_steel"])])
def test_a_general_name_suggests_the_records_that_carry_it(word, names):
    error = refusal(wall(f"physmat:{word}"))
    assert error.code == "E-LIBRARY-UNKNOWN"
    hinted = str(error).split("Did you mean ")[1].split("?")[0]
    assert re.findall(r'"physmat:([^"]+)"', hinted) == names and set(names) <= set(library_names())


def test_an_optical_record_in_a_heat_document_names_the_record_to_write():
    assert 'write "physmat:copper", or describe the material as a local record' in str(refusal(wall("physmat:Cu")))
    assert 'write "physmat:' not in str(refusal(wall("physmat:vacuum")))


@pytest.mark.parametrize("page", CELL_PAGES, ids=["en", "ko"])
def test_the_homogenized_board_as_the_page_says(page, tmp_path):
    text = page.read_text(encoding="utf-8")
    board = next(b for b in re.findall(r"```json\n(.*?)```", text, re.S) if '"build_up"' in b)
    (tmp_path / "board.json").write_text(board, encoding="utf-8")
    Document.from_dict(json.loads(board)).validate()                          # a page shows documents that run
    blocks = [b.splitlines() for b in re.findall(r"```sh\n(.*?)```", text, re.S) if "board" in b]
    assert [len(b) for b in blocks] == [3, 1]
    for block in blocks:
        for line in block:
            words = line.replace("examples/simcase", str(EXAMPLES)).split()
            assert words[:3] == ["python", "-m", "simcase"]
            done = simcase(*words[3:], cwd=tmp_path)
            assert done.returncode == 0 and "note:" not in done.stderr, done.stderr
        if len(block) == 3:                                                   # the edit the page asks for
            new = tmp_path / "board_with_stack.json"
            tree = json.loads(new.read_text(encoding="utf-8"))
            layer = tree["geometry"]["components"]["board"]["features"][0]["layers"][1]
            assert (layer["name"], layer["material"]) == ("build_up", "core") and "build_up" in tree["materials"]
            layer["material"] = "build_up"
            new.write_text(json.dumps(tree), encoding="utf-8")
    summary = json.loads((tmp_path / "board" / "summary.json").read_text(encoding="utf-8"))
    assert "0.572 µm" in text
    with np.load(tmp_path / "board" / "fields.npz") as fields:
        largest = np.linalg.norm(fields["displacement"], axis=1).max()
    assert f"{largest * 1e6:.3f}" == "0.572", summary.keys()
    # a document whose physics does not read the record is written, and the reason is said
    done = simcase("material", "stack", "--into", EXAMPLES / "elastic_plate.json", "--name", "b", "-o", "flat.json", cwd=tmp_path)
    assert done.returncode == 0 and (tmp_path / "flat.json").exists()
    assert "note: flat.json does not run as it stands" in done.stderr and "materials.b.orthotropic" in done.stderr


@pytest.mark.parametrize("given, words", [("copper", "simcase material physmat:copper --for <physics type>"),
                                          ("physmat:copper", "say for which physics with --for"),
                                          ("nothere", "give the results folder of a 3D homogenization document\n")])
def test_a_library_name_given_to_the_material_command_is_told_apart(given, words, tmp_path):
    done = simcase("material", given, cwd=tmp_path)
    assert done.returncode == 2 and words in done.stderr
