# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The nesting bound of the JSON reader also holds for Python objects, plain JSON files and the CLI.

``reader.parse`` refuses a text nested more than ``MAX_DEPTH`` deep. Three other paths read nesting
on their own and raised a bare ``RecursionError``: ``reader.read`` (``Document.from_dict`` of a Python
tree) recursed once per level; ``Document.load``/``loads`` parse a text without the format 0.3 key with
``json.loads``, which overflows on its own past about a thousand levels; and ``simcase geometry`` does
the same. Each now refuses with the reader's ``E-JSON`` "the JSON nesting is too deep".
"""
import json
import subprocess
import sys

import pytest

from simcase import Document, DocumentError, reader

WORDS = "the JSON nesting is too deep"


def nested_list(depth):
    value = []
    for _ in range(depth - 1):
        value = [value]
    return value


def refused_too_deep(call):
    with pytest.raises(DocumentError) as caught:
        call()
    assert [(d.code, d.path, d.message) for d in caught.value.diagnostics] == [("E-JSON", "", WORDS)]


@pytest.mark.parametrize("depth", [1, 2, 63, 64])
def test_a_python_tree_up_to_the_limit_is_read(depth):
    assert reader.read(nested_list(depth)) == json.loads("[" * depth + "]" * depth)
    assert reader.read_with_diagnostics(nested_list(depth))[1] == []


@pytest.mark.parametrize("depth", [65, 66, 1000, 5000])
def test_a_python_tree_beyond_the_limit_is_refused_in_the_reader_s_words(depth):
    refused_too_deep(lambda: reader.read(nested_list(depth)))
    tree, found = reader.read_with_diagnostics(nested_list(depth))
    assert tree is None and [(d.code, d.path, d.message) for d in found] == [("E-JSON", "", WORDS)]


def test_tuples_and_dicts_count_as_levels_too():
    value = ()
    for i in range(64):
        value = {"a": value} if i % 2 else (value,)
    refused_too_deep(lambda: reader.read(value))


def test_document_from_dict_refuses_a_deep_value_by_name():
    tree = {"openphysics": "0.3", "name": "x", "zz": nested_list(2000)}
    refused_too_deep(lambda: Document.from_dict(tree))


@pytest.mark.parametrize("depth", [100_000])
def test_a_plain_json_text_too_deep_for_json_loads_is_refused_by_name(tmp_path, depth):
    text = '{"a": ' + "[" * depth + "]" * depth + "}"
    refused_too_deep(lambda: Document.loads(text))
    path = tmp_path / "deep.json"
    path.write_text(text, encoding="utf-8")
    refused_too_deep(lambda: Document.load(path))


def deep_text(depth):
    return '{"a": ' + "[" * depth + "]" * depth + "}"


def readable_depth(start=5000, floor=100):
    """``start``, halved until this Python's ``json.loads`` reads a text that deep.

    How deep ``json.loads`` reads depends on the platform's Python: CPython 3.12 on Linux reads
    5000 levels, on Windows Server 2022 it raised ``RecursionError``. Below ``floor`` the test fails.
    """
    depth = start
    while depth >= floor:
        try:
            json.loads(deep_text(depth))
            return depth
        except RecursionError:
            depth //= 2
    pytest.fail(f"json.loads reads no text nested {floor} deep on this platform")


def test_a_plain_json_text_the_parser_reads_keeps_its_format_refusal():
    depth = readable_depth()
    with pytest.raises(DocumentError) as caught:
        Document.loads(deep_text(depth))
    assert "no format key" in str(caught.value), depth


@pytest.mark.parametrize("command", ["validate", "geometry"])
def test_the_cli_refuses_a_deep_file_by_name(tmp_path, command):
    path = tmp_path / "deep.json"
    path.write_text('{"a": ' + "[" * 100_000 + "]" * 100_000 + "}", encoding="utf-8")
    done = subprocess.run([sys.executable, "-m", "simcase", command, str(path)], capture_output=True, text=True,
                          timeout=120)
    assert done.returncode == 2, done.stderr[-400:]
    assert done.stderr.strip() == f"error: {WORDS} (E-JSON)"
