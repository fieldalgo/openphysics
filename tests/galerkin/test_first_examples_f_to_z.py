# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The first Python block of the pages f to z of docs/packages/galerkin runs as printed (see first_examples_cases.py)."""
import pytest

from first_examples_cases import execute, runs


@pytest.mark.parametrize("name", runs("f", "z"))
def test_the_first_example_runs_as_printed(name, tmp_path, monkeypatch, request):
    execute(name, tmp_path, monkeypatch, request.config)
