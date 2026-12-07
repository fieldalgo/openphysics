# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The engine must not import its own answer key."""

import ast
import pathlib
import sys

import pytest

import galerkin

ENGINE = pathlib.Path(galerkin.__file__).resolve().parent


def _imported_modules(path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    out = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            out.update(a.name.split(".")[0] for a in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
            out.add(node.module.split(".")[0])
    return out


def test_engine_source_is_scanned():
    assert len(list(ENGINE.rglob("*.py"))) > 1, f"no engine modules found in {ENGINE}"


def test_engine_never_imports_refsol():
    offenders = {p.name for p in ENGINE.rglob("*.py")
                 if "refsol" in _imported_modules(p)}
    assert not offenders, (
        f"the engine imports its own grader in {sorted(offenders)}; refsol belongs "
        "to the tests only")


def test_engine_dependencies_are_numpy_scipy_and_array_api_compat():
    # Python >=3.12 is required by this package; classify stdlib by Python itself.
    # array_api_compat (galerkin.core.backend) is the one addition; JAX and PyTorch are
    # optional and reached through sys.modules, never imported by name. pyamg is the optional
    # extra galerkin[amg]: imported only inside galerkin._amg.require(), when a caller asks for
    # preconditioner="amg" (tests/galerkin/test_thermal3d_amg.py checks the default never imports it).
    allowed = {"numpy", "scipy", "array_api_compat", "galerkin", "pyamg"} | sys.stdlib_module_names
    extra = set()
    for p in ENGINE.rglob("*.py"):
        extra |= {m for m in _imported_modules(p)
                  if m not in allowed and not m.startswith(".")}
    assert not extra, f"unexpected engine dependency: {sorted(extra)}"


def test_dependency_guard_accepts_standard_library(tmp_path, monkeypatch):
    (tmp_path / "probe.py").write_text("import json\nimport collections\n", encoding="utf-8")
    monkeypatch.setitem(globals(), "ENGINE", tmp_path)
    test_engine_dependencies_are_numpy_scipy_and_array_api_compat()
    test_engine_never_imports_refsol()


@pytest.mark.parametrize("module", ["httpx", "requests", "refsol"])
def test_dependency_guard_rejects_unapproved_import(tmp_path, monkeypatch, module):
    (tmp_path / "probe.py").write_text(f"import {module}\n", encoding="utf-8")
    monkeypatch.setitem(globals(), "ENGINE", tmp_path)
    with pytest.raises(AssertionError, match=module):
        test_engine_dependencies_are_numpy_scipy_and_array_api_compat()
    if module == "refsol":
        with pytest.raises(AssertionError, match="own grader"):
            test_engine_never_imports_refsol()
