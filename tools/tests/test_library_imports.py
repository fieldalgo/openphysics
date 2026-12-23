# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An example or a package file that uses a submodule of NumPy, SciPy or Matplotlib imports it.

The example tests fork their processes from an interpreter that has these libraries loaded (forked_python.py), so
``import matplotlib`` followed by ``matplotlib.pyplot.plot`` passes there and fails for a user. This check reads the
sources instead: a submodule reached as an attribute, with no import of it in the file, is tried in a new interpreter
that runs only the file's own imports. An import anywhere in the file counts, also inside another function.
"""
import ast
import functools
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
LIBRARIES = {"numpy", "scipy", "matplotlib"}


@functools.lru_cache(maxsize=None)
def is_module(name):
    try:
        return importlib.util.find_spec(name) is not None
    except (ImportError, AttributeError, ValueError):  # the parent is no package
        return False


def unimported(source):
    """The submodules of the libraries that the source reaches as attributes and never imports."""
    tree, bound, imported = ast.parse(source), {}, set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in LIBRARIES:
                    imported.add(alias.name)
                    top = alias.name.split(".")[0]
                    bound[alias.asname or top] = alias.name if alias.asname else top
        elif isinstance(node, ast.ImportFrom) and not node.level and (node.module or "").split(".")[0] in LIBRARIES:
            imported.add(node.module)
            for alias in node.names:
                full = f"{node.module}.{alias.name}"
                if is_module(full):
                    imported.add(full)
                    bound[alias.asname or alias.name] = full
    loaded = {".".join(name.split(".")[:k]) for name in imported for k in range(1, name.count(".") + 2)}
    found = set()
    for node in ast.walk(tree):
        names = []
        while isinstance(node, ast.Attribute):
            names.append(node.attr)
            node = node.value
        if names and isinstance(node, ast.Name) and node.id in bound:
            full = bound[node.id]
            for name in reversed(names):
                full = f"{full}.{name}"
                if not is_module(full):
                    break
                if full not in loaded:
                    found.add(full)
    return found


def imports_of(source):
    """The import statements of a file's top level."""
    return "\n".join(ast.unparse(node) for node in ast.parse(source).body if isinstance(node, (ast.Import, ast.ImportFrom)))


def unreachable(names, start, *folders):
    """Those of the submodules that fail as expressions in a new interpreter after the statements ``start``."""
    code = start + "\n" + "\n".join(f"try:\n    import {name.split('.')[0]}\n    {name}\nexcept AttributeError:\n"
                                    f"    print({name!r})" for name in names)
    sources = [*map(str, folders), *map(str, sorted((ROOT / "packages").glob("*/src"))), os.environ.get("PYTHONPATH", "")]
    done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=300,
                          env=dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, sources))))
    assert done.returncode == 0, f"{start}\n{done.stderr[-2000:]}"
    return done.stdout.split()


@functools.lru_cache(maxsize=None)
def needs_an_import(names):
    """Those of the submodules that ``import numpy``, ``import scipy`` and ``import matplotlib`` alone do not give."""
    return frozenset(unreachable(sorted(names), "")) if names else frozenset()


def missing(files):
    """{file: the submodules it uses that its own imports do not load}; files are (path, module name or None)."""
    used = {path: (module, unimported(path.read_text(encoding="utf-8"))) for path, module in files}
    alone = needs_an_import(frozenset().union(*(names for _, names in used.values())))
    result = {}
    for path, (module, names) in used.items():
        if names & alone:
            start = f"import {module}" if module else imports_of(path.read_text(encoding="utf-8"))
            if left := unreachable(sorted(names & alone), start, path.parent):
                result[path.name] = left
    return result


FILES = [(path, None) for path in sorted((ROOT / "examples").rglob("*.py"))] + [
    (path, ".".join(path.relative_to(source).with_suffix("").parts).removesuffix(".__init__"))
    for source in sorted((ROOT / "packages").glob("*/src")) for path in sorted(source.rglob("*.py"))]


def test_every_file_imports_the_submodules_it_uses():
    assert len(FILES) > 100
    result = missing(FILES)
    assert not result, f"used without an import of its own: {result}"


@pytest.mark.parametrize("source, names", [
    ("import matplotlib\nmatplotlib.pyplot.plot([1])\n", ["matplotlib.pyplot"]),
    ("import matplotlib as m\ndef f():\n    return m.pyplot\n", ["matplotlib.pyplot"]),
    ("import matplotlib.pyplot\nmatplotlib.pyplot.plot([1])\n", []),
    ("import matplotlib.pyplot as plt\nplt.plot([1])\n", []),
    ("from matplotlib import pyplot\npyplot.plot([1])\n", []),
    ("import numpy as np\nnp.linalg.norm([1])\n", []),              # NumPy loads it with itself
])
def test_a_submodule_used_without_its_import_is_found(source, names, tmp_path):
    path = tmp_path / "example.py"
    path.write_text(source, encoding="utf-8")
    assert missing([(path, None)]) == ({path.name: names} if names else {})
