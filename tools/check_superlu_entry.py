# Copyright 2027 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Every use of SciPy's SuperLU in the packages goes through galerkin's one entry (galerkin.core.solve).

SuperLU can end the process on a structurally singular matrix (a segmentation fault on Linux, Apple Accelerate's exit
on macOS) where it should refuse it. galerkin.core.solve's ``splu``, ``spilu``, ``spsolve`` and ``factorized`` refuse
such a matrix first, as SciPy's own functions refuse an exactly singular one, and otherwise call SciPy's with the same
arguments; galerkin.kernels passes them on to simcase and sipi. This check fails on any other reach for those four
functions in ``packages/*/src``:

- ``from scipy.sparse.linalg import splu`` (with or without ``as``; also from ``scipy.sparse.linalg._dsolve`` and
  ``scipy.sparse.linalg._dsolve.linsolve``);
- ``X.splu`` where ``X`` is bound to scipy.sparse.linalg (``import scipy.sparse.linalg as X``,
  ``from scipy.sparse import linalg as X``) or is the chain ``scipy.sparse.linalg`` or ``<scipy.sparse>.linalg``;
- ``getattr(X, "splu")`` with a literal name on such an ``X``.

An AST check cannot see a name computed at run time. galerkin/src/galerkin/core/solve.py, the entry, is not checked.

    python tools/check_superlu_entry.py            # exit 1 and list every reach
"""

from __future__ import annotations

import argparse
import ast
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent.parent
NAMES = ("splu", "spilu", "spsolve", "factorized")
LINALG = ("scipy.sparse.linalg", "scipy.sparse.linalg._dsolve", "scipy.sparse.linalg._dsolve.linsolve")
ENTRY = Path("galerkin/src/galerkin/core/solve.py")


def _bindings(tree):
    """Names bound to scipy.sparse.linalg, and names bound to scipy.sparse."""
    linalg, sparse = set(), set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name in LINALG and alias.asname:
                    linalg.add(alias.asname)
                elif alias.name == "scipy.sparse" and alias.asname:
                    sparse.add(alias.asname)
        elif isinstance(node, ast.ImportFrom) and node.module in ("scipy.sparse", "scipy"):
            for alias in node.names:
                if node.module == "scipy.sparse" and alias.name == "linalg":
                    linalg.add(alias.asname or "linalg")
                elif node.module == "scipy" and alias.name == "sparse":
                    sparse.add(alias.asname or "sparse")
    return linalg, sparse


def _is_linalg(node, linalg, sparse):
    if isinstance(node, ast.Name):
        return node.id in linalg
    if ast.unparse(node) in LINALG:
        return True
    return (isinstance(node, ast.Attribute) and node.attr == "linalg"
            and isinstance(node.value, ast.Name) and node.value.id in sparse)


def reaches(source: str) -> list[tuple[int, str]]:
    """(line, what) for every reach for SciPy's SuperLU functions in a module's ``source``."""
    tree = ast.parse(source)
    linalg, sparse = _bindings(tree)
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module in LINALG:
            found += [(node.lineno, f"from {node.module} import {a.name}") for a in node.names if a.name in NAMES]
        elif isinstance(node, ast.Attribute) and node.attr in NAMES and _is_linalg(node.value, linalg, sparse):
            found.append((node.lineno, ast.unparse(node)))
        elif (isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "getattr"
              and len(node.args) >= 2 and isinstance(node.args[1], ast.Constant) and node.args[1].value in NAMES
              and _is_linalg(node.args[0], linalg, sparse)):
            found.append((node.lineno, ast.unparse(node)))
    return sorted(found)


def check(packages: Path) -> list[str]:
    problems = []
    for path in sorted(packages.glob("*/src/**/*.py")):
        if path.relative_to(packages) == ENTRY:
            continue
        for line, what in reaches(path.read_text(encoding="utf-8")):
            problems.append(f"{path.relative_to(packages.parent)}:{line}: {what}: use galerkin.core.solve's "
                            f"(galerkin.kernels' outside galerkin)")
    return problems


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--packages", type=Path, default=ROOT / "packages", help="the packages directory")
    args = parser.parse_args(argv)
    problems = check(args.packages)
    for problem in problems:
        print(problem)
    print(f"{len(problems)} reaches for SciPy's SuperLU outside galerkin.core.solve")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
