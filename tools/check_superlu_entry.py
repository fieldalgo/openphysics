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
- ``getattr(X, "splu")`` with a literal name on such an ``X``;
- ``from scipy.sparse.linalg import *``, and any chain of attributes that names one of the four through the module's
  imports (``import scipy as s; s.sparse.linalg.splu``, ``from scipy.sparse.linalg import _dsolve; _dsolve.splu``);
- SciPy's sparse ``inv`` (``scipy.sparse.linalg.inv``), which solves with ``spsolve`` inside;
- ``eigs`` or ``eigsh`` (directly, or as ``arpack_search``'s first argument) given a shift (``sigma``) and no ``OPinv``,
  or ``M`` and no shift and no ``Minv``: SciPy then factors with SuperLU itself. ``galerkin.core.solve.arpack_inverse``
  builds the operator it would make, through the entry.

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
#: where SciPy's eigs and eigsh live; each factors with SuperLU itself when given a shift and no OPinv, or M and no Minv
ARPACK = ("scipy.sparse.linalg", "scipy.sparse.linalg._eigen", "scipy.sparse.linalg._eigen.arpack",
          "scipy.sparse.linalg._eigen.arpack.arpack")
ENTRY = Path("galerkin/src/galerkin/core/solve.py")


def _bindings(tree):
    """{local name: the dotted path it is bound to} for every import in the module (``import scipy`` binds scipy,
    ``import scipy.sparse.linalg as la`` binds la, ``from scipy.sparse import linalg`` binds linalg)."""
    bound = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.asname:
                    bound[alias.asname] = alias.name
                else:
                    top = alias.name.split(".")[0]
                    bound[top] = top
        elif isinstance(node, ast.ImportFrom) and node.module and not node.level:
            for alias in node.names:
                if alias.name != "*":
                    bound[alias.asname or alias.name] = f"{node.module}.{alias.name}"
    return bound


def _path(node, bound):
    """The dotted path an expression names through the module's imports, or None."""
    if isinstance(node, ast.Name):
        return bound.get(node.id)
    if isinstance(node, ast.Attribute):
        base = _path(node.value, bound)
        return None if base is None else f"{base}.{node.attr}"
    return None


SUPERLU = {f"{module}.{name}" for module in LINALG for name in NAMES}
#: SciPy's sparse inverse solves with spsolve inside; the entry has no inverse (solve with its splu or spsolve)
INVERSE = {f"{module}.inv" for module in ("scipy.sparse.linalg", "scipy.sparse.linalg._matfuncs")}
EIGEN = {f"{module}.{name}": name for module in ARPACK for name in ("eigs", "eigsh")}


def _arpack(node, bound):
    """For a call of eigs or eigsh (or arpack_search(eigs or eigsh, ...)) that leaves SciPy to factor: what it leaves."""
    func, args = node.func, node.args
    if getattr(func, "id", getattr(func, "attr", None)) == "arpack_search" and args:
        func, args = args[0], args[1:]
    if _path(func, bound) not in EIGEN:
        return None
    given = {k.arg for k in node.keywords if k.arg}
    sigma = "sigma" in given or len(args) > 3
    mass = "M" in given or len(args) > 2
    if sigma and "OPinv" not in given:
        return "a shift without OPinv"
    if mass and not sigma and "Minv" not in given:
        return "M without Minv"
    return None


def reaches(source: str) -> list[tuple[int, str]]:
    """(line, what) for every reach for SciPy's SuperLU in a module's ``source``: its four functions, and eigs or eigsh
    left to factor themselves. A keyword passed through ``**`` is not seen."""
    tree = ast.parse(source)
    bound = _bindings(tree)
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module in LINALG and not node.level:
            found += [(node.lineno, f"from {node.module} import {a.name}") for a in node.names
                      if a.name in NAMES or a.name == "*"]
        if isinstance(node, ast.ImportFrom) and not node.level and f"{node.module}.inv" in INVERSE:
            found += [(node.lineno, f"from {node.module} import inv") for a in node.names if a.name == "inv"]
        elif isinstance(node, ast.Attribute) and _path(node, bound) in SUPERLU | INVERSE:
            found.append((node.lineno, ast.unparse(node)))
        elif isinstance(node, ast.Call):
            if (isinstance(node.func, ast.Name) and node.func.id == "getattr" and len(node.args) >= 2
                    and isinstance(node.args[1], ast.Constant) and isinstance(node.args[1].value, str)
                    and f"{_path(node.args[0], bound)}.{node.args[1].value}" in SUPERLU | INVERSE):
                found.append((node.lineno, ast.unparse(node)))
            left = _arpack(node, bound)
            if left:
                found.append((node.lineno, f"{ast.unparse(node.func)}(...) with {left}: SciPy factors it with SuperLU "
                                           f"itself; give galerkin.core.solve.arpack_inverse"))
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
