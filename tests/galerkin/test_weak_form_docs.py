# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The worked example of docs/packages/galerkin/weak_form.md runs, in English and Korean (criterion C19).

The first Python block of each page is executed as written, then on meshes two and four times as fine.
At the mesh nodes of the first, the change between successive meshes must fall at least fourfold (at
least second order) and the last change must be below 1e-4 of the solution. The two pages must hold
the same code.
"""
import contextlib
import io
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PAGES = [ROOT / "docs/packages/galerkin/weak_form.md", ROOT / "docs/locales/ko/pages/packages/galerkin/weak_form.md"]


def first_block(page):
    return re.search(r"```python\n(.*?)```", page.read_text(encoding="utf-8"), re.S).group(1)


def run(code):
    namespace = {}
    with contextlib.redirect_stdout(io.StringIO()) as out:
        exec(compile(code, "weak_form.md", "exec"), namespace)
    return namespace, out.getvalue()


def test_the_two_pages_hold_the_same_example():
    assert first_block(PAGES[0]) == first_block(PAGES[1])


def _at(namespace, points):
    key = {tuple(np.round(p, 9)): i for i, p in enumerate(namespace["V"].points)}
    return np.array([namespace["u"][key[tuple(np.round(p, 9))]] for p in points])


def test_the_worked_example_runs_and_converges():
    code = first_block(PAGES[0])
    coarse, printed = run(code)
    assert "unknowns, u from" in printed
    finer = [run(code.replace("rectangle_mesh(1.0, 1.0, 32, 32)", f"rectangle_mesh(1.0, 1.0, {n}, {n})"))[0]
             for n in (64, 128)]
    V = coarse["V"]
    points = V.points[:V.mesh.num_nodes]
    a, b, c = (_at(ns, points) for ns in (coarse, *finer))
    assert np.all(np.isfinite(a)) and a.max() > 0
    assert np.max(np.abs(a - b)) >= 4 * np.max(np.abs(b - c))
    assert np.max(np.abs(b - c)) <= 1e-4 * np.max(np.abs(c))
