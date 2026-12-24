# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A test that runs only with an environment variable set is defined only then, not skipped without it.

The run against the installed packages (tools/run_installed_tests.py) fails on any skipped test, and it runs on main
only: a ``skipif`` on such a variable passes every pull request and then fails main."""
import ast
from pathlib import Path

TESTS = Path(__file__).resolve().parents[2] / "tests"


def reads_a_switch(node, switches):
    """The expression reads os.environ, or a module name that was assigned from it."""
    return any(isinstance(n, ast.Attribute) and n.attr in ("environ", "getenv") or isinstance(n, ast.Name) and n.id in switches
               for n in ast.walk(node))


def skips_behind_a_switch(source):
    """The lines of each skipif whose condition is an environment variable, outside a module-level ``if``."""
    tree = ast.parse(source)
    switches = {t.id for n in tree.body if isinstance(n, ast.Assign) and reads_a_switch(n.value, ())
                and isinstance(n.value, ast.Compare) for t in n.targets if isinstance(t, ast.Name)}
    return [n.lineno for part in tree.body if not isinstance(part, ast.If) for n in ast.walk(part)
            if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == "skipif" and n.args
            and reads_a_switch(n.args[0], switches)]


def test_the_search_finds_both_forms_and_leaves_the_right_one():
    head = "import os, pytest\nFULL = os.environ.get('X') == '1'\n"
    assert skips_behind_a_switch(head + "@pytest.mark.skipif(not FULL, reason='')\ndef test_a(): pass\n") == [3]
    assert skips_behind_a_switch(head + "M = pytest.mark.skipif(os.environ.get('X') != '1', reason='')\n") == [3]
    assert not skips_behind_a_switch(head + "if FULL:\n    def test_a(): pass\n")


def test_no_test_is_skipped_for_want_of_a_switch():
    found = [f"{path.relative_to(TESTS.parent).as_posix()}:{line}" for path in sorted(TESTS.rglob("*.py"))
             for line in skips_behind_a_switch(path.read_text(encoding="utf-8"))]
    assert not found, "define the test only when its variable is set (if FULL: def test_...): " + ", ".join(found)
