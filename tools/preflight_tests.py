# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Fast pre-landing checks of the test files a commit range adds or renames.

    python tools/preflight_tests.py BASE..HEAD [--no-run]

The installed-wheel run (tools/run_installed_tests.py) and the source parts of CI
find these problems only after a full build and suite; this tool finds them in a
few minutes, without building anything. For every test file (``test_*.py``) that
the range adds, copies or renames, at the range's last commit:

1. its basename is unique among the repository's tracked test files;
2. pytest collects at least one test from it with no ``OPENPHYSICS_*`` variable set
   (the default run); an empty file fails the installed run;
3. no ``skipif`` mark depends on an environment variable: an opt-in row is defined
   only when its variable is set, so the default run never skips it (the installed
   run fails on any skip);
4. it does not read package files through the checkout (a ``"packages"`` path part or
   a ``packages/<name>/src`` string): it reads them through the imported package
   (``importlib.resources.files(pkg)``, ``Path(pkg.__file__)``), which is
   site-packages in the installed run. This rule also reads the other ``.py`` files
   under ``tests`` that the range adds or renames (fixtures and helpers).

Then, unless ``--no-run``, it collects the whole suite (``tests`` and
``tools/tests``, which must collect with no error) and runs
``tests/galerkin/test_layers.py`` and ``tests/galerkin/test_conventions.py``.

When the range does not end at the checkout's clean HEAD, the last commit is checked
out in a temporary worktree, whose root ``conftest.py`` puts that commit's
``packages/*/src`` first on ``sys.path``. meshloom's compiled kernel is built in
place, so the checkout's kernel is copied in when the commit's Rust sources are
HEAD's (otherwise the tests that mesh may collect nothing, and the tool says so).
The exit status is 1 when any check fails.
"""

import argparse
import ast
import os
from pathlib import Path, PurePosixPath
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SOURCE_CHECKS = ("tests/galerkin/test_layers.py", "tests/galerkin/test_conventions.py")
COLLECTED = ("tests", "tools/tests")


def git(*args, cwd=ROOT):
    return subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True, text=True).stdout


def is_test_file(path):
    p = PurePosixPath(path)
    return p.name.startswith("test_") and p.suffix == ".py"


def added_test_files(base, head, cwd=ROOT):
    """Test files the range adds, copies or renames (their path at ``head``)."""
    out = []
    for line in git("diff", "--name-status", "-M", "-C", "--diff-filter=ACR", base, head, cwd=cwd).splitlines():
        path = line.split("\t")[-1]
        if is_test_file(path):
            out.append(path)
    return sorted(out)


def added_helper_files(base, head, cwd=ROOT):
    """The other Python files under ``tests`` the range adds, copies or renames: fixtures and helpers that test files
    import, which the installed run copies without the ``packages`` folder."""
    lines = git("diff", "--name-status", "-M", "-C", "--diff-filter=ACR", base, head, "--", "tests", cwd=cwd).splitlines()
    return sorted(p for p in (line.split("\t")[-1] for line in lines) if p.endswith(".py") and not is_test_file(p))


def duplicate_basenames(files, tracked):
    """``{file: [other tracked test files with the same basename]}``."""
    by_name = {}
    for path in tracked:
        if is_test_file(path):
            by_name.setdefault(PurePosixPath(path).name, []).append(path)
    return {f: sorted(p for p in by_name.get(PurePosixPath(f).name, []) if p != f)
            for f in files if len(by_name.get(PurePosixPath(f).name, [])) > 1}


def _mentions_environment(node, env_names):
    for sub in ast.walk(node):
        if isinstance(sub, ast.Attribute) and sub.attr in ("environ", "getenv"):
            return True
        if isinstance(sub, ast.Name) and (sub.id in env_names or sub.id in ("environ", "getenv")):
            return True
    return False


def _docstrings(tree):
    """Ids of the docstring constants (module, class and function), which may name any path."""
    ids = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)):
            body = node.body
            if body and isinstance(body[0], ast.Expr) and isinstance(body[0].value, ast.Constant):
                ids.add(id(body[0].value))
    return ids


def source_problems(text, path="<file>"):
    """Problems of rules 3 and 4 in one test file's source, as ``(line, message)``."""
    tree = ast.parse(text, filename=path)
    # module-level names whose value reads the environment (ALL = os.environ.get(...) == "1")
    env_names = set()
    for _ in range(3):        # names derived from such names, a few levels deep
        for node in tree.body:
            if isinstance(node, (ast.Assign, ast.AnnAssign)) and node.value is not None \
                    and _mentions_environment(node.value, env_names):
                targets = node.targets if isinstance(node, ast.Assign) else [node.target]
                for target in targets:
                    for sub in ast.walk(target):
                        if isinstance(sub, ast.Name):
                            env_names.add(sub.id)
    problems = []
    docstrings = _docstrings(tree)
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            func = node.func
            name = func.attr if isinstance(func, ast.Attribute) else getattr(func, "id", None)
            if name == "skipif":
                condition = node.args[0] if node.args else next(
                    (k.value for k in node.keywords if k.arg == "condition"), None)
                if condition is not None and _mentions_environment(condition, env_names):
                    problems.append((node.lineno, "skipif on an environment variable: define the opt-in rows "
                                                  "only when the variable is set, so the default run never "
                                                  "skips them"))
        elif isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in docstrings:
            value = node.value.replace("\\", "/")
            parts = [p for p in value.split("/") if p]
            if value.strip("/") == "packages" or (
                    parts[:1] == ["packages"] and "src" in parts[1:3]):
                problems.append((node.lineno, f"reads the checkout's package files ({node.value!r}): read "
                                              "them through the imported package (importlib.resources."
                                              "files(pkg) or Path(pkg.__file__))"))
    return sorted(set(problems))


def collected_counts(tree, env, files=COLLECTED):
    """``(returncode, {test file: tests collected}, output)`` of ``pytest --collect-only``."""
    run = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider", *files],
                         cwd=tree, env=env, capture_output=True, text=True)
    counts = {}
    for line in run.stdout.splitlines():
        if "::" in line and not line.startswith(("ERROR", "FAILED")):
            counts[line.split("::", 1)[0]] = counts.get(line.split("::", 1)[0], 0) + 1
    return run.returncode, counts, run.stdout + run.stderr


def default_environment():
    """The default run's environment: no OPENPHYSICS_* variable set."""
    return {k: v for k, v in os.environ.items() if not k.startswith("OPENPHYSICS_")}


def kernel_files(root=ROOT):
    """The compiled meshloom kernel files built in place in the checkout (untracked)."""
    folder = root / "packages" / "meshloom" / "src" / "meshloom"
    return sorted(p for p in folder.glob("_kernel*") if p.suffix in (".so", ".pyd"))


def lend_kernel(tree, sha, out=print):
    """Copy the checkout's built meshloom kernel into a worktree at ``sha`` when its Rust sources are
    HEAD's, so the tests that mesh collect as they would there; otherwise say they may collect nothing."""
    changed = git("diff", "--name-only", "HEAD", sha, "--", "packages/meshloom/rust",
                  "packages/meshloom/Cargo.lock", "packages/meshloom/Cargo.toml").strip()
    kernels = kernel_files()
    if changed or not kernels:
        out("note: no built meshloom kernel matches this commit; files that need it may collect nothing")
        return
    for kernel in kernels:
        (Path(tree) / kernel.relative_to(ROOT)).write_bytes(kernel.read_bytes())


def check(base, head, tree, run=True, out=print):
    """Run every check on the range; returns the number of failed checks."""
    files = added_test_files(base, head)
    tracked = git("ls-files", cwd=tree).splitlines()
    out(f"{len(files)} test files added or renamed in {base}..{head}")
    failures = 0

    def fail(message):
        nonlocal failures
        failures += 1
        out(f"FAIL {message}")

    for f, others in duplicate_basenames(files, tracked).items():
        fail(f"{f}: basename also used by {', '.join(others)}")
    for f in files:
        for line, message in source_problems((Path(tree) / f).read_text(encoding="utf-8"), f):
            fail(f"{f}:{line}: {message}")
    for f in added_helper_files(base, head):
        for line, message in source_problems((Path(tree) / f).read_text(encoding="utf-8"), f):
            if message.startswith("reads the checkout"):
                fail(f"{f}:{line}: {message}")
    if not run:
        return failures
    env = default_environment()
    code, counts, output = collected_counts(tree, env)
    if code != 0:
        tail = "\n".join(l for l in output.splitlines() if l.startswith("ERROR"))[-4000:]
        fail(f"pytest --collect-only {' '.join(COLLECTED)} exited {code}\n{tail}")
    for f in files:
        if not counts.get(f):
            fail(f"{f}: no test collected in the default run")
    out(f"{sum(counts.values())} tests collected")
    tests = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", *SOURCE_CHECKS],
                           cwd=tree, env=env, capture_output=True, text=True)
    if tests.returncode != 0:
        fail(f"{' '.join(SOURCE_CHECKS)} exited {tests.returncode}\n"
             + "\n".join(l for l in tests.stdout.splitlines() if l.startswith("FAILED")))
    else:
        out(tests.stdout.strip().splitlines()[-1])
    return failures


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("range", metavar="BASE..HEAD", help="commit range; HEAD defaults to HEAD")
    parser.add_argument("--no-run", action="store_true", help="only the file checks; no pytest")
    args = parser.parse_args(argv)
    base, sep, head = args.range.partition("..")
    if not sep:
        parser.error("give a range BASE..HEAD")
    head = head or "HEAD"
    sha = git("rev-parse", "--verify", f"{head}^{{commit}}").strip()
    clean = not git("status", "--porcelain", "--untracked-files=no").strip()
    if clean and sha == git("rev-parse", "HEAD").strip():
        failures = check(base, head, ROOT, run=not args.no_run)
    else:
        with tempfile.TemporaryDirectory(prefix="openphysics-preflight-") as tmp:
            tree = Path(tmp) / "tree"
            git("worktree", "add", "--detach", str(tree), sha)
            try:
                lend_kernel(tree, sha)
                failures = check(base, head, tree, run=not args.no_run)
            finally:
                git("worktree", "remove", "--force", str(tree))
    print("preflight: " + (f"{failures} check(s) failed" if failures else "every check passed"))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
