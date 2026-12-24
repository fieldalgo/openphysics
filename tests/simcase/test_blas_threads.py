# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The commands and Studio start at one BLAS thread, unless the user set a number.

Each check runs in a new process: the variables count only when they are set before NumPy is imported.
"""
import json
import os
import subprocess
import sys
import tomllib
from importlib.metadata import distribution
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SET = ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
READ = (*SET, "OMP_NUM_THREADS")
#: written ahead of the code under test: records the variables at the moment NumPy is first imported
WATCH = """
import json, os, sys
seen = []
class Watch:
    def find_spec(self, name, path=None, target=None):
        if name == "numpy" and not seen:
            seen.append({k: os.environ.get(k) for k in %r})
sys.meta_path.insert(0, Watch())
def report():
    print("SEEN" + json.dumps([seen, {k: os.environ.get(k) for k in %r}]))
""" % (READ, READ)


def commands():
    """Every console script of the two distributions that reaches the command line or Studio: from the checkout, or from the
    installed wheels where the tests run without it."""
    found = {}
    for name in ("simcase", "openphysics"):
        project = ROOT / "packages" / name / "pyproject.toml"
        if project.exists():
            found.update(tomllib.loads(project.read_text(encoding="utf-8"))["project"]["scripts"])
        else:
            found.update({e.name: e.value for e in distribution(name).entry_points if e.group == "console_scripts"})
    found.pop("simcase-mcp")  # solves nothing itself: it runs ``python -m simcase``, checked below
    return found


def run(code, **variables):
    env = {k: v for k, v in os.environ.items() if k not in READ} | variables
    done = subprocess.run([sys.executable, "-c", WATCH + code], env=env, capture_output=True, text=True, timeout=120)
    lines = [line for line in done.stdout.splitlines() if line.startswith("SEEN")]
    assert lines, done.stdout + done.stderr
    return json.loads(lines[-1][4:])


def start(target):
    """Call a console script's function as pip's wrapper does, with ``--help``, so nothing is run or served."""
    module, function = target.split(":")
    return (f"sys.argv = ['command', '--help']\ntry:\n    from {module} import {function}\n    {function}()\n"
            "except SystemExit:\n    pass\nreport()")


ONE = {**dict.fromkeys(SET, "1"), "OMP_NUM_THREADS": None}


def test_the_commands_are_the_ones_known():
    assert set(commands()) == {"simcase", "simcase-run", "simcase-studio", "openphysics"}


@pytest.mark.parametrize("name", sorted(commands()))
def test_a_command_sets_one_thread_before_numpy(name):
    if name in ("simcase-studio", "openphysics"):
        pytest.importorskip("fastapi")
    seen, after = run(start(commands()[name]))
    assert seen == [ONE] and after == ONE


@pytest.mark.parametrize("module", ["simcase", "simcase.cli", "simcase.studio"])
def test_python_m_sets_one_thread_before_numpy(module):
    if module == "simcase.studio":
        pytest.importorskip("fastapi")
    seen, after = run(f"import runpy\nsys.argv = ['x', '--help']\ntry:\n    runpy.run_module({module!r}, "
                      "run_name='__main__')\nexcept SystemExit:\n    pass\nreport()")
    assert seen == [ONE] and after == ONE


@pytest.mark.parametrize("value", ["3", ""])
@pytest.mark.parametrize("name", READ)
def test_a_variable_the_user_set_leaves_all_of_them(name, value):
    seen, after = run(start(commands()["simcase"]), **{name: value})
    # Windows cannot hold an empty variable: there the name is not in the environment at all.
    expected = ONE if value == "" and os.name == "nt" else {**dict.fromkeys(READ), name: value}
    assert seen == [expected] and after == expected


@pytest.mark.parametrize("code", ["import simcase", "import simcase; simcase.run", "import simcase.cli",
                                  "import simcase.studio.cad_mesh"])
def test_an_import_sets_nothing(code):
    _, after = run(code + "\nreport()")
    assert after == dict.fromkeys(READ)


def test_the_function_says_whether_it_set_them():
    call = "import simcase, warnings\nwarnings.simplefilter('error')\nseen[:] = [simcase.limit_blas_threads(), "\
           "simcase.limit_blas_threads()]\n"
    (first, again), after = run(call + "report()")
    assert (first, again) == (True, False) and after == ONE


@pytest.mark.parametrize("early", ["numpy", "scipy", "scipy.sparse.linalg"])
def test_after_numpy_it_warns_and_changes_nothing(early):
    seen, after = run(f"import {early}, simcase, warnings\nwith warnings.catch_warnings(record=True) as caught:\n"
                      "    warnings.simplefilter('always')\n    done = simcase.limit_blas_threads()\n"
                      "seen[:] = [done, [[w.category.__name__, str(w.message), w.filename] for w in caught]]\nreport()")
    done, ((category, message, where),) = seen
    assert done is False and after == dict.fromkeys(READ)
    assert category == "RuntimeWarning" and where == "<string>"
    assert "before that import" in message and "OPENBLAS_NUM_THREADS=1" in message
    # the user's own number is kept without a word
    seen, after = run(f"import {early}, simcase, warnings\nwarnings.simplefilter('error')\n"
                      "seen[:] = [simcase.limit_blas_threads()]\nreport()", OPENBLAS_NUM_THREADS="2")
    assert seen == [False] and after["OPENBLAS_NUM_THREADS"] == "2"


def test_studios_children_inherit_it():
    pytest.importorskip("fastapi")
    show = "import json, os; print(json.dumps({k: os.environ.get(k) for k in %r}))" % (READ,)
    code = (f"sys.argv = ['x', '--help']\ntry:\n    from simcase.studio.__main__ import main; main()\n"
            "except SystemExit:\n    pass\n"
            "import subprocess, multiprocessing\nfrom simcase.studio import cad_memory, cad_replay\n"
            f"show = {show!r}\n"
            "p = cad_memory.popen([sys.executable, '-c', show], 2048, stdout=subprocess.PIPE)\n"
            "a = json.loads(p.communicate()[0])\n"
            "b = json.loads(cad_replay.run_process([sys.executable, '-c', show], input=b'', timeout=60, "
            "env=cad_replay.worker_env(60)).stdout)\n"
            "with multiprocessing.get_context('spawn').Pool(1) as pool:\n"
            "    c = {k: pool.apply(os.getenv, (k,)) for k in a}\n"
            "seen[:] = [a, b, c]\nreport()")
    seen, _ = run(code)
    assert seen == [ONE] * 3


def test_the_mcp_servers_runs_inherit_it(tmp_path, monkeypatch):
    from simcase import mcp_server
    from simcase.examples import EXAMPLES
    for name in READ:
        monkeypatch.delenv(name, raising=False)
    (tmp_path / "hook").mkdir()
    (tmp_path / "hook" / "sitecustomize.py").write_text(
        WATCH + "import atexit\natexit.register(lambda: open(os.environ['SEEN_FILE'], 'w').write(json.dumps(seen)))\n",
        encoding="utf-8")
    monkeypatch.setenv("PYTHONPATH", os.pathsep.join([str(tmp_path / "hook"), os.environ.get("PYTHONPATH", "")]))
    monkeypatch.setenv("SEEN_FILE", str(tmp_path / "seen.json"))
    (tmp_path / "model.json").write_text(json.dumps(EXAMPLES["thermal_slab"]), encoding="utf-8")
    outcome = mcp_server.Workspace(tmp_path).call("simcase_validate", {"model": "model.json"})
    assert outcome.exit_code == 0, outcome
    assert json.loads((tmp_path / "seen.json").read_text(encoding="utf-8")) == [ONE]
