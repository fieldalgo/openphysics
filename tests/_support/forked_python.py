# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``python <script or -m module> <arguments>`` in a forked child of an interpreter that has already imported NumPy,
SciPy and Matplotlib.

Each command keeps a process of its own, its working directory, arguments, output and exit code; only the import of
those three libraries is shared, which is most of what a short example spends. The product's packages are not
imported before the fork, so every command still imports them itself. A command that uses a submodule of the three
without importing it passes here; test_library_imports.py finds that. Linux only; elsewhere the caller starts a new
interpreter::

    server = ForkedPython(environment)
    completed = server.run(["-m", "simcase", "validate", "model.json"], cwd=folder, timeout=900)
"""
import atexit
import json
import os
import runpy
import signal
import subprocess
import sys
import tempfile
import time
import traceback
from pathlib import Path

PRODUCT = ("simcase", "galerkin", "meshine", "meshloom", "gmshio", "physmat", "refsol", "sipi", "openphysics")


class ForkedPython:
    """The parent's side: one server process, one command at a time."""

    def __init__(self, env):
        self.process = subprocess.Popen([sys.executable, str(Path(__file__).resolve())], env=env, text=True,
                                        stdin=subprocess.PIPE, stdout=subprocess.PIPE)

    def run(self, arguments, *, cwd, timeout):
        """A ``subprocess.CompletedProcess`` with text output; ``subprocess.TimeoutExpired`` past ``timeout``."""
        with tempfile.TemporaryDirectory() as folder:
            out, err = Path(folder) / "out", Path(folder) / "err"
            order = dict(arguments=[str(a) for a in arguments], cwd=str(cwd), out=str(out), err=str(err),
                         timeout=timeout)
            self.process.stdin.write(json.dumps(order) + "\n")
            self.process.stdin.flush()
            code = json.loads(self.process.stdout.readline())
            output = [p.read_text(encoding="utf-8", errors="replace") for p in (out, err)]
        if code is None:
            raise subprocess.TimeoutExpired(arguments, timeout, *output)
        return subprocess.CompletedProcess(arguments, code, *output)

    def close(self):
        self.process.stdin.close()
        self.process.wait()
        self.process.stdout.close()


def _child(order):
    """Become ``python <arguments>``; never returns."""
    code = 1
    try:
        os.setpgid(0, 0)
        for name, target in (("out", 1), ("err", 2)):
            os.dup2(os.open(order[name], os.O_WRONLY | os.O_CREAT, 0o600), target)
        os.dup2(os.open(os.devnull, os.O_RDONLY), 0)
        os.chdir(order["cwd"])
        first, *rest = order["arguments"]
        if first == "-m":
            sys.argv, sys.path[0] = rest, order["cwd"]
            runpy.run_module(rest[0], run_name="__main__", alter_sys=True)
        else:
            sys.argv, sys.path[0] = [first, *rest], str(Path(first).parent)
            runpy.run_path(first, run_name="__main__")
        code = 0
    except SystemExit as stop:
        code = stop.code if isinstance(stop.code, int) else 0 if stop.code is None else 1
        if isinstance(stop.code, str):
            print(stop.code, file=sys.stderr)
    except BaseException:
        traceback.print_exc()
    finally:
        try:
            atexit._run_exitfuncs()
            sys.stdout.flush()
            sys.stderr.flush()
        finally:
            os._exit(code)


def _wait(child, timeout):
    """The child's exit code (negative: a signal), or None after killing it at the timeout."""
    end = time.monotonic() + timeout
    while True:
        done, status = os.waitpid(child, os.WNOHANG)
        if done:
            return os.waitstatus_to_exitcode(status)
        if time.monotonic() > end:
            os.killpg(child, signal.SIGKILL)
            os.waitpid(child, 0)
            return None
        time.sleep(0.01)


def _serve():
    import matplotlib.pyplot  # noqa: F401
    import scipy.integrate  # noqa: F401
    import scipy.interpolate  # noqa: F401
    import scipy.optimize  # noqa: F401
    import scipy.sparse.linalg  # noqa: F401
    import scipy.spatial  # noqa: F401
    import scipy.special  # noqa: F401
    assert not {name.split(".")[0] for name in sys.modules} & set(PRODUCT)
    for line in sys.stdin:
        order = json.loads(line)
        child = os.fork()
        if not child:
            _child(order)
        print(json.dumps(_wait(child, order["timeout"])), flush=True)


if __name__ == "__main__":
    _serve()
