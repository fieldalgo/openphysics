# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The documents of examples/simcase are solved once in the suite, by ``python -m simcase run`` in a process and a folder of
its own, as a person would. ``solved_by`` names the test file that solves a document; that file judges the run (the exit code
and that something is saved) and whatever it knows of the results. The examples test (tools/tests/test_examples_smoke.py) validates
every document and solves only those that name it here.
"""
import os
import subprocess
import sys
import time

import pytest

from forked_python import ForkedPython

#: the names and units of the results (test_p2_11_result_names_and_units_over_every_example)
UNITS = "tests/simcase/test_units_closure.py"
EXAMPLES_TEST = "tools/tests/test_examples_smoke.py"
#: the documents that take minutes; other documents have their types and layouts
OTHERS = {"published_square_cylinder_shedding": "tests/simcase/test_published_problems.py", "published_duct_startup": EXAMPLES_TEST,
          "verification_peeled_beam": EXAMPLES_TEST, "verification_surface_crack_semi_ellipse": EXAMPLES_TEST,
          "published_taylor_cylinder": "tests/simcase/test_published_problems.py"}


def solved_by(stem):
    """The test file that solves the document ``examples/simcase/<stem>.json``."""
    return OTHERS.get(stem, UNITS)


class Commands:
    """``python <arguments>``, each in a process of its own at one BLAS thread. ``paths`` go first on its ``PYTHONPATH``."""

    def __init__(self, paths):
        env = os.environ.copy()
        env["PYTHONPATH"] = os.pathsep.join([str(p) for p in paths if str(p)] + ([env["PYTHONPATH"]] if env.get("PYTHONPATH") else []))
        env.update(MPLBACKEND="Agg", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONIOENCODING="utf-8")
        self.env = env
        self.python = ForkedPython(env) if sys.platform == "linux" else None      # forked after NumPy, SciPy and Matplotlib

    def run(self, *command, cwd, timeout=900.):
        """Seconds taken; the test fails with the output when the exit code is not 0."""
        started = time.perf_counter()
        try:
            if self.python is not None:
                completed = self.python.run(command, cwd=cwd, timeout=timeout)
            else:
                completed = subprocess.run([sys.executable, *map(str, command)], cwd=cwd, env=self.env, capture_output=True, text=True,
                                           encoding="utf-8", errors="replace", timeout=timeout)
        except subprocess.TimeoutExpired as exc:
            pytest.fail(f"{command[0]} did not finish within {timeout:.0f} s\n{exc.stderr or ''}")
        seconds = time.perf_counter() - started
        print(f"{' '.join(map(str, command))}: {seconds:.1f} s")
        assert completed.returncode == 0, (f"exit code {completed.returncode}\n--- stdout ---\n"
                                           f"{completed.stdout}\n--- stderr ---\n{completed.stderr}")
        return seconds

    def solve(self, document, folder, *options):
        """The folder of the results of ``simcase run`` with these options on a document."""
        out = folder / "results"
        self.run("-m", "simcase", "run", document, "-q", "-o", out, *options, cwd=folder)
        assert out.is_dir() and any(out.iterdir()), f"{document}: simcase run saved nothing"
        return out

    def close(self):
        if self.python is not None:
            self.python.close()
