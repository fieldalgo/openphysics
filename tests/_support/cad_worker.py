# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD worker the tests run, found as Studio finds it.

``simcase.studio.cad_replay.worker_path`` looks for ``OPENPHYSICS_CAD_WORKER``, then the executable of an
installed ``openphysics-cad-worker`` wheel, then ``openphysics-cad-worker`` on PATH. Importing it imports
the Studio server (FastAPI), which tests that only need the worker's path may not have, so this module
repeats the lookup; ``tests/simcase/test_studio_cad_replay.py`` checks that the two agree.
"""
import os
import shutil


def worker_path():
    """The CAD worker to run, or None, in ``cad_replay.worker_path``'s order."""
    named = os.environ.get("OPENPHYSICS_CAD_WORKER")
    if named:
        return named
    try:
        from openphysics_cad_worker import executable
    except ImportError:
        pass
    else:
        try:
            return str(executable())
        except FileNotFoundError:
            pass
    return shutil.which("openphysics-cad-worker")


def node_env(**extra):
    """The environment for a Node script that runs the worker itself: Studio's Node drivers and tests read
    only ``OPENPHYSICS_CAD_WORKER``, so it is set to the worker found here (when there is one)."""
    env = {**os.environ, **extra}
    found = worker_path()
    if found:
        env["OPENPHYSICS_CAD_WORKER"] = found
    return env
