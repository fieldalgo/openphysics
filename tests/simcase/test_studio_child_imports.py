# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's child processes start without the web server.

Studio meshes, solves and records in processes of their own, ``python -m simcase.studio.<module>``, one per
request. Reading the server and its web stack there took about half a second of each.
"""
import json
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("fastapi")
import simcase.studio  # noqa: E402

PACKAGE = Path(simcase.studio.__file__).parent
WEB = {"fastapi", "starlette", "uvicorn", "pydantic", "simcase.studio.server"}


def children():
    """The modules that start themselves again as a process: ``[sys.executable, "-m", __spec__.name]``."""
    return sorted(path.stem for path in PACKAGE.glob("*.py")
                  if '"-m", __spec__.name' in path.read_text(encoding="utf-8"))


def loaded(code):
    done = subprocess.run([sys.executable, "-c", f"{code}\nimport json, sys\nprint(json.dumps(sorted(sys.modules)))"],
                          capture_output=True, text=True, check=True)
    return set(json.loads(done.stdout))


def test_the_children_are_the_ones_known():
    # A new one is checked below by itself; this list only says that the search still finds them.
    assert {"cad_heat", "cad_mesh", "cad_runs", "cad_study"} <= set(children())


@pytest.mark.parametrize("name", children())
def test_a_child_process_does_not_load_the_web_server(name):
    modules = loaded(f"import simcase.studio.{name}")
    assert f"simcase.studio.{name}" in modules and not WEB & modules


def test_the_server_is_there_after_a_plain_import():
    code = "import simcase.studio as s, sys; assert 'simcase.studio.server' not in sys.modules; print(s.server.__name__)"
    done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert done.stdout.split() == ["simcase.studio.server"]


def test_app_and_main_are_the_servers():
    from simcase.studio import app, main, server
    assert app is server.app and main is server.main
    assert {"app", "main"} <= set(dir(simcase.studio)) and simcase.studio.__all__ == ["app", "main"]
    with pytest.raises(AttributeError, match="no attribute 'nothing'"):
        simcase.studio.nothing
