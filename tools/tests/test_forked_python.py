# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""forked_python.py gives what ``subprocess.run([sys.executable, ...])`` gives, for the commands the example tests run."""
import os
import subprocess
import sys

import pytest

from forked_python import ForkedPython

pytestmark = pytest.mark.skipif(sys.platform != "linux", reason="commands are forked on Linux only")

SCRIPTS = {
    "succeeds": "import sys, os\nprint(sys.argv[1:], os.getcwd(), __name__, os.path.basename(__file__))\n",
    "neighbour": "import helper\nprint(helper.VALUE)\n",
    "exit code": "import sys\nprint('no', file=sys.stderr)\nsys.exit(3)\n",
    "exit words": "import sys\nsys.exit('words')\n",
    "raises": "def f():\n    raise ValueError('broken example')\nf()\n",
    "exit handler": "import atexit\natexit.register(print, 'last')\nprint('first')\n",
    "missing import": "np.zeros(3)\n",
}


@pytest.fixture(scope="module")
def server():
    python = ForkedPython(os.environ.copy())
    yield python
    python.close()


@pytest.mark.parametrize("name", list(SCRIPTS))
def test_a_forked_script_ends_as_a_new_interpreter_s(server, name, tmp_path):
    (tmp_path / "scripts").mkdir()
    (tmp_path / "scripts" / "helper.py").write_text("VALUE = 7\n", encoding="utf-8")
    script = tmp_path / "scripts" / "script.py"
    script.write_text(SCRIPTS[name], encoding="utf-8")
    command = [script, "a", "b c"]
    forked = server.run(command, cwd=tmp_path, timeout=60)
    fresh = subprocess.run([sys.executable, *map(str, command)], cwd=tmp_path, capture_output=True, text=True)
    assert (forked.returncode, forked.stdout) == (fresh.returncode, fresh.stdout)
    assert forked.stderr.splitlines()[-1:] == fresh.stderr.splitlines()[-1:]


def test_a_module_runs_with_its_arguments(server, tmp_path):
    (tmp_path / "x.json").write_text("{ }", encoding="utf-8")
    done = server.run(["-m", "json.tool", "x.json"], cwd=tmp_path, timeout=60)
    assert (done.returncode, done.stdout) == (0, "{}\n")


def test_the_product_is_not_imported_before_the_fork(server, tmp_path):
    script = tmp_path / "script.py"
    script.write_text("import sys\nprint(any(m.split('.')[0] in ('simcase', 'galerkin') for m in sys.modules))\n",
                      encoding="utf-8")
    assert server.run([script], cwd=tmp_path, timeout=60).stdout == "False\n"


def test_a_command_past_its_time_is_stopped_and_the_next_one_runs(server, tmp_path):
    script = tmp_path / "script.py"
    script.write_text("import sys, time\nprint('started', flush=True)\ntime.sleep(float(sys.argv[1]))\n", encoding="utf-8")
    with pytest.raises(subprocess.TimeoutExpired) as late:
        server.run([script, "30"], cwd=tmp_path, timeout=0.5)
    assert late.value.output == "started\n"
    assert server.run([script, "0"], cwd=tmp_path, timeout=60).returncode == 0
