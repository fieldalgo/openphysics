# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio meshes and solves in processes of their own, one for each request: these do not load the web stack, which takes them
longer than the rest of Studio."""
import json
import subprocess
import sys
from pathlib import Path

import pytest

EXAMPLES = Path(__file__).parents[2]/"examples"/"simcase"

CHILD = """
import json, sys
sys.modules["fastapi"] = sys.modules["starlette"] = None          # an import of either fails
class Pipe:
    def send(self, message): print(message[0])
    def close(self): pass
document = json.load(open(sys.argv[2]))
if sys.argv[1] == "mesh3d":
    from simcase.studio.mesh3d_jobs import child
    child(document, None, sys.argv[3], Pipe())
else:
    from simcase.studio.physics2d_child import child
    child(sys.argv[1], document, Pipe())
"""


@pytest.mark.parametrize("what, example", [
    ("mesh3d", "finite_plasticity_bar_stretch.json"), ("mesh3d", "finite_plasticity_cavity_block.json"),
    ("simcase.studio.physics2d_flow", "flow_channel_post.json"),
])
def test_a_child_works_without_the_web_stack(what, example, tmp_path):
    ran = subprocess.run([sys.executable, "-c", CHILD, what, str(EXAMPLES/example), str(tmp_path)], capture_output=True, text=True)
    assert ran.stdout.split()[-1:] == ["done"], ran.stdout + ran.stderr


def test_every_module_a_child_starts_from_is_read_without_the_web_stack():
    names = ["mesh3d_jobs", "heat3d_transient", "physics2d_child", "physics2d_flow", "physics2d_conjugate", "physics2d_porous",
             "physics2d_semiconductor", "physics2d_acoustics", "physics2d_contact", "physics2d_electrochem", "physics2d_solids",
             "physics2d_topology", "physics2d_homogenization", "physics2d_actuation", "physics2d_species", "run_kinds"]
    code = f"import importlib, json, sys\nfor n in {names}: importlib.import_module('simcase.studio.' + n)\n" \
           "print(json.dumps(['fastapi' in sys.modules, 'starlette' in sys.modules]))"
    ran = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert json.loads(ran.stdout) == [False, False]
