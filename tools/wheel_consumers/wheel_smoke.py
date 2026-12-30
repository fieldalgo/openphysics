# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Consumer checks executed by check_distributions.py outside the checkout.

``--without-meshloom`` (tools/check_release_install.py) checks what ``pip install openphysics`` installs: every
distribution but meshloom (released, but installed only when a user adds it), and simcase refusing by name to
mesh without it.
"""

import importlib
from importlib import metadata
import json
from pathlib import Path
import shutil
import subprocess
import sys


assert sys.argv[1:] in ([], ["--without-meshloom"]), sys.argv
MESHLOOM = () if sys.argv[1:] else ("meshloom",)

for name in ("galerkin", "refsol", "meshine", *MESHLOOM, "gmshio", "physmat", "simcase", "sipi"):
    module = importlib.import_module(name)
    path = Path(module.__file__).resolve()
    assert path.is_relative_to(Path(sys.prefix).resolve()), (name, path, sys.prefix)
    print(f"Installed import: {name} -> {path}", flush=True)

for name in ("galerkin", "galerkin-refsol", "meshine", *MESHLOOM, "gmshio", "physmat", "simcase", "sipi",
             "openphysics"):
    dist = metadata.distribution(name)
    direct = json.loads(dist.read_text("direct_url.json") or "{}")
    assert not direct.get("dir_info", {}).get("editable"), name
    assert dist.read_text("LICENSE") or any(str(p).endswith("/LICENSE") for p in dist.files), name
# The openphysics meta distribution ships no code and requires the complete product
# (HQ decision 2026-11-08): the six packages with simcase[studio,export] and physmat[rii],
# and sipi (meshloom is not part of the default install), in the same release series.
# The earlier extras stay as aliases. packaging is installed here as a matplotlib requirement.
from packaging.requirements import Requirement  # noqa: E402

meta = {}
for requirement in map(Requirement, metadata.requires("openphysics")):
    extra = str(requirement.marker).split('"')[1] if requirement.marker else ""
    # the CAD worker answers simcase's protocol of its own release only, so the cad extra pins both
    pinned = "==0.0.2" if requirement.name == "openphysics-cad-worker" or extra == "cad" and requirement.name == "simcase" \
        else "<0.1,>=0.0.2"
    assert str(requirement.specifier) == pinned, requirement
    meta.setdefault(extra, set()).add((requirement.name, frozenset(requirement.extras)))
assert meta == {
    "": {("galerkin", frozenset()), ("galerkin-refsol", frozenset()), ("meshine", frozenset()),
         ("gmshio", frozenset()), ("physmat", frozenset({"rii"})), ("simcase", frozenset({"studio", "export"})),
         ("sipi", frozenset())},
    "studio": {("simcase", frozenset({"studio"}))},
    "export": {("simcase", frozenset({"export"}))},
    "rii": {("physmat", frozenset({"rii"}))},
    "sipi": {("sipi", frozenset())},
    "cad": {("meshloom", frozenset()), ("openphysics-cad-worker", frozenset()), ("simcase", frozenset())},
}, meta
assert importlib.util.find_spec("openphysics") is None
assert not [f for f in metadata.distribution("openphysics").files if str(f).endswith(".py")]

for command in ("simcase", "simcase-run", "simcase-studio", "openphysics"):
    executable = shutil.which(command)
    assert executable and Path(executable).resolve().is_relative_to(Path(sys.prefix).resolve())
    subprocess.run([executable, "--help"], check=True)
subprocess.run([sys.executable, "-I", "-m", "simcase", "--help"], check=True)
subprocess.run([sys.executable, "-I", "-m", "simcase.studio", "--help"], check=True)

if not MESHLOOM:
    # What a user meets: a shipped 3D document that needs the mesher is warned about by validate and refused by name by run.
    assert importlib.util.find_spec("meshloom") is None
    needs_mesher = shutil.which("simcase")
    subprocess.run([needs_mesher, "example", "em_electrostatics3d_spherical_capacitor", "-o", "sphere.json"], check=True)
    for arguments in (["validate", "sphere.json"], ["run", "sphere.json", "-q", "-o", "refused"]):
        reply = subprocess.run([needs_mesher, *arguments], capture_output=True, text=True, errors="replace")
        words = reply.stdout + reply.stderr
        assert "needs meshloom, which is not installed" in words and "Traceback" not in words, (arguments, words)
    assert reply.returncode != 0, words

cli = shutil.which("simcase")
document = subprocess.check_output([cli, "example", "slab_te_check"], text=True)
Path("slab.json").write_text(document)
subprocess.run([cli, "validate", "slab.json"], check=True)
subprocess.run([cli, "run", "slab.json", "-q", "-o", "results"], check=True)
summary = json.loads(Path("results/summary.json").read_text())
assert abs(summary["effective_index"]["values"][0][0] - 2.8487) < 2e-3, summary
assert "units" not in summary and summary["field_units"]["node_coordinates"] == "m", summary
assert summary["vacuum_wavelength"] == {"unit": "m", "values": [1.55e-6]}, summary
for filename in ("fields.npz", "results.png", "log.txt", "model.json"):
    assert Path("results", filename).stat().st_size > 0, filename
print("Wheel CLI, entry points, imports, metadata and saved output passed.")

from sipi import CrossSection, Layer, Trace  # noqa: E402

line = CrossSection([Layer("substrate", 1e-3, 4.0), Layer("air", 10e-3)],
                    [Trace("s", 0.0, 2e-3, 1e-3)], width=20e-3).analyze()
assert 1.0 < line.eps_eff < 4.0 and 20.0 < line.z0 < 80.0, (line.z0, line.eps_eff)
