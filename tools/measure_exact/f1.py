"""Measurement only (branch claude/meshine-exact-predicates, not for landing).

    python tools/measure_exact/f1.py SIPI_CHECKOUT OUT_DIR

Runs SIPI's Worker parity fixture recorder (workbench/tests/parity_fingerprint.py) twice in
fresh processes: as SIPI calls meshine ('stable'), and with every meshine.generate call forced
to candidate_order='canonical' (the compiled exact legalization). Each run writes the node and
triangle counts and SHA-256 of every mesh. Then, for three fixture scripts, every canonical
Delaunay call is computed both by the compiled extension and by the rational Python path and
compared (C2 on this platform).
"""
import json, os, platform, subprocess, sys
from pathlib import Path

sipi, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
out.mkdir(parents=True, exist_ok=True)
here = Path(__file__).resolve().parent
env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(here), str(sipi / 'src')]))
for mode in ('stable', 'canonical'):
    cmd = [sys.executable, str(here / 'run_fingerprint.py'), mode, str(sipi), str(out / f'parity-{mode}.json')]
    print(' '.join(cmd), flush=True)
    subprocess.run(cmd, check=True, env=env)
cmd = [sys.executable, str(here / 'c2_fixtures.py'), str(sipi), str(out / 'c2.json')]
print(' '.join(cmd), flush=True)
subprocess.run(cmd, check=True, env=env)
import meshine, numpy, scipy  # noqa: E402
import meshine._exact  # noqa: E402,F401  the extension must be built on this runner
(out / 'environment.json').write_text(json.dumps(dict(
    platform=platform.platform(), machine=platform.machine(), python=sys.version,
    numpy=numpy.__version__, scipy=scipy.__version__, extension=meshine._exact.__file__), indent=1))
