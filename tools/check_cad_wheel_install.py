# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Install the product with Studio's CAD worker and mesher from wheels only, then open a STEP file and solve it.

``--wheels DIR`` holds the eight release wheels (``check_distributions.py --build-only``), meshloom's platform wheels
and the ``openphysics-cad-worker`` platform wheels, all built from one commit. On this interpreter's platform:

1. the wheels it installs are the eight, the one meshloom wheel and the one worker wheel this interpreter supports;
2. a fresh venv in a temporary directory outside the checkout gets them by file URL with ``--only-binary=:all:``, so
   nothing is compiled (no Rust, no C compiler) and pip takes our distributions only from those files; their
   requirements come from PyPI, as a user's would. ``pip check`` passes, and every one of our distributions is
   installed at the files' version from its file (its ``direct_url.json``);
3. with ``OPENPHYSICS_CAD_WORKER`` unset and no other worker on PATH, tools/wheel_consumers/cad_studio_run.py runs
   from a copy with the venv's ``python -I``: the venv's ``openphysics`` command serves Studio, and its HTTP routes
   list a STEP file, import it, mesh it, solve a steady heat run and a structural run, each against the corpus
   cases' closed forms and tolerances, then take a STEP file with curved faces (a quarter tube) through the same
   routes to a pressure run checked against Lame. Nothing may fail or be skipped.

A JSON report is written (``--report``), with Studio's log beside it. Nothing is uploaded.
"""

import argparse
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import time
import venv

ROOT = Path(__file__).resolve().parents[1]
# check_release_install.DISTRIBUTIONS: what a release uploads (the complete product)
RELEASE = ("galerkin", "galerkin-refsol", "meshine", "gmshio", "physmat", "simcase", "sipi", "openphysics")
PLATFORM = ("meshloom", "openphysics-cad-worker")
DRIVER = ROOT / "tools" / "wheel_consumers" / "cad_studio_run.py"
STEP = ROOT / "tests" / "simcase" / "data" / "cad_step" / "box_mm.step"
TUBE = ROOT / "tests" / "simcase" / "data" / "cad_step" / "truck_quarter_tube.step"
WORKER = "openphysics-cad-worker"


def normal(name):
    return name.lower().replace("_", "-")


def choose(wheels):
    """``{distribution: wheel}``: the release wheels and, of meshloom's and the worker's, the one this interpreter
    supports (the first of its tags that one of them carries)."""
    from packaging.tags import sys_tags
    from packaging.utils import parse_wheel_filename
    found = {}
    for wheel in sorted(wheels.glob("*.whl")):
        name, version, _, tags = parse_wheel_filename(wheel.name)
        found.setdefault(normal(str(name)), []).append((wheel, str(version), tags))
    missing = [d for d in RELEASE + PLATFORM if d not in found]
    if missing:
        raise SystemExit(f"no wheel of {missing} in {wheels}")
    chosen, order = {}, {t: i for i, t in enumerate(sys_tags())}
    for dist in RELEASE + PLATFORM:
        ranked = sorted((min((order[t] for t in tags if t in order), default=None), wheel, version)
                        for wheel, version, tags in found[dist] if any(t in order for t in tags))
        if not ranked:
            raise SystemExit(f"no {dist} wheel in {wheels} supports this interpreter: "
                             f"{[w.name for w, _, _ in found[dist]]}")
        _, wheel, version = ranked[0]
        chosen[dist] = (wheel, version)
    versions = {v for _, v in chosen.values()}
    if len(versions) != 1:
        raise SystemExit(f"the wheels are of several versions: {sorted(versions)}")
    return chosen


def run(args, cwd, env=None, capture=False):
    print("+", " ".join(map(str, args)), flush=True)
    return subprocess.run(list(map(str, args)), cwd=cwd, env=env, check=True, text=True,
                          stdout=subprocess.PIPE if capture else None)


def clean_env(venv_bin):
    """The process environment without OPENPHYSICS_CAD_WORKER, with the venv first on PATH and no directory that
    holds another worker executable."""
    env = {k: v for k, v in os.environ.items() if k != "OPENPHYSICS_CAD_WORKER"}
    names = [WORKER + suffix for suffix in ("", ".exe")]
    kept = [d for d in env.get("PATH", "").split(os.pathsep)
            if d and Path(d) != venv_bin and not any((Path(d) / n).exists() for n in names)]
    env["PATH"] = os.pathsep.join([str(venv_bin), *kept])
    env["PYTHONNOUSERSITE"] = "1"
    for key in ("PYTHONPATH", "PYTHONHOME", "VIRTUAL_ENV"):
        env.pop(key, None)
    return env


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--wheels", type=Path, required=True)
    ap.add_argument("--report", type=Path, required=True)
    args = ap.parse_args(argv)
    chosen = choose(args.wheels.resolve())
    version = next(iter(chosen.values()))[1]
    args.report.parent.mkdir(parents=True, exist_ok=True)
    report = dict(ok=False, platform=platform.platform(), python=sys.version, version=version,
                  wheels={d: w.name for d, (w, _) in chosen.items()})
    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="openphysics-cad-wheels-") as tmp:
        tmp = Path(tmp).resolve()
        if ROOT in tmp.parents:
            raise SystemExit(f"the temporary directory {tmp} is inside the checkout")
        venv.EnvBuilder(with_pip=True, clear=True).create(tmp / "venv")
        bin_dir = tmp / "venv" / ("Scripts" if os.name == "nt" else "bin")
        python = bin_dir / ("python.exe" if os.name == "nt" else "python")
        env = clean_env(bin_dir)
        urls = [w.as_uri() for w, _ in chosen.values()]
        run([python, "-m", "pip", "install", "--disable-pip-version-check", "--no-cache-dir", "--only-binary=:all:",
             *urls], cwd=tmp, env=env)
        run([python, "-m", "pip", "check"], cwd=tmp, env=env)
        probe = ("import json, sys\nfrom importlib.metadata import distribution\nout = {}\n"
                 "for name in sys.argv[1:]:\n    d = distribution(name)\n    url = d.read_text('direct_url.json')\n"
                 "    out[name] = dict(version=d.version, url=json.loads(url)['url'] if url else None)\n"
                 "print(json.dumps(out))\n")
        installed = json.loads(run([python, "-I", "-c", probe, *chosen], cwd=tmp, env=env, capture=True).stdout)
        report["installed"] = installed
        wrong = {d: got for d, got in installed.items()
                 if got["version"] != version or got["url"] != chosen[d][0].as_uri()}
        if wrong:
            raise SystemExit(f"installed from elsewhere or at another version: {wrong}")
        work = tmp / "work"
        work.mkdir()
        driver = shutil.copy(DRIVER, work / DRIVER.name)
        step = shutil.copy(STEP, work / STEP.name)
        tube = shutil.copy(TUBE, work / TUBE.name)
        result = subprocess.run([str(python), "-I", str(driver), "--step", str(step), "--tube", str(tube), "--work", str(work),
                                 "--report", str(work / "run.json")], cwd=work, env=env, check=False)
        if (work / "run.json").exists():
            report["run"] = json.loads((work / "run.json").read_text())
        if (work / "studio.log").exists():
            shutil.copy(work / "studio.log", args.report.with_name("studio.log"))
        report["seconds"] = round(time.monotonic() - started, 1)
        report["ok"] = result.returncode == 0 and report.get("run", {}).get("ok") is True
    args.report.write_text(json.dumps(report, indent=1) + "\n")
    print(f"{'passed' if report['ok'] else 'FAILED'} in {report['seconds']} s: {args.report}")
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
