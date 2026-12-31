# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Install the product with Studio's CAD worker and mesher from wheels only, then open a STEP file and solve it.

``--wheels DIR`` holds the eight release wheels (``check_distributions.py --build-only``), meshloom's platform wheels
and the ``openphysics-cad-worker`` platform wheels, all built from one commit. On this interpreter's platform:

1. the wheels it expects pip to take are the eight, the one meshloom wheel and the one worker wheel this interpreter
   supports;
2. a fresh venv in a temporary directory outside the checkout gets ``openphysics[cad]`` and the other seven by file
   URL with ``--only-binary=:all:``, so nothing is compiled (no Rust, no C compiler); the ``cad`` extra brings the two
   programs, which pip finds in the directory (``--find-links``), and third-party requirements come from PyPI, as a
   user's would. ``pip check`` passes, and pip's install report shows every one of our ten distributions installed
   at the files' version from the file expected in 1;
3. with ``OPENPHYSICS_CAD_WORKER`` unset and no other worker on PATH, tools/wheel_consumers/cad_studio_run.py runs
   from a copy with the venv's ``python -I``: the venv's ``openphysics`` command serves Studio, and its HTTP routes
   list a STEP file, import it, mesh it, solve a steady heat run and a structural run, each against the corpus
   cases' closed forms and tolerances, then take a STEP file with curved faces (a quarter tube) through the same
   routes to a pressure run checked against Lame. Nothing may fail or be skipped.

``--from-pypi VERSION`` (release.yml's verify job, after the upload) installs ``openphysics[cad]==VERSION`` from
PyPI instead, as a user would, and requires all ten distributions at VERSION from PyPI's files; steps 2 and 3 are otherwise the same. The release's own check that
PyPI serves the built files (their SHA-256) is tools/check_release_install.py's.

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
# check_release_install.DISTRIBUTIONS: what `pip install openphysics` installs (the complete product); PLATFORM:
# the two programs a user adds
RELEASE = ("galerkin", "galerkin-refsol", "meshine", "gmshio", "physmat", "simcase", "sipi", "openphysics")
PLATFORM = ("meshloom", "openphysics-cad-worker")
DRIVER = ROOT / "tools" / "wheel_consumers" / "cad_studio_run.py"
STEP = ROOT / "tests" / "simcase" / "data" / "cad_step" / "box_mm.step"
TUBE = ROOT / "tests" / "simcase" / "data" / "cad_step" / "truck_quarter_tube.step"
WORKER = "openphysics-cad-worker"
PYPI_FILES = "https://files.pythonhosted.org/"


def normal(name):
    return name.lower().replace("_", "-")


def canonicalize(name):
    return normal(name).replace(".", "-")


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


def local_requirements(chosen, wheels):
    """``openphysics[cad]`` and the other release wheels by file URL, and the directory for the two programs.

    The programs are not named: the ``cad`` extra must bring them, as for a user, and pip finds them in the wheels
    directory (``--find-links``); PyPI holds no release of them at this version before the upload.
    """
    named = [f"{d}[cad] @ {w.as_uri()}" if d == "openphysics" else f"{d} @ {w.as_uri()}"
             for d, (w, _) in chosen.items() if d in RELEASE]
    return named, ["--find-links", str(wheels)]


def pypi_requirements(version):
    """What a user installs from PyPI for Studio with its CAD worker and mesher."""
    return [f"openphysics[cad]=={version}"]


def install(python, requirements, cwd, env, attempts, options=()):
    """pip install, wheels only; returns pip's install report (what came from where)."""
    report = Path(cwd) / "pip-report.json"
    for attempt in range(1, attempts + 1):
        try:
            run([python, "-m", "pip", "install", "--disable-pip-version-check", "--no-cache-dir",
                 "--only-binary=:all:", "--report", report, *options, *requirements], cwd=cwd, env=env)
            return {canonicalize(item["metadata"]["name"]): item for item in json.loads(report.read_text())["install"]}
        except subprocess.CalledProcessError:
            if attempt == attempts:
                raise
            print(f"attempt {attempt} failed; retrying in 60 s (the simple index can lag the upload)", flush=True)
            time.sleep(60)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    source = ap.add_mutually_exclusive_group(required=True)
    source.add_argument("--wheels", type=Path, help="a directory holding one release's wheels")
    source.add_argument("--from-pypi", metavar="VERSION",
                        help="install openphysics[cad] at VERSION from PyPI")
    ap.add_argument("--report", type=Path, required=True)
    args = ap.parse_args(argv)
    if args.wheels:
        chosen = choose(args.wheels.resolve())
        version = next(iter(chosen.values()))[1]
        requirements, options = local_requirements(chosen, args.wheels.resolve())
        attempts = 1
    else:
        version, chosen = args.from_pypi.strip(), None
        if not version:          # an unset shell variable
            ap.error("--from-pypi needs a version, got an empty one")
        requirements, options, attempts = pypi_requirements(version), [], 5
    args.report.parent.mkdir(parents=True, exist_ok=True)
    report = dict(ok=False, platform=platform.platform(), python=sys.version, version=version,
                  source="local wheels" if chosen else "PyPI", requirements=requirements)
    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="openphysics-cad-wheels-") as tmp:
        tmp = Path(tmp).resolve()
        if ROOT in tmp.parents:
            raise SystemExit(f"the temporary directory {tmp} is inside the checkout")
        venv.EnvBuilder(with_pip=True, clear=True).create(tmp / "venv")
        bin_dir = tmp / "venv" / ("Scripts" if os.name == "nt" else "bin")
        python = bin_dir / ("python.exe" if os.name == "nt" else "python")
        env = clean_env(bin_dir)
        items = install(python, requirements, tmp, env, attempts, options)
        run([python, "-m", "pip", "check"], cwd=tmp, env=env)
        installed = {d: dict(version=items[d]["metadata"]["version"], url=items[d]["download_info"]["url"])
                     for d in RELEASE + PLATFORM if d in items}
        report["installed"] = installed
        missing = [d for d in RELEASE + PLATFORM if d not in installed]
        wrong = {d: got for d, got in installed.items() if got["version"] != version or (
            got["url"] != chosen[d][0].as_uri() if chosen else not got["url"].startswith(PYPI_FILES))}
        if missing or wrong:
            raise SystemExit(f"not installed: {missing}; installed from elsewhere or at another version: {wrong}")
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
