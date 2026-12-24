# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Build sdists, rebuild wheels, and audit a fresh installed consumer on this OS.

Also runs the installed heat API/CLI and save/I-O robustness consumers (partial
failures, simultaneous writers, existing targets, replacement and ownership)
on every platform. Until 2026-10-19 these ran only in a separate Windows
workflow (thermal-windows.yml) with the same selection.

Since 2026-11-02 it also runs the cavity3d, sipi and full-vector/PML waveguide-mode
wheel consumers (tools/wheel_consumers/) on every platform. The cavity consumer's
Studio check is deselected here; check_distributions.py runs it on Linux.

Since 2026-11-08 it installs the Studio extra's pins (requirements-py312-studio.txt)
and runs the installed workspace in the runner's Chrome on every platform
(tools/studio_browser/studio_workspace_browser.mjs): two designs, Compare, Save
session, a restart with the page open and recovery from the start page. Since
2026-11-21 the same check also runs the Joule heating application (Picard, Newton, a refusal
shown, constant materials). Since 2026-11-22 a second script
(tools/studio_browser/studio_multiphysics_browser.mjs) runs the multiphysics model (heat ->
optical modes), whose coupled n_eff must equal the installed engine's exactly. A third
(tools/studio_browser/studio_multiphysics_session_browser.mjs) saves multiphysics models with
their runs as session files of version 8 and opens them again: every stored array equal to the
server's reply bit for bit, browser recovery, the 16 MiB limit and the refusals of damaged files.
Since P3 a fourth (tools/studio_browser/studio_project_browser.mjs) saves both models of a tab in one
project file and opens it after a server restart in a new browser profile: the same values, no
run started, the refusals of damaged files and the save dialog stubbed at its boundary.
Since 2026-11-27 it runs the Studio 3D mesh job's process tests (tests/simcase/test_studio_mesh3d_process.py,
no HTTP client: the Studio pins have no httpx) on every platform: the spawn child, Cancel's termination
and the temporary directory's removal; since the 3D heat run, also its mesh step's
(tests/simcase/test_studio_heat3d_process.py).

With --gmsh (CI: the Windows and macOS consumers jobs; Windows since 2026-12-05) the consumer environment then
gets the gmsh wheel pinned in requirements-py312-linux.txt, is audited again against the license
inventory, and runs gmshio's Gmsh cases with real Gmsh (installed-gmsh): the wheel found from a
virtual environment that is not on PATH, run by that environment's interpreter (gmsh_command),
with %TEMP% and pytest's folders under a folder name that is not ASCII. Gmsh stays a separate
process. Every other check runs before Gmsh is installed.

--shard selects the checks after the shared build, install and audit. CI divides each
platform into the workspace session, the independent optical browser contexts, and the
remaining consumer checks. The default runs all checks.
"""
import argparse
from email.parser import BytesParser
import hashlib
import json
import os
import platform
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import tomllib
import venv
import zipfile

from packaging.utils import canonicalize_name, parse_wheel_filename

PACKAGES = {"galerkin": "galerkin", "galerkin-refsol": "refsol", "meshine": "meshine",
            "meshloom": "meshloom", "gmshio": "gmshio", "physmat": "physmat", "simcase": "simcase",
            "sipi": "sipi"}
# An in-place build of meshloom's kernel (maturin develop) leaves its extension next to
# the sources; it is a build product, not a source file of the sdist.
BUILT_IN_PLACE = re.compile(r"_kernel\.(.+\.so|pyd)$")
ROOT = Path(__file__).resolve().parents[1]
# The checks after the shared setup (check_commands), in the order the full run takes them.
CHECKS = ("installed-consumers", "installed-io", "source-target", "steady-boundary-source-target",
          "studio-workspace-browser", "studio-optical-contexts-browser", "studio-multiphysics-browser",
          "studio-multiphysics-session-browser", "studio-project-browser")
# CI runs each nonempty group in its own job and keeps its artifacts separately.
SHARDS = {"workspace": ("studio-workspace-browser",),
          "optical-contexts": ("studio-optical-contexts-browser",),
          "consumers": ("installed-consumers", "installed-io", "source-target",
                        "steady-boundary-source-target", "studio-multiphysics-browser",
                        "studio-multiphysics-session-browser", "studio-project-browser"),
          "all": CHECKS}


def external_gmsh(gmsh):
    """Whether this run executes Gmsh, as environment.json and installed-origins.json state it."""
    return "executed last, by installed-gmsh" if gmsh else "not executed"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / ".validation-platform")
    parser.add_argument("--shard", choices=sorted(SHARDS), default="all",
                        help="the checks to run after the shared setup (default: all)")
    parser.add_argument("--gmsh", action="store_true",
                        help="after the checks, install the pinned gmsh wheel and run gmshio's Gmsh cases")
    return parser.parse_args(argv)


def main():
    args = parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    (output / "environment.json").write_text(json.dumps({
        "platform": platform.platform(), "python": sys.version,
        "commit": os.environ.get("GITHUB_SHA"),
        "scope": "eight installed packages; external Gmsh " + external_gmsh(args.gmsh),
        "shard": args.shard, "checks": list(SHARDS[args.shard]) + (["installed-gmsh"] if args.gmsh else []),
    }, indent=2)+"\n", encoding="utf-8")
    # CPU model and BLAS kernel of this runner, for last-bit numerical differences.
    subprocess.run([sys.executable, "-I", str(ROOT / "tools" / "report_numeric_runtime.py"),
                    "--json", str(output / "numeric-runtime.json")], check=True)
    commands = []
    env = {**os.environ, "MPLBACKEND": "Agg", "OPENBLAS_NUM_THREADS": "1",
           "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}

    def run(*argv, cwd, check=None, extra_env=None):
        index = len(commands)
        record = {"argv": list(map(str, argv)), "cwd": str(cwd), "exit": None}
        if check:
            record["check"] = check
        if extra_env:
            record["env"] = dict(extra_env)
        commands.append(record)
        try:
            started = time.monotonic()
            with (output / f"command-{index:02d}.log").open("w", encoding="utf-8") as log:
                result = subprocess.run(list(map(str, argv)), cwd=cwd, env={**env, **(extra_env or {})},
                                        stdout=log, stderr=subprocess.STDOUT)
            record["exit"] = result.returncode
            record["seconds"] = round(time.monotonic() - started, 1)
            # Echo pytest's summary line so counts are visible in the job log itself.
            lines = (output / f"command-{index:02d}.log").read_text(encoding="utf-8", errors="replace").splitlines()
            if "pytest" in record["argv"] and lines:
                print(f"[{index:02d}] exit {result.returncode}: {lines[-1].strip()}", flush=True)
            if result.returncode:
                raise RuntimeError(f"command {index} failed with exit {result.returncode}")
        finally:
            (output / "commands.json").write_text(json.dumps(commands, indent=2)+"\n", encoding="utf-8")

    with tempfile.TemporaryDirectory(prefix="openphysics-platform-") as directory:
        work = Path(directory).resolve()
        assert not work.is_relative_to(ROOT)
        sdists, wheels = output / "sdists", output / "wheels"
        sdists.mkdir()
        wheels.mkdir()
        expected = {}
        wheel_owners = {}
        manifest = {"packages": {}, "files": {}, "scope": "eight installed packages; no external Gmsh execution"}
        for package, module in PACKAGES.items():
            source = ROOT / "packages" / package
            project = tomllib.loads((source / "pyproject.toml").read_text(encoding="utf-8"))["project"]
            before_wheels = set(wheels.glob("*.whl"))
            run(sys.executable, "-I", "-X", "utf8", "-m", "build", "--sdist",
                "--no-isolation", "--outdir", sdists, source, cwd=work)
            archives = [p for p in sdists.glob("*.tar.gz") if p not in expected]
            assert len(archives) == 1
            archive_path = archives[0]
            expected[archive_path] = digest(archive_path.read_bytes())
            with tarfile.open(archive_path) as archive:
                members = archive.getmembers()
                prefixes = {p.name.split("/")[0] for p in members}
                assert len(prefixes) == 1
                prefix = prefixes.pop()
                metadata = BytesParser().parsebytes(archive.extractfile(prefix + "/PKG-INFO").read())
                assert canonicalize_name(metadata["Name"]) == canonicalize_name(project["name"])
                assert metadata["Version"] == project["version"]
                for member in members:
                    assert not member.issym() and not member.islnk()
                # Code lives in src/<module>/ in the sdist and in <module>/ in the wheel.
                for path in sorted((source / "src" / module).rglob("*")):
                    if (not path.is_file() or "__pycache__" in path.parts or path.suffix == ".pyc"
                            or BUILT_IN_PLACE.search(path.name)):
                        continue
                    relative = path.relative_to(source / "src").as_posix()
                    data = path.read_bytes()
                    member = archive.getmember(prefix + "/src/" + relative)
                    assert archive.extractfile(member).read() == data, relative
                    manifest["files"][relative] = digest(data)
                extraction = work / package
                extraction.mkdir()
                archive.extractall(extraction, filter="data")
            run(sys.executable, "-I", "-X", "utf8", "-m", "build", "--wheel",
                "--no-isolation", "--outdir", wheels, extraction / prefix, cwd=work)
            created = set(wheels.glob("*.whl")) - before_wheels
            assert len(created) == 1, package
            wheel_path = created.pop()
            wheel_name, wheel_version, _, _ = parse_wheel_filename(wheel_path.name)
            assert wheel_name == canonicalize_name(project["name"])
            assert str(wheel_version) == project["version"]
            with zipfile.ZipFile(wheel_path) as wheel_archive:
                metadata_names = [n for n in wheel_archive.namelist() if n.endswith(".dist-info/METADATA")]
                assert len(metadata_names) == 1, wheel_path.name
                metadata = BytesParser().parsebytes(wheel_archive.read(metadata_names[0]))
                assert canonicalize_name(metadata["Name"]) == wheel_name
                assert metadata["Version"] == project["version"]
            wheel_owners[wheel_path.name] = module
            manifest["packages"][module] = package
        wheel_files = sorted(wheels.glob("*.whl"))
        assert len(wheel_files) == len(PACKAGES) == 8
        wheel_entries = {}
        for wheel in wheel_files:
            with zipfile.ZipFile(wheel) as archive:
                names = archive.namelist()
                assert any(n.endswith("/LICENSE") for n in names), wheel.name
                assert any(n.endswith("/NOTICE") for n in names), wheel.name
                for relative in manifest["files"]:
                    if relative in names:
                        assert relative.split("/")[0] == wheel_owners[wheel.name], relative
                        data = archive.read(relative)
                        assert digest(data) == manifest["files"][relative], relative
                        assert relative not in wheel_entries, relative
                        wheel_entries[relative] = digest(data)
        assert wheel_entries == manifest["files"], "missing package code or bundled asset in wheel"
        (output / "package-byte-manifest.json").write_text(json.dumps(manifest, indent=2)+"\n", encoding="utf-8")
        (output / "SHA256SUMS").write_text("".join(
            digest(p.read_bytes())+"  "+p.relative_to(output).as_posix()+"\n"
            for p in [*sorted(sdists.glob("*.tar.gz")), *wheel_files]), encoding="utf-8")

        venv.EnvBuilder(with_pip=True).create(work / "venv")
        python = work / "venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
        # Exact existing validation pins, without the Linux-only external Gmsh
        # executable/keyring stack. No new runtime dependency is introduced.
        pins = ROOT / "tools" / "requirements-py312-windows-thermal.txt"
        run(python, "-I", "-X", "utf8", "-m", "pip", "install", "-r", pins,
            "-r", ROOT / "tools" / "requirements-py312-studio.txt", cwd=work)
        run(python, "-I", "-X", "utf8", "-m", "pip", "install", "--no-index", "--no-deps",
            *wheel_files, cwd=work)
        run(python, "-I", "-m", "pip", "check", cwd=work)
        run(python, "-I", "-m", "pip", "freeze", "--all", cwd=work)
        # Installed environment on this OS against the reviewed license inventory.
        run(sys.executable, "-I", "-X", "utf8", ROOT / "tools" / "check_licenses.py", "--python", python,
            "--report", output / "licenses-installed.json", cwd=work)
        tests = work / "tests"
        tests.mkdir()
        copies = {
            ROOT / "tools" / "wheel_consumers" / "test_transient_thermomechanical_wheel.py": tests / "test_transient_thermomechanical_wheel.py",
            ROOT / "tools" / "wheel_consumers" / "test_platform_install.py": tests / "test_platform_install.py",
            ROOT / "tools" / "wheel_consumers" / "test_electric_joule_wheel.py": tests / "test_electric_joule_wheel.py",
            ROOT / "tools" / "wheel_consumers" / "test_mechanics_wheel.py": tests / "test_mechanics_wheel.py",
            ROOT / "tools" / "wheel_consumers" / "test_thermal_simcase_wheel.py": tests / "test_thermal_simcase_wheel.py",
            ROOT / "tools" / "wheel_consumers" / "test_cavity_wheel.py": tests / "test_cavity_wheel.py",
            ROOT / "tools" / "wheel_consumers" / "test_sipi_wheel.py": tests / "test_sipi_wheel.py",
            ROOT / "tools" / "wheel_consumers" / "test_vector_modes_wheel.py": tests / "test_vector_modes_wheel.py",
            ROOT / "tests/simcase/test_simcase.py": tests / "original_scalar.py",
            ROOT / "tests/simcase/test_export_regions.py": tests / "test_export_regions.py",
            ROOT / "tests/gmshio/test_msh.py": tests / "test_msh.py",
            # .geo/.msh text as UTF-8 under a non-UTF-8 locale: on Windows a child Python with
            # -X utf8=0 runs in the runner's code page (cp1252); the Gmsh cases skip here
            ROOT / "tests/gmshio/test_gmshio_file_encoding.py": tests / "test_gmshio_file_encoding.py",
            # which Gmsh gmshio starts (GMSH_EXECUTABLE, PATH, the wheel by this interpreter);
            # the cases that need the gmsh wheel skip here and run in installed-gmsh
            ROOT / "tests/gmshio/test_gmshio_find_gmsh.py": tests / "test_gmshio_find_gmsh.py",
            ROOT / "tests/meshloom/test_kernel.py": tests / "test_meshloom_kernel.py",
            # the exact facet triangulation and PLC checks, on every platform's wheel
            ROOT / "tests/meshloom/test_facet.py": tests / "test_meshloom_facet.py",
            ROOT / "tests/meshloom/test_plc.py": tests / "test_meshloom_plc.py",
            # exact predicates on points stored on segments (interval filter, big integers)
            ROOT / "tests/meshloom/test_mixed.py": tests / "test_meshloom_mixed.py",
            ROOT / "tests/meshloom/test_recovery.py": tests / "test_meshloom_recovery.py",
            # the C10 adversarial inputs meshed and checked (V1-V4) on every platform
            ROOT / "tests/meshloom/test_adversarial.py": tests / "test_meshloom_adversarial.py",
            # the helper the child-process tests (fuzz, refine, thin gaps) import to start their
            # children on the tested meshloom and to name both kernels when they differ
            ROOT / "tests/meshloom/child_kernel.py": tests / "child_kernel.py",
            ROOT / "tests/meshloom/test_fuzz.py": tests / "test_meshloom_fuzz.py",
            # repair of what rounding inverts, checked against V1-V4 (same inputs everywhere)
            ROOT / "tests/meshloom/test_repair.py": tests / "test_meshloom_repair.py",
            ROOT / "tests/meshloom/test_regions.py": tests / "test_meshloom_regions.py",
            ROOT / "tests/meshloom/test_refine.py": tests / "test_meshloom_refine.py",
            ROOT / "tests/meshloom/test_generate3d.py": tests / "test_meshloom_generate3d.py",
            # curved primitives: V5 decided exactly and the locked facets, on every platform's wheel
            ROOT / "tests/meshloom/test_builder.py": tests / "test_meshloom_builder.py",
            # a graded size with sizes per region (h_field); its cap check reads the thin strip
            ROOT / "tests/meshloom/geometry_defect_cases.py": tests / "geometry_defect_cases.py",
            ROOT / "tests/meshloom/test_h_field.py": tests / "test_meshloom_h_field.py",
            # the faces of each input facet (facet_faces), interior facets included
            ROOT / "tests/meshloom/test_facet_faces.py": tests / "test_meshloom_facet_faces.py",
            # thin gaps between facets: refused at once, close inputs still mesh
            ROOT / "tests/meshloom/thin_gap_cases.py": tests / "thin_gap_cases.py",
            ROOT / "tests/meshloom/test_thin_gap.py": tests / "test_meshloom_thin_gap.py",
            # Save/I-O robustness consumers (see the module docstring).
            ROOT / "tests/simcase/test_thermal.py": tests / "test_shipped_thermal_io.py",
            # galerkin's factor on SciPy's LAPACK and BLAS, and whether each platform's BLAS lets its threads be set
            ROOT / "tests/galerkin/test_core_cholesky.py": tests / "test_core_cholesky.py",
            ROOT / "tests/simcase/test_transient_headless_windows.py":
                tests / "test_transient_headless_windows.py",
            ROOT / "tests/simcase/test_steady_boundary_platform.py":
                tests / "test_steady_boundary_platform.py",
            # the Studio 3D mesh job: a spawn child that Cancel terminates, and its temporary
            # directory removed, on every platform (W8 itself runs on Linux in main-only.yml);
            # driven without HTTP, since the Studio pins have no httpx for TestClient
            ROOT / "tests/simcase/test_studio_mesh3d_process.py": tests / "test_studio_mesh3d_process.py",
            # and the 3D heat run's mesh step: Cancel ends that child too (W8-run is Linux-only)
            ROOT / "tests/simcase/test_studio_heat3d_process.py": tests / "test_studio_heat3d_process.py",
            ROOT / "tests/simcase/model3d_fixtures.py": tests / "model3d_fixtures.py"}
        for source, destination in copies.items():
            shutil.copy2(source, destination)
        shutil.copytree(ROOT / "tests/gmshio/data", tests / "data")
        (work / "examples").mkdir()
        for name in ("thermal_slab.json", "thermal_mixed.json"):
            shutil.copy2(ROOT / "examples/simcase" / name, work / "examples" / name)
        # These consumers and fixtures come from this exact checkout, not from
        # the rebuilt package archives. Record every copied byte explicitly.
        copied = {p.relative_to(work).as_posix(): digest(p.read_bytes())
                  for directory in (tests, work / "examples")
                  for p in sorted(directory.rglob("*")) if p.is_file()}
        (output / "consumer-test-hashes.json").write_text(json.dumps({
            "source": "checkout test/fixture copies", "files": copied,
        }, indent=2)+"\n", encoding="utf-8")
        env["OPENPHYSICS_INSTALL_MANIFEST"] = str(output / "package-byte-manifest.json")
        env["OPENPHYSICS_INSTALL_REPORT"] = str(output / "installed-origins.json")
        # The consumer runs before installed-gmsh; it records the run's scope, not its own moment.
        env["OPENPHYSICS_EXTERNAL_GMSH"] = external_gmsh(args.gmsh)
        run(python, "-I", "-X", "utf8", tests / "test_platform_install.py", cwd=work)
        for name, argv, cwd in check_commands(python, tests, output, work):
            if name in SHARDS[args.shard]:
                run(*argv, cwd=cwd, check=name)
        if args.gmsh:
            installed_gmsh(run, python, tests, output, work)


#: gmshio's test files that run Gmsh, copied for installed-gmsh: (checkout path, copy name)
GMSH_TESTS = (("tests/gmshio/test_gmshio_find_gmsh.py", "test_gmshio_find_gmsh.py"),
              ("tests/gmshio/test_gmshio_file_encoding.py", "test_gmshio_file_encoding.py"),
              ("tests/gmshio/test_generate.py", "test_gmshio_generate.py"),
              ("tests/gmshio/test_gmshio_names.py", "test_gmshio_names.py"))


def gmsh_pin():
    """The gmsh requirement of the Linux validation pins, e.g. ``gmsh==4.15.2``."""
    text = (ROOT / "tools" / "requirements-py312-linux.txt").read_text(encoding="utf-8")
    pins = [line.split("#")[0].strip() for line in text.splitlines()
            if re.match(r"gmsh\s*==", line)]
    assert len(pins) == 1, pins
    return pins[0]


def installed_gmsh(run, python, tests, output, work):
    """Install the pinned gmsh wheel last and run gmshio's Gmsh cases with it.

    The environment's Scripts/bin folder is not on PATH, so gmshio finds the wheel through
    this interpreter, the case that failed before gmsh_command. %TEMP% (TEMP, TMP, TMPDIR)
    and pytest's folders are under a name that is not ASCII, as for a Korean user name
    (except on Linux, see below).
    """
    run(python, "-I", "-X", "utf8", "-m", "pip", "install", gmsh_pin(), cwd=work, check="installed-gmsh")
    run(python, "-I", "-m", "pip", "check", cwd=work, check="installed-gmsh")
    run(sys.executable, "-I", "-X", "utf8", ROOT / "tools" / "check_licenses.py", "--python", python,
        "--report", output / "licenses-installed-gmsh.json", cwd=work, check="installed-gmsh")
    copies = []
    for source, name in GMSH_TESTS:
        destination = tests / name
        if not destination.exists():
            shutil.copy2(ROOT / source, destination)
        assert digest(destination.read_bytes()) == digest((ROOT / source).read_bytes()), name
        copies.append(destination)
    # Not on Linux: there test_gmshio_file_encoding's children run under LC_ALL=C, whose
    # filesystem encoding is ASCII. Windows and macOS encode file names as UTF-16 and UTF-8
    # whatever the locale.
    temp = work / ("user" if sys.platform.startswith("linux") else "사용자 é") / "Temp"
    temp.mkdir(parents=True)
    junit = output / "installed-gmsh-tests.xml"
    run(python, "-I", "-X", "utf8", "-m", "pytest", "-q", "-ra", "--confcutdir", tests,
        "--basetemp", temp / "pytest", "--junitxml=" + str(junit), *copies, cwd=work,
        check="installed-gmsh", extra_env={"TEMP": str(temp), "TMP": str(temp), "TMPDIR": str(temp)})
    import xml.etree.ElementTree as ElementTree
    cases = ElementTree.parse(junit).getroot().iter("testcase")
    skipped = sorted({case.get("name").split("[")[0] for case in cases if case.find("skipped") is not None})
    assert not skipped, f"installed-gmsh skipped Gmsh cases: {skipped}"

def check_commands(python, tests, output, work):
    """The checks run after the shared setup, in order: (name, argv, cwd) for each command.

    Every shard builds, installs and audits the same wheels first; this list is what the
    shards divide (SHARDS). The argv are the same whichever shard runs them.
    """
    commands = [
        ("installed-consumers", (
            python, "-I", "-X", "utf8", "-m", "pytest", "-q", "-ra",
            "--confcutdir", tests, "--basetemp", output / "consumer-files",
            "--junitxml=" + str(output / "installed-tests.xml"),
            # The cavity consumer's Studio rejection check stays in check_distributions.py
            # (Linux); this script's Studio coverage is the workspace browser check below.
            # The mesh process file's docs check reads docs/packages/simcase/geometry_engine3d.md
            # (EN and KO) beside the checkout's tests/, which this flat copy does not have: it is
            # a check of the checkout's pages, not of the installed packages, and the source suite
            # and the installed-tests parts (run_installed_tests.py copies docs/) run it.
            # Keywords, not node ids: node ids depend on pytest's rootdir choice.
            "-k", "not test_installed_studio_explicitly_rejects_3d and "
                  "not test_the_meshing_time_docs_state_what_the_slow_patch_test_holds",
            tests / "test_thermal_simcase_wheel.py",
            tests / "test_electric_joule_wheel.py",
            tests / "test_mechanics_wheel.py",
            tests / "test_transient_thermomechanical_wheel.py",
            tests / "test_cavity_wheel.py",
            tests / "test_sipi_wheel.py",
            tests / "test_vector_modes_wheel.py",
            tests / "test_msh.py",
            tests / "test_gmshio_file_encoding.py",
            tests / "test_gmshio_find_gmsh.py",
            tests / "test_meshloom_kernel.py",
            tests / "test_meshloom_facet.py",
            tests / "test_meshloom_plc.py",
            tests / "test_meshloom_mixed.py",
            tests / "test_meshloom_recovery.py",
            tests / "test_meshloom_adversarial.py",
            tests / "test_meshloom_fuzz.py",
            tests / "test_meshloom_repair.py",
            tests / "test_meshloom_regions.py",
            tests / "test_meshloom_refine.py",
            tests / "test_meshloom_generate3d.py",
            tests / "test_export_regions.py",
            tests / "test_core_cholesky.py",
            tests / "test_studio_mesh3d_process.py",
            tests / "test_studio_heat3d_process.py",
            str(tests / "original_scalar.py")+"::test_slab_te_matches_refsol_through_the_whole_chain"),
         work)]
    # Installed save/I-O robustness: every transient and steady-boundary platform
    # consumer, plus the save-ownership subset of the shipped thermal tests.
    io_selection = ("not test_shipped_thermal_io or partial_failure_safe_cleanup or "
                    "simultaneous_writers_preserve_winner or existing_target_unchanged or "
                    "fields_disabled_cli_and_expected_errors or cli_nonfinite_summary_exit1")
    commands.append(("installed-io", (
        python, "-I", "-X", "utf8", "-m", "pytest", "-q", "-ra", "--confcutdir", tests,
        "-k", io_selection, "--junitxml=" + str(output / "installed-io-tests.xml"),
        tests / "test_shipped_thermal_io.py", tests / "test_transient_headless_windows.py",
        tests / "test_steady_boundary_platform.py"), work))
    # Target protection from the same consumer files with the checkout's root
    # conftest selecting this exact source for API imports; the CLI subprocesses
    # stay isolated and use the installed wheels built from the same checkout.
    for name, selection, test_file in (
            ("source-target", "api_and_cli_preserve_existing_target",
             ROOT / "tools" / "wheel_consumers" / "test_thermal_simcase_wheel.py"),
            ("steady-boundary-source-target", "test_boundary_api_and_cli_preserve_existing_target",
             ROOT / "tests" / "simcase" / "test_steady_boundary_platform.py")):
        commands.append((name, (
            python, "-I", "-X", "utf8", "-m", "pytest", "-q", "-ra", "--confcutdir", ROOT,
            "-k", selection, "--junitxml=" + str(output / f"{name}-tests.xml"), test_file), ROOT))
    # The installed Studio workspace in a real browser on this OS (see the docstring).
    # It fails rather than skips when no preinstalled Chrome or Edge is found.
    # The multiphysics model (heat -> optical modes) in the same browser: its coupled n_eff
    # must equal the installed engine's run of the same document exactly.
    # Multiphysics session files (version 8): saved, opened and saved again byte for byte,
    # every array equal to the server's reply, recovery, the 16 MiB limit and the refusals.
    # Project files (P3): both models of a tab in one file, saved, then opened after a server
    # restart in a new browser profile with the same values and no run started.
    for suite, name in (("session", "studio-workspace-browser"),
                        ("optical-contexts", "studio-optical-contexts-browser")):
        commands.append((name, ("node", ROOT / "tools/studio_browser/studio_workspace_browser.mjs",
                                "--python", python, "--output", output / name, "--suite", suite), work))
    for name, script in (("studio-multiphysics-browser", "studio_multiphysics_browser.mjs"),
                         ("studio-multiphysics-session-browser", "studio_multiphysics_session_browser.mjs"),
                         ("studio-project-browser", "studio_project_browser.mjs")):
        commands.append((name, ("node", ROOT / "tools" / "studio_browser" / script,
                                "--python", python, "--output", output / name), work))
    assert tuple(name for name, _, _ in commands) == CHECKS
    return commands


if __name__ == "__main__":
    main()
