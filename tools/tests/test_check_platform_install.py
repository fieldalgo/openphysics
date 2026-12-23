# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests for the shards of tools/check_platform_install.py and platform-install.yml.

CI runs each OS's installed-platform check in three jobs (workspace, optical contexts and
consumers). The shards must together run every check after the shared
setup exactly once, with the two workspace browser suites in separate jobs and each
job keeping its own artifact.
"""

import importlib.util
from pathlib import Path, PurePosixPath

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("check_platform_install",
                                               ROOT / "tools" / "check_platform_install.py")
cpi = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cpi)
WORKFLOW = ROOT / ".github" / "workflows" / "platform-install.yml"

# Installed checks after setup, with the installed Python /V/python, the work directory /W, the output
# /O and the checkout <ROOT>; the last item of each is its working directory.
EXPECTED = [
    [
        "/V/python", "-I", "-X", "utf8", "-m", "pytest", "-q", "-ra", "--confcutdir", "/W/tests",
        "--basetemp", "/O/consumer-files", "--junitxml=/O/installed-tests.xml", "-k",
        "not test_installed_studio_explicitly_rejects_3d and "
        "not test_the_meshing_time_docs_state_what_the_slow_patch_test_holds", "/W/tests/test_thermal_simcase_wheel.py",
        "/W/tests/test_electric_joule_wheel.py", "/W/tests/test_mechanics_wheel.py",
        "/W/tests/test_transient_thermomechanical_wheel.py", "/W/tests/test_cavity_wheel.py",
        "/W/tests/test_sipi_wheel.py", "/W/tests/test_vector_modes_wheel.py",
        "/W/tests/test_msh.py", "/W/tests/test_gmshio_file_encoding.py", "/W/tests/test_gmshio_find_gmsh.py",
        "/W/tests/test_meshloom_kernel.py",
        "/W/tests/test_meshloom_facet.py", "/W/tests/test_meshloom_plc.py",
        "/W/tests/test_meshloom_mixed.py", "/W/tests/test_meshloom_recovery.py",
        "/W/tests/test_meshloom_adversarial.py", "/W/tests/test_meshloom_fuzz.py",
        "/W/tests/test_meshloom_repair.py", "/W/tests/test_meshloom_regions.py",
        "/W/tests/test_meshloom_refine.py", "/W/tests/test_meshloom_generate3d.py",
        "/W/tests/test_export_regions.py", "/W/tests/test_studio_mesh3d_process.py",
        "/W/tests/test_studio_heat3d_process.py",
        "/W/tests/original_scalar.py::test_slab_te_matches_refsol_through_the_whole_chain", "@/W",
    ],
    [
        "/V/python", "-I", "-X", "utf8", "-m", "pytest", "-q", "-ra", "--confcutdir", "/W/tests",
        "-k",
        "not test_shipped_thermal_io or partial_failure_safe_cleanup or simultaneous_writers_preserve_winner or existing_target_unchanged or fields_disabled_cli_and_expected_errors or cli_nonfinite_summary_exit1",
        "--junitxml=/O/installed-io-tests.xml", "/W/tests/test_shipped_thermal_io.py",
        "/W/tests/test_transient_headless_windows.py", "/W/tests/test_steady_boundary_platform.py",
        "@/W",
    ],
    [
        "/V/python", "-I", "-X", "utf8", "-m", "pytest", "-q", "-ra", "--confcutdir", "<ROOT>",
        "-k", "api_and_cli_preserve_existing_target", "--junitxml=/O/source-target-tests.xml",
        "<ROOT>/tools/wheel_consumers/test_thermal_simcase_wheel.py", "@<ROOT>",
    ],
    [
        "/V/python", "-I", "-X", "utf8", "-m", "pytest", "-q", "-ra", "--confcutdir", "<ROOT>",
        "-k", "test_boundary_api_and_cli_preserve_existing_target",
        "--junitxml=/O/steady-boundary-source-target-tests.xml",
        "<ROOT>/tests/simcase/test_steady_boundary_platform.py", "@<ROOT>",
    ],
    [
        "node", "<ROOT>/tools/studio_browser/studio_workspace_browser.mjs", "--python", "/V/python",
        "--simcase", "installed", "--output", "/O/studio-workspace-browser", "--suite", "session", "@/W",
    ],
    [
        "node", "<ROOT>/tools/studio_browser/studio_workspace_browser.mjs", "--python", "/V/python",
        "--simcase", "installed", "--output", "/O/studio-optical-contexts-browser", "--suite", "optical-contexts", "@/W",
    ],
    [
        "node", "<ROOT>/tools/studio_browser/studio_multiphysics_browser.mjs", "--python",
        "/V/python", "--simcase", "installed", "--output", "/O/studio-multiphysics-browser", "@/W",
    ],
    [
        "node", "<ROOT>/tools/studio_browser/studio_multiphysics_session_browser.mjs", "--python",
        "/V/python", "--simcase", "installed", "--output", "/O/studio-multiphysics-session-browser", "@/W",
    ],
    [
        "node", "<ROOT>/tools/studio_browser/studio_project_browser.mjs", "--python", "/V/python",
        "--simcase", "installed", "--output", "/O/studio-project-browser", "@/W",
    ],
]


def rendered():
    commands = cpi.check_commands(PurePosixPath("/V/python"), PurePosixPath("/W/tests"),
                                  PurePosixPath("/O"), PurePosixPath("/W"))
    root = str(cpi.ROOT)
    return [(name, [str(a).replace(root, "<ROOT>").replace("\\", "/") for a in argv]
             + ["@" + str(cwd).replace(root, "<ROOT>").replace("\\", "/")])
            for name, argv, cwd in commands]


def test_commands_after_setup():
    assert [argv for _, argv in rendered()] == EXPECTED


def test_shards_divide_the_checks_exactly():
    assert [name for name, _ in rendered()] == list(cpi.CHECKS)
    assert len(set(cpi.CHECKS)) == len(cpi.CHECKS)
    parts = [cpi.SHARDS[s] for s in cpi.SHARDS if s != "all"]
    flat = [name for part in parts for name in part]
    assert len(flat) == len(set(flat)), "a check in two shards"
    assert set(flat) == set(cpi.CHECKS), "a check in no shard"
    assert tuple(cpi.SHARDS["all"]) == cpi.CHECKS
    for part in parts:
        assert part, "an empty shard"


def test_workflow_runs_every_shard_with_its_own_artifact():
    job = yaml.safe_load(WORKFLOW.read_text(encoding="utf-8"))["jobs"]["platform-install"]
    shards = job["strategy"]["matrix"]["shard"]
    assert sorted(shards) == sorted(s for s in cpi.SHARDS if s != "all")
    assert job["strategy"]["fail-fast"] is False
    steps = job["steps"]
    run = [s["run"] for s in steps if "check_platform_install.py" in s.get("run", "")]
    assert run == ["python -X utf8 tools/check_platform_install.py --shard ${{ matrix.shard }} "
                   "${{ (matrix.os != 'ubuntu-24.04' && matrix.shard == 'consumers') && '--gmsh' || '' }}"]
    # --gmsh on the consumers job of every OS but Linux, whose source jobs run Gmsh
    assert set(job["strategy"]["matrix"]["os"]) == {"ubuntu-24.04", "macos-15", "windows-2022"}
    assert "consumers" in shards
    upload = [s for s in steps if s.get("uses", "").startswith("actions/upload-artifact@")]
    assert len(upload) == 1
    name = upload[0]["with"]["name"]
    assert "${{ matrix.os }}" in name and "${{ matrix.shard }}" in name
    assert "${{ github.run_id }}" in name


@pytest.mark.parametrize("shard", ["", "Workspace", "studio"])
def test_unknown_shard_is_refused(shard, capsys):
    with pytest.raises(SystemExit):
        cpi.parse_args(["--shard", shard])


# -- installed-gmsh (--gmsh) -----------------------------------------------------

def test_gmsh_is_off_unless_asked():
    assert cpi.parse_args([]).gmsh is False
    assert cpi.parse_args(["--shard", "consumers", "--gmsh"]).gmsh is True


def test_both_reports_state_whether_the_run_executes_gmsh():
    # installed-origins.json said "not executed" also in the --gmsh job, where environment.json
    # said "executed last, by installed-gmsh"; the consumer now writes what the driver passes.
    assert cpi.external_gmsh(False) == "not executed"
    assert cpi.external_gmsh(True) == "executed last, by installed-gmsh"
    driver = (ROOT / "tools" / "check_platform_install.py").read_text(encoding="utf-8")
    assert 'env["OPENPHYSICS_EXTERNAL_GMSH"] = external_gmsh(args.gmsh)' in driver
    consumer = (ROOT / "tools" / "wheel_consumers" / "test_platform_install.py").read_text(encoding="utf-8")
    assert '"external_gmsh": os.environ["OPENPHYSICS_EXTERNAL_GMSH"]' in consumer
    assert "not executed" not in consumer


def test_gmsh_pin_is_the_linux_validation_pin():
    lines = (ROOT / "tools" / "requirements-py312-linux.txt").read_text(encoding="utf-8").splitlines()
    assert cpi.gmsh_pin() in lines
    assert cpi.gmsh_pin().startswith("gmsh==")


def test_gmsh_test_files_exist_with_distinct_names():
    for source, _ in cpi.GMSH_TESTS:
        assert (ROOT / source).is_file(), source
    names = [name for _, name in cpi.GMSH_TESTS]
    assert len(set(names)) == len(names)


def _junit(path, skipped):
    cases = "".join(f'<testcase classname="t" name="{name}">' + ("<skipped/>" if skip else "") + "</testcase>"
                    for name, skip in skipped)
    path.write_text(f'<testsuites><testsuite name="pytest">{cases}</testsuite></testsuites>', encoding="utf-8")


@pytest.mark.parametrize("skips, ok", [
    ([], True),
    (["test_the_wheel_command_passes_every_argument_unchanged"], False),
    (["test_the_wheel_runs_when_its_folder_is_not_on_path"], False),
    (["test_gmsh_copies_the_utf8_name_bytes_into_the_msh[windows-code-page]"], False),
])
def test_installed_gmsh_installs_last_audits_and_fails_on_a_skip(tmp_path, skips, ok):
    work, tests, output = tmp_path / "w", tmp_path / "w" / "tests", tmp_path / "o"
    tests.mkdir(parents=True)
    output.mkdir()
    calls = []

    def run(*argv, cwd, check=None, extra_env=None):
        calls.append(([str(a) for a in argv], check, extra_env))
        if "pytest" in [str(a) for a in argv]:
            _junit(output / "installed-gmsh-tests.xml",
                   [("test_a", False)] + [(name, True) for name in skips])

    if ok:
        cpi.installed_gmsh(run, Path("/V/python"), tests, output, work)
    else:
        with pytest.raises(AssertionError, match="installed-gmsh skipped Gmsh cases"):
            cpi.installed_gmsh(run, Path("/V/python"), tests, output, work)
    assert [c[1] for c in calls] == ["installed-gmsh"] * 4
    install, check, licenses, pytest_run = (c[0] for c in calls)
    assert install[-3:] == ["pip", "install", cpi.gmsh_pin()]
    assert check[-2:] == ["pip", "check"]
    assert licenses[4].endswith("check_licenses.py") and licenses[-1].endswith("licenses-installed-gmsh.json")
    assert pytest_run[:2] == [str(Path("/V/python")), "-I"]
    assert [Path(a).name for a in pytest_run[-len(cpi.GMSH_TESTS):]] == [n for _, n in cpi.GMSH_TESTS]
    env = calls[3][2]
    assert env["TEMP"] == env["TMP"] == env["TMPDIR"]
    temp = Path(env["TEMP"])
    assert temp.is_dir() and temp.is_relative_to(work)
    assert pytest_run[pytest_run.index("--basetemp") + 1] == str(temp / "pytest")
    import sys
    assert str(temp).isascii() == sys.platform.startswith("linux")
    for source, name in cpi.GMSH_TESTS:
        assert (tests / name).read_bytes() == (ROOT / source).read_bytes()
