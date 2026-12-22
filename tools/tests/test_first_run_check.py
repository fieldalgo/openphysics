# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The first-run check catches what it must: changed output, a renamed Studio label, a Korean block
that differs, a command that fails with the right output, an untagged block; and it stops Studio.
No network and no install: the page's commands are not run here (CI's first-run job does that)."""

from __future__ import annotations

import importlib.resources
import re
import shutil
import socket
import subprocess
import sys
import time
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import first_run_check as frc  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
STUDIO_HTML = importlib.resources.files("simcase") / "studio" / "static" / "index.html"


def blocks():
    found, problems = frc.parse(frc.PAGE)
    assert problems == []
    return found


def by_id(found, block_id):
    return next(b for b in found if b.id == block_id)


def page_output(found):
    """The stdout a correct run would give: each command block's expected output between markers."""
    out = []
    for command in ("install-posix", "run", "compare"):
        out.append(frc.MARK.format("begin", command))
        expected = next((b.text for b in found if b.id == command + "-output"), "")
        if command == "run":
            out.append("geometry ... (lines before the tail are not compared)")
        if expected:
            out.append(expected)
        out.append(frc.MARK.format("end", command))
    return "\n".join(out) + "\n"


def test_the_pages_pass():
    assert frc.check_pages() == []


def test_a_correct_run_passes_and_round_off_is_admitted():
    found = blocks()
    stdout = page_output(found).replace("3.40882877481e-12", "5.1e-12").replace("1.86618299e-11", "-2.3e-11")
    assert frc.evaluate(found, "linux", 0, stdout) == []


@pytest.mark.parametrize("block_id, old, new", [
    ("run-output", "280 K to 315 K", "280 K to 316 K"),
    ("compare-output", "-1.45833333e+04", "-1.45833343e+04"),
])
def test_f1_a_changed_digit_in_an_expected_output_is_caught(block_id, old, new):
    found = blocks()
    stdout = page_output(found)
    changed = [frc.Block(b.id, b.systems, b.info, b.text.replace(old, new), b.line) if b.id == block_id else b
               for b in found]
    assert old in by_id(found, block_id).text
    problems = frc.evaluate(changed, "linux", 0, stdout)
    assert len(problems) == 1 and problems[0].startswith(block_id + ": line"), problems


def bold_labels(text):
    start, stop = text.index("\n## 3."), text.index("\n## ", text.index("\n## 4.") + 1)
    steps = re.sub(r"```.*?```", "", re.sub(r"<!--.*?-->", "", text[start:stop], flags=re.S), flags=re.S)
    return re.findall(r"\*\*([^*]+)\*\*", steps)


def test_f2_every_studio_label_of_the_page_is_in_the_shipped_studio_page_and_a_renamed_one_is_not():
    html = STUDIO_HTML.read_text(encoding="utf-8")
    labels = bold_labels(frc.PAGE.read_text(encoding="utf-8"))
    assert {"Open…", "Validate", "Run", "Results", "JSON", "Apply JSON", "Download JSON"} <= set(labels)
    texts = {t.strip() for t in re.findall(r">([^<>]+)<", html)}
    assert [label for label in labels if label not in texts] == []
    assert "Open file…" not in texts   # the browser check (B1) fails on a renamed label; see the results


def test_f3_a_korean_block_that_differs_is_caught(tmp_path):
    ko = tmp_path / "ko.md"
    text = frc.PAGE_KO.read_text(encoding="utf-8")
    ko.write_text(text.replace("closed form qx", "닫힌 형태 qx", 1), encoding="utf-8")
    problems = frc.check_pages(frc.PAGE, ko)
    assert len(problems) == 1 and "differs from the English block" in problems[0], problems


def test_f4_a_command_that_exits_non_zero_with_the_right_output_is_caught(tmp_path):
    """Run in the shell the page uses on this system: Windows PowerShell on Windows, bash elsewhere."""
    found = blocks()
    expected = by_id(found, "run-output").text
    if sys.platform == "win32":
        system, install, info = "windows", "install-windows", "powershell"
        lines = ["Write-Output '" + line.replace("'", "''") + "'" for line in expected.split("\n")]
        nothing, fails = "Write-Output ''", "cmd /c exit 1"
        script = tmp_path / "page.ps1"
        argv = ["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", str(script)]
    else:
        system, install, info = "linux", "install-posix", "bash"
        lines = [f"printf '%s\\n' {shlex_quote(line)}" for line in expected.split("\n")]
        nothing, fails = "true", "false"
        script = tmp_path / "page.sh"
        argv = ["bash", str(script)]
    fake = [frc.Block(install, (system,), info, nothing, 1),
            frc.Block("run", (system,), info, "\n".join(lines + [fails]), 2),
            frc.Block("run-output", (), "text", expected, 3)]
    script.write_text(frc.script(fake, system, "unused"), encoding="utf-8-sig" if system == "windows" else "utf-8",
                      newline="\n")
    result = subprocess.run(argv, capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert expected in result.stdout and result.returncode != 0, (result.stdout, result.stderr)
    problems = frc.evaluate(fake, system, result.returncode, result.stdout)
    assert problems[0] == "the page's commands exited with 1 in block run; see stderr.txt"


def shlex_quote(text):
    import shlex
    return shlex.quote(text)


def test_f4_windows_scripts_check_every_command(tmp_path):
    found = blocks()
    text = frc.script(found, "windows", "C:/src")
    install = by_id(found, "install-windows").text.split("\n")
    for line in install:
        line = line.replace(frc.CLONE_URL, "C:/src")
        index = text.split("\n").index(line)
        assert text.split("\n")[index + 1].startswith("if (-not $?)"), line
    assert frc.CLONE_URL not in text and "C:/src" in text


def test_f5_an_untagged_block_is_caught(tmp_path):
    page = tmp_path / "page.md"
    page.write_text(frc.PAGE.read_text(encoding="utf-8") + "\n```bash\npython -V\n```\n", encoding="utf-8")
    _, problems = frc.parse(page)
    assert len(problems) == 1 and "without a <!-- first-run: ... --> tag" in problems[0], problems


def test_f5_an_untagged_block_inside_a_list_item_is_caught(tmp_path):
    page = tmp_path / "page.md"
    page.write_text(frc.PAGE.read_text(encoding="utf-8") + "\n- an item:\n\n  ```text\n  a message\n  ```\n",
                    encoding="utf-8")
    _, problems = frc.parse(page)
    assert len(problems) == 1 and "without a <!-- first-run: ... --> tag" in problems[0], problems


def test_the_freeze_check_names_an_unpinned_package(tmp_path):
    pins = tmp_path / "pins.txt"
    pins.write_text("numpy==2.5.4\ncolorama==0.4.6 ; sys_platform == \"win32\"\n", encoding="utf-8")
    freeze = "numpy==2.5.4\ncolorama==0.4.6\nscipy==1.18.1\n-e git+https://x#egg=simcase\n"
    assert frc.unpinned(freeze, [pins]) == ["scipy==1.18.1 (pin: none)"]


def test_the_environment_drops_user_site_and_inherited_settings(tmp_path, monkeypatch):
    monkeypatch.setenv("PYTHONPATH", "/somewhere")
    monkeypatch.setenv("PIP_INDEX_URL", "https://example.invalid")
    monkeypatch.setenv("VIRTUAL_ENV", "/venv")
    env = frc.clean_environment(tmp_path, [Path("a.txt"), Path("b.txt")])
    assert "PYTHONPATH" not in env and "PIP_INDEX_URL" not in env and "VIRTUAL_ENV" not in env
    assert env["PYTHONNOUSERSITE"] == "1" and env["HOME"] == str(tmp_path)
    assert env["PIP_CONSTRAINT"] == "a.txt b.txt"


def free(port):
    with socket.socket() as s:
        s.settimeout(0.5)
        return s.connect_ex(("127.0.0.1", port)) != 0


@pytest.mark.skipif(sys.platform == "win32", reason="the POSIX process group; Windows uses taskkill /T in CI")
def test_studio_is_stopped_when_the_check_fails_midway(tmp_path, monkeypatch):
    if not free(frc.STUDIO_PORT):
        pytest.skip("port 8765 is in use on this machine")
    clone = tmp_path / "clone"
    (clone / ".venv" / "bin").mkdir(parents=True)
    (clone / ".venv" / "bin" / "activate").write_text("", encoding="utf-8")
    # a stand-in Studio: a shell whose child serves port 8765 and prints the page's line
    command = (f"bash -c \"echo 'simcase studio at http://127.0.0.1:8765/'; "
               f"{shutil.which('python3') or sys.executable} -m http.server 8765 --bind 127.0.0.1\"")
    fake = [frc.Block("studio", ("linux",), "bash", command, 1),
            frc.Block("studio-output", (), "text", "simcase studio at http://127.0.0.1:8765/", 2)]

    def interrupted(*args, **kwargs):
        raise KeyboardInterrupt("the check is stopped midway")

    monkeypatch.setattr(frc.subprocess, "run", interrupted)
    report = {}
    with pytest.raises(KeyboardInterrupt):
        frc.run_studio(fake, clone, {"PATH": "/usr/bin:/bin"}, "linux", tmp_path, report)
    assert report["studio_port_free_after_stop"] is True
    time.sleep(0.2)
    assert free(frc.STUDIO_PORT)
