"""The script that installs Ubuntu packages in CI, run with stand-ins for sudo, apt-get and dpkg-query."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parents[2] / ".github/actions/apt-packages/install.sh"
SUDO = '#!/bin/sh\nexec "$@"\n'
DPKG_QUERY = '#!/bin/sh\nfor package; do :; done\n[ -e "$STATE/$package" ] && echo installed\n'
#: finishes what a stopped dpkg left unpacked
DPKG = '#!/bin/sh\nfor file in "$STATE"/*.unpacked; do [ -e "$file" ] && mv "$file" "${file%.unpacked}"; done\n:\n'
#: "downloads" ONLINE into the archives folder; otherwise "installs" the kept files whose apt call it is, then ends as APT_STATUS says
APT_GET = '''#!/bin/sh
echo call >> "$STATE/calls"
for word; do
  case $word in
    Dir::Cache::archives=*) for name in $ONLINE; do : > "${word#*=}/${name}_1.deb"; done;;
    *.deb) name=$(basename "$word"); [ -n "$APT_INSTALLS" ] && : > "$STATE/${name%%_*}$SUFFIX";;
  esac
done
exit "$APT_STATUS"
'''

pytestmark = pytest.mark.skipif(sys.platform != "linux", reason="the script runs on Ubuntu only")


def run(tmp_path, installs, status, packages=("libone",), online="", suffix=""):
    tools, state, kept = (tmp_path / name for name in ("tools", "state", "kept"))
    for folder in (tools, state, kept):
        folder.mkdir()
    for name, text in (("sudo", SUDO), ("dpkg-query", DPKG_QUERY), ("dpkg", DPKG), ("apt-get", APT_GET)):
        (tools / name).write_text(text)
        (tools / name).chmod(0o755)
    (kept / "libone_0.deb").touch()
    done = subprocess.run(["bash", str(SCRIPT), str(kept), *packages], capture_output=True, text=True, timeout=60,
                          env={**os.environ, "PATH": f"{tools}:{os.environ['PATH']}", "STATE": str(state),
                               "APT_INSTALLS": installs, "APT_STATUS": str(status), "ONLINE": online,
                               "SUFFIX": suffix})
    return done, (state / "calls").read_text().count("call")


@pytest.mark.parametrize("status", [0, 124])
def test_packages_that_are_installed_count_even_if_apt_was_stopped(tmp_path, status):
    done, calls = run(tmp_path, "yes", status)
    assert done.returncode == 0 and calls == 1


def test_a_missing_package_is_still_a_failure_and_is_named(tmp_path):
    done, calls = run(tmp_path, "", 0)
    assert done.returncode == 1 and calls > 1
    assert "still missing: libone" in done.stdout


def test_a_package_that_a_stopped_apt_left_unpacked_is_finished(tmp_path):
    done, calls = run(tmp_path, "yes", 124, suffix=".unpacked")
    assert done.returncode == 0 and calls == 1


def test_a_later_download_keeps_the_files_of_the_other_packages(tmp_path):
    """The folder goes into the cache: a new runner needs the file of every package."""
    done, _calls = run(tmp_path, "yes", 0, packages=("libone", "libtwo"), online="libtwo")
    assert done.returncode == 0
    assert sorted(p.name for p in (tmp_path / "kept").iterdir()) == ["libone_0.deb", "libtwo_1.deb"]
