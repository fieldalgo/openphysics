"""The script that installs Ubuntu packages in CI, run with stand-ins for sudo, apt-get and dpkg-query."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parents[2] / ".github/actions/apt-packages/install.sh"
SUDO = '#!/bin/sh\nexec "$@"\n'
DPKG_QUERY = '#!/bin/sh\nfor package; do :; done\n[ -e "$STATE/$package" ] && echo installed\n'
#: "installs" the kept files whose apt call it is, then ends as APT_STATUS says
APT_GET = '''#!/bin/sh
echo call >> "$STATE/calls"
for file; do case $file in *.deb) [ -n "$APT_INSTALLS" ] && : > "$STATE/$(basename "$file" .deb)";; esac; done
exit "$APT_STATUS"
'''

pytestmark = pytest.mark.skipif(sys.platform != "linux", reason="the script runs on Ubuntu only")


def run(tmp_path, installs, status):
    tools, state, kept = (tmp_path / name for name in ("tools", "state", "kept"))
    for folder in (tools, state, kept):
        folder.mkdir()
    for name, text in (("sudo", SUDO), ("dpkg-query", DPKG_QUERY), ("apt-get", APT_GET)):
        (tools / name).write_text(text)
        (tools / name).chmod(0o755)
    (kept / "libone.deb").touch()
    done = subprocess.run(["bash", str(SCRIPT), str(kept), "libone"], capture_output=True, text=True, timeout=60,
                          env={**os.environ, "PATH": f"{tools}:{os.environ['PATH']}", "STATE": str(state),
                               "APT_INSTALLS": installs, "APT_STATUS": str(status)})
    return done, (state / "calls").read_text().count("call")


@pytest.mark.parametrize("status", [0, 124])
def test_packages_that_are_installed_count_even_if_apt_was_stopped(tmp_path, status):
    done, calls = run(tmp_path, "yes", status)
    assert done.returncode == 0 and calls == 1


def test_a_missing_package_is_still_a_failure_and_is_named(tmp_path):
    done, calls = run(tmp_path, "", 0)
    assert done.returncode == 1 and calls > 1
    assert "still missing: libone" in done.stdout
