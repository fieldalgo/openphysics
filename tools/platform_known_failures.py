# Copyright 2027 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Sort the failures of a Platform tests run into new ones and ones already recorded, as Markdown.

    python tools/platform_known_failures.py ARTIFACT_DIR >> "$GITHUB_STEP_SUMMARY"

ARTIFACT_DIR holds the run's artifacts as actions/download-artifact writes them: one directory
``platform-tests-<os>-<k>-of-8`` per part, with the part's JUnit file ``platform-tests-<k>.xml``.
The recorded list is the tables of docs/validation/platform-tests.md: a row names a test (a node id;
without a ``[...]`` parameter it covers every parameter of that test) and the platforms it is recorded
for. For each platform the summary gives "new failures n / already recorded m" with the names, the
recorded rows that passed in this run, and the parts with no JUnit file (cancelled, stopped at the
time limit or crashed), whose tests are not counted at all.

The list only sorts: a recorded failure is still a failure, and the test jobs stay failed. Exits 1
when there is a new failure or a part without a result, else 0.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass, field
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "docs" / "validation" / "platform-tests.md"
PARTS = 8
#: runner image name prefix -> the platform as the page names it
PLATFORMS = {"macos": "macOS", "windows": "Windows"}
PART_DIR = re.compile(r"^platform-tests-(?P<os>[a-z]+)-[\w.]+-(?P<part>\d+)-of-(?P<parts>\d+)$")
ROW = re.compile(r"^\|\s*`(?P<test>[^`]+)`\s*\|\s*(?P<platforms>[^|]+)\|")


def key(node: str) -> tuple[str, str]:
    """A node id (``path.py::name[param]``) or a JUnit id (``dotted.classname.name[param]``) as
    (dotted name without the parameter, the parameter or '')."""
    base, bracket, param = node.partition("[")
    base = base.replace(".py::", ".").replace("::", ".").replace("/", ".").replace("\\", ".")
    return base, param[:-1] if bracket else ""


@dataclass
class Recorded:
    test: str
    platforms: tuple[str, ...]

    def covers(self, failure: str, platform: str) -> bool:
        base, param = key(self.test)
        got_base, got_param = key(failure)
        return platform in self.platforms and base == got_base and (not param or param == got_param)


@dataclass
class Platform:
    name: str
    failed: list[str] = field(default_factory=list)
    passed: set[str] = field(default_factory=set)
    parts: set[int] = field(default_factory=set)


def recorded(page: Path = PAGE) -> list[Recorded]:
    """The rows of the page's tables: test and platforms."""
    rows = []
    for line in page.read_text(encoding="utf-8").splitlines():
        m = ROW.match(line)
        if m:
            platforms = tuple(p.strip() for p in m.group("platforms").split(","))
            rows.append(Recorded(m.group("test"), platforms))
    return rows


def junit(path: Path) -> tuple[list[str], set[str]]:
    """Failed (failure or error) and passed test ids of a JUnit file, as ``classname.name[param]``."""
    failed, passed = [], set()
    for case in ET.parse(path).getroot().iter("testcase"):
        name = f"{case.get('classname', '')}.{case.get('name', '')}"
        if case.find("failure") is not None or case.find("error") is not None:
            failed.append(name)
        elif case.find("skipped") is None:
            passed.add(name)
    return failed, passed


def collect(artifacts: Path) -> dict[str, Platform]:
    platforms = {name: Platform(name) for name in PLATFORMS.values()}
    for directory in sorted(p for p in artifacts.iterdir() if p.is_dir()):
        m = PART_DIR.match(directory.name)
        if not m or m.group("os") not in PLATFORMS:
            continue
        platform, part = platforms[PLATFORMS[m.group("os")]], int(m.group("part"))
        path = directory / f"platform-tests-{part}.xml"
        if not path.is_file():
            continue
        try:
            failed, passed = junit(path)
        except ET.ParseError:
            continue
        platform.parts.add(part)
        platform.failed += failed
        platform.passed |= passed
    return platforms


def summary(platforms: dict[str, Platform], rows: list[Recorded], parts: int = PARTS) -> tuple[str, bool]:
    """The Markdown summary and whether anything is new (a new failure or a part without a result)."""
    out, new_any = ["## Failures against the recorded list", "",
                    "Recorded in [macOS and Windows test results](docs/validation/platform-tests.md); "
                    "a recorded failure is still a failure.", ""], False
    for platform in platforms.values():
        new = [f for f in platform.failed if not any(r.covers(f, platform.name) for r in rows)]
        known = [f for f in platform.failed if f not in new]
        holding = [r.test for r in rows if platform.name in r.platforms
                   and not any(r.covers(f, platform.name) for f in platform.failed)
                   and any(r.covers(p, platform.name) for p in platform.passed)]
        missing = [k for k in range(1, parts + 1) if k not in platform.parts]
        new_any |= bool(new or missing)
        out += [f"### {platform.name}: new failures {len(new)} / already recorded {len(known)}", ""]
        out += [f"- new: `{f}`" for f in new] + [f"- already recorded: `{f}`" for f in known]
        out += [f"- recorded, passed in this run: `{t}`" for t in holding]
        if missing:
            out.append(f"- parts without a result (not counted): {', '.join(map(str, missing))} of {parts}")
        out.append("")
    return "\n".join(out), new_any


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("artifacts", type=Path, help="directory of the run's downloaded artifacts")
    parser.add_argument("--page", type=Path, default=PAGE, help="the page with the recorded list")
    args = parser.parse_args(argv)
    text, new = summary(collect(args.artifacts), recorded(args.page))
    print(text)
    return 1 if new else 0


if __name__ == "__main__":
    sys.exit(main())
