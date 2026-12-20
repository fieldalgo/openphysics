# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Sort the errors of a check_licenses run into known-pending and new ones, as Markdown.

    python tools/license_report_summary.py STDERR_FILE --status N >> "$GITHUB_STEP_SUMMARY"

Used by the report-only license step of the Platform tests (macOS and Windows), which audits the
validation environment there. The native files that the pinned array libraries and pandas bundle on
macOS and Windows (torch, jaxlib, ml-dtypes, pandas) have not been reviewed off Linux; that review is
pending a decision, so their native-file errors are listed as "known, not reviewed off Linux (pending
decision)". Every other error is "new". Only native-file errors of those distributions are known: any
other error of theirs (a missing entry, a license mismatch) is new.

Prints the Markdown summary and exits 1 when there is a new error, else 0. ``--status`` is the exit
status of check_licenses itself, reported in the summary.
"""

import argparse
from pathlib import Path
import sys

PREFIX = "LICENSE CHECK FAILED:"
#: distributions whose bundled native files are not reviewed for macOS and Windows (pending decision)
PENDING = ("torch", "jaxlib", "ml-dtypes", "pandas")
#: the check_licenses messages about bundled native files
NATIVE = ("unrecorded bundled native library", "but is installed on")
PENDING_LABEL = "known, not reviewed off Linux (pending decision)"


def errors(text):
    """The error messages of a check_licenses stderr text, in order."""
    return [line[len(PREFIX):].strip() for line in text.splitlines() if line.startswith(PREFIX)]


def is_pending(message):
    name = message.split(" ", 1)[0]
    return name in PENDING and any(marker in message for marker in NATIVE)


def summary(messages, status):
    """(Markdown text, number of new errors)."""
    pending = [m for m in messages if is_pending(m)]
    new = [m for m in messages if not is_pending(m)]
    lines = ["### License check of this environment (report only)", "",
             f"check_licenses exit status {status}: {len(new)} new, {len(pending)} {PENDING_LABEL}.", ""]
    if new:
        lines += ["New errors:", ""] + [f"- {m}" for m in new] + [""]
    if pending:
        counts = {}
        for m in pending:
            counts[m.split(" ", 1)[0]] = counts.get(m.split(" ", 1)[0], 0) + 1
        lines += [f"Known, not reviewed off Linux (pending decision): "
                  + ", ".join(f"{name} {n}" for name, n in sorted(counts.items())), ""]
        lines += ["<details><summary>The known errors</summary>", ""] + [f"- {m}" for m in pending]
        lines += ["", "</details>", ""]
    return "\n".join(lines), len(new)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("stderr", type=Path, help="the standard error of tools/check_licenses.py")
    parser.add_argument("--status", type=int, required=True, help="the exit status of tools/check_licenses.py")
    args = parser.parse_args(argv)
    text, new = summary(errors(args.stderr.read_text(encoding="utf-8")), args.status)
    sys.stdout.write(text + "\n")
    return 1 if new else 0


if __name__ == "__main__":
    sys.exit(main())
