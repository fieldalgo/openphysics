# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write or check Studio's Korean sentences of the warning codes (``workspace-warning-words.mjs``) from physmat's registry.

``python tools/studio_warning_words.py --write`` after a warning code is added or reworded; ``--check`` exits 1 when the file differs.
"""
import sys

from simcase.studio.run_warnings import WORDS, words


def main(argv) -> int:
    if argv == ["--write"]:
        WORDS.write_text(words(), encoding="utf-8")
        return 0
    if argv == ["--check"]:
        if WORDS.read_text(encoding="utf-8") == words():
            return 0
        print(f"{WORDS.name} is out of date; run python tools/studio_warning_words.py --write")
        return 1
    print(__doc__)
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
