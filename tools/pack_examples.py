# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write simcase's package data of example documents from the files in examples/simcase.

The files are the originals. Those that are not also written as Python in ``simcase.examples`` go, one per line, into
``packages/simcase/src/simcase/example_documents.json``, so that ``python -m simcase example`` has them in an installed
package. Never edit that file by hand:

    python tools/pack_examples.py --write
    python tools/pack_examples.py --check        # exit 1 when a file changed since; tests/simcase runs it
"""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "examples" / "simcase"
PACKED = ROOT / "packages" / "simcase" / "src" / "simcase" / "example_documents.json"


def packed_text() -> str:
    """The text of the package file; key order and numbers are those of the originals."""
    sys.path.insert(0, str(ROOT / "packages" / "simcase" / "src"))
    from simcase.examples import EXAMPLES
    lines = []
    for path in sorted(SOURCE.glob("*.json")):
        if path.stem not in EXAMPLES:
            document = json.loads(path.read_text(encoding="utf-8"))
            lines.append(f"{json.dumps(path.stem)}: {json.dumps(document, ensure_ascii=False, separators=(',', ':'))}")
    return "{\n" + ",\n".join(lines) + "\n}\n"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    arguments = parser.parse_args(argv)
    text = packed_text()
    if arguments.write:
        PACKED.write_text(text, encoding="utf-8", newline="\n")
    elif not PACKED.exists() or PACKED.read_text(encoding="utf-8") != text:
        print(f"{PACKED.relative_to(ROOT)} differs from examples/simcase: run python tools/pack_examples.py --write")
        return 1
    print(f"{text.count(chr(10)) - 2} example documents, {len(text.encode('utf-8')):,} bytes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
