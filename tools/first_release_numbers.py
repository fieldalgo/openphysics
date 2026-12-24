# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Count again the numbers that docs/first-release.md and its Korean page state.

The number of comparisons with measurements also stands in README.md and the two overview pages.

    python tools/first_release_numbers.py    # print each count; exit 1 if a page says another number

The counts change with almost every change that lands, so this is not one of ``tools/check_rules.py``'s
checks: run it in the version-change PR and correct the pages by hand (docs/development.md, "Publishing").

Importing the capability table needs the ``simcase[studio]`` extra (FastAPI).
"""

from __future__ import annotations

from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
ENGLISH = "docs/first-release.md"
KOREAN = "docs/locales/ko/pages/first-release.md"

# What is counted, then the sentence that states it in English and in Korean ({} is the number).
SENTENCES = {
    "capabilities": ("has {} entries", "에 {}개 항목이"),
    "capabilities with a JSON document": ("Of these, {} can be run from JSON", "이 가운데 {}개는 JSON"),
    "capabilities in Python only": ("the other {} from Python only", "나머지 {}개는 Python으로만"),
    "document types": ("of the {} document types", "문서 유형 {}개 가운데"),
    "document types Studio runs": ("runs {} of the", "가운데 {}개를 실행합니다"),
    "field: structures": ("| Structures | {} |", "| 구조 | {} |"),
    "field: electromagnetics": ("| Electromagnetics | {} |", "| 전자기 | {} |"),
    "field: fluids": ("| Fluids | {} |", "| 유체 | {} |"),
    "field: heat": ("| Heat | {} |", "| 열 | {} |"),
    "field: electric": ("| Electric conduction and Joule heating | {} |", "| 전기 전도와 줄 가열 | {} |"),
    "field: acoustics": ("| Acoustics | {} |", "| 음향 | {} |"),
    "field: the rest": ("| Piezoelectricity, chemistry, own equations | {} |",
                        "| 압전, 화학, 직접 쓰는 방정식 | {} |"),
    "guided examples": ("one of the {} [guided examples]", "[따라 하기 예제](getting-started/index.md) {}개"),
    "published problems": ("(packages/galerkin/verification_collection.md) lists {},", "문제 {}개가 있습니다"),
    "published problems with a script": ("You can run {} of them", "그중 {}개는 스크립트"),
    "cross-check test files": ("{} test files hold cross-checks", "테스트 파일 {}개가 교차 검증"),
    "comparisons with measurements": ("There are [{} cases]", "[{}건]"),
    "recorded items not met or not decidable": ("**[{} recorded items]", "**[기록된 항목 {}개]"),
}


# The same count stated on other pages: what is counted, the page, its sentence.
ELSEWHERE = tuple(("comparisons with measurements", name, sentence) for name, sentence in (
    ("README.md", "The exceptions are [{} comparisons with measurements]"),
    ("docs/overview.md", "The exceptions are [{} comparisons with measurements]"),
    ("docs/locales/ko/pages/overview.md", "예외는 [측정과 비교한 {}건]"),
))


def page(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8")


def section(text: str, start: str, end: str) -> str:
    """The text after the line ``start`` up to the next line that begins with ``end``."""
    return re.split(rf"^{re.escape(end)}", text.split(f"\n{start}\n", 1)[1], maxsplit=1, flags=re.M)[0]


def counts() -> dict[str, int]:
    sys.path.insert(0, str(ROOT / "tools"))
    import capability_table

    summary = re.search(r"\*\*(\d+) capabilities\*\*", page("README.md"))
    table = page("docs/capabilities.md").split(capability_table.BEGIN)[1].split(capability_table.END)[0]
    fields: dict[str, int] = {}
    name, json_rows, python_rows = None, 0, 0
    for line in table.splitlines():
        if heading := re.match(r"\| \*\*(.+?)\*\* \|", line):
            name = heading[1]
            fields[name] = 0
        elif name and line.startswith("| "):
            fields[name] += 1
            python_only = "| Python only |" in line
            python_rows += python_only
            json_rows += not python_only
    total = sum(fields.values())
    if summary is None or int(summary[1]) != total:
        raise SystemExit("README.md and docs/capabilities.md disagree; run python tools/capability_table.py --write")
    registered = set(capability_table.registered_types())
    collection = section(page("docs/packages/galerkin/verification_collection.md"), "## All problems by field", "## ")
    measured = section(page("docs/validation/index.md"), "## Comparisons with measurements", "## ")
    scripts = {path.name for path in (ROOT / "examples/galerkin").glob("verification_*.py")}
    return {
        "capabilities": total,
        "capabilities with a JSON document": json_rows,
        "capabilities in Python only": python_rows,
        "document types": len(registered),
        "document types Studio runs": len(registered & capability_table.studio_types()),
        "field: structures": fields.pop("Structures"),
        "field: electromagnetics": fields.pop("Electromagnetics"),
        "field: fluids": fields.pop("Fluids"),
        "field: heat": fields.pop("Heat"),
        "field: electric": fields.pop("Electric conduction and Joule heating"),
        "field: acoustics": fields.pop("Acoustics"),
        "field: the rest": sum(fields.values()),
        "guided examples": len(set(re.findall(r"[a-z0-9_]*tutorial[a-z0-9_]*\.md",
                                              page("docs/getting-started/index.md")))),
        "published problems": len(re.findall(r"^\| .*\[", collection, re.M)),
        "published problems with a script": len(scripts - {"verification_common.py"}),
        "cross-check test files": len(list(ROOT.glob("tests/*/test_crosscheck_*.py"))),
        "comparisons with measurements": len(re.findall(r"^\| .*\[", measured, re.M)),
        "recorded items not met or not decidable": page("docs/validation/registered-not-met.md").count("\n- **Item**"),
    }


def disagreements(numbers: dict[str, int]) -> list[str]:
    """One line for each sentence that is missing or states another number."""
    stated = [(what, name, sentence) for what, sentences in SENTENCES.items()
              for name, sentence in zip((ENGLISH, KOREAN), sentences)]
    errors = []
    for what, name, sentence in (*stated, *ELSEWHERE):
        before, after = (re.escape(part).replace(r"\ ", r"\s+") for part in sentence.split("{}"))  # it may wrap
        found = re.findall(rf"{before}(\d+){after}", page(name))
        if found != [str(numbers[what])]:
            errors.append(f"{name}: {what}: counted {numbers[what]}, the page says "
                          f"{', '.join(found) or 'nothing the tool finds'} ({sentence!r})")
    return errors


def main() -> int:
    numbers = counts()
    for what, number in numbers.items():
        print(f"{number:6d}  {what}")
    errors = disagreements(numbers)
    for error in errors:
        print(f"error: {error}", file=sys.stderr)
    return 1 if errors else 0


if __name__ == "__main__":
    raise SystemExit(main())
