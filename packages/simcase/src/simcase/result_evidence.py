# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""How far a result can be trusted, in one place: ``simcase evidence <result folder | document>``.

``evidence(source)`` gathers, as JSON data, what the document types of a saved result (or of a document that has not been
run) were validated against, the criteria recorded as not met or not decidable, the warnings of the run with those the user
accepted, the balances the result saved, and the pages to read. ``render_text`` writes it for a reader.

The checks and the unmet criteria are ``result_evidence.json``, which ``tools/result_evidence.py`` copies from the
documentation and CI compares with it. They describe the cases that were checked, never the user's problem: nothing here
judges a mesh, a ratio of materials or a shape, and no "passed" is counted. Nothing is solved or meshed, and nothing is
written. A type that has no data yet is said to have none."""

from __future__ import annotations

import json
import re
from functools import lru_cache
from importlib import resources
from itertools import groupby
from pathlib import Path

__all__ = ["EvidenceError", "evidence", "evidence_of_types", "render_text"]

SITE = "https://github.com/fieldalgo/openphysics/blob/main/"
LANGUAGES = ("en", "ko")
MULTIPHYSICS = "multiphysics-run-v1"
_FORCES = ("force_imbalance", "maximum_residual_force")
_HEAT = ("heat_rate_imbalance", "relative_conservation_residual")
_CURRENT = ("balance.current_imbalance", "balance.electric_power_imbalance")
#: type -> where its ``summary.json`` keeps the balances of the solve
BALANCES = {
    "electric.steady3d": _CURRENT,
    "thermal.steady3d": _HEAT,
    "joule.steady3d": (*_CURRENT, *(f"balance.{key}" for key in _HEAT)),
    "mechanics.thermoelastic3d": (*_HEAT, *_FORCES),
    "mechanics.elasticity3d": _FORCES,
}
#: the balance that the summary gives, the first of these that the result has
MAIN_BALANCE = ("relative_conservation_residual", "electric_power_imbalance", "maximum_residual_force")


class EvidenceError(ValueError):
    """The source is no result of one run and no document that this command reads."""


@lru_cache(maxsize=1)
def _data() -> dict:
    return json.loads(resources.files("simcase").joinpath("result_evidence.json").read_text(encoding="utf-8"))


def _read_json(path: Path, what: str):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise EvidenceError(f"{path}: {what} cannot be read ({exc})") from None


def _result(folder: Path) -> dict:
    """What a saved result says of itself: its physics entries with their summaries, diagnostics and couplings."""
    for name, what in (("optimization.json", "an optimization"), ("uncertainty.json", "an uncertainty study")):
        if (folder / name).is_file():
            raise EvidenceError(f"{folder} holds {what}, not the result of one run; give the folder of one run")
    if not (folder / "summary.json").is_file():
        raise EvidenceError(f"{folder} has no summary.json; give the folder that simcase run wrote")
    summary = _read_json(folder / "summary.json", "the summary")
    if not isinstance(summary, dict):
        raise EvidenceError(f"{folder / 'summary.json'} is not the summary of a simcase run")
    entries, members = {}, summary.get("physics")
    if summary.get("result") == MULTIPHYSICS and isinstance(members, dict):
        for name, member in members.items():
            path = folder / str(member.get("folder", name)) / "summary.json"
            entries[name] = (member.get("type"), _read_json(path, "the summary of a member") if path.is_file() else {})
    elif summary.get("result") == MULTIPHYSICS and isinstance(summary.get("study"), dict):
        points = sorted(p.name for p in folder.glob("point_*") if p.is_dir())
        raise EvidenceError(f"{folder} holds a sweep ({len(points)} point folders), each a result of its own; give the folder of one "
                            f"point" + (f", such as {folder / points[0]}" if points else ""))
    elif isinstance(summary.get("physics_type"), str):
        entries[summary.get("physics_name") or "physics"] = (summary["physics_type"], summary)
    else:
        raise EvidenceError(f"{folder / 'summary.json'} is not the summary of a simcase run: it names no physics type")
    return {"kind": "result", "entries": {name: {"type": kind, "shape": _solved_on(own), "summary": own}
                                          for name, (kind, own) in entries.items()},
            "diagnostics": summary.get("diagnostics") or [], "couplings": summary.get("couplings") or {},
            "loops": summary.get("loops") or []}


def _solved_on(summary: dict) -> str | None:
    """``"hexahedra"`` or ``"tetrahedra"`` when the saved arrays name exactly one of them, else None."""
    found = [shape for shape in ("hexahedra", "tetrahedra") if shape in (summary.get("field_shapes") or {})]
    return found[0] if len(found) == 1 else None


def _document(path: Path) -> dict:
    from .diagnostics import error_lines
    from .resolve import resolve_text
    from .schema import declares_v03
    try:
        raw = path.read_bytes()
    except OSError as exc:
        raise EvidenceError(f"{path} cannot be read ({exc.strerror or exc})") from None
    if not declares_v03(raw):
        raise EvidenceError(f"{path} is neither a result folder nor a format 0.3 document")
    found = resolve_text(raw, base_directory=path.resolve().parent)
    document = found.document()
    if document is None:
        raise EvidenceError(f"{path} is not a valid document: " + "; ".join(error_lines(found.diagnostics)))
    data = document.data
    shapes = {None: "tetrahedra", "tetrahedron": "tetrahedra", "hexahedron": "hexahedra"}
    shape = shapes.get((data.get("mesh") or {}).get("element_type"))
    return {"kind": "document", "entries": {name: {"type": entry.get("type"), "shape": shape, "summary": None}
                                            for name, entry in data["physics"].items()},
            "diagnostics": [d.as_dict() for d in found.diagnostics], "couplings": data.get("couplings") or {}, "loops": []}


def _url(page: str, language: str, anchor: str = "") -> str:
    return SITE + _data()["prefix"][language] + page + (f"#{anchor}" if anchor else "")


def _checks(page: str, language: str) -> list[dict]:
    """The validation tables of a page; a row whose first cell is empty goes on with the check above it."""
    tables = []
    for table in _data()["pages"][page][language]["tables"]:
        rows, check = [], ""
        for outcome, *cells in table["rows"]:
            check = cells[0] or check
            rows.append({"check": check, "outcome": outcome or None, "cells": dict(zip(table["columns"], cells))})
        tables.append({"section": table["section"], "url": _url(page, language, table["anchor"]),
                       "columns": table["columns"], "rows": rows})
    return tables


def _not_met(page: str, language: str) -> list[dict]:
    """The unmet criteria of a page; ``check`` names the check that a table row with an empty first cell goes on with."""
    own = _data()["pages"][page][language]
    rows = {_row(row["cells"]): row["check"] for table in (_checks(page, language) if "tables" in own else [])
            for row in table["rows"] if not next(iter(row["cells"].values()))}
    return [{"page": page, "url": _url(page, language, item["anchor"]), "check": rows.get(item["text"]),
             **{k: v for k, v in item.items() if k != "anchor"}} for item in own["not_met"]]


def _row(cells: dict) -> str:
    return "; ".join(f"{k}: {v}" if k else v for k, v in cells.items())


def _failed(tables: list[dict]) -> list[dict]:
    return [{"url": table["url"], "check": None, "remark": False, "text": _row(row["cells"])}
            for table in tables for row in table["rows"] if row["outcome"] == "failed"]


def _look(summary: dict, where: str):
    for key in where.split("."):
        summary = summary.get(key) if isinstance(summary, dict) else None
    return summary


def _about(given: dict, language: str):
    """What is known of the entries' types and their connections: (physics, chain, engine)."""
    data, physics, engine = _data(), [], {}
    for name, entry in given["entries"].items():
        known = data["types"].get(entry["type"])
        one = {"name": name, "type": entry["type"], "element_shape": entry["shape"] if known else None,
               "has_evidence": known is not None, "checks": [], "not_met": [], "recorded_as_failed": [],
               "balances": None}
        if known:
            one["checks"] = _checks(known["page"], language)
            one["not_met"] = _not_met(known["page"], language)
            one["recorded_as_failed"] = _failed(one["checks"])
            for page in known["engine"]:
                only = data["shape"].get(page)
                about = engine.setdefault(page, {"page": page, "url": _url(page, language), "used_by": [],
                                                 "not_met": _not_met(page, language), "only_for": only,
                                                 "concerns_this_run": False})
                about["used_by"].append(name)
                about["concerns_this_run"] |= only is None or entry["shape"] is None or entry["shape"] == only
            if entry["summary"] is not None:
                one["balances"] = [{"name": key, "saved": _look(entry["summary"], key)} for key in BALANCES[entry["type"]]]
        physics.append(one)
    chain = None
    if given["couplings"]:
        known = all(entry["type"] in data["chain"]["types"] for entry in given["entries"].values())
        checks = _checks(data["chain"]["page"], language) if known else []
        chain = {"has_evidence": known, "checks": checks, "not_met": _not_met(data["chain"]["page"], language) if known else [],
                 "recorded_as_failed": _failed(checks),
                 "couplings": [{"name": name, "from": c.get("from"), "to": c.get("to"),
                                **({"conservation_residual": c.get("conservation_residual")} if given["kind"] == "result"
                                   else {})} for name, c in given["couplings"].items()],
                 "loops": given["loops"]}
    return physics, chain, engine


def evidence_of_types(entries: dict, *, coupled: bool = False, shape: str | None = None, language: str = "en") -> dict:
    """What ``evidence`` says of document types alone, in plain words ready to be shown: for a program that shows a result
    with its own warnings and balances (Studio).

    ``entries`` is ``{physics name: type}``; ``coupled`` says that connections join them; ``shape`` is ``"tetrahedra"`` or
    ``"hexahedra"`` when that is certain. The answer is JSON data: ``summary`` lines, one of ``groups`` for each entry and
    the connections (its checks, criteria not met and rows recorded as failed), ``engine`` and ``read``."""
    if language not in LANGUAGES:
        raise EvidenceError(f"language {language!r} is not one of {', '.join(LANGUAGES)}")
    if shape not in (None, "tetrahedra", "hexahedra"):
        raise EvidenceError(f"shape {shape!r} is not tetrahedra or hexahedra")
    given = {"kind": "document", "entries": {name: {"type": kind, "shape": shape, "summary": None}
                                             for name, kind in entries.items()},
             "couplings": {"": {}} if coupled else {}, "loops": []}
    physics, chain, engine = _about(given, language)
    w = WORDS[language]
    groups = _groups(physics, chain, w)

    def passages(items):
        return [{"text": _passage(item, w), "url": item["url"]} for item in items]
    return {
        "language": language,
        "summary": [w["not_yours"], w["not_judged"], _counts(groups, engine.values(), w)],
        "groups": [{"title": title, "has_evidence": one["has_evidence"],
                    "count": sum(len(t["rows"]) for t in one["checks"]),
                    "checks": [{"section": _plain(t["section"]), "url": t["url"],
                                "rows": [_check_line(row) for row in t["rows"]]} for t in one["checks"]],
                    "not_met_count": _count(one["not_met"]), "not_met": passages(one["not_met"]),
                    "recorded_as_failed": passages(one["recorded_as_failed"])} for title, one in groups],
        "engine": [{"name": Path(about["page"]).stem, "url": about["url"], "not_met_count": _count(about["not_met"]),
                    "not_met": passages(about["not_met"]) if about["concerns_this_run"] else None}
                   for about in engine.values() if about["not_met"]],
        "read": [{"about": w[page["about"]], "url": page["url"]} for page in _pages(physics, chain, engine, language)]}


def evidence(source, *, language: str = "en") -> dict:
    """The evidence for ``source``, a folder that ``simcase run`` wrote or a format 0.3 document file, as JSON data.

    ``language`` ("en" or "ko") is that of the checks and criteria; the run's own warnings are as the run wrote them.
    Raises ``EvidenceError`` when ``source`` is neither."""
    from . import __version__
    if language not in LANGUAGES:
        raise EvidenceError(f"language {language!r} is not one of {', '.join(LANGUAGES)}")
    source = Path(source)
    if not source.exists():
        raise EvidenceError(f"{source} does not exist")
    given = _result(source) if source.is_dir() else _document(source)
    physics, chain, engine = _about(given, language)
    found = list({json.dumps(d, sort_keys=True): d for d in given["diagnostics"]}.values())
    return {"source": str(source), "kind": given["kind"], "language": language, "simcase_version": __version__,
            "physics": physics, "chain": chain, "engine": list(engine.values()),
            "diagnostics": {
                "open": [d for d in found if d.get("severity") != "info" and d.get("acknowledged") is None],
                "accepted": [d for d in found if d.get("acknowledged") is not None],
                "info": [d for d in found if d.get("severity") == "info" and d.get("acknowledged") is None]},
            "read": _pages(physics, chain, engine, language)}


def _pages(physics, chain, engine, language) -> list[dict]:
    """``{"about", "url"}`` of each page to read, the page of the connections first."""
    data = _data()
    pages = [data["types"][one["type"]]["page"] for one in physics if one["has_evidence"]]
    found = [(about, _url(page, language, data["pages"][page][language][about]))
             for page in dict.fromkeys([*([data["chain"]["page"]] if chain and chain["has_evidence"] else []), *pages])
             for about in ("validation", "limits")]
    found += [("solver", _url(page, language)) for page, about in engine.items() if about["concerns_this_run"]]
    found += [("warnings", _url("guide/warnings.md", language)), ("register", _url("validation/registered-not-met.md", language))]
    return [{"about": about, "url": url} for about, url in found]


# -- the text ---------------------------------------------------------------------------------------------------------

WORDS = {
    "en": {
        "result": "Evidence for the result in {source}", "document": "Evidence for the document {source} (not run)",
        "version": "The checks are those recorded with simcase {version}, the one installed here. A result does not say which "
                   "version of simcase made it.",
        "short": "In short",
        "short_open": "Warnings of this run not accepted: {n}{codes}", "short_open_document": "Not run yet. Warnings of the "
                      "check before a run, not accepted: {n}{codes}",
        "short_checks": "Recorded checks: {checks}.", "where": "Each is listed in 3, and what missed its criterion in 4.",
        "short_one": "{name}: {n}, and {missed} criteria not met or failed", "short_engine": "the solver behind it: {n} criteria not "
                     "met",
        "short_none": "{name}: no evidence data yet",
        "short_balance": "Balance of the solve: {values}",
        "not_yours": "Your problem was not checked. The checks were measured on the cases they describe.",
        "not_judged": "Whether your mesh, the ratios of your materials and your shape lie inside what was checked was not "
                      "judged.",
        "one": "3. What it was checked against",
        "checks": "{n} recorded checks", "chain": "the connections between them",
        "none": "no evidence data yet. This says nothing for or against the type.",
        "more": "Every check with its case, threshold and measured value: add --checks.",
        "two": "4. Recorded as not met or not decidable",
        "two_means": "Not met: what was measured missed the number set for the check. The words are those of the page. Some "
                     "are about options that you may not have used.",
        "own": "{name}, {n} on the page of the type", "chain_own": "the connections, {n} on their page",
        "failed": "{name}, {n} that the page records as failed",
        "engine": "the solver behind it ({page}), {n}",
        "remark": "(a remark on criteria listed elsewhere, not counted) ",
        "nothing": "none recorded", "unknown": "not known: no evidence data yet",
        "hexahedra": "the solver behind it ({page}): {n} about hexahedral elements are left out, because this was solved on "
                     "tetrahedra. --checks shows them: {url}",
        "hexahedra_document": "the solver behind it ({page}): {n} about hexahedral elements are left out, because this "
                              "document asks for tetrahedra. --checks shows them: {url}",
        "three": "1. Warnings of this run", "three_document": "1. Warnings of the check before a run (it has not been run)",
        "open": "{n} not accepted", "accepted": "{n} accepted in the document", "reason": "accepted because: {reason}",
        "info": "{n} notes, which are no warnings: {codes}",
        "how": "To accept a warning that you have judged, write accept with your reason in the document: {url}",
        "four": "2. What the solve balanced", "no_run": "nothing to show: the document has not been run",
        "missing": "not in this result", "not_read": "not read for this type yet; see its summary.json", "loop": "loop {physics}: {iterations} iterations, last residual {last}",
        "no_sum": "no sum to compare for this quantity",
        "meaning": "A small value says that the equations were solved on this mesh. It does not say that the mesh is fine "
                   "enough: compare with a finer mesh.",
        "five": "5. To read",
        "validation": "how it was checked", "limits": "its limits", "solver": "the solver behind it",
        "warnings": "what each warning means and what to do", "register": "every criterion missed, in one place",
    },
    "ko": {
        "result": "{source} 결과의 근거", "document": "{source} 문서의 근거(아직 돌리지 않음)",
        "version": "아래 검사는 지금 깔린 simcase {version}에 기록된 것입니다. 결과에는 어느 판의 simcase가 만들었는지 적혀 있지 않습니다.",
        "short": "요약",
        "short_open": "이 실행의 경고 가운데 받아들이지 않은 것: {n}{codes}",
        "short_open_document": "아직 돌리지 않음. 실행 전 검사의 경고 가운데 받아들이지 않은 것: {n}{codes}",
        "short_checks": "기록된 검사: {checks}.", "where": "검사는 3에, 기준을 못 맞춘 것은 4에 있습니다.",
        "short_one": "{name}: {n}개, 미충족이나 실패 {missed}개", "short_engine": "뒤에서 푸는 엔진: 미충족 {n}개",
        "short_none": "{name}: 아직 근거 자료 없음",
        "short_balance": "풀이의 보존 잔차: {values}",
        "not_yours": "당신의 문제는 검사하지 않았습니다. 검사는 거기 적힌 사례에서 잰 것입니다.",
        "not_judged": "당신의 메시, 재료의 비, 형상이 검사한 범위 안인지는 판단하지 않았습니다.",
        "one": "3. 무엇과 견주어 검사했나",
        "checks": "기록된 검사 {n}개", "chain": "물리 사이의 연결",
        "none": "아직 근거 자료 없음. 이 종류가 맞다는 뜻도 틀리다는 뜻도 아닙니다.",
        "more": "검사마다의 사례, 기준, 측정값을 모두 보려면 --checks를 더하십시오.",
        "two": "4. 미충족이거나 판정하지 못한 것으로 기록된 것",
        "two_means": "미충족: 잰 값이 그 검사에 정한 숫자를 못 맞췄다는 뜻입니다. 글은 쪽에 적힌 그대로입니다. 당신이 쓰지 않은 선택 사항에 대한 것도 있습니다.",
        "own": "{name}, 이 종류의 쪽에 {n}개", "chain_own": "물리 사이의 연결, 그 쪽에 {n}개",
        "failed": "{name}, 문서가 실패라고 적은 것 {n}개",
        "engine": "뒤에서 푸는 엔진({page}), {n}개",
        "remark": "(다른 데 적힌 기준에 대한 설명이라 세지 않음) ",
        "nothing": "기록된 것 없음", "unknown": "모름: 아직 근거 자료 없음",
        "hexahedra": "뒤에서 푸는 엔진({page}): 육면체 요소에 대한 {n}개는 이 실행이 사면체로 풀려 줄였습니다. --checks로 봅니다: {url}",
        "hexahedra_document": "뒤에서 푸는 엔진({page}): 육면체 요소에 대한 {n}개는 이 문서가 사면체를 쓰므로 줄였습니다. "
                              "--checks로 봅니다: {url}",
        "three": "1. 이 실행의 경고", "three_document": "1. 실행 전 검사의 경고(아직 돌리지 않음)",
        "open": "받아들이지 않은 것 {n}개", "accepted": "문서에서 받아들인 것 {n}개", "reason": "받아들인 까닭: {reason}",
        "info": "경고가 아닌 알림 {n}개: {codes}",
        "how": "살펴본 경고를 받아들이려면 문서에 accept와 까닭을 적습니다: {url}",
        "four": "2. 풀이의 보존 잔차", "no_run": "보일 것 없음: 아직 돌리지 않은 문서입니다",
        "missing": "이 결과에 없음", "not_read": "이 종류는 아직 읽지 않음. 그 summary.json을 보십시오", "loop": "반복 {physics}: {iterations}번, 마지막 잔차 {last}",
        "no_sum": "이 양에는 견줄 합이 없음",
        "meaning": "값이 작으면 이 메시에서 방정식이 풀렸다는 뜻입니다. 메시가 충분히 곱다는 뜻은 아닙니다. 더 고운 메시와 견주어 보십시오.",
        "five": "5. 더 읽을 쪽",
        "validation": "검사한 방법", "limits": "한계", "solver": "뒤에서 푸는 엔진",
        "warnings": "경고마다의 뜻과 할 일", "register": "못 맞춘 기준을 모은 쪽",
    },
}
_LINK = re.compile(r"\[((?:[^\[\]]|\[[^\]]*\])*)\]\([^)\s]+\)")

#: a cell of a table row written as "<column>: <cell>; ..." that is empty
_EMPTY = re.compile(r"(?:(?<=^)|(?<=; ))[^:;]{1,40}: ; ")


def _plain(text: str) -> str:
    """Markdown as plain words: the text of a link, no bold or code marks, no list bullet."""
    text = _LINK.sub(r"\1", text).replace("**", "").replace("`", "").replace("\\|", "|")
    return re.sub(r"^\s*[-*+]\s+", "", text)


def _number(saved) -> str:
    """A saved value with its unit, every digit as the file has it."""
    if isinstance(saved, dict):
        value, unit = saved.get("value", saved.get("values")), saved.get("unit")
        return json.dumps(value) + (f" {unit}" if unit and unit != "1" else "")
    return json.dumps(saved)


def _groups(physics, chain, w) -> list[tuple[str, dict]]:
    """(title, what is known) of each physics entry, then of the connections."""
    groups = [(f"{one['name']} ({one['type']})", one) for one in physics]
    return groups if chain is None else [*groups, (w["chain"], chain)]


def _check_line(row: dict) -> str:
    """A recorded check as one line of plain words, with the name it goes on from when its own is empty."""
    cells = [(k, v if i else row["check"]) for i, (k, v) in enumerate(row["cells"].items())]
    return "; ".join(f"{k}: {_plain(v)}" if k else _plain(v) for k, v in cells if v)


def _counts(groups, engine, w) -> str:
    counts = [w["short_one"].format(name=title, n=sum(len(t["rows"]) for t in one["checks"]),
                                    missed=_count(one["not_met"]) + len(one["recorded_as_failed"]))
              if one["has_evidence"] else w["short_none"].format(name=title) for title, one in groups]
    engine = list(engine)
    if engine:
        counts.append(w["short_engine"].format(n=sum(_count(a["not_met"]) for a in engine if a["concerns_this_run"])))
    return w["short_checks"].format(checks="; ".join(counts))


def _summary(found: dict, groups, w) -> list[str]:
    """The answer in five lines: what it is not, the open warnings, the counts and one balance of each physics."""
    opened = sorted({d["code"] for d in found["diagnostics"]["open"]})
    lines = [w["not_yours"], w["not_judged"], w["short_open" if found["kind"] == "result" else "short_open_document"].format(
        n=len(found["diagnostics"]["open"]), codes=f" ({', '.join(opened)})" if opened else "")]
    lines.append(_counts(groups, found["engine"], w) + " " + w["where"])
    values = []
    for one in found["physics"]:
        saved = {b["name"].removeprefix("balance."): b["saved"] for b in one["balances"] or [] if b["saved"] is not None}
        key = next((k for k in MAIN_BALANCE if k in saved), None)
        if key is not None:
            values.append(f"{one['name']} {key} {_number(saved[key])}")
    if values:
        lines.append(w["short_balance"].format(values="; ".join(values)))
    return lines


def render_text(found: dict, *, checks: bool = False) -> str:
    """``evidence``'s answer as text; ``checks`` prints every recorded check, and nothing is left out."""
    w, lines = WORDS[found["language"]], []
    ran = found["kind"] == "result"
    chain = found["chain"]
    groups = _groups(found["physics"], chain, w)
    say = lines.append
    say(w[found["kind"]].format(source=found["source"]))
    say(w["version"].format(version=found["simcase_version"]))
    lines += ["", w["short"], *(f"  - {line}" for line in _summary(found, groups, w))]
    given = found["diagnostics"]
    lines += ["", w["three" if ran else "three_document"], f"  {w['open'].format(n=len(given['open']))}"]
    lines += [f"    - {d['code']} ({d['path']}): {d['message']}" for d in given["open"]]
    if given["open"]:
        say(f"  {w['how'].format(url=next(p['url'] for p in found['read'] if p['about'] == 'warnings'))}")
    say(f"  {w['accepted'].format(n=len(given['accepted']))}")
    for d in given["accepted"]:
        say(f"    - {d['code']} ({d['path']}): {d['message']}")
        say(f"      {w['reason'].format(reason=d['acknowledged'])}")
    if given["info"]:
        say(f"  {w['info'].format(n=len(given['info']), codes=', '.join(sorted({d['code'] for d in given['info']})))}")
    lines += ["", w["four"]]
    if not ran:
        say(f"  {w['no_run']}")
    else:
        for title, one in groups:
            if one is chain:
                for c in chain["couplings"]:
                    value = c["conservation_residual"]
                    say(f"  {c['name']} ({c['from']} -> {c['to']}) conservation_residual: "
                        + (w["no_sum"] if value is None else _number(value)))
                for loop in chain["loops"]:
                    residuals = loop.get("residuals") or []
                    say("  " + w["loop"].format(physics=", ".join(loop.get("physics") or []), iterations=loop.get("iterations"),
                                                last=_number(residuals[-1]) if residuals else w["missing"]))
                continue
            if one["balances"] is None:
                say(f"  {title}: {w['not_read']}")
                continue
            say(f"  {title}")
            lines += [f"    {b['name'].removeprefix('balance.')}: {w['missing'] if b['saved'] is None else _number(b['saved'])}"
                      for b in one["balances"]]
        if any(one["has_evidence"] for _, one in groups):
            say(f"  {w['meaning']}")
    lines += ["", w["one"]]
    for title, one in groups:
        if not one["has_evidence"]:
            say(f"  {title}: {w['none']}")
            continue
        say(f"  {title}: {w['checks'].format(n=sum(len(t['rows']) for t in one['checks']))}")
        for _url_, same in groupby(one["checks"], key=lambda t: t["url"]):
            same = list(same)
            table = {"rows": [row for t in same for row in t["rows"]]}
            say(f"    {_plain(same[0]['section'])} ({len(table['rows'])}): {same[0]['url']}")
            if checks:
                for row in table["rows"]:
                    say(f"      - {_check_line(row)}")
            else:
                say("      " + "; ".join(dict.fromkeys(_plain(row["check"]) for row in table["rows"])))
    if not checks and any(one["has_evidence"] for _, one in groups):
        say(f"  {w['more']}")
    lines += ["", w["two"]]
    if any(one["has_evidence"] for _, one in groups):
        say(f"  {w['two_means']}")
    for title, one in groups:
        if not one["has_evidence"]:
            say(f"  {title}: {w['unknown']}")
            continue
        head = w["chain_own"].format(n=_count(one["not_met"])) if one is chain else w["own"].format(
            name=title, n=_count(one["not_met"]))
        say(f"  {head}" + ("" if one["not_met"] else f" ({w['nothing']})"))
        _passages(say, one["not_met"], w)
        if one["recorded_as_failed"]:
            say(f"  {w['failed'].format(name=title, n=len(one['recorded_as_failed']))}")
            _passages(say, one["recorded_as_failed"], w)
    for about in found["engine"]:
        name, n = Path(about["page"]).stem, _count(about["not_met"])
        if not about["not_met"]:
            continue
        if about["concerns_this_run"] or checks:
            say(f"  {w['engine'].format(page=name, n=n)}")
            _passages(say, about["not_met"], w)
        else:
            say(f"  {w['hexahedra' if ran else 'hexahedra_document'].format(page=name, n=n, url=about['url'])}")
    return "\n".join([*lines, "", w["five"], *(f"  {w[p['about']]}: {p['url']}" for p in found["read"])])


def _count(items) -> int:
    return sum(not item["remark"] for item in items)


def _passage(item, w) -> str:
    """An unmet criterion or a failed row as one line of plain words."""
    return ((w["remark"] if item["remark"] else "") + (f"{_plain(item['check'])} | " if item["check"] else "")
            + _EMPTY.sub("", _plain(item["text"])))


def _passages(say, items, w) -> None:
    for item in items:
        say(f"    - {_passage(item, w)}")
        say(f"      {item['url']}")
