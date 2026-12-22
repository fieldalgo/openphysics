# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Seeded damage to STEP (Part 21) and Fixed ASCII IGES texts for test_studio_cad_broken_files.py.

``mutate(text, fmt, kind, seed)`` always gives the same text: ``random.Random`` is seeded with ``"kind:seed"``, and the
expected answers record the text's SHA-256. The damage is made on the text alone, without a CAD library.
"""

import random
import re

NUM = re.compile(r"(?<![#\w.'])[-+]?\d+\.\d*(?:[Ee][-+]?\d+)?")
REF = re.compile(r"#\d+")


def _entities(text):
    """(head, [entity statements of DATA], tail)"""
    a = text.index("DATA;") + 5
    b = text.rindex("ENDSEC;")
    # a doubled quote in a string reads as two strings side by side: the same statements, and only one way to match
    parts = re.findall(r"\s*#\d+\s*=(?:'[^']*'|[^;'])*;", text[a:b])
    return text[:a], parts, text[b:]


def _join(h, p, t):
    return h + "".join(p) + "\n" + t


def _swap_token(rng, text, pattern, make):
    found = list(pattern.finditer(text))
    if not found:
        return text
    m = rng.choice(found)
    return text[: m.start()] + make(m.group(0)) + text[m.end() :]


def step_truncate(r, t):
    return t[: r.randrange(1, len(t))]


def step_truncate_closed(r, t):
    h, p, e = _entities(t)
    return _join(h, p[: r.randrange(0, len(p))], e)


def step_delete(r, t):
    h, p, e = _entities(t)
    del p[r.randrange(len(p))]
    return _join(h, p, e)


def step_delete_many(r, t):
    h, p, e = _entities(t)
    return _join(h, [x for x in p if r.random() > 0.05], e)


def step_duplicate(r, t):
    h, p, e = _entities(t)
    p.insert(r.randrange(len(p)), r.choice(p))
    return _join(h, p, e)


def step_redefine(r, t):
    """one id defined twice with two different contents"""
    h, p, e = _entities(t)
    a, b = r.sample(p, 2)
    p.insert(r.randrange(len(p)), a.split("=", 1)[0] + "=" + b.split("=", 1)[1])
    return _join(h, p, e)


def _body(r, t, pattern, make):
    h, p, e = _entities(t)
    i = r.choice([k for k, x in enumerate(p) if pattern.search(x.split("=", 1)[1])])
    head, body = p[i].split("=", 1)
    p[i] = head + "=" + _swap_token(r, body, pattern, lambda s: make(s, head.strip()))
    return _join(h, p, e)


def step_dangling(r, t):
    return _body(r, t, REF, lambda s, own: "#99999999")


def step_self_cycle(r, t):
    return _body(r, t, REF, lambda s, own: own)


def step_rewire(r, t):
    ids = [x.split("=", 1)[0].strip() for x in _entities(t)[1]]
    return _body(r, t, REF, lambda s, own: r.choice(ids))


def step_shuffle(r, t):
    h, p, e = _entities(t)
    r.shuffle(p)
    return _join(h, p, e)


TYPE = re.compile(r"[A-Z][A-Z0-9_]{3,}")


def step_type(r, t):
    names = sorted(set(TYPE.findall("".join(_entities(t)[1]))))
    return _body(r, t, TYPE, lambda s, own: r.choice(names))


def step_unknown_type(r, t):
    return _body(r, t, TYPE, lambda s, own: "NOT_A_TYPE")


def step_bad_number(r, t):
    v = r.choice(
        [
            "NAN",
            "INF",
            "-INF",
            "1.E400",
            "-1.E400",
            "1.E308",
            "1.E99",
            "1.E-400",
            "1.E+",
            "$",
            "*",
            "'x'",
            "1,5",
            "()",
            "--1.",
        ]
    )
    return _body(r, t, NUM, lambda s, own: v)


def step_big_number(r, t):
    v = r.choice(["1.E6", "1.E9", "1.E12", "1.E15", "1.E20", "-1.E9"])
    return _body(r, t, NUM, lambda s, own: v)


def step_scale_number(r, t):
    k = r.choice([0.0, -1.0, 0.5, 0.999, 1.001, 2.0, 10.0])
    return _body(r, t, NUM, lambda s, own: repr(float(s) * k).upper())


def step_flag(r, t):
    return _body(r, t, re.compile(r"\.[TF]\."), lambda s, own: ".F." if s == ".T." else ".T.")


def step_flags(r, t):
    return re.sub(
        r"\.[TF]\.", lambda m: m.group(0) if r.random() > 0.2 else (".F." if m.group(0) == ".T." else ".T."), t
    )


def step_byte(r, t):
    b = list(t)
    for _ in range(r.choice([1, 3, 10, 50])):
        b[r.randrange(len(b))] = chr(r.randrange(32, 127))
    return "".join(b)


def step_delete_span(r, t):
    a = r.randrange(len(t))
    return t[:a] + t[a + r.choice([1, 5, 40, 400]) :]


def step_same_vertex(r, t):
    """an EDGE_CURVE with both ends at one vertex (a zero-length edge)"""
    h, p, e = _entities(t)
    i = r.choice([k for k, x in enumerate(p) if "=EDGE_CURVE" in x.replace(" ", "")])
    refs = REF.findall(p[i].split("=", 1)[1])
    p[i] = p[i].replace(refs[1], refs[0], 1)
    return _join(h, p, e)


def step_enum(r, t):
    return _body(
        r,
        t,
        re.compile(r"\.[A-Z_]{4,}\."),
        lambda s, own: r.choice([".MILLI.", ".CENTI.", ".METRE.", ".KILO.", ".UNSPECIFIED.", ".BOGUS."]),
    )


def _cards(t):
    return t.split("\n")


def _of(c, letter):
    return [i for i, l in enumerate(c) if len(l) >= 80 and l[72] == letter]


def _put(l, a, s):
    return l[:a] + s + l[a + len(s) :]


def iges_truncate(r, t):
    return t[: r.randrange(100, len(t))]


def iges_card_delete(r, t):
    c = _cards(t)
    del c[r.randrange(1, len(c))]
    return "\n".join(c)


def iges_card_duplicate(r, t):
    c = _cards(t)
    i = r.randrange(1, len(c))
    c.insert(i, c[i])
    return "\n".join(c)


def iges_card_swap(r, t):
    c = _cards(t)
    i = r.randrange(1, len(c) - 1)
    c[i], c[i + 1] = c[i + 1], c[i]
    return "\n".join(c)


def iges_terminate(r, t):
    c = _cards(t)
    i = _of(c, "T")[0]
    c[i] = _put(c[i], r.choice([1, 9, 17, 25]), f"{r.choice([0, 1, 9999999]):>7}")
    return "\n".join(c)


def iges_no_terminate(r, t):
    c = _cards(t)
    del c[_of(c, "T")[0]]
    return "\n".join(c)


def iges_directory(r, t):
    """one 8-column field of one directory card gets another integer"""
    c = _cards(t)
    i = r.choice(_of(c, "D"))
    k = r.randrange(9)
    c[i] = _put(
        c[i], 8 * k, f"{r.choice([0, -1, 1, 2, 3, 7, 99, 100, 124, 128, 144, 186, 9999999, 99999999, -9999999]):>8}"
    )
    return "\n".join(c)


def iges_parameter(r, t):
    c = _cards(t)
    i = r.choice(_of(c, "P"))
    d = c[i][:64]
    m = list(re.finditer(r"[^,;\s]+", d))
    m = r.choice(m)
    w = m.end() - m.start()
    v = r.choice(
        ["0", "-1", "1", "3", "9" * max(1, min(w, 9)), "NAN", "INF", "1E400", "X", "1D9", "0.5", "-2.", "$"]
    )[:w]
    c[i] = _put(c[i], m.start(), f"{v:<{w}}")
    return "\n".join(c)


def iges_global(r, t):
    c = _cards(t)
    i = r.choice(_of(c, "G"))
    d = c[i][:72].rstrip()
    a = r.randrange(len(d))
    c[i] = _put(c[i], a, r.choice("0123456789H,;. X-"))
    return "\n".join(c)


def iges_short_lines(r, t):
    return "\n".join(l[: r.choice([80, 80, 80, 79, 72, 60, 0])] for l in _cards(t))


def iges_long_lines(r, t):
    return "\n".join(l + " " * r.choice([0, 1, 20]) for l in _cards(t))


def iges_shift(r, t):
    c = _cards(t)
    i = r.randrange(1, len(c) - 1)
    c[i] = r.choice([" " + c[i], c[i][1:]])
    return "\n".join(c)


def iges_non_ascii(r, t):
    """one multi-byte character inside a card, the card keeping 80 characters or 80 bytes"""
    c = _cards(t)
    i = r.randrange(0, len(c) - 1)
    a = r.randrange(0, 80)
    ch = r.choice(["é", "축", "\u00a0", "😀"])
    w = r.choice([1, len(ch.encode())])
    c[i] = c[i][:a] + ch + c[i][a + w :]
    return "\n".join(c)


def iges_byte(r, t):
    b = list(t)
    for _ in range(r.choice([1, 3, 10, 50])):
        i = r.randrange(81, len(b))
        if b[i] != "\n":
            b[i] = chr(r.randrange(32, 127))
    return "".join(b)


def iges_blank_lines(r, t):
    c = _cards(t)
    for _ in range(5):
        c.insert(r.randrange(1, len(c)), "")
    return "\n".join(c)


def crlf(r, t):
    return t.replace("\r\n", "\n").replace("\n", "\r\n")


def cr_only(r, t):
    return t.replace("\r\n", "\n").replace("\n", "\r")


def bom(r, t):
    return "\ufeff" + t


STEP = {k[5:]: v for k, v in list(globals().items()) if k.startswith("step_")}
IGES = {k[5:]: v for k, v in list(globals().items()) if k.startswith("iges_")}
for d in (STEP, IGES):
    d.update(crlf=crlf, cr_only=cr_only, bom=bom)


def mutate(text, fmt, kind, seed):
    return (STEP if fmt == "step" else IGES)[kind](random.Random(f"{kind}:{seed}"), text)


KINDS = {"step": STEP, "iges": IGES}


def answers(text):
    """What Studio's server says of the file: the listing in short, then the import of its first closed solid.

    Everything that must be the same on every system, and nothing worded by the kernel."""
    from simcase.studio import cad_replay

    def refusal(reply):
        return [reply["code"], (reply.get("params") or {}).get("reason")]

    listed = cad_replay.step_list("a", text)
    if not listed["ok"]:
        return {"listed": refusal(listed)}
    solids = listed["solids"]
    out = {
        "listed": [[s["item"], s["occurrence"], s["closed"], s["unit"], s["measure_reliable"],
                    s["measure"]["volume"] if s["measure"] and s["closed"] else None] for s in solids],
        "issues": sorted(i["code"] for i in listed["issues"]),
    }
    closed = [s for s in solids if s["closed"]]
    if closed:
        sha256, size = cad_replay.text_digest(text)
        reply = cad_replay.replay({
            "format": "openphysics-cad", "version": 7, "name": "broken", "unit": "mm", "next_id": 3,
            "files": [{"id": "file1", "name": "a", "sha256": sha256, "bytes": size, "text": text}],
            "workplanes": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [],
            "commands": [{"op": "import", "id": "import1", "file": "file1", "body": "body2",
                          "item": closed[0]["item"], "occurrence": closed[0]["occurrence"]}]})  # fmt: skip
        out["imported"] = reply["bodies"][0]["measure"]["volume"] if reply["ok"] else refusal(reply)
    return out
