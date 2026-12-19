# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What the stage 7d estimator changes show on the registered runs: Studio's memory advice words (shown when
``memory_advice_mb`` exceeds ``memory_mb``) and the time warning (``time_over_limit``, typical ``time_s`` above
the 900 s limit), before and after the stage 7d estimator changes: the results kept per saved interval
(cad_document_v14.md section 9), the structural fill that covers a cube (v12 section 15) and the structure
time with its factorization kept (v14 section 9), with the coupled runs' typical and worst times.

Every registered structural or thermo_structural run is estimated, nothing solved: each case of the structure,
coupling, assembly and sweep corpora whose JSON names one of those kinds, its steps walked by that corpus
runner's own ``Model``, every step with a study and an ``h_mm`` (each level of a converge step is one row), and
the 7d transfer cases from their runner's document builders. ``before`` is the estimate of main 2829e467b
(version 14 with the fill ``1.62 n^1.65``), recorded here as data; ``after`` is what this tree's estimate
gives, which the tests compute. The estimate route needs the
pinned CAD worker and the compiled mesher."""
import json
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
from simcase.studio import cad_limits, cad_study  # noqa: E402

import test_cad_assembly_runner  # noqa: E402
import test_cad_coupling_runner  # noqa: E402
import test_cad_structure_runner  # noqa: E402
import test_cad_sweep_runner  # noqa: E402
import test_cad_transfer_runner as TR  # noqa: E402
from test_cad_coupling_runner import native  # noqa: E402,F401  (the fixture: worker and mesher)

LIMIT_S = 900

#: (step tag "case#step:op", h_mm, (words before, words after, time warning before, time warning after)),
#: or None for a step whose study is refused before the estimate.
ROWS = [
    ('EL1#5:run', 2, (False, False, False, False)),
    ('EL2#7:run', 1, (True, True, False, False)),
    ('TE1#5:run', 2, (False, False, False, False)),
    ('TE2#6:run', 2, (False, False, False, False)),
    ('TE3#10:run', 2, (False, False, False, False)),
    ('EL3#3:converge', 4, (False, False, False, False)),
    ('EL3#3:converge', 2, (True, True, False, False)),
    ('EL3#3:converge', 1, (True, True, False, False)),
    ('EL4#4:converge', 4, (False, False, False, False)),
    ('EL4#4:converge', 2, (True, True, False, False)),
    ('EL4#4:converge', 1, (True, True, False, False)),
    ('EL5#5:converge', 2, (False, False, False, False)),
    ('EL5#5:converge', 1, (True, True, False, False)),
    ('EL5#5:converge', 0.5, (True, True, False, False)),
    ('EL5#6:converge', 2, (False, False, False, False)),
    ('EL5#6:converge', 1, (True, True, False, False)),
    ('EL5#6:converge', 0.5, (True, True, False, False)),
    ('EL6#5:converge', 2, (False, False, False, False)),
    ('EL6#5:converge', 1, (True, True, False, False)),
    ('EL6#5:converge', 0.5, (True, True, False, False)),
    ('EL6#6:converge', 2, (False, False, False, False)),
    ('EL6#6:converge', 1, (True, True, False, False)),
    ('EL6#6:converge', 0.5, (True, True, False, False)),
    ('EL7#5:converge', 1, (False, False, False, False)),
    ('EL7#5:converge', 0.5, (True, True, False, False)),
    ('EL7#5:converge', 0.25, (True, True, False, False)),
    ('TE4#4:converge', 2, (False, False, False, False)),
    ('TE4#4:converge', 1, (True, True, False, False)),
    ('TE4#4:converge', 0.5, (True, True, False, False)),
    ('TE5#7:run', 1, (True, True, False, False)),
    ('TE5#8:run', 0.5, (True, True, False, False)),
    ('RS1#5:run', 2, (False, False, False, False)),
    ('RS1#7:run', 2, (False, False, False, False)),
    ('RF1#2:refused', 2, None),  # refused: CAD_STRUCTURE_ANCHOR
    ('RF2#3:refused', 2, (False, False, False, False)),
    ('RF3#2:refused', 2, None),  # refused: CAD_CONDITION_SYMMETRY
    ('RF4#2:refused', 2, None),  # refused: CAD_CONDITION_SYMMETRY
    ('RF5#5:refused', 2, None),  # refused: CAD_MATERIAL_PROPERTY
    ('RF6#5:refused', 2, None),  # refused: CAD_MATERIAL_PROPERTY
    ('RF7#3:refused', 2, None),  # refused: CAD_CONDITION_CONFLICT
    ('RF8#5:run', 2, (False, False, False, False)),
    ('CT1#5:run', 2, (False, False, False, False)),
    ('CT2#6:run', 2, (False, False, False, False)),
    ('CT3#7:converge', 2, (False, False, False, False)),
    ('CT3#7:converge', 1, (True, True, False, False)),
    ('CT3#7:converge', 0.5, (True, True, False, False)),
    ('CE7#5:run', 2, (True, True, False, False)),
    ('CE7#6:run', 2, (False, False, False, False)),
    ('CE9#3:run', 2, (True, True, False, False)),
    ('CE8#7:converge_space', 1, (True, True, False, False)),
    ('CE8#7:converge_space', 0.5, (True, True, False, False)),
    ('CE8#7:converge_space', 0.25, (True, True, False, False)),
    ('CE10#5:run', 2, (False, False, False, False)),
    ('CE10#6:run', 2, (False, False, False, False)),
    ('C3F#4:run', 2, (True, True, False, False)),
    ('CR2#10:refused', 2, None),  # refused: CAD_MATERIAL_RANGE
    ('CR3#9:refused', 2, None),  # refused: CAD_MATERIAL_RANGE
    ('CR4#13:refused', 1, (True, True, False, False)),
    ('CR5#3:refused', 2, None),  # refused: CAD_MATERIAL_PROPERTY
    ('CR6#5:refused', 2, (True, True, False, False)),
    ('AS3#17:run', 2, (False, False, False, False)),
    ('AS7#12:run', 2, (False, False, False, False)),
    ('AS12#1:run_part_document', 2, None),  # refused: CAD_ASSEMBLY_LIMIT
    ('AS12#2:run_part_document', 2, None),  # refused: CAD_ASSEMBLY_LIMIT
    ('AS12#4:make_assembly', 2, None),  # refused: CAD_ASSEMBLY_LIMIT
    ('SW3#6:sweep', 2, (False, False, False, False)),
    ('SW4#6:sweep', 2, (False, False, False, False)),
    ('LM4#1:memory_check', 0.25, None),  # refused: CAD_MATERIAL_MISSING
    ('LM4#3:memory_check', 0.5, None),  # refused: CAD_MATERIAL_MISSING
    ('LM4#5:memory_check', 1.0, None),  # refused: CAD_MATERIAL_MISSING
    ('LM4#7:memory_check', 0.5, None),  # refused: CAD_MATERIAL_MISSING
    ('CP1#5:run', 2, (False, False, False, False)),
    ('CP1#6:run', 2, (False, False, False, False)),
    ('CP2#5:run', 2, (False, False, False, False)),
    ('CP2#7:run', 2, (False, False, False, False)),
    ('CP3#5:run', 2, (False, False, False, False)),
    ('CP3#7:run', 2, (False, False, False, False)),
    ('EX1#5:run', 2, (False, False, False, False)),
    ('EX2#5:run', 2, (False, False, False, False)),
    ('EX3#5:run', 2, (False, False, False, False)),
    ('EX3#14:run', 2, (False, False, False, False)),
    ('EX5#5:run', 2, (False, False, False, False)),
    ('EX7#5:run', 2, (False, False, False, False)),
    ('LM3#5:run', 2, (False, False, False, False)),
    ('LM3#7:sweep', 2, (False, False, False, False)),
    ('RP1#5:run', 2, (False, False, False, False)),
    ('RP1#6:run', 2, (False, False, False, False)),
]

#: 7d transfer cases (structure mesh's T): (tag, (words before, after, time warning before, after)).
ROWS_7D = [
    ('TR1', (True, True, False, False)),
    ('TR2 h2', (True, True, False, False)),
    ('TR2 h1', (True, True, False, False)),
    ('TR2 h0.5', (True, True, False, False)),
    ('TR4 h1', (True, True, False, False)),
    ('TR4 h0.7071', (True, True, False, False)),
    ('TR4 h0.5', (True, True, False, False)),
    ('TR4 h0.3536', (True, True, False, False)),
    ('TR6', (True, True, False, False)),
    ('TR6b', (True, True, False, False)),
]

#: The coupled runs' (time_s, worst time_s) before and after the structure time with its factorization kept:
#: (typical before, typical after, worst before, worst after). It changes only where the structure's 3N is at
#: most 10 000 (the path known to be direct); CE8 at h 0.25 and TR4's three finer levels keep version 14's.
#: Before is version 14's rule on this branch's parent (the fill and saved-interval changes do not touch time).
#: After also caps the typical count at the study's iterations (v14 section 9): CR4's row, iterations 1.
#: Before was recorded with ESTIMATE_FACTOR at RECORDED_FACTOR; after is this tree's estimate, at the current
#: factor (1.86 since 2026-12-19, the MQ4 mesher kernel's calibration).
COUPLED_TIMES = {
    ('CE7#5:run', 2): (7.9, 5.6, 49.7, 30.0),
    ('CE9#3:run', 2): (7.9, 5.6, 49.7, 30.0),
    ('CE8#7:converge_space', 1): (3.3, 3.0, 10.9, 8.5),
    ('CE8#7:converge_space', 0.5): (10.6, 8.6, 71.4, 54.6),
    ('CE8#7:converge_space', 0.25): (68.7, 69.0, 555.7, 558.7),
    ('C3F#4:run', 2): (15.7, 13.3, 76.8, 63.3),
    ('CR4#13:refused', 1): (3.3, 2.4, 2.4, 2.4),
    ('CR6#5:refused', 2): (7.9, 5.6, 49.7, 30.0),
    ('TR4 h1', None): (39.3, 31.1, 294.9, 225.2),
    ('TR4 h0.7071', None): (103.0, 103.6, 825.9, 830.4),
    ('TR4 h0.5', None): (283.3, 284.8, 2327.8, 2340.3),
    ('TR4 h0.3536', None): (792.7, 796.9, 6573.0, 6608.5),
}
#: the ESTIMATE_FACTOR with which the before columns were recorded (main 2829e467b)
RECORDED_FACTOR = 1.85


def at_current_factor(before):
    """A recorded before time at the current ESTIMATE_FACTOR: scaled by its ratio to RECORDED_FACTOR and rounded
    up to the tenth, as the route rounds. The base 2.2 s does not scale, so this bounds version 14's time at the
    current factor from above."""
    return math.ceil(before * cad_limits.ESTIMATE_FACTOR / RECORDED_FACTOR * 10 - 1e-9) / 10

RUNNERS = ((test_cad_structure_runner, lambda c: c), (test_cad_coupling_runner, lambda c: c),
           (test_cad_assembly_runner, lambda c: c["parts"]), (test_cad_sweep_runner, lambda c: c["start"]))
KINDS = ("structural", "thermo_structural")


def _kind(doc, sid):
    (s,) = [s for s in doc["studies"] if s["id"] == sid]
    return s["kind"]


TIMES = {}


def _shown(estimate, key=None):
    if not estimate.get("ok"):
        return None
    if key is not None and "coupling" in estimate:
        TIMES[key] = estimate["time_s"], estimate["coupling"]["time_worst_s"]
    return estimate["memory_advice_mb"] > estimate["memory_mb"], estimate["time_s"] > LIMIT_S


def registered(kinds=KINDS):
    """``(tag, h, (words, time warning) or None)`` of every registered run of ``kinds`` (by default every
    structural one), in corpus order."""
    out = []
    for runner, start in RUNNERS:
        for case in runner.CORPUS["cases"]:
            if not any(f'"{k}"' in json.dumps(case) for k in kinds):
                continue
            model = runner.Model(start(case))
            for i, step in enumerate(case.get("steps", [])):
                op = step["op"]
                if "study" in step and "h_mm" in step:
                    try:
                        built = model.document(step["study"], step.get("also_studies", ()))
                    except TypeError:
                        built = model.document(step["study"])
                    doc, sid = built if isinstance(built, tuple) else (built, built["studies"][-1]["id"])
                    if sid is None or _kind(doc, sid) not in kinds:
                        continue
                    hs = step["h_mm"] if isinstance(step["h_mm"], list) else [step["h_mm"]]
                    for h in hs:
                        e = cad_study.estimate(doc, sid, h)
                        tag = f"{case['id']}#{i}:{op}"
                        out.append((tag, h, _shown(e.get("estimate", e), (tag, h))))
                elif op in getattr(runner, "MODEL_STEPS", {}):
                    getattr(model, runner.MODEL_STEPS[op])(step)
                elif hasattr(model, op) and callable(getattr(model, op)) and op not in ("run", "reply", "document"):
                    getattr(model, op)(step)
    return out


def registered_7d():
    cases = TR.CASES
    docs = [("TR1", TR.tr1_document(), 2)]
    for name, build in (("TR2", TR.tr2_document), ("TR4", TR.tr4_document)):
        docs += [(f"{name} h{lv['heat_h_mm']}", build(lv), lv["heat_h_mm"]) for lv in cases[name]["setup"]["levels"]]
    docs += [("TR6", TR.tr6_document(), 2), ("TR6b", TR.tr6b_document(), 0.2)]
    return [(tag, _shown(cad_study.estimate(doc, TR.STUDY, h), (tag, None))) for tag, doc, h in docs]


def test_the_registered_runs_show_what_the_table_says(native):
    got = registered()
    assert [(t, h) for t, h, _ in got] == [(t, h) for t, h, _ in ROWS]
    for (tag, h, shown), (_, _, row) in zip(got, ROWS):
        if row is None:
            assert shown is None, (tag, h)
        else:
            assert shown == (row[1], row[3]), (tag, h, shown, row)


def test_the_7d_transfer_runs_show_what_the_table_says(native):
    got = registered_7d()
    assert [t for t, _ in got] == [t for t, _ in ROWS_7D]
    for (tag, shown), (_, row) in zip(got, ROWS_7D):
        assert shown == (row[1], row[3]), (tag, shown, row)


def test_no_registered_run_changes_its_words_or_its_time_warning():
    rows = [(t, h, r) for t, h, r in ROWS if r is not None] + [(t, None, r) for t, r in ROWS_7D]
    assert len(rows) == 71 + 10
    assert [(t, h) for t, h, r in rows if r[0] != r[1]] == []
    assert [(t, h) for t, h, r in rows if r[2] != r[3]] == []


def test_the_coupled_runs_take_the_times_the_table_says(native):
    TIMES.clear()
    registered()
    registered_7d()
    assert {k: v for k, v in TIMES.items()} == {k: (v[1], v[3]) for k, v in COUPLED_TIMES.items()}
    lowered = sorted(k for k, v in COUPLED_TIMES.items() if v[1] < v[0])
    assert lowered == sorted([("CE7#5:run", 2), ("CE9#3:run", 2), ("CE8#7:converge_space", 1),
                              ("CE8#7:converge_space", 0.5), ("C3F#4:run", 2), ("CR4#13:refused", 1),
                              ("CR6#5:refused", 2), ("TR4 h1", None)])
    # the kept structure time never raises a run's time; both sides at the same factor (maintainer decision
    # 2026-12-19), since the before columns were recorded at RECORDED_FACTOR
    assert not any(v[1] > at_current_factor(v[0]) or v[3] > at_current_factor(v[2]) for v in COUPLED_TIMES.values())


def test_no_coupled_run_s_typical_time_exceeds_its_worst(native):
    """v14 section 9: the typical iteration count is capped at the study's iterations. CR4's refused steps (a
    joule study and a thermo_structural one, each with iterations 1) iterate fewer times than the typical
    count; every registered coupled run, joule studies included, is checked."""
    TIMES.clear()
    registered(KINDS + ("joule",))
    registered_7d()
    joule = {("CJ2#4:converge", 2), ("CJ2#4:converge", 1), ("CJ2#4:converge", 0.5), ("CA1#4:run", 2),
             ("CR2#3:refused", 2), ("CR4#4:refused", 2)}
    assert set(TIMES) == set(COUPLED_TIMES) | joule
    assert TIMES[("CR4#4:refused", 2)][0] == TIMES[("CR4#4:refused", 2)][1]
    assert TIMES[("CR4#13:refused", 1)][0] == TIMES[("CR4#13:refused", 1)][1]
    assert [k for k, (typical, worst) in TIMES.items() if typical > worst] == []
