# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Whether an order 2 elastic system may be factored within the run's memory limit (cad_document_v16.md sections
15.4 and 32): the smaller of two upper bounds of the factorization's peak memory.

- ``cad_limits.factor_mb_p2(n)``, 145 + 6.269e-7 n² MB, fitted on compact bodies. It is above every measured
  factorization but far above thin and slender ones (29 GB for a plate that factors in 1.7 GB).
- The referee, for a structure that galerkin factors by dense fronts (all but thin and small meshes): ``fronts_mb``, from the
  numbers that its Cholesky factorization will hold at once and the elastic matrix's entries, both counted on the nodes
  (``simcase.dense_factor_counts_p2``). 46 measured factorizations from 0.5 to 11.2 GB were 0.85 to 0.945 of it. Asked again
  right before the factorization begins, with what the run then holds (``before_factorization``).
- The referee otherwise, and for the order 2 steady heat (``heat_check_p2``): 145 + ``ENTRY_MB`` times
  ``simcase.factor_entries_estimate_p2`` (the one-unknown-per-node matrix of the same pattern, factored with
  galerkin's ordering, times 9). ``ENTRY_MB`` puts every measured
  factorization at or below 0.95 of it: 40 meshes from 10,668 to 263,016 unknowns, plates, beams, cylinders,
  packages, a NIST plate and deliberately awkward shapes (a bent plate, a U channel, a ring, a finned heat sink,
  a rod at 45 degrees, plates joined by bumps, a cube with a long arm; the cube, at 0.949, sets it).

Where the first bound already fits, nothing more is done. Otherwise the referee runs in a child process limited
to ``REFEREE_SHARE`` of the memory limit (``cad_memory``: the resident-memory watchdog on Linux, Windows and
macOS, and the backstop of Linux and Windows). Its own peak was at most 0.23 of the factorization's on every
measured mesh, so a referee stopped at that limit means a factorization over the run's limit: the answer is
then "does not fit" without a number. A referee that fails otherwise (an error, a timeout) also answers "does
not fit", with its reason; the iteration then solves alone, as above the guard.
"""
import io
import json
import os
import subprocess
import sys

#: MB per estimated factor entry (24.7 bytes): every measured order 2 factorization at most 0.95 of the referee
ENTRY_MB = 2.35e-5
#: a dense-front factorization's peak, over what the run holds when it asks: a margin in MB, bytes per entry of the elastic
#: matrix (its values in the new order and the fronts' places) and bytes per number held at once (8 and the allocator's)
FRONTS_MARGIN_MB, FRONTS_ENTRY_BYTES, FRONTS_NUMBER_BYTES = 60, 42, 8.9
#: bytes per entry of the elastic matrix that the run holds when it asks, over ``cad_limits.ADVICE_BASE_MB``
HELD_ENTRY_BYTES = 40
#: the referee child's memory limit, as a share of the run's
REFEREE_SHARE = 0.3
#: s the referee may take (it took 0.03 to 16 s on the measured meshes, at most a tenth of the factorization)
REFEREE_TIMEOUT_S = 600


def referee_mb(entries):
    """The referee's bound of the factorization's peak memory in MB for ``entries`` estimated factor entries."""
    from . import cad_limits
    return cad_limits.ADVICE_BASE_MB + ENTRY_MB * float(entries)


def fronts_mb(counts, held_mb=None):
    """The bound of a dense-front factorization's peak memory in MB (cad_document_v16.md section 32) for the ``counts``
    ``{numbers, matrix_entries}`` of ``simcase.dense_factor_counts_p2``. ``held_mb``: what the run holds as the
    factorization is about to begin; None: what it will hold then, from the matrix's entries."""
    from . import cad_limits
    entries = float(counts["matrix_entries"])
    if held_mb is None:
        held_mb = cad_limits.ADVICE_BASE_MB + HELD_ENTRY_BYTES * entries / 2**20
    return held_mb + FRONTS_MARGIN_MB + (FRONTS_ENTRY_BYTES * entries + FRONTS_NUMBER_BYTES * counts["numbers"]) / 2**20


def held_nodes(prescribed):
    """The nodes whose three components are all prescribed (``prescribed`` {(node, component): value})."""
    components = {}
    for node, component in prescribed:
        components.setdefault(int(node), set()).add(int(component))
    return sorted(node for node, held in components.items() if len(held) == 3)


def check(lifted, prescribed):
    """``{fits, factor_mb, method[, reason]}`` for the order 2 system of ``lifted`` (cad_structure_p2.Lifted) under
    ``prescribed``. ``method``: ``"n2"`` (the compact bound fits; no referee), ``"referee"`` (``factor_mb`` the
    smaller bound; with dense fronts also their ``counts``), ``"referee_capped"`` (the referee reached its own limit:
    over the run's limit, ``factor_mb`` the compact bound) or ``"referee_failed"`` (``reason`` what went wrong; ``factor_mb`` the compact bound)."""
    from . import cad_limits
    unknowns, limit = lifted.unknowns, cad_limits.limit_mb()
    from .cad_structure_p2 import factor_fits
    compact = cad_limits.factor_mb_p2(unknowns)
    if factor_fits(unknowns):
        return dict(fits=True, factor_mb=compact, method="n2")
    answer = run_referee(len(lifted.nodes), lifted.tets, held_nodes(prescribed), int(REFEREE_SHARE * limit),
                         nodes=lifted.nodes)
    if "numbers" in answer:
        need = min(compact, fronts_mb(answer))
        return dict(fits=need <= limit, factor_mb=need, method="referee", counts=answer)
    if "entries" in answer:
        need = min(compact, referee_mb(answer["entries"]))
        return dict(fits=need <= limit, factor_mb=need, method="referee")
    if "capped" in answer:
        return dict(fits=False, factor_mb=compact, method="referee_capped")
    return dict(fits=False, factor_mb=compact, method="referee_failed", reason=answer.get("error", "unknown"))


def before_factorization(lifted):
    """galerkin's ``before_factorization`` for the order 2 system of ``lifted`` after ``check`` (section 32): whether the
    counted factorization fits beside what the run holds now (``cad_memory.resident_mb``: an iteration that failed leaves
    its AMG hierarchy, a heat solve its fields). Where it does not, ``lifted.factor_check`` says so for the refusal and
    nothing is factored. Without counts (the compact bound or the entries decided) or a reading, the first answer
    stands."""
    def ask(unknowns):
        from . import cad_limits, cad_memory
        counts, held = lifted.factor_check.get("counts"), cad_memory.resident_mb()
        if counts is None or held is None:
            return True
        need = fronts_mb(counts, float(held))
        if need > cad_limits.limit_mb():
            lifted.factor_check = dict(lifted.factor_check, fits=False, factor_mb=need)
        return lifted.factor_check["fits"]
    return ask


#: cad_document_v17.md section 6, fitted on tests/simcase/data/cad_memory_modes.json: a modes solve's peak memory is
#: what the run holds as it begins plus at least MODES_LOW_BYTES per entry of ``simcase.modes_factor_counts``: the
#: smallest of every measured run of more than MODES_UNCOUNTED unknowns, 13.41, rounded down at the first decimal (the
#: dissection path measured 13.4 to 57.3, SuperLU's own order, on slender parts, 66.4 to 68.4). The check refuses on
#: this low side, so that no part that fits is refused; the run's watchdog stays for the rest: every part the
#: measurements saw stopped at 12,800 MB counted under that limit (the data file's "over").
MODES_LOW_BYTES = 13.4
#: cad_document_v17.md section 17.10: a buckling solve's peak over what its run holds before the prestress is solved, at
#: least this many bytes per entry counted by ``simcase.modes_factor_counts`` (the same factor of K), the smallest over
#: nine whole runs of 28,137 to 537,585 unknowns (cubes, columns, a plate; 10.69, a 40 x 20 x 200 mm column at 2 mm),
#: rounded down, so that no part that fits is refused. The count is made before the prestress, so a part that cannot fit
#: is refused at once
BUCKLING_LOW_BYTES = 10.6
#: below this many unknowns a modes solve is not counted: every measured one held less than a few hundred MB
MODES_UNCOUNTED = 10_000


def modes_mb(counts, held_mb=None, bytes_per_entry=None):
    """The counted peak memory of a modes solve in MB (cad_document_v17.md section 6) for the ``counts`` of
    ``simcase.modes_factor_counts``: ``held_mb`` (what the run holds now; None: ``cad_limits.ADVICE_BASE_MB``) plus
    ``bytes_per_entry`` (None: ``MODES_LOW_BYTES``) per entry."""
    from . import cad_limits
    held = cad_limits.ADVICE_BASE_MB if held_mb is None else float(held_mb)
    per = MODES_LOW_BYTES if bytes_per_entry is None else float(bytes_per_entry)
    return held + per * float(counts["entries"]) / 2**20


def modes_check(nodes, tets, prescribed, order, bytes_per_entry=None, headroom=False):
    """``{fits, factor_mb, method[, counts, reason]}`` before a modes solve factors (cad_document_v17.md section 6): the
    count of ``simcase.modes_factor_counts`` made in the referee's child, limited to ``REFEREE_SHARE`` of the run's limit,
    on the components the supports leave free, and what the run holds now (``cad_memory.resident_mb``).
    ``method`` ``"count"``, ``"small"`` (at most ``MODES_UNCOUNTED`` unknowns, not counted), ``"count_capped"`` (the count
    reached its own limit: over the run's) or ``"count_failed"``; the last two do not fit, with ``factor_mb`` the compact
    bound of version 16 section 15.4 (``cad_limits.factor_mb_p2``), as an order 2 structure's refusal gives it.
    ``bytes_per_entry`` (None: ``MODES_LOW_BYTES``) is the kind's own, a buckling study's ``BUCKLING_LOW_BYTES``. With
    ``headroom`` (a buckling study, cad_document_v17.md section 17.10) the referee may use what the run may still use, the
    limit less what it holds, in place of ``REFEREE_SHARE`` of the limit: it ends before anything is factored."""
    from . import cad_limits, cad_memory
    unknowns, limit = 3 * len(nodes) - len(prescribed), cad_limits.limit_mb()
    if unknowns <= MODES_UNCOUNTED:
        return dict(fits=True, factor_mb=0.0, method="small")
    held = held_nodes(prescribed)
    whole = set(held)
    partly = sorted(3 * int(n) + int(c) for n, c in prescribed if int(n) not in whole)
    holding = cad_memory.resident_mb()
    share = int(REFEREE_SHARE * limit)
    if headroom and holding is not None:
        share = max(share, int(limit - holding))
    answer = run_referee(len(nodes), tets, held, share, nodes=nodes, modes=True, components=partly)
    if "entries" in answer:
        need = modes_mb(answer, holding, bytes_per_entry)
        return dict(fits=need <= limit, factor_mb=need, method="count", counts=answer)
    compact = cad_limits.factor_mb_p2(unknowns)
    if "capped" in answer:
        return dict(fits=False, factor_mb=compact, method="count_capped")
    return dict(fits=False, factor_mb=compact, method="count_failed", reason=answer.get("error", "unknown"))


#: cad_document_v17.md section 11.10: a contact solve's peak memory is what the run holds as it begins plus at least
#: CONTACT_LOW_BYTES per entry counted by ``simcase.modes_factor_counts`` on the mesh with its pairs in contact joined
#: (the engine's one factor of K + r G^T W^-1 G couples the two sides of a pair as a shared node would), fitted on the
#: runs of tests/simcase/data/cad_memory_contact.json on the low side, so that no part that fits is refused. The
#: measured bytes per entry fall as the mesh grows (two blocks: 16.4 at 10.7 million entries to 11.46 at 626 million;
#: two plates 28.9 to 18.1), toward the 8 of the factor's own numbers; a power law through the blocks' last three gives
#: about 11.2 at 1.1 billion entries, where a run reaches 12,800 MB (the modes measurements' watchdog), so 11.0 rather
#: than the smallest measured, rounded down (11.4). The iteration's vectors and the pairs' coupling are inside what is measured, and the watchdog
#: stays for the rest.
CONTACT_LOW_BYTES = 11.0
#: below this many unknowns a contact solve is not counted
CONTACT_UNCOUNTED = 10_000


def contact_mb(counts, held_mb):
    """The counted peak memory of a contact solve in MB (cad_document_v17.md section 11.10) for the ``counts`` of
    ``simcase.modes_factor_counts`` on the joined mesh: ``held_mb`` plus ``CONTACT_LOW_BYTES`` per entry."""
    return float(held_mb) + CONTACT_LOW_BYTES * float(counts["entries"]) / 2**20


def contact_check(nodes, cells, source, prescribed):
    """``{fits, factor_mb, method, unknowns[, counts, reason]}`` before a contact solve factors (cad_document_v17.md
    section 11.10): ``simcase.modes_factor_counts`` in the referee's child on the mesh of ``nodes`` and ``cells`` with
    each node taken as its number before the split (``source``), so that the two sides of a pair are one node, under the
    prescribed components; ``method`` as ``modes_check``'s. A count stopped at its share (``REFEREE_SHARE``) is counted
    again with all the memory the run has left; one stopped there too is over the limit (``count_capped``, its
    ``factor_mb`` above the limit), and one that fails otherwise (``count_failed``) fits where the compact bound does,
    so that every refusal's count is over the limit."""
    import numpy as np
    from . import cad_limits, cad_memory
    unknowns, limit = 3 * len(nodes) - len(prescribed), cad_limits.limit_mb()
    if unknowns <= CONTACT_UNCOUNTED:
        return dict(fits=True, factor_mb=0.0, method="small", unknowns=unknowns)
    joined, number = np.unique(np.asarray(source), return_inverse=True)
    positions = np.zeros((len(joined), 3))
    positions[number] = np.asarray(nodes, dtype=float)
    merged = {(int(number[n]), int(c)) for n, c in prescribed}
    held = held_nodes(merged)
    whole = set(held)
    partly = sorted(3 * n + c for n, c in merged if n not in whole)
    count = lambda share: run_referee(len(joined), number[np.asarray(cells)], held, share, nodes=positions,  # noqa: E731
                                      modes=True, components=partly)
    share, room = int(REFEREE_SHARE * limit), int(limit - cad_memory.resident_mb())
    answer = count(share)
    if "capped" in answer and room > share:
        answer = count(room)            # stopped at its share: counted again with all the memory the run has left
    if "entries" in answer:
        need = contact_mb(answer, cad_memory.resident_mb())
        return dict(fits=need <= limit, factor_mb=need, method="count", counts=answer, unknowns=unknowns)
    compact = cad_limits.factor_mb_p2(unknowns)
    if "capped" in answer:              # the count alone outgrew what the run has left: over the limit
        return dict(fits=False, factor_mb=max(compact, limit + 1.0), method="count_capped", unknowns=unknowns)
    # not counted for another reason: refused only where the compact bound is over the limit, else the run starts and
    # the watchdog stays
    return dict(fits=compact <= limit, factor_mb=compact, method="count_failed", reason=answer.get("error", "unknown"),
                unknowns=unknowns)


#: cad_document_v17.md section 11.10 at order 2 without a factor: the iterative contact solve's peak memory is what the
#: run holds as it begins plus this many bytes per scalar entry of the ten-node stiffness (``stiffness_entries``), set
#: to cover every measured run (the count says where a run without a factor fits): with each set's system freed before
#: the next is built, the two blocks at 55,911, 102,645 and 181,899 unknowns took 86.8, 85.4 and 87.2 per entry
#: (tests/simcase/data/cad_memory_contact.json), and the engine's own plates of 71,106 tetrahedra (26.1 million
#: entries): both held, 2,291 MB, about 92 counting their whole peak with what they held; the upper held along z by the
#: contact alone, 90.2 over the 154 MB it held (peak 2,403 MB); so 95
CONTACT_ITERATIVE_BYTES = 95.0


def stiffness_entries(num_nodes, tets):
    """The scalar entries of the assembled elastic stiffness of ``tets`` (T, 4 or 10) on ``num_nodes`` nodes: nine for
    each ordered pair of nodes that share an element, the diagonal included."""
    import numpy as np
    t = np.asarray(tets, dtype=np.int64)
    k = t.shape[1]
    rows = np.repeat(t, k, axis=1).ravel()
    cols = np.tile(t, (1, k)).ravel()
    return 9 * int(len(np.unique(rows * int(num_nodes) + cols)))


def contact_iterative_check(num_nodes, tets, unknowns):
    """``{fits, factor_mb, method "iterative", unknowns, entries}``: the memory of an order 2 contact solve that is not
    factored (cad_document_v17.md section 11.10), what the run holds now plus ``CONTACT_ITERATIVE_BYTES`` per entry of
    the ten-node stiffness ``tets`` on ``num_nodes`` nodes (the split mesh's: each body's own)."""
    from . import cad_limits, cad_memory
    entries = stiffness_entries(num_nodes, tets)
    need = float(cad_memory.resident_mb()) + CONTACT_ITERATIVE_BYTES * entries / 2**20
    return dict(fits=need <= cad_limits.limit_mb(), factor_mb=need, method="iterative", unknowns=int(unknowns),
                entries=entries)


def heat_check_p2(num_nodes, tets, fixed_nodes):
    """``{fits, factor_mb, method[, reason]}`` for the factorization of an order 2 steady heat system, one unknown per
    node of the ten-node mesh (``num_nodes`` nodes, ``tets`` (T, 10), ``fixed_nodes`` those of fixed temperature), as
    ``check`` for the elastic system (section 15.4, cad_document_v16.md section 28.3): the compact bound
    ``cad_limits.factor_mb_p2`` of its free unknowns first (the elastic fit's 9 times the entries and 3 times the
    unknowns cancel for one unknown per node), then the referee, whose estimate is the elastic one's over 9."""
    from . import cad_limits
    free, limit = int(num_nodes) - len(set(int(n) for n in fixed_nodes)), cad_limits.limit_mb()
    compact = cad_limits.factor_mb_p2(free)
    if compact <= limit:
        return dict(fits=True, factor_mb=compact, method="n2")
    answer = run_referee(int(num_nodes), tets, sorted(set(int(n) for n in fixed_nodes)), int(REFEREE_SHARE * limit))
    if "entries" in answer:
        need = min(compact, referee_mb(answer["entries"] / 9))
        return dict(fits=need <= limit, factor_mb=need, method="referee")
    if "capped" in answer:
        return dict(fits=False, factor_mb=compact, method="referee_capped")
    return dict(fits=False, factor_mb=compact, method="referee_failed", reason=answer.get("error", "unknown"))


#: cad_document_v16.md section 25: the order 1 count's child, as a share of the run's memory limit. Its peak was 0.10
#: to 0.11 of ``referee_mb`` on every measured body above 100,000 free unknowns, so a count stopped here stands for a
#: factorization of about 11 GB or more at a limit of 8 GB: one that does not fit
ORDER1_SHARE = 0.15
#: the largest multiplications of an order 1 factorization per entry of the elastic matrix (about half a
#: matrix-vector product each) that is factored: the geometric mean of the largest measured where factoring at once
#: was faster (NIST CTC-05 at 6.64 mm, 30,042) and the one measured where AMG was (a cube of 147,852 free unknowns,
#: 183,694), rounded down. A bound for a larger memory limit: below 8 GB every measured body that fits is under it
FACTOR_WORK_BUDGET = 74_000
#: the iteration of the first diagonal run at which the structure is asked whether to factor (``order1_pause``): the
#: first runs that converge took 307 to 1,183 iterations on the measured bodies
PAUSE_AT = 300
#: cad_document_v16.md section 25, "A coupled loop": the iteration at which a coupled loop's solve is asked (its first)
LOOP_PAUSE_AT = 1


def iteration_cap(free):
    """galerkin's cap of an iteration on ``free`` unknowns, ceil(100 free^(1/3)) (``galerkin._spd_solve.iteration_cap``)."""
    target = 1_000_000 * int(free)
    m = max(round(target ** (1.0 / 3.0)), 1)
    while m ** 3 < target:
        m += 1
    while m > 1 and (m - 1) ** 3 >= target:
        m -= 1
    return m


def foreseen_iterations(norms, target):
    """The iterations a first run is foreseen to need from its residual norms of iterations 1 to ``PAUSE_AT``: 300 +
    L(300) x 200 / (L(100) - L(300)), L(i) = log10(norm_i / target); infinite where L does not fall."""
    import math
    first, last = (math.log10(norms[i - 1] / target) for i in (PAUSE_AT // 3, PAUSE_AT))
    return PAUSE_AT + last * (PAUSE_AT - PAUSE_AT // 3) / (first - last) if first > last else math.inf


def order1_pause(nodes, tets, prescribed, limit_mb=None, resident_mb=None):
    """cad_document_v16.md section 25: galerkin's ``first_pause`` for an order 1 elastic system, with or without a
    temperature. At iteration ``PAUSE_AT`` of a first diagonal run the answer is to factor when the run is foreseen to
    need more than half its limit (three fifths of the cap; ``foreseen_iterations``), its counted factorization fits
    in what the run's memory limit leaves beside what the run holds at that moment (``resident_mb``, the watchdog's
    reading, at least ``cad_limits.ADVICE_BASE_MB``, plus ``ENTRY_MB`` per counted entry) and it costs at most ``FACTOR_WORK_BUDGET`` multiplications per
    matrix entry. A run foreseen to converge is not counted; a count stopped at ``ORDER1_SHARE`` of the limit, failed
    or timed out answers to go on, as do a foreseen run within half its limit and a platform without a reading of
    resident memory (``cad_memory.resident_mb`` None). One ``decide`` serves every solve of
    a run on these elements (a coupled loop's, a correction's): counted once, asked with each solve's residual and
    what the run then holds. ``decide.outcome`` keeps what was found at the last question.

    ``decide.loop`` is the coupled loop's question on the same count (``LOOP_PAUSE_AT``, cad_document_v16.md section 25,
    "A coupled loop"): asked at the first iteration of each solve, it answers to factor wherever the counted factorization
    fits beside what the run holds, whether or not the iteration is foreseen to converge, since the loop solves the same
    matrix at every iterate of every interval; nothing else is weighed."""
    from . import cad_limits, cad_memory
    free = 3 * len(nodes) - len(prescribed)
    limit = cad_limits.limit_mb() if limit_mb is None else limit_mb
    resident = cad_memory.resident_mb if resident_mb is None else resident_mb

    def decide(norms, target, loop=False):
        if loop:
            decide.outcome = dict(loop=True)
        else:
            foreseen = foreseen_iterations(norms, target)
            decide.outcome = dict(foreseen=foreseen)
            if foreseen <= 3 * iteration_cap(free) // 5 / 2:
                return False
        # asked again by a later solve of the run (a correction, cad_document_v16.md section 15.5; a loop's next
        # temperature): the same count, made once
        answer = decide.counted or run_referee(len(nodes), tets, held_nodes(prescribed), int(ORDER1_SHARE * limit),
                                               work=True)
        decide.counted = decide.outcome["count"] = answer
        if "multiplications" not in answer:
            return False
        held = resident()
        if held is None:                    # no reading of what the run holds on this platform: today's path
            return False
        # never less than the referee's base (a process holding less, a test's, would be given more room than the
        # 145 MB of section 15.4's bound it replaces)
        held = max(float(held), cad_limits.ADVICE_BASE_MB)
        decide.outcome.update(held_mb=held, factor_mb=ENTRY_MB * float(answer["entries"]))
        if held + decide.outcome["factor_mb"] > limit:
            return False
        return loop or answer["multiplications"] <= FACTOR_WORK_BUDGET * answer["matrix_entries"]
    decide.outcome, decide.counted = None, None
    decide.loop = (LOOP_PAUSE_AT, lambda norms, target: decide(norms, target, loop=True))
    return PAUSE_AT, decide


def run_referee(num_nodes, tets, held, limit_mb, timeout=None, work=False, nodes=None, modes=False, components=()):
    """``{"entries"}`` (with ``work`` also ``"multiplications"`` and ``"matrix_entries"``, ``order1_pause``; with
    ``nodes``, the positions, ``{"numbers", "matrix_entries"}`` instead where galerkin factors by dense fronts),
    with ``nodes`` and ``modes``, ``{"entries", "path", "blocks", "unknowns"}`` of ``simcase.modes_factor_counts``, with
    ``components`` the held components of the nodes not in ``held``, as 3 node + component), ``{"capped": mechanism}``
    or ``{"error": text}`` from a referee child limited to ``limit_mb``."""
    import numpy as np
    from . import cad_memory
    buffer = io.BytesIO()
    np.savez(buffer, num_nodes=np.int64(num_nodes), tets=np.asarray(tets, dtype=np.int32),
             held=np.asarray(held, dtype=np.int64), work=np.bool_(work), modes=np.bool_(modes),
             components=np.asarray(components, dtype=np.int64),
             **({} if nodes is None else dict(nodes=np.asarray(nodes, dtype=float))))
    try:
        proc = cad_memory.popen([sys.executable, "-m", __spec__.name], limit_mb, stdin=subprocess.PIPE,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)})
        try:
            stdout, stderr = proc.communicate(buffer.getvalue(), timeout=REFEREE_TIMEOUT_S if timeout is None
                                              else timeout)
        except subprocess.TimeoutExpired:
            proc.kill()
            proc.communicate()
            return dict(error="the referee exceeded its time limit")
    except OSError as exc:
        return dict(error=f"{type(exc).__name__}: {exc}")
    lines = [line for line in stdout.decode(errors="replace").splitlines() if line.strip()]
    if lines:
        try:
            answer = json.loads(lines[-1])
        except ValueError:
            answer = None
        if isinstance(answer, dict) and ("entries" in answer or "numbers" in answer or "capped" in answer or "error" in answer):
            return answer
    if cad_memory.child_failure(proc.returncode, stderr, limit_mb) is not None:
        return dict(capped="blas_allocation")
    tail = (stderr.decode(errors="replace").strip().splitlines() or [""])[-1][:160]
    return dict(error=f"the referee ended with code {proc.returncode}" + (f": {tail}" if tail else ""))


def _say(answer):
    sys.stdout.write(json.dumps(answer, separators=(",", ":")) + "\n")
    sys.stdout.flush()


def _child():
    from . import cad_memory
    cad_memory.enter_child(lambda mechanism=None: _say(dict(capped=mechanism or "watchdog")))
    import numpy as np
    data = np.load(io.BytesIO(sys.stdin.buffer.read()))
    from simcase import dense_factor_counts_p2, factor_counts_estimate, factor_entries_estimate_p2, modes_factor_counts
    try:
        args = (int(data["num_nodes"]), data["tets"], data["held"])
        if "modes" in data.files and bool(data["modes"]):
            counts = modes_factor_counts(data["nodes"], *args[1:],
                                         data["components"] if "components" in data.files else ())
        elif "work" in data.files and bool(data["work"]):
            counts = factor_counts_estimate(*args)
        else:
            counts = dense_factor_counts_p2(data["nodes"], *args[1:]) if "nodes" in data.files else None
            if counts is None:
                counts = dict(entries=factor_entries_estimate_p2(*args))
    except MemoryError:
        mechanism = cad_memory.BACKSTOPS.get(cad_memory.backend())
        _say(dict(capped=mechanism) if mechanism else dict(error="MemoryError"))
        return
    except Exception as exc:              # anything else the factorization raises is the referee's failure
        _say(dict(error=f"{type(exc).__name__}: {(str(exc).splitlines() or [''])[0][:160]}"))
        return
    _say({k: (v if isinstance(v, str) else float(v) if k == "multiplications" else int(v)) for k, v in counts.items()})


if __name__ == "__main__":
    _child()
