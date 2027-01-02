# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The expected peak memory of a Studio CAD solve (cad_document_v12.md section 8 and section 15).

The model is an upper envelope fitted to 66 measured runs (tests/simcase/data/cad_memory_calibration.json:
five fixtures at three mesh sizes as steady heat, transient heat (10 steps), electric and structural, and the
beam and the bimetal strip also as cantilevers; the peak resident memory of the solve child), in MB:

    memory_mb = BASE_MB + SLOPES[kind] * tetrahedra / 1000
                (+ HISTORY_MB * max(0, steps - CALIBRATED_STEPS) * nodes for a transient heat solve)

a run of several solves (a Joule study: electric and heat; a thermo-structural study: its heat solve and the
structure) taking the largest. The structural slope covers both of galerkin's paths for the 3D elastic
equilibrium: conjugate gradients (more than 10 000 free components and supports reaching no farther than
3.5 of the smallest extent) and the direct factorization otherwise, measured on the two elongated
cantilevers; a compact model on the direct path has not been measured, and every run was measured on
one processor (Intel model 173) under Linux. Before meshing, the tetrahedra are
``ESTIMATE_FACTOR`` times ``cad_mesh.estimate_tetrahedra`` (the largest ratio of actual to estimate measured)
and the nodes ``NODES_PER_TETRAHEDRON`` times them (the largest ratio measured); after meshing, the actual
counts.
"""

import functools
import math

#: MB, the solve child's resident memory before the mesh grows: the smallest runs measured 115 to 121 MB on the
#: calibration's Intel processor and 138.5 to 141.2 MB on CI's runner (AMD EPYC 9V74), where every run measured
#: about 17 to 22 MB more than on Intel; the largest, rounded up to 5 MB
BASE_MB = 145.0
#: cad_document_v17.md section 6, fitted on tests/simcase/data/cad_memory_modes.json, kept apart from SLOPES so that no
#: other kind's model changes. A modes study's memory line refuses (before meshing at MODES_ESTIMATE_FACTOR times the
#: expected tetrahedra, after meshing at the mesh's count), so it is the low side:
#: ``base + slope T / 1000`` MB with the smallest (measured MB - base) per 1000 tetrahedra over the runs of more than
#: 5000 tetrahedra, rounded down at the third decimal, so that no measured run is refused by it; the count before the
#: factorization (cad_fill.modes_check) refuses the rest. The advice (``path_mb``, never a refusal) is the high side:
#: every measured run at or below 0.95 of it. The time slope is s per 1000 tetrahedra over TIME_BASE_S, the largest over
#: the whole runs of more than 5000 tetrahedra, rounded up at the third decimal
MODES_MEMORY = {"modes": (145.0, 1.803), "modes_p2": (145.0, 57.14)}
MODES_ADVICE = {"modes": (145.0, 10.095), "modes_p2": (145.0, 109.88)}
MODES_TIME_SLOPES = {"modes": 0.281, "modes_p2": 1.885}
#: cad_document_v17.md section 17.10: a buckling study's own figures by section 6's rules, kept apart from the modes ones
#: (neither is used for the other): fitted on the 16 second-order engine runs of more than 5000 tetrahedra in
#: studies/cad_buckling_results.jsonl (one thread, the prestress solved in the engine), 6,626 to 152,651 tetrahedra. The
#: memory line the smallest (MB - base) per 1000 tetrahedra rounded down (57.205, the column at 2.5 mm), the advice every
#: run at or below 0.95 of it (81.028, the column at 1.25 mm)
BUCKLING_MEMORY = {"buckling_p2": (145.0, 57.205)}
BUCKLING_ADVICE = {"buckling_p2": (145.0, 81.028)}
#: s per 1000 tetrahedra of a buckling study's search after its prestress, which takes the order 2 structure's line
#: (``time_s``): the largest search s per 1000 tetrahedra of the nine runs of tests/simcase/data/cad_buckling_phases.json
#: (the 40 x 20 mm section at 2 mm, 107,011 tetrahedra, 262.8 s), rounded up at the third decimal. Not measured above
#: 115,461 tetrahedra
BUCKLING_SEARCH_SLOPE = 2.456
#: MB per 1000 tetrahedra, by kind of solve: the largest (measured MB - 115) per 1000 tetrahedra over the
#: runs of more than 5000 tetrahedra, rounded up at the third decimal, so that every measured run is at or below
#: its line (fitted with the first base, 115 MB; a larger base keeps every run below)
SLOPES = {"steady_heat": 1.851, "transient_heat": 2.493, "electric": 3.262, "structural": 9.061}
#: cad_document_v16.md section 15.6: the solves at element_order 2 (ten-node tetrahedra), MB per 1000 tetrahedra by
#: the same rule over the order 2 runs of tests/simcase/data/cad_memory_calibration_p2.json (each run's measured MB
#: less the smallest order 1 run measured with it, so that the base is the order 1 model's); a thermo_structural
#: study's own steady heat is ``steady_heat_p2`` (measured as the whole thermo_structural run, its peak)
#: The structure's slope is that of the runs the two-level AMG cycle solves (tests/simcase/data/
#: cad_order2_two_level.json: 20.3 to 24.0 on public parts, NIST FTC-11 AP242 the largest), above the 20.522 of the
#: diagonal iteration without PyAMG, which it covers too; a run whose solve factors is covered by memory_mb's
#: factorization term
SLOPES_P2 = {"steady_heat_p2": 20.759, "structural_p2": 23.969,
             # cad_document_v16.md section 28.5: the steady heat run at order 2, iterated (the line the user chose
             # on 2026-12-25): 11 runs of 51,296 to 757,690 tetrahedra peaked at 0.85 to 0.89 of it, 6.60 the least
             # slope that keeps every one at 0.90; a thermo_structural study's own heat keeps steady_heat_p2
             "heat_run_order2": 6.7}
#: MB, the base of the order 2 lines and of the factorization's term in a run's estimate: a multi-body chip
#: package of 1,531 tetrahedra (thermo_structural, factored) peaked at 199.7 MB where BASE_MB's line gives 176.9,
#: and one of 2,523 at 238.4 MB, 0.97 of the factorization's model; the excess (167.9 MB at the first, its line
#: less the slope) plus the 22 MB that CI's runner measures above the calibration's processor (BASE_MB), rounded up
#: to 5 MB. Every measured order 2 run is then at most 0.90 of its estimate (tests/simcase/data/
#: cad_memory_route_p2.json and cad_memory_calibration_p2.json)
BASE_MB_P2 = 190.0
#: MB per 1000 tetrahedra of an order 2 structure iterated with AMG (where PyAMG loads), in the advice only: its
#: hierarchy adds to the iteration's memory, which SLOPES_P2 (fitted when the iteration used the diagonal) leaves
#: out. By the rule of BASE_MB_P2: every accepted AMG run measured is at most 0.90 of BASE_MB_P2 + s T / 1000
#: (17 runs of the calibration's fixtures need s = 32.3, the job route's runs, among them a multi-body chip package
#: at h 0.2, need 35.5; tests/simcase/data/cad_memory_amg_p2.json). The refusing memory_mb keeps SLOPES_P2: with
#: this slope a 4,096 MB limit would refuse a 112,416-tetrahedron cantilever that peaked at 3,282 MB, and a 2,048
#: MB one a 56,023-tetrahedron beam at 1,658 to 1,732 MB; a run that outgrows the refusing line is stopped by the
#: watchdog and solved again (section 15.4)
AMG_SLOPE_P2 = 36.0
#: section 15.6 and mechanics.thermoelastic3d (Limitations): the displacement unknowns of an order 2 solve, at most
MAXIMUM_UNKNOWNS_P2 = 820_000
#: an order 2 structure's unknowns per tetrahedron, at least. 3 (N + E) = 3 T + 6 N + 1.5 B - 3 chi (Euler's relation, B the
#: boundary triangles), and N is at least T / 6.75 where on average at most 27 tetrahedra meet at a vertex, as in a
#: Delaunay mesh of random points; 269 meshes have 4.25 or more
LEAST_UNKNOWNS_PER_TETRAHEDRON = 3.88
#: section 15.4: the peak memory of factoring an order 2 elastic system of n unknowns, ADVICE_BASE_MB + c n^e MB,
#: (c, e) set so that every factorization of tests/simcase/data/cad_factor_calibration_p2.json is at or below 0.95
#: of it; the most compact body measured (a curved cylinder, 9379 MB at 139,968 unknowns) sets it, a slender one
#: fills about half as much at the same memory
FACTOR_P2 = (6.269e-7, 2.0)


def factor_mb_p2(unknowns):
    """Section 15.4: the expected peak memory in MB of factoring an order 2 elastic system of ``unknowns``."""
    c, e = FACTOR_P2
    return ADVICE_BASE_MB + c * float(unknowns) ** e


def factor_term_mb_p2(unknowns):
    """The factorization's memory in a run's estimate, MB: ``factor_mb_p2`` on the order 2 base (``BASE_MB_P2``
    in place of ``ADVICE_BASE_MB``), at most the memory limit. The
    factorization runs only where its check (``cad_fill.check``: the smaller of that model and the referee's
    count of the factor's entries) fits the limit, so the limit bounds it even where the model alone is above
    it (an imported part of 215,313 unknowns: about 29 GB by the model, 1,658 MB factored)."""
    return min(factor_mb_p2(unknowns) + BASE_MB_P2 - ADVICE_BASE_MB, float(limit_mb()))
#: the steps of the transient calibration runs, which the transient slope includes
CALIBRATED_STEPS = 10
#: MB per node and step of a transient solve's temperature history (8 bytes)
HISTORY_MB = 8e-6
#: before meshing: actual / estimated tetrahedra, at most: the largest ratio of the calibration meshes
#: rounded up at the second decimal (measured 0.789 .. 1.854, the top bimetal at h 2, with the MQ4 mesher
#: kernel; data/cad_memory_calibration.json)
ESTIMATE_FACTOR = 1.86
#: the same for the time of a run that solves once on one mesh (``solves_once``), in place of ``ESTIMATE_FACTOR``: the 20 %
#: by which one part's time differed between two runs (510 and 619 s), a maintainer decision. At the count alone the 56 public
#: runs of tests/simcase/data/cad_time_public_parts.json took at most 0.86 times their line, and 12 public parts at order 2 at
#: most 1.16 times. A coupled loop and a run on several meshes, not measured, keep ``ESTIMATE_FACTOR``
TIME_FACTOR = 1.2
#: cad_document_v17.md section 6: a modes study's memory before meshing, the figure that refuses, is taken at this factor of
#: the expected tetrahedra in place of ESTIMATE_FACTOR, so that its low-side line refuses no part that fits: the smallest
#: actual / estimated ratio, of the calibration meshes (0.789, above) and of the 13 meshed CAD parts of
#: tests/simcase/data/cad_memory_modes.json (0.738, nist_ctc_01 at D/10), rounded down at the second decimal. Its advice
#: keeps ESTIMATE_FACTOR, and after meshing the mesh's own count is taken
MODES_ESTIMATE_FACTOR = 0.73
#: and for the memory of a first-order structure that is solved once on one mesh, alone or after its heat, a maintainer decision:
#: at most 0.94 times the line at the count alone over the public runs. With it that line reaches 8,192 MB at 740,000 expected
#: tetrahedra and 8,300 MB at a structure's element limit (cad_mesh.STRUCTURE_LIMIT), so under a limit of that size or more it stops
#: none of those before meshing; the watchdog stops a run that passes the limit
FIRST_ORDER_MEMORY_FACTOR = 1.2
#: cad_document_v16.md section 28.5, the user's decision of 2026-12-25: the steady heat run at order 2 (solved once on one
#: mesh) is taken before meshing at this factor of the count too, not ESTIMATE_FACTOR: its line, 190 MB + 6.7 MB per 1000
#: tetrahedra, then reaches the default 8,192 MB at about 995,000 counted tetrahedra, above the heat run's element limit,
#: so it stops none of those before meshing; the run's memory after meshing is still taken at the mesh's own count
HEAT_RUN_ORDER2_MEMORY_FACTOR = FIRST_ORDER_MEMORY_FACTOR
#: before meshing, a curved study (cad_document_v16.md section 17): its mesh's tetrahedra over the straight mesh's of
#: the same part and size, at most: the largest measured, rounded up at the second decimal. 35 meshes: 827-9999-907 at
#: D/15 with its default tolerance 2,451 against 2,221 (1.104), at D/20 1.087, D/25 to D/50 1.049 down to 1.008, and at
#: D/20 with tolerances of 0.0716 to 0.02 mm 1.067 down to 1.000; chip packages of 4 to 12 bumps 1.000 to 1.015;
#: nist_ftc_11 1.007 to 1.016; nist_ftc_09, ftc_10, stc_06, stc_09 and ctc_05 1.000 to 1.001. The ratio is largest
#: on small meshes. Curved meshes split elements with two faces on one round face
CURVED_TETRAHEDRA = 1.11
#: before meshing: nodes per tetrahedron, at most (measured 0.205 .. 0.343)
NODES_PER_TETRAHEDRON = 0.35
#: cad_document_v16.md section 31: the default limit for one solve, as a share of the memory this server can use
#: (``cad_worker_memory.memory_mb``); OPENPHYSICS_CAD_MEMORY_LIMIT_MB sets another
LIMIT_SHARE = 0.75
#: MB, the default limit where that memory cannot be read
DEFAULT_LIMIT_MB = 8192
LIMIT_VARIABLE = "OPENPHYSICS_CAD_MEMORY_LIMIT_MB"


def limit_mb():
    """The server's memory limit for one solve: ``OPENPHYSICS_CAD_MEMORY_LIMIT_MB`` (a positive whole number of
    MB) when set, else ``default_limit_mb``. Whole, so that a refusal's estimate rounded up to whole MB gives the
    same verdict as the unrounded value (cad_document_v12.md section 8). A solve child is given its server's limit in
    that variable (``child_environment``), so that what refuses, watches and chooses in one run is one number."""
    import os
    text = os.environ.get(LIMIT_VARIABLE)
    if text is None or not text.strip():
        return default_limit_mb()
    value = float(text)
    if not (value > 0 and value.is_integer()):
        raise ValueError(f"{LIMIT_VARIABLE} must be a positive whole number of MB, got {text!r}")
    return int(value)


@functools.lru_cache(maxsize=1)
def default_limit_mb():
    """``LIMIT_SHARE`` of the computer's memory, or of the container's limit where that is smaller, in whole MB;
    ``DEFAULT_LIMIT_MB`` where it cannot be read. Read once: a server keeps one limit from its first request on."""
    from . import cad_worker_memory
    memory = cad_worker_memory.memory_mb()
    return DEFAULT_LIMIT_MB if memory is None else max(1, int(LIMIT_SHARE * memory))


def child_environment(limit):
    """The environment of a solve child that is held to ``limit`` MB: this process's, with the limit as the setting the
    child reads (``limit_mb``) and this process's import path."""
    import os
    import sys
    return {**os.environ, LIMIT_VARIABLE: str(int(limit)), "PYTHONPATH": os.pathsep.join(sys.path)}


def machine_mb():
    """The machine's physical memory in MB where the platform reports it (``os.sysconf``: Linux, macOS), else None."""
    import os
    try:
        pages, size = os.sysconf("SC_PHYS_PAGES"), os.sysconf("SC_PAGE_SIZE")
    except (AttributeError, ValueError, OSError):
        return None
    return pages * size / 2 ** 20 if pages > 0 and size > 0 else None


def solve_kinds(study, heat=None, element_order=1):
    """The kinds of solve a run does (keys of ``SLOPES``): ``study`` None for the steady heat run, at
    ``element_order`` 2 its kind of cad_document_v16.md section 28 (not ``second_order``: the heat run has no limit
    of unknowns, section 15.6); ``heat`` the study a thermo_structural study names (None: its steady heat)."""
    if study is None:
        return ["heat_run_order2"] if element_order == 2 else ["steady_heat"]
    kind = study["kind"]
    if kind == "transient_heat":
        return ["transient_heat"]
    if kind == "electric":
        return ["electric"]
    if kind == "joule":
        return ["electric", "transient_heat" if "time" in study else "steady_heat"]
    if kind in ("structural", "thermo_structural") and int(study.get("element_order", 1)) == 2:
        # section 15.3: an order 2 study solves its own steady heat (a named heat study is refused)
        return ["structural_p2"] if kind == "structural" else ["steady_heat_p2", "structural_p2"]
    if kind == "structural":
        return ["structural"]
    if kind == "modes":                                  # cad_document_v17.md section 6: its own model, by order
        return ["modes_p2"] if int(study.get("element_order", 1)) == 2 else ["modes"]
    if kind == "buckling":                               # cad_document_v17.md section 17.10: order 2 only (17.4)
        return ["buckling_p2"]
    if kind == "thermo_structural":
        return [*solve_kinds(heat), "structural"]
    raise ValueError(f"no memory model for a {kind} study")


def second_order(kinds):
    """Whether ``kinds`` (``solve_kinds``) are a study's solves at element_order 2."""
    return any(k.endswith("_p2") for k in kinds)


#: section 15.6: the order 2 unknowns before meshing, UNKNOWNS_PER_ESTIMATE e + UNKNOWNS_PER_ESTIMATE_SURFACE e^(2/3)
#: from cad_mesh.estimate_tetrahedra's e: the volume's and the surface's share of the vertices and edges, set so that
#: every order 2 mesh of data/cad_memory_calibration_p2.json (15 meshes, estimates 659 to 120,960) has at most as
#: many (measured 1.00 to 2.41 times fewer; 1.11 to 1.26 times above an estimate of 50,000). The version 12 counts
#: before meshing (ESTIMATE_FACTOR, NODES_PER_TETRAHEDRON) give 3 (N + (N + T)) = 9.486 e, which was 2.2 to 2.7 times
#: the count above 50,000 and 0.91 times it on the coarsest mesh
UNKNOWNS_PER_ESTIMATE = 2.5
UNKNOWNS_PER_ESTIMATE_SURFACE = 91.81


def unknowns_before_meshing(estimate):
    """Section 15.6: the displacement unknowns of an order 2 solve, from above, from the expected tetrahedra
    ``estimate`` (``cad_mesh.estimate_tetrahedra``)."""
    e = float(estimate)
    return UNKNOWNS_PER_ESTIMATE * e + UNKNOWNS_PER_ESTIMATE_SURFACE * e ** (2.0 / 3.0)


def steps_of(study, heat=None):
    """The time steps of the transient heat solve a run does (0 without one)."""
    timed = heat if study is not None and study["kind"] == "thermo_structural" else study
    return int(timed["time"]["steps"]) if timed is not None and "time" in timed else 0


#: section 15.4: a mesh's edges are at most EDGES_PER_NODE_AND_TETRAHEDRON times its nodes plus tetrahedra (measured
#: 1.058 to 1.215 over the order 2 calibration meshes, rounded up at the second decimal), so that the memory model's
#: factorization term counts the unknowns from above when only the nodes and tetrahedra are known
EDGES_PER_NODE_AND_TETRAHEDRON = 1.22


def memory_mb(kinds, tetrahedra, nodes, steps=0, unknowns=None, path=None):
    """The expected peak memory in MB of a run of the solves ``kinds`` on ``tetrahedra`` and ``nodes``. At order 2
    the structure's line, and the memory of the factorization that may follow an iteration that is not accepted
    (section 15.4): ``factor_mb_p2`` of ``unknowns``, else of 3 (N + 1.22 (N + T)) from above, at most the memory
    limit (``factor_term_mb_p2``). ``path`` ``"iterative"`` leaves that factorization out (the memory when the
    iteration is accepted); the refusals never pass it, and the factorization's term never refuses."""
    peak = 0.0
    for kind in kinds:
        if kind in MODES_MEMORY or kind in BUCKLING_MEMORY:     # cad_document_v17.md sections 6 and 17.10
            base, slope = {**MODES_MEMORY, **BUCKLING_MEMORY}[kind]
            peak = max(peak, base + slope * tetrahedra / 1000.0)
            continue
        value = (BASE_MB_P2 + SLOPES_P2[kind] * tetrahedra / 1000.0 if kind in SLOPES_P2
                 else BASE_MB + SLOPES[kind] * tetrahedra / 1000.0)
        if kind == "structural_p2":
            n = unknowns if unknowns is not None else 3.0 * (nodes + EDGES_PER_NODE_AND_TETRAHEDRON * (nodes + tetrahedra))
            if path != "iterative":
                value = max(value, factor_term_mb_p2(n))
        if kind == "transient_heat":
            value += HISTORY_MB * max(0, int(steps) - CALIBRATED_STEPS) * nodes
        peak = max(peak, value)
    return peak


#: cad_document_v12.md section 15 (correction of stage 7b) and v14 section 9: the advisory memory, never a refusal.
#: The direct solver's fill (SuperLU's factor entries) is predicted as F = c * n_free ** FILL_EXPONENT, with c set
#: by the most compact body measured so that every measured run is at or below 0.95 of the prediction (electric:
#: a 10 mm cube, largest F / n^1.65 1.708; structural: an 18 x 18 x 5 mm slab held on one edge, 1.531; since
#: stage 7d the structural fill is the largest of STRUCTURAL_FILL_TERMS, fill_entries)
FILL_EXPONENT = 1.65
FILL_COEFFICIENTS = {"electric": 1.80, "structural": 1.62}
#: v12 section 15, correction of stage 7d: the structural fill on a cube (F / n^1.65 rising 1.98 to 2.31 from about
#: 16 000 to 97 000 free unknowns) is the largest of (coefficient, exponent) terms: the slab's 1.62 n^1.65 kept,
#: 0.94 n^1.733 (the largest measured F / n^1.733, 0.891, over 0.95) and 0.49 n^1.789 (the fit over the cube's
#: three largest points, 0.465, over 0.95) for the steeper rise beyond the measured range
STRUCTURAL_FILL_TERMS = ((1.62, 1.65), (0.94, 1.733), (0.49, 1.789))
#: MB on a direct path: ADVICE_BASE_MB + DIRECT_SLOPE * T / 1000 + FACTOR_MB_PER_ENTRY * F
ADVICE_BASE_MB = 145.0
DIRECT_SLOPE = 3.0
FACTOR_MB_PER_ENTRY = 14e-6
#: MB on the structural conjugate-gradient path: ADVICE_BASE_MB + CG_SLOPE * T / 1000
CG_SLOPE = 7.0
#: galerkin solves the 3D elastic equilibrium iteratively only above this many free components
ITERATIVE_ABOVE = 10_000
#: v14 section 9: a coupled run holds its parts at once: ADVICE_BASE_MB + COUPLED_FACTOR * sum(SLOPES) * T / 1000
#: over the parts it solves (every measured coupled run at most 0.95 of it; 2.49 since a steel run at h 0.31 mm
#: peaked at 4918 MB, 1.05 times the earlier 2.24)
COUPLED_FACTOR = 2.49
#: v14 section 9, "Results kept per saved interval": a coupled thermo-elastic run's coupled sum adds
#: (KEPT_PER_INTERVAL * max(0, n - KEPT_FREE) + KEPT_PER_STEP * max(0, N - KEPT_FREE)) * T / 1000 MB, n its saved
#: intervals, N its steps and T the structure's tetrahedra (h 0.31 mm without the elastic factorization kept:
#: 0.339 MB per 1000 tetrahedra per saved interval; h 0.6 mm with it kept: 0.173 per kept result, 0.017 per step)
KEPT_PER_INTERVAL = 0.34
KEPT_PER_STEP = 0.02
#: the saved intervals and steps the factor 2.49 was fitted on, which the coupled sum already includes
KEPT_FREE = 10


def fill_entries(kind, free):
    """The direct solver's predicted factor entries F for ``free`` unknowns (v12 section 15): electric
    ``1.80 n^1.65``; structural, since stage 7d, the largest of ``STRUCTURAL_FILL_TERMS``."""
    n = float(free)
    if kind == "structural":
        return max(c * n ** e for c, e in STRUCTURAL_FILL_TERMS)
    return FILL_COEFFICIENTS[kind] * n ** FILL_EXPONENT


def direct_mb(kind, tetrahedra, free):
    """The per-path term on galerkin's direct path (SuperLU) for ``free`` unknowns, in MB."""
    fill = fill_entries(kind, free)
    return ADVICE_BASE_MB + DIRECT_SLOPE * tetrahedra / 1000.0 + FACTOR_MB_PER_ENTRY * fill


def cg_mb(tetrahedra):
    """The per-path term on the structural conjugate-gradient path, in MB."""
    return ADVICE_BASE_MB + CG_SLOPE * tetrahedra / 1000.0


def path_mb(kind, tetrahedra, nodes, path=None):
    """The per-path term of one solve before meshing in MB, or None for a kind without one (heat): the free
    unknowns are bounded by the nodes (electric) or three times them (structural), and a structural solve
    above ``ITERATIVE_ABOVE`` of them takes the larger of the direct and conjugate-gradient terms, its path
    depending on the support reach, which is not known before meshing. ``path`` ``"iterative"`` or
    ``"direct"`` takes that path's term alone for such a solve. The electric term is the factorization's also where
    galerkin iterates first (a large body that takes long to factorize): the factorization follows an iteration that is not accepted."""
    if kind in MODES_ADVICE or kind in BUCKLING_ADVICE:     # cad_document_v17.md sections 6 and 17.10: the high side
        base, slope = {**MODES_ADVICE, **BUCKLING_ADVICE}[kind]
        return base + slope * float(tetrahedra) / 1000.0
    if kind == "electric":
        return direct_mb(kind, tetrahedra, nodes)
    if kind != "structural":
        return None
    free = 3.0 * nodes
    if free <= ITERATIVE_ABOVE:
        return direct_mb(kind, tetrahedra, free)
    if path == "iterative":
        return cg_mb(tetrahedra)
    if path == "direct":
        return direct_mb(kind, tetrahedra, free)
    return max(direct_mb(kind, tetrahedra, free), cg_mb(tetrahedra))


def kept_mb(saved_intervals, steps, tetrahedra):
    """v14 section 9, "Results kept per saved interval": what a coupled thermo-elastic run keeps beyond the
    10 saved intervals and 10 steps the coupled sum was fitted on, in MB, for ``saved_intervals`` (the saved
    times after the initial one), ``steps`` and the structure's ``tetrahedra``. It only adds."""
    return (KEPT_PER_INTERVAL * max(0, int(saved_intervals) - KEPT_FREE)
            + KEPT_PER_STEP * max(0, int(steps) - KEPT_FREE)) * tetrahedra / 1000.0


def coupled_mb(kinds, tetrahedra, kept=None):
    """v14 section 9: a coupled run's parts held at once, in MB; ``kept`` ``(saved intervals, steps)`` of a
    coupled thermo-elastic run adds ``kept_mb`` on these tetrahedra (the structure's)."""
    value = ADVICE_BASE_MB + COUPLED_FACTOR * sum(SLOPES[k] for k in kinds) * tetrahedra / 1000.0
    return value + (kept_mb(*kept, tetrahedra) if kept is not None else 0.0)


def path_undecided(kinds, tetrahedra, nodes):
    """Whether a run's structure may be solved by iteration or by factorization, which only the mesh and its
    supports decide: at order 1 a structural solve above ``ITERATIVE_ABOVE`` free unknowns (3 N from above);
    at order 2 every structural solve, whose factorization fallback (section 15.4) runs wherever its check fits
    the memory limit, which only the mesh decides."""
    if "structural" in kinds and 3.0 * nodes > ITERATIVE_ABOVE:
        return True
    return "structural_p2" in kinds


def solve_shares(kinds, tetrahedra, nodes, once):
    """``before_meshing``'s counts of each solve, ``[(kinds, tetrahedra, nodes)]``: a first-order structure solved ``once``
    (``cad_study.solves_once``) at ``FIRST_ORDER_MEMORY_FACTOR`` times the count, apart from the heat before it; else all
    together at the counts given."""
    if once and kinds == ["heat_run_order2"]:
        share = HEAT_RUN_ORDER2_MEMORY_FACTOR / ESTIMATE_FACTOR      # cad_document_v16.md section 28.5
        return [(kinds, share * tetrahedra, share * nodes)]
    if not once or "structural" not in kinds:
        return [(kinds, tetrahedra, nodes)]
    share, heat = FIRST_ORDER_MEMORY_FACTOR / ESTIMATE_FACTOR, [k for k in kinds if k != "structural"]
    return [(heat, tetrahedra, nodes)] * bool(heat) + [(["structural"], share * tetrahedra, share * nodes)]


def advice_paths_mb(kinds, tetrahedra, nodes, steps=0, coupled=False, kept=None, once=False):
    """``(iterative, direct)``: ``advice_mb`` on each path of a structure whose path is not decided before
    meshing (``path_undecided``), else None. Their larger is ``advice_mb``."""
    if not path_undecided(kinds, tetrahedra, nodes):
        return None
    return tuple(advice_mb(kinds, tetrahedra, nodes, steps, coupled, kept, path=p, once=once) for p in ("iterative", "direct"))


def amg_line_mb(kinds, tetrahedra):
    """The advice's line of an order 2 structure iterated with AMG, ``BASE_MB_P2 + AMG_SLOPE_P2 T / 1000`` MB, where
    the solve is one and PyAMG loads (``simcase.amg_available``); None otherwise (the diagonal's line is
    ``memory_mb``'s)."""
    if "structural_p2" not in kinds:
        return None
    from simcase import amg_available
    return BASE_MB_P2 + AMG_SLOPE_P2 * float(tetrahedra) / 1000.0 if amg_available() else None


def advice_mb(kinds, tetrahedra, nodes, steps=0, coupled=False, kept=None, path=None, once=False):
    """The advisory memory of a run before meshing in MB (v12 section 15, v14 section 9): the largest of
    ``memory_mb``, the per-path term of each of its solves (``path_mb``) and, for a coupled run,
    ``coupled_mb`` (with ``kept``, a coupled thermo-elastic run's ``(saved intervals, steps)``). Advice only:
    nothing is refused for it. The estimate route never has a mesh, so the after-meshing form of the per-path
    term (the real free unknowns and path) is not computed. ``path`` (``"iterative"``, ``"direct"``) takes
    that path of a structure whose path is not decided (``advice_paths_mb``). An order 2 structure iterated with
    AMG adds its line (``amg_line_mb``) on every path: the factorization, where it follows, follows the iteration.
    ``once`` takes each solve at its own counts (``solve_shares``), as ``expected_memory_mb`` does; whether the path is
    decided is still read at the counts given, which the mesh may reach."""
    if once and "structural" in kinds:
        paths = ("iterative", "direct") if path is None and path_undecided(kinds, tetrahedra, nodes) else (path,)
        return max(advice_mb(*share, steps, path=p) for share in solve_shares(kinds, tetrahedra, nodes, once) for p in paths)
    values = [memory_mb(kinds, tetrahedra, nodes, steps, path=path)]
    amg = amg_line_mb(kinds, tetrahedra)
    if amg is not None:
        values.append(amg)
    for kind in kinds:
        term = path_mb(kind, tetrahedra, nodes, path)
        if term is not None:
            values.append(term)
    if coupled:
        values.append(coupled_mb(kinds, tetrahedra, kept))
    return max(values)


def advice_paths_meshes(meshes, steps=0, coupled=False, kept=None, once=False):
    """``advice_paths_mb`` of a run on several meshes (``advice_meshes``): None unless a mesh's structure has an
    undecided path."""
    if not any(path_undecided(kinds, t, n) for kinds, t, n in meshes):
        return None
    return tuple(advice_meshes(meshes, steps, coupled, kept, path=p, once=once) for p in ("iterative", "direct"))


def advice_meshes(meshes, steps=0, coupled=False, kept=None, path=None, once=False):
    """The advisory memory of a run on several meshes (cad_document_v15.md section 8), in MB: ``meshes`` each
    mesh's ``(kinds, tetrahedra, nodes)``. Parts on one mesh are solved in turn on the same arrays and take the
    largest of their terms, as ``advice_mb`` does; a run holds its meshes at once, so the meshes' terms above
    the base add, the base counted once (one process). The largest of that, the largest mesh's ``memory_mb``
    and, for a coupled run, the coupled sum with each part's slope times its own mesh's tetrahedra (with
    ``kept``, ``kept_mb`` on the structure's mesh). ``once``: a study that lists its bodies, each solve at its own counts
    (``solve_shares``)."""
    total = ADVICE_BASE_MB + sum(advice_mb(kinds, t, n, steps, path=path, once=once) - ADVICE_BASE_MB for kinds, t, n in meshes)
    values = [total, max(memory_mb(*share, steps, path=path) for mesh in meshes for share in solve_shares(*mesh, once))]
    if coupled:
        held = ADVICE_BASE_MB + COUPLED_FACTOR * sum(SLOPES[k] * t for kinds, t, _ in meshes for k in kinds) / 1000.0
        if kept is not None:
            held += sum(kept_mb(*kept, t) for kinds, t, _ in meshes if "structural" in kinds)
        values.append(held)
    return max(values)


def before_meshing(estimate):
    """``(tetrahedra, nodes)`` for the memory model from the expected tetrahedron count."""
    tetrahedra = ESTIMATE_FACTOR * float(estimate)
    return tetrahedra, NODES_PER_TETRAHEDRON * tetrahedra


def expected_time_s(kinds, estimate, steps=0, once=False, contact=False):
    """``time_s`` before meshing, from the expected tetrahedra ``estimate``: times ``TIME_FACTOR`` where the study solves
    ``once`` (``cad_study.solves_once``), else ``ESTIMATE_FACTOR``; ``contact``: the structure solves pairs in contact."""
    return time_s(kinds, (TIME_FACTOR if once else ESTIMATE_FACTOR) * float(estimate), steps, contact)


#: cad_document_v17.md section 6: what a modes study takes beyond its line, whose factor grows faster than the count:
#: ``(a + b v) g`` s, v the share of the count that the volume gives (near 0 for thin parts, 0.9 for a cube) and g straight
#: between the points of the count. (a, b, points) by kind, set on 35 runs of tests/simcase/data/cad_modes_time.json and then
#: run against six others. Order 2 was measured up to 68,000 counted tetrahedra and is not carried on past 65,000
MODES_TIME_BEYOND = {
    "modes": (12.0, 90.0, ((150_000, 0.0), (400_000, 0.6), (500_000, 1.15), (750_000, 2.5))),
    "modes_p2": (45.0, 160.0, ((20_000, 0.0), (40_000, 0.33), (65_000, 1.0)))}


def modes_time_s(kind, estimate, volume):
    """The expected wall time in s before meshing of a modes study of ``kind``, from the expected tetrahedra of the bodies it
    solves, ``estimate``, and their volume term ``volume``: its line (``expected_time_s``) and ``MODES_TIME_BEYOND``."""
    a, b, points = MODES_TIME_BEYOND[kind]
    share = 0.0
    for (low, g), (high, h) in zip(points, points[1:]):
        if estimate > low:
            share = g + (h - g) * (min(estimate, high) - low) / (high - low)
    return expected_time_s([kind], estimate, once=True) + (a + b * min(1.0, volume / estimate)) * share


#: cad_document_v16.md section 18.5: s per 1000 tetrahedra, at TIME_FACTOR times the count, of meshing the bodies that a
#: study leaves out, which no solve of it then covers: of the part of their count that the volume gives, and of the rest, near
#: surfaces, where the mesher refines longer. Above every run of tests/simcase/data/cad_left_out_mesh_time.json
LEFT_OUT_VOLUME_S = 0.10
LEFT_OUT_SURFACE_S = 0.46


def left_out_mesh_s(kinds, left_out, volume):
    """The time in s of meshing the ``left_out`` expected tetrahedra, ``volume`` of them their volume term, of the bodies that
    a study of ``kinds`` does not list. Zero with a heat part, which is solved on every body and has their meshing in its
    line, and at order 2, whose own line comes close to the time limit: this would add warnings of it."""
    if kinds not in (["structural"], ["modes"]):
        return 0.0
    left_out = max(0.0, left_out)
    volume = min(left_out, max(0.0, volume))
    return TIME_FACTOR * (LEFT_OUT_VOLUME_S * volume + LEFT_OUT_SURFACE_S * (left_out - volume)) / 1000.0


def expected_memory_mb(kinds, tetrahedra, nodes, steps=0, once=False):
    """``memory_mb`` before meshing, from ``before_meshing``'s counts, each solve at its own (``solve_shares``: a first-order
    structure solved ``once`` at ``FIRST_ORDER_MEMORY_FACTOR`` times the count). ``ESTIMATE_FACTOR`` can put an order 2
    mesh above every mesh that the unknowns' limit lets through; such a mesh is refused by its unknowns after meshing, so
    the structure is taken at no more tetrahedra than that limit can hold (section 15.6)."""
    if "structural_p2" in kinds:
        tetrahedra = min(tetrahedra, MAXIMUM_UNKNOWNS_P2 / LEAST_UNKNOWNS_PER_TETRAHEDRON)
    if kinds in (["modes"], ["modes_p2"], ["buckling_p2"]):    # cad_document_v17.md sections 6, 17.10: the low side's count
        share = MODES_ESTIMATE_FACTOR / ESTIMATE_FACTOR
        return memory_mb(kinds, share * tetrahedra, share * nodes, steps)
    return max(memory_mb(*share, steps) for share in solve_shares(kinds, tetrahedra, nodes, once))


def _refused(code, message, **params):
    return dict(ok=False, code=code, refused=message, params=params)


def before_meshing_refusal(estimate, kinds, steps=0, once=False, volume=None, graded_share=None):
    """CAD_MESH_LIMIT ``memory`` (section 8): the calibrated estimate of the solve's memory over the limit,
    from the expected tetrahedra (``once`` as in ``expected_memory_mb``); ``params`` ``{reason, estimate, limit}`` in MB.
    None when it fits. At
    element_order 2 (cad_document_v16.md section 15.6) CAD_MESH_LIMIT ``unknowns`` comes first: the estimated
    displacement unknowns over ``MAXIMUM_UNKNOWNS_P2``, ``params`` ``{reason, estimate, limit, element_order,
    tetrahedra}`` with ``tetrahedra`` the expected tetrahedra ``estimate`` rounded up, and ``volume_tetrahedra``
    the estimate's volume term ``volume`` (``cad_mesh.volume_tetrahedra``) rounded up when it is given. Their
    ratio says whether features rather than the mesh size set the count; ``graded_share``, the curved surfaces'
    share of the whole model's count (cad_document_v16.md section 21), says whether those features are curved
    surfaces, which the curve tolerance changes, or thin walls, which the mesh size does."""
    tetrahedra, nodes = before_meshing(estimate)
    if second_order(kinds):
        unknowns = unknowns_before_meshing(estimate)
        if unknowns > MAXIMUM_UNKNOWNS_P2:
            whole = math.ceil(unknowns)
            return _refused("CAD_MESH_LIMIT", f"Second-order elements would need about {whole:,} unknowns, over "
                            f"the {MAXIMUM_UNKNOWNS_P2:,} the solver takes; use a larger mesh size"
                            f"{'' if kinds == ['buckling_p2'] else ' or element order 1'}.", reason="unknowns", estimate=whole, limit=MAXIMUM_UNKNOWNS_P2, element_order=2,
                            tetrahedra=math.ceil(estimate),
                            **({} if volume is None else {"volume_tetrahedra": math.ceil(volume)}),
                            **({} if graded_share is None else {"graded_share": graded_share}))
    expected, limit = expected_memory_mb(kinds, tetrahedra, nodes, steps, once), limit_mb()
    if expected <= limit:
        return None
    # the estimate route's memory_mb: rounded up to whole MB; with a whole limit, ceil(x) > limit exactly when x > limit
    whole = math.ceil(expected)
    return _refused("CAD_MESH_LIMIT", f"The solve would need about {whole:,} MB, over the {limit:,} MB limit; "
                    "use a larger mesh size.", reason="memory", estimate=whole, limit=limit)


def after_meshing_refusal(kinds, tetrahedra, nodes, steps=0, edges=None):
    """CAD_RESULT_LIMIT ``memory`` (section 8): the model's memory from the mesh over the limit;
    ``params`` ``{reason, values, limit}`` in MB. None when it fits. At element_order 2, with ``edges`` (the
    split mesh's edges, its edge nodes), CAD_RESULT_LIMIT ``unknowns`` comes first: 3 (nodes + edges) over
    ``MAXIMUM_UNKNOWNS_P2`` (cad_document_v16.md section 15.6), ``params`` ``{reason, values, limit,
    element_order}``."""
    if second_order(kinds) and edges is not None:
        unknowns = 3 * (int(nodes) + int(edges))
        if unknowns > MAXIMUM_UNKNOWNS_P2:
            return _refused("CAD_RESULT_LIMIT", f"Second-order elements on this mesh have {unknowns:,} unknowns, "
                            f"over the {MAXIMUM_UNKNOWNS_P2:,} the solver takes; use a larger mesh size"
                            f"{'' if kinds == ['buckling_p2'] else ' or element order 1'}.", reason="unknowns", values=unknowns, limit=MAXIMUM_UNKNOWNS_P2,
                            element_order=2)
    unknowns = 3 * (int(nodes) + int(edges)) if second_order(kinds) and edges is not None else None
    expected, limit = memory_mb(kinds, tetrahedra, nodes, steps, unknowns), limit_mb()
    if expected <= limit:
        return None
    return _refused("CAD_RESULT_LIMIT", f"The solve on this mesh would need about {expected:,.0f} MB, over the "
                    f"{limit:,.0f} MB limit; use a larger mesh size.", reason="memory", values=expected, limit=limit)


#: s, a run's wall time before the mesh grows: the largest of the runs under 1100 tetrahedra (1.8 to 2.2 s)
TIME_BASE_S = 2.2
#: s per 1000 tetrahedra, by kind of solve: the largest (measured s - TIME_BASE_S) per 1000 tetrahedra over the
#: runs of more than 5000 tetrahedra (replay, meshing and solve, one process each), rounded up at the third
#: decimal. Steady heat's and the structure's are those of 30 public parts of up to 402,249 tetrahedra
#: (tests/simcase/data/cad_time_public_parts.json; the small parts of the calibration need 0.169 and 0.282).
#: Transient heat and electric are still the small parts'
TIME_SLOPES = {"steady_heat": 0.298, "transient_heat": 0.370, "electric": 0.281, "structural": 0.379}
#: cad_document_v17.md section 11.10: s per 1000 tetrahedra of a first-order structural solve with pairs in contact, in
#: place of the structure's. Its time grows faster than the mesh (the direct factor's and the contact's steps: two blocks
#: held each by its own face, 0.40 s per 1000 at 32,425 tetrahedra to 0.75 at 279,296; over its runs of more than 5000
#: tetrahedra, time - TIME_BASE_S ~ T^1.41; tests/simcase/data/cad_time_contact.json), so it is set where the warning
#: matters: that trend reaches the study time limit (900 s) at about 742,000 tetrahedra at 1.21 per 1000, and 1.22
#: keeps every run up to the limit under its line, above the measured ones (the smaller the run, the more). A pair held
#: by the contact alone took fewer steps and less time.
TIME_SLOPE_CONTACT = 1.22
#: the same at order 2, in place of the order 2 structure's: before meshing the route (the factor, or the iteration
#: without it, section 11.10) is not known, so the slower of the two at each measured size. The two blocks: the factor
#: 2.20, 2.78 and 4.68 s per 1000 tetrahedra at 12,060, 22,660 and 40,909 (growing as T^1.62, about 6.6 at 71,106), the
#: iteration 2.56, 3.29 and 3.84; the engine's pair held by the contact alone, 447 s of solve at 71,106 tetrahedra (about
#: 6.7 per 1000 with the rest of a run). So 6.7; not measured above 71,106 tetrahedra
TIME_SLOPE_CONTACT_P2 = 6.7
#: the first-order line of a structure with a group of bodies held in some direction by the contact alone
#: (cad_structure.held_by_contact), in place of TIME_SLOPE_CONTACT: the engine's plate held so took 22, 99 and 1,461 s
#: of solve at 71,106, 185,849 and 504,572 tetrahedra (63 active sets at the largest), growing about as T^2.7; with the
#: rest of a run at the structure's slope (TIME_SLOPES["structural"]) the largest needs 3.27 per 1000 tetrahedra above
#: TIME_BASE_S, so 3.3, at or above all three. Where that trend meets the time limit (about 393,000 tetrahedra) the
#: line is at 1,300 s, over the limit. Not measured above 504,572 tetrahedra
TIME_SLOPE_CONTACT_HELD = 3.3
#: cad_document_v16.md section 15.6: the order 2 solves, by the same rule over the order 2 calibration runs (the
#: heat slope the thermo_structural runs' time less the structural slope's part)
TIME_SLOPES_P2 = {"steady_heat_p2": 0.665, "structural_p2": 4.925,
                  # section 28.5, the whole run without PyAMG (the diagonal iteration): above the largest (measured s -
                  # TIME_BASE_S) per 1000 tetrahedra of the runs of tests/simcase/data/cad_time_heat_run_order2.json,
                  # 1.205 (NIST STC-07 at D/20), so that every run is below 0.97 of its line. It was 1.05, the order 1
                  # run's slope plus 0.75 for the order 2 solve, which STC-07 exceeded at both sizes (1.15 and 1.02)
                  "heat_run_order2": 1.25}
#: the structure's slope where PyAMG loads and the two-level cycle solves it (simcase[studio] installs PyAMG on most
#: platforms): the largest over the runs of tests/simcase/data/cad_order2_two_level.json, public parts included, but for
#: one repeat. The calibration's own runs reach 2.182 and parts over 100,000 tetrahedra 1.9 to 3.8, since their iteration counts differ (50 to 643), so it was
#: not fitted on the calibration alone. The repeat took 619 s against 510 s, 12 % above this line: such a spread,
#: about 20 %, is not in this number
TIME_SLOPE_P2_AMG = 3.801
#: section 28.5, the whole steady heat run at order 2 where PyAMG loads and AMG preconditions its iteration: the
#: largest (measured s - TIME_BASE_S) per 1000 tetrahedra of the AMG runs of
#: tests/simcase/data/cad_time_heat_run_order2.json is 0.619 (NIST STC-07 at D/20); 0.75 was chosen above it and then
#: checked on five other parts, a thin one, a block, two in air boxes and one over 400,000 tetrahedra, each below it
TIME_SLOPE_HEAT_ORDER2_AMG = 0.75
#: s per 1000 tetrahedra and step beyond CALIBRATED_STEPS of a transient heat solve: the largest increase over the
#: same mesh's 10-step run, measured at 40 and 100 steps (0.00052 to 0.00093), rounded up at the third decimal
TIME_STEP_SLOPE = 0.001


#: v14 section 9, "The structure's time when its factorization is kept": with the elastic factorization kept (no
#: table on E, the direct path) a coupled thermo-elastic run's structure takes KEPT_ASSEMBLY_S * T (assembly once)
#: + KEPT_FACTOR_S * F^KEPT_FACTOR_EXPONENT (one factorization) + I * (KEPT_SOLVE_PER_ENTRY_S * F +
#: KEPT_SOLVE_PER_TET_S * T) (one back-substitution per structure solve) s, the upper ends of the measured
#: 10 to 13 us per tetrahedron, 9.9e-12 F^1.56 s, 1.2 to 1.5 ns per factor entry and 0.4 to 0.6 us per tetrahedron
KEPT_ASSEMBLY_S = 13e-6
KEPT_FACTOR_S = 9.9e-12
KEPT_FACTOR_EXPONENT = 1.56
KEPT_SOLVE_PER_ENTRY_S = 1.5e-9
KEPT_SOLVE_PER_TET_S = 0.6e-6


def kept_structure_s(tetrahedra, nodes, solves):
    """v14 section 9: the structure part of a coupled thermo-elastic run whose E has no table and whose path is
    known to be direct (``kept_known``), in s, for its ``solves`` structure solves (every iteration of every
    interval) on ``tetrahedra`` and ``nodes``: the kept model with F the structural fill at the 3N free
    unknowns of version 12 section 15."""
    fill = fill_entries("structural", 3.0 * nodes)
    return (KEPT_ASSEMBLY_S * tetrahedra + KEPT_FACTOR_S * fill ** KEPT_FACTOR_EXPONENT
            + solves * (KEPT_SOLVE_PER_ENTRY_S * fill + KEPT_SOLVE_PER_TET_S * tetrahedra))


def kept_known(nodes):
    """v14 section 9: whether the kept model times the structure, which holds only where the path is known to
    be direct before meshing, at or below ``ITERATIVE_ABOVE`` free unknowns (3N, version 12 section 15).
    Above, the structure part keeps version 12's structural term times the iteration count per interval."""
    return 3.0 * nodes <= ITERATIVE_ABOVE


#: cad_document_v16.md section 21.2: s per 1000 tetrahedra of each heat and each structure solve of a coupled
#: thermo-elastic loop that keeps both factorizations, over the time of the same study solved once: the largest of
#: ten runs, the first structure solve's iterations and its factorization shared out over the loop's solves
LOOP_HEAT_S = 0.0009
LOOP_STRUCTURE_S = 0.0081
#: the entries ``cad_fill`` counts for an order 1 factorization, before meshing and from above: (LOOP_FILL +
#: LOOP_FILL_VOLUME v) T^(4/3), T ``TIME_FACTOR`` times the structure's count and v the share of the count its volume
#: gives (0 thin, 0.9 a cube). 18 meshes counted 0.30 to 0.99 of it
LOOP_FILL = 6.2
LOOP_FILL_VOLUME = 15.5


def loop_s(heat, structure, solves):
    """What the ``solves`` solves of a coupled thermo-elastic loop that keeps its factorizations add, in s, to the time
    of the study solved once, from the tetrahedra of the heat's and of the structure's mesh."""
    return solves * (LOOP_HEAT_S * heat + LOOP_STRUCTURE_S * structure) / 1000.0


#: cad_document_v16.md section 21.2: the MB such a loop holds, from ``TIME_FACTOR`` times the counts: per 1000
#: tetrahedra of the heat's mesh (its factorization in it) and of the structure's, per 1000 of the heat's and step
#: beyond KEPT_FREE, and per entry of the kept elastic factorization, (LOOP_KEPT_FILL + LOOP_KEPT_FILL_VOLUME v)
#: T^(4/3) entries. 27 runs peaked at 0.41 to 0.88 of the sum with KEPT_PER_INTERVAL for the saved intervals
LOOP_HEAT_MB = 2.5
LOOP_STRUCTURE_MB = 5.5
LOOP_STEP_MB = 0.04
LOOP_ENTRY_MB = 8e-6
LOOP_KEPT_FILL = 5.3
LOOP_KEPT_FILL_VOLUME = 4.0


def loop_mb(heat, structure, volume_share, saved_intervals, steps):
    """``(iterating, kept)``: the MB a coupled thermo-elastic loop is expected to need at most without and with its
    kept elastic factorization, from the tetrahedra of the heat's and of the structure's mesh, the volume's share of the
    structure's count, the saved intervals and the steps."""
    beyond = [max(0, int(n) - KEPT_FREE) for n in (saved_intervals, steps)]
    iterating = ADVICE_BASE_MB + (LOOP_HEAT_MB * heat + LOOP_STRUCTURE_MB * structure
                                  + KEPT_PER_INTERVAL * beyond[0] * structure + LOOP_STEP_MB * beyond[1] * heat) / 1000.0
    entries = (LOOP_KEPT_FILL + LOOP_KEPT_FILL_VOLUME * volume_share) * float(structure) ** (4.0 / 3.0)
    return iterating, iterating + LOOP_ENTRY_MB * entries


def loop_factor_fits(structure, volume_share):
    """Whether the elastic factorization of ``structure`` tetrahedra is expected to fit in the memory limit beside the
    run that asks for it (cad_document_v16.md section 25's test, before meshing; a cube of 209,041 tetrahedra held 753 MB
    at the question, 896 here from its count)."""
    from .cad_fill import ENTRY_MB
    entries = (LOOP_FILL + LOOP_FILL_VOLUME * volume_share) * float(structure) ** (4.0 / 3.0)
    return ADVICE_BASE_MB + DIRECT_SLOPE * structure / 1000.0 + ENTRY_MB * entries <= limit_mb()


def structural_s(tetrahedra):
    """Version 12's structural term of the time model, one structure solve, in s."""
    return TIME_SLOPES["structural"] * tetrahedra / 1000.0


def time_s(kinds, tetrahedra, steps=0, contact=False):
    """The expected wall time in s of a run of the solves ``kinds`` on ``tetrahedra``: the base, the sum of the
    solves' slopes (a Joule or thermo-structural run does each solve in turn; measured at 0.56 to 0.67 of this
    sum) and, for a transient heat solve, ``TIME_STEP_SLOPE`` per step beyond ``CALIBRATED_STEPS``. Data:
    tests/simcase/data/cad_memory_calibration.json and cad_time_calibration.json; every run is at or below its
    line, and so are the public parts of cad_time_public_parts.json. Not measured: more than 112 414 tetrahedra
    (steady heat and order 1 structures: 402 249; order 2: 162 160), more than 100 steps, other processors. An order 2
    structure takes ``TIME_SLOPE_P2_AMG`` where PyAMG loads, and an order 2 steady heat run
    ``TIME_SLOPE_HEAT_ORDER2_AMG``. ``contact``: a first-order structure that solves pairs in contact takes
    ``TIME_SLOPE_CONTACT`` (cad_document_v17.md section 11.10), or ``TIME_SLOPE_CONTACT_HELD`` where ``contact`` is
    "held" (a group held in some direction by the contact alone), one at order 2 ``TIME_SLOPE_CONTACT_P2``, with AMG or
    without. A buckling study (``buckling_p2``) takes the order 2 structure's slope and ``BUCKLING_SEARCH_SLOPE``."""
    slopes = {**TIME_SLOPES, **TIME_SLOPES_P2, **MODES_TIME_SLOPES}
    if "structural_p2" in kinds or "heat_run_order2" in kinds or "buckling_p2" in kinds:
        from .cad_structure_p2 import preconditioner
        if preconditioner() == "amg":
            slopes.update(structural_p2=TIME_SLOPE_P2_AMG, heat_run_order2=TIME_SLOPE_HEAT_ORDER2_AMG)
    if contact:
        slopes.update(structural=TIME_SLOPE_CONTACT_HELD if contact == "held" else TIME_SLOPE_CONTACT,
                      structural_p2=TIME_SLOPE_CONTACT_P2)
    # cad_document_v17.md section 17.10: a buckling study solves the order 2 structure (its prestress) and then searches
    slopes["buckling_p2"] = slopes["structural_p2"] + BUCKLING_SEARCH_SLOPE
    value = TIME_BASE_S + sum(slopes[kind] for kind in kinds) * tetrahedra / 1000.0
    if "transient_heat" in kinds:
        value += TIME_STEP_SLOPE * tetrahedra / 1000.0 * max(0, int(steps) - CALIBRATED_STEPS)
    return value
