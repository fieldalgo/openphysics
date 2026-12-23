# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests for .github/workflows/main-only.yml, the one definition of the main-only jobs.

The main-only jobs (meshloom's V26 in full, the stage 5 geometry checks in full and the Studio 3D
mesh job's W8) are written only in main-only.yml. validate.yml calls it on main pushes and manual
dispatch (job main-only, needed by the required tests gate), and validate-main-only.yml calls it on
its own manual dispatch. Until 2026-11-29 the geometry checks were one job, geometry3d-full, which
outgrew its 30-minute limit; they are now six family jobs that run at the same time. These tests:

- pin what the single geometry3d-full job ran (its pytest invocations per test file, their flags and
  every "check that it ran" assertion line, as written on 2026-11-29), plus the steps added after the
  split (marked where they are pinned), and require the families to run exactly that: each test file once with the same flags, each assertion line in exactly one family,
  the skipped/failures/errors line in every family, the family's switch (FAMILY_SWITCH: 
  OPENPHYSICS_GEOMETRY3D_FULL, OPENPHYSICS_HEAT3D_SOLVER_GATES, OPENPHYSICS_ELASTIC3D_SOLVER_GATES or
  OPENPHYSICS_ELASTIC3D_AMG_GATES)
  set to 1 on every step that runs pytest, and every file a family runs copied in that family; the modules a family copies but
  does not run are pinned (HELPERS), and pytest gets explicit files only, so a helper is never
  collected and no file runs twice; no job or step sets continue-on-error, which would turn a
  failure into a pass;
- require main-only.yml's gate to need every other job of the file (a job added without it fails),
  and run the gate with bash: one skipped, cancelled or failed job fails it, and through the caller's
  result the required tests gate of validate.yml (simulated as in test_validate_gate.py);
- require that validate.yml defines none of these jobs itself, that both callers use the same file,
  and that no job can produce a check named like a required check: called jobs show as
  "<caller> / <job>", the callers are main-only and dispatch-main-only, and no job id or name in
  either file is a required check's name, so no composed name can equal one either.
"""

import copy
import os
import re
import shlex
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from test_validate_gate import BASH, context, evaluate, needs as gate_needs, render, run_gate

ROOT = Path(__file__).resolve().parents[2]
WORKFLOWS = ROOT / ".github" / "workflows"
REQUIRED_CHECKS = {"tests"}
FAMILIES = ["geometry3d-full-g1-boxes", "geometry3d-full-g1p-prisms-1", "geometry3d-full-g1p-prisms-2",
            "geometry3d-full-footprint", "geometry3d-full-curved-builders", "geometry3d-full-g1c-curved",
            "geometry3d-full-rings-gaps", "geometry3d-full-rings-reproduction", "geometry3d-full-surface-spheres",
            "geometry3d-full-surface-hold-out", "geometry3d-full-surface-rest",
            "geometry3d-full-cavity", "geometry3d-full-estimate", "geometry3d-full-grading", "geometry3d-full-count-transient",
            "heat3d-solver-gates", "heat3d-solver-hard", "elastic3d-solver-gates", "elastic3d-amg-gates",
            "electrostatics3d-gates"]
# The switch that defines each family's main-tier tests, by job-id prefix: every pytest step of a
# family sets it to "1". Jobs under these prefixes are families and follow the rules below.
FAMILY_SWITCH = {"geometry3d-full-": "OPENPHYSICS_GEOMETRY3D_FULL",
                 "heat3d-solver-": "OPENPHYSICS_HEAT3D_SOLVER_GATES",
                 "elastic3d-solver-": "OPENPHYSICS_ELASTIC3D_SOLVER_GATES",
                 "elastic3d-amg-": "OPENPHYSICS_ELASTIC3D_AMG_GATES",
                 "electrostatics3d-": "OPENPHYSICS_ELECTROSTATICS3D_GATES"}


def switch_of(family):
    return next(value for prefix, value in FAMILY_SWITCH.items() if family.startswith(prefix))
OTHER_MAIN_ONLY = ["meshloom-v26-wheel", "meshloom-v26", "meshloom-v26-compare", "studio-mesh3d-w8", "studio-stress3d-caps",
                   "galerkin-order-gates"]
# What geometry3d-full ran before the split: each test file and the pytest flags it ran with (the
# --junitxml path aside), and the "check that it ran" assertion lines of its JUnit checks.
BEFORE_FILES = {
    "test_geometry_engine3d.py": "-q -ra -p no:cacheprovider",
    "test_geometry_engine3d_pinched_cells.py": "-q -ra -p no:cacheprovider -o junit_logging=system-out -o junit_log_passing_tests=true",
    "test_geometry_engine3d_curved.py": "-q -ra -p no:cacheprovider",
    "test_geometry_engine3d_extrude.py": "-q -ra -p no:cacheprovider",
    "test_thermal_steady3d_builders.py": "-q -ra -p no:cacheprovider",
    "test_geometry_cavity3d.py": "-q -ra -s -p no:cacheprovider -o junit_family=legacy",
    "test_mesh3d_estimate_thin.py": "-q -ra -s -p no:cacheprovider",
    "test_mesh3d_estimate_transition.py": "-q -ra -s -p no:cacheprovider",
    "test_mesh3d_count_limit.py": "-q -ra -s -p no:cacheprovider -k a1",
    "test_thermal_transient3d_main.py": "-q -ra -s -p no:cacheprovider",
    # added after the split: slice 6's stored-reference ladder, in geometry3d-full-curved-builders
    "test_reference_geometry3d_slice6.py": "-q -ra -p no:cacheprovider",
    # added with engine batch part 1 (2026-12-02): Q4 of the quadratic 3D heat solve on the pair 8 to 16,
    # in geometry3d-full-count-transient; the heat solver gates (split between heat3d-solver-gates and
    # heat3d-solver-hard, see PARTITIONS); the elastic solver gates' larger cases
    "test_thermal3d_p2_order.py": "-q -ra -s -p no:cacheprovider -k test_q4_order_on_the_pair_8_to_16",
    "test_thermal_steady3d_solver_gates.py": "-q -ra -s -p no:cacheprovider",
    "test_elasticity3d_iterative_solve.py": "-q -ra -s -p no:cacheprovider -k large or other_loads",
    # added with engine part 2 (2026-12-02): G1c with P6 and X1, D1' (in geometry3d-full-curved-builders),
    # G1-L, and the rings and surface-estimate files (each split between jobs, see PARTITIONS)
    "test_geometry_curved3d.py": "-q -ra -p no:cacheprovider",
    "test_studio_model3d_curved_agreement.py": "-q -ra -p no:cacheprovider",
    "test_geometry_engine3d_footprint.py": "-q -ra -p no:cacheprovider",
    "test_geometry_curved3d_rings.py": "-q -ra -p no:cacheprovider",
    "test_geometry_curved3d_surface_estimate.py": "-q -ra -p no:cacheprovider",
    # added with engine part 3 (2026-12-02): the display fixes N1, N2 and far documents (in
    # geometry3d-full-curved-builders), and the distance grading's files and X3 (geometry3d-full-grading)
    "test_geometry_display3d_fixes.py": "-q -ra -p no:cacheprovider -k n1_seeded or n2_documents or far_documents",
    "test_mesh3d_estimate_grading.py": "-q -ra -p no:cacheprovider",
    "test_mesh3d_estimate_work.py": "-q -ra -p no:cacheprovider",
    "test_mesh3d_grading_visibility.py": "-q -ra -p no:cacheprovider",
    "test_crosscheck_skfem_thermal_steady3d.py": "-q -ra -p no:cacheprovider -k x3",
    # added with the cavity mesh route (2026-12-04): QE3, QE4 and QE-M, in geometry3d-full-cavity
    "test_cavity3d_mesh_route_main.py": "-q -ra -s -p no:cacheprovider -o junit_family=legacy",
    # added with 3D electrostatics (2026-12-04): EC3 and EC4(b), in electrostatics3d-gates
    "test_electrostatics3d_main.py": "-q -ra -s -p no:cacheprovider -o junit_family=legacy",
    # added with the elastic AMG preconditioner (2026-12-14): its main tier, in elastic3d-amg-gates
    "test_elasticity3d_amg.py": "-q -ra -s -p no:cacheprovider -k test_main_",
}
# Modules each family copies but does not run (the files it runs import them; before the split every
# step shared one directory, so they were there anyway).
HELPERS = {
    "geometry3d-full-g1-boxes": set(),
    # the extrude file's test_the_rounding_words_name_parts_that_hold_their_values imports the footprint
    # module inside its body, and that module reads geometry3d_slice2_digests.json
    **{family: {"test_geometry_engine3d.py", "test_geometry_engine3d_curved.py", "geometry3d_slice1_digests.json",
                "test_geometry_engine3d_footprint.py", "geometry3d_slice2_digests.json"}
       | ({"model3d_fixtures.py", "model3d_holes_fixtures.py"} if family.endswith("-2") else set())
       for family in ("geometry3d-full-g1p-prisms-1", "geometry3d-full-g1p-prisms-2")},
    "geometry3d-full-curved-builders": {"test_geometry_engine3d.py", "geometry3d_slice1_digests.json",
                                        "reference_loader.py", "c9_block_cavity.json", "heat_spreader_box_via.json",
                                        "test_geometry_curved3d.py", "test_studio_model3d_check.py",
                                        "test_studio_model3d_check_curved_w5.py", "test_geometry_display3d_curved.py",
                                        "test_geometry_display3d.py", "geometry3d_display_digests.json",
                                        "geometry3d_display_array_digests.json", "geometry3d_display_fingerprints.json",
                                        "platform_values.py"},
    "geometry3d-full-grading": {"test_mesh3d_distance_grading.py", "crosscheck.py"},
    "geometry3d-full-footprint": {"test_geometry_engine3d.py", "test_geometry_engine3d_curved.py",
                                  "test_geometry_engine3d_extrude.py", "geometry3d_slice1_digests.json",
                                  "geometry3d_slice2_digests.json"},
    "geometry3d-full-g1c-curved": {"test_geometry_engine3d.py", "test_geometry_engine3d_curved.py",
                                   "geometry3d_slice1_digests.json"},
    **{family: {"test_geometry_curved3d.py", "test_geometry_engine3d.py", "test_geometry_engine3d_curved.py",
                "geometry3d_slice1_digests.json"}
       for family in ("geometry3d-full-rings-gaps", "geometry3d-full-rings-reproduction")},
    **{family: {"test_geometry_curved3d.py", "test_geometry_curved3d_digests.py", "geometry3d_slice5_digests.json",
                "test_geometry_curved3d_region_points.py", "test_geometry_curved3d_rings.py",
                "test_geometry_engine3d.py", "test_geometry_engine3d_curved.py", "geometry3d_slice1_digests.json"}
       for family in ("geometry3d-full-surface-spheres", "geometry3d-full-surface-hold-out",
                      "geometry3d-full-surface-rest")},
    "geometry3d-full-cavity": set(),
    "geometry3d-full-estimate": {"test_geometry_engine3d.py", "mesh3d_estimate_g5_main.json"},
    "geometry3d-full-count-transient": set(),
    "heat3d-solver-gates": set(),
    "heat3d-solver-hard": set(),
    "elastic3d-solver-gates": set(),
    "elastic3d-amg-gates": {"elasticity3d_amg_cases.py", "test_elasticity3d_iterative_solve.py"},
    "electrostatics3d-gates": set(),
}
# The files the families split between them: each part runs the file with its OPENPHYSICS_GEOMETRY3D_G1P_PART
# value (None: the variable is not set) and the extra pytest flags given here, after the file's
# BEFORE_FILES flags. G1-P: part 1 runs the odd seeds and the rest of the file, part 2 only the even
# seeds. The heat solver gates: the nine G1-G5 cases, and the hard cases with the list of cases; each
# part's JUnit check counts its tests (9, and 10 + 1), together the file's 20.
G1P_TEST = "test_g1p_g2_g3_later_wins_prisms_against_the_oracle"
PARTITIONS = {
    "test_geometry_engine3d_extrude.py": {
        "geometry3d-full-g1p-prisms-1": ("1/2", ""),
        "geometry3d-full-g1p-prisms-2": ("2/2", f"-k {G1P_TEST}"),
    },
    "test_thermal_steady3d_solver_gates.py": {
        "heat3d-solver-gates": (None, "-k test_the_nine_cases_meet_g1_to_g5"),
        "heat3d-solver-hard": (None, "-k test_a_document_the_direct_solve_accepts_is_accepted or "
                                     "test_the_registered_cases_are_the_ones_listed"),
    },
    # the rings file: its 45 G-RX rows, and the other 6 tests (45 + 6 = 51)
    "test_geometry_curved3d_rings.py": {
        "geometry3d-full-rings-gaps": (None, "-k test_g_rx_nested_sampled_surfaces_do_not_meet"),
        "geometry3d-full-rings-reproduction": (None, "-k not test_g_rx_nested_sampled_surfaces_do_not_meet"),
    },
    # the surface-estimate file: its longest band row alone, the other 8 hold-out rows, and the rest
    # (1 + 8 + 61 = 70)
    "test_geometry_curved3d_surface_estimate.py": {
        "geometry3d-full-surface-spheres": (None, "-k test_built_over_estimate_in_the_band and concentric and spheres and 0.01"),
        "geometry3d-full-surface-hold-out": (None, "-k test_built_over_estimate_in_the_band and H: and not "
                                                   "(concentric and spheres and 0.01)"),
        "geometry3d-full-surface-rest": (None, "-k not (test_built_over_estimate_in_the_band and H:)"),
    },
}
PART_ENV = "OPENPHYSICS_GEOMETRY3D_G1P_PART"
COUNTS_LINE = 'assert counts == {"skipped": 0, "failures": 0, "errors": 0}, counts'
BEFORE_ASSERTIONS = [
    "assert any(corpus in out for out in outputs), corpus",
    "assert len(g1) == 200, len(g1)",
    'assert sorted(g89) == ["test_g8_cylinder_volume_converges", "test_g9_sphere_volume_converges"], g89',
    "assert len(p23) == 3, p23",
    # G1-P's count line became the two parts' seed-set lines when G1-P was split (2026-12-01; see
    # PARTITIONS): each part names its seeds, and part 1 also counts the file's other tests (36, 46 since
    # engine part 3 added ten).
    "assert seeds == list(range(1, 200, 2)), seeds",
    'assert int(suite.get("tests")) - len(g1p) == 46, (suite.get("tests"), len(g1p))',
    "assert seeds == list(range(0, 200, 2)), seeds",
    'assert int(suite.get("tests")) == len(g1p), (suite.get("tests"), len(g1p))',
    "assert check in names, (check, sorted(names))",
    "assert (len(g1), len(g2)) == (9, 10), (g1, g2)",
    'assert "test_g3_card1_oxide_and_via_at_1_7_um" in names, names',
    'assert "test_a1_the_oxide_controlled_card_at_3_4_um_over_its_limit_is_refused_after_meshing" in names, sorted(names)',
    "assert len(names) == 1, sorted(names)",
    'assert names == ["test_the_series_tends_to_the_exact_steady_profile",',
    # added after the split, with slice 6's step
    'assert "test_hs1_main_tier_ladder" in names, names',
    # added with engine batch part 1 (2026-12-02)
    'assert names == ["test_q4_order_on_the_pair_8_to_16"], names',
    "assert len(nine) == 9 and len(names) == 9, names",
    'assert len(hard) == 10 and "test_the_registered_cases_are_the_ones_listed" in names and len(names) == 11, names',
    "assert (len(large), len(loads), len(names)) == (5, 6, 12), names",
    # added with engine part 3 (2026-12-02)
    'assert sorted(names) == ["test_far_documents_are_drawn_unfolded_or_refused_by_name", "test_n1_seeded_nested_pairs_never_raise_and_refuse_only_in_build_s_words", "test_n2_documents_without_a_raised_circle_draw_their_recorded_arrays"], names',
    'assert len(names) == 16, len(names)',
    'assert len(names) == 95, len(names)',
    'assert len(names) == 34, len(names)',
    'assert names == ["test_x3_card1_graded_from_its_via_against_skfem_p2", "test_m1_x3_fails_with_the_gradings_dropped"], names',
    # added with engine part 2 (2026-12-02)
    'assert len(g1l) == 200, len(g1l)',
    'assert len(names) == 243, len(names)',
    'assert len(d1) == 7 and len(names) == 7, names',
    'assert len(g1c) == 200, len(g1c)',
    'assert "test_p6_coax_heat_rate_converges" in names and "test_x1_a_via_through_two_layers_extrude_route_against_the_meshloom_route" in names, sorted(names)',
    'assert len(names) == 247, len(names)',
    'assert len(names) == 45 and all(n.startswith("test_g_rx_nested_sampled_surfaces_do_not_meet[") for n in names), names',
    'assert len(names) == 6 and sum(n.startswith("test_the_reproduction_documents_no_longer_cross[") for n in names) == 3, names',
    'assert names == ["test_built_over_estimate_in_the_band[H: G-RX concentric spheres 0.01]"], names',
    'assert len(names) == 8 and all(n.startswith("test_built_over_estimate_in_the_band[H: ") for n in names), names',
    'assert len(names) == 61 and sum(n.startswith("test_built_over_estimate_in_the_band[") for n in names) == 13, names',
    # added with the cavity mesh route (2026-12-04)
    'assert names == ["test_the_mesh_route_converges_to_the_analytic_modes[QE-M-0.01]", "test_the_mesh_route_converges_to_the_analytic_modes[QE3-0.01]", "test_the_mesh_route_converges_to_the_analytic_modes[QE4-0.02]", "test_the_references_are_the_analytic_groups"], names',
    # added with 3D electrostatics (2026-12-04)
    'assert names == ["test_faceted_spheres_converge_to_the_closed_form[EC3]", "test_faceted_spheres_converge_to_the_closed_form[EC4]", "test_the_two_shell_reference_is_two_sphere_gaps"], names',
    # added with the elastic AMG preconditioner (2026-12-14)
    'assert len(names) == 3 and all(n.startswith("test_main_") for n in names), names',
]


def load(name):
    workflow = yaml.safe_load((WORKFLOWS / name).read_text(encoding="utf-8"))
    workflow["on"] = workflow.pop(True, workflow.get("on"))
    return workflow


def pytest_calls(script):
    """(files, flags) of each python -m pytest command in a run script, continuation lines joined."""
    joined = re.sub(r"\\\n\s*", " ", script)
    calls = []
    for line in joined.splitlines():
        line = line.strip()
        if not line.startswith("python -m pytest"):
            continue
        words = shlex.split(line)[3:]
        files = [w for w in words if w.endswith(".py")]
        flags = [w for w in words if not w.endswith(".py") and not w.startswith("--junitxml")]
        # explicit files only: a directory or "." would also collect the copied helper modules
        assert not any(w in (".", "./") or w.endswith("/") for w in words), line
        calls.append((files, " ".join(flags)))
    return calls


def copied(script):
    joined = re.sub(r"\\\n\s*", " ", script)
    names = set()
    for line in joined.splitlines():
        line = line.strip()
        if line.startswith("cp "):
            names.update(Path(w).name for w in shlex.split(line)[1:-1])
    return names


def copied_sources(script):
    """The checkout paths a run script copies (cp's sources), continuation lines joined."""
    joined = re.sub(r"\\\n\s*", " ", script)
    return {w for line in joined.splitlines() if line.strip().startswith("cp ")
            for w in shlex.split(line.strip())[1:-1]}


TEST_MODULES = {}
for _module in (ROOT / "tests").rglob("*.py"):
    TEST_MODULES.setdefault(_module.name, []).append(_module)
LOCAL_IMPORT = re.compile(r"^\s*(?:from|import)\s+([A-Za-z_]\w*)", re.M)
LOCAL_DATA = re.compile(r'with_name\(\s*"([^"/]+)"\s*\)|parent\s*/\s*"([^"/]+\.json)"')


def needs_beside(source):
    """The files a copied module needs beside it: the test-tree modules it imports anywhere in its body
    (indented imports included, the lazy ones a collection does not reach) and the data files it names
    beside itself. Imports resolve to a module of the same directory, else to the one test-tree module
    of that name."""
    path = ROOT / source
    if path.suffix != ".py":
        return set()
    text = path.read_text(encoding="utf-8")
    found = set()
    for name in set(LOCAL_IMPORT.findall(text)):
        beside = path.with_name(name + ".py")
        anywhere = TEST_MODULES.get(name + ".py", [])
        if beside.is_file():
            found.add(beside.name)
        elif len(anywhere) == 1:
            found.add(anywhere[0].name)
    for a, b in LOCAL_DATA.findall(text):
        if path.with_name(a or b).is_file():
            found.add(a or b)
    return found - {path.name}


def assertion_lines(script):
    return [line.strip() for line in script.splitlines() if line.strip().startswith("assert ")]


def check(main_only, validate, dispatch):
    jobs = main_only["jobs"]
    assert set(main_only["on"]) == {"workflow_call"}
    assert main_only["permissions"] == {"contents": "read"}
    # no job or step may turn a failure into a pass
    for job_id, job in jobs.items():
        assert "continue-on-error" not in job, job_id
        for step in job.get("steps", []):
            assert "continue-on-error" not in step, (job_id, step.get("name") or step.get("uses"))
    # the families run exactly what geometry3d-full ran
    assert [j for j in jobs if j.startswith(tuple(FAMILY_SWITCH))] == FAMILIES
    ran, asserted, artifacts, parts_ran = {}, [], [], set()
    for family in FAMILIES:
        job = jobs[family]
        assert job["needs"] == "meshloom-v26-wheel" and job["timeout-minutes"] == 30, family
        steps = [s for s in job["steps"] if "run" in s]
        family_copied, family_ran = set(), set()
        for step in steps:
            family_copied |= copied(step["run"])
            calls = pytest_calls(step["run"])
            if calls:
                assert step.get("env", {}).get(switch_of(family)) == "1", (family, step["name"])
                lines = assertion_lines(step["run"])
                assert COUNTS_LINE in lines, (family, step["name"])
                asserted += [line for line in lines if line != COUNTS_LINE]
            for files, flags in calls:
                for name in files:
                    if name in PARTITIONS:
                        part, extra = PARTITIONS[name][family]
                        assert step.get("env", {}).get(PART_ENV) == part, (family, name)   # None: not set
                        assert flags == f"{BEFORE_FILES[name]} {extra}".strip(), (family, flags)
                        assert (name, family) not in parts_ran, ("run twice", name, family)
                        parts_ran.add((name, family))
                        ran[name] = BEFORE_FILES[name]
                    else:
                        assert PART_ENV not in step.get("env", {}), (family, name)
                        assert name not in ran, ("run twice", name)
                        ran[name] = flags
                    family_ran.add(name)
        assert family_ran and family_ran <= family_copied, (family, family_ran - family_copied)
        assert family_copied - family_ran == HELPERS[family], (family, family_copied - family_ran)
        # every module and data file a copied module needs is copied too (a lazy import inside a test
        # is reached only when that test runs, so a collection cannot show the miss)
        for source in {s for step in steps for s in copied_sources(step["run"])}:
            missing = needs_beside(source) - family_copied
            assert not missing, (family, source, sorted(missing))
        uploads = [s for s in job["steps"] if str(s.get("uses", "")).startswith("actions/upload-artifact@")]
        assert len(uploads) == 1 and uploads[0]["with"]["name"] == family, family
        artifacts.append(uploads[0]["with"]["name"])
    assert ran == BEFORE_FILES, ran
    assert parts_ran == {(name, family) for name, parts in PARTITIONS.items() for family in parts}, parts_ran
    # the parts' seed-set lines: disjoint, together every G1-P seed, and each part the seeds its
    # PART_ENV value keeps (seed % n == k % n)
    seed_sets = {}
    for family in PARTITIONS["test_geometry_engine3d_extrude.py"]:
        part, _ = PARTITIONS["test_geometry_engine3d_extrude.py"][family]
        lines = [line for step in jobs[family]["steps"] for line in assertion_lines(step.get("run", ""))
                 if line.startswith("assert seeds == list(range(")]
        assert len(lines) == 1, (family, lines)
        start, stop, stride = map(int, re.fullmatch(r"assert seeds == list\(range\((\d+), (\d+), (\d+)\)\), seeds",
                                                    lines[0]).groups())
        seed_sets[family] = set(range(start, stop, stride))
        k, n = map(int, part.split("/"))
        assert seed_sets[family] == {seed for seed in range(200) if seed % n == k % n}, (family, part)
    one, two = seed_sets.values()
    assert not one & two and one | two == set(range(200)), (sorted(one & two), sorted(set(range(200)) - one - two))
    assert sorted(asserted) == sorted(BEFORE_ASSERTIONS), asserted
    assert len(set(artifacts)) == len(artifacts)
    # the gate needs every other job and fails unless each succeeded
    gate = jobs["gate"]
    others = [j for j in jobs if j != "gate"]
    assert gate["needs"] == others, gate["needs"]
    assert gate["if"] == "${{ always() }}"
    assert set(others) == set(FAMILIES + OTHER_MAIN_ONLY), others
    # one definition: validate.yml defines none of these jobs and calls the file on non-PR events
    assert not set(others) & set(validate["jobs"]), set(others) & set(validate["jobs"])
    caller = validate["jobs"]["main-only"]
    assert caller == {"if": "github.event_name != 'pull_request'", "uses": "./.github/workflows/main-only.yml"}, caller
    assert "main-only" in validate["jobs"]["tests"]["needs"]
    assert set(dispatch["on"]) == {"workflow_dispatch"}
    assert dispatch["jobs"]["dispatch-main-only"] == {"uses": "./.github/workflows/main-only.yml"}
    assert dispatch["jobs"]["main-only-gate"]["needs"] == "dispatch-main-only"
    # no check can be named like a required check
    for workflow in (main_only, dispatch):
        for job_id, job in workflow["jobs"].items():
            assert job_id not in REQUIRED_CHECKS and job.get("name", job_id) not in REQUIRED_CHECKS, job_id
    for caller_id in ("main-only", "dispatch-main-only"):
        for job_id, job in jobs.items():
            assert f"{caller_id} / {job.get('name', job_id)}" not in REQUIRED_CHECKS


def inner_results(main_only, names):
    """Each inner job's result when every job that runs succeeds; if-false jobs and their dependants skip."""
    jobs, results = main_only["jobs"], {}
    for job_id, job in jobs.items():
        if job_id == "gate":
            continue
        need = job.get("needs", [])
        need = [need] if isinstance(need, str) else need
        skipped = ("if" in job and not evaluate(str(job["if"]), names)) or any(
            results[n] != "success" for n in need)
        results[job_id] = "skipped" if skipped else "success"
    return results


def run_inner_gate(main_only, results):
    step = main_only["jobs"]["gate"]["steps"][-1]
    names = {f"needs.{job}.result": result for job, result in results.items()}
    env = {**os.environ, **{k: render(v, names) for k, v in step["env"].items()}}
    return subprocess.run([BASH, "-e", "-c", step["run"]], env=env, capture_output=True, text=True).returncode


def outer_gate_passes(main_only, validate, results):
    caller = "success" if run_inner_gate(main_only, results) == 0 else "failure"
    names = context("push", "refs/heads/main", False, gate_needs(**{"main-only": caller}))
    return run_gate(validate, names)[0] == 0


def test_main_only_is_one_definition_and_the_families_run_what_geometry3d_full_ran():
    check(load("main-only.yml"), load("validate.yml"), load("validate-main-only.yml"))


@pytest.mark.parametrize("outcome", ["skipped", "cancelled", "failure"])
def test_one_main_only_job_not_succeeding_fails_the_required_gate(outcome):
    main_only, validate = load("main-only.yml"), load("validate.yml")
    results = inner_results(main_only, context("push", "refs/heads/main"))
    assert set(results.values()) == {"success"}
    assert outer_gate_passes(main_only, validate, results)
    for job in results:
        assert not outer_gate_passes(main_only, validate, {**results, job: outcome}), job


def mutated(change):
    workflows = [load("main-only.yml"), load("validate.yml"), load("validate-main-only.yml")]
    change(*workflows)
    return workflows


def family_removed(m, v, d):
    del m["jobs"]["geometry3d-full-cavity"]
    m["jobs"]["gate"]["needs"].remove("geometry3d-full-cavity")


def file_dropped(m, v, d):
    step = m["jobs"]["geometry3d-full-estimate"]["steps"][-2]
    step["run"] = step["run"].replace(" test_mesh3d_estimate_transition.py \\\n", " \\\n", 1)


def assertion_dropped(m, v, d):
    step = next(s for s in m["jobs"]["geometry3d-full-g1p-prisms-1"]["steps"] if "g1p" in s.get("run", ""))
    step["run"] = step["run"].replace("assert seeds == list(range(1, 200, 2)), seeds", "print(seeds)")


def env_removed(m, v, d):
    step = next(s for s in m["jobs"]["geometry3d-full-g1-boxes"]["steps"] if "pytest" in s.get("run", ""))
    del step["env"]


def job_added_without_gate(m, v, d):
    m["jobs"]["geometry3d-full-extra"] = copy.deepcopy(m["jobs"]["geometry3d-full-cavity"])


def job_back_in_validate(m, v, d):
    v["jobs"]["studio-mesh3d-w8"] = copy.deepcopy(m["jobs"]["studio-mesh3d-w8"])


def callers_differ(m, v, d):
    d["jobs"]["dispatch-main-only"]["uses"] = "./.github/workflows/main-only-copy.yml"


def gate_named_tests(m, v, d):
    d["jobs"]["main-only-gate"]["name"] = "tests"


def job_continues_on_error(m, v, d):
    m["jobs"]["geometry3d-full-g1-boxes"]["continue-on-error"] = True


def step_continues_on_error(m, v, d):
    step = next(s for s in m["jobs"]["geometry3d-full-cavity"]["steps"] if "pytest" in s.get("run", ""))
    step["continue-on-error"] = True


def helper_collected(m, v, d):
    step = next(s for s in m["jobs"]["geometry3d-full-g1p-prisms-1"]["steps"] if "pytest" in s.get("run", ""))
    step["run"] = step["run"].replace("cacheprovider test_geometry_engine3d_extrude.py",
                                      "cacheprovider test_geometry_engine3d.py test_geometry_engine3d_extrude.py")


def directory_collected(m, v, d):
    step = next(s for s in m["jobs"]["geometry3d-full-cavity"]["steps"] if "pytest" in s.get("run", ""))
    step["run"] = step["run"].replace("test_geometry_cavity3d.py --junitxml", "test_geometry_cavity3d.py . --junitxml")


def g1p_step(m, part):
    return next(s for s in m["jobs"][f"geometry3d-full-g1p-prisms-{part}"]["steps"] if "pytest" in s.get("run", ""))


def seeds_overlap(m, v, d):
    step = g1p_step(m, 2)
    step["run"] = step["run"].replace("list(range(0, 200, 2))", "list(range(1, 200, 2))")


def seed_missing(m, v, d):
    step = g1p_step(m, 1)
    step["run"] = step["run"].replace("list(range(1, 200, 2))", "list(range(1, 199, 2))")


def part_two_runs_the_whole_file(m, v, d):
    step = g1p_step(m, 2)
    step["run"] = step["run"].replace(f"-k {G1P_TEST} ", "")


def part_env_removed(m, v, d):
    del g1p_step(m, 1)["env"][PART_ENV]


def part_env_on_another_family(m, v, d):
    step = next(s for s in m["jobs"]["geometry3d-full-cavity"]["steps"] if "pytest" in s.get("run", ""))
    step["env"][PART_ENV] = "1/2"


def heat_switch_removed(m, v, d):
    step = next(s for s in m["jobs"]["heat3d-solver-hard"]["steps"] if "pytest" in s.get("run", ""))
    del step["env"]["OPENPHYSICS_HEAT3D_SOLVER_GATES"]


def heat_part_without_k(m, v, d):
    step = next(s for s in m["jobs"]["heat3d-solver-gates"]["steps"] if "pytest" in s.get("run", ""))
    step["run"] = step["run"].replace("-k test_the_nine_cases_meet_g1_to_g5 ", "")


def surface_part_without_k(m, v, d):
    step = next(s for s in m["jobs"]["geometry3d-full-surface-rest"]["steps"] if "pytest" in s.get("run", ""))
    step["run"] = step["run"].replace(' -k "not (test_built_over_estimate_in_the_band and H:)"', "")


@pytest.mark.parametrize("change", [family_removed, file_dropped, assertion_dropped, env_removed,
                                    job_added_without_gate, job_back_in_validate, callers_differ,
                                    gate_named_tests, helper_collected, directory_collected,
                                    job_continues_on_error, step_continues_on_error, seeds_overlap,
                                    seed_missing, part_two_runs_the_whole_file, part_env_removed,
                                    part_env_on_another_family, heat_switch_removed, heat_part_without_k,
                                    surface_part_without_k])
def test_mutations_fail(change):
    with pytest.raises(AssertionError):
        check(*mutated(change))


def test_an_inner_job_with_if_false_fails_the_required_gate():
    main_only, validate = load("main-only.yml"), load("validate.yml")
    main_only["jobs"]["geometry3d-full-g1p-prisms-2"]["if"] = "false"
    results = inner_results(main_only, context("push", "refs/heads/main"))
    assert results["geometry3d-full-g1p-prisms-2"] == "skipped"
    assert not outer_gate_passes(main_only, validate, results)


def test_the_outer_gate_needs_main_only():
    validate = load("validate.yml")
    validate["jobs"]["tests"]["needs"].remove("main-only")
    with pytest.raises(AssertionError):
        check(load("main-only.yml"), validate, load("validate-main-only.yml"))


def g1p_part():
    """The extrude test file's g1p_part, taken from its source alone (the module imports simcase)."""
    import ast
    source = (ROOT / "tests" / "simcase" / "test_geometry_engine3d_extrude.py").read_text(encoding="utf-8")
    node = next(n for n in ast.parse(source).body if isinstance(n, ast.FunctionDef) and n.name == "g1p_part")
    namespace = {"re": re}
    exec(compile(ast.Module(body=[node], type_ignores=[]), "g1p_part", "exec"), namespace)
    return namespace["g1p_part"]


def test_the_g1p_parts_run_each_seed_once_and_refuse_a_malformed_part():
    part = g1p_part()
    seeds = list(range(200))
    one, two = part(seeds, "1/2"), part(seeds, "2/2")
    assert one == list(range(1, 200, 2)) and two == list(range(0, 200, 2))
    assert sorted(one + two) == seeds
    assert part(seeds, "1/1") == seeds
    assert sorted(sum((part(seeds, f"{k}/3") for k in (1, 2, 3)), [])) == seeds
    for bad in ("", "0/2", "3/2", "1/0", "1-2", "a/2", " 1/2"):
        with pytest.raises(ValueError, match="OPENPHYSICS_GEOMETRY3D_G1P_PART must be k/n"):
            part(seeds, bad)


def test_a_lazily_imported_helper_left_out_of_a_family_fails(monkeypatch):
    """The extrude file imports the footprint module inside a test; a family that runs the extrude file
    without copying it (and without listing it in HELPERS) fails the check."""
    assert "test_geometry_engine3d_footprint.py" in needs_beside("tests/simcase/test_geometry_engine3d_extrude.py")
    main_only = load("main-only.yml")
    line = 'cp tests/simcase/test_geometry_engine3d_footprint.py tests/simcase/geometry3d_slice2_digests.json "$RUNNER_TEMP/g3d/"\n'
    for part in (1, 2):
        job = main_only["jobs"][f"geometry3d-full-g1p-prisms-{part}"]
        step = next(s for s in job["steps"] if s.get("name") == "Prepare the copy outside the checkout")
        assert line in step["run"]
        step["run"] = step["run"].replace(line, "")
        monkeypatch.setitem(HELPERS, f"geometry3d-full-g1p-prisms-{part}",
                            HELPERS[f"geometry3d-full-g1p-prisms-{part}"] - {"test_geometry_engine3d_footprint.py",
                                                                              "geometry3d_slice2_digests.json"})
    with pytest.raises(AssertionError, match="test_geometry_engine3d_footprint.py"):
        check(main_only, load("validate.yml"), load("validate-main-only.yml"))


ORDER_GATES_JOB = "galerkin-order-gates"
SWITCH_READ = re.compile(r'os\.environ\.get\("(OPENPHYSICS_[A-Z0-9_]+)"\) == "1"')


def order_gate_nodes(step):
    """The node ids of the NODES=( ... ) array in galerkin-order-gates' run step."""
    block = re.search(r"NODES=\(\n(.*?)\n\s*\)", step["run"], re.S)
    assert block, step["run"]
    return shlex.split(block.group(1))


def test_the_order_gates_run_tests_the_default_run_does_not_define():
    """galerkin-order-gates runs each listed node with its file's switch set, from the checkout, and checks
    that exactly those tests ran; without the switch the default run (the pull request parts) does not
    collect them, and with it each is collected."""
    job = load("main-only.yml")["jobs"][ORDER_GATES_JOB]
    assert job["timeout-minutes"] == 180 and "needs" not in job
    (step,) = [s for s in job["steps"] if "python -m pytest" in s.get("run", "")]
    nodes = order_gate_nodes(step)
    assert nodes and len(set(nodes)) == len(nodes), nodes
    assert 'for i in "${!NODES[@]}"' in step["run"] and '"${NODES[@]}" <<' in step["run"] and COUNTS_LINE in assertion_lines(step["run"])
    names_line = 'assert names == sorted(node.split("::")[-1] for node in sys.argv[2:]), names'
    assert names_line in assertion_lines(step["run"])
    switches = set()
    for node in nodes:
        path, name = node.split("::")
        text = (ROOT / path).read_text(encoding="utf-8")
        found = set(SWITCH_READ.findall(text))
        assert len(found) == 1, (path, found)
        switches |= found
        assert f"def {name.split('[')[0]}(" in text, node
    assert all(step.get("env", {}).get(s) == "1" for s in switches), (switches, step.get("env"))
    clean = {k: v for k, v in os.environ.items() if not k.startswith("OPENPHYSICS_")}
    for env, expected in ((clean, set()), ({**clean, **{s: "1" for s in switches}}, set(nodes))):
        out = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider",
                              *sorted({n.split("::")[0] for n in nodes})],
                             cwd=ROOT, env=env, capture_output=True, text=True)
        collected = {line.strip() for line in out.stdout.splitlines() if "::" in line}
        assert out.returncode == 0 and collected, out.stdout + out.stderr
        assert {n for n in nodes if n in collected} == expected, (expected, sorted(collected))


def test_the_order_gates_run_four_at_once_and_any_failure_counts(tmp_path):
    # The step as written, with a stand-in for pytest: each node in its own process, all results checked.
    if os.name == "nt":
        pytest.skip("the step runs in bash on Linux")
    (step,) = [s for s in load("main-only.yml")["jobs"][ORDER_GATES_JOB]["steps"] if "python -m pytest" in s.get("run", "")]
    nodes = order_gate_nodes(step)
    stub = tmp_path / "bin" / "python"
    stub.parent.mkdir()
    stub.write_text(f"""#!{sys.executable}
import os, sys, time
if sys.argv[1] == "-":
    exec(sys.stdin.read()) if sys.argv.pop(0) else None
    sys.exit()
out = next(a.split("=", 1)[1] for a in sys.argv if a.startswith("--junitxml="))
name = next(a for a in sys.argv if "::" in a).split("::")[-1]
folder = os.environ["RUNNER_TEMP"]
count = lambda kind: len([f for f in os.listdir(folder) if f.startswith(kind)])
open(folder + "/running-" + name, "w").close()
open(folder + "/started-" + name, "w").close()
for _ in range(200):  # each waits until four have started: one after another they would never be there
    if count("started-") >= 4:
        break
    time.sleep(0.05)
else:
    sys.exit("not at once")
time.sleep(0.1)
if count("running-") > 4:
    open(folder + "/too-many", "w").close()
os.remove(folder + "/running-" + name)
bad = os.environ.get("BAD") == name
skipped = int(os.environ.get("SKIPPED") == name)
open(out, "w").write(f'<testsuites><testsuite skipped="{{skipped}}" failures="{{int(bad)}}" errors="0" tests="1"><testcase name="{{name}}"/></testsuite></testsuites>')
print("ran", name)
sys.exit(int(bad))
""", encoding="utf-8")
    stub.chmod(0o755)
    names = [node.split("::")[-1] for node in nodes]

    def run(label, **extra):
        folder = tmp_path / label
        folder.mkdir()
        env = dict(os.environ, RUNNER_TEMP=str(folder), PATH=f"{stub.parent}{os.pathsep}{os.environ['PATH']}", **extra)
        done = subprocess.run([BASH, "-e", "-c", step["run"]], cwd=ROOT, env=env, capture_output=True, text=True, timeout=60)
        assert not (folder / "too-many").exists()
        return done

    good = run("good")
    assert good.returncode == 0, good.stdout + good.stderr
    assert all(f"ran {name}" in good.stdout for name in names) and f"{len(names)} tests; the listed" in good.stdout
    for name in names:
        assert run(f"bad-{name}", BAD=name).returncode != 0
        assert run(f"skipped-{name}", SKIPPED=name).returncode != 0
