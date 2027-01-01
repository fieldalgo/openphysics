# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The repository's own rules, checked from its files in about a minute, before the test suite runs.

    python tools/check_rules.py

Layers and private names between and inside the packages, unit and sign conventions, stored reference
values, Markdown links, registers, changelog fragments, release versions and the workflows. Nothing here needs
the CAD worker, meshloom's compiled kernel, jax, torch or an installed package. In CI the ``repository-rules``
job runs this without waiting for anything; the source parts run the same tests again with the full
environment, so a test listed here is not taken from them. The exit status is 1 when a check fails.
"""

from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]

#: Test files, or single tests, that read the repository's files. Each group is one pytest process; the groups run at the same time.
TESTS = {
    "rules inside the packages": [
        "tests/galerkin/test_layers.py",
        "tests/simcase/test_galerkin_imports.py",
        "tests/galerkin/test_independence.py",
        "tests/galerkin/test_conventions.py",
        "tests/galerkin/test_arpack_rng.py",
        "tests/simcase/test_arpack_rng_simcase.py",
        "tests/gmshio/test_gmshio_scale.py",
        "tests/meshine/test_meshine_scale.py",
        "tests/simcase/test_registry.py",
        "tests/simcase/test_number_bounds_corpus.py",
        "tests/simcase/test_geometry_document_doc_claims.py",
        "tests/simcase/test_execution_line.py",
    ],
    "stored reference values": [
        "tools/tests/test_reference_values.py",
        "tools/tests/test_panel_edge_volume_references.py",
        "tools/tests/test_studio_vendor_three_records.py",
        "tools/tests/test_studio_pins.py",
    ],
    "reference import zones": [
        "tools/tests/test_reference_zones.py",
    ],
    "CI's lists of tests": [
        "tools/tests/test_slow_list_sharing.py",
        "tools/tests/test_no_skip_behind_a_switch.py",
        "tools/tests/test_openphysics_shard.py::test_every_file_that_can_reach_the_cad_worker_is_classified",
        "tools/tests/test_openphysics_shard.py::test_the_stored_slow_list_is_long_tests_of_existing_files",
    ],
    "documents, registers and workflows": [
        "tools/tests/test_json_keys.py",
        "tools/tests/test_changelog.py",
        "tools/tests/test_markdown_links.py",
        "tools/tests/test_readme_links.py",
        "tools/tests/test_capability_table.py",
        "tools/tests/test_registered_not_met.py",
        "tools/tests/test_result_evidence_data.py",
        "tools/tests/test_first_run_check.py",
        "tools/tests/test_check_release_version.py",
        "tools/tests/test_release_selection.py",
        "tools/tests/test_issue_forms.py",
        "tools/tests/test_cad_element_order_version.py",
        "tools/tests/test_cad_part_files.py",
        "tools/tests/test_validate_gate.py",
        "tools/tests/test_main_only_split.py",
        "tools/tests/test_check_rules.py",
    ],
}

#: The checks that are programs of their own.
COMMANDS = {
    "release version": ["tools/check_release_version.py"],
    "changelog fragments": ["tools/changelog.py", "--check"],
    "Markdown links": ["tools/check_markdown_links.py"],
    "capability table": ["tools/capability_table.py", "--check"],
    "list of warning codes": ["tools/warning_guide.py", "--check"],
    "first-15-minutes page": ["tools/first_run_check.py", "--check-pages"],
    "register of criteria not met": ["tools/check_registered_not_met.py", "--check"],
    "one entry to SciPy's SuperLU": ["tools/check_superlu_entry.py"],
    "evidence data of results": ["tools/result_evidence.py", "--check"],
}


def checks():
    """{name: arguments for the Python interpreter}."""
    pytest = ["-m", "pytest", "-q", "-rfE", "-p", "no:cacheprovider"]
    return {**{name: [*pytest, *files] for name, files in TESTS.items()}, **COMMANDS}


def run(name, arguments):
    sources = [str(path) for path in sorted((ROOT / "packages").glob("*/src"))]
    path = os.pathsep.join(sources + [p for p in [os.environ.get("PYTHONPATH")] if p])
    start = time.monotonic()
    result = subprocess.run([sys.executable, *arguments], cwd=ROOT, env={**os.environ, "PYTHONPATH": path},
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8",
                            errors="replace")
    return name, arguments, result, time.monotonic() - start


def main(selected=None):
    todo = checks() if selected is None else selected
    failed = []
    # The longest first; the output of each check is printed whole when it ends.
    with ThreadPoolExecutor(max_workers=4) as pool:
        for name, arguments, result, seconds in pool.map(lambda item: run(*item), todo.items()):
            print(f"{'ok' if result.returncode == 0 else 'FAILED'}: {name} ({seconds:.0f} s)", flush=True)
            if result.returncode:
                failed.append(name)
                print(result.stdout)
                print(f"To repeat it: python {' '.join(arguments)}\n", flush=True)
    print(f"{len(failed)} of {len(todo)} checks failed" + (f": {', '.join(failed)}" if failed else ""))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
