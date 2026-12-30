# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tests for tools/check_release_version.py on the checkout and on small synthetic trees."""

import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location(
    "check_release_version", ROOT / "tools" / "check_release_version.py")
release = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(release)


def write(root, name, text):
    path = root / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def tree(root, version="0.1.0", core_version=None, sibling='"core>=0.1.0,<0.2"',
         extra_sibling='"core[fast]>=0.1.0,<0.2"', changelog="## [Unreleased]\n"):
    write(root, "packages/core/pyproject.toml",
          f'[project]\nname = "core"\nversion = "{version}"\ndependencies = ["numpy>=1.26"]\n')
    write(root, "packages/core/src/core/__init__.py",
          f'"""Core."""\n\n__version__ = "{core_version or version}"\n')
    write(root, "packages/suite/pyproject.toml",
          f'[project]\nname = "suite"\nversion = "{version}"\ndependencies = [{sibling}]\n'
          f'[project.optional-dependencies]\nfast = [{extra_sibling}]\n')
    write(root, "CHANGELOG.md", "# Changelog\n\n" + changelog)
    return root


def test_checkout_versions_agree():
    version, errors = release.check(ROOT)
    assert errors == []
    assert version


def test_consistent_tree_passes(tmp_path):
    assert release.check(tree(tmp_path)) == ("0.1.0", [])


def test_pyproject_versions_must_match(tmp_path):
    tree(tmp_path)
    write(tmp_path, "packages/suite/pyproject.toml",
          '[project]\nname = "suite"\nversion = "0.1.1"\ndependencies = ["core>=0.1.0,<0.2"]\n')
    _, errors = release.check(tmp_path)
    assert len(errors) == 1 and "versions differ" in errors[0]


def test_source_version_must_match(tmp_path):
    _, errors = release.check(tree(tmp_path, core_version="0.0.1"))
    assert errors == ["packages/core/src/core/__init__.py: __version__ '0.0.1' != '0.1.0'"]


def test_missing_source_version_fails(tmp_path):
    tree(tmp_path)
    write(tmp_path, "packages/core/src/core/__init__.py", "VERSION = '0.1.0'\n")
    _, errors = release.check(tmp_path)
    assert errors == ["packages/core/src/core/__init__.py: no __version__ string"]


def test_sibling_requirement_must_admit_the_version(tmp_path):
    _, errors = release.check(tree(tmp_path, sibling='"core>=0.1.1,<0.2"'))
    assert len(errors) == 1 and "does not admit 0.1.0" in errors[0]


def test_sibling_requirement_needs_an_upper_bound(tmp_path):
    _, errors = release.check(tree(tmp_path, extra_sibling='"core[fast]>=0.1"'))
    assert len(errors) == 1 and "optional-dependencies.fast" in errors[0] and "admits 0.2" in errors[0]


def test_third_party_requirements_are_ignored(tmp_path):
    _, errors = release.check(tree(tmp_path, sibling='"core>=0.1.0,<0.2", "scipy>=1.11.2"'))
    assert errors == []


def test_changelog_needs_unreleased_or_version_section(tmp_path):
    _, errors = release.check(tree(tmp_path, changelog="## [0.0.9] - 2026-01-01\n"))
    assert errors == ["CHANGELOG.md has neither '## [Unreleased]' nor '## [0.1.0]'"]


def test_release_tag_must_name_the_version(tmp_path):
    tree(tmp_path, changelog="## [0.1.0] - 2026-10-21\n")
    assert release.check(tmp_path, "v0.1.0") == ("0.1.0", [])
    _, errors = release.check(tmp_path, "v0.1.1")
    assert errors == ["tag 'v0.1.1' does not name version '0.1.0'; expected v0.1.0"]
    _, errors = release.check(tmp_path, "0.1.0")
    assert len(errors) == 1 and "expected v0.1.0" in errors[0]


def test_release_needs_a_dated_changelog_section(tmp_path):
    _, errors = release.check(tree(tmp_path), "v0.1.0")
    assert errors == ["CHANGELOG.md has no dated '## [0.1.0] - YYYY-MM-DD' section"]
    _, errors = release.check(tree(tmp_path, changelog="## [0.1.0]\n"), "v0.1.0")
    assert len(errors) == 1 and "dated" in errors[0]


def test_command_line_exit_status(tmp_path, capsys):
    assert release.main([]) == 0
    assert "all distributions at" in capsys.readouterr().out
    assert release.main(["--tag", "v999.0.0"]) == 1
    assert "does not name version" in capsys.readouterr().err


def test_compiled_kernel_version_must_match(tmp_path):
    root = tree(tmp_path)
    write(root, "packages/core/Cargo.toml", '[package]\nname = "core-kernel"\nversion = "0.1.0"\n')
    assert release.check(root)[1] == []
    write(root, "packages/core/Cargo.toml", '[package]\nname = "core-kernel"\nversion = "0.0.9"\n')
    assert any("Cargo.toml: package version '0.0.9' != '0.1.0'" in e for e in release.check(root)[1])


def test_release_refuses_pages_that_say_the_release_is_not_on_pypi(tmp_path):
    tree(tmp_path, changelog="## [0.1.0] - 2026-10-21\n")
    write(tmp_path, "packages/suite/README.md", "**0.1.0 is not on PyPI yet.** Install from source.\n")
    write(tmp_path, "docs/locales/ko/pages/packages/suite/overview.md", "0.1.0은 아직 PyPI에 없습니다.\n")
    write(tmp_path, "docs/locales/ko/pages/changelog.md", "- 문서: 0.1.0이 아직 PyPI에 없다는 것을 밝힙니다.\n")
    write(tmp_path, "CHANGELOG-before-first-release.md", "- Docs: 0.1.0 is not on PyPI yet.\n")
    # before a release the wording is expected
    assert release.check(tmp_path)[1] == []
    _, errors = release.check(tmp_path, "v0.1.0")
    assert errors == [
        "docs/locales/ko/pages/packages/suite/overview.md still says the release is not on PyPI; update it before tagging",
        "packages/suite/README.md still says the release is not on PyPI; update it before tagging"]


@pytest.mark.parametrize("page, text", [
    ("README.md", "They are Alpha; they are not on PyPI, so install\nfrom the repository."),
    ("README.md", "0.1.0 is not on\nPyPI yet."),
    ("docs/architecture.md", "0.1.0 is not published yet: PyPI holds an empty name."),
    ("docs/locales/ko/pages/architecture.md", "0.1.0은 아직 게시되지\n않았습니다."),
    ("docs/locales/ko/pages/overview.md", "PyPI에 없으므로 저장소에서 설치합니다."),
])
def test_release_refuses_the_other_wordings_and_the_root_readme(tmp_path, page, text):
    tree(tmp_path, changelog="## [0.1.0] - 2026-10-21\n")
    write(tmp_path, page, text)
    assert release.check(tmp_path)[1] == []
    assert release.check(tmp_path, "v0.1.0")[1] == [
        f"{page} still says the release is not on PyPI; update it before tagging"]


def test_release_accepts_the_root_changelog(tmp_path):
    tree(tmp_path, changelog="## [0.1.0] - 2026-10-21\n\n- 0.1.0 was not on PyPI yet.\n")
    write(tmp_path, "README.md", "`mesher` comes with `pip install \"suite[cad]\"`.\n")
    assert release.check(tmp_path, "v0.1.0")[1] == []


@pytest.mark.parametrize("page, text", [
    # meshloom and the CAD worker are released with the others since openphysics[cad]
    ("README.md", "`mesher` is built from source and not on PyPI."),
    ("docs/overview.md", "Install the worker wheel built from the\nsame commit."),
    ("docs/capabilities.md", "PyPI holds only an empty `0.0.1` reservation of the name."),
    ("packages/suite/README.md", "the CAD worker, which is not on PyPI either"),
    ("docs/locales/ko/pages/overview.md", "`mesher`는 PyPI에서 받을 수 없습니다."),
    ("docs/locales/ko/pages/capabilities.md", "PyPI에는 빈 `0.0.1` 이름 예약만 있습니다."),
])
def test_release_refuses_pages_that_say_a_program_is_not_on_pypi(tmp_path, page, text):
    tree(tmp_path, changelog="## [0.1.0] - 2026-10-21\n")
    write(tmp_path, page, text + "\n")
    assert release.check(tmp_path)[1] == []
    assert release.check(tmp_path, "v0.1.0")[1] == [
        f"{page} still says the release is not on PyPI; update it before tagging"]


def test_release_refuses_unassembled_changelog_fragments(tmp_path):
    tree(tmp_path, changelog="## [0.1.0] - 2026-10-21\n")
    write(tmp_path, "changelog.d/new-thing.md", "# Added\n")
    assert release.check(tmp_path) == ("0.1.0", [])  # CI without a tag accepts fragments
    _, errors = release.check(tmp_path, "v0.1.0")
    assert errors == ["changelog.d still holds 1 fragment(s) (new-thing.md); "
                      "run python tools/changelog.py --assemble in the version-change PR"]


def test_tool_built_wheel_version_must_match(tmp_path):
    root = tree(tmp_path)
    write(root, "tools/studio_cad/wheel/worker/__init__.py", '__version__ = "0.1.0"\n')
    assert release.check(root)[1] == []
    write(root, "tools/studio_cad/wheel/worker/__init__.py", '__version__ = "0.0.9"\n')
    assert release.check(root)[1] == [
        "tools/studio_cad/wheel/worker/__init__.py: __version__ '0.0.9' != '0.1.0'"]
    write(root, "tools/studio_cad/wheel/worker/__init__.py", '"""No version."""\n')
    assert release.check(root)[1] == ["tools/studio_cad/wheel/worker/__init__.py: __version__ None != '0.1.0'"]


def test_checkout_checks_the_cad_worker_wheel_version():
    version, _ = release.check(ROOT)
    init = ROOT / "tools/studio_cad/wheel/openphysics_cad_worker/__init__.py"
    assert release.source_version(init) == version


def test_a_requirement_on_a_tool_built_wheel_names_exactly_the_version(tmp_path):
    # The CAD worker must answer simcase's protocol, which changes between releases.
    root = tree(tmp_path, extra_sibling='"core[fast]>=0.1.0,<0.2", "worker==0.1.0"')
    write(root, "tools/studio_cad/wheel/worker/__init__.py", '__version__ = "0.1.0"\n')
    assert release.check(root)[1] == []
    tree(tmp_path, extra_sibling='"core[fast]>=0.1.0,<0.2", "worker>=0.1.0,<0.2"')
    assert release.check(root)[1] == [
        "packages/suite/pyproject.toml optional-dependencies.fast: 'worker>=0.1.0,<0.2' must name exactly ==0.1.0"]


def test_simcase_beside_a_tool_built_wheel_names_exactly_the_version(tmp_path):
    root = tree(tmp_path, extra_sibling='"worker==0.1.0", "simcase>=0.1.0,<0.2"')
    write(root, "packages/simcase/pyproject.toml", '[project]\nname = "simcase"\nversion = "0.1.0"\n')
    write(root, "tools/studio_cad/wheel/worker/__init__.py", '__version__ = "0.1.0"\n')
    assert release.check(root)[1] == [
        "packages/suite/pyproject.toml optional-dependencies.fast: 'simcase>=0.1.0,<0.2' must name exactly ==0.1.0, "
        "as the CAD worker beside it"]
    tree(tmp_path, extra_sibling='"worker==0.1.0", "simcase==0.1.0"')
    assert release.check(root)[1] == []


def test_the_cad_extra_pins_the_worker_to_the_release():
    import tomllib
    from packaging.requirements import Requirement
    version, errors = release.check(ROOT)
    assert errors == []
    meta = tomllib.loads((ROOT / "packages/openphysics/pyproject.toml").read_text(encoding="utf-8"))["project"]
    cad = {Requirement(r).name: str(Requirement(r).specifier) for r in meta["optional-dependencies"]["cad"]}
    assert cad == {"meshloom": f"<0.1,>={version}", "openphysics-cad-worker": f"=={version}", "simcase": f"=={version}"}
    assert not [r for r in meta["dependencies"] if Requirement(r).name in ("meshloom", "openphysics-cad-worker")]
