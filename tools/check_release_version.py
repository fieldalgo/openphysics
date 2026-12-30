# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Check that the distributions agree on one release version.

All distributions under packages/ release in lockstep. This check fails unless

- every packages/<name>/pyproject.toml declares the same version,
- every import package's ``__version__`` (read from its source, not imported)
  equals that version,
- every packages/<name>/Cargo.toml (a compiled kernel) declares that version,
- every wheel built from tools/ (tools/<dir>/wheel/<package>/__init__.py, the CAD worker's
  ``openphysics-cad-worker``) has that ``__version__``,
- every requirement between our own distributions, runtime or extra, admits
  that version and stops before the next minor series, and one on a wheel built
  from tools/ (the CAD worker, which must answer simcase's protocol) names exactly
  that version (``==``), as does one on simcase in the same group, and
- CHANGELOG.md has a ``## [Unreleased]`` section or a section for that version.

With ``--tag`` it also refuses changelog fragments left in changelog.d/ (the
version-change PR assembles them with ``tools/changelog.py --assemble``) and
Markdown in the root, packages/ and docs/ that still says the release is not on PyPI yet (a package README becomes the PyPI description).

With ``--tag vX.Y.Z`` (a release), the tag must name that version and
CHANGELOG.md must have a dated ``## [X.Y.Z] - YYYY-MM-DD`` section. Run it from
the repository root as a file: ``python tools/check_release_version.py``.
"""

import argparse
import ast
from pathlib import Path
import re
import sys
import tomllib

from packaging.requirements import Requirement
from packaging.utils import canonicalize_name
from packaging.version import Version

ROOT = Path(__file__).resolve().parents[1]
# Pre-release wording that must be gone before a tag (English and Korean pages), the two programs' too (meshloom and
# the CAD worker, released since openphysics[cad]: "build it from source", "built from the same commit", an empty
# 0.0.1 reservation). A line may break inside it.
NOT_PUBLISHED = re.compile(r"not\s+on\s+PyPI\s+yet|\d\s+is\s+not\s+published\s+yet|they\s+are\s+not\s+on\s+PyPI"
                           r"|아직\s+PyPI에\s+없|\d[은는]\s+아직\s+게시되지\s+않|PyPI에\s+없으므로"
                           r"|built\s+from\s+the\s+same\s+commit|build\s+it\s+from\s+source|not\s+on\s+PyPI\s+either"
                           r"|which\s+is\s+not\s+on\s+PyPI|built\s+from\s+source\s+and\s+not\s+on\s+PyPI"
                           r"|only\s+an\s+empty\s+`?0\.0\.1`?\s+reservation|holds\s+only\s+an\s+empty\s+name\s+reservation"
                           r"|not\s+published\s+on\s+PyPI|같은\s+커밋으로\s+지은|PyPI에서(?:는)?\s+받을\s+수\s+없|PyPI에\s+올리지\s+않"
                           r"|PyPI에\s+발행하지\s+않|빈\s+`0\.0\.1`\s+(이름\s+)?예약만|빈\s+이름\s+예약만")
SECTION = re.compile(r"^## \[(?P<name>[^\]]+)\](?: - (?P<date>\d{4}-\d{2}-\d{2}))?\s*$", re.M)


def pyprojects(root):
    return {path.parent.name: tomllib.loads(path.read_text(encoding="utf-8"))
            for path in sorted((root / "packages").glob("*/pyproject.toml"))}


def source_version(init):
    """The string assigned to ``__version__`` at module level of an __init__.py."""
    for node in ast.parse(init.read_text(encoding="utf-8")).body:
        if (isinstance(node, ast.Assign) and len(node.targets) == 1
                and getattr(node.targets[0], "id", None) == "__version__"
                and isinstance(node.value, ast.Constant) and isinstance(node.value.value, str)):
            return node.value.value
    return None


def check(root=ROOT, tag=None):
    """Return (version, errors); errors is empty when everything agrees."""
    errors = []
    projects = pyprojects(root)
    if not projects:
        return None, ["no packages/*/pyproject.toml found"]
    versions = {name: data["project"]["version"] for name, data in projects.items()}
    distinct = sorted(set(versions.values()))
    if len(distinct) != 1:
        errors.append(f"pyproject versions differ: {versions}")
        return None, errors
    version = distinct[0]
    parsed = Version(version)
    if str(parsed) != version:
        errors.append(f"version {version!r} is not in normalized form ({parsed})")
    next_series = Version(f"{parsed.major}.{parsed.minor + 1}")

    for name in projects:
        for init in sorted((root / "packages" / name / "src").glob("*/__init__.py")):
            found = source_version(init)
            relative = init.relative_to(root).as_posix()
            if found is None:
                errors.append(f"{relative}: no __version__ string")
            elif found != version:
                errors.append(f"{relative}: __version__ {found!r} != {version!r}")

    for cargo in sorted((root / "packages").glob("*/Cargo.toml")):
        found = tomllib.loads(cargo.read_text(encoding="utf-8")).get("package", {}).get("version")
        if found != version:
            errors.append(f"{cargo.relative_to(root).as_posix()}: package version {found!r} != {version!r}")

    # Wheels built outside packages/ (tools/studio_cad/build_wheel.py) take their version from here.
    tool_wheels = {canonicalize_name(init.parent.name) for init in root.glob("tools/*/wheel/*/__init__.py")}
    for init in sorted(root.glob("tools/*/wheel/*/__init__.py")):
        found = source_version(init)
        relative = init.relative_to(root).as_posix()
        if found != version:
            errors.append(f"{relative}: __version__ {found!r} != {version!r}")

    ours = {canonicalize_name(name) for name in projects}
    for name, data in projects.items():
        project = data["project"]
        groups = {"dependencies": project.get("dependencies", [])}
        for extra, requirements in project.get("optional-dependencies", {}).items():
            groups[f"optional-dependencies.{extra}"] = requirements
        for group, requirements in groups.items():
            names = {canonicalize_name(Requirement(t).name) for t in requirements}
            for text in requirements:
                requirement = Requirement(text)
                where = f"packages/{name}/pyproject.toml {group}: {text!r}"
                if canonicalize_name(requirement.name) in tool_wheels:
                    if str(requirement.specifier) != f"=={version}":
                        errors.append(f"{where} must name exactly =={version}")
                    continue
                if canonicalize_name(requirement.name) not in ours:
                    continue
                if names & tool_wheels and canonicalize_name(requirement.name) == "simcase" \
                        and str(requirement.specifier) != f"=={version}":
                    errors.append(f"{where} must name exactly =={version}, as the CAD worker beside it")
                if not requirement.specifier.contains(parsed, prereleases=True):
                    errors.append(f"{where} does not admit {version}")
                if requirement.specifier.contains(next_series, prereleases=True):
                    errors.append(f"{where} admits {next_series}; bound it below the next minor series")

    changelog = root / "CHANGELOG.md"
    if not changelog.is_file():
        errors.append("CHANGELOG.md is missing")
        return version, errors
    sections = {m["name"]: m["date"] for m in SECTION.finditer(changelog.read_text(encoding="utf-8"))}
    if tag is not None:
        if tag != f"v{version}":
            errors.append(f"tag {tag!r} does not name version {version!r}; expected v{version}")
        if not sections.get(version):
            errors.append(f"CHANGELOG.md has no dated '## [{version}] - YYYY-MM-DD' section")
        left = sorted(p.name for p in (root / "changelog.d").glob("*") if p.is_file())
        if left:
            errors.append(f"changelog.d still holds {len(left)} fragment(s) ({', '.join(left)}); "
                          "run python tools/changelog.py --assemble in the version-change PR")
        for page in sorted([*root.glob("*.md"), *(root / "packages").glob("**/*.md"), *(root / "docs").glob("**/*.md")]):
            # a changelog records history, which may quote the wording
            if not page.name.lower().startswith("changelog") and NOT_PUBLISHED.search(page.read_text(encoding="utf-8")):
                errors.append(f"{page.relative_to(root).as_posix()} still says the release is not on PyPI; "
                              "update it before tagging")
    elif "Unreleased" not in sections and version not in sections:
        errors.append(f"CHANGELOG.md has neither '## [Unreleased]' nor '## [{version}]'")
    return version, errors


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tag", help="release tag, for example v0.0.2")
    args = parser.parse_args(argv)
    version, errors = check(ROOT, args.tag)
    for error in errors:
        print(f"error: {error}", file=sys.stderr)
    if errors:
        return 1
    print(f"all distributions at {version}" + (f", tag {args.tag}" if args.tag else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
