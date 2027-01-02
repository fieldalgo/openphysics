# Documentation map and translations

**English** | [한국어](../locales/ko/pages/development/documentation.md)

[Documentation home](../README.md)

Keep the documentation home short and place detailed navigation under reader tasks.
Maintain one canonical body per document; several indexes may link to it.

| Location | Contents |
|---|---|
| `getting-started/` | Installation and first-calculation route |
| `modeling/` | Geometry, materials, mesh and package composition |
| `physics/` | EM, heat, electric/Joule and mechanics routes with interfaces, contracts and evidence |
| `results/` | Saved outputs, export and physical trust checks |
| `guide/` | Task-oriented usage routes |
| `reference/` | Package API and JSON contract index |
| `theory/` | Formulation and numerical-method reading routes |
| `validation/` | Independent references, acceptance, benchmarks and historical records |
| `development/` | Contributor entry point and documentation maintenance |
| `packages/<package>/` | Existing canonical package usage, implementation contracts and validation records |

## New pages and translations

1. Update an existing canonical page when the subject belongs there. Put new package documents in `docs/packages/<package>/`.
2. Maintain a Korean counterpart at the same relative path under `docs/locales/ko/pages/`. The English home `docs/README.md` corresponds to Korean `index.md`.
3. Link from the relevant indexes in both languages and add reciprocal language links. Preserve units, equations, commands, thresholds, sources, dates and limits.
4. Distinguish teaching, normative contracts, measurements and historical records. An index must not invent new theory or validation results.

5. Make the first Python block of a page in `docs/packages/galerkin/` run as printed: import what it uses and build its own
   mesh. `tests/galerkin/test_first_examples.py` and `test_first_examples_f_to_z.py` run it on every page and compare the Korean code. A block that takes 5 s
   or more goes on the test's list, and `OPENPHYSICS_ALL_EXAMPLES=1` runs those too. Two of them run without it, on main but not on pull requests.

Keep established package paths for citations and inbound links. If a separate change
moves a canonical body, update relative links, images, manifests and code references
together. Public documents cite shipped material or accessible public sources; private
paths and session records stay outside the public repository.

## Check links

From the repository root, stage new files before running these commands: the checker
reads tracked Markdown only.

```sh
python tools/check_markdown_links.py
python -m pytest -q tools/tests/test_markdown_links.py tools/tests/test_readme_links.py
```

These checks do not fetch external URLs or validate physics. Follow the
[contribution policy](../contributing.md) and [development and validation guide](../development.md)
for the full review and CI process.

## Registered criteria not met

A paragraph, list item or table row that records a criterion as not met or not decidable (it
contains "not met", "not decidable", "undecidable" or "unmet"; on Korean pages also 미충족, 판정 불가,
미달 or 충족하지 못), also where a line ends between the words, must appear in the [register](../validation/registered-not-met.md) of its
language, and the register may list nothing else. Required CI runs the check; when it fails, it names
the page and line. Then run

```sh
python tools/check_registered_not_met.py --update
python tools/check_registered_not_met.py --check
```

`--update` copies the changed texts into the register and adds new entries with `TODO` fields. Fill
each new entry's Cause and Next action with a quotation from the same section of the page, or "not
documented" (Korean "문서에 없음"), and its Impact as `<page title>: not established: "<part of the
item>"`. A passage that only describes the convention goes under "Lines that describe the convention"
with the reason.

## Evidence data of results

[`simcase evidence`](../results/evidence.md) shows the validation tables of the 3D electric, heat and structure pages and the
register's entries about them. They are copied into the files of `packages/simcase/src/simcase/evidence_data`, one for each page. After editing one of
those pages (`TYPES` and `CHAIN` of the tool list them) or the register, run

```sh
python tools/result_evidence.py --write
python tools/result_evidence.py --check
```

and commit the files. Do not edit them, and after a merge conflict in one, write them again. Required CI runs the check. It also
fails when a table has a header that the tool does not know, when a validation page links to an engine page that the tool does
not list, and when a number differs between the English and the Korean page.

## Warning codes

[When a run gives a warning](../guide/warnings.md) is the one list of warning codes. A new code needs one row there in each language: the code, its
sentence from `quantities.json`, what to do, and a link to the section that explains it, on a page that names the code. Do not add it to the table of
`document_format.md`, which keeps only the warnings that no other page explains. Required CI runs the check. When a sentence changes, or after a merge that
kept the rows of both sides, run

```sh
python tools/warning_guide.py --write
python tools/warning_guide.py --check
```

## OpenPhysics navigation axes

Keep model→physics→execution→results as the primary route. Physics pages distinguish
Python engines, JSON/CLI and Studio, exposing same-mesh, coupling-direction, unit and
boundary restrictions. Package navigation is a separate axis for imports/APIs; do not
hide physical explanations behind package names alone. Keep validation records separate
from usage while linking them from the physical problem. For new features, update the
relevant physics/interface routes and bilingual API/evidence links together. Add learning
or design sections when reviewed material exists, not as empty categories.
