# See how far a result can be trusted

**English** | [한국어](../locales/ko/pages/results/evidence.md)

[Documentation home](../README.md) · [Results, export and trust](index.md)

`simcase evidence` puts in one place what is known about the type of calculation you ran, and what your own run said:

```sh
simcase run model.json -o out/first
simcase evidence out/first                 # short
simcase evidence out/first --checks        # every recorded check, with its case, threshold and measured value
simcase evidence out/first --language ko   # in Korean
simcase evidence out/first --json          # everything, as JSON
simcase evidence model.json                # a document that has not been run
```

It runs nothing, builds no mesh and writes nothing. The exit code is 0, or 2 when the input is neither a folder that
`simcase run` wrote nor a valid format 0.3 document. Of a multiphysics sweep, give the folder of one point.

## What it shows

A summary of five lines comes first, then:

1. **The warnings of this run**: those still open, and those that the document accepts with the reason it gives. The number
   and codes of the notes follow. [When a run gives a warning](../guide/warnings.md) says what to do.
2. **What the solve balanced**: the imbalances and residuals of the run, every digit as `summary.json` has it, and for a
   multiphysics document what each connection carried.
3. **What the type was checked against**: the rows of the validation tables on the page of the type.
4. **What was registered and missed, or could not be settled**: the entries of the
   [register](../validation/registered-not-met.md) that belong to that page, and apart from them those of the solver behind
   it. Rows that the page calls failed in other words are listed apart too.
5. **What to read**: the sections on validation and limits, and the pages of the solver.

## What it does not show

- **It does not check your problem.** The checks were measured on the cases they describe. Your mesh, the ratios of your
  materials and your shape may lie outside them, and the command does not judge that.
- **It does not count checks as passed.** Many tables state a threshold and a measured value without a verdict, so the
  command repeats the row and adds nothing.
- **A small residual is not a small error.** It says that the equations were solved on this mesh. Whether the mesh is fine
  enough takes [a second mesh](../validation/convergence.md).
- Studies, curves and remarks that stand in the text of a page and not in a validation table are not repeated: follow the links.
- The checks are those of the installed simcase. A result does not say which version made it.

## The types it knows

`electric.steady3d`, `thermal.steady3d`, `joule.steady3d`, `mechanics.thermoelastic3d` and `mechanics.elasticity3d`, and
[the chain on a 3D component](../packages/simcase/multiphysics_document.md#the-same-chain-on-a-3d-component) that connects
the first, the second and the fourth, also with [a conductivity that follows the temperature](../packages/simcase/multiphysics_document.md#a-conductivity-that-follows-the-temperature). Of [a part that a fluid cools](../packages/simcase/multiphysics_document.md#a-part-that-a-fluid-cools),
also [heated by a current](../packages/simcase/multiphysics_document.md#a-part-that-a-current-heats-and-a-fluid-cools) whose conductivity may
[follow the temperature](../packages/simcase/multiphysics_document.md#a-cooled-conductor-whose-conductivity-follows-the-temperature),
it knows the connections, the current and the structure, not yet `thermal.conjugate3d` itself. Of
[a cooled part in 2D](../packages/simcase/multiphysics_document.md#a-cooled-part-in-2d) it knows the connection only. What is recorded about one connection is
not said of another; a passage that belongs to none in particular is shown and marked so. Every other type is said to have "no evidence data yet", which speaks neither for nor
against it; its warnings are still shown. The command does not read the records that Studio keeps; Studio
shows the same about them itself.

What is known about hexahedral elements only is left out, with its number and a link, when the result says that it was solved
on tetrahedra or the document asks for them. `--checks` shows it, and so does the short form when the element shape is unknown.

## In Studio

The 3D model page and the results of a 3D chain have a closed line, "How far can I trust this answer?". Opened, it gives the
summary, the recorded checks, the criteria that were missed and the pages to read, in the words of this command and in the language
of the page. The warnings and values of the run are on the page already, so they are not repeated; not every page gives the
residuals that the command lists. It is asked for when it is first opened, and nothing of it is saved with the run.

## In Python

```python
from simcase.result_evidence import evidence, render_text

found = evidence("out/first", language="en")      # JSON data; the same as --json
found["diagnostics"]["open"]                      # the warnings that nobody accepted
found["physics"][0]["balances"]                   # [{"name": ..., "saved": {"value": ..., "unit": ...}}, ...]
print(render_text(found, checks=True))
```

A program that shows a result with its own warnings can ask for the types alone:
`simcase.evidence_of_types({"heat": "thermal.steady3d"}, shape="tetrahedra", language="en")`. Studio does.

`EvidenceError` (a `ValueError`) names the input that cannot be read.

## Where the data come from

The checks are copied from the documentation into the package by `tools/result_evidence.py`, never typed again, and CI fails
when the two differ. See the [documentation map](../development/documentation.md#evidence-data-of-results).
