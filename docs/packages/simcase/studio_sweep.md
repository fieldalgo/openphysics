# Solve at several values in Studio

**English** | [한국어](../../locales/ko/pages/packages/simcase/studio_sweep.md)

[Documentation home](../../README.md) · [simcase overview](overview.md) · [Multiphysics documents](multiphysics_document.md)

The sweep page is a separate Studio page at `/sweep`. It solves a document whose physics are joined by couplings at several
values of one quantity: a voltage, a speed, a temperature. It is the [sweep](multiphysics_document.md#sweeps-one-value-several-points)
of `simcase run`, with the same call and the same files, and it computes nothing of its own.

```sh
python -m simcase.studio            # then open http://127.0.0.1:8765/sweep, or press the link under "Workspace tools" in the workspace
```

## Using the page

1. **Open** an example or a document (`.json`). The physics can be of any kind that `simcase run` joins, also those that the
   workspace does not run.
2. **What changes.** Choose one value from the list, which has the quantities of the physics entries that a sweep can vary, one component of a vector
   among them. **A value that is not in the list cannot be varied**, here or with `simcase run`: a sweep varies one quantity that
   stands by itself under `physics`. So materials, geometry and the mesh are not in the list, and values that are read together are not either, such as
   those of a `convection` entry (`heat_transfer_coefficient`, `ambient_temperature`) or a `radiation` entry (`emissivity`, `ambient_temperature`): solve one document for each. Then give the values: type them, separated by commas or
   spaces, or give a first value, a last value and the number of points. The line below says which points will be solved. **Write a
   decimal with a point**: `1,5` is two values.
3. **Solve all points.** The line above the table says which point and which physics is being solved. **Stop** ends the
   solve at once; the points already solved stay, and the one being solved is dropped.
4. **Results.** The table has the state, the time and one number of every point, and the graph draws that number against the value.
   Choose the number above the graph: the page offers those that change from point to point, and **Show every number**
   offers all of them, with the checks of the solve. **Show** opens a point: its warnings, its numbers, its log, its pictures (with
   `results.plots` true) and a ZIP of its files.
5. **Download table (CSV)** gives the `sweep.csv` that `simcase run` writes. **Save document** gives the document with its
   sweep, for `simcase run` or for another day.

A point that cannot be solved shows why, with a cross on the axis of the graph, and the next point is solved. A value that a
physics refuses is named before anything is solved, with its place in the list.

## What is kept, and where

Every sweep stays on this computer in a folder of its own, so its results are there after a reload and after Studio was closed.

- **Where:** `openphysics/sweeps` in the cache folder of the user (`$XDG_CACHE_HOME` or `~/.cache`; `%LOCALAPPDATA%` on Windows), or the
  folder that `OPENPHYSICS_STUDIO_SWEEPS` names. In a sweep's folder, `document.json` is the document as it was solved and
  `result` is what `simcase run` would have written.
- **How many:** the newest four. A new sweep removes the oldest that is not being solved. **Download what you want to keep**, or press **Remove** to make room:
  with `results.save_fields` true the arrays of every point are on the disk.
- **Studio closed during a sweep:** the solve ends with it. The points solved until then are shown, and the page says why the sweep ended.
  It does not go on by itself: run the sweep again for the others.

## Limits

- At most 200 points, one sweep at a time. `simcase run` takes 1,000.
- No maps of the fields: the page shows numbers, and pictures where the document asks for them. Download a point's files for its arrays.
- A document with optical modes alone is swept on the classic page at `/`; a document with one physics of another kind has no sweep.

## Validation

Criteria fixed before the code (2027-01-01), measured on Linux x86-64 with Chromium:
[`tests/simcase/test_studio_sweep_page.py`](../../../tests/simcase/test_studio_sweep_page.py),
`tests/simcase/studio_sweep_page.cjs` and `tools/studio_browser/sweep_browser.mjs`, which CI runs.

| Check | Threshold | Measured |
|---|---|---|
| DS-1 five documents (the 2D chain, the 3D chain, heat to modes, a part that air cools with its speed swept, a cooled conductor) against `simcase run` on the same text | the same files; every array, `model.json` and `sweep.csv` byte for byte; the summaries and logs but for the times | the same |
| DS-2 Stop | the solved points stay; no process after 5 s; the next sweep starts | as stated |
| DS-3 a reload during a sweep | the document, the progress and the solved points are back | as stated |
| DS-4 the server killed during a sweep | the solved points are read after a restart; the process of the solve is gone | gone within 20 s |
| DS-5 a point that fails in its solve; a value that is refused | the reason at that point, and the others solved; the place of the value | as stated |
| DS-6 30 points | no task of the page over 200 ms; the state within 1 s | none over 50 ms; 12 ms |
| DS-7 the keyboard alone; 390 px wide | every step; nothing wider than the page | as stated |
| DS-8 English and Korean | no text left in the other language | none |
| DS-9 a document that was not edited; a range | the same bytes when saved; both ends exact, and only `study` changed | as stated |
