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
   and the values of a `convection` or a `radiation` at a face among them, and after them the constants of each material. **A value that is not in the list
   cannot be varied.** Values of the geometry and the mesh, and a material's table or model, are not swept: solve one document for each. Then give the values: type them, separated by commas or
   spaces, or give a first value, a last value and the number of points. The line below says which points will be solved. **Write a
   decimal with a point**: `1,5` is two values.
3. **What to keep, and how many at once.**
   - **Keep each point's distributions** is on as `results.save_fields` of the document is. Turned off, a sweep takes little space and has its numbers and
     its table, and the distributions cannot be looked at afterwards. It changes `results.save_fields` in the document and nothing else.
   - **Points at once** is `--workers` of `simcase run`, up to the cores of the computer; the page starts with 1, one point after another. Each point takes its own
     memory. The first point is solved alone, and then only as many are started as the memory holds; the page says so when that is fewer than
     you chose.
4. **Solve all points.** The line above the table says which point and which physics is being solved. **Stop** ends the
   solve at once; the points already solved stay, and those being solved are dropped. **Solve the remaining
   points** then goes on with the others, in the same sweep, also after Studio was closed during it. What was solved is not solved again, a point that could not be
   solved for lack of memory is (choose fewer points at once), and the files are
   those of a sweep in one go. A sweep that another version of simcase solved does not go on: its points could differ.
5. **Results.** The table has the state, the time and one number of every point, and the graph draws that number against the value.
   Choose the number above the graph: the page offers those that change from point to point, and **Show every number**
   offers all of them, with the checks of the solve. **Show** opens a point: its warnings, its numbers, its log, its pictures (with
   `results.plots` true) and a ZIP of its files.
6. **Distribution**, in an opened point, draws one quantity of one physics: temperature, heat flux, electric potential, current density, Joule
   heating, displacement, stress, refractive index. **Previous point** and **Next point** go through the solved points with the same quantity,
   the same view and **the same colors**: their ends are the smallest and the largest value over all solved points. Turn that off to see the
   colors of one point alone. Of a 3D body the outer surface is drawn, as in the workspace.
7. **Download table (CSV)** gives the `sweep.csv` that `simcase run` writes. **Save document** gives the document with its
   sweep, for `simcase run` or for another day.

A point that cannot be solved shows why, with a cross on the axis of the graph, and the next point is solved. A value that a
physics refuses is named before anything is solved, with its place in the list.

## What is kept, and where

Every sweep stays on this computer in a folder of its own, so its results are there after a reload and after Studio was closed.

- **Where:** `openphysics/sweeps` in the cache folder of the user (`$XDG_CACHE_HOME` or `~/.cache`; `%LOCALAPPDATA%` on Windows), or the
  folder that `OPENPHYSICS_STUDIO_SWEEPS` names. In a sweep's folder, `document.json` is the document as it was solved and
  `result` is what `simcase run` would have written.
- **How many:** the newest four. A new sweep removes the oldest that is not being solved. **Download what you want to keep**, or press **Remove** to make room:
  with the distributions kept the arrays of every point are on the disk. The page says how much a sweep takes. On Windows a sweep of which
  another program has a file open is not removed, and the page says so; nothing of it is missing then.
- **A file open elsewhere:** on Windows a program that has `sweep.csv` open, such as a spreadsheet, keeps it from being brought up to
  date. The points are solved and saved all the same. If it is still open at the end, the sweep ends with a message that names it, and the
  whole table is in `sweep.csv.new` beside it.
- **Studio closed during a sweep:** the solve ends with it. The points solved until then are shown, and the page says why the sweep ended.
  It does not go on by itself: press **Solve the remaining points**.

## Limits

- At most 200 points, one sweep at a time. `simcase run` takes 1,000.
- The distribution of a 3D body is that of its outer surface: no cut, no values under the pointer, no deformed shape. Above 28,000 surface triangles (500,000 in
  2D) it is not drawn. A point's files have all of its arrays.
- The field of an optical mode is not drawn: its size and sign are arbitrary, so colors would not compare from point to point. The speed and the pressure of a
  fluid are not either.
- A quantity that is zero but for rounding (1e-11 K, say) is drawn with its rounding in full color: look at the ends of the scale.
- In the folder of a sweep that went on, the times and the `reused` lists differ from those of a sweep in one go, and the log of the first point after the break
  says that it solved what the others use again.
- A document with optical modes alone is swept on the classic page at `/`; a document with one physics of another kind has no sweep.

## Validation

Criteria fixed before the code (DS 2027-01-01, SM 2027-01-02), measured on Linux x86-64 with 4 cores and Chromium:
[`tests/simcase/test_studio_sweep_page.py`](../../../tests/simcase/test_studio_sweep_page.py),
[`test_studio_sweep_more.py`](../../../tests/simcase/test_studio_sweep_more.py),
[`test_multiphysics_sweep_resume.py`](../../../tests/simcase/test_multiphysics_sweep_resume.py),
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
| SM-1 the drawn values, every physics of the five documents | float32 of the stored value, byte for byte; on a 3D body those of its surface | the same |
| SM-2 from point to point | the same quantity, view and ends of the colors, those of all solved points | as stated |
| SM-3 without the distributions | only `results.save_fields` changes; no `fields.npz`; `sweep.csv` the same | as stated |
| SM-4 a sweep that was stopped, or whose server was killed, or with points ended out of order or refused, and went on | every file that of `simcase run` in one go but for the times and the `reused` lists; no point solved twice | the same, **but for the log of the first point after the break** where the value does not reach a physics |
| SM-5 nothing left, still running, another version, another document | refused with the reason, and no file changed | as stated |
| SM-6 two and three points at once | every file that of `simcase run` but for the times, `reused` and the logs | the same |
| SM-7 Stop and a killed server with workers | no process after 5 s, no half-written point | as stated; after a kill a half-written point is removed when the sweep goes on |
| SM-8 the next point's picture; 30 points | 1 s; no task over 200 ms | 0.1 s; 67 ms |
| SM-9 the keyboard alone, 390 px, both languages, a browser without 3D drawing | every step; nothing wider; no text left; said in words | as stated |
