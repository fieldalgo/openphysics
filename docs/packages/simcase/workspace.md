# Experimental model workspace

**English** | [한국어](../../locales/ko/pages/packages/simcase/workspace.md)

Run `openphysics` (installed with the `openphysics` distribution) or, with the
optional `simcase[studio]` dependencies, `simcase-studio --workspace` to open this
workspace directly in your browser.
For another port, use `simcase-studio --workspace --port 8770`; add `--no-browser`
to print the address without opening a browser. Studio solves with
[one BLAS thread](../../guide/execution-paths.md#blas-threads) unless you set a number.
You can also follow **Open experimental model workspace** from the classic home
page, or open `/workspace` on the same local server. The existing optical and heat editors
remain at `/`; **Open…** there hands a document of another type to this workspace. No separate proxy, JavaScript build, CDN or new dependency is needed.

New to the workspace? Start with the [quick start](workspace_quickstart.md). For build reviews and first-user checks, use the [acceptance checklist](workspace_acceptance.md).

## Workspace layout and visual foundations

The page tabs at the top, **Library**, **Model**, **Connections**, **Results** and **Compare**,
are a tab list: the shown page's tab is selected and is the one Tab stop, and Left, Right, Home and
End move to another tab and open its page. The page below them is the tab panel (`role=tabpanel`)
that every tab controls, named by the selected tab. The workbench has a command ribbon, a model builder and adjacent Settings panel
on the left, a large Graphics workspace on the right, and a Study/Messages dock
below. The ribbon groups Project, Edit, Model setup, Physics and Compute. **Geometry**,
**Materials**, **Mesh** and **Study** open the same settings as the model tree.
**Physics → Installed** opens [Installed physics](#installed-physics). Compute holds
the run command of the chosen application, **Run study** in every model (optical, steady heat,
Joule heating and multiphysics; the header names the model). The optical workflow strip shows the current step
without hiding the model. The dock shows the study sequence and Messages; after a
Joule heating run, Results adds its **Solver log** there.

The **File** menu at the left of the ribbon opens and saves files, and **Edit** holds **Reset
design**; the ribbon's **Open…** and **Save** buttons are shortcuts to **File › Open…** and
**File › Save** ([File menu and file kinds](#file-menu-and-file-kinds)). Save keeps the whole
session, including completed optical runs and comparisons, or a multiphysics model with its runs,
in every model (optical, heat, Joule heating and multiphysics); **File › Export › Model file…**
keeps the inputs only, and **File › Browser copy** holds the browser draft. **Workspace tools** in the bottom status bar contains connection,
recovery and Reset layout; **Installed physics** sits next to it. Both open above the
status bar, one at a time, on every page including Library; Escape closes the open
one. Below 1000 px the ribbon leaves out the Physics group, so its Compute commands stay in
view; Installed physics remains in the status bar. Heat and Joule heating
results remain in the current tab only.

Settings and Graphics scroll independently on wide screens. The default
Model builder/Settings widths are 240/320 px; saved widths are retained. Drag
either divider right to widen its panel, or focus it and use Left/Right;
Shift uses larger steps and Home/End reach the limits. At narrower widths,
the settings and tree appear above Graphics; on phones the panels stack.
Position and size inputs are paired to keep the core dimensions visible.

The local CSS uses light neutral surfaces, blue selection, system fonts and
compact square controls: 13 px base text, 13 px input labels, 18–20 px view
headings and 32 px numeric inputs. Small ribbon/status labels have separate
roles. Tokens live at the top of `workspace.css`. Focus outlines, a skip link,
textual statuses and native form controls are retained. The shell and line
icons are authored locally, with no new runtime dependency, font download or CDN.

**Connections** retains the one-way setup diagram with labeled ports and curved
wires. Selecting a node, port or physics tree item opens its settings. Heat-source
wires are rose, temperature wires amber and geometry updates use dashed purple
wires. Excluded interfaces lose their dependent wires, and wires follow the
ports when panels resize. Small screens scroll the graph horizontally.
Ports inspect settings; arbitrary wiring, field transfer and coupled execution
remain unavailable. Single-physics optical and heat studies retain their existing
solver contracts. For the Joule heating application the diagram shows its two
interfaces, Electric currents and Heat transfer, solved together by one study (the badge
names `joule.steady2d` or `joule.temperature2d`): a rose Joule heat → heat source wire,
and, when a used material has σ(T), an amber temperature → conductivity wire that
returns below the nodes. It has no interface checkboxes; the wires cannot be rewired.

## File menu and file kinds

The **File** menu, at the left of the ribbon, is a menu button: Enter, Space or Down opens it on its
first item, Up and Down move, Right opens a submenu (or the next menu), Left closes a submenu (or
opens the previous menu), Escape closes one level and returns focus, and Tab closes the menus. Its shortcuts are shown beside the items.

| Item | Shortcut | What it does |
|---|---|---|
| **Open…** | Ctrl+O (⌘O) | Opens a project file, a session file or a model file of any model. The ribbon's **Open…** (whose accessible name is its visible *Open…* since round 17; it was *Open*) and the Library's **Open file…** are the same. A bare JSON document (what `simcase run` reads) with one physics entry opens on the page that runs its type: the 3D model, Transient magnetics, Plates and shells, 2D physics, 3D frames (a document with its `geometry.frame` block) or Particles and rays. A session file saved by one of the four pages from Transient magnetics to 3D frames opens on it with its runs, as the page's own Open session opens it. Any other document opens in the multiphysics view, where Run is off and says so for a type this workspace does not run. |
| **Save** | Ctrl+S (⌘S) | Saves the [project file](#project-files): every model of the tab with its runs. After a Save As through the browser's save dialog it writes that file again without asking. Where Studio downloads instead, it downloads under the project file's name (the name chosen in Save As or Save, or the project file opened); a file this tab already downloaded asks first, **Download again**, **Save As…** or **Cancel** (round 25). With no project file it asks, as Save As does. The ribbon's **Save** is the same. |
| **Save As…** | Shift+Ctrl+S (⇧⌘S) | Saves the project file under a name you choose; it starts with the project file's name, else the project name's (`untitled-project.json` for an untitled project). |
| **Export › Model file…** | | Downloads the model file of the model shown (inputs only), named after the model, for example `optical-waveguide.json`. |
| **Export › Model with runs (session file)…** | | Saves the model shown with its runs to a session file, which older Studios open; it always asks for the name. |
| **Browser copy › Save browser draft**, **Restore browser draft** | | Keep or restore the optical inputs in this browser only. |
| **Edit › Reset design** | | Returns the model to its default design. |

What each kind of file holds:

| Kind | Holds | Named | Made by |
|---|---|---|---|
| Project file | Every model of the tab, each as its session file, in one file (version 1, version 2 with a [3D model](#3d-models-experimental), or version 3 with two to four 3D components; [Project files](#project-files)). | The name chosen in Save As, `untitled-project.json` suggested for an untitled project | **File › Save**, **Save As…** |
| Session file | One model's inputs with its completed runs, their names and pins and the comparison (optical: the lowest of versions 7 and 9 to 14 and 16 that holds what it has, for example 10 with an [open boundary](#open-boundary-in-the-optical-workspace), 13 with more than six runs, [14](#optical-session-files-version-14) with fields at single precision, [16](#optical-session-files-version-16) with run times); the inputs of steady heat and Joule heating; or a multiphysics model with its runs and without-heater results (version 8, [15](#session-files-of-multiphysics-models-version-15) with more than six runs, [17](#session-files-of-multiphysics-models-version-17) with compact maps). File › Open also reads optical version 6. | `<model>-session-YYYY-MM-DD-HHMM.json`, or the name chosen (a CAD model: its name in lowercase letters and digits, `cad-sketch` when none is left) | **File › Export › Model with runs (session file)…**, **Results › Export this run** |
| Model file | The model's inputs only: no runs and no computed results (optical, steady heat and Joule heating inputs, version 7 or 8, or 9 with an open boundary; or a multiphysics document). | After the model, for example `optical-waveguide.json`, `heat-conduction.json`, `joule-heating.json`, `heated-silicon-waveguide.json` | **File › Export › Model file…** |
| Browser draft | The optical inputs, in this browser only (not a file). | — | **File › Browser copy › Save browser draft** |
| Browser recovery | The newest sessions with completed runs, in this browser only (not a file). | — | Automatic ([notebook recovery](#automatic-notebook-recovery)) |

Transient magnetics, Plates and shells, 2D physics and 3D frames have pages of their own, whose documents are in no
project file. While such a page shows a document, **File › Save**, **Save As…** and **Export › Model with runs** write
that page's session file (as its own **Save session** does, without asking for a name), and **Export › Model file…**
writes its document. A value typed and not applied is applied first there too, as for saving and **Run**.
**Particles and rays** has no session file: there Save says so, and **Export › Model file…** writes the document.
The typed value stays while you look at another tab or the Library. Opening
another document on the same page, and reloading or closing the browser's tab, ask first when the page holds a typed value,
a change or a run that no file holds. Save writes a document with a refused value too, and then says that it does not run.

Session files and model files are byte for byte what Studio wrote before project files for the same
model and runs. Messages calls an inputs-only file a *model file*, one model with its runs a
*session file* and the file of the whole tab a *project file*; "project" on screen means only that
file.

**Where Save As saves.** Where the browser has a save dialog for web pages
(`showSaveFilePicker`, in a secure context: `http://127.0.0.1` and `http://localhost` qualify),
Save As opens it from your click or key press with the suggested name (the current file's, if
any) and one JSON file type, and writes the chosen file. It opens in the folder the browser last
used for Studio (the picker `id` `openphysics-project`), or in the current file's folder once a
file was chosen there (`startIn` is passed only then). Studio
keeps the file it wrote, so **Save** writes it again without a dialog until a file replaces the
project. Chromium replaces a kept file only when
the write is finished, so a Save whose write fails leaves it as it was: *Project not saved: …
could not be written (…); the file is unchanged.* A file just chosen in the dialog may already
have been created or emptied by the browser, so a failed first write says *…; the browser may
have left it empty.* Closing the dialog says *Save As cancelled; nothing was written.* (*Save
cancelled; …* when Save opened it), and Messages says *Saved to <name>* after a write. Elsewhere
(Firefox, Safari, a page that is not a secure context), or when the save dialog cannot be used (for
example a managed browser that refuses it), Studio asks for the **File name** in its own dialog:
ASCII letters, digits, spaces and `.`, `_`, `-`, `(`, `)` only (other characters are removed),
with `.json` added if missing. It notes
that your browser saves to its Downloads folder, or asks where if you set it to, and (opened by
Save As) *This browser cannot write to the file, so later saves download again under this name
and may add “ (1)”.* Chrome and Edge, where their save dialog works, write to the same file
instead and never show this dialog. A browser without the save dialog cannot overwrite a file: it keeps each save as a new
download. **Download**
hands the file to the browser: Messages then says *Session file <name> sent to your browser's
Downloads*. Opened by **Save**, the dialog also says that the browser may add “ (1)” when its
Downloads folder already has a file of that name. Studio cannot know that a download was kept.
Studio remembers the name as the project's file, as it does the name of a project file opened
with **File › Open…**: **Save** (and Ctrl+S) then downloads under it, and Save As starts with it.
A file opened or restored is downloaded by its first Save without a question. Once this tab has
downloaded the file, Save asks first (round 25, A2), since a download cannot replace it: *Download
design-a-ng.json again? This browser cannot replace the earlier file and may name the new one
design-a-ng (1).json.* with **Download again** (*Downloaded <name> again: … A download cannot
replace the earlier file, so your browser may add a number such as “ (1)” to its name.*; round 18:
it named *<name> (1).json* even when a (1) copy already existed), **Save As…** (the name dialog,
prefilled with the name) and **Cancel** (*Save cancelled; nothing was written.*). After **Download
again** the header says when, and under which name the browser may have kept it, until the next Save
As or Open (round 26, C3): *design-a-ng · design-a-ng.json · downloaded again 11:45 AM (your browser
may have named it design-a-ng (1).json)*, or *… · changed since downloaded again 11:45 AM (…) · …*
after a change. Since round 29 (L3) the number counts the Download again of that name in this tab:
the second says *(your browser may have named it design-a-ng (2).json)*, and so on; Save As or Open
starts the count again. The question before each Download again names the same number (*… may
name the new one design-a-ng (2).json.*). The first Save of a
project with no file keeps the name dialog, and the browser's save dialog (Chrome, Edge) is
unchanged. On every project save the name dialog also says what the file
will hold, each model with its runs: *The file will hold Optical waveguide (2 runs) and Heated
silicon waveguide (1 run).* (round 18; a heat or Joule heating model reads *(no runs)*). When the project's models changed since that file
was written or opened (a model added, such as the heated model after the optical one was saved),
**Save** opens the Save As name dialog instead, prefilled with that name and saying why: *This
project now holds Optical waveguide and Heated silicon waveguide; study.json holds Optical
waveguide. Save under this name or another.* (round 17). A file kept from the save picker is
written as before. A file that replaces the project drops it, as it
drops a file kept from the save dialog; switching models and **Reset design** keep it, since the
project is the same. **Export › Model with runs (session file)…** keeps the same rules for each
model's own session file name (the session file opened, or the name chosen there), and always asks.
**Export › Model file…** always downloads.

Browser support for the save dialog (`window.showSaveFilePicker`), checked on 2026-11-23 in
[MDN browser-compat-data](https://github.com/mdn/browser-compat-data) 8.1.10 (data of 2026-11-19;
[MDN page](https://developer.mozilla.org/en-US/docs/Web/API/Window/showSaveFilePicker)) and the
[Chrome File System Access documentation](https://developer.chrome.com/docs/capabilities/web-apis/file-system-access):

| Browser | Save dialog (`showSaveFilePicker`) | Studio's Save As |
|---|---|---|
| Chrome, Edge (desktop) | Yes, since 86 | The browser's save dialog; Save writes the same file again |
| Opera (desktop) | Yes, since 72 | The browser's save dialog |
| Chrome for Android | Yes, since 132 | The browser's save dialog |
| Firefox (desktop and Android) | No | Studio's name dialog, then a download |
| Safari (macOS and iOS) | No | Studio's name dialog, then a download |

Automated or headless browsers (`navigator.webdriver`) cannot show the save dialog; Studio downloads
the file under the name you give. The API is marked experimental in the data. The real dialog of desktop Chrome is not driven by the
automated checks: they replace `showSaveFilePicker` at its boundary (see the
[development guide](../../development.md)).

## Project files

A **project file** holds every model of a Studio tab, so one file brings back the optical waveguide
and the heated silicon waveguide with their runs. **File › Save** and **Save As…** write it, and
**File › Open…** reads it. A project holds the workspace model (the optical, steady heat or Joule
heating inputs, with the optical runs) once one of its cards was chosen or a workspace file opened,
and the multiphysics model once one was opened, and the [3D model](#3d-models-experimental) once its
card was chosen or its session file opened.

**The project in the tab.** The title bar names the project and its file in the words of the
indicator:

- *Heater study · heater-study.json · saved 13:15* after the browser's save dialog wrote it;
- *Heater study · heater-study.json · downloaded 13:15* after a download, with *Your browser may
  have added “ (1)” to the file name.* as its title text;
- *Heater study · heater-study.json · opened* after File › Open;
- *Heater study · heater-study.json · changed since saved 13:15 · kept for recovery in this browser*
  once a model changed;
- *Untitled project · not saved to a file · kept for recovery in this browser* before the first save.
- *Untitled project · changed since run-a.json, not saved · kept for recovery in this browser* once a
  project made by File › Open of a session or model file (`run-a.json`) has changed (round 24, B2: it
  read *not saved to a file* beside the status bar's *Changed since session
  file run-a.json*). Just opened, it still reads *not saved to a file*; a nameless recovered record of a
  copy reads the same once changed. Only a project that never had any file keeps *not saved to a file*
  after a change.

"Changed" counts the inputs, study settings, runs, names, pins and comparisons of every model and
the project name; a page, the view or the selected run is not a change. The footer keeps the
indicator of the model shown, as before. The Library is headed by the same line, in its title row, and
the **Project name** field with **Rename** sits at the right of its **Open file…** row (one row, so
the cards and their restore offers stay in the first screen): 1 to 80 characters, no control characters, trimmed; an empty name is
refused by name and the field shows the name kept. A rename is written on the next File › Save. An
untitled project takes the chosen file's name without `.json` when it is first saved (`design-a-ng.json`
names it *design-a-ng*). A name that came from a file name follows the file: Save As to
`design-b.json` names the project *design-b*, and the header and the Open notice use that name. A
name set with **Rename** stays when Save As uses another file name. Opening a project file whose
name is its file name without `.json` counts as a name from a file; any other name as a name set
with Rename. The file format (`name`) is unchanged.

**Switching models.** Choosing another card keeps every model in the tab: the card of a model in the
project but not shown reads *In this project · N runs*, and choosing it shows that model as it was
left, with its runs and its own Undo. The cards of the pages of their own (Transient magnetics, Plates and shells,
2D physics, 3D frames) do the same: chosen again, a page that holds a document shows it as it was left ("2D physics
shown as it was left. Nothing was computed."); only a page without one opens its first example. Nothing is asked. The leave question guards only a file that
replaces the project: *Replace Heater study? Optical waveguide (2 runs) and Heated silicon waveguide
(1 run) have runs in no file. Save project first to keep them.*, with **Cancel**, **Save project,
then open** and **Open without saving**.

**What is shown is what is used.** This is the one rule for a value typed and not applied, on 2D physics, Plates
and shells, Transient magnetics and the fields of 3D frames. On these pages a value is written into the document by
its form's **Apply** (or Enter in its field).
- **Run, Save session and Save document** (the export of the document) first apply every value typed and not
  applied, each through its own form's Apply. That covers the settings shown and every row of the tree left with typed
  text. Messages says so (*Applied first: …*), and the final message keeps it (*Run 2 complete … Applied first: …*).
- **A refused value stops the action.** It names the field, shows its row, and leaves the text in it: *Not run: …
  holds a value that is not applied and is refused: …*, or *Not saved: … Nothing was written.*
- **Changing the row keeps the text.** Text typed on one row and left for another is kept, marked on that row of the
  tree (✎, *typed, not applied*), and put back when the row is shown again, also where a units menu has written the
  value in another unit meanwhile. The text is kept per form, so a form shown on several rows (a laminate's plies on
  Section and on each Ply row) shows the newest text on each of them. The next Run, Save or Export applies it. Once applied, the text is the value: the
  mark goes, and an Undo afterwards is not taken back by the next Run.
- **A redraw keeps the text** (a run ending, a check answering), as long as its field still holds the value it held.
  The field being typed in keeps the focus and the caret.
- **An "Add" form is not a value of the model** (a point force, an acoustic condition on a boundary, a frame's node
  or member). Run, Save and Export do not add it, and a half-filled one stops nothing.
- Each ply of a laminate is a form of its own, with its Apply. A ply's typed text is applied before a ply is moved,
  added or removed, so the text stays with its ply.
- A units menu writes as it changes; what it shows is never typed text.
- On 2D physics, opening another model over text typed and not applied asks first, as over edits or runs.

Opening another document writes nothing; it asks first when it would replace edits or runs (below). The 3D model page names such
text instead of applying it (next paragraph). The app's own
Save of the project does not hold these pages, except 3D frames, whose Save is its Save session. Before this rule,
Run used the old value and the page said *Run 1 matches the model*. On 2D physics and 3D frames, another example, problem type, document or session over a
model edited since it opened, or one with runs, asks first: *Opening another model replaces …. Open it?*; Cancel keeps it.
After OK, the page keeps the model it replaced, with its document and runs, and offers **Bring back <title>**. That
puts it back as it was: still counted as edited, its runs under their numbers. The model shown is asked about and kept
in turn. Only the model last replaced is kept, and an edit of the model shown drops it.
`tools/studio_browser/replace_undo_browser.mjs` checks this on both pages (its three rows failed before the change).

**On the 3D model page** most fields are written as they are left. The ones with a button of their own are not: the study
times, the source time window, the body force, the initial velocity and displacement, the material axes and their turn, and
the temperatures and stored times of a moisture model. While text in one of them is not applied, **Run**, **Save**, **Save As**
and Export write and run nothing, open that form and name it: *Study times holds text that is not applied. Press the button
beside it to apply it, or put the value back, then try again.* The text stays when another row of the tree or another model is
opened, and its row is marked (✎). A file or a reload that would take it away asks first. A half-filled "Add" form stops
nothing here either, and is not kept when its row is left.

**Cancel at once.** On 2D physics a **Cancel** pressed before the server has answered **Run** is kept: the run is
cancelled as soon as it starts and keeps no record (*Run cancelled; no result was kept.*). Before, that press was
dropped and the run completed.

**Edits.** The question also comes when a file would take away edits that no file holds (*In no file: Steady heat conduction
(edits) and Heated slab (1 run and edits). …*). It names only the models the file replaces:

| File opened | Replaces |
|---|---|
| a project file | the optical, heat or Joule heating model, the multiphysics model and the 3D model |
| a multiphysics model, or an optical, heat or Joule heating model file | the first two of these, not the 3D model |
| a 3D model | the 3D model |
| a document of a page of its own | the document of that page, which asks for itself; for particles and rays, a finished run |

A model that is saved, or as it was opened, is replaced without a question. Heat and Joule heating results go into no file, and
the question says so. While a value is typed in a form of the CAD feature list and not applied, Save writes nothing and
names the value; the 3D model's forms with a button of their own do the same. When *Save project, then open* cannot save, or its
save is cancelled, the other file is not opened.

**After a reload** the edits and runs of 2D magnetics, plates and shells, 2D physics and 3D frames that no file held come back from the
Library, under *Kept in this browser*. Studio keeps one record for each page, and one earlier record when another tab, or
the page before a reload, wrote it. A record holds up to 16 MiB; over that, the document with its newest runs
that fit, and Messages says how many. It goes once a file holds its content. Values typed and not applied, and the runs of particles and rays, are not kept.

**Save.** Each model's session is written by its own writer, so it is the session file Studio writes
for that model. The 16 MiB question of a session file is asked for each model and names it (for
example *Heated silicon waveguide: Session is 22 MB; the limit is 16 MiB. Keep the maps…*). The whole
file is at most 64 MiB; a save over it is refused and names the models to export, for example *The
project is 71 MB, over the 64 MiB limit. Export Heated silicon waveguide (22 MB) to its own file, or
remove runs.* (Two models of at most 16 MiB each cannot reach it today.) One notice names every model:
*Saved Heater study to heater-study.json: Optical waveguide (2 runs, the comparison) and Heated
silicon waveguide (1 run, the without-heater result).*, or *Project file heater-study.json sent to
your browser's Downloads: …*, then any runs left without fields or maps. Only **Export › Model with
runs (session file)…** says that the other model's runs are not in its file.

**Open.** File › Open reads a project file only after every check has passed, before anything in the
tab changes; one failure refuses the whole file with *Project not opened: <reason> The current project
is unchanged.*, and the workspace, its runs and Undo stay as they were. The checks, in order:

1. the size, at most 64 MiB, before the text is parsed; valid JSON, a leading byte order mark removed;
2. the envelope: `format`, `version` 1, 2 or 3 (a newer one is refused by name: *This project file is
   version 4, newer than this Studio reads (version 3). Open it in a newer Studio.*), no unknown key,
   the types, 1 to 8 models with unique ids, at most one workspace model, 3D models (kind `model3d`)
   only in version 2 (at most one: *A project file holds at most one model3d model.*) and version 3
   (at most four: *A project file holds at most 4 model3d models.*), and `active` naming one of them;
3. for each model, its kind against its session's version, then the session's text rebuilt from the
   file and its size and SHA-256 compared with the entry's (*Heated silicon waveguide changed after it
   was saved (its check value does not match).*), then the session read as a session file is, every
   message after the model's title;
4. the server's check of each multiphysics model, as Open session does; without the server nothing opens.

Results read from a project are marked as from a file (*Loaded from file, not recomputed. Results match
the file's checksum.*), and opening never starts a run. A session file or a model file opened with File ›
Open opens as before and becomes an untitled project holding that one model; Save then asks for a name
and never writes a project file over the session file's name. A restore from this browser of one
model's record (a button of the Library's **Continue where you left off**, or Workspace tools)
replaces that one model inside the project. When
the restored record was the same as the project file it was saved to (its line reads *same as
…json, saved …*), the project names that file and its name again: the header reads *untitled-project ·
untitled-project.json · saved 2:24 PM* and File › Save writes or suggests that file. With another
model of the tab beside it, the header reads *changed since*. Since round 19 a record changed since
the project file it was saved to brings back the name and file too: *y3-saved · y3-saved.json ·
changed since saved 06:15 AM · kept for recovery in this browser*. Since [session version 12](#optical-session-files-version-12) a record also keeps the
project's name (`project`), so a record of a file that was opened, not saved, brings the name back
with no project file: *both-models · recovered from this browser · changed since both-models.json,
not saved · kept for recovery in this browser* (round 23, E5; *· as opened from both-models.json ·*
while the record still matched it, *· not saved to a file ·* for a record of no file), and File › Save suggests `both-models.json` and asks. An older record holds the file's name
but not the project's, so no name is guessed: the header names the source, *Untitled project ·
recovered from a copy of both-models.json · not saved to a file · kept for recovery in this
browser*, as the status bar does (*Recovered from this browser (opened from both-models.json;
changed since)*). A File › Save of the project relinks
the browser recovery record of every model it wrote, shown or not, so each card names the newest
project file.

**The file.** One compact JSON object, its keys in this order:

```json
{"format":"openphysics-studio-project","version":1,"name":"Heater study","savedAt":"2026-11-23T13:15:00.000Z","studio":"0.0.2","active":"m2","models":[
 {"id":"m1","kind":"workspace","title":"Optical waveguide","card":"optical","bytes":7422,"digest":"sha256:…","session":{…}},
 {"id":"m2","kind":"multiphysics","title":"Heated silicon waveguide","card":"heated-waveguide","bytes":396949,"digest":"sha256:…","session":{…}}]}
```

(shown on several lines here; the file has none). `name` is the project's name (1 to 80 characters,
not the file name). `savedAt` and `studio` are for display only. `active` is the id of the model shown
on open. Each model has an `id` (`m` and 1 to 3 digits, kept across saves), a `kind` (`workspace`:
an optical session of version 6, 7, 9 to 14 or 16, the versions the session reader reads; `multiphysics`: a
session of version 8, 15 or 17, one per tab in this Studio, up to 7 in a version 1 file), a `title` and a
`card` (`optical`, `heat`, `joule`, `heated-waveguide` or `null`) for display, and its `session`,
unchanged: written alone by its writer it is byte for byte the session file Studio writes (version 7
through `JSON.stringify`, versions 8 and 9 with negative zero kept as `-0.0`). `bytes` and `digest`
are the UTF-8 length and `sha256:` of that text. They detect a damaged or edited file; they do not
authenticate it, as the per-run digests inside versions 8 and 9 do not. Each model is at most 16 MiB,
so every model still exports as a session file older Studios open. **Version 2** (decision F1) is
version 1 plus the kind `model3d` (card `layer-stack-3d`), whose session is the
[3D model's session file](#3d-models-experimental). Studio writes version 2 only for a project that
holds a 3D model; a project without one is written as version 1, byte for byte as before, and version
1 files are read as before (a `model3d` entry in a version 1 file is *of an unknown kind*).
**Version 3** (several 3D components, approved 2026-11-29) is version 2 with up to four `model3d`
entries and no new key: component N is the N-th `model3d` entry in `models`, in the order Studio
writes them, and each entry's session is that component's own 3D session file with its runs (at most
10), byte for byte what **Export › Model with runs** writes for it. Studio writes the lowest version
that holds the project: no 3D component version 1, one version 2, two to four version 3, so version
1 and 2 files are byte for byte as before; a fifth is refused before anything is written (*A project
holds at most 4 3D components; remove one first.*). Version 3 is a format addition, written only for
two to four 3D components: a Studio from before it refuses such a file by name (*This project file is
version 3, newer than this Studio reads (version 2). Open it in a newer Studio.*), and the two read
each other's version 1 and 2 files. A version 3 file with one `model3d` entry is
read and opened as one 3D model. Until the tree shows several components, Studio refuses to open a
project of two to four of them before the tab changes: *Project not opened: This project holds 2 3D
components; this Studio shows one 3D component per tab. The current project is unchanged.* A model's
kind must match its session: *Via in a layer stack (3D heat) is a model3d model, but its session is of
version 9 (an optical session).* Not in version 1: comparisons
across models, heat and Joule heating results (their inputs are in the workspace model), undo
history, the provider list, failed or stopped runs. Browser recovery keeps its records per model, as
before; it does not restore a whole project.

**Older Studios.** A project file needs this Studio or a newer one. An older Studio refuses it with its
own message (*Session open failed: Unsupported session format or run count. …*) and keeps its
workspace. **File › Export › Model with runs (session file)…** writes a file older Studios open.

**Checks.** `tests/simcase/studio_project_file.cjs` checks the format: a save, open and save again
byte-identical with −0.0, a subnormal, 1e308 and integers above 2^31 (V-P1); each entry's size and
SHA-256 equal to node:crypto's, and to Python's hashlib in `tests/simcase/test_studio_project_file.py`
(V-P2); each reading check refused by its message (V-P3); and the 16 and 64 MiB limits at ±1 byte,
the 64 MiB one before parsing (V-P6). `tools/studio_browser/studio_project_browser.mjs` runs the
browser steps at 1440 × 900 and 390 × 844 by role and accessible name: the two models run, the project
named *Heater study* and saved under its suggested name `heater-study.json`, the server restarted and a new browser profile, File › Open, and both models read
back the same values with no run started (V-P7, V-P13); Save again under the remembered name (V-P11);
the save dialog stubbed at `window.showSaveFilePicker` (V-P10); three damaged files refused with the
tab unchanged (V-P3). With `--old-python`, it also opens the file in an older Studio (V-P9).

## Warnings of a run

A run can finish and still carry a warning: a value outside its usual range, a shape in the wrong scale, a flow above the laminar
limit. Steady heat, Joule heating, 3D models, 2D magnetics, Plates and shells, 3D frames, 2D physics and Particles and rays show **every** warning of the document and
of its run above the result. The classic page at `/`, the optical results and the results of the 2D heat → optical modes model do not yet; a [3D chain](#the-3d-chain-electric-conduction--heat--thermal-stress) result shows the warnings of each physics on its result page and in its settings, and their count on the first screen of the result. Each line gives the code, the place in the document and the sentence. A warning that the document
accepts (`accept`) stays in the list with its reason, without the sentence on how to accept it. Without a warning nothing is shown.
On 2D physics the list also holds what the page adds itself, after the document's: on acoustics a power balance that does not close and the
engine's own warnings, and on acoustics, electrochemistry and contact the notes (I codes), such as a default boundary. The count in
*Run 1 ended with 2 warning(s)* leaves the notes out.

A frame can get two of them: a material value or the gravity outside its usual range (`W-MAGNITUDE`), and a node coordinate
that moved onto the picometre grid (`W-PM-ROUNDING`).

A value written `{"value": …, "accept": {…}}` is shown and edited as the value alone on the pages of 3D models, 3D frames, 2D physics,
Transient magnetics, Plates and shells and the multiphysics model. The document that is checked, run and saved keeps the reason while the value is
the accepted one: another value loses it, and the old value brings it back. In a list, such as the plies of a plate, the reason goes with
its item when items are moved or removed; when it cannot be told which item it belongs to, it is dropped and the page says so.

The detailed sentence is English. When the workspace's language is Korean (`?lang=ko` in the address, or the choice made on the CAD
page), the heading and a short Korean sentence for the code come first.

The runs of 3D models, magnetics, plates and shells, 3D frames and 2D physics keep their warnings in `warnings` of the record, so a session file has them
too; a particle or ray run has them there but is not saved. A run without a warning has no such key.

When a run on Plates and shells or Transient magnetics fails, the result of the run before it stays on the page. A line above it says so and names that run.

Checks: `tests/simcase/test_studio_run_warnings.py` and `studio_run_warnings.cjs`.

## Dimensioned CAD documents

Choose **Blank CAD sketch** in the 3D model library. Click two opposite corners on the XY grid. The first corner stays fixed and picks snap to 1 mm. Press Esc after the first click to start again. The closed profile shows its solved area and degrees of freedom. Enter exact width and height in the inspector and choose **Apply dimensions** to adjust the outline. Enter a positive **Extrusion depth** and choose **Extrude solid**. The **Dimensioned sketch** example also remains available.

For a 20 × 10 mm rectangle, enter 5 mm for the extrusion. The result has six faces and a volume of 1,000 mm³. Change only the width to 25 mm and apply to obtain 1,250 mm³. Use **Undo** and **Redo** to step through drawing, extrusion and dimension edits. **File → Save As** saves the completed commands at any stage. **File → Open** rebuilds the sketch or solid and restores its editable dimensions.

The 3D session contains a CAD document with `format: "openphysics-cad"`, version 1, model name, `unit` (`mm` or `m`) and ordered commands. A single `sketch` on XY owns points, lines and a fixed first corner (or coincidence with the origin), horizontal, vertical and driving length constraints. IDs are unique in the document. `set_dimension` references a length constraint by ID. `extrude` names its feature, source sketch and output body and carries a positive depth in document units. Replay evaluates the final driving values, solves one fully constrained closed outline, then extrudes along +Z. The file stores the construction commands. The server supplies the display mesh and mass properties on each open. Invalid dimensions and open profiles leave the last valid model available. Existing simulation projects use their existing reader and analysis path.

The planned version 4 of this document, with stable IDs, units, workplanes, multi-face conditions and the rule for following faces through topology changes, is specified in the [CAD document version 4 contract](cad_document_v4.md). Studio reads versions 1–17 and saves version 17 (below). It upgrades a version 1–3 file in memory: dimension edits are folded into their constraints, every command and condition gets an ID, and each fixed or pending temperature becomes one condition. A file of a newer version is refused with `CAD_VERSION_NEWER`, and the active project is kept. **File › Open…** also opens a bare CAD document (a `.json` file whose `format` is `openphysics-cad`) as a 3D model with no runs: it is read and replayed as a session's document is, with the same refusals. Under **Outline vertices**, choose a side, then **Add vertex at midpoint** to divide it into two sides without changing the shape, or **Remove end vertex** to delete the corner at the side's end and join its two sides. If the side has a driving length such as **Width**, that dimension stays with the first segment, from the side's start to the new vertex, and takes that segment's length; the new segment gets its own length. Conditions on the changed sides ask for a choice, as after a split or merge. Choose **Length unit** to rewrite every stored length in `mm`, `cm`, `m` or `in` without moving the geometry; the change is one **Undo** step. Version 5, with sketches on any plane or face, circles and arcs, revolve, hole and boolean features and a feature tree, is specified in the [CAD document version 5 contract](cad_document_v5.md). Studio and the worker read and validate version 5 and upgrade versions 1–4 to it: each sketch gains empty `arcs` and `circles`, and each extrusion `"operation": "new"` and `"flip": false`. The worker solves version 5 sketches on any built-in or explicit plane ([below](#sketches-and-sketch-planes)) and builds extrusions, revolves, holes and booleans on one or several bodies ([Features, bodies and face sources](#features-bodies-and-face-sources)). Version 6 adds materials, interfaces between touching bodies, convection, heat flux and local mesh size conditions, and meshing and steady heat on every model; it is specified in the [CAD document version 6 contract](cad_document_v6.md). Studio and the worker read and validate version 6 and upgrade versions 1–5 to it: empty `materials`, `bodies` and `interfaces` lists are added after the commands, and nothing else changes. Version 7, specified in the [CAD document version 7 contract](cad_document_v7.md), adds STEP files kept in the document, imports, fillets, chamfers and face edits; Studio and the worker read, validate and save it and upgrade versions 1–6 to it: an empty `files` list is added after `next_id`, and nothing else changes. Version 8, specified in the [CAD document version 8 contract](cad_document_v8.md), adds shells with open faces, linear, circular and mirror patterns of features, and drafts about a neutral plane on any body; Studio and the worker read, validate and save it and upgrade versions 1–7 to it: only the version changes. The worker builds shells, patterns and drafts (stage 5b). Version 9, specified in the [CAD document version 9 contract](cad_document_v9.md), adds sweeps along a path of lines and arcs or a helix and lofts through two or more closed sections; Studio and the worker read, validate and save it and upgrade versions 1–8 to it: only the version changes. The worker builds sweeps and lofts (stage 5c). Version 10, specified in the [CAD document version 10 contract](cad_document_v10.md), adds transient heat, steady electric conduction and Joule heating as studies kept in the document, with electric conditions on faces; Studio and the worker read, validate and save it and upgrade versions 1–9 to it: the version changes and an empty `studies` list is appended. The study solves are being built (stage 6a). Version 11, specified in the [CAD document version 11 contract](cad_document_v11.md), adds linear elastic structural and thermo-structural studies, elastic material properties and structural supports and loads on faces; Studio and the worker read, validate and save it and upgrade versions 1–10 to it: only the version changes. The structural solves are being built (stage 6b). Version 12, specified in the [CAD document version 12 contract](cad_document_v12.md), adds sweeps that run one study over several values of one parameter, comparison of runs and exports; Studio and the worker read, validate and save it and upgrade versions 1–11 to it: only the version changes. The sweep runs, comparisons and exports are being built (stage 6c). Version 13, specified in the [CAD document version 13 contract](cad_document_v13.md), adds assemblies of part instances; a version 13 file without `kind` is a part document, and Studio and the worker read, validate and save it and upgrade versions 1–12 to it: only the version changes. They also read and check an assembly alike, with the same refusal, pointer and parameters; Studio edits an assembly with the operations of the contract's section 8 and solves its constraints there; an assembly is meshed and run like a part, and its results name each body by its instance ([Assemblies](#assemblies-version-13)). Version 14 (stage 7b, temperature-dependent materials and coupled solves) is read and saved by Studio and the worker, and versions 1–13 upgrade to it by their version only. Both read and check its temperature tables (electrical conductivity, Young's modulus and thermal expansion against kelvin) and a study's `coupling` alike, with the same refusal and pointer. Version 15 (stage 7d, a mesh per study and field transfer between meshes) is read and saved by Studio and the worker, and versions 1–14 upgrade to it by their version only. Both read and check a study's mesh settings (`mesh`, a Joule study's `electric_mesh`, a thermo-structural study's `heat_mesh` when it names no heat study) alike, with the same refusal and pointer; meshing with them and the transfers between meshes are being built. Studio's editing operations set such a property to a table and back and add, change or clear a study's `coupling`, and Studio reads the coupled run records `cad-joule-v3` and `cad-structural-v3`; the coupled solves are being built. [Temperature-dependent materials and coupled studies](cad_coupled_studies.md) explains tables, coupling and relaxation.

Click a solid face in the graphics view or in the face list to select it. Shift-, Ctrl- or Cmd-click adds a face to the selection or removes it. A face of an imported file is named by its STEP or IGES entity number and the kind of its surface, for example *Face 297 · plane* or *Face 12 · cylinder* (also cone, sphere, torus or B-spline surface; nothing for other surfaces). A plane or cylinder also says where it is, in the document's unit: a plane square to an axis by its position (*Face 345 · plane at x = −400 mm*), another plane by its normal (*plane, normal (0.707, 0, 0.707)*), a cylinder by its diameter and axis (*Face 302 · cylinder ⌀40 mm, along z*); faces with the same words are told apart by their numbers. Studio asks the worker for this geometry (version 16 section 10) only for a model that imports a body. Only the words show the kind: the face's reference stays `body3/import2/face/297`. Use **View direction** to reach the underside. Conditions on the selection are applied in **Conditions on selected faces** ([version 6](#materials-interfaces-and-conditions-version-6)): keep the kind **fixed temperature**, enter a temperature from 1 to 2,000 K and choose **Apply to selected faces**. All selected faces get that temperature as one condition. Selecting exactly the faces of a condition edits its value; adding faces without a condition extends it. A selection that holds only some faces of a condition, or faces of two conditions, is refused with `CAD_CONDITION_OVERLAP`, because a face holds at most one thermal condition. One condition takes at most 128 faces: with more selected, Apply changes nothing and says so, with the number selected; a condition given per area (a temperature, a convection, a flux, a pressure, a support) is applied in parts with the same values, and a force, a total over its faces, needs fewer faces, since each part would carry the whole force. Any other list of the model over its limit (64 edges in a fillet or chamfer, 128 faces in a face edit, draft or shell, 130 conditions, 128 materials or touching-body settings) is refused with the number it would have and the limit; over 130 conditions the message also names conditions of the same kind and values, which could be one, never forces: a force is the total over its faces, and two joined would carry one total. Over 64 edges, a fillet's or chamfer's message adds to split it into fillets of up to 64 edges with the edges that meet at a corner in the same one: on NIST CTC-01, two fillets of 40 edges split anyhow were refused at the second, where it met edges the first had changed, and two that kept such edges together replayed; on CTC-05 and FTC-06, where many rounds meet, splits were still refused or ran past the rebuild's time, so the message says that rounding such a part in its own CAD program may be surer. **Remove selected faces from thermal conditions**, **Delete condition**, **Undo** and **Redo** edit the conditions, and **Select its faces** selects a condition's faces. For a plate extruded along +Z, select the start face from −Z and the end face from +Z.

A CAD document carrying fixed temperatures uses version 2. Each entry in `fixed_temperatures` stores a logical face reference and its `kelvin` value. The reference is also the analysis boundary name. It includes body, feature and sketch IDs followed by `start`, `end` or `side/<line-id>`. The replay response exposes the resolved assignments in the thermal model’s named `prescribed_temperature` format. Each replay rebuilds the mapping from SolidCore extrusion history to the current display triangles. Only a unique reference can carry a condition. Opening a version 2 file with an unresolved or duplicate assignment reports an error and keeps the active project. Geometry-only version 1 files still open.

`pip install "openphysics[cad]"` installs the native worker as a wheel of the same release (Linux x86_64 and aarch64, macOS arm64 and x86_64, Windows x86_64). To build it instead, check out SolidCraft v0.55.0 at `021f71592a29056834e713a49926b41980b15825`, install the Rust 1.99.1 toolchain and run `python tools/studio_cad/build.py <checkout> <output-executable>` in the OpenPhysics source tree. Set `OPENPHYSICS_CAD_WORKER` to the resulting executable when starting Studio, or put it on PATH as `openphysics-cad-worker`. Studio looks for the worker in this order: `OPENPHYSICS_CAD_WORKER`, then the executable of an installed `openphysics-cad-worker` wheel, then `openphysics-cad-worker` on PATH. Studio can say which of these it would use and the versions involved ([CAD support](cad_support.md#which-worker-studio-runs)). `python tools/studio_cad/build_wheel.py <checkout> <output-directory>` packs the same executable with its notices into such a wheel for the building platform (with `--strip`, its debug information removed; on Windows it is kept in a .pdb beside the executable); the wheel is not published yet. `python tools/studio_cad/build.py <checkout> <output-executable> --test` builds the worker's unit tests (its `#[cfg(test)]` modules) instead, as a Rust test executable to run directly. The build also writes the executable's third-party notices beside it (`<output-executable>.notices.txt`, the same text as `openphysics-cad-worker --notices` and [`tools/studio_cad/THIRD_PARTY_NOTICES`](../../../tools/studio_cad/THIRD_PARTY_NOTICES)); keep them with any copy of the executable ([source-built executable](../../third-party.md#source-built-executable)). The worker reads JSON from stdin. Studio checks worker protocol 4 and the pinned kernel revision. Protocol 3 added `sources` to each face and `unresolved_sources` to the reply and gave kernel refusals stable codes ([CAD document version 4](cad_document_v4.md#worker-reply-protocol-3)). Protocol 4 replies with `bodies`, each with its `measure`, `face_table` and display `mesh`; each face also has its `surface` kind ([version 5, section 7](cad_document_v5.md#7-face-sources-and-references)). Volume meshing also requires meshloom and its compiled kernel. Without a worker, a CAD request is refused with `CAD_WORKER` `missing`, and Studio says what to install: the CAD worker of this release with `pip install "openphysics[cad]"`, or `OPENPHYSICS_CAD_WORKER` set to a worker built from these sources. A worker of another release is refused with `CAD_VERSION` `worker`, and Studio names both sides' protocol and kernel commit and the same remedy, instead of calling the document's version unsupported; a worker that answers but lacks the planar boundary adapter or the curved edges' points (`worker_feature`) is worded the same way.

Under **Volume mesh**, enter the target element size in millimetres and choose **Generate tetrahedra**. The mesh fills every body of the model, curved faces and faces with holes included (version 6 and later; the first version of this panel took one body whose faces were all planar, each bounded by one loop, and refused any other model with `CAD_MESH_UNSUPPORTED` and the reason `bodies`, `curved` or `inner_loop`). An unresolved condition is refused first (`CAD_UNRESOLVED`). A steady heat run refuses in the same order, and only then asks for a fixed temperature (`CAD_HEAT_ANCHOR`). The refusal leaves the model editable and savable. A face without a reference, such as a cap merged by a join, is meshed and solved as an insulated face under an internal tag that is never shown as a face name or saved. Click its boundary triangles to inspect the same named face and fixed temperature. **Show CAD solid** returns to the original view. After editing geometry, generate the mesh again. The server keeps its four most recently used CAD meshes. Geometry, boundary names, size and kernel or adapter versions determine reuse. Temperature edits can reuse the geometry. The target size and generated mesh belong to the current session view.

### The size chosen from the part

A new part's size field starts at 2 mm. When the first body arrives (an import, the first extrude, or a saved
document opened without a run), Studio sets the field to the diagonal of the box around the bodies / 20, to three
significant digits, in millimetres whatever the document's length unit, and says so beside the field, for example
"46.5 mm, chosen from the part's size (diagonal / 20); type your own to change it". The note goes once a value is typed.
A size typed before the first body, the size of a document's latest run when the document is opened (even 2 mm), and
bodies that arrive later leave the field as it is. Undoing back to no body lets the next first body choose again
while the field still holds the chosen value. The mesh form, **Count tetrahedra** and a study's run all read this one
field. Diagonal / 20 is a start, not a judgement of the part: a small part gets a finer mesh than 2 mm, and a large
thin plate gets a size larger than its thickness, which a bending result needs smaller; the count and the refusals say
when a size does not fit.

`POST /api/model3d/cad/mesh` takes `doc` and `h_mm`. The reply includes signed-volume statistics, the summed mesh area and CAD area of each boundary, and a `volume_mesh`. Its base64 little-endian arrays store absolute `nodes_m` (float64 XYZ in metres), zero-based `tetrahedra` (uint32 quadruples), `regions` (uint32 indices into `region_names`), and outward `boundary_faces` (uint32 triples keyed by CAD face name). Every exterior triangle must belong to exactly one face. Each tetrahedron must have positive volume. Total volume and the area of each named boundary must agree with the CAD kernel within relative tolerance 10⁻⁶.

### Sketches and sketch planes

A version 5 sketch lies on a built-in plane, on an explicit workplane, or on a workplane attached to a planar face of the model with an offset along the face's outward normal. The built-in planes are right-handed: `XY` (sketch x → +X, y → +Y, normal +Z), `YZ` (x → +Y, y → +Z, normal +X) and `ZX` (x → +Z, y → +X, normal +Y). An explicit workplane has an `origin` in the document unit, an `x_axis` and a `normal`, and its sketch y is normal × x. On `YZ`, a 20 × 10 mm rectangle extruded by 5 mm fills 0 ≤ x ≤ 5 mm, with its `start` face on the plane and its `end` face at x = 5 mm. On an explicit plane at z = 7.5 mm with normal −Z, it fills 2.5 ≤ z ≤ 7.5 mm, and sketch y runs toward −Y. A sketch on a face takes its frame from the feature that made the face, as section 4 of the [version 5 contract](cad_document_v5.md#4-workplanes) gives it, so it moves with the face when a dimension changes. The face is looked up in the model that the commands before the sketch have built. A face reference that does not resolve there is refused with `CAD_REF_UNRESOLVED` at the workplane's `on_face`, and a face that is not planar or whose kind has no frame (the side of an arc, a revolve side, a hole wall) with `CAD_PLANE_FACE`.

A sketch holds points, lines, arcs and circles. A curve marked `construction` takes part in the constraints but not in the profile. The constraints are `fixed`, `origin`, `coincident`, `point_on`, `midpoint`, `horizontal`, `vertical`, `parallel`, `perpendicular`, `equal`, `tangent` and `concentric`, and the dimensions `length`, `coordinate`, `distance`, `radius`, `diameter` and `angle` (in degrees). A `coordinate` is signed: it places a point at a given x or y in the plane's frame, including zero or a negative value. A `distance` to a line is measured perpendicular to it.

Each replay reports, under `sketches`, every sketch's `degrees_of_freedom`, the points and curves that are still `free`, and its `conflicting` and `redundant` constraints. The constraints are taken in their stored order. A constraint is conflicting when it cannot hold with the kept constraints before it, and redundant when those already imply it. Neither is kept, and the degrees of freedom count the kept constraints only. Take a 20 × 10 mm rectangle with its corner on the origin, its sides horizontal and vertical, and its bottom and right side dimensioned. A further length of 30 mm on its top side is the one conflicting constraint, and a length of 20 mm instead is the one redundant constraint. Either way the rectangle keeps zero degrees of freedom. Without the right side's length it has one degree of freedom, and the points and lines that the missing height would place are listed as free. A sketch that no feature uses may stay like that: it is solved from its stored points and the reply shows what is free. `points_mm` gives every solved point by its ID, in its plane's frame.

A feature uses a sketch whose curves form closed loops in which every curve end meets exactly one other curve end. Two ends meet when they name the same point or points joined by a kept `coincident` constraint. Otherwise the feature is refused with `CAD_SKETCH_OPEN`. The sketch must have zero degrees of freedom and no conflicting or redundant constraint (`CAD_SKETCH_CONSTRAINTS`, whose `params` carry the sketch's diagnostics), and its loops must neither cross nor touch (`CAD_SKETCH_PROFILE`). The refusals come in that order. A loop inside another loop is a hole in it, and a loop inside a hole is a new region. A 20 × 10 mm rectangle with a circle of diameter 4 mm inside it is one region of 200 − 4π mm². A sketch of points only serves a hole.

### Features, bodies and face sources

The commands of a version 5 document are its feature list, replayed in order. Each feature names in `body` the body it creates (operation `new`) or the existing body it changes. An **extrusion** sweeps every region of its sketch along the sketch normal by `depth`, or against it with `flip`; its `start` face stays on the sketch plane and its `end` face lies at the depth either way. With `join`, `cut` or `intersect` it is combined with its body. A **revolve** turns the profile about `axis`, which is `x`, `y` or a construction line of the sketch, counterclockwise about the axis direction (right-handed; clockwise with `flip`) by `angle` degrees. The profile must lie on one side of the axis and may touch it; otherwise the revolve is refused with `CAD_REVOLVE` (`params.reason` `axis` or `crosses`). A quarter revolve of a 5 × 8 mm rectangle at 10–15 mm from the `y` axis on `XY` ends at z = −12.5 mm. A full turn has no caps. A **hole** cuts one cylinder of `diameter` at each point of a sketch of points only, from the sketch plane against its normal, to a flat floor at `depth` or `"through"` the whole body; the plane may lie outside the body. A **boolean** unites, cuts or intersects `body` with its `tools`, which are consumed.

After the replay every body is one connected solid. A result that is empty, falls into pieces, or whose tool does not meet its body is refused with `CAD_BOOLEAN` (`CAD_HOLE` for a hole) and `params.reason` `empty`, `disconnected` or `apart`; a tool meets its body only where their volumes overlap, so a cut against a face of the body is `apart`, and a join that shares only an edge is `disconnected`. A refused feature leaves the last valid model in place.

The worker names every face from the kernel's exact face history, never from its position: each face carries the `sources` of the sketch curves, caps, hole walls and floors that made it, through later features. A face kept or trimmed by a later feature keeps its sources. A join or union merges coplanar faces that meet along an edge into one face that lists the sources of both, and a face split by a later feature gives each piece the same source. A face has a reference only when it has exactly one source that no other face carries, so merged faces and split pieces have no reference and cannot take a condition. Each sketch curve sweeps one face: an extruded circle has one cylindrical side, named `…/side/<circle>`. Hole faces are `<body>/<hole>/<sketch>/wall/<point>` and `…/floor/<point>`. When a feature moves a face to another body, its condition follows it; when a face is split or merged, the condition becomes unresolved (`split` or `merge`) without candidates; when a feature is deleted or its `operation` changes, the conditions on its faces become unresolved (`deleted`).

### Dragging a CAD face and reselecting temperature boundaries

Enable **Push/pull face** in the CAD view. Drag the extrusion end face to change its depth in 0.1 mm steps. The wire outline previews the change. Release the mouse to apply one edit or press Esc to cancel. On a rectangle with one anchored corner and driving width and height, drag a side opposite the anchor to change its dimension. The start face stays on the sketch plane. To compare heat rates, run the current model after the drag, choose **Undo** once, and run again.

To divide a straight side, select it and choose **Split side at midpoint**. Select either half and choose **Merge the two side halves** to restore the original side. A condition follows a face with a unique successor. Merging the two halves keeps the condition on the merged side only when one condition held both halves. Otherwise each affected condition gets an unresolved item (**Face split**, **Faces merged** or **Face removed**) with its candidate faces. Select faces and choose **Use selected faces**, or choose **Use all candidates**; Studio never applies the candidates by itself. **Delete condition** is always available and removes the unresolved items with it. While any condition is unresolved, Studio and the server refuse meshing and solving the current model with `CAD_UNRESOLVED` and name the condition. Recomputing a saved run uses that run's own document. Saving and reopening preserves the split and any pending assignments. Version 3 stored them; Studio now saves them as version 5 conditions with unresolved items, as version 4 did. The [CAD face tracking acceptance](cad_face_tracking_acceptance.md) page registers the cases that the next stage of face tracking must pass.

### Undo and Redo of CAD edits

Each user action on a CAD document is one **Undo** step:

- drawing the rectangle;
- extruding;
- one **Apply dimensions**, even when it changes several dimensions;
- a face drag, recorded when the mouse is released (Esc records nothing);
- applying or removing a temperature;
- a split or merge together with its temperature transfer;
- one **Use selected face**.

The Undo and Redo buttons name the step they take back or apply again, for example *Undo: Split side*. The names are shown in Korean on the Korean page. A step is recorded only after the CAD worker has rebuilt the edited document. If the worker refuses the edit, the document, the Undo history and the selected face stay as they were. Messages shows the refusal, and its stable code is kept in the panel's `data-code` attribute. When the worker accepts an edit, Messages names the step that was recorded, for example *Add study electric conduction: done.*

Undo and Redo restore the exact text of the earlier document, so saving after an Undo writes the same bytes as before the edit. A new edit after an Undo discards the Redo steps. Each worker reply is tagged with the document revision it was requested for. A reply that arrives after an edit, an Undo or a Redo has moved the document on is ignored. The history belongs to the browser tab and is not saved: opening a file starts a new history whose first entry is the opened document. These rules follow section 7 of the [version 4 contract](cad_document_v4.md#7-editing-operations-and-undo) and apply to every CAD document Studio opens, whatever its version.

### Parametric CAD editing (version 5)

Status: the version 5 editor is in Studio and replaces the panel described above (see the [version 5 contract](cad_document_v5.md), section 13).

For a version 5 document the model tree shows the **feature tree**: the commands in order, each sketch under the feature that uses it, and a sketch that no feature uses yet as a row of its own. Each feature's line reads in the page's language, its ids, references, file names and numbers as written (*repair4 · repair body3 · gaps up to 0.00188 mm*, in Korean *repair4 · 수리 body3 · 틈 0.00188 mm까지*); a sketch's line keeps its plane as written. Every action below is one **Undo** step with an English and a Korean name. If the worker refuses an edit, the document, the history and the selected faces stay, the last valid model stays on screen, the tree marks the refused row, and Messages names the feature or workplane by the refusal's path in the page's language.

- **New sketch → Sketch on plane** starts an empty sketch on `XY`, `YZ`, `ZX` or a workplane. **Sketch on a face** takes the next face you click in the 3D view, with the **Offset** along its outward normal (negative moves into the material); Esc cancels. Only planar extrusion caps and line sides, revolve caps under 360 degrees and the floors of blind holes can hold a sketch. Any other face is refused before anything is written (`CAD_PLANE_FACE`), and so is a face without a unique name (`CAD_REF_UNRESOLVED`). A plane on a face takes its frame from the feature that made the face, so the sketch moves with the face when dimensions change.
- The sketcher draws the plane's sketch x (red) and y (green) at its origin and names their model directions, for example *sketch x → +X, sketch y → −Y, normal −Z*. On an extrusion's start cap, or a revolve's end cap, sketch y runs opposite to the y of the base sketch; the sketcher says so in words.
- **Line**, **Circle**, **Arc** and **Point** draw with clicks (an arc runs counterclockwise from its start to its end; Esc cancels a started curve). A click near an existing point, a line's midpoint or a curve snaps to it and writes the matching constraint in the same step: `coincident` (with a new point), `midpoint` or `point_on`. A line drawn close to horizontal or vertical gets that constraint. Elsewhere the point snaps to the grid, which sets coordinates only. Nothing implicit is stored.
- **Select** a curve, then **Construction on/off** to keep it out of the profile (a revolve axis is a construction line), or **Delete selected** to remove it with its constraints and the points only it used.
- Under the canvas, the sketch's constraints are listed with **Remove**; dimensions (`length`, `coordinate`, `distance`, `radius`, `diameter`, `angle`) are edited in place and one **Apply dimensions** writes them all; **Add constraint** adds any constraint kind of the contract. The diagnostics line comes from the worker's reply only: degrees of freedom left, the points and curves not yet fixed (drawn in blue), and the conflicting and redundant constraints by ID. A feature can use a sketch only when it is fully constrained with nothing conflicting or redundant; otherwise the refusal repeats the same diagnostics.
- Under an open sketch, **Add feature** adds an extrusion or revolve (operation `new`, `join`, `cut` or `intersect`) or, on a sketch of points only, a hole (diameter, depth or **Through**). Each feature's parameters are edited in its row with **Apply**; **Up** and **Down** move it, **Delete** removes it with its sketch. A move that puts a command before what it refers to is refused (`CAD_FEATURE_ORDER`); a delete is refused while a later command or a workplane refers to the feature (`CAD_FEATURE_IN_USE`, naming them: delete from the end of the chain). **Combine bodies** unites, cuts or intersects two bodies.
- With **Push/pull face**, dragging an extrusion's end cap edits its depth (also the floor of a cut pocket), and dragging a rectangle side edits the one length that sets it, as in version 4. Every other face is not draggable, and Messages names the dimension to edit instead, for example *sketch1 dia* for a cylinder's side or *revolve2 angle* for a revolve's end cap. Esc during a drag records nothing.

The browser check `tools/studio_browser/cad_browser.mjs` drives condition editing with the keyboard only, the 3D canvas, the sketcher and the tree in Chromium against a running Studio with the CAD worker.

### Materials, interfaces and conditions (version 6)

Status: these panels are in Studio. They appear for version 6 documents once the version 6 reader, the physics editing operations and the protocol 5 worker are in Studio (see the [version 6 contract](cad_document_v6.md), section 12). Without the operations they show the document read-only.

For a version 6 document the inspector adds these sections under the face list. Every edit is one **Undo** step with an English and a Korean name. A refused edit changes nothing, and the note under the sections words the refusal in the page's language. Messages begin it with the edit it refused, such as *Not done: Set heat source of 1 body.*, so that a value typed into a form is not lost without a word.

- **Materials** lists each material with its name and thermal conductivity in W/(m·K), edited in place with **Apply**, and the bodies that use it. **Add material** takes a name and a conductivity. **From the library** fills both from a physmat material and lists the other values it adds with them, each with the temperature it stands for and its source, folded under **source:** until clicked; **Add aluminum** (the material's name) beside it adds the material in one click, as **Add material** does. A value from a temperature law (Hust and Lankford for Al and Cu) is evaluated at the temperature you give, 300 K by default, from 1 to 3000 K. A fixed value keeps the temperature its source states, or says that none is stated. Only what physmat holds is offered: its optical and electrical library (SiO2 … Al) and then its thermal and mechanical constants (copper, aluminum, aluminum_6061_t6, structural_steel, dry_air and others), each value with its own source; `aluminum` brings Young's modulus, Poisson's ratio and the expansion coefficient, which `Al` lacks. The properties physmat lacks are named and left unset, with where to type them (the material's row under **Materials**, after **Add material**) and, when Young's modulus or Poisson's ratio is among them, that a structural study needs both; the properties the document version has no field for are not added. A material without a physmat thermal conductivity is not offered (`standard_air` has only a density; `dry_air` is offered). The document keeps the numbers, not their source. The list comes from `GET /api/model3d/cad/materials?temperature_k=300`. **Delete** is refused while a body uses the material (`CAD_FEATURE_IN_USE`, naming the bodies); give them another material first. Renaming a material or the model keeps a result current.
- **Bodies** lists the bodies of the model with their material, heat source density in W/m³ and mesh size. Tick bodies, then **Set for selected bodies** to give them a material (or none), a heat source density, a mesh size, or to clear the mesh size. Only the fields you fill in change. A body without a material is marked, and **Run steady heat** stays off until every body has one (`CAD_MATERIAL_MISSING`). When a feature edit removes a body, its settings go too, and the note names them; **Undo** brings them back.
- **Touching bodies** lists each pair of bodies the worker reports as touching, with the contact area. Each pair is **bonded** (heat passes) or **separated** (no heat passes), or, in a version 17 model, in **contact**: in a structural study the two bodies press on each other where they touch, slide over each other without friction and part where the load pulls them apart (what the other study kinds do with such a pair is said before their runs, [below](#frictionless-contact-version-17)). Bonded is the default and is never written to the file. When the worker cannot compute a contact, the pair shows *contact unknown*; you can still choose its state, and meshing that model is refused with the `contact` reason. Two bodies that face each other closely without touching are refused before meshing and before a steady heat run with the `gap` reason (a stage 8 prototype on the server): the message names the two bodies, the gap, the limit at this mesh size, the two faces and their area, and suggests closing the gap so that the faces touch or a target size below the mesh size used times the gap over the limit (ten times the gap at the current limit). **Select the two faces** beside it selects them in the face list. A stored separated or contact pair whose bodies no longer touch stays listed, without effect. Where a coarse mesh cannot part a separated pair (its triangles there held to both bodies through a bonded neighbour) on more than 10 % of the pair's touching area, the run still finishes and its result says so in a note, with the pair and that share: there the two bodies are not apart in the run, and a smaller mesh size at the touching faces parts them ([version 17 section 16](cad_document_v17.md)). This holds for the steady heat run and for transient heat, electric, Joule, structural, thermo-structural and natural-frequency studies.
- **Conditions on selected faces** applies a kind to the faces selected in the view or the face list: **fixed temperature** (K), **convection** (coefficient in W/(m²·K) and ambient temperature in K), **heat flux** into the solid (W/m²), or **mesh size** (in the document unit). A face holds at most one thermal condition and at most one mesh size. If a selected face already has another kind in the same category, Studio names it (`CAD_CONDITION_OVERLAP`) unless **Replace** is ticked. Replace moves the faces into the new condition in one step, and the note names the conditions they left. **Remove selected faces from thermal conditions** and **… from mesh sizes** act on one category only. A thermal kind on a fully covered face is refused before anything is written (`CAD_CONDITION_INTERFACE`).
- **Covered faces** lists the faces that a touching body covers fully, which cannot hold a thermal condition, and those covered in part, with their exposed area. Faces of the bodies of a *contact unknown* pair show *cover unknown*.
- **Results** shows the run of the current model: per face (named by its body and in words, as the face list names it, such as *body6 · Enclosure · z high*, with its reference as the cell's title), the heat rate out of the model and its condition by kind and id (*convection (bc8)*), the faces with a condition first and then the insulated ones in one row (*135 insulated faces · insulated · 0 W*, their summed rate), each of them listed under the table in a fold (*The 135 insulated faces*); per thermal condition, its kind, value and heat rate; per touching pair, the heat rate from the first body to the second, its state, the contact area and the mean flux; per body, the heat generated, the volume and the temperature range; and the balance. A face the mesher left without a triangle (a very small face, such as face 1227 of NIST FTC-11) is listed with 0 W and is not drawn; a record is read only when such a face's heat rate, or current, is exactly 0 ([version 16 section 11](cad_document_v16.md)). A condition on such a face is refused after meshing and before the solve, naming the face and the condition (*Face … of condition bc6 gets no triangle in the volume mesh, so the condition would act on nothing. Take the face out of the condition, or mesh with a smaller size.*), with a button that selects the face. A run is current when its document equals the current one, apart from the model and material names, and its run settings equal those shown. A study's run is compared instead with the mesh its study asks for: the study's own mesh fields, and the settings shown for any field it leaves out ([version 15 section 5](cad_document_v15.md)), part by part for a run with several meshes. So a study with its own mesh stays current whatever **Volume mesh** shows, and changing the study's mesh, or a setting it takes from **Volume mesh**, lists it as earlier with *changed: mesh*. A run whose study is gone is compared with the settings shown. Other runs are listed under **Earlier runs**, with what changed: geometry, mesh or physics. Beside **Run steady heat**, **Estimate size** asks the estimate route for that run with no study, as a study's run has it: about how many tetrahedra and nodes, how much memory and time, against the limits (*Up to about 24,416 tetrahedra, 8,546 nodes, 191 MB and 6 s (limits 600,000 tetrahedra, 8,192 MB, 900 s). These are upper figures, set so that a run is not refused late; a run usually needs less.*). The estimate is calibrated, so it can be higher than the mesh made, and a refusal the run would give before meshing is worded instead. When a steady heat run finishes, Messages says so with its temperature range (*Steady heat run 1 finished: 300–610.383 K. …*); the panel writes six significant digits. Only a run that holds a temperature field (steady or transient heat, Joule heating, thermo-structural) has **Show temperature field**; a structural, electric or natural-frequency run has none to show and no such button. **Show temperature field** draws the run's outer surface in the Graphics view, coloured over the whole run's range, under a header that names the field and the run with **Show model** beside it (back to the model; the model tree and the ribbon stay as they are), and a colour bar of the range the colours span (blue to red, six significant digits). A run computed on an earlier shape of the model is still drawn, on its own shape, and the header says so first (*This result was computed on an earlier shape of the model. …*); a run of the same shape whose mesh or physics differ says that Results lists what changed; for a run of several bodies, **Bodies shown** lets you leave bodies out (an air region, for one), and the field then shows the boundary of the bodies left, built from the run's kept field, coloured over that surface's own range. An enclosure's body starts left out when a run is first shown, so that the parts show rather than the box of air around them; a line under the choice says so, and a tick brings it back. The bodies left out are one choice for every result in the Graphics view: a body hidden in a steady heat field stays hidden in a study or structural map of a run that holds it, and is ignored by a run that does not. The model view takes the same choice: with two or more bodies, **Bodies shown** above the CAD solid (or the mesh surface) hides a body there and in every result, and a body hidden in a result is hidden in the model view; when every body is hidden the view says so. The legend says which scale it uses, and the whole run's range beside it.
- **What the mesh gave the conditions** (version 16 section 16). A round face is meshed as flat triangles inside it,
  so a heat flux or pressure given per area, a convection's area and a heat source given per volume come out smaller
  in total than asked. Where a run's meshed amount differs from the asked one by more than 1 %, Results says so under
  the run, for example *bc2 (heat flux): 0.2828 W of the 0.3142 W asked went in: round faces are meshed as polygons. The
  difference is −10.0 %; a smaller curve tolerance for the mesh makes it smaller.* Each line gives the difference in per
  cent and that remedy.
  It also covers a convection's meshed area, a pressure's force on plane faces and a body's generated heat. More can go
  in than asked: a hole's round edge is meshed as a polygon inside its circle, so the face around a hole, or a body
  with holes, can come out larger, and the line then says *more than … asked* and why. Amounts within 1 %, and faces a
  touching body covers by an unknown part, say nothing. The amounts come with a finished run.
  A run opened from a session file asks the server once (`POST /api/model3d/cad/amounts`). Study runs show the same
  lines.
  A pressure on round faces is also counted by its net force: the force the mesh pushes with against the force meant
  on the exact faces. Where they differ, a line follows the pressure's own line (or stands alone for a pressure on
  round faces only), for example *bc7 (pressure): on its round faces the mesh pushes with a net 412 N where 400 N was
  meant, turned by 1.2°; the two forces differ by 15.2 N (3.8 % of the force meant). A smaller curve tolerance for the
  mesh, or curved elements, make it smaller.* The difference includes a change of direction, so it can be large while
  the two forces are the same size. It is given as a share of the force meant, or, where the force meant is small (as
  on a closed round face, whose pushes cancel), of the pressure times the area. A run already solved with curved
  elements is offered only the smaller curve tolerance. Where the force meant is not known, nothing is said.

In **Volume mesh**, a version 6 document also takes an optional **Curve tolerance** in mm (positive, at most the target size), which bounds how far curved faces may deviate from their exact surface. **Run steady heat** sends only the target size and the tolerance. The materials, heat sources, conditions and interface states come from the document.

**Element order of the steady heat run ([version 16 section 28](cad_document_v16.md)).** Beside **Run steady heat**,
**Element order** chooses *First order (linear tetrahedra)*, the default, or *Second order (ten-node tetrahedra)*. It is a
setting of the run, like the target size, not of the document; a study keeps its own order. Where the model has air around a
part (an enclosure), a line recommends second order there. At second order the line says what it does and does not do:
*Second order brings a part's temperature much nearer where air or another poor conductor surrounds it; on a part alone it
changes little. It does not keep every temperature within its bounds: on a coarse convection face some may still fall below
the ambient, and a finer mesh on those faces is the remedy. It takes several times the time of first order.* **Estimate size**
then estimates the run at that order and adds its edge nodes, which the ten-node elements add to the vertices. Before meshing,
Studio estimates a second-order heat run's memory from 1.2 times the counted tetrahedra, so a model within the element limit
is not refused for memory at the default 8 GB. Once meshed, the memory is checked on the mesh itself: a model in an air box
can mesh up to about 2.7 times its count, so under a smaller memory limit a run can still be refused after meshing. A run made at second order says *second order* in
its line, keeps its order when it is recomputed, and is current only while the panel shows that order. Its record keeps the
first order mesh, with every node's temperature, the vertices first; the field shown is the vertices'. A run whose iteration
is not accepted and whose factorization would pass the memory limit is refused: *The heat system of … second-order unknowns
was not solved: its iteration (diagonal preconditioner) was not accepted, and factoring it would need about … MB, over the …
MB memory limit. Use a larger mesh size or element order 1.* A sweep without a base study, whose points are steady heat runs,
takes this order for its run and its estimate, and the study panel says which: *Each point is a steady heat run at second order,
as the steady heat's Element order says.* Its card in the run list reads *second order* when its points were solved so. Left at
first order, the sweep runs as before. A sweep over a base study keeps that study's own order.

### STEP files, fillets and face edits (version 7)

Stage 5a. The [version 7 contract](cad_document_v7.md) fixes how Studio reads and keeps STEP files, names edges and words the new refusals; Studio and the CAD worker read and edit version 7 documents and save them as the current version.

**File › Import CAD file… and File › Export › STEP file…** Import CAD file reads the chosen file as it is: a file that is not UTF-8, or holds a control character other than CR, LF and TAB, is refused before anything is sent, and so is one that would take the model's files past 10 MiB. Studio then lists the file's solids in reader order, with the file's schema (its name, without the numbers the file writes after it) and originating system and a summary line (for example "2 solids · 1 can be imported · 1 open (1 single face) · 47 faces on one surface with a neighbour"). A solid that its row offers a repair or acceptance for is counted as importable after that choice, for example "3 solids · 1 can be imported (1 after a repair or by accepting it as read) · …". Each row gives the product path and its position (one part placed twice is two rows), the faces read (of the file's faces when they differ) with their surface kinds, the volume, the area and the size of the exact bounding box in mm, and the solid's status as a symbol and a word: *Ready*, *Repaired on import*, *May not import: it needs a repair that has not been tried*, *Open shell*, *Cannot be imported* or *Not measured*. The reader's warnings are shown with the solid or part they are about (a warning with the same words is told once, with how many times it came and every reader text under it), worded in English and Korean and led by Blocks, Repair, Check or Note: a solid that needs repair, seam edges added, faces split into bands, a single open face (a sheet to leave out), faces that lie on one surface with a neighbour (this version does not join them), and a part whose stated area or volume differs from the solids read (when the open sheets of the part account for the difference, the note says so). A warning Studio has no words for keeps the reader's English text, marked as such. A closed solid the listing had no time to judge (`"judged": false`, version 16 sections 4.4 and 4.9) says so and is offered *Accept it as read if the import finds it acceptable*: the listing kept no verdict for it, so the import judges it and imports the solid when it is acceptable and refuses it with the reason if not; it cannot be ticked without that box. A solid the listing judged and offers neither a repair nor acceptance is shown as needing repair, as before. A solid that is not closed is listed with no volume and the reason, and cannot be picked. A closed solid with a note that blocks its import (a length unit the file states and the worker cannot read) is listed as *Cannot be imported* and cannot be picked either. When the worker gives the structured warnings of contract version 16 (`issues`), Studio words each from its code (not read, refused, imported as surfaces, face left out, open body, faces not shown, needs repair, repaired, a note about the file), adds how many times it came when more than once, and keeps the reader's English text under **The file reader's own words (English)** beside it; a solid with a `repaired` issue is *Repaired on import*. An entry that is not closed says what the file gives: a *surface model* (a set of faces declared without a solid: export the part as a solid) or an *open solid*, with its free edges, their loops and the largest gap. When the worker estimates the gap at which sewing would close it (at most 1 mm, the limit of a repair), the line says so and that it is an estimate: "Sewing at a gap of about 0.05 mm looks likely to close it (an estimate). If it does not close, the import is refused." The summary counts open entries as surface models and open solids, and the refusal of an open import uses the same words. A solid's instance name, colour, layer and whether the file hides it are shown under its name; they are display only. Limitation: the words for the codes `not_imported`, `refused` and `faces_not_shown` are checked only on synthetic listings; no file of the test corpus gives them. A solid the kernel's check fails has its volume and area shown as *uncertain (needs repair)*: Studio uses neither value, not even to match the solids of a replaced file. Such a solid has the status *May not import: it needs a repair that has not been tried* and is counted as one that may not import, never as one that can be imported or was repaired on import (imported as it is, the import's own small repair may not make it pass, and then it is refused); that refusal names the file and, for an IGES file, says to save the part as STEP from its CAD program and import that, since a STEP file usually says more about how the faces join; what the import repairs stays in its notes. A reader warning that the solid needs repair counts the same, whether or not the worker also marks the measure. *Repaired on import* is kept for a solid the reader says was repaired on the way (edges split at a pole, faces turned, gaps covered). The same command reads IGES files (.igs, .iges): the server tells IGES from STEP by the file's first line, not its name (contract version 16, sections 3 and 4.6), and the dialog is then titled *Import IGES* and gives the length unit the file states (its lengths are shown in mm). A body sewn from trimmed surfaces says that its faces carry the kernel translation's numbers. Compressed ASCII and Binary IGES files, a model space scale other than 1 and a placement that mirrors or scales are refused in words. Each picked solid becomes one body, and the file with all its imports is one **Undo** step. Into an open CAD part the bodies are added (into an open assembly, see *Adding a file to an assembly* under Assemblies); with no CAD model open, a new model named after the file (without its extension), in millimetres, is opened. Export › STEP file writes the bodies of the open CAD model (AP242, millimetres) to *model name*.step; the model does not change, and a model with unresolved conditions is exported when it replays.

**A STEP file with an assembly tree (contract version 16 section 4.2).** When the listing gives the file's product tree, the import dialog asks how to open it: **Chosen solids into a part**, the default, imports the ticked rows into one part as before; **As an assembly** builds, with no request, one part definition per part of the file (its solids read once, at the part's own position), one instance per placement with the file's position, each held by one `fixed` constraint, and the file kept once, and opens it as a new model. The choice says how many part definitions and instances it would make. It cannot be chosen, and says why beside it, when a placement mirrors or scales its part, when the file would make more than 64 instances or 32 part definitions, or when the model would exceed 128 KiB without the file's text. With a model open, the choice reads otherwise: with a part, *This part and the file as a new assembly*, and with an assembly, *The file's parts, added to this assembly* (see *Adding a file to an assembly* under Assemblies). The [assembly STEP guide](cad_assembly_step_guide.md) says what the assembly holds and what to check. The assembly's file is listed under **STEP files** with **Replace…**: one step over every part definition that reads it, undone as one step. Each instance is found in the new file by the names on its path (its parents' part names and its own name), so parts added before it shift nothing; an instance you have not moved, and that keeps its `fixed` constraint, takes the new file's position ("not moved" within 1e-9 of the model size and 1e-12 on the rotation, so moving it and back counts as not moved); one you moved or freed of its fixed constraint keeps its own and is named under the list. An instance the new file no longer places stays where it was and is no longer linked to the file; a part the new file no longer has keeps the old text as its own file, named too. Limitation: a part whose number of solids changed in the new file is refused (its solids are matched in order, not by shape); import the new file as a new model then.

**What the import sets by itself (contract version 16 section 4.11).** A closed solid that fails the kernel's check only
because a cone's surface stops just short of its apex, or a sphere's pole vertices lie just off the pole, is set right by the
import, which opens it valid. The dialog's row says what the import will do (*On import, the tip of the cone surface is closed onto its apex
(16 places, up to 0.00000578 mm).*), and the import's notice what it did (*body3: the tip of a cone surface was closed onto its
apex (16 places, up to 0.00000578 mm).*); a sphere reads *a sphere's pole points were set onto its pole (N points, up to X mm)*. Only what ran is
said, cone first. Nothing else about the solid changes, and nothing is offered: the solid is neither refused nor handed over.
In the dialog the solid is *Ready* and counted among those that can be imported, without the repair words of a solid the
check fails. Its volume and area read *after import*: the listing measures the solid as read, before the fix.
An import under **Accept it as read** keeps the solid as read and says nothing of this.

**The volume check (contract version 16 section 4.10).** Each closed solid's kernel volume is compared with the
volume of its surface mesh. When they differ by more than the surface's own accuracy allows, the dialog's row and the
import's notice warn, saying how far apart they are and why, and promising nothing: *The volume of body3 may be wrong:
its surfaces give 1,015 mm³ and its displayed shape 1,000 mm³, 15 mm³ (1.5 %) apart. The file's surfaces may not meet their edges
exactly. The solid is opened as the file gives it.* It is a warning, not a refusal, and changes nothing. A solid whose volume could not be checked (no volume, no surface mesh,
or a listing out of time) says *not checked* with the reason; an open solid says nothing more, its own line already
saying it is open.

**Solids that fail only the kernel's strict check (contract version 16 section 4.9).** When the listing marks a closed solid `acceptable` (it fails the kernel's check only on tests that leave its shape for analysis as it is, and its volume agrees with its mesh within the bound), the row has the status *Fails only the strict check* and a Check note listing those tests in words: for example "an edge does not quite reach its first corner (3 places); an edge's curve bends almost to a point". The note also gives the volume, the mesh's volume and the bound. Studio matches a test by its class, number and name (the label before its colon), since the message after the colon can carry values. Each test as the kernel printed it is folded under *The file reader's own words (English)* below the note, and only a test Studio has no words for is shown in the sentence that way. The repair offer, too, keeps the tests' names and numbers under its *The file reader's own words (English)*. The volume column shows the volume, and the area stays *uncertain*. The summary counts such solids as "fail only the kernel's strict check (can be accepted)". The row cannot be picked until its box **Accept it as read** is ticked. Only then does that solid's import carry `"accept": "kernel_check"`, and only in a version 16 model. The other solids of the file are imported without the key. In the model tree, an import whose replay names the tests it accepted says so with a ⚠ line, and a solid that passes every test carries no line. A run record of a model that uses such a body holds `accepted_bodies` as its last key. Studio reads it only when each body named is imported with the key (in an assembly, `<instance>:<body>` for each instance of the part). The run's details then start with the warning: "Imported despite the kernel's strict check: this body was used as read. body3: … These tests leave the shape for analysis as it is; check the results near those edges and faces." A body that a repair follows after its accepted import (the import offers both for some files, NIST FTC-11 among them) keeps `accepted`, and the warning says instead that it was imported despite the check, then repaired, the repair working on the body as read. The same line opens the header of its map in the centre view, in a slot (`#cad-result-warnings`) kept for warnings about how a result came about. A comparison of two runs says it once per body. An import Studio writes with the key replays and runs. The server writes the list itself: NIST FTC-11 (AP242 edition 2) imported with **Accept it as read** and solved for steady heat opens its results with this warning, listing each test with the number of its places. Limitation: saving such a record to a file and opening it again is tested only with a server record to which the test appends the list by hand.

**Long CAD requests.** Reading a file's solids, rebuilding the model, writing a STEP file and meshing each wait on the CAD worker in one request, which can take tens of seconds on a large file. When one has not answered within about a second, a bar under the ribbon says what runs, its seconds so far and the longest the worker may take for this file or model (the server's limits: 60 s plus 3 s per MiB of file text; for a mesh, the same to prepare the faces, then up to 180 s of meshing; for a steady heat run, the mesh's limit and then up to 180 s of solving, so *Run steady heat* shows "Meshing and solving the steady heat… 12 s" with its limit too), for example "Reading pump.step… 12 s (the CAD worker may take up to 78 s for this file)". **Stop** ends the request: the server ends the CAD worker that serves it (and meshing, for a mesh), nothing is imported, no file is written, and the model and its Undo stay as they were, which Messages says ("Stopped the CAD worker after 4 s. Nothing was imported."). Each of these requests carries an id in the `X-CAD-Task` header, and Stop sends `POST /api/model3d/cad/tasks/{id}/cancel`, which kills the worker together with the processes it started and answers `{"ok": true, "stopped": true, "method": …}` (`stopped` `false` when that request had nothing running). `method` names how the system ended them: `process_group` (Linux and macOS), `process_tree` (Windows, `taskkill /T`), or `process` on a system with neither, where only the process itself is ended and what it started may outlive it; the stopped request answers `CAD_WORKER` with `reason` `cancelled` and frees its slot at once. When the server could not end it (a server without the route), the message says the worker may finish the work in the background, up to the same limit, and that a new CAD request may be refused as busy until then. A request that reaches its limit says which limit (for example 78 s) and what to try: a simpler version of the part (fewer faces), or its solids exported to separate files and imported one at a time. A request whose worker needs more than half of the computer's memory is ended too and answers `CAD_WORKER` with `reason` `memory`, the limit and what the worker used; the model is unchanged. The server's `OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB` sets another limit in MB, or `off` for none. The message gives the limit, says the model is unchanged and what to use instead: fewer instances or a simpler part, or, while a file is read, a file with fewer or simpler solids (*The CAD worker needed more than the 4,096 MB memory limit to read this file and was stopped …*). It names the setting and does not offer to try again, which would meet the same limit. When the worker itself runs out of time while dividing the surfaces for meshing, with the shape already worked out and kept (`model_kept`), the message says so: trying again has more time for the surfaces, and a larger mesh size or curve tolerance if it stops again. The page keeps the replies of its last three
accepted rebuilds by their exact request and answers the same request from them: Apply after a preview, an edit with no
condition to carry across (which used to ask the same rebuild twice) and Undo back to one of those documents wait on no
rebuild. On NIST STC-07, Apply after a clean-up preview took two rebuilds of about 23 s each and now takes none. While a
rebuild runs, every control of the CAD panel is off, and the material library says *Rebuilding the model… the library
can be used again when it is done.*

**Rounds, bevels and face edits.** For a version 7 model the inspector adds *Rounds, bevels and face edits*. Choose **Fillet** or **Chamfer**, then **Pick edges** and click near an edge in the 3D view. A picked edge is drawn red and listed by its two faces; clicking it again, or **Drop**, removes it, and Esc or the button ends picking. Studio offers only an edge between two faces that both have a reference. A seam (one closed face on both sides) or an edge beside a face without a reference is not picked, and the note says which face has no reference. **Offset faces** and **Delete faces** take the faces selected in the face list or the view. **Add** makes one feature on the picks' body (picks on two bodies are refused first) with the radius or distance in the document unit, as one **Undo** step. In the feature tree an import shows its file, solid and placement, and what repair did once it replays. A fillet, chamfer or face edit shows its size and its edges or faces; **Apply** edits the size, and **Drop** removes one edge or face (the last one stays).

**Dragging a face into an offset.** With **Push/pull face**, a drag on a face of an imported body, on a round or bevel, or on a face an offset moved, makes an `offset_faces` of that face on release. The face moves along its outward normal in 0.1 mm steps. When the last feature is an offset of that face alone, the drag edits its distance instead, and ending at 0 deletes it. With Alt held, a drag on any other named face does the same. Other faces keep their version 5 drags, and a face whose version 5 drag is not defined still names the dimension to edit.

**STEP files in session files.** A model whose document or runs hold STEP files is saved as a model3d session of version 3. It holds each file's text once, in a top-level `texts` table keyed by the text's SHA-256, in the order the texts first appear (the document, then the runs). The document and each run keep their file entries without `text`. Reading puts every text back, so each document and record is restored exactly. The table must hold only texts whose SHA-256 is their key, every one of them used, and only in a CAD session; otherwise the file is refused, for example *The model3d session holds a file text that no document uses (SHA-256 …).* Browser recovery and the 16 MiB size question of File › Save count each text once. A session without STEP files is written as before, byte for byte. Studio builds before version 7 refuse version 3 as newer than they read.

**Memory during the solve.** Every solve runs under the study memory limit: three quarters of the computer's memory, or what the server's
setting `OPENPHYSICS_CAD_MEMORY_LIMIT_MB` says ([version 16 section 31](cad_document_v16.md#31-a-solves-memory-limit)). It also decides whether some systems are
factored or iterated, so one model can take longer on a smaller computer, or not be solved there. Where it is solved, the answers
differed only by rounding on the five second-order parts measured. If a
solve reaches it, the run stops, nothing is saved, and Studio says so with the limit and the solve's
peak memory, and suggests a larger mesh size; in a sweep only that point is refused. The cap is best
effort: it is checked every 20 ms, so a fast-growing solve can pass the limit by up to about a fifth of
its peak before it is stopped.

**Refusals.** Studio words each new refusal from its code and parameters in English and Korean. The CAD kernel's own English text, when a refusal carries one, stays in the log and the details view.

- **File checks.** A file that is not UTF-8 text with only CR, LF and TAB as control characters is refused before any request; Studio does not convert files. So is a file that would take the model's files past 10 MiB together.
- **Imports.** An import the reader cannot make says why: unreadable, no solid, no solid at that placement, a solid that is not closed (with the faces read of the file's faces), a solid that repair cannot make valid (with the failing checks), or (version 16) a face of the file that shares edges with a solid, so that no solid could be made (with the count of such edges and up to five of the faces, and the advice to remove the extra face in the CAD program that wrote the file).
- **Clean-up and regions (version 16).** A repair that leaves the body open says how many free edges remain and the largest gap, and either the worker's estimate of the gap that would close it (marked as an estimate) or that the edges do not pair up, so a hole needs *Cover missing faces*; a short-edge or sliver size above the body's tolerance is refused with that tolerance. Removing small features that would take more faces than one removal may, leave a gap the kernel cannot close (naming the group), or split the body says to keep a group or use smaller sizes. An enclosure with no body to go around, and a cavity of a body without a void or without a void of that number, say so. A sewing gap outside (0, 1] mm, a feature size that is not positive and a margin outside 0 to 1,000,000 mm are refused with the field named.
- **Fillets.** A fillet that does not fit suggests the largest radius that does, in the document unit.
- **Edges.** An edge whose two faces share no edge, or meet along several separate chains, names the edge and its feature, for example *Edge e5 of fillet4*.

### Shells, patterns and drafts (version 8)

Stage 5b. The [version 8 contract](cad_document_v8.md) fixes the shell, pattern and draft features, the references of pattern copies and inner walls, and the new refusals; Studio and the CAD worker read and edit version 8 documents and save them as the current version.

**Shells, patterns and drafts.** For a version 8 model the inspector adds *Shells, patterns and drafts*. **Shell** hollows the body of the selected faces inward to the wall thickness and leaves those faces open. **Draft** tilts the selected faces by the angle about the neutral plane (a built-in plane or a workplane); the pull direction is the plane's normal, reversed with **Reverse the pull**. **Pattern** repeats the ticked features of a body: only join, cut or intersect extrusions and revolves, and holes, are offered. A linear pattern takes a direction and a spacing, a circular one an axis and an angle, both with a count that includes the original; a mirror takes a plane. For a mirror plane or a neutral plane, **Use the selected face** offers a new workplane on that face; the workplane and the feature are added together as one **Undo** step. A direction or an axis is a plane with its x, y or normal axis, or the selected face. A face of a pattern copy, a shell's inner wall or a drafted face is refused before anything is sent, as is a pattern that would take the model past 256 feature copies. **Preview** replays the candidate and shows it in the 3D view, with the copies or inner walls lit, its faces and volume marked *Preview*, and *not recorded until Apply* above the view. **Apply** records it as one **Undo** step, and **Cancel** returns to the model. **Add** records without a preview. In the feature tree a shell, pattern or draft row shows its fields, and each field but its body and kind can be edited; **Preview** shows the edit first. **Drop** removes an open face, a drafted face or a repeated feature (the last one stays).

**Dragging copies and inner walls.** With **Push/pull face**, a face of a pattern copy or a shell's inner wall is not dragged, even with Alt. The note names the dimension it follows instead (the pattern's spacing or angle, the mirror's plane, or the shell's wall thickness) and the row of the feature tree that edits it. A drafted face keeps the drag of the face it came from; the draft's angle is edited in its row.

**Refusals.** Studio words each new refusal from its code and parameters in English and Korean. The CAD kernel's own English text stays in the log and the details view.

- **Shells.** A wall too thick for the body says so without a size, because the worker does not search for one. A shell the kernel cannot offset names the faces involved when the worker reports them.
- **Patterns.** A feature a pattern cannot repeat says why: it is not a join, cut or intersect extrusion or revolve, or a hole, or an edit would make it a new body or move it to another body. Past 256 feature copies in a model, the refusal gives the total. A copy that fails is named by its number and feature, for example *copy 3 of extrude10*.
- **Drafts.** A face not parallel to the pull direction, or one that does not reach the neutral plane, is named.
- **Directions and planes.** A face of a pattern copy, a shell's inner wall or a drafted face cannot give a direction, an axis or a workplane in this version, and the refusal says which of the three it is. **Sketch on a face** refuses such a face before asking the worker. Studio tells these faces apart by the command a reference names, never by the shape of an ID.

### Sweeps and lofts (version 9)

Stage 5c. The [version 9 contract](cad_document_v9.md) fixes sweeps along a path sketch or a helix, lofts through closed sections, the references of their faces, and the new refusals; Studio and the CAD worker read, edit and save version 9.

**Sweeps and lofts.** For a version 9 model the inspector adds *Sweeps and lofts*. A sweep takes a profile sketch, a sketch with a closed outline that no feature uses, and a path: either a path sketch (a free sketch without a closed outline, drawn as one chain of tangent lines and arcs) or a helix, given by its axis (a plane and one of its axes, or the selected face), pitch, turns (up to 20) and hand. The profile is swept where it is drawn; its plane must be perpendicular to the path at the path's end in that plane. A loft takes two to sixteen section sketches, each one closed outline, added in order and moved up or down; Studio shows whether the loft is ruled (two sections) or smooth (three or more), which the section count decides. Both take an operation and, except for a new body, the body. **Preview** and **Add** work as for shells, patterns and drafts, and the new feature's faces are lit in the preview. In the feature tree a sweep or loft lists every sketch it names, each with its role (profile, path, or section in order) and its **Edit sketch**; a helix's pitch, turns, hand and axis reversal are edited in its row, and a loft's sections are reordered or dropped there (at least two stay), each change previewed first if wanted.

**Refusals.** Studio words each new refusal from its code and parameters in English and Korean. The CAD kernel's own English text stays in the log and the details view.

- **Paths.** A path sketch that is not one open chain of lines and arcs says why (empty, a circle, three curves at one point, closed, or several chains) and names the point or curve. Two path curves that are not tangent name the point and the angle between them.
- **Profiles and helices.** A profile whose plane holds neither end of the path, or is not perpendicular to it where it starts (with the angle), is refused, and so is one perpendicular to the path at both ends when both lie in its plane, since the start is then not known; Studio does not move it. A helix whose turns would overlap gives the pitch and the profile's extent along the axis, in the document unit, and a bend that folds the solid gives the bend's radius and how far the profile reaches toward its centre.
- **Lofts.** A section sketch with no closed outline, several, or one inside another names the sketch; sections out of order are refused as such.
- **Meshing.** A model that would take too long to mesh, or exceed the element limit, gives the estimate and the limit: the curved faces to sample after the patterns against 400, or the tetrahedra against the element limit. A surface triangle below 15 degrees on a curved face names the face and the smallest angle.
- **Drags.** With **Push/pull face**, a sweep's or loft's face is not dragged. The note names where to edit it instead: the profile and path sketches (or the helix's pitch and turns in its row), a loft's sections in order, or for a cap the one section it lies on.
- **Planes and directions.** A wall of a sweep or a loft, and a sweep's end cap, cannot hold a workplane or give a direction; **Sketch on a face** refuses them before asking the worker. A sweep's start cap and a loft's caps can.

### Transient heat, electric conduction and Joule heating (version 10)

Status: in Studio (stage 6a). The [version 10 contract](cad_document_v10.md) adds material densities, specific heats and electrical conductivities, electric conditions on faces, and studies kept in the document: transient heat, steady electric conduction and Joule heating, each run as a job that Studio follows and can cancel.

**Studies.** For a version 10 model the inspector adds *Studies*, saved in the model. **Add study** makes a transient heat, electric conduction or Joule heating study; select one to rename it, change its kind, and for a transient study (or a Joule study ticked *Time dependent*) set the initial temperature, the end time, the number of time steps (at most 10,000) and how often the fields are saved (at most 201 saved times). Changing the kind drops the fields the new kind does not take; the panel keeps them for the session, so changing back restores them. Each change is one **Undo** step. Entries not yet applied stay in the form while the panel is drawn again (a mesh made, a run finished, another study selected and back), and a note says that **Apply** has not used them; an undo or another edit that changes the study drops them, and the panel says so. When the model has a mesh, the panel says how many temperature values a transient run would save and, past the record's limit, the smallest saving interval that fits. Steady heat runs without a study, as before.

**The bodies a structural study solves.** In a version 16 model a structural or thermo-structural study shows **Bodies solved**, a box per body of the model with its material, all ticked at first ([version 16 section 18](cad_document_v16.md)). Untick a body to leave it out of the elastic solve; the mesh and a thermo-structural study's heat stay the whole model's. So one thermo-structural study gives the temperature of the whole assembly and the stress of one part: tick only that part, and the heat is still solved on every body. With every box ticked the study writes no list, and the last ticked box cannot be unticked. Under the boxes the panel names the structural conditions whose faces all lie on bodies left out, which take no part in this study and stay for other studies, and a condition with faces on both sides, which the run refuses, with what to do. A record of such a study is read only when it holds the listed bodies alone (their values, their region names and their share of the tetrahedra), so a result for more bodies than the study lists is not shown as theirs. A run's result names the bodies it solved and the structural conditions that took no part, and the estimate gives their share of the tetrahedra. A support or load on a face that a body left out covers, wholly or in part, acts on all of that face except the part another listed body covers. Under the result, a line for each such load says so and names the bodies left out whose part it includes (*Load bc72 acts on face … except the part body6 covers …, including the part body8 covers*), while the run's geometry is the current model's. To mesh one part finely, give that body a mesh size under **Bodies**; the rest of the model keeps the coarser size away from it, all on one mesh. A study that lists its bodies and is meshed on several meshes (its heat or electric mesh differs from its own) is refused before meshing, with what to do; giving it one mesh (with a body's mesh size where it needs a finer one), or ticking every box, runs it. A coupled study may list its bodies too: with thermoelastic heat the heat is solved on every body and takes the structure's term on the listed bodies only, and a structure under a coupled Joule loop reads the loop's temperature at its nodes. Beside a thermo-structural study's **Heat mesh**, while a box is unticked, the panel says that the heat is solved on the whole model, the bodies left out included, on the study's mesh, and warns before the run when the heat mesh differs from the mesh. While the study's form is open, the model view draws the bodies left out washed out, in the model and in its mesh, as soon as a box is unticked and before **Apply**; with every box ticked, or with a study of another kind open, the view is as before. A face selected on a body drawn washed out says so under the selection (*body6 is not solved by study study9 (Tension), which leaves it out: its faces take no part in that study …*); it can still be picked and given conditions for other studies.

**Gravity and acceleration (contract version 16 section 19, proposed).** A structural or thermo-structural study of a version 16 model shows **Gravity / acceleration**, off by default. **Gravity (−Z, 9.80665 m/s²)** turns it on in one click; otherwise choose a direction (−X to +Z) and a size in m/s², or **Vector components** for three values. Every body the study solves then takes the body force of its material's density times the vector; the study writes `acceleration_m_s2` after its bodies, and a zero vector writes nothing. The vector is the acceleration a field gives a free body: for a part that is itself accelerated by a (braking, a shaker, a run-up taken as steady), enter −a, plus gravity where it acts, so a part on a lift accelerating upward at 2 m/s² takes (0, 0, −11.80665). Before a run, the group names each solved body whose material has no density, with a button to that material's density field (the run is refused without it, `CAD_MATERIAL_PROPERTY` naming every such body); with bodies left out, that their weight is not applied; and in a thermo-structural study whose heat has a time, that the weight acts from t = 0, so the first saved state already holds the sag. The result gives each body's weight and the total in N; compare the total with the part's known weight, since a vector entered in mm/s² gives a thousand times too much. While the study's form is open, the model view and the mesh view draw the vector as a red arrow from the middle of the model, so a sign or axis entered wrongly shows before the run. Limitation: the server's solve is not built yet, so a model with the key is refused at the replay until it is.

**A first-order result too stiff on its mesh (contract version 16 section 20).** Linear tetrahedra bend too little on a coarse mesh. When a first-order structural run's own stress shows it (its stress jumps between neighbouring tetrahedra), the record says so (`stiff_cells`) and the result says it above the Bodies table, next to the largest displacements, and not only in Messages. For a part under given loads (forces, pressures, its weight): *First-order elements are too stiff on this mesh, so this result bends too little: body3 really bends about 1.4 times as far (an estimate, from the jumps of the stress between elements). Its bending stresses are usually too low as well. Solve the study with second-order elements, or with a finer mesh.*, and the listed bodies' largest displacement reads *(bends too little)*. The factor is 1 over the record's ratio; on NIST CTC-01 at 40 mm the ratio was 0.72, and second order gave a largest displacement 1.43 times the first-order one (0.7919 against 0.5536 mm). Where a temperature or a prescribed displacement loads the part, the words say only that the elements are too stiff and that stresses and displacements may be off, nothing of a deflection. **Solve at second order** beside them sets the study to second order in one step (one Undo step) while the model's study is still at first order; run it again to see the result. A result without the warning is not thereby accurate: a part 5 to 15 % too stiff may go unreported, and the estimate sees neither a coarse curved face nor a stress peak the mesh misses.

**Conductors that meet without an area ([contract version 17 section 13](cad_document_v17.md#13-conductors-that-meet-without-an-area)).** Two conductors that touch along an edge or at a point only have no area for a current. Where another body fills the space beside them, the elements carry one across all the same, and its size depends on the mesh. When the record says so (`contacts_without_area`), a note under the run names the two bodies and the place, or the one body that touches an electrode so: do not use the currents and the heat of that run, and let the two touch over a face or leave a gap between them. A sweep says at how many of its values there is one.

**A mesh too coarse for a current ([contract version 17 section 15](cad_document_v17.md#15-a-current-that-the-mesh-does-not-hold-and-an-electrode-at-the-edge-of-a-conductor)).** Where a current turns or crowds faster than the elements can follow, its resistance comes out wrong. When a finished `electric` or `joule` run is more than about 2 % off by estimate, a note under it gives the estimated error, the body and the place, and the mesh size to use there. Give that size to the body or its faces, or to the whole model, and run again. A run opened from a file is judged too, and the saved record stays as it is. A sweep's values and a structure over such a run are not judged: run the point, or a joule study, on its own.

**A largest stress in a nearly flat element (contract version 16 section 22).** A mesh can hold a few almost flat tetrahedra, and the stress in one of them can set a body's largest stress (on a public test part 23.7 MPa, where the sound elements reach 3.0 MPa). When the record says so (`flat_maxima`), a note beside the Bodies table reads, for instance: *The largest von Mises stress of body3, 11.93 MPa, is in a nearly flat element and may not be reliable; other stresses in such elements, principal stresses included, may not be either. Without nearly flat elements its largest value is 4.26 MPa. To check a largest stress, give the faces at that place a smaller mesh size and solve again. A smaller overall size may leave the elements beside a thin wall as they are. At a sharp inner corner the stress keeps growing as the mesh gets finer and has no final value: give the corner its real radius.* The table keeps the largest value and adds the other in brackets. The value without nearly flat elements is not the right value: on finer meshes the largest stress fell below it too, and at a sharp inner corner it may keep growing. Give the faces at that place a smaller size rather than only the whole model: on one part a smaller overall size left the elements beside a thin wall as they were, and the largest stress at a sharp corner seemed to settle while it kept growing with the faces' size. A true largest stress could itself fall in a nearly flat element; that was not seen in six cases. The comparison and a sweep's table call the new summary lines *Largest von Mises without nearly flat elements*.

**A mesh size on the faces at that place.** Where the record names the faces near the element (a run from before this has no
names, and an assembly's faces belong to its part definitions), the note ends with **Count the tetrahedra with X mm on the N faces
at this place**. N is the faces the element touches itself (all the named
faces where the record does not say which): on the parts tried these gave the same outcome as all the named faces with fewer
elements. X is the element's shortest edge, rounded down to two significant digits. The click counts the tetrahedra of the
model with that size on those faces, as **Count tetrahedra** does (the status bar has **Stop**). Where the count passes the run's
limit (750,000 for a run with a structure), or is stopped, it counts again with half the element's longest edge where that is
larger. Only a size counted within the limit is offered: *With X mm on these N faces the mesh counts about T tetrahedra (limit
L)*, and **Set X mm on these N faces** adds one mesh-size condition, one **Undo** step. Faces with a smaller size keep it; a
larger one is replaced, and the line says on how many faces. Over the limit at every size counted, nothing is set, and the line
says that a finer size on fewer faces, set in Conditions, may fit; for a single face, that a larger mesh size for the run lowers
the count. Faces that already have the size or a smaller one get no button: the line
says so. Nothing is meshed or run by itself. After **Set**, mesh and run again: the new largest value may be higher or lower and
need not be the right value either, and the note may still be there.

**A structural study in a model with air around the parts.** When an enclosure that leaves out the bodies it encloses has no Young's modulus (air from the library, a heat region), a structural study that solves it is refused for that missing Young's modulus, whatever the margins. Untick the enclosure under **Bodies solved** to solve the parts alone: their faces next to the air are then exposed for the elastic solve and can carry supports and loads, while the mesh and a thermo-structural study's heat stay the whole model's. While a structural or thermo-structural study is chosen, or one listed still solves the air, the studies panel says so (*body6 has no Young's modulus, so a structural study that solves it cannot run. Untick body6 under Bodies solved …*).

**Running a study.** With a study selected, **Run study** starts it as a job on the Studio server with the mesh settings shown. The line under it follows the run: meshing, solving the electric field, solving the heat with the time step reached out of the steps, and the time left once it can be estimated. **Cancel run** ends it at once and saves nothing. A finished run is kept with the model like a steady run, named by its study, and the line under the button and Messages both say so (*Warm-up finished: Run 1 of this model. It is listed in Results.*; runs are numbered once per model, steady heat and studies together, as Results and Compare name them); a run that was refused, cancelled or stopped by the server's time limit says so in the same place.

**Materials and electric conditions.** For a version 10 model each material row also takes a density (kg/m³), a specific heat (J/(kg·K)) and an electrical conductivity (S/m), all optional: an empty field clears the property, and one **Apply** of a row is one **Undo** step. A body whose material has an electrical conductivity conducts in electric and Joule studies; the others insulate. *Conditions on selected faces* offers *potential* (ground is 0 V), an electric condition that a face may hold beside its thermal condition and mesh size, and **Remove selected faces from electric conditions**. A face without an electric condition is electrically insulated.

**Study results.** *Results* lists each study run under *Study runs*, the newest open, with whether it is current or which part of the model changed since. An electric or Joule run shows its electrodes (current into the solid and potential), its conducting bodies (Joule heat and potential range) and the electric power, and for a study with two electrodes the resistance between them, derived as the potential difference over the current. A transient run has a slider over its time steps: the bodies' temperature ranges and stored heat at that time, each condition's heat rate over the step ending there, and whether the fields were saved at that time; graphs show the highest temperature of each body and each condition's heat rate over time. **Map** shows a field the run kept on the bodies' surfaces: the temperature at each saved time (one colour range over the whole run) or the potential (over the conducting bodies' range), with its legend. The map is drawn in the Graphics view, under the same header and colour bar as a steady heat field (*Run 1 · Warm-up · Potential*, **Show model**), with the run's **Bodies shown** under it; one result holds the Graphics view at a time, so choosing a map takes it from a steady heat field or another run's map, and that run's **Map** goes back to *No map*. A structural run's map (von Mises first) is drawn there in the same way, its header naming the deformation scale (*Run 1 · Tension · Von Mises stress · × 200*); a finished structural run shows its von Mises map at once, as a finished steady heat run shows its field. The **Deformation scale** and **Automatic** are in that header; the saved time is set in the run's details and the map follows it. The map's drawing area is sized to the room left in the Graphics pane under its header, so the whole part shows without scrolling (where the header leaves too little room, the map keeps a usable height and the pane scrolls to show its bottom), and the view widens to take in the deformed shape when the scale makes it larger than the part. Under the legend a line says what the colours are: for a stress map, at each surface node the volume-weighted mean of the stresses of the tetrahedra around it (each tetrahedron holds one mean stress), not a peak at a point; for the displacement and the load temperature, nodal values. When a von Mises map's top colour is below the table's largest von Mises of the bodies shown, the line adds both values and why: the table gives the largest tetrahedron mean, and averaging around each node spreads such a peak (on NIST CTC-01, 16.18 MPa against 40.12 MPa).

**Refusals and notices.** Studio words each new refusal from its code and parameters in English and Korean.

- **Materials.** A study that needs a density, a specific heat or an electrical conductivity the body's material lacks names the body, the material and the property.
- **Electric studies.** A model where no body conducts, an electric condition on a body that does not conduct (naming the face), and conducting bodies without a fixed potential (naming them; ground is a potential of 0 V) are refused before meshing. Two electric conditions whose faces meet are refused whatever their values, so that each electrode reports its own current.
- **Sizes and balances.** A transient run whose temperature history or saved fields would be too large gives the number of values and the limit, and suggests fewer time steps or a larger saving interval. A transient heat balance that fails names its time step.
- **Runs.** Cancelling a run saves nothing and is shown as a notice, not an error; so is a run stopped by the server's time limit, and a run asked for while another 3D computation is running.

### Natural frequencies (version 17)

A version 17 document takes a **Natural frequencies** study ([version 17](cad_document_v17.md)): the lowest
frequencies of the part or assembly and the shape it vibrates in at each, with its supports and no load. In the
**Studies** panel, **Add study** with *Natural frequencies* starts a study that finds the **6** lowest modes; **Number of
modes** takes a whole number from 1 to 40. The study has the **Element order**, **Bodies solved** and **Mesh** of a
structural study, and no curved edges or acceleration. A new study starts at second order where that fits, by the
rule of a new structural study ([version 16 section 29](cad_document_v16.md)): at first order the elements are much
too stiff in bending, so bending frequencies come out too high, and the panel says so. At second order it says that the
edges stay straight, so a round part's frequencies carry the error of its polygonal faces.

Before a run the panel says, in plain words, what the study leaves out or needs:

- each body it solves needs Young's modulus, Poisson's ratio and density (a Young's modulus table is refused); the
  bodies without them are named, with a button that opens the material's field, and **Materials** marks those empty
  fields *needed by* the study;
- every body needs a support (fixed, symmetry or displacement), alone or through bodies bonded to it; a body without
  one is named, as the run is refused (a free body's frequencies are not in this version);
- pressure and force conditions take no part: a load changes the frequencies only through the stress it makes, which
  this study does not model;
- a symmetry plane leaves only the modes symmetric about it, so the whole part's lowest frequencies may be missing;
- a separated contact transfers nothing: its two sides vibrate freely, also through each other, and each side needs its
  own support.

The result lists the modes by rising frequency, with the **effective mass** along x, y and z (the mass that takes part
when the supports shake along that axis) as a share of the mass, with the kilograms on hover and in the CSV, and their sums. Modes within 0.1 % of each
other are named: any mix of their shapes is as good, so each shape drawn is one choice. **Show shape** draws the chosen
mode on the part in the Graphics view, deformed and coloured by its displacement relative to its largest one, from 0 to
1, **Still** or **Moving**. The words under it say that the size of the motion is not a result: a mode has a shape and a
frequency but no size of its own, and **Drawn size** sets how large it is drawn (10 % of the model by default). The
motion stops when another result takes the view or the page is hidden, and is not offered when the system asks for
reduced motion. **Modes table (CSV)** saves the table, and the run's export menu offers the server's **Mesh (Gmsh MSH)** and **Modes
(VTU, every mode)**: one file with every mode, a vector `mode_<n>` per node, and the frequencies as field data. XDMF
is written by `simcase.export` in Python, not by Studio. A
sweep of a natural-frequency study shows each frequency by its place in the list (*Frequency of mode 1* is the lowest
at every point); where two modes cross between points they exchange places, and the page says so.

### Buckling (version 17)

A thin or long part pressed along its length can suddenly bend or wrinkle sideways under a load its material could
still carry: it **buckles**. A version 17 document takes a **Buckling** study ([version 17 section 17](cad_document_v17.md)): it finds the lowest **load factors**, the numbers the study's loads are multiplied
by when the part buckles, and the shape it bends into at each. In the **Studies** panel, **Add study** with *Buckling*
starts a study that finds the **4** lowest factors (a symmetric part gives its factors in equal pairs, so one could hide
the second of a pair); **Number of load factors** takes a whole number from 1 to 40. The study has the **Element order**,
**Bodies solved**, **Gravity / acceleration** and **Mesh** of a structural study, and no curved edges. A change of kind
between structural and buckling keeps the order, the bodies and the acceleration.

Buckling is solved at second order only, and a new study starts there. At first order the panel says that the run is
refused and why: first-order elements put the buckling loads too high, by 4 % to more than four times on slender and
thin parts. At second order it says that the edges stay straight, so a round part's factor is a little low (0.8 % on a
thin tube) and differs from a structural study of the same part with curved edges.

Before a run the panel says, in plain words:

- what buckling is, and that **one factor multiplies every load of the study together, its weight included**: the part
  buckles when all of them reach that many times their values;
- each body it solves needs Young's modulus and Poisson's ratio (a Young's modulus table is refused), and density with an
  acceleration; the bodies without them are named, with a button that opens the material's field;
- every body needs a support, alone or through bodies bonded to it, as in a structural study;
- a displacement support held at a value other than 0 is refused, as the factor would multiply it too: hold it at 0,
  or use a force or a pressure;
- a study with no pressure, force or acceleration on its bodies is refused: buckling is a factor on the loads;
- a symmetry plane leaves only the shapes symmetric about it, so the whole part may buckle at a lower factor;
- a separated pair transfers nothing, neither under the loads nor as the part buckles;
- a pair in contact is refused, as in a thermo-structural study: buckling with contact is not in this version, and
  treating the pair as separated would let a part held only by pressing lose that hold. Set the pair to bonded or
  separated, or leave one of its bodies out under **Bodies solved**.

Its refusals are worded for someone new to the word: first order; a displacement held at a value other than 0; no
load (or loads that cancel); no buckling load, where the loads only pull the part or press it too little to buckle it
before its stress reaches Young's modulus (reverse them if they are meant to press it); fewer factors found than asked;
a solve that fails its accuracy check; not enough memory, with the megabytes it would need.

The result lists the load factors, lowest first. Under each factor its row says what it means in plain words (*Buckles
at 103 times the loads given*; below 1, *Buckles under the loads given, at 0.103 times them*, marked as a warning), and
beside it, with less weight, stands the largest stress in the part at that load; the table fits the Settings panel
without scrolling sideways. That stress can change much with the mesh size where
it stands, at a held edge or a sharp corner (on a column held on its base, +33 % from 5 to 1.25 mm while the factor moved
by 0.06 %), so the words under the table say where it is and to read it as a hint, not as the part's strength. A
material with a yield strength adds a warning for each body stressed above it at the first buckling load: it yields
before it buckles (it may yield, where that stress stands at a held edge), and the factor is not its strength. Nearly
equal factors (a symmetric part's two directions) are named; the edges are said to stay straight, unless every face of
the solved bodies of the current shape is a plane. **Show shape** draws a buckling shape on the part in the Graphics view,
**Still** or **Moving**, as a natural-frequency study draws its modes; a shape has no size of its own, and **Drawn size**
sets how large it is drawn. **The stress under the loads given (the prestress)** opens the structural solve the factors
are found from, with the structural results' own tables and maps. **Load factors (CSV)** saves the table; the export
menu offers the server's mesh and a VTU with every shape and the prestress. A sweep of a buckling study follows each
factor by its place in the list, and says that two factors that cross exchange places. A recovery save keeps the
factors and the prestress values without the maps.

### Frictionless contact (version 17)

A pair of touching bodies can be set to **contact** under **Touching bodies**, beside bonded and separated. In a
structural study the two bodies then press on each other where they touch, slide over each other without friction
and part where the load pulls them apart; faces that do not touch at the start never come into contact. The first
body of the pair is the side its pressure is read on; the list keeps the pair as first written. **Undo** names the
change (*Put body3 and body8 in contact*). A pair whose bodies no longer touch keeps its state without effect, as a
separated pair does.

Before a run, the study form (and, for the steady heat, the run's own form) says how the run treats each pair in
contact it solves. The steady heat run, a transient heat, electric or Joule study: heat and current pass as through a
bonded pair, and the contact's own resistance is not counted, so the whole touching area conducts, also where a load
would part the bodies. A natural-frequency study: the pair is separated, and each side needs its own support. A
thermo-structural study: the run is refused, since contact is not solved together with heat and stress in this
version; set the pair to bonded or separated for that study, or leave one of its bodies out under *Bodies solved*. A
structural study solves the contact at either element order and needs no note, but for a pair whose two bodies
bonded pairs also join into one group (two blocks each bonded to one plate and touching each other): the run is
refused, since contact is solved between such groups and not inside one, and the form says so before the run, with
the bonded pairs of that group. It names those that alone part the two bodies: set one of them to contact or
separated (where a ring of bonded pairs joins them, set enough of them that none still does), or the pair to bonded. A sweep says what the study it names does, and a pair with a body the study leaves out is not
named.

A structural run with a pair in contact is refused in words that say what to do. A pair inside one group is refused
before meshing, with the bonded pairs of its group and what to do, as the form says before the run. Bodies that their supports and the
contacts together leave free to move (a block resting on a plate slides and turns on it) are named with the motions
left free; add a support along them. A load that pulls a body off what holds it cannot be balanced by a contact,
which only pushes: change the load or add a support that takes it. The way the load pulls it is named when it is plain:
along one axis with its sign (*upward, along +z*), or turning about a line along one axis through the point named; a mixed motion is not named. A body that the load leaves balanced but free to
move one way, away from a contact, is not placed: add a support along that motion, whose way is named as above when it is
plain. A solve that does not settle where
the bodies press, a contact solve above the memory
limit and a contact result that fails its checks are refused with what to try (a smaller mesh size at the touching
faces, a larger one, first order). At second order a contact solve that cannot be factored within the memory limit is
solved without a factor, and the run's details say *Solved by iteration with the AMG preconditioner: … iterations.*; it
is refused only when that does not fit either, or, with the server missing PyAMG, with words that name it (`pip install
pyamg`). A contact solve that would not end within the study's time limit stops itself and says how far it got (the
seconds it ran and how many times it looked for where the bodies press), with what helps: a larger mesh size, fewer
bodies in contact, or first order.

The result of a structural run with a pair in contact lists each pair that touches under *Bodies in contact*: its
pressing force, the force on the pair's first body as a vector, the pressing area and the touching area at the start,
the largest pressure, the largest gap (how far the pair opened, *0 (stays closed)* when it is only rounding) and how many of its vertices press. The largest
pressure is read at one vertex and changes with the mesh along the edge of a contact: the force and the pressing area
are the measures to trust, and a note under the table says so. The warnings of the contact solve follow in words (a
pressing area small against the element size, a largest pressure not right at this mesh,
a curved contact solved at first order, a curved touching face solved at second order with straight elements along
its triangles' directions, named with its pair and faces, whose force is within a few per cent but whose largest
pressure can be well off: 5 to 34 % as measured, fixed by curved edges). **Contact pressure** in the map list draws the pressure from 0 to its
largest. A face that touches another body is inside the model, so a record that keeps the touching faces
(`surface.contact_faces`) draws them on their own: the first body's side of each pair, opaque and coloured on one scale
for every pair, over the rest of the model drawn see-through in grey, on the deformed shape. With more than one pair a
**Pair** choice above the map draws all pairs or one pair alone, framed; a pair whose first body is unticked under
**Bodies shown** is not drawn. At second order the touching faces are drawn as the corner triangles of the ten-node faces,
coloured by the pressure at their vertices, as at first order. A record without those faces draws the pressure on the outer surface, where it shows only
along the edges of the touching faces. The summary adds, per pair, the pressing force, the pressing area, the largest pressure
and the largest gap (`contacts/<pair>/…`), named in words in a sweep.

The contract is section 11 of the
[CAD document version 17 contract](cad_document_v17.md#11-frictionless-contact-between-bodies).

### Imports, clean-up and regions (version 16)

CAD document version 16 ([contract](cad_document_v16.md)) brings open-shell diagnostics and structured reader
warnings on import, IGES files, clean-up for analysis (`repair`, `defeature`) and regions (`enclosure`,
`cavity`); the CAD worker and Studio have them all. A STEP file with an assembly tree
imports its chosen solids into a part document by default, or, chosen in the import dialog, opens as an assembly
document (section 4.2, [Assemblies](#assemblies-version-13)). Not built yet: an enclosure around an assembly
(section 6.1) and the import preview (section 10).

### Clean-up and regions (version 16)

In a version 16 model, **Clean-up and regions** in the inspector adds the four features of the
[contract](cad_document_v16.md) sections 5 and 6, each only through its preview: **Preview** replays the model with
the feature, and the preview bar's **Apply** records it as one history entry. Beside the bar Studio shows the body's
volume, area and face count before and after, to 4 significant digits, or with as many digits as tell the
two apart and the relative change when 4 do not (*14638600 → 14638500 mm³ (−0.00075 %)*); a change of more than 1 % of the volume or area, and any group a
defeature removes, needs the box *I have checked this change* before **Apply**.

- **Remove small features** (`defeature`): the largest hole diameter, fillet radius and chamfer width, each
  proposed as 0.05 × the mesh size until edited and stored as the size applied, in mm (an empty size skips that
  kind). The preview lists each group found (hole, fillet or chamfer, its size and faces) with a **Keep** box;
  keeping one previews again with its faces in `keep`. A group whose faces have no reference cannot be kept. When the
  kernel cannot remove some groups and each of them has face references, Studio previews again at once with their
  faces added to `keep`, and lists them under the preview (*The CAD kernel cannot remove n groups, so this preview
  keeps them*), so **Apply** records the clean-up in one step. When a group has no face references (it cannot be
  kept; use a smaller size), or the search stopped at its time limit, the preview is refused with the list and the
  button *Keep the n groups that cannot be removed, and preview again*, which adds the keepable groups' faces to `keep`. A refusal whose search stopped at its time limit says so,
  and it is never kept: the next preview replays again.
- **Find holes, fillets and chamfers** (the defeature survey, section 5.2 "The sizes a body has"): before any size is
  applied, this button asks the server to replay the model with `defeature_survey` set to the chosen body. That replay
  removes nothing and gives the body's holes, fillets and chamfers, for example "body3: 4 holes ⌀ 2–6 mm · 2 fillets
  R 1–2 mm · 1 chamfer 1.414 mm wide." Each group is listed with its size and number of faces. As a size is typed,
  the groups it would remove are marked *removed* and lit in the view ("At these sizes 3 of 7 groups would be
  removed"). The others are marked as larger than the size. Where the sizes remove no group, the line says *Nothing is
  removed at these sizes* and offers the smallest group not kept, for example **Use 0.107 mm, the smallest fillet
  radius**: its size rounded up to three digits, so that it removes that group. A click types it into that kind's
  field; the field is never filled by itself. **Keep** on a group puts its face references in the
  defeature's `keep`, and the group stays. **Preview** then shows the removal itself, which **Apply** adds as one
  history entry. A preview that leaves the body with the same faces, volume and area (the kernel could not remove a
  group, or none was of these sizes) says *Nothing is removed at these sizes: the body is unchanged, so there is
  nothing to apply*; the bar then offers **Close** instead of **Apply** and **Cancel**. A group the preview found the
  CAD kernel cannot remove reads *cannot be removed (the CAD kernel refused it in the preview)* in the survey, which no
  longer counts it among the groups that would be removed. The survey is of the model as it stands, so a change of the model or of the body drops it. A clean-up or an edit that would remove faces conditions use is refused with each condition and how many of its faces would go (*This change removes 13 faces that conditions use: 11 of convection (bc7), 2 of convection (bc8).*, version 16 section 9). Under it, **Select these faces** selects them on the model as it stands, and **Take them out of the conditions and apply** applies the change with those faces taken out of their conditions, as one **Undo** step. A condition that would be left with no face is named, and the second button is not offered until the edit or the condition changes; a force, a total over its faces, is said to put its whole total on its remaining faces. The
  survey reports the groups found at the largest sizes, and a defeature at smaller sizes can group a face differently,
  so the preview is the answer. A body with none says "No hole, fillet or chamfer was found on body3: there is
  nothing to remove." A search stopped at its time limit (not possible in this version) would say that only what
  was found so far is listed and that the answer is not kept. A body the model does not make at this point, and a
  body the kernel cannot read for the search, are refused in words. An assembly shows, in place of the editor, that
  clean-up works on a part model's body: open the part as its own model, clean it up there and place it.
- **Repair** (`repair`): the sewing gap (at most 1 mm), **Cover missing faces**, and, under *Short edges and
  slivers*, the two heal sizes, limited to the body's tolerance in this version. The preview, and the repair's row in the
  feature tree after Apply, list what the repair did (holes covered, how many with a flat face, pairs sewn), or
  that there was nothing to repair. A gap closed exactly, by extending the faces beside it on their own surfaces
  until they meet (`method` `extend`), says so and that the tolerance did not grow; when a sewn gap passed the check only by the excused tolerance (question Q14),
  they say how large the tolerance became: "The tolerance where it was sewn grew to 0.2 mm." In **Import CAD file…**, an open solid whose listing estimates
  a sewing gap within 1 mm offers *Import with a repair at a sewing gap of about X mm*, and one whose free edges
  form planar loops (a missing flat face) offers *Import with a repair that covers its missing face with a new
  flat face*; ticking it imports the solid followed by that repair in one history entry (the contract hands an
  open solid to a repair that follows it), and the replay decides whether the shell closes. A closed solid that the
  import refuses only on tolerance tests, which the listing hands over to a repair (`hand_over`), offers *Import with a
  repair that closes gaps of up to about X mm, which the kernel's check finds wider than its tolerance (…)*, naming the
  failing tests by class and number (*SmBrep::Test #0, #1, #2*; the kernel's messages are in the row's check note); X is the listing's `hand_over_gap_mm` rounded up, since a smaller gap leaves the import refused. Such a
  solid cannot be ticked without the repair. When every failing test is a cone-apex test (`SmSurface #5`, `SmSurfOfRevolution #10`; NIST STC-07), the offer says
  instead that the repair closes the tips of its cones exactly, where the check finds them very slightly open, moving a
  point by at most about X mm, with faces, edges and tolerances kept; once imported, the repair's lines say *Cone tips
  closed* with the number of places and the largest move (version 16 section 5.1, method `apex`). A solid offered both a repair and accepting it as read (NIST FTC-11)
  lists the repair first, since it mends the shape; ticking one unticks the other. A surface model is
  offered no repair: its import is refused whatever follows. A sewn gap passes the kernel's check when the
  tolerance it leaves is within the bound the contract excuses (question Q14), and is refused as invalid beyond it.
- **Enclosure** (`enclosure`): a box, cylinder or sphere around all bodies or the ones ticked, with one margin
  or, for a box, one per side, for a cylinder a radial and two axial margins about an axis; *Leave out the
  enclosed bodies* is on by default. The margin starts empty, with a hint in the field and on a line: a quarter of the
  chosen bodies' largest side, to two significant digits (78 mm for NIST STC-07); it is never filled in. Under the face list, *Select the outer faces of enclosure5 (body6, 6)* selects an
  enclosure's outer faces in one click (with Shift or Ctrl it adds them to the selection), for a condition on the
  outside of an air region. Every rebuild cuts the parts out of the block, which can take several times as long as
  the part alone: on a public part of about 300 faces a rebuild took 20 to 30 s before the enclosure and 55 to 66 s
  after it. When a rebuild or meshing then runs out of the CAD worker's time, the refusal names the enclosure as what
  takes the time, not the file, and says that deleting it goes on without the block.
- **Cavity** (`cavity`): the hollow body and the void, counted from 1 (stored from 0), with the body's number of voids
  from the model reply ("of N").

In the feature tree each of the four has its own fields (the sizes, gap and heal sizes, a margin as the command holds it,
a cylinder's axis, *Leave out the enclosed bodies*, the hollow body and void number, and the kept faces or enclosed
bodies, each with **Drop**); a change to them is made only through **Preview** and the preview bar's **Apply**.
A defeature's row counts the faces it keeps ("keeps 2 faces"), and a cavity's row numbers its void from 1, as the
form does ("void 1 of body3").

Studio reads each feature's reply from its body's entry, as the contract gives it (`repairs`, `defeatures`,
`voids`). The browser suite checks these screens against a CAD worker that builds the four commands: a plate's
holes, fillets and chamfer listed as groups with **Keep** and a confirmation before **Apply**; a hole the kernel
cannot remove, kept in the same preview and named under it, after which the rest is removed; a box
enclosure 5 mm around a 10 mm cube (7000 mm³); the cavity of the one void of a hollow box (1000 mm³, "of 1"); a box
whose top is inset or lifted closed exactly, which the tree and the preview say, also when imported through the
dialog's offer; and a lid both inset and lifted, sewn with its tolerance excused, whose tolerance line the tree shows. A worker that reads
the commands and does not build them refuses each by name, and **Apply** stays off.

### Imported solid names and colours (version 16)

CAD document version 16 (stage 8) lets an `import` carry a display `name` (1 to 80 characters, not only
spaces) and an `appearance` `{"color": [r, g, b]}`, each component from 0 to 1. Studio and the CAD worker
read, check and save both keys alike; a version 15 import, without them, reads and replays as before, and
in a version 15 file either key is an unknown key. A wrong type or shape is refused with `CAD_SCHEMA` at the
key (or at the colour component), a component outside 0 to 1 with `CAD_RANGE` at the component. Both keys
are display only: they change no face, condition or mesh key, and a saved run stays current when only they
change. **Import CAD file…** fills them from the listing: the solid's label, else its part's name, cut to 80
characters, and the file's colour of the solid when it gives one; the feature tree shows the name and a swatch
of the colour. A renamed or recoloured import is not a geometry edit, so conditions are not carried across for
it and the mesh shown stays. **Replace…** keeps an import's name and colour: when the new file gives another, the files panel names both
and says the model kept its own; an import without them (made before version 16) takes the new file's, and the
panel says so. Studio does not yet edit them by hand.

### Revolved lines read as the surfaces they are (version 16)

IGES files, and some STEP files, write cylinders, cones and flat ends as a line turned about an axis. An import
with `"surfaces": "analytic"` reads such a face as the cylinder, cone or plane it is, when it is exactly one; any
other face stays as written ([CAD support](cad_support.md)). **Import CAD file…** writes the key on every new
import. **Replace…** keeps each import's reading as written: an import with the key keeps it, one without it
stays without it, since a reading changed by a replacement could change the kinds and references of the
model's faces. A model opened from a file keeps its imports as they are: the key is never added on its own, so
an existing model replays exactly as before. The key goes after an import's version 7 keys and before its name. Any other
value is refused with `CAD_SCHEMA` at the key, worded in English and Korean; the document version that brings
the key is one constant (`CAD_SURFACES_VERSION`, 16). After an import, the notice adds one sentence when
faces were converted: "3 faces written as revolved lines were read as the cylinders, cones and planes they
are (body3)." It also says how many stay as written when some are not exactly one of the three. When no
face was converted, including a solid the worker read again as written, nothing is added.

### Clean-up and region commands (version 16)

Studio and the CAD worker read, check and save the four commands of version 16 sections 5 and 6 alike, with
the same code, pointer and `params`; a version 15 file holding one is refused as an unknown command
(`CAD_SCHEMA` at its `op`), and so is `merge_faces` in any version:

- `repair` `{"op", "id", "body", "gap_mm", "short_edge_mm"?, "sliver_mm"?, "patch_holes"?}` and `defeature`
  `{"op", "id", "body", "holes_mm"?, "fillets_mm"?, "chamfers_mm"?, "keep"?}` edit an earlier body in place
  (`CAD_ID_UNKNOWN` at `body` when no feature makes it). `gap_mm` is above 0 and at most 1 mm,
  `short_edge_mm` and `sliver_mm` at least 0, each defeature size above 0 (`CAD_RANGE` at the key); these
  sizes are in millimetres in any document unit. A defeature gives at least one size (`CAD_SCHEMA` at the
  command) and keeps at most 128 face references in `keep` (`CAD_SCHEMA` at `keep`).
- `enclosure` `{"op", "id", "body", "shape", "around", "margin", "axis"?, "subtract"?}` and `cavity`
  `{"op", "id", "body", "from", "void"?}` make a new body. `around` is `"all"` or up to 64 earlier bodies,
  each once (`CAD_SCHEMA`; an unknown one `CAD_ID_UNKNOWN` at `around/<k>`); an enclosure with no body to
  build around is `CAD_ENCLOSURE` `empty`. A box takes one margin or `{"x", "y", "z"}` of `[low, high]`, a
  cylinder `{"radial", "axial"}` about `axis` (`x`, `y` or `z`, default `z`; a box or sphere given `axis` is
  `CAD_SCHEMA` at `axis`, and changing an enclosure to one drops its axis), a sphere one margin; each
  margin is in the document unit, from 0 to 10^6 mm (`CAD_RANGE` with `value`, `value_mm` and `limit_mm`),
  and a unit change scales it. `from` names an earlier body and `void` is a whole number from 0.

A feature that edits or names a body is that body's dependent: deleting the feature that makes the body is
refused with `CAD_FEATURE_IN_USE`, as is deleting a repair whose patch a `keep` names, and moving a feature
before what it names is `CAD_FEATURE_ORDER`. The feature tree lists the four commands and the condition
editor words their faces (a repair's patch, an enclosure's sides, a cavity's walls). The worker
builds all four; what each does not cover is in the [support page](cad_support.md), and the refusals
`CAD_REPAIR`, `CAD_DEFEATURE`, `CAD_ENCLOSURE` and `CAD_CAVITY` name the command and the reason.

### Element order of a structural study (version 16)

A `structural` or `thermo_structural` study of a version 16 document may carry `element_order`, the whole
number 1 or 2, after its other keys and before `mesh`, `heat_mesh` and `coupling`
([contract section 15](cad_document_v16.md#15-second-order-elements-in-structural-studies)). Absent,
the study is first order, as before; writers leave out a 1, and readers accept a written 1. Studio and the
CAD worker read and check the key alike: on another study kind, in a version 15 file, as a value that is not
a whole number or out of order it is refused with `CAD_SCHEMA` at `/studies/<i>/element_order`, and a whole
number other than 1 or 2 with `CAD_RANGE` there. Studio's `addStudy` and `editStudy` take it as any other
study field; setting it to 1 removes it. At 2 the run solves on ten-node tetrahedra. A session or project holding second-order runs is saved and opened like any other: Studio's reader takes the record's `solver`, the mesh's `element_order` and `quadratic_nodes`, the field's `quadratic_edges` and the displacement (and load temperature) of every node of the ten-node mesh, and still refuses a record whose arrays do not match its mesh. A structural record whose surface splits a bonded contact's rim into one vertex per body carries `analysis_adapter` 3 (version 11 section 10); Studio reads 2 and 3, keeps 3 through Save and Open, and writes a record without its maps as 2. A second-order run's details also say how its elastic system was solved, from the record's `solver`: *Solved by factorization.*, *Solved by iteration with the AMG preconditioner: 436 iterations.*, or, when an iteration was not accepted, *Solved by factorization after … iterations … that were not accepted.* When the iteration's second solve was not run (`solver.refinement` `"skipped"`), the line adds *The second solve, which corrects and checks the first, was not run: the imbalance the first left was at most 1e-13 of the load. The result has one check fewer.* A record without `solver` shows no such line. When the first solve was stopped at the memory limit and the structure was solved again with factorization forbidden (`solver.memory_stop`, version 16 section 15.5), a line before it says so: *The direct solve was stopped at the 2,048 MB memory limit (its resident peak 2,102 MB); the structure was solved again with the AMG iteration.* The peak is left out when the stop did not measure one, and a second solve that iterated nothing reads *solved again without factoring*. Studio reads the key only with `factorized` false and the mechanisms section 15.5 lists, and keeps it through Save and Open. The ten-node VTU and XDMF
export and the order 2 counts in the estimate before a run are built (version 16 sections 15.5 and 15.6).

In the Studies panel, a structural or thermo-structural study of a version 16 model has **Element order**: *First
order (4-node tetrahedra)* or *Second order (10-node tetrahedra)*; **Apply** writes 2, or removes the key for 1.
At first order the panel says, in one line, that first-order elements can give much too small a bending deflection
and recommends second order where the part bends. A new structural study starts at second order where it fits (see *The
order a new structural study starts with* below); a study without the key is first order, as before.

How much smaller, measured on five public NIST STEP parts: aluminium (E 69 GPa, ν 0.33), one plane face fully fixed,
100 N on the farthest other plane face at right angles to the line between them, a mesh size of a twentieth of the
bounding box's diagonal, and the same straight-sided tetrahedra at both orders. The value is the mean deflection of
the loaded face in the load's direction. First-order elements gave 6 to 73 % less deflection than second-order
elements on the same mesh; the largest difference was on a plate 3 mm thick. These are values measured on these
parts under these conditions, not a range for other parts: another part, support, load or mesh size gives another
difference.

| Part | Box (mm) | h (mm) | Tetrahedra | Load | First order (mm) | Second order (mm) | First order smaller by |
|---|---|---|---|---|---|---|---|
| 827-9999-907 | 5.56 × 5.56 × 25.27 | 1.32 | 2,649 | x | 0.239384 | 0.260018 | 7.9 % |
| nist_ftc_11_asme1_rb | 63 × 63 × 3 | 4.46 | 10,387 | x (in the disc's plane) | 4.08069e-6 | 4.35857e-6 | 6.4 % |
| nist_ftc_09_asme1_rd | 190.5 × 3.04 × 279.4 | 16.91 | 36,459 | y (through the plate) | 1.95171 | 7.31399 | 73.3 % |
| nist_ftc_10_asme1_rb | 158 × 31 × 75 | 8.88 | 127,487 | y | 0.125087 | 0.164010 | 23.7 % |
| nist_ctc_01_asme1_rd | 800 × 450 × 150 | 46.50 | 144,549 | z | 0.0900153 | 0.114204 | 21.2 % |

These are the differences between the two orders, not errors against an exact solution: on 827-9999-907, for one,
the second-order value is itself 2.8 % above the reference, because its circles are meshed as polygons. Studio's first-
order values are shown. The second-order values of the last three meshes are from CalculiX 2.21 (C3D10) on the same
nodes, on one thread; galerkin's iteration on ftc_10's mesh agrees to 3e-8. Studio now solves ftc_09 at second order, by factorization, and agrees with that value to 1e-7; the bending of
ftc_10 and ctc_01 (about 630,000 and 730,000 unknowns) stops at the run's time limit of 900 s. ftc_11 is a thin disc pushed in its own plane, not a
bending part.

**Second-order elements with curved edges** (`"element_shape": "curved"` beside `"element_order": 2`,
[contract section 17](cad_document_v16.md#17-curved-second-order-elements)) put the middle node of every edge of a
round face on the CAD's surface, so that a circle is no longer a polygon. Straight edges are the default. What they change,
against independent references, on the same number of pieces to a circle. 827-9999-907 is a stepped tube 5.6 mm across
and 25 mm long, from NIST's public file [NIST-D2MI-Models.zip](https://www.nist.gov/system/files/documents/el/msid/infotest/NIST-D2MI-Models.zip); its size here is a twentieth of its diagonal.

| Model | Quantity | Straight, 12 pieces | Curved, 12 pieces | Straight, 24 pieces |
|---|---|---|---|---|
| 827-9999-907, a hollow turned part | temperature rise | −1.4 % | −0.1 % | −0.4 % |
| the same | bending deflection | +3.1 % | −0.4 % | +0.7 % |
| the same | unknowns | 23,784 | 24,855 | 75,171 |
| quarter chip package, 2 mm | junction rise | −0.4 % | −0.6 % | −0.2 % |
| the same | warpage | +3.5 % | +3.3 % | +3.7 % |
| plate with a hole | largest stress, read at the nodes | +7.2 % | +0.2 % | +4.2 % |
| bracket with a fillet | largest stress, read at the nodes | −6.8 % | −2.0 % | −0.4 % |

- **Use them** when a round face carries the load, the heat or the support, when the part itself is round and bends, or
  when you want the stress at a hole or a fillet. Give a curve tolerance that cuts the circle in 12 pieces: with the default,
  often 8, the stress at the hole stays 8 % low, curved or not.
- **A peak stress in a fillet needs six pieces in its quarter turn.** Measured on one flat bar whose height steps from 80 to 40 mm
  (plane strain, tension, size 5 mm), against a two-dimensional reference that two other programs agree on to 0.04 %. The largest von Mises
  stress in the fillet, with the pieces in brackets; bending gave values within a few points of these:

  | Fillet radius | Curve tolerance | Second order, curved, at the nodes | First order, element mean (what a first-order run lists) |
  |---|---|---|---|
  | 1 mm | 0.1 mm (default) | −5.6 % (2) | −20.2 % (2) |
  | 1 mm | 0.05 mm | −2.8 % (3) | −18.1 % (3) |
  | 5 mm | 0.1 mm (default) | −0.8 % (4) | −11.3 % (4) |
  | 5 mm | 0.05 mm | +0.8 % (6) | −5.2 % (6) |
  | 10 mm | 0.1 mm (default) | −0.9 % (6) | −10.8 % (6) |

  Over sizes of 10, 5 and 2.5 mm and both loads, the nodal value was within 2 % with six pieces or more, up to 6 % low with four,
  9 % with three and 31 % with two. A curve tolerance of at most 0.012 times the radius gives six. On a part with many small
  fillets, 0.012 times the smallest radius for the whole model can be refused (too many elements, or a face that cannot be
  cut so finely); then use it on a model cut down to the region of interest, or accept fewer pieces. A round edge that is not
  straight, such as a shoulder on a shaft, was not measured.
- **Do not expect a gain** on flat stacks with small round joints, such as a chip package. There the mesh size is the larger
  error: going from 2 to 0.2 mm took the warpage from +3.5 to +0.9 %, while curving the edges at 2 mm changed it from +3.5
  to +3.3 %. Every face of the chip packages measured with 10, 12 and 14 bumps now follows its round shape; that does not
  change this.
- **Largest stress at the nodes.** A curved record gives it for each body beside the mean of each tetrahedron, with its place. At a sharp
  inner corner, at the rim of a fixed face and where two materials meet at an edge it grows without limit as the mesh is
  refined, because the exact value is infinite. Do not read it there.
- **When a face cannot bend.** Where the mesh is too coarse an element would fold, and the whole face goes back to straight
  edges. The record lists such faces. If one carries a condition the run stops with `CAD_ELEMENT_SHAPE` and names a curve
  tolerance to try.
- **Cost.** On the parts measured the solve took 0.8 to 1.6 times that with straight edges, and 2.3 times on one mesh with
  poorly shaped elements.
- **The option in Studio.** A structural or thermo-structural study's *Elements* box gains *Curve the edges along round
  faces* beside a second order. Its note says where curved edges help, that the curve tolerance should cut a circle in 12
  pieces, the cost measured on the parts above, and that a face too coarsely meshed keeps straight edges. A study with
  straight edges whose curved faces carry conditions is offered the option under the note on those faces. Going back to
  first order clears the key, and a change between the two structural kinds keeps it.
- **In Studio.** The run's results say that its edges follow the round faces, how many inner vertices and edge nodes moved
  to keep every element valid (none in a mesh already valid), and the least Jacobian left. When the record lists faces
  left with straight edges, a warning says how many and that near them the result is that of straight elements. Each
  face is listed with the part of it kept straight (the whole face, or a number of its triangles) and why: an element
  would fold, the CAD gives no exact point, or it lies beside a face left straight. **Show** selects the face in the
  model, and a contact area is named by its two bodies. The Bodies table gains *Largest von Mises read at the nodes*,
  with its place, beside the element mean (on straight edges too, below). A run refused with `CAD_ELEMENT_SHAPE` names the faces and the curve tolerance to run again with. Studio
  reads the record's `straight_faces`, `moved` and `edge_nodes_m` only in a study with the key. A
  record without the key that holds one of them is refused.

At second order the panel says what the study costs on the mesh shown: about how many unknowns instead of the
first-order count (three per node; the edge nodes from Euler's relation, the mesh's nodes plus its tetrahedra plus
half its boundary triangles less one, exact for one body), and, for a
thermo-structural study, its heat solve's; that the direct solver's time and memory grow much faster than the count
(a measured solve of about 70,000 second-order unknowns took 283 s and 4.8 GB); and that above 76,000 unknowns only
the iterative solver runs, which can fail to converge. Without a mesh it gives the ratio (about seven to eight
times). It also names the curved faces that carry conditions: their elements stay flat-sided at second order, so the
stress near them converges no faster than the mesh follows the surface. A run refused with `CAD_ELEMENT_ORDER` says
why, by its reason: the temperature comes from a transient heat or Joule study (or Thermoelastic heat is on), a
body's Young's modulus or thermal expansion is a table, or the heat and the structure have different meshes, with
what to change. At first order the structural results say that the stresses listed are each tetrahedron's mean
(not a peak at a node). A second-order run (version 16 section 15.5) reads its stresses at the nodes: its surface
says `stress_reading` `"nodal_average"`, the colours are at each vertex the average of its own body's elements there
(two bodies are never averaged together), and the colour bar ends at the table's largest and smallest values read at
the nodes, so the table and the bar agree. The Bodies table lists, per body, the largest von Mises and the principal
stress range both as element means and as read at the nodes, with the place of the largest; the stress maps are named
*(read at the nodes)*. An older second-order record without the key reads as before (element means). When the
table's largest von Mises stands on the outline of a face held in all three directions (`held_edge_maxima`, section
26), a line beside the result says so and names the supports: *The largest stress is on the edge of a held face (bc5).
The value there may not settle on one number as the mesh is refined, so look at the stress away from it as well.* It
is information, not a warning, and comes after the nearly flat element's warning; a record without the key says
nothing. Comparing a run read at the nodes with one that is not (an older record, or a first-order run) compares the
von Mises of both by element means, and says so.

**Estimate size** for a second-order study adds the server's counts (the estimate keys
`element_order`, `quadratic_nodes`, `unknowns` and `limits.unknowns`): *Second-order elements: about 74,175
unknowns, with about 24,725 edge nodes besides the vertices (limit 820,000).* Three refusals are worded in English and Korean.
Before meshing, `CAD_MESH_LIMIT` reason `unknowns` gives the estimated unknowns over the limit. After meshing,
`CAD_RESULT_LIMIT` reason `unknowns` gives the mesh's count. A second-order solve whose iteration was not accepted
and whose factorization would pass the memory limit is `CAD_STRUCTURE` reason `unsolved`, with the unknowns,
the factorization's memory and the limit (an earlier server gave the direct solver's bound instead, also worded). Each says to
use a larger mesh size or element order 1. When small features set the mesh, a larger size changes little. That
is the case when the estimate's tetrahedra are at least twice what the target sizes alone give (the refusal's
`tetrahedra` and `volume_tetrahedra`). `CAD_MESH_LIMIT` (`unknowns` and `elements`) then says so with both
counts and points to **Remove small features** (or element order 1) instead.

The element-limit refusal ([version 16 section 21](cad_document_v16.md#21-the-counts-in-the-element-limit-refusal))
says **at least** when the count stopped once it passed the limit. When curved small features set the mesh (at least
a fifth of the count from curved surfaces), it says that a larger mesh size changes little and that a larger curve
tolerance helps, for example twice the present one. Small fillets then get fewer pieces, so a peak stress in them
reads lower. When the target size or thin walls set the mesh, it says to use a larger size: a flat 250 × 250 × 1 mm
plate at 1 mm is over the limit whatever the tolerance, and fits at 1.2 mm. A curved part with a share just under a
fifth also reads that sentence, without the tolerance. Before that, the CAD worker samples at most 300,000 surface
triangles for all bodies together; past it the mesh is refused with **at least** the count where the sampling stopped,
and a larger size or curve tolerance lowers it ([version 16 section 21.1](cad_document_v16.md#211-the-surface-triangle-limit-of-the-sampling)). A mesh size condition far too small for its curved faces is refused before any sampling: the refusal names the condition and the least number of triangles its faces need, and only a larger size on that condition lowers it, not the run's size or curve tolerance. The element-limit refusal gives no
number: the estimate is not close enough to the mesh for that. With the count used before
[version 16 section 21.3](cad_document_v16.md#213-how-the-tetrahedra-are-counted), on a 10 × 10 × 100 mm bar the mesh had 0.81 times
the estimate's tetrahedra, on NIST CTC-04 at 7.5 mm 1.25 times, and on a 200 × 200 × 2 mm board with 400 packages
1.39 times. What brought three NIST parts under the limit then, 600,000, first order, by that earlier count:

| Part | Estimate | Curve tolerance 0.2 mm | Removing holes, fillets and chamfers | Mesh size 1.5 times |
|---|---|---|---|---|
| CTC-04 rd | 630,402 | 344,329 | 304,195, meshed with 289,258 | 687,848, more |
| CTC-02 e2 | 988,750 | 540,525 | 613,489, still refused | 1,097,443, more |
| CTC-02 rc | 1,002,275 | 549,277 | 624,574, still refused | not tried |

To try a setting before meshing, change the target size or the curve tolerance and press **Count tetrahedra**
([version 16 section 21.2](cad_document_v16.md#212-the-count-before-meshing)). The line gives the count, **about** N
(or **at least** N), against the limit. It says the mesh is **expected to fit the element limit** only when 1.86
times the count, the safety factor used here, is within the limit; otherwise the mesh may
still exceed it. Meshing time, mesh quality and the run's memory are checked only when it runs. The count waits on the CAD worker
like a mesh, and can be stopped.

A count over the limit names a size to try where a larger one fits: the server counts up to three larger sizes and
names the first whose count is within the limit even at 1.86 times
([section 21.4](cad_document_v16.md#214-a-size-to-try-the-meshers-cap-and-the-memory-refusal)), and **Use N mm**
types it into the size field. The search stops once the counts have taken 20 s, so on a part whose surfaces take
longer to sample the refusal comes after one count and names no size. Where curved surfaces set the count, no
size is named, as a larger size changes little: the line names a larger curve tolerance instead. Where the server
counted one (up to three, in the same 20 s), the line gives that tolerance and its count, and says whether the count
fits even at 1.86 times or only within the limit, when the mesh may still exceed it, and what a larger tolerance costs:
curved faces are divided into chords up to that far off them, so round edges get coarser, a hole's or a fillet's radius
is off by up to that, and a peak stress in a small fillet reads lower. **Use N mm curve tolerance** types it into the
curve tolerance field, as **Use N mm** types a size: the field is a setting of the run, not of the model, so it is no
**Undo** step, and nothing is meshed or run until you do. Where the server named none, the line names twice the present
tolerance, as the element-limit refusal does. *May still exceed* gets the same hint and says that generating the mesh
tells for sure. The mesher's own refusal after meshing and the memory refusal of a run or an estimate follow the
same rule, so they no longer say "use a larger size" where only the curve tolerance or a clean-up lowers the count.
A mesh refused for nearly flat tetrahedra, or a meshing that ran out of time, may end with *A mesh size smaller than
N mm may also be worth trying* where the server says so (`smaller_size`,
[section 21.5](cad_document_v16.md)), N being the size refused. It names no size and does not say the mesh will
succeed: the refusal holds too little to pick one.

Heat and electric runs take larger meshes than a run with a structure
([section 24](cad_document_v16.md#24-the-element-limit-by-kind-of-run)), and the line weighs the count against
theirs. A count a little over it says the part is still meshed to see, since the count is a guess, and a mesh over
the limit is then refused after the meshing time. Where the count, at 1.86 times, passes a structure run's limit,
the line adds what that means for such a run; it names the size the server found for one, and **Use N mm for a
structural run** types it in, or says that the size already named serves one too. Where curved surfaces set the count,
it names the curve tolerance the server found for such a run, with **Use N mm curve tolerance for a structural run**,
or says that the tolerance already named serves one too. A mesh with more tetrahedra
than a structure run takes says under its counts that it serves heat and electric runs only; a structural or
thermo-structural study on it is refused, the mesh stays kept, and the refusal asks for a larger size for that
study.

### Meshes per study (version 15)

CAD document version 15 ([contract](cad_document_v15.md)) lets a study state its own mesh settings, so
that two studies of one run, or two parts of one study, mesh at different sizes, and moves fields between
those meshes. Studio has it: the study editor gives a study its own **Mesh**, **Electric mesh** or **Heat
mesh** settings (an empty field takes the run's setting), and the results of a run on several meshes list
the meshes it used and the field transfers between them (field, method, nodes outside the source mesh and,
for a conservative projection, the totals before and after the rescale), with the maps kept on the other
meshes shown in the temperature viewer.

**Mesh settings of a study.** The study editor has a *Mesh* fieldset for every study kind except a sweep
(whose points use the settings of the study they run), an *Electric mesh* for a Joule study's electric
part, and a *Heat mesh* for a thermo-structural study without a heat study (one with a heat study takes
its heat study's settings). Each has the element size and the curve tolerance; an empty field takes the
run's mesh setting, shown as its placeholder. Apply writes the fields given and clears a fieldset left
empty; a kind change, or choosing a heat study, drops the settings the study no longer takes. Under the
fieldsets, a line gives the settings each part of a run will mesh with and where each comes from, for
example "Meshes: Electric h 0.5 mm (study) · Heat h 1 mm (study), curve tolerance 0.1 mm (run)"; a part
meshed with another study's settings names that study.

**Estimate on several meshes.** When a study's parts mesh at different settings, the estimate's size is
that of the largest mesh, and Studio adds each mesh: its parts, h, curve tolerance when set, tetrahedra
and nodes. A study on one mesh gives the estimate of version 14.

**Meshes and transfers of a run.** A run on several meshes lists, under its results, the meshes it used
(parts, element size, curve tolerance, nodes and tetrahedra; the study's own mesh is the one the maps
above lie on) and each field it moved between them: the field, the meshes, the method, and how many
target nodes lay outside the source mesh and how far. A conservative projection adds its totals per body
and over all bodies before and after the rescale, with both relative errors against the source; a
transient or coupled run adds how many transfers it made and the largest distance and errors over all of
them, the values shown being the last transfer's. The maps kept on another mesh (the potential on a
Joule run's electric mesh, the temperature on a thermo-structural run's heat mesh) have their own map
list. A map chosen there is drawn in the Graphics view under the result header, as a study map is. A run on one mesh shows none of this.

**What a run reused.** When the server reused stages of an earlier run ([stage 7d-2](cad_stage7d2.md)),
the run's time is followed by one line, for example "Reused 2 stages (took 91.5 s when computed) ·
recomputed 1 stage", and a closed list. The list has the stages taken from kept entries (a mesh by its
parts, a solve or factorization by its physics part, a transfer by its field and meshes) with the time
each took when it was computed, and the stages computed in this run with the reason: nothing was kept
with that key, a stage it depends on was recomputed, the kept entry failed its check, the stage is never
kept, or the run was asked to reuse nothing. A stage that is never kept (the run's last solve, which no
other stage reads, and a coupled loop) is computed in every run, whether or not an edit changed it, and
the line counts it apart ("computed every run: 1"): a run that computed only such stages, edited or
not, reads for example "Reused 1 stage (took 1.3 s when computed) · computed every run: 1". The time is what the stage cost when it
was computed, not a measured saving. A sweep shows each point's reuse in its table. **Run with nothing
reused**, beside **Run study**, runs the study with nothing reused. A run of the current model that
reused something has **Run again with nothing reused** in its list. The two records then compare as
equal in Compare, since reuse does not change a record outside its measured cost.

**Refusals.** Studio words the version 15 refusals from their code, parameters and path in English and
Korean:

- a study's `mesh`, `electric_mesh` or `heat_mesh` that a study of its kind does not take (any of them on a
  sweep, whose points use the settings of the study they run, an electric mesh outside a Joule study, a heat mesh outside a thermo-structural study, or beside its heat study,
  which is meshed with its own settings), keys other than the element size and the curve tolerance, a
  value that is not a number, or a value out of the run's range (an element size above 0 mm and at
  least the curve tolerance that mesh uses, its own or the run's; a curve tolerance above 0 mm and at most
  the element size of that mesh);
- `CAD_TRANSFER`: a field (temperature, Joule heat or thermoelastic heat) that could not be moved from
  one part's mesh to another's because a node lies farther outside the source mesh than the limit of the
  contract, with the node, its distance and the limit, and the advice to give both parts the same mesh
  settings or a finer curve tolerance on the coarser one; or two meshes that do not hold the same bodies.

### Temperature tables and coupled solves (version 14)

**Status: in Studio (stage 7b).** [Version 14](cad_document_v14.md) gives the electrical
conductivity, Young's modulus and thermal expansion of a material as a table against temperature, and
couples the electric, heat and structural solves through temperature.

**Temperature tables.** Under *Materials*, the electrical conductivity, Young's modulus and thermal
expansion of a version 14 model each have *Table…* (or *Edit table* when the property holds one). The
editor is a grid of temperature in K and value with *Add row* and a remove button per row (at least two
rows), and a plot of the table, linear between points. *Apply table* sets the table as one history entry;
*Use a number* replaces it by its first value. Empty rows are left out and a cell that is not a number is
named by its row before anything is applied; the reader checks the rest (2 to 64 points, temperatures
increasing in 1 to 5000 K, values in the property's range). A property that holds a table shows no number
in its field, and *Apply* on the material's other properties leaves the table as it is. A temperature
outside the table is refused when solving, not extrapolated.

**Coupling.** A Joule or thermo-structural study of a version 14 model has *Coupling*: the temperature
tolerance (K), the iteration limit and the relaxation of the coupled solve, and for a thermo-structural
study *Thermoelastic heat*, which feeds the structure's strain back into a transient heat solve. An empty
field takes its default (1e-6 K, 50 iterations, relaxation 1), a field at its default is not written,
and Apply records the change with the study's other edits. Studio says where a coupling has no effect: a
Joule study whose materials in use have no conductivity table solves as without it (the coupling is
kept for a table added later), and the thermoelastic heat over the steady heat is zero.

**Results.** A coupled run (`cad-joule-v3`, `cad-structural-v3`) shows its iteration history under
*Results*: a steady run's iterations with the temperature change and the conductivity or displacement
change of each, a transient run's count and last changes per time step, and a line saying how many
iterations it took. A structural run under a coupled Joule heat study shows the electric loop's history
first. A transient coupled run's *Bodies at this time* gains each body's Joule heat (and
thermoelastic heat) over the step ending at the time shown. With the thermoelastic heat, each body's thermoelastic heat per time step is listed (last,
smallest and largest), and a structural run with a table gives the range of the thermal strain over
the tetrahedra. These records are read in the families of version 13, so their temperatures, fields,
exports and summaries show as before; a coupled record compares only with another coupled one. A thermo-structural run
with the thermoelastic heat keeps its structure at every saved time of its heat study: its maps get a
*Time* slider, starting at the end time, and the stress range of the legend spans every time, so that
the colours compare between times.

**Estimate.** Before a coupled run, the estimate's time is for a typical number of iterations (8 for a steady coupled Joule run, 5 for another steady run, per time step 6 for a transient thermo-elastic run and 9 for a transient coupled Joule run or a thermo-elastic run whose heat study is one; the route gives the count), and Studio adds the time at the study's iteration
limit; a sweep with a coupled point gives that worst time for all its points. A first-order thermo-elastic run on one mesh, without temperature
tables of Young's modulus or the expansion and without Joule heat, factors its structure once and is timed so: its time is for 1.2 times the count, as the
estimate says, and grows with the number of time steps.
When the route's advisory memory is above the estimate's memory (a coupled run holds its parts at once,
and the direct solver fills more on compact bodies), Studio adds it as advice: "While solving it may use
up to about N MB". The figure of a large electric part is that of its factorization. One that takes long to factorize is
[solved by iteration](../galerkin/electric_steady3d.md#solving-by-iteration), and then uses much less: 302 MB on a cube of 172,127 tetrahedra. A thermo-elastic run that factors its structure once, as above, usually stays under the estimate's own memory, and Studio
adds nothing; it can pass it when it saves many times. When the route gives each solver path's figure (`memory_iterative_mb` and `memory_factor_mb`,
[contract section 15.6](cad_document_v16.md#156-size-and-memory)), Studio words them apart: the iteration's figure is
the use to expect when the iteration is accepted, and the factorization's is "about N MB", or, when it equals the
memory limit, "up to N MB if it factors within the limit, and often much less". That is a cap: a part of 215,000
second-order unknowns used 1.7 GB under a cap of 8,192 MB. Only the estimate's own memory refuses a run.
For a structural or thermo-structural study at second order, Studio asks the estimate route a second time for the same
study at first order and adds that answer's memory and time: "At first order: about N MB and T s", or that first order
would be refused too. When the second-order run is refused for a limit (`CAD_MESH_LIMIT`, too many unknowns or too much
memory) and the first-order one is not, **Solve at first order** sets the study to first order (one Undo step; a curved
study loses its curved edges with it). The refusal's words and code stay as they are. Every figure is the route's.

**The order a new structural study starts with ([version 16 section 29](cad_document_v16.md)).** **Add study** writes a
structural study on a part of version 16 at second order (`element_order` 2, straight edges), since first-order elements bend
too little; a thermo-structural study and a study of an assembly start at first order as before. (Studio saves every model it
opens at version 16, so a model that came in at an earlier version takes the new rule too; its existing studies keep their
order.) Until
something chooses, the run box says *Second order, if it fits: the first estimate, or the first run, chooses.* (this lives in
the page only: reloading, opening the document again or restoring it from browser recovery makes the order yours). The first
**Estimate size**, or the first **Run study**, which then estimates first (*Estimating first…*, with **Stop** in the bar), asks
at second order and, where that is refused, at first order. Where second order is over a limit (too many elements, too many
unknowns, too much memory) or would take longer than the 900 s at which a run is stopped, and first order fits, the study is set to first order by one edit of its own, which **Undo** takes back; the box says which reason it
was, with its figures, and that first-order results can be much too stiff in bending and their stresses too low (*Set to first
order: second-order elements would need about 1,562,552 unknowns, more than the 820,000 the solver takes. …*). The first run
then runs on the edited study. Where both orders are refused, nothing is chosen and the next estimate chooses; a table of Young's modulus on a structural
study is so, since the study solves no temperature to read it at. **Stop** during
the first run's estimate starts no run and chooses nothing; an estimate that fails otherwise (the connection, the worker's time)
chooses nothing and the run starts at second order. After the choice the order is never changed silently: a smaller size later
is refused at second order as before, with **Solve at first order**, which a second-order run refused on its mesh
(`CAD_RESULT_LIMIT`, too many unknowns or too much memory) also offers under the run. Changing the study's kind before
anything is chosen starts it anew: thermo-structural drops the order, structural writes second order again. Two computers can
choose differently for a new study (the time depends on whether PyAMG is installed, and the memory limit on the computer's memory); the document then
says which order, and at that order both solve the same system.

**Time warning.** Nothing is refused for its estimated time. When the typical time is over the study
time limit (900 s), Studio shows a warning under the estimate: it names that time, the limit and, for a
coupled study, the typical iteration count, and suggests a coarser mesh. For a study without a coupling the time is
an upper figure, as the estimate says, and the warning reads *The time, up to about 931 s, is over the study time
limit of 900 s*; a coupled study's time is for its typical iteration count and is called the typical time. For a sweep it names the points
whose time is over the limit and gives the longest of their times; the time of all the points together
is not limited. The warning does not
disable *Run*: a run that takes longer stops at the limit. A worst-case time over the limit is only in
the estimate's words.

**Refusals.** Studio words each new refusal from its code and parameters in English and Korean.

- **Tables.** A table that is not a number or `kelvin` then `values` of 2 to 64 points, a point that is
  not a number, a temperature outside 1 to 5000 K or not above the one before it, and a value outside the
  property's range are named by the material, the property and the point.
- **Coupling.** A coupling on a study kind that takes none, a field the kind does not take, and a field
  of the wrong type or outside its range (temperature tolerance 1e-12 to 1 K, iteration limit 1 to 200,
  relaxation above 0 and at most 1) are named by the study and the field.
- **Solves.** A temperature reached outside a table names the body, the temperature and the table's
  range, and says the property is not extrapolated; a table in a study that solves no temperature names
  the study; a reference temperature outside the thermal expansion table says so; a coupled solve that
  does not converge gives its iteration count and last changes (and the time step of a transient run);
  a heat capacity at constant strain that is not positive names the body and the value found.

### Assemblies (version 13)

Status: in Studio (stage 7a), with meshing and runs, opening a STEP file's assembly tree as an assembly ([version 16](cad_document_v16.md) section 4.2), and adding a file to an open assembly (section 27). The [version 13 contract](cad_document_v13.md) adds assemblies:
instances of part definitions, each placed by a rigid motion and positioned by `fixed`, `mate` and
`concentric` constraints, with materials, conditions and contacts per instance.

**Adding a file to an assembly (version 16 section 27).** With an assembly open, **File › Import CAD file…** (or
**Add part from file…** beside *Add instance*) adds a STEP or IGES file to it in one **Undo** step. A file with an
assembly tree offers *The file's parts, added to this assembly*: its part definitions and instances, each placed where
the file places it; otherwise the chosen solids become one new part definition, where the file draws them, each offered a repair or acceptance as in a part import. Each new
instance is held by a `fixed` constraint, which holds its place and is no structural support: delete it to place the
instance by mates. A file's text is held once: the same file again gives instances of the part definitions it already
made, and an instance that would stand exactly on one of the same part is set beside it along x by 1.1 times its
width, and by that step again while the place is taken (a third copy goes past the second); the notice says the distance. The notice names an enclosure the assembly holds, since it encloses its
own part only. With a part open, *This part and the file as a new assembly* opens a new model: the part as an assembly, then
the file's parts added in one **Undo** step, which leaves the new assembly with the part alone. The add is refused before anything is read when an occurrence mirrors or scales,
the files would hold more than 10 MiB, or the assembly would pass its limits (64 instances, 32 part definitions, 256
bodies), with the counts after the add.

**Instances and constraints.** An assembly opens with its panels in place of the feature tree, its placed
bodies in the 3D view (a pick names the instance and the face; the face list names each face's instance first, by its name, such as *left · Face 166 · plane at z = 5 mm*), and the bodies list showing each
instance body with its part's settings overridden by its own. The bodies list, the *Bodies shown* choices and the results tables name an
instance body by its instance first, its ID after it in brackets, such as *left (inst3:body2)*; the ID alone is what is saved, exported and matched. The inspector lists its instances (name or ID, part,
placement in words, and the other instances that share the part) with *Add instance* of a part and
*Delete*. The selected instance's placement is edited as a translation in the model's unit and a turn
about an axis in degrees, written in its one form (a turn of 270° about z is written as 90° about −z);
the assembly is solved again after it, so only free motions change (when the constraints undo the whole move, Studio says nothing moved). Picking an instance in the list selects it for these edits. *Length unit* changes the unit of the whole assembly in one edit: every part's lengths, the instance translations and the mate offsets; every face reference, and so every condition, stays as it was. *Replace part* (offering the new part's same-named faces as candidates: from the worker's last reply, or, for a part no instance shows yet, from a replay of that part definition alone)
and *Duplicate its part* act on the selected instance, and before a part edit Studio names every instance it will change.
*Assembly constraints* lists `fixed`, `mate` (with its offset) and `concentric` constraints; a mate or a
concentric constraint takes the two faces selected in the view, which must be on two different
instances, and `fixed` the selected instance. The solve's diagnostics are shown under the list, and the
faces to confirm after a part edit or a replacement are listed with their reason and candidates, each resolved
by *Use the selected face*; Studio never chooses a face for the user.

**Contacts after a replacement (stage 7c).** *Replace part*, and *Replace…* beside each STEP file the
model keeps (in an assembly, through the part edit of that part definition), match the touching pairs
before and after by their geometry: the worker gives the patch of each contact (worker protocol 10), and
each pair is listed as kept, remapped, changed, ambiguous, appeared or gone, with the state the next run
will use and both areas. A remapped pair keeps its `separated` state under its new body IDs, in the same
history entry. Changed and ambiguous rows come first, each with *Keep separated* and *Make bonded*; on
opening a document, an interface entry whose bodies no longer touch is listed as inert, with *Remove*.
While any row is unconfirmed, the study panel and the steady heat run show `CAD_CONTACT_UNCONFIRMED`,
naming the state each pair will use; it never blocks the run, and the run's record keeps the pairs in
`unconfirmed_contacts`, which Results shows. Saving with unconfirmed rows asks first. Before *Replace…*
changes a file, Studio lists both texts and checks that every import still reads its solid. The same
solid at the import's number is kept, even at a changed size. When the new file numbers its solids
differently (the same parts written again, for example), an import is remapped, in the same history
entry, to the new file's solid with the same product names and placement, or, among several, to the
one whose volume and centroid match the old solid's; Studio says which number each import now reads.
A remapped import's faces are numbered anew, so its conditions list them to pick again, and a fillet or
chamfer on its edges refuses the replacement. A file whose solids cannot be told apart that way is
refused in words that name the new file's solids of the same name, and nothing changes. Each step's flags
are kept in its history entry, so Undo and Redo bring them back with the document. Limitations: the
flags are not stored in the document, so a reopen cannot flag an unconfirmed changed row or a dropped
`separated` entry again; the browser check
does not drive the prompt before saving (a native dialog); these steps have been run on Linux only, not
on macOS or Windows.

**Result names.** Runs save the result names of version 13 (`cad-steady-heat-v4`, `cad-transient-heat-v2`,
`cad-electric-v2`, `cad-joule-v2`, `cad-structural-v2`, `cad-sweep-v2`). Runs saved under the earlier
names have the same shape and open, show and export as before, and a run of an earlier name compares
with a new run of the same study kind.

**Refusals and notices.** Studio words each new refusal from its code and parameters in English and
Korean.

- **Placement.** An assembly that is not fully placed gives its degrees of freedom left and, for each
  instance that can still move, its free motions (moving along an axis, turning about an axis through a
  point in mm); conflicting and redundant constraints are named. Stored placements that no longer
  satisfy a constraint give the residual in mm and degrees, and a mate whose faces are not found touching
  names its faces.
- **Faces and limits.** A constraint face whose surface does not suit the constraint (a mate needs a
  plane, a concentric constraint a cylinder or a cone) names the face and its surface. Too many
  instances, part definitions or bodies give the count and the limit.
- **Instances.** Overlapping bodies of two instances name the instances to move apart; bodies that press
  into each other by a hair are named as a contact the kernel cannot mesh. Deleting a part definition or
  an instance that something uses names its users.
- **STEP.** An assembly is not exported to STEP in this version: File › Export STEP refuses it before
  any request and says to export each part from a part document of its own.
- **Notices.** After an assembly edit Studio lists, as they apply, the instances a part edit changed,
  the body and contact settings dropped, the faces to confirm, and the contacts that appeared (bonded)
  or no longer touch.
- **Results.** An assembly's runs are read, shown, saved, opened and restored from browser recovery as a part
  document's are: steady heat, transient heat, electric, Joule heating, structural and thermo-structural at either
  element order, and sweeps. Studio's readers take the record's `instances` (only for an assembly, right after
  `document`, equal to the document's own), faces and contacts named with their instances
  (`inst4:body3/extrude2/…`, `~inst4:body3|inst5:body3`), and each instance body's material from its part's entry
  and its own ([version 13 section 10](cad_document_v13.md#10-studies-runs-and-results)). A record whose
  `instances` is missing, out of place or different from its document's is refused, as is a part document's record
  that has the key. Before this, Studio refused every record of an assembly ("Invalid heat result."), so an
  assembly's results could not be seen.

### Parameter sweeps, comparison and export (version 12)

Status: in Studio (stage 6c). The [version 12 contract](cad_document_v12.md) adds sweeps (one
study run over 2 to 16 values of one parameter of the model), the comparison of two runs, exports of the
mesh and the results, and size limits known before a run.

**Sweeps.** For a version 12 model *Add study* also offers *Parameter sweep*. A new sweep runs the first
study of the model (or the steady heat) over the first length of the model at half, once and twice its
value. Select it to choose the study it runs, the parameter (any dimension of a sketch, numeric feature
field, material property, condition value except a mesh size, or a body's heat source, each shown with
its current value and unit) and the values: typed, separated by commas, or written by *Even spacing* or
*Logarithmic spacing* from a first and a last value and a count, rounded to six significant digits.
Studio sorts typed values into increasing order and says so, and refuses a repeated value or fewer than 2
or more than 16 values before any edit; the list shows each sweep as its name, study, parameter and
values.

**Running a sweep.** *Run study* runs a sweep as a job like any study; the line under it reads *Point k of
n* before the running point's phase, and *Cancel run* ends the sweep, keeping the points that finished.
For a version 12 model *Estimate size* asks the server, before any meshing, for the
tetrahedra, nodes, memory and time of the selected study at the mesh settings shown, against the
server's limits (for a sweep, the largest point and the time of all of them), or for the refusal the run
would give before meshing. They are upper figures and are worded so (*Up to about …*): before meshing the
server takes 1.86 times the tetrahedra it expects, so that a run is not refused late, and a run usually needs
less (on NIST CTC-01 at 40 mm about half the tetrahedra). The time of a study that solves once on one mesh, and the memory
of its first-order structure, are for 1.2 times that count. The line names the count and the factors: *The tetrahedra and
nodes are 1.86 times the count before meshing, about N tetrahedra (the safety factor); the time is for 1.2 times it, the
memory for 1.2.* Once **Generate tetrahedra** has made
the mesh at these settings, the estimate also gives that mesh's own tetrahedra and nodes, which a run meshes the same
way; the figures above it, and what they refuse, stay the estimate's
([version 16 section 21.2](cad_document_v16.md#212-the-count-before-meshing)). The second-order unknowns
added for a second-order study are not an upper figure and stay *about*.

**Compare with twice the size** (offered once: with a study's estimate on screen, beside its *Run study*, only there, for that study; otherwise beside the steady heat's) asks the same at the run's size and at twice it, in one request: the CAD worker reads the
model once for both, so the two take about as long as one estimate (about 7 s on NIST FTC-11 against about 11 s asked
one at a time), and the request shows in the status bar with Stop. Each size gets its line. When the larger size's
tetrahedra are under 90 % of the smaller's, the page says by how much and offers **Use** that size, which fills the mesh
size; otherwise it says that the curved surfaces set the mesh here and a larger size changes little (on NIST FTC-11 the
estimate at 4 mm is larger than at 2 mm, and the meshes have about the same count). It never suggests a size from
the estimate's direction alone. A size the run would refuse is named with its reason, and the sizes are then not
compared.

**Sweep results.** *Results* lists a sweep run under *Study runs* with the others. It says how many points
finished, were refused or were cancelled, plots one summary value (chosen from every name the points
have, with its unit) against the parameter, a refused point breaking the line, and lists the points: the
value, the status, the chosen value or the refusal worded on that point's own model, and the mesh size.
*Run this point* runs the sweep's study on that point's model as an ordinary run, which then appears in
Results with its fields (a sweep of the steady heat offers no such run). *Download table (CSV)* saves the
sweep's table as `<model name>-<sweep ID>.csv`. A summary name that has words (a modes run's
*Frequency of mode 1* and *Mass of the solved bodies*, the largest von Mises without nearly flat elements) reads in
those words, in the page's language, in the choice, the graph's title and the table's column, with its key shown when
the pointer rests on it; a name without words shows its key, and the CSV keeps the keys.
A 3D model's session keeps its sweep runs beside its other runs, and writing then reading it gives back
the document and every record exactly.

**Comparing two runs.** In a version 12 model each study run in *Results* (other than a sweep) offers
*Compare with…* the earlier runs of the same kind of study. The table gives every summary value of the
two runs with its unit and the difference, this run minus the other. When both runs keep their field
maps on the same mesh, a difference map of the temperature, the potential or the von Mises stress is
drawn on the surface over a range symmetric about 0 (red where this run is higher), in the Graphics view under
the result header (*Run 2 − run 1 · Temperature*); on different meshes,
or without maps, Studio says why and shows the table only.

**Exports.** In a version 12 model each study run in *Results* (and the current steady heat run) has a row
of *Export* buttons, above its maps, each downloading a file named `<model name>-<study ID or steady>.<extension>`: the summary as
CSV and, for a transient heat part, the time series as CSV, both written in the browser from the run;
and, from the server, the mesh as Gmsh MSH 4.1 and the results as VTU (a ZIP of one VTU per saved time
and `fields.pvd` for a run that keeps a map per saved time; one VTU for a thermo-structural run without
coupling, which keeps one map) for a run that keeps its maps, and a reproduction bundle (a ZIP of the document, the
run and a manifest). A server without the optional extra `simcase[export]`, a run without maps and a name
the MSH format refuses are said in words.
A run that carries its measured cost shows how long it took and its peak memory where the server could
measure it; this is not part of what the run means, and a run is current or earlier as before.

**Refusals.** Studio words each new refusal from its code and parameters in English and Korean.

- **Comparison.** Two runs that are not of the same kind of study cannot be compared; runs on different
  meshes, or a run without field maps, compare by their summaries only, and Studio says why.
- **Exports.** A result file without the optional extra `simcase[export]` on the server, a run without
  field maps, and a face or body name that the MSH format does not allow are each named.
- **Memory.** A run whose estimated memory, before meshing or from the mesh, exceeds the server's limit
  for one run gives the estimate and the limit in MB.
- **Sweeps.** Deleting what a sweep varies or runs (a dimension, a feature, a material, a condition, a
  body's settings or a study) names the sweeps; a sweep's missing study or parameter, a sweep that would
  run another sweep, a value list that is not 2 to 16 distinct increasing numbers, and a value outside
  the range of the field it is written to are named at the sweep, with the value's position.

### Linear structures and heat to structure (version 11)

Status: in Studio (stage 6b). The [version 11 contract](cad_document_v11.md) adds elastic
material properties, structural conditions on faces (supports and loads), and two study kinds: static
linear elasticity, and the same loaded by the temperature of a heat solve (thermal stress).

**Materials and structural conditions.** For a version 11 model each material row also takes a
Young's modulus (Pa), a Poisson's ratio and a thermal expansion coefficient (1/K), optional like the
version 10 properties and applied with them as one Undo step. A version 17 model adds an optional **yield strength**
(Pa), which only a buckling study reads: it compares each body's stress at the first buckling load with its own
material's yield strength. An empty field a buckling study needs (Young's modulus, Poisson's ratio) says *needed by*
the study, as for a natural-frequency study. The conditions on selected faces offer
the structural kinds: a fixed support, a prescribed displacement, symmetry, a pressure (Pa, positive
into the solid) and a total force (N, spread over the faces). A prescribed displacement takes its x, y
and z components in the model's unit; an empty component is free, and when all three are 0 Studio
offers a fixed support instead. A face holds one structural condition beside its thermal, electric and
mesh size conditions, with its own Remove; covered faces are refused for a structural kind as for a
thermal one. A structural condition's value reads as its components (`x 0.25 mm, z −1 mm`), its
pressure or its force vector.

**Structural studies.** A version 11 model also offers *Structural* and *Thermo-structural* studies.
A thermo-structural study takes a stress-free temperature (K, 293.15 K for a new one) and the
temperature that loads it: the steady heat of the thermal conditions, or a transient heat or Joule
study of the model at its end time. Its line in the list reads, for example, *Hot wall ·
Thermo-structural · stress-free at 293.15 K, loaded by the steady heat*. A kind change keeps both for
the session, as it keeps a time grid. When touching bodies are set as separated, a structural study
says before the run that they pass no force and may move into each other under load; the result
reports how far. A running structural study shows *Solving the structure* after meshing (and the heat,
for a thermo-structural one).

**Structural results.** *Results* lists a structural run under *Study runs* with the others. It
shows the reaction of each support (the force the support exerts on the solid, as a vector and its
size; a support and a load are named by their kind and ID, such as *fixed support (bc9)*), the applied force of each load, the force balance relative to the sizes of those forces (and of
the thermal load, for a thermo-structural run) and the gap between the work of the loads and the work
of the stresses relative to the larger work (the solve refuses either above 10⁻⁹),
and per body the largest displacement, the largest von Mises stress, the principal stress range and,
for a structural study, the strain energy. A thermo-structural run first says which temperature loads
it (the steady heat, or its heat study's end time). When separated bodies touch, the run says whether
they overlap under the load and by how much, since this version passes no force between them. The map
starts on the von Mises stress, drawn on the deformed shape; the largest and smallest principal
stresses share one colour range, and the displacement and, for a thermo-structural run, the load
temperature are maps too. The deformation scale is automatic (the largest displacement drawn as 5 % of
the model's diagonal), can be typed (1 is true scale) and is not saved with the model.
**Bodies shown** works on every study map as on the steady heat field: structural and thermo-structural maps,
transient heat maps at each saved time, and the temperature and potential of electric and Joule runs. Leaving a
body out (an air region around a part, for one) draws the boundary of the bodies left, built from the run's kept
field. Each stress there is, at first order, the volume-weighted mean over those bodies' tetrahedra only, the rule the
run's own surface uses over all of them, so a soft body no longer pulls down the stress on a part's faces; a run read
at the nodes takes each vertex's own body's row of its nodal stress, so hiding a body changes no colour of the others,
and the bar ends at the shown bodies' nodal values. With every
body shown, the map is the run's own surface; with one body of a one-body run, the surface built this way equals
it value for value. A partial map is coloured over its own range, and the legend gives the whole run's range
beside it. Leaving every body out asks for one. A node an insulating body holds has no potential and is drawn
grey.
A 3D model's session keeps its structural runs beside its study and steady heat runs, and writing
then reading it gives back the document and every record exactly.

**Refusals.** Studio words each new refusal from its code and parameters in English and Korean.

- **Supports.** A group of bodies without a support on an exposed face is named and told to add a fixed
  support, a prescribed displacement or a symmetry face; separated bodies each need their own, while
  bodies in contact (version 17) can hold each other through the contact once one of them is supported. When the supports still leave a rigid motion free, Studio lists each free motion:
  moving along an axis, turning about an axis (through the point in mm when the run gives it), or a
  combined turning and moving.
- **Symmetry faces.** A symmetry face that is not flat, or not normal to the x, y or z axis, is named
  with the reason; for the second Studio suggests a fixed support or a prescribed displacement instead.
- **Meeting supports.** Supports that meet at an edge or a point and hold one displacement component at
  different values are named by their faces.
- **Materials, studies and ranges.** A missing Young's modulus, Poisson's ratio or thermal expansion
  coefficient names the body, the material and the property. Deleting a heat study that a
  thermo-structural study uses names the studies that use it; a heat study that does not exist, or is
  not a transient heat or Joule study, is named at the study. A prescribed displacement without any
  component, and each new value out of its range, say what the field takes.
- **Balance.** A structural solution that fails its force balance or work check gives the error.

### Steady heat on a CAD extrusion

Assign a fixed face temperature, set **Thermal conductivity** in W/(m·K), then choose **Run steady heat**. The solver uses the named tetrahedral mesh at the size in **Volume mesh**, uniform conductivity throughout the body, a uniform **Volumetric heat source** in W/m³ (default 0) and insulated unspecified faces. Each result lists the temperature interpolated at the centre of the bounding box (when inside the body) and the heat rate in W through each fixed face. A positive rate leaves the body. **Show temperature field** displays that run's own surface and temperature scale.

For a 20 × 10 mm XY sketch with 300 K at the extrusion start, 320 K at its end and conductivity 10 W/(m·K), run at a depth of 5 mm, edit the depth to 8 mm, and run again. The central temperatures are 310 K. Outward heat at the start is +8 W and +5 W respectively, with the opposite rate at the end. Choose **File → Save As** after the second run. Opening the project restores the current CAD document and both results. Use **Recompute saved inputs** on a result to replace that result using its own geometry, temperatures, conductivity and mesh size. Recomputing the 5 mm result keeps the current model at 8 mm. A study run listed there is run again from Studies; its **Recompute saved inputs** is off.

For a plate with uniform internal heating, enter 8,000,000 W/m³, use 5 mm depth and keep the two cap temperatures and conductivity above. The analytical centre temperature is 312.5 K. The cold cap releases 12 W, the hot cap supplies 4 W, and their net outward rate equals the 8 W generated inside the plate. Reduce the target size from 3 to 1.5 to 0.75 mm to compare saved fields. A single probe can approach its reference unevenly. The fixed-face reaction rates can already satisfy the balance on the coarse mesh.

The CAD session uses version 2 for saved heat results. Zero-source results keep their `cad-steady-heat-v1` format. Positive-source results use `cad-steady-heat-v2` and store the source density and total generated power. Each stores its CAD commands and fixed temperatures, settings, mesh key, centre probe, signed face rates and solver versions. A full result includes the absolute volume mesh, float64 nodal temperatures in K and its display surface. The existing 16 MiB session limit and ten-run limit apply. If Save offers to omit a field to fit the file, its inputs and scalar results remain available for recomputation. The heat endpoint is `POST /api/model3d/cad/heat` with `doc`, `h_mm`, `conductivity` and optional nonnegative `heat_source_density` in W/m³.

## 3D models (experimental)

For a step-by-step walkthrough of both 3D cards, from a picked face to a saved project, see the
[3D tutorial](studio_3d_tutorial.md).

Status: **experimental.** The Library's group **3D models (experimental)** holds the card **Via in a
layer stack (3D heat)** (`layer-stack-3d`), beside the application cards, not among them. It is a 3d
component in µm over a 200 × 200 µm domain (z from 0 to `500 + t_ox + 100`, 610 µm, so its top
follows the stack and `z1` stays the top face when `t_ox` changes): one `layers` feature `stack`
(substrate 500 µm of Si, k = 130 W/(m K); oxide 10 µm of SiO2, k = 1.4 W/(m K); top silicon 100 µm of
`Si (top)`, k = 130 W/(m K)) and a later box `via` (x and y in [90, 110] µm, z in [500, 510] µm, Cu, k = 400 W/(m K)) through
the oxide. Its geometry holds the design's two parameters: `t_ox` = 10 µm, the oxide's thickness and
the via's height (z from 500 to `500 + t_ox`), and `via_w` = 20 µm, the via's width (x and y from
`100 - via_w / 2` to `100 + via_w / 2`), so the via always crosses only the oxide. The oxide's
thickness field reads *= t_ox (10 µm)*; the via's row still reads *20 × 20 × 10 µm*, the size the
server's check evaluates. The via is square here: *Square via: a box through the oxide, in a layer stack · Preset: heat source 1e12 W/m³ in Si (top) (4 W)*
(the server's check gives Si (top) 4,000,000 µm³, so 4 W). The top silicon has its own material, `Si (top)`, with the properties
of `Si`, only because a heat source names a region by its material today (a layer or feature name such
as `stack.top` is not a region of the heat kind). Its physics is Heat transfer (3D): 300 K on `z0`, a
heat source of 1e12 W/m³ in `Si (top)` (4 W in all), every other outer face insulated. The source is a test value (it heats the card to
about 1178 K); the 2 mW hot-spot variant is a later card. Choosing the card adds the 3D model to the tab; the workspace and
multiphysics models stay as they are, and the card of another model returns to it. The 3D model is
meshed by **Mesh 1** and solved by **Run** (below). A 3D model opened from a session file is headed by
its card's title, else its document's `name`, else the file's name.

A 3D model that meshes through meshloom (every route but extrude: the layer stack card's prisms, the via card's
builder cylinder, boxes and general shapes) cannot be meshed on a server without meshloom, which is no simcase
dependency. The model's check then says so before **Run**, in the engine's own words (the run's and `simcase
validate`'s, with its advice for a plain box), and Messages adds *Restart Studio once it is installed.*; the view
stays. A model of a lone `layers` feature takes the extrude route and runs without meshloom, so its check passes.
A meshloom installed without its compiled kernel is said the same way, in Studio's words.

The group's second card, **Copper via through a slab (3D heat)** (`via-slab-3d`), is a 3d component in
m over a 2 × 2 m domain (z from 0 to 1 m), background `slab` (k = 1 W/(m K)), with one cylinder `via`
(r = 0.3 m at the x–y centre, through the whole slab, `copper`, k = 100 W/(m K)): meshloom's
`via_in_slab` builder shape ([builder shapes](geometry_engine3d.md#cylinders-and-spheres-in-builder-shapes-slice-3)).
Its physics holds 300 K on `z0` and 301 K on `z1`, every other outer face insulated. Its tree reads
*1 Cylinder via* · *r 0.3 m · z 0–1 m* and *Form result* · *2 regions · 9 faces*; the view draws the
shape for display (the names of a curved face such as `via.side` add *Shape drawn for display; the
mesh follows it to within its size*).
Mesh 1 and Run take it as they take card 1. Beside the run's own *Heat rate through z0*, the run's
values show *Expected heat rate 31.99 W (parallel formula)*: Q = ΔT/L · (k_v·πr² + k_s·(A − πr²)),
computed from the run's document (A and L the domain's area and height, r the cylinder's radius, k_v
and k_s the copper's and the slab's conductivity, ΔT from the fixed temperatures on `z0` and `z1`).
The line is shown only where the formula applies (one cylinder through the whole slab height, fixed
temperatures on exactly `z0` and `z1`, no heat source, every value a number or a quantity); otherwise
there is no line. The run's 31.75 W is below it because the drawn and meshed cylinder is an inscribed
polygon. A project holds one 3D model: while it holds one from
card 1, the Library's card 2 reads **Open model** (and the other way round), and a click asks first:
*Open Copper via through a slab (3D heat)?* names the held model (*This project holds Via in a layer
stack (3D heat); a project holds one 3D model.*) and what is dropped, from the
state Studio holds: *Replacing drops Via in a layer stack (3D heat) from this project: its document and
its 1 run.*, then *It is not saved to any file, so all of it is lost unless you save first.* (or *It has
changes since the last File › Save to study.json; …*, or *It is saved in study.json with no changes
since.*, or, after a save over 16 MiB that kept some maps out, *It is saved in study.json without the
surface maps of Run 1; if you replace this model, reopening that file gives Run 1 with values only, and
Recompute brings its map back.*), that *Browser recovery keeps its last copy; Library › Continue where you left off brings it back.*, and that the other models stay as they are.
It offers **Save and replace** (File › Save, then Replace once the 3D model reads saved in the file;
over 16 MiB it waits for the size question, and Keep's file, which names the runs it holds without
maps, counts as saved; when the save ends without writing, Cancel included, *Not replaced: the project
file was not saved.*), **Replace without saving**, **Open in a new
tab** and **Cancel**. Open in a new tab opens
`/workspace?card=via-slab-3d&fresh=1`: a new tab whose own project starts with that card. Nothing is
restored into it: it offers no browser recovery and writes none (*This tab was opened for one 3D
model: it offers no browser recovery and keeps none.*), so the recovery of the tab it came from stays
as it is. After Replace the project is no longer the file it came from: the header reads *Copper via
through a slab (3D heat) · not saved to a file · …*, named after the new model, until it is saved. After
Replace, Messages' **Undo** brings the earlier 3D model back with its run records, its project name
and project file in one step (recompute a run to cut or probe it); the
project's other models, their runs and the browser recovery record are not touched. The project file names the card (`layer-stack-3d` or
`via-slab-3d`), and Export › Model with runs suggests the card's file name
(`copper-via-through-a-slab-3d.json`).

**The tree** (design §5.2, for this step). Each row's accessible name is its label alone (*Mesh 1*),
and its note (and a problem) is its description, so a screen reader or `getByRole('treeitem', {name: 'Mesh 1'})` finds it
by the words shown. The group **Component 1 · 3D · µm** holds **Parameters**
(beside it the parameters, *t_ox = 10 µm · via_w = 20 µm*; every note and label shows µm, while an
input keeps what was written, *10 um*; the Names box and the Faces list read *Face 4 · z = 510 µm*, *area
400 µm²*), **Geometry 1** with **Domain** (each axis's range, *x 0–200 · y
0–200 · z 0–610 µm*; card 2 *x −1–1 · y −1–1 · z 0–1 m*; or *x 0–200 · y 0–200 µm, z from the
features*), the features numbered in order (later
wins: *1 Layers stack* · *sub · 0–500 µm · oxide · 500–510 µm · top · 510–610 µm (covered in part by 2
(via))*, each layer's z range as written or, for a parameter such as `t_ox`, as the check evaluated it; *2 Box via* · *20 × 20 × 10
µm*) and **Form result** (*4 regions · 22 faces*, from the server's check), **Materials** (*Si ·
Si (top) · SiO2 · Cu*), **Heat transfer (3D)** with **Thermal conductivity** (*from Materials*), each
**Fixed temperature N** (*z0 · 300 K*), each **Heat source N** (*Si (top) · 1e12 W/m³*) and **Insulated**
(*every other outer face*), **Mesh 1** (*size 40 µm · Estimate 7,900 tetrahedra · about 5 s*, the server's
estimate), **Study 1 · Steady** and **Results** with the kept runs. The coverage words come from the exact complex: *covered in part by 2 (via)*, or
*covered by 2 (b), 3 (c); adds no region* when later features take all of it. Geometry 1 offers **Add feature** with **Box**,
**Layers**, **Extrude**, **Cylinder** and **Sphere**. A new extrude is a rectangle over the middle
half of the domain's x and y, between its quarter z levels. Its form has the **profile** chooser
(*Rectangle*, *Trapezoid*, *Polygon*), the profile's own fields, **zmin** and **zmax**, the material
and an optional element size. A rectangle has *profile x*, *y*, *w* and *h* (its lower-left corner and
size); a trapezoid *profile cx*, *y*, *w*, *w_top* and *h* (the contract's fields; an empty *w_top*
is left out and means *w*); a polygon a vertex table, *vertex N x* and *vertex N y*, with **Add
vertex** and **Remove vertex N** (3 to 12 vertices). The dimensions and coordinates accept numbers, quantities, parameters and expressions. Changing the profile keeps the corner box of a
profile written in numbers. Studio's guards are scale-free: *w*, *h* and *w_top* above 0 (*Pad
profile w must be greater than 0 mm.*), zmin < zmax and, for a polygon written in numbers, no two
edges that cross or touch (*Polygon edges 1 and 3 cross or touch.*). There is no window and no
minimum size, and an extrude's extent against the domain is the engine's: it clips the extrude, and a
part outside reads *outside the domain; adds no region*. The row reads *2 Extrude pad* · *trapezoid
4 / 2 × 3 · z 0.5–2 mm* (bottom width / top width × height), *rectangle 3 × 2 · z 0–1 mm* or
*polygon, 5 vertices · z 0–1 mm*. A polygon's `edges` names opened from a file are shown read-only
and fix its vertex count. If a file has no usable polygon coordinate pairs, Messages shows the server's refusal. Choose Rectangle or Trapezoid to replace that profile. A circle profile opened from a file is shown read-only as *circle (not
taken)* with the engine's refusal in Messages, and choosing a profile replaces it. An extrude's
faces carry its part names: `pad.bottom` and `pad.top`, a rectangle's or trapezoid's sides `pad.y0`,
`pad.right`, `pad.y1` and `pad.left`, a polygon's `pad.e1` … or its edge names; a sloped side reads
*Face 17 · sloped side* in the names panel. A trapezoid or polygon extrude beside a cylinder or sphere on
the general route is refused in the engine's words, at the extrude
([extrudes](geometry_engine3d.md#extrudes-slice-2)). A new cylinder runs through the whole domain height at the x–y centre, with r
a quarter of the smaller x–y extent; a new sphere sits at the centre, with r a quarter of the
smallest extent. Cylinders and spheres are taken in meshloom's builder shapes (one cylinder through
the slab, one sphere, concentric spheres) and, among boxes and layers, on the general route; whether
the model is taken is the check's answer, in the engine's words ([builder shapes](geometry_engine3d.md#cylinders-and-spheres-in-builder-shapes-slice-3),
[general cylinders and spheres](geometry_engine3d.md#general-cylinders-and-spheres-slice-5)).
A cylinder row reads *r 0.3 m · z 0–1 m*, a sphere row *r 0.3 m*. A centre or radius against the
domain is a combination: only the server checks it, and its refusal is not a range sentence. A
cylinder across a domain side, or touching one along a line, reads Studio's suggestion, computed from
the side and r: *Cylinder via crosses the domain side x = 1 m. Keep cx < 0.7 m (cx + r < 1 m): cx = 0.6 m
leaves one element size (0.1 m) to the side; cx = 0.69 m forms. Or r < 0.2 m: r = 0.1 m leaves one element
size (0.1 m) to the side; r = 0.19 m forms.*, with a button per named value (**Use cx = 0.6 m**, **Use cx =
0.69 m**, …) that sets the field (one Undo step). The first value of each field leaves one mesh element
size between the cylinder and the side, where there is room. The bounds are strict (the engine refuses a cylinder that touches
a side), inside only (beyond a domain side the cylinder would leave the model), and a value is named
only after the server's check has formed and estimated the mesh with it (a two-significant-digit value
one step inside the bound, up to three steps). The engine's sentence (*cylinder 'via' crosses the side
domain.x1 …* or *… touches domain.x1 at one line …*) and its code are under Details, after a first line in the
page's own words, *Cylinder via in Component 1 crosses the domain side x = 1 m.*, under **For support**: the
code, the path (*geometry.components.c.features[0]*) and the sentence. A feature's settings have **Move up**, **Move down** (also Alt+Up and Alt+Down on its
tree row), **Duplicate** and **Delete** (*via deleted; Undo restores it.*). A deleted feature takes, in the same edit, the
`mesh.controls` entries that select it (by its name or `{"feature": id}`; an entry that selects it with
others, `{"any": [...]}`, stays for the others), and a component left with only a layers feature loses the others too, as that route takes none; the notice then counts
them and says why, and one Undo brings back the feature and the entries. A renamed feature's entries follow its new
name, and so do, in the same edit, the other names of it, at the places where a reader takes a face or region name
(the list `NAME_PATHS` of workspace-model3d.mjs, held against `slot_table.json` by a test): the keys of the physics
maps of boundary or region names (*via.z1* becomes *post.z1* in `prescribed_temperature`, `heat_source_density`,
`supports`, `traction` and the others, in every physics entry), the values that name faces or regions (a conductor's
`region`, a bolt's `between`, a list of faces or ports), the named selections and the `boundary_tags` selects that
list it or are `{"of": "via"}`. The names of the physics' own items (a motion, a conductor, a contact, a bolt, a load
case) and the physics' own words (`fixed`, `ground`, a spring's `between` of links) stay, whatever the feature is
called. A name that only shares its start (*via_2*) and a selection named like the feature are not the feature's; a
plain *via* also stays when it, or the new name, is a region, a layer's region (a layers feature *silicon* over a
layer of silicon: *silicon* names the layer's region), a selection, a tag or another feature's id, as it then names
that; the engine refuses a name left so, where following it would change what it names. A feature with an `id` of
its own keeps the names under it, and one Undo brings back all the old names. A feature is not renamed *background*,
*void*, *domain* or a face tag of the domain (*x0* to *z1*, *left*, *right*, *bottom*, *top*), and a feature other than a
layers feature not the name of a selection or a boundary tag: the engine gives those names to something else. When the
renamed feature's region shared its name with another region (a box *SiO2* beside a layer of SiO2), the per-region
values of that name (`heat_source_density`, `material_axes`, the initial fields, `narrow_ducts`, `porous_regions`) are
given to the new name too, with the same value, so each region keeps what it had, and the notice says so; a region
string (a conductor's or a motion's region) cannot name both and is named in the notice instead. A layer whose region
is its material, moved to another material while another region keeps the old name, is split the same way when the new
name is a region of its own, and otherwise (another region's name, or void) the notice says the values no longer reach
the layer. The values that belong to the old material (`material_axes`, `narrow_ducts`, `porous_regions`) are not given
to the layer's new material: the notice says they no longer reach the layer.
A renamed layer carries along the names under it (*stack.oxide.via.x0* becomes *stack.ox.via.x0*, in the physics,
the selections, the boundary tags and `mesh.controls`); its region, its own or its material, is not its name and
stays. Names elsewhere (`results`, a name the list does not hold) are left as written. An edit that would leave an
entry selecting nothing, which the engine refuses, takes it along in the same edit, and the notice says so (*via is void now;
Undo restores both. The mesh control that selected via went too: nothing of via is left.*): a feature made void takes the
entries that select it; an entry `{"material": "Cu"}` goes with the last feature or layer of Cu (deleted, or its material
changed, which the entry does not follow) and stays while any Cu is left; an entry that names a layers region by its
material (`"SiO2"`) goes when no region of that name is left (the layer's material changed, the layer removed or its
layers feature deleted). In `{"any": [...]}` only the part gone goes, and one Undo brings all back. A layers feature also has
**Add layer** and **Remove layer** (1 to 32 layers). There is no drag. **Form result** lists the
regions and the selections, and the faces are listed under the view. Each selection also has its own
row under Form result (*lid* · *1 face*). Its page shows the entry, the faces it names (*1 face: face 5;
lit in the view.*) and **Delete**; a deleted selection takes the `mesh.controls` entries that select it,
and the notice names each size (*cu deleted, and the mesh size 4 um that selected it; Undo restores both.*). Opening a selection row or a **Fixed temperature** row lights that
row's faces in the Geometry, Mesh and Result views, and ends a face pick, so the pick colour is not left
on another face. Other rows keep the pick: Heat transfer's **Use picked face** reads it. A Mesh view
of an earlier geometry (*Mesh of an earlier geometry; mesh again to update it*) and the Result view of a
run of another geometry mark neither lit faces nor the pick, and a click there picks nothing: their
faces are not the current model's. The kept mesh is current when the current document's check meshes
the same key (`meshIsCurrent`); a run when its geometry equals the model's, compared canonically, so a
heat edit keeps its faces (`runIsCurrent`, in `workspace-model3d-session.mjs`).

**Fields.** Each length takes a number in the component's unit, a quantity (`0.1 mm`), a parameter
name or an expression (`100 - w / 2`). Beside it: the SI value of a number or quantity (*= 0.00009 m*),
or a parameter with its value as written (*= t_ox (10 µm)*); an expression is evaluated by the server. Each
box that is empty or holds a bare number shows the component's unit beside it (*m* or *µm*), the unit that
number is in; a quantity (*40 um*), a parameter or an expression carries its own and shows none. A bare
number in an element size, Mesh 1's or a feature's own, is stored with the component's unit (*5* becomes
*5 um*). Each input is named by its label alone (*cx*, *layer 1 thickness*, *Element size*), so a screen
reader or `getByLabel('cx')` finds it, and is described by the unit beside it and the note under it (the SI
value, or a draft's problem).
Studio's own guards, before the server (they keep sizes usable and are not contract rules: a document
opened from a file with other values is read as written). A domain bound written as a parameter or an
expression is taken from the check's evaluated `domain` once it has answered, for these guards, the
Domain row and Add feature's defaults; before that it is unknown, and the guards that need it wait:

| Field | Allowed |
|---|---|
| name | starts with a letter or `_`, then letters, digits and `_`; unique among the features (a layer's name unique in its feature) |
| material | one of the model's materials, or empty (void) |
| box xmin … zmax | min < max on each axis; inside the domain where the domain is a number |
| layers thickness | greater than 0; 1 to 32 layers |
| cylinder r; sphere r | greater than 0 |
| cylinder zmin, zmax | min < max (a cylinder's axis is z, shown as *z (fixed)*) |
| element_size (optional) | domain diagonal / 400 to domain diagonal / 4 |
| Domain xmin … zmax | min < max |

A refused value uses the 2D builder's range sentence (*Via x max must be between 90–200 µm.*,
*Stack oxide thickness must be greater than 0 µm.*, *Via element size must be between 1.68–168 µm.*)
and stays as a highlighted draft with **Restore last valid value**. While a draft is shown, File ›
Save, Save As and Export are disabled, and Mesh names the draft as its reason. Combinations
of features are checked by the server only. The **Parameters** table lists each parameter's name,
value, kind (length or ratio), range (when the document gives one), SI value and how many fields use
it, in two lines per parameter (name, value and Delete; then the rest), so nothing is clipped in the pane; a refusal about a parameter (E-DOMAIN, E-EXPRESSION-KIND, a cycle) is shown on its row. A used
parameter is not deleted, and the refusal names its users in feature order: *t_ox is used by
stack.oxide thickness.* (several: *w is used by domain xmax, stack.oxide thickness, via xmin, via
xmax.*).

**Every edit is checked.** The whole document goes to `POST /api/model3d/check`
([3D view](studio_3d.md#what-it-sends-and-answers)). A refusal is shown in Messages with the engine's
words as written and its code and path under **Details** (for example *sphere 'ball' is not taken yet
in a 3d component; boxes, slab layers and rect, trapezoid and polygon extrudes are, …* · `E-3D-COMBINATION` at
`geometry.components.c.features[2]`); Studio adds no words of its own to them. The tree marks the
feature it names (the later one), the view keeps the last shape that could be formed, greyed and
labelled *Last shape that could be formed*, and Mesh says *Fix 1 problem in Messages to mesh*.

The check also answers the mesh estimate (`simcase.estimate_mesh3d`), or the refusal that blocks
meshing although the shape forms: the element count over its limit (`E-MESH-ESTIMATE`), a piece below
the mesher tolerance (`E-CONTRACT`), or two values that round to one coordinate (*west.x1 and east.x0
round to the same coordinate 9000.000000000002 m (x = 9000000000000001 pm and 9000000000000002 pm)*). Such a refusal is shown in Messages the same way;
the tree marks the feature its path names, else **Mesh 1** (*refused*); the view is not greyed, since
the shape is formed; and Mesh is disabled with the refusal's words. An estimate over the limit
(`E-MESH-ESTIMATE`) is worded once, in Messages, in plain words: *Component 1 needs about 19,215,000
tetrahedra; the limit is 600,000. Element size 9.8 µm: under a minute (estimated about 45 s). Finest
allowed: 6.36 µm, about 597,583 tetrahedra (estimated about 3 min).* The size named first is the smallest
whose estimated time is at most 45 s (the engine's estimate, 2 s plus 0.26 ms per estimated tetrahedron, so
about 165,000 tetrahedra; not a measured time, [Meshing time](geometry_engine3d.md#meshing-time)); the *finest
allowed* is the smallest on a three-significant-digit grid that the same estimate accepts (when one size is
both, one sentence names it). Each size has a button, in the same order, **Use 9.8 µm** and **Use 6.36 µm**, that sets Mesh 1's
**Element size** to it (one Undo step); the Mesh and Run buttons keep their place in the header while
the message changes. Every estimated mesh time in Studio 3D (Messages, Mesh 1, the header's *Meshing
(expected about 45 s)*) and on the geometry lab page is one formatter, rounded up, never shown below the
estimate: whole seconds under a minute (44.4 s reads *about 45 s*), whole minutes from 60 s (60.1 s reads
*about 2 min*, so from a minute on the words can be up to twice the estimate). On the machine of the
recorded study (2026-11-29) no run of the measured documents exceeded the estimate, which was 1.3–2.7×
their measured time there; that varies with the machine. It is not a bound: an
under-counted document, a slower machine, or a feature too thin for the count to see can take longer
([Meshing time](geometry_engine3d.md#meshing-time)); while the mesh is refused the header reads *Mesh is not available: see
Messages.*, not an earlier *Ready* or *Meshing* line. The check finds both (`suggested_size` and `suggested_minute`, each with its
`…_tetrahedra` and `…_seconds`, with `tetrahedra` and `limit`, beside the engine's `refused`), and the
tree's Mesh 1 row reads *too fine*. **Details** starts *Mesh 1 of Component 1: its element size gives more
tetrahedra than the limit, 600,000.*; the engine's sentence (with its formula, *T = 6.3 sum(V/s^3)*) and its key
are under its **For support**. Every lead names the component as the tree does (*Component 1*, not its key). Mesh and Run say *Fix 1 problem in Messages to mesh* (*… to run*), and Mesh 1's page
*Mesh is not available: see Messages.* The size field is labelled **Element size**.

**Mesh 1.** Its page shows the estimate and the `element_size` of the document's mesh block (a
quantity; a bare number is in the component's unit; diagonal/400 to diagonal/4 as for a feature).
The ribbon's **Run** (under Compute) runs as the header's **Run** does, or Messages gives its reason; the
ribbon's **Mesh** opens Mesh 1 and meshes, as the header's **Mesh** does, when meshing is allowed;
otherwise Messages gives the header's reason (a 2D model's ribbon Mesh is unchanged).
**Mesh** in the graphics header runs Studio's mesh job (the [3D view's mesh routes](studio_3d.md#what-it-sends-and-answers))
in a separate process: the steps (*Forming geometry → Meshing (expected about 5 s) → Checking the
mesh → Ready*), the elapsed time and *taking longer than the estimate* past twice the estimate. While
it runs, the button is **Cancel meshing**; a cancel ends the process and keeps nothing (*Meshing
cancelled; nothing kept.* in Messages). Done, Messages says *Meshed Component 1 in 2.2 s: 1,551
nodes, 6,774 tetrahedra, 4 regions.* for card 1 as shipped before its via mesh control (the time is the job's own; 2.2–2.4 s on a
cloud container on 2026-12-01; with the control the card meshes to 2,068 nodes and 9,816 tetrahedra) (a kept mesh: *Meshed Component 1 (the kept mesh of this geometry and
mesh block): …*), the last run's status line is cleared, the page lists the mesh's statistics (headed
*Kept mesh (before the last change)* once the document's mesh no longer matches them, a refusal
included), and the view switches to **Mesh view**
(coloured by region, with mesh edges; the same controls and face picking); **Geometry** switches back.
A mesh of an unchanged geometry and mesh block is reused at once. After an edit the mesh view is
greyed and labelled *Mesh of an earlier geometry; mesh again to update it*. The mesh is view state:
it is neither in Undo nor in the project or session file, and leaving or closing the 3D model cancels
a running job.

**The view and selections.** The view is the [3D view](studio_3d.md) with its controls (keys on the
view: arrows rotate, Shift+arrows pan, + and − zoom, F fits, 1–6 axis views, 0 isometric). An x/y/z triad in each 3D
view's bottom-left corner (geometry, mesh, result and Compare) turns with the camera, so it shows where +x points; it takes
no pointer events and is not in the tab order. The mouse wheel zooms a 3D view only once it is engaged (a click or a
drag on it, or Tab into it, until a press elsewhere or focus moves on) or with Ctrl or Cmd held (a trackpad pinch);
otherwise it scrolls the page or panel. The click that engages a view picks a face only if it lands on one:
on empty space it leaves the picked face as it was, while a click on empty space of an engaged view clears
the pick. A face
picked in the view or chosen in the **Faces** list (Tab, Enter) shows its names from the check's faces: first, in
bold under *Selects only this face:*, the names that select it alone (*via.z1*), then under *Shared with other
faces:* each name another face also carries, marked *also selects face 3* (*No name selects only this face.* when
none is its own); an interior face adds
*Interior face: hide Si (top), the region above it, with Regions in the view toolbar to see it.* (for a
face across x or y, the region on its +x or +y side). **Regions** in the view toolbar has a
checkbox per region; an unchecked region is hidden in the geometry, mesh and result views, so an inner
face can be picked: in the +z view `via.z1` is picked once *Si (top)*, the region above it, is hidden. Its list
closes on Escape (focus returns to **Regions**) and on a click outside it; a click on a checkbox keeps it open.
While a region is hidden the control reads *Regions (1 hidden)* and a line above the view says so: *Hidden: Si (top).
Faces shown where it was are interior.*
The picked face's names and its **Use for** row (with **Temperature (K)** and **Apply**) sit under the
face's name, above the Faces list, so they are in sight without scrolling past the list.
The engine's names are unchanged. **Use for → New
selection** with **Apply** writes `selections[<name>] = {"boundary": <name>}` with the first of the
face's sorted names that selects that face alone (`POST /api/model3d/selection`). A face that no single
name selects is not made into a selection, and says so. **Use for → Fixed temperature** shows a
**Temperature (K)** box in the same row (empty, *e.g. 330*); **Apply** waits for a valid temperature
and says why (*Type a temperature in K to apply.*, or the field's own reason), then writes that value
(*Fixed temperature 330 K on z1.*, one Undo step) on the face's name in the model's own style: when the model
already names a boundary by a domain-side tag (`x0` … `z1`, as card 1's `z0`) and the face carries a tag no
other face carries, that tag (card 1's top: `z1`; `x0`, which spans three faces, never); otherwise the alone
name of the latest feature, such as `via.z1` or `stack.top.top`. On the extrude route, which takes only
its tags, it is the face's side (`left`, `right`, `bottom`, `top`, `z0`, `z1`; an `x0` face fills
`left`). It is written after
the server's check: a face the heat kind refuses (an inner face) is not written, and Messages shows
the kind's words (*Fixed temperature needs an outer face; via.z1 is inside.*) with the document
unchanged. A fixed temperature that is written opens its node in Settings with **Temperature**
focused, and Messages follows its later value (*Fixed temperature 310 K on z1.*). The box
beside the select is labelled **Selection name** or **Boundary name**.

**Heat transfer (3D).** Its page edits the document's `physics.heat` block (kind `thermal.steady3d`,
[the kind](thermal_steady3d.md)): **Add fixed temperature** on a boundary name (1–2000 K, written
`"300 K"`; **Use picked face** fills the name from the face picked in the view, by the Use for rule, and
says so: *Filled from the picked face 5: z1.*; with no face picked it is disabled with *Pick a
face in the view first.*), **Add heat source** in a meshed region (−1e15 to 1e15 W/m³, written `"1e12 W/m^3"`), each
with its own page (the value, **Delete**). **Thermal conductivity** (*from Materials*) edits each
material's `thermal_conductivity` (0.001–10000 W/(m K)). **Insulated** (*every other outer face*) is
derived: it lists nothing to edit. A rejected value is a draft with the range sentence, as for the
geometry. On every edit the check also reads the document as Run reads it
(`/api/model3d/check`'s `run` part): a refusal such as *Fixed temperature needs an outer face; via.z1
is inside.* (E-CONTRACT) marks Heat transfer (3D) and is shown in Messages in the kind's words; a
model without a heat block shows *not set: Add a fixed temperature* and no mark. A shape refusal or a
refusal before meshing comes first in Run's reasons, so when the reader refuses the same document (a
below-tolerance feature, say) only the feature or Mesh 1 is marked, not Heat transfer (3D).

**Selection lists.** A **Fixed temperature** page, and a boundary selection's page, list the feature's
faces as a **Selection**: each name with the faces it names and **Remove** (one Undo step), and
**Add picked face**, which adds the face picked in the view (pick it with the page open; Use for stays
under the face). The name follows the Use for rule. A face already in a fixed temperature is refused
(*Face 5 is already in Fixed temperature 1.*), and so is a face already in the selection (*Face 5 is
already in lid.*). A face holds one fixed temperature: **Use for → Fixed temperature** and **Add fixed
temperature** go through the same server-checked edit and refuse a key that covers a face already in a
fixed temperature in the same words (a key on face 6 when Fixed temperature 2 holds it: *Face 6 is
already in Fixed temperature 2.*), and so is a key the document already has; the faces are the
server's answer for the edited document. An inner face is checked first and refused in the kind's words (*Fixed temperature
needs an outer face; fixed_temperature_2 is inside.*), with the document unchanged. The tree row of a
feature of several faces counts them (*Fixed temperature 1 · 3 faces · 300 K*); a feature of one entry
shows a selection name you gave as you gave it (*Fixed temperature 3 · lid · 310 K*), and a generated
name's entry. A model that already holds a face in two fixed temperatures (saved before this rule, or
written by hand) says so in Messages once checked: *Face 6 is in Fixed temperature 2 and Fixed temperature
3; a face takes one fixed temperature: remove it from one of them.* An edit that waits
for the server (Use for → Fixed temperature, Add fixed temperature, Add picked face, and Use for → New
selection) is written only if the model has not changed meanwhile; otherwise nothing is written (*The
model changed while the check ran; nothing was added. Add the face again.*, *… nothing was written.*, or
*… no selection was made. Use the face again.*). An open Fixed temperature follows its feature
when an edit, Undo or Redo changes its key (equal values grouping on the builder route, or back to one
face); so does the open page of a `fixed_temperature_N` selection when an Undo or Redo removes the
selection (the feature that holds one of its names; a removed selection of your own opens Form result).
Both wait for the check of the new model to answer. Undo takes the undone edit's line out of Messages
(Redo shows it again). For a named selection
(including `fixed_temperature_N`) the faces lit, counted, listed and checked for duplicates are the
server check's (`/api/model3d/check`'s `selections[].entries`), and so are a fixed temperature's:
the check answers `boundary_keys`, for each `prescribed_temperature` key in document order, the display
faces it resolves to on the document's own route (meshloom: the engine's own selector, on the complex
the run meshes; extrude: the route's tags, its sides `left`, `right`, `bottom`, `top` on the `x0`, `x1`,
`y0`, `y1` faces, `"on": "display"`; builder: the faces whose names include the key, a bare id naming
its parts, `"on": "display"`), or `refused` (*Si names regions, not faces*, *no tag of that name on the
extrude route; …*). On the builder and extrude routes a named selection answers `entries: null` (*the
builder route takes no selections*) and names no face; the selection's tree note and its page show those
words, not a face count. The page resolves a name from the display faces
itself only before the check has answered. A selection of any other selector the server takes
(`{"of": …}`, `{"feature": …}`, `{"provenance": …}`, a feature id, a chain of selections, a nested
`any`) shows its entry and the server's faces, with no per-name list; Add picked face is offered for
`{"boundary": name}` and `{"boundary": {"any": [names]}}` only. A region selection's row reads
*region*, and its page says it names cells, not faces, so no face is lit. The 3D component is the one
the check names, also when a 2D component comes first in the document. After **Use for → Fixed temperature** and **Add picked
face**, the page compares the server's faces for the written name with the picked face (on the extrude
route, its side) and refuses an edit that would cover more or other faces, with the document unchanged
(*The name x1 written for face 13 covers faces 11, 12, 13 on the server, not face 13 alone; nothing was
changed.*, *Adding face 13 to Fixed temperature 2 would also take faces 11, 12; nothing was changed.*);
on the extrude route Messages also names the side (*left covers faces 4, 5, 6 (the x0 side).*). A feature's Selection list resolves each name the same way, so on the
extrude route `left` lists the faces of its `x0` side. While a check is running the page shows no
count: the selection page reads *Checking the faces…*, a selection's tree row has no note, a
feature of several faces shows its value only, no face is lit, and Add picked face says *Wait for the
check to answer, then add the face.* How the document holds
a feature depends on the mesh route:
- **meshloom:** a selection becomes `{"boundary": {"any": [...]}}`. A fixed temperature on a second face
  writes the named selection `fixed_temperature_N` with one key on it, in
  the key's place. Back to one face, the key is that face's name again and the selection is removed.
  N is the feature's number when that name is unused, otherwise one more than the largest number in use
  (both when the feature is created); it is not renumbered when features are deleted, so it can differ
  from the feature's position in the tree
  (results then name both: *Heat rate through Fixed temperature 1 (fixed_temperature_2)*, and the
  feature's page shows *Key: fixed_temperature_2*). That selection belongs to its fixed temperature: its own page shows the entry and its faces with
  *fixed_temperature_2 belongs to Fixed temperature 2; add or remove its faces there.* and **Open Fixed
  temperature 2**, and offers no Add picked face, Remove or Delete; it goes when the feature is deleted.
  This holds for any selection that a fixed-temperature key names, whatever its name (generated or your
  own, such as `lid`) and its selector's form, and for every selection reached from it through selection
  names, at any depth (*inner belongs to Fixed temperature 3 (through lid); add or remove its faces
  there.*); its faces are added there under one fixed temperature per face. A selection that is still
  used (named by another selection, or by a key of the heat entry's boundary-name maps:
  `prescribed_temperature`, `inward_heat_flux` or `convection`, or by a physics entry's `ports`, such as a
  driven guide's: *port_in is used by physics.guide.ports; remove that use first.*; a region-keyed map such as
  the heat source's is not a use) is not deleted: its page shows, and its
  Delete in Form result says, *inner is used by selection lid; remove that use first.* The Fixed
  temperature page's Delete removes its key and its selection, but keeps a selection something else
  still names. On the feature's page a plain name (`{"boundary": "stack.top.domain.x1"}`) is
  listed as a one-entry list, and Add picked face makes it a list of two. Any other form (such as
  `{"boundary": {"provenance": ...}}`) is shown read-only, with the faces the server resolves it to and
  *fixed_temperature_2 is written in a form this page does not edit; it is shown as the server resolves
  it.*; Delete still removes the key and the selection.
- **builder and extrude:** these routes take no selections
  ([the kind](thermal_steady3d.md)), so a feature is one key per face, each with the same value, and the
  value and **Delete** apply to all of them. A component with general cylinders or spheres is on the
  meshloom route but takes no selections either (the check's `selections_taken` is false): the page
  edits it the same way, one key per face, and Use for → New selection and a selection's Add picked
  face say *A component with cylinders or spheres takes no selections yet.* On the extrude route a face is named by its side (`left`,
  `right`, `bottom`, `top`, `z0`, `z1`), which holds all of that side's faces.

*Limitation:* the format has no feature id, so on the builder and extrude routes the keys with equal
values are one feature. Two fixed temperatures added separately with the same value show as one.

The route is the check answer's `route` (`simcase.thermal3d_mesh_route`, the function the run meshes
by), answered also while the mesh size is refused. The tree's grouping, the Fixed temperature page,
its Delete, the face picked and the Selection list use only the route of the current document's
answer. Without that answer the route is not known, and the page says why. While a check runs, Use for
→ Fixed temperature, Add picked face on a fixed temperature and Heat transfer's Use picked face read
*Wait for the check to answer, then use the face.*; when the answer is a refusal of the geometry they
read *The geometry is refused (see Messages): fix it, then use the face.*; either way they write
nothing. The tree lists each prescribed-temperature key as its own Fixed temperature row, as written.
A Fixed temperature page keeps its heading, its names and its **Temperature**, which sets the keys it
shows. They are grouped by a route the check answered for this model only while what decides the route
is unchanged: the 3D component's name and the types of its features, in order (one lone layers feature
is the extrude route, any cylinder or sphere the builder route). After Open, New, or an edit to those,
or before any answer, the field sets the open key alone and the page says *Only z0 is set here; the
fixed temperature's other keys, if any, appear when the check answers.* The page also says what holds
back its faces and Delete: *The check is running: adding or removing faces and Delete
wait for its answer.* or *The geometry is refused (see Messages): fix it, then add or remove faces or
delete this fixed temperature.* A key typed by name is still taken.

**Run.** **Run** in the graphics header meshes the component (Mesh 1's mesh is reused when the
geometry and mesh block are unchanged) and solves the steady heat problem in a separate process
(`POST /api/model3d/run`, [the run routes](studio_3d.md#what-it-sends-and-answers)): *Meshing →
Solving → Done*, the elapsed time and, during the mesh step only, *taking longer than the estimate* past twice
the mesh estimate (the estimate covers the mesh step, not the solve). While it runs the button is
**Cancel run** (*Run cancelled; nothing kept.*). **Study 1 · Steady** lists in one line what the run solves:
*Conditions: z0 at 300 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.*, each
fixed temperature in the document's order and each heat source as its density and the region key the
document gives. The line states no power: which regions a key takes and their meshed volume are the
server's, and the power is the run's *Total heat source*, which the server computes on the mesh. When Run cannot start, the reason beside it is, in
this order: a draft (*Correct the highlighted field or restore its last valid value first.*), a
shape refusal (*Fix 1 problem in Messages to run*), the refusal that blocks meshing, the check's run
refusal, a run going (*Studio is already running one 3D heat model; wait for it or cancel it.*), and
the refusal the last run of this same document ended with, in its words (for example *Fixed
temperature is missing on the connected group of regions 'via': …*); an edit clears the last one.
When the document equals a kept run's (key order aside, for the same result format
`thermal-steady3d-run-v1`) the header says *No need to run: Run 1 already has these results.* with
**Show Run 1**, and Run shows that run instead of computing it again. Right after a run, until the
next edit, the same place says *Run 1 is up to date with these inputs.* instead. Done, Messages says *Run 1
complete: maximum 1177.65 K in Si (top). Its results belong to that run; editing the model does not
change them.*, with the place in the values table's words: a maximum at a node two regions share reads
*… K at the SiO2 / Si (top) interface.* The dock's Study sequence heading says the state of the model and its last
run, in the multiphysics model's words: *Nothing is computed until you press Run* only before any run, *Run 1 ·
solved from the current model* while a kept run holds the document, and otherwise *Run 2 · the model changed
since; press Run to update* (the latest run).

**Results.** **Study 1 · Steady** and **Results** follow Mesh 1 in the tree, and each kept run is a
row **Run N · Temperature (surfaces)** (up to 10; the oldest goes first). A run's page has its values
(*Temperature, max (whole model)* with its region and position, *Temperature, min (whole model)*,
*Heat source* when the run's document sets one (its total source and regions: *4 W in Si (top)*, or
*N W in A, B* for several), *Heat rate through* each fixed
temperature (two fixed temperatures whose faces touch split their shared edge: [how](thermal_steady3d.md#heat-rate-per-fixed-temperature-name);
a run saved before that adds *Heat rates: saved before heat rates split shared edges…*, and Compare notes its
heat-rate rows against a newer run), *Total heat source*, *Energy balance residual* with its ratio to the summed absolute heat rates, the solver's
relative conservation residual; on a large mesh an accepted run's ratio can exceed 1e-10, the rounding floor of
the balance sum: [steady 3D heat](../galerkin/thermal3d.md)), the sign of a heat rate in one line (*Heat rate: positive into the
model, negative out of it (a fixed temperature that removes heat shows a negative rate).*, galerkin's
reaction heat rate being positive when it injects heat), its mesh,
**Use this run's inputs** (one Undo step) when the document differs, a **Probe** (x, y, z in the
component's unit; also by clicking a surface of the result), and exports: **Surface (CSV)**, **Cut
(CSV)** of the section shown and **Run (JSON)** (the record). The run page's **Cut (CSV)** and the one
beside the toolbar's **Apply** download the same file under distinct accessible names, *Cut (CSV) of Run 1 at
z = 505 µm* and *Cut (CSV) of the section shown*. On a run this Studio holds, Tmax or Tmin
at a node shared by two regions reads *336.05 K at the SiO2 / Si (top) interface, (38.5, 163, 510) µm*
(`/api/model3d/runs/{id}/extremes` names the regions around the node); a run opened from a file reads *in SiO2*
until it is recomputed. The **Result** view shows the run's
surface temperature in one saturated map, blue at the minimum through cyan, green, amber and orange to
red at the maximum, with its colour bar titled *Surface
temperature* (its range is the surface's, which can be narrower than the whole model's in the table). Its right end reads
*362.15 K (surface)*, and a line under it says so with the run record's numbers: *Colours span the surface,
300–362.15 K. Hottest point 362.299 K is inside Si (top), not on the outer surface.*, naming the region the whole
model's Tmax is inside, or *Colours span the surface, 300–1177.65 K.* when the whole model's Tmax is the surface maximum
(to 6 significant digits). A face selected
there keeps its temperature colours and is outlined in near-black; the geometry and mesh views keep their fill. The toolbar's
**Section** (x, y or z = a position in the component's unit, shown beside the box; beside **Apply**, **Middle of a layer…**
lists each layer of a layers feature with the part of its z range inside the domain the check evaluated,
*oxide (stack) · 500–505 µm* (with the domain's zmax at 550 µm, *top (stack) · 510–550 µm*; a layer outside
the domain is not listed), and choosing one sets z = 502.5, the middle (z0 + z1) / 2 as the double it is, and
applies it. While the geometry is refused the list reads *No layers to offer: the geometry is refused (see
Messages)*, and *No layer lies inside the domain* when none does. A section the server refuses is not drawn:
the view and the box keep the section drawn before, and Messages gives the server's words (*section z = 560 um
is outside the domain of 'stack3d' (0 to 550 um)*). The position is view state, not saved) clips the geometry view and, on a result,
draws the exact cut of the run's field (*Cut z = 505 µm: 833.653–939.105 K.*), coloured in the same map
over the cut's own range (a map with a light centre read as white on a cut, whose temperatures often sit
mid-range), with its legend (*Cut z = 505 µm*, its minimum and maximum) under the surface's and one line
under it: *Colours use this cut's range, 342.405–350.836 K (8.43 K).* Its **Why steps show** (Details) says *The
colours stretch the cut's own range, so the mesh-scale steps of the P1 field show; they halve or better when
the element size halves.* The ripple seen around the via on a cut is that: the cut's values are the P1 field's (to 1e-13 K), and on a
ring around the via their deviation from a smooth fit falls from 0.30 K (rms) at 40 µm to 0.10 K at 20 µm.
Both legends sit above the view, in sight. The colours are
handed to the renderer as linear light, so the drawn colours are the map's (before, they were lifted
toward white).
Beside **Apply**, **Cut (CSV)** saves that cut as *via-in-a-layer-stack-3d-heat-cut-z-505um.csv* (the
model's name, the plane and the position; the columns stay in metres) and Messages says *Cut (CSV)
saved as …*. A result whose inputs
have changed is greyed (*Run 1: inputs changed since this run*). Cut, probe and CSV need the run on
the server: a run opened from a file has its record only and says *Recompute this run to cut, probe or
export CSV.* with **Recompute**, which runs its own inputs again into the same row.

**Compare.** With the 3D model shown, the **Compare** tab puts two of its kept runs side by side:
**Run A** and **Run B** (the two newest at first; one run reads *Compare needs two runs of this 3D
model.*). The table gives each run's values as its Results page writes them (Tmax, Tmin, each fixed
temperature's heat rate, the total source, the balance residual) and its mesh (nodes, tetrahedra,
route, element size), with **B − A** beside each number. Tmax, Tmin, the heat rates and the total
source show a difference within rounding (|B − A| ≤ 1e-12 × max(|A|, |B|)) as *0* in the row's unit:
two runs whose sources are both 4 W, summed over different meshes (3.9999999999999982 W and
3.9999999999999973 W), read *4 W | 4 W | 0 W*, not *−8.88178e-16 W*. The balance residual has no
B − A and keeps its digits; mesh counts differ exactly. For a run this server holds, Tmax and Tmin read
as in its run table (*363.756 K at the SiO2 / Si (top) interface, (38.5, 163, 510) µm*, from
`/api/model3d/runs/{id}/extremes`); a run opened from a file reads *in <region>*, since a run record keeps
no region list for them. One line under the table reads the heat rates' sign: *Heat rates keep the run table's
sign: positive into the model, negative out of it. B − A is run B minus run A, so −31.7515 W through z0
means more heat leaves through z0 in run B.* (the example only when both rates have one sign and
differ). A heat-rate row is matched and named by its key in both runs (*Heat rate through
fixed_temperature_2*), whatever the feature's position in each. When that key is a named selection
whose definition differs between the two documents, the row keeps A, B and B − A and reads *fixed_temperature_2
is defined differently in run B (see Inputs that differ)*: a reused name and a deliberate edit of the
selection look the same, so the page says what is true and hides nothing. Definitions are compared
normalised, each in its own run's document: a name that is a selection of that document stands for its
definition, the order of `any` entries does not count, and a one-entry list is its entry; a selector such
as `{"of": …}` is compared by its definition, normalised the same way. A tag key such as `z0` gets no
such note. **Inputs that differ** lists the document's
fields in the tree's words (*Fixed temperature z1: 301 K → 311 K*, *Parameter t_ox: 10 µm → 5 µm*,
*Mesh element size: 0.1 m → 0.12 m*; *Same inputs.* when none). Two runs share a mesh when their
records have the same mesh digest (`values.mesh.digest`, the server's SHA-256 of the mesh's node
coordinates, tetrahedra and regions), so a selection or boundary added between two runs keeps the mesh
although the document's mesh key changes. A run kept by a Studio before the digest has none: it shares the
mesh when the mesh keys (the digest of the document's geometry and mesh blocks) are equal, it is on another
mesh when the node or tetrahedron counts differ, and otherwise Compare draws no ΔT and says *The older run
has no mesh digest, so Studio cannot tell whether the two meshes are the same; Recompute it to settle
this.*
On a shared mesh the view colours the surface temperature difference B − A per surface node, with its
legend (*ΔT (B − A): 10–10 K · largest |ΔT| 10 K* when every fixed temperature of card 2 is raised by
10 K). Its colours run from blue (−m) through light grey (0) to red (+m), with m the largest |ΔT|, so
ΔT = 0 is always the grey middle and a pair whose ΔT is the same everywhere is coloured by its sign; the
bar's ends read *−10 K* and *+10 K*. Otherwise it says *The runs have different meshes (A: 5,267 nodes, size 0.1 m; B: 3,395 nodes,
size 0.12 m). Values are compared; the surface temperature is not compared point by point.* Runs whose
records keep no surface map say *Recompute to compare the surface.* Everything comes from the two
records; nothing is computed on the server, and the pair is view state (not in the project file).
When the two meshes differ, a line above the table says so for the values too: *Different meshes (A: 9,816
tetrahedra, B: 22,015): the heat-rate rows compare runs on different meshes.* (card 1 at 40 µm, t_ox 10 then
5 µm). A run's page says the same of every other kept run whose mesh differs: *Run 1 has a different mesh:
9,816 tetrahedra (this run 22,015).* When an edit changes Mesh 1's estimate at the same mesh settings (Mesh 1's element size and
each feature's own, as written), its line adds *· changed from 7,900 at the same element size because the
geometry changed* until the settings or the estimate change again (the estimate gives no breakdown by part,
so it names no cause beyond the geometry). A feature's own element size is a mesh setting, so changing it
adds nothing, and neither does an edit whose two estimates read the same to two figures.

**Undo.** The 3D model has one history of documents, apart from the other models' (Ctrl+Z and Ctrl+Y
follow the model shown). Each committed edit is one step: a field committed with Enter or on leaving
it, add, delete, duplicate, move, a layer added or removed, a parameter, and a selection made by
picking. An edit the server refuses stays in the history, so Undo takes it back. The page, the
selection in the tree, the picked face and the camera are not in it.

**Files.** File › Save writes the project file as version 2 with the 3D model's entry. **File ›
Export › Model with runs (session file)…** writes the 3D model alone as a session file (decision F2):
`{"format":"openphysics-studio-session","version":1,"application":"model3d","document":{…}}`, with an
optional `view` object, an optional `runs` list (up to 10 records of format
`thermal-steady3d-run-v1`, oldest first; a file without runs has no `runs` key and is written byte for
byte as before) and the 16 MiB session limit. The project file's entry is that session, so the project
keeps the runs too; project version 2 is unchanged. Over 16 MiB (ten runs of card 1 at 6.4 µm are 17.7 MB: a run
is 1.77 MB with its surface map and 2.5 KB without it) Save and the session export ask first, in the
dialog the other models use, naming the runs Keep writes without maps: *Session is 18 MB; the limit is
16 MiB. Keep the maps that fit and save Run 1 without its surface map? It keeps its temperatures, heat
rates and mesh counts; Recompute brings a map back.* (for several, *… save Runs 1 and 2 without their
surface maps? They keep their …*), with **Cancel** and **Keep the maps that fit** (in a
project save the question starts with the model's title). Keep keeps maps while the session fits: the
run shown in Results first, then the others newest first, and from the first map that does not fit on,
every later run in that order is written without its map, even one whose smaller map would have fitted.
Keep writes only the runs the question named without maps: if they changed meanwhile (another run
shown, a run added), Save asks again with the new runs.
Those runs are written in the values-only form of `thermal-steady3d-run-v1` (`"maps":"not kept"` and
the counts of the map; values, document, mesh and the run's warnings unchanged), so no format changes. The notice says which
runs (*… Via in a layer stack (3D heat) keeps values only for Run 1, without maps.*, or for the session
file *Maps not kept for Run 1; its temperatures, heat rates and mesh counts were.*); the tab keeps its
maps. Under the limit nothing is asked and the file is byte for byte as before. Opened again, such a run
says *Recompute this run to show its surface map.*, and Compare with it says *Recompute to compare the
surface.* The session export says in Messages where the file went, or that nothing was written
(*Save cancelled; nothing was written.*); before, it said nothing. The Save name dialog's line, the save notice and the
open notice name the 3D model's runs as the file holds them (*The file will hold Optical waveguide (3
runs) and Via in a layer stack (3D heat) (1 run).*). Runs no file holds yet are asked about before they
can be lost: File › Open of another project file, and of a 3D session file (which replaces the 3D model
only, so its question names that model alone), ask first: *Via in a layer stack (3D heat) (1 run) has a
run in no file. Save project first to keep it.*, with **Save project, then open**, **Open without
saving** and **Cancel**. File › Open reads both; a session whose `application` is `"model3d"` is read by its own rules
before the version rules of the optical and multiphysics sessions, which are unchanged (a version 1
file of before the units batch keeps its refusal). Its refusals name the file: *This model3d session
is version 2, newer than this Studio reads (version 1). Open it in a newer Studio.*, *Unknown key
"results" in the model3d session.*, *The model3d session holds no document.*, *The model3d session holds
a document that is not format 0.3.*, *The model3d session holds a document without a version 1
geometry block.*, *This model3d session holds a mechanics.thermoelastic3d document, which this Studio does
not run; it runs thermal.steady3d, thermal.transient3d and joule.steady3d documents.* (a document of a
kind this Studio does not run, in any version, with or without runs; the kinds are the server's run
table's), *The model3d session has an invalid view.*, *The model3d session has runs that are
not a list.*, *The model3d session holds 11 runs; at most 10 are kept.*, *Run 1 of the model3d session
is not a thermal-steady3d-run-v1 record.* A record is refused in that last way also when its
`mesh.nodes` or `mesh.tetrahedra` is not a non-negative integer: the run page writes them, and only
numbers, escaped, reach the page. Browser recovery keeps the 3D model's last copy
([3D models in browser recovery](#3d-models-in-browser-recovery-store-and-capture)).

**Checks.** Pre-registered, fixed before measuring:

| Check | What | Threshold | Measured | Where |
|---|---|---|---|---|
| W4 | 10 listed faces of the card (`stack.sub.domain.x0`, `stack.oxide.domain.y1`, `stack.top.domain.x1`, `stack.top.top`, `via.x0`, `via.x1`, `via.y0`, `via.y1`, `via.z0`, `via.z1`) picked, Use for → New selection; the written selection and the listed name typed by hand resolve to the picked face (server: through `build_mesh3d`, to the picked face's mesh faces) | 10/10 | 10/10 (server and browser; two faces picked in the view, eight in the faces list) | `tests/simcase/test_studio_model3d_check.py`, `tools/studio_browser/model3d_builder_browser.mjs` |
| W5 | one document per E-3D-COMBINATION stem the check raises while forming (footprint layers alone; a curved footprint beside other features; an extruded circle not taken yet; two cylinders that cross; a sphere crossing a face), and per refusal before meshing (the rounding stem, a below-tolerance E-CONTRACT, E-MESH-ESTIMATE): the engine's words in Messages, the code under Details, the tree mark on features[i] (else Mesh 1), Mesh's reason; and a rect extrude, which the complex takes, checked with its coverage and nothing refused or marked | 100% | 5/5 and 3/3 (server and browser), and the rect extrude 1/1 (browser). circle_segments is not applicable: no curved feature in a 3d component the check takes | same, and `tests/simcase/test_studio_model3d_check_mesh.py` |
| W5 (curved) | one document per stem the check raises for cylinders and spheres: a cylinder touches a side, crosses a side, or is not through the slab and crosses a side; a sphere touches a side; two spheres touch or cross; a sphere beside a box; below tolerance (E-CONTRACT before meshing); `circle_segments` on a cylinder (E-KEY-UNKNOWN). Each is edited in the form from a good shape (`circle_segments` is opened from a file): the engine's words as written and no words of Studio's, the code under Details, the tree mark on features[i] (else Mesh 1), the last good shape greyed and labelled *Last shape that could be formed*, Mesh and Run disabled with *Fix 1 problem in Messages to mesh* and *… to run* (a refusal before meshing: its own words, the view not greyed) | 100% | 8/8 (server and browser; the last-shape label is not applicable to `circle_segments`, opened from a file with no earlier shape) | `tests/simcase/test_studio_model3d_check_curved_w5.py`, the browser check |
| W9 (workspace) | Mesh 1 shows the estimate before meshing; at 1.5 times the limit Mesh is disabled with the refusal and no mesh job is requested; the estimate equals `/api/model3d/mesh/estimate`'s | 3/3 | 3/3 (server and browser) | same |
| W11 (no runs) | the document digest after Save and Open, project and session; a version 1 project without 3D written byte for byte as before | equal; unchanged | equal; unchanged | `tests/simcase/studio_model3d_files.cjs`, the browser check |
| W12 | the Library, the Model with the card, and its mesh view (Mesh 1, Mesh), at 1440 × 900 and 390 × 844: no console error or CSP violation, canvas drawn, no horizontal scroll at 390, faces list reached by Tab; screenshots kept | all hold | all hold | the browser check |
| W10 | *No need to run* shown exactly when the document equals a kept run's, in 6 states: after the run, an edit, Undo, Redo, *Use this run's inputs*, Save and Open of the project | 6/6 | 6/6 (and one Undo takes *Use this run's inputs* back) | `tests/simcase/studio_model3d_heat.cjs`, `tools/studio_browser/model3d_heat_browser.mjs` |
| W11 (runs) | after Save and Open, project and session: the document digest, the run's values and its surface-map digest; a version 1 project without 3D written byte for byte as before | equal; unchanged | equal; unchanged | `tests/simcase/studio_model3d_files.cjs`, the heat browser check |
| W12 (results) | Run 1 of the card in the Result view (surface temperature, colour bar, values table) at 1440 × 900 and 390 × 844: no console error or CSP violation, canvas drawn, no horizontal scroll at 390; screenshots kept | all hold | all hold | the heat browser check |
| W13 (heat) | keyboard only: open the card, rotate, view 5, select `via.z1` in the faces list, Use for → Fixed temperature, 300 typed in its Temperature box (V1) (Messages: *Fixed temperature needs an outer face; via.z1 is inside.*, the document unchanged), select `stack.top.top`, Use for → Fixed temperature, a section z = 300 µm, Run to completion | no pointer event | 0 pointer events | the heat browser check |
| W14 | the time from Run to the drawn result, and of a cut, on the card | recorded only (SwiftShader here) | about 0.9 s and 0.1 s | the heat browser check |
| F1 | the Cylinder (axis *z (fixed)*, cx, cy, r, zmin, zmax) and Sphere (cx, cy, cz, r) forms; Studio's guards r > 0 and zmin < zmax only, in the 2D form of words; a centre or radius against the domain left to the server | 100% of the listed cases | 100% | `tests/simcase/studio_model3d_shapes.cjs` |
| F2 | Add feature offers Box, Layers, Extrude, Cylinder and Sphere; on card 2, Add → Sphere is shown refused in the engine's words (*sphere 'sphere' touches or crosses via.side …*; the browser check compares the text with the server's refusal of the document the page sent, so it follows the engine's sentence), the sphere kept and marked, not silently fixed | holds | holds (unit and browser) | same, and the heat browser check |
| W6-UI | card 2: Run in the workspace completes and Run 1's values table equals `/api/model3d/runs/{id}/values` through the page's rows | 1/1 | 1/1 (z0 −31.7515 W, z1 31.7515 W; a 1D parallel-conduction estimate gives 31.99 W, the inscribed n-gon being slightly smaller) | the heat browser check |
| W11 (card 2) | card 2 with one run, Save and Open of the project (card `via-slab-3d`) and the session: the document, values and surface-map digests; a version 1 project without 3D unchanged | equal; unchanged | equal; unchanged | the heat browser check |
| W12 (card 2) | the Library with card 2, its Model, Mesh view and Result at 1440 × 900 and 390 × 844: no console error or CSP violation, the canvases drawn, no horizontal scroll at 390, the faces list by Tab, the display note on `via.side`'s names; screenshots kept | all hold | all hold | the heat browser check |
| W13 (card 2) | keyboard only: card 2, rotate, view 5, `via.side` in the faces list, Use for → Fixed temperature, 300 typed in its Temperature box (V1) (*Fixed temperature needs an outer face; via.side is inside.*, the fixed temperatures still `z0` and `z1`), Run to completion. Use for is offered on curved faces; a selection from one is refused, as before | no pointer event | 0 pointer events | the heat browser check |
| W14 (card 2) | Run to the drawn result, and a cut x = 0 | recorded only (SwiftShader here) | about 0.8 s (Mesh 1 already meshed) and 0.1 s | the heat browser check |
| E1 forms | the extrude form: Add feature → Extrude, the profile chooser, each profile's fields as lengths, the scale-free guards, Add and Remove vertex (3 to 12), the tree row, Undo, parameters in use by profile fields | 100% of the listed cases | 100% (14 form tests) | `tests/simcase/studio_model3d_extrude.cjs`, `studio_model3d_extrude_view.cjs` |
| W4 (extrude) | a trapezoid, a triangle and a concave polygon extrude with named edges: each face that a name selects alone picked, Use for → New selection; the written selection and each such name typed by hand resolve to the picked face | N of N | 11/11, 10/10 and 12/12 (server and browser; the one other face of each has no name of its own); with no background material 6/6, a sloped side picked in the view itself | `tools/studio_browser/model3d_extrude_browser.mjs` |
| W5 (extrude) | one document per stem an extrude is party to: an extruded circle, footprint layers beside an extrude, a polygon extrude beside a cylinder, a trapezoid extrude beside a sphere, `circle_segments` on an extrude's side, two extrude values that round to one double, a piece below the mesher tolerance: the engine's words as written (compared with the engine at test time), the code and path under Details, the tree mark on `features[i]` (the extrude in four of them, the layers feature in one), else Mesh 1 | 100% | 7/7 (server and browser) | the extrude browser check |
| W11 (extrude) | two slab layers and a trapezoid extrude, edited in the form: the document digest after Save and Open, project and session, without a run and with one | equal | equal | `tests/simcase/studio_model3d_extrude.cjs`, the extrude browser check |
| W12 (extrude) | that model at 1440 × 900 and 390 × 844: no console error or CSP violation, canvas drawn, no horizontal scroll at 390 (also with a polygon's vertex rows), faces list reached by Tab; screenshots kept | all hold | all hold (faces list after 36 and 35 Tabs) | the extrude browser check |
| W13 (extrude) | keyboard only: Add feature → Extrude, the profile to Trapezoid, its fields typed, the profile to Polygon, Add vertex and the vertex typed, Undo and Redo, `extrude.top` from the faces list, Use for → New selection, Mesh 1 → Mesh to the mesh view | complete, no pointer event | complete, 0 pointer events | the extrude browser check |
| Mesh and Run (extrude) | a trapezoid extrude, and one across two slab layers: every exterior or interface mesh triangle has a display face whose names are the part surfaces that hold it (from the document's numbers); a run with 300 K and 301 K balances, and with one conductivity is the exact linear field | 0 mismatches; relative residual ≤ 1e-10; ≤ 1e-10 K and ≤ 1e-9 | 0 of 1592 and 2135 triangles; holds; 5.7e-14 K and 1.7e-16 | `tests/simcase/test_studio_model3d_extrude_mesh.py` |
| C3-1 | Compare, card 2 Runs 1 and 2: every cell of the values table equals the pair helper on the two runs' `/values` answers and documents (A, B, B − A) | 100% | 40/40 cells | the compare browser check |
| C3-2 | the inputs that differ, three pairs: boundary (Runs 1 → 2), mesh size (2 → 3), none (1 → 1) | exact lists | 3/3 | the compare browser check; node |
| C3-3 | the mesh-differs notice: none and a ΔT map on a shared mesh; the notice and no map on another mesh | 2/2 | 2/2 | the compare browser check; node |
| C3-4 | the ΔT legend equals the one computed directly from the two `/surface` answers | equal text | equal | the compare browser check |
| C3-5 | superposition: card 2 with every fixed temperature + 10 K; max over the nodes of \|T_B − T_A − 10 K\| and \|q_B − q_A\|/\|q_A\| | ≤ 1e-8 K; ≤ 1e-9 | 9.1e-13 K; 6.2e-13 and 4.0e-13 (legend *10–10 K*) | `test_studio_model3d_compare_superposition.py`; the compare browser check |
| C3-6 | keyboard only on Compare (tab by Enter, the pickers by arrow keys), 1440 × 900 and 390 × 844, one run | 0 pointer events; no console error, CSP violation or horizontal scroll; *Compare needs two runs of this 3D model.* | as required | the compare browser check |
| PX2 | (a) card 1: the 10 W4 faces added one by one to one named selection (Use for → New selection on the first, then Add picked face); after each add k, the server's faces of the written selection equal those of `{"boundary": {"any": W4[0..k]}}` typed by hand. (b) card 1 (meshloom): W4's 4 outer faces on one Fixed temperature (300 K, z0's value), equal to the hand-typed any, on one key; `via.x0` refused in the kind's words with the document unchanged; then Run. (c) card 2 (builder) and (d) a lone layers document (extrude): Fixed temperature 1 + two picked faces: one key per face, same value, one tree row. node: the add and remove helpers on the three routes, back to one face, the grouping rule and the duplicate refusal | (a) 10/10; (b) 4/4, 1/1 and Run completes; (c) 1/1; (d) 1/1; node 8/8 | (a) 10/10; (b) 4/4, 1/1, *Heat rate through fixed_temperature_2* (now *Heat rate through Fixed temperature 2 (fixed_temperature_2)*: the feature's label and the key); (c) keys `z0`, `x0`, `y1`; (d) keys `z0`, `left`, `top`; node 8/8 | `tests/simcase/studio_model3d_y6b.cjs`, `tools/studio_browser/model3d_y6b_browser.mjs` |
| W13 | keyboard only: open the card, rotate, view 5, select `via.z1` in the faces list, Use for → New selection; then Mesh 1, size 8 µm, Mesh, Cancel meshing, the cancel line reached in Messages by Tab and the job *cancelled* on the server, size 40 µm, Mesh again to the mesh view | no pointer event | 0 pointer events | the browser check |

The pure helpers (`workspace-model3d.mjs`) are checked by `tests/simcase/studio_model3d_builder.cjs`
and, for heat, Run and Results, `tests/simcase/studio_model3d_heat.cjs`; the browser check also compares the tree's rows and notes with the server's answer. It is local
(Playwright with a Chromium it can launch, not in CI); run it against a running Studio with
`node tools/studio_browser/model3d_builder_browser.mjs http://127.0.0.1:8765 out-dir`, and the heat
checks with `node tools/studio_browser/model3d_heat_browser.mjs http://127.0.0.1:8765 out-dir`;
Compare's pure helpers (`workspace-model3d-compare.mjs`) by `tests/simcase/studio_model3d_compare.cjs`, and
its browser checks with `node tools/studio_browser/model3d_compare_browser.mjs http://127.0.0.1:8765 out-dir`.
The face helpers' tests (`tests/simcase/studio_model3d_y6b.cjs`) read the server's own check answers for
card 1, card 2, the lone layers document and each edited document a test uses (each recording names its
document), recorded in `tests/simcase/studio_session_fixtures/model3d-check-*.json`
by `python tests/simcase/model3d_check_answers.py`; `tests/simcase/test_studio_model3d_check_fixtures.py`
asserts that each recorded answer still equals the server's. The browser checks wait on the page's own
state, not on fixed times: Messages carries `data-m3-state` (`checking` or `checked`) and `data-m3-checks`
(the number of checks answered for the then-current model).

Some page call sites are reached only by a browser: the present node suite has no DOM, so its tests do
not run the page's view module. Their only guards are rows of `model3d_faces_browser.mjs`: the per-face refusal in Use
for → Fixed temperature and Add fixed temperature (`one-fixed-per-face`, `named-selection-lock`); the
commit guard in Use for → New selection (`new-selection-guard`) and in Add picked face and Use for → Fixed
temperature (`changed-while-checking`); the page's route from the current answer (`route-from-check`,
`fixed-page-without-route`); following the open node (`follow-feature`, `selection-page-follows`); and
lighting faces only on a mesh or run of the current geometry (`current-geometry-highlight`). The pure
functions they call (`fixedOwnerProblem`, `staleEdit`, `answeredRoute`, `followedNode`, `meshIsCurrent`,
`runIsCurrent`) have node tests.

Which CI job runs which check: the node tests (`node --test tests/simcase/*.cjs`) run in the
`linux-py312` job of `.github/workflows/validate.yml` (step *Check all Studio JavaScript contracts*), and
the Python tests in its `linux-py312 tests (n/16)` and `installed-tests (n/16)` jobs. One 3D browser script
runs in CI: `model3d_faces_browser.mjs` (the fixed-temperature and selection faces), in the
`studio-3d-faces-browser` job of `.github/workflows/validate.yml`, which the required `tests` check
needs. The other 3D browser scripts (`tools/studio_browser/model3d_*_browser.mjs`) are run by hand
against a local Studio, as above, with an optional comma-separated list of rows. The browser scripts CI runs are
`studio_workspace_browser.mjs`, `studio_multiphysics_browser.mjs`, `studio_multiphysics_session_browser.mjs`
and `studio_project_browser.mjs` (the `platform-install` job of `.github/workflows/platform-install.yml`,
shard `workspace`) and `studio_thermal_browser.mjs` (`tools/check_distributions.py`, in `linux-py312`'s
step *Build sdists and validate installed wheels*).

## First optical study

1. Choose **Library → Optical waveguide** (the start page; its tab is **Library**). (The Heated
   silicon waveguide card opens a coupled heat and optical model instead; see [Multiphysics models](#multiphysics-models-heat--optical-modes).)
2. In **Geometry**, edit the core numerically or drag it and its edges. Add
   rectangles, circles or polygons for slabs, slots, claddings or holes, and choose
   each shape's material; the silica background stays. A rectangle's **Width** edit
   keeps its horizontal centre (Left x moves by half the change) and a **Height** edit
   keeps its bottom edge, so a core resting on y = 0 stays centred there. Where the centred
   shape would leave the window but the shape with its left edge kept fits, the Width keeps
   the left edge and Messages says so: *Width set to 3000 nm. Left x kept at −1500 nm:
   centred, the shape would leave the window.* (a 3000 nm substrate typed as Left x −1500,
   Bottom y −1200, Width 3000, Height 700 is a 3000 × 700 nm rectangle at (−1500, −1200)). A
   Width is computed from the shape as it was when the field took focus, so the digits typed on
   the way do not move it. The window rule still refuses a size that fits neither way; a
   refused value stays in its field and is tried again when another value of the same shape
   changes. Projects saved earlier keep
   their stored coordinates. The step bar's **4. Study** shows *Ready to run*, and *Run
   complete* once these inputs have a result; next to it the wavelength (for example
   **λ 1550 nm**) is a button, named *Wavelength 1550 nm, edit*, that opens the wavelength field. Optionally set the
   wavelength in **Physics › Optical modes** (its settings are headed *Optical modes*) or in
   the Study's execution settings: both hold the same field, as both hold **Modes to find**
   (**Study → Edit wavelength** and the step bar's wavelength open it under Optical modes,
   focused). The Study settings also say which inputs the next run uses, *Next run uses 700 ×
   300 nm · Silicon · λ 1550 nm · core mesh 30 nm · Modes to find 2*, with *· group index on* when
   **Also compute group index** is ticked, whatever run Results shows. Beside **Run study** the
   ribbon says what the next run does and, when this tab has one, how long the last comparable run
   took (round 18; round 17 named the slow options only): *Open boundary · 2 modes · 2 searches ·
   group index on (3 solves) · last such run 3:40*. It names the boundary (*Closed window* or *Open
   boundary*), **Modes to find** (*4 modes*, *1 mode*; since round 28, G2, as the job line names it,
   so a count the slab shortcut set to 4 is seen before the next run), an open boundary's searches (*1 search* or *2 searches*), the options that add solves with the
   solve count after the last of them (*group index on*, an open boundary's *PML check on*: one more
   solve per mode at most; both *group index on · PML check on (5 solves)*), then *last such run
   m:ss* when the tab has a comparable run with a time. Since round 20 the line has no timing part
   without one (*Closed window · 2 modes*): round 19's *no timed run in this tab yet* (before it, *no earlier
   run*) raised the question what a timed run is and read wrong beside runs computed in the tab with
   another boundary or group-index state. A comparable run has the same boundary kind and group-index state; its
   time is the wall time from the job's start to its result in this tab, kept with the run in this
   tab only: opened and recovered runs have none, and no file holds it. Since round 23 (E3), with
   the group index on, the time part is an estimate from the newest run of this tab with the same
   boundary kind, whatever its group-index state: its time when it computed the group index too,
   three times its time when it did not (the group index adds two solves), *Open boundary · 2 modes ·
   2 searches · group index on (3 solves) · about 3 min* (*about 20 s* under a minute and a half). With
   no such run there is no estimate (the round-20 rule). Round 24 (B5) checked the case of P04, whose
   only comparable open run had been opened from a file: a session file of version 15 or earlier and a
   browser-recovery record of one store each run's completion time but not its wall time, so such a
   run has none; the estimate skips it and uses an older run of this tab with a wall time, and with
   none shows no estimate. Since [session version 16](#optical-session-files-version-16) an
   open-boundary run keeps its time in files, project files and browser recovery: a run opened,
   added or restored from such a file has a time and counts like a run of this tab (a run that
   was resumed keeps the server's compute time only, which the line then uses). A closed run's wall
   time is still kept in this tab only. A **Turn off group index** button sits beside
   the line while the option is on; it is the option's own edit (Undo takes it back, Messages says
   what the check box says), and the line then reads as for the option off. The group index stays an
   input: no run turns it off. Testers of round 23 kept it on from one run to the next and waited
   3:20 to 4:00 for open runs with *Computing job … 2:00* alone in view; on 2026-11-24 the T18 open
   run took 68 s without and 199 s with it. The heated model has no group index and its line is
   unchanged. The line sits in a box of
   fixed size, so the ribbon does not move when it changes (round 23: except while the slab warning
   below needs more room). Choosing **Open boundary** while the
   group index is on adds a warning to Messages: *Group index is on: open-boundary runs with it take
   about three times as long.* The options keep their state between tasks. Since round 31 (K2), when
   the group index was carried over (on before the last run completed in this tab, and not turned
   off since), **Run study** for an open boundary asks first, in a dialog *Group index is still on*:
   *This open-boundary run with group index takes about 3 min (3 solves).* (the line's estimate; *…
   about three times as long (3 solves).* without one) with **Run with group index** (the run as set),
   **Turn off group index and run** (the check box's own change, then the same run as unticking it and
   pressing Run study: the same document, values and record) and **Cancel** (Escape too; nothing is
   run or changed). Focus starts on the first button. It does not ask when the group index was turned
   on after the last completed run, for a closed window (where only the slab question below can ask),
   or for the multiphysics model; both questions never apply to one run. Round 31's testers ticked
   the group index for one task and two of five then ran open-boundary runs of about 4 minutes with
   it on that the task did not ask for.
   Set the core mesh size in **Mesh**.
3. Optionally generate **Mesh** and review **Study → Check inputs**. These actions
   do not calculate optical fields. Inspect or export the solver JSON if needed.
4. Select **Run study**. Results keep the inputs used by that run,
   even if you edit the model while waiting. Stop waiting pauses observation only.
   An input edit replaces the completion message, so it never describes edited inputs. The run
   banner (*Optical run complete…*, and **Stop waiting** while a run goes) is part of the view's
   title row, after the view title (*Results*, *Comparison*): it covers no heading and no control,
   and the row keeps its height, so it never moves the panels when it appears or leaves. The
   *Optical run complete…* banner leaves 6 seconds after it is shown (the result page drawn), or at your next click, tap or key press if
   that comes first; Messages keeps the words.
   The dock heading, the status bar, the title and the step bar describe the run being viewed
   (the selected run), named by its number with its name: after a run *Run 1 · solved from
   the current inputs* (the status bar adds *press Run to solve again*); when the viewed run has
   other inputs, after an edit or with an older run selected, both geometries, *Run 1 · design A
   600 × 300 nm · current inputs 700 × 300 nm*; several shapes are named by name and size as in the run list, *Run 6 · Core 500 × 220 + Substrate 3000 × 700 nm* (round 17; it read *2 shapes*) (with the same geometry, at most two of the
   settings that differ: *· current inputs differ: Wavelength 1550 → 1310 nm*) (the status bar names the source of the current inputs when another run has them,
   *current inputs from Run 2 · Design B* (round 18; it read *Run 2 has them*), else *press Run to compute them*), and when no input was edited the title adds
   *viewing Run 1 · design A (other inputs)* on Results and Compare, so the difference does not
   read as unsaved edits (on the Model tab the title describes the current inputs only). When an
   edit, Undo or Redo leaves the current inputs and study settings equal to a run's (geometry,
   materials, wavelength, mesh, Modes to find, group index, boundary and search targets), Messages
   adds the heated model's sentence after the edit's own message, *No need to run: Run 5 already has
   these results. Run study adds a copy with the same values.*, with **Show Run 5**, which shows
   that run under Results and changes no input (round 18). Since round 20 the edit's message then
   keeps its own sentence and drops its request to run (*Modes to find set to 3. No need to run: Run
   6 already has these results. …*); an edit no run matches keeps *… Run explicitly to compute new
   results.* Run study still runs if pressed. Under
   the Inputs row of the selected run, **Use this run's inputs** loads that run's inputs (and its
   Modes to find and group index option) as the current inputs at once, without a question,
   since the runs stay as they are. Messages lists only the settings that change, from → to
   (*Current inputs set from Run 1 · design A: Width 700 → 600 nm · Modes to find 4 → 2. The next
   run uses them; Undo takes them back.*), and the same words stay in the run panel where the
   button was until the next input edit. It is one input edit, so **Undo** takes all of it back, Modes
   to find and the group index option included, and **Redo** applies it again; before any run *Nothing is computed until you press Run* and *Optical adapter
   ready · explicit Run required*. A run keeps its number while the tab is open (round 17): a new run takes the largest number used
   so far + 1, so when the 20-run limit drops the oldest unpinned run the others keep theirs, and
   Messages names the dropped run (*Run 3 (closed · 4 modes · 700 × 300 nm) was dropped: up to 20 runs are
   kept; pin a run to keep it.*; Add runs from file names its dropped runs the same way). Since round 23
   (E4) every drop word names a run with the parts of its run-list label: the boundary (*closed*,
   *closed near 2.46*, *open (PML 1 µm)*), Modes to find when not 2, *n_g*, then the geometry, so
   *Run 4 (closed · n_g · 600 × 300 nm)* is the run listed as *Run 4 · closed · n_g · 600 × 300 nm ·
   Silicon*; until then it read *Run 4 (600 × 300 nm · 2 modes)*. This holds for the line beside Run
   study, the dropped words, the swap button and the Pin notice; the heated model keeps its own names. Since round
   18 the box beside **Run study** says it before the run, while 20 runs are kept and one is not
   pinned: *If you run: drops Run 3 (closed · 4 modes · 700 × 300 nm) · pin it to keep it* (round 20; it read
   *Running drops …* before, as if a run were under way), with **Pin Run 3**,
   which pins that run and moves the line to the next unpinned run, or removes it. Since round 22
   (V4) Messages then names the run the next result drops instead: *Run 3 pinned. If you run: drops
   Run 4 (closed · 4 modes · 700 × 300 nm) · pin it to keep it* (while a run computes, *Run 3 pinned. When
   this run finishes, Run 4 (…) is dropped*); the usual pin message only when nothing would be
   dropped. Since round 21 the line is hidden while the current inputs equal a run's, when
   Messages says *No need to run: Run 6 already has these results*, and returns once they differ
   from every run (the heated model's line, below, follows the same rule for its model). Since round 21 **Run study** starts at once: the dialog that rounds 19 and 20 showed
   before such a run (*Running drops Run 3 …* with Pin Run 3 and run, Run and Cancel, and its
   *Waiting for your answer* words) is gone, because a run left waiting for an answer computed nothing
   while its user looked away. While the run computes the line reads *When this run finishes, Run 3
   (closed · 4 modes · 700 × 300 nm) is dropped*, and **Pin Run 3** works then too: it keeps Run 3, and the
   line names the next unpinned run, if any. Pin is not offered when pinning would leave fewer
   unpinned runs than the result must drop (the last unpinned run: the result needs its slot). The
   drop happens only when the result arrives, the oldest unpinned run then; Messages adds *Run 3
   (closed · 4 modes · 700 × 300 nm) was dropped* after the run's own message and, when another unpinned run
   exists besides the new result, a button **Keep Run 3, drop Run 4 (closed · 4 modes · 700 × 300 nm)
   instead**, Run 4 being the oldest such run. It brings Run 3 back at its place and drops Run 4:
   *Run 3 (…) is back; Run 4 (…) was dropped instead.*, with no further button. When every other
   earlier run is pinned no swap can be offered, and since round 22 (V4) the words say why: *Run 3
   (…) was dropped; every other earlier run is pinned, so no other run can be dropped instead*. The tab never holds
   more than 20 runs (six before [run retention](#keeping-runs-values-and-fields)). The button works until the next Run study starts or the run list is replaced
   (a file opened, a session restored, runs added from a file, Start new); a stale one does nothing
   and is removed. It is kept in memory only. Add runs from file still names its dropped runs with
   the sentence above. Since run retention the limit is 20
   runs, and their fields are kept within one budget ([Keeping runs](#keeping-runs-values-and-fields)). Since [session version 12](#optical-session-files-version-12) files and browser
   recovery keep the number whenever it is not the run's place in the list, and File › Open, Open
   project and Restore keep it: after a file whose largest number is 8, the next run is Run 9. A
   file of an earlier version numbers its runs from 1 in file order, and runs added from a file
   continue after the largest number (*Added Run 2 and Run 4 of design-b.json as Run 9 and Run
   10.*). No message of an open or a restore speaks about numbering (round 19 said *Runs are
   numbered from 1 in this tab; …* after every open): a session written before version 12 holds no
   run numbers; its runs are numbered by their place in the file. Studio writes an older version
   only when that numbering is exact. A current run that this tab did not
   compute says where it came from instead: *Run 2 · read from file, not recomputed* after Open
   session, *Run 2 · recovered from this browser, not recomputed* after a recovery; the status
   bar adds *has the results of the current inputs* (round 20; it asked *press Run to compute it
   here* before, beside a run that already has them). Run list entries name a run by its number with its
   name, then its boundary, *Pinned · Run 1 · design A · closed · 600 × 300 nm · λ 1550 nm ·
   3:50:12 PM*, and give the time with seconds; the Compare pickers, the Compare headings and the
   n_eff table's run lines name runs the same way. The boundary tag, *closed* or *open (PML 1 µm)*,
   comes right after the run number and name, so a label cut short in a picker still shows it. A
   run of several shapes names each shape and its size, the first three, then *+N more*: *Run 7 ·
   open (PML 1 µm) · Core 500 × 220 + Substrate 3000 × 700 nm · Silicon · λ 1550 nm*. Since round 21
   the tag is followed by what the study computed when it is not the default, so two runs of one
   design read apart: *· 4 modes* (*· 1 mode*) when Modes to find was not 2, and *· n_g* when the
   group index was computed: *Run 7 · open (PML 1 µm) · 4 modes · n_g · Core 500 × 220 + …*. Both come
   before the geometry; a picker too narrow for the label cuts it at its end (the full label is its
   title text), so they stay in view. Compare opens with
   the two newest runs, the older as A and the newer as B (a run just computed is B). A pair
   picked on Compare, or a pair of two named runs, stays when new runs come. For a pair picked by
   hand Compare then reads *Run 5 is newer than this pair · Compare Run 5 with B*, and the button
   compares the newest run (as B) with the pair's B (as A); the pair is never replaced by itself.
   For a pair kept only because both runs are named it offers one action instead (round 24, B4):
   *Run 7 is newer than this pair · Compare the two newest: Run 6 and Run 7*, which shows the two
   newest runs as a new run would (*Compare Run 7 with B* is not offered beside it: one action
   reaches the newest pair). The project file stores that pair, and opening
   it shows it again; a pair read from a file that is not the two newest runs is kept as
   picked, unless both its runs are named: such a pair is kept because they are named (round 25,
   A3), so after a new run Compare offers *Compare the two newest: …* as above. The run
   list shows the newest first, so on Compare the two cards end with a *Compare A* and a *Compare
   B* badge (read out as *· Compare A* and *· Compare B*). A pick whose run is gone sets both back to that pair. Exactly one run card
   reads as selected (the pointer over another card changes only its border). On Compare a click on
   a run in the run list selects it (Run name and the run commands act on it) and Compare stays
   as it is: A and B are chosen with the pickers above the plots (named *Run A* and *Run B* for assistive
   technology, with the full run label as their title, round 17; since round 31, K3, their visible
   labels read *Run A* and *Run B* too, where they read *A* and *B* and three of five testers did not
   find how to choose runs; no horizontal scroll at 1440 × 900 or 390 × 844), and **Open Run 1 · design A in
   Results** under the list shows the selected run in Results. While something holds Run (input
   errors, a computation or job in progress, an unsupported input), the heading repeats the
   status bar's words instead.
5. Type a **Run name** and press Enter: a named run is pinned, so new runs do not
   replace it. There is no separate Pin button: **Unpin this run** releases a pinned run,
   and Enter in Run name pins a named run again. Change the model and run again,
   then use **Compare** to choose A/B, matched modes, component, probe and line profile.
   The two field plots come first, headed by the side and the run (a run named *A* on side
   A is not named twice), drawn on the window Results draws for the same run, centred on the
   core, and as tall as the Results plot; when Compare opens, its pane scrolls so the middle of
   the plots is in view with the matched-modes picker still above them. The probe line
   (*No point selected.*) is under each plot, and the sentence naming the geometry, wavelength
   and core mesh of A and B follows the plots. Below them a table matches the modes of A and B by field overlap
   ([matching modes](#matching-modes-in-compare)): one row per matched mode, *1 ↔ 1* (A mode 1 ↔
   B mode 1), with both polarizations, the overlap, n_eff of A and B, Δn_eff (B − A), Δ % of A,
   A_eff, absorption loss and n_g of A and B; the line above it names each run (name, size, λ).
   n_eff has 8 decimals everywhere (results, mode list, Compare).
6. **Save** (**File › Save**, Ctrl+S), the first save button, creates a portable [project file](#project-files)
   with every model of the tab, its retained results and view settings; **File › Export › Model with runs
   (session file)…** writes this model alone, named from the application and the local
   date-time (for example `optical-waveguide-session-2026-11-21-1305.json`) in the
   browser's Downloads (Studio's name dialog lets you change the name), or written to the file
   you choose in the browser's save dialog where it has one
   ([where Save As saves](#file-menu-and-file-kinds)). Studio hands a download to the browser and
   cannot know that it was kept (a download can be cancelled), so Messages reports *Session file
   … sent to your browser's Downloads*; after the save dialog's write it reports *Saved to …*.
   When no run has the current inputs, the notice says so: *Current inputs (650 × 300 nm) have no
   run yet.*
   Opening a project or session file and restoring from this browser make current the inputs the
   file or record kept, which are often those of the last run saved, not of the first. Since round
   33 (M1) the Messages line of such an open or restore (for a project, the optical model's part)
   ends with one sentence that names them: *Current inputs are Run 2 · Design B's.* when they are a
   run's inputs (the newest such run, as for *has the results of the current inputs*; *Current
   inputs are Run 3's.* for a run without a name), else *Current inputs (650 × 300 nm) have no run
   yet.*; nothing is added when the model has no runs. The heated model's messages are unchanged.
   Since round 34 (M2) a line that names more than one model (the project open line and the
   two-model restore line) starts that sentence with the optical model's title as the line names
   it: *Optical waveguide: current inputs are Run 2 · Design B's.*, *Optical waveguide: current
   inputs are Run 3's.* or *Optical waveguide: current inputs (650 × 300 nm) have no run yet.*; a
   line that names one model keeps *Current inputs are Run 2 · Design B's.*
   The header holds the one save indicator, and the footer repeats it word for word: the
   current file's name and its state, *design-a.json · downloaded 03:42* (or *design-a.json
   · saved 03:42* after the save dialog's write) until the next edit or run, then *design-a.json ·
   changed since downloaded* (*· changed since saved* after the save dialog's write, *· changed
   since opened* after **File › Open…**, *· changed since restored* after a restore). After a
   download the header and the footer have the title text *Your browser may have added “ (1)” to
   the file name.*, and the Save As name dialog says *Later saves download again under this name;
   your browser may add “ (1)”.* The next **Save**
   downloads under the same name without asking. **File › Export › Model file…**
   keeps the model without results; while completed runs are not in a session file, the indicator says *Not saved
   to a file · kept for recovery in this browser* (*· updating browser recovery* while it
   writes, *· browser recovery unavailable* if it cannot), or *design-a.json · changed
   since downloaded · kept for recovery in this browser* after a file save.
   After **File › Open…** the header says *Opened …* with the file name, and after a
   recovery *Recovered from this browser*. Browser recovery keeps the session file the notebook
   was last sent to or opened from, and whether the notebook still matched it, so a recovered
   session names it: *Recovered from this browser · same as file …json* when it still matched,
   *Recovered from this browser (last sent to a file: … at 13:05; changed since)* or *(opened
   from …json; changed since)* when it had changed, *· not saved to a file* when no file was
   saved or opened. A restore that still matched its file makes that file the current file:
   **Save** downloads under its name at once and **Save As** suggests it. These titles, and
   *… · downloaded …* (or *· saved …*) after a
   save, last until the model or a run changes (an input edit, a run added, renamed, pinned or
   unpinned) or another open: a tab click (**Library**, **Model**, **Connections**, **Results**,
   **Compare**), a selected run, a Compare choice or a field view is not a change. After a
   change the title says what changed: *design-a.json · changed since downloaded* for an input edit
   (*Unsaved inputs* when the model has no current file), *design-a.json · changed since downloaded ·
   kept for recovery in this browser* for a run. The header has no revision counter. A Width edit by an odd
   number of nanometres gives a half-nanometre Left x: the centre is kept exactly, Messages says
   where Left x moved (*Width set to 600 nm. Left x moved to −300 nm to keep the centre.*), and
   typed values are not snapped to the drag step (**More about width and height** under
   the size fields). Wait for *kept for recovery in this browser* before relying on local
   recovery (**Workspace tools** shows when it was last updated). After a reload or a
   Studio restart, the start page shows **Continue where you left off**: one way back for each
   piece of work (a project file, or a model's records without one). Its note reads *Restore brings
   back completed runs kept in this browser, without recomputing.* (until round 30 it went on
   to name Open file… as a second way back). The box appears once Studio has read every record kept
   in this browser, so its first offer is final; until then the Library shows Open file… and the cards
   without it (before, the newest button could restore one model of a project for a moment before it
   offered both). The first and most prominent button (filled) is the newest stored session
   with runs, whatever its model (round 19), *Restore newest from this browser: Optical waveguide ·
   6 runs · Run 1, …*, or both models of a project (below). The line under it says how this browser
   copy compares with the file its record names: *Kept in this browser 11:40 AM · not saved to a
   file*; *… · same as heater-study.json, saved 11:12 AM* (or
   *same as heater-study.json as opened* for a file opened here, which has no save time); *… · newer
   than heater-study.json, saved here 11:12 AM* (or *as opened*); *… · last linked to
   heater-study.json* when the record does not say. *Kept in this browser* is the browser copy's
   time; *saved* is only ever a file's save time. *Newer than* compares with the file as this
   browser last saved or opened it: a later save of that file on another computer or in another
   browser profile is not known here (the record stores no file hash or time of its own). When the
   other model of the project has its newest record apart (not the pair) and its runs are not in
   the tab, a second button offers it, *Restore from this browser: Heated silicon waveguide · 1 run ·
   Run 1*, with *Older · kept in this browser …* under it. Every other stored session is folded
   under the closed **Earlier copies in this browser (N)**: *Restore Optical waveguide · 2 runs ·
   Run 1, Run 2*, with *Older copy · kept in this browser 11:12 AM · matched heater-study.json as
   saved 11:12 AM* (or *matched … as opened*, *not saved to a file*, or *last linked to …* when the
   record had changed since that file or does not say: an older copy never says *same as* or
   *newer than*, which a later save may have made stale). **Not now (choose a model below)** closes
   the box to its heading; opening the heading shows the same buttons again. The box stays hidden
   while the tab holds optical runs. (Until round 30 every session was a button of its own, each
   with *· saved …* (*· kept …* since round 29, L2) and *· older*, and each model card repeated its model's newest record.) After a restore, the record
   restored is left out of the lists and the remaining ones stay listed under Workspace tools
   (*Restore earlier session from this browser · …*) without a reload. **Open file…** has one
   fixed place, at the top of the Library (the project name at the right of its row) and above the box and the cards,
   whatever they offer, with no note beside it (until round 32 a line there read *A project file is the copy
   that moves between computers; browser recovery stays in this browser.*). It does what **File › Open…** does. The Library page has one phrase for browser recovery,
   *Restore from this browser*; **Open file…** is for files. A restore opens the page
   shown when the record was written (Model, Results or Compare) with the run that was
   selected; a record written before Studio kept the page, and an opened session file (which
   names no page), open Compare for two runs or more, else Results. Over a workspace with default
   inputs and no results, an open or recovery asks nothing. Otherwise **Open saved
   session?** (or **Recover saved session?**) lists the runs with their names and pins
   and the comparison that come back, what is replaced, and only the physics present.
   Before a model is chosen, the header reads *No model chosen*, the status bar
   *Choose a model to start* and the Study sequence lists no steps. A model just chosen
   reads *New model · not saved* until its first edit, then *Unsaved inputs*. The start
   page says what choosing does: it sets which physics the model solves, keeps the
   dimensions you entered and the runs you completed, and Undo takes it back between the
   optical, steady heat and Joule heating models; the heated silicon waveguide has its own Undo
   for its edits, and you leave it by choosing another model. Each model's note says what Save
   session keeps of it: the inputs and runs of the optical model, the inputs of steady heat and
   Joule heating (their results stay in the tab), and the heated silicon waveguide with its runs.
   Opening the heated model over optical runs says in one line of Messages *Optical waveguide runs
   stay in this tab · Library › Optical waveguide returns to them*; **More** after it says that the
   tab holds them until it is closed or reloaded, then what holds them after that: **Library ›
   Continue where you left off › Restore** (browser recovery, which keeps the four newest sessions) or **Open
   session** with the session file that holds them, or that nothing does. While the tab holds none
   of a model's runs and browser recovery holds a session of it, for example after a restart, that
   model's card says so in a line that is not a control, *Kept in this browser · 2 runs · Restore at
   the top of the page*; the restore itself is in the box above. Choosing the card opens the model
   without those runs, and the records stay listed. (Until round 30 the card had its own *Restore
   from this browser · …* button and **Start new (no runs)**, which repeated the box.) Each card ends in **Open model**; the card of a model already in the project, shown or not, ends
   in **Return to Optical waveguide (2 runs)** instead (round 18; *Open model* read as if it might reset
   the model), or **Return to Optical waveguide** for a model without runs; since round 20 the words
   name the model (*Return to Heated silicon waveguide (1 run)*), so two such cards never read alike. While another model is shown, it shows the model as it was left, with its study
   settings; from the optical model's own Library page it sets the study settings back to
   their defaults and keeps the shapes, the wavelength and the runs. When one of them is set, the card reads *Open Optical waveguide
   with default study settings (2 runs kept)*, and the message says that Undo restores them. Its description ends in
   *Runs stay in this tab when you switch models; this browser can bring completed runs back after you
   close it.* (round 28, G4; *Runs stay in this tab until you close it.* before, which browser recovery
   contradicted): choosing a model keeps the runs this tab holds, and the restore offer brings back the
   browser's runs. Opening a model of the tab that has
   runs lands on its Results, whatever page it was left on (round 17; round 16 returned to Compare
   too): the optical model with the run last viewed, the heated model with its last result page; a
   model without runs opens on Model. The page starts at its top. When the other model of the project is
   in this tab, the line under the newest button ends in *· Heated silicon waveguide · Run 1, Run 2
   already in this tab*, naming the runs the tab holds. Every recovery entry names its
   model, its run count and its runs (*Run N*, with the run's name if it has one), for example
   *Optical waveguide · 2 runs · Run 1 · design A, Run 2*. The Workspace tools list (*Restore earlier
   session from this browser · …*) also names the session file its record was opened from or last
   sent to: *· same as file …json* when the record still matched it, *· file …json, changed since*
   when it did not, *· file …json* for a record written before Studio kept that, and, since round 18,
   the other model of the same project file when browser recovery holds a record of it, *· also in
   this project: Heated silicon waveguide · Run 1*, or *· … (already in this tab)* when the tab holds
   that model's runs (it said *(restored separately)* until round 30).
   Since round 20 the newest offer in the box above the cards
   restores both models of a project while the tab holds runs of neither: *Restore newest from this
   browser: Optical waveguide (6 runs) and Heated silicon waveguide (2 runs)*. Its line says *same as*
   the file only when both records are the same as it, else *newer than*, with the newer of the two
   records' times. It restores the newest record as its own button would, then, once that
   restore has completed (a load question answered with Replace; Cancel stops both), the other
   model's record, found again by its model, time and file, and shows the newest record's model on
   Results; Messages reads *Restored Optical waveguide (6 runs) and Heated silicon waveguide (2 runs)
   from this browser, not recomputed.* (round 19 to 21 added a numbering sentence, gone since
   [version 12](#optical-session-files-version-12)). The project name and file come back as each record holds them (when the records
   name different projects, the newer record's name); when both
   records still matched the same project file the header reads *… · saved …*. If the second restore
   fails, the first stays, Messages names the model not restored (*Heated silicon waveguide was not
   restored: …*) and that model's record stays offered. Between the two restores (the second model's
   record read and checked by the server, then its question answered) a project save waits: *Project not saved:
   both models are still being restored from this browser; save once they are both back. Nothing was written.*
   Before, a save then wrote the project, under its remembered file name, with the first model alone and no
   word of the other. While the tab holds runs of one of the models the
   offer restores its own model only, as before, and its line names the other *already in this tab*.
   Since round 21 the box does not list the other model's own record again while the newest offer
   restores the pair (now neither as a second button nor as an earlier copy), and an older entry
   leaves the other model out: it named the other model's newest record, whose runs may have been
   made after the older entry was saved. Every restore from this browser
   first writes this tab's pending recovery save (at once, not after its 0.7 s timer), so the record
   it continues is the one stored: before, the second restore of a pair could continue a record
   this tab replaced while the server checked the model, and every later save then read as another
   tab's change (*browser recovery changed in another tab*) and automatic recovery stopped. A
   change another tab made is still detected as before.
   Each stored session is listed once, newest first:
   records with the same inputs (or model) and runs are one session even when their view (page,
   field view), selected run, Compare choice, the runs' origin (computed here, opened from a file
   or recovered), file link or save time differ. The newest is shown, naming the file if any of
   the merged records named one, and the session open in this tab is not offered. The start page uses
   one word, model: the **Library** tab, *Choose a starting model*, *Model library ·
   Choose a model*. A card's tag names the solver it runs, *Optical mode solver*, *Heat conduction
   solver*, *Electric current and heat solver*, and the heated silicon waveguide *Heat → optical
   modes · coupled*; nothing computes until you press **Run study**.

Use **Add runs from file (inputs unchanged)** to add results to the current notebook while keeping
the model. Use **File › Open…** to replace both model and notebook. *Result for the current
inputs* and *Current inputs differ from this run: this run 600 × 300 nm · Silicon, current 700 ×
300 nm · Silicon* (only the parts that differ: geometry, wavelength, core mesh) say which design a
result belongs to, in Results and in the selected run's settings. The line under the Results
heading names each part once: the parts that differ with both values, then the others,
*…, current 700 × 300 nm · Silicon; unchanged: λ 1550 nm · core mesh 30 nm*. Since round 23 (E6) the
optical line names every input a run is compared by (its study signature) when either side is not
the default: the shape positions when only they differ (*at Core (-300, 0) nm*), the boundary with
its PML thickness and open edges (*closed window*, *open boundary (PML 1 µm) on left, right and
bottom*), the search (*highest n_eff*, *nearest to n_eff 2.46*, an open boundary's *search near
2.46*), *Modes to find 4* and *group index on* or *off*: *this run 600 × 300 nm · Silicon · closed
window · highest n_eff · Modes to find 2 · group index on, current Core 500 × 220 + Substrate 3000 ×
700 nm · Silicon · open boundary (PML 1 µm) on left, right and bottom · search near 2.46 · Modes to
find 4 · group index off; unchanged: λ 1550 nm · core mesh 30 nm* (until then the boundary, the search
and an unchanged n_g were left out). Runs and inputs of the default study read as before; the step bar's Results step
describes the run shown (*Result for these inputs* or *Current inputs differ from this run*), and
clicking it shows that run. Steady heat and Joule heating results use the same words. In optical
Results the modes table comes first, then the field plot with its sample and line profile. Between
designs, Compare pairs modes by field overlap, not by rank; the dock note on Results and Compare
reads *Each result keeps the inputs it was run with · Compare matches modes by field overlap ·
convergence not certified*.

## Working with a model

Choose a model, select a body or boundary in the model tree or drawing,
and edit its properties in the inspector. A selected shape's **Name** and **Material** fields each
have their own label (`for`), so a screen reader and a test name them by that word alone (round 19;
the Material label used to wrap the list and read its choice too). The optical application runs a real
2D mode calculation. The Heated silicon waveguide application runs steady heat and
optical modes as one coupled model ([Multiphysics models](#multiphysics-models-heat--optical-modes)). An older input
file with all four interfaces on opens the earlier conceptual preview, whose diagram,
voltage and mechanical selections run nothing.

The optical adapter accepts up to eight shapes inside the window x = ±1500 nm,
y = ±1200 nm: rectangles, circles and polygons with 3–12 vertices in a silica
background. Each shape is silicon, silicon nitride, silica, air, sapphire, lithium
niobate, indium phosphide, gallium arsenide, calcium fluoride or magnesium fluoride,
with lossless physmat data across 1400–1700 nm. Sapphire, lithium niobate and
magnesium fluoride are uniaxial crystals; the workspace uses their ordinary index
as an isotropic material, so it does not model birefringence or crystal
orientation. At least one shape of a material above the silica index (silicon,
silicon nitride, sapphire, lithium niobate, InP or GaAs) is needed to guide light. Shapes are drawn in list order and
**later shapes win where they overlap**, as in the simcase geometry contract; for a
rib, draw the slab first and the ridge after it. Rectangles and polygons are
submitted as their corner coordinates, so shapes that share an edge in nm share it
exactly in the solver document. Set the wavelength (1400–1700 nm) in
**Optical modes** and the core mesh size (20–60 nm) in **Mesh**; new models start
with one 500 × 220 nm silicon core at 1550 nm and 30 nm. The core mesh size applies
to those guiding materials; silica, air, CaF2 and MgF2 shapes use the graded
background mesh. The window is fixed at [-1.5, 1.5, -1.2, 1.2] µm, with PEC
boundaries. **Modes to find** (in **Optical modes** and in **Study**; a whole number from 1 to
8, 2 by default) sets how many modes a run asks for; the engine keeps the modes above
n = 1.45 (Re n_eff), ranked by Re n_eff. When fewer are guided, Results says so above the modes
table, *Found 3 of 8 modes above n = 1.45*, and the table has those rows. Each result shows the
shapes, wavelength and core mesh it used and keeps the count it asked for.

Modes to find is saved with the model: the model file, a browser draft, browser
recovery and a session's input keep it ([version 8](#study-settings-in-input-files-version-8)),
and each run of a session keeps the count it asked for. A change to it is an input edit:
**Undo** and **Redo** cover it, and the title reads *Unsaved inputs* until it is saved. Opening an
input file sets it from the file, 2 for a file of version 6 or 7 (an earlier Studio left it
unchanged). Opening a session sets it from the session's input when that is of version 8, else
from the selected run, as before; so a session saved at 2 modes while a run of 4 was selected
(its input is version 7) opens at 4, as such files did before. A new model starts at 2. With 2 modes the
solver document is byte for byte the one earlier Studios sent, so its n_eff, TE fraction and
effective area are unchanged.

**Also compute group index (3 solves)** in **Study** and in **Physics › Optical modes** (one box
shown in both, off by default; its note reads “Also solves at λ ± 1 nm and takes n_g from the
change (about 3× slower). Off: one solve, no n_g. n_g includes the dispersion of the materials
(evaluated at λ ± 1 nm).”, and ticking or clearing it says in Messages
what the next run does, *Group index on: the next run also solves at λ ± 1 nm and gives n_g (about
3× slower).* or *Group index off: the next run is one solve, without n_g.*) adds
`results.group_index = {"wavelength_step": "1 nm"}` to the run's document. Every material of
the optical model is a physmat record, and the engine evaluates each one at every wavelength it
solves (λ, and λ ± 1 nm for n_g), so n_g includes the material dispersion; **Physics › Optical
modes** says so under **Material data**: *physmat materials, evaluated at each wavelength solved*. The engine then also
solves the same mesh at λ0 − 1 nm and λ0 + 1 nm, with each material evaluated at each
wavelength, and returns n_g = n_eff − λ0 dn_eff/dλ0 by a central difference. The run takes about
three times as long ([group index of a single study](group_index.md)). With the box off, the
document is the `optical-shapes-v8` document as before, byte for byte. With it on, the only
difference is `results.group_index`, and n_eff and the fields at λ0 are the same values. The
box is saved with the model, like Modes to find, and **Undo** and **Redo** cover it. A new model
starts with it off. Opening an input file sets it from the file (off for version 6 or 7). Opening
a session sets it from the session's input when that is of version 8, else from the selected
run. **Use this run's inputs** sets it from the run: on for a run with n_g. It is part of the study a run is compared with: with the box on, a run without
n_g is not of the current inputs, and a document check made with the box off is of earlier
inputs. The adapter stays `optical-shapes-v8` and the run's `settings` are unchanged. The run
table CSV has n_g in its `group_index [1]` column.

A run with n_g keeps it in the version 9 slots `group_index` and `group_index_method`. Its
document is rebuilt from its settings, as for any run, with `results.group_index` added, whose
`wavelength_step` is the step named in `group_index_method`.

Material indices are evaluated at the chosen wavelength; the lower limit stays
inside the silicon data range. A coarser core mesh is faster and gives smaller
session files, but changes n_eff: for a 500 × 220 nm silicon core at 1400 nm,
20 nm and 60 nm meshes differ by about 0.01. Compare designs at the same mesh
size, and refine the mesh to judge whether a difference is resolved. The fixed
window and PEC edges matter more at longer wavelengths and for small cores; these
settings do not certify mesh or window convergence. Large silicon or silicon nitride
areas at a fine core mesh take longer and produce large results: a silicon block
filling the window at 20 nm took about 22 s and returned 14 MB in a Linux check, so
a session with several such runs can exceed 16 MiB. Export single runs instead (**Export this run**). Use the existing editor for
other supported optical studies; this workspace does not expose all engine APIs.

Invalid numeric drafts stay visible across navigation. Resolve or discard them
before saving, opening or running. Undo/redo keeps up to 60 edits; result input
restore creates a new edit. Panel widths can be adjusted on wide screens and
are stored in this browser. Input revisions count edits in this tab only; they are
not shown in the header and are not Git commits.

The model drawing has Zoom in/out, Pan and Fit view controls. Focus the drawing
and use +/−, arrow keys or Home. Zoom is limited to 100–400%; each view retains
its camera while navigating this tab. The conceptual preview remains schematic. The optical-only view shows a
2D cross section with equal x/y scale and dimensions in nm, drawn from the same
shapes as the submitted document: every shape in draw order over the silica
window x = ±1500 nm, y = ±1200 nm. The view opens fitted to the window; **Fit view**
returns there and **Fit shapes** zooms to the current design. A faint grid marks
every 100 nm, with stronger lines every 500 nm; it is for reading positions only. Select Boundaries to inspect the four fixed PEC
edges; these are read-only optical conditions, not thermal/mechanical assignments.
This is not a CAD editor. Camera changes do not change inputs, edit history, saved
files or computed fields.

In optical Geometry, the inspector lists shapes in draw order. Add, duplicate,
delete or move a shape earlier/later; rename it and choose its material. Edit
rectangles by left x, bottom y, width and height, circles by centre and radius,
and polygons as one `x, y` vertex per line (applied when the field loses focus;
edges may not cross or touch). Values outside the window or below 10 nm stay as
invalid drafts that block saving and running; another shape cannot be selected
until they are corrected or restored.

**Align** moves the selected shape so its bounding edges meet exactly: centre it on
x = 0, rest it on y = 0, or place it left of, right of, on top of or below a
reference shape, or centre it on that shape. Touching edges are then identical in
the submitted document. An alignment that would leave the window is refused and
the shape stays. **Drag step** (1, 5, 10 or 50 nm) sets how far a drag moves and
the grid edges and vertices snap to; it is a view setting, not part of the model.

With Bodies selected, click a shape in the drawing to select it. Drag the selected
shape to move it, drag a yellow handle to move one rectangle edge, a circle
radius or a polygon vertex, and release to apply. Dragging follows the drag step (5 nm by default); with the
shape or a handle focused, arrow keys move by 10 nm (Shift: 1 nm). A preview does
not change the model until release; Escape, pointer cancellation, window resize,
focus loss and page hiding discard it. Moves are clamped to the window, and each
completed gesture is one undoable edit. The drawing transform is captured at
gesture start, so zoom and pan do not change the unit conversion.

## Steady heat plate

Choose **Library → Steady heat conduction** to edit a steady heat problem
without JSON. The plate is one homogeneous rectangle with its lower-left corner at
(0, 0), sized in mm, with constant isotropic conductivity k [W/(m·K)] and a uniform
heat source Q [W/m³]. Select a side in the drawing or open **Heat transfer** to give
each side one condition: insulated (zero flux), a fixed temperature [K], an inward
heat flux [W/m²] (positive enters the plate, as the document's `inward_heat_flux`) or
convection with h [W/(m²·K)] and an ambient temperature [K]. **Mesh** sets the structured divisions along x and y and
shows the node and triangle counts against this server's limits.

Run is enabled when the inputs determine the temperature level (a fixed temperature
or convection with h > 0 on some side), adjacent fixed sides agree at their corner,
and the mesh fits the server limits; the reason is shown otherwise. Invalid values
stay as highlighted drafts that block running and saving until corrected or
restored. **Run study** builds a `thermal.steady2d` document (see **Study** for
the exact JSON), validates it through the same public thermal routes as the classic
Studio page and solves it. Results show temperature (P1, interpolated in each
triangle) or heat flux |q|, qx or qy (constant per triangle) on the actual result
mesh with optional flux arrows, minimum and maximum temperature, and the value at a
clicked point. A result keeps the inputs it was computed with; after an edit it is
labelled as an earlier snapshot and **Restore run inputs** brings them back.

Heat inputs are saved in input files, drafts, browser input recovery and undo
history (project version 7, plate lengths in mm, a flux side as its inward heat flux). Heat results stay in the tab:
sessions, run history, comparison and browser notebook recovery remain optical-only.
Transient heat, region-wise or temperature-dependent materials and arbitrary
geometry are not part of this application (region-wise materials with Joule heating are
the [Joule heating application](#joule-heating-on-named-regions)); the classic page keeps the JSON
interfaces for them.

## Joule heating on named regions

Choose **Library → Joule heating** to set up steady Joule heating on named
material regions without JSON. The domain is a rectangle in mm with its lower-left
corner at (0, 0) and a background material; **Geometry** adds up to eight
rectangles, circles or polygons (later shapes win where they overlap), each a named
region of one material. **Materials** holds up to six named materials, each with a
thermal conductivity k [W/(m·K)] and an electrical conductivity that is either a
constant σ [S/m] or the linear resistivity model σ(T) = σ₀ / (1 + α (T − T₀)) with
its reference conductivity, reference temperature, coefficient α [1/K] and valid
temperature range. **Electric currents** gives each side an insulating boundary, a
fixed potential [V] or an inward current density [A/m²]; **Heat transfer** an
insulated boundary, a fixed temperature [K], an inward heat flux [W/m²] or
convection. **Mesh** sets the element size in mm. When a used material has the
model, the study is `joule.temperature2d` and **Study** sets the iteration: the
method, Picard (default) or Newton, the initial temperature and the documented
defaults (relaxation 0.5, relative tolerance 1e-10, 100 iterations, at most Studio's
500) with a temperature tolerance the form starts at 1e-9 K. Newton takes no
relaxation (the field is hidden and its value kept) and at most 17 steps, Studio's
cap: choosing it lowers the limit to 17 at most, and choosing Picard again sets the
limit back to 100. With constant materials it is `joule.steady2d`. The default model is
the two-material strip of the [region Joule checks](electric_joule.md#material-regions-temperature-dependent-joule-heating).

Run is enabled when a side fixes the potential, a side fixes the temperature or has
convection with h > 0, adjacent fixed sides agree at their corner (potential and
temperature), every given temperature lies in the valid range of every model material,
and no heat job holds Studio's one job slot (heat waits for a Joule job the same way); the
reason is shown otherwise. **Run study** builds the
document (shown under **Study**), validates it and runs it on Studio's
[Joule routes](electric_joule.md#studio-region-documents), with their region and mesh
limits; a refusal (for example two potentials at one corner, a mesh over the node
cap, an iteration that does not converge) is shown with its text. Results show
temperature and electric potential (P1) or current density |J|, Joule power density
and heat flux |q| (per triangle, with optional arrows) on the actual mesh with
region boundaries in Graphics, the balances (supplied electric power, Joule power,
outward heat, temperature range and the current through each fixed side, per metre of
depth) in Settings, the value at a clicked point, and the **Solver log** in the study
dock: its line gives the method and count ("Picard 31 iterations", "Newton 3 steps"),
the last temperature and conductivity changes and the three power balances, and
opening it lists every Picard iteration or accepted Newton step (|ΔT|, Δσ/σ, maximum T). With constant materials it says the problem was solved once. A result keeps its inputs;
**Restore run inputs** brings them back. Joule inputs are saved in input files,
sessions, drafts, recovery and undo history (version 7; the iteration method is an
optional key, absent meaning Picard, so earlier version 7 files load unchanged, while a
Studio from before the method was added opens a Newton file as Picard without a warning);
Joule results stay in the
tab, as heat results do. A run that ends after you switch to another application waits in
the Joule application; undo keeps following a running job, and opening a file discards its
result. In the multiphysics preview the interface boxes cannot leave electric currents and
heat alone: that combination is the Joule heating application. CI runs this application in a
real browser on Linux, macOS and Windows against installed wheels
([development guide](../../development.md)): Picard and Newton runs of the default model, a
refused Newton run shown with its text, and constant materials.

## 2D magnetics

Choose **Library → 2D magnetics** (*Transient magnetics* in earlier versions). The page runs five document types through
`/api/magnetics2d/run`:

- [`em.transient_eddy2d`](em_transient_eddy2d.md): eddy currents in time, planar or axisymmetric;
- [`em.eddy_current2d`](em_eddy_current2d.md): planar eddy currents at one or more frequencies, with their impedance;
- [`em.induction_heating_axisymmetric`](em_induction_heating_axisymmetric.md): one frequency and the steady temperature;
- [`em.rotating_machine2d`](em_rotating_machine2d.md): a machine turning in time;
- `em.rotating_machine_static2d`: an angle sweep of that machine.

It opens with the two-bar eddy-current example.

- **Open.** **Open example** lists seven shipped documents: two copper bars, a coil over a plate, a slotless 4-pole
  machine, a 12-slot 8-pole cogging sweep, the two bars at 50 Hz and 2 kHz, busbars under a laminated core with its loss, and a
  copper rod in an induction coil. **Open document** reads a document file; **Open session** reads a
  session file of this page.
- **Values.** The tree lists the kind, the materials, the drives or windings, the magnets, the flux walls, the times
  (or the rotor angles) and the rotor speed. A row opens its settings:
  - μr and σ per material;
  - each source's drive (current, field or voltage; constant or sine) and resistance;
  - a magnet's B_r and a flux wall's value;
  - the stop time and number of steps;
  - the rotor speed, which must turn the rotor a whole number of pitches per step (otherwise refused with the
    nearest speed that does);
  - the rotor angles, each a whole pitch;
  - at frequencies: the frequency (several, separated by commas, for `em.eddy_current2d`), each source's **peak** current and phase, and
    with induction heating the thermal conductivity k.

  The loss laws of a core, the period, and for the two time-harmonic types the flux walls, the applied field and the thermal conditions are shown,
  read only.

  A value outside its form is refused in named words before the document changes. Shapes (rectangles of an
  eddy-current document, layers and sectors of a machine) are edited in the document, not on this page.
- **Run.** Studio meshes first. A mesh above 50,000 nodes, or a sweep of more than 401 angles, is refused in its own
  words before the solve.
- **Fields.** A run keeps the time series at every instant. It keeps the field maps at the *kept instants*: every
  m-th instant from 0, plus the last, with m the smallest that keeps the run's record within 8 MB. The **Instant**
  menu lists them and says how many of how many are kept; a sweep keeps every angle. **Colour by** offers |B|, B_x,
  B_y (T, per triangle), A (Wb/m, per node) and J (A/m², per triangle). A machine's J is its windings' turns · I / area;
  a solid conductor's eddy-current density is not drawn. A machine's rotor is drawn turned by its angle at the
  instant shown. Clicking the field reads the value there.
- **Fields at a frequency.** The menu lists the frequencies. The maps are peak values, not rms: |A|, |J|, and for |B| the largest value in a
  period, which is the value a loss law reads. Induction heating adds the Joule loss density (W/m³) and the temperature (K).
- **Core loss.** A document with a [`core_loss` block](em_eddy_current2d.md#core-loss) also has the core loss density: one map per frequency, or
  one map for a run in time, over its last period. **Values** gives the loss in total and per region and, in time, the window, how far its ends
  and the period before differ. It is not part of the Joule loss.
- **Series and values.** **Time series** draws:
  - for eddy currents: each source's current and drive, the loss and the energy;
  - for a machine: the torque, each winding's flux linkage, current, voltage and induced voltage, the loss and the
    energy;
  - for a sweep: the co-energy, against the angle;
  - from two frequencies on: the loss per depth and each conductor's resistance and inductance per length, against frequency.

  **Values** gives the values at the end, or at the frequency shown. The torque is Arkkio's band formula; the page says when the
  machine's [cell diagonals](em_rotating_machine2d.md#cell-diagonals) give it the mesh-orientation offset.
- **Warnings.** The [warnings of the run](#warnings-of-a-run) stand above the field.
- **Runs and edits.** A result says when the document has changed since its run. The result of a run that ends after another document was opened is not kept.
- **Language.** With `?lang=ko` the page is in Korean. Refusals of the reader, names in the document, graph titles and the texts inside the field drawing stay in English.
- **Sessions.** **Save session** writes `{format: "openphysics-studio-session", version: 2, application:
  "magnetics2d", document, runs}` with up to four runs, and **Open session** reads it back. A Studio that does not
  run a record's kind refuses the session in its own words. These sessions are not part of a project file in this
  release.

Checks:
- `tests/simcase/test_studio_magnetics2d.py`: the route equals `simcase.run` and the solve on the route's mesh; the
  kept instants; the fields against numpy; the budgets and refusals.
- `test_studio_magnetics2d_fixtures.py`: four record fixtures on stored meshes.
- `studio_magnetics2d.cjs`: setters, refusals, tree, menu, rotor drawing, series, sessions and words.
- `test_studio_magnetics2d_harmonic.py`, `studio_magnetics2d_harmonic.cjs`: the two time-harmonic types and the core loss. The records equal
  `simcase.run`; the |B| map is within 3.8e-7 of the largest of 3600 phases (limit 1e-6).
- `tools/studio_browser/magnetics2d_browser.mjs`: a local browser check.

## Plates and shells

Choose **Library → Plates and shells** to run plates and shells. The page follows a shell's
[large deflection](#shells-with-large-deflection), below, and runs the two static document types of
[Plates and shells](mechanics_shell.md), through `/api/shell/run`: `mechanics.plate2d` (an isotropic Mindlin plate or
a ply stack in its rectangle) and `mechanics.shell3d` (a plane, cylinder or sphere shell over its rectangle). It opens
with the clamped steel plate.

- **Open.** **Open example** lists the shipped documents: the clamped steel plate, the [45/−45] angle-ply plate,
  the cross-ply cylindrical panel, the Scordelis–Lo roof and the roof that snaps through. **Open document** reads a document file; **Open session**
  reads a session file of this page. **Save document** (on the kind row) writes the document as the shipped examples
  are written (two-space JSON and a final newline).
- **Edit.** The tree lists the kind, the rectangle, the grid cells, the surface, the section and its plies, the ply
  materials, the material axis, the supports (plates: per side, and membrane supports for a ply stack) or held
  components (shells: each free, at zero, or moved by a value such as −0.2 mm or 5 deg), and the loads. A row opens its settings:
  - the rectangle in its length unit, and the cells (nx × ny, 2 nx ny triangles);
  - the surface and its radius;
  - an isotropic section (E, ν, thickness) or a ply stack, and the shear correction factor;
  - each ply's material, thickness and rotation, in the ply editor: move up or down, add after, remove, by pointer
    or keyboard, each change announced;
  - each ply material, isotropic or orthotropic (E1, E2, ν12, G12, G13, G23, and α1, α2 or neither);
  - the material axis of a laminated shell;
  - the pressure, a shell's traction, the temperature change and gradient of a ply stack, and point forces placed
    on grid vertices (i, j).

  A value outside its form is refused in named words before the document changes. The **Units** menus on the kind
  row rewrite every value of a kind (length unit of the rectangle; E and G; thicknesses and radius; pressures;
  forces; rotations; temperature gradient) in another unit; the case solved is the same. The check route answers
  every edit: a refusal is shown at the field its path names, and its tree row is marked.
- **Run.** The check gives the number of triangles and an estimated solve time from runs measured on one machine,
  shown before the run. A grid above 8,192 triangles (64 × 64 cells) is refused before solving.
  A run belongs to the document it was started from: if another document is opened during it, neither its result nor its
  refusal reaches the new document, and Run is off until it ends. A result says when the document has changed since its run.
- **Results.** The surface is drawn in a 3D view (drag to turn, wheel to zoom, arrow keys, **Top**, **Iso**),
  deformed by the **Deformation scale** (chosen so that the largest displacement is a tenth of the size). **Colour
  by** offers the deflection w and the displacement, the rotation, the applied and reaction forces (per vertex),
  and per triangle the curvature, the mid-surface strain (ply-stack plates), the membrane force, moment and shear
  force per width and the transverse shear strain; **Component** chooses a component or the magnitude. A shell's
  per-triangle components are in each facet's frame (e1, e2), as the engine gives them; the view draws e1 of the
  facet shown. Clicking the surface reads the value at the nearest vertex or the triangle. **Values** gives the
  engine, the counts, the strain energy, the largest displacement and the summed reaction; for a shell also the force that the
  support of each side exerts on it and its moment about the origin, with the values by which a side is moved (what two
  sides hold at their common corner counts for the side written first in `held`); a ply stack adds its A,
  B, D and A_s tables. Every number is shown to four significant digits.
- **Through the thickness.** Under the ply editor a sketch draws the plies to scale with their rotations. For a
  ply-stack plate it also draws the strain ε(z) = ε⁰ + z κ at the clicked triangle and lists it at each ply
  interface; a shell result has no mid-surface strain, so its sketch shows the plies only. No ply stresses are
  computed.
- **Sessions.** **Save session** writes `{format: "openphysics-studio-session", version: 1, application:
  "plates-shells", document, runs}` with up to four runs, and **Open session** reads it back. These sessions are not
  part of a project file in this release. Studio does not notice when the document inside a saved run was changed by hand: it then
  shows the old result beside the changed values.

Checks:
- `tests/simcase/test_studio_shell.py`: the saved documents against the test's own edits byte for byte; the route
  against `simcase.run`; the shown numbers, the unit switching, the drawn fields and the facet frames against
  numpy; the refusals at their fields; the budgets.
- `test_studio_shell_fixtures.py`: five record fixtures.
- `studio_shell.cjs`: setters and their inverses, refusals, tree, sessions and words.
- `studio_shell_page.cjs`: another document opened during a check or a run, and an edit after a run.
- `tools/studio_browser/shell_browser.mjs`: a local browser check.

### Shells with large deflection

The page also runs [shells with large deflection](shell_large_displacement3d.md): it follows a shell while its load grows, past the
point where it buckles or snaps through.

- **Start** from the shipped roof, a document of this type, or a static shell: **Follow it with large deflection** on the kind row,
  and beside a static result whose shell bends too far, changes the document and says what it changed. **Undo** takes it back.
- **Path and imperfection.** Two more rows of the tree. **Path** chooses between arc length to the full load, arc length with your own
  steps and stop, and a list of load factors. **Imperfection** gives a flat panel the small bend that lets it buckle.
- **Before the run** the page says what a state costs in time and memory and about how many states fit in 10 minutes. How many the
  path needs is not known.
- **During the run** it shows the last solved state. **Stop and keep** ends the path after the state being solved and keeps the
  states so far; **Cancel** ends it at once and keeps nothing. After 10 minutes Studio itself stops and keeps. If the state being
  solved then takes 5 more minutes, Studio ends the run and nothing is kept.
- **How it ended** stands first, and beside the curve, the surface and the tables. A path that did not reach its end is never called
  complete: it was stopped by you, by Studio's time, by its number of steps, or by a step without equilibrium. A saved
  session keeps this.
- **The curve** shows λ, the part of the given loads, against the displacement of one vertex. With values on held sides it starts with the
  force of the moved side. Each point is a solved state and the lines only join them. Unstable steps are red and dashed; steps that may have changed to
  another branch are dotted. A step that holds a limit point, a bifurcation or the peak of the driving force is marked as a whole, because the
  engine does not place the point itself.
- **The slider** sets the state of the marker, the surface, the clicked value and the tables together. The surface has its true
  deflection. Colours keep one range over all states unless you switch that off.
- **Forces and moments per width** are shown by their principal values, which need no axis. A ply stack adds the components along and
  across its material axis. In a very long path some states keep only their displacement; the page says so and shows no colours there.

A stable state is stable only while the loads act, or while the values are held, and the page says which. Load factors are not strengths:
the material stays elastic.

Checks: `tests/simcase/test_studio_shell_path.py` compares the record and the page's numbers with `simcase.run`, and ends paths in every
way; `studio_shell_path.cjs` checks the rows, the switch and Undo, the words of each end, and that all parts show one state.

## Parameter fit page

The parameter-fit page at `/fit` is a separate Studio page: it fits physics and material values of a
`thermal.steady2d` or `mechanics.elasticity2d` document to the rows of a CSV file with `simcase.fit`, one fit at a
time with Cancel, and shows the data with error bars, the model, its linearized band, the residuals under the
curve and the fit's parameters, flags and correlations. See [Parameter fit in Studio](studio_fit.md).

## Sweep page

The sweep page at `/sweep` is a separate Studio page: it solves a document whose physics are joined at several values of one
quantity, as `simcase run` does, with the progress, a table, a graph, the CSV and the files of every point, and keeps the
results on this computer. See [Solve at several values in Studio](studio_sweep.md).

## 2D physics

Choose **Library → 2D physics** to run a 2D problem on its own page. The page is a shell over problem types; each
type is an adapter that gives its values, fields and boundary rows, and the page draws them the same way. This
release has nine adapters through `/api/physics2d/run`: steady flow, the two document types of [2D
flow](flow2d.md), `flow.stokes2d` and `flow.navier_stokes2d` (planar or axisymmetric); flow in time,
`flow.transient_navier_stokes2d` ([below](#flow-in-time-on-the-2d-page)); conjugate heat,
`thermal.conjugate2d` ([below](#conjugate-heat-on-the-2d-page)); porous media, `flow.darcy2d`,
`flow.darcy_transient2d` and `mechanics.poroelasticity2d` ([below](#porous-media-on-the-2d-page));
semiconductors, `semiconductor.steady2d` ([below](#semiconductors-on-the-2d-page)); electrochemistry,
`electrochemistry.secondary2d` and `electrochemistry.tertiary2d` ([below](#electrochemistry-on-the-2d-page)); 2D
contact, `mechanics.contact2d` ([below](#contact-on-the-2d-page)); [topology optimization and periodic
cells](#2d-physics-topology-optimization-and-periodic-cells), an adapter each;
[electrostatic actuation](#2d-physics-electrostatic-actuation); and species transport,
`species.transport2d` ([below](#species-transport-on-the-2d-page)). This section describes the page with the flow adapter. It opens with the channel past a post.

- **Open.** **Open example** lists the three shipped flow documents (the channel past a post, the axisymmetric pipe
  inlet and the lid-driven cavity at Re 100) and planar Couette flow with end tractions ±μU/H. **Open document**
  reads a document file; **Open session** reads a session file of this page. **Problem types** switches the type
  between Stokes and Navier–Stokes.
- **Edit.** The tree lists the type, each material (dynamic viscosity, and the mass density Navier–Stokes reads), each
  boundary name (a prescribed velocity, a traction, or neither: stress-free), the body force and the element size.
  A boundary's row sets its condition and both components, and moves it up or down in its key's order. Shapes are
  edited in the document. A value outside its form is refused in named words before the document changes, in the
  unit spellings the reader accepts (Pa s; kg/m^3, g/cm^3; m/s, mm/s; Pa, kPa, MPa; N/m^3, kN/m^3; m, mm, cm). The
  check route answers every edit: a refusal is shown at the tree row its path names, in the kind's words. On an
  axisymmetric component whose domain starts at r = 0 (the pipe), the left side is the symmetry axis, which the mesh
  tags `axis` and which is no boundary name of the component: its row reads "Symmetry axis r = 0" with no condition,
  and a velocity or traction on it is refused, naming the axis.
- **Run.** The check gives an estimated Reynolds number ρ U L / μ (U the largest prescribed speed, L the domain's
  smallest extent), the estimated number of triangles (4 A / h²) and an estimated solve time, each labelled as an
  estimate; nothing is refused for them. A run belongs to the document it ran: when another document or session is
  opened before it ends, its result (or its refusal) is not kept, and the status line says "A run of an earlier
  document finished; its result was not kept"; a late check answer of an earlier document is dropped the same way.
  Opening the other document also cancels that run and says so, so **Run** runs the new document as soon as the
  server has ended it, and clears what belonged to the old one: its status text (a failure's words) and its time or
  sweep index (the index stays when the same text is opened again, as when its session is saved and opened). A run
  that ended with warnings is announced as such. A run of a document
  edited since it started keeps its result (labelled out of date), but its refusal marks no row of the edited
  document and does not hold back the next Run: the status line gives the refusal as the earlier text's. The
  run meshes and solves in a child process: **Cancel** ends it, and no
  result is kept. After meshing, a mesh above 40,000 triangles is refused before the solve, with its count; meshing that stops at the
  mesher's own limit (300,000 points) is refused the same way (`E-MESH-COUNT` at `mesh.element_size`). Any other
  failure says to see the server log, which then holds the run's traceback. A
  Navier–Stokes iteration that does not converge is refused in the engine's words (its steps and last residual);
  no field is drawn for it.
- **Results.** **Colour by** offers |u|, the two velocity components and the pressure (with its gauge), drawn in the
  page's own view: the mouse wheel or + and − zoom, dragging or the arrow keys pan, **Fit** or 0 fits. **Arrows**
  draws the velocity on a grid of fixed spacing on screen at every zoom, the longest arrow as long as the spacing and
  the others in proportion to |u|; an arrow that would leave the fluid or cross a wall or a post is not drawn. With
  **A click places a streamline seed** (or Enter on the view, at its centre) a streamline is integrated from the
  seed through the P2 velocity (fourth-order Runge–Kutta, a step of a quarter of the median edge length) until it
  reaches a boundary, 3,000 steps or a point where the velocity vanishes. A click otherwise reads the field and the
  velocity there. The **Boundaries** table gives, for each boundary name, the outward volumetric flow rate (the
  summary's) and the force on the fluid through that boundary, ∫ (−p n + μ (∇u + ∇uᵀ) n) ds on its edges (per depth
  in a planar run; the axial component over the revolution in an axisymmetric one). **Balance** is the sum of the
  outward flow rates and its ratio to the largest inflow; **Convergence** draws a Navier–Stokes run's residuals on a
  log axis. Every number is shown to six significant digits. A field whose range is at most 1e-12 of its scale (for a
  velocity field the larger of the largest speed and the loads' speed f L² / μ or |t| L / μ, so that a fluid at rest
  counts; for the pressure the largest of μ U / L, |f| L and |t|) is round-off, as u_y and p are in Couette flow: it
  is drawn in one colour, its colour bar reads 0 and a note gives the round-off's size. After any edit, the results
  are labelled "Run n does not match the model" until a run of the edited document.
- **Over time.** A run in time draws its histories against time under the map, each with its own title and unit
  (a type may give several: flow rates, forces, a residual on a log axis), and marks the shown instant. **History**
  draws them from all instants (the default) or from the shown instant on; a new run or document returns to all.
  A history may give its own x at each kept instant and a title for its x (a load–displacement curve: the
  displacement at each step); its marker and its range then sit at that x, and its axis is named by it.
- **Fixed colour range.** A type may give a field its own colour range (a liquid fraction: 0 to 1). The map then
  spans that range at every instant, whatever the values shown, and the note under the map says it is fixed.
- **Progress.** A type whose solve reports its steps (a run in time with adaptive steps) shows, beside **Cancel**
  while it runs, the time reached of the end time, the steps accepted and rejected and the seconds so far, as
  *t = 40 s of 120 s · 233 steps accepted (2 rejected) · 12 s*. The run's process sends it at most four times a
  second; a run left behind by opening another document shows none.
- **Isolines.** A type may name a field, a value and a title (a melt front: the liquid fraction at 0.5). The page
  computes the line where the field equals the value from the field at the shown instant, linear on each triangle
  (a vertex at or above the value is above it), draws it white under black over the map and names it under the map
  with a checkbox that hides it. When the field is above or below the value everywhere, no line is drawn and the
  note says which.
- **Sessions.** **Save session** writes `{format: "openphysics-studio-session", version: 1, application:
  "physics2d", document, runs}` with up to four runs, and **Open session** reads it back. These sessions are not
  part of a project file in this release.

The boundary force is the direct integral of the stress on the edges. On an axisymmetric component the summary's
`reaction_force` is the engine's consistent nodal reaction instead. The two differ in two ways: `reaction_force`
counts a corner's held degrees of freedom in every name it belongs to, so their sums differ by definition; and where
an inlet meets a no-slip wall the shear is singular, so the wall force does not converge as the mesh is refined (the
shipped pipe's wall, direct integral: 5.62e-5 N at 0.4 mm, 5.83e-5 N at 0.2 mm, 5.95e-5 N at 0.1 mm, 6.16e-5 N at
0.05 mm). Registered, not met (2026-12-22, measured again on 2026-12-23 after the inlet flow correction): the force on each prescribed name of the shipped pipe against
`reaction_force` within 1e-8 (measured 3.6e-2 at the inlet, 7.5e-2 at the wall, 0.24 at the outlet), and the
equilibrium of the boundary forces within 1e-8 of the largest (measured 8.3e-3 for the channel past a post, 3.3e-3
for the pipe); for planar Couette flow the forces are the closed forms within 1e-15 and balance to 1e-16.

Beside the table the page says that the forces are approximate and, for Stokes flow, how far they and the body
force are from balance. Post hoc (2026-12-22): a force from the nodal residual of each boundary degree of freedom,
with each corner shared between its names, balanced to 1e-15, was exact on Couette and plane Poiseuille flow and
equalled the engine's reaction where one name holds a degree of freedom; but it was not closer to a fine-mesh
reference than the direct integral at every size (where an inlet meets a wall the shear is singular, so the wall
force keeps growing as the mesh is refined), so the page keeps the direct integral.

Registered, not met (2026-12-22): the Couette record fixture against its float32 maps within 1e-6 of each map's
largest entry under the Haswell, Sandybridge, Nehalem and Prescott kernels (measured up to 1.3), because u_y and the
pressure are exactly zero in the closed form and the record holds round-off only; against the flow's scales (the
largest speed, μ U / L) it agrees within 2.2e-14.

Checks:
- `tests/simcase/test_studio_physics2d.py`: the route against `simcase.run` (SHA-256 of every array); the forces
  against Couette, a plane Poiseuille record built in the test and the test's own integration; the balance; the
  refusals before and after meshing; a run that does not converge; Cancel; the record fixtures; the streamlines
  against stream functions (Couette, Poiseuille, a rigid rotation, the cavity), arrows and drawn values against numpy;
  the shown numbers; the setters' units against the reader; sessions; an adapter of the test's own through the shell.
- `studio_physics2d.cjs`: words, out-of-date labels, the test's adapter through the page shell, setters, sessions.
- `tools/studio_browser/physics2d_browser.mjs`: a local browser check.

### Cut line on the 2D pages

Every 2D page has the same **Cut line** (`workspace-physics2d-cutline.mjs`). Type its two end points (m, the record's
coordinate names) and press **Draw**, or choose *cut line (two clicks)* under *A click* and click the map twice. The line
is drawn on the map, and below it the page shows how many samples it holds, a chart of the field shown along it and
**Download CSV**.
- **Values by the field's own order.** Each field is read with its own shape functions: P0 is one value per triangle
  (a heat flux, a Darcy flux, a stress), P1 is linear in each triangle, and P2 is the six-node quadratic (λᵢ(2λᵢ − 1) at
  the vertices, 4λᵢλⱼ at the edge midpoints). For a flow's P2 velocity this is not the map's drawing, which is linear on
  four sub-triangles. The page names the shown field's order, and the CSV header names every field's.
- **The acoustic pressure as one complex field.** An acoustic record keeps |p|, the phase and the SPL; the record
  names them as one complex pressure (`complex`). The cut line rebuilds p = |p| e^(i phase) at the P2 nodes,
  interpolates it, and takes |p|, the phase and the SPL from that. A phase that passes ±180 degrees inside a triangle
  is therefore not averaged. The map and the probe still read the phase as stored (a limit, listed for a later piece).
- **A P2 solution kept at its vertices says so.** Some records keep a P2 solution at its vertices only: the
  conjugate temperature at `element_order` 2, the Darcy pore pressure at `element_order` 2, and the poroelastic
  displacement. The cut line reads such a field linearly, and the chart, the order line and the CSV header say
  *vertex values; the solution is P2*. Between vertices it can differ from the solution (up to 0.64 K of a 4.6 K rise
  at the chip's upstream top corner, in a user's check). Keeping the edge midpoints is a later piece.
- **Samples.** A sample is taken where the line enters and leaves each triangle, plus 8 evenly spaced points inside it
  when a field is P2.
- **Outside the body there is a gap, never a zero.** Where the line runs outside the mesh (a hole, a post, past the
  domain), it has no samples. The chart breaks there and shades the stretch; the CSV has no rows there and lists the
  stretches in its header. A field with no value in a masked triangle has an empty cell.
- **Regions.** The record now names each triangle's region (`mesh.regions`, `mesh.region_names`) when the kind does. A
  point where the line crosses from one region to another gives one row per side, the side it leaves first, each named
  by its region. A P0 field steps there; a continuous field has the same value on both sides. A record whose kind names
  no regions (contact's two bodies) takes the mesh's connected parts, *part 1*, *part 2*. A P0 field also steps at
  every triangle edge; both values are kept at that point.
- **CSV.** A header line names the end points, the instant shown (for a record in time), every field's order and the
  stretches outside the body. Then come the columns s, x, y (m), the region, and every field as "title (unit)",
  including the vector's own components in its own order. Numbers are written as ECMAScript writes them, the
  shortest text that reads back to the same double.

Checks: `tests/simcase/test_studio_physics2d_cutline.py` compares every sample on flow (P2 velocity), conjugate heat
(P0 heat flux), porous seepage (P0 Darcy flux) and the first example of every adapter with the test's own evaluation
of the record's arrays, within 1e-12 of each field's size. It also checks the gap at the flow's post, the chip's top
edge (one row per region, the same temperature on both sides and two heat fluxes) and the CSV byte for byte. Three
faults turned it red: P2 read as linear, a gap read as zero, and an interface read on one side.
`tools/studio_browser/physics2d_cutline_browser.mjs` runs the first example of every adapter at 1440 × 900 and
390 × 844 with a line typed with the keyboard alone, and checks the gap, the crossing and two clicks on the map.

### Two runs compared on the 2D pages

Every 2D page can compare the run shown (a) with another kept run of the same model (b), through one component
(`workspace-physics2d-compare.mjs`). Choose the other run under **Compare two runs**, **Compare with**. Everything is
read from the two records alone; nothing is rescaled.
- **Values and boundaries, by name.** The value rows pair by their label and the boundary table by boundary name and
  column, never by order. Each has the columns a, b, b − a and (b − a) / |a|. A row of words (the engine, the mesh)
  shows both texts. A row or boundary in one run only, or with other units, has blank cells, never a zero. The percent
  is blank where |a| is below 1e-12 of the largest |value| of that quantity in run a, so no "1e9 %" appears.
- **Difference field, on one mesh only.** When the two meshes are the same, bit for bit (nodes, triangles, edges),
  **Show b − a on the map** draws b − a in each field's own order, with a colour range symmetric about zero. The probe
  and the cut line read it too. Two equal runs give a field that is zero everywhere, drawn flat. A field without a value
  in some places (a mask) has a difference when both runs have the same places.
- **No difference.** A field that only one run has, or that the two give in another unit or order, with values at other
  places or as names, has no difference. The page names each with its reason. While the map shows b − a, such a field is
  empty on the map, at the probe and on the cut line, and says so: run a's own values never stand there. Run a's
  isolines, contact marks and deformed shape are not drawn over a difference either.
- **Sound fields.** |p|, the phase and the level belong to one complex pressure. The cut line of b − a reads each run's
  own pressure, as its own cut line does, and subtracts |p|, the phase and the level at each sample. A phase difference
  goes the short way round, from −180° to 180°.
- **Other meshes.** Otherwise there is no difference field, and the page says why (the counts, or the node positions).
  A cut line then draws both runs on one chart, run a solid and run b dashed, each read on its own mesh. The curves
  are not interpolated onto one another.
- **Time.** Records in time compare at the same instant (the same t, bit for bit). If run b has no such instant, the
  page says so and compares nothing there.
- **Frequency.** Records over frequency compare at the same frequency, in the same way. One-third octave bands pair by
  their nominal frequency whatever frequency is shown, also between runs with other numbers of frequencies per band;
  a band of one run only has no difference, and what is said of each run's value (unresolved, not judged) stands beside it.
- **Out of date.** A run made from an earlier version of the document is named in the comparison itself.
- Runs of two adapters (flow against conjugate heat) are not compared, and the page says why.

Checks: `tests/simcase/test_studio_physics2d_compare.py`.
- A run against itself is exactly zero everywhere, also with its value rows in another order.
- The difference field of the flow past a post (P2 velocity, P1 pressure) and of conjugate heat (P0 heat flux) is the
  test's own b − a of the two records' arrays: at every node exactly, and at the cut line's samples within 1e-12 of
  the difference's size.
- Stokes flow with the inlet velocity doubled is linear: every boundary flow rate of b is twice a's within 1e-9.
  Registered, not met (2026-12-25): the difference field equal to a's field within 1e-9. The records keep fields in
  float32, so b − a of two float32 arrays differs from a's array by float32 rounding; post hoc, it agrees within 2^-23
  of |a| + |b|.
- For Navier–Stokes flow in the lid-driven cavity with the lid speed doubled, the difference is the test's b − a of
  the two records and is not a's field.
- Other meshes (a finer element size, or moved nodes with the same counts) give no difference field. Each run's
  curve on a cut line is that record's own cut line, byte for byte.
- On the lined duct with another far end, the cut of b − a is the difference of the two runs' own cuts at every sample.
  With twice the drive it is a's own |p|, 20 log10(2) dB and 0° along the whole line (within the records' float32).
- Runs of two adapters, rows in one run only, other units, the blank percent and an out-of-date run are each checked.

Three faults turned it red: the sign reversed, two meshes subtracted by node number, and rows paired by order.
`tests/simcase/studio_physics2d_compare_rules.cjs` checks two rules on small records: records in time pair by the
same time (a shared time at another index of b, and a time b does not have, which gives the reason and no numbers),
and a percent is blank where a is round-off next to a large value of the same quantity. Two more faults turned it
red: instants paired by index, and the round-off rule reduced to a exactly zero. It also checks masks, the
phase, each reason for no difference, and that the difference record carries nothing else of run a.
`tools/studio_browser/physics2d_compare_browser.mjs` runs flow and conjugate heat at 1440 × 900 and 390 × 844, with
the choices made by keyboard alone; with b − a shown, the cut line's CSV is −a/2 at every sample of the linear flow. It
also compares two runs of the lined duct (the CSV of b − a against the two runs' own) and the actuated beam at two
stiffnesses, where one run has a voltage that the other does not reach. Its first run expected b − a = a for the inlet; it is −a/2, because a is the run
shown (2 mm/s) and b the earlier run (1 mm/s). The script was corrected after that run, not the page.

### Flow in time on the 2D page

**Problem types** also offers Navier–Stokes flow in time, `flow.transient_navier_stokes2d` ([transient
flow](transient_flow.md)), solved through `simcase.transient_flow2d_mesh` and `simcase.solve_transient_flow2d`. **Open
example** adds the start-up of channel flow driven by a body force, with its own study step in its title (0.025 s,
100 steps to 2.5 s). Switching between the steady types and this one keeps the conditions; a steady type has no study
times or initial velocity, and a new transient study starts from 0 s in 20 steps of 0.1 s.

- **Edit.** The tree adds the **Initial velocity** (at rest when none is given) and the **Study times** as a start, a
  step and a number of steps: always a uniform grid, the engine's rule. Uneven times and a time table on a velocity
  or traction component are shown and kept as written ("a time table (N points), kept as written"); they are edited in
  the document.
- **Run.** The check gives an estimated triangle count and solve time (triangles × steps, fitted to runs on one
  machine, labelled as an estimate). The engine refuses an uneven grid when it solves, after meshing, in its words.
  A run whose record would exceed 8 MB is refused after meshing and before the solve at `study.time.values`, with
  its estimated size; the words say that the document still runs in full, every instant kept, from Python
  (`simcase.run`) and the command line, within the engine's limits (20,001 instants and 2 GiB of saved fields).
  The shipped example `published_square_cylinder_shedding` does not run on this page: its 101 instants on 2470
  triangles would make a record of about 8.99 MB, so the page refuses it in these words; it runs from Python.
- **Instants.** Only time[1:] has a pressure (`pressure[k]` belongs to `time[k + 1]`); time[0] is the initial
  velocity. The record keeps |u|, u_x, u_y and p at the vertices, the P2 velocity, the boundary rows and the values at
  each of these instants up to 101, otherwise at 101 evenly spaced ones, the first and the last included, and says so
  beside the slider. The **Time** slider starts at the last instant.
- **Boundaries.** Per name, the outward flow rate per depth and, for each prescribed-velocity name, the engine's wall
  force per depth (minus the consistent reactions of the velocity on its edges). A corner that two names share counts
  in both, so names that meet do not add up to their union; the note beside the table names the corners. No force
  balance is shown: inertia and the momentum flux would have to be added.
- **Values.** At each instant the step, the Newton residual at its end, the mass-balance residual, the pressure range
  and the largest speed. **Over time** draws three histories: each name's outward flow rate at every instant, each
  prescribed-velocity name's wall force (x and y) and the Newton residual at the end of each step, on a log axis;
  the residual's plot starts closed under its title and stays open once opened.
- **Streamlines** at an instant follow that instant's velocity: they are instantaneous streamlines, not path lines,
  and the controls say so (*places a seed of instantaneous streamlines*, **Clear instantaneous streamlines**).

Registered, not met (2026-12-23): the record fixture's float64 numbers within 1e-9 of each value's own size under
every kernel. The two normalized residuals (the Newton residual, about 1e-12, and the mass-balance residual, about
1e-16) are round-off, and under Haswell, Sandybridge, Nehalem and Prescott they differ from the fixture's (SkylakeX)
by 1.0 to 3.25 times their own size; every other number agrees within 2.4e-14, the float32 maps within 5.6e-15.
Measured against their normalization (1), post hoc, the residuals agree within 1.9e-12.

Checks: `tests/simcase/test_studio_physics2d_transient_flow.py` (the route against `simcase.run`, the record against
the result at every kept instant, the kept instants, uniform flow from a table, the start-up example against the
series within 6e-3 of u_max, the refusals, the record bound, Cancel, the record fixture) and
`studio_physics2d_transient_flow.cjs` (the setters, tables kept, words, the slider's instants);
`tools/studio_browser/physics2d_transient_flow_browser.mjs` (a local browser check).

### Conjugate heat on the 2D page

The second adapter runs [`thermal.conjugate2d`](conjugate_heat.md): heat in solids cooled by a fluid whose flow the
same document solves, on the same mesh and with the same two solves as `simcase.run` (the page's numbers are
`simcase.run`'s bit for bit; the record keeps the SHA-256 of every result array). **Problem types → Conjugate heat
transfer** opens the shipped chip in a water channel.

- **Edit.** The tree lists the flow model (Navier–Stokes or Stokes), each material (k; for a fluid, a material with a
  dynamic viscosity, also μ, ρ and ρc), each boundary name twice (its flow condition: a prescribed velocity, a
  traction or stress-free; its heat condition: a temperature, an inward heat flux, convection or insulated), the heat
  source of each region, the temperature's element order and stabilization, and the element size. The units are the
  reader's (W/(m K); J/(m^3 K); K; W/m^2; W/(m^2 K); W/m^3, and the flow's). The last prescribed velocity cannot be
  removed, and `interface`, the fluid–solid wall the kind adds, takes no condition. A blank viscosity makes a material
  a solid, except the only fluid the regions use: the kind needs a fluid region, so the page refuses and names the
  material (give another region's material a viscosity first). The heat condition of the only boundary with a
  prescribed temperature or a positive convection (the chip's inlet, `left`) cannot become one that anchors nothing:
  a steady document needs one somewhere, and where fluid enters, that inlet needs its temperature.
- **Run.** The check estimates the triangles (4 A / h²) and the time to mesh and solve (fitted on the chip with one
  thread: 4.4 s at 3,684 triangles, 29 s at 15,886). A mesh above 20,000 triangles is refused after meshing and
  before the solve, at `mesh.element_size`.
- **Results.** **Colour by** offers the temperature (for P2, drawn from its vertex values), |u| and the velocity
  components (0 in the solids, which carry no flow; their legend says that this 0 is not a fluid at rest), the heat flux magnitude and the cell Peclet number per triangle; the arrows and
  streamlines follow the flow's P2 velocity. The **Boundaries** table gives, per boundary name and per metre of depth,
  the heat entering through it (a prescribed temperature's reaction, a flux, convection), the enthalpy flowing out
  and the outward flow rate. **Balance** is the energy balance: source + heat in by conduction − enthalpy out, and
  its size against the largest term (the summary's relative energy balance). The values give each region's
  temperature range and mean, the pressure drop, the outlet mixing-cup temperatures, the heat each solid gives the
  fluid and the largest cell Peclet number.
- **Warnings.** The kind's warnings (`W-CELL-PECLET-UNSTABILIZED`, `W-CELL-PECLET-P1-SUPG`, `W-ENERGY-BALANCE`,
  `W-TEMPERATURE-OUTSIDE-DATA`, `W-BACKFLOW-TEMPERATURE`) are listed above the values with their paths; the tree marks the row each path names,
  and the warning's button selects that row.

Checks: `tests/simcase/test_studio_physics2d_conjugate.py` (the route against `simcase.run`, every shown number
against the summary, the warnings, the refusals, the bound, the setters' units against the reader, sessions) and
`tools/studio_browser/physics2d_conjugate_browser.mjs` (the chip, a warning and a refused document at 1440 and 390
pixels wide).

### Porous media on the 2D page

The third adapter runs [`flow.darcy2d`](porous2d.md) on the same mesh and with the same solve as `simcase.run` (the
page's numbers are `simcase.run`'s bit for bit; the record keeps the SHA-256 of every result array). **Problem types
→ Darcy flow (steady)** opens the shipped seepage under a sheet pile.

- **Edit.** The tree lists the medium (a region document's materials, or a rectangle's physics entry): an isotropic
  permeability and the viscosity; each boundary name (a pore pressure, an inward volumetric flux or impermeable); the
  fluid source of each region; gravity (shown, not edited); the pressure's element order; the element size, or a
  rectangle's subdivision count. A name that keeps its condition keeps its place in the document's order. A tensor
  permeability and a time table are shown and kept as written. The units are the reader's (m^2; Pa s; Pa, kPa, MPa;
  m/s; 1/s; m, mm, cm).
- **Run.** The check estimates the triangles (a rectangle's 2 nx ny exactly, otherwise 4 A / h²) and the time (the
  sheet pile with one thread: 14 s at P2 for 101,387 triangles). A mesh above 100,000 triangles is refused after
  meshing and before the solve.
- **Results.** **Colour by** offers the pore pressure (for P2, drawn from its vertex values) and, per triangle, the
  Darcy flux |q| and its components. The arrows and streamlines follow the Darcy flux, which is constant on each
  triangle. The **Boundaries** table gives each named boundary's outward flow rate per metre of depth. **Balance**
  is the sum of the outward flow rates, less the fluid source when there is one, against the largest inflow (against
  the source when no fluid comes in through a boundary: "… of the source (no inflow through a boundary)"); the
  values add the engine's balance residual.

**In time** (`flow.darcy_transient2d`; **Problem types → Darcy flow in time (storage)** opens the shipped drained
layer, whose top pressure falls by a time table). The tree adds the storage coefficient, the initial pore pressure,
the time integration (BDF2 or backward Euler) and the study times (even times from 0 to an end time in a number of
steps; uneven times are edited in the document). The even times are written as doubles, which BDF2 takes (their
steps spread by at most 1e-12 of a step) up to a few thousand steps. Beyond that, under BDF2, **Apply** refuses the
number of steps and says to take fewer, or Backward Euler. Before, the times were rounded to 15 digits, and 440 or 700
steps to 40 s were refused as not uniform. A **Time** slider, at the last instant first, shows the fields, the
arrows, the boundary rows and the values at an instant (the keyboard's arrows, Home and End move it); **Over time**
draws each named boundary's outward flow rate against time and marks the shown instant. The record keeps the fields
of at most 101 instants, with the boundary rows and the values the slider shows (all of them when there are no
more; otherwise evenly spaced, the first and the last included), and the Over time history every instant; beside the
slider the page then says "fields, boundary rows and values kept at N of M instants", and a saved session keeps the same note (the record's `time.note`). The colour range is one range over
all kept instants by default; **Colour range → at this instant** gives each instant its own, and a line under the map
says which. A run whose record would still exceed 8 MB is refused after meshing and before the solve, at
`study.time.values`, with its estimated size and what to change (fewer study times or a coarser mesh); the document
still runs in full from Python and the command line. There is no balance line in time:
storage changes the fluid volume, which the values give with the engine's fluid balance residual at each instant.

**Consolidation** (`mechanics.poroelasticity2d`, Biot in plane strain, Taylor–Hood; **Problem types → Poroelastic
consolidation (Biot)** opens Terzaghi's column). The tree adds the skeleton (Young's modulus, Poisson's ratio from 0 up
to 0.5, the Biot coefficient above 0 and at most 1) and each boundary's mechanics (a support with a displacement per
component, a traction, or traction-free), and has no element order. **Colour by** adds |u| and the displacement
components (from the P2 displacement's vertex values), the volumetric strain, the fluid content and σ'xx, σ'yy, σ'xy
of the effective stress; the **Boundaries** table adds each name's reaction force, applied force and mean displacement
at the instant; **Over time** draws the largest displacement; the values add the engine's force balance residual.

Checks: `tests/simcase/test_studio_physics2d_porous.py` and `tools/studio_browser/physics2d_porous_browser.mjs` (the
sheet pile, the drained layer and Terzaghi's column at 1440 and 390 pixels wide).

### Electrochemistry on the 2D page

**Problem types → Electrochemistry (secondary)** and **(tertiary)** run [the two electrochemistry
types](electrochemistry2d.md) on the kind's own mesh and solve (`simcase.electrochemistry2d_mesh` and
`simcase.solve_electrochemistry2d`). **Open example** adds the secondary cell, the binary layer and the porous
electrode in time.

- **Edit.** Each tree row lists its values:
  - the temperature;
  - each electrode's kinetics, exchange current density, potential, transfer coefficients, equilibrium potential and, tertiary, its electrons;
  - each prescribed potential, inward current density or collector potential;
  - each bulk boundary's concentrations and potential, species fluxes and prescribed concentrations;
  - each porous electrode's and porous medium's numbers;
  - each species' charge number and diffusion coefficient;
  - the initial concentrations; and, in time, even study times; and the element size.

  A value is written as typed (a number and a unit) and the reader decides: each field names the quantity the kind reads at its path, its label lists that quantity's menu from `GET /api/quantities` (the page keeps no unit list of its own), and the check route answers every edit, a refusal shown at its row. The page itself refuses only a value that is not a number and a unit, so it takes everything the reader takes (a transfer coefficient of 1.5, a porosity of 1, a bulk without a potential, 25 degC, A/m² with a superscript) and offers only the reader's units. The stoichiometry, the orders and the reference concentrations are shown read-only; the transport is changed by opening the other example.
- **Colour by:**
  - the electrolyte potential φ (V);
  - with porous electrodes, the electrode potential φ₁ (V). The engine gives it only inside the porous electrodes, so elsewhere it is drawn grey, with "outside the porous electrodes: no solid phase" under the map, and the probe there reads "no value". The grey is by triangle, from the triangle's region: a separator one element thick between two electrodes has no solid phase even though all its nodes lie on the electrodes. A record from before this keeps its mask by node and reads as before;
  - tertiary: each species' concentration (mol/m³).

  The engine gives no current density, so there are no arrows. In a run in time the first state holds the solver's
  start for the potentials (0 V), not a solution: φ and φ₁ are drawn grey at t = 0, with "at t = 0 the potential is the
  solver's start, not a solution", the probe reads "no value", and their colour range over all instants leaves that
  state out. The concentrations at t = 0 are the initial ones and are drawn. (The record's field lists the instants it
  has no value at, `no_value_at`; a record without it reads as before.)
- **Boundaries.** One row per boundary that a key names, every number from the run's summary:
  - its condition;
  - the inward current per depth. The column's title says "+ into the electrolyte": an electrode's anodic current is positive;
  - its total over the depth, when the document gives one;
  - the largest overpotential |η| of a kinetic electrode;
  - tertiary, each species' inward rate per depth.

  The other boundaries are insulated (`I-DEFAULT-BOUNDARY`, listed with the other notes and warnings).
- **Balance.** "inward currents sum to S A/m; relative charge balance R", the relative balance from the summary.
- **In time.** The slider steps through the run's states. State 0 is the initial state: its rows read — and its values "initial state: nothing solved yet". The history draws each boundary's inward current against time.
- **A solve that does not converge** is refused with `E-SOLVE-STOPPED` at the physics entry, in the engine's words.
- **Limits.** The page asks before a run estimated over 30 s ("This run takes about N s … Run it?", with **Run** and **Not now**; Escape is Not now). It refuses, after meshing and before the solve:
  - more than 100,000 triangles (the secondary cell at 176,048 triangles took 11.8 s on one thread);
  - a record over 8 MB.

  Each refusal gives the estimate, what to change, and that the document still runs in full from Python and the command line.

Checks: `tests/simcase/test_studio_physics2d_electrochem.py`, `tests/simcase/test_electrochemistry2d_exports.py` and
`tools/studio_browser/physics2d_electrochem_browser.mjs` (the secondary cell, the porous transient, the confirmation
and a late answer at 1440 and 390 pixels wide).

### Contact on the 2D page

**Problem types → Contact (2D)** runs [the 2D contact kind](mechanics_contact2d.md) on its own mesh and solve
(`simcase.contact2d_mesh` and `simcase.solve_contact2d_meshed`), on all four routes: frictionless or with Coulomb
friction, small or large sliding. **Open example** adds the cylinder pressed on a block and the cylinder pressed and
slid with friction.

- **Edit.** Each tree row lists its values: each material's Young's modulus and Poisson's ratio; the sliding, the
  friction coefficient of every pair and the multipliers (with friction); each pair's own friction coefficient and its
  rigid surface's numbers (a cylinder's centre, radius and displacement, a line's point, normal and displacement);
  the load path's load factors (a comma-separated list) and each rigid surface's translation (rows of x, y); each
  prescribed displacement and traction; and the element size. Each field lists the units of the quantity the kind's
  reader reads there (its menu, from `/api/quantities`); the page checks only that a value is a number and a unit
  and writes it as typed, and the reader's refusal of a unit, a sign or a range is shown at the row. The load path's
  columns keep one length. A field left as it is keeps the document's
  own value (its spelling, a bare list of load factors, a quantity with an accepted warning), so Apply without an
  edit changes nothing; an edit of a quantity with an accepted warning keeps the acceptance. Geometry, contact surfaces and the shape of a
  rigid surface are edited in the document.
- **The deformed shape.** The outline is drawn at x + s·u over the undeformed outline, which stays thin. The scale s
  starts so that the largest |u| over the run is 5% of the domain's size; **Deformation scale** edits it, and the map
  writes "deformed ×s". The probe reads the undeformed position and u there. A displacement is not a velocity: there
  are no arrows or streamlines.
- **Colour by:** |u|, u_x and u_y (m) at each step; σ_vM, σxx, σyy and σxy (Pa) at the last step only. At another
  step the map draws nothing for those and says "σ_vM is given at the last step only"; their colour range is the last
  step's.
- **Along each pair.** A graph of the contact pressure (and, with friction, the tangential traction, dashed) against
  the arc length along the slave surface from its first node, with the gap on its own axis, at the shown step. The
  nodes run along the surface (the kind lists them by node number); a surface that is not one chain gives one curve
  per chain, never joined across a gap. Its largest pressure is the pair's row's. Each slave node is marked on the
  map and the graph by a shape: open, a hollow circle; in contact without friction, a filled circle; stick, a filled
  square; slip, a filled triangle; unpaired, a cross. A line under the graph counts each at the shown step.
- **Boundaries.** One row per contact pair at the shown step, from the run's summary: its force per depth (x, y; the
  force on the slave body), contact width, largest pressure, active nodes, with friction its stick and slip nodes,
  and its unpaired slave nodes. One row per prescribed boundary gives the sum of the kind's nodal reaction forces on
  its nodes. Forces are per metre of depth, N/m, said once in the column titles and in the note under the table.
  `W-CONTACT-LARGE-SLIDING` marks its pair's row and says to use sliding: large.
- **Balance.** "applied (x, y) N/m, reaction (x, y) N/m, imbalance (x, y) N/m", the summary's (the last step's).
- **Along the load path.** The slider reads "step k of K: load factor f; top moved (x, y) mm"; the rows, values,
  fields, profiles and marks are the step's. A frictionless small-sliding run is one solve and has no slider. Up to
  101 steps keep their fields; a longer path keeps 101, evenly spaced, and says so (the kind takes at most 200).
- **A load path that does not settle** is refused with `E-DOMAIN` at the contact. The page names the step and the
  last one that settled, taken from the refusal's words (when they name no step, it says so), and one next step: more
  load steps before that step, or, with small sliding, large sliding. No partial result is kept.
- **Limits.** The page asks before a run estimated over 30 s (the shipped sliding example). It refuses, after meshing
  and before the solve, more than 200,000 nodes × steps (at `physics.<n>.load_path`), 50,000 triangles and a record
  over 8 MB, each with the estimate, what to change, and that the document still runs in full from Python and the
  command line.

Checks: `tests/simcase/test_studio_physics2d_contact.py`, `tests/simcase/test_mechanics_contact2d_exports.py`,
`tests/simcase/studio_physics2d_contact_late.cjs` and the shell's `tests/simcase/studio_physics2d_path.cjs`,
`studio_physics2d_deformation.cjs`, `studio_physics2d_contact_profile.cjs` and `studio_physics2d_last_step.cjs`.

### Semiconductors on the 2D page

**Problem types → Semiconductor (drift–diffusion)** runs [`semiconductor.steady2d`](semiconductor2d.md) on the kind's
own tensor grid, with the same grid and sweep as `simcase.run` (`simcase.semiconductor2d_mesh` and
`simcase.solve_semiconductor2d`). **Open example** adds the abrupt pn diode and the MOS capacitor.

- **Edit.** The tree lists:
  - the temperature, the recombination (SRH and Auger as check boxes; a per-region form is kept as written), and the
    method with its bias step. A mechanism is ticked only when every semiconductor material gives the values it reads
    (SRH the two lifetimes, Auger the two Auger coefficients); otherwise the page names the material and the missing
    keys, which are added in the document (the material form edits only the values a material gives). A mechanism
    unticked takes from each semiconductor material the values only it reads (the reader refuses values it would
    not read), and the status line lists each removed value with its value, since the page has no Undo;
  - each semiconductor region's donor and acceptor concentrations, each its own number and unit in any of the
    reader's spellings (1/cm^3, 1/m^3, cm^-3, m^-3). A value is written to the document as typed and never
    converted; a field left as it is keeps the document's own text, so Apply without an edit changes nothing. The
    other unit is shown beside each field as it is typed ("= 1e+23 m⁻³"). An erf-junction document edits its five
    values instead;
  - each contact's voltage, as one value or the sweep (a comma-separated list in V), and a gate's work function
    from midgap (the gate work function minus the semiconductor's intrinsic level; the field's note gives the
    conversion from a textbook φ_ms). The type and the boundary are read-only;
  - each material's values that the kind reads, and the element size.
- **The sweep.** The slider steps through the run's points. Point 0 reads "equilibrium (every contact at 0 V)",
  and point k reads "bias point k of M: anode 0.4 V, cathode 0 V". At most 101 points keep their fields; when more
  are dropped, the page says "fields kept at N of M points" (the currents and the values keep every point). The
  colour range is over all points by default, or at this point.
- **Colour by:**
  - ψ (V);
  - n and p (m⁻³) on a **log scale**. Values below the floor of 1 m⁻³ are drawn at the floor, and the line under
    the map says so; the probe reads the true value;
  - the electron and hole quasi-Fermi potentials (V);
  - the net recombination rate R (m⁻³ s⁻¹, linear and signed: generation is negative).

  The engine has no carriers in an insulator. The insulator nodes are therefore drawn grey on every field but ψ,
  with "insulator: no carriers" under the map; the probe there reads "no value", and the range leaves them out.
  The kind gives no current density, so there are no arrows.

  The quasi-Fermi potentials are measured against the thermal voltage kT/q and R against n_i / (τn + τp) of the
  semiconductor: where no current flows (the MOS capacitor at every gate voltage) they are zero up to round-off, and
  the page draws them in one colour with "zero to round-off" under the map.
- **Contacts.** One row per contact at the shown point, every number from the run's summary:
  - type and boundary;
  - voltage;
  - the inward current and its electron and hole parts;
  - the rounding bound, and whether the current is under it.

  A current flagged under its rounding bound reads "below rounding (scale … A/m)", not a number: it is rounding noise,
  not leakage, and the row's notes say so. A summary warning whose path names a contact is shown on that contact's
  row; the others are listed under **Warnings** (`W-DEGENERATE` marks the doping row).
- **Balance.** The current imbalance at the point, against its bound.
- **Current–voltage.** The graph draws log10 |I| of each contact against the swept contact's voltage (or the point
  number when several contacts sweep), the sign kept: a negative current is a hollow marker on a dashed line. The
  axis's range comes from the points above their rounding scale only. A point at or below it is drawn grey at the
  bottom edge, at its voltage, with its value and scale in its tooltip. A gate's 0 A/m is not drawn, and the legend
  says so. When no point is above its scale, the graph says "every current is below its rounding scale".
- **A sweep that stops** (`E-SOLVE-STOPPED`). The kind returns no points, and the page shows its refusal at the
  contact that moved most. Under it, the page names the point that failed and its voltages, and the last converged
  point and its voltages, taken from the point the kind's refusal names. It gives one next step in the sweep's
  direction, for the contact that moved most: end its sweep at or below the last converged voltage, or, for a sweep
  towards negative voltages, at or above it. Nothing is solved again by itself. (It used to add, for a gate, that a
  smaller bias step does not help. Strong inversion converges since the engine's Newton solve takes the symmetric
  elimination order.)
- **Bounds.** Each is refused after the grid is built and before the solve, with the estimate, what to change, and
  that the document still runs in full from Python and the command line:
  - a grid of more than 20,000 nodes (the kind's own limit is 50,000), at `mesh.element_size`;
  - a sweep of more than 400,000 node-steps, at the contacts. A node-step is one node of the grid in one
    continuation step at the bias step, counted from the equilibrium;
  - a record over 8 MB. The estimate counts the document's warnings, such as `W-DEBYE-MESH`, which the record
    carries with their messages.

  Measured on one thread before the code: the pn diode, 2,211 nodes and 33 steps, took 6.4 s; the MOS capacitor,
  5,661 nodes and 47 steps, 46.6 s; the pn diode at 17,190 nodes and 33 steps, 98.4 s. These bounds are provisional
  until they are measured again on the engine's next solver.

Checks: `tests/simcase/test_studio_physics2d_semiconductor.py`, `tests/simcase/test_semiconductor2d_exports.py` and
`tools/studio_browser/physics2d_semiconductor_browser.mjs` (the pn diode, the MOS capacitor and the refusals at 1440
and 390 pixels wide).

### Acoustics with boundary-layer losses on the 2D page

**Problem types → Acoustics (boundary-layer losses)** runs [`acoustics.thermoviscous2d`](acoustics_thermoviscous2d.md)
documents with `"wall_model": "boundary_layer"`, with or without [porous absorbers](acoustics_porous_regions.md), on the
same mesh and solve as `simcase.run` (`simcase.thermoviscous2d_mesh` and `simcase.solve_thermoviscous2d`). A document
with the resolved model (the kind's default) opens read-only: the check refuses it at the type row, and it runs from
Python and the command line. **Open example** adds the lined duct (its transmission loss), the Helmholtz resonator and a
foam layer on a rigid wall (its absorption coefficient).

- **Edit.** The tree lists the gas's values, the ambient temperature, the frequencies (a comma-separated list in one
  unit), one row per boundary that a condition names (its condition, prescribed pressure, outward normal velocity or
  specific impedance, and its value), a row that puts a condition on another boundary, the slip walls, the
  transmission ends, the absorption boundary, the absorbers, plates and screens (below) and the element size. Each
  field's label lists the reader's units, and the check route answers each edit at its row; a field left as it is
  keeps the document's own text, so Apply without an edit changes nothing. A warning acknowledged in the document
  (`accept` on a porous region, a plate, a screen, the bands or `absorption`) is listed with its reason. The reason of
  an absorber, a plate, a screen or the bands goes when their values are changed here: it was given for the other values.
- **Absorbers.** One row per [porous region](acoustics_porous_regions.md). The form asks for the model, the gas in the
  pores and that model's values, then what the frame does. *Stands still* needs nothing more. *Drifts with the air*
  needs the frame's density. *Moves and has stiffness* needs also its Young's modulus, Poisson's
  ratio and loss factor, and one answer per wall the frame touches: *glued* or *slides*; a film glued to its face is
  optional. The page knows the walls from the geometry. The one optional value of the pores is behind **More**, which
  is open when it holds a value or a refusal. A frame that stops moving takes its wall answers and its films with it;
  the material keeps the frame's values, and the run notes them as unused. No values are filled in: the form names two
  published sources to look at.
- **Perforated plates and screens.** One row per [plate](acoustics_perforated_plates.md) and per
  [screen](acoustic_screens.md), its values in one line. On an absorber whose frame moves the form asks how it sits there: a plate is
  glued to the frame or has a gap before it, and a screen is glued on and moves with the frame. When the frame stops
  moving, a plate that was glued on touches the absorber.
- **Add an absorber, a plate or a screen** asks what, then where, then only what that thing needs. An absorber goes
  into a region that is drawn and holds the gas; the page writes a new material for it and gives it to the region. The
  places of a plate or a screen are the boundaries between two regions with nothing on them yet; the page names the
  chosen one in the geometry's `selections` when it has no name. Beyond these two the page writes nothing into the
  geometry, and it draws nothing: without two regions there is no place, and the form says so. A plate's form follows
  its choices (the open share or the hole spacing; computed edges or given factors; whether it touches an absorber,
  asked only beside one). Until it is applied, what is chosen in this form is not in the model, and **Run** leaves it out. Nothing is chosen for you, and beside each field stand the values it can have. **Remove…**
  opens a line that says what goes, with the button that does it: the boundary keeps its name, and an absorber's
  region holds the gas again while its material stays; a plate on it no longer touches an absorber. There is no undo.
  When the gas before a film becomes an absorber, the run refuses the film, and the moving absorber's row offers to remove it.
- **Frequencies as bands.** The frequency row takes single frequencies or [one-third octave bands](acoustic_bands.md): the first and the last band and
  the number of frequencies in each. The bands' transmission loss and absorption are steps in the graphs over frequency
  (dashed where a value is unresolved or not judged) and a table with the reason beside it. The row says how the mean is
  formed and why there is no Rw.
- **The frequencies.** The slider steps through them ("f = 500 Hz (frequency 2 of 4)"); the colour range is over all
  frequencies by default, or at this one. When the fields of every frequency do not fit in the record, they are kept at
  evenly spaced frequencies ("fields kept at n of m frequencies"); the slider still steps through every frequency, and
  at one without fields the map is empty with "the fields of this frequency were not kept", while its values, boundary
  rows, balance and graph point are shown. (The record lists the frequencies that hold fields in `steps.fields_at`; a
  record without it holds fields at every instant, as before.)
- **Colour by:** |p| (Pa), the phase of p (degrees; grey and "no value" where |p| is below 1e-6 of that frequency's
  largest) and the sound pressure level (dB re 20 µPa rms, 20 log10(|p| / (√2 · 20 µPa))). The fields are the kind's
  quadratic (P2) pressure: each triangle is drawn on its four sub-triangles, exact at the vertices and edge midpoints,
  and the probe reads the same sub-triangle, as the note under the map says. The kind gives no velocity field, so
  there are no arrows. With an absorber whose [frame moves](acoustics_porous_regions.md) there is also the size of the
  frame's displacement, |u| = √(|u_x|² + |u_y|²) (m), grey and "no moving frame here" everywhere else.
- **Boundaries.** One row per boundary a condition names: the condition, and the mean pressure, the mean outward
  normal velocity (+ out of the gas) and the specific impedance, each as its real and imaginary part (time dependence
  exp(−iωt)), from the run's summary.
- **Values.** The acoustic input power, the viscous, thermal and porous dissipations and the power absorbed at the
  impedances (W per metre of depth in 2d, W over the revolution in axisymmetric), both boundary-layer thicknesses, the
  pressure transfer ratio, power transmission coefficient and transmission loss, with `W-TRANSMISSION-END` beside the
  loss when the end is not anechoic, the sound absorption coefficient ("not defined here" when the kind gives none)
  with the cut-on frequency of its boundary, each porous region's effective density and bulk modulus, the part of the
  porous dissipation lost in a moving frame, each [screen](acoustic_screens.md)'s dissipation and transfer impedance, and
  each perforated plate's dissipation, transfer impedance and largest hole velocity with the limit of the linear model
  and its share of that limit in percent. The share holds for the drive as given: it doubles when the drive doubles.
- **Balance.** input = viscous + thermal + absorbed (+ porous) (+ perforated plates) (+ screens) and its relative
  closure; the frame's share is inside the porous term and is not added again: "balances" at or below 1e-9
  (30 times the worst closure measured on the examples, a display bound), a `W-POWER-BALANCE` warning above.
- **Over frequency.** One small graph per row: the transmission loss, the absorption coefficient (a gap where it is not
  defined), the porous dissipation and the losses in the plates, the screens and the moving frame, against frequency (a log axis past one decade), the shown frequency marked.
- **Warnings** are listed at the rows their paths name: `W-POROUS-RANGE` and `W-POROUS-MESH` at the porous region and
  the element size, `W-ABSORPTION-PLANE-WAVE` at the absorption row, `W-TRANSMISSION-END` at the transmission row,
  `W-BAND-RESOLUTION` at the frequencies, `W-BOUNDARY-LAYER-RANGE` at the type row, `W-CELSIUS-AS-KELVIN` at the temperature, and the default boundaries as
  notes. A second driven boundary while the absorption coefficient is asked for is the kind's refusal at the absorption
  row, not a number.
- **Bounds.** Each is refused after meshing and before the solve, with the estimate, what to change, and that the
  document still runs in full from Python and the command line: the kind's 300,000 unknowns; 2,000,000 unknowns ×
  frequencies (measured on one thread: the resonator at 0.1 mm, about 158,000 unknowns at 12 frequencies, 101.7 s; a
  moving frame adds two unknowns per node of the absorber and takes about twice as long per unknown); a
  record that would not hold even one frequency's fields in 8 MB, which binds first near 150,000 unknowns (the
  resonator at 0.1 mm is refused by it, an estimated 8.9 MB). A run estimated over 30 s asks first.

Checks: `tests/simcase/test_studio_physics2d_acoustics.py`, `tests/simcase/test_studio_acoustic_layers.py`,
`tests/simcase/test_studio_acoustic_bands.py`, `tests/simcase/test_acoustics_thermoviscous2d_exports.py`,
the shell's node tests and `tools/studio_browser/physics2d_acoustics_browser.mjs` (the lined duct, the absorption graph,
a second drive refused at its row, a late answer and a moving foam with a film built by clicks, a run in one-third octave bands, values typed and not applied before **Run** and
**Save session**, two runs compared band by band, at 1440 and 390 pixels wide; and the numbers on the screen against `simcase run` of the same documents).

### 2D physics: topology optimization and periodic cells

The same page opens, edits and runs [`mechanics.topology2d`](mechanics_topology2d.md),
[`mechanics.homogenization2d` and `thermal.homogenization2d`](homogenization.md) documents, from **File › Open**, **Open
document**, **Open example** or **Problem types** (which opens the first example of the type chosen). Running, Cancel, the
40,000-triangle bound, the refusals at their rows, the out-of-date label and the sessions are those above.

- **Topology optimization.** The tree edits the material, the optimization's numbers (an empty input takes the engine's
  default), the support and traction of each boundary, the body force and the element size. **Colour by** offers the
  filtered density, which the stiffness uses, and the design density, both white (0) to black (1), and |u| of the final
  design. **Convergence** draws the compliance per depth of the start (step 0) and of every update. **Values** gives why the
  run stopped, the compliance, the volume fraction, the last design change and the final optimality residual, with a
  sentence on what the residual means.
- **Periodic cells.** The tree edits the cell (whole, or a quarter mirrored), the plane, the materials and the element size.
  The view shows the mesh of the full cell coloured by region; **Mesh** turns its lines off. The table is the effective
  tensor, rows and columns in the order it names. **Colour by** also offers the microscopic fields of each unit case: the
  stress for ε_xx = 1, ε_yy = 1 and γ_xy = 1, or the heat flux and the periodic part of the temperature for 1 K/m along x and y.
- **Warnings.** The shipped example stops at its limit of 60 updates and says so (`W-ITERATION-LIMIT`); with a limit of
  200 it converges after 184. Every warning of the document and of the run is listed above the field with its code and place, and the
  reason if the document accepts it.

The page has no progress of a running optimization, no 3D cells and no export of a design as a shape.

Criteria fixed on 2026-12-23 before the implementation, met on Linux with Python 3.12 with one exception: the flow adapter's tests were to
pass unchanged, and two lines that took the page to have one adapter had to be corrected (the list of types and the
place of the test's own adapter). Every result array equals that of
`simcase.run` by SHA-256, and the tables, curves and values equal it bit for bit; the shown texts are those numbers to six
digits; painted values agree with numpy within 1e-6 of the largest (regions exactly); every warning is shown; sessions come
back byte for byte; sixteen refusals appear in the kind's words at the row their path names; seven injected faults are each
caught. In Chromium at 1440 × 900 and 1280 × 800 the three shipped examples open, run and save without a console error, a
policy violation or horizontal scroll. Not run: other browsers, Windows, macOS.

- `tests/simcase/test_studio_physics2d_solids.py`; `tools/studio_browser/physics2d_solids_browser.mjs` (a local browser check).

### 2D physics: electrostatic actuation

The same page opens, edits and runs [`em.electrostatic_actuation2d`](em_electrostatic_actuation2d.md) documents, from **File ›
Open**, **Open document**, **Open example** or **Problem types** (which opens the first example of the type chosen): an elastic
electrode pulled to a grounded one. It answers first up to which voltage the electrode holds.

- **Usable voltage limit** stands above everything else, with its reason. Where another motion, such as a tilt or surface ripples, gives way
  before the voltage maximum, the block says that the maximum is not a safe limit and what share of it the usable limit is. Where no
  limit was found it says so and where the curve ended. A coarse mesh can put the limit too high; the block repeats the
  document's note on that, and the note that a model which may be cut at planes of symmetry does
  not see tilting; without a limit found, the block then speaks of the limit within that symmetry only.
- **Voltage – travel** draws the curve: solid where the solid is stable, dashed where it is not, with the usable limit, the
  voltage maximum and the requested voltages marked. A requested voltage without a stable state, or above the end of a
  curve on which no limit was found, is marked on the voltage axis; the legend says which. A click or the arrow keys read a point.
- **Requested voltages**: status, displacement, travel, force, charge and sensitivity; with **Natural frequencies** set, a second
  table gives them with the voltage held. A number that does not exist is a dash beside a status that says why.
- **State** chooses a requested voltage and **Colour by** |u|, u_x or u_y of it, or of a mode, drawn on the original shape. Only the
  solid is painted: what moves in the gap is the mesh. The shapes of modes are scaled by the mass, so their size means nothing.
- **Edit**: the requested voltages, the largest travel, the number of modes, Young's modulus, Poisson's ratio and density of
  the solid, the permittivity of the gap and the element size. The shape, supports and ground are edited in the document.
- **Korean**: this adapter's page also speaks Korean (the language box, or `?lang=ko`); the engine's detailed sentences stay in English.

A mesh above 5,000 triangles is refused before the solve. The time grows faster than the mesh: with one thread of a cloud machine, finding the limit alone
took 50 s for a stiff beam of 4,644 triangles and 224 s for a soft layer of 5,146.
Voltages and modes add to that (the beam with three voltages and three modes: 239 s); after 15 minutes the page says that the run still goes on, and **Cancel** ends it. A document whose fields
would not fit in a record of 8 MB is refused before the solve, and names the voltages or the modes. The page has no editing of shapes, no
deformed shape, no field in the gap, no progress of a run, no 3D and no axisymmetric component.

Criteria SA1 to SA15 were fixed on 2026-12-23 before the implementation; Linux, Python 3.12:

| Check | Result |
|---|---|
| The page's run against `simcase.run`: every array by SHA-256, the limit, tables and curve | equal bit for bit |
| Shown texts against the record, six digits; missing numbers | equal; a dash and a status each |
| Painted values against numpy; pixels of the gap | within 1e-6 of the largest; none painted |
| The curve's points on the drawing; solid and dashed parts | within 0.5 px; as `curve_stable` |
| Refusals in the kind's words at their value's row | ten of ten |
| Warnings of the document and the run | all shown |
| Save, open and save again | byte for byte |
| Injected faults | seven of seven caught |
| Chromium at 1440 × 900 and 1280 × 800, three examples | no console error, policy violation or horizontal overflow |
| The other adapter's tests unchanged | the lists of the page's adapters name one more |
| New fast tests, at most 20 s | 10 s |

Not run: other browsers, Windows, macOS, installed wheels.

- `tests/simcase/test_studio_physics2d_actuation.py`, `studio_physics2d_actuation.cjs`;
  `tools/studio_browser/physics2d_actuation_browser.mjs` (a local browser check).

### Species transport on the 2D page

**Problem types → Species transport** runs [`species.transport2d`](species_transport2d.md), steady or in time
(TR-BDF2 at the study times), on the kind's own mesh and with its own solve (`simcase.species_transport2d_mesh` and
`simcase.solve_species_transport2d`, the same as `simcase.run`; the record keeps the SHA-256 of every result array).
With a `flow` block the solve splits the flow's corner triangles and solves the flow first, and the record's mesh is
that split mesh. **Open example** adds the shipped tubular reactor and the channel with its Stokes flow, and the
page's own tubular reactor filling up from empty to 120 s (12 study intervals of 10 s, adaptive steps at a relative
tolerance of 1e-3 and a concentration tolerance of 1e-6 mol/m³; about 2 s with one thread).

- **Edit.** The tree lists:
  - the study, steady or in time. In time every species gets an initial concentration (0 mol/m³ where none is
    given) and the times from 0 to 10 s in 10 intervals; steady drops the keys of a study in time;
  - each species' diffusion coefficient (m^2/s, cm^2/s; above 0). A per-region form and the elements are shown and
    kept as written;
  - each reaction's forward and reverse rate-constant text (a blank reverse constant removes the reverse
    reaction). The setter takes a number above 0 and a unit; the reader then checks the unit against the reaction's
    order n, the sum of its orders (1/s for n = 1, m^3/(mol s) for n = 2), and its refusal (`E-UNIT-DIMENSION`) is
    shown at the reaction's row. Orders and Arrhenius records are shown and kept as written, and so are surface
    reactions;
  - the constant advection velocity (m/s, mm/s; blank removes it) and the temperature (K, degC). A `flow` block is
    shown and kept as written;
  - one condition for each (boundary, species) pair: a prescribed concentration, an inward species flux, a mass
    transfer (k_m at or above 0 and c_b), or none (zero diffusive flux). The pair leaves its other map, and a pair
    that keeps its map keeps its place in it. The units are the reader's (mol/m^3, mmol/cm^3; mol/(m^2 s),
    mol/(cm^2 s); m/s, mm/s, cm/s);
  - the stabilization (none or SUPG) and the element size;
  - in time, each species' initial concentration, the study times as an end and a number of intervals (uneven times
    are shown and kept as written), and the time stepping (adaptive or fixed). The tolerances are shown and kept.
- **Run.** The check estimates the triangles (4 A / h²) and the time. Steady, it is a fitted cost of the triangles T:
  2.5e-6 T^1.4 s, with a flow block 6.5e-6 T^1.5 s (one thread: the tube at 1,882, 7,566 and 30,432 triangles, the
  channel at 2,332 to 15,226). In time, the adaptive steps decide the time and no estimate bounds it before the run.
  The estimate is its fast end: the least steps the engine takes (`simcase.species_transport2d_least_steps`: with
  adaptive steps galerkin's `MAX_STEP_SHARE` of 1/8 makes at least 8 per study interval, with fixed steps one), at
  3e-5 s per estimated triangle and step, at or below every run measured (8,000 triangles and 100 intervals: 192 s
  estimated, 205 s real). It reads "at least about … s (no estimate of the longest time)". Run asks first (Run, Not now) when that fast end is above 120 s. A mesh above 40,000 triangles is
  refused after meshing and before the solve. So is a run in time whose record would exceed 8 MB, at
  `study.time.values`. The record's estimated size, without the run's warnings (not known before the solve), was
  measured within 2 % above the record on five runs.
- **Results.** **Colour by** offers each species' concentration (mol/m³), in the document's order, the first shown
  first. A steady record adds each reaction's rate density and, when a reaction gives its enthalpy, the reaction
  heat. These two are of the last state only, so a record in time has neither. With a `flow` block the page adds
  the flow's pressure, and the arrows and streamlines follow its P2 velocity; the flow is solved once and steady, so
  it is the same at every instant. The probe reads the shown species.
- **Boundaries.** One row for each boundary and species ("left · A"), every pair listed, sorted by species. The
  columns are the diffusive and the advective inflow per metre of depth from the kind's balance. A boundary without
  a condition for that species reads "—" (zero diffusive flux). In time the rows are the run's totals, the same at
  every instant, and the note says "over the whole run": a state's own balance is that of the engine's last internal
  step, not of the output interval.
- **Values.** Each species' minimum concentration and nodes below 0 (in time at the instant), its balance closure and
  production, the largest cell Péclet number, and the Newton iterations and residual (steady) or the run's accepted
  and rejected steps (in time). With a `flow` block they add the flow's net volume flow share and largest
  |div u|·h/U, as reports, not gates. The warnings (`W-INFLOW-NO-INLET`) are listed with their paths, and the tree
  marks the row of each.
- **In time.** The record keeps the fields and values of at most 101 instants (all of them when there are no more;
  otherwise evenly spaced, the first and the last included). State 0 is the initial state, and every state is at a
  study time. **Over time** draws each species' total amount Σ wᵢ cᵢ in mol per metre of depth (wᵢ the lumped nodal
  area) at every study time.
- **Progress.** A run in time shows its progress beside **Cancel** (the shell's progress line): the time reached of
  the last study time, the accepted and rejected steps and the seconds so far, reported by the kind's solve after
  each accepted step (it only reads; the result is the same without it). A steady run shows none.
- **In the document.** The species list and the stoichiometry, orders, Arrhenius records, surface reactions,
  per-element balances and the flow block are edited in the document.

Checks: `tests/simcase/test_studio_physics2d_species.py` (the route against `simcase.run`, the record against the
result at every kept instant, the kept instants, the bound and the size estimate, nine refusals and a solve that does
not converge, Cancel, the progress of a run in time through the status route, the record fixtures),
`tests/simcase/test_studio_physics2d_species_page.py` (each species drawn and probed, the
setters' units against the reader, a refusal and a warning at their rows, sessions and an older Studio's refusal) and
`studio_physics2d_species.cjs` (the setters write the shipped tube, each setter and its removal, the refusals, what is
kept as written, words). The record fixtures, the steady tube and three instants of the filling tube on stored
meshes, agreed under the SkylakeX, Haswell, Sandybridge, Nehalem and Prescott kernels with one thread within 2.6e-13
of each float64 number's scale and exactly in float32 (2026-12-23). The filling run's fixture was written again on
2026-12-24, when galerkin began to bound each adaptive step by 1/8 of its output interval (45 steps accepted instead of
41, none rejected); on 2027-01-01 it agreed under SkylakeX within 1.2e-16 and Haswell within 3.7e-14, exactly in
float32, with the same 45 steps, which is reported, not tested. The filling tube's whole run takes 125 accepted steps;
its test bounds them at 135 (raised from 60 by decision on 2027-01-01). The size check compares the estimate with the record
without its warnings, because a run's warnings are not known before the solve. The refused case of a solve that does
not converge is 2A → B with k = 1e20 in fixed steps, because the earlier case (the steady tube with k = 1e12) now
converges. `tools/studio_browser/physics2d_species_browser.mjs` also compares two runs of the tube (another rate
constant: b − a on the map, at the probe and in the tables) and brings the tube back with its runs after the channel
replaced it (B2, 1440, 1280 and 390 pixels).

## 3D frames

Choose **Library → 3D frames** to build, load and run frames of straight beams and truss bars. The page runs the
three document types of [3D frames](frame3d.md), `mechanics.frame3d` (statics), `mechanics.frame_modes3d` and
`mechanics.frame_buckling3d`, and the path of [large-displacement frames](frame_large_displacement3d.md)
(`mechanics.frame_large_displacement3d`, below), through `/api/frame/run`. It opens with the portal frame under a lateral load.
Its routes (`/api/frame/check`, `/api/frame/run` and the unit switch's `/api/form/convert`) take only
`application/json` bodies (else 415) up to 32,000,000 bytes (else 413), a frame at the run bound and its unit
switch being megabytes; the other pages' body routes keep 1 MiB.

- **Open.** **Open example** lists the five shipped documents: the portal frame, the cantilever with a tip load, the
  beam's modes, the column's buckling and Lee's frame (large displacement). **Open document** reads a document file; **Open session** reads a session
  file of this page. Before another frame takes the place of runs or edits that no file holds, the page asks. File › Save
  (Ctrl+S) saves the session when there are runs and the document otherwise, unless the tab holds a project, whose
  file has no frame in it; the save dialog and its message say so. **Save document** (on the document row) writes the file's own text while the document is
  unedited, and two-space JSON with a final newline after an edit.
- **Fields from the slot table.** The page has no rules of its own about values. `GET /api/form/{type}` answers, for
  any registered physics type, the slots that apply to its documents: each path pattern, its slot kind, value forms,
  enum values, requirement and default, and for a quantity its SI unit, unit menu (`physmat.units.menu`) and
  description. The frames page is its first user: each field shows its quantity and menu; a value is written into
  the document as typed (a number and its unit; a bare number for a coordinate or a value without a unit) and
  `POST /api/frame/check` answers every edit. The items of a vector are separated by commas and the points of a
  general section by semicolons (`150 mm, 50 mm; -150 mm, -50 mm`). **Apply** without a change keeps the value in the
  form the document writes it, such as `{"unit": "kN", "values": [0, 0, -20]}`; a count or a coordinate written as text (`"4"`) becomes the number. The
  page itself
  checks only that a field is filled and the structure it adds or removes: a node, a member, a section, a nodal or
  member load, a spring, a held list, a release, or a key the slot table offers there.
- **Language.** The page follows the workspace's language choice (English or Korean) at once. A change keeps the
  document, the runs, the shown diagram and its scale, the turned view, and a text typed into a field and not yet
  applied. Numbers, units, the document's own keys and names and the saved files are the same in both languages. The
  reader's messages are English; in Korean, a short Korean sentence for the message's code comes first.
- **Edit.** The tree lists the document, the nodes, sections, members, supports (held components, springs and
  prescribed values), loads (static and buckling), the study values (length unit, subdivision, station count, mode
  count, torsional buckling) and the units. A support takes `clamped` (all six components), `pinned` (ux, uy, uz) or a
  list of components, and the page says so beside the field. Removing a member removes its member loads too; the
  supports, springs and loads of its nodes stay, and the page names a node that no member holds any more. **Undo** and
  **Redo** (Ctrl+Z, Ctrl+Y) step through the edits of the open frame, 100 at most. As on every page, they
  act on the model on screen: they are off while the Library is open, and on the pages that keep no edits. A refusal is shown in the kind's words at the field its path names, or
  at the object it names (a member, a section, a load, the physics entry) when no field holds the path, and its tree
  row is marked. `W-NODE-ON-MEMBER` is shown on its node, and the warnings of a run above its values. A modes or buckling document with a member
  solved in one part shows a line recommending at least 16 parts for it, since that member's own modes are not
  resolved (the first bending frequency of a pinned beam is within 4e-5 of its closed form at 16 parts).
- **Units.** The **Units** row offers one menu per group of quantities that share an SI unit and a menu. A choice
  sends every text of that group to `POST /api/form/convert`, which rewrites it in the chosen unit with
  `physmat.units` (the SI value is kept exactly); the solved case is the same.
- **Run.** The check gives the number of galerkin members and an estimated solve time from runs measured on one
  machine. The run reads, solves and writes the record in a child process: **Cancel** ends it and keeps nothing.
  Studio runs at most 21,000 galerkin members. The registered bound was 23,000, from runs through this route
  without the page (23,725 members took 55.0 s and 27,729 took 80.0 s, on one thread; the engine alone solved 29,862
  members in 51.1 s); through the page a static run at that bound took longer than 60 s (below). After that
  measurement the bound was lowered to 21,000, so that Studio does not offer a size measured over its limit. A record
  of 64 MB holds about 30,000 members (2.1 kB each), so time sets the bound. A larger document is refused before
  solving, in Studio's words, at `geometry.frame.subdivision_count`, saying what still runs it: `simcase.run` or
  `python -m simcase run`, where a static frame of 34,510 members ran in about 2 minutes on one thread. The kind's
  own bound is 200,000.
- **Model view.** A three.js view (drag to turn, wheel to zoom, arrow keys) draws the nodes (interior split nodes
  smaller), the members, and the point loads as arrows of |load| × one stated scale per kind, written with its unit
  in the legend ("1 kN = x m", "1 kN m = x m", "1 kN/m = x m"); gravity is one arrow at the frame's centroid. A line
  load on [from, to] (the whole member when no range is given) is n = max(2, 1 + ⌈8 (to − from)/L⌉) evenly spaced
  arrows with its linear value, an envelope through their tails and a base line over [from, to] only. A load given
  in local axes is turned with its member's axes. Glyphs have a fixed size h = 2.5% of the model's extent at every
  zoom:
  - a release is drawn inside its member end, one marker per released component: rx, ry or rz is a ring of radius
    h/2 normal to the member's local x̂, ŷ or ẑ (a hinge about local z is a ring in the local x–y plane); ux is two
    short strokes along ŷ;
  - a spring is drawn in global axes at its node: ux, uy or uz is a zigzag of length 2h along −x, −y or −z; rx, ry or
    rz is a coil of two turns about that axis. Its size does not show its stiffness.

  **Drawn on the model** lists the same facts as text, for the keyboard and screen readers: per member its releases
  and member loads (position or range, values in SI and global axes, and the axes they were given in), per node its
  springs with the document's stiffness text (the first 200 rows, with **Show all rows**). Thermal loads and prescribed displacements are not drawn. Releases and
  springs are drawn from the document the page holds (after a run, the run's document). **Local axes** draws each
  member's x̂, ŷ and ẑ at mid-length from `galerkin.frame3d.member_axes`; **Sections** draws each section's outline
  to scale. `tests/simcase/test_studio_frame_glyphs.py` compares every glyph with the engine's own inputs (the
  galerkin members' releases, the springs, point and line loads of `solver_inputs`, the nodes and the parts' axes),
  to 1e-12 of the model's extent.
- **Results.** **Show** chooses the deformed shape (x + s u at every station, scale "× s") or a diagram of N, Vy, Vz,
  T, My or Mz drawn off each member in its local plane (Vy, Mz, N and T along ŷ; Vz and My along ẑ) at a stated
  scale; each automatic scale draws the largest value at a tenth of the model's size, and **Scale** overrides it.
  Diagrams and shapes are polylines through the stations, and the page says that nothing between stations is
  computed. Every point load inside a member is marked on the diagrams, with "jump at this load; stations are x m
  apart"; at a point load a station holds the value after the load. Pointing at a member reads the nearest
  station: its member, part, distance from the document member's start and value, said to be a station value. The
  tables give the strain energy, the largest displacement, the equilibrium residual, reactions and spring forces by
  node, end forces (the first 200 member ends, a member filter and **Show all rows**) and the largest normal stress
  per member (or "not available" for a section without section points). A modes or buckling run lists its
  frequencies (Hz) with modal mass, or its load factors, and the torsion energy fraction; choosing one draws its
  nodal shape at a stated scale. After an edit the results are marked out of date. Every number is shown to four
  significant digits.
- **Sessions.** **Save session** writes `{format: "openphysics-studio-session", version: 1, application: "frames",
  document, source, runs}` with up to four runs (`studio-frame-run-v1` records), and **Open session** reads it back.
- **Large-displacement paths.** A `mechanics.frame_large_displacement3d` document runs its path (load control or arc
  length) on the same page, with its own estimate, progress and results:
  - *Estimate and time.* A path takes about t = c + S·a·(M/1000)^p seconds for S converged states of M galerkin
    members: c = 1.60 s, a = 7.44 s, p = 1.73. The law was fitted after the runs (post hoc) through the route, on one
    thread, on Lee's frame split in 1, 2 and 4 parts and a 4 × 4 space grid at 480 and 1,800 members. On three runs
    held out of the fit it was within a factor of 2: Lee in 3 parts with 20 load factors (5.6 s, estimated 5.6 s),
    Lee in 3 parts by arc length (23.3 s, 24.5 s) and a pyramid of truss bars on beam columns (2.0 s, 1.7 s). The page
    says "about" with the range from half to twice the estimate. Studio runs a path for up to 60 s on the machine of
    the fit. Under load control S is known, and a path over 60 s is refused before solving, in size words. Under arc
    length S is not known, and a path is refused only when 10 states alone would take longer. Otherwise it starts, and
    Studio ends it after 60 s, keeping the states so far ("stopped by Studio after 60 s at state k, λ = …").
  - *Progress.* While it runs, the toolbar shows the latest state and its λ; **Cancel** ends it and keeps nothing.
  - *Stopped paths.* A path that stops (`E-PATH-STOPPED`: a step that does not converge, `max_steps` before the stop
    condition, or Studio's 60 s) is a result. The page shows "stopped at λ … (state k) on its way to …: reason" in red,
    with the states so far, and never says it is complete. A path stopped before its first step shows state 0 and says
    so.
  - *States.* A slider runs over the states and shows each state's own number; λ is shown, never used to find a state.
    Each state shows λ, its stability from the negative-eigenvalue count of the symmetric tangent (0 stable, more
    unstable with the count, "not determined" when it was not computed or could not be verified, never "stable"), the
    signed σ at the place of the largest |σ| (member, part, node and section point; "not available" for sections
    without section points), why it is kept, and the warnings that name it.
  - *Curve.* λ against one displacement component of a node chosen from every node, interior split nodes included
    (at first, the node and component of the largest displacement at the last state). Every state is a point;
    unstable stretches are red and dashed; critical points are diamonds at their own displacement
    (`critical_point_displacement`). The critical points are listed with the states of their bracket, or the search
    says "not searched" (`critical_points` false) or "not placed under load control".
  - *Drawing and end values.* The deformed state is drawn at scale 1: each galerkin part is straight between its
    displaced nodes, and the page says so. A kept state lists the forces and moments at both ends of every galerkin
    part in that part's own corotational axes, which are shown, and the reactions at the held nodes (those with every
    component 0 are counted, not listed).
  - *The record.* It keeps every state's λ, negative-eigenvalue count, signed largest σ and its place, and
    displacement (S, N, 3) in float64 (32·N bytes a state in base64), and the critical points with their
    displacement. The rotations, reactions, end forces and axes are kept for every state that fits in 64 MB. Always
    kept: the first and last states, both ends of every critical point's bracket, every state a warning names, and the
    states of the largest |σ| and the largest λ; the others are evenly spaced. A path whose always-kept states do not
    fit is refused in size words. The page says how many states are kept in full.

The record `studio-frame-run-v1` holds the document, the summary's values, the galerkin nodes and members, each
document member's axes, every station array the page shows or draws in float64, the nodal arrays, and for modes and
buckling the factors (float64) and shapes (float32, drawn only), with the SHA-256 of every result array. Finished runs
are kept within 256 MB of records, the oldest freed first.

Large documents, measured in headless Chromium with software-rendered WebGL (SwiftShader) and a one-thread server
(`tools/studio_browser/frame_large_browser.mjs`):
- a space grid of 16 × 16 bays and 10 storeys split into 24 parts per member (199,920 galerkin members), four runs:
  the model is drawn a median 0.7 s after the check answers, and a pointer pick takes at most 3.1 ms. **Registered,
  not met**: the check takes a median 7.3 s, 6.8 to 9.6 s (bound 5 s), and opening to a drawn model 8.2 s (bound
  5 s). On the server the check is 2.7 s of reading the document and 2.8 s of building the galerkin members; the rest
  is sending and reading its answer;
- at the registered run bound of 23,000, a grid of 25 × 24 bays and 12 storeys (22,788 members), four runs:
  **registered, not met**, a
  static run from **Run** to drawn results takes a median 61.4 s, 54.2 to 62.1 s (bound 60 s), of which the solve in
  its child process is 54.0 s; six modes take 104.7 s (bound 120 s); the results are drawn 2.0 s (static) and 1.8 s
  (modes) after the record arrives (bound 5 s). The run bound was set from runs through the route without the page
  (23,725 members in 55.0 s); the page adds the child's start, the polling and the drawing. After this measurement the
  bound was lowered to 21,000 (a choice made after it; the gate is not judged again). For information, through the
  page 21,900 members took a median 57.0 s, and the grid of 24 × 22 bays and 12 storeys (20,124 members) 50.7 s
  static and 86.7 s for six modes (three runs).

Checks:
- `tests/simcase/test_studio_frame.py`: the saved documents against the test's own edits byte for byte; the route
  against `simcase.run` (SHA-256 of every array, the record's float64 arrays bit for bit); every shown number against
  its record value; every unit of every menu; the drawn geometry against numpy; 27 refusals and the run's at their
  fields; the form and convert routes; Cancel; five record fixtures on two OpenBLAS kernels.
- `tools/studio_browser/frame_browser.mjs`: a local browser check at 1440 × 900 and 390 × 844.

## Particles and rays

Choose **Library → Particles and rays** to run a [particle or ray document](tracing3d.md)
(`em.charged_particles3d`, `flow.particles3d`, `em.rays3d`) and look at its paths. The page opens one of the four shipped
examples or a document file as it is, and runs it unchanged with `simcase.run` in a child process; **Cancel** ends the
run and keeps no result; a run of more than 15 minutes is announced and goes on until it ends or is cancelled. The page edits nothing, writes no session and is not part of a project file: change the
document in an editor and open it again.

After a run the page shows:

- the paths in the 3D view of the model page (the same turning, moving, zooming and keys), inside the outline of the
  component, with the faces between two regions shaded;
- a time slider over the output times, with **Play**. A particle is drawn only where the run stored it: between two
  output times its path is a straight line, and the page says so. More output times give a smoother path. Rays have no
  slider; every point where a ray turned is drawn;
- a marker at the end of each path, its shape saying how the path ended: a disc is still moving, a square stopped at a
  wall, a triangle left through a boundary, a cross ended at a limit of the trace;
- **Colour by** how the path ended, its release or its speed (rays have no speed), and **Show arrivals at** one boundary,
  which greys the other paths and says how many of the arrivals there are drawn;
- the release, number, end, time, speed or optical path length, and place of a path you click;
- the arrivals per boundary (stopped, escaped, least, mean and greatest arrival time and speed, or optical path length;
  "—" where nothing arrived), how many paths ended in each way, and the [warnings of the run](#warnings-of-a-run) above the drawing.

**Limits.** At most 2,000 paths and 400,000 points are drawn, fewer when the record would pass 8 MB. The paths drawn are
then one of every boundary reached, way to end and release, and the rest an even choice by number; the page says "2000 of 10000 paths are drawn", and the tables still count every path. The
speed colours are rounded to 1/65535 of the largest speed; positions are the run's, rounded to 32-bit floats. One run at
a time. The page draws no field and has no section view, comparison or video export.

Measured on 2026-12-23 in a four-core container without a graphics card (headless Chromium 1440 × 900, software
rendering): the four examples were drawn 1.4–4.2 s after **Run**. A run of 10,000 particles at 200 times took about 30 s;
its record of 7.6 MB was drawn 0.9–1.3 s after it arrived. A marker lay within 0.25 pixel of the camera formula at 1440 × 900 and within 0.95
pixel at 390 × 844 (bound 1 pixel).

Registered, not met (2026-12-23): one move of the time slider within 100 ms (median) with 400,000 points drawn, on that
machine. Seven sessions of 21 moves gave medians of 76 to 108 ms, two of them above 100 ms, and single moves up to
215 ms. Drawing the lines without a graphics card takes most of it; not measured with one.

Checks:
- `tests/simcase/test_studio_tracing.py`: the record and what the page would draw and say against `simcase.run`, for the
  four examples and a document of two releases; the choice of paths above the limits; refusals, warnings and Cancel; and
  that five deliberate faults are caught (exchanged axes, a shifted time, exchanged statuses, a missing end point, a table
  counted from the drawn paths).
- `studio_open_documents.cjs`, `studio_document_route.cjs`: **File › Open** of the shipped particle and ray documents goes to this page.
- `studio_tracing.cjs`: words in both languages, paths up to a time, markers, colours, picking and numbers.
- `tools/studio_browser/tracing_browser.mjs`: a local browser check.

## Multiphysics models: heat → optical modes

Choose **Library → Heated silicon waveguide** (“Heat → optical modes · coupled”) to open a
[multiphysics document](multiphysics_document.md): two physics on one geometry and one mesh,
joined by a coupling, solved by one **Run**. The template is a 500 × 220 nm `physmat:Si` core on
`physmat:SiO2` in a 6 × 4.5 µm window, with a 2 µm × 100 nm heater 1.1 µm above the core. **Heat 1**
holds the bottom edge at 300 K and heats the heater region; **Modes 1** finds the optical mode at
1550 nm; the coupling **Heat 1 temperature → Modes 1 temperature** gives every triangle the mean
of its three node temperatures, and the optical solve uses n = n₀ + (dn/dT)(T − T_ref) there. The
heater is a local record with a lossless placeholder index; metal loss is later work.

The workspace edits the document itself, so it keeps every key it has no form for, and
**File › Open…** opens any multiphysics document, such as the
shipped [heated slab example](../../../examples/simcase/multiphysics_heated_slab.json).

- **Model builder.** One Component (Geometry 1, Materials with one item per material in use,
  Mesh 1 shared by every physics), the physics with a badge giving their place in the solve
  order (a cycle shares one amber number), **Couplings** with one item per coupling named in
  words, and **Study** with the **Study 1** node, the derived solve order and any iteration step
  (the group is *Study*, so no two items of the tree share a name). Settings shows the
  plain names; the names the file uses (the physics type, “Name in file”, the format line, and
  for a coupling whether its input takes one source) are under a closed **File details**. A red count on a node is the number of problems to fix there.
- **Add physics** lists the installed providers and their kinds from their manifests, each with
  its ports (unit, where the values live, and for inputs whether they take one source or add
  their sources). Studio adds heat transfer and optical modes here; the other kinds are listed
  and greyed with the reason (the Joule heating and thermoelastic kinds solve their own coupling
  and stay start-page applications). Adding a second physics turns a one-physics model into a
  multiphysics model; **Remove physics** leaves the couplings that named it on screen as
  problems to fix, never dropping them silently.
- **Add coupling** picks an output, then one of the inputs that can take it; the others are
  greyed with the reason (the same physics, another quantity, another unit, an input that
  already has its one source). An output of single numbers is listed greyed as, for example,
  *Modes 1 effective index (single numbers, not a map)*. Opened for one input (**Add coupling**
  from a suggestion in Messages), From lists only the outputs that input can take: a
  temperature input is offered temperature fields only. The transfer is Same mesh, the only one in this release. When an
  input could obviously be fed (Modes 1 temperature from Heat 1), Messages suggests the
  coupling; nothing is coupled until you add it. Until then Modes 1 carries a warning in the
  tree, on its Connections node, in its Settings and in Messages: “Temperature input has no
  source: uses n₀ at T_ref (300 K)”. The tree's **!** badge is named with the physics and the
  problem, as its tooltip and its accessible name: *Modes 1: Temperature input has no source: uses
  n₀ at T_ref (300 K)*. Without a coupled temperature the optical solve applies no
  index change, so every material keeps n₀, its index at its reference temperature (the shared
  T_ref is named when every material has the same one). Removing a coupling leaves a message
  with **Undo** until the next edit.
- **Ports are not dragged.** The port dots show what each physics sends and takes; their tooltip
  points to **Add coupling**, which checks the pair. In the tree, heat transfer is marked ∿ and
  optical modes λ, as in the single-physics applications.
- **Connections** is drawn from the couplings: nodes in solve-order columns, input pins on the
  left and output pins on the right with their units, one wire per coupling. Each port has its
  own row with its dot on the node edge, and a wire starts and ends at the dots of the ports its
  coupling joins (Heat 1's wire leaves from “temperature”, not from “heat flux” below it). A coupling that
  fails the check is drawn red and dashed with its short cause, or listed under the diagram when
  its physics is missing. A cycle is boxed: amber until it has an iteration step, then blue. Its
  message proposes the engine's defaults, and **Accept iteration step** writes them to
  `study.loops` (Undo reverts it); its values are edited under Study 1 › Iteration step.
- **The check runs on every edit** with the rules of `simcase validate`. Each problem appears in
  Messages (with Show and a one-click fix when there is one: Remove coupling, Use same mesh,
  remove the mesh key one physics does not read, Accept iteration step, Fill from physmat), on
  its tree node, in its Settings, and on the diagram for couplings. The engine's code and text
  stay under Details. While a problem is open, Run is disabled and says why (“Fix 1 problem in
  Messages to run”). A coupled temperature needs a thermo-optic coefficient and a reference
  temperature for every optical material: `physmat:Si` and `physmat:SiO2` carry them, and for a
  local record **Fill from physmat** copies physmat's values in (noting the source) or **Use
  physmat:… instead** switches its regions to the library material.
- **Run study** solves every physics in solve order, with the same ▶ and label as the
  single-physics models. The ▶ is decoration with an empty alternative text, so screen readers
  read the label alone (“Run study”). The Study dock lists each physics or iteration
  step with its state (Waiting, Solving…, Done in 0.3 s, Iteration 7 of up to 30 with the last
  change, Did not settle, Not run), Connections shows the same states while it is open, and **Stop run**
  ends the run at the engine's next step: after the physics being solved, or inside an
  iteration step after the current iteration. A run that fails or is stopped keeps no partial
  result; Messages names the physics that failed, and the previous complete run stays. A sweep
  is checked but not run here; the [sweep page](studio_sweep.md) at `/sweep` solves it (the run reason says so). An edit after a run marks **Out of
  date (last run: Done in 0.3 s)** the rows of the steps whose inputs it changed, on the dock and
  in Connections: a step's own physics, the couplings into it, the shared geometry, materials, mesh
  and study, and every step upstream of it. Removing only the coupling into the optical modes
  leaves *Heat 1 · Done in 0.3 s* and marks *Modes 1 · Out of date (last run: Done in 1.2 s)*; the dock heading reads “Run 1 ·
  the model changed since; press Run to update” and the footer “Model edited since run 1 · press
  Run to update”. Whether a run is current is decided by content: an edit undone by hand (a
  coupling removed and added back, or Undo) makes it current again, and Messages, the dock
  heading and the footer then say the same sentence, “No need to run: Run 1 already has these
  results. Run study adds a copy with the same values”, which says first that nothing needs running
  (Messages adds “Also solve without heater” is ticked again when an Undo ticked it again). Messages
  also offers **Show Run 1**, which shows that run under Results without changing the model. A run read
  from a session file or recovered from this browser has no solve times: its rows read **From
  file** or **From this browser** (an iteration step keeps its count, *Settled in 7 iterations · from
  file*), the dock heading “Run 1 · read from file, not recomputed” (or
  “recovered from this browser, not recomputed”) and the footer adds “has the results of
  the current model” (round 20; before, “press Run to compute it here”); a run made in the tab keeps the words above. A named run is “Run N · name” in the dock
  heading and the footer, as in the optical application: “Run 1 · Heater 2e14 · solved from the
  current model”, “Run 1 · Heater 2e14 matches the model · press Run to solve again”, “Model
  edited since Run 1 · Heater 2e14 · press Run to update”.
- **Also solve without heater** (beside Run, *(about 1 s more)*) is on when a model whose optical modes
  take a coupled temperature opens. After the coupled run, Studio solves the optical model alone
  with no temperature input, through the same run route, and fills the heater-off column. It is
  skipped when the kept column has the same content. While no coupling sets an optical
  temperature the option stays in place, disabled, and says “needs a temperature coupling”.
  When a coupling comes back (added again, Undo or Redo) the option returns as it was chosen,
  and Messages adds “Also solve without heater” is ticked again. The label is associated with its
  box (`for`), so a click anywhere on it, the time note included, ticks or unticks it; the box is
  ticked when the model opens, so the first click unticks it (round 19).
- **Results** has a page per physics and a **Coupling check**: the solve order used and, per
  coupling, what was sent (“1,726 node temperatures, 300.0–319.0 K”), what was received
  (“3,334 triangle means (mean of 3 nodes)”) and the check (“Passed · max |received − sent| =
  0 K”). Heat 1 shows the temperature map. Modes 1 shows the answer first, the n_eff table, and
  below it the maps of its coupled input: the temperature and the refractive index (or its
  change n − n₀ = (dn/dT)(T − T_ref), computed by the server from the document's values) on the
  core. The modes table has the optical application's columns, | Mode | n_eff | Polarization |
  Loss (dB/cm) | A_eff (µm²) | ([Modes table](#modes-table); the loss header's second line says *absorption only (closed window)*, or *absorption + leakage into the PML* for a result with an open boundary), names its rows *Mode 1*, …, and the note under it gives the
  ranking sentence, “Modes are ranked by effective index.”, and the number of modes the model asks for, “This model asks for 2 modes: Modes 1 ›
  Modes to find” (the template asks for two, so its table shows a TE-like and a TM-like mode), a link to that setting (after an edit, “This run asked for …”). The n_eff table has “n_eff without heater” and “Δn_eff (coupled − without heater)”, signed and
  with the 8 decimals of n_eff (the template gives +0.00215086). The note under the table says
  what the baseline is: “without heater = Modes 1 alone with no temperature input: every material
  keeps n₀, its index at T_ref = 300 K”. The column is valid while the optical model solved alone
  (the run's document without couplings, loops and thermo-optic keys, compared with sorted keys)
  is the one of the shown run; otherwise it is marked “(other model)”, Δn_eff is left out, and
  **Run Modes 1 alone** refreshes it. A result names its run and does not change when the model
  is edited.
- **Runs.** Up to 20 runs are kept with their values, and their maps within the 16.8 MB budget
  ([keeping heated runs](#keeping-heated-runs-values-and-maps); six runs before H1), with the
  optical rules and words: Results › Runs lists
  “Run N · name · time”, **Run name** (Enter pins) and **Unpin this run**; pinned runs stay, and
  when a 21st run arrives the oldest unpinned run is replaced. Selecting a run shows its result
  and its freshness line; it does not change the model. With 20 pinned runs, Run says to unpin
  one first. Since round 21 Run study starts at once, as in the optical model (round 19's question
  is gone). The line beside it names the run the limit drops: before the run *If you run: drops
  Run 3 (run at 05:31 AM) · pin it to keep it*, while it computes *When this run finishes, Run 3
  (run at 05:31 AM) is dropped*, with **Pin Run 3**. Messages then adds *Run 3 (run at 05:31 AM)
  was dropped* to *Run 7 complete. …*, with **Keep Run 3, drop Run 4 (run at 05:40 AM) instead**
  under the optical rules (said again when the without-heater solves finish). Since round 22 (V4)
  Pin Run 3 says *Run 3 pinned. If you run: drops Run 4 (run at 05:40 AM) · pin it to keep it*,
  and a drop with every other earlier run pinned reads *… was dropped; every other earlier run is
  pinned, so no other run can be dropped instead*, as in the optical model. Without-heater solves
  are not runs and drop nothing.
- **Files.** **File › Save** writes the [project file](#project-files), every model of the tab.
  **File › Export › Model with runs (session file)…** writes this model with its runs, their names
  and pins and the without-heater results to one file, `<model-name>-session-YYYY-MM-DD-HHMM.json` (the model
  name lowercased, other characters as hyphens, at most 40 characters, else `multiphysics`),
  described in [Session files of multiphysics models](#session-files-of-multiphysics-models-version-8).
  When the tab also holds Optical waveguide runs, that message says they are not in this
  file: “The 2 Optical waveguide runs of this tab are not in this file; File › Save keeps them
  with this model in one project file.”
  **File › Open…** opens such a file, an optical session, or a model file alone (“Opened model
  file …: it holds the model but no runs.”). **File › Export › Model file…** writes the document
  alone, as a model file named after the model. The footer uses the optical
  words: “Not saved to a file · kept for recovery in this browser”, “heated-silicon-waveguide-session-….json · downloaded 10:15”, “Opened …”, “Recovered from this browser”;
  the title bar names the [project](#project-files). Another model card keeps this model in the
  project: its card then reads “In this project · N runs” and shows it again, runs and Undo
  included, and nothing is asked. A file that replaces the project asks first when runs are in no
  file (“Replace … ? Heated silicon waveguide (3 runs) has runs in no file. Save project first to
  keep them.”). A browser restore of this model over runs in no file asks “Leave this model? 3
  runs are only in this tab and in browser recovery. Save session first to keep them in a file.”,
  with **Cancel**, **Save session** and **Leave**. The graphics footer names the geometry's length unit
  (“Lengths in µm; …”). An
  opened file is read by the server first, so a duplicate key or text that is not JSON is
  refused by name; a saved file writes each number in its shortest form. A sweep is checked,
  and this view runs one point only: [the sweep page](studio_sweep.md) solves several.

Studio runs these documents through `/api/multiphysics/*` (validate, run, progress events,
stop, result), as an ordinary consumer of `simcase.multiphysics`; the n_eff it shows is the
engine's for the same document, exactly. CI drives this model in a real browser
(`tools/studio_browser/studio_multiphysics_browser.mjs`, and
`studio_multiphysics_session_browser.mjs` for its session files), and
`tests/simcase/test_studio_multiphysics.py` and `studio_workspace_multiphysics.cjs` check the
routes and the words. Limitations: of the physics of 2D regions, only heat transfer (`thermal.steady2d`) and
optical modes (`em.modes2d`) are edited here; the Same mesh transfer only; sweeps run on their [own page](studio_sweep.md); the
geometry form edits rectangles and the window, other shapes stay as written in the file. A model on a 3D
component is the next section.

### The 3D chain: electric conduction → heat → thermal stress

The same page runs a multiphysics document on one `3d` component whose physics are `electric.steady3d`,
`thermal.steady3d` and `mechanics.thermoelastic3d`: two or three of them, coupled on one mesh one way
([the same chain on a 3D component](multiphysics_document.md#the-same-chain-on-a-3d-component)), or with the temperature
going back into the electric conduction ([a loop](#a-3d-chain-with-a-loop), below). Open the shipped
[bar between two walls](../../../examples/simcase/multiphysics_joule_thermoelastic_bar3d.json) with
**File › Open…**, or press **Open the 3D chain template…** under **Model**. The template replaces the model of
the page, and asks first when that model has runs or edits. Run, the routes, the job and the engine call are
those of the 2D model. Studio solves nothing of its own: the result of a run is the result of `simcase run`
for the same document, array for array and bit for bit, and the numbers on the page are read from it. Three
numbers are derived from it and named as such: the magnitude of a vector (the norm of each stored row), the
centre of a tetrahedron (the mean of its four nodes), and the factor of the deformed shape.

**The model.** Graphics shows the body: the domain box, the layers of a stack, and the names of its boundaries
(`left`, `right`, `bottom`, `top`, `z0`, `z1` for a stack of layers). A geometry made of other features is not
drawn. Graphics then shows its domain box only, dashed, and says that the picture is the box and not the shape;
the box carries no boundary names there. The settings of each physics list the six sides of the box (`x0` to
`z1`) and the names written in the file, and say that the shape may not have every side of the box. The check
refuses a boundary the mesh does not have. A box with no feature and no background material holds no body and
is drawn the same way; a box with a background material and no feature is the body, with its six sides named.

| Node | What its settings edit |
|---|---|
| Geometry 1 | For a stack of layers: the domain, `z0`, and each layer's thickness and material. A 3D geometry made of other features is kept as written in the file. |
| Materials | Of a material in the document, the constants the model's types read: electrical conductivity, thermal conductivity, Young's modulus, Poisson ratio, linear expansion coefficient. The types of the chain do not read library properties: the check refuses a `physmat:` material, and the panel says to give the layer a material of the document. A value that is a list or a model is kept as written. |
| Mesh 1 | The element size. It also shows the largest chain the page runs, in tetrahedra and in surface triangles, and says that `simcase run` takes a larger model up to `mesh.element_count_limit`. |
| Electric conduction | For each boundary: insulated, or a fixed potential. |
| Heat transfer | For each boundary: insulated, a fixed temperature, or convection (coefficient and ambient temperature); the heat source density when no coupling gives it. `thermal.steady3d` has no heat-flux condition, and the panel says so. `radiation`, `natural_convection` and `enclosure_radiation` are kept as written in the file: the page neither edits nor removes them, and a boundary that has only one of them shows *As written in the file*. |
| Thermal stress | The stress-free temperature and, for each boundary, its support: free, fixed or roller. |

**Add physics…** lists the three types for a 3D model. When a physics has been added, Messages offers the
coupling that links it (**Add coupling…**), so a chain is built without writing the file by hand. A value the
check refuses is shown at its entry, as in the 2D model.

**Run and Stop.** The Study sequence shows each physics as it is solved. **Stop run** ends the run after the
physics being solved. The physics solved before the stop are kept and shown under **Results › Stopped run · not
complete**. That is not a run of the list and is not saved, and the next run takes its place. A stop asked while
the last physics is being solved leaves a complete run. A stop of the 2D model keeps nothing, as before.

**Results.** There is one page for each physics, and **Coupling check**.

- *Colour by* chooses the field: the potential, the current density and the Joule power density; the
  temperature and the heat flux; the displacement, the von Mises stress and the six stress components. A vector
  is offered as its stored components and as "magnitude of the stored components", the norm of each stored row.
- The picture is the outer surface of the mesh. A value per node is drawn at each surface node. A value per
  tetrahedron colours each surface triangle with the value of the tetrahedron behind it. The colours are drawn
  from 32-bit copies of the stored values. **Deformed shape** moves the surface by the stored displacement times
  one factor, which is shown beside it.
- The legend is the range on the surface, and says so. The table under the picture gives the smallest and the
  largest value of the whole body, each with its node or tetrahedron and its place in the geometry's unit. An
  extreme inside the body is marked "inside the body: the picture of the surface does not show it", and the
  legend then also gives the range of the whole body.
- The summary rows are numbers of the engine's summary, shown to seven digits. *What the engine assumed* lists
  its notes, such as a boundary left insulated. A warning of the run is shown above them, and in the settings of
  the physics while the model is still the one that ran.
- A run that has warnings says so on its first screen. A line under the run's title, on every page of the run
  (the Runs list and **Coupling check** too), says how many warnings the run has, with a button for each physics
  that has any and the count of its page: "Run 2 has 2 warnings · by physics: heat · 1 structure · 1". The
  button opens that physics at its warnings. The engine writes a warning of the document, such as a value
  outside its usual range, into the summary of every physics that reads the value. That is one warning of the
  run, counted on the page of each of those physics, so the counts by physics can add up to more than the run's.
  The Study sequence gives the count on the row of a physics, with the same button, until that row is marked
  "Out of date". While the model is still the one that ran, Messages lists each warning of the run once, with
  the physics that carry it, and leaves out a warning the check already lists. The words of the finished run
  give the counts ("It has 2 warnings (by physics: heat · 1, structure · 1)."). A stopped run has the line on
  its own page, and Messages lists its warnings too while the model is the one it solved. A run without
  warnings adds none of this.
- **Coupling check** shows what each coupling handed over. For Joule heat it is the total power, read from
  `balance.joule_power` of the electric summary and from `generated_heat_rate` of the heat summary. For the
  temperature it is its range on both sides. Each number is shown with every digit, with the physics and the
  summary key it was read from. Beside them are the engine's records: the largest difference between what was
  sent and what arrived, and the conservation residual.

An edit after a run marks the run. The Results line says "the model changed since this run; this result is
unchanged", and the Study sequence marks each physics whose inputs changed "Out of date".

**Files.** **File › Save** keeps a chain run in the session file of the model, in the versions described below
(no new version). A run with its maps stores the surface and, for each field, the values on it as base64
float32 with its two ranges in float64. A run without maps keeps the ranges, the summaries and the coupling
records. On reading, Studio checks that each map has one value for each surface node or triangle and that its
smallest and largest stored values are the ends of its range on the surface; otherwise it refuses the file in
words ("Run 1's heat temperature range does not equal the smallest and largest of its stored values."). The
released OpenPhysics 0.0.2 does not read a file with a chain run, and keeps what it had open. For a run with its
maps it says "Run 1's stored maps are not well formed: node_coordinates must be N × 2 finite numbers."; for a run
without maps, "Run 1's model does not pass today's check: physics.dc.type: "electric.steady3d" is not one of the
physics types this release reads: …". A file with the model and no run opens there as a model it does not run.

**What the page does not run.** It says so before anything is solved, with what to do. When the server has
refused to run a 3D model, Messages shows the refusal in the place of "No problems: the model passes the
check.", until the model is edited or a run is asked for. A run that cannot start because two others are
running is said in the notice only: it is no problem of the model.

- A chain type beside another type: "Studio runs a 3D multiphysics model whose physics are electric.steady3d,
  thermal.steady3d and mechanics.thermoelastic3d; this model also has …. Give every physics one of the three
  types, or remove the others, to run it here."
- More than 417,792 tetrahedra: "This model has … tetrahedra. Studio's multiphysics page runs a 3D chain of up
  to 417,792. Use a larger mesh.element_size, or run it with simcase run." A stack of layers is counted before
  anything is solved. Another geometry has only an estimate then: above the bound it is refused as one ("about
  … tetrahedra (an estimate)"); below it the mesh the first physics builds is counted, and a model above the
  bound is refused at that point, with nothing kept and the next physics not started. A model above the engine's
  own mesh limit (`mesh.element_count_limit`, 600,000 when the document gives none) is refused in the engine's
  words, which are right for `simcase run`, and the page adds its own bound: "Studio's multiphysics page runs a
  3D chain of up to 417,792 tetrahedra whatever mesh.element_count_limit is: raising it helps simcase run, not
  a run on this page." The addition is made when the limit that refused the mesh is above this page's bound: at
  Run, also when the first physics has built a mesh above the limit, and in the check for a geometry with a
  curved face, which the check already counts. A document whose own limit is at or below the bound gets the
  engine's words alone: with a higher limit the model may run here.
- A surface of more than 28,000 triangles: "The surface of this model's mesh has … triangles. Studio's
  multiphysics page draws a 3D chain of up to 28,000. Use a larger mesh.element_size, or run it with simcase
  run." The reply grows with the surface, about 132 bytes for each surface triangle, so a thin and wide body
  reaches this bound far below the bound in tetrahedra. It is known when the first physics has built the mesh,
  and nothing of the run is kept.
- What the engine refuses for a chain is shown at the entry it belongs to: a physics of 2D regions beside one of
  a 3D component, a transient type, another 3D type, a conductivity that follows the temperature without a link that
  gives it one, a sweep.
- One 3D physics alone is not a chain, and this page does not run it: "This workspace does not run
  electric.steady3d documents. Run it with simcase run." The [3D page](studio_3d.md) runs one `thermal.steady3d`
  or `mechanics.thermoelastic3d` physics; `electric.steady3d` alone runs with `simcase run` only.

**Sizes and times.** Four models through Studio's own routes, on one machine: 4 cores, one BLAS thread,
Chromium drawing in software. Three are the shipped bar at element sizes 1.25, 0.625 and 0.3 mm; the one of
50,316 nodes is the bar made 3.9 mm high at 0.36 mm. These are that machine's values.

| Model | Nodes | Tetrahedra | Run, three runs | Reply | Server memory, peak | First picture | Saved run |
|---|---:|---:|---|---:|---:|---:|---:|
| shipped, 1.25 mm | 1,405 | 6,144 | 0.45 to 0.66 s | 0.21 MB | 213 MiB | 0.11 s | 0.21 MB |
| 0.625 mm | 9,657 | 49,152 | 2.98 to 3.44 s | 0.76 MB | 520 MiB | 0.16 s | 0.76 MB |
| 3.9 mm high, 0.36 mm | 50,316 | 270,336 | 19.5 to 25.4 s (five runs) | 2.71 MB | 1,006 MiB | 0.30 s | 2.71 MB |
| 0.3 mm | 75,474 | 417,792 | 47.6 to 50.7 s | 3.02 MB | 1,139 MiB | 0.34 s | 3.02 MB |

The bound of 417,792 tetrahedra is the largest size tried whose slowest of three runs stayed under 60 s; it was
measured on that machine and is not a property of the model. The reply holds the surface, not the volume, so it
grows with the surface. When a run has ended the server keeps its reply and nothing of the engine's. It keeps
the replies of at most ten finished runs: when a run starts, all but the last eight are dropped, and two runs
can be going at a time. After ten runs in a row at 50,316 nodes its memory stayed near 400 MiB. The bound of
28,000 surface triangles keeps a reply under 4 MiB: a plate one layer thick with 27,192 surface triangles (39,843
tetrahedra) had a reply of 3.42 MiB. The tab keeps the maps of its runs within the budget described under
[Keeping heated runs](#keeping-heated-runs-values-and-maps); a run whose maps were let go shows its ranges and
numbers. **Recompute** solves the run's stored model again and brings the maps back when the numbers are the
stored ones: the two extremes of every field, the totals and ranges handed over, the summary numbers shown
except the imbalances and residuals (rounding noise), and the coupling records.

`tests/simcase/test_studio_multiphysics_chain3d.py` checks the routes against `simcase.run`,
`test_studio_multiphysics_chain3d_page.py` puts the server's reply through the page's modules and compares what
they show and draw with the engine's arrays, and `studio_multiphysics_chain3d.cjs` checks the page's modules and
the session reader. `tools/studio_browser/multiphysics_chain3d_browser.mjs` walks the page in Chromium at
1440 × 900 and 390 × 844, with the keyboard for part of the way: it compares the numbers and the colours on
screen with the reply, and saves and reopens a session. That walk is a local check; it does not run in CI.
Limits: the geometry form edits a stack of layers only; the picture shows the outer surface only, with no
cut through the body; the three types only, on one mesh.

#### A 3D chain with a loop

The page also runs a chain whose electrical conductivity follows the temperature
([the document](multiphysics_document.md#a-conductivity-that-follows-the-temperature)): `heat.temperature` goes back into
`dc.temperature`, and an iteration step of the Study solves the two in turn until the temperature settles. The
thermal stress is solved once, after it. The electric entry has a temperature input, and the page suggests linking
it, only where a material has such a conductivity; a chain of constant conductivities shows what it showed. The
result is the result of `simcase run`, as for the other chains. Without the Joule heat coupling, the temperature goes
one way into the conduction: the heat is solved first, and there is no iteration.

- **What it costs.** Every iteration solves the electric conduction and the heat once more, so a large model takes
  minutes. The bound in tetrahedra is the same, and a mesh above it is refused before the first iteration. The
  settings of the iteration step and of the mesh say so before the run.
- **While it runs**, the Study sequence shows the last iteration and its largest change: "Iteration 5 of up to 60 ·
  max |Δ| 2.16 K".
- **Stop run** is answered at once, and the run ends when the iteration being solved ends. An iteration that has
  not settled is not a result, and nothing of it is kept; if that iteration settles the loop, what is solved is kept. Stopped while the thermal stress is being solved, the run
  keeps the electric conduction and the heat, with the record of their loop.
- **Coupling check** has a row for the temperature that went back. Its two ranges can differ by up to the
  tolerance: what arrived is the array `evaluation_temperature`, the temperature the last electric solve used, and
  what was sent is what the heat then gave. Below the table are the number of iterations, the tolerance, the
  relaxation and the change at every iteration. The last change is not the error of the answer: close to the
  voltage where the steady states end, the answer can be several times that far from the steady state.
- **A loop that fails** keeps no result, and Messages gives the engine's words, those of `simcase run`. Under them are
  buttons to what this page can change: the relaxation, the iteration limit and the tolerance of the iteration step,
  and the initial temperature and the potentials of the electric conduction. The conductivity model and its
  `valid.temperature` are changed in the model file only.
- **Recompute** compares the iterations exactly and each change within 1e-9 K, the rounding of a temperature near
  300 K.

| Model (0.2 V, temperature coefficient 0.004 1/K) | Tetrahedra | First iteration | Each further one | Iterations | Whole run | Server memory, peak | Reply |
|---|---:|---:|---:|---:|---:|---:|---:|
| bar, 0.625 mm | 49,152 | 1.4 s | 0.9 s | 25 | 26 s | 485 MiB | 0.75 MiB |
| bar, 0.3 mm | 417,792 | 11.7 s | 10.3 s on average, 12.3 s at most | 25 | 297 s | 1,089 MiB | 2.99 MiB |

One run each, on a machine of 4 cores with one BLAS thread; a Stop at 417,792 tetrahedra ended the run after 9.5 s.
`tests/simcase/test_studio_multiphysics_feedback3d.py` checks the routes and the page's words against `simcase.run`, and
`tools/studio_browser/multiphysics_feedback3d_browser.mjs` walks the page in Chromium at both sizes, as a local check.
Limits: the page has no editor for a conductivity model, and it does not run a sweep: [the sweep page](studio_sweep.md) does.

### Session files of multiphysics models (version 8)

A multiphysics model is saved as a session file of **version 8**; optical sessions are still
written as version 7, byte for byte as before, so a file shared with an earlier Studio keeps
opening there. This section is the public statement of the format.

```json
{"format": "openphysics-studio-session", "version": 8, "application": "multiphysics",
 "document": {"openphysics": "0.3/multiphysics.1", "name": "Heated silicon waveguide", "...": "..."},
 "runs": [{"job": "mp-3f2a9c1d7e4b", "number": 1, "label": "Heater 10 mW", "pinned": true,
           "completedAt": "2026-11-22T10:15:03.120Z", "serverVersion": "0.0.2",
           "document": {"...": "the document this run solved"}, "events": [{"event": "physics_started", "physics": "heat1"}],
           "maps": "kept", "result": {"result": "multiphysics-run-v1", "...": "..."}, "digest": "sha256:9c1e…"}],
 "baselines": {"modes1": {"job": "mp-77a01b2c3d4e", "completedAt": "…", "document": {"...": "Modes 1 alone"},
                          "result": {"type": "em.modes2d", "effective_index": {"unit": "1", "values": [[2.443499265702046]]}, "...": "..."},
                          "digest": "sha256:41d0…"}},
 "selected": "mp-3f2a9c1d7e4b",
 "view": {"page": "Results", "selection": "results:modes1", "index_map": "change", "baseline_option": true}}
```

- `application` is required and `"multiphysics"` is its only value in version 8. `document` is
  the model as it is now (it may differ from every run), written as File › Export › Model file writes it.
- `runs` holds up to six runs in completion order (up to 20 in
  [version 15](#session-files-of-multiphysics-models-version-15)). `job` is the server's job identifier
  (`mp-` and 12 hex digits), `number` the “Run N” shown (the next run is numbered after the
  highest stored), `label` and `pinned` follow the optical rules (at most 80 characters, no
  control characters). `document` is the document the run solved; whether the model changed
  since is decided as on screen, by comparing it with the current model with sorted keys.
  `events` are the run's progress events (the Study dock rows). `result` is the reply of
  `/api/multiphysics/jobs/{job}/result` unchanged (`multiphysics-run-v1`; a one-physics `"0.3"`
  model run in this view keeps the reply of its kind, for example
  `em-modes2d-p1-node-centroid-v2`): the solve order, the per-physics results, the coupling
  records, each iteration step with its residuals, the shared mesh (`node_coordinates` in m,
  `triangles`, `regions`, `region_names`), the heat temperature per node (K), and for the
  optical modes `effective_index` and the per-triangle coupled `temperature` (K),
  `refractive_index.n`, `refractive_index.k` (null when lossless) and `index_change` (null
  when a material has no thermo-optic model). Mode fields are not in the reply and not in the
  file.
- `maps` is `"kept"` or `"not kept"`. A run whose maps are not kept has `counts`
  (`{"nodes": N, "triangles": M}`) and a `result` without `mesh` and without the per-node and
  per-triangle values; it keeps the solve order, the coupling records, the iteration steps
  with their residuals, `effective_index` and the heat range and summary. On screen it reads
  “Maps not kept in this file: n_eff, the coupling check and the iteration history are.” and
  the run list says “values only”.
- A run of a [3D chain](#the-3d-chain-electric-conduction--heat--thermal-stress) is the same record with the
  reply of a chain as its `result`. Its `mesh` is the outer surface of the mesh: `dimension` 3, `unit` `"m"`,
  `counts` (`nodes` and `tetrahedra` of the whole mesh, `surface_nodes`, `surface_triangles`), `positions`
  (base64 of little-endian float32, three for each surface node), `triangles` (three surface nodes each),
  `regions` and `region_names` (the region of the tetrahedron behind each triangle) and `boundaries` (`names`,
  and for each triangle the index of its name, or -1). Each physics has its `type`, the engine's `summary` and
  `fields`. A field has `name`, `component` (null, a stored component or `"magnitude"`), `unit`, `location`
  (`"node"` or `"element"`), `values` (base64 float32, one for each surface node or surface triangle),
  `surface` (`min` and `max`, the float64 range on the surface) and `volume` (`min` and `max`, each with the
  float64 `value`, its `index`, its `position` in m and `on_surface`). `handed_over` holds what Coupling check
  shows. A chain run whose maps are not kept has `counts` with `nodes`, `triangles` (the surface triangles) and
  `tetrahedra`, no `mesh` and no `values`. On reading, kept maps are checked: the counts, `positions` three
  finite numbers for each surface node, each triangle within the surface nodes with a region and a boundary,
  each field with one finite value for each surface node or triangle, its smallest and largest stored values
  the float32 of its range on the surface, and that range within its two extremes.
- `baselines` holds at most one without-heater result per optical physics: the uncoupled
  document solved and the modes part of its reply. Its tie to a run is decided from content on
  open (the run's document without couplings, loops and thermo-optic keys, compared with sorted
  keys), not by a stored key, and a baseline that belongs to no run in the file and not to the
  model refuses the file.
- `selected` is the run shown under Results (or null); `view` is the page (`Model`,
  `Connections` or `Results`), the selected tree item, the index map (`index` or `change`)
  and the “Also solve without heater” option. Undo history, a comparison, failed or stopped
  runs and the provider list are not stored.
- **Numbers.** Every number is JSON in its shortest round-trip form, as JavaScript's
  `JSON.stringify` writes it (ECMAScript Number::toString), except negative zero, written
  `-0.0` so that it reads back as negative zero. NaN and the infinities are never written and
  are refused when read. Integers stay integers. Every stored value comes back bit for bit.
- **Digest.** Each run and each baseline carries `"digest": "sha256:<hex>"`, the SHA-256 of
  the record without its `digest`, written as JSON with the keys of every object sorted and
  the same number rules. It detects a truncated, damaged or hand-edited file. It is not an
  authentication: whoever edits a file can recompute it, so opened results read
  “Loaded from file, not recomputed. Results match the file's checksum.”, and that sentence's
  title text says *The checksum detects a damaged or hand-edited file; it does not show who
  made the file: whoever edits a file can recompute it.*
  Recovered results read “Recovered from this browser, not recomputed.” An optical session
  file carries no digest; its opened results read “Loaded from file, not recomputed. Studio
  checks that the file is well formed, not who made it.”
- **Size.** A file is at most 16 MiB, checked before it is read, and each document in it at
  most 1 MiB. Save session writes every run with its maps when the file fits (six runs of the
  template mesh are about 2.5 MB). Since run retention the tab keeps maps within the 16.8 MB
  budget ([keeping heated runs](#keeping-heated-runs-values-and-maps)), so Save writes the tab as
  it is; only a tab that holds more than a file can (the selected run alone over the budget, or
  inputs grown by more than 16 KiB since the last arrival) still reaches the question. When it
  does not fit, it writes nothing and asks, naming the
  size: “Session is 22 MB; the limit is 16 MiB. Keep the maps of the selected and pinned runs
  only? …”; **Keep maps for selected and pinned runs** writes the others as `"maps": "not
  kept"`, **Cancel** writes nothing. When even the selected and pinned runs are over the limit,
  Save session refuses and names them (“Run 3 alone is 18 MB, over the 16 MiB session limit.
  Unpin it or keep it in a smaller-mesh model.”). Maps are never dropped without saying so.

**Opening.** Results are read from the file, not recomputed: the notice reads “Opened … Its
results were read from the file, not recomputed; input undo starts here.”, runs say “from file”
(or “recovered”), and opening never starts a run. Every check runs before anything in the tab is
replaced; a failure refuses the whole file with a message that names the check, and the model,
its runs and Undo stay as they were:

- the size and the JSON (a leading byte order mark is removed), at most six runs (20 in version
  15), unique job
  identifiers and run numbers, valid names, pins, times and server versions, `selected` a stored
  run, and the view one the workspace offers;
- each run's result against its document: the physics names and types, the solve order the
  server derives for the document, the couplings with the same `from`, `to` and `transfer` (and
  for Same mesh a matching mesh and a difference of 0), and the iteration steps of `study.loops`,
  each converged, with one residual fewer than its iterations and the last at most the tolerance;
- for kept maps: `node_coordinates` N × 2 and finite, `triangles` M × 3 with integers in [0, N),
  `regions` M integers naming a region, the node temperature N finite values, each per-triangle
  map M finite values, a finite `effective_index`, the heat range exactly the minimum and maximum
  of the stored temperatures, and the coupled temperature the mean of each triangle's three node
  temperatures within a relative 1e-12;
- the digest of every run and baseline (“Run 2 changed after it was saved (its check value does
  not match).”);
- the server's check of every run and baseline document with the rules of `simcase validate`
  (“Run 2's model does not pass today's check: …”), a document Studio runs, and the current model
  read as File › Open reads a model file (its problems open into Messages). Without the server the
  file is not opened.

A version above 17 is refused by name (“This session file is version 18, newer than this Studio
reads (versions 6–17). Open it in a newer Studio.”; versions 9 to 14 and 16 are
[optical sessions](#optical-session-files-version-9), version 15 a multiphysics session of more
than six runs, version 17 one with [compact maps](#session-files-of-multiphysics-models-version-17), and a version 8 layout under version 9 is refused by its first unknown key), as are another `application` (“This session
file holds a “…” model, which this Studio does not read.”), another result (“Run 2 was saved as
result “multiphysics-run-v2”, which this Studio does not read.”) and another document envelope
(the server reader's refusal, named in the run). A run of a one-physics steady heat model opens with
the results the heat routes give: `thermal.steady2d-result-v3`, `-v4` and `thermal.steady2d-regions-result-v2`,
and for a model with a nonempty `radiation` or `natural_convection` `thermal.steady2d-result-v5` and
`thermal.steady2d-regions-result-v3`; a run whose result does not match its model's keys is refused (“Run 1's
result “thermal.steady2d-regions-result-v3” does not match its model: the model gives no radiation or natural
convection.”). Session files of versions 6 and 7 open as
before; versions 1 to 5 keep their refusal. A Studio from before version 8 refuses a version 8
file or recovery record with “Unsupported session format or run count.” and keeps its workspace,
so multiphysics sessions need this Studio or a newer one.

**Browser recovery** keeps a multiphysics model in the same store as optical sessions, with the
same limits (one latest and three earlier sessions, each at most 16 MiB, written 0.7 s after a
change, the cross-tab conflict rule). It writes once the model has a run or was edited since it
was opened, as the text Save session would write (version 8, or 15 above six runs): since run
retention it holds the tab. Over 16 MiB (a tab that holds more than a file can) it keeps maps in
the order of run retention, the selected run's, then the pinned runs' and the others' newest
first, as many as fit, without a dialog (before H1, the selected and pinned runs' only), and the
indicator says “kept for recovery in
this browser without the maps of 2 runs · File › Save keeps them”; when even that is over the
limit it writes nothing new (“browser recovery unavailable: session over 16 MiB · File › Save keeps your work”) and the earlier
record stays. **Restore last session from this browser**, **Restore earlier session from this
browser · Heated silicon waveguide · 3 runs · Run 1, Run 2, Run 3 · time** (Workspace tools) and
a restore of a heated record from the Library's **Continue where you left off** run the same
checks as Open session. A restored record that was the same as the session file it was saved to, or opened
from, reads *Recovered from this browser · same as file …json*, as an optical one does. A
template just opened reads *New model · not saved* until its first edit, run or save. When the project
has a project file and holds another model too, the heated model's status bar speaks about the
model within the project, in the header's words, so the two never contradict each other (round
18; the header said *waveguide-AB · waveguide-AB.json · changed since opened* while the status bar
said *New model · not saved*): *Heated silicon waveguide · in project waveguide-AB.json · not saved
since it joined* while the file's model list does not hold it, else *… · in project
heater-study.json · saved 13:15* or *… · changed since saved 13:15*, with the header's browser
recovery words.

The module checks are in `tests/simcase/studio_workspace_multiphysics_session.cjs` (the optical
files of versions 6 and 7 written by the Studio before version 8, in
`tests/simcase/studio_session_fixtures/`, open and are written byte for byte as before),
`tests/simcase/test_studio_multiphysics_session.py` recomputes the digests with Python's
hashlib and its own writer, and the browser check saves, opens and saves again the template, a
0.12 µm mesh and a two-run session (the second file byte-identical, every array equal to the
server's reply as Float64), six runs of a 0.08 µm mesh against the 16.8 MB budget with
Recompute Run 1's maps, 20 runs and the 21st run's drop, the refusals and browser recovery.
Not in version 8: a session mixing optical and multiphysics runs, one
mesh shared between runs, adding runs from a file, and mode fields of coupled runs.

### Keeping heated runs: values and maps

Since slice H1 of run retention (design *Keeping more runs*, section 7) the heated model keeps
the **values** of up to 20 runs and their **maps** within the same budget as the optical model's
fields ([keeping runs](#keeping-runs-values-and-fields)): the 16 MiB session less 16 KiB kept for
the inputs, 16,760,832 bytes, said as 16.8 MB. The tab, File › Save, Export › Model with runs,
the project file's entry and browser recovery hold the same maps.

- **Values.** n_eff, the coupling check, the iteration history and the node and triangle
  counts. Every run keeps them. A run without its maps is about 20 kB in a file (the template
  and its finer meshes) and 14 kB for the heated slab example; 20 such runs are about 0.4 MB.
- **Maps.** The mesh, the heat temperature per node and the coupled input per triangle (the
  temperature, n, k and n − n₀): what the maps of the heat page and the modes page draw. A run
  without maps is written as `"maps": "not kept"` with its counts, the record of
  [version 8](#session-files-of-multiphysics-models-version-8).
- **When maps go.** Only when maps arrive: a new result, a recompute, File › Open, Open project
  or Restore, and **Keep Run N, drop … instead** bringing a run back. Selecting, pinning,
  unpinning, naming a run, the without-heater solves and Show Run N never let maps go.
- **The order.** The maps kept are those of the selected run, then of the run whose maps just
  arrived (a recompute, or a run brought back, when it is not the selected one), then of the
  pinned runs, newest first, then of the other runs, newest first, each while the session stays
  within the budget; maps that do not fit are skipped and the next older run is tried. The
  selected run keeps its maps even alone over the budget; Save then refuses as before (*Run 3
  alone is 18 MB, over the 16 MiB session limit. …*).
- **The words** are the optical ones with *maps* for *fields* and the heated run names. Beside
  **Run study**, from the newest run with maps of the same geometry, mesh, materials, physics and
  couplings: *If you run: Run 3 (run at 14:02) keeps its values, not its maps* with **Pin Run
  3**; with no such run *If you run: older runs' maps may not be kept (16.8 MB limit) · pin a run
  to keep its maps first* when the room left is less than the smallest map kept. While the run
  computes: *When this run finishes, Run 3 (run at 14:02) keeps its values, not its maps*. After
  the result: *Run 3 (run at 14:02) keeps its values; its maps were not kept (16.8 MB limit).*
  with **Recompute Run 3's maps** and, when another unpinned, unselected run has maps at least as
  large, **Keep Run 3's maps, not Run 4's (run at 14:05)** (*Run 3's maps are back; Run 4 (run at
  14:05) keeps its values, not its maps.*). A pinned run's maps: *Run 2 (pinned) keeps its
  values; its maps were not kept: the selected and pinned runs' maps are 17.4 MB, over the 16.8
  MB limit. Unpin a run to keep the newer maps first.* The tree reads *Runs · 9 of 20*, the run
  list *· values only*, and the note under the run list *Up to 20 runs are kept with their
  values. Maps are kept up to 16.8 MB. When a result or a recompute arrives, Studio keeps the
  selected run's maps first, then pinned runs', then the newest. Selecting a run does not bring
  its maps back; Recompute does. Pinned runs stay; when a 21st run arrives, the oldest unpinned
  run is replaced. File › Save keeps every run in one file.*
- **A run without its maps.** Results shows its n_eff table, the coupling check with the stored
  counts and range, and in place of the maps *Run 4's maps are not kept; its n_eff, coupling check
  and iteration history are kept. Maps are kept up to 16.8 MB. …* (a run read from a file
  without maps: *Maps not kept in this file: n_eff, the coupling check and the iteration history
  are.*) with **Recompute Run 4's maps** and, for a run computed in this tab, *· about 10 s*. *No
  need to run* for such a run reads *No need to run: Run 4 already has these values; its maps are
  not kept. Run study adds a copy with the same values* with **Show Run 4** and **Recompute Run
  4's maps**.
- **Recompute Run N's maps** sends the document the run solved to the same run requests. It is
  not a new run: it takes no number, enters no list and leaves the model, Undo, the selected run
  and the without-heater results as they are; the dock and the status read *Recomputing Run 4's
  maps · about 10 s*, and **Stop run** works (*Recompute of Run 4's maps stopped; Run 4 is
  unchanged.*). The node and triangle counts must be the same, and n_eff (real and imaginary) of
  every mode, each heat physics' temperature range, each coupling's max |received − sent| and
  conservation residual, and each iteration step's residuals must match to 1e-12 relative (1e-15
  absolute below 1e-3); the mesh check and the iteration counts exactly. On a match the maps are
  attached to the same run, which keeps its job, number, name, pin, time and stored values: *Run
  4's maps recomputed from its stored model; its values match.*, and the order above applies.
  Otherwise nothing changes: *Run 4's maps were not recomputed: Modes 1 mode 1 n_eff came out
  2.44565014, stored 2.44565013. Run 4 is unchanged; Run study makes a new run from the current
  model.* (with *(stored by Studio 0.9.3; this is 0.9.4)* when the versions differ); a document the
  server now refuses says *Run 4's maps cannot be recomputed:* and the server's words. The heated
  solves are bitwise reproducible single-threaded (measured: the template, its 4-mode and 0.12 µm
  variants and the slab example, each solved twice, gave the same maps to the bit).
- **Measured** (2026-11-25, `tools/studio_heated_retention.mjs`, single-threaded): maps per run as
  text are 0.37 MB for the template (1,726 nodes, 3,334 triangles; 2 or 4 modes), 1.49 MB at a
  0.12 µm mesh, 2.79 MB at 0.08 µm and 2.53 MB for the heated slab example. Of 20 results the
  budget keeps the maps of all 20 template runs (7.7 MB), 10 at 0.12 µm, 6 of the slab and 5 at
  0.08 µm, the newest. Compact (single-precision) maps are not part of H1. Since
  [compact maps](#compact-maps-single-precision) (2026-11-26) the tab keeps 20 at 0.12 µm, 17 of the
  slab and 15 at 0.08 µm (the template's 20 never convert).

The checks are `tests/simcase/studio_heated_retention.cjs` (HK2 to HK4, HK6 to HK9 and HK12 to
HK14: the formats, a seeded sequence of 2000 steps, the order, the words, recompute refusals and
recovery), `tests/simcase/studio_heated_retention_engine.cjs` with engine results (HK1 and HK5),
and the S5 and R21 stages of `tools/studio_browser/studio_multiphysics_session_browser.mjs` (HK10).

### Session files of multiphysics models (version 15)

Version 15 is [version 8](#session-files-of-multiphysics-models-version-8) with up to 20 runs: the
same top-level keys, the same run records (maps kept, or `"maps": "not kept"` with `counts`), the
same digest, number rules and checks. Version 8 holds at most six runs.

- **When it is written.** Only when the session has more than six runs. A session of six runs or
  fewer is written as version 8, byte for byte as before, so an earlier Studio still reads it. A
  version 15 file of six runs or fewer (edited by hand) is read, and written again as version 8.
- **Reading.** File › Open, Open project and Restore read up to 20 runs; a file of 21 runs, or a
  version 8 file of seven, is refused with *Unsupported session format or run count.* A version 15
  file whose `application` is not `"multiphysics"` is refused as in version 8 (*This session file
  holds a “optical” model, which this Studio does not read.*).
- **Earlier Studios.** A Studio that reads up to version 14 (main ddb09a1) refuses a version 15
  file by name before it counts the runs: *This session file is version 15, newer than this Studio
  reads (versions 6–14). Open it in a newer Studio.*, after *Heated silicon waveguide: * for a
  project file's entry, and does not take over a browser-recovery record that holds one. To share
  runs with such a Studio, save at most six of them. The project file stays version 1 (its
  multiphysics entry reads version 8 or 15); the optical sessions, documents, server replies and
  results are unchanged.

The checks are in `tests/simcase/studio_heated_retention.cjs` (HK2: the version 8 sessions of
main ddb09a1, `multiphysics-v8-ddb09a1.json`, written again byte for byte; HK3: the fixture
`multiphysics-v15-thirteen-runs.json` of runs 2 and 4 to 15; HK4: what main ddb09a1 reads,
`refusals-v15-ddb09a1.json`).

### Session files of multiphysics models (version 17)

Version 17 is [version 15](#session-files-of-multiphysics-models-version-15) whose runs may hold
compact maps (design "Session versions 16 and 17", section 3): the same top-level keys, 0 to 20 runs,
the same run records and digest, with `"maps": "compact"` beside `"kept"` and `"not kept"`. A run
with compact maps keeps the server's reply as a kept run does, every value unchanged (n_eff, the heat
range, the coupling check, the iteration history), with these arrays replaced by strings
(encoding `f32-offset-base64-v1`):

```json
"mesh": {
  "encoding": "f32-offset-base64-v1",
  "counts": {"nodes": 12606, "triangles": 24836},
  "node_coordinates": "<base64: nodes × 2 float64, little-endian, metres>",
  "field_units": {"node_coordinates": "m"},
  "triangles": "<base64: triangles × 3 uint32, little-endian>",
  "regions": "<base64: triangles × uint8>",
  "region_names": ["background", "core", "heater"]
},
"temperature": {"unit": "K", "location": "node", "values": "<base64: nodes × float32, T − range.min>"},
"coupled": {
  "temperature": {"unit": "K", "location": "element"},
  "refractive_index": {"location": "element", "n": "<base64: triangles × float32, n − n_base[region]>", "n_base": [1.444, 3.4757, 1.444], "k": null},
  "index_change": "<base64: triangles × float32>", "index_change_base": [0, 1.7e-05, 0]
}
```

- **Values.** Coordinates, triangles and regions are exact. A node temperature reads as `range.min`
  plus its float32 offset, and a triangle map (n, k when it is not null, index_change) as its
  region's base (float64: the value at the region's first triangle, 0 for a region without
  triangles) plus its float32 offset. One rounding of the offset to float32 is at most 2⁻²⁴ of the
  heat range (about 1 µK over 19 K) or of the region's spread (about 7·10⁻¹² for the core's n). The
  coupled temperature is not stored: it reads as the mean of each triangle's 3 decoded node
  temperatures, the rule version 8 checks to 1e-12. Plain float32 values would not do for the index
  map: the core's n spans about 5·10⁻⁶ around 3.48, where the float32 step is 2.4·10⁻⁷.
- **Size.** 4⌈16N/3⌉ + 4⌈12M/3⌉ + 4⌈M/3⌉ characters for the mesh, 4⌈4N/3⌉ per heat physics and
  4⌈4M/3⌉ per triangle map, about 26.7·N + 28.0·M bytes (N nodes, M triangles), with the keys and
  bases (under 0.2 KB) extra; a version 15 run's maps as text take about 2.7 times as much. No
  compression: the size follows from the counts, and every browser writes the same bytes.
- **When it is written.** Only when a run of the session holds compact maps (any run count);
  otherwise version 15 or 8, byte for byte. A compact record is written again from the strings it was
  read from, so a version 17 file read and written again is its own bytes. Maps that cannot be kept
  compact stay text in a version 17 file: more than 256 region names, an offset beyond float32 (an
  overflow, or a nonzero offset below 2⁻¹²⁶), or a coupled map without the node temperatures of its
  coupling's source.
- **Refusals,** each after *Run 2's stored maps are not well formed: * (the existing prefix), then
  every check of version 8 on the decoded maps: *the maps are encoded as "…", which this Studio does
  not read.*; *a compact mesh holds counts, encoding, field_units, node_coordinates, region_names,
  regions, triangles and nothing else.*; *its counts must be whole numbers of nodes and triangles, at
  least 1.*; *triangles holds 123 bytes; its counts give 120.*; *regions is not canonical base64.*;
  *heat1 node temperature holds a value that is not a finite number.*; *refractive_index.n_base must
  hold 2 finite numbers, one per region.*; *a compact coupled temperature holds no values (it is the
  mean of the node temperatures).*; *regions must hold 10 integers in 0–1.*; and in a file of version
  15 or earlier *compact maps are read from a version 17 session file only.* The heat range check of
  version 8 reads, for compact maps: the decoded minimum is `range.min` and the decoded maximum
  `range.min` plus the float32 of `range.max − range.min`.
- **Earlier Studios.** A Studio that reads up to version 15 (main c0dbc09) refuses a version 17 file
  by name: *This session file is version 17, newer than this Studio reads (versions 6–15). Open it in
  a newer Studio.*, after *Heated silicon waveguide: * for a project file's entry, and does not take
  over a browser-recovery record that holds one (`refusals-v17-c0dbc09.json`). The project file stays
  version 1 (its multiphysics entry reads version 8, 15 or 17); the recovery record stays version 1.

The checks are in `tests/simcase/studio_heated_compact_format.cjs` (HQ1 the encoding, HQ7 the round
trip of the fixture `multiphysics-v17-compact.json`, HQ8 the version 8 and 15 fixtures byte for byte,
HQ9 the refusals, HQ10 what main c0dbc09 reads, HQ11 maps that stay text) and, on engine results,
`tests/simcase/studio_heated_retention_engine.cjs` (HQ1 to HQ4; `node tools/studio_heated_retention.mjs
hq <dir> <out>`). Measured on 2026-11-26 (the template, 0.12 µm, 0.08 µm and the heated slab): node
temperatures within 9.53·10⁻⁷ K (at most 0.84 of the bound 2⁻²⁴·span + 2⁻⁵²·|T|), coupled
temperatures within 9.13·10⁻⁷ K, n and index_change within 7.27·10⁻¹²; the range kept exactly.

## Results and files

The notebook retains up to six successful runs, preserving pinned references. Select a mode to inspect
its field or compare two runs. Mode numbers are ranks by effective index; Compare matches modes between
two runs by field overlap.
Field colours use the vector magnitude normalized separately per mode;
they do not represent optical power or a common physical colour scale.

### Modes table

Results show one table per run, | Mode | n_eff | Polarization | Loss (dB/cm) | A_eff (µm²) | n_g |, in the optical
application, and the same table without n_g in a multiphysics model's Modes 1 page. “Modes are ranked by effective index.” (the optical
application adds “Compare matches them between runs by field overlap.”)
Every value is defined on the saved centroid field `unnormalized_electric_field`, so Studio, the
engine and older session files give the same number from the same samples:

- **Polarization** is the TE fraction `f_TE = Σ A_T |E_x|² / Σ A_T (|E_x|² + |E_y|²)` over every
  triangle of the window (the column help: “TE = share of |E_x|² in |E_x|² + |E_y|², x
  horizontal”), shown as a word and the TE percentage, e.g. *TE-like · 98.2 % TE*; a TM-like cell names its TM
  share first, *TM-like · 96.9 % TM (3.1 % TE)*, and a hybrid cell names both, *hybrid · 21.7 % TE /
  78.3 % TM*. Both shares come from the one fraction: TE is f_TE × 100 rounded to one decimal, and
  TM is 100 minus that rounded TE, so the two add to exactly 100.0 as shown. Studio's words
  are **TE-like** at f_TE ≥ 0.9, **TM-like** at f_TE ≤ 0.1, otherwise **hybrid**; the engine saves
  only the number (`te_polarization_fraction`, [result format](overview.md#mode-post-processing)).
- **Degenerate pairs**: two adjacent modes of one run whose Re n_eff differ by at most 1e-3 share one
  merged cell (shown only when both have a fraction), *pair (n_eff within 1e-3) · 50 % TE together*, the mean of their two fractions;
  its tooltip says each member's polarization is not defined (any rotation within the pair is a
  solution). The field view's mode picker names a member *pair*. The threshold is 1e-3 because the
  mesh splits a symmetric pair (a square core) by 1e-4 to 6e-4 at 40 to 10 nm, below the solver's
  n_eff error at those meshes. A mesh split above 1e-3, possible on very coarse meshes, is not
  flagged, and a member's polarization is then a rotation chosen by the mesh.
- **Modes at the window edge (round 17).** In a closed window a shape that touches the window edge
  meets the PEC walls there, so a mode that lives mostly in it (a substrate slab mode) has an
  n_eff that depends on the window, not only on the core. Studio computes, from the run's stored samples
  and its shapes (the engine and the files are unchanged), for each shape that touches the window
  edge, the share *f* of a mode's |E|² (Σ A_T |E_T|², all three components) over the triangles
  whose centroid lies in that shape (the later shape winning where shapes overlap, as the geometry
  contract layers them) and the share *g* over the triangles whose centroid lies within 300 nm of
  the window edges that shape touches. When *f* > 0.5 and *g* ≥ 0.01 for the shape with the largest
  *f*, a note row under the mode's row reads *Mode 1 is mostly in Substrate (99 % of |E|²), which
  touches the window edge; its n_eff depends on the closed window. Use Open boundary to leave that edge
  open.*, and Compare repeats it for that run (*A · Run 3: Mode 1 is …*),
  which also says why such a run matches none of an open run's modes. Since round 22 (V3), when
  Compare matches no mode and a run's mode 1 has that note, the empty-match line (*No mode of A
  matches a mode of B; the plots show mode 1 of each run, not matched.*) adds, for that run, *A · Run
  6: its modes are mostly in Substrate, which touches the window edge; the core mode was not found.*
  and a link **Open Run 6 in Results** that shows the run under Results with the inputs unchanged.
  With matched modes there is no such line. Since round 18 a row under the
  last such note on Results has **Use Open boundary** and **Set Modes to find to 4** (the run's Modes to
  find + 2, at most 8; *Find 4 modes* before C0): each sets that input with its usual message and
  runs nothing, and is left out when the current inputs already have it. Since C0 no text says that
  more modes reach the core mode: a closed window above a substrate has many substrate modes above
  the core mode (the strip over a substrate's core TE mode is mode 32 of a default closed run). The 0.01 bound on *g* is a
  heuristic chosen after measurement (engine fields, Linux): on the strip over a substrate (Core
  500 × 220 + Substrate 3000 × 700 nm) both modes have *f* 0.994 and *g* 0.72; on a rib drawn over
  a slab that spans the window, the rib mode has *f* 0.60 to 0.71 but *g* 1.4e-4 to 2.5e-3 and is
  not named, while the slab-like modes have *g* 0.087 and more; ribs etched only 20 nm (*g* 0.024 and
  0.046, n_eff moving by about 1e-3 when the window widens) are named. The template, with no shape
  at the window edge, never shows it. Open runs and runs without fields are not checked.
- **Loss (dB/cm)** comes from Im n_eff: dB/cm = 20 · log10(e) · k0 · Im(n_eff) / 100 with k0 = 2π / λ0 in
  1/m (exp(−iωt), Im n_eff > 0 is loss), the engine's `propagation_loss = (40π / ln 10) · Im n_eff
  / λ0` in dB/m divided by 100, shown to 4 significant digits (*37.49 dB/cm*). In a closed window
  the column counts material absorption (k) only, and its header's second line (*absorption only (closed window)*),
  the help of every cell and the note below the table say so: the help reads “Absorption (material k) only; leakage and
  radiation are not computed in a closed window”, the note “Absorption loss counts material
  absorption (k) only. Leakage and radiation are not computed in a closed window.” Where every
  Im n_eff is exactly 0 each row reads *0 dB/cm*, a lossless run rather than a computed
  zero, and the note reads “Absorption loss counts material absorption (k) only: all materials
  have k = 0 at this wavelength, so it is 0 dB/cm. Leakage and radiation are not computed in a
  closed window.” The optical application adds “For leakage, choose Open boundary in Physics ›
  Optical modes.” to the note of a closed run. A run with an
  [open boundary](#open-boundary-in-the-optical-workspace) has its own cells. A multiphysics result with an open boundary (PML) has an Im n_eff that includes
  leakage into the PML, so its header's second line reads *absorption + leakage into the PML*, with the help “Material absorption
  (k) and leakage into the PML of the open boundary” and the note “Loss includes material
  absorption (k) and leakage into the PML of the open boundary. Leakage depends on what lies
  outside the window: shapes touching an open edge continue through the PML.” Since round 24 (B6)
  every table names the column **Loss (dB/cm)**, in Results, in Compare and in
  the heated model; a closed window's column read **Absorption loss (dB/cm)** before. Compare shows
  the same value as *Loss A (dB/cm)* and *Loss B (dB/cm)* under *Loss (dB/cm)* with the same second
  line; when one side is closed and the other open the group has no second line, and the note under
  the table says what each side counts. There is no threshold: a nonzero Im n_eff,
  however small, is shown as it is. The engine returns a complex n_eff only for a material with
  k > 0 or a PML; a lossless problem gives a real n_eff, whose Im is exactly 0. The optical
  application's materials and the heated template are lossless, so they read 0 dB/cm; a
  multiphysics session or model file can hold a complex n_eff (a lossy material or a PML), whose
  loss is shown as a number. Loss is display only: the result and session formats are unchanged.
- **A_eff (µm²)** is the effective area `(Σ A_T |E|²)² / Σ A_T |E|⁴` over every triangle of the
  window with all three components, `|E|² = |E_x|² + |E_y|² + |E_z|²`, to 4 significant digits
  (column help: “Effective area (∫|E|²)²/∫|E|⁴ over the window, all three field components”;
  `effective_area`, [result format](overview.md#mode-post-processing)). It is the common
  mode-solver form, not the vectorial nonlinear area. A member of a degenerate pair shows its own
  value, and its tooltip says that value depends on the rotation within the pair. A scalar
  multiphysics result shows the engine's |φ|² area.
- **n_g** (optical application only) is the engine's group index to 4 decimals, from a run with
  **Also compute group index** on. The column help reads “n_g = n_eff − λ0 dn_eff/dλ0: central
  difference over λ0 ± 1 nm (3 solves), materials evaluated at each wavelength”. A cell reads
  **—** in two cases:
  - The run did not compute n_g. The help reads “Turn on Also compute group index in Study or Optical modes”,
    and the line above the modes table reads *n_g: Off · turn on in Study or Optical modes*; the
    header reads just *n_g* (Compare, when neither run computed n_g, has the same line above its
    table, so the n_g columns stay narrow).
  - The engine could not match that mode at a side wavelength (`null`, for example one member
    of a degenerate pair). In the tab that ran it, the help gives the engine's reason,
    *Not matched: vacuum_wavelength 1.549 um: …*. A session file does not keep the reasons, so
    after opening one the help reads “Not matched at λ0 ± 1 nm; the reason is not kept in
    session files”.
- The field view's mode picker reads *Mode 1 · TE-like · n_eff 2.44406001*.

Run details say where the fraction and the effective area came from: *computed by the engine from the saved field* for
a run computed in this tab, *computed by Studio from the saved field* for a run opened from a
session file (optical versions 6 and 7 store the samples, not the fraction; the files are
written exactly as before). Multiphysics runs take the engine's value; a version 8 run saved
before Studio kept it, or a scalar-formulation run, shows “—” (its tooltip says *Run again to
compute*, or that the scalar formulation has no polarization). The effective area follows the
same rule: optical runs of version 6 and 7 files show the value Studio computes from the saved
samples (Run details: *Effective area · computed by Studio from the saved field*), and a version
8 run saved before Studio kept it shows “—” with *Run again to compute*; no session version
changes and optical version 7 files are written byte for byte as before. Version 8 files now also read a
complex effective index `{re, im}`. The run-table CSV keeps its `candidate` column name.
An optical session of [version 9](#optical-session-files-version-9) keeps the engine's
`te_polarization_fraction` and `effective_area` with each run, so a run opened from it shows
*computed by the engine from the saved field*; a run whose fields that file did not keep shows
*saved in the session file; its fields were not kept*.

Save input JSON to keep the design, or save session JSON to include validated
results. Open restores these files; input-only files are limited to 64 KiB and
sessions to 16 MiB. CSV and PNG exports are available. These workspace
formats are separate from headless simcase JSON documents. After reload, explicitly choose Restore last session from this browser for the committed browser
snapshot, or Open session for a portable file. Pending writes are not a backup.

A download request does not confirm that the browser wrote a file to disk.
Check the browser download before relying on it as a portable backup. The input
and session indicators compare against the last save/open snapshot or download
request; an unchanged indicator does not certify download completion. Browser
recovery reports its own committed storage state separately.

Input files are version 7, or [version 8](#study-settings-in-input-files-version-8) when they
hold study settings. Version 7 is version 6 (the units and naming batch) plus the Joule heating
inputs (`model.joule`, lengths in mm, `units.joule_length`). A version 6 file is still read,
with the default Joule inputs; a project whose only interfaces are electric currents and
heat opens in the Joule heating application. They record the
core height, wavelength, core mesh size and shape list in nm and the heat plate in mm,
each with its unit, and a flux side of the heat plate as its inward heat flux (version 5
stored the outward flux). Input files of versions 1 to 5 are refused by version with a
message instead of being read under another meaning; enter their inputs again and save a
new file. Browser drafts and input recovery use new storage keys
(`openphysics.studio.workspace.v2`, `openphysics.studio.recovery.v2`), so a draft an earlier
Studio saved is not offered. Each result retains its captured inputs, including field
outlines, comparisons and CSV/PNG exports.

The run table CSV (`studio-runs.csv`) writes every quantity column as `name [unit]` with
its SI value: `core_width [m]` and `core_height [m]` (single-rectangle designs),
`vacuum_wavelength [m]`, `core_element_size [m]` and `effective_index [1]`; job, name, pin,
completion time, `core_material`, a `shapes` column describing every shape (in nm, as the
page shows it) and the candidate number carry no unit. `effective_index [1]` is Re n_eff. Two
columns follow `origin`, so every earlier column keeps its place: `effective_index_imag [1]`,
Im n_eff under exp(−iωt) (0 for a lossless run, whose n_eff is real), and `group_index [1]`, n_g
of a run with the group index (empty when the run has none or the mode has no value).

Optical session files are version 7, whose input is an input file of version 7 (a version 6
session is still read, its input as a version 6 input file; a multiphysics model is saved as
[version 8](#session-files-of-multiphysics-models-version-8); a session with a run that version 7
cannot hold is saved as [version 9](#optical-session-files-version-9)); version 6 was written since the units and naming batch: the workspace
builds a format 0.3 document (lengths as quantity strings such as `"1550 nm"`, materials
under their exact `physmat:` names) and each run record keeps the result's
`effective_index` (Re and Im under exp(−iωt)) and field samples with `node_coordinates` in
metres, and its input as an input file of version 6. Sessions of versions 1 to 5 hold
results under the earlier names and the document length unit; the workspace refuses them
by version with a message instead of reading them under another meaning. Enter the design
again, run it and save a new session.

The workspace checks `/api/workspace/capabilities/v8` before enabling Run. Contract
version 8 (the content of version 7 with runs of 1 to 8 modes: the settings drop the fixed
`mode_count: 2`, and `mode_count_range: [1, 8]` and `mode_count_default: 2` stand beside them;
version 7 is the content of version 6, for a workspace that saves input and session files of
version 7; version 6 is the content of version 5 for files of version 6 and the coded
`diagnostics` of a document check) and adapter
`optical-shapes-v8` (the document of `optical-shapes-v7` with the mode count asked for) declare the window in nm, at most eight
shapes and twelve polygon vertices, the shape types and the ten materials with their
`physmat:` names, the 1400–1700 nm wavelength and 20–60 nm core mesh ranges (quantity
strings), the fixed window and boundary settings, the mode count range,
`optical: true`, `coupled: false` and `simcase_version`. A workspace request (one that names
its `workspace_instance`) to `/api/validate` or `/api/run` whose `em.modes2d` physics asks
for another `mode_count` is refused with *Modes to find must be a whole number from 1 to 8
(got 9).*: 0, 9, 2.5, 2.0, `"2"` and `true` are refused; requests of the single-page Studio
are read under the document's own rules. A missing or incompatible
contract blocks execution; **Check connection** retries. Each submitted run
captures its shapes, wavelength, core mesh and the reported simcase package version and preserves them in session JSON.
The earlier capability endpoints (`/api/workspace/capabilities` and `/v2` to `/v7`) remain
available at the same paths and schema versions, `/v7` with its fixed two modes;
because every adapter now writes format 0.3 documents and reads the new result names, each
names its family's next adapter version (`optical-fixed-v2`, `optical-rectangle-v4` and `-v5`,
`optical-shapes-v6` and `-v7`), with its values as quantity strings.
This is not a complete engine dependency or Git provenance record.

### Study settings in input files (version 8)

Version 8 is version 7 with the optical study settings in `model`, after `model.joule`:
`modeCount` (Modes to find, a whole number from 1 to 8), written only when it is not 2, and
`groupIndex` (`true`), written only when **Also compute group index** is on. Inputs with
2 modes and the box off are written as version 7, byte for byte as before, so such a file still
opens in an earlier Studio, and opening a version 6 or 7 file never rewrites it. A version 8
file is read with both keys checked (a `modeCount` outside 1 to 8 or a `groupIndex` that is not
a boolean is refused); one whose values are the defaults reads as version 7 inputs. A Studio that
reads input files up to version 7 refuses a version 8 file with *Unsupported project format or
version.* A run keeps its inputs as version 7: its `settings.mode_count` and its group index hold
its study. A session with no runs takes its settings from its input alone (2 and off for a
version 7 input).

### The closed window's search in input files (version 10)

Version 10 is version 8 with `model.searchTarget`: the index of **Modes to return**, *Nearest to
n_eff*, in a closed window, a number with at most 3 decimals above 1.45 and below the design's largest
index. It is written only when Nearest to n_eff is chosen. With *Highest n_eff above 1.45* the file is
version 7 or 8, and with an open boundary version 9, byte for byte as before; those versions read
as before. Version 9 has the open boundary's own target, so it does not hold the closed window's,
and a version 10 file with `model.openBoundary` is refused, as is one without the index or with an index
that is no such number. A Studio before version 10 refuses the file with *Unsupported model file
format or version.* A session with such an input is written as version 11, or as the later version that
its runs need.

### Open boundary document (optical-shapes-v9)

`/api/workspace/capabilities/v9` is version 8 with adapter `optical-shapes-v9` and an
`open_boundary` block. The page checks version 8; since slice P2 it offers the choice
([open boundary in the optical workspace](#open-boundary-in-the-optical-workspace)). The
adapter's document builder (`opticalDocument` with `openBoundary: {edges, thickness, target}`)
can open any edge of the window:

- a perfectly matched layer (PML) of thickness *t* = 1 µm (1000 nm, the one value offered)
  lies **outside** the 3 × 2.4 µm window on each open edge: the domain grows by *t* there and
  the outer wall stays PEC. Closed edges stay PEC walls;
- a polygon edge along an open edge continues straight through the layer, and where two open
  edges meet at a shape's corner the corner square is filled too (a substrate that fills the
  bottom of the window reaches the outer wall). A circle meets an edge only at a point and is
  written as before;
- the PML settings are fixed: `pml_strength` 3, `pml_order` 2,
  `pml_minimum_physical_fraction` 0.5 and `pml_search_mode_count` 32;
- **Search near n_eff** (`target_effective_index`) is above 1.45 and below the largest
  index of the design. By default it is (n_max + n_SiO2) / 2 to two decimals, from the
  materials' indices at 1550 nm (2.46 for a silicon core);
- since slice T2 a second search of 16 candidates near t_low = (t + n_SiO2) / 2 to two decimals
  is added after the fixed settings: `"pml_additional_searches": [{"target_effective_index": 1.95,
  "pml_search_mode_count": 16}]` for t = 2.46 ([further searches](pml_modes.md#further-searches)).
  t_low is computed in thousandths, halves rounded up (2.20 → 1.82, sapphire 1.60 → 1.52, silicon
  nitride 1.72 → 1.58). Below t = 1.466 there is no second search: t_low would round to the 1.45
  floor (1.465 → 1.45), so such a run searches near t only;
- the group index is not computed with an open boundary.

With every edge closed, or without `openBoundary`, the document is the `optical-shapes-v8`
document byte for byte, and its results are those of that document. A workspace request whose
`em.modes2d` physics has any other `pml` (another thickness, unequal thicknesses or another fixed
value), a target of 1.45 or below, or a domain other than the window grown by the thickness on
exactly the open edges (in nm) is refused with *The open boundary of a workspace run has a PML of 1 µm on each open edge
with strength 3, order 2, physical fraction 0.5, a search of 32 candidates near the target and one
of 16 near (target + 1.444) / 2 to two decimals; a PML check has strength 6 and one search of 16.*
A run (strength 3) must carry exactly the second search of its target, as an exact decimal with
the integer count 16, from t = 1.466; below 1.466, and in a PML check, it carries none. A run
from t = 1.466 without a second search is the document of a page loaded before Studio was updated
to slice T2: it is refused with *This page was loaded before Studio was updated; reload the page
to run again.* No path of the page sends a stored document: a run, the PML check, the preflight
check, the mesh preview and a run made again from a run's inputs all build the document from
the inputs, and session, project and pending-job files keep no document. `/api/workspace/capabilities/v9`
lists `additional_search_count` 16 and `additional_search_target` "(target + n_SiO2) / 2, two
decimals". The PML results are candidates under the [PML mode rules](pml_modes.md).

Limits of the open boundary, from its validation:

- **Two search targets.** The candidates are the eigenvalues nearest **Search near n_eff** and,
  since slice T2, those nearest t_low = (t + n_SiO2) / 2; the PML's own modes crowd the region
  around each. A search near 2.46 alone misses the third mode of a strip over a silicon substrate
  near the cladding index (n ≈ 1.486 + 0.008i, about 2800 dB/cm); the search near 1.95 finds it
  (W1). With the two searches the modes are the eligible candidates of highest Re n_eff, listed by
  descending Re as in a closed run; a candidate that both searches find is kept once. Modes far
  from both targets can still be missed: move Search near n_eff to find them. Below t = 1.466
  there is one search (see above). The ranking relies on the minimum physical fraction 0.5 to
  keep PML-dominated candidates out, and a request for fewer modes than lie above a wanted lower-Re
  mode does not return it ([further searches](pml_modes.md#further-searches)).
- The engine validations of the open boundary (P1's V1 to V8, and P3's mode identity and group
  index) solve the single-search documents of P1 (`build(..., single=True)` in
  `tests/simcase/open_boundary_fixtures.py`): they validate the PML and the post-processing, not
  the selection. The Studio defaults, with both searches, are covered by W1, W4 and W6 and the
  Studio checks.
- **Why 1 µm and 32.** With the mesh held fixed, a 1.5 or 2 µm layer changes the loss by at
  most 0.02 % and n_eff by about 1e-8, so it adds no accuracy; it adds PML modes near the target,
  which pushed the TM-like mode of the strip over a substrate out of a search of 16. 32 keeps
  it at every thickness tested.
- **Mesh error at the default mesh.** The default mesh overestimates the strip-over-substrate
  loss by about 3 % (TE-like +2.8 %, TM-like +1.8 %, against the value extrapolated from 0.7, 0.5
  and 0.35 × the element lengths: 28.35 and 988.7 dB/cm). The leaky slab against its analytic
  pole is an independent check of the same size: +2.96 % (TE) and −1.41 % (TM) at the default
  mesh. As first registered, the convergence check (× 1, 0.7, 0.5) failed: the TE-like loss
  changes were 0.096 then 0.301 dB/cm, so it was registered again, after that result, at 0.7, 0.5
  and 0.35 ×. The values it was planned from (28.72 and 28.55 dB/cm at 0.7 and 0.5 ×) were
  reproduced neither with the refinement distance fixed nor with it scaled.
- **The PML settings are part of the search.** Changing the PML thickness, strength or order
  changes the spectrum of the PML's own modes and can make a fixed search miss modes: with a search
  of 32 near 2.46, the TM-like mode of the strip over a substrate is missing at strength 1.5. The
  page does not let these settings change.
- As first validated, the thickness check (V4: the window meshed again for each thickness,
  search of 16) failed four times: at 1.5 µm the TE-like loss moved by +1.28 % and n_eff by 8.7e-4
  (a remeshing difference: −0.31 % and 4.3e-4 at 0.7 × the element lengths), and the TM-like mode
  was missing at 2 µm and at strength 1.5 and 6. Registered again on one mesh with the search of
  32, it failed a fifth time: the TM-like mode was missing at strength 1.5. PML independence is
  now checked with a search that reaches every reference mode, and the shipped search separately
  for completeness.
- The filter check (V8) first asked that the analytic slab mode come back within 1e-3 of its pole,
  a tolerance chosen when the test was written, not registered. It failed for 1 to 4 modes: the
  returned TE mode is 4.76e-3 from the pole at the default mesh, the discretization error the slab
  convergence check measures (it gates n_eff within 1e-3 only at 1/4 of the element lengths). After
  that result the mode is identified as the one nearest the pole and must meet the slab check's
  default-mesh gate (loss within 3.5 %; it is +2.96 %). Its first rule for known misses also
  failed for the slab: it counted the slab's lateral harmonics that a search near 1.95 finds
  (Re 2.38 to 1.90, ranked 5th and beyond), modes outside the asked count. After that result a
  known miss is a physical mode of the two searches that ranks within the asked count and is not
  returned; the only one is the strip-over-substrate mode near 1.486 when 8 modes are asked.

### Closed-window search document (optical-shapes-v10)

`/api/workspace/capabilities/v10` is version 9 with adapter `optical-shapes-v10` and a
`closed_target` block (`default` *(n_max + n_SiO2) / 2 at 1550 nm, two decimals*, `bounds` *above
1.45 and below n_max*). The adapter's builder (`opticalDocument` with `searchTarget`) adds **Search
near n_eff** to a closed window: with every edge closed, `physics.em1` gets
`"target_effective_index": t` after its other keys, and the engine then returns the `mode_count`
eigenvalues nearest *t* (Re > 0, without the 1.45 threshold), listed by descending Re n_eff. No
engine change: `simcase.modes_document` already maps the key to the kernel's target. Without
`searchTarget` the document is the `optical-shapes-v8` (or, with an open edge, `-v9`) document byte
for byte; `tests/simcase/studio_closed_target.cjs` checks 24 closed documents (the template and the
strip over a substrate, 1, 2 and 8 modes, with and without the group index and with every edge
closed) against the ones main 13f07f4 wrote. With an open edge the open boundary keeps its own
target and `searchTarget` is not read.

A workspace request with a closed target names capabilities v10 in its query
(`workspace_capabilities=10`, beside `workspace_instance`). Each other closed target is refused
with its reason: a target that is not a number (*Search near n_eff must be a number (got "2.46").*),
one at or below 1.45 or at or above the design's largest index at 1550 nm (exact decimals; *Search
near n_eff in a closed window must lie above 1.45 and below 3.4777 (the design's largest index)
(got 1.45).*), one with `pml_additional_searches` (*A closed-window search has one target;
pml_additional_searches belongs to an open boundary.*) and one in a request without capabilities v10
(*Search near n_eff in a closed window needs workspace capabilities v10; reload the page.*). The same
documents without a target are taken as before.

Validation (`tests/simcase/test_studio_closed_target.py`, pre-registered; references measured on
main 13f07f4, Linux):

| Check | Case | Result |
|---|---|---|
| K2 | Strip over a substrate (Core 500 × 220 nm, Substrate 3000 × 700 nm), closed @2.46 | 1 mode: 2.43931663 (core confinement 0.912, TE 0.981); 2 modes: 2.48623178 (substrate) and 2.43931663. The default closed run's two modes are substrate modes (3.42534929, 3.39599656); the core TE mode is its mode 32. Re-registered after a CI result (2026-11-24, not blind): the targeted modes equal, within 1e-8, the matching modes of an untargeted closed run of 40 modes on the same mesh, and 2.43931663 and 2.48623178 are references within 2e-4, because the mesh differs between CPUs (below); as first registered (±1e-8 absolute) K2 failed with AVX2 dispatch, −1.93e-5 |
| K3 | Closed @2.46 against the open default (Compare's matching) | the core modes paired, overlap 0.988, Δn_eff −1.95e-3 |
| K4 | 220 nm Si film over the full width, @2.85, element lengths × 1, 2/3, 1/2, 1/3, against the 1D TE transfer matrix with PEC at ±1.2 µm, 2.84948947 | error −4.80e-3, −2.46e-3, −1.99e-3, −1.02e-3 (negative, shrinking; gate \|error\| ≤ 5e-3 at × 1) |
| K5 | The film over the substrate, against 2.84916936 | the film-like mode (confinement 0.94) is mode 2 of 2; its error is within 4.4e-4 of K4's at each level (gate 5e-4) |
| K6 | Template @2.46, 2 modes | the default closed run's n_eff within 5e-15 |
| K7 | Strip over a substrate @2.46, 4 modes, in a window 3, 4, 5 and 6 µm wide, a substrate 500 and 1000 nm thicker and a BOX of 800 and 300 nm | the core mode returned in 8 of 8, as mode 3, 3, 3, 4, 4, 3, 3, 4 |
| K8 | n_g, closed @2.46, 1 mode | 4.19234, against the open run's Re n_g 4.19152 (gate 2e-3) |
| K13 | Template @2.46, 4 modes | mode 4 is 1.39191472 (a reference within 2e-4; it equals the untargeted same-mesh value within 1e-8, re-registered with K2 after +3e-8 with AVX2 dispatch), below the cladding: Studio leaves it out ([search in the closed window](#search-near-n_eff-in-a-closed-window)) |

Limits of a closed search:

- **A fixed target reaches the core mode only when its n_eff lies among the substrate modes nearest
  the target.** A closed window over a silicon substrate has many substrate modes (lateral harmonics
  of the slab between the PEC walls) around the core mode. With 4 modes near 2.46 the core mode of
  the 500 × 220 nm strip is returned, but for other cores (measured after registration, not gated)
  it was returned in 3 of 8: 400, 450, 600 and 700 nm wide and 250 nm tall it was not (the 550 nm
  core mode, 2.511, is mode 31 of a closed run; the 450 nm one, 2.348, mode 34). Small changes
  (480 and 520 nm wide, 230 nm tall, 1500 and 1600 nm, core mesh 25 and 40 nm) kept it in 7 of 8; at
  210 nm tall it mixes with a substrate mode (confinement 0.37 and 0.46) and neither is the core
  mode. For other cores, set Search near n_eff to an estimate of the core's n_eff.
- **Closed and open values differ.** The closed window's PEC walls shift n_eff (−1.95e-3 for the
  strip over a substrate against the open default), and at the default mesh the discretization
  error is of the same size (K4: −4.8e-3). Refine the mesh before a close comparison.
- **The default mesh can differ slightly between computers.** meshine accepts refinement points
  largest circumradius first, and orders equal radii with NumPy's quicksort, whose order of ties
  depends on the CPU instructions NumPy uses (AVX-512 or AVX2). The same inputs can then give a
  mesh with a few nodes moved and n_eff that differs in the 1e-5 to 1e-4 place: K2's core mode is
  2.43931663 with AVX-512 and 2.43929738 with AVX2 dispatch (−1.93e-5); other tie orders moved it
  by up to 1.5e-4. Results on one computer are reproducible; compare values from different
  computers at this level only after refining the mesh.

### Search near n_eff in a closed window

Since slice C2 the page offers the [closed-window search](#closed-window-search-document-optical-shapes-v10).

- **Modes to return.** With *Closed window (PEC)* chosen, **Physics › Optical modes** has one choice,
  **Modes to return**: the radio **Highest n_eff above 1.45** (the default) and the radio **Nearest to
  n_eff** followed by the field **n_eff to search near** (3 decimals, the default (n_max + 1.444)/2
  to 0.01: 2.460 for silicon). Since round 22 (V1) the field is always enabled and typing an index in
  it selects Nearest to n_eff; until then a check box *Search near n_eff* enabled a separate field
  *Search near n_eff (closed window)*, which four of five testers tried first. The meanings are the
  box's: Highest is the box off, Nearest the box on, and the document, the capabilities and the
  session are unchanged. The help reads “Highest n_eff above 1.45: the modes of highest n_eff.
  Nearest to n_eff: the modes nearest the index in the field, listed by n_eff, highest first; modes
  at or below 1.45 are left out. Typing an index selects Nearest to n_eff. Closed and open values
  differ: refine the mesh before a close comparison.” Messages say *Modes to return: nearest to n_eff
  2.460 in the closed window. The next run returns the modes nearest it.* or *Modes to return:
  highest n_eff above 1.45. The next run returns the modes of highest n_eff.*, followed by *No need
  to run: Run N already has these results.* when a kept run has the new inputs. An index outside the
  design's range is refused with its message and the choice stays as it was. The index typed while
  Highest is chosen is kept in memory only. Highest stays the default when a shape touches the
  window edge. The choice is saved with the model ([version 10](#the-closed-windows-search-in-input-files-version-10)),
  and **Undo** and **Redo** cover it.
- **The shortcut.** Under a closed run's edge note the round-18 row has **Use Open boundary** and,
  since C2, **Set search near 2.46 · 4 modes** (*Search near 2.46 · 4 modes* until round 22, V5) in
  place of C0's *Set Modes to find to 4*: it selects Nearest to n_eff with the design's default
  target and sets Modes to find to 4, says *… Modes to find set to 4. Press Run study to compute.*
  and runs nothing; it is left out when the inputs already have both. When a kept run has these
  inputs, *No need to run: Run N already has these results.* replaces the last sentence. Four modes reach the core
  mode of the strip over a substrate in every registered variant
  ([K7](#closed-window-search-document-optical-shapes-v10)).
- **Before the run** (round 22, V2). In a closed window with Highest n_eff above 1.45, when a shape
  that touches the window edge has an index at least the highest index of the shapes that do not
  touch it, Physics › Optical modes (above Modes to return) says *Substrate touches the window
  edge and its index is as high as Core's: in a closed window its slab modes come first.* with the
  shape names, and the plan line beside Run study a row under the plan with the short form *Substrate
  touches the window edge: in a closed window its slab modes come first.* (round 23, E1; the full
  sentence is its title). The row is never cut: its words wrap, the buttons move to a line of their
  own when they do not fit beside them, and the box beside Run study grows to hold it (until round 23
  the row was cut to the box, and four of five testers needed the title or the panel to read it;
  checked at 1440 × 900 and 390 × 844). Both places offer **Set search near 2.46 · 4 modes** (the shortcut's target estimate,
  (n_max + 1.444)/2) and **Use Open boundary**; each sets its inputs and runs nothing. The
  shortcut's 4 modes are for the closed window's search (round 29, L1): when the shortcut was the last
  change of Modes to find and the outer boundary then turns to Open boundary, Modes to find goes back
  to the count it had before the shortcut, and Messages says so after the boundary's sentence: *Modes
  to find back to 2: 4 was for the closed window's search near 2.46.* Since round 35 (L4) the same
  reason stays under the **Modes to find** field in Physics › Optical modes, because the next notice
  replaces the Messages line: *Back to 2 with Open boundary: 4 was for the closed window's search near
  2.46.* It is kept until the next run starts, or Modes to find or the outer boundary changes again
  (typed, Undo, Redo, Use this run's inputs, a new model or file). The dialog's **Set search near 2.46
  · 4 modes and run** behaves the same: the closed run it makes keeps the shortcut's count in memory,
  so Open boundary after it sets 2 back with the sentence and the note. This is an edit of its own, so
  Undo gives back 4 with Open boundary still chosen. Nothing changes when Modes to find was changed by
  hand after the shortcut, was 4 already, or after Undo, Redo or new inputs; turning back to the
  closed window changes nothing either. The warning goes with Nearest to n_eff or Open boundary. While it is shown, **Run study** asks once before it
  runs (round 27, D2), in a dialog *Slab modes first*: *Substrate touches the window edge, so a
  closed-window run returns its slab modes first. Search near the core instead?* with **Set search
  near 2.46 · 4 modes and run** (the warning's shortcut, then the run), **Run as set** (the run as
  without the question: the same document, values and record) and **Cancel** (Escape too; nothing is
  run). Since round 28 (G3), when a run already has the shortcut's results (Nearest to n_eff 2.46,
  Modes to find 4 and the other current inputs: the rule of the panel button's *No need to run*), the
  first button reads **Set search near 2.46 · 4 modes · show Run 6**: it sets the shortcut's inputs,
  with the panel button's message, and shows Run 6 under Results without running a copy; Run as set
  and Cancel are unchanged. Focus starts on the first button. It asks again only after the geometry, the boundary or
  Modes to return changes (a change and back counts); otherwise Run study runs as set at once. It is a geometry and material check with no solve: a
  shape touches the edge when its bounds reach the window, the shape names are those of the
  highest-index edge shape and the highest-index shape away from it (the first of equal ones), and no
  warning is given when no shape, or every shape, touches the edge. The result-side edge note is
  unchanged, and the closed search stays Highest by default. Limitation: Studio compares its 1550 nm
  table (physmat); the ten materials keep the same order, with no ties, at every wavelength from 1400
  to 1700 nm (`tests/simcase/test_studio_round22.py`), so the decision is the same at the run's
  wavelength. Overlapping shapes are compared as drawn, not by what the later shape hides.
- **The run.** A run with Nearest to n_eff writes `target_effective_index` and names capabilities v10.
  Studio keeps only the modes with Re n_eff above 1.45 (decision A1): the line above the table always
  reads *Found k of M modes near n_eff 2.46, above n = 1.45.* (M: Modes to find), and a note under
  the table says *1 mode at or below n = 1.45 was left out.* when the engine returned some below
  (the template @2.46 with 4 modes: 2.44257822, 1.76989777, 1.49297336 listed, 1.39191472 left
  out). The modes keep the engine's order, by descending Re n_eff.
- **The core mode.** In a closed run with Search near n_eff where a shape touches the window edge, a
  mode whose |E|² share (the edge note's share) in one shape that does not touch the edge is above
  0.5 gets a note row: *Mode 2 is the core mode: 64 % of |E|² is in Core, which does not touch the
  window edge.* (the strip over a substrate @2.46 with 2 modes; with 4 modes it is mode 3). The
  share is Studio's unweighted |E|² share; the engine's energy fraction (confinement factor) of the
  same mode is 0.91.
- **Words.** The plan line beside Run study reads *Closed window · near n_eff 2.46 · 2 modes* (since
  round 28, G2, with Modes to find); the next-run
  inputs end *· search near 2.46*; the run list, the Compare pickers and headings and the status line
  tag the run *closed near 2.46* where an untargeted closed run reads *closed*.
- **Runs and files.** A run's settings keep the target: adapter `optical-shapes-v10`, with
  `search_target` after `mode_count`. A session (and a project file's workspace entry) is written
  as **version 11** only when such a run is kept or the inputs hold a target, otherwise as version 10, 9 or 7 byte for byte
  (checked against main 13f07f4); version 11 refuses a targeted run with a mode at or below 1.45, and
  a Studio that reads up to version 10 refuses it with *This session file is version 11, newer than
  this Studio reads (versions 6–10). Open it in a newer Studio.* The study signature includes the
  target, so a changed or removed target needs a run and only an equal one gives *No need to run*.
- **Saved with the model.** Until inputs version 10, Modes to return and the target were in no model
  file or browser draft, and Undo did not change them. A file written before then has no choice and
  opens at Highest. A reopened session's runs keep their targets: **Use this run's inputs** on a
  closed targeted run selects Nearest to n_eff with the run's target (*… Modes to return highest
  n_eff → nearest to 2.46 …*), so *No need to run* holds again. Its message ends *The next run uses
  them; Undo takes them back.*
- Checks: `tests/simcase/studio_closed_target_page.cjs` (K9, K10, K12, K13 and the pending job),
  `tests/simcase/test_studio_closed_target.py` (K12 on engine fields) and the workspace browser
  check's stage CW.

### Open boundary in the optical workspace

Since slice P2 the page offers the open boundary of
[optical-shapes-v9](#open-boundary-document-optical-shapes-v9). With it, a run's loss includes
leakage out of the window.

**The choice.**

- **Physics › Optical modes** has *Outer boundary: Closed window (PEC) / Open boundary (PML)*.
  Closed is the default. The help reads “Open boundary adds an absorbing layer (PML) outside the
  window, so light that leaves the window is lost. Loss then includes leakage. Shapes touching an
  open edge continue through the layer.” Since round 20 the *Optical adapter scope* note beside it
  names both boundaries, whichever is chosen: *3 × 2.4 µm window, closed (PEC edges) or with an open
  boundary (PML 1 µm outside the open edges, PEC on the closed ones)* (with a closed window it read
  *PEC outer edges* next to the Open boundary choice).
- The choice is a physics setting kept with each run, like Modes to find.
- With Open, every edge is open. **Geometry › Boundaries** lets each edge be closed again: an
  open edge reads *Optical left boundary · Open (PML)*, and a **Close this edge** switch closes or
  reopens it. A closed edge reads as before (PEC). With every edge closed, a run is a closed
  window.
- **Also compute group index** works with Open too (slice P3). The engine's n_g is then complex,
  and the n_g column shows Re n_g (see [mode identity](#mode-identity-with-an-open-boundary)).

**Parameters.**

- The PML is 1 µm thick, shown read-only as *PML 1 µm*; there is no thickness field.
- Strength 3, order 2 and a minimum physical fraction of 0.5 are fixed and listed under
  *Details*: *… · 32 candidates searched near n_eff, 16 near the second index*.
- **Search near n_eff** can be edited. Its default is (n_max + n_SiO2)/2 at 1550 nm rounded to
  0.01 (2.46 for silicon, shown *2.460*). Edits are kept to 3 decimals, and the value shown is
  the value sent. It must lie strictly between 1.45 and n_max.
- The second target is shown beside it as text, not editable, and follows the shown target:
  *Also searches near 1.95, for modes close to the silica index.* (2.20 → 1.82). The help reads
  “Studio searches for modes near this index and near a second index halfway to the silica index
  (1.95). Modes are listed by n_eff, highest first. The default is halfway between the core and
  silica indices: (n_core + 1.444)/2.” (round 18: where 2.46 comes from).
- Below 1.466 there is one search: no second target is shown, and the help keeps P2's words (a
  single target can miss modes far from it, notably near the cladding index) and ends with the same
  sentence on the default, *…: (n_core + 1.444)/2, rounded to 0.01.*

**Study and drawing.**

- Study shows *Open boundary · PML 1 µm · searches near 2.46 and 1.95* (*search near 1.465*
  below 1.466) and the option **Also check the PML (N more solves)**, off by default, with N =
  Modes to find. In the words of two searches a target is written to 3 decimals with one trailing
  zero dropped (2.46, 2.455, 2.50), and t_low to 2.
- The drawing shows a grey band labelled *PML 1 µm* outside each open edge. The band is drawn
  narrower than 1 µm so the window stays in view. The section line ends “… · open boundary
  (PML 1 µm) on N edges”.

**Results of an open run.**

- The table is titled *Modes (open boundary, PML 1 µm)*. Its loss column is **Loss (dB/cm)**,
  with the help “Material absorption (k) and leakage into the PML of the open boundary”.
- The loss uses the same formula (dB/cm = 20 · log10(e) · k0 · Im n_eff / 100), to 4
  significant digits (*29.15 dB/cm*). A number's help adds the measured mesh error: “At the
  default mesh this loss is about 3 % above the converged value (TE-like +2.8 %, TM-like +1.8 %
  on a strip over a substrate).”
- Below 0.01 dB/cm the cell reads **< 0.01 dB/cm**. This includes a negative Im n_eff and one
  the engine labels `numerically_unresolved`. The help reads “Below what this open boundary
  resolves for a 3 × 2.4 µm window (0.01 dB/cm). The mode does not leak measurably here.” A mode
  without Im n_eff reads “—”.
- A negative Im n_eff whose |loss| is 0.01 dB/cm or more reads **not resolved (|loss| < X dB/cm)**,
  X being |loss| rounded up to 2 significant digits (Im n_eff −2.67e-7 at 1550 nm, 0.094 dB/cm,
  reads *not resolved (|loss| < 0.095 dB/cm)*). The help reads “The solve gives a small negative Im
  n_eff within the PML's numerical noise; the loss is below about X dB/cm.” This changes P2's rule
  (V14), which wrote *< 0.01 dB/cm* for any negative Im; the engine may accept such modes as lossless
  within the PML's bound. A negative Im below 0.01 dB/cm keeps *< 0.01 dB/cm*.
- n_eff shows Re as a closed run does, with Im to 3 significant digits: *2.44126325 +
  8.28e-5i*.
- Polarization and A_eff are computed over the 3 × 2.4 µm physical window, with the PML
  excluded. n_g shows Re n_g. See [mode identity](#mode-identity-with-an-open-boundary).
- The note under the table adds “Leakage depends on what lies outside the window: shapes
  touching an open edge continue through the PML.” A closed run's note adds “For leakage, choose
  Open boundary in Physics › Optical modes.”
- The found line is always shown: *Found 2 of 2 modes near n_eff 2.46 and 1.95 (Studio's second
  search, halfway to the silica index). Move Search near n_eff to find other modes.* (round 27, D3: it
  names what the second target is; a result with no mode above 1.45 says *No mode above n = 1.45 was
  found near n_eff 2.46 and 1.95 (Studio's second search, …). …* in the same words). A run of one search (below 1.466, or a run of slice P2) reads as
  before: *Found 2 of 2 modes near n_eff 2.460. Move Search near n_eff (Physics › Optical modes) to
  find other modes.*
- Studio keeps the engine's modes with Re n_eff above 1.45.
- **Other candidates (n) — not shown as modes** lists every searched candidate that is not shown,
  with its n_eff, physical share and reason. The reasons read *Mostly in the PML (a PML mode)*,
  *Gains power (not a passive mode)*, *Not converged (residual above 1e-8)*, *Beyond the modes
  asked for* and *Below the silica index (cladding radiation)*. These rows have no field view.
- With two searches the table also has a **Search** column (*near 2.46*, *near 1.95*). A candidate
  of the second search that repeats one of the first (the engine's `duplicate_of`) is not listed;
  the title counts them: *Other candidates (41) — not shown as modes · 3 found by both searches*.
- The field view, its colour scale and the line profile use the physical window only. The
  engine normalizes an open run's field to its largest |E| there (`physical_max_centroid_magnitude`).

**PML check.**

- With the option on, Studio solves the run's document again once per mode found: PML strength 6,
  a search of 16 candidates and Search near n_eff at that mode's Re n_eff (to 6 decimals). The
  mesh is the same, node for node. The check searches once: the run's second search is left out,
  so the check documents are those of slice P2 byte for byte.
- The candidates of these solves are pooled. Each mode is paired with the nearest eligible
  candidate: one that passed the engine's filter (selected, or set aside only as beyond the
  count) and has Re > 1.45. A pair is accepted when |Δn_eff| ≤ 2e-3.
- A mode is PML-independent when |ΔRe| ≤ 5e-4 and the loss changes by at most
  max(2 %, 0.01 dB/cm).
- Below the display floor the check solve leaves a larger residue than the run's solve on tiny
  losses. When a mode's cell reads *< 0.01 dB/cm* and its check loss is below 0.05 dB/cm, the
  check gives no verdict. It says only that no leakage is resolved; it does not certify
  independence.
- The **PML check** column then reads one of:
  - *PML check: loss changes 0.016 %* (two significant digits below 0.1 %);
  - **Depends on the PML**: *loss changes 12 %* (or *Re n_eff changes 7.0e-4*), with the loss
    cell in italics and the help “This loss changes with the PML; it is not a converged leakage
    loss.”;
  - *PML check: no leakage resolved (both solves below 0.05 dB/cm)*, without italics;
  - *Not found in the check solve*, with the help “The check solve did not find this mode near
    the search value; this does not by itself mean the mode depends on the PML.”
- A mode below the floor whose check loss is 0.05 dB/cm or more keeps *Depends on the PML*: the
  floor moves with the PML.
- The engine's `stability: "not_checked"` stays true of each solve; the run records the check
  (`pml_check`). A check is stored when all its solves are in. Solves finished before a page
  reload are not kept: that check is incomplete and is not stored.
- **How the check was chosen.** A single check solve (strength 6, search 32 near the run's
  target) missed the TM-like mode of the template and of the leakage case. A search of 64 missed
  it too: the target, not the count, decides. Measured one thread, engine level, with the
  non-slow test suite running alongside (times relative):

  | Check | Template | Leakage case | Every mode found again |
  |---|---|---|---|
  | one solve, search 32 near the target | 2.8 s | 35.4 s | no (TM-like missed) |
  | one solve, search 64 | 5.2 s | 91.8 s | no |
  | one solve per mode at its Re, search 32 | 5.0 s | 64.5 s | yes |
  | one solve per mode at its Re, search 16 (shipped) | 2.6 s | 43.8 s | yes |

  The first solves took 3.5 s and 36.3 s.
- **A registered result that failed.** With the per-mode check, the template's TM-like mode was
  registered as PML-independent. It went from 0.00480 to 0.01706 dB/cm, so it read “Depends on
  the PML: loss changes 256 %”. The rule for losses below the floor was added after that result.
  It was confirmed, as registered before measuring, on the template core at 700 × 300 nm with 4
  modes: every mode is below the floor, with check losses of at most 0.00026 dB/cm.
- Results with the check on:
  - the template: both modes *no leakage resolved*;
  - the leakage case: TE-like 29.1528 → 29.1517 dB/cm (*loss changes 0.0038 %*), TM-like
    1005.96 → 1005.80 dB/cm (*0.016 %*), both PML-independent.

**Compare.**

- Each side's loss header follows its own run in its help (*Loss A (dB/cm)*: absorption only, *Loss B (dB/cm)*: with leakage); the group reads *Loss (dB/cm)* without a second line.
- When the two differ, a note reads “A counts material absorption only; B also counts leakage.
  Their difference is not a leakage loss.”
- With an open run, the line above the table names each run *(closed)* or *(open, PML 1 µm)*.
- Matching with an open run is on (slice P3). It compares the fields on the common grid over
  the intersection of the two runs' physical windows. Each matched row names its runs in the
  header, for example *A · Run 1 (closed)* and *B · Run 2 (open, PML 1 µm)*. In slice P2 it was
  off: the blind check V13 (closed against open, η ≥ 0.99) failed with η = 0.9903 for the TE-like
  mode and 0.9875 for the TM-like mode. See
  [mode identity](#mode-identity-with-an-open-boundary) for the diagnosis and the checks that
  replaced it.

**Files.**

- A model file chooses Open as inputs version 9: version 8 with `model.openBoundary {edges:
  {left, right, bottom, top}: "open" | "closed", target}`. `target` (Search near n_eff, 3
  decimals) is written only when it was edited.
- Without Open the file is version 7 or 8 byte for byte, as before. Studio 4b58fb7 (before
  slice P2) refuses an inputs file of version 9 with *Unsupported model file format or version.*
- A session is written as **version 10** when a run has an open boundary or the inputs choose
  Open (inputs version 9). Otherwise it is version 9 or 7, byte for byte as before (11 when the inputs
  hold a [closed window's search](#the-closed-windows-search-in-input-files-version-10)).
- Version 10 is version 9 plus runs of `optical-shapes-v9`. Their `settings` hold `adapter
  "optical-shapes-v9"`, `boundary "PML"` and `pml {"thickness": "1000 nm", "open_edges": [...],
  "target": "2.460"}`.
- Such a run also keeps `open_boundary`, the engine's candidate record of its search, and
  `pml_check {"pml_strength": 6, "paired": [{"re", "im"} or null per mode]}` when the check ran.
  The digest covers both.
- Slice T2 changes neither the settings nor the file version. A run of two searches keeps the
  engine's record `openphysics.pml-candidates/3`, whose `searches` must be exactly 32 near the
  run's target and 16 near its t_low; any other /3 record is refused as an invalid open boundary
  record. A run with a record /2 (one search: a run of slice P2, or a target below 1.466) reads with
  its words as before. A version 10 file written before slice T2 opens with the same values and
  words, and **Use this run's inputs** followed by a run builds the document of both searches.
  The study signature is unchanged, so such a run still reads as made with the current inputs.
- Its field implies the normalization above.
- **Fields on the physical window only.** An open run keeps the triangles that meet its physical
  window plus a thin margin of 1/150 of the window's longer side, so pictures at the window edge are
  unchanged; the PML beyond it is not kept. (The field view clips to the window with antialiasing, so
  a triangle just outside it tints the edge pixels it partly covers; the margin, 20 nm for the 3 × 2.4
  µm window, covers them whenever the plot spends at least 150 device pixels on that side, as Results
  and Compare always do.) The test is a separating-axis test on the stored coordinates in metres,
  bounds included; the triangles keep the engine's order, their nodes are renumbered in order of
  first use, and no coordinate or sample value changes. For the T16 run (a strip over a substrate,
  open on four edges) it keeps 12,253 of 40,658 triangles. Every triangle whose centroid lies in the window
  is among them, so the physical window, the TE fraction, the effective area, matching, the field
  view and the probe read the same values as with the full samples. The run file of **Export this
  run** holds the same samples and its message says so. A run read from a file (session, project,
  recovery or run file) is never cropped: a file written before this change keeps its full samples
  and is written again byte for byte. A run without valid `physical_bounds` keeps all its samples.
  Two copies of one job, one with full samples and one cropped, are the same result when their
  samples agree on the window. The file version stays 10 and no key is added.
- **Where each mode lies (round 25, A4).** An open run's modes table gets the closed window's note
  rows, with the same thresholds (a share above 0.5; for a shape touching the window edge, at least
  0.01 of |E|² within 300 nm of the edges it touches) and the same shape layering, measured over the
  physical window only: the triangles whose centroid lies in the 3 × 2.4 µm window, so the PML (kept
  in runs read from older files) counts in neither the share nor its total. The core mode reads
  *Mode 3 is the core mode: 64 % of |E|² in the window (PML excluded) is in Core, which does not
  touch the window edge.* A mode mostly in a shape that meets an open edge reads *Mode 2 is mostly in
  Substrate (93 % of |E|² in the window, PML excluded), which continues into the PML at the open
  window edge.*, and at a closed edge of the open run *…, which touches the closed bottom edge; its
  n_eff depends on that closed edge. Open it in Geometry › Boundaries to leave it open.* (*…
  bottom and left edges; … those closed edges. Open them …* for two or more). These words say only
  where the |E|² lies; whether the mode can leak is the [guided or leaky](#guided-or-leaky-open-boundary-modes)
  text that follows them. Compare's edge-note line and its no-match reason stay closed-window only.
- **Guided or leaky (open-mode notes).** Each mode of an open run gets one more sentence, after its
  region note in the same note or as a note of its own. See
  [Guided or leaky open-boundary modes](#guided-or-leaky-open-boundary-modes).
- Slice P3: a new open run also keeps the engine's `te_polarization_fraction` and
  `effective_area` (physical window). With the group index it keeps `group_index` as `{"re",
  "im"}` with `group_index_method`. A closed run's `group_index` stays a list. A run written by
  slice P2 has none of these keys. Studio computes its TE fraction and effective area from its
  stored field over the window that its `open_boundary.physical_bounds` gives, and saves the
  run as it was.
- A [project file](#project-files) holds such a session as its workspace entry: its reader takes
  optical sessions of version 6, 7, 9 and 10 (today 6, 7, 9 to 14 and 16).
- A version 9 session does not hold inputs of version 9. Studio 4b58fb7 refuses a version 10
  file with *This session file is version 10, newer than this Studio reads (versions 6–9). Open
  it in a newer Studio.* Multiphysics sessions stay version 8.

**Server.** A workspace request carries `pml_strength` 3 with a search of 32 (a run), or 6 with
a search of 16 (a check solve). Its target may be any value above 1.45, since a check solve aims
at a mode. Anything else is refused by name: “A PML check request (strength 6) searches 16
candidates, and a run (strength 3) searches 32.” or the open boundary's message.
`/api/workspace/capabilities/v9` lists `pml_check_strength` 6 and `pml_check_search_mode_count`
16. This changes P1's contract: P1 refused strength 6 and a search other than 32.

**Validation** (Linux, Python 3.12, Node 22, in the browser check
`tools/studio_browser/studio_workspace_browser.mjs`, stage OB):

- the template, all edges open: both loss cells *< 0.01 dB/cm*, as registered (the engine gives
  TE-like Im n_eff −5.1e-12, `numerically_unresolved`, and TM-like 1.36e-8, 0.0048 dB/cm); 30
  other candidates;
- the leakage case built in Geometry (a silicon substrate x −1500, y −1200, 3000 × 700 nm under
  the core, BOX 500 nm, all edges open): its document is P1's strip over a substrate byte for
  byte. In the Linux container it was measured in, it shows *2.44126325 + 8.28e-5i* / *29.15
  dB/cm* and *1.77279036 + 2.86e-3i* / *1006 dB/cm*, P1's values.
  - As first registered, the check asserted those strings on every platform. The registration
    wrongly assumed platform-independent values, and CI failed on them: ubuntu-24.04 showed TE
    Re 2.44128662 (ΔRe 2.3e-5); macos-15 showed TE “29.18 dB/cm” (+0.10 %) and Re 2.44113899.
  - Re-registered after that result: the screen strings must equal, exactly, those of
    `simcase.run` on the same document on the same machine, formatted by the page's formatter.
    The byte-for-byte document check stays.
  - Values in CI:

    | Platform | TE-like | TM-like |
    |---|---|---|
    | ubuntu-24.04 | 2.44128662 + 8.28e-5i, 29.15 dB/cm | 1.77280379 + 2.86e-3i, 1006 dB/cm |
    | windows-2022 | 2.44128662 + 8.28e-5i, 29.15 dB/cm | 1.77280379 + 2.86e-3i, 1006 dB/cm |
    | macos-15 | 2.44113899 + 8.29e-5i, 29.18 dB/cm | 1.77278771 + 2.86e-3i, 1006 dB/cm |

    The PML check verdicts are the same on every platform. The differences, 1e-4 in Re and 0.1 %
    in loss, are far inside the default mesh's error of about 3 %;
- Search near n_eff 1.600 with 4 modes on that case finds the mode near the cladding index,
  *1.48642654 + 7.92e-3i* / *2789 dB/cm*, as registered.

### Guided or leaky open-boundary modes

Each mode of an open-boundary run gets a sentence that says whether it can leak, from data the
run already stores: Re n_eff, the input shapes, the open edges and the wavelength. It needs no
field, so a run whose fields were made compact or dropped is classified the same. No session,
project or run record changes, and a closed run gets no such text (its page is unchanged).

**The rule.** Beyond an open edge the structure does not change along the edge's normal: the
shapes along that edge continue through the PML, so the layer holds the edge's material profile,
semi-infinite. A mode can carry power away through the edge exactly when Re n_eff lies below the
highest transverse cutoff index of that profile. Studio does not solve the profile; it reads two
bounds off the shapes, with the material indices at the run's wavelength (a frozen physmat table,
1400 to 1700 nm every 10 nm, linearly interpolated, within 1e-4 of physmat at every nanometre):

- n_hi(e), the largest index on the edge (the extruded profile, silica where no shape covers it,
  and any shape that touches the edge without continuing through the layer: a circle's chord, a
  polygon's vertex). The cutoff is at most n_hi(e).
- n_lo(e), the largest index of a material that fills a half-space beyond the edge (one material
  along the whole edge) or a quarter-space (the PML corner at an end of the edge whose other edge
  is also open: the polygon that lies along both edges there, else silica). The cutoff is at least
  n_lo(e); without either, n_lo(e) is −∞.

With x = Re n_eff and δ = 0.02, over the open edges:

| Category | Condition | Text |
|---|---|---|
| leaky into R | some n_lo(e) > x + δ (every such region R, highest index first) | *Mode 2 is a leaky mode: Re n_eff 1.773 is below the index of Substrate (3.478), which reaches the open window edge, so light can leak into Substrate. The loss shown is that leakage; it is part of this structure, not a fault of the solve.* |
| guided | every n_hi(e) < x − δ | *Mode 1 is guided: Re n_eff 2.443 is above the index of every material at the open window edges (the highest is the silica background, 1.444), so it cannot leak. The loss shown is numerical (mesh and PML), not leakage.* |
| no claim (layer) | neither, and a material above x + δ reaches an open edge only as a layer, between closed corners | *Mode 1: Re n_eff 2.441 is below the index of Substrate (3.478), which reaches the open left and right edges only as a layer. Whether light can leak into it depends on that layer's own modes, which Studio does not compute; Studio does not say whether this mode is guided or leaky.* |
| no claim (near) | otherwise: x within δ of an edge index | *Mode 3: Re n_eff 1.460 is within 0.02 of the index of the silica background (1.444) at the open window edge, closer than this solve resolves; Studio does not say whether it is guided or leaky.* |

|x − n| ≤ δ is always on the no-claim side. Re n_eff and the indices are shown to 3 decimals;
the decision uses the unrounded values. δ is 1.5 × the largest measured mesh error of Re n_eff
(1.3e-2 low at the coarsest core mesh, 60 nm; coarse meshes read low). The ten Studio materials
are lossless from 1400 to 1700 nm, so a guided mode's exact Im n_eff is 0 and a leaky mode's loss
is leakage.

**Placement.** When the mode has a [region note](#open-boundary-in-the-optical-workspace) (the
core mode, or a mode mostly in a shape touching the window edge), the sentence follows it in the
same note, its opening reworded: *Mode 1 is the core mode: 64 % of |E|² in the window (PML
excluded) is in Core, which does not touch the window edge. It is a leaky mode: Re n_eff 2.441 is
below …* (*It is guided: …*, *Re n_eff … is within …*). Otherwise it is a note row of its own
under the mode. The loss column, the PML check column, the found line, Compare and the region
words are unchanged; *leaky* beside *Depends on the PML* is consistent (the channel exists, the
loss value is not converged).

**Guard.** The text is checked against the loss with the engine's [gain bound](pml_modes.md#the-gain-bound)
b = max(1e-10, 1e-2 f_pml) max(1, |Re n_eff|), f_pml the stored `pml_l2_fraction` of the mode's
candidate. A guided mode with Im n_eff > b gets no text (the category and the loss disagree, and
saying nothing is better than saying something false). A leaky mode with Im n_eff ≤ b keeps its
first sentence and ends *This solve resolves no leakage loss.*

**What it does not say.** *Guided* does not say the loss shown is small: a near-cutoff guided
mode whose field reaches the PML can show PML noise (0.80 dB/cm measured, −0.65 dB/cm on the PML
check, on the strip over a substrate with only the top edge open). *Leaky* does not say the loss
is converged (mesh refinement and the PML check do) or that the coupling is strong: a channel can
carry little or, for a symmetry-protected bound state, no power. Neither says where the |E|² lies.
There is no radiation-mode or PML-mode category: the physical-fraction filter (0.5) already
removes PML-dominated candidates, and the stored fraction cannot separate a PML mode from a
physical pole; the PML check is the test of PML dependence.

**Limitations.**

- Bounds, not a 1D solve: a layer that reaches an open edge only sideways gets no claim even when
  the mode leaks (the strip over a substrate with the bottom edge closed leaks 2.80 dB/cm
  sideways through the substrate layer).
- Near cutoff: Studio lists modes above Re 1.45, and every listed mode up to Re 1.464 is within δ
  of silica, so in a run whose edges are all silica it gets *no claim (near)*.
- δ covers the measured mesh error with a factor of 1.5; that is a measurement, not a proof.
- The bound uses the largest index for both polarizations; it does not separate a TE-only or
  TM-only channel threshold (both lie below n_hi, so *guided* stays sound).
- Sapphire, lithium niobate and magnesium fluoride are solved as isotropic with the ordinary
  index, and the rule uses the same index: it agrees with the solve, not with the real crystal.
- A touching circle or vertex counts in n_hi though it does not continue through the layer, so it
  can only turn *guided* into *no claim*.
- An absorbing material would need other words and an absorption estimate in the guard; none of
  the ten absorbs in the band.

**Validation.** Pre-registered in the design draft (main 2318e5f) before the implementation;
measured on this branch, Linux:

| Gate | Case | Result |
|---|---|---|
| G1 | T16: the strip over a substrate, every edge open, the default targets (2.46 and 1.95), 4 modes | 2.44126325 + 8.28e-5i, 1.77279036 + 2.86e-3i, 1.48642654 + 7.92e-3i: leaky into Substrate, each Im n_eff above b (4.8e-6, 4.8e-5, 3.2e-4); the three strings exactly as registered, mode 1's after its core note (64 %): passed |
| G2 | The template, every edge open, 2 modes; and near 1.600 with 4 modes | 2.44290906, 1.76999578 and 1.49230387 guided, each within b: passed |
| G3 | The leaky slab, left and right closed, near 2.85 | 2.84472916 and 2.83267892 leaky into Substrate, above b: passed |
| G4 | The strip over a substrate, only the top edge open, single searches near 2.441, 1.773, 1.49 | 2.44081333, 1.77075412, 1.48502123 guided, within b (the last: Im 2.3e-6, b 1.2e-4): passed |
| G5 | The strip over a substrate, bottom edge closed, near 2.441 and 1.773 | 2.44110903 and 1.77061893 no claim (a layer, left and right), the registered string: passed. Both leak (7.96e-6 and 1.49e-4, above b), which the bounds cannot certify |
| G6 | G1 and G2 at core mesh 20 and 60 nm | the same categories; blind: T16's mode 3 at 60 nm, 1.48211701 + 8.22e-3i, leaky into Substrate: passed |
| G7 (blind) | G1 at 1400 and 1700 nm | 2.60967516 and 1.99870109 (1400 nm), 2.27114152 and 1.62593635 (1700 nm) leaky into Substrate: passed |
| G8 | Every mode of G1 to G5 | guided within b, leaky above b: passed |
| G9 | Every closed run of the session fixtures (98 records) | no category text; notes, maps and run records unchanged: passed |
| G10 | The unit cases (no solve) | passed |

G1 to G8 are slow tests, `tests/simcase/test_studio_mode_channel_gate.py` (G1–G5, G8) and
`test_studio_mode_channel_mesh.py` (G6, G7), run with the rest of the suite in CI; G9 and G10 are
`tests/simcase/studio_mode_channel_page.cjs` and `studio_mode_channel.cjs`. The workspace browser
check compares the T16 notes of its leakage case and of its 8-mode run, and the template's guided
note, with the page module's texts for the engine run of the same document on the same machine.
Re n_eff differs between platforms by about 1e-4; the gates compare categories, and strings to 3
decimals, from the same machine's solve.

### Mode identity with an open boundary

Slice P3 gives an open run the TE fraction, the effective area, the group index and matching in
Compare, all defined on its **physical window**. The physical window is the set of triangles whose
centroid lies inside the engine's `physical_bounds`, the 3 × 2.4 µm window without the PML. There
the saved centroid field is the physical E. For a closed run the physical window is the whole
window, so every closed formula and value is unchanged.

- **Polarization** (f_TE) uses the closed formula summed over the physical window. Its help
  reads “TE = share of |E_x|² in |E_x|² + |E_y|², x horizontal, over the 3 × 2.4 µm window, PML
  excluded”.
- **A_eff** is (Σ A_T |E|²)² / Σ A_T |E|⁴ over the same triangles. Its help reads “Effective area
  over the 3 × 2.4 µm window, PML excluded. For a strongly leaking mode it depends on the
  window.”
- The engine writes both values (`mode_postprocessing`, `integration_region: "physical_window"`).
  Studio uses the engine's values, and for a run saved by slice P2 computes the same numbers from
  the stored field. *Run details* name the source: “computed by the engine (or by Studio) from the
  saved field on the physical window (PML excluded)”.
- **n_g** is complex with an open boundary; the column shows Re n_g. Its help adds “With an open
  boundary n_eff and n_g are complex: Re n_g is shown; Im n_g …. At the default mesh n_g is
  about 5e-3 low in the slab check; the error comes from n_eff and shrinks when the core mesh is
  refined.” The PML check's solves leave the group index out.
- **Compare** matches an open run on the intersection of the two physical windows. An open
  sample is used only on a triangle of its physical window.

**Validation** (`tests/simcase/test_open_boundary_mode_identity.py` and, for V11,
`tests/simcase/test_open_boundary_group_index.py`; Linux, Python 3.12, one BLAS thread):

| Check | Case and criterion | Result |
|---|---|---|
| V9 | template open against closed, \|Δf_TE\| ≤ 1e-3 | 1.70e-4 (TE-like 0.98166 → 0.98149), 1.5e-5 (TM-like): passed |
| V9 | the V1 film (TE, PEC side walls) at × 1, ½, ¼: 1 − f_TE ≤ 1e-3 and decreasing; halvings blind | 5.70e-4, 2.76e-4, 1.08e-4: passed |
| V10 | template open against closed, relative ΔA_eff ≤ 1e-2 | 7.2e-4, 9.9e-5: passed |
| V12 | Studio's formula in Node against the engine's on the same samples, ≤ 1e-12 relative; blind | ≤ 3.4e-15 on the template (2,283 of 4,557 triangles in the window) and the strip over a substrate (11,591 of 40,658): passed. The window equals the solver's own physical mask |
| V13a | open template against the same mesh with PEC at the outer edge, η ≥ 0.9999 | 1 − 4e-14, 1 − 2e-11: passed |
| V13b | template closed against open at × 1, both modes paired with their own counterpart (η ≥ 0.8, margin ≥ 0.1) | 0.99033, 0.98754: passed |
| V13c | TE-like 1 − η(closed, open) decreasing at × 1, ½, ¼ | 9.67e-3, 3.15e-3, 9.44e-4: passed. TM-like (reported, not gated): 1.25e-2, 3.94e-3, 1.12e-3. Before the [gain bound](pml_modes.md#the-gain-bound) the open run did not return the mode at × ½ and × ¼ (see the limitations below) |
| V11a | dn_eff/dλ0 of the V1 film against refsol, ≤ 1e-3 relative at × 1, ½ and ¼ (decided after the result; first registered with “not growing”, which FAILED) | 5.61e-4, 7.29e-4, 7.29e-4: passed; the slope settles at a plateau (below) |
| V11b | Re and Im n_g errors against refsol decreasing at × 1, ½, ¼ | Re 5.24e-3, 2.81e-3, 1.50e-3; Im 2.69 %, 1.06 %, 0.40 %: passed |
| V11c | single-point n_g against the tracked sweep, ≤ 1e-12 relative | equal (relative difference 0): passed |

- **V11 as first registered failed.** The gates were |ΔRe n_g| ≤ 1e-3 and Im within 2 % at
  × 1, against refsol's central difference at 1549 and 1551 nm with physmat's dispersion,
  3.706654 − 2.688e-4i. They sat below the default mesh's own n_eff error, which V1 gates only
  at × ¼. V11a–c replaced them after that result.

  | Mesh | Re n_eff error | Re n_g error | Im n_g error |
  |---|---|---|---|
  | × 1 | 4.76e-3 | 5.24e-3 | 2.69 % |
  | × ½ | 2.18e-3 | 2.81e-3 | 1.06 % |
  | × ¼ | 0.87e-3 | 1.50e-3 | 0.40 % |

  The tracked sweep gives the same n_g. Almost all of the error is n_eff's.
- **The plateau of dn_eff/dλ0 (V11a).** The FEM slope settles about 7.3e-4 (relative) from
  refsol's, which is about 6e-4 in Re n_g, against 5.2e-3 at the default mesh. Cases tried at × ½
  (relative slope error):

  | Case | Slope error |
  |---|---|
  | shipped recipe, × ½ (× ¼) | 7.29e-4 (7.29e-4) |
  | PML strength 6 instead of 3 | 7.29e-4 |
  | PML 2 µm instead of 1 µm | 6.84e-4 |
  | constant n for Si and SiO2 in both models | 6.82e-4 |
  | a 2 nm step in both models | 7.29e-4 |
  | far size and element size halved again | 1.18e-3 |
  | refinement distance 2 µm | 1.15e-3 |

  The offset does not change with the PML strength, the dispersion, the difference step or the
  core mesh. It moves −6 % with a 2 µm PML. It grows above 1e-3 when the mesh away from the core
  is refined, while n_eff comes closer to refsol. **Cause not found.** The 1e-3 gate holds on the
  shipped mesh recipe, not on a refined cladding.
- **V13 as first registered** (slice P2, η ≥ 0.99, blind) failed with 0.9903 and 0.9875. The
  cause is the default mesh's discretization error, not the PML:
  - two different meshes of one closed design differ as much (× 1 against × ½: 0.9933 and
    0.9920);
  - the common grid moves η by at most 6e-4 (spacing 15 to 3.75 nm).

  V13a–c replaced the check after that result.
- **Limitations.**
  - Until the [gain bound](pml_modes.md#the-gain-bound), a lossless TM-like mode was dropped on
    refined open meshes: its tiny Im n_eff came out with the wrong sign and the engine rejected
    it as `negative_imaginary_index` (the template's TM-like mode at × ½ and × ¼). The bound
    returns it, labelled `negative_within_pml_bound`.
  - A bent guide and the scalar formulation get none of these values.
  - The effective area of a strongly leaking mode depends on the window.

### Optical session files (version 9)

A session in which every run has two real modes and its fields is written as version 7, byte
for byte as before. Version 9 is written once the session holds a run that version 7 cannot
hold: a run of 1 or of 3 to 8 modes, a complex effective index, a run without its fields, or a
view of mode 3 or higher, or an input of
[version 8](#study-settings-in-input-files-version-8). Opening a version 6 or 7 file never rewrites it: its runs read two
modes, with the TE fraction and effective area Studio computes from the saved samples, and the
session is written as version 7 again. A Studio before version 9 refuses a version 9 file with
*This session file is version 9, newer than this Studio reads (versions 6–8). Open it in a
newer Studio.* Multiphysics sessions stay version 8. Browser recovery keeps the same text, so
the same rules apply.

A version 9 file is one JSON object with exactly the keys `format`
(`"openphysics-studio-session"`), `version` (9), `application` (`"optical"`), `input` (an input
file of version 7), `runs` (at most six), `selected` (a run's `job` or null), `comparison` (two
`job`s or nulls) and `view` (all required; as in version 7, with `mode` 0 to 7 and below the selected run's
mode count). Its `input` may also be an input file of version 8 (study settings): a session
whose input is of version 8 is written as version 9 even when every run fits version 7, and a
version 6 or 7 session holding one is refused (*A version 7 session holds an input file of version
6 or 7.*, and likewise for version 6). A run read from a version 6 or 7 file whose indices are not
ranked above n = 1.45 can therefore not be saved while Modes to find is not 2 or the group index
option is on: the refusal names the run and says that the setting asks for version 9. Browser
recovery keeps working: it keeps that notebook as version 7 without the setting, and says so once
in the message line and in the recovery details (*Browser recovery kept this notebook without
Modes to find 3: …*). A Studio that reads input files up to version 7 refuses such a version 9 file with *Unsupported project
format or version.* Each run has these keys, in this order; any other key is refused by name:

| Key | Type | |
| --- | --- | --- |
| `job`, `completedAt`, `label`, `pinned`, `origin`, `serverVersion`, `input` | as in version 7 | required |
| `settings` | version 7's, with `adapter: "optical-shapes-v8"` and `mode_count` 1 to 8 | required |
| `effective_index` | k numbers, or `{"re": [k], "im": [k]}`; 1 ≤ k ≤ `mode_count`, ranked by Re n_eff, every Re above 1.45 | required |
| `field` | `{node_coordinates, triangles, real, imag}` of k modes (as in version 7, only these four are read; another key inside `field` is not refused, is covered by the digest and is not written again) | optional |
| `te_polarization_fraction` | k numbers in [0, 1] or null: the engine's (for a run written without `field`, the values it showed) | optional; required without `field` |
| `effective_area` | k numbers in m² above 0 or null: the engine's (for a run written without `field`, the values it showed) | optional; required without `field` |
| `group_index`, `group_index_method` | k numbers or null (null: a mode the engine did not match); a text of 1 to 64 characters, only with `group_index`, written as `central_difference <step> <tracker>`, such as `central_difference 1 nm electric-l2-assignment-v1` | optional: present for a run with Also compute group index |
| `digest` | `"sha256:<hex>"` | required |

The digest is the SHA-256 of the run without its digest, as sorted-key JSON with the number
rules of version 8 (negative zero written `-0.0`), so it covers every other key the run has; a
changed run is refused with *Run 1 changed after it was saved (its check value does not
match).* A mode count over 8 is refused with *Run 1 asks for 9 modes; this Studio reads 1 to
8.* Studio does not write what it would refuse: a run read from a version 6 or 7 file whose indices are not ranked above n = 1.45 can stay in a version 7 session, but a save that needs version 9 is refused naming it. Numbers are written as in version 8; a file Studio wrote from runs it read (whose origin is
then `imported`) is written again byte for byte. The digest detects a damaged or hand-edited
file; it is not an authentication.

Six runs of 8 modes on the template's mesh (2275 triangles) are about 9.4 MB, about 0.2 MB per
mode. An open run keeps its physical window only: the T16 run is 3.9 MB (13.4 MB with the PML), T16
with 3 modes and the group index 5.6 MB (19.0 MB). The measurement is
`tools/studio_open_field_size.mjs`. Measured on 2026-11-24 with the T18 strip over a silicon
substrate (core mesh 30 nm): a closed run with 2 modes is 2.10 MB, with 4 modes 3.78 MB, closed near
2.46 with 4 modes 3.75 MB, an open run with 2 modes 3.94 MB with or without n_g (the field is 99 % of
each; a run without its field is 3 to 21 kB), so the sixth run of T22 brought the session to 22 MB.
At [single precision](#compact-fields-single-precision) the same fields are 1.02, 1.74, 1.74 and
1.11 MB.
Since [run retention](#keeping-runs-values-and-fields) the optical model keeps its fields within one
budget, so a session never goes over the limit, Save asks nothing and browser recovery writes Save's
text. The question, the refusal and the recovery rules below still apply in the two cases where the
tab holds more than a file can (named in that section).

A session over the limit asks first, as a multiphysics session does: *Keep fields for selected and
pinned runs* writes the other runs without `field`, with their n_eff, TE fractions and effective
areas; Cancel writes nothing; when even the selected and pinned runs are over the limit, the save is
refused, naming the selected run and the pinned runs apart: *The selected run (Run 6) and the pinned
runs (Run 4, Run 5) are 46.2 MB with their fields, over the 16.8 MB session limit. Unpin some of
them.* (*Unpin it.* for one pinned run). Without a pinned run among them it says *The selected run
(Run 6) is 18.9 MB with its fields, over the 16.8 MB session limit. Select a different run before
saving, so this one is saved without its fields, or run it again with fewer modes.* The recovery error
says the same after *Recovery snapshot exceeds 16 MiB:*. When a result takes the session over the
limit its message adds *Session is now 18.9 MB, over the 16.8 MB limit, and File › Save will refuse:*
with the refusal and *Browser recovery is off.*; when the text grew past the limit with no field
arriving, the next result's line reads *Session is now 17.0 MB, over the 16.8 MB limit. Browser
recovery keeps every run's values; the field plots of Run 6 are not kept. File › Save will ask
whether to keep the field plots of the selected and pinned runs only (Runs 1, 2 and 9).* Round 24
(B3) gave these lines one unit, MB to one decimal (two decimals for a size just over 16.8 MB). When
the full text is over the limit, browser
recovery keeps, without asking, the fields of the selected and pinned runs, then (round 23) the
fields of the other runs newest first while the record stays within 16 MiB, and the header names the
runs left out: *… · kept for recovery in this browser without the fields of Run 1 and Run 2*. A
restore of a record that left fields out adds *Fields not kept for Run 1 and Run 2; their n_eff, TE
fractions and effective areas were.* to its message.

### Optical session files (version 12)

Since session version 12 (design *Stable run numbers and the project name after recovery*) an
optical run keeps its number in files and in browser recovery. Version 12 is
[version 9](#optical-session-files-version-9) with the open boundary of version 10 and the
closed-window search of version 11, plus one key per run: `number`, the run's number in the tab,
right after `job` and inside the run's `digest`. The top-level keys are those of version 9. Version
12 holds every run that versions 9 to 11 hold.

- **When it is written.** Exactly when some run's number is not its place in the list, for
  example after the limit dropped Run 1, or after runs were added from a file: Runs 2 to 7 are
  written as version 12. A session whose runs are numbered 1, 2, 3 … in list order is written as
  version 11, 10, 9 or 7, byte for byte as before. File › Save (a session file or a project file's
  optical entry) and browser recovery write the same text.
- **Reading.** File › Open, Open project and Restore keep the stored numbers, so the run list,
  the drop line and its **Pin Run N** button, the Compare pickers, *No need to run: Run N* and the
  recovery lists name the same runs as before. A file of version 6, 7 or 9 to 11 numbers its runs
  from 1 in file order, as before. There is no stored counter: the next run takes the largest
  number + 1 (after a file whose largest number is 8, the next run is Run 9), and the run with the
  largest number is never dropped (the limit keeps the new run; **Keep Run N, drop … instead** and
  Add runs from file drop only other runs). A run whose job comes back keeps its number and its
  place.
- **Checks.** Before the runs are read, each `number` must be present (*Run 3: missing number.*,
  by its place), a whole number of at least 1 within the safe-integer range (*Run 3: invalid run
  number.*), used once (*Two runs have the same number 7.*) and strictly increasing in list order
  (*Run 3 is numbered 5, not after Run 2's 7.*); there is no other upper bound. A number edited
  after the save fails the run's digest (*Run 2 changed after it was saved (its check value does
  not match).*). The run's own checks then name it by its stored number (*Run 6: invalid search
  target. …*). Versions 9 to 11 still refuse a `number` key (*Run 1: unknown key "number".*).
- **Earlier Studios.** A Studio that reads up to version 11 (main fc654fe) refuses a version 12
  file by name: *This session file is version 12, newer than this Studio reads (versions 6–11).
  Open it in a newer Studio.*, after *Optical waveguide: * for a project file's entry. It does not
  take over a browser-recovery record that holds one (it reads the record before it adopts it),
  so it never overwrites that record. The project file stays version 1; the optical documents,
  adapters, requests and results, the multiphysics session (version 8) and the run table CSV are
  unchanged.
- **No numbering sentence.** A session written before version 12 holds no run numbers; its runs
  are numbered by their place in the file. Studio writes an older version only when that
  numbering is exact. So no open or restore message speaks about numbering (round 19's *Runs are
  numbered from 1 in this tab; names and pins are kept.* is gone).
- **Add runs from file** numbers the added runs after the tab's largest number, in file order, and
  says so when a number changes: *Added Run 2 and Run 4 of design-b.json as Run 9 and Run 10.* A
  job already in the tab keeps the tab's number.

The checks are `tests/simcase/studio_session_numbers.cjs` (K1: every earlier optical fixture, the
multiphysics fixture and the project fixture read and written again byte for byte; K2: the version
12 fixture `optical-v12-numbers.json` of runs 3, 5, 6, 7, 8 and 9 and its refusals; K3 and K9: what
main fc654fe reads, `refusals-v12-fc654fe.json`), `tests/simcase/studio_session_numbers_page.cjs`
(K6: a seeded sequence of 2400 results, pins, swaps, imports, saves, opens and restores; K7: the
header lines; K10: no numbering sentence for a version 7, 11 or 12 file) and the K4/K5 stages of
`tools/studio_browser/studio_project_browser.mjs`.

### Keeping runs: values and fields

Since run retention (design *Keeping more runs*, round 24 B1) the optical model keeps the
**values** of up to 20 runs and their **fields** within one budget. The budget is shared by the tab,
File › Save, the project file's optical entry and browser recovery, so what the tab shows is what a
file or a restore brings back. Before, six runs were kept whole: a seventh dropped a run with its
values, and a tab over 16 MiB showed fields that Save asked about and recovery left out.

- **Values.** A run's values are n_eff (real and imaginary), the TE fractions, the effective areas,
  n_g and an open run's candidates. Every run keeps them. A run without its field is 3 to 21 kB in a
  file; 20 such runs are under 0.5 MB.
- **The budget.** It is the 16 MiB session less 16 KiB kept for your inputs: 16,760,832 bytes,
  said as 16.8 MB. The session text also holds the inputs, the comparison and the view, which change
  between results; the 16 KiB lets a tab filled to the budget stay within 16 MiB after such edits.
- **When fields go.** Only when a field arrives: a new result, a recomputed field, Add runs from
  file, File › Open or Restore, and **Keep Run N, drop … instead** bringing a run back. Selecting,
  pinning, unpinning, naming or comparing runs never lets a field go, so the tab may hold more
  fields than the order below would choose now, but never more than the budget.
- **The order.** When a field arrives, the fields kept are those of the selected run, then of the
  run whose field just arrived (a recompute, or a run brought back, when it is not the selected
  one), then of the pinned runs, newest first, then of the other runs, newest first (the largest
  run number first). Each is added while the session stays within the budget; a field that does not
  fit is skipped and the next older one tried. A pin keeps a run's values against the 20-run drop
  and puts its fields ahead of the unpinned runs', but does not guarantee them.
- **The words.** Before a run, when the newest run of the same geometry, boundary and Modes to find
  shows how large the new field will be, the line beside **Run study** names the runs that would keep
  their values only: *If you run: Run 3 (closed · 4 modes · 700 × 300 nm) keeps its values, not its
  fields* with **Pin Run 3** (two or more: *… and Run 5 (…) keep their values, not their fields*);
  with no such run it says *If you run: older runs' fields may not be kept (16.8 MB limit) · pin a
  run to keep its fields first* (round 25, A1; no Pin button, it names no run) when the room left in
  the 16.8 MB is less than the smallest field kept now, and otherwise nothing. Both lines count the
  sizes the result's arrival will apply: in a tab whose fields are still text, a result whose fields
  would not all fit as text makes every field compact first ([compact fields](#compact-fields-single-precision)),
  so the line names only the runs that would go even at single precision (round 26, C1). While the run computes: *When this run finishes, Run 3 (…) keeps
  its values, not its fields*. At 20 runs the line keeps the drop words above. After the result,
  Messages says *Run 3 (…) keeps its values; its fields were not kept (16.8 MB limit).* with
  **Recompute Run 3's fields** and, when another unpinned, unselected run has a field at least as
  large, **Keep Run 3's fields, not Run 4's (…)**, which answers *Run 3's fields are back; Run 4 (…)
  keeps its values, not its fields.* When a pinned run's fields go: *Run 2 (pinned) keeps its values;
  its fields were not kept: the selected and pinned runs' fields are 17.4 MB, over the 16.8 MB limit.
  Unpin a run to keep the newer fields first.* The run list marks such a run *· values only*; the
  tree reads *Runs · 9 of 20*; the note under the run list reads *Up to 20 runs are kept with their
  values. Fields are kept up to 16.8 MB. When a result or a recompute arrives, Studio keeps the
  selected run's fields first, then pinned runs', then the newest. Selecting a run does not bring
  its fields back; Recompute does. Pinned runs stay; when a 21st run arrives, the oldest unpinned
  run is replaced. …* (round 25, A1: fields move only when a field arrives). The header reads *… kept for recovery in this browser*: recovery
  holds the tab.
- **A run without its fields.** Results shows its modes table, its candidates and its inputs line,
  and in place of the field view *Run 4's fields are not kept; its n_eff, TE fractions and effective
  areas are kept. Fields are kept up to 16.8 MB. When a result or a recompute arrives, Studio keeps
  the selected run's fields first, then pinned runs', then the newest. Selecting a run does not
  bring its fields back; Recompute does.* (a run read from a file without fields: *Run 4's fields were not kept in the session
  file. …*) with **Recompute Run 4's fields** and, for a run computed in this tab, *· about 2 min*
  (its wall time; a run opened or restored has none). The field PNG export waits, titled *Recompute
  Run 4's fields first*; the run table CSV works. Compare shows the inputs that differ and the values
  table with the modes listed by number (*Modes of A and B listed by mode number, not matched by
  overlap*), and *Run 4's fields are not kept, so its modes are listed by number and not plotted.*
  with the button; the plots and Δn_eff by overlap come back once both runs have fields. *No need to
  run* for such a run reads *No need to run: Run 4 already has these values; its fields are not kept.
  Run study adds a copy with the same values.* with **Show Run 4** and **Recompute Run 4's fields**.
- **Recompute Run N's fields** sends the document the run was computed with, built from its stored
  inputs and settings as **Use this run's inputs** sets them (Modes to find, the group index with its
  step, the outer boundary, Search near n_eff), to the same validation and run requests. It is not a
  new run: it takes no number, enters no list and leaves the current inputs, Undo and the selected
  run as they are; the job panel reads *Recomputing Run 4's fields · about 2 min* and **Stop waiting**
  works as for a run. Every value the run stores is compared with the recomputed result, each to 1e-12
  relative (1e-15 absolute below 1e-3). On a match the field is attached to the same run, with its
  job, number, name, pin, time and origin: *Run 4's fields recomputed from its stored inputs; its
  values match.*, and the order above applies, since a field has arrived. Otherwise nothing changes:
  *Run 4's fields were not recomputed: mode 1 n_eff came out 2.439316630, stored 2.439316632. Run 4 is
  unchanged. Use this run's inputs and Run study to make a new run.* (with *(stored by Studio 0.9.3;
  this is 0.9.4)* after the values when the versions differ). A document the server now refuses says
  *Run 4's fields cannot be recomputed:* and the server's words. A recompute matches on the same build
  and the same thread setting: the solves are bitwise reproducible then (measured: single-threaded,
  and default threads against default threads). A run computed with a different number of threads
  may not match (an open run differed by up to 5e-11 between one thread and four); Studio then leaves
  it unchanged.
- **Where the tab holds more than a file.** Two cases, each reported by Save and recovery with the
  question, the refusal and the recovery rules of [version 9](#optical-session-files-version-9):
  the selected run alone over the budget (an 8-mode open run can come close), whose field the tab
  keeps while it is selected; and a session grown by more than the 16 KiB kept for the inputs since
  the last arrival. The inputs are bounded (8 optical shapes, 8 Joule shapes, 6 materials), so the
  second is rare; the next arrival chooses the fields within the budget again.
- **Measured** (2026-11-25, `tools/studio_run_retention.mjs`): 20 results of the T18 mix (closed 2
  modes, closed 4 modes, closed near 2.46, open with n_g; Run 2 pinned) keep 4 fields as text; the
  session is at most 16.6 MB after every result, and the 20 records without fields are 0.15 MB. With
  [compact fields](#compact-fields-single-precision) the same 20 results keep 11 fields (Runs 2 and
  11–20).

The checks are `tests/simcase/studio_run_retention_fields.cjs` (the order, the words, a seeded
sequence of 2000 steps for the numbers, the tab against the file and recovery, and the two cases
above), `tests/simcase/studio_run_retention_recompute.cjs`, the tool's `k1` and `k5` commands, and the
RT stage (run retention) of `tools/studio_browser/studio_workspace_browser.mjs`.

### Compact fields (single precision)

Since the design *Compact field encoding* (round 25 A1) a field can be kept at single precision, so
that more fields fit the [16.8 MB budget](#keeping-runs-values-and-fields).

- **Only when needed.** While every field of the tab fits as text, nothing changes: the files are
  written as before. At the first arrival whose fields would not all fit as text (a result, a
  recomputed field, Add runs from file, or **Keep Run N, drop … instead** bringing a run back), every
  field in the tab is kept at single precision, and the order of run retention applies with the
  smaller sizes. Messages says nothing of it (round 27, D1; rounds 25 and 26 wrote a sentence there):
  the note under the run list and the line under a compact run's field view say it where it applies.
  Files saved from then on are optical session version 14, which an earlier Studio refuses by name.
  From then on every field that arrives is kept the
  same way; the tab never converts back. File › Open and Restore keep a file's fields as the file
  holds them unless they would not all fit as text, so a file opened and saved again unchanged is its
  own bytes.
- **What changes.** The field samples are rounded to float32 (about 7 significant digits; at most
  2^-24 relative, about 6e-8). The node coordinates and triangles are kept exactly, so the window, the
  crop and the physical window are unchanged. n_eff, the TE fractions, the effective areas, n_g and an
  open run's candidates are the values the run showed before, stored with it. The field view, the
  probe, the profile, Compare and the PNG exports read the float32 samples, so a restore or an opened
  file shows exactly what the tab showed. Measured on the T18 results: TE fractions and areas
  computed from a compact field differ by at most 7e-9 relative, the normalized field view by 6e-8,
  and the probe's 6-digit text differs by one unit in its last digit for about 1 % of triangles.
- **Words.** Results, under the field view of a compact run: *Field at single precision (float32).
  The values above are the engine's.* Export this run: *… with the run's inputs and fields (fields at
  single precision) …*, a version 14 file. The note under the run list adds *When fields would not
  all fit, they are kept at single precision.* once the tab holds a compact field. The profile CSV
  keeps its header and columns; relative_amplitude [1] holds the float32 sample, normalized.
- **A field single precision cannot hold** (a sample beyond ±3.4e38, or a nonzero sample that would
  become 0 or a subnormal below 1.2e-38) stays as text. Engine fields are normalized to at most 1, so
  only a synthetic or edited file holds one.
- **Full precision.** Once the tab is compact it holds no float64 field. **Recompute Run N's fields**
  brings back a field that was let go, checks every value to 1e-12 and stores it at single precision
  like the others. For float64 samples, use **Use this run's inputs**, then Export solver JSON, and
  run the document with simcase.
- **Limitation.** For a run first opened from a version 6 or 7 file, the stored TE fractions and
  effective areas were computed by Studio from that file's field; after saving, Studio labels them as
  stored values. A run whose TE fractions or effective areas come out not a number (only a synthetic
  file holds one, such as the runs of the project fixture `project-v1.json`) leaves the tab without a
  field budget, as before compact fields: its fields stay as they are.
- **Sizes** (2026-11-25, T18 strip over a silicon substrate, core mesh 30 nm; text → single
  precision): closed, 2 modes 2.25 → 1.02 MB; closed, 4 modes 4.10 → 1.74 MB; closed near 2.46, 4
  modes 4.08 → 1.74 MB; open, 2 modes (with or without n_g) 3.92 → 1.11 MB (6,263 nodes, 12,253
  triangles). A compact field's size follows from its counts: 32·k·T + 4⌈16N/3⌉ + 4⌈12T/3⌉ characters
  and its keys (k modes, N nodes, T triangles). The conversion of a tab of six T18 fields (16.6 MB as
  text) took 112 ms in Node, and of a tab of 11 fields (13.6 MB as text) 68 ms in Chrome. In the
  browser the field view, the line profile and the field PNG of three closed T18 runs were the same
  before and after the conversion, but for 4 pixels by one colour level in one view of 31. Deflate was measured and is not used: 1.05× on open fields, up to 2.8×
  on the closed fields' imaginary parts (half of a closed field's samples are exact zeros).

The checks are `tests/simcase/studio_field_encoding_format.cjs` (the format, F1, F3, F4 and F10),
`tests/simcase/studio_field_encoding_tab.cjs` (F2: no conversion while the fields fit, the same texts as
main 499a0d3; F11: a seeded sequence of 2000 steps with the conversion; F6 and F8: what Studio computes
from a compact field), `tests/simcase/test_studio_field_encoding.py` (F5: the same strings as NumPy),
and `tools/studio_field_encoding.mjs` (`f9`, `f14`, `f16`, `sizes`).

### Compact maps (single precision)

Since the design *Session versions 16 and 17* (S3) a heated run's maps can be kept compact, as
[compact fields](#compact-fields-single-precision) are, so that more maps fit the 16.8 MB budget of
[the heated model's run retention](#session-files-of-multiphysics-models-version-15).

- **Only when needed.** While every map of the tab fits as text, nothing changes: the files are
  version 8 or 15, byte for byte. At the first arrival whose maps would not all fit as text (a result,
  a recompute, Open, Restore, **Keep Run N's maps** bringing maps back), every map in the tab is made
  compact in place, then the order of run retention applies with the smaller sizes; from then on
  every map that arrives is compact, and the tab never converts back. Open and Restore keep a file's
  maps as it holds them unless they would not all fit as text. Messages says nothing of it; the files
  from then on are [version 17](#session-files-of-multiphysics-models-version-17).
- **What changes.** Node temperatures and the index maps read back as float32 offsets from float64
  bases: within 2⁻²⁴ of the heat range or of the region's spread (measured: under 1 µK and 7.3·10⁻¹²).
  The coupled temperature drawn is the mean of each triangle's 3 decoded node temperatures. n_eff, the
  heat range (*Minimum T*, *Maximum T*), the coupling check and the iteration history are the
  server's values, unchanged. On the four measured models the map legends and accessible names are the
  same, no colour of the heat, n and Δn maps changes, and on the core temperature map, which spans only
  0.03 K, 0.27 to 2.3 % of the core's triangles change by one colour level of 255.
- **Words.** Under the maps of a run whose maps are compact: *Maps at single precision (float32). The
  values above are the engine's.* The note under the run list adds *When maps would not all fit, they
  are kept at single precision.* once the tab holds compact maps. *If you run: …* counts the compact
  sizes the next arrival will use.
- **Maps that stay text:** more than 256 region names, a value beyond float32 after its offset, or a
  coupled map without the node temperatures of its coupling's source.
- **Measured** (2026-11-26, `node tools/studio_heated_retention.mjs hq6`, 20 results of each model):
  maps per run compact 0.14 MB for the template (text 0.37 MB), 0.56 MB at 0.12 µm (1.49 MB), 1.03 MB
  at 0.08 µm (2.79 MB) and 0.95 MB for the slab (2.53 MB); the budget keeps 20 template runs (no
  conversion), 20 at 0.12 µm (converted at result 12), 15 at 0.08 µm (at 6) and 17 of the slab (at 7).
  20 of 20 for the finer meshes would take runs that share one stored mesh (coordinates and triangles
  are two thirds of a compact run), which is not part of this design.

The checks are `tests/simcase/studio_heated_compact_tab.cjs` (the tab rule, the maps that stay text,
the estimate, the words, a seeded sequence of 600 steps) and, on engine results,
`tests/simcase/studio_heated_retention_engine.cjs` (HQ5 the Results page, HQ6 the counts; `hq5` and
`hq6` of `tools/studio_heated_retention.mjs`).

### Optical session files (version 13)

Version 13 is [version 12](#optical-session-files-version-12) with up to 20 runs: the same run
records (`number` after `job`, the same keys, the same digest) and top-level keys. Versions 6 to 12
hold at most six runs.

- **When it is written.** Only when the session has more than six runs. A session of six runs or
  fewer is written as version 12, 11, 10, 9 or 7, byte for byte as before, so an earlier Studio still
  reads it. A version 13 file of six runs or fewer (edited by hand) is read.
- **Reading.** File › Open, Open project, Restore and Add runs from file read up to 20 runs; a file
  of 21 runs, or a version 12 file of seven, is refused with *Unsupported session format or run
  count.* The number checks are those of version 12.
- **Earlier Studios.** A Studio that reads up to version 12 (main 3f16709) refuses a version 13 file
  by name before it counts the runs: *This session file is version 13, newer than this Studio reads
  (versions 6–12). Open it in a newer Studio.*, after *Optical waveguide: * for a project file's
  entry, and does not take over a browser-recovery record that holds one. To share runs with such a
  Studio, export at most six of them (Export this run, or a session of six). The project file stays
  version 1; the optical documents, adapters, results, the multiphysics session (version 8) and the
  run table CSV are unchanged.

The checks are `tests/simcase/studio_run_retention_format.cjs` (K2: every earlier fixture written
again byte for byte; K3: the fixture `optical-v13-nine-runs.json` of runs 2 and 4 to 11; K4: what main
3f16709 reads, `refusals-v13-3f16709.json`).

### Optical session files (version 14)

Version 14 is [version 13](#optical-session-files-version-13) whose runs may hold a compact field
([compact fields](#compact-fields-single-precision)): the same top-level keys, 0 to 20 runs, the run
records of version 13 and the same digest. A field is either version 13's nested numbers or a compact
field, with these keys in this order and no other:

```json
"field": {
  "encoding": "f32-base64-v1",
  "counts": {"modes": 2, "nodes": 6263, "triangles": 12253},
  "node_coordinates": "<base64: nodes × 2 float64, little-endian, metres>",
  "triangles": "<base64: triangles × 3 uint32, little-endian>",
  "real": "<base64: modes × triangles × 3 float32, little-endian>",
  "imag": "<base64: the same for the imaginary parts>"
}
```

- **Layout.** Each array is today's nesting flattened: mode, then triangle, then x, y, z; node, then
  x, y; triangle, then its three indices. Base64 is RFC 4648's standard alphabet, padded, without line
  breaks. NumPy's `astype('<f4')`, `'<f8'` and `'<u4'` with the standard library's base64 write the
  same strings.
- **Stored values.** A run with a compact field also stores its TE fractions and effective areas.
- **When it is written.** Only when a run is kept with a compact field; otherwise version 13, 12, 11,
  10, 9 or 7, byte for byte. A version 14 file without a compact field is read. A compact field is
  written again from the strings it was read from, so a version 14 file read and written again is its
  own bytes.
- **Refusals,** each naming the run: *Run 5's field is encoded as "…", which this Studio does not
  read.*; *Run 5's compact field must hold encoding, counts, node_coordinates, triangles, real, imag
  in this order, and nothing else.*; *Run 5's compact field counts must be whole numbers: modes 1 to 8,
  nodes 3 to 250000, triangles 1 to 500000.*; *Run 5's compact field holds 1 modes; the run has 2.*;
  *Run 5's compact field real is not canonical base64.*; *Run 5's compact field triangles holds 36
  bytes; its counts give 24.*; *Run 5's compact field imag holds a value that is not a finite
  number.*; *Run 5's compact field triangle 2 names node 5, outside 0–4.*; *Run 5's compact field
  triangle 1 repeats a node.*; *Run 5 has a compact field and no saved TE fractions and effective
  areas.*; and in a file of version 13 or earlier *Run 3: a compact field is read from a version 14
  session file only.* The decoded field then passes every check of a field of nested numbers.
- **Earlier Studios.** A Studio that reads up to version 13 (main 499a0d3) refuses a version 14 file
  by name: *This session file is version 14, newer than this Studio reads (versions 6–13). Open it in
  a newer Studio.*, after *Optical waveguide: * for a project file's entry, and does not take over a
  browser-recovery record that holds one. The project file stays version 1 (its optical entry reads
  version 14); the recovery record stays version 1; the optical documents, adapters, server replies,
  results and the multiphysics session (version 8) are unchanged.

### Optical session files (version 16)

Version 16 is [version 14](#optical-session-files-version-14) whose open-boundary runs may hold their
time (design "Session versions 16 and 17", amendment A1): the same top-level keys, 0 to 20 runs, run
numbers and compact fields. A run record has the keys of version 14 with two more before `digest`,
both optional and inside the run's digest:

```json
"duration": 61552,
"timings": {"mesh": 2.24, "solve": 57.352},
```

- **`duration`** is the wall time in the tab, from the job's start to its result read, in whole
  milliseconds: the time the [Compute label](#first-optical-study) already showed beside Run study. It is
  kept only for a job the tab followed from its start to its result; a job followed again with
  **Resume** (after Stop waiting or a reload) has none, since its time would hold the time the tab
  was detached.
- **`timings`** is the server's compute time of the result, `{mesh, solve}` in seconds rounded to
  0.001 s, exactly as the result names it; a resumed run keeps it.
- **Where the time is used.** A run's time is its `duration`, else `mesh + solve`. The Compute
  label's *last such run m:ss*, the estimate with group index on (*about N min*) and *Recompute Run
  N's fields · about …* use it, so after File › Open, Open project and Restore they read as in the
  tab that computed the runs. Measured on 2026-11-26 (this repository's container, single threaded,
  a Node client that follows a job as the page does): the T18 open run took 61.6 s (timings 2.24 +
  57.35 s) and with group index 179.2 s (2.235 + 175.21 s): the estimate *about 3 min* (3 × 61.6 s =
  184.7 s, 3.0 % above). Wall time includes polling and the result download (1 to 2 s on these runs);
  a background tab or a sleeping machine can lengthen it, and it is stored as measured.
- **Only open runs.** A closed run never holds either key in a file (its wall time stays in the tab,
  as before), so version 16 is written only when a session holds an open run computed by this Studio;
  otherwise version 14, 13, 12, 11, 10, 9 or 7, byte for byte. A file of an earlier version with a
  new closed run keeps its version; with a new open run it is version 16, and its older run records
  and digests are unchanged.
- **Refusals.** *Run 5: invalid run time.* for a `duration` that is not a whole number of 1 ms to 7
  days, `timings` other than exactly `mesh` then `solve`, each a number of 0 to 604,800 s, or either
  key on a closed run; an edited time without a new digest is refused as *Run 3 changed after it was
  saved (its check value does not match).*; in a file of version 14 or earlier the keys are unknown
  (*Run 2: unknown key "duration".*).
- **Earlier Studios.** A Studio that reads up to version 15 (main c0dbc09) refuses a version 16 file
  by name: *This session file is version 16, newer than this Studio reads (versions 6–15). Open it in
  a newer Studio.*, after *Optical waveguide: * for a project file's entry, and does not take over a
  browser-recovery record that holds one (`refusals-v16-c0dbc09.json`). Session files holding
  open-boundary runs saved by this Studio therefore need this Studio or later. The project file and
  the recovery record stay version 1; the optical documents, adapters and server replies are
  unchanged.
- **Checks.** `tests/simcase/studio_run_time_format.cjs` (RT1 to RT7 and T18-G1, with the fixture
  `optical-v16-times.json` of real runs) and the T18-G1 stage of the workspace browser check (File ›
  Open of that file, then Restore).

### Matching modes in Compare

Compare matches the modes of runs A and B by their fields, so a row pairs the same mode even
when the ranks change between designs (for example a wider core whose second TE-like mode
overtakes the TM-like one). Matching is on for two closed runs (with an open run it is off:
[open boundary](#open-boundary-in-the-optical-workspace)), and the ranks stay in every row.

- **Common grid.** The runs can have different meshes, and each keeps only its own centroid
  samples, so Studio samples both on one grid: uniform cell centres over the intersection of the
  two windows, spacing ½ · min(core mesh of A, of B), at most 400 × 400 points. A point takes the
  centroid E_t = (E_x, E_y) of the triangle that contains it; a point in no triangle of a run is
  left out of every sum.
- **Overlap.** η(a, b) = |Σ_g conj(E_A,a)·E_B,b|² / (Σ_g |E_A,a|² · Σ_g |E_B,b|²), with the
  transverse field only, like the engine's sweep tracker; η does not depend on a mode's arbitrary
  phase or scale. A degenerate pair (n_eff within 1e-3, as in the [modes table](#modes-table)) is
  matched as one unit by the mean squared cosine of the principal angles between the two 2-mode
  spans, and its Δn_eff is the difference of the pair means. A pair against a single mode scores
  at most 0.5 and is never matched.
- **Assignment.** Studio computes η for every pair of modes and keeps the one-to-one assignment
  with the largest total η (every assignment is tried; at most 8 modes per run). A match is
  accepted when η ≥ 0.8 and η exceeds the next-best value in its row and in its column by at
  least 0.1: the tracker's defaults `mode_tracking_threshold` and
  `mode_tracking_margin_threshold`.
- **Table.** One row per matched mode, headed *1 ↔ 1* (*1–2 ↔ 1–2* for a pair; its accessible
  name is the full *A mode 1 ↔ B mode 1*, its title adds the overlap and Δn_eff), with the polarization of both sides
  (word and TE percentage), the overlap to 2 decimals, n_eff of A and B, Δn_eff (B − A) and Δ % of
  A, then A_eff of A and of B in µm² (a matched degenerate pair shows *mean* of its members' values,
  with a tooltip that each member's value is defined only up to a rotation within the pair), then
  the absorption loss of A and of B (*Loss A (dB/cm)*, *Loss B (dB/cm)*,
  on matched and unmatched rows: the modes table's value from the saved indices, *mean* of the
  members' dB/cm for a matched pair; optical runs read *0 dB/cm*, as the optical adapter's
  materials are lossless), then *n_g A* and *n_g B* (the modes table's value, *mean* of the
  members' values for a matched pair, **—** with the modes table's help when a run has none). The
  headers are short and grouped: *Polarization*, *n_eff*, *A_eff (µm²)*, *Loss (dB/cm)*
  and *n_g* each over an **A** and a **B** column, *Modes*, *Overlap*, *Δn_eff (B − A)* and *Δ % (of
  A)* over one; a line above the table names run A and run B. Each Polarization cell has two lines,
  the class and then the share (*TE-like* / *98.2 % TE*). At 1440 × 900 every column fits the table's
  box. Where the box is narrower (a phone), the first column stays in view while the others scroll
  sideways inside the box: a shadow at its right edge and the line *Scroll sideways for all 14
  columns ›* show that more columns are hidden. The page does not scroll sideways. A mode
  without a match is headed *1 ↔ —* or *— ↔ 2*, with the full *A mode 2: no match in B (best
  overlap 0.43, with B mode 2)* as its title and accessible name, shows its best overlap in the
  Overlap column on two lines, *best 0.43 (< 0.8, not matched)* (round 17; *(margin < 0.1, not
  matched)* when the best was at least 0.8 but not 0.1 above the next best; the rule itself is
  unchanged), and shows no Δn_eff; the unmatched modes of B follow. Below the table: “Matched by field overlap ≥
  0.8 on a common grid. A low overlap means the mode changed shape between designs.”
- **Field picker.** *Matched modes* lists the matched pairs (*A mode 1 ↔ B mode 1 · overlap
  0.99 · TE-like*, the polarization word once when A and B agree, else *A TE-like, B
  hybrid*; the closed picker spans the pane, so the whole pair shows; the members of a matched degenerate pair read *pair, any rotation*), and the two plots
  and the line profile show the chosen pair. With no match the picker is disabled and the plots
  show mode 1 of each run, marked *not matched*. The choice is not saved: session files are
  written exactly as before.
- **Core mode (round 36, C1).** A mode that its run's notes call the core mode (the Results note
  *Mode 3 is the core mode: …* of a closed run with Search near n_eff, or *Mode 1 is the core mode:
  … in the window (PML excluded) …* of an open run; the same rule, no other) carries *(core)* in
  Compare: in the picker (*A mode 3 (core) ↔ B mode 1 (core) · overlap 0.99 · TE-like*, the T18
  shortcut's closed run against the open run) and in the table's row header. A row whose two sides are
  both core modes carries one mark after the pair, *3 ↔ 1 (core)*, so the frozen Modes column stays
  narrow (one line, 24 px to spare at 1440 × 900); its accessible name and title keep both marks
  (*A mode 3 (core) ↔ B mode 1 (core)*). A row with one core side marks that side: *3 (core) ↔ —*,
  *— ↔ 1 (core)* or *3 (core) ↔ 1*. When
  the two runs' first modes are not matched with each other but their core modes are, one line
  above the table reads *Core modes: A mode 3 ↔ B mode 1 · overlap 0.99*; there is no such line
  when the first modes are matched, when a run has no core mode or when the core modes are not
  matched. A run with no core-mode note gets no mark: a closed run as set (highest n_eff) or the
  core-only Design A/B runs, where no shape touches the window edge. The matching, the mode
  numbers and their order, the pair the picker shows first, the other words, the values, the
  files and the run records are unchanged.
- **Closed core search (round 37, D3).** When Compare matches no modes and a closed run's note reads
  *A · Run 2: its modes are mostly in Substrate, which touches the window edge; the core mode was not
  found.* and that run has no core mode (the T18 closed run as set), a button beside the note's
  *Open Run 2 in Results* link reads the shortcut for that run's geometry, *Set search near 2.46 · 4
  modes* (the same target estimate as the slab warning and the *Slab modes first* dialog). Pressing
  it runs nothing: it makes that run's inputs current, as *Use this run's inputs* does, sets the
  shortcut (Modes to return nearest to n_eff 2.46, Modes to find 4), and opens Model. The Messages
  line is the shortcut's, followed by *No need to run: Run 3 already has these results … Show Run
  3* when such a run exists. Undo takes back Modes to find and Modes to return first (the shortcut's step), then the
  run's inputs (the *Use this run's inputs* step). There is no
  button for a run with a core mode, an open run, or when Compare matched the modes. The matching,
  Compare's other text, the values, the files, the run records and the dialog are unchanged.
- **Core search above the plots (round 38, D4).** At 1440 × 900 the plots fill Compare's first
  view, so the round-37 button sat out of sight. Under the same conditions (no matched modes, a
  closed run whose mode 1 is an edge mode and which has no core mode) one line now sits directly
  under the Matched modes toolbar, above the plots, one per such run: *A · Run 2 has no core mode:
  its modes are mostly in Substrate, which touches the window edge.* The round-37 button moved onto
  that line (there is no second button). Its label names the run and what it does: *Use Run 2's
  inputs with search near 2.46 · 4 modes*; its action is unchanged (the run's inputs, the shortcut,
  the Model page, nothing run), and so is the Messages line. The description keeps its reason and
  its *Open Run 2 in Results* link. Opening Compare scrolls the pane toward the middle of the plots
  as before, but never past this line, so the line, its button and the plots' headings stay in the
  first view. The matching, the mode numbers, the values, the files and the dialog are unchanged.
- **First modes (round 38, C2).** When the pair shown is a core pair (both sides core modes, as
  marked *(core)*) and a run's mode 1 is not a core mode, is mostly in a shape that touches the
  window edge (its Results edge note) and is in no matched pair, one line in the same place, under
  the Matched modes toolbar and above the plots, says so: *Mode 1 of A · Run 3 is a Substrate mode
  and matches no mode of B; the core modes are A mode 3 ↔ B mode 1.* (the T18 shortcut's closed run
  against the open run). A degenerate unit is named as in the table (*modes 3–4 (pair)*). There is
  no such line when mode 1 is matched, is a core mode or is not an edge-shape mode, or when the pair
  shown is not a core pair. The table's *Core modes* line (round 36) is unchanged.
- **Older files.** Matching uses only the stored samples, so it works on every optical run of
  version 6 and 7 session files, and nothing is added to the files.
- **Limitations.** η is computed from piecewise-constant centroid samples, so it carries a
  discretization error of about 1.2 (h / w)² for a mode of width w on a mesh of size h (about
  1.5e-3 for a 0.4 µm wide mode on 30 and 25 nm meshes), falling as h² when the meshes are
  refined; this is far below the 0.8 and 0.1 decision gaps. A mode near cutoff can change shape
  between designs: a low overlap then says so instead of forcing a match. The multiphysics Modes
  page has no Compare and keeps ranks.

The checks are `tests/simcase/studio_mode_matching.cjs` (shifted Gaussians on two meshes against
the exact overlap, with the grid and mesh study) and `tests/simcase/test_studio_mode_matching.py`
(engine runs of silicon strips and the 400 × 400 nm square core fed into Studio's matching).

## Scope and validation

This is an experimental editor, not a CAD system or a general multiphysics
solver. Optical absorption → heat → deformation and geometry feedback are not
connected here. Geometry drawings and coupling cards do not establish physical
validation. No solver or numerical acceptance threshold is changed by this UI.
Keep the server local, as described in the [package overview](overview.md).

Relevant checks from the repository root:

```bash
node --test tests/simcase/*.cjs
python -m pytest -q tests/simcase/test_studio_workspace.py tests/simcase/test_studio.py
```

The workspace tests cover version/settings negotiation, input drafts, edit
history, notebook/session validation, field data and HTTP assets. Distribution
checks also run workspace JavaScript tests against copied installed assets.
These checks do not replace the required full CI or independent physics validation.

## Input recovery and material review

Valid input edits are saved automatically to a separate browser recovery record.
After reloading, **Restore recent inputs from this browser** offers a confirmed replacement; it
never runs a calculation. This is one latest record per browser origin, shared
by its tabs. Invalid drafts, completed fields and undo history are not recovered.
Recovery does not mark a file as saved. Storage failures are shown with a file
save alternative; keep session files for durable results and comparisons.

The optical Materials inspector offers silicon/silicon nitride for the core and
silica for the background. Unsupported imported assignments remain visible and
block execution until corrected. These choices reach the optical solver;
assignments in the conceptual preview remain setup labels. Study summarizes the current
core dimensions and materials with links back to their editors.

## Running, stopping the wait and resuming

The job panel shows the submitted dimensions/material, job ID, elapsed time (m:ss), what the
run solves and the result-loading state, for example *Computing job 1a2b3c4d · 12:40 · Open
boundary · 2 modes · searches near 2.46 and 1.95 · PML check (up to 2 more solves)* or *PML check ·
mode 1 of 2*. While an optical job computes, the text then names the step the server reports
(round 25, A5): the solve and the search the engine is at, from the latest `search_started` event of
`simcase.run`'s `on_event` (`step` of `GET /api/jobs/{id}`, see the
[HTTP API](overview.md#the-http-api)), right after the time, for example *Computing job 1a2b3c4d · 1:52 ·
solve 2 of 3 (group index) · search 1 of 2 · Open boundary · 2 modes · searches near 2.46 and 1.95*.
The time and the step are never cut; what the run solves is cut with an ellipsis when the panel is
short of room. Where the time and the longest step cannot share the tab's line (below 661 px, and
from 1001 to 1279 px, where the side panes stand beside the view), the job panel takes a line of its
own below the view's title while it names a step and wraps between its parts, so the tab grows
taller only while a job runs. The words are
*solve s of S* when the run has more than one solve (the group index adds solves 2 and 3, *(group
index)*), *search k of K* when each solve has more than one search (an open boundary's second
search), both when both hold, and none for a job of one step in all (a closed run without the group
index, an open run of one search, a PML check job) or a server that reports no step. A Recompute
job reads *Recomputing Run 4's fields · about 3 min · solve 2 of 3 (group index) · search 1 of 2*.
The words count steps, not time: the searches of a solve take different times (on 2026-11-25 a
T16-like open run with the group index took 207.9 s, searches of 40 s and 26 s), so no percent is
shown. The time estimate stays on the run-plan line (*about 3 min*, round 24 B5). Messages repeats
each of these states and is the one live region that announces them; the job panel's text is not a
live region, so a screen reader reads each state once (round 25, A6; before, both announced every
update). While a job computes, Messages carries the job panel's words without the time
(*Computing job 1a2b3c4d · Open boundary · … · solve 2 of 3 (group index) · search 1 of 2*, and
*· no answer from the server; still checking* while the server does not answer) and is written only
when they change: a screen reader hears the start, each step, a silence and its end, and the job's
end, never the time (before round 25, A5, the time changed the live text about once a second). **Stop waiting** stops browser polling only; the optical
server continues its computation. **Resume job** retrieves that same job with
its captured inputs, even after editing the current design or reloading the
same tab. The pending-job record uses session storage, separately from input
recovery and saved session files. Storage failures are reported. A server
instance identifier prevents resuming a job against a restarted server.
If the job is missing, its server changed, or the solver reported failure,
**Resume job** is disabled; use **Detach job** before starting a new calculation.
Temporary connection failures still allow resuming retrieval of the same job.
Neither case changes retained results or current model inputs.

Only one job is tracked per tab. Resume or **Detach job** before starting another.
Detaching forgets this tab's job reference and does not cancel server work.
While the server answers that the job is running, Studio keeps waiting, however long the
job takes (an open-boundary solve can take a quarter of an hour on a busy machine). Only when
the server stops answering, a status request failing for three minutes, does the panel say
*The server has not answered for three minutes. Resume to check this job again.*; a failed
request is tried again every 0.7 s until then, and the panel adds how long the server has not
answered. Failed requests do not
replace existing results. Late responses after stopping are ignored. The panel
reports elapsed time rather than inventing a completion percentage. No server
cancellation or durable server job persistence is implemented. Save completed
sessions before restarting the server or closing the tab.

## Inspecting field samples

In Results or Compare, click inside a field plot or enter x/y coordinates in nm
and select **Inspect point**. The crosshair and readout use physical coordinates in nm,
like the model inputs; field, mesh and profile plot axes are in nm with ticks on round
values. The session file keeps these positions as quantity strings in µm, unchanged.
Compare samples both meshes at the same location. The value is the normalized
stored centroid sample of the containing triangle, not an interpolated point
field. The readout identifies that triangle and its centroid; a point outside
the captured mesh reports no sample. At shared edges, the last drawn triangle
is chosen consistently. Degenerate cells are ignored.

Mode/component changes update the readout with the same vector-normalized
scale used by the plot. **Clear point** removes the marker. Probe selection is
view state stored in session JSON and browser notebook recovery. Field PNG
exports include the marker and its coordinates when selected. These samples do
not establish convergence or physical field amplitudes.

## Naming and preserving runs

Type a **Run name** (up to 80 characters) and press Enter, or leave the field, to
name the selected run. Naming a run also pins it, as the hint under the field says.
Names appear in the **Runs** list and comparisons, persist in session JSON and CSV,
and never change captured inputs or fields. The Runs list labels each run by name,
size, wavelength and completion time; **Run details** in Results holds the job id,
source, simcase version and input change number. **Export this run** writes a
standalone session file containing that result and its original inputs; this is useful
before the six-run retention limit removes an older unpinned run.
The save indicator (header and footer) distinguishes a changed session from saved input-only files. Saving
inputs or a browser draft does not claim to save the result notebook. A single-run
export does not mark the full notebook saved. **Export field PNG** draws the Results
plot; on Compare it is unavailable, and the text under it says to open a run in Results.

Undo/redo applies to design inputs. Outside text fields, Ctrl/Cmd+Z undoes and
Ctrl/Cmd+Shift+Z or Ctrl+Y redoes. In text fields, native text editing is retained.
Run names and comparison choices are session metadata, outside input undo.

## Mesh preview and active interfaces

For an optical model, choose **Mesh → Generate mesh** to call the existing
server mesh builder without solving modes. The preview shows actual triangles,
region colouring, node/triangle counts, minimum angle and mean quality. Select
Full window or Core region; axes are in nm with equal x/y scale.
Changing the design leaves the prior preview visible with an earlier-input
label until explicitly regenerated. Failed generation preserves the last good
preview. Mesh previews live only in the tab and are not saved in session JSON.
The optical solve builds its own mesh using the same input contract; previewing
is not mesh reuse or a convergence certification.

An optical-only model tree shows Geometry, Materials, Optical modes, Mesh and
Study and, once there is a run, a *Results · run N* group (N the run shown) with *Runs · N of 6*,
which opens Results, and, with two runs or more, *Compare*, which opens Compare. The 6 is the
run limit the run list's note states (*Up to six runs are kept*); both come from one constant.

The model builder of every model is an ARIA tree named *Model tree*. Its group headings
(*Component 1*, *Physics*, *Analysis*; in the multiphysics model *Couplings*, *Study* and the
results of the last run) are tree items at level 1 that open and close their group, their nodes
are tree items at level 2 (a results page included), and a node under another (a material, an
iteration step) is at level 3; no two items share a name. A node is marked selected (`aria-selected`) only
while its settings or page are shown: on Results the optical tree marks *Runs* and the
multiphysics tree marks the results page shown; on Compare the optical tree marks *Compare*
(the tree is hidden on that page) and the multiphysics tree marks none.
The tree is one tab stop, the selected node (the arrows move it while the tree has the focus). **Up** and **Down** move between the visible items,
**Home** and **End** to the first and the last, **Enter** or **Space** selects a node (the same
as a click) or opens and closes a group, **Right** opens a group or moves into it, and **Left**
closes a group or moves from a node to its parent, the item one level up. Connections explains that no coupled interfaces are present and links
back to application choice. The conceptual preview of older input files keeps the broader
setup tree and runs nothing; the Heated silicon waveguide is a separate, runnable model.

## Guided optical workflow

The Geometry, Materials, Mesh, Study and Results bar follows the current inputs.
It identifies invalid drafts, unavailable execution, a pending job, and mesh or
results captured from earlier inputs. A mesh preview is optional: Run creates its
own mesh. Ready to run is an input/connection state, not numerical validation or
convergence certification; Run complete means a retained result has exactly the current
inputs. Results opens the newest retained matching input when
one exists; navigation itself never runs a solver. Earlier results remain available.
The Results step is highlighted on Results only, not on Compare. When the viewed run has other
inputs than the current ones, the Results step says *Current inputs differ from this run* in the
plain text colour: it is information, not a problem. The Study sequence
line in the dock is plain text; the step bar and the model tree select nodes.

Connection details, input recovery and layout help are grouped in an expandable
panel. A connection failure opens it automatically. Numeric error descriptions
are separate from their field labels; workflow buttons retain keyboard focus as
status labels update. The workflow is shown for the optical application only.

## Check and export the submitted document

Study → Check inputs calls the public document validation endpoint without meshing
or starting a job. The report retains its input snapshot and server identity;
editing inputs or reconnecting to another server makes the report earlier evidence.
It lists every coded diagnostic the server returns (severity, code, path and message:
errors, warnings and notes) in place of the earlier free-text notes.
A transport failure retains the previous report alongside the new error. Validation
acceptance is not material-accuracy, mesh-convergence or solver acceptance. Run
always validates its own captured document again.

Export solver JSON downloads the actual simcase `openphysics: "0.3"` input: its
geometry in nm (`length_unit`) and its other lengths as quantity strings. It can be read by the simcase Python/CLI APIs; it is not a
workspace project/session and does not contain computed results. The expandable
solver document shows the same payload; with an invalid editor draft it shows the
last valid inputs and export is disabled.

The server reads these requests from their raw bytes: a number keeps its written digits,
and a duplicate key, `NaN`, `Infinity`, text that is not UTF-8 or a string with an escaped
unpaired surrogate is refused with its code.
Workspace validate, mesh and run requests carry the connected server instance.
A restarted/different server rejects stale requests before parsing the model or
starting a job; old jobs do not migrate between server processes. When Run meets a
restarted server, the page reconnects to the new server at once and asks you to
select Run again; inputs and retained results stay. When the server cannot be
reached at all, Run is disabled with that reason and the page checks again every
3 seconds, reconnecting by itself once Studio is started again at the same address.
**Check connection** retries at any time. Classic callers without an instance query
keep their existing API.

## Line profiles

Results and Compare include an expandable Line profile and CSV panel. Choose a
horizontal line (constant y) or vertical line (constant x), enter its fixed
coordinate in nanometres, and select Show profile. Both comparison runs use the
same line and 0–1 relative scale; each mode retains its own max|E| denominator.
Changing mode/component updates the profile. Line choices are view state saved with the session and browser notebook recovery.

Each plotted step is the stored centroid value of the triangle intersected by
that interval. There is no field interpolation, smoothing or absolute-power estimate;
on Compare the profile shows the pair chosen in *Matched modes*. Shared/coincident edges follow the last painted triangle; mesh
gaps remain gaps. The CSV (`studio-profile.csv`) exports job, origin, candidate,
component, axis, the fixed coordinate, interval endpoints, triangle number, centroid and
normalized value; every quantity column is `name [unit]` with its SI value
(`fixed_coordinate [m]`, `start [m]`, `end [m]`, `centroid_x [m]`, `centroid_y [m]`,
`relative_amplitude [1]`), while the panel takes and shows nanometres. Values at an interval's
isolated endpoints are not a separate point-probe claim.

Analytical unit-square tests cover exact horizontal/vertical intervals, reversed
winding, overlaps and empty regions. Actual exported comparison intervals were
independently checked against complex vector norms and triangle containment.

## Automatic notebook recovery

Once the tab has completed or imported results, valid input/selection/name changes
queue a browser IndexedDB snapshot containing the current inputs, up to six
completed runs, names, comparison and field view. Writes are debounced and serialized;
the save indicator reports the browser copy (*updating browser recovery*, *kept for
recovery in this browser*, *browser recovery unavailable*) while no session file holds
the runs, and the session file once one does. Since round 17 an unavailable recovery says why and
what to do when the reason is known: *browser recovery unavailable: session over 16 MiB · File ›
Save keeps your work* when the selected and pinned runs with their fields are over 16 MiB (two
pinned open runs of a strip over a substrate were, at 13.4 MB each, before an open run kept its
physical window only; now such a run is 3.9 MB), and *browser recovery
unavailable: this browser’s storage is full · File › Save keeps your work* when the browser refuses
the write for space. Since round 18, Messages says it too, once each time recovery turns off: *Browser
recovery is off: this session is over 16 MiB. File › Save keeps your work.* or *Browser recovery is
off: this browser’s storage is full. File › Save keeps your work.* (after a run's result message, on
the same line). An empty new tab does not erase the prior notebook.

After reload, choose the session on the start page's **Continue where you left off** box (one
button per piece of work, the older copies under **Earlier copies in this browser (N)**; a model
card only says *Kept in this browser · N runs · Restore at the top of the page*), or under
Workspace tools → **Restore last session from this browser**.
The complete record is validated before the existing replacement dialog; recovered
fields are labeled `recovered`, not newly computed. Recovery starts a new input
undo history and keeps the document unsaved until you save a file/session. No
solver is started. Input-only recovery and pending-job recovery remain separate.

Starting new work without recovering does not discard the stored session. The first
automatic save after a page opens moves the stored session to the earlier sessions,
newest first, keeping at most three. That save keeps a session once, compared without its view,
its selected run, its Compare choice and its runs' origin (before this, opening a session file or
recovering re-marked every run's origin, so a new page's first save kept the stored copy of the same
runs as a second earlier session):
when the session written equals the stored one (the same file opened again) the stored record is
replaced, not moved, and an earlier copy of either (the unchanged model saved again after the tab
moved to another model and back) is dropped. The lists hide any copy left. Browser recovery also keeps the name of the session file the notebook was
opened from, for the lists; **Restore earlier session from this browser** lists each with its
model, run count, run names and time and recovers it through the same replacement dialog. Recovering
an earlier session keeps the current one as an earlier session at the next save.

Since [session version 12](#optical-session-files-version-12) the record of either model also
keeps the project's name when the tab's project has one, as an optional browser-only key
`project: {name, from}` (`name` by the project-name rules; `from` is `file` for a name taken from
a file name, `user` for one set with Rename). It is left out for an untitled project, a malformed
one is ignored, and the record stays version 1 (earlier Studios ignore the key). A restore uses it
when the record names no project file (`savedFile.projectName`, which wins when both are present):
the project takes the name, with no project file, so File › Save suggests the name's file
(`both-models.json`) and asks. Until the next change the header reads *both-models · recovered from
this browser · not saved to a file · kept for recovery in this browser* when the record was opened
from no file, *both-models · recovered from this browser · changed since both-models.json, not saved ·
kept for recovery in this browser* when it no longer matched the project file it was opened from
(round 23, E5, HQ decision 2026-11-24-openphysics-studio-round23-choices: it read *not saved to a
file* there, as if no file had held the project), or *both-models ·
recovered from this browser · as opened from both-models.json · kept for recovery in this browser*
when the record still matched the project file it was opened from; a record that names its
project file reads as before (*… · both-models.json · saved …*), and an older record without a name
as before (*Untitled project · …*). After the next change, a project whose record came from a file
(matched or not) keeps naming it in every recovery state: *both-models · changed since
both-models.json, not saved · updating browser recovery*, *… · kept for recovery in this browser*
or *… · kept for recovery in this browser without the fields of Run 6* (round 24, B2: it read *not
saved to a file*, beside the status bar's *Changed since session file both-models.json*). A record of
no file gives the ordinary header (*both-models · not saved to a file · …*), and a project with a
project file of its own keeps its words (*… · both-models.json · changed since opened · …*). A pair restore whose records name different projects
takes the newer record's name, with no extra message.

The latest snapshot is a single record for the browser origin, shared across tabs.
Each write checks the previously observed revision in the same database transaction.
If another tab has saved since this tab loaded or recovered the notebook, automatic
storage stops without overwriting that record. Save session to preserve this tab,
then Restore last session from this browser to review and adopt the newer notebook. Cancelling the
review or Retry recovery storage does not bypass this protection.

To keep this tab's notebook instead, choose **Use current notebook for recovery**.
Review the stored snapshot and current run count, then explicitly replace browser
recovery. This preserves current model inputs, results and Undo; it does not import
or solve anything. It can also replace an unreadable recovery record. Save session
first if you need a portable copy of either notebook. A changed workspace, active
storage write, or a newer database revision during review prevents replacement;
review again against the latest state. Quota/database failures still require a
portable file. Empty notebooks cannot replace a completed recovery snapshot.

Reload older tabs
after updating Studio: an older running version may still overwrite the shared record.
This is not a backup archive. A quota or
transaction failure retains the previous committed record; Retry recovery storage
retries the latest requested state. Closing the tab while pending/saving can lose
recent changes. Browser cleanup/private mode or a different port can make recovery
unavailable. Use Save session / Export this run for portable files. The 16 MiB
session and six-result limits still apply; invalid drafts, undo history, mesh,
and preflight reports are not included. Probe and profile positions are included.


Recovery captures input, run metadata, selection and view when an update is
queued. Later model edits or opening an empty session cannot change that queued
snapshot. Large result arrays remain read-only and are serialized after the
coalescing delay; changing inputs does not copy field arrays on every keystroke.

### 3D models in browser recovery (store and capture)

Decision 2026-11-29 (option C1) keeps the 3D model in the same database
(`openphysics-studio-notebook`, version 1, store `snapshots`; no upgrade) under keys of its own:
`model3d` (the latest record) and `model3d-earlier` (at most three, newest first). The optical and
multiphysics recovery reads and writes `latest` and `earlier` only, and the 3D store touches only its
two keys (`workspace-model3d-recovery.mjs`: `model3dRecoveryStore` is `indexedNotebookStore` with
`keys: {latest: 'model3d', earlier: 'model3d-earlier'}`; without the option the store is unchanged).
Moves to the earlier records, the `sessionKey` comparison and the `recovery-conflict` check in the
write transaction are the same as for the other models. The record is version 1 with today's keys
(no `page`), and its session is the 3D session text exactly as Save writes it
(`writeModel3dSession(document, null, records)`, [3D model session](#3d-models-experimental)), so its SHA-256 is
the project entry's digest. No file format changes.

Over 16 MiB (16,777,216 bytes), `model3dRecoveryText` keeps maps while the text fits: the run shown
in Results first, then the others newest first; from the first map that does not fit, each run is
written in the values-only form of `thermal-steady3d-run-v1` (`maps: "not kept"`, `counts:
{surface_nodes, surface_triangles}` from its map, `document`, `document_sha256`, `values` and `mesh`
unchanged), as the run route's `/record?maps=not kept` writes it. It returns the names of the runs
left out for the header (*kept for recovery in this browser without the maps of Run 1*). When even the
values-only text is over the limit nothing is written (`recovery-over-limit`). A CAD run (steady heat, transient heat,
electric, Joule or structural, at order 1 or 2) is written values-only as its run route's `maps: "not kept"`
record: without `field` and `surface`, also on the other meshes of a run on several meshes, and with
`analysis_adapter` 2 where its split surface gave 3. A stored 3D record of
a newer session version (or one this Studio does not read) is not offered; the page does not adopt
it, so no automatic save replaces it before a review. `recoveryReadGate` takes an optional list of
further reads (`['model3d']`); without it the gate is the two reads as before.

A run without its map (values-only) shows its positions in its document component's length unit
(before, the values fell back to µm whatever the model's unit) and says *Recompute this run to show
its surface map.*

**The tab's writes (R2).** A second automatic save, beside the optical and multiphysics one, writes the
3D record while the project holds a 3D model that has a run or a committed edit since it was opened. A
card just opened, or a file opened without runs, writes nothing; a project file whose 3D entry has runs is
written at once. It writes 0.7 s after a committed document change (an edit, Undo, Redo, *Use this run's
inputs*), a run kept or dropped, Replace and its Undo, a file written or opened, or a project rename,
coalesced and serialized; a field draft that does not parse is not committed, so it writes nothing.
Replace and File › Open first mark the stored record to be kept as an earlier copy. The record holds the
session as above with the project file (`savedFile`, or `openedFile` and `openedCurrent`) and the project
name. While the 3D model is shown and not saved to a file, the footer reads *3D model · not saved to a
file · kept for recovery in this browser* (*· updating browser recovery* while it writes, *· browser
recovery unavailable* if it cannot); saved, it reads *3D model saved in the project file* as before.
**Workspace tools › Restore 3D model from this browser** first lets this tab's pending write finish,
reads the record again, then opens it as File › Open opens a 3D session: the server's check runs, no
mesh or run starts, and Undo starts at the restored document. Messages says *Restored Via in a layer
stack (3D heat) (2 runs) from this browser, not recomputed.* A tab opened with **Open in a new tab**
(`?fresh=1`) reads, offers and writes no 3D record (*This tab was opened for one 3D model: it offers no
browser recovery and keeps none.*), and the four keys stay byte for byte.

**Several tabs (R2b).** As for the other models, a tab's first 3D write keeps the stored record as an
earlier copy (`model3d-earlier`), and a later write of a tab whose record another tab has replaced since
is refused (`recovery-conflict`) and writes nothing. That tab's footer then reads *3D model · not saved
to a file · browser recovery changed in another tab*. **Workspace tools › Use this tab's 3D model for
recovery** shows the 2D review's words with *3D model* for *notebook* (*Replace browser recovery?*,
*This replaces the shared 3D recovery snapshot for this browser and server address. Save either 3D
model to a session file first if you need both. Current inputs, results and Undo stay in this tab.*,
then *Stored recovery*, *Replace with*, *Current inputs and Undo · Kept*, *Other tabs · Their next
automatic save will detect this replacement*), and **Replace browser recovery** writes this tab's 3D
model; **Keep stored recovery** says *Browser recovery replacement cancelled. Both 3D models kept.*
**Retry 3D recovery** tries the write again; after another tab's change it is refused again until this
review replaces the record. The optical and multiphysics conflict is separate.

**Over the 16 MiB limit (R2c).** When the record leaves out the maps of some runs (above), the footer
names them: *3D model · not saved to a file · kept for recovery in this browser without the maps of Run 1*,
and Messages says once, the same whichever runs it leaves out, *Save the project to keep the result maps: browser
recovery keeps only the runs' values.* (Before batch 13 it named the runs, so a new run said it again.) The tab
keeps every map; only the record
leaves some out, and a restored run without its map says *Recompute this run to show its surface map.*
Measured on 2026-12-06 (RC8, `tools/studio_browser/model3d_recovery_browser.mjs`): card 1 at 6.4 µm with
ten runs, Run 10 shown, leaves out the map of Run 1 only.

**The Library's offer (R3).** After a reload, the box *Continue where you left off* offers the 3D record
as its own piece of work while the tab holds no 3D model (also while it holds optical runs):
**Restore from this browser: Via in a layer stack (3D heat) · 2 runs · Run 1, Run 2** (*· no runs*
without runs), after the optical and multiphysics pieces and primary only when the box has none, with
the same detail line under it (for example *Kept in this browser T · same as study.json, saved F*, or
*· newer than study.json, saved here F*). Earlier 3D copies are listed with the others under *Earlier
copies in this browser (N)*. The 3D card of a kept record reads *Kept in this browser · 2 runs · Restore
at the top of the page*. The box waits for the 3D read as for the other two (`recoveryReadGate(['model3d'])`),
so its first offer is final. Restoring opens the record as Workspace tools › Restore 3D model from this
browser does, and the tab adopts it: its next write replaces that record instead of keeping it as an
earlier copy. The project file the record was saved to comes back with it, as a 2D restore names it, so
after an edit the next offer reads *newer than study.json, saved here F*. **Not now** closes the box and choosing the 3D card opens the card's document; nothing is
deleted, and the record stays offered until this page's first 3D write moves it to the earlier copies.
Replace's question now reads *Browser recovery keeps its last copy; Library › Continue where you left
off brings it back.* A `?fresh=1` tab offers nothing.

## Pin reference runs

Naming a run pins it: new runs do not replace it. There is no separate Pin button;
**Unpin this run** releases a pinned run, and Enter in Run name pins a named run again. A new
result replaces the oldest unpinned run, with at most six retained in total. If
all six are pinned, Run is disabled until one is unpinned; document checks and
mesh previews remain available. Pins are saved in sessions, browser recovery and
the CSV run table. They do not alter inputs, fields or the input Undo history.
Repeated retrieval of the same job preserves its existing name and pin. A failed
retention operation leaves the previous notebook and selected result intact.
Pinning is not a portable backup; export files before discarding browser data.

## Import runs without replacing the model

Results/Compare → **Add runs from file (inputs unchanged)** accepts a session file or a single-run file from **Export this run**.
Review the number of new, matching and replaced unpinned runs before applying. The added runs are
numbered after the tab's largest run number, in file order; when a number changes the message
says so (*Added Run 2 and Run 4 of design-b.json as Run 9 and Run 10.*), and a job already in the
tab keeps the tab's number ([version 12](#optical-session-files-version-12)).
Current model inputs and input Undo are preserved; the imported selection opens
beside a retained result for comparison. Imported runs remain labeled `imported`.
Use Open session when you intend to replace both inputs and the notebook instead.

Matching job IDs retain their current names, pins and provenance only when their
input, settings, effective indices, field arrays and server version agree. A
conflicting payload rejects the whole import. Incoming runs and pinned references
are never silently dropped to fit the six-run limit; if they exceed capacity,
unpin a reference or export/import a single-run file (**Export this run**). Older unpinned current
runs may be replaced after the review. Pending jobs block run imports.

Keyboard focus stays on the corresponding tree, geometry, material and run control
after a selection refresh. Input Undo/Redo shortcuts do not act behind an open
confirmation dialog. Selecting an optical PEC edge keeps its specific boundary
identity visible above the optical interface properties.

An open line-profile panel draws an amber dashed slice on each field plot when
that line intersects the visible window. The graph uses the full domain even
when the field view is zoomed to the core. Export profile PNG includes axes,
normalization, mode, line location, job IDs, geometry, materials and origins.
Field PNG exports also annotate an active profile line. Comparison plot rows stay
aligned when run labels wrap to multiple lines.

Session view metadata also preserves the probe coordinates/visibility and
profile direction, fixed coordinate and expanded state; the coordinates are quantity
strings such as `"0.15 um"`, and a bare number is refused. These settings do not
change model revisions or run a solver. A session without these optional
fields restores a hidden probe at (0, 0.15) µm and a closed horizontal profile at
y = 0.15 µm. Invalid/out-of-domain saved view metadata rejects the whole import
before changing current inputs or results.


File, session and browser-recovery reads share one current load intent. A later
choice or cancellation invalidates an older pending read, including its errors.
If inputs, view, run history or job state change while reading, choose the source
again. The replacement dialog lists the source, old/new dimensions, core material,
result counts and Undo behavior. It checks the workspace again when confirmed;
a completed job arriving during review cannot be silently discarded by an old
replacement prompt. Add runs from file continues to preserve current model inputs.

## Installed physics

**Installed physics**, in the status bar next to Workspace tools and opened from the
ribbon with **Physics → Installed** (Escape closes it), lists the physics
providers installed with Studio ([physics providers](providers.md)): each provider's
name, version, distribution, status and physics kinds, built-in provider
(`openphysics-fem`, distribution `simcase`) first. A provider that could not be loaded
is listed as *Unavailable* with its error as `simcase.providers.providers()` reports
it, for example `ImportError: No module named 'my_physics'`; the other providers and
the built-in physics keep working. The list is read when the panel opens, from
`GET /api/providers`.

The list is data only. Every string a provider supplies is shown as text (a
string longer than 2000 characters is cut for display), and the page never loads
code (JavaScript or HTML) from a provider. The route sends the fields above and
kind names, no other manifest content and no entry-point target. The error text is
sent as `providers()` reports it, so it can name a file, such as the module an
import failed in; Studio serves only this computer by default (see the
[package overview](overview.md)). If the list itself cannot be read, the panel
says so and the server log holds the details. The panel does not change the workspace
capability contract (now `/api/workspace/capabilities/v8`, for runs of 1 to 8 modes). Installed providers are not yet offered as
workspace physics; the list only shows what is installed.

Checks: `tests/simcase/test_studio_providers.py` (the built-in provider alone, an
injected provider, unavailable providers, a failing listing, and route output with
empty, long and hostile strings read by the shipped page module) and
`tests/simcase/studio_workspace_providers.cjs` (escaping and the reply contract).
