# Workspace quick start

**English** | [한국어](../../locales/ko/pages/packages/simcase/workspace_quickstart.md)

Install the Studio workspace, design two silicon waveguides, compare them and keep
the work across a restart. The [workspace guide](workspace.md) is the full reference.

OpenPhysics 0.0.2 is not on PyPI yet (only empty `0.0.1` name reservations are), so
you install from a folder of wheel files built from the repository (a *wheelhouse*).
Third-party packages such as NumPy and FastAPI still come from PyPI, so the computer
needs internet access during installation.

## 1. Get a wheelhouse

Someone with the repository builds it once, at the commit you are asked to use:

```sh
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
git checkout <commit>
python3.12 -m venv ../op-build
../op-build/bin/python -m pip wheel --no-deps -w ../wheelhouse packages/galerkin packages/meshine packages/physmat packages/simcase packages/gmshio packages/galerkin-refsol packages/sipi packages/openphysics
```

Copy the `wheelhouse` folder to your home folder.

## 2. Install

You need Python 3.12 or newer from [python.org](https://www.python.org/downloads/)
(on macOS also `brew install python@3.12`). The version check comes first so that an
older Python stops with a clear message; pip would refuse the pinned version on it.

Linux and macOS:

```sh
python3.12 -c "import sys; assert sys.version_info >= (3, 12), sys.version"
python3.12 -m venv ~/op-studio
~/op-studio/bin/python -m pip install --find-links ~/wheelhouse "openphysics==0.0.2"
~/op-studio/bin/openphysics --help
```

Windows (PowerShell; these lines call the environment's programs directly, so no
activation script or execution policy change is needed):

```powershell
py -3.12 -c "import sys; assert sys.version_info >= (3, 12), sys.version"
py -3.12 -m venv "$HOME\op-studio"
& "$HOME\op-studio\Scripts\python.exe" -m pip install --find-links "$HOME\wheelhouse" "openphysics==0.0.2"
& "$HOME\op-studio\Scripts\openphysics.exe" --help
```

If `--help` prints the Studio options, the installation is complete.

This installation has no `meshloom`, the 3D mesher, which is built from source and not on PyPI. The steps
below do not need it, but both 3D heat cards of the Library do and stop at **Run** without it:
[which 3D shapes need meshloom](../../capabilities.md#3d-shapes-that-need-meshloom).

## 3. Start and stop Studio

```sh
~/op-studio/bin/openphysics                # Linux, macOS
```

```powershell
& "$HOME\op-studio\Scripts\openphysics.exe"  # Windows
```

The browser opens `http://127.0.0.1:8765/workspace`. Use a current Chrome or Edge.
Keep the terminal open while you work; press **Ctrl+C** in it to stop Studio.

- Always open the same address. Browser recovery belongs to the exact address:
  `localhost` instead of `127.0.0.1`, or another port, starts with no recovery.
- Before starting again, wait until the terminal shows its prompt. If Studio is still
  running on the port, the second start exits and the browser shows the old server.

## 4. Two designs and a comparison

1. On **Choose a starting model**, select **Optical waveguide**. Until you choose one,
   the title reads *No model chosen*, the status bar *Choose a model to start*
   and the Study sequence is empty. The page's tab is **Library**.
2. In **Geometry**, set the core width to 600 nm and the height to 300 nm. A Width edit
   keeps the core centred (Left x becomes −300 nm) and a Height edit keeps its bottom
   on y = 0, so no **Centre on x = 0** is needed. The material is silicon and the
   wavelength 1550 nm; the step bar shows *4. Study · Ready to run* with **λ 1550 nm**
   beside it, which opens the wavelength field under **Physics › Optical modes** (as
   **Study → Edit wavelength** does).
3. Select **Run study**. The result shows the field and the effective index
   of two modes in the modes table (Mode, n_eff, Polarization, Loss), and the Study step reads *Run complete*. Type a **Run name**, for
   example *design A*, and press Enter: a named run is pinned, so new runs do not
   replace it (**Unpin this run** releases it; there is no separate Pin button).
   n_eff has 8 decimals everywhere; field plots and the point inspector use nm, like the
   inputs.
4. Back in **Geometry**, set the width to 700 nm and run again.
5. Open **Compare**. Runs A and B are chosen for you; below the two field plots a table
   matches their modes by field overlap: one row per matched mode, *A mode 1 ↔ B mode 1*, with
   both polarizations, the overlap, n_eff of A and B, Δn_eff (B − A) and Δ % of A, and each
   run's name, size and wavelength in its column header. A mode without a match says so and
   shows no Δn_eff.

## 5. Keep your work

- **File › Save** (Ctrl+S, or **Save** in the ribbon's Project group) writes one project file
  with every model of the tab: the inputs, all completed runs, their names and pins, and the comparison. Use it before
  you stop. The suggested name is the project's, `untitled-project.json` until you
  name the project. In Chrome and Edge the browser's save
  dialog asks where to save it, Messages reports *Saved to …*, and the next Save writes the
  same file without asking. In Firefox and Safari Studio asks for the file name and hands the
  file to your browser's Downloads (the browser may ask where to save it, or add “ (1)” if that
  name exists); Messages reports *Session file … sent to your browser's Downloads* and the
  title shows *<name> · downloaded time* until your next edit or run (its title text says the
  browser may have added “ (1)” to the file name). Studio remembers the
  name: the next **Save** downloads under it again without asking (the browser may add “ (1)”),
  and the title reads *<name> · changed since downloaded* after an edit. **File › Save As…** (Shift+Ctrl+S) chooses another name; see
  [File menu and file kinds](workspace.md#file-menu-and-file-kinds) for what each file holds. The footer repeats the title's save indicator; before a file save it reads *Not
  saved to a file · kept for recovery in this browser*.
  **File › Export › Model file…** keeps the model without results (`optical-waveguide.json`); **Export this run** in
  the Runs list writes one run to its own file.
- After a reload or a restart, the start page shows **Continue where you left off**.
  **Restore newest from this browser: …** brings back the last session kept in this
  browser, with its runs; **Open file…**, at the top of the Library, or **File › Open…** (Ctrl+O)
  opens a file, the copy that moves between computers. On a fresh page
  (default inputs, no runs) it opens at once; otherwise **Open saved session?** lists the
  runs and the comparison that come back and what is replaced. Messages names what was
  opened. The title then reads *Opened …* with the file name, or *Recovered from this
  browser* (with *(last sent to a file: … at time)* when one was saved, as history, and
  *; changed since* when the recovered work had changed after that save, or *not saved to a
  file* when none was saved), until your next change.
- If you restart Studio while the page is open, the page reconnects by itself. Select
  Run again if it asks you to.
- Every input and session file says its version, and this Studio reads version 6 and later. A file that uses newer
  settings is written in a later version, which an earlier Studio refuses. Files saved by a Studio from before the units
  and naming batch (versions 1 to 5) are refused with a message that names their version,
  and a browser draft from that Studio is not offered: enter the design again and save it.

## Tested platforms

Checked on Linux (Python 3.12.3, headless Chromium) on 2026-11-08 with 0.0.2 wheels
built from the repository: the plain `openphysics==0.0.2` install in a new environment
(15 s with downloads already cached), `openphysics --help`, the `openphysics` command
serving the workspace page, steps 4 and 5, **Ctrl+C**, a restart and recovery from the
start page, which restored the comparison unchanged. **macOS and Windows are not verified
for these steps yet**; earlier Windows checks are listed in the
[acceptance checklist](workspace_acceptance.md). On 2026-11-10, after the units and naming
batch moved the file versions and the capability check to version 6, steps 4 and 5, a restart
and the recovery were checked again on Linux with
`tools/studio_browser/studio_workspace_browser.mjs` against an installed simcase wheel
(headless Chrome), not through the `openphysics` installation above. On 2026-11-16, with the
files and the capability check at version 7, the same script passed on Linux against the source
tree (headless Chromium, Python 3.13), not an installed wheel. On 2026-11-20, with the
workbench layout (ribbon, Settings beside the model builder, study dock), it passed again on
Linux against an editable install of the source tree (headless Chromium, Python 3.12).
