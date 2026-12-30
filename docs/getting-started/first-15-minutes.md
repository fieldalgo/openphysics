# The first 15 minutes

**English** | [한국어](../locales/ko/pages/getting-started/first-15-minutes.md)

[Documentation home](../README.md) · [Getting started](index.md)

Install OpenPhysics from the repository, run one heat model from the command line,
open the same model in Studio, change a value and see the result change. The model is
a 30 mm × 20 mm plate with 280 K on its left side, 315 K on its right side and the
other two sides insulated, so the answer is known in advance: a linear temperature
from left to right and a uniform heat flux.

The packages are also on PyPI (`pip install openphysics`). This page installs from a clone of the repository
because it uses the example models there.

## How this page is checked

`tools/first_run_check.py` runs this page's commands as written, in a fresh clone of the
commit under test in a folder whose name holds a space and a non-ASCII letter, with a
fresh home folder and no user site-packages, and compares what they print with the
blocks below. On Linux it also follows sections 3 and 4 in a browser. Two CI jobs run it:

- **Platform installed packages / first-run**, with the pinned versions, part of every
  validation run: passed on Ubuntu 24.04 (with the Studio steps), macOS 15 and Windows
  Server 2022 (Windows PowerShell 5.1) on 2026-12-22.
- **Latest dependencies / first-run**, with the newest versions pip finds, daily and
  report-only, on Ubuntu 24.04 (with the Studio steps) and Windows Server 2022: no run yet
  on 2026-12-22.

The Studio steps (sections 3 and 4) are checked on Linux only.

The times quoted below are from a run by hand on 2026-12-22 (Ubuntu 24.04, Python
3.12.3): about 4 s to clone, 23 s to install without pip's cache, under 1 s for the run.

## 1. Clone and install

You need Git and Python 3.12 or later.

Linux and macOS:

<!-- first-run: install-posix linux,macos -->
```bash
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -e packages/galerkin -e packages/galerkin-refsol -e packages/meshine -e packages/gmshio -e "packages/physmat[rii]" -e "packages/simcase[studio]" -e packages/sipi
```

If your Python 3.12 or later is called `python3` (`python3 --version`), use that name in
the third line.

Windows, PowerShell:

<!-- first-run: install-windows windows -->
```powershell
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
py -3.12 -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install -e packages/galerkin -e packages/galerkin-refsol -e packages/meshine -e packages/gmshio -e "packages/physmat[rii]" -e "packages/simcase[studio]" -e packages/sipi
```

This installs everything but `meshloom`, the 3D mesher (add it with `pip install meshloom`, or build it from the
checkout with a Rust toolchain). This page does not use it; [most 3D shapes do](../capabilities.md#3d-shapes-that-need-meshloom).

Run every command below from the repository root, with the environment active. They
are the same in bash and in PowerShell.
Inside `packages/`, the package directories would shadow the installed packages.

## 2. Run the heat model from the command line

The model is [`examples/simcase/thermal_slab.json`](../../examples/simcase/thermal_slab.json).
Its physics entry reads:

<!-- first-run: show -->
```json
"heat1": {
  "type": "thermal.steady2d",
  "thermal_conductivity": "12.5 W/(m K)",
  "heat_source_density": "0 W/m^3",
  "prescribed_temperature": {
    "left": "280 K",
    "right": "315 K"
  }
}
```

Check it, then run it:

<!-- first-run: run linux,macos,windows -->
```bash
python -m simcase validate examples/simcase/thermal_slab.json
python -m simcase run examples/simcase/thermal_slab.json -o heat_run
```

The run ends with:

<!-- first-run: run-output -->
```text
temperature: 280 K to 315 K
generated_heat_rate_per_depth 0 W/m; outward_heat_rate_per_depth 3.40882877481e-12 W/m
heat through the boundary: 291.667 W/m in, 291.667 W/m out
results written to heat_run/  (summary.json, log.txt, model.json, fields.npz)
```

Both commands also print two `I-DEFAULT-BOUNDARY` notes: the top and bottom sides have
no condition, so they are insulated. `outward_heat_rate_per_depth` is what leaves
less what enters: it is round-off (3.4e-12 W/m) because nothing is generated inside the plate. The heat that crosses it,
291.667 W/m, is the closed form below times the height of 0.020 m. `-o` needs a directory that does
not exist yet; choose a new one for each run.

Compare the saved field with the closed form, q_x = −k ΔT / L = −12.5 × 35 / 0.030 W/m²:

<!-- first-run: compare linux,macos,windows -->
```bash
python -c "import numpy as np; f = np.load('heat_run/fields.npz'); print('temperature', f['temperature'].min(), f['temperature'].max(), 'K'); print('mean heat flux', f['heat_flux'].mean(axis=0), 'W/m^2'); print('closed form qx', -12.5 * (315 - 280) / 0.030, 'W/m^2')"
```

<!-- first-run: compare-output -->
```text
temperature 280.0 315.0 K
mean heat flux [-1.45833333e+04  1.86618299e-11] W/m^2
closed form qx -14583.333333333334 W/m^2
```

The fields are in SI units: `summary.json` lists each array's unit and location.
[Steady heat documents](../packages/simcase/thermal_steady2d.md) describes every key.

## 3. Open it in Studio

<!-- first-run: studio linux -->
```bash
python -m simcase.studio --no-browser
```

It prints:

<!-- first-run: studio-output -->
```text
simcase studio at http://127.0.0.1:8765/
```

Open that address in a browser.
Studio is a local tool: keep it off untrusted networks.

1. Click **Open…** and choose `examples/simcase/thermal_slab.json`. The status at the
   top right reads *steady thermal valid*.
2. Click **Validate**, then **Run**. The run took about 0.6 s; the status reads
   *steady thermal result ready*.
3. Open the **Results** tab. The temperature runs from 280 K (blue, left) to 315 K
   (orange, right), and the table beside it repeats the heat rates of the command line.
4. In **thermal field**, choose **qx (W/m², cells)**: every cell holds
   −14583.33 W/m², the closed-form value of section 2.

## 4. Change a value and see the result

1. Open the **JSON** tab and change `"315 K"` to `"350 K"`.
2. Click **Apply JSON**, then **Validate** and **Run**.
3. In **Results**, the temperature now runs from 280 K to 350 K and qx is
   −29166.67 W/m²: twice the temperature difference, twice the heat flux.

**Download JSON** saves the edited document; `python -m simcase run` runs it the same
way as in step 2. Stop Studio with Ctrl+C in its terminal.

This page edits optical modes and heat in 2D. **Open…** offers a document of any other type, such as most of
`examples/simcase`, to the workspace (`http://127.0.0.1:8765/workspace`), which runs it or says that
`python -m simcase run` does.

## If something fails

Each message below was reproduced, on Linux unless said otherwise.

- **No `venv` module (Debian, Ubuntu).** `python3.12 -m venv .venv` prints:

  <!-- first-run: show -->
  ```text
  The virtual environment was not created successfully because ensurepip is not
  available.  On Debian/Ubuntu systems, you need to install the python3-venv
  package using the following command.

      apt install python3.12-venv
  ```

  Install that package (with `sudo`), delete `.venv` and create it again.
- **Python older than 3.12.** The install stops with:

  <!-- first-run: show -->
  ```text
  ERROR: Package 'galerkin' requires a different Python: 3.11.18 not in '>=3.12'
  ```

  Create the environment with Python 3.12 or later.
- **No compiler.** None is needed: every dependency installs from a wheel (the install
  succeeds with `--only-binary=:all:`).
- **A proxy pip cannot reach.** pip retries five times, then fails:

  <!-- first-run: show -->
  ```text
  WARNING: Retrying (Retry(total=4, connect=None, read=None, redirect=None, status=None)) after connection broken by 'ProxyError('Cannot connect to proxy.', ...)'
  ERROR: Could not find a version that satisfies the requirement setuptools>=77 (from versions: none)
  ```

  Set `HTTPS_PROXY` to your proxy, or ask whoever runs your network for its address.
- **A folder name with spaces or non-ASCII letters** works: the check runs in such a folder.
- **Port 8765 already in use** (a Studio still running, or another program):

  <!-- first-run: show -->
  ```text
  ERROR:    [Errno 98] error while attempting to bind on address ('127.0.0.1', 8765): address already in use
  ```

  Stop the other Studio, or start this one with `--port 8766` and open that port.
- **Windows: running scripts is disabled.** Under the Restricted execution policy (the
  default on Windows client editions), `.venv\Scripts\Activate.ps1` is refused. Captured
  on the CI runner with a test script:

  <!-- first-run: show -->
  ```text
  File D:\a\_temp\probe.ps1 cannot be loaded because running scripts is disabled on this system. For more information, 
  see about_Execution_Policies at https:/go.microsoft.com/fwlink/?LinkID=135170.
  ```

  The check runs the page under the RemoteSigned policy, which allows it:
  `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`, then open a new PowerShell.

## Next

- [What OpenPhysics can solve](../capabilities.md): every capability, and where it runs.
- [Steady heat in Studio](../packages/simcase/thermal_studio.md) and the
  [layered wall tutorial](../packages/simcase/layered_wall_tutorial.md) for your own heat model.
- [Analyse your own waveguide](../packages/simcase/waveguide_tutorial.md) for optical modes.
