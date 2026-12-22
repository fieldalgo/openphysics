# The first 15 minutes

**English** | [한국어](../locales/ko/pages/getting-started/first-15-minutes.md)

[Documentation home](../README.md) · [Getting started](index.md)

Install OpenPhysics from the repository, run one heat model from the command line,
open the same model in Studio, change a value and see the result change. The model is
a 30 mm × 20 mm plate with 280 K on its left side, 315 K on its right side and the
other two sides insulated, so the answer is known in advance: a linear temperature
from left to right and a uniform heat flux.

The packages are not on PyPI yet: install them from a clone of the repository.

## What was run

The Linux commands below were run on 2026-12-22 on Ubuntu 24.04 with Python 3.12.3,
in a fresh clone and a new virtual environment, and every output shown was copied
from that run. The macOS and Windows commands were **not run** for this page. CI
installs and tests the packages on those systems ([platform support](../overview.md#validation-and-platform-support)),
not these steps. Times are what this machine took: about 4 s to clone, 23 s to install
without pip's cache, under 1 s for the run.

## 1. Clone and install

You need Git and Python 3.12 or later.

Linux (run):

```bash
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -e packages/galerkin -e packages/galerkin-refsol -e packages/meshine -e packages/gmshio -e "packages/physmat[rii]" -e "packages/simcase[studio]" -e packages/sipi
```

macOS (not run): the same commands, with `python3` in place of `python3.12` if that
is your Python 3.12 or later.

Windows, PowerShell (not run):

```powershell
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
py -3.12 -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install -e packages/galerkin -e packages/galerkin-refsol -e packages/meshine -e packages/gmshio -e "packages/physmat[rii]" -e "packages/simcase[studio]" -e packages/sipi
```

Run every command below from the repository root, with the environment active.
Inside `packages/`, the package directories would shadow the installed packages.

## 2. Run the heat model from the command line

The model is [`examples/simcase/thermal_slab.json`](../../examples/simcase/thermal_slab.json).
Its physics entry reads:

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

```bash
python -m simcase validate examples/simcase/thermal_slab.json
python -m simcase run examples/simcase/thermal_slab.json -o heat_run
```

The run ends with:

```text
temperature: 280 K to 315 K
generated_heat_rate_per_depth 0 W/m; outward_heat_rate_per_depth 3.40882877481e-12 W/m
results written to heat_run/  (summary.json, log.txt, model.json, fields.npz)
```

Both commands also print two `I-DEFAULT-BOUNDARY` notes: the top and bottom sides have
no condition, so they are insulated. The heat leaving the plate balances to round-off
(3.4e-12 W/m) because nothing is generated inside it. `-o` needs a directory that does
not exist yet; choose a new one for each run.

Compare the saved field with the closed form, q_x = −k ΔT / L = −12.5 × 35 / 0.030 W/m²:

```bash
python -c "
import numpy as np
fields = np.load('heat_run/fields.npz')
print('temperature', fields['temperature'].min(), fields['temperature'].max(), 'K')
print('mean heat flux', fields['heat_flux'].mean(axis=0), 'W/m^2')
print('closed form qx', -12.5 * (315 - 280) / 0.030, 'W/m^2')
"
```

```text
temperature 280.0 315.0 K
mean heat flux [-1.45833333e+04  1.86618299e-11] W/m^2
closed form qx -14583.333333333334 W/m^2
```

The fields are in SI units: `summary.json` lists each array's unit and location.
[Steady heat documents](../packages/simcase/thermal_steady2d.md) describes every key.

## 3. Open it in Studio

```bash
python -m simcase.studio --no-browser
```

It prints `simcase studio at http://127.0.0.1:8765/`. Open that address in a browser.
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

## Next

- [What OpenPhysics can solve](../capabilities.md): every capability, and where it runs.
- [Steady heat in Studio](../packages/simcase/thermal_studio.md) and the
  [layered wall tutorial](../packages/simcase/layered_wall_tutorial.md) for your own heat model.
- [Analyse your own waveguide](../packages/simcase/waveguide_tutorial.md) for optical modes.
