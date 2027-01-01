# Third-party software, data and references

**English** | [한국어](locales/ko/pages/third-party.md)

OpenPhysics code and documentation are Apache-2.0 ([LICENSE](../LICENSE),
[NOTICE](../NOTICE)). This page lists every third-party component the
repository uses, how it is used, and under which terms. The Apache-2.0 license
does not relicense any of them.

The machine-readable inventory is
[`tools/third_party_licenses.json`](../tools/third_party_licenses.json).
`tools/check_licenses.py` compares it with the installed metadata and file lists
of each validation environment (see [Automated check](#automated-check)).

## How a component is used

| Use | Meaning |
|---|---|
| runtime | Base requirement of a package; imported at run time. Installed separately by pip, never bundled. |
| optional | Non-test extra (`simcase[studio]`, `simcase[export]`, `physmat[rii]`, plotting extras). Python libraries in it meet the runtime terms here. A GPL program that an extra installs (`gmshio[gmsh]`) is an external process instead. |
| test | Test-only extras (`test`, and `crosscheck` for reference-tool comparisons) or test-only tools; not needed by users. |
| tool | CI build, packaging or upload tool; never imported by package code. |
| external process | Separately installed program run as a separate process; only its output files are read. Its Python module, if it has one, is never imported by package code. |
| bundled | Native library, statically linked code, font or runtime file that a third-party wheel's publisher ships inside that wheel. |
| data | Numbers or records reproduced in or fetched by the repository. |
| browser-served | Third-party file copied unmodified into a first-party package, shipped in its wheel and sdist and sent by Studio to the browser. See [browser-served files](#browser-served-files). |
| source-built executable | Program that a user or CI builds from a pinned third-party source by a script of this repository, statically linking that source; released as the platform wheels of its own distribution, and shipped in no other. See [source-built executable](#source-built-executable). |

## License policy

This is a project policy, not legal advice. License terms are judged at three
levels.

1. **What this repository creates, copies, builds, links or distributes**: the
   source tree, the sdists and wheels of its packages (package code, README,
   LICENSE, NOTICE and build files; tests, docs and examples are not shipped),
   and CI artifacts. They
   are original Apache-2.0 work apart from the third-party data recorded under
   [data and published numbers](#data-and-published-numbers) (CC0-1.0
   refractive-index tables embedded in physmat, published benchmark numbers in
   galerkin-refsol), which keeps its own terms, and the unmodified three.js files
   listed under [browser-served files](#browser-served-files), which keep their
   MIT license. No other third-party source code is copied into the repository,
   and the distributions declare their dependencies without including them. Of the packages, only `meshloom`
   contains compiled code (the CAD worker's wheels hold an executable; see [source-built executable](#source-built-executable)):
   its wheels hold one Rust extension module that statically links PyO3, its
   small dependencies and the Rust standard library, all under permissive
   licenses, with no third-party C or C++ code. Their license texts ship in
   `THIRD_PARTY_NOTICES`, which `tools/build_meshloom_notices.py` generates from
   Cargo and the toolchain's sources and checks in CI; it refuses any component
   without a permissive license. The wheels also carry, in `.dist-info/sboms`, the
   CycloneDX SBOM the same script writes (`packages/meshloom/meshloom-kernel.cyclonedx.json`):
   the linked crates with their Cargo.lock SHA-256 and the standard library, with no time,
   serial number or local path, in place of the one maturin would generate.
   `check_distributions.check_wheel` requires it byte-identical to the checkout and listing
   exactly the notices' components under the same licenses.
2. **Each dependency, by the license its own distribution declares**: base
   requirements, extras, test and tool dependencies, including transitive ones.
   - Permissive licenses are the default.
   - Weak copyleft (LGPL, MPL, CeCILL-C) is acceptable at most in optional
     extras, test extras and tools, installed separately and unmodified. It is
     never a base requirement, and OpenPhysics never modifies, copies or
     statically links it or loads it directly from its own code (ctypes, cffi
     or compiled extensions).
   - MPL-2.0 alone may also be a base requirement or a file served to a
     browser, if it stays unmodified and in its own files (never merged into a
     file with OpenPhysics code), its notice and exact source location are
     published, and it is not marked "Incompatible With Secondary Licenses".
     MPL-2.0 copyleft applies per file, so this places no terms on OpenPhysics
     code (MPL-2.0 sections 1.7, 3.2 and 3.3).
   - This repository is currently stricter than both rules above: runtime
     and optional dependencies are all permissive and the
     [automated check](#automated-check) keeps them so, and the `crosscheck`
     test extra installs only permissive reference tools.
   - GPL programs run only as separate processes: as external reference tools,
     or as the backend of an optional extra (`gmshio[gmsh]`). They are never
     imported, linked or bundled, and their source is neither read nor copied.
   - AGPL and other network-copyleft licenses (SSPL, EUPL, OSL and similar) are
     not used by the packages, their CI or any hosted service. They are run, if
     at all, only as separately executed reference tools in private research
     repositories.
   - A license with a runtime exception, such as
     `GPL-3.0-or-later WITH GCC-exception-3.1`, is judged by the exception's
     terms, which are recorded. For a dual license, the option relied on is
     recorded (FreeType: the FreeType License, FTL).
3. **Components bundled inside separately installed third-party wheels**: native
   libraries, statically linked code, fonts and redistributable runtimes that a
   wheel's publisher ships inside it. They are part of that publisher's
   distribution and covered by its notices. They are recorded and reviewed in
   [bundled components](#bundled-components), not banned. OpenPhysics does not
   modify, rebuild, relink, copy or redistribute them, and its package code
   reaches them only through the owning package's public Python API. The one
   recorded exception is a CI diagnostic, `tools/report_numeric_runtime.py`:
   it loads numpy's bundled OpenBLAS with ctypes only to read its kernel name
   for the job log (on Linux this also loads the bundled GCC runtime and
   libquadmath). It is not package code; only its text report is kept with the
   CI results. A wheel whose main purpose is to expose a bundled copyleft
   library's API (a thin binding) is reviewed as if OpenPhysics depended on
   that library directly. A bundled library that loads into the same process
   as OpenPhysics is never plain GPL: GPL code there needs a runtime exception
   (the GCC exception) or another license option (FreeType's FTL). Only a
   separate-process tool such as Gmsh may bundle GPL libraries.

Running software on a server is not distribution, but JavaScript, CSS, fonts and
WebAssembly sent to a browser are. The only third-party files Studio sends to a
browser are the unmodified, permissively licensed files listed under
[browser-served files](#browser-served-files), with their license text, from
Studio's own server (no CDN). OpenPhysics distributes no third-party
binaries. Before anything that contains third-party binaries is distributed
(container or virtual-machine images, installers, frozen applications,
wheelhouses or wheel mirrors, browser-based Python sites, customer deliveries),
it needs a redistribution checklist and legal review: complete license texts and
notices, corresponding source or a written offer for LGPL and GPL components,
LGPL libraries kept replaceable, and terms that permit modification and reverse
engineering for debugging.

## Python distributions

Version ranges are the package requirements; the exact CI versions are pinned in
`tools/requirements-py312-linux.txt` (Linux) and
`tools/requirements-py312-windows-thermal.txt` (installed-platform checks).

### Runtime

| Distribution | Required by (range) | SPDX | Notes |
|---|---|---|---|
| `numpy` | all except openphysics (`>=1.26`) | BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0 (2.6.0 declares it without Zlib: it no longer ships libdivide) | Wheels bundle OpenBLAS and GCC runtime libraries, including libquadmath (LGPL-2.1-or-later, not covered by the GCC exception): separate shared libraries on Linux and on macOS before 14, none on macOS 14 and later (Apple Accelerate is used), and on Windows an OpenBLAS DLL with the GCC runtime statically linked, plus `msvcp140.dll`. See [bundled components](#bundled-components) |
| `scipy` | galerkin, galerkin-refsol, meshine, physmat, simcase (`>=1.11.2`) | BSD-3-Clause | Wheels bundle GCC runtime libraries, including libquadmath (LGPL-2.1-or-later), as shared libraries on Linux and every macOS version, with OpenBLAS except on macOS 14 and later. On Windows the GCC runtime is static in the OpenBLAS DLL and in one extension module. Qhull is statically linked. See [bundled components](#bundled-components) |
| `shapely` | simcase, sipi (`>=2.0.2`) | BSD-3-Clause | Wheels bundle GEOS (LGPL-2.1) as separate shared libraries on Linux, macOS and Windows, loaded dynamically by shapely's own extension modules; Windows wheels also bundle `msvcp140.dll`. OpenPhysics calls only shapely's Python API and redistributes neither. See [bundled components](#bundled-components) |
| `matplotlib` | simcase and plotting extras (`>=3.8`) | LicenseRef-Matplotlib | PSF-based permissive license agreement. Extension modules statically include FreeType (FTL OR GPL-2.0-or-later, used under the FTL), HarfBuzz, libraqm, SheenBidi and Qhull; data files include fonts under OFL-1.1, BaKoMa and Bitstream Vera terms |
| `contourpy`, `cycler`, `kiwisolver` | matplotlib | BSD-3-Clause | |
| `fonttools`, `pyparsing`, `six` | matplotlib | MIT | |
| `pillow` | matplotlib | MIT-CMU | Bundles image, font and compression libraries under permissive terms (FreeType: FTL OR GPL-2.0-or-later, used under the FTL): shared libraries on Linux and macOS, statically linked on Windows |
| `packaging` | matplotlib | Apache-2.0 OR BSD-2-Clause | |
| `python-dateutil` | matplotlib | Apache-2.0 AND BSD-3-Clause | From 4.0.0 the metadata declares only BSD-3-Clause; the LICENSE file still grants both, so the inventory keeps both (`metadata_spdx`) |
| `tzdata` | python-dateutil (from 4.0.0) | Apache-2.0 | Time zone data files only |
| `array-api-compat` | galerkin (`>=1.15`) | MIT | Pure Python; lets one implementation run on NumPy, JAX and PyTorch arrays (`galerkin.core.backend`) |

### Optional extras

| Distribution | Extra | SPDX |
|---|---|---|
| `fastapi` | `simcase[studio]` (`>=0.109.1`) | MIT |
| `uvicorn` | `simcase[studio]` (`>=0.20`) | BSD-3-Clause |
| `galerkin[amg]` (so `pyamg`) | `simcase[studio]`, except on Linux aarch64, Windows ARM64 and Python 3.15 (no PyAMG wheel) | MIT (`pyamg`) |
| `starlette`, `idna` | fastapi | BSD-3-Clause |
| `click` | uvicorn | BSD-3-Clause |
| `pydantic`, `pydantic-core`, `annotated-types`, `annotated-doc`, `typing-inspection`, `anyio`, `h11` | fastapi, uvicorn | MIT |
| `typing-extensions` | fastapi, pydantic | PSF-2.0 |
| `opentelemetry-api` | fastapi | Apache-2.0 |
| `pyyaml` | `physmat[rii]` | MIT |
| `meshio` | `simcase[export]` (`>=5.3,<6`) | MIT |
| `rich`, `markdown-it-py`, `mdurl` (and `pygments`, BSD-2-Clause) | meshio | MIT |
| `mcp` | `simcase[mcp]` (`>=2.3,<3`) | MIT |
| `mcp-types`, `jsonschema`, `pyjwt` | mcp | MIT |
| `httpx2` | mcp | BSD-3-Clause AND MIT (`httpx2/_sse.py`, derived from httpx-sse; before 2.18.4 the metadata declares only BSD-3-Clause) |
| `sse-starlette` | mcp | BSD-3-Clause |
| `python-multipart` | mcp | Apache-2.0 |
| `httpcore2` | httpx2 | BSD-3-Clause |
| `truststore` | httpx2 | MIT |
| `referencing`, `jsonschema-specifications`, `attrs` | jsonschema | MIT |
| `rpds-py` | referencing | MIT |
| `cryptography` | pyjwt (`crypto`) | Apache-2.0 OR BSD-3-Clause |
| `cffi` (MIT-0), `pycparser` (BSD-3-Clause) | cryptography | see [CI tools](#ci-tools) |
| `pywin32` | mcp, Windows only | BSD-3-Clause AND Python-2.0 AND MIT (metadata: PSF); bundled components below |
| `jax`, `jaxlib` | `galerkin[jax]` (`>=0.12.0.1`) | Apache-2.0 |
| `ml-dtypes` | jax | Apache-2.0 |
| `opt-einsum` | jax | MIT |
| `torch` | `galerkin[torch]` (`>=2.14.1`) | Apache-2.0 AND Apache-2.0 WITH LLVM-exception AND BSD-2-Clause AND BSD-3-Clause AND BSL-1.0 AND ISC AND MIT AND Zlib (2.15.0; the pinned 2.14.1 declares it without ISC and Zlib) |
| `filelock` | torch | MIT |
| `networkx`, `jinja2`, `fsspec` | torch | BSD-3-Clause |
| `markupsafe` | jinja2 | BSD-3-Clause |
| `sympy`, `mpmath` | torch | see [Test](#test) |
| `pyamg` | `galerkin[amg]` (`>=5.4.1,<6`) | MIT | AMG preconditioner of the steady 3D heat iteration and of the static 3D elastic iteration (`preconditioner="amg"`) and the smoothed-aggregation cycles of the 3D magnetostatic and eddy-current iterations (`solver="hx-pcg"`). Wheels for Linux x86_64, macOS and Windows x86_64 only; no license file in the wheels (text below) |

`pydantic-core` statically links Rust crates under MIT, Apache-2.0,
Unlicense OR MIT and Unicode-3.0 (icu_normalizer); its wheel carries only its
own MIT license. `pyyaml` statically includes libyaml (MIT).

`simcase[mcp]` holds the dependencies of the [simcase MCP server](packages/simcase/mcp_server.md). The SDK it installs also
brings an HTTP stack (`httpx2`, `sse-starlette`, `pyjwt`, with `starlette` and `uvicorn`
from the Studio rows above) that the stdio server does not use. CI pins `mcp` 2.3.0 and
installs it with the validation pins: in the Linux jobs (source tests and installed-wheel tests) and in the
report-only Platform tests on macOS and Windows, which also run the MCP server's tests on their own. On
Windows the pins add `pywin32` 312 (required by `mcp`) and `pywin32-ctypes` 0.2.3 (required by `keyring`).
`pywin32` is in the inventory, reviewed by hand from the 311 and 312 wheels; the license check sees it only in
the Platform tests' report-only license step. Its wheel
also carries `adodbapi`, a pure-Python package under LGPL-2.1-or-later that neither
OpenPhysics nor the MCP SDK imports.

CI installs the CPU build of `torch` from `download.pytorch.org/whl/cpu`, and its
bundled libraries are recorded for that wheel. On Linux the PyPI `torch` wheel
instead requires NVIDIA CUDA packages (`cuda-toolkit`, `nvidia-*-cu13`); they are
torch's own dependencies and are neither installed by CI nor listed here.


The `pyamg` wheels (5.4.1) carry no license file; the MIT text from its sdist
(`LICENSE.txt`) is reproduced here. Their native files are PyAMG's own extension
modules (`pyamg/amg_core`), linked to the system C++ runtime; no other shared
library is bundled on Linux x86_64, macOS or Windows x86_64. There are no wheels
for Linux aarch64, Windows ARM64 or Python 3.15, where `galerkin[amg]` would build from source
and the default preconditioner remains available.

```text
The MIT License (MIT)

Copyright (c) 2008-2015 PyAMG Developers

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

### Test

| Distribution | Reached through | SPDX | Notes |
|---|---|---|---|
| `pytest`, `iniconfig`, `pluggy` | `test` extras | MIT | |
| `pygments` | pytest | BSD-2-Clause | |
| `colorama` | pytest, click (Windows only) | BSD-3-Clause | |
| `httpx`, `httpcore` | `simcase[test]` | BSD-3-Clause | |
| `certifi` | httpx, requests | MPL-2.0 | CA bundle used unmodified (certifi's bundle is itself derived from Mozilla's); test and tool only |
| `scikit-rf` | `sipi[test]` (`==2.2.0`) | BSD-3-Clause | Network/Touchstone reference only. Wheel/sdist omit LICENSE.txt; exact v2.2.0 tag text verified. Not a shipped/runtime dependency |
| `pandas` | scikit-rf, CI 3.0.3 | BSD-3-Clause | Test-only; exact sdist license and vendored permissive notices checked; not redistributed |
| `scikit-fem` | `galerkin[crosscheck]` (`>=12,<13`) | BSD-3-Clause | Reference tool for [solver comparisons](reference-comparisons.md); pure Python, needs only numpy and scipy |
| `symfem` | `galerkin[crosscheck]` (`==2025.12.0`) | MIT | Exact element definitions for [element comparisons](reference-comparisons.md#element-definitions); pure Python. Its wheel metadata has no license field; the MIT text ships as its license file |
| `sympy` | symfem | BSD-3-Clause AND MIT | Pure Python. Metadata says BSD; the license file adds code from Diofant, multipledispatch and PyDy (BSD-3-Clause) and latex2sympy (MIT) |
| `mpmath` | sympy | BSD-3-Clause | Pure Python |
| `appdirs` | symfem | MIT | Pure Python |
| `wavebit` | CI pin (`==0.0.6`); not a requirement or extra of any package here | Apache-2.0 AND MIT | FieldAlgo's RCWA and FDTD engine, a separate distribution. `simcase.geometry_wavebit` imports it only when [`rcwa_stack`](packages/simcase/geometry_wavebit.md) is called, and its tests run against it. Pure Python; needs numpy, scipy and array-api-compat. MIT parts per `LICENSE.meent`, `LICENSE.fmmax` and `NOTICE` in the wheel |

First-party test extras also require `galerkin-refsol`, `meshine` and `gmshio`,
which are Apache-2.0 packages of this repository.

### CI tools

| Distribution | Purpose | SPDX |
|---|---|---|
| `build`, `pyproject-hooks`, `wheel`, `setuptools`, `pip` | Build and install distributions | MIT |
| `maturin` | Build meshloom's compiled kernel; not shipped | MIT OR Apache-2.0 |
| `uv` | Install the pinned environment of the source tests, from its own folder; not shipped | MIT OR Apache-2.0 |
| `twine`, `id`, `readme-renderer`, `requests`, `requests-toolbelt`, `rfc3986` | `twine check --strict` | Apache-2.0 |
| `docutils` | README rendering in twine | LicenseRef-Public-Domain AND BSD-2-Clause AND 0BSD (its GPL classifier covers files that are not in the wheel) |
| `nh3`, `rich`, `markdown-it-py`, `mdurl`, `keyring`, `jaraco-classes`, `jaraco-context`, `jaraco-functools`, `more-itertools`, `jeepney`, `urllib3`, `charset-normalizer` | twine dependencies | MIT |
| `cffi` | cryptography | MIT-0 |
| `cryptography` | secretstorage | Apache-2.0 OR BSD-3-Clause |
| `secretstorage`, `pycparser` | keyring, cffi | BSD-3-Clause |
| `pywin32-ctypes` | keyring (Windows only) | BSD-3-Clause |

pip vendors a copy of certifi's CA bundle (MPL-2.0), used unmodified. pip and
setuptools also ship Windows launcher executables, and cryptography, cffi and
nh3 statically link native code (OpenSSL, libffi, Rust crates including two
under MPL-2.0); see [bundled components](#bundled-components). The `uv` executable
statically links Rust crates, four of them under MPL-2.0 (one of these offers
LGPL-3.0-or-later instead), as the SBOM in its wheel lists.

## Bundled components

What the third-party wheels pinned in CI ship inside themselves (policy level 3).
Survey basis: CPython 3.12 wheels of the versions pinned in
`tools/requirements-py312-linux.txt`, on the platforms CI tests (manylinux x86_64,
macOS 14 arm64, Windows amd64), covering runtime, optional, test and tool
wheels. Tool wheels that only the Linux job installs (cryptography, cffi, nh3)
were read on manylinux x86_64 only. The numpy and scipy wheels for macOS
before 14 and the macOS x86_64 wheels of numpy, scipy, shapely, matplotlib and
pillow were also listed. Static linkage was read from the Linux, macOS arm64
and Windows binaries without running them. Header-only libraries and compiler
support code built into extension modules (pybind11 in contourpy and
matplotlib; Cython and mypyc output in fonttools and charset-normalizer) are
not listed. Wheels for other platforms, Python versions or package versions can
differ.

Not surveyed: Linux aarch64, musllinux, Windows arm64, 32-bit Windows (win32),
CPython versions other than 3.12, and versions inside the declared ranges other
than the pins. The packages require Python 3.12 or later with no upper bound;
the pinned numpy, scipy and shapely also publish cp313 to cp315 wheels.

| Wheel | Component | License (SPDX) | Platforms and linkage |
|---|---|---|---|
| `numpy` | OpenBLAS with LAPACK | BSD-3-Clause, BSD-3-Clause-Open-MPI | Shared library on Linux (`numpy.libs/`) and macOS before 14 (`numpy/.dylibs/`); DLL on Windows (`numpy.libs/`). Not bundled on macOS 14 and later, where numpy uses Apple Accelerate |
| | GCC runtime: libgfortran, and libgcc_s on macOS | GPL-3.0-or-later WITH GCC-exception-3.1 | Shared libraries on Linux and macOS before 14; from 2.6.0 statically linked into OpenBLAS there. On Windows statically linked into the OpenBLAS DLL, as the wheel's notice states |
| | libquadmath | LGPL-2.1-or-later; the GCC exception does not cover it | Shared library on Linux and macOS before 14, up to 2.5.4; the notice of 2.6.0 no longer names it. The wheel's notice names the license with a URL but does not include the LGPL text. On Windows it was not found in the stripped DLL, which is inconclusive |
| | winpthreads | MIT AND BSD-3-Clause | Windows: statically linked into the OpenBLAS DLL; not named in the wheel's notice |
| | Microsoft C++ runtime `msvcp140.dll` | Microsoft redistributable terms | Windows: separate DLL; the wheel carries no notice for it before 2.6.0 |
| `scipy` | OpenBLAS with LAPACK | BSD-3-Clause, BSD-3-Clause-Open-MPI | Shared library on Linux (`scipy.libs/`) and macOS before 14 (`scipy/.dylibs/`); DLL on Windows. Not bundled on macOS 14 and later (Apple Accelerate) |
| | GCC runtime: libgfortran, and libgcc_s on macOS | GPL-3.0-or-later WITH GCC-exception-3.1 | Shared libraries on Linux (two libgfortran builds) and every macOS version. On Windows statically linked into the OpenBLAS DLL and into the `scipy/odr/__odrpack` extension module; the notice mentions only the DLL |
| | libquadmath | LGPL-2.1-or-later | Shared library on Linux (two copies) and every macOS version. On Windows `scipy/odr/__odrpack` very likely contains it statically (byte-level match, not confirmed by symbols); the notice does not mention it |
| | winpthreads | MIT AND BSD-3-Clause | Windows: statically linked into the OpenBLAS DLL and several extension modules |
| | Qhull | Qhull | All platforms: statically linked into `scipy/spatial` |
| `shapely` | GEOS | LGPL-2.1 (the notice states no "or later" option) | Separate shared libraries `geos` and `geos_c` on Linux (`shapely.libs/`), macOS (`shapely/.dylibs/`) and Windows (`shapely.libs/`), loaded by shapely's extension modules. Built by shapely from the upstream release without patches; wheel repair tools rename the files and rewrite their library paths. `LICENSE_GEOS` includes the full LGPL-2.1 text but no GEOS copyright line |
| | `msvcp140.dll` | Microsoft redistributable terms | Windows: separate DLL, notice in `LICENSE_win32` |
| `matplotlib` | FreeType | FTL OR GPL-2.0-or-later; used under the FTL | All platforms: statically linked into `ft2font` |
| | HarfBuzz, libraqm, SheenBidi | MIT-Modern-Variant, MIT, Apache-2.0 | All platforms: statically linked into `ft2font` |
| | Qhull | Qhull | All platforms: statically linked into `_qhull` |
| | Fonts and font metrics | OFL-1.1 (STIX, Last Resort), BaKoMa Fonts Licence, Bitstream Vera terms (DejaVu), Adobe terms (AFM files) | Data files |
| `pillow` | libjpeg-turbo, libpng, libtiff, libwebp (with sharpyuv, mux and demux), OpenJPEG, Little CMS, libavif (with aom, dav1d and libyuv), Brotli, liblzma, zstd (Linux) or zlib-ng (macOS), FreeType, HarfBuzz, libxcb, libXau | Permissive, as stated in the wheel's notice; FreeType is FTL OR GPL-2.0-or-later, used under the FTL | 18 shared libraries on Linux (`pillow.libs/`) and macOS (`PIL/.dylibs/`); statically linked on Windows. The xz section's LGPL and GPL text covers command-line tools that are not included; the bundled liblzma (xz 5.8.4) is 0BSD upstream, although the notice keeps the older public-domain wording. FriBiDi (LGPL) is not bundled; Pillow loads it at run time only if the system provides it |
| `pydantic-core` | Rust crates (pyo3, regex, serde_json, icu_normalizer and others) | MIT, Apache-2.0, Unlicense OR MIT, Unicode-3.0 | Statically linked; the wheel carries only pydantic-core's own license |
| `rpds-py` | Rust crates (rpds, archery, pyo3, triomphe and others) | MIT, MIT OR Apache-2.0 | Statically linked; the wheel carries only rpds-py's own license and an SBOM |
| `pywin32` | its own DLLs (`pythoncom3*.dll`, `pywintypes3*.dll`, `perfmondata.dll`) | BSD-3-Clause | Windows only; separate DLLs loaded by its extension modules |
| `pywin32` | `PyISAPI_loader.dll` (ISAPI loader for IIS) | LicenseRef-pywin32-isapi | Windows only; copyright Blackdog Software, no separate license text; never loaded by OpenPhysics |
| `pywin32` | Scintilla (`scintilla.dll`) | LicenseRef-Scintilla (HPND-style notice) | Windows only; Pythonwin's editor; notice shipped by 312, not by 311 |
| `pywin32` | Microsoft MFC runtime (`mfc140u.dll`) | LicenseRef-MSVC-Redistributable | Windows only; 311 wheel only; loaded by Pythonwin |
| `pywin32` | MAPIStubLibrary | MIT | Windows only; statically linked into the mapi extension module |
| `pywin32` | `adodbapi` (pure Python) | LGPL-2.1-or-later | Windows only; not imported by OpenPhysics or the MCP SDK |
| `pyyaml` | libyaml | MIT | Statically linked into `_yaml` |
| `pip` | certifi CA bundle | MPL-2.0 | Vendored data file, used unmodified |
| | Windows launcher executables (`pip/_vendor/distlib/t*.exe`, `w*.exe`) | BSD-2-Clause (distlib's `PC/launcher.c`) | Installed on every OS, run only on Windows; they import no C runtime DLL. The wheel carries distlib's PSF-2.0 license text but not the launcher's BSD notice |
| `setuptools` | Windows launcher executables (`setuptools/cli*.exe`, `gui*.exe`) | MIT (setuptools' `launcher.c`) | Installed on every OS, run only on Windows; they load the Microsoft C runtime (`VCRUNTIME140.dll`, Universal CRT) from the system |
| `cryptography` | OpenSSL 4.0.3 | Apache-2.0 | Linux job only: statically linked into the `_rust` extension module (the wheel's SBOM records a `no-shared` build) |
| `jaxlib` | BoringSSL, gRPC, Abseil, Protocol Buffers, Eigen, LLVM, oneDNN and the other components its `LICENSE.txt` reproduces | Apache-2.0 for jaxlib's own modules; statically contained components under their own permissive terms, Eigen MPL-2.0 (file-level weak copyleft, compiled and shipped by jaxlib's publisher) | Linux job only (`galerkin[jax]`): statically linked into jaxlib's own modules (`jaxlib/*.so`, including `cpu/` and `mlir/_mlir_libs/`); no separately built third-party library. Read from jaxlib 0.12.0.1 |
| `torch` | Third-party code reproduced in `dist-info/licenses/third_party/`; GNU libgomp; from 2.15.0, GNU libgfortran | torch's declared expression; libgomp and libgfortran GPL-3.0-or-later WITH GCC-exception-3.1 | Linux job only (`galerkin[torch]`, CPU wheel): static in torch's own `torch/lib/lib*.so`; libgomp and libgfortran as separate shared libraries. Read from torch 2.14.1+cpu and 2.15.0+cpu (`torch/lib/`: torch's own libraries, four of them test or example libraries, `libgomp.so.1` and, from 2.15.0, `libgfortran.so.5`). No torch library lists `libgfortran.so.5` as a dependency, the wheel carries no notice for it, and the `libquadmath.so.0` it needs is not bundled |
| | Rust crates (pyo3, asn1, the openssl bindings and others) | Mostly MIT OR Apache-2.0; also BSD-3-Clause, Unicode-3.0 (unicode-ident) and Apache-2.0 OR GPL-2.0-only (self_cell, used under Apache-2.0) | Statically linked; listed in the wheel's CycloneDX SBOM |
| `cffi` | libffi | MIT | Linux job only: statically linked into `_cffi_backend`; the wheel carries only cffi's own MIT-0 license |
| `nh3` | Rust crates (ammonia, html5ever, ICU4X and others) | Mostly MIT OR Apache-2.0 or MIT; Unicode-3.0 (ICU4X); MPL-2.0 (cssparser, dtoa-short) | Linux job only (twine dependency): statically linked into the extension module and listed in the wheel's CycloneDX SBOM. MPL-2.0 is file-level weak copyleft; the crates are used as the wheel's publisher compiled them |
| `gmsh` | libgmsh, with OpenCASCADE, FLTK and other libraries inside | GPL-2.0-or-later with the Gmsh exception | Shared library installed under the environment's `lib/` directory, loaded only by Gmsh's own Python module inside the separate `gmsh` process (see [external programs](#external-programs)) |

The gaps in upstream notices noted above (libquadmath without the LGPL text, no
notice for numpy's `msvcp140.dll` or for winpthreads, the static GCC runtime and
libquadmath in scipy's Windows extension module, no GEOS copyright line, no
libffi notice in cffi, no BSD notice for pip's launchers) do not create
obligations for OpenPhysics while it redistributes none of these wheels.
They matter for anyone who redistributes them.

Re-check this section on all three CI platforms when a pin changes, when CI adds
a platform, wheel tag or Python version, when a dependency is added, when a
package gains compiled code, or before OpenPhysics code would load a bundled
library directly.

## Browser-served files

Third-party files that a first-party package ships and Studio sends to a browser.
They are copied byte for byte from the published package, never edited or merged
with OpenPhysics code, and kept in their own versioned folder with the upstream
license text. Studio serves only the recorded names, at
`/vendor/<name>-<version>/<file>`, from its own origin with `Cache-Control:
no-store` and `X-Content-Type-Options: nosniff`; the page policy stays
`script-src 'self'`, with no CDN and no import map. Git stores the folder
without line-ending conversion (`.gitattributes`), so the hashes hold on every
OS.

| Name | Version | License | Files (in `simcase/studio/static/vendor/three-0.186.1/`) and SHA-256 | Source | Status |
|---|---|---|---|---|---|
| `three` (three.js) | 0.186.1 | MIT | `three.module.js` (662,772 bytes) `9052042d676cb0fdc1ddfefe193053f34b7ac0513a616fdac4535d49987812ea`; `three.core.js` (1,458,113 bytes) `9edde002b066a9a05676a6127f67735b62baf399bdea529f2f7e31657da769e6`; `LICENSE` (1,081 bytes) `8b378ebe60e2fe500158cb0ac71cb5e8b7d92953c2abcc63a0eb90499653b5bc` | npm registry tarball <https://registry.npmjs.org/three/-/three-0.186.1.tgz> (`build/three.module.js`, `build/three.core.js`, `LICENSE`); project <https://github.com/mrdoob/three.js> | unmodified |

`three.module.js` imports only `./three.core.js`. Add-ons such as
`OrbitControls` import the bare specifier `three`, which would need an import
map, so they are not vendored; Studio writes its own controls. The MIT notice is
in the repository [NOTICE](../NOTICE) and the
[simcase NOTICE](../packages/simcase/NOTICE), which ships in the wheel.
`tools/check_licenses.py` checks the folder against the `browser_served`
record of the inventory, and `tests/simcase/test_studio_vendor_three.py`
checks the bytes Studio serves (check W16).
`tools/studio_browser/studio_vendor_three_browser.mjs` (local; needs Playwright,
not in CI) loads `three.module.js` in a Studio page, renders one box and checks
the received hashes and that the page made no request to another origin.

To vendor another file: take it from the published package, record its source,
size and SHA-256 under `browser_served`, add it to the package data of its
distribution, an explicit Studio route, a row here and in the Korean page, and
its notice in both NOTICE files. Only permissive licenses, or MPL-2.0 alone in
its own file, are accepted, and the files stay unmodified.

## Source-built executable

The optional Studio CAD worker (`openphysics-cad-worker`) is its own distribution, released as platform wheels
(no sdist) and installed by `pip install "openphysics[cad]"`; no other OpenPhysics distribution ships it. `tools/studio_cad/build.py`
builds it from a clean SolidCraft checkout at the commit that script pins
([workspace](packages/simcase/workspace.md#dimensioned-cad-documents)), and `tools/studio_cad/build_wheel.py` packs it
with these notices into the wheel; the release workflow builds those wheels on five platforms. The
license check covers it as the one first-party distribution with an executable
(`tools/third_party_licenses.json`, `first_party_compiled`). The executable statically
links the components below and dynamically only the system's C runtime; it contains no C or C++
source of a third party. Its notices, every license text included, are in
[`tools/studio_cad/THIRD_PARTY_NOTICES`](../tools/studio_cad/THIRD_PARTY_NOTICES), which
`tools/studio_cad/build_worker_notices.py` writes from the pinned SolidCraft's Cargo metadata and the
toolchain's standard library, refusing any component without a permissive choice; the `cad-worker`
job checks it on every rebuild. `build.py` puts a copy beside the executable
(`<executable>.notices.txt`), and `openphysics-cad-worker --notices` prints it. The same script writes
[`tools/studio_cad/openphysics-cad-worker.cyclonedx.json`](../tools/studio_cad/openphysics-cad-worker.cyclonedx.json),
a CycloneDX 1.5 SBOM of the same components: every linked crate with its Cargo.lock SHA-256, the SolidCraft
and solidcore crates, and the standard library at the toolchain's version. It holds no time, serial number
or local path, so the same pin and toolchain give the same bytes, and the `cad-worker` job checks it with
the notices. The wheel carries it in `.dist-info/sboms`, and `check_distributions.check_cad_worker_wheel`
requires it to list exactly the notices' components under the same licenses.

| Component | License | How it is used |
|---|---|---|
| SolidCraft v0.55.0 (`solidcraft-sketch`, `solidcraft-kernel` and the SolidCraft crates they use), [tangency-labs/solidcraft](https://github.com/tangency-labs/solidcraft) | MIT OR Apache-2.0 | Sketch solver and geometry kernel API; statically linked. Its NOTICE and ATTRIBUTION.md are reproduced in the notices |
| solidcore (vendored in SolidCraft: `solidcore`, `solidcore-*`, `cad-values`), a Rust port of the SMLib and SM_API components of NVIDIA's USD BRep | Apache-2.0 | B-rep modelling kernel; statically linked. Its NOTICE, which carries USD BRep's notice (Copyright (c) 2020-2026 NVIDIA CORPORATION & AFFILIATES), and its ATTRIBUTION.md are reproduced verbatim in the notices |
| The Rust crates SolidCraft depends on (Cargo.lock at the pinned commit) | MIT OR Apache-2.0 for most; also MIT, Zlib, BSD-3-Clause and Unlicense OR MIT terms, each listed with its texts | Statically linked; the notices list every crate on the five platforms of `tools/build_meshloom_notices.py` |
| The Rust standard library of the pinned toolchain (Rust 1.99.1) | MIT OR Apache-2.0 (with the components the notices list); `core`'s Unicode data under Unicode-3.0, its text included | Statically linked |

## External programs

| Program | License | How it is used |
|---|---|---|
| Gmsh (pip distribution `gmsh` in `gmshio[gmsh]` and CI, or a [`gmsh`](https://gmsh.info) executable installed by the user) | GPL-2.0-or-later, with an exception that permits combining Gmsh with Netgen, METIS, OpenCASCADE and ParaView (Gmsh `LICENSE.txt`) | `gmshio` writes a `.geo` script, runs `gmsh` as a separate process and reads the `.msh` file with an original parser written from the published format description. The pip distribution's `gmsh` command is a launcher script that loads Gmsh's own Python module and `libgmsh` in that separate process. Package code never imports `gmsh` (checked) and nothing is bundled; see [gmshio NOTICE](../packages/gmshio/NOTICE). `gmshio[gmsh]` requires `gmsh<5`: the 5.0.0 wheel's metadata names AGPLv3+ while its `LICENSE.txt` keeps GPL-2.0-or-later with a wider exception, and that release is not reviewed |
| NGSolve with Netgen (pip distributions `ngsolve` and `netgen-mesher`) | LGPL-2.1-only (their package metadata) | Reference tool for the [material cavity comparison](packages/galerkin/material_cavity.md#reference-tool-comparisons). Installed from PyPI wheels into a separate environment and run as a separate process; not a dependency and not installed by this repository's CI. Only numerical results are reported and no code is copied. Its wheels also install `netgen-occt` (LGPL by its classifier) and, outside macOS, `ngsolve-openblas` (BSD-3-Clause) |
| OCCT 8.0.1 through cadquery-ocp 8.0.1.1.0 (PyPI wheel, with `cadquery-ocp-proxy` and `vtk` 9.6.2) | Apache-2.0 (the OCP bindings) AND LGPL-2.1-only WITH OCCT-exception-1.0 (the bundled OCCT libraries); vtk BSD-3-Clause | Reference tool for the external STEP cases of the [CAD part acceptance](packages/simcase/cad_part_acceptance.md#independent-values): installed with uv into its own environment and run as a separate process by `studies/cad_part_reference_values.py`; not a dependency and not installed by this repository's CI. Only its numbers are stored, in `tests/simcase/reference_values/occt/`; OCCT source is not read and no code is copied |
| modesolver 3.0.2 (git `6f54c5e`, no PyPI release) | MIT | Reference tool for the [SOI strip comparison](reference-comparisons.md#stored-comparisons). Installed from its git commit into a separate environment; not a dependency and not installed by this repository's CI. Only its numerical results are stored, in `tests/simcase/reference_values/modesolver/`; no code is copied |
| EMpy 2.2.3 (PyPI distribution `ElectroMagneticPython`; the PyPI project named `EMpy` is unrelated) | MIT | Reference tool for the mode TE fraction and n_eff of the SOI strip and the square core (`tests/simcase/test_reference_empy_modes.py`). Installed from hash-pinned PyPI wheels (`tests/simcase/reference_values/empy/requirements.txt`) into a separate environment by its generator; not a dependency and not installed by this repository's CI. Only its numerical results are stored, in `tests/simcase/reference_values/empy/`; no code is copied |
| basix 0.11.0 (PyPI distribution `fenics-basix`; the PyPI project named `basix` is unrelated) | MIT | Reference tool for the second-order maxwell3d comparison: only its degree-2 Nédélec basis tables are used, in a separate environment; not a dependency and not installed by this repository's CI. Only its numerical results are stored, in `tests/galerkin/reference_values/fenics-basix/`; no code is copied |
| magpylib 6.3.0 (PyPI distribution `magpylib`, pure-Python wheel) | BSD-3-Clause | Reference tool for the closed-form field of uniformly magnetised cuboids and of axially magnetised cylinders. Installed into a separate environment with its required dependencies (matplotlib, plotly and others; for the cylinder record from hash-pinned PyPI wheels, `tests/refsol/reference_values/magpylib/requirements.txt`, by its generator); not a dependency and not installed by this repository's CI. Only its numerical results are stored, in `tests/refsol/reference_values/magpylib/`; no code is copied |
| pyMOR 2026.2.0 (PyPI distribution `pymor`, pure-Python wheel) | BSD-2-Clause AND BSD-3-Clause | Reference tool for reduced-basis steady heat: its POD, coercive reduced-basis projection with error estimate and greedy, run on the product's own thermal-block operators. Installed into a separate environment with its required dependencies (numpy, scipy, matplotlib, cyclopts, diskcache, qtpy and others); not a dependency and not installed by this repository's CI. Only its numerical results are stored, in `tests/galerkin/reference_values/pymor/`; no code is copied |
| miepython 3.4.0 (PyPI distribution `miepython`, pure-Python wheel) | MIT | Reference tool for the Mie series of a perfectly conducting sphere (amplitudes S1, S2 and the scattering efficiency), a code-to-code check of the radiated-field tests' own series. Installed into a separate environment with its required dependencies (numba, llvmlite, numpy, scipy) from hash-pinned PyPI wheels, `tests/galerkin/reference_values/miepython/requirements.txt`, by its generator; not a dependency and not installed by this repository's CI. Only its numerical results are stored, in `tests/galerkin/reference_values/miepython/`; no code is copied |
| Bempp-cl 0.4.2 (PyPI distribution `bempp-cl`, pure-Python wheel) | MIT | Reference tool for boundary elements of the Helmholtz equation: the surface pressure of rigid bodies in a plane wave on the same mesh and P1 space, a code-to-code check of `galerkin.acoustics3d_boundary`; and, joined with scikit-fem's solid, an elastic body vibrating in water, a check of `galerkin.vibroacoustics3d_exterior`. Installed into a separate environment with its required dependencies (numba, llvmlite, numpy, scipy, meshio and what meshio requires) from hash-pinned PyPI wheels, `tests/galerkin/reference_values/bempp-cl/requirements.txt` (with scikit-fem: `requirements-vibrating-solid.txt`), by its generators; not a dependency and not installed by this repository's CI. Only its numerical results are stored, in `tests/galerkin/reference_values/bempp-cl/`; no code is copied |
| PyNite 3.3.0 (PyPI distribution `PyNiteFEA`) | MIT | Reference 3D frame solver for `galerkin.frame3d` (one space frame with releases and member loads; three frames with loads inside members and support springs). Installed into a separate environment from hash-pinned PyPI wheels, `tests/galerkin/reference_values/pynite/requirements.txt`, by its generator; not a dependency and not installed by this repository's CI. Its member stiffness source (MIT) was read to confirm the members are Euler–Bernoulli and to match its local axes. Only its numerical results are stored, in `tests/galerkin/reference_values/pynite/`; no code is copied |
| NLopt 2.11.0 (PyPI distribution `nlopt`, nlopt-python wheels) | LGPL-2.1-or-later (the compiled library; the Python wrapper and the MMA/CCSA code are MIT) | Reference optimizer for the moving-asymptotes update of the 3D topology optimization (Svanberg's cantilever, the convex bar and the 3D cantilever). Installed into a separate environment with scikit-fem, NumPy and SciPy from hash-pinned PyPI wheels, `tests/galerkin/reference_values/nlopt/requirements.txt`, by its generator; not a dependency and not installed by this repository's CI, and its source is not read. Only its numerical results are stored, in `tests/galerkin/reference_values/nlopt/`; no code is copied |
| CalculiX CrunchiX 2.21 (Ubuntu package `calculix-ccx` 2.21-1) | GPL-2.0-or-later | Reference finite element program for the frequencies of a spinning block (`galerkin.rotating_modes3d`). Run as a separate program on input decks written by its generator; not a dependency and not installed by this repository's CI, and its source is not read. Only its numerical results are stored, in `tests/galerkin/reference_values/calculix/`; no code is copied |
| Clawpack 5.15.0 (PyPI distribution `clawpack`, sdist built with gfortran) | BSD-3-Clause | Reference finite-volume solver for the 2D compressible flow solver: Lax and Liu's four-quadrant Riemann problem, configuration 3, at 1200 × 1200 cells. Installed into a separate environment with NumPy, SciPy and Matplotlib from the hash-pinned sdist and wheels in `tests/galerkin/reference_values/clawpack/requirements.txt`, by its generator; not a dependency and not installed by this repository's CI, and its source is not read. Only its numerical results are stored, in `tests/galerkin/reference_values/clawpack/`; no code is copied |
| DEVSIM 2.13.1 (PyPI distribution `devsim`, cp39-abi3 wheels) | Apache-2.0 (its wheel bundles AMD and UMFPACK under LGPL-2.1, Eigen under MPL-2.0 and permissive parts, per its NOTICE) | Reference device simulator for the 2D drift-diffusion solver: a 1D erf-graded pn diode with SRH on the same nodes. Installed into a separate environment with scipy-openblas32, NumPy and SciPy from hash-pinned PyPI wheels, `tests/galerkin/reference_values/devsim/requirements.txt`, by its generator; not a dependency and not installed by this repository's CI, and its source is not read. Only its numerical results are stored, in `tests/galerkin/reference_values/devsim/`; no code is copied |
| PyBaMM 26.12.1.0 (PyPI distribution `pybamm`, with `pybammsolvers` 0.14.1 and CasADi 3.8.1) | BSD-3-Clause (PyBaMM, pybammsolvers); CasADi LGPL-3.0-or-later (its metadata) | Reference tool for the [lithium-ion P2D cell](packages/galerkin/lithium_ion.md#pybamm-reference-v12): its DFN model of the made-up test cell on three meshes per case. Installed into a separate environment with its required dependencies, telemetry disabled; never a dependency or in any extra (CasADi is LGPL), and not installed by this repository's CI. Its generator, `tests/galerkin/reference_values/pybamm/generate_lithium_ion_p2d.py`, is its only importer; only its numerical results are stored, in `tests/galerkin/reference_values/pybamm/`; no code is copied |
| VTK 9.5.2 and netCDF4 1.7.2 (PyPI distributions `vtk` and `netCDF4`, with meshio 5.3.5; their wheels bundle SEACAS Exodus, netCDF-C and HDF5) | BSD-3-Clause (VTK); MIT (netCDF4) | Reference tools for the Exodus II and VTU readers: they wrote the fixtures in `tests/simcase/data/exodus/` and `tests/simcase/data/vtu/` and read them and simcase's own Exodus files once, in a separate environment, from a study kept in the private research repository. Not dependencies and not installed by this repository's CI. Only their readings are stored, in `tests/simcase/reference_values/vtk/`; no code is copied |
| VTK 9.7.3 and PlasmaPy 2026.2.0 (PyPI distributions `vtk` and `plasmapy`) | BSD-3-Clause (both) | Reference tools for [particle tracing](packages/galerkin/particle_tracing.md): the end points of spheres with drag (VTK's Lagrangian particle tracker) and of protons in uniform fields (PlasmaPy's Boris steps). Installed into a separate environment; not dependencies and not installed by this repository's CI. Only their numbers are stored, in `tests/galerkin/reference_values/vtk/` and `tests/galerkin/reference_values/plasmapy/`; no code is copied |
| Optiland 0.7.0 (PyPI distribution `optiland`) | MIT; the wheel also holds refractiveindex.info data (CC0 1.0), Lucide icons (ISC) and GUI fonts (OFL-1.1) | Reference tool for [ray tracing](packages/galerkin/ray_tracing.md): 40 rays through a glass ball. Installed into a separate environment; not a dependency and not installed by this repository's CI. Only its numbers are stored, in `tests/galerkin/reference_values/optiland/`; no code or data is copied |
| GetDP 3.2.0 and ngspice 42 (Ubuntu 24.04 packages `getdp`, `ngspice`) | GPL-2.0-or-later (GetDP); BSD-3-Clause, with some files under other licenses (ngspice) | Reference tools for circuits coupled to 2D transient eddy currents (`tests/galerkin/test_crosscheck_circuit_eddy_current.py`). Each was run as a separate program on an input written for the comparison, by a generator kept in the private research repository; GetDP's sources were not read. Not dependencies and not installed by this repository's CI. Only their numerical results are stored |
| Node.js | MIT | Runs the Studio JavaScript checks in CI |
| Chrome or Chromium | Chrome terms / BSD-3-Clause | Already-installed browser for the Studio browser check in CI |
| Pyodide 314.0.8 (npm package `pyodide`, with its npm dependencies `ws` and `@types/emscripten`, and Pyodide's builds of NumPy 2.4.6 and SciPy 1.18.0 from its CDN) | MPL-2.0 (Pyodide); MIT (`ws`, `@types/emscripten`); BSD-3-Clause (NumPy and SciPy, with the components their wheels bundle) | Runs the [browser-runtime smoke check](development.md#what-ci-runs) in CI under Node (`tools/pyodide_smoke/`): fetched unmodified at run time, pinned by `package-lock.json` and by SHA-256, never copied into the repository or a distribution and never imported by package code |
| Playwright 1.63.0 (npm packages `playwright` and `playwright-core`, and the Chromium build that version downloads) | Apache-2.0 (Playwright); BSD-3-Clause (Chromium, with the components it bundles) | Runs the [Studio 3D faces browser check](development.md#what-ci-runs) in CI (`tools/studio_browser/`): fetched unmodified at run time, pinned by `package-lock.json`, never copied into the repository or a distribution and never imported by package code |
| GitHub Actions `actions/checkout`, `actions/setup-python`, `actions/setup-node`, `actions/upload-artifact`, `actions/cache` | MIT | CI only, pinned by commit |

## Data and published numbers

| Source | Terms | How it is used |
|---|---|---|
| [refractiveindex.info database](https://github.com/polyanskiy/refractiveindex.info-database) | CC0-1.0 | A subset of tables and dispersion coefficients is embedded in physmat (`physmat/_tables.py`, `physmat/library.py`). CI fetches the commit pinned in `tools/rii-revision.txt`; that copy is not shipped. Citation and per-record sources: [physmat NOTICE](../packages/physmat/NOTICE) |
| [NIST MBE PMI test models](https://www.nist.gov/ctl/smart-connected-systems-division/smart-connected-manufacturing-systems-group/mbe-pmi-0), `NIST-PMI-STEP-Files.zip` (2024-06-19) | The download page: "The test cases, CAD models, and STEP files can be used without any restrictions"; NIST asks for acknowledgement and does not allow its logo in promotional material | Three AP203 geometry-only STEP files (FTC-11, CTC-01, CTC-05) kept unmodified in `tests/simcase/data/cad_step/nist/` for the [CAD part acceptance](packages/simcase/cad_part_acceptance.md#independent-values); acknowledged there. Not shipped |
| G. R. Hadley, J. Lightwave Technol. 20(7), 1210 (2002) | Published facts | Benchmark values in `galerkin-refsol`, cross-checked against tables published with femwell (GPL-3.0); only the numbers are reproduced, no code or text. See [galerkin-refsol NOTICE](../packages/galerkin-refsol/NOTICE) |
| NAFEMS T4 benchmark target (18.3 °C at (0.6, 0.2) m), as quoted by the DIANA FEA tutorial (citing NAFEMS, *The Standard NAFEMS Benchmarks*, 1990) and FEATool `ex_heattransfer4.m` (citing Cameron, Casey and Simpson, *Benchmark Tests for Thermal Analysis*, NAFEMS, 1986) | Published facts | Problem statement and target in `refsol.thermal_convection`; only the numbers are reproduced, no text or code from either document. See [galerkin-refsol NOTICE](../packages/galerkin-refsol/NOTICE) |
| Handbook-type thermal and mechanical constants | Approximate example inputs | Not certified measurements; see [asset provenance](assets.md) |
| J. G. Hust and A. B. Lankford, *Thermal conductivity of aluminum, copper, iron, and tungsten for temperatures from 1 K to the melting point*, NBSIR 84-3007, National Bureau of Standards (1984), [doi:10.6028/NBS.IR.84-3007](https://doi.org/10.6028/NBS.IR.84-3007) | US Government work: not subject to copyright in the United States (17 U.S.C. 105); copyright status outside the US is not settled by that statute and is recorded here, not decided | The published equations and fitted parameters for Cu, Al and W are evaluated in `physmat/thermal.py`; no tables or text are copied. Checked against the NIST Cryogenic Material Properties OFHC-copper fit and Ho, Powell and Liley 1972 recommended values (published numbers, cited in the tests). See [physmat NOTICE](../packages/physmat/NOTICE) |
| C. Y. Ho, R. W. Powell and P. E. Liley, *Thermal conductivity of the elements*, J. Phys. Chem. Ref. Data 1, 279 (1972), [doi:10.1063/1.3253100](https://doi.org/10.1063/1.3253100) | © 1972 the U.S. Secretary of Commerce on behalf of the United States; published numerical values (facts), quoted with citation | The recommended solid-phase values of copper (p. 332, 150–1357.6 K) and aluminum (p. 305, 150–933.52 K) are the points of physmat's temperature tables (`physmat/temperature_tables.json`); silicon's (p. 394) are kept there as not entered. Only those numbers are copied, with the page, no figure or text. See [physmat NOTICE](../packages/physmat/NOTICE) |
| R. A. Matula, J. Phys. Chem. Ref. Data 8, 1147 (1979), [doi:10.1063/1.555614](https://doi.org/10.1063/1.555614); P. D. Desai, H. M. James and C. Y. Ho, J. Phys. Chem. Ref. Data 13, 1131 (1984), [doi:10.1063/1.555725](https://doi.org/10.1063/1.555725) | © the U.S. Secretary of Commerce on behalf of the United States, assigned to AIP and ACS; published numerical values (facts), quoted with citation | The resistivity of copper (Matula Table 2, p. 1161, 150–1357.6 K) and aluminum (Desai Table 1, corrected column, p. 1133, 150–933.52 K) are the points of physmat's electrical conductivity tables. Only those numbers are copied, with the page, no figure or text. See [physmat NOTICE](../packages/physmat/NOTICE) |

**FMI function signatures.** The C text that [`galerkin.state_space_export.export_fmu`](packages/galerkin/state_space_export.md) writes holds the signatures of the
functions of the Functional Mock-up Interface, generated from `fmi3FunctionTypes.h` of FMI 3.0.2 or `fmi2FunctionTypes.h` of FMI 2.0.5 (both BSD-2-Clause, MODELISAR consortium and Modelica Association Project "FMI"). No header or schema of FMI is
in this repository. The notice of that file is in every exported C file and in `packages/galerkin/NOTICE`.

## Reference tools for comparisons

Solver comparisons that run other finite-element tools are recorded separately
from the analytical acceptance references. Agreement between two tools is not
used as convergence evidence. Only permissive tools are installed through the
test-only `crosscheck` extra, by choice, and listed above; the record format and
current cases are in [reference comparisons](reference-comparisons.md).
Weak-copyleft tools (NGSolve, listed under [external programs](#external-programs))
and GPL tools are not imported or installed by this repository: they run, if at
all, as separately installed, unmodified programs in their own environment and
process, their source is not read or copied, and only numerical results are
reported. AGPL tools are not used here.

## Automated check

```bash
python tools/check_licenses.py --report .validation/licenses.json
```

The check reads installed metadata and each distribution's RECORD file list with
`importlib.metadata`, so no license scanning tool is installed. It fails when:

- an installed distribution has no reviewed entry in the inventory;
- installed metadata declares a different SPDX expression, or mentions a
  copyleft license the entry does not record (unless the entry explains why). A
  narrower declaration recorded as the entry's reviewed `metadata_spdx` passes
  only when the entry's expression has no OR and records every declared license;
- a runtime or optional dependency of a first-party package is not permissive
  (external processes are checked by the GPL rule below instead);
- a weak-copyleft test or tool dependency is not marked `test_only`;
- a GPL distribution is not an external process, is a base runtime
  requirement, or is imported by first-party code;
- an identifier of the AGPL family or another network-copyleft family (SSPL,
  EUPL, OSL, CPAL, RPL), in any version, deprecated or `+` form or LicenseRef-
  name, appears in an inventory entry or `bundled_files` record, or installed
  metadata names one, even for an external process;
- a first-party package does not declare Apache-2.0, or a first-party
  distribution contains any native file (`.so`, `.dylib`, `.dll`, `.pyd`);
- a third-party distribution installs a shared library (`.so`, `.dylib`,
  `.dll`) other than its own Python extension modules that matches no
  `bundled_files` glob of its inventory entry, or matches one that is not
  recorded for the current OS;
- a `bundled_files` record has no review although its SPDX expression is
  copyleft or not plainly permissive (proprietary or non-standard terms such as
  LicenseRef- ids, FTL or Qhull), or a distribution has no RECORD file list to
  check;
- a `bundled_files` record of a distribution that is not an external process
  leaves only GPL terms without a runtime exception listed in the policy (such
  a library would load into the OpenPhysics process);
- a `browser_served` entry is not permissive (or MPL-2.0 alone), is not recorded
  as unmodified, has no license file, or its folder does not hold exactly the
  recorded files with the recorded sizes and SHA-256 values;
- this page or its Korean translation does not list every inventory entry.

CI runs it on the pinned Linux environment, on the fresh environments holding the
installed wheels (distribution check and installed tests), and in the
installed-platform check on Linux, macOS and Windows, so the bundled shared
libraries are compared on each of those OSes. Statically linked code inside
third-party wheels (such as the GCC runtime in the Windows OpenBLAS DLLs, or
FreeType in matplotlib) is not visible this way; it is reviewed by hand and
recorded in [bundled components](#bundled-components).

To add a dependency: confirm the license in the upstream repository's LICENSE
file, add an entry with the SPDX expression and source URL to the inventory,
list what its wheels bundle on each CI platform, add a row here and in the
Korean page, and record its package NOTICE if it is bundled or copied.

## Stored-tool inventory

`external_tools` in `tools/third_party_licenses.json` records provenance separately from installed dependencies.
NGSolve is stored-only and has no value records yet. basix (`fenics-basix`) is stored-only with one record, `maxwell3d_p2_lossy_m4`, written by a generator kept in the private research repository. modesolver is stored-only with one record, `soi_strip_modes`. magpylib is stored-only with two records: `magpylib_cuboid_fields`, written by a generator kept in the private research repository, and `magpylib_cylinder_fields`, written by its tracked generator in a separate environment. EMpy is stored-only with one record, `strip_square_modes`, written by its tracked generator in a separate environment. cadquery-ocp (OCCT) is stored-only with one record, `cad_part_nist_step`, written by a study that runs it in its own environment and process. pyMOR is stored-only with one record, `thermal_block_reduced_basis`, written by a generator kept in the private research repository. miepython is stored-only with one record, `miepython_pec_sphere_ka1`, written by its tracked generator in a separate environment. VTK is stored-only with four records: `exodus_simcase_files_m1_m3`, `exodus_foreign_files` and `vtu_written_by_vtk`, written by a study kept in the private research repository, and `particle_drag`, written by its tracked generator in a separate environment. netCDF4 is stored-only with one of them, `exodus_foreign_files`. Clawpack is stored-only with one record, `lax_liu3`, written by its tracked generator in a separate environment. PlasmaPy is stored-only with one record, `particle_boris`, and Optiland with one, `ball_lens`, each written by its tracked generator in a separate environment. The loader and audit follow
[stored reference values](stored-reference-values.md); dependency admission rules are unchanged.

## Reference import boundaries

| Tool | Mode | Scope |
|---|---|---|
| `scikit-rf` | live | Frequency networks and Touchstone; required CI, [scope/cost](packages/sipi/network_validation.md) |
| `scikit-fem` | live | Existing permissive comparison tests; required CI |
| `symfem` | live | Existing permissive element comparisons; required CI |
| `ngsolve` | stored | Separate generation environment; no value records committed yet |
| `modesolver` | stored | Separate generation environment; one value record (`tests/simcase/reference_values/modesolver/soi_strip_modes.json`) |
| `empy` | stored | Separate generation environment; one value record (`tests/simcase/reference_values/empy/strip_square_modes.json`); the tracked generator beside it is its only importer |
| `cadquery-ocp` | stored | Separate generation environment and process; one value record (`tests/simcase/reference_values/occt/cad_part_nist_step.json`) written by `studies/cad_part_reference_values.py`; nothing in this tree imports it |
| `fenics-basix` | stored | Separate generation environment; one value record (`tests/galerkin/reference_values/fenics-basix/maxwell3d_p2_lossy_m4.json`) |
| `magpylib` | stored | Separate generation environment; two value records (`tests/refsol/reference_values/magpylib/cuboid_fields.json`, `tests/refsol/reference_values/magpylib/cylinder_fields.json`); the tracked cylinder generator beside them is its only importer |
| `pymor` | stored | Separate generation environment; one value record (`tests/galerkin/reference_values/pymor/thermal_block_reduced_basis.json`); no tracked importer |
| `miepython` | stored | Separate generation environment; one value record (`tests/galerkin/reference_values/miepython/pec_sphere_ka1.json`); the tracked generator beside it is its only importer |
| `bempp-cl` | stored | Separate generation environment; two value records (`rigid_scattering.json` and `vibrating_solid.json` in `tests/galerkin/reference_values/bempp-cl/`); the tracked generators beside them are its only importers |
| `pynite` | stored | Separate generation environment; two value records (`tests/galerkin/reference_values/pynite/pynite_frame3d_references.json`, `pynite_frame3d_loads_references.json`); the tracked generators beside them are its only importers |
| `nlopt` | stored | Separate generation environment; one value record (`tests/galerkin/reference_values/nlopt/nlopt_mma_references.json`); the tracked generator beside it is its only importer |
| `calculix-ccx` | stored | Separate generation environment and process; two value records (`tests/galerkin/reference_values/calculix/calculix_rotating_block.json`, `calculix_rotating_block_nlgeom.json`); the tracked generators beside them run the program and nothing in this tree imports it |
| `clawpack` | stored | Separate generation environment; one value record (`tests/galerkin/reference_values/clawpack/lax_liu3.json`, with its NPZ payload); the tracked generator beside it is its only importer |
| `devsim` | stored | Separate generation environment, with scipy-openblas32; one value record (`tests/galerkin/reference_values/devsim/devsim_erf_diode_1d.json`); the tracked generator beside it is its only importer |
| `pybamm` | stored | Separate generation environment (it installs CasADi, LGPL); one value record (`tests/galerkin/reference_values/pybamm/lithium_ion_p2d.json`); the tracked generator beside it is its only importer |
| `vtk` | stored | Separate generation environment; four value records (`tests/simcase/reference_values/vtk/exodus_simcase_files.json`, `exodus_foreign_files.json`, `vtu_written_by_vtk.json`, and `tests/galerkin/reference_values/vtk/particle_drag.json`); the tracked generator beside the last is its only importer |
| `plasmapy` | stored | Separate generation environment; one value record (`tests/galerkin/reference_values/plasmapy/particle_boris.json`); the tracked generator beside it is its only importer |
| `optiland` | stored | Separate generation environment; one value record (`tests/galerkin/reference_values/optiland/ball_lens.json`); the tracked generator beside it is its only importer |
| `netCDF4` | stored | Separate generation environment, with vtk and meshio; one value record (`tests/simcase/reference_values/vtk/exodus_foreign_files.json`); no tracked importer |
| `getdp` | stored | Separate program (GPL), run outside this repository; two value records (`circuit_half_solenoid.json` and `circuit_wire_3d.json` in `tests/galerkin/reference_values/getdp/`); no tracked importer |
| `ngspice` | stored | Separate program, run outside this repository; one value record (`tests/galerkin/reference_values/ngspice/circuit_transformer.json`); no tracked importer |

The static zone check reads git-tracked Python source without importing it.
Non-permissive references may be loaded only lazily inside listed test functions,
or in listed generators/studies. Shipped code, examples, conftest files and shared
helpers cannot load them. Gmsh remains a separate-process backend and cannot be
imported anywhere in this tree. Only `gmsh` has the inventory policy's
`external_process_allowlist` exemption; adding an entry cannot grant one.
These boundaries do not admit a new installed tool: the installed-license checker
still rejects in-process GPL/AGPL until an actual qualifying tool is adopted.

Run `python tools/check_reference_zones.py` or
`python -m pytest -q tools/tests/test_reference_zones.py` from the repository root.
See [development](development.md#reference-import-checks) for limits and examples.
