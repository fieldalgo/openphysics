# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Build the ``openphysics-cad-worker`` platform wheel: the Studio CAD worker executable that
tools/studio_cad/build.py makes from SolidCraft v0.55.0, with the ``openphysics_cad_worker`` package
(tools/studio_cad/wheel) that gives its path to simcase, its notices and its CycloneDX SBOM
(tools/studio_cad/openphysics-cad-worker.cyclonedx.json, in ``.dist-info/sboms``).

Prototype (stage 8a): ``python tools/studio_cad/build_wheel.py <solidcraft checkout> <out dir>`` builds the
executable with build.py and writes ``openphysics_cad_worker-<version>-py3-none-<platform>.whl``;
``--executable`` takes one build.py already made instead. The wheel holds no Python extension, so one wheel
serves every Python 3.12 or later on its platform (tag ``py3-none``). ``--strip`` removes debug information
from the copy in the wheel (the executable that build.py wrote is not changed). The platform tag is the running
platform's: on Linux ``manylinux_2_<m>_<arch>`` with m the newest glibc symbol version the executable needs
(``objdump -T``), which a release build in a manylinux2014 container keeps at 2.17; ``--platform`` sets it.
The version is the package's ``__version__``, the OpenPhysics release version
(tools/check_release_version.py keeps it in lockstep)."""
import argparse
import ast
import base64
import hashlib
import io
import os
import platform
import re
import shutil
import subprocess
import sys
import sysconfig
import tempfile
import tomllib
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
NAME = "openphysics-cad-worker"
PACKAGE = "openphysics_cad_worker"
EXE = NAME + (".exe" if os.name == "nt" else "")
SBOM = HERE / "openphysics-cad-worker.cyclonedx.json"
#: a fixed time for every entry, so the same files give the same wheel bytes
EPOCH = (1980, 1, 1, 0, 0, 0)


def version() -> str:
    """The wheel package's ``__version__``, which must be the OpenPhysics release version."""
    init = HERE / "wheel" / PACKAGE / "__init__.py"
    found = next((n.value.value for n in ast.parse(init.read_text(encoding="utf-8")).body
                  if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", None) == "__version__"), None)
    with open(ROOT / "packages/openphysics/pyproject.toml", "rb") as f:
        release = tomllib.load(f)["project"]["version"]
    if found != release:
        raise SystemExit(f"{init}: __version__ {found!r} is not the release version {release!r}")
    return found


def platform_tag(executable: Path) -> str:
    system = sys.platform
    if system.startswith("linux"):
        machine = platform.machine().lower()
        dump = subprocess.run(["objdump", "-T", str(executable)], capture_output=True, text=True, check=True).stdout
        found = [tuple(map(int, v.split("."))) for v in re.findall(r"GLIBC_([0-9]+\.[0-9]+)", dump)]
        major, minor = max(found) if found else (2, 17)
        return f"manylinux_{major}_{max(minor, 17)}_{machine}"
    if system == "darwin":
        target = os.environ.get("MACOSX_DEPLOYMENT_TARGET", "11.0").split(".")
        machine = "arm64" if platform.machine() == "arm64" else "x86_64"
        return f"macosx_{target[0]}_{target[1] if len(target) > 1 else 0}_{machine}"
    if system == "win32":
        return "win_amd64" if platform.machine().lower() in ("amd64", "x86_64") else sysconfig.get_platform()
    raise SystemExit(f"no wheel platform tag for {system}")


def _record_line(name: str, data: bytes) -> str:
    digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode("ascii")
    return f"{name},sha256={digest},{len(data)}"


def docs_ref() -> str:
    """The revision the description links to, as for the packages' descriptions: OPENPHYSICS_DOCS_REF if set
    (release.yml sets the release tag, or the commit of a rehearsal), else this checkout's commit, else main."""
    ref = os.environ.get("OPENPHYSICS_DOCS_REF", "").strip()
    if ref:
        return ref
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=HERE, check=True, capture_output=True,
                              text=True).stdout.strip() or "main"
    except (OSError, subprocess.CalledProcessError):
        return "main"


def metadata(ver: str) -> str:
    readme = (HERE / "wheel" / "README.md").read_text(encoding="utf-8")
    return "\n".join([
        "Metadata-Version: 2.4",
        f"Name: {NAME}",
        f"Version: {ver}",
        "Summary: The Studio CAD worker of OpenPhysics, built from SolidCraft v0.55.0",
        "Author: Yongha Kim",
        "License-Expression: Apache-2.0",
        "License-File: LICENSE",
        "License-File: NOTICE",
        "License-File: THIRD_PARTY_NOTICES",
        "Requires-Python: >=3.12",
        "Classifier: Development Status :: 2 - Pre-Alpha",
        "Classifier: Programming Language :: Python :: 3 :: Only",
        "Classifier: Programming Language :: Rust",
        f"Project-URL: Repository, https://github.com/fieldalgo/openphysics/tree/{docs_ref()}/tools/studio_cad",
        "Description-Content-Type: text/markdown",
        "",
        readme,
    ])


def write_wheel(executable: Path, out: Path, tag: str, strip: bool) -> Path:
    ver = version()
    dist_info = f"{PACKAGE}-{ver}.dist-info"
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / EXE
        shutil.copy2(executable, exe)
        if strip and sys.platform != "win32":  # on Windows rustc keeps debug information in a .pdb beside it
            subprocess.run(["strip", "-S", str(exe)] if sys.platform == "darwin" else ["strip", "--strip-debug", str(exe)],
                           check=True)
        notices = (HERE / "THIRD_PARTY_NOTICES").read_bytes()
        files = [
            (f"{PACKAGE}/__init__.py", (HERE / "wheel" / PACKAGE / "__init__.py").read_bytes(), 0o644),
            (f"{PACKAGE}/bin/{EXE}", exe.read_bytes(), 0o755),
            (f"{PACKAGE}/THIRD_PARTY_NOTICES", notices, 0o644),
            (f"{dist_info}/METADATA", metadata(ver).encode("utf-8"), 0o644),
            (f"{dist_info}/WHEEL", "\n".join(["Wheel-Version: 1.0", "Generator: tools/studio_cad/build_wheel.py",
                                               "Root-Is-Purelib: false", f"Tag: py3-none-{tag}", ""]).encode("utf-8"),
             0o644),
            (f"{dist_info}/entry_points.txt", f"[console_scripts]\n{NAME} = {PACKAGE}:main\n".encode("utf-8"), 0o644),
            (f"{dist_info}/licenses/LICENSE", (ROOT / "LICENSE").read_bytes(), 0o644),
            (f"{dist_info}/licenses/NOTICE", (ROOT / "NOTICE").read_bytes(), 0o644),
            (f"{dist_info}/licenses/THIRD_PARTY_NOTICES", notices, 0o644),
            (f"{dist_info}/sboms/{SBOM.name}", SBOM.read_bytes(), 0o644),
        ]
        record = [_record_line(name, data) for name, data, _ in files] + [f"{dist_info}/RECORD,,"]
        files.append((f"{dist_info}/RECORD", ("\n".join(record) + "\n").encode("utf-8"), 0o644))
        out.mkdir(parents=True, exist_ok=True)
        wheel = out / f"{PACKAGE}-{ver}-py3-none-{tag}.whl"
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
            for name, data, mode in files:
                info = zipfile.ZipInfo(name, EPOCH)
                info.compress_type = zipfile.ZIP_DEFLATED
                info.external_attr = (0o100000 | mode) << 16
                z.writestr(info, data)
        wheel.write_bytes(buffer.getvalue())
    return wheel


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path, nargs="?", help="the SolidCraft v0.55.0 checkout build.py accepts")
    ap.add_argument("out", type=Path, help="directory for the wheel")
    ap.add_argument("--executable", type=Path, help="an executable build.py already made")
    ap.add_argument("--platform", help="the wheel's platform tag (default: the running platform's)")
    ap.add_argument("--strip", action="store_true", help="remove debug information from the copy in the wheel")
    args = ap.parse_args()
    executable = args.executable
    if executable is None:
        if args.source is None:
            ap.error("give the SolidCraft checkout or --executable")
        sys.path.insert(0, str(HERE))
        import build as worker_build
        executable = args.out.resolve() / "build" / EXE
        worker_build.build(args.source.resolve(), executable)
    executable = executable.resolve()
    wheel = write_wheel(executable, args.out.resolve(), args.platform or platform_tag(executable), args.strip)
    print(wheel)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
