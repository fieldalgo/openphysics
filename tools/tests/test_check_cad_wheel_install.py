# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""tools/check_cad_wheel_install.py picks the eight release wheels and, of meshloom's and the worker's platform wheels,
the one this interpreter supports, and refuses a directory that lacks one or mixes versions."""
import importlib.util
from pathlib import Path

import pytest
from packaging.tags import sys_tags

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("check_cad_wheel_install", ROOT / "tools" / "check_cad_wheel_install.py")
check = importlib.util.module_from_spec(spec)
spec.loader.exec_module(check)

PURE = ("galerkin", "galerkin_refsol", "meshine", "gmshio", "physmat", "simcase", "sipi", "openphysics")


def wheels(tmp_path, version="0.0.2", platform=None, skip=()):
    here = platform or next(t.platform for t in sys_tags())
    names = [f"{n}-{version}-py3-none-any.whl" for n in PURE if n not in skip]
    for p in (here, "win_arm64" if here != "win_arm64" else "manylinux_2_17_s390x"):
        names += [f"meshloom-{version}-cp312-abi3-{p}.whl", f"openphysics_cad_worker-{version}-py3-none-{p}.whl"]
    for name in names:
        (tmp_path / name).write_bytes(b"")
    return here


def test_it_picks_this_platform_s_meshloom_and_worker(tmp_path):
    here = wheels(tmp_path)
    chosen = check.choose(tmp_path)
    assert set(chosen) == set(check.RELEASE) | set(check.PLATFORM)
    assert chosen["meshloom"][0].name.endswith(f"-{here}.whl")
    assert chosen["openphysics-cad-worker"][0].name.endswith(f"-{here}.whl")
    assert {v for _, v in chosen.values()} == {"0.0.2"}


def test_a_missing_wheel_is_refused(tmp_path):
    wheels(tmp_path, skip=("sipi",))
    with pytest.raises(SystemExit, match="sipi"):
        check.choose(tmp_path)


def test_wheels_of_two_versions_are_refused(tmp_path):
    wheels(tmp_path)
    (tmp_path / "simcase-0.0.2-py3-none-any.whl").unlink()
    (tmp_path / "simcase-0.0.3-py3-none-any.whl").write_bytes(b"")
    with pytest.raises(SystemExit, match="several versions"):
        check.choose(tmp_path)


def test_the_cad_extra_brings_the_two_programs(tmp_path):
    # openphysics is asked for with [cad] and the programs are not named: the extra must bring them, from the
    # wheels directory (pip's install report then shows which files they came from).
    wheels(tmp_path)
    chosen = check.choose(tmp_path)
    named, options = check.local_requirements(chosen, tmp_path)
    assert [r for r in named if r.startswith("openphysics[cad] @ file:")]
    assert len(named) == 8 and not [r for r in named if r.startswith(("meshloom", "openphysics-cad-worker"))]
    assert options == ["--find-links", str(tmp_path)]
    assert check.pypi_requirements("0.0.3") == ["openphysics[cad]==0.0.3"]
