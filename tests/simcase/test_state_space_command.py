# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``python -m simcase state-space``: gate E5 of the registration of 2026-12-23. The files it writes from a saved result
hold the numbers of the run's own files, and the FMU is the same byte for byte; and its refusals."""
import copy
import json
import zipfile

import numpy as np
import pytest

from galerkin.state_space_export import load_state_space
from simcase import Document, run
from simcase.cli import main
from simcase.examples import EXAMPLES


@pytest.fixture(scope="module", params=["state_space_chip_plate", "state_space_arm"])
def saved(request, tmp_path_factory):
    """The folder of a run with every format, one input start that no float writes shortly, and a warning."""
    tree = copy.deepcopy(EXAMPLES[request.param])
    (physics,) = tree["physics"].values()
    if "coolant" in physics["inputs"]:
        physics["inputs"]["coolant"]["start"] = "20.1 degC"
        tree["mesh"]["element_size"] = "2 mm"
    else:
        physics.update(element_order=1, accept={"W-P1-LOCKING": "a sketch, 스케치"})
    return run(Document.from_dict(tree), verbose=False).save(tmp_path_factory.mktemp("run") / "result")


@pytest.mark.parametrize("suffix", ["npz", "mat", "fmu"])
def test_e5_the_command_writes_the_files_of_the_run(saved, tmp_path, suffix, capsys):
    path = tmp_path / f"again.{suffix}"
    assert main(["state-space", str(saved), "--format", suffix, "-o", str(path)]) == 0
    assert str(path) in capsys.readouterr().out
    original = saved / f"state_space.{suffix}"
    if suffix == "mat":                                          # its header holds the time of writing
        one, two = load_state_space(original), load_state_space(path)
        assert one.notes == two.notes and one.input_names == two.input_names
        for name in ("input_matrix", "output_matrix", "estimated_relative_error"):
            assert np.array_equal(getattr(one, name), getattr(two, name))
    else:
        assert path.read_bytes() == original.read_bytes()


def test_the_name_and_the_place_of_the_file(saved, tmp_path, capsys):
    copy_of = tmp_path / "result"
    copy_of.mkdir()
    for name in ("summary.json", "state_space.npz"):
        (copy_of / name).write_bytes((saved / name).read_bytes())
    assert main(["state-space", str(copy_of), "--format", "fmu", "--name", "part 7"]) == 0
    assert (copy_of / "state_space.fmu").read_bytes() != (saved / "state_space.fmu").read_bytes()
    # What is there stays: a second call is refused.
    before = (copy_of / "state_space.fmu").read_bytes()
    assert main(["state-space", str(copy_of), "--format", "fmu"]) == 2
    assert "exists" in capsys.readouterr().err and (copy_of / "state_space.fmu").read_bytes() == before


def test_the_version_of_fmi(saved, tmp_path, capsys):
    for version in ("2.0", "3.0"):
        path = tmp_path / f"{version[0]}.fmu"
        assert main(["state-space", str(saved), "--format", "fmu", "--fmi", version, "-o", str(path)]) == 0
        with zipfile.ZipFile(path) as archive:
            assert f'fmiVersion="{version}"' in archive.read("modelDescription.xml").decode()
    assert path.read_bytes() == (saved / "state_space.fmu").read_bytes()
    assert main(["state-space", str(saved), "--format", "mat", "--fmi", "2.0", "-o", str(tmp_path / "x.mat")]) == 2
    assert "for an FMU only" in capsys.readouterr().err


def test_refusals(saved, tmp_path, capsys):
    def refused(*arguments):
        assert main(["state-space", *map(str, arguments)]) == 2
        return capsys.readouterr().err

    assert "no summary.json" in refused(tmp_path, "--format", "mat")
    assert "FMU only" in refused(saved, "--format", "mat", "--name", "x", "-o", tmp_path / "x.mat")
    assert "must end in .mat" in refused(saved, "--format", "mat", "-o", tmp_path / "x.npz")
    assert ".fmu" in refused(saved, "--format", "fmu", "-o", tmp_path / "x.zip")
    for suffix in ("npz", "mat", "fmu"):                         # the folder that is missing, not a temporary file in it
        message = refused(saved, "--format", suffix, "-o", tmp_path / "missing" / f"x.{suffix}")
        assert f"there is no such folder: '{tmp_path / 'missing'}'" in message.replace("\\\\", "\\") and "x-" not in message
    other = tmp_path / "other"
    other.mkdir()
    (other / "state_space.npz").write_bytes((saved / "state_space.npz").read_bytes())
    summary = json.loads((saved / "summary.json").read_text(encoding="utf-8"))
    summary["inputs"].reverse()
    (other / "summary.json").write_text(json.dumps(summary), encoding="utf-8")
    assert "do not belong together" in refused(other, "--format", "fmu")
    assert sorted(p.name for p in tmp_path.iterdir()) == ["other"]
