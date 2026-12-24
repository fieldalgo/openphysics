# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One conductor under two names in the 3D eddy-current documents: refused by name."""
import json
from pathlib import Path

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, run  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def example(name):
    data = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    return data, next(iter(data["physics"].values()))


def refused(data):
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(data), verbose=False)
    assert caught.value.code == "E-CONTRACT"
    return caught.value.path, str(caught.value)


@pytest.mark.parametrize("name", ["eddy_current_coaxial_line", "transient_eddy3d_coaxial_line_sine"])
@pytest.mark.parametrize("turned", [False, True])
def test_a_conductor_given_twice(name, turned):
    """The time-harmonic kind returned 8.5e9 ohm for 3.5e-6 ohm, the transient one refused with 'Singular matrix'."""
    data, entry = example(name)
    (first, spec), = entry["conductors"].items()
    entry["conductors"]["again"] = {**spec, "terminals": spec["terminals"][::-1] if turned else list(spec["terminals"])}
    path, text = refused(data)
    assert path.endswith(".conductors.again") and f"'again' and {first!r} are the same conductor" in text
