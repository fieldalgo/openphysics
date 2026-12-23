# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The records that the page's checks of reduced models read are still what the server writes: the same keys, types and
lengths, and the same names, units and warnings. The numbers are the server's own tests' matter."""
import json

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
import studio_reduced_fixtures as fixtures  # noqa: E402


@pytest.mark.parametrize("key", list(fixtures.NAMES))
def test_the_recorded_run_is_what_the_server_writes(key):
    kept = json.loads((fixtures.FOLDER / fixtures.NAMES[key]).read_text(encoding="utf-8"))
    fresh = fixtures.fresh_record(fixtures.documents()[key])
    assert fresh["document"] == kept["document"] and fresh["values"]["warnings"] == kept["values"]["warnings"]
    for group in ("inputs", "outputs"):
        assert [(x["name"], x["unit"]) for x in fresh["values"][group]] == [(x["name"], x["unit"]) for x in kept["values"][group]]
    assert fixtures.shape(fresh["values"]) == fixtures.shape(kept["values"])
    assert fixtures.shape({k: v for k, v in fresh["surface"].items() if k != "curves"}) == fixtures.shape(
        {k: v for k, v in kept["surface"].items() if k != "curves"})
    assert [fixtures.shape(c) for c in fresh["surface"]["curves"]] == [fixtures.shape(c) for c in kept["surface"]["curves"]]
