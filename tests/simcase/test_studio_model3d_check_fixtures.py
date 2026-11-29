# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The recorded check answers the Y6b helper tests read equal the server's current answers
(review finding 9: the tests' views were hand-written and could differ from the server's)."""
import json

import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase.studio import app  # noqa: E402

from model3d_check_answers import CASES, FIXTURES, answer  # noqa: E402


@pytest.mark.parametrize("name", sorted(CASES))
def test_recorded_check_answer_is_the_servers(name):
    recorded = json.loads((FIXTURES / f"model3d-check-{name}.json").read_text(encoding="utf-8"))
    assert answer(TestClient(app), name) == recorded
