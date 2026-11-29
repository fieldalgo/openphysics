# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The material preview samples 2 to 10,000 wavelengths.

``point_count`` had no bound: -1 gave a server error (500) and 5,000,000 a 200 reply of 226 MB. A
count outside 2 to 10,000 is now refused with a 422 in plain words. No page calls the route; the
tests that do (``test_studio.py``, ``test_studio_security.py``) send no count, so the default 100.
"""
import pytest


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import app
    return TestClient(app)


def preview(client, **extra):
    return client.post("/api/materials/preview", json={"name": "physmat:SiO2", "vacuum_wavelength_minimum": 5e-7,
                                                       "vacuum_wavelength_maximum": 1.6e-6, **extra})


@pytest.mark.parametrize("count", [-1, 0, 1, 10_001, 5_000_000])
def test_a_count_outside_2_to_10000_is_refused_in_plain_words(client, count):
    reply = preview(client, point_count=count)
    assert reply.status_code == 422
    assert reply.json()["detail"] == (f"point_count is the number of wavelengths to sample, from 2 to 10000; "
                                      f"{count} was asked")


@pytest.mark.parametrize("count", [2, 100, 10_000])
def test_a_count_from_2_to_10000_samples_that_many(client, count):
    reply = preview(client, point_count=count)
    assert reply.status_code == 200
    values = reply.json()["vacuum_wavelength"]["values"]
    assert len(values) == count and values[0] == 5e-7 and values[-1] == 1.6e-6


def test_the_default_and_the_existing_callers_stay_in_range(client):
    from simcase.studio.server import MaterialPreview, PREVIEW_POINT_LIMIT
    assert MaterialPreview(name="physmat:SiO2").point_count == 100 and 2 <= 100 <= PREVIEW_POINT_LIMIT
    assert len(preview(client).json()["vacuum_wavelength"]["values"]) == 100
