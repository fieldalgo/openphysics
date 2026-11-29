# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio does not serve its OpenAPI schema.

/openapi.json listed every route and its parameters to any page that could reach the server; nothing in
Studio, its static pages, tools or tests reads it, and the pages that did (/docs, /redoc) are already off.
"""
import pytest


@pytest.fixture(scope="module")
def client():
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import server
    return TestClient(server.app)


@pytest.mark.parametrize("path", ["/openapi.json", "/docs", "/redoc", "/docs/oauth2-redirect"])
def test_the_schema_and_its_pages_are_off(client, path):
    assert client.get(path).status_code == 404


def test_the_app_still_answers(client):
    assert client.get("/api/examples").status_code == 200
