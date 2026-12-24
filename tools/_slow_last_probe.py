"""Probe: run the listed slow tests of this process after all others, and name the test to the audit."""
import json
import os
from pathlib import Path

SLOW = set(json.loads(Path(os.environ["AUDIT_SLOW"]).read_text(encoding="utf-8")))
os.environ["AUDIT_TEST"] = "collection"


def _id(item):
    return "::".join([Path(item.path).relative_to(item.config.rootpath).as_posix(), *item.nodeid.split("::")[1:]])


def pytest_collection_modifyitems(config, items):
    items.sort(key=lambda item: _id(item) in SLOW)


def pytest_runtest_protocol(item, nextitem):
    name = _id(item)
    os.environ["AUDIT_TEST"] = ("slow " if name in SLOW else "fast ") + name


def pytest_sessionfinish(session):
    os.environ["AUDIT_TEST"] = "end"
