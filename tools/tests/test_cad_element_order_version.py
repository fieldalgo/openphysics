# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The version from which CAD studies take ``element_order``, in Studio's source and the worker's.

It reads two source files of the checkout, so it is here and not in tests/simcase/, whose tests also run against
installed wheels without those files."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def test_readers_take_element_order_from_one_version():
    """Studio's reader and the worker's take ``element_order`` from the same version, each from one constant
    (section 11): moving the key to a later version changes these two lines and the fixture's versions."""
    schema = (ROOT / "packages/simcase/src/simcase/studio/static/workspace-cad-schema.mjs").read_text(encoding="utf-8")
    worker = (ROOT / "tools/studio_cad/document.rs").read_text(encoding="utf-8")
    js = re.findall(r"export const CAD_ELEMENT_ORDER_SINCE=(\d+);", schema)
    rs = re.findall(r"const ELEMENT_ORDER_SINCE: u64 = (\d+);", worker)
    assert js == rs == ["16"]
    assert "grammar>=CAD_ELEMENT_ORDER_SINCE&&CAD_ELEMENT_ORDER_KINDS" in schema
    assert "grammar >= ELEMENT_ORDER_SINCE && ELEMENT_ORDER_KINDS" in worker


def test_readers_take_element_shape_from_one_version():
    """Studio's reader and the worker's take ``element_shape`` (version 16 section 17.1) from the same version,
    each from one constant: should version 16 be released first, the key moves to version 17 by these two
    lines."""
    schema = (ROOT / "packages/simcase/src/simcase/studio/static/workspace-cad-schema.mjs").read_text(encoding="utf-8")
    worker = (ROOT / "tools/studio_cad/document.rs").read_text(encoding="utf-8")
    js = re.findall(r"export const CAD_ELEMENT_SHAPE_SINCE=(\d+);", schema)
    rs = re.findall(r"const ELEMENT_SHAPE_SINCE: u64 = (\d+);", worker)
    assert js == rs == ["16"]
    assert "ordered&&grammar>=CAD_ELEMENT_SHAPE_SINCE" in schema
    assert "ordered && grammar >= ELEMENT_SHAPE_SINCE" in worker
