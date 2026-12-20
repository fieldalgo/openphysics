# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A test-only provider whose module fails to import."""
import contract_dependency_that_is_not_installed  # noqa: F401


def provider():
    raise AssertionError("never reached")
