# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One memory limit of a CAD solve for the simcase tests on every computer.

Without a setting the limit is three quarters of the computer's memory (cad_document_v16.md section 31), and it decides
what is refused, the figures of an estimate, whether a structure is factored or iterated, and the words of a refusal: the tests that
expect them would pass on one computer and fail on another. They were written at 8,192 MB. The default itself is
tested with a computer's memory given to it (test_studio_cad_limits.py). A setting made outside is kept."""
import os

os.environ.setdefault("OPENPHYSICS_CAD_MEMORY_LIMIT_MB", "8192")
