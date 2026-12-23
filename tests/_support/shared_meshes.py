# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One tetrahedral mesh per distinct mesher input within a test file.

A file whose tests are about what comes after the mesh (a refusal, a selection, a result) opts in by importing
the fixture::

    from shared_meshes import shared_meshes  # noqa: F401

Its tests then share one ``meshloom.generate3d`` call per input: a later call with the same arguments gets a
copy of the first result. The key is the pickled arguments, so another size, point or tag meshes again; arguments
that do not pickle (a size field written as a closure) always mesh. Refusals are not kept. Do not import it where
the mesher itself, its repeatability or its time is under test.
"""
import copy
import hashlib
import pickle

import pytest


@pytest.fixture(scope="module", autouse=True)
def shared_meshes():
    meshloom = pytest.importorskip("meshloom")
    kept, generate = {}, meshloom.generate3d

    def generate3d(*args, **kwargs):
        try:
            key = hashlib.sha256(pickle.dumps((args, sorted(kwargs.items())))).digest()
        except (AttributeError, TypeError, pickle.PicklingError):
            return generate(*args, **kwargs)
        if key not in kept:
            kept[key] = generate(*args, **kwargs)
        return copy.deepcopy(kept[key])

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(meshloom, "generate3d", generate3d)
        yield
