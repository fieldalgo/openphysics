# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""One mesh per distinct mesher input within a test file.

A file whose tests are about what comes after the mesh (a refusal, a selection, a result) opts in by importing
the fixture::

    from shared_meshes import shared_meshes  # noqa: F401

Its tests then share one ``meshloom.generate3d`` call per input: a later call with the same arguments gets a
copy of the first result. The key is the pickled arguments, so another size, point or tag meshes again; arguments
that do not pickle (a size field written as a closure) always mesh. Refusals are not kept. Do not import it where
the mesher itself, its repeatability or its time is under test.

``shared_sections`` does the same for the triangles of a transmission line's cross section
(``sipi.CrossSection.mesh``), which its losses, materials and lengths do not change.
"""
import copy
import hashlib
import pickle

import pytest


def _kept(generate):
    kept = {}

    def shared(*args, **kwargs):
        try:
            key = hashlib.sha256(pickle.dumps((args, sorted(kwargs.items())))).digest()
        except (AttributeError, TypeError, pickle.PicklingError):
            return generate(*args, **kwargs)
        if key not in kept:
            kept[key] = generate(*args, **kwargs)
        return copy.deepcopy(kept[key])
    return shared


@pytest.fixture(scope="module", autouse=True)
def shared_meshes():
    meshloom = pytest.importorskip("meshloom")
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(meshloom, "generate3d", _kept(meshloom.generate3d))
        yield


@pytest.fixture(scope="module", autouse=True)
def shared_sections():
    from sipi import CrossSection
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(CrossSection, "mesh", _kept(CrossSection.mesh))
        yield
