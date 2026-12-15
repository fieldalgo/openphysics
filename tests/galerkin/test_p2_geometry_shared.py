# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The P2 space and curved-triangle geometry live once, in galerkin._p2_geometry.

The electrostatics and magnetostatics P2 solves read them through galerkin._electrostatics_p2; the
heat and elasticity P2 solves import them directly. Every name is one object, so the solves share one
code path and the electrostatics results cannot drift from the geometry the other solves use.
"""
from galerkin import _electrostatics_p2 as electrostatics_p2
from galerkin import _p2_geometry as geometry

SHARED = ("LOCAL_EDGES", "P2Space", "space", "affine_geometry", "basis", "basis_gradients", "measure", "curve",
          "edge_shape", "CURVE_TOLERANCE", "curved_midpoints", "element_nodes", "reference_gradients",
          "iso_geometry")
#: the former private spellings kept in galerkin._electrostatics_p2
ALIASES = {"_measure": "measure", "_reference_gradients": "reference_gradients",
           "_CURVE_TOLERANCE": "CURVE_TOLERANCE"}


def test_the_electrostatics_p2_module_reads_the_shared_geometry():
    for name in SHARED:
        assert getattr(electrostatics_p2, name) is getattr(geometry, name), name
    for old, new in ALIASES.items():
        assert getattr(electrostatics_p2, old) is getattr(geometry, new), old
