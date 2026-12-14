# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The coordinate_system argument shared by galerkin.stokes and galerkin.navier_stokes (package-private)."""

COORDINATE_SYSTEMS = ("cartesian", "axisymmetric")


def is_axisymmetric(value):
    """True for "axisymmetric", False for "cartesian"; any other value is refused."""
    if value not in COORDINATE_SYSTEMS:
        raise ValueError(f"coordinate_system must be one of {COORDINATE_SYSTEMS}, got {value!r}")
    return value == "axisymmetric"
