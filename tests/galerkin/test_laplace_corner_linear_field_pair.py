# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The unequal pair (geometry index 1) of the explicit linear field, split from
test_laplace_corner_linear_field.py.

These tests share the cached 64-panel solve calculated(1) and its reflection
calculated(1,reflect=True) and no other cached solve, so each of those solves runs once per CI
test part. They are the same two tests the main module keeps for the single rectangle
(index 0); split by geometry so that no file holds both geometries' solves. "The study above"
in the first test's docstring is the main module's dispatch-only panel study.
"""
import pytest
from panel_studies import matrix_relative, recorded

from test_laplace_corner_linear_field import GEOMETRIES, calculated, quantities, relative


@pytest.mark.parametrize('index',[1])
def test_cheapest_study_resolution_reproduces_the_recorded_values(index):
    """The study above runs only on dispatch (tests/_support/panel_studies.py); the resolution
    the tests below solve (64 panels, 8 mm) must keep the values recorded with it."""
    for value,reference in zip(quantities(calculated(index)),recorded('test_laplace_corner_linear_field',index)):
        assert matrix_relative(value,reference)<=1e-9


@pytest.mark.parametrize('index',[1])
def test_horizontal_reflection_preserves_each_current_entry_without_floor(index):
    original,reflected=calculated(index),calculated(index,reflect=True)
    n=len(GEOMETRIES[index]['polygons']);cap,faces,whole=quantities(reflected)
    faces=faces.reshape(n,4,n,n)[:,[2,1,0,3]].reshape(4*n,n,n)
    assert max(relative(a,b) for a,b in zip(quantities(original),(cap,faces,whole)))<=1e-10
