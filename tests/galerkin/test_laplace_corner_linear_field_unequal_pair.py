# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The recorded-value and reflection checks of the explicit linear field for geometry 1
(unequal-pair), split from test_laplace_corner_linear_field.py.

The recorded values need the 64-panel solve calculated(1). The reflection holds at any resolution, to
rounding, so it is checked on 16 panels per edge, a sixteenth of the pairs. No solve is shared with
test_laplace_corner_linear_field.py, which keeps the same two tests for geometry 0: the module as
one file was longer than a sixteenth of the suite (23.3 min on a CI runner, 2026-12-01). The
helpers come from that module, as in test_laplace_corner_linear_field_32_panel.py.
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
    original,reflected=calculated(index,16),calculated(index,16,reflect=True)
    n=len(GEOMETRIES[index]['polygons']);cap,faces,whole=quantities(reflected)
    faces=faces.reshape(n,4,n,n)[:,[2,1,0,3]].reshape(4*n,n,n)
    assert max(relative(a,b) for a,b in zip(quantities(original),(cap,faces,whole)))<=1e-10

