# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A frame whose lowest load factor lies beyond the load at which its largest stress reaches Young's modulus does not buckle.

Registered before the change (2026-12-24): the same refusal for every subdivision and numbering, the limit equal to 1e-6;
the factors of real buckling loads keep their bits (compared outside this file over the frame tests).
"""
import math

import numpy as np
import pytest
from galerkin.frame3d import Member, rectangle_section, solve_frame_buckling_3d

E, SIDE = 2e11, 0.05
SECTION = rectangle_section(width=SIDE, height=SIDE, poisson_ratio=0.25)
WORDS = "^no positive load factor: the loads do not buckle the frame before its largest stress reaches Young's modulus, at "


def cantilever(parts, length, force, seed=0, shear_modulus=8e10):
    new = np.random.default_rng(seed).permutation(parts + 1) if seed else np.arange(parts + 1)
    nodes = np.zeros((parts + 1, 3))
    nodes[new, 0] = np.linspace(0.0, length, parts + 1)
    members = [Member(int(a), int(b), section=SECTION, youngs_modulus=E, shear_modulus=shear_modulus, orientation=(0, 1, 0))
               for a, b in zip(new[:-1], new[1:])]
    return solve_frame_buckling_3d(nodes, members, held={int(new[0]): ("ux", "uy", "uz", "rx", "ry", "rz")},
                                   force={int(new[-1]): force}).load_factor


@pytest.mark.parametrize("parts", [4, 510])                                       # dense, and the sparse path
def test_a_column_shorter_than_its_limit(parts):
    """Without shear deformation Euler's load of a clamped-free column passes E A below L = pi/2 radii of gyration."""
    radius = SIDE / math.sqrt(12)
    longer, shorter = (share * math.pi / 2 * radius for share in (1.05, 0.95))
    factor = cantilever(parts, longer, (-1e6, 0.0, 0.0), shear_modulus=1e17)[0]
    assert abs(factor * 1e6 / (E * SIDE ** 2) * 1.05 ** 2 - 1) <= 1e-2
    with pytest.raises(ValueError, match=WORDS + "500 times the loads"):
        cantilever(parts, shorter, (-1e6, 0.0, 0.0), shear_modulus=1e17)


def test_a_pulled_cantilever_does_not_buckle_however_it_is_divided_and_numbered():
    """Pulled by 1 kN and pushed sideways by 1 N: 40 parts were refused, 510 gave 9.3 million after two minutes, at an axial
    strain of 19."""
    said = set()
    for parts, seed in ((10, 0), (40, 0), (40, 1), (40, 2), (510, 0), (510, 1)):
        with pytest.raises(ValueError, match=WORDS) as err:
            cantilever(parts, 3.0, (1e3, 1.0, 0.0), seed)
        said.add(str(err.value))
    assert len(said) == 1, said
    # N/A + M c/I at the clamp, by hand
    stress = 1e3 / SIDE ** 2 + 3.0 * (SIDE / 2) / (SIDE ** 4 / 12)
    assert f"at {E / stress:.4g} times" in said.pop()
